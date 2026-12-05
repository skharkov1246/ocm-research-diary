#!/usr/bin/env python3
"""Проверка рабочей постановки прочности оболочки (решение владельца 04.12.2026: задняя шпонка, подогнанная по горячему;
колодки цапф защемлены до замера) против запертого роста, determinate и шарнирных цапф — CalculiX локально.

Случаи: c000 (печатная оболочка), c021 (литой эталон ZG15Cr1Mo1V), c028 (картридж с обечайкой) из verify_elites.json.
Постановки: lock — rear_lat с запертым ростом (прежнее умолчание, пакет v2); fit — rear_lat с подгонкой (умолчание);
det — determinate; fitpin — подгонка с шарнирными цапфами (--pad-bc pin); fitth — подгонка, шаг 1 только с нагревом.
Грубая сетка, 1 поток ccx, 12 мод (без повтора «до верха покрытия»), статика холодной основы (k_x, k_y, k_z).

Два способа на каждое утверждение:
 - вход ccx (без ccx): шапка и шаг 1 fit совпадают побайтно с det, шаги жёсткости — с lock, шаг частот — плюс NMR,1,1;
 - счёт ccx: частоты и жёсткости fit = lock, напряжения шага 1 fit = det; реакция MA по x у fit — ноль; смещение оси у
   задней опоры (подгонка шпонки) против половины роста между цапфами и против свободного роста 2·α·ΔT·r_o·cos δ.

  python3 hot_fit_check.py --ccx [--workers 3] [--runs DIR]   # ccx (≈ 3–9 мин на случай на занятой машине) + сводка
  python3 hot_fit_check.py [--runs DIR]                       # только сводка по готовым прогонам → hot_fit_check.json
"""
import argparse
import datetime
import json
import math
import os
import platform
import subprocess
import sys
import tempfile
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import shell_ccx as SC  # noqa: E402
import shell_model as SM  # noqa: E402

OUT_JSON = os.path.join(HERE, "hot_fit_check.json")
CASES = (("c000", "sleeve"), ("c021", "sleeve"), ("c028", "sleeve"))
POST = dict(lock=dict(mounts="rear_lat", hot_fit=False), fit=dict(mounts="rear_lat"), det=dict(mounts="determinate"),
            fitpin=dict(mounts="rear_lat", pad_bc="pin"),
            fitth=dict(mounts="rear_lat", step1_loads="thermal", statics=False, n_modes=1))
RUN = dict(mesh="coarse", threads=1, n_modes=12, f_cover=0, cover_retry=0, keep_frd=False)
KEEP = ("rc", "seconds", "mounts", "hot_fit", "growth", "pad_bc", "step1_hold", "thermal_lock_step1", "freq_Hz", "k_x_N_m",
        "k_y_N_m", "k_z_N_m", "support_reaction_step1", "pad_u_step1", "zones", "beam_vm_max_MPa", "error")


def params(tag):
    c = json.load(open(os.path.join(HERE, "verify_elites.json"), encoding="utf-8"))["cases"][int(tag[1:])]
    p = SM.reference_params(c["variant"], c["reference"]) if c["kind"] == "reference" else SM.decode(c["genome"])
    return p, c["variant"]


def _one(job):
    tag, cart, post, runs = job
    p, v = params(tag)
    kw = dict(RUN, **POST[post])
    mesh = kw.pop("mesh")
    t0 = time.time()
    r = SC.run(p, v, os.path.join(runs, f"{tag}_{cart}_{post}"), mesh, None, tag="case", cartridge=cart, **kw)
    out = {k: r.get(k) for k in KEEP}
    out.update(tag=tag, cartridge=cart, posture=post, variant=v, wall_s=round(time.time() - t0, 1))
    with open(os.path.join(runs, f"{tag}_{cart}_{post}.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=SC._jdefault)
    print(f"[ccx] {tag} {cart} {post}: rc {r.get('rc')}, {out['wall_s']} с", flush=True)
    return out


def inp_identity():
    """первый способ: входы ccx трёх постановок по шагам (без ccx)"""
    res = {}
    with tempfile.TemporaryDirectory(prefix="hotfit_inp_") as td:
        for tag, cart in CASES + (("c028", "legacy"),):
            p, v = params(tag)
            m = SC.build_model(p, v, "coarse", cartridge=cart)
            st = {}
            for key, mounts, hf in (("fit", "rear_lat", None), ("lock", "rear_lat", False), ("det", "determinate", None)):
                fn = os.path.join(td, f"{key}.inp")
                SC.write_inp(m, fn, SC.assemble(m, mounts=mounts), n_modes=12, f_cover=None, statics=True, hot_fit=hf)
                parts = open(fn).read().split("*STEP")
                st[key] = (parts[0], parts[1], parts[2], parts[3:])
            res[f"{tag}_{cart}"] = dict(head_step1_fit_eq_det=st["fit"][0] == st["det"][0] and st["fit"][1] == st["det"][1],
                                        statics_fit_eq_lock=st["fit"][3] == st["lock"][3],
                                        freq_step_fit_minus_key_eq_lock=st["fit"][2].replace("*BOUNDARY\nNMR,1,1\n", "") == st["lock"][2])
    return res


def free_growth(tag, cart):
    """второй способ для смещений пятен: свободный радиальный рост наружной стенки в сечении цапф"""
    p, v = params(tag)
    m = SC.build_model(p, v, "coarse", cartridge=cart)
    zs = m["geo"]["minfo"]["z_side"]
    T = float(SM.T_wall(zs))
    ro = float(np.interp(zs, m["z"], m["r_o"]))
    a = SM.mat_props(m["geo"]["mat"], T)["alpha"]
    dr = a * (T - 20.0) * ro
    c = math.cos(math.radians(p["mount_drop"]))
    return dict(material=m["geo"]["mat"], z_side_m=round(float(zs), 4), r_o_m=round(ro, 4), T_C=round(T, 1), alpha_1e6=round(a * 1e6, 3),
                mount_drop_deg=round(float(p["mount_drop"]), 2), dr_mm=round(dr * 1e3, 4), ux_MB_mm=round(-2 * dr * c * 1e3, 4),
                ux_MR_mm=round(-dr * c * 1e3, 4))


def _u(r, tag):
    """наибольшее u = p99 / допускаемое по зонам стенки — как в сводке (shell_report.strength)"""
    import shell_report as R
    st = R.strength(r, params(tag)[0])
    return dict(u=st["u_max"], zone=st["zone_max"]) if st else None


def _rel(a, b):
    return abs(a / b - 1.0) if (a is not None and b) else None


def summarize(runs):
    rows = {}
    for tag, cart in CASES:
        for post in POST:
            fn = os.path.join(runs, f"{tag}_{cart}_{post}.json")
            if os.path.exists(fn):
                rows[(tag, cart, post)] = json.load(open(fn, encoding="utf-8"))
    cases = {}
    for tag, cart in CASES:
        g = {q: rows.get((tag, cart, q)) for q in POST}
        if not all(g[q] and g[q].get("rc") == 0 for q in ("lock", "fit", "det")):
            cases[f"{tag}_{cart}"] = dict(error="нет прогонов lock/fit/det или rc ≠ 0")
            continue
        L, F, D = g["lock"], g["fit"], g["det"]
        rf = lambda r: (r.get("support_reaction_step1") or {}).get("pads_N")
        zp = lambda r: {z: round(v["vm_p99_MPa"], 2) for z, v in (r.get("zones") or {}).items()}
        pu = F["pad_u_step1"]
        fg = free_growth(tag, cart)
        c = dict(
            variant=F["variant"],
            freq_fit_vs_lock_max_rel=max(_rel(a, b) for a, b in zip(F["freq_Hz"], L["freq_Hz"])),
            k_fit_vs_lock_rel={k: _rel(F[k], L[k]) for k in ("k_x_N_m", "k_y_N_m", "k_z_N_m")},
            zones_fit_vs_det_max_abs_MPa=max(abs(F["zones"][z]["vm_p99_MPa"] - D["zones"][z]["vm_p99_MPa"]) for z in F["zones"]),
            beams_fit_eq_det=F["beam_vm_max_MPa"] == D["beam_vm_max_MPa"],
            f_Hz=dict(rear_lat=F["freq_Hz"][:3], determinate=D["freq_Hz"][:3]),
            k_N_m=dict(rear_lat=[F[k] for k in ("k_x_N_m", "k_y_N_m", "k_z_N_m")], determinate=[D[k] for k in ("k_x_N_m", "k_y_N_m", "k_z_N_m")]),
            reactions_N=dict(lock=rf(L), fit=rf(F), knots=(F.get("support_reaction_step1") or {}).get("pads_with_beam_knots")),
            pad_u_step1_mm=dict(fit=pu, lock=L["pad_u_step1"]),
            free_growth=fg, ux_MB_ccx_over_free=(round(pu["MB"]["mean_mm"][0] / fg["ux_MB_mm"], 4) if fg["ux_MB_mm"] else None),
            zones_p99_MPa=dict(lock=zp(L), fit=zp(F)), beams_MPa=dict(lock=L["beam_vm_max_MPa"], fit=F["beam_vm_max_MPa"]),
            u_max=dict(lock=_u(L, tag), fit=_u(F, tag)))
        if g.get("fitpin") and g["fitpin"].get("rc") == 0:
            P = g["fitpin"]
            c["pin"] = dict(reactions_N=rf(P), zones_p99_MPa=zp(P), u_max=_u(P, tag), beams_MPa=P["beam_vm_max_MPa"], f_Hz=P["freq_Hz"][:3],
                            k_N_m=[P[k] for k in ("k_x_N_m", "k_y_N_m", "k_z_N_m")],
                            rear_over_mb_x=P["pad_u_step1"].get("rear_over_mb_x"), ux_MB_mm=P["pad_u_step1"]["MB"]["mean_mm"][0])
        if g.get("fitth") and g["fitth"].get("rc") == 0:
            Th = g["fitth"]["pad_u_step1"]
            c["thermal_only"] = dict(ux_MB_mm=Th["MB"]["mean_mm"][0], ux_MR_mm=Th["MR"]["mean_mm"][0],
                                     ux_MB_over_free=round(Th["MB"]["mean_mm"][0] / fg["ux_MB_mm"], 4) if fg["ux_MB_mm"] else None)
        cases[f"{tag}_{cart}"] = c
    ok = [c for c in cases.values() if "error" not in c]
    zl = [(k, z, c["zones_p99_MPa"]["lock"][z], c["zones_p99_MPa"]["fit"][z]) for k, c in cases.items() if "error" not in c
          for z in c["zones_p99_MPa"]["fit"]]
    bl = [(k, b, c["beams_MPa"]["lock"][b], c["beams_MPa"]["fit"][b]) for k, c in cases.items() if "error" not in c
          for b in c["beams_MPa"]["fit"] if c["beams_MPa"]["fit"][b] is not None]
    summary = dict(
        cases_ok=len(ok),
        freq_and_k_fit_eq_lock=all(c["freq_fit_vs_lock_max_rel"] < 1e-9 and all(v < 1e-9 for v in c["k_fit_vs_lock_rel"].values()) for c in ok),
        step1_fit_eq_det=all(c["zones_fit_vs_det_max_abs_MPa"] < 1e-9 and c["beams_fit_eq_det"] for c in ok),
        rx_MA_fit_max_abs_N=max(abs(c["reactions_N"]["fit"]["MA"][0]) for c in ok) if ok else None,
        rear_over_mb_x=dict(clamp=[c["pad_u_step1_mm"]["fit"].get("rear_over_mb_x") for c in ok],
                            pin=[(c.get("pin") or {}).get("rear_over_mb_x") for c in ok]),
        zones_lock_over_fit=dict(n=len(zl), lock_higher=sum(1 for *_x, a, b in zl if a > b), lock_lower=sum(1 for *_x, a, b in zl if a < b),
                                 ratio_range=[round(min(a / b for *_x, a, b in zl), 3), round(max(a / b for *_x, a, b in zl), 3)] if zl else None),
        beams_lock_over_fit=dict(n=len(bl), lock_higher=sum(1 for *_x, a, b in bl if a > b), lock_lower=[(k, b_) for k, b_, a, b in bl if a < b]),
        u_max={k: dict(lock=c["u_max"]["lock"]["u"], fit=c["u_max"]["fit"]["u"], pin=((c.get("pin") or {}).get("u_max") or {}).get("u"))
               for k, c in cases.items() if "error" not in c})
    return cases, summary


def ccx_version():
    try:
        r = subprocess.run(["ccx", "-v"], capture_output=True, text=True, timeout=30)
        return " ".join((r.stdout + r.stderr).split())[:60]
    except Exception:  # noqa: BLE001
        return None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ccx", action="store_true", help="посчитать случаи ccx локально (без флага — только сводка)")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--runs", default=os.path.join(os.environ.get("EVO_OUT", tempfile.gettempdir()), "hot_fit_check"),
                    help="папка прогонов (по умолчанию $EVO_OUT/hot_fit_check)")
    ap.add_argument("--out", default=OUT_JSON)
    a = ap.parse_args(argv)
    os.makedirs(a.runs, exist_ok=True)
    if a.ccx:
        import multiprocessing as mp
        jobs = [(t, c, q, a.runs) for t, c in CASES for q in POST]
        with mp.get_context("fork").Pool(max(1, a.workers)) as pool:
            pool.map(_one, jobs, chunksize=1)
    cases, summary = summarize(a.runs)
    doc = dict(what="проверка рабочей постановки прочности оболочки: шпонка по горячему против запертого роста, determinate и "
                    "шарнирных цапф (решения владельца 04.12.2026)", date=datetime.date.today().isoformat(),
               software=dict(ccx=ccx_version(), python=platform.python_version(), numpy=np.__version__),
               run=dict(RUN, postures=POST, cases=[f"{t} ({c})" for t, c in CASES]),
               inp_identity=inp_identity(), summary=summary, cases=cases,
               note="грубая сетка, 1 поток; напряжения — p99 по зонам стенки без полос у опор и креплений балок; реакции пятен с "
                    "узлами крепления балок (knots) — с погрешностью связей разворота балки (shell_ccx.support_reaction)")
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, indent=1, default=SC._jdefault)
    print("->", a.out)
    print(json.dumps(summary, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
