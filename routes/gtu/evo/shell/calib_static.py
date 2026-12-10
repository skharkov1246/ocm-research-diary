"""Калибровка статики и осевой модели быстрой модели оболочки (shell_model) по CalculiX (ревью 04.12.2026).

Два режима:

  python calib_static.py --ccx [--workers 3] [--out DIR]
      прогон ccx локально (денег не тратит; около 1,5 мин на случай: грубая сетка, 1 поток): c000, c021, c028 из
      verify_elites.json по схемам determinate и rear_lat; холодная статика (E при 20 °C — та же основа, что у частот
      *FREQUENCY без PERTURBATION), сила на ротор по x, y и z; 6 мод. Итог — calib_static_ccx.json (только агрегаты:
      жёсткости, отношение осевых смещений горячей части и ротора, частоты и подписи мод).

  python calib_static.py
      подбор C_FOOT_R, C_CASE_AX по calib_static_ccx.json наименьшими квадратами в логарифмах и проверка
      вне подбора; итог — calib_static.json. Константы в shell_model переносятся вручную (тест сверяет их с JSON).

Что подбирается (FIT): C_FOOT_R и C_CASE_AX по k_rot и k_case c000 и c021 (determinate). Осевая модель
двухмассовая: k_rot — рамы (ротор относительно корпуса), k_case — корпус на z-опорах; из статики ccx под силой F на ротор
k_rot = k_z/(1 − r), k_case = k_z/r, r = u_z горячей части / u_z ротора (горячая часть висит на клетке и по оси не нагружена,
её смещение — смещение корпуса у клетки; у картриджа клетка на обечайке, и r — смещение обечайки, а не корпуса: k_rot, k_case
и r картриджа с моделью не сравнимы, сравнима только k_z). Всё остальное (k_x, k_y всех случаев; c028; схема rear_lat;
частоты по классам мод) — проверка вне подбора.
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))

import shell_model as SM  # noqa: E402

CCX_JSON = os.path.join(HERE, "calib_static_ccx.json")
OUT_JSON = os.path.join(HERE, "calib_static.json")
CASES = [("c000", "determinate"), ("c021", "determinate"), ("c028", "determinate"),
         ("c000", "rear_lat"), ("c021", "rear_lat"), ("c028", "rear_lat")]
FIT = {("c000", "determinate"): ("k_rot", "k_case"), ("c021", "determinate"): ("k_rot", "k_case")}
# Подбираются только осевые константы. C_PAD и C_FOOT остаются прежними (подбор по горячей статике c000; в холодной основе
# k_x 0,99, k_y 0,99 от ccx — проверка вне подбора): подбор всех четырёх по шести целям ухудшал k_y c000 (0,99 → 1,05)
# ради осевой (первый проход 04.12.2026, calib_static.json → before_after)
PARAMS = ("C_FOOT_R", "C_CASE_AX")
PRE_REVIEW = dict(C_FOOT_R=5.07, C_CASE_AX=1.0)     # значения до ревью 04.12.2026 — основа счёта «лучше / хуже»
CCX_OPTS = dict(mesh="coarse", threads=1, n_modes=6, f_cover=0, cover_retry=0, extra_masses=True, cartridge="sleeve",
                statics=True, static_E="cold", static_z=True, keep_frd=False, pad_bc="clamp")


def case_params(tag):
    c = json.load(open(os.path.join(HERE, "verify_elites.json")))["cases"][int(tag[1:])]
    p = SM.reference_params(c["variant"], c["reference"]) if c["kind"] == "reference" else SM.decode(c["genome"])
    return p, c["variant"]


def ccx_targets(r):
    """k_rot и k_case из статики ccx (см. шапку)"""
    kz, rr = r["k_z_N_m"], r["u_hot_over_rotor_z"]
    return dict(k_x=r["k_x_N_m"], k_y=r["k_y_N_m"], k_z=kz, r=rr, k_rot=kz / (1.0 - rr), k_case=kz / rr)


def _ccx_one(job):
    import shell_ccx as SC
    tag, mounts, out = job
    p, variant = case_params(tag)
    t0 = time.time()
    r = SC.run(p, variant, os.path.join(out, f"{tag}_{mounts}"), tag="case", mounts=mounts, **CCX_OPTS)
    st = r.get("static") or {}
    return dict(tag=tag, mounts=mounts, variant=variant, rc=r.get("rc"), seconds=round(time.time() - t0, 1),
                k_x_N_m=r.get("k_x_N_m"), k_y_N_m=r.get("k_y_N_m"), k_z_N_m=r.get("k_z_N_m"),
                u_hot_over_rotor_z=st.get("u_hot_over_rotor_z"), E_basis=r.get("E_basis"), pad_bc=r.get("pad_bc"),
                freq_Hz=r.get("freq_Hz"), modes=[dict(f_Hz=m.get("f_Hz"), kind=m.get("kind")) for m in (r.get("modes") or [])])


def cmd_ccx(a):
    import multiprocessing as mp
    import shutil
    if not shutil.which("ccx"):
        raise SystemExit("ccx не найден: прогон калибровки невозможен")
    os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
    jobs = [(t, m, a.out) for t, m in CASES]
    with mp.get_context("fork").Pool(a.workers) as pool:
        rows = pool.map(_ccx_one, jobs, chunksize=1)
    doc = dict(what="статика и моды ccx для калибровки быстрой модели (calib_static.py --ccx)", date=time.strftime("%Y-%m-%d"),
               opts=CCX_OPTS, cases=rows)
    json.dump(doc, open(CCX_JSON, "w"), ensure_ascii=False, indent=1)
    print(f"записано {CCX_JSON}: {len(rows)} случаев")


def model_row(tag, mounts):
    p, variant = case_params(tag)
    r = SM.evaluate_params(p, variant, with_geom=False, mounts=mounts, freq_E="cold", pad_bc="clamp")
    o = r["objs"]
    return dict(k_x=o["k_x_sys"], k_y=o["k_y_sys"], k_z=o["k_z_sys"], r=o["u_case_over_rotor_z"], k_rot=o["k_rot_ax_sys"],
                k_case=o["k_case_ax_sys"], modes_all=r["modes_all"])


def _set(theta):
    for name, v in zip(PARAMS, theta):
        setattr(SM, name, float(v))


def fit(ccx):
    from scipy.optimize import least_squares
    tg = {(c["tag"], c["mounts"]): ccx_targets(c) for c in ccx["cases"]}

    def resid(lt):
        _set(np.exp(lt))
        out = []
        for key, qs in FIT.items():
            m = model_row(*key)
            out += [math.log(m[q] / tg[key][q]) for q in qs]
        return np.array(out)
    x0 = np.log([getattr(SM, k) for k in PARAMS])
    sol = least_squares(resid, x0, x_scale=1.0, diff_step=1e-3)
    theta = np.exp(sol.x)
    _set(theta)
    return {k: float(v) for k, v in zip(PARAMS, theta)}, sol, tg


def check(ccx, tg):
    import shell_ccx as SC
    rows = []
    for c in ccx["cases"]:
        key = (c["tag"], c["mounts"])
        m = model_row(*key)
        fitted = FIT.get(key, ())
        ratios = {q: m[q] / tg[key][q] for q in ("k_x", "k_y", "k_z", "r", "k_rot", "k_case")}
        pairs = SC.mode_pairs(c.get("modes") or [], m["modes_all"])
        rows.append(dict(tag=c["tag"], mounts=c["mounts"], variant=c["variant"], fitted=list(fitted),
                         model={q: m[q] for q in ("k_x", "k_y", "k_z", "r", "k_rot", "k_case")},
                         ccx={q: tg[key][q] for q in ("k_x", "k_y", "k_z", "r", "k_rot", "k_case")},
                         ratio_model_over_ccx={q: round(v, 4) for q, v in ratios.items()},
                         mode_pairs=[dict(p, ratio=(round(p["ratio"], 4) if p["ratio"] else None)) for p in pairs]))
    return rows


def before_after(rows0, rows):
    """|ln(модель/ccx)| до и после подбора по каждой величине и паре мод: сколько стало лучше и сколько хуже (сумма прячет
    потерю — правило проекта)"""
    items = []
    for r0, r1 in zip(rows0, rows):
        for q in ("k_x", "k_y", "k_z", "r"):
            items.append(dict(case=f"{r1['tag']} {r1['mounts']}", what=q, before=r0["ratio_model_over_ccx"][q],
                              after=r1["ratio_model_over_ccx"][q]))
        for p0, p1 in zip(r0["mode_pairs"], r1["mode_pairs"]):
            if p0["ratio"] and p1["ratio"]:
                items.append(dict(case=f"{r1['tag']} {r1['mounts']}", what=f"f {p1['cls']} {p1['ccx_f_Hz']:.1f} Гц", before=p0["ratio"],
                                  after=p1["ratio"]))
    tol = 0.01
    better = [i for i in items if abs(math.log(i["after"])) < abs(math.log(i["before"])) - tol]
    worse = [i for i in items if abs(math.log(i["after"])) > abs(math.log(i["before"])) + tol]
    return dict(summary=dict(n=len(items), better=len(better), worse=len(worse), same=len(items) - len(better) - len(worse),
                             tol_log=tol, worse_items=[f"{i['case']} {i['what']}: {i['before']:.3f} → {i['after']:.3f}" for i in worse]),
                items=items)


def cmd_fit(a):
    if not os.path.exists(CCX_JSON):
        raise SystemExit(f"нет {CCX_JSON}: сначала python calib_static.py --ccx")
    ccx = json.load(open(CCX_JSON))
    before = {k: getattr(SM, k) for k in PARAMS}
    tg0 = {(c["tag"], c["mounts"]): ccx_targets(c) for c in ccx["cases"]}
    _set([PRE_REVIEW[k] for k in PARAMS])
    rows0 = check(ccx, tg0)                     # константы до ревью — для счёта «у скольких стало хуже»
    _set([before[k] for k in PARAMS])
    vals, sol, tg = fit(ccx)
    rows = check(ccx, tg)
    def _oos(variant):
        return [abs(math.log(v)) for r in rows if r["variant"] == variant for q, v in r["ratio_model_over_ccx"].items()
                if q in ("k_x", "k_y", "k_z") and q not in r["fitted"] and not (q == "k_z" and set(r["fitted"]) >= {"k_rot", "k_case"})]

    def _fr(variant):
        return [abs(math.log(p["ratio"])) for r in rows if r["variant"] == variant for p in r["mode_pairs"] if p["ratio"]]

    def _st(xs):
        return dict(n=len(xs), max_abs_log=round(max(xs), 4) if xs else None,
                    rms_log=round(float(np.sqrt(np.mean(np.square(xs)))), 4) if xs else None)
    doc = dict(what="калибровка статики быстрой модели оболочки по ccx (calib_static.py; ревью 04.12.2026)",
               source=os.path.basename(CCX_JSON), ccx_date=ccx.get("date"), ccx_opts=ccx.get("opts"),
               method="наименьшие квадраты в логарифмах (scipy least_squares); E при 20 °C у обеих моделей; pad_bc clamp",
               fit_targets={f"{t} {m}": list(q) for (t, m), q in FIT.items()},
               constants=vals, constants_in_module=before, constants_pre_review=PRE_REVIEW, residual_log=[round(float(x), 5) for x in sol.fun],
               out_of_sample={v: _st(_oos(v)) for v in SM.VARIANTS} | dict(
                   note="k_x, k_y, k_z, не входившие в подбор (k_x, k_y всех случаев; k_z rear_lat и c028)"),
               freq_pairs={v: _st(_fr(v)) for v in SM.VARIANTS} | dict(
                   note="частоты в подбор не входили; пары по семейству SM.mode_family"),
               before_after=before_after(rows0, rows), cases=rows)
    json.dump(doc, open(OUT_JSON, "w"), ensure_ascii=False, indent=1)
    print(json.dumps(dict(constants=vals, residual_log=doc["residual_log"], out_of_sample=doc["out_of_sample"],
                          freq_pairs=doc["freq_pairs"], before_after=doc["before_after"]["summary"]), ensure_ascii=False, indent=1))
    print(f"записано {OUT_JSON}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ccx", action="store_true", help="прогнать ccx (локально) и записать calib_static_ccx.json")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--out", default=os.path.join(os.environ.get("TMPDIR", "/tmp"), "calib_static_ccx"))
    a = ap.parse_args(argv)
    (cmd_ccx if a.ccx else cmd_fit)(a)


if __name__ == "__main__":
    main()
