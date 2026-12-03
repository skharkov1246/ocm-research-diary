#!/usr/bin/env python3
"""Калибровка быстрой оценки дисков турбины v2 по CalculiX и проверка дисков элит.

  * Модель CalculiX — routes/gtu/platform/fea/disk.py (CAX8, CENTRIF, поле T(r), нагрузка лопаток — давлением на ободе,
    материал IN-713C, ресурс по Ларсону — Миллеру в узлах — creep.local_min_h), профиль — h_eff диска turb_v2 (61 точка,
    PCHIP), как ccx_elites.turb_cases.
  * Калибровка k(h/r): по столбцам сетки (один радиус) наибольшее σ_Мизес/σ0,2 по CalculiX против тонкого диска без поправки
    (k = 1) на том же радиусе; ячейки местного h/r (X_BINS как ccx_elites); в ячейке — квантиль Q (по умолчанию 0,9; ресурс
    по Ларсону — Миллеру крайне чувствителен к напряжению); таблица не убывает с h/r (огибающая) → turb_v2_disk_calibration.json.
  * Проверка — по вердикту ресурса (не ниже 25 000 ч) CalculiX против быстрой оценки с таблицей: считаются опасные случаи
    (быстрая пропустила, CalculiX — нет), а не среднее. LOO: таблица без профиля i → вердикт на профиле i.

Команды:
  python3 turb_v2_ccx.py calibrate --n 12 --workers 2 [--mesh 80 12] [--q 0.9]           # локально (малая)
  python3 turb_v2_ccx.py rows --part P --n-parts N --n 48 --workers $NPROC --out DIR        # часть калибровки на AWS
  python3 turb_v2_ccx.py table --in DIR [DIR ...] [--q 0.9] [--write]                      # сборка таблицы + LOO
  python3 turb_v2_ccx.py elites --elites FILE --out DIR --workers 2                        # диски элит (100 %)
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import disk1d as D1        # noqa: E402
import turb_v2 as T2       # noqa: E402
DK = D1.DK
WORK = os.environ.get("EVO_OUT", os.path.join(os.environ.get("TMPDIR", "/tmp"), "evo_turb_v2"))
X_BINS = [0.0, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 1e9]
YR_MIN = 0.15              # столбцы с σ/σ0,2 по ccx ниже 0,15 (≈ 100 МПа) — отношение неустойчиво, в таблицу не идут
Q_DEFAULT = 0.9


def disk_case(dk, rpm, name, mesh=(80, 12)):
    idx = np.unique(np.linspace(0, len(dk["r"]) - 1, 61).astype(int))
    return dict(name=name, material="in713c", rpm=rpm, profile=dict(r=dk["r"][idx].tolist(), t=dk["h_eff"][idx].tolist()),
                profile_interp="pchip", T_C=dict(r=dk["r"].tolist(), T=dk["T"].tolist()), rim=dict(p_MPa=dk["p_rim_MPa"]),
                burst_k=1.0, mesh=dict(nr=mesh[0], nz=mesh[1]))


def columns(case, res_dir):
    """наибольшее σ_Мизес/σ0,2(T) по узлам каждого столбца сетки: (r, yr) — как ccx_elites.columns"""
    mat = DK.load_material(case["material"])
    prof = DK.Profile(case["profile"], case.get("profile_interp", "linear"))
    mesh = DK.build_mesh(prof, case["mesh"]["nr"], case["mesh"]["nz"])
    frd = DK.parse_frd(os.path.join(res_dir, "disk.frd"))
    S, TN = frd["STRESS"], frd.get("NDTEMP", {})
    ys = np.asarray(mat["ys_MPa"], float)
    col, colr = {}, {}
    for nn, (r, z, i, j) in mesh["nodes"].items():
        if nn not in S:
            continue
        s = S[nn]
        vm = DK.von_mises(*s[:6])
        Tn = TN[nn][0] if nn in TN else DK.temperature_field(case, r)
        yr = vm / 1e6 / float(np.interp(Tn, ys[:, 0], ys[:, 1]))
        if yr > col.get(i, -1):
            col[i], colr[i] = yr, r
    ii = sorted(col)
    return np.array([colr[i] for i in ii]), np.array([col[i] for i in ii])


def fast_raw(dk, rpm):
    """тонкий диск без поправки (k = 1): поле σ/σ0,2 в точках Гаусса"""
    T2.lmp_fast()
    res = D1.solve(dk["r"], dk["h_eff"], 1.0, dk["T"], "in713c_nolmp", rpm, p_rim_Pa=dk["p_rim_MPa"] * 1e6, k_peak=1.0, return_field=True)
    return res


def run_disk(job):
    """один диск: CalculiX + быстрая оценка того же профиля; столбцы для таблицы"""
    tag, dkd, rpm, mesh, keep = job
    dk = {k: (np.asarray(v) if isinstance(v, list) else v) for k, v in dkd.items()}
    t0 = time.time()
    case = disk_case(dk, rpm, tag, mesh)
    wd = os.path.join(WORK, "ccx", tag)
    try:
        res = DK.run_case(case, workdir=wd, keep=True)
    except Exception as e:                                   # noqa: BLE001 — сбой расчёта пишется, а не роняет пакет
        return dict(tag=tag, error=str(e)[:300])
    rc, yc = columns(case, wd)
    fr = fast_raw(dk, rpm)
    F = fr.pop("field")
    o = np.argsort(F["r"])
    fy = np.interp(rc, F["r"][o], F["yr_raw"][o])
    hx = np.interp(rc, F["r"][o], F["h"][o]) / np.maximum(rc, 1e-3)
    creep = res.get("creep") if isinstance(res.get("creep"), dict) else {}
    if not keep:
        import shutil
        shutil.rmtree(wd, ignore_errors=True)
    return dict(tag=tag, rpm=rpm, mesh=list(mesh), k_ref=dk.get("k_ref"), inserted=bool(dk.get("inserted")), T_rim_C=dk.get("T_rim_C"),
                p_rim_MPa=dk["p_rim_MPa"], r_out=float(dk["r"][-1]), slope_max=dk.get("slope_max"),
                ccx=dict(yield_ratio_max=float(np.max(yc)) if len(yc) else None, burst=res["burst"]["margin"] if isinstance(res.get("burst"), dict) else None,
                         life_local_h=creep.get("local_min_h"), life_ip_h=creep.get("local_ip_min_h"), life_section_h=creep.get("section_mean_h"),
                         life_at=creep.get("local_at"), gate=res["quality"]["passed"], seconds=res["run"]["seconds"]),
                fast_raw=dict(yield_ratio_max=fr["yield_ratio_max"], burst=fr["burst_margin"]),
                prof=dict(r=dk["r"].tolist(), h=dk["h_eff"].tolist(), T=dk["T"].tolist()),
                columns=dict(r=rc.tolist(), x=hx.tolist(), ccx=yc.tolist(), fast=fy.tolist()), seconds=round(time.time() - t0, 1))


def calibration_set(n, seed_key="turb-v2-disk-cal", n_try=4000):
    """диски для калибровки: облик frame3 в генах v2 (U3, K3, K2-4) и варианты w1–w4, «рыбьей кости», сужения, zt, φ, U,
    числа ступеней и класса (каждая ступень — свой диск); геномы детерминированы ключом. Берутся диски с допустимыми
    ресурсом лопаток не обязательно — нужна область профилей, где ищет эволюция"""
    import core_local as C
    rng = C.rng_of(seed_key, n)
    out, seen = [], set()
    base = [T2.baseline_genes("U", 3), T2.baseline_genes("K", 3), T2.baseline_genes("K2", 4)]
    names = T2.GENE_NAMES
    k = 0
    while len(out) < n and k < n_try:
        if k < len(base):
            x = base[k]
        else:
            x = base[k % len(base)].copy()
            for nm, sd in (("w1", 0.35), ("w2", 0.35), ("w3", 0.35), ("w4", 0.35), ("taper", 0.3), ("taper_L", 0.3), ("zt", 0.3),
                           ("phi", 0.3), ("U", 0.3), ("tmax_c", 0.3)):
                x[names.index(nm)] = float(np.clip(x[names.index(nm)] + sd * rng.standard_normal(), 0, 1))
            if rng.random() < 0.4:
                x[names.index("fish")] = float(rng.uniform(0, 1))
            if rng.random() < 0.3:
                x[names.index("nst")] = float(rng.uniform(0, 1))
        k += 1
        prof = "simple"
        if k % 3 == 0:                       # каждый третий — полный профиль, печать: блиски (обод до корня лопатки)
            prof = "full"
            x = x.copy()
            x[names.index("route")] = 0.0
        elif k % 3 == 2:                     # меньшая окружная скорость — литые блиски при D ≤ 0,50 м
            x = x.copy()
            x[names.index("U")] = float(rng.uniform(0.0, 0.35))
        r = T2.evaluate(x, prof, want_geom=True, use_ref=False)
        if "geom" not in r:
            continue
        for i, dk in enumerate(r["geom"]["disks"]):
            if len(out) >= n:
                break
            if not np.isfinite(dk["burst"]) or dk["burst"] < 1.0:
                continue
            key = (round(dk["r"][-1], 4), round(float(dk["h_eff"][0]), 4), round(dk["p_rim_MPa"], 2), round(dk["T_rim_C"], 1))
            if key in seen:
                continue
            seen.add(key)
            dd = {kk: (vv.tolist() if isinstance(vv, np.ndarray) else vv) for kk, vv in dk.items() if kk not in ("s100", "s120")}
            out.append((f"d{len(out):03d}_g{k - 1:04d}_s{i + 1}", dd))
    return out


def _bins(X, K, q):
    xs, ks, ns = [], [], []
    for lo_, hi_ in zip(X_BINS[:-1], X_BINS[1:]):
        m = (X >= lo_) & (X < hi_)
        if m.any():
            xs.append(float(np.median(X[m])))
            ks.append(float(np.quantile(K[m], q)))
            ns.append(int(m.sum()))
    if not ks:
        return None
    ks = np.maximum.accumulate(np.array(ks)).tolist()
    return dict(x=[0.0] + xs + [1e6], k=[ks[0]] + ks + [ks[-1]], n_points=ns)


def build_table(rows, q=Q_DEFAULT, exclude=None):
    X, K = [], []
    for r_ in rows:
        if "error" in r_ or not r_["ccx"]["gate"] or r_["tag"] == exclude:
            continue
        cc = r_["columns"]
        for x, a, b, rv in zip(cc["x"], cc["ccx"], cc["fast"], cc["r"]):
            if a >= YR_MIN and b > 0 and rv < 0.97 * cc["r"][-1]:
                X.append(x)
                K.append(a / b)
    if not X:
        return None
    t = _bins(np.array(X), np.array(K), q)
    t.update(quantile=q, method=("квантиль Q отношения ccx/тонкий диск (k = 1) по столбцам сетки CAX8 в ячейках местного h/r; "
                                 "не убывает с h/r (огибающая)"))
    return t


def fast_life(row, table):
    """ресурс и запас быстрой оценки с таблицей на профиле строки калибровки"""
    r = np.asarray(row["prof"]["r"])
    h = np.asarray(row["prof"]["h"])
    T = np.asarray(row["prof"]["T"])
    kt = (np.asarray(table["x"]), np.asarray(table["k"])) if table else None
    res = T2.disk_solve(r, h, T, row["rpm"], row["p_rim_MPa"] * 1e6, kt, D1.k_peak_cal(), creep=True)
    return res["creep_life_min_h"], res["yield_ratio_max"], res["burst_margin"]


def check(rows, table, loo=False, q=Q_DEFAULT):
    out = []
    for r_ in rows:
        if "error" in r_ or not r_["ccx"]["gate"]:
            continue
        tab = build_table(rows, q, exclude=r_["tag"]) if loo else table
        lf, yr, bu = fast_life(r_, tab)
        lc = r_["ccx"]["life_local_h"]
        lc = float("inf") if lc is None else float(lc)
        out.append(dict(tag=r_["tag"], ccx_life_h=lc, fast_life_h=lf, ccx_yr=r_["ccx"]["yield_ratio_max"], fast_yr=yr,
                        ccx_burst=r_["ccx"]["burst"], fast_burst=bu, verdict_ccx=bool(lc >= T2.LIFE_H), verdict_fast=bool(lf >= T2.LIFE_H),
                        life_ratio_fast_to_ccx=(lf / lc) if (np.isfinite(lc) and lc > 0 and np.isfinite(lf)) else None,
                        yr_ratio_ccx_to_fast=r_["ccx"]["yield_ratio_max"] / yr if yr > 0 else None))
    unsafe = [o["tag"] for o in out if o["verdict_fast"] and not o["verdict_ccx"]]
    over = [o["tag"] for o in out if (not o["verdict_fast"]) and o["verdict_ccx"]]
    yr = [o["yr_ratio_ccx_to_fast"] for o in out if o["yr_ratio_ccx_to_fast"]]
    lr = [o["life_ratio_fast_to_ccx"] for o in out if o["life_ratio_fast_to_ccx"]]
    return dict(cases=out, n=len(out), unsafe=unsafe, n_unsafe=len(unsafe), conservative_rejects=over, n_conservative_rejects=len(over),
                verdict_agree_share=float(np.mean([o["verdict_ccx"] == o["verdict_fast"] for o in out])) if out else None,
                yr_ratio_range=[min(yr), max(yr)] if yr else None, life_ratio_fast_to_ccx_range=[min(lr), max(lr)] if lr else None)


def write_calibration(rows, q, path=T2.CAL_JSON, extra=None):
    table = build_table(rows, q)
    chk = check(rows, table, loo=False, q=q)
    loo = check(rows, table, loo=True, q=q)
    raw = check(rows, None, loo=False, q=q)          # без таблицы (k_peak 1,533 — запасной вариант оценщика)
    out = dict(title="Калибровка быстрой оценки дисков турбины v2 по CalculiX (k по местному h/r)",
               method=("CalculiX disk.py (CAX8, CENTRIF, поле T, обод — давлением лопаток, IN-713C, Ларсон — Миллер в узлах) против "
                       "тонкого диска disk1d.solve на тех же профилях; таблица — квантиль %.2f отношения по столбцам в ячейках h/r" % q),
               date=time.strftime("%Y-%m-%d"), quantile=q, n_profiles=len([r for r in rows if "error" not in r]),
               n_errors=len([r for r in rows if "error" in r]), table=dict(all=table), check=chk, loo=loo, check_k_peak=raw,
               domain=dict(slope_max=max((r.get("slope_max") or 0.0) for r in rows if "error" not in r),
                           rule="|dh/dr| ≤ 20 на 0,1…0,95·r_out (blade_geom.SLOPE_MAX) — проверяется в turb_v2.evaluate"),
               rows=[{k: v for k, v in r.items() if k not in ("prof", "columns")} for r in rows],
               status="оценка; малая локальная калибровка — до полной на AWS (jobs_turb_v2_ccx_cal.json)")
    if extra:
        out.update(extra)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=float)
    return out


def cmd_calibrate(a):
    cset = calibration_set(a.n)
    jobs = [(tag, dd, T2.point()["n"], tuple(a.mesh), False) for tag, dd in cset]
    t0 = time.time()
    with Pool(max(1, min(a.workers, len(jobs)))) as pool:
        rows = pool.map(run_disk, jobs)
    os.makedirs(WORK, exist_ok=True)
    with open(os.path.join(WORK, "cal_rows.json"), "w", encoding="utf-8") as f:
        json.dump(rows, f, ensure_ascii=False, default=float)
    conv = None
    if a.conv > 0:
        sub = [j for j in jobs[:a.conv]]
        jobs2 = [(tag + "_fine", dd, rpm, (2 * a.mesh[0], 2 * a.mesh[1]), False) for tag, dd, rpm, _, _ in sub]
        with Pool(max(1, min(a.workers, len(jobs2)))) as pool:
            fine = pool.map(run_disk, jobs2)
        conv = []
        for j, fr in zip(sub, fine):
            base = [r for r in rows if r["tag"] == j[0]][0]
            if "error" in base or "error" in fr:
                continue
            lb, lf = base["ccx"]["life_local_h"], fr["ccx"]["life_local_h"]
            conv.append(dict(tag=j[0], yr_80x12=base["ccx"]["yield_ratio_max"], yr_fine=fr["ccx"]["yield_ratio_max"],
                             life_80x12=lb, life_fine=lf, life_rel=(lf / lb - 1) if (lb and lf) else None,
                             yr_rel=fr["ccx"]["yield_ratio_max"] / base["ccx"]["yield_ratio_max"] - 1))
    out = write_calibration(rows, a.q, extra=dict(mesh_convergence=conv, seconds=round(time.time() - t0, 1), workers=a.workers,
                                                     command="turb_v2_ccx.py calibrate --n %d --workers %d --mesh %d %d --q %.2f --conv %d" % (
                                                         a.n, a.workers, a.mesh[0], a.mesh[1], a.q, a.conv)))
    print(json.dumps({k: out[k] for k in ("n_profiles", "n_errors", "table")}, ensure_ascii=False, default=float))
    print(json.dumps({k: out["check"][k] for k in ("n", "n_unsafe", "unsafe", "n_conservative_rejects", "verdict_agree_share",
                                                    "yr_ratio_range", "life_ratio_fast_to_ccx_range")}, ensure_ascii=False, default=float))
    print("LOO:", json.dumps({k: out["loo"][k] for k in ("n", "n_unsafe", "unsafe", "verdict_agree_share")}, ensure_ascii=False))
    print("k_peak:", json.dumps({k: out["check_k_peak"][k] for k in ("n", "n_unsafe", "unsafe", "verdict_agree_share")}, ensure_ascii=False))
    if conv:
        print("сетка:", json.dumps(conv, ensure_ascii=False, default=float))


def cmd_rows(a):
    """часть калибровки (AWS): профили calibration_set(n) с номерами part::n_parts"""
    cset = calibration_set(a.n)
    mine = cset[a.part::a.n_parts]
    jobs = [(tag, dd, T2.point()["n"], tuple(a.mesh), False) for tag, dd in mine]
    if a.fine:
        jobs += [(tag + "_fine", dd, T2.point()["n"], (2 * a.mesh[0], 2 * a.mesh[1]), False) for tag, dd in mine[:a.fine]]
    with Pool(max(1, min(a.workers, len(jobs)))) as pool:
        rows = pool.map(run_disk, jobs)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, f"cal_rows_p{a.part:03d}.json"), "w", encoding="utf-8") as f:
        json.dump(dict(part=a.part, n_parts=a.n_parts, n=a.n, code_hash=T2.C.files_hash([os.path.join(HERE, "turb_v2.py"), __file__]),
                       rows=rows), f, ensure_ascii=False, default=float)
    print(f"часть {a.part}: {len(rows)} расчётов, ошибок {len([r for r in rows if 'error' in r])}")


def cmd_table(a):
    rows = []
    for d in a.inp:
        for p in sorted(glob.glob(os.path.join(d, "**", "cal_rows_p*.json"), recursive=True)):
            rows += json.load(open(p, encoding="utf-8"))["rows"]
    base = [r for r in rows if not r["tag"].endswith("_fine")]
    fine = {r["tag"][:-5]: r for r in rows if r["tag"].endswith("_fine")}
    conv = []
    for t, fr in fine.items():
        b = [r for r in base if r["tag"] == t]
        if b and "error" not in b[0] and "error" not in fr:
            lb, lf = b[0]["ccx"]["life_local_h"], fr["ccx"]["life_local_h"]
            conv.append(dict(tag=t, life_coarse=lb, life_fine=lf, life_rel=(lf / lb - 1) if (lb and lf) else None,
                             yr_rel=fr["ccx"]["yield_ratio_max"] / b[0]["ccx"]["yield_ratio_max"] - 1))
    path = T2.CAL_JSON if a.write else os.path.join(WORK, "turb_v2_disk_calibration_aws.json")
    out = write_calibration(base, a.q, path=path, extra=dict(mesh_convergence=conv, source_dirs=a.inp))
    print(json.dumps(dict(path=path, n=out["n_profiles"], table=out["table"]["all"], unsafe=out["check"]["n_unsafe"],
                          loo_unsafe=out["loo"]["n_unsafe"]), ensure_ascii=False, default=float))


def run_elite(job):
    g, tag, mesh, profile = job
    r = T2.evaluate(np.asarray(g, float), profile, want_geom=True)
    if "geom" not in r:
        return dict(tag=tag, error="нет геометрии")
    rows = []
    for k, dk in enumerate(r["geom"]["disks"], start=1):
        dd = {kk: (vv.tolist() if isinstance(vv, np.ndarray) else vv) for kk, vv in dk.items() if kk not in ("s100", "s120")}
        rr = run_disk((f"{tag}_d{k}", dd, T2.point()["n"], mesh, False))
        if "error" in rr:
            rows.append(dict(stage=k, error=rr["error"]))
            continue
        rows.append(dict(stage=k, inserted=dk["inserted"], T_rim_C=dk["T_rim_C"], ccx_burst=rr["ccx"]["burst"], fast_burst=dk["burst"],
                         ccx_life_h=rr["ccx"]["life_local_h"], fast_life_h=dk["life"], ccx_yr=rr["ccx"]["yield_ratio_max"],
                         ccx_gate=rr["ccx"]["gate"], verdict_ccx=bool((rr["ccx"]["life_local_h"] or float("inf")) >= T2.LIFE_H),
                         verdict_fast=bool(dk["life"] >= T2.LIFE_H), seconds=rr["seconds"]))
    return dict(tag=tag, feasible_fast=r["feasible"], stages=rows)


def check_elites(path, out_dir, workers=2, mesh=(80, 12), part=0, n_parts=1):
    """CalculiX дисков элит (100 %): ccx против быстрой оценки; part::n_parts — срез элит для задачи AWS"""
    os.makedirs(out_dir, exist_ok=True)
    d = json.load(open(path, encoding="utf-8"))
    els = d["elites"][part::n_parts]
    jobs = [(e["g"], e["id"], mesh, e.get("profile", d.get("profile", "simple"))) for e in els]
    with Pool(max(1, min(workers, len(jobs)))) as pool:
        rows = pool.map(run_elite, jobs)
    st = [s for r in rows for s in r.get("stages", []) if "error" not in s]
    summ = dict(n_elites=len(rows), n_disks=len(st), unsafe=[(r["tag"], s["stage"]) for r in rows for s in r.get("stages", [])
                                                            if "error" not in s and s["verdict_fast"] and not s["verdict_ccx"]],
                all_gates=all(s["ccx_gate"] for s in st) if st else None,
                burst_ratio=[min(s["ccx_burst"] / s["fast_burst"] for s in st), max(s["ccx_burst"] / s["fast_burst"] for s in st)] if st else None)
    summ["n_unsafe"] = len(summ["unsafe"])
    out = dict(source=os.path.basename(path), part=part, n_parts=n_parts, mesh=list(mesh), rows=rows, summary=summ)
    suffix = "" if n_parts == 1 else f"_p{part:03d}"
    with open(os.path.join(out_dir, f"ccx_{os.path.basename(path)[:-5]}{suffix}.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=float)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("calibrate")
    s.add_argument("--n", type=int, default=12)
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--mesh", type=int, nargs=2, default=[80, 12])
    s.add_argument("--q", type=float, default=Q_DEFAULT)
    s.add_argument("--conv", type=int, default=0, help="сколько профилей пересчитать на вдвое более мелкой сетке")
    s.set_defaults(fn=cmd_calibrate)
    s = sub.add_parser("rows")
    s.add_argument("--part", type=int, required=True)
    s.add_argument("--n-parts", type=int, required=True)
    s.add_argument("--n", type=int, default=48)
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--mesh", type=int, nargs=2, default=[80, 12])
    s.add_argument("--fine", type=int, default=0, help="сколько профилей части пересчитать на сетке ×2 (сходимость)")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_rows)
    s = sub.add_parser("table")
    s.add_argument("--in", dest="inp", nargs="+", required=True)
    s.add_argument("--q", type=float, default=Q_DEFAULT)
    s.add_argument("--write", action="store_true", help="записать в turb_v2_disk_calibration.json (иначе — в $EVO_OUT)")
    s.set_defaults(fn=cmd_table)
    s = sub.add_parser("elites")
    s.add_argument("--elites", required=True)
    s.add_argument("--out", default=os.path.join(WORK, "ccx_elites"))
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--mesh", type=int, nargs=2, default=[80, 12])
    s.add_argument("--part", type=int, default=0)
    s.add_argument("--n-parts", type=int, default=1)
    s.set_defaults(fn=lambda a: print(json.dumps(check_elites(a.elites, a.out, a.workers, tuple(a.mesh), a.part, a.n_parts)["summary"],
                                                 ensure_ascii=False, default=float)))
    a = ap.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
