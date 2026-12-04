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
  python3 turb_v2_ccx.py calibrate --n 24 --conv 4 --workers 2 [--mesh 160 24] [--q 0.9]  # локально (малая)
  python3 turb_v2_ccx.py rows --part P --n-parts N --n 1200 --workers $NPROC --out DIR      # часть калибровки на AWS
  python3 turb_v2_ccx.py table --in DIR [DIR ...] --n-parts N [--q 0.9] [--write]          # сборка таблицы + LOO (полнота частей)
  python3 turb_v2_ccx.py elites --elites FILE --out DIR --workers 2                        # диски элит (100 %)
  python3 turb_v2_ccx.py elites-merge --in DIR --n-parts N --elites FILE                   # сборка частей CalculiX элит (полнота)

Эталон CalculiX — сетка 160×24 (с 04.12): на 80×12 местный ресурс по ползучести не сходился (на сетке ×2 −13 % и −51 %),
на 160×24 → 320×48 — 0,2 % (проверка 04.12, профиль d000).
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
Q_DEFAULT = 1.0           # огибающая (04.12): при квантиле 0,9 быстрая оценка завышала ресурс до ×17,9 (24 профиля, сетка 160×24)
MESH_REF = (320, 48)       # эталонная сетка CalculiX (04.12): 80×12 → 160×24 ресурс −13…−51 %, 160×24 → 320×48 до −35 %


def cal_code_hash():
    """хэш всего, от чего зависят профили калибровки и расчёт: модель (turb_v2.DEP_FILES) и этот файл"""
    return T2.C.files_hash(T2.DEP_FILES + [os.path.abspath(__file__)])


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
            if rng.random() < 0.5:           # рычаги последней ступени (с 04.12): меньший диаметр и большая нагрузка обода
                for nm in ("dm_L", "phi_L", "ws_L"):
                    x[names.index(nm)] = float(rng.uniform(0, 1))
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
    near = [r["tag"] for r in rows if "error" not in r and r["ccx"].get("life_local_h") is not None
            and float(r["ccx"]["life_local_h"]) < 2 * T2.LIFE_H]
    out = dict(title="Калибровка быстрой оценки дисков турбины v2 по CalculiX (k по местному h/r)",
               n_near_threshold=len(near), near_threshold=near[:50],
               near_rule="профили с ресурсом по CalculiX < 2·25 000 ч: без них проверка по вердикту около порога ничего не проверяет",
               method=("CalculiX disk.py (CAX8, CENTRIF, поле T, обод — давлением лопаток, IN-713C, Ларсон — Миллер в узлах) против "
                       "тонкого диска disk1d.solve на тех же профилях; таблица — квантиль %.2f отношения по столбцам в ячейках h/r" % q),
               date=time.strftime("%Y-%m-%d"), quantile=q, n_profiles=len([r for r in rows if "error" not in r]),
               n_errors=len([r for r in rows if "error" in r]), table=dict(all=table), check=chk, loo=loo, check_k_peak=raw,
               domain=dict(slope_max=max((r.get("slope_max") or 0.0) for r in rows if "error" not in r),
                           rule="|dh/dr| ≤ 20 на 0,1…0,95·r_out (blade_geom.SLOPE_MAX) — проверяется в turb_v2.evaluate"),
               rows=[{k: v for k, v in r.items() if k not in ("prof", "columns")} for r in rows],
               status="оценка; малая локальная калибровка — до полной на AWS (jobs_turb_v2_ccx_cal.json)",
               code_hash=cal_code_hash())          # модель, давшая профили (ревью 04.12: файл не воспроизводился текущим кодом)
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
        json.dump(dict(part=a.part, n_parts=a.n_parts, n=a.n, code_hash=cal_code_hash(), mesh=list(a.mesh), fine=a.fine,
                       rows=rows), f, ensure_ascii=False, default=float)
    print(f"часть {a.part}: {len(rows)} расчётов, ошибок {len([r for r in rows if 'error' in r])}")


def check_cal_parts(parts, n_parts, expected_tags=None, code=None):
    """полнота и согласованность частей калибровки (AWS): номера частей = range(n_parts), у всех одни n, n_parts, code_hash
    (и равен текущему, если задан), базовые теги без повторов и равны тегам calibration_set(n). parts — [(путь, dict)].
    Возврат: отчёт с complete (до 04.12 сборка склеивала всё найденное — пропавшая часть или чужой прогон проходили молча)"""
    nums, dup_parts, ns, nps, codes = [], [], set(), set(), set()
    tags, dup_tags = set(), []
    for _, d in parts:
        pn = int(d.get("part", -1))
        if pn in nums:
            dup_parts.append(pn)
        nums.append(pn)
        ns.add(d.get("n"))
        nps.add(d.get("n_parts"))
        codes.add(d.get("code_hash"))
        for r_ in d.get("rows", []):
            t = r_["tag"]
            if t.endswith("_fine"):
                continue
            if t in tags:
                dup_tags.append(t)
            tags.add(t)
    missing = sorted(set(range(n_parts)) - set(nums))
    extra = sorted(set(nums) - set(range(n_parts)))
    rep = dict(n_files=len(parts), parts=sorted(set(nums)), missing_parts=missing, extra_parts=extra, duplicate_parts=sorted(set(dup_parts)),
               n_values=sorted(ns, key=str), n_parts_values=sorted(nps, key=str), code_hashes=sorted(codes, key=str),
               duplicate_tags=sorted(set(dup_tags))[:20], n_tags=len(tags))
    bad = bool(missing or extra or dup_parts or dup_tags or len(ns) != 1 or nps != {n_parts} or len(codes) != 1)
    if code is not None and codes != {code}:
        rep["code_mismatch"] = True
        bad = True
    if expected_tags is not None:
        exp = set(expected_tags)
        rep["tags_missing"] = sorted(exp - tags)[:20]
        rep["tags_foreign"] = sorted(tags - exp)[:20]
        bad = bad or bool(rep["tags_missing"] or rep["tags_foreign"])
    rep["complete"] = not bad
    return rep


def load_cal_parts(dirs):
    parts = []
    for d in dirs:
        for p in sorted(glob.glob(os.path.join(d, "**", "cal_rows_p*.json"), recursive=True)):
            parts.append((p, json.load(open(p, encoding="utf-8"))))
    return parts


def cmd_table(a):
    parts = load_cal_parts(a.inp)
    if not parts:
        raise SystemExit("нет файлов cal_rows_p*.json")
    n = parts[0][1].get("n")
    exp = [t for t, _ in calibration_set(int(n))] if n else None
    rep = check_cal_parts(parts, a.n_parts, exp, None if a.no_code_check else cal_code_hash())
    print("полнота частей:", json.dumps(rep, ensure_ascii=False))
    if not rep["complete"] and not a.allow_partial:
        raise SystemExit("части калибровки неполны или несогласованы (см. выше); неполный набор — только с --allow-partial")
    rows = [r for _, d in parts for r in d["rows"]]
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
    out = write_calibration(base, a.q, path=os.path.join(WORK, "turb_v2_disk_calibration_aws.json"),
                            extra=dict(mesh_convergence=conv, source_dirs=a.inp, parts_check=rep, code_hash=cal_code_hash()))
    if a.write:
        if out["n_near_threshold"] == 0 and not a.allow_no_near:
            raise SystemExit("в калибровке нет профилей с ресурсом по CalculiX < 2·25 000 ч — около порога не проверено; "
                             f"таблица записана только в {os.path.join(WORK, 'turb_v2_disk_calibration_aws.json')} (--allow-no-near — записать)")
        out = write_calibration(base, a.q, path=path, extra=dict(mesh_convergence=conv, source_dirs=a.inp, parts_check=rep,
                                                                  code_hash=cal_code_hash()))
    print(json.dumps(dict(path=path, n=out["n_profiles"], near=out["n_near_threshold"], table=out["table"]["all"],
                          unsafe=out["check"]["n_unsafe"], loo_unsafe=out["loo"]["n_unsafe"],
                          life_ratio=out["check"]["life_ratio_fast_to_ccx_range"], loo_life_ratio=out["loo"]["life_ratio_fast_to_ccx_range"]),
                     ensure_ascii=False, default=float))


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


def _life_summary(st):
    """ресурс дисков элит: наименьший по ccx, отношение быстрая/ccx (> 1 — быстрая завышает ресурс), запас по ресурсу
    с учётом запаса модели (turb_v2.disk_life_margin)"""
    lr = [s["fast_life_h"] / s["ccx_life_h"] for s in st if s.get("ccx_life_h") and math.isfinite(s["ccx_life_h"]) and s["ccx_life_h"] > 0
          and math.isfinite(s["fast_life_h"])]
    lc = [s["ccx_life_h"] for s in st if s.get("ccx_life_h") is not None]
    return dict(ccx_life_min_h=min(lc) if lc else None, life_ratio_fast_to_ccx=[min(lr), max(lr)] if lr else None,
                n_fast_over_ccx=sum(1 for x in lr if x > 1.0), disk_life_margin=T2.disk_life_margin(),
                n_ratio_over_margin=sum(1 for x in lr if x > T2.disk_life_margin()))


def merge_elite_parts(dirs, n_parts, elites_path):
    """сборка частей CalculiX элит (AWS): части 0…n_parts−1 одного файла элит, без повторов, объединение — все элиты файла;
    иначе отказ. Итог — сводка: опасных (быстрая пропустила, ccx — нет), ворота качества, разрушение, ресурс"""
    base = os.path.basename(elites_path)[:-5]
    files = []
    for d in dirs:
        files += sorted(glob.glob(os.path.join(d, "**", f"ccx_{base}_p*.json"), recursive=True))
    ids = [e["id"] for e in json.load(open(elites_path, encoding="utf-8"))["elites"]]
    seen, dup, src_bad, rows = {}, [], [], []
    for fp in files:
        d = json.load(open(fp, encoding="utf-8"))
        pn = int(d["part"])
        if pn in seen:
            dup.append(pn)
            continue
        seen[pn] = fp
        if d.get("source") != os.path.basename(elites_path) or int(d.get("n_parts", -1)) != n_parts:
            src_bad.append(pn)
        rows += d["rows"]
    tags = [r["tag"] for r in rows]
    rep = dict(n_files=len(files), parts=sorted(seen), missing_parts=sorted(set(range(n_parts)) - set(seen)),
               extra_parts=sorted(set(seen) - set(range(n_parts))), duplicate_parts=sorted(set(dup)), foreign_parts=sorted(src_bad),
               elites_missing=sorted(set(ids) - set(tags)), elites_foreign=sorted(set(tags) - set(ids)),
               elites_duplicate=sorted({t for t in tags if tags.count(t) > 1}))
    rep["complete"] = not any(rep[k] for k in ("missing_parts", "extra_parts", "duplicate_parts", "foreign_parts", "elites_missing",
                                               "elites_foreign", "elites_duplicate"))
    if not rep["complete"]:
        raise ValueError(f"части CalculiX элит неполны или несогласованы: {rep}")
    st = [s for r in rows for s in r.get("stages", []) if "error" not in s]
    errs = [(r["tag"], s.get("stage")) for r in rows for s in r.get("stages", []) if "error" in s] + [(r["tag"], None) for r in rows if "error" in r]
    summ = dict(n_elites=len(rows), n_disks=len(st), n_errors=len(errs), errors=errs[:20],
                unsafe=[(r["tag"], s["stage"]) for r in rows for s in r.get("stages", []) if "error" not in s and s["verdict_fast"]
                        and not s["verdict_ccx"]], all_gates=all(s["ccx_gate"] for s in st) if st else None,
                burst_ratio=[min(s["ccx_burst"] / s["fast_burst"] for s in st), max(s["ccx_burst"] / s["fast_burst"] for s in st)] if st else None)
    summ.update(_life_summary(st))
    summ["n_unsafe"] = len(summ["unsafe"])
    return dict(report=rep, summary=summ, rows=rows)


def check_elites(path, out_dir, workers=2, mesh=MESH_REF, part=0, n_parts=1):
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
    summ.update(_life_summary(st))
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
    s.add_argument("--n", type=int, default=24)
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--mesh", type=int, nargs=2, default=list(MESH_REF))
    s.add_argument("--q", type=float, default=Q_DEFAULT)
    s.add_argument("--conv", type=int, default=0, help="сколько профилей пересчитать на вдвое более мелкой сетке")
    s.set_defaults(fn=cmd_calibrate)
    s = sub.add_parser("rows")
    s.add_argument("--part", type=int, required=True)
    s.add_argument("--n-parts", type=int, required=True)
    s.add_argument("--n", type=int, default=1200)
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--mesh", type=int, nargs=2, default=list(MESH_REF))
    s.add_argument("--fine", type=int, default=0, help="сколько профилей части пересчитать на сетке ×2 (сходимость)")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_rows)
    s = sub.add_parser("table")
    s.add_argument("--in", dest="inp", nargs="+", required=True)
    s.add_argument("--q", type=float, default=Q_DEFAULT)
    s.add_argument("--write", action="store_true", help="записать в turb_v2_disk_calibration.json (иначе — в $EVO_OUT)")
    s.add_argument("--n-parts", type=int, required=True, help="сколько частей было в задании (полнота)")
    s.add_argument("--allow-partial", action="store_true", help="собрать неполный набор частей (отчёт полноты — в файле)")
    s.add_argument("--allow-no-near", action="store_true", help="записать, даже если нет профилей около порога ресурса")
    s.add_argument("--no-code-check", action="store_true", help="не сверять code_hash частей с текущим кодом")
    s.set_defaults(fn=cmd_table)
    s = sub.add_parser("elites")
    s.add_argument("--elites", required=True)
    s.add_argument("--out", default=os.path.join(WORK, "ccx_elites"))
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--mesh", type=int, nargs=2, default=list(MESH_REF))
    s.add_argument("--part", type=int, default=0)
    s.add_argument("--n-parts", type=int, default=1)
    s.set_defaults(fn=lambda a: print(json.dumps(check_elites(a.elites, a.out, a.workers, tuple(a.mesh), a.part, a.n_parts)["summary"],
                                                 ensure_ascii=False, default=float)))
    s = sub.add_parser("elites-merge")
    s.add_argument("--in", dest="inp", nargs="+", required=True)
    s.add_argument("--n-parts", type=int, required=True)
    s.add_argument("--elites", required=True)
    s.add_argument("--out", default=None)

    def _em(a):
        res = merge_elite_parts(a.inp, a.n_parts, a.elites)
        out = a.out or os.path.join(WORK, "ccx_" + os.path.basename(a.elites))
        with open(out, "w", encoding="utf-8") as f:
            json.dump(res, f, ensure_ascii=False, indent=1, default=float)
        print(json.dumps(dict(report=res["report"], summary=res["summary"]), ensure_ascii=False, default=float))
    s.set_defaults(fn=_em)
    a = ap.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
