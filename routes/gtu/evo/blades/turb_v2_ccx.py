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
  python3 turb_v2_ccx.py select-table --in DIR --n-parts N [--write]                        # таблица отбора q 0,99 (решение 04.12 (1))
  python3 turb_v2_ccx.py verdict --elites FILE --part P --n-parts N --workers $NPROC --profile simple|full --out DIR  # вердикт кандидатов
  python3 turb_v2_ccx.py verdict-merge --in DIR --n-parts N --elites FILE --k 4 --profile simple|full [--out-elites F]  # k прошедших на класс
  python3 turb_v2_ccx.py rim-rule --workers 4 [--write] [--rows-from <файл>]                # правило обода отбора (DISK_RIM dt4)
  python3 turb_v2_ccx.py seeds-check --workers 4 --write                                     # вторая проверка затравки

Вердикт допустимости элиты (решения владельца 04.12.2026): поле диска — disc_thermal с продувкой (d1; ротор с охлаждением
лопаток — воздух ротора по F1, 0,25 % G по F3 — d10; без него — 0,5 % G поровну — d2), огибающая d9 (центральная, «обод
горячее», h × 0,5); прочность и ресурс — disk.py 320×48 по минимальной кривой ×2 (AMS 5391); быстрая оценка — только отбор.
Эталонная сетка 640×96 — только в evo_turb_v2.py part --ccx (у первой допустимой класса) и в seeds-check (затравка); verdict и
verdict-merge — 320×48. Путь после слияния — у обоих профилей турбины (решение 04.12 вечера): файл кандидатов одного компонента
и профиля (turb2 — simple, turb_v2_elites_merged.json; turb2full — full, turb_v2_elites_full_merged.json), смешанные профили
verdict и verdict-merge не принимают (candidates_profile).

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


def check(rows, table, loo=False, q=Q_DEFAULT, life_h=None):
    """вердикт ресурса быстрой оценки против CalculiX по профилям калибровки; life_h — порог по ТИПОВОЙ кривой (по умолчанию
    25 000 ч; минимальная кривая ×2 — 50 000 ч: отношение быстрая/CalculiX от кривой не зависит)"""
    L = T2.LIFE_H if life_h is None else float(life_h)
    out = []
    for r_ in rows:
        if "error" in r_ or not r_["ccx"]["gate"]:
            continue
        tab = build_table(rows, q, exclude=r_["tag"]) if loo else table
        lf, yr, bu = fast_life(r_, tab)
        lc = r_["ccx"]["life_local_h"]
        lc = float("inf") if lc is None else float(lc)
        out.append(dict(tag=r_["tag"], ccx_life_h=lc, fast_life_h=lf, ccx_yr=r_["ccx"]["yield_ratio_max"], fast_yr=yr,
                        ccx_burst=r_["ccx"]["burst"], fast_burst=bu, verdict_ccx=bool(lc >= L), verdict_fast=bool(lf >= L),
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


def build_select(parts_dirs, n_parts, q=None, path=None):
    """таблица отбора (решение владельца 04.12 (1)): квантиль q (T2.SELECT_Q) отношения CalculiX/тонкий диск по частям калибровки AWS —
    тем же, что дали turb_v2_disk_calibration.json (теги базовых профилей и code_hash частей сверяются с файлом калибровки; профили
    calibration_set не пересчитываются: они зависят от модели, а таблица — свойство посчитанных профилей). Запас 1: быстрая оценка
    только отбирает, допустимость решает CalculiX элиты. Проверка по вердикту — при типовой кривой (25 000 ч) и минимальной ×2
    (50 000 ч по типовой), опасные — быстрая пропустила, CalculiX (320×48, местный ресурс) — нет"""
    q = T2.SELECT_Q if q is None else float(q)
    parts = load_cal_parts(parts_dirs)
    if not parts:
        raise SystemExit("нет файлов cal_rows_p*.json")
    cal = json.load(open(T2.CAL_JSON, encoding="utf-8"))
    exp = [r["tag"] for r in cal["rows"]]
    rep_ = check_cal_parts(parts, n_parts, exp, cal.get("code_hash"))
    if not rep_["complete"]:
        raise SystemExit(f"части калибровки неполны, несогласованы или не те, что у файла калибровки: {rep_}")
    rows = [r for _, d in parts for r in d["rows"] if not r["tag"].endswith("_fine")]
    fine = {r["tag"][:-5]: r for _, d in parts for r in d["rows"] if r["tag"].endswith("_fine") and "error" not in r}
    table = build_table(rows, q)
    stats = {}
    for curve in ("typical", "min2"):
        L = T2.LIFE_H * T2.life_factor(curve)
        chk = check(rows, table, loo=False, q=q, life_h=L)
        fine_bad = [c["tag"] for c in chk["cases"] if c["verdict_fast"] and c["tag"] in fine
                    and float(fine[c["tag"]]["ccx"]["life_local_h"] or float("inf")) < L]
        n_ccx_ok = sum(1 for c in chk["cases"] if c["verdict_ccx"])
        stats[curve] = dict(life_h_typical=L, n=chk["n"], n_ccx_fail=chk["n"] - n_ccx_ok, n_unsafe=chk["n_unsafe"], unsafe=chk["unsafe"][:50],
                            n_conservative_rejects=chk["n_conservative_rejects"], n_ccx_ok=n_ccx_ok,
                            verdict_agree_share=chk["verdict_agree_share"], n_fine=len(fine), n_unsafe_vs_640x96=len(fine_bad),
                            unsafe_vs_640x96=fine_bad[:50])
    out = dict(title="Таблица отбора k(h/r) дисков турбины v2 (решение владельца 04.12.2026 (1): быстрая оценка — только отбор)",
               date=time.strftime("%Y-%m-%d"), quantile=q, margin=1.0, table=dict(all=table), check=stats,
               source=dict(calibration_file="turb_v2_disk_calibration.json", calibration_file_hash=T2.cal_hash(),
                           calibration_code_hash=cal.get("code_hash"), source_dirs=cal.get("source_dirs"), parts_check=rep_,
                           n_profiles=len([r for r in rows if "error" not in r])),
               rule=("допустимость элиты решает CalculiX диска каждой элиты (turb_v2_ccx.verdict_elite); при отказе — следующая элита "
                     "ниши (evo_turb_v2.ccx_select); опасные этой таблицы ловит только CalculiX"),
               status="оценка; отбор, не вердикт", code_hash=cal_code_hash())
    path = path or os.path.join(WORK, "turb_v2_disk_select.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=float)
    return out


def cmd_select_table(a):
    path = T2.SELECT_JSON if a.write else os.path.join(WORK, "turb_v2_disk_select.json")
    os.makedirs(WORK, exist_ok=True)
    out = build_select(a.inp, a.n_parts, a.q, path)
    print(json.dumps(dict(path=path, table=out["table"]["all"]["k"], check=out["check"]), ensure_ascii=False, default=float)[:3000])


# =========================================================================== вердикт CalculiX элиты (решения владельца 04.12.2026)
TH_MESH = (80, 12)          # сетка теплового расчёта disc_thermal (поле переносится на сетку прочности билинейно по (r, ζ))
PURGE_G = 0.005             # продувка полостей диска без охлаждения ротора: 0,5 % G поровну на две грани (disc_thermal d2,
                            # PURGE_DEFAULT); у ротора с охлаждением лопаток — весь воздух ротора по F1, по F3 0,25 % G (d10)
ENV_TAGS = ("central", "rimhi", "hx05")


def _dt():
    """routes/gtu/platform/fea/disc_thermal.py (только чтение; другой поток): solve, apply_field, envelope_members"""
    fea = os.path.join(T2.GTU, "platform", "fea")
    if fea not in sys.path:
        sys.path.insert(0, fea)
    import disc_thermal as DT     # noqa: E402 — при импорте оборачивает disk.write_inp (без T_field — как раньше)
    return DT


def DT_FILE():
    return os.path.join(T2.GTU, "platform", "fea", "disc_thermal.py")


def disc_bc(dk, st, P):
    """граничные условия теплового расчёта диска ступени (disc_thermal.solve) по решениям владельца 04.12: поле с продувкой (d1);
    ротор с охлаждением лопаток — весь воздух ротора ступени по грани F1, по F3 — продувка 0,25 % G (d10); без охлаждения ротора —
    0,5 % G поровну (d2); воздух — за компрессором, без закрутки (d3); давление полости — полное за ротором ступени (нижняя
    граница: меньше плотность — меньше теплоотдача, диск горячее); конец ребра обода — T металла лопатки (d5); ребро — 0,03·Dm
    (strength_l1.disc_axial), φ замка 0,35, блиск — 1"""
    G = P["W_air"]
    cooled = bool(st["cooled"])
    if cooled:
        m1, m3 = float(st["x_rot"]) * G, 0.5 * PURGE_G * G
        flow = f"воздух ротора {st['x_rot']:.2%} G по F1, продувка {0.5 * PURGE_G:.2%} G по F3 (d10)"
    else:
        m1 = m3 = 0.5 * PURGE_G * G
        flow = f"продувка {PURGE_G:.1%} G поровну на две грани (d2)"
    blisk = not dk["inserted"]
    return dict(alloy="K418", rpm=float(P["n"]), T_cool_C=float(P["T3"]) - 273.15, p_cav_Pa=float(st["p03"]), m_face_F1_kg_s=m1,
                m_face_F3_kg_s=m3, T_platform_C=float(st["T_metal_C"]), L_att_m=0.03 * float(st["Dm"]), phi_att=1.0 if blisk else 0.35,
                purge=True, blisk=blisk, cooled_rotor=cooled, basis=dict(flow=flow))


RIM_CATS = ("inserted_cooled", "inserted_uncooled", "blisk_cooled", "blisk_uncooled")
RIM_JSON = os.path.join(HERE, "turb_v2_rim_rule.json")


def rim_cat(inserted, cooled):
    """категория правила обода: крепление лопаток (вставные — ёлочный замок φ 0,35 / блиск φ 1) × охлаждение ротора (d10 / d2) —
    те же признаки, что граничные условия вердикта (disc_bc)"""
    return ("inserted" if inserted else "blisk") + ("_cooled" if cooled else "_uncooled")


def rim_rule_set(n_per_cat=36, seed_key="turb-v2-rim-rule", n_try=4000, tb_bin=20.0):
    """диски турбины v2 для правила обода быстрой оценки (отбор): геномы — затравка и старты turb_v2_seeds.json с малым шумом
    (окрестность допустимых — там, где ищет эволюция) и варианты calibration_set; профиль simple (литьё) и full (печать — блиски);
    класс и число ступеней — из генома. Берётся каждый диск, до которого дошла оценка (допустимость не нужна: нужна область
    профилей, T лопатки и расходов). Набор стратифицирован: по категории rim_cat не больше n_per_cat, поровну по полосам T лопатки
    шириной tb_bin (по кругу от горячей полосы). Детерминирован ключом"""
    import core_local as C
    rng = C.rng_of(seed_key, n_per_cat)
    sd = json.load(open(os.path.join(HERE, "turb_v2_seeds.json"), encoding="utf-8"))
    base = [T2.upgrade_genome(s["g"]) for s in sd["seeds"]] + [T2.upgrade_genome(g) for g in sd.get("starts") or []]
    names = T2.GENE_NAMES
    pool, seen = {c: [] for c in RIM_CATS}, set()
    for k in range(n_try):
        x = np.asarray(base[k % len(base)], float).copy()
        sig = (0.0, 0.02, 0.05, 0.12)[(k // len(base)) % 4]
        if sig > 0:
            m = np.ones(len(x))
            m[[names.index("cool"), names.index("nst")]] = 0.0
            x = np.clip(x + sig * rng.standard_normal(len(x)) * m, 0.0, 1.0)
        if k % 5 == 1:                                       # другой класс охлаждения и число ступеней
            x[names.index("cool")] = float(rng.uniform(0, 1))
            x[names.index("nst")] = float(rng.uniform(0, 1))
        prof = "simple"
        if k % 3 == 0:                                       # полный профиль, печать — блиски (охлаждаемые и нет)
            prof = "full"
            x[names.index("route")] = 0.0
        elif k % 7 == 2:                                     # меньшая окружная скорость — литые блиски при D ≤ 0,50 м
            x[names.index("U")] = float(rng.uniform(0.0, 0.3))
        r = T2.evaluate(x, prof, want_geom=True, use_ref=False)
        if "geom" not in r:
            continue
        st_all = r["meta"]["stages"]
        for i, dk in enumerate(r["geom"]["disks"]):
            st = st_all[i]
            key = (round(float(dk["r"][-1]), 4), round(float(dk["h_eff"][0]), 4), round(float(st["T_metal_C"]), 1))
            if key in seen or not np.isfinite(st["T_metal_C"]):
                continue
            seen.add(key)
            dd = {kk: (vv.tolist() if isinstance(vv, np.ndarray) else vv) for kk, vv in dk.items() if kk not in ("s100", "s120")}
            sts = {kk: st[kk] for kk in ("stage", "cooled", "x_rot", "p03", "T_metal_C", "Dm")}
            pool[rim_cat(dk["inserted"], st["cooled"])].append((f"g{k:04d}_{prof[0]}_s{i + 1}", dd, sts))
    out = []
    for cat in RIM_CATS:
        bins = {}
        for item in pool[cat]:
            bins.setdefault(int(item[2]["T_metal_C"] // tb_bin), []).append(item)
        order = sorted(bins, reverse=True)
        picked, j = [], 0
        while len(picked) < n_per_cat and any(bins[b] for b in order):
            b = order[j % len(order)]
            if bins[b]:
                picked.append(bins[b].pop(0))
            j += 1
        out += [(f"{cat}_{t}", cat, dd, sts) for t, dd, sts in picked]
    return out, {c: len(v) for c, v in pool.items()}


def _rim_job(job):
    """тепловой расчёт диска (disc_thermal, сетка TH_MESH) по трём полям огибающей d9 с граничными условиями вердикта (disc_bc):
    обод (средняя плоскость, конец полотна) — как T обода быстрой оценки"""
    tag, cat, dkd, st = job
    DT = _dt()
    dk = {k: (np.asarray(v) if isinstance(v, list) else v) for k, v in dkd.items()}
    P = T2.point()
    case = disk_case(dk, float(P["n"]), tag, MESH_REF)
    bc0 = disc_bc(dk, st, P)
    mem = {"central": {}}
    mem.update(DT.envelope_members(bc0))
    row = dict(tag=tag, cat=cat, stage=int(st["stage"]), T_blade_C=float(st["T_metal_C"]), T_cool_C=float(bc0["T_cool_C"]),
               x_rot=float(st["x_rot"]), r_out=float(dk["r"][-1]), inserted=bool(dk["inserted"]), cooled=bool(st["cooled"]),
               flow=bc0["basis"]["flow"], members={})
    for tg in ENV_TAGS:
        t0 = time.time()
        wd = os.path.join(WORK, "rim_rule", tag, tg)
        try:
            th = DT.solve(dict(case, mesh=dict(nr=TH_MESH[0], nz=TH_MESH[1])), dict(bc0, **mem[tg]), workdir=wd, keep=False)
            row["members"][tg] = dict(T_rim_C=th["summary"]["T_rim_mid_C"], T_hub_C=th["summary"]["T_hub_mid_C"],
                                      gate=bool(th["quality"]["passed"]), seconds=round(time.time() - t0, 1))
        except Exception as e:                                # noqa: BLE001 — сбой пишется, а не роняет пакет
            row["members"][tg] = dict(error=str(e)[:300], gate=False)
        import shutil
        shutil.rmtree(os.path.join(WORK, "rim_rule", tag), ignore_errors=True)
    ok = all(m.get("gate") for m in row["members"].values())
    row["gate"] = ok
    row["T_rim_max_C"] = max(m["T_rim_C"] for m in row["members"].values()) if ok else None
    return row


def _upper_line(x, y):
    """верхняя опорная прямая y ≤ c0 + c1·x по точкам с наименьшей средней переоценкой (минимум c0 + c1·x̄ при c0 + c1·x_i ≥ y_i —
    задача ЛП; решение — ребро верхней выпуклой оболочки, над которым лежит x̄); одна точка или одно x — горизонталь по наибольшему"""
    x, y = np.asarray(x, float), np.asarray(y, float)
    pts = sorted(set(zip(x.tolist(), y.tolist())))
    hull = []
    for q in pts:                                            # верхняя оболочка (монотонная цепочка Эндрю)
        while len(hull) >= 2 and ((hull[-1][0] - hull[-2][0]) * (q[1] - hull[-2][1])
                                  - (hull[-1][1] - hull[-2][1]) * (q[0] - hull[-2][0])) >= 0:
            hull.pop()
        hull.append(q)
    xm = float(x.mean())
    if len(hull) < 2:
        return float(y.max()), 0.0
    for a, b in zip(hull, hull[1:]):
        if a[0] <= xm <= b[0]:
            c1 = (b[1] - a[1]) / (b[0] - a[0])
            return float(a[1] - c1 * a[0]), float(c1)
    return float(y.max()), 0.0


def rim_rule_T(c, T_blade_C, T_cool_C):
    """T обода по правилу категории c (dict c0, c1): T возд + c0 + c1·(T лопатки − T возд), не выше T лопатки"""
    return min(T_blade_C, T_cool_C + c["c0"] + c["c1"] * (T_blade_C - T_cool_C))


def build_rim_rule(rows, holdout=True):
    """правило обода по категории (крепление × охлаждение ротора): верхняя опорная прямая по данным теплового расчёта (наибольшее
    T обода из трёх полей d9) в осях «над воздухом»: T обода − T возд ≤ c0 + c1·(T лопатки − T возд) — наименьшая средняя
    переоценка при нуле недооценок на данных (_upper_line), T обода не выше T лопатки. Справочно — доля θ = (T обода − T возд) /
    (T лопатки − T возд) (её наибольшее как правило переоценивает горячие ступени до ~230 K: θ растёт к холодным малым дискам) и
    наименьшее T лопатки − T обода (форма DT_RIM). Опора — диапазон T лопатки категории. Проверка — «половина на половину»
    (прямая по чётным, проверка на нечётных и наоборот): сколько дисков горячее правила и на сколько"""
    out = {}
    for cat in RIM_CATS:
        rr = [r for r in rows if r.get("cat") == cat and r.get("gate")]
        if len(rr) < 3:
            out[cat] = dict(n=len(rr))
            continue
        tb = np.array([r["T_blade_C"] for r in rr])
        tc = np.array([r["T_cool_C"] for r in rr])
        tr = np.array([r["T_rim_max_C"] for r in rr])
        th = (tr - tc) / (tb - tc)
        dT = tb - tr
        c0, c1 = _upper_line(tb - tc, tr - tc)
        pred = np.array([rim_rule_T(dict(c0=c0, c1=c1), b, c) for b, c in zip(tb, tc)])
        e = dict(n=len(rr), c0=c0, c1=c1, T_blade_range_C=[float(tb.min()), float(tb.max())],
                 T_cool_C=sorted({round(float(x), 3) for x in tc}),
                 conservatism_K=dict(min=float((pred - tr).min()), median=float(np.median(pred - tr)), max=float((pred - tr).max())),
                 theta_max=float(th.max()), theta_min=float(th.min()), theta_median=float(np.median(th)),
                 conservatism_theta_max_K=[float(np.min(tc + th.max() * (tb - tc) - tr)), float(np.max(tc + th.max() * (tb - tc) - tr))],
                 dT_min_K=float(dT.min()), dT_max_K=float(dT.max()),
                 conservatism_dT_min_K=[float(np.min(tb - dT.min() - tr)), float(np.max(tb - dT.min() - tr))])
        if holdout:
            ho = []
            for a, b in ((0, 1), (1, 0)):
                fit, chk = np.arange(len(rr))[a::2], np.arange(len(rr))[b::2]
                if len(fit) < 2 or len(chk) == 0:
                    continue
                f0, f1 = _upper_line(tb[fit] - tc[fit], tr[fit] - tc[fit])
                ho += [float(tr[i] - rim_rule_T(dict(c0=f0, c1=f1), tb[i], tc[i])) for i in chk]
            ho = np.array(ho)
            e["holdout"] = dict(n=int(len(ho)), n_hotter_than_rule=int(np.sum(ho > 1e-9)), max_hotter_K=float(ho.max()) if len(ho) else None)
        out[cat] = e
    return out


def rim_rule(workers=2, n_per_cat=36, path=None, rows_from=None):
    """правило обода быстрой оценки (DISK_RIM "dt4"): набор rim_rule_set → тепловой расчёт (три поля d9) → build_rim_rule →
    turb_v2_rim_rule.json (path; по умолчанию — в $EVO_OUT). rows_from — файл прежнего прогона: строки теплового расчёта берутся
    из него (правило пересобирается без повтора расчёта; хэши кода и модели, время и команда расчёта — от него)"""
    t0 = time.time()
    import evo_turb_v2 as E
    prev = json.load(open(rows_from, encoding="utf-8")) if rows_from else None
    if prev is not None:
        rows, pool_n = prev["rows"], prev["pool"]
        workers, n_per_cat = prev["workers"], prev["n_per_cat"]
    else:
        jobs, pool_n = rim_rule_set(n_per_cat)
        if workers > 1:
            with Pool(min(workers, len(jobs))) as pool:
                rows = pool.map(_rim_job, jobs, chunksize=1)
        else:
            rows = [_rim_job(j) for j in jobs]
    rule = build_rim_rule(rows)
    out = dict(title="Правило обода диска турбины v2 для отбора (DISK_RIM dt4): тепловой расчёт дисков самой турбины v2",
               date=time.strftime("%Y-%m-%d"), status="оценка; правило отбора, не вердикт (вердикт — CalculiX диска каждой элиты)",
               command=prev["command"] if prev else f"turb_v2_ccx.py rim-rule --workers {workers} --n-per-cat {n_per_cat}",
               how=("диски — rim_rule_set (затравка и старты с шумом 0 / 0,02 / 0,05 / 0,12, другой класс у каждого пятого, полный "
                    "профиль с печатью у каждого третьего, малая U у части литых — блиски D ≤ 0,50 м), стратификация по категории и по "
                    "T лопатки (полосы 20 K); тепловой расчёт — disc_thermal.solve на сетке TH_MESH с граничными условиями вердикта "
                    "(disc_bc: d1/d10/d2, φ 0,35 / 1, L 0,03·Dm) по трём полям огибающей d9 (центральная, «обод горячее», h × 0,5); "
                    "T обода — средняя плоскость на конце полотна (summary.T_rim_mid_C), наибольшая из трёх; правило — верхняя опорная "
                    "прямая T обода − T возд ≤ c0 + c1·(T лопатки − T возд) по категории (build_rim_rule), не выше T лопатки"),
               th_mesh=list(TH_MESH), n_per_cat=n_per_cat, pool=pool_n, rule=rule,
               code_hash=prev["code_hash"] if prev else E.code_hash(), model_hash=prev["model_hash"] if prev else T2.model_hash(),
               seconds=prev["seconds"] if prev else round(time.time() - t0, 1), workers=workers,
               rule_rebuilt=(dict(from_file=os.path.basename(rows_from), code_hash_now=E.code_hash(),
                                  command=f"turb_v2_ccx.py rim-rule --rows-from {os.path.basename(rows_from)} --write",
                                  note="правило пересобрано из строк теплового расчёта прежнего прогона (build_rim_rule)")
                             if prev else None),
               rows=[{k: v for k, v in r.items()} for r in rows])
    path = path or os.path.join(WORK, "turb_v2_rim_rule.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(T2.C._canon(out), f, ensure_ascii=False, indent=1)
    return out


# Текучесть в вердикте диска (предложение 7 внешнего ревью, 10.12.2026): σ_Мизес/σ0,2(T) ≤ 1 при 100 % оборотов — предел тот же, что
# у 3D L3 (fea_mass/post3d.CRIT["yield_ratio_max"] = 1,0). До 10.12 вердикт смотрел только ресурс и разрушение; disk.py считает
# yield_ratio_max только по узлам не горячее таблицы σ0,2, а у in713c в materials.json σ0,2 есть лишь при 20 °C — у горячего диска
# отношение не считалось вовсе.
# Что решает (вторая поправка 10.12.2026, по прогону CalculiX трёх возвращённых турбин локально): осреднённый пик по образцу 3D L3 —
# σ_Мизес, осреднённое по объёму шара вокруг узла (среднее узловых значений элемента, вес — объём кольца 2π∫r dA; элементы с центром
# в шаре, пусто — ближайший, как post3d._avg_at), к σ0,2 при температуре узла; решает наибольшее по всем узлам сечения. Радиус шара
# R(r) = YIELD_AVG_H·t(r)/MESH_REF[1] — полтора размера элемента эталонной сетки 320×48 по толщине t(r) на радиусе узла (множитель
# post3d: R_AV_H = 1,5 размера элемента лопатки); от сетки счёта он не зависит, поэтому 320×48 и 640×96 осредняют по тому же шару.
# Этим правило отличается от L3: там R_av = R_AV_H·h своей сетки (post3d.static_eval), и у сетки fine шар меньше (lame_check.FINE_RAV_K
# = 0,65 от base); по соглашению L3 о радиусе на 640×96 решающим было бы значение при R/2 — колонка yield_sens и пометка yield_note.
# Почему не узел: у сплошного диска, толщина которого растёт от оси (axis_notch: так у всех дисков полного профиля 1008 и 1020), грань
# у оси — коническая лунка, её вершина — входящая особая точка: узел там растёт с сеткой, а вдоль грани отношение спадает на
# миллиметрах (колонка axis.faces[].face_ratio — узлы грани по расстоянию от вершины). Прежнее правило «вне зоны радиуса 0,1·t(0)
# решает узел» решалось узлом на границе зоны, и его вердикт задавал радиус зоны (оценка), а не расчёт (колонка axis.zone_sweep —
# тот узел при радиусах зоны 0,05–0,3·t(0)). Почему по всем узлам, а не только у узла наибольшего отношения (как post3d): у вершины лунки осреднённое
# у самого узла вершины меньше наибольшего рядом и от сетки зависит сильнее; поиск по всем узлам не меньше значения post3d (оно —
# колонкой) и видит второй пик. Колонки: узел (наибольшее узловое), точки интегрирования (.dat), осреднённый пик у узла наибольшего
# отношения (post3d), осреднённый пик при R/2 и 2R (чувствительность к радиусу — оценке), узел вне зоны особой точки у оси радиусом
# AXIS_ZONE_T·t(0) (прежнее правило). Числа — market/meanline_evidence_yield.json (повтор CalculiX локально, блок replay).
YIELD_RATIO_MAX = 1.0
YIELD_AVG_H = 1.5           # радиус шара осреднения — в размерах элемента эталонной сетки по толщине, t(r)/MESH_REF[1] (оценка, как post3d)
YIELD_AVG_SENS = (0.5, 2.0)  # чувствительность к радиусу: осреднённый пик при R/2 и 2R — колонки, не решают
AXIS_ZONE_T = 0.10          # зона особой точки у оси (доля толщины на оси t(0)) — только колонка «узел вне зоны» (прежнее правило), оценка
AXIS_ZONE_SWEEP = (0.05, 0.10, 0.15, 0.20, 0.30)  # «узел вне зоны» при радиусах зоны 0,05–0,3·t(0) — колонка (прежнее правило)
AXIS_FACE_T = 0.30          # узлы грани у вершины лунки до 0,3·t(0) — колонка (отношение по расстоянию от вершины)
AXIS_SLOPE_MIN = 1e-6       # dt/dr у оси (за вычетом наклона средней линии) больше этого — грань у оси вогнутая, вершина особая
YIELD_BASIS = ("σ0,2(T) = σ0,2(20 °C)·σв(T)/σв(20 °C) по таблицам materials.json (оценка: при нагреве данных σ0,2 нет; та же формула, "
               "что fea_mass/materials3d.Material.ys); таблица σ0,2 из двух и более точек — по таблице")
YIELD_RULE = ("решает осреднённый пик: наибольшее по узлам сечения σ̄/σ0,2(T узла), σ̄ — σ_Мизес, осреднённое по объёму шара радиусом "
              "R = YIELD_AVG_H·t(r)/48 вокруг узла (1,5 размера элемента эталонной сетки 320×48 по толщине t(r); среднее узловых "
              "значений элемента, вес — объём кольца); множитель 1,5 и осреднение — как у осреднённого пика 3D L3, но по всем узлам, "
              "и радиус от сетки счёта не зависит (у L3 шар — от элемента своей сетки, на 640×96 это R/2); колонки — узел, точки "
              "интегрирования, осреднённый пик у узла наибольшего отношения, при R/2 и 2R, узел вне зоны особой точки у оси; узел "
              "или осреднённый пик при R/2 (2R) выше предела при решающем в норме — пометка yield_note «условно» (оценка)")


def ys_MPa(mat, T_C):
    """σ0,2(T), МПа (скаляр или массив T): таблица ys_MPa материала, если в ней две точки и больше; иначе σ0,2(20 °C)·σв(T)/σв(20 °C)
    — оценка, как fea_mass/materials3d.Material.ys. За краем таблиц — крайнее значение (как disk.tab_interp)"""
    ys = np.asarray(mat.get("ys_MPa") or [], float)
    if ys.ndim == 2 and len(ys) > 1:
        return np.interp(T_C, ys[:, 0], ys[:, 1])
    uts = np.asarray(mat.get("uts_MPa") or [], float)
    if ys.ndim != 2 or not len(ys) or uts.ndim != 2 or not len(uts):
        raise ValueError(f"нет σ0,2 и σв материала {mat.get('key') or mat.get('name')!r}: текучесть не оценить")
    return ys[0, 1] * np.interp(T_C, uts[:, 0], uts[:, 1]) / uts[0, 1]


def axis_notch(prof, zone_t=None):
    """особая точка на оси диска (DK.Profile): диск сплошной (r[0] = 0), и грань у оси поднимается от неё — верхняя z = zc + t/2
    растёт с r или нижняя z = zc − t/2 убывает (у профиля без средней линии — dt/dr > 0 при r = 0). Грань тогда — коническая лунка,
    вершина на оси — входящая точка, материал занимает больше полупространства, упругое напряжение там не ограничено. Наклон —
    производная PCHIP (как Profile.at) или первого отрезка (linear). Возврат: None (точки нет) или dict(slope_dt_dr, t0_mm, R_mm —
    радиус зоны AXIS_ZONE_T·t(0), apex — [(r, z, грань), …] в м)"""
    zone_t = AXIS_ZONE_T if zone_t is None else float(zone_t)
    if len(prof.r) < 2 or prof.r[0] > 1e-12:
        return None
    t0, zc0, _ = prof.at(float(prof.r[0]))
    if prof.interp == "pchip":
        dt, dzc = float(prof._t.derivative()(prof.r[0])), float(prof._zc.derivative()(prof.r[0]))
    else:
        h = float(prof.r[1] - prof.r[0])
        dt, dzc = float(prof.t[1] - prof.t[0]) / h, float(prof.zc[1] - prof.zc[0]) / h
    apex = [(0.0, zc0 + 0.5 * t0, "+z")] if dzc + 0.5 * dt > AXIS_SLOPE_MIN else []
    apex += [(0.0, zc0 - 0.5 * t0, "-z")] if 0.5 * dt - dzc > AXIS_SLOPE_MIN else []
    if not apex:
        return None
    return dict(slope_dt_dr=dt, slope_zc=dzc, t0_mm=t0 * 1e3, R_mm=zone_t * t0 * 1e3, zone_t=zone_t, apex=apex)


def _elem_rings(mesh, elems):
    """по элементам CAX8: центр сечения (r, z), м; объём кольца 2π∫r dA, м³ — 3 × 3 точки Гаусса (как disk.postprocess)"""
    g = [DK.shape8(DK.G3[iq], DK.G3[jq]) for jq in range(3) for iq in range(3)]
    N = np.array([x[0] for x in g])
    dxi, deta = np.array([x[1] for x in g]), np.array([x[2] for x in g])
    w = np.array([DK.W3[iq] * DK.W3[jq] for jq in range(3) for iq in range(3)])
    xy = np.array([[mesh["nodes"][c][:2] for c in conn] for _, conn, _ in elems], float)          # e × 8 × 2
    r_q, z_q = xy[:, :, 0] @ N.T, xy[:, :, 1] @ N.T
    det = (xy[:, :, 0] @ dxi.T) * (xy[:, :, 1] @ deta.T) - (xy[:, :, 1] @ dxi.T) * (xy[:, :, 0] @ deta.T)
    dA = np.abs(det) * w
    A = dA.sum(axis=1)
    return np.stack([(dA * r_q).sum(axis=1) / A, (dA * z_q).sum(axis=1) / A], axis=1), 2.0 * np.pi * (dA * r_q).sum(axis=1)


def _ball_field(cen, vol, val, pts, R, chunk=20000):
    """осреднённое по объёму val в шарах (центр pts[i], радиус R[i]) по элементам с центром в шаре (вес — объём кольца); пустой шар —
    ближайший элемент (как post3d._avg_at). Возврат: среднее и число элементов по каждой точке"""
    from itertools import chain
    from scipy.spatial import cKDTree
    tree = cKDTree(cen)
    vv = val * vol
    avg, cnt = np.empty(len(pts)), np.empty(len(pts), int)
    for i0 in range(0, len(pts), chunk):
        P, Rc = pts[i0:i0 + chunk], R[i0:i0 + chunk]
        L = tree.query_ball_point(P, Rc)
        n = np.fromiter((len(x) for x in L), int, len(L))
        if (n == 0).any():
            near = tree.query(P[n == 0])[1]
            for j, e in zip(np.flatnonzero(n == 0), np.atleast_1d(near)):
                L[j] = [int(e)]
            n[n == 0] = 1
        idx = np.fromiter(chain.from_iterable(L), int, int(n.sum()))
        off = np.concatenate([[0], np.cumsum(n)[:-1]])
        avg[i0:i0 + len(P)] = np.add.reduceat(vv[idx], off) / np.add.reduceat(vol[idx], off)
        cnt[i0:i0 + len(P)] = n
    return avg, cnt


def yield_scan(case, res_dir, avg_h=None):
    """σ_Мизес/σ0,2(T) диска по итогам disk.py в res_dir (disk.frd, disk.dat; сетка — та же build_mesh, что у run_case); правило —
    YIELD_RULE. По узлам (STRESS, NDTEMP; узла без температуры — поле входа, как disk.postprocess). Решает осреднённый пик: у каждого
    узла σ_Мизес, осреднённое по шару радиусом R(r) = avg_h·t(r)/MESH_REF[1] (по умолчанию YIELD_AVG_H), к σ0,2 при температуре узла;
    наибольшее по узлам. Колонками: узел (node), осреднённый пик у узла наибольшего узлового отношения (peak_avg — как post3d),
    осреднённый пик при R·YIELD_AVG_SENS (sens), узел вне зоны особой точки у оси (axis.node_outside — прежнее правило), точки
    интегрирования средней плоскости развёрнутого C3D20 (ip; T — по функциям формы, как disk.postprocess). σ0,2 — ys_MPa (оценка).
    Возврат: ratio (решает) и ratio_at (r, z — мм, T — °C, σ_Мизес осреднённое и σ0,2 — МПа, R_mm, n_elems, by «осреднённый пик»);
    node, node_at; peak_avg, peak_avg_at; sens — [{k, ratio, at}]; axis — None или axis_notch с node_outside, node_outside_at и
    faces (вершина: node_max в зоне и осреднённое у вершины); ip, ip_at; avg_h, basis, rule"""
    avg_h = YIELD_AVG_H if avg_h is None else float(avg_h)
    mat = DK.load_material(case["material"])
    prof = DK.Profile(case["profile"], case.get("profile_interp", "linear"))
    mesh = DK.build_mesh(prof, int(case["mesh"]["nr"]), int(case["mesh"]["nz"]))
    frd = DK.parse_frd(os.path.join(res_dir, "disk.frd"))
    S, TN = frd["STRESS"], frd.get("NDTEMP", {})
    ids = [n for n in sorted(mesh["nodes"]) if n in S]
    if not ids:
        raise RuntimeError("в disk.frd нет напряжений узлов сетки: текучесть не оценить")
    rz = np.array([mesh["nodes"][n][:2] for n in ids], float)
    s = np.array([(S[n] + [0.0] * 6)[:6] for n in ids], float)
    vm = DK.von_mises(*s.T) / 1e6
    T = np.array([TN[n][0] if n in TN else DK.temperature_field(case, mesh["nodes"][n][0]) for n in ids], float)
    ysn = ys_MPa(mat, T)
    q = vm / ysn
    pos = {n: i for i, n in enumerate(ids)}
    el = [(eid, conn, col) for eid, conn, col in mesh["elems"] if all(c in pos for c in conn)]
    if not el:
        raise RuntimeError("в disk.frd нет напряжений узлов ни одного элемента: осреднённый пик не оценить")
    cen, vol = _elem_rings(mesh, el)
    vme = np.array([vm[[pos[c] for c in conn]].mean() for _, conn, _ in el])
    tz = np.array([prof.at(float(r))[:2] for r in rz[:, 0]])            # t(r), zc(r) на радиусе узла
    R = avg_h * tz[:, 0] / float(MESH_REF[1])

    def at(k, by="узел"):
        return dict(r_mm=float(rz[k, 0] * 1e3), z_mm=float(rz[k, 1] * 1e3), T_C=float(T[k]), vm_MPa=float(vm[k]), ys_MPa=float(ysn[k]),
                    by=by)

    def avg_at(k, a, n, kr=1.0, by="осреднённый пик"):
        return dict(r_mm=float(rz[k, 0] * 1e3), z_mm=float(rz[k, 1] * 1e3), T_C=float(T[k]), vm_MPa=float(a[k]), ys_MPa=float(ysn[k]),
                    R_mm=float(kr * R[k] * 1e3), n_elems=int(n[k]), node_ratio=float(q[k]), by=by)

    avg, n_av = _ball_field(cen, vol, vme, rz, R)
    qa = avg / ysn
    k, ka = int(np.argmax(q)), int(np.argmax(qa))
    out = dict(ratio=float(qa[ka]), ratio_at=avg_at(ka, avg, n_av), node=float(q[k]), node_at=at(k),
               peak_avg=float(qa[k]), peak_avg_at=avg_at(k, avg, n_av, by="осреднённый у узла наибольшего отношения (post3d)"),
               sens=[], axis=None, ip=None, ip_at=None, avg_h=avg_h, n_nodes=len(ids), basis=YIELD_BASIS, rule=YIELD_RULE)
    for kr in YIELD_AVG_SENS:
        a2, n2 = _ball_field(cen, vol, vme, rz, kr * R)
        q2 = a2 / ysn
        k2 = int(np.argmax(q2))
        out["sens"].append(dict(k=kr, ratio=float(q2[k2]), at=avg_at(k2, a2, n2, kr=kr, by=f"осреднённый пик при {kr:g}R")))
    notch = axis_notch(prof)
    if notch:
        t0 = notch["t0_mm"] * 1e-3
        dist = np.array([np.hypot(rz[:, 0] - r0, rz[:, 1] - z0) for r0, z0, _ in notch["apex"]])     # вершины × узлы
        dmin = dist.min(axis=0)
        faces = []
        for j, (r0, z0, face) in enumerate(notch["apex"]):
            d = dist[j]
            zf = d <= AXIS_ZONE_T * t0
            kv = int(np.argmin(d))                                   # узел вершины
            kz = int(np.flatnonzero(zf)[np.argmax(q[zf])]) if zf.any() else kv
            sg = 1.0 if face == "+z" else -1.0
            on = (np.abs(rz[:, 1] - (tz[:, 1] + 0.5 * sg * tz[:, 0])) < 1e-7) & (d <= AXIS_FACE_T * t0)   # узлы грани у вершины
            fi = np.flatnonzero(on)[np.argsort(d[on])]
            step = max(1, int(math.ceil(len(fi) / 24)))
            faces.append(dict(face=face, apex_mm=[r0 * 1e3, z0 * 1e3], node_max=float(q[kz]), node_max_at=at(kz), avg_apex=float(qa[kv]),
                              avg_apex_at=avg_at(kv, avg, n_av, by="осреднённый у вершины"),
                              face_ratio=[[float(d[i] * 1e3), float(q[i])] for i in fi[::step]],
                              face_over_1_mm=float(d[fi][q[fi] > YIELD_RATIO_MAX].max() * 1e3) if (q[fi] > YIELD_RATIO_MAX).any() else None))
        ax = dict({kk: v for kk, v in notch.items() if kk != "apex"}, faces=faces, node_outside=None, node_outside_at=None, zone_sweep=[])
        for zt in AXIS_ZONE_SWEEP:
            out_z = dmin > zt * t0
            ks = int(np.flatnonzero(out_z)[np.argmax(q[out_z])]) if out_z.any() else None
            row = dict(zone_t=zt, R_mm=zt * t0 * 1e3, node_outside=None if ks is None else float(q[ks]),
                       at=None if ks is None else at(ks, by="узел вне зоны (прежнее правило, не решает)"))
            ax["zone_sweep"].append(row)
            if zt == AXIS_ZONE_T:
                ax.update(node_outside=row["node_outside"], node_outside_at=row["at"])
        out["axis"] = ax
    dat = os.path.join(res_dir, "disk.dat")
    ips = DK.parse_dat_stress(dat) if os.path.exists(dat) else {}
    if ips:
        Tn = dict(zip(ids, T))
        Nq = np.array([DK.shape8(DK.G3[iq], DK.G3[jq])[0] for jq in range(3) for iq in range(3)])        # 9 × 8, порядок как в .dat
        E = [(eid, conn) for eid, conn, _ in mesh["elems"] if all((eid, 10 + m) in ips for m in range(9)) and all(c in Tn for c in conn)]
        if E:
            xy = np.array([[mesh["nodes"][c][:2] for c in conn] for _, conn in E], float)             # e × 8 × 2
            te = np.array([[Tn[c] for c in conn] for _, conn in E], float)                             # e × 8
            si = np.array([[ips[(eid, 10 + m)] for m in range(9)] for eid, _ in E], float)            # e × 9 × 6
            Ti = te @ Nq.T
            ri, zi = xy[:, :, 0] @ Nq.T, xy[:, :, 1] @ Nq.T
            vmi = DK.von_mises(*np.moveaxis(si, -1, 0)) / 1e6
            qi = vmi / ys_MPa(mat, Ti)
            e, m = np.unravel_index(int(np.argmax(qi)), qi.shape)
            out.update(ip=float(qi[e, m]), ip_at=dict(r_mm=float(ri[e, m] * 1e3), z_mm=float(zi[e, m] * 1e3), T_C=float(Ti[e, m]),
                                                     vm_MPa=float(vmi[e, m]), ys_MPa=float(ys_MPa(mat, Ti[e, m]))))
    return out


def verdict_disk(tag, dk, st, P, mesh=MESH_REF, th_mesh=TH_MESH, keep=False):
    """вердикт CalculiX диска (решения владельца 04.12 (1)–(4)): поле — disc_thermal с продувкой, огибающая d9 (центральная, «обод
    горячее», h × 0,5); прочность — disk.py (CAX8, CENTRIF, поле T на узлах, обод — давлением лопаток); ресурс — наименьший местный
    по огибающей, по кривой ресурса (минимальная ×2: срок / turb_v2.life_factor()); проходит при ресурсе ≥ 25 000 ч, запасе по
    разрушению ≥ turb_v2.BURST_MIN и σ_Мизес/σ0,2(T) ≤ YIELD_RATIO_MAX (yield_scan, правило YIELD_RULE: осреднённый пик по всем
    узлам, шар 1,5 размера элемента эталонной сетки по толщине; с 10.12) по всем трём полям; узел выше предела при решающем в норме —
    пометка yield_note («условно», как post3d), не отказ; осреднённый пик при R/2 или 2R (колонка yield_sens, наибольший по полям)
    выше предела при решающем в норме — тоже пометка (проход держится на радиусе шара — оценке; у L3 на сетке 640×96 шар был бы R/2);
    ворота теплового расчёта или равновесия не пройдены, текучесть не оценена — без вердикта (None)"""
    DT = _dt()
    rpm = float(P["n"])
    case = disk_case(dk, rpm, tag, mesh)
    bc0 = disc_bc(dk, st, P)
    mem = {"central": {}}
    mem.update(DT.envelope_members(bc0))
    LF = T2.life_factor()
    out = dict(stage=int(st["stage"]), cooled=bool(st["cooled"]), inserted=bool(dk["inserted"]), r_out=float(dk["r"][-1]),
               p_rim_MPa=float(dk["p_rim_MPa"]), T_blade_C=float(st["T_metal_C"]), T_rim_fast_C=float(dk["T_rim_C"]),
               fast_life_h=float(dk["life"]), flow=bc0["basis"]["flow"], members={})
    for tg in ENV_TAGS:
        bc = dict(bc0, **mem[tg])
        t0 = time.time()
        wd_th = os.path.join(WORK, "ccx_v", tag, tg, "th")
        try:
            th = DT.solve(dict(case, mesh=dict(nr=th_mesh[0], nz=th_mesh[1])), bc, workdir=wd_th, keep=keep)
            c2 = DT.apply_field(case, th, f"с продувкой, {tg}")
            wd = os.path.join(WORK, "ccx_v", tag, tg, "mech")
            res = DK.run_case(c2, workdir=wd, keep=True)
            creep = res.get("creep") if isinstance(res.get("creep"), dict) else {}
            life = creep.get("local_min_h")
            life = float("inf") if life is None else float(life)
            bu = res["burst"]["margin"] if isinstance(res.get("burst"), dict) else None
            ys = yield_scan(c2, wd)
            gate = bool(th["quality"]["passed"] and res["quality"]["passed"])
            out["members"][tg] = dict(T_rim_C=th["summary"]["T_rim_mid_C"], T_hub_C=th["summary"]["T_hub_mid_C"],
                                      T_max_C=th["summary"]["T_max_C"], life_h=life, life_curve_h=life / LF, burst=bu,
                                      life_ip_h=creep.get("local_ip_min_h"), life_section_h=creep.get("section_mean_h"),
                                      life_at=creep.get("local_at"), yield_ratio=ys["ratio"], yield_at=ys["ratio_at"],
                                      yield_ratio_node=ys.get("node"), yield_node_at=ys.get("node_at"), yield_axis=ys.get("axis"),
                                      yield_ratio_peak_avg=ys.get("peak_avg"), yield_sens=ys.get("sens"),
                                      yield_ratio_ip=ys.get("ip"), yield_ip_at=ys.get("ip_at"), gate_thermal=bool(th["quality"]["passed"]),
                                      gate_mech=bool(res["quality"]["passed"]), gate=gate, flags=th.get("flags", [])[:4],
                                      seconds=round(time.time() - t0, 1))
            if not keep:
                import shutil
                shutil.rmtree(os.path.join(WORK, "ccx_v", tag, tg), ignore_errors=True)
        except Exception as e:                                # noqa: BLE001 — сбой расчёта пишется, а не роняет пакет
            out["members"][tg] = dict(error=str(e)[:300], gate=False)
    ms = [out["members"][t] for t in ENV_TAGS]
    if any(not m.get("gate") for m in ms):
        out.update(passed=None, why="ворота расчёта не пройдены или сбой")
        return out
    lc = min(m["life_curve_h"] for m in ms)
    bu = min(m["burst"] for m in ms if m["burst"] is not None)
    yr = max(m["yield_ratio"] for m in ms)
    yr_node = max((m["yield_ratio_node"] for m in ms if m.get("yield_ratio_node") is not None), default=None)
    yr_ip = max((m["yield_ratio_ip"] for m in ms if m.get("yield_ratio_ip") is not None), default=None)
    sens = {}                                   # осреднённый пик при R/2 и 2R — наибольший по полям (чувствительность к радиусу, колонка)
    for m in ms:
        for x in m.get("yield_sens") or []:
            sens[x["k"]] = max(sens.get(x["k"], x["ratio"]), x["ratio"])
    y_ok = yr <= YIELD_RATIO_MAX
    notes = []
    if y_ok and yr_node is not None and yr_node > YIELD_RATIO_MAX:
        notes.append(f"σ/σ0,2 в узле {yr_node:.3f} > {YIELD_RATIO_MAX:g} при решающем {yr:.3f}: местная пластичность у концентратора "
                     "(условно, не решает)")
    over = [(k, v) for k, v in sorted(sens.items()) if v > YIELD_RATIO_MAX]
    if y_ok and over:
        notes.append("осреднённый пик при " + ", ".join(f"{'R/%g' % (1 / k) if k < 1 else '%gR' % k} {v:.3f}" for k, v in over)
                     + f" > {YIELD_RATIO_MAX:g} при решающем {yr:.3f}: проход по текучести держится на радиусе шара (оценка; у L3 на "
                     "сетке 640×96 шар был бы R/2) — условно, не решает")
    y_note = "; ".join(notes) or None
    # passed — по кривой ресурса (минимальная ×2 — решение владельца 04.12 (2)); passed_typical — тот же критерий по типовой кривой
    # (прежняя, колонкой: не решает, для «у скольких стало хуже»); текучесть (с 10.12) — в обоих
    y_by = max(ENV_TAGS, key=lambda t: out["members"][t]["yield_ratio"])
    out.update(life_curve_h=lc, life_h=lc * LF, life_governed_by=min(ENV_TAGS, key=lambda t: out["members"][t]["life_curve_h"]),
               burst=bu, T_rim_max_C=max(m["T_rim_C"] for m in ms), yield_ratio=yr, yield_ratio_node=yr_node, yield_ratio_ip=yr_ip,
               yield_sens=[dict(k=k, ratio=v) for k, v in sorted(sens.items())] or None,
               yield_governed_by=y_by, yield_at=out["members"][y_by]["yield_at"], yield_ratio_max=YIELD_RATIO_MAX, yield_rule=YIELD_RULE,
               yield_note=y_note,
               passed=bool(lc >= T2.LIFE_H and bu >= T2.BURST_MIN and y_ok),
               passed_typical=bool(lc * LF >= T2.LIFE_H and bu >= T2.BURST_MIN and y_ok), life_factor=LF)
    out["why"] = None if out["passed"] else "; ".join(w for w, bad in (("ресурс", lc < T2.LIFE_H), ("разрушение", bu < T2.BURST_MIN),
                                                                         ("текучесть", not y_ok)) if bad)
    return out


def _verdict_record(tag, profile, r, disks, mesh, th_mesh):
    pv = [d["passed"] for d in disks]
    pd = False if any(p is False for p in pv) else (None if any(p is None for p in pv) else True)
    passed = False if (not r["feasible"] or pd is False) else pd
    why = [f"отбор: {r['meta'].get('why')}"] if not r["feasible"] else []
    why += [f"диск {d['stage']}: {d['why']}" for d in disks if d.get("why")]
    return dict(tag=tag, profile=profile, passed=passed, passed_disks=pd, feasible_fast=bool(r["feasible"]), why_fast=r["meta"].get("why"),
                f=float(r["f"]), cool=r["meta"]["cool"], nst=r["meta"]["nst"], mesh=list(mesh), th_mesh=list(th_mesh), disks=disks,
                life_curve=T2.LIFE_CURVE, life_factor=T2.life_factor(), disk_rim=T2.DISK_RIM, disk_mode=T2.DISK_MODE,
                ccx_life_curve_min_h=min((d.get("life_curve_h") for d in disks if d.get("life_curve_h") is not None), default=None),
                ccx_life_typical_min_h=min((d.get("life_h") for d in disks if d.get("life_h") is not None), default=None),
                passed_disks_typical=(None if any(d.get("passed_typical") is None for d in disks) else all(d["passed_typical"] for d in disks)),
                ccx_burst_min=min((d.get("burst") for d in disks if d.get("burst") is not None), default=None),
                ccx_yield_ratio_max=max((d.get("yield_ratio") for d in disks if d.get("yield_ratio") is not None), default=None),
                ccx_yield_ratio_node_max=max((d.get("yield_ratio_node") for d in disks if d.get("yield_ratio_node") is not None),
                                             default=None),
                ccx_yield_sens_max={str(k): max(x["ratio"] for d in disks for x in (d.get("yield_sens") or []) if x["k"] == k)
                                    for k in sorted({x["k"] for d in disks for x in (d.get("yield_sens") or [])})} or None,
                why="; ".join(why) or None)


def verdict_elites(items, workers=1, mesh=MESH_REF, th_mesh=TH_MESH):
    """вердикт CalculiX пачки элит [(g, tag, profile)] одним пулом по всем дискам всех элит (решение владельца 04.12 (1)):
    элита допустима, только если отбор быстрой оценки пройден (q 0,99, запас 1) и каждый диск прошёл verdict_disk.
    passed: True / False / None (без вердикта — ворота расчёта); passed_disks — итог одних дисков (для разбора)"""
    pre, jobs = [], []
    for g, tag, profile in items:
        r = T2.evaluate(np.asarray(g, float), profile, want_geom=True)
        st = r["meta"].get("stages") or []
        if "geom" not in r or not st:
            pre.append((tag, profile, r, None))
            continue
        js = [(f"{tag}_d{k}", {kk: (vv.tolist() if isinstance(vv, np.ndarray) else vv) for kk, vv in dk.items() if kk not in ("s100", "s120")},
               st[k - 1], mesh, th_mesh) for k, dk in enumerate(r["geom"]["disks"], start=1)]
        pre.append((tag, profile, r, (len(jobs), len(js))))
        jobs += js
    if workers > 1 and len(jobs) > 1:
        with Pool(min(workers, len(jobs))) as pool:
            disks = pool.map(_verdict_job, jobs, chunksize=1)
    else:
        disks = [_verdict_job(j) for j in jobs]
    out = []
    for tag, profile, r, span in pre:
        if span is None:
            out.append(dict(tag=tag, profile=profile, passed=False, passed_disks=None, why="нет геометрии", feasible_fast=bool(r["feasible"])))
            continue
        out.append(_verdict_record(tag, profile, r, disks[span[0]:span[0] + span[1]], mesh, th_mesh))
    return out


def verdict_elite(g, tag, profile="simple", mesh=MESH_REF, th_mesh=TH_MESH, workers=1):
    """вердикт CalculiX одной элиты (verdict_elites)"""
    return verdict_elites([(g, tag, profile)], workers, mesh, th_mesh)[0]


def _verdict_job(job):
    tag, dkd, st, mesh, th_mesh = job
    dk = {k: (np.asarray(v) if isinstance(v, list) else v) for k, v in dkd.items()}
    return verdict_disk(tag, dk, st, T2.point(), mesh, th_mesh)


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


MESH_FINE = (640, 96)       # сетка ×2 (сходимость; калибровка 04.12: 300 профилей на 640×96)


def _check_job(job):
    kind, tag, dkd, st, mesh = job
    if kind == "frame":
        r = run_disk((tag, dkd, T2.point()["n"], mesh, False))
        if "error" in r:
            return dict(kind=kind, tag=tag, error=r["error"], passed=None, crashed=_killed(r["error"]))
        LF = T2.life_factor()
        life = r["ccx"]["life_local_h"]
        life = float("inf") if life is None else float(life)
        return dict(kind=kind, tag=tag, stage=int(st["stage"]), T_rim_C=r["T_rim_C"], life_curve_h=life / LF, burst=r["ccx"]["burst"],
                    gate=bool(r["ccx"]["gate"]), passed=bool(r["ccx"]["gate"] and life / LF >= T2.LIFE_H and (r["ccx"]["burst"] or 0) >= T2.BURST_MIN))
    dk = {k: (np.asarray(v) if isinstance(v, list) else v) for k, v in dkd.items()}
    v = verdict_disk(tag, dk, st, T2.point(), mesh, TH_MESH)
    errs = [str(m["error"]) for m in (v.get("members") or {}).values() if m.get("error")]
    return dict(kind=kind, tag=tag, stage=int(st["stage"]), T_rim_max_C=v.get("T_rim_max_C"), life_curve_h=v.get("life_curve_h"),
                burst=v.get("burst"), yield_ratio=v.get("yield_ratio"), governed_by=v.get("life_governed_by"), passed=v.get("passed"),
                why=v.get("why"),
                crashed=bool(v.get("passed") is None and any(_killed(x) for x in errs)), errors=errs[:3] or None)


def _killed(err):
    """сбой машины, а не расчёта: процесс ccx снят сигналом (код возврата < 0 — нехватка памяти, снятие; как evo_turb_v2._ccx_crashed)"""
    return "(код -" in str(err or "")


def seeds_check(path, workers=2, write=False, mesh_fine=MESH_FINE, fine_per_slab=1):
    """вторая проверка затравки, прошедшей вердикт (правило «дважды разными способами»): (а) у каждой затравки — CalculiX всех
    дисков на поле быстрой оценки (обод — правило отбора DISK_RIM, T(r) — как в калибровке; disk.py 320×48): другой способ задать поле;
    (б) выборочно, fine_per_slab затравок слоя с наименьшим ресурсом по вердикту — вердикт их диска с наименьшим ресурсом на
    сетке ×2 (640×96; сходимость). Вердикт допустимости — по-прежнему поле disc_thermal (решения 04.12 (1), (4)); --write
    записывает итоги, затравку, не прошедшую (б), убирает (итог (а) — только запись). Процессов фазы — по доступной памяти
    (evo_turb_v2.ccx_workers); расчёт, снятый сигналом (нехватка памяти), — один повтор, снят и после него — --write не пишет
    файл (сбой машины — не итог проверки). Возврат: строки по затравкам"""
    d = json.load(open(path, encoding="utf-8"))
    jobs, meta = [], []
    fine_ids = set()
    by_slab = {}
    for sd in d["seeds"]:
        by_slab.setdefault((sd["cool"], sd["nst"]), []).append(sd)
    for ss in by_slab.values():
        ss = sorted(ss, key=lambda x: (x.get("ccx_verdict") or {}).get("life_curve_min_h") or float("inf"))
        fine_ids |= {x["id"] for x in ss[:fine_per_slab]}
    for sd in d["seeds"]:
        r = T2.evaluate(np.asarray(T2.upgrade_genome(sd["g"]), float), "simple", want_geom=True)
        st = r["meta"]["stages"]
        disks = r["geom"]["disks"]
        dds = [{kk: (vv.tolist() if isinstance(vv, np.ndarray) else vv) for kk, vv in dk.items() if kk not in ("s100", "s120")} for dk in disks]
        for k, dd in enumerate(dds, start=1):
            jobs.append(("frame", f"{sd['id']}_ff_d{k}", dd, st[k - 1], MESH_REF))
        v = sd.get("ccx_verdict") or {}
        kg = min(v.get("disks") or [], key=lambda x: x.get("life_curve_h") or float("inf"), default=None)
        if kg is not None and sd["id"] in fine_ids:
            k = int(kg["stage"])
            jobs.append(("fine", f"{sd['id']}_fine_d{k}", dds[k - 1], st[k - 1], tuple(mesh_fine)))
        meta.append(sd["id"])
    import evo_turb_v2 as E
    res = []
    for ph in ("frame", "fine"):                              # фазы — отдельно: процессов не больше, чем помещается в память
        js = [j for j in jobs if j[0] == ph]                  # (640×96 — до 2,7 ГБ на ccx; 04.12 три ccx 640×96 сняты ядром по памяти)
        if not js:
            continue
        wk = E.ccx_workers(workers, js[0][4])
        if wk > 1:
            with Pool(min(wk, len(js))) as pool:
                rr = pool.map(_check_job, js, chunksize=1)
        else:
            rr = [_check_job(j) for j in js]
        rr = [_check_job(j) if x.get("crashed") else x for j, x in zip(js, rr)]   # снятый сигналом — один повтор, в один поток
        res += rr
    crashed = [x["tag"] for x in res if x.get("crashed")]
    out = []
    for sid in meta:
        fr = [x for x in res if x["kind"] == "frame" and x["tag"].startswith(sid + "_ff_")]
        fi = [x for x in res if x["kind"] == "fine" and x["tag"].startswith(sid + "_fine_")]
        sd = next(s for s in d["seeds"] if s["id"] == sid)
        v320 = next((x for x in (sd.get("ccx_verdict") or {}).get("disks", []) if fi and x["stage"] == fi[0]["stage"]), None)
        out.append(dict(id=sid, frame_field=dict(mesh=list(MESH_REF), disks=fr, passed=all(x.get("passed") for x in fr) if fr else None,
                                                 life_curve_min_h=min((x["life_curve_h"] for x in fr if x.get("life_curve_h") is not None), default=None)),
                        fine=dict(mesh=list(mesh_fine), **fi[0], ratio_to_320=(fi[0]["life_curve_h"] / v320["life_curve_h"]
                                                                                 if fi and v320 and fi[0].get("life_curve_h") and v320.get("life_curve_h") else None))
                        if fi else None))
    if write and crashed:
        # сбой машины — не итог проверки: файл не меняется (до ревью 04.12 снятый по памяти ccx 640×96 убирал затравку как не прошедшую)
        raise RuntimeError(f"seeds-check: расчёт снят сигналом и после повтора ({', '.join(crashed)}) — файл не записан; "
                           f"меньше --workers или повтор при меньшей нагрузке")
    if write:
        by = {o["id"]: o for o in out}
        keep = []
        for sd in d["seeds"]:
            o = by[sd["id"]]
            sd["ccx_check"] = dict(frame_field=o["frame_field"], fine=o["fine"],
                                   note="(а) поле быстрой оценки (обод — правило отбора DISK_RIM) — запись; (б) сетка 640×96 (выборочно) — "
                                        "не прошла (ресурс, разрушение или ворота расчёта) — убрана; сбой машины — повтор, иначе файл не пишется")
            if o["fine"] is None or o["fine"].get("passed") is True:
                keep.append(sd)
        d["removed_by_fine_mesh"] = [sd["id"] for sd in d["seeds"] if sd not in keep]
        d["seeds"] = keep
        d["ccx_check"] = dict(command="turb_v2_ccx.py seeds-check --write", mesh_fine=list(mesh_fine), fine_per_slab=fine_per_slab,
                              n_checked=len(out), frame_field_passed=sum(1 for o in out if o["frame_field"]["passed"]),
                              fine_checked=sum(1 for o in out if o["fine"] is not None),
                              fine_passed=sum(1 for o in out if o["fine"] is not None and o["fine"].get("passed") is True))
        with open(path, "w", encoding="utf-8") as f:
            json.dump(T2.C._canon(d), f, ensure_ascii=False, indent=1)
    return out


def _file_sha256(path):
    import hashlib
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def candidates_profile(d, expected=None):
    """(компонент, профиль) файла кандидатов вердикта (evo_turb_v2.py elites): профиль элиты — e.profile, иначе профиль файла,
    иначе "simple" (так verdict_part и считает элиту); компонент — e.comp, иначе comp_v2 / comp файла. Файл — одного профиля и одного
    компонента; компонент — турбина (evo_turb_v2.CONFIG["profiles"]: turb2 — simple, turb2full — full) с профилем по этой таблице;
    expected — профиль, которого ждёт задача или сборка (verdict --profile, verdict-merge --profile). Иначе ValueError (решение
    04.12 вечера, путь после слияния и для turb2full): один геном даёт в простом и полном профиле разные диски (маршрут литьё /
    печать, стенка), и отбор «первые k прошедших на класс» по смешанному файлу смешал бы два поиска"""
    import evo_turb_v2 as E
    els = d.get("elites") or []
    fp, fc = d.get("profile"), d.get("comp_v2") or d.get("comp")
    profs = {e.get("profile") or fp or "simple" for e in els} | ({fp} if fp else set()) or {"simple"}
    comps = {e.get("comp") or fc for e in els} | ({fc} if fc else set()) or {None}
    if len(profs) != 1 or len(comps) != 1:
        raise ValueError(f"смешение профилей в файле кандидатов: профили {sorted(profs)}, компоненты {sorted(comps, key=str)} — "
                         "вердикт и отбор — по файлу одного профиля (turb2 — simple, turb2full — full)")
    (prof,), (comp,) = profs, comps
    if comp is not None and E.CONFIG["profiles"].get(comp) != prof:
        raise ValueError(f"компонент {comp!r} с профилем {prof!r}: вердикт дисков — только турбина с профилем по "
                         f"evo_turb_v2.CONFIG['profiles'] {E.CONFIG['profiles']}")
    if expected is not None and prof != expected:
        raise ValueError(f"файл кандидатов профиля {prof!r} (компонент {comp!r}), а ждали {expected!r}")
    return comp, prof


def candidates_model(d):
    """модель отбора кандидатов (selection.model_hash, evo_turb_v2.py elites --reeval) — текущая, иначе ValueError до расчёта
    (ревью 10.12.2026: кандидаты 6ddd отобраны моделью до c19d2c7). Файл без записи модели (до 10.12.2026) — принимается, как
    прежде; сборщик задач (make_jobs_turb_v2.candidates_guard) пишет это в _guard.candidates"""
    mh = (d.get("selection") or {}).get("model_hash")
    if mh and mh != T2.model_hash():
        raise ValueError(f"кандидаты отобраны другой моделью (selection.model_hash {mh[:12]}…, текущая {T2.model_hash()[:12]}…) — "
                         "evo_turb_v2.py elites --reeval по архиву слияния")
    return mh


def verdict_part(path, out_dir, workers=2, mesh=MESH_REF, th_mesh=TH_MESH, part=0, n_parts=1, profile=None):
    """вердикт CalculiX кандидатов файла элит (evo_turb_v2.py elites --tries N: по классу кандидаты в порядке class_order);
    part::n_parts — срез для задачи AWS → verdict_<файл>_p<part>.json. В части — хэш кода прогона (evo_turb_v2.code_hash: модель,
    этот модуль, disc_thermal.py; до ревью 04.12 — только хэш модели), sha256 файла кандидатов, компонент и профиль: verdict_merge
    сверяет их. Файл смешанных профилей или не того профиля (profile — ждёт задача) — отказ до расчёта (candidates_profile)"""
    import evo_turb_v2 as E
    d = json.load(open(path, encoding="utf-8"))
    comp, prof = candidates_profile(d, profile)
    candidates_model(d)
    os.makedirs(out_dir, exist_ok=True)
    els = [e for e in d["elites"] if not e.get("near_feasible")][part::n_parts]
    rows = verdict_elites([(e["g"], e["id"], e.get("profile") or d.get("profile") or "simple") for e in els], workers, mesh, th_mesh)
    for e, v in zip(els, rows):
        v.update(cls=e.get("cls") or e["meta"].get("cool"), rank_in_class=e.get("rank_in_class"), comp=e.get("comp") or d.get("comp_v2") or d.get("comp"))
    out = dict(source=os.path.basename(path), source_sha256=_file_sha256(path), part=part, n_parts=n_parts, comp=comp, profile=prof,
               mesh=list(mesh), th_mesh=list(th_mesh), code_hash=E.code_hash(), model_hash=T2.model_hash(),
               dt_hash=T2.C.files_hash([DT_FILE()]), rows=rows)
    with open(os.path.join(out_dir, f"verdict_{os.path.basename(path)[:-5]}_p{part:03d}.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=float)
    return out


def verdict_merge(dirs, n_parts, elites_path, k=4, check_code=True, out_elites=None, profile=None, mesh=MESH_REF, th_mesh=TH_MESH):
    """сборка частей вердикта (полнота частей и кандидатов, как merge_elite_parts) и отбор: по классу — первые k прошедших в
    порядке rank_in_class (отвергнутую заменяет следующая элита ниши; решение владельца 04.12 (1)). Части — одного кода (code_hash
    один на все и, при check_code, равен текущему evo_turb_v2.code_hash) и по тому же содержимому файла кандидатов (source_sha256 =
    sha256 elites_path), иначе отказ (ревью 04.12: сверялись только имя файла и теги — части по другому коду или перегенерированному
    файлу с тем же именем сливались молча). Профиль (решение 04.12 вечера: путь после слияния и для turb2full): файл кандидатов —
    одного компонента и профиля (candidates_profile; profile — какой ждали: turb2 — simple, turb2full — full), у каждой части и
    строки — тот же профиль и компонент (строка без профиля — "simple", как verdict_part считает элиту без профиля), иначе отказ
    (profile_mismatch): смешанные профили не сливаются. Сетка частей — mesh / th_mesh (по умолчанию MESH_REF 320×48 и TH_MESH;
    ревью 04.12, поздний вечер: часть на другой или смешанной сетке сливалась и подписывалась «320×48»), иначе отказ (mesh_mismatch).
    Эталона 640×96 здесь нет. out_elites — файл элит с итогом вердикта: feasible = отбор И вердикт CalculiX прошёл (выбранные),
    admissible_by "ccx"; «почти допустимые» файла кандидатов (near_feasible: класс без допустимых по отбору — select_elites; в
    вердикт не идут) остаются в файле с feasible False и без вердикта, как в элитах части (elite_records)"""
    import evo_turb_v2 as E
    base = os.path.basename(elites_path)[:-5]
    files = []
    for d in dirs:
        files += sorted(glob.glob(os.path.join(d, "**", f"verdict_{base}_p*.json"), recursive=True))
    src = json.load(open(elites_path, encoding="utf-8"))
    comp, prof = candidates_profile(src, profile)
    sha = _file_sha256(elites_path)
    els = [e for e in src["elites"] if not e.get("near_feasible")]
    ids = [e["id"] for e in els]
    seen, dup, src_bad, rows, codes, sha_bad, prof_bad, mesh_bad = {}, [], [], [], set(), [], [], []
    for fp in files:
        d = json.load(open(fp, encoding="utf-8"))
        pn = int(d["part"])
        if pn in seen:
            dup.append(pn)
            continue
        seen[pn] = fp
        if d.get("source") != os.path.basename(elites_path) or int(d.get("n_parts", -1)) != n_parts:
            src_bad.append(pn)
        if d.get("source_sha256") != sha:
            sha_bad.append(pn)
        r_prof = {d.get("profile")} - {None} | {r.get("profile") or d.get("profile") or "simple" for r in d["rows"]}
        r_comp = {d.get("comp")} - {None} | {r.get("comp") for r in d["rows"]} - {None}
        if r_prof - {prof} or (comp is not None and r_comp - {comp}) or (comp is None and r_comp):
            prof_bad.append(pn)
        if (d.get("mesh") != list(mesh) or d.get("th_mesh") != list(th_mesh)
                or any(r.get("mesh") is not None and list(r["mesh"]) != list(mesh) for r in d["rows"])):
            mesh_bad.append(pn)
        codes.add(d.get("code_hash"))
        rows += d["rows"]
    tags = [r["tag"] for r in rows]
    rep = dict(n_files=len(files), parts=sorted(seen), missing_parts=sorted(set(range(n_parts)) - set(seen)),
               extra_parts=sorted(set(seen) - set(range(n_parts))), duplicate_parts=sorted(set(dup)), foreign_parts=sorted(src_bad),
               source_sha_mismatch=sorted(sha_bad), code_hashes=sorted(codes, key=str),
               code_mismatch=bool(len(codes) != 1 or (check_code and codes != {E.code_hash()})),
               comp=comp, profile=prof, profile_mismatch=sorted(prof_bad), mesh=list(mesh), th_mesh=list(th_mesh),
               mesh_mismatch=sorted(mesh_bad),
               elites_missing=sorted(set(ids) - set(tags)), elites_foreign=sorted(set(tags) - set(ids)),
               elites_duplicate=sorted({t for t in tags if tags.count(t) > 1}))
    rep["complete"] = not any(rep[k] for k in ("missing_parts", "extra_parts", "duplicate_parts", "foreign_parts", "source_sha_mismatch",
                                               "code_mismatch", "profile_mismatch", "mesh_mismatch", "elites_missing",
                                               "elites_foreign", "elites_duplicate"))
    if not rep["complete"]:
        raise ValueError(f"части вердикта CalculiX неполны или несогласованы: {rep}")
    by = {}
    for r in rows:                                    # один компонент на файл (candidates_profile) — ключ отбора — класс
        by.setdefault(r.get("cls"), []).append(r)
    chosen, summ = [], {}
    for cl, rr in sorted(by.items(), key=lambda t: str(t[0])):
        rr.sort(key=lambda r: (r.get("rank_in_class") is None, r.get("rank_in_class") or 0))
        ok = [r for r in rr if r.get("passed") is True][:k]
        chosen += [r["tag"] for r in ok]
        last = max((rr.index(r) for r in ok), default=-1)
        summ[cl] = dict(candidates=len(rr), passed=sum(r.get("passed") is True for r in rr), chosen=[r["tag"] for r in ok],
                        skipped_before_last_chosen=[dict(tag=r["tag"], why=r.get("why")) for r in rr[:last + 1] if r.get("passed") is not True],
                        rejected_by_ccx=sum(1 for r in rr if r.get("feasible_fast") and r.get("passed_disks") is False),
                        no_verdict=sum(1 for r in rr if r.get("passed") is None),
                        life_curve_min_h=[r.get("ccx_life_curve_min_h") for r in ok])
    m_txt, t_txt = "×".join(map(str, mesh)), "×".join(map(str, th_mesh))
    near = [e["id"] for e in src["elites"] if e.get("near_feasible")]
    res = dict(report=rep, k=k, chosen=chosen, by_class=summ, rows=rows, mesh=sorted({tuple(r.get("mesh") or ()) for r in rows}),
               near_feasible=near, note=f"эталона 640×96 нет: только сетка частей ({m_txt}, тепловая {t_txt})")
    if out_elites:
        vby = {r["tag"]: r for r in rows}
        sel = set(chosen)
        recs = []
        for e in src["elites"]:                       # порядок файла кандидатов; «почти допустимые» — без вердикта, недопустимы
            if e.get("near_feasible"):
                recs.append(dict(e, feasible=False, candidate=None, admissible_by="ccx", selected_by_verdict=False,
                                 ccx_verdict=None, ccx_ref=None))
                continue
            v = vby.get(e["id"])
            ok = bool(e["id"] in sel and v is not None and v.get("passed") is True and e.get("feasible_fast", True))
            recs.append(dict(e, feasible=ok, candidate=None, admissible_by="ccx", selected_by_verdict=bool(e["id"] in sel),
                             ccx_verdict=E.verdict_brief(dict(v, check="main")) if v is not None else None, ccx_ref=None))
        d_out = dict(src, elites=recs, verdict=dict(source=os.path.basename(elites_path), source_sha256=sha, k=k, n_parts=n_parts,
                                                     code_hash=next(iter(codes)), chosen=chosen, comp=comp, profile=prof,
                                                     mesh=list(mesh), th_mesh=list(th_mesh), near_feasible=near,
                                                     note=f"feasible — отбор и вердикт CalculiX {m_txt} (тепловая сетка {t_txt}; "
                                                          "эталона 640×96 нет); выбраны первые k прошедших по классу (файл одного "
                                                          "компонента и профиля); near_feasible — без вердикта, feasible False"))
        with open(out_elites, "w", encoding="utf-8") as f:
            json.dump(T2.C._canon(d_out), f, ensure_ascii=False)
        res["out_elites"] = out_elites
    return res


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
    s = sub.add_parser("select-table")
    s.add_argument("--in", dest="inp", nargs="+", required=True, help="части калибровки AWS (те же, что у файла калибровки)")
    s.add_argument("--n-parts", type=int, required=True)
    s.add_argument("--q", type=float, default=None, help="квантиль (по умолчанию turb_v2.SELECT_Q = 0,99)")
    s.add_argument("--write", action="store_true", help="записать turb_v2_disk_select.json (иначе — в $EVO_OUT)")
    s.set_defaults(fn=cmd_select_table)
    s = sub.add_parser("elites")
    s.add_argument("--elites", required=True)
    s.add_argument("--out", default=os.path.join(WORK, "ccx_elites"))
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--mesh", type=int, nargs=2, default=list(MESH_REF))
    s.add_argument("--part", type=int, default=0)
    s.add_argument("--n-parts", type=int, default=1)
    s.set_defaults(fn=lambda a: print(json.dumps(check_elites(a.elites, a.out, a.workers, tuple(a.mesh), a.part, a.n_parts)["summary"],
                                                 ensure_ascii=False, default=float)))
    s = sub.add_parser("verdict")
    s.add_argument("--elites", required=True)
    s.add_argument("--out", default=os.path.join(WORK, "ccx_verdict"))
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--mesh", type=int, nargs=2, default=list(MESH_REF))
    s.add_argument("--th-mesh", type=int, nargs=2, default=list(TH_MESH))
    s.add_argument("--part", type=int, default=0)
    s.add_argument("--n-parts", type=int, default=1)
    s.add_argument("--profile", choices=T2.PROFILES, default=None,
                   help="профиль, которого ждёт задача (turb2 — simple, turb2full — full): файл другого или смешанных — отказ до расчёта")
    s.set_defaults(fn=lambda a: print(json.dumps([dict(tag=r["tag"], passed=r["passed"], why=r.get("why"))
                                                  for r in verdict_part(a.elites, a.out, a.workers, tuple(a.mesh), tuple(a.th_mesh),
                                                                        a.part, a.n_parts, a.profile)["rows"]], ensure_ascii=False)))
    s = sub.add_parser("seeds-check")
    s.add_argument("--seeds", default=os.path.join(HERE, "turb_v2_seeds.json"))
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--write", action="store_true", help="записать ccx_check в файл затравки; не прошедшие сетку 640×96 — убрать")
    s.add_argument("--fine-per-slab", type=int, default=1, help="затравок слоя на сетке 640×96 (с наименьшим ресурсом по вердикту)")
    s.set_defaults(fn=lambda a: print(json.dumps([dict(id=o["id"], frame=o["frame_field"]["passed"], frame_min_h=o["frame_field"]["life_curve_min_h"],
                                                       fine=(o["fine"] or {}).get("passed"), fine_h=(o["fine"] or {}).get("life_curve_h"),
                                                       ratio=(o["fine"] or {}).get("ratio_to_320"))
                                                  for o in seeds_check(a.seeds, a.workers, a.write, fine_per_slab=a.fine_per_slab)],
                                                 ensure_ascii=False, default=float)))
    s = sub.add_parser("rim-rule")
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--n-per-cat", type=int, default=36)
    s.add_argument("--write", action="store_true", help="записать turb_v2_rim_rule.json рядом (иначе — в $EVO_OUT)")
    s.add_argument("--rows-from", default=None, help="строки теплового расчёта — из файла прежнего прогона (без повтора расчёта)")
    s.set_defaults(fn=lambda a: print(json.dumps(rim_rule(a.workers, a.n_per_cat, RIM_JSON if a.write else None, a.rows_from)["rule"],
                                                 ensure_ascii=False, default=float)))
    s = sub.add_parser("verdict-merge")
    s.add_argument("--in", dest="inp", nargs="+", required=True)
    s.add_argument("--n-parts", type=int, required=True)
    s.add_argument("--elites", required=True)
    s.add_argument("--k", type=int, default=4)
    s.add_argument("--out", default=None)
    s.add_argument("--out-elites", default=None, help="файл элит с итогом вердикта (feasible — вердикт CalculiX, admissible_by ccx)")
    s.add_argument("--no-code-check", action="store_true", help="не сверять code_hash частей с текущим кодом (один на все — всегда)")
    s.add_argument("--profile", choices=T2.PROFILES, default=None,
                   help="профиль, который сливаем (turb2 — simple, turb2full — full); смешанные профили — отказ всегда")

    def _vm(a):
        res = verdict_merge(a.inp, a.n_parts, a.elites, a.k, check_code=not a.no_code_check, out_elites=a.out_elites, profile=a.profile)
        out = a.out or os.path.join(WORK, "verdict_" + os.path.basename(a.elites))
        with open(out, "w", encoding="utf-8") as f:
            json.dump(res, f, ensure_ascii=False, indent=1, default=float)
        print(json.dumps(dict(report=res["report"], by_class=res["by_class"]), ensure_ascii=False, default=float))
    s.set_defaults(fn=_vm)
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
