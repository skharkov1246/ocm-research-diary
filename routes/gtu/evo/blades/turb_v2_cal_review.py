#!/usr/bin/env python3
"""Разбор калибровки дисков турбины v2 по частям AWS и холостой замер рычагов (код модели, таблица и затравка не меняются).

Что считает (всё — по частям калибровки cal_rows_p*.json и файлу turb_v2_disk_calibration.json):
  * таблица k(h/r): прежняя (24 профиля) против новой; по ячейкам h/r — квантили отношения CalculiX / тонкий диск и профиль,
    давший наибольшее (огибающая q = 1 задаётся им);
  * опасные ошибки быстрой оценки (быстрая пропустила, CalculiX < 25 000 ч): проверка, «оставь один», против сетки 640×96;
    где лежит наименьший ресурс CalculiX (ось, обод, между); сходимость сетки 320×48 → 640×96;
  * рычаги: таблица по квантилю q, запас ресурса по вердикту «оставь один» (наименьший, при котором 0 опасных) против нынешнего
    правила (наибольшее отношение быстрая/CalculiX в «оставь один»), область дисков r_out ≥ R_MIN, быстрая оценка только как
    отбор (запас 1, вердикт — CalculiX элит); для каждого — опасные, отказы, допустимость затравки (turb_v2_seeds.json) и
    допустимых элит прошлого мини-прогона (turb_v2_mini_results.json) — подменой кэша turb_v2._CAL (без правки файлов);
  * итог затравки и мини-прогона на новой таблице (если даны их файлы): допустимые по слоям, причины, «хуже/лучше» прошлых элит.

  python3 turb_v2_cal_review.py --parts DIR --old OLD_CAL.json [--seeds-run SEEDS.json] [--mini MINI_DIR] [--out FILE]

Части: S3 gtu/20261204T031932Z-f0e5/ или git (коммит 2e99137, затем удалены из ветки 81ef261):
  for i in 0 1 2 3 4 5 6 7 8 9; do git show 2e99137:routes/gtu/evo/blades/aws/turb_v2_cal_20261204T031932Z-f0e5/cal_rows_p00$i.json > DIR/cal_rows_p00$i.json; done
Прежняя таблица: git show aabd02d~1:routes/gtu/evo/blades/turb_v2_disk_calibration.json > OLD_CAL.json
Хэш модели (turb_v2.DEP_FILES) зависит от funnel/*: запускать в копии HEAD (git archive), если рабочие файлы funnel изменены.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import core_local as C     # noqa: E402
import disk1d as D1        # noqa: E402
import turb_v2 as T2       # noqa: E402
import turb_v2_ccx as TC   # noqa: E402

L = T2.LIFE_H
OUT = os.path.join(HERE, "turb_v2_cal_review.json")
QS = (0.5, 0.9, 0.99, 0.999, 1.0)
R_MIN = 0.10               # область дисков рычага G: r_out затравки и прошлых элит 0,114–0,238 м


def load_parts(d):
    rows = []
    for p in sorted(glob.glob(os.path.join(d, "**", "cal_rows_p*.json"), recursive=True)):
        rows += json.load(open(p, encoding="utf-8"))["rows"]
    base = [r for r in rows if not r["tag"].endswith("_fine") and "error" not in r and r["ccx"]["gate"]]
    fine = {r["tag"][:-5]: r for r in rows if r["tag"].endswith("_fine") and "error" not in r}
    return base, fine


def points(base):
    """столбцы, идущие в таблицу (как turb_v2_ccx.build_table): h/r, отношение ccx/тонкий диск, σ/σ0,2 ccx и тонкого, r/r_out, тег"""
    X, K, A, B, RR, TAG = [], [], [], [], [], []
    for r_ in base:
        cc = r_["columns"]
        for x, a, b, rv in zip(cc["x"], cc["ccx"], cc["fast"], cc["r"]):
            if a >= TC.YR_MIN and b > 0 and rv < 0.97 * cc["r"][-1]:
                X.append(x); K.append(a / b); A.append(a); B.append(b); RR.append(rv / cc["r"][-1]); TAG.append(r_["tag"])
    return dict(X=np.array(X), K=np.array(K), A=np.array(A), B=np.array(B), RR=np.array(RR), TAG=np.array(TAG))


def bins_report(P):
    out = []
    X, K = P["X"], P["K"]
    for lo, hi in zip(TC.X_BINS[:-1], TC.X_BINS[1:]):
        m = (X >= lo) & (X < hi)
        if not m.any():
            continue
        i = int(np.argmax(np.where(m, K, -np.inf)))
        out.append(dict(lo=lo, hi=hi, n=int(m.sum()), n_profiles=len(set(P["TAG"][m])), q={str(q): float(np.quantile(K[m], q)) for q in QS},
                        argmax=dict(tag=str(P["TAG"][i]), x=float(X[i]), r_rel=float(P["RR"][i]), ccx_yr=float(P["A"][i]), fast_yr=float(P["B"][i]))))
    return out


def table(P, q, keep=None):
    m = np.ones(len(P["X"]), bool) if keep is None else keep
    t = TC._bins(P["X"][m], P["K"][m], q)
    return dict(x=t["x"], k=t["k"])


def life_at_rel(r):
    la = r["ccx"].get("life_at") or {}
    return (la.get("r_mm", 0.0) / 1e3 / r["r_out"]) if la else None


def where(r):
    rr = life_at_rel(r)
    return "ось" if rr is not None and rr < 0.01 else ("обод" if rr is not None and rr > 0.97 else "между")


def eval_genomes(t, margin, seeds, prev):
    """допустимость затравки и прошлых элит при таблице t и запасе margin (подмена кэша turb_v2._CAL; после — сброс)"""
    T2._CAL.clear()
    T2._CAL.update(t=(np.asarray(t["x"], float), np.asarray(t["k"], float)), kpeak=D1.k_peak_cal(), margin=float(margin))
    try:
        res = {}
        for name, items in (("seeds", seeds), ("prev", prev)):
            rows = []
            for gid, cool, g, prof, f_old in items:
                r = T2.evaluate(T2.upgrade_genome(g), prof)
                st = r["meta"].get("stages") or []
                rows.append(dict(id=gid, cool=cool, f_old=f_old, f=float(r["f"]), ok=bool(r["feasible"]),
                                 why=(r["meta"].get("why") or "").split(";")[0] or None,
                                 disk_life_min_h=min((s["disk_life_h"] for s in st), default=None)))
            res[name] = dict(n=len(rows), feasible=sum(x["ok"] for x in rows), by_class={c: sum(1 for x in rows if x["ok"] and x["cool"] == c)
                                                                                         for c in T2.COOL_NAMES},
                             worse=sum(1 for x in rows if x["f"] < x["f_old"] - 1e-9), better=sum(1 for x in rows if x["f"] > x["f_old"] + 1e-9),
                             why=sorted({x["why"] for x in rows if not x["ok"]}, key=str), rows=rows)
        return res
    finally:
        T2._CAL.clear()


def verdict_stats(chk, loo, lc, fine_life, margin=None):
    """опасные ошибки и отказы быстрой оценки при запасе margin (чистая функция — проверяется тестом на FIXTURE).
    chk — быстрая оценка с полной таблицей по профилям, ч; loo — быстрая без этого профиля в таблице («оставь один»; только
    отказавшие по CalculiX), ч; lc — CalculiX 320×48 (местный), ч; fine_life — CalculiX 640×96 (часть профилей), ч.
    margin=None — запас по вердикту «оставь один»: наименьший, при котором в «оставь один» 0 опасных (+1e-9 — граница не опасна).
    «Опасный» — быстрая ≥ запас × 25 000 ч, а CalculiX < 25 000 ч"""
    m_v = max([1.0] + [v / L for v in loo.values()]) * (1 + 1e-9)
    m_ = m_v if margin is None else float(margin)
    ok_ccx = [k for k in chk if lc[k] >= L]
    out = dict(margin=m_, margin_rule="вердикт «оставь один»" if margin is None else "задан", margin_verdict_loo=m_v, n=len(chk),
               n_ccx_fail=sum(1 for k in chk if lc[k] < L), n_ccx_ok=len(ok_ccx),
               unsafe_check=[k for k in chk if chk[k] >= m_ * L and lc[k] < L], unsafe_loo=[k for k in loo if loo[k] >= m_ * L],
               unsafe_vs_640x96=[k for k, lf in fine_life.items() if k in chk and chk[k] >= m_ * L and lf < L],
               conservative_rejects=sum(1 for k in ok_ccx if chk[k] < m_ * L),
               verdict_agree=float(np.mean([(chk[k] >= m_ * L) == (lc[k] >= L) for k in chk])))
    for k in ("unsafe_check", "unsafe_loo", "unsafe_vs_640x96"):
        out["n_" + k] = len(out[k])
    return out


def variant(name, base, fine, P, lc, seeds, prev, q=None, t_given=None, margin=None, keep_tags=None):
    """margin=None — запас по вердикту «оставь один» (наименьший, при котором 0 опасных; +1e-9 — граница не опасна)"""
    t0 = time.time()
    if keep_tags is not None:
        base = [r for r in base if r["tag"] in keep_tags]
        fine = {k: v for k, v in fine.items() if k in keep_tags}
        km = np.array([t in keep_tags for t in P["TAG"]])
    else:
        km = None
    t = t_given or table(P, q, km)
    fail = [r for r in base if lc[r["tag"]] < L]
    chk = {r["tag"]: TC.fast_life(r, t)[0] for r in base}
    if t_given is None:
        loo = {}
        for r in fail:
            m = (P["TAG"] != r["tag"]) if km is None else (km & (P["TAG"] != r["tag"]))
            loo[r["tag"]] = TC.fast_life(r, table(P, q, m))[0]
    else:
        loo = {r["tag"]: chk[r["tag"]] for r in fail}            # заданная таблица — «оставь один» не строится
    st = verdict_stats(chk, loo, lc, {k: float(fr["ccx"]["life_local_h"]) for k, fr in fine.items()}, margin)
    m_, ok_ccx = st["margin"], [k for k in chk if lc[k] >= L]
    drivers = sorted(loo, key=lambda k: -loo[k])[:5]
    rb = {r["tag"]: r for r in base}
    out = dict(name=name, q=q, table=t, **st,
               loo_drivers=[dict(tag=k, fast_over_L=loo[k] / L, ccx_life_h=lc[k], where=where(rb[k]), r_out=rb[k]["r_out"],
                                 ccx_yr=rb[k]["ccx"]["yield_ratio_max"]) for k in drivers])
    out["eval"] = eval_genomes(t, m_, seeds, prev)
    out["seconds"] = round(time.time() - t0, 1)
    e = out["eval"]
    print("%-46s m=%-10.4g опасных: %d/%d/%d (проверка/LOO/640×96), отказов %d из %d; затравка %d/%d, прошлые элиты %d/%d" % (
        name, m_, out["n_unsafe_check"], out["n_unsafe_loo"], out["n_unsafe_vs_640x96"], out["conservative_rejects"], len(ok_ccx),
        e["seeds"]["feasible"], e["seeds"]["n"], e["prev"]["feasible"], e["prev"]["n"]), flush=True)
    return out


def mesh_report(base, fine, lc, chk_new):
    rb = {r["tag"]: r for r in base}
    rows = []
    for k, fr in fine.items():
        b = rb.get(k)
        if not b:
            continue
        lb, lf = float(b["ccx"]["life_local_h"]), float(fr["ccx"]["life_local_h"])
        ib, if_ = b["ccx"].get("life_ip_h"), fr["ccx"].get("life_ip_h")
        sb, sf = b["ccx"].get("life_section_h"), fr["ccx"].get("life_section_h")
        rows.append(dict(tag=k, life_320=lb, life_640=lf, rel=lf / lb - 1, ip_rel=(if_ / ib - 1) if (ib and if_) else None,
                         sec_rel=(sf / sb - 1) if (sb and sf) else None, where=where(b), fast_new=chk_new.get(k)))
    rel = np.array([r["rel"] for r in rows])
    ip = np.array([r["ip_rel"] for r in rows if r["ip_rel"] is not None])
    sec = np.array([r["sec_rel"] for r in rows if r["sec_rel"] is not None])
    flips = [r for r in rows if r["life_320"] >= L > r["life_640"]]
    big = [r for r in rows if r["rel"] < -0.3]
    return dict(n=len(rows), life_rel_range=[float(rel.min()), float(rel.max())], life_rel_q05_q50_q95=[float(np.quantile(rel, q)) for q in (0.05, 0.5, 0.95)],
                n_abs_gt_6pct=int((np.abs(rel) > 0.06).sum()), n_abs_gt_10pct=int((np.abs(rel) > 0.10).sum()),
                ip_rel_range=[float(ip.min()), float(ip.max())], ip_rel_q50=float(np.median(ip)),
                section_rel_range=[float(sec.min()), float(sec.max())],
                verdict_flips=[dict(tag=r["tag"], life_320=r["life_320"], life_640=r["life_640"], where=r["where"], fast_new=r["fast_new"]) for r in flips],
                rel_lt_m30pct=dict(n=len(big), where={w: sum(1 for r in big if r["where"] == w) for w in ("ось", "между", "обод")}),
                note=("местный ресурс CalculiX (наименьший по узлам) — величина в особой точке: на сетке ×2 падает; ресурс в точках "
                      "интегрирования тоже; средний по сечению — сходится"))


def seeds_run_report(path):
    d = json.load(open(path, encoding="utf-8"))
    return dict(file=os.path.basename(path), date=d.get("date"), n_seeds=len(d.get("seeds", [])), not_found=d.get("not_found"),
                counts={k: dict(feasible_found=v["feasible_found"], evals=v["evals"], why=sorted(set(v.get("why_best_infeasible") or []), key=str))
                        for k, v in d.get("counts", {}).items()},
                evals_total=sum(v["evals"] for v in d.get("counts", {}).values()), seconds=d.get("seconds"), workers=d.get("workers"),
                code_hash_turb_v2=d.get("code_hash_turb_v2"))


def mini_report(d):
    m = json.load(open(os.path.join(d, "mini_results.json"), encoding="utf-8"))
    comps = {}
    for c, v in m["comps"].items():
        comps[c] = dict(n_evals_me=v["n_evals_me"], cells_total=v["cells_total"], cells_filled=v["cells_filled"],
                        feasible_cells=v["after_cma"].get("feasible_cells"), feasible_by_cool=v["after_cma"].get("feasible_by_cool"),
                        by_class=v["after_cma"].get("by_class"), why_nearest={cl: x.get("why_nearest") for cl, x in (v.get("classes") or {}).items()},
                        ms_per_eval_cpu=v["ms_per_eval_cpu"], eval_errors=v.get("eval_errors"), ok_share_islands=v.get("ok_share_islands"),
                        seconds=v["seconds"], merge_complete=v["merge_report"]["complete"])
    return dict(command=m.get("command"), date=m.get("date"), code_hash=m.get("code_hash"), config_hash=m.get("config_hash"),
                disk_cal=m.get("disk_cal"), p_local=m.get("p_local"), workers=m.get("workers"), seconds=m.get("seconds"), comps=comps,
                compare_prev=m.get("compare_prev"))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", required=True)
    ap.add_argument("--old", required=True, help="прежний turb_v2_disk_calibration.json (24 профиля)")
    ap.add_argument("--seeds-run", default=None)
    ap.add_argument("--mini", default=None)
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args(argv)
    t0 = time.time()
    cal = json.load(open(T2.CAL_JSON, encoding="utf-8"))
    old = json.load(open(a.old, encoding="utf-8"))
    base, fine = load_parts(a.parts)
    P = points(base)
    lc = {r["tag"]: float(r["ccx"]["life_local_h"]) for r in base}
    rb = {r["tag"]: r for r in base}
    fails = [r for r in base if lc[r["tag"]] < L]
    yr = np.array([r["ccx"]["yield_ratio_max"] for r in base])
    sd = json.load(open(os.path.join(HERE, "turb_v2_seeds.json"), encoding="utf-8"))
    seeds = [(s["id"], s["cool"], s["g"], "simple", s["f"]) for s in sd["seeds"]]
    pm = json.load(open(os.path.join(HERE, "turb_v2_mini_results.json"), encoding="utf-8"))
    prev = [(e["id"], e["meta"]["cool"], e["g"], e.get("profile") or ("simple" if c == "turb2" else "full"), e["f"])
            for c in ("turb2", "turb2full") for e in pm["comps"][c]["elites"] if e["feasible"]]
    told = dict(x=old["table"]["all"]["x"], k=old["table"]["all"]["k"])
    m_old = max([1.0] + [old[k]["life_ratio_fast_to_ccx_range"][1] for k in ("check", "loo")])
    small = {r["tag"] for r in base if r["r_out"] >= R_MIN}

    def summ(c):
        return {k: c[k] for k in ("n", "n_unsafe", "unsafe", "n_conservative_rejects", "verdict_agree_share", "yr_ratio_range",
                                  "life_ratio_fast_to_ccx_range")}
    out = dict(
        title="Турбина v2: разбор калибровки дисков AWS (1200 профилей) и холостой замер рычагов",
        date=time.strftime("%Y-%m-%d"), status="разбор и холостой замер; модель, таблица и затравка не менялись",
        command=("turb_v2_cal_review.py --parts <части %s> --old <%s>" % (os.path.basename(os.path.normpath(a.parts)), os.path.basename(a.old))
                 + (" --seeds-run <%s>" % os.path.basename(a.seeds_run) if a.seeds_run else "")
                 + (" --mini <%s>" % os.path.basename(os.path.normpath(a.mini)) if a.mini else "")),
        inputs=dict(calibration=os.path.basename(T2.CAL_JSON), calibration_file_hash=T2.cal_hash(), calibration_code_hash=cal.get("code_hash"),
                    parts_code_hashes=(cal.get("parts_check") or {}).get("code_hashes"), source_dirs=cal.get("source_dirs"),
                    cal_code_hash_now=TC.cal_code_hash(), model_hash_now=T2.model_hash(),
                    code_matches_calibration=bool(TC.cal_code_hash() == cal.get("code_hash")),
                    old_calibration=dict(n_profiles=old["n_profiles"], command=old.get("command"), source="git aabd02d~1")),
        table_24=dict(x=told["x"], k=told["k"], margin=m_old, source="git aabd02d~1:routes/gtu/evo/blades/turb_v2_disk_calibration.json → table.all; "
                      "запас — max(check, loo).life_ratio_fast_to_ccx_range[1] (мини 04.12, turb_v2_mini_results.json)"),
        table_1200=dict(x=cal["table"]["all"]["x"], k=cal["table"]["all"]["k"], margin=T2.disk_life_margin()),
        old_vs_new={name: dict(n_profiles=c["n_profiles"], check=summ(c["check"]), loo=summ(c["loo"]), k_peak=summ(c["check_k_peak"]),
                               n_near_threshold=c.get("n_near_threshold"),
                               margin=max([1.0] + [c[k]["life_ratio_fast_to_ccx_range"][1] for k in ("check", "loo")]))
                    for name, c in (("24", old), ("1200", cal))},
        bins=bins_report(P), n_points=int(len(P["X"])),
        ccx=dict(n=len(base), fail_lt_25000=len(fails), lt_50000=sum(1 for v in lc.values() if v < 2 * L),
                 fail_where={w: sum(1 for r in fails if where(r) == w) for w in ("ось", "между", "обод")},
                 yr_gt_1=int((yr > 1).sum()), yr_gt_2=int((yr > 2).sum()), fail_yr_gt_1=sum(1 for r in fails if r["ccx"]["yield_ratio_max"] > 1),
                 r_out_range=[min(r["r_out"] for r in base), max(r["r_out"] for r in base)], r_out_lt_R_MIN=len(base) - len(small)),
        loo_unsafe=[dict(tag=k, ccx_life_h=lc[k], loo_fast_life_h=next(c["fast_life_h"] for c in cal["loo"]["cases"] if c["tag"] == k),
                         check_fast_life_h=next(c["fast_life_h"] for c in cal["check"]["cases"] if c["tag"] == k), where=where(rb[k]),
                         r_out=rb[k]["r_out"], p_rim_MPa=rb[k]["p_rim_MPa"], ccx_yr=rb[k]["ccx"]["yield_ratio_max"],
                         life_section_h=rb[k]["ccx"].get("life_section_h"), life_at=rb[k]["ccx"].get("life_at")) for k in cal["loo"]["unsafe"]],
    )
    chk_new = {c["tag"]: c["fast_life_h"] for c in cal["check"]["cases"]}
    out["mesh"] = mesh_report(base, fine, lc, chk_new)
    V = []
    V.append(variant("A: q 1, запас max LOO (нынешнее)", base, fine, P, lc, seeds, prev, q=1.0, margin=T2.disk_life_margin()))
    for q in (1.0, 0.999, 0.99, 0.9):
        V.append(variant(f"B: q {q}, запас по вердикту LOO", base, fine, P, lc, seeds, prev, q=q))
    V.append(variant("F: таблица 24, запас 1,109 (мини 04.12)", base, fine, P, lc, seeds, prev, t_given=told, margin=m_old))
    V.append(variant("F2: таблица 24, запас по вердикту", base, fine, P, lc, seeds, prev, t_given=told))
    for q in (1.0, 0.999, 0.99):
        V.append(variant(f"G: r_out ≥ {R_MIN} м, q {q}, запас по вердикту", base, fine, P, lc, seeds, prev, q=q, keep_tags=small))
    for q in (0.9, 0.99, 0.999):
        V.append(variant(f"H: отбор q {q}, запас 1 (вердикт — CalculiX элит)", base, fine, P, lc, seeds, prev, q=q, margin=1.0))
    out["levers"] = V
    out["levers_note"] = ("запас по вердикту — наименьший, при котором в «оставь один» 0 опасных; «опасный» — быстрая ≥ запас × 25 000 ч, "
                          "CalculiX (320×48, местный) < 25 000 ч; затравка — 15 геномов turb_v2_seeds.json (найдены при таблице 24), прошлые "
                          "элиты — допустимые элиты turb_v2_mini_results.json (13)")
    if a.seeds_run:
        out["seeds_run"] = seeds_run_report(a.seeds_run)
    if a.mini:
        out["mini"] = mini_report(a.mini)
    out["seconds"] = round(time.time() - t0, 1)
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(C._canon(out), f, ensure_ascii=False, indent=1)
    print("→", a.out, "за", out["seconds"], "с")


if __name__ == "__main__":
    main()
