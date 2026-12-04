#!/usr/bin/env python3
"""Агрегаты по артефактам SU2 факторного перебора v2 (s3_aggregates_v2_to_request, пункты 1-7).

Запуск: python3 s3_aggregates_v2.py <каталог_скачанного> <выход.json> [сводка_v2.json]

<каталог_скачанного> — локальная копия префикса прогона: подкаталоги <run_id>/su2-fact2-*/ и
<run_id>/_attempt2/su2-fact2-*/. Если одна задача есть в нескольких копиях, берётся копия с _DONE.json
(exit_code 0) и самым поздним t_end. Сводка v2 (rows/verdict/repeat) по умолчанию ищется рядом со скриптом.
Только чтение входных данных; в выход не пишутся ключи, номера аккаунтов, имена бакетов.
"""
import csv
import glob
import json
import math
import os
import re
import sys
import time

RUN_MAIN = "20261203T190458Z-379b"
WHEEL_DIR = {"core130": "c130", "kv3_stage1": "kv3"}
WHEEL_FULL = {v: k for k, v in WHEEL_DIR.items()}
LABEL_RE = re.compile(r"^(c\d\d)_(c130|kv3)_r(\d)$")
HIST_COLS = ("Avg_Massflow(inlet)", "Avg_Massflow(outlet)", "PRTT", "TotTotEff", "Avg CFL", "LinSolRes",
             "LinSolResTurb")
SCREEN_ITER = re.compile(r"^\|\s*(\d+)\|")


def jload(p):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def fin(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def slope_per_100(vals):
    """Как sweep_ramp.slope_per_100: МНК-наклон по индексу строки, x100 (порядков на 100 итераций)."""
    if len(vals) < 10 or not all(fin(v) for v in vals):
        return None
    n = len(vals)
    mx, my = (n - 1) / 2, sum(vals) / n
    sxx = sum((x - mx) ** 2 for x in range(n))
    return 100 * sum((x - mx) * (y - my) for x, y in zip(range(n), vals)) / sxx


# ------------------------------------------------------------------------------------------- выбор копий задач
def choose_jobs(root):
    cands = {}
    for d in sorted(glob.glob(os.path.join(root, "*", "su2-fact2-*")) +
                    glob.glob(os.path.join(root, "*", "_attempt2", "su2-fact2-*"))):
        if not os.path.isdir(d):
            continue
        job = os.path.basename(d)
        rel = os.path.relpath(d, root)
        done_p = os.path.join(d, "_DONE.json")
        done = None
        if os.path.isfile(done_p):
            try:
                done = jload(done_p)
            except (OSError, ValueError):
                done = None
        cands.setdefault(job, []).append({
            "copy": rel, "has_done": done is not None,
            "exit_code": done.get("exit_code") if done else None,
            "attempt": done.get("attempt") if done else None,
            "t_end": done.get("t_end") if done else None,
            "itype": done.get("itype") if done else None,
            "_dir": d})
    chosen = {}
    for job, lst in cands.items():
        ok = [c for c in lst if c["has_done"] and c["exit_code"] == 0]
        pick = max(ok, key=lambda c: c["t_end"] or 0) if ok else None
        chosen[job] = pick
    return cands, chosen


def index_runs(chosen, root):
    runs = {}
    for job, c in chosen.items():
        if not c:
            continue
        for d in sorted(glob.glob(os.path.join(c["_dir"], "c*_*_r*"))):
            m = LABEL_RE.match(os.path.basename(d))
            if not m or not os.path.isdir(d):
                continue
            fr = os.path.join(d, "fact_record.json")
            ss = os.path.join(d, "sweep_summary.json")
            runs[os.path.basename(d)] = {
                "label": os.path.basename(d), "combo": m.group(1), "wheel": WHEEL_FULL[m.group(2)],
                "rep": int(m.group(3)), "job": job, "dir": d, "rel": os.path.relpath(d, root),
                "fact": jload(fr) if os.path.isfile(fr) else None,
                "sweep": jload(ss) if os.path.isfile(ss) else None}
    return runs


def mesh_of_job(job):
    return job.split("-")[3]


# ---------------------------------------------------------------------------------------------- p1
def p1(runs, summary):
    out = {"source": "<copy>/<job>/<label>/fact_record.json (mesh, field_before_nan, field)",
           "notes": []}
    mism = [x for x in (summary.get("repeat", {}).get("mismatched") or [])]
    pairs = []
    for lab in mism:
        m = LABEL_RE.match(lab)
        combo, wd = m.group(1), m.group(2)
        ent = {"combo": combo, "wheel": WHEEL_FULL[wd]}
        vals = {}
        for r in (1, 2):
            rr = runs.get(f"{combo}_{wd}_r{r}")
            fa = rr and rr["fact"]
            if not fa:
                ent[f"r{r}"] = None
                ent[f"r{r}_reason"] = "нет fact_record.json в выбранной копии"
                continue
            mesh = fa.get("mesh") or {}
            ent[f"r{r}"] = {"md5": mesh.get("md5"), "NPOIN": mesh.get("NPOIN"), "mesh_dir": mesh.get("dir"),
                            "job": rr["job"], "itype": fa.get("itype"), "az": fa.get("az"),
                            "verdict": fa.get("verdict"), "iters_total": fa.get("iters_total")}
            vals[r] = (mesh.get("md5"), mesh.get("NPOIN"))
        if 1 in vals and 2 in vals:
            ent["md5_equal"] = vals[1][0] == vals[2][0]
            ent["NPOIN_equal"] = vals[1][1] == vals[2][1]
            ent["itype_equal"] = ent["r1"]["itype"] == ent["r2"]["itype"]
        pairs.append(ent)
    out["repeat_mismatched_mesh"] = pairs
    out["repeat_mismatched_summary"] = {
        "n_pairs": len(pairs),
        "md5_all_equal": all(p.get("md5_equal") for p in pairs) if pairs else None,
        "NPOIN_all_equal": all(p.get("NPOIN_equal") for p in pairs) if pairs else None,
        "distinct_md5": sorted({p[f"r{r}"]["md5"] for p in pairs for r in (1, 2) if p.get(f"r{r}")}),
        "itype_pairs": sorted({f"{p['r1']['itype']}|{p['r2']['itype']}" for p in pairs
                               if p.get("r1") and p.get("r2")})}

    keys = ("bad", "T_min_K", "T_max_K", "M_abs_max", "rho_max_over_median")
    div = []
    n_null = 0
    for lab in sorted(runs):
        fa = runs[lab]["fact"]
        if not fa or fa.get("verdict") != "diverged":
            continue
        fb = fa.get("field_before_nan")
        e = {"label": lab, "job": runs[lab]["job"], "verdict_step": fa.get("verdict_step"),
             "iter_of_stop": (fa.get("divergence") or {}).get("iter_of_stop")}
        if isinstance(fb, dict):
            e.update({k: fb.get(k) for k in keys})
            e["points"], e["bad_frac"], e["file"], e["ok"] = fb.get("points"), fb.get("bad_frac"), \
                fb.get("file"), fb.get("ok")
            miss = [k for k in keys if k not in fb]
            if miss:
                e["missing_keys"] = miss
            if "error" in fb:
                e["error"] = fb["error"]
        else:
            n_null += 1
            e.update({k: None for k in keys})
            e["null_reason"] = ("field_before_nan = null в fact_record: в шаге с NaN не было рестарта перед NaN "
                                "(divergence.restart_before_nan отсутствует) — поле не проверялось")
        div.append(e)
    out["diverged_field_before_nan"] = div
    bads = [d for d in div if d.get("bad") is not None]
    out["diverged_summary"] = {
        "n_diverged": len(div), "n_with_field_before_nan": len(bads), "n_null": n_null,
        "n_ok_true": sum(1 for d in bads if d.get("ok") is True),
        "T_min_K_min": min((d["T_min_K"] for d in bads if fin(d.get("T_min_K"))), default=None),
        "T_max_K_max": max((d["T_max_K"] for d in bads if fin(d.get("T_max_K"))), default=None),
        "M_abs_max_max": max((d["M_abs_max"] for d in bads if fin(d.get("M_abs_max"))), default=None),
        "rho_max_over_median_max": max((d["rho_max_over_median"] for d in bads
                                        if fin(d.get("rho_max_over_median"))), default=None)}
    nr1 = sum(1 for d in div if d["label"].endswith("_r1"))
    out["notes"].append(f"В запросе «58 расхождений»; в данных diverged = {len(div)} расчётов (оба колеса, оба повтора: "
                        f"r1 = {nr1}, r2 = {len(div) - nr1}; 58 — число на один повтор). Дано по всем {len(div)}.")

    fld = {}
    for combo in ("c09", "c40"):
        for wd in ("c130", "kv3"):
            for r in (1, 2):
                lab = f"{combo}_{wd}_r{r}"
                rr = runs.get(lab)
                fa = rr and rr["fact"]
                if not fa:
                    fld[lab] = {"field": None, "reason": "нет fact_record.json"}
                    continue
                fld[lab] = {"verdict": fa.get("verdict"), "job": rr["job"], "copy": rr["rel"],
                            "field": fa.get("field"),
                            "field_before_nan": fa.get("field_before_nan")}
                if fa.get("field") is None:
                    fld[lab]["reason"] = "field = null в fact_record"
    out["field_c09_c40"] = fld
    return out


# ---------------------------------------------------------------------------------------------- p2
def p2(runs):
    out = {"source": "<copy>/<job>/<label>/sweep_summary.json (steps[-1].gate/metrics, divergence, rho_first)",
           "notes": ["stuck: берётся буквально steps[-1]; если последний шаг — порция с rows=0 (timeout), его gate "
                     "скопирован sweep_ramp с предыдущей порции, а metrics может отсутствовать — тогда null."]}
    mkeys = ("sign_ok", "imbalance_mean", "m_in_change", "rms_rho_slope_per_100", "avg_cfl", "max_cfl",
             "linsol_iter")
    dkeys = ("residual_growth_last10", "avg_cfl_last", "max_cfl_last", "linsol_iter_last", "m_in_last",
             "m_out_last", "p_out_at_stop", "omega_at_stop_rad_s")
    stuck, div = [], []
    for lab in sorted(runs):
        sw, fa = runs[lab]["sweep"], runs[lab]["fact"]
        verdict = (fa or {}).get("verdict") or (sw or {}).get("verdict")
        if verdict == "stuck":
            e = {"label": lab, "job": runs[lab]["job"]}
            if not sw or not sw.get("steps"):
                e["reason"] = "нет sweep_summary.json или steps"
            else:
                st = sw["steps"][-1]
                met = st.get("metrics") or {}
                e.update({"step": st.get("step"), "dir": st.get("dir"), "status": st.get("status"),
                          "rows": st.get("rows"), "gate_reasons": (st.get("gate") or {}).get("reasons"),
                          "metrics": {k: met.get(k) for k in mkeys}})
                if not met:
                    e["metrics_null_reason"] = "у steps[-1] нет metrics"
            stuck.append(e)
        elif verdict == "diverged":
            e = {"label": lab, "job": runs[lab]["job"]}
            dv = (sw or {}).get("divergence")
            if not dv:
                e["reason"] = "нет divergence в sweep_summary.json"
                e.update({k: None for k in dkeys})
            else:
                e.update({"step": dv.get("step"), "iter_of_stop": dv.get("iter_of_stop"),
                          "fastest_growing": dv.get("fastest_growing"), "su2_error": dv.get("su2_error")})
                e.update({k: dv.get(k) for k in dkeys})
                miss = [k for k in dkeys if k not in dv]
                if miss:
                    e["missing_keys"] = miss
            div.append(e)
    out["stuck"] = stuck
    out["diverged"] = div
    reasons = {}
    for e in stuck:
        for r in e.get("gate_reasons") or []:
            key = re.sub(r"[-+]?\d+(\.\d+)?(e[-+]?\d+)?", "#", r)
            reasons[key] = reasons.get(key, 0) + 1
    out["summary"] = {"n_stuck": len(stuck), "n_diverged": len(div),
                      "stuck_gate_reason_patterns": dict(sorted(reasons.items(), key=lambda kv: -kv[1]))}
    nr1 = sum(1 for e in stuck if e["label"].endswith("_r1"))
    out["notes"].append(f"В запросе «34 stuck»; в данных stuck = {len(stuck)} (r1 = {nr1}, r2 = {len(stuck) - nr1}; "
                        f"34 — число на один повтор). Дано по всем.")
    rf = {}
    for combo in ("c09", "c40"):
        for wd in ("c130", "kv3"):
            for r in (1, 2):
                lab = f"{combo}_{wd}_r{r}"
                sw = (runs.get(lab) or {}).get("sweep")
                rf[lab] = sw.get("rho_first") if sw else None
    out["rho_first_c09_c40"] = rf
    return out


# ---------------------------------------------------------------------------------------------- p3
def p3(runs, cands, root):
    out = {"source": "поиск restart*/solution*.dat во всех скачанных копиях задач c09/c40; "
                     "fact_record.restarts_kept, sweep_summary.final_state.restart",
           "notes": ["factorial_su2.py (v2): итоговый рестарт сохраняется только у повтора 1 с "
                     "task_criteria.all_but_repeat = true, остальные удаляются на инстансе до выгрузки; "
                     "restart_before_nan в v2 удаляется всегда."]}
    res = {}
    for combo in ("c09", "c40"):
        for wd in ("c130", "kv3"):
            for r in (1, 2):
                lab = f"{combo}_{wd}_r{r}"
                found = []
                for job, lst in cands.items():
                    for c in lst:
                        d = os.path.join(c["_dir"], lab)
                        if not os.path.isdir(d):
                            continue
                        for p in glob.glob(os.path.join(d, "**", "*"), recursive=True):
                            b = os.path.basename(p)
                            if os.path.isfile(p) and (b.startswith("restart") or b.startswith("solution")) \
                                    and b.endswith(".dat"):
                                found.append({"name": b, "bytes": os.path.getsize(p),
                                              "path": os.path.relpath(p, root)})
                rr = runs.get(lab) or {}
                fa, sw = rr.get("fact") or {}, rr.get("sweep") or {}
                res[lab] = {
                    "present_in_download": bool(found), "files": found,
                    "status": "есть" if found else "в S3 нет (в скачанном нет ни одного restart*/solution*.dat)",
                    "restarts_kept": fa.get("restarts_kept"),
                    "all_but_repeat": (fa.get("task_criteria") or {}).get("all_but_repeat"),
                    "final_state_restart_on_instance": (sw.get("final_state") or {}).get("restart"),
                    "field_file_checked_on_instance": (fa.get("field") or {}).get("file")}
    out["c09_c40"] = res
    return out


# ---------------------------------------------------------------------------------------------- p4
def read_hist(path):
    with open(path, newline="") as f:
        rows = [r for r in csv.reader(f) if r]
    raw = rows[0]
    head = [h.strip().strip('"') for h in raw]
    data = []
    for r in rows[1:]:
        vals = []
        for x in r:
            try:
                vals.append(float(x))
            except ValueError:
                vals.append(float("nan"))
        data.append(vals)
    return raw, head, data


def p4(runs):
    out = {"source": "<copy>/<job>/<label>/<NN_step>/history_<NN_step>.csv, склеены в порядке steps "
                     "из sweep_summary.json (порции удержания _hN — отдельные файлы)",
           "notes": ["Индекс global_row — сквозной номер строки по склейке (0 = первая строка первого файла); "
                     "история пишется каждую итерацию (проверено по Inner_Iter: шаг 1), поэтому строки = итерации. "
                     "inner_iter — Inner_Iter внутри файла шага (SU2 начинает каждый шаг с 0).",
                     "Наклон — формула sweep_ramp.slope_per_100 (МНК по номеру строки, x100) на последних 1000 "
                     "строках склейки; может захватывать несколько файлов-шагов.",
                     "Имена столбцов: raw — как в заголовке csv (с кавычками и пробелами), name — после strip."]}
    res = {}
    for combo in ("c09", "c40"):
        for wd in ("c130", "kv3"):
            lab = f"{combo}_{wd}_r1"
            rr = runs.get(lab)
            if not rr or not rr["sweep"]:
                res[lab] = {"reason": "нет расчёта/sweep_summary.json в выбранной копии"}
                continue
            step_of_dir = {}
            order = []
            for st in rr["sweep"].get("steps") or []:
                d = st.get("dir")
                if d and d not in step_of_dir:
                    step_of_dir[d] = st.get("step")
                    order.append(d)
            rows, files, raw_names = [], [], {}
            iter_step_ok = True
            for d in order:
                hp = os.path.join(rr["dir"], d, f"history_{d}.csv")
                if not os.path.isfile(hp):
                    files.append({"dir": d, "step": step_of_dir[d], "rows": 0, "missing": True})
                    continue
                raw, head, data = read_hist(hp)
                idx = {h: i for i, h in enumerate(head)}
                for h, rw in zip(head, raw):
                    raw_names.setdefault(h, rw)
                ii = idx.get("Inner_Iter")
                prev = None
                for r in data:
                    rec = {h: (r[i] if i < len(r) else float("nan")) for h, i in idx.items()}
                    rec["_dir"], rec["_step"] = d, step_of_dir[d]
                    it = rec.get("Inner_Iter")
                    if prev is not None and fin(it) and it != prev + 1:
                        iter_step_ok = False
                    prev = it
                    rows.append(rec)
                files.append({"dir": d, "step": step_of_dir[d], "rows": len(data)})
            if not rows:
                res[lab] = {"reason": "нет history csv"}
                continue

            def pt(i):
                r = rows[i]
                return {"global_row": i, "dir": r["_dir"], "step": r["_step"],
                        "inner_iter": int(r["Inner_Iter"]) if fin(r.get("Inner_Iter")) else None,
                        "rms_Rho": r.get("rms[Rho]")}
            rho = [r.get("rms[Rho]", float("nan")) for r in rows]
            fin_idx = [i for i, v in enumerate(rho) if fin(v)]
            imax = max(fin_idx, key=lambda i: rho[i]) if fin_idx else None
            ibase = next((i for i, r in enumerate(rows) if r["_step"] == "base"), None)
            last1000 = rho[-1000:]
            e = {"files": files, "total_rows": len(rows), "inner_iter_step1_within_files": iter_step_ok,
                 "rms_Rho": {"first": pt(0), "max": pt(imax) if imax is not None else None,
                             "first_of_base": pt(ibase) if ibase is not None else None,
                             "last": pt(len(rows) - 1),
                             "slope_last1000_orders_per_100": slope_per_100(last1000),
                             "slope_window_rows": len(last1000),
                             "slope_window_start": pt(max(0, len(rows) - 1000))}}
            if ibase is None:
                e["rms_Rho"]["first_of_base_reason"] = "шаг base не найден в steps"
            last500 = rows[-500:]
            cols = {}
            for c in HIST_COLS:
                vals = [r.get(c) for r in last500 if c in r]
                fv = [v for v in vals if fin(v)]
                cols[c] = {"raw": raw_names.get(c), "name": c if c in raw_names else None,
                           "n_rows_with_col": len(vals), "n_finite": len(fv),
                           "min": min(fv) if fv else None, "max": max(fv) if fv else None}
                if c not in raw_names:
                    cols[c]["reason"] = "столбца нет в history этого расчёта"
            e["last500"] = {"window_rows": len(last500), "from": pt(len(rows) - len(last500)), "columns": cols}
            res[lab] = e
    out["c09_c40_r1"] = res
    return out


# ---------------------------------------------------------------------------------------------- логи
def solver_of(step_dir):
    for p in glob.glob(os.path.join(step_dir, "case_*.cfg")):
        with open(p, errors="replace") as f:
            for ln in f:
                if ln.startswith("SOLVER="):
                    return ln.split("=", 1)[1].strip()
    return None


YPLUS_NC = re.compile(r"\(y\+\) did not converge in (\d+) points")
YPLUS_LT5 = re.compile(r"y\+ < 5 in (\d+) points")


def scan_warn(log):
    acc = {k: {"count": 0, "first_after_inner_iter": None, "first_before_any_iter_line": None, "N": []}
           for k in ("T_Wall_lt_0", "yplus_not_converged", "yplus_lt_5")}
    last_it = None
    with open(log, errors="replace") as f:
        for ln in f:
            m = SCREEN_ITER.match(ln)
            if m:
                last_it = int(m.group(1))
                continue
            key, n = None, None
            if "Warning: T_Wall < 0" in ln:
                key = "T_Wall_lt_0"
            else:
                mm = YPLUS_NC.search(ln)
                if mm:
                    key, n = "yplus_not_converged", int(mm.group(1))
                else:
                    mm = YPLUS_LT5.search(ln)
                    if mm:
                        key, n = "yplus_lt_5", int(mm.group(1))
            if key:
                a = acc[key]
                if a["count"] == 0:
                    a["first_after_inner_iter"] = last_it
                    a["first_before_any_iter_line"] = last_it is None
                a["count"] += 1
                if n is not None:
                    a["N"].append(n)
    for a in acc.values():
        ns = a.pop("N")
        a["N_min"], a["N_max"], a["N_first"], a["N_last"] = (min(ns), max(ns), ns[0], ns[-1]) if ns else (None,) * 4
    return acc


def p5(runs, chosen, root):
    out = {"source": "su2_<step>.log шагов с SOLVER= RANS (по case_*.cfg) всех расчётов задач *-blwf-*",
           "notes": ["first_after_inner_iter — последний напечатанный на экран Inner_Iter перед первой такой строкой "
                     "(экранный вывод каждые 10 итераций, точность до 10 итераций); first_before_any_iter_line = true "
                     "— строка появилась до первой строки итераций (препроцессинг/итерация 0).",
                     "Номера итераций локальные для шага (каждый шаг SU2 начинает с 0)."]}
    per, tot = [], {"T_Wall_lt_0": 0, "yplus_not_converged": 0, "yplus_lt_5": 0}
    n_rans, n_logs_with = 0, {k: 0 for k in tot}
    for lab in sorted(runs):
        rr = runs[lab]
        if mesh_of_job(rr["job"]) != "blwf":
            continue
        for sd in sorted(glob.glob(os.path.join(rr["dir"], "[0-9][0-9]_*"))):
            if not os.path.isdir(sd):
                continue
            solver = solver_of(sd)
            logs = glob.glob(os.path.join(sd, "su2_*.log"))
            if solver != "RANS" or not logs:
                continue
            n_rans += 1
            w = scan_warn(logs[0])
            for k in tot:
                tot[k] += w[k]["count"]
                n_logs_with[k] += w[k]["count"] > 0
            per.append({"label": lab, "job": rr["job"], "step_dir": os.path.basename(sd), **w})
    out["per_step"] = per
    out["summary"] = {"n_rans_step_logs": n_rans, "total_lines": tot, "n_logs_with": n_logs_with}
    return out


QUAL = {"Orthogonality Angle": "Orthogonality Angle (deg.)", "CV Face Area Aspect Ratio": "CV Face Area Aspect Ratio",
        "CV Sub-Volume Ratio": "CV Sub-Volume Ratio", "CV Volume": "CV Volume"}
MATCHED = re.compile(r"Matched (\d+) points with a max distance of:\s*([-+0-9.eE]+)")


def scan_mesh(log):
    o = {"matched": [], "bad_match_lines": 0, "quality": {}}
    with open(log, errors="replace") as f:
        for ln in f:
            m = MATCHED.search(ln)
            if m:
                o["matched"].append({"points": int(m.group(1)), "max_distance": float(m.group(2).rstrip("."))})
            if "bad match" in ln.lower():
                o["bad_match_lines"] += 1
            if ln.startswith("|"):
                cells = [c.strip() for c in ln.strip().strip("|").split("|")]
                if len(cells) == 3:
                    for k, full in QUAL.items():
                        if cells[0] == full:
                            try:
                                o["quality"][k] = {"min": float(cells[1]), "max": float(cells[2])}
                            except ValueError:
                                pass
    for k in QUAL:
        o["quality"].setdefault(k, None)
    return o


def p6(runs, root):
    out = {"source": "su2_<step>.log первого шага (каталог 00_*) первого по алфавиту расчёта задачи -p0 каждой сетки; "
                     "consistency — тот же разбор по логам первых шагов всех расчётов этой сетки",
           "notes": ["«Bad match»: число строк, содержащих 'bad match' (без учёта регистра). В SU2 v8.6.0 таких строк в "
                     "логах нет ни одной — 0 означает отсутствие строки, а не проверенный счётчик; "
                     "sweep_summary.steps[].periodic.bad_match тоже даётся для сравнения.",
                     "CV Volume добавлен из той же таблицы для полноты."]}
    res = {}
    for wd in ("c130", "kv3"):
        for mesh in ("tet", "bl", "blwf"):
            labs = sorted(l for l, r in runs.items() if r["job"].startswith(f"su2-fact2-{wd}-{mesh}-"))
            first_logs = []
            for l in labs:
                sds = sorted(d for d in glob.glob(os.path.join(runs[l]["dir"], "00_*")) if os.path.isdir(d))
                if sds:
                    lg = glob.glob(os.path.join(sds[0], "su2_*.log"))
                    if lg:
                        first_logs.append((l, lg[0]))
            key = f"{WHEEL_FULL[wd]}/{mesh}"
            if not first_logs:
                res[key] = {"reason": "нет логов первого шага"}
                continue
            p0 = [x for x in first_logs if runs[x[0]]["job"].endswith("-p0")] or first_logs
            lab0, log0 = p0[0]
            main = scan_mesh(log0)
            sw = runs[lab0]["sweep"] or {}
            per0 = None
            for st in sw.get("steps") or []:
                if st.get("periodic"):
                    per0 = st["periodic"]
                    break
            sigs = set()
            for l, lg in first_logs:
                s = scan_mesh(lg)
                sigs.add(json.dumps({"m": s["matched"], "b": s["bad_match_lines"], "q": s["quality"]}, sort_keys=True))
            fa = runs[lab0]["fact"] or {}
            res[key] = {"label": lab0, "log": os.path.relpath(log0, root),
                        "mesh_md5": (fa.get("mesh") or {}).get("md5"), "NPOIN": (fa.get("mesh") or {}).get("NPOIN"),
                        **main, "sweep_periodic_first_step": per0,
                        "consistency": {"n_first_step_logs": len(first_logs), "n_distinct": len(sigs)}}
    out["meshes"] = res
    return out


def p7(chosen, root):
    out = {"source": "<copy>/<job>/env.txt и <copy>/<job>/_su2_build.log выбранных копий 24 задач",
           "notes": ["Строк с «cpu-arch» или «-march» в _su2_build.log нет ни в одной задаче: SU2 собирался "
                     "install_su2.sh через meson с -Dbuildtype=release без флагов архитектуры. Для контекста даны "
                     "строки meson: Build type, Host machine cpu*, компилятор C++, buildtype.",
                     "env.txt не содержит модели CPU/флагов; тип инстанса — из _DONE.json."]}
    ctx_re = re.compile(r"(Build type:|Host machine cpu|C\+\+ compiler for the host machine|^\s*buildtype\s*:)")
    res = {}
    for job in sorted(chosen):
        c = chosen[job]
        if not c:
            res[job] = {"reason": "нет успешной копии"}
            continue
        d = c["_dir"]
        envp = os.path.join(d, "env.txt")
        env = None
        if os.path.isfile(envp):
            with open(envp, errors="replace") as f:
                env = f.read().splitlines()
        arch, ctx = [], []
        bp = os.path.join(d, "_su2_build.log")
        if os.path.isfile(bp):
            with open(bp, errors="replace") as f:
                for i, ln in enumerate(f, 1):
                    if "cpu-arch" in ln or "-march" in ln:
                        arch.append({"line": i, "text": ln.rstrip()[:300]})
                    if ctx_re.search(ln):
                        ctx.append({"line": i, "text": ln.rstrip()[:300]})
        res[job] = {"copy": c["copy"], "itype": c["itype"], "env_txt": env,
                    "env_txt_reason": None if env is not None else "env.txt нет",
                    "build_log_present": os.path.isfile(bp), "cpu_arch_march_lines": arch,
                    "build_context_lines": ctx}
    out["jobs"] = res
    return out


# ---------------------------------------------------------------------------------------------- main
SECRET_RES = [re.compile("AK" + r"IA[0-9A-Z]{16}"), re.compile(r"s3://[^\s\"]+"), re.compile("ar" + r"n:aws:[^\s\"]+"),
              re.compile(r"(?<![\d.])\d{12}(?![\d.])")]


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(2)
    root, outp = sys.argv[1], sys.argv[2]
    sp = sys.argv[3] if len(sys.argv) > 3 else os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                            f"su2_factorial_v2_{RUN_MAIN}.json")
    summary = jload(sp) if os.path.isfile(sp) else {}
    cands, chosen = choose_jobs(root)
    runs = index_runs(chosen, root)

    # сверка с v2-сводкой
    srows = {r["label"]: r for r in summary.get("rows", [])}
    vmis = [{"label": l, "summary": srows[l]["verdict"], "chosen_copy": (runs[l]["fact"] or {}).get("verdict")}
            for l in sorted(srows) if l in runs and (runs[l]["fact"] or {}).get("verdict") != srows[l]["verdict"]]
    missing = sorted(set(srows) - set(runs))
    vc = {}
    for r in runs.values():
        v = (r["fact"] or {}).get("verdict")
        vc[v] = vc.get(v, 0) + 1

    doc = {
        "about": ("Агрегаты по артефактам SU2 факторного перебора v2 (s3_aggregates_v2_to_request, пункты 1-7; "
                  "пункт 8 не делался). Только чтение скачанных артефактов; null = поля нет в файлах (причина рядом). "
                  "Пути относительны каталога скачанного."),
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "runs": {
            "run_ids": sorted({c["copy"].split("/")[0] for lst in cands.values() for c in lst}),
            "main_run": RUN_MAIN,
            "rule": "для каждой задачи — копия с _DONE.json (exit_code 0) и самым поздним t_end",
            "jobs": {job: {"chosen": (chosen[job] or {}).get("copy"),
                           "candidates": [{k: v for k, v in c.items() if not k.startswith("_")} for c in lst]}
                     for job, lst in sorted(cands.items())},
            "n_jobs": len(cands), "n_runs_indexed": len(runs), "verdict_counts_chosen": vc,
            "summary_file": os.path.basename(sp) if summary else None,
            "summary_verdict_mismatch_vs_chosen": vmis, "summary_labels_missing_in_chosen": missing,
        },
        "p1": p1(runs, summary),
        "p2": p2(runs),
        "p3": p3(runs, cands, root),
        "p4": p4(runs),
        "p5": p5(runs, chosen, root),
        "p6": p6(runs, root),
        "p7": p7(chosen, root),
    }

    def clean(x):
        if isinstance(x, float) and not math.isfinite(x):
            return None
        if isinstance(x, dict):
            return {k: clean(v) for k, v in x.items()}
        if isinstance(x, list):
            return [clean(v) for v in x]
        return x
    txt = json.dumps(clean(doc), ensure_ascii=False, indent=1, allow_nan=False)
    hits = [m.group(0) for rx in SECRET_RES for m in rx.finditer(txt)]
    if hits:
        print("ВНИМАНИЕ: похожие на секреты/идентификаторы строки:", sorted(set(hits))[:20], file=sys.stderr)
        sys.exit(3)
    with open(outp, "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(f"{outp}: {os.path.getsize(outp)} байт; runs={len(runs)}; verdicts={vc}; mismatch_vs_summary={len(vmis)}")


if __name__ == "__main__":
    main()
