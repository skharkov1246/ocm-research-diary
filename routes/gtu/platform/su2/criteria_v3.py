#!/usr/bin/env python3
"""Критерии успеха расчёта колеса SU2, версия 3 (узел platform/su2 трека ГТУ): вердикт после факта по сохранённой
истории, а не решение контроллера на ходу. Расчёт v3 останавливается только по NaN или по потолку итераций
(решение D6), поэтому эти же правила применимы к любой сохранённой истории: к расчётам v3, к прогонам v2 (пометкой,
без перезаписи) и к эталонам SU2 с нуля (шаг 0.5 лестницы доверия: сошедшийся эталон обязан получить success, иначе
ошибка в критериях).

Критерии (все сразу; пороги — таблица CRIT, приняты здесь по стратегии v3, не из документации SU2):
  * нет NaN; поле физично (нефизичных узлов <= 0,1 % — factorial_su2.field_check); π и η физичны;
  * rms[Rho] упала >= 3 порядков от опорной строки базы, наклон за последние 1000 итераций <= +0,005 порядка на 100
    итераций (допуск на шум полки); опорная строка — первая строка шага base, а если база меняет нагрузку (лестница:
    0,60 -> 0,75 за pramp итераций) — первая строка после рампы давления (base_start + pramp), чтобы скачок
    граничного условия внутри базы не штрафовал уровень; в запись идут ещё падение от нулевой строки расчёта, от
    максимума и от первой строки base (у v2 падение считалось от нулевой строки: sweep_ramp.py, rho_first) и
    абсолютный log10 rms[Rho] на смещениях +1000, +3000, +6000, +9000 итераций от начала base — для сравнения уровней
    внутри колеса (падение от начала base не монотонно по качеству: расчёт, вошедший в базу несошедшимся, проходит
    его легче);
  * дисбаланс расхода <= 0,5 % в среднем за последние 500 итераций, течение прямое (вход > 0 > выход) во всём окне;
  * за последние 1000 итераций размах η_tt <= 0,1 п. п., размах π_tt и расхода на входе <= 0,1 % (к последнему);
  * повторы (в factorial_su2.merge): на одном типе машины — побитно; межтипные — тот же вердикт, π и η в пределах 0,1 %.
Падение >= 4 порядков при success — converged_skill (навык su2-turbo, раздел 6).

Вердикты: success > established (всё, кроме падения невязки) > reached_base (база достигнута, критерии не выполнены)
> not_base (база не начата: остановлен на разгоне) > diverged (NaN) > error.

Версии: v3 (CRIT, ниже), v3.1 (CRIT_V31: сходимость — невязка и стационарность, дисбаланс — погрешность расхода с
порогом 1,5 %; у эталона — внутри венца), v3.2 (CRIT_V32 = v3.1 с порогом дисбаланса от сошедшегося эталона: наибольший
дисбаланс венца x 1,1, V32_PROVENANCE), v3.3 (CRIT_V33 = v3.2 плюс третья ветвь невязки «полка» с охраной: падение от
холодного старта, застывшие интегралы за 3000 итераций, длинная база, чистое поле — V33_PROVENANCE; строго шире v3.2).
Функции и ключи v3.1 сохранены для истории (старые итоги читаются как есть). Точка L3 и ворота пробы судят по v3.2
(l3_line.CRITERIA_VERSION), v3.3 пишется рядом: применить её к пробе и полному L3 — решение владельца.

  python criteria_v3.py run DIR [--pr-1d 4.49]              # папка расчёта factorial_su2.py one (sweep_summary.json)
  python criteria_v3.py verdict DIR [--criteria v3.3|v3.2|both] [--pr-1d 4.49] [--field-bad-frac X]   # вердикт v3.x
  python criteria_v3.py etalon --log su2.log.gz --hist history.csv.gz --case jones --base-iter 500   # блоки v3, v31, v32
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

# ----------------------------------------------------------------------------------------------- пороги (таблица)
CRIT = {
    "drop_min_orders": 3.0,      # rms[Rho]: от первой строки шага base (D5)
    "drop_skill_orders": 4.0,    # converged_skill — навык su2-turbo, раздел 6
    "slope_window": 1000,        # итераций: наклон rms[Rho] за последние N
    "slope_max": 0.005,          # порядков на 100 итераций: не растёт (допуск на шум полки; за окно 1000 — +0,05)
    "imb_window": 500,           # итераций: средний дисбаланс расхода
    "imb_tol": 0.005,            # 0,5 %
    "stab_window": 1000,         # итераций: размах η, π, расхода на входе
    "eta_range_max": 0.001,      # 0,1 п. п. (η — доля)
    "pr_range_rel_max": 0.001,   # 0,1 %
    "m_in_range_rel_max": 0.001,  # 0,1 %
    "field_bad_max": 1e-3,       # нефизичных узлов <= 0,1 %
    "repeat_cross_rel": 0.001,   # межтипная или возмущённая пара: π и η в пределах 0,1 %
}
ABS_OFFSETS = (1000, 3000, 6000, 9000)   # итераций от начала base: абсолютный log10 rms[Rho] (сравнение уровней)
VERDICT_RANK = {"success": 6, "established": 5, "reached_base": 4, "not_base": 2, "diverged": 1, "error": 0}
GAMMA = 1.4


def _fin(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def slope_per_100(vals: list) -> float | None:
    """Наклон МНК, порядков на 100 строк; None — меньше 10 значений или нечисла."""
    if len(vals) < 10 or not all(_fin(v) for v in vals):
        return None
    n = len(vals)
    mx, my = (n - 1) / 2, sum(vals) / n
    sxx = sum((i - mx) ** 2 for i in range(n))
    return 100 * sum((i - mx) * (y - my) for i, y in enumerate(vals)) / sxx


def rel_range(vals: list) -> float | None:
    """(max − min)/|последнее|; None — нечисла или последнее 0."""
    if not vals or not all(_fin(v) for v in vals) or vals[-1] == 0:
        return None
    return (max(vals) - min(vals)) / abs(vals[-1])


def abs_range(vals: list) -> float | None:
    if not vals or not all(_fin(v) for v in vals):
        return None
    return max(vals) - min(vals)


# ----------------------------------------------------------------------------------------------- падение невязки
def residual_drops(rho: list, base_start: int | None, base_ref: int | None = None) -> dict:
    """Падение rms[Rho] (log10) до последней строки: от нулевой строки расчёта, от максимума, от первой строки
    шага base и от опорной строки базы base_ref (по умолчанию — та же первая строка; у базы с рампой давления —
    первая строка после рампы). Нечисла в начале пропускаются; последняя строка должна быть числом."""
    fin = [(i, v) for i, v in enumerate(rho) if _fin(v)]
    out = {"rows": len(rho)}
    if not fin:
        return out
    i_max, v_max = max(fin, key=lambda t: t[1])
    last = rho[-1] if _fin(rho[-1]) else None
    out.update(rho_zero=fin[0][1], row_of_zero=fin[0][0], rho_max=v_max, row_of_max=i_max, rho_last=last)
    if base_start is not None and 0 <= base_start < len(rho) and _fin(rho[base_start]):
        out["rho_base_first"] = rho[base_start]
    ref = base_start if base_ref is None else base_ref
    if ref is not None and 0 <= ref < len(rho) and _fin(rho[ref]):
        out["base_ref_row"] = ref
        out["rho_base_ref"] = rho[ref]
    if last is not None:
        out["drop_from_zero"] = fin[0][1] - last
        out["drop_from_max"] = v_max - last
        if "rho_base_first" in out:
            out["drop_from_base_start"] = out["rho_base_first"] - last
        if "rho_base_ref" in out:
            out["drop_from_base_ref"] = out["rho_base_ref"] - last
    return out


def rho_at_offsets(rho: list, base_start: int | None, rows_per_iter: float = 1.0,
                   offsets: tuple = ABS_OFFSETS) -> dict:
    """Абсолютный log10 rms[Rho] на смещениях от начала base (итерации -> строки по rows_per_iter); None — база
    короче смещения или нечисло. Для сравнения уровней внутри колеса (сетка и граничные условия общие)."""
    out = {}
    for off in offsets:
        i = None if base_start is None else base_start + int(round(off * rows_per_iter))
        v = rho[i] if i is not None and i < len(rho) else None
        out[str(off)] = v if _fin(v) else None
    return out


# ----------------------------------------------------------------------------------------------- оценка рядов
def evaluate_series(s: dict, base_start: int | None, physical: dict | None, field: dict | None,
                    diverged: bool = False, rows_per_iter: float = 1.0, crit: dict | None = None,
                    base_ref_shift: int = 0) -> dict:
    """Критерии v3 по рядам одного расчёта (все шаги подряд, мёртвые ветки откатов исключены заранее).
    s: rho (log10 rms[Rho]), m_in, m_out (со знаком: вход > 0, выход < 0), pr, eta (доля) — равной длины или короче;
    base_start — номер первой строки шага base (None — база не начата); physical — {"ok": bool, ...} или None
    (не проверялось); field — итог field_check или None; rows_per_iter — строк истории на итерацию (экран эталона
    пишется раз в 10 итераций: 0,1); base_ref_shift — итераций от начала base до опорной строки падения невязки
    (рампа давления базы при смене нагрузки, evaluate_run). Окна берутся только внутри шага base."""
    c = dict(CRIT, **(crit or {}))
    rho = list(s.get("rho") or [])

    def win(key, iters):
        seq = list(s.get(key) or [])
        if base_start is None:
            return [], False
        n = max(1, int(round(iters * rows_per_iter)))
        base = seq[base_start:]
        return base[-n:], len(base) >= n
    base_ref = None
    if base_start is not None:
        base_ref = base_start + max(0, int(round(base_ref_shift * rows_per_iter)))
        if base_ref >= len(rho):
            base_ref = base_start
    drops = residual_drops(rho, base_start, base_ref)
    out = {"base_start_row": base_start, "base_ref_row": base_ref, "drops": drops}
    rho_w, rho_full = win("rho", c["slope_window"])
    sl = slope_per_100(rho_w)
    if sl is not None:
        # порядков/100 строк -> порядков/100 итераций: x (строк на итерацию); экран раз в 10 итераций — x 0,1
        sl = sl * rows_per_iter
    mi_w, mi_full = win("m_in", c["imb_window"])
    mo_w, mo_full = win("m_out", c["imb_window"])
    pairs = [(a, b) for a, b in zip(mi_w, mo_w)]
    sign_ok = bool(pairs) and all(_fin(a) and _fin(b) and a > 0 > b for a, b in pairs)
    imb = [abs(a + b) / abs(a) for a, b in pairs if _fin(a) and _fin(b) and a != 0]
    imb_mean = sum(imb) / len(imb) if imb and len(imb) == len(pairs) else None
    eta_w, eta_full = win("eta", c["stab_window"])
    pr_w, pr_full = win("pr", c["stab_window"])
    m_w, m_full = win("m_in", c["stab_window"])
    eta_rng, pr_rng, m_rng = abs_range(eta_w), rel_range(pr_w), rel_range(m_w)
    last_vals = [v[-1] for k, v in s.items() if k in ("rho", "m_in", "m_out") and v]
    nan_last = any(not _fin(x) for x in last_vals) if last_vals else True
    d3 = drops.get("drop_from_base_ref")
    crit_flags = {
        "no_nan": bool(not diverged and not nan_last),
        "base_reached": base_start is not None,
        "field_physical": None if field is None else bool(field.get("ok")),
        "pr_eta_physical": None if physical is None else bool(physical.get("ok")),
        "residual_drop_ge_3": bool(_fin(d3) and d3 >= c["drop_min_orders"]),
        "residual_not_growing": bool(rho_full and sl is not None and sl <= c["slope_max"]),
        "imbalance_le_0p5pct": bool(mi_full and mo_full and sign_ok and _fin(imb_mean) and imb_mean <= c["imb_tol"]),
        "eta_stable": bool(eta_full and _fin(eta_rng) and eta_rng <= c["eta_range_max"]),
        "pr_stable": bool(pr_full and _fin(pr_rng) and pr_rng <= c["pr_range_rel_max"]),
        "inflow_stable": bool(m_full and _fin(m_rng) and m_rng <= c["m_in_range_rel_max"]),
    }
    must = [k for k in crit_flags if k != "residual_drop_ge_3"]
    unchecked = [k for k in must if crit_flags[k] is None]
    all_but_drop = all(crit_flags[k] for k in must if crit_flags[k] is not None)
    if not crit_flags["no_nan"]:
        verdict = "diverged"
    elif base_start is None:
        verdict = "not_base"
    elif all_but_drop and crit_flags["residual_drop_ge_3"]:
        verdict = "success"
    elif all_but_drop:
        verdict = "established"
    else:
        verdict = "reached_base"
    out.update(criteria=crit_flags, unchecked=unchecked, verdict=verdict,
               converged_skill=bool(verdict == "success" and _fin(d3) and d3 >= c["drop_skill_orders"]),
               values={"rms_rho_slope_per_100_iter": sl, "imbalance_mean": imb_mean, "sign_ok_window": sign_ok,
                       "eta_range": eta_rng, "pr_range_rel": pr_rng, "m_in_range_rel": m_rng,
                       "eta_last": (s.get("eta") or [None])[-1], "pr_last": (s.get("pr") or [None])[-1],
                       "m_in_last": (s.get("m_in") or [None])[-1], "base_rows": (len(rho) - base_start)
                       if base_start is not None else 0,
                       "base_iters": int(round((len(rho) - base_start) / rows_per_iter)) if base_start is not None else 0,
                       "rho_at_base_offset": rho_at_offsets(rho, base_start, rows_per_iter)},
               thresholds=c)
    return out


# ----------------------------------------------------------------------------------------------- расчёт колеса
def pr_eta_from_avg(d: dict, gamma: float = GAMMA) -> tuple:
    """π_tt и η_tt по средним по расходу (Avg_TotalPress/Temp входа и выхода) — как sweep_ramp.gate_metrics."""
    p1, p2 = d.get("Avg_TotalPress(inlet)", []), d.get("Avg_TotalPress(outlet)", [])
    t1, t2 = d.get("Avg_TotalTemp(inlet)", []), d.get("Avg_TotalTemp(outlet)", [])
    pr, eta = [], []
    for i in range(min(len(p1), len(p2), len(t1), len(t2))):
        try:
            x, y = p2[i] / p1[i], t2[i] / t1[i]
            pr.append(x)
            eta.append((x ** ((gamma - 1) / gamma) - 1) / (y - 1) if y > 1 else float("nan"))
        except (ZeroDivisionError, ValueError, OverflowError):
            pr.append(float("nan"))
            eta.append(float("nan"))
    return pr, eta


def run_series(out_dir: str, summ: dict | None = None, strat: dict | None = None) -> dict:
    """Ряды расчёта factorial_su2.py one / sweep_ramp.py run по сохранённым историям шагов в порядке выполнения.
    Шаги-тупики (решение «…_backoff»: после них был откат к прежнему рестарту) в ряд не входят. Начало base —
    первая строка первой записи шага с именем последнего шага стратегии (или его отката base_r…)."""
    import run_case as RC  # noqa: E402
    summ = summ if summ is not None else json.load(open(os.path.join(out_dir, "sweep_summary.json"), encoding="utf-8"))
    if strat is None:
        sp = os.path.join(out_dir, "strategy.json")
        strat = json.load(open(sp, encoding="utf-8")) if os.path.isfile(sp) else {}
    base_name = (strat.get("steps") or [{}])[-1].get("name", "base")
    # LINSOL: невязки линейного решателя потока и турбулентности пишутся как log10 (CFlowCompOutput.cpp:447,
    # CFlowOutput.cpp:1289); адаптация CFL смотрит на худшую из них (CSolver.cpp:1953)
    keys = ("rms[Rho]", "Avg_Massflow(inlet)", "Avg_Massflow(outlet)", "Avg_TotalPress(inlet)",
            "Avg_TotalPress(outlet)", "Avg_TotalTemp(inlet)", "Avg_TotalTemp(outlet)", "Avg CFL", "LinSolRes",
            "LinSolResTurb", "Linear_Solver_Iterations", "LinSolIterTurb")
    cat = {k: [] for k in keys}
    base_start, used, missing = None, [], []
    for rec in summ.get("steps", []):
        if str(rec.get("decision", "")).endswith("_backoff"):
            continue
        d_dir = os.path.join(out_dir, rec.get("dir", ""))
        hp = sorted(p for p in (os.listdir(d_dir) if os.path.isdir(d_dir) else []) if p.startswith("history_")
                    and p.endswith(".csv"))
        if not hp:
            missing.append(rec.get("dir"))
            continue
        _, d = RC.read_history(os.path.join(d_dir, hp[-1]))
        n = len(d.get("Inner_Iter", []))
        if base_start is None and (rec.get("step") == base_name or str(rec.get("step", "")).startswith(base_name + "_")):
            base_start = len(cat["rms[Rho]"])
        for k in keys:
            v = d.get(k) or [float("nan")] * n
            cat[k].extend(v[:n] + [float("nan")] * (n - len(v)))
        used.append(rec.get("dir"))
    pr, eta = pr_eta_from_avg(cat)
    return {"rho": cat["rms[Rho]"], "m_in": cat["Avg_Massflow(inlet)"], "m_out": cat["Avg_Massflow(outlet)"],
            "pr": pr, "eta": eta, "avg_cfl": cat["Avg CFL"], "linsol_res": cat["LinSolRes"],
            "linsol_res_turb": cat["LinSolResTurb"], "linsol_iter": cat["Linear_Solver_Iterations"],
            "linsol_iter_turb": cat["LinSolIterTurb"],
            "_base_start": base_start, "_dirs": used, "_missing": missing}


def base_ref_shift(strat: dict | None) -> int:
    """Итераций от начала base до опорной строки падения невязки: рампа давления базы (pramp), если база меняет
    нагрузку относительно последнего шага с заданной нагрузкой (лестница: 0,60 -> 0,75); иначе 0."""
    steps = (strat or {}).get("steps") or []
    if not steps:
        return 0
    base = steps[-1]
    prev = next((st.get("load") for st in reversed(steps[:-1]) if st.get("load") is not None), None)
    if not base.get("pramp") or prev is None or base.get("load") is None:
        return 0
    try:
        same = abs(float(prev) - float(base["load"])) < 1e-9
    except (TypeError, ValueError):
        same = False
    return 0 if same else int(base["pramp"])


def lin_tol_log10(strat: dict | None) -> float | None:
    """log10 допуска линейного решателя для роста CFL: max(5-й параметр CFL_ADAPT_PARAM (умолчание 0,001),
    LINEAR_SOLVER_ERROR 1e-4 шаблона) — CSolver.cpp:1956, умолчания CConfig.cpp:1938–1944."""
    st = (strat or {}).get("set") or {}
    par = [x.strip() for x in str(st.get("CFL_ADAPT_PARAM", "")).split(",") if x.strip()]
    try:
        acc = float(par[4]) if len(par) >= 5 else 0.001
        return math.log10(max(acc, 1e-4))
    except (ValueError, OverflowError):
        return None


def evaluate_run(out_dir: str, pr_1d: float | None, field: dict | None = None, summ: dict | None = None,
                 strat: dict | None = None) -> dict:
    """Вердикт v3 расчёта колеса по папке выхода (истории шагов, sweep_summary.json, strategy.json)."""
    import sweep_ramp as SW  # noqa: E402
    summ = summ if summ is not None else json.load(open(os.path.join(out_dir, "sweep_summary.json"), encoding="utf-8"))
    s = run_series(out_dir, summ, strat)
    physical = None
    if s["_base_start"] is not None and s["pr"]:
        # TR_tt, КПД и π SU2 — по метрикам последней записи гейта
        m = {"PR_tt": s["pr"][-1], "eta_tt": s["eta"][-1]}
        last = next((r for r in reversed(summ.get("steps", [])) if r.get("metrics")), {})
        met = last.get("metrics", {})
        tr = met.get("TR_tt")
        m.update(TR_tt=tr, TotTotEff_su2=met.get("TotTotEff_su2"), PRTT_su2=met.get("PRTT_su2"))
        if _fin(pr_1d):
            physical = SW.physical(m, pr_1d)
    diverged = summ.get("verdict") in ("diverged", "error")
    shift = base_ref_shift(strat if strat is not None else _load_strat(out_dir))
    res = evaluate_series(s, s["_base_start"], physical, field, diverged=diverged, base_ref_shift=shift)
    res.update(stop_reason={"verdict": summ.get("verdict"), "step": summ.get("verdict_step"),
                            "detail": summ.get("verdict_detail")},
               histories=s["_dirs"], missing_histories=s["_missing"])
    cfl = [x for x in s["avg_cfl"] if _fin(x)]
    lin = [x for x in s["linsol_res"] if _fin(x)]
    lint = [x for x in s["linsol_res_turb"] if _fin(x)]
    tol = lin_tol_log10(strat if strat is not None else _load_strat(out_dir))
    # доля строк последних 1000 итераций базы, где CFL мог расти по невязке линейного решателя: max(поток,
    # турбулентность) < log10 допуска (обе — log10 в истории); прочие условия роста (недорелаксация) — не видны
    can = None
    b0 = s["_base_start"]
    if b0 is not None and tol is not None:
        lr, lt = s["linsol_res"][b0:][-1000:], s["linsol_res_turb"][b0:][-1000:]
        pairs = [max(a, b) if _fin(b) else a for a, b in zip(lr, lt + [float("nan")] * (len(lr) - len(lt))) if _fin(a)]
        can = (sum(1 for x in pairs if x < tol) / len(pairs)) if pairs else None
    res["values"].update(avg_cfl_last=cfl[-1] if cfl else None, avg_cfl_max=max(cfl) if cfl else None,
                         linsol_res_last=lin[-1] if lin else None, linsol_res_turb_last=lint[-1] if lint else None,
                         linsol_res_max_last=max(lin[-1], lint[-1]) if lin and lint else (lin[-1] if lin else None),
                         lin_tol_log10=tol, cfl_lin_ok_frac_last1000=can, base_ref_shift_iter=shift)
    return res


def _load_strat(out_dir: str) -> dict:
    sp = os.path.join(out_dir, "strategy.json")
    return json.load(open(sp, encoding="utf-8")) if os.path.isfile(sp) else {}


# ----------------------------------------------------------------------------------------------- эталоны (шаг 0.5)
ROW_RE = re.compile(r"^\|\s*-?\d+\|")
ETALON_COLS = {
    # Jones (APU_turbocharger, Jones_restart.cfg): экран — OUTER_ITER, avg[bgs][0..1], rms[Rho][0], rms[RhoE][0],
    # rms[Rho][1], ...; история TURBO_PERF зоны 1 (весь венец): MassFlowIn_1[1] (вход статора), MassFlowOut_2[1]
    # (выход колеса), PRTS[1], TotStaticEff[1] (проценты). Ось частоты: rotor.cfg RAMP_MOTION_FRAME_COEFF= (0, 39, 500).
    # Знак: TURBO_PERF считает расход как Density * Velocity[0] * Area по нормальной турбо-составляющей
    # (SU2_CFD/src/output/CTurboOutput.cpp:77) — на входе и на выходе оба положительны (так и в частичной истории
    # Jones локально), поэтому выход берём со знаком минус: критерий «вход > 0 > выход» общий с нашими прогонами.
    "jones": {"screen_rho": [2, 4], "m_in": "MassFlowIn_1[1]", "m_out": "MassFlowOut_2[1]", "pr": "PRTS[1]",
              "eta": "TotStaticEff[1]", "eta_pct": True, "kind": "turbine", "m_out_sign": -1.0},
}


def _open_text(path: str) -> str:
    if path.endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
            return f.read()
    with open(path, encoding="utf-8", errors="replace") as f:
        return f.read()


def screen_rows(text: str) -> list:
    """Строки экрана SU2 после «Begin Solver»: [итерация, значения…] (как TestCases/TestCase.py)."""
    rows, started = [], False
    for line in text.splitlines():
        if not started:
            started = "Begin Solver" in line
            continue
        s = line.strip()
        if not ROW_RE.match(s):
            continue
        parts = s[1:-1].split("|")
        try:
            rows.append([int(parts[0])] + [float(x) for x in parts[1:]])
        except ValueError:
            continue
    return rows


def csv_columns(text: str) -> dict:
    rows = [r for r in csv.reader(io.StringIO(text)) if r]
    if not rows:
        return {}
    head = [h.strip().strip('"') for h in rows[0]]
    out = {h: [] for h in head}
    for r in rows[1:]:
        if len(r) != len(head):
            continue
        for h, x in zip(head, r):
            try:
                out[h].append(float(x))
            except ValueError:
                out[h].append(float("nan"))
    return out


def evaluate_etalon(log_text: str, csv_text: str, case: str, base_iter: int, crit: dict | None = None) -> dict:
    """Шаг 0.5: история эталона с нуля через критерии v3 (ряды по экрану — каждые N итераций; расход, π, η — по
    истории, каждую итерацию) и через критерии v2 (падение от нулевой строки >= 3, наклон <= +0,05 за 200, дисбаланс
    <= 1 % за 50 строк, расход меняется <= 0,5 % за 200). Физичность: турбина — 0,5 <= η < 1 и π (расширения) > 1."""
    cfg = ETALON_COLS[case]
    rows = screen_rows(log_text)
    h = csv_columns(csv_text)
    if not rows or not h:
        return {"error": "нет строк экрана или истории"}
    step = (rows[-1][0] - rows[0][0]) / max(len(rows) - 1, 1) if len(rows) > 1 else 1.0
    out = {"case": case, "base_iter": base_iter, "screen_rows": len(rows), "screen_step_iter": step,
           "history_rows": len(next(iter(h.values())))}
    m_in, m_out = h.get(cfg["m_in"], []), h.get(cfg["m_out"], [])
    m_out = [cfg.get("m_out_sign", 1.0) * x for x in m_out]
    pr, eta = h.get(cfg["pr"], []), h.get(cfg["eta"], [])
    if cfg.get("eta_pct"):
        eta = [x / 100.0 for x in eta]
    it_col = h.get("Outer_Iter") or h.get("Inner_Iter") or list(range(len(m_in)))
    base_h = next((i for i, it in enumerate(it_col) if it >= base_iter), None)
    phys_ok = bool(eta and _fin(eta[-1]) and 0.5 <= eta[-1] < 1.0 and pr and _fin(pr[-1]) and pr[-1] > 1.0)
    per_zone = {}
    for j in cfg["screen_rho"]:
        rho = [r[j + 1] for r in rows if len(r) > j + 1]
        base_s = next((i for i, r in enumerate(rows) if r[0] >= base_iter), None)
        s_rho = {"rho": rho}
        e_rho = evaluate_series(s_rho, base_s, None, None, rows_per_iter=1.0 / step, crit=crit)
        per_zone[str(j)] = {"drops": e_rho["drops"], "residual_drop_ge_3": e_rho["criteria"]["residual_drop_ge_3"],
                            "residual_not_growing": e_rho["criteria"]["residual_not_growing"],
                            "slope_per_100_iter": e_rho["values"]["rms_rho_slope_per_100_iter"]}
    s_h = {"rho": [0.0] * len(m_in), "m_in": m_in, "m_out": m_out, "pr": pr, "eta": eta}
    e_h = evaluate_series(s_h, base_h, {"ok": phys_ok}, None, crit=crit)
    v3 = dict(e_h["criteria"])
    v3["residual_drop_ge_3"] = all(z["residual_drop_ge_3"] for z in per_zone.values())
    v3["residual_not_growing"] = all(z["residual_not_growing"] for z in per_zone.values())
    must = [k for k in v3 if k not in ("residual_drop_ge_3", "field_physical") and v3[k] is not None]
    all_but = all(v3[k] for k in must)
    verdict = ("diverged" if not v3["no_nan"] else "not_base" if base_h is None else
               "success" if all_but and v3["residual_drop_ge_3"] else "established" if all_but else "reached_base")
    out["v3"] = {"verdict": verdict, "criteria": v3, "per_zone_residual": per_zone, "values": e_h["values"]}
    # v2: как sweep_ramp.GATES["final"] — от нулевой строки, окна в строках истории
    v2 = {}
    for j, z in per_zone.items():
        v2[f"drop_from_zero_{j}"] = z["drops"].get("drop_from_zero")
    imb50 = [abs(a + b) / abs(a) for a, b in zip(m_in[-50:], m_out[-50:]) if _fin(a) and _fin(b) and a != 0]
    seg = m_in[-201:]
    m_ch = rel_range(seg) if len(seg) == 201 else None
    rho_last = {j: [r[int(j) + 1] for r in rows if len(r) > int(j) + 1] for j in per_zone}
    # наклон за 200 итераций: порядков/100 строк экрана x (1/step строк на итерацию) = порядков/100 итераций
    sl200 = {j: (slope_per_100(v[-max(int(200 / step), 10):]) or 0.0) * (1.0 / step) for j, v in rho_last.items()}
    v2_ok = {"drop_ge_3_from_zero": all(_fin(x) and x >= 3.0 for x in v2.values()),
             "imbalance_le_1pct_50rows": bool(imb50) and sum(imb50) / len(imb50) <= 0.01,
             "m_in_change_le_0p5pct_200": _fin(m_ch) and m_ch <= 0.005,
             "slope_le_0p05": all(x <= 0.05 for x in sl200.values()),
             "physical_turbine": phys_ok}
    out["v2"] = {"criteria": v2_ok, "values": dict(v2, imbalance_mean_50=sum(imb50) / len(imb50) if imb50 else None,
                                                   m_in_change_200=m_ch, slope_200=sl200),
                 "verdict": "success" if all(v2_ok.values()) else "not_success"}
    out["note"] = ("сошедшийся эталон без success — ошибка в критериях, а не в эталоне (шаг 0.5 стратегии v3); "
                   "поле (нефизичные узлы) у эталона не проверяется")
    out["v31"] = etalon_v31(out["v3"], h, base_iter, crit)
    out["v32"] = etalon_v32(out["v3"], h, base_iter, crit)
    return out


# ----------------------------------------------------------------------------------------------- v3.1 (после 7edd)
# Прогон 20261204T031346Z-7edd (su2_v3_verdict.json, README, «Вердикт v3»): критерий дисбаланса v3 смешал сходимость
# с погрешностью измерения расхода.
#  1) Эталон Jones сошёлся до машинного нуля (rms[Rho] −19,2 и −19,1; η, π и расход за 1000 итераций не менялись),
#     η_ts 82,2861 % при эталоне TestCases 82,286 %, но получил reached_base: MassFlowIn_1[1] (вход статора) и
#     MassFlowOut_2[1] (выход колеса) — расходы одного канала двух разных венцов (отношение 1,1512; выход 0,0200556 кг/с
#     при эталоне 0,020056). Шаг венцов разный (MARKER_PERIODIC Jones_restart.cfg v8.6.0: 18,947° и 22,5° — 19 и 16
#     каналов, отношение 1,1875): он объясняет основную часть отношения, остаток −3,1 % по сводке не объяснён (внутри
#     венца или на смешивающей плоскости). Шаг 0.5 не пройден из-за критерия: дисбаланс эталона — внутри венца, и его
#     проверяют ворота etalon_v31 (gate) по истории с S3.
#  2) Колёса первого порядка (MUSCL_FLOW= NO) остановил сам SU2 по CONV_RESIDUAL_MINVAL −10, расход на входе за 1000
#     итераций стоит до 2e-9…6e-8, а дисбаланс по узлам маркеров (Avg_Massflow, MARKER_ANALYZE) — 0,52–1,08 %; у второго
#     порядка на плато — 0,04–0,06 %. Решение не меняется, а дисбаланс стоит — значит, это не итерационная невязка;
#     что это погрешность расхода на сетке, проверяет только сгущение сетки (medium; не сделано). Довод «от длины базы
#     не зависит» (c13: 12 500 итераций базы — 1,014 %, c04: 2 677 — 1,027 %) слабее: сравниваются разные сочетания.
# v3.1: сходимость — невязка (падение >= 3 порядков от опорной строки или останов SU2 по CONV_RESIDUAL_MINVAL) и
# стационарность (η, π, расход на входе и — по истории — на выходе за окно); дисбаланс — погрешность расхода точки с
# санитарным порогом 1,5 %: порог выше наблюдённого максимума 1,08 %, то есть подобран под эти данные. Проба на новых
# колёсах (jobs_l3_v3_probe.json) проверяет только, что он держится на них; принять его для полного L3 — решение
# владельца. На данных 7edd v3.1 отличается от v3 только порогом: у всех строк у −10 падение >= 3 порядков
# (su2_v3_verdict.json, v31.what_changed). Пороги приняты здесь, не из документации SU2.
CRIT_V31 = dict(CRIT, imb_tol=0.015, m_out_range_rel_max=0.001, su2_floor_log10=-10.0, su2_floor_tol=0.005)
V31_NOTE = ("v3.1: невязка — падение >= 3 порядков от опорной строки базы или останов SU2 по CONV_RESIDUAL_MINVAL "
            "(−10 шаблона); стационарность — η, π, расход на входе (и на выходе, если есть история) за 1000 итераций; "
            "дисбаланс <= 1,5 % — погрешность расхода точки, а не сходимость (порог подобран выше наблюдённого 1,08 %: "
            "проба проверяет, что он держится на новых колёсах, сетка medium — что это погрешность сетки; принять его "
            "для полного L3 — решение владельца); у эталона — дисбаланс внутри каждого венца, ворота шага 0.5 — "
            "etalon_v31 gate")


def su2_floor(rho_last, crit: dict | None = None) -> bool:
    """SU2 остановился сам по CONV_RESIDUAL_MINVAL: последняя строка rms[Rho] не выше порога + допуск."""
    c = dict(CRIT_V31, **(crit or {}))
    return bool(_fin(rho_last) and rho_last <= c["su2_floor_log10"] + c["su2_floor_tol"])


def v31_from_numbers(n: dict, crit: dict | None = None) -> dict:
    """Вердикт v3.1 по числам расчёта (а не по флагам v3). n: no_nan, base_reached, base_iters (окна — только внутри
    базы: короче окна — критерий окна не выполнен, как в v3), field_bad_frac (None — не проверялось), pr_last,
    eta_last, pr_1d (None — физичность π только > 1), drop_from_base_ref, rho_last, slope_per_100_iter, sign_ok,
    imbalance_mean, eta_range, pr_range_rel, m_in_range_rel, m_out_range_rel (None — истории выхода нет; так у сводок
    7edd). Возвращает критерии, вердикт и что не проверено. Ключ дисбаланса — imbalance_le_1p5pct (история; при
    переопределённом imb_tol имя не меняется — для нового порога v32_from_numbers)."""
    return _numbers_verdict(n, dict(CRIT_V31, **(crit or {})), "imbalance_le_1p5pct", V31_NOTE)


def residual_branch(drop_ok: bool, floor: bool, plateau_ok: bool | None = None) -> str:
    """По какой ветви засчитана невязка (первая выполненная по порядку): drop — падение от опорной строки базы >=
    drop_min_orders, floor — останов SU2 по CONV_RESIDUAL_MINVAL, plateau — полка v3.3 (plateau_check), none — ни одна."""
    if drop_ok:
        return "drop"
    if floor:
        return "floor"
    if plateau_ok:
        return "plateau"
    return "none"


def _numbers_verdict(n: dict, c: dict, imb_key: str, note: str, plateau: bool | None = None) -> dict:
    """Общая часть v3.1, v3.2 и v3.3 по числам: c — полная таблица порогов, imb_key — имя флага дисбаланса; plateau —
    итог ветви полки v3.3 (plateau_check ok; None у v3.1 и v3.2 — ветви нет). Ветвь полки меняет только
    residual_converged (ИЛИ к падению и полу): прочие флаги и порядок вердиктов — общие, поэтому вердикт v3.3 не хуже
    v3.2 на тех же числах."""
    bi = n.get("base_iters")

    def full(w):
        return bi is None or (_fin(bi) and bi >= c[w])
    import sweep_ramp as SW  # noqa: E402 — пороги физичности как у гейтов (PHYS)
    ph = SW.PHYS
    pr, eta, pr1 = n.get("pr_last"), n.get("eta_last"), n.get("pr_1d")
    phys = bool(_fin(pr) and pr > 1.0 and (not _fin(pr1) or pr <= ph["pr_max_factor"] * pr1)
                and _fin(eta) and ph["eta_min"] <= eta < ph["eta_max"])
    bad = n.get("field_bad_frac")
    floor = su2_floor(n.get("rho_last"), c)
    d3 = n.get("drop_from_base_ref")
    sl = n.get("slope_per_100_iter")
    mo = n.get("m_out_range_rel")
    drop_ok = bool(_fin(d3) and d3 >= c["drop_min_orders"])
    crit_flags = {
        "no_nan": bool(n.get("no_nan")),
        "base_reached": bool(n.get("base_reached")),
        "field_physical": None if bad is None else bool(_fin(bad) and bad <= c["field_bad_max"]),
        "pr_eta_physical": phys,
        "residual_converged": bool(drop_ok or floor or plateau),
        "residual_not_growing": bool(floor or (full("slope_window") and _fin(sl) and sl <= c["slope_max"])),
        imb_key: bool(full("imb_window") and n.get("sign_ok") and _fin(n.get("imbalance_mean"))
                      and n["imbalance_mean"] <= c["imb_tol"]),
        "eta_stable": bool(full("stab_window") and _fin(n.get("eta_range")) and n["eta_range"] <= c["eta_range_max"]),
        "pr_stable": bool(full("stab_window") and _fin(n.get("pr_range_rel"))
                          and n["pr_range_rel"] <= c["pr_range_rel_max"]),
        "inflow_stable": bool(full("stab_window") and _fin(n.get("m_in_range_rel"))
                              and n["m_in_range_rel"] <= c["m_in_range_rel_max"]),
        "outflow_stable": None if mo is None else bool(full("stab_window") and _fin(mo)
                                                       and mo <= c["m_out_range_rel_max"]),
    }
    unchecked = [k for k, v in crit_flags.items() if v is None]
    must = [k for k, v in crit_flags.items() if v is not None and k != "residual_converged"]
    all_but = all(crit_flags[k] for k in must)
    if not crit_flags["no_nan"]:
        verdict = "diverged"
    elif not crit_flags["base_reached"]:
        verdict = "not_base"
    elif all_but and crit_flags["residual_converged"]:
        verdict = "success"
    elif all_but:
        verdict = "established"
    else:
        verdict = "reached_base"
    return {"verdict": verdict, "criteria": crit_flags, "unchecked": unchecked, "su2_floor": floor,
            "residual_branch": residual_branch(drop_ok, floor, plateau),
            "failed": [k for k in must + ["residual_converged"] if crit_flags[k] is False], "note": note}


def numbers_from_merged_row(r: dict) -> dict:
    """Числа строки сводки factorial_su2.merge (aws/su2_factorial_v3_*.json) для v31_from_numbers: падение, последняя
    строка, наклон, дисбаланс, размахи — из drops и values_v3; NaN — по вердикту останова (diverged/error) и записи
    divergence; поле — доля нефизичных узлов (values.field_bad_frac), а при её отсутствии — флаг criteria_v3."""
    v, d = r.get("values_v3") or {}, r.get("drops") or {}
    bad = (r.get("values") or {}).get("field_bad_frac")
    if bad is None:
        fp = (r.get("criteria_v3") or {}).get("field_physical")
        bad = None if fp is None else (0.0 if fp else 1.0)
    return {"no_nan": r.get("verdict") not in ("diverged", "error") and not r.get("divergence"),
            "base_reached": int(v.get("base_iters") or 0) > 0, "base_iters": int(v.get("base_iters") or 0),
            "field_bad_frac": bad,
            "pr_last": v.get("pr_last"), "eta_last": v.get("eta_last"), "pr_1d": None,
            "drop_from_base_ref": d.get("drop_from_base_ref"), "rho_last": d.get("rho_last"),
            "slope_per_100_iter": v.get("rms_rho_slope_per_100_iter"), "sign_ok": v.get("sign_ok_window"),
            "imbalance_mean": v.get("imbalance_mean"), "eta_range": v.get("eta_range"),
            "pr_range_rel": v.get("pr_range_rel"), "m_in_range_rel": v.get("m_in_range_rel"), "m_out_range_rel": None,
            # ветвь полки v3.3: падение от холодного старта до последней строки — из drops сводки; окна 3000 итераций в
            # сводке нет — худшая строка окна, наклон и размахи полки не проверены (None), ветвь закрыта; P1 решает только
            # верхняя граница (drop_from_zero < порога — не выполнено)
            "rho_zero": d.get("rho_zero"), "drop_from_zero": d.get("drop_from_zero"), "drop_from_zero_plateau": None,
            "plateau_window_full": None, **{k: None for k in PLATEAU_WINDOW_KEYS}}


def evaluate_run_v31(out_dir: str, pr_1d: float | None, field: dict | None = None, summ: dict | None = None,
                     strat: dict | None = None, crit: dict | None = None) -> dict:
    """Вердикт v3.1 расчёта колеса по папке выхода (истории шагов): числа — evaluate_run (v3) плюс размах расхода на
    выходе за окно стационарности внутри base."""
    c = dict(CRIT_V31, **(crit or {}))
    n, v3, s = run_numbers(out_dir, pr_1d, field, summ, strat, c)
    return _run_record(v31_from_numbers(n, c), n, v3, s)


def evaluate_run_v32(out_dir: str, pr_1d: float | None, field: dict | None = None, summ: dict | None = None,
                     strat: dict | None = None, crit: dict | None = None) -> dict:
    """Вердикт v3.2 расчёта колеса по папке выхода: те же числа, что у evaluate_run_v31, критерии v32_from_numbers
    (порог дисбаланса CRIT_V32 — от сошедшегося эталона)."""
    c = dict(CRIT_V32, **(crit or {}))
    n, v3, s = run_numbers(out_dir, pr_1d, field, summ, strat, c)
    return _run_record(v32_from_numbers(n, c), n, v3, s)


def _run_record(out: dict, n: dict, v3: dict, s: dict) -> dict:
    v = v3.get("values") or {}
    out["values"] = dict(n, m_in_last=v.get("m_in_last"),
                         m_out_last=(s["m_out"][-1] if s["m_out"] else None), base_iters=v.get("base_iters"))
    out["v3_verdict"] = v3.get("verdict")
    return out


def run_numbers(out_dir: str, pr_1d: float | None, field: dict | None, summ: dict | None, strat: dict | None,
                c: dict) -> tuple:
    """Числа расчёта для v31_from_numbers / v32_from_numbers / v33_from_numbers по папке выхода: evaluate_run (v3)
    плюс размах расхода на выходе за окно стационарности c['stab_window'] внутри base, падение от холодного старта
    (строка 0 склеенной истории) до последней строки (справочно) и до худшей строки окна полки (опора P1), числа полки за
    окно c['plateau_window'] (по умолчанию — CRIT_V33) с номерами строк, откуда они взяты. Возвращает (числа, итог v3,
    ряды)."""
    summ = summ if summ is not None else json.load(open(os.path.join(out_dir, "sweep_summary.json"), encoding="utf-8"))
    v3 = evaluate_run(out_dir, pr_1d, field, summ, strat)
    s = run_series(out_dir, summ, strat)
    b0 = s["_base_start"]
    mo = None
    if b0 is not None:
        w = list(s["m_out"][b0:])
        if len(w) >= c["stab_window"]:
            mo = rel_range(w[-c["stab_window"]:])
    v, d = v3.get("values") or {}, v3.get("drops") or {}
    n = {"no_nan": v3["criteria"]["no_nan"], "base_reached": b0 is not None, "base_iters": v.get("base_iters") or 0,
         "field_bad_frac": None if field is None else field.get("bad_frac"), "pr_last": v.get("pr_last"),
         "eta_last": v.get("eta_last"), "pr_1d": pr_1d, "drop_from_base_ref": d.get("drop_from_base_ref"),
         "rho_last": d.get("rho_last"), "slope_per_100_iter": v.get("rms_rho_slope_per_100_iter"),
         "sign_ok": v.get("sign_ok_window"), "imbalance_mean": v.get("imbalance_mean"), "eta_range": v.get("eta_range"),
         "pr_range_rel": v.get("pr_range_rel"), "m_in_range_rel": v.get("m_in_range_rel"),
         "m_out_range_rel": mo if mo is not None else float("nan"),
         # откуда уровни невязки: строка 0 — холодный старт первого шага (опора полки), опорная строка базы — опора
         # ветви падения (начало base или конец рампы давления базы, base_ref_shift)
         "rho_zero": d.get("rho_zero"), "rho_zero_row": d.get("row_of_zero"), "drop_from_zero": d.get("drop_from_zero"),
         "base_start_row": b0, "base_ref_row": d.get("base_ref_row"), "rho_base_ref": d.get("rho_base_ref"),
         "base_ref_shift_iter": v.get("base_ref_shift_iter")}
    n.update(plateau_numbers(s, b0, int(c.get("plateau_window", CRIT_V33["plateau_window"]))))
    # опора P1 полки: падение от строки 0 до худшей (максимальной) строки окна полки — не до последней строки
    rz, rm = n.get("rho_zero"), n.get("rho_max_plateau")
    n["drop_from_zero_plateau"] = (rz - rm) if _fin(rz) and _fin(rm) else None
    return n, v3, s


ROW_IN_RE = re.compile(r"^MassFlowIn_(\d+)\[1\]$")
ROW_OUT_RE = re.compile(r"^MassFlowOut_(\d+)\[1\]$")


def etalon_row_imbalance(h: dict, base_row: int | None, window: int) -> dict:
    """Дисбаланс внутри каждого венца эталона по истории TURBO_PERF: |вход − выход| / вход для пар столбцов
    MassFlowIn_k[1] и MassFlowOut_k[1] одного венца k (оба положительны: CTurboOutput.cpp:77) — среднее за последние
    window строк базы. Пары разных венцов не сравниваются: у них разный шаг (расход одного канала)."""
    ins = {ROW_IN_RE.match(k).group(1): k for k in h if ROW_IN_RE.match(k)}
    outs = {ROW_OUT_RE.match(k).group(1): k for k in h if ROW_OUT_RE.match(k)}
    res = {}
    for row in sorted(set(ins) & set(outs), key=int):
        a, b = h[ins[row]], h[outs[row]]
        if base_row is None:
            res[row] = {"columns": [ins[row], outs[row]], "imbalance_mean": None, "window_full": False}
            continue
        a, b = a[base_row:][-window:], b[base_row:][-window:]
        pairs = [(x, y) for x, y in zip(a, b) if _fin(x) and _fin(y) and x > 0 and y > 0]
        imb = [abs(x - y) / x for x, y in pairs]
        res[row] = {"columns": [ins[row], outs[row]], "imbalance_mean": (sum(imb) / len(imb)) if imb and
                    len(imb) == len(a) else None, "window_full": len(a) >= window, "sign_ok": len(pairs) == len(a)}
    return res


ETALON_MIN_ROWS = 2     # Jones — статор и колесо: ворота шага 0.5 требуют пары вход/выход у каждого из двух венцов


def etalon_v31(v3: dict, h: dict, base_iter: int, crit: dict | None = None) -> dict:
    """Шаг 0.5 по v3.1: критерии v3 эталона, но дисбаланс — внутри каждого венца (etalon_row_imbalance) с порогом
    v3.1. Венцов с парой столбцов MassFlowIn_k[1]/MassFlowOut_k[1] меньше ETALON_MIN_ROWS — дисбаланс не проверен
    (None, unchecked), и вердикт не success, а not_checked (всё прочее выполнено): непроверенный критерий не открывает
    ворота. Ворота шага 0.5 — gate.ok: вердикт success, imbalance_rows_le_1p5pct is True, венцов >= ETALON_MIN_ROWS.
    between_rows — отношение выхода венца k ко входу венца k+1 (справочно, не критерий: расход одного канала, у
    венцов разный шаг)."""
    return _etalon_rows_verdict(v3, h, base_iter, dict(CRIT_V31, **(crit or {})), "imbalance_rows_le_1p5pct", V31_NOTE)


def _etalon_rows_verdict(v3: dict, h: dict, base_iter: int, c: dict, imb_key: str, note: str) -> dict:
    """Общая часть etalon_v31 и etalon_v32: c — полная таблица порогов, imb_key — имя флага дисбаланса венцов."""
    it_col = h.get("Outer_Iter") or h.get("Inner_Iter") or []
    base_h = next((i for i, it in enumerate(it_col) if it >= base_iter), None)
    rows = etalon_row_imbalance(h, base_h, c["imb_window"])
    cr = dict(v3.get("criteria") or {})
    cr.pop("imbalance_le_0p5pct", None)
    vals = [r["imbalance_mean"] for r in rows.values()]
    cr[imb_key] = (None if len(rows) < ETALON_MIN_ROWS else
                   bool(all(_fin(x) and x <= c["imb_tol"] for x in vals)
                        and all(r.get("sign_ok") for r in rows.values())))
    must = [k for k in cr if k not in ("residual_drop_ge_3", "field_physical") and cr[k] is not None]
    all_but = all(cr[k] for k in must)
    if not cr.get("no_nan"):
        verdict = "diverged"
    elif not cr.get("base_reached"):
        verdict = "not_base"
    elif not all_but:
        verdict = "reached_base"
    elif cr[imb_key] is None:
        verdict = "not_checked"
    else:
        verdict = "success" if cr.get("residual_drop_ge_3") else "established"
    between = {}
    if base_h is not None:
        ins = {ROW_IN_RE.match(k).group(1): k for k in h if ROW_IN_RE.match(k)}
        outs = {ROW_OUT_RE.match(k).group(1): k for k in h if ROW_OUT_RE.match(k)}
        for k in sorted(outs, key=int):
            nxt = str(int(k) + 1)
            if nxt in ins:
                a, b = h[outs[k]][base_h:][-c["imb_window"]:], h[ins[nxt]][base_h:][-c["imb_window"]:]
                q = [y / x for x, y in zip(a, b) if _fin(x) and _fin(y) and x > 0]
                between[f"{k}->{nxt}"] = {"columns": [outs[k], ins[nxt]],
                                          "in_next_over_out_mean": (sum(q) / len(q)) if q else None}
    gate = {"ok": bool(verdict == "success" and cr[imb_key] is True
                       and len(rows) >= ETALON_MIN_ROWS),
            "rows_with_pairs": len(rows), "min_rows": ETALON_MIN_ROWS,
            "rule": (f"ворота шага 0.5: вердикт success, {imb_key} is True (каждый венец <= "
                     f"{c['imb_tol']:g} за {c['imb_window']} итераций базы), венцов с парой вход/выход >= "
                     f"{ETALON_MIN_ROWS}")}
    return {"verdict": verdict, "criteria": cr, "rows": rows, "between_rows": between, "gate": gate,
            "unchecked": [k for k, v in cr.items() if v is None], "note": note}


# ----------------------------------------------------------------------------------------------- v3.2 (после шага 0.5)
# Шаг 0.5 по v3.1 на истории эталона с S3 (сессия с ключами AWS, 04.12.2026: criteria_v3.py etalon на истории
# эталона Jones прогона 20261204T031346Z-7edd, повторы r1 и r2 одинаковы; выгрузка итога — V32_ETALON["export"],
# коммит f3d6d16): v31.verdict reached_base — выполнены все критерии, кроме imbalance_rows_le_1p5pct: дисбаланс венца 1
# — 0,9759 %, венца 2 — 1,5113 % (порог 1,5 % превышен на 0,0113 п. п.); gate {ok: false, rows_with_pairs: 2,
# min_rows: 2}; between_rows 1->2 — 1,145231; невязка упала на 13,6 порядка (итог сессии, в выгрузке нет). По правилу
# стратегии сошедшийся эталон, не прошедший критерий, — ошибка критерия, а не эталона: порог 1,5 % v3.1 подобран выше
# наблюдённого на колёсах 7edd (1,08 %), а не по эталону.
# v3.2 = v3.1 с порогом дисбаланса от эталона: наибольший дисбаланс венца сошедшегося эталона x 1,1 = 1,1 x 0,015113 =
# 0,0166243 -> 0,0166 (4 знака). Решение принято по числам итога сессии до выгрузки (5 знаков: 1,1 x 0,01511 =
# 0,016621 -> 0,0166 — тот же порог; V32_PROVENANCE["decision_time"]). Решение 04.12.2026, вечер (распоряжение владельца
# принимать рекомендованные варианты; в повторном окне рекомендован «По эталону +10 %»): порог заменяет 1,5 % критериев
# v3.1 в воротах эталона (etalon_v32) и выбранный во втором окне (день) порог 1,5 % для L3 — критерий точки
# (v32_from_numbers, evaluate_run_v32) и порог полного L3; владелец может вернуть. Повтор criteria_v3.py etalon (блок
# v32) по истории с S3 — до пробы. Порог по одному эталону — оценка; что дисбаланс колёс — погрешность сетки, проверяет
# medium.
V32_ETALON = {
    "run_id": "20261204T031346Z-7edd", "case": "jones", "repeats": ["r1", "r2"], "repeats_identical": True,
    "rows_imbalance_mean": {"1": 0.009759, "2": 0.015113},
    "between_rows_in_next_over_out": {"1->2": 1.145231},
    "residual_drop_orders": 13.6,
    "v31": {"verdict": "reached_base", "failed": ["imbalance_rows_le_1p5pct"],
            "gate": {"ok": False, "rows_with_pairs": 2, "min_rows": 2}},
    "export": "routes/gtu/platform/su2/aws/su2_etalon_v31_20261204T031346Z-7edd.json",
    "source": ("criteria_v3.py etalon (блок v31) по истории шага 0 эталона с S3 — сессия с ключами AWS, 04.12.2026; "
               "выгрузка итога — export (коммит f3d6d16, повторы r1 и r2; дисбаланс венцов и between_rows — 6 знаков); "
               "residual_drop_orders — из итога той сессии, в выгрузке его нет"),
    "decision_time_rows_imbalance_mean": {"1": 0.00976, "2": 0.01511},
}
V32_FACTOR = 1.1        # +10 % к наибольшему дисбалансу венца сошедшегося эталона (вариант «По эталону +10 %»)
V32_NDIGITS = 4         # округление порога (доля): 0,0166243 -> 0,0166


def tol_from_etalon(rows, factor: float = V32_FACTOR, ndigits: int = V32_NDIGITS) -> float:
    """Порог дисбаланса по эталону: round(factor x наибольший дисбаланс венца, ndigits). rows — {венец: доля} или
    список долей; пусто, нечисло или отрицательное — ValueError (порог без эталона не выводится)."""
    vals = list(rows.values()) if isinstance(rows, dict) else list(rows)
    if not vals or not all(_fin(x) and x >= 0 for x in vals):
        raise ValueError(f"дисбаланс венцов эталона {rows!r}: нужны неотрицательные числа")
    return round(factor * max(vals), ndigits)


V32_IMB_TOL = tol_from_etalon(V32_ETALON["rows_imbalance_mean"])
CRIT_V32 = dict(CRIT_V31, imb_tol=V32_IMB_TOL)
_V32_MAX = max(V32_ETALON["rows_imbalance_mean"].values())
V32_PROVENANCE = {
    "version": "v3.2", "imb_tol": V32_IMB_TOL,
    "rule": "imb_tol = round(factor x max(дисбаланс венцов сошедшегося эталона), ndigits)",
    "etalon": V32_ETALON, "max_row_imbalance": _V32_MAX, "factor": V32_FACTOR,
    "raw": round(V32_FACTOR * _V32_MAX, 9), "ndigits": V32_NDIGITS,
    "rounding_delta": round(V32_FACTOR * _V32_MAX - V32_IMB_TOL, 9),
    "margin_over_etalon_max": round(V32_IMB_TOL - _V32_MAX, 9),
    "replaces": {"v3.1": CRIT_V31["imb_tol"], "v3": CRIT["imb_tol"]},
    "applies_to": ["ворота шага 0.5: каждый венец эталона (etalon_v32, gate.ok)",
                   "критерий точки L3 (v32_from_numbers, evaluate_run_v32; l3_line.py point)",
                   "порог полного L3 (make_jobs_l23.py --l3-v3 --decision-threshold)"],
    "basis": ("правило стратегии: сошедшийся эталон, не прошедший критерий, — ошибка критерия, а не эталона; порог "
              "1,5 % v3.1 подобран выше наблюдённого на колёсах 7edd (1,08 %), эталон его превысил (венец 2)"),
    "decision": ("решение 04.12.2026, вечер, по распоряжению владельца «Все решения принимай \"рекомендованные\", если "
                 "что — завтра переделаем»: в повторном окне рекомендован вариант «По эталону +10 %», он принят; заменяет "
                 "порог 1,5 % критериев v3.1 в воротах эталона (шаг 0.5) и выбранный во втором окне (день) порог 1,5 % "
                 "для L3 (проба и полный L3); владелец может вернуть (routes/gtu/README.md, «Решения 04.12.2026, вечер»)"),
    "decision_time": {
        "rows_imbalance_mean": V32_ETALON["decision_time_rows_imbalance_mean"],
        "max_row_imbalance": max(V32_ETALON["decision_time_rows_imbalance_mean"].values()),
        "raw": round(V32_FACTOR * max(V32_ETALON["decision_time_rows_imbalance_mean"].values()), 9),
        "imb_tol": tol_from_etalon(V32_ETALON["decision_time_rows_imbalance_mean"]),
        "note": ("решение принято по числам итога сессии с ключами до выгрузки (5 знаков); по выгрузке (6 знаков) — тот "
                 "же порог")},
    "not_proven": ("порог — по одному эталону (Jones, турбина) — оценка; что дисбаланс колёс 7edd (0,52–1,08 %) — "
                   "погрешность сетки, проверяет только сетка medium; ворота v3.2 на истории — повтор "
                   "criteria_v3.py etalon (блок v32) до пробы"),
}
V32_NOTE = (f"v3.2 = v3.1 с порогом дисбаланса от эталона: {V32_IMB_TOL:g} = round({V32_FACTOR:g} x {_V32_MAX:g}, "
            f"{V32_NDIGITS}) — наибольший дисбаланс венца сошедшегося эталона Jones (шаг 0.5 по истории с S3, "
            f"{V32_ETALON['run_id']}) x {V32_FACTOR:g}; порог 1,5 % v3.1 эталон не прошёл (ошибка критерия); сходимость "
            "— как в v3.1 (невязка и стационарность); у эталона — дисбаланс внутри каждого венца, ворота шага 0.5 — "
            "etalon_v32 gate; флаги imbalance_le_tol / imbalance_rows_le_tol, порог — в imb_tol")


def v32_from_numbers(n: dict, crit: dict | None = None) -> dict:
    """Вердикт v3.2 по числам расчёта — как v31_from_numbers, порог дисбаланса CRIT_V32 (от эталона); флаг —
    imbalance_le_tol, порог и версия — в записи (imb_tol, version)."""
    c = dict(CRIT_V32, **(crit or {}))
    out = _numbers_verdict(n, c, "imbalance_le_tol", V32_NOTE)
    out.update(version="v3.2", imb_tol=c["imb_tol"])
    return out


def etalon_v32(v3: dict, h: dict, base_iter: int, crit: dict | None = None) -> dict:
    """Шаг 0.5 по v3.2: как etalon_v31 (дисбаланс внутри каждого венца, не меньше ETALON_MIN_ROWS венцов с парой), порог
    CRIT_V32; флаг — imbalance_rows_le_tol, порог — в imb_tol записи и ворот. Ворота — gate.ok: вердикт success,
    imbalance_rows_le_tol is True, венцов >= ETALON_MIN_ROWS."""
    c = dict(CRIT_V32, **(crit or {}))
    out = _etalon_rows_verdict(v3, h, base_iter, c, "imbalance_rows_le_tol", V32_NOTE)
    out["gate"].update(imb_tol=c["imb_tol"], criterion="imbalance_rows_le_tol")
    out.update(version="v3.2", imb_tol=c["imb_tol"])
    return out


def rows_within_tol(rows: dict, tol: float) -> bool | None:
    """Только дисбаланс венцов против порога (без прочих критериев ворот): None — венцов меньше ETALON_MIN_ROWS или
    нечисла; иначе каждый венец <= tol. Для сверки по числам итога шага 0.5 (V32_ETALON) без истории."""
    vals = list(rows.values())
    if len(vals) < ETALON_MIN_ROWS or not all(_fin(x) for x in vals):
        return None
    return bool(all(x <= tol for x in vals))


# ----------------------------------------------------------------------------------------------- v3.3 (после пробы L3 №2)
# Проба L3 №2 (прогон 20261206T225116Z-6fe6; разбор по точкам — routes/gtu/funnel/aws/l3_v3/l3_v3_probe2_flags.json): у
# всех established-точек r01_j131_c1 и r25_j1018_c1 не выполнен ровно один флаг — residual_converged. Падение от
# опорной строки базы 0,54–2,97 порядка, а наклон rms[Rho] ~0 и размахи η, π и обоих расходов за 1000 итераций < 5e-7
# держатся тысячи итераций: невязка стоит на полке на 1–2 порядка ниже опоры. Точка входит в базу уже почти сошедшейся,
# и падение от начала base её штрафует — обратная сторона оговорки v3 выше («расчёт, вошедший в базу несошедшимся,
# проходит его легче»).
# v3.3 = v3.2 плюс третья ветвь невязки — полка (plateau_check); засчитывается, только если выполнены все пять условий:
#   P1 падение log10 rms[Rho] от строки 0 склеенной истории (холодный старт, M 0,05) до ХУДШЕЙ строки окна полки
#      (максимум rms[Rho] за последние 3000 итераций базы) >= 3 порядков — та же опора, что у v2 (sweep_ramp, rho_first),
#      и тот же порог, что у ветви падения. Не до последней строки: при цикле или шуме невязки (наклон МНК ~0, интегралы
#      застыли) вердикт тогда зависел бы от фазы последней строки — впадина давала success, гребень established
#      (замечание скептика к c8571c8). Падение до последней строки (drop_from_zero) пишется справочно и у сводки без окна
#      служит верхней границей: худшая строка окна не ниже последней, поэтому drop_from_zero < 3 закрывает P1;
#   P2 |наклон МНК rms[Rho]| за последние 3000 итераций базы <= 0,001 порядка на 100 итераций (1/5 slope_max);
#   P3 размахи за те же 3000 итераций: η_tt (абсолютный), π_tt, расход на входе и на выходе (к последнему) <= 1e-5;
#   P4 база >= 5000 итераций (окно 3000 + 2000 на переход после начала базы);
#   P5 поле проверено и нефизичных узлов <= 1e-4 (не проверено — ветвь закрыта).
# Прежние ветви (падение от опоры >= 3, останов SU2 по −10) и все прочие флаги v3.2 не меняются: v3.3 строго шире v3.2
# (добавлено только ИЛИ), ни один вердикт не хуже. Полка не даёт converged_skill. Отклонены: падение от максимума после
# ступеньки (между a_hold и base ступеньки нагрузки нет); падение от холодного старта без охраны (пропускает ещё
# сходящиеся c13_kv3 7edd); абсолютный уровень rms[Rho] (не нормирован между колёсами); «интегралы застыли» с порогами
# 1e-3 (8 ложных success на 7edd). Пороги приняты здесь (оценка), не из документации SU2; основание — V33_PROVENANCE.
# Применить v3.3 к пробе и полному L3 — решение владельца (окно через родительскую сессию). До него точка L3 судится v3.2,
# v3.3 пишется рядом (l3_line.py point: verdict_v33, residual_branch_v33, plateau_v33); перевердикт сохранённых историй
# по обеим версиям — reverdict_v33.py.
CRIT_V33 = dict(
    CRIT_V32,
    plateau_drop_zero_min=3.0,      # P1: порядков от строки 0 (холодный старт) до худшей (максимальной) строки окна полки
    plateau_window=3000,            # P2, P3: итераций базы в окне полки (последние)
    plateau_slope_abs_max=0.001,    # P2: |наклон| rms[Rho], порядков на 100 итераций (за окно — не больше 0,03)
    plateau_range_max=1e-5,         # P3: размах η (абсолютный), π, расхода на входе и на выходе (к последнему)
    plateau_base_min=5000,          # P4: итераций базы (окно не раньше 2000-й итерации базы)
    plateau_field_bad_max=1e-4,     # P5: доля нефизичных узлов (в 10 раз строже field_bad_max)
)
PLATEAU_KEYS = ("plateau_drop_zero_min", "plateau_window", "plateau_slope_abs_max", "plateau_range_max",
                "plateau_base_min", "plateau_field_bad_max")
PLATEAU_RANGE_KEYS = ("eta_range_plateau", "pr_range_rel_plateau", "m_in_range_rel_plateau", "m_out_range_rel_plateau")
# невязка в окне полки: худшая (максимальная) строка — опора P1, её номер в склеенной истории; размах — справочно (не порог)
PLATEAU_RHO_KEYS = ("rho_max_plateau", "rho_max_plateau_row", "rho_range_plateau")
PLATEAU_WINDOW_KEYS = ("slope_per_100_iter_plateau",) + PLATEAU_RANGE_KEYS + PLATEAU_RHO_KEYS
CRITERIA_VERSIONS = ("v3.2", "v3.3")     # версии критериев точки, которые пишутся рядом (перевердикт — обе)
CRITERIA_DEFAULT = "v3.3"                # вывод criteria_v3.py verdict и reverdict_v33.py без ключа --criteria
V33_PROVENANCE = {
    "version": "v3.3", "base": "v3.2 (CRIT_V32) без изменений", "added": {k: CRIT_V33[k] for k in PLATEAU_KEYS},
    "rule": ("residual_converged = [drop_from_base_ref >= drop_min_orders] ИЛИ [su2_floor] ИЛИ [plateau: P1 и P2 и P3 и P4 "
             "и P5]; P1 — падение от строки 0 до худшей (максимальной) строки окна полки, а не до последней: вердикт не "
             "зависит от фазы цикла или шума невязки; прочие флаги v3.2 — без изменений; полка не даёт converged_skill"),
    "data": {"run_id": "20261206T225116Z-6fe6", "flags": "routes/gtu/funnel/aws/l3_v3/l3_v3_probe2_flags.json",
             "control": "7edd (96 строк сводки), проба №1 0199, эталон Jones шага 0.5"},
    "basis": {
        "plateau_drop_zero_min": ("та же опора, что у v2 (rho_first, sweep_ramp) и тот же порог, что drop_min_orders; "
                                  "опора не "
                                  "зависит от длины a_hold: у сочетаний одного колеса rho_zero совпадает до 2e-4 (7edd); на "
                                  "7edd разделяет зависший второй порядок (0,007–0,90) и сошедшийся или вставший на полку "
                                  "первый (>= 3,09; по последней строке — верхняя граница падения до худшей строки окна); "
                                  "эталон >= 11,5; мера до худшей строки окна 3000, а не до последней: цикл rms[Rho] с "
                                  "нулевым наклоном при застывших интегралах иначе проходил по впадине и не проходил по "
                                  "гребню; у полок пробы №2 невязка за окно 3000 меняется не больше чем на 1,1e-4 порядка "
                                  "(оценка по траектории падения шагом 1300 итераций, l3_v3_probe2_flags.json; точно — "
                                  "перевердикт историй reverdict_v33.py)"),
        "plateau_slope_abs_max": ("1/5 slope_max; эталон на машинном нуле: −0,00067 и +0,00003; полки пробы №2 <= 2,3e-5 за "
                                  "3300–3900 итераций (запас > 40 раз); ещё сходящиеся отсекаются с запасом 20–34 раза "
                                  "(c13 −0,025, c05 −0,020…−0,028, r25 p110 −0,034)"),
        "plateau_range_max": ("полка должна быть стационарнее принятой по полу r14 p080 (η 1,13e-4, π 1,38e-4 за 1000) не "
                              "меньше чем в 10 раз; у полок пробы №2 < 5e-7 (запас 20 раз); ближайшие несошедшиеся: c13_kv3 "
                              "2,7e-5 (в 2,7 раза выше порога), r25 p110 7,8e-5–9e-5, c11/c12 >= 7,9e-5 по η; 1e-5 по η — "
                              "0,001 п. п., в 2600–3200 раз меньше смещения η первого порядка"),
        "plateau_window": ("3 окна стационарности; длиннее самой длинной вылазки невязки в данных (r01 p110: база 3400…5600, "
                           "+0,23 порядка)"),
        "plateau_base_min": ("окно 3000 + 2000 итераций на переход после начала базы (самое крутое изменение — первые "
                             "1400–2700 итераций базы); защищает от расчётов, обрезанных по времени; у кандидатов пробы №2 "
                             "база 11 650–13 650"),
        "plateau_field_bad_max": ("в 10 раз строже field_bad_max: у сошедшегося первого порядка 7edd <= 4,0e-6, у c11/c12 "
                                  "7,6e-4; полку, которую держит карман нефизичных узлов (r25 p060/p070 > 1e-3), ветвь не "
                                  "засчитывает"),
    },
    "not_proven": ("пороги подобраны на трёх колёсах (оценка); смещение состояния полки против полностью сошедшегося "
                   "решения не измерено (калибровка по точкам, сошедшимся по падению или полу, — по историям); запас P3 до "
                   "ещё сходящейся c13_kv3 — 2,7 раза; размах rms[Rho] в окне полки порогом не ограничен (rho_range_plateau "
                   "— справочно): цикл или шум невязки засчитывается, только если и худшая строка окна на >= 3 порядка ниже "
                   "холодного старта"),
    "decision": ("не применён к пробе и полному L3: решение владельца (окно через родительскую сессию); точка L3 судится "
                 "v3.2, v3.3 пишется рядом; перевердикт историй — reverdict_v33.py"),
}
V33_NOTE = ("v3.3 = v3.2 плюс ветвь невязки «полка»: падение от холодного старта (строка 0) до худшей строки окна полки "
            f">= {CRIT_V33['plateau_drop_zero_min']:g} порядков, |наклон| rms[Rho] за {CRIT_V33['plateau_window']} итераций "
            f"базы <= {CRIT_V33['plateau_slope_abs_max']:g} на 100 итераций, размахи η, π, расходов на входе и выходе за "
            f"то же окно <= {CRIT_V33['plateau_range_max']:g}, база >= {CRIT_V33['plateau_base_min']} итераций, "
            f"нефизичных узлов <= {CRIT_V33['plateau_field_bad_max']:g} (поле не проверено — ветвь закрыта); прежние "
            "ветви (падение от опоры, останов SU2) и прочие флаги — как в v3.2: v3.3 не хуже v3.2; пороги — оценка "
            "(V33_PROVENANCE)")


def plateau_numbers(s: dict, base_start: int | None, window: int, rows_per_iter: float = 1.0) -> dict:
    """Числа ветви полки v3.3 по рядам расчёта: окно — последние window итераций шага base (только внутри базы): МНК-
    наклон log10 rms[Rho] (порядков на 100 итераций), размах η (абсолютный), π, расхода на входе и на выходе
    (относительные, к последнему значению), худшая (максимальная) строка log10 rms[Rho] окна и её номер — опора P1, размах
    log10 rms[Rho] в окне (справочно) и строки окна в склеенной истории — откуда взяты числа. База короче окна —
    plateau_window_full false, числа None (условия P2 и P3 не выполнены); нечисло в невязке окна — худшей строки нет
    (None: P1 решает только верхняя граница по последней строке)."""
    out = {"plateau_window_iter": window, "plateau_window_full": False, "plateau_window_rows": None,
           **{k: None for k in PLATEAU_WINDOW_KEYS}}
    if base_start is None:
        return out
    rho = list(s.get("rho") or [])
    n = max(1, int(round(window * rows_per_iter)))
    if len(rho) - base_start < n:
        return out

    def seg(key):
        seq = list(s.get(key) or [])[base_start:]
        return seq[-n:] if len(seq) >= n else []
    rw = seg("rho")
    sl = slope_per_100(rw)
    i_max = max(range(len(rw)), key=lambda i: rw[i]) if rw and all(_fin(v) for v in rw) else None
    out.update(plateau_window_full=True, plateau_window_rows=[len(rho) - n, len(rho) - 1],
               rho_max_plateau=None if i_max is None else rw[i_max],
               rho_max_plateau_row=None if i_max is None else len(rho) - n + i_max, rho_range_plateau=abs_range(rw),
               slope_per_100_iter_plateau=(sl * rows_per_iter) if sl is not None else None,
               eta_range_plateau=abs_range(seg("eta")), pr_range_rel_plateau=rel_range(seg("pr")),
               m_in_range_rel_plateau=rel_range(seg("m_in")), m_out_range_rel_plateau=rel_range(seg("m_out")))
    return out


def plateau_check(n: dict, crit: dict | None = None) -> dict:
    """Ветвь полки v3.3 по числам расчёта (run_numbers или numbers_from_merged_row): условия P1–P5 (True, False или None —
    не проверено), ok — все пять True. Окно полки короче нужного (plateau_window_full false) — P2 и P3 не выполнены;
    чисел окна нет (сводка без окна 3000) — не проверены. P1 — по падению от строки 0 до худшей строки окна полки
    (drop_from_zero_plateau); его нет — по верхней границе: падение до последней строки (drop_from_zero) < порога закрывает
    P1 (худшая строка окна не ниже последней), иначе P1 не проверено. В записи — числа, пороги и откуда взяты уровни
    невязки."""
    c = dict(CRIT_V33, **(crit or {}))
    dz, dzp, sl, bi, bad = (n.get("drop_from_zero"), n.get("drop_from_zero_plateau"), n.get("slope_per_100_iter_plateau"),
                            n.get("base_iters"), n.get("field_bad_frac"))
    p1_min = c["plateau_drop_zero_min"]
    if dzp is not None:
        p1 = bool(_fin(dzp) and dzp >= p1_min)
    elif dz is not None and not (_fin(dz) and dz >= p1_min):
        p1 = False          # верхняя граница: до худшей строки окна падение не больше, чем до последней
    else:
        p1 = None
    short = n.get("plateau_window_full") is False
    rng = {k: n.get(k) for k in PLATEAU_RANGE_KEYS}
    by_range = {k: (None if v is None and not short else bool(_fin(v) and v <= c["plateau_range_max"]))
                for k, v in rng.items()}
    cond = {
        "P1_drop_from_zero": p1,
        "P2_slope_flat": (False if short else None if sl is None else
                          bool(_fin(sl) and abs(sl) <= c["plateau_slope_abs_max"])),
        "P3_integrals_frozen": (False if any(v is False for v in by_range.values()) else
                                None if any(v is None for v in by_range.values()) else True),
        "P4_base_long": None if bi is None else bool(_fin(bi) and bi >= c["plateau_base_min"]),
        "P5_field_clean": None if bad is None else bool(_fin(bad) and bad <= c["plateau_field_bad_max"]),
    }
    return {"ok": all(v is True for v in cond.values()), "conditions": cond, "ranges_ok": by_range,
            "failed": [k for k, v in cond.items() if v is False], "unchecked": [k for k, v in cond.items() if v is None],
            "values": {"rho_zero": n.get("rho_zero"), "rho_zero_row": n.get("rho_zero_row"), "rho_last": n.get("rho_last"),
                       "drop_from_zero": dz, "drop_from_zero_plateau": dzp,
                       **{k: n.get(k) for k in PLATEAU_RHO_KEYS}, "slope_per_100_iter_plateau": sl, **rng, "base_iters": bi,
                       "field_bad_frac": bad, "plateau_window_iter": n.get("plateau_window_iter"),
                       "plateau_window_rows": n.get("plateau_window_rows")},
            "thresholds": {k: c[k] for k in PLATEAU_KEYS}}


def v33_from_numbers(n: dict, crit: dict | None = None) -> dict:
    """Вердикт v3.3 по числам расчёта: v32_from_numbers плюс ветвь полки (plateau_check) в residual_converged;
    residual_branch — по какой ветви засчитана невязка (drop | floor | plateau | none); plateau — условия, числа,
    пороги ветви."""
    c = dict(CRIT_V33, **(crit or {}))
    pl = plateau_check(n, c)
    out = _numbers_verdict(n, c, "imbalance_le_tol", V33_NOTE, plateau=pl["ok"])
    out.update(version="v3.3", imb_tol=c["imb_tol"], plateau=pl)
    return out


FROM_NUMBERS = {"v3.2": v32_from_numbers, "v3.3": v33_from_numbers}


def verdict_from_numbers(n: dict, version: str = CRITERIA_DEFAULT, crit: dict | None = None) -> dict:
    """Вердикт по числам расчёта выбранной версией критериев (v3.2 — для перевердикта, v3.3 — по умолчанию)."""
    if version not in FROM_NUMBERS:
        raise ValueError(f"версия критериев {version!r}: есть {', '.join(FROM_NUMBERS)}")
    return FROM_NUMBERS[version](n, crit)


def evaluate_run_v33(out_dir: str, pr_1d: float | None, field: dict | None = None, summ: dict | None = None,
                     strat: dict | None = None, crit: dict | None = None) -> dict:
    """Вердикт v3.3 расчёта колеса по папке выхода: те же числа, что у evaluate_run_v32, плюс числа полки за окно
    CRIT_V33['plateau_window'] и падение от холодного старта; критерии v33_from_numbers."""
    c = dict(CRIT_V33, **(crit or {}))
    n, v3, s = run_numbers(out_dir, pr_1d, field, summ, strat, c)
    return _run_record(v33_from_numbers(n, c), n, v3, s)


def run_inputs(out_dir: str, pr_1d: float | None = None, field_bad_frac: float | None = None) -> tuple:
    """π одномерной модели и поле расчёта для перевердикта по папке: заданные явно — как есть; иначе π — d1.PR из
    l3_point.json (точка L3: как l3_line.py point), поле — field из fact_record.json (factorial_su2.cmd_one); нет —
    None (физичность π — только > 1, поле не проверено: ветвь полки закрыта)."""
    def _load(name):
        p = os.path.join(out_dir, name)
        try:
            return json.load(open(p, encoding="utf-8")) if os.path.isfile(p) else {}
        except (OSError, ValueError):
            return {}
    if pr_1d is None:
        pr = ((_load("l3_point.json").get("d1") or {}).get("PR"))
        pr_1d = float(pr) if _fin(pr) else None
    if field_bad_frac is not None:
        field = {"ok": bool(_fin(field_bad_frac) and field_bad_frac <= CRIT["field_bad_max"]),
                 "bad_frac": field_bad_frac, "source": "--field-bad-frac"}
    else:
        field = _load("fact_record.json").get("field") or None
    return pr_1d, field


def evaluate_run_versions(out_dir: str, pr_1d: float | None, field: dict | None = None, summ: dict | None = None,
                          strat: dict | None = None, versions=CRITERIA_VERSIONS) -> dict:
    """Вердикты расчёта колеса по папке выхода сразу в нескольких версиях критериев (по умолчанию v3.2 и v3.3 — рядом)
    по одним и тем же числам: {версия: запись как у evaluate_run_v32}."""
    bad = [v for v in versions if v not in FROM_NUMBERS]
    if bad:
        raise ValueError(f"версии критериев {bad}: есть {', '.join(FROM_NUMBERS)}")
    n, v3, s = run_numbers(out_dir, pr_1d, field, summ, strat, CRIT_V33)
    return {v: _run_record(FROM_NUMBERS[v](n), n, v3, s) for v in versions}


# ----------------------------------------------------------------------------------------------- v2 пометкой
def revise_v2_row(row: dict) -> dict:
    """Пометка строки сводки v2 (aws/su2_factorial_v2_*.json) по правилам v3 — что можно решить по сводке без
    историй: v2 считала падение от нулевой строки (нужна история для падения от начала base), дисбаланс за 50 строк
    (нужно 500), стабильность расхода за 200 (нужно 1000), η и π за 1000 — не считались. Это оценка, а не граница:
    дисбаланс за 50 строк сравнивается с порогом 0,5 % за 500 итераций — при колебаниях среднее за 500 может быть
    ниже (v3_estimate; граница — только по историям с S3)."""
    v = row.get("values") or {}
    imb = v.get("imbalance_mean")
    bad = v.get("field_bad_frac")
    known = {"no_nan": row.get("verdict") not in ("diverged", "error"),
             "field_physical": None if bad is None else bool(bad <= CRIT["field_bad_max"]),
             "imbalance_le_0p5pct_on_50rows": None if imb is None else bool(imb <= CRIT["imb_tol"]),
             "drop_from_zero_ge_3": bool(_fin(v.get("rho_drop_orders")) and v["rho_drop_orders"] >= 3.0)}
    if not known["no_nan"]:
        upper = "diverged"
    elif row.get("verdict") in ("stuck", "timeout"):
        upper = "not_base"
    elif known["field_physical"] is False or known["imbalance_le_0p5pct_on_50rows"] is False:
        upper = "reached_base"
    else:
        upper = "established_or_lower"
    return {"label": row.get("label"), "v2_verdict": row.get("verdict"), "v3_known": known, "v3_estimate": upper,
            "estimate_kind": "оценка по сводке v2 (дисбаланс — окно 50 строк вместо 500 итераций), не граница",
            "needs_from_s3": [] if upper in ("diverged", "not_base") else
            ["history_*.csv всех шагов: падение от первой строки base, наклон за 1000, η/π/расход за 1000, дисбаланс за 500"]}


# ----------------------------------------------------------------------------------------------- команды
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("dir")
    r.add_argument("--pr-1d", type=float, default=None)
    r.add_argument("--out", default=None)
    e = sub.add_parser("etalon")
    e.add_argument("--log", required=True)
    e.add_argument("--hist", required=True)
    e.add_argument("--case", default="jones", choices=sorted(ETALON_COLS))
    e.add_argument("--base-iter", type=int, default=500)
    e.add_argument("--out", default=None)
    v = sub.add_parser("revise-v2")
    v.add_argument("summary")
    v.add_argument("--out", required=True)
    x = sub.add_parser("verdict", help="вердикт v3.x по папке расчёта (по умолчанию v3.3; v3.2 — для перевердикта)")
    x.add_argument("dir")
    x.add_argument("--criteria", default=CRITERIA_DEFAULT, choices=list(CRITERIA_VERSIONS) + ["both"])
    x.add_argument("--pr-1d", type=float, default=None, help="π одномерной модели (по умолчанию — l3_point.json d1.PR)")
    x.add_argument("--field-bad-frac", type=float, default=None,
                   help="доля нефизичных узлов (по умолчанию — field из fact_record.json; нет — поле не проверено)")
    x.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    if a.cmd == "run":
        res = evaluate_run(a.dir, a.pr_1d)
    elif a.cmd == "verdict":
        pr_1d, field = run_inputs(a.dir, a.pr_1d, a.field_bad_frac)
        vers = CRITERIA_VERSIONS if a.criteria == "both" else (a.criteria,)
        recs = evaluate_run_versions(a.dir, pr_1d, field, versions=vers)
        res = recs if a.criteria == "both" else recs[a.criteria]
    elif a.cmd == "etalon":
        res = evaluate_etalon(_open_text(a.log), _open_text(a.hist), a.case, a.base_iter)
    else:
        d = json.load(open(a.summary, encoding="utf-8"))
        rows = [revise_v2_row(x) for x in d.get("rows", [])]
        res = {"about": ("Пометка сводки v2 по критериям v3 (criteria_v3.py revise-v2): вердикты v2 не "
                         "переписываются; v3_estimate — оценка по сводке, а не граница (дисбаланс за 50 строк вместо "
                         "500 итераций, падение — от нулевой строки); что не решается по сводке — needs_from_s3"),
               "source": os.path.basename(a.summary), "run_id": d.get("run_id"), "thresholds": CRIT,
               "estimates": {k: sum(1 for x in rows if x["v3_estimate"] == k)
                             for k in sorted({x["v3_estimate"] for x in rows})},
               "rows": rows}
    text = json.dumps(res, ensure_ascii=False, indent=1)
    if getattr(a, "out", None):
        with open(a.out, "w", encoding="utf-8") as f:
            f.write(text + "\n")
    else:
        print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
