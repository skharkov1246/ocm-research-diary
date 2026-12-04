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

  python criteria_v3.py run DIR [--pr-1d 4.49]              # папка расчёта factorial_su2.py one (sweep_summary.json)
  python criteria_v3.py etalon --log su2.log.gz --hist history.csv.gz --case jones --base-iter 500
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
    out.update(rho_zero=fin[0][1], rho_max=v_max, row_of_max=i_max, rho_last=last)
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
        sl = sl / rows_per_iter        # на 100 итераций, а не строк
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
    sl200 = {j: (slope_per_100(v[-max(int(200 / step), 10):]) or 0.0) / (1.0 / step) for j, v in rho_last.items()}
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
    return out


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
    a = ap.parse_args(argv)
    if a.cmd == "run":
        res = evaluate_run(a.dir, a.pr_1d)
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
