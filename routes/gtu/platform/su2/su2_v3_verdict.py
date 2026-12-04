"""Вердикт SU2 v3 по прогону 20261204T031346Z-7edd: какая постановка годна для уровня 3 воронки, какие расчёты не
сошлись и почему. Двумя способами:

  A — по флагам сводки (verdict_v3, criteria_v3 строк aws/su2_factorial_v3_*-7edd.json, критерии criteria_v3.py v3);
  B — по сырым числам тех же строк (drops, values_v3: последняя строка rms[Rho], падение от опорной строки базы,
      наклон, размахи η, π и расхода за 1000 итераций, дисбаланс за 500): пересчёт v3 из чисел со сверкой с флагами
      и критерии v3.1 (criteria_v3.v31_from_numbers); эталон шага 0 — по числам aws/su2_etalon0_*-7edd_r*.txt против
      регрессии TestCases (etalon_step0.SCRATCH["jones"]["target"]).

  python3 su2_v3_verdict.py            # пишет su2_v3_verdict.json
  python3 su2_v3_verdict.py --check    # сверяет файл с пересборкой (код 1 — расходится)

Итог — su2_v3_verdict.json: эталон, оба способа и их расхождения, v3.1 по строкам и сочетаниям, первый и второй
порядок, смещение η первого порядка, правило выбора победителя, постановка уровня 3 (сетка, модель, разгон,
итерации, критерий), модель времени, годность для полного L3 и для пробы, что исправить. Истории с S3 здесь не
читаются: выводы — по сводке прогона (оценка; что требует историй — в fixes и limitations).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import statistics
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

import criteria_v3 as C3  # noqa: E402

RUN_ID = "20261204T031346Z-7edd"
REL = "routes/gtu/platform/su2"
SRC = os.path.join(HERE, "aws", f"su2_factorial_v3_{RUN_ID}.json")
ETALONS = [os.path.join(HERE, "aws", f"su2_etalon0_{RUN_ID}_r{k}.txt") for k in (1, 2)]
OUT = os.path.join(HERE, "su2_v3_verdict.json")
DATE = "2026-12-04"
ITER_CAP = 15000
NP_L3 = 7                  # 8 точек на машину x 7 процессов = 56 <= 61 (make_jobs_su2_v3.MAX_PROCS)
POINTS_PER_MACHINE = 8
FIRST, SECOND = "first", "second"
# Шаг венцов эталона Jones: SU2 v8.6.0 TestCases/turbomachinery/APU_turbocharger/Jones_restart.cfg, строка
# «MARKER_PERIODIC= (PER1, PER2, …, 18.947368421, …, PER3, PER4, …, 22.5.0, …)»; PER1/PER2 — зона 1 (статор), PER3/PER4 —
# зона 2 (колесо) по mesh_jones_turbine.su2 (IZONE= 1 / IZONE= 2). Угол канала 360/19 и 360/16.
JONES_PITCH_DEG = {"1": 18.947368421, "2": 22.5}


def sha256(path: str) -> str:
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def load(path: str = SRC) -> dict:
    return json.load(open(path, encoding="utf-8"))


def _r(x, n=6):
    return None if x is None else round(float(x), n)


def _ru(x, n=2) -> str:
    """Число для текста по-русски: запятая, минус — длинный."""
    return f"{x:.{n}f}".replace(".", ",").replace("-", "−")


def _ru_span(sp, scale=1.0, n=2, absolute=False) -> str:
    """Диапазон [a, b] для текста: «a–b» (absolute — по модулю, по возрастанию)."""
    v = sorted(abs(x * scale) if absolute else x * scale for x in sp)
    a, b = _ru(v[0], n), _ru(v[-1], n)
    return a if a == b else f"{a}–{b}"


# ----------------------------------------------------------------------------------------------- порядок схемы
def order_of(r: dict) -> str | None:
    """Порядок схемы на базе: v3 — по ограничителю (nomuscl — первый, venkat/wang — второй), шаг 1 (Jones) — rmuscl
    второй (RAMP_MUSCL), прочие варианты — первый (MUSCL_FLOW= NO, JONES_SET); контроль v2 — вне групп (None)."""
    if r.get("builder") == "v3":
        return FIRST if (r.get("levels") or {}).get("limiter") == "nomuscl" else SECOND
    if r.get("builder") == "jones":
        return SECOND if r.get("variant") == "rmuscl" else FIRST
    return None


# ----------------------------------------------------------------------------------------------- способ B: v3 из чисел
def v3_from_numbers(n: dict) -> dict:
    """Строгий v3 по числам строки: те же окна и пороги CRIT (дисбаланс 0,5 %), без останова SU2 как признака
    сходимости невязки (порог останова ниже любого значения) — для сверки с флагами сводки (способ A)."""
    v = C3.v31_from_numbers(n, {"imb_tol": C3.CRIT["imb_tol"], "su2_floor_log10": -1e9})
    c = dict(v["criteria"])
    out = {"no_nan": c["no_nan"], "base_reached": c["base_reached"], "field_physical": c["field_physical"],
           "pr_eta_physical": c["pr_eta_physical"], "residual_drop_ge_3": c["residual_converged"],
           "residual_not_growing": c["residual_not_growing"], "imbalance_le_0p5pct": c["imbalance_le_1p5pct"],
           "eta_stable": c["eta_stable"], "pr_stable": c["pr_stable"], "inflow_stable": c["inflow_stable"]}
    return {"verdict": v["verdict"], "criteria": out}


def row_numbers(r: dict) -> dict:
    """Сырые числа строки, на которых стоят оба способа (в запись по каждой строке)."""
    v, d = r.get("values_v3") or {}, r.get("drops") or {}
    return {"rho_last": _r(d.get("rho_last")), "drop_from_base_ref": _r(d.get("drop_from_base_ref"), 4),
            "slope_per_100_iter": _r(v.get("rms_rho_slope_per_100_iter"), 5),
            "imbalance_mean": _r(v.get("imbalance_mean")), "sign_ok": v.get("sign_ok_window"),
            "eta_range": _r(v.get("eta_range"), 7), "pr_range_rel": _r(v.get("pr_range_rel"), 7),
            "m_in_range_rel": None if v.get("m_in_range_rel") is None else float(f"{v['m_in_range_rel']:.3g}"),
            "eta_last": _r(v.get("eta_last"), 5), "pr_last": _r(v.get("pr_last"), 4),
            "base_iters": v.get("base_iters"), "iters_total": r.get("iters_total"),
            "seconds_total": r.get("seconds_total"), "iter_cap_hit": r.get("iter_cap_hit"),
            "field_bad_frac": (r.get("values") or {}).get("field_bad_frac")}


def method_b(rows: list) -> dict:
    """Пересчёт v3 из чисел против флагов сводки: расхождения вердикта и каждого критерия; согласованность останова
    SU2 (последняя строка rms[Rho] у порога −10) с числом итераций ниже потолка."""
    vm, cm, cmp_n = [], Counter(), Counter()
    floor_rows, floor_below_cap, floor_at_cap = 0, 0, 0
    for r in rows:
        n = C3.numbers_from_merged_row(r)
        b = v3_from_numbers(n)
        if b["verdict"] != r.get("verdict_v3"):
            vm.append({"label": r["label"], "flags": r.get("verdict_v3"), "numbers": b["verdict"]})
        fl = r.get("criteria_v3") or {}
        for k, x in b["criteria"].items():
            if fl.get(k) is None or x is None:
                continue
            cmp_n[k] += 1
            if bool(fl[k]) != bool(x):
                cm[k] += 1
        if C3.su2_floor(n.get("rho_last")):
            floor_rows += 1
            if (r.get("iters_total") or 0) < ITER_CAP:
                floor_below_cap += 1
            else:
                floor_at_cap += 1
    return {"rows": len(rows), "verdict_mismatch": len(vm), "verdict_mismatch_rows": vm,
            "criterion_compared": dict(sorted(cmp_n.items())), "criterion_mismatch": dict(sorted(cm.items())),
            "note": ("pr_eta_physical из чисел — без предела 1,3 x π одномерной модели (π 1D в сводке нет): "
                     "расхождение по нему было бы видно здесь"),
            "su2_floor": {"rows_at_floor": floor_rows, "below_iter_cap": floor_below_cap, "at_iter_cap": floor_at_cap,
                          "rule": (f"последняя строка rms[Rho] <= {C3.CRIT_V31['su2_floor_log10']:g} + "
                                   f"{C3.CRIT_V31['su2_floor_tol']:g} (CONV_RESIDUAL_MINVAL шаблона) — SU2 остановился "
                                   "сам; у всех таких строк итераций меньше потолка 15 000")}}


# ----------------------------------------------------------------------------------------------- эталон шага 0
def etalon_block(paths: list = ETALONS) -> dict:
    """Шаг 0 (Jones с нуля): оба повтора, числа сходимости, сверка η_ts и расхода выхода с регрессией TestCases,
    причина дисбаланса и вердикт v3.1 без истории венцов (дисбаланс по венцам — нужна история с S3)."""
    import etalon_step0 as E0
    docs = [json.load(open(p, encoding="utf-8")) for p in paths]
    same = all(json.dumps(d, sort_keys=True) == json.dumps(docs[0], sort_keys=True) for d in docs)
    d = docs[0]
    v3 = d["v3"]
    vals = v3["values"]
    tgt = {name: val for name, val in E0.SCRATCH["jones"]["target"].values()}
    m_in, imb = vals["m_in_last"], vals["imbalance_mean"]
    cand = {"m_in_x_(1+imb)": m_in * (1 + imb), "m_in_x_(1-imb)": m_in * (1 - imb)}
    best = min(cand, key=lambda k: abs(cand[k] - tgt["m_out_kg_s"]))
    eta_pct = vals["eta_last"] * 100.0
    zones = {z: {"rho_last": x["drops"]["rho_last"], "rho_base_ref": x["drops"]["rho_base_ref"],
                 "drop_from_base_ref": x["drops"]["drop_from_base_ref"], "slope_per_100_iter": _r(x["slope_per_100_iter"])}
             for z, x in v3["per_zone_residual"].items()}
    cr = dict(v3["criteria"])
    cr.pop("imbalance_le_0p5pct", None)
    must = [k for k, x in cr.items() if x is not None]
    v31_wo = "success" if all(cr[k] for k in must) else "not_success"
    pitch_ratio = JONES_PITCH_DEG["2"] / JONES_PITCH_DEG["1"]
    ratio = cand[best] / m_in
    return {
        "files": [os.path.relpath(p, HERE) for p in paths], "repeats_identical": same,
        "case": d["case"], "base_iter": d["base_iter"], "history_rows": d["history_rows"],
        "screen_rows": d["screen_rows"], "zones": zones,
        "values": {"eta_ts_last": vals["eta_last"], "prts_last": vals["pr_last"], "m_in_last_kg_s": m_in,
                   "imbalance_mean": imb, "eta_range_last1000": vals["eta_range"],
                   "pr_range_rel_last1000": vals["pr_range_rel"], "m_in_range_rel_last1000": vals["m_in_range_rel"],
                   "base_iters": vals["base_iters"]},
        "v3_flags": {"verdict": v3["verdict"], "failed": [k for k, x in v3["criteria"].items() if x is False]},
        "v2_flags": {"verdict": d["v2"]["verdict"],
                     "failed": [k for k, x in d["v2"]["criteria"].items() if x is False]},
        "testcases": {
            "source": ("etalon_step0.SCRATCH['jones']['target'] — регрессия TestCases v8.6.0 (Jones_restart.cfg, "
                       "сошедшийся рестарт)"),
            "eta_ts_pct": {"etalon": round(eta_pct, 5), "testcases": tgt["eta_ts_pct"],
                           "diff_pp": round(eta_pct - tgt["eta_ts_pct"], 5)},
            "m_out_kg_s": {"candidates": {k: round(x, 8) for k, x in cand.items()}, "closest": best,
                           "testcases": tgt["m_out_kg_s"],
                           "rel_diff": float(f"{(cand[best] - tgt['m_out_kg_s']) / tgt['m_out_kg_s']:.3g}"),
                           "ratio_out_in": round(cand[best] / m_in, 5)},
            "p0_out_Pa": {"testcases": tgt["p0_out_Pa"], "etalon": None,
                          "note": "давления выхода в выгрузке шага 0 нет (txt — итог criteria_v3 etalon)"}},
        "pitch": {"source": ("SU2 v8.6.0 TestCases/turbomachinery/APU_turbocharger/Jones_restart.cfg, MARKER_PERIODIC: "
                             "PER1/PER2 (зона 1, статор) 18.947368421°, PER3/PER4 (зона 2, колесо) 22.5°"),
                  "deg": JONES_PITCH_DEG, "passages": {k: round(360.0 / v) for k, v in JONES_PITCH_DEG.items()},
                  "ratio_2_over_1": round(pitch_ratio, 5), "observed_out2_over_in1": round(ratio, 5),
                  "unexplained_rel": round(ratio / pitch_ratio - 1, 4),
                  "note": ("при сохранении расхода по окружности расход канала колеса / канала статора = отношение "
                           "шагов; наблюдённое отношение ниже на остаток unexplained_rel — где он (внутри венца или на "
                           "смешивающей плоскости), по сводке не решается: покажут пары венцов по истории с S3")},
        "diagnosis": (
            f"эталон сошёлся: rms[Rho] зон {', '.join(_ru(z['rho_last'], 1) for z in zones.values())} (падение от "
            f"опорной строки базы {', '.join(_ru(z['drop_from_base_ref'], 1) for z in zones.values())} порядка), "
            "η, π и расход на входе за последние 1000 итераций не менялись (наибольший размах "
            f"{max(vals['eta_range'], vals['pr_range_rel'], vals['m_in_range_rel']):g}), η_ts совпал с TestCases "
            f"до {abs(eta_pct - tgt['eta_ts_pct']):.0e} п. п.; расход выхода, восстановленный из дисбаланса "
            f"(m_вх x (1 + дисбаланс)), совпал с расходом TestCases до {abs(cand[best] / tgt['m_out_kg_s'] - 1):.0e} "
            f"отн. Значит, дисбаланс {_ru(imb * 100, 1)} % — не невязка: criteria_v3 сравнивает MassFlowIn_1[1] "
            "(вход венца статора) и MassFlowOut_2[1] (выход венца колеса) — расходы одного канала двух разных венцов. "
            f"Шаг у венцов разный (19 и 16 каналов, отношение {_ru(pitch_ratio, 4)}): он объясняет основную часть "
            f"отношения {_ru(ratio, 4)}; остаток {_ru((ratio / pitch_ratio - 1) * 100, 1)} % по сводке не объяснён — это "
            "гипотеза, а не доказанная причина: внутри ли венцов он, проверяют ворота шага 0.5 по истории. Шаг 0.5 v3 не "
            "пройден из-за критерия (так и предусмотрено стратегией: сошедшийся эталон без success — ошибка в "
            "критериях)."),
        "v31": {"verdict_without_row_imbalance": v31_wo, "row_imbalance": "не проверен",
                "gate": ("ворота шага 0.5 пройдены только при criteria_v3.etalon_v31 gate.ok: вердикт success, "
                         "imbalance_rows_le_1p5pct is True, венцов с парой MassFlowIn_k[1]/MassFlowOut_k[1] >= "
                         f"{C3.ETALON_MIN_ROWS}; нет пар — not_checked, ворота закрыты"),
                "needs_from_s3": ("history_*.csv шага 0 (оба повтора): пары столбцов MassFlowIn_k[1] и MassFlowOut_k[1] "
                                  "каждого венца k — criteria_v3.etalon_row_imbalance; команда: python3 "
                                  f"{REL}/criteria_v3.py etalon --log <su2.log> --hist <history.csv> (блок v31)"),
                "rule": C3.V31_NOTE}}


# ----------------------------------------------------------------------------------------------- v3.1 по строкам
def v31_rows(rows: list) -> list:
    out = []
    for r in rows:
        v = C3.v31_from_numbers(C3.numbers_from_merged_row(r))
        out.append({"label": r["label"], "combo": r["combo"], "wheel": r["wheel"], "rep": r["rep"],
                    "builder": r.get("builder"), "order": order_of(r), "np": r.get("np"),
                    "v3": r.get("verdict_v3"), "v31": v["verdict"], "v31_failed": v["failed"],
                    "su2_floor": v["su2_floor"], "numbers": row_numbers(r)})
    return out


def by_combo(vr: list, rows: list) -> dict:
    lev = {r["combo"]: (r.get("levels") or {"variant": r.get("variant")}) for r in rows}
    g = defaultdict(list)
    for x in vr:
        g[x["combo"]].append(x)
    out = {}
    for c, xs in sorted(g.items()):
        fails = Counter(k for x in xs for k in x["v31_failed"])
        out[c] = {"levels": lev[c], "builder": xs[0]["builder"], "order": xs[0]["order"],
                  "v3": dict(Counter(x["v3"] for x in xs)), "v31": dict(Counter(x["v31"] for x in xs)),
                  "v31_success_all": all(x["v31"] == "success" for x in xs), "runs": len(xs),
                  "failed_criteria": dict(fails),
                  "imbalance_by_wheel": {w: [x["numbers"]["imbalance_mean"] for x in xs if x["wheel"] == w]
                                         for w in sorted({x["wheel"] for x in xs})},
                  "iters_by_wheel": {w: [x["numbers"]["iters_total"] for x in xs if x["wheel"] == w]
                                     for w in sorted({x["wheel"] for x in xs})}}
    return out


REASONS = {
    "no_nan": "NaN (расчёт разошёлся)",
    "base_reached": "до базы не дошёл",
    "field_physical": "нефизичные узлы в поле > 0,1 %",
    "pr_eta_physical": "π или η вне физичных пределов",
    "residual_converged": "невязка не упала на 3 порядка от опорной строки и SU2 сам не остановился (−10)",
    "residual_not_growing": "невязка растёт за 1000 итераций",
    "imbalance_le_1p5pct": "дисбаланс расхода > 1,5 % или обратный ток на выходе",
    "eta_stable": "η не установился за 1000 итераций (размах > 0,1 п. п.)",
    "pr_stable": "π не установился за 1000 итераций (размах > 0,1 %)",
    "inflow_stable": "расход на входе не установился (размах > 0,1 %)",
}


def not_converged(vr: list) -> list:
    """Строки без success v3.1 — по сочетанию и колесу: вердикт, не выполненные критерии и числа."""
    g = defaultdict(list)
    for x in vr:
        if x["v31"] != "success":
            g[(x["combo"], x["wheel"])].append(x)
    out = []
    for (c, w), xs in sorted(g.items()):
        fails = sorted({k for x in xs for k in x["v31_failed"]})
        n = xs[0]["numbers"]
        out.append({"combo": c, "wheel": w, "order": xs[0]["order"], "runs": len(xs),
                    "v31": sorted({x["v31"] for x in xs}), "failed": fails,
                    "why": [REASONS.get(k, k) for k in fails],
                    "numbers_r1": {k: n[k] for k in ("rho_last", "drop_from_base_ref", "imbalance_mean", "eta_range",
                                                    "pr_range_rel", "base_iters", "iters_total", "iter_cap_hit")}})
    return out


# ----------------------------------------------------------------------------------------------- порядок схемы и η
def _span(xs):
    xs = [x for x in xs if x is not None]
    return [round(min(xs), 5), round(max(xs), 5)] if xs else None


def order_groups(vr: list) -> dict:
    """Первый и второй порядок по колесу: сколько дошло до success / плато v3.1, дисбаланс, η и π (у сошедшихся и
    установившихся; у разошедшихся — значения на останове, отдельно)."""
    out = {}
    for w in sorted({x["wheel"] for x in vr}):
        for o in (FIRST, SECOND):
            xs = [x for x in vr if x["wheel"] == w and x["order"] == o and x["builder"] == "v3"]
            ok = [x for x in xs if x["v31"] in ("success", "established")]
            dv = [x for x in xs if x["v31"] == "diverged"]
            out[f"{w}/{o}"] = {
                "runs": len(xs), "v31": dict(Counter(x["v31"] for x in xs)),
                "converged_or_plateau": {"runs": len(ok), "combos": sorted({x["combo"] for x in ok}),
                                         "imbalance": _span([x["numbers"]["imbalance_mean"] for x in ok]),
                                         "eta": _span([x["numbers"]["eta_last"] for x in ok]),
                                         "pr": _span([x["numbers"]["pr_last"] for x in ok]),
                                         "rho_last": _span([x["numbers"]["rho_last"] for x in ok])},
                "diverged_at_stop": {"runs": len(dv), "eta": _span([x["numbers"]["eta_last"] for x in dv]),
                                     "pr": _span([x["numbers"]["pr_last"] for x in dv])}}
    return out


def imbalance_vs_base(vr: list) -> dict:
    """Дисбаланс первого порядка против длины базы (по колесу, первый повтор): если это невязка, он падал бы с
    итерациями базы; корреляция Пирсона и пары (сочетание, итераций базы, дисбаланс)."""
    out = {}
    for w in sorted({x["wheel"] for x in vr}):
        xs = [x for x in vr if x["wheel"] == w and x["builder"] == "v3" and x["order"] == FIRST and x["rep"] == 1
              and x["v31"] != "diverged"]
        pairs = [(x["combo"], x["numbers"]["base_iters"], x["numbers"]["imbalance_mean"]) for x in xs]
        r = None
        if len(pairs) >= 3:
            try:
                r = round(statistics.correlation([p[1] for p in pairs], [p[2] for p in pairs]), 3)
            except statistics.StatisticsError:
                r = None
        out[w] = {"pairs": [{"combo": c, "base_iters": b, "imbalance": i} for c, b, i in pairs],
                  "imbalance_span": _span([p[2] for p in pairs]), "base_iters_span": _span([p[1] for p in pairs]),
                  "pearson_r": r}
    out["note"] = ("при 2 200–12 500 итерациях базы дисбаланс первого порядка стоит в узкой полосе колеса и с длиной "
                   "базы не убывает. Довод слабый: корреляция — между разными сочетаниями (по одному расчёту на "
                   "сочетание), а не по ходу одного расчёта; ход дисбаланса по итерациям — по историям с S3. Сильный "
                   "довод — imbalance_evidence: решение остановилось (SU2 сам по −10) и не меняется, а дисбаланс стоит")
    return out


def imbalance_evidence(vr: list) -> dict:
    """Сильный довод «дисбаланс первого порядка — не итерационная невязка» по строкам первого порядка (builder v3) с
    success v3.1 у останова SU2 (−10): решение за последние 1000 итераций не меняется — размахи расхода на входе, η и
    π, — а дисбаланс за 500 итераций стоит на 0,5–1,1 %. Что это именно погрешность сетки, а не, например, отбора
    расхода по узлам маркера, проверяет только сгущение (mesh_medium)."""
    xs = [x for x in vr if x["builder"] == "v3" and x["order"] == FIRST and x["v31"] == "success" and x["su2_floor"]]
    n = [x["numbers"] for x in xs]
    return {"rows": len(xs), "combos": sorted({x["combo"] for x in xs}),
            "m_in_range_rel_1000": [min(v["m_in_range_rel"] for v in n), max(v["m_in_range_rel"] for v in n)] if n else None,
            "eta_range_1000": [min(v["eta_range"] for v in n), max(v["eta_range"] for v in n)] if n else None,
            "pr_range_rel_1000": [min(v["pr_range_rel"] for v in n), max(v["pr_range_rel"] for v in n)] if n else None,
            "imbalance_500": _span([v["imbalance_mean"] for v in n]),
            "not_proven": "что дисбаланс — погрешность сетки (падает со сгущением), не проверено: fixes.mesh_medium"}


def eta_bias(vr: list) -> dict:
    """Смещение η и π первого порядка против плато второго порядка того же колеса (v3: KV-3 — c11, c12 established;
    шаг 1 на 50 % частоты: варианты Jones против rmuscl). Разница одной и той же сетки и граничных условий; второй
    порядок — плато невязки (−4,8), не сходимость: оценка смещения, а не поправка."""
    out = {}
    for w in sorted({x["wheel"] for x in vr}):
        f = [x for x in vr if x["wheel"] == w and x["builder"] == "v3" and x["order"] == FIRST and x["v31"] == "success"]
        s = [x for x in vr if x["wheel"] == w and x["builder"] == "v3" and x["order"] == SECOND
             and x["v31"] == "established"]
        if not f or not s:
            out[w] = {"first_success": len(f), "second_established": len(s),
                      "note": "нет пары: второй порядок на этом колесе не дошёл до плато (разошёлся)"}
            continue
        es = statistics.mean(x["numbers"]["eta_last"] for x in s)
        ps = statistics.mean(x["numbers"]["pr_last"] for x in s)
        per = {}
        for c in sorted({x["combo"] for x in f}):
            e = statistics.mean(x["numbers"]["eta_last"] for x in f if x["combo"] == c)
            p = statistics.mean(x["numbers"]["pr_last"] for x in f if x["combo"] == c)
            per[c] = {"eta": round(e, 5), "d_eta_pp": round((e - es) * 100, 2), "pr": round(p, 4),
                      "d_pr_rel_pct": round((p / ps - 1) * 100, 2)}
        d = [v["d_eta_pp"] for v in per.values()]
        out[w] = {"second_order_combos": sorted({x["combo"] for x in s}), "second_eta_mean": round(es, 5),
                  "second_pr_mean": round(ps, 4), "first_order": per, "d_eta_pp_range": [min(d), max(d)]}
    s1 = {}
    for w in sorted({x["wheel"] for x in vr}):
        f = [x for x in vr if x["wheel"] == w and x["builder"] == "jones" and x["order"] == FIRST
             and x["v31"] == "success"]
        s = [x for x in vr if x["wheel"] == w and x["builder"] == "jones" and x["order"] == SECOND]
        if f and s:
            es = statistics.mean(x["numbers"]["eta_last"] for x in s)
            ef = statistics.mean(x["numbers"]["eta_last"] for x in f)
            s1[w] = {"first_eta_mean": round(ef, 5), "rmuscl_eta_mean": round(es, 5),
                     "d_eta_pp": round((ef - es) * 100, 2), "rmuscl_v31": sorted({x["v31"] for x in s}),
                     "rmuscl_failed": sorted({k for x in s for k in x["v31_failed"]})}
    out["step1_50pct"] = s1
    out["note"] = ("первый порядок занижает η_tt против второго на плато: оценка по одному колесу (KV-3) на полной "
                   "частоте и по шагу 1 на 50 %; у core130 второй порядок разошёлся — смещения на нём нет. В L3 η "
                   "первого порядка — с этой оговоркой; поправку не вводим (второй порядок не сошёлся до 3 порядков)")
    return out


# ----------------------------------------------------------------------------------------------- победитель
def winner(vr: list, rows: list) -> dict:
    """Правило: среди сочетаний builder v3 (полная частота) с success v3.1 у обоих колёс и обоих повторов —
    наименьший худший по колёсам дисбаланс (погрешность расхода точки); при равенстве до 1e-4 — меньше итераций на
    худшем колесе. Шаг 1 (50 % частоты, Jones) — вне выбора: другая частота."""
    combos = by_combo(vr, rows)
    cand = []
    for c, x in combos.items():
        if x["builder"] != "v3" or not x["v31_success_all"]:
            continue
        wheels = x["imbalance_by_wheel"]
        if len(wheels) < 2 or any(len(v) < 2 for v in wheels.values()):
            continue
        worst = max(max(v) for v in wheels.values())
        iters = max(max(v) for v in x["iters_by_wheel"].values())
        secs = {w: max(y["numbers"]["seconds_total"] for y in vr if y["combo"] == c and y["wheel"] == w)
                for w in wheels}
        v3f = sorted({k for r in rows if r["combo"] == c for k, f in (r.get("criteria_v3") or {}).items()
                      if f is False})
        cand.append({"combo": c, "levels": x["levels"], "worst_imbalance": round(worst, 6), "worst_iters": iters,
                     "v3_failed_flags": v3f,
                     "imbalance_by_wheel": wheels, "iters_by_wheel": x["iters_by_wheel"],
                     "seconds_max_by_wheel": secs})
    cand.sort(key=lambda z: (round(z["worst_imbalance"], 4), z["worst_iters"]))
    w = cand[0] if cand else None
    cheap = min(cand, key=lambda z: z["worst_iters"]) if cand else None
    return {"rule": ("success v3.1 у обоих колёс (core130, KV-3) и обоих повторов, builder v3; наименьший худший "
                     "дисбаланс (до 1e-4), затем меньше итераций на худшем колесе"),
            "candidates": cand, "combo": w["combo"] if w else None, "levels": w["levels"] if w else None,
            "cheapest": ({"combo": cheap["combo"], "worst_iters": cheap["worst_iters"],
                          "seconds_max_by_wheel": cheap["seconds_max_by_wheel"],
                          "note": ("дешевле по итерациям, дисбаланс хуже; правило ставит точность расхода выше цены — "
                                   "замена — только если проба покажет, что победитель не укладывается в срок")}
                         if cheap and w and cheap["combo"] != w["combo"] else None)}


# ----------------------------------------------------------------------------------------------- время и постановка
def time_model(rows: list, combo: str | None) -> dict:
    """C = секунды x np / (узлы x итерации) — мкс на узел и итерацию на процесс (8 расчётов на машине параллельно,
    c7a.16xlarge), по строкам первого порядка с success v3.1 и отдельно по победителю."""
    def cs(xs):
        v = [r["seconds_total"] * r["np"] / (r["mesh_nodes"] * r["iters_total"]) * 1e6 for r in xs
             if r.get("seconds_total") and r.get("mesh_nodes") and r.get("iters_total")]
        return _span(v)
    ok = [r for r in rows if order_of(r) == FIRST and r.get("builder") == "v3"
          and C3.v31_from_numbers(C3.numbers_from_merged_row(r))["verdict"] == "success"]
    win = [r for r in rows if r["combo"] == combo]
    nodes = {r["wheel"]: r["mesh_nodes"] for r in rows if r.get("mesh_nodes")}
    return {"C_us_first_order_success": cs(ok), "C_us_winner": cs(win),
            "winner_runs": [{"label": r["label"], "np": r["np"], "iters": r["iters_total"],
                             "seconds": r["seconds_total"], "mesh_nodes": r["mesh_nodes"]} for r in win],
            "mesh_nodes": nodes, "C_sizing_us": 18.0,
            "rule": ("t итерации = C x узлы / np; срок задачи — по C_sizing 18 мкс (make_jobs_su2_v3.C_SIZING, верх "
                     "замера x ~1,3) и потолку 15 000 итераций; ожидаемое — по C победителя и его итерациям"),
            "itype": sorted({r.get("itype") for r in rows if r.get("itype")})}


def l3_setup(win: dict, tm: dict) -> dict:
    import factorial_su2 as FS
    import run_case as RC
    lv = win["levels"]
    mesh = FS.LEVELS["mesh"]["bl"]["build"]
    return {
        "combo": win["combo"], "builder": "v3", "levels": lv,
        "levels_titles": {k: FS.LEVELS_V3[k][lv[k]]["title"] for k in FS.FACTOR_KEYS_V3},
        "fixed": FS.V3_FIXED["title"],
        "scheme_order": "первый (MUSCL_FLOW= NO)",
        "turbulence": FS.LEVELS_V3["turb"][lv["turb"]]["turb"],
        "mesh": {"kind": mesh["kind"], "h1_m": mesh["h1"], "growth": mesh["growth"], "layers": mesh["layers"],
                 "gap_m": 0.0, "walls": "blade,hub", "base": "impeller.py --case custom --level coarse (тетраэдры)",
                 "builder": "routes/gtu/platform/geom/bl_build.py --base (призматический слой)",
                 "threads": 1, "note": "как сетка bl перебора v3 (FS.LEVELS['mesh']['bl']); зазор 0 — η завышен"},
        "ramp": "slow_n2: частота 0 -> 1 за 1000 итераций пятью подшагами p ∝ n², 300 итераций на номинале, база",
        "base_load": "доля оценки давления выхода точки (pfrac) — у каждой точки свой разгон с нуля",
        "iter_cap": ITER_CAP,
        "stop": (f"NaN, потолок {ITER_CAP} или останов SU2 по CONV_RESIDUAL_MINVAL "
                 f"{RC.NUMERICS['RES_MIN']} (шаблон impeller_passage.cfg.tpl)"),
        "criteria": "v3.1 (criteria_v3.evaluate_run_v31)",
        "criteria_thresholds": {k: C3.CRIT_V31[k] for k in ("drop_min_orders", "slope_window", "slope_max",
                                                             "imb_window", "imb_tol", "stab_window", "eta_range_max",
                                                             "pr_range_rel_max", "m_in_range_rel_max",
                                                             "m_out_range_rel_max", "field_bad_max",
                                                             "su2_floor_log10", "su2_floor_tol")},
        "np_per_point": NP_L3, "points_per_machine": POINTS_PER_MACHINE,
        "iters_expected_winner": [min(r["iters"] for r in tm["winner_runs"]),
                                  max(r["iters"] for r in tm["winner_runs"])],
        "code": f"{REL}/l3_line.py (mesh, point, pack, merge)"}


def what_changed(rows: list) -> dict:
    """Что из v3.1 меняет вердикты 7edd (вычитание по одному правилу): v3.1 без правила останова SU2 (порог −1e9), v3.1
    с порогом дисбаланса v3 (0,5 %) — против полного v3.1 и флагов v3 сводки."""
    def counts(crit):
        return dict(sorted(Counter(C3.v31_from_numbers(C3.numbers_from_merged_row(r), crit)["verdict"]
                                   for r in rows).items()))
    full = counts(None)
    no_floor = counts({"su2_floor_log10": -1e9})
    strict_imb = counts({"imb_tol": C3.CRIT["imb_tol"]})
    flags = dict(sorted(Counter(r.get("verdict_v3") for r in rows).items()))
    floor_drops = [C3.numbers_from_merged_row(r)["drop_from_base_ref"] for r in rows
                   if C3.su2_floor(C3.numbers_from_merged_row(r)["rho_last"])]
    diff_floor = sum(1 for r in rows if C3.v31_from_numbers(C3.numbers_from_merged_row(r))["verdict"]
                     != C3.v31_from_numbers(C3.numbers_from_merged_row(r), {"su2_floor_log10": -1e9})["verdict"])
    return {"v31": full, "v31_without_su2_floor_rule": no_floor, "v31_with_imb_tol_v3": strict_imb, "v3_flags": flags,
            "rows_changed_by_su2_floor_rule": diff_floor,
            "floor_rows_min_drop_orders": round(min(floor_drops), 4) if floor_drops else None,
            "only_threshold_changes": bool(no_floor == full and strict_imb == flags),
            "note": ("на данных 7edd v3.1 отличается от v3 только порогом дисбаланса (0,5 % -> 1,5 %): правило «останов "
                     "SU2 по −10 = сходимость невязки» не меняет ни одного вердикта (у всех строк у −10 падение от "
                     "опорной строки >= floor_rows_min_drop_orders порядков), окна внутри базы — как у v3 (сверка "
                     "способов A и B — 0 расхождений)")}


def fitness(et: dict, mb: dict, win: dict, bias: dict, og: dict, flags: dict) -> dict:
    s3 = flags.get("success_runs") or []
    s3_rows = [r["label"] for r in flags.get("rows") or [] if r.get("verdict_v3") == "success"]
    s3_single = [x for x in s3_rows if x not in s3]
    cands = win.get("candidates") or []
    imb = [x for c in cands for v in c["imbalance_by_wheel"].values() for x in v]
    only_imb = all(c["v3_failed_flags"] == ["imbalance_le_0p5pct"] for c in cands)
    sec = og.get("kv3_stage1/second", {}).get("converged_or_plateau", {})
    b = (bias.get("kv3_stage1") or {}).get("d_eta_pp_range")
    return {
        "full_l3": False, "probe": bool(win.get("combo")),
        "reasons": [
            f"строго по v3 годной постановки нет: success v3 (verdict_v3) — {len(s3_rows)} строк из {len(flags.get('rows') or [])}: "
            f"с повтором — {len(s3)} ({', '.join(s3)}; success_runs сводки)"
            + (f", без повтора — {', '.join(s3_single)}" if s3_single else "")
            + "; все — шаг 1 на 50 % частоты; на полной частоте success v3 — 0",
            f"эталон шага 0 сошёлся (η_ts как у TestCases до {abs(et['testcases']['eta_ts_pct']['diff_pp']):.0e} п. п.), "
            f"но v3 дал ему {et['v3_flags']['verdict']}: критерий дисбаланса сравнил расходы разных венцов — ошибка "
            "критерия (шаг 0.5)",
            f"первый порядок на полной частоте сошёлся до останова SU2 (−10) у {', '.join(c['combo'] for c in cands)} "
            f"на обоих колёсах и обоих повторах; провал v3 у них — {'только ' if only_imb else ''}дисбаланс "
            f"{_ru_span([min(imb), max(imb)], 100)} % при неизменном решении (не итерационная невязка; погрешность "
            "расхода на сетке — гипотеза, её проверяет сетка medium) — по v3.1 это success" if cands
            else "первый порядок: success v3.1 на обоих колёсах — нет",
            "второй порядок на полной частоте: core130 — разошёлся везде; KV-3 "
            f"({', '.join(sec.get('combos') or [])}) — плато невязки "
            f"{_ru_span(sec['rho_last'], 1, 2) if sec.get('rho_last') else '—'}, дисбаланс "
            f"{_ru_span(sec['imbalance'], 100) if sec.get('imbalance') else '—'} % — established, не success",
            (f"η первого порядка ниже плато второго на KV-3 на {_ru_span(b, 1, 1, True)} п. п. (оценка) — числа L3 "
             "будут смещены") if b else "смещение η первого порядка не оценено",
            "постановка проверена на двух колёсах из перебора; на новых колёсах L3 (другие π, M1t, b2/D2) и вне "
            "расчётной точки (линия частоты до помпажа) — не проверена"],
        "fixes": [
            {"id": "criteria_v31", "status": "сделано (criteria_v3.py)",
             "what": "сходимость — невязка (>= 3 порядков от опорной строки или останов SU2 по −10) и стационарность; "
                     "дисбаланс — погрешность расхода с санитарным порогом 1,5 %; у эталона — внутри каждого венца"},
            {"id": "etalon_v31", "status": "нужны истории с S3 (до пробы)",
             "what": ("шаг 0.5 по v3.1: пары MassFlowIn_k/Out_k каждого венца эталона за 500 итераций <= 1,5 %; ворота "
                      "— criteria_v3.etalon_v31 gate.ok (success, imbalance_rows_le_1p5pct is True, венцов >= "
                      f"{C3.ETALON_MIN_ROWS}); пар нет — not_checked, ворота закрыты")},
            {"id": "probe", "status": "собрано (routes/gtu/funnel/jobs_l3_v3_probe.json)",
             "what": ("проба c06 + v3.1 на 3 колёсах L3 по 8 точкам линии частоты; ворота полного L3 в сборщике — итог "
                      "пробы passed is True на той же постановке (sha256 вердикта) и тех же колёсах")},
            {"id": "muscl_on", "status": "открыто (D35)",
             "what": "второй порядок на базе после первого (STEP3_MUSCL_ON) — до шага 4; без него η L3 — первого "
                     "порядка с оговоркой о смещении"},
            {"id": "mesh_medium", "status": "не проверено; до или после полного L3 — решение владельца",
             "what": ("сеточная сходимость: coarse против medium на победителе — если дисбаланс погрешность сетки, он "
                      "должен падать со сгущением; это единственная независимая проверка порога 1,5 % (проба судит "
                      "по v3.1 с тем же порогом). Сборщик --l3-v3 без ссылки на решение владельца отказывает")},
            {"id": "threshold_1p5", "status": "принять для полного L3 — решение владельца",
             "what": ("порог дисбаланса 1,5 % подобран выше наблюдённого 1,08 %: проба проверяет только, что он держится "
                      "на новых колёсах (круговая проверка — тот же порог в success); смена принятого критерия "
                      "стратегии (0,5 %) — решением владельца; сборщик --l3-v3 без ссылки на него отказывает")}],
        "gates_full_l3": {
            "code": ("make_jobs_l23.py --l3-v3: итог пробы (l3_line.py merge) passed is True; setup_sha256 итога = sha256 "
                     "текущего su2_v3_verdict.json; expected итога = колёса пробы по текущему отбору; у каждого пакета "
                     "sha256 постановки и заданий = текущим"),
            "owner": ("решения владельца до полного L3 (ссылки — флагами --decision-threshold и --decision-mesh-medium, "
                      "без них отказ): (1) принять порог дисбаланса 1,5 % для полного L3; (2) сетка medium — до или "
                      "после полного L3"),
            "before_probe": "шаг 0.5 по v3.1 (etalon_v31 gate.ok) — до запуска пробы"},
        "v3_recheck_mismatch": mb["verdict_mismatch"]}


LIMITATIONS = [
    "по сводке прогона, без историй с S3: дисбаланс, размахи и падение — уже посчитанные criteria_v3 числа; расход на "
    "выходе за окно (outflow_stable) в сводке нет — v3.1 по строкам 7edd считает его непроверенным",
    "порог дисбаланса 1,5 % принят здесь (выше наблюдённого максимума 1,08 %) — подобран под эти данные; проба "
    "проверяет только, что он держится на новых колёсах; что дисбаланс — погрешность сетки, не проверено (mesh_medium); "
    "принять его для полного L3 — решение владельца; пороги не из документации SU2",
    "«дисбаланс не зависит от длины базы» — корреляция между разными сочетаниями, а не по ходу одного расчёта; ход "
    "дисбаланса по итерациям внутри расчёта — по историям с S3",
    "отношение расходов венцов эталона 1,1512 против отношения шагов 1,1875: остаток −3,1 % по сводке не объяснён "
    "(внутри венца или на смешивающей плоскости) — решают ворота шага 0.5 по истории",
    "смещение η первого порядка — против плато второго порядка (не сошедшегося до 3 порядков) на одном колесе; "
    "поправка в числа L3 не вводится",
    "сетка без радиального зазора (gap 0) — η и π колеса завышены против колеса с зазором",
    "одна сетка (bl coarse); сеточная сходимость не проверена",
    "числа — оценка модели (RANS одного канала, стационарно); граница помпажа стационарным расчётом — оценка снизу "
    "по последней сошедшейся точке",
]


def build() -> dict:
    d = load()
    rows = d["rows"]
    vr = v31_rows(rows)
    mb = method_b(rows)
    et = etalon_block()
    bias = eta_bias(vr)
    win = winner(vr, rows)
    tm = time_model(rows, win["combo"])
    og = order_groups(vr)
    v31_counts = dict(Counter(x["v31"] for x in vr))
    trans = Counter(f"{x['v3']} -> {x['v31']}" for x in vr)
    return {
        "title": f"Вердикт SU2 v3 (прогон {RUN_ID}): постановка для уровня 3 воронки",
        "date": DATE, "run_id": RUN_ID,
        "status": "оценка по сводке прогона и итогу шага 0; истории с S3 не перечитывались",
        "sources": {os.path.relpath(p, HERE): sha256(p) for p in [SRC] + ETALONS},
        "code_sha256": {f"{REL}/{os.path.basename(p)}": sha256(p)
                        for p in (os.path.abspath(__file__), C3.__file__)},
        "method": {
            "A_flags": "verdict_v3 и criteria_v3 строк сводки (как записал factorial_su2.merge)",
            "B_numbers": ("сырые числа строк (drops, values_v3): пересчёт v3 из чисел и сверка с флагами; критерии "
                          "v3.1 (criteria_v3.v31_from_numbers); эталон — числа шага 0 против регрессии TestCases"),
            "v31_rule": C3.V31_NOTE},
        "etalon_step0": et,
        "method_a_flags": {"verdicts_v3": d.get("verdicts_v3"), "success_runs": d.get("success_runs"),
                           "repeat": {k: d["repeat"].get(k) for k in ("compared", "matched")}},
        "method_b_numbers": mb,
        "v31": {"thresholds": {k: C3.CRIT_V31[k] for k in ("imb_tol", "m_out_range_rel_max", "su2_floor_log10",
                                                           "su2_floor_tol")},
                "counts": dict(sorted(v31_counts.items())), "transitions_v3_to_v31": dict(sorted(trans.items())),
                "what_changed": what_changed(rows),
                "by_combo": by_combo(vr, rows)},
        "order_groups": og,
        "imbalance_evidence": imbalance_evidence(vr),
        "imbalance_vs_base_length": imbalance_vs_base(vr),
        "eta_bias_first_order": bias,
        "not_converged": not_converged(vr),
        "winner": win,
        "time_model": tm,
        "l3_setup": l3_setup(win, tm) if win["combo"] else None,
        "fitness": fitness(et, mb, win, bias, og, d),
        "limitations": LIMITATIONS,
        "rows": vr,
    }


def dump(doc: dict) -> str:
    return json.dumps(doc, ensure_ascii=False, indent=1) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="сверить su2_v3_verdict.json с пересборкой")
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args(argv)
    text = dump(build())
    if a.check:
        old = open(a.out, encoding="utf-8").read() if os.path.isfile(a.out) else ""
        if old != text:
            print(f"{a.out}: расходится с пересборкой", file=sys.stderr)
            return 1
        print(f"{a.out}: совпадает с пересборкой")
        return 0
    with open(a.out, "w", encoding="utf-8") as f:
        f.write(text)
    doc = json.loads(text)
    print(f"[verdict] v3.1: {doc['v31']['counts']}; победитель {doc['winner']['combo']}; полный L3: "
          f"{doc['fitness']['full_l3']}, проба: {doc['fitness']['probe']}; сверка v3 из чисел — расхождений "
          f"{doc['method_b_numbers']['verdict_mismatch']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
