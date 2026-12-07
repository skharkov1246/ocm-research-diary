"""Вердикт SU2 v3 по прогону 20261204T031346Z-7edd: какая постановка годна для уровня 3 воронки, какие расчёты не
сошлись и почему. Двумя способами:

  A — по флагам сводки (verdict_v3, criteria_v3 строк aws/su2_factorial_v3_*-7edd.json, критерии criteria_v3.py v3);
  B — по сырым числам тех же строк (drops, values_v3: последняя строка rms[Rho], падение от опорной строки базы,
      наклон, размахи η, π и расхода за 1000 итераций, дисбаланс за 500): пересчёт v3 из чисел со сверкой с флагами
      и критерии v3.1 (criteria_v3.v31_from_numbers) и v3.2 (criteria_v3.v32_from_numbers: порог дисбаланса от
      сошедшегося эталона — criteria_v3.V32_PROVENANCE); эталон шага 0 — по числам aws/su2_etalon0_*-7edd_r*.txt против
      регрессии TestCases (etalon_step0.SCRATCH["jones"]["target"]); шаг 0.5 — выгрузка aws/su2_etalon_v31_*-7edd.json
      (criteria_v3.py etalon по истории с S3, блок v31) против чисел criteria_v3.V32_ETALON.

  python3 su2_v3_verdict.py            # пишет su2_v3_verdict.json
  python3 su2_v3_verdict.py --check    # сверяет файл с пересборкой (код 1 — расходится)

Итог — su2_v3_verdict.json: эталон, оба способа и их расхождения, v3.1 по строкам и сочетаниям (история), v3.2 —
что меняет порог от эталона (успехи при 0,5 / 1,5 / 1,66 %, строки и флаги, ворота эталона по числам шага 0.5 и их
сверка со сводкой шага 0), первый и второй порядок, смещение η первого порядка, правило выбора победителя (по v3.2),
постановка уровня 3 (сетка, модель, разгон, итерации, критерий v3.2), модель времени, годность для полного L3 и для
пробы, что исправить. Истории с S3 здесь не читаются: выводы — по сводке прогона и выгрузке шага 0.5 сессии с ключами
(aws/su2_etalon_v31_*-7edd.json = criteria_v3.V32_ETALON; оценка; что требует историй — в fixes и limitations). Анализы,
которые идут в постановку L3 (смещение η, модель времени, довод о дисбалансе), отбирают строки по текущим критериям
(CURRENT — v3.2); блоки v31, order_groups, not_converged, imbalance_vs_base — история v3.1 (на 7edd v3.1 = v3.2).
Блок v33 — что меняет v3.3 (ветвь невязки «полка») по числам сводки: окна полки в сводке нет, вердикты те же; оценка
established-строк по условиям, не зависящим от окна; постановка L3 судит по v3.2 до решения владельца.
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
ETALON05 = os.path.join(HERE, "aws", f"su2_etalon_v31_{RUN_ID}.json")   # шаг 0.5 по истории с S3 (блок v31, r1 и r2)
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


def _g(x, n=4):
    """n значащих цифр (малые размахи и доли не теряются округлением до знаков после запятой)."""
    return None if x is None else float(f"{float(x):.{n}g}")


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
    # наклон зон в выгрузке записан criteria_v3 до исправления единиц (замечание Codex P2): порядков/100 строк экрана,
    # делённые на строк/итерацию вместо умножения; на 100 итераций = записанный x (строк/итерацию)^2, строк/итерацию =
    # 1/screen_step_iter (экран раз в ~10 итераций: x 0,01). Флаги не меняются: |наклон| был и остался ниже +0,005 и +0,05
    rpi = 1.0 / d["screen_step_iter"]
    zones = {z: {"rho_last": x["drops"]["rho_last"], "rho_base_ref": x["drops"]["rho_base_ref"],
                 "drop_from_base_ref": x["drops"]["drop_from_base_ref"],
                 "slope_per_100_iter": float(f"{x['slope_per_100_iter'] * rpi * rpi:.4g}"),
                 "slope_per_100_iter_export": _r(x["slope_per_100_iter"])}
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
        "slope_note": ("slope_per_100_iter — наклон выгрузки в порядках на 100 итераций: записанный x (1/screen_step_iter)^2 "
                       "(criteria_v3 до исправления делил наклон на строк/итерацию, а не умножал); slope_per_100_iter_export — "
                       "как в выгрузке (txt не переписывается); v2 slope_200 выгрузки — так же завышен в step^2 раз; флаги "
                       "residual_not_growing и slope_le_0p05 от исправления не меняются"),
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
        "v31": {"verdict_without_row_imbalance": v31_wo,
                "row_imbalance": "по сводке не проверен (по истории с S3 — s3_history и v32.etalon_step05)",
                "s3_history": dict(C3.V32_ETALON["v31"], rows_imbalance_mean=C3.V32_ETALON["rows_imbalance_mean"],
                                   source=C3.V32_ETALON["source"],
                                   note=("шаг 0.5 по v3.1 не пройден из-за порога 1,5 %: венец "
                                         f"{max(C3.V32_ETALON['rows_imbalance_mean'], key=C3.V32_ETALON['rows_imbalance_mean'].get)} "
                                         "выше порога при сошедшемся эталоне — ошибка критерия -> v3.2")),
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
        n = C3.numbers_from_merged_row(r)
        v = C3.v31_from_numbers(n)
        v2 = C3.v32_from_numbers(n)
        out.append({"label": r["label"], "combo": r["combo"], "wheel": r["wheel"], "rep": r["rep"],
                    "builder": r.get("builder"), "order": order_of(r), "np": r.get("np"),
                    "v3": r.get("verdict_v3"), "v31": v["verdict"], "v31_failed": v["failed"],
                    "v32": v2["verdict"], "v32_failed": v2["failed"],
                    "su2_floor": v["su2_floor"], "numbers": row_numbers(r)})
    return out


VERSIONS = {"v31": "v3.1", "v32": "v3.2"}   # ключ вердикта строки -> версия критериев
FROM_NUMBERS = {"v31": C3.v31_from_numbers, "v32": C3.v32_from_numbers}
CURRENT = "v32"                             # текущие критерии: победитель, постановка L3 и анализы, которые в неё идут


def by_combo(vr: list, rows: list, key: str = "v31") -> dict:
    """Сочетания по вердиктам строк версии key (v31 — история, v32 — текущие критерии)."""
    lev = {r["combo"]: (r.get("levels") or {"variant": r.get("variant")}) for r in rows}
    g = defaultdict(list)
    for x in vr:
        g[x["combo"]].append(x)
    out = {}
    for c, xs in sorted(g.items()):
        fails = Counter(k for x in xs for k in x[f"{key}_failed"])
        out[c] = {"levels": lev[c], "builder": xs[0]["builder"], "order": xs[0]["order"],
                  "v3": dict(Counter(x["v3"] for x in xs)), key: dict(Counter(x[key] for x in xs)),
                  f"{key}_success_all": all(x[key] == "success" for x in xs), "runs": len(xs),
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
    "imbalance_le_tol": f"дисбаланс расхода > порога v3.2 ({_ru(C3.CRIT_V32['imb_tol'] * 100)} %) или обратный ток на выходе",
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


def imbalance_evidence(vr: list, key: str = CURRENT) -> dict:
    """Сильный довод «дисбаланс первого порядка — не итерационная невязка» по строкам первого порядка (builder v3) с
    success критериев key (по умолчанию текущих, v3.2) у останова SU2 (−10): решение за последние 1000 итераций не
    меняется — размахи расхода на входе, η и π, — а дисбаланс за 500 итераций стоит на 0,5–1,1 %. Что это именно
    погрешность сетки, а не, например, отбора расхода по узлам маркера, проверяет только сгущение (mesh_medium)."""
    xs = [x for x in vr if x["builder"] == "v3" and x["order"] == FIRST and x[key] == "success" and x["su2_floor"]]
    n = [x["numbers"] for x in xs]
    return {"criteria": VERSIONS[key], "rows": len(xs), "combos": sorted({x["combo"] for x in xs}),
            "m_in_range_rel_1000": [min(v["m_in_range_rel"] for v in n), max(v["m_in_range_rel"] for v in n)] if n else None,
            "eta_range_1000": [min(v["eta_range"] for v in n), max(v["eta_range"] for v in n)] if n else None,
            "pr_range_rel_1000": [min(v["pr_range_rel"] for v in n), max(v["pr_range_rel"] for v in n)] if n else None,
            "imbalance_500": _span([v["imbalance_mean"] for v in n]),
            "not_proven": "что дисбаланс — погрешность сетки (падает со сгущением), не проверено: fixes.mesh_medium"}


def eta_bias(vr: list, key: str = CURRENT) -> dict:
    """Смещение η и π первого порядка против плато второго порядка того же колеса (v3: KV-3 — c11, c12 established;
    шаг 1 на 50 % частоты: варианты Jones против rmuscl). Разница одной и той же сетки и граничных условий; второй
    порядок — плато невязки (−4,8), не сходимость: оценка смещения, а не поправка. Строки отбираются по вердиктам
    критериев key (по умолчанию текущих, v3.2: блок идёт в постановку L3 и в сводку линии пробы)."""
    out = {"criteria": VERSIONS[key]}
    for w in sorted({x["wheel"] for x in vr}):
        f = [x for x in vr if x["wheel"] == w and x["builder"] == "v3" and x["order"] == FIRST and x[key] == "success"]
        s = [x for x in vr if x["wheel"] == w and x["builder"] == "v3" and x["order"] == SECOND
             and x[key] == "established"]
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
             and x[key] == "success"]
        s = [x for x in vr if x["wheel"] == w and x["builder"] == "jones" and x["order"] == SECOND]
        if f and s:
            es = statistics.mean(x["numbers"]["eta_last"] for x in s)
            ef = statistics.mean(x["numbers"]["eta_last"] for x in f)
            s1[w] = {"first_eta_mean": round(ef, 5), "rmuscl_eta_mean": round(es, 5),
                     "d_eta_pp": round((ef - es) * 100, 2), f"rmuscl_{key}": sorted({x[key] for x in s}),
                     "rmuscl_failed": sorted({k for x in s for k in x[f"{key}_failed"]})}
    out["step1_50pct"] = s1
    out["note"] = ("первый порядок занижает η_tt против второго на плато: оценка по одному колесу (KV-3) на полной "
                   "частоте и по шагу 1 на 50 %; у core130 второй порядок разошёлся — смещения на нём нет. В L3 η "
                   "первого порядка — с этой оговоркой; поправку не вводим (второй порядок не сошёлся до 3 порядков)")
    return out


# ----------------------------------------------------------------------------------------------- победитель
def winner(vr: list, rows: list, key: str = "v31") -> dict:
    """Правило: среди сочетаний builder v3 (полная частота) с success версии key (v31 — v3.1, v32 — v3.2) у обоих
    колёс и обоих повторов — наименьший худший по колёсам дисбаланс (погрешность расхода точки); при равенстве до 1e-4
    — меньше итераций на худшем колесе. Шаг 1 (50 % частоты, Jones) — вне выбора: другая частота."""
    combos = by_combo(vr, rows, key)
    cand = []
    for c, x in combos.items():
        if x["builder"] != "v3" or not x[f"{key}_success_all"]:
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
    return {"rule": (f"success {VERSIONS[key]} у обоих колёс (core130, KV-3) и обоих повторов, builder v3; наименьший "
                     "худший дисбаланс (до 1e-4), затем меньше итераций на худшем колесе"),
            "criteria": VERSIONS[key], "candidates": cand, "combo": w["combo"] if w else None, "levels": w["levels"] if w else None,
            "cheapest": ({"combo": cheap["combo"], "worst_iters": cheap["worst_iters"],
                          "seconds_max_by_wheel": cheap["seconds_max_by_wheel"],
                          "note": ("дешевле по итерациям, дисбаланс хуже; правило ставит точность расхода выше цены — "
                                   "замена — только если проба покажет, что победитель не укладывается в срок")}
                         if cheap and w and cheap["combo"] != w["combo"] else None)}


# ----------------------------------------------------------------------------------------------- время и постановка
def time_model(rows: list, combo: str | None, key: str = CURRENT) -> dict:
    """C = секунды x np / (узлы x итерации) — мкс на узел и итерацию на процесс (8 расчётов на машине параллельно,
    c7a.16xlarge), по строкам первого порядка с success критериев key (по умолчанию текущих, v3.2: C идёт в сроки
    задач L3) и отдельно по победителю."""
    def cs(xs):
        v = [r["seconds_total"] * r["np"] / (r["mesh_nodes"] * r["iters_total"]) * 1e6 for r in xs
             if r.get("seconds_total") and r.get("mesh_nodes") and r.get("iters_total")]
        return _span(v)
    ok = [r for r in rows if order_of(r) == FIRST and r.get("builder") == "v3"
          and FROM_NUMBERS[key](C3.numbers_from_merged_row(r))["verdict"] == "success"]
    win = [r for r in rows if r["combo"] == combo]
    nodes = {r["wheel"]: r["mesh_nodes"] for r in rows if r.get("mesh_nodes")}
    return {"criteria": VERSIONS[key], "C_us_first_order_success": cs(ok), "C_us_winner": cs(win),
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
        "criteria": "v3.2 (criteria_v3.evaluate_run_v32; порог дисбаланса от эталона — v32.provenance)",
        "criteria_version": "v3.2",
        "criteria_thresholds": {k: C3.CRIT_V32[k] for k in ("drop_min_orders", "slope_window", "slope_max",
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


def etalon05_export(path: str = ETALON05) -> dict:
    """Выгрузка шага 0.5 (criteria_v3.py etalon по истории с S3, блок v31, повторы r1 и r2) против чисел
    criteria_v3.V32_ETALON, от которых выведен порог v3.2: дисбаланс венцов, between_rows, вердикт v3.1, не выполненные
    критерии и ворота каждого повтора; числа решения (5 знаков, до выгрузки) — округление чисел выгрузки."""
    d = json.load(open(path, encoding="utf-8"))
    e = C3.V32_ETALON
    per = {}
    for k, r in sorted(d["runs"].items()):
        rows = {w: x["imbalance_mean"] for w, x in sorted(r["rows"].items())}
        between = {w: x["in_next_over_out_mean"] for w, x in sorted(r["between_rows"].items())}
        failed = [c for c, f in r["criteria"].items() if f is False]
        gate = {g: r["gate"][g] for g in ("ok", "rows_with_pairs", "min_rows")}
        per[k] = {"rows_imbalance_mean": rows, "between_rows": between, "verdict": r["verdict"], "failed": failed,
                  "gate": gate,
                  "matches_v32_etalon": bool(rows == e["rows_imbalance_mean"]
                                             and between == e["between_rows_in_next_over_out"]
                                             and r["verdict"] == e["v31"]["verdict"] and failed == e["v31"]["failed"]
                                             and gate == e["v31"]["gate"])}
    reps = [json.dumps(per[k], sort_keys=True) for k in per]
    dt = e["decision_time_rows_imbalance_mean"]
    return {"file": os.path.relpath(path, HERE), "run_id": d["run_id"], "case": d["case"], "base_iter": d["base_iter"],
            "repeats": sorted(per), "repeats_identical": bool(len(set(reps)) == 1),
            "per_repeat": per, "matches": bool(per and all(x["matches_v32_etalon"] for x in per.values())
                                               and d["run_id"] == e["run_id"] and sorted(per) == e["repeats"]),
            "decision_time_rows_imbalance_mean": dt,
            "decision_time_is_rounding": bool(all(round(e["rows_imbalance_mean"][w], 5) == dt[w] for w in dt)),
            "decision_time_imb_tol": C3.tol_from_etalon(dt),
            "rule": ("числа criteria_v3.V32_ETALON = числа выгрузки каждого повтора (дисбаланс венцов, between_rows, "
                     "вердикт v3.1, не выполненные критерии, ворота); решение 04.12 вечер принято по числам итога сессии "
                     "(5 знаков) — это округление выгрузки, порог тот же")}


def v32_block(vr: list, rows: list, et: dict, win31: dict, win32: dict) -> dict:
    """Что меняет v3.2 (порог дисбаланса от эталона) против v3.1 на 96 строках 7edd: вердикты при порогах 0,5 % (v3),
    1,5 % (v3.1) и порога v3.2 по тем же числам; строки со сменой вердикта и со сменой одного флага дисбаланса;
    победитель; ворота эталона по числам шага 0.5 (V32_ETALON) при 1,5 % и при пороге v3.2 и сверка этих чисел со
    сводкой шага 0 (отношение выхода венца 2 ко входу венца 1)."""
    tol = C3.CRIT_V32["imb_tol"]
    thr = {"v3": C3.CRIT["imb_tol"], "v3.1": C3.CRIT_V31["imb_tol"], "v3.2": tol}

    def counts(t):
        return dict(sorted(Counter(C3.v32_from_numbers(C3.numbers_from_merged_row(r), {"imb_tol": t})["verdict"]
                                   for r in rows).items()))
    by_thr = {f"{t:g}": counts(t) for t in thr.values()}
    v31_counts = dict(sorted(Counter(x["v31"] for x in vr).items()))
    v32_counts = dict(sorted(Counter(x["v32"] for x in vr).items()))
    flags = []
    for r in rows:
        n = C3.numbers_from_merged_row(r)
        a, b = C3.v31_from_numbers(n), C3.v32_from_numbers(n)
        if a["criteria"]["imbalance_le_1p5pct"] != b["criteria"]["imbalance_le_tol"]:
            flags.append({"label": r["label"], "imbalance_mean": _r(n["imbalance_mean"]),
                          "imbalance_v31": a["criteria"]["imbalance_le_1p5pct"],
                          "imbalance_v32": b["criteria"]["imbalance_le_tol"], "v31": a["verdict"], "v32": b["verdict"]})
    changed = [{"label": x["label"], "v31": x["v31"], "v32": x["v32"], "imbalance_mean": x["numbers"]["imbalance_mean"]}
               for x in vr if x["v31"] != x["v32"]]
    between_rows = [{"label": x["label"], "imbalance_mean": x["numbers"]["imbalance_mean"], "v31": x["v31"],
                     "v32": x["v32"], "base_iters": x["numbers"]["base_iters"]} for x in vr
                    if x["numbers"]["imbalance_mean"] is not None
                    and C3.CRIT_V31["imb_tol"] < x["numbers"]["imbalance_mean"] <= tol]
    rank = C3.VERDICT_RANK
    conv = [x["numbers"]["imbalance_mean"] for x in vr if x["builder"] == "v3" and x["order"] == FIRST
            and x["v32"] == "success" and x["su2_floor"]] or [0.0]
    rows_e = C3.V32_ETALON["rows_imbalance_mean"]
    between = C3.V32_ETALON["between_rows_in_next_over_out"]["1->2"]
    observed = 1.0 + et["values"]["imbalance_mean"]       # выход венца 2 / вход венца 1 по сводке шага 0 (v3)
    signs = {}
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            q = between * (1 + s1 * rows_e["1"]) * (1 + s2 * rows_e["2"])
            signs[f"{'+' if s1 > 0 else '-'}{'+' if s2 > 0 else '-'}"] = {"out2_over_in1": round(q, 6),
                                                                           "rel_diff": float(f"{q / observed - 1:.3g}")}
    best = min(signs, key=lambda k: abs(signs[k]["rel_diff"]))
    return {
        "thresholds": {k: C3.CRIT_V32[k] for k in ("imb_tol", "m_out_range_rel_max", "su2_floor_log10", "su2_floor_tol")},
        "provenance": C3.V32_PROVENANCE, "rule": C3.V32_NOTE,
        "counts": v32_counts, "counts_v31": v31_counts,
        "transitions_v31_to_v32": dict(sorted(Counter(f"{x['v31']} -> {x['v32']}" for x in vr).items())),
        "by_threshold": {"thresholds": {k: f"{t:g}" for k, t in thr.items()}, "verdicts": by_thr,
                         "success": {k: v.get("success", 0) for k, v in by_thr.items()}, "rows": len(rows),
                         "rule": ("критерии v3.2 по числам строк сводки (v32_from_numbers) с порогом дисбаланса 0,5 % (v3), "
                                  "1,5 % (v3.1) и порогом v3.2; прочие пороги — CRIT_V32")},
        "rows_changed_verdict": changed,
        "rows_better": sum(1 for x in vr if rank[x["v32"]] > rank[x["v31"]]),
        "rows_worse": sum(1 for x in vr if rank[x["v32"]] < rank[x["v31"]]),
        "rows_changed_imbalance_flag": flags,
        "winner": {"v31": win31["combo"], "v32": win32["combo"],
                   "candidates_v31": [c["combo"] for c in win31["candidates"]],
                   "candidates_v32": [c["combo"] for c in win32["candidates"]],
                   "same": bool(win31["combo"] == win32["combo"] and [c["combo"] for c in win31["candidates"]]
                                == [c["combo"] for c in win32["candidates"]])},
        "etalon_step05": {
            "rows_imbalance_mean": rows_e, "source": C3.V32_ETALON["source"], "export": etalon05_export(),
            "rows_within_tol": {"v3.1": C3.rows_within_tol(rows_e, C3.CRIT_V31["imb_tol"]),
                                "v3.2": C3.rows_within_tol(rows_e, tol)},
            "v31_reported": C3.V32_ETALON["v31"],
            "v32_expected": ("по числам венцов дисбаланс <= порога v3.2, прочие критерии v3.1 у эталона выполнены "
                             "(v31_reported.failed — только дисбаланс): etalon_v32 даст success и gate.ok true; "
                             "подтвердить повтором criteria_v3.py etalon (блок v32) по истории с S3 — до пробы"),
            "consistency": {"between_rows_1_2": between, "observed_out2_over_in1": round(observed, 6),
                            "signs": signs, "closest": best,
                            "rule": ("out2/in1 = (in2/out1) x (1 ± дисбаланс 1) x (1 ± дисбаланс 2) против сводки шага 0 "
                                     "(1 + дисбаланс v3: выход венца 2 / вход венца 1); знак «-» — выход венца меньше "
                                     "входа; числа выгрузки шага 0.5 — 6 знаков после запятой (округление до ~1e-6 отн.)"),
                            "note": ("числа венцов выгрузки шага 0.5 согласуются со сводкой шага 0 только при знаках "
                                     f"{best}: сверка двух выгрузок одного эталона (история и сводка; оценка)")}},
        "rows_imbalance_between_thresholds": between_rows,
        "note": ((f"на 7edd порог v3.2 не меняет ни одного вердикта v3.1 из {len(vr)}: дисбаланс сошедшихся колёс "
                  f"первого порядка {_ru_span(conv, 100)} % ниже обоих порогов; флаг дисбаланса сменился у "
                  f"{len(flags)} строк; дисбаланс между 1,5 % и порогом v3.2 — у {len(between_rows)} строк ("
                  + ("; ".join(f"{b['label']}: {b['v32']}, база {b['base_iters']} итераций" for b in between_rows) or "нет")
                  + f"; окно дисбаланса {C3.CRIT_V32['imb_window']} итераций — короче окна флаг не выполнен ни при "
                  "каком пороге); меняются ворота эталона шага 0.5 (etalon_step05)") if not changed else
                 (f"порог v3.2 меняет вердикт у {len(changed)} строк из {len(vr)} (rows_changed_verdict)"))}


def v33_block(rows: list) -> dict:
    """Что меняет v3.3 (ветвь невязки «полка», criteria_v3.v33_from_numbers) против v3.2 на 96 строках 7edd по числам
    сводки. Окна 3000 итераций в сводке нет — ветвь полки по сводке не проверяется (P2, P3 — None, ветвь закрыта), поэтому
    вердикты обязаны совпасть. Второй способ — оценка по числам, которые от окна не зависят или ограничивают его: P1
    (падение от холодного старта до последней строки — верхняя граница падения до худшей строки окна полки, по которой
    судит P1: худшая строка окна не ниже последней), P4 (база), P5 (поле) и размахи η, π, расхода на входе за 1000
    итераций — размах за 3000 итераций (то же окно плюс 2000 итераций до него) не меньше размаха за 1000, поэтому P3, не
    выполненное по окну 1000, не выполнено и по окну 3000. Строка established v3.2, которую ни одно из этих условий не
    исключает, — кандидат в success v3.3, решают истории (reverdict_v33.py). Наклон за 1000 — справочно (от окна зависит
    не монотонно)."""
    c = C3.CRIT_V33
    rank = C3.VERDICT_RANK
    tr, changed, est = Counter(), [], []
    for r in rows:
        n = C3.numbers_from_merged_row(r)
        a, b = C3.v32_from_numbers(n), C3.v33_from_numbers(n)
        tr[f"{a['verdict']} -> {b['verdict']}"] += 1
        if a["verdict"] != b["verdict"]:
            changed.append({"label": r["label"], "v32": a["verdict"], "v33": b["verdict"],
                            "branch": b["residual_branch"]})
        if a["verdict"] != "established":
            continue
        dz, bi, bad = n.get("drop_from_zero"), n.get("base_iters"), n.get("field_bad_frac")
        r1000 = {"eta_range": n.get("eta_range"), "pr_range_rel": n.get("pr_range_rel"),
                 "m_in_range_rel": n.get("m_in_range_rel")}
        excl = []
        if C3._fin(dz) and dz < c["plateau_drop_zero_min"]:
            excl.append("P1_drop_from_zero")
        if any(C3._fin(v) and v > c["plateau_range_max"] for v in r1000.values()):
            excl.append("P3_integrals_frozen (окно 1000)")
        if C3._fin(bi) and bi < c["plateau_base_min"]:
            excl.append("P4_base_long")
        if C3._fin(bad) and bad > c["plateau_field_bad_max"]:
            excl.append("P5_field_clean")
        est.append({"label": r["label"], "drop_from_zero": _g(dz), "base_iters": bi, "field_bad_frac": _g(bad),
                    **{f"{k}_1000": _g(v) for k, v in r1000.items()},
                    "slope_per_100_iter_1000": _g(n.get("slope_per_100_iter")), "excluded_by": excl})
    cand = [x["label"] for x in est if not x["excluded_by"]]
    return {
        "thresholds": {k: c[k] for k in C3.PLATEAU_KEYS}, "provenance": C3.V33_PROVENANCE, "rule": C3.V33_NOTE,
        "counts": dict(sorted(Counter(C3.v33_from_numbers(C3.numbers_from_merged_row(r))["verdict"]
                                      for r in rows).items())),
        "transitions_v32_to_v33": dict(sorted(tr.items())), "rows_changed_verdict": changed,
        "rows_worse": sum(1 for x in changed if rank[x["v33"]] < rank[x["v32"]]),
        "plateau_checkable_from_summary": False,
        "established_v32_estimate": est, "candidates_from_summary": cand,
        "rule_estimate": ("исключает строку условие, которое не зависит от окна (P4, P5), ограничено сверху числом сводки "
                          "(P1: падение до последней строки >= падения до худшей строки окна полки) или выполнено по окну "
                          "1000 хуже порога (P3: размах за 3000 >= размаха за 1000); размах расхода на выходе в сводке не "
                          "записан; наклон за 1000 — справочно"),
        "note": ((f"по сводке 7edd v3.3 не меняет ни одного вердикта v3.2 из {len(rows)} (окна полки нет — ветвь закрыта); "
                  f"established v3.2 — {len(est)} строк, каждую исключает хотя бы одно условие полки, не зависящее от "
                  "окна (P4, P5), ограниченное сверху числом сводки (P1) или окном 1000 снизу (P3)"
                  + (f"; не исключены: {', '.join(cand)} — решают истории" if cand else "") +
                  "; окна 3000 и подтверждение — перевердикт историй (reverdict_v33.py)") if not changed else
                 f"v3.3 меняет вердикт у {len(changed)} строк из {len(rows)} по сводке — ошибка: окна полки в сводке нет"),
        "status": C3.V33_PROVENANCE["decision"]}


def fitness(et: dict, mb: dict, win: dict, bias: dict, og: dict, flags: dict) -> dict:
    e5 = {"v31": C3.V32_ETALON["v31"], "rows_imbalance_mean": C3.V32_ETALON["rows_imbalance_mean"]}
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
            "расхода на сетке — гипотеза, её проверяет сетка medium) — по v3.1 (1,5 %) и v3.2 "
            f"({_ru(C3.CRIT_V32['imb_tol'] * 100)} %) это success" if cands
            else f"первый порядок: success {win.get('criteria') or VERSIONS[CURRENT]} на обоих колёсах — нет",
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
            {"id": "etalon_v31",
             "status": (f"сделано по истории с S3 (04.12): {e5['v31']['verdict']}, gate.ok "
                        f"{str(e5['v31']['gate']['ok']).lower()} — венцы "
                        f"{', '.join(_ru(x * 100, 3) for x in e5['rows_imbalance_mean'].values())} % при пороге 1,5 %; "
                        "сошедшийся эталон не прошёл — ошибка критерия -> v3.2"),
             "what": ("шаг 0.5 по v3.1: пары MassFlowIn_k/Out_k каждого венца эталона за 500 итераций <= 1,5 %; ворота "
                      "— criteria_v3.etalon_v31 gate.ok (success, imbalance_rows_le_1p5pct is True, венцов >= "
                      f"{C3.ETALON_MIN_ROWS}); пар нет — not_checked, ворота закрыты")},
            {"id": "criteria_v32", "status": "сделано (criteria_v3.py: CRIT_V32, v32_from_numbers, evaluate_run_v32, etalon_v32)",
             "what": (f"v3.2 = v3.1 с порогом дисбаланса от эталона: {C3.CRIT_V32['imb_tol']:g} = round("
                      f"{C3.V32_FACTOR:g} x {max(e5['rows_imbalance_mean'].values()):g}, {C3.V32_NDIGITS}) — наибольший "
                      "дисбаланс венца сошедшегося эталона x 1,1; заменяет 1,5 % в воротах эталона и в критерии точки L3 "
                      "(решение 04.12 вечер)")},
            {"id": "etalon_v32", "status": ("по числам шага 0.5 оба венца <= порога v3.2 — ворота откроются; подтвердить "
                                            "повтором criteria_v3.py etalon (блок v32) по истории с S3 до пробы"),
             "what": ("шаг 0.5 по v3.2: те же пары венцов, порог v3.2; ворота — criteria_v3.etalon_v32 gate.ok (success, "
                      f"imbalance_rows_le_tol is True, венцов >= {C3.ETALON_MIN_ROWS})")},
            {"id": "probe", "status": "собрано (routes/gtu/funnel/jobs_l3_v3_probe.json)",
             "what": ("проба c06 + v3.2 на 3 колёсах L3 по 8 точкам линии частоты; ворота полного L3 в сборщике — итог "
                      "пробы passed is True на той же постановке (sha256 вердикта) и тех же колёсах")},
            {"id": "muscl_on", "status": "открыто (D35)",
             "what": "второй порядок на базе после первого (STEP3_MUSCL_ON) — до шага 4; без него η L3 — первого "
                     "порядка с оговоркой о смещении"},
            {"id": "mesh_medium", "status": ("не проверено; решение владельца 04.12 — параллельно с полным L3 "
                                             "(jobs_su2_v3_medium.json, запущено из коммита 4a7ac5c, итога нет)"),
             "what": ("сеточная сходимость: coarse против medium на победителе — если дисбаланс погрешность сетки, он "
                      "должен падать со сгущением; это единственная независимая проверка, что дисбаланс колёс — "
                      "погрешность сетки (проба судит по v3.2 с тем же порогом). Пакет medium судит точки по v3.1 "
                      "(код закреплён sha256 коммита запуска). Сборщик --l3-v3 без ссылки на решение владельца "
                      "отказывает")},
            {"id": "threshold_v32", "status": ("принят решением 04.12 вечер по распоряжению владельца принимать "
                                               "рекомендованные варианты; владелец может вернуть"),
             "what": (f"порог дисбаланса v3.2 {_ru(C3.CRIT_V32['imb_tol'] * 100)} % (эталон x 1,1) заменяет 1,5 % "
                      "второго окна (день) для полного L3: проба проверяет только, что он держится на новых колёсах "
                      "(круговая проверка — тот же порог в success); сборщик --l3-v3 без ссылки на решение "
                      "(--decision-threshold) отказывает")}],
        "gates_full_l3": {
            "code": ("make_jobs_l23.py --l3-v3: итог пробы (l3_line.py merge) passed is True; setup_sha256 итога = sha256 "
                     "текущего su2_v3_verdict.json; expected итога = колёса пробы по текущему отбору; у каждого пакета "
                     "sha256 постановки и заданий = текущим"),
            "owner": ("решения владельца до полного L3 (ссылки — флагами --decision-threshold и --decision-mesh-medium, "
                      f"без них отказ): (1) порог дисбаланса v3.2 {_ru(C3.CRIT_V32['imb_tol'] * 100)} % (эталон x 1,1; "
                      "решение 04.12 вечер, заменяет 1,5 %) для полного L3; (2) сетка medium — до или после полного L3 "
                      "(решено 04.12: параллельно)"),
            "before_probe": ("шаг 0.5 по v3.2 (повтор criteria_v3.py etalon по истории с S3: v32.gate.ok) — до запуска "
                             "пробы")},
        "v3_recheck_mismatch": mb["verdict_mismatch"]}


LIMITATIONS = [
    "по сводке прогона, без историй с S3: дисбаланс, размахи и падение — уже посчитанные criteria_v3 числа; расход на "
    "выходе за окно (outflow_stable) в сводке нет — v3.1 по строкам 7edd считает его непроверенным",
    f"порог дисбаланса v3.2 ({_ru(C3.CRIT_V32['imb_tol'] * 100)} %) — наибольший дисбаланс венца сошедшегося эталона Jones x 1,1, по одному эталону "
    "(оценка); числа венцов — выгрузка шага 0.5 по истории с S3 (aws/su2_etalon_v31_*-7edd.json = "
    "criteria_v3.V32_ETALON); ворота v3.2 по истории не перепроверены; проба проверяет только, что порог держится на "
    "новых колёсах; что дисбаланс колёс — "
    "погрешность сетки, не проверено (mesh_medium); порог v3.1 1,5 % был подобран под данные 7edd (выше 1,08 %); пороги "
    "не из документации SU2",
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
    bias = eta_bias(vr, CURRENT)
    win31 = winner(vr, rows, "v31")
    win = winner(vr, rows, CURRENT)
    tm = time_model(rows, win["combo"], CURRENT)
    og = order_groups(vr)
    v31_counts = dict(Counter(x["v31"] for x in vr))
    trans = Counter(f"{x['v3']} -> {x['v31']}" for x in vr)
    return {
        "title": f"Вердикт SU2 v3 (прогон {RUN_ID}): постановка для уровня 3 воронки",
        "date": DATE, "run_id": RUN_ID,
        "status": ("оценка по сводке прогона и итогу шага 0; шаг 0.5 — числа венцов эталона по истории с S3 из выгрузки "
                   "сессии с ключами (aws/su2_etalon_v31_*-7edd.json = criteria_v3.V32_ETALON); прочие истории с S3 не "
                   "перечитывались"),
        "sources": {os.path.relpath(p, HERE): sha256(p) for p in [SRC] + ETALONS + [ETALON05]},
        "code_sha256": {f"{REL}/{os.path.basename(p)}": sha256(p)
                        for p in (os.path.abspath(__file__), C3.__file__)},
        "method": {
            "A_flags": "verdict_v3 и criteria_v3 строк сводки (как записал factorial_su2.merge)",
            "B_numbers": ("сырые числа строк (drops, values_v3): пересчёт v3 из чисел и сверка с флагами; критерии "
                          "v3.1 (criteria_v3.v31_from_numbers); эталон — числа шага 0 против регрессии TestCases"),
            "v31_rule": C3.V31_NOTE, "v32_rule": C3.V32_NOTE, "v33_rule": C3.V33_NOTE},
        "etalon_step0": et,
        "method_a_flags": {"verdicts_v3": d.get("verdicts_v3"), "success_runs": d.get("success_runs"),
                           "repeat": {k: d["repeat"].get(k) for k in ("compared", "matched")}},
        "method_b_numbers": mb,
        "v31": {"thresholds": {k: C3.CRIT_V31[k] for k in ("imb_tol", "m_out_range_rel_max", "su2_floor_log10",
                                                           "su2_floor_tol")},
                "counts": dict(sorted(v31_counts.items())), "transitions_v3_to_v31": dict(sorted(trans.items())),
                "what_changed": what_changed(rows),
                "by_combo": by_combo(vr, rows)},
        "v32": v32_block(vr, rows, et, win31, win),
        "v33": v33_block(rows),
        "order_groups": og,
        "imbalance_evidence": imbalance_evidence(vr, CURRENT),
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
    print(f"[verdict] v3.1: {doc['v31']['counts']}; v3.2 (порог {doc['v32']['thresholds']['imb_tol']:g}): "
          f"{doc['v32']['counts']}, success при порогах {doc['v32']['by_threshold']['success']}; v3.3: "
          f"{doc['v33']['transitions_v32_to_v33']}, кандидатов по сводке {doc['v33']['candidates_from_summary']}; "
          f"победитель {doc['winner']['combo']} ({doc['winner']['criteria']}); полный L3: "
          f"{doc['fitness']['full_l3']}, проба: {doc['fitness']['probe']}; сверка v3 из чисел — расхождений "
          f"{doc['method_b_numbers']['verdict_mismatch']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
