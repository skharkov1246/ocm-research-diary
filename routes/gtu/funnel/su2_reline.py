#!/usr/bin/env python3
"""Перепривязка рабочей точки колёс L3 к линии SU2 (без AWS и без решателя): точки пробы 6fe6 и плотной сетки 2942 по
колесу сводятся в одну линию, расход колеса — как у l3_line.py (point_record: ṁ канала x число каналов 360/угол
периодичности x сторон), вердикт каждой точки — по всем записанным версиям критериев (v3.2 — ворота, v3.3 — рядом).

По колесу: здоровая ветвь — точки success или established по v3.2, не сорванные, не недосчитанные, с записью и левее
первой сорванной точки (здоровые точки правее первой сорванной в ветвь не входят и перечислены отдельно); последняя
здоровая точка ветви и первая сорванная — граница срыва; точки без записи (вердикт error или пуст, расход не записан,
исключена вручную) — invalid, досчитанные, но не разрешившиеся (diverged / not_base, расход NaN, не установилась при
потолке итераций) — unresolved: не здоровы и не сорваны. На ветви (оценка, интерполяция):
  - перепривязанная точка — ṁ, η, pfrac при расчётной π одномерной модели, линейно по π между соседними точками ветви
    (через сорванную точку не интерполируем); разброс интерполяции — хорда против парабол через соседнюю точку ветви;
  - точка 1D на линии SU2 — π и η при ṁ 1D, линейно по расходу (формула l3_line.line_summary, design, на ветви
    success + established; у l3_line ветвь — только success, по ней у r01 и r25 значения нет);
  - точка на дроссельной линии 1D — пересечение ветви с π/ṁ = π_1D/ṁ_1D (турбина остаётся по 1D);
оценка снизу запаса по срыву (π/ṁ последней здоровой) / (π/ṁ рабочей точки) − 1 — у перепривязанной точки, у точки 1D
на линии SU2 (формула l3_line.line_summary на ветви success + established; нет, если ṁ 1D вне ветви) и вдоль
дроссельной линии 1D (π и ṁ одномерной модели);
запас до запирания (наибольший расход ветви); флаг design_pr_reached (наибольшая π здоровых точек >= π 1D) и
design_pr_reached_below_collapse (то же на ветви до срыва); вердикт и предложение по колесу — с тем, что из него применено.

С --medium (итог l3_line_medium.py merge) — те же числа на сетке medium и решение по правилу MEDIUM_RULE: годность итога
merge — по колесу (проблема колеса или общая — merge_invalid этого колеса; справочное r14 не блокирует r01; точка с записью
v3.2, но без расхода — NaN расходящегося расчёта — не проблема колеса, а не разрешившаяся точка; точку без записи можно
снять с колеса вручную — --exclude-point); отмена перепривязки — только при аэродинамическом признаке срыва (π 1D ниже
срыва или запас у рабочей точки medium ниже SM_MIN при рассчитанной сорванной точке рядом) на монотонной линии, без него
— incomplete (немонотонная линия — non_monotone; не разрешившиеся точки — unresolved, отдельно от recompute);
confirmed — π 1D на ветви medium, перепривязанный расход и общие точки в допуске, граница срыва medium не левее coarse
больше чем на шаг линии medium, запас по последней здоровой medium >= SM_MIN (offdesign_l1.SM_MIN; сдвиг на шаг —
последняя здоровая coarse на medium сорвана — edge_shifted_one_step; она на medium не оценена — edge_not_rated_at, решение
по оценке снизу). --exclude-point — только для точки, которую итог merge показывает без записи v3.2, с ненулевым кодом
или называет в проблеме; иначе отказ, код 2. Вывод — строгий JSON: не конечные числа — null и пометка non_finite.

  python3 routes/gtu/funnel/su2_reline.py                       # пишет aws/l3_v3/su2_reline_KV-3.json
  python3 routes/gtu/funnel/su2_reline.py --check               # файл совпадает с пересчётом
  python3 routes/gtu/funnel/su2_reline.py --medium <merge.json> --out <файл> [--exclude-point r01_j131_c1:p113 ...]

Числа — оценка модели: RANS одного канала, первый порядок (η занижен), без зазора (η завышен), сетка coarse.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SU2 = os.path.join(ROOT, "routes", "gtu", "platform", "su2")
if SU2 not in sys.path:
    sys.path.insert(0, SU2)
sys.dont_write_bytecode = True
import l3_line as L3  # noqa: E402

L3V3 = "routes/gtu/funnel/aws/l3_v3"
PROBE2 = f"{L3V3}/l3_v3_probe2_results.json"
MIDGRID = f"{L3V3}/su2_midgrid_6fe6_reverdict.json"
CASES = f"{L3V3}/l3_cases_KV-3_m3900_choke.json"
FLOW_BOUND = f"{L3V3}/l3_v3_probe2_flow_bound.json"
MIDPOINTS_JOBS = "routes/gtu/market/su2_midpoints_jobs.json"
SETUP = "routes/gtu/platform/su2/su2_v3_verdict.json"
MEDIUM_JOBS = f"{L3V3}/jobs_su2_medium_stall_6fe6.json"    # только --medium: оценка узлов сетки medium по колесу
OUT = os.path.join(HERE, "aws", "l3_v3", "su2_reline_KV-3.json")
DATE = "2026-12-10"

WHEELS = ("r01_j131_c1", "r25_j1018_c1", "r14_j422_c2")
ROLE = {"r01_j131_c1": "колесо пробы: 1D-расход ниже здоровой ветви SU2 (проба не пройдена, design_inside_line)",
        "r25_j1018_c1": "колесо пробы: success v3.2 нет, срыв сразу за расчётным расходом",
        "r14_j422_c2": "справочно: вторая ступень, проба по v3.2 пройдена"}
HEALTHY = ("success", "established")     # вердикты здоровой точки (по v3.2 — версии ворот)
GATE_VERSION = L3.CRITERIA_VERSION        # v3.2
ALONG_VERSION = L3.CRITERIA_ALONGSIDE     # v3.3
COLLAPSE_FRAC = 0.5    # срыв: ṁ колеса < 0,5 x ṁ 1D (принято здесь; у сорванных точек 6fe6/2942 — 0,1–27 %, у прочих
#                        от 94 % (r14 p110): порог в разрыве, и от его выбора в 0,3–0,9 ничего не меняется — тест)
STATES = ("healthy", "not_healthy", "collapsed", "unfinished", "invalid", "unresolved")
INVALID_VERDICTS = ("error",)                    # нет записи (сбой записи): повтор задачи; о срыве не говорит
UNRESOLVED_VERDICTS = ("not_base", "diverged")   # досчитана, но не разрешилась: база не начата, NaN; о срыве не говорит
NOT_RATED = ("not_healthy", "unfinished", "invalid", "unresolved")   # не здоровы и не сорваны: о границе не говорят
EPS = 1e-9
SM_MIN_SRC = "routes/gtu/funnel/offdesign_l1.py"     # SM_MIN — требуемый запас по помпажу проекта (читается без импорта)
SM_MIN_L3 = ("make_jobs_l23.py, критерии L3: «SU2 medium: запас по помпажу по линии частоты >= 10 % (граница — последняя "
             "устойчивая точка)» — то есть оценка снизу по последней здоровой точке, как surge_margin_lower_bound")
MEDIUM_REQUIRED = ("r01_j131_c1",)   # обязательное колесо задания medium (r14 — справочно: его сбой не блокирует r01)


def _sm_min_from_source() -> float:
    """SM_MIN из offdesign_l1.py — разбором файла (импорт тянет модель уровня 1)."""
    tree = ast.parse(open(os.path.join(ROOT, SM_MIN_SRC), encoding="utf-8").read())
    for n in tree.body:
        if isinstance(n, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "SM_MIN" for t in n.targets):
            return float(ast.literal_eval(n.value))
    raise SystemExit(f"{SM_MIN_SRC}: нет SM_MIN")


SM_MIN = _sm_min_from_source()   # 0,10
# Правило решения по сетке medium (принято до счёта medium, уточнено 10.12.2026 до итога прогона; решение — medium_compare):
MEDIUM_RULE = {
    "flow_tol": 0.01, "min_shared": 2, "sm_min": SM_MIN,
    "order": ["merge_invalid — итог merge для колеса не годен (medium_validity: проблема этого колеса или общая — снимок, "
              "несогласованный итог; колеса нет; у merge проблема — и пакет без части точек, ненулевой код точки или "
              "задачи, точка без записи v3.2, итог не последней попытки): решения по колесу нет; проблема другого колеса "
              "(например, справочного r14) колесо не блокирует; точку без записи можно снять вручную (exclude_point)",
              "reline_cancelled — только на монотонной линии medium (здоровых точек правее первой сорванной нет): (а) на "
              "ветви medium до срыва π 1D не достигнута, и следующая за последней здоровой рассчитанная точка сорвана "
              "(между ними нет недосчитанных, без записи, не разрешившихся и не установившихся точек); (б) π 1D на ветви "
              "достигнута, граница срыва определена, но запас у рабочей точки medium (оценка снизу по последней здоровой "
              "medium, как критерий L3) меньше sm_min, и следующая за последней здоровой рассчитанная точка сорвана: "
              "колесо — исключить или перепроектировать, как r25",
              "incomplete — признака срыва нет или он не однозначен, а решения без досчёта нет: (а) π 1D на ветви не "
              "достигнута, но правее последней здоровой точки (до первой сорванной или до конца линии) есть не оценённые "
              "точки, или линия кончилась раньше π 1D без сорванных точек; (б) граница срыва medium не определена "
              "(stall_edge_check undetermined); (в) запас у рабочей точки medium меньше sm_min, но между последней "
              "здоровой и первой сорванной есть не оценённые точки или сорванных нет; (г) линия немонотонна (non_monotone) "
              "и без этого было бы reline_cancelled. recompute — точки, которые досчитать (recompute_how — как), "
              "unresolved — не разрешившиеся точки (повтор того же задания побитно даёт тот же исход): решение кончается "
              "на incomplete со списком, пересчёт — новым заданием с большим потолком итераций; перепривязка coarse до "
              "этого не меняется",
              "not_bracketed — π 1D на ветви до срыва достигнута, но снизу её не охватывает здоровая точка (например, "
              "p100 на medium не здорова): решения нет, досчитать точку левее",
              "reline_to_medium (граница сдвинулась) — граница срыва medium левее coarse больше чем на шаг линии medium "
              "(stall_edge_check moved), а запас у рабочей точки medium не меньше sm_min: перепривязка по medium с меньшим "
              "запасом (edge_moved)",
              "confirmed — граница срыва medium не левее coarse больше чем на шаг (stall_edge_check ok; сдвиг ровно на шаг "
              "— edge_shifted_one_step, последняя здоровая coarse на medium сорвана — допустим только потому, что запас "
              "считается по последней здоровой medium), запас у рабочей точки medium >= sm_min, перепривязанный расход "
              "medium отличается от coarse не больше flow_tol, общих здоровых точек coarse и medium (без интерполяции) не "
              "меньше min_shared, у каждой |Δṁ| <= flow_tol и |Δπ| <= pr_tol: перепривязка подтверждена сеткой (без сдвига "
              "границы — и линия coarse; последняя здоровая coarse на medium не оценена — edge_not_rated_at — "
              "перепривязка подтверждена по оценке снизу запаса, граница срыва medium не уточнена)",
              "reline_to_medium — иначе: линия зависит от сетки, рабочая точка — по medium"],
    "operating_point": ("в случаях confirmed и reline_to_medium рабочая точка — ṁ, η, pfrac при π 1D на ветви medium "
                        "(оценка, интерполяция)"),
    "pr_tol": ("flow_tol x ṁ перепривязки coarse / (π 1D x наибольший |dṁ/dπ| ветви coarse на отрезке перепривязки и "
               "соседних): сдвиг π, который при этом наклоне сдвигает ṁ при π 1D на flow_tol (оценка)"),
    "stall_edge": ("граница срыва — первая сорванная точка; здоровые точки правее неё в ветвь не входят (запас — по "
                   "последней здоровой левее неё); сорванных точек на линии нет — граница не левее последней здоровой "
                   "точки (если правее неё есть неоценённые точки — граница там не определена), запас — оценка снизу по "
                   "последней здоровой"),
    "stall_edge_check": ("граница срыва medium против coarse: q — ближайшая точка линии medium левее последней здоровой "
                         "точки coarse (шаг линии medium; у r01 — p113 при последней здоровой coarse p114, у r14 — p100 при "
                         "p110); ok — последняя здоровая medium не левее q (граница сдвинулась влево не больше чем на шаг: "
                         "сорванной на medium может оказаться только сама последняя здоровая coarse); moved — первая "
                         "сорванная medium не правее q (граница левее coarse больше чем на шаг); иначе undetermined — точки "
                         "между последней здоровой и первой сорванной medium не оценены (not_rated). Сдвиг на шаг (ok, "
                         "последняя здоровая medium левее последней здоровой coarse, а та на medium сорвана — "
                         "edge_shifted_one_step) допустим только при запасе у рабочей точки medium по последней здоровой "
                         "medium >= sm_min; иначе reline_cancelled (следующая рассчитанная точка сорвана) или incomplete "
                         "(между ними не оценённые точки). Если последняя здоровая coarse на medium не оценена (недосчитана, "
                         "без записи, не разрешилась, не установилась) или её нет на линии — сдвига не видно (ok, "
                         "edge_not_rated_at, edge_shifted_one_step нет): граница срыва medium между последней здоровой medium "
                         "и первой сорванной не уточнена, решение — по оценке снизу запаса по последней здоровой medium: "
                         ">= sm_min — confirmed без досчёта; ниже — incomplete с этой точкой в recompute или unresolved "
                         "(reline_cancelled — только если её нет на линии, а следующая рассчитанная точка сорвана). Точка, "
                         "здоровая на ветви coarse и сорванная на medium, — расхождение (coarse_healthy_medium_collapsed), а "
                         "не выпавшая из сравнения точка. В решении названа точка, по которой считан запас (sm_bounded_by)"),
    "sm_min_rule": (f"запас у рабочей точки medium — (π/ṁ последней здоровой medium) / (π/ṁ перепривязанной medium) − 1 "
                    f"(оценка снизу) >= sm_min = SM_MIN {SM_MIN_SRC} ({SM_MIN:g}); {SM_MIN_L3}"),
    "unfinished": ("точка остановлена сроком (stopped_by_time) или established при итерациях меньше потолка без "
                   "останова по потолку — недосчитана: не здорова и не сорвана, в ветвь и границу не входит; в решении — "
                   "recompute (повтор с большим сроком SU2)"),
    "invalid": ("у точки нет записи: вердикт v3.2 error или пуст, расход не записан (None) или точка исключена вручную "
                "(exclude_point: по итогу merge — без записи v3.2, с ненулевым кодом или названа проблемой merge) — сбой "
                "записи, а не исход расчёта: не здорова и не сорвана, в ветвь и границу не входит; в решении — recompute "
                "(повтор задачи)"),
    "unresolved": ("досчитанная точка, которая не разрешилась: вердикт v3.2 diverged (NaN) или not_base (база не начата), "
                   "запись есть, а расход не конечен (NaN расходящегося SU2), или вердикт не здоровый (reached_base) при "
                   "потолке итераций (iter_cap_hit или итераций >= потолка) при целом потоке. Повтор того же задания "
                   "побитно даёт тот же исход (criteria_v3: повторы на одном типе машины — побитно), поэтому в решении она "
                   "не в recompute, а в unresolved: решение кончается на incomplete со списком (terminal, если других "
                   "не оценённых точек нет); пересчёт — новым заданием с большим потолком итераций (у разошедшейся — и с "
                   "другим разгоном). У merge точка без расхода — проблема; su2_reline снимает её с колеса, если запись "
                   "v3.2 у точки есть (вердикт не error и не пуст)"),
    "non_monotone": ("линия medium немонотонна — здоровые точки есть правее первой сорванной (сорванная между здоровыми): "
                     "каждая точка medium разгоняется с нуля, и сорванная точка между здоровыми говорит о зависимости от "
                     "пути разгона, а не о монотонной границе срыва. Такая линия никогда не даёт reline_cancelled: там, где "
                     "оно было бы, — incomplete с non_monotone, recompute — сорванные точки левее последней здоровой (новым "
                     "заданием с другим стартом: повтор того же задания побитно даёт тот же исход). Остальные решения "
                     "считаются по первой сорванной (консервативно: граница не правее неё) и помечены non_monotone"),
    "exclude_point": ("ручной путь для точки без записи v3.2 (вердикт error) или с ненулевым кодом: su2_reline.py --medium "
                      "... --exclude-point <колесо>:<метка> снимает точку с колеса (invalid, «исключена вручную») и "
                      "снимает проблемы merge, которые объясняются только ею: точка без записи v3.2 или расхода, ненулевой "
                      "код точки, пакет записал меньше точек (не хватает только исключённых), нет точки; код и статус "
                      "задачи — только если последняя строка _stdout.log задачи (отказ проверки итога на машине) называет "
                      "только исключённые точки. Остальные проблемы колеса — merge_invalid, как без исключения. Исключить "
                      "можно только точку, которая по итогу merge такая: вердикт v3.2 error или пуст, ненулевой код точки "
                      "в пакете или её называет проблема merge этого колеса (точки без записи v3.2 или расхода, ненулевые "
                      "коды, нет точек, пакет записал меньше точек — не хватает её); основание — exclude_basis. Иначе "
                      "(запись v3.2 и код 0, проблемы merge её не называют; точки нет ни в итоге, ни в проблемах) — отказ: "
                      "код 2, итог не пишется — записанную точку (например, сорванную) вручную не снимают"),
    "why": ("8bd7 (coarse -> medium, π 0,75): расход канала при том же давлении −0,01…−0,06 %, π +0,8…+2,2 %. Рабочая "
            "точка при π 1D сдвигается от сетки через сдвиг π x наклон ветви: у r01 наклон |dṁ/dπ| 0,92 (p100–p110) … "
            "2,68 (p110–p112) кг/с на единицу π, сдвиг π на 2,2 % — это +0,3…+1,0 % расхода (оценка). Поэтому сетки "
            "сравниваются в общих точках без интерполяции: ṁ — с допуском 1 % (втрое меньше отклонения перепривязки "
            "r01 от 1D, +3,3 %), π — с допуском pr_tol (у r01 ≈ 2,2 %); перепривязанный расход medium — тоже в пределах "
            "1 % от coarse (хорда p100–p110 на вогнутой ветви ṁ(π) занижает ṁ coarse на 0,2–0,6 % — interp_spread — это "
            "часть допуска). Задание medium ставилось ради границы срыва: её сдвиг влево сокращает запас, поэтому "
            "граница и запас (SM_MIN, по последней здоровой medium) — условия confirmed. У r01 сдвиг на шаг (p114 "
            "сорвана на medium, p113 здорова) проходит, только если π medium у границы выше coarse больше чем на ≈ 0,6 % "
            "(оценка по FIXTURE: π сдвинута равномерно, p113 — середина p112–p114 coarse; при π как на coarse запас по "
            "p113 — 9,3 %); у 8bd7 π на medium выше на 0,8–2,2 %. Отмена перепривязки — самое сильное решение, поэтому "
            "только по признаку срыва на монотонной линии: недосчитанная точка (например, сетка medium крупнее оценки и "
            "SU2 упёрся в срок) о срыве не говорит, а сорванная точка между здоровыми — признак зависимости от разгона.")}


def _p(rel: str) -> str:
    return os.path.join(ROOT, rel)


def _fin(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def sha256(rel: str) -> str:
    return hashlib.sha256(open(_p(rel), "rb").read()).hexdigest()


def load(rel: str) -> dict:
    return json.load(open(_p(rel), encoding="utf-8"))


def m_wheel_l3(st: dict, m_in: float | None) -> dict:
    """ṁ колеса ровно как l3_line.point_record: угол периодичности сетки — 360/z (impeller.py: angle_deg = 360/Z), у
    двустороннего колеса — две стороны. Возвращает m_wheel, n_passages, sides."""
    a = st["args"]
    mj = {"d1": {"double_sided": bool(a.get("double_sided")), "m": a.get("m"), "PR": a.get("pr")},
          "su2": {"periodic": {"angle_deg": 360.0 / int(a["z"])}}}
    rec = L3.point_record("", st["id"], 0.0, mj, None, {"values": {"m_in_last": m_in}}, None)
    return {"m_wheel": rec["m_wheel"], "n_passages": rec["n_passages"], "sides": rec["sides"]}


def probe2_points(doc: dict, wheel: str) -> list:
    """Точки пробы 6fe6 колеса (l3_v3_probe2_results.json): ṁ колеса — как записал l3_line на машине (ṁ канала в итог не
    попал); v3.3 по истории 6fe6 не пересчитана — None."""
    w = doc["wheels"][wheel]
    out = []
    for r in w["line"]["line"]:
        out.append({"label": L3.point_label(r["pfrac"]), "pfrac": r["pfrac"], "p_out_Pa": r["p_out_Pa"],
                    "p_out_source": "записано в точке", "run": "6fe6", "m_in_passage": None, "m_wheel": r["m_wheel"],
                    "m_wheel_source": "l3_line.point_record на машине (l3_v3_probe2_results.json)",
                    "m_frac_1d": r["m_frac_1d"], "pr_tt": r["pr_tt"], "eta_tt": r["eta_tt"],
                    "imbalance_mean": r["imbalance_mean"], "iters_total": r["iters_total"],
                    "verdicts": {r["criteria_version"]: r["verdict"], ALONG_VERSION: None}})
    return out


def midgrid_points(doc: dict, wheel: str, st: dict, p_ref: float | None) -> list:
    """Точки плотной сетки 2942 (su2_midgrid_6fe6_reverdict.json): ṁ колеса — m_wheel_l3 по ṁ канала m_in_last; давление
    выхода — pfrac x давление точки p100 пробы 6fe6 (у точки стратегия p_base = pfrac x оценка давления; в итоге
    перевердикта его нет)."""
    pts = (((doc.get("runs") or {}).get("mid") or {}).get("wheels") or {}).get(wheel) or {}
    out = []
    for lab, r in sorted(pts.items()):
        v = r.get("values") or {}
        pf = int(lab[1:]) / 100.0
        mw = m_wheel_l3(st, v.get("m_in_last"))
        m1d = float(st["args"]["m"])
        out.append({"label": lab, "pfrac": pf, "p_out_Pa": (pf * p_ref) if _fin(p_ref) else None,
                    "p_out_source": "pfrac x p_out p100 пробы 6fe6", "run": "2942", "m_in_passage": v.get("m_in_last"),
                    "m_wheel": mw["m_wheel"], "m_wheel_source": "m_in_last x n_passages x sides (как l3_line.point_record)",
                    "m_frac_1d": (mw["m_wheel"] / m1d) if _fin(mw["m_wheel"]) else None,
                    "pr_tt": v.get("pr_last"), "eta_tt": v.get("eta_last"), "imbalance_mean": v.get("imbalance_mean"),
                    "iters_total": None, "verdicts": {GATE_VERSION: r.get("verdict_v32"), ALONG_VERSION: r.get("verdict_v33")}})
    return out


def unfinished(pt: dict, iter_cap: int | None) -> str | None:
    """Почему точка недосчитана (None — досчитана): остановлена сроком, или established при итерациях меньше потолка без
    останова по потолку (останов раньше потолка — только по успеху)."""
    if pt.get("stopped_by_time") is True:
        return "stopped_by_time"
    it = pt.get("iters_total")
    if (iter_cap and _fin(it) and it < iter_cap and pt["verdicts"].get(GATE_VERSION) == "established"
            and not pt.get("iter_cap_hit")):
        return f"established при {int(it)} итерациях < потолка {iter_cap} без останова по потолку"
    return None


def invalid(pt: dict) -> str | None:
    """Почему у точки нет записи (None — запись есть): точка исключена вручную (--exclude-point), вердикт версии ворот не
    записан или error, либо расход колеса не записан (None). Сбой записи, а не исход расчёта (повтор задачи); о срыве не
    говорит — не collapsed."""
    if pt.get("excluded"):
        return pt["excluded"]
    v = pt["verdicts"].get(GATE_VERSION)
    if v is None or v in INVALID_VERDICTS:
        return f"вердикт {GATE_VERSION} {v!r}"
    if pt.get("m_wheel") is None:
        return "расход колеса не записан"
    return None


def unresolved_record(pt: dict) -> str | None:
    """Почему досчитанная точка с записью не разрешилась по самой записи (None — нет): вердикт версии ворот diverged (NaN)
    или not_base (база не начата), либо расход записан, но не конечен (NaN расходящегося SU2). Не разрешившаяся точка при
    потолке итераций (поток цел) — в classify. Повтор той же постановки даёт тот же исход побитно (criteria_v3)."""
    v = pt["verdicts"].get(GATE_VERSION)
    if v in UNRESOLVED_VERDICTS:
        return (f"вердикт {GATE_VERSION} {v!r} ("
                + ("NaN: расчёт разошёлся" if v == "diverged" else "база не начата: остановлен на разгоне") + ")")
    if not _fin(pt.get("m_wheel")):
        return f"вердикт {GATE_VERSION} {v!r}, расход не конечен ({pt.get('m_wheel')!r}: NaN расходящегося SU2)"
    return None


def at_iter_cap(pt: dict, iter_cap: int | None) -> bool:
    """Точка дошла до потолка итераций: iter_cap_hit или итераций не меньше потолка."""
    it = pt.get("iters_total")
    return pt.get("iter_cap_hit") is True or bool(iter_cap and _fin(it) and it >= iter_cap)


def classify(pt: dict, m1d: float, collapse_frac: float = COLLAPSE_FRAC, iter_cap: int | None = None) -> str:
    """unfinished — недосчитана (unfinished()); invalid — нет записи (invalid()); unresolved — досчитана, но не
    разрешилась (unresolved_record(): diverged, not_base, расход NaN); collapsed — ṁ колеса < collapse_frac x ṁ 1D;
    healthy — не сорвана и вердикт версии ворот success/established; не здоровая при потолке итераций (поток цел) —
    unresolved; иначе not_healthy (поток цел, но точка не установилась, потолок не известен или не достигнут)."""
    if unfinished(pt, iter_cap):
        return "unfinished"
    if invalid(pt):
        return "invalid"
    if unresolved_record(pt):
        return "unresolved"
    if pt["m_wheel"] < collapse_frac * m1d:
        return "collapsed"
    if pt["verdicts"].get(GATE_VERSION) in HEALTHY:
        return "healthy"
    return "unresolved" if at_iter_cap(pt, iter_cap) else "not_healthy"


def unresolved_why(pt: dict, iter_cap: int | None) -> str:
    """Почему точка unresolved — словами."""
    why = unresolved_record(pt)
    if why:
        return why
    it = pt.get("iters_total")
    return (f"вердикт {GATE_VERSION} {pt['verdicts'].get(GATE_VERSION)!r} при потолке итераций ("
            f"{int(it) if _fin(it) else '—'} из {iter_cap if iter_cap else '—'}"
            + (", iter_cap_hit" if pt.get("iter_cap_hit") is True else "") + "): поток цел, точка не установилась")


def _segments(branch: list, barriers=()):
    """Соседние по давлению точки ветви; пара, между которыми лежит барьер (pfrac сорванной точки), пропускается."""
    hs = sorted(branch, key=lambda r: r["pfrac"])
    for a, b in zip(hs, hs[1:]):
        if not any(a["pfrac"] < x < b["pfrac"] for x in barriers):
            yield a, b


def _lin_point(a: dict, b: dict, t: float) -> dict:
    def lin(k):
        return a[k] + t * (b[k] - a[k]) if _fin(a.get(k)) and _fin(b.get(k)) else None
    return {"pr_tt": lin("pr_tt"), "m_wheel": lin("m_wheel"), "eta_tt": lin("eta_tt"), "pfrac": lin("pfrac"),
            "p_out_Pa": lin("p_out_Pa"), "between": [a["label"], b["label"]], "t": t}


def interp_at_pr(pr: float, branch: list, barriers=()) -> dict | None:
    """ṁ, η и pfrac при π = pr: линейно по π между соседними по давлению точками ветви, π которых охватывает pr; через
    сорванную точку (barriers — их pfrac) не интерполируем; вне ветви — None (экстраполяции нет)."""
    for a, b in _segments(branch, barriers):
        if a["pr_tt"] != b["pr_tt"] and min(a["pr_tt"], b["pr_tt"]) <= pr <= max(a["pr_tt"], b["pr_tt"]):
            r = _lin_point(a, b, (pr - a["pr_tt"]) / (b["pr_tt"] - a["pr_tt"]))
            r.update(pr_tt=pr, basis="оценка, интерполяция (линейно по π между соседними точками здоровой ветви)")
            return r
    return None


def interp_on_throttle(k: float, branch: list, barriers=()) -> dict | None:
    """Пересечение ветви (отрезки между соседними точками, линейно) с дроссельной линией π/ṁ = k: первая по давлению
    точка; нет пересечения — None."""
    for a, b in _segments(branch, barriers):
        dpr, dm = b["pr_tt"] - a["pr_tt"], b["m_wheel"] - a["m_wheel"]
        den = dpr - k * dm
        if den == 0:
            continue
        t = (k * a["m_wheel"] - a["pr_tt"]) / den
        if 0.0 <= t <= 1.0:
            r = _lin_point(a, b, t)
            r.update(pr_over_m=k, basis="оценка, интерполяция (пересечение отрезка ветви с π/ṁ = const)")
            return r
    return None


def _quad(x: float, pts: list) -> float:
    """Парабола Лагранжа через три точки (x, y) в x."""
    s = 0.0
    for i, (xi, yi) in enumerate(pts):
        w = 1.0
        for j, (xj, _) in enumerate(pts):
            if j != i:
                w *= (x - xj) / (xi - xj)
        s += yi * w
    return s


def interp_spread(rl: dict, branch: list) -> dict:
    """Разброс интерполяции ṁ при π перепривязки: хорда (rl) против парабол ṁ(π) через отрезок и соседнюю точку ветви
    слева и справа; и наибольший |dṁ/dπ| на отрезке и соседних отрезках ветви (для допуска π правила medium)."""
    hs = sorted(branch, key=lambda r: r["pfrac"])
    lab = [r["label"] for r in hs]
    i, j = lab.index(rl["between"][0]), lab.index(rl["between"][1])
    quads, slopes = {}, []
    for tri in ((i - 1, i, j), (i, j, j + 1)):
        if min(tri) >= 0 and max(tri) < len(hs):
            pts = [(hs[k]["pr_tt"], hs[k]["m_wheel"]) for k in tri]
            if len({x for x, _ in pts}) == 3:
                quads["/".join(hs[k]["label"] for k in tri)] = _quad(rl["pr_tt"], pts)
    for a, b in ((i - 1, i), (i, j), (j, j + 1)):
        if a >= 0 and b < len(hs) and hs[b]["pr_tt"] != hs[a]["pr_tt"]:
            slopes.append({"between": [hs[a]["label"], hs[b]["label"]],
                           "dm_dpr": (hs[b]["m_wheel"] - hs[a]["m_wheel"]) / (hs[b]["pr_tt"] - hs[a]["pr_tt"])})
    vals = [rl["m_wheel"]] + list(quads.values())
    return {"linear": rl["m_wheel"], "quadratic": quads, "m_min": min(vals), "m_max": max(vals),
            "rel_to_linear_pct": [(min(vals) / rl["m_wheel"] - 1) * 100, (max(vals) / rl["m_wheel"] - 1) * 100],
            "slopes": slopes, "dm_dpr_abs_max": max((abs(x["dm_dpr"]) for x in slopes), default=None),
            "basis": "оценка: хорда против парабол через соседнюю точку ветви; наклоны — по точкам ветви"}


def pr_tol(rl: dict, flow_tol: float) -> float | None:
    """Допуск π правила medium: сдвиг π, который при наибольшем |dṁ/dπ| ветви у перепривязанной точки сдвигает ṁ при π 1D
    на flow_tol: flow_tol x ṁ / (π x |dṁ/dπ|) — оценка."""
    s = (rl.get("interp_spread") or {}).get("dm_dpr_abs_max")
    return flow_tol * rl["m_wheel"] / (rl["pr_tt"] * s) if _fin(s) and s > 0 else None


def surge_lb(ls: dict, pr_d: float, m_d: float) -> float | None:
    """l3_line.line_summary: surge_margin_lower_bound = (π_ls/ṁ_ls) / (π_d/ṁ_d) − 1."""
    if not all(_fin(x) for x in (ls.get("pr_tt"), ls.get("m_wheel"), pr_d, m_d)) or ls["m_wheel"] <= 0 or m_d <= 0:
        return None
    return (ls["pr_tt"] / ls["m_wheel"]) / (pr_d / m_d) - 1.0


def edge_estimate(branch: list, fc: dict | None) -> dict | None:
    """π и ṁ у края здоровой ветви: линейная экстраполяция по pfrac двух последних точек ветви до pfrac первой сорванной
    (оценка, экстраполяция: срыв не правее первой сорванной точки, ветвь до неё — тем же наклоном). Нет сорванной или
    меньше двух точек ветви — None."""
    hs = sorted(branch, key=lambda r: r["pfrac"])
    if fc is None or len(hs) < 2 or hs[-1]["pfrac"] == hs[-2]["pfrac"]:
        return None
    a, b = hs[-2], hs[-1]
    r = _lin_point(a, b, (fc["pfrac"] - a["pfrac"]) / (b["pfrac"] - a["pfrac"]))
    return {"pr_tt": r["pr_tt"], "m_wheel": r["m_wheel"], "pfrac": r["pfrac"], "from": r["between"], "to": fc["label"],
            "basis": (f"оценка, экстраполяция: π и ṁ линейно по pfrac {a['label']}–{b['label']} до первой сорванной "
                      f"{fc['label']} (срыв не правее неё); не оценка снизу и не строгая граница сверху")}


def edge_estimate_quadratic(branch: list, fc: dict | None) -> dict | None:
    """То же, что edge_estimate, но парабола Лагранжа по pfrac через три последние точки ветви (второй способ
    экстраполяции: наклон ветви у края растёт); меньше трёх точек ветви или нет сорванной — None."""
    hs = sorted(branch, key=lambda r: r["pfrac"])
    if fc is None or len(hs) < 3 or len({r["pfrac"] for r in hs[-3:]}) < 3:
        return None
    tri, x = hs[-3:], fc["pfrac"]
    pr, m = (_quad(x, [(r["pfrac"], r[k]) for r in tri]) for k in ("pr_tt", "m_wheel"))
    lab = "/".join(r["label"] for r in tri)
    return {"pr_tt": pr, "m_wheel": m, "pfrac": x, "from": [r["label"] for r in tri], "to": fc["label"],
            "basis": (f"оценка, экстраполяция: π и ṁ параболой по pfrac через {lab} до первой сорванной {fc['label']}; "
                      "не оценка снизу и не строгая граница сверху")}


def _meets(v) -> bool | None:
    return (v >= SM_MIN) if _fin(v) else None


def analyze_wheel(st: dict, points: list, collapse_frac: float = COLLAPSE_FRAC, iter_cap: int | None = None) -> dict:
    """Числа колеса по сведённым точкам (см. шапку модуля)."""
    a, ml = st["args"], st.get("meanline") or {}
    m1d, pr1d = float(a["m"]), float(ml.get("PRs", a["pr"]))
    pts = sorted(points, key=lambda r: (r["pfrac"], r["run"]))
    labels = [r["label"] for r in pts]
    for r in pts:
        r["state"] = classify(r, m1d, collapse_frac, iter_cap)
        why = unfinished(r, iter_cap)
        if why:
            r["unfinished"] = why
        elif r["state"] == "invalid":
            r["invalid"] = invalid(r)
        elif r["state"] == "unresolved":
            r["unresolved"] = unresolved_why(r, iter_cap)
    healthy = [r for r in pts if r["state"] == "healthy"]
    collapsed = [r for r in pts if r["state"] == "collapsed"]
    fc = min(collapsed, key=lambda r: r["pfrac"]) if collapsed else None
    branch = [r for r in healthy if fc is None or r["pfrac"] < fc["pfrac"]]
    barriers = [r["pfrac"] for r in collapsed]
    ls = max(branch, key=lambda r: r["pfrac"]) if branch else None
    out = {"design_1d": {"m_kg_s": m1d, "pr_tt": pr1d, "eta_p": ml.get("eta_p"),
                         "source": f"{CASES}: args.m, meanline.PRs (= args.pr: {abs(pr1d - float(a['pr'])) < 1e-12})"},
           "points": pts, "duplicate_labels": sorted({x for x in labels if labels.count(x) > 1}),
           "counts": {s: sum(1 for r in pts if r["state"] == s) for s in STATES},
           "unfinished": {r["label"]: r["unfinished"] for r in pts if r.get("unfinished")},
           "invalid": {r["label"]: r["invalid"] for r in pts if r.get("invalid")},
           "unresolved": {r["label"]: r["unresolved"] for r in pts if r.get("unresolved")}}
    keep = ("label", "pfrac", "p_out_Pa", "run", "m_wheel", "pr_tt", "eta_tt", "verdicts")
    out["last_healthy"] = {k: ls[k] for k in keep} if ls else None
    out["first_collapsed"] = {k: fc[k] for k in keep} if fc else None
    out["healthy_above_first_collapse"] = [r["label"] for r in healthy if fc and r["pfrac"] > fc["pfrac"]]
    out["healthy_below_collapse"] = not out["healthy_above_first_collapse"]
    # точки правее последней здоровой ветви и левее первой сорванной (или до конца линии), которые не оценены: недосчитаны,
    # без записи, не разрешились или не установились — между последней здоровой и срывом нет аэродинамического признака
    out["gap_to_edge"] = [r["label"] for r in pts if r["state"] in NOT_RATED
                          and (ls is None or r["pfrac"] > ls["pfrac"]) and (fc is None or r["pfrac"] < fc["pfrac"])]
    if fc:
        out["stall_edge"] = {"pfrac": [ls["pfrac"] if ls else None, fc["pfrac"]],
                             "p_out_kPa": [round(ls["p_out_Pa"] / 1e3, 1) if ls and _fin(ls["p_out_Pa"]) else None,
                                           round(fc["p_out_Pa"] / 1e3, 1) if _fin(fc["p_out_Pa"]) else None]}
    else:
        out["stall_edge"] = None
        gap = out["gap_to_edge"]
        out["stall_edge_beyond_line"] = {
            "last_point_pfrac": max((r["pfrac"] for r in pts), default=None),
            "last_healthy_pfrac": ls["pfrac"] if ls else None, "not_rated_right_of_last_healthy": gap,
            "note": (f"сорванных точек нет, но правее последней здоровой {ls['label'] if ls else '—'} точки {', '.join(gap)} "
                     "не оценены: граница срыва правее последней здоровой не определена, запас — оценка снизу по ней"
                     if gap else "сорванных точек нет: граница срыва не левее последней точки линии, запас — оценка "
                                 "снизу по последней здоровой")}
    out["last_success"] = {}
    for ver in (GATE_VERSION, ALONG_VERSION):
        ok = [r for r in pts if r["verdicts"].get(ver) == "success" and r["state"] not in ("collapsed", "unfinished")]
        out["last_success"][ver] = max(ok, key=lambda r: r["pfrac"])["label"] if ok else None
    out["not_rated"] = {ver: [r["label"] for r in pts if r["verdicts"].get(ver) is None]
                        for ver in (GATE_VERSION, ALONG_VERSION)}
    pr_max = max((r["pr_tt"] for r in healthy), default=None)
    br_max = max((r["pr_tt"] for r in branch), default=None)
    out["healthy_pr_max"] = pr_max
    out["branch_pr_max"] = br_max
    out["design_pr_reached"] = bool(_fin(pr_max) and pr_max >= pr1d)
    out["design_pr_reached_below_collapse"] = bool(_fin(br_max) and br_max >= pr1d)
    rl = interp_at_pr(pr1d, branch, barriers) if out["design_pr_reached_below_collapse"] else None
    if rl:
        rl["dev_from_1d_pct"] = (rl["m_wheel"] / m1d - 1.0) * 100.0
        rl["interp_spread"] = interp_spread(rl, branch)
        rl["pr_tol_medium"] = pr_tol(rl, MEDIUM_RULE["flow_tol"])
    out["relined"] = rl
    out["relined_missing"] = (None if rl else
                              "π 1D не достигнута здоровой точкой" if not out["design_pr_reached"] else
                              (f"π 1D достигнута только правее первой сорванной {fc['label']}: граница срыва левее точки π 1D"
                               if not out["design_pr_reached_below_collapse"] else
                               "π 1D на ветви до срыва снизу не охвачена здоровой точкой"))
    # точка 1D на линии SU2 — по формуле l3_line.line_summary (design) на ветви success + established (у l3_line — только
    # success): π и η при ṁ 1D линейно по расходу на ветви
    by_m = sorted(branch, key=lambda r: r["m_wheel"])
    pr_d = L3._interp(m1d, [(r["m_wheel"], r["pr_tt"]) for r in by_m])
    eta_d = L3._interp(m1d, [(r["m_wheel"], r["eta_tt"]) for r in by_m if _fin(r.get("eta_tt"))])
    out["design_1d_on_su2_line"] = {
        "m": m1d, "pr_tt": pr_d, "eta_tt": eta_d, "inside_line": pr_d is not None,
        "pr_vs_1d_pct": ((pr_d / pr1d - 1.0) * 100.0) if pr_d is not None else None,
        "m_range_branch": [by_m[0]["m_wheel"], by_m[-1]["m_wheel"]] if by_m else None,
        "m1d_vs_last_healthy_pct": ((m1d / ls["m_wheel"] - 1.0) * 100.0) if ls else None,
        "basis": ("по формуле l3_line.line_summary (design) на ветви success + established: π и η SU2 при ṁ 1D — линейно "
                  "по расходу между соседними точками здоровой ветви (оценка, интерполяция); ṁ 1D вне расходов ветви — "
                  "нет; у l3_line ветвь — только success v3.2, по ней у r01 и r25 значения нет (у r14 оба определения "
                  "совпадают — checks)")}
    k1d = pr1d / m1d
    th = interp_on_throttle(k1d, branch, barriers)
    out["throttle_1d"] = {"pr_over_m": k1d, "point": th,
                          "last_healthy_pr_over_m": (ls["pr_tt"] / ls["m_wheel"]) if ls else None,
                          "note": ("рабочая точка, если турбина и цикл остаются по 1D: дроссельная линия π/ṁ через точку "
                                   "1D пересекает здоровую ветвь SU2" if th else
                                   "дроссельная линия 1D здоровую ветвь SU2 не пересекает")}
    m_top = max(branch, key=lambda r: r["m_wheel"]) if branch else None
    out["choke"] = ({"m_max_branch": m_top["m_wheel"], "label": m_top["label"],
                     "margin_at_relined_pct": ((m_top["m_wheel"] / rl["m_wheel"] - 1.0) * 100.0) if rl else None,
                     "margin_at_1d_pct": (m_top["m_wheel"] / m1d - 1.0) * 100.0,
                     "basis": "наибольший расход здоровой ветви (полка запирания, если расход на ней постоянен); оценка"}
                    if m_top else None)
    out["surge_margin_lower_bound"] = {
        "formula": ("(π/ṁ последней здоровой) / (π/ṁ рабочей точки) − 1 — формула l3_line.line_summary, оценка снизу; "
                    "последняя здоровая — по ветви success + established (у l3_line — по success)"),
        "last_healthy": ls["label"] if ls else None,
        "at_relined": surge_lb(ls, rl["pr_tt"], rl["m_wheel"]) if (ls and rl) else None,
        "at_1d_flow_l3_line": surge_lb(ls, pr_d, m1d) if (ls and pr_d is not None) else None,
        "at_1d_throttle_line": surge_lb(ls, pr1d, m1d) if ls else None,
        "definitions": {"at_relined": "рабочая точка — перепривязанная (ṁ SU2 при π 1D)",
                        "at_1d_flow_l3_line": ("рабочая точка — точка линии SU2 при ṁ 1D (π SU2 при ṁ 1D): по формуле "
                                               "l3_line.line_summary на ветви success + established (у l3_line ветвь — "
                                               "только success; по ней у r01 и r25 значения нет); нет, если ṁ 1D вне "
                                               "расходов ветви"),
                        "at_1d_throttle_line": ("запас вдоль дроссельной линии через точку 1D (π и ṁ одномерной модели; "
                                                "точки на линии SU2 нет — это запас рабочей точки throttle_1d, если "
                                                "турбина остаётся по 1D)")}}
    sm = out["surge_margin_lower_bound"]
    sm.update(sm_min=SM_MIN, sm_min_source=f"{SM_MIN_SRC}: SM_MIN; {SM_MIN_L3}",
              meets_sm_min={k: _meets(sm[k]) for k in ("at_relined", "at_1d_flow_l3_line", "at_1d_throttle_line")})
    ee = edge_estimate(branch, fc)
    ex = {"edge": ee,
          "at_relined": surge_lb(ee, rl["pr_tt"], rl["m_wheel"]) if (ee and rl) else None,
          "at_1d_throttle_line": surge_lb(ee, pr1d, m1d) if ee else None}
    ex["meets_sm_min"] = {k: _meets(ex[k]) for k in ("at_relined", "at_1d_throttle_line")}
    eq = edge_estimate_quadratic(branch, fc)
    ex["quadratic"] = {"edge": eq,
                       "at_relined": surge_lb(eq, rl["pr_tt"], rl["m_wheel"]) if (eq and rl) else None,
                       "at_1d_throttle_line": surge_lb(eq, pr1d, m1d) if eq else None}
    for k in ("at_relined", "at_1d_throttle_line"):
        vals = [v for v in (ex[k], ex["quadratic"][k]) if _fin(v)]
        ex[f"{k}_range"] = [min(vals), max(vals)] if vals else None
    ex["note"] = ("запас по π/ṁ у края ветви (edge) вместо последней здоровой — вторая оценка рядом с оценкой снизу; "
                  "край — экстраполяция (линейно по двум последним точкам ветви и параболой по трём — quadratic; "
                  "разброс — *_range), поэтому около порога решение по ней не принимается; критерий L3 (SM_MIN, "
                  "граница — последняя устойчивая точка) — по оценке снизу")
    out["surge_margin_edge_estimate"] = ex
    return out


def _f(x, nd=3):
    return f"{x:.{nd}f}" if _fin(x) else "—"


def verdict_text(w: str, r: dict) -> dict:
    """Вердикт и предложение по колесу словами — числа из r (оценка)."""
    d, rl, sm = r["design_1d"], r["relined"], r["surge_margin_lower_bound"]
    ls, fc = r["last_healthy"], r["first_collapsed"]
    d1s, th, ch = r["design_1d_on_su2_line"], r["throttle_1d"]["point"], r["choke"]
    edge = (f"граница срыва — между {ls['label']} и {fc['label']} ({r['stall_edge']['p_out_kPa'][0]}–"
            f"{r['stall_edge']['p_out_kPa'][1]} кПа)") if ls and fc else "сорванных точек нет"
    at1d = (f"при ṁ 1D {d['m_kg_s']:g} SU2 даёт π {_f(d1s['pr_tt'])} ({d1s['pr_vs_1d_pct']:+.1f} % к 1D), запас по "
            f"формуле l3_line {sm['at_1d_flow_l3_line'] * 100:+.1f} %" if d1s["inside_line"] else
            f"ṁ 1D {d['m_kg_s']:g} вне расходов здоровой ветви ({d1s['m1d_vs_last_healthy_pct']:+.2f} % к последней "
            f"здоровой {ls['label'] if ls else '—'}): точки 1D на линии SU2 нет, запаса по формуле l3_line нет")
    thr = (f"по дроссельной линии 1D (π/ṁ {r['throttle_1d']['pr_over_m']:.5f}) — ṁ {th['m_wheel']:.2f} кг/с, π "
           f"{th['pr_tt']:.2f}, pfrac {th['pfrac']:.3f}, запас {sm['at_1d_throttle_line'] * 100:.1f} % (оценка)" if th else
           f"дроссельная линия 1D (π/ṁ {r['throttle_1d']['pr_over_m']:.4f}) за линией срыва (π/ṁ последней здоровой "
           f"{_f(r['throttle_1d']['last_healthy_pr_over_m'], 4)}): вдоль неё запас {sm['at_1d_throttle_line'] * 100:+.1f} %")
    if rl:
        sp = rl["interp_spread"]
        head = (f"π 1D {d['pr_tt']:.3f} достигнута на здоровой ветви (наибольшая π {r['healthy_pr_max']:.3f}, "
                f"{ls['label']}); при π 1D SU2 даёт {rl['m_wheel']:.3f} кг/с ({rl['dev_from_1d_pct']:+.2f} % к 1D "
                f"{d['m_kg_s']:g}; параболы через соседнюю точку — до {sp['m_max']:.3f}, {sp['rel_to_linear_pct'][1]:+.2f} %), "
                f"η {rl['eta_tt']:.4f}, pfrac {rl['pfrac']:.3f} — оценка, интерполяция {rl['between'][0]}–"
                f"{rl['between'][1]}; {edge}; запас по срыву (оценка снизу) {sm['at_relined'] * 100:.1f} % у "
                f"перепривязанной точки; {at1d}; {thr}; до запирания ({ch['m_max_branch']:.3f} кг/с) "
                f"{ch['margin_at_relined_pct']:.1f} % у перепривязанной точки и {ch['margin_at_1d_pct']:.1f} % при ṁ 1D")
        if w == "r14_j422_c2":
            return {"verdict": "control_ok", "text": head,
                    "proposal": ("перепривязка не нужна: расход SU2 при π 1D совпадает с 1D в пределах "
                                 f"{abs(rl['dev_from_1d_pct']):.2f} %; линия medium — контроль сетки на прошедшей ступени "
                                 "по тому же правилу MEDIUM_RULE (reline_cancelled — ступень 2 пересматривать)"),
                    "applied": ("в jobs_su2_medium_stall_6fe6.json — линия medium pfrac 0,8–1,2 (6 точек), если её "
                                "ожидаемая цена с потерями спота < 15 долл. (решение генератора — r14_decision)")}
        ee = r["surge_margin_edge_estimate"]
        alt = None
        if th:
            lb, ex = sm["at_1d_throttle_line"], ee["at_1d_throttle_line"]
            exq, rng = ee["quadratic"]["at_1d_throttle_line"], ee["at_1d_throttle_line_range"]
            # критерий L3: граница — последняя устойчивая точка, то есть оценка снизу; её одной достаточно для отказа,
            # оценка у края — экстраполяция (линейная или параболой — разброс), около порога решение по ней не принимается
            rejected = _fin(lb) and lb < SM_MIN
            edge_txt = ""
            if rng:
                edge_txt = (f"; у края — {rng[0] * 100:.1f}–{rng[1] * 100:.1f} % в зависимости от экстраполяции к первой "
                            f"сорванной {fc['label']} (линейно {'–'.join(ee['edge']['from'])} — {ex * 100:.1f} %"
                            + (f", параболой {'/'.join(ee['quadratic']['edge']['from'])} — {exq * 100:.1f} %"
                               if _fin(exq) else "") + "; оценка)")
            alt = {"option": "turbine_1d", "what": "турбина и цикл по 1D: рабочая точка на дроссельной линии 1D",
                   "m_wheel": th["m_wheel"], "pr_tt": th["pr_tt"], "pfrac": th["pfrac"],
                   "sm_lower_bound": lb, "sm_edge_estimate": ex, "sm_edge_estimate_quadratic": exq,
                   "sm_edge_estimate_range": rng, "sm_min": SM_MIN,
                   "rejected_by": "sm_lower_bound (критерий L3: граница — последняя устойчивая точка)" if rejected else None,
                   "status": "rejected" if rejected else "not_chosen",
                   "why": (f"запас по срыву {lb * 100:.1f} % (оценка снизу по последней здоровой {ls['label']}, как "
                           f"критерий L3: граница — последняя устойчивая точка)"
                           + (f" — ниже требуемых {SM_MIN * 100:g} % (SM_MIN, {SM_MIN_SRC}); этой оценки одной "
                              "достаточно для отказа" if rejected else
                              f" — не ниже {SM_MIN * 100:g} %; не выбран: рекомендована перепривязка")
                           + edge_txt
                           + ("; оценка у края около порога, решение по ней не принимается"
                              if rejected and rng and rng[1] >= SM_MIN else ""))}
        alt_txt = (f"; другой путь — турбина и цикл по 1D (дроссельная линия 1D: ṁ {th['m_wheel']:.2f} кг/с, π "
                   f"{th['pr_tt']:.2f}, pfrac {th['pfrac']:.3f}) — "
                   + ("отвергнут: " if alt["status"] == "rejected" else "не выбран: ") + alt["why"] if alt else "")
        return {"verdict": "reline", "text": head,
                "proposal": (f"перепривязать рабочую точку {w} к линии SU2: ṁ {rl['m_wheel']:.2f} кг/с при π "
                             f"{d['pr_tt']:.3f} (pfrac ≈ {rl['pfrac']:.3f}) вместо 1D {d['m_kg_s']:g} кг/с; для этого "
                             f"пропускная способность турбины и расход цикла — на {rl['dev_from_1d_pct']:+.1f} % (оценка); "
                             f"запас по срыву у новой точки {sm['at_relined'] * 100:.1f} % (оценка снизу; "
                             f"{'не ниже' if sm['meets_sm_min']['at_relined'] else 'ниже'} SM_MIN {SM_MIN * 100:g} %), "
                             f"до запирания {ch['margin_at_relined_pct']:.1f} % (крутая часть линии){alt_txt}; "
                             "подтвердить на сетке medium у границы срыва"),
                "alternatives": [alt] if alt else [],
                "choice": {"option": "reline", "status": "принято как рекомендованное", "date": DATE,
                           "basis": "распоряжение владельца: брать рекомендованный вариант",
                           "rejected": [x["option"] for x in ([alt] if alt else []) if x["status"] == "rejected"]},
                "applied": (f"принято как рекомендованное, {DATE[8:10]}.{DATE[5:7]}.{DATE[:4]}: рабочая точка {w} — ṁ SU2 "
                            f"{rl['m_wheel']:.2f} кг/с при π 1D {d['pr_tt']:.3f} (перепривязка); турбина и расход цикла — "
                            f"под этот расход ({rl['dev_from_1d_pct']:+.1f} %, оценка; расчёт турбины — следующий шаг)"
                            + ("; путь «турбина по 1D» отвергнут (запас по оценке снизу ниже SM_MIN)"
                               if alt and alt["status"] == "rejected"
                               else "")
                            + "; задание jobs_su2_medium_stall_6fe6.json (make_jobs_su2_medium_stall.py): линия medium "
                            "pfrac 1,00–1,15 (8 точек, охватывает перепривязанную точку, точку дроссельной линии 1D и "
                            "границу срыва) проверяет перепривязку и границу срыва по MEDIUM_RULE (su2_reline.py --medium): "
                            "confirmed — перепривязка подтверждена, reline_to_medium — рабочая точка по medium, "
                            "reline_cancelled — колесо исключить или перепроектировать, incomplete / not_bracketed — досчитать")}
    why = r["relined_missing"] or "перепривязанной точки нет"
    return {"verdict": "design_pr_not_reached",
            "text": (f"π 1D {d['pr_tt']:.3f}: {why}; наибольшая π здоровой ветви {_f(r['branch_pr_max'])} "
                     f"({ls['label'] if ls else '—'}); {edge}; {at1d}; {thr}" if ls else f"π 1D {d['pr_tt']:.3f}: здоровых точек нет"),
            "proposal": (f"{w} — исключить из L3 или перепроектировать на уровне 1: колесо не даёт π 1D"
                         + (f" (при ṁ 1D π {_f(d1s['pr_tt'])}, {d1s['pr_vs_1d_pct']:+.1f} %, оценка)" if d1s["inside_line"] else "")
                         + ", а π 1D лежит за границей срыва; на уровне 1 — меньше π ступени или больше напор колеса; "
                           "перепривязка невозможна — рабочей точки с π 1D на здоровой ветви нет"),
            "applied": ("в задание medium не включено (денег на колесо без рабочей точки не тратим); исключение из "
                        "отбора L3 / пересчёт уровня 1 — следующий шаг сборщика отбора")}


def _shared(coarse: dict, medium: dict) -> list:
    """Общие здоровые точки coarse и medium (по метке, без интерполяции): ṁ и π и их изменения."""
    cp = {p["label"]: p for p in coarse.get("points") or [] if p.get("state") == "healthy"}
    rows = []
    for p in sorted(medium.get("points") or [], key=lambda r: r["pfrac"]):
        c = cp.get(p["label"])
        if p.get("state") == "healthy" and c:
            rows.append({"label": p["label"], "pfrac": p["pfrac"], "m_coarse": c["m_wheel"], "m_medium": p["m_wheel"],
                         "dm": p["m_wheel"] / c["m_wheel"] - 1.0, "pr_coarse": c["pr_tt"], "pr_medium": p["pr_tt"],
                         "dpr": p["pr_tt"] / c["pr_tt"] - 1.0, "coarse_run": c["run"]})
    return rows


def _between(points: list, lo: float | None, hi: float | None, states=NOT_RATED) -> list:
    """Метки точек состояний states строго между pfrac lo и hi (None — без границы)."""
    return [p["label"] for p in sorted(points or [], key=lambda r: r["pfrac"]) if p.get("state") in states
            and (lo is None or p["pfrac"] > lo) and (hi is None or p["pfrac"] < hi)]


def stall_edge_check(coarse: dict, medium: dict) -> dict:
    """Граница срыва medium против coarse (MEDIUM_RULE["stall_edge_check"]). q — ближайшая точка линии medium левее
    последней здоровой coarse (шаг линии medium); ok — последняя здоровая medium не левее q: если она левее последней
    здоровой coarse, а та на medium сорвана — shifted_one_step (граница сдвинулась ровно на шаг); если та на medium не
    оценена или её нет на линии — edge_not_rated_at (сдвига не видно, граница medium не уточнена, решение — по оценке
    снизу запаса по последней здоровой medium); moved — первая сорванная medium не правее q (граница левее coarse больше
    чем на шаг); иначе undetermined — между последней здоровой и первой сорванной medium не оценённые точки (not_rated).
    Точки, здоровые на ветви coarse и сорванные на medium, — расхождение (coarse_healthy_medium_collapsed), здоровые на
    ветви coarse и не оценённые на medium — рядом."""
    cls, cfc = coarse.get("last_healthy"), coarse.get("first_collapsed")
    mls, mfc = medium.get("last_healthy"), medium.get("first_collapsed")
    pts = sorted(medium.get("points") or [], key=lambda r: r["pfrac"])
    cb = {p["label"]: p for p in coarse.get("points") or []
          if p.get("state") == "healthy" and (cfc is None or p["pfrac"] < cfc["pfrac"])}
    out = {"coarse_edge_pfrac": [cls["pfrac"] if cls else None, cfc["pfrac"] if cfc else None],
           "medium_edge_pfrac": [mls["pfrac"] if mls else None, mfc["pfrac"] if mfc else None],
           "coarse_healthy_medium_collapsed": [
               {"label": p["label"], "pfrac": p["pfrac"], "m_coarse": cb[p["label"]]["m_wheel"], "m_medium": p["m_wheel"]}
               for p in pts if p["label"] in cb and p.get("state") == "collapsed"],
           "coarse_healthy_medium_not_rated": [{"label": p["label"], "pfrac": p["pfrac"], "state_medium": p.get("state")}
                                               for p in pts if p["label"] in cb and p.get("state") in NOT_RATED]}
    if not cls or not mls:
        return dict(out, status="undetermined", step_left_pfrac=None, step=None, not_rated=[], shifted_one_step=False,
                    edge_not_rated_at=None, why="нет последней здоровой точки coarse или medium: границу не с чем сравнить")
    q = max((p["pfrac"] for p in pts if p["pfrac"] < cls["pfrac"] - EPS), default=None)
    out.update(step_left_pfrac=q, step=(cls["pfrac"] - q) if q is not None else None)
    if q is None:
        return dict(out, status="undetermined", not_rated=[], extend_left=True, shifted_one_step=False,
                    edge_not_rated_at=None,
                    why=(f"на линии medium нет точки левее последней здоровой coarse {cls['label']}: шаг не определён — "
                         "продлить линию влево"))
    ql = next(p["label"] for p in pts if abs(p["pfrac"] - q) < EPS)
    if mls["pfrac"] >= q - EPS:
        left = mls["pfrac"] < cls["pfrac"] - EPS
        cm = next((p for p in pts if p["label"] == cls["label"]), None)
        cm_state = None if cm is None else cm.get("state")
        # сдвиг виден, только если последняя здоровая coarse на medium сорвана; не оценена или её нет — сдвига не видно
        shifted = left and cm_state == "collapsed"
        unrated = left and not shifted
        st = "нет на линии medium" if cm is None else f"не оценена ({cm_state})"
        if shifted:
            why = (f"граница срыва сдвинулась влево на шаг: последняя здоровая coarse {cls['label']} на medium сорвана, "
                   f"последняя здоровая medium — {mls['label']} (ближайшая точка линии medium левее {cls['label']}); "
                   "сдвиг на шаг допустим только при запасе по последней здоровой medium не ниже sm_min")
        elif unrated:
            why = (f"последняя здоровая coarse {cls['label']} на medium {st}: сдвига границы не видно — граница срыва "
                   f"medium между последней здоровой medium {mls['label']} (ближайшая точка линии medium левее "
                   f"{cls['label']}) и " + (f"первой сорванной {mfc['label']}" if mfc else "концом линии")
                   + f" не уточнена; решение — по оценке снизу запаса по {mls['label']}")
        else:
            why = (f"последняя здоровая medium {mls['label']} не левее последней здоровой coarse {cls['label']}: "
                   "граница срыва влево не сдвинулась")
        return dict(out, status="ok", not_rated=[], shifted_one_step=shifted,
                    edge_not_rated_at=cls["label"] if unrated else None, coarse_last_healthy_on_medium=cm_state, why=why)
    if mfc and mfc["pfrac"] <= q + EPS:
        return dict(out, status="moved", not_rated=[], shifted_one_step=False, edge_not_rated_at=None,
                    why=(f"первая сорванная medium {mfc['label']} не правее {ql}: граница срыва medium "
                         f"({mls['label']}–{mfc['label']}) левее coarse ({cls['label']}–{cfc['label'] if cfc else '—'}) больше "
                         "чем на шаг линии medium"))
    gap = _between(pts, mls["pfrac"], mfc["pfrac"] if mfc else None)
    return dict(out, status="undetermined", not_rated=gap, shifted_one_step=False, edge_not_rated_at=None,
                why=(f"последняя здоровая medium {mls['label']} левее {ql}, а точки {', '.join(gap)} до "
                     + (f"первой сорванной {mfc['label']}" if mfc else "конца линии") + " не оценены: граница срыва medium "
                     "не определена"))


HOW = {"unfinished": "повтор с большим сроком SU2 (остановлена сроком или established раньше потолка)",
       "invalid": "повтор задачи (нет записи v3.2 или расхода, или исключена вручную: сбой записи, а не исход расчёта)",
       "not_healthy": "повтор задачи (поток цел, не установилась, потолок итераций не достигнут или не известен)",
       "unresolved": ("новым заданием с большим потолком итераций (у разошедшейся — и с другим разгоном): повтор того же "
                      "задания побитно даёт тот же исход"),
       "non_monotone": ("новым заданием с другим стартом (например, рестарт с решения соседней левой здоровой точки): "
                        "сорвана между здоровыми, а повтор того же задания побитно даёт тот же исход")}


def _not_rated_split(medium: dict, labels: list) -> dict:
    """Не оценённые точки решения: recompute — досчитать (recompute_how — как), unresolved — не разрешившиеся (повтор
    того же задания даёт тот же исход; terminal — других не оценённых точек нет)."""
    st = {p["label"]: p.get("state") for p in medium.get("points") or []}
    rec = [x for x in labels if st.get(x) != "unresolved"]
    unr = [x for x in labels if st.get(x) == "unresolved"]
    return {"recompute": rec, "recompute_how": {x: HOW.get(st.get(x), "досчитать") for x in rec}, "unresolved": unr,
            "unresolved_how": {x: HOW["unresolved"] for x in unr}, "terminal": bool(unr) and not rec}


def _not_rated_text(sp: dict) -> str:
    """Хвост why для не оценённых точек: что досчитать и что не разрешилось."""
    parts = []
    if sp["recompute"]:
        parts.append(f"досчитать {', '.join(sp['recompute'])} (recompute_how)")
    if sp["unresolved"]:
        parts.append(f"не разрешились {', '.join(sp['unresolved'])} (unresolved: повтор того же задания побитно даёт тот же "
                     "исход — пересчитать их новым заданием с большим потолком итераций"
                     + ("; решение на этом кончается — incomplete со списком)" if sp["terminal"] else ")"))
    return "; ".join(parts)


def medium_compare(coarse: dict, medium: dict, rule: dict | None = None) -> dict:
    """Решение по итогу medium (MEDIUM_RULE, по порядку order): reline_cancelled (только по признаку срыва и на монотонной
    линии — иначе incomplete с non_monotone), incomplete (recompute и unresolved), not_bracketed; при π 1D на ветви —
    граница срыва (stall_edge_check) и запас (sm_min, по последней здоровой medium — sm_bounded_by): undetermined —
    incomplete, запас ниже sm_min — reline_cancelled при сорванной точке рядом, иначе incomplete; граница сдвинулась —
    reline_to_medium; затем confirmed (сдвиг на шаг — edge_shifted_one_step) или reline_to_medium; not_comparable — нет
    перепривязки на coarse (merge_invalid решает build до вызова)."""
    g = dict(MEDIUM_RULE, **(rule or {}))
    rc, rm = coarse.get("relined"), medium.get("relined")
    if not rc:
        return {"decision": "not_comparable", "why": "на coarse нет перепривязанной точки"}
    pts = medium.get("points") or []
    fc = medium.get("first_collapsed")
    ls = medium.get("last_healthy")
    above = medium.get("healthy_above_first_collapse") or []
    top = max((p["pfrac"] for p in pts if p.get("state") == "healthy"), default=None)
    sandwiched = [p["label"] for p in sorted(pts, key=lambda r: r["pfrac"])
                  if above and p.get("state") == "collapsed" and p["pfrac"] < top]
    edge = {"stall_edge_medium": medium.get("stall_edge"),
            "first_collapsed_medium": {"label": fc["label"], "pfrac": fc["pfrac"]} if fc else None,
            "healthy_above_first_collapse": above, "non_monotone": bool(above), "non_monotone_points": sandwiched,
            "unfinished_medium": medium.get("unfinished") or {}, "invalid_medium": medium.get("invalid") or {},
            "unresolved_medium": medium.get("unresolved") or {}, "gap_to_edge_medium": medium.get("gap_to_edge") or []}
    if not fc:
        edge["stall_edge_beyond_line"] = medium.get("stall_edge_beyond_line")
    pr1d = (coarse.get("design_1d") or {}).get("pr_tt")

    def cancel(out: dict, why: str) -> dict:
        """reline_cancelled на монотонной линии; на немонотонной — incomplete с non_monotone (MEDIUM_RULE)."""
        if not above:
            out.update(decision="reline_cancelled", why=why)
            return out
        out.update(decision="incomplete", recompute=sandwiched,
                   recompute_how={x: HOW["non_monotone"] for x in sandwiched}, unresolved=[], unresolved_how={},
                   terminal=False, extend_right=False, cancel_withheld=why,
                   why=(f"линия medium немонотонна: сорванные {', '.join(sandwiched)} лежат левее здоровых (здоровые правее "
                        f"первой сорванной {fc['label']}: {', '.join(above)}) — каждая точка medium разгоняется с нуля, "
                        "и это признак зависимости от пути разгона, а не монотонной границы срыва; на монотонной линии "
                        f"было бы reline_cancelled ({why}); пересчитать {', '.join(sandwiched)} с другим стартом; "
                        "перепривязка coarse до этого не меняется"))
        return out

    if not medium.get("design_pr_reached_below_collapse"):
        bpm = dict(edge, branch_pr_max_medium=medium.get("branch_pr_max"), healthy_pr_max_medium=medium.get("healthy_pr_max"))
        if medium.get("design_pr_reached"):          # здоровая точка с π >= π 1D есть, но только правее первой сорванной
            return cancel(bpm, (f"граница срыва на medium левее точки π 1D: π 1D достигнута только правее первой "
                                f"сорванной {fc['label']} (pfrac {fc['pfrac']}); на ветви до срыва наибольшая π "
                                f"{_f(medium.get('branch_pr_max'))}"))
        gap = edge["gap_to_edge_medium"]
        if fc and not gap:                          # следующая за последней здоровой рассчитанная точка сорвана
            return cancel(bpm, "граница срыва на medium левее точки π 1D: " +
                          (f"последняя здоровая {ls['label']} (π {_f(ls['pr_tt'])} < π 1D {_f(pr1d)}), следующая "
                           f"рассчитанная точка {fc['label']} сорвана" if ls else
                           f"сорвана уже первая рассчитанная точка {fc['label']}, здоровых левее нет"))
        sp = _not_rated_split(medium, gap)
        bpm.update(decision="incomplete", extend_right=not gap and not fc, **sp,
                   why=((f"π 1D на medium здоровой точкой не достигнута, но признака срыва ниже π 1D нет: правее "
                         f"последней здоровой {ls['label'] if ls else '—'} " +
                         (f"до первой сорванной {fc['label']} " if fc else "до конца линии ") +
                         f"точки {', '.join(gap)} не оценены — {_not_rated_text(sp)}; перепривязка coarse не меняется")
                        if gap else
                        ("π 1D правее последней точки линии medium, сорванных точек нет — продлить линию вправо; "
                         "перепривязка coarse не меняется")))
        return bpm
    if not rm:
        lo_branch = min((p["pfrac"] for p in pts if p.get("state") == "healthy"
                         and (not fc or p["pfrac"] < fc["pfrac"])), default=None)
        sp = _not_rated_split(medium, _between(pts, None, lo_branch))
        return dict(edge, decision="not_bracketed", **sp,
                    why=("π 1D на ветви medium до срыва достигнута, но снизу не охвачена здоровой точкой: досчитать точку "
                         "левее" + (f" — {_not_rated_text(sp)}" if sp["recompute"] or sp["unresolved"] else "")))
    rows = _shared(coarse, medium)
    s = (rc.get("interp_spread") or {}).get("dm_dpr_abs_max")
    tol = pr_tol(rc, g["flow_tol"])
    ok_m = all(abs(x["dm"]) <= g["flow_tol"] for x in rows)
    ok_pr = tol is not None and all(abs(x["dpr"]) <= tol for x in rows)
    enough = len(rows) >= g["min_shared"]
    dm_rl = rm["m_wheel"] / rc["m_wheel"] - 1.0
    ok_rl = abs(dm_rl) <= g["flow_tol"]
    ec = stall_edge_check(coarse, medium)
    sm = (medium.get("surge_margin_lower_bound") or {}).get("at_relined")
    ok_sm = _fin(sm) and sm >= g["sm_min"]
    out = dict(edge, shared_points=rows, flow_tol=g["flow_tol"], pr_tol=tol, dm_dpr_abs_max_coarse=s,
               shared_ok={"enough": enough, "flow": ok_m, "pr": ok_pr},
               operating_point_medium={k: rm.get(k) for k in ("m_wheel", "pr_tt", "eta_tt", "pfrac", "p_out_Pa",
                                                               "between", "basis")},
               m_relined_coarse=rc["m_wheel"], m_relined_medium=rm["m_wheel"],
               flow_change_relined=dm_rl, relined_flow_ok=ok_rl,
               coarse_interp_band=[(rc.get("interp_spread") or {}).get("m_min"), (rc.get("interp_spread") or {}).get("m_max")],
               eta_relined_coarse=rc["eta_tt"], eta_relined_medium=rm["eta_tt"],
               stall_edge_check=ec, edge_moved=ec["status"] == "moved",
               edge_shifted_one_step=bool(ec.get("shifted_one_step")), edge_not_rated_at=ec.get("edge_not_rated_at"),
               sm_at_relined_medium=sm, sm_at_relined_coarse=(coarse.get("surge_margin_lower_bound") or {}).get("at_relined"),
               sm_bounded_by=ls["label"], sm_min=g["sm_min"], sm_ok=bool(ok_sm))
    seg = [next(p["pfrac"] for p in pts if p["label"] == x) for x in rm["between"]]
    out["relined_segment_not_rated"] = _between(pts, min(seg), max(seg))
    smt = f"{sm * 100:.1f} %" if _fin(sm) else "—"
    smin = f"{g['sm_min'] * 100:g} %"
    smb = f"запас у рабочей точки medium {smt} (оценка снизу по последней здоровой medium {ls['label']})"
    if ec["status"] == "undetermined":
        sp = _not_rated_split(medium, ec["not_rated"])
        out.update(decision="incomplete", extend_right=False, **sp,
                   why=(f"{ec['why']}" + (f" — {_not_rated_text(sp)}" if ec["not_rated"] else "") +
                        f"; {smb}; перепривязка coarse до этого не меняется"))
    elif not ok_sm:
        gap = _between(pts, ls["pfrac"], fc["pfrac"] if fc else None)
        head = f"{smb} < {smin} (SM_MIN, как критерий L3)"
        if fc and not gap:
            cancel(out, (f"{head}, следующая рассчитанная точка {fc['label']} сорвана"
                         + (f" ({ec['why']})" if ec.get("shifted_one_step") or ec.get("edge_not_rated_at") else "")
                         + ("; граница срыва medium левее coarse больше чем на шаг" if ec["status"] == "moved" else "")
                         + ": колесо — исключить или перепроектировать"))
        else:
            sp = _not_rated_split(medium, gap)
            out.update(decision="incomplete", extend_right=not fc and not gap, **sp,
                       why=(head + ": " +
                            (f"между ней и первой сорванной {fc['label']} точки {', '.join(gap)} не оценены — признака "
                             f"срыва сразу за последней здоровой нет; {_not_rated_text(sp)}" if fc else
                             f"правее неё до конца линии точки {', '.join(gap)} не оценены, сорванных нет — "
                             f"{_not_rated_text(sp)}" if gap else
                             "сорванных точек нет — продлить линию вправо")
                            + "; перепривязка coarse до этого не меняется"))
    elif ec["status"] == "moved":
        out.update(decision="reline_to_medium",
                   why=(f"{ec['why']}; {smb} >= {smin}: перепривязка по medium с меньшим запасом "
                        f"(coarse {(out['sm_at_relined_coarse'] or 0) * 100:.1f} %)"))
    elif enough and ok_m and ok_pr and ok_rl:
        tail = (f"перепривязанный расход medium {dm_rl * 100:+.2f} % к coarse, общие точки coarse и medium совпали в "
                "допуске")
        if ec.get("shifted_one_step"):
            out.update(decision="confirmed",
                       why=(f"{ec['why']}; {smb} >= {smin} — сдвиг на шаг допустим; {tail}: перепривязка подтверждена "
                            "(граница — на шаг левее coarse); рабочая точка — по medium"))
        elif ec.get("edge_not_rated_at"):
            out.update(decision="confirmed",
                       why=(f"{ec['why']}; {smb} >= {smin} — решение опирается на оценку снизу запаса по "
                            f"{ls['label']} ({ec['edge_not_rated_at']} на medium не оценена, досчёт для решения не "
                            f"нужен); {tail}: перепривязка подтверждена по оценке снизу запаса; рабочая точка — по medium"))
        else:
            out.update(decision="confirmed",
                       why=(f"{ec['why']}; {smb} >= {smin}; {tail}: линия coarse подтверждена; рабочая точка — по "
                            "medium"))
    else:
        out.update(decision="reline_to_medium",
                   why=("; ".join(x for x in (
                       f"общих здоровых точек {len(rows)} < {g['min_shared']}" if not enough else "",
                       "в общих точках ṁ или π изменились больше допуска" if enough and not (ok_m and ok_pr) else "",
                       f"перепривязанный расход medium {dm_rl * 100:+.2f} % к coarse — больше {g['flow_tol'] * 100:g} %"
                       if not ok_rl else "") if x) + f"; граница срыва и {smb} в норме: рабочая точка — по medium"))
    if above:
        out["note_edge"] = (f"здоровые точки правее первой сорванной ({', '.join(above)}) в ветвь не входят: граница срыва "
                            "и запас — по первой сорванной (консервативно); линия немонотонна (non_monotone)")
    return out


def _medium_nodes_estimate() -> dict:
    """{колесо: [низ, верх]} оценки узлов сетки medium из файла задач (если он есть)."""
    try:
        j = load(MEDIUM_JOBS)
    except (OSError, ValueError):
        return {}
    return {p["stage"]: p["nodes_medium_estimate"] for p in j.get("packs") or []}


EXCLUDED_WHY = ("исключена вручную (--exclude-point; основание по итогу merge — exclude_basis: нет записи v3.2, ненулевой код "
                "или точку называет проблема merge): сбой записи — точка не оценена, повтор задачи")


def medium_points(mw_doc: dict, excluded: dict | None = None) -> list:
    """Точки колеса из итога l3_line_medium.py merge: вердикт ворот — verdict_v32, рядом — verdict_v33. excluded —
    {метка: pfrac} точек, снятых вручную (--exclude-point): у записанной точки — пометка excluded, незаписанная —
    добавляется без записи (state invalid), чтобы граница не проходила через неё."""
    keep = ("label", "pfrac", "p_out_Pa", "m_in_passage", "m_wheel", "m_frac_1d", "pr_tt", "eta_tt", "imbalance_mean",
            "iters_total", "seconds_total", "stopped_by_time", "iter_cap_hit", "mesh_level", "mesh_nodes")
    excluded = excluded or {}
    out = [dict({k: x.get(k) for k in keep}, run="medium",
                verdicts={GATE_VERSION: x.get("verdict_v32"), ALONG_VERSION: x.get("verdict_v33")},
                p_out_source="записано в точке", m_wheel_source="l3_line.point_record на машине",
                **({"excluded": EXCLUDED_WHY} if x.get("label") in excluded else {}))
           for x in mw_doc.get("points") or []]
    have = {x["label"] for x in out}
    out += [{"label": lb, "pfrac": pf, "p_out_Pa": None, "m_wheel": None, "pr_tt": None, "eta_tt": None, "run": "medium",
             "verdicts": {GATE_VERSION: None, ALONG_VERSION: None}, "p_out_source": "точка не записана",
             "m_wheel_source": "точка не записана", "excluded": EXCLUDED_WHY + "; в итоге merge точки нет"}
            for lb, pf in sorted(excluded.items(), key=lambda kv: kv[1]) if lb not in have]
    return out


POINT_NO_RECORD = re.compile(r"^(?P<stage>[^:\s]+): точки без записи v3\.2 или расхода (?P<labels>\[.*\])$")
NO_PACK = re.compile(r"^нет пакета (?P<job>[^/\s]+)/(?P<out_dir>\S+)")
STAGE_PREFIX = re.compile(r"^(?P<stage>[^:\s]+): ")
# проблемы merge, которые --exclude-point снимает, если их объясняют только исключённые точки (l3_line_medium.pack_problems,
# merge_stage)
NONZERO_EXITS = re.compile(r"^(?P<stage>[^:\s]+): пакет (?P<dir>\S+): ненулевые коды точек (?P<codes>\{.*\})$")
WRITTEN_FEWER = re.compile(r"^(?P<stage>[^:\s]+): пакет (?P<dir>\S+): записано точек (?P<n>\d+) из (?P<m>\d+)$")
NO_POINTS = re.compile(r"^(?P<stage>[^:\s]+): нет точек (?P<labels>\[.*\])$")
JOB_FAILED = re.compile(r"^(?P<stage>[^:\s]+): задача (?P<job>\S+): (?:код \S+, фаза \S+ \(_DONE\.json\)|статус в итоге "
                        r"прогона .+)$")
EXCLUDE_ARG = re.compile(r"^(?P<stage>[^:\s]+):(?P<label>p\d{3})$")


def parse_exclude(items) -> dict:
    """--exclude-point <колесо>:<метка> (можно несколько) -> {колесо: [метки]}; колесо — из WHEELS."""
    out = {}
    for it in items or []:
        m = EXCLUDE_ARG.match(str(it))
        if not m or m.group("stage") not in WHEELS:
            raise SystemExit(f"--exclude-point {it!r}: нужно <колесо>:<метка>, колесо из {list(WHEELS)}, метка pNNN")
        out.setdefault(m.group("stage"), [])
        if m.group("label") not in out[m.group("stage")]:
            out[m.group("stage")].append(m.group("label"))
    return out


def _lit(txt: str):
    try:
        return ast.literal_eval(txt)
    except (ValueError, SyntaxError):
        return None


def _job_log_blames_only(packs: list, job: str, labels) -> tuple:
    """(да/нет, строка): последняя непустая строка _stdout.log задачи job (отказ проверки итога на машине:
    SystemExit('; '.join(причины)), причина — «<метка>: …» или «pack: …») называет только точки labels. Папка задачи —
    над папкой пакета из итога merge (путь от папки запуска merge, иначе от корня репозитория)."""
    for pk in packs:
        if pk.get("job") != job or not pk.get("dir"):
            continue
        rel = os.path.join(os.path.dirname(pk["dir"]), "_stdout.log")
        for path in (rel, _p(rel)):
            if os.path.isfile(path):
                lines = [x.strip() for x in open(path, encoding="utf-8", errors="replace").read().splitlines() if x.strip()]
                last = lines[-1] if lines else ""
                items = [x for x in last.split("; ") if x]
                ok = bool(items) and all(any(x.startswith(f"{lb}: ") for lb in labels) for x in items)
                return ok, last
        return False, f"нет {rel}"
    return False, f"нет пакета задачи {job} в итоге merge"


def _excusable(txt: str, w: str, wdoc: dict, labels: list) -> str | None:
    """Почему проблема merge txt колеса w объясняется только исключёнными точками labels (None — не объясняется)."""
    packs = wdoc.get("packs") or []
    m = NONZERO_EXITS.match(txt)
    if m:
        codes = _lit(m.group("codes"))
        return ("ненулевые коды только у исключённых точек" if isinstance(codes, dict) and codes
                and set(codes) <= set(labels) else None)
    m = NO_POINTS.match(txt)
    if m:
        miss = _lit(m.group("labels"))
        return "нет только исключённых точек" if isinstance(miss, list) and miss and set(miss) <= set(labels) else None
    m = WRITTEN_FEWER.match(txt)
    if m:
        pk = next((p for p in packs if p.get("dir") == m.group("dir")), None)
        have = {x.get("label") for x in wdoc.get("points") or []}
        miss = {L3.point_label(x) for x in (pk or {}).get("pfracs") or []} - have
        return ("не записаны только исключённые точки" if pk and miss and miss <= set(labels)
                and len(miss) == int(m.group("m")) - int(m.group("n")) else None)
    m = JOB_FAILED.match(txt)
    if m:
        pk = [p for p in packs if p.get("job") == m.group("job")]
        mine = {L3.point_label(x) for p in pk for x in p.get("pfracs") or []} & set(labels)
        if not mine:
            return None
        ok, last = _job_log_blames_only(packs, m.group("job"), sorted(mine))
        return f"отказ проверки итога на машине — только исключённые точки: «{last}»" if ok else None
    return None


class ExcludeRefused(Exception):
    """--exclude-point для точки, которую итог merge не показывает ни без записи v3.2, ни с ненулевым кодом, ни в проблеме
    колеса (MEDIUM_RULE exclude_point): решение по записанной точке вручную не меняют — main отказывает с кодом 2."""


def _named_by_problem(lb: str, w: str, wdoc: dict, problems: list) -> list:
    """Проблемы merge колеса w, которые называют точку lb: метка — словом в тексте проблемы (точки без записи v3.2 или
    расхода, ненулевые коды, нет точек, повторяются, вне задания), или пакет записал меньше точек и не хватает lb (по pfracs
    пакета)."""
    have = {x.get("label") for x in wdoc.get("points") or []}
    token = re.compile(rf"(?<![\w]){re.escape(lb)}(?![\w])")
    out = []
    for prob in problems:
        txt = str(prob)
        m = STAGE_PREFIX.match(txt)
        if not m or m.group("stage") != w:
            continue
        wf = WRITTEN_FEWER.match(txt)
        if wf:
            pk = next((p for p in wdoc.get("packs") or [] if p.get("dir") == wf.group("dir")), None)
            if lb in {L3.point_label(x) for x in (pk or {}).get("pfracs") or []} - have:
                out.append(txt)
        elif token.search(txt[m.end():]):
            out.append(txt)
    return out


def exclude_basis(medium_doc: dict, exclude: dict | None) -> tuple:
    """({колесо: {метка: основание}}, {колесо: {метка: почему отказ}}) для --exclude-point (MEDIUM_RULE exclude_point):
    исключить можно точку, которую итог merge показывает без записи v3.2 (вердикт error или пуст), с ненулевым кодом в
    пакете или называет в проблеме колеса (_named_by_problem); иначе — отказ."""
    wheels, problems = medium_doc.get("wheels") or {}, medium_doc.get("problems") or []
    ok, bad = {}, {}
    for w, labels in (exclude or {}).items():
        wdoc = wheels.get(w) or {}
        for lb in labels:
            recs = [x for x in wdoc.get("points") or [] if x.get("label") == lb]
            codes = {pk.get("dir"): (pk.get("exits") or {}).get(lb) for pk in wdoc.get("packs") or []
                     if (pk.get("exits") or {}).get(lb) not in (None, 0)}
            why = [f"вердикт v3.2 {x.get('verdict_v32')!r} — нет записи v3.2" for x in recs
                   if x.get("verdict_v32") in (None, "error")]
            why += [f"ненулевой код точки {c} (пакет {d})" for d, c in codes.items()]
            why += [f"названа проблемой merge: «{t}»" for t in _named_by_problem(lb, w, wdoc, problems)]
            if why:
                ok.setdefault(w, {})[lb] = "; ".join(why)
            elif recs:
                x = recs[0]
                bad.setdefault(w, {})[lb] = (f"в итоге merge запись v3.2 {x.get('verdict_v32')!r}, расход "
                                             f"{x.get('m_wheel')!r}, код точки 0, проблемы merge колеса её не называют")
            else:
                bad.setdefault(w, {})[lb] = ("точки нет ни в итоге merge, ни в проблемах колеса (не точка колеса в задании "
                                             "или колеса нет в итоге)")
    return ok, bad


def _job_stages(medium_doc: dict) -> dict:
    """{задача: колесо} по файлу задач, с которым шёл merge (pinned.jobs), иначе — по MEDIUM_JOBS; задача вне файла —
    по имени su2-medstall-<rNN>-mK (колесо, чьё имя начинается с rNN_)."""
    for rel in ((medium_doc.get("pinned") or {}).get("jobs"), MEDIUM_JOBS):
        for path in ((rel, _p(rel)) if rel else ()):
            try:
                j = json.load(open(path, encoding="utf-8"))
            except (OSError, ValueError):
                continue
            return {x["job"]: x["stage"] for x in (j.get("input") or {}).get("points") or [] if x.get("job")}
    return {}


def _stage_of_job(job: str, jobs: dict) -> str | None:
    if job in jobs:
        return jobs[job]
    m = re.search(r"-(r\d+)-m\d+$", job)
    hit = [w for w in WHEELS if m and w.startswith(m.group(1) + "_")]
    return hit[0] if len(hit) == 1 else None


def medium_validity(medium_doc: dict, exclude: dict | None = None) -> dict:
    """Годность итога merge по колесу (MEDIUM_RULE order[0]): common — общие причины (снимок постановки, несогласованный
    итог, нераспознанная проблема) — не годится ни одно колесо; by_wheel — проблемы колеса (префикс «колесо:», «нет
    пакета» — по задаче из файла задач, нет колеса в итоге); point_level — точки с записью v3.2 (вердикт не error и не
    пуст), но без расхода (NaN расходящегося SU2): у merge это проблема колеса, здесь — не разрешившаяся точка (state
    unresolved, в решении — unresolved). Точка без записи v3.2 (error, пусто) остаётся проблемой колеса: это сбой записи,
    а не исход расчёта, — если её не сняли вручную (exclude: {колесо: [метки]}, --exclude-point; MEDIUM_RULE
    exclude_point): тогда она — point_level, а проблемы merge, которые объясняются только исключёнными точками, — excused."""
    wheels = medium_doc.get("wheels") or {}
    exclude = exclude or {}
    basis, refused = exclude_basis(medium_doc, exclude)
    known = set(WHEELS) | set(wheels) | set(medium_doc.get("expected") or []) | set(medium_doc.get("missing") or [])
    jobs = _job_stages(medium_doc)
    common, by_wheel, point_level, excused = [], {}, {}, {}
    if not isinstance(medium_doc.get("passed"), bool):
        common.append(f"merge passed = {medium_doc.get('passed')!r}: не итог l3_line_medium.py merge")
    for prob in medium_doc.get("problems") or []:
        txt = str(prob)
        m = POINT_NO_RECORD.match(txt)
        if m and m.group("stage") in known:
            w = m.group("stage")
            labels = _lit(m.group("labels"))
            if isinstance(labels, list) and labels:
                pts = {x.get("label"): x for x in (wheels.get(w) or {}).get("points") or []}
                keep = [lb for lb in labels if lb not in exclude.get(w, [])
                        and (lb not in pts or pts[lb].get("verdict_v32") in (None, "error"))]
                for lb in labels:
                    if lb in exclude.get(w, []):
                        point_level.setdefault(w, {})[lb] = (
                            f"вердикт v3.2 {(pts.get(lb) or {}).get('verdict_v32')!r}, расход "
                            f"{(pts.get(lb) or {}).get('m_wheel')!r}: {EXCLUDED_WHY}")
                    elif lb not in keep:
                        point_level.setdefault(w, {})[lb] = (
                            f"вердикт v3.2 {pts[lb].get('verdict_v32')!r}, расход {pts[lb].get('m_wheel')!r}: запись есть, "
                            "расхода нет — точка не разрешилась (unresolved), колесо не отбрасывается")
                if keep:
                    by_wheel.setdefault(w, []).append(f"{w}: точки без записи v3.2 {keep} (merge: {txt})")
                ex = [lb for lb in labels if lb in exclude.get(w, [])]
                if ex:
                    excused.setdefault(w, []).append(f"{txt} — снята для {ex}: исключены вручную (--exclude-point)")
                continue
        m = NO_PACK.match(txt)
        if m:
            w = _stage_of_job(m.group("job"), jobs)
            (by_wheel.setdefault(w, []) if w else common).append(txt)
            continue
        m = STAGE_PREFIX.match(txt)
        if m and m.group("stage") in known:
            w = m.group("stage")
            why = _excusable(txt, w, wheels.get(w) or {}, exclude.get(w) or []) if exclude.get(w) else None
            if why:
                excused.setdefault(w, []).append(f"{txt} — снята: {why}")
            else:
                by_wheel.setdefault(w, []).append(txt)
        else:
            common.append(txt)
    for w in medium_doc.get("missing") or []:
        by_wheel.setdefault(w, []).append(f"{w}: колеса нет в итоге merge")
    if medium_doc.get("passed") is False and not (medium_doc.get("problems") or medium_doc.get("missing")):
        common.append("merge passed = False без проблем и пропусков: итог несогласован")
    if not wheels:
        common.append("в итоге merge нет колёс")
    return {"common": common, "by_wheel": by_wheel, "point_level": point_level, "excused": excused,
            "excluded": {w: list(v) for w, v in exclude.items()}, "exclude_basis": basis, "exclude_refused": refused,
            "rule": ("годность — по колесу: общая причина или проблема колеса — merge_invalid этого колеса; проблема "
                     "другого колеса (например, справочного r14) не блокирует; точка с записью v3.2 без расхода — "
                     "не проблема колеса, а не разрешившаяся точка; точка, снятая вручную (--exclude-point), — не "
                     "оценённая точка, и проблемы merge, которые объясняются только ею, сняты (excused); снять можно "
                     "только точку без записи v3.2, с ненулевым кодом или названную проблемой merge (exclude_basis), "
                     "иначе — отказ (exclude_refused; build — ExcludeRefused, main — код 2)")}


def medium_invalid(medium_doc: dict, w: str, validity: dict | None = None) -> list:
    """Почему итог merge для колеса w не годится (пусто — годится): общие причины, проблемы колеса, колеса нет."""
    v = validity or medium_validity(medium_doc)
    why = list(v["common"]) + list(v["by_wheel"].get(w) or [])
    if w not in (medium_doc.get("wheels") or {}) and not any("колеса нет" in x for x in why):
        why.append(f"{w}: колеса нет в итоге merge")
    return why


def _jobs_pfrac(medium_doc: dict) -> dict:
    """{(колесо, метка): pfrac} точек файла задач, с которым шёл merge (pinned.jobs), иначе — MEDIUM_JOBS."""
    for rel in ((medium_doc.get("pinned") or {}).get("jobs"), MEDIUM_JOBS):
        for path in ((rel, _p(rel)) if rel else ()):
            try:
                j = json.load(open(path, encoding="utf-8"))
            except (OSError, ValueError):
                continue
            return {(x["stage"], x["label"]): x["pfrac"] for x in (j.get("input") or {}).get("points") or []
                    if x.get("label")}
    return {}


def build(medium_doc: dict | None = None, exclude: dict | None = None) -> dict:
    """Итог перепривязки; medium_doc — итог merge (--medium), exclude — {колесо: [метки]} точек, снятых вручную
    (--exclude-point, MEDIUM_RULE exclude_point)."""
    exclude = exclude or {}
    cases_doc = load(CASES)
    stages = {st["id"]: st for v in cases_doc["variants"] for st in v["stages"]}
    probe, mid, fb = load(PROBE2), load(MIDGRID), load(FLOW_BOUND)
    midjobs = load(MIDPOINTS_JOBS)
    cap = int(L3.load_setup(_p(SETUP))["iter_cap"])
    nodes_est = _medium_nodes_estimate() if medium_doc is not None else {}
    validity = medium_validity(medium_doc, exclude) if medium_doc is not None else None
    if validity and validity["exclude_refused"]:
        raise ExcludeRefused(
            "--exclude-point: отказ — " + "; ".join(f"{w}:{lb} — {why}" for w, v in validity["exclude_refused"].items()
                                                  for lb, why in v.items())
            + ". Исключить можно только точку, которую итог merge показывает без записи v3.2 (вердикт error), с ненулевым "
              "кодом или называет в проблеме колеса (MEDIUM_RULE exclude_point); решение по записанной точке вручную не "
              "меняют. Итог не записан")
    jpf = _jobs_pfrac(medium_doc) if exclude else {}
    checks, wheels = {}, {}
    for w in WHEELS:
        st = stages[w]
        p2 = probe2_points(probe, w)
        p100 = next((r for r in p2 if r["label"] == "p100"), None)
        mg = midgrid_points(mid, w, st, p100["p_out_Pa"] if p100 else None)
        r = analyze_wheel(st, p2 + mg, iter_cap=cap)
        mw = m_wheel_l3(st, 1.0)
        r.update({"role": ROLE[w], "z": int(st["args"]["z"]), "double_sided": bool(st["args"].get("double_sided")),
                  "n_passages": mw["n_passages"], "sides": mw["sides"],
                  "mesh_nodes_coarse": probe["wheels"][w].get("mesh_nodes")})
        r.update(verdict_text(w, r))
        wheels[w] = r
        # второй способ: ṁ колеса / доля 1D у точек 6fe6 = ṁ 1D (множитель каналов и сторон тот же); ṁ 1D = цель flow_bound
        m1d = float(st["args"]["m"])
        c = {"m1d_equals_flow_bound_target": abs(fb["wheels"][w]["target_kg_s"] - m1d) < 1e-9,
             "probe2_m_over_frac_max_rel_dev": max(abs(x["m_wheel"] / x["m_frac_1d"] / m1d - 1.0) for x in p2),
             "no_duplicate_labels": not r["duplicate_labels"], "healthy_below_collapse": r["healthy_below_collapse"]}
        lines = ((mid.get("runs") or {}).get("mid") or {}).get("lines_l3", {}).get(w, {})
        ls33 = ((lines.get(ALONG_VERSION) or {}).get("line") or {}).get("last_stable")
        if ls33:
            mine = next(x for x in mg if x["label"] == L3.point_label(ls33["pfrac"]))
            c["midgrid_m_wheel_matches_reverdict_v33_line"] = abs(mine["m_wheel"] / ls33["m_wheel"] - 1.0) < 1e-12
        for pt in midjobs["input"]["points"]:      # давление выхода точек основы 2942 (p115, p105) — записано в задании
            if pt["stage"] == w:
                mine = next(x for x in mg if abs(x["pfrac"] - pt["pfrac"]) < 1e-9)
                c[f"p_out_{L3.point_label(pt['pfrac'])}_matches_midpoints_jobs"] = (
                    abs(mine["p_out_Pa"] / pt["p_base_target_Pa"] - 1.0) < 1e-9)
        # второй способ для точки 1D на линии SU2: l3_line.line_summary пробы (по success v3.2) — где у неё есть design
        des = (probe["wheels"][w]["line"].get("design") or {})
        if des.get("pr_tt") is not None:
            c["design_pr_matches_probe2_l3_line"] = abs(r["design_1d_on_su2_line"]["pr_tt"] / des["pr_tt"] - 1.0) < 1e-12
            c["sm_1d_flow_matches_probe2_l3_line"] = abs(r["surge_margin_lower_bound"]["at_1d_flow_l3_line"]
                                                         - probe["wheels"][w]["line"]["surge_margin_lower_bound"]) < 1e-12
        checks[w] = c
        if medium_doc is not None:
            bad = medium_invalid(medium_doc, w, validity)
            mw_doc = (medium_doc.get("wheels") or {}).get(w)
            if not mw_doc and w not in (medium_doc.get("expected") or []) + (medium_doc.get("missing") or []):
                continue
            if bad:
                r["medium_decision"] = {"decision": "merge_invalid", "why": bad}
                continue
            exw = {lb: jpf.get((w, lb), int(lb[1:]) / 100.0) for lb in exclude.get(w) or []}
            rm = analyze_wheel(st, medium_points(mw_doc, exw), iter_cap=cap)
            r["medium"] = {k: rm.get(k) for k in ("points", "counts", "unfinished", "invalid", "unresolved", "gap_to_edge",
                                                  "last_healthy", "first_collapsed",
                                                  "healthy_above_first_collapse", "stall_edge", "stall_edge_beyond_line",
                                                  "last_success", "healthy_pr_max", "branch_pr_max", "design_pr_reached",
                                                  "design_pr_reached_below_collapse", "relined", "relined_missing",
                                                  "design_1d_on_su2_line", "throttle_1d", "choke",
                                                  "surge_margin_lower_bound") if k in rm}
            est = nodes_est.get(w)
            r["medium"]["mesh_nodes"] = {"NPOIN": mw_doc.get("mesh_nodes"), "estimate": est,
                                         "over_estimate_hi": (mw_doc["mesh_nodes"] / est[1])
                                         if est and _fin(mw_doc.get("mesh_nodes")) else None}
            r["medium_decision"] = medium_compare(r, r["medium"])
            if validity["point_level"].get(w):
                r["medium_decision"]["merge_point_level"] = validity["point_level"][w]
            if exw:
                r["medium_decision"]["excluded_points"] = {lb: EXCLUDED_WHY for lb in exw}
                r["medium_decision"]["exclude_basis"] = validity["exclude_basis"].get(w) or {}
                r["medium_decision"]["merge_excused"] = validity["excused"].get(w) or []
    ok = all(v is True or (isinstance(v, float) and v < 1e-6) for c in checks.values() for v in c.values())
    doc = {
        "about": ("Перепривязка рабочей точки колёс L3 к линии SU2 (su2_reline.py): проба 6fe6 и плотная сетка 2942 сведены "
                  "по колесу; ṁ колеса — как l3_line.point_record; π и η — SU2 (полные параметры); интерполяция — оценка"),
        "date": DATE,
        "inputs": {rel: sha256(rel) for rel in (PROBE2, MIDGRID, CASES, FLOW_BOUND, MIDPOINTS_JOBS, SETUP)},
        "rules": {"healthy": (f"вердикт {GATE_VERSION} в {list(HEALTHY)}, не сорвана, не недосчитана, с записью и левее "
                              f"первой сорванной точки (ветвь); {ALONG_VERSION} — рядом, справочно"),
                  "collapse": f"ṁ колеса < {COLLAPSE_FRAC} x ṁ 1D",
                  "unfinished": MEDIUM_RULE["unfinished"] + f" (потолок {cap})",
                  "invalid": MEDIUM_RULE["invalid"] + f" (вердикты {list(INVALID_VERDICTS)})",
                  "unresolved": MEDIUM_RULE["unresolved"] + f" (вердикты {list(UNRESOLVED_VERDICTS)}; потолок {cap})",
                  "gap_to_edge": ("не оценённые точки (не установились, недосчитаны, без записи, не разрешились) правее "
                                  "последней здоровой ветви и левее первой сорванной (или до конца линии)"),
                  "strict_json": ("вывод — строгий JSON (без NaN и Infinity): не конечное число записано null, а ключ — в "
                                  "non_finite ближайшего словаря с исходным значением"),
                  "relined": ("π 1D -> ṁ, η, pfrac линейно по π между соседними точками ветви; через сорванную точку и "
                              "без экстраполяции; interp_spread — хорда против парабол через соседнюю точку"),
                  "design_1d_on_su2_line": ("по формуле l3_line.line_summary design на ветви success + established "
                                            "(у l3_line ветвь — только success; по ней у r01 и r25 значения нет): π и η "
                                            "при ṁ 1D линейно по расходу на ветви"),
                  "throttle_1d": "пересечение ветви с π/ṁ = π_1D/ṁ_1D — рабочая точка, если турбина остаётся по 1D",
                  "design_pr_reached": "наибольшая π здоровых точек >= π 1D (meanline.PRs); _below_collapse — на ветви",
                  "surge_margin_lower_bound": ("формула l3_line.line_summary: (π_ls/ṁ_ls)/(π_d/ṁ_d) − 1, ls и d — на "
                                               "ветви success + established (у l3_line — только success); "
                                               "at_1d_flow_l3_line — d — точка SU2 при ṁ 1D, at_1d_throttle_line — d — "
                                               "точка 1D (π и ṁ одномерной модели), at_relined — d — перепривязанная"),
                  "medium": MEDIUM_RULE,
                  "v33_note": ("v3.3 у точек 6fe6 не пересчитана (истории не в репозитории; l3_v3_probe2_flags.json — "
                               "только v3.2): None; у точек 2942 — перевердикт reverdict_v33.py")},
        "wheels": wheels, "checks": checks, "checks_passed": ok,
        "summary": [f"{w}: {wheels[w]['verdict']} — {wheels[w]['proposal']}" for w in WHEELS],
        "note": "числа — оценка модели (RANS одного канала, первый порядок, без зазора, сетка coarse)",
    }
    if medium_doc is not None:
        doc["medium_merge"] = {k: medium_doc.get(k) for k in ("about", "passed", "problems", "missing", "expected",
                                                              "skipped_lost", "setup_sha256", "cases_sha256")}
        doc["medium_merge"]["validity"] = validity
        doc["medium_merge"]["excluded_points"] = {w: list(v) for w, v in exclude.items()}
        doc["medium_decisions"] = {w: wheels[w]["medium_decision"]["decision"] for w in WHEELS
                                   if "medium_decision" in wheels[w]}
    return doc


NON_FINITE_WHY = "не конечное число (NaN или Infinity: например, расход расходящегося SU2 в итоге merge) — записано null"


def strict(x):
    """Копия x для строгого JSON: не конечное число -> None, а ключ (у элемента списка — «ключ[i]») — в non_finite
    ближайшего словаря: {ключ: {"value": "nan" | "inf" | "-inf", "why": NON_FINITE_WHY}}."""
    def bad(v):
        return isinstance(v, float) and not math.isfinite(v)

    def seq(v, key, nf):
        out = []
        for i, e in enumerate(v):
            if bad(e):
                out.append(None)
                if nf is not None:
                    nf[f"{key}[{i}]"] = {"value": repr(e), "why": NON_FINITE_WHY}
            else:
                out.append(strict(e))
        return out
    if isinstance(x, dict):
        out, nf = {}, {}
        for k, v in x.items():
            if bad(v):
                out[k] = None
                nf[k] = {"value": repr(v), "why": NON_FINITE_WHY}
            elif isinstance(v, (list, tuple)):
                out[k] = seq(v, k, nf)
            else:
                out[k] = strict(v)
        if nf:
            out["non_finite"] = dict(out.get("non_finite") or {}, **nf)
        return out
    if isinstance(x, (list, tuple)):
        return seq(x, "", None)
    return None if bad(x) else x


def dumps(doc: dict) -> str:
    """Строгий JSON (allow_nan=False): не конечные числа — null с пометкой non_finite (strict)."""
    return json.dumps(strict(doc), ensure_ascii=False, indent=1, allow_nan=False) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="файл совпадает с пересчётом")
    ap.add_argument("--medium", default=None, help="итог l3_line_medium.py merge")
    ap.add_argument("--out", default=None)
    ap.add_argument("--exclude-point", action="append", default=[], metavar="КОЛЕСО:МЕТКА",
                    help=("только с --medium: снять точку без записи v3.2 (error) или с ненулевым кодом с колеса — она не "
                          "оценена, а проблемы merge, которые объясняются только ею, сняты (MEDIUM_RULE exclude_point); "
                          "точку, которую итог merge так не показывает и в проблемах не называет, снять нельзя — код 2, "
                          "итог не пишется; можно несколько"))
    a = ap.parse_args(argv)
    out = a.out or OUT
    if a.medium and not a.out:
        raise SystemExit("--medium пишет в отдельный файл: задайте --out")
    if a.exclude_point and not a.medium:
        raise SystemExit("--exclude-point — только с --medium")
    exclude = parse_exclude(a.exclude_point)
    try:
        doc = build(json.load(open(a.medium, encoding="utf-8")) if a.medium else None, exclude)
    except ExcludeRefused as e:          # решение по записанной точке вручную не меняют: итог не пишется
        print(str(e), file=sys.stderr)
        return 2
    text = dumps(doc)
    if a.check:
        same = os.path.isfile(out) and open(out, encoding="utf-8").read() == text
        print("✓ совпадает" if same else "✗ файл устарел")
        return 0 if same and doc["checks_passed"] else 1
    with open(out, "w", encoding="utf-8") as f:
        f.write(text)
    for s in doc["summary"]:
        print(s)
    rc = 0 if doc["checks_passed"] else 1
    for w, dec in (doc.get("medium_decisions") or {}).items():
        md = doc["wheels"][w]["medium_decision"]
        mn = (doc["wheels"][w].get("medium") or {}).get("mesh_nodes") or {}
        opt = "" if w in MEDIUM_REQUIRED else " (справочно: не блокирует обязательные колёса)"
        print(f"medium {w}{opt}: {dec} — {md.get('why')}; узлов {mn.get('NPOIN')} при оценке {mn.get('estimate')}"
              + (f"; исключены вручную {sorted(md['excluded_points'])}" if md.get("excluded_points") else ""))
        if dec == "merge_invalid" and w in MEDIUM_REQUIRED:      # код 1 — только у обязательного колеса
            rc = 1
    if a.medium and not any(w in (doc.get("medium_decisions") or {}) for w in MEDIUM_REQUIRED):
        print(f"medium: нет решения ни по одному обязательному колесу {list(MEDIUM_REQUIRED)}")
        rc = 1
    print(f"проверки: {doc['checks_passed']}; {os.path.relpath(out, ROOT)}")
    return rc


if __name__ == "__main__":
    sys.exit(main())
