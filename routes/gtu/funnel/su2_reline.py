#!/usr/bin/env python3
"""Перепривязка рабочей точки колёс L3 к линии SU2 (без AWS и без решателя): точки пробы 6fe6 и плотной сетки 2942 по
колесу сводятся в одну линию, расход колеса — как у l3_line.py (point_record: ṁ канала x число каналов 360/угол
периодичности x сторон), вердикт каждой точки — по всем записанным версиям критериев (v3.2 — ворота, v3.3 — рядом).

По колесу: здоровая ветвь — точки success или established по v3.2, не сорванные, не недосчитанные, с записью и левее
первой сорванной точки (здоровые точки правее первой сорванной в ветвь не входят и перечислены отдельно); последняя
здоровая точка ветви и первая сорванная — граница срыва; точки без записи (вердикт error / not_base / diverged или нет
расхода) — invalid: не здоровы и не сорваны. На ветви (оценка, интерполяция):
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

С --medium (итог l3_line_medium.py merge) — те же числа на сетке medium и решение по правилу MEDIUM_RULE: итог merge с
проблемами — merge_invalid; отмена перепривязки — только при аэродинамическом признаке срыва ниже π 1D, без него (точки
у границы недосчитаны, без записи или не установились) — incomplete; сравнение сеток — по общим здоровым точкам без
интерполяции (ṁ и π), рабочая точка — по medium.

  python3 routes/gtu/funnel/su2_reline.py                       # пишет aws/l3_v3/su2_reline_KV-3.json
  python3 routes/gtu/funnel/su2_reline.py --check               # файл совпадает с пересчётом
  python3 routes/gtu/funnel/su2_reline.py --medium <merge.json> --out <файл>

Числа — оценка модели: RANS одного канала, первый порядок (η занижен), без зазора (η завышен), сетка coarse.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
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
STATES = ("healthy", "not_healthy", "collapsed", "unfinished", "invalid")
INVALID_VERDICTS = ("error", "not_base", "diverged")   # нет записи, история не дошла до основы, NaN: о срыве не говорят
# Правило решения по сетке medium (принято до счёта medium; решение — medium_compare):
MEDIUM_RULE = {
    "flow_tol": 0.01, "min_shared": 2,
    "order": ["merge_invalid — итог merge не пройден (passed не true, проблема колеса или колеса нет; у merge проблема — и "
              "пакет без части точек, ненулевой код точки или задачи, точка без записи v3.2, итог не последней попытки): "
              "решения нет",
              "reline_cancelled — на ветви medium до срыва π 1D не достигнута, и это показано аэродинамически: π 1D "
              "достигнута здоровой точкой только правее первой сорванной, или следующая за последней здоровой рассчитанная "
              "точка сорвана (между ними нет недосчитанных, без записи и не установившихся точек): колесо — исключить или "
              "перепроектировать, как r25",
              "incomplete — π 1D на ветви не достигнута, но признака срыва ниже π 1D нет: правее последней здоровой точки "
              "(до первой сорванной или до конца линии) есть недосчитанные, без записи или не установившиеся точки, или "
              "линия кончилась раньше π 1D без сорванных точек: решения нет, досчитать перечисленные точки (recompute) или "
              "продлить линию; перепривязка coarse до этого не меняется",
              "not_bracketed — π 1D на ветви до срыва достигнута, но снизу её не охватывает здоровая точка (например, "
              "p100 на medium не здорова): решения нет, досчитать точку левее",
              "confirmed — общих здоровых точек coarse и medium (без интерполяции) не меньше min_shared, у каждой "
              "|Δṁ| <= flow_tol и |Δπ| <= pr_tol: линия coarse подтверждена сеткой",
              "reline_to_medium — иначе: линия зависит от сетки, рабочая точка — по medium"],
    "operating_point": "в обоих последних случаях рабочая точка — ṁ, η, pfrac при π 1D на ветви medium (оценка, интерполяция)",
    "pr_tol": ("flow_tol x ṁ перепривязки coarse / (π 1D x наибольший |dṁ/dπ| ветви coarse на отрезке перепривязки и "
               "соседних): сдвиг π, который при этом наклоне сдвигает ṁ при π 1D на flow_tol (оценка)"),
    "stall_edge": ("граница срыва — первая сорванная точка; здоровые точки правее неё в ветвь не входят (запас — по "
                   "последней здоровой левее неё); сорванных точек на линии нет — граница не левее последней здоровой "
                   "точки (если правее неё есть неоценённые точки — граница там не определена), запас — оценка снизу по "
                   "последней здоровой, решение по перепривязке от этого не меняется"),
    "unfinished": ("точка остановлена сроком (stopped_by_time) или established при итерациях меньше потолка без "
                   "останова по потолку — недосчитана: не здорова и не сорвана, в ветвь и границу не входит"),
    "invalid": ("у точки нет записи: вердикт v3.2 error, not_base (история не дошла до основы) или diverged (NaN), либо "
                "расход не записан — не здорова и не сорвана, в ветвь и границу не входит (у merge точка error — проблема)"),
    "why": ("8bd7 (coarse -> medium, π 0,75): расход канала при том же давлении −0,01…−0,06 %, π +0,8…+2,2 %. Рабочая "
            "точка при π 1D сдвигается от сетки через сдвиг π x наклон ветви: у r01 наклон |dṁ/dπ| 0,92 (p100–p110) … "
            "2,68 (p110–p112) кг/с на единицу π, сдвиг π на 2,2 % — это +0,3…+1,0 % расхода (оценка). Поэтому сетки "
            "сравниваются в общих точках без интерполяции: ṁ — с допуском 1 % (втрое меньше отклонения перепривязки "
            "r01 от 1D, +3,3 %), π — с допуском pr_tol (у r01 ≈ 2,2 %). Сравнение перепривязанных расходов coarse и "
            "medium не решает: хорда p100–p110 на вогнутой ветви ṁ(π) занижает ṁ coarse на 0,2–0,6 % "
            "(interp_spread), у medium отрезок другой. Отмена перепривязки — самое сильное решение, поэтому только по "
            "признаку срыва: недосчитанная точка (например, сетка medium крупнее оценки и SU2 упёрся в срок) о срыве не "
            "говорит.")}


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
    """Почему у точки нет записи (None — запись есть): вердикт версии ворот не записан, error, not_base или diverged, либо
    расход колеса не записан. Такая точка о срыве не говорит — не collapsed."""
    v = pt["verdicts"].get(GATE_VERSION)
    if v is None or v in INVALID_VERDICTS:
        return f"вердикт {GATE_VERSION} {v!r}"
    if not _fin(pt.get("m_wheel")):
        return "расход колеса не записан"
    return None


def classify(pt: dict, m1d: float, collapse_frac: float = COLLAPSE_FRAC, iter_cap: int | None = None) -> str:
    """unfinished — недосчитана (unfinished()); invalid — нет записи (invalid()); collapsed — ṁ колеса < collapse_frac x
    ṁ 1D; healthy — не сорвана и вердикт версии ворот success/established; иначе not_healthy (поток цел, но точка не
    установилась)."""
    if unfinished(pt, iter_cap):
        return "unfinished"
    if invalid(pt):
        return "invalid"
    if pt["m_wheel"] < collapse_frac * m1d:
        return "collapsed"
    return "healthy" if pt["verdicts"].get(GATE_VERSION) in HEALTHY else "not_healthy"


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
           "invalid": {r["label"]: r["invalid"] for r in pts if r.get("invalid")}}
    keep = ("label", "pfrac", "p_out_Pa", "run", "m_wheel", "pr_tt", "eta_tt", "verdicts")
    out["last_healthy"] = {k: ls[k] for k in keep} if ls else None
    out["first_collapsed"] = {k: fc[k] for k in keep} if fc else None
    out["healthy_above_first_collapse"] = [r["label"] for r in healthy if fc and r["pfrac"] > fc["pfrac"]]
    out["healthy_below_collapse"] = not out["healthy_above_first_collapse"]
    # точки правее последней здоровой ветви и левее первой сорванной (или до конца линии), которые не оценены: недосчитаны,
    # без записи или не установились — между последней здоровой и срывом нет аэродинамического признака
    out["gap_to_edge"] = [r["label"] for r in pts if r["state"] in ("not_healthy", "unfinished", "invalid")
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
        alt = (f"; другой путь — турбина и цикл по 1D: рабочая точка на дроссельной линии 1D, ṁ {th['m_wheel']:.2f} кг/с, "
               f"π {th['pr_tt']:.2f}, pfrac {th['pfrac']:.3f}, запас по срыву {sm['at_1d_throttle_line'] * 100:.1f} % "
               "(оценка)" if th else "")
        return {"verdict": "reline", "text": head,
                "proposal": (f"перепривязать рабочую точку {w} к линии SU2: ṁ {rl['m_wheel']:.2f} кг/с при π "
                             f"{d['pr_tt']:.3f} (pfrac ≈ {rl['pfrac']:.3f}) вместо 1D {d['m_kg_s']:g} кг/с; для этого "
                             f"пропускная способность турбины и расход цикла — на {rl['dev_from_1d_pct']:+.1f} % (оценка); "
                             f"запас до запирания у новой точки {ch['margin_at_relined_pct']:.1f} % (крутая часть линии)"
                             f"{alt}; подтвердить на сетке medium у границы срыва"),
                "applied": ("задание jobs_su2_medium_stall_6fe6.json (make_jobs_su2_medium_stall.py): линия medium "
                            "pfrac 1,00–1,15 (8 точек, охватывает перепривязанную точку, точку дроссельной линии 1D и "
                            "границу срыва); решение по итогу — MEDIUM_RULE (su2_reline.py --medium); выбор между "
                            "перепривязкой и турбиной по 1D — после medium, вместе с расчётом турбины")}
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


def _between(points: list, lo: float | None, hi: float | None, states=("not_healthy", "unfinished", "invalid")) -> list:
    """Метки точек состояний states строго между pfrac lo и hi (None — без границы)."""
    return [p["label"] for p in sorted(points or [], key=lambda r: r["pfrac"]) if p.get("state") in states
            and (lo is None or p["pfrac"] > lo) and (hi is None or p["pfrac"] < hi)]


def medium_compare(coarse: dict, medium: dict, rule: dict | None = None) -> dict:
    """Решение по итогу medium (MEDIUM_RULE, по порядку order): reline_cancelled (только по признаку срыва), incomplete,
    not_bracketed, confirmed, reline_to_medium; not_comparable — нет перепривязки на coarse (merge_invalid решает build до
    вызова)."""
    g = dict(MEDIUM_RULE, **(rule or {}))
    rc, rm = coarse.get("relined"), medium.get("relined")
    if not rc:
        return {"decision": "not_comparable", "why": "на coarse нет перепривязанной точки"}
    fc = medium.get("first_collapsed")
    edge = {"stall_edge_medium": medium.get("stall_edge"),
            "first_collapsed_medium": {"label": fc["label"], "pfrac": fc["pfrac"]} if fc else None,
            "healthy_above_first_collapse": medium.get("healthy_above_first_collapse") or [],
            "unfinished_medium": medium.get("unfinished") or {}, "invalid_medium": medium.get("invalid") or {},
            "gap_to_edge_medium": medium.get("gap_to_edge") or []}
    if not fc:
        edge["stall_edge_beyond_line"] = medium.get("stall_edge_beyond_line")
    ls = medium.get("last_healthy")
    pr1d = (coarse.get("design_1d") or {}).get("pr_tt")
    if not medium.get("design_pr_reached_below_collapse"):
        bpm = dict(branch_pr_max_medium=medium.get("branch_pr_max"), healthy_pr_max_medium=medium.get("healthy_pr_max"))
        if medium.get("design_pr_reached"):          # здоровая точка с π >= π 1D есть, но только правее первой сорванной
            return dict(edge, **bpm, decision="reline_cancelled",
                        why=(f"граница срыва на medium левее точки π 1D: π 1D достигнута только правее первой сорванной "
                             f"{fc['label']} (pfrac {fc['pfrac']}); на ветви до срыва наибольшая π "
                             f"{_f(medium.get('branch_pr_max'))}"))
        gap = edge["gap_to_edge_medium"]
        if fc and not gap:                          # следующая за последней здоровой рассчитанная точка сорвана
            return dict(edge, **bpm, decision="reline_cancelled",
                        why=("граница срыва на medium левее точки π 1D: " +
                             (f"последняя здоровая {ls['label']} (π {_f(ls['pr_tt'])} < π 1D {_f(pr1d)}), следующая "
                              f"рассчитанная точка {fc['label']} сорвана" if ls else
                              f"сорвана уже первая рассчитанная точка {fc['label']}, здоровых левее нет")))
        return dict(edge, **bpm, decision="incomplete", recompute=gap, extend_right=not gap and not fc,
                    why=((f"π 1D на medium здоровой точкой не достигнута, но признака срыва ниже π 1D нет: правее "
                          f"последней здоровой {ls['label'] if ls else '—'} " +
                          (f"до первой сорванной {fc['label']} " if fc else "") +
                          f"точки {', '.join(gap)} не оценены (недосчитаны, без записи или не установились) — "
                          "досчитать их; перепривязка coarse не меняется") if gap else
                         ("π 1D правее последней точки линии medium, сорванных точек нет — продлить линию вправо; "
                          "перепривязка coarse не меняется")))
    if not rm:
        lo_branch = min((p["pfrac"] for p in medium.get("points") or [] if p.get("state") == "healthy"
                         and (not fc or p["pfrac"] < fc["pfrac"])), default=None)
        return dict(edge, decision="not_bracketed", recompute=_between(medium.get("points"), None, lo_branch),
                    why="π 1D на ветви medium до срыва достигнута, но снизу не охвачена здоровой точкой: досчитать точку левее")
    rows = _shared(coarse, medium)
    s = (rc.get("interp_spread") or {}).get("dm_dpr_abs_max")
    tol = pr_tol(rc, g["flow_tol"])
    ok_m = all(abs(x["dm"]) <= g["flow_tol"] for x in rows)
    ok_pr = tol is not None and all(abs(x["dpr"]) <= tol for x in rows)
    enough = len(rows) >= g["min_shared"]
    out = dict(edge, shared_points=rows, flow_tol=g["flow_tol"], pr_tol=tol, dm_dpr_abs_max_coarse=s,
               shared_ok={"enough": enough, "flow": ok_m, "pr": ok_pr},
               operating_point_medium={k: rm.get(k) for k in ("m_wheel", "pr_tt", "eta_tt", "pfrac", "p_out_Pa",
                                                               "between", "basis")},
               m_relined_coarse=rc["m_wheel"], m_relined_medium=rm["m_wheel"],
               flow_change_relined=rm["m_wheel"] / rc["m_wheel"] - 1.0,
               coarse_interp_band=[(rc.get("interp_spread") or {}).get("m_min"), (rc.get("interp_spread") or {}).get("m_max")],
               eta_relined_coarse=rc["eta_tt"], eta_relined_medium=rm["eta_tt"],
               sm_at_relined_medium=(medium.get("surge_margin_lower_bound") or {}).get("at_relined"))
    seg = [next(p["pfrac"] for p in medium["points"] if p["label"] == x) for x in rm["between"]]
    out["relined_segment_not_rated"] = _between(medium.get("points"), min(seg), max(seg))
    out["decision"] = "confirmed" if (enough and ok_m and ok_pr) else "reline_to_medium"
    out["why"] = ("общие точки coarse и medium совпали в допуске: линия coarse подтверждена; рабочая точка — по medium"
                  if out["decision"] == "confirmed" else
                  (f"общих здоровых точек {len(rows)} < {g['min_shared']}" if not enough else
                   "в общих точках ṁ или π изменились больше допуска") + ": рабочая точка — по medium")
    if edge["healthy_above_first_collapse"]:
        out["note_edge"] = (f"здоровые точки правее первой сорванной ({', '.join(edge['healthy_above_first_collapse'])}) "
                            "в ветвь не входят: граница срыва и запас — по первой сорванной")
    return out


def _medium_nodes_estimate() -> dict:
    """{колесо: [низ, верх]} оценки узлов сетки medium из файла задач (если он есть)."""
    try:
        j = load(MEDIUM_JOBS)
    except (OSError, ValueError):
        return {}
    return {p["stage"]: p["nodes_medium_estimate"] for p in j.get("packs") or []}


def medium_points(mw_doc: dict) -> list:
    """Точки колеса из итога l3_line_medium.py merge: вердикт ворот — verdict_v32, рядом — verdict_v33."""
    keep = ("label", "pfrac", "p_out_Pa", "m_in_passage", "m_wheel", "m_frac_1d", "pr_tt", "eta_tt", "imbalance_mean",
            "iters_total", "seconds_total", "stopped_by_time", "iter_cap_hit", "mesh_level", "mesh_nodes")
    return [dict({k: x.get(k) for k in keep}, run="medium",
                 verdicts={GATE_VERSION: x.get("verdict_v32"), ALONG_VERSION: x.get("verdict_v33")},
                 p_out_source="записано в точке", m_wheel_source="l3_line.point_record на машине")
            for x in mw_doc.get("points") or []]


def medium_invalid(medium_doc: dict, w: str) -> list:
    """Почему итог merge для колеса не годится (пусто — годится): passed не true, проблемы колеса, колеса нет."""
    why = []
    if medium_doc.get("passed") is not True:
        why.append(f"merge passed = {medium_doc.get('passed')!r}")
    why += [p for p in medium_doc.get("problems") or [] if str(p).startswith(f"{w}:")]
    if w in (medium_doc.get("missing") or []) or w not in (medium_doc.get("wheels") or {}):
        why.append(f"{w}: колеса нет в итоге merge")
    return why


def build(medium_doc: dict | None = None) -> dict:
    cases_doc = load(CASES)
    stages = {st["id"]: st for v in cases_doc["variants"] for st in v["stages"]}
    probe, mid, fb = load(PROBE2), load(MIDGRID), load(FLOW_BOUND)
    midjobs = load(MIDPOINTS_JOBS)
    cap = int(L3.load_setup(_p(SETUP))["iter_cap"])
    nodes_est = _medium_nodes_estimate() if medium_doc is not None else {}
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
            bad = medium_invalid(medium_doc, w)
            mw_doc = (medium_doc.get("wheels") or {}).get(w)
            if not mw_doc and w not in (medium_doc.get("expected") or []):
                continue
            if bad:
                r["medium_decision"] = {"decision": "merge_invalid", "why": bad}
                continue
            rm = analyze_wheel(st, medium_points(mw_doc), iter_cap=cap)
            r["medium"] = {k: rm.get(k) for k in ("points", "counts", "unfinished", "invalid", "gap_to_edge",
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
                  "gap_to_edge": ("не оценённые точки (не установились, недосчитаны, без записи) правее последней здоровой "
                                  "ветви и левее первой сорванной (или до конца линии)"),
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
        doc["medium_decisions"] = {w: wheels[w]["medium_decision"]["decision"] for w in WHEELS
                                   if "medium_decision" in wheels[w]}
    return doc


def dumps(doc: dict) -> str:
    return json.dumps(doc, ensure_ascii=False, indent=1) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="файл совпадает с пересчётом")
    ap.add_argument("--medium", default=None, help="итог l3_line_medium.py merge")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    out = a.out or OUT
    if a.medium and not a.out:
        raise SystemExit("--medium пишет в отдельный файл: задайте --out")
    doc = build(json.load(open(a.medium, encoding="utf-8")) if a.medium else None)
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
        print(f"medium {w}: {dec} — {md.get('why')}; узлов {mn.get('NPOIN')} при оценке {mn.get('estimate')}")
        if dec == "merge_invalid":
            rc = 1
    print(f"проверки: {doc['checks_passed']}; {os.path.relpath(out, ROOT)}")
    return rc


if __name__ == "__main__":
    sys.exit(main())
