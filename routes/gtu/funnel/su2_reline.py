#!/usr/bin/env python3
"""Перепривязка рабочей точки колёс L3 к линии SU2 (без AWS и без решателя): точки пробы 6fe6 и плотной сетки 2942 по
колесу сводятся в одну линию, расход колеса — как у l3_line.py (point_record: ṁ канала x число каналов 360/угол
периодичности x сторон), вердикт каждой точки — по всем записанным версиям критериев (v3.2 — ворота, v3.3 — рядом).

По колесу: последняя здоровая точка (success или established по v3.2 и без срыва расхода) и первая сорванная; расход и
η при расчётной π одномерной модели — линейной интерполяцией по π на здоровой ветви (оценка, интерполяция), отклонение
расхода от 1D; оценка снизу запаса по срыву по формуле l3_line.line_summary (π/ṁ последней здоровой к π/ṁ рабочей
точки − 1) — и у точки 1D (ṁ и π одномерной модели), и у перепривязанной (ṁ SU2 при π 1D); флаг design_pr_reached
(наибольшая π здоровой ветви >= π 1D); вердикт и предложение по колесу — с тем, что из него уже применено.

С --medium (итог l3_line_medium.py merge) — те же числа на сетке medium и сравнение с coarse по правилу MEDIUM_RULE
(что подтверждает перепривязку и что меняет решение).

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
# Правило сравнения medium с coarse (принято до счёта medium): 8bd7 (coarse -> medium, π 0,75) — расход канала
# изменился на 0,01–0,06 %, π на 0,8–2,2 %; перепривязка подтверждена, если на medium π 1D достигнута, ṁ при ней
# отличается от coarse не больше FLOW_TOL и граница срыва не левее перепривязанной точки.
MEDIUM_RULE = {"flow_tol": 0.01, "why": ("8bd7: расход канала coarse -> medium −0,01…−0,06 % (π 0,75), π +0,8…+2,2 %; "
                                          "1 % — в 16 раз больше наблюдённого изменения расхода и втрое меньше "
                                          "отклонения перепривязки r01 от 1D (+3,3 %): больше 1 % — расход точки "
                                          "зависит от сетки и перепривязывать надо по medium")}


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


def classify(pt: dict, m1d: float, collapse_frac: float = COLLAPSE_FRAC) -> str:
    """collapsed — ṁ колеса < collapse_frac x ṁ 1D; healthy — не сорвана и вердикт версии ворот success/established;
    иначе not_healthy (поток цел, но точка не установилась)."""
    if not _fin(pt.get("m_wheel")) or pt["m_wheel"] < collapse_frac * m1d:
        return "collapsed"
    return "healthy" if pt["verdicts"].get(GATE_VERSION) in HEALTHY else "not_healthy"


def interp_at_pr(pr: float, healthy: list) -> dict | None:
    """ṁ, η и pfrac при π = pr: линейно по π между соседними по давлению здоровыми точками, π которых охватывает pr;
    вне ветви — None (экстраполяции нет)."""
    hs = sorted(healthy, key=lambda r: r["pfrac"])
    for a, b in zip(hs, hs[1:]):
        if a["pr_tt"] != b["pr_tt"] and min(a["pr_tt"], b["pr_tt"]) <= pr <= max(a["pr_tt"], b["pr_tt"]):
            t = (pr - a["pr_tt"]) / (b["pr_tt"] - a["pr_tt"])

            def lin(k):
                return a[k] + t * (b[k] - a[k]) if _fin(a.get(k)) and _fin(b.get(k)) else None
            return {"pr_tt": pr, "m_wheel": lin("m_wheel"), "eta_tt": lin("eta_tt"), "pfrac": lin("pfrac"),
                    "p_out_Pa": lin("p_out_Pa"), "between": [a["label"], b["label"]], "t": t,
                    "basis": "оценка, интерполяция (линейно по π между соседними здоровыми точками)"}
    return None


def surge_lb(ls: dict, pr_d: float, m_d: float) -> float | None:
    """l3_line.line_summary: surge_margin_lower_bound = (π_ls/ṁ_ls) / (π_d/ṁ_d) − 1."""
    if not all(_fin(x) for x in (ls.get("pr_tt"), ls.get("m_wheel"), pr_d, m_d)) or ls["m_wheel"] <= 0 or m_d <= 0:
        return None
    return (ls["pr_tt"] / ls["m_wheel"]) / (pr_d / m_d) - 1.0


def analyze_wheel(st: dict, points: list, collapse_frac: float = COLLAPSE_FRAC) -> dict:
    """Числа колеса по сведённым точкам (см. шапку модуля)."""
    a, ml = st["args"], st.get("meanline") or {}
    m1d, pr1d = float(a["m"]), float(ml.get("PRs", a["pr"]))
    pts = sorted(points, key=lambda r: (r["pfrac"], r["run"]))
    labels = [r["label"] for r in pts]
    for r in pts:
        r["state"] = classify(r, m1d, collapse_frac)
    healthy = [r for r in pts if r["state"] == "healthy"]
    collapsed = [r for r in pts if r["state"] == "collapsed"]
    ls = max(healthy, key=lambda r: r["pfrac"]) if healthy else None
    fc = min(collapsed, key=lambda r: r["pfrac"]) if collapsed else None
    out = {"design_1d": {"m_kg_s": m1d, "pr_tt": pr1d, "eta_p": ml.get("eta_p"),
                         "source": f"{CASES}: args.m, meanline.PRs (= args.pr: {abs(pr1d - float(a['pr'])) < 1e-12})"},
           "points": pts, "duplicate_labels": sorted({x for x in labels if labels.count(x) > 1}),
           "counts": {s: sum(1 for r in pts if r["state"] == s) for s in ("healthy", "not_healthy", "collapsed")}}
    keep = ("label", "pfrac", "p_out_Pa", "run", "m_wheel", "pr_tt", "eta_tt", "verdicts")
    out["last_healthy"] = {k: ls[k] for k in keep} if ls else None
    out["first_collapsed"] = {k: fc[k] for k in keep} if fc else None
    out["healthy_below_collapse"] = bool(ls and fc and ls["pfrac"] < fc["pfrac"]
                                         and all(r["pfrac"] < fc["pfrac"] for r in healthy))
    if ls and fc:
        out["stall_edge"] = {"pfrac": [ls["pfrac"], fc["pfrac"]],
                             "p_out_kPa": [round(ls["p_out_Pa"] / 1e3, 1) if _fin(ls["p_out_Pa"]) else None,
                                           round(fc["p_out_Pa"] / 1e3, 1) if _fin(fc["p_out_Pa"]) else None]}
    out["last_success"] = {}
    for ver in (GATE_VERSION, ALONG_VERSION):
        ok = [r for r in pts if r["verdicts"].get(ver) == "success" and r["state"] != "collapsed"]
        out["last_success"][ver] = max(ok, key=lambda r: r["pfrac"])["label"] if ok else None
    out["not_rated"] = {ver: [r["label"] for r in pts if r["verdicts"].get(ver) is None]
                        for ver in (GATE_VERSION, ALONG_VERSION)}
    pr_max = max((r["pr_tt"] for r in healthy), default=None)
    out["healthy_pr_max"] = pr_max
    out["design_pr_reached"] = bool(_fin(pr_max) and pr_max >= pr1d)
    rl = interp_at_pr(pr1d, healthy) if out["design_pr_reached"] else None
    if rl:
        rl["dev_from_1d_pct"] = (rl["m_wheel"] / m1d - 1.0) * 100.0
    out["relined"] = rl
    out["surge_margin_lower_bound"] = {
        "formula": "(π/ṁ последней здоровой) / (π/ṁ рабочей точки) − 1 — l3_line.line_summary, оценка снизу",
        "last_healthy": ls["label"] if ls else None,
        "at_1d_design": surge_lb(ls, pr1d, m1d) if ls else None,
        "at_relined": surge_lb(ls, rl["pr_tt"], rl["m_wheel"]) if (ls and rl) else None}
    return out


def verdict_text(w: str, r: dict) -> dict:
    """Вердикт и предложение по колесу словами — числа из r (оценка)."""
    d, rl, sm = r["design_1d"], r["relined"], r["surge_margin_lower_bound"]
    ls, fc = r["last_healthy"], r["first_collapsed"]
    edge = (f"граница срыва — между {ls['label']} и {fc['label']} ({r['stall_edge']['p_out_kPa'][0]}–"
            f"{r['stall_edge']['p_out_kPa'][1]} кПа)") if ls and fc else "сорванных точек нет"
    if r["design_pr_reached"] and rl:
        smt = (f"запас по срыву (оценка снизу) {sm['at_relined'] * 100:.1f} % у перепривязанной точки и "
               f"{sm['at_1d_design'] * 100:.1f} % у точки 1D")
        head = (f"π 1D {d['pr_tt']:.3f} достигнута на здоровой ветви (наибольшая π {r['healthy_pr_max']:.3f}, "
                f"{ls['label']}); при π 1D SU2 даёт {rl['m_wheel']:.3f} кг/с ({rl['dev_from_1d_pct']:+.2f} % к 1D "
                f"{d['m_kg_s']:g}), η {rl['eta_tt']:.4f}, pfrac {rl['pfrac']:.3f} — оценка, интерполяция "
                f"{rl['between'][0]}–{rl['between'][1]}; {edge}; {smt}")
        if w == "r14_j422_c2":
            return {"verdict": "control_ok", "text": head,
                    "proposal": ("перепривязка не нужна: расход SU2 при π 1D совпадает с 1D в пределах "
                                 f"{abs(rl['dev_from_1d_pct']):.2f} %; линия medium — контроль сетки на прошедшей ступени"),
                    "applied": ("в jobs_su2_medium_stall_6fe6.json — линия medium pfrac 0,8–1,2 (6 точек), если её "
                                "ожидаемая цена < 15 долл. (решение генератора — r14_decision)")}
        return {"verdict": "reline", "text": head,
                "proposal": (f"перепривязать рабочую точку {w} к линии SU2: ṁ {rl['m_wheel']:.2f} кг/с при π "
                             f"{d['pr_tt']:.3f} (pfrac ≈ {rl['pfrac']:.3f}) вместо 1D {d['m_kg_s']:g} кг/с; "
                             "подтвердить на сетке medium у границы срыва"),
                "applied": ("задание jobs_su2_medium_stall_6fe6.json (make_jobs_su2_medium_stall.py): линия medium "
                            "pfrac 1,00–1,15 (8 точек, охватывает перепривязанную точку и границу срыва); решение по "
                            "итогу — MEDIUM_RULE (su2_reline.py --medium)")}
    return {"verdict": "design_pr_not_reached",
            "text": (f"π 1D {d['pr_tt']:.3f} не достигнута до срыва: наибольшая π здоровой ветви "
                     f"{r['healthy_pr_max']:.3f} ({ls['label'] if ls else '—'}); {edge}; оценка снизу запаса у точки "
                     f"1D {sm['at_1d_design'] * 100:+.1f} % (меньше нуля — рабочая точка за границей срыва)"
                     if ls else f"π 1D {d['pr_tt']:.3f}: здоровых точек нет"),
            "proposal": (f"{w} — исключить из L3 или перепроектировать на уровне 1 (меньше π ступени или больше запас "
                         "по срыву); перепривязка невозможна — рабочей точки с π 1D на здоровой ветви нет"),
            "applied": ("в задание medium не включено (денег на колесо без рабочей точки не тратим); исключение из "
                        "отбора L3 / пересчёт уровня 1 — следующий шаг сборщика отбора")}


def medium_compare(coarse: dict, medium: dict, rule: dict | None = None) -> dict:
    """Решение по итогу medium (MEDIUM_RULE): confirmed — π 1D достигнута, ṁ при ней в пределах flow_tol от coarse и
    граница срыва (последняя здоровая) не левее перепривязанной точки; reline_to_medium — то же, но ṁ отличается больше
    flow_tol (точку берём по medium); reline_cancelled — на medium π 1D не достигнута или перепривязанная точка за
    границей срыва; not_comparable — нет перепривязки на coarse."""
    g = dict(MEDIUM_RULE, **(rule or {}))
    rc, rm = coarse.get("relined"), medium.get("relined")
    if not rc:
        return {"decision": "not_comparable", "why": "на coarse нет перепривязанной точки"}
    ls_m = medium.get("last_healthy")
    if not medium.get("design_pr_reached") or not rm:
        return {"decision": "reline_cancelled", "why": "на medium π 1D не достигнута на здоровой ветви",
                "healthy_pr_max_medium": medium.get("healthy_pr_max")}
    if ls_m and ls_m["pfrac"] < rm["pfrac"]:
        return {"decision": "reline_cancelled", "why": "на medium перепривязанная точка за последней здоровой"}
    d = rm["m_wheel"] / rc["m_wheel"] - 1.0
    out = {"m_relined_coarse": rc["m_wheel"], "m_relined_medium": rm["m_wheel"], "flow_change": d,
           "eta_relined_coarse": rc["eta_tt"], "eta_relined_medium": rm["eta_tt"], "flow_tol": g["flow_tol"],
           "sm_at_relined_medium": (medium.get("surge_margin_lower_bound") or {}).get("at_relined")}
    out["decision"] = "confirmed" if abs(d) <= g["flow_tol"] else "reline_to_medium"
    return out


def build(medium_doc: dict | None = None) -> dict:
    cases_doc = load(CASES)
    stages = {st["id"]: st for v in cases_doc["variants"] for st in v["stages"]}
    probe, mid, fb = load(PROBE2), load(MIDGRID), load(FLOW_BOUND)
    midjobs = load(MIDPOINTS_JOBS)
    checks, wheels = {}, {}
    for w in WHEELS:
        st = stages[w]
        p2 = probe2_points(probe, w)
        p100 = next((r for r in p2 if r["label"] == "p100"), None)
        mg = midgrid_points(mid, w, st, p100["p_out_Pa"] if p100 else None)
        r = analyze_wheel(st, p2 + mg)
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
        checks[w] = c
        if medium_doc is not None:
            mw_doc = (medium_doc.get("wheels") or {}).get(w)
            if mw_doc:
                mpts = [dict(x, run="medium", label=x["label"], verdicts={GATE_VERSION: x.get("verdict_v32"),
                                                                         ALONG_VERSION: x.get("verdict_v33")},
                             p_out_source="записано в точке", m_wheel_source="l3_line.point_record на машине")
                        for x in mw_doc["points"]]
                rm = analyze_wheel(st, mpts)
                r["medium"] = {k: rm[k] for k in ("points", "counts", "last_healthy", "first_collapsed", "stall_edge",
                                                  "last_success", "healthy_pr_max", "design_pr_reached", "relined",
                                                  "surge_margin_lower_bound") if k in rm}
                r["medium_decision"] = medium_compare(r, rm)
    ok = all(v is True or (isinstance(v, float) and v < 1e-6) for c in checks.values() for v in c.values())
    return {
        "about": ("Перепривязка рабочей точки колёс L3 к линии SU2 (su2_reline.py): проба 6fe6 и плотная сетка 2942 сведены "
                  "по колесу; ṁ колеса — как l3_line.point_record; π и η — SU2 (полные параметры); интерполяция — оценка"),
        "date": DATE,
        "inputs": {rel: sha256(rel) for rel in (PROBE2, MIDGRID, CASES, FLOW_BOUND, MIDPOINTS_JOBS)},
        "rules": {"healthy": f"вердикт {GATE_VERSION} в {list(HEALTHY)} и не сорвана; {ALONG_VERSION} — рядом, справочно",
                  "collapse": f"ṁ колеса < {COLLAPSE_FRAC} x ṁ 1D",
                  "relined": "π 1D -> ṁ, η, pfrac линейно по π между соседними здоровыми точками; без экстраполяции",
                  "design_pr_reached": "наибольшая π здоровой ветви >= π 1D (meanline.PRs)",
                  "surge_margin_lower_bound": "l3_line.line_summary: (π_ls/ṁ_ls)/(π_d/ṁ_d) − 1",
                  "medium": MEDIUM_RULE,
                  "v33_note": ("v3.3 у точек 6fe6 не пересчитана (истории не в репозитории; l3_v3_probe2_flags.json — "
                               "только v3.2): None; у точек 2942 — перевердикт reverdict_v33.py")},
        "wheels": wheels, "checks": checks, "checks_passed": ok,
        "summary": [f"{w}: {wheels[w]['verdict']} — {wheels[w]['proposal']}" for w in WHEELS],
        "note": "числа — оценка модели (RANS одного канала, первый порядок, без зазора, сетка coarse)",
    }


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
    print(f"проверки: {doc['checks_passed']}; {os.path.relpath(out, ROOT)}")
    return 0 if doc["checks_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
