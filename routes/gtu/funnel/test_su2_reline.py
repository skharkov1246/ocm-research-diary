"""Тесты перепривязки рабочей точки колёс L3 к линии SU2 (su2_reline.py) без AWS и без решателя: расход колеса — как
l3_line.point_record (каналы x стороны), классы точек (здоровая, не установилась, сорвана, недосчитана), интерполяция при
π 1D без экстраполяции и не через сорванную точку, ветвь — до первой сорванной, точка 1D на линии SU2 (как l3_line) и на
дроссельной линии 1D, оценка снизу запаса по срыву по формуле l3_line.line_summary, флаг design_pr_reached, вердикты колёс,
решение по итогу сетки medium (MEDIUM_RULE: merge_invalid по колесу, reline_cancelled только по признаку срыва — π 1D за
срывом или запас ниже SM_MIN при сорванной точке рядом, incomplete при недосчитанных, без записи и не установившихся
точках у границы или при неопределённой границе, not_bracketed, граница срыва medium против coarse — ok / moved /
undetermined, сравнение сеток в общих точках и перепривязанного расхода) через analyze_wheel, через настоящий
l3_line_medium.merge_stage и merge по настоящему файлу задач (потеря задач r14 не блокирует r01; точка с NaN — не
оценённая точка, а не merge_invalid) и путь --medium; SM_MIN — из offdesign_l1.py двумя способами; путь «турбина по
1D» у r01 отвергнут по SM_MIN; на настоящих файлах ветки — числа пробы 6fe6 и плотной сетки 2942, которые перепривязка
должна воспроизвести, и совпадение записанного su2_reline_KV-3.json с пересчётом.
Числа точек в тестах FIXTURE придуманы; пробы, перевердикт, задания колёс и итог перепривязки — настоящие файлы ветки."""
import copy
import json
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

import su2_reline as R  # noqa: E402

L3 = R.L3


# ----------------------------------------------------------------------------------------------- FIXTURE
def _st(m=20.0, pr=4.0, z=10, double=False):
    """Ступень FIXTURE: ṁ и π 1D, число лопаток, сторон."""
    return {"id": "FIXTURE_w", "args": {"m": m, "pr": pr, "z": z, "double_sided": double},
            "meanline": {"PRs": pr, "eta_p": 0.85}}


def _pt(label, pf, m, pr, eta, v32="established", v33=None, run="FIXTURE", **kw):
    return dict({"label": label, "pfrac": pf, "p_out_Pa": pf * 300000.0, "run": run, "m_wheel": m, "pr_tt": pr,
                 "eta_tt": eta, "verdicts": {R.GATE_VERSION: v32, R.ALONG_VERSION: v33}}, **kw)


def _line_fixture():
    """Линия FIXTURE: здоровая ветвь до p110 (π 4,4), p115 — сорвана (ṁ 1 % от 1D)."""
    return [_pt("p090", 0.9, 21.0, 3.6, 0.80, v32="success"),
            _pt("p100", 1.0, 20.8, 3.9, 0.83),
            _pt("p105", 1.05, 20.4, 4.2, 0.85, v33="success"),
            _pt("p110", 1.1, 19.9, 4.4, 0.86),
            _pt("p115", 1.15, 0.2, 2.5, 0.37, v32="reached_base", v33="reached_base")]


def test_m_wheel_like_l3_line_channels_and_sides():
    """ṁ колеса = ṁ канала x 360/угол x стороны: z 9 с двух сторон — x18, z 14 с одной — x14 (FIXTURE ṁ канала)."""
    a = R.m_wheel_l3(_st(z=9, double=True), 1.5)
    assert (a["n_passages"], a["sides"]) == (9, 2) and a["m_wheel"] == pytest.approx(27.0, rel=1e-12)
    b = R.m_wheel_l3(_st(z=14, double=False), 0.5)
    assert (b["n_passages"], b["sides"]) == (14, 1) and b["m_wheel"] == pytest.approx(7.0, rel=1e-12)


def test_classify_collapsed_healthy_not_healthy():
    m1d = 20.0
    assert R.classify(_pt("p1", 1.0, 9.9, 3.0, 0.8, v32="success"), m1d) == "collapsed"      # < 0,5 x 1D
    assert R.classify(_pt("p1", 1.0, 10.1, 3.0, 0.8, v32="success"), m1d) == "healthy"
    assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, v32="established"), m1d) == "healthy"
    assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, v32="reached_base"), m1d) == "not_healthy"
    # здоровость — по версии ворот v3.2; success только по v3.3 точку здоровой не делает
    assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, v32="reached_base", v33="success"), m1d) == "not_healthy"

def test_classify_invalid_never_collapsed():
    """Точка без записи — invalid, не сорвана, даже с малым расходом: нет расхода, вердикт v3.2 error / not_base / diverged
    или не записан (FIXTURE)."""
    m1d = 20.0
    assert R.classify(_pt("p1", 1.0, None, 3.0, 0.8), m1d) == "invalid"
    for v in ("error", "not_base", "diverged", None):
        assert R.classify(_pt("p1", 1.0, 0.1, 3.0, 0.8, v32=v), m1d) == "invalid", v
        assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, v32=v), m1d) == "invalid", v
    assert R.classify(_pt("p1", 1.0, 0.1, 3.0, 0.8, v32="reached_base"), m1d) == "collapsed"
    assert R.invalid(_pt("p1", 1.0, None, 3.0, 0.8)) == "расход колеса не записан"


def test_classify_unfinished():
    """Недосчитана: остановлена сроком или established раньше потолка без останова по потолку; success раньше потолка —
    останов по успеху, здорова (FIXTURE)."""
    m1d, cap = 20.0, 15000
    assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, stopped_by_time=True), m1d, iter_cap=cap) == "unfinished"
    assert R.classify(_pt("p1", 1.0, 0.1, 3.0, 0.8, stopped_by_time=True), m1d, iter_cap=cap) == "unfinished"
    assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, iters_total=9000), m1d, iter_cap=cap) == "unfinished"
    assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, iters_total=9000, iter_cap_hit=True), m1d, iter_cap=cap) == "healthy"
    assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, iters_total=15000), m1d, iter_cap=cap) == "healthy"
    assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, v32="success", iters_total=4000), m1d, iter_cap=cap) == "healthy"
    assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, iters_total=9000), m1d) == "healthy"        # потолок не задан


def test_interp_at_pr_linear_and_no_extrapolation():
    h = [p for p in _line_fixture() if p["label"] != "p115"]
    r = R.interp_at_pr(4.0, h)                    # между p100 (3,9) и p105 (4,2): t = 1/3
    assert r["between"] == ["p100", "p105"] and r["t"] == pytest.approx(1 / 3)
    assert r["m_wheel"] == pytest.approx(20.8 - 0.4 / 3)
    assert r["eta_tt"] == pytest.approx(0.83 + 0.02 / 3)
    assert r["pfrac"] == pytest.approx(1.0 + 0.05 / 3)
    assert "оценка" in r["basis"] and "интерполяция" in r["basis"]
    assert R.interp_at_pr(4.5, h) is None and R.interp_at_pr(3.5, h) is None     # вне ветви — нет
    assert R.interp_at_pr(4.0, h, barriers=[1.02]) is None                       # через сорванную точку — нет


def test_interp_on_throttle_and_spread():
    """Пересечение ветви с π/ṁ = 0,2 (FIXTURE): отрезок p100–p105, t = (0,2 x 20,8 − 3,9) / (0,3 + 0,2 x 0,4); разброс
    интерполяции — парабола через соседнюю точку; наибольший наклон соседних отрезков — 2,5 (p105–p110)."""
    h = [p for p in _line_fixture() if p["label"] != "p115"]
    th = R.interp_on_throttle(0.2, h)
    t = (0.2 * 20.8 - 3.9) / (0.3 + 0.2 * 0.4)
    assert th["between"] == ["p100", "p105"] and th["t"] == pytest.approx(t)
    assert th["pr_tt"] / th["m_wheel"] == pytest.approx(0.2) and th["pfrac"] == pytest.approx(1.0 + 0.05 * t)
    assert R.interp_on_throttle(0.3, h) is None
    sp = R.interp_spread(R.interp_at_pr(4.0, h), h)
    assert set(sp["quadratic"]) == {"p090/p100/p105", "p100/p105/p110"}
    assert sp["quadratic"]["p100/p105/p110"] == pytest.approx(R._quad(4.0, [(3.9, 20.8), (4.2, 20.4), (4.4, 19.9)]))
    assert sp["dm_dpr_abs_max"] == pytest.approx(2.5) and sp["m_min"] <= sp["linear"] <= sp["m_max"]


def test_surge_lb_formula_of_l3_line():
    """(π_ls/ṁ_ls)/(π_d/ṁ_d) − 1 (FIXTURE): 4,4/19,9 к 4,0/20 − 1."""
    v = R.surge_lb({"pr_tt": 4.4, "m_wheel": 19.9}, 4.0, 20.0)
    assert v == pytest.approx((4.4 / 19.9) / (4.0 / 20.0) - 1.0, rel=1e-12)
    assert v == pytest.approx(0.105527638, rel=1e-8)
    assert R.surge_lb({"pr_tt": 4.4, "m_wheel": 0.0}, 4.0, 20.0) is None
    assert R.surge_lb({"pr_tt": None, "m_wheel": 19.9}, 4.0, 20.0) is None


def test_analyze_wheel_reached():
    r = R.analyze_wheel(_st(), copy.deepcopy(_line_fixture()))
    assert r["counts"] == {"healthy": 4, "not_healthy": 0, "collapsed": 1, "unfinished": 0, "invalid": 0}
    assert r["gap_to_edge"] == []
    assert r["last_healthy"]["label"] == "p110" and r["first_collapsed"]["label"] == "p115"
    assert r["stall_edge"]["pfrac"] == [1.1, 1.15] and r["healthy_below_collapse"]
    assert r["design_pr_reached"] and r["healthy_pr_max"] == 4.4
    assert r["relined"]["m_wheel"] == pytest.approx(20.8 - 0.4 / 3)
    assert r["relined"]["dev_from_1d_pct"] == pytest.approx(((20.8 - 0.4 / 3) / 20.0 - 1) * 100)
    sm = r["surge_margin_lower_bound"]
    assert sm["at_1d_throttle_line"] == pytest.approx((4.4 / 19.9) / (4.0 / 20.0) - 1.0)
    assert sm["at_relined"] == pytest.approx((4.4 / 19.9) / (4.0 / (20.8 - 0.4 / 3)) - 1.0)
    # определение l3_line: π SU2 при ṁ 1D 20,0 — по расходу между p110 (19,9; 4,4) и p105 (20,4; 4,2)
    pr_d = 4.4 + (4.2 - 4.4) * (20.0 - 19.9) / (20.4 - 19.9)
    assert r["design_1d_on_su2_line"]["pr_tt"] == pytest.approx(pr_d) and r["design_1d_on_su2_line"]["inside_line"]
    assert sm["at_1d_flow_l3_line"] == pytest.approx((4.4 / 19.9) / (pr_d / 20.0) - 1.0)
    assert r["throttle_1d"]["point"]["between"] == ["p100", "p105"]
    assert r["choke"]["m_max_branch"] == 21.0 and r["choke"]["margin_at_1d_pct"] == pytest.approx(5.0)
    assert r["last_success"] == {R.GATE_VERSION: "p090", R.ALONG_VERSION: "p105"}
    v = R.verdict_text("FIXTURE_w", r)
    assert v["verdict"] == "reline" and "medium" in v["proposal"] and v["applied"]


def test_analyze_wheel_not_reached():
    """π 1D выше наибольшей π здоровой ветви — перепривязки нет, запас у точки 1D меньше нуля, вердикт — исключить."""
    r = R.analyze_wheel(_st(pr=4.5), copy.deepcopy(_line_fixture()))
    assert not r["design_pr_reached"] and r["relined"] is None
    assert r["surge_margin_lower_bound"]["at_relined"] is None
    assert r["surge_margin_lower_bound"]["at_1d_throttle_line"] < 0
    v = R.verdict_text("FIXTURE_w", r)
    assert v["verdict"] == "design_pr_not_reached" and "исключить" in v["proposal"]


def test_design_pr_reached_at_exact_max():
    """π 1D ровно равна наибольшей π здоровой ветви — достигнута (>=), точка — последняя здоровая."""
    r = R.analyze_wheel(_st(pr=4.4), copy.deepcopy(_line_fixture()))
    assert r["design_pr_reached"] and r["relined"]["m_wheel"] == pytest.approx(19.9)


def test_collapse_threshold_choice_does_not_matter_on_fixture():
    base = R.analyze_wheel(_st(), copy.deepcopy(_line_fixture()))
    for f in (0.3, 0.7, 0.9):
        r = R.analyze_wheel(_st(), copy.deepcopy(_line_fixture()), collapse_frac=f)
        assert [p["state"] for p in r["points"]] == [p["state"] for p in base["points"]]


def _coarse():
    return R.analyze_wheel(_st(), copy.deepcopy(_line_fixture()))


def _med(points):
    """Линия medium FIXTURE через тот же analyze_wheel (как в build --medium)."""
    return R.analyze_wheel(_st(), copy.deepcopy(points), iter_cap=15000)


def _scaled(m=1.0, pr=1.0, drop=(), add=()):
    pts = [dict(p, m_wheel=p["m_wheel"] * m, pr_tt=p["pr_tt"] * pr) for p in _line_fixture() if p["label"] not in drop]
    return pts + list(add)


def test_medium_compare_shared_points():
    """Сетки сравниваются в общих здоровых точках без интерполяции: ṁ +0,5 % — confirmed; ṁ +2 % — reline_to_medium;
    π +1 % — в допуске pr_tol = 0,01 x ṁ перепривязки / (π 1D x 2,5) ≈ 2,07 %, π +3 % — нет (FIXTURE)."""
    c = _coarse()
    pr_tol = 0.01 * c["relined"]["m_wheel"] / (4.0 * 2.5)
    d = R.medium_compare(c, _med(_scaled(m=1.005)))
    assert d["decision"] == "confirmed" and [x["label"] for x in d["shared_points"]] == ["p090", "p100", "p105", "p110"]
    assert d["pr_tol"] == pytest.approx(pr_tol) and d["flow_change_relined"] == pytest.approx(0.005, abs=1e-9)
    assert c["relined"]["pr_tol_medium"] == pytest.approx(pr_tol)          # тот же допуск записан в итоге coarse
    assert d["operating_point_medium"]["m_wheel"] == pytest.approx(c["relined"]["m_wheel"] * 1.005)
    assert R.medium_compare(c, _med(_scaled(m=0.9905)))["decision"] == "confirmed"
    assert R.medium_compare(c, _med(_scaled(m=0.9895)))["decision"] == "reline_to_medium"
    assert R.medium_compare(c, _med(_scaled(m=1.02)))["decision"] == "reline_to_medium"
    assert R.medium_compare(c, _med(_scaled(pr=1.01)))["decision"] == "confirmed"
    assert R.medium_compare(c, _med(_scaled(pr=1.03)))["decision"] == "reline_to_medium"
    assert R.medium_compare(c, _med(_scaled(m=1.02)), {"flow_tol": 0.05})["decision"] == "confirmed"
    # одна общая здоровая точка (p105) — сравнивать сетки не по чему: рабочая точка по medium; граница (p108 — шаг medium
    # левее p110 coarse — здорова) и запас (по p108: (4,35/19,95)/(4/ṁ) − 1 ≈ 12,5 % >= 10 %) в норме
    one = [_pt("p101", 1.01, 20.7, 3.95, 0.83), _pt("p103", 1.03, 20.5, 4.1, 0.84), _pt("p105", 1.05, 20.4, 4.2, 0.85),
           _pt("p108", 1.08, 19.95, 4.35, 0.855), _pt("p115", 1.15, 0.2, 2.5, 0.37, v32="reached_base")]
    d = R.medium_compare(c, _med(one))
    assert d["decision"] == "reline_to_medium" and len(d["shared_points"]) == 1 and not d["shared_ok"]["enough"]
    assert d["stall_edge_check"]["status"] == "ok" and d["sm_ok"] and "общих здоровых точек 1 < 2" in d["why"]
    # без p108 последняя здоровая — p105, запас ≈ 6,4 % < 10 %, следующая рассчитанная p115 сорвана — отмена
    d = R.medium_compare(c, _med([p for p in one if p["label"] != "p108"]))
    assert d["decision"] == "reline_cancelled" and not d["sm_ok"] and "p115" in d["why"]
    assert R.medium_compare({"relined": None}, _med(_scaled()))["decision"] == "not_comparable"


def test_medium_relined_flow_tolerance():
    """Общие точки p090 и p110 совпали, граница и запас в норме, но на medium вместо p100/p105 — p102 (FIXTURE): рабочая
    точка medium — хорда p090–p102, ṁ ≈ 20,29 против 20,67 coarse (−1,8 % > 1 %) — reline_to_medium, не confirmed."""
    c = _coarse()
    pts = [_pt("p090", 0.9, 21.0, 3.6, 0.80, v32="success"), _pt("p102", 1.02, 20.2, 4.05, 0.84),
           _pt("p110", 1.1, 19.9, 4.4, 0.86), _pt("p115", 1.15, 0.2, 2.5, 0.37, v32="reached_base")]
    d = R.medium_compare(c, _med(pts))
    assert d["shared_ok"] == {"enough": True, "flow": True, "pr": True} and d["stall_edge_check"]["status"] == "ok"
    assert d["sm_ok"] and not d["relined_flow_ok"] and d["flow_change_relined"] == pytest.approx(
        (21.0 - 0.8 * 0.4 / 0.45) / c["relined"]["m_wheel"] - 1.0)
    assert d["decision"] == "reline_to_medium" and "перепривязанный расход" in d["why"]


def test_medium_collapse_left_of_relined_point_cancels():
    """Сорванная точка левее перепривязанной (p102 FIXTURE, ṁ 2 % от 1D): ветвь — p090, p100 (π 3,6 и 3,9 < π 1D 4,0);
    π 1D достигается только правее срыва — reline_cancelled, интерполяции через срыв нет."""
    m = _med(_scaled(add=[_pt("p102", 1.02, 0.4, 2.5, 0.37, v32="reached_base", iters_total=15000)]))
    assert m["first_collapsed"]["label"] == "p102" and m["last_healthy"]["label"] == "p100"
    assert m["design_pr_reached"] and not m["design_pr_reached_below_collapse"] and m["relined"] is None
    assert m["healthy_above_first_collapse"] == ["p105", "p110"] and not m["healthy_below_collapse"]
    assert m["stall_edge"]["pfrac"] == [1.0, 1.02]
    d = R.medium_compare(_coarse(), m)
    assert d["decision"] == "reline_cancelled" and "p102" in d["why"]
    # π 1D не достигнута, следующая за последней здоровой p110 (π 3,74) рассчитанная точка p115 сорвана — признак срыва
    d = R.medium_compare(_coarse(), _med(_scaled(pr=0.85)))
    assert d["decision"] == "reline_cancelled" and "p110" in d["why"] and "p115 сорвана" in d["why"]
    # сорвана уже первая точка линии
    d = R.medium_compare(_coarse(), _med([_pt("p090", 0.9, 0.3, 2.0, 0.4, v32="reached_base"),
                                          _pt("p100", 1.0, 0.2, 2.0, 0.4, v32="reached_base")]))
    assert d["decision"] == "reline_cancelled" and "первая" in d["why"]


def test_medium_collapse_right_of_relined_point_is_left_shift_of_edge():
    """Сорванная p107 правее перепривязанной (pfrac ≈ 1,017) и здоровая p110 правее неё: граница — по первой сорванной,
    запас — по p105 (пометка note_edge). На coarse последняя здоровая — p110, шаг medium левее неё — p107: p107 сорвана —
    граница сдвинулась влево больше чем на шаг (moved), запас ≈ 6,4 % < 10 %, рядом сорванная точка — отмена, а не
    confirmed (раньше точка здоровая на coarse и сорванная на medium выпадала из сравнения) (FIXTURE)."""
    m = _med(_scaled(add=[_pt("p107", 1.07, 0.4, 2.5, 0.37, v32="reached_base")]))
    assert m["last_healthy"]["label"] == "p105" and m["stall_edge"]["pfrac"] == [1.05, 1.07]
    assert m["relined"]["between"] == ["p100", "p105"]
    d = R.medium_compare(_coarse(), m)
    assert d["decision"] == "reline_cancelled" and "p110" in d["note_edge"] and d["edge_moved"]
    ec = d["stall_edge_check"]
    assert ec["status"] == "moved" and ec["step_left_pfrac"] == 1.07 and ec["coarse_edge_pfrac"] == [1.1, 1.15]
    assert d["sm_at_relined_medium"] == pytest.approx((4.2 / 20.4) / (4.0 / m["relined"]["m_wheel"]) - 1.0)
    assert d["sm_at_relined_medium"] < R.SM_MIN and not d["sm_ok"]


def test_medium_not_bracketed():
    """p090 и p100 на medium не установились: ветвь p105, p110 (π 4,2–4,4) выше π 1D 4,0 — снизу не охвачена."""
    pts = [dict(p, verdicts={R.GATE_VERSION: "reached_base", R.ALONG_VERSION: None}) if p["label"] in ("p090", "p100") else p
           for p in _line_fixture()]
    m = _med(pts)
    assert m["design_pr_reached_below_collapse"] and m["relined"] is None
    assert R.medium_compare(_coarse(), m)["decision"] == "not_bracketed"


def test_medium_edge_beyond_line_and_unfinished():
    """Сорванных точек на medium нет — граница не левее последней точки линии, решение не меняется; точка, остановленная
    сроком, недосчитана: не здорова и не граница (FIXTURE)."""
    m = _med(_scaled(drop=("p115",)))
    assert m["stall_edge"] is None and m["stall_edge_beyond_line"]["last_point_pfrac"] == 1.1
    d = R.medium_compare(_coarse(), m)
    assert d["decision"] == "confirmed" and d["stall_edge_beyond_line"]["last_point_pfrac"] == 1.1
    pts = _scaled(drop=("p115",), add=[_pt("p115", 1.15, 0.2, 2.5, 0.37, v32="reached_base", stopped_by_time=True)])
    m = _med(pts)
    assert m["counts"]["unfinished"] == 1 and m["unfinished"] == {"p115": "stopped_by_time"} and m["stall_edge"] is None
    assert m["gap_to_edge"] == ["p115"] and "не определена" in m["stall_edge_beyond_line"]["note"]
    pts = [dict(p, iters_total=8000) if p["label"] == "p110" else p for p in _line_fixture()]   # established < потолка
    m = _med(pts)
    assert m["last_healthy"]["label"] == "p105" and "p110" in R.medium_compare(_coarse(), m)["unfinished_medium"]


def test_medium_incomplete_without_stall_evidence():
    """Нет признака срыва ниже π 1D — incomplete, не reline_cancelled (FIXTURE): (a) все точки остановлены сроком;
    (b) p100 здорова, p103–p110 остановлены сроком, p115 сорвана; (c) то же, но p103–p110 не установились (reached_base при
    целом потоке); (d) сорванных нет и линия кончилась ниже π 1D — продлить линию."""
    c = _coarse()
    a = [_pt(lb, pf, 20.5, 3.8 + pf - 1.0, 0.84, stopped_by_time=True) for lb, pf in (("p100", 1.0), ("p105", 1.05))]
    d = R.medium_compare(c, _med(a))
    assert d["decision"] == "incomplete" and d["recompute"] == ["p100", "p105"] and not d["extend_right"]
    b = [_pt("p100", 1.0, 20.8, 3.9, 0.83)] + [
        _pt(f"p{int(round(pf * 100))}", pf, 20.4, 4.0 + 2 * (pf - 1.0), 0.85, stopped_by_time=True)
        for pf in (1.03, 1.05, 1.08, 1.1)] + [_pt("p115", 1.15, 0.2, 2.5, 0.37, v32="reached_base")]
    m = _med(b)
    assert m["gap_to_edge"] == ["p103", "p105", "p108", "p110"] and m["first_collapsed"]["label"] == "p115"
    d = R.medium_compare(c, m)
    assert d["decision"] == "incomplete" and d["recompute"] == m["gap_to_edge"] and "p115" in d["why"]
    cc = [dict(p, stopped_by_time=False, verdicts={R.GATE_VERSION: "reached_base", R.ALONG_VERSION: None})
          if p["label"] in ("p103", "p105", "p108", "p110") else p for p in b]
    d = R.medium_compare(c, _med(cc))
    assert d["decision"] == "incomplete" and d["recompute"] == ["p103", "p105", "p108", "p110"]
    d = R.medium_compare(c, _med([_pt("p090", 0.9, 21.0, 3.6, 0.80), _pt("p100", 1.0, 20.8, 3.9, 0.83)]))
    assert d["decision"] == "incomplete" and d["recompute"] == [] and d["extend_right"] and "продлить" in d["why"]


def test_medium_invalid_point_never_cancels():
    """Точка p103 без записи (вердикт error, расхода нет) у перепривязанной точки — не сорвана: ветвь p100, p105, p110,
    срыв — p115; решение по сравнению сеток, p103 — в relined_segment_not_rated (FIXTURE)."""
    pts = _scaled(add=[_pt("p103", 1.03, None, None, None, v32="error")])
    m = _med(pts)
    assert m["invalid"] == {"p103": "вердикт v3.2 'error'"} and m["first_collapsed"]["label"] == "p115"
    d = R.medium_compare(_coarse(), m)
    assert d["decision"] == "confirmed" and d["relined_segment_not_rated"] == ["p103"]


def test_stall_edge_check_and_sm_min_branches():
    """Граница срыва medium против coarse и запас (FIXTURE, π 1D 3,8: перепривязка p090–p100, запас coarse по p110 —
    (4,4/19,9)/(3,8/ṁ) − 1 ≈ 27 %). Шаг medium левее последней здоровой coarse p110 — ближайшая точка линии medium левее
    неё (q). ok: p110 сорвана на medium, p108 = q здорова — сдвиг на шаг, расхождение p110 записано, confirmed; moved:
    p107 = q сорвана, запас по p105 ≈ 13 % >= 10 % — reline_to_medium с edge_moved; undetermined: p108 = q недосчитана,
    p110 сорвана — incomplete, досчитать p108; запас < 10 % при сорванной точке рядом — reline_cancelled, при не
    оценённой между — incomplete, без сорванных — продлить линию."""
    st = _st(pr=3.8)
    c = R.analyze_wheel(st, copy.deepcopy(_line_fixture()))
    base = [p for p in _line_fixture() if p["label"] in ("p090", "p100", "p105")]
    p108 = _pt("p108", 1.08, 20.1, 4.3, 0.855)
    p110c = _pt("p110", 1.1, 0.3, 2.5, 0.37, v32="reached_base")

    def dec(points):
        return R.medium_compare(c, R.analyze_wheel(st, copy.deepcopy(points), iter_cap=15000))
    d = dec(base + [p108, p110c])
    ec = d["stall_edge_check"]
    assert ec["status"] == "ok" and ec["step_left_pfrac"] == 1.08 and ec["step"] == pytest.approx(0.02)
    assert [x["label"] for x in ec["coarse_healthy_medium_collapsed"]] == ["p110"]
    assert d["decision"] == "confirmed" and d["sm_ok"] and not d["edge_moved"] and d["relined_flow_ok"]
    d = dec(base + [_pt("p107", 1.07, 0.3, 2.5, 0.37, v32="reached_base"), _pt("p110", 1.1, 19.9, 4.4, 0.86)])
    assert d["stall_edge_check"]["status"] == "moved" and d["edge_moved"] and d["sm_ok"]
    assert d["decision"] == "reline_to_medium" and "меньшим запасом" in d["why"]
    assert d["sm_at_relined_medium"] == pytest.approx((4.2 / 20.4) / (3.8 / d["m_relined_medium"]) - 1.0)
    d = dec(base + [dict(p108, stopped_by_time=True), p110c])
    assert d["stall_edge_check"]["status"] == "undetermined" and d["decision"] == "incomplete"
    assert d["recompute"] == ["p108"] and "не определена" in d["why"]
    q = R.stall_edge_check(c, R.analyze_wheel(st, copy.deepcopy([_pt("p110", 1.1, 19.9, 4.4, 0.86)])))
    assert q["status"] == "undetermined" and q.get("extend_left")          # на medium нет точки левее p110
    # запас ниже SM_MIN (π 1D 4,0, ветвь до p110 с π 4,2 — запас по p110 ≈ 6,9 %)
    low = [p for p in _line_fixture() if p["label"] in ("p090", "p100", "p105")] + [_pt("p110", 1.1, 20.3, 4.2, 0.86)]
    d = R.medium_compare(_coarse(), _med(low + [_pt("p115", 1.15, 0.2, 2.5, 0.37, v32="reached_base")]))
    assert d["stall_edge_check"]["status"] == "ok" and not d["sm_ok"] and d["decision"] == "reline_cancelled"
    assert d["sm_at_relined_medium"] == pytest.approx((4.2 / 20.3) / (4.0 / d["m_relined_medium"]) - 1.0)
    d = R.medium_compare(_coarse(), _med(low + [_pt("p112", 1.12, 20.0, 4.3, 0.86, stopped_by_time=True),
                                                 _pt("p115", 1.15, 0.2, 2.5, 0.37, v32="reached_base")]))
    assert d["decision"] == "incomplete" and d["recompute"] == ["p112"] and not d["extend_right"]
    d = R.medium_compare(_coarse(), _med(low))
    assert d["decision"] == "incomplete" and d["recompute"] == [] and d["extend_right"]
    # та же линия при пороге sm_min 0,05 (FIXTURE): запас в норме, решают общие точки — у p110 ṁ +2 % — reline_to_medium
    d = R.medium_compare(_coarse(), _med(low + [_pt("p115", 1.15, 0.2, 2.5, 0.37, v32="reached_base")]), {"sm_min": 0.05})
    assert d["sm_ok"] and d["decision"] == "reline_to_medium" and "в общих точках" in d["why"]


def test_medium_left_shift_of_stall_edge_on_committed_r01(doc):
    """Сценарий проверки на настоящей линии coarse r01 (граница p114–p115, запас 11,3 %): на medium p100, p105, p108,
    p110 здоровы (ṁ x 1,002, π x 1,003 — общие точки в допуске), p112–p115 сорваны. Граница сдвинулась к p110–p112 — больше
    чем на шаг (шаг medium левее p114 — p113), запас по p110 ≈ 4,4 % < 10 %, следующая рассчитанная p112 сорвана —
    reline_cancelled (раньше — confirmed: p112, p114 выпадали из сравнения). Сдвиг на шаг (p114 сорвана, p113 здорова) —
    граница в допуске, но запас по p113 ниже 10 % — тоже отмена: у r01 запас мал (FIXTURE)."""
    w, r = "r01_j131_c1", doc["wheels"]["r01_j131_c1"]
    m1d = r["design_1d"]["m_kg_s"]
    cp = {p["label"]: p for p in r["points"]}

    def lin(a, b, t, k):
        return cp[a][k] + t * (cp[b][k] - cp[a][k])
    vals = {"p100": (cp["p100"]["m_wheel"], cp["p100"]["pr_tt"]), "p110": (cp["p110"]["m_wheel"], cp["p110"]["pr_tt"]),
            "p105": (lin("p100", "p110", 0.5, "m_wheel"), lin("p100", "p110", 0.5, "pr_tt")),
            "p108": (lin("p100", "p110", 0.8, "m_wheel"), lin("p100", "p110", 0.8, "pr_tt")),
            "p112": (cp["p112"]["m_wheel"], cp["p112"]["pr_tt"]),
            "p113": (lin("p112", "p114", 0.5, "m_wheel"), lin("p112", "p114", 0.5, "pr_tt")),
            "p114": (cp["p114"]["m_wheel"], cp["p114"]["pr_tt"])}

    def rec(lb, healthy=True):
        pf = int(lb[1:]) / 100
        if not healthy:
            return _rec(w, r, lb, pf, 0.016, 2.49, v32="reached_base")
        m, pr = vals[lb]
        return _rec(w, r, lb, pf, m * 1.002 / m1d, pr * 1.003)
    d = _decide(doc, w, [rec(x) for x in ("p100", "p105", "p108", "p110")]
                + [rec(x, False) for x in ("p112", "p113", "p114", "p115")])
    ec = d["stall_edge_check"]
    assert ec["status"] == "moved" and ec["coarse_edge_pfrac"] == [1.14, 1.15] and ec["medium_edge_pfrac"] == [1.1, 1.12]
    assert ec["step_left_pfrac"] == 1.13 and [x["label"] for x in ec["coarse_healthy_medium_collapsed"]] == ["p112", "p114"]
    assert d["shared_ok"] == {"enough": True, "flow": True, "pr": True} and d["relined_flow_ok"]
    assert d["decision"] == "reline_cancelled" and d["edge_moved"] and "p112 сорвана" in d["why"]
    assert round(d["sm_at_relined_medium"] * 100, 1) == 4.4 and round(d["sm_at_relined_coarse"] * 100, 1) == 11.3
    # сдвиг на шаг: p114 сорвана на medium, p113 здорова
    d = _decide(doc, w, [rec(x) for x in ("p100", "p105", "p108", "p110", "p112", "p113")]
                + [rec(x, False) for x in ("p114", "p115")])
    assert d["stall_edge_check"]["status"] == "ok"
    assert [x["label"] for x in d["stall_edge_check"]["coarse_healthy_medium_collapsed"]] == ["p114"]
    assert d["sm_at_relined_medium"] < R.SM_MIN and d["decision"] == "reline_cancelled"
    # граница на месте (p114 здорова, p115 сорвана) — confirmed, запас ≈ 11,3 %
    d = _decide(doc, w, [rec(x) for x in ("p100", "p105", "p108", "p110", "p112", "p113", "p114")] + [rec("p115", False)])
    assert d["stall_edge_check"]["status"] == "ok" and d["sm_ok"] and d["decision"] == "confirmed"
    assert d["stall_edge_check"]["coarse_healthy_medium_collapsed"] == []


def test_sm_min_is_project_value_two_ways(doc):
    """SM_MIN — из offdesign_l1.py (разбор файла) и тот же при импорте модуля; 0,10; записан в правило и у колёс."""
    sys.path.insert(0, HERE)
    import offdesign_l1 as OD
    assert R.SM_MIN == OD.SM_MIN == 0.10 and R.MEDIUM_RULE["sm_min"] == R.SM_MIN
    for r in doc["wheels"].values():
        sm = r["surge_margin_lower_bound"]
        assert sm["sm_min"] == R.SM_MIN and R.SM_MIN_SRC in sm["sm_min_source"]
        for k, v in sm["meets_sm_min"].items():
            assert v == (None if sm[k] is None else sm[k] >= 0.10), k


def test_r01_alternative_rejected_and_reline_accepted(doc):
    """Путь «турбина и цикл по 1D» у r01 — запас ниже 10 % по обеим оценкам: 7,8 % снизу (по p114) и 9,8 % экстраполяцией
    p112–p114 к p115 (второй способ — пересчёт по точкам); перепривязка принята как рекомендованная, у r01 запас 11,3 %."""
    r = doc["wheels"]["r01_j131_c1"]
    alt = r["alternatives"][0]
    assert alt["option"] == "turbine_1d" and alt["status"] == "rejected" and r["choice"]["rejected"] == ["turbine_1d"]
    p112, p114 = _pt_of(doc, "r01_j131_c1", "p112"), _pt_of(doc, "r01_j131_c1", "p114")
    pr_e = p114["pr_tt"] + (p114["pr_tt"] - p112["pr_tt"]) * 0.5
    m_e = p114["m_wheel"] + (p114["m_wheel"] - p112["m_wheel"]) * 0.5
    k1d = 4.12012 / 23.916
    assert alt["sm_edge_estimate"] == pytest.approx((pr_e / m_e) / k1d - 1.0, rel=1e-9)
    assert round(alt["sm_lower_bound"] * 100, 1) == 7.8 and round(alt["sm_edge_estimate"] * 100, 1) == 9.8
    assert max(alt["sm_lower_bound"], alt["sm_edge_estimate"]) < R.SM_MIN
    ex = r["surge_margin_edge_estimate"]
    assert ex["edge"]["from"] == ["p112", "p114"] and ex["edge"]["to"] == "p115" and "оценка, экстраполяция" in ex["edge"]["basis"]
    assert round(ex["at_relined"] * 100, 1) == 13.4 and ex["meets_sm_min"] == {"at_relined": True, "at_1d_throttle_line": False}
    assert r["surge_margin_lower_bound"]["meets_sm_min"]["at_relined"] is True
    assert r["choice"]["status"] == "принято как рекомендованное" and r["choice"]["date"] == "2026-12-10"
    assert r["applied"].startswith("принято как рекомендованное, 10.12.2026") and "отвергнут" in r["proposal"]
    assert "выбор между" not in r["applied"]


def test_medium_required_matches_generator():
    import make_jobs_su2_medium_stall as G
    assert tuple(w for w, x in G.LINES.items() if x["required"]) == R.MEDIUM_REQUIRED


def test_medium_not_bracketed_lists_points_to_recompute():
    pts = [dict(p, stopped_by_time=True) if p["label"] in ("p090", "p100") else p for p in _line_fixture()]
    d = R.medium_compare(_coarse(), _med(pts))
    assert d["decision"] == "not_bracketed" and d["recompute"] == ["p090", "p100"]


# ----------------------------------------------------------------------------------------------- настоящие файлы
@pytest.fixture(scope="module")
def doc():
    return R.build()


def _pt_of(doc, w, label):
    return next(p for p in doc["wheels"][w]["points"] if p["label"] == label)


def test_committed_file_matches_rebuild(doc):
    assert doc["checks_passed"]
    assert open(R.OUT, encoding="utf-8").read() == R.dumps(doc)
    assert R.main(["--check"]) == 0


def test_targets_and_design_pr(doc):
    w1, w25 = doc["wheels"]["r01_j131_c1"], doc["wheels"]["r25_j1018_c1"]
    assert (w1["design_1d"]["m_kg_s"], w1["design_1d"]["pr_tt"]) == (23.916, 4.12012)
    assert (w25["design_1d"]["m_kg_s"], w25["design_1d"]["pr_tt"]) == (11.4415, 4.74129)
    assert (w1["n_passages"], w1["sides"], w25["n_passages"], w25["sides"]) == (9, 2, 14, 1)


def test_r01_probe2_numbers(doc):
    w = "r01_j131_c1"
    for lab, m, pi, eta in (("p100", 24.975, 3.829, 0.8219), ("p110", 24.576, 4.263, 0.8642)):
        p = _pt_of(doc, w, lab)
        assert (round(p["m_wheel"], 3), round(p["pr_tt"], 3), round(p["eta_tt"], 4)) == (m, pi, eta)
        assert p["run"] == "6fe6" and p["state"] == "healthy"
    p = _pt_of(doc, w, "p120")
    assert round(p["m_wheel"], 3) == 0.365 and p["state"] == "collapsed"


def test_r01_midgrid_numbers(doc):
    w = "r01_j131_c1"
    p112, p114 = _pt_of(doc, w, "p112"), _pt_of(doc, w, "p114")
    assert (round(p112["pr_tt"], 3), round(p112["eta_tt"], 3), round(p112["m_in_passage"], 5)) == (4.353, 0.871, 1.35189)
    assert p112["verdicts"] == {"v3.2": "established", "v3.3": "success"} and p112["state"] == "healthy"
    assert (round(p114["pr_tt"], 3), round(p114["eta_tt"], 3), round(p114["m_in_passage"], 5)) == (4.446, 0.876, 1.33048)
    assert p114["verdicts"]["v3.2"] == "established" and p114["state"] == "healthy"
    for lab in ("p115", "p116", "p118"):
        p = _pt_of(doc, w, lab)
        assert 0.015 < p["m_in_passage"] < 0.03 and round(p["eta_tt"], 2) in (0.37, 0.38) and p["state"] == "collapsed"
    for p in doc["wheels"][w]["points"]:          # ṁ колеса = ṁ канала x 9 каналов x 2 стороны (как l3_line)
        if p["run"] == "2942":
            assert p["m_wheel"] == pytest.approx(p["m_in_passage"] * 18, rel=1e-12)


def test_r25_midgrid_numbers(doc):
    w = "r25_j1018_c1"
    p = _pt_of(doc, w, "p102")
    assert (round(p["pr_tt"], 3), round(p["eta_tt"], 3), round(p["m_in_passage"], 4)) == (4.391, 0.836, 0.8012)
    assert p["verdicts"][R.GATE_VERSION] == "established" and p["state"] == "healthy"
    assert p["m_wheel"] == pytest.approx(p["m_in_passage"] * 14, rel=1e-12)
    for lab in ("p104", "p105", "p108"):
        q = _pt_of(doc, w, lab)
        assert 0.20 < q["m_in_passage"] < 0.22 and 0.63 <= round(q["eta_tt"], 2) <= 0.67
        assert 0.045 < q["imbalance_mean"] < 0.06 and q["state"] == "collapsed"


def test_r01_relined(doc):
    r = doc["wheels"]["r01_j131_c1"]
    assert r["verdict"] == "reline" and r["design_pr_reached"]
    assert r["last_healthy"]["label"] == "p114" and r["first_collapsed"]["label"] == "p115"
    assert r["stall_edge"]["pfrac"] == [1.14, 1.15]
    rl = r["relined"]
    assert rl["between"] == ["p100", "p110"] and "оценка, интерполяция" in rl["basis"]
    # второй способ: та же интерполяция по округлённым числам задачи (p100 24,975/3,829, p110 24,576/4,263)
    t = (4.12012 - 3.829) / (4.263 - 3.829)
    assert rl["m_wheel"] == pytest.approx(24.975 + t * (24.576 - 24.975), abs=0.005)
    assert rl["eta_tt"] == pytest.approx(0.8219 + t * (0.8642 - 0.8219), abs=0.001)
    assert rl["dev_from_1d_pct"] == pytest.approx((rl["m_wheel"] / 23.916 - 1) * 100, rel=1e-12)
    sm = r["surge_margin_lower_bound"]
    assert sm["at_1d_throttle_line"] == pytest.approx((4.446 / (1.33048 * 18)) / (4.12012 / 23.916) - 1, abs=5e-4)
    assert sm["at_relined"] > sm["at_1d_throttle_line"] > 0
    # определение l3_line: ṁ 1D 23,916 меньше последней здоровой 23,949 (p114) — точки 1D на линии SU2 нет
    d1s = r["design_1d_on_su2_line"]
    assert not d1s["inside_line"] and d1s["pr_tt"] is None and sm["at_1d_flow_l3_line"] is None
    assert d1s["m1d_vs_last_healthy_pct"] == pytest.approx((23.916 / (1.33048 * 18) - 1) * 100, abs=2e-3)
    assert round(d1s["m1d_vs_last_healthy_pct"], 2) == -0.14
    # дроссельная линия 1D (турбина по 1D): пересечение с отрезком p100–p110 по числам задачи
    k = 4.12012 / 23.916
    t = (k * 24.975 - 3.829) / ((4.263 - 3.829) - k * (24.576 - 24.975))
    th = r["throttle_1d"]["point"]
    assert th["between"] == ["p100", "p110"] and "оценка" in th["basis"]
    assert th["m_wheel"] == pytest.approx(24.975 + t * (24.576 - 24.975), abs=0.005)
    assert th["pr_tt"] == pytest.approx(3.829 + t * (4.263 - 3.829), abs=0.005)
    assert (round(th["m_wheel"], 2), round(th["pr_tt"], 2), round(th["pfrac"], 3)) == (24.6, 4.24, 1.094)
    # запирание: полка p050–p090 25,009; запас 1,2 % у перепривязанной точки, 4,6 % при ṁ 1D
    ch = r["choke"]
    assert round(ch["m_max_branch"], 3) == 25.009
    assert (round(ch["margin_at_relined_pct"], 1), round(ch["margin_at_1d_pct"], 1)) == (1.2, 4.6)
    # разброс интерполяции: парабола p100/p110/p112 — 24,847 (+0,56 %), p090/p100/p110 — 24,748
    sp = rl["interp_spread"]
    assert round(sp["quadratic"]["p100/p110/p112"], 2) == 24.85 and round(sp["quadratic"]["p090/p100/p110"], 2) == 24.75
    assert round(sp["dm_dpr_abs_max"], 2) == 2.68
    # допуск π правила medium у r01: 0,01 x ṁ перепривязки / (π 1D x 2,68) ≈ 2,24 % (оценка)
    assert rl["pr_tol_medium"] == pytest.approx(0.01 * rl["m_wheel"] / (4.12012 * sp["dm_dpr_abs_max"]), rel=1e-12)
    assert round(rl["pr_tol_medium"] * 100, 2) == 2.24


def test_r25_not_reached(doc):
    r = doc["wheels"]["r25_j1018_c1"]
    assert not r["design_pr_reached"] and r["relined"] is None and r["verdict"] == "design_pr_not_reached"
    assert r["last_healthy"]["label"] == "p102" and r["first_collapsed"]["label"] == "p104"
    assert r["healthy_pr_max"] < 4.74129
    sm = r["surge_margin_lower_bound"]
    assert sm["at_1d_throttle_line"] == pytest.approx((4.391 / (0.8012 * 14)) / (4.74129 / 11.4415) - 1, abs=5e-4)
    # определение l3_line: π SU2 при ṁ 1D — по расходу между p100 (6fe6) и p102 (2942); дефицит π 1D −9,5 %, запас +4,4 %
    p100, p102 = _pt_of(doc, "r25_j1018_c1", "p100"), _pt_of(doc, "r25_j1018_c1", "p102")
    pr_d = p100["pr_tt"] + (p102["pr_tt"] - p100["pr_tt"]) * (11.4415 - p100["m_wheel"]) / (p102["m_wheel"] - p100["m_wheel"])
    d1s = r["design_1d_on_su2_line"]
    assert d1s["inside_line"] and d1s["pr_tt"] == pytest.approx(pr_d, rel=1e-12) and round(pr_d, 2) == 4.29
    assert round(d1s["pr_vs_1d_pct"], 1) == -9.5
    assert sm["at_1d_flow_l3_line"] == pytest.approx((4.391 / (0.8012 * 14)) / (pr_d / 11.4415) - 1, abs=5e-4)
    assert round(sm["at_1d_flow_l3_line"] * 100, 1) == 4.4 and round(sm["at_1d_throttle_line"] * 100, 1) == -5.5
    assert r["throttle_1d"]["point"] is None and "-9.5 %" in r["text"]


def test_r14_reference(doc):
    r = doc["wheels"]["r14_j422_c2"]
    assert r["verdict"] == "control_ok" and r["design_pr_reached"] and abs(r["relined"]["dev_from_1d_pct"]) < 0.1
    # второй способ: точка 1D и запас по определению l3_line — ровно как line_summary пробы (по success v3.2)
    ln = R.load(R.PROBE2)["wheels"]["r14_j422_c2"]["line"]
    assert r["design_1d_on_su2_line"]["pr_tt"] == pytest.approx(ln["design"]["pr_tt"], rel=1e-12)
    assert r["surge_margin_lower_bound"]["at_1d_flow_l3_line"] == pytest.approx(ln["surge_margin_lower_bound"], rel=1e-12)
    assert doc["checks"]["r14_j422_c2"]["sm_1d_flow_matches_probe2_l3_line"]


def test_collapse_threshold_does_not_matter_on_real_points(doc):
    for w, r in doc["wheels"].items():
        st = {"args": {"m": r["design_1d"]["m_kg_s"], "pr": r["design_1d"]["pr_tt"]}, "meanline": {"PRs": r["design_1d"]["pr_tt"]}}
        for f in (0.3, 0.9):
            again = R.analyze_wheel(st, copy.deepcopy(r["points"]), collapse_frac=f)
            assert [p["state"] for p in again["points"]] == [p["state"] for p in r["points"]], (w, f)


def _merge_fixture(d, passed=True, problems=(), missing=(), expected=("r01_j131_c1",), mesh_nodes=700000):
    """Итог merge FIXTURE: точки r01 на medium = coarse с ṁ x 1,005; у p112 вердикт v3.2 — reached_base, v3.3 — success,
    у p114 v3.2 — established, v3.3 — reached_base (по версиям здоровые наборы разные)."""
    pts = []
    for p in d["wheels"]["r01_j131_c1"]["points"]:
        v32, v33 = p["verdicts"]["v3.2"], p["verdicts"]["v3.3"] or p["verdicts"]["v3.2"]
        if p["label"] == "p112":
            v32, v33 = "reached_base", "success"
        if p["label"] == "p114":
            v32, v33 = "established", "reached_base"
        pts.append({"label": p["label"], "pfrac": p["pfrac"], "p_out_Pa": p["p_out_Pa"], "m_wheel": p["m_wheel"] * 1.005,
                    "pr_tt": p["pr_tt"], "eta_tt": p["eta_tt"], "verdict_v32": v32, "verdict_v33": v33,
                    "iters_total": 15000, "stopped_by_time": False, "iter_cap_hit": True, "mesh_level": "medium"})
    return {"about": "FIXTURE", "passed": passed, "problems": list(problems), "missing": list(missing),
            "expected": list(expected), "wheels": {"r01_j131_c1": {"points": pts, "mesh_nodes": mesh_nodes}}}


def test_medium_path_end_to_end(tmp_path):
    """--medium по итогу merge FIXTURE: здоровость — по v3.2 (p112 не здорова, p114 здорова), решение confirmed, запись в
    отдельный файл; без --out — отказ."""
    d = R.build()
    src, out = tmp_path / "merge_FIXTURE.json", tmp_path / "reline_medium_FIXTURE.json"
    src.write_text(json.dumps(_merge_fixture(d)), encoding="utf-8")
    assert R.main(["--medium", str(src), "--out", str(out)]) == 0
    got = json.load(open(out, encoding="utf-8"))["wheels"]["r01_j131_c1"]
    states = {p["label"]: p["state"] for p in got["medium"]["points"]}
    assert states["p112"] == "not_healthy" and states["p114"] == "healthy"
    assert got["medium"]["last_healthy"]["label"] == "p114"
    assert got["medium_decision"]["decision"] == "confirmed"
    assert got["medium_decision"]["flow_change_relined"] == pytest.approx(0.005, abs=1e-9)
    assert [x["label"] for x in got["medium_decision"]["shared_points"]][-2:] == ["p110", "p114"]
    assert got["medium"]["mesh_nodes"]["NPOIN"] == 700000
    with pytest.raises(SystemExit):
        R.main(["--medium", str(src)])            # без --out не перезаписывает итог coarse


def test_medium_merge_invalid(tmp_path):
    """Итог merge не пройден, проблема колеса или колеса нет — merge_invalid и код 1 (FIXTURE)."""
    d = R.build()
    cases = {"passed": _merge_fixture(d, passed=False),
             "problem": _merge_fixture(d, passed=True, problems=["r01_j131_c1: сетки пакетов разные (FIXTURE)"])}
    for what, m in cases.items():
        got = R.build(m)
        assert got["wheels"]["r01_j131_c1"]["medium_decision"]["decision"] == "merge_invalid", what
        assert "medium" not in got["wheels"]["r01_j131_c1"]
    # колеса r14 нет — годность по колесу: r01 решается, r14 — merge_invalid, код 0 (r14 справочно)
    m = _merge_fixture(d, passed=False, missing=["r14_j422_c2"], expected=["r01_j131_c1", "r14_j422_c2"])
    got = R.build(m)
    assert got["medium_decisions"] == {"r01_j131_c1": "confirmed", "r14_j422_c2": "merge_invalid"}
    assert "r25_j1018_c1" not in got["medium_decisions"]
    assert got["medium_merge"]["validity"]["common"] == [] and "r14_j422_c2" in got["medium_merge"]["validity"]["by_wheel"]
    src, out = tmp_path / "merge_r14_FIXTURE.json", tmp_path / "reline_r14_FIXTURE.json"
    src.write_text(json.dumps(m), encoding="utf-8")
    assert R.main(["--medium", str(src), "--out", str(out)]) == 0 and out.exists()
    # колеса r01 нет — код 1 (обязательное колесо), r14 нет в итоге — решения нет и у него
    m = _merge_fixture(d, passed=False, missing=["r01_j131_c1"], expected=["r01_j131_c1"])
    m["wheels"] = {}
    src.write_text(json.dumps(m), encoding="utf-8")
    assert R.main(["--medium", str(src), "--out", str(out)]) == 1
    assert json.load(open(out, encoding="utf-8"))["medium_decisions"] == {"r01_j131_c1": "merge_invalid"}


# ----------------------------------------------------------------------------------------------- medium у настоящих coarse
def _st_of(r):
    d = r["design_1d"]
    return {"args": {"m": d["m_kg_s"], "pr": d["pr_tt"]}, "meanline": {"PRs": d["pr_tt"]}}


def _rec(w, r, label, pf, frac, pr, v32="established", **kw):
    """Точка medium FIXTURE в виде записи merge (verdict_v32 / verdict_v33): ṁ — доля ṁ 1D колеса w."""
    m = None if frac is None else frac * r["design_1d"]["m_kg_s"]
    return dict({"label": label, "pfrac": pf, "p_out_Pa": pf * 3.1e5, "m_wheel": m, "pr_tt": pr, "eta_tt": 0.86,
                 "verdict_v32": v32, "verdict_v33": v32, "iters_total": 15000, "iter_cap_hit": True,
                 "stopped_by_time": False, "mesh_level": "medium"}, **kw)


def _decide(doc, w, recs):
    r = doc["wheels"][w]
    return R.medium_compare(r, R.analyze_wheel(_st_of(r), R.medium_points({"points": recs}), iter_cap=15000))


def test_medium_on_committed_coarse_incomplete_cases(doc):
    """Колёса r01 и r14 настоящие (coarse), точки medium — FIXTURE: (a) все точки остановлены сроком при целом потоке —
    incomplete у обоих; (b) r01: p100 здорова (π 3,89), p105–p114 остановлены сроком (π 4,14–4,51), p115 сорвана —
    incomplete; (c) то же, но p105–p114 — reached_base при целом потоке — incomplete. Отмены перепривязки нет."""
    for w in ("r01_j131_c1", "r14_j422_c2"):
        r = doc["wheels"][w]
        pfs = [p["pfrac"] for p in r["points"]][-4:]
        recs = [_rec(w, r, L3.point_label(pf), pf, 1.02, 3.0 + pf, stopped_by_time=True) for pf in pfs]
        d = _decide(doc, w, recs)
        assert d["decision"] == "incomplete" and d["recompute"] == [L3.point_label(pf) for pf in pfs], (w, d)
    w, r = "r01_j131_c1", doc["wheels"]["r01_j131_c1"]
    mid = [(1.05, 4.14), (1.08, 4.27), (1.10, 4.35), (1.12, 4.42), (1.13, 4.46), (1.14, 4.51)]
    base = [_rec(w, r, "p100", 1.0, 1.044, 3.89)]
    tail = [_rec(w, r, "p115", 1.15, 0.016, 2.49, v32="reached_base")]
    b = base + [_rec(w, r, L3.point_label(pf), pf, 1.03, pr, stopped_by_time=True) for pf, pr in mid] + tail
    d = _decide(doc, w, b)
    assert d["decision"] == "incomplete" and d["recompute"] == ["p105", "p108", "p110", "p112", "p113", "p114"]
    c = base + [_rec(w, r, L3.point_label(pf), pf, 1.03, pr, v32="reached_base") for pf, pr in mid] + tail
    d = _decide(doc, w, c)
    assert d["decision"] == "incomplete" and len(d["recompute"]) == 6
    # признак срыва есть: p100 здорова (π 3,89 < 4,12), следующая рассчитанная p105 сорвана — отмена
    d = _decide(doc, w, base + [_rec(w, r, "p105", 1.05, 0.016, 2.49, v32="reached_base")])
    assert d["decision"] == "reline_cancelled" and "p105 сорвана" in d["why"]


def test_medium_error_point_through_real_merge(doc):
    """Повтор сценария проверки через настоящий l3_line_medium.merge_stage и su2_reline.build: p100 здорова, у p105
    вердикт v3.2 error и расхода нет, p108–p114 здоровы, p115 сорвана — merge отмечает проблему, решение merge_invalid
    (не reline_cancelled); без merge (только analyze_wheel) p105 — invalid, отмены нет (FIXTURE)."""
    su2_dir = os.path.join(R.ROOT, "routes", "gtu", "platform", "su2")
    sys.path.insert(0, su2_dir)
    import l3_line_medium as LM
    w, r = "r01_j131_c1", doc["wheels"]["r01_j131_c1"]
    recs = ([_rec(w, r, "p100", 1.0, 1.044, 3.89), _rec(w, r, "p105", 1.05, None, None, v32="error")]
            + [_rec(w, r, L3.point_label(pf), pf, 1.03 - 0.01 * k, pr)
               for k, (pf, pr) in enumerate(((1.08, 4.27), (1.10, 4.35), (1.12, 4.42), (1.13, 4.46), (1.14, 4.51)))]
            + [_rec(w, r, "p115", 1.15, 0.016, 2.49, v32="reached_base")])
    pk = {"dir": "FIXTURE", "mesh_md5": "FIXTURE", "mesh_nodes": 700000, "mesh_level": "medium", "pfracs": [1.0, 1.05]}
    st = L3.load_stage(R._p(R.CASES), w)
    probs, wd = LM.merge_stage(w, [pk], recs, st, None, None, None, iter_cap=15000)
    assert any("без записи v3.2" in x and "p105" in x for x in probs)
    merged = {"passed": not probs, "problems": probs, "missing": [], "expected": [w], "wheels": {w: wd}}
    got = R.build(merged)
    assert got["medium_decisions"] == {w: "merge_invalid"}
    d = _decide(doc, w, recs)
    assert d["decision"] != "reline_cancelled" and d["invalid_medium"] == {"p105": "вердикт v3.2 'error'"}


# ----------------------------------------------------------------------------------------------- настоящий merge по заданию
def _fixture_run(root, doc, drop_jobs=(), patch=None):
    """Выход прогона FIXTURE по настоящему файлу задач jobs_su2_medium_stall_6fe6.json: все задачи (кроме drop_jobs), по
    задаче — пакет с пинами sha256 задания, точки medium = coarse (по меткам coarse; промежуточные — линейно по pfrac между
    соседними точками coarse) с ṁ x 1,005, _DONE.json код 0, summary.json статус ok. patch(колесо, запись) — порча точки."""
    jobs = R.load(R.MEDIUM_JOBS)
    pins, run = jobs["input"]["code_sha256"], root / "runs" / "FIXTURE-run"
    results = {}
    for pk in jobs["packs"]:
        if pk["job"] in drop_jobs:
            continue
        w = pk["stage"]
        cp = sorted(doc["wheels"][w]["points"], key=lambda x: x["pfrac"])
        d = run / pk["job"] / pk["out_dir"]
        d.mkdir(parents=True)
        (d / "l3_pack_summary.json").write_text(json.dumps(
            {"stage": w, "pfracs": pk["pfracs"], "np": pk["np"], "setup_sha256": pins[jobs["input"]["setup"]],
             "cases_sha256": pins[jobs["input"]["cases"]], "exits": {lb: 0 for lb in pk["labels"]},
             "mesh_info": {"md5": f"FIXTURE-{w}", "NPOIN": pk["nodes_medium_estimate"][0], "level": "medium"}}))
        for lb, pf in zip(pk["labels"], pk["pfracs"]):
            same = [x for x in cp if abs(x["pfrac"] - pf) < 1e-9]
            if same:
                src = same[0]
                m, pr, eta, v32 = src["m_wheel"], src["pr_tt"], src["eta_tt"], src["verdicts"]["v3.2"]
            else:                                  # между соседними точками coarse (обе здоровые — линейно, иначе — сорвана)
                a = max((x for x in cp if x["pfrac"] < pf), key=lambda x: x["pfrac"])
                b = min((x for x in cp if x["pfrac"] > pf), key=lambda x: x["pfrac"])
                if a["state"] == b["state"] == "healthy":
                    t = (pf - a["pfrac"]) / (b["pfrac"] - a["pfrac"])
                    m, pr, eta = (a[k] + t * (b[k] - a[k]) for k in ("m_wheel", "pr_tt", "eta_tt"))
                    v32 = "established"
                else:
                    m, pr, eta, v32 = b["m_wheel"], b["pr_tt"], b["eta_tt"], "reached_base"
            rec = {"label": lb, "pfrac": pf, "stage": w, "p_out_Pa": pf * 3.1e5, "m_wheel": m * 1.005,
                   "m_frac_1d": m * 1.005 / doc["wheels"][w]["design_1d"]["m_kg_s"], "pr_tt": pr, "eta_tt": eta,
                   "imbalance_mean": 0.01, "iters_total": 15000, "iter_cap_hit": True, "stopped_by_time": False,
                   "criteria_version": "v3.2", "verdict_v32": v32, "verdict_v33": v32, "mesh_level": "medium",
                   "mesh_nodes": pk["nodes_medium_estimate"][0]}
            if patch:
                rec = patch(w, rec)
            (d / lb).mkdir()
            (d / lb / "l3_point.json").write_text(json.dumps(rec))
        (run / pk["job"] / "_DONE.json").write_text(json.dumps({"attempt": 1, "phase": "done", "exit_code": 0}))
        results[pk["job"]] = {"status": "ok", "attempts": 1}
    (run / "summary.json").write_text(json.dumps({"results": results}))
    return run


def _merge_and_decide(tmp_path, run, jobs_path=None):
    su2_dir = os.path.join(R.ROOT, "routes", "gtu", "platform", "su2")
    if su2_dir not in sys.path:
        sys.path.insert(0, su2_dir)
    import l3_line_medium as LM
    mo, ro = tmp_path / "merge_FIXTURE.json", tmp_path / "reline_FIXTURE.json"
    rc_m = LM.main(["merge", "--in", str(run), "--jobs", str(jobs_path or R._p(R.MEDIUM_JOBS)),
                    "--expect", "r01_j131_c1,r14_j422_c2", "--out", str(mo)])
    merged = json.loads(mo.read_text())
    rc_r = R.main(["--medium", str(mo), "--out", str(ro)])
    return rc_m, merged, rc_r, json.loads(ro.read_text())


def test_real_merge_r14_lost_does_not_block_r01(doc, tmp_path, monkeypatch):
    """Цепочка merge -> su2_reline по настоящему файлу задач на выходе FIXTURE: всё на месте — merge код 0, confirmed у
    r01 и r14; задача su2-medstall-r14-m2 потеряна — merge код 1 (нет пакета, нет точек r14), а r01 решается (confirmed),
    r14 — merge_invalid, код su2_reline 0; обе задачи r14 потеряны (колеса нет) — то же."""
    monkeypatch.chdir(tmp_path)
    rc_m, merged, rc_r, got = _merge_and_decide(tmp_path, _fixture_run(tmp_path, doc))
    assert rc_m == 0 and merged["passed"] and rc_r == 0
    assert got["medium_decisions"] == {"r01_j131_c1": "confirmed", "r14_j422_c2": "confirmed"}
    for drop in (("su2-medstall-r14-m2",), ("su2-medstall-r14-m1", "su2-medstall-r14-m2")):
        sub = tmp_path / "-".join(drop)
        sub.mkdir()
        rc_m, merged, rc_r, got = _merge_and_decide(sub, _fixture_run(sub, doc, drop_jobs=drop))
        assert rc_m == 1 and not merged["passed"]
        assert any(p.startswith("нет пакета su2-medstall-r14-m2/") for p in merged["problems"]), merged["problems"]
        assert got["medium_decisions"] == {"r01_j131_c1": "confirmed", "r14_j422_c2": "merge_invalid"}, drop
        v = got["medium_merge"]["validity"]
        assert v["common"] == [] and "r01_j131_c1" not in v["by_wheel"] and v["by_wheel"]["r14_j422_c2"]
        assert rc_r == 0


def test_real_merge_nan_point_is_point_level(doc, tmp_path, monkeypatch):
    """Расходящаяся точка medium (вердикт v3.2 diverged, расход NaN) — у merge проблема колеса r01, у su2_reline — не
    оценённая точка, а не merge_invalid обоих колёс: p113 (не важна: p114 здорова, запас по p114) — confirmed; p114 (важна:
    последняя здоровая — p113, запас по ней < 10 %, между ней и сорванной p115 — p114) — incomplete, досчитать p114; r14
    решается в обоих случаях. Точка с вердиктом error (сбой записи) — merge_invalid только у r01, код 1 (FIXTURE)."""
    monkeypatch.chdir(tmp_path)

    def nan_at(label, verdict="diverged"):
        def patch(w, rec):
            if w == "r01_j131_c1" and rec["label"] == label:
                return dict(rec, verdict_v32=verdict, verdict_v33=verdict, m_wheel=float("nan"), m_frac_1d=float("nan"))
            return rec
        return patch
    for lb, want in (("p113", "confirmed"), ("p114", "incomplete")):
        sub = tmp_path / lb
        sub.mkdir()
        rc_m, merged, rc_r, got = _merge_and_decide(sub, _fixture_run(sub, doc, patch=nan_at(lb)))
        assert rc_m == 1 and merged["problems"] == [f"r01_j131_c1: точки без записи v3.2 или расхода ['{lb}']"]
        assert got["medium_decisions"] == {"r01_j131_c1": want, "r14_j422_c2": "confirmed"}, lb
        md = got["wheels"]["r01_j131_c1"]["medium_decision"]
        assert lb in md["merge_point_level"] and lb in md["invalid_medium"]
        assert got["medium_merge"]["validity"]["by_wheel"] == {} and rc_r == 0
        if want == "incomplete":
            assert md["recompute"] == ["p114"] and md["sm_at_relined_medium"] < R.SM_MIN
    sub = tmp_path / "error"
    sub.mkdir()
    rc_m, merged, rc_r, got = _merge_and_decide(sub, _fixture_run(sub, doc, patch=nan_at("p113", "error")))
    assert got["medium_decisions"] == {"r01_j131_c1": "merge_invalid", "r14_j422_c2": "confirmed"} and rc_r == 1


def test_real_merge_snapshot_problem_blocks_all(doc, tmp_path, monkeypatch):
    """Общая проблема (sha256 постановки в файле задач FIXTURE не совпадает ни с веткой, ни со снимком) — merge_invalid у
    обоих колёс, код 1."""
    monkeypatch.chdir(tmp_path)
    jobs = R.load(R.MEDIUM_JOBS)
    jobs["input"]["code_sha256"][jobs["input"]["setup"]] = "0" * 64
    jf = tmp_path / "jobs_FIXTURE.json"
    jf.write_text(json.dumps(jobs))
    rc_m, merged, rc_r, got = _merge_and_decide(tmp_path, _fixture_run(tmp_path, doc), jobs_path=jf)
    assert rc_m == 1 and any("не закреплённый" in p for p in got["medium_merge"]["validity"]["common"])
    assert got["medium_decisions"] == {"r01_j131_c1": "merge_invalid", "r14_j422_c2": "merge_invalid"} and rc_r == 1
