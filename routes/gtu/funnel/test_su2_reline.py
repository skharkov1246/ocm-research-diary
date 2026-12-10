"""Тесты перепривязки рабочей точки колёс L3 к линии SU2 (su2_reline.py) без AWS и без решателя: расход колеса — как
l3_line.point_record (каналы x стороны), классы точек (здоровая, не установилась, сорвана, недосчитана), интерполяция при
π 1D без экстраполяции и не через сорванную точку, ветвь — до первой сорванной, точка 1D на линии SU2 (как l3_line) и на
дроссельной линии 1D, оценка снизу запаса по срыву по формуле l3_line.line_summary, флаг design_pr_reached, вердикты колёс,
решение по итогу сетки medium (MEDIUM_RULE: merge_invalid по колесу, reline_cancelled только по признаку срыва — π 1D за
срывом или запас ниже SM_MIN при сорванной точке рядом, incomplete при недосчитанных, без записи и не установившихся
точках у границы или при неопределённой границе, not_bracketed, граница срыва medium против coarse — ok / moved /
undetermined, сравнение сеток в общих точках и перепривязанного расхода) через analyze_wheel, через настоящий
l3_line_medium.merge_stage и merge по настоящему файлу задач (потеря задач r14 не блокирует r01; точка с NaN — не
оценённая точка, а не merge_invalid; --exclude-point — только для точки без записи v3.2, с ненулевым кодом или названной
проблемой merge, иначе код 2; какие проблемы merge он снимает) и путь --medium; граница срыва при не оценённой на medium
последней здоровой coarse (edge_not_rated_at, не сдвиг); SM_MIN — из offdesign_l1.py двумя способами; путь «турбина по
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
    """Точка без записи — invalid (расход не записан, вердикт v3.2 error или не записан, исключена вручную), досчитанная, но
    не разрешившаяся — unresolved (вердикт not_base / diverged, расход NaN при записи v3.2); ни та, ни другая не сорвана,
    даже с малым расходом (FIXTURE)."""
    m1d = 20.0
    assert R.classify(_pt("p1", 1.0, None, 3.0, 0.8), m1d) == "invalid"
    for v in ("error", None):
        assert R.classify(_pt("p1", 1.0, 0.1, 3.0, 0.8, v32=v), m1d) == "invalid", v
        assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, v32=v), m1d) == "invalid", v
    for v in ("not_base", "diverged"):
        assert R.classify(_pt("p1", 1.0, 0.1, 3.0, 0.8, v32=v), m1d) == "unresolved", v
        assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, v32=v), m1d) == "unresolved", v
    assert R.classify(_pt("p1", 1.0, float("nan"), 3.0, 0.8, v32="reached_base"), m1d) == "unresolved"
    assert R.classify(_pt("p1", 1.0, float("nan"), 3.0, 0.8, v32="error"), m1d) == "invalid"
    assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, excluded="FIXTURE"), m1d) == "invalid"
    assert R.classify(_pt("p1", 1.0, 0.1, 3.0, 0.8, v32="reached_base"), m1d) == "collapsed"
    assert R.invalid(_pt("p1", 1.0, None, 3.0, 0.8)) == "расход колеса не записан"


def test_classify_unresolved_at_iter_cap():
    """Не здоровая точка при потолке итераций (итераций >= потолка или iter_cap_hit) с целым потоком — unresolved: повтор
    того же задания побитно даёт тот же исход; ниже потолка или без известного потолка — not_healthy; сорванная при
    потолке — collapsed; established при потолке — healthy (FIXTURE)."""
    m1d, cap = 20.0, 15000
    rb = dict(v32="reached_base")
    assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, iters_total=15000, **rb), m1d, iter_cap=cap) == "unresolved"
    assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, iters_total=9000, iter_cap_hit=True, **rb), m1d,
                      iter_cap=cap) == "unresolved"
    assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, iters_total=9000, **rb), m1d, iter_cap=cap) == "not_healthy"
    assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, iters_total=15000, **rb), m1d) == "not_healthy"
    assert R.classify(_pt("p1", 1.0, 0.1, 3.0, 0.8, iters_total=15000, **rb), m1d, iter_cap=cap) == "collapsed"
    assert R.classify(_pt("p1", 1.0, 19.0, 3.0, 0.8, iters_total=15000), m1d, iter_cap=cap) == "healthy"
    r = R.analyze_wheel(_st(), [_pt("p100", 1.0, 20.8, 3.9, 0.83, v32="reached_base", iters_total=15000)], iter_cap=cap)
    assert r["unresolved"] == {"p100": "вердикт v3.2 'reached_base' при потолке итераций (15000 из 15000): поток цел, "
                                       "точка не установилась"} and r["counts"]["unresolved"] == 1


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
    assert r["counts"] == {"healthy": 4, "not_healthy": 0, "collapsed": 1, "unfinished": 0, "invalid": 0, "unresolved": 0}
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


def test_medium_collapse_left_of_relined_point_non_monotone():
    """Сорванная точка левее перепривязанной (p102 FIXTURE, ṁ 2 % от 1D), а p105, p110 правее неё здоровы: ветвь — p090,
    p100 (π 3,6 и 3,9 < π 1D 4,0), π 1D достигается только правее срыва, интерполяции через срыв нет. Линия немонотонна
    (каждая точка medium разгоняется с нуля) — не reline_cancelled, а incomplete с non_monotone: пересчитать p102 с другим
    стартом; отмена, которой не было, записана в cancel_withheld."""
    m = _med(_scaled(add=[_pt("p102", 1.02, 0.4, 2.5, 0.37, v32="reached_base", iters_total=15000)]))
    assert m["first_collapsed"]["label"] == "p102" and m["last_healthy"]["label"] == "p100"
    assert m["design_pr_reached"] and not m["design_pr_reached_below_collapse"] and m["relined"] is None
    assert m["healthy_above_first_collapse"] == ["p105", "p110"] and not m["healthy_below_collapse"]
    assert m["stall_edge"]["pfrac"] == [1.0, 1.02]
    d = R.medium_compare(_coarse(), m)
    assert d["decision"] == "incomplete" and d["non_monotone"] and d["recompute"] == ["p102"]
    assert d["non_monotone_points"] == ["p102"] and "другим стартом" in d["recompute_how"]["p102"]
    assert "немонотонна" in d["why"] and "p102" in d["cancel_withheld"] and d["unresolved"] == []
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
    граница сдвинулась влево больше чем на шаг (moved), запас ≈ 6,4 % < 10 %, рядом сорванная точка. На монотонной линии
    это отмена, но p110 правее сорванной p107 здорова — линия немонотонна: incomplete с non_monotone, пересчитать p107
    (не confirmed, как раньше, когда точка здоровая на coarse и сорванная на medium выпадала из сравнения) (FIXTURE)."""
    m = _med(_scaled(add=[_pt("p107", 1.07, 0.4, 2.5, 0.37, v32="reached_base")]))
    assert m["last_healthy"]["label"] == "p105" and m["stall_edge"]["pfrac"] == [1.05, 1.07]
    assert m["relined"]["between"] == ["p100", "p105"]
    d = R.medium_compare(_coarse(), m)
    assert d["decision"] == "incomplete" and d["non_monotone"] and d["recompute"] == ["p107"]
    assert "p110" in d["note_edge"] and d["edge_moved"] and "reline_cancelled" in d["why"]
    assert d["sm_bounded_by"] == "p105" and "p105" in d["cancel_withheld"]
    ec = d["stall_edge_check"]
    assert ec["status"] == "moved" and ec["step_left_pfrac"] == 1.07 and ec["coarse_edge_pfrac"] == [1.1, 1.15]
    assert d["sm_at_relined_medium"] == pytest.approx((4.2 / 20.4) / (4.0 / m["relined"]["m_wheel"]) - 1.0)
    assert d["sm_at_relined_medium"] < R.SM_MIN and not d["sm_ok"]


def test_medium_non_monotone_robust_decision_is_kept():
    """Сорванная p115 и здоровая p120 правее неё (FIXTURE): линия немонотонна, но граница и запас — по первой сорванной
    (консервативно: граница не правее неё), и по ним всё в норме — confirmed с пометкой non_monotone, не incomplete;
    граница сдвинулась (p107 сорвана, p110 здорова), а запас >= 10 % — reline_to_medium с edge_moved и non_monotone."""
    d = R.medium_compare(_coarse(), _med(_scaled(add=[_pt("p120", 1.2, 19.0, 4.6, 0.86)])))
    assert d["decision"] == "confirmed" and d["non_monotone"] and d["non_monotone_points"] == ["p115"]
    assert "note_edge" in d and "recompute" not in d
    st = _st(pr=3.8)
    c = R.analyze_wheel(st, copy.deepcopy(_line_fixture()))
    base = [p for p in _line_fixture() if p["label"] in ("p090", "p100", "p105")]
    d = R.medium_compare(c, R.analyze_wheel(st, copy.deepcopy(base + [_pt("p107", 1.07, 0.3, 2.5, 0.37, v32="reached_base"),
                                                                      _pt("p110", 1.1, 19.9, 4.4, 0.86)]), iter_cap=15000))
    assert d["decision"] == "reline_to_medium" and d["edge_moved"] and d["non_monotone"] and d["sm_ok"]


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


def _r01_line(doc, healthy, collapsed, pr_k=1.003, m_k=1.002):
    """Линия medium r01 FIXTURE на настоящих числах coarse: здоровые точки — coarse (p105, p108 — линейно p100–p110, p113 —
    середина p112–p114) с ṁ x m_k и π x pr_k, сорванные — ṁ 1,6 % от 1D, π 2,49."""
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
    recs = [_rec(w, r, lb, int(lb[1:]) / 100, vals[lb][0] * m_k / m1d, vals[lb][1] * pr_k) for lb in healthy]
    recs += [_rec(w, r, lb, int(lb[1:]) / 100, 0.016, 2.49, v32="reached_base") for lb in collapsed]
    return recs


def test_medium_left_shift_of_stall_edge_on_committed_r01(doc):
    """Сценарий проверки на настоящей линии coarse r01 (граница p114–p115, запас 11,3 %): на medium p100, p105, p108,
    p110 здоровы (ṁ x 1,002, π x 1,003 — общие точки в допуске), p112–p115 сорваны. Граница сдвинулась к p110–p112 — больше
    чем на шаг (шаг medium левее p114 — p113), запас по p110 ≈ 4,4 % < 10 %, следующая рассчитанная p112 сорвана —
    reline_cancelled (раньше — confirmed: p112, p114 выпадали из сравнения); граница на месте — confirmed (FIXTURE)."""
    w = "r01_j131_c1"
    d = _decide(doc, w, _r01_line(doc, ("p100", "p105", "p108", "p110"), ("p112", "p113", "p114", "p115")))
    ec = d["stall_edge_check"]
    assert ec["status"] == "moved" and ec["coarse_edge_pfrac"] == [1.14, 1.15] and ec["medium_edge_pfrac"] == [1.1, 1.12]
    assert ec["step_left_pfrac"] == 1.13 and [x["label"] for x in ec["coarse_healthy_medium_collapsed"]] == ["p112", "p114"]
    assert d["shared_ok"] == {"enough": True, "flow": True, "pr": True} and d["relined_flow_ok"]
    assert d["decision"] == "reline_cancelled" and d["edge_moved"] and "p112 сорвана" in d["why"]
    assert d["sm_bounded_by"] == "p110" and "по последней здоровой medium p110" in d["why"]
    assert round(d["sm_at_relined_medium"] * 100, 1) == 4.4 and round(d["sm_at_relined_coarse"] * 100, 1) == 11.3
    # граница на месте (p114 здорова, p115 сорвана) — confirmed, запас по p114 ≈ 11,3 %, линия coarse подтверждена
    d = _decide(doc, w, _r01_line(doc, ("p100", "p105", "p108", "p110", "p112", "p113", "p114"), ("p115",)))
    assert d["stall_edge_check"]["status"] == "ok" and d["sm_ok"] and d["decision"] == "confirmed"
    assert d["stall_edge_check"]["coarse_healthy_medium_collapsed"] == [] and not d["edge_shifted_one_step"]
    assert d["sm_bounded_by"] == "p114" and "линия coarse подтверждена" in d["why"]


def test_medium_one_step_shift_on_committed_r01(doc):
    """Сдвиг границы на шаг на настоящей линии coarse r01 (FIXTURE): p114 на medium сорвана, p113 здорова — граница в
    допуске (ok, edge_shifted_one_step), а решение — по запасу у рабочей точки medium по последней здоровой medium p113
    (MEDIUM_RULE stall_edge_check): при π как на coarse запас 9,3 % < 10 % и следующая p114 сорвана — reline_cancelled;
    при π medium выше на 1 % — 10,5 % — confirmed, но не «линия coarse подтверждена»: в why названы сорванная p114 и p113,
    по которой считан запас. Порог — π выше на ≈ 0,6 % (оценка; у 8bd7 π на medium выше на 0,8–2,2 %)."""
    w = "r01_j131_c1"
    healthy, collapsed = ("p100", "p105", "p108", "p110", "p112", "p113"), ("p114", "p115")
    d = _decide(doc, w, _r01_line(doc, healthy, collapsed, pr_k=1.0, m_k=1.0))
    ec = d["stall_edge_check"]
    assert ec["status"] == "ok" and ec["shifted_one_step"] and ec["coarse_last_healthy_on_medium"] == "collapsed"
    assert [x["label"] for x in ec["coarse_healthy_medium_collapsed"]] == ["p114"] and d["edge_shifted_one_step"]
    assert round(d["sm_at_relined_medium"] * 100, 1) == 9.3 and d["sm_bounded_by"] == "p113"
    assert d["decision"] == "reline_cancelled" and "по последней здоровой medium p113" in d["why"]
    assert "p114 сорвана" in d["why"] and "сдвинулась влево на шаг" in d["why"]
    d = _decide(doc, w, _r01_line(doc, healthy, collapsed, pr_k=1.01, m_k=1.0))
    assert d["edge_shifted_one_step"] and d["sm_ok"] and round(d["sm_at_relined_medium"] * 100, 1) == 10.5
    assert d["decision"] == "confirmed" and d["sm_bounded_by"] == "p113" and "линия coarse подтверждена" not in d["why"]
    assert "p114" in d["why"] and "по последней здоровой medium p113" in d["why"] and "на шаг левее coarse" in d["why"]
    # порог по π (оценка): +0,5 % — отмена, +0,6 % — подтверждение; ṁ при равномерном сдвиге на запас не влияет
    sm = {k: _decide(doc, w, _r01_line(doc, healthy, collapsed, pr_k=k, m_k=1.0))["sm_at_relined_medium"]
          for k in (1.005, 1.006)}
    assert sm[1.005] < R.SM_MIN <= sm[1.006]
    assert _decide(doc, w, _r01_line(doc, healthy, collapsed, pr_k=1.01, m_k=1.005))["sm_at_relined_medium"] == \
        pytest.approx(d["sm_at_relined_medium"], rel=1e-12)
    # p114 не оценена (остановлена сроком) — сдвига не видно (edge_not_rated_at, не edge_shifted_one_step): запас по p113
    # ниже 10 % — incomplete, досчитать p114 (при запасе не ниже 10 % — confirmed: test_medium_coarse_edge_point_not_rated_…)
    recs = _r01_line(doc, healthy, ("p115",), pr_k=1.0, m_k=1.0)
    recs.append(dict(_r01_line(doc, ("p114",), ())[0], stopped_by_time=True))
    d = _decide(doc, w, recs)
    assert d["decision"] == "incomplete" and d["recompute"] == ["p114"] and d["unresolved"] == []
    assert "с большим сроком SU2" in d["recompute_how"]["p114"] and "без признака срыва" not in d["why"]
    assert not d["edge_shifted_one_step"] and d["edge_not_rated_at"] == "p114"


def test_medium_non_monotone_on_committed_r01(doc):
    """Немонотонная линия medium на настоящей coarse r01 (FIXTURE): (D) p100–p112 здоровы, p113 сорвана, p114 здорова,
    p115 сорвана; (C) сорвана только p112, p113 и p114 здоровы. Раньше — reline_cancelled (запас 7,3 % и 4,0 %), теперь —
    incomplete с non_monotone: сорванная между здоровыми — признак зависимости от разгона (каждая точка medium
    разгоняется с нуля), пересчитать её с другим стартом."""
    w = "r01_j131_c1"
    d = _decide(doc, w, _r01_line(doc, ("p100", "p105", "p108", "p110", "p112", "p114"), ("p113", "p115"), 1.0, 1.0))
    assert d["decision"] == "incomplete" and d["non_monotone"] and d["recompute"] == ["p113"]
    assert d["healthy_above_first_collapse"] == ["p114"] and round(d["sm_at_relined_medium"] * 100, 1) == 7.3
    d = _decide(doc, w, _r01_line(doc, ("p100", "p105", "p108", "p110", "p113", "p114"), ("p112", "p115"), 1.0, 1.0))
    assert d["decision"] == "incomplete" and d["non_monotone"] and d["recompute"] == ["p112"]
    assert round(d["sm_at_relined_medium"] * 100, 1) == 4.0 and "reline_cancelled" in d["why"]


def test_medium_unresolved_points_terminate_incomplete(doc):
    """Не разрешившиеся точки (FIXTURE на настоящей coarse r01): p100–p113 здоровы, p114 — reached_base при потолке
    итераций (15 000, iter_cap_hit) с целым потоком, p115 сорвана; запас по p113 9,3 % < 10 %. Повтор того же задания
    побитно даёт тот же исход, поэтому p114 — не в recompute, а в unresolved: incomplete со списком (terminal), без
    «признака срыва рядом нет» — p115 рядом сорвана. То же у p114 с NaN-расходом (diverged) и при вердикте reached_base с
    расходом NaN. Рядом с недосчитанной p113 (срок) — recompute [p113], unresolved [p114], не terminal."""
    w, r = "r01_j131_c1", doc["wheels"]["r01_j131_c1"]
    healthy = ("p100", "p105", "p108", "p110", "p112", "p113")
    tail = _r01_line(doc, (), ("p115",))
    p114 = _r01_line(doc, ("p114",), (), 1.0, 1.0)[0]
    for bad in (dict(p114, verdict_v32="reached_base", verdict_v33="reached_base"),
                dict(p114, verdict_v32="diverged", verdict_v33="diverged", m_wheel=float("nan")),
                dict(p114, verdict_v32="reached_base", verdict_v33="reached_base", m_wheel=float("nan"))):
        d = _decide(doc, w, _r01_line(doc, healthy, (), 1.0, 1.0) + [bad] + tail)
        assert d["decision"] == "incomplete" and d["recompute"] == [] and d["unresolved"] == ["p114"], bad
        assert d["terminal"] and "p114" in d["unresolved_medium"] and "потолком итераций" in d["unresolved_how"]["p114"]
        assert "без признака срыва" not in d["why"] and "p115" in d["why"] and "решение на этом кончается" in d["why"]
        assert d["sm_bounded_by"] == "p113" and round(d["sm_at_relined_medium"] * 100, 1) == 9.3
    recs = (_r01_line(doc, healthy[:-1], (), 1.0, 1.0) + [dict(_r01_line(doc, ("p113",), (), 1.0, 1.0)[0],
                                                                stopped_by_time=True),
                                                           dict(p114, verdict_v32="reached_base")] + tail)
    d = _decide(doc, w, recs)
    assert d["decision"] == "incomplete" and d["recompute"] == ["p113"] and d["unresolved"] == ["p114"]
    assert not d["terminal"] and d["sm_bounded_by"] == "p112"


def test_sm_exactly_sm_min_is_confirmed():
    """Граница порога (MEDIUM_RULE: запас >= sm_min): запас ровно равен sm_min — confirmed, на ulp выше порога — уже нет
    (следующая рассчитанная p115 сорвана — reline_cancelled) (FIXTURE)."""
    import math
    c, m = _coarse(), _med(_scaled(m=1.002))
    sm = m["surge_margin_lower_bound"]["at_relined"]
    d = R.medium_compare(c, m, {"sm_min": sm})
    assert d["sm_at_relined_medium"] == d["sm_min"] == sm and d["sm_ok"] and d["decision"] == "confirmed"
    d = R.medium_compare(c, m, {"sm_min": math.nextafter(sm, 1.0)})
    assert not d["sm_ok"] and d["decision"] == "reline_cancelled"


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
    """Путь «турбина и цикл по 1D» у r01 отвергнут по оценке снизу 7,8 % (по p114, как критерий L3: граница — последняя
    устойчивая точка) — её одной достаточно; оценка у края — 9,8 % линейно p112–p114 и 10,1 % параболой p110/p112/p114
    (второй способ — пересчёт по точкам): около порога, решение по ней не принимается и от выбора экстраполяции не
    зависит. Перепривязка принята как рекомендованная, у r01 запас 11,3 %."""
    r = doc["wheels"]["r01_j131_c1"]
    alt = r["alternatives"][0]
    assert alt["option"] == "turbine_1d" and alt["status"] == "rejected" and r["choice"]["rejected"] == ["turbine_1d"]
    assert alt["rejected_by"].startswith("sm_lower_bound") and "одной достаточно" in alt["why"]
    p110, p112, p114 = (_pt_of(doc, "r01_j131_c1", x) for x in ("p110", "p112", "p114"))
    pr_e = p114["pr_tt"] + (p114["pr_tt"] - p112["pr_tt"]) * 0.5
    m_e = p114["m_wheel"] + (p114["m_wheel"] - p112["m_wheel"]) * 0.5
    k1d = 4.12012 / 23.916
    assert alt["sm_edge_estimate"] == pytest.approx((pr_e / m_e) / k1d - 1.0, rel=1e-9)
    # парабола по pfrac через p110 (1,10), p112 (1,12), p114 (1,14) в 1,15: веса Лагранжа 0,375, −1,25, 1,875
    w = [(1.15 - 1.12) * (1.15 - 1.14) / ((1.10 - 1.12) * (1.10 - 1.14)),
         (1.15 - 1.10) * (1.15 - 1.14) / ((1.12 - 1.10) * (1.12 - 1.14)),
         (1.15 - 1.10) * (1.15 - 1.12) / ((1.14 - 1.10) * (1.14 - 1.12))]
    assert w == pytest.approx([0.375, -1.25, 1.875])
    pr_q = sum(c * p["pr_tt"] for c, p in zip(w, (p110, p112, p114)))
    m_q = sum(c * p["m_wheel"] for c, p in zip(w, (p110, p112, p114)))
    assert (round(pr_q, 4), round(m_q, 4)) == (4.4942, 23.7023)
    assert alt["sm_edge_estimate_quadratic"] == pytest.approx((pr_q / m_q) / k1d - 1.0, rel=1e-9)
    assert round(alt["sm_lower_bound"] * 100, 1) == 7.8 and round(alt["sm_edge_estimate"] * 100, 1) == 9.8
    assert round(alt["sm_edge_estimate_quadratic"] * 100, 1) == 10.1
    assert alt["sm_lower_bound"] < R.SM_MIN and alt["sm_edge_estimate_range"][0] < R.SM_MIN < alt["sm_edge_estimate_range"][1]
    assert "9.8–10.1 %" in alt["why"] and "решение по ней не принимается" in alt["why"]
    ex = r["surge_margin_edge_estimate"]
    assert ex["quadratic"]["edge"]["from"] == ["p110", "p112", "p114"] and round(ex["quadratic"]["at_relined"] * 100, 1) == 13.7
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
    cap = int(L3.load_setup(R._p(R.SETUP))["iter_cap"])
    for w, r in doc["wheels"].items():
        st = {"args": {"m": r["design_1d"]["m_kg_s"], "pr": r["design_1d"]["pr_tt"]}, "meanline": {"PRs": r["design_1d"]["pr_tt"]}}
        for f in (0.3, 0.9):
            again = R.analyze_wheel(st, copy.deepcopy(r["points"]), collapse_frac=f, iter_cap=cap)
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
    """--medium по итогу merge FIXTURE: здоровость — по v3.2 (p112 — reached_base при потолке итераций: не разрешилась,
    p114 здорова), решение confirmed, запись в отдельный файл; без --out — отказ; --exclude-point без --medium или не
    в форме колесо:метка — отказ."""
    d = R.build()
    src, out = tmp_path / "merge_FIXTURE.json", tmp_path / "reline_medium_FIXTURE.json"
    src.write_text(json.dumps(_merge_fixture(d)), encoding="utf-8")
    assert R.main(["--medium", str(src), "--out", str(out)]) == 0
    got = json.load(open(out, encoding="utf-8"))["wheels"]["r01_j131_c1"]
    states = {p["label"]: p["state"] for p in got["medium"]["points"]}
    assert states["p112"] == "unresolved" and states["p114"] == "healthy"
    assert got["medium"]["last_healthy"]["label"] == "p114"
    assert got["medium_decision"]["decision"] == "confirmed"
    assert got["medium_decision"]["flow_change_relined"] == pytest.approx(0.005, abs=1e-9)
    assert [x["label"] for x in got["medium_decision"]["shared_points"]][-2:] == ["p110", "p114"]
    assert got["medium"]["mesh_nodes"]["NPOIN"] == 700000
    with pytest.raises(SystemExit):
        R.main(["--medium", str(src)])            # без --out не перезаписывает итог coarse
    with pytest.raises(SystemExit):
        R.main(["--check", "--exclude-point", "r01_j131_c1:p113"])
    for bad in ("p113", "r99_FIXTURE:p113", "r01_j131_c1:113"):
        with pytest.raises(SystemExit):
            R.parse_exclude([bad])
    assert R.parse_exclude(["r01_j131_c1:p113", "r01_j131_c1:p113", "r14_j422_c2:p100"]) == {
        "r01_j131_c1": ["p113"], "r14_j422_c2": ["p100"]}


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
    incomplete, досчитать с большим сроком; (c) то же, но p105–p114 — reached_base при потолке итераций при целом потоке:
    не разрешились — incomplete со списком unresolved (terminal), recompute пуст. Отмены перепривязки нет."""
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
    assert all("большим сроком" in d["recompute_how"][x] for x in d["recompute"]) and d["unresolved"] == []
    c = base + [_rec(w, r, L3.point_label(pf), pf, 1.03, pr, v32="reached_base") for pf, pr in mid] + tail
    d = _decide(doc, w, c)
    assert d["decision"] == "incomplete" and d["recompute"] == [] and len(d["unresolved"]) == 6 and d["terminal"]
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
def _fixture_run(root, doc, drop_jobs=(), patch=None, failed=None, exits=None, missing=()):
    """Выход прогона FIXTURE по настоящему файлу задач jobs_su2_medium_stall_6fe6.json: все задачи (кроме drop_jobs), по
    задаче — пакет с пинами sha256 задания, точки medium = coarse (по меткам coarse; промежуточные — линейно по pfrac между
    соседними точками coarse) с ṁ x 1,005, _DONE.json код 0, summary.json статус ok. patch(колесо, запись) — порча точки.
    failed — {задача: последняя строка _stdout.log}: задача кончилась кодом 1 (отказ проверки итога на машине), статус
    failed, как у runner.py после ненулевого кода. exits — {(колесо, метка): код} точки в l3_pack_summary.json (как
    l3_line.cmd_pack: exits[метка] = код подпроцесса точки; по умолчанию 0); missing — {(колесо, метка)}: папка точки не
    записана (подпроцесс упал до записи l3_point.json)."""
    failed, exits, missing = failed or {}, exits or {}, set(missing)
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
             "cases_sha256": pins[jobs["input"]["cases"]], "exits": {lb: exits.get((w, lb), 0) for lb in pk["labels"]},
             "points_written": sum(1 for lb in pk["labels"] if (w, lb) not in missing),
             "mesh_info": {"md5": f"FIXTURE-{w}", "NPOIN": pk["nodes_medium_estimate"][0], "level": "medium"}}))
        for lb, pf in zip(pk["labels"], pk["pfracs"]):
            if (w, lb) in missing:
                continue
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
        bad = pk["job"] in failed
        (run / pk["job"] / "_stdout.log").write_text(
            f"mesh {pk['nodes_medium_estimate'][0]} FIXTURE\n" + (failed[pk["job"]] + "\n" if bad else ""), encoding="utf-8")
        (run / pk["job"] / "_DONE.json").write_text(json.dumps({"attempt": 1, "phase": "cmd" if bad else "done",
                                                                "exit_code": 1 if bad else 0}))
        results[pk["job"]] = {"status": "failed" if bad else "ok", "attempts": 1}
    (run / "summary.json").write_text(json.dumps({"results": results}))
    return run


def _raise_constant(tok):
    raise ValueError(f"не строгий JSON: {tok}")


def _assert_strict_json(path):
    """Файл читается строгим разбором: json.loads с ошибкой на NaN / Infinity и, если есть node, JSON.parse (им читает
    tools/build_catalog.mjs)."""
    import shutil
    import subprocess
    json.loads(open(path, encoding="utf-8").read(), parse_constant=_raise_constant)
    node = shutil.which("node")
    if node:
        r = subprocess.run([node, "-e", "JSON.parse(require('fs').readFileSync(process.argv[1], 'utf8'))", str(path)],
                           capture_output=True, text=True, timeout=60)
        assert r.returncode == 0, r.stderr


def _merge_and_decide(tmp_path, run, jobs_path=None, extra=()):
    """merge --jobs по выходу прогона FIXTURE и su2_reline --medium (extra — его доп. аргументы); итог su2_reline читается
    строгим разбором (NaN и Infinity — ошибка)."""
    su2_dir = os.path.join(R.ROOT, "routes", "gtu", "platform", "su2")
    if su2_dir not in sys.path:
        sys.path.insert(0, su2_dir)
    import l3_line_medium as LM
    mo, ro = tmp_path / "merge_FIXTURE.json", tmp_path / "reline_FIXTURE.json"
    rc_m = LM.main(["merge", "--in", str(run), "--jobs", str(jobs_path or R._p(R.MEDIUM_JOBS)),
                    "--expect", "r01_j131_c1,r14_j422_c2", "--out", str(mo)])
    merged = json.loads(mo.read_text())
    rc_r = R.main(["--medium", str(mo), "--out", str(ro)] + list(extra))
    return rc_m, merged, rc_r, json.loads(ro.read_text(encoding="utf-8"), parse_constant=_raise_constant)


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
    разрешившаяся точка (unresolved), а не merge_invalid обоих колёс: p113 (не важна: p114 здорова, запас по p114) —
    confirmed; p114 (важна: последняя здоровая — p113, запас по ней < 10 %, между ней и сорванной p115 — p114) —
    incomplete со списком unresolved [p114] (повтор того же задания даст тот же NaN), recompute пуст; r14 решается в обоих
    случаях. Итог su2_reline — строгий JSON: NaN расхода записан null с пометкой non_finite (раньше — токен NaN, который
    JSON.parse не читает). Точка с вердиктом error (сбой записи) — merge_invalid только у r01, код 1 (FIXTURE)."""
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
        assert lb in md["merge_point_level"] and lb in md["unresolved_medium"]
        assert got["medium_merge"]["validity"]["by_wheel"] == {} and rc_r == 0
        pt = next(p for p in got["wheels"]["r01_j131_c1"]["medium"]["points"] if p["label"] == lb)
        assert pt["m_wheel"] is None and pt["non_finite"]["m_wheel"]["value"] == "nan" and pt["state"] == "unresolved"
        _assert_strict_json(sub / "reline_FIXTURE.json")
        if want == "incomplete":
            assert md["recompute"] == [] and md["unresolved"] == ["p114"] and md["terminal"]
            assert md["sm_at_relined_medium"] < R.SM_MIN and md["sm_bounded_by"] == "p113"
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


def test_strict_json_dumps(tmp_path):
    """dumps — строгий JSON: NaN и ±Infinity в словаре и в списке -> null, ключ — в non_finite ближайшего словаря с исходным
    значением; json.loads с ошибкой на NaN читает; исходный документ не меняется (FIXTURE)."""
    nan, inf = float("nan"), float("inf")
    src = {"a": nan, "b": [1.0, inf], "c": {"d": -inf, "e": 2}, "f": [[nan]], "g": (3.0, nan)}
    text = R.dumps(src)
    (tmp_path / "strict_FIXTURE.json").write_text(text, encoding="utf-8")
    _assert_strict_json(tmp_path / "strict_FIXTURE.json")
    got = json.loads(text, parse_constant=_raise_constant)
    assert got["a"] is None and got["b"] == [1.0, None] and got["c"]["d"] is None and got["f"] == [[None]]
    assert got["g"] == [3.0, None]
    assert {k: v["value"] for k, v in got["non_finite"].items()} == {"a": "nan", "b[1]": "inf", "g[1]": "nan"}
    assert got["c"]["non_finite"] == {"d": {"value": "-inf", "why": R.NON_FINITE_WHY}}
    assert src["b"][1] == inf and "non_finite" not in src


def _verify_fail_line(labels):
    """Последняя строка _stdout.log при отказе проверки итога на машине (make_jobs_su2_medium_stall.command:
    SystemExit('; '.join(bad)), bad — «<метка>: no usable v3.2 point record»)."""
    return "; ".join(f"{lb}: no usable v3.2 point record" for lb in labels)


def test_real_merge_exclude_point_manual_path(doc, tmp_path, monkeypatch):
    """Ручной путь для точки с вердиктом error (MEDIUM_RULE exclude_point), цепочка merge -> su2_reline по настоящему файлу
    задач на выходе FIXTURE, как на машине: у r01 p113 вердикт error без расхода, проверка итога задачи отказала строкой
    «p113: no usable v3.2 point record», задача — код 1, статус failed. Без исключения — r01 merge_invalid, код 1; с
    --exclude-point r01_j131_c1:p113 — проблемы merge, объяснённые только p113 (запись, код и статус задачи), сняты
    (merge_excused), p113 не оценена (invalid, «исключена вручную»), r01 confirmed (запас по p114), код 0; исключена p114
    (важна для решения) — incomplete, recompute [p114] (повтор задачи); строка _stdout.log называет и другую причину —
    проблема задачи остаётся, merge_invalid, код 1 (FIXTURE)."""
    monkeypatch.chdir(tmp_path)
    jobs = R.load(R.MEDIUM_JOBS)
    job_of = {(x["stage"], x["label"]): x["job"] for x in jobs["input"]["points"]}

    def error_at(label):
        def patch(w, rec):
            if w == "r01_j131_c1" and rec["label"] == label:
                return dict(rec, verdict_v32="error", verdict_v33="error", m_wheel=None, m_frac_1d=None)
            return rec
        return patch
    cases = (("p113", [], "merge_invalid", 1), ("p113", ["r01_j131_c1:p113"], "confirmed", 0),
             ("p114", ["r01_j131_c1:p114"], "incomplete", 0))
    for lb, extra, want, rc in cases:
        sub = tmp_path / f"{lb}-{len(extra)}"
        sub.mkdir()
        job = job_of[("r01_j131_c1", lb)]
        run = _fixture_run(sub, doc, patch=error_at(lb), failed={job: _verify_fail_line([lb])})
        args = [x for e in extra for x in ("--exclude-point", e)]
        rc_m, merged, rc_r, got = _merge_and_decide(sub, run, extra=args)
        assert rc_m == 1 and any("без записи v3.2" in p and lb in p for p in merged["problems"])
        assert any(f"задача {job}: код 1" in p for p in merged["problems"])
        assert any(f"задача {job}: статус в итоге прогона 'failed'" in p for p in merged["problems"])
        assert got["medium_decisions"] == {"r01_j131_c1": want, "r14_j422_c2": "confirmed"}, (lb, extra)
        assert rc_r == rc, (lb, extra)
        if not extra:
            continue
        md = got["wheels"]["r01_j131_c1"]["medium_decision"]
        assert md["excluded_points"] == {lb: R.EXCLUDED_WHY} and md["invalid_medium"] == {lb: R.EXCLUDED_WHY}
        assert len(md["merge_excused"]) == 3 and got["medium_merge"]["excluded_points"] == {"r01_j131_c1": [lb]}
        assert "вердикт v3.2 'error' — нет записи v3.2" in md["exclude_basis"][lb]       # основание исключения
        assert got["medium_merge"]["validity"]["exclude_refused"] == {}
        v = got["medium_merge"]["validity"]
        assert v["by_wheel"] == {} and v["common"] == [] and lb in v["point_level"]["r01_j131_c1"]
        if want == "incomplete":
            assert md["recompute"] == [lb] and "повтор задачи" in md["recompute_how"][lb] and md["unresolved"] == []
    # строка отказа называет и другую причину — код и статус задачи не сняты: merge_invalid
    sub = tmp_path / "other-reason"
    sub.mkdir()
    job = job_of[("r01_j131_c1", "p113")]
    run = _fixture_run(sub, doc, patch=error_at("p113"),
                       failed={job: _verify_fail_line(["p113"]) + "; pack: mesh not medium: medium 1000"})
    rc_m, merged, rc_r, got = _merge_and_decide(sub, run, extra=["--exclude-point", "r01_j131_c1:p113"])
    assert got["medium_decisions"]["r01_j131_c1"] == "merge_invalid" and rc_r == 1
    by = got["medium_merge"]["validity"]["by_wheel"]["r01_j131_c1"]
    assert any(f"задача {job}: код 1" in x for x in by) and not any("без записи" in x for x in by)


def _collapsed_at(*labels):
    """patch для _fixture_run: точки r01 labels сорваны — reached_base, ṁ 1,6 % от 1D, π 2,49, как сорванная p115 coarse
    (FIXTURE)."""
    def patch(w, rec):
        if w == "r01_j131_c1" and rec["label"] in labels:
            m1d = rec["m_wheel"] / rec["m_frac_1d"]
            return dict(rec, verdict_v32="reached_base", verdict_v33="reached_base", m_wheel=0.016 * m1d, m_frac_1d=0.016,
                        pr_tt=2.49)
        return rec
    return patch


def _error_at(*labels):
    """patch для _fixture_run: у точек r01 labels вердикт error и расхода нет — сбой записи (FIXTURE)."""
    def patch(w, rec):
        if w == "r01_j131_c1" and rec["label"] in labels:
            return dict(rec, verdict_v32="error", verdict_v33="error", m_wheel=None, m_frac_1d=None)
        return rec
    return patch


def _missing_line(out_dir, labels):
    """Последняя строка _stdout.log, если папки точки нет: проверка итога на машине читает <пакет>/<метка>/l3_point.json
    и пишет «<метка>: <ошибка>» (make_jobs_su2_medium_stall.command; путь — FIXTURE)."""
    return "; ".join(f"{lb}: [Errno 2] No such file or directory: '/FIXTURE/gtu_out/{out_dir}/{lb}/l3_point.json'"
                     for lb in labels)


def test_exclude_point_refused_for_recorded_point(doc, tmp_path, monkeypatch, capsys):
    """--exclude-point снимает только точку, которую итог merge показывает без записи v3.2 (error), с ненулевым кодом или
    называет в проблеме колеса; иначе отказ — код 2, итог не пишется, решение не меняется молча (FIXTURE по настоящему
    файлу задач, merge без проблем): (a) p114 сорвана (запись reached_base, код 0) — без флага reline_cancelled (запас по
    p113 9,3 %), исключить её нельзя; (b) немонотонная линия (сорвана p113 между здоровыми) — без флага incomplete с
    non_monotone, исключить p113 нельзя; (c) метки p120 у r01 нет ни в итоге, ни в задании — отказ; (d) вместе с точкой
    без записи v3.2 (её исключить можно) — отказ целиком, а одна точка без записи — снимается."""
    monkeypatch.chdir(tmp_path)
    w = "r01_j131_c1"
    job_of = {(x["stage"], x["label"]): x["job"] for x in R.load(R.MEDIUM_JOBS)["input"]["points"]}
    cases = (("a", _collapsed_at("p114"), None, "reline_cancelled", [f"{w}:p114"], ["p114"]),
             ("b", _collapsed_at("p113"), None, "incomplete", [f"{w}:p113"], ["p113"]),
             ("c", None, None, "confirmed", [f"{w}:p120"], ["p120"]),
             ("d", lambda w_, r: _collapsed_at("p114")(w_, _error_at("p112")(w_, r)),
              {job_of[(w, "p112")]: _verify_fail_line(["p112"])}, "merge_invalid", [f"{w}:p112", f"{w}:p114"], ["p114"]))
    for name, patch, failed, want, excl, refused in cases:
        sub = tmp_path / name
        sub.mkdir()
        rc_m, merged, rc_r, got = _merge_and_decide(sub, _fixture_run(sub, doc, patch=patch, failed=failed))
        assert got["medium_decisions"][w] == want, name
        if name == "b":
            assert got["wheels"][w]["medium_decision"]["non_monotone"]
        capsys.readouterr()
        out = sub / "reline_excluded_FIXTURE.json"
        args = ["--medium", str(sub / "merge_FIXTURE.json"), "--out", str(out)]
        assert R.main(args + [x for e in excl for x in ("--exclude-point", e)]) == 2, name
        err = capsys.readouterr().err
        assert not out.exists() and "отказ" in err and all(f"{w}:{lb}" in err for lb in refused), (name, err)
        exw = {w: [e.split(":")[1] for e in excl]}
        assert sorted(R.medium_validity(merged, exw)["exclude_refused"][w]) == refused, name
        with pytest.raises(R.ExcludeRefused):
            R.build(merged, exw)
        if name == "d":            # p112 без записи v3.2 — снимается одна: основание — вердикт error
            v = R.medium_validity(merged, {w: ["p112"]})
            assert v["exclude_refused"] == {} and "нет записи v3.2" in v["exclude_basis"][w]["p112"]
            assert R.main(args + ["--exclude-point", f"{w}:p112"]) == 0 and out.exists()
            assert json.loads(out.read_text(encoding="utf-8"))["medium_decisions"][w] == "reline_cancelled"
    # ненулевой код точки — основание, даже при записи v3.2 (точка не снята молча: код и запись — в exclude_basis)
    sub = tmp_path / "exit-only"
    sub.mkdir()
    rc_m, merged, rc_r, got = _merge_and_decide(sub, _fixture_run(sub, doc, exits={(w, "p113"): 1}))
    assert rc_m == 1 and got["medium_decisions"][w] == "merge_invalid"
    v = R.medium_validity(merged, {w: ["p113"]})
    assert v["exclude_refused"] == {} and "ненулевой код точки 1" in v["exclude_basis"][w]["p113"]
    assert "названа проблемой merge" in v["exclude_basis"][w]["p113"]


def test_medium_coarse_edge_point_not_rated_on_committed_r01(doc):
    """Последняя здоровая coarse p114 на medium не оценена (остановлена сроком, не разрешилась при потолке итераций) или её
    нет на линии, p113 здорова, p115 сорвана (FIXTURE на настоящей coarse r01): сдвиг границы не виден —
    edge_shifted_one_step нет, edge_not_rated_at p114, и решение — по оценке снизу запаса по p113: при π medium выше на 1 %
    (10,5 % >= 10 %) — confirmed без досчёта, но не «сдвинулась» и не «линия coarse подтверждена»; при π как на coarse
    (9,3 %) — incomplete с p114 в recompute (срок) или в unresolved (потолок), а если p114 нет на линии — следующая
    рассчитанная p115 сорвана: reline_cancelled. Сорванная p114 — сдвиг на шаг (edge_shifted_one_step)."""
    w = "r01_j131_c1"
    healthy = ("p100", "p105", "p108", "p110", "p112", "p113")
    for pr_k, want in ((1.01, {"unfinished": "confirmed", "unresolved": "confirmed", None: "confirmed"}),
                       (1.0, {"unfinished": "incomplete", "unresolved": "incomplete", None: "reline_cancelled"})):
        p114 = _r01_line(doc, ("p114",), (), pr_k, 1.0)[0]
        for state, bad in (("unfinished", dict(p114, stopped_by_time=True)),
                           ("unresolved", dict(p114, verdict_v32="reached_base", verdict_v33="reached_base")),
                           (None, None)):
            d = _decide(doc, w, _r01_line(doc, healthy, ("p115",), pr_k, 1.0) + ([bad] if bad else []))
            ec = d["stall_edge_check"]
            assert d["decision"] == want[state] and ec["status"] == "ok", (pr_k, state, d["decision"])
            assert not d["edge_shifted_one_step"] and not ec["shifted_one_step"] and d["edge_not_rated_at"] == "p114"
            assert ec["coarse_last_healthy_on_medium"] == state and d["sm_bounded_by"] == "p113"
            assert "сдвинулась" not in d["why"] and "на шаг левее coarse" not in d["why"]
            assert "линия coarse подтверждена" not in d["why"] and "сдвига границы не видно" in ec["why"]
            if want[state] != "incomplete":
                assert "p114 на medium" in d["why"]
            if want[state] == "confirmed":
                assert d["sm_ok"] and round(d["sm_at_relined_medium"] * 100, 1) == 10.5 and "по оценке снизу" in d["why"]
            else:
                assert not d["sm_ok"] and round(d["sm_at_relined_medium"] * 100, 1) == 9.3
            if want[state] == "incomplete":
                assert (d["recompute"], d["unresolved"]) == ((["p114"], []) if state == "unfinished" else ([], ["p114"]))
            if want[state] == "reline_cancelled":
                assert "p115 сорвана" in d["why"] and "нет на линии medium" in d["why"]
    d = _decide(doc, w, _r01_line(doc, healthy, ("p114", "p115"), 1.01, 1.0))
    assert d["edge_shifted_one_step"] and d["edge_not_rated_at"] is None and d["decision"] == "confirmed"


def test_real_merge_exclude_point_exit_codes_and_missing_points(doc, tmp_path, monkeypatch):
    """Проблемы merge, которые --exclude-point снимает (_excusable), на выходе прогона FIXTURE по настоящему файлу задач,
    как на машине (l3_line.cmd_pack пишет код каждой точки, проверка итога задачи пишет «<метка>: <ошибка>»):
    (A) у p113 вердикт error и код точки 1 — снято: без записи v3.2, ненулевые коды, код и статус задачи — confirmed, код 0;
    (B) папки p114 нет, код точки 1 — снято: записано точек 1 из 2, ненулевые коды, нет точек, код и статус задачи —
    incomplete, recompute [p114] (повтор задачи), код 0;
    (C) папок p108 и p114 нет (оба в пакете m3), исключена только p114 — не снято ничего из пакета m3 (записано 0 из 2,
    коды {p108, p114}, нет точек [p108, p114], задача) — merge_invalid, код 1;
    (D) исключена p113 (error, код 1), а у p112 запись есть и код точки 1 (задача m1 код 0) — снято всё по p113, остаётся
    одна проблема «ненулевые коды {p112: 1}» — merge_invalid, код 1."""
    monkeypatch.chdir(tmp_path)
    w = "r01_j131_c1"
    jobs = R.load(R.MEDIUM_JOBS)
    pk_of = {lb: pk for pk in jobs["packs"] if pk["stage"] == w for lb in pk["labels"]}

    def run(name, **kw):
        sub = tmp_path / name
        sub.mkdir()
        return sub, _fixture_run(sub, doc, **kw)
    sub, r = run("A", patch=_error_at("p113"), exits={(w, "p113"): 1},
                 failed={pk_of["p113"]["job"]: _verify_fail_line(["p113"])})
    rc_m, merged, rc_r, got = _merge_and_decide(sub, r, extra=["--exclude-point", f"{w}:p113"])
    assert any(p.endswith("ненулевые коды точек {'p113': 1}") for p in merged["problems"]), merged["problems"]
    md = got["wheels"][w]["medium_decision"]
    assert got["medium_decisions"] == {w: "confirmed", "r14_j422_c2": "confirmed"} and rc_r == 0
    assert len(md["merge_excused"]) == 4 and any("ненулевые коды" in x for x in md["merge_excused"])
    assert "ненулевой код точки 1" in md["exclude_basis"]["p113"] and "нет записи v3.2" in md["exclude_basis"]["p113"]

    sub, r = run("B", exits={(w, "p114"): 1}, missing={(w, "p114")},
                 failed={pk_of["p114"]["job"]: _missing_line(pk_of["p114"]["out_dir"], ["p114"])})
    rc_m, merged, rc_r, got = _merge_and_decide(sub, r, extra=["--exclude-point", f"{w}:p114"])
    want = ("записано точек 1 из 2", "ненулевые коды точек {'p114': 1}", "нет точек ['p114']",
            f"задача {pk_of['p114']['job']}: код 1", f"задача {pk_of['p114']['job']}: статус в итоге прогона 'failed'")
    assert all(any(x in p for p in merged["problems"]) for x in want), merged["problems"]
    md, v = got["wheels"][w]["medium_decision"], got["medium_merge"]["validity"]
    assert got["medium_decisions"][w] == "incomplete" and rc_r == 0 and v["by_wheel"] == {}
    assert all(any(x in e for e in md["merge_excused"]) for x in want) and len(md["merge_excused"]) == 5
    assert md["recompute"] == ["p114"] and "повтор задачи" in md["recompute_how"]["p114"]
    assert md["edge_not_rated_at"] == "p114" and not md["edge_shifted_one_step"]
    assert "ненулевой код точки 1" in md["exclude_basis"]["p114"] and "нет точек ['p114']" in md["exclude_basis"]["p114"]

    sub, r = run("C", exits={(w, "p108"): 1, (w, "p114"): 1}, missing={(w, "p108"), (w, "p114")},
                 failed={pk_of["p114"]["job"]: _missing_line(pk_of["p114"]["out_dir"], ["p108", "p114"])})
    rc_m, merged, rc_r, got = _merge_and_decide(sub, r, extra=["--exclude-point", f"{w}:p114"])
    v = got["medium_merge"]["validity"]
    assert got["medium_decisions"][w] == "merge_invalid" and rc_r == 1 and v["exclude_refused"] == {}
    want = ("записано точек 0 из 2", "ненулевые коды точек {'p108': 1, 'p114': 1}", "нет точек ['p108', 'p114']",
            f"задача {pk_of['p114']['job']}: код 1", f"задача {pk_of['p114']['job']}: статус в итоге прогона 'failed'")
    assert all(any(x in p for p in v["by_wheel"][w]) for x in want), v["by_wheel"][w]
    assert v["excused"].get(w, []) == []

    sub, r = run("D", patch=_error_at("p113"), exits={(w, "p113"): 1, (w, "p112"): 1},
                 failed={pk_of["p113"]["job"]: _verify_fail_line(["p113"])})
    rc_m, merged, rc_r, got = _merge_and_decide(sub, r, extra=["--exclude-point", f"{w}:p113"])
    v = got["medium_merge"]["validity"]
    assert got["medium_decisions"][w] == "merge_invalid" and rc_r == 1
    assert len(v["by_wheel"][w]) == 1 and v["by_wheel"][w][0].endswith("ненулевые коды точек {'p112': 1}")
    assert pk_of["p112"]["out_dir"] in v["by_wheel"][w][0] and len(v["excused"][w]) == 4


def test_exclude_basis_written_fewer_without_jobs_file(doc):
    """merge без --jobs (нет «нет точек»): пакет записал 1 из 2 — проблема называет только пакет; точка, которой не хватает
    (p114, по pfracs пакета), — основание для исключения, проблема снимается (не хватает только исключённой); записанная
    p108 (код 0) — отказ (настоящий l3_line_medium.merge_stage, FIXTURE)."""
    su2_dir = os.path.join(R.ROOT, "routes", "gtu", "platform", "su2")
    sys.path.insert(0, su2_dir)
    import l3_line_medium as LM
    w, r = "r01_j131_c1", doc["wheels"]["r01_j131_c1"]
    pk = {"dir": "FIXTURE/r01_j131_c1_m3", "job": "FIXTURE-m3", "mesh_md5": "FIXTURE", "mesh_nodes": 700000,
          "mesh_level": "medium", "pfracs": [1.08, 1.14], "exits": {"p108": 0}, "points_written": 1}
    probs, wd = LM.merge_stage(w, [pk], [_rec(w, r, "p108", 1.08, 1.03, 4.27)], L3.load_stage(R._p(R.CASES), w),
                               None, None, None, iter_cap=15000)
    assert probs == [f"{w}: пакет FIXTURE/r01_j131_c1_m3: записано точек 1 из 2"]
    merged = {"passed": False, "problems": probs, "missing": [], "expected": [w], "wheels": {w: wd}}
    ok, bad = R.exclude_basis(merged, {w: ["p114", "p108"]})
    assert list(ok[w]) == ["p114"] and "записано точек 1 из 2" in ok[w]["p114"] and list(bad[w]) == ["p108"]
    v = R.medium_validity(merged, {w: ["p114"]})
    assert v["by_wheel"] == {} and len(v["excused"][w]) == 1 and v["exclude_refused"] == {}


def test_point_absent_from_merge_excluded_is_placeholder(doc):
    """Исключённая точка, которой нет в итоге merge (не записана), добавляется без записи (invalid): граница не проходит
    через неё — p114 нет, p115 сорвана, запас по p113 < 10 %: incomplete с recompute [p114], а не reline_cancelled (FIXTURE)."""
    w, r = "r01_j131_c1", doc["wheels"]["r01_j131_c1"]
    recs = _r01_line(doc, ("p100", "p105", "p108", "p110", "p112", "p113"), ("p115",), 1.0, 1.0)
    pts = R.medium_points({"points": recs}, {"p114": 1.14})
    assert [p["label"] for p in pts][-1] == "p114" and pts[-1]["excluded"].startswith(R.EXCLUDED_WHY)
    d = R.medium_compare(r, R.analyze_wheel(_st_of(r), pts, iter_cap=15000))
    assert d["decision"] == "incomplete" and d["recompute"] == ["p114"]
    d = R.medium_compare(r, R.analyze_wheel(_st_of(r), R.medium_points({"points": recs}), iter_cap=15000))
    assert d["decision"] == "reline_cancelled"          # без исключения p114 просто нет: следующая рассчитанная — p115


def test_medium_rc1_when_required_wheel_has_no_decision(doc, tmp_path):
    """В итоге merge только справочное r14 (ожидалось только оно, merge пройден): решения по обязательному r01 нет — код 1,
    хотя merge_invalid ни у кого нет (FIXTURE)."""
    pts = [{"label": p["label"], "pfrac": p["pfrac"], "p_out_Pa": p["p_out_Pa"], "m_wheel": p["m_wheel"] * 1.005,
            "pr_tt": p["pr_tt"], "eta_tt": p["eta_tt"], "verdict_v32": p["verdicts"]["v3.2"],
            "verdict_v33": p["verdicts"]["v3.2"], "iters_total": 15000, "stopped_by_time": False, "iter_cap_hit": True,
            "mesh_level": "medium"} for p in doc["wheels"]["r14_j422_c2"]["points"]]
    m = {"about": "FIXTURE", "passed": True, "problems": [], "missing": [], "expected": ["r14_j422_c2"],
         "wheels": {"r14_j422_c2": {"points": pts, "mesh_nodes": 400000}}}
    src, out = tmp_path / "merge_r14_only_FIXTURE.json", tmp_path / "reline_r14_only_FIXTURE.json"
    src.write_text(json.dumps(m), encoding="utf-8")
    assert R.main(["--medium", str(src), "--out", str(out)]) == 1
    got = json.load(open(out, encoding="utf-8"))
    assert list(got["medium_decisions"]) == ["r14_j422_c2"] and got["medium_decisions"]["r14_j422_c2"] != "merge_invalid"


def test_lost_job_maps_to_stage_through_jobs_file(doc, tmp_path):
    """«нет пакета <задача>/…» относится к колесу по файлу задач, с которым шёл merge (pinned.jobs, input.points), а не по
    имени: у задач FIXTURE имена не в форме su2-medstall-rNN-mK, по имени колесо не найти — потеря задачи r14 всё равно
    снимает только r14, r01 решается (FIXTURE)."""
    jf = tmp_path / "jobs_names_FIXTURE.json"
    jf.write_text(json.dumps({"input": {"points": [
        {"stage": "r01_j131_c1", "label": "p100", "pfrac": 1.0, "job": "FIXTURE-alpha", "out_dir": "r01_j131_c1_m1"},
        {"stage": "r14_j422_c2", "label": "p100", "pfrac": 1.0, "job": "FIXTURE-beta", "out_dir": "r14_j422_c2_m2"}]}}))
    assert R._stage_of_job("FIXTURE-beta", {}) is None                     # по имени не найти
    m = _merge_fixture(doc, passed=False, problems=["нет пакета FIXTURE-beta/r14_j422_c2_m2 (задача не собрана или папка "
                                                     "не там)"], missing=["r14_j422_c2"],
                       expected=["r01_j131_c1", "r14_j422_c2"])
    m["pinned"] = {"jobs": str(jf)}
    v = R.medium_validity(m)
    assert v["common"] == [] and list(v["by_wheel"]) == ["r14_j422_c2"]
    assert any("FIXTURE-beta" in x for x in v["by_wheel"]["r14_j422_c2"])
    got = R.build(m)
    assert got["medium_decisions"] == {"r01_j131_c1": "confirmed", "r14_j422_c2": "merge_invalid"}
