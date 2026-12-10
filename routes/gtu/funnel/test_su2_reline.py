"""Тесты перепривязки рабочей точки колёс L3 к линии SU2 (su2_reline.py) без AWS и без решателя: расход колеса — как
l3_line.point_record (каналы x стороны), классы точек (здоровая, не установилась, сорвана), интерполяция при π 1D без
экстраполяции, оценка снизу запаса по срыву по формуле l3_line.line_summary, флаг design_pr_reached, вердикты колёс, решение
по итогу сетки medium (MEDIUM_RULE) и путь --medium; на настоящих файлах ветки — числа пробы 6fe6 и плотной сетки 2942,
которые перепривязка должна воспроизвести, и совпадение записанного su2_reline_KV-3.json с пересчётом.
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


def _pt(label, pf, m, pr, eta, v32="established", v33=None, run="FIXTURE"):
    return {"label": label, "pfrac": pf, "p_out_Pa": pf * 300000.0, "run": run, "m_wheel": m, "pr_tt": pr,
            "eta_tt": eta, "verdicts": {R.GATE_VERSION: v32, R.ALONG_VERSION: v33}}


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
    assert R.classify(_pt("p1", 1.0, None, 3.0, 0.8), m1d) == "collapsed"


def test_interp_at_pr_linear_and_no_extrapolation():
    h = [p for p in _line_fixture() if p["label"] != "p115"]
    r = R.interp_at_pr(4.0, h)                    # между p100 (3,9) и p105 (4,2): t = 1/3
    assert r["between"] == ["p100", "p105"] and r["t"] == pytest.approx(1 / 3)
    assert r["m_wheel"] == pytest.approx(20.8 - 0.4 / 3)
    assert r["eta_tt"] == pytest.approx(0.83 + 0.02 / 3)
    assert r["pfrac"] == pytest.approx(1.0 + 0.05 / 3)
    assert "оценка" in r["basis"] and "интерполяция" in r["basis"]
    assert R.interp_at_pr(4.5, h) is None and R.interp_at_pr(3.5, h) is None     # вне ветви — нет


def test_surge_lb_formula_of_l3_line():
    """(π_ls/ṁ_ls)/(π_d/ṁ_d) − 1 (FIXTURE): 4,4/19,9 к 4,0/20 − 1."""
    v = R.surge_lb({"pr_tt": 4.4, "m_wheel": 19.9}, 4.0, 20.0)
    assert v == pytest.approx((4.4 / 19.9) / (4.0 / 20.0) - 1.0, rel=1e-12)
    assert v == pytest.approx(0.105527638, rel=1e-8)
    assert R.surge_lb({"pr_tt": 4.4, "m_wheel": 0.0}, 4.0, 20.0) is None
    assert R.surge_lb({"pr_tt": None, "m_wheel": 19.9}, 4.0, 20.0) is None


def test_analyze_wheel_reached():
    r = R.analyze_wheel(_st(), copy.deepcopy(_line_fixture()))
    assert r["counts"] == {"healthy": 4, "not_healthy": 0, "collapsed": 1}
    assert r["last_healthy"]["label"] == "p110" and r["first_collapsed"]["label"] == "p115"
    assert r["stall_edge"]["pfrac"] == [1.1, 1.15] and r["healthy_below_collapse"]
    assert r["design_pr_reached"] and r["healthy_pr_max"] == 4.4
    assert r["relined"]["m_wheel"] == pytest.approx(20.8 - 0.4 / 3)
    assert r["relined"]["dev_from_1d_pct"] == pytest.approx(((20.8 - 0.4 / 3) / 20.0 - 1) * 100)
    sm = r["surge_margin_lower_bound"]
    assert sm["at_1d_design"] == pytest.approx((4.4 / 19.9) / (4.0 / 20.0) - 1.0)
    assert sm["at_relined"] == pytest.approx((4.4 / 19.9) / (4.0 / (20.8 - 0.4 / 3)) - 1.0)
    assert r["last_success"] == {R.GATE_VERSION: "p090", R.ALONG_VERSION: "p105"}
    v = R.verdict_text("FIXTURE_w", r)
    assert v["verdict"] == "reline" and "medium" in v["proposal"] and v["applied"]


def test_analyze_wheel_not_reached():
    """π 1D выше наибольшей π здоровой ветви — перепривязки нет, запас у точки 1D меньше нуля, вердикт — исключить."""
    r = R.analyze_wheel(_st(pr=4.5), copy.deepcopy(_line_fixture()))
    assert not r["design_pr_reached"] and r["relined"] is None
    assert r["surge_margin_lower_bound"]["at_relined"] is None
    assert r["surge_margin_lower_bound"]["at_1d_design"] < 0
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


def _medium(coarse, dm=0.0, pr_max=4.4, ls_pf=1.1):
    m = {"design_pr_reached": pr_max >= coarse["design_1d"]["pr_tt"], "healthy_pr_max": pr_max,
         "last_healthy": {"pfrac": ls_pf}, "surge_margin_lower_bound": {"at_relined": 0.1},
         "relined": dict(coarse["relined"], m_wheel=coarse["relined"]["m_wheel"] * (1 + dm))
         if pr_max >= coarse["design_1d"]["pr_tt"] else None}
    return m


def test_medium_compare_decisions():
    c = R.analyze_wheel(_st(), copy.deepcopy(_line_fixture()))
    assert R.medium_compare(c, _medium(c, dm=0.005))["decision"] == "confirmed"
    assert R.medium_compare(c, _medium(c, dm=-0.0099))["decision"] == "confirmed"        # в пределах допуска 1 %
    assert R.medium_compare(c, _medium(c, dm=-0.0101))["decision"] == "reline_to_medium"
    assert R.medium_compare(c, _medium(c, dm=0.02))["decision"] == "reline_to_medium"
    assert R.medium_compare(c, _medium(c, pr_max=3.95))["decision"] == "reline_cancelled"
    assert R.medium_compare(c, _medium(c, ls_pf=1.0))["decision"] == "reline_cancelled"  # точка за границей срыва
    assert R.medium_compare({"relined": None}, _medium(c))["decision"] == "not_comparable"
    assert R.medium_compare(c, _medium(c, dm=0.02), {"flow_tol": 0.05})["decision"] == "confirmed"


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
    assert sm["at_1d_design"] == pytest.approx((4.446 / (1.33048 * 18)) / (4.12012 / 23.916) - 1, abs=5e-4)
    assert sm["at_relined"] > sm["at_1d_design"] > 0


def test_r25_not_reached(doc):
    r = doc["wheels"]["r25_j1018_c1"]
    assert not r["design_pr_reached"] and r["relined"] is None and r["verdict"] == "design_pr_not_reached"
    assert r["last_healthy"]["label"] == "p102" and r["first_collapsed"]["label"] == "p104"
    assert r["healthy_pr_max"] < 4.74129
    assert r["surge_margin_lower_bound"]["at_1d_design"] == pytest.approx(
        (4.391 / (0.8012 * 14)) / (4.74129 / 11.4415) - 1, abs=5e-4)


def test_r14_reference(doc):
    r = doc["wheels"]["r14_j422_c2"]
    assert r["verdict"] == "control_ok" and r["design_pr_reached"] and abs(r["relined"]["dev_from_1d_pct"]) < 0.1


def test_collapse_threshold_does_not_matter_on_real_points(doc):
    for w, r in doc["wheels"].items():
        st = {"args": {"m": r["design_1d"]["m_kg_s"], "pr": r["design_1d"]["pr_tt"]}, "meanline": {"PRs": r["design_1d"]["pr_tt"]}}
        for f in (0.3, 0.9):
            again = R.analyze_wheel(st, copy.deepcopy(r["points"]), collapse_frac=f)
            assert [p["state"] for p in again["points"]] == [p["state"] for p in r["points"]], (w, f)


def test_medium_path_end_to_end(tmp_path):
    """Итог merge FIXTURE (точки r01 на medium = coarse с ṁ x 1,005): решение confirmed и запись в отдельный файл."""
    d = R.build()
    pts = []
    for p in d["wheels"]["r01_j131_c1"]["points"]:
        pts.append({"label": p["label"], "pfrac": p["pfrac"], "p_out_Pa": p["p_out_Pa"], "m_wheel": p["m_wheel"] * 1.005,
                    "pr_tt": p["pr_tt"], "eta_tt": p["eta_tt"], "verdict_v32": p["verdicts"]["v3.2"],
                    "verdict_v33": p["verdicts"]["v3.3"] or p["verdicts"]["v3.2"]})
    merge = {"about": "FIXTURE", "wheels": {"r01_j131_c1": {"points": pts}}}
    src, out = tmp_path / "merge_FIXTURE.json", tmp_path / "reline_medium_FIXTURE.json"
    src.write_text(json.dumps(merge), encoding="utf-8")
    assert R.main(["--medium", str(src), "--out", str(out)]) == 0
    got = json.load(open(out, encoding="utf-8"))["wheels"]["r01_j131_c1"]
    assert got["medium_decision"]["decision"] == "confirmed"
    assert got["medium_decision"]["flow_change"] == pytest.approx(0.005, abs=1e-9)
    with pytest.raises(SystemExit):
        R.main(["--medium", str(src)])            # без --out не перезаписывает итог coarse
