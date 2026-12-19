"""Температура выхлопа одновальных решений gtu_family после штрафа частоты (family_rpm_egt.py).

Запуск из корня репозитория: python3 -m pytest -q routes/gtu/validation/test_family_rpm_egt.py
"""
import json
import math
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import family_rpm_egt as R  # noqa: E402

F = R.F
RES = os.path.join(HERE, "family_rpm_egt.json")
PR, G = 6.0, 20.0           # точка сетки и расход - придуманные (FIXTURE), как в test_gtu_family.py


def _slot(rpm0):
    return dict(model="FIXTURE", variant="генератор", P_kW=5000.0 * 0.957, P_shaft_kW=5000.0, G_air=G, EGT0=520.0, eta0=27.0,
                rpm0=rpm0, pkg=(10.0, 3.0, 3.0), eta_gen=0.957)


def _p():
    return dict(arch="1В-1Ц", cool="U", PR=PR, T41=950, w=250.0, eta=28.0, EGT=500.0)


@pytest.mark.parametrize("k, branch", [(1.10, "прямо"), (1.414 * 1.10, "двусторонний вход колеса"), (0.90, "прямо")])
def test_penalty_matches_best_for(k, branch):
    """штраф, записанный здесь заново, совпадает с gtu_family.best_for (ветка, k, КПД после штрафа)"""
    n = F.E.comp_stage(F.E.T0, F.E.P0, PR, G, "ti")["rpm"]
    s, p = _slot(n * k), _p()
    b, kk, eta1 = R.penalty(s, p, "1В-1Ц")
    r = F.best_for(s, [p], "1В-1Ц", "U", 0.0)
    assert b == branch == r["rpm_fit"] and kk == pytest.approx(k, rel=1e-12) and round(kk, 2) == r["rpm_k"]
    assert round(eta1, 1) == r["eta"] < 28.0


@pytest.mark.parametrize("k", [1.17, 0.80, 1.65])
def test_penalty_gap_outside_branches(k):
    """между ветками (1,14 < k < 0,84·1,414) и вне их решения нет - как у best_for"""
    n = F.E.comp_stage(F.E.T0, F.E.P0, PR, G, "ti")["rpm"]
    s, p = _slot(n * k), _p()
    assert R.penalty(s, p, "1В-1Ц")[0] is None and R.penalty(s, p, "1В-1Ц")[2] is None
    assert F.best_for(s, [p], "1В-1Ц", "U", 0.0) is None


def test_balance_zero_without_penalty_and_matches_cp():
    """без штрафа выхлоп не меняется; со штрафом прирост температуры = добавочная теплота / (выхлоп · cp), cp - разностью
    энтальпий FastGas около средней температуры (вторая запись)"""
    T, dq = R.egt_balance(5000.0, 28.0, 28.0, 500.0, 20.0, 1.0, 0.015)
    assert T == pytest.approx(500.0, abs=1e-6) and dq == 0.0
    T1, dq1 = R.egt_balance(5000.0, 28.0, 27.0, 500.0, 20.0, 1.0, 0.015)
    assert dq1 == pytest.approx(5000.0 * (100 / 27 - 100 / 28))
    E = R.FS._E()
    b = E.bfrac(0.015 / 0.985)
    Tm = (500.0 + T1) / 2 + 273.15
    cp = (E.h(Tm + 1, b) - E.h(Tm - 1, b)) / 2
    assert T1 - 500.0 == pytest.approx(dq1 * 1e3 / (20.0 * cp), rel=0.01)


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_results_file():
    d = json.load(open(RES, encoding="utf-8"))
    rows, s = d["rows"], d["summary"]
    assert s["file_check_all"] and s["penalty_check_all"] and len(rows) >= 50
    for r in rows:
        assert all(r["file_check"].values()) and r["penalty_check"]
        assert r["dT_after_K"] == pytest.approx(r["EGT_after_C"] - r["EGT_grid_C"])
        assert r["fuel_extra_pct"] == pytest.approx((r["eta_grid_pct"] / r["eta_after_pct"] - 1) * 100)
        assert r["dT_after_K"] >= 0 and (r["dT_after_K"] > 0) == (r["penalty_pp"] > 0)
        if r["dT_limit_K"] is not None:
            assert r["ok_after"] == (r["dEGT_after_K"] <= r["dT_limit_K"] + 1e-9)
            assert r["ok_before"] == (r["dEGT_grid_K"] <= r["dT_limit_K"] + 1e-9)
            assert r["ok_before"]                      # отбор gtu_family шёл по точке до штрафа - до штрафа допуск выполнен
        if "cycle" in r:                               # вторая запись: штраф как потеря КПД компрессора в цикле
            assert abs(r["cycle"]["d_vs_balance_K"]) < 5.0
            assert r["cycle"]["eff_pct"] == pytest.approx(r["eta_after_pct"], abs=1e-3)
    n1 = {k: sum(1 for r in rows if r["scenario"] == k) for k in R.SCEN}
    again = json.loads(json.dumps(R.summarize(rows, n1), default=float))
    assert again == s
    assert s["all_scenarios_with_limit"]["n_exceed_after"] == sum(len(s[k]["exceed"]) for k in R.SCEN)
