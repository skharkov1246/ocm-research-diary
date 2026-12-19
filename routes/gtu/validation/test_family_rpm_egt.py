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


_JOBS = {}


def _jobs():
    """задания и строки итога: настоящие слоты пакетов (gtu_family.slots по fleet/*.json) и решения gtu_family_results.json"""
    if not _JOBS:
        import glob
        fam = json.load(open(R.FAM, encoding="utf-8"))
        slots = F.slots(sorted(glob.glob(os.path.join(R.GTU, "fleet", "*.json"))))
        _JOBS["jobs"] = R.jobs(fam, slots)
        _JOBS["rows"] = json.load(open(RES, encoding="utf-8"))["rows"]
    return _JOBS["jobs"], _JOBS["rows"]


def _job(model, scen):
    js, rows = _jobs()
    hit = [(j, r) for j, r in zip(js, rows) if j[1]["model"] == model and j[2] == scen]
    assert len(hit) == 1
    return hit[0]


def _same(fresh, stored, path=""):
    """свежий счёт против строки файла: числа - до 1e-9 (относительно), остальное - равенство"""
    if isinstance(stored, dict):
        assert set(fresh) == set(stored), path
        for k in stored:
            _same(fresh[k], stored[k], f"{path}/{k}")
    elif isinstance(stored, float):
        assert fresh == pytest.approx(stored, rel=1e-9, abs=1e-9), path
    else:
        assert fresh == stored, path


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_jobs_match_rows():
    """задания jobs() из gtu_family_results.json - те же 55 одновальных решений и в том же порядке, что строки итога"""
    js, rows = _jobs()
    assert len(js) == len(rows) >= 50
    assert [(j[1]["model"], j[1]["variant"], j[2]) for j in js] == [(r["model"], r["variant"], r["scenario"]) for r in rows]
    assert all(j[3]["arch"].startswith("1В") for j in js)


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
@pytest.mark.parametrize("model, scen", [("Mars 100", "базовый"),            # прямой вход, паспортный КПД генератора 0,957
                                         ("SGT-100 (5.4 MW)", "строгий")])   # двусторонний вход колеса
def test_one_fresh_matches_row_on_shaft_basis(model, scen):
    """one() на настоящем слоте пересчитывается заново и совпадает со строкой итога; баланс энергии - на мощности НА ВАЛУ:
    ΔQ = (P_клеммы / КПД генератора)·(1/η_после - 1/η_до) - вторая запись через паспортную мощность на клеммах и КПД
    генератора слота (подстановка мощности на клеммах вместо мощности на валу даёт ΔQ на 4 % ниже)"""
    job, row = _job(model, scen)
    slot = job[0]
    out = json.loads(json.dumps(R.one(job), default=float))
    _same(out, row)
    assert slot["eta_gen"] < 0.97 and slot["P_shaft_kW"] == pytest.approx(slot["P_kW"] / slot["eta_gen"], rel=1e-4)
    dq = slot["P_kW"] / slot["eta_gen"] * (100.0 / out["eta_after_pct"] - 100.0 / out["eta_grid_pct"])
    assert out["dQ_kW"] == pytest.approx(dq, rel=2e-4)
    r0 = R.cyc(job[3])
    T, _ = R.egt_balance(slot["P_kW"] / slot["eta_gen"], out["eta_grid_pct"], out["eta_after_pct"], out["EGT_grid_C"],
                         out["G_air_kg_s"], r0["W_exh"], r0["Wf"])
    assert out["EGT_after_C"] == pytest.approx(T, abs=0.02)
    assert out["G_air_kg_s"] == pytest.approx(job[3]["G"], abs=0.05)          # расход воздуха - как у gtu_family (поле G)


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_egt_cycle_fresh_taurus60():
    """второй способ (штраф как потеря КПД компрессора в цикле) на решении Taurus 60 (строгий сценарий) пересчитывается заново
    и совпадает со строкой итога; найденная точка цикла даёт ту же удельную работу и КПД после штрафа"""
    job, row = _job("Taurus 60", "строгий")
    c = job[3]
    w = R.cyc(c)["sp_work_kJkg"]
    cc = R.egt_cycle(c, w, row["eta_after_pct"])
    for k in ("eta_pc", "d_eta_pc", "T41_C", "EGT_C", "eff_pct", "sp_work_kJkg"):
        assert cc[k] == pytest.approx(row["cycle"][k], rel=1e-9, abs=1e-9), k
    r = R.cyc(c, cc["eta_pc"], cc["T41_C"])
    assert r["sp_work_kJkg"] == pytest.approx(w, abs=0.05) and r["eff"] * 100 == pytest.approx(row["eta_after_pct"], abs=1e-3)
    assert cc["d_eta_pc"] < 0 and cc["T41_C"] > c["T41"]


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_results_file_dq_on_shaft_power():
    """все строки файла: добавочная теплота посчитана от мощности на валу слота, а не на клеммах (вторая запись - P_клеммы /
    КПД генератора слота)"""
    js, rows = _jobs()
    for j, r in zip(js, rows):
        s = j[0]
        dq = s["P_kW"] / s["eta_gen"] * (100.0 / r["eta_after_pct"] - 100.0 / r["eta_grid_pct"])
        assert r["dQ_kW"] == pytest.approx(dq, rel=2e-4, abs=1e-6), (r["model"], r["scenario"])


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
