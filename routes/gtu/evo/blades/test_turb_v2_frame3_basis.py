#!/usr/bin/env python3
"""Проверки turb_v2_frame3_basis.py (pytest): самопроверка на точке frame3, два пути без поправок, топливо Cantera, правило лидера,
литой лидер, оговорка печати, согласие записанного turb_v2_frame3_basis_KV-3.json с расчётом.

  python3 -m pytest -q test_turb_v2_frame3_basis.py      # ≈ 15 с; Cantera — два вызова (пропуск, если нет)
Выдуманные строки правила лидера помечены FIXTURE."""
import json
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import turb_v2_frame3_basis as FB   # noqa: E402
import turb_v2 as T2                # noqa: E402


@pytest.fixture(scope="module")
def K():
    return FB.frame3_basis()


@pytest.fixture(scope="module")
def res():
    return json.load(open(FB.OUT, encoding="utf-8"))


@pytest.fixture(scope="module")
def verdicts():
    out = {}
    for p, path in FB.VERDICTS.items():
        d = json.load(open(path, encoding="utf-8"))
        out[p] = (d, {e["id"]: e for e in d["elites"]})
    return out


def test_selfcheck_frame3_point(K):
    """точка frame3 тем же учётом воспроизводится в пределах 0,05 п. п. (вал и клеммы), мощности — в пределах 0,1 %"""
    sc = FB.selfcheck(K)
    assert sc["passed"]
    assert abs(sc["d_eff_shaft_pp"]) <= FB.TOL_PP and abs(sc["d_eff_el_pp"]) <= FB.TOL_PP
    assert abs(sc["d_P_t_pct"]) < 0.1 and abs(sc["d_P_c_pct"]) < 0.01
    # постоянные — из файла frame3, а не из памяти
    assert (K["G"], K["x_leak"], K["eta_m"]) == (25.55, 0.015, 0.99)
    assert abs(K["eta_gen"] * K["eta_gb"] - K["eff_el"] / K["eff_shaft"]) < 1e-5


def test_selfcheck_catches_wrong_accounting(K):
    """без сжатия утечек или без η_m самопроверка не проходит — проверка не пустая"""
    bad = dict(K, G=K["G"] * (1 - K["x_leak"]))
    assert not FB.selfcheck(bad)["passed"]
    bad = dict(K, eta_m=1.0)
    assert not FB.selfcheck(bad)["passed"]


@pytest.mark.parametrize("profile", ["simple", "full"])
def test_nocorr_two_ways(K, verdicts, profile):
    """без поправок приёмов: таблицы свойств (w_of_eta от η_eq) и алгебра из записанного eff_cycle дают одно число; мост сходится"""
    d, E = verdicts[profile]
    for eid in d["verdict"]["chosen"][:4]:
        row = FB.variant(E[eid], K, cantera=False, reeval=False)
        assert row["profile"] == profile
        assert abs(row["check_nocorr_two_ways_pp"]) < 1e-6
        assert abs(row["eff_cycle_recalc"] - row["eff_cycle_file"]) < 1e-9
        b = row["bridge"]
        assert abs(b[0]["eff_pct"] + sum(x["d_pp"] for x in b[1:]) - row["eff_el"] * 100) < 1e-9


@pytest.mark.parametrize("profile,eid", [("simple", "turb2-0700"), ("full", "turb2full-0655")])
def test_cantera_fuel(K, verdicts, profile, eid):
    """топливо элиты с воздухом охлаждения — тем же gtu_cycle (Cantera): воздух ротора топлива не получает ни там, ни там"""
    pytest.importorskip("cantera")
    d, E = verdicts[profile]
    m = E[eid]["meta"]
    xl = K["x_leak"]
    wf = FB.cantera_fuel(m["x_ngv"][0] * (1 - xl), (sum(m["x_ngv"][1:]) + sum(m["x_rot"])) * (1 - xl), K)
    assert abs(wf / m["Wf"] - 1) < 1e-5
    # «топливо неохлаждаемого цикла» больше на долю воздуха мимо камеры — это замена турбины, а не поправка учёта
    assert K["Wf"] / m["Wf"] - 1 > 0.01


def _row(i, eff, mass, parts, life):
    return dict(id=f"FIXTURE-{i}", eff_el=eff, mass_kg=mass, parts=parts, disc_life_margin=life)


def test_rule_steps():
    """правило по шагам на выдуманных строках (FIXTURE): КПД с допуском, масса с допуском, детали, запас ресурса дисков"""
    rows = [_row(1, 0.3000, 200.0, 100, 9.0), _row(2, 0.2990, 150.0, 120, 9.0)]
    assert FB.choose_leader(rows)[0] == "FIXTURE-1"                       # 0,10 п. п. > 0,05 — решает КПД
    rows = [_row(1, 0.3000, 200.0, 100, 9.0), _row(2, 0.2996, 150.0, 120, 9.0)]
    lead, steps, at = FB.choose_leader(rows)
    assert lead == "FIXTURE-2" and at == 1                                 # в пределах 0,05 п. п. — решает масса
    rows = [_row(1, 0.3000, 150.0, 130, 9.0), _row(2, 0.2998, 151.0, 120, 9.0)]
    assert FB.choose_leader(rows)[0] == "FIXTURE-2"                       # масса в пределах 1 % — решают детали
    rows = [_row(1, 0.3000, 150.0, 120, 3.0), _row(2, 0.2998, 151.0, 120, 9.0)]
    assert FB.choose_leader(rows)[0] == "FIXTURE-2"                       # детали равны — решает запас ресурса дисков


def test_eval_eta_c_restores_and_cast_unchanged(verdicts):
    """подмена эффективности охлаждения печати — только на время вызова; литой элите она безразлична (fK = 1)"""
    before = dict(T2.ETA_C)
    d, E = verdicts["simple"]
    e = E["turb2-0700"]
    r = FB.eval_eta_c(e, 0.123)
    assert T2.ETA_C == before
    for k in ("eta", "eta_eq", "Wf", "mass_kg"):
        assert abs(r["meta"][k] - e["meta"][k]) <= 1e-9 * max(1.0, abs(e["meta"][k])), k


@pytest.mark.parametrize("profile", ["simple", "full"])
def test_json_profile_matches_computation(K, res, verdicts, profile):
    """записанный файл: все выбранные вердиктом, порядок по КПД, лидер по правилу, числа лидера — расчётом сейчас"""
    d, E = verdicts[profile]
    src = res["sources"]["verdicts"][profile]
    assert src["verdict_sha256"] == FB.sha256(FB.VERDICTS[profile])
    assert res["sources"]["frame3_sha256"] == FB.sha256(FB.FRAME3)
    rows = res["profiles"][profile]["variants"]
    assert sorted(r["id"] for r in rows) == sorted(d["verdict"]["chosen"])
    eff = [r["eff_el"] for r in rows]
    assert eff == sorted(eff, reverse=True)
    assert [r["id"] for r in res["profiles"][profile]["ranking"]] == [r["id"] for r in rows]
    assert res["selfcheck"]["passed"] and res["checks"]["reeval_all_match"]
    assert res["checks"][f"{profile}.reeval_all_feasible"]
    lead, _, _ = FB.choose_leader(rows)
    assert lead == res["leaders"][profile]["id"]
    row = FB.variant(E[lead], K, cantera=False, reeval=False)
    rec = next(r for r in rows if r["id"] == lead)
    for k in ("eff_el", "eff_shaft", "eff_el_nocorr", "P_el_kW"):
        assert abs(row[k] - rec[k]) <= 1e-9 * max(1.0, abs(rec[k])), k
    if f"{profile}.fuel_cantera_max_abs_rel" in res["checks"]:
        assert res["checks"][f"{profile}.fuel_cantera_max_abs_rel"] < 1e-5


def test_json_cast_leader_and_printed_caveat(res, verdicts):
    """литой лидер — то же правило по литым элитам обоих профилей; оговорка печати — допущения модели как в turb_v2"""
    cast = [r for p in ("simple", "full") for r in res["profiles"][p]["variants"] if r["route"] == "cast"]
    assert len(cast) == res["cast_leader"]["n_cast"]
    lead, _, _ = FB.choose_leader(cast)
    assert lead == res["cast_leader"]["id"]
    assert next(r for r in cast if r["id"] == lead)["route"] == "cast"
    pc = res["printed_caveat"]
    a = {x["source"]: x for x in pc["assumptions"]}
    assert a["turb_v2.ETA_C"]["cast"] == T2.ETA_C["cast"] and a["turb_v2.ETA_C"]["print"] == T2.ETA_C["print"]
    assert a["blade_geom.T_MIN; гены hwall, cwall"]["print"] < a["blade_geom.T_MIN; гены hwall, cwall"]["cast"]
    n_print = sum(1 for r in res["profiles"]["full"]["variants"] if r["route"] == "print")
    assert pc["n_printed"] == n_print
    s = pc["sensitivity_eta_c"]
    assert len(s["rows"]) == n_print and s["d_pp_max"] < 0          # меньше эффективность охлаждения — ниже КПД у всех печатных
    # строка лидера full — пересчётом сейчас
    d, E = verdicts["full"]
    rr = FB.eval_eta_c(E[pc["full_leader"]], T2.ETA_C["cast"])
    m = rr["meta"]
    t = FB.terminal(m["eta_eq"] + float(sum(m["corrections"].values())), m["Wf"], FB.frame3_basis())
    rec = next(x for x in s["rows"] if x["id"] == pc["full_leader"])
    assert abs(t["eff_el"] * 100 - rec["eff_el_eta_c_cast_pct"]) < 1e-9 and bool(rr["feasible"]) == rec["feasible"]
    assert np.isfinite(s["gap_best_to_cast_leader_pp"])
