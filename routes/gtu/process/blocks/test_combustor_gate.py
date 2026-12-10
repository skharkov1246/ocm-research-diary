"""v3.6 (предложение 5 ревью 10.12.2026): явный гейт выбросов и цели камеры уровня 1 (pytest).

python3 -m pytest -q routes/gtu/process/blocks/test_combustor_gate.py
Числа GG1 - из routes/gtu/market/gg_combustor.json (кандидат 100 %), не придуманы; придуманные правила в тестах гейта помечены
FIXTURE.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from blocks import _track as T  # noqa: E402
from blocks import combustor  # noqa: E402

GG = os.path.join(T.GTU, "market", "gg_combustor.json")


def _gg():
    return json.load(open(GG, encoding="utf-8"))


def test_targets_l1_match_sources():
    """цели L1 - из targets.json (NOx 9 на 50-100 %, 15 на 30-50 %) и gg_combustor.json (перепад цикла 0,0484938 p3)"""
    tg = combustor.l1_targets()
    src = {t["id"]: t for t in T.load_json(T.F_COMB_TARGETS)["targets"]}
    assert tg["nox_gas"]["max"] == src["nox_gas"]["target"]["max"] == 9.0
    assert tg["nox_gas"]["load_pct"] == src["nox_gas"]["target"]["load_pct"]
    assert tg["nox_low"]["max"] == src["nox_gas"]["also"]["max"] and tg["nox_low"]["load_pct"] == src["nox_gas"]["also"]["load_pct"]
    c = _gg()["candidate_100"]
    assert abs(tg["dp_frac"]["max"] - c["cycle"]["cycle_dp_fraction"]) < 1e-9
    assert abs(tg["dp_frac"]["max"] * c["state"]["p3_Pa"] - c["cycle_dp_available_Pa"]) < 1.0     # 37,3 кПа при p3 GG1
    assert all(t["kind"] == "hard" for t in tg.values())


def test_target_kinds_hard():
    k = combustor.target_kinds()
    assert k["nox_gas"] == "hard" and k["co_gas"] == "hard" and k["pressure_loss"] == "objective"


def test_emissions_gate_rejects_soft_flagged_nox():
    """правило nox_gas с hard=False (как в блоке) гейт выбросов всё равно отказывает: цель в targets.json жёсткая"""
    R = [dict(code="nox_gas", hard=False, ok=False, val=24.78, lim=9.0, group="выбросы"),            # FIXTURE
         dict(code="co_low", hard=False, ok=True, val=5.9, lim=50.0, group="выбросы"),               # FIXTURE
         dict(code="comb_T3_premix", hard=False, ok=False, val=700.0, lim=650.0, group="камера")]    # FIXTURE: не выбросы
    g = combustor.emissions_gate(R)
    assert not g["ok"] and g["failed"] == ["nox_gas"] and g["detail"][0]["target_kind"] == "hard"
    assert combustor.emissions_gate([dict(R[0], ok=True, val=8.0)])["ok"]
    assert combustor.emissions_gate([dict(code="nox_low", hard=False, ok=False, val=20.0, lim=15.0, group="выбросы")])["failed"] == ["nox_low"]


def test_block_rules_keep_hard_false():
    """флаг hard у правил выбросов не меняется (решение владельца): гейт - отдельно"""
    key, b = "FIXTURE|кольцевая", {"NOx_100": 20.0, "NOx_50": 10.0, "NOx_30": 16.0, "CO_100": 1.0, "CO_50": 2.0, "CO_30": 3.0,
                                   "burnt": [True, True, True]}
    R = combustor._rules_loads(key, b)
    nox = [r for r in R if r["code"] in ("nox_gas", "nox_low")]
    assert nox and all(r["hard"] is False for r in nox)
    assert combustor.emissions_gate(R)["failed"] == ["nox_gas", "nox_low"]


def test_l1_gate_gg1_fails_three_targets_nox_low_no_data():
    """GG1 (кандидат 100 %) не проходит три цели по числам: NOx 293,77 > 9; перепад исходной площади 59 863 Па = 0,0778 p3 > 0,0485
    (и после пересчёта площади 0,04878 > 0,04849); габарит 0,773 × 0,536 м > места 0,563 × 0,338 м. Четвёртый отказ, comb_nox_low
    (30-50 %), на числах кандидата - из-за отсутствия данных: у кандидата GG1 NOx лишь при 100 % (gg_combustor.json load_pct 100),
    без данных - не допуск. У контрольной камеры GG1 превышение на 30-50 % посчитано - test_l1_gate_gg1_control_nox_low_exceeds"""
    c = _gg()["candidate_100"]
    es = c["cycle"]["engine_sizing"]
    dp0 = c["original_air_area_dp_required_Pa"] / c["state"]["p3_Pa"]
    g = combustor.l1_gate(dp_frac=dp0, nox_ppm={100: c["gas"]["NOx"]}, D_env=c["geometry"]["D_env"], L_env=c["geometry"]["L_mod"],
                          D_comb=es["D_comb"], L_comb=es["L_comb"])
    assert not g["ok"]
    assert set(g["failed"]) == {"comb_dp", "comb_nox_gas", "comb_nox_low", "comb_envelope"}     # nox_low: нет данных 30-50 %
    low = next(r for r in g["rules"] if r["code"] == "comb_nox_low")
    assert low["val"] is None and low["loads"] == [] and _gg()["load_pct"] == 100              # отказ без данных, не превышение
    tl = json.load(open(combustor._targets_l1_path(), encoding="utf-8"))["gg1_check"]
    assert set(tl["failed_rules"]) == set(g["failed"]) and "отсутствия данных" in tl["nox_low"]
    assert combustor.l1_gate(dp_frac=c["resized_dp_fraction"])["rules"][0]["ok"] is False
    assert round(dp0, 4) == 0.0778 and round(c["gas"]["NOx"], 2) == 293.77


def test_l1_gate_gg1_control_nox_low_exceeds():
    """контрольная камера GG1 (запись 92034 уровня 0 камеры, LPP|кольцевая; market/gg_warnings.json chamber.NOx_ppmvd - тот же
    источник, что control.published.NOx_100 в gg_combustor.json): NOx при 50 % 48,97 и при 30 % 19,22 > 15 - гейт отказывает
    comb_nox_low по превышению, а не из-за отсутствия данных; числа в targets_l1.json gg1_check.nox_low_control - те же.
    NOx контроля - на линии нагрузки уровня 0 KV-3, каждая нагрузка при своих граничных условиях (combustor/comb_bc_results.json
    loads; ключ = bc_key архива уровня 0): 100 % - p3 1,368 МПа, T3 683,5 K (NOx 316,8; это же gg_combustor.json control.state),
    50 % - p3 1,244 МПа, T3 663,1 K (48,97), 30 % - p3 1,186 МПа, T3 653,1 K (19,22); ни одна - не точка GG1 (p3 0,770 МПа,
    T3 736,4 K; candidate_100.state); у записи 92034 hard_ok = False"""
    w = json.load(open(os.path.join(T.GTU, "market", "gg_warnings.json"), encoding="utf-8"))
    gg = _gg()
    assert w["chamber"]["source_index"] == gg["concept_index"] == 92034 and w["chamber"]["key"] == "LPP|кольцевая"
    nox = {int(k): float(v) for k, v in w["chamber"]["NOx_ppmvd"].items()}
    assert nox[100] == gg["control"]["published"]["NOx_100"]
    g = combustor.l1_gate(nox_ppm=nox)
    low = next(r for r in g["rules"] if r["code"] == "comb_nox_low")
    assert not low["ok"] and low["val"] == nox[50] and low["loads"] == [30, 50] and low["val"] > low["lim"] == 15.0
    assert nox[30] > 15.0 and round(nox[50], 2) == 48.97 and round(nox[30], 2) == 19.22
    gas = next(r for r in g["rules"] if r["code"] == "comb_nox_gas")
    assert not gas["ok"] and gas["val"] == nox[100]
    for m in w["models"].values():                                      # расчёт gg_warnings.py: то же правило блока (hard=False)
        assert m["failed_warning_rules"]["nox_low"]["val"] == round(nox[50], 2)
    tl = json.load(open(combustor._targets_l1_path(), encoding="utf-8"))["gg1_check"]
    assert {int(k): v for k, v in tl["nox_low_control"]["NOx_ppmvd"].items()} == nox
    assert "48,97" in tl["nox_low"] and "19,22" in tl["nox_low"]
    # граничные условия контроля - по нагрузкам: архив уровня 0 KV-3 считан с comb_bc_results.json (ключ = bc_key архива),
    # comb_crn.gas_network берёт нагрузку li при bc["loads"][li], NOx_100 / 50 / 30 = gas[0] / gas[1] / gas[2]
    comb = os.path.join(T.GTU, "combustor")
    bcf = json.load(open(os.path.join(comb, "comb_bc_results.json"), encoding="utf-8"))
    arc = json.load(open(os.path.join(comb, "l0_aws", "comb_l0_KV-3_n262144_results.json"), encoding="utf-8"))
    assert bcf["key"] == arc["completeness"]["ref"]["bc_key"] == "0c9adbbae89f091d"
    rec = arc["feed_to_engine_funnel"]["best"]["LPP|кольцевая"]
    assert rec["idx"] == 92034 and rec["hard_ok"] is False
    assert {100: rec["NOx_100"], 50: rec["NOx_50"], 30: rec["NOx_30"]} == nox
    loads = bcf["loads"]
    assert [L["load"] for L in loads] == [1.0, 0.5, 0.3]
    st, st1, bc = gg["control"]["state"], gg["candidate_100"]["state"], tl["nox_low_control"]
    for L in loads:                                                       # по каждой нагрузке - свои p3 и T3
        pct = round(100 * L["load"])
        b = bc["boundary"][str(pct)]
        assert (b["load"], b["p3_Pa"], b["T3_K"]) == (L["load"], L["p3_Pa"], L["T3_K"]), pct
        p_mpa, t_k = f"{L['p3_Pa'] / 1e6 + 1e-9:.3f}".replace(".", ","), f"{L['T3_K']:.1f}".replace(".", ",")
        assert f"{pct} % - p3 {p_mpa} МПа, T3 {t_k} K" in tl["nox_low"], (pct, p_mpa, t_k)
    assert "100 % - p3 1,368 МПа, T3 683,5 K" in tl["nox_low"] and "50 % - p3 1,244 МПа, T3 663,1 K" in tl["nox_low"]
    assert "30 % - p3 1,186 МПа, T3 653,1 K" in tl["nox_low"]
    assert (st["load"], st["p3_Pa"], st["T3_K"]) == (loads[0]["load"], loads[0]["p3_Pa"], loads[0]["T3_K"])   # control.state - 100 %
    assert all(L["p3_Pa"] != st1["p3_Pa"] and L["T3_K"] != st1["T3_K"] for L in loads)          # ни одна нагрузка - не точка GG1
    assert round(st1["p3_Pa"], 1) == bc["gg1_point"]["p3_Pa"] and round(st1["T3_K"], 2) == bc["gg1_point"]["T3_K"]
    assert w["chamber"]["source_hard_ok"] is False and bc["source_hard_ok"] is False
    assert "p3 0,770 МПа, T3 736,4 K" in tl["nox_low"]


def test_l1_gate_passes_inside():
    g = combustor.l1_gate(dp_frac=0.04, nox_ppm={100: 8.0, 50: 9.0, 30: 14.0}, D_env=0.5, L_env=0.3, D_comb=0.56, L_comb=0.34)  # FIXTURE
    assert g["ok"], g["failed"]
    assert not combustor.l1_gate(dp_frac=0.04, nox_ppm={100: 8.0, 30: 16.0}, D_env=0.5, L_env=0.3, D_comb=0.56, L_comb=0.34)["ok"]
    assert combustor.l1_gate(dp_frac=None)["failed"][0] == "comb_dp"        # нет данных - не допуск


def test_emissions_gate_group_and_hard_flag():
    """гейт берёт только группу «выбросы»; правило выбросов без цели в targets.json отказывает по своему флагу hard"""
    other = dict(code="comb_T3_premix", hard=True, ok=False, val=700.0, lim=650.0, group="камера")      # FIXTURE: не выбросы
    assert combustor.emissions_gate([other])["ok"]
    nox_elsewhere = dict(code="nox_gas", hard=False, ok=False, val=24.0, lim=9.0, group="камера")         # FIXTURE: не та группа
    assert combustor.emissions_gate([nox_elsewhere])["ok"]
    own = dict(code="FIXTURE_smoke", ok=False, val=2.0, lim=1.0, group="выбросы")                       # FIXTURE: цели нет
    g = combustor.emissions_gate([dict(own, hard=True)])
    assert not g["ok"] and g["failed"] == ["FIXTURE_smoke"] and g["detail"][0]["target_kind"] == "hard"
    assert combustor.emissions_gate([dict(own, hard=False)])["ok"]


def test_l1_gate_envelope_each_dimension():
    """габарит: и диаметр, и длина не больше места (по отдельности)"""
    base = dict(dp_frac=0.04, nox_ppm={100: 8.0, 50: 9.0, 30: 14.0})                                    # FIXTURE
    env = {r["code"]: r["ok"] for r in combustor.l1_gate(**base, D_env=0.5, L_env=0.35, D_comb=0.56, L_comb=0.34)["rules"]}
    assert env["comb_envelope"] is False                                                                 # длина больше места
    env = {r["code"]: r["ok"] for r in combustor.l1_gate(**base, D_env=0.57, L_env=0.3, D_comb=0.56, L_comb=0.34)["rules"]}
    assert env["comb_envelope"] is False                                                                 # диаметр больше места
    env = {r["code"]: r["ok"] for r in combustor.l1_gate(**base, D_env=0.56, L_env=0.34, D_comb=0.56, L_comb=0.34)["rules"]}
    assert env["comb_envelope"] is True                                                                  # на границе - проходит
