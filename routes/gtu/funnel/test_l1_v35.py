"""Правила прочности уровня 1 v3.5 (strength_l1_3d, funnel_l1.STRENGTH_V35) и их калибровка по 3D (calib_l1_from_3d.py), пересчёт
по готовым записям (recheck_l1_rules.py). Разбор отказов 3D L3 v3.3 (07.12.2026).

Проверки:
  D. корень пера: формула frame3 с сужением по положению ступени и (H2+H3)/2 повторяет frame3_fea_results.json на всех трёх ступенях
     frame3 (на 3-й - 468,79 МПа, то есть прежний K_T там, где он калиброван); сужение 0,7/0,6/0,4 и линейно для n ≠ 3; сплав
     лопаток СТ - как parts3d (печать -> mat_tw);
  B. СТ: разгон 120 % - по худшей по разгону ступени, длительная прочность - по худшей по ползучести (у прежнего кода - одна ступень);
  C. колёса компрессора: плотность сплава как 3D, σ0,2(T) никелевых - как materials3d (оценка), без калибровки правила текучести
     ступицы и корня кромки выключены с пометкой; с калибровкой - пороги 1/k_hub и C_te·ρU2²(b2/D2)² sin β2л;
     калибровка по итогам 3D bfd5 считает C и k_yr так же, как ручной расчёт по сетке 3D; полный итог содержит 4 колеса частей
     s004/s007 с теми же числами; пометки артефактов - по таблице порогов, помеченные колёса исключены из верхней оценки своей
     величины, но записаны (придуманные колёса - FIXTURE); оценка - наибольшее, не среднее; k_hub и правило yield_cN - в одной
     базе запасов (решение D2): на колесе оценки yr_L1·k_hub = yr_3D, калибровка в другой базе правило выключает;
     calib_l1_from_3d.main и recheck_l1_rules.main воспроизводят закоммиченные l1_calib_3d.json и recheck_l1_rules_KV-3.json;
  E. пересчёт записи r21_j428 совпадает с funnel_l1.strength на той же точке и с независимым расчётом разбора (296,4 МПа,
     ~2884 ч на 2-й ступени ГГ; pt2 1,0095).
Придуманные числа - FIXTURE (правило 18). ccx, gmsh и оптимизатор не нужны. Запуск: python3 -m pytest -q test_l1_v35.py
"""
import copy
import gzip
import json
import math
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import calib_l1_from_3d as CB    # noqa: E402
import funnel_l1 as L1           # noqa: E402
import recheck_l1_rules as RC    # noqa: E402
import strength_l1 as ST         # noqa: E402
import strength_l1_3d as S3      # noqa: E402

F3 = json.load(open(os.path.join(GTU, "frame3", "frame3_fea_results.json"), encoding="utf-8"))
CASES33 = os.path.join(GTU, "fea_mass", "fea3d_cases_l3_v33.json")
PARTIAL = [os.path.join(GTU, "fea_mass", "l3_v33_aws_partial", s, f"fea3d_l3v33_KV-3_n8_{s}of008.json.gz") for s in ("s004", "s007")]
FULL33 = os.path.join(GTU, "fea_mass", "l3_v33", "fea3d_results_l3_v33.json.gz")      # слитый итог 3D L3 v3.3 (bfd5)
L2RES = os.path.join(HERE, "aws", "l2_v31", "funnel_l2_results.json")
CALIB_FIX = dict(C_te=150.0, k_hub=1.25, k_hub_basis="yr", status="FIXTURE")    # FIXTURE: придуманная калибровка


# =========================================================================== D. корень пера
def test_root_formula_reproduces_frame3_all_stages():
    used = F3["inputs"][2]["used"]
    rho = float(ST._data()["mats"]["in713c"]["density"])
    for k, st in enumerate(used["stages"]):
        sg = S3.blade_root_sigma(rho, st["AN2_m2rpm2"], used["Dm"], st["h_rotor_in_m"], st["h_exit_m"], S3.taper_at(k, 3))
        assert sg == pytest.approx(F3["parts"][f"turb{k + 1}"]["geometry"]["sigma_root_MPa"], rel=1e-5)
    g3 = F3["parts"]["turb3"]["geometry"]
    assert g3["sigma_root_MPa"] == pytest.approx(468.79, abs=0.01)
    assert ST.blade_root(rho, float(g3["AN2_point_m2rpm2"])) == pytest.approx(g3["sigma_root_MPa"], rel=1e-9)   # прежний K_T - там же


def test_taper_by_position():
    assert S3.tapers() == (0.7, 0.6, 0.4)                                      # frame3_fea.py:72
    assert [S3.taper_at(k, 3) for k in range(3)] == pytest.approx([0.7, 0.6, 0.4])
    assert [S3.taper_at(k, 2) for k in range(2)] == pytest.approx([0.7, 0.4])
    assert [S3.taper_at(k, 4) for k in range(4)] == pytest.approx([0.7, 0.6 + 0.1 / 3, 0.6 - 0.2 / 3, 0.4])
    assert S3.taper_at(0, 1) == pytest.approx(0.7)


def test_root_formula_vs_kt_on_kv3_stage():
    """у ступени без развала и с τ 0,4 формула выше K_T (K_T занижал σ корня других ступеней: разбор - на 4,7-19 %)"""
    st = dict(Dm=0.45, H2=0.06, H3=0.08, AN2=4.5e7)                           # FIXTURE
    s_flare = S3.blade_root_sigma(8000.0, st["AN2"], st["Dm"], st["H2"], st["H3"], 0.4)
    s_h3 = S3.blade_root_sigma(8000.0, st["AN2"], st["Dm"], st["H3"], st["H3"], 0.4)
    kt = ST.blade_root(8000.0, st["AN2"])
    assert kt < s_flare < s_h3


def test_pt_blade_alloy_as_parts3d():
    assert S3.pt_blade_alloy("печать", "CM247LC") == ("CM247LC", 8500.0)
    assert S3.pt_blade_alloy("литьё", "CM247LC") == ("K418", 8000.0)
    assert S3.pt_blade_alloy("керамика", "Si3N4") == ("K418", 8000.0)


# =========================================================================== B. худшая ступень СТ
def _pt_stages():
    """1-я ступень - горячая (худшая по ползучести), 2-я - холодная с большим AN² (худшая по разгону). FIXTURE"""
    return [dict(stage=1, Dm=0.46, H2=0.045, H3=0.055, AN2=3.2e7, T_rel_in=720.0 + 273.15),
            dict(stage=2, Dm=0.46, H2=0.07, H3=0.09, AN2=5.6e7, T_rel_in=600.0 + 273.15)]


def test_pt_worst_by_overspeed_and_by_creep_separately():
    per, mi = S3.axial_stages(_pt_stages(), 8000.0, "K418", 0)
    R, wc, wb = S3.axial_rules(per, mi, "pt")
    assert wc["stage"] == 1 and wb["stage"] == 2                                # разные ступени
    bp = next(r for r in R if r["code"] == "blade_pt")
    cp = next(r for r in R if r["code"] == "creep_pt")
    assert bp["val"] == pytest.approx(per[1]["sigma_root_MPa"] * 1.44, rel=1e-5) and bp["lim"] == pytest.approx(per[1]["uts_MPa"], rel=1e-5)
    assert cp["val"] == pytest.approx(per[0]["sigma_root_MPa"], rel=1e-5) and "худшая по разгону ступень 2" in bp["text"]
    os1 = per[0]["sigma_root_MPa"] * 1.44 / per[0]["uts_MPa"]
    assert per[1]["overspeed_ratio"] > os1                                       # прежний код смотрел разгон 1-й - он мягче


def _l1_point(stv35=True, mat_tw="K418", m_tw="литьё", comp_mat="Ni", cool="K"):
    """минимальная точка для funnel_l1.strength (FIXTURE): одно колесо, ГГ из двух ступеней, СТ из двух"""
    c = dict(rotor_join="сварка", mat_tw=mat_tw, cool=cool, m_tw=m_tw, turb="О", nt=2, npt=2, rotors=2)
    tm = dict(stages=[dict(stage=1, Dm=0.38, H2=0.04, H3=0.05, AN2=2.4e7, T_rel_in=1210.0),
                      dict(stage=2, Dm=0.38, H2=0.06, H3=0.08, AN2=4.0e7, T_rel_in=1090.0)])
    cc = dict(T01=288.15, T02=440.0, U2=470.0, D2=0.55, b2=0.04, beta2b_deg=45.0)
    g = dict(stages=[dict(mat=comp_mat)], tg=dict(D=0.38, h=0.08, U=400.0), mass=dict(tw=40.0, pt=60.0), blisk=[False],
             pt=dict(D=0.46, h=0.09))
    sol = dict(n=19000.0, ccs=[cc], tm=tm, pm=dict(stages=_pt_stages()))
    return c, dict(n_pkg=14950.0), g, sol


def test_l1_strength_v35_uses_new_rules(monkeypatch):
    monkeypatch.setattr(S3, "load_calib", lambda path=None: dict(CALIB_FIX))
    c, tgt, g, sol = _l1_point()
    out, R = L1.strength(c, tgt, None, g, sol)
    codes = {r["code"] for r in R}
    assert {"burst_c1", "yield_c1", "te_c1", "blade_t", "creep_bl", "disc_t", "blade_pt", "creep_pt", "disc_pt"} <= codes
    assert out["pt"]["worst_creep"] == 1 and out["pt"]["worst_overspeed"] == 2 and out["turb"]["n_cool"] == 1
    assert out["comp"][0]["rho"] == 8000.0 and out["comp"][0]["alloy"] == "K418"         # «Ni» -> сплав турбины
    monkeypatch.setattr(L1, "STRENGTH_V35", False)
    out2, R2 = L1.strength(c, tgt, None, g, sol)
    assert "yield_c1" not in {r["code"] for r in R2} and "stages" not in out2["pt"]


# =========================================================================== C. колёса компрессора
def test_wheel_alloy_as_3d():
    assert S3.wheel_alloy("Ni", "CM247LC") == ("CM247LC", 8500.0, "in713c")
    assert S3.wheel_alloy("Ni", "K418") == ("K418", 8000.0, "in713c")
    assert S3.wheel_alloy("Ti64", "CM247LC") == ("Ti64", 4430.0, "ti64")
    assert S3.wheel_alloy("Al", "CM247LC")[2] is None


def test_ys_same_as_materials3d():
    sys.path.insert(0, os.path.join(GTU, "fea_mass"))
    import materials3d as M3
    for T in (20.0, 154.06, 313.0, 600.0):
        assert S3.ys_wheel("in713c", T)[0] == pytest.approx(M3.for_part("CM247LC").ys(T), rel=1e-12)
        assert S3.ys_wheel("ti64", T)[0] == pytest.approx(M3.for_part("Ti64").ys(T), rel=1e-12)
    assert S3.ys_wheel("in713c", 154.06)[0] == pytest.approx(666.35, abs=0.01)     # 3D s004 comp1: ys 666,35 при 154,06 °C
    assert S3.ys_wheel(None, 100.0)[0] is None


def test_wheel_rules_without_calib_are_off():
    w, R = S3.wheel_rules(0, "Ni", "CM247LC", 478.6, 0.627, 0.049, 46.9, 15.0, 155.0, True, None, t_ti_max=427.0)
    assert {r["code"] for r in R} == {"burst_c1"} and w["calib"] == S3.NO_CALIB and "калибровки 3D нет" in w["calib"]
    w8, _ = S3.wheel_rules(0, "Ni", "K418", 478.6, 0.627, 0.049, 46.9, 15.0, 155.0, True, None)
    assert w["burst_margin"] == pytest.approx(w8["burst_margin"] * math.sqrt(8000.0 / 8500.0), rel=1e-9)   # ρ 8500 против 8000
    assert w["vm_MPa"] == pytest.approx(w8["vm_MPa"] * 8500.0 / 8000.0, rel=1e-9)


def test_wheel_rules_with_calib_fixture():
    U2, D2, b2, beta, T1, T2 = 478.6, 0.627, 0.049, 46.9, 15.0, 155.0           # FIXTURE (около r21 comp1)
    w, R = S3.wheel_rules(0, "Ni", "CM247LC", U2, D2, b2, beta, T1, T2, True, CALIB_FIX)
    y = next(r for r in R if r["code"] == "yield_c1")
    t = next(r for r in R if r["code"] == "te_c1")
    ys_m = S3.ys_wheel("in713c", 0.5 * (T1 + T2))[0]
    assert y["lim"] == pytest.approx(1 / 1.25, rel=1e-5) and y["val"] == pytest.approx(w["vm_MPa"] / ys_m, rel=1e-5)
    s_te = 150.0 * 8500.0 * U2 ** 2 * (b2 / D2) ** 2 * math.sin(math.radians(beta)) / 1e6
    assert t["val"] == pytest.approx(s_te, rel=1e-5) and t["lim"] == pytest.approx(S3.ys_wheel("in713c", T2)[0], rel=1e-5)
    assert not t["ok"]                                                           # широкое загнутое никелевое колесо - отказ
    wa, Ra = S3.wheel_rules(1, "Al", "CM247LC", 400.0, 0.4, 0.03, 40.0, 15.0, 120.0, False, CALIB_FIX)
    assert {r["code"] for r in Ra} == set() and "нет σ0,2" in wa["rules_note"]


def test_load_calib_missing_and_committed(tmp_path):
    assert S3.load_calib(str(tmp_path / "нет.json")) is None
    (tmp_path / "bad.json").write_text(json.dumps(dict(C_te=None, k_hub=1.2)), encoding="utf-8")
    assert S3.load_calib(str(tmp_path / "bad.json")) is None
    if os.path.isfile(S3.CALIB_FILE):
        d = S3.load_calib()
        assert d["n_wheels"] >= 4 and d["status"].startswith("предварительно") and d["C_te"] > 0 and d["k_hub"] > 0
        assert len(d["wheels"]) == d["n_wheels"] and all(s["sha256"] for s in d["sources"])


# =========================================================================== C. калибровка по 3D
def _load3d(path):
    d = json.load(gzip.open(path, "rt", encoding="utf-8"))
    return d.get("results") if d.get("results") is not None else d["variants"]


def _by_hand(path, key, part_id):
    """C, k_yr и k по напряжениям по сетке и статике 3D, strength_l1.wheel и σ0,2 materials3d - независимо от calib_l1_from_3d"""
    sys.path.insert(0, os.path.join(GTU, "fea_mass"))
    import materials3d as M3
    r = next(x for x in _load3d(path) if x["key"] == key)
    p = next(x for x in r["parts"] if x["id"] == part_id)
    m, reg = p["mesh"], p["static"]["steps"][0]["regions"]
    assert p["static"]["steps"][0]["rpm_frac"] == 1.0
    U2 = math.pi * m["D2"] * p["rpm"] / 60
    rho = p["materials"]["BLADE"]["rho"]
    C = reg["blade"]["vm_peak_avg_MPa"] / (rho * U2 ** 2 * (m["b2"] / m["D2"]) ** 2 * math.sin(math.radians(m["beta2b"])) / 1e6)
    case = next(c for c in json.load(open(CASES33, encoding="utf-8"))["cases"] if c["key"] == r["key"])
    sc = case["strength"]["comp"][p["stage"] - 1]
    solid = case["concept"]["rotor_join"] in ("заодно", "сварка")
    Tm = 0.5 * (sc["T_in_C"] + sc["T_out_C"])
    w = ST.wheel("comp", "Ti64" if p["alloy"] == "Ti64" else "in713c", p["materials"]["HUB"]["rho"], U2, Tm, solid=solid)
    k_yr = reg["hub"]["yield_ratio_avg"] / (w["vm_MPa"] / M3.for_part(p["alloy"]).ys(Tm)) if p["alloy"] != "Al" else None
    return C, k_yr, reg["hub"]["vm_peak_avg_MPa"] / w["vm_MPa"]


def test_calib_from_partial_3d_by_hand():
    rows, src = CB.wheel_rows(PARTIAL, None)
    assert len(rows) == 4 and {r["key"] for r in rows} == {"r21_j428", "r25_j1018"}
    for row in rows:
        C, k_yr, k_s = _by_hand(PARTIAL[0] if row["key"] == "r21_j428" else PARTIAL[1], row["key"], row["part"])
        assert row["blade"]["C"] == pytest.approx(C, rel=1e-4) and row["hub"]["k_L1"] == pytest.approx(k_s, rel=1e-4)
        assert row["hub"]["k_yr"] == pytest.approx(k_yr, rel=1e-4)
    doc = CB.calibrate(copy.deepcopy(rows), src)
    assert doc["status"] == "предварительно, 4 колеса (2 варианта), до итогов v3.4 ef60" and doc["n_wheels"] == 4
    # r21 comp1 - пик «ступицы» на ободе, r21 comp2 - у ложного отверстия и пик лопатки в середине пера (разбор: C 152/184/161/127)
    assert doc["C_te"] == pytest.approx(161.46, abs=0.01) and doc["C_te_from"] == "r25_j1018/comp1"
    assert doc["k_hub"] == pytest.approx(1.1601, abs=1e-4) and doc["k_hub_from"] == "r25_j1018/comp2" and doc["k_hub_basis"] == "yr"
    assert doc["reference"]["all_wheels"]["C_te"] == pytest.approx(184.12, abs=0.01)
    assert doc["reference"]["all_wheels"]["k_hub"] == pytest.approx(1.409, abs=1e-3)


def test_full_33_contains_partial_wheels_same_numbers():
    """слитый итог bfd5 содержит 4 колеса частей s004/s007 с теми же числами; 16 колёс 8 вариантов; повтор (часть + итог) - один раз"""
    rp, _ = CB.wheel_rows(PARTIAL, L2RES)
    rf, _ = CB.wheel_rows([FULL33], L2RES)
    assert len(rf) == 16 and len({r["key"] for r in rf}) == 8
    fm = {(r["key"], r["part"]): r for r in rf}
    for r in rp:
        assert {k: v for k, v in r.items() if k != "source"} == {k: v for k, v in fm[(r["key"], r["part"])].items() if k != "source"}
    assert len(CB.wheel_rows(PARTIAL + [FULL33], None)[0]) == 16


def test_calib_flags_on_bfd5():
    rows, _ = CB.wheel_rows([FULL33], None)
    fl = {f"{r['key']}/{r['part']}": {f["code"] for f in r["flags"]} for r in rows}
    assert fl["r21_j428/comp2"] == {"bore_edge", "blade_mid"} and fl["r21_j428/comp1"] == {"hub_rim"}
    assert fl["r26_j53/comp1"] == {"hub_rim"} and fl["r14_j422/comp2"] == {"blade_mid"} and fl["r25_j1018/comp2"] == set()
    assert all("bore_edge" in fl[n] for n, r in zip(fl, rows) if r["bore"] == "core" and r["hub"]["at_r_m"] < 0.5 * r["r2"])
    assert not any("bore_edge" in v for n, v in fl.items() if n.split("/")[0] in ("r01_j131", "r25_j1018", "r46_j764"))   # tie


def _fx_mesh(bore="core", r_bore=0.01, r2=0.25):
    return dict(bore=bore, r_bore=r_bore, r2=r2)                               # FIXTURE: сетка колеса


def _fx_reg(r_hub, r_blade):
    return dict(hub=dict(at=dict(r=r_hub)), blade=dict(at=dict(r=r_blade)))   # FIXTURE: места пиков


def test_artifact_flags_table_fixture():
    """пометки - по таблице порогов (ARTIFACTS), с порогом из неё; FIXTURE"""
    lim = {a["code"]: a["lim"] for a in CB.ARTIFACTS}
    assert set(lim) == {"bore_edge", "hub_rim", "blade_mid"}
    codes = lambda m, g: {f["code"] for f in CB.artifact_flags(m, g)}         # noqa: E731
    assert codes(_fx_mesh(), _fx_reg(0.022, 0.249)) == {"bore_edge"}           # 2,2 r_отв у цельного колеса
    assert codes(_fx_mesh("tie"), _fx_reg(0.010, 0.249)) == set()               # расточка стяжки - не ложное отверстие
    assert codes(_fx_mesh(), _fx_reg(0.250, 0.249)) == {"hub_rim"}
    assert codes(_fx_mesh(), _fx_reg(0.050, 0.120)) == {"blade_mid"}
    assert codes(_fx_mesh(), _fx_reg(0.01 * lim["bore_edge"], 0.25 * lim["blade_mid"])) == {"bore_edge"}   # «<=» включает порог, «<» - нет
    assert codes(_fx_mesh(), _fx_reg(0.01 * lim["bore_edge"] * 1.001, 0.25 * lim["blade_mid"] * 0.999)) == {"blade_mid"}
    assert codes(_fx_mesh(), _fx_reg(0.25 * lim["hub_rim"], 0.249)) == {"hub_rim"}
    f = CB.artifact_flags(_fx_mesh(), _fx_reg(0.250, 0.120))
    assert {(x["code"], x["excludes"]) for x in f} == {("hub_rim", "k_hub"), ("blade_mid", "C_te")}
    tab = (dict(CB.ARTIFACTS[1], lim=1.01),)                                    # порог берётся из таблицы, а не из кода
    assert CB.artifact_flags(_fx_mesh(), _fx_reg(0.250, 0.249), tab) == []


def _fx_row(name, C, k_yr, k_L1, mesh, reg):
    """придуманное колесо калибровки (FIXTURE)"""
    key, part = name.split("/")
    return dict(cases_file="FIXTURE.json", key=key, part=part, blade=dict(C=C), hub=dict(k_yr=k_yr, k_L1=k_L1),
                flags=CB.artifact_flags(mesh, reg))


def test_calibrate_excludes_flagged_takes_max_fixture():
    """помеченные колёса - не в оценке своей величины, но в файле со своими числами; оценка - наибольшее (не среднее); FIXTURE"""
    rows = [_fx_row("a/comp1", 140.0, 1.10, 1.25, _fx_mesh("tie"), _fx_reg(0.010, 0.249)),
            _fx_row("a/comp2", 120.0, 1.20, 1.30, _fx_mesh("tie"), _fx_reg(0.010, 0.248)),
            _fx_row("b/comp1", 130.0, 0.90, 0.95, _fx_mesh("tie"), _fx_reg(0.010, 0.247)),
            _fx_row("b/comp2", 300.0, 1.60, 1.70, _fx_mesh(), _fx_reg(0.021, 0.120)),     # у ложного отверстия + середина пера
            _fx_row("c/comp1", 200.0, 1.50, 1.40, _fx_mesh(), _fx_reg(0.250, 0.249)),     # пик «ступицы» на ободе: C - в оценке
            _fx_row("c/comp2", 160.0, None, 1.00, _fx_mesh("tie"), _fx_reg(0.010, 0.249))]  # Al: k_yr нет
    doc = CB.calibrate(copy.deepcopy(rows), [])
    assert doc["C_te"] == 200.0 and doc["C_te_from"] == "c/comp1" and doc["n_used"]["C_te"] == 5
    assert doc["k_hub"] == 1.20 and doc["k_hub_from"] == "a/comp2" and doc["n_used"]["k_hub"] == 3
    assert {e["wheel"]: e["value"] for e in doc["excluded"]["C_te"]} == {"b/comp2": 300.0}
    assert {e["wheel"]: e["value"] for e in doc["excluded"]["k_hub"]} == {"b/comp2": 1.60, "c/comp1": 1.50}
    assert doc["excluded"]["k_hub_no_value"] == ["c/comp2"] and len(doc["wheels"]) == 6
    assert doc["reference"]["all_wheels"]["C_te"] == 300.0 and doc["reference"]["all_wheels"]["k_hub"] == 1.60
    assert doc["reference"]["stress_basis"]["k_L1_max_used"] == 1.30
    assert doc["status"].startswith("предварительно, 6 колёс (3 варианта)")


def test_calib_committed_matches_rebuild(tmp_path):
    """l1_calib_3d.json = calib_l1_from_3d.main по умолчанию (итог bfd5 и L2) - все поля, кроме даты и sha256 кода"""
    if not os.path.isfile(S3.CALIB_FILE):
        pytest.skip("калибровка не собрана")
    out = tmp_path / "c.json"
    assert CB.main(["--out", str(out)]) == 0
    new, old = json.loads(out.read_text("utf-8")), json.load(open(S3.CALIB_FILE, encoding="utf-8"))
    for k in ("date", "code"):
        new.pop(k), old.pop(k)
    assert new == old
    assert old["k_hub_basis"] == S3.HUB_BASIS and old["status"] == "предварительно, 16 колёс (8 вариантов), до итогов v3.4 ef60"


def _wheel_3d(key, part_id):
    """входы правила колеса - прямо из итога 3D и файла случаев (не из строк калибровки), и yr_3D ступицы"""
    r = next(x for x in _load3d(FULL33) if x["key"] == key)
    p = next(x for x in r["parts"] if x["id"] == part_id)
    m, reg = p["mesh"], p["static"]["steps"][0]["regions"]
    case = next(c for c in json.load(open(CASES33, encoding="utf-8"))["cases"] if c["key"] == key)
    sc = case["strength"]["comp"][p["stage"] - 1]
    args = (p["stage"] - 1, sc["mat"], case["concept"]["mat_tw"], math.pi * m["D2"] * p["rpm"] / 60, m["D2"], m["b2"], m["beta2b"],
            sc["T_in_C"], sc["T_out_C"], case["concept"]["rotor_join"] in ("заодно", "сварка"))
    return args, reg["hub"]["yield_ratio_avg"]


def test_hub_rule_and_calib_same_basis():
    """решение D2: правило yield_cN и k_hub - в базе запасов. На колесе оценки yr_L1·k_hub = yr_3D (правило даёт ровно yr_3D <= 1),
    на остальных колёсах оценки yr_L1·k_hub >= yr_3D; калибровка в другой базе правило текучести выключает (FIXTURE). Калибровка -
    свежая (calib_l1_from_3d по итогу bfd5), закоммиченная с ней сверяется в test_calib_committed_matches_rebuild"""
    d = CB.calibrate(*CB.wheel_rows([FULL33], L2RES))
    assert d["k_hub_basis"] == S3.HUB_BASIS == "yr"
    excl = {e["wheel"] for e in d["excluded"]["k_hub"]} | set(d["excluded"]["k_hub_no_value"])
    used = [f"{r['key']}/{r['part']}" for r in d["wheels"] if f"{r['key']}/{r['part']}" not in excl]
    assert len(used) == d["n_used"]["k_hub"] >= 3 and d["k_hub_from"] in used
    for name in used:
        args, yr3 = _wheel_3d(*name.split("/"))
        k = args[0]
        w, R = S3.wheel_rules(*args, d, t_ti_max=427.0)
        y = next(r for r in R if r["code"] == f"yield_c{k + 1}")
        assert y["lim"] == pytest.approx(1.0 / d["k_hub"], rel=1e-5) and y["val"] == pytest.approx(w["yield_ratio"], rel=1e-5)
        assert w["hub_ratio_3d"] == pytest.approx(w["yield_ratio"] * d["k_hub"], rel=1e-12)
        if name == d["k_hub_from"]:
            assert w["hub_ratio_3d"] == pytest.approx(yr3, rel=1e-4)
        else:
            assert w["hub_ratio_3d"] >= yr3 * (1 - 1e-4)
    args, _ = _wheel_3d(*d["k_hub_from"].split("/"))
    for basis in ("sigma", None):
        w, R = S3.wheel_rules(*args, dict(d, k_hub_basis=basis), t_ti_max=427.0)
        assert not any(r["code"].startswith("yield_c") for r in R) and any(r["code"].startswith("te_c") for r in R)
        assert "правило выключено" in w["rules_note"] and "hub_ratio_3d" not in w


def test_calib_dedup_flags_and_reference():
    rows, src = CB.wheel_rows(PARTIAL + PARTIAL[:1], None)                     # повтор файла - колёса один раз
    assert len(rows) == 4
    r2 = next(r for r in rows if r["key"] == "r21_j428" and r["part"] == "comp2")
    assert {f["code"] for f in r2["flags"]} == {"blade_mid", "bore_edge"}       # пик лопатки в середине пера, пик ступицы у отверстия
    doc = CB.calibrate(rows, src)
    assert doc["reference"]["all_wheels"]["C_te"] > doc["C_te"] and doc["reference"]["all_wheels"]["k_hub"] > doc["k_hub"]


def test_calib_l2_ratio_density_normalized():
    rows, _ = CB.wheel_rows(PARTIAL, L2RES)
    r = next(x for x in rows if x["key"] == "r25_j1018" and x["part"] == "comp1")
    assert r["hub"]["k_L2"] == pytest.approx(879.77 / 687.444, rel=1e-3)        # разбор: 3D/L2 = 1,28 (Ti64 - та же плотность)
    r = next(x for x in rows if x["key"] == "r21_j428" and x["part"] == "comp1")
    assert r["hub"]["rho_L2"] == 7916.0 and r["hub"]["sigma_L2_at_rho3d_MPa"] == pytest.approx(r["hub"]["sigma_L2_MPa"] * 8500 / 7916, rel=1e-4)


def test_calib_dry_run_does_not_write(tmp_path):
    out = tmp_path / "c.json"
    assert CB.main(["--results", *PARTIAL, "--l2", "", "--out", str(out), "--dry-run"]) == 0 and not out.exists()
    assert CB.main(["--results", *PARTIAL, "--l2", "", "--out", str(out)]) == 0 and json.loads(out.read_text("utf-8"))["n_wheels"] == 4


# =========================================================================== E. пересчёт по записям
def _r21():
    return next(c for c in json.load(open(CASES33, encoding="utf-8"))["cases"] if c["key"] == "r21_j428")


def test_recheck_r21_matches_gap_analysis():
    """числа разбора (скрипт flare.py разбора: σ корня 2-й ступени ГГ при τ 0,4 с развалом 296,4 МПа, 2883 ч; K_T - 269,6 МПа,
    5835 ч; pt2 при ρ 8500 со сдвигом +25 K - около 1,010)"""
    res, det = RC.variant(_r21(), dict(CALIB_FIX))
    s2 = det["gg_v35"]["stages"][1]
    assert s2["tau"] == 0.4 and not s2["cooled"] and s2["sigma_root_MPa"] == pytest.approx(296.4, abs=0.1)
    assert s2["life_h"] == pytest.approx(2884, rel=0.002)
    assert det["gg_v2"]["stages"][1]["sigma_root_MPa"] == pytest.approx(269.6, abs=0.1)
    assert det["gg_v2"]["stages"][1]["life_h"] == pytest.approx(5835, rel=0.002)
    assert det["pt_v35"]["alloy"] == "CM247LC" and det["pt_v35"]["stages"][1]["overspeed_ratio"] == pytest.approx(1.0095, abs=5e-4)
    assert res["record"]["passed"] and not res["v2"]["passed"] and not res["v35"]["passed"]
    assert {"creep_bl", "blade_pt"} <= {f["code"] for f in res["v35"]["failed"]}


def test_recheck_equals_funnel_l1_strength(monkeypatch):
    """правила v3.5 пересчёта = funnel_l1.strength на точке записи r21_j428 (диски - не сравниваются: в записи нет масс)"""
    v = _r21()
    monkeypatch.setattr(S3, "load_calib", lambda path=None: dict(CALIB_FIX))
    res, _ = RC.variant(v, dict(CALIB_FIX))
    wl, _ = RC.wheels(v)
    ccs = [dict(T01=T1 + 273.15, T02=T2 + 273.15, U2=U2, D2=D2, b2=b2, beta2b_deg=beta) for i, mat, U2, D2, b2, beta, T1, T2, _ in wl]
    g = dict(stages=[dict(mat=w[1]) for w in wl], tg=dict(D=0.4, h=0.1, U=400.0), mass=dict(tw=40.0, pt=60.0), blisk=[False],
             pt=dict(D=0.46, h=0.1))                                             # FIXTURE: диски
    sol = dict(n=v["n_rpm"], ccs=ccs, tm=v["meanline"]["turbine"], pm=v["meanline"]["power_turbine"])
    out, R = L1.strength(v["concept"], dict(n_pkg=RC._pt_rpm(v)), None, g, sol)
    mine = {r["code"]: r for r in R if not r["code"].startswith("disc")}
    rc = {f["code"]: f for f in res["v35"]["failed"]}
    for code, r in mine.items():
        assert (code in rc) == (not r["ok"]), code
        if code in rc:
            assert rc[code]["val"] == pytest.approx(r["val"], rel=1e-5) and rc[code]["lim"] == pytest.approx(r["lim"], rel=1e-5)


def test_recheck_committed_summary():
    p = os.path.join(HERE, "recheck_l1_rules_KV-3.json")
    if not os.path.isfile(p):
        pytest.skip("итог пересчёта не собран")
    d = json.load(open(p, encoding="utf-8"))
    assert d["summary"]["top50"]["record"]["n"] == 50 and d["summary"]["l3_v33"]["v35"]["n"] == 8 and d["summary"]["l3_v34"]["v35"]["n"] == 8
    assert {s["file"] for s in d["sources"]} >= {RC.TOP50} | {rel for _, rel in RC.CASES}
    assert set(d["summary"]["top50"]) == set(RC.SETS) and "v35_all" in RC.SETS


def test_recheck_main_reproduces_committed(tmp_path):
    """recheck_l1_rules.main (по умолчанию: закоммиченная калибровка) воспроизводит закоммиченный recheck_l1_rules_KV-3.json:
    summary, groups, calib и sources (без даты и sha256 кода)"""
    p = os.path.join(HERE, "recheck_l1_rules_KV-3.json")
    if not os.path.isfile(p):
        pytest.skip("итог пересчёта не собран")
    out = tmp_path / "rc.json"
    assert RC.main(["--out", str(out)]) == 0
    new, old = json.loads(out.read_text("utf-8")), json.load(open(p, encoding="utf-8"))
    for k in ("summary", "groups", "calib", "sources", "sets"):
        assert new[k] == old[k], k
    assert old["calib"]["all_wheels"] == {k: S3.load_calib()["reference"]["all_wheels"][k] for k in ("C_te", "k_hub")}


# =========================================================================== F. файлы задач L0 v3d -> L1 v3.5
def test_l0_v3d_profile_separate_from_v3():
    """v3d - только KV-3 с N и частями KV-3 v3, свой файл задач и своя папка итогов; записи v3 (jobs_l0_v3*.json, l0_aws_v3) не задеты"""
    import make_jobs_l0 as J0
    P3, P3d = J0.PROFILES["v3"], J0.PROFILES["v3d"]
    assert P3d["runs"] == [r for r in P3["runs"] if r[0] == "KV-3"] and P3d["shards"] == P3["shards"]
    assert P3d["file"] not in (P3["file"], J0.v3_kv1_profile(400000)["file"]) and P3d["out_dir"] == "l0_aws_v3d" != J0.V3_DIR
    P, S, M, jobs, merge = J0.build("v3d")
    assert len(merge) == 1 and "--out-dir routes/gtu/funnel/l0_aws_v3d " in merge[0] and "--kv KV-3 --n 200000 --shards 30" in merge[0]
    assert all(j["name"].startswith("l0-v3d-m") for j in jobs) and len(jobs) <= 6
    p = os.path.join(HERE, P3d["file"])
    if os.path.exists(p):                                                     # собранный файл - тот же, что сборка сейчас
        d = json.load(open(p, encoding="utf-8"))
        assert d["merge"]["commands"] == merge and [j["command"] for j in d["jobs"]] == [j["command"] for j in jobs]
        assert d["plan_check"]["exit_code"] == 0 and d["converge"] is None and "make_jobs_l1.py --v35" in d["merge"]["after"]


def test_l1_v35_refuses_without_input_or_calib(tmp_path, monkeypatch):
    """сборка jobs_l1_v35.json без отбора уровня 0 v3d или без калибровки 3D (или в другой базе) отказывает понятным текстом и
    файлов не пишет"""
    import make_jobs_l1 as J1
    P = J1.PROFILES["v35"]
    assert P["input"].startswith("routes/gtu/funnel/l0_aws_v3d/") and P["file"] == "jobs_l1_v35.json" != J1.PROFILES["v3"]["file"]
    out = os.path.join(HERE, P["file"])
    if not os.path.exists(os.path.join(GTU, os.pardir, os.pardir, P["input"])):
        before = os.path.exists(out)
        with pytest.raises(SystemExit) as e:
            J1.write_v35(str(tmp_path))
        assert "уровень 0 v3d ещё не посчитан" in str(e.value) and "make_jobs_l0.py --v3d" in str(e.value)
        assert os.path.exists(out) == before
    have = dict(P, input="routes/gtu/funnel/l0_aws_v3c/funnel_l0_select_KV-3_n200000.json")    # любой лежащий файл - только наличие
    assert J1.v35_ready(have) == (True, [])
    monkeypatch.setattr(S3, "load_calib", lambda path=None: None)
    ok, why = J1.v35_ready(have)
    assert not ok and "нет калибровки 3D" in why[0]
    monkeypatch.setattr(S3, "load_calib", lambda path=None: dict(CALIB_FIX, k_hub_basis="sigma"))
    ok, why = J1.v35_ready(have)
    assert not ok and "в базе 'sigma'" in why[0]


def test_l1_v35_builder_with_stub_input(tmp_path, monkeypatch):
    """ветка сборки L1 v3.5 при готовом входе (вход и plan - заглушки FIXTURE, файлы - во временной папке): вход l0_aws_v3d, свои
    имена задач и папка слияния aws/l1_v35, CalculiX лучших 300 - свой файл, калибровка 3D в файле задач"""
    import make_jobs_l0 as J0
    import make_jobs_l1 as J1
    monkeypatch.setattr(J1, "v35_ready", lambda P=None: (True, []))
    monkeypatch.setattr(J1, "entries_available", lambda inp: dict(n=3900, problems=[]))                 # FIXTURE: 3900 записей
    monkeypatch.setattr(J0, "plan_check", lambda path, out: dict(exit_code=0, lines=[], command="FIXTURE", runner_note=""))
    monkeypatch.setattr(J1, "HERE", str(tmp_path))
    doc, fj = J1.write_v35(str(tmp_path))
    assert (tmp_path / "jobs_l1_v35.json").exists() and (tmp_path / "jobs_l1_v35_fea.json").exists()
    assert doc["input"]["M"] == 3900 and doc["input"]["file"].endswith("l0_aws_v3d/funnel_l0_select_KV-3_n200000.json")
    assert all(j["name"].startswith("l1-v35-") or j["name"] == "l1-starts2x" for j in doc["jobs"])
    assert "--out-dir routes/gtu/funnel/aws/l1_v35 " in doc["merge"]["command"] and "aws/l1_v35_fea/" in doc["merge"]["final"]
    assert doc["calib"]["on"] and doc["calib"]["k_hub_basis"] == "yr" and "aws/l1_v35/funnel_l1_fea_cases.json" in fj["jobs"][0]["command"]
