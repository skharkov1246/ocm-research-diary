"""Правила прочности уровня 1 v3.5 (strength_l1_3d, funnel_l1.STRENGTH_V35) и их калибровка по 3D (calib_l1_from_3d.py), пересчёт
по готовым записям (recheck_l1_rules.py). Разбор отказов 3D L3 v3.3 (07.12.2026).

Проверки:
  D. корень пера: формула frame3 с сужением по положению ступени и (H2+H3)/2 повторяет frame3_fea_results.json на всех трёх ступенях
     frame3 (на 3-й - 468,79 МПа, то есть прежний K_T там, где он калиброван); сужение 0,7/0,6/0,4 и линейно для n ≠ 3; сплав
     лопаток СТ - как parts3d (печать -> mat_tw);
  B. СТ: разгон 120 % - по худшей по разгону ступени, длительная прочность - по худшей по ползучести (у прежнего кода - одна ступень);
  C. колёса компрессора: плотность сплава как 3D, σ0,2(T) никелевых и Al - как materials3d (оценка), без калибровки правила
     текучести ступицы и корня кромки выключены с пометкой; с калибровкой - пороги 1/k_hub и C_te·ρU2²(b2/D2)² sin β2л;
     калибровка по итогам 3D bfd5 и ef60 считает C и k_yr так же, как ручной расчёт по сетке 3D; полный итог содержит 4 колеса
     частей s004/s007 с теми же числами; одна деталь двух отборов (тот же вход 3D) - один раз; пометки артефактов - по таблице
     порогов и формул, исключающие пометки убирают колесо из оценки своей величины, поправка Ламе делит yr_3D цельного
     колеса (придуманные колёса - FIXTURE); оценка - наибольшее, не среднее; k_hub и правило yield_cN - в одной базе запасов
     (решение D2) при σ0,2(T1) (решение D3): на колесе оценки yr_L1·k_hub = yr_3D, калибровка в другой базе правило выключает;
     calib_l1_from_3d.main и recheck_l1_rules.main воспроизводят закоммиченные l1_calib_3d.json и recheck_l1_rules_KV-3.json;
  C3. дефекты проверки 09.12 (FIXTURE и мутации): (1) σ0,2 ступицы при T1 - в k_yr нет температурного множителя сплава; (2) у цельного
     колеса пик у ложного отверстия не исключается, а делится на множитель Ламе, исключается только пик, который сетка base
     завышает;
     (3) Al-колёса проверяются правилами yield_c и te_c по таблице σ0,2 materials3d.AL, калибровка даёт k_yr Al;
  C4. замечания проверки 09.12, круг 2: (1) класс колеса (двустороннее 1-й ступени / одностороннее) - в строках, by_class и
     k_hub_by_class, правило по классу - только по k_mode (справочно, набор v35_class), класс из funnel_l1 и записи; (2) несоответствие
     с вердиктом 3D L3 у цельных колёс - l3_gate, набор v35_l3raw, вердикт L3 с поправкой Ламе - reverdict_l3_solid.py; (3) константы -
     по сетке base (mesh_basis), исключение по сходимости - только если base завышает пик, недоразрешённый пик - с сетки fine и на
     разбор; (4) почти одинаковые колёса двух отборов - twin_of, 11 концепций и 22 разных колеса; (6) пометки ступицы - в точке
     наибольшего yield_ratio_avg; (8) запись колеса в одной базе σ0,2(T1); (9) отпечаток уровня 1 - по содержанию калибровки, не по
     дате;
  C5. замечания проверки 10.12, круг 3: (1) тепловой член σ_L1 = σ_мех + c_th·σ_th по сплаву (E и КТР - как 3D), c_th подобран
     внутри класса колеса, сдвиг сплава внутри класса уходит, перенос на класс и сплав без колёс оценки - пометка k_hub_transfer;
     (2) сборка L1 v3.5 отказывает до решения по l3_gate, набор v35_l3raw - только у цельных колёс; (3) k_hub_l3raw - по всем
     цельным колёсам, которые вердикт L3 судит по сырому yr (и hub_unconverged); (4) пик в середине пера - blade_mid_check и
     оценка blade_mid_est «не проверено»; (5) пометка сходимости в другой точке, чем пик запаса, - на разбор без поправки;
     (6) хэши и поправка узла; (8) модели evo не читают правила v3.5; (9) текст class_effect - из данных; (10) пик обода
     покрывает te_c;
  E. пересчёт записи r21_j428 совпадает с funnel_l1.strength на той же точке и с независимым расчётом разбора (296,4 МПа,
     ~2884 ч на 2-й ступени ГГ; pt2 1,0095).
Придуманные числа - FIXTURE (правило 18). ccx, gmsh и оптимизатор не нужны. Запуск: python3 -m pytest -q test_l1_v35.py
"""
import collections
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
import reverdict_l3_solid as RV  # noqa: E402
import strength_l1 as ST         # noqa: E402
import strength_l1_3d as S3      # noqa: E402

F3 = json.load(open(os.path.join(GTU, "frame3", "frame3_fea_results.json"), encoding="utf-8"))
CASES33 = os.path.join(GTU, "fea_mass", "fea3d_cases_l3_v33.json")
PARTIAL = [os.path.join(GTU, "fea_mass", "l3_v33_aws_partial", s, f"fea3d_l3v33_KV-3_n8_{s}of008.json.gz") for s in ("s004", "s007")]
FULL33 = os.path.join(GTU, "fea_mass", "l3_v33", "fea3d_results_l3_v33.json.gz")      # слитый итог 3D L3 v3.3 (bfd5)
FULL34 = os.path.join(GTU, "fea_mass", "l3_v34_choke", "fea3d_results_l3_v34_choke.json.gz")   # слитый итог 3D L3 v3.4 (ef60)
CASES34 = os.path.join(GTU, "fea_mass", "fea3d_cases_l3_v34_choke.json")
L2RES = os.path.join(HERE, "aws", "l2_v31", "funnel_l2_results.json")
CALIB_FIX = dict(C_te=150.0, k_hub=1.25, k_hub_basis="yr", k_hub_ys_T="T1", k_hub_model=S3.HUB_MODEL, c_th=0.0,
                 status="FIXTURE")                                                      # FIXTURE: придуманная калибровка (без теплового члена)
K_PARTIAL = (1.2112, 0.678, "l3_v33:r25_j1018/comp2")      # расчёт: k_hub, c_th и колесо оценки калибровки по 4 колёсам частей s004/s007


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
    assert S3.wheel_alloy("Al", "CM247LC") == ("Al", 2800.0, "al")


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
    ys_1 = S3.ys_wheel("in713c", T1)[0]                                         # σ0,2 при T входа (решение D3)
    assert y["lim"] == pytest.approx(1 / 1.25, rel=1e-5) and y["val"] == pytest.approx(w["vm_MPa"] / ys_1, rel=1e-5)
    assert w["T_hub_C"] == T1 and w["ys_hub_MPa"] == pytest.approx(ys_1, rel=1e-12) and w["group"] == "Ni"
    s_te = 150.0 * 8500.0 * U2 ** 2 * (b2 / D2) ** 2 * math.sin(math.radians(beta)) / 1e6
    assert t["val"] == pytest.approx(s_te, rel=1e-5) and t["lim"] == pytest.approx(S3.ys_wheel("in713c", T2)[0], rel=1e-5)
    assert not t["ok"]                                                           # широкое загнутое никелевое колесо - отказ
    for bad in (dict(CALIB_FIX, k_hub_ys_T="Tmean"), {k: v for k, v in CALIB_FIX.items() if k != "k_hub_ys_T"},
                dict(CALIB_FIX, k_hub_model="mech"), dict(CALIB_FIX, c_th=None)):
        wb, Rb = S3.wheel_rules(0, "Ni", "CM247LC", U2, D2, b2, beta, T1, T2, True, bad)   # калибровка при другой T σ0,2
        assert not any(r["code"] == "yield_c1" for r in Rb) and "правило выключено" in wb["rules_note"]
    T1t, T2t = 170.0, 340.0                                                     # FIXTURE: Ti64 горячей 2-й ступени
    wt, Rt = S3.wheel_rules(1, "Ti64", "CM247LC", 480.0, 0.47, 0.025, 45.0, T1t, T2t, False, CALIB_FIX)
    yt = next(r for r in Rt if r["code"] == "yield_c2")
    ys1, ysm = S3.ys_wheel("ti64", T1t)[0], S3.ys_wheel("ti64", 0.5 * (T1t + T2t))[0]
    assert yt["val"] == pytest.approx(wt["vm_MPa"] / ys1, rel=1e-5)                 # σ0,2 при T1 - и для Ti64 (откат к T_ср ловится)
    assert abs(yt["val"] - wt["vm_MPa"] / ysm) > 0.05 * yt["val"]
    assert wt["yield_ratio"] == pytest.approx(wt["vm_MPa"] / wt["ys_hub_MPa"], rel=1e-12)       # запись - в одной базе (T1)
    assert "ys_MPa" not in wt and "ys_in_data" not in wt and wt["ys_mean_MPa"] == pytest.approx(ysm, rel=1e-12)
    wc, Rc = S3.wheel_rules(1, "Ti64", "CM247LC", 480.0, 0.47, 0.025, 45.0, T1t, T2t, False, dict(CALIB_FIX, c_th=0.8))   # FIXTURE c_th
    yc = next(r for r in Rc if r["code"] == "yield_c2")
    th = S3.sigma_th("ti64", T1t, T2t, False)["sigma_th_MPa"]
    assert th > 0 and wc["sigma_th_MPa"] == pytest.approx(th, rel=1e-12) and wc["c_th"] == 0.8
    assert yc["val"] == pytest.approx((wc["vm_MPa"] + 0.8 * th) / ys1, rel=1e-5) and wc["sigma_L1_MPa"] == pytest.approx(wc["vm_MPa"] + 0.8 * th, rel=1e-12)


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


def _sigma_th_hand(alloy, T1, T2, solid):
    """тепловое окружное напряжение у расточки тонкого диска, МПа - независимо от strength_l1_3d: E и средний КТР от 20 °C -
    материал 3D (materials3d.for_part, *EXPANSION ZERO=20), Δε = α(T2)(T2−20) − α(T1)(T1−20), у отверстия E·Δε/2, у сплошного
    центра E·Δε/4, сжатие - 0"""
    sys.path.insert(0, os.path.join(GTU, "fea_mass"))
    import materials3d as M3
    m = M3.for_part(alloy)
    a = lambda T: M3.interp(m.alpha_tab, T) * 1e-6                            # noqa: E731
    de = a(T2) * (T2 - m.T_ref) - a(T1) * (T1 - m.T_ref)
    return m.E(0.5 * (T1 + T2)) / 1e6 * max(de, 0.0) * (0.25 if solid else 0.5)


def _by_hand(path, key, part_id, c_th=0.0):
    """C, k_yr и k по напряжениям по сетке и статике 3D, strength_l1.wheel, тепловой член (_sigma_th_hand, c_th) и σ0,2
    materials3d - независимо от calib_l1_from_3d"""
    sys.path.insert(0, os.path.join(GTU, "fea_mass"))
    import materials3d as M3
    r = next(x for x in _load3d(path) if x["key"] == key)
    p = next(x for x in r["parts"] if x["id"] == part_id)
    m, reg = p["mesh"], p["static"]["steps"][0]["regions"]
    assert p["static"]["steps"][0]["rpm_frac"] == 1.0
    U2 = math.pi * m["D2"] * p["rpm"] / 60
    rho = p["materials"]["BLADE"]["rho"]
    C = reg["blade"]["vm_peak_avg_MPa"] / (rho * U2 ** 2 * (m["b2"] / m["D2"]) ** 2 * math.sin(math.radians(m["beta2b"])) / 1e6)
    cases = CASES34 if "v34" in os.path.basename(path) else CASES33
    case = next(c for c in json.load(open(cases, encoding="utf-8"))["cases"] if c["key"] == r["key"])
    sc = case["strength"]["comp"][p["stage"] - 1]
    solid = case["concept"]["rotor_join"] in ("заодно", "сварка")
    w = ST.wheel("comp", p["alloy"] if p["alloy"] in ("Ti64", "Al") else "in713c", p["materials"]["HUB"]["rho"], U2, 20.0, solid=solid)
    a, rp = m["r_bore"], reg["hub"]["yield_at"]["r"]                          # точка наибольшего yield_ratio_avg ступицы
    lame = math.sqrt(1 + 3 * (a / rp) ** 4) if m["bore"] == "core" else 1.0      # Ламе по Мизесу у ложного отверстия цельного колеса
    cv = ((r.get("conv") or {}).get(part_id) or {}).get("vm_hub_avg")
    fine = 1.0 + cv if cv is not None and cv > 0.15 else 1.0                   # base занижает пик более чем на 15 % - пик сетки fine
    s_l1 = w["vm_MPa"] + c_th * _sigma_th_hand(p["alloy"], sc["T_in_C"], sc["T_out_C"], solid)
    k_yr = reg["hub"]["yield_ratio_avg"] / lame * fine / (s_l1 / M3.for_part(p["alloy"]).ys(sc["T_in_C"]))   # σ0,2 при T1
    return C, k_yr, reg["hub"]["vm_peak_avg_MPa"] / s_l1


def test_calib_from_partial_3d_by_hand():
    rows, src = CB.wheel_rows(PARTIAL, None)
    assert len(rows) == 4 and {r["key"] for r in rows} == {"r21_j428", "r25_j1018"}
    src_of = lambda r: PARTIAL[0] if r["key"] == "r21_j428" else PARTIAL[1]       # noqa: E731
    for row in rows:                                                          # строки до подбора - без теплового члена
        C, k_yr, k_s = _by_hand(src_of(row), row["key"], row["part"])
        assert row["blade"]["C"] == pytest.approx(C, rel=1e-4) and row["hub"]["k_L1"] == pytest.approx(k_s, rel=1e-4)
        assert row["hub"]["k_yr"] == pytest.approx(k_yr, rel=1e-4) and row["hub"]["c_th"] == 0.0
    doc = CB.calibrate(copy.deepcopy(rows), src)
    c = doc["c_th"]
    for row in doc["wheels"]:                                                 # после подбора - с тепловым членом c_th
        C, k_yr, k_s = _by_hand(src_of(row), row["key"], row["part"], c)
        assert row["hub"]["k_yr"] == pytest.approx(k_yr, rel=1e-4) and row["hub"]["k_L1"] == pytest.approx(k_s, rel=1e-4)
    assert doc["status"] == "предварительно, 4 колеса (2 варианта, 2 концепции, 4 разных колеса по выходу и ступице; l3_v33)"
    assert doc["n_wheels"] == 4
    # r21 comp1 - пик «ступицы» на ободе и не сошёлся по сетке; r21 comp2 - у ложного отверстия (поправка Ламе, сошёлся: +2,6 %) и
    # пик лопатки в середине пера (разбор: C 152/184/161/127)
    assert doc["C_te"] == pytest.approx(161.46, abs=0.01) and doc["C_te_from"] == "l3_v33:r25_j1018/comp1"
    used = [r for r in doc["wheels"] if CB._name(r) not in {e["wheel"] for e in doc["excluded"]["k_hub"]}]
    assert doc["k_hub"] == pytest.approx(max(_by_hand(src_of(r), r["key"], r["part"], c)[1] for r in used), rel=1e-4)
    assert doc["k_hub"] == pytest.approx(K_PARTIAL[0], abs=1e-4) and c == pytest.approx(K_PARTIAL[1], abs=1e-9)
    assert doc["k_hub_from"] == K_PARTIAL[2] and doc["k_hub_basis"] == "yr"
    assert doc["k_hub_ys_T"] == "T1" and doc["k_hub_model"] == S3.HUB_MODEL
    assert doc["reference"]["all_wheels"]["C_te"] == pytest.approx(184.12, abs=0.01)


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
    assert fl["r21_j428/comp2"] == {"bore_edge", "blade_mid"} and fl["r21_j428/comp1"] == {"bore_edge", "hub_underresolved", "hub_rim"}
    assert fl["r26_j53/comp1"] == {"bore_edge", "hub_underresolved", "hub_rim", "blade_mesh"} and fl["r14_j422/comp2"] == {"blade_mid"}
    assert fl["r25_j1018/comp2"] == set() and fl["r04_j3/comp2"] == {"bore_edge"}
    assert fl["r04_j3/comp1"] == fl["r26_j53/comp2"] == {"bore_edge", "hub_unconverged"}       # разбор: −50 и −43 % на fine
    assert fl["r14_j422/comp1"] == {"hub_underresolved", "hub_rim"}                             # Al: пик «ступицы» на ободе, +30 %
    assert all("bore_edge" in fl[f"{r['key']}/{r['part']}"] for r in rows if r["bore"] == "core")
    assert not any("bore_edge" in v for n, v in fl.items() if n.split("/")[0] in ("r01_j131", "r25_j1018", "r46_j764"))   # tie
    r = next(x for x in rows if x["key"] == "r04_j3" and x["part"] == "comp2")      # разбор: r/r_отв 2,241 -> Ламе 1,058
    assert r["hub"]["correction"] == pytest.approx(1.058, abs=5e-4)
    assert r["hub"]["yr_3d_corr"] == pytest.approx(r["hub"]["yr_3d"] / r["hub"]["correction"], rel=1e-4)


def _fx_mesh(bore="core", r_bore=0.01, r2=0.25):
    return dict(bore=bore, r_bore=r_bore, r2=r2)                               # FIXTURE: сетка колеса


def _fx_reg(r_hub, r_blade):
    return dict(hub=dict(at=dict(r=r_hub)), blade=dict(at=dict(r=r_blade)))   # FIXTURE: места пиков


def test_artifact_flags_table_fixture():
    """пометки - по таблице порогов и формул (ARTIFACTS), с порогом из неё; FIXTURE"""
    A = {a["code"]: a for a in CB.ARTIFACTS}
    assert set(A) == {"bore_edge", "hub_unconverged", "hub_underresolved", "hub_rim", "blade_mid", "blade_mesh"}
    assert A["bore_edge"]["action"] == "correct" and A["bore_edge"]["formula"] == "lame_mises" and A["bore_edge"]["when"] == "bore == core"
    assert (A["hub_unconverged"]["op"], A["hub_unconverged"]["lim"]) == ("<", -0.15) and A["hub_underresolved"]["lim"] == 0.15
    assert all(A[c]["action"] == "exclude" for c in ("hub_unconverged", "hub_rim", "blade_mid"))
    assert A["hub_underresolved"]["action"] == "correct" and A["hub_underresolved"]["review"] and A["blade_mesh"]["action"] == "note"
    assert {c: a["at"] for c, a in A.items()} == {"bore_edge": "yield_at", "hub_unconverged": "yield_at", "hub_underresolved": "yield_at",
                                                  "hub_rim": "yield_at", "blade_mid": "at", "blade_mesh": "at"}
    lim = {c: a["lim"] for c, a in A.items()}
    codes = lambda m, g, cv=None: {f["code"] for f in CB.artifact_flags(m, g, conv=cv)}   # noqa: E731
    assert codes(_fx_mesh(), _fx_reg(0.022, 0.249)) == {"bore_edge"}           # 2,2 r_отв у цельного колеса - поправка
    assert codes(_fx_mesh(), _fx_reg(0.050, 0.249)) == {"bore_edge"}           # 5 r_отв - тоже поправка (множитель около 1)
    assert codes(_fx_mesh("tie"), _fx_reg(0.010, 0.249)) == set()               # расточка стяжки - не ложное отверстие
    assert codes(_fx_mesh("tie"), _fx_reg(0.250, 0.249)) == {"hub_rim"}
    assert codes(_fx_mesh("tie"), _fx_reg(0.050, 0.120)) == {"blade_mid"}
    assert codes(_fx_mesh("tie"), _fx_reg(0.010, 0.25 * lim["blade_mid"])) == set()                 # «<» не включает порог
    assert codes(_fx_mesh("tie"), _fx_reg(0.25 * lim["hub_rim"], 0.249)) == {"hub_rim"}              # «>=» включает
    cv = lambda x: dict(vm_hub_avg=x)                                          # noqa: E731 - сходимость fine/base − 1 (FIXTURE)
    assert codes(_fx_mesh("tie"), _fx_reg(0.010, 0.249), cv(lim["hub_unconverged"])) == set()       # «<» не включает порог
    assert codes(_fx_mesh("tie"), _fx_reg(0.010, 0.249), cv(-0.151)) == {"hub_unconverged"}          # base завышает - исключение
    assert codes(_fx_mesh("tie"), _fx_reg(0.010, 0.249), cv(0.151)) == {"hub_underresolved"}         # base занижает - пик fine
    assert codes(_fx_mesh("tie"), _fx_reg(0.010, 0.249), cv(lim["hub_underresolved"])) == set()
    assert codes(_fx_mesh("tie"), _fx_reg(0.010, 0.249), {}) == set()                                # нет данных - нет пометки
    assert codes(_fx_mesh("tie"), _fx_reg(0.010, 0.249), dict(vm_blade_avg=0.19)) == {"blade_mesh"}   # только пометка
    f = CB.artifact_flags(_fx_mesh(), _fx_reg(0.250, 0.120))
    assert {(x["code"], x["affects"], x["action"]) for x in f} == {("bore_edge", "k_hub", "correct"), ("hub_rim", "k_hub", "exclude"),
                                                                    ("blade_mid", "C_te", "exclude")}
    tab = (dict(A["hub_rim"], lim=1.01),)                                       # порог берётся из таблицы, а не из кода
    assert CB.artifact_flags(_fx_mesh(), _fx_reg(0.250, 0.249), tab) == []
    tab = (dict(A["hub_unconverged"], lim=-0.5),)
    assert CB.artifact_flags(_fx_mesh(), _fx_reg(0.010, 0.249), tab, conv=cv(-0.3)) == []


def _fx_row(name, C, k_yr, k_L1, mesh, reg, conv=None, group="Ti64", cls="single", twin=None):
    """придуманное колесо калибровки (FIXTURE): k_yr - до поправки (как yr_3D/yr_L1 итога 3D); поправка - по пометкам таблицы;
    cls - класс колеса, twin - ключ почти одинаковых колёс (по умолчанию - своё имя)"""
    key, part = name.split("/")
    flags = CB.artifact_flags(mesh, reg, conv=conv)
    f = CB.correction(flags, "k_hub")
    return dict(cases_file="FIXTURE.json", run="FIXTURE", key=key, part=part, group=group, wheel_class=cls, twin_key=twin or name,
                bore=mesh.get("bore"), blade=dict(C=C),
                hub=dict(k_yr=k_yr / f if k_yr is not None else None, k_yr_raw=k_yr, k_L1=k_L1, k_L1_corr=k_L1 / f, correction=f,
                         yr_3d=k_yr, yr_3d_corr=k_yr / f if k_yr is not None else None),
                flags=flags)


def test_calibrate_excludes_flagged_takes_max_fixture():
    """исключённые колёса - не в оценке своей величины, но в файле со своими числами; оценка - наибольшее (не среднее); FIXTURE"""
    rows = [_fx_row("a/comp1", 140.0, 1.10, 1.25, _fx_mesh("tie"), _fx_reg(0.010, 0.249)),
            _fx_row("a/comp2", 120.0, 1.20, 1.30, _fx_mesh("tie"), _fx_reg(0.010, 0.248)),
            _fx_row("b/comp1", 130.0, 0.90, 0.95, _fx_mesh("tie"), _fx_reg(0.010, 0.247)),
            _fx_row("b/comp2", 300.0, 1.60, 1.70, _fx_mesh("tie"), _fx_reg(0.010, 0.120), dict(vm_hub_avg=-0.4)),   # не сошёлся + середина пера
            _fx_row("c/comp1", 200.0, 1.50, 1.40, _fx_mesh(), _fx_reg(0.250, 0.249)),     # пик «ступицы» на ободе: C - в оценке
            _fx_row("c/comp2", 160.0, None, 1.00, _fx_mesh("tie"), _fx_reg(0.010, 0.249), group="Al")]  # нет k_yr
    doc = CB.calibrate(copy.deepcopy(rows), [])
    assert doc["C_te"] == 200.0 and doc["C_te_from"] == "FIXTURE:c/comp1" and doc["n_used"]["C_te"] == 5
    assert doc["k_hub"] == 1.20 and doc["k_hub_from"] == "FIXTURE:a/comp2" and doc["n_used"]["k_hub"] == 3
    assert {e["wheel"]: e["value"] for e in doc["excluded"]["C_te"]} == {"FIXTURE:b/comp2": 300.0}
    assert {e["wheel"]: e["value"] for e in doc["excluded"]["k_hub"]} == {"FIXTURE:b/comp2": 1.60, "FIXTURE:c/comp1": pytest.approx(1.50, rel=1e-6)}
    assert doc["excluded"]["k_hub_no_value"] == ["FIXTURE:c/comp2"] and len(doc["wheels"]) == 6
    assert doc["reference"]["all_wheels"]["C_te"] == 300.0 and doc["reference"]["all_wheels"]["k_hub"] == 1.60
    assert doc["reference"]["stress_basis"]["k_L1_max_used"] == 1.30
    assert doc["status"].startswith("предварительно, 6 колёс (3 варианта") and doc["k_hub_ys_T"] == "T1"
    assert doc["by_group"]["Ti64"]["k_hub"] == 1.20 and doc["by_group"]["Al"]["k_hub"] is None


# =========================================================================== C3. дефекты проверки 09.12 (FIXTURE и мутации)
def test_d1_hub_ys_at_inlet_transfers_across_alloys_fixture():
    """дефект 1: σ0,2 правила и калибровки - при T1 (пик 3D ступицы у расточки - при T входа). Колёса Ti64 и никеля с одинаковым
    отношением напряжений 3D/L1 (1,30) и пиком при T1 дают одинаковый k_yr; при σ0,2(T_ср) Ti64 получил бы около 1,30·0,87, никель
    около 1,30·0,98 - k_hub по Ti64 был бы мягче 3D для никеля. FIXTURE"""
    T1, T2, k_s = 170.0, 340.0, 1.30                                            # FIXTURE: горячая 2-я ступень
    for mat, mat_tw in (("Ti64", "CM247LC"), ("Ni", "CM247LC"), ("Ni", "K418"), ("Al", "K418")):
        hy = S3.hub_yield_L1(mat, mat_tw, 450.0, T1, T2, True)
        assert hy["T_hub_C"] == T1 and hy["ys_hub_MPa"] == pytest.approx(S3.ys_wheel(hy["key"], T1)[0], rel=1e-12)
        yr3 = k_s * hy["sigma_L1_MPa"] / S3.ys_wheel(hy["key"], T1)[0]          # «3D»: σ_3D = 1,30·σ_L1, пик при T1
        assert yr3 / hy["yr_L1"] == pytest.approx(k_s, rel=1e-9), mat
    ti = S3.ys_wheel("ti64", T1)[0] / S3.ys_wheel("ti64", 0.5 * (T1 + T2))[0]
    ni = S3.ys_wheel("in713c", T1)[0] / S3.ys_wheel("in713c", 0.5 * (T1 + T2))[0]
    assert ti > 1.1 and ni < 1.03                                                # почему T_ср не переносилась между сплавами


def test_d1_k_yr_equals_stress_ratio_on_3d():
    """дефект 1 на итогах 3D: при σ0,2(T1) k_yr = k_L1 (после поправки Ламе) у Ti64, никеля и Al в пределах 0,5 % - температурного
    множителя сплава в k_yr нет (при T_ср у Ti64 было 0,86-0,88)"""
    rows, _ = CB.wheel_rows([FULL33, FULL34], None)
    for r in rows:
        if r["hub"].get("k_yr") is not None and abs(r["hub"]["T_at_C"] - r["T_in_C"]) < 1.0:
            assert r["hub"]["k_yr"] == pytest.approx(r["hub"]["k_L1_corr"], rel=5e-3), (r["run"], r["key"], r["part"])
    assert {r["group"] for r in rows if r["hub"].get("k_yr") is not None} == {"Ti64", "Ni", "Al"}


def test_d2_lame_correction_and_unconverged_exclusion_fixture():
    """дефект 2: пик у ложного отверстия цельного колеса не исключается, а делится на множитель Ламе по Мизесу √(1 + 3(a/r)⁴)
    (разбор: 2,027 -> 1,085; 2,241 -> 1,058; 2,005 -> 1,089; 2,129 -> 1,071); исключается только пик, который сетка base завышает
    (conv < −0,15); пик, который base занижает (conv > +0,15), берётся с сетки fine (×(1 + conv)) и идёт на разбор. FIXTURE"""
    for x, f in ((2.027, 1.085), (2.241, 1.058), (2.005, 1.089), (2.129, 1.071)):
        assert CB.lame_mises(x * 0.01, 0.01) == pytest.approx(f, abs=1e-3)
    assert CB.lame_mises(0.02, 0.01) == pytest.approx(math.sqrt(1 + 3 / 16), rel=1e-12) and CB.lame_mises(1.0, 0.01) == pytest.approx(1.0)
    rows = [_fx_row("t/comp2", 130.0, 1.30, 1.30, _fx_mesh("tie"), _fx_reg(0.010, 0.249), dict(vm_hub_avg=0.05)),
            _fx_row("n/comp2", 130.0, 1.44, 1.44, _fx_mesh(), _fx_reg(0.0224, 0.249), dict(vm_hub_avg=0.026), group="Ni"),
            _fx_row("u/comp2", 130.0, 1.50, 1.50, _fx_mesh(), _fx_reg(0.0201, 0.249), dict(vm_hub_avg=-0.43), group="Ni")]
    doc = CB.calibrate(copy.deepcopy(rows), [])
    f = CB.lame_mises(0.0224, 0.01)
    assert rows[1]["hub"]["correction"] == pytest.approx(f, rel=1e-5)          # множитель в пометке - 6 значащих цифр
    assert doc["k_hub"] == pytest.approx(1.44 / f, rel=1e-5) and doc["k_hub_from"] == "FIXTURE:n/comp2"   # с поправкой - в оценке
    assert {e["wheel"] for e in doc["excluded"]["k_hub"]} == {"FIXTURE:u/comp2"}                          # не сошёлся - исключён
    c = {e["wheel"]: e for e in doc["corrected"]["k_hub"]}
    assert set(c) == {"FIXTURE:n/comp2", "FIXTURE:u/comp2"} and c["FIXTURE:n/comp2"]["used"] and not c["FIXTURE:u/comp2"]["used"]
    assert doc["by_group"]["Ni"]["k_hub"] == pytest.approx(1.44 / f, rel=1e-5) and doc["by_group"]["Ti64"]["k_hub"] == 1.30


def test_d2_lame_on_3d_nickel_wheels():
    """дефект 2 на итогах 3D: сошедшиеся никелевые пики у ложного отверстия (r04_j3/comp2 +1,8 %, r21_j428/comp2 +2,6 %, r45_j93/comp2
    +0,4 %) - в оценке k_hub с поправкой Ламе, несошедшиеся (r04_j3/comp1 −50 %, r26_j53/comp2 −43 %) - исключены"""
    d = CB.calibrate(*CB.wheel_rows([FULL33, FULL34], None))
    ex = {e["wheel"]: e["flags"] for e in d["excluded"]["k_hub"]}
    used = {e["wheel"]: e for e in d["corrected"]["k_hub"] if e["used"]}
    assert {"l3_v33:r04_j3/comp2", "l3_v33:r21_j428/comp2", "l3_v34_choke:r45_j93/comp2"} <= set(used)
    assert "hub_unconverged" in ex["l3_v33:r04_j3/comp1"] and "hub_unconverged" in ex["l3_v33:r26_j53/comp2"]
    assert all(1.0 < e["factor"] < 1.09 for e in used.values())
    assert d["by_group"]["Ni"]["n_used_k_hub"] >= 3 and 1.15 < d["by_group"]["Ni"]["k_hub"] < 1.20       # c_th 0,796 (без него 1,30-1,40)


def test_d3_al_wheel_rules_and_table_fixture():
    """дефект 3: Al-колесо проверяется правилами yield_c и te_c; σ0,2 Al - таблица AL_YS = materials3d.AL (не проверено, оценка),
    за краем таблицы - крайнее значение, как 3D. FIXTURE"""
    sys.path.insert(0, os.path.join(GTU, "fea_mass"))
    import materials3d as M3
    assert [list(t) for t in S3.AL_YS] == [[float(a), float(b)] for a, b in M3.AL["ys_MPa"]]
    for T in (15.0, 20.0, 100.7, 150.0, 186.47, 230.0):
        assert S3.ys_wheel("al", T)[0] == pytest.approx(M3.for_part("Al").ys(T), rel=1e-12)
    assert "не проверено" in S3.ys_wheel("al", 100.0)[1] and "выше края таблицы" in S3.ys_wheel("al", 230.0)[1]
    U2, D2, b2, beta, T1, T2 = 513.7, 0.4846, 0.029, 46.3, 15.0, 186.47       # FIXTURE (около r01_j131 comp1)
    w, R = S3.wheel_rules(0, "Al", "CM247LC", U2, D2, b2, beta, T1, T2, False, CALIB_FIX)
    y = next(r for r in R if r["code"] == "yield_c1")
    t = next(r for r in R if r["code"] == "te_c1")
    assert w["alloy"] == "Al" and w["rho"] == 2800.0 and w["group"] == "Al" and "rules_note" not in w
    assert y["val"] == pytest.approx(w["vm_MPa"] / 340.0, rel=1e-5) and y["lim"] == pytest.approx(1 / 1.25, rel=1e-5)
    s_te = 150.0 * 2800.0 * U2 ** 2 * (b2 / D2) ** 2 * math.sin(math.radians(beta)) / 1e6
    assert t["val"] == pytest.approx(s_te, rel=1e-5) and t["lim"] == pytest.approx(M3.for_part("Al").ys(T2), rel=1e-5)


def test_d3_al_k_yr_in_calibration():
    """дефект 3 в калибровке: Al-колёса дают k_yr (разбор: r01_j131/comp1 при σ0,2(T1) = 340 МПа - около 1,08 без теплового члена,
    0,84 с ним); r14_j422/comp1 - пик «ступицы» на ободе, исключён"""
    d = CB.calibrate(*CB.wheel_rows([FULL33, FULL34], None))
    al = {f"{r['run']}:{r['key']}/{r['part']}": r for r in d["wheels"] if r["group"] == "Al"}
    assert len(al) == 4 and all(r["hub"]["k_yr"] is not None for r in al.values()) and not d["excluded"]["k_hub_no_value"]
    assert al["l3_v33:r01_j131/comp1"]["hub"]["k_yr"] == pytest.approx(1.1998 / (al["l3_v33:r01_j131/comp1"]["hub"]["sigma_L1_MPa"] / 340.0), rel=1e-4)
    r = al["l3_v33:r01_j131/comp1"]["hub"]
    assert r["k_yr_c0"] == pytest.approx(1.1998 / (r["sigma_mech_MPa"] / 340.0), rel=1e-4) and 1.05 < r["k_yr_c0"] < 1.11
    assert 0.80 < d["by_group"]["Al"]["k_hub"] < 0.88 and d["by_group"]["Al"]["n_used_k_hub"] == 2


def test_dedup_v33_v34_same_input():
    """колесо, посчитанное в двух отборах с тем же входом 3D (r01_j131/comp2, r21_j428/comp2: args_fp различаются только полем
    incidence None / 0,0), берётся один раз; повтор - в duplicates с совпадающей статикой"""
    dups = []
    rows, _ = CB.wheel_rows([FULL33, FULL34], None, duplicates=dups)
    assert len(rows) == 30 and len({r["input_fp"] for r in rows}) == 30
    assert {(d["dropped"]["run"], d["dropped"]["key"], d["dropped"]["part"]) for d in dups} == {
        ("l3_v34_choke", "r01_j131", "comp2"), ("l3_v34_choke", "r21_j428", "comp2")}
    assert all(d["same_static_100"] and d["kept"]["run"] == "l3_v33" and d["kept"]["args_fp"] != d["dropped"]["args_fp"] for d in dups)
    a34 = {c["key"]: c for c in json.load(open(CASES34, encoding="utf-8"))["cases"]}
    a33 = {c["key"]: c for c in json.load(open(CASES33, encoding="utf-8"))["cases"]}
    for k in ("r01_j131", "r21_j428"):
        x, y = a33[k]["wheel_args"]["2"]["args"], a34[k]["wheel_args"]["2"]["args"]
        assert {q for q in set(x) | set(y) if x.get(q) != y.get(q)} == {"incidence"}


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
    assert old["k_hub_basis"] == S3.HUB_BASIS and old["k_hub_ys_T"] == S3.HUB_YS_T
    assert old["status"] == ("предварительно, 30 колёс (16 вариантов, 11 концепций, 22 разных колеса по выходу и ступице; l3_v33, "
                             "l3_v34_choke)") and len(old["duplicates"]) == 2


def _wheel_3d(key, part_id, run="l3_v33"):
    """входы правила колеса - прямо из итога 3D и файла случаев (не из строк калибровки), и yr_3D ступицы"""
    full, cases = (FULL33, CASES33) if run == "l3_v33" else (FULL34, CASES34)
    r = next(x for x in _load3d(full) if x["key"] == key)
    p = next(x for x in r["parts"] if x["id"] == part_id)
    m, reg = p["mesh"], p["static"]["steps"][0]["regions"]
    case = next(c for c in json.load(open(cases, encoding="utf-8"))["cases"] if c["key"] == key)
    sc = case["strength"]["comp"][p["stage"] - 1]
    args = (p["stage"] - 1, sc["mat"], case["concept"]["mat_tw"], math.pi * m["D2"] * p["rpm"] / 60, m["D2"], m["b2"], m["beta2b"],
            sc["T_in_C"], sc["T_out_C"], case["concept"]["rotor_join"] in ("заодно", "сварка"))
    return args, reg["hub"]["yield_ratio_avg"]


def test_hub_rule_and_calib_same_basis():
    """решения D2, D3: правило yield_cN и k_hub - в базе запасов при σ0,2(T1). На колесе оценки yr_L1·k_hub = yr_3D (после поправки
    Ламе; правило даёт ровно yr_3D <= 1), на остальных колёсах оценки - всех сплавов - yr_L1·k_hub >= yr_3D; калибровка в другой
    базе или при другой температуре σ0,2 правило текучести выключает (FIXTURE). Калибровка - свежая (calib_l1_from_3d по итогам bfd5
    и ef60), закоммиченная с ней сверяется в test_calib_committed_matches_rebuild"""
    d = CB.calibrate(*CB.wheel_rows([FULL33, FULL34], L2RES))
    assert d["k_hub_basis"] == S3.HUB_BASIS == "yr" and d["k_hub_ys_T"] == S3.HUB_YS_T == "T1"
    excl = {e["wheel"] for e in d["excluded"]["k_hub"]} | set(d["excluded"]["k_hub_no_value"])
    rows = {CB._name(r): r for r in d["wheels"]}
    used = [n for n in rows if n not in excl]
    assert len(used) == d["n_used"]["k_hub"] >= 3 and d["k_hub_from"] in used
    assert {rows[n]["group"] for n in used} == {"Ti64", "Ni", "Al"}
    for name in used:
        run, kp = name.split(":")
        args, yr3 = _wheel_3d(*kp.split("/"), run=run)
        yr3c = yr3 / rows[name]["hub"]["correction"]
        k = args[0]
        w, R = S3.wheel_rules(*args, d, t_ti_max=427.0, k_mode="common")          # база калибровки - общий k_hub
        y = next(r for r in R if r["code"] == f"yield_c{k + 1}")
        assert y["lim"] == pytest.approx(1.0 / d["k_hub"], rel=1e-5) and y["val"] == pytest.approx(w["yield_ratio"], rel=1e-5)
        wd, Rd = S3.wheel_rules(*args, d, t_ti_max=427.0)                          # действующий режим (l3_gate c): цельные - k_hub_l3raw
        kd = d["l3_gate"]["k_hub_l3raw"] if args[9] else d["k_hub"]
        assert next(r for r in Rd if r["code"] == f"yield_c{k + 1}")["lim"] == pytest.approx(1.0 / kd, rel=1e-5), name
        assert wd["k_hub_used"] == kd and wd["yield_ratio"] == w["yield_ratio"]
        assert y["val"] == pytest.approx(rows[name]["hub"]["yr_L1"], rel=1e-4), name    # правило = калибровка (одна функция, T1)
        assert w["yield_ratio"] == pytest.approx(w["sigma_L1_MPa"] / w["ys_hub_MPa"], rel=1e-12) and "ys_MPa" not in w
        assert w["sigma_L1_MPa"] == pytest.approx(w["vm_MPa"] + d["c_th"] * w["sigma_th_MPa"], rel=1e-12) and w["c_th"] == d["c_th"]
        assert w["hub_ratio_3d"] == pytest.approx(w["yield_ratio"] * d["k_hub"], rel=1e-12)
        if name == d["k_hub_from"]:
            assert w["hub_ratio_3d"] == pytest.approx(yr3c, rel=1e-4)
        else:
            assert w["hub_ratio_3d"] >= yr3c * (1 - 1e-4), name
    run, kp = d["k_hub_from"].split(":")
    args, _ = _wheel_3d(*kp.split("/"), run=run)
    for bad in (dict(d, k_hub_basis="sigma"), dict(d, k_hub_basis=None), dict(d, k_hub_ys_T="Tmean"), dict(d, k_hub_ys_T=None),
                dict(d, k_hub_model=None), dict(d, k_hub_model="mech"), dict(d, c_th=None)):
        w, R = S3.wheel_rules(*args, bad, t_ti_max=427.0)
        assert not any(r["code"].startswith("yield_c") for r in R) and any(r["code"].startswith("te_c") for r in R)
        assert "правило выключено" in w["rules_note"] and "hub_ratio_3d" not in w


def test_calib_dedup_flags_and_reference():
    dups = []
    rows, src = CB.wheel_rows(PARTIAL + PARTIAL[:1], None, duplicates=dups)    # повтор файла - колёса один раз
    assert len(rows) == 4 and len(dups) == 2 and all(d["same_static_100"] for d in dups)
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


# =========================================================================== C4. замечания проверки 09.12, круг 2
def _calib_full():
    return CB.calibrate(*CB.wheel_rows([FULL33, FULL34], None))


def test_r1_wheel_class_in_calibration():
    """замечание 1 (круг 2) и 1 (круг 3): разброс k_yr - класс колеса (двустороннее 1-й ступени / одностороннее) и тепловое
    напряжение по сплаву; с тепловым членом k_yr собирается по классу: Al-колёса оценки - только двусторонние, Ni - только
    односторонние; общий k_hub к двусторонним строже 3D в 1,40-1,46 раза (k_hub_by_class - справочно, правило - общий k_hub)"""
    d = _calib_full()
    rows = {CB._name(r): r for r in d["wheels"]}
    assert all(r["wheel_class"] == ("double" if r["double_sided"] else "single") for r in rows.values())
    assert all(r["wheel_class"] == "single" for r in rows.values() if r["part"] != "comp1")
    assert all(r["t_back_r2"] < 0.055 for r in rows.values() if r["wheel_class"] == "double")          # общий диск тоньше
    dbl, sgl = d["by_class"]["double"]["k_yr_used"], d["by_class"]["single"]["k_yr_used"]
    assert dbl["max"] < 0.9 and sgl["min"] > 1.15 and dbl["n"] == 5 and sgl["n"] == 14
    kc = d["k_hub_by_class"]
    assert kc["single"]["k_hub"] == d["k_hub"] and kc["double"]["k_hub"] == pytest.approx(0.8539, abs=1e-3)
    assert kc["double"]["k_hub_from"] == "l3_v34_choke:r50_j484/comp1"
    assert (kc["double"]["n_used"], kc["double"]["n_used_distinct"]) == (5, 4) and kc["double"]["groups_used"] == {"Al": 2, "Ti64": 3}
    assert kc["double"]["over_common"][0] == pytest.approx(1.397, abs=1e-3) and kc["double"]["over_common"][1] == pytest.approx(1.463, abs=1e-3)
    assert d["by_group"]["Al"]["classes_used_k_hub"] == ["double"] and d["by_group"]["Ni"]["classes_used_k_hub"] == ["single"]
    assert d["k_hub_from_class"] == "single" and S3.HUB_K_MODE == "l3raw_solid" and "не по сплаву" not in d["class_effect"]


def test_r1_hub_k_by_class_fixture():
    """правило по классу колеса - только при k_mode "by_class" (по умолчанию - общий k_hub); класс не задан или его нет в
    калибровке - общий. FIXTURE"""
    cal = dict(CALIB_FIX, k_hub_by_class=dict(double=dict(k_hub=1.05), single=dict(k_hub=1.25)))      # FIXTURE
    args = (0, "Ti64", "CM247LC", 450.0, 0.47, 0.025, 45.0, 15.0, 160.0, False, cal)
    def y(**kw):
        w, R = S3.wheel_rules(*args, **kw)
        return w, next(r for r in R if r["code"] == "yield_c1")
    assert y(double_sided=True)[1]["lim"] == pytest.approx(1 / 1.25, rel=1e-5)                  # по умолчанию - общий
    w, r = y(double_sided=True, k_mode="by_class")
    assert r["lim"] == pytest.approx(1 / 1.05, rel=1e-5) and w["k_hub_used"] == 1.05 and w["wheel_class"] == "double"
    assert w["hub_ratio_3d"] == pytest.approx(w["yield_ratio"] * 1.05, rel=1e-12)
    assert y(double_sided=False, k_mode="by_class")[1]["lim"] == pytest.approx(1 / 1.25, rel=1e-5)
    w, r = y(double_sided=None, k_mode="by_class")
    assert r["lim"] == pytest.approx(1 / 1.25, rel=1e-5) and "не задан" in w["k_hub_used_basis"]
    w, r = S3.wheel_rules(*args[:-1], CALIB_FIX, double_sided=True, k_mode="by_class")                # класса нет в калибровке
    assert w["k_hub_used"] == 1.25 and "нет" in w["k_hub_used_basis"]
    with pytest.raises(ValueError):
        S3.wheel_rules(*args, k_mode="FIXTURE")


def test_r1_class_from_record_matches_inlet():
    """класс колеса пересчёта (wheel_args double_sided или dbl одномерной ступени) = вход «двух» и 1-я ступень - у всех записей"""
    d50 = json.load(open(os.path.join(RC.REPO, RC.TOP50), encoding="utf-8"))["selected"]
    cases = json.load(open(CASES33, encoding="utf-8"))["cases"] + json.load(open(CASES34, encoding="utf-8"))["cases"]
    n = 0
    for v in d50 + cases:
        wl, _ = RC.wheels(v)
        for x in wl:
            assert x[9] == (x[0] == 0 and v["concept"]["inlet"] == "двух"), (v.get("key"), x[0])
            n += x[9]
    assert n == 34 + 5 + 5                                                     # top50: 34 двухвходовых; L3 v3.3 и v3.4 - по 5


def test_r1_recheck_v35_class_set_fixture():
    """набор v35_class пересчёта судит двустороннее колесо по k_hub своего класса, v35 - по общему. FIXTURE: общий k_hub 5 (предел
    0,2 - отказ), двусторонних 0,5 (предел 2 - проходит)"""
    v = next(c for c in json.load(open(CASES33, encoding="utf-8"))["cases"] if c["concept"]["inlet"] == "двух")
    cal = dict(CALIB_FIX, k_hub=5.0, k_hub_by_class=dict(double=dict(k_hub=0.5), single=dict(k_hub=5.0)))     # FIXTURE
    res, _ = RC.variant(v, cal, None)
    codes = lambda s: {f["code"] for f in res[s]["failed"]}                                    # noqa: E731
    assert "yield_c1" in codes("v35") and "yield_c1" not in codes("v35_class") and "yield_c2" in codes("v35_class")


def test_r1_r2_recheck_alternatives_committed():
    """наборы пересчёта k_hub: действующий v35 (l3_gate вариант c - у цельных колёс k_hub_l3raw) против справочных: общий k_hub
    (v35_common, варианты a и b) - у двусторонних колёс top50 отказов yield_c 23 против 20, у колёс на стяжке те же, у цельных
    v35 не мягче; k_hub по классу (v35_class) - у двусторонних 6, у односторонних те же, что общий"""
    d = json.load(open(os.path.join(HERE, "recheck_l1_rules_KV-3.json"), encoding="utf-8"))
    a = d["alternatives"]["top50"]
    assert a["v35"]["yield_c_checked_by_class"] == {"double": 34, "single": 65}
    assert a["v35"]["yield_c_fail_by_class"] == {"double": 23, "single": 61}
    assert a["v35_common"]["yield_c_fail_by_class"] == {"double": 20, "single": 59} and a["v35_class"]["yield_c_fail_by_class"]["double"] == 6
    assert a["v35"]["yield_c_checked_by_join"] == {"solid": 34, "tie": 65}
    for g in ("top50", "l3_v33", "l3_v34"):
        x = d["alternatives"][g]
        assert x["v35_class"]["yield_c_fail_by_class"]["single"] == x["v35_common"]["yield_c_fail_by_class"]["single"]
        for c, n in x["v35_common"]["yield_c_fail_by_class"].items():
            assert x["v35"]["yield_c_fail_by_class"][c] >= n >= x["v35_class"]["yield_c_fail_by_class"].get(c, 0)
        assert x["v35_common"]["yield_c_fail_by_join"].get("tie", 0) == x["v35"]["yield_c_fail_by_join"].get("tie", 0)
        assert x["v35"]["yield_c_fail_by_join"].get("solid", 0) >= x["v35_common"]["yield_c_fail_by_join"].get("solid", 0)
    cal = S3.load_calib()
    assert d["calib"]["l3raw"]["k_hub"] == cal["l3_gate"]["k_hub_l3raw"] and d["calib"]["k_hub_by_class"]["double"] == cal["k_hub_by_class"]["double"]["k_hub"]
    assert "цельные" in d["calib"]["l3raw"]["applies_to"] and d["calib"]["k_hub_model"] == S3.HUB_MODEL and d["calib"]["c_th"] == cal["c_th"]
    assert d["calib"]["l3raw"]["in_sets"] == ["v35"] and d["calib"]["k_hub_mode"] == "l3raw_solid"


def ex_flags(d, name):
    return next((e["flags"] for e in d["excluded"]["k_hub"] if e["wheel"] == name), [])


def test_r2_l3_gate_on_3d():
    """замечание 2 (круг 2) и 3 (круг 3): вердикт 3D L3 судит цельные колёса по сырому yr - цельное колесо на пределе правила v3.5
    даёт в 3D yr = множитель Ламе 1,058-1,089; k_hub в базе вердикта L3 (без поправки Ламе) - наибольшее k_yr_raw по всем цельным
    колёсам, которые вердикт L3 судит по сырому yr, и с пометкой hub_unconverged (1,2653, l3_v34_choke:r26_j53/comp2), без пиков на
    ободе"""
    d = _calib_full()
    g = d["l3_gate"]
    rows = {CB._name(r): r for r in d["wheels"]}
    excl = {e["wheel"] for e in d["excluded"]["k_hub"]}
    assert g["factor_range"][0] == pytest.approx(1.05784, abs=1e-5) and g["factor_range"][1] == pytest.approx(1.08883, abs=1e-5)
    for x in g["solid_wheels"]:
        r = rows[x["wheel"]]
        assert r["bore"] == "core" and r["hub"]["yr_3d"] / r["hub"]["yr_3d_corr"] == pytest.approx(x["factor"], rel=1e-4)
        if x["used"]:                                                          # правило на пределе -> 3D без поправки > 1
            assert r["hub"]["k_yr_raw"] / r["hub"]["k_yr"] == pytest.approx(x["factor"], rel=1e-4) and x["factor"] > 1.05
    sw = {x["wheel"] for x in g["solid_wheels"]}
    assert sw == {n for n, r in rows.items() if r["bore"] == "core" and "hub_rim" not in {f["code"] for f in r["flags"]}}
    assert any("hub_unconverged" in x["flags"] for x in g["solid_wheels"])                # несошедшиеся - в базе L3
    raw = max(rows[n]["hub"]["k_yr_raw"] for n in sw)
    assert g["k_hub_l3raw"] == pytest.approx(raw, rel=1e-6) == 1.2653 and g["k_hub_l3raw_from"] == "l3_v34_choke:r26_j53/comp2"
    assert "hub_unconverged" in ex_flags(d, g["k_hub_l3raw_from"])
    assert raw > max(rows[n]["hub"]["k_yr_raw"] for n in sw if n not in excl)            # без несошедшихся было бы мягче
    assert g["decided"] and g["decision_code"] == CB.L3_GATE_DECISION == "c" and "принято как рекомендованное (10.12.2026)" in g["decision"]
    assert [o[:2] for o in g["options"]] == ["a:", "b:", "c:"] and g["option_codes"] == list(CB.L3_GATE_OPTIONS)
    assert "l3raw_solid" in g["options"][2] and "цельные" in g["applies_to"] and g["k_modes"]["c"] == ["l3raw_solid"]
    assert "только вариант b" in g["lame_note"] and "смягчается до общего k_hub (вариант a)" in g["lame_note"]


def test_r2_reverdict_solid_fixture():
    """вердикт L3 цельного колеса с поправкой Ламе (reverdict_l3_solid): пик ступицы у ложного отверстия делится на множитель - тем
    же post3d.verdict отказ по осреднённому пику уходит; колесо со стяжкой не трогается; деталь итога не меняется. FIXTURE"""
    sys.path.insert(0, os.path.join(GTU, "fea_mass"))
    import post3d as Q
    reg = dict(hub=dict(yield_ratio_avg=1.05, yield_ratio_node=1.2, at=dict(r=0.022), yield_at=dict(r=0.022)),
               blade=dict(yield_ratio_avg=0.9, yield_ratio_node=0.95, at=dict(r=0.249), yield_at=dict(r=0.249)))   # FIXTURE
    part = dict(role="comp", kind="wheel", id="comp2", status="ok", mesh=dict(bore="core", r_bore=0.01, r2=0.25),
                static=dict(steps=[dict(rpm_frac=1.0, regions=reg, yield_ratio_avg_max=1.05, yield_ratio_node_max=1.2)]))
    assert Q.verdict(part)[0] == "отказ"
    q, k = RV.corrected_part(part, {})
    assert k == pytest.approx(CB.lame_mises(0.022, 0.01), rel=1e-5)
    assert q["static"]["steps"][0]["yield_ratio_avg_max"] == pytest.approx(1.05 / k, rel=1e-5)
    qh = q["static"]["steps"][0]["regions"]["hub"]                            # поправка - и осреднённого пика, и узла
    assert qh["yield_ratio_avg"] == pytest.approx(1.05 / k, rel=1e-5) and qh["yield_ratio_node"] == pytest.approx(1.2 / k, rel=1e-5)
    assert q["static"]["steps"][0]["yield_ratio_node_max"] == pytest.approx(1.2 / k, rel=1e-5)
    assert Q.verdict(q)[0] == "условно"                                       # узел 1,2/1,083 > 1 - местная пластичность
    assert part["static"]["steps"][0]["regions"]["hub"]["yield_ratio_avg"] == 1.05
    tie = copy.deepcopy(part)
    tie["mesh"]["bore"] = "tie"
    assert RV.corrected_part(tie, {}) == (None, None)


def test_r2_reverdict_solid_on_3d_and_committed(tmp_path):
    """на итогах bfd5 и ef60: 12 цельных колёс, сырой вердикт post3d = записанному, с поправкой Ламе вердикт не меняется (r04_j3/comp2
    1,170 -> 1,106 - всё равно > 1); закоммиченный reverdict_l3_solid_KV-3.json = пересборка"""
    out = tmp_path / "rv.json"
    assert RV.main(["--out", str(out)]) == 0
    d = json.loads(out.read_text("utf-8"))
    assert d["n_parts"] == 12 and d["n_raw_differs_from_recorded"] == 0 and d["n_changed"] == 0
    assert d["n_distinct"] == 11 and d["n_duplicates"] == 1 and d["applied_to_l3"] is RV.APPLIED_TO_L3 is False
    assert d["duplicates"] == [dict(part="l3_v34_choke:r21_j428/comp2", duplicate_of="l3_v33:r21_j428/comp2", input_fp="92d39c1a5b737359")]
    assert sum(1 for x in d["parts"] if not x["duplicate_of"]) == 11 == len({x["input_fp"] for x in d["parts"]})
    p = {f"{x['run']}:{x['key']}/{x['part']}": x for x in d["parts"]}
    x = p["l3_v33:r04_j3/comp2"]
    assert x["yr_hub_corrected"] == pytest.approx(1.1701 / 1.05784, rel=1e-4) and x["verdict_corrected"] == "отказ"
    c = json.load(open(os.path.join(HERE, "reverdict_l3_solid_KV-3.json"), encoding="utf-8"))
    for k in ("parts", "n_parts", "n_distinct", "duplicates", "n_corrected", "n_changed", "changed", "sources", "criteria", "correction",
              "applied_to_l3"):
        assert d[k] == c[k], k


def test_r3_mesh_basis_on_3d():
    """замечания 3 и 10: константы - по пикам сетки base, как вердикт 3D; по пикам fine у тех же колёс k_hub выше на 6,2 %, C_te - на
    11,5 %; сходимость пика ступицы у всех колёс оценки положительна; исключение по сходимости - только если base завышает пик"""
    d = _calib_full()
    mb = d["mesh_basis"]
    assert mb["basis"] == "base" and mb["k_hub_fine"] == pytest.approx(1.2676, abs=2e-4) and mb["k_hub_fine_from"] == "l3_v33:r08_j2187/comp2"
    assert mb["C_te_fine"] == pytest.approx(183.5, abs=0.1) and mb["C_te_fine_from"] == "l3_v33:r25_j1018/comp1"
    assert mb["conv_hub_used"]["n_positive"] == mb["conv_hub_used"]["n"] == 19 and mb["conv_blade_used"]["n_positive"] == 21
    ex = {e["wheel"]: e["flags"] for e in d["excluded"]["k_hub"]}
    for r in d["wheels"]:
        c, n = r["hub"]["conv_fine"], CB._name(r)
        if c > 0.15:                                                           # base занижает: не исключается за сходимость
            assert "hub_unconverged" not in ex.get(n, []) and "hub_underresolved" in {f["code"] for f in r["flags"]}
            assert r["hub"]["k_yr"] == pytest.approx(r["hub"]["k_yr_raw"] / CB.correction(r["flags"], "k_hub", skip=("fine_mesh",))
                                                     * (1 + c), rel=1e-4)
        elif c < -0.15:
            assert "hub_unconverged" in ex[n]
    assert {x["wheel"] for x in d["review"]} == {CB._name(r) for r in d["wheels"] if r["hub"]["conv_fine"] > 0.15}
    assert "верхняя оценка" not in d["how"] and "сетке base" in d["how"]


def test_r3_underresolved_hub_kept_scaled_fixture():
    """пик ступицы, который сетка base занижает больше чем на 15 %, - худший случай: колесо остаётся в оценке с пиком сетки fine и
    идёт на разбор; пик, который base завышает, - исключается. FIXTURE"""
    rows = [_fx_row("a/comp2", 130.0, 1.30, 1.30, _fx_mesh("tie"), _fx_reg(0.010, 0.249), dict(vm_hub_avg=0.05)),
            _fx_row("b/comp2", 130.0, 1.20, 1.20, _fx_mesh("tie"), _fx_reg(0.010, 0.249), dict(vm_hub_avg=0.20)),
            _fx_row("c/comp2", 130.0, 1.50, 1.50, _fx_mesh("tie"), _fx_reg(0.010, 0.249), dict(vm_hub_avg=-0.20))]
    doc = CB.calibrate(copy.deepcopy(rows), [])
    assert doc["k_hub"] == pytest.approx(1.20 * 1.20, rel=1e-5) and doc["k_hub_from"] == "FIXTURE:b/comp2"
    assert {e["wheel"] for e in doc["excluded"]["k_hub"]} == {"FIXTURE:c/comp2"} and [x["wheel"] for x in doc["review"]] == ["FIXTURE:b/comp2"]


def test_r4_twins_concepts_distinct():
    """замечание 4: 8 колёс v3.4 - почти копии v3.3 (та же концепция: выход и ступица, частота, сплав, расточка, поле температур;
    различаются углы входа) - twin_of; в данных 11 концепций и 22 разных колеса; Al-группа k_hub - одно колесо"""
    rows, _ = CB.wheel_rows([FULL33, FULL34], None)
    tw = {CB._name(r): r["twin_of"] for r in rows if r["twin_of"]}
    assert set(tw) == {f"l3_v34_choke:{k}" for k in ("r01_j131/comp1", "r14_j422/comp1", "r14_j422/comp2", "r21_j428/comp1",
                                                     "r25_j1018/comp1", "r25_j1018/comp2", "r26_j53/comp1", "r26_j53/comp2")}
    assert all(v == k.replace("l3_v34_choke", "l3_v33") for k, v in tw.items())
    m33 = {f"{v['key']}/{p['id']}": p for v in _load3d(FULL33) for p in v["parts"]}
    m34 = {f"{v['key']}/{p['id']}": p for v in _load3d(FULL34) for p in v["parts"]}
    for k in tw:
        a, b = m33[k.split(":")[1]], m34[k.split(":")[1]]
        assert {q for q in ("D2", "b2", "beta2b", "bore", "r_bore", "r2", "t_back", "double_sided") if a["mesh"][q] != b["mesh"][q]} == set()
        assert a["T_field"]["spec"] == b["T_field"]["spec"] and (a["mesh"]["beta1h"], a["mesh"]["beta1s"]) != (b["mesh"]["beta1h"], b["mesh"]["beta1s"])
    d = CB.calibrate(rows, [])
    assert (d["n_concepts"], d["n_distinct_wheels"]) == (11, 22) and d["by_group"]["Al"]["n_used_k_hub_distinct"] == 1
    assert d["n_used"]["C_te_distinct"] < d["n_used"]["C_te"] and d["n_used"]["k_hub_distinct"] < d["n_used"]["k_hub"]


def test_r6_hub_flags_at_yield_peak():
    """замечание 6: пометки ступицы (bore_edge, hub_rim, сходимость) - в точке наибольшего yield_ratio_avg (по нему калибруется
    k_hub), лопатки - в пике Мизеса (по нему C). FIXTURE и итоги 3D (сегодня точки ступицы совпадают)"""
    reg = dict(hub=dict(at=dict(r=0.250), yield_at=dict(r=0.022)), blade=dict(at=dict(r=0.120), yield_at=dict(r=0.249)))   # FIXTURE
    f = {x["code"]: x for x in CB.artifact_flags(_fx_mesh(), reg)}
    assert set(f) == {"bore_edge", "blade_mid"} and f["bore_edge"]["at"] == "yield_at"
    assert f["bore_edge"]["factor"] == pytest.approx(CB.lame_mises(0.022, 0.01), rel=1e-5)
    reg2 = dict(hub=dict(at=dict(r=0.022), yield_at=dict(r=0.250)), blade=dict(at=dict(r=0.249), yield_at=dict(r=0.120)))
    assert {x["code"] for x in CB.artifact_flags(_fx_mesh(), reg2)} == {"bore_edge", "hub_rim"}
    rows = {CB._name(r): r for r in CB.wheel_rows([FULL33, FULL34], None)[0]}
    assert all(r["hub"]["at_r_r2"] == r["hub"]["vm_peak_at_r_r2"] for r in rows.values())
    r = rows["l3_v33:r08_j2187/comp1"]                                        # пик Мизеса лопатки в середине пера, пик запаса - у кромки
    assert r["blade"]["at_r_r2"] < 0.4 and r["blade"]["yield_at_r_r2"] > 0.99 and r["blade"]["C_at_yield"] == pytest.approx(137.0, abs=0.1)
    assert "blade_mid" in {x["code"] for x in r["flags"]}


def test_r9_l1_code_sha_by_calib_content(tmp_path, monkeypatch):
    """замечание 9: отпечаток уровня 1 зависит от полей калибровки, которые читают правила, а не от даты сборки и sha256 кода"""
    c = S3.load_calib()
    fp = S3.calib_fingerprint(c)
    assert S3.calib_fingerprint(dict(c, date="2000-01-01", code=[], status="FIXTURE", wheels=[])) == fp
    for k, v in (("k_hub", c["k_hub"] + 1e-4), ("C_te", c["C_te"] + 1.0), ("k_hub_ys_T", "Tmean"), ("artifacts", []),
                 ("k_hub_by_class", None), ("c_th", c["c_th"] + 1e-3), ("k_hub_model", "mech"), ("l3_gate", None),
                 ("blade_mid_check", None), ("thermal", None)):
        assert S3.calib_fingerprint(dict(c, **{k: v})) != fp, k
    sha0 = L1.code_sha()
    p = tmp_path / "c.json"
    p.write_text(json.dumps(dict(c, date="2000-01-01", code=[])), encoding="utf-8")
    monkeypatch.setattr(L1, "CALIB_3D", str(p))
    assert L1.code_sha() == sha0
    p.write_text(json.dumps(dict(c, k_hub=1.0)), encoding="utf-8")
    assert L1.code_sha() != sha0


# =========================================================================== C5. замечания проверки 10.12, круг 3
def test_r3c1_thermal_tables_as_3d():
    """E и средний КТР теплового члена - таблицы 3D: Al - materials3d.AL, Ti64 и никелевые - materials.json (как materials3d)"""
    sys.path.insert(0, os.path.join(GTU, "fea_mass"))
    import materials3d as M3
    assert [list(t) for t in S3.AL_E_GPA] == [[float(a), float(b)] for a, b in M3.AL["E_GPa"]]
    assert [list(t) for t in S3.AL_ALPHA_1E6] == [[float(a), float(b)] for a, b in M3.AL["alpha_mean_1e6"]]
    assert S3.ALPHA_T_REF == M3.for_part("Al").T_ref == 20.0 and S3.TH_GEOM == {False: 0.5, True: 0.25}
    for key, alloy in (("ti64", "Ti64"), ("in713c", "CM247LC"), ("in713c", "K418"), ("al", "Al")):
        m = M3.for_part(alloy)
        for T in (15.0, 100.0, 186.47, 349.35, 600.0):
            E, a = S3.thermal_props(key, T)
            assert E == pytest.approx(m.E(T) / 1e6, rel=1e-12) and a == pytest.approx(M3.interp(m.alpha_tab, T) * 1e-6, rel=1e-12)
    assert S3.thermal_props("si3n4", 100.0) == (None, None)


def test_r3c1_sigma_th_fixture():
    """σ_th - тонкий диск с полем 3D: у отверстия E·Δε/2, у сплошного центра вдвое меньше, сжатие - 0; совпадает с независимым
    расчётом по materials3d. Числа - FIXTURE и r01_j131/comp1 (Al, 15 -> 186,47 °C: около 136 МПа)"""
    for alloy, key, T1, T2 in (("Al", "al", 15.0, 186.47), ("Ti64", "ti64", 165.21, 349.35), ("CM247LC", "in713c", 174.12, 335.29),
                               ("Ti64", "ti64", 15.0, 140.0)):
        for solid in (False, True):
            t = S3.sigma_th(key, T1, T2, solid)
            assert t["sigma_th_MPa"] == pytest.approx(_sigma_th_hand(alloy, T1, T2, solid), rel=1e-12), (alloy, solid)
        assert S3.sigma_th(key, T1, T2, True)["sigma_th_MPa"] == pytest.approx(0.5 * S3.sigma_th(key, T1, T2, False)["sigma_th_MPa"], rel=1e-12)
    assert S3.sigma_th("al", 15.0, 186.47, False)["sigma_th_MPa"] == pytest.approx(135.76, abs=0.01)
    back = S3.sigma_th("ti64", 200.0, 120.0, False)                            # FIXTURE: обод холоднее оси - сжатие, в запас не берётся
    assert back["d_eps"] < 0 and back["sigma_th_MPa"] == 0.0
    assert S3.sigma_th(None, 15.0, 200.0, False)["sigma_th_MPa"] is None
    assert S3.hub_sigma_L1(500.0, 100.0, 0.8) == 580.0 and S3.hub_sigma_L1(500.0, None, 0.8) == 500.0


def _fx_th_row(name, cls, mech, th, ys, k, c, twin=None):
    """колесо подбора c_th (FIXTURE): yr_3D = k·(σ_мех + c·σ_th)/σ0,2 - k своего класса при тепловом члене c"""
    key, part = name.split("/")
    return dict(run="FIXTURE", key=key, part=part, wheel_class=cls, twin_key=twin or name, flags=[],
                hub=dict(sigma_mech_MPa=mech, sigma_th_MPa=th, ys_L1_MPa=ys, yr_3d=k * (mech + c * th) / ys))


def test_r3c1_fit_recovers_c_fixture():
    """подбор c_th по разбросу k_yr внутри класса находит c, при котором k_yr класса одинаков; двойник (тот же twin_key) и класс
    из одного колеса в подборе не участвуют; исключённое колесо - тоже. FIXTURE"""
    c = 0.6
    rows = [_fx_th_row("a/comp2", "single", 500.0, 60.0, 900.0, 1.2, c), _fx_th_row("b/comp2", "single", 300.0, 110.0, 340.0, 1.2, c),
            _fx_th_row("e/comp2", "single", 420.0, 20.0, 700.0, 1.2, c),
            _fx_th_row("c/comp1", "double", 400.0, 50.0, 800.0, 0.85, c), _fx_th_row("d/comp1", "double", 250.0, 90.0, 340.0, 0.85, c),
            _fx_th_row("a2/comp2", "single", 500.0, 60.0, 900.0, 3.0, c, twin="a/comp2"),       # двойник - не учитывается
            _fx_th_row("x/comp3", "third", 100.0, 99.0, 300.0, 9.0, c)]                       # класс из одного колеса
    bad = _fx_th_row("z/comp2", "single", 400.0, 80.0, 500.0, 5.0, c)
    bad["flags"] = [dict(code="hub_rim", affects="k_hub", action="exclude")]
    f = CB.fit_c_th(rows + [bad])
    assert f["c_th"] == pytest.approx(c, abs=1e-9) and f["objective"] == pytest.approx(0.0, abs=1e-9) and f["objective_c0"] > 1e-4
    assert f["classes"] == {"double": 2, "single": 3, "third": 1} and f["n_wheels"] == 6 and not f["at_bound"]
    assert f["per_class"] == {"double": pytest.approx(c, abs=1e-9), "single": pytest.approx(c, abs=1e-9)}
    rows2 = [dict(r, hub=dict(r["hub"], yr_3d=r["hub"]["yr_3d"] * (1.0 if r["wheel_class"] != "double" else 1.1))) for r in rows]
    assert CB.fit_c_th(rows2)["c_th"] == pytest.approx(c, abs=1e-9)          # сдвиг целого класса не меняет c (свой средний)
    assert CB.fit_c_th([dict(r, hub={}) for r in rows]) is None


def test_r3c1_alloy_effect_on_3d():
    """замечание 1 круга 3 на итогах 3D: без теплового члена внутри двустороннего класса Al выше Ti64 на 16 %, внутри одностороннего
    Ni выше Ti64 на 2,8 %; с ним сдвиг сплава внутри класса - меньше 1 %. c_th - минимум разброса (проверка независимым счётом
    целевой функции по строкам); односторонних Al и двусторонних Ni колёс в оценке нет - k_hub к ним перенесён (оценка)"""
    d = _calib_full()
    t = d["thermal"]
    bca = t["by_class_alloy"]
    assert bca["double"]["alloy_shift_c0"] > 0.14 and bca["double"]["alloy_shift"] < 0.01
    assert bca["single"]["alloy_shift_c0"] > 0.02 and bca["single"]["alloy_shift"] < 0.01
    assert bca["double"]["groups"]["Al"]["th_share"]["min"] > 0.33 and bca["double"]["groups"]["Ti64"]["th_share"]["max"] < 0.15
    assert 0.15 < bca["single"]["groups"]["Ni"]["th_share"]["min"] and bca["single"]["groups"]["Ni"]["th_share"]["max"] < 0.20
    assert t["covered"] == ["double/Al", "double/Ti64", "single/Ni", "single/Ti64"] and t["not_covered"] == ["double/Ni", "single/Al"]
    assert d["c_th"] == t["fit"]["c_th"] == pytest.approx(0.796, abs=1e-9) and not t["fit"]["at_bound"] and d["k_hub_model"] == S3.HUB_MODEL
    assert all(0.5 < v < 0.9 for v in t["fit"]["per_class"].values())          # чувствительность: c по одному классу
    rows = {CB._name(r): r for r in d["wheels"]}
    fit = [rows[n] for n in t["fit"]["wheels"]]
    assert len(fit) == t["fit"]["n_wheels"] == 15 and len({r["twin_key"] for r in fit}) == 15

    def obj(c):                                                               # независимо: ln(yr_3D·σ0,2/σ_L1(c)) от среднего класса
        tot = 0.0
        for cl in ("double", "single"):
            xs = [math.log(r["hub"]["yr_3d_corr"] * r["hub"]["ys_L1_MPa"] / (r["hub"]["sigma_mech_MPa"] + c * r["hub"]["sigma_th_MPa"]))
                  for r in fit if r["wheel_class"] == cl]
            tot += sum((x - sum(xs) / len(xs)) ** 2 for x in xs)
        return tot
    assert obj(d["c_th"]) == pytest.approx(t["fit"]["objective"], rel=1e-3) and obj(0.0) == pytest.approx(t["fit"]["objective_c0"], rel=1e-3)
    assert all(obj(d["c_th"]) <= obj(d["c_th"] + dc) for dc in (-0.05, -0.01, 0.01, 0.05))
    for r in d["wheels"]:                                                     # строки - при c_th калибровки, одна формула с правилом
        h = r["hub"]
        if "sigma_mech_MPa" in h:
            assert h["c_th"] == d["c_th"]
            assert h["sigma_L1_MPa"] == pytest.approx(S3.hub_sigma_L1(h["sigma_mech_MPa"], h["sigma_th_MPa"], d["c_th"]), rel=1e-4)


def test_r3c1_k_hub_transfer_fixture():
    """колесо класса и сплава без колёс оценки получает пометку k_hub_transfer (k_hub перенесён по тепловому члену, оценка). FIXTURE"""
    cal = dict(CALIB_FIX, c_th=0.8, thermal=dict(covered=["double/Al", "single/Ti64"]))     # FIXTURE
    w, _ = S3.wheel_rules(0, "Al", "CM247LC", 450.0, 0.48, 0.03, 45.0, 15.0, 180.0, False, cal, double_sided=False)
    assert "single/Al" in w["k_hub_transfer"] and "оценка" in w["k_hub_transfer"]
    for mat, dbl in (("Ti64", False), ("Al", True), ("Al", None)):
        w, _ = S3.wheel_rules(0, mat, "CM247LC", 450.0, 0.48, 0.03, 45.0, 15.0, 180.0, False, cal, double_sided=dbl)
        assert "k_hub_transfer" not in w, (mat, dbl)


def test_r3c1_recheck_al_single_stricter():
    """пересчёт: односторонние Al-колёса (k_hub перенесён, пометка) судятся с тепловой долей c_th·σ_th/σ_мех 0,26-0,29 - правило
    строже прежнего (без теплового члена) больше чем на 11 % (оценка проверки: 3D мягче правила на 5-11 %)"""
    d = json.load(open(os.path.join(HERE, "recheck_l1_rules_KV-3.json"), encoding="utf-8"))
    al = [w for g in d["groups"].values() for r in g for w in r["detail"]["comp_v35"] or []
          if w["group"] == "Al" and w["wheel_class"] == "single"]
    assert len(al) == 7 and all("single/Al" in w["k_hub_transfer"] for w in al)
    assert all(w["sigma_L1_MPa"] / w["vm_MPa"] > 1.25 for w in al)
    assert d["calib"]["k_hub"] * min(w["sigma_L1_MPa"] / w["vm_MPa"] for w in al) > 1.11 * 1.3516   # прежний k_hub без теплового члена


def test_r3c2_l3raw_solid_only_fixture():
    """k_mode "l3raw_solid": у цельного колеса k_hub в базе вердикта L3, у колеса на стяжке и без признака - общий. FIXTURE"""
    cal = dict(CALIB_FIX, l3_gate=dict(k_hub_l3raw=1.5))                     # FIXTURE
    assert S3.hub_k(cal, k_mode="l3raw_solid", solid=True) == (1.5, "в базе вердикта 3D L3 (цельное колесо, сырой yr)")
    assert S3.hub_k(cal, k_mode="l3raw_solid", solid=False)[0] == 1.25 and "не цельное" in S3.hub_k(cal, k_mode="l3raw_solid", solid=False)[1]
    assert "не задана" in S3.hub_k(cal, k_mode="l3raw_solid")[1] and S3.hub_k(CALIB_FIX, k_mode="l3raw_solid", solid=True)[0] == 1.25
    args = (0, "Ni", "CM247LC", 450.0, 0.48, 0.03, 45.0, 15.0, 180.0)
    for solid, k in ((True, 1.5), (False, 1.25)):
        _, R = S3.wheel_rules(*args, solid, cal, k_mode="l3raw_solid")
        assert next(r for r in R if r["code"] == "yield_c1")["lim"] == pytest.approx(1 / k, rel=1e-5)
    v = next(c for c in json.load(open(CASES33, encoding="utf-8"))["cases"] if c["concept"]["rotor_join"] not in ("заодно", "сварка"))
    res, _ = RC.variant(v, dict(cal, k_hub=1e-3, l3_gate=dict(k_hub_l3raw=1e3)), None)     # стяжка: v35 (l3raw_solid) = v35_common
    assert res["v35_common"] == res["v35"]


def test_r3c5_conv_point_mismatch_fixture():
    """пометка сходимости - сходимость пика Мизеса области, калибруемая величина - в точке наибольшего yield_ratio_avg: в другой
    точке пометка не применяется (ни исключения, ни поправки), колесо - на разбор. FIXTURE"""
    A = {a["code"]: a for a in CB.ARTIFACTS}
    assert A["hub_unconverged"]["measure_at"] == A["hub_underresolved"]["measure_at"] == "at"
    same = dict(hub=dict(at=dict(r=0.010, z=0.0), yield_at=dict(r=0.010, z=0.0)), blade=dict(at=dict(r=0.249)))
    other = dict(hub=dict(at=dict(r=0.010, z=0.0), yield_at=dict(r=0.030, z=0.01)), blade=dict(at=dict(r=0.249)))
    for cv, code in ((-0.4, "hub_unconverged"), (0.3, "hub_underresolved")):
        f = CB.artifact_flags(_fx_mesh("tie"), same, conv=dict(vm_hub_avg=cv))
        assert [(x["code"], x["action"]) for x in f] == [(code, A[code]["action"])] and not x_pm(f)
        f = CB.artifact_flags(_fx_mesh("tie"), other, conv=dict(vm_hub_avg=cv))
        assert [(x["code"], x["action"], x["review"]) for x in f] == [(code, "note", True)] and x_pm(f)
        assert CB.correction(f, "k_hub") == 1.0
    rows = [_fx_row("a/comp2", 130.0, 1.30, 1.30, _fx_mesh("tie"), _fx_reg(0.010, 0.249)),
            _fx_row("m/comp2", 130.0, 1.50, 1.50, _fx_mesh("tie"), other, dict(vm_hub_avg=-0.4))]
    doc = CB.calibrate(copy.deepcopy(rows), [])
    assert doc["k_hub"] == 1.50 and doc["k_hub_from"] == "FIXTURE:m/comp2" and not doc["excluded"]["k_hub"]   # не исключено
    assert [x["wheel"] for x in doc["review"]] == ["FIXTURE:m/comp2"]


def x_pm(flags):
    return any(x.get("point_mismatch") for x in flags)


def test_r3c4_blade_mid_check_on_3d():
    """пик лопатки в середине пера: yr лопатки 3D до 1,274 предсказания te_c при C_te (C, нужный для совпадения, - до 209,8); в
    записи колеса уровня 1 - оценка blade_mid_est = te_ratio·1,274 «не проверено», правилом не применяется"""
    d = _calib_full()
    bm = d["blade_mid_check"]
    rows = {CB._name(r): r for r in d["wheels"]}
    assert {x["wheel"] for x in bm["wheels"]} == {n for n, r in rows.items() if "blade_mid" in {f["code"] for f in r["flags"]}}
    assert bm["ratio_max"] == pytest.approx(1.274, abs=1e-3) and bm["ratio_max_from"] == "l3_v34_choke:r14_j422/comp2"
    cn = {x["wheel"]: x["C_needed"] for x in bm["wheels"]}
    assert cn["l3_v33:r21_j428/comp2"] == pytest.approx(181.1, abs=0.1) and cn["l3_v34_choke:r14_j422/comp2"] == pytest.approx(209.8, abs=0.1)
    for x in bm["wheels"]:                                                    # независимо: правило te_c на входах 3D против yr лопатки 3D
        run, kp = x["wheel"].split(":")
        args, _ = _wheel_3d(*kp.split("/"), run=run)
        full = FULL33 if run == "l3_v33" else FULL34
        r3 = next(v for v in _load3d(full) if v["key"] == kp.split("/")[0])
        p = next(q for q in r3["parts"] if q["id"] == kp.split("/")[1])
        yb = p["static"]["steps"][0]["regions"]["blade"]["yield_ratio_avg"]
        w, _ = S3.wheel_rules(*args, d, t_ti_max=427.0)
        assert x["ratio"] == pytest.approx(yb / w["te_ratio"], rel=2e-3), x["wheel"]
        assert w["blade_mid_est"]["ratio"] == pytest.approx(w["te_ratio"] * bm["ratio_max"], rel=1e-9)
        assert "не проверено" in w["blade_mid_est"]["status"] and w["blade_mid_est"]["ratio"] >= yb * (1 - 2e-3)
    assert "blade_mid_check" in {a["code"]: a for a in CB.ARTIFACTS}["blade_mid"]["text"] and "blade_mid_check" in S3.CALIB_RULE_FIELDS


def test_r3c10_rim_peaks_covered_by_te_on_3d():
    """пики «ступицы» на ободе (hub_rim) исключены из k_hub, их покрывает te_c: yr лопатки у кромки (r/r2 >= 0,95) не ниже yr обода
    по сетке fine у всех 7 колёс; по сетке fine yr обода выше 1 у трёх (наибольшее 1,135)"""
    d = _calib_full()
    rc = d["rim_check"]
    rows = {CB._name(r): r for r in d["wheels"]}
    assert {x["wheel"] for x in rc["wheels"]} == {n for n, r in rows.items() if "hub_rim" in {f["code"] for f in r["flags"]}}
    assert rc["n"] == 7 and rc["n_hub_fine_over_1"] == 3 and rc["hub_yr_fine_max"] == pytest.approx(1.135, abs=1e-3) and rc["all_covered"]
    for x in rc["wheels"]:
        run, kp = x["wheel"].split(":")
        full = FULL33 if run == "l3_v33" else FULL34
        r3 = next(v for v in _load3d(full) if v["key"] == kp.split("/")[0])
        p = next(q for q in r3["parts"] if q["id"] == kp.split("/")[1])
        reg = p["static"]["steps"][0]["regions"]
        cv = r3["conv"][p["id"]]["vm_hub_avg"]
        assert x["hub_yr_fine"] == pytest.approx(reg["hub"]["yield_ratio_avg"] * (1 + cv), rel=1e-3)
        assert reg["blade"]["yield_ratio_avg"] >= x["hub_yr_fine"] and x["blade_yield_at_r_r2"] >= 0.95


def test_r3c6_hash_paths_cover_rules_and_calib(tmp_path, monkeypatch):
    """правила v3.5 и калибровка - во входах отпечатков: strength_l1_3d.py - в funnel_l1.CODE_FILES (правка текста правила меняет
    code_sha), strength_l1_3d.py и l1_calib_3d.json - во входах merge_l1"""
    import shutil
    import merge_l1 as MG
    assert "strength_l1_3d.py" in L1.CODE_FILES
    files = {x.get("file") for x in MG.inputs(dict(input="FIXTURE", input_sha256="FIXTURE"))}
    assert {"routes/gtu/funnel/strength_l1_3d.py", "routes/gtu/funnel/l1_calib_3d.json"} <= files
    for f in L1.CODE_FILES:
        shutil.copy(os.path.join(HERE, f), tmp_path / f)
    monkeypatch.setattr(L1, "HERE", str(tmp_path))
    sha0 = L1.code_sha()
    with open(tmp_path / "strength_l1_3d.py", "a", encoding="utf-8") as fh:
        fh.write("\n# FIXTURE: правка текста правила\n")
    assert L1.code_sha() != sha0


def test_r3c8_evo_models_read_only_constants():
    """модели evo (DEP_FILES turb_v2) не читают правил v3.5: из funnel_l1 берут только константы, strength_l1_3d и l1_calib_3d.json
    не упоминают - решение по DEP_FILES не нужно"""
    import re
    evo = os.path.join(GTU, "evo")
    n = 0
    for root, _, fs in os.walk(evo):
        for f in fs:
            if not f.endswith(".py") or f.startswith("test_"):
                continue
            txt = open(os.path.join(root, f), encoding="utf-8").read()
            assert "strength_l1_3d" not in txt and "l1_calib_3d" not in txt, f
            for a in re.findall(r"\bFL\.([A-Za-z_]\w*)", txt):
                n += 1
                assert re.fullmatch(r"[A-Z0-9_]+", a), (f, a)
    assert n > 0


def test_r3c9_class_effect_from_data_fixture():
    """текст class_effect собирается из данных: одностороннее Al-колесо появляется в тексте, сочетания без колёс - список. FIXTURE"""
    def row(name, cls, grp, k, k0, twin=None):
        key, part = name.split("/")
        return dict(run="FIXTURE", key=key, part=part, wheel_class=cls, group=grp, twin_key=twin or name, flags=[],
                    hub=dict(k_yr=k, k_yr_c0=k0, sigma_mech_MPa=400.0, sigma_th_MPa=100.0))
    rows = [row("a/comp1", "single", "Al", 1.20, 1.40), row("a2/comp1", "single", "Al", 1.21, 1.41, twin="a/comp1"),
            row("b/comp2", "single", "Ti64", 1.19, 1.25)]
    used = [CB._name(r) for r in rows]
    bca = CB.by_class_alloy(rows, used)
    th = CB.thermal_block(rows, used, None, 0.5)
    txt = CB._class_effect(None, {}, bca, th)
    assert "одностороннее колесо - k_yr Al 1.2-1.21 (2 колеса, 1 разное)" in txt and "Ti64 1.19 (1 колесо, 1 разное)" in txt
    assert "single/Al" in th["covered"] and "double/Al" in th["not_covered"] and "двустороннее" not in txt.split("Без колёс")[0]
    txt1 = CB._class_effect(None, {}, CB.by_class_alloy(rows[:1], used[:1]), th)
    assert "сплав в классе один" in txt1 and txt1 != txt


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
    """правила v3.5 пересчёта = funnel_l1.strength на точке записи r21_j428 (диски - не сравниваются: в записи нет масс); мягкие флаги
    (blade_mid_cN) - не отказ ни там, ни там, списки флагов совпадают. FIXTURE: калибровка с blade_mid_check"""
    v = _r21()
    cal = dict(CALIB_FIX, blade_mid_check=dict(ratio_max=1.274))                   # FIXTURE
    monkeypatch.setattr(S3, "load_calib", lambda path=None: dict(cal))
    if hasattr(L1, "BLADE2_V36"):
        monkeypatch.setattr(L1, "BLADE2_V36", False)        # held 0002: правила ступеней 2+ (v3.6) пересчёт v3.5 не знает
    res, _ = RC.variant(v, dict(cal))
    wl, _ = RC.wheels(v)
    ccs = [dict(T01=T1 + 273.15, T02=T2 + 273.15, U2=U2, D2=D2, b2=b2, beta2b_deg=beta, dbl=dbl)
           for i, mat, U2, D2, b2, beta, T1, T2, _, dbl in wl]
    g = dict(stages=[dict(mat=w[1]) for w in wl], tg=dict(D=0.4, h=0.1, U=400.0), mass=dict(tw=40.0, pt=60.0), blisk=[False],
             pt=dict(D=0.46, h=0.1))                                             # FIXTURE: диски
    sol = dict(n=v["n_rpm"], ccs=ccs, tm=v["meanline"]["turbine"], pm=v["meanline"]["power_turbine"])
    out, R = L1.strength(v["concept"], dict(n_pkg=RC._pt_rpm(v)), None, g, sol)
    assert [w["double_sided"] for w in out["comp"]] == [x[9] for x in wl] == [False, False]     # класс колеса - из одномерной ступени
    mine = {r["code"]: r for r in R if not r["code"].startswith("disc") and not r.get("soft")}
    soft = sorted(r["code"] for r in R if r.get("soft") and not r["ok"])
    assert soft == sorted(res["v35"]["soft"]) and soft and all(c.startswith(S3.BLADE_MID_SOFT) for c in soft)
    rc = {f["code"]: f for f in res["v35"]["failed"]}
    assert not any(c.startswith(S3.BLADE_MID_SOFT) for c in rc)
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
    for k in ("summary", "alternatives", "groups", "calib", "sources", "sets"):
        assert new[k] == old[k], k
    assert old["calib"]["all_wheels"] == {k: S3.load_calib()["reference"]["all_wheels"][k] for k in ("C_te", "k_hub")}


def _fx_doc(k_hub, wheels, failed, groups=("Al", "Ti64")):
    """придуманный пересчёт (FIXTURE): одна группа, один вариант; wheels - [(ступень, yr_L1, te_ratio)], failed - коды отказов v35;
    groups - группа сплава колеса по ступеням"""
    comp = [dict(stage=s, yield_ratio=y, te_ratio=t, group=g, note=None if y is not None else "нет σ0,2")
            for (s, y, t), g in zip(wheels, groups)]
    row = dict(key="FIXTURE", rules=dict(v35=dict(passed=not failed, failed=[dict(code=c, val=1.0, lim=1.0, text="") for c in failed])),
               detail=dict(comp_v35=comp))
    return dict(calib=dict(k_hub=k_hub, hub_rule_on=True, C_te=150.0), groups=dict(g=[row]), summary={})


def test_recheck_delta_fixture():
    """сравнение с прежним пересчётом: u = yr_L1·k_hub и σ_te/σ0,2 по ступеням; строже / мягче / впервые проверено; переходы
    «прошло -> отказ»; остальные правила - по спискам отказов. FIXTURE"""
    old = _fx_doc(1.16, [(1, None, None), (2, 0.80, 0.90)], ["creep_bl", "U_comp1"])
    new = _fx_doc(1.35, [(1, 0.70, 1.10), (2, 0.70, 0.95)], ["creep_bl", "yield_c1", "yield_c2", "te_c1"])
    d = RC.delta(old, new)["groups"]["g"]
    y, t = d["comp_rules"]["yield_c"], d["comp_rules"]["te_c"]
    assert y["first_checked"] == 1 and y["stricter"] == 1 and y["pass_to_fail"] == 2 and y["fail_new"] == 2   # 0,80·1,16 < 0,70·1,35
    assert t["first_checked"] == 1 and t["stricter"] == 1 and t["pass_to_fail"] == 1 and t["softer"] == 0
    assert d["other_rules"]["creep_bl"] == dict(fail_old=1, fail_new=1, gained=0, lost=0)
    assert d["other_rules"]["U_comp"] == dict(fail_old=1, fail_new=0, gained=0, lost=1)
    soft = RC.delta(new, _fx_doc(1.35, [(1, 0.60, 1.10), (2, 0.70, 0.95)], []))["groups"]["g"]["comp_rules"]
    assert soft["yield_c"]["softer"] == 1 and soft["yield_c"]["same"] == 1 and soft["yield_c"]["fail_to_pass"] == 2
    ba = d["comp_rules_by_alloy"]                                    # по группе сплава: ступень 1 - Al (впервые), 2 - Ti64 (строже)
    assert ba["yield_c"]["Al"] == dict(fail_new=1, first_checked=1)
    assert ba["yield_c"]["Ti64"]["stricter"] == 1 and ba["yield_c"]["Ti64"]["fail_new"] == 1
    assert ba["yield_c"]["Ti64"]["u_ratio_min"] == ba["yield_c"]["Ti64"]["u_ratio_max"] == round(0.70 * 1.35 / (0.80 * 1.16), 4)
    assert ba["te_c"]["Ti64"]["u_ratio_max"] == round(0.95 / 0.90, 4) and "u_ratio_min" not in ba["te_c"]["Al"]


def _delta_sums(g):
    for fam, tot in g["comp_rules"].items():                          # разбивки по сплаву и по колесу сходятся с итогом правила
        for by in (g["comp_rules_by_alloy"][fam], g["comp_rules_by_wheel"][fam]):
            for k in ("stricter", "softer", "same", "first_checked", "no_longer_checked", "fail_new"):
                assert sum(v.get(k, 0) for v in by.values()) == tot[k], (fam, k)


def test_recheck_delta_committed():
    """закоммиченное сравнение с прежним пересчётом (c2ab68a, круг 3) - по закоммиченному recheck_l1_rules_KV-3.json (sha256) и его
    калибровке: решение l3_gate (вариант c) делает строже только yield_c цельных колёс, ровно в k_hub_l3raw/k_hub раз; мягче - нигде;
    te_c и остальные правила - те же"""
    p = os.path.join(HERE, "recheck_l1_rules_KV-3_delta.json")
    if not os.path.isfile(p):
        pytest.skip("сравнения нет")
    d = json.load(open(p, encoding="utf-8"))
    rc = os.path.join(HERE, "recheck_l1_rules_KV-3.json")
    assert d["new"]["sha256"] == CB._sha(rc) and d["new"]["calib"] == json.load(open(rc, encoding="utf-8"))["calib"]
    assert set(d["groups"]) == {"top50", "l3_v33", "l3_v34"} and d["k_hub"]["new"] == S3.load_calib()["k_hub"]
    assert d["prev"]["label"] == "c2ab68a" and d["prev"]["calib"]["k_hub_mode"] == "common" and d["new"]["calib"]["k_hub_mode"] == "l3raw_solid"
    cal = S3.load_calib()
    q = round(cal["l3_gate"]["k_hub_l3raw"] / cal["k_hub"], 4)
    for g in d["groups"].values():
        assert all(v["gained"] == 0 and v["lost"] == 0 for v in g["other_rules"].values())     # правила B, D и пределы v2.1 - те же
        _delta_sums(g)
        y, t = g["comp_rules"]["yield_c"], g["comp_rules"]["te_c"]
        assert y["softer"] == 0 == y["fail_to_pass"] and t["stricter"] == t["softer"] == 0 and t["fail_old"] == t["fail_new"]
        for wk, x in g["comp_rules_by_wheel"]["yield_c"].items():
            if "/solid/" in wk:
                assert x.get("stricter") and x["u_ratio_min"] == x["u_ratio_max"] == q, wk
            else:
                assert not x.get("stricter") and x["u_ratio_min"] == x["u_ratio_max"] == 1.0, wk
        assert g["passed"]["old"] == g["passed"]["new"]
    top = d["groups"]["top50"]["comp_rules"]["yield_c"]
    assert (top["stricter"], top["same"], top["fail_old"], top["fail_new"], top["pass_to_fail"]) == (34, 65, 79, 84, 5)
    import hashlib
    import subprocess
    try:
        raw = subprocess.run(["git", "-C", os.path.dirname(os.path.dirname(GTU)), "show",
                              "c2ab68a:routes/gtu/funnel/recheck_l1_rules_KV-3.json"], capture_output=True, check=True, timeout=60).stdout
        prev = json.loads(raw)
    except (OSError, subprocess.SubprocessError, ValueError):
        pytest.skip("git с историей недоступен - пересчёт сравнения пропущен")
    assert d["prev"]["sha256"] == hashlib.sha256(raw).hexdigest()                 # прежний пересчёт - файл коммита c2ab68a
    assert RC.delta(prev, json.load(open(rc, encoding="utf-8"))) == {k: d[k] for k in ("k_hub", "C_te", "groups")}


def test_r4_frozen_deltas_of_earlier_rounds():
    """сравнения прежних кругов, замороженные файлами (README «Против fdbd43c», «Против круга 2»): fdbd43c -> c2ab68a - Al впервые,
    Ni строже; afb2d0a -> c2ab68a - на L3 v3.3 и v3.4 отказов yield_c 15 -> 14, по одному двустороннему Ti64 «отказ -> прошло»,
    вердикт вариантов тот же. Если git доступен - файлы = сравнение пересчётов этих коммитов текущим кодом"""
    import subprocess
    f1 = json.load(open(os.path.join(HERE, "recheck_l1_rules_KV-3_delta_fdbd43c_c2ab68a.json"), encoding="utf-8"))
    f2 = json.load(open(os.path.join(HERE, "recheck_l1_rules_KV-3_delta_afb2d0a_c2ab68a.json"), encoding="utf-8"))
    assert (f1["prev"]["label"], f1["new"]["label"], f2["prev"]["label"], f2["new"]["label"]) == ("fdbd43c", "c2ab68a", "afb2d0a", "c2ab68a")
    for g in f1["groups"].values():
        _delta_sums(g)
        assert set(g["comp_rules_by_alloy"]["yield_c"]["Al"]) == {"first_checked", "fail_new"}   # Al - впервые (D3 Al), до 09.12 не проверялся
        assert g["comp_rules_by_alloy"]["yield_c"]["Ni"]["u_ratio_min"] > 1.10                    # Ni строже: σ0,2(T1) и новый k_hub
    for name in ("l3_v33", "l3_v34"):
        g = f2["groups"][name]
        _delta_sums(g)
        y = g["comp_rules"]["yield_c"]
        assert (y["fail_old"], y["fail_new"], y["fail_to_pass"], y["pass_to_fail"]) == (15, 14, 1, 0)
        dt = g["comp_rules_by_wheel"]["yield_c"]["double/tie/Ti64"]
        assert (dt["fail_old"], dt["fail_new"]) == (1, 0) and g["passed"] == dict(old=0, new=0)
    y = f2["groups"]["top50"]["comp_rules"]["yield_c"]
    assert (y["fail_old"], y["fail_new"], y["fail_to_pass"]) == (82, 79, 3)
    repo = os.path.dirname(os.path.dirname(GTU))
    try:
        docs = {c: json.loads(subprocess.run(["git", "-C", repo, "show", f"{c}:routes/gtu/funnel/recheck_l1_rules_KV-3.json"],
                                             capture_output=True, check=True, timeout=60).stdout) for c in ("fdbd43c", "afb2d0a", "c2ab68a")}
    except (OSError, subprocess.SubprocessError, ValueError):
        pytest.skip("git с историей недоступен - сверка с пересчётом коммитов пропущена")
    assert RC.delta(docs["fdbd43c"], docs["c2ab68a"]) == {k: f1[k] for k in ("k_hub", "C_te", "groups")}
    assert RC.delta(docs["afb2d0a"], docs["c2ab68a"]) == {k: f2[k] for k in ("k_hub", "C_te", "groups")}


# =========================================================================== C6. замечания проверки 10.12, круг 4 (решение l3_gate c)
PROBE = os.path.join(HERE, "l0_v3_probe", "funnel_l0_select_KV-3_n300.json")


def test_r4_hub_k_mode_l3raw_solid_committed():
    """решение l3_gate - вариант c: HUB_K_MODE "l3raw_solid" - в закоммиченном пересчёте у цельных колёс k_hub_l3raw, у колёс на
    стяжке - общий k_hub; отказ yield_c - ровно yr_L1·k_hub_used > 1"""
    cal = S3.load_calib()
    assert S3.HUB_K_MODE == "l3raw_solid" and S3.calib_brief(cal)["l3_gate_decision"] == "c"
    d = json.load(open(os.path.join(HERE, "recheck_l1_rules_KV-3.json"), encoding="utf-8"))
    n = collections.Counter()
    for g, rows in d["groups"].items():
        for r in rows:
            failed = {f["code"] for f in r["rules"]["v35"]["failed"]}
            for w in r["detail"]["comp_v35"] or []:
                if w.get("yield_ratio") is None or w.get("note"):
                    continue
                k = cal["l3_gate"]["k_hub_l3raw"] if w["solid"] else cal["k_hub"]
                assert w["k_hub_used"] == k and ("вердикта 3D L3" in w["k_hub_used_basis"]) == w["solid"], (g, r["key"], w["stage"])
                assert (w["yield_ratio"] * k > 1.0) == (f"yield_c{w['stage']}" in failed), (g, r["key"], w["stage"])
                n["solid" if w["solid"] else "tie"] += 1
    assert n["solid"] > 0 and n["tie"] > 0


def test_r4_e2e_evaluate_variant_v35():
    """сквозной путь оптимизатора уровня 1 с STRENGTH_V35: funnel_l1.evaluate_variant на двух вариантах закоммиченного отбора пробы
    уровня 0 (strict=False: отпечаток кода уровня 0 устарел, см. README) - правила калибровки включены, k_hub по виду колеса (цельное
    - k_hub_l3raw, на стяжке - общий), у колёс Al, Ni и Ti64 есть yield_c и te_c, отказы и мягкие флаги записи - из этих чисел"""
    assert L1.STRENGTH_V35
    d, _ = L1.load_select(PROBE, strict=False)
    by = {e["idx"]: e for e in d["selected"]}
    cal = S3.load_calib()
    groups, kinds = set(), set()
    for idx in (147, 126):                                                    # 147: Al + Ti64 на стяжке; 126: Ni цельный ротор
        rec, det = L1.evaluate_variant(0, by[idx], d["kv"], d["n"], d["seed"], 1, 30, detail=True, de_gens=2)
        v = det["strength"]["v35"]
        assert v["on"] and v["hub_rule_on"] and v["k_hub"] == cal["k_hub"] and v["k_hub_mode"] == "l3raw_solid"
        reject, soft = set(rec["reject"].split("|")), set((rec.get("soft") or "").split("|"))
        for w in det["strength"]["comp"]:
            k = cal["l3_gate"]["k_hub_l3raw"] if w["solid"] else cal["k_hub"]
            assert w["k_hub_used"] == k and w["yield_ratio"] is not None and w["te_ratio"] is not None, (idx, w["stage"])
            assert (w["yield_ratio"] * k > 1.0) == (f"yield_c{w['stage']}" in reject), (idx, w["stage"])
            assert (w["te_ratio"] > 1.0) == (f"te_c{w['stage']}" in reject), (idx, w["stage"])
            bm = w["blade_mid_est"]["ratio"]
            assert (bm > 1.0) == (f"{S3.BLADE_MID_SOFT}{w['stage']}" in soft) and f"{S3.BLADE_MID_SOFT}{w['stage']}" not in reject
            groups.add(w["group"])
            kinds.add((w["group"], w["solid"]))
    assert groups == {"Al", "Ni", "Ti64"} and ("Ni", True) in kinds and ("Al", False) in kinds and ("Ti64", False) in kinds


def test_r4_lame_sensitivity_confounding_on_3d():
    """замечания круга 3 о смешении: сплав отделяется только в двустороннем классе (Al и Ti64 - оба на стяжке); в одностороннем
    Ni - только цельные (g 1/4, поправка Ламе), Ti64 - только на стяжке, c_th класса зависит от показателя Ламе (0 / 0,697 / 1,595 /
    2,765 при p 1,5 / 1 / 0,5 / 0); запас никеля к k_hub 1,8 %, при половине поправки никель задал бы k_hub (1,209); проверка физикой
    - по обоим классам (c·k 0,95 и 0,68)"""
    d = _calib_full()
    t = d["thermal"]
    bca = t["by_class_alloy"]
    assert not bca["double"]["confounded"] and bca["double"]["separable_by"] == ["tie"]
    assert bca["single"]["confounded"] and bca["single"]["separable_by"] == []
    assert bca["single"]["groups"]["Ni"]["joins"] == {"solid": 3} and set(bca["single"]["groups"]["Ti64"]["joins"]) == {"tie"}
    assert "сплав смешан с соединением ротора" in d["class_effect"] and "сплав отделяется" in d["class_effect"]
    assert d["class_effect"].index("сплав отделяется") < d["class_effect"].index("одностороннее")
    ls = t["lame_sensitivity"]
    by = {x["lame_exp"]: x for x in ls["by_exp"]}
    assert [round(by[p]["single"]["c_th"], 3) for p in (1.5, 1.0, 0.5, 0.0)] == [0.0, 0.697, 1.595, 2.765]
    assert all(by[p]["double"]["c_th"] == by[1.0]["double"]["c_th"] for p in by)       # двусторонний класс от Ламе не зависит
    assert by[1.0]["c_th"] == d["c_th"] and by[1.0]["k_hub_at_c_th"] == d["k_hub"]
    nm = t["ni_margin"]
    assert nm["margin"] == pytest.approx(0.018, abs=5e-4) and nm["ni_k_yr_max"] == pytest.approx(1.1718, abs=1e-4)
    assert nm["ni_sets_k_hub_half_lame"] and nm["ni_k_yr_max_half_lame"] == pytest.approx(1.209, abs=1e-3)
    td = t["thin_disk_check"]["by_class"]
    assert td["single"]["c_k"] == pytest.approx(0.95, abs=0.005) and td["double"]["c_k"] == pytest.approx(0.68, abs=0.005)
    assert td["single"]["c_k_class"] == pytest.approx(0.84, abs=0.005) and td["double"]["c_k_class"] == pytest.approx(0.69, abs=0.005)
    rows = {CB._name(r): r for r in d["wheels"]}
    for name in ("l3_v33:r04_j3/comp2", "l3_v34_choke:r45_j93/comp2"):            # c_th класса при p - независимым счётом
        r = rows[name]
        assert r["bore"] == "core" and r["group"] == "Ni" and r["wheel_class"] == "single"


def test_r4_transfer_band_single_al():
    """полоса переноса k_hub на одностороннее Al-колесо (пометка k_hub_transfer): отношение k_hub класса при показателе Ламе от 0,5 до
    1,25 к правилу - около -8 %..+11 % (оценка); у двустороннего класса полосы нет (c_th класса от Ламе не зависит); в
    закоммиченном пересчёте - у всех пяти колёс top50 и в alternatives.k_hub_transfer"""
    cal = S3.load_calib()
    w, _ = S3.wheel_rules(0, "Al", "CM247LC", 450.0, 0.48, 0.03, 45.0, 15.0, 180.0, False, cal, double_sided=False)
    lo, hi = w["k_hub_transfer_band"]
    assert 0.85 < lo < 1.0 < hi < 1.2 and "полоса переноса" in w["k_hub_transfer"] and "оценка" in w["k_hub_transfer"]
    b = S3.transfer_band(cal, "single", w["sigma_mech_MPa"], w["sigma_th_MPa"], w["k_hub_used"])
    assert (b["lo"], b["hi"]) == (lo, hi) and b["exp"] == list(CB.LAME_BAND)
    assert S3.transfer_band(cal, "double", 100.0, 50.0, 1.0) is None
    d = json.load(open(os.path.join(HERE, "recheck_l1_rules_KV-3.json"), encoding="utf-8"))
    x = d["alternatives"]["k_hub_transfer"]["top50"]["single/tie/Al"]
    assert x["n"] == 5 and 0.90 < x["band_lo"] < 0.94 and 1.09 < x["band_hi"] < 1.13 and x["u_min"] > x["band_hi"]   # отказ и при +11 %


def test_r4_rim_bore_unknown_and_rule_vs_3d():
    """колёса с пиком на ободе (hub_rim): yr у расточки не известен (bore_yr None, верхняя оценка k_yr 1,38-1,74), такие колёса не
    считаются «3D прошло» (rule_vs_3d: bore_unknown); при решении c правило ни у одного колеса 3D не мягче (rule_softer 0, наименьшее
    u/yr_3D по сплаву >= 1), при общем k_hub у никеля 0,943 - цельное колесо на пределе прошло бы L1 и не прошло L3"""
    d = _calib_full()
    rc = d["rim_check"]
    assert rc["bore_yr_known"] is False and all(x["bore_yr"] is None for x in rc["wheels"])
    assert rc["bore_k_yr_upper_range"] == [pytest.approx(1.384, abs=1e-3), pytest.approx(1.74, abs=1e-3)]
    assert rc["bore_k_yr_upper_range"][0] > d["k_hub"] and rc["rim_combos"] == ["double/Ni", "single/Al", "single/Ni"]
    assert rc["no_bore_data"] == ["single/Al"] and rc["bore_unconverged_only"] == ["double/Ni"]        # круг 5: по колёсам
    assert "не известен" in rc["note"] and "не считаются" in rc["note"]
    rv = d["rule_vs_3d"]
    for m in ("l3raw_solid", "common"):
        c = rv[m]["counts"]
        assert c["bore_unknown"] == rc["n"] == 7 and c.get("rule_softer", 0) == 0 and c["rule_stricter"] == 1
        assert [x["wheel"] for x in rv[m]["wheels"] if x["category"] == "rule_stricter"] == ["l3_v33:r04_j3/comp1"]
    assert all(v >= 1.0 for v in rv["l3raw_solid"]["min_rule_over_3d"].values())
    assert rv["common"]["min_rule_over_3d"]["Ni"] == pytest.approx(0.943, abs=1e-3)


def test_r4_blade_mid_soft_flag_fixture():
    """пик лопатки в середине пера: оценка blade_mid_est > 1 - мягкий флаг blade_mid_cN (не отказ) в правилах колеса, в пересчёте
    (soft) и в отборе уровня 1 (merge_l1.early_check - варианты на раннюю проверку L2/3D). FIXTURE: калибровка и записи отбора"""
    import merge_l1 as MG
    cal = dict(CALIB_FIX, blade_mid_check=dict(ratio_max=1.274))                    # FIXTURE
    args = (0, "Ti64", "CM247LC", 450.0, 0.48, 0.03, 45.0, 15.0, 180.0, False)
    w, R = S3.wheel_rules(*args, cal)
    f = next(r for r in R if r["code"] == f"{S3.BLADE_MID_SOFT}1")
    assert f["soft"] and f["val"] == pytest.approx(w["te_ratio"] * 1.274, rel=1e-5) and f["ok"] == (w["te_ratio"] * 1.274 <= 1.0)
    assert "не защищает" in w["blade_mid_est"]["status"]
    _, R0 = S3.wheel_rules(*args, CALIB_FIX)
    assert not any(r["code"].startswith(S3.BLADE_MID_SOFT) for r in R0)            # без blade_mid_check флага нет
    top = [dict(div_rank=1, j=10, idx=5, soft_flags=["creep_cw2", "blade_mid_c1", "blade_mid_c2"]), dict(div_rank=2, j=11, idx=6),
           dict(div_rank=3, j=12, idx=7, soft_flags=["creep_cw2"])]                    # FIXTURE
    ec = MG.early_check(top)
    assert ec["n_blade_mid"] == 1 and ec["blade_mid"] == [dict(div_rank=1, j=10, idx=5, stages=["1", "2"])]
    d = json.load(open(os.path.join(HERE, "recheck_l1_rules_KV-3.json"), encoding="utf-8"))
    bm = d["alternatives"]["blade_mid_est"]["top50"]
    assert bm["over_1"] == len(bm["over_1_list"]) == bm["soft_flags_v35"] == 57 and bm["over_1_te_ok"] == 17
    assert all(x["est"] > 1.0 for x in bm["over_1_list"])
    assert not any(f["code"].startswith(S3.BLADE_MID_SOFT) for g in d["groups"].values() for r in g for f in r["rules"]["v35"]["failed"])


def test_r4_class_effect_confounding_fixture():
    """текст class_effect из данных: сплав в классе, где все колёса одного соединения, - отделяется; где сплав совпадает с
    соединением (один сплав - цельные, другой - на стяжке) - смешан. FIXTURE"""
    def row(name, cls, grp, k, k0, bore):
        key, part = name.split("/")
        return dict(run="FIXTURE", key=key, part=part, wheel_class=cls, group=grp, twin_key=name, flags=[], bore=bore,
                    hub=dict(k_yr=k, k_yr_c0=k0, sigma_mech_MPa=400.0, sigma_th_MPa=100.0))
    rows = [row("a/comp1", "double", "Al", 0.84, 0.95, "tie"), row("b/comp1", "double", "Ti64", 0.85, 0.82, "tie"),
            row("c/comp2", "single", "Ni", 1.17, 1.20, "core"), row("d/comp2", "single", "Ti64", 1.19, 1.17, "tie")]
    used = [CB._name(r) for r in rows]
    bca = CB.by_class_alloy(rows, used)
    assert not bca["double"]["confounded"] and bca["single"]["confounded"]
    txt = CB._class_effect(None, {}, bca, CB.thermal_block(rows, used, None, 0.5))
    dbl, sgl = txt.split("одностороннее")
    assert "сплав отделяется" in dbl and "смешан" not in dbl and "сплав смешан с соединением ротора" in sgl
    rows[3]["bore"] = "core"                                                    # и Ti64 цельный - соединение одно, сплав отделяется
    bca2 = CB.by_class_alloy(rows, used)
    assert not bca2["single"]["confounded"] and bca2["single"]["separable_by"] == ["solid"]


def _ru(x, nd):
    return f"{x:.{nd}f}".replace(".", ",")


def test_r4_readme_numbers_match_delta():
    """числа README (раздел «L1 v3.5») о сравнении пересчётов - из закоммиченных файлов сравнения: круг 4 против c2ab68a
    (recheck_l1_rules_KV-3_delta.json), круг 3 против fdbd43c и против круга 2 (замороженные ..._delta_fdbd43c_c2ab68a.json,
    ..._delta_afb2d0a_c2ab68a.json); строки собираются из файлов и ищутся в README дословно"""
    readme = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()
    sec = readme[readme.index("## L1 v3.5"):readme.index("## Что не закрыто")]
    ld = lambda f: json.load(open(os.path.join(HERE, f), encoding="utf-8"))          # noqa: E731
    cur, f1, f2 = ld("recheck_l1_rules_KV-3_delta.json"), ld("recheck_l1_rules_KV-3_delta_fdbd43c_c2ab68a.json"), \
        ld("recheck_l1_rules_KV-3_delta_afb2d0a_c2ab68a.json")
    lab = {"top50": "top50", "l3_v33": "L3 v3.3", "l3_v34": "L3 v3.4"}
    want = []
    ti = f1["groups"]["top50"]["comp_rules_by_alloy"]["yield_c"]["Ti64"]              # строка D3 и строка «по сплавам»
    want.append(f"у Ti64 в top50 мягче у {ti['softer']} проверок и строже у {ti['stricter']}, u_new/u_old "
                f"{_ru(ti['u_ratio_min'], 3)}–{_ru(ti['u_ratio_max'], 3)}")
    want.append(f"`yield_c` у Ti64 строже у {ti['stricter']} и мягче у {ti['softer']}, u_new/u_old "
                f"{_ru(ti['u_ratio_min'], 4)}–{_ru(ti['u_ratio_max'], 4)}")
    ni = f1["groups"]["top50"]["comp_rules_by_alloy"]["yield_c"]["Ni"]
    want.append(f"`yield_c` у Ni строже у всех {ni['stricter']}, u_new/u_old {_ru(ni['u_ratio_min'], 4)}–{_ru(ni['u_ratio_max'], 4)}")
    for g, x in f1["groups"].items():                                                   # таблица «круг 3 против fdbd43c»
        for fam, c in x["comp_rules"].items():
            want.append(f"| {lab[g]} | `{fam}` | {c['stricter']} | {c['softer']} | {c['first_checked']} | {c['fail_old']} → "
                        f"{c['fail_new']} | {c['pass_to_fail']} | {c['fail_to_pass']} |")
        r = x["reasons_variants"]
        want.append(f"| {lab[g]} | {r['yield_c']['old']} → {r['yield_c']['new']} | {r['te_c']['old']} → {r['te_c']['new']} |")
    for g, x in cur["groups"].items():                                                  # таблица «против круга 3»
        c, r = x["comp_rules"]["yield_c"], x["reasons_variants"]["yield_c"]
        want.append(f"| {lab[g]} | {c['stricter']} / {c['softer']} / {c['same']} | {c['fail_old']} → {c['fail_new']} | "
                    f"{c['pass_to_fail']} | {r['old']} → {r['new']} |")
    bw = cur["groups"]["top50"]["comp_rules_by_wheel"]["yield_c"]
    want.append(f"двусторонних {bw['double/solid/Ni']['stricter']}: отказов {bw['double/solid/Ni']['fail_old']} → "
                f"{bw['double/solid/Ni']['fail_new']}; односторонних {bw['single/solid/Ni']['stricter']}:\n"
                f"{bw['single/solid/Ni']['fail_old']} → {bw['single/solid/Ni']['fail_new']}")
    cal = S3.load_calib()
    want.append(f"ровно в k_hub_l3raw/k_hub = {_ru(cal['l3_gate']['k_hub_l3raw'] / cal['k_hub'], 4)} раза")
    y = f2["groups"]["top50"]["comp_rules"]["yield_c"]                                  # против круга 2
    want.append(f"Отказов `yield_c` в top50 {y['fail_old']} → {y['fail_new']}")
    want.append(f"Отказ → «прошло» у {y['fail_to_pass']} колёс Ti64 двусторонних в top50")
    y3, y4 = f2["groups"]["l3_v33"]["comp_rules"]["yield_c"], f2["groups"]["l3_v34"]["comp_rules"]["yield_c"]
    assert (y3["fail_old"], y3["fail_new"], y3["fail_to_pass"]) == (y4["fail_old"], y4["fail_new"], y4["fail_to_pass"])
    want.append(f"L3 v3.3 и L3 v3.4 — в каждом отказов `yield_c` {y3['fail_old']} → {y3['fail_new']}")
    missing = [w for w in want if w not in sec]
    assert not missing, missing



# =========================================================================== C7. замечания проверки 10.12, круг 5
def _readme_sec_norm():
    """раздел «L1 v3.5» README без переносов строк и отступов (строки ищутся по тексту, а не по раскладке)"""
    readme = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()
    return " ".join(readme[readme.index("## L1 v3.5"):readme.index("## Что не закрыто")].split())


def _ldj(f):
    return json.load(open(os.path.join(HERE, f), encoding="utf-8"))


def test_r5_readme_reasons_from_summary():
    """таблица «Причины v3.5» README - из summary.*.v35.reasons закоммиченного пересчёта: у причины, общей для трёх наборов, в каждой
    ячейке «вариантов (у скольких - единственная)», причины только top50 - строкой ниже, v35_all - так же; вариант, у которого при
    v35_common единственной причиной была creep_bl, а при v35 (решение c) добавился yield_c, - r20_j2163: u обеих ступеней из записи
    пересчёта (v35 - значение/предел правила, v35_common - yr_L1·общий k_hub)"""
    sec = _readme_sec_norm()
    d = _ldj("recheck_l1_rules_KV-3.json")
    S = {g: d["summary"][g]["v35"]["reasons"] for g in ("top50", "l3_v33", "l3_v34")}
    cell = lambda x: f"{x['variants']} ({x['only_reason']})"                         # noqa: E731
    common = [f for f in S["top50"] if all(f in S[g] for g in S)]
    extra = [f for f in S["top50"] if f not in common]
    want = [f"`{f}` | " + " | ".join(cell(S[g][f]) for g in S) + " |" for f in common]
    want.append("В top50 ещё " + " и ".join(f"`{f}` {cell(S['top50'][f])}" for f in extra) + ".")
    a = d["summary"]["top50"]["v35_all"]["reasons"]
    want.append(f"Со всеми колёсами (`v35_all`) в top50 `yield_c` {a['yield_c']['variants']}, `te_c` {a['te_c']['variants']}.")
    assert all(x["only_reason"] == 0 for g in S for x in S[g].values())
    want.append("Единственной причины нет ни у одного варианта.")
    cal = S3.load_calib()
    moved = []
    for r in d["groups"]["top50"]:
        fc = [f["code"] for f in r["rules"]["v35_common"]["failed"]]
        fy = [f for f in r["rules"]["v35"]["failed"] if f["code"].startswith("yield_c")]
        if fc == ["creep_bl"] and fy:
            moved.append((r, fy))
    assert [r["key"] for r, _ in moved] == ["r20_j2163"]
    r, fy = moved[0]
    st = {w["stage"]: w for w in r["detail"]["comp_v35"]}
    un = [f["val"] / f["lim"] for f in fy]
    uc = [st[int(f["code"][len("yield_c"):])]["yield_ratio"] * cal["k_hub"] for f in fy]
    assert len(fy) == 2 and all(u > 1.0 for u in un) and all(1.0 - 0.003 <= u <= 1.0 for u in uc)     # в пределах 0,3 % от предела
    assert r["concept"]["rotor_join"] == "сварка" and all(w["group"] == "Ni" and w["solid"] for w in st.values())
    assert st[1]["wheel_class"] == "double"
    want.append(f"у {r['key']} (ротор «{r['concept']['rotor_join']}», цельные Ni-колёса, 1-я ступень двусторонняя)")
    want.append(f"с u {_ru(uc[0], 4)} и {_ru(uc[1], 4)} — в пределах 0,3 % от предела")
    want.append(f"С k_hub_l3raw u {_ru(un[0], 4)} и {_ru(un[1], 4)} — отказ `yield_c` обеих ступеней")
    want.append(f"(u {_ru(un[0], 4)} и {_ru(un[1], 4)} против {_ru(uc[0], 4)} и {_ru(uc[1], 4)})")
    missing = [w for w in want if w not in sec]
    assert not missing, missing


def test_r5_readme_wheel_sums_and_band():
    """числа README о колёсах - из закоммиченных файлов: суммы по колёсам сравнения с кругом 3 (comp_rules_by_wheel: Al и Ti64 - все
    на стяжке, «так же»; цельные Ni - строже; доли новых отказов двусторонних и односторонних), полоса переноса одностороннего Al,
    её значение при p = 0 и диапазон u (alternatives.k_hub_transfer). Строки собираются из файлов"""
    sec = _readme_sec_norm()
    cur = _ldj("recheck_l1_rules_KV-3_delta.json")
    g = cur["groups"]["top50"]
    bw = g["comp_rules_by_wheel"]["yield_c"]
    n = lambda v: sum(v.get(k, 0) for k in ("stricter", "softer", "same", "first_checked"))       # noqa: E731
    al = {k: v for k, v in bw.items() if k.endswith("/Al")}
    ti = {k: v for k, v in bw.items() if k.endswith("/Ti64")}
    ni = {k: v for k, v in bw.items() if k.endswith("/Ni")}
    assert all("/tie/" in k and n(v) == v["same"] for k, v in {**al, **ti}.items())
    assert all("/solid/" in k and n(v) == v["stricter"] for k, v in ni.items())
    want = [f"Al ({sum(map(n, al.values()))}) и Ti64 ({sum(map(n, ti.values()))}), все на стяжке, — так же",
            f"строже — все {sum(map(n, ni.values()))} цельных Ni-колеса"]
    dd, ds = bw["double/solid/Ni"], bw["single/solid/Ni"]
    p2f = g["comp_rules"]["yield_c"]["pass_to_fail"]
    d_new, s_new = dd["fail_new"] - dd["fail_old"], ds["fail_new"] - ds["fail_old"]
    assert d_new + s_new == p2f and g["comp_rules"]["yield_c"]["fail_to_pass"] == 0
    want.append(f"из {p2f} новых отказов `yield_c` top50 («прошло → отказ», против c2ab68a) {d_new} — у двусторонних цельных "
                f"Ni-колёс (отказов {dd['fail_old']} → {dd['fail_new']}), {s_new} — у односторонних ({ds['fail_old']} → {ds['fail_new']})")
    want.append(f"({d_new} из {p2f} новых отказов `yield_c` top50)")
    x = _ldj("recheck_l1_rules_KV-3.json")["alternatives"]["k_hub_transfer"]["top50"]["single/tie/Al"]
    assert x["band_lo"] < 1.0 < x["band_hi"] < x["band_p0_lo"] <= x["band_p0_hi"] < x["u_min"]          # отказ и при p = 0
    pc = lambda v: round(abs(v - 1.0) * 100)                                                            # noqa: E731
    want += [f"top50 {_ru(x['band_lo'], 3)}–{_ru(x['band_hi'], 3)}, то есть около −{pc(x['band_lo'])} %…+{pc(x['band_hi'])} % (оценка)",
             f"у тех же колёс {_ru(x['band_p0_lo'], 3)}–{_ru(x['band_p0_hi'], 3)}, то есть +{pc(x['band_p0_lo'])}…+{pc(x['band_p0_hi'])} %",
             f"u этих колёс {_ru(x['u_min'], 3)}–{_ru(x['u_max'], 3)}: отказ и на верхнем краю полосы, и при p = 0",
             f"на 11 %, при p = 0 — на {pc(x['band_p0_lo'])}–{pc(x['band_p0_hi'])} %"]
    assert pc(x["band_hi"]) == 11
    missing = [w for w in want if w not in sec]
    assert not missing, missing
    full = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()                # таблица файлов: наборы и замороженные сравнения
    row = next(ln for ln in full.splitlines() if ln.startswith("| `recheck_l1_rules.py`"))
    assert "v35_common" in row and "v35_l3raw" not in row and "решение `l3_gate` c" in row
    assert set(RC.SETS) <= {w.strip(" (),:`") for w in row.replace(",", " ").split()}
    assert any(ln.startswith("| `recheck_l1_rules_KV-3_delta_fdbd43c_c2ab68a.json`, `recheck_l1_rules_KV-3_delta_afb2d0a_c2ab68a.json`")
               for ln in full.splitlines())


def test_r5_transfer_band_p0():
    """значение переноса при показателе Ламе 0 (вне полосы, справочно; band_p0_*) = независимый счёт по thermal.lame_sensitivity
    калибровки: k_hub одного класса при p = 0 · (σ_мех + c_th класса · σ_th) / (k_hub колеса · (σ_мех + c_th · σ_th)) у каждого колеса
    с пометкой k_hub_transfer; в полосе (p 0,5-1,25) recheck_l1_rules.transfer_at_exp даёт её края"""
    cal = S3.load_calib()
    ls = cal["thermal"]["lame_sensitivity"]
    x0 = next(x for x in ls["by_exp"] if x["lame_exp"] == 0.0)[ls["transfer_class"]]
    d = _ldj("recheck_l1_rules_KV-3.json")
    for g, rows in d["groups"].items():
        rr, band = [], []
        for r in rows:
            for w in r["detail"]["comp_v35"]:
                if w.get("k_hub_transfer") and w.get("k_hub_transfer_band"):
                    sm, sth, k = w["sigma_mech_MPa"], w["sigma_th_MPa"], w["k_hub_used"]
                    rr.append(x0["k_hub"] * (sm + x0["c_th"] * sth) / (k * (sm + cal["c_th"] * sth)))
                    b = [RC.transfer_at_exp(cal, w, p) for p in ls["band_exp"]]
                    band.append((min(y["lo"] for y in b), max(y["hi"] for y in b)))
        x = d["alternatives"]["k_hub_transfer"][g]["single/tie/Al"]
        assert len(rr) == x["n"] >= 1
        assert x["band_p0_lo"] == pytest.approx(min(rr), abs=2e-4) and x["band_p0_hi"] == pytest.approx(max(rr), abs=2e-4)
        assert min(b[0] for b in band) == pytest.approx(x["band_lo"], abs=2e-4)
        assert max(b[1] for b in band) == pytest.approx(x["band_hi"], abs=2e-4)
    assert RC.TRANSFER_P_OUT == 0.0 and RC.TRANSFER_P_OUT < ls["band_exp"][0]


def test_r5_bore_data_by_wheels():
    """данные у расточки по колёсам калибровки, а не по сочетаниям колёс hub_rim: у сочетания класса и сплава колеса с пиком на ободе
    данные есть, если у этого сочетания есть колесо с пиком ступицы не на ободе; нет - только у одностороннего Al; у двустороннего Ni
    такое колесо одно, и оно hub_unconverged; поля калибровки rim_check (rim_combos, bore_peak_wheels, no_bore_data,
    bore_unconverged_only) = этому счёту; README говорит то же"""
    c = _calib_full()
    codes = lambda r: {f["code"] for f in r["flags"]}                                     # noqa: E731
    cb = lambda r: f"{r['wheel_class']}/{r['group']}"                                     # noqa: E731
    combos = sorted({cb(r) for r in c["wheels"] if "hub_rim" in codes(r)})
    bore = {k: [r for r in c["wheels"] if cb(r) == k and "hub_rim" not in codes(r) and r["hub"].get("yr_3d") is not None]
            for k in combos}
    no_data = [k for k in combos if not bore[k]]
    unconv = [k for k in combos if bore[k] and all("hub_unconverged" in codes(r) for r in bore[k])]
    assert combos == ["double/Ni", "single/Al", "single/Ni"] and no_data == ["single/Al"] and unconv == ["double/Ni"]
    rc = c["rim_check"]
    assert (rc["rim_combos"], rc["no_bore_data"], rc["bore_unconverged_only"]) == (combos, no_data, unconv)
    assert rc["bore_peak_wheels"] == {k: [f"{r['run']}:{r['key']}/{r['part']}" for r in v] for k, v in bore.items()}
    assert "no_bore_data" in rc["note"] and "bore_unconverged_only" in rc["note"]
    dn = bore["double/Ni"][0]
    word = {5: "пяти"}[len(bore["single/Ni"])]
    sec = _readme_sec_norm()
    for w in ("Данных у расточки нет только у одностороннего Al",
              f"у одностороннего Ni пик у расточки есть у {word} цельных колёс",
              f"у двустороннего Ni — у одного колеса ({dn['run']}:{dn['key']}/{dn['part']}), и оно `hub_unconverged`",
              f"сырое k_yr {_ru(dn['hub']['k_yr_raw'], 4)}"):
        assert w in sec, w
    assert all(r["bore"] == "core" for r in bore["single/Ni"] + bore["double/Ni"])          # все - цельные (k_hub_l3raw)
    assert c["l3_gate"]["k_hub_l3raw_from"] in {f"{r['run']}:{r['key']}/{r['part']}" for r in bore["single/Ni"]}


def test_r5_rule_vs_3d_in_sample():
    """rule_vs_3d при решении c: у колёс множества, по которому взяты константы (колёса оценки k_hub - на стяжке, цельные колёса
    l3_gate - для k_hub_l3raw), u = yr_L1·k >= yr_3D по построению (k - наибольшее по ним же; отношение 1 - у колёс, задающих
    константы); вне множества (без пика на ободе) - одно колесо l3_v34_choke:r11_j3147/comp1 (hub_unconverged, на стяжке); README"""
    c = _calib_full()
    nm = lambda r: f"{r['run']}:{r['key']}/{r['part']}"                                  # noqa: E731
    ex = {x["wheel"] for x in c["excluded"]["k_hub"]}
    used = {nm(r) for r in c["wheels"]} - ex
    solid = {x["wheel"] for x in c["l3_gate"]["solid_wheels"]}
    ws = [x for x in c["rule_vs_3d"]["l3raw_solid"]["wheels"] if x["category"] != "bore_unknown"]
    ins = [x for x in ws if (x["wheel"] in solid if x["solid"] else x["wheel"] in used)]
    out = [x for x in ws if x not in ins]
    assert all(x["u"] / x["yr_3d_raw"] >= 1.0 - 2e-4 for x in ins)
    tight = {x["wheel"] for x in ins if abs(x["u"] / x["yr_3d_raw"] - 1.0) < 2e-4}
    assert {c["k_hub_from"], c["l3_gate"]["k_hub_l3raw_from"]} <= tight
    assert [x["wheel"] for x in out] == ["l3_v34_choke:r11_j3147/comp1"] and not out[0]["solid"]
    fl = next(r for r in c["wheels"] if nm(r) == out[0]["wheel"])["flags"]
    assert "hub_unconverged" in {f["code"] for f in fl}
    sec = _readme_sec_norm()
    for w in (f"{len(ins)} из {len(ws)} колёс без пика на ободе входят в множество",
              f"{out[0]['wheel']} (`hub_unconverged`, на стяжке): правило и 3D проходят вместе, u/yr_3D "
              f"{_ru(out[0]['u'] / out[0]['yr_3d_raw'], 2)}", "поэтому у них u ≥ yr_3D по построению"):
        assert w in sec, w
    assert out[0]["category"] == "pass_both"
    rv = c["rule_vs_3d"]
    assert [x["wheel"] for x in ws if x["in_k_set"]] == [x["wheel"] for x in ins] and rv["l3raw_solid"]["out_of_k_set"] == [out[0]["wheel"]]
    assert "по построению" in rv["l3raw_solid"]["note"] and "out_of_k_set" in rv["l3raw_solid"]["note"]
    wc = [x for x in rv["common"]["wheels"] if x["category"] != "bore_unknown"]                # при общем k_hub цельные - вне множества
    assert rv["common"]["out_of_k_set"] == [x["wheel"] for x in wc if x["solid"] or x["wheel"] not in used]


def test_r5_merge_entry_soft_flags_to_early_check():
    """мягкие флаги записи уровня 1 (столбец soft, «код|код») доходят до отбора: merge_l1.entry кладёт их в soft_flags, early_check
    перечисляет вариант с blade_mid_cN и его ступени; запись без soft - без soft_flags. FIXTURE: записи уровня 1"""
    import funnel_space as FS
    import merge_l1 as MG

    def rec(j, soft):
        r = {c: None for c in L1.COLUMNS}
        r.update(j=j, idx=500 + j, arch=FS.ARCH_KEYS[0], niche="FIXTURE", score=5.0, _adj=5.0, _pen=0.0, comp="2Ц", turb="Р", nt=1,
                 npt=1, rotors=1, cores=1, inlet="одн", cool="K", comb="FIXTURE", bear="масло", rotor_join="сварка", m_cw="литьё",
                 mat_cw="Ni", m_tw="литьё", mat_tw="K418", recup="нет", soft=soft)                  # FIXTURE
        return r
    R = [rec(10, "creep_cw2|blade_mid_c1"), rec(11, None), rec(12, "creep_cw2")]
    top = [MG.entry(r, None, [r], k, {}) for k, r in enumerate(R)]
    assert top[0]["soft_flags"] == ["creep_cw2", "blade_mid_c1"] and "soft_flags" not in top[1]
    assert top[2]["soft_flags"] == ["creep_cw2"]
    ec = MG.early_check(top)
    assert ec["n_blade_mid"] == 1 and ec["blade_mid"] == [dict(div_rank=1, j=10, idx=510, stages=["1"])]


def test_r5_l3_gate_b_whitespace_job():
    """вариант b решения l3_gate: номер задачи 3D из одних пробелов - не записан (отказ), как и пустой; номер закоммиченной задачи
    fea_mass с пробелами по краям - принят (сравнивается без них). FIXTURE: номера задачи"""
    for job in ("", " ", "  ", "\t\n"):
        why = CB.l3_gate_problems("b", "common", pending_3d=job)
        assert len(why) == 1 and "L3_GATE_PENDING_3D" in why[0] and "fea_mass" not in why[0], repr(job)
    real = sorted(CB.fea_mass_job_names())[0]
    assert CB.l3_gate_problems("b", "common", pending_3d=f" {real}\t") == []


def test_r5h_k_hub_transfer_l3raw():
    """пометка k_hub_transfer называет базу k: при k_hub_l3raw (цельное колесо, решение c) - k_hub_l3raw, число цельных колёс и
    колесо, задающее k, перенос не по тепловому члену; при общем k_hub - перенос по тепловому члену. В пересчёте так у всех колёс
    с пометкой (двустороннее Ni - k_hub_l3raw, одностороннее Al - тепловой член). FIXTURE: калибровка"""
    g3 = dict(k_hub_l3raw=1.5, k_hub_l3raw_from="FIXTURE:r00_j0/comp2", solid_wheels=[dict(wheel="FIXTURE:a"), dict(wheel="FIXTURE:b")])
    cal = dict(CALIB_FIX, c_th=0.8, thermal=dict(covered=["single/Ni"]), l3_gate=g3)                       # FIXTURE
    args = (0, "Ni", "CM247LC", 450.0, 0.48, 0.03, 45.0, 15.0, 180.0)
    w, _ = S3.wheel_rules(*args, True, cal, double_sided=True, k_mode="l3raw_solid")
    t = w["k_hub_transfer"]
    assert w["k_hub_used_basis"] == S3.KH_L3RAW_BASIS and t.startswith("double/Ni:")
    for x in ("k = k_hub_l3raw 1.5000", "по 2 цельным колёсам", "FIXTURE:r00_j0/comp2", "не по тепловому члену", "не проверено 3D"):
        assert x in t, x
    assert "перенесён по тепловому члену" not in t
    w, _ = S3.wheel_rules(*args, False, cal, double_sided=True, k_mode="l3raw_solid")                  # на стяжке - общий k_hub
    assert "перенесён по тепловому члену (c_th 0.800" in w["k_hub_transfer"] and "k_hub_l3raw" not in w["k_hub_transfer"]
    d = json.load(open(os.path.join(HERE, "recheck_l1_rules_KV-3.json"), encoding="utf-8"))
    n = collections.Counter()
    for g in d["groups"].values():
        for r in g:
            for x in r["detail"].get("comp_v35") or []:
                if x.get("k_hub_transfer"):
                    l3 = x["k_hub_used_basis"] == S3.KH_L3RAW_BASIS
                    assert ("k_hub_l3raw" in x["k_hub_transfer"]) == l3 and ("перенесён по тепловому члену" in x["k_hub_transfer"]) != l3
                    n[(f"{x['wheel_class']}/{x['group']}", l3)] += 1
    assert set(n) == {("double/Ni", True), ("single/Al", False)} and n[("single/Al", False)] == 7


def test_r5h_l3_gate_a_l3_side(monkeypatch, tmp_path):
    """вариант a l3_gate по фактическому состоянию стороны L3: нужен флаг reverdict_l3_solid.APPLIED_TO_L3 и файл отбора или задач
    L3 со ссылкой solid_verdict на reverdict_l3_solid_KV-3.json с текущим sha256; сейчас в ветке нет ни того, ни другого. FIXTURE:
    файлы L3"""
    ok, refs, why = CB.l3_side_applied()
    assert not ok and refs == [] and len(why) == 2 and not RV.APPLIED_TO_L3
    assert any(CB.glob.glob(os.path.join(CB.REPO, g)) for g in CB.L3_SIDE_GLOBS)        # шаблоны находят файлы L3 ветки
    sha = CB._sha(os.path.join(CB.REPO, RV.OUT))
    good = tmp_path / "l3_select_FIXTURE_good.json"
    good.write_text(json.dumps(dict(note="FIXTURE", solid_verdict=dict(file=RV.OUT, sha256=sha))))
    (tmp_path / "l3_select_FIXTURE_old.json").write_text(json.dumps(dict(note="FIXTURE", solid_verdict=dict(file=RV.OUT, sha256="0" * 64))))
    (tmp_path / "l3_select_FIXTURE_bad.json").write_text("FIXTURE not json")
    gl = (str(tmp_path / "l3_select_*.json"),)
    ok, refs, why = CB.l3_side_applied(gl)
    assert not ok and len(refs) == 1 and refs[0].endswith("l3_select_FIXTURE_good.json") and why == ["reverdict_l3_solid.APPLIED_TO_L3 = False"]
    monkeypatch.setattr(RV, "APPLIED_TO_L3", True)
    assert CB.l3_side_applied(gl)[0] and not CB.l3_side_applied()[0]                    # флаг без ссылки - не применён
    good.unlink()
    assert not CB.l3_side_applied(gl)[0]                                               # ссылка на прежний sha256 - не применён
    assert "solid_verdict" in CB.l3_gate_problems("a", "common")[0]
    monkeypatch.setattr(CB, "L3_SIDE_GLOBS", gl)
    assert "solid_verdict" in CB.l3_gate_problems("a", "common")[0]


def test_r5h_l3_gate_b_fea_mass_job(monkeypatch, tmp_path):
    """вариант b l3_gate: номер задачи должен называть задачу закоммиченного файла задач fea_mass (jobs[].name); имена читаются из
    всех файлов задач fea_mass ветки. FIXTURE: номер задачи и файл задач"""
    names = CB.fea_mass_job_names()
    # ожидание - другим способом (обход папки fea_mass, а не glob): все файлы задач jobs*.json на любой глубине, по порядку пути;
    # среди них обязательно v33, v34_choke и l3_lame (список не закрыт: новый файл задач fea_mass тест не роняет)
    root = os.path.join(HERE, "..", "fea_mass")
    files = sorted(os.path.relpath(os.path.join(d, f), root).replace(os.sep, "/")
                   for d, _, fs in os.walk(root) for f in fs if f.startswith("jobs") and f.endswith(".json"))
    assert {"jobs_fea_mass_l3_v33.json", "jobs_fea_mass_l3_v34_choke.json", "l3_lame/jobs_fea_mass_l3_lame.json"} <= set(files)
    want = {}
    for f in files:
        for j in json.load(open(os.path.join(root, f), encoding="utf-8"))["jobs"]:
            want.setdefault(j["name"], f"routes/gtu/fea_mass/{f}")
    assert names == want and len(names) >= 2
    assert any(v == "routes/gtu/fea_mass/l3_lame/jobs_fea_mass_l3_lame.json" for v in names.values())
    for job in sorted(names)[:2]:
        assert CB.l3_gate_problems("b", "common", pending_3d=job) == []
    why = CB.l3_gate_problems("b", "common", pending_3d="FIXTURE-fea3d-none")
    assert len(why) == 1 and "FIXTURE-fea3d-none" in why[0] and CB.FEA_MASS_JOBS_GLOB in why[0]
    (tmp_path / "jobs_FIXTURE.json").write_text(json.dumps(dict(note="FIXTURE", jobs=[dict(name="FIXTURE-fea3d-none"), "bad", {}])))
    (tmp_path / "jobs_FIXTURE_bad.json").write_text("FIXTURE not json")
    monkeypatch.setattr(CB, "FEA_MASS_JOBS_GLOB", str(tmp_path / "jobs*.json"))
    assert list(CB.fea_mass_job_names()) == ["FIXTURE-fea3d-none"]
    assert CB.l3_gate_problems("b", "common", pending_3d="FIXTURE-fea3d-none") == []
    assert CB.l3_gate_problems("b", "common", pending_3d=sorted(names)[0])                 # вне этого файла задач - отказ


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
    """сборка jobs_l1_v35.json без отбора уровня 0 v3d, без калибровки 3D (или в другой базе) отказывает понятным текстом и файлов не
    пишет; при закоммиченных калибровке и коде (решение l3_gate 10.12.2026 - вариант c) отказ - только без входа"""
    import make_jobs_l1 as J1
    P = J1.PROFILES["v35"]
    assert P["input"].startswith("routes/gtu/funnel/l0_aws_v3d/") and P["file"] == "jobs_l1_v35.json" != J1.PROFILES["v3"]["file"]
    out = os.path.join(HERE, P["file"])
    if not os.path.exists(os.path.join(GTU, os.pardir, os.pardir, P["input"])):
        before = os.path.exists(out)
        with pytest.raises(SystemExit) as e:
            J1.write_v35(str(tmp_path))
        msg = str(e.value)
        assert "уровень 0 v3d ещё не посчитан" in msg and "make_jobs_l0.py --v3d" in msg and msg.count("\n  - ") == 1   # одна причина
        assert os.path.exists(out) == before
    have = dict(P, input="routes/gtu/funnel/l0_aws_v3c/funnel_l0_select_KV-3_n200000.json")    # любой лежащий файл - только наличие
    assert J1.v35_ready(have) == (True, [])                                  # закоммиченная калибровка, решение c - согласовано
    assert S3.load_calib()["l3_gate"]["decision_code"] == CB.L3_GATE_DECISION == "c" and S3.HUB_K_MODE == "l3raw_solid"
    gate = dict(decided=True, decision_code="c", k_hub_l3raw=1.5)            # FIXTURE: решение c в калибровке
    monkeypatch.setattr(S3, "load_calib", lambda path=None: dict(CALIB_FIX, l3_gate=gate))
    assert J1.v35_ready(have) == (True, [])
    monkeypatch.setattr(S3, "load_calib", lambda path=None: None)
    ok, why = J1.v35_ready(have)
    assert not ok and "нет калибровки 3D" in why[0] and len(why) == 1
    monkeypatch.setattr(S3, "load_calib", lambda path=None: dict(CALIB_FIX, k_hub_basis="sigma", l3_gate=gate))
    ok, why = J1.v35_ready(have)
    assert not ok and "в базе 'sigma'" in why[0]
    monkeypatch.setattr(S3, "load_calib", lambda path=None: dict(CALIB_FIX, k_hub_ys_T="Tmean", l3_gate=gate))       # калибровка до D3
    ok, why = J1.v35_ready(have)
    assert not ok and "σ0,2(Tmean)" in why[0] and "D3" in why[0] and len(why) == 1
    monkeypatch.setattr(S3, "load_calib", lambda path=None: dict(CALIB_FIX, k_hub_model=None, l3_gate=gate))        # без теплового члена
    ok, why = J1.v35_ready(have)
    assert not ok and "модель None" in why[0]


def test_r4_l3_gate_decision_consistency(monkeypatch, tmp_path):
    """решение l3_gate - код a / b / c (None - не принято), иное - ошибка; сборка L1 v3.5 проверяет согласованность решения с кодом
    и калибровкой: c - нужен HUB_K_MODE "l3raw_solid" и k_hub_l3raw в калибровке; a - вердикт L3 цельных колёс с поправкой Ламе
    применён на стороне L3 (reverdict_l3_solid.APPLIED_TO_L3); b - записанная задача 3D цельного колеса без ложного отверстия; код
    решения в калибровке = в коде. FIXTURE: калибровки и номер задачи"""
    import make_jobs_l1 as J1
    have = dict(J1.PROFILES["v35"], input="routes/gtu/funnel/l0_aws_v3c/funnel_l0_select_KV-3_n200000.json")
    assert CB.L3_GATE_OPTIONS == ("a", "b", "c") and CB.l3_gate_code() == "c" and CB.l3_gate_code("a") == "a"
    for bad in ("d", "C", "", 1):
        with pytest.raises(ValueError):
            CB.l3_gate_code(bad)
        with pytest.raises(ValueError):
            CB.l3_gate_problems(bad)
    assert CB.l3_gate_problems("c", "l3raw_solid") == [] and CB.l3_gate_problems("c") == []
    assert CB.l3_gate_problems(None)[0].startswith("l3_gate не решён")
    assert "требует 'l3raw_solid'" in CB.l3_gate_problems("c", "common")[0]
    assert "требует 'l3raw_solid'" in CB.l3_gate_problems("c", "by_class")[0]
    assert "APPLIED_TO_L3" in " ".join(CB.l3_gate_problems("a", "common", l3_applied=False))
    assert CB.l3_gate_problems("a", "common", l3_applied=True) == [] and CB.l3_gate_problems("a", "by_class", l3_applied=True) == []
    assert any("требует" in x for x in CB.l3_gate_problems("a", "l3raw_solid", l3_applied=True))
    assert "L3_GATE_PENDING_3D" in CB.l3_gate_problems("b", "common", pending_3d="")[0]
    assert "fea_mass" in CB.l3_gate_problems("b", "common", pending_3d="FIXTURE-job-l3gate-b")[0]      # нет в файлах задач fea_mass
    assert CB.l3_gate_problems("b", "common", pending_3d="FIXTURE-job-l3gate-b", fea_jobs={"FIXTURE-job-l3gate-b": "FIXTURE"}) == []
    assert CB.l3_gate_problems("a", "common") and not RV.APPLIED_TO_L3                     # по умолчанию: reverdict не применён
    gate = lambda code, **kw: dict(CALIB_FIX, l3_gate=dict(decided=code is not None, decision_code=code, **kw))   # noqa: E731 FIXTURE
    monkeypatch.setattr(S3, "load_calib", lambda path=None: gate("c", k_hub_l3raw=1.5))
    monkeypatch.setattr(S3, "HUB_K_MODE", "common")                          # c при общем k_hub - отказ
    ok, why = J1.v35_ready(have)
    assert not ok and "требует 'l3raw_solid'" in why[0] and len(why) == 1
    monkeypatch.setattr(S3, "HUB_K_MODE", "l3raw_solid")
    monkeypatch.setattr(S3, "load_calib", lambda path=None: gate("c"))     # c без k_hub_l3raw в калибровке - отказ
    ok, why = J1.v35_ready(have)
    assert not ok and "нет l3_gate.k_hub_l3raw" in why[0]
    monkeypatch.setattr(S3, "load_calib", lambda path=None: gate("a"))     # калибровка при другом решении - отказ
    ok, why = J1.v35_ready(have)
    assert not ok and "пересобрать calib_l1_from_3d.py" in why[0] and "'a'" in why[0]
    monkeypatch.setattr(S3, "load_calib", lambda path=None: gate("z"))
    with pytest.raises(ValueError):
        J1.v35_ready(have)
    monkeypatch.setattr(CB, "L3_GATE_DECISION", None)                       # не решено - отказ
    monkeypatch.setattr(S3, "load_calib", lambda path=None: gate(None))
    ok, why = J1.v35_ready(have)
    assert not ok and why[0].startswith("l3_gate не решён")
    monkeypatch.setattr(CB, "L3_GATE_DECISION", "x")                        # неизвестный код - ошибка, не отказ
    with pytest.raises(ValueError):
        J1.v35_ready(have)
    monkeypatch.setattr(CB, "L3_GATE_DECISION", "a")                        # a: общий k_hub и вердикт L3 с поправкой
    monkeypatch.setattr(S3, "load_calib", lambda path=None: gate("a"))
    monkeypatch.setattr(S3, "HUB_K_MODE", "common")
    ok, why = J1.v35_ready(have)
    assert not ok and "APPLIED_TO_L3" in why[0] and len(why) == 1
    monkeypatch.setattr(RV, "APPLIED_TO_L3", True)                          # одного флага мало: нужна ссылка файла L3 (круг 5)
    ok, why = J1.v35_ready(have)
    assert not ok and "solid_verdict" in why[0] and "APPLIED_TO_L3 = False" not in why[0]
    l3f = tmp_path / "l3_select_FIXTURE.json"                                 # FIXTURE: файл отбора L3 со ссылкой на вердикт
    l3f.write_text(json.dumps(dict(note="FIXTURE", solid_verdict=dict(file=RV.OUT, sha256=CB._sha(os.path.join(CB.REPO, RV.OUT))))))
    monkeypatch.setattr(CB, "L3_SIDE_GLOBS", (str(tmp_path / "l3_select_*.json"),))
    assert J1.v35_ready(have) == (True, [])
    monkeypatch.setattr(CB, "L3_GATE_DECISION", "b")                        # b: общий k_hub и записанная задача 3D
    monkeypatch.setattr(S3, "load_calib", lambda path=None: gate("b"))
    ok, why = J1.v35_ready(have)
    assert not ok and "L3_GATE_PENDING_3D" in why[0]
    monkeypatch.setattr(CB, "L3_GATE_PENDING_3D", "FIXTURE-job-l3gate-b")
    ok, why = J1.v35_ready(have)
    assert not ok and "fea_mass" in why[0]                                    # номер не из файла задач fea_mass - отказ
    jf = tmp_path / "jobs_FIXTURE.json"                                       # FIXTURE: файл задач с этим номером
    jf.write_text(json.dumps(dict(note="FIXTURE", jobs=[dict(name="FIXTURE-job-l3gate-b")])))
    monkeypatch.setattr(CB, "FEA_MASS_JOBS_GLOB", str(tmp_path / "jobs*.json"))
    assert J1.v35_ready(have) == (True, [])
    monkeypatch.setattr(S3, "HUB_K_MODE", "l3raw_solid")                    # b при k_hub_l3raw - отказ
    assert not J1.v35_ready(have)[0]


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
