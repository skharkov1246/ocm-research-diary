"""Правила прочности уровня 1 v3.5 (strength_l1_3d, funnel_l1.STRENGTH_V35) и их калибровка по 3D (calib_l1_from_3d.py), пересчёт
по готовым записям (recheck_l1_rules.py). Разбор отказов 3D L3 v3.3 (07.12.2026).

Проверки:
  D. корень пера: формула frame3 с сужением по положению ступени и (H2+H3)/2 повторяет frame3_fea_results.json на всех трёх ступенях
     frame3 (на 3-й - 468,79 МПа, то есть прежний K_T там, где он калиброван); сужение 0,7/0,6/0,4 и линейно для n ≠ 3; сплав
     лопаток СТ - как parts3d (печать -> mat_tw);
  B. СТ: разгон 120 % - по худшей по разгону ступени, длительная прочность - по худшей по ползучести (у прежнего кода - одна ступень);
  C. колёса компрессора: плотность сплава как 3D, σ0,2(T) никелевых - как materials3d (оценка), без калибровки правила текучести
     ступицы и корня кромки выключены с пометкой; с калибровкой - пороги 1/k_hub и C_te·ρU2²(b2/D2)² sin β2л;
     калибровка по частичным итогам 3D bfd5 считает C и k так же, как ручной расчёт по сетке 3D;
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
CALIB_FIX = dict(C_te=150.0, k_hub=1.25, status="FIXTURE")                     # FIXTURE: придуманная калибровка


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
def _by_hand(path, part_id):
    """C и k по сетке и статике 3D и по strength_l1.wheel - независимо от calib_l1_from_3d"""
    d = json.load(gzip.open(path, "rt", encoding="utf-8"))
    r = d["results"][0]
    p = next(x for x in r["parts"] if x["id"] == part_id)
    m, reg = p["mesh"], p["static"]["steps"][0]["regions"]
    assert p["static"]["steps"][0]["rpm_frac"] == 1.0
    U2 = math.pi * m["D2"] * p["rpm"] / 60
    rho = p["materials"]["BLADE"]["rho"]
    C = reg["blade"]["vm_peak_avg_MPa"] / (rho * U2 ** 2 * (m["b2"] / m["D2"]) ** 2 * math.sin(math.radians(m["beta2b"])) / 1e6)
    case = next(c for c in json.load(open(CASES33, encoding="utf-8"))["cases"] if c["key"] == r["key"])
    sc = case["strength"]["comp"][p["stage"] - 1]
    solid = case["concept"]["rotor_join"] in ("заодно", "сварка")
    w = ST.wheel("comp", "Ti64" if p["alloy"] == "Ti64" else "in713c", p["materials"]["HUB"]["rho"], U2,
                 0.5 * (sc["T_in_C"] + sc["T_out_C"]), solid=solid)
    return r["key"], C, reg["hub"]["vm_peak_avg_MPa"] / w["vm_MPa"]


def test_calib_from_partial_3d_by_hand():
    rows, src = CB.wheel_rows(PARTIAL, None)
    assert len(rows) == 4 and {r["key"] for r in rows} == {"r21_j428", "r25_j1018"}
    for path in PARTIAL:
        for pid in ("comp1", "comp2"):
            key, C, k = _by_hand(path, pid)
            row = next(r for r in rows if r["key"] == key and r["part"] == pid)
            assert row["blade"]["C"] == pytest.approx(C, rel=1e-4) and row["hub"]["k_L1"] == pytest.approx(k, rel=1e-4)
    doc = CB.calibrate(copy.deepcopy(rows), src)
    assert doc["C_te"] == pytest.approx(max(r["blade"]["C"] for r in rows))
    assert doc["k_hub"] == pytest.approx(max(r["hub"]["k_L1"] for r in rows))   # без L2 - по L1
    assert doc["status"] == "предварительно, 4 колеса (2 варианта)" and doc["n_wheels"] == 4
    assert doc["C_te"] == pytest.approx(184.1, abs=0.1) and doc["k_hub"] == pytest.approx(1.438, abs=0.001)   # разбор: C 152/184/161/127


def test_calib_dedup_flags_and_reference():
    rows, src = CB.wheel_rows(PARTIAL + PARTIAL[:1], None)                     # повтор файла - колёса один раз
    assert len(rows) == 4
    r2 = next(r for r in rows if r["key"] == "r21_j428" and r["part"] == "comp2")
    assert len(r2["flags"]) == 2                                                # пик лопатки в середине пера, пик ступицы у отверстия
    doc = CB.calibrate(rows, src)
    assert doc["reference"]["C_te_without_flagged"] < doc["C_te"] and doc["reference"]["k_hub_without_flagged"] < doc["k_hub"]


def test_calib_l2_ratio_density_normalized():
    rows, _ = CB.wheel_rows(PARTIAL, os.path.join(HERE, "aws", "l2_v31", "funnel_l2_results.json"))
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
