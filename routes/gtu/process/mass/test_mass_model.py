"""Проверки модели массы агрегата (pytest): аналитика блоков, согласие с расчётами трека (CAD и прочность frame3, organic/cycles),
честность калибровки (LOO не лучше выборки), полнота источников базы, монотонность по способу изготовления."""
import json
import math
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import mass_model as MM  # noqa: E402

DB = json.load(open(MM.DB_FILE))


@pytest.fixture(scope="module")
def built():
    return MM.build()


def _cal(built):
    return {k: dict(K=v["K"], sigma_log=v["loo"]["rms_log"]) for k, v in built["calibration"]["per_practice"].items()}


def test_impeller_shape_factor_matches_frame3_cad():
    """k·ρ·D2³ центробежного колеса воспроизводит массу CAD-тела frame3 (Ti-6Al-4V) - по построению k = V/D2³"""
    g = json.load(open(MM.F_FRAME3_GEOM))
    p = json.load(open(MM.F_FRAME3_POINT))
    for st, sides in (("stage1", 2), ("stage2", 1)):
        m_cad = g["stages"][st]["solid"]["mass_kg"]["ti_6al_4v"]
        m = MM.block_wheel_cf("x", p[st]["D2_m"], "Ti64", sides)["mass_kg"]
        assert m == pytest.approx(m_cad, rel=1e-6)
    assert 0.05 < MM.A["k_cf_single"] < 0.09 and 0.09 < MM.A["k_cf_double"] < 0.14


def test_disk_model_reproduces_frame3_fea_disks():
    """a·ρ·D³ + b·m_обода воспроизводит три диска турбины KV-3, рассчитанных на прочность, не хуже 6 %"""
    assert MM.DISK["rows"], "нет frame3_fea_results.json"
    for r in MM.DISK["rows"]:
        assert r["fit_kg"] == pytest.approx(r["disk_kg"], rel=0.06)
    # и полная модель ступени (лопатки + замки + диск) при U = 420 м/с близка к сумме диск + обод frame3_fea
    d = json.load(open(MM.F_FRAME3_FEA))
    for k in ("turb1", "turb2", "turb3"):
        geo = d["parts"][k]["geometry"]
        Dm = geo["r_hub_m"] + geo["r_tip_m"]
        h = geo["h_airfoil_m"]
        b, a, dk, Dl = MM._stage_parts(Dm, h, geo["chord_m"], 7916.0, "turb", 420.0)
        real = [r for r in MM.DISK["rows"] if r["part"] == k][0]
        assert (b + a + dk) == pytest.approx(real["disk_kg"] + real["rim_kg"], rel=0.30)
        assert Dl == pytest.approx(real["D_live"], rel=0.10)


def test_wall_thickness_pressure_and_minimum():
    D, mat, T = 1.0, "steel", 100.0
    # малое давление: стенка по способу изготовления
    assert MM.wall_t(D, 1.5, T, mat, "cast_sand") == pytest.approx(max(0.010, 0.015 * D))
    # большое давление, печать: тонкостенная оболочка p·D/(2σ)
    p = 200.0
    t = MM.wall_t(D, p, T, mat, "lpbf")
    assert t == pytest.approx((p - 1.013) * 1e5 * D / (2 * MM.sigma_allow(mat, T)))
    # допускаемое падает с температурой
    assert MM.sigma_allow("steel", 550) < MM.sigma_allow("steel", 300)


def test_shell_mass_analytic():
    r = MM.block_shell("x", 0.8, 1.2, 1.013, 20.0, "Ti64", "lpbf")
    t = r["detail"]["t_mm"] / 1e3
    assert r["mass_kg"] == pytest.approx(math.pi * 0.8 * 1.2 * t * MM.RHO["Ti64"] * MM.PROC["lpbf"]["k_flange"], rel=1e-3)


def test_hx_area_ntu_roundtrip():
    # Cr = 1: NTU = ε/(1-ε)
    A = MM.hx_area(eps=0.9, C_min_kW_K=10.0, U_W_m2K=100.0, Cr=1.0)
    assert A == pytest.approx(9.0 * 10e3 / 100.0)
    # Cr < 1: ε(NTU) противотока возвращает исходную ε
    Cr, U, C = 0.8, 150.0, 20.0
    A = MM.hx_area(eps=0.85, C_min_kW_K=C, U_W_m2K=U, Cr=Cr)
    ntu = A * U / (C * 1e3)
    e = (1 - math.exp(-ntu * (1 - Cr))) / (1 - Cr * math.exp(-ntu * (1 - Cr)))
    assert e == pytest.approx(0.85, rel=1e-9)


def test_hx_mass_consistent_with_organic_cycles():
    """масса сердцевины по блоку (средний k_hdr) в пределах 0,6-1,6 от массы organic/cycles при той же поверхности"""
    cy = json.load(open(MM.F_CYCLES))
    r = next(x for x in cy["results"] if x.get("key") == "R90-ic-RH-ibc-none-none")["pr135"]
    for typ, key in (("psr", "foil"), ("tpms_print", "lpbf")):
        h = r["hx"][key][0]
        m = MM.block_hx(dict(type=typ, A_m2=h["A_m2"]), 1)["mass_kg"]
        assert 0.6 < m / h["mass_kg"] < 1.6, (typ, m, h["mass_kg"])


def test_database_sources_complete():
    legend = set(DB["status_legend"])
    cal = [e for e in DB["engines"] if e["use"] == "calibration"]
    assert 5 <= len(cal) <= 10
    for e in DB["engines"]:
        assert e["mass_kg"] > 0 and e["P_kW"] > 0 and e["practice"] in MM.PRACTICE
        assert e["sources"], e["id"]
        for k, v in e["sources"].items():
            assert v.get("url") and v.get("status"), (e["id"], k)
            assert any(s in v["status"] for s in legend), (e["id"], k, v["status"])
        lo, hi = e["mass_range_kg"]
        assert lo <= e["mass_kg"] <= hi
    for x in DB["packages"] + DB["reference_only"]:
        src = x.get("source")
        assert src and src.get("url") and src.get("status"), x["id"]


def test_calibration_honest(built):
    cal = built["calibration"]
    for pr, v in cal["per_practice"].items():
        assert v["n"] >= 3
        assert 0.05 < v["K"] < 50
        # исключение по одной не может быть лучше выборки
        assert v["loo"]["rms_log"] >= v["insample"]["rms_log"] - 1e-9
    # без деления на практику хуже, чем с делением (практика нужна)
    worst = max(v["loo"]["rms_log"] for v in cal["per_practice"].values())
    assert cal["single_K_all"]["loo"]["rms_log"] > worst
    # таблица LOO на каждую машину калибровки
    assert len(cal["table"]) == sum(v["n"] for v in cal["per_practice"].values())


def test_frame3_sizing_check(built):
    c = built["checks"]["frame3_sizing"]
    for e in c["D2_err_pct"]:
        assert abs(e) < 5.0
    assert c["turb_Dm_model"] == pytest.approx(c["turb_Dm_frame3"], rel=0.10)


def test_mercury_recuperator_below_package_delta(built):
    m = built["checks"]["mercury50_recuperator"]
    for k in ("eps_0.85", "eps_0.9"):
        assert max(m[k]["mass_lo_mid_hi_kg"]) < m["package_delta_kg"]


def test_evaluate_band_and_criterion(built):
    calk = _cal(built)
    ev = MM.evaluate(MM.size_from_passport(MM.kv3_spec()), cal=calk)
    assert ev["total_lo_kg"] <= ev["total_kg"] <= ev["total_hi_kg"]
    assert ev["kpd_per_t"] == pytest.approx(ev["eta_pct"] / (ev["total_kg"] / 1000), rel=1e-3)
    assert ev["kW_per_kg"] == pytest.approx(MM.kv3_spec()["P_kW"] / ev["total_kg"], rel=1e-3)
    # строки блоков в сумме дают итог (static уже умножен на K)
    assert sum(r["mass_kg"] for r in ev["rows"]) == pytest.approx(ev["total_kg"], rel=1e-3)


def test_process_and_bearings_monotone(built):
    calk = _cal(built)
    m = {p: MM.evaluate(MM.size_from_passport(MM.kv3_spec(process=p)), cal=calk)["total_kg"] for p in ("cast_invest", "lpbf")}
    m["cast_sand"] = MM.evaluate(MM.size_from_passport(MM.kv3_spec()), cal=calk)["total_kg"]
    assert m["lpbf"] < m["cast_invest"] < m["cast_sand"]
    mag = MM.evaluate(MM.size_from_passport(MM.kv3_spec(bearings=dict(kind="magnetic", n_radial=2, n_thrust=1))), cal=calk)
    assert mag["bearings_extra_kg"] > 0 and mag["total_kg"] > m["cast_sand"] * 0.99


def test_hx_adds_mass_and_pareto(built):
    ex = built["examples"]
    names = [e["name"] for e in ex["items"]]
    assert any("рекуп" in n for n in names)
    for i in ex["pareto_industrial_idx"]:
        assert ex["items"][i]["practice"] == "industrial"
    # синтетика фронта
    pts = [dict(eta_pct=30, total_kg=3000), dict(eta_pct=35, total_kg=5000), dict(eta_pct=29, total_kg=4000), dict(eta_pct=40, total_kg=9000)]
    assert MM.pareto_front(pts) == [0, 1, 3]
    assert MM.kpd_per_tonne(30.0, 3000.0) == pytest.approx(10.0)


def test_written_calibration_is_current(built):
    """mass_calibration.json соответствует коду и базе (K и LOO совпадают со свежим расчётом)"""
    d = json.load(open(MM.OUT_FILE))
    for pr, v in built["calibration"]["per_practice"].items():
        assert d["calibration"]["per_practice"][pr]["K"] == pytest.approx(v["K"], rel=1e-9)
        assert d["calibration"]["per_practice"][pr]["loo"]["rms_log"] == pytest.approx(v["loo"]["rms_log"], rel=1e-9)


# --------------------------------------------------------------------------- v2, шаг 6 (04.12.2026): перекалибровка K (model_fixes п. 14)
LB = 0.45359237      # кг в фунте (точное определение)


def test_v2_taurus70_mass_by_pounds():
    """п. 14: Taurus 70 в калибровке - по фунтам строки 'Gas Turbine Assembly 5630 kg (11,260 lb)': 11 260 lb = 5107 кг;
    напечатанные 5630 кг = 11 260 / 2. Те же строки шаблона Solar у Taurus 60 (7250 lb) и Titan 250 (42 000 lb) пересчитаны
    верно - фунты основная единица. Обе кандидатуры - в разбросе; пакет Taurus 70 - с тем же двигателем"""
    e = next(x for x in DB["engines"] if x["id"] == "taurus70_md")
    assert e["mass_kg"] == round(11260 * LB) == 5107 and e["mass_kg_printed"] == 11260 / 2 == 5630
    assert e["mass_range_kg"] == [5107, 5630] and e["mass_choice"]["accepted_kg"] == 5107 and e["mass_choice"]["alt_kg"] == 5630
    t60 = next(x for x in DB["engines"] if x["id"] == "taurus60_md")
    t250 = next(x for x in DB["engines"] if x["id"] == "titan250_gs")
    assert abs(7250 * LB / t60["mass_kg"] - 1) < 2e-3 and abs(42000 * LB / t250["mass_kg"] - 1) < 2e-3
    assert t60["mass_kg"] == 3290 and t250["mass_kg"] == 19050          # Taurus 60 - TPS60CSMD/309; Titan 250 - как было
    skid = next(x for x in DB["packages"] if x["id"] == "taurus70_md_skid")
    assert skid["engine_kg"] == 5107


def test_v2_k_recalibrated_on_engine_mass_without_frame(built, monkeypatch):
    """шаг 6: K промышленной практики - по массе двигателя без рамы (в частях калибровки нет строки рамы); принятая K (Taurus 70
    5107 кг) лежит между K по одному Taurus 60 и K шага 1 (Taurus 70 5630 кг); исключение по одной на каждую машину;
    переключатель taurus70_lb = False воспроизводит K шага 1"""
    cal = built["calibration"]
    ind = cal["per_practice"]["industrial"]
    assert ind["machines"] == ["taurus60_md", "taurus70_md", "titan250_gs"]
    e60 = next(x for x in DB["engines"] if x["id"] == "taurus60_md")
    assert "frame" not in {r["group"] for r in MM.raw_blocks(MM.size_from_passport(e60))}
    rows = {t["id"]: t for t in cal["table"] if t["practice"] == "industrial"}
    assert rows["taurus70_md"]["mass_kg"] == 5107 and rows["taurus70_md"]["mass_kg_printed"] == 5630
    for t in rows.values():          # LOO по каждой машине: K без неё и её прогноз
        assert t["pred_loo_kg"] == pytest.approx(t["rotor_kg"] + t["K_loo"] * t["static_raw_kg"] + t["fixed_noK_kg"], rel=2e-3)
    assert cal["K_taurus60_only"]["K"] < ind["K"] < cal["sensitivity_taurus70_alt"]["K"]
    assert cal["sensitivity_taurus70_alt"]["mass_kg"] == 5630
    assert ind["loo"]["rms_log"] < cal["sensitivity_taurus70_alt"]["loo"]["rms_log"]
    chk = built["checks"]["taurus60_engine"]
    assert chk["real_engine_kg"] == 3290 and chk["model_engine_insample_kg"] == rows["taurus60_md"]["pred_insample_kg"]
    monkeypatch.setitem(MM.V2_FIXES, "taurus70_lb", False)
    old = MM.calibrate(DB)
    assert old["per_practice"]["industrial"]["K"] == pytest.approx(2.9141, abs=1e-4)
    assert old["sensitivity_taurus70_alt"]["K"] == pytest.approx(ind["K"], abs=1e-4)
    assert old["per_practice"]["aero"]["K"] == pytest.approx(cal["per_practice"]["aero"]["K"], abs=1e-9)   # авиационная - без изменений


def test_v2_wall_rule_coupling(built):
    """п. 14, согласование с правилом стенки k_D·D: (1) у машин калибровки стенку чаще всего задаёт k_D·D; (2) правка k_D или
    припуска фланцев у всех способов с перекалиброванным K сдвигает массу примеров KV-3 меньше, чем при прежнем K (K почти
    вырожден с правилом стенки); (3) второй параметр стенки песка вместе с K по трём машинам уходит на край сетки - не
    идентифицируется, принят один K"""
    w = built["calibration"]["wall_rule_coupling"]
    assert w["K"] == built["calibration"]["per_practice"]["industrial"]["K"]
    for mid, sh in w["governing_share"].items():
        assert sum(sh.values()) == pytest.approx(1.0, abs=1e-3)
        assert sh["k_D"] == max(sh.values()), mid
    for p in w["perturbations"]:
        assert (p["K_ratio"] - 1) * (p["factor"] - 1) < 0              # толще стенка - меньше K
        if p["param"] in ("k_D", "k_flange") and p["scope"] == "all":
            for proc in ("cast_sand", "cast_invest", "lpbf"):
                assert abs(p["kv3_total_d_pct"][proc]) < abs(p["kv3_total_d_pct_K_fixed"][proc]), (p["param"], p["factor"], proc)
    for t in w["two_param"]:
        assert t["best_at_grid_edge"] and len(t["loo"]) == 3


# =========================================================================== v2.1: каталог материалов (routes/gtu/materials)
def _v21(monkeypatch, on=True, **only):
    for k in MM.V21_FIXES:
        monkeypatch.setitem(MM.V21_FIXES, k, only.get(k, on))


def _kv3(process, **over):
    e = MM.evaluate(MM.size_from_passport(MM.kv3_spec(process=process, **over)))
    return e["total_kg"], {r["name"]: (r["detail"].get("mat"), r["mass_kg"]) for r in e["rows"]
                           if isinstance(r.get("detail"), dict) and r["detail"].get("mat")}


def test_v21_allow_catalog_points(monkeypatch):
    """allow: допускаемые напряжения стенок по каталогу - лист HastX при 850 °C 39 МПа (было 60 - неконсервативно; оценка, LMP
    30 000 ч), ВЧШГ под давлением 70 МПа до 343 °C (было 100), WC6 при 520 °C 60,2 (было 64 - сталь v2); за последней точкой
    каталога - не выше прежней таблицы (ВЧШГ при 400 °C - 70 и там, и там). WCB, WC6 - «не проверено» (по памяти ASME)"""
    pts = (("HastX", 850.0), ("NodIron", 300.0), ("NodIron", 400.0), ("WC6", 520.0))
    _v21(monkeypatch, False)
    assert [round(MM.sigma_allow(m, T) / 1e6, 1) for m, T in pts] == [60.0, 100.0, 70.0, 64.0]
    _v21(monkeypatch, True)
    assert [round(MM.sigma_allow(m, T) / 1e6, 1) for m, T in pts] == [39.0, 70.0, 70.0, 60.2]
    assert MM.ALLOW_V21_STATUS["WCB"] == MM.ALLOW_V21_STATUS["WC6"] == "не проверено" and MM.ALLOW_V21_STATUS["HastX"] == "оценка"


def test_v21_cast_invest_cold_not_al_above_150(monkeypatch):
    """cast_invest_cold: холодный корпус точного литья из Al - только при металле <= 150 °C (литой Al, оценка каталога), выше -
    литая сталь WCB. Точка KV-3 frame3, набор cast_invest: было 3748,1 кг (корпус центробежной ступени 1 - Al, 154,6 кг), стало
    4220,8 кг (WCB, 439,8 кг) - корпус за второй ступенью сжатия горячее 150 °C"""
    _v21(monkeypatch, True)
    assert MM.case_mat(("Al", "cast_invest"), 140.0) == ("Al", "cast_invest")
    assert MM.case_mat(("Al", "cast_invest"), 200.0) == ("WCB", "cast_invest")
    m1, r1 = _kv3("cast_invest")
    _v21(monkeypatch, True, cast_invest_cold=False)
    assert MM.case_mat(("Al", "cast_invest"), 200.0) == ("Al", "cast_invest")
    m0, r0 = _kv3("cast_invest")
    assert (round(m0, 1), round(m1, 1)) == (3748.1, 4220.8)
    k = "корпус центробежной ступени 1"
    assert (r0[k][0], round(r0[k][1], 1)) == ("Al", 154.6) and (r1[k][0], round(r1[k][1], 1)) == ("WCB", 439.8)


def test_v21_trad_plus_roles(monkeypatch):
    """trad_plus («традиционная+», литьё в песок): тёплые корпуса и опоры - WCB, корпус турбины - WC6 (масса KV-3 та же, 6633,1 кг:
    стенки по литейности, плотность 7850); у KV-1 корпус камеры SS410 -> WCB (+13,6 кг: WCB слабее при T2); выхлопной диффузор -
    SiMo при газе выше 510 °C (ВЧШГ - до 510, н/п): при 530 °C 6629,2 -> 6614,8 кг"""
    for over, want in ((dict(kv="KV-3"), (6633.1, 6633.1)), (dict(kv="KV-1"), (6633.1, 6646.7)),
                       (dict(kv="KV-3", T_exh_C=530.0), (6629.2, 6614.8))):
        _v21(monkeypatch, True, trad_plus=False, case_limit=False, comb_cast_wc6=False)
        m0, r0 = _kv3("cast_sand", **over)
        _v21(monkeypatch, True, case_limit=False, comb_cast_wc6=False)
        m1, r1 = _kv3("cast_sand", **over)
        assert (round(m0, 1), round(m1, 1)) == want, over
        assert r0["турбина газогенератора: корпус"][0] == "steel" and r1["турбина газогенератора: корпус"][0] == "WC6"
        assert r1["корпус центробежной ступени 2"][0] == "WCB" and r1["опоры подшипников (корпуса, стойки)"][0] == "WCB"
        if over["kv"] == "KV-1":
            assert r0["камера: наружный корпус"][0] == "SS410" and r1["камера: наружный корпус"][0] == "WCB"
        if over.get("T_exh_C"):
            assert r0["выхлопной диффузор"][0] == "NodIron" and r1["выхлопной диффузор"][0] == "SiMo"


def test_v21_rho_single_source(monkeypatch):
    """rho_single: плотность - одна точка правды make_model.rho (каталог MAT_V21 при V21_MAT['rho']): Al 2760 (было 2800 таблицы
    RHO), CM247LC 8530 (было 8500) - «по выдержке поиска»; сплав без записи каталога (IN800) - из RHO; выключено - RHO, как v2"""
    MK = MM.MK
    _v21(monkeypatch, True)
    monkeypatch.setitem(MK.V21_MAT, "rho", True)
    assert (MM.rho_mat("Al"), MM.rho_mat("CM247LC"), MM.rho_mat("IN800"), MM.rho_mat("WCB")) == (2760.0, 8530.0, 7940.0, 7850.0)
    assert MK.MAT_V21["Al"]["rho_status"] == MK.MAT_V21["CM247LC"]["rho_status"] == "по выдержке поиска"
    _v21(monkeypatch, True, rho_single=False)
    assert (MM.rho_mat("Al"), MM.rho_mat("CM247LC"), MM.rho_mat("IN800")) == (2800.0, 8500.0, 7940.0)


def test_v21_calibration_k_unchanged():
    """калибровка K записана при выключенных правках v2.1; машины калибровки (практики industrial и aero без набора способа) правки
    v2.1 не трогают: K и LOO те же при всех включённых и всех выключенных (industrial 2,8127, aero 1,0091) - пересчёт не нужен"""
    MK = MM.MK
    got = []
    old = dict(MM.V21_FIXES), dict(MK.V21_MAT)
    try:
        for on in (True, False):
            for k in MM.V21_FIXES:
                MM.V21_FIXES[k] = on
            for k in MK.V21_MAT:
                MK.V21_MAT[k] = on
            c = MM.calibrate(DB)["per_practice"]
            got.append({k: (round(v["K"], 4), round(v["loo"]["rms_log"], 4)) for k, v in c.items()})
    finally:
        MM.V21_FIXES.update(old[0])
        MK.V21_MAT.update(old[1])
    assert got[0] == got[1] and got[0]["industrial"][0] == 2.8127 and got[0]["aero"][0] == 1.0091


def test_v21_case_limit_and_comb_cast(monkeypatch):
    """ревью 04.12.2026. case_limit: литая WCB выше 425 °C -> WC6; диффузор ВЧШГ при газе выше 510 °C -> SiMo во всех наборах способа
    (было - только литьё в песок), SiMo выше 650 °C -> 1.4848 / HK40; металл выше предела каталога - пометка case_T_over.
    comb_cast_wc6: корпус камеры литьём в песок из 410 (литой CA15 - уровень C) -> WC6 у KV-3 (у KV-1 - WCB, как trad_plus).
    Выключены - как прежде (корпус камеры KV-3 - SS410, диффузор tc_practice при 530 °C - ВЧШГ)"""
    _v21(monkeypatch, True)
    assert MM.case_lim(("WCB", "cast_sand"), 420.0) == ("WCB", "cast_sand")
    assert MM.case_lim(("WCB", "cast_sand"), 430.0) == ("WC6", "cast_sand")
    assert MM.case_mat(("Al", "cast_invest"), 450.0) == ("WC6", "cast_invest")
    m1, r1 = _kv3("cast_sand")
    assert r1["камера: наружный корпус"][0] == "WC6"
    _, r1k = _kv3("cast_sand", kv="KV-1")
    T2 = [r for r in MM.evaluate(MM.size_from_passport(MM.kv3_spec(process="cast_sand", kv="KV-1")))["rows"]
          if r["name"] == "камера: наружный корпус"][0]["detail"]["T_C"]
    assert T2 >= 425 and r1k["камера: наружный корпус"][0] == "WC6"      # WCB у KV-1 при T2 точки KV-3 (425,x °C) -> WC6
    _, rt1 = _kv3("tc_practice", T_exh_C=530.0)
    _, rh1 = _kv3("cast_sand", T_exh_C=700.0)
    assert rt1["выхлопной диффузор"][0] == "SiMo" and rh1["выхлопной диффузор"][0] == "HK40case"
    e = MM.evaluate(MM.size_from_passport(MM.kv3_spec(process="cast_sand", T_exh_C=950.0)))
    assert any("выхлопной диффузор" in x and x.endswith("(оценка)") for x in e.get("case_T_over", []))   # HK40 900 °C - оценка
    assert set(MM.CASE_T_MAX_V21_STATUS) == set(MM.CASE_T_MAX_V21) and set(MM.DIFF_T_MAX_V21_STATUS) == set(MM.DIFF_T_MAX_V21)
    assert set(MM.CASE_T_MAX_V21_STATUS.values()) | set(MM.DIFF_T_MAX_V21_STATUS.values()) <= {"оценка", "не проверено"}
    _v21(monkeypatch, True, case_limit=False, comb_cast_wc6=False)
    m0, r0 = _kv3("cast_sand")
    _, rt0 = _kv3("tc_practice", T_exh_C=530.0)
    assert r0["камера: наружный корпус"][0] == "SS410" and rt0["выхлопной диффузор"][0] == "NodIron"
    assert _kv3("cast_sand", kv="KV-1")[1]["камера: наружный корпус"][0] == "WCB"
    assert MM.case_lim(("WCB", "cast_sand"), 430.0) == ("WCB", "cast_sand")
    assert "case_T_over" not in MM.evaluate(MM.size_from_passport(MM.kv3_spec(process="cast_sand", T_exh_C=950.0)))
    assert round(m0, 1) != round(m1, 1)
    assert "IN718_forged" not in MM.ALLOW_V21 and "NiResistD5S" not in MM.ALLOW_V21     # точки, которые ни один набор не выбирал


def test_v21_sigma_allow_beyond_last_point(monkeypatch):
    """за последней точкой ALLOW_V21 - не выше прежней таблицы ALLOW: ВЧШГ при 493 °C - 40 МПа (прежняя таблица, 450 °C и выше),
    WCB при 575 °C - не выше стали v2 (40 МПа при 550 °C и выше)"""
    _v21(monkeypatch, True)
    assert round(MM.sigma_allow("NodIron", 493.0) / 1e6, 1) == 40.0
    assert round(MM.sigma_allow("WCB", 575.0) / 1e6, 1) == 40.0
    assert round(MM.sigma_allow("WCB", 300.0) / 1e6, 1) == round(110.4 + (100.8 - 110.4) * 280 / 350, 1)

