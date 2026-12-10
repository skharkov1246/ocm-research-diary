#!/usr/bin/env python3
"""Проверки турбины v2 (turb_v2.py, turb_v2_ccx.py, evo_turb_v2.py, make_jobs_turb_v2.py) — pytest.

  python3 -m pytest -q test_turb_v2.py          # около 1–2 мин; CalculiX не нужен
Выдуманные наборы (архивы на тестовой функции, части прогонов, хэши) помечены FIXTURE. Проверки ограничений из решения
владельца (ресурс каждой лопатки и диска, σ при 120 %, разрушение диска, Mw3t) — подменой пределов: снятая проверка видна
сразу (ревью 04.12: мутанты без таких тестов проходили все 14 тестов)."""
import hashlib
import json
import math
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import core_local as C   # noqa: E402


@pytest.fixture(scope="module")
def T2():
    import turb_v2
    return turb_v2


@pytest.fixture(scope="module")
def BE():
    import blade_eval
    return blade_eval


REVIEW = os.path.join(HERE, "turb_v2_cal_review.json")

# таблица k(h/r) и запас ресурса диска 24-профильной калибровки — реальные данные, не выдуманные:
# git aabd02d~1:routes/gtu/evo/blades/turb_v2_disk_calibration.json → table.all (x, k); запас — наибольшее
# life_ratio_fast_to_ccx_range[1] из check и loo (у loo — 1.1092427221578802). При ней найдена затравка 04.12 и посчитан мини 04.12
# (turb_v2_mini_results.json). Константы, а не чтение turb_v2_cal_review.json: без него 7 проверок логики модели молча
# пропускались (ревью полосы B, 04.12); сверка с git — test_table24_constants_match_git, с разбором — test_cal_review_matches_calibration
TABLE_24 = dict(
    x=[0.0, 0.16886867833782054, 0.258496016635152, 0.4220416641084408, 0.6081899357214849, 0.8627840355618133, 1.21372787557053,
       1.715372799398696, 2.409941028520398, 3.7542565998892763, 10.262487863209005, 1000000.0],
    k=[1.2823437185087299, 1.2823437185087299, 1.6348073941260577, 1.9641122532994635] + [2.4952648619890714] * 8,
    margin=1.1092427221578802, source="git aabd02d~1:routes/gtu/evo/blades/turb_v2_disk_calibration.json")


def _set_cal24(T2, monkeypatch):
    """модель до решений владельца 04.12: огибающая с запасом (режим "fast"), типовая кривая, обод ≤ 750 °C — и таблица 24 профилей"""
    import disk1d as D1
    monkeypatch.setattr(T2, "DISK_MODE", "fast")
    monkeypatch.setattr(T2, "LIFE_CURVE", "typical")
    monkeypatch.setattr(T2, "DISK_RIM", "cap750")
    monkeypatch.setitem(T2._CAL, "t", (np.asarray(TABLE_24["x"], float), np.asarray(TABLE_24["k"], float)))
    monkeypatch.setitem(T2._CAL, "kpeak", D1.k_peak_cal())
    monkeypatch.setitem(T2._CAL, "margin", float(TABLE_24["margin"]))
    return TABLE_24


@pytest.fixture
def cal24(T2, monkeypatch):
    """таблица k(h/r) и запас ресурса диска 24-профильной калибровки (TABLE_24, git aabd02d~1): при ней найдена затравка 04.12. С
    калибровкой AWS (1200 профилей, aabd02d) допустимых нет (README «Калибровка AWS»), и проверки логики модели, которым нужен
    допустимый геном (ограничения владельца, горячее поле диска, затравка, запас ресурса диска), без подмены были бы бессильны —
    подмена кэша turb_v2._CAL только на время теста"""
    return _set_cal24(T2, monkeypatch)


# =========================================================================== модель


@pytest.mark.parametrize(("vortex", "reference_key", "hub_fails"), [(-1.0, "M2_hub", True), (0.0, "M2", False)])
def test_nozzle_hub_mach_uses_station_2(T2, vortex, reference_key, hub_fails):
    """Вход второй ступени 001: свободный вихрь совпадает с L1, постоянная Cθ даёт M₂ среднего радиуса."""
    E = T2.ML._E()
    T01, p01, b, mass = 1112.6893, 329458.8284, 0.25237232, 25.186571
    U, n, work, phi, zn, zt = 420.0, 15110.0, 269833.9947, 0.6433, 40, 60
    reference = T2.ML.ax_turbine(T01, p01, b, mass, U, n, work, 1, phi, zn, zt)["stages"][0]
    gas = dict(m4=mass, h4=E.h(T01, b), b4=b)
    point = dict(p0in=p01, W_air=mass, P_req=work * mass, T3=579.15562)
    result = T2._gas_path(E, point, gas, x_ngv=[0], x_rot=[0], M2p=[0], s_P=1, nst=1,
                          U_st=[U], phi_st=[phi], w_share=[1], cooled=[False], n=n, zn=zn, zt=zt,
                          p={"vortex": vortex, "_Tngv_lim": 1000})
    stage, = result["stages"]
    assert stage["M2_hub"] == pytest.approx(reference[reference_key], rel=1e-10)
    assert ("M2h1" in {name for name, value, limit in result["cons"]}) == hub_fails


def test_class_U_3_stages_reproduces_v1(T2, BE):
    """класс U, 3 ступени, полный профиль (маршрут из гена), режим «мощность точки» — тот же КПД, что у семейства v1; режим
    «ER точки» (по умолчанию с 04.12) — давление за турбиной = p0in/ER точки, КПД отличается мало"""
    g1 = BE.baseline_genes("turb")
    r1 = BE.evaluate("turb", g1)
    x = np.asarray(T2.from_v1_genes(g1, "U", 3))
    r2 = T2.evaluate(x, "full", er_mode="power")
    assert abs(r2["meta"]["eta"] - r1["meta"]["eta"]) < 1e-9
    assert r2["meta"]["eta_eq"] == pytest.approx(r2["meta"]["eta_cyc"], abs=1e-12)    # без охлаждения η_eq = η_cyc
    assert r2["meta"]["x_cool_total"] == 0.0 and r2["meta"]["P_scale"] == 1.0
    r3 = T2.evaluate(x, "full")
    assert r3["meta"]["er_mode"] == "point" and T2.ER_MODE == "point"
    assert r3["meta"]["ER_need"] == pytest.approx(T2.point()["ER"], rel=1e-6)
    assert abs(r3["meta"]["eta"] - r1["meta"]["eta"]) < 1e-3


def test_er_point_mode_cooled(T2):
    """охлаждаемые классы: последняя ступень — при давлении выхлопа цикла (до 04.12 — на 3,5–10 % ниже), недостача мощности
    (P_scale < 1) уходит в КПД; в режиме «мощность» ER выше точки"""
    import evo_turb_v2 as E
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    for s in d["seeds"]:
        if s["cool"] == "U":
            continue
        g = T2.upgrade_genome(s["g"])
        r = T2.evaluate(g, "simple", want_geom=True)
        assert r["meta"]["ER_need"] == pytest.approx(T2.point()["ER"], rel=1e-6)
        assert r["geom"]["stages"][-1]["p03"] > 0.97 * T2.point()["p0in"] / T2.point()["ER"]
        assert r["meta"]["P_scale"] < 1.0
        rp = T2.evaluate(g, "simple", er_mode="power")
        assert rp["meta"]["ER_need"] > T2.point()["ER"]
        break
    else:
        pytest.skip("в затравке нет охлаждаемых геномов")


def test_pump_work_and_coolant_temperature(T2):
    """воздух ротора: насосная работа Σ m_c·U_m² и относительная температура охладителя выше T3 — обе стоят КПД"""
    import evo_turb_v2 as E
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    s = next((s for s in d["seeds"] if s["cool"] != "U"), None)
    if s is None:
        pytest.skip("в затравке нет охлаждаемых геномов")
    g = T2.upgrade_genome(s["g"])
    r = T2.evaluate(g, "simple")
    m, P = r["meta"], T2.point()
    exp = sum(st["x_rot"] * P["W_air"] * st["U_m"] ** 2 for st in m["stages"]) / 1e3
    assert m["P_pump_kW"] == pytest.approx(exp, rel=1e-9) and m["P_pump_kW"] > 0
    assert all(st["T_cool_rel_C"] > P["T3"] - 273.15 + 1.0 for st in m["stages"] if st["cooled"])
    T2.PUMP = False
    try:
        r0 = T2.evaluate(g, "simple")
    finally:
        T2.PUMP = True
    assert r0["meta"]["eta"] > m["eta"] and r0["meta"]["P_pump_kW"] == 0.0


def test_last_stage_levers(T2):
    """рычаги последней ступени: доли работы в сумме = числу ступеней, значения 1 / φ / 1 — прежняя модель (старый геном
    из 23 генов переводится без изменения результата), dm_L < 1 уменьшает средний диаметр последней ступени"""
    for nst in (2, 3, 4):
        p = T2.decode(np.asarray(T2.baseline_genes("U", nst)))
        p.update(dm_L=0.85, phi_L=0.95, ws_L=0.7)
        U_st, phi_st, ws = T2.stage_laws(p, nst)
        assert sum(ws) == pytest.approx(nst, rel=1e-12) and ws[-1] == pytest.approx(0.7)
        assert U_st[0] == p["U"] and U_st[-1] == pytest.approx(0.85 * p["U"]) and phi_st[-1] == pytest.approx(0.95)
    g = np.asarray(T2.baseline_genes("K", 3))
    p = T2.decode(g)
    p.update(phi=0.62)                                   # φ ≠ 0,5: перевод старого генома берёт φ_L = φ, а не константу
    g = T2.encode(p)
    up = T2.upgrade_genome(g[:T2.N_GENES_V20])
    q = T2.decode(up)
    assert q["phi_L"] == pytest.approx(q["phi"], abs=1e-12) and q["dm_L"] == pytest.approx(1.0) and q["ws_L"] == pytest.approx(1.0)
    U_st, phi_st, ws = T2.stage_laws(q, 3)
    assert max(U_st) - min(U_st) < 1e-9 and max(phi_st) - min(phi_st) < 1e-12 and ws == [1.0, 1.0, 1.0]
    p.update(dm_L=1.0, phi_L=0.62, ws_L=1.0)
    r_new = T2.evaluate(T2.encode(p), "simple")
    r_old = T2.evaluate(up, "simple")
    assert r_new["f"] == pytest.approx(r_old["f"], abs=1e-7)
    rng = np.random.default_rng(5)
    for _ in range(5):
        g23 = rng.random(T2.N_GENES_V20)
        q = T2.decode(T2.upgrade_genome(g23))
        assert q["phi_L"] == pytest.approx(q["phi"], abs=1e-9)
    p = T2.decode(np.asarray(T2.baseline_genes("K", 3)))
    p.update(dm_L=0.9, ws_L=0.8)
    r = T2.evaluate(T2.encode(p), "simple")
    st = r["meta"]["stages"]
    assert st[-1]["U_m"] == pytest.approx(0.9 * st[0]["U_m"], rel=1e-9) and st[-1]["work_share"] == pytest.approx(0.8, rel=1e-9)
    with pytest.raises(ValueError):
        T2.upgrade_genome(np.zeros(5))


def test_fast_lmp_equals_bisection(T2):
    import disk1d as D1
    lmp = D1.material("in713c")["_lmp"]
    fast = T2.lmp_fast()
    rng = np.random.default_rng(7)
    for _ in range(200):
        sig, T = float(rng.uniform(30, 700)), float(rng.uniform(500, 1050))
        a, b = lmp.life_h(sig, T), fast.life_h(sig, T)
        assert a[1] == b[1]
        assert b[0] == pytest.approx(a[0], rel=1e-9) or (math.isinf(a[0]) and math.isinf(b[0]))


def test_life_cap_no_favourable_extrapolation(T2):
    """σ ниже данных Ларсона — Миллера: срок — нижняя граница при P = Pmax (до 04.12 — касательная за край данных, без
    пометки); в данных — как прежде"""
    fl = T2.lmp_fast()
    T = 917.0
    life, ex, raw = fl.life_h_cap(60.0, T)
    assert ex and raw > life and life == pytest.approx(10 ** (fl.Pmax / (T + 273.15) - fl.C), rel=1e-12)
    life2, ex2, raw2 = fl.life_h_cap(300.0, 800.0)
    a, b = fl.life_h(300.0, 800.0)
    assert not ex2 and life2 == pytest.approx(a, rel=1e-12) == raw2
    assert T2.t_allow_C(fl, 60.0, T2.LIFE_H) == pytest.approx(fl.Pmax / (fl.C + math.log10(T2.LIFE_H)) - 273.15, rel=1e-12)
    assert 1.5 < T2.min_curve_factor() < 3.0                # AMS 5391: 30 ч против 60,2 ч типовой кривой


def test_disk_margin_from_calibration(T2, monkeypatch):
    """режим "fast" (до решения 04.12 (1)): запас — наибольшее быстрая/CalculiX калибровки; режим "select" (по умолчанию) — 1"""
    d = json.load(open(T2.CAL_JSON, encoding="utf-8"))
    m = max([1.0] + [d[k]["life_ratio_fast_to_ccx_range"][1] for k in ("check", "loo") if d[k].get("life_ratio_fast_to_ccx_range")])
    assert T2.disk_life_margin() == 1.0
    monkeypatch.setattr(T2, "DISK_MODE", "fast")
    monkeypatch.setattr(T2, "_CAL", {})
    assert T2.disk_life_margin() == pytest.approx(m, rel=1e-12)


def test_cooling_K_matches_exergy_model(T2):
    sys.path.insert(0, os.path.join(GTU, "organic", "exergy"))
    cwd = os.getcwd()
    try:
        import exergy
    finally:
        os.chdir(cwd)
    P = T2.point()
    _, info = exergy.cooling_model(dict(T01_1_C=P["T01_1_C"], T_rel1_C=P["T_rel1_C"]), P["T3"] - 273.15)
    Kn, Kr, dT = T2.cooling_K()
    assert Kn == pytest.approx(info["K_ngv_cast"], rel=1e-12)
    assert Kr == pytest.approx(info["K_rot_cast"], rel=1e-12)
    assert dT == pytest.approx(info["dT_rel_K"], rel=1e-12)
    assert T2.ETA_C["cast"] == info["eta_c"]["cast"] and T2.ETA_C["print"] == info["eta_c"]["printed"]


def test_constants_match_track_sources(T2):
    sys.path.insert(0, GTU)
    sys.path.insert(0, os.path.join(GTU, "funnel"))
    cwd = os.getcwd()
    try:
        import gtu_family as F
        import gtu_explore as E
        import make_model as M
    finally:
        os.chdir(cwd)
    K = F.COOL["K"]
    assert (T2.K_ANCHOR["xn"], T2.K_ANCHOR["xr"], T2.K_ANCHOR["T41_C"]) == (K["xn"], K["xr"], float(max(K["T"])))
    assert T2.TM_NGV_C == M.NGV_T41["U"][0] == float(max(F.COOL["U"]["T"]))
    assert T2.D_AXCAST == E.LIM["D_axcast"]
    assert T2.LIFE_H == 25000.0 and T2.BURST_MIN == 1.30
    assert T2.K_COMP2 == 1.17


def test_rim_masses_reproduce_frame3(T2, BE):
    """полки и шейки (K_PN) и «мёртвая» зона замка (FILL_DZ) против frame3_fea turb1..3"""
    import disk1d as D1
    rho_d = D1.material("in713c")["density"]
    rel = []
    for k in (1, 2, 3):
        g = BE.point()["fea"][f"turb{k}"]["geometry"]
        m_pn = T2.K_PN * T2.RHO["K418"] * g["chord_m"] ** 2 * g["pitch_m"]
        rel.append(m_pn / (g["m_platform_kg"] + g["m_neck_kg"]) - 1)
        if k == 1:
            r_dz = g["r_live_rim_m"] + g["h_firtree_m"] / 2
            m_dz = T2.FILL_DZ * 2 * math.pi * r_dz * g["h_firtree_m"] * g["w_rim_m"] * rho_d
            assert m_dz == pytest.approx(g["rim_mass_parts_kg"]["dead_zone"]["m_kg"], rel=0.02)
    assert max(abs(x) for x in rel) < 0.15 and abs(float(np.mean(rel))) < 0.06


def test_cooled_classes_use_air_and_infeasible_is_finite(T2):
    rK = T2.evaluate(np.asarray(T2.baseline_genes("K", 3)), "simple")
    m = rK["meta"]
    assert m["n_cooled"] == 1 and m["x_rot"][0] >= T2.X_ROW_MIN and m["x_ngv"][0] >= T2.X_ROW_MIN   # охлаждаемый ряд продувается
    assert m["x_rot"][1] == 0.0 and m["x_ngv"][1] == 0.0
    assert m["x_cool_total"] == pytest.approx(sum(m["x_ngv"]) + sum(m["x_rot"]), rel=1e-9)
    rU = T2.evaluate(np.asarray(T2.baseline_genes("U", 3)), "simple")
    assert m["eta_eq"] < rU["meta"]["eta_eq"]                # воздух охлаждения стоит КПД
    rng = np.random.default_rng(3)
    for _ in range(40):
        r = T2.evaluate(rng.random(len(T2.GENES_T2)), "simple")
        assert np.isfinite(r["f"]) and np.all(np.isfinite(r["d"]))
        if not r["feasible"]:
            assert r["f"] <= -1000.0 and r["meta"]["why"]


def test_no_exceptions_on_random_genomes(T2):
    """случайные геномы (в том числе K2/4 с потребностью в воздухе ≥ 0,95 по эффективности — раньше расход 1,0 давал
    отрицательный поток и исключение в диске): оценка не падает, нечисловое не бывает допустимым"""
    rng = np.random.default_rng(11)
    G = [T2.upgrade_genome(rng.random(T2.N_GENES_V21)) for _ in range(60)]      # прежний поток (26 генов, lm_cool = 0)
    G27 = [rng.random(len(T2.GENES_T2)) for _ in range(20)]                       # и с lm_cool
    for g in G + G27:
        r = T2.evaluate(g, "simple")
        assert np.isfinite(r["f"])
        if r["feasible"]:
            assert all(np.isfinite(s["Mw3_tip"]) and np.isfinite(s["life_h"]) for s in r["meta"]["stages"])
    r20 = T2.evaluate(G[20], "simple")                     # тот самый случай (K2, 4 ступени)
    assert not r20["feasible"] and "сверх класса" in r20["meta"]["why"]
    assert max(r20["meta"]["x_rot"] + r20["meta"]["x_ngv"]) <= T2.X_ITER_CAP + 1e-12


def test_seeds_still_feasible(T2):
    """затравка (turb_v2_seeds.json) проходит отбор в текущей модели (решения владельца 04.12: отбор q 0,99, минимальная кривая ×2 у
    лопаток, дисков и СА, обод — правило dt4) с тем же f и записанными запасами; ограничения решения владельца выполнены явно по
    кривой ресурса"""
    import evo_turb_v2 as E
    import funnel_l1 as FL
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    assert len(d["seeds"]) >= 4 and d["how"] and d["why"] and d["starts"] and len(d["starts_ids"]) == len(d["starts"])
    assert d["model"]["life_curve"] == T2.LIFE_CURVE == "min2" and d["model"]["disk_mode"] == T2.DISK_MODE == "select"
    assert d["model"]["disk_rim"] == T2.DISK_RIM == "dt4" and d["model"]["select_hash"] == T2.select_hash()
    assert d["model"]["ngv_limit"] == T2.NGV_LIMIT == "min2"
    margin = T2.disk_life_margin()
    assert margin == 1.0
    for s in d["seeds"]:
        r = T2.evaluate(T2.upgrade_genome(s["g"]), "simple")
        assert r["feasible"], s["id"]
        m = r["meta"]
        assert m["cool"] == s["cool"] and m["nst"] == s["nst"]
        assert abs(r["f"] - s["f"]) <= 1e-6, s["id"]
        assert m["sig120_max"] == pytest.approx(s["sig120_max"], abs=1e-6) and m["Mw3_tip_last"] == pytest.approx(s["Mw3_tip_last"], abs=1e-6)
        st = m["stages"]
        assert min(x["life_curve_h"] for x in st) >= T2.LIFE_H and min(x["disk_life_curve_h"] for x in st) >= margin * T2.LIFE_H
        assert all(x["life_curve_h"] == pytest.approx(x["life_h"] / 2.0, rel=1e-12) for x in st)
        assert max(x["Mw3_tip"] for x in st) <= FL.MW3_MAX and min(x["disk_burst"] for x in st) >= T2.BURST_MIN
        assert m["sig120_max"] <= 1.0 and m["life_ok_min_curve"]
        assert min(x["ngv_life_min_curve_h"] for x in st) >= T2.LIFE_H * (1 - 1e-6)            # СА — по минимальной кривой ×2
    assert len(E.seeds_v2("turb2")) == len(d["seeds"]) and E.seeds_v2("comp2k") == []


def test_seeds_verified_by_calculix(T2):
    """решение владельца 04.12 (1): в затравке только геномы, чьи диски прошли вердикт CalculiX (поле disc_thermal с продувкой,
    огибающая d9, disk.py 320×48, минимальная кривая ×2): у каждого диска ресурс по кривой ≥ 25 000 ч и запас по разрушению ≥
    BURST_MIN, вердикт записан той же моделью (кривая, множитель); число дисков = число ступеней"""
    import evo_turb_v2 as E
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    for s in d["seeds"]:
        v = s.get("ccx_verdict")
        assert v and v["passed"] is True and v["passed_disks"] is True, s["id"]
        assert v["life_curve"] == "min2" and v["life_factor"] == 2.0 and v["mesh"] == [320, 48]
        assert len(v["disks"]) == s["nst"] and all(dd["passed"] for dd in v["disks"])
        assert v["life_curve_min_h"] >= T2.LIFE_H and v["burst_min"] >= T2.BURST_MIN
        assert v["life_curve_min_h"] == pytest.approx(min(dd["life_curve_h"] for dd in v["disks"]), rel=1e-12)
    slabs = {f"{s['cool']}-{s['nst']}" for s in d["seeds"]}
    assert set(d["ccx_by_slab"]) >= slabs and not set(d["not_verified"]) & slabs
    # вторая проверка (turb_v2_ccx.py seeds-check --write): поле быстрой оценки — у всех, сетка 640×96 — по одной на слой
    assert d["ccx_check"]["n_checked"] == len(d["seeds"]) and d["ccx_check"]["fine_checked"] >= len(slabs)
    assert d["ccx_check"]["fine_passed"] == d["ccx_check"]["fine_checked"] and not d["removed_by_fine_mesh"]
    for s in d["seeds"]:
        c = s["ccx_check"]
        assert c["frame_field"]["mesh"] == [320, 48] and len(c["frame_field"]["disks"]) == s["nst"]
        if c["fine"] is not None:
            assert c["fine"]["mesh"] == [640, 96] and c["fine"]["passed"] is True and c["fine"]["life_curve_h"] >= T2.LIFE_H


def _first_feasible_seed(T2):
    import evo_turb_v2 as E
    for s in json.load(open(E.SEEDS_V2, encoding="utf-8"))["seeds"]:
        g = T2.upgrade_genome(s["g"])
        if T2.evaluate(g, "simple")["feasible"]:
            return g
    pytest.skip("нет допустимой затравки")


@pytest.mark.parametrize("what,patch,expect", [
    ("ресурс лопаток и дисков", ("T2", "LIFE_H", 1e12), ["ресурс лопатки 1", "ресурс диска 1"]),
    ("разрушение диска", ("T2", "BURST_MIN", 50.0), ["разрушение диска 1"]),
    ("Mw3 на периферии", ("FL", "MW3_MAX", 0.3), ["Mw3t"]),
    ("σ при 120 %", ("UTS", None, 1.0), ["при 120 %"]),
])
def test_owner_constraints_are_active(T2, what, patch, expect):
    """каждое ограничение решения владельца действует: допустимая затравка при строгом пределе становится недопустимой с этим
    нарушением в why (снятая в evaluate проверка — тест падает)"""
    import funnel_l1 as FL
    import disk1d as D1
    g = _first_feasible_seed(T2)
    mod, name, val = patch
    if mod == "UTS":
        m = D1.material("in713c")
        old = m["uts_MPa"]
        m["uts_MPa"] = [[t, val] for t, _ in old]
        try:
            r = T2.evaluate(g, "simple")
        finally:
            m["uts_MPa"] = old
    else:
        M = T2 if mod == "T2" else FL
        old = getattr(M, name)
        setattr(M, name, val)
        try:
            r = T2.evaluate(g, "simple")
        finally:
            setattr(M, name, old)
    assert not r["feasible"]
    for e in expect:
        assert e in r["meta"]["why"], (what, r["meta"]["why"])


def test_life_cap_decides_old_U4(T2):
    """старые геномы U/4 (поле starts затравки; до 04.12 — допустимы с ресурсом лопатки 1 у предела по экстраполяции кривой):
    теперь недопустимы именно по ресурсу лопатки 1, срок без ограничения P — выше предела"""
    import evo_turb_v2 as E
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    hits = 0
    for g in d["starts"]:
        p = T2.decode(T2.upgrade_genome(g))
        if T2.COOL_NAMES[int(p["cool"])] != "U" or int(p["nst"]) != 4:
            continue
        r = T2.evaluate(T2.upgrade_genome(g), "simple")
        s1 = r["meta"]["stages"][0]
        if s1["life_extrap"] and s1["life_h"] < T2.LIFE_H <= s1["life_h_raw"]:
            assert not r["feasible"] and "ресурс лопатки 1" in r["meta"]["why"]
            assert 1 in r["meta"]["life_extrap"]
            hits += 1
    assert hits >= 1


def test_hot_disk_field_fails_disk_life(T2):
    """без продувки обода (горячее поле диска) допустимая затравка теряет допустимость по ресурсу диска (снятая проверка ресурса
    диска — тест падает; решение владельца 04.12 (3): продувка обязательна)"""
    import evo_turb_v2 as E
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    n_hot = 0
    for s in d["seeds"]:
        g = T2.upgrade_genome(s["g"])
        if not T2.evaluate(g, "simple")["feasible"]:
            continue
        r = T2.evaluate(g, "simple", disk_field="hot")
        n_hot += (not r["feasible"]) and "ресурс диска" in r["meta"]["why"]
    assert n_hot >= 1


def test_hub_guard_nan_and_ngv_iter_cap(T2, monkeypatch):
    """нечисловая высота лопатки — недопустимо («втулка»), а не исключение; потребность СА выше X_ITER_CAP — в следующий проход
    идёт не больше X_ITER_CAP, нарушение «охлаждение СА1 сверх класса K»"""
    g = np.asarray(T2.baseline_genes("K", 3))
    orig = T2.stage_design

    def nan_stage(*a, **k):
        s = orig(*a, **k)
        s["H2"] = float("nan")
        return s
    monkeypatch.setattr(T2, "stage_design", nan_stage)
    r = T2.evaluate(g, "simple")
    assert not r["feasible"] and "втулка" in r["meta"]["why"] and np.isfinite(r["f"])
    monkeypatch.setattr(T2, "stage_design", orig)
    Kn, Kr, dT = T2.cooling_K()
    monkeypatch.setattr(T2, "cooling_K", lambda: (50.0 * Kn, Kr, dT))     # потребность СА в воздухе ×50 — выше X_ITER_CAP
    r = T2.evaluate(g, "simple")
    assert not r["feasible"] and "охлаждение СА1 сверх класса K" in r["meta"]["why"]
    assert max(r["meta"]["x_ngv"]) <= T2.X_ITER_CAP + 1e-12


def test_hub_guard(T2):
    """2 ступени при U = 300 м/с: лопатка длиннее допустимого по втулке — недопустимо, без NaN"""
    p = T2.decode(np.asarray(T2.baseline_genes("U", 3)))
    p.update(nst=2, U=300.0, phi=0.40)
    r = T2.evaluate(T2.encode(p), "simple")
    assert not r["feasible"] and np.isfinite(r["f"])


def test_comp2k_factor(T2, BE):
    g = BE.baseline_genes("comp2")
    r1 = BE.evaluate("comp2", g)
    r2 = T2.eval_comp2k(np.asarray(g))
    assert r2["meta"]["u_disk"] == pytest.approx(T2.K_COMP2 * r1["meta"]["u_disk"], rel=1e-12)
    if r1["meta"]["u_disk"] * T2.K_COMP2 > 1.0:
        assert not r2["feasible"] and "×1,17" in r2["meta"]["why"]


def test_disk_calibration_recorded(T2):
    d = json.load(open(T2.CAL_JSON, encoding="utf-8"))
    t = d["table"]["all"]
    assert np.all(np.diff(t["k"]) >= 0) and np.all(np.diff(t["x"]) > 0)
    assert d["check"]["n_unsafe"] == 0
    assert d["n_profiles"] >= 10 and d["n_errors"] == 0
    ktab, kpeak = T2.disk_ktable()
    assert ktab is not None


AWS_CAL_XFAIL = ("калибровка AWS (1200 профилей, aabd02d): огибающая k(h/r) до 9,37 и запас ресурса 1989 задаёт один профиль "
                 "d323_g0139_s4 (CalculiX 61 ч на ободе; без него быстрая 120 842 ч — опасный в «оставь один»); файл калибровки не "
                 "менялся: с решением владельца 04.12 (1) огибающая — не ограничение, допустимость решает вердикт CalculiX, "
                 "отбор — таблица q 0,99 (turb_v2_disk_select.json); README «Калибровка AWS 04.12», turb_v2_cal_review.json")


@pytest.mark.xfail(strict=True, reason=AWS_CAL_XFAIL)
def test_calibration_loo_has_no_unsafe(T2):
    """«оставь один» без опасных случаев (24 профиля — 0; AWS — 1). strict: исправят — тест пройдёт и xfail надо снять"""
    d = json.load(open(T2.CAL_JSON, encoding="utf-8"))
    assert d["loo"]["n_unsafe"] == 0


def test_seeds_feasible_with_committed_calibration(T2):
    """хотя бы одна затравка допустима при таблицах в репозитории и решениях владельца 04.12 (без подмены; до них — 0 из 15, xfail
    снят 04.12)"""
    import evo_turb_v2 as E
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    assert any(T2.evaluate(T2.upgrade_genome(s["g"]), "simple")["feasible"] for s in d["seeds"])


def test_cal_review_matches_calibration(T2, monkeypatch):
    """числа README «Калибровка AWS» (turb_v2_cal_review.json) — от калибровки в репозитории: хэш файла, таблица, запас; код
    частей = код разбора (копия HEAD); прежняя таблица в разборе — та же, что TABLE_24 (git aabd02d~1), и воспроизводит затравку
    (15 из 15), нынешняя — 0. Нет файла — отказ, а не пропуск: на нём держатся числа README"""
    if not os.path.exists(REVIEW):
        pytest.fail("нет turb_v2_cal_review.json (turb_v2_cal_review.py; закоммитить вместе с README «Калибровка AWS»)")
    r = json.load(open(REVIEW, encoding="utf-8"))
    d = json.load(open(T2.CAL_JSON, encoding="utf-8"))
    monkeypatch.setattr(T2, "DISK_MODE", "fast")             # разбор 04.12 — до решения (1): огибающая с запасом
    monkeypatch.setattr(T2, "_CAL", {})
    assert r["inputs"]["calibration_file_hash"] == T2.cal_hash()
    assert r["inputs"]["calibration_code_hash"] == d["code_hash"] and r["inputs"]["code_matches_calibration"]
    assert r["table_1200"]["k"] == pytest.approx(d["table"]["all"]["k"], rel=1e-9)
    assert r["table_1200"]["margin"] == pytest.approx(T2.disk_life_margin(), rel=1e-9)
    for key in ("x", "k", "margin"):
        assert r["table_24"][key] == pytest.approx(TABLE_24[key], rel=1e-10), key
    lv = {v["name"][:2]: v for v in r["levers"]}
    assert lv["A:"]["eval"]["seeds"]["feasible"] == 0 and lv["F:"]["eval"]["seeds"]["feasible"] == lv["F:"]["eval"]["seeds"]["n"]
    assert lv["F:"]["eval"]["seeds"]["worse"] == 0 and lv["F:"]["eval"]["seeds"]["better"] == 0
    assert lv["F:"]["margin"] == pytest.approx(TABLE_24["margin"], rel=1e-10)


def test_table24_constants_match_git():
    """TABLE_24 — ровно таблица и запас из git aabd02d~1 (источник; в копии без .git или без этого коммита — пропуск)"""
    import subprocess
    try:
        out = subprocess.run(["git", "-C", HERE, "show", "aabd02d~1:routes/gtu/evo/blades/turb_v2_disk_calibration.json"],
                             capture_output=True, text=True, timeout=120, check=True).stdout
    except (OSError, subprocess.SubprocessError):
        pytest.skip("нет git или коммита aabd02d~1 (копия HEAD из git archive)")
    d = json.loads(out)
    assert d["n_profiles"] == 24
    assert d["table"]["all"]["x"] == TABLE_24["x"] and d["table"]["all"]["k"] == TABLE_24["k"]
    assert max([1.0] + [d[k]["life_ratio_fast_to_ccx_range"][1] for k in ("check", "loo")]) == TABLE_24["margin"]


def test_disk_margin_applied_in_evaluate(T2, monkeypatch):
    """запас ресурса диска действует в evaluate (режим "fast"; в "select" он 1): при запасе m (между ресурсами дисков затравки по
    кривой ресурса) затравка с наименьшим ресурсом диска < m × 25 000 ч недопустима только по «ресурс диска», и нарушение — ресурс
    / m против 25 000 ч; с ресурсом ≥ m × 25 000 ч — допустима. Снятый запас (условие или деление в нарушении) — тест падает"""
    import evo_turb_v2 as E
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    gs = [T2.upgrade_genome(s["g"]) for s in d["seeds"]]
    base = [T2.evaluate(g, "simple") for g in gs]
    assert all(r["feasible"] for r in base)
    lives = [min(st["disk_life_curve_h"] for st in r["meta"]["stages"]) for r in base]
    v = sorted(lives)
    m = 0.5 * (v[len(v) // 2 - 1] + v[len(v) // 2]) / T2.LIFE_H
    assert m > 1.0 + 1e-6 and min(lives) < m * T2.LIFE_H < max(lives)
    monkeypatch.setitem(T2._CAL, "margin", m)
    n_lost = n_kept = 0
    for g, life in zip(gs, lives):
        r = T2.evaluate(g, "simple")
        assert r["meta"]["disk_life_margin"] == m
        if life < m * T2.LIFE_H:
            n_lost += 1
            why = (r["meta"].get("why") or "").split("; ")
            assert not r["feasible"] and all(w.startswith("ресурс диска") for w in why), (life, m, why)
            bad = [st for st in r["meta"]["stages"] if st["disk_life_curve_h"] < m * T2.LIFE_H]
            exp = sum(abs(st["disk_life_curve_h"] / m - T2.LIFE_H) / T2.LIFE_H + 1e-3 for st in bad)
            assert r["meta"]["viol"] == pytest.approx(exp, rel=1e-9)
        else:
            n_kept += 1
            assert r["feasible"]
    assert n_lost >= 1 and n_kept >= 1


def test_cal_review_verdict_stats_FIXTURE():
    """разбор калибровки (turb_v2_cal_review.verdict_stats): «опасный» — быстрая ≥ запас × 25 000 ч при CalculiX < 25 000 ч;
    запас по вердикту — наименьший, при котором в «оставь один» 0 опасных; отказы, совпадение вердикта, опасные против 640×96.
    Профили и ресурсы выдуманы (FIXTURE)"""
    import turb_v2_cal_review as R
    lc = {"p1-FIXTURE": 10000.0, "p2-FIXTURE": 100000.0, "p3-FIXTURE": 20000.0, "p4-FIXTURE": 60000.0}
    chk = {"p1-FIXTURE": 30000.0, "p2-FIXTURE": 50000.0, "p3-FIXTURE": 5000.0, "p4-FIXTURE": 30000.0}
    loo = {"p1-FIXTURE": 40000.0, "p3-FIXTURE": 6000.0}          # «оставь один» — только отказавшие по CalculiX
    fine = {"p2-FIXTURE": 20000.0, "p4-FIXTURE": 70000.0}        # CalculiX 640×96
    s1 = R.verdict_stats(chk, loo, lc, fine, margin=1.0)
    assert s1["unsafe_check"] == ["p1-FIXTURE"] and s1["unsafe_loo"] == ["p1-FIXTURE"] and s1["unsafe_vs_640x96"] == ["p2-FIXTURE"]
    assert (s1["n_ccx_fail"], s1["n_ccx_ok"], s1["conservative_rejects"]) == (2, 2, 0) and s1["verdict_agree"] == 0.75
    assert s1["margin_verdict_loo"] == pytest.approx(1.6, rel=1e-8) and s1["margin"] == 1.0
    sv = R.verdict_stats(chk, loo, lc, fine)                     # по вердикту: 40 000 / 25 000 (+1e-9)
    assert sv["margin"] == sv["margin_verdict_loo"] and 1.6 < sv["margin"] < 1.6 * (1 + 1e-8)
    assert sv["n_unsafe_check"] == 0 and sv["n_unsafe_loo"] == 0 and sv["unsafe_vs_640x96"] == ["p2-FIXTURE"]
    assert sv["conservative_rejects"] == 1                       # p4: 30 000 < 40 000 при CalculiX 60 000
    s3 = R.verdict_stats(chk, loo, lc, fine, margin=2.5)
    assert s3["conservative_rejects"] == 2 and s3["n_unsafe_vs_640x96"] == 0


def test_cal_review_where_FIXTURE():
    """место наименьшего ресурса CalculiX (turb_v2_cal_review.where): ось — r/r_out < 0,01, обод — > 0,97, иначе — между (FIXTURE)"""
    import turb_v2_cal_review as R

    def row(r_mm):
        return dict(tag="FIXTURE", r_out=0.1, ccx=dict(life_at=dict(r_mm=r_mm)) if r_mm is not None else dict())
    assert R.where(row(0.0)) == "ось" and R.where(row(0.5)) == "ось"
    assert R.where(row(30.0)) == "между" and R.where(row(90.0)) == "между" and R.where(row(None)) == "между"
    assert R.where(row(98.0)) == "обод"


# =========================================================================== поиск


def _sphere_eval(G):
    """FIXTURE: тестовая функция с дескриптором класса (первый ген → 9 слоёв)"""
    out = []
    for g in G:
        cl = int(min(8, g[0] * 9))
        out.append(dict(f=-float(np.sum((g - 0.3) ** 2)), d=[cl, g[1] * 20 + 50, g[2] * 120 + 300, g[3] * 2.7, g[4] * 80],
                        meta=dict(cool=("U", "K", "K2")[cl // 3], nst=2 + cl % 3, why=None)))
    return out


def test_slab_archive_separates_classes_and_partition_invariant():
    import evo_turb_v2 as E
    lo, hi = [50, 300, 0, 0], [70, 420, 2.7, 80]

    def island(i):
        A = E.SlabCVTArchive(9, 8, lo, hi, 6, seed_key="t-slab-FIXTURE")
        C.map_elites(_sphere_eval, A, 6, C.rng_of("t", "slab", i), 300, batch=20)
        return dict(island=i, config_hash="cfg-FIXTURE", code_hash="code-FIXTURE", n_evals=300, archive=A.to_dict())
    N = 6
    all_ = [island(i) for i in range(N)]
    a1, r1 = E.merge_dicts(all_, range(N), "cfg-FIXTURE", "code-FIXTURE")
    a2, r2 = E.merge_dicts(all_[::-1], range(N), "cfg-FIXTURE", "code-FIXTURE")
    assert r1["complete"] and r2["complete"] and a1.digest() == a2.digest()
    for c in a1.elites():
        assert c // 8 == int(a1.D[c][0])                  # ячейка — в слое своего класса
    rep = E.class_report("turb2", a1)
    assert sum(rep["feasible_by_cool"].values()) == rep["feasible_cells"] == int(a1.filled.sum())
    with pytest.raises(ValueError):
        E.merge_dicts(all_[:-1], range(N), "cfg-FIXTURE", "code-FIXTURE")
    b = E.archive_from_dict(a1.to_dict(), a1.C)
    assert b.digest() == a1.digest()


JOB_FILES = ("jobs_evo_turb_v2.json", "jobs_turb_v2_ccx_cal.json", "jobs_turb_v2_ccx_elites.json", "jobs_turb_v2_ccx_elites_full.json")
ELITE_JOB_FILES = {"jobs_turb_v2_ccx_elites.json": ("turb_v2_elites_merged.json", "simple"),          # вердикт после слияния: файл
                   "jobs_turb_v2_ccx_elites_full.json": ("turb_v2_elites_full_merged.json", "full")}  # кандидатов и профиль


def test_job_files_valid():
    """файлы задач: ≥ 10 частей, раннер их принимает (без AWS). Файл калибровки обязателен (описание выполненного прогона
    20261204T031932Z-f0e5); острова и элиты — если лежат (их могут убрать до решения по рычагу), проверяется каждый отдельно"""
    sys.path.insert(0, os.path.join(GTU, "platform", "aws"))
    import runner
    have = {}
    for name in JOB_FILES:
        p = os.path.join(HERE, name)
        if not os.path.exists(p):
            assert name != "jobs_turb_v2_ccx_cal.json", "нет jobs_turb_v2_ccx_cal.json"
            continue
        jobs = runner.load_jobs(p)
        assert len(jobs) >= 10 and len({j.name for j in jobs}) == len(jobs)
        have[name] = json.load(open(p, encoding="utf-8"))
    d = have["jobs_turb_v2_ccx_cal.json"]
    n = int(d["jobs"][0]["command"].split("--n ")[1].split()[0])
    assert n >= 48 and "--mesh 320 48" in d["jobs"][0]["command"]
    for name, (cand, prof) in ELITE_JOB_FILES.items():
        if name in have:
            assert all("test -f" in j["command"] and "|| exit 2" in j["command"] and " verdict --elites " in j["command"]
                       and f"/{cand} " in j["command"] and f" --profile {prof} " in j["command"] for j in have[name]["jobs"]), name
    if all(n in have for n in ELITE_JOB_FILES):                     # профили не делят ни имён задач, ни файла кандидатов
        a_, b_ = (have[n]["jobs"] for n in ELITE_JOB_FILES)
        assert not {j["name"] for j in a_} & {j["name"] for j in b_}
    if "jobs_evo_turb_v2.json" in have:
        assert all("--smt-scale" in j["command"] for j in have["jobs_evo_turb_v2.json"]["jobs"])
        # вердикт CalculiX решает допустимость элит части: сетка 320×48, эталон 640×96 у первой допустимой класса, потолки
        assert all(" --ccx " in j["command"] and "--ccx-mesh 320 48" in j["command"] and "--ccx-ref-mesh 640 96" in j["command"]
                   and "--ccx-ref-k 1" in j["command"] and "--ccx-tries " in j["command"] for j in have["jobs_evo_turb_v2.json"]["jobs"])


def test_island_job_files_match_calibration(T2):
    """файлы островов и вердикта CalculiX элит, если лежат в репозитории, собраны при нынешних таблицах, решениях владельца и
    затравке (config_hash: хэши калибровки, таблицы отбора, затравки, режимы модели), с допустимой затравкой и по закоммиченному
    коду: dirty == [] (сборка в git worktree add --detach <коммит>; None — сборка вне git, состояние неизвестно — не принимается;
    до ревью 04.12 «not dirty» пропускал None), model_hash и code_hash — те, что у кода в репозитории (рабочая копия с правками
    файлов кода — сверка dirty и хэшей пропускается с их списком: хэши на диске не те, что в git). До 04.12 — xfail strict (файлы при
    таблице 24 профилей, без _guard), снят после пересборки. Запущенный прогон (_guard.launched: коммит сборки и code_hash частей;
    ревью 04.12, поздний вечер — острова, запущенные по 2af14df) — запись: его code_hash и model_hash сверяются с кодом коммита
    сборки (make_jobs_turb_v2.hash_at — по содержимому файлов в git), а не с текущим (части прогона несут код сборки, merge-parts
    требует один код на все части); config, калибровка и таблица — с текущими (merge-parts сверяет config_hash с текущим)"""
    import evo_turb_v2 as E
    import make_jobs_turb_v2 as MJ
    files = E.code_files() + [T2.CAL_JSON, T2.SELECT_JSON, E.SEEDS_V2]
    local = MJ._git_dirty(files)
    if not MJ._git_dirty(T2.DEP_FILES):      # hash_at повторяет core_local.files_hash: на чистых файлах HEAD — тот же хэш
        assert MJ.hash_at("HEAD", T2.DEP_FILES) == T2.model_hash()
    no_git = []
    for name in ("jobs_evo_turb_v2.json", *ELITE_JOB_FILES):
        p = os.path.join(HERE, name)
        if not os.path.exists(p):
            continue
        g = json.load(open(p, encoding="utf-8")).get("_guard") or {}
        assert g.get("cal_hash") == T2.cal_hash(), f"{name}: собран при другой калибровке (или без _guard)"
        assert g.get("select_hash") == T2.select_hash() and g.get("config_hash") == E.config_hash("aws"), f"{name}: другая конфигурация"
        assert g.get("life_curve") == T2.LIFE_CURVE and g.get("disk_rim") == T2.DISK_RIM and g.get("disk_mode") == T2.DISK_MODE
        assert (g.get("seeds_feasible") or [0])[0] > 0, f"{name}: допустимых в затравке 0"
        rec = g.get("launched")
        if rec:                             # запись запущенного прогона: не зависит от правок рабочей копии
            assert g.get("dirty") == [] and rec.get("code_hash") == g.get("code_hash") and rec.get("commit"), f"{name}: запись запуска"
            code_at, model_at = MJ.hash_at(rec["commit"], E.code_files()), MJ.hash_at(rec["commit"], T2.DEP_FILES)
            if code_at is None:
                no_git.append(name)
                continue
            assert g["code_hash"] == code_at and g.get("model_hash") == model_at, f"{name}: хэши не те, что у кода коммита {rec['commit']}"
            continue
        if local:
            continue                        # правки кода в рабочей копии: хэши на диске — не закоммиченные (список — в skip ниже)
        assert g.get("dirty") == [], f"{name}: собран по незакоммиченному коду или вне git (dirty {g.get('dirty')!r})"
        assert g.get("model_hash") == T2.model_hash() and g.get("code_hash") == E.code_hash(), f"{name}: собран по другому коду"
        if name in ELITE_JOB_FILES:         # кандидаты (с 10.12.2026): тот же файл и отобраны текущей моделью (elites --reeval)
            c = g.get("candidates") or {}
            cp = os.path.join(HERE, ELITE_JOB_FILES[name][0])
            assert c.get("sha256") == hashlib.sha256(open(cp, "rb").read()).hexdigest(), f"{name}: файл кандидатов изменён после сборки"
            assert c.get("same_model") is True and c.get("model_hash") == T2.model_hash(), f"{name}: кандидаты отобраны другой моделью"
    if local or no_git:
        pytest.skip(f"рабочая копия с правками файлов кода — dirty и хэши кода не сверены (сверка — в чистой копии HEAD после коммита; gate эти тесты не запускает): {local}"
                    + (f"; нет коммита сборки в истории git (мелкий клон?): {no_git}" if no_git else ""))


def test_make_jobs_guard(T2, tmp_path, monkeypatch):
    """сторож make_jobs_turb_v2.py: затравка допустима (отбор быстрой оценки + записанный вердикт CalculiX) — все три файла с
    _guard (хэши таблиц, режимы модели, допустимых n из n), элиты — командой вердикта; ни одной допустимой (предел ресурса 1e12 ч)
    — код 3 и ни одного файла (ни островов, ни повтора выполненной калибровки); --force-islands — все три с [0, n], задачи те же;
    калибровка — та, что выполнена (файл в репозитории)"""
    import make_jobs_turb_v2 as MJ
    import evo_turb_v2 as E
    n_seeds = len(json.load(open(os.path.join(HERE, "turb_v2_seeds.json"), encoding="utf-8"))["seeds"])

    def built(d):
        assert sorted(os.listdir(d)) == sorted(JOB_FILES)
        return {n: json.load(open(d / n, encoding="utf-8")) for n in JOB_FILES}
    b = tmp_path / "b"
    MJ.main(["--out-dir", str(b)])
    fb = built(b)
    for n, d in fb.items():
        g = d["_guard"]
        assert g["cal_hash"] == T2.cal_hash() and g["seeds_feasible"] == [n_seeds, n_seeds] and g["cal_run"] == ["20261204T031932Z-f0e5"]
        assert g["select_hash"] == T2.select_hash() and g["config_hash"] == E.config_hash("aws") and g["life_factor"] == 2.0
        assert g["model_hash"] == T2.model_hash() and (g["dirty"] is None or isinstance(g["dirty"], list))
    for n, (cand, prof) in ELITE_JOB_FILES.items():
        assert all(" verdict --elites " in j["command"] and f"/{cand} " in j["command"] and f" --profile {prof} " in j["command"]
                   for j in fb[n]["jobs"]), n
        cg = fb[n]["_guard"]["candidates"]          # файл кандидатов и модель его отбора (с 10.12.2026)
        assert cg["file"] == cand and cg["sha256"] == hashlib.sha256(open(os.path.join(HERE, cand), "rb").read()).hexdigest()
        assert cg["same_model"] in (True, None) and cg["model_hash_now"] == T2.model_hash()
    assert "candidates" not in fb["jobs_evo_turb_v2.json"]["_guard"]
    assert all(" --ccx " in j["command"] and f"--ccx-mesh {MJ.CCX['mesh']}" in j["command"] and f"--ccx-ref-k {MJ.CCX['ref_k']}" in j["command"]
               for j in fb["jobs_evo_turb_v2.json"]["jobs"])
    assert MJ.CCX["mesh"] == "320 48" and MJ.CCX["ref_mesh"] == "640 96" and MJ.CCX["ref_k"] == 1 and MJ.ccx_minutes() > 0
    monkeypatch.setattr(T2, "LIFE_H", 1e12)
    a = tmp_path / "a"
    with pytest.raises(SystemExit) as e:
        MJ.main(["--out-dir", str(a)])
    assert e.value.code == 3 and not a.exists()
    c = tmp_path / "c"
    MJ.main(["--out-dir", str(c), "--force-islands"])
    fc = built(c)
    for n in JOB_FILES:
        assert fc[n]["_guard"]["seeds_feasible"] == [0, n_seeds]
        assert fc[n]["jobs"] == fb[n]["jobs"] and fc[n]["defaults"] == fb[n]["defaults"]
    for n in JOB_FILES:                     # задачи в репозитории — ровно сборка этим скриптом (не правлены руками)
        p = os.path.join(HERE, n)
        if os.path.exists(p):
            committed = json.load(open(p, encoding="utf-8"))
            assert fb[n]["jobs"] == committed["jobs"] and fb[n]["defaults"] == committed["defaults"], n
    seeds = json.load(open(os.path.join(HERE, "turb_v2_seeds.json"), encoding="utf-8"))   # затравка без вердикта CalculiX — код 3
    for s_ in seeds["seeds"]:
        s_["ccx_verdict"] = dict(s_.get("ccx_verdict") or {}, passed=False)
    sp = tmp_path / "seeds-FIXTURE.json"
    sp.write_text(json.dumps(seeds), encoding="utf-8")
    monkeypatch.setattr(T2, "LIFE_H", 25000.0)
    monkeypatch.setattr(E, "SEEDS_V2", str(sp))
    v = tmp_path / "v"
    with pytest.raises(SystemExit) as e:
        MJ.main(["--out-dir", str(v)])
    assert e.value.code == 3 and not v.exists()


def test_make_jobs_keeps_launched_record(tmp_path):
    """запущенный прогон — запись (ревью 04.12, поздний вечер: добавление файла вердикта turb2full перезаписало _guard файлов
    островов и калибровки, запущенных по 2af14df): файл с _guard.launched полная сборка не трогает — код 4 и ни одного файла;
    --only-elites пишет только два файла вердикта элит (острова и калибровка — байт в байт прежние); --replace-launched — явно.
    Файл островов в репозитории — запись запуска: коммит 2af14df, code_hash 1d5e0218…, у кода коммита — тот же хэш (FIXTURE — копии)"""
    import shutil
    import evo_turb_v2 as E
    import make_jobs_turb_v2 as MJ
    isl = json.load(open(os.path.join(HERE, "jobs_evo_turb_v2.json"), encoding="utf-8"))
    rec = isl["_guard"].get("launched")
    assert rec and rec["commit"].startswith("2af14df") and rec["code_hash"] == isl["_guard"]["code_hash"]
    assert rec["code_hash"].startswith("1d5e0218") and MJ.hash_at(rec["commit"], E.code_files()) in (rec["code_hash"], None)
    d = tmp_path / "jobs"
    d.mkdir()
    for n in ("jobs_evo_turb_v2.json", "jobs_turb_v2_ccx_cal.json"):
        shutil.copy(os.path.join(HERE, n), d / n)
    before = {n: (d / n).read_bytes() for n in os.listdir(d)}
    with pytest.raises(SystemExit) as e:
        MJ.main(["--out-dir", str(d)])
    assert e.value.code == 4 and {n: (d / n).read_bytes() for n in os.listdir(d)} == before
    MJ.main(["--out-dir", str(d), "--only-elites"])
    assert sorted(os.listdir(d)) == sorted(JOB_FILES) and all((d / n).read_bytes() == b for n, b in before.items())
    for n, (cand, prof) in ELITE_JOB_FILES.items():
        j = json.load(open(d / n, encoding="utf-8"))
        assert len(j["jobs"]) == 10 and all(f"/{cand} " in x["command"] and f" --profile {prof} " in x["command"] for x in j["jobs"])
    MJ.main(["--out-dir", str(d), "--replace-launched"])
    assert "launched" not in json.load(open(d / "jobs_evo_turb_v2.json", encoding="utf-8"))["_guard"]


def test_code_hash_covers_imported_modules():
    """хэш кода прогона (code_files) покрывает каждый модуль трека, загруженный оценкой (простой и полный профиль, колесо
    ступени 2), и данные, которые она читает (до 04.12 — 6 файлов из ~20: правка funnel_l1/funnel_space другой полосой меняла
    оценку без смены хэша). Модули — из отдельного процесса: в этом процессе другие тесты загружают лишнее"""
    import subprocess
    import evo_turb_v2 as E
    code = ("import sys, json, numpy as np, turb_v2 as T2, blade_eval as BE\n"
            "T2.evaluate(np.asarray(T2.baseline_genes('K', 3)), 'simple')\n"
            "T2.evaluate(np.asarray(T2.baseline_genes('U', 4)), 'full')\n"
            "T2.eval_comp2k(np.asarray(BE.baseline_genes('comp2')))\n"
            "print(json.dumps([m.__file__ for m in list(sys.modules.values()) if getattr(m, '__file__', None)]))\n")
    out = subprocess.run([sys.executable, "-c", code], cwd=HERE, capture_output=True, text=True, timeout=300, check=True).stdout
    root = os.path.realpath(GTU)
    used = {os.path.realpath(f) for f in json.loads(out.strip().splitlines()[-1]) if os.path.realpath(f).startswith(root)}
    files = {os.path.realpath(f) for f in E.code_files()}
    assert all(os.path.exists(f) for f in files)
    missing = sorted(os.path.relpath(f, root) for f in used - files if f.endswith(".py"))
    assert not missing, missing
    for need in ("materials.json", "frame3_point_results.json", "turb_v2_ccx.py", "gtu_explore.py"):
        assert any(f.endswith(need) for f in files), need


def test_map_elites_v2_without_local_equals_core():
    """оператор малого шага выключен (p_local = 0) — тот же итог, что core_local.map_elites (FIXTURE: тестовая функция)"""
    import evo_turb_v2 as E
    lo, hi = [50, 300, 0, 0], [70, 420, 2.7, 80]
    A1 = E.SlabCVTArchive(9, 8, lo, hi, 6, seed_key="t-v2-FIXTURE")
    A2 = E.SlabCVTArchive(9, 8, lo, hi, 6, seed_key="t-v2-FIXTURE")
    C.map_elites(_sphere_eval, A1, 6, C.rng_of("t", "v2"), 400, batch=20, s_iso=0.03, s_line=0.2)
    log = E.map_elites_v2(_sphere_eval, A2, 6, C.rng_of("t", "v2"), 400, batch=20, s_iso=0.03, s_line=0.2, p_local=0.0)
    assert A1.digest() == A2.digest() and log[-1]["ok"] == 400
    A3 = E.SlabCVTArchive(9, 8, lo, hi, 6, seed_key="t-v2-FIXTURE")
    E.map_elites_v2(_sphere_eval, A3, 6, C.rng_of("t", "v2"), 400, batch=20, s_iso=0.03, s_line=0.2, p_local=0.5, s_local=0.01)
    assert A3.digest() != A1.digest()


def test_seeds_fed_to_every_island_and_hashed(tmp_path, monkeypatch):
    """затравка подаётся в каждый остров (остров 0 — ещё и опорные геномы), её файл входит в config_hash"""
    import evo_turb_v2 as E
    s = E.seeds_v2("turb2")
    assert len(s) >= 4
    for isl in (1, 2, 7):
        init = E.island_init("turb2", isl)
        assert len(init) == len(s) and all(np.array_equal(a, b) for a, b in zip(init, s))
    i0 = E.island_init("turb2", 0)
    assert len(i0) > len(s) and all(np.array_equal(a, b) for a, b in zip(i0[-len(s):], s))
    h0 = E.config_hash("mini")
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    d["seeds"] = d["seeds"][:-1]
    p = tmp_path / "seeds-FIXTURE.json"
    p.write_text(json.dumps(d), encoding="utf-8")
    monkeypatch.setattr(E, "SEEDS_V2", str(p))
    assert E.config_hash("mini") != h0
    assert len(E.island_init("turb2", 3)) == len(s) - 1


def _fixture_parts(E, tmp, n_parts=4, per=3, code="code-FIXTURE", cfg=None, n_islands=None, extra=False, dup=False, drop=None,
                   code2=None, n_islands_rec=None):
    """FIXTURE: части прогона турбины (слоёный архив масштаба mini на тестовой функции) в формате cmd_part"""
    cfg = cfg or E.config_hash("mini")
    n_isl = n_islands or n_parts * per
    os.makedirs(tmp, exist_ok=True)
    for p in range(n_parts):
        if p == drop:
            continue
        isl = list(C.islands_of_part(p, n_parts, n_isl))
        if dup and p == 1:
            isl = isl + [0]
        if extra and p == n_parts - 1:
            isl = isl + [n_isl + 5]
        A = E.make_archive("turb2", "mini")
        C.map_elites(_sphere_eval, A, A.n_genes, C.rng_of("fx", p), 60, batch=20)
        man = [dict(island=i, seed=0, n_evals=60, config_hash=cfg, code_hash=(code2 if (code2 and p == 0) else code), digest="x",
                    feasible_cells=0, n_errors=0, seconds=0.0) for i in isl]
        with open(os.path.join(tmp, f"part_turb2_{p:03d}.json"), "w", encoding="utf-8") as f:
            json.dump(dict(comp="turb2", part=p, n_parts=n_parts, n_islands=n_islands_rec or n_isl, islands=man, config_hash=cfg,
                           code_hash=code, archive=A.to_dict()), f)
    return n_isl


@pytest.mark.parametrize("case,kw,ok", [
    ("complete", {}, True),
    ("missing_part", dict(drop=2), False),
    ("duplicate_island", dict(dup=True), False),
    ("foreign_config", dict(cfg="cfg-FIXTURE-other"), False),
    ("two_code_versions", dict(code2="code-FIXTURE-2"), False),
    ("extra_islands", dict(extra=True), False),
    ("n_islands_mismatch", dict(n_islands_rec=99), False),
])
def test_merge_parts_completeness(tmp_path, case, kw, ok):
    """слияние частей AWS: полный набор — принято; пропуск, повтор, чужая конфигурация, две версии кода, лишние острова,
    другое число островов в части — отказ (FIXTURE-части)"""
    import evo_turb_v2 as E
    n_isl = _fixture_parts(E, str(tmp_path / case), **kw)
    if ok:
        arch, rep = E.merge_parts("turb2", [str(tmp_path / case)], n_isl, "mini")
        assert rep["complete"] and rep["received"] == n_isl
    else:
        with pytest.raises(ValueError):
            E.merge_parts("turb2", [str(tmp_path / case)], n_isl, "mini")


def _cal_part(n, n_parts, part, tags, code="code-FIXTURE", n_rec=None, extra_tag=None):
    rows = [dict(tag=t) for t in tags[part::n_parts]]
    if extra_tag:
        rows.append(dict(tag=extra_tag))
    return (f"p{part}-FIXTURE", dict(part=part, n_parts=n_parts, n=n_rec or n, code_hash=code, rows=rows))


def test_cal_parts_completeness():
    """сборка калибровки AWS: полный набор — complete; пропуск части, повтор тега, чужой n, чужой код — отказ (FIXTURE)"""
    import turb_v2_ccx as TC
    tags = [f"d{i:03d}_FIXTURE" for i in range(12)]
    full = [_cal_part(12, 3, p, tags) for p in range(3)]
    assert TC.check_cal_parts(full, 3, tags, "code-FIXTURE")["complete"]
    assert not TC.check_cal_parts(full[:2], 3, tags, "code-FIXTURE")["complete"]
    dupt = full[:2] + [_cal_part(12, 3, 2, tags, extra_tag=tags[0])]
    assert not TC.check_cal_parts(dupt, 3, tags, "code-FIXTURE")["complete"]
    foreign_n = full[:2] + [_cal_part(12, 3, 2, tags, n_rec=240)]
    assert not TC.check_cal_parts(foreign_n, 3, tags, "code-FIXTURE")["complete"]
    assert not TC.check_cal_parts(full, 3, tags, "code-FIXTURE-other")["complete"]
    assert not TC.check_cal_parts(full, 3, tags + ["d999_FIXTURE"], "code-FIXTURE")["complete"]


def test_elite_ccx_parts_merge(tmp_path):
    """сборка частей CalculiX элит: все части и все элиты — сводка; пропуск части или чужой файл элит — отказ (FIXTURE)"""
    import turb_v2_ccx as TC
    el = tmp_path / "elites-FIXTURE.json"
    ids = [f"turb2-{i:04d}" for i in range(5)]
    el.write_text(json.dumps(dict(elites=[dict(id=i) for i in ids])), encoding="utf-8")
    stage = dict(stage=1, inserted=True, T_rim_C=700.0, ccx_burst=1.6, fast_burst=1.6, ccx_life_h=1e5, fast_life_h=8e4, ccx_yr=0.7,
                 ccx_gate=True, verdict_ccx=True, verdict_fast=True, seconds=1.0)

    def write(d, parts, src="elites-FIXTURE.json"):
        os.makedirs(d, exist_ok=True)
        for p in parts:
            rows = [dict(tag=i, feasible_fast=True, stages=[stage]) for i in ids[p::3]]
            (d / f"ccx_elites-FIXTURE_p{p:03d}.json").write_text(json.dumps(dict(source=src, part=p, n_parts=3, rows=rows)), encoding="utf-8")
    write(tmp_path / "ok", range(3))
    res = TC.merge_elite_parts([str(tmp_path / "ok")], 3, str(el))
    assert res["report"]["complete"] and res["summary"]["n_elites"] == 5 and res["summary"]["n_unsafe"] == 0
    write(tmp_path / "miss", (0, 2))
    with pytest.raises(ValueError):
        TC.merge_elite_parts([str(tmp_path / "miss")], 3, str(el))
    write(tmp_path / "foreign", range(3), src="other-FIXTURE.json")
    with pytest.raises(ValueError):
        TC.merge_elite_parts([str(tmp_path / "foreign")], 3, str(el))


# =========================================================================== решения владельца 04.12.2026
def test_owner_decisions_defaults(T2):
    """по умолчанию модель — по решениям владельца 04.12: отбор q 0,99 с запасом 1 (1), минимальная кривая ×2 (2) — у рабочих лопаток,
    дисков и СА (NGV_LIMIT "min2", ревью 04.12 вечера), обод при продувке — правило по креплению × охлаждению ротора (dt4; 3, 4);
    прежний смысл — только явными переключателями (окружение или аргументы evaluate)"""
    assert T2.DISK_MODE == "select" and T2.SELECT_Q == 0.99 and T2.disk_life_margin() == 1.0
    assert T2.LIFE_CURVE == "min2" and T2.life_factor() == 2.0 and T2.life_factor("typical") == 1.0
    assert T2.DISK_RIM == "dt4" and T2.NGV_LIMIT == "min2" and set(T2.RIM_RULE) == {"inserted_cooled", "inserted_uncooled",
                                                                                   "blisk_cooled", "blisk_uncooled"}
    d = json.load(open(T2.SELECT_JSON, encoding="utf-8"))
    assert d["quantile"] == T2.SELECT_Q and d["margin"] == 1.0 and "отбор" in d["status"]
    ktab, _ = T2.disk_ktable()
    assert ktab is not None and np.allclose(ktab[1], d["table"]["all"]["k"])


def test_select_table_matches_calibration_parts(T2):
    """таблица отбора — из тех же 1200 профилей, что калибровка в репозитории (тот же код частей и прогон), не убывает с h/r и не
    выше огибающей; число опасных при отборе (быстрая пропустила, CalculiX — нет) записано и мало против отвергнутых верно"""
    d = json.load(open(T2.SELECT_JSON, encoding="utf-8"))
    cal = json.load(open(T2.CAL_JSON, encoding="utf-8"))
    src = d["source"]
    assert src["calibration_code_hash"] == cal["code_hash"] and src["n_profiles"] == cal["n_profiles"] == 1200
    assert src["calibration_file_hash"] == T2.cal_hash() and src["parts_check"]["complete"]
    k, ke = np.asarray(d["table"]["all"]["k"]), np.asarray(cal["table"]["all"]["k"])
    assert np.all(np.diff(k) >= 0) and np.all(k <= ke + 1e-12)
    for key in ("typical", "min2"):
        c = d["check"][key]
        assert c["n"] == 1200 and 0 < c["n_unsafe"] < c["n_ccx_fail"]


def test_dt_rim_from_disc_thermal_results(T2):
    """DT_RIM — огибающая d9 теплового расчёта дисков (platform/fea/disc_thermal_l2v31_results.json; центральная, «обод горячее»,
    h × 0,5, с продувкой): наименьшее T лопатки − T обода по классу, округлённое в сторону горячего обода (не больше и не дальше 1 K);
    опора правила по T лопатки — DT_RIM_TB"""
    d = json.load(open(os.path.join(GTU, "platform", "fea", "disc_thermal_l2v31_results.json"), encoding="utf-8"))
    keys = ("solid_purge", "solid_purge_rimhi", "solid_purge_hx05")
    dt, tb = {}, {}
    for x in d["discs"]:
        rv = x.get("rim_vs_assumed_K") or {}
        if not all(rv.get(k) is not None for k in keys):
            continue
        cat = "cooled" if x["bc"]["purge"]["cooled_rotor"] else "uncooled"
        dt.setdefault(cat, []).append(x["T_blade_C"] - (x["T_rim_assumed_C"] + max(rv[k] for k in keys)))
        tb.setdefault(cat, []).append(x["T_blade_C"])
    for cat in ("cooled", "uncooled"):
        assert min(dt[cat]) - 1.0 < T2.DT_RIM[cat] <= min(dt[cat]), cat
        assert T2.DT_RIM_TB[cat] == pytest.approx((min(tb[cat]), max(tb[cat])), abs=0.05), cat
    assert T2.disk_rim_C(800.0, 900.0, True, "dt") == (800.0 - T2.DT_RIM["cooled"], False)
    assert T2.disk_rim_C(800.0, 650.0, False, "dt")[0] == 650.0 and T2.disk_rim_C(800.0, 690.0, False, "dt")[0] == 683.0
    assert T2.disk_rim_C(900.0, 900.0, False, "cap750") == (750.0, False)


def test_life_curve_switch(T2):
    """минимальная кривая ×2 (решение 04.12 (2)): у неохлаждаемого ротора (U) срок по кривой ресурса — ровно половина срока по
    типовой у каждой лопатки и диска, и ограничение — по нему; переключатель life_curve="typical" — прежний смысл. Геном U — из
    стартов затравки (с СА по min2 класс U отбор не проходит: газ перед СА1 1000 °C — затравки U нет), СА — "t1000": здесь
    проверяется только кривая рабочих лопаток и дисков"""
    import evo_turb_v2 as E
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    su = [g for g in d["starts"] if T2.COOL_NAMES[int(T2.decode(T2.upgrade_genome(g))["cool"])] == "U"]
    assert su, "нет старта класса U"
    g = T2.upgrade_genome(su[0])
    r2, r1 = T2.evaluate(g, "simple", ngv_limit="t1000"), T2.evaluate(g, "simple", life_curve="typical", ngv_limit="t1000")
    assert r2["meta"]["life_factor"] == 2.0 and r1["meta"]["life_factor"] == 1.0
    for a, b in zip(r2["meta"]["stages"], r1["meta"]["stages"]):
        assert a["life_h"] == pytest.approx(b["life_h"], rel=1e-12) and a["life_curve_h"] == pytest.approx(b["life_h"] / 2, rel=1e-12)
        assert a["disk_life_curve_h"] == pytest.approx(b["disk_life_h"] / 2, rel=1e-12) and b["life_curve_h"] == b["life_h"]
    assert r2["meta"]["life_ratio_min"] == pytest.approx(r1["meta"]["life_ratio_min"] / 2, rel=1e-12)


def test_lm_cool_gene_upgrade(T2):
    """ген lm_cool (27-й): геномы 26 генов дополняются lm_cool = 0 (прежний подбор воздуха — тот же f); у класса U ген не действует"""
    import evo_turb_v2 as E
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    g26 = [g for g in d["starts"] if len(g) == T2.N_GENES_V21] or [list(map(float, T2.upgrade_genome(d["starts"][0])[:T2.N_GENES_V21]))]
    x = T2.upgrade_genome(g26[0])
    assert len(x) == len(T2.GENE_NAMES) == 27 and T2.decode(x)["lm_cool"] == 0.0
    base = [s for s in d["seeds"] if s["cool"] != "U"] or pytest.skip("нет затравки охлаждаемого класса")
    p = T2.decode(T2.upgrade_genome(base[0]["g"]))
    p0, p1 = dict(p, lm_cool=0.0), dict(p, lm_cool=1.0)
    r0, r1 = T2.evaluate(T2.encode(p0), "simple"), T2.evaluate(T2.encode(p1), "simple")
    assert r1["meta"]["x_cool_total"] > r0["meta"]["x_cool_total"]
    pu = [g for g in d["starts"] if T2.COOL_NAMES[int(T2.decode(T2.upgrade_genome(g))["cool"])] == "U"]    # U — из стартов
    assert pu, "нет старта класса U"
    q = T2.decode(T2.upgrade_genome(pu[0]))
    for lim in ("t1000", "min2"):
        assert (T2.evaluate(T2.encode(dict(q, lm_cool=0.0)), "simple", ngv_limit=lim)["f"]
                == T2.evaluate(T2.encode(dict(q, lm_cool=1.5)), "simple", ngv_limit=lim)["f"])


def _verdict_FIXTURE(passed_tags, ref_passed=None):
    """FIXTURE: подмена turb_v2_ccx.verdict_elites — прошли только теги из passed_tags (на эталонной сетке 640×96 — из ref_passed,
    по умолчанию те же); вызовы записываются (теги, сетка)"""
    calls, meshes = [], []

    def verdict(items, workers=1, mesh=(320, 48)):
        calls.append([t for _, t, _ in items])
        meshes.append(tuple(mesh))
        ok = passed_tags if tuple(mesh) == (320, 48) or ref_passed is None else ref_passed
        return [dict(tag=t, passed=(t in ok), passed_disks=(t in ok), feasible_fast=True,
                     why=None if t in ok else "диск 1: ресурс FIXTURE", ccx_life_curve_min_h=3e4 if t in ok else 1e4,
                     disks=[dict(stage=1, members=dict(central=dict(seconds=2.0), rimhi=dict(seconds=3.0)))])
                for _, t, _ in items]
    verdict.meshes = meshes
    return verdict, calls


def _ccx_archive_FIXTURE(n_k=10, n_u=3, seed=7):
    """FIXTURE: слоёный архив — n_k допустимых по отбору ячеек класса K (f убывает) и n_u недопустимых класса U"""
    import evo_turb_v2 as E
    A = E.make_archive("turb2", "mini")
    rng = np.random.default_rng(seed)
    cells = list(range(0, 3 * (n_k + n_u), 3))
    for i, c in enumerate(cells):
        A.filled[c] = True
        A.F[c] = 90.0 - 0.1 * i
        A.G[c] = rng.random(A.n_genes)
        A.meta[c] = dict(cool="K" if i < n_k else "U", why=None if i < n_k else "ресурс FIXTURE", viol=0.0 if i < n_k else 1.0 + i,
                         novelty_vec=list(rng.random(4)))
    return A, cells[:n_k]


def _tag(c):
    return f"turb2-{int(c):04d}"


def test_ccx_select_takes_next_elite_of_niche(T2):
    """решение владельца 04.12 (1): элиту, отвергнутую CalculiX, заменяет следующая элита ниши (класса) в порядке отбора; пачка —
    сколько не хватает до k; класс без допустимых — наименее нарушающие без вердикта; класс, где CalculiX отверг всех кандидатов, —
    первая отвергнутая с пометкой near; сводка — проверено, отказало, причины, чем кончилось (FIXTURE-архив и подменённый вердикт).
    Мутация «вердикт не влияет» (выбор — первые k порядка отбора) — тест падает"""
    import evo_turb_v2 as E
    A, feasK = _ccx_archive_FIXTURE()
    order = E.class_order(A, feasK, 3)
    assert sorted(order) == sorted(feasK) and order[0] == feasK[0] and len(set(order)) == len(order)
    passed = {_tag(c) for c in (order[1], order[4], order[5])}
    verdict, calls = _verdict_FIXTURE(passed)
    sel, rows, summ = E.ccx_select("turb2", A, k=3, workers=1, tries=8, verdict=verdict, ref_k=0)
    chosen = [c for c, near in sel if not near]
    assert chosen == [order[1], order[4], order[5]] and chosen != order[:3]
    assert [len(b) for b in calls] == [3, 2, 1] and [r["rank_in_class"] for r in rows] == list(range(6))
    assert set(verdict.meshes) == {(320, 48)}
    assert all(near for c, near in sel if A.meta[c]["cool"] == "U") and sum(1 for c, near in sel if near) == 1
    sk = summ["by_class"]["K"]
    assert (sk["checked"], sk["passed"], sk["failed"], sk["selected"], sk["rejected"], sk["stop"]) == (6, 3, 3, 3, 3, "k")
    assert sk["why"] == {"диск 1: ресурс FIXTURE": 3} and sk["candidates"] == 10 and sk["queue"] == 8
    assert summ["by_class"]["U"]["stop"] == "no_fast_feasible" and summ["total"]["checked"] == 6
    assert sk["disk_seconds_per_elite_main"] == pytest.approx(5.0) and summ["total"]["rounds"] == 3
    verdict, calls = _verdict_FIXTURE(set())
    sel, rows, summ = E.ccx_select("turb2", A, k=3, workers=1, tries=4, verdict=verdict, ref_k=0)
    assert [c for c, near in sel if not near] == [] and len(rows) == 4
    assert [c for c, near in sel if near and A.meta[c]["cool"] == "K"] == [order[0]]
    assert summ["by_class"]["K"]["stop"] == "tries" and summ["by_class"]["K"]["failed"] == 4
    s = E.verdict_summary(rows)
    assert s["K"]["checked"] == 4 and s["K"]["passed"] == 0 and s["K"]["rejected_by_ccx"] == 4
    verdict, calls = _verdict_FIXTURE({_tag(order[9])})            # без потолка: до конца ниши
    sel, rows, summ = E.ccx_select("turb2", A, k=3, workers=1, verdict=verdict, ref_k=0)
    assert [c for c, near in sel if not near] == [order[9]] and len(rows) == 10
    assert summ["by_class"]["K"]["stop"] == "exhausted" and summ["params"]["tries"] is None


def test_ccx_select_reference_mesh(T2):
    """эталонная проверка 640×96 — у первой допустимой класса (ref_k 1): не прошла на 640×96 — отвергнута и заменена следующей
    элитой ниши, у следующей допустимой — снова эталон; остальные k − 1 — только 320×48. В сводке — эталон отдельно (FIXTURE)"""
    import evo_turb_v2 as E
    A, feasK = _ccx_archive_FIXTURE()
    o = E.class_order(A, feasK, 2)
    verdict, calls = _verdict_FIXTURE({_tag(c) for c in o[:4]}, ref_passed={_tag(o[1])})
    sel, rows, summ = E.ccx_select("turb2", A, k=2, workers=1, verdict=verdict)          # ref_k = 1 и сетки — CONFIG
    assert [c for c, near in sel if not near] == [o[1], o[2]]
    assert calls == [[_tag(o[0]), _tag(o[1])], [_tag(o[0])], [_tag(o[1])], [_tag(o[2])]]
    assert verdict.meshes == [(320, 48), (640, 96), (640, 96), (320, 48)]
    sk = summ["by_class"]["K"]
    assert (sk["checked"], sk["ref_checked"], sk["ref_passed"], sk["ref_failed"], sk["selected"]) == (3, 2, 1, 1, 2)
    assert sk["why"] == {"640×96 диск 1: ресурс FIXTURE": 1} and sk["rejected"] == 1
    assert summ["total"]["ref_checked"] == 2 and summ["params"]["ref_mesh"] == [640, 96] and summ["params"]["mesh"] == [320, 48]
    # потолок эталонных проверок: эталон не проходит ни у кого — после ref_tries проверок класс остановлен, выбора нет (near)
    verdict, calls = _verdict_FIXTURE({_tag(c) for c in o}, ref_passed=set())
    sel2, rows2, summ2 = E.ccx_select("turb2", A, k=2, workers=1, verdict=verdict, ref_tries=2)
    s2 = summ2["by_class"]["K"]
    assert [c for c, near in sel2 if not near] == [] and (s2["stop"], s2["ref_checked"], s2["selected"], s2["near"]) == ("ref_tries", 2, 0, 1)
    assert verdict.meshes.count((640, 96)) == 2 and summ2["params"]["ref_tries"] == 2
    # без эталона (ref_k 0) — та же очередь выбирает o[0], o[1]
    verdict, calls = _verdict_FIXTURE({_tag(c) for c in o[:4]}, ref_passed={_tag(o[1])})
    sel0, _, _ = E.ccx_select("turb2", A, k=2, workers=1, verdict=verdict, ref_k=0)
    assert [c for c, near in sel0 if not near] == [o[0], o[1]] and set(verdict.meshes) == {(320, 48)}


def test_ccx_select_batch_does_not_change_choice(T2):
    """упреждение (batch_min) меняет только число проверенных и время, но не выбор (FIXTURE)"""
    import evo_turb_v2 as E
    A, feasK = _ccx_archive_FIXTURE()
    o = E.class_order(A, feasK, 3)
    ok = {_tag(c) for c in (o[2], o[3], o[6], o[7], o[8])}
    res = []
    for bm in (0, 4, 10):
        verdict, calls = _verdict_FIXTURE(ok, ref_passed={_tag(o[3]), _tag(o[6])})
        sel, rows, summ = E.ccx_select("turb2", A, k=3, workers=1, verdict=verdict, batch_min=bm)
        res.append(([c for c, near in sel if not near], len(rows), summ["by_class"]["K"]["surplus"]))
    assert res[0][0] == res[1][0] == res[2][0] == [o[3], o[6], o[7]]
    assert res[0][1] < res[2][1] and res[0][2] == 0 and res[2][2] == 1          # o[8] проверена сверх нужного


def test_ccx_select_retries_crashed_ccx(T2):
    """вердикт, сорванный снятым процессом ccx (код возврата < 0 — 04.12 два ccx 640×96 сняты ядром по памяти, элита осталась без
    эталона и выпала), повторяется один раз; повтор сорван — без вердикта, то есть отказ и следующая элита ниши; ворота расчёта
    (без кода снятия) не повторяются; сорванная строка — retried, в счёт проверенных не идёт (FIXTURE-архив и подменённый вердикт).
    Мутация «без повтора» — тест падает"""
    import evo_turb_v2 as E
    A, feasK = _ccx_archive_FIXTURE(n_k=4, n_u=0)
    o = E.class_order(A, feasK, 1)
    for mode in ("crash_once", "crash_always", "gate"):
        calls, meshes, n_ref = [], [], {}

        def verdict(items, workers=1, mesh=(320, 48)):
            calls.append([t for _, t, _ in items])
            meshes.append(tuple(mesh)[0])
            assert len(calls) < 20
            out = []
            for _, t, _ in items:
                bad = False
                if tuple(mesh) == (640, 96) and t == _tag(o[0]):
                    n_ref[t] = n_ref.get(t, 0) + 1
                    bad = mode != "crash_once" or n_ref[t] == 1
                err = ("ccx завершился с ошибкой (код -9); журнал: FIXTURE" if mode != "gate" else "ворота FIXTURE")
                out.append(dict(tag=t, passed=None if bad else True, passed_disks=None if bad else True, feasible_fast=True,
                                why="диск 1: ворота расчёта не пройдены или сбой" if bad else None,
                                disks=[dict(stage=1, members=dict(central=dict(error=err, gate=False) if bad else dict(seconds=2.0)))]))
            return out
        sel, rows, summ = E.ccx_select("turb2", A, k=1, workers=1, verdict=verdict, ref_k=1)
        K, tot = summ["by_class"]["K"], summ["total"]
        picked = [c for c, near in sel if not near]
        if mode == "crash_once":
            assert picked == [o[0]] and calls == [[_tag(o[0])]] * 3 and meshes == [320, 640, 640]
            assert K["ref_retried"] == 1 and K["ref_checked"] == 1 and K["ref_passed"] == 1 and K["ref_no_verdict"] == 0
            assert tot["why"] == {"640×96 сбой: процесс ccx снят (код < 0), повтор": 1}
            assert [r.get("retried", False) for r in rows] == [False, True, False]
        elif mode == "crash_always":
            assert picked == [o[1]] and calls == [[_tag(o[0])]] * 3 + [[_tag(o[1])]] * 2 and meshes == [320, 640, 640, 320, 640]
            assert K["ref_retried"] == 1 and K["ref_no_verdict"] == 1 and K["rejected"] == 1 and K["stop"] == "k"
            assert tot["why"]["640×96 сбой: процесс ccx снят (код < 0)"] == 1
        else:
            assert picked == [o[1]] and calls == [[_tag(o[0])]] * 2 + [[_tag(o[1])]] * 2 and meshes == [320, 640, 320, 640]
            assert K["ref_retried"] == 0 and K["ref_no_verdict"] == 1
            assert tot["why"] == {"640×96 диск 1: ворота расчёта не пройдены или сбой": 1}
        recs_cells = {int(r["cell"]) for r in rows if not r.get("retried")}
        assert o[0] in recs_cells


def test_ccx_workers_memory_cap():
    """процессов вердикта — не больше, чем помещается в память (640×96 — CCX_GB_640 на процесс, 04.12 расчёт ccx на ней убит по
    памяти; 320×48 — вчетверо меньше); память неизвестна — сколько дано"""
    import evo_turb_v2 as E
    assert E.ccx_workers(64, (640, 96), avail_gb=10.0) == 3 and E.ccx_workers(64, (320, 48), avail_gb=10.0) == 13
    assert E.ccx_workers(4, (320, 48), avail_gb=100.0) == 4 and E.ccx_workers(8, (640, 96), avail_gb=1.0) == 1
    assert E.ccx_workers(4, (640, 96), avail_gb=None) in range(1, 5)


def test_elite_records_feasible_from_ccx(T2, monkeypatch):
    """записи элит с вердиктом: feasible — отбор И CalculiX 320×48 И эталон 640×96 (если был); без строки вердикта — недопустима
    (статус не повышается); feasible_fast — колонкой. Мутация «feasible — по быстрой оценке» — тест падает (FIXTURE-оценка)"""
    import evo_turb_v2 as E
    A, feasK = _ccx_archive_FIXTURE(n_k=4, n_u=0)
    monkeypatch.setattr(E, "evaluate", lambda comp, g, want_geom=False: dict(f=90.0, d=[3.0, 60.0, 400.0, 2.0, 10.0], feasible=True,
                                                                            meta=dict(cool="K", nst=4, why=None)))
    c0, c1, c2, c3 = feasK
    rows = [dict(cell=c0, check="main", passed=True, mesh=[320, 48]), dict(cell=c0, check="ref", passed=False, mesh=[640, 96]),
            dict(cell=c1, check="main", passed=True, mesh=[320, 48]), dict(cell=c2, check="main", passed=False, mesh=[320, 48]),
            dict(cell=c3, check="main", passed=None, mesh=[320, 48])]
    recs = E.elite_records("turb2", A, [(c, False) for c in feasK], rows)
    assert [r["feasible"] for r in recs] == [False, True, False, False] and all(r["feasible_fast"] for r in recs)
    assert all(r["admissible_by"] == "ccx" for r in recs) and recs[0]["ccx_ref"]["passed"] is False
    assert E.elite_records("turb2", A, [(c1, False)], [])[0]["feasible"] is False                  # вердикта нет — недопустима
    r0 = E.elite_records("turb2", A, [(c1, False)])[0]                # без --ccx при отборе "select": допустимость не решена
    assert T2.DISK_MODE == "select" and r0["feasible"] is None and r0["candidate"] is True and r0["admissible_by"] == "none"
    assert r0["feasible_fast"] is True
    monkeypatch.setattr(T2, "DISK_MODE", "fast")                      # прежний смысл (вердикт быстрой оценкой) — как раньше
    r1 = E.elite_records("turb2", A, [(c1, False)])[0]
    assert r1["feasible"] is True and r1["admissible_by"] == "fast_select" and r1["candidate"] is None


def test_part_ccx_verdict_decides_admissibility(T2, tmp_path, monkeypatch):
    """part --ccx (мини-масштаб, 1 остров, затравка): допустимость элит части решает CalculiX — элита с отказом вердикта (FIXTURE:
    отказ у первой проверенной элиты каждого класса — лучшей по отбору) не допустима и не выбрана, её заменяет следующая элита
    ниши; основная сетка 320×48, эталон 640×96 — у первой допустимой класса; сводка в part_*_summary.json и ccx_verdict_*.json.
    Мутации «part без вердикта» (select_elites) или «feasible по быстрой оценке» — тест падает: быстрый отбор того же архива
    выбирает отвергнутую"""
    import evo_turb_v2 as E
    import turb_v2_ccx as TC
    monkeypatch.setattr(E, "SCRATCH", str(tmp_path / "scratch"))
    seen, first, islands_done = [], {}, []
    k_sub = E.CONFIG["archive"]["k_sub"]["mini"]
    out = tmp_path / "part"

    def verdict(items, workers=1, mesh=(320, 48)):
        islands_done.append((out / "part_turb2full_000.json").exists())
        res = []
        for g, t, prof in items:
            seen.append((t, tuple(mesh)))
            comp, cell = t.rsplit("-", 1)
            key = (comp, int(cell) // k_sub // 3)
            ok = tuple(mesh) != (320, 48) or first.setdefault(key, t) != t
            res.append(dict(tag=t, passed=ok, passed_disks=ok, feasible_fast=True, why=None if ok else "диск 1: ресурс FIXTURE",
                            mesh=list(mesh), life_curve="min2", life_factor=2.0, disks=[]))
        return res
    monkeypatch.setattr(TC, "verdict_elites", verdict)
    E.main(["part", "--part", "0", "--n-parts", "1", "--n-islands", "1", "--comps", "turb2,turb2full", "--evals", "64", "--scale", "mini",
            "--k", "2", "--workers", "1", "--ccx", "--out", str(out)])
    el = json.load(open(out / "elites_turb2_part000.json", encoding="utf-8"))["elites"]
    summ = json.load(open(out / "part_000_summary.json", encoding="utf-8"))["comps"]["turb2"]["ccx"]
    vf = json.load(open(out / "ccx_verdict_turb2_part000.json", encoding="utf-8"))
    assert islands_done and all(islands_done)          # вердикт — после островов всех компонентов (срок островов не отнимается)
    seen = [x for x in seen if x[0].startswith("turb2-")]
    ok = [e for e in el if e["feasible"]]
    rejected = {t for (comp, _), t in first.items() if comp == "turb2"}
    n_cls = sum(1 for c in summ["by_class"].values() if c["checked"] >= 1)     # классы с допустимыми по отбору (с СА по min2 — K и K2)
    assert ok and len(rejected) == n_cls >= 2 and all(e["id"] not in rejected and e["ccx_verdict"]["passed"] is True
                                                      and not e["near_feasible"] for e in ok)
    assert all(not e["feasible"] and e["near_feasible"] for e in el if e["id"] in rejected)
    for cl, c in summ["by_class"].items():          # класс с одним кандидатом — отвергнут, кандидаты кончились; иначе — замена
        if c["candidates"] >= 2:
            assert c["selected"] >= 1 and c["stop"] in ("k", "exhausted") and c["failed"] == 1, cl
        elif c["candidates"] == 0:                  # класс без допустимых по отбору (U: газ перед СА1 выше предела min2)
            assert c["checked"] == 0 and c["selected"] == 0 and c["stop"] == "no_fast_feasible", cl
        else:
            assert c["candidates"] == 1 and c["selected"] == 0 and c["stop"] == "exhausted" and c["near"] == 1, cl
    assert any(c["candidates"] >= 2 for c in summ["by_class"].values())
    assert {m for _, m in seen} == {(320, 48), (640, 96)}
    ref = [t for t, m in seen if m == (640, 96)]
    assert len(ref) == len({e["cls"] for e in ok})                         # эталон — у первой допустимой каждого класса
    t = summ["total"]
    assert t["checked"] == sum(1 for _, m in seen if m == (320, 48)) and t["failed"] >= 1 and t["selected"] == len(ok)
    assert t["why"].get("диск 1: ресурс FIXTURE", 0) == t["failed"] and len(vf["rows"]) == len(seen)
    assert json.load(open(out / "part_000_summary.json", encoding="utf-8"))["comps"]["turb2"]["elites_feasible"] == len(ok)
    # тот же архив быстрым отбором: среди первых k класса есть отвергнутая CalculiX — значит, вердикт поменял выбор
    arch = E.archive_from_dict(json.load(open(out / "part_turb2_000.json", encoding="utf-8"))["archive"], E.make_archive("turb2", "mini").C)
    fast = [_tag(c) for c, near in E.select_elites("turb2", arch, 2) if not near]
    assert rejected <= set(fast) and set(fast) != {e["id"] for e in ok}


def test_verdict_life_curve_column(T2):
    """кривая ресурса (решение 04.12 (2)): вердикт решает по минимальной ×2, типовая — колонкой (life_typical_*, passed_*_typical),
    не решает: диск 20 000 ч по минимальной (40 000 по типовой) — отказ при passed_disks_typical True (FIXTURE-диски)"""
    import evo_turb_v2 as E
    import turb_v2_ccx as TC
    disks = [dict(stage=1, life_curve_h=2.0e4, life_h=4.0e4, burst=1.5, passed=False, passed_typical=True, why="ресурс"),
             dict(stage=2, life_curve_h=1.0e6, life_h=2.0e6, burst=1.7, passed=True, passed_typical=True, why=None)]
    r = dict(feasible=True, f=90.0, meta=dict(cool="U", nst=2, why=None))
    v = TC._verdict_record("FIXTURE", "simple", r, disks, (320, 48), (80, 12))
    assert v["passed"] is False and v["passed_disks_typical"] is True and v["ccx_life_typical_min_h"] == 4.0e4
    b = E.verdict_brief(dict(v, check="main"))
    assert b["passed"] is False and b["passed_disks_typical"] is True and b["life_typical_min_h"] == pytest.approx(4.0e4)
    assert b["life_curve"] == T2.LIFE_CURVE == "min2" and b["disks"][0]["life_typical_h"] == pytest.approx(4.0e4)
    g = T2.upgrade_genome(json.load(open(E.SEEDS_V2, encoding="utf-8"))["seeds"][0]["g"])
    m = E.slim_meta(T2.evaluate(g, "simple")["meta"])
    assert all(s["life_curve_h"] == pytest.approx(s["life_h"] / 2) and s["disk_life_curve_h"] == pytest.approx(s["disk_life_h"] / 2)
               for s in m["stages"])


def test_verdict_disk_min_curve_FIXTURE(T2, monkeypatch, tmp_path):
    """вердикт диска (turb_v2_ccx.verdict_disk) — по кривой ресурса: CalculiX (подменён: местный ресурс 40 000 ч по типовой кривой
    на всех трёх полях) при минимальной ×2 — 20 000 ч < 25 000: отказ «ресурс», колонкой passed_typical True; переключатель
    LIFE_CURVE "typical" — проходит; запас по разрушению ниже BURST_MIN — отказ «разрушение»; ворота расчёта — без вердикта (None).
    Мутация «вердикт по типовой кривой» — тест падает. Тепловой расчёт и ccx подменены (FIXTURE): CalculiX не нужен"""
    import types
    import turb_v2_ccx as TC
    life, burst, gate = [4.0e4], [1.5], [True]
    fake = types.SimpleNamespace(
        envelope_members=lambda bc: {"rimhi": {}, "hx05": {}},
        solve=lambda case, bc, workdir=None, keep=False: dict(quality=dict(passed=gate[0]), flags=[],
                                                               summary=dict(T_rim_mid_C=600.0, T_hub_mid_C=450.0, T_max_C=610.0)),
        apply_field=lambda case, th, label: case)
    monkeypatch.setattr(TC, "_dt", lambda: fake)
    monkeypatch.setattr(TC, "WORK", str(tmp_path))
    monkeypatch.setattr(TC, "disk_case", lambda dk, rpm, tag, mesh: dict(name=tag, mesh=dict(nr=mesh[0], nz=mesh[1])))
    monkeypatch.setattr(TC.DK, "run_case", lambda case, workdir=None, keep=False: dict(
        creep=dict(local_min_h=life[0]), burst=dict(margin=burst[0]), quality=dict(passed=True)))
    monkeypatch.setattr(TC, "yield_scan", lambda case, wd: dict(ratio=0.5, ratio_at=None, node=0.5, node_at=None, ip=0.4, ip_at=None))  # FIXTURE
    dk = dict(inserted=True, r=np.array([0.0, 0.2]), p_rim_MPa=100.0, T_rim_C=700.0, life=1.0e5)
    st = dict(stage=1, cooled=False, T_metal_C=800.0, x_rot=0.0, p03=5.0e5, Dm=0.6)
    P = dict(n=12000.0, W_air=20.0, T3=700.0)
    v = TC.verdict_disk("FIXTURE", dk, st, P)
    assert T2.LIFE_CURVE == "min2" and v["life_curve_h"] == pytest.approx(2.0e4) and v["life_h"] == pytest.approx(4.0e4)
    assert v["passed"] is False and v["passed_typical"] is True and v["why"] == "ресурс"
    monkeypatch.setattr(T2, "LIFE_CURVE", "typical")
    v = TC.verdict_disk("FIXTURE", dk, st, P)
    assert v["passed"] is True and v["life_curve_h"] == pytest.approx(4.0e4)
    burst[0] = 1.2
    v = TC.verdict_disk("FIXTURE", dk, st, P)
    assert v["passed"] is False and v["why"] == "разрушение"
    burst[0], gate[0] = 1.5, False
    assert TC.verdict_disk("FIXTURE", dk, st, P)["passed"] is None


def test_verify_seeds_fallback():
    """затравка: отвергнутый CalculiX кандидат слоя заменяется следующим, до k прошедших или tries (FIXTURE)"""
    import evo_turb_v2 as E
    ranked = {"K-4": [dict(id=f"seed-K-4-{i}", g=[0.5] * 27, rank_in_slab=i, cool="K", nst=4) for i in range(6)],
              "U-3": [dict(id=f"seed-U-3-{i}", g=[0.5] * 27, rank_in_slab=i, cool="U", nst=3) for i in range(2)]}
    verdict, calls = _verdict_FIXTURE({"seed-K-4-0", "seed-K-4-3", "seed-K-4-5"})
    seeds, rows = E.verify_seeds(ranked, k=2, workers=1, tries=6, verdict=verdict)
    assert [s["id"] for s in seeds] == ["seed-K-4-0", "seed-K-4-1"] and [s["id_search"] for s in seeds] == ["seed-K-4-0", "seed-K-4-3"]
    assert calls == [["seed-K-4-0", "seed-K-4-1"], ["seed-K-4-2"], ["seed-K-4-3"], ["seed-U-3-0", "seed-U-3-1"]]
    assert all(s["ccx_verdict"]["passed"] for s in seeds) and len(rows) == 6


def test_verdict_merge_picks_first_k_passed(tmp_path):
    """сборка частей вердикта: полнота (пропуск части, чужой файл — отказ), по классу — первые k прошедших в порядке rank_in_class;
    части другого кода (code_hash) или по другому содержимому файла кандидатов с тем же именем (source_sha256) — отказ (ревью
    04.12); --out-elites — файл элит, где feasible только у выбранных прошедших (FIXTURE)"""
    import hashlib
    import evo_turb_v2 as E
    import turb_v2_ccx as TC
    el = tmp_path / "cand-FIXTURE.json"
    ids = [f"turb2-{i:04d}" for i in range(8)]
    els = [dict(id=i, cls="K" if j < 5 else "K2", rank_in_class=(j if j < 5 else j - 5), meta=dict(cool="K")) for j, i in enumerate(ids)]
    el.write_text(json.dumps(dict(elites=els)), encoding="utf-8")
    ok = {"turb2-0001", "turb2-0003", "turb2-0004", "turb2-0007"}

    sha = hashlib.sha256(el.read_bytes()).hexdigest()
    code = E.code_hash()

    def write(d, parts, src="cand-FIXTURE.json", sha_=None, code_=None, mesh_=None):
        os.makedirs(d, exist_ok=True)
        for p in parts:
            m, t = (mesh_(p) if mesh_ else None) or (TC.MESH_REF, TC.TH_MESH)
            rows = [dict(tag=e["id"], cls=e["cls"], rank_in_class=e["rank_in_class"], passed=e["id"] in ok, feasible_fast=True,
                         passed_disks=e["id"] in ok, why=None, ccx_life_curve_min_h=1.0, mesh=list(m)) for e in els[p::3]]
            (d / f"verdict_cand-FIXTURE_p{p:03d}.json").write_text(json.dumps(dict(
                source=src, part=p, n_parts=3, rows=rows, source_sha256=sha_ or sha, mesh=list(m), th_mesh=list(t),
                code_hash=(code_(p) if callable(code_) else code_) or code)), encoding="utf-8")
    write(tmp_path / "ok", range(3))
    res = TC.verdict_merge([str(tmp_path / "ok")], 3, str(el), k=2, out_elites=str(tmp_path / "out-FIXTURE.json"))
    assert res["report"]["complete"] and res["chosen"] == ["turb2-0001", "turb2-0003", "turb2-0007"]
    out = json.load(open(tmp_path / "out-FIXTURE.json", encoding="utf-8"))
    assert [e["id"] for e in out["elites"] if e["feasible"]] == res["chosen"] and all(e["admissible_by"] == "ccx" for e in out["elites"])
    assert out["verdict"]["source_sha256"] == sha and out["verdict"]["code_hash"] == code
    assert out["verdict"]["mesh"] == [320, 48] and out["verdict"]["th_mesh"] == list(TC.TH_MESH) and "320×48" in out["verdict"]["note"]
    for name, mesh_ in (("m80", lambda p: ((80, 12), (20, 6)) if p == 1 else None),          # часть на грубой сетке (ревью 04.12)
                        ("th", lambda p: (TC.MESH_REF, (40, 6)) if p == 2 else None)):          # другая тепловая сетка
        write(tmp_path / name, range(3), mesh_=mesh_)
        with pytest.raises(ValueError, match=r"'mesh_mismatch': \[%d\]" % (1 if name == "m80" else 2)):
            TC.verdict_merge([str(tmp_path / name)], 3, str(el))
    write(tmp_path / "all80", range(3), mesh_=lambda p: ((80, 12), (20, 6)))                     # вся сборка на 80×12 — только явно
    with pytest.raises(ValueError, match=r"'mesh_mismatch': \[0, 1, 2\]"):
        TC.verdict_merge([str(tmp_path / "all80")], 3, str(el))
    r80 = TC.verdict_merge([str(tmp_path / "all80")], 3, str(el), mesh=(80, 12), th_mesh=(20, 6), out_elites=str(tmp_path / "o80-FIXTURE.json"))
    o80 = json.load(open(tmp_path / "o80-FIXTURE.json", encoding="utf-8"))["verdict"]
    assert r80["report"]["complete"] and o80["mesh"] == [80, 12] and "80×12" in o80["note"] and "320×48" not in o80["note"]
    write(tmp_path / "code", range(3), code_=lambda p: "other-code-FIXTURE" if p == 1 else None)     # одна часть — другим кодом
    with pytest.raises(ValueError, match="'code_mismatch': True"):
        TC.verdict_merge([str(tmp_path / "code")], 3, str(el))
    write(tmp_path / "code2", range(3), code_="other-code-FIXTURE")                                  # все — не текущим кодом
    with pytest.raises(ValueError):
        TC.verdict_merge([str(tmp_path / "code2")], 3, str(el))
    assert TC.verdict_merge([str(tmp_path / "code2")], 3, str(el), check_code=False)["report"]["complete"]
    write(tmp_path / "sha", range(3), sha_="0" * 64)                                                 # файл кандидатов перегенерирован
    with pytest.raises(ValueError, match=r"'source_sha_mismatch': \[0, 1, 2\]"):
        TC.verdict_merge([str(tmp_path / "sha")], 3, str(el))
    assert res["by_class"]["K"]["rejected_by_ccx"] == 2 and [x["tag"] for x in res["by_class"]["K"]["skipped_before_last_chosen"]] == ["turb2-0000", "turb2-0002"]
    write(tmp_path / "miss", (0, 2))
    with pytest.raises(ValueError):
        TC.verdict_merge([str(tmp_path / "miss")], 3, str(el))
    write(tmp_path / "foreign", range(3), src="other-FIXTURE.json")
    with pytest.raises(ValueError):
        TC.verdict_merge([str(tmp_path / "foreign")], 3, str(el))


def _cand_FIXTURE(E, path, comp, n=6, profile_of=None, comp_of=None, near=0):
    """файл кандидатов в формате evo_turb_v2.write_elites (FIXTURE): по классу K и K2 кандидаты в порядке ниши; profile_of / comp_of —
    подмена профиля или компонента отдельной элиты (смешанный файл); near — «почти допустимые» класса U (select_elites: в классе
    нет допустимых по отбору; в вердикт не идут)"""
    prof = E.CONFIG["profiles"][comp]
    recs = []
    for j in range(n):
        cl = "K" if j < n // 2 else "K2"
        r = dict(id=f"{comp}-{j:04d}", cls=cl, rank_in_class=j if j < n // 2 else j - n // 2, g=[0.5] * 27, meta=dict(cool=cl),
                 profile=(profile_of or {}).get(j, prof), feasible=None, feasible_fast=True, candidate=True, near_feasible=False)
        if comp_of and j in comp_of:
            r["comp"] = comp_of[j]
        recs.append(r)
    for j in range(near):
        recs.append(dict(id=f"{comp}-{100 + j:04d}", cls="U", rank_in_class=j, g=[0.5] * 27, meta=dict(cool="U"), profile=prof,
                         feasible=None, feasible_fast=False, candidate=False, near_feasible=True))
    E.write_elites(comp, recs, str(path))
    return recs


def test_make_jobs_elites_full_mirrors_turb2():
    """путь после слияния для turb2full (решение 04.12 вечера): свой файл задач того же устройства, что у turb2 — те же части, срок,
    образ и установка, файл кандидатов и профиль — свои (verdict --profile full), имена задач не пересекаются; задачи turb2 —
    прежние имена и файл кандидатов, команда — с --profile simple; одинаковые файлы кандидатов профилей — отказ"""
    import make_jobs_turb_v2 as MJ
    a = MJ.build_elites(10, "turb_v2_elites_merged.json", 16, 48, comp="turb2")
    b = MJ.build_elites(10, "turb_v2_elites_full_merged.json", 16, 48, comp="turb2full")
    assert [j["name"] for j in a["jobs"]] == [f"turbv2-ccxel-p{p:03d}" for p in range(10)]
    assert [j["name"] for j in b["jobs"]] == [f"turbv2-ccxelf-p{p:03d}" for p in range(10)]
    assert a["defaults"] == b["defaults"]
    for ja, jb in zip(a["jobs"], b["jobs"]):
        assert " --profile simple " in ja["command"] and " --profile full " in jb["command"]
        assert "/turb_v2_elites_merged.json " in ja["command"] and "turb_v2_elites_full_merged.json" not in ja["command"]
        mirror = jb["command"].replace("turb_v2_elites_full_merged.json", "turb_v2_elites_merged.json").replace("--profile full", "--profile simple")
        assert mirror == ja["command"] and {k: v for k, v in jb.items() if k not in ("name", "command")} == \
            {k: v for k, v in ja.items() if k not in ("name", "command")}
    assert "turb2full" in b["_comment"] and "--profile full" in b["_comment"] and "--k 16 --tries 48" in b["_comment"]
    with pytest.raises(SystemExit, match="различаться"):
        MJ.main(["--elites-file", "same-FIXTURE.json", "--elites-file-full", "same-FIXTURE.json", "--out-dir", "/nonexistent-FIXTURE"])


def test_candidates_model_guard_FIXTURE(tmp_path, monkeypatch):
    """модель отбора кандидатов (ревью 10.12.2026): verdict — отказ до расчёта, если selection.model_hash не текущая; без записи —
    как прежде; сборщик задач — код 5 и ни одного файла, запись — в _guard.candidates (FIXTURE)"""
    import evo_turb_v2 as E
    import make_jobs_turb_v2 as MJ
    import turb_v2_ccx as TC
    assert TC.candidates_model(dict(elites=[])) is None
    assert TC.candidates_model(dict(selection=dict(model_hash=TC.T2.model_hash()))) == TC.T2.model_hash()
    with pytest.raises(ValueError, match="другой моделью"):
        TC.candidates_model(dict(selection=dict(model_hash="0" * 64)))            # FIXTURE: чужая модель
    p = tmp_path / "cand-FIXTURE.json"
    _cand_FIXTURE(E, p, "turb2")
    d = json.load(open(p, encoding="utf-8"))
    d["selection"] = dict(model_hash="0" * 64, reeval=True)                     # FIXTURE
    p.write_text(json.dumps(d), encoding="utf-8")
    with pytest.raises(ValueError, match="другой моделью"):
        TC.verdict_part(str(p), str(tmp_path / "v"), profile="simple")
    assert not (tmp_path / "v").exists()
    g = MJ.candidates_guard(str(p))
    assert g["same_model"] is False and g["model_hash_now"] == TC.T2.model_hash()
    with pytest.raises(SystemExit) as e:
        MJ.main(["--out-dir", str(tmp_path / "o"), "--only-elites", "--elites-file", str(p)])
    assert e.value.code == 5 and not (tmp_path / "o").exists()


def test_reeval_archive_FIXTURE(monkeypatch):
    """переоценка архива (elites --reeval): каждая ячейка — оценка заново путём островов; ставшая допустимой — в отчёте с прежней
    причиной; ячейка по новому дескриптору; упавшая оценка — не в архив (FIXTURE: подмена оценщика, геномы и дескрипторы — из
    архива слияния 6ddd простого профиля, мета придуманная)"""
    import evo_turb_v2 as E
    d = json.load(open(os.path.join(HERE, "aws", "merged_turb2_20261204T184604Z-6ddd.json"), encoding="utf-8"))
    cells = d["archive"]["cells"][:3]
    arch = E.make_archive("turb2", "aws")
    for k, e in enumerate(cells):
        arch.try_add(np.asarray(e["g"], float), float(e["f"]), np.asarray(e["d"], float), dict(cool="K", why=("M2h3" if k == 0 else None)))
    by = {tuple(np.round(e["g"], 12)): e for e in cells}

    def ev_FIXTURE(comp):
        def ev(G):
            out = []
            for g in G:
                e = by[tuple(np.round(g, 12))]
                if e is cells[2]:
                    out.append(dict(f=-np.inf, d=None, feasible=False, meta=None, ok=False))      # упала
                else:
                    out.append(dict(f=float(e["f"]) + 1.0, d=np.asarray(e["d"]), feasible=True, meta=dict(cool="K", why=None), ok=True))
            return out
        return ev
    monkeypatch.setattr(E, "make_evaluator", ev_FIXTURE)
    new, rep = E.reeval_archive("turb2", arch, "aws")
    c0, c1 = (int(arch.index(np.asarray(e["d"], float))) for e in cells[:2])
    assert rep["n"] == 3 and rep["errors"] == 1 and rep["became_feasible"] == [c0] and rep["why_before"] == {str(c0): "M2h3"}
    assert rep["moved"] == [] and rep["filled_after"] == 2 and new.F[c1] == cells[1]["f"] + 1.0


def test_candidates_reeval_6ddd_recorded():
    """файлы кандидатов после переоценки архивов 6ddd текущей моделью (elites --k 16 --tries 48 --reeval, 10.12.2026): архив —
    6ddd (sha256), стали допустимыми 545 (простой профиль) и 1008, 1020 (полный) — прежняя причина M2h3; в кандидаты они не входят
    (ниже 48 первых по порядку класса). Предложение 8 внешнего ревью «в списки войдут 545, 1008, 1020» — не подтверждено"""
    for f, regained in (("turb_v2_elites_merged.json", [545]), ("turb_v2_elites_full_merged.json", [1008, 1020])):
        d = json.load(open(os.path.join(HERE, f), encoding="utf-8"))
        sel = d.get("selection")
        if not sel:
            pytest.skip(f"{f}: файл кандидатов до переоценки (собирается вторым коммитом в чистой копии)")
        m = os.path.join(HERE, "aws", sel["merged"])
        assert sel["merged_sha256"] == hashlib.sha256(open(m, "rb").read()).hexdigest() and sel["reeval"] and sel["k"] == 16
        rep = sel["reeval_report"]
        assert rep["became_feasible"] == regained and set(rep["why_before"].values()) == {"M2h3"} and rep["became_infeasible"] == []
        assert rep["errors"] == 0 and rep["moved"] == [] and rep["filled_after"] == rep["filled_before"]
        assert not {e["cell"] for e in d["elites"]} & set(regained)


def test_candidates_profile_guard(tmp_path):
    """файл кандидатов — одного компонента и профиля (turb2 — simple, turb2full — full): смешанные профили, смешанные компоненты,
    профиль не по компоненту, колесо, не тот ожидаемый профиль — отказ (FIXTURE)"""
    import evo_turb_v2 as E
    import turb_v2_ccx as TC
    p = tmp_path / "full-FIXTURE.json"
    _cand_FIXTURE(E, p, "turb2full")
    d = json.load(open(p, encoding="utf-8"))
    assert TC.candidates_profile(d) == ("turb2full", "full") == TC.candidates_profile(d, "full")
    with pytest.raises(ValueError, match="ждали 'simple'"):
        TC.candidates_profile(d, "simple")
    _cand_FIXTURE(E, p, "turb2full", profile_of={4: "simple"})                      # одна элита — простого профиля
    with pytest.raises(ValueError, match="смешение профилей"):
        TC.candidates_profile(json.load(open(p, encoding="utf-8")))
    _cand_FIXTURE(E, p, "turb2", comp_of={1: "turb2full"})                          # один профиль строкой, но два компонента
    with pytest.raises(ValueError, match="смешение профилей"):
        TC.candidates_profile(json.load(open(p, encoding="utf-8")))
    bad = dict(d, profile="simple", elites=[dict(e, profile="simple") for e in d["elites"]])   # turb2full с профилем simple
    with pytest.raises(ValueError, match="компонент 'turb2full' с профилем 'simple'"):
        TC.candidates_profile(bad)
    wheel = dict(comp="comp2", comp_v2="comp2k", profile=None, elites=[dict(id="comp2k-0000", g=[0.5] * 10)])
    with pytest.raises(ValueError, match="только турбина"):
        TC.candidates_profile(wheel)
    assert TC.candidates_profile(dict(elites=[dict(id="x-FIXTURE")])) == (None, "simple")   # без полей — как verdict_part: simple
    with pytest.raises(ValueError, match="смешение профилей"):                           # профиль файла simple, элиты — full
        TC.candidates_profile(dict(d, profile="simple"))
    with pytest.raises(ValueError, match="смешение профилей"):                           # компонент файла turb2, элиты — turb2full
        TC.candidates_profile(dict(d, comp="turb2", comp_v2="turb2", elites=[dict(e, comp="turb2full") for e in d["elites"]]))


def test_verdict_path_turb2full(tmp_path, monkeypatch):
    """путь после слияния для turb2full (FIXTURE CalculiX — подмена verdict_elites): verdict_part с --profile full пишет части с
    компонентом и профилем; файл не того или смешанного профиля — отказ до расчёта; verdict-merge --profile full выбирает первые k
    прошедших по классу; части другого кода, по другому содержимому файла кандидатов, со строками или частью другого профиля или
    компонента — отказ; ожидание --profile simple на файле turb2full — отказ"""
    import evo_turb_v2 as E
    import turb_v2_ccx as TC
    el = tmp_path / "cand-full-FIXTURE.json"
    _cand_FIXTURE(E, el, "turb2full", near=1)
    ok = {"turb2full-0001", "turb2full-0002", "turb2full-0004"}
    calls = []

    def verdict(items, workers=1, mesh=TC.MESH_REF, th_mesh=TC.TH_MESH):
        calls.append([(t, p) for _, t, p in items])
        return [dict(tag=t, profile=p, passed=t in ok, passed_disks=t in ok, feasible_fast=True, why=None if t in ok else "диск 1: ресурс",
                     ccx_life_curve_min_h=1e5 if t in ok else 1e3, mesh=list(mesh), disks=[]) for _, t, p in items]
    monkeypatch.setattr(TC, "verdict_elites", verdict)
    out = tmp_path / "parts"
    for part in range(2):
        r = TC.verdict_part(str(el), str(out), workers=1, part=part, n_parts=2, profile="full")
        assert r["profile"] == "full" and r["comp"] == "turb2full" and all(x["comp"] == "turb2full" for x in r["rows"])
    assert all(p == "full" for c in calls for _, p in c) and sum(len(c) for c in calls) == 6
    n_calls = len(calls)
    with pytest.raises(ValueError, match="ждали 'simple'"):                         # задача turb2 на файле turb2full
        TC.verdict_part(str(el), str(tmp_path / "wrong"), workers=1, profile="simple")
    mixed = tmp_path / "mixed-FIXTURE.json"
    _cand_FIXTURE(E, mixed, "turb2full", profile_of={0: "simple"})
    with pytest.raises(ValueError, match="смешение профилей"):
        TC.verdict_part(str(mixed), str(tmp_path / "mixed"), workers=1, profile="full")
    assert len(calls) == n_calls and not (tmp_path / "wrong").exists() and not (tmp_path / "mixed").exists()   # до расчёта
    res = TC.verdict_merge([str(out)], 2, str(el), k=1, profile="full", out_elites=str(tmp_path / "out-FIXTURE.json"))
    assert res["report"]["complete"] and res["report"]["profile"] == "full" and res["report"]["comp"] == "turb2full"
    assert res["chosen"] == ["turb2full-0001", "turb2full-0004"] and sorted(res["by_class"]) == ["K", "K2"]
    o = json.load(open(tmp_path / "out-FIXTURE.json", encoding="utf-8"))
    assert o["profile"] == "full" and o["verdict"]["profile"] == "full" and [e["id"] for e in o["elites"] if e["feasible"]] == res["chosen"]
    src_ids = [e["id"] for e in json.load(open(el, encoding="utf-8"))["elites"]]
    assert [e["id"] for e in o["elites"]] == src_ids and res["near_feasible"] == o["verdict"]["near_feasible"] == ["turb2full-0100"]
    u = [e for e in o["elites"] if e["id"] == "turb2full-0100"][0]                       # «почти допустимая» класса U — в файле,
    assert u["near_feasible"] is True and u["feasible"] is False and u["selected_by_verdict"] is False and u["ccx_verdict"] is None
    with pytest.raises(ValueError, match="ждали 'simple'"):
        TC.verdict_merge([str(out)], 2, str(el), k=1, profile="simple")

    def variant(name, fn):
        d = tmp_path / name
        os.makedirs(d)
        for f in sorted(os.listdir(out)):
            x = json.load(open(out / f, encoding="utf-8"))
            if x["part"] == 1:
                fn(x)
            (d / f).write_text(json.dumps(x), encoding="utf-8")
        return str(d)
    for name, fn, what in (
            ("rows-simple", lambda x: [r.update(profile="simple") for r in x["rows"]], r"'profile_mismatch': \[1\]"),
            ("part-simple", lambda x: x.update(profile="simple"), r"'profile_mismatch': \[1\]"),
            ("rows-noprof", lambda x: ([r.pop("profile") for r in x["rows"]], x.pop("profile")), r"'profile_mismatch': \[1\]"),
            ("rows-turb2", lambda x: [r.update(comp="turb2") for r in x["rows"]], r"'profile_mismatch': \[1\]"),
            ("part-turb2", lambda x: x.update(comp="turb2"), r"'profile_mismatch': \[1\]"),
            ("code", lambda x: x.update(code_hash="other-code-FIXTURE"), "'code_mismatch': True"),
            ("sha", lambda x: x.update(source_sha256="0" * 64), r"'source_sha_mismatch': \[1\]")):
        with pytest.raises(ValueError, match=what):
            TC.verdict_merge([variant(name, fn)], 2, str(el), k=1, profile="full")
    nc = tmp_path / "cand-nocomp-FIXTURE.json"                                         # файл кандидатов без компонента
    _cand_FIXTURE(E, nc, "turb2full")
    x = json.load(open(nc, encoding="utf-8"))
    for key in ("comp", "comp_v2"):
        x.pop(key)
    nc.write_text(json.dumps(x), encoding="utf-8")
    out2 = tmp_path / "parts-nocomp"
    for part in range(2):
        assert TC.verdict_part(str(nc), str(out2), workers=1, part=part, n_parts=2, profile="full")["comp"] is None
    assert TC.verdict_merge([str(out2)], 2, str(nc), k=1, profile="full")["report"]["complete"]
    f1 = out2 / "verdict_cand-nocomp-FIXTURE_p001.json"
    y = json.load(open(f1, encoding="utf-8"))
    for r in y["rows"]:
        r["comp"] = "turb2full"                                                         # строки с компонентом при файле без него
    f1.write_text(json.dumps(y), encoding="utf-8")
    with pytest.raises(ValueError, match=r"'profile_mismatch': \[1\]"):
        TC.verdict_merge([str(out2)], 2, str(nc), k=1, profile="full")
    _cand_FIXTURE(E, el, "turb2full", profile_of={5: "simple"})                       # файл кандидатов стал смешанным
    with pytest.raises(ValueError, match="смешение профилей"):
        TC.verdict_merge([str(out)], 2, str(el), k=1)


def test_switch_review_recorded(T2):
    """«сумма прячет потерю» (turb_v2_switches.json, evo_turb_v2.py switches): ступени решений 04.12 по одному над прежними
    затравками и элитами; ступень «модель сейчас» — та, чьи переключатели равны умолчаниям модуля и без рычага (пересчёт части
    строк совпадает); счётчики «хуже/лучше, перестали/стали проходить отбор» согласованы со строками. Счёт — только отбор
    (быстрая оценка): поле pass_select, не feasible (ревью 04.12: допустимость решает вердикт CalculiX)"""
    import evo_turb_v2 as E
    p = os.path.join(HERE, "turb_v2_switches.json")
    if not os.path.exists(p):
        pytest.fail("нет turb_v2_switches.json (evo_turb_v2.py switches; закоммитить вместе с README)")
    d = json.load(open(p, encoding="utf-8"))
    steps = d["steps"]
    assert [s["name"] for s in steps] == [s[0] for s in E.SWITCHES]
    assert d["inputs"]["seeds"] == 15 and d["inputs"]["elites"] >= 1
    assert all("feasible" not in s and all("feasible" not in r for r in s["rows"]) for s in steps)
    for prev, cur in zip(steps, steps[1:]):
        pr = {r["id"]: r for r in prev["rows"]}
        lost = sum(1 for r in cur["rows"] if pr[r["id"]]["pass_select"] and not r["pass_select"])
        gained = sum(1 for r in cur["rows"] if r["pass_select"] and not pr[r["id"]]["pass_select"])
        worse = sum(1 for r in cur["rows"] if r["f"] < pr[r["id"]]["f"] - 1e-9)
        assert cur["vs_prev"]["lost_select"] == lost and cur["vs_prev"]["gained_select"] == gained and cur["vs_prev"]["worse"] == worse
        assert cur["pass_select"] - prev["pass_select"] == gained - lost
    now = [s for s in steps if (s["disk_mode"], s["life_curve"], s["disk_rim"], s["ngv_limit"], s["lm_cool"])
           == (T2.DISK_MODE, T2.LIFE_CURVE, T2.DISK_RIM, T2.NGV_LIMIT, None)]
    assert len(now) == 1 and "модель сейчас" in now[0]["name"], [s["name"] for s in steps]
    now = now[0]
    sd = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    gid = dict(zip(sd["starts_ids"], sd["starts"]))
    for r in now["rows"][:3]:
        rr = T2.evaluate(T2.upgrade_genome(gid[r["id"]]), "simple")
        assert rr["f"] == pytest.approx(r["f"], abs=1e-6) and rr["feasible"] == r["pass_select"]  # в файле — 11 значащих цифр


# =========================================================================== ревью 04.12 вечера


def test_ngv_limit_min2(T2, monkeypatch):
    """СА по решению 04.12 (2) (NGV_LIMIT "min2", ревью: металл 1000 °C — 238 ч по минимальной кривой при 90 МПа): предел металла —
    t_allow_C(90 МПа, 25 000·2 ч), подбор воздуха охлаждаемого СА — на 1,25·25 000·2 ч; неохлаждаемый СА — газ перед ним не выше
    предела; у охлаждаемого — ограничение «ресурс СА» по металлу при фактическом воздухе. "t1000" — прежний смысл. Мутации «предел
    1000 °C при min2» или «без ограничения ресурс СА» — тест падает"""
    lm = T2.lmp_fast()
    lim, size = T2.ngv_metal_C("min2")
    assert lim == pytest.approx(T2.t_allow_C(lm, T2.SIG_NGV_MPA, T2.LIFE_H * T2.LIFE_FACTOR_MIN), abs=1e-9) and size < lim < 1000.0
    assert lm.life_h_cap(T2.SIG_NGV_MPA, lim)[0] / T2.LIFE_FACTOR_MIN == pytest.approx(T2.LIFE_H, rel=1e-3)
    assert lm.life_h_cap(T2.SIG_NGV_MPA, 1000.0)[0] / T2.LIFE_FACTOR_MIN < 0.02 * T2.LIFE_H            # 1000 °C: сотни часов
    assert T2.ngv_metal_C("t1000") == (1000.0, 1000.0)
    with pytest.raises(ValueError):
        T2.ngv_metal_C("typo")
    gu = T2.baseline_genes("U", 3)                              # неохлаждаемый СА: газ перед СА1 — T41 точки (1000 °C)
    r1, r2 = T2.evaluate(gu, "simple", ngv_limit="t1000"), T2.evaluate(gu, "simple", ngv_limit="min2")
    why1, why2 = r1["meta"].get("why") or "", r2["meta"].get("why") or ""
    assert "газ перед неохлаждаемым СА1" not in why1 and "газ перед неохлаждаемым СА1" in why2 and not r2["feasible"]
    assert r2["meta"]["ngv_limit"] == "min2" and r2["meta"]["T_ngv_allow_C"] == pytest.approx(lim)
    gk = T2.baseline_genes("K", 3)                              # охлаждаемый СА1: воздуха больше, металл не выше предела подбора
    k1, k2 = T2.evaluate(gk, "simple", ngv_limit="t1000"), T2.evaluate(gk, "simple", ngv_limit="min2")
    assert k2["meta"]["x_ngv"][0] > k1["meta"]["x_ngv"][0]
    s1 = k2["meta"]["stages"][0]
    # подбор — на T подбора (1,25·срок) по газу прошлого прохода (3 прохода; у K3 при min2 невязка воздуха 1,4e-3 > 1e-3); металл и
    # ресурс СА — по воздуху, который фактически стоит в итоговом проходе: между T подбора и пределом, ресурс ≥ 25 000 ч
    K_ngv = T2.cooling_K()[0]
    Tg, Tc, x = s1["T_gas_ngv_C"], T2.point()["T3"] - 273.15, k2["meta"]["x_ngv"][0]
    assert s1["T_ngv_metal_C"] == pytest.approx(Tg - x / (K_ngv + x) * (Tg - Tc), abs=1e-9)
    assert size - 5.0 < s1["T_ngv_metal_C"] <= lim and s1["ngv_life_min_curve_h"] >= T2.LIFE_H
    assert not any(w.startswith("ресурс СА") for w in (k2["meta"].get("why") or "").split("; "))
    monkeypatch.setattr(T2, "ngv_metal_C", lambda rule=None: (lim, 1000.0) if (rule or T2.NGV_LIMIT) == "min2" else (1000.0, 1000.0))
    k3 = T2.evaluate(gk, "simple", ngv_limit="min2")           # воздух подобран на 1000 °C — металл выше предела: «ресурс СА1»
    assert any(w.startswith("ресурс СА1") for w in (k3["meta"].get("why") or "").split("; ")) and not k3["feasible"]
    assert k3["meta"]["stages"][0]["ngv_life_min_curve_h"] < T2.LIFE_H


def test_rim_rule_dt4_matches_file(T2):
    """правило обода dt4 (ревью 04.12 вечера): числа RIM_RULE — из turb_v2_rim_rule.json (c0, c1 округлены вверх, опора — диапазон
    T лопатки категории), правило файла воспроизводится build_rim_rule по его строкам, на данных правило не ниже теплового расчёта
    (наибольшее из трёх полей d9) ни у одного диска; формула disk_rim_C "dt4" = turb_v2_ccx.rim_rule_T, не выше T лопатки и T_rel;
    другая точка (T3) — отказ. Нет файла — отказ"""
    import turb_v2_ccx as TC
    p = os.path.join(HERE, "turb_v2_rim_rule.json")
    if not os.path.exists(p):
        pytest.fail("нет turb_v2_rim_rule.json (turb_v2_ccx.py rim-rule --write; закоммитить вместе с turb_v2.py)")
    d = json.load(open(p, encoding="utf-8"))
    rb = TC.build_rim_rule(d["rows"])
    Tc = T2.point()["T3"] - 273.15
    assert set(T2.RIM_RULE) == set(TC.RIM_CATS) == set(d["rule"])
    for cat in TC.RIM_CATS:
        f, c = d["rule"][cat], T2.RIM_RULE[cat]
        assert rb[cat]["c0"] == pytest.approx(f["c0"], abs=1e-9) and rb[cat]["c1"] == pytest.approx(f["c1"], abs=1e-12), cat
        assert f["c0"] <= c["c0"] < f["c0"] + 0.01 + 1e-9 and f["c1"] <= c["c1"] < f["c1"] + 1e-5 + 1e-12, cat
        assert c["tb"] == pytest.approx(tuple(f["T_blade_range_C"]), abs=0.1) and f["n"] >= 30 and f["T_cool_C"] == [c["tc"]]
        assert abs(c["tc"] - Tc) < 0.5 and f["conservatism_K"]["min"] >= -1e-9
        for r in d["rows"]:
            if r["cat"] != cat or not r["gate"]:
                continue
            T, ex = T2.disk_rim_C(r["T_blade_C"], 1e9, r["cooled"], "dt4", inserted=r["inserted"])
            assert T >= r["T_rim_max_C"] - 1e-9 and not ex, (cat, r["tag"])
            assert T == pytest.approx(TC.rim_rule_T(c, r["T_blade_C"], Tc), abs=1e-12)
    hi = T2.RIM_RULE["inserted_cooled"]["tb"][1]
    assert T2.disk_rim_C(hi + 5.0, 1e9, True, "dt4", inserted=True, with_hot=True)[1:] == (True, True)
    assert T2.disk_rim_C(500.0, 1e9, True, "dt4", inserted=True, with_hot=True)[1:] == (True, False)
    assert T2.disk_rim_C(800.0, 500.0, True, "dt4", inserted=True)[0] == 500.0
    assert T2.disk_rim_C(450.0, 1e9, False, "dt4", inserted=False)[0] <= 450.0
    with pytest.raises(ValueError):
        T2.disk_rim_C(800.0, 900.0, True, "typo")


def test_rim_rule_hot_side_out_of_support_is_infeasible(T2, monkeypatch):
    """dt4: T лопатки выше опоры правила категории — по отбору недопустимо («обод диска k вне опоры правила»), ниже — только
    пометка disk_rim_extrap; "dt" — без такого ограничения. Мутация «вне опоры — только пометка» — тест падает"""
    import evo_turb_v2 as E
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    g = T2.upgrade_genome(d["seeds"][0]["g"])
    r0 = T2.evaluate(g, "simple")
    assert not any("вне опоры правила" in w for w in (r0["meta"].get("why") or "").split("; "))
    rr = {k: dict(v, tb=(v["tb"][0], 300.0)) for k, v in T2.RIM_RULE.items()}
    monkeypatch.setattr(T2, "RIM_RULE", rr)
    r1 = T2.evaluate(g, "simple")
    why = (r1["meta"].get("why") or "").split("; ")
    assert not r1["feasible"] and any(w.startswith("обод диска 1 вне опоры правила") for w in why)
    assert not any("вне опоры правила" in w for w in (T2.evaluate(g, "simple", disk_rim="dt")["meta"].get("why") or "").split("; "))


def test_novelty_lm_cool_only_for_cooled(T2):
    """признак новизны lm_cool (ревью 04.12): у класса U ген не действует на оценку — и в новизне ноль (элиты U, одинаковые
    физически, не «непохожи» по нему); у охлаждаемых — lm_cool/2"""
    pu = T2.decode(T2.baseline_genes("U", 3))
    pk = T2.decode(T2.baseline_genes("K", 3))
    d = [0.0, 60.0, 400.0, 2.0, 10.0]
    for lm in (0.0, 0.8, 1.6):
        assert T2.novelty_vector(dict(pu, lm_cool=lm), d, 3, "U")[-1] == 0.0
        assert T2.novelty_vector(dict(pk, lm_cool=lm), d, 3, "K")[-1] == pytest.approx(lm / 2.0)
    a = T2.novelty_vector(dict(pu, lm_cool=0.0), d, 3, "U")
    b = T2.novelty_vector(dict(pu, lm_cool=1.5), d, 3, "U")
    assert np.array_equal(a, b)


def test_select_mode_requires_select_table(T2, monkeypatch, tmp_path):
    """DISK_MODE "select" без таблицы отбора — отказ (ревью 04.12: молча шла единая поправка пика — другой отбор при том же режиме);
    "fast" таблицу отбора не требует"""
    monkeypatch.setattr(T2, "SELECT_JSON", str(tmp_path / "нет-FIXTURE.json"))
    monkeypatch.setattr(T2, "_CAL", {})
    monkeypatch.setattr(T2, "DISK_MODE", "select")
    with pytest.raises(FileNotFoundError):
        T2.disk_ktable()
    monkeypatch.setattr(T2, "_CAL", {})
    monkeypatch.setattr(T2, "DISK_MODE", "fast")
    assert T2.disk_ktable()[0] is not None


def test_cached_verdict_key(T2, monkeypatch):
    """кэш вердикта (--verdict-cache): строка берётся, только если тот же геном, тот же хэш кода прогона (code_hash — модель,
    turb_v2_ccx.py, disc_thermal.py), кривая, правило обода, сетка прочности и тепловая сетка (ревью 04.12: сверялись только хэш
    модели, кривая и обод). FIXTURE: подменённый вердикт"""
    import evo_turb_v2 as E
    import turb_v2_ccx as TC
    g = [0.5] * len(T2.GENE_NAMES)
    base = dict(g=g, code_hash=E.code_hash(), model_hash=T2.model_hash(), life_curve=T2.LIFE_CURVE, disk_rim=T2.DISK_RIM,
                mesh=list(TC.MESH_REF), th_mesh=list(TC.TH_MESH), passed=True, tag="old-FIXTURE")
    calls = []

    def verdict(items, workers=1):
        calls.append([t for _, t, _ in items])
        return [dict(tag=t, passed=False) for _, t, _ in items]
    for change, hit in ((dict(), True), (dict(code_hash="other-FIXTURE"), False), (dict(model_hash="other-FIXTURE"), False),
                        (dict(life_curve="typical"), False), (dict(disk_rim="dt"), False), (dict(mesh=[640, 96]), False),
                        (dict(th_mesh=[40, 6]), False), (dict(g=[0.4] * len(g)), False)):
        calls.clear()
        run = E.cached_verdict([dict(base, **change)], verdict=verdict)
        out = run([(np.asarray(g), "new-FIXTURE", "simple")])
        assert (run.stats["hit"], run.stats["miss"]) == ((1, 0) if hit else (0, 1)), change
        assert out[0]["passed"] is hit and out[0]["tag"] == "new-FIXTURE" and (calls == []) == hit
        if not hit:
            assert out[0]["code_hash"] == E.code_hash() and out[0]["g"] == [float(x) for x in g]


def test_disc_bc_flows(T2):
    """граничные условия вердикта (disc_bc) по решениям владельца 04.12: продувка всегда (3, d1); ротор с охлаждением лопаток — весь
    воздух ротора по F1 и продувка 0,25 % G по F3 (d10); без охлаждения ротора — 0,5 % G поровну (d2); воздух — T3; φ замка 0,35,
    блиск — 1; ребро 0,03·Dm; конец ребра — T металла лопатки"""
    import turb_v2_ccx as TC
    P = dict(n=12000.0, W_air=20.0, T3=700.0)
    st = dict(stage=1, cooled=True, x_rot=0.023, T_metal_C=850.0, p03=6.0e5, Dm=0.5)
    bc = TC.disc_bc(dict(inserted=True), st, P)
    assert bc["m_face_F1_kg_s"] == pytest.approx(0.023 * 20.0) and bc["m_face_F3_kg_s"] == pytest.approx(0.0025 * 20.0)
    assert bc["purge"] is True and bc["cooled_rotor"] is True and bc["phi_att"] == 0.35 and bc["blisk"] is False
    assert bc["T_cool_C"] == pytest.approx(700.0 - 273.15) and bc["T_platform_C"] == 850.0 and bc["L_att_m"] == pytest.approx(0.015)
    bu = TC.disc_bc(dict(inserted=False), dict(st, cooled=False, x_rot=0.0), P)
    assert bu["m_face_F1_kg_s"] == pytest.approx(0.0025 * 20.0) == bu["m_face_F3_kg_s"]
    assert bu["purge"] is True and bu["cooled_rotor"] is False and bu["phi_att"] == 1.0 and bu["blisk"] is True
    assert TC.PURGE_G == pytest.approx(0.005) and TC.ENV_TAGS == ("central", "rimhi", "hx05")
    assert TC.rim_cat(True, True) == "inserted_cooled" and TC.rim_cat(False, False) == "blisk_uncooled"


def test_verdict_disk_members_and_governing_FIXTURE(T2, monkeypatch, tmp_path):
    """вердикт диска (verdict_disk): три поля огибающей d9 — центральная, «обод горячее», h × 0,5 — с граничными условиями disc_bc
    (члены огибающей — поверх них), решает наименьший ресурс и наименьший запас, T обода — наибольшее (FIXTURE: тепловой расчёт и
    ccx подменены; ресурс по полю — из пути задачи)"""
    import types
    import turb_v2_ccx as TC
    seen = {}
    life = {"central": 9.0e5, "rimhi": 3.0e5, "hx05": 6.0e5}
    burst = {"central": 1.9, "rimhi": 1.8, "hx05": 1.6}
    trim = {"central": 600.0, "rimhi": 640.0, "hx05": 620.0}

    def tg_of(path):
        return [t for t in TC.ENV_TAGS if f"{os.sep}{t}{os.sep}" in path + os.sep][0]

    def solve(case, bc, workdir=None, keep=False):
        t = tg_of(workdir)
        seen[t] = dict(bc)
        return dict(quality=dict(passed=True), flags=[], summary=dict(T_rim_mid_C=trim[t], T_hub_mid_C=450.0, T_max_C=trim[t] + 5))
    fake = types.SimpleNamespace(envelope_members=lambda bc: {"rimhi": dict(phi_att=0.6), "hx05": dict(h_mult=0.5)}, solve=solve,
                                 apply_field=lambda case, th, label: dict(case, label=label))
    monkeypatch.setattr(TC, "_dt", lambda: fake)
    monkeypatch.setattr(TC, "WORK", str(tmp_path))
    monkeypatch.setattr(TC, "disk_case", lambda dk, rpm, tag, mesh: dict(name=tag, mesh=dict(nr=mesh[0], nz=mesh[1])))
    monkeypatch.setattr(TC.DK, "run_case", lambda case, workdir=None, keep=False: dict(
        creep=dict(local_min_h=life[tg_of(workdir)]), burst=dict(margin=burst[tg_of(workdir)]), quality=dict(passed=True)))
    monkeypatch.setattr(TC, "yield_scan", lambda case, wd: dict(ratio=0.5, ratio_at=None, node=0.5, node_at=None, ip=0.4, ip_at=None))  # FIXTURE
    dk = dict(inserted=True, r=np.array([0.0, 0.2]), p_rim_MPa=100.0, T_rim_C=700.0, life=1.0e5)
    st = dict(stage=1, cooled=True, T_metal_C=850.0, x_rot=0.02, p03=5.0e5, Dm=0.6)
    P = dict(n=12000.0, W_air=20.0, T3=700.0)
    v = TC.verdict_disk("FIXTURE", dk, st, P)
    assert set(v["members"]) == set(seen) == {"central", "rimhi", "hx05"}
    bc0 = TC.disc_bc(dk, st, P)
    assert all(seen[t]["m_face_F1_kg_s"] == bc0["m_face_F1_kg_s"] and seen[t]["purge"] for t in seen)
    assert seen["central"]["phi_att"] == 0.35 and seen["rimhi"]["phi_att"] == 0.6 and seen["hx05"].get("h_mult") == 0.5
    assert v["life_governed_by"] == "rimhi" and v["life_curve_h"] == pytest.approx(3.0e5 / T2.life_factor())
    assert v["burst"] == pytest.approx(1.6) and v["T_rim_max_C"] == 640.0 and v["passed"] is True


def test_yield_ys_matches_materials3d():
    """σ0,2(T) вердикта диска (turb_v2_ccx.ys_MPa) — та же оценка, что у 3D L3 (fea_mass/materials3d.Material.ys): у in713c в
    materials.json σ0,2 только при 20 °C, при нагреве — σ0,2(20)·σв(T)/σв(20); при 452 °C около 616 МПа (оценка, как в
    meanline_evidence.md); за краем таблицы σв — крайнее значение"""
    import turb_v2_ccx as TC
    sys.path.insert(0, os.path.join(GTU, "fea_mass"))
    import materials3d as M3
    mat = TC.DK.load_material("in713c")
    m3 = M3.Material("in713c")
    for T in (20.0, 300.0, 452.0, 700.0, 870.0, 950.0):
        assert float(TC.ys_MPa(mat, T)) == pytest.approx(m3.ys(T), rel=1e-12)
    assert float(TC.ys_MPa(mat, 452.0)) == pytest.approx(616.0, abs=0.5)
    assert np.allclose(TC.ys_MPa(mat, np.array([20.0, 452.0])), [689.0, TC.ys_MPa(mat, 452.0)])
    two = dict(mat, ys_MPa=[[20, 800.0], [500, 600.0]])          # FIXTURE: таблица из двух точек — по таблице
    assert float(TC.ys_MPa(two, 260.0)) == pytest.approx(700.0)
    with pytest.raises(ValueError):
        TC.ys_MPa(dict(key="FIXTURE"), 20.0)


def _frd_dat_FIXTURE(tmp_path, mesh, S_node, T_node, s_ip):
    """выдуманные итоги disk.py (FIXTURE): disk.frd в формате, который читает disk.parse_frd (блоки STRESS и NDTEMP, поля по 12
    знаков), и disk.dat — напряжения в точках интегрирования средней плоскости (номера 10–18, как disk.postprocess)"""
    L = []
    for name, vals in (("STRESS", S_node), ("NDTEMP", {n: [t] for n, t in T_node.items()})):
        L.append(f" -4  {name:<8s}    6    1")
        for n in sorted(vals):
            L.append(f" -1{n:10d}" + "".join(f"{v:12.5E}" for v in vals[n]))
        L.append(" -3")
    (tmp_path / "disk.frd").write_text("\n".join(L) + "\n", encoding="utf-8")
    D = ["", " stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time  0.1000000E+01", ""]
    for eid, _, _ in mesh["elems"]:
        for m in range(9):
            D.append(f"{eid:10d}{10 + m:5d}" + "".join(f" {v:13.6E}" for v in s_ip(eid, m)))
    D.append("")
    (tmp_path / "disk.dat").write_text("\n".join(D) + "\n", encoding="utf-8")


def test_yield_scan_frd_dat_FIXTURE(T2, tmp_path):
    """текучесть диска по итогам disk.py (turb_v2_ccx.yield_scan; предложение 7 внешнего ревью): узловое σ_Мизес/σ0,2(T) (T —
    NDTEMP) и, колонкой, по точкам интегрирования (T — по функциям формы); решает осреднённый пик (правило YIELD_RULE, как post3d).
    FIXTURE: всё сечение 100 МПа при 20 °C, один узел обода — σr = σθ = 700 МПа при 452 °C (узловое отношение 700 / σ0,2(452) ≈ 1,14 —
    колонка); шар у обода (1,5·t/48 ≈ 0,9 мм) меньше элемента сетки 4×2 — берётся ближайший элемент, его среднее узловых значений
    (700 + 7·100) / 8 = 175 МПа при 452 °C и решает (одиночный узел осреднением гасится). Точка 14 (центр) элемента 1 — 500 МПа при
    20 °C (500 / 689). Расчёта CalculiX нет"""
    import turb_v2_ccx as TC
    dk = dict(r=np.linspace(0.0, 0.2, 61), h_eff=np.linspace(0.06, 0.03, 61), T=np.full(61, 20.0), p_rim_MPa=50.0)
    case = TC.disk_case(dk, 10000.0, "FIXTURE", (4, 2))
    mesh = TC.DK.build_mesh(TC.DK.Profile(case["profile"], case["profile_interp"]), 4, 2)
    hot = mesh["nid"](2 * mesh["NR"], mesh["nz"])                   # обод, средняя плоскость: не в элементе 1
    S = {n: [1e8, 0.0, 1e8, 0.0, 0.0, 0.0] for n in mesh["nodes"]}
    S[hot] = [7e8, 0.0, 7e8, 0.0, 0.0, 0.0]
    Tn = {n: (452.0 if n == hot else 20.0) for n in mesh["nodes"]}
    _frd_dat_FIXTURE(tmp_path, mesh, S, Tn, lambda eid, m: (5e8 if (eid, m) == (1, 4) else 1e8, 0.0, 1e8 if (eid, m) != (1, 4) else 5e8,
                                                           0.0, 0.0, 0.0))
    mat = TC.DK.load_material("in713c")
    ys452 = float(TC.ys_MPa(mat, 452.0))
    y = TC.yield_scan(case, str(tmp_path))
    assert y["node"] == pytest.approx(700.0 / ys452, rel=1e-5) and y["node"] > TC.YIELD_RATIO_MAX
    assert y["node_at"]["T_C"] == pytest.approx(452.0) and y["node_at"]["r_mm"] == pytest.approx(200.0)
    assert y["node_at"]["vm_MPa"] == pytest.approx(700.0, rel=1e-5) and y["n_nodes"] == len(mesh["nodes"])
    assert y["ratio"] == pytest.approx(175.0 / ys452, rel=1e-5) and y["ratio_at"]["by"] == "осреднённый пик"
    assert y["ratio_at"]["r_mm"] == pytest.approx(200.0) and y["ratio_at"]["n_elems"] == 1 and y["ratio_at"]["vm_MPa"] == pytest.approx(175.0)
    assert y["ratio_at"]["R_mm"] == pytest.approx(TC.YIELD_AVG_H * 30.0 / TC.MESH_REF[1], rel=1e-6)      # t(0,2 м) = 30 мм
    assert y["peak_avg"] == pytest.approx(y["ratio"]) and [x["k"] for x in y["sens"]] == list(TC.YIELD_AVG_SENS)
    assert y["ip"] == pytest.approx(500.0 / 689.0, rel=1e-5) and y["ip_at"]["T_C"] == pytest.approx(20.0)
    assert "оценка" in y["basis"] and y["rule"] == TC.YIELD_RULE
    assert y["axis"] is None                                         # толще у оси: особой точки нет
    (tmp_path / "disk.dat").unlink()                                 # нет .dat — точки интегрирования не считаются, узлы — да
    y2 = TC.yield_scan(case, str(tmp_path))
    assert y2["ip"] is None and y2["node"] == pytest.approx(y["node"]) and y2["ratio"] == pytest.approx(y["ratio"])


def _frd_field_FIXTURE(path, mesh, vm_of, T_C):
    """выдуманный disk.frd (FIXTURE): σr = σ_Мизес(r, z) из vm_of (Па), остальные компоненты 0; температура узлов T_C"""
    L = []
    for name, vals in (("STRESS", {n: [vm_of(*mesh["nodes"][n][:2]), 0.0, 0.0, 0.0, 0.0, 0.0] for n in mesh["nodes"]}),
                       ("NDTEMP", {n: [T_C] for n in mesh["nodes"]})):
        L.append(f" -4  {name:<8s}    6    1")
        for n in sorted(vals):
            L.append(f" -1{n:10d}" + "".join(f"{v:12.5E}" for v in vals[n]))
        L.append(" -3")
    os.makedirs(path, exist_ok=True)
    open(os.path.join(path, "disk.frd"), "w", encoding="utf-8").write("\n".join(L) + "\n")


def test_yield_scan_axis_notch_FIXTURE(T2, tmp_path):
    """особая точка у оси (вторая поправка 10.12.2026): у дисков полного профиля 1008 и 1020 толщина растёт от оси, грань у оси —
    коническая лунка; поле там сосредоточено вдоль грани: на грани σ/σ0,2 спадает на миллиметрах от вершины, под гранью — на долях
    миллиметра (так в CalculiX у 1008, диск 1). FIXTURE: профиль 45 → 90 мм к r = 60 мм, σ/σ0,2 = 0,4 + 1,2·(ρ/1 мм)^−0,35·
    exp(−s/0,4 мм) (ρ — до ближней вершины, не меньше четверти шага узлов у оси; s — глубина под гранью), 450 °C, сетка 160×48.
    Узел у вершины и узел на границе зоны 0,1·t(0) (прежнее правило) — выше 1, прежнее правило меняет вердикт с радиусом зоны
    (zone_sweep), на грани выше 1 дальше зоны; решает осреднённый пик (ниже 1) — наибольшее по узлам среднее по шару, сверено
    перебором; мутации «решает узел» и «решает узел вне зоны» роняют тест. Тот же диск с широким горячим местом вне оси (1,1·σ0,2
    по всей толщине у r = 107 мм) — решает оно, осреднение его не гасит. Диск толще у оси (простой профиль, 545) — особой точки нет"""
    import turb_v2_ccx as TC
    r = np.linspace(0.0, 0.17, 61)
    t = np.where(r < 0.06, 0.045 + 0.045 * np.sin(0.5 * np.pi * r / 0.06), 0.09 - 0.06 * (r - 0.06) / 0.11)
    dk = dict(r=r, h_eff=t, T=np.full(61, 450.0), p_rim_MPa=50.0)
    mat = TC.DK.load_material("in713c")
    ys = float(TC.ys_MPa(mat, 450.0))
    nr, nz = 160, 48
    case = TC.disk_case(dk, 10000.0, "FIXTURE", (nr, nz))
    prof = TC.DK.Profile(case["profile"], case["profile_interp"])
    mesh = TC.DK.build_mesh(prof, nr, nz)
    t0 = prof.at(0.0)[0]
    h4 = 0.25 * t0 / (2 * nz)

    def face_of(rr, zz):                                               # поле у лунки: вдоль грани — миллиметры, под гранью — доли
        tt, zc, _ = prof.at(rr)
        rho = max(min(math.hypot(rr, zz - 0.5 * t0), math.hypot(rr, zz + 0.5 * t0)), h4)
        return ys * 1e6 * (0.4 + 1.2 * (rho / 1e-3) ** -0.35 * math.exp(-(0.5 * tt - abs(zz - zc)) / 4e-4))
    _frd_field_FIXTURE(str(tmp_path / "face"), mesh, face_of, 450.0)
    y = TC.yield_scan(case, str(tmp_path / "face"))
    ax = y["axis"]
    assert ax is not None and ax["slope_dt_dr"] > 0 and ax["t0_mm"] == pytest.approx(45.0) and ax["R_mm"] == pytest.approx(4.5)
    assert {f["face"] for f in ax["faces"]} == {"+z", "-z"}
    assert y["ratio_at"]["by"] == "осреднённый пик" and y["ratio"] < TC.YIELD_RATIO_MAX < ax["node_outside"] < y["node"]
    assert y["ratio"] != pytest.approx(ax["node_outside"], rel=0.05) and y["ratio"] != pytest.approx(y["node"], rel=0.05)   # мутации
    assert all(f["face_over_1_mm"] > TC.AXIS_ZONE_T * 45.0 for f in ax["faces"])      # на грани выше 1 и за границей прежней зоны
    sw = [z["node_outside"] for z in ax["zone_sweep"]]
    assert [z["zone_t"] for z in ax["zone_sweep"]] == list(TC.AXIS_ZONE_SWEEP) and sw == sorted(sw, reverse=True)
    assert sw[TC.AXIS_ZONE_SWEEP.index(TC.AXIS_ZONE_T)] == ax["node_outside"] > 1 > sw[-1]   # прежнее правило: вердикт от радиуса зоны
    assert y["peak_avg"] <= y["ratio"] and y["sens"][0]["ratio"] >= y["ratio"] >= y["sens"][1]["ratio"]
    # перебор: среднее по шару R(r) = 1,5·t(r)/48 у каждого узла до 20 мм от вершин — тот же максимум и то же место
    pos = {n: i for i, n in enumerate(sorted(mesh["nodes"]))}
    el = [(e, c, k) for e, c, k in mesh["elems"]]
    cen, vol = TC._elem_rings(mesh, el)
    vm = {n: face_of(*mesh["nodes"][n][:2]) / 1e6 for n in mesh["nodes"]}
    vme = np.array([np.mean([vm[c] for c in conn]) for _, conn, _ in el])
    best = (-1.0, None)
    for n in sorted(mesh["nodes"]):
        rr, zz = mesh["nodes"][n][:2]
        if min(math.hypot(rr, zz - 0.5 * t0), math.hypot(rr, zz + 0.5 * t0)) > 0.02:
            continue
        d = np.hypot(cen[:, 0] - rr, cen[:, 1] - zz)
        sel = d <= TC.YIELD_AVG_H * prof.at(rr)[0] / TC.MESH_REF[1]
        if not sel.any():
            sel = d <= d.min() + 1e-12
        a = float(np.sum(vme[sel] * vol[sel]) / np.sum(vol[sel])) / ys
        best = max(best, (a, (rr * 1e3, zz * 1e3)))
    assert y["ratio"] == pytest.approx(best[0], rel=1e-5)                                # disk.frd — 6 значащих цифр
    assert math.hypot(y["ratio_at"]["r_mm"] - best[1][0], abs(y["ratio_at"]["z_mm"]) - abs(best[1][1])) <= y["ratio_at"]["R_mm"]  # в том же
    # шаре: соседние узлы с тем же набором элементов дают то же среднее (грани симметричны)
    assert len(pos) == y["n_nodes"]

    def hot_of(rr, zz):                                                # широкое горячее место вне оси: r = 107 мм, 1,1·σ0,2
        return max(face_of(rr, zz), 1.1 * ys * 1e6 * math.exp(-((rr - 0.107) / 0.006) ** 2))
    _frd_field_FIXTURE(str(tmp_path / "hot"), mesh, hot_of, 450.0)
    y = TC.yield_scan(case, str(tmp_path / "hot"))
    assert y["ratio_at"]["by"] == "осреднённый пик" and y["ratio"] == pytest.approx(1.1, rel=0.05) and y["ratio"] > TC.YIELD_RATIO_MAX   # шар ≈ 2 мм: −3 %
    assert y["ratio_at"]["r_mm"] == pytest.approx(107.0, abs=2.0)
    dk2 = dict(dk, h_eff=0.09 - 0.06 * r / 0.17)                        # толще у оси (как простой профиль 545) — точки нет
    assert TC.axis_notch(TC.DK.Profile(TC.disk_case(dk2, 1e4, "FIXTURE", (80, 12))["profile"], "pchip")) is None
    lin = TC.DK.Profile(dict(r=[0.0, 0.05, 0.1], t=[0.04, 0.06, 0.03]), "linear")
    assert TC.axis_notch(lin)["slope_dt_dr"] == pytest.approx(0.4)    # linear — наклон первого отрезка
    assert TC.axis_notch(TC.DK.Profile(dict(r=[0.01, 0.05, 0.1], t=[0.04, 0.06, 0.03]), "linear")) is None   # с отверстием — не ось


def test_verdict_disk_yield_FIXTURE(T2, monkeypatch, tmp_path):
    """вердикт диска с текучестью (предложение 7 внешнего ревью, 10.12): σ_Мизес/σ0,2(T) по узлам ≤ YIELD_RATIO_MAX (1,0 — как 3D L3)
    по всем трём полям огибающей; решает наибольшее (поле hx05 — 1,2: отказ «текучесть», и по типовой кривой тоже); ресурс и
    разрушение в порядке. Предел подменён на 1,3 — проходит (мутация «проверки нет» роняет тест); текучесть не оценена (сбой
    yield_scan) — без вердикта (None). Пометка yield_note «условно» при проходе: узел выше 1 и (замечание проверки 10.12) осреднённый
    пик при R/2 или 2R выше 1 — наибольший по полям, при отказе пометки нет. Тепловой расчёт, ccx и разбор .frd подменены (FIXTURE)"""
    import types
    import turb_v2_ccx as TC
    yr = {"central": 0.6, "rimhi": 0.9, "hx05": 1.2}

    def tg_of(path):
        return [t for t in TC.ENV_TAGS if f"{os.sep}{t}{os.sep}" in path + os.sep][0]

    fake = types.SimpleNamespace(envelope_members=lambda bc: {"rimhi": {}, "hx05": {}},
                                 solve=lambda case, bc, workdir=None, keep=False: dict(
                                     quality=dict(passed=True), flags=[], summary=dict(T_rim_mid_C=600.0, T_hub_mid_C=450.0, T_max_C=610.0)),
                                 apply_field=lambda case, th, label: case)
    monkeypatch.setattr(TC, "_dt", lambda: fake)
    monkeypatch.setattr(TC, "WORK", str(tmp_path))
    monkeypatch.setattr(TC, "disk_case", lambda dk, rpm, tag, mesh: dict(name=tag, mesh=dict(nr=mesh[0], nz=mesh[1])))
    monkeypatch.setattr(TC.DK, "run_case", lambda case, workdir=None, keep=False: dict(
        creep=dict(local_min_h=1.0e6), burst=dict(margin=1.6), quality=dict(passed=True)))
    nd = {"central": 0.6, "rimhi": 0.9, "hx05": 1.2}                 # узел по всему сечению (колонка)
    sn = {"central": (0.7, 0.5), "rimhi": (0.95, 0.7), "hx05": (0.98, 0.7)}   # осреднённый пик при R/2 и 2R (колонка)
    monkeypatch.setattr(TC, "yield_scan", lambda case, wd: dict(ratio=yr[tg_of(wd)], ratio_at=dict(r_mm=0.0, T_C=452.0, by="узел"),
                                                                node=nd[tg_of(wd)], node_at=None, ip=0.8, ip_at=None, axis=None,
                                                                sens=[dict(k=k, ratio=q) for k, q in zip(TC.YIELD_AVG_SENS,
                                                                                                         sn[tg_of(wd)])]))
    dk = dict(inserted=True, r=np.array([0.0, 0.2]), p_rim_MPa=100.0, T_rim_C=700.0, life=1.0e5)
    st = dict(stage=2, cooled=True, T_metal_C=850.0, x_rot=0.02, p03=5.0e5, Dm=0.6)
    P = dict(n=12000.0, W_air=20.0, T3=700.0)
    v = TC.verdict_disk("FIXTURE", dk, st, P)
    assert TC.YIELD_RATIO_MAX == 1.0
    assert v["passed"] is False and v["passed_typical"] is False and v["why"] == "текучесть"
    assert v["yield_ratio"] == pytest.approx(1.2) and v["yield_governed_by"] == "hx05" and v["yield_ratio_ip"] == pytest.approx(0.8)
    assert v["members"]["central"]["yield_ratio"] == pytest.approx(0.6) and v["life_curve_h"] == pytest.approx(1.0e6 / T2.life_factor())
    rec = TC._verdict_record("FIXTURE", "full", dict(feasible=True, f=90.0, meta=dict(cool="K", nst=3)), [v], (320, 48), (80, 12))
    assert rec["passed"] is False and rec["ccx_yield_ratio_max"] == pytest.approx(1.2) and rec["why"] == "диск 2: текучесть"
    assert rec["ccx_yield_ratio_node_max"] == pytest.approx(1.2) and v["yield_ratio_node"] == pytest.approx(1.2) and v["yield_note"] is None
    yr["hx05"], nd["hx05"] = 0.95, 1.8                              # узел у особой точки 1,8, решающее 0,95: проходит, пометка «условно»
    v = TC.verdict_disk("FIXTURE", dk, st, P)
    assert v["passed"] is True and v["yield_ratio"] == pytest.approx(0.95) and v["yield_ratio_node"] == pytest.approx(1.8)
    assert "условно" in v["yield_note"] and "1.800" in v["yield_note"] and v["yield_rule"] == TC.YIELD_RULE
    assert "R/2" not in v["yield_note"] and "2R" not in v["yield_note"]           # при R/2 и 2R не выше 1 — только узел
    nd["hx05"], sn["hx05"], sn["central"] = 0.99, (1.073, 0.74), (1.02, 0.5)       # узел в норме, при R/2 выше 1 (как 1008, 640×96)
    v = TC.verdict_disk("FIXTURE", dk, st, P)
    assert v["passed"] is True and v["yield_sens"] == [dict(k=0.5, ratio=pytest.approx(1.073)), dict(k=2.0, ratio=pytest.approx(0.74))]
    assert "R/2 1.073" in v["yield_note"] and "условно" in v["yield_note"] and "в узле" not in v["yield_note"]
    rec = TC._verdict_record("FIXTURE", "full", dict(feasible=True, f=90.0, meta=dict(cool="K", nst=3)), [v], (320, 48), (80, 12))
    assert rec["passed"] is True and rec["ccx_yield_sens_max"] == {"0.5": pytest.approx(1.073), "2.0": pytest.approx(0.74)}
    nd["hx05"], sn["hx05"] = 1.8, (0.99, 1.01)                     # узел и 2R выше 1 — обе пометки
    v = TC.verdict_disk("FIXTURE", dk, st, P)
    assert v["passed"] is True and "1.800" in v["yield_note"] and "2R 1.010" in v["yield_note"] and "R/2 1.020" in v["yield_note"]
    yr["hx05"] = 1.2                                                # отказ по текучести — пометки «условно» нет
    v = TC.verdict_disk("FIXTURE", dk, st, P)
    assert v["passed"] is False and v["why"] == "текучесть" and v["yield_note"] is None
    sn.update(central=(0.7, 0.5), hx05=(0.98, 0.7))
    yr["hx05"], nd["hx05"] = 1.2, 1.2
    monkeypatch.setattr(TC, "YIELD_RATIO_MAX", 1.3)
    assert TC.verdict_disk("FIXTURE", dk, st, P)["passed"] is True
    monkeypatch.setattr(TC, "YIELD_RATIO_MAX", 1.0)
    yr["hx05"] = 1.0
    assert TC.verdict_disk("FIXTURE", dk, st, P)["passed"] is True        # ровно предел — проходит (≤, как post3d)

    def boom(case, wd):
        raise RuntimeError("FIXTURE: нет disk.frd")
    monkeypatch.setattr(TC, "yield_scan", boom)
    v = TC.verdict_disk("FIXTURE", dk, st, P)
    assert v["passed"] is None and "FIXTURE" in v["members"]["central"]["error"]


def test_verdict_brief_keeps_yield_note_FIXTURE(T2, monkeypatch, tmp_path):
    """замечание проверки 10.12: пометка «условно» (yield_note диска; колонки yield_ratio_node, yield_sens и наибольшие по записи)
    доходит до записи элиты — verdict_brief, элиты части (elite_records: ccx_verdict и ccx_ref) и файл элит verdict-merge
    --out-elites; у записи yield_note — пометки дисков с номером ступени. Пометка не решает: passed и feasible те же. Мутация
    «пометку не переносить» (как до 10.12) — тест падает: условный проход (как 1008, R/2 выше 1) выглядел бы обычным. Диски и строки
    вердикта — FIXTURE"""
    import evo_turb_v2 as E
    import turb_v2_ccx as TC
    note = ("осреднённый пик при R/2 1.073 > 1 при решающем 0.950: проход по текучести держится на радиусе шара (оценка; у L3 на "
            "сетке 640×96 шар был бы R/2) — условно, не решает (FIXTURE)")
    sens = [dict(k=0.5, ratio=1.073), dict(k=2.0, ratio=0.74)]
    disks = [dict(stage=1, cooled=True, inserted=True, life_curve_h=1.0e6, life_h=2.0e6, burst=1.6, yield_ratio=0.7,
                  yield_ratio_node=0.8, yield_sens=[dict(k=0.5, ratio=0.75), dict(k=2.0, ratio=0.6)], yield_note=None,
                  passed=True, passed_typical=True, why=None),
             dict(stage=2, cooled=True, inserted=True, life_curve_h=5.0e5, life_h=1.0e6, burst=1.5, yield_ratio=0.95,
                  yield_ratio_node=0.99, yield_sens=sens, yield_note=note, passed=True, passed_typical=True, why=None)]
    r = dict(feasible=True, f=90.0, meta=dict(cool="K", nst=2, why=None))
    v = TC._verdict_record("turb2-0000", "simple", r, disks, TC.MESH_REF, TC.TH_MESH)
    plain = TC._verdict_record("turb2-0003", "simple", r, [dict(d, yield_note=None) for d in disks], TC.MESH_REF, TC.TH_MESH)
    b = E.verdict_brief(dict(v, check="main"))
    assert v["passed"] is True and b["passed"] is True and b["passed_disks"] is True
    assert b["yield_note"] == "диск 2: " + note and b["disks"][0]["yield_note"] is None and b["disks"][1]["yield_note"] == note
    assert b["yield_ratio_max"] == pytest.approx(0.95) and b["yield_ratio_node_max"] == pytest.approx(0.99)
    assert b["yield_sens_max"] == {"0.5": pytest.approx(1.073), "2.0": pytest.approx(0.74)}
    assert b["disks"][1]["yield_ratio_node"] == pytest.approx(0.99) and b["disks"][1]["yield_sens"] == sens
    bp = E.verdict_brief(dict(plain, check="main"))
    assert bp["passed"] is True and bp["yield_note"] is None and all(d["yield_note"] is None for d in bp["disks"])
    # элиты части (part --ccx → elite_records): ccx_verdict и ccx_ref
    A, feasK = _ccx_archive_FIXTURE(n_k=2, n_u=0)
    monkeypatch.setattr(E, "evaluate", lambda comp, g, want_geom=False: dict(f=90.0, d=[3.0, 60.0, 400.0, 2.0, 10.0], feasible=True,
                                                                            meta=dict(cool="K", nst=2, why=None)))
    c0, c1 = feasK
    rows = [dict(v, cell=c0, check="main"), dict(v, cell=c0, check="ref", mesh=[640, 96]), dict(plain, cell=c1, check="main")]
    recs = E.elite_records("turb2", A, [(c, False) for c in feasK], rows)
    assert [x["feasible"] for x in recs] == [True, True]
    for key in ("ccx_verdict", "ccx_ref"):
        assert recs[0][key]["yield_note"] == "диск 2: " + note and recs[0][key]["disks"][1]["yield_note"] == note
    assert recs[1]["ccx_verdict"]["yield_note"] is None
    # файл элит verdict-merge --out-elites (вердикт после слияния частей) — через JSON части
    el = tmp_path / "cand-FIXTURE.json"
    el.write_text(json.dumps(dict(elites=[dict(id=f"turb2-{i:04d}", cls="K", rank_in_class=i, meta=dict(cool="K")) for i in range(2)])),
                  encoding="utf-8")
    vrows = [dict(v, tag="turb2-0000", cls="K", rank_in_class=0), dict(plain, tag="turb2-0001", cls="K", rank_in_class=1)]
    os.makedirs(tmp_path / "parts")
    (tmp_path / "parts" / "verdict_cand-FIXTURE_p000.json").write_text(json.dumps(dict(
        source=el.name, part=0, n_parts=1, rows=vrows, source_sha256=hashlib.sha256(el.read_bytes()).hexdigest(),
        mesh=list(TC.MESH_REF), th_mesh=list(TC.TH_MESH), code_hash=E.code_hash()), ensure_ascii=False), encoding="utf-8")
    res = TC.verdict_merge([str(tmp_path / "parts")], 1, str(el), k=2, out_elites=str(tmp_path / "out-FIXTURE.json"))
    out = {e["id"]: e for e in json.load(open(tmp_path / "out-FIXTURE.json", encoding="utf-8"))["elites"]}
    assert res["chosen"] == ["turb2-0000", "turb2-0001"] and out["turb2-0000"]["feasible"] is True
    assert out["turb2-0000"]["ccx_verdict"]["yield_note"] == "диск 2: " + note
    assert out["turb2-0000"]["ccx_verdict"]["disks"][1]["yield_note"] == note
    assert out["turb2-0000"]["ccx_verdict"]["yield_sens_max"] == {"0.5": pytest.approx(1.073), "2.0": pytest.approx(0.74)}
    assert out["turb2-0001"]["ccx_verdict"]["yield_note"] is None and out["turb2-0001"]["ccx_verdict"]["passed"] is True


def test_ccx_select_main_mesh_gate_and_crash(T2):
    """основная сетка 320×48: ворота расчёта (без кода снятия) — без вердикта, не повторяются, следующая элита ниши; процесс ccx
    снят (код < 0) — повтор один раз, повтор прошёл — элита выбрана (FIXTURE-архив и подменённый вердикт)"""
    import evo_turb_v2 as E
    A, feasK = _ccx_archive_FIXTURE(n_k=4, n_u=0)
    o = E.class_order(A, feasK, 1)
    for mode in ("gate_main", "crash_main_once"):
        calls, meshes, n_main = [], [], {}

        def verdict(items, workers=1, mesh=(320, 48)):
            calls.append([t for _, t, _ in items])
            meshes.append(tuple(mesh)[0])
            assert len(calls) < 20
            out = []
            for _, t, _ in items:
                bad = False
                if tuple(mesh) == (320, 48) and t == _tag(o[0]):
                    n_main[t] = n_main.get(t, 0) + 1
                    bad = mode == "gate_main" or n_main[t] == 1
                err = "ворота FIXTURE" if mode == "gate_main" else "ccx завершился с ошибкой (код -9); журнал: FIXTURE"
                out.append(dict(tag=t, passed=None if bad else True, passed_disks=None if bad else True, feasible_fast=True,
                                why="диск 1: ворота расчёта не пройдены или сбой" if bad else None,
                                disks=[dict(stage=1, members=dict(central=dict(error=err, gate=False) if bad else dict(seconds=2.0)))]))
            return out
        sel, rows, summ = E.ccx_select("turb2", A, k=1, workers=1, verdict=verdict, ref_k=0)
        K = summ["by_class"]["K"]
        picked = [c for c, near in sel if not near]
        if mode == "gate_main":
            assert picked == [o[1]] and calls == [[_tag(o[0])], [_tag(o[1])]] and meshes == [320, 320]
            assert K["retried"] == 0 and K["no_verdict"] == 1 and K["passed"] == 1
            assert not any(r.get("retried") for r in rows)
        else:
            assert picked == [o[0]] and calls == [[_tag(o[0])]] * 2 and meshes == [320, 320]
            assert K["retried"] == 1 and K["no_verdict"] == 0 and [r.get("retried", False) for r in rows] == [True, False]


def test_seeds_check_machine_crash_is_not_removal(T2, tmp_path, monkeypatch):
    """seeds-check: расчёт 640×96, снятый сигналом (нехватка памяти, код < 0), — один повтор; снят и после него — --write не
    меняет файл (04.12: три ccx 640×96 сняты ядром по памяти, и затравки убирались как не прошедшие); настоящий отказ
    (passed False) по-прежнему убирает затравку (FIXTURE: подменённый _check_job, затравки — из файла)"""
    import evo_turb_v2 as E
    import turb_v2_ccx as TC
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    sl = {}
    for s in d["seeds"]:
        sl.setdefault((s["cool"], s["nst"]), s)
    seeds = list(sl.values())[:2]
    for s in seeds:
        s.pop("ccx_check", None)
        s["ccx_verdict"] = dict(life_curve_min_h=1e6, disks=[dict(stage=1, life_curve_h=1e6)])
    path = tmp_path / "seeds_FIXTURE.json"
    raw = json.dumps(dict(seeds=seeds), ensure_ascii=False)
    path.write_text(raw, encoding="utf-8")
    victim = seeds[0]["id"]
    for mode in ("crash_twice", "crash_once", "fail"):
        n = {}

        def job(j):
            kind, tag = j[0], j[1]
            if kind == "frame":
                return dict(kind=kind, tag=tag, stage=1, life_curve_h=1e7, passed=True, crashed=False)
            n[tag] = n.get(tag, 0) + 1
            if tag.startswith(victim + "_"):
                if mode == "fail":
                    return dict(kind=kind, tag=tag, stage=1, life_curve_h=1e3, passed=False, why="ресурс", crashed=False)
                if mode == "crash_twice" or n[tag] == 1:
                    return dict(kind=kind, tag=tag, stage=1, life_curve_h=None, passed=None, crashed=True,
                                errors=["ccx завершился с ошибкой (код -9); журнал: FIXTURE"])
            return dict(kind=kind, tag=tag, stage=1, life_curve_h=1e6, passed=True, crashed=False)
        monkeypatch.setattr(TC, "_check_job", job)
        path.write_text(raw, encoding="utf-8")
        if mode == "crash_twice":
            with pytest.raises(RuntimeError, match="снят сигналом"):
                TC.seeds_check(str(path), workers=1, write=True)
            assert path.read_text(encoding="utf-8") == raw
            assert n[f"{victim}_fine_d1"] == 2
            continue
        TC.seeds_check(str(path), workers=1, write=True)
        out = json.load(open(path, encoding="utf-8"))
        if mode == "crash_once":
            assert n[f"{victim}_fine_d1"] == 2 and out["removed_by_fine_mesh"] == [] and len(out["seeds"]) == 2
            assert out["ccx_check"]["fine_checked"] == 2 and out["ccx_check"]["fine_passed"] == 2
        else:
            assert n[f"{victim}_fine_d1"] == 1 and out["removed_by_fine_mesh"] == [victim] and len(out["seeds"]) == 1
    assert TC._killed("ccx (тепло) завершился с ошибкой (код -9); журнал: x") and not TC._killed("ccx завершился с ошибкой (код 2)")
