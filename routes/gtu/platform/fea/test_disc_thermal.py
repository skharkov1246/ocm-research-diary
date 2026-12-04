#!/usr/bin/env python3
"""Проверки disc_thermal.py: аналитика (Бессель, двумерный ряд, Кирхгоф, RK4 марша воздуха, конечные разности ребра обода), ручной
расчёт полосы воздуха и ребра обода, баланс тепла и пределы на реальном диске пробы v3.1, раздельные стороны ротора с охлаждением
лопаток, перенос поля в вход disk.py (обёртка write_inp), свойства воздуха против Cantera, граничные условия по варианту, API для
funnel_l2 (ensure_field, computed_case), колонки run_disc и огибающая, части (как funnel_l2.mine), make-jobs, merge, run; v1.2 -
источник воздуха (станции компрессора двумя способами, осевой блок - оценка), давление у полости по ходу вперёд и назад, проверка
давления отбора, вердикт «отбор не проходит по давлению», колонка «минимальная ×2», задание на 50 дисков силовой турбины; v1.3 -
решение 04.12.2026 (второе окно): воздух по умолчанию за компрессором, диск СТ сплошной (d14), вердикт по «минимальной ×2» (d13
закрыт), команда verdict и её файл disc_thermal_verdict_0412.json (второй способ, повтор команды).
Выдуманные входы помечены FIXTURE (не конструкция, не данные трека).

    python3 -m pytest -q test_disc_thermal.py        (~1 мин, ccx в один поток)
"""
import copy
import json
import math
import os
import sys
import tempfile
import types

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import disc_thermal as DT          # noqa: E402
import disk as DK                  # noqa: E402

HAVE_CCX = DK.shutil.which("ccx") is not None
need_ccx = pytest.mark.skipif(not HAVE_CCX, reason="нет ccx")
FULL_CASES = os.path.join(DT.FUNNEL, "aws", "l2_v31", "l2_cases_KV-3_m3900_v31.json")


def _probe():
    doc = json.load(open(DT.PROBE_CASES, encoding="utf-8"))
    V = DT._variants_l1(DT.PROBE_TOP50)
    return {x["item"]["id"]: x for x in DT.axial_items(doc)}, V


# --------------------------------------------------------------------------- аналитика


@need_ccx
def test_selfcheck_analytic_within_1pct():
    r = DT.selfcheck()
    for k, v in r.items():
        if isinstance(v, dict):
            err = v.get("max_err_rel", v.get("rel_err"))
            assert v["ok"] and err <= 0.01, (k, v)
    assert {"bessel_solid", "bessel_bore", "bessel_robin_rim", "series_2d_thick", "kirchhoff_kT", "air_band_ode",
            "rim_fin_fd"} <= set(r)
    assert r["all_ok"]


def test_free_disc_nu_matches_reynolds_analogy_excerpt():
    # 0,0197·2,6^0,2·0,71^0,6 = 0,0194; выдержка поиска (Univ. of Naples): Nu ≈ 0,0193·Re^0,8
    Re = 1e6
    c = DT.nu_rotor(Re, 0.71) / Re ** 0.8
    assert abs(c / 0.0193 - 1) < 0.01
    assert DT.nu_rotor(1e5, 0.71) == pytest.approx(0.326 * 1e5 ** 0.5)       # ламинарно ниже перехода


def test_core_swirl_law_limits():
    assert DT.core_swirl(0.0, 1.0) == pytest.approx(2 * 0.63 ** (5 / 7) - 1, rel=1e-12)      # 0,437 без расхода
    assert abs(DT.core_swirl(0.0, 0.7) - 0.426) < 0.02                                        # Batchelor-ядро ~0,426
    assert DT.core_swirl(0.3, 1.0) == 0.0                                                     # область источника
    ks = [DT.core_swirl(lam, 0.9) for lam in np.linspace(0, 0.3, 31)]
    assert all(a >= b for a, b in zip(ks, ks[1:]))                                           # расход тормозит ядро
    # конец области источника: λ_T·x^−2,6 = 0,267 - близко к подсосу свободного диска 0,219
    lam = 0.1
    xe = (lam / 0.267) ** (1 / 2.6)
    assert DT.core_swirl(lam, xe * 0.99) == 0.0 and DT.core_swirl(lam, xe * 1.05) > 0.0


def test_air_props_vs_cantera():
    ct = pytest.importorskip("cantera")
    g = ct.Solution("air.yaml")
    for T in (300.0, 500.0, 700.0, 900.0, 1100.0):
        g.TP = T, 5e5
        a = DT.air(T, 5e5)
        assert abs(a["cp"] / g.cp_mass - 1) < 0.005
        assert abs(a["mu"] / g.viscosity - 1) < 0.05
        assert abs(a["k"] / g.thermal_conductivity - 1) < 0.08
        assert abs(a["rho"] / g.density - 1) < 0.002


def test_conductivity_tables_monotone_and_sourced():
    for name, t in DT.K_TABLES.items():
        assert t["source"] and t["status"], name
        assert all(b > a for a, b in zip(t["T_C"], t["T_C"][1:])), name
        assert all(b > a for a, b in zip(t["k"], t["k"][1:])), name
        assert t["T_C"][-1] >= 900.0, f"{name}: таблица должна закрывать горячий обод (ccx за краем берёт крайнее значение)"
        # строки выше extrapolated_from_C - по заявленному правилу: наклон последнего участка данных (±0,05 Вт/(м·К))
        T, k, x0 = t["T_C"], t["k"], t["extrapolated_from_C"]
        i0 = T.index(x0)
        slope = (k[i0] - k[i0 - 1]) / (T[i0] - T[i0 - 1])
        for Tj, kj in zip(T[i0 + 1:], k[i0 + 1:]):
            assert abs(kj - (k[i0] + slope * (Tj - x0))) < 0.05, (name, Tj, kj)
    rows, meta = DT.conductivity_rows("FIXTURE_unknown_alloy")
    assert meta["flag"] and rows[0][1] == DT.K_TABLES["IN718"]["k"][0]


# --------------------------------------------------------------------------- воздух полосы и ребро обода - ручной расчёт


def test_march_air_band_by_hand():
    """FIXTURE: одна полоса у обода, закрутка ядра K ≈ 0,39 (малый расход), турбулентно; h, Δ (восстановление и закрутка), трение S
    и T0 на выходе - независимой записью формул (SOURCES nu_fd, poncet, recovery, cm_fd)"""
    b, r0, rm, r1 = 0.15, 0.135, 0.14, 0.145
    Om, p, T0C, m, TwC = 1200.0, 3e5, 350.0, 0.01, 450.0
    A = 2 * math.pi * rm * (r1 - r0)
    col = dict(c=0, r0=r0, rm=rm, r1=r1, A_bot=A, A_top=A)
    bands, g = DT.march_air(dict(m_face_kg_s=m, p_cav_Pa=p, T_cool_C=T0C), [col], {0: TwC}, Om, b)
    bd = bands[0]
    T0 = T0C + 273.15
    a = DT.air(T0, p)
    rho, mu, k, cp, Pr = a["rho"], a["mu"], a["k"], a["cp"], a["Pr"]
    lam = (m / (mu * b)) * (rho * Om * b * b / mu) ** -0.8
    K = 2.0 * (0.63 + 5.9 * (-lam * (rm / b) ** -2.6 / (2 * math.pi))) ** (5.0 / 7.0) - 1.0
    assert 0.3 < K < 0.45 and lam < 0.219
    Re_eff = (1.0 - K) * rho * Om * rm * rm / mu
    assert Re_eff > 2.5e5
    h = 0.0197 * 2.6 ** 0.2 * Pr ** 0.6 * Re_eff ** 0.8 * k / rm
    dlt = (Pr ** (1.0 / 3.0) * ((1.0 - K) * Om * rm) ** 2 - (K * Om * rm) ** 2) / (2.0 * cp)
    M = lambda r: 0.5 * 0.0729 * (rho * Om * r * r / mu) ** -0.2 * rho * Om * Om * r ** 5  # noqa: E731
    S = Om * (M(r1) - M(r0))
    T_inf = TwC + 273.15 - dlt + S / (h * A)
    T_out = T_inf + (T0 - T_inf) * math.exp(-h * A / (m * cp))
    assert bd["K"] == pytest.approx(K, rel=1e-9)
    assert bd["h"] == pytest.approx(h, rel=1e-9)
    assert bd["dlt"] == pytest.approx(dlt, rel=1e-9) and dlt > 0
    assert bd["S_W"] == pytest.approx(S, rel=1e-9) and S > 0
    assert bd["T0_out_C"] == pytest.approx(T_out - 273.15, abs=1e-9)
    assert g["lam_T"] == pytest.approx(lam, rel=1e-12) and g["windage_factor"] == 1.0
    # множитель трения и сторона (площадь своей грани)
    b2, _ = DT.march_air(dict(m_face_kg_s=m, p_cav_Pa=p, T_cool_C=T0C, cm_mult=0.5), [col], {0: TwC}, Om, b)
    assert b2[0]["S_W"] == pytest.approx(0.5 * S, rel=1e-12)
    col2 = dict(col, A_top=2 * A)
    b3, _ = DT.march_air(dict(m_face_kg_s=m, p_cav_Pa=p, T_cool_C=T0C), [col2], {0: TwC}, Om, b, side="F3")
    assert b3[0]["A"] == pytest.approx(2 * A)


def test_rim_fin_two_sided_exact():
    """FIXTURE: ребро с двумя сторонами (h1, T1), (h2, T2), основание T_b, конец T_p - точное решение
    θ(x) = [θ_p·sh(mx) + θ_b·sh(m(L − x))]/sh(mL), тепло в основание kφ·θ'(0) = kφ·m·(θ_p/sh(mL) − θ_b·cth(mL))"""
    krows = [(0.0, 18.0), (1000.0, 18.0)]
    bc = dict(T_platform_C=700.0, L_att_m=0.014, phi_att=0.35, t_att_m=0.025)
    sides = [(900.0, 360.0), (150.0, 430.0)]
    fin = DT.rim_fin(bc, sides, krows, 500.0)
    kf = 18.0 * 0.35
    hs = 900.0 + 150.0
    Tinf = (900.0 * 360.0 + 150.0 * 430.0) / hs
    mm = math.sqrt(hs / (kf * 0.025))
    mL = mm * 0.014
    for Tb in (420.0, 650.0):
        q = kf * mm * ((700.0 - Tinf) / math.sinh(mL) - (Tb - Tinf) / math.tanh(mL))
        assert fin["H"] * (fin["T_eq_C"] - Tb) == pytest.approx(q, rel=1e-10)
    assert Tinf < fin["T_eq_C"] < 700.0
    # одна полоса (словарь) = две одинаковые стороны; множитель h ребра; подмес газа; множитель k ребра
    one = DT.rim_fin(bc, dict(h=500.0, T_ref_C=400.0), krows, 500.0)
    two = DT.rim_fin(bc, [(500.0, 400.0), (500.0, 400.0)], krows, 500.0)
    assert one["H"] == pytest.approx(two["H"]) and one["T_eq_C"] == pytest.approx(two["T_eq_C"])
    half = DT.rim_fin(dict(bc, rim_side_h_mult=0.5), sides, krows, 500.0)
    ref = DT.rim_fin(bc, [(450.0, 360.0), (75.0, 430.0)], krows, 500.0)
    assert half["H"] == pytest.approx(ref["H"]) and half["T_eq_C"] == pytest.approx(ref["T_eq_C"]) and half["T_eq_C"] > fin["T_eq_C"]
    ing = DT.rim_fin(dict(bc, rim_side_ingress=0.5), sides, krows, 500.0)
    assert ing["T_ref_side_C"] == pytest.approx(Tinf + 0.5 * (700.0 - Tinf)) and ing["T_eq_C"] > fin["T_eq_C"]
    kx = DT.rim_fin(dict(bc, k_fin_mult=1.2), sides, krows, 500.0)
    assert kx["k_eff"] == pytest.approx(1.2 * kf)


def test_side_flows():
    assert DT.side_flows(dict(m_face_kg_s=0.1)) == (0.1, 0.1)
    assert DT.side_flows(dict(m_face_F1_kg_s=0.3, m_face_F3_kg_s=0.05, flow_mult=2.0)) == (0.6, 0.1)
    with pytest.raises(KeyError):
        DT.side_flows(dict(m_face_F1_kg_s=0.3))


# --------------------------------------------------------------------------- граничные условия по варианту

FIXTURE_V = dict(        # FIXTURE: выдуманный вариант уровня 1 (только поля, которые читают bc_from_variant и bleed_check)
    pi=10.0, G=20.0,
    concept=dict(cool="K", m_tw="литьё", mat_tw="CM247LC", cores=1, n_ax=0),
    strength=dict(comp=[dict(stage=1, T_in_C=15.0, T_out_C=185.0), dict(stage=2, T_in_C=185.0, T_out_C=340.0)]),
    meanline=dict(compressor=[dict(PRs=4.0, eta_p=0.85), dict(PRs=2.5, eta_p=0.86)],
                  turbine=dict(eta_p=0.9, stages=[dict(T01=1300.0, T03=1150.0, M1=0.35, M2=0.75, M2_hub=0.85),
                                                  dict(T01=1150.0, T03=1000.0, M1=0.35, M2=0.8, M2_hub=0.95)]),
                  power_turbine=dict(eta_p=0.9, stages=[dict(T01=980.0, T03=870.0, M1=0.4, M2=0.7, M2_hub=0.8),
                                                        dict(T01=870.0, T03=760.0, M1=0.42, M2=0.75, M2_hub=0.9)])),
    geometry=dict(turbine=dict(D=0.40), power_turbine=dict(Dm=0.46)))
# FIXTURE: тот же вариант с малой степенью повышения давления 1-й ступени (1,6 при том же pi = 10) - отбор за 1-й ступенью не
# проходит по давлению
FIXTURE_V_LOW = copy.deepcopy(FIXTURE_V)
FIXTURE_V_LOW["meanline"]["compressor"] = [dict(PRs=1.6, eta_p=0.85), dict(PRs=6.25, eta_p=0.86)]
FIXTURE_V_LOW["strength"]["comp"] = [dict(stage=1, T_in_C=15.0, T_out_C=60.0), dict(stage=2, T_in_C=60.0, T_out_C=340.0)]
# FIXTURE: осевой блок из 3 ступеней перед центробежной (как ОЦ): у блока своих данных нет - оценка
FIXTURE_V_OC = copy.deepcopy(FIXTURE_V)
FIXTURE_V_OC["concept"]["n_ax"] = 3
FIXTURE_V_OC["meanline"]["compressor"] = [dict(PRs=2.5, eta_p=0.86)]
FIXTURE_V_OC["strength"]["comp"] = [dict(stage=4, T_in_C=175.0, T_out_C=330.0)]
FIXTURE_CASE = dict(name="FIXTURE_disc", rpm=15000.0, T_blade_C=650.0, material=dict(alloy="IN718"),
                    profile=dict(r=[0.0, 0.07, 0.14], t=[0.05, 0.04, 0.027]), design=dict(T_rim_C=500.0, sigma_d_MPa=400.0))


def test_bc_from_variant_flows_by_cooling_class():
    pt = DT.bc_from_variant(FIXTURE_CASE, FIXTURE_V, "FIXTURE_r00:pt_disc", purge=True)
    assert pt["m_total_kg_s"] == pytest.approx(DT.PURGE_DEFAULT * 20.0) and "purge_default" in pt["flags"]
    assert pt["m_face_F1_kg_s"] == pytest.approx(pt["m_face_F3_kg_s"]) and not pt["cooled_rotor"]
    assert pt["phi_att"] == DT.PHI_FIRTREE and not pt["blisk"]                    # IN718 - вставные лопатки
    # силовая турбина и газогенератор - воздух за компрессором (решение 04.12.2026, второе окно, d14: d12 для дисков СТ отменено);
    # отбор за 1-й ступенью - только явным источником (чувствительность)
    assert pt["T_cool_C"] == 340.0 and pt["bleed_source"] == "exit" and pt["bleed_ok"] and pt["L_att_m"] == pytest.approx(0.03 * 0.46)
    assert DT.bc_from_variant(FIXTURE_CASE, FIXTURE_V, "FIXTURE_r00:pt_disc", purge=True, bleed="stage1")["T_cool_C"] == 185.0
    assert DT.BLEED_DEFAULT == dict(pt="exit", turb="exit") and DT.DISC_TYPE_DEFAULT["pt"] == "solid"
    # конец ребра обода - T лопатки уровня 1 (не допущение T обода design.T_rim_C)
    assert pt["T_platform_C"] == FIXTURE_CASE["T_blade_C"] != FIXTURE_CASE["design"]["T_rim_C"]
    assert pt["T_comp_stages_C"] == [185.0, 340.0]
    hp_case = dict(FIXTURE_CASE, material=dict(alloy="CM247LC"))
    hp = DT.bc_from_variant(hp_case, FIXTURE_V, "FIXTURE_r00:turb_disc", purge=True)
    # ротор с охлаждением лопаток (класс K): весь расход ротора по F1, по F3 - продувка PURGE_DEFAULT/2 (d10)
    assert hp["cooled_rotor"] and hp["blisk"] and hp["phi_att"] == 1.0 and "flow_asym" in hp["flags"]
    assert hp["bleed_source"] == "exit" and hp["T_cool_C"] == 340.0 and hp["bleed_ok"]
    assert hp["m_face_F1_kg_s"] == pytest.approx(0.055 * 20.0)
    assert hp["m_face_F3_kg_s"] == pytest.approx(0.5 * DT.PURGE_DEFAULT * 20.0)
    assert hp["m_total_kg_s"] == pytest.approx(hp["m_face_F1_kg_s"] + hp["m_face_F3_kg_s"])
    v_u = copy.deepcopy(FIXTURE_V)
    v_u["concept"]["cool"] = "U"
    hu = DT.bc_from_variant(hp_case, v_u, "FIXTURE_r00:turb_disc", purge=True)
    assert hu["m_total_kg_s"] == pytest.approx(DT.PURGE_DEFAULT * 20.0) and not hu["cooled_rotor"]
    nop = DT.bc_from_variant(hp_case, FIXTURE_V, "FIXTURE_r00:turb_disc", purge=False)
    assert nop["m_total_kg_s"] == pytest.approx(DT.LEAK_NOPURGE * 20.0) and nop["m_face_F1_kg_s"] == nop["m_face_F3_kg_s"]
    assert hp["p_cav_Pa"] > pt["p_cav_Pa"]                                         # газогенератор - до силовой турбины
    # огибающая d9: ёлочный замок - φ 0,5; блиск - h боковых граней ребра × 0,5
    assert DT.envelope_members(pt) == {"rimhi": dict(phi_att=DT.PHI_FIRTREE_HI), "hx05": dict(h_mult=DT.H_ENV)}
    assert DT.envelope_members(hp) == {"rimhi": dict(rim_side_h_mult=DT.RIM_SIDE_H_HI), "hx05": dict(h_mult=DT.H_ENV)}
    with pytest.raises(ValueError):
        DT.disc_kind("FIXTURE_r00:comp1")


def test_cavity_pressure_chain_closes_on_exhaust_for_all_l1_variants():
    V = DT._variants_l1(DT.PROBE_TOP50)
    prs = {k: DT.cavity_pressures(v) for k, v in V.items()}
    chk = [p.get("p_exit_check") for p in prs.values()]
    chk = [c for c in chk if c is not None]
    assert len(chk) == len(V)                       # и радиальные турбины газогенератора (ступени без T01/T03 - по ER)
    radial = [k for k, v in V.items() if v["meanline"]["turbine"].get("type") == "радиальная"]
    assert radial and all(prs[k]["hp_ratio_basis"].startswith("ER") for k in radial)
    # давление за силовой турбиной по цепочке ступеней против 1,02·p0 (gtu_cycle p_exh_ratio)
    assert 0.85 < min(chk) and max(chk) < 1.2, (min(chk), max(chk))


# --------------------------------------------------------------------------- реальный диск пробы v3.1


@need_ccx
def test_real_disc_heat_balance_and_physical_bounds():
    items, V = _probe()
    x = items["r01_j131:pt_disc"]
    case, v = x["item"]["case"], V[x["variant"]]
    bc = DT.bc_from_variant(case, v, x["item"]["id"], True)
    assert bc["T_platform_C"] == case["T_blade_C"]
    res = DT.solve(case, bc)
    q, s = res["quality"], res["summary"]
    assert q["passed"] and q["fe_balance"] < 1e-4 and q["air_balance"] < DT.AIR_BAL_LIMIT
    assert abs(s["Q_faces_W"] - s["Q_air_bands_W"]) / s["Q_faces_W"] < 0.01       # воздух забрал тепло граней
    assert bc["T_cool_C"] < s["T_min_C"] < s["T_max_C"] < bc["T_platform_C"]      # поле между воздухом и лопаткой
    assert s["T_rim_mid_C"] > s["T_hub_mid_C"]
    assert s["T_air_out_F1_C"] == pytest.approx(s["T_air_out_F3_C"], abs=1e-6)    # силовая турбина: стороны одинаковы
    # меньше продувки - горячее диск (d2)
    nop = DT.solve(case, DT.bc_from_variant(case, v, x["item"]["id"], False))
    assert nop["summary"]["T_mean_area_C"] > s["T_mean_area_C"]
    # пределы ребра обода (сетка 40×6): φ -> 0 - обод адиабатный, близко к воздуху у обода; φ большой - обод к T лопатки
    c40 = dict(case, mesh=dict(nr=40, nz=6))
    lo = DT.solve(c40, dict(bc, phi_att=1e-4))["summary"]
    hi = DT.solve(c40, dict(bc, phi_att=100.0))["summary"]
    assert abs(lo["T_rim_mid_C"] - lo["T_ref_rim_C"]) < 15.0 and lo["T_rim_mid_C"] < s["T_rim_mid_C"] - 50
    assert bc["T_platform_C"] - hi["T_rim_mid_C"] < 15.0


@need_ccx
def test_cooled_rotor_faces_are_solved_separately():
    """r01 turb (класс K): F1 несёт весь расход ротора - грань F1 и воздух у неё холоднее F3; обод горячее, чем при делении
    поровну (v1.0 - оптимистично), и холоднее, чем при 0,25 % G на обе грани (верхняя граница)"""
    items, V = _probe()
    x = items["r01_j131:turb_disc"]
    case, v = dict(x["item"]["case"], mesh=dict(nr=40, nz=6)), V[x["variant"]]
    bc = DT.bc_from_variant(case, v, x["item"]["id"], True)
    res = DT.solve(case, bc)
    s = res["summary"]
    assert res["quality"]["passed"]
    assert s["T_air_out_F3_C"] > s["T_air_out_F1_C"] + 20 and s["Q_face_F1_W"] > s["Q_face_F3_W"]
    # ребро обода охлаждается обеими сторонами: T_∞ боковых граней - среднее T_ref последних полос, взвешенное по h
    (h1, t1), (h3, t3) = ((res["air"][sd][-1]["h"], res["air"][sd][-1]["T_ref_C"]) for sd in ("F1", "F3"))
    assert res["rim"]["T_ref_side_C"] == pytest.approx((h1 * t1 + h3 * t3) / (h1 + h3), abs=1e-3)
    sym = 0.5 * bc["x_rot"] * bc["G_core"]
    s_sym = DT.solve(case, dict(bc, m_face_F1_kg_s=sym, m_face_F3_kg_s=sym))["summary"]
    s_low = DT.solve(case, dict(bc, m_face_F1_kg_s=bc["m_face_F3_kg_s"]))["summary"]
    assert s_sym["T_rim_mid_C"] < s["T_rim_mid_C"] < s_low["T_rim_mid_C"]


@need_ccx
def test_gate_includes_air_balance(monkeypatch):
    """ворота: замыкание по воздуху входит в quality.passed (предел AIR_BAL_LIMIT), не только сходимость и сохранение МКЭ"""
    items, V = _probe()
    x = items["r01_j131:pt_disc"]
    case = dict(x["item"]["case"], mesh=dict(nr=40, nz=6))
    bc = DT.bc_from_variant(case, V[x["variant"]], x["item"]["id"], True)
    monkeypatch.setattr(DT, "AIR_BAL_LIMIT", 1e-12)
    r0 = DT.solve(case, bc)
    q = r0["quality"]
    assert q["converged"] and q["fe_balance"] < DT.FE_BAL_LIMIT and q["air_balance"] > 1e-12 and not q["passed"]
    # k_mult - только диск: k ребра обода от него не зависит (меняется лишь через T ребра), множитель ребра - k_fin_mult (d4)
    rk = DT.solve(case, dict(bc, k_mult=1.2))["rim"]
    assert abs(rk["k_eff"] / r0["rim"]["k_eff"] - 1) < 0.05


@need_ccx
def test_field_goes_into_disk_inp_node_by_node():
    items, V = _probe()
    x = items["r19_j3459:pt_disc"]
    case, v = x["item"]["case"], V[x["variant"]]
    res = DT.solve(case, DT.bc_from_variant(case, v, x["item"]["id"], True), keep=True)
    try:
        heat = DK.parse_frd(os.path.join(res["workdir"], "heat.frd"))["NDTEMP"]
    finally:
        DK.shutil.rmtree(res["workdir"], ignore_errors=True)
    c2 = DT.apply_field(case, res)
    prof = DK.Profile(c2["profile"], c2.get("profile_interp", "linear"))
    mesh = DK.build_mesh(prof, c2["mesh"]["nr"], c2["mesh"]["nz"])
    d = tempfile.mkdtemp()
    try:
        p = os.path.join(d, "disk.inp")
        DK.write_inp(p, c2, DK.load_material("in713c"), prof, mesh, np.ones(mesh["NR"]), 1000.0, 0.0)
        lines = open(p, encoding="utf-8").read().split("\n")
        i = lines.index("*TEMPERATURE")
        got = {}
        for ln in lines[i + 1:]:
            if ln.startswith("*"):
                break
            n, T = ln.split(",")
            got[int(n)] = float(T)
        assert set(got) == set(mesh["nodes"])
        assert max(abs(got[n] - heat[n][0]) for n in got) < 1e-3                  # узел в узел с решением ccx (тепло)
        # без T_field обёртка пишет то же, что исходный disk.write_inp
        p1, p2 = os.path.join(d, "a.inp"), os.path.join(d, "b.inp")
        DK.write_inp(p1, case, DK.load_material("in713c"), prof, mesh, np.ones(mesh["NR"]), 1000.0, 0.0)
        DT._ORIG_WRITE_INP(p2, case, DK.load_material("in713c"), prof, mesh, np.ones(mesh["NR"]), 1000.0, 0.0)
        assert open(p1, encoding="utf-8").read() == open(p2, encoding="utf-8").read()
        # другая сетка - билинейная интерполяция по (r, ζ): отклонение мало против перепада
        mesh2 = DK.build_mesh(prof, 40, 6)
        T2 = DT.field_node_temperatures(c2["T_field"], mesh2)
        dT = res["summary"]["T_max_C"] - res["summary"]["T_min_C"]
        mesh_same = DK.build_mesh(prof, 80, 12)
        Tsame = DT.field_node_temperatures(c2["T_field"], mesh_same)
        for k, (r, z, ii, jj) in mesh2["nodes"].items():
            if ii % 2 == 0 and jj % 2 == 0:
                k2 = mesh_same["nid"](2 * ii, 2 * jj)
                assert abs(T2[k] - Tsame[k2]) < 0.01 * dT
    finally:
        DK.shutil.rmtree(d, ignore_errors=True)


@need_ccx
def test_radial_field_equals_T_C_table_in_disk_py():
    """FIXTURE: поле, зависящее только от r, через T_field и через таблицу T_C даёт те же напряжения disk.py"""
    case = dict(name="FIXTURE_field_vs_table", material="in713c", rpm=12000.0,
                profile=dict(r=[0.0, 0.1], t=[0.03, 0.02]), mesh=dict(nr=20, nz=4), T_C=20.0)
    prof = DK.Profile(case["profile"])
    mesh = DK.build_mesh(prof, 20, 4)
    rf = [mesh["nodes"][mesh["nid"](i, 0)][0] for i in range(2 * mesh["NR"] + 1)]
    Tr = [400.0 + 2e4 * r * r for r in rf]
    fld = dict(nr=mesh["NR"], nz=mesh["nz"], r=rf, zeta=[j / (2 * mesh["nz"]) - 0.5 for j in range(2 * mesh["nz"] + 1)],
               T=[[t] * (2 * mesh["nz"] + 1) for t in Tr])
    a = DK.run_case(dict(case, T_C=dict(r=rf, T=Tr)), keep=False)
    b = DK.run_case(dict(case, name=case["name"] + "_f", T_field=fld), keep=False)
    assert a["vm_max_node_MPa"] == pytest.approx(b["vm_max_node_MPa"], rel=1e-6)
    assert a["section"]["hoop_mean_ip_MPa"] == pytest.approx(b["section"]["hoop_mean_ip_MPa"], rel=1e-6)
    assert b["quality"]["passed"]


# --------------------------------------------------------------------------- критерии и части - из funnel_l2, а не копией


def test_pass_rule_matches_funnel_l2():
    L2 = DT._funnel_l2()
    crit = DT.criteria()
    assert crit["burst_120_min"] == L2.PASS["burst_120_min"] and crit["life_h_min"] == L2.PASS["life_h_min"]
    assert crit["iso_burst_tol"] == L2.SENS_BURST_TOL
    life = L2.PASS["life_h_min"]
    m = dict(equilibrium_ok=True, burst_margin_120=L2.PASS["burst_120_min"] - 0.5 * L2.SENS_BURST_TOL, life_local_h=None)
    assert DT._pass(m, iso=True) and not DT._pass(m)
    assert not DT._pass(dict(m, burst_margin_120=1.1, life_local_h=life - 1.0))
    assert DT._pass(dict(m, burst_margin_120=1.1, life_local_h=life))
    assert not DT._pass(dict(m, burst_margin_120=1.1, equilibrium_ok=False))     # строже funnel_l2: ворота равновесия disk.py


@pytest.mark.parametrize("cases", [DT.PROBE_CASES, FULL_CASES])
def test_shards_one_division_like_funnel_l2(cases):
    L2 = DT._funnel_l2()
    doc = json.load(open(cases, encoding="utf-8"))
    items = DT.axial_items(doc)
    assert {x["item"]["id"].split(":")[1] for x in items} <= {"turb_disc", "pt_disc"}
    assert all(x["bore"] and x["bore"]["id"] == x["item"]["id"] + "_bore" for x in items)
    for k in range(10):
        ours = {x["item"]["id"] for x in items if DT.shard_of(x, 10) == k}
        theirs = {d["id"] for vv in L2.mine(doc, 10, [k]) for d in vv["disks"] if d["id"].split(":", 1)[1] in ("turb_disc", "pt_disc")}
        assert ours == theirs, k


# --------------------------------------------------------------------------- make-jobs, merge, run (без ccx)


def test_make_jobs_covers_all_discs_once(tmp_path):
    out = tmp_path / "jobs.json"
    rc = DT.main(["make-jobs", "--cases", FULL_CASES, "--top50", DT.PROBE_TOP50, "--shards", "10", "--machines", "2",
                  "--t-disc-s", "60", "--t-py-s", "8", "--out", str(out)])
    assert rc == 0
    jobs = json.load(open(out, encoding="utf-8"))
    doc = json.load(open(FULL_CASES, encoding="utf-8"))
    items = DT.axial_items(doc)
    shards = []
    for j in jobs["jobs"]:
        cmd = j["command"].split()
        shards += [int(s) for s in cmd[cmd.index("--shard") + 1].split(",")]
        assert j["container_setup"][0].startswith("printf ") and "sha256sum --check" in j["container_setup"][0]
    assert sorted(shards) == list(range(10))
    ids = [x["item"]["id"] for k in shards for x in items if DT.shard_of(x, 10) == k]
    assert len(ids) == len(set(ids)) == len(items) == jobs["estimate"]["discs"]
    pm = jobs["estimate"]["per_machine"]
    assert all(m["minutes_expected"] >= 7.0 + max(m["pool_wave_min"], m["pool_gil_min"]) - 0.06 for m in pm)
    assert all(m["pool_gil_min"] == pytest.approx(m["discs"] * 8 * 1.5 / 60, abs=0.01) for m in pm)


def _fake_disc(did, err=None):
    return dict(id=did, variant=did.split(":")[0], kind=DT.disc_kind(did), T_rim_assumed_C=500.0, thermal={}, mech={},
                errors=err or {})


def _write_part(d, k, discs, cases, top50_sha="FIXTURE_top50", code="FIXTURE_code", changed=False):
    os.makedirs(d, exist_ok=True)
    json.dump(dict(shard=k, n=len(discs), cases_sha256=DT._sha(cases), top50_sha256=top50_sha, code_sha256=code,
                   code_changed_during_run=changed, finished_utc="2026-12-04T00:00:00", discs=discs),
              open(os.path.join(d, f"disc_thermal_s{k:02d}.json"), "w", encoding="utf-8"))


def test_merge_completeness(tmp_path):
    doc = json.load(open(DT.PROBE_CASES, encoding="utf-8"))
    by = {}
    for x in DT.axial_items(doc):
        by.setdefault(DT.shard_of(x, 10), []).append(x["item"]["id"])

    def merge(tag, mutate=None):
        d = tmp_path / tag
        for k, ids in by.items():
            discs = [_fake_disc(i) for i in ids]
            kw = {}
            if mutate:
                discs, kw = mutate(k, discs)
            _write_part(str(d), k, discs, DT.PROBE_CASES, **kw)
        return DT.main(["merge", "--cases", DT.PROBE_CASES, "--in", str(d), "--shards", "10", "--out", str(tmp_path / f"{tag}.json")])
    k0 = sorted(by)[0]
    assert merge("ok") == 0
    assert merge("missing", lambda k, ds: (ds[1:] if k == k0 else ds, {})) == 2
    assert merge("err", lambda k, ds: ([dict(ds[0], errors={"thermal_solid_purge": "FIXTURE"})] + ds[1:] if k == k0 else ds, {})) == 2
    assert merge("top50", lambda k, ds: (ds, dict(top50_sha="FIXTURE_other") if k == k0 else {})) == 2
    assert merge("changed", lambda k, ds: (ds, dict(changed=True) if k == k0 else {})) == 2
    r = json.load(open(tmp_path / "err.json", encoding="utf-8"))
    assert r["completeness"]["n_discs_with_errors"] == 1 and r["completeness"]["n_thermal_gate_failed"] == 1


def test_cmd_run_isolates_failures_and_writes_parts(tmp_path, monkeypatch):
    bad = "r02_j72:pt_disc"

    seen_cfg = []

    def fake_run_disc(item, bore, v, tmp, sens=None, bleed=None, sens_bleed=()):
        seen_cfg.append((bleed, tuple(sens_bleed)))
        if item["id"] == bad:
            raise RuntimeError("FIXTURE: сбой обвязки")
        return _fake_disc(item["id"])
    monkeypatch.setattr(DT, "run_disc", fake_run_disc)
    a = types.SimpleNamespace(cases=DT.PROBE_CASES, top50=DT.PROBE_TOP50, shards=10, shard=",".join(map(str, range(10))), workers=2,
                              out=str(tmp_path), tmp=str(tmp_path / "tmp"))
    assert DT.cmd_run(a) == 0
    doc = json.load(open(DT.PROBE_CASES, encoding="utf-8"))
    got = {}
    for k in range(10):
        p = tmp_path / f"disc_thermal_s{k:02d}.json"
        assert p.exists(), k                                          # и пустые части пишутся
        part = json.load(open(p, encoding="utf-8"))
        assert not part["code_changed_during_run"] and part["code_sha256"] == DT.code_sha()
        got.update({d["id"]: d for d in part["discs"]})
    assert set(got) == {x["item"]["id"] for x in DT.axial_items(doc)}
    assert "run_disc" in got[bad]["errors"] and not got["r01_j131:pt_disc"]["errors"]
    assert part["config"]["bleed_by_kind"] == DT.BLEED_DEFAULT and set(seen_cfg) == {(None, ())}


# --------------------------------------------------------------------------- API для funnel_l2 и колонки run_disc (без ccx)


def _fake_res(passed=True, T_rim=480.0, T_hub=380.0):
    return dict(field=dict(nr=2, nz=2, r=[0.0], zeta=[0.0], T=[[T_hub]]),
                midplane=dict(r_mm=[0.0, 140.0], T_C=[T_hub, T_rim], T_face_C=[T_hub, T_rim]),
                summary=dict(T_rim_mid_C=T_rim, T_hub_mid_C=T_hub, dT_rim_hub_K=T_rim - T_hub, T_mean_area_C=400.0, T_max_C=T_rim,
                             T_air_in_C=340.0), quality=dict(passed=passed), rim={}, flags=[], seconds=0.0,
                air=dict(F1=[], F3=[]))


def test_ensure_field_gate_and_computed_case(monkeypatch):
    seen = []
    monkeypatch.setattr(DT, "solve", lambda case, bc, workdir=None: (seen.append(bc), _fake_res(passed=bc.get("FIXTURE_ok", True)))[1])
    case = dict(FIXTURE_CASE, thermal=dict(DT.thermal_spec(FIXTURE_CASE, FIXTURE_V, "FIXTURE_r00:pt_disc"), FIXTURE_ok=False))
    with pytest.raises(RuntimeError):
        DT.ensure_field(case)
    out = DT.ensure_field(dict(case, thermal=dict(case["thermal"], FIXTURE_ok=True)))
    assert out["T_field"] and "thermal" not in out and out["thermal_summary"]["T_rim_mid_C"] == 480.0
    assert DT.ensure_field(FIXTURE_CASE) is FIXTURE_CASE                       # без thermal - вход как есть
    cc = DT.computed_case(FIXTURE_CASE, FIXTURE_V, "FIXTURE_r00:pt_disc")
    assert cc["T_field"] and seen[-1]["T_platform_C"] == 650.0 and seen[-1]["module"].endswith("disc_thermal.py")
    env = DT.thermal_specs_envelope(FIXTURE_CASE, FIXTURE_V, "FIXTURE_r00:pt_disc")
    assert set(env) == {"central", "rimhi", "hx05"} and env["rimhi"]["phi_att"] == DT.PHI_FIRTREE_HI and env["hx05"]["h_mult"] == 0.5


def test_run_disc_columns_envelope_and_gate(monkeypatch):
    """FIXTURE: solve и _mech подменены; на отверстии поле h × 0,5 не проходит ворота -> pass None, огибающая отверстия без вердикта"""
    def fake_solve(case, bc, workdir=None):
        bad = case["name"].endswith("_bore") and bc.get("h_mult") == 0.5
        return _fake_res(passed=not bad, T_rim=480.0 + 30.0 * (bc.get("h_mult") == 0.5))
    mech_names = []

    def fake_mech(case, workdir):
        mech_names.append((os.path.basename(workdir), case["name"], bool(case.get("T_field"))))
        life = 1e4 if "hx05" in workdir else 1e6
        return dict(burst_margin_120=1.1, life_local_h=life, equilibrium_ok=True)
    monkeypatch.setattr(DT, "solve", fake_solve)
    monkeypatch.setattr(DT, "_mech", fake_mech)
    item = dict(id="FIXTURE_r00:pt_disc", case=FIXTURE_CASE)
    bore = dict(id="FIXTURE_r00:pt_disc_bore", case=dict(FIXTURE_CASE, name="FIXTURE_disc_bore"))
    out = DT.run_disc(item, bore, FIXTURE_V, tempfile.gettempdir())
    assert set(out["mech"]) == {c for c, _ in DT.COLUMNS}
    assert set(out["thermal"]) == set(DT.THERMAL_KEYS)
    m = out["mech"]
    assert m["computed_bore_purge_hx05"]["pass"] is None and m["computed_bore_purge_hx05"]["gate_failed"]
    assert "thermal_bore_purge_hx05" in out["errors"]
    assert m["robust_bore_purge"]["pass"] is None and m["robust_bore_purge"]["incomplete"] == ["computed_bore_purge_hx05"]
    assert m["robust_solid_purge"]["pass"] is False                         # h × 0,5 даёт 10 000 ч < 25 000 ч
    assert m["robust_solid_purge"]["verdict"] == DT.VERDICT_STRENGTH_FAIL and m["robust_solid_purge"]["bleed_ok"]
    assert m["robust_bore_purge"]["verdict"] == DT.VERDICT_NONE
    assert m["robust_solid_purge"]["life_governed_by"] == "computed_solid_purge_hx05" and m["computed_solid_purge"]["pass"]
    assert out["rim_vs_assumed_K"]["solid_purge_hx05"] == pytest.approx(10.0)
    # допущение 200 K - исходный вход (не изотермический и без поля), изотермический - свой
    by = {w: (n, f) for w, n, f in mech_names}
    assert by["FIXTURE_disc_m_assume200_solid"] == ("FIXTURE_disc", False)
    assert by["FIXTURE_disc_m_iso_solid"][0].endswith("_iso") and not by["FIXTURE_disc_m_iso_solid"][1]
    assert all(f for w, n, f in mech_names if "_m_solid" in w or "_m_bore" in w)
    s = DT.summarize([out])["pt"]
    assert s["columns"]["computed_bore_purge_hx05"]["n_no_verdict"] == 1 and s["columns"]["robust_solid_purge"]["n_fail"] == 1
    assert s["n_thermal_gate_failed"] == 1


# --------------------------------------------------------------------------- источник воздуха и проверка давления отбора (v1.2)


def _r(T01, T03, eta=0.9, g=1.33):
    return (T01 / T03) ** (g / ((g - 1.0) * eta))


def test_compressor_stations_two_ways_and_axial_block_estimate():
    """ступени с данными: давление - меньшее из ΠPRs и оценки по температурам; осевой блок без данных - ступени равной работы"""
    st = DT.compressor_stations(FIXTURE_V)["stations"]
    assert [s["stage"] for s in st] == [1, 2] and not any(s["estimate"] for s in st)
    p_T1 = ((185.0 + 273.15) / 288.15) ** (1.4 * 0.85 / 0.4)                    # ручной расчёт: 3,973 < PRs 4,0
    assert p_T1 == pytest.approx(3.973, abs=1e-3)
    assert st[0]["p0_out_meanline_Pa"] == pytest.approx(4.0 * DT.P0) and st[0]["p0_out_Pa"] == pytest.approx(p_T1 * DT.P0)
    assert st[1]["p0_out_meanline_Pa"] == pytest.approx(10.0 * DT.P0)
    assert st[1]["p0_out_Pa"] == pytest.approx(min(10.0, p_T1 * (613.15 / 458.15) ** (1.4 * 0.86 / 0.4)) * DT.P0)
    assert st[0]["T_out_C"] == 185.0 and st[1]["T_out_C"] == 340.0              # как в strength.comp, без пересчёта через К
    v_odd = copy.deepcopy(FIXTURE_V)
    v_odd["strength"]["comp"][1]["T_out_C"] = 351.81391                            # 351,81391 + 273,15 - 273,15 = 351,81390999999996
    assert DT.compressor_stations(v_odd)["stations"][1]["T_out_C"] == 351.81391
    oc = DT.compressor_stations(FIXTURE_V_OC)
    s = oc["stations"]
    # оценка - только ступени осевого блока (деление на ступени равной работы); центральная ступень - данные одномерной модели
    assert [x["stage"] for x in s] == [1, 2, 3, 4] and [x["estimate"] for x in s] == [True, True, True, False]
    assert not DT.bleed_check(FIXTURE_V_OC, "pt", "exit")["estimate"]
    assert "bleed_estimate" not in DT.bleed_check(FIXTURE_V_OC, "pt", "exit")["flags"]
    # за осевым блоком - ровно pi/PRs центробежной ступени при T_in центробежной ступени
    assert s[2]["p0_out_Pa"] == pytest.approx(4.0 * DT.P0, rel=1e-9) and s[2]["T_out_C"] == pytest.approx(175.0)
    e = math.log(448.15 / 288.15) / math.log(4.0)
    assert s[0]["T_out_C"] == pytest.approx(15.0 + 160.0 / 3) and s[0]["p0_out_Pa"] == pytest.approx(
        DT.P0 * ((288.15 + 160.0 / 3) / 288.15) ** (1 / e))
    assert s[0]["p0_out_Pa"] / DT.P0 == pytest.approx(1.7041, abs=1e-3)               # ручной расчёт
    bad = copy.deepcopy(FIXTURE_V)
    bad["strength"]["comp"][1]["stage"] = 3
    with pytest.raises(ValueError):
        DT.compressor_stations(bad)


def test_turbine_static_pressure_by_hand():
    """статическое за сопловым аппаратом 1-й ступени силовой турбины: полное - большее из хода вперёд и назад, M2 изоэнтропически"""
    c = DT.stage_static_pressures(FIXTURE_V, "pt")
    fwd = 0.96 * 10.0 * DT.P0 / (_r(1300.0, 1150.0) * _r(1150.0, 1000.0))
    back = 1.02 * DT.P0 * _r(980.0, 870.0) * _r(870.0, 760.0)
    assert c["p01_fwd_Pa"] == pytest.approx(fwd) and c["p01_back_Pa"] == pytest.approx(back)
    assert back > fwd and c["p01_Pa"] == pytest.approx(back)                         # берётся большее (строже)
    assert back / DT.P0 == pytest.approx(3.184, abs=2e-3) and fwd / DT.P0 == pytest.approx(2.965, abs=2e-3)   # ручной расчёт
    f = lambda M: (1 + 0.165 * M * M) ** (1.33 / 0.33)  # noqa: E731
    assert c["p_static_Pa"] == pytest.approx(back / f(0.7))
    assert c["p_static_hub_Pa"] < c["p_static_Pa"] < c["p_inlet_static_Pa"] < c["p01_Pa"]   # втулка ниже, вход в сопло выше
    g = DT.stage_static_pressures(FIXTURE_V, "turb")
    assert g["p01_fwd_Pa"] == pytest.approx(9.6 * DT.P0) and g["p_static_Pa"] > c["p_static_Pa"]


def test_bleed_check_pressure_margin_by_hand():
    chk = DT.bleed_check(FIXTURE_V, "pt", "stage1")
    p_bleed = ((185.0 + 273.15) / 288.15) ** (1.4 * 0.85 / 0.4) * DT.P0
    p_cav = 1.02 * DT.P0 * _r(980.0, 870.0) * _r(870.0, 760.0) / (1 + 0.165 * 0.49) ** (1.33 / 0.33)
    req = p_cav * (1 + DT.CAV_MARGIN)
    assert chk["p_required_Pa"] == pytest.approx(req) and chk["p_supply_Pa"] == pytest.approx(p_bleed * (1 - DT.BLEED_PATH_LOSS))
    assert chk["ratio"] == pytest.approx(p_bleed * (1 - DT.BLEED_PATH_LOSS) / req) and chk["ratio"] == pytest.approx(1.382, abs=2e-3)
    assert chk["ok"] and chk["verdict"] == DT.VERDICT_OK_BLEED and chk["stage"] == 1 and chk["T_bleed_C"] == 185.0
    assert chk["loss_max"] == pytest.approx(1 - req / p_bleed)
    # потери тракта больше loss_max - не проходит; меньше - проходит (порог - точно loss_max)
    assert not DT.bleed_check(FIXTURE_V, "pt", "stage1", loss=chk["loss_max"] + 1e-6)["ok"]
    assert DT.bleed_check(FIXTURE_V, "pt", "stage1", loss=chk["loss_max"] - 1e-6)["ok"]
    # запас: p_треб растёт с margin
    assert DT.bleed_check(FIXTURE_V, "pt", "stage1", margin=0.2)["p_required_Pa"] == pytest.approx(p_cav * 1.2)


def test_bleed_source_parameter_exit_stage_lowest():
    ex = DT.bleed_check(FIXTURE_V, "pt", "exit")
    assert ex["stage"] == 2 and ex["T_bleed_C"] == 340.0 and ex["where"] == "за компрессором" and ex["ok"]
    assert DT.bleed_check(FIXTURE_V, "pt", "stage2")["stage"] == 2
    assert DT.bleed_check(FIXTURE_V, "pt", "lowest")["stage"] == 1                  # 1-я проходит - она и наименьшая
    lo = DT.bleed_check(FIXTURE_V_LOW, "pt", "lowest")
    assert lo["stage"] == 2 and lo["ok"]                                            # 1-я не проходит - следующая
    oc = DT.bleed_check(FIXTURE_V_OC, "pt", "lowest")
    assert oc["stage"] == 3 and oc["estimate"] and "bleed_estimate" in oc["flags"]  # промежуточный отбор за осевым блоком
    for bad in ("stage0", "stage9", "inter", "stage"):
        with pytest.raises(ValueError):
            DT.bleed_check(FIXTURE_V, "pt", bad)
    # источник по умолчанию - BLEED_DEFAULT по виду диска; температура воздуха - T0 за ступенью отбора
    for src, T in (("stage1", 185.0), ("exit", 340.0), ("stage2", 340.0), ("lowest", 185.0)):
        bc = DT.bc_from_variant(FIXTURE_CASE, FIXTURE_V, "FIXTURE_r00:pt_disc", True, src)
        assert bc["T_cool_C"] == T and bc["bleed_source"] == src
    oc_bc = DT.bc_from_variant(FIXTURE_CASE, FIXTURE_V_OC, "FIXTURE_r00:pt_disc", True, "stage3")
    assert oc_bc["T_cool_C"] == pytest.approx(175.0) and "bleed_estimate" in oc_bc["flags"]
    # давление в полости для теплоотдачи от источника не зависит
    assert oc_bc["p_cav_Pa"] == DT.bc_from_variant(FIXTURE_CASE, FIXTURE_V_OC, "FIXTURE_r00:pt_disc", True, "exit")["p_cav_Pa"]


def test_bleed_pressure_fail_is_a_separate_verdict(monkeypatch):
    """отбор за 1-й ступенью не проходит по давлению - вердикт огибающей «отбор не проходит по давлению» (pass False) при
    прошедшей прочности, а не молчаливый проход; колонка отбора за компрессором - своя проверка и свой вердикт"""
    chk = DT.bleed_check(FIXTURE_V_LOW, "pt", "stage1")
    assert not chk["ok"] and chk["verdict"] == DT.VERDICT_BLEED_FAIL and "bleed_pressure_fail" in chk["flags"]
    assert chk["loss_max"] < 0                                                      # даже без потерь тракта
    bc = DT.bc_from_variant(FIXTURE_CASE, FIXTURE_V_LOW, "FIXTURE_r00:pt_disc", True, "stage1")
    assert not bc["bleed_ok"] and "bleed_pressure_fail" in bc["flags"] and bc["T_cool_C"] == 60.0
    assert DT.bc_from_variant(FIXTURE_CASE, FIXTURE_V_LOW, "FIXTURE_r00:pt_disc", True)["bleed_ok"]           # основной - exit
    seen = []

    def fake_solve(case, bc, workdir=None):
        seen.append((bc["bleed_source"], bc["T_cool_C"]))
        return _fake_res()
    monkeypatch.setattr(DT, "solve", fake_solve)
    monkeypatch.setattr(DT, "_mech", lambda case, workdir: dict(burst_margin_120=1.1, life_local_h=6e4, equilibrium_ok=True))
    item = dict(id="FIXTURE_r00:pt_disc", case=FIXTURE_CASE)
    bore = dict(id="FIXTURE_r00:pt_disc_bore", case=dict(FIXTURE_CASE, name="FIXTURE_disc_bore"))
    out = DT.run_disc(item, bore, FIXTURE_V_LOW, tempfile.gettempdir(), bleed="stage1", sens_bleed=("exit", "lowest"))
    m = out["mech"]
    for hole in ("solid", "bore"):
        r = m[f"robust_{hole}_purge"]
        assert r["verdict"] == DT.VERDICT_BLEED_FAIL and r["pass"] is False and r["pass_strength"] is True and not r["bleed_ok"]
        assert r["verdict_min_x2"] == DT.VERDICT_BLEED_FAIL and r["pass_min_x2"] is False
        assert m[f"robust_{hole}_purge_exit"]["verdict"] == DT.VERDICT_OK and m[f"robust_{hole}_purge_exit"]["pass"] is True
    # lowest - та же ступень, что exit у этого варианта (2-я) - но не основная (1-я): считается
    assert out["bleed_alt"]["lowest"]["stage"] == 2 and out["bleed_alt"]["lowest"]["computed"]
    assert {s for s, _ in seen} == {"stage1", "exit", "lowest"} and ("stage1", 60.0) in seen and ("exit", 340.0) in seen
    s = DT.summarize([out])["pt"]
    assert s["columns"]["robust_solid_purge"]["n_bleed_fail"] == 1 and s["columns"]["robust_solid_purge"]["n_fail"] == 1
    assert s["columns"]["robust_solid_purge_exit"]["n_pass"] == 1 and s["bleed"]["n_fail"] == 1
    assert s["bleed"]["fail_ids"] == ["FIXTURE_r00:pt_disc"]
    # колонка источника, совпавшего с основным по ступени, не считается (у FIXTURE_V lowest = stage1)
    out2 = DT.run_disc(item, bore, FIXTURE_V, tempfile.gettempdir(), bleed="stage1", sens_bleed=("lowest",))
    assert not out2["bleed_alt"]["lowest"]["computed"] and not any("lowest" in k for k in out2["mech"])
    assert out2["mech"]["robust_solid_purge"]["verdict"] == DT.VERDICT_OK
    with pytest.raises(ValueError):
        DT.run_disc(item, bore, FIXTURE_V, tempfile.gettempdir(), sens_bleed=("stage7",))


def test_pickup_sensitivity_and_summary(monkeypatch):
    """pickup_50: воздух на PICKUP_SENS_K горячее основного источника (здесь явно - отбор за 1-й ступенью); в сводке - счёт и разброс;
    pass - по «минимальной ×2» (d13 закрыт), pass_typical - справочно"""
    seen = []

    def fake_solve(case, bc, workdir=None):
        seen.append(bc["T_cool_C"])
        return _fake_res(T_hub=bc["T_cool_C"] + 30.0)
    monkeypatch.setattr(DT, "solve", fake_solve)
    monkeypatch.setattr(DT, "_mech", lambda case, workdir: dict(burst_margin_120=1.1, life_local_h=3e4, equilibrium_ok=True))
    item = dict(id="FIXTURE_r00:pt_disc", case=FIXTURE_CASE)
    out = DT.run_disc(item, None, FIXTURE_V, tempfile.gettempdir(), sens=DT._sens_spec(["pickup_50", "ingress_50"]), bleed="stage1")
    assert 185.0 + DT.PICKUP_SENS_K in seen and out["sens"]["pickup_50"]["bleed_source"] == "stage1"
    pm = out["sens"]["pickup_50"]["mech"]
    assert pm["pass_typical"] and pm["pass_min_x2"] is False and pm["pass"] is False and pm["life_min_x2_h"] == 15000.0  # 30 000 / 2
    s = DT.summarize([out])["pt"]["sens"]
    assert s["pickup_50"]["n"] == 1 and s["pickup_50"]["hub_vs_central_K"] == [pytest.approx(50.0)] * 2
    assert s["ingress_50"]["n_pass"] == 0 and s["ingress_50"]["n_pass_min_x2"] == 0 and s["ingress_50"]["n_pass_typical"] == 1
    seen.clear()
    out_x = DT.run_disc(item, None, FIXTURE_V, tempfile.gettempdir(), sens=DT._sens_spec(["pickup_50"]))     # по умолчанию - exit
    assert 340.0 + DT.PICKUP_SENS_K in seen and out_x["sens"]["pickup_50"]["bleed_source"] == "exit"
    with pytest.raises(SystemExit):
        DT._sens_spec(["FIXTURE_unknown"])


def test_bleed_check_on_all_l2v31_power_turbine_discs():
    """50 дисков силовой турбины v3.1: давление по двум способам, проверка отбора за 1-й ступенью, за компрессором и наименьшей"""
    doc = json.load(open(FULL_CASES, encoding="utf-8"))
    V = DT._variants_l1(DT.PROBE_TOP50)
    bt = DT.bleed_table(doc, V, ("pt",))
    assert len(bt["rows"]) == 50
    s1, ex, lo = (bt["summary"][k] for k in ("stage1", "exit", "lowest"))
    assert ex["n_ok"] == 50 and lo["n_ok"] == 50
    assert s1["n_ok"] == 49 and s1["fail"] == ["r48_j2860:pt_disc"]                 # ОЦ: 1-я осевая ступень - мало давления
    r48 = next(r for r in bt["rows"] if r["id"] == "r48_j2860:pt_disc")
    assert r48["stage1"]["estimate"] and r48["lowest"]["stage"] == 3 and r48["exit"]["stage"] == 4
    # у вариантов 2Ц наименьшая - 1-я ступень, она же основная
    assert all(r["lowest"]["stage"] == 1 for r in bt["rows"] if r["id"] != "r48_j2860:pt_disc")
    lo_T, hi_T = bt["checks"]["p_by_T_vs_meanline"]
    assert -0.06 < lo_T <= hi_T < 0.0                     # оценка по температурам ниже ΠPRs - в проверке она (строже)
    lo_p, hi_p = bt["checks"]["p01_back_vs_fwd"]
    assert -0.15 < lo_p < 0.0 < hi_p < 0.10               # ход назад и вперёд расходятся - в проверке большее
    assert all(r["stage1"]["p_bleed_Pa"] <= r["stage1"]["p_bleed_meanline_Pa"] + 1e-6 for r in bt["rows"] if r["n_ax"] == 0)
    # ревью: на пределе (флаг bleed_margin_small) - два диска; третья оценка p05 - у трёх вариантов с радиальной турбиной
    # газогенератора, на 4-8 % выше большего из двух ходов; отбор за компрессором у r48 - не оценка
    assert s1["margin_small"] == ["r27_j792:pt_disc", "r39_j3455:pt_disc"] and s1["n_ok_at_loss_0_25"] == 42
    radial = {x["item"]["id"] for x in DT.axial_items(doc, ("pt",)) if V[x["variant"]]["meanline"]["turbine"]["type"] == "радиальная"}
    p05 = bt["checks"]["p05_vs_chains"]
    assert set(p05) == radial and len(radial) == 3 and all(0.03 < x < 0.09 for x in p05.values())
    assert sum(s1["p01_governed_by"].values()) == 50 and s1["p01_governed_by"]["p05 одномерной модели"] == 3
    assert not r48["exit"]["estimate"] and r48["stage1"]["ratio"] < 0.6


def test_min_curve_x2_column():
    """«минимальная ×2» (d13): типовая кривая уровня 1 в точке AMS 5391 даёт около 60 ч против минимума 30 ч - множитель ≈ 2;
    ресурс колонки / 2, вердикт тот же по критериям; огибающая - по всем членам"""
    ST = DT._funnel_l2().ST
    t, _ = ST.rupture_hours(151.7, 982.2, 0.0)
    assert t / 30.0 == pytest.approx(DT.LIFE_FACTOR_MIN, rel=0.05)
    crit = DT.criteria()
    m = dict(equilibrium_ok=True, burst_margin_120=1.1, life_local_h=40000.0)
    assert DT._pass(m, crit) and DT.min_curve(m, crit) == (20000.0, False)
    assert DT.min_curve(dict(m, life_local_h=None), crit) == (None, True)          # бесконечный ресурс
    assert DT.min_curve(dict(m, gate_failed=True), crit)[1] is None
    # члены огибающей - как их метит judge (v1.3): pass - кривая вердикта («минимальная ×2»), pass_typical - справочно
    mem = {k: DT.judge(dict(m, life_local_h=life), crit) for k, life in (("a", 60000.0), ("b", 40000.0))}
    assert mem["a"]["pass"] is mem["a"]["pass_min_x2"] is True and mem["b"]["pass"] is False and mem["b"]["pass_typical"] is True
    r = DT.robust(mem)
    assert r["pass"] is False and r["pass_min_x2"] is False and r["pass_typical"] is True and r["life_min_x2_h"] == 20000.0
    v = DT.verdict(r, True)
    assert v["curve"] == DT.VERDICT_CURVE == "min_x2" and v["verdict"] == v["verdict_min_x2"] == DT.VERDICT_STRENGTH_FAIL
    assert v["verdict_typical"] == DT.VERDICT_OK and v["pass_typical_strength"] is True and v["pass_strength"] is False
    vb = DT.verdict(r, False)
    assert vb["verdict"] == vb["verdict_typical"] == vb["verdict_min_x2"] == DT.VERDICT_BLEED_FAIL and vb["pass_typical"] is False
    assert DT.verdict(DT.robust(dict(a=mem["a"], b=None)), True)["verdict"] == DT.VERDICT_NONE


def test_make_jobs_pt_bleed1_all_50_discs(tmp_path):
    out = tmp_path / "jobs_pt.json"
    # повтор прогона 080b (v1.3: источник по умолчанию - exit, d14) - отбор за 1-й ступенью явным --bleed stage1
    rc = DT.main(["make-jobs", "--cases", FULL_CASES, "--top50", DT.PROBE_TOP50, "--shards", "10", "--machines", "2",
                  "--t-disc-s", "200", "--t-py-s", "20", "--kinds", "pt", "--bleed", "stage1", "--sens-bleed", "exit,lowest",
                  "--sens", "pickup_50", "--tag", "disc-thermal-pt-bleed1", "--out", str(out)])
    assert rc == 0
    jobs = json.load(open(out, encoding="utf-8"))
    doc = json.load(open(FULL_CASES, encoding="utf-8"))
    items = DT.axial_items(doc, ("pt",))
    assert len(items) == 50 and jobs["estimate"]["discs"] == 50 and jobs["estimate"]["shards"] >= 10
    assert all(p["discs"] == 5 for p in jobs["estimate"]["per_shard"])
    shards = []
    for j in jobs["jobs"]:
        assert j["name"].startswith("disc-thermal-pt-bleed1-m")
        cmd = j["command"]
        assert "--kinds pt" in cmd and "--sens-bleed exit,lowest" in cmd and "--sens pickup_50" in cmd and "--bleed stage1" in cmd
        a = cmd.split()
        shards += [int(x) for x in a[a.index("--shard") + 1].split(",")]
    assert sorted(shards) == list(range(10))
    assert jobs["input"]["config"]["bleed_by_kind"] == {"pt": "stage1"} and "--kinds pt" in jobs["merge"]["commands"][0]
    assert isinstance(jobs["input"]["dirty_vs_head"], list)
    out_x = tmp_path / "jobs_pt_exit.json"
    assert DT.main(["make-jobs", "--cases", FULL_CASES, "--top50", DT.PROBE_TOP50, "--shards", "10", "--kinds", "pt",
                    "--t-disc-s", "200", "--t-py-s", "20", "--out", str(out_x)]) == 0
    jx = json.load(open(out_x, encoding="utf-8"))
    assert jx["input"]["config"]["bleed_by_kind"] == {"pt": "exit"} and jx["input"]["config"]["verdict_curve"] == "min_x2"
    assert all("--bleed" not in j["command"].split() for j in jx["jobs"])
    with pytest.raises(SystemExit):
        DT.main(["make-jobs", "--cases", FULL_CASES, "--top50", DT.PROBE_TOP50, "--shards", "8", "--kinds", "pt", "--out",
                 str(tmp_path / "x.json")])
    with pytest.raises(SystemExit):
        DT.main(["make-jobs", "--cases", FULL_CASES, "--top50", DT.PROBE_TOP50, "--kinds", "pt", "--sens-bleed", "stage7",
                 "--out", str(tmp_path / "y.json")])


def test_merge_kinds_and_config(tmp_path):
    doc = json.load(open(FULL_CASES, encoding="utf-8"))
    by = {}
    for x in DT.axial_items(doc, ("pt",)):
        by.setdefault(DT.shard_of(x, 10), []).append(x["item"]["id"])
    cfg = dict(kinds=["pt"], bleed=None, bleed_by_kind={"pt": "stage1"}, sens_bleed=["exit"], sens=[])

    def merge(tag, cfg_k0):
        d = tmp_path / tag
        os.makedirs(d, exist_ok=True)
        for k, ids in by.items():
            json.dump(dict(shard=k, n=len(ids), cases_sha256=DT._sha(FULL_CASES), top50_sha256="FIXTURE", code_sha256="FIXTURE",
                           config=cfg_k0 if k == 0 else cfg, finished_utc="2026-12-04T00:00:00",
                           discs=[_fake_disc(i) for i in ids]), open(d / f"disc_thermal_s{k:02d}.json", "w", encoding="utf-8"))
        return DT.main(["merge", "--cases", FULL_CASES, "--kinds", "pt", "--in", str(d), "--shards", "10",
                        "--out", str(tmp_path / f"{tag}.json")])
    assert merge("ok", cfg) == 0
    r = json.load(open(tmp_path / "ok.json", encoding="utf-8"))
    assert r["completeness"]["expected"] == 50 and r["config"]["bleed_by_kind"] == {"pt": "stage1"}
    assert merge("cfg", dict(cfg, sens_bleed=[])) == 2                                  # разные настройки частей - код 2


@need_ccx
def test_real_pt_disc_stage1_air_is_colder_and_checked():
    """r01 pt (сетка 40×6): воздух за 1-й ступенью холоднее - ступица и обод холоднее, чем при отборе за компрессором; проверка
    давления - в граничных условиях"""
    items, V = _probe()
    x = items["r01_j131:pt_disc"]
    case, v = dict(x["item"]["case"], mesh=dict(nr=40, nz=6)), V[x["variant"]]
    b1 = DT.bc_from_variant(case, v, x["item"]["id"], True, "stage1")
    bx = DT.bc_from_variant(case, v, x["item"]["id"], True)                          # основной источник v1.3 - за компрессором
    assert b1["bleed_source"] == "stage1" and b1["bleed_ok"] and b1["bleed"]["ratio"] > 1.0 and bx["bleed_source"] == "exit"
    assert b1["T_cool_C"] < bx["T_cool_C"] - 100
    s1, sx = DT.solve(case, b1)["summary"], DT.solve(case, bx)["summary"]
    assert s1["T_hub_mid_C"] < sx["T_hub_mid_C"] - 50 and s1["T_rim_mid_C"] < sx["T_rim_mid_C"]
    assert s1["T_hub_mid_C"] > b1["T_cool_C"]                                        # ступица не холоднее воздуха



# --------------------------------------------------------------------------- ревью v1.2: третья оценка давления, флаги, колонки


# FIXTURE: радиальная турбина газогенератора (ступени без T01/T03 - ER и p05 одномерной модели), силовая турбина та же, что у FIXTURE_V
FIXTURE_V_RAD = copy.deepcopy(FIXTURE_V)
FIXTURE_V_RAD["meanline"]["turbine"] = dict(type="радиальная", eta_p=0.85, stages=[dict(ER=1.8, p05=5.5 * DT.P0),
                                                                                  dict(ER=1.8, p05=3.3 * DT.P0)])


def test_pt_inlet_pressure_third_estimate_p05_and_recuperator_back_chain():
    """давление на входе в 1-ю ступень силовой турбины: большее из хода вперёд, хода назад (с рекуператором - 1,02·(1 + dp_gas)·p0,
    как gtu_cycle.recup) и p05 радиальной турбины газогенератора; давление полости для теплоотдачи - прежнее (ход вперёд)"""
    c = DT.stage_static_pressures(FIXTURE_V_RAD, "pt")
    fwd = 9.6 * DT.P0 / (1.8 * 1.8)                                                # ручной расчёт: 2,963·p0
    back = 1.02 * DT.P0 * _r(980.0, 870.0) * _r(870.0, 760.0)                       # 3,184·p0
    assert c["p01_fwd_Pa"] == pytest.approx(fwd) and c["p01_back_Pa"] == pytest.approx(back)
    assert c["p01_p05_Pa"] == pytest.approx(3.3 * DT.P0) and c["p01_Pa"] == pytest.approx(3.3 * DT.P0)
    assert c["p01_governed_by"].startswith("p05") and "p05" in c["p01_basis"]
    f = lambda M: (1 + 0.165 * M * M) ** (1.33 / 0.33)  # noqa: E731
    assert c["p_static_Pa"] == pytest.approx(3.3 * DT.P0 / f(0.7))
    lo = copy.deepcopy(FIXTURE_V_RAD)
    lo["meanline"]["turbine"]["stages"][-1]["p05"] = 3.0 * DT.P0                    # ниже хода назад - не решает
    assert DT.stage_static_pressures(lo, "pt")["p01_Pa"] == pytest.approx(back)
    assert DT.stage_static_pressures(lo, "pt")["p01_governed_by"] == "ход назад"
    assert DT.stage_static_pressures(FIXTURE_V, "pt")["p01_p05_Pa"] is None         # осевая турбина газогенератора - двух ходов
    assert DT.stage_static_pressures(FIXTURE_V_RAD, "turb")["p01_p05_Pa"] is None   # у газогенератора p05 - его собственный выход
    rec = copy.deepcopy(FIXTURE_V)
    rec["recuperator"] = dict(dp_gas_pct=3.5)
    cr = DT.stage_static_pressures(rec, "pt")
    assert cr["p01_back_Pa"] == pytest.approx(back * 1.035) and cr["exhaust_dp_gas"] == pytest.approx(0.035)
    chk0, chk1 = DT.bleed_check(FIXTURE_V, "pt", "stage1"), DT.bleed_check(FIXTURE_V_RAD, "pt", "stage1")
    assert chk1["p_required_Pa"] == pytest.approx(chk0["p_required_Pa"] * 3.3 * DT.P0 / back)   # требуемое растёт с p01
    # давление полости для h - ход вперёд cavity_pressures, от третьей оценки и рекуператора не зависит
    b_rad = DT.bc_from_variant(FIXTURE_CASE, FIXTURE_V_RAD, "FIXTURE_r00:pt_disc")
    assert b_rad["p_cav_Pa"] == pytest.approx(DT.cavity_pressures(FIXTURE_V_RAD)["pt"])
    assert DT.bc_from_variant(FIXTURE_CASE, rec, "FIXTURE_r00:pt_disc")["p_cav_Pa"] == pytest.approx(
        DT.bc_from_variant(FIXTURE_CASE, FIXTURE_V, "FIXTURE_r00:pt_disc")["p_cav_Pa"])
    assert b_rad["p_cav_vs_required"] == pytest.approx(b_rad["p_cav_Pa"] / chk1["p_required_Pa"])


def test_bleed_margin_small_flag():
    """отбор проходит, но p подвода / p треб. < BLEED_MARGIN_SMALL - флаг bleed_margin_small (вердикт не меняет)"""
    chk = DT.bleed_check(FIXTURE_V, "pt", "stage1")
    assert chk["ok"] and not chk["margin_small"] and "bleed_margin_small" not in chk["flags"] and chk["design_point_only"]
    loss = 1.0 - 1.02 * chk["p_required_Pa"] / chk["p_bleed_Pa"]                   # отношение ровно 1,02
    c2 = DT.bleed_check(FIXTURE_V, "pt", "stage1", loss=loss)
    assert c2["ratio"] == pytest.approx(1.02) and c2["ok"] and c2["margin_small"] and "bleed_margin_small" in c2["flags"]
    fail = DT.bleed_check(FIXTURE_V_LOW, "pt", "stage1")
    assert not fail["ok"] and not fail["margin_small"]                              # не проходит - не «на пределе»
    rob = {"pass": True, "pass_min_x2": True}
    v = DT.verdict(rob, True, True)
    assert v["verdict"] == DT.VERDICT_OK and v["bleed_margin_small"] is True
    assert "bleed_margin_small" not in DT.verdict(rob, True)


def test_yield_reference_column_is_reported_not_judged(monkeypatch):
    """пик Мизеса / σ0,2 первой точки таблицы (689 МПа при 20 °C у литого 713C - суррогат IN718): колонка и флаг, вердикт тот же"""
    assert DT.ys_ref(dict(material=dict(ys_MPa=[[20, 689]]))) == (689.0, 20.0)
    assert DT.ys_ref(dict(material="in713c")) == (689.0, 20.0)
    assert DT.ys_ref(dict(material=dict(alloy="IN718"))) == (None, None)
    m = DT.yield_cols(dict(vm_max_MPa=902.9), 689.0)
    assert m["vm_ys_ref_ratio"] == pytest.approx(902.9 / 689.0) and m["peak_above_ys_ref"] is True
    assert DT.yield_cols(dict(vm_max_MPa=None), 689.0)["vm_ys_ref_ratio"] is None
    monkeypatch.setattr(DT, "solve", lambda case, bc, workdir=None: _fake_res())
    monkeypatch.setattr(DT, "_mech", lambda case, workdir: dict(burst_margin_120=1.1, life_local_h=6e4, equilibrium_ok=True,
                                                                 vm_max_MPa=(900.0 if "rimhi" in workdir else 600.0)))
    case = dict(FIXTURE_CASE, material=dict(alloy="IN718", ys_MPa=[[20, 689]]))
    out = DT.run_disc(dict(id="FIXTURE_r00:pt_disc", case=case), None, FIXTURE_V, tempfile.gettempdir())
    r = out["mech"]["robust_solid_purge"]
    assert r["pass"] is True and r["verdict"] == DT.VERDICT_OK                      # текучесть в вердикт не входит
    assert r["vm_max_MPa"] == 900.0 and r["vm_ys_ref_ratio"] == pytest.approx(900.0 / 689.0) and r["peak_above_ys_ref"]
    assert out["mech"]["computed_solid_purge"]["peak_above_ys_ref"] is False and out["ys_ref"]["MPa"] == 689.0
    col = DT.summarize([out])["pt"]["columns"]
    assert col["robust_solid_purge"]["n_peak_above_ys_ref"] == 1 and col["computed_solid_purge"]["n_peak_above_ys_ref"] == 0


def test_sens_and_computed_columns_count_bleed_failure(monkeypatch):
    """r48-подобный вариант (отбор за 1-й ступенью не проходит по давлению): у чувствительностей n_pass - прочность и отбор,
    n_pass_strength - только прочность; у колонок computed_* - n_bleed_fail и n_pass_bleed_ok; pcav_req - давление полости = требуемое"""
    seen = []

    def fake_solve(case, bc, workdir=None):
        seen.append((os.path.basename(workdir or ""), bc["p_cav_Pa"]))
        return _fake_res()
    monkeypatch.setattr(DT, "solve", fake_solve)
    monkeypatch.setattr(DT, "_mech", lambda case, workdir: dict(burst_margin_120=1.1, life_local_h=6e4, equilibrium_ok=True))
    item = dict(id="FIXTURE_r00:pt_disc", case=FIXTURE_CASE)
    out = DT.run_disc(item, None, FIXTURE_V_LOW, tempfile.gettempdir(), sens=DT._sens_spec(["pickup_50", "pcav_req"]),
                      bleed="stage1", sens_bleed=("exit",))
    chk = DT.bleed_check(FIXTURE_V_LOW, "pt", "stage1")
    p_cav = DT.cavity_pressures(FIXTURE_V_LOW)["pt"]
    pc = [p for w, p in seen if w == "FIXTURE_disc_th_s_pcav_req"]
    assert pc == [pytest.approx(chk["p_required_Pa"])] and chk["p_required_Pa"] > p_cav
    assert all(p == pytest.approx(p_cav) for w, p in seen if "pcav" not in w)                 # остальные поля - прежнее давление
    assert out["sens"]["pcav_req"]["mult"] == {"p_cav_Pa": pytest.approx(chk["p_required_Pa"])}
    s = DT.summarize([out])["pt"]
    for tag in ("pickup_50", "pcav_req"):
        e = s["sens"][tag]
        assert e["n"] == 1 and e["n_pass_strength"] == 1 and e["n_bleed_fail"] == 1 and e["n_pass"] == 0 and e["n_pass_min_x2"] == 0
        assert "центральной" in e["what"]
    c = s["columns"]
    assert c["computed_solid_purge"]["n_pass"] == 1 and c["computed_solid_purge"]["n_bleed_fail"] == 1
    assert c["computed_solid_purge"]["n_pass_bleed_ok"] == 0
    assert c["computed_solid_purge_exit"]["n_bleed_fail"] == 0 and c["computed_solid_purge_exit"]["n_pass_bleed_ok"] == 1
    assert "assume200_solid" in c and "n_bleed_fail" not in c["assume200_solid"]
    assert "без проверки давления отбора" in dict(DT.COLUMNS)["computed_solid_purge"]


def test_life_factor_min_rounding_documented():
    """«минимальная ×2»: по точке AMS 5391 множитель 2,007 (та же точка - turb_v2.min_curve_factor()), в расчёте 2,0 - расхождение
    < 1 %; вердикт при 2,007 - summary.factor_sens файла вердикта"""
    f = DT.life_factor_min_spec()
    assert f == pytest.approx(2.0068, abs=1e-3) and abs(f / DT.LIFE_FACTOR_MIN - 1.0) < 0.01
    cfg = DT.run_config(types.SimpleNamespace(kinds="pt", bleed=None, sens_bleed="", sens=""))
    assert cfg["life_factor_min"] == 2.0 and cfg["life_factor_min_spec"] == pytest.approx(f, abs=1e-4)
    assert cfg["margin_small"] == DT.BLEED_MARGIN_SMALL
    assert cfg["verdict_curve"] == "min_x2" and cfg["bleed_by_kind"] == {"pt": "exit"} and cfg["disc_type"]["pt"] == "solid"


JOBS_PT = os.path.join(HERE, "jobs_disc_thermal_pt_bleed1.json")


@pytest.mark.skipif(not os.path.exists(JOBS_PT), reason="нет файла заданий")
def test_jobs_file_pt_bleed1_itself():
    """сам файл заданий: 50 дисков силовой турбины ровно по разу, частей >= 10, флаги команд - из input.config, хэши первой строки
    контейнера - input.code_sha256 и файлы заданий и отбора L1 (они совпадают с файлами на диске), plan - код 0"""
    jobs = json.load(open(JOBS_PT, encoding="utf-8"))
    inp, cfg = jobs["input"], jobs["input"]["config"]
    cases, top50 = os.path.join(DT.REPO, inp["cases"]), os.path.join(DT.REPO, inp["top50"])
    assert DT._sha(cases) == inp["cases_sha256"] and DT._sha(top50) == inp["top50_sha256"]
    items = DT.axial_items(json.load(open(cases, encoding="utf-8")), tuple(cfg["kinds"]))
    S = jobs["estimate"]["shards"]
    assert cfg["kinds"] == ["pt"] and len(items) == 50 == jobs["estimate"]["discs"] and S >= 10
    setups = {tuple(j["container_setup"]) for j in jobs["jobs"]}
    assert len(setups) == 1                                                         # у машин одна и та же проверка
    first = jobs["jobs"][0]["container_setup"][0]
    toks = first.split(" | ")[0].split("' ", 1)[1].split()                          # printf '%s  %s\n' h1 p1 h2 p2 ...
    pinned = {toks[i + 1]: toks[i] for i in range(0, len(toks), 2)}
    assert pinned == dict(inp["code_sha256"], **{inp["cases"]: inp["cases_sha256"], inp["top50"]: inp["top50_sha256"]})
    shards = []
    for j in jobs["jobs"]:
        a = j["command"].split()
        assert a[a.index("--kinds") + 1] == ",".join(cfg["kinds"]) and a[a.index("--shards") + 1] == str(S)
        assert ("--bleed" in a) == bool(cfg["bleed"])
        for flag, key in (("--sens-bleed", "sens_bleed"), ("--sens", "sens")):
            assert (a[a.index(flag) + 1].split(",") if flag in a else []) == cfg[key]
        assert a[a.index("--cases") + 1] == inp["cases"] and a[a.index("--top50") + 1] == inp["top50"]
        shards += [int(x) for x in a[a.index("--shard") + 1].split(",")]
    assert sorted(shards) == list(range(S))
    ids = [x["item"]["id"] for x in items if DT.shard_of(x, S) in shards]
    assert len(ids) == len(set(ids)) == 50
    assert all(p["discs"] == sum(DT.shard_of(x, S) == p["shard"] for x in items) for p in jobs["estimate"]["per_shard"])
    assert jobs["plan_check"]["exit_code"] == 0
    assert inp["final"] == (inp["dirty_vs_head"] == [])                              # черновик, пока рабочая копия не в HEAD


def test_make_jobs_exit_code_follows_plan(tmp_path, monkeypatch):
    """make-jobs --plan-check: runner.py plan по абсолютному пути файла задач; непройденный plan - код 1, пройденный - 0"""
    real = DT.subprocess.run
    calls = []

    def fake_run(cmd, *args, **kw):
        if any(str(c).endswith("runner.py") for c in cmd):
            calls.append(list(cmd))
            return types.SimpleNamespace(returncode=calls_rc[0], stdout="FIXTURE plan\n", stderr="")
        return real(cmd, *args, **kw)
    monkeypatch.setattr(DT.subprocess, "run", fake_run)
    base = ["make-jobs", "--cases", FULL_CASES, "--top50", DT.PROBE_TOP50, "--kinds", "pt", "--t-disc-s", "100", "--t-py-s", "10",
            "--plan-check"]
    for rc_plan, rc_want in ((2, 1), (0, 0)):
        calls_rc = [rc_plan]
        out = tmp_path / f"jobs_{rc_plan}.json"
        assert DT.main(base + ["--out", str(out)]) == rc_want
        j = json.load(open(out, encoding="utf-8"))
        assert j["plan_check"]["exit_code"] == rc_plan and os.path.isabs(calls[-1][3]) and calls[-1][2] == "plan"


# --------------------------------------------------------------------------- v1.3: решение 04.12.2026 (второе окно), d13 закрыт, d14


def test_source_columns_and_disc_type():
    """колонки источника воздуха: основной источник прогона - без суффикса, источник чувствительности - *_<source>, совпавший с основным
    по ступени (computed False) - основные; у итога v1.1 (без поля bleed) основной - за компрессором; тип диска СТ - сплошной (d14)"""
    d = dict(id="FIXTURE_r00:pt_disc", bleed=dict(source="stage1", ok=True),
             bleed_alt=dict(exit=dict(computed=True, ok=True), lowest=dict(computed=False)))
    c = DT.source_columns(d, "exit", "solid")
    assert c["verdict"] == "robust_solid_purge_exit" and c["central"] == "computed_solid_purge_exit" and c["bleed"]["ok"]
    assert c["members"] == ["computed_solid_purge_exit"] + [f"computed_solid_purge_exit_{t}" for t in DT.ENV_TAGS]
    assert DT.source_columns(d, "stage1", "bore")["verdict"] == "robust_bore_purge"
    assert DT.source_columns(d, "lowest", "solid")["verdict"] == "robust_solid_purge"
    v11 = dict(id="FIXTURE_r00:turb_disc")
    assert DT.source_columns(v11)["verdict"] == "robust_solid_purge" and DT.source_columns(v11)["bleed"] is None
    with pytest.raises(KeyError):
        DT.source_columns(v11, "stage1")
    bore_item = dict(case=dict(design=dict(r_bore_over_R=0.2)))
    assert DT.disc_type("pt", bore_item) == "solid" and DT.disc_type("turb", bore_item) == "bore"
    assert DT.disc_type("turb", dict(case=dict(design={}))) == "solid"


def test_file_flags_old_and_new_semantics():
    """проход по прочности из итога: v1.1-v1.2 - pass по типовой, v1.3 (поле curve) - pass по кривой вердикта; отбор не проходит -
    берётся *_strength"""
    assert DT.file_flags({"pass": True, "pass_min_x2": False}) == (True, False)
    assert DT.file_flags({"pass": False, "pass_strength": True, "pass_min_x2": False, "pass_min_x2_strength": True}) == (True, True)
    assert DT.file_flags({"curve": "min_x2", "pass": False, "pass_typical": True, "pass_min_x2": False}) == (True, False)
    assert DT.file_flags({}) == (None, None)


def _fixture_disc_x2(life_c, node, burst=(1.05, 1.03, 1.04), bleed_ok=True):
    """FIXTURE: диск СТ итога прогона с отбором за 1-й ступенью и колонками «за компрессором»; ресурс члена rimhi - по кривой уровня 1
    в узле node (как его пишет disk.py), hx05 - бесконечный"""
    ST = DT._funnel_l2().ST
    life_r, _ = ST.rupture_hours(node["vm_MPa"], node["T_C"], node["dT"])
    crit = DT.criteria()
    mech = {}
    for hole in ("solid", "bore"):
        for sfx in ("", "_exit"):
            base = f"computed_{hole}_purge{sfx}"
            mem = {base: dict(life_local_h=life_c, burst_margin_120=burst[0], equilibrium_ok=True),
                   f"{base}_rimhi": dict(life_local_h=life_r, burst_margin_120=burst[1], equilibrium_ok=True,
                                         life_local_at=dict(r_mm=140.0, z_mm=0.0, T_C=node["T_C"], vm_MPa=node["vm_MPa"])),
                   f"{base}_hx05": dict(life_local_h=None, burst_margin_120=burst[2], equilibrium_ok=True)}
            for m in mem.values():
                DT.judge(m, crit)
            mech.update(mem)
            mech[f"robust_{hole}_purge{sfx}"] = DT.verdict(DT.robust(mem), True)
    return dict(id="FIXTURE_r00:pt_disc", mech=mech, thermal={}, bc=dict(purge=dict(alloy="IN718")),
                bleed=dict(source="stage1", ok=True, ratio=1.4, where="FIXTURE", T_bleed_C=180.0),
                bleed_alt=dict(exit=dict(computed=True, ok=bleed_ok, ratio=2.7 if bleed_ok else 0.9, where="FIXTURE", T_bleed_C=330.0)))


def test_disc_verdict_x2_and_second_way_on_fixture():
    """вердикт диска по итогу (огибающая «за компрессором», «минимальная ×2») и второй способ из сырых полей членов совпадают; ресурс
    члена, который решает, пересчитан в его узле; у порога ×2 - не проходит при прошедшей типовой"""
    crit = DT.criteria()
    node = dict(T_C=486.0, vm_MPa=380.0, dT=-225.0)
    life_r, _ = DT._funnel_l2().ST.rupture_hours(node["vm_MPa"], node["T_C"], node["dT"])
    assert 25000.0 < life_r < 50000.0                     # FIXTURE-узел: типовая проходит, «минимальная ×2» - нет
    d = _fixture_disc_x2(6e5, node)
    v = DT.disc_verdict(d, "pt", "solid", "exit", crit)
    assert v["column"] == "robust_solid_purge_exit" and v["air"] == "exit" and v["type"] == "solid"
    assert v["life_typical_h"] == pytest.approx(life_r) and v["life_min_x2_h"] == pytest.approx(life_r / 2.0)
    assert v["pass"] is False and v["pass_typical"] is True and v["verdict"] == DT.VERDICT_STRENGTH_FAIL
    assert v["verdict_typical"] == DT.VERDICT_OK and v["burst_margin_120"] == 1.03 and v["governs"] == "ресурс"
    assert v["life_governed_by"] == "computed_solid_purge_exit_rimhi" and "минимальная ×2" in v["fails"][0]
    ck = DT.check_disc(d, DT.source_columns(d, "exit", "solid"), crit, node["dT"], v["bleed_ok"])
    assert ck["pass_"] == v["pass"] and ck["life_min_x2_h"] == pytest.approx(v["life_min_x2_h"], rel=1e-12)
    assert ck["burst_margin_120"] == v["burst_margin_120"] and ck["node"]["rel"] < 1e-9 and ck["pass_typical_strength"]
    assert DT.file_flags(d["mech"]["robust_solid_purge_exit"]) == (True, False)
    # отбор за компрессором не проходит по давлению - отдельный вердикт
    vb = DT.disc_verdict(_fixture_disc_x2(6e5, dict(node, T_C=300.0), bleed_ok=False), "pt", "solid", "exit", crit)
    assert vb["pass"] is False and vb["verdict"] == DT.VERDICT_BLEED_FAIL and vb["pass_strength"] is True
    # запас при 120 % ниже порога - решает запас
    vz = DT.disc_verdict(_fixture_disc_x2(6e5, dict(node, T_C=300.0), burst=(1.05, 0.99, 1.04)), "pt", "solid", "exit", crit)
    assert vz["pass"] is False and vz["governs"] == "запас при 120 %" and "запас при 120 %" in vz["fails"][0]


VERDICT_0412 = os.path.join(HERE, "disc_thermal_verdict_0412.json")


@pytest.mark.skipif(not os.path.exists(VERDICT_0412), reason="нет файла вердикта")
def test_verdict_0412_file():
    """итоговый вердикт дисков (решение 04.12, второе окно): входы - те же файлы на диске; ворота пройдены; второй способ без
    расхождений; 50 вариантов: ГГ 45 из 47, СТ 39 из 50, оба диска - 37; каждый вердикт СТ - сплошной, за компрессором, ×2;
    правило прохода пересчитано по строкам; пять ручных примеров"""
    d = json.load(open(VERDICT_0412, encoding="utf-8"))
    for k in ("pt", "gg", "cases"):
        assert DT._sha(os.path.join(DT.REPO, d["inputs"][k]["file"])) == d["inputs"][k]["sha256"]
    assert d["status"] == "оценка" and d["completeness"]["ok"] and all(g["ok"] for g in d["gates"].values())
    assert d["check"]["mismatches"] == [] and d["check"]["n_discs"] == 97 and d["check"]["node_rel_max"] <= DT.NODE_REL_TOL
    assert d["check"]["pt_exit_vs_v11"]["ok"] and d["check"]["pt_exit_vs_v11"]["n"] == 100
    s = d["summary"]
    assert (s["n_variants"], s["n_gg_axial"], s["n_pass_gg"], s["n_pass_pt"], s["n_pass_both"]) == (50, 47, 45, 39, 37)
    assert s["fail_gg"] == ["r40_j1414", "r43_j1559"] and len(s["fail_pt"]) == 11 and s["typical"]["n_pass_both"] == 47
    assert len(s["x2_only"]) == 10 and s["bleed_exit"]["pt"]["n_ok"] == 50 and s["bleed_exit"]["gg"]["n_ok"] == 47
    crit = d["rule"]["criteria"]
    n_both = 0
    for r in d["variants"]:
        pt = r["pt"]
        assert pt["present"] and pt["type"] == "solid" and pt["air"] == "exit" and pt["column"] == "robust_solid_purge_exit"
        for x in (r[k] for k in ("turb", "pt") if r[k].get("present")):
            lx = x["life_min_x2_h"]
            assert lx is None or lx == pytest.approx(x["life_typical_h"] / 2.0, rel=1e-12)
            want = (x["burst_margin_120"] >= crit["burst_120_min"] and (lx is None or lx >= crit["life_h_min"])
                    and x["equilibrium_ok"] and x["bleed_ok"])
            assert x["pass"] == want == x["check"]["pass_"], x["id"]
        n_both += bool(r["pass_both"])
        assert r["pass_both"] == all(r[k]["pass"] for k in ("turb", "pt") if r[k].get("present"))
    assert n_both == 37 and len(d["check"]["examples"]) == DT.N_EXAMPLES
    assert {e["kind"] for e in d["check"]["examples"]} == {"pt", "turb"}
    assert {e["verdict"] for e in d["check"]["examples"]} == {"проходит", "не проходит"}
    # чувствительность к множителю «минимальной ×2»: при 2,0 - тот же вердикт (ворота); 2,007 - точка AMS 5391 без округления
    fs = d["summary"]["factor_sens"]
    assert fs["consistent"] and d["gates"]["factor_sens_consistent"]["ok"]
    by = {x["factor"]: x for x in fs["by_factor"]}
    assert (by[2.0]["n_pass_gg"], by[2.0]["n_pass_pt"], by[2.0]["n_pass_both"]) == (45, 39, 37)
    assert by[round(DT.life_factor_min_spec(), 4)]["n_pass_both"] == 37 and by[1.9]["n_pass_both"] == 37
    assert by[2.1]["n_pass_both"] == 35 and by[2.1]["pass_added"] == []


def _verdict_tampered(tmp_path, edit, name):
    """FIXTURE: копия итога 080b с подменой (edit) одного диска -> команда verdict по ней; возврат: код, файл вердикта"""
    pt = json.load(open(DT.DEF_PT_RESULTS, encoding="utf-8"))
    edit({d["id"]: d for d in pt["discs"]})
    src = tmp_path / f"pt_{name}_FIXTURE.json"
    with open(src, "w", encoding="utf-8") as fh:
        json.dump(pt, fh, ensure_ascii=False)
    out = tmp_path / f"verdict_{name}_FIXTURE.json"
    rc = DT.main(["verdict", "--pt", str(src), "--out", str(out), "--date", "2026-12-04"])
    return rc, json.load(open(out, encoding="utf-8"))


_VERDICT_INPUTS = all(os.path.exists(p) for p in (getattr(DT, "DEF_PT_RESULTS", ""), getattr(DT, "DEF_GG_RESULTS", ""),
                                                   getattr(DT, "DEF_L2_CASES", ""), DT.PROBE_TOP50))


@pytest.mark.skipif(not _VERDICT_INPUTS, reason="нет итогов 080b / v1.1 или заданий L2")
def test_verdict_gate_second_way_catches_pass_mismatch(tmp_path):
    """ворота check_second_way: проход огибающей в файле расходится с пересчётом по членам (FIXTURE: у члена центральной оценки
    r44_j477 СТ равновесие не сошлось, огибающая файла - «сошлось», а записанный проход по прочности - как у пересчёта) - расхождение
    именно «pass», ворота не пройдены, команда verdict - код 2 и статус «неполно»"""
    did = "r44_j477:pt_disc"

    def edit(by):
        m = by[did]["mech"]
        m["computed_solid_purge_exit"]["equilibrium_ok"] = False
        m["robust_solid_purge_exit"].update(pass_strength=False, pass_min_x2_strength=False)    # проход файла - как у пересчёта
    rc, v = _verdict_tampered(tmp_path, edit, "eq")
    g = v["gates"]["check_second_way"]
    assert rc == 2 and v["status"] == "неполно" and not g["ok"] and v["completeness"]["failed"] == ["check_second_way"]
    assert g["mismatches"] == [dict(id=did, what=["pass"])]
    assert v["gates"]["pt_exit_vs_v11"]["ok"]


@pytest.mark.skipif(not _VERDICT_INPUTS, reason="нет итогов 080b / v1.1 или заданий L2")
def test_verdict_gate_pt_exit_vs_v11_catches_shift(tmp_path):
    """ворота pt_exit_vs_v11: колонки «за компрессором» диска СТ в 080b сдвинуты относительно v1.1 (FIXTURE: запас при 120 % всех
    членов и огибающей r44_j477 × 1,001 - согласованно, второй способ расхождения не видит, проход не меняется) - ворота не пройдены,
    команда verdict - код 2"""
    did = "r44_j477:pt_disc"

    def edit(by):
        m = by[did]["mech"]
        for k in ("robust_solid_purge_exit", "computed_solid_purge_exit", "computed_solid_purge_exit_rimhi",
                  "computed_solid_purge_exit_hx05"):
            m[k]["burst_margin_120"] *= 1.001
    rc, v = _verdict_tampered(tmp_path, edit, "shift")
    g = v["gates"]["pt_exit_vs_v11"]
    assert rc == 2 and v["status"] == "неполно" and not g["ok"] and v["completeness"]["failed"] == ["pt_exit_vs_v11"]
    assert g["max_rel"] == pytest.approx(1e-3 / 1.001, rel=1e-6) and v["gates"]["check_second_way"]["ok"]   # |a − b| / max(a, b)
    assert v["summary"]["n_pass_both"] == 37


@pytest.mark.skipif(not os.path.exists(VERDICT_0412), reason="нет файла вердикта")
def test_verdict_command_reproduces_file(tmp_path):
    """команда verdict по тем же входам даёт тот же вердикт (без ccx и AWS, < 1 с)"""
    ref = json.load(open(VERDICT_0412, encoding="utf-8"))
    out = tmp_path / "v.json"
    assert DT.main(["verdict", "--out", str(out), "--date", ref["date"]]) == 0
    got = json.load(open(out, encoding="utf-8"))
    for k in ("summary", "variants", "gates", "check", "rule"):
        assert got[k] == ref[k], k


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-q"]))
