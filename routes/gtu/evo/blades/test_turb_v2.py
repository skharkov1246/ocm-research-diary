#!/usr/bin/env python3
"""Проверки турбины v2 (turb_v2.py, turb_v2_ccx.py, evo_turb_v2.py, make_jobs_turb_v2.py) — pytest.

  python3 -m pytest -q test_turb_v2.py          # около 1–2 мин; CalculiX не нужен
Выдуманные наборы (архивы на тестовой функции, части прогонов, хэши) помечены FIXTURE. Проверки ограничений из решения
владельца (ресурс каждой лопатки и диска, σ при 120 %, разрушение диска, Mw3t) — подменой пределов: снятая проверка видна
сразу (ревью 04.12: мутанты без таких тестов проходили все 14 тестов)."""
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


# =========================================================================== модель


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


def test_disk_margin_from_calibration(T2):
    d = json.load(open(T2.CAL_JSON, encoding="utf-8"))
    m = max([1.0] + [d[k]["life_ratio_fast_to_ccx_range"][1] for k in ("check", "loo") if d[k].get("life_ratio_fast_to_ccx_range")])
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
    G = [rng.random(len(T2.GENES_T2)) for _ in range(60)]
    for g in G:
        r = T2.evaluate(g, "simple")
        assert np.isfinite(r["f"])
        if r["feasible"]:
            assert all(np.isfinite(s["Mw3_tip"]) and np.isfinite(s["life_h"]) for s in r["meta"]["stages"])
    r20 = T2.evaluate(G[20], "simple")                     # тот самый случай (K2, 4 ступени)
    assert not r20["feasible"] and "сверх класса" in r20["meta"]["why"]
    assert max(r20["meta"]["x_rot"] + r20["meta"]["x_ngv"]) <= T2.X_ITER_CAP + 1e-12


def test_seeds_still_feasible(T2):
    """затравка (turb_v2_seeds.json) допустима в текущей модели с тем же f в обе стороны (до 04.12 — только «не хуже») и с
    записанными запасами; ограничения решения владельца выполнены явно"""
    import evo_turb_v2 as E
    import funnel_l1 as FL
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    assert len(d["seeds"]) >= 4 and d["how"] and d["why"] and d["starts"]
    margin = T2.disk_life_margin()
    for s in d["seeds"]:
        r = T2.evaluate(T2.upgrade_genome(s["g"]), "simple")
        assert r["feasible"], s["id"]
        m = r["meta"]
        assert m["cool"] == s["cool"] and m["nst"] == s["nst"]
        assert abs(r["f"] - s["f"]) <= 1e-6, s["id"]
        assert m["sig120_max"] == pytest.approx(s["sig120_max"], abs=1e-6) and m["Mw3_tip_last"] == pytest.approx(s["Mw3_tip_last"], abs=1e-6)
        st = m["stages"]
        assert min(x["life_h"] for x in st) >= T2.LIFE_H and min(x["disk_life_h"] for x in st) >= margin * T2.LIFE_H
        assert max(x["Mw3_tip"] for x in st) <= FL.MW3_MAX and min(x["disk_burst"] for x in st) >= T2.BURST_MIN
        assert m["sig120_max"] <= 1.0
    assert len(E.seeds_v2("turb2")) == len(d["seeds"]) and E.seeds_v2("comp2k") == []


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
    """без продувки обода (горячее поле диска) затравка теряет допустимость по ресурсу диска (снятая проверка ресурса диска —
    тест падает)"""
    import evo_turb_v2 as E
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    n_hot = 0
    for s in d["seeds"]:
        r = T2.evaluate(T2.upgrade_genome(s["g"]), "simple", disk_field="hot")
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
    assert d["check"]["n_unsafe"] == 0 and d["loo"]["n_unsafe"] == 0
    assert d["n_profiles"] >= 10 and d["n_errors"] == 0
    ktab, kpeak = T2.disk_ktable()
    assert ktab is not None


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


def test_job_files_valid():
    """файлы задач: ≥ 10 частей, раннер их принимает (без AWS)"""
    sys.path.insert(0, os.path.join(GTU, "platform", "aws"))
    import runner
    for name, n_min in (("jobs_evo_turb_v2.json", 10), ("jobs_turb_v2_ccx_cal.json", 10), ("jobs_turb_v2_ccx_elites.json", 10)):
        p = os.path.join(HERE, name)
        if not os.path.exists(p):
            pytest.skip(f"{name} ещё не собран (make_jobs_turb_v2.py)")
        jobs = runner.load_jobs(p)
        assert len(jobs) >= n_min and len({j.name for j in jobs}) == len(jobs)
    d = json.load(open(os.path.join(HERE, "jobs_turb_v2_ccx_cal.json"), encoding="utf-8"))
    n = int(d["jobs"][0]["command"].split("--n ")[1].split()[0])
    assert n >= 48 and "--mesh 320 48" in d["jobs"][0]["command"]
    e = json.load(open(os.path.join(HERE, "jobs_turb_v2_ccx_elites.json"), encoding="utf-8"))
    assert all("test -f" in j["command"] and "|| exit 2" in j["command"] for j in e["jobs"])
    i = json.load(open(os.path.join(HERE, "jobs_evo_turb_v2.json"), encoding="utf-8"))
    assert all("--smt-scale" in j["command"] for j in i["jobs"])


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
