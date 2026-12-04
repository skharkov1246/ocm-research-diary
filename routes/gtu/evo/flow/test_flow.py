#!/usr/bin/env python3
"""Проверки семейства «сети охлаждения» (evo_flow.py, pytest).

  python3 -m pytest -q -p no:cacheprovider test_flow.py     # около 7 с на общей машине разработки

Корпуса проверок вращения, смешения, слияния частей, сводок и заданий придуманы (метка FIXTURE в имени и данных): они
проверяют постановку и программу, а не числа KV-3. Сверка с полным решателем — на настоящем случае СА (vascular.py)."""
import json
import math
import os
import sys
import tempfile

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import evo_flow as EF       # noqa: E402
import cool_geom as CG      # noqa: E402
import vascular as V        # noqa: E402


# =========================================================================== горячая сторона и решатель против vascular
def test_hot_side_equals_vascular(monkeypatch):
    pt = V.kv3_point()
    p0, p_in, p_out, N_v = V.ngv_case(pt, pt["T41"])
    xs = math.pi * V.A["ngv"]["D_LE"] / 4
    # LE_CAP, F_TU_LE = 1: в зоне кромки x < πD/4 — только цилиндр (не больше закона vascular), вне зоны — закон vascular
    monkeypatch.setattr(EF, "F_TU_LE", 1.0)
    C1 = EF.make_case("ngv", 1000.0)
    pan1 = EF.panel(C1, 120, 70)
    le = pan1["X"] < xs
    assert le.any() and np.max(np.abs(pan1["hg"][~le] / p0.hg[~le] - 1)) < 1e-12
    assert np.all(pan1["hg"][le] <= p0.hg[le] * (1 + 1e-12)) and np.ptp(pan1["hg"][le]) < 1e-9 * pan1["hg"][le].max()
    h_cyl = float(pan1["hg"][0, 0])
    # модель: цилиндр ×F_TU_LE в зоне кромки и в её спаде; вдали от кромки (x > 3·xs) — закон vascular
    monkeypatch.setattr(EF, "F_TU_LE", 1.3)
    C2 = EF.make_case("ngv", 1000.0)
    pan2 = EF.panel(C2, 120, 70)
    assert np.allclose(pan2["hg"][le], 1.3 * h_cyl, rtol=1e-12)
    assert np.all(pan2["hg"] >= pan1["hg"] * (1 - 1e-12))
    far = pan2["X"] > 3 * xs
    assert np.max(np.abs(pan2["hg"][far] / p0.hg[far] - 1)) < 1e-6
    monkeypatch.setattr(EF, "F_TU_LE", 1.0)
    monkeypatch.setattr(EF, "LE_CAP", False)                    # закон vascular как есть
    C = EF.make_case("ngv", 1000.0)
    pan = EF.panel(C, 120, 70)
    assert np.max(np.abs(pan["hg"] / p0.hg - 1)) < 1e-12
    assert np.max(np.abs(pan["Tg"] - p0.Tg)) < 1e-9
    xs = np.linspace(0, C["Lx"], 9)
    assert np.max(np.abs(C["p_ext"](xs) - np.array([p_out(x) for x in xs]))) < 1e-6
    assert C["p_hi"] == pytest.approx(p_in) and C["n_vanes"] == N_v
    pl, pli, plo = V.liner_case(pt)
    Cl = EF.make_case("liner", 1000.0)
    pal = EF.panel(Cl, 100, 60)
    assert np.max(np.abs(pal["Tg"] - pl.Tg)) < 1e-9 and np.max(np.abs(pal["hg"] - pl.hg)) < 1e-9
    assert Cl["p_hi"] == pytest.approx(pli) and Cl["p_te"] == pytest.approx(plo)


def _S_from_vascular(net):
    P = np.array(net.nodes)
    a = np.array([s[0] for s in net.seg]); b = np.array([s[1] for s in net.seg]); d = np.array([s[2] for s in net.seg])
    kind = np.zeros(len(a), int); kind[net.manifold_segs] = 1
    Lg = np.hypot(*(P[b] - P[a]).T)
    outs = np.array(net.outlets)
    return dict(P=P, a=a, b=b, d=d, kind=kind, Lg=Lg, L=np.maximum(Lg, d), A=math.pi * d ** 2 / 4, nn=len(P), ns=len(a),
                outlets=outs, out_seg=np.array([V.seg_into(net)[o] for o in outs]))


def test_solver_matches_vascular_same_grid(monkeypatch):
    """прямые каналы vascular (16 × Ø 0,6 мм) на той же сетке 120 × 70: тот же расход и температура (закон горячей
    стороны — как в vascular, LE_CAP = False, F_TU_LE = 1: проверяется решатель)"""
    monkeypatch.setattr(EF, "LE_CAP", False)
    monkeypatch.setattr(EF, "F_TU_LE", 1.0)
    pt = V.kv3_point()
    p0, p_in, p_out, _ = V.ngv_case(pt, pt["T41"])
    a = V.A["ngv"]
    net = V.net_straight(p0.Lx, p0.H, a["N_straight"], a["d_straight"])
    C = EF.make_case("ngv", 1000.0)
    pan = EF.panel(C, 120, 70)
    W = dict(route="print", k_w=a["k_w"], t_w=a["t_w"], t_skin=a["t_skin"], eps=0.0)
    rv = V.evaluate(p0, net, 1.10e6, p_out, pt["T3"], outer=3)
    rm = EF.solve(C, pan, _S_from_vascular(net), W, 1.10e6, outer=3)
    assert rm["m_c"] == pytest.approx(rv["m_c"], rel=1e-3)
    assert abs(rm["T_max"] - rv["T_max"]) < 1.5
    assert abs(rm["T_mean"] - rv["T_mean"]) < 1.0
    assert abs(rm["Q_gas_W"] - rm["Q_cool_W"]) < 1e-6 * rm["Q_gas_W"]       # баланс тепла сборки


# =========================================================================== вращение, ε-NTU, смешение (FIXTURE)
def _fixture_case(omega=0.0, r0=0.25, H=0.02, Lx=0.02, Tg=1200.0, hg=1e-6):
    """FIXTURE: квадратная панель без нагрева (h_g ≈ 0), подвод — узел 0"""
    return dict(key="FIXTURE", kind="ngv", Lx=Lx, H=H, omega=omega, r0=r0, Tc0=700.0, rad=None, p_te=1.0e6,
                p_ext=lambda x: np.full_like(np.asarray(x, float), 1.0e6), p_hi=1.1e6,
                hg=lambda X, Y: np.full_like(X, hg), Tg=lambda X, Y: np.full_like(X, Tg))


def _radial_channel(H, n=10, d=1.0e-3):
    """FIXTURE: радиальный канал вдоль y от узла 0 (y = 0) до выпуска (y = H)"""
    P = np.stack([np.full(n + 1, 0.5e-3), np.linspace(0, H, n + 1)], 1)
    a = np.arange(n); b = np.arange(1, n + 1)
    dd = np.full(n, d)
    Lg = np.hypot(*(P[b] - P[a]).T)
    return dict(P=P, a=a, b=b, d=dd, kind=np.zeros(n, int), Lg=Lg, L=np.maximum(Lg, dd), A=math.pi * dd ** 2 / 4,
                nn=n + 1, ns=n, outlets=np.array([n]), out_seg=np.array([n - 1]))


def test_rotation_pumping_and_rothalpy_FIXTURE():
    H = 0.03
    S = _radial_channel(H)
    W = dict(route="cast", k_w=22.0, t_w=1.0e-3, t_skin=0.5e-3, eps=0.0)
    C0 = _fixture_case(0.0, H=H)
    C1 = _fixture_case(1500.0, H=H)
    pan = EF.panel(C0, 4, 6)
    r0 = EF.solve(C0, pan, S, W, 1.02e6, outer=2)
    r1 = EF.solve(C1, pan, S, W, 1.02e6, outer=2)
    assert r1["m_c"] > r0["m_c"] > 0                       # накачка наружу увеличивает расход
    # без теплообмена: рост температуры охладителя = ω²(r_вых² − r_вх²)/(2cp)
    cp = float(EF.props(np.array([700.0 + 20]), 1.0e6)["cp"][0])
    dT = 1500.0 ** 2 * ((0.25 + H) ** 2 - 0.25 ** 2) / (2 * cp)
    assert r1["Tc_out"] - 700.0 == pytest.approx(dT, rel=0.03)
    assert abs(r0["Tc_out"] - 700.0) < 1e-3                 # h_g = 1e-6 — почти без нагрева


def test_entu_heating_FIXTURE():
    """стенка почти изотермична (h_g огромный, теплопроводность огромная): выход = T_w + (T_вх − T_w)·exp(−NTU)"""
    H = 0.03
    S = _radial_channel(H, n=12)
    W = dict(route="cast", k_w=1e4, t_w=5e-3, t_skin=1e-7, eps=0.0)
    C = _fixture_case(0.0, H=H, Tg=1000.0, hg=1e7)
    pan = EF.panel(C, 4, 12)
    r = EF.solve(C, pan, S, W, 1.02e6, outer=3)
    Tw = 1000.0
    pr = EF.props(np.array([0.5 * (700 + r["Tc_out"])]), 1.01e6)
    m = r["m_c"]
    D = 1e-3
    Re = 4 * m / (math.pi * D * pr["mu"][0])
    Nu = float(EF.nu_v(np.array([Re]), pr["Pr"][0], 0.0)[0])
    NTU = Nu * pr["k"][0] / D * math.pi * D * H / (m * pr["cp"][0])
    T_an = Tw + (700.0 - Tw) * math.exp(-NTU)
    assert r["Tc_out"] == pytest.approx(T_an, abs=3.0)
    assert abs(r["Q_gas_W"] - r["Q_cool_W"]) < 1e-5 * abs(r["Q_gas_W"])


def test_loop_mixing_energy_balance_FIXTURE():
    """сеть с петлёй (reticulate, печать): баланс газ → стенка = стенка → охладитель; без петель — то же"""
    g = np.full(CG.DIM, 0.5)
    g[CG.GI["arch"]] = 0.9                              # reticulate
    g[CG.GI["loops"]] = 1.0
    g[CG.GI["n_root"]] = 0.5
    g[CG.GI["depth"]] = 0.3
    g[CG.GI["route"]] = 0.5
    p = EF.decode(g)
    net = CG.build("ngv", p)
    assert any(e["kind"] == "link" for e in net.edges)
    C, pan = EF.get_case("ngv", 1000.0)
    S = EF.to_segments(net, min(pan["dx"], pan["dy"]))
    W = EF.wall_params("print", 0.8e-3)
    r = EF.solve(C, pan, S, W, 1.2e6, outer=2)
    assert r["m_c"] > 0
    assert abs(r["Q_gas_W"] - r["Q_cool_W"]) < 1e-6 * abs(r["Q_gas_W"])


# =========================================================================== предел ресурса и напряжения
def test_rotor_corner_h_bounded_and_tlim_edge():
    """рабочая лопатка: h_g угловой ячейки «кромка × корень» не растёт с измельчением (LE_CAP), предел первой строки
    ячеек — на корневой грани (TLIM_EDGE): не выше предела у самого корня"""
    C = EF.make_case("blade1", 1000.0)
    hs, tl = [], []
    for nx, ny in ((40, 26), (80, 52), (160, 104)):
        pan = EF.panel(C, nx, ny)
        hs.append(float(pan["hg"][0, 0]))
        tl.append(float(EF.tlim_field(C, pan, "cast")[0][0, 0]))
    assert max(hs) - min(hs) < 1e-6 * max(hs)
    T_root = float(EF.T_lim_C(EF.rotor_sigma("blade1", np.array([0.0]))[0], "cast")[0][0]) + 273.15
    assert all(abs(t - T_root) < 1e-9 for t in tl)


def test_life_limit_roundtrip():
    T, ex = EF.T_lim_C(np.array([150.0, 250.0]), "cast")
    life, _ = EF.lmp().life_h_v(np.array([150.0, 250.0]), T)
    # предел — по минимальной кривой: типовая кривая даёт при пределе срок LIFE_H × LIFE_FACTOR
    assert EF.LIFE_FACTOR == 2.0
    assert np.allclose(life, EF.LIFE_H * EF.LIFE_FACTOR, rtol=1e-6)
    lm, _ = EF.life_min_h(np.array([150.0, 250.0]), T, "cast")
    assert lm == pytest.approx(EF.LIFE_H, rel=1e-6)            # ресурс в мета — по минимальной кривой
    assert not ex.any()
    # AMS 5391 (литой 713C): 982,2 °C, 151,7 МПа — не менее 30 ч; типовая кривая даёт ≈ 60 ч (отсюда ×2, оценка)
    assert float(EF.lmp().life_h_v(np.array([151.7]), np.array([982.2]))[0][0]) == pytest.approx(60.2, abs=0.5)
    # данные: 815,6 °C — 1000 ч при 303,4 МПа ⇒ 25 000 ч при том же напряжении — холоднее
    assert float(EF.T_lim_C(np.array([303.4]), "cast")[0][0]) < 815.6
    Tp = float(EF.T_lim_C(np.array([150.0]), "print")[0][0])
    assert Tp == pytest.approx(float(T[0]) - 100.0)            # Haynes 282: сдвиг −100 K (make_model, оценка)


def test_rotor_sigma_profile():
    s, s0 = EF.rotor_sigma("blade1", np.linspace(0, 1, 11))
    g = EF.ROTOR["blade1"]
    assert s[0] == pytest.approx(g["sig_c_root_ref"] + g["sig_b_root"], rel=1e-6)
    assert np.all(np.diff(s) <= 1e-9) and s.min() >= EF.SIGMA_STATIC_MPA - 1e-9
    assert abs(s0 / g["sig_c_root_ref"] - 1) < 0.03            # формула против blade_eval — в пределах 3 %


# =========================================================================== геном, маршрут, оценка
def test_decode_routes_and_cast_rules():
    g = np.full(CG.DIM, 0.5)
    seen = set()
    for u in (0.05, 0.5, 0.95):
        g[CG.GI["route"]] = u
        seen.add(EF.decode(g)["route"])
    assert seen == set(EF.ROUTES_EVO)
    g[CG.GI["arch"]] = 0.9; g[CG.GI["loops"]] = 1.0; g[CG.GI["route"]] = 0.05
    p = EF.decode(g)
    net = CG.build("ngv", p)
    assert "cast_loops" in CG.checks(net, "cast")["viol"]


def test_evaluate_baseline_deterministic():
    g = EF.baseline_genomes()[1]                                # литьё: прямые каналы
    r1 = EF.evaluate("ngv", 1000.0, g)
    r2 = EF.evaluate("ngv", 1000.0, g)
    assert r1["fitness"] == r2["fitness"] and np.array_equal(r1["desc"], r2["desc"])
    m = r1["meta"]
    assert m["route"] == "cast" and m["arch"] == "parallel"
    for k in ("x", "T_max_C", "T_mean_C", "T_spread", "dp_kPa", "bfm", "Mach_max", "life_min_h", "viol", "cv"):
        assert k in m
    assert m["feasible"]                                       # базовая литая сеть СА допустима при 1000 °C
    assert m["margin_K"] >= -EF.T_TOL and m["life_min_h"] >= EF.LIFE_H * (1 - 1e-6)   # без допуска: ресурс ≥ 25 000 ч
    assert m["bfm"] >= EF.BFM_MIN["ngv"] - 1e-9
    hole = (m["metering"] or {}).get("d_hole_min_mm")
    assert hole is None or hole >= EF.D_HOLE_MIN * 1e3 - 1e-9


# =========================================================================== острова, части, слияние (FIXTURE-оценщик)
def _fixture_eval(key, T41, g, grid="red", want_field=False):
    """FIXTURE: дешёвая детерминированная оценка вместо теплового расчёта — проверка конвейера островов"""
    g = np.asarray(g, float)
    x = float(0.2 + 4.0 * g[0] * g[1])
    sp_ = float(300.0 * g[2])
    feas = bool(g[3] > 0.3)
    p = EF.decode(g)
    return dict(fitness=-x if feas else -1000.0 - g[3], desc=np.array([float(CG.ARCH.index(p["arch"])),
                float(EF.ROUTES_EVO.index(p["route"])), x, sp_]), objs={}, meta=dict(feasible=feas, arch=p["arch"],
                route=p["route"], x=x))


def test_partition_invariance_and_merge_FIXTURE(monkeypatch):
    monkeypatch.setattr(EF, "evaluate", _fixture_eval)
    n_isl, ev = 4, 40
    with tempfile.TemporaryDirectory() as tmp:
        outs = {}
        for n_parts in (1, 2):
            d = os.path.join(tmp, f"p{n_parts}")
            for part in range(n_parts):
                a = type("A", (), dict(part=part, n_parts=n_parts, n_islands=n_isl, cases="ngv:1000", evals=ev, workers=1, out=d,
                                       verify_k=2))
                EF.cmd_part(a)
            arch, rep = EF.merge_parts("ngv", 1000.0, [d], n_isl)
            assert rep["complete"] and rep["received"] == n_isl and rep["evals"] == n_isl * ev
            vp = rep["verify_parts"]                            # проверки частей на полной сетке собраны поштучно
            assert vp["feasible_red"] == vp["still_feasible_full"] and 0 < vp["n"] <= 2 * n_parts
            assert vp["feasible_red"] == vp["n"]                # в части проверяются только допустимые элиты
            outs[n_parts] = rep["digest"]
        assert outs[1] == outs[2]                               # итог не зависит от деления на части
        # неполнота и чужая конфигурация обнаруживаются
        d2 = os.path.join(tmp, "p2")
        first = sorted(f for f in os.listdir(d2) if f.startswith("part_ngv_1000_"))[0]
        os.remove(os.path.join(d2, first))
        with pytest.raises(ValueError):
            EF.merge_parts("ngv", 1000.0, [d2], n_isl)
        arch, rep = EF.merge_parts("ngv", 1000.0, [d2], n_isl, allow_partial=True)
        assert not rep["complete"] and rep["n_missing"] == 2


def _fixture_archive(n_feas, n_infeas):
    """FIXTURE: архив с n_feas допустимыми и n_infeas недопустимыми элитами в разных ячейках"""
    A = EF.AR.Archive(EF.grid_for("ngv"))
    k = 0
    for i in range(n_feas + n_infeas):
        feas = i < n_feas
        g = np.full(CG.DIM, 0.01 * (i + 1))
        x = 0.2 + 0.4 * (i % 10)
        desc = np.array([float(i % 5), float((i // 5) % 3), x, 10.0 + 50.0 * ((i // 15) % 6)])
        fit = -x if feas else -1000.0 - 0.1 * (i + 1)
        if A.try_add(g, fit, desc, {}, dict(feasible=feas), f"FIXTURE-{k:03d}"):
            k += 1
    return A


def test_elite_pool_prefers_feasible_FIXTURE():
    """пул родителей: при малом числе допустимых — лучшая четверть по приспособленности (все допустимые + наименьшее
    нарушение); при достаточном — все допустимые и только они"""
    A = _fixture_archive(2, 38)
    pool = EF.elite_pool(A, 0.25)
    assert len(pool.G) == 10
    fits = sorted(((e["fitness"], tuple(np.round(e["genome"], 9))) for e in A.elites.values()), reverse=True)[:10]
    assert {f[1] for f in fits} == {tuple(np.round(g, 9)) for g in pool.G}
    A2 = _fixture_archive(20, 20)
    pool2 = EF.elite_pool(A2, 0.25)
    feas = {tuple(np.round(e["genome"], 9)) for e in A2.elites.values() if e["meta"]["feasible"]}
    assert len(pool2.G) == len(feas) and {tuple(np.round(g, 9)) for g in pool2.G} == feas


def test_island_init_seeded():
    """остров 0 — базовые сети как есть; остальные — возмущённые базовые (детерминированно по зерну острова)"""
    base = EF.baseline_genomes()
    g0 = EF.island_init(0, np.random.default_rng(0))
    assert len(g0) == len(base) and all(np.array_equal(a, b) for a, b in zip(g0, base))
    g5a = EF.island_init(5, np.random.default_rng(123))
    g5b = EF.island_init(5, np.random.default_rng(123))
    assert len(g5a) == EF.CONFIG["me"]["n_seed"] * len(base)
    assert all(np.array_equal(a, b) for a, b in zip(g5a, g5b))
    assert all(np.all((g >= 0) & (g <= 1)) for g in g5a) and not np.array_equal(g5a[0], base[0])


def test_jobs_plan_shape_FIXTURE():
    """времена ЦП оценки ниже придуманы (FIXTURE): проверяется форма заданий и формула срока"""
    d = EF.build_jobs(16, 600, [("ngv", 1000.0), ("blade1", 1000.0)], 0.25)
    assert len(d["jobs"]) >= 10
    names = [j["name"] for j in d["jobs"]]
    assert len(set(names)) == len(names)
    assert all(f"--part {i} " in j["command"] and "--n-parts 16" in j["command"] for i, j in enumerate(d["jobs"]))
    assert all(30 <= j["max_min"] <= 720 for j in d["jobs"])
    assert d["defaults"]["instance_type"] == "c7a.16xlarge"
    d2 = EF.build_jobs(12, 2000, [("ngv", 1000.0), ("blade1", 1000.0)], {"ngv": 0.4, "blade1": 0.2}, verify_k=8)
    assert len(d2["jobs"]) == 12 and all("--verify-k 8" in j["command"] for j in d2["jobs"])
    # срок: Σ evals × cpu × 1,6 / 60 + проверка + установка (не меньше 30 мин)
    assert d2["jobs"][0]["max_min"] == int(round(2000 * 0.6 * 1.6 / 60 + 8 * 2 * 3.0 / 60 + 15))


# =========================================================================== дозирование и проверка на полной сетке
def test_meter_independent_of_wall_grid():
    """спрос дозирования считается на своей выборке: при пределе, постоянном по стенке, K выпусков на сокращённой и полной
    сетке совпадают (первая версия считала спрос по ячейкам стенки — расход «у порога» расходился на 13 %)"""
    g = EF.baseline_genomes()[1]
    p = EF.decode(g)
    net = CG.build("ngv", p)
    out = []
    for grid in ("red", "full"):
        C, pan = EF.get_case("ngv", 1000.0, grid)
        S = EF.to_segments(net, min(pan["dx"], pan["dy"]))
        W = EF.wall_params(p["route"], 0.8e-3)
        Tl = EF.tlim_field(C, pan, p["route"])[0]
        lo = EF.p_floor(C, S, float(EF.props(np.array([C["Tc0"]]), C["p_hi"])["rho"][0])) * 1.02
        Ko, info = EF.meter(C, pan, S, W, lo, Tl)
        out.append((S["ns"], Ko))
        assert info["dev_over"] < EF.METER_TOL + 1e-9 or info["iters"] == EF.METER_ITERS
    assert out[0][0] == out[1][0]                              # ломаные литых каналов грубее ячейки — те же отрезки
    assert np.allclose(out[0][1], out[1][1], rtol=1e-9)


def test_verify_and_objective_summaries_FIXTURE(monkeypatch):
    """сводки проверки элит и калибровки целевой величины считают потери поштучно (придуманные числа, FIXTURE)"""
    full = {0: dict(x=1.00, feasible=True), 1: dict(x=1.10, feasible=False), 2: dict(x=0.95, feasible=True)}

    def fake_eval(key, T41, g, grid="red", want_field=False):
        i = int(round(g[0]))
        return dict(meta=dict(full[i], arch="parallel", route="cast", T_max_C=900.0, status="limit", viol={}))
    monkeypatch.setattr(EF, "evaluate", fake_eval)
    els = [dict(uid=f"FIXTURE-{i}", genome=[float(i)] + [0.0] * (CG.DIM - 1),
                meta=dict(x=1.0, feasible=True, arch="parallel", route="cast", T_max_C=899.0)) for i in range(3)]
    summ, rows = EF.verify_elites("ngv", 1000.0, els)
    assert summ["feasible_red"] == 3 and summ["still_feasible_full"] == 2 and summ["lost_on_full"] == ["FIXTURE-1"]
    assert summ["n_red_lower_2pct"] == 0 and summ["dx_rel_max"] == pytest.approx(1.0 / 0.95 - 1)
    rows_obj = [dict(i=0, red=dict(x=1.0, feasible=True, status="limit", T_max_C=900.0, cpu_s=0.1),
                     full=dict(x=1.1, feasible=True, status="limit", T_max_C=901.0, cpu_s=0.3)),
                dict(i=1, red=dict(x=1.0, feasible=True, status="limit", T_max_C=900.0, cpu_s=0.1),
                     full=dict(x=1.0, feasible=False, status="hot", T_max_C=990.0, cpu_s=0.3)),
                dict(i=2, error="FIXTURE")]
    s = EF.obj_summary(rows_obj)
    assert s["n"] == 2 and s["n_err"] == 1 and s["both_feasible"] == 1 and s["red_feasible_full_not"] == 1
    assert s["n_red_lower_2pct"] == 1 and s["status_agree"] == 1


# =========================================================================== правки ревью 04.12.2026 (вечер)
def test_model_constants_pinned():
    """закреплены параметры, которые меняют числа элит: откат любого — правка модели, а не случайность (ревью: мутации
    сеток, METER, BFM_MIN, напряжения, допуска выживали)"""
    assert EF.GRID_RED == {"ngv": (60, 36), "ngv2": (60, 66), "blade1": (80, 52), "blade2": (80, 100), "liner": (68, 40)}
    assert EF.GRID_FULL == {"ngv": (120, 70), "ngv2": (120, 130), "blade1": (160, 104), "blade2": (160, 198),
                            "liner": (100, 60)}
    assert EF.METER is True and EF.LE_CAP is True and EF.TLIM_EDGE is True
    assert EF.BFM_MIN == {"ngv": 0.05, "rotor": 0.05, "liner": 0.005} and EF.MARGIN_MODE == "solution"
    assert EF.SIGMA_STATIC_MPA == 90.0 and EF.K_SIG_ROTOR == 1.0 and EF.LIFE_FACTOR == 2.0 and EF.F_TU_LE == 1.3
    assert EF.D_HOLE_MIN == 0.5e-3 and EF.CD_HOLE == 1.0 and EF.T_TOL == 0.0 and EF.G_TARGET < 0
    assert EF.CONFIG["me"]["feas_frac"] == 0.5 and EF.CONFIG["me"]["seed_sigma"] == (0.03, 0.12)
    # хэш кода покрывает core и disk.py, данные — в конфигурации
    names = {os.path.basename(p) for p in EF.CODE_FILES}
    assert {"evo_flow.py", "cool_geom.py", "vascular.py", "archive.py", "islands.py", "shapes.py", "disk.py"} <= names
    assert set(EF.CONFIG["data_hash"]) == {"frame3", "materials"}
    assert not any("matplotlib" in p for p in EF.PIP)            # частям AWS matplotlib не нужен


def _fake_min_flow_FIXTURE(**over):
    """FIXTURE: итог min_flow с заданными нарушениями (форма поля — сокращённая сетка СА)"""
    nx, ny = EF.GRID_RED["ngv"]

    def f(C, pan, S, W, Tlim, **kw):
        n_out = len(S["outlets"])
        r = dict(p_floor=9.0e5, bfm_avail=0.3, metering=None, bfm_min=0.05, p_in=1.0e6, m_c=1e-4,
                 Ts=np.asarray(Tlim) - 5.0, T_max=1000.0, T_min=900.0, T_mean=950.0, T_spread=100.0, T_std=10.0,
                 Tc_out=800.0, Q_cool_W=100.0, Q_gas_W=100.0, Mach_max=0.3, mo=np.full(n_out, 1e-5), po=np.full(n_out, 9e5),
                 hyd_res=1e-9, Re_max=1e4, bfm_stat=0.1, bfm_node=0.05, feasible_T=True, feasible_bfm=True,
                 status="limit", g=-5.0, g_bfm=-0.05)
        r.update(over)
        if "dT" in over:
            r["Ts"] = np.asarray(Tlim) + over["dT"]
            r["g"] = over["dT"]
        return r
    return f


@pytest.mark.parametrize("over,keys", [
    (dict(), set()),
    (dict(dT=0.0), set()),                                       # ровно на пределе — допустимо (допуска нет)
    (dict(dT=0.05), {"T"}),                                      # выше предела на 0,05 K — недопустимо
    (dict(Mach_max=0.51), {"mach"}),
    (dict(feasible_bfm=False, g_bfm=0.01), {"bfm"}),
    ("ingest", {"ingestion"}),
])
def test_evaluate_constraints_FIXTURE(monkeypatch, over, keys):
    g = EF.baseline_genomes()[1]
    if over == "ingest":
        base = _fake_min_flow_FIXTURE()

        def f(C, pan, S, W, Tlim, **kw):
            r = base(C, pan, S, W, Tlim)
            r["mo"] = r["mo"].copy(); r["mo"][0] = -1e-6
            return r
        monkeypatch.setattr(EF, "min_flow", f)
    else:
        monkeypatch.setattr(EF, "min_flow", _fake_min_flow_FIXTURE(**over))
    m = EF.evaluate("ngv", 1000.0, g)["meta"]
    geo = {k for k in m["viol"] if k not in ("T", "mach", "bfm", "ingestion", "solver")}
    assert not geo                                               # базовая литая сеть СА изготовима
    assert set(m["viol"]) == keys and m["feasible"] == (not keys)


def test_metering_hole_limit():
    """дозирование: K выпуска не больше (d/D_HOLE_MIN)^4/Cd², отверстие не меньше 0,5 мм (ревью: 0,11–0,15 мм)"""
    g = EF.baseline_genomes()[1]
    p = EF.decode(g)
    net = CG.build("blade1", p)
    C, pan = EF.get_case("blade1", 1000.0)
    S = EF.to_segments(net, min(pan["dx"], pan["dy"]))
    W = EF.wall_params(p["route"], 1.2e-3)
    Tl = EF.tlim_field(C, pan, p["route"])[0]
    Kmx = EF.k_max_outlets(S)
    d = S["d"][S["out_seg"]]
    assert np.allclose(Kmx, np.clip((d / 0.5e-3) ** 4, 1.0, EF.K_OUT_MAX))
    Ko, info = EF.meter(C, pan, S, W, EF.p_floor(C, S) * 1.05, Tl)
    assert np.all(Ko <= Kmx * (1 + 1e-12)) and np.all(Ko >= EF.K_OUT)
    assert info["d_hole_min_mm"] >= 0.5 - 1e-9
    assert np.all(EF.hole_d(S, Ko) >= 0.5e-3 * (1 - 1e-12))
    # накачка в дозировании учтена: без вращения подбор другой
    C0 = dict(C, omega=0.0)
    Ko0, _ = EF.meter(C0, pan, S, W, EF.p_floor(C, S) * 1.05, Tl)
    assert not np.allclose(Ko, Ko0)


def test_margin_static_with_solution_density_FIXTURE():
    """запас против заброса: давление подвода с накачкой до радиуса выпуска при консервативной плотности из расчёта —
    выпуск дальше от оси, чем подвод: плотность наименьшая (наибольшая температура охладителя, наименьшее давление газа)"""
    H = 0.03
    S = _radial_channel(H)
    W = dict(route="cast", k_w=22.0, t_w=1.0e-3, t_skin=0.5e-3, eps=0.0)
    C = _fixture_case(1500.0, H=H, Tg=1200.0, hg=2000.0)
    pan = EF.panel(C, 4, 6)
    r = EF.solve(C, pan, S, W, 1.02e6, outer=2)
    assert r["m_c"] > 0
    # p_floor без расхода: итерация плотности при Tc0 + 100 K и давлении порога
    pf = EF.p_floor(C, S)
    dr2 = (0.25 + H) ** 2 - 0.25 ** 2
    rho = float(EF.props(np.array([800.0]), pf)["rho"][0])
    assert pf == pytest.approx(1.0e6 - rho * 1500.0 ** 2 * dr2 / 2, rel=1e-5)        # 4 итерации плотности
    assert r["bfm_stat"] >= r["bfm_node"]                        # узловой запас ниже: трение и выпуск
    # наименьшая плотность — у наиболее горячего охладителя: накачка в запасе не больше, чем при Tc0
    rho_c0 = float(EF.props(np.array([700.0]), 1.0e6)["rho"][0])
    assert r["bfm_stat"] <= (1.02e6 + rho_c0 * 1500.0 ** 2 * dr2 / 2) / 1.0e6 - 1


def test_min_flow_meets_margin_and_limit():
    """наименьший расход у допустимой сети: T_пов ≤ T_пред без допуска и запас против заброса ≥ BFM_MIN"""
    g = EF.baseline_genomes()[1]
    p = EF.decode(g)
    net = CG.build("blade1", p)
    C, pan = EF.get_case("blade1", 1000.0)
    S = EF.to_segments(net, min(pan["dx"], pan["dy"]))
    W = EF.wall_params(p["route"], 1.2e-3)
    Tl = EF.tlim_field(C, pan, p["route"])[0]
    r = EF.min_flow(C, pan, S, W, Tl)
    assert r["status"] in ("limit", "margin", "floor")
    assert r["g"] <= EF.T_TOL and r["bfm_stat"] >= EF.BFM_MIN["rotor"] - 1e-9 and r["feasible_bfm"]


def test_min_flow_bounds_states():
    """слой A калибровки: поиск по тепловому пределу в заданных границах давления (как full_vascular) — состояния hot /
    floor / limit; при limit T_max в найденной точке равен пределу с точностью поиска"""
    g = EF.baseline_genomes()[1]
    p = EF.decode(g)
    net = CG.build("ngv", p)
    C, pan = EF.get_case("ngv", 1000.0)
    S = EF.to_segments(net, min(pan["dx"], pan["dy"]))
    W = EF.wall_params(p["route"], 1.2e-3)
    lo, hi = EF.p_floor(C, S) * 1.05, C["p_hi"]
    T_hi = EF.solve(C, pan, S, W, hi, outer=2)["T_max"]
    T_lo = EF.solve(C, pan, S, W, lo, outer=2)["T_max"]
    assert T_lo > T_hi + 5.0
    assert EF.min_flow_bounds(C, pan, S, W, T_hi - 1.0, lo, hi)["status"] == "hot"
    r_f = EF.min_flow_bounds(C, pan, S, W, T_lo + 1.0, lo, hi)
    assert r_f["status"] == "floor" and r_f["p_in"] == lo
    T_mid = 0.5 * (T_hi + T_lo)
    r = EF.min_flow_bounds(C, pan, S, W, T_mid, lo, hi)
    assert r["status"] == "limit" and lo < r["p_in"] < hi
    assert abs(EF.solve(C, pan, S, W, r["p_in"], outer=2)["T_max"] - T_mid) < 0.05 * (T_lo - T_hi)


def test_run_island_seeding_and_feasible_pool_FIXTURE(monkeypatch):
    """остров 1 начинает с island_init(1, rng) (возмущённые базовые); у потомков доля feas_frac — от elite_pool
    (ревью: откат посева и kf = 0 тесты не ловили)"""
    seen, pools, kids = [], [], []
    monkeypatch.setattr(EF, "evaluate", lambda key, T41, g, grid="red", want_field=False:
                        (seen.append(np.asarray(g, float).copy()), _fixture_eval(key, T41, g))[1])
    orig_pool, orig_mc = EF.elite_pool, EF.AR.make_children

    def pool(archive, top_q):
        pools.append(top_q)
        return orig_pool(archive, top_q)

    def mc(rng, source, k, *a, **kw):
        kids.append((type(source).__name__, k))
        return orig_mc(rng, source, k, *a, **kw)
    monkeypatch.setattr(EF, "elite_pool", pool)
    monkeypatch.setattr(EF.AR, "make_children", mc)
    me = EF.CONFIG["me"]
    n_ev = 96
    EF.run_island(1, "ngv", 1000.0, n_ev)
    salt = f"{EF.CONFIG['run_key']}|ngv|1000"
    init = EF.island_init(1, EF.IS.rng_for(EF.CONFIG["base_seed"], 1, salt))
    assert len(init) == me["n_seed"] * len(EF.baseline_genomes())
    assert all(np.allclose(a, np.clip(b, 0, 1)) for a, b in zip(seen[:len(init)], init))
    batches = [k for k in kids if k[0] == "_Pool"]
    assert pools and len(batches) == len(pools)
    assert all(k == int(round(me["feas_frac"] * me["batch"])) for _, k in batches[:-1])   # последний пакет бывает короче
    assert 0 < batches[-1][1] <= int(round(me["feas_frac"] * me["batch"]))
    assert sum(k for _, k in kids) + max(me["batch"], int(me["init_frac"] * n_ev)) >= n_ev - me["batch"]


def test_verify_and_gallery_use_full_grid(monkeypatch):
    """итоговые числа и галерея — на проверочной сетке (ревью: откат на сокращённую не ловился)"""
    grids = []

    def rec(key, T41, g, grid="red", want_field=False):
        grids.append(grid)
        raise RuntimeError("FIXTURE stop")
    monkeypatch.setattr(EF, "evaluate", rec)
    el = dict(uid="FIXTURE-0", genome=list(EF.baseline_genomes()[1]), meta=dict(x=1.0, feasible=True))
    with pytest.raises(RuntimeError):
        EF.verify_elites("ngv", 1000.0, [el])
    with pytest.raises(RuntimeError):
        EF.render_gallery("ngv", 1000.0, [el], os.devnull)
    assert grids == ["full", "full"]


def test_verify_summary_counts_low_FIXTURE():
    rows = [dict(uid="FIXTURE-a", feasible_red=True, feasible_full=True, dx_rel=-0.03, T_max_red_C=900.0, T_max_full_C=901.0),
            dict(uid="FIXTURE-b", feasible_red=True, feasible_full=True, dx_rel=-0.019, T_max_red_C=900.0, T_max_full_C=900.0),
            dict(uid="FIXTURE-c", feasible_red=True, feasible_full=False, T_max_red_C=900.0, T_max_full_C=905.0)]
    s = EF.verify_summary(rows)
    assert s["n_red_lower_2pct"] == 1 and s["n_lost_on_full"] == 1 and s["dx_rel_min"] == pytest.approx(-0.03)


def _write_part_FIXTURE(path, key, T41, part, n_parts, n_islands, islands, code="FIXTURE-code", cfg=None, digest_salt=""):
    """FIXTURE: файл части с пустым архивом и манифестом островов"""
    A = EF.AR.Archive(EF.grid_for(key))
    g = np.full(CG.DIM, 0.1 + 0.01 * part)
    A.try_add(g, -1.0 - 0.01 * part, np.array([0.0, 0.0, 1.0 + 0.1 * part, 10.0]), {}, dict(feasible=True),
              f"FIXTURE-{part:03d}")
    man = [dict(island=i, seed=i, evals=10, config_hash=cfg or EF.config_hash(), code_hash=code,
                digest=f"FIXTURE-d{i}{digest_salt}") for i in islands]
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(dict(case=key, T41_C=T41, part=part, n_parts=n_parts, n_islands=n_islands, islands=man,
                       config_hash=cfg or EF.config_hash(), code_hash=code, verify=None, archive=A.to_dict()), f)


def test_merge_parts_lost_and_consistency_FIXTURE():
    """слияние частей: попытки _lost (прерывание спота) пропускаются; повтор части с тем же отпечатком — один раз; с
    другим отпечатком, чужая конфигурация, два хэша кода, неверное число островов, чужие острова — ошибка"""
    with tempfile.TemporaryDirectory() as tmp:
        run = os.path.join(tmp, "runs", "RID")
        for p in range(3):
            _write_part_FIXTURE(os.path.join(run, f"flow-p{p:03d}", f"part_ngv_1000_{p:03d}.json"), "ngv", 1000.0, p, 3, 6,
                                [p, p + 3])
        # раннер кладёт снятую попытку в runs/<run_id>/_lost/a1/<задача>/ — она не должна попасть в слияние
        _write_part_FIXTURE(os.path.join(run, "_lost", "a1", "flow-p001", "part_ngv_1000_001.json"), "ngv", 1000.0, 1, 3, 6,
                            [1, 4], digest_salt="-other")
        arch, rep = EF.merge_parts("ngv", 1000.0, [run], 6)
        assert rep["complete"] and rep["parts"] == 3 and rep["evals"] == 60
        # повтор задачи с тем же содержимым — берётся один раз
        _write_part_FIXTURE(os.path.join(tmp, "copy", "part_ngv_1000_001.json"), "ngv", 1000.0, 1, 3, 6, [1, 4])
        arch, rep = EF.merge_parts("ngv", 1000.0, [run, os.path.join(tmp, "copy")], 6)
        assert rep["complete"] and rep["parts_skipped_same"] == 1 and rep["evals"] == 60 and rep["duplicates_same"] == 2
        # тот же номер острова с другим отпечатком — ошибка
        _write_part_FIXTURE(os.path.join(tmp, "other", "part_ngv_1000_001.json"), "ngv", 1000.0, 1, 3, 6, [1, 4],
                            digest_salt="-x")
        with pytest.raises(ValueError):
            EF.merge_parts("ngv", 1000.0, [run, os.path.join(tmp, "other")], 6)
        # неверное --n-islands: острова 4, 5 — чужие, итог не полный
        with pytest.raises(ValueError):
            EF.merge_parts("ngv", 1000.0, [run], 4)
        _, rep = EF.merge_parts("ngv", 1000.0, [run], 4, allow_partial=True)
        assert not rep["complete"] and rep["foreign"] == [4, 5] and rep["n_islands_mismatch"]
    for kw in (dict(cfg="FIXTURE-cfg"), dict(code="FIXTURE-code2")):
        with tempfile.TemporaryDirectory() as tmp:
            for p in range(2):
                _write_part_FIXTURE(os.path.join(tmp, f"part_ngv_1000_{p:03d}.json"), "ngv", 1000.0, p, 2, 2, [p],
                                    **(kw if p == 1 else {}))
            with pytest.raises(ValueError):
                EF.merge_parts("ngv", 1000.0, [tmp], 2)


def test_jobs_groups_and_cpu_sections_FIXTURE():
    """задания по группам случаев; время ЦП — наибольшее из всех разделов файла итогов (проба 1200 °C тоже)"""
    res = dict(cases={"ngv_1000": dict(case="ngv", timing=dict(cpu_s_per_eval=0.40))},
               probe_T41_1200=dict(cases={"ngv_1200": dict(case="ngv", timing=dict(cpu_s_per_eval=0.55)),
                                          "blade2_1200": dict(case="blade2", timing=dict(cpu_s_per_eval=0.50))}))
    cpu = EF.cpu_from_results(res, {})
    assert cpu == {"ngv": 0.55, "blade2": 0.50}
    cases = [("ngv", 1000.0), ("blade2", 1200.0), ("ngv", 1200.0)]
    d = EF.build_jobs(10, 100, cases, cpu, groups=[[("ngv", 1000.0)], [("blade2", 1200.0), ("ngv", 1200.0)]])
    assert len(d["jobs"]) == 20 and len({j["name"] for j in d["jobs"]}) == 20
    for p in range(10):
        cs = [j["command"].split("--cases ")[1].split()[0] for j in d["jobs"] if f"--part {p} " in j["command"]]
        assert sorted(",".join(cs).split(",")) == sorted(["ngv:1000", "blade2:1200", "ngv:1200"])
    g1 = [j for j in d["jobs"] if j["name"].endswith("-g1")][0]
    assert g1["max_min"] == int(max(30, round(100 * (0.50 + 0.55) * 1.6 / 60 + 8 * 2 * 3.0 / 60 + 15)))
    with pytest.raises(ValueError):
        EF.build_jobs(10, 100, cases, cpu, groups=[[("ngv", 1000.0)]])
