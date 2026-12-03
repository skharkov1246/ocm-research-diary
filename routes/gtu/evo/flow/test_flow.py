#!/usr/bin/env python3
"""Проверки семейства «сети охлаждения» (evo_flow.py, pytest).

  python3 -m pytest -q test_flow.py          # около 1 мин на одном ядре

Корпуса проверок вращения, смешения и слияния частей придуманы (метка FIXTURE в имени и данных): они проверяют
постановку и программу, а не числа KV-3. Сверка с полным решателем — на настоящем случае СА (vascular.py)."""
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
def test_hot_side_equals_vascular():
    pt = V.kv3_point()
    p0, p_in, p_out, N_v = V.ngv_case(pt, pt["T41"])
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


def test_solver_matches_vascular_same_grid():
    """прямые каналы vascular (16 × Ø 0,6 мм) на той же сетке 120 × 70: тот же расход и температура"""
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
def test_life_limit_roundtrip():
    T, ex = EF.T_lim_C(np.array([150.0, 250.0]), "cast")
    life, _ = EF.lmp().life_h_v(np.array([150.0, 250.0]), T)
    assert np.allclose(life, EF.LIFE_H, rtol=1e-6)
    assert not ex.any()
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
    if m["feasible"]:
        assert m["T_max_C"] <= m["T_lim_max_C"] + 0.5 and m["life_min_h"] >= EF.LIFE_H * 0.97
        assert m["bfm"] >= EF.BFM_MIN["ngv"] - 1e-9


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
                a = type("A", (), dict(part=part, n_parts=n_parts, n_islands=n_isl, cases="ngv:1000", evals=ev, workers=1, out=d))
                EF.cmd_part(a)
            arch, rep = EF.merge_parts("ngv", 1000.0, [d], n_isl)
            assert rep["complete"] and rep["received"] == n_isl and rep["evals"] == n_isl * ev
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


def test_jobs_plan_shape():
    d = EF.build_jobs(16, 600, [("ngv", 1000.0), ("blade1", 1000.0)], 0.25)
    assert len(d["jobs"]) >= 10
    names = [j["name"] for j in d["jobs"]]
    assert len(set(names)) == len(names)
    assert all(f"--part {i} " in j["command"] and "--n-parts 16" in j["command"] for i, j in enumerate(d["jobs"]))
    assert all(30 <= j["max_min"] <= 720 for j in d["jobs"])
    assert d["defaults"]["instance_type"] == "c7a.16xlarge"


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
