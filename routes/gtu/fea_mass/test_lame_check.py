#!/usr/bin/env python3
"""lame_check.py - вердикт серии l3_lame (поправка Ламе) по слитому итогу 3D. Все итоги здесь - FIXTURE (числа придуманные,
правило 18). Два вопроса раздельно (правка круга 4): физика - сетка fine (yr·(1 + conv)) с допуском колеса TOL + |mesh_term| +
|ball_fine|, калибровка - замеренный множитель сетки base (k_hub_check). Случаи: пики по формуле Ламе (подтверждена), без влияния
отверстия (отвергнута), зеркальный - сетка fine следует Ламе, а base недоразрешает отверстие при s = 1 (физика подтверждена, в
калибровку - множитель base), с несошедшейся сеткой («не решено», колесо вне калибровки - вне сводного), со сдвигом сетки base между
s (решает fine), с ошибкой сетки от отверстия (conv(1) ≠ conv(s < 1)), неразличимый (допуск колеса >= D_no), качественное
расхождение сеток, края допуска колеса (шар fine), без данных, без воспроизведения s = 1, с пиком на ободе или сместившимся пиком
(не решено); осреднение по шару (lame_avg). Формула - та же, что у калибровки L1 v3.5 (calib_l1_from_3d.lame_mises).
Запуск: python3 -m pytest -q test_lame_check.py
"""
import gzip
import json
import math
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lame_check as LC              # noqa: E402

RB = 0.0085                          # FIXTURE: r_отв при s = 1, м
RP = 0.0190                          # FIXTURE: r пика ступицы, м
R2 = 0.2400                          # FIXTURE
ZB = 0.1000                          # FIXTURE: z задней грани
RAV = 0.0055                         # FIXTURE: радиус осреднения пика (post3d R_av_m)


def _L(s, rb=RB, rp=RP):
    """формула Ламе по Мизесу, записанная в проверке независимо от lame_check"""
    return math.sqrt(1.0 + 3.0 * (s * rb / rp) ** 4)


def _variant(j, s, yr, r_peak=RP, conv=0.02, same=True, status="ok", r_bore=None, z=ZB, n_avg=5, R_av=RAV):
    """FIXTURE: вариант итога fea_mass merge с одной деталью comp2 (conv None - сетки fine нет)"""
    at = dict(r=r_peak, z=z, T_C=150.0)
    hub = dict(yield_ratio_avg=yr, yield_at=at, at=at if same else dict(r=r_peak * 1.3, z=0.05, T_C=150.0), vm_peak_avg_MPa=700.0,
               n_avg_elems=n_avg)
    mesh = dict(r_bore=(s * RB) if r_bore is None else r_bore, r2=R2, n_nodes=40000, double_sided=False, z_back=ZB)
    part = dict(id="comp2", status=status, mesh=mesh, static=dict(steps=[dict(rpm_frac=1.0, R_av_m=R_av, regions=dict(hub=hub))]))
    if s != 1.0:
        mesh.update(r_bore_ref=RB, core_bore_scale=s)
        part["bore_scale"] = dict(scale=s, excl_r=2 * RB, hub_own=dict(yield_ratio_avg=yr * 1.05, yield_at=dict(r=2 * s * RB)))
    cv = {} if conv is None else dict(comp2=dict(vm_hub_avg=conv, fine=dict(n_nodes=100000)))
    return dict(j=j, key=f"w_s{round(100 * s):03d}", parts=[part], conv=cv)


def _cases(wheels, calib_used=True):
    """FIXTURE: файл случаев серии - wheels {имя: (yr источника, r_пика, conv источника)}"""
    cs = []
    for i, (w, (yr, rp, cv)) in enumerate(wheels.items()):
        src = dict(run="FIXTURE", key=w, part="comp2", yr=yr, r_peak=rp, r_bore=RB, conv_hub=cv, r2=R2, z_peak=ZB, z_back=ZB,
                   back_face=True, double_sided=False, R_av_m=RAV,
                   calib_used=calib_used if not isinstance(calib_used, dict) else calib_used[w])
        for s in (1.0, 0.5, 0.25):
            cs.append(dict(j=1000 * (i + 1) + round(100 * s), key=f"{w}_s{round(100 * s):03d}", core_bore_scale=s, lame_src=src))
    return dict(cases=cs)


def _results(cases, yr_fn, **kw):
    out = []
    for c in cases["cases"]:
        s = c["core_bore_scale"]
        y = yr_fn(c["lame_src"]["key"], s)
        if y is not None:
            out.append(_variant(c["j"], s, y, **(kw.get(c["lame_src"]["key"], {}).get(s, {}))))
    return dict(variants=out, code_sha="FIXTURE")


Y0 = 1.10                            # FIXTURE: yr ступицы без отверстия
SS = (1.0, 0.5, 0.25)
RB2, RAV2 = 0.0093, 0.0015           # FIXTURE: колесо с большим отверстием (L(1) 1,083, пик у края исключения 2·r_отв) и малым шаром


def _one(yb, cv, rb=RB, rp=RP, rav=RAV, name="a", calib_used=True):
    """FIXTURE: одно колесо - файл случаев и итог по {s: yr base} и {s: conv}; источник s = 1 - те же yr и conv"""
    src = dict(run="FIXTURE", key=name, part="comp2", yr=yb[1.0], r_peak=rp, r_bore=rb, conv_hub=cv[1.0], r2=R2, z_peak=ZB, z_back=ZB,
               back_face=True, double_sided=False, R_av_m=rav, calib_used=calib_used)
    cs = dict(cases=[dict(j=round(100 * s), key=f"{name}_s{round(100 * s):03d}", core_bore_scale=s, lame_src=src) for s in SS])
    vs = []
    for c in cs["cases"]:
        s = c["core_bore_scale"]
        v = _variant(c["j"], s, yb[s], r_peak=rp, conv=cv[s], R_av=rav)
        v["parts"][0]["mesh"].update(r_bore=s * rb, **({} if s == 1.0 else dict(r_bore_ref=rb)))
        vs.append(v)
    return cs, dict(variants=vs, code_sha="FIXTURE")


def _fit_dev(y, L):
    """отклонение правила, записанное в проверке независимо: yr_0 по s < 1 против yr(1)/L(1)"""
    yfit = sum(y[s] * L[s] for s in SS[1:]) / sum(L[s] ** 2 for s in SS[1:])
    return yfit / (y[1.0] / L[1.0]) - 1.0


def _ball_fine(rb=RB, rp=RP, rav=RAV):
    """dev точного Ламе при осреднении по шару сетки fine (0,65·R_av) - смещение, которое входит в допуск колеса"""
    return _fit_dev({s: LC.lame_avg(s, rb, rp, 0.65 * rav, 2 * rb) for s in SS}, {s: _L(s, rb, rp) for s in SS})


def test_lame_formula_same_as_calibration():
    assert LC.lame(1.0, RB, RP) == pytest.approx(_L(1.0), rel=1e-12)
    assert LC.lame(0.5, RB, RP) == pytest.approx(_L(0.5), rel=1e-12)
    assert LC.lame(1.0, 0.0085425, 0.019141) == pytest.approx(1.05784, abs=5e-6)   # l1_calib_3d.json: l3_v33:r04_j3/comp2
    assert LC.lame(1.0, 0.02, 0.01) == pytest.approx(2.0)                           # пик не ближе края: r = r_отв, √(1 + 3)
    try:
        sys.path.insert(0, os.path.join(os.path.dirname(HERE), "funnel"))
        import calib_l1_from_3d as CAL
    except Exception as e:                                                          # noqa: BLE001
        pytest.skip(f"calib_l1_from_3d не импортируется: {e}")
    for s in (1.0, 0.5, 0.25):
        assert LC.lame(s, RB, RP) == pytest.approx(CAL.lame_mises(RP, s * RB), rel=1e-12)


def test_fine_ball_ratio_from_mesh_levels():
    """шар осреднения сетки fine - FINE_RAV_K от base: post3d R_av = R_AV_H·h_лопатки своего уровня, h_лопатки = k_blade·толщина"""
    try:
        import geom3d as G
        import post3d as PO
    except Exception as e:                                                          # noqa: BLE001
        pytest.skip(f"geom3d/post3d не импортируются: {e}")
    lv = G.A["levels"]
    assert LC.FINE_RAV_K == pytest.approx(lv["fine"]["k_blade"] / lv["base"]["k_blade"], rel=1e-12) and PO.R_AV_H > 0


def test_confirmed_when_3d_follows_lame():
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02), b=(1.2 * _L(1.0), RP, 0.02)))
    res = _results(cs, lambda w, s: (Y0 if w == "a" else 1.2) * _L(s))
    d = LC.check(res, cs)
    assert d["verdict"] == "подтверждена" == d["physics"]["verdict"] and d["counts"]["подтверждена"] == 2
    for r in d["wheels"]:
        assert abs(r["dev_base"]) < 1e-9 and abs(r["dev_fine"]) < 1e-9 and r["basis"] == dict(physics="fine", calibration="base")
        assert r["factor_measured"] == pytest.approx(_L(1.0), rel=1e-5) and r["bore_effect_ratio"] == pytest.approx(1.0, abs=1e-3)
        assert r["per_s"]["0.25"]["n_avg_elems"] == 5 and r["scope"] == dict(double_sided=False, back_face={"1": True, "0.5": True, "0.25": True})
        assert r["consistency"]["ok"] and r["repro"]["conv"]["ok"] and not r["excluded"] and r["reading"] == LC.READ_OK
        assert r["calibration"]["applicable"] and r["calibration"]["factor_measured"] == r["factor_measured"]
        assert r["physics"]["tol"] == pytest.approx(LC.TOL + abs(_ball_fine()), rel=1e-4)            # mesh_term = 0
    d = LC.check(_results(cs, lambda w, s: (Y0 if w == "a" else 1.2) * _L(s), a={0.5: dict(z=ZB - 0.002)}), cs)   # пик не на грани
    a = d["wheels"][0]
    assert d["verdict"] == "не решено" and a["verdict"] == "не решено" and a["scope"]["back_face"]["0.5"] is False
    assert a["peak_moved"]["off_back_face"] == ["0.5"] and any("задней грани" in x for x in a["why"])
    assert not a["calibration"]["applicable"]


def test_rejected_when_bore_has_no_effect():
    cs = _cases(dict(a=(Y0, RP, 0.02)))
    d = LC.check(_results(cs, lambda w, s: Y0), cs)                                 # yr от s не зависит, conv постоянен
    [r] = d["wheels"]
    assert d["verdict"] == "отвергнута" and r["verdict"] == "отвергнута" and r["reading"] == LC.READ_REJ
    d_no = _L(1.0) * sum(_L(s) for s in (0.5, 0.25)) / sum(_L(s) ** 2 for s in (0.5, 0.25)) - 1.0
    assert r["dev_base"] == pytest.approx(d_no, rel=1e-5) and r["dev_fine"] == pytest.approx(d_no, rel=1e-5)
    assert r["no_effect_dev"] == pytest.approx(d_no, rel=1e-5) and r["physics"]["resolvable"]
    assert r["dev_fine"] > r["physics"]["tol"] and r["factor_measured"] == pytest.approx(sum(_L(s) ** 2 for s in (0.5, 0.25)) / sum(_L(s) for s in (0.5, 0.25)), rel=1e-5)
    # отверстие не влияет на сетке fine, а base при s = 1 недоразрешает отверстие на 2 % (conv(1) 0,02, conv(s < 1) 0) - тоже отвергнута
    yf = Y0 * 1.02
    cs, res = _one({s: (Y0 if s == 1.0 else yf) for s in SS}, {s: (0.02 if s == 1.0 else 0.0) for s in SS})
    [r] = LC.check(res, cs)["wheels"]
    assert r["verdict"] == "отвергнута" and r["dev_fine"] == pytest.approx(d_no, rel=1e-5) and r["dev_base"] > r["dev_fine"]


def test_tolerance_edges_include_fine_ball():
    """края допуска колеса TOL + |mesh_term| + |ball_fine| (mesh_term = 0 - conv постоянен): dev_fine = ±(TOL + 0,5·ball_fine) -
    подтверждена (без шара fine было бы отвергнута), ±(TOL + ball_fine + 0,001) - отвергнута"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    bf = abs(_ball_fine())
    assert bf > 1e-3
    for dev, verdict in ((LC.TOL + 0.5 * bf, "подтверждена"), (-(LC.TOL + 0.5 * bf), "подтверждена"),
                         (LC.TOL + bf + 1e-3, "отвергнута"), (-(LC.TOL + bf + 1e-3), "отвергнута")):
        d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (1.0 + dev if s < 1 else 1.0)), cs)
        [r] = d["wheels"]
        assert d["verdict"] == verdict and r["dev_fine"] == pytest.approx(dev, rel=1e-5), dev
        assert r["physics"]["tol_parts"] == dict(tol=LC.TOL, mesh_term_abs=pytest.approx(0.0, abs=1e-12), ball_fine=pytest.approx(bf, rel=1e-4))


def test_one_rejected_wheel_rejects_series():
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02), b=(Y0, RP, 0.02)))
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) if w == "a" else Y0), cs)
    assert d["verdict"] == "отвергнута" and d["counts"] == {"подтверждена": 1, "отвергнута": 1, "не решено": 0}


def test_unconverged_never_switches_to_fine():
    """r26-подобное колесо (FIXTURE): base следует Ламе точно, пик fine от отверстия не зависит (conv(s) = σ_fine/σ_base(s) − 1,
    σ_fine постоянна; conv(1) = −0,4285, как r26_j53). |conv| > CONV_LIM: «не решено», множитель base неприменим, колесо вне
    калибровки - вне сводного вердикта"""
    yb = {s: 1.1732 / _L(1.0) * _L(s) for s in (1.0, 0.5, 0.25)}
    conv = {s: 0.57149 * yb[1.0] / yb[s] - 1.0 for s in yb}                      # FIXTURE
    kw = dict(u={s: dict(conv=conv[s]) for s in yb})
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02), u=(yb[1.0], RP, conv[1.0])), calib_used=dict(a=True, u=False))
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) if w == "a" else yb[s], **kw), cs)
    a, u = d["wheels"]
    assert a["verdict"] == "подтверждена" and not a["excluded"]
    assert u["verdict"] == "не решено" and u["excluded"] and u["unconverged"] == ["1", "0.5", "0.25"]
    assert any("сетка не сошлась" in x for x in u["why"]) and abs(u["dev_base"]) < 1e-9 and not u["calibration"]["applicable"]
    assert u["fine"]["dev"] > LC.TOL                                                 # fine - справочно: по нему вышло бы иначе
    assert d["verdict"] == "подтверждена" and d["excluded"] == ["FIXTURE:u/comp2"]
    cs2 = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02), u=(yb[1.0], RP, conv[1.0])))      # то же колесо в калибровке - блокирует
    d2 = LC.check(_results(cs2, lambda w, s: Y0 * _L(s) if w == "a" else yb[s], **kw), cs2)
    assert d2["wheels"][1]["verdict"] == "не решено" and not d2["wheels"][1]["excluded"] and d2["verdict"] == "не решено"
    # прежний FIXTURE: пик base при s = 1 завышен, conv −0,43 только у s = 1 - тоже «не решено», а не пересчёт на fine
    cs3 = _cases(dict(a=(Y0 * _L(1.0) / 0.57, RP, -0.43)))
    cv3 = {1.0: -0.43, 0.5: -0.05, 0.25: -0.04}                                      # FIXTURE
    [r] = LC.check(_results(cs3, lambda w, s: Y0 * _L(s) / (1.0 + cv3[s]), a={s: dict(conv=c) for s, c in cv3.items()}), cs3)["wheels"]
    assert r["verdict"] == "не решено" and r["unconverged"] == ["1"] and not r["calibration"]["applicable"]
    assert r["physics"]["ref_verdict"] == "подтверждена"                             # fine следует Ламе, но |conv| > CONV_LIM


def test_mesh_offset_fine_decides():
    """FIXTURE: физика - Ламе точно, сетка fine верна (yr_fine = C·L(s)), а сетка base при s < 1 даёт на off меньше, чем при s = 1
    (conv(1) = −2 %, conv(s < 1) = 0,98/(1 − off) − 1). Физику решает fine: off = 2,1 % - подтверждена, base переоценивает
    отверстие (dev_base −0,021 за TOL) - в калибровку множитель base; off = 0,5 % - подтверждена, base в допуске"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, -0.02)))

    def run(off):
        cv = {s: (-0.02 if s == 1.0 else 0.98 / (1.0 - off) - 1.0) for s in (1.0, 0.5, 0.25)}
        res = _results(cs, lambda w, s: Y0 * _L(s) * (1.0 if s == 1.0 else 1.0 - off), a={s: dict(conv=c) for s, c in cv.items()})
        return LC.check(res, cs)["wheels"][0]
    r = run(0.021)
    assert r["verdict"] == "подтверждена" and r["consistency"]["ok"] and r["reading"] == LC.READ_OVER
    assert r["dev_base"] == pytest.approx(-0.021, rel=1e-6) and abs(r["dev_fine"]) < 1e-9
    assert r["consistency"]["mesh_term"] == pytest.approx(0.98 / 0.979 - 1.0 + 0.02, rel=1e-5)
    assert r["factor_measured"] == pytest.approx(_L(1.0) / 0.979, rel=1e-5) and r["calibration"]["base_within_tol"] is False
    r = run(0.005)
    assert r["verdict"] == "подтверждена" and r["reading"] == LC.READ_OK and r["calibration"]["base_within_tol"]


def test_bore_dependent_mesh_error_confirms():
    """FIXTURE (числа r_отв, r_пика, yr, R_av и conv - как у lame_src колёс калибровки): base следует Ламе в точке, conv(1) - как у
    источника, conv(s < 1) = 0 / 0,005 / 0,01 - подтверждена у всех колёс; без влияния отверстия и с постоянным conv - отвергнута.
    Колесо с большим отверстием (RB2) и conv(1) 0,035: dev_fine −0,034 подтверждает только с |mesh_term| в допуске"""
    src = {"r04": (1.1701, 0.019141, 0.0085425, 0.018166, 0.0055129), "r21": (1.1774, 0.019864, 0.0093312, 0.026139, 0.0072859),
           "r45": (1.1692, 0.019395, 0.0088938, 0.0040593, 0.0057886)}
    for name, (yr, rp, rb, c1, rav) in src.items():
        L = {s: _L(s, rb, rp) for s in SS}
        for c_low in (0.0, 0.005, 0.01):
            cs, res = _one({s: yr / L[1.0] * L[s] for s in SS}, {s: (c1 if s == 1.0 else c_low) for s in SS}, rb, rp, rav, name)
            d = LC.check(res, cs)
            [r] = d["wheels"]
            assert d["verdict"] == "подтверждена" and r["consistency"]["ok"], (name, c_low, r["why"])
            assert r["consistency"]["mesh_term"] == pytest.approx(c_low - c1, abs=1e-9)
            assert r["fine"]["dev"] == pytest.approx((1.0 + c_low) / (1.0 + c1) - 1.0, rel=1e-4)      # dev_fine ≈ dev_base + mesh_term
            assert r["physics"]["tol"] == pytest.approx(LC.TOL + abs(c_low - c1) + abs(_ball_fine(rb, rp, rav)), rel=1e-4)
        cs, res = _one({s: yr for s in SS}, {s: c1 for s in SS}, rb, rp, rav, name)
        assert LC.check(res, cs)["verdict"] == "отвергнута", name
    L = {s: _L(s, RB2, RP) for s in SS}
    cs, res = _one({s: Y0 * L[s] for s in SS}, {s: (0.035 if s == 1.0 else 0.0) for s in SS}, RB2, RP, RAV2)
    [r] = LC.check(res, cs)["wheels"]
    assert r["verdict"] == "подтверждена" and r["physics"]["resolvable"] and r["dev_fine"] == pytest.approx(1 / 1.035 - 1, rel=1e-6)
    assert abs(r["dev_fine"]) > LC.TOL + abs(_ball_fine(RB2, RP, RAV2))            # без |mesh_term| в допуске - отвергнута


def test_mirror_fine_follows_lame():
    """зеркальный случай проверки круга 3 (FIXTURE на числах lame_src колёс калибровки): сошедшаяся сетка fine следует Ламе (в точке,
    по шару fine, каждая сетка по своему шару), base при s = 1 недоразрешает отверстие на conv(1) источника, conv(s < 1) = 0. Физика -
    подтверждена у всех; dev_base = +conv(1); у r21 (+0,026 > TOL) - «Ламе верна; base недооценивает отверстие»; калибровка - множитель
    base (k_yr = k_yr_raw / factor_measured base): у r21 k_yr выше общего k_hub - пересобрать"""
    src = {"r04": (1.1701, 0.019141, 0.0085425, 0.018166, 0.0055129, 1.2396), "r21": (1.1774, 0.019864, 0.0093312, 0.026139, 0.0072859, 1.2509),
           "r45": (1.1692, 0.019395, 0.0088938, 0.0040593, 0.0057886, 1.2431)}
    for name, (yr, rp, rb, c1, rav, kraw) in src.items():
        L = {s: _L(s, rb, rp) for s in SS}
        Lf = {s: LC.lame_avg(s, rb, rp, 0.65 * rav, 2 * rb) for s in SS}
        Lb = {s: LC.lame_avg(s, rb, rp, rav, 2 * rb) for s in SS}
        yf1 = yr * (1.0 + c1)
        c0 = {s: (c1 if s == 1.0 else 0.0) for s in SS}
        worlds = dict(point=({s: (yr if s == 1.0 else yf1 / L[1.0] * L[s]) for s in SS}, c0),
                      ball=({s: (yr if s == 1.0 else yf1 / Lf[1.0] * Lf[s]) for s in SS}, c0))
        fo = {s: yf1 / Lf[1.0] * Lf[s] for s in SS}
        bo = {s: (yr if s == 1.0 else fo[s] * Lb[s] / Lf[s]) for s in SS}
        worlds["own_ball"] = (bo, {s: (c1 if s == 1.0 else fo[s] / bo[s] - 1.0) for s in SS})
        for world, (yb, cv) in worlds.items():
            cs, res = _one(yb, cv, rb, rp, rav, name)
            cal = dict(k_hub=1.1932, k_hub_from="FIXTURE:ti/comp2", l3_gate=dict(k_hub_l3raw=1.2653, decision_code="c", solid_wheels=[
                dict(wheel=f"FIXTURE:{name}/comp2", factor=L[1.0], used=True, k_yr_raw=kraw, k_yr=kraw / L[1.0])]))   # FIXTURE
            d = LC.check(res, cs, calib=cal)
            [r] = d["wheels"]
            assert d["verdict"] == "подтверждена" and r["physics"]["resolvable"] and r["consistency"]["ok"], (name, world, r["why"])
            fb = yb[1.0] / (sum(yb[s] * L[s] for s in SS[1:]) / sum(L[s] ** 2 for s in SS[1:]))
            assert r["factor_measured"] == pytest.approx(fb, rel=1e-5) and r["calibration"]["factor_measured"] == r["factor_measured"]
            kh = d["calibration"]["k_hub_check"]
            [kw] = kh["wheels"]
            assert kw["k_yr_measured"] == pytest.approx(kraw / fb, rel=1e-4) and kw["physics"] == "подтверждена"
            assert kh["changed"] is (kraw / fb > 1.1932) and kh["k_hub_l3raw"] == 1.2653 and kh["k_hub_l3raw_changed"] is False
            assert ("пересобрать калибровку" in d["calibration"]["action"]) is kh["changed"]
            if world == "point":
                assert r["dev_base"] == pytest.approx(c1, rel=1e-6) and abs(r["dev_fine"]) < 1e-9
                assert r["reading"] == (LC.READ_UNDER if c1 > LC.TOL else LC.READ_OK)
                assert kh["changed"] is (name == "r21")
    assert "в калибровку factor_measured base" in LC.READ_UNDER and "отвергнута" not in LC.READ_UNDER


def test_fine_within_base_outside_confirms():
    """FIXTURE: fine - Ламе с отклонением +0,032 (в допуске колеса TOL + 0,02 + шар fine), base при s = 1 недоразрешает на 2 %, поэтому
    dev_base +0,053 - за допуском колеса; физику решает fine - подтверждена, «base недооценивает отверстие»"""
    yf = {s: Y0 * _L(s) * (1.032 if s < 1 else 1.0) for s in SS}
    cs, res = _one({s: (yf[s] / 1.02 if s == 1.0 else yf[s]) for s in SS}, {s: (0.02 if s == 1.0 else 0.0) for s in SS})
    [r] = LC.check(res, cs)["wheels"]
    assert r["dev_fine"] == pytest.approx(0.032, rel=1e-6) and r["dev_base"] == pytest.approx(1.032 * 1.02 - 1.0, rel=1e-6)
    assert abs(r["dev_base"]) > r["physics"]["tol"] >= abs(r["dev_fine"]) and r["physics"]["resolvable"] and r["consistency"]["ok"]
    assert r["verdict"] == "подтверждена" and r["reading"] == LC.READ_UNDER


def test_unresolvable_mesh_term_undecided():
    """FIXTURE: зеркальный случай с conv(1) 0,04 (fine - Ламе, base при s = 1 ниже на 4 %): допуск колеса 0,02 + 0,04 + шар fine не
    меньше D_no 0,056 - сетка не различает Ламе и «отверстие не влияет»: «не решено», множитель base при этом применим"""
    yf1 = Y0 * _L(1.0) * 1.04
    cs, res = _one({s: (Y0 * _L(1.0) if s == 1.0 else yf1 / _L(1.0) * _L(s)) for s in SS}, {s: (0.04 if s == 1.0 else 0.0) for s in SS})
    [r] = LC.check(res, cs)["wheels"]
    assert r["verdict"] == "не решено" and not r["physics"]["resolvable"] and r["physics"]["ref_verdict"] == "подтверждена"
    assert r["consistency"]["ok"] and any("не различает" in x for x in r["why"]) and len(r["why"]) == 1
    assert r["calibration"]["applicable"] and r["physics"]["tol"] >= r["no_effect_dev"]


def test_qualitative_mesh_disagreement_undecided():
    """FIXTURE: base следует Ламе, а на сетке fine отверстие не влияет (yr_fine постоянен, conv(s) = C/yr_base(s) − 1 до 0,058) -
    «не решено» (сетки расходятся качественно; заодно |conv| > CONV_PHYS и неразличимо); наоборот (base без влияния, fine - Ламе) - тоже.
    Колесо с большим отверстием: доля Ламе base ≈ 0,6, fine ≈ 0,2, |conv| <= 0,032 - различимо (допуск < D_no), fine отвергала бы Ламе,
    но сетки расходятся качественно - «не решено» и только по этой причине"""
    yb = {s: Y0 * _L(s) for s in SS}
    cv = {s: yb[1.0] / yb[s] - 1.0 for s in yb}
    cs = _cases(dict(a=(yb[1.0], RP, cv[1.0])))
    [r] = LC.check(_results(cs, lambda w, s: yb[s], a={s: dict(conv=c) for s, c in cv.items()}), cs)["wheels"]
    assert r["verdict"] == "не решено" and any("расходятся качественно" in x for x in r["why"])
    assert r["consistency"]["bore_effect_base"] >= LC.BORE_MID and r["consistency"]["bore_effect_fine"] <= LC.BORE_LO
    cv2 = {s: yb[s] / Y0 - 1.0 for s in yb}                                          # base постоянен, fine - Ламе
    cs2 = _cases(dict(a=(Y0, RP, cv2[1.0])))
    [r] = LC.check(_results(cs2, lambda w, s: Y0, a={s: dict(conv=c) for s, c in cv2.items()}), cs2)["wheels"]
    assert r["verdict"] == "не решено" and any("расходятся качественно" in x for x in r["why"]) and not r["consistency"]["ok"]
    L = {s: _L(s, RB2, RP) for s in SS}
    cs, res = _one({s: Y0 * (1 + 0.6 * (L[s] - 1)) for s in SS},
                   {s: (1 + 0.2 * (L[s] - 1)) / (1 + 0.6 * (L[s] - 1)) - 1.0 for s in SS}, RB2, RP, RAV2)
    [r] = LC.check(res, cs)["wheels"]
    assert r["physics"]["resolvable"] and r["physics"]["ref_verdict"] == "отвергнута" and not r["consistency"]["ok"]
    assert r["verdict"] == "не решено" and len(r["why"]) == 1 and "расходятся качественно" in r["why"][0]


def test_conv_above_phys_limit_undecided_but_calibration_applies():
    """FIXTURE: |conv| 0,06 у s = 0,5 (больше CONV_PHYS 0,05, меньше CONV_LIM 0,15) - физика «не решено», множитель base применим и
    входит в k_hub_check"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (1.019 if s < 1 else 1.0), a={0.5: dict(conv=0.06)}), cs, calib=_calib())
    [r] = d["wheels"]
    assert r["verdict"] == "не решено" and r["conv_wide"] == ["0.5"] and r["unconverged"] == [] and len(r["why"]) == 1
    assert "поправка первого порядка" in r["why"][0] and r["calibration"]["applicable"]
    kh = d["calibration"]["k_hub_check"]
    assert [w["wheel"] for w in kh["wheels"]] == ["FIXTURE:a/comp2"] and kh["wheels"][0]["physics"] == "не решено"
    assert kh["changed"] and "пересобрать калибровку" in d["calibration"]["action"] and d["physics"]["action"].startswith("физика: не решено")


def test_peak_moved_undecided():
    """FIXTURE (r45-подобное колесо): Ламе точно при s = 1, при s < 1 наибольший yr ступицы ушёл на r = 0,12 м (с задней грани, на 4 %
    выше yr_0) - не «Ламе отвергнута», а «не решено»: пик сместился; замеренный множитель не применяется"""
    rb, rp = 0.0088938, 0.019395
    cs = dict(cases=[dict(j=round(100 * s), key=f"m_s{round(100 * s):03d}", core_bore_scale=s,
                          lame_src=dict(run="FIXTURE", key="m", part="comp2", yr=1.1 * _L(1.0, rb, rp), r_peak=rp, r_bore=rb,
                                        conv_hub=0.004, calib_used=True)) for s in (1.0, 0.5, 0.25)])
    vs = []
    for c in cs["cases"]:
        s = c["core_bore_scale"]
        if s == 1.0:
            v = _variant(c["j"], s, 1.1 * _L(1.0, rb, rp), r_peak=rp, conv=0.004)
        else:
            v = _variant(c["j"], s, 1.1 * 1.04, r_peak=0.12, conv=0.004, z=ZB - 0.02)
        v["parts"][0]["mesh"].update(r_bore=s * rb, **({} if s == 1.0 else dict(r_bore_ref=rb)))
        vs.append(v)
    d = LC.check(dict(variants=vs), cs)
    [r] = d["wheels"]
    assert d["verdict"] == "не решено" and r["verdict"] == "не решено" and not r["calibration"]["applicable"]
    assert r["peak_moved"]["r"] == ["0.5", "0.25"] and r["peak_moved"]["off_back_face"] == ["0.5", "0.25"]
    assert any("пик сместился" in x for x in r["why"]) and d["calibration"]["k_hub_check"] is None
    cs1 = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))                                   # на задней грани, сдвиг 1,2·R_av и 0,8·R_av
    for k, moved in ((1.2, ["0.25"]), (0.8, [])):
        rps = {1.0: RP, 0.5: RP, 0.25: RP + k * RAV}
        [r] = LC.check(_results(cs1, lambda w, s: Y0 * _L(s, rp=rps[s]), a={s: dict(r_peak=x) for s, x in rps.items()}), cs1)["wheels"]
        assert r["peak_moved"]["r"] == moved and r["peak_moved"]["off_back_face"] == []
        assert r["verdict"] == ("не решено" if moved else "подтверждена")
    vs[1]["parts"][0]["static"]["steps"][0].pop("R_av_m")                           # R_av у s < 1 не нужен, у s = 1 - нужен
    assert LC.check(dict(variants=vs), cs)["wheels"][0]["peak_moved"]["r"] == ["0.5", "0.25"]
    vs[0]["parts"][0]["static"]["steps"][0].pop("R_av_m")
    assert any("нет R_av_m" in x for x in LC.check(dict(variants=vs), cs)["wheels"][0]["why"])


def test_aggregate_excluded_and_calib_unknown():
    """FIXTURE: (a) все колёса вне сводного (calib_used false, |conv| > 0,15) - «не решено», а не «подтверждена»; (b) calib_used не
    указан (None) и |conv| > 0,15 - колесо не исключается и блокирует серию"""
    yb = {s: 1.1732 / _L(1.0) * _L(s) for s in (1.0, 0.5, 0.25)}
    kw = dict(u={s: dict(conv=-0.43) for s in yb}, v={s: dict(conv=-0.43) for s in yb})
    cs = _cases(dict(u=(yb[1.0], RP, -0.43), v=(yb[1.0], RP, -0.43)), calib_used=False)
    d = LC.check(_results(cs, lambda w, s: yb[s], **kw), cs)
    assert d["excluded"] == ["FIXTURE:u/comp2", "FIXTURE:v/comp2"] == d["physics"]["excluded"] and d["verdict"] == "не решено"
    assert LC.aggregate([]) == "не решено"
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02), u=(yb[1.0], RP, -0.43)), calib_used=dict(a=True, u=None))
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) if w == "a" else yb[s], u=kw["u"]), cs)
    assert d["wheels"][1]["calib_used"] is None and not d["wheels"][1]["excluded"] and d["excluded"] == []
    assert d["verdict"] == "не решено" and d["wheels"][0]["verdict"] == "подтверждена"


def _calib(k_yr_raw=1.2396, factor=None, k_hub=1.1932, used=True):
    """FIXTURE: калибровка L1 (k_hub общий, одно цельное колесо оценки FIXTURE:a/comp2, k_hub_l3raw, решение c)"""
    factor = _L(1.0) if factor is None else factor
    return dict(k_hub=k_hub, k_hub_from="FIXTURE:ti/comp2",
                l3_gate=dict(k_hub_l3raw=1.2653, decision_code="c",
                             solid_wheels=[dict(wheel="FIXTURE:a/comp2", factor=factor, used=used, k_yr_raw=k_yr_raw, k_yr=k_yr_raw / factor)]))


def test_k_hub_check_on_confirmed():
    """FIXTURE: подтверждена в допуске, но замеренный множитель base поднимает k_yr колеса выше общего k_hub - пересобрать калибровку"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    cal = _calib()
    thr = cal["k_hub"] / (cal["l3_gate"]["solid_wheels"][0]["k_yr"]) - 1.0              # dev_base, выше которого колесо задаёт k_hub
    for dev, changed in ((0.005, False), (0.019, True)):
        d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (1.0 + dev if s < 1 else 1.0)), cs, calib=cal)
        kh = d["calibration"]["k_hub_check"]
        assert d["verdict"] == "подтверждена" and kh["changed"] is changed and (dev > thr) is changed and kh["basis"] == "base"
        [w] = kh["wheels"]
        assert w["k_yr_measured"] == pytest.approx(1.2396 / d["wheels"][0]["factor_measured"], rel=1e-4)
        assert w["dev_sets_k_hub"] == pytest.approx(thr, rel=1e-5) and w["dev_base"] == pytest.approx(dev, rel=1e-5)
        assert ("пересобрать" in d["action"]) is changed and d["action"].startswith("физика: поправка Ламе")
        assert kh["k_hub_l3raw"] == 1.2653 and kh["k_hub_l3raw_changed"] is False and kh["l3_gate_decision"] == "c"
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (1.03 if s < 1 else 1.0), a={0.25: dict(z=ZB - 0.01)}), cs, calib=cal)
    assert d["wheels"][0]["verdict"] == "не решено" and d["calibration"]["k_hub_check"]["wheels"] == []
    assert not d["calibration"]["k_hub_check"]["changed"] and "не менять" in d["calibration"]["action"]
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (1.019 if s < 1 else 1.0)), cs, calib=_calib(used=False))
    assert d["calibration"]["k_hub_check"]["wheels"] == [] and not d["calibration"]["k_hub_check"]["changed"]   # колесо не в калибровке
    cs = _cases(dict(a=(Y0, RP, 0.02)))
    d = LC.check(_results(cs, lambda w, s: Y0), cs, calib=cal)                          # отверстие не влияет
    assert d["verdict"] == "отвергнута" and d["calibration"]["k_hub_check"]["changed"] and "замеренным множителем" in d["action"]
    d = LC.check(_results(cs, lambda w, s: Y0), cs, calib=_calib(k_yr_raw=1.0))        # отвергнута, k_hub не меняется - пересобрать
    assert not d["calibration"]["k_hub_check"]["changed"] and "пересобрать калибровку" in d["calibration"]["action"]
    assert "k_hub_check не выполнен" in LC.action_calib("подтверждена", None) and LC.action_physics("не решено").startswith("физика: не решено")


def test_lame_avg_ball():
    """осреднение по шару: объём весов - объём шара; малый шар - множитель в точке; без отверстия - 1; квадратура сходится и совпадает
    с Монте-Карло (FIXTURE: зерно 11); у точного поля Ламе dev > 0; шар fine (0,65·R_av) - меньше смещение"""
    r, w = LC.ball_weights(RP, RAV, 0.0)
    dr = r[1] - r[0]
    assert np.sum(w) * dr == pytest.approx(4.0 / 3.0 * math.pi * RAV ** 3, rel=1e-4)
    assert LC.lame_avg(1.0, RB, RP, 1e-5, 0.0) == pytest.approx(_L(1.0), rel=1e-6)
    assert LC.lame_avg(0.0, RB, RP, RAV, 2 * RB) == pytest.approx(1.0, abs=1e-12)
    a = LC.lame_avg(1.0, RB, RP, RAV, 2 * RB)
    rr, ww = LC.ball_weights(RP, RAV, 2 * RB, nr=2 * LC.AVG_NR, nt=2 * LC.AVG_NT)
    b = float(np.sum(ww * np.sqrt(1 + 3 * (RB / rr) ** 4)) / np.sum(ww))
    assert a == pytest.approx(b, abs=1e-6)
    rng = np.random.default_rng(11)
    p = rng.uniform(-RAV, RAV, (400000, 3))
    p = p[np.linalg.norm(p, axis=1) <= RAV] + np.array([RP, 0.0, 0.0])
    rp = np.hypot(p[:, 0], p[:, 1])
    rp = rp[rp > 2 * RB]
    assert a == pytest.approx(float(np.mean(np.sqrt(1 + 3 * (RB / rp) ** 4))), abs=3e-4)
    assert 1.0 < a < _L(1.0)
    La = {s: LC.lame_avg(s, RB, RP, RAV, 2 * RB) for s in (1.0, 0.5, 0.25)}
    cs = _cases(dict(a=(Y0 * La[1.0], RP, 0.02)))
    [r] = LC.check(_results(cs, lambda w, s: Y0 * La[s]), cs)["wheels"]
    assert r["dev_base"] > 0 and r["avg"]["dev_if_lame_base"] == pytest.approx(r["dev_base"], rel=1e-4)
    assert 0 < r["avg"]["dev_if_lame_fine"] < r["avg"]["dev_if_lame_base"] and r["avg"]["R_fine_m"] == pytest.approx(0.65 * RAV, rel=1e-6)
    assert r["avg"]["dev_if_lame_fine"] == pytest.approx(_ball_fine(), rel=1e-4) and r["verdict"] == "подтверждена"


def test_peak_point_is_yield_at():
    """пик запаса (yield_at) и пик Мизеса (at) - разные точки (FIXTURE): L берётся в точке yield_at"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    [r] = LC.check(_results(cs, lambda w, s: Y0 * _L(s), a={s: dict(same=False) for s in (1.0, 0.5, 0.25)}), cs)["wheels"]
    assert r["verdict"] == "подтверждена" and abs(r["dev_base"]) < 1e-9 and r["lame_s1"] == pytest.approx(_L(1.0), rel=1e-6)
    assert r["per_s"]["1"]["same_point"] is False


def test_undecidable_cases():
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) if s == 1.0 else None), cs)            # нет s < 1
    assert d["verdict"] == "не решено" and "нет итогов s < 1" in d["wheels"][0]["why"] and not d["wheels"][0]["calibration"]["applicable"]
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s), a={1.0: dict(status="ошибка")}), cs)  # s = 1 с ошибкой
    assert d["verdict"] == "не решено" and "нет итога s = 1 (контроль)" in d["wheels"][0]["why"]
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (1.01 if s == 1.0 else 1.0)), cs)    # контроль не воспроизведён
    assert d["verdict"] == "не решено" and "не воспроизвёл" in d["wheels"][0]["why"][0]
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s, rp=0.239), a={s: dict(r_peak=0.239) for s in (1.0, 0.5, 0.25)}),
                 _cases(dict(a=(Y0 * _L(1.0, rp=0.239), 0.239, 0.02))))                        # пик на ободе
    assert d["verdict"] == "не решено" and "на ободе" in d["wheels"][0]["why"][0]
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s), a={0.5: dict(r_bore=RB)}), cs)         # s < 1, а отверстие прежнее
    assert d["verdict"] == "не решено" and "r_отв" in d["wheels"][0]["why"][0]
    two = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02), b=(Y0 * _L(1.0), RP, 0.02)))
    d = LC.check(_results(two, lambda w, s: Y0 * _L(s) if (w == "a" or s == 1.0) else None), two)
    assert d["verdict"] == "не решено" and d["counts"] == {"подтверждена": 1, "отвергнута": 0, "не решено": 1}


def test_bad_ref_scale_meta():
    """FIXTURE (замечание круга 3): у s = 0,25 r_отв и r_отв(s = 1) верные, а масштаб в meta сетки другой (0,3) - «не решено»"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    res = _results(cs, lambda w, s: Y0 * _L(s))
    v = next(x for x in res["variants"] if x["j"] == 1025)
    v["parts"][0]["mesh"]["core_bore_scale"] = 0.3
    assert v["parts"][0]["mesh"]["r_bore"] == pytest.approx(0.25 * RB) and v["parts"][0]["mesh"]["r_bore_ref"] == RB
    [r] = LC.check(res, cs)["wheels"]
    assert r["verdict"] == "не решено" and "r_отв s < 1" in r["why"][0] and "0.25" in r["why"][0] and not r["calibration"]["applicable"]


def test_undecidable_sign_rim_conv():
    """контроль s = 1 в обе стороны, обод при любом s, воспроизведение conv, нет conv (FIXTURE)"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (0.99 if s == 1.0 else 1.0)), cs)    # yr(1) на 1 % ниже источника
    [r] = d["wheels"]
    assert d["verdict"] == "не решено" and "не воспроизвёл" in r["why"][0] and r["repro"]["ok"] is False
    rim = {1.0: RP, 0.5: RP, 0.25: 0.235}                                            # пик на ободе только при s = 0,25
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s, rp=rim[s]), a={s: dict(r_peak=r) for s, r in rim.items()}), cs)
    assert d["verdict"] == "не решено" and any("на ободе" in x and "0.25" in x for x in d["wheels"][0]["why"])
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s), a={1.0: dict(conv=0.03)}), cs)          # conv(1) 0,03 против 0,02 источника
    [r] = d["wheels"]
    assert d["verdict"] == "не решено" and r["repro"]["conv"]["ok"] is False and "conv" in r["why"][0]
    assert r["calibration"]["applicable"]                                           # conv - только физика
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s), a={0.5: dict(conv=None)}), cs)          # нет сетки fine у s = 0,5
    [r] = d["wheels"]
    assert d["verdict"] == "не решено" and r["fine"] is None and "нет conv" in r["why"][0] and r["calibration"]["applicable"]


def test_peak_shift_uses_own_radius():
    """пик при s < 1 сместился (FIXTURE): L(s) берётся в своей точке, отклонение - по ней"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    rps = {1.0: RP, 0.5: 0.021, 0.25: 0.017}
    res = _results(cs, lambda w, s: Y0 * _L(s, rp=rps[s]), a={s: dict(r_peak=r) for s, r in rps.items()})
    [r] = LC.check(res, cs)["wheels"]
    assert r["verdict"] == "подтверждена" and abs(r["dev_base"]) < 1e-9 and abs(r["dev_fine"]) < 1e-9
    assert r["per_s"]["0.5"]["r_peak_over_r_bore1"] == pytest.approx(0.021 / RB, rel=1e-5)


def test_expect_predictions():
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02), u=(1.3, RP, -0.43)))
    for c in cs["cases"]:
        c["lame_src"].update(pitch_rad=0.45)                                         # FIXTURE: угол сектора
    d = LC.expect(cs, calib=_calib())
    a, u = d["wheels"]
    assert a["lame_s1"] == pytest.approx(_L(1.0), rel=1e-5) and a["basis"] == u["basis"] == dict(physics="fine", calibration="base")
    for s in ("0.5", "0.25"):
        assert a["pred"][s]["yr"] == pytest.approx(Y0 * _L(float(s)), rel=1e-5)
        assert u["pred"][s]["yr"] == pytest.approx(1.3 / _L(1.0) * _L(float(s)), rel=1e-5)   # сетка base, не yr·(1 + conv)
    sc = a["scenarios"]
    assert set(sc) == set(LC.LAME_TRUE) | set(LC.NO_EFFECT) == set(d["scenarios"])
    assert {k: v["verdict"] for k, v in sc.items()} == {**{k: "подтверждена" for k in LC.LAME_TRUE}, **{k: "отвергнута" for k in LC.NO_EFFECT}}
    assert sc["base_lame_point"]["conv"] == {"1": 0.02, "0.5": 0.0, "0.25": 0.0} and sc["base_lame_point"]["dev_base"] == 0.0
    assert sc["base_lame_point"]["dev_fine"] == pytest.approx(1 / 1.02 - 1, rel=1e-5)
    assert sc["fine_lame_point"]["dev_fine"] == 0.0 and sc["fine_lame_point"]["dev_base"] == pytest.approx(0.02, rel=1e-6)
    assert sc["fine_lame_point"]["yr"]["1"] == pytest.approx(Y0 * _L(1.0), rel=1e-5)                 # base(1) = yr источника
    assert sc["fine_lame_ball"]["dev_fine"] == pytest.approx(a["ball"]["dev_if_lame_fine"], rel=1e-5)
    assert sc["base_lame_ball"]["dev_base"] == pytest.approx(a["ball"]["dev_if_lame"], rel=1e-5) and sc["base_lame_ball"]["dev_base"] > 0
    assert a["no_effect"]["verdict"] == "отвергнута" and a["no_effect"]["dev"] == sc["no_effect"]["dev_fine"] > LC.TOL
    assert a["tol_wheel"]["range"] == [pytest.approx(LC.TOL + abs(_ball_fine()), rel=1e-4), pytest.approx(LC.TOL + 0.02 + abs(_ball_fine()), rel=1e-4)]
    assert a["tol_wheel"]["margin_min"] > 0 and a["decidable"] and a["a_priori"] is None
    assert a["k_hub"]["dev_sets_k_hub"] == pytest.approx(1.1932 / (1.2396 / _L(1.0)) - 1.0, rel=1e-5)
    assert sc["fine_lame_point"]["k_yr_measured"] == pytest.approx(1.2396 * 1.02 / _L(1.0), rel=1e-4)    # множитель base = L(1)/1,02
    assert not a["excluded_expected"] and a["expected"].startswith("физика: при Ламе") and "подтверждена" in a["expected"]
    assert u["expected"].startswith("не решено") and not u["excluded_expected"] and d["aggregate_wheels"] == [a["wheel"], u["wheel"]]
    assert d["aggregate_expected"]["base_lame_point"] == "не решено"                  # u в сводном и не сошлось
    assert d["calibration_expected"]["fine_lame_point"]["k_hub_changed"] is (0.02 > a["k_hub"]["dev_sets_k_hub"])
    cs2 = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02), u=(1.3, RP, -0.43)), calib_used=dict(a=True, u=False))
    d = LC.expect(cs2)
    assert d["wheels"][1]["excluded_expected"] and d["aggregate_wheels"] == ["FIXTURE:a/comp2"] and "двусторонние" in d["scope"]
    assert d["aggregate_expected"] == {**{k: "подтверждена" for k in LC.LAME_TRUE}, **{k: "отвергнута" for k in LC.NO_EFFECT}}
    assert d["wheels"][0]["k_hub"] is None and d["calibration_expected"] is None
    cs3 = _cases(dict(a=(Y0 * _L(1.0), RP, 0.04)))                                   # conv(1) 0,04: зеркальный случай не различим
    d = LC.expect(cs3)
    [a] = d["wheels"]
    assert not a["decidable"] and a["a_priori"] == "не решено" and a["expected"].startswith("не решено априори")
    assert a["scenarios"]["fine_lame_point"]["verdict"] == "не решено" and a["tol_wheel"]["margin_min"] < 0


def test_cases_sha_and_cli(tmp_path):
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    res = _results(cs, lambda w, s: Y0 * _L(s))
    with pytest.raises(SystemExit):
        LC.check(dict(res, cases_sha256="0" * 64), cs, "f" * 64)                    # FIXTURE: итог по другому файлу случаев
    cp, rp, op = tmp_path / "cases.json", tmp_path / "res.json.gz", tmp_path / "out.json"
    cp.write_text(json.dumps(cs), encoding="utf-8")
    with gzip.open(rp, "wt", encoding="utf-8") as fh:
        json.dump(dict(res, cases_sha256=LC._sha(str(cp))), fh)
    kp = tmp_path / "calib.json"
    kp.write_text(json.dumps(_calib()), encoding="utf-8")                           # FIXTURE-калибровка
    assert LC.main(["check", "--results", str(rp), "--cases", str(cp), "--calib", str(kp), "--out", str(op)]) == 0
    out = json.load(open(op, encoding="utf-8"))
    assert out["verdict"] == "подтверждена" and out["results_sha256"] == LC._sha(str(rp)) and out["calib_sha256"] == LC._sha(str(kp))
    kh = out["calibration"]["k_hub_check"]
    assert kh["wheels"][0]["wheel"] == "FIXTURE:a/comp2" and not kh["changed"] and out["physics"]["rule"] == LC.RULE_PHYSICS
    assert LC.main(["check", "--results", str(rp), "--cases", str(cp), "--calib", "none", "--out", str(op)]) == 0
    assert json.load(open(op, encoding="utf-8"))["calibration"]["k_hub_check"] is None
    with gzip.open(rp, "wt", encoding="utf-8") as fh:
        json.dump(dict(variants=[]), fh)
    assert LC.main(["check", "--results", str(rp), "--cases", str(cp), "--calib", "none"]) == 2   # нет итогов - не решено
    assert LC.main(["expect", "--cases", str(cp), "--calib", "none", "--out", str(op)]) == 0
    assert json.load(open(op, encoding="utf-8"))["cases_sha256"] == LC._sha(str(cp))
    with pytest.raises(ValueError):                                                 # FIXTURE: масштаб дважды
        LC.series(cs["cases"] + [dict(cs["cases"][0], j=99)])
