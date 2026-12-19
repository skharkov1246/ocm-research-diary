#!/usr/bin/env python3
"""lame_check.py - вердикт серии l3_lame (поправка Ламе) по слитому итогу 3D. Все итоги здесь - FIXTURE (числа придуманные,
правило 18). Два вопроса раздельно (правка круга 4): физика - сетка fine (yr·(1 + conv)) с допуском колеса TOL + |mesh_term| +
|ball_fine| (|mesh_term| не больше предела до счёта |conv(1) источника| + MT_NOISE - две σ шума перестроения сетки) и долей Ламе
fine в 1 ± SHARE_BAND, полоса Ричардсона (K_MAX − 1)·|conv(1)| за допуском на стороне conv(1) - не решено, «отвергнута» у края полосы -
слабое; калибровка - замеренный множитель сетки base (k_hub_check; вариант c в силе - сверка с k_hub_l3raw, l3raw_check). Правка
круга 6: шум перестроения (noise_draw, noise_runs, remesh_evidence), нет одного s < 1, неизвестная грань, смягчение c -> a
(soften_check), закрепление правила (pin_check, --strict). Случаи: пики по формуле Ламе (подтверждена), без влияния отверстия
(отвергнута), зеркальный - сетка fine следует Ламе, а base недоразрешает отверстие при s = 1 (физика подтверждена, в калибровку -
множитель base), Ричардсон (обе сетки ошиблись при s = 1; монотонно), с несошедшейся сеткой («не решено», колесо вне калибровки - вне
сводного), со сдвигом сетки base между s (решает fine), с ошибкой сетки от отверстия (conv(1) ≠ conv(s < 1)), неразличимый (допуск
колеса >= D_no), расхождение сеток сверх предела, доля fine вне полосы, yield_at не в пике Мизеса, края допуска колеса (шар fine),
без данных, без воспроизведения s = 1, с пиком на ободе или сместившимся пиком (не решено); осреднение по шару (lame_avg). Формула -
та же, что у калибровки L1 v3.5 (calib_l1_from_3d.lame_mises).
Запуск: python3 -m pytest -q test_lame_check.py
"""
import gzip
import json
import math
import os
import random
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
    cs = _cases(dict(a=(Y0, RP, 0.01)))
    d = LC.check(_results(cs, lambda w, s: Y0, a={s: dict(conv=0.01) for s in SS}), cs)   # yr от s не зависит, conv постоянен 0,01
    [r] = d["wheels"]
    assert d["verdict"] == "отвергнута" and r["verdict"] == "отвергнута" and r["reading"] == LC.READ_REJ
    d_no = _L(1.0) * sum(_L(s) for s in (0.5, 0.25)) / sum(_L(s) ** 2 for s in (0.5, 0.25)) - 1.0
    assert r["dev_base"] == pytest.approx(d_no, rel=1e-5) and r["dev_fine"] == pytest.approx(d_no, rel=1e-5)
    assert r["no_effect_dev"] == pytest.approx(d_no, rel=1e-5) and r["physics"]["resolvable"]
    assert r["dev_fine"] > r["physics"]["tol"] and r["factor_measured"] == pytest.approx(sum(_L(s) ** 2 for s in (0.5, 0.25)) / sum(_L(s) for s in (0.5, 0.25)), rel=1e-5)
    assert r["dev_fine"] > r["physics"]["reject_beyond"] and r["physics"]["no_effect_rejectable"] and not r["physics"]["in_rich_band"]
    # отверстие не влияет на сетке fine, а base при s = 1 недоразрешает отверстие на 2 % (conv(1) 0,02, conv(s < 1) 0): D_no за
    # допуском, но в полосе Ричардсона ((K_MAX − 1)·0,02) - «не решено» (недоразрешение fine при s = 1 дало бы тот же сдвиг при Ламе);
    # то же при conv(1) 0,004 (r45-подобное колесо, полоса узкая) - отвергнута
    for c1, verdict in ((0.02, "не решено"), (0.004, "отвергнута")):
        yf = Y0 * (1.0 + c1)
        cs, res = _one({s: (Y0 if s == 1.0 else yf) for s in SS}, {s: (c1 if s == 1.0 else 0.0) for s in SS})
        [r] = LC.check(res, cs)["wheels"]
        assert r["verdict"] == verdict and r["dev_fine"] == pytest.approx(d_no, rel=1e-5) and r["dev_base"] > r["dev_fine"], c1
        assert r["physics"]["in_rich_band"] is (verdict == "не решено") and r["physics"]["no_effect_rejectable"] is (verdict == "отвергнута")
        assert r["physics"]["rich_guard"] == pytest.approx((LC.K_MAX - 1.0) * c1, rel=1e-5)
        assert r["reading"] == (LC.READ_UND if verdict == "не решено" else LC.READ_REJ) and r["calibration"]["applicable"]


def test_tolerance_edges_include_fine_ball():
    """края допуска колеса TOL + |mesh_term| + |ball_fine| (mesh_term = 0 - conv постоянен 0,02): dev_fine = ±(TOL + 0,5·ball_fine) -
    подтверждена (без шара fine было бы отвергнута); −(TOL + ball_fine + 0,001) - отвергнута; +(TOL + ball_fine + 0,001) - в полосе
    Ричардсона (сторона conv(1) > 0) - не решено; за полосой (+ (K_MAX − 1)·0,02 + 0,001) - отвергнута"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    bf = abs(_ball_fine())
    g = (LC.K_MAX - 1.0) * 0.02
    assert bf > 1e-3
    for dev, verdict in ((LC.TOL + 0.5 * bf, "подтверждена"), (-(LC.TOL + 0.5 * bf), "подтверждена"),
                         (LC.TOL + bf + 1e-3, "не решено"), (-(LC.TOL + bf + 1e-3), "отвергнута"),
                         (LC.TOL + bf + g + 1e-3, "отвергнута"), (-(LC.TOL + bf + g + 1e-3), "отвергнута")):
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
    assert u["reading"] == u["physics"]["reading"] == LC.READ_UND and "calibration.applicable" in LC.READ_UND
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
        cs, res = _one({s: yr for s in SS}, {s: c1 for s in SS}, rb, rp, rav, name)     # отверстие не влияет, conv постоянен
        [r] = LC.check(res, cs)["wheels"]
        assert r["verdict"] == ("не решено" if name == "r21" else "отвергнута"), name     # r21: D_no в полосе Ричардсона
        assert r["physics"]["in_rich_band"] is (name == "r21") and r["physics"]["resolvable"], name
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
    """FIXTURE: fine - Ламе с отклонением +0,025 (в допуске колеса TOL + 0,02 + шар fine, доля Ламе fine 0,56 - в полосе), base при
    s = 1 недоразрешает на 2 %, поэтому dev_base +0,0455 - за допуском колеса; физику решает fine - подтверждена, «base недооценивает
    отверстие». Отклонение fine +0,032 - тоже в допуске, но доля fine 0,44 вне 1 ± 0,5: «не решено» и только по этой причине"""
    def run(dev):
        yf = {s: Y0 * _L(s) * (1.0 + dev if s < 1 else 1.0) for s in SS}
        cs, res = _one({s: (yf[s] / 1.02 if s == 1.0 else yf[s]) for s in SS}, {s: (0.02 if s == 1.0 else 0.0) for s in SS})
        return LC.check(res, cs)["wheels"][0]
    r = run(0.025)
    assert r["dev_fine"] == pytest.approx(0.025, rel=1e-6) and r["dev_base"] == pytest.approx(1.025 * 1.02 - 1.0, rel=1e-6)
    assert abs(r["dev_base"]) > r["physics"]["tol"] >= abs(r["dev_fine"]) and r["physics"]["resolvable"] and r["consistency"]["ok"]
    assert r["physics"]["share_fine"] == pytest.approx((_L(1.0) / 1.025 - 1.0) / (_L(1.0) - 1.0), rel=1e-5) and r["physics"]["share_ok"]
    assert r["verdict"] == "подтверждена" and r["reading"] == LC.READ_UNDER
    r = run(0.032)
    assert r["physics"]["ref_verdict"] == "подтверждена" and not r["physics"]["share_ok"] and r["physics"]["share_fine"] < 0.5
    assert r["verdict"] == "не решено" and len(r["why"]) == 1 and "вне 1 ± 0.5" in r["why"][0] and r["calibration"]["applicable"]


def test_share_band_edges():
    """FIXTURE: край полосы доли Ламе fine 0,5 при большом допуске (conv(1) 0,03, conv(s < 1) 0 - |mesh_term| 0,03 в пределе 0,035):
    доля 0,52 - подтверждена, 0,48 - не решено (в допуске - не отвергнута); то же с другой стороны (доля 1,48 / 1,52) на колесе с большим
    отверстием, где допуск шире полосы"""
    L1 = _L(1.0)
    dev_at = lambda sh, L1=L1: L1 / (1.0 + sh * (L1 - 1.0)) - 1.0                   # noqa: E731
    for sh, verdict in ((0.52, "подтверждена"), (0.48, "не решено")):
        dv = dev_at(sh)
        yf = {s: Y0 * _L(s) * (1.0 + dv if s < 1 else 1.0) for s in SS}
        cs, res = _one({s: (yf[s] / 1.03 if s == 1.0 else yf[s]) for s in SS}, {s: (0.03 if s == 1.0 else 0.0) for s in SS})
        [r] = LC.check(res, cs)["wheels"]
        assert r["physics"]["share_fine"] == pytest.approx(sh, rel=1e-4) and abs(r["dev_fine"]) <= r["physics"]["tol"], sh
        assert r["verdict"] == verdict and r["physics"]["resolvable"] and r["consistency"]["ok"], (sh, r["why"])
        assert r["reading"] == r["physics"]["reading"] == (LC.READ_UND if verdict == "не решено" else LC.READ_UNDER if r["dev_base"] > LC.TOL else LC.READ_OK)
    L = {s: _L(s, RB2, RP) for s in SS}
    for sh, verdict in ((1.48, "подтверждена"), (1.52, "не решено")):
        dv = dev_at(sh, L[1.0])
        yf = {s: Y0 * L[s] * (1.0 + dv if s < 1 else 1.0) for s in SS}
        cs, res = _one({s: (yf[s] / 1.035 if s == 1.0 else yf[s]) for s in SS}, {s: (0.035 if s == 1.0 else 0.0) for s in SS}, RB2, RP, RAV2)
        [r] = LC.check(res, cs)["wheels"]
        assert r["physics"]["share_fine"] == pytest.approx(sh, rel=1e-4) and abs(r["dev_fine"]) <= r["physics"]["tol"], sh
        assert r["verdict"] == verdict, (sh, r["why"])


def test_unresolvable_mesh_term_undecided():
    """FIXTURE: зеркальный случай с conv(1) 0,04 (fine - Ламе, base при s = 1 ниже на 4 %): допуск колеса 0,02 + 0,04 + шар fine не
    меньше D_no 0,056 - сетка не различает Ламе и «отверстие не влияет»: «не решено», множитель base при этом применим"""
    yf1 = Y0 * _L(1.0) * 1.04
    cs, res = _one({s: (Y0 * _L(1.0) if s == 1.0 else yf1 / _L(1.0) * _L(s)) for s in SS}, {s: (0.04 if s == 1.0 else 0.0) for s in SS})
    [r] = LC.check(res, cs)["wheels"]
    assert r["verdict"] == "не решено" and not r["physics"]["resolvable"] and r["physics"]["ref_verdict"] == "подтверждена"
    assert r["consistency"]["ok"] and any("не различает" in x for x in r["why"]) and len(r["why"]) == 1
    assert r["calibration"]["applicable"] and r["physics"]["tol"] >= r["no_effect_dev"]


SRC = {"r04": (1.1701, 0.019141, 0.0085425, 0.018166, 0.0055129), "r21": (1.1774, 0.019864, 0.0093312, 0.026139, 0.0072859),
       "r45": (1.1692, 0.019395, 0.0088938, 0.0040593, 0.0057886)}      # FIXTURE: числа lame_src колёс калибровки (yr, r_пика, r_отв, conv(1), R_av)


def _share_world(name, share, mt):
    """FIXTURE (проба проверки круга 4): поле fine yf(s) = Y0·(1 + share·(L(s) − 1)); conv(1) = conv(1) источника (контроль s = 1
    проходит), conv(s < 1) = conv(1) + mt; base yb = yf/(1 + conv); пик - на задней грани"""
    yr, rp, rb, c1, rav = SRC[name]
    L = {s: _L(s, rb, rp) for s in SS}
    yf = {s: 1.0 + share * (L[s] - 1.0) for s in SS}
    cv = {s: (c1 if s == 1.0 else c1 + mt) for s in SS}
    k = yr * (1.0 + c1) / yf[1.0]
    return _one({s: k * yf[s] / (1.0 + cv[s]) for s in SS}, cv, rb, rp, rav, name)


def test_mesh_disagreement_beyond_cap_undecided():
    """расхождение сеток - через предел |mesh_term| <= |conv(1) источника| + CONV_REPRO_TOL, записанный до счёта (FIXTURE):
    (a) base следует Ламе, на сетке fine отверстие не влияет (conv(1) 0, conv(s < 1) до 0,058) - |mesh_term| за пределом 0,005: не
        решено; наоборот (base постоянен, fine - Ламе: conv(1) источника 0,058, предел 0,063) - не решено по |conv| > CONV_PHYS;
    (b) r45-подобное колесо (conv(1) источника 0,004, предел 0,004 + MT_NOISE 0,021 = 0,025): fine - точно Ламе, base при s < 1 ниже
        fine на 3,5 % (mesh_term +0,031) - допуск сам по себе подтвердил бы (доля fine 1), но |mesh_term| за пределом - «не решено» и
        только по этой причине; множитель base применим; при 2,5 % (mesh_term +0,021, в пределе шума перестроения) - подтверждена;
    (c) колесо с большим отверстием: доля Ламе base ≈ 0,6, fine ≈ 0,2, |mesh_term| ≈ 0,030 в пределе 0,037 - решает fine: отвергнута
        (прежняя качественная сверка долей давала «не решено»)"""
    yb = {s: Y0 * _L(s) for s in SS}
    cv = {s: yb[1.0] / yb[s] - 1.0 for s in yb}
    cs = _cases(dict(a=(yb[1.0], RP, cv[1.0])))
    [r] = LC.check(_results(cs, lambda w, s: yb[s], a={s: dict(conv=c) for s, c in cv.items()}), cs)["wheels"]
    assert r["verdict"] == "не решено" and any("больше предела" in x for x in r["why"]) and not r["consistency"]["ok"]
    cv2 = {s: yb[s] / Y0 - 1.0 for s in yb}                                          # base постоянен, fine - Ламе
    cs2 = _cases(dict(a=(Y0, RP, cv2[1.0])))
    [r] = LC.check(_results(cs2, lambda w, s: Y0, a={s: dict(conv=c) for s, c in cv2.items()}), cs2)["wheels"]
    assert r["verdict"] == "не решено" and r["conv_wide"] == ["1"] and r["consistency"]["ok"]
    yr, rp, rb, c1, rav = SRC["r45"]
    L = {s: _L(s, rb, rp) for s in SS}
    yf = {s: yr * (1.0 + c1) / L[1.0] * L[s] for s in SS}
    for c_low, verdict in ((0.035, "не решено"), (0.025, "подтверждена")):
        cvb = {s: (c1 if s == 1.0 else c_low) for s in SS}
        cs, res = _one({s: yf[s] / (1.0 + cvb[s]) for s in SS}, cvb, rb, rp, rav, "r45")
        [r] = LC.check(res, cs)["wheels"]
        assert r["physics"]["ref_verdict"] == "подтверждена" and r["physics"]["share_ok"] and abs(r["dev_fine"]) < 1e-9
        assert r["physics"]["mesh_term_cap"] == pytest.approx(c1 + LC.MT_NOISE, rel=1e-6) and r["fine"]["mesh_term"] == pytest.approx(c_low - c1, rel=1e-6)
        assert r["verdict"] == verdict and r["calibration"]["applicable"], c_low
        assert (len(r["why"]) == 1 and "больше предела" in r["why"][0]) if verdict == "не решено" else r["why"] == []
    L = {s: _L(s, RB2, RP) for s in SS}
    cs, res = _one({s: Y0 * (1 + 0.6 * (L[s] - 1)) for s in SS},
                   {s: (1 + 0.2 * (L[s] - 1)) / (1 + 0.6 * (L[s] - 1)) - 1.0 for s in SS}, RB2, RP, RAV2)
    [r] = LC.check(res, cs)["wheels"]
    assert r["consistency"]["ok"] and r["consistency"]["bore_effect_base"] > 0.5 and r["consistency"]["bore_effect_fine"] < 0.25
    assert r["consistency"]["share_gap"] == pytest.approx(r["consistency"]["share_gap_from_mesh_term"], abs=0.03)
    assert r["verdict"] == "отвергнута" and r["physics"]["resolvable"]


def test_partial_bore_effect_never_confirmed():
    """проба проверки круга 4 (FIXTURE, числа lame_src): доля Ламе fine 0,05 при mesh_term −0,036 / −0,034 / −0,036 (r45 / r04 / r21) и
    доля 0,3 при mesh_term ±0,018 (r04, r45) раньше давали «подтверждена» (допуск рос с |mesh_term|). Теперь ни одна не подтверждена:
    |mesh_term| за пределом - не решено; в пределе - доля fine вне 1 ± 0,5 (в допуске - не решено, за допуском - отвергнута)"""
    for name, share, mt in (("r45", 0.05, -0.036), ("r04", 0.05, -0.034), ("r21", 0.05, -0.036), ("r04", 0.3, -0.018),
                            ("r04", 0.3, 0.018), ("r45", 0.3, 0.018), ("r45", 0.3, -0.018), ("r21", 0.1, -0.0261)):
        cs, res = _share_world(name, share, mt)
        [r] = LC.check(res, cs)["wheels"]
        assert r["verdict"] != "подтверждена", (name, share, mt, r["why"])
        assert r["fine"]["bore_effect_ratio"] == pytest.approx(share, abs=0.05)
        cap = LC.mesh_term_cap(dict(conv_hub=SRC[name][3]))
        assert cap == pytest.approx(SRC[name][3] + LC.MT_NOISE, rel=1e-12)
        if abs(mt) > cap:
            assert any("больше предела" in x for x in r["why"]) and r["verdict"] == "не решено", (name, share, mt)
        else:
            assert not r["physics"]["share_ok"], (name, share, mt)
    cs, res = _share_world("r04", 0.3, -0.018)                                       # в пределе: доля вне полосы, а допуск подтвердил бы
    [r] = LC.check(res, cs)["wheels"]
    assert r["physics"]["ref_verdict"] == "подтверждена" and r["verdict"] == "не решено" and len(r["why"]) == 1 and "вне 1 ± 0.5" in r["why"][0]
    for name in SRC:                                                                  # то же поле с долей 1 - подтверждена
        cs, res = _share_world(name, 1.0, -SRC[name][3])
        assert LC.check(res, cs)["verdict"] == "подтверждена", name


def test_richardson_monotone_and_old_guard_case():
    """семейство Ричардсона (FIXTURE на числах lame_src): при s = 1 ошиблись обе сетки, остаточная ошибка fine = k·conv(1), при s < 1
    ошибки нет. Вердикт монотонен по k (подтверждена -> не решено -> отвергнута) у всех трёх колёс в точке и по шару fine. Случай,
    который прежняя качественная сверка делала «не решено» (r21, по шару fine, k 0,75: доля base ≈ 0,17 <= 0,25, fine ≈ 0,55 >= 0,5) -
    теперь подтверждена; при k 1,5 - не решено, не «отвергнута»"""
    for name, (yr, rp, rb, c1, rav) in SRC.items():
        src = dict(run="FIXTURE", key=name, part="comp2", yr=yr, r_peak=rp, r_bore=rb, conv_hub=c1, r2=R2, z_peak=ZB, z_back=ZB,
                   back_face=True, double_sided=False, R_av_m=rav, calib_used=True, same_point=True)
        for fam in ("point", "ball"):
            sc = LC.rich_scan(f"FIXTURE:{name}/comp2", src, list(SS), fam=fam, grid=(0.0, 3.0, 0.25))
            assert sc["monotone"] and sc["k_confirm_max"] >= 0.5, (name, fam, sc)
            assert sc["k_first_rejected"] is None or sc["k_first_rejected"] > 1.5, (name, fam, sc)
    yr, rp, rb, c1, rav = SRC["r21"]
    src = dict(yr=yr, r_peak=rp, r_bore=rb, conv_hub=c1, R_av_m=rav)
    for k, verdict in ((0.75, "подтверждена"), (1.5, "не решено")):
        yb, cv = LC.rich_points(src, list(SS), k, "ball")
        cs, res = _one(yb, cv, rb, rp, rav, "r21")
        [r] = LC.check(res, cs)["wheels"]
        assert r["verdict"] == verdict, (k, r["why"])
        if k == 0.75:
            assert r["consistency"]["bore_effect_base"] <= 0.25 and r["consistency"]["bore_effect_fine"] >= 0.5 and r["why"] == []
        assert r["fine"]["mesh_term"] == pytest.approx(-c1, rel=1e-6) and r["consistency"]["ok"]


def test_conv_above_phys_limit_undecided_but_calibration_applies():
    """FIXTURE: |conv| 0,06 у s = 0,5 (больше CONV_PHYS 0,05, меньше CONV_LIM 0,15) - физика «не решено», множитель base применим и
    входит в k_hub_check"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (1.019 if s < 1 else 1.0), a={0.5: dict(conv=0.06), 0.25: dict(conv=-0.02)}), cs,
                 calib=_calib())
    [r] = d["wheels"]
    assert r["physics"]["ref_verdict"] == "подтверждена" and r["physics"]["share_ok"] and r["consistency"]["ok"]
    assert r["verdict"] == "не решено" and r["conv_wide"] == ["0.5"] and r["unconverged"] == [] and len(r["why"]) == 1
    assert "поправка первого порядка" in r["why"][0] and r["calibration"]["applicable"]
    kh = d["calibration"]["k_hub_check"]
    assert [w["wheel"] for w in kh["wheels"]] == ["FIXTURE:a/comp2"] and kh["wheels"][0]["physics"] == "не решено"
    assert kh["changed"] and "пересобрать калибровку" in d["calibration"]["action"] and d["physics"]["action"].startswith("физика: не решено")


def test_conv_above_phys_limit_at_s1():
    """FIXTURE (замечание проверки круга 4): |conv(1)| 0,06 (источник тоже 0,06 - контроль s = 1 проходит), conv(s < 1) 0,03
    (|mesh_term| 0,03 в пределе 0,065) - физика «не решено» по CONV_PHYS у s = 1, множитель base применим"""
    yf = {s: Y0 * _L(s) for s in SS}
    cv = {s: (0.06 if s == 1.0 else 0.03) for s in SS}
    cs, res = _one({s: yf[s] / (1.0 + cv[s]) for s in SS}, cv)
    [r] = LC.check(res, cs)["wheels"]
    assert r["conv_wide"] == ["1"] and r["repro"]["conv"]["ok"] and r["consistency"]["ok"] and r["physics"]["ref_verdict"] == "подтверждена"
    assert r["verdict"] == "не решено" and len(r["why"]) == 1 and "поправка первого порядка" in r["why"][0]
    assert r["calibration"]["applicable"]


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
        assert ("пересобрать калибровку" in d["action"]) is changed and d["action"].startswith("физика: подтверждена в полосе")
        assert kh["k_hub_l3raw"] == 1.2653 and kh["k_hub_l3raw_changed"] is False and kh["l3_gate_decision"] == "c"
        assert kh["l3raw_conservative"] is True and kh["l3raw_check"]["in_force"] and "не меняется" in d["calibration"]["action"]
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


def test_k_hub_set_by_series_wheel():
    """FIXTURE (замечание проверки круга 4): общий k_hub задаёт само колесо серии (k_hub_from - FIXTURE:a/comp2), замеренный множитель
    base выше формулы (dev_base −0,01) - k_yr колеса ниже прежнего k_hub, наибольший остаётся прежним, но k_hub задавало это колесо по
    формуле: changed (from_series) - калибровку пересобрать"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    kraw = 1.2396
    cal = _calib(k_yr_raw=kraw, k_hub=kraw / _L(1.0))
    cal["k_hub_from"] = "FIXTURE:a/comp2"
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (0.99 if s < 1 else 1.0)), cs, calib=cal)
    kh = d["calibration"]["k_hub_check"]
    [w] = kh["wheels"]
    assert d["verdict"] == "подтверждена" and w["k_yr_measured"] < kh["k_hub"] and kh["k_hub_measured"] == pytest.approx(kh["k_hub"], rel=1e-4)
    assert kh["k_hub_measured_from"] == "FIXTURE:a/comp2" and kh["from_series"] and kh["changed"]
    assert "пересобрать калибровку" in d["calibration"]["action"]
    cal["k_hub_from"] = "FIXTURE:ti/comp2"                                             # k_hub задаёт другое колесо - не меняется
    kh = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (0.99 if s < 1 else 1.0)), cs, calib=cal)["calibration"]["k_hub_check"]
    assert not kh["from_series"] and not kh["changed"]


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
    """пик запаса (yield_at) и пик Мизеса (at) - разные точки (FIXTURE): L берётся в точке yield_at; conv - отношение пиков Мизеса,
    к yr точки yield_at его не применить - физика «не решено», множитель base применим. То же, если точки разные только у s = 0,5
    (зеркальный мир r21: раньше - «подтверждена» без причины)"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    [r] = LC.check(_results(cs, lambda w, s: Y0 * _L(s), a={s: dict(same=False) for s in (1.0, 0.5, 0.25)}), cs)["wheels"]
    assert abs(r["dev_base"]) < 1e-9 and r["lame_s1"] == pytest.approx(_L(1.0), rel=1e-6) and r["per_s"]["1"]["same_point"] is False
    assert r["physics"]["ref_verdict"] == "подтверждена" and r["verdict"] == "не решено" and r["other_point"] == ["1", "0.5", "0.25"]
    assert len(r["why"]) == 1 and "same_point" in r["why"][0] and r["calibration"]["applicable"]
    yr, rp, rb, c1, rav = SRC["r21"]
    L = {s: _L(s, rb, rp) for s in SS}
    yb = {s: (yr if s == 1.0 else yr * (1.0 + c1) / L[1.0] * L[s]) for s in SS}
    cs, res = _one(yb, {s: (c1 if s == 1.0 else 0.0) for s in SS}, rb, rp, rav, "r21")
    assert LC.check(res, cs)["verdict"] == "подтверждена"
    hub = next(v for v in res["variants"] if v["j"] == 50)["parts"][0]["static"]["steps"][0]["regions"]["hub"]
    hub["at"] = dict(r=rp * 1.3, z=0.05, T_C=150.0)                                  # FIXTURE: пик Мизеса у s = 0,5 в другой точке
    [r] = LC.check(res, cs)["wheels"]
    assert r["verdict"] == "не решено" and r["other_point"] == ["0.5"] and r["calibration"]["applicable"]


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
    d = LC.expect(cs, calib=_calib(), noise_n=40)
    a, u = d["wheels"]
    assert a["lame_s1"] == pytest.approx(_L(1.0), rel=1e-5) and a["basis"] == u["basis"] == dict(physics="fine", calibration="base")
    for s in ("0.5", "0.25"):
        assert a["pred"][s]["yr"] == pytest.approx(Y0 * _L(float(s)), rel=1e-5)
        assert u["pred"][s]["yr"] == pytest.approx(1.3 / _L(1.0) * _L(float(s)), rel=1e-5)   # сетка base, не yr·(1 + conv)
    sc = a["scenarios"]
    assert set(sc) == set(LC.LAME_TRUE) | set(LC.NO_EFFECT) == set(d["scenarios"]) and len(LC.RICH) == 12 and set(LC.RICH) <= set(sc)
    core = [k for k in LC.LAME_TRUE if k not in LC.RICH]
    assert {k: sc[k]["verdict"] for k in core} == {k: "подтверждена" for k in core}
    assert sc["no_effect"]["verdict"] == "отвергнута" and sc["no_effect_base_under"]["verdict"] == "не решено"   # D_no в полосе
    assert a["no_effect_not_rejected"] == ["no_effect_base_under"] and sc["no_effect_base_under"]["in_rich_band"]
    assert all(sc[k]["verdict"] != "отвергнута" for k in LC.RICH)                     # при Ламе (k <= K_MAX) - не «отвергнута»
    assert a["undecided_lame_true"] == [k for k in LC.LAME_TRUE if sc[k]["verdict"] != "подтверждена"] and a["false_reject_lame_true"] == []
    assert not a["decidable"] and a["a_priori"] == "не решено" and a["expected"].startswith("не решено априори")
    assert sc["base_lame_point"]["conv"] == {"1": 0.02, "0.5": 0.0, "0.25": 0.0} and sc["base_lame_point"]["dev_base"] == 0.0
    assert sc["base_lame_point"]["dev_fine"] == pytest.approx(1 / 1.02 - 1, rel=1e-5)
    assert sc["fine_lame_point"]["dev_fine"] == 0.0 and sc["fine_lame_point"]["dev_base"] == pytest.approx(0.02, rel=1e-6)
    assert sc["fine_lame_point"]["yr"]["1"] == pytest.approx(Y0 * _L(1.0), rel=1e-5)                 # base(1) = yr источника
    assert sc["fine_lame_ball"]["dev_fine"] == pytest.approx(a["ball"]["dev_if_lame_fine"], rel=1e-5)
    assert sc["own_ball"]["dev_fine"] == sc["fine_lame_ball"]["dev_fine"] and sc["own_ball"]["conv"]["0.5"] != 0.0
    assert sc["base_lame_ball"]["dev_base"] == pytest.approx(a["ball"]["dev_if_lame"], rel=1e-5) and sc["base_lame_ball"]["dev_base"] > 0
    for tag, r, p, k in LC.RICH_KS:                                                    # Ричардсон в точке: dev_fine = 1/(1 − k·conv(1)) − 1
        n = f"rich_point_{tag}_p{p:g}"
        assert k == pytest.approx(r ** p / (1.0 - r ** p)) and sc[n]["k"] == pytest.approx(k, rel=1e-3)
        assert sc[n]["dev_fine"] == pytest.approx(1.0 / (1.0 - 0.02 * k) - 1.0, rel=1e-5)
        assert sc[n]["yr"]["1"] == pytest.approx(Y0 * _L(1.0), rel=1e-5)
        assert sc[f"rich_own_{tag}_p{p:g}"]["dev_fine"] == pytest.approx(sc[f"rich_ball_{tag}_p{p:g}"]["dev_fine"], rel=1e-9)
    assert LC.K_MAX == pytest.approx(0.73 / 0.27) and d["richardson_k"]["k_range"] == [pytest.approx(0.7316, abs=1e-3), pytest.approx(2.7037, abs=1e-3)]
    for fam in LC.RICH_FAMS:
        rs = a["richardson"][fam]
        assert rs["monotone"] and not rs["rejected_within_k_max"] and (rs["k_first_rejected"] is None or rs["k_first_rejected"] > LC.K_MAX)
    assert u["richardson"] is None and a["richardson"]["point"]["k_confirm_max"] >= a["richardson"]["ball"]["k_confirm_max"]
    assert a["no_effect"]["verdict"] == "отвергнута" and a["no_effect"]["dev"] == sc["no_effect"]["dev_fine"] > LC.TOL
    bf = abs(_ball_fine())
    tw = a["tol_wheel"]
    cap = 0.02 + LC.MT_NOISE
    assert tw["range"] == [pytest.approx(LC.TOL + bf, rel=1e-4), pytest.approx(LC.TOL + cap + bf, rel=1e-4)]
    assert tw["mesh_term_cap"] == pytest.approx(cap, rel=1e-6) and tw["rich_guard"] == pytest.approx((LC.K_MAX - 1.0) * 0.02, rel=1e-5)
    assert tw["reject_beyond"] == [pytest.approx(LC.TOL + bf + tw["rich_guard"], rel=1e-4), pytest.approx(LC.TOL + cap + bf + tw["rich_guard"], rel=1e-4)]
    assert tw["no_effect_rejectable"] == [True, False] and tw["margin_mesh_term0"] > 0 > tw["margin_min"]
    assert tw["confirm_share"] == [0.5, 1.5] and 0.5 < tw["confirm_share_mesh_term0"][0] and tw["share_no_effect"] < 0.1
    assert a["k_hub"]["dev_sets_k_hub"] == pytest.approx(1.1932 / (1.2396 / _L(1.0)) - 1.0, rel=1e-5) and a["k_hub"]["k_hub_l3raw"] == 1.2653
    assert sc["fine_lame_point"]["k_yr_measured"] == pytest.approx(1.2396 * 1.02 / _L(1.0), rel=1e-4)    # множитель base = L(1)/1,02
    assert not a["excluded_expected"] and not u["excluded_expected"] and d["aggregate_wheels"] == [a["wheel"], u["wheel"]]
    assert u["expected"].startswith("не решено") and u["wheel"] in d["a_priori_undecided"]
    assert d["aggregate_expected"]["base_lame_point"] == "не решено"                  # u в сводном и не сошлось
    assert d["calibration_expected"]["fine_lame_point"]["k_hub_changed"] is (0.02 > a["k_hub"]["dev_sets_k_hub"])
    assert d["calibration_expected"]["no_effect_base_under"]["k_hub_l3raw_changed"] is False                    # k_yr 1,24 < 1,2653
    assert d["calibration_expected"]["no_effect_base_under"]["l3raw_conservative"] is False                     # множитель base < 1
    assert d["lame_check_sha256"] == LC.code_sha() and d["pinned"] == LC.pinned_constants() and d["noise"]["n"] == 40
    assert set(a["noise"]) == set(LC.NOISE_WORLDS) and set(d["noise"]["aggregate"]) == set(LC.NOISE_WORLDS)
    for wd, v in a["noise"].items():
        assert set(v) == {f"{x:g}" for x in LC.NOISE_SIGMAS}, wd
        assert all(sum(f[k] for k in LC.VERDICTS) == pytest.approx(1.0) and 0.0 <= f[LC.NEAR_KEY] <= f["отвергнута"] for f in v.values()), wd
    for sg, f in d["noise"]["aggregate"]["base_lame_point"].items():                # u (не сошлось) в сводном: подтверждения нет,
        assert f["подтверждена"] == 0.0 and f["отвергнута"] == a["noise"]["base_lame_point"][sg]["отвергнута"], sg   # «отвергнута» - от a
    cs2 = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02), u=(1.3, RP, -0.43)), calib_used=dict(a=True, u=False))
    d = LC.expect(cs2, noise_n=40)
    assert d["wheels"][1]["excluded_expected"] and d["aggregate_wheels"] == ["FIXTURE:a/comp2"] and "двусторонние" in d["scope"]
    assert d["aggregate_expected"] == {k: d["wheels"][0]["scenarios"][k]["verdict"] for k in LC.LAME_TRUE + LC.NO_EFFECT}
    for sg, f in d["noise"]["aggregate"]["fine_lame_point"].items():                # сводный = колесо a; решаемых нет - понижения нет
        assert {k: v for k, v in f.items() if k != LC.DOWN_KEY} == d["wheels"][0]["noise"]["fine_lame_point"][sg] and f[LC.DOWN_KEY] == 0.0
    assert d["wheels"][0]["k_hub"] is None and d["calibration_expected"] is None and "FIXTURE:u/comp2" not in d["a_priori_undecided"]
    cs3 = _cases(dict(a=(Y0 * _L(1.0), RP, 0.04)))                                   # conv(1) 0,04: зеркальный случай не различим
    d = LC.expect(cs3, noise_n=10)
    [a] = d["wheels"]
    assert not a["decidable"] and a["a_priori"] == "не решено" and a["expected"].startswith("не решено априори")
    assert a["scenarios"]["fine_lame_point"]["verdict"] == "не решено" and a["tol_wheel"]["margin_min"] < 0
    assert "fine_lame_point" in a["undecided_lame_true"] and d["a_priori_undecided"] == ["FIXTURE:a/comp2"]
    cs4 = _cases(dict(a=(Y0 * _L(1.0), RP, 0.004)))                                  # conv(1) 0,004 (как r45): решает при всех сценариях
    [a] = LC.expect(cs4, noise_n=10)["wheels"]
    assert a["decidable"] and a["a_priori"] is None and a["expected"].startswith(f"физика: при Ламе ({len(LC.LAME_TRUE)} сценариев)")


def test_richardson_guard_band_side():
    """полоса Ричардсона - только на стороне conv(1) источника (FIXTURE): conv(1) = −0,02 (fine ниже base, точное ещё ниже - fine при
    s = 1 завышен, dev_fine < 0): «не влияет» (D_no > 0) - отвергнута сразу за допуском; dev_fine −(допуск + 0,001) - не решено (в
    полосе); −(допуск + полоса + 0,001) - отвергнута"""
    cs = _cases(dict(a=(Y0, RP, -0.02)))
    kw = dict(a={s: dict(conv=-0.02) for s in SS})
    [r] = LC.check(_results(cs, lambda w, s: Y0, **kw), cs)["wheels"]
    assert r["verdict"] == "отвергнута" and r["physics"]["rich_side"] == -1.0 and not r["physics"]["in_rich_band"]
    bf = abs(_ball_fine())
    g = (LC.K_MAX - 1.0) * 0.02
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, -0.02)))
    for dev, verdict in ((-(LC.TOL + bf + 1e-3), "не решено"), (-(LC.TOL + bf + g + 1e-3), "отвергнута"), (LC.TOL + bf + 1e-3, "отвергнута")):
        [r] = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (1.0 + dev if s < 1 else 1.0), **kw), cs)["wheels"]
        assert r["verdict"] == verdict and r["physics"]["in_rich_band"] is (verdict == "не решено"), dev
        if verdict == "не решено":
            assert len(r["why"]) == 1 and "полосе Ричардсона" in r["why"][0] and r["reading"] == LC.READ_UND


def test_weak_rejection_near_guard():
    """«отвергнута» у края полосы Ричардсона (FIXTURE: conv 0,02 при всех s, mesh_term 0): dev_fine на стороне conv(1) за полосой не
    дальше MT_NOISE - отвергнута, но слабое (rejection weak, в действии «СЛАБО»); дальше - сильное; на другой стороне - сильное;
    два колеса, одно сильное - сводное сильное"""
    bf = abs(_ball_fine())
    g = (LC.K_MAX - 1.0) * 0.02
    kw = dict(a={s: dict(conv=0.02) for s in SS})
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    for dev, near in ((LC.TOL + bf + g + 1e-3, True), (LC.TOL + bf + g + LC.MT_NOISE - 1e-3, True),
                      (LC.TOL + bf + g + LC.MT_NOISE + 1e-3, False), (-(LC.TOL + bf + 1e-3), False)):
        d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (1.0 + dev if s < 1 else 1.0), **kw), cs)
        [r] = d["wheels"]
        assert r["verdict"] == "отвергнута" and r["physics"]["reject_near_guard"] is near and not r["physics"]["in_rich_band"], dev
        assert d["physics"]["rejection"] == dict(d["physics"]["rejection"], rejected_by=["FIXTURE:a/comp2"], weak=near), dev
        assert ("СЛАБО" in d["physics"]["action"]) is near and r["physics"]["near_guard_to"] == pytest.approx(
            r["physics"]["reject_beyond"] + LC.MT_NOISE, abs=2e-6), dev
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02), b=(Y0 * _L(1.0), RP, 0.02)))
    kw2 = dict(kw, b={s: dict(conv=0.02) for s in SS})
    dv = dict(a=LC.TOL + bf + g + 1e-3, b=LC.TOL + bf + g + LC.MT_NOISE + 1e-2)
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (1.0 + dv[w[-1]] if s < 1 else 1.0), **kw2), cs)
    rj = d["physics"]["rejection"]
    assert d["verdict"] == "отвергнута" and len(rj["rejected_by"]) == 2 and rj["near_guard"] == ["FIXTURE:a/comp2"] and not rj["weak"]
    assert LC.rejection([dict(wheel="x", verdict="подтверждена")])["weak"] is False


# --------------------------------------------------------------------------- круг 7: решаемость колёс в сводном вердикте
CD = 0.004                           # FIXTURE: conv(1) решаемого колеса (как r45: решает при всех сценариях без шума)


def _dec_cases(**wheels):
    """FIXTURE: d - решаемое колесо (conv(1) CD), a - нерешаемое (conv(1) 0,02); все - yr(1) = Y0·L(1)"""
    cv = dict(d=CD, a=0.02, b=0.02)
    return _cases({w: (Y0 * _L(1.0), RP, cv[w]) for w in wheels}), {w: {s: dict(conv=cv[w]) for s in SS} for w in wheels}


def _edge(conv):
    """dev_fine у края полосы Ричардсона колеса (conv постоянен, mesh_term 0): допуск + полоса; + MT_NOISE - граница слабого"""
    return LC.TOL + abs(_ball_fine()) + (LC.K_MAX - 1.0) * conv


def test_decidability_recorded_and_computed():
    """решаемость колёс FIXTURE: d (conv 0,004) решаемо, a (conv 0,02) нет; a_priori_decidable = wheels[].decidable ожидания; нет чисел в
    lame_src - None; |conv(1)| > CONV_LIM - нет; decidable_from - по сценариям «Ламе верна» и «не влияет»"""
    cs, _ = _dec_cases(d=1, a=1)
    ex = LC.expect(cs, noise_n=5)
    assert {w["wheel"]: w["decidable"] for w in ex["wheels"]} == {"FIXTURE:d/comp2": True, "FIXTURE:a/comp2": False}
    for g in LC.series(cs["cases"]).values():
        w = f"FIXTURE:{g['src']['key']}/comp2"
        assert LC.a_priori_decidable(w, g["src"], list(SS)) is (w == "FIXTURE:d/comp2")
    src = dict(LC.series(cs["cases"])["FIXTURE:d/comp2"]["src"])
    assert LC.a_priori_decidable("x", dict(src, yr=None), list(SS)) is None and LC.a_priori_decidable("x", dict(src, conv_hub=-0.43), list(SS)) is False
    ok = {k: "подтверждена" for k in LC.LAME_TRUE} | {k: "отвергнута" for k in LC.NO_EFFECT}
    assert LC.decidable_from(ok) and not LC.decidable_from(ok, unconv=True) and not LC.decidable_from({})
    assert not LC.decidable_from(dict(ok, rich_point_nodes_p1="не решено")) and not LC.decidable_from(dict(ok, no_effect="не решено"))


def test_decidable_reject_at_edge_is_strong():
    """отказ решаемого колеса у края своей полосы (не дальше MT_NOISE; reject_near_guard true) - отвергнута СИЛЬНОЕ (прежнее правило
    давало «слабо»: под верной Ламе решаемое колесо у края не отказывает); то же с решаемостью из ожидания до счёта"""
    cs, kw = _dec_cases(d=1, a=1)
    dv = dict(d=_edge(CD) + 1e-3, a=0.0)
    res = _results(cs, lambda w, s: Y0 * _L(s) * (1.0 + dv[w] if s < 1 else 1.0), **kw)
    for ex in (None, LC.expect(cs, noise_n=5)):
        d = LC.check(res, cs, expect_doc=ex)
        r = {x["wheel"]: x for x in d["wheels"]}
        rd, ra = r["FIXTURE:d/comp2"], r["FIXTURE:a/comp2"]
        assert rd["verdict"] == "отвергнута" and rd["physics"]["reject_near_guard"] and rd["decidable"] is True
        assert ra["verdict"] == "подтверждена" and ra["decidable"] is False
        assert rd["decidable_source"] == ("lame_expect" if ex else "a_priori_decidable")
        rj = d["physics"]["rejection"]
        assert d["verdict"] == "отвергнута" and rj["decidable_rejected_by"] == ["FIXTURE:d/comp2"] and rj["near_guard"] == []
        assert rj["strong"] and not rj["weak"] and not rj["undecided_near_only"]
        assert "СЛАБО" not in d["physics"]["action"] and "сильное: отвергает решаемое" in d["physics"]["action"]
        assert d["physics"]["decidable"] == {"FIXTURE:d/comp2": True, "FIXTURE:a/comp2": False}


def test_undecided_near_reject_with_decidable_confirmed_undecided():
    """решаемое колесо подтверждает, нерешаемое отказывает у края своей полосы (не дальше MT_NOISE) - сводный «не решено» (было
    «отвергнута» слабое); граница MT_NOISE: чуть дальше - отвергнута сильное (отказ нерешаемого колеса дальше края - прежнее
    сильное); решаемое не подтверждает (нет итога s 0,25) - отвергнута слабое"""
    cs, kw = _dec_cases(d=1, a=1)
    edge = _edge(0.02) + LC.MT_NOISE
    for dev, verdict in ((_edge(0.02) + 1e-3, "не решено"), (edge - 1e-6, "не решено"), (edge + 1e-6, "отвергнута"),
                         (edge + 1e-2, "отвергнута")):
        dv = dict(d=0.0, a=dev)
        d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (1.0 + dv[w] if s < 1 else 1.0), **kw), cs)
        r = {x["wheel"]: x for x in d["wheels"]}
        near = verdict == "не решено"
        assert r["FIXTURE:d/comp2"]["verdict"] == "подтверждена" and r["FIXTURE:a/comp2"]["verdict"] == "отвергнута", dev
        assert r["FIXTURE:a/comp2"]["physics"]["reject_near_guard"] is near and d["verdict"] == verdict, dev
        assert d["counts"] == {"подтверждена": 1, "отвергнута": 1, "не решено": 0}, dev
        rj = d["physics"]["rejection"]
        assert rj["undecided_near_only"] is near and rj["strong"] is (not near) and not rj["weak"] and rj["decidable_confirmed"], dev
        assert rj["near_guard"] == (["FIXTURE:a/comp2"] if near else []) and rj["beyond_guard"] == ([] if near else ["FIXTURE:a/comp2"]), dev
        assert ("отвергают только нерешаемые" in d["physics"]["action"]) is near and "СЛАБО" not in d["physics"]["action"], dev
    dv = dict(d=0.0, a=_edge(0.02) + 1e-3)
    d = LC.check(_results(cs, lambda w, s: None if (w == "d" and s == 0.25) else Y0 * _L(s) * (1.0 + dv[w] if s < 1 else 1.0), **kw), cs)
    rj = d["physics"]["rejection"]
    assert d["verdict"] == "отвергнута" and rj["weak"] and not rj["decidable_confirmed"] and "СЛАБО" in d["physics"]["action"]
    cs2, kw2 = _dec_cases(d=1, a=1, b=1)                                             # два нерешаемых у края, решаемое подтверждает
    dv = dict(d=0.0, a=_edge(0.02) + 1e-3, b=_edge(0.02) + 2e-3)
    d = LC.check(_results(cs2, lambda w, s: Y0 * _L(s) * (1.0 + dv[w] if s < 1 else 1.0), **kw2), cs2)
    assert d["verdict"] == "не решено" and d["physics"]["rejection"]["near_guard"] == ["FIXTURE:a/comp2", "FIXTURE:b/comp2"]
    dv["b"] = edge + 1e-2                                                            # одно из двух - дальше края: сильное
    d = LC.check(_results(cs2, lambda w, s: Y0 * _L(s) * (1.0 + dv[w] if s < 1 else 1.0), **kw2), cs2)
    assert d["verdict"] == "отвергнута" and d["physics"]["rejection"]["strong"] and d["physics"]["rejection"]["beyond_guard"] == ["FIXTURE:b/comp2"]


def test_aggregate_rule_table():
    """сводное правило круга 7 на строках (FIXTURE): D - решаемое, U - нерешаемое, N - решаемость неизвестна (None); n - отказ у
    края (reject_near_guard), f - дальше; excluded не входит"""
    def row(w, v, dec, near=False, ex=False):
        return dict(wheel=w, verdict=v, decidable=dec, excluded=ex, physics=dict(reject_near_guard=near))
    P, R, U0 = "подтверждена", "отвергнута", "не решено"
    cases = [([row("D", P, True), row("U", R, False, True)], U0, "down"),
             ([row("D", P, True), row("U", R, False, False)], R, "strong"),
             ([row("D", R, True, True), row("U", P, False)], R, "strong"),
             ([row("D", R, True, False)], R, "strong"),
             ([row("D", U0, True), row("U", R, False, True)], R, "weak"),
             ([row("U", R, False, True)], R, "weak"),                                # решаемых нет - понижения нет
             ([row("D", P, True), row("N", R, None, True)], U0, "down"),             # неизвестна - как нерешаемое
             ([row("D", P, True), row("D2", P, True), row("U", R, False, True), row("V", R, False, True)], U0, "down"),
             ([row("D", P, True), row("D2", U0, True), row("U", R, False, True)], R, "weak"),
             ([row("D", P, True), row("U", R, False, True), row("V", U0, False)], U0, "down"),     # другой нерешаемый - не решено
             ([row("D", P, True), row("X", R, True, True, ex=True), row("U", P, False)], P, None),   # excluded не входит
             ([row("D", P, True), row("U", P, False)], P, None),
             ([row("D", P, True), row("U", U0, False)], U0, None),
             ([], U0, None)]
    for rows, verdict, kind in cases:
        rj = LC.rejection(rows)
        assert LC.aggregate(rows) == verdict, (rows, verdict)
        assert (rj["undecided_near_only"], rj["weak"], rj["strong"]) == (kind == "down", kind == "weak", kind == "strong"), rows
        inc = [r for r in rows if not r["excluded"]]
        assert sorted(rj["decidable_rejected_by"] + rj["near_guard"] + rj["beyond_guard"]) == sorted(rj["rejected_by"]) == sorted(
            r["wheel"] for r in inc if r["verdict"] == R), rows                         # каждый отказ - ровно в одном списке
        assert rj["decidable"] == [r["wheel"] for r in inc if r["decidable"] is True], rows


def test_decidable_pinned_by_expect():
    """решаемость берётся из ожидания до счёта; запись отличается от счёта по lame_src - pin не ok (decidable), --strict - отказ; без
    --strict - вердикт по записи (ВНИМАНИЕ в действии)"""
    cs, kw = _dec_cases(d=1, a=1)
    ex = json.loads(json.dumps(LC.expect(cs, noise_n=5), ensure_ascii=False))
    dv = dict(d=_edge(CD) + 1e-3, a=0.0)
    res = _results(cs, lambda w, s: Y0 * _L(s) * (1.0 + dv[w] if s < 1 else 1.0), **kw)
    assert LC.check(res, cs, expect_doc=ex, strict=True)["pin"]["ok"]
    e = json.loads(json.dumps(ex))
    next(w for w in e["wheels"] if w["wheel"] == "FIXTURE:d/comp2")["decidable"] = False
    d = LC.check(res, cs, expect_doc=e)
    assert not d["pin"]["ok"] and any("decidable" in x for x in d["pin"]["diffs"]) and d["physics"]["action"].startswith("ВНИМАНИЕ")
    assert d["wheels"][0]["decidable"] is False and d["wheels"][0]["decidable_source"] == "lame_expect" and d["physics"]["rejection"]["weak"]
    with pytest.raises(SystemExit):
        LC.check(res, cs, expect_doc=e, strict=True)


def test_expect_noise_aggregate_uses_decidability():
    """ожидание с шумом (FIXTURE: d решаемо, a нет): сводный по номеру розыгрыша - тем же правилом (aggregate, rejection) по
    вердиктам колёс; доли «отвергнута у края» (слабое) и «не решено: отказ нерешаемых у края» - по rejection; у решаемого колеса
    отказ не бывает слабым"""
    cs, _ = _dec_cases(d=1, a=1)
    n = 60
    d = LC.expect(cs, noise_n=n)
    ws = {w["wheel"]: w for w in d["wheels"]}
    src = {w: g["src"] for w, g in LC.series(cs["cases"]).items()}
    for world in ("rich_own_nodes_p1", "no_effect"):
        for sg in (0.006, 0.009):
            seq, near = {}, {}
            for w in ws:
                nr = {}
                seq[w] = LC.noise_runs(w, src[w], list(SS), LC.scenario_points(src[w], list(SS)), sigmas=(sg,), n=n, near_out=nr)[world][f"{sg:g}"]
                near[w] = nr[world][f"{sg:g}"]
            cnt = dict(v={}, weak=0, down=0)
            for i in range(n):
                rows = [dict(wheel=w, verdict=seq[w][i], decidable=ws[w]["decidable"], excluded=False,
                             physics=dict(reject_near_guard=near[w][i])) for w in ws]
                v = LC.aggregate(rows)
                cnt["v"][v] = cnt["v"].get(v, 0) + 1
                dw = [w for w in ws if ws[w]["decidable"] and seq[w][i] == "отвергнута"]
                uw = [w for w in ws if not ws[w]["decidable"] and seq[w][i] == "отвергнута"]
                ok = all(seq[w][i] == "подтверждена" for w in ws if ws[w]["decidable"])
                cnt["weak"] += bool(uw) and not dw and all(near[w][i] for w in uw) and not ok
                cnt["down"] += bool(uw) and not dw and all(near[w][i] for w in uw) and ok
            f = d["noise"]["aggregate"][world][f"{sg:g}"]
            assert {k: f[k] for k in LC.VERDICTS} == {k: round(cnt["v"].get(k, 0) / n, 4) for k in LC.VERDICTS}, (world, sg)
            assert f[LC.NEAR_KEY] == round(cnt["weak"] / n, 4) and f[LC.DOWN_KEY] == round(cnt["down"] / n, 4), (world, sg)


def test_missing_s_point_undecided():
    """нет итога одного s < 1 (FIXTURE: s = 0,25 не досчитан): физика «не решено» (ожидание до счёта - для всех s), множитель base -
    по имеющейся точке s = 0,5 и применим"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    d = LC.check(_results(cs, lambda w, s: None if s == 0.25 else Y0 * _L(s)), cs, calib=_calib())
    [r] = d["wheels"]
    assert r["verdict"] == "не решено" and r["missing"] == ["0.25"] and r["physics"]["ref_verdict"] == "подтверждена"
    assert len(r["why"]) == 1 and "нет итога s ['0.25']" in r["why"][0] and r["reading"] == LC.READ_UND
    assert r["calibration"]["applicable"] and r["factor_measured"] == pytest.approx(_L(1.0), rel=1e-5) and list(r["per_s"]) == ["1", "0.5"]
    assert d["calibration"]["k_hub_check"]["wheels"][0]["wheel"] == "FIXTURE:a/comp2"
    [r] = LC.check(_results(cs, lambda w, s: Y0 * _L(s)), cs)["wheels"]
    assert r["missing"] == [] and r["verdict"] == "подтверждена"


def test_unknown_face_undecided():
    """нет z пика или z_back хоть у одного s (FIXTURE) - грань пика не проверить: физика «не решено», множитель base неприменим"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    [r] = LC.check(_results(cs, lambda w, s: Y0 * _L(s), a={0.5: dict(z=None)}), cs)["wheels"]
    assert r["verdict"] == "не решено" and r["peak_moved"]["unknown_face"] == ["0.5"] and r["scope"]["back_face"]["0.5"] is None
    assert any("грань пика не проверить" in x for x in r["why"]) and not r["calibration"]["applicable"] and r["reading"] == LC.READ_UND
    res = _results(cs, lambda w, s: Y0 * _L(s))
    next(v for v in res["variants"] if v["j"] == 1100)["parts"][0]["mesh"].pop("z_back")
    [r] = LC.check(res, cs)["wheels"]
    assert r["verdict"] == "не решено" and r["peak_moved"]["unknown_face"] == ["1"] and not r["calibration"]["applicable"]


def _calib2(wheels, decision="c", k_hub=1.1932, l3raw=1.2653):
    """FIXTURE: калибровка с несколькими цельными колёсами {имя: (L(1), k_yr_raw, used)}"""
    return dict(k_hub=k_hub, k_hub_from="FIXTURE:ti/comp2", l3_gate=dict(
        k_hub_l3raw=l3raw, k_hub_l3raw_from="FIXTURE:u/comp2", decision_code=decision,
        solid_wheels=[dict(wheel=f"FIXTURE:{n}/comp2", factor=f, used=u, k_yr_raw=k, k_yr=k / f) for n, (f, k, u) in wheels.items()]))


def test_l3raw_check_not_conservative():
    """вариант c (в силе): «отверстие не влияет» на fine, base недоразрешает при s = 1 (no_effect_base_under, числа lame_src r21 и r45 -
    FIXTURE): множитель base < 1 - сырое k_yr не верхняя граница. r21: k_yr = 1,2509/0,977 = 1,2805 > k_hub_l3raw 1,2653 -
    k_hub_l3raw_changed, «вариант c не консервативен — пересобрать l3raw_solid»; r45: множитель 0,998 < 1, k_yr 1,2456 <= 1,2653 - не
    консервативен, но k_hub_l3raw не меняется; зеркальный мир (множитель > 1) - консервативен"""
    out = {}
    for name, kraw in (("r21", 1.2509), ("r45", 1.2431)):
        yr, rp, rb, c1, rav = SRC[name]
        L1 = _L(1.0, rb, rp)
        cs, res = _one({s: (yr if s == 1.0 else yr * (1.0 + c1)) for s in SS}, {s: (c1 if s == 1.0 else 0.0) for s in SS}, rb, rp, rav, name)
        d = LC.check(res, cs, calib=_calib2({name: (L1, kraw, True)}))
        kh, [r] = d["calibration"]["k_hub_check"], d["wheels"]
        assert r["factor_measured"] < 1.0 and r["calibration"]["applicable"]
        km = kraw / r["factor_measured"]
        assert kh["l3raw_check"]["wheels"][0]["k_yr_measured"] == pytest.approx(km, rel=1e-4) and kh["l3raw_check"]["in_force"]
        assert kh["l3raw_conservative"] is False and kh["l3raw_check"]["not_conservative"] == [f"FIXTURE:{name}/comp2"]
        assert kh["k_hub_l3raw_changed"] is (km > 1.2653) and "вариант c (в силе) не консервативен — пересобрать l3raw_solid" in d["calibration"]["action"]
        out[name] = (km, kh)
    assert out["r21"][0] == pytest.approx(1.2805, abs=5e-4) and out["r21"][1]["k_hub_l3raw_changed"]
    assert out["r21"][1]["l3raw_check"]["k_hub_l3raw_measured"] == pytest.approx(out["r21"][0], rel=1e-4)
    assert out["r45"][1]["k_hub_l3raw_changed"] is False and out["r45"][1]["l3raw_check"]["k_hub_l3raw_measured"] == 1.2653
    yr, rp, rb, c1, rav = SRC["r21"]                                                # колесо вне общей калибровки - тоже в сверке l3raw
    cs, res = _one({s: (yr if s == 1.0 else yr * (1.0 + c1)) for s in SS}, {s: (c1 if s == 1.0 else 0.0) for s in SS}, rb, rp, rav, "r21")
    kh = LC.check(res, cs, calib=_calib2({"r21": (_L(1.0, rb, rp), 1.2509, False)}, decision="a"))["calibration"]["k_hub_check"]
    assert kh["wheels"] == [] and kh["k_hub_l3raw_changed"] and not kh["l3raw_check"]["in_force"]
    L = {s: _L(s, rb, rp) for s in SS}                                                # зеркальный мир: множитель base > 1
    cs, res = _one({s: (yr if s == 1.0 else yr * (1.0 + c1) / L[1.0] * L[s]) for s in SS}, {s: (c1 if s == 1.0 else 0.0) for s in SS},
                   rb, rp, rav, "r21")
    d = LC.check(res, cs, calib=_calib2({"r21": (L[1.0], 1.2509, True)}))
    kh = d["calibration"]["k_hub_check"]
    assert kh["l3raw_conservative"] is True and kh["k_hub_l3raw_changed"] is False and "не меняется" in d["calibration"]["action"]
    assert "factor_measured base" in d["calibration"]["action"] and d["verdict"] == "подтверждена"


def test_soften_check():
    """смягчение c -> a (FIXTURE): fine следует Ламе (доля 1) - условие выполнено; fine - 0,6 Ламе (base при s = 1 ниже на 2 %, допуск
    0,042): подтверждена в полосе 1 ± 0,5, но доля вне 1 ± TOL/(L_max − 1) - смягчение не обосновано, вариант c остаётся"""
    L1 = _L(1.0)
    for share, ok in ((1.0, True), (0.6, False)):
        yf = {s: Y0 * (1.0 + share * (_L(s) - 1.0)) for s in SS}
        cs, res = _one({s: (yf[s] / 1.02 if s == 1.0 else yf[s]) for s in SS}, {s: (0.02 if s == 1.0 else 0.0) for s in SS})
        d = LC.check(res, cs, calib=_calib())
        sf = d["physics"]["soften_c_to_a"]
        assert d["verdict"] == "подтверждена" and sf["ok"] is ok and sf["band"] == pytest.approx(LC.TOL / (L1 - 1.0), rel=1e-3), share
        assert sf["formula_error_at_share_band"][1] == pytest.approx(0.5 * (L1 - 1.0), rel=1e-3)
        assert ("смягчение c -> a возможно" in d["physics"]["action"]) is ok and ("НЕ обосновано" in d["physics"]["action"]) is (not ok)
        assert "0,5·(L − 1)" not in d["physics"]["action"] and "в полосе" in d["physics"]["action"]
    assert "смягчение c -> a" not in LC.action_physics("отвергнута") and LC.soften_check([], None) is None


def test_noise_draw_and_runs():
    """шум перестроения сетки: розыгрыш воспроизводим по зерну, s = 1 - итог источника, σ = 0 - мир без шума; σ mesh_term ≈ √3·σ
    (предел MT_NOISE - две такие σ); noise_runs воспроизводим; N(0, 1) по Боксу - Мюллеру (FIXTURE: числа lame_src r21)"""
    yr, rp, rb, c1, rav = SRC["r21"]
    src = dict(run="FIXTURE", key="r21", part="comp2", yr=yr, r_peak=rp, r_bore=rb, conv_hub=c1, r2=R2, z_peak=ZB, z_back=ZB,
               back_face=True, double_sided=False, R_av_m=rav, calib_used=True, same_point=True)
    pts = LC.scenario_points(src, list(SS))
    ys, cs = pts["fine_lame_point"]
    a = LC.noise_draw(ys, cs, list(SS), 0.006, random.Random("FIXTURE"))
    b = LC.noise_draw(ys, cs, list(SS), 0.006, random.Random("FIXTURE"))
    assert a == b and a[0][1.0] == ys[1.0] and a[1][1.0] == cs[1.0] and a[0][0.5] != ys[0.5]
    z = LC.noise_draw(ys, cs, list(SS), 0.0, random.Random("FIXTURE"))
    assert all(z[0][s] == pytest.approx(ys[s], rel=1e-12) and z[1][s] == pytest.approx(cs[s], abs=1e-12) for s in SS)
    rng = random.Random("FIXTURE-2")
    g = [LC._gauss(rng) for _ in range(20000)]
    assert abs(np.mean(g)) < 0.03 and np.std(g) == pytest.approx(1.0, abs=0.03)
    mt = []
    for _ in range(4000):
        _, cv = LC.noise_draw(ys, cs, list(SS), 0.006, rng)
        mt.append((cv[0.5] + cv[0.25]) / 2.0 - cv[1.0])
    assert np.std(mt) == pytest.approx(math.sqrt(3.0) * 0.006, rel=0.08) and LC.MT_NOISE == pytest.approx(2.0 * math.sqrt(3.0) * LC.NOISE_SIGMA)
    r1 = LC.noise_runs("FIXTURE:r21/comp2", src, list(SS), pts, n=30, sigmas=(0.006,))
    r2 = LC.noise_runs("FIXTURE:r21/comp2", src, list(SS), pts, n=30, sigmas=(0.006,))
    assert r1 == r2 and set(r1) == set(LC.NOISE_WORLDS) and all(len(v["0.006"]) == 30 for v in r1.values())
    r0 = LC.noise_runs("FIXTURE:r21/comp2", src, list(SS), pts, n=5, sigmas=(0.0,))
    assert all(set(v["0"]) == {LC.wheel_verdict("FIXTURE:r21/comp2", src, {s: LC._synth(src, s, pts[w][0][s], pts[w][1][s]) for s in SS})["verdict"]}
               for w, v in r0.items())
    assert LC._freq(["подтверждена", "не решено", "не решено", "отвергнута"]) == {"подтверждена": 0.25, "отвергнута": 0.25, "не решено": 0.5}


def test_remesh_evidence():
    """оценка шума по двум итогам (FIXTURE): пары с той же точкой пика и другой сеткой; пара с той же сеткой - тождество счёта; пара с
    другой точкой пика и fine с |conv| > CONV_LIM - не входят"""
    def res(vals):
        out = []
        for key, (yr, conv, n, rp) in vals.items():
            v = _variant(1, 1.0, yr, r_peak=rp, conv=conv)
            v.update(key=key)
            v["parts"][0]["mesh"]["n_nodes"] = n
            out.append(v)
        return dict(variants=out)
    a = res(dict(p=(1.00, 0.05, 40000, RP), q=(1.10, 0.20, 40000, RP), same=(1.2, 0.03, 41000, RP), moved=(1.0, 0.0, 40000, RP)))
    b = res(dict(p=(1.01, 0.04, 39000, RP), q=(1.09, 0.21, 39500, RP), same=(1.2, 0.03, 41000, RP), moved=(1.0, 0.0, 39000, RP * 1.1)))
    ev = LC.remesh_evidence(a, b, "comp2", ("a", "b"))
    assert [p["key"] for p in ev["pairs"]] == ["p", "q"] and ev["same_mesh"] == [dict(key="same", identical=True)]
    db = [1.01 / 1.00 - 1.0, 1.09 / 1.10 - 1.0]
    df = 1.01 * 1.04 / 1.05 - 1.0
    assert ev["pairs"][1]["d_fine"] is None and ev["n_base"] == 2 and ev["n_fine"] == 1
    assert ev["sigma_base"] == pytest.approx(math.sqrt((db[0] ** 2 + db[1] ** 2) / 2 / 2), rel=2e-3)
    assert ev["sigma_fine"] == pytest.approx(abs(df) / math.sqrt(2.0), rel=2e-3) and ev["noise_sigma"] == LC.NOISE_SIGMA


def test_pin_check_and_strict(tmp_path):
    """правило закреплено ожиданием до счёта (FIXTURE): check с тем же ожиданием - pin ok; другая константа, другой sha256
    lame_check.py, другой предел mesh_term колеса или другой файл случаев - pin не ok (ВНИМАНИЕ в действии); --strict - отказ"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    ex = json.loads(json.dumps(LC.expect(cs, noise_n=5), ensure_ascii=False))
    res = _results(cs, lambda w, s: Y0 * _L(s))
    d = LC.check(res, cs, expect_doc=ex, expect_sha="FIXTURE")
    assert d["pin"]["ok"] and d["pin"]["diffs"] == [] and d["lame_check_sha256"] == LC.code_sha() == d["pin"]["lame_check_sha256"]
    assert d["expect_sha256"] == "FIXTURE" and not d["physics"]["action"].startswith("ВНИМАНИЕ")
    assert LC.check(res, cs, expect_doc=ex, strict=True)["pin"]["ok"]
    bad = []
    for path, val in ((("pinned", "tol"), 0.03), (("pinned", "noise_sigma"), 0.005), (("lame_check_sha256",), "0" * 64),
                      (("wheels", 0, "tol_wheel", "mesh_term_cap"), 0.025), (("wheels", 0, "tol_wheel", "rich_guard"), 0.01),
                      (("cases_sha256",), "f" * 64)):
        e = json.loads(json.dumps(ex))
        x = e
        for k in path[:-1]:
            x = x[k]
        x[path[-1]] = val
        r = LC.check(res, cs, "e" * 64 if path == ("cases_sha256",) else None, expect_doc=e)
        assert not r["pin"]["ok"] and r["physics"]["action"].startswith("ВНИМАНИЕ"), path
        bad.append(r["pin"]["diffs"])
        with pytest.raises(SystemExit):
            LC.check(res, cs, "e" * 64 if path == ("cases_sha256",) else None, expect_doc=e, strict=True)
    assert any("tol" in x[0] for x in bad) and any("lame_check.py sha256" in x[0] for x in bad) and any("mesh_term_cap" in x[0] for x in bad)
    with pytest.raises(SystemExit):
        LC.check(res, cs, strict=True)                                              # --strict без --expect - отказ
    assert LC.check(res, cs)["pin"] is None
    cp, rp, ep, op = tmp_path / "cases.json", tmp_path / "res.json.gz", tmp_path / "expect.json", tmp_path / "out.json"
    cp.write_text(json.dumps(cs), encoding="utf-8")
    with gzip.open(rp, "wt", encoding="utf-8") as fh:
        json.dump(res, fh)
    assert LC.main(["expect", "--cases", str(cp), "--calib", "none", "--noise-n", "5", "--out", str(ep)]) == 0
    assert LC.main(["check", "--results", str(rp), "--cases", str(cp), "--calib", "none", "--expect", str(ep), "--strict", "--out", str(op)]) == 0
    out = json.load(open(op, encoding="utf-8"))
    assert out["pin"]["ok"] and out["expect_sha256"] == LC._sha(str(ep)) and out["expect"] == "expect.json"
    e = json.load(open(ep, encoding="utf-8"))
    e["pinned"]["share_band"] = 0.4
    ep.write_text(json.dumps(e), encoding="utf-8")
    with pytest.raises(SystemExit):
        LC.main(["check", "--results", str(rp), "--cases", str(cp), "--calib", "none", "--expect", str(ep), "--strict"])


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
    assert LC.main(["expect", "--cases", str(cp), "--calib", "none", "--noise-n", "5", "--out", str(op)]) == 0
    assert json.load(open(op, encoding="utf-8"))["cases_sha256"] == LC._sha(str(cp))
    with pytest.raises(ValueError):                                                 # FIXTURE: масштаб дважды
        LC.series(cs["cases"] + [dict(cs["cases"][0], j=99)])
