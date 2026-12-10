#!/usr/bin/env python3
"""lame_check.py - вердикт серии l3_lame (поправка Ламе) по слитому итогу 3D. Все итоги здесь - FIXTURE (числа придуманные,
правило 18): пики ступицы, построенные по формуле Ламе (подтверждена), без влияния отверстия (отвергнута), с несошедшейся сеткой
(«не решено», колесо вне калибровки - вне сводного), со сдвигом сетки base между s (сверка с fine - «не решено»), без данных, без
воспроизведения s = 1, с пиком на ободе (не решено). База - всегда сетка base. Формула - та же, что у калибровки L1 v3.5
(calib_l1_from_3d.lame_mises). Запуск: python3 -m pytest -q test_lame_check.py
"""
import gzip
import json
import math
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lame_check as LC              # noqa: E402

RB = 0.0085                          # FIXTURE: r_отв при s = 1, м
RP = 0.0190                          # FIXTURE: r пика ступицы, м
R2 = 0.2400                          # FIXTURE
ZB = 0.1000                          # FIXTURE: z задней грани


def _L(s, rb=RB, rp=RP):
    """формула Ламе по Мизесу, записанная в проверке независимо от lame_check"""
    return math.sqrt(1.0 + 3.0 * (s * rb / rp) ** 4)


def _variant(j, s, yr, r_peak=RP, conv=0.02, same=True, status="ok", r_bore=None, z=ZB, n_avg=5):
    """FIXTURE: вариант итога fea_mass merge с одной деталью comp2 (conv None - сетки fine нет)"""
    at = dict(r=r_peak, z=z, T_C=150.0)
    hub = dict(yield_ratio_avg=yr, yield_at=at, at=at if same else dict(r=r_peak * 1.3, z=0.05, T_C=150.0), vm_peak_avg_MPa=700.0,
               n_avg_elems=n_avg)
    mesh = dict(r_bore=(s * RB) if r_bore is None else r_bore, r2=R2, n_nodes=40000, double_sided=False, z_back=ZB)
    part = dict(id="comp2", status=status, mesh=mesh, static=dict(steps=[dict(rpm_frac=1.0, regions=dict(hub=hub))]))
    if s != 1.0:
        mesh.update(r_bore_ref=RB, core_bore_scale=s)
        part["bore_scale"] = dict(scale=s, excl_r=2 * RB, hub_own=dict(yield_ratio_avg=yr * 1.05, yield_at=dict(r=2 * s * RB)))
    cv = {} if conv is None else dict(comp2=dict(vm_hub_avg=conv, fine=dict(n_nodes=100000)))
    return dict(j=j, key=f"w_s{round(100 * s):03d}", parts=[part], conv=cv)


def _cases(wheels, calib_used=True):
    """FIXTURE: файл случаев серии - wheels {имя: (yr источника, r_пика, conv источника)}"""
    cs = []
    for i, (w, (yr, rp, cv)) in enumerate(wheels.items()):
        src = dict(run="FIXTURE", key=w, part="comp2", yr=yr, r_peak=rp, r_bore=RB, conv_hub=cv,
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


def test_confirmed_when_3d_follows_lame():
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02), b=(1.2 * _L(1.0), RP, 0.02)))
    res = _results(cs, lambda w, s: (Y0 if w == "a" else 1.2) * _L(s))
    d = LC.check(res, cs)
    assert d["verdict"] == "подтверждена" and d["counts"]["подтверждена"] == 2
    for r in d["wheels"]:
        assert abs(r["dev"]) < 1e-9 and r["basis"] == "base" and r["repro"]["ok"]
        assert r["factor_measured"] == pytest.approx(_L(1.0), rel=1e-5) and r["bore_effect_ratio"] == pytest.approx(1.0, abs=1e-3)
        assert r["per_s"]["0.25"]["n_avg_elems"] == 5 and r["scope"] == dict(double_sided=False, back_face={"1": True, "0.5": True, "0.25": True})
        assert r["consistency"]["ok"] and r["repro"]["conv"]["ok"] and not r["excluded"]
    d = LC.check(_results(cs, lambda w, s: (Y0 if w == "a" else 1.2) * _L(s), a={0.5: dict(z=ZB - 0.002)}), cs)   # пик не на грани
    assert d["verdict"] == "подтверждена" and d["wheels"][0]["scope"]["back_face"]["0.5"] is False           # справочно, не порог


def test_rejected_when_bore_has_no_effect():
    cs = _cases(dict(a=(Y0, RP, 0.02)))
    d = LC.check(_results(cs, lambda w, s: Y0), cs)                                 # yr от s не зависит
    [r] = d["wheels"]
    assert d["verdict"] == "отвергнута" and r["verdict"] == "отвергнута"
    assert r["dev"] == pytest.approx(_L(1.0) * sum(_L(s) for s in (0.5, 0.25)) / sum(_L(s) ** 2 for s in (0.5, 0.25)) - 1.0, rel=1e-5)
    assert r["dev"] > LC.TOL and r["factor_measured"] == pytest.approx(sum(_L(s) ** 2 for s in (0.5, 0.25)) / sum(_L(s) for s in (0.5, 0.25)), rel=1e-5)


def test_tolerance_edges():
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (1.019 if s < 1 else 1.0)), cs)
    assert d["verdict"] == "подтверждена" and d["wheels"][0]["dev"] == pytest.approx(0.019, rel=1e-5)
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) * (0.979 if s < 1 else 1.0)), cs)
    assert d["verdict"] == "отвергнута" and d["wheels"][0]["dev"] == pytest.approx(-0.021, rel=1e-5)


def test_one_rejected_wheel_rejects_series():
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02), b=(Y0, RP, 0.02)))
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) if w == "a" else Y0), cs)
    assert d["verdict"] == "отвергнута" and d["counts"] == {"подтверждена": 1, "отвергнута": 1, "не решено": 0}


def test_unconverged_never_switches_to_fine():
    """r26-подобное колесо (FIXTURE): base следует Ламе точно, пик fine от отверстия не зависит (conv(s) = σ_fine/σ_base(s) − 1,
    σ_fine постоянна; conv(1) = −0,4285, как r26_j53) - прежняя база fine дала бы «отвергнута». Теперь: «не решено», колесо вне
    калибровки - вне сводного вердикта"""
    yb = {s: 1.1732 / _L(1.0) * _L(s) for s in (1.0, 0.5, 0.25)}
    conv = {s: 0.57149 * yb[1.0] / yb[s] - 1.0 for s in yb}                      # FIXTURE
    kw = dict(u={s: dict(conv=conv[s]) for s in yb})
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02), u=(yb[1.0], RP, conv[1.0])), calib_used=dict(a=True, u=False))
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) if w == "a" else yb[s], **kw), cs)
    a, u = d["wheels"]
    assert a["verdict"] == "подтверждена" and a["basis"] == "base" and not a["excluded"]
    assert u["verdict"] == "не решено" and u["excluded"] and u["basis"] == "base" and u["unconverged"] == ["1", "0.5", "0.25"]
    assert any("сетка не сошлась" in x for x in u["why"]) and abs(u["dev"]) < 1e-9 and u["ref_verdict_base"] == "подтверждена"
    assert u["fine"]["dev"] > LC.TOL                                                 # fine - справочно: по нему вышло бы «отвергнута»
    assert d["verdict"] == "подтверждена" and d["excluded"] == ["FIXTURE:u/comp2"]
    cs2 = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02), u=(yb[1.0], RP, conv[1.0])))      # то же колесо в калибровке - блокирует
    d2 = LC.check(_results(cs2, lambda w, s: Y0 * _L(s) if w == "a" else yb[s], **kw), cs2)
    assert d2["wheels"][1]["verdict"] == "не решено" and not d2["wheels"][1]["excluded"] and d2["verdict"] == "не решено"
    # прежний FIXTURE: пик base при s = 1 завышен, conv −0,43 только у s = 1 - тоже «не решено», а не пересчёт на fine
    cs3 = _cases(dict(a=(Y0 * _L(1.0) / 0.57, RP, -0.43)))
    cv3 = {1.0: -0.43, 0.5: -0.05, 0.25: -0.04}                                      # FIXTURE
    [r] = LC.check(_results(cs3, lambda w, s: Y0 * _L(s) / (1.0 + cv3[s]), a={s: dict(conv=c) for s, c in cv3.items()}), cs3)["wheels"]
    assert r["verdict"] == "не решено" and r["unconverged"] == ["1"] and r["ref_verdict_base"] == "отвергнута"


def test_mesh_offset_between_scales_undecided():
    """FIXTURE: физика - Ламе точно, сетка fine верна (yr_fine = C·L(s)), а сетка base при s < 1 даёт на off меньше, чем при s = 1
    (conv(1) = −2 %, conv(s < 1) = 0,98/(1 − off) − 1). off = 2,1 %: по одной base - «отвергнута», сверка с fine - «не решено»;
    off = 0,5 % - подтверждена; off = 1,95 % - оба в допуске, но разница больше CONSIST_TOL - «не решено»"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, -0.02)))

    def run(off):
        cv = {s: (-0.02 if s == 1.0 else 0.98 / (1.0 - off) - 1.0) for s in (1.0, 0.5, 0.25)}
        res = _results(cs, lambda w, s: Y0 * _L(s) * (1.0 if s == 1.0 else 1.0 - off), a={s: dict(conv=c) for s, c in cv.items()})
        return LC.check(res, cs)["wheels"][0]
    r = run(0.021)
    assert r["ref_verdict_base"] == "отвергнута" and r["verdict"] == "не решено" and not r["consistency"]["ok"]
    assert r["dev"] == pytest.approx(-0.021, rel=1e-6) and abs(r["fine"]["dev"]) < 1e-9 and "исход решает сетка" in r["why"][0]
    r = run(0.005)
    assert r["verdict"] == "подтверждена" and r["consistency"]["ok"] and r["consistency"]["gap"] == pytest.approx(0.005, rel=1e-6)
    r = run(0.0195)                                                                  # base −1,95 %, fine 0: оба в допуске
    assert r["verdict"] == "не решено" and r["consistency"]["gap"] > LC.CONSIST_TOL


def test_peak_point_is_yield_at():
    """пик запаса (yield_at) и пик Мизеса (at) - разные точки (FIXTURE): L берётся в точке yield_at"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    [r] = LC.check(_results(cs, lambda w, s: Y0 * _L(s), a={s: dict(same=False) for s in (1.0, 0.5, 0.25)}), cs)["wheels"]
    assert r["verdict"] == "подтверждена" and abs(r["dev"]) < 1e-9 and r["lame_s1"] == pytest.approx(_L(1.0), rel=1e-6)
    assert r["per_s"]["1"]["same_point"] is False


def test_undecidable_cases():
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s) if s == 1.0 else None), cs)            # нет s < 1
    assert d["verdict"] == "не решено" and "нет итогов s < 1" in d["wheels"][0]["why"]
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
    d = LC.check(_results(cs, lambda w, s: Y0 * _L(s), a={0.5: dict(conv=None)}), cs)          # нет сетки fine у s = 0,5
    [r] = d["wheels"]
    assert d["verdict"] == "не решено" and r["fine"] is None and "нет conv" in r["why"][0] and r["ref_verdict_base"] == "подтверждена"


def test_peak_shift_uses_own_radius():
    """пик при s < 1 сместился (FIXTURE): L(s) берётся в своей точке, отклонение - по ней"""
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    rps = {1.0: RP, 0.5: 0.021, 0.25: 0.017}
    res = _results(cs, lambda w, s: Y0 * _L(s, rp=rps[s]), a={s: dict(r_peak=r) for s, r in rps.items()})
    [r] = LC.check(res, cs)["wheels"]
    assert r["verdict"] == "подтверждена" and abs(r["dev"]) < 1e-9
    assert r["per_s"]["0.5"]["r_peak_over_r_bore1"] == pytest.approx(0.021 / RB, rel=1e-5)


def test_expect_predictions():
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02), u=(1.3, RP, -0.43)))
    d = LC.expect(cs)
    a, u = d["wheels"]
    assert a["lame_s1"] == pytest.approx(_L(1.0), rel=1e-5) and a["basis"] == u["basis"] == "base"
    for s in ("0.5", "0.25"):
        assert a["pred"][s]["yr"] == pytest.approx(Y0 * _L(float(s)), rel=1e-5)
        assert u["pred"][s]["yr"] == pytest.approx(1.3 / _L(1.0) * _L(float(s)), rel=1e-5)   # сетка base, не yr·(1 + conv)
    assert a["no_effect"]["verdict"] == ("отвергнута" if _L(1.0) - 1.0 > LC.TOL else "подтверждена")
    assert not a["excluded_expected"] and a["expected"].startswith("решаемо")
    assert u["expected"].startswith("не решено") and not u["excluded_expected"] and d["aggregate_wheels"] == [a["wheel"], u["wheel"]]
    d = LC.expect(_cases(dict(a=(Y0 * _L(1.0), RP, 0.02), u=(1.3, RP, -0.43)), calib_used=dict(a=True, u=False)))
    assert d["wheels"][1]["excluded_expected"] and d["aggregate_wheels"] == ["FIXTURE:a/comp2"] and "двусторонние" in d["scope"]


def test_cases_sha_and_cli(tmp_path):
    cs = _cases(dict(a=(Y0 * _L(1.0), RP, 0.02)))
    res = _results(cs, lambda w, s: Y0 * _L(s))
    with pytest.raises(SystemExit):
        LC.check(dict(res, cases_sha256="0" * 64), cs, "f" * 64)                    # FIXTURE: итог по другому файлу случаев
    cp, rp, op = tmp_path / "cases.json", tmp_path / "res.json.gz", tmp_path / "out.json"
    cp.write_text(json.dumps(cs), encoding="utf-8")
    with gzip.open(rp, "wt", encoding="utf-8") as fh:
        json.dump(dict(res, cases_sha256=LC._sha(str(cp))), fh)
    assert LC.main(["check", "--results", str(rp), "--cases", str(cp), "--out", str(op)]) == 0
    out = json.load(open(op, encoding="utf-8"))
    assert out["verdict"] == "подтверждена" and out["results_sha256"] == LC._sha(str(rp))
    with gzip.open(rp, "wt", encoding="utf-8") as fh:
        json.dump(dict(variants=[]), fh)
    assert LC.main(["check", "--results", str(rp), "--cases", str(cp)]) == 2          # нет итогов - не решено
    assert LC.main(["expect", "--cases", str(cp), "--out", str(op)]) == 0
    assert json.load(open(op, encoding="utf-8"))["cases_sha256"] == LC._sha(str(cp))
    with pytest.raises(ValueError):                                                 # FIXTURE: масштаб дважды
        LC.series(cs["cases"] + [dict(cs["cases"][0], j=99)])
