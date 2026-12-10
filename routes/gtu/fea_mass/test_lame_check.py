#!/usr/bin/env python3
"""lame_check.py - вердикт серии l3_lame (поправка Ламе) по слитому итогу 3D. Все итоги здесь - FIXTURE (числа придуманные,
правило 18): пики ступицы, построенные по формуле Ламе (подтверждена), без влияния отверстия (отвергнута), с несошедшейся сеткой
(база fine), без данных, без воспроизведения s = 1, с пиком на ободе (не решено). Формула - та же, что у калибровки L1 v3.5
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


def _L(s, rb=RB, rp=RP):
    """формула Ламе по Мизесу, записанная в проверке независимо от lame_check"""
    return math.sqrt(1.0 + 3.0 * (s * rb / rp) ** 4)


def _variant(j, s, yr, r_peak=RP, conv=0.02, same=True, status="ok", r_bore=None):
    """FIXTURE: вариант итога fea_mass merge с одной деталью comp2"""
    at = dict(r=r_peak, z=0.1, T_C=150.0)
    hub = dict(yield_ratio_avg=yr, yield_at=at, at=at if same else dict(r=r_peak * 1.3, z=0.05, T_C=150.0), vm_peak_avg_MPa=700.0)
    mesh = dict(r_bore=(s * RB) if r_bore is None else r_bore, r2=R2, n_nodes=40000)
    part = dict(id="comp2", status=status, mesh=mesh, static=dict(steps=[dict(rpm_frac=1.0, regions=dict(hub=hub))]))
    if s != 1.0:
        mesh.update(r_bore_ref=RB, core_bore_scale=s)
        part["bore_scale"] = dict(scale=s, excl_r=2 * RB, hub_own=dict(yield_ratio_avg=yr * 1.05, yield_at=dict(r=2 * s * RB)))
    return dict(j=j, key=f"w_s{round(100 * s):03d}", parts=[part], conv=dict(comp2=dict(vm_hub_avg=conv)))


def _cases(wheels):
    """FIXTURE: файл случаев серии - wheels {имя: (yr источника, r_пика, conv источника)}"""
    cs = []
    for i, (w, (yr, rp, cv)) in enumerate(wheels.items()):
        src = dict(run="FIXTURE", key=w, part="comp2", yr=yr, r_peak=rp, r_bore=RB, conv_hub=cv)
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


def test_unconverged_uses_fine_basis():
    """s = 1 - пик base завышен (conv −0,43, как r26_j53): по сетке fine yr·(1 + conv) следует Ламе - подтверждена"""
    cs = _cases(dict(a=(Y0 * _L(1.0) / 0.57, RP, -0.43)))
    conv = {1.0: -0.43, 0.5: -0.05, 0.25: -0.04}                                     # FIXTURE
    res = _results(cs, lambda w, s: Y0 * _L(s) / (1.0 + conv[s]), a={s: dict(conv=c) for s, c in conv.items()})
    [r] = LC.check(res, cs)["wheels"]
    assert r["basis"] == "fine" and r["verdict"] == "подтверждена" and abs(r["dev"]) < 1e-9 and r["unconverged"] == ["1"]
    base = LC.check(dict(res, variants=[dict(v, conv=dict(comp2=dict(vm_hub_avg=0.0))) for v in res["variants"]]), cs)["wheels"][0]
    assert base["basis"] == "base" and base["verdict"] == "отвергнута"               # та же сетка base без пересчёта - отказ
    far = _results(cs, lambda w, s: Y0 * _L(s) / (1.0 + conv[s]), a={s: dict(conv=c, same=(s != 1.0)) for s, c in conv.items()})
    [r] = LC.check(far, cs)["wheels"]
    assert r["verdict"] == "не решено" and "разные точки" in r["why"][0]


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
    assert a["lame_s1"] == pytest.approx(_L(1.0), rel=1e-5) and a["basis"] == "base" and u["basis"] == "fine"
    for s in ("0.5", "0.25"):
        assert a["pred"][s]["yr"] == pytest.approx(Y0 * _L(float(s)), rel=1e-5)
    assert a["no_effect"]["verdict"] == ("отвергнута" if _L(1.0) - 1.0 > LC.TOL else "подтверждена")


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
