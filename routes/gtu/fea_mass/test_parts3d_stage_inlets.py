#!/usr/bin/env python3
"""parts3d.comp_parts: колесо компрессора - по номеру ступени геометрии, вход - как funnel_l2.variant_case (тот же разбор ступеней).

Ошибка, которую ловят проверки: одномерная модель уровня 1 пишет только неосевые ступени, а parts3d брал ml по счёту
центробежных колёс и вход - по номеру ступени геометрии от стандартных условий. У ОЦ (осевые + центробежная) колесо получало
вход 288,15 K и 101 325 Па вместо выхода осевой части; у диагональной + центробежной - размеры диагональной ступени.
Все варианты здесь придуманные (FIXTURE, правило 18). Запуск: python3 -m pytest -q test_parts3d_stage_inlets.py
"""
import importlib.util
import math
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
FUNNEL = os.path.join(os.path.dirname(HERE), "funnel")
sys.path.insert(0, HERE)
import parts3d as P  # noqa: E402

P0, T0 = 101325.0, 288.15
ST = dict(PRs=3.0, eta_p=0.85, D2=0.40, b2=0.03, beta2b_deg=40.0, D1t=0.28, D1h=0.11, Zfull=11.0, cl=3e-4)   # FIXTURE


def _v(geo, ml, comp, pi=9.0):
    """минимальный вариант для comp_parts (FIXTURE)"""
    return dict(G=24.0, pi=pi, n_rpm=23000.0, concept=dict(cores=2, rotor_join="сварка", mat_cw="Ti", mat_tw="CM247LC", rotors=1),
                meanline=dict(compressor=ml), geometry=dict(compressor=geo), strength=dict(comp=comp))


def _oc(T_in=120.0):
    """ОЦ: две осевые ступени и центробежная; π 9, PRs центробежной 3 -> π осевой части 3 (FIXTURE)"""
    comp = [dict(stage=3, mat="Ti", T_in_C=T_in, T_out_C=260.0)] if T_in is not None else [dict(stage=3, mat="Ti", T_out_C=260.0)]
    return _v([dict(type="осевая", D=0.3), dict(type="осевая", D=0.32), dict(type="центробежная", blades=9, splitters=9)],
              [dict(ST, PRs=3.0)], comp)


def _wheels(v):
    out, pending = P.comp_parts(v)
    return {p["id"]: p for p in out}, {p["id"]: p for p in pending}


def test_oc_wheel_inlet_behind_axial_part():
    w, pend = _wheels(_oc())
    assert sorted(w) == ["comp3"] and sorted(pend) == ["comp1", "comp2"]
    g = w["comp3"]["geom"]
    assert w["comp3"]["stage"] == 3 and g["D2"] == pytest.approx(0.40)
    assert g["p01"] == pytest.approx(3 * P0, rel=1e-9)                                # не 101 325 Па
    assert g["T01"] == pytest.approx(120.0 + 273.15)                                   # T входа - strength.comp уровня 1
    assert w["comp3"]["T_spec"]["T_in"] == pytest.approx(120.0)


def test_oc_wheel_inlet_without_level1_T():
    g = _wheels(_oc(T_in=None))[0]["comp3"]["geom"]
    assert g["T01"] == pytest.approx(T0 * 3.0 ** (0.4 / (1.4 * P.AX_ETA_P)), rel=1e-9)
    assert g["p01"] == pytest.approx(3 * P0, rel=1e-9)


def test_diagonal_then_centrifugal_takes_second_meanline_stage():
    ml = [dict(ST, PRs=2.0, D2=0.20, eta_p=0.80), dict(ST, PRs=2.5, D2=0.25, eta_p=0.84)]
    v = _v([dict(type="диагональная", blades=13), dict(type="центробежная", blades=11, splitters=11)], ml,
           [dict(stage=2, mat="Ti", T_in_C=95.0, T_out_C=210.0)], pi=5.0)
    w, pend = _wheels(v)
    g = w["comp2"]["geom"]
    assert g["D2"] == pytest.approx(0.25) and g["PR"] == pytest.approx(2.5)            # не размеры диагональной ступени
    assert g["p01"] == pytest.approx(2.0 * P0, rel=1e-9)
    assert g["T01"] == pytest.approx(T0 * 2.0 ** (0.4 / (1.4 * 0.80)), rel=1e-9)
    assert w["comp2"]["T_spec"]["T_in"] == pytest.approx(95.0)                           # запись прочности - по номеру ступени
    assert sorted(pend) == ["comp1"]


def test_strength_record_without_stage_positional_only():
    ml = [dict(ST, PRs=2.0, D2=0.20), dict(ST, PRs=2.5, D2=0.25)]
    geo = [dict(type="диагональная", blades=13), dict(type="центробежная", blades=11, splitters=11)]
    w = _wheels(_v(geo, ml, [dict(mat="Ti", T_in_C=10.0), dict(mat="Ti", T_in_C=77.0, T_out_C=190.0)], pi=5.0))[0]
    assert w["comp2"]["T_spec"]["T_in"] == pytest.approx(77.0)                           # без stage - место среди неосевых
    w = _wheels(_v(geo, ml, [dict(stage=1, mat="Ti", T_in_C=10.0), dict(stage=5, mat="Ti", T_in_C=77.0)], pi=5.0))[0]
    assert w["comp2"]["T_spec"]["T_in"] == pytest.approx(w["comp2"]["geom"]["T01"] - 273.15)   # чужая ступень не берётся


def test_stage_count_mismatch_goes_pending():
    v = _oc()
    v["meanline"]["compressor"].append(dict(ST))                                        # 2 записи на 1 неосевую ступень
    w, pend = _wheels(v)
    assert w == {} and sorted(pend) == ["comp3"] and "не сопоставлены" in pend["comp3"]["why"]
    v = _oc()
    v["pi"] = 2.0                                                                         # π осевой части 2/3 < 1
    w, pend = _wheels(v)
    assert w == {} and "π осевой части" in pend["comp3"]["why"]


def test_compact_keeps_pi_for_oc_inlet():
    """файл случаев fea_mass - записи parts3d.compact: π двигателя в нём есть (без него вход колеса ОЦ не восстановить); запись без π -
    колесо ОЦ в pending с причиной, а не KeyError и не вход от стандартных условий"""
    v = dict(_oc(), j=1, idx=1, kv="KV-FIXTURE", arch="X", score=1.0, feasible=1)
    c = P.compact(v)
    assert c["pi"] == pytest.approx(9.0)
    assert _wheels(c)[0]["comp3"]["geom"]["p01"] == pytest.approx(3 * P0, rel=1e-9)
    c.pop("pi")
    w, pend = _wheels(c)
    assert w == {} and "нет π" in pend["comp3"]["why"]


def _funnel_l2_and_fixture():
    if FUNNEL not in sys.path:
        sys.path.insert(0, FUNNEL)
    try:
        import funnel_l2 as L2  # noqa: E402
    except Exception as e:                                                               # noqa: BLE001
        pytest.skip(f"funnel_l2 не импортируется: {type(e).__name__}")
    spec = importlib.util.spec_from_file_location("_tf_l2", os.path.join(FUNNEL, "test_funnel_l2.py"))
    tf = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tf)
    return L2, tf


@pytest.mark.parametrize("drop_T", [False, True])
def test_same_inlet_as_funnel_l2(drop_T):
    """один и тот же вариант ОЦ (FIXTURE из test_funnel_l2): вход и размеры колеса parts3d = задание уровня 2"""
    L2, tf = _funnel_l2_and_fixture()
    v = tf._variant_oc(1)
    if drop_T:
        v["strength"]["comp"][0].pop("T_in_C")
    a = L2.variant_case(v)["stages"][0]["args"]
    g = {p["id"]: p for p in P.comp_parts(v)[0]}["comp3"]["geom"]
    assert g["T01"] == pytest.approx(a["t01"], abs=0.006) and g["p01"] == pytest.approx(a["p01"], abs=0.06)
    assert g["D2"] == pytest.approx(a["d2"], abs=1e-5) and g["PR"] == pytest.approx(a["pr"], abs=1e-5)
    assert math.isclose(P.AX_ETA_P, L2.AX_ETA_P)


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-q"]))
