#!/usr/bin/env python3
"""parts3d.axial_parts: охлаждение (−175 K) - только у первых n_cool ступеней турбины газогенератора, как funnel_l1.strength
(CREEP_PER_STAGE: n_cool = concept.n_cool или 1 у охлаждаемого ротора).

Ошибка, которую ловят проверки (разбор отказов 3D L3 v3.3, 07.12.2026): parts3d снимал 175 K со ВСЕХ ступеней охлаждаемого ротора,
и 3D считала неохлаждаемую 2-ю ступень ГГ при 648 °C вместо 823 °C (r21_j428), то есть скрывала отказ по ползучести, который правило
уровня 1 видит. Придуманные варианты - FIXTURE (правило 18); вторая проверка - на настоящей записи r21_j428 файла случаев L3 v3.3
(температура ступени - meanline записи). ccx и gmsh не нужны. Запуск: python3 -m pytest -q test_parts3d_n_cool.py
"""
import json
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import parts3d as P  # noqa: E402

DISC = dict(sigma_d_MPa=400.0, t_rim=0.02)                                  # FIXTURE


def _st(k, T_rel_in_K):
    """ступень осевой турбины записи уровня 1 (FIXTURE: числа придуманные)"""
    return dict(stage=k, Dm=0.40, H3=0.05 + 0.01 * k, H2=0.04 + 0.01 * k, T_rel_in=T_rel_in_K, bx_R=0.03, chord_R=0.035, phi=0.55,
                alpha2_deg=65.0, AN2=2e7 * k)


def _v(n_cool=None, cooled=True, strength_n_cool=None, nt=3):
    """вариант с осевой турбиной ГГ из nt ступеней (FIXTURE). Охлаждаемость - как parts3d._cooled: T_blade_C 1-й ступени ниже
    T_rel_in больше чем на 50 K"""
    T = [1250.0, 1120.0, 1000.0][:nt]                                       # FIXTURE, K
    t = dict(T_blade_C=T[0] - 273.15 - (175.0 if cooled else 0.0), disc=DISC)
    if strength_n_cool is not None:
        t["n_cool"] = strength_n_cool
    c = dict(turb="О", nt=nt, zn=40, zt=60, m_tw="литьё", mat_tw="K418", cool="K" if cooled else "U", rotors=1)
    if n_cool is not None:
        c["n_cool"] = n_cool
    return dict(n_rpm=15000.0, concept=c, geometry=dict(combustor=dict(injectors=12)),
                meanline=dict(turbine=dict(stages=[_st(k + 1, T[k]) for k in range(nt)])), strength=dict(turb=t)), T


def _Tb(v):
    parts, pending = P.axial_parts(v, "turb")
    assert not pending
    return [p["T_spec"]["T_blade"] for p in parts]


def test_only_first_stage_cooled_by_default():
    v, T = _v()
    assert P._n_cool(v, 3) == 1
    tb = _Tb(v)
    assert tb[0] == pytest.approx(T[0] - 273.15 - 175.0)                     # 1-я - T_blade_C уровня 1 (охлаждаемая)
    assert tb[1] == pytest.approx(T[1] - 273.15) and tb[2] == pytest.approx(T[2] - 273.15)   # 2-я и 3-я - без охлаждения


def test_concept_n_cool_two():
    v, T = _v(n_cool=2)
    tb = _Tb(v)
    assert tb[1] == pytest.approx(T[1] - 273.15 - 175.0) and tb[2] == pytest.approx(T[2] - 273.15)


def test_strength_n_cool_when_concept_has_none():
    """запись уровня 1 нового кода (strength.turb.n_cool) - если в концепции (compact) поля n_cool нет"""
    v, T = _v(strength_n_cool=2)
    assert P._n_cool(v, 3) == 2 and _Tb(v)[1] == pytest.approx(T[1] - 273.15 - 175.0)
    v, T = _v(n_cool=1, strength_n_cool=2)                                  # концепция - первой
    assert _Tb(v)[1] == pytest.approx(T[1] - 273.15)


def test_uncooled_rotor_and_clamp():
    v, T = _v(cooled=False, n_cool=2)
    assert P._n_cool(v, 3) == 0 and _Tb(v) == pytest.approx([x - 273.15 for x in T])
    v, T = _v(n_cool=5, nt=2)                                               # n_cool больше числа ступеней - все охлаждаются
    assert P._n_cool(v, 2) == 2 and _Tb(v)[1] == pytest.approx(T[1] - 273.15 - 175.0)


def test_power_turbine_never_cooled():
    v, T = _v(n_cool=2)
    v["meanline"]["power_turbine"] = dict(stages=[_st(1, 950.0), _st(2, 880.0)])          # FIXTURE
    v["geometry"]["power_turbine"] = dict(n_rpm=14950.0)
    v["strength"]["pt"] = dict(disc=DISC)
    parts, _ = P.axial_parts(v, "pt")
    assert [p["T_spec"]["T_blade"] for p in parts] == pytest.approx([950.0 - 273.15, 880.0 - 273.15])


def test_real_case_r21_turb2_uncooled():
    """r21_j428 (L3 v3.3, класс охлаждения P с печатным ротором -> охлаждаемый, n_cool в записи нет -> 1): 2-я ступень ГГ - при
    T_rel_in записи (823,19 °C по разбору), а не на 175 K холоднее (648,19 °C - как считала 3D bfd5)"""
    doc = json.load(open(os.path.join(HERE, "fea3d_cases_l3_v33.json"), encoding="utf-8"))
    v = next(c for c in doc["cases"] if c["key"] == "r21_j428")
    st = v["meanline"]["turbine"]["stages"]
    assert P._cooled(v) and P._n_cool(v, len(st)) == 1
    tb = _Tb(v)
    assert tb[0] == pytest.approx(float(v["strength"]["turb"]["T_blade_C"]))
    assert tb[1] == pytest.approx(float(st[1]["T_rel_in"]) - 273.15) and tb[1] == pytest.approx(823.19, abs=0.01)
