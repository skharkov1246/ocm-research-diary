"""Задание продувки диска гибрида (disc_purge_hyb.py): поля итога по обеим границам вопроса 230-250 K и файл задач (pytest).

python3 -m pytest -q routes/gtu/funnel/test_disc_purge_hyb.py
CalculiX здесь не запускается: disc_thermal подменён (FIXTURE - придуманные температуры, только для проверки полей итога).
"""
import hashlib
import json
import os
import sys
import types

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import disc_purge_hyb as D  # noqa: E402


def _fake_dt(T_rim):
    """FIXTURE: disc_thermal с заданной температурой обода, без ccx"""
    m = types.ModuleType("disc_thermal")
    m.PURGE_DEFAULT = None
    m.bc_from_variant = lambda case, v, cid, purge=True: dict(x_rot=0.0, cooled_rotor=False, G_core=24.0, bleed_ok=True, flags=[])
    m.solve = lambda case, bc: dict(summary=dict(T_rim_mid_C=T_rim, T_hub_mid_C=T_rim - 50.0, T_air_in_C=276.0,
                                                 m_face_F1_kg_s=0.1, m_face_F3_kg_s=0.1),
                                    quality=dict(passed=True, converged=True, fe_balance=0.001, air_balance=0.001), flags=[])
    return m


def _case(Tb):
    return dict(id="FIXTURE:turb_disc", t41_C=960.0, purge=0.005, Tb_C=Tb, case={},
                expect_make_model=dict(x_rot=0.0, cooled_rotor=False))


def test_drop_both_bounds(monkeypatch):
    """перепад Tb - обод сравнивается с обеими границами вопроса (230 и 250 K), а не только с нижней"""
    assert D.DROP_ASK == (230.0, 250.0)
    for T_rim, lo, hi, ok650 in ((660.0, True, False, False), (640.0, True, True, True), (680.0, False, False, False)):
        monkeypatch.setitem(sys.modules, "disc_thermal", _fake_dt(T_rim))
        r = D._one((_case(900.0), {}))                                     # FIXTURE: Tb 900 °C
        assert "error" not in r, r
        assert r["drop_K"] == round(900.0 - T_rim, 2) and r["drop_ask_K"] == [230.0, 250.0]
        assert (r["drop_ge_lo"], r["drop_ge_hi"], r["rim_ok_650"]) == (lo, hi, ok650)
        assert "drop_in_ask" not in r


def test_make_model_mismatch_is_case_error(monkeypatch):
    """make_model на машине не тот, что при prepare, - отказ случая, а не итог"""
    monkeypatch.setitem(sys.modules, "disc_thermal", _fake_dt(640.0))
    x = dict(_case(900.0), expect_make_model=dict(x_rot=0.02, cooled_rotor=True))
    assert "make_model" in D._one((x, {}))["error"]


def test_jobs_file_pins_and_plan_check():
    """закоммиченный файл задач собран по текущим файлам (sha256 пинов) и с холостым plan (код 0)"""
    jobs = json.load(open(os.path.join(D.REPO, D.JOBS_REL), encoding="utf-8"))
    pins = jobs["input"]["code_sha256"]
    assert set(pins) == set(D.CODE) | {D.IN_REL}
    for rel, h in pins.items():
        assert hashlib.sha256(open(os.path.join(D.REPO, rel), "rb").read()).hexdigest() == h, rel
    setup0 = jobs["jobs"][0]["container_setup"][0]
    assert all(h in setup0 for h in pins.values())
    pc = jobs["plan_check"]
    assert pc["exit_code"] == 0 and " plan " in pc["command"] and D.JOBS_REL in pc["command"]
    assert any(x.startswith("[план] прогноз пакета") for x in pc["lines"])
