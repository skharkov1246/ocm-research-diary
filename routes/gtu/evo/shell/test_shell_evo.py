"""Проверки прогона эволюции семейства «корпус-оболочка и рама» (shell_evo.py) — pytest, без ccx и без AWS.

Ревью 04.12.2026: run-part отказывает, пока частоты быстрой модели не откалиброваны по ccx (кроме --allow-uncalibrated и
--legacy); конфигурация несёт критерий частот и его статус; остров MAP-Elites на малом числе оценок; сводка ограничений;
затравки владельца прежней длины генома дополняются.
"""
import argparse
import json
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))

import shell_evo as SE  # noqa: E402
import shell_model as SM  # noqa: E402


def _ns(tmp_path, **kw):
    a = dict(variant="оболочка", evals=4, batch=4, seed=7, n_islands=2, n_parts=2, part=0, workers=1, picks=None,
             out=str(tmp_path), legacy=False, allow_uncalibrated=False)
    a.update(kw)
    return argparse.Namespace(**a)


def test_config_freq_criterion_and_status():
    cfg = SE.config("оболочка", 10, 4, 7, 2)
    fq = cfg["freq"]
    assert fq["status"] == SM.FREQ_STATUS_UNCAL and fq["unc"] == 1.0 and fq["half_width"] == 0.15
    assert "решение владельца 03.12.2026" in fq["criterion"]
    old = SE.config("оболочка", 10, 4, 7, 2, legacy=True)["freq"]
    assert old["status"] == "legacy" and "1.15" in old["criterion"]
    assert SE.config("оболочка", 10, 4, 7, 2)["code"] == cfg["code"]          # хэш кода стабилен в одном процессе


def test_run_part_refuses_uncalibrated(tmp_path, monkeypatch):
    """без --allow-uncalibrated run-part не считает (ревью 04.12.2026: прежде только предупреждение)"""
    called = []
    monkeypatch.setattr(SE.IS, "run_part", lambda *a, **k: called.append(1) or [])
    assert not SM.freq_unc_info()["calibrated"]
    with pytest.raises(SystemExit) as ex:
        SE.cmd_run_part(_ns(tmp_path))
    assert "--allow-uncalibrated" in str(ex.value) and called == []
    SE.cmd_run_part(_ns(tmp_path, allow_uncalibrated=True))
    man = json.load(open(os.path.join(tmp_path, "islands", "оболочка", "part_000_of_002.json"), encoding="utf-8"))
    assert man["allow_uncalibrated"] is True and man["freq_status"] == SM.FREQ_STATUS_UNCAL
    SE.cmd_run_part(_ns(tmp_path, legacy=True))                                # прежний критерий — без отказа
    man = json.load(open(os.path.join(tmp_path, "islands", "оболочка", "part_000_of_002.json"), encoding="utf-8"))
    assert man["freq_status"] == "legacy" and man["allow_uncalibrated"] is False


def test_run_part_calibrated_runs(tmp_path, monkeypatch):
    monkeypatch.setattr(SM, "FREQ_UNC", 1.2)                                   # FIXTURE: условный множитель
    monkeypatch.setattr(SM, "FREQ_UNC_SOURCE", "FIXTURE: калибровка (пример)")
    monkeypatch.setattr(SE.IS, "run_part", lambda *a, **k: [])
    SE.cmd_run_part(_ns(tmp_path))
    man = json.load(open(os.path.join(tmp_path, "islands", "оболочка", "part_000_of_002.json"), encoding="utf-8"))
    assert man["freq_status"].startswith("откалибрована по ccx") and man["allow_uncalibrated"] is False


def test_run_island_small():
    """остров на малом числе оценок: архив не пуст, история и метаданные на месте, повтор с тем же сидом — тот же архив"""
    cfg = SE.config("оболочка", 8, 4, 7, 1)
    h = SE.IS.config_hash(cfg)
    r1 = SE.run_island(0, "оболочка", 8, 4, 7, h)
    r2 = SE.run_island(0, "оболочка", 8, 4, 7, h)
    assert r1["config_hash"] == h and r1["evals"] == 8 and r1["archive"]["elites"]
    key = lambda r: sorted(json.dumps(e.get("genome"), default=float) for e in r["archive"]["elites"])   # noqa: E731
    assert key(r1) == key(r2)
    e = r1["archive"]["elites"][0]
    assert set(e["meta"]["cons"]) >= {"freq", "u_wall"} and e["objs"]["freq_status"] == SM.FREQ_STATUS_UNCAL


def test_cons_summary():
    els = [dict(meta=dict(cons=dict(freq=0.3, u_wall=0.0, mass=0.0))),           # FIXTURE: условные ограничения
           dict(meta=dict(cons=dict(freq=0.1, u_wall=0.2, mass=0.0))),           # FIXTURE
           dict(meta=dict(cons=dict(freq=0.0, u_wall=0.0, mass=0.0))),           # FIXTURE
           dict(meta={})]
    s = SE.cons_summary(els)
    assert s == {"freq": dict(violated=2, only=1), "u_wall": dict(violated=1, only=0)}
    assert list(s) == ["freq", "u_wall"]                                       # по убыванию нарушений


def test_init_genomes_pads_short_picks():
    """затравки владельца прежней длины генома дополняются генами по умолчанию — та же форма"""
    g_full = SM.encode(SM.reference_params("оболочка"))
    short = list(g_full[:SM.DIM_V1])
    G0 = SE.init_genomes("оболочка", dict(genomes=[short]))
    assert len(G0) == len(SM.REF_KINDS) + 1 and all(len(g) == SM.DIM for g in G0)
    assert SM.decode(G0[-1]) == SM.decode(SM.pad_genome(np.asarray(short)))
    assert len(SE.init_genomes("оболочка", None)) == len(SM.REF_KINDS)
