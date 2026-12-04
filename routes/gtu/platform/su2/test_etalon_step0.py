"""Тесты etalon_step0.py без SU2: разбор экрана, сверка с регрессией, падение невязок, правка cfg.
Все журналы и числа ниже придуманы (FIXTURE), кроме таблиц REPLAY, которые сверяются с самим модулем."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import etalon_step0 as es  # noqa: E402

LOG_FIXTURE = """FIXTURE: придуманный журнал SU2
| Outer_Iter|  rms[Rho]|  rms[E]|
------------------------------ Begin Solver -----------------------------
|  Outer_Iter|  rms[Rho]|  rms[E]|  MassFlow|
|           0|  -4.000000|  -1.000000|  1.0000e+00|
|           1|  -3.500000|  -0.900000|  1.0000e+00|
|          49|  -5.000000|  -2.000000|  1.1000e+00|
|         100|  -7.600000|  -4.100000|  1.2000e+00|
|         200|  -8.000000|  -5.000000|  1.2000e+00|
some text | not a row |
"""


def test_screen_rows_and_replay_check():
    rows = es.screen_rows(LOG_FIXTURE)
    assert [r[0] for r in rows] == [0, 1, 49, 100, 200]
    ok = es.replay_check(rows, 100, [-7.6, -4.1, 1.2], 1e-5, n_phys=1)
    assert ok["found"] and ok["pass_tol"] and ok["max_abs_delta"] < 1e-12
    bad = es.replay_check(rows, 100, [-7.6, -4.0, 1.2], 1e-5, n_phys=1)
    assert bad["found"] and not bad["pass_tol"] and abs(bad["resid_cols_max_abs_delta"] - 0.1) < 1e-9
    assert bad["phys_cols_max_rel_delta"] < 1e-12
    missing = es.replay_check(rows, 5, [-7.6, -4.1, 1.2], 1e-5, n_phys=1)
    assert not missing["found"] and not missing["pass_tol"]


def test_residual_metrics_drop_and_reach():
    rows = es.screen_rows(LOG_FIXTURE)
    m = es.residual_metrics(rows, [0, 1])
    c0 = m["cols"]["0"]
    assert c0["start_max50"] == -3.5 and abs(c0["drop_orders"] - 4.5) < 1e-9
    assert c0["iter_drop_3"] == 100 and c0["iter_drop_4"] == 100 and c0["iter_drop_5"] is None
    assert m["cols"]["1"]["iter_drop_4"] == 200


def test_rewrite_cfg(tmp_path):
    src = tmp_path / "a.cfg"
    src.write_text("% FIXTURE\nRESTART_SOL= YES\nOUTER_ITER= 10\n% OUTER_ITER= 99\nMARKER_NRBC= (x)\n", encoding="utf-8")
    dst = tmp_path / "b.cfg"
    es.rewrite_cfg(src, dst, {"RESTART_SOL": "NO", "OUTER_ITER": 30000, "NEW_KEY": "1"}, drop=["MARKER_NRBC"])
    text = dst.read_text(encoding="utf-8")
    assert "RESTART_SOL= NO" in text and "OUTER_ITER= 30000" in text and "NEW_KEY= 1" in text
    assert "MARKER_NRBC" not in text and "% OUTER_ITER= 99" in text
    assert text.count("OUTER_ITER= 30000") == 1


def test_history_metrics(tmp_path):
    p = tmp_path / "history.csv"
    lines = ['"Inner_Iter","rms[Rho]","MassFlowOut_1","Other"']
    lines += [f"{i},{-4 - i * 0.001},{1.0 + (0.01 if i < 1500 else 0.0)},{i}" for i in range(2000)]  # FIXTURE
    p.write_text("\n".join(lines) + "\n", encoding="utf-8")
    h = es.history_metrics(p, window=1000)
    assert h["rows"] == 2000 and "MassFlowOut_1" in h["cols"] and "Other" not in h["cols"]
    assert abs(h["cols"]["MassFlowOut_1"]["rel_change_last_1000"] - 0.01 / 1.0) < 1e-9


def test_replay_tables_shape():
    for name, t in es.REPLAY.items():
        assert len(t["serial"]) == len(t["parallel"]), name
        assert t["it"] in (5, 20), name
        assert 0 <= t["n_phys"] <= len(t["serial"]), name
    assert es.SCRATCH["jones"]["target"][8][1] == es.REPLAY["jones_turbocharger_restart"]["serial"][8]
    json.dumps(es.SCRATCH, default=str)


def test_strip_zone_lines(tmp_path):
    src = tmp_path / "m.su2"
    src.write_text("NZONE=  1\n\nIZONE=  1\nNDIME=  2\nNELEM= 0\n", encoding="latin-1")  # FIXTURE
    dst = tmp_path / "o.su2"
    es.strip_zone_lines(src, dst)
    assert dst.read_text(encoding="latin-1").splitlines()[1].startswith("NDIME")
