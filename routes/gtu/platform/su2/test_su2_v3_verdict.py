"""Тесты вердикта SU2 v3 (su2_v3_verdict.py), критериев v3.1, v3.2 и v3.3 (criteria_v3.py), перевердикта
(reverdict_v33.py) и линии частоты уровня 3 (l3_line.py) без SU2 и без AWS. Истории, точки линии и строки сводки в тестах придуманы (FIXTURE): по формату — как у SU2 v8.6.0
и factorial_su2, числа не из расчётов. Проверки на настоящих данных — по сводке прогона 7edd и файлу вердикта."""
import csv
import json
import math
import os
import random
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

import criteria_v3 as C3  # noqa: E402
import run_case as RC  # noqa: E402
import sweep_ramp as SW  # noqa: E402
import su2_v3_verdict as V  # noqa: E402
import l3_line as L3  # noqa: E402

CASES = os.path.normpath(os.path.join(HERE, "..", "..", "funnel", "aws", "l2_v31", "l2_cases_KV-3_m3900_v31.json"))


# ----------------------------------------------------------------------------------------------- v3.1 по числам
def nums(**kw):
    """FIXTURE числа расчёта: сошёлся до останова SU2 (−10), окна полные, дисбаланс 1,0 % (как у первого порядка)."""
    n = {"no_nan": True, "base_reached": True, "base_iters": 3000, "field_bad_frac": 0.0, "pr_last": 3.0,
         "eta_last": 0.70, "pr_1d": None, "drop_from_base_ref": 3.2, "rho_last": -10.0003, "slope_per_100_iter": -0.1,
         "sign_ok": True, "imbalance_mean": 0.010, "eta_range": 1e-4, "pr_range_rel": 2e-4, "m_in_range_rel": 1e-9,
         "m_out_range_rel": None}
    n.update(kw)
    return n


def test_crit_v31_thresholds_and_floor_match_template():
    assert C3.CRIT_V31["imb_tol"] == 0.015 and C3.CRIT["imb_tol"] == 0.005
    assert C3.CRIT_V31["su2_floor_log10"] == float(RC.NUMERICS["RES_MIN"])      # CONV_RESIDUAL_MINVAL шаблона
    assert C3.su2_floor(-10.0004) and C3.su2_floor(-12.0)
    assert not C3.su2_floor(-9.98) and not C3.su2_floor(float("nan")) and not C3.su2_floor(None)


def test_v31_from_numbers_cases():
    v = C3.v31_from_numbers(nums())
    assert v["verdict"] == "success" and v["su2_floor"] and v["failed"] == []
    assert v["unchecked"] == ["outflow_stable"]                    # сводка 7edd: истории выхода нет
    assert V.v3_from_numbers(nums())["verdict"] == "reached_base"  # строгий v3: дисбаланс 1 % > 0,5 %
    # невязка: не у порога и падение < 3 — established (всё прочее выполнено)
    v = C3.v31_from_numbers(nums(rho_last=-4.8, drop_from_base_ref=0.5, imbalance_mean=0.0005))
    assert v["verdict"] == "established" and v["failed"] == ["residual_converged"]
    # падение >= 3 без останова SU2 — тоже сходимость невязки
    assert C3.v31_from_numbers(nums(rho_last=-8.0, drop_from_base_ref=3.1))["verdict"] == "success"
    # останов SU2 по −10 — сходимость невязки и при падении < 3 порядков (правило v3.1); без останова — established
    v = C3.v31_from_numbers(nums(drop_from_base_ref=1.0))
    assert v["verdict"] == "success" and v["su2_floor"] and v["criteria"]["residual_converged"] is True
    v = C3.v31_from_numbers(nums(drop_from_base_ref=1.0, rho_last=-8.0))
    assert v["verdict"] == "established" and v["failed"] == ["residual_converged"]
    assert C3.v31_from_numbers(nums(imbalance_mean=0.02))["failed"] == ["imbalance_le_1p5pct"]
    assert C3.v31_from_numbers(nums(sign_ok=False))["verdict"] == "reached_base"
    # окна только внутри базы: короткая база — стабильность и дисбаланс не проверены, даже при останове SU2
    v = C3.v31_from_numbers(nums(base_iters=800))                  # окно дисбаланса 500 — полное, стабильности 1000 — нет
    assert v["verdict"] == "reached_base"
    assert {"eta_stable", "pr_stable", "inflow_stable"} <= set(v["failed"]) and "imbalance_le_1p5pct" not in v["failed"]
    assert "residual_not_growing" not in v["failed"]               # останов SU2 — невязка не растёт
    assert "imbalance_le_1p5pct" in C3.v31_from_numbers(nums(base_iters=400))["failed"]
    assert C3.v31_from_numbers(nums(no_nan=False))["verdict"] == "diverged"
    assert C3.v31_from_numbers(nums(base_reached=False))["verdict"] == "not_base"
    assert C3.v31_from_numbers(nums(m_out_range_rel=0.01))["failed"] == ["outflow_stable"]
    assert C3.v31_from_numbers(nums(m_out_range_rel=1e-6))["unchecked"] == []
    assert C3.v31_from_numbers(nums(pr_last=4.0, pr_1d=3.0))["failed"] == ["pr_eta_physical"]   # π > 1,3 π_1D
    assert C3.v31_from_numbers(nums(field_bad_frac=0.01))["failed"] == ["field_physical"]


def test_numbers_from_merged_row_fixture():
    r = {"verdict": "reached_base", "divergence": None,
         "drops": {"drop_from_base_ref": 3.4, "rho_last": -10.0},
         "values_v3": {"base_iters": 2800, "pr_last": 2.9, "eta_last": 0.66, "rms_rho_slope_per_100_iter": -0.12,
                       "sign_ok_window": True, "imbalance_mean": 0.0096, "eta_range": 1.5e-4, "pr_range_rel": 2.3e-4,
                       "m_in_range_rel": 1.8e-9},
         "values": {"field_bad_frac": 0.0}, "criteria_v3": {"field_physical": True}}
    n = C3.numbers_from_merged_row(r)
    assert n["no_nan"] and n["base_reached"] and n["base_iters"] == 2800 and n["field_bad_frac"] == 0.0
    assert n["m_out_range_rel"] is None and n["pr_1d"] is None
    assert C3.v31_from_numbers(n)["verdict"] == "success"
    r2 = dict(r, verdict="diverged", values={}, criteria_v3={"field_physical": False})
    n2 = C3.numbers_from_merged_row(r2)
    assert not n2["no_nan"] and n2["field_bad_frac"] == 1.0


# ----------------------------------------------------------------------------------------------- v3.2: порог от эталона
def test_crit_v32_derived_from_etalon():
    """Порог v3.2 = round(1,1 x наибольший дисбаланс венца сошедшегося эталона, 4) = 0,0166; v3.1 не тронут."""
    rows = C3.V32_ETALON["rows_imbalance_mean"]
    assert rows == {"1": 0.009759, "2": 0.015113}                            # выгрузка шага 0.5 по истории с S3 (7edd)
    assert C3.CRIT_V32["imb_tol"] == 0.0166 == round(1.1 * max(rows.values()), 4) == C3.tol_from_etalon(rows)
    assert {k for k in C3.CRIT_V32 if C3.CRIT_V32[k] != C3.CRIT_V31[k]} == {"imb_tol"}
    assert C3.CRIT_V31["imb_tol"] == 0.015 and C3.CRIT["imb_tol"] == 0.005    # история: v3.1 и v3 как были
    pv = C3.V32_PROVENANCE
    assert pv["imb_tol"] == C3.CRIT_V32["imb_tol"] and pv["factor"] == 1.1 and pv["ndigits"] == 4
    assert pv["raw"] == pytest.approx(0.0166243, abs=1e-12) and pv["max_row_imbalance"] == 0.015113
    assert pv["rounding_delta"] == pytest.approx(2.43e-5, abs=1e-12) and pv["margin_over_etalon_max"] == pytest.approx(0.001487)
    assert pv["etalon"]["run_id"] == "20261204T031346Z-7edd" and pv["etalon"]["v31"]["gate"]["ok"] is False
    assert pv["replaces"] == {"v3.1": 0.015, "v3": 0.005} and "рекомендованные" in pv["decision"]
    # решение принято по числам итога сессии (5 знаков, до выгрузки): тот же порог
    dt = pv["decision_time"]
    assert dt["rows_imbalance_mean"] == {"1": 0.00976, "2": 0.01511} and dt["raw"] == pytest.approx(0.016621, abs=1e-12)
    assert dt["imb_tol"] == C3.CRIT_V32["imb_tol"]
    # 1,5 % для L3 выбран во втором окне (день) — routes/gtu/README.md; 1,5 % ворот эталона — порог критериев v3.1
    assert "втором окне (день)" in pv["decision"] and "критериев v3.1" in pv["decision"] and "утрен" not in pv["decision"]
    assert "владелец может вернуть" in pv["decision"] and "рекомендован" in pv["decision"]
    assert max(rows.values()) < C3.CRIT_V32["imb_tol"] < 0.0167              # эталон проходит, венец 1,67 % — нет
    assert C3.tol_from_etalon([0.01, 0.02], factor=1.5, ndigits=3) == 0.03
    for bad in ({}, [], [0.01, float("nan")], [-0.01], [None]):
        with pytest.raises(ValueError):
            C3.tol_from_etalon(bad)


def test_v32_etalon_equals_step05_export():
    """Числа, от которых выведен порог v3.2 (V32_ETALON), — те же, что в выгрузке шага 0.5 (criteria_v3.py etalon по
    истории с S3, блок v31) у обоих повторов; числа решения (5 знаков) — их округление. Второй способ — прямое чтение
    файла, без кода вердикта."""
    e = C3.V32_ETALON
    path = os.path.join(HERE, "..", "..", "..", "..", e["export"])
    assert os.path.normpath(path) == os.path.join(HERE, "aws", "su2_etalon_v31_20261204T031346Z-7edd.json")
    d = json.load(open(path, encoding="utf-8"))
    assert d["run_id"] == e["run_id"] and d["case"] == e["case"] and sorted(d["runs"]) == e["repeats"]
    for k, r in d["runs"].items():
        assert {w: x["imbalance_mean"] for w, x in r["rows"].items()} == e["rows_imbalance_mean"], k
        assert {w: x["in_next_over_out_mean"] for w, x in r["between_rows"].items()} == e["between_rows_in_next_over_out"]
        assert r["verdict"] == e["v31"]["verdict"] and [c for c, f in r["criteria"].items() if f is False] == e["v31"]["failed"]
        assert {g: r["gate"][g] for g in ("ok", "rows_with_pairs", "min_rows")} == e["v31"]["gate"]
    assert d["runs"]["r1"] == d["runs"]["r2"] and e["repeats_identical"] is True
    assert {w: round(x, 5) for w, x in e["rows_imbalance_mean"].items()} == e["decision_time_rows_imbalance_mean"]
    assert C3.tol_from_etalon(e["decision_time_rows_imbalance_mean"]) == C3.tol_from_etalon(e["rows_imbalance_mean"])
    assert "f3d6d16" in e["source"] and "в выгрузке его нет" in e["source"]     # падение невязки — не из выгрузки


def test_v32_from_numbers_threshold_and_keys():
    v = C3.v32_from_numbers(nums(imbalance_mean=0.016))
    assert v["verdict"] == "success" and v["version"] == "v3.2" and v["imb_tol"] == 0.0166 and v["failed"] == []
    assert "imbalance_le_tol" in v["criteria"] and "imbalance_le_1p5pct" not in v["criteria"]
    v31 = C3.v31_from_numbers(nums(imbalance_mean=0.016))                   # v3.1 на тех же числах — старый ответ
    assert v31["verdict"] == "reached_base" and v31["failed"] == ["imbalance_le_1p5pct"] and "version" not in v31
    assert C3.v32_from_numbers(nums(imbalance_mean=0.0167))["failed"] == ["imbalance_le_tol"]
    assert C3.v32_from_numbers(nums(imbalance_mean=0.016), {"imb_tol": 0.015})["verdict"] == "reached_base"
    # прочие критерии — как в v3.1 (случаи test_v31_from_numbers_cases)
    for kw in ({}, {"rho_last": -4.8, "drop_from_base_ref": 0.5, "imbalance_mean": 0.0005}, {"drop_from_base_ref": 1.0},
               {"drop_from_base_ref": 1.0, "rho_last": -8.0}, {"base_iters": 800}, {"base_iters": 400},
               {"no_nan": False}, {"base_reached": False}, {"m_out_range_rel": 0.01}, {"pr_last": 4.0, "pr_1d": 3.0},
               {"field_bad_frac": 0.01}, {"sign_ok": False}, {"imbalance_mean": 0.02}):
        a, b = C3.v31_from_numbers(nums(**kw)), C3.v32_from_numbers(nums(**kw))
        assert a["verdict"] == b["verdict"] and a["unchecked"] == b["unchecked"], kw
        assert [k.replace("imbalance_le_1p5pct", "imbalance_le_tol") for k in a["failed"]] == b["failed"], kw


# ----------------------------------------------------------------------------------------------- эталон: венцы
class _Lines:
    def __init__(self, buf):
        self.buf = buf

    def write(self, s):
        self.buf.append(s)


def etalon_two_rows(n_iter=6000, every=10, ratio=1.15, row_imb=0.0):
    """FIXTURE эталон двух венцов: невязки сошлись, расход канала венца 2 в ratio раз больше венца 1 (разный шаг);
    внутри венца вход = выход x (1 + row_imb)."""
    lines = ["FIXTURE", "------------------------------ Begin Solver -----------------------------"]
    for it in range(0, n_iter, every):
        r0, r1 = -3.0 - 9.0 * (1 - math.exp(-it / 900.0)), -2.5 - 9.0 * (1 - math.exp(-it / 900.0))
        lines.append(f"|{it:>12d}|{-4.0:>12.5f}|{-4.1:>12.5f}|{r0:>12.6f}|{r0 + 1:>12.6f}|{r1:>12.6f}|")
    cols = ["Outer_Iter", "MassFlowIn_1[1]", "MassFlowOut_1[1]", "MassFlowIn_2[1]", "MassFlowOut_2[1]", "PRTS[1]",
            "TotStaticEff[1]"]
    buf = []
    w = csv.writer(_Lines(buf), quoting=csv.QUOTE_NONNUMERIC)
    w.writerow(cols)
    for it in range(n_iter):
        o = 0.05 * math.exp(-it / 300.0) * math.sin(it / 20.0)
        m1 = 0.020 * (1 + o)
        m2 = m1 * ratio
        w.writerow([it, m1, m1 / (1 + row_imb), m2, m2 / (1 + row_imb), 3.1, 82.0 + 20.0 * o])
    return "\n".join(lines) + "\n", "".join(buf)


def test_etalon_v31_compares_within_row():
    log, hist = etalon_two_rows()
    e = C3.evaluate_etalon(log, hist, "jones", 500)
    assert e["v3"]["verdict"] == "reached_base"                      # вход венца 1 против выхода венца 2: 15 %
    assert e["v3"]["values"]["imbalance_mean"] == pytest.approx(0.15, rel=1e-6)
    assert e["v31"]["verdict"] == "success", e["v31"]["criteria"]
    assert set(e["v31"]["rows"]) == {"1", "2"} and all(r["imbalance_mean"] < 1e-12 for r in e["v31"]["rows"].values())
    assert e["v31"]["gate"]["ok"] is True and e["v31"]["gate"]["rows_with_pairs"] == 2
    assert e["v31"]["between_rows"]["1->2"]["in_next_over_out_mean"] == pytest.approx(1.15, rel=1e-9)   # справочно
    log2, hist2 = etalon_two_rows(row_imb=0.03)                     # внутри венца 3 % — не проходит и v3.1
    e2 = C3.evaluate_etalon(log2, hist2, "jones", 500)
    assert e2["v31"]["criteria"]["imbalance_rows_le_1p5pct"] is False and e2["v31"]["verdict"] != "success"
    assert e2["v31"]["gate"]["ok"] is False
    # нет пар одного венца — дисбаланс не проверен: вердикт not_checked, ворота закрыты (а не success по остальным)
    h = C3.csv_columns(hist)
    h.pop("MassFlowOut_1[1]")
    h.pop("MassFlowIn_2[1]")
    v = C3.etalon_v31(e["v3"], h, 500)
    assert v["criteria"]["imbalance_rows_le_1p5pct"] is None and "imbalance_rows_le_1p5pct" in v["unchecked"]
    assert v["verdict"] == "not_checked" and v["gate"]["ok"] is False and v["gate"]["rows_with_pairs"] == 0
    # пара только у одного венца из двух — тоже не проверено
    h1 = C3.csv_columns(hist)
    h1.pop("MassFlowOut_2[1]")
    v1 = C3.etalon_v31(e["v3"], h1, 500)
    assert v1["gate"]["rows_with_pairs"] == 1 and v1["criteria"]["imbalance_rows_le_1p5pct"] is None
    assert v1["verdict"] == "not_checked" and v1["gate"]["ok"] is False


def etalon_rows_fixture(imb1, imb2, n_iter=6000, every=10, ratio=1.145):
    """FIXTURE эталон двух венцов: невязки сошлись; выход венца 1 = вход x (1 − imb1), вход венца 2 = выход венца 1 x
    ratio, выход венца 2 = вход x (1 + imb2) — знаки, при которых числа шага 0.5 согласуются со сводкой шага 0."""
    lines = ["FIXTURE", "------------------------------ Begin Solver -----------------------------"]
    for it in range(0, n_iter, every):
        r0, r1 = -3.0 - 9.0 * (1 - math.exp(-it / 900.0)), -2.5 - 9.0 * (1 - math.exp(-it / 900.0))
        lines.append(f"|{it:>12d}|{-4.0:>12.5f}|{-4.1:>12.5f}|{r0:>12.6f}|{r0 + 1:>12.6f}|{r1:>12.6f}|")
    buf = []
    w = csv.writer(_Lines(buf), quoting=csv.QUOTE_NONNUMERIC)
    w.writerow(["Outer_Iter", "MassFlowIn_1[1]", "MassFlowOut_1[1]", "MassFlowIn_2[1]", "MassFlowOut_2[1]", "PRTS[1]",
                "TotStaticEff[1]"])
    for it in range(n_iter):
        o = 0.05 * math.exp(-it / 300.0) * math.sin(it / 20.0)
        in1 = 0.020 * (1 + o)
        out1 = in1 * (1 - imb1)
        in2 = out1 * ratio
        w.writerow([it, in1, out1, in2, in2 * (1 + imb2), 3.1, 82.0 + 20.0 * o])
    return "\n".join(lines) + "\n", "".join(buf)


def test_etalon_v32_gate_on_step05_rows():
    """Числа шага 0.5 по истории с S3 (выгрузка: венцы 0,9759 % и 1,5113 %, between_rows 1,145231) в придуманной истории
    двух венцов: v3.1 — reached_base, ворота закрыты, не выполнен только дисбаланс венцов (как в выгрузке); v3.2 —
    success, ворота открыты; венец 1,67 % — закрыты и в v3.2."""
    er, eb = C3.V32_ETALON["rows_imbalance_mean"], C3.V32_ETALON["between_rows_in_next_over_out"]["1->2"]
    log, hist = etalon_rows_fixture(er["1"], er["2"], ratio=eb)
    e = C3.evaluate_etalon(log, hist, "jones", 500)
    v31, v32 = e["v31"], e["v32"]
    assert v31["rows"]["1"]["imbalance_mean"] == pytest.approx(0.009759, rel=1e-9)
    assert v31["rows"]["2"]["imbalance_mean"] == pytest.approx(0.015113, rel=1e-9)
    assert v31["verdict"] == "reached_base" and v31["gate"]["ok"] is False and v31["gate"]["rows_with_pairs"] == 2
    assert [k for k, x in v31["criteria"].items() if x is False] == ["imbalance_rows_le_1p5pct"]
    assert v31["between_rows"]["1->2"]["in_next_over_out_mean"] == pytest.approx(1.145231, rel=1e-9)
    assert "imb_tol" not in v31 and "imbalance_rows_le_1p5pct is True" in v31["gate"]["rule"]       # v3.1 — как было
    assert v32["verdict"] == "success" and v32["gate"]["ok"] is True, v32["criteria"]
    assert v32["criteria"]["imbalance_rows_le_tol"] is True and "imbalance_rows_le_1p5pct" not in v32["criteria"]
    assert v32["imb_tol"] == v32["gate"]["imb_tol"] == C3.CRIT_V32["imb_tol"] and v32["version"] == "v3.2"
    assert v32["gate"]["criterion"] == "imbalance_rows_le_tol" and "<= 0.0166" in v32["gate"]["rule"]
    assert v32["rows"] == v31["rows"] and v32["between_rows"] == v31["between_rows"]
    e2 = C3.evaluate_etalon(*etalon_rows_fixture(er["1"], 0.0167, ratio=eb), "jones", 500)
    assert e2["v32"]["criteria"]["imbalance_rows_le_tol"] is False and e2["v32"]["gate"]["ok"] is False
    assert e2["v32"]["verdict"] == "reached_base"
    h = C3.csv_columns(hist)                                          # пара только у одного венца — not_checked
    h.pop("MassFlowOut_2[1]")
    v = C3.etalon_v32(e["v3"], h, 500)
    assert v["verdict"] == "not_checked" and v["gate"]["ok"] is False and "imbalance_rows_le_tol" in v["unchecked"]
    rows = C3.V32_ETALON["rows_imbalance_mean"]                       # только по числам итога шага 0.5
    assert C3.rows_within_tol(rows, C3.CRIT_V31["imb_tol"]) is False
    assert C3.rows_within_tol(rows, C3.CRIT_V32["imb_tol"]) is True
    assert C3.rows_within_tol({"1": 0.009759, "2": 0.0167}, C3.CRIT_V32["imb_tol"]) is False
    assert C3.rows_within_tol({"1": 0.001}, C3.CRIT_V32["imb_tol"]) is None


def test_etalon_cli_writes_v31_and_v32(tmp_path):
    """criteria_v3.py etalon (команда сессии с ключами по истории с S3): в итоге блоки v31 и v32 с воротами."""
    import gzip
    log, hist = etalon_rows_fixture(0.009759, 0.015113, ratio=1.145231)
    lp, hp, op = tmp_path / "su2.log.gz", tmp_path / "history.csv.gz", tmp_path / "etalon.json"
    with gzip.open(lp, "wt", encoding="utf-8") as f:
        f.write(log)
    with gzip.open(hp, "wt", encoding="utf-8") as f:
        f.write(hist)
    assert C3.main(["etalon", "--log", str(lp), "--hist", str(hp), "--case", "jones", "--base-iter", "500",
                    "--out", str(op)]) == 0
    d = json.load(open(op, encoding="utf-8"))
    assert d["v31"]["gate"]["ok"] is False and d["v32"]["gate"]["ok"] is True and d["v32"]["imb_tol"] == 0.0166


# ----------------------------------------------------------------------------------------------- v3.1 по папке
COLS = ["Inner_Iter", "rms[Rho]", "Avg_Massflow(inlet)", "Avg_Massflow(outlet)", "Avg_TotalPress(inlet)",
        "Avg_TotalPress(outlet)", "Avg_TotalTemp(inlet)", "Avg_TotalTemp(outlet)", "PRTT", "TotTotEff", "Avg CFL"]
CTX = {"est": 300000.0, "fs_p": 90750.0, "pr_1d": 4.3, "omega_nom": 1500.0, "deadline": 1e12, "work": "/nonexistent",
       "m_pass_1d": 1.2}


class FakeRunner:
    """FIXTURE шаги: rms[Rho] линейно до rho1, расход 1,0, выход −(1 − imb)."""
    def __init__(self, tmp, imb=0.01, rho1=-10.0):
        self.tmp, self.imb, self.rho1 = tmp, imb, rho1

    def __call__(self, st, state, chunk):
        d = os.path.join(self.tmp, st["_dir"])
        os.makedirs(d, exist_ok=True)
        hp = os.path.join(d, f"history_{st['_dir']}.csv")
        n = int(st["iter"]) if chunk == 0 else int(st["hold"]["iter"])
        pr, tr = 3.2, 1.55
        eta = (pr ** (0.4 / 1.4) - 1) / (tr - 1)
        with open(hp, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow([f'"{c}"' for c in COLS])
            for i in range(n):
                w.writerow([i, -4.0 + (self.rho1 + 4.0) * i / max(n - 1, 1), 1.0, -(1.0 - self.imb), 101325.0,
                            101325.0 * pr, 288.15, 288.15 * tr, pr, 100 * eta, 12.0])
        return {"status": "finished", "seconds": 1.0, "histories": [hp], "restart": os.path.join(d, "restart.dat"),
                "log": {}}


def strat_fixture():
    return {"id": "t_fixture", "title": "FIXTURE", "transforms": ["hist"], "set": {}, "stop": "nan_or_cap",
            "steps": [{"name": "a_spin", "frac": 1.0, "load": 0.75, "iter": 300, "ramp": 100, "gate": "intermediate",
                       "hold": {"iter": 200, "max": 2}},
                      {"name": "base", "frac": 1.0, "load": 0.75, "iter": 1500, "pramp": 150, "gate": "final3",
                       "to_cap": True, "full_output": True, "hold": {"iter": 400, "max": 0}}]}


@pytest.mark.parametrize("imb,want31,want3", [(0.01, "success", "reached_base"), (0.003, "success", "success"),
                                              (0.02, "reached_base", "reached_base")])
def test_evaluate_run_v31_on_fixture_dir(tmp_path, imb, want31, want3):
    strat = strat_fixture()
    s = SW.run_strategy(strat, dict(CTX), runner=FakeRunner(str(tmp_path), imb=imb))
    v = C3.evaluate_run_v31(str(tmp_path), None, {"ok": True, "bad_frac": 0.0}, s, strat)
    assert v["verdict"] == want31, v["failed"]
    assert v["v3_verdict"] == want3
    assert v["criteria"]["outflow_stable"] is True and v["values"]["m_out_range_rel"] == pytest.approx(0.0)
    assert v["values"]["imbalance_mean"] == pytest.approx(imb, rel=1e-6)


@pytest.mark.parametrize("imb,want32,want31", [(0.016, "success", "reached_base"), (0.01, "success", "success"),
                                               (0.0167, "reached_base", "reached_base")])
def test_evaluate_run_v32_and_l3_point_verdict(tmp_path, imb, want32, want31):
    """v3.2 по папке расчёта: дисбаланс 1,6 % — success (v3.1 — reached_base), 1,67 % — нет; точка L3 судится v3.2."""
    strat = strat_fixture()
    s = SW.run_strategy(strat, dict(CTX), runner=FakeRunner(str(tmp_path), imb=imb))
    field = {"ok": True, "bad_frac": 0.0}
    v = C3.evaluate_run_v32(str(tmp_path), None, field, s, strat)
    assert v["verdict"] == want32, v["failed"]
    assert v["imb_tol"] == C3.CRIT_V32["imb_tol"] and v["version"] == "v3.2"
    assert v["values"]["imbalance_mean"] == pytest.approx(imb, rel=1e-6)
    v31 = C3.evaluate_run_v31(str(tmp_path), None, field, s, strat)
    assert v31["verdict"] == want31 and v31["values"] == v["values"] and v31["v3_verdict"] == v["v3_verdict"]
    p = L3.point_verdict(str(tmp_path), None, field, s, strat)       # потребитель: l3_line.py point
    assert p["verdict"] == want32 and p["version"] == L3.CRITERIA_VERSION == "v3.2"


# ----------------------------------------------------------------------------------------------- вердикт 7edd
@pytest.fixture(scope="module")
def doc():
    return V.build()


def test_verdict_file_matches_rebuild():
    assert V.main(["--check"]) == 0


def test_two_methods_agree_and_v31_counts(doc):
    mb = doc["method_b_numbers"]
    assert mb["rows"] == 96 and mb["verdict_mismatch"] == 0 and mb["criterion_mismatch"] == {}
    assert mb["su2_floor"]["rows_at_floor"] == mb["su2_floor"]["below_iter_cap"] > 0
    assert sum(doc["v31"]["counts"].values()) == 96
    assert doc["method_a_flags"]["verdicts_v3"]["success"] == 6
    # v3.1 не ослабил ни одного вердикта ниже v3 и не поднял разошедшиеся
    rank = C3.VERDICT_RANK
    for r in doc["rows"]:
        assert rank[r["v31"]] >= rank[r["v3"]], r["label"]
        if r["v3"] == "diverged":
            assert r["v31"] == "diverged"


def test_v31_what_changed_is_only_threshold(doc):
    """На 7edd v3.1 = v3 + порог 1,5 %: без правила останова SU2 вердикты те же; с порогом 0,5 % — флаги v3 сводки."""
    w = doc["v31"]["what_changed"]
    assert w["only_threshold_changes"] is True and w["rows_changed_by_su2_floor_rule"] == 0
    assert w["v31_without_su2_floor_rule"] == w["v31"] == doc["v31"]["counts"]
    assert w["v31_with_imb_tol_v3"] == w["v3_flags"] == doc["method_a_flags"]["verdicts_v3"]
    assert w["floor_rows_min_drop_orders"] >= 3.0
    ev = doc["imbalance_evidence"]
    assert ev["rows"] == 16 and ev["combos"] == ["c04", "c06", "c14", "c15"]
    assert ev["m_in_range_rel_1000"][1] < 1e-7 and ev["imbalance_500"][0] > 0.005     # решение стоит, дисбаланс — нет
    assert "между разными сочетаниями" in doc["imbalance_vs_base_length"]["note"]


def test_verdict_v32_block(doc):
    """v3.2 на 7edd: успехов при 0,5 / 1,5 / 1,66 % — 6 / 32 / 32; ни один вердикт не сменился; победитель и
    постановка — те же, критерий постановки — v3.2; ворота эталона по числам шага 0.5 — закрыты при 1,5 %, открыты при
    1,66 %; числа венцов согласуются со сводкой шага 0."""
    v = doc["v32"]
    assert v["thresholds"]["imb_tol"] == C3.CRIT_V32["imb_tol"] == 0.0166 and v["provenance"] == C3.V32_PROVENANCE
    assert v["by_threshold"]["success"] == {"0.005": 6, "0.015": 32, "0.0166": 32} and v["by_threshold"]["rows"] == 96
    assert v["by_threshold"]["verdicts"]["0.015"] == doc["v31"]["counts"]                 # тот же код, порог v3.1
    assert v["by_threshold"]["verdicts"]["0.005"] == doc["method_a_flags"]["verdicts_v3"]  # порог v3 — флаги сводки
    assert v["counts"] == v["counts_v31"] == doc["v31"]["counts"]
    assert v["rows_changed_verdict"] == [] and v["rows_better"] == 0 and v["rows_worse"] == 0
    assert v["rows_changed_imbalance_flag"] == []
    assert [x["label"] for x in v["rows_imbalance_between_thresholds"]] == ["c09_c130_r1"]   # разошлась, база 212
    assert all(r["v32"] == r["v31"] for r in doc["rows"]) and len(doc["rows"]) == 96
    assert v["winner"]["same"] and doc["winner"]["combo"] == "c06" and doc["winner"]["criteria"] == "v3.2"
    e5 = v["etalon_step05"]
    assert e5["rows_within_tol"] == {"v3.1": False, "v3.2": True} and e5["v31_reported"]["gate"]["ok"] is False
    c = e5["consistency"]                                # 6 знаков выгрузки: сходится до округления (~1e-6 отн.)
    assert c["closest"] == "-+" and abs(c["signs"]["-+"]["rel_diff"]) < 2e-6 and c["between_rows_1_2"] == 1.145231
    assert all(abs(x["rel_diff"]) > 5e-3 for k, x in c["signs"].items() if k != "-+")
    x = e5["export"]                                     # выгрузка шага 0.5 = числа порога (код вердикта)
    assert x["matches"] is True and x["repeats"] == ["r1", "r2"] and x["repeats_identical"] is True
    assert all(r["matches_v32_etalon"] for r in x["per_repeat"].values())
    assert x["decision_time_is_rounding"] is True and x["decision_time_imb_tol"] == C3.CRIT_V32["imb_tol"]
    assert doc["sources"][x["file"]] == V.sha256(V.ETALON05)
    fx = {f["id"]: f for f in doc["fitness"]["fixes"]}
    assert "второго окна (день)" in fx["threshold_v32"]["what"] and "утрен" not in fx["threshold_v32"]["what"]
    assert "утрен" not in json.dumps(v["provenance"], ensure_ascii=False)
    s = doc["l3_setup"]
    assert s["combo"] == "c06" and s["criteria_version"] == "v3.2" and "evaluate_run_v32" in s["criteria"]
    assert s["criteria_thresholds"] == {k: C3.CRIT_V32[k] for k in s["criteria_thresholds"]}
    assert s["criteria_thresholds"]["imb_tol"] == 0.0166 and doc["method"]["v32_rule"] == C3.V32_NOTE


def test_l3_analyses_select_rows_by_current_criteria(doc):
    """Смещение η, модель времени и довод о дисбалансе идут в постановку L3 (make_jobs_l23: setup.eta_bias_pp_kv3,
    time_model.C_us_at_cap; l3_line._bias_pp) — строки в них отбираются по текущим критериям (v3.2), а не по v3.1.
    FIXTURE: строки, у которых v3.1 и v3.2 расходятся, — анализ берёт строки версии key."""
    assert V.CURRENT == "v32" and V.VERSIONS[V.CURRENT] == doc["winner"]["criteria"] == doc["l3_setup"]["criteria_version"]
    for blk in ("eta_bias_first_order", "time_model", "imbalance_evidence"):
        assert doc[blk]["criteria"] == "v3.2", blk

    def row(c, w, order, v31, v32, eta, builder="v3"):
        return {"label": f"{c}_{w}", "combo": c, "wheel": w, "rep": 1, "builder": builder, "order": order,
                "v31": v31, "v32": v32, "v31_failed": [], "v32_failed": [], "su2_floor": True,
                "numbers": {"eta_last": eta, "pr_last": 3.0, "imbalance_mean": 0.016, "m_in_range_rel": 1e-9,
                            "eta_range": 0.0, "pr_range_rel": 0.0}}
    vr = [row("a", "w", "first", "reached_base", "success", 0.80),        # v3.1 — нет (1,6 % > 1,5 %), v3.2 — success
          row("b", "w", "first", "success", "success", 0.84),
          row("s", "w", "second", "established", "established", 0.90)]
    b32, b31 = V.eta_bias(vr, "v32"), V.eta_bias(vr, "v31")
    assert sorted(b32["w"]["first_order"]) == ["a", "b"] and sorted(b31["w"]["first_order"]) == ["b"]
    assert b32["criteria"] == "v3.2" and b31["criteria"] == "v3.1" and V.eta_bias(vr)["w"] == b32["w"]
    e32, e31 = V.imbalance_evidence(vr, "v32"), V.imbalance_evidence(vr, "v31")
    assert e32["rows"] == 2 and e31["rows"] == 1 and V.imbalance_evidence(vr)["rows"] == 2
    # модель времени: строка сводки с дисбалансом между 1,5 % и порогом v3.2 — в C v3.2, не в C v3.1
    base = {"combo": "a", "wheel": "w", "builder": "v3", "levels": {"limiter": "nomuscl"}, "np": 7, "mesh_nodes": 1000,
            "iters_total": 1000, "verdict_v3": "reached_base"}
    rr = []
    for sec, imb in ((7.0, 0.016), (14.0, 0.010)):
        r = dict(base, seconds_total=sec, label=f"t{sec:g}")
        n = nums(imbalance_mean=imb)
        r["_n"] = n
        rr.append(r)
    orig = C3.numbers_from_merged_row
    try:
        C3.numbers_from_merged_row = lambda r: r["_n"]           # FIXTURE: числа строки задаются напрямую
        t32, t31 = V.time_model(rr, "a", "v32"), V.time_model(rr, "a", "v31")
    finally:
        C3.numbers_from_merged_row = orig
    assert t32["C_us_first_order_success"] == [49.0, 98.0] and t31["C_us_first_order_success"] == [98.0, 98.0]
    assert t32["criteria"] == "v3.2" and t31["criteria"] == "v3.1"


def test_medium_jobs_pins_vs_tree():
    """Пакет medium (jobs_su2_v3_medium.json, запущен из коммита 4a7ac5c, не пересобирается) закрепляет sha256 кода и
    постановки. Критерии v3.2 меняют criteria_v3.py и su2_v3_verdict.json — расходиться с деревом могут только эти два
    закрепа; прочие (код цепочки grid_medium, шаблон, сетка, входы колёс) должны совпадать. Если два закрепа расходятся —
    пропуск с причиной: повтор попытки medium с новой вершины ветки откажет на sha256 в container_setup, поэтому пуш —
    после сбора обеих задач medium; merge medium — с --setup вердикта коммита запуска (README, «Пакет medium и критерии
    v3.2»)."""
    d = json.load(open(os.path.join(HERE, "jobs_su2_v3_medium.json"), encoding="utf-8"))
    root = os.path.normpath(os.path.join(HERE, "..", "..", "..", ".."))
    pins = d["input"]["code_sha256"]
    assert d["input"]["setup_sha256"] == pins[d["input"]["setup"]]
    bad = sorted(p for p, h in pins.items() if V.sha256(os.path.join(root, p)) != h)
    # impeller.py сменился 06.12 (горло входа и правило запаса по запиранию, choke_margin); без choke_margin колесо прежнее:
    # сетка r14_j422_c2 по команде l3_line.py совпала по md5 со сборкой до правки (README узла geom)
    assert set(bad) <= {f"{V.REL}/criteria_v3.py", f"{V.REL}/su2_v3_verdict.json", "routes/gtu/platform/geom/impeller.py"}, bad
    assert all(h in d["defaults"]["container_setup"][0] for h in pins.values())    # первая строка сверяет те же sha256
    if bad:
        pytest.skip(f"закрепы пакета medium (запуск из 4a7ac5c) расходятся с деревом: {', '.join(os.path.basename(b) for b in bad)}"
                    " — повтор medium с новой вершины откажет на sha256; пуш после сбора su2-med-kv3 и su2-med-c130")


def test_etalon_matches_testcases(doc):
    e = doc["etalon_step0"]
    assert e["repeats_identical"] and e["v3_flags"]["verdict"] == "reached_base"
    assert e["v3_flags"]["failed"] == ["imbalance_le_0p5pct"]
    assert abs(e["testcases"]["eta_ts_pct"]["diff_pp"]) < 1e-3
    assert e["testcases"]["m_out_kg_s"]["closest"] == "m_in_x_(1+imb)"
    assert abs(e["testcases"]["m_out_kg_s"]["rel_diff"]) < 1e-4
    assert all(z["rho_last"] < -18 for z in e["zones"].values())
    # наклон зон — порядков на 100 итераций: выгрузка записана до исправления единиц (Codex P2), x (1/шаг экрана)^2
    raw = json.load(open(V.ETALONS[0], encoding="utf-8"))
    rpi = 1.0 / raw["screen_step_iter"]
    for z, x in e["zones"].items():
        sl = raw["v3"]["per_zone_residual"][z]["slope_per_100_iter"]
        assert x["slope_per_100_iter_export"] == pytest.approx(sl, abs=1e-6)
        assert x["slope_per_100_iter"] == pytest.approx(sl * rpi * rpi, rel=1e-3) and x["slope_per_100_iter"] <= C3.CRIT["slope_max"]
    assert e["v31"]["verdict_without_row_imbalance"] == "success"
    assert e["v31"]["row_imbalance"].startswith("по сводке не проверен")
    assert "gate.ok" in e["v31"]["gate"] and "not_checked" in e["v31"]["gate"]
    s3 = e["v31"]["s3_history"]                                    # шаг 0.5 по истории с S3 (итог сессии с ключами)
    assert s3["verdict"] == "reached_base" and s3["gate"]["ok"] is False and s3["failed"] == ["imbalance_rows_le_1p5pct"]
    # шаг венцов Jones (19 и 16 каналов): отношение шагов 1,1875 против наблюдённого 1,1512 — остаток −3,1 % не объяснён
    p = e["pitch"]
    assert p["passages"] == {"1": 19, "2": 16} and p["ratio_2_over_1"] == pytest.approx(19 / 16, abs=1e-5)
    assert p["observed_out2_over_in1"] == pytest.approx(e["testcases"]["m_out_kg_s"]["ratio_out_in"], abs=1e-5)
    assert p["unexplained_rel"] == pytest.approx(-0.0306, abs=5e-4)
    assert "гипотеза" in e["diagnosis"]


def test_winner_setup_and_fitness(doc):
    w = doc["winner"]
    assert w["combo"] == "c06"
    assert [c["combo"] for c in w["candidates"]] == ["c06", "c14", "c04", "c15"]
    assert all(c["v3_failed_flags"] == ["imbalance_le_0p5pct"] for c in w["candidates"])
    s = doc["l3_setup"]
    assert s["levels"] == {"turb": "sst", "limiter": "nomuscl", "ramp": "slow_n2", "relax": "u01", "cfl": "ref",
                           "nspan": "n10"}
    assert s["mesh"]["h1_m"] == 1e-5 and s["mesh"]["layers"] == 15 and s["mesh"]["gap_m"] == 0.0
    assert s["iter_cap"] == 15000 and s["np_per_point"] * s["points_per_machine"] <= 61
    f = doc["fitness"]
    assert f["full_l3"] is False and f["probe"] is True
    assert {x["id"] for x in f["fixes"]} >= {"criteria_v31", "etalon_v31", "criteria_v32", "etalon_v32", "probe",
                                             "muscl_on", "mesh_medium", "threshold_v32"}
    fx = {x["id"]: x for x in f["fixes"]}
    assert "threshold_1p5" not in fx                                 # порог 1,5 % для L3 заменён v3.2 (решение 04.12 вечер)
    assert "владельца" in fx["threshold_v32"]["status"] and "владельца" in fx["mesh_medium"]["status"]
    assert "1,66 %" in fx["threshold_v32"]["what"] and "1,66 %" in f["gates_full_l3"]["owner"]
    assert "v3.2" in f["gates_full_l3"]["before_probe"]
    assert "--decision-threshold" in f["gates_full_l3"]["owner"] and "--decision-mesh-medium" in f["gates_full_l3"]["owner"]
    assert "setup_sha256" in f["gates_full_l3"]["code"]
    n6 = doc["method_a_flags"]["verdicts_v3"]["success"]
    assert f"success v3 (verdict_v3) — {n6} строк из 96" in f["reasons"][0] and "с повтором — 4" in f["reasons"][0]
    b = doc["eta_bias_first_order"]["kv3_stage1"]["d_eta_pp_range"]
    assert b[0] < b[1] < 0
    for w_ in ("core130", "kv3_stage1"):
        assert abs(doc["imbalance_vs_base_length"][w_]["pearson_r"]) < 0.5


def test_winner_rule_fixture():
    """FIXTURE: два сочетания с success v3.1 у обоих колёс и повторов — побеждает меньший худший дисбаланс; при
    равенстве до 1e-4 — меньше итераций; сочетание с одним не-success — вне выбора."""
    def row(c, w, rep, imb, it, v31="success"):
        return ({"label": f"{c}_{w}_r{rep}", "combo": c, "wheel": w, "rep": rep, "builder": "v3", "order": "first",
                 "v3": "reached_base", "v31": v31, "v31_failed": [], "su2_floor": True,
                 "numbers": {"imbalance_mean": imb, "iters_total": it, "seconds_total": it * 1.0}},
                {"combo": c, "levels": {"x": c}, "builder": "v3", "criteria_v3": {"imbalance_le_0p5pct": False}})
    data = [row("a", "w1", 1, 0.0100, 5000), row("a", "w1", 2, 0.0100, 5000), row("a", "w2", 1, 0.005, 5000),
            row("a", "w2", 2, 0.005, 5000),
            row("b", "w1", 1, 0.01004, 3000), row("b", "w1", 2, 0.01004, 3000), row("b", "w2", 1, 0.006, 3000),
            row("b", "w2", 2, 0.006, 3000),
            row("c", "w1", 1, 0.001, 1000), row("c", "w1", 2, 0.001, 1000), row("c", "w2", 1, 0.001, 1000),
            row("c", "w2", 2, 0.001, 1000, v31="established")]
    vr, rows = [d[0] for d in data], [d[1] for d in data]
    w = V.winner(vr, rows)
    assert [x["combo"] for x in w["candidates"]] == ["b", "a"] and w["combo"] == "b"   # 0,0100 = 0,0100 до 1e-4
    assert w["cheapest"] is None


# ----------------------------------------------------------------------------------------------- l3_line
@pytest.fixture(scope="module")
def setup():
    return L3.load_setup(V.OUT)


def test_point_design_and_strategy(setup):
    d = L3.point_design(setup, 0.8)
    assert d["version"] == 3 and d["run"] == {"base_load": 0.8, "iter_cap": 15000}
    assert d["combos"]["p080"]["builder"] == "v3" and d["combos"]["p080"]["levels"] == setup["levels"]
    s = L3.point_strategy(setup, 0.8, {})
    names = [x["name"] for x in s["steps"]]
    assert names == ["n2_01", "n2_02", "n2_03", "n2_04", "n2_05", "a_hold", "base"]
    base = s["steps"][-1]
    assert base["load"] == 0.8 and base["iter"] == 15000 and base["to_cap"] and not base["muscl"]
    assert all(x["load"] == 0.8 for x in s["steps"] if "load" in x)
    assert s["set"]["RELAX_IN"] == "0.1" and s["set"]["NSPAN"] == "10" and s["turb"] == "SST"
    assert L3.point_label(0.5) == "p050" and L3.point_label(1.2) == "p120"
    assert L3.parse_fracs("0.8,0.5,0.5") == [0.5, 0.8]
    with pytest.raises(SystemExit):
        L3.parse_fracs("0.1")


def test_mesh_argv_gap_zero_and_bl(setup):
    st = L3.load_stage(CASES, "r01_j131_c1")
    a = L3.impeller_argv(st, "/tmp/x")
    assert a[1].endswith("impeller.py") and "--no-step" in a and "--double-sided" in a
    assert a[a.index("--gap") + 1] == "0" and a.count("--gap") == 1          # зазор L2 (0,34 мм) не передаётся
    assert a[a.index("--z") + 1] == "9" and a[a.index("--threads") + 1] == "1"
    assert float(a[a.index("--pr") + 1]) == st["args"]["pr"]
    b = L3.bl_argv("/tmp/x", "/tmp/y", setup["mesh"])
    assert b[b.index("--base") + 1] == "/tmp/x/passage_custom_coarse.su2" and b[b.index("--case") + 1] == "kv3_stage1"
    assert float(b[b.index("--h1") + 1]) == 1e-5 and b[b.index("--layers") + 1] == "15"
    assert b[b.index("--growth") + 1] == "1.2" and b[b.index("--walls") + 1] == "blade,hub"
    with pytest.raises(SystemExit):
        L3.load_stage(CASES, "r99_nope_c1")


def pts_fixture(n_ok=5):
    """FIXTURE линия: 8 точек; давление растёт — расход падает, π растёт; первые n_ok сошлись, выше — разошлись."""
    out = []
    for k, pf in enumerate((0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2)):
        ok = k < n_ok
        out.append({"pfrac": pf, "label": L3.point_label(pf), "p_out_Pa": 1e5 * (1 + pf), "criteria_version": "v3.2",
                    "verdict_v32": "success" if ok else "diverged", "m_wheel": 24.0 - 2.0 * k, "m_frac_1d": None,
                    "pr_tt": 3.0 + 0.3 * k, "eta_tt": 0.70, "imbalance_mean": 0.008, "iters_total": 5000,
                    "seconds_total": 3000.0, "d1": {"m": 21.0}})
    return out


def test_line_summary_and_probe_pass():
    st = {"args": {"m": 21.0}, "meanline": {"PRs": 3.5, "eta_p": 0.86}}
    s = L3.line_summary(pts_fixture(), st, [-3.16, -2.59])
    assert s["success"] == 5 and s["longest_success_run"] == 5
    assert s["last_stable"]["pfrac"] == 0.9 and s["first_failed_above"]["pfrac"] == 1.0
    assert s["monotonic_m_vs_p_violations"] == 0
    assert s["design"]["inside_line"] and s["design"]["pr_tt"] == pytest.approx(3.45)
    assert s["surge_margin_lower_bound"] == pytest.approx((4.2 / 16.0) / (3.45 / 21.0) - 1)
    assert s["vs_1d"]["pr_cfd_over_1d"] == pytest.approx(3.45 / 3.5 - 1)
    assert L3.probe_pass(s, True)["pass"]
    s3 = L3.line_summary(pts_fixture(n_ok=3), st)
    p = L3.probe_pass(s3, True)
    assert not p["pass"] and p["checks"]["success_ge_min"] is False
    st_out = {"args": {"m": 30.0}, "meanline": {}}
    s_out = L3.line_summary(pts_fixture(), st_out)
    assert not s_out["design"]["inside_line"]                                        # расчётная точка вне линии
    p_out = L3.probe_pass(s_out, True)
    assert s_out["success"] == 5 and s_out["longest_success_run"] == 5               # прочее выполнено —
    assert p_out["pass"] is False and p_out["checks"]["design_inside_line"] is False  # не проходит только по линии
    assert L3.probe_pass(s, False)["pass"] is False                                  # сетка не собрана
    assert L3.line_summary([], st)["success"] == 0


def test_l3_points_v32_and_history_v31():
    """Точки L3 — v3.2 (verdict_v32, criteria_version, imb_tol); записи истории v3.1 читаются, но проба колеса — только
    по точкам, оценённым текущими критериями."""
    st = {"args": {"m": 21.0}, "meanline": {"PRs": 3.5, "eta_p": 0.86}}
    pts = pts_fixture()
    s = L3.line_summary(pts, st)
    assert s["criteria_versions"] == ["v3.2"] and L3.probe_pass(s, True)["checks"]["criteria_current"]
    assert all(x["criteria_version"] == "v3.2" for x in s["line"]) and s["first_failed_above"]["verdict"] == "diverged"
    old = [{k.replace("verdict_v32", "verdict_v31"): v for k, v in p.items() if k != "criteria_version"} for p in pts]
    so = L3.line_summary(old, st)                                    # история читается — та же линия
    assert so["success"] == s["success"] and so["verdicts"] == s["verdicts"] and so["criteria_versions"] == ["v3.1"]
    po = L3.probe_pass(so, True)
    assert po["pass"] is False and po["checks"]["criteria_current"] is False
    assert L3.line_summary(pts[:4] + old[4:], st)["criteria_versions"] == ["v3.1", "v3.2"]
    mj = {"d1": {"m": 21.0, "PR": 3.5, "rpm": 30000.0, "double_sided": False}, "su2": {"periodic": {"angle_deg": 40.0}}}
    v = {"verdict": "success", "failed": [], "criteria": {"imbalance_le_tol": True}, "v3_verdict": "reached_base",
         "su2_floor": True, "version": "v3.2", "imb_tol": 0.0166,
         "values": {"m_in_last": 1.0, "pr_last": 3.4, "eta_last": 0.7, "imbalance_mean": 0.016}}         # FIXTURE
    rec = L3.point_record("/x/p080", "r01_j131_c1", 0.8, mj, None, v, {"m_passage_1d": 1.1})
    assert rec["verdict_v32"] == "success" and rec["criteria_version"] == "v3.2" and rec["imb_tol"] == 0.0166
    assert "verdict_v31" not in rec and rec["m_wheel"] == pytest.approx(9.0)
    err = L3.point_record("/x/p080", "r01_j131_c1", 0.8, mj, None, None, None)
    assert err["verdict_v32"] == "error" and err["criteria_version"] == "v3.2"
    assert err["imb_tol"] == C3.CRIT_V32["imb_tol"]
    src = open(L3.__file__, encoding="utf-8").read()
    assert "evaluate_run_v32(" in src and "evaluate_run_v31(" not in src


def write_pack(d, stage, pts, line=None, setup_sha=None):
    os.makedirs(d, exist_ok=True)
    for p in pts:
        os.makedirs(os.path.join(d, p["label"]), exist_ok=True)
        json.dump(dict(p, stage=stage), open(os.path.join(d, p["label"], "l3_point.json"), "w", encoding="utf-8"))
    st = L3.load_stage(CASES, stage)
    json.dump({"stage": stage, "variant": st["variant"], "mesh_info": {"NPOIN": 300000, "tet_nodes": 80000},
               "setup_sha256": setup_sha or L3.sha256(V.OUT), "cases_sha256": L3.sha256(CASES),
               "line": line if line is not None else L3.line_summary(pts, st)},
              open(os.path.join(d, "l3_pack_summary.json"), "w", encoding="utf-8"))


def test_merge_recomputes_line_and_gates(tmp_path):
    st = L3.load_stage(CASES, "r01_j131_c1")
    m = st["args"]["m"]
    pts = pts_fixture()
    for k, p in enumerate(pts):                     # линия вокруг расхода одномерной модели колеса
        p["m_wheel"] = m * (1.15 - 0.06 * k)
    write_pack(str(tmp_path / "a"), "r01_j131_c1", pts)
    out = tmp_path / "res.json"
    assert L3.main(["merge", "--in", str(tmp_path / "a"), "--cases", CASES, "--expect", "r01_j131_c1",
                    "--out", str(out)]) == 0
    r = json.load(open(out, encoding="utf-8"))
    assert r["passed"] and r["wheels"]["r01_j131_c1"]["line_matches_pack"] and r["missing"] == []
    assert r["setup_sha256"] == L3.sha256(V.OUT) and r["cases_sha256"] == L3.sha256(CASES)
    assert r["wheels"]["r01_j131_c1"]["setup_sha256"] == r["setup_sha256"]
    # пакет считал на другой постановке (вердикт пересобран после пробы) — проблема, ворота закрыты
    write_pack(str(tmp_path / "c"), "r01_j131_c1", pts, setup_sha="f" * 64)                  # FIXTURE
    L3.main(["merge", "--in", str(tmp_path / "c"), "--cases", CASES, "--expect", "r01_j131_c1", "--out", str(out)])
    r = json.load(open(out, encoding="utf-8"))
    assert r["passed"] is False and any("постановки" in x for x in r["problems"])
    # ожидалось второе колесо — ворота закрыты
    L3.main(["merge", "--in", str(tmp_path / "a"), "--cases", CASES, "--expect", "r01_j131_c1,r10_j757_c2",
             "--out", str(out)])
    assert json.load(open(out, encoding="utf-8"))["passed"] is False
    # линия пакета расходится с точками — проблема, ворота закрыты
    bad = L3.line_summary(pts, st)
    bad["success"] = 8
    write_pack(str(tmp_path / "b"), "r01_j131_c1", pts, line=bad)
    L3.main(["merge", "--in", str(tmp_path / "b"), "--cases", CASES, "--out", str(out)])
    r = json.load(open(out, encoding="utf-8"))
    assert r["passed"] is False and r["problems"]


def test_pack_refuses_wrong_sha(tmp_path):
    rc = L3.main(["pack", "--cases", CASES, "--cases-sha", "0" * 64, "--setup", V.OUT, "--stage", "r01_j131_c1",
                  "--pfracs", "0.5,0.6", "--time-limit", "100", "--work", str(tmp_path / "w"),
                  "--out", str(tmp_path / "o")])
    assert rc == 4 and not (tmp_path / "w").exists()



# ----------------------------------------------------------------------------------------------- v3.3: ветвь «полка»
# Ряды ниже придуманы (FIXTURE): похожи по форме на точки пробы L3 (холодный старт, разгон, база), числа не из расчётов.
P_IN, T_IN = 101325.0, 288.15
FIELD_OK = {"ok": True, "bad_frac": 0.0}
RANGES = ("eta_range_plateau", "pr_range_rel_plateau", "m_in_range_rel_plateau", "m_out_range_rel_plateau")
# охрана полки снята: ветвь засчитывается всегда — проверка, что точку держат флаги, не связанные с невязкой
LOOSE = {"plateau_drop_zero_min": -1e9, "plateau_slope_abs_max": 1e9, "plateau_range_max": 1e9, "plateau_base_min": 0,
         "plateau_field_bad_max": 1e9}


def tr_from(pr, eta):
    """Отношение полных температур, при котором η_tt (criteria_v3.pr_eta_from_avg) равна eta."""
    return 1.0 + (pr ** (0.4 / 1.4) - 1.0) / eta


def write_run_dir(d, rho, base_start, m_in, m_out, pr, eta, field_bad=0.0, l3=None, wheel="w_fx", label=None):
    """FIXTURE папка расчёта как у factorial_su2.cmd_one / l3_line.py point: шаги a_spin (строки до base_start) и base,
    history_<шаг>.csv в папке шага, sweep_summary.json, strategy.json (нагрузка базы та же — опора падения невязки =
    начало base), fact_record.json (поле: доля нефизичных узлов; None — не проверено); l3 — запись l3_point.json."""
    n = len(rho)
    os.makedirs(d, exist_ok=True)
    steps = []
    for k, (name, lo, hi) in enumerate((("a_spin", 0, base_start), ("base", base_start, n))):
        sd = f"{k + 1:02d}_{name}"
        os.makedirs(os.path.join(d, sd), exist_ok=True)
        with open(os.path.join(d, sd, f"history_{sd}.csv"), "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow([f'"{c}"' for c in COLS])
            for i in range(lo, hi):
                w.writerow([i - lo, rho[i], m_in[i], m_out[i], P_IN, P_IN * pr[i], T_IN, T_IN * tr_from(pr[i], eta[i]),
                            pr[i], 100 * eta[i], 12.0])
        steps.append({"step": name, "dir": sd, "decision": "advance" if name == "a_spin" else "cap",
                      "metrics": {"TR_tt": tr_from(pr[hi - 1], eta[hi - 1])}})
    json.dump({"verdict": "cap", "steps": steps}, open(os.path.join(d, "sweep_summary.json"), "w", encoding="utf-8"))
    json.dump({"steps": [{"name": "a_spin", "load": 0.75}, {"name": "base", "load": 0.75, "pramp": 150}]},
              open(os.path.join(d, "strategy.json"), "w", encoding="utf-8"))
    field = None if field_bad is None else {"ok": field_bad <= 1e-3, "bad_frac": field_bad}
    json.dump({"label": label or os.path.basename(d), "wheel": wheel, "field": field},
              open(os.path.join(d, "fact_record.json"), "w", encoding="utf-8"))
    if l3 is not None:
        json.dump(l3, open(os.path.join(d, "l3_point.json"), "w", encoding="utf-8"))
    return field


def ser_restart(n_base=13500, base_start=1500, rho0=-4.70, rho_b=-6.50, shelf=-8.10, tau_rho=600.0, tau_int=300.0,
                eta_drift=0.0, rho_slope=0.0):
    """FIXTURE точка, вошедшая в базу почти сошедшейся (как с рестарта соседней точки линии): холодный старт rho0, к началу
    base невязка уже rho_b; в базе спадает ещё на rho_b − shelf (1,6 порядка — меньше 3 от опоры) и встаёт на полку;
    интегралы застывают (переход затухает с tau_int). eta_drift — дрейф η за итерацию базы, rho_slope — невязка в базе
    вместо полки идёт прямой (порядков за итерацию)."""
    rho = [rho0 + (rho_b - rho0) * i / base_start for i in range(base_start)]
    if rho_slope:
        rho += [rho_b + rho_slope * k for k in range(n_base)]
    else:
        rho += [shelf + (rho_b - shelf) * math.exp(-k / tau_rho) for k in range(n_base)]
    dec = [1.0] * base_start + [math.exp(-k / tau_int) for k in range(n_base)]
    m_in = [1.0 + 0.02 * x for x in dec]
    m_out = [-0.99 * x for x in m_in]                               # дисбаланс 1 % — ниже порога v3.2
    pr = [3.2 * (1.0 + 0.01 * x) for x in dec]
    eta = [0.72 + 0.01 * x for x in dec[:base_start]] + [0.72 + 0.01 * dec[base_start + k] + eta_drift * k
                                                         for k in range(n_base)]
    return {"rho": rho, "base_start": base_start, "m_in": m_in, "m_out": m_out, "pr": pr, "eta": eta}


def ser_surge(n_base=6500, base_start=1500):
    """FIXTURE помпаж: невязка стоит на −5,7 ± 0,1 (холодный старт −4,7 — падение около порядка), расход на входе
    колеблется и уходит в минус (обратный ток), на выходе — со сдвигом фазы, π колеблется на 5 %, η 1,09–1,11 (нефизично)."""
    rho = [-4.70 - 0.8 * i / base_start for i in range(base_start)] + [-5.70 + 0.1 * math.sin(k / 50.0)
                                                                       for k in range(n_base)]
    n = len(rho)
    m_in = [0.30 + 0.50 * math.sin(i / 37.0) for i in range(n)]
    m_out = [-(0.30 + 0.45 * math.sin(i / 37.0 + 0.6)) for i in range(n)]
    pr = [3.0 * (1.0 + 0.05 * math.sin(i / 41.0)) for i in range(n)]
    eta = [1.10 + 0.01 * math.sin(i / 23.0) for i in range(n)]
    return {"rho": rho, "base_start": base_start, "m_in": m_in, "m_out": m_out, "pr": pr, "eta": eta}


def ser_imbalance(n_base=6000, base_start=1500):
    """FIXTURE дисбаланс выше допуска и монотонно убывает (8,7 % -> 6,0 %; выход больше входа по модулю нет — выход
    меньше), невязка идёт прямой −0,034 порядка на 100 итераций до пола SU2 (−10,0003): останов по полу."""
    rho = [-4.70 + (-7.96 + 4.70) * i / base_start for i in range(base_start)]
    rho += [-7.96 - (10.0003 - 7.96) * k / (n_base - 1) for k in range(n_base)]
    imb = [0.087] * base_start + [0.060 + 0.027 * math.exp(-k / 800.0) for k in range(n_base)]
    n = len(rho)
    return {"rho": rho, "base_start": base_start, "m_in": [1.0] * n, "m_out": [-(1.0 - x) for x in imb],
            "pr": [3.2] * n, "eta": [0.72] * n}


def ser_cold(n_base=3700, base_start=300):
    """FIXTURE холодный старт без рестарта: в базе невязка падает на 4,6 порядка от начала base (не до пола), база короче
    5000 итераций — полка закрыта (P4), success только по ветви падения."""
    rho = [-4.70 - 0.30 * i / base_start for i in range(base_start)]
    rho += [-9.60 + 4.60 * math.exp(-k / 500.0) for k in range(n_base)]
    dec = [1.0] * base_start + [math.exp(-k / 300.0) for k in range(n_base)]
    return {"rho": rho, "base_start": base_start, "m_in": [1.0 + 0.02 * x for x in dec],
            "m_out": [-0.99 * (1.0 + 0.02 * x) for x in dec], "pr": [3.2 * (1 + 0.01 * x) for x in dec],
            "eta": [0.72 + 0.01 * x for x in dec]}


def _run(tmp_path, name, ser, field_bad=0.0, **kw):
    d = str(tmp_path / name)
    field = write_run_dir(d, ser["rho"], ser["base_start"], ser["m_in"], ser["m_out"], ser["pr"], ser["eta"],
                          field_bad=field_bad, **kw)
    return d, field


def test_crit_v33_table_and_versions():
    """Пороги v3.3 — таблица CRIT_V33 = CRIT_V32 плюс шесть порогов полки (прочие не тронуты), у каждого — основание;
    версии: v3.3 — вывод по умолчанию, v3.2 — для перевердикта; ворота пробы L3 — по v3.2 до решения владельца."""
    assert {k: v for k, v in C3.CRIT_V33.items() if k not in C3.PLATEAU_KEYS} == C3.CRIT_V32
    assert {k: C3.CRIT_V33[k] for k in C3.PLATEAU_KEYS} == {
        "plateau_drop_zero_min": 3.0, "plateau_window": 3000, "plateau_slope_abs_max": 0.001, "plateau_range_max": 1e-5,
        "plateau_base_min": 5000, "plateau_field_bad_max": 1e-4}
    assert set(C3.V33_PROVENANCE["basis"]) == set(C3.PLATEAU_KEYS) and "владельца" in C3.V33_PROVENANCE["decision"]
    assert C3.CRITERIA_VERSIONS == ("v3.2", "v3.3") and C3.CRITERIA_DEFAULT == "v3.3"
    assert C3.verdict_from_numbers(nums())["version"] == "v3.3"
    assert C3.verdict_from_numbers(nums(), "v3.2")["version"] == "v3.2"
    with pytest.raises(ValueError):
        C3.verdict_from_numbers(nums(), "v3.4")
    assert L3.CRITERIA_VERSION == "v3.2" and L3.CRITERIA_ALONGSIDE == "v3.3"


def test_v33_restart_plateau_success_v32_not(tmp_path):
    """Точка с рестартом: полка невязки на 1,6 порядка ниже опорной строки базы, интегралы застыли, от холодного старта —
    3,4 порядка: v3.3 — success по ветви полки, v3.2 — established (не выполнена только невязка). Откуда уровни — в записи:
    строка 0 (холодный старт), опорная строка базы, строки окна полки."""
    d, field = _run(tmp_path, "restart", ser_restart())
    v32, v33 = C3.evaluate_run_v32(d, None, field), C3.evaluate_run_v33(d, None, field)
    assert v32["verdict"] == "established" and v32["failed"] == ["residual_converged"]
    assert v32["residual_branch"] == "none" and "plateau" not in v32
    assert v33["verdict"] == "success" and v33["version"] == "v3.3" and v33["failed"] == []
    assert v33["residual_branch"] == "plateau" and v33["criteria"]["residual_converged"] and v33["plateau"]["ok"]
    vals = v33["values"]
    assert 1.0 <= vals["drop_from_base_ref"] <= 2.0 and vals["drop_from_base_ref"] == pytest.approx(1.6, abs=1e-6)
    assert vals["drop_from_zero"] == pytest.approx(3.4, abs=1e-6) and vals["rho_zero"] == -4.70
    assert vals["rho_zero_row"] == 0 and vals["base_start_row"] == vals["base_ref_row"] == 1500
    assert vals["rho_base_ref"] == pytest.approx(-6.50) and vals["base_iters"] == 13500
    assert vals["plateau_window_rows"] == [12000, 14999] and vals["plateau_window_iter"] == 3000
    assert abs(vals["slope_per_100_iter_plateau"]) <= 1e-6 and all(vals[k] <= 1e-12 for k in RANGES)
    assert v33["plateau"]["values"]["rho_zero_row"] == 0 and v33["plateau"]["thresholds"]["plateau_window"] == 3000
    both = C3.evaluate_run_versions(d, None, field)                   # перевердикт: обе версии по одним числам
    assert (both["v3.2"]["verdict"], both["v3.3"]["verdict"]) == ("established", "success")
    assert both["v3.2"]["values"] == both["v3.3"]["values"]
    summ = json.load(open(os.path.join(d, "sweep_summary.json"), encoding="utf-8"))   # потребитель: l3_line.py point
    strat = json.load(open(os.path.join(d, "strategy.json"), encoding="utf-8"))
    p32, p33 = L3.point_verdict(d, None, field, summ, strat), L3.point_verdict_v33(d, None, field, summ, strat)
    assert (p32["verdict"], p33["verdict"], p33["residual_branch"]) == ("established", "success", "plateau")
    nof = C3.evaluate_run_v33(d, None, None)                          # поле не проверено — ветвь закрыта
    assert nof["verdict"] == "established" and nof["plateau"]["unchecked"] == ["P5_field_clean"]
    out = tmp_path / "v.json"                                         # CLI: v3.3 по умолчанию, v3.2 — ключом
    assert C3.main(["verdict", d, "--out", str(out)]) == 0               # поле — из fact_record.json
    r = json.load(open(out, encoding="utf-8"))
    assert r["version"] == "v3.3" and r["verdict"] == "success" and r["residual_branch"] == "plateau"
    assert C3.main(["verdict", d, "--criteria", "v3.2", "--out", str(out)]) == 0
    assert json.load(open(out, encoding="utf-8"))["verdict"] == "established"
    assert C3.main(["verdict", d, "--criteria", "both", "--field-bad-frac", "5e-4", "--out", str(out)]) == 0
    r = json.load(open(out, encoding="utf-8"))
    assert r["v3.3"]["verdict"] == "established" and r["v3.3"]["plateau"]["failed"] == ["P5_field_clean"]


def test_v33_surge_not_success_any_residual_branch(tmp_path):
    """Помпаж: расход на входе колеблется и уходит в минус, η > 1 — не success ни в одной версии; полка не засчитана
    (P1 — падение от старта около порядка, P3 — интегралы не застыли), и даже засчитанная невязка (охрана полки снята)
    не делает точку success: держат флаги, не связанные с невязкой."""
    ser = ser_surge()
    assert min(ser["m_in"]) < 0 < max(ser["m_in"]) and min(ser["eta"]) > 1.0          # FIXTURE: обратный ток, η > 1
    d, field = _run(tmp_path, "surge", ser)
    recs = C3.evaluate_run_versions(d, None, field)
    for v in recs.values():
        assert v["verdict"] == "reached_base", v["failed"]
        assert {"pr_eta_physical", "imbalance_le_tol", "eta_stable", "pr_stable", "inflow_stable",
                "residual_converged"} <= set(v["failed"])
        assert v["residual_branch"] == "none"
    pl = recs["v3.3"]["plateau"]
    assert not pl["ok"] and {"P1_drop_from_zero", "P3_integrals_frozen"} <= set(pl["failed"])
    assert pl["values"]["drop_from_zero"] < 1.5
    loose = C3.evaluate_run_v33(d, None, field, crit=LOOSE)
    assert loose["plateau"]["ok"] and loose["residual_branch"] == "plateau" and loose["criteria"]["residual_converged"]
    assert loose["verdict"] == "reached_base" and "residual_converged" not in loose["failed"]
    assert {"pr_eta_physical", "imbalance_le_tol"} <= set(loose["failed"])


def test_v33_imbalance_above_tol_decreasing_not_success(tmp_path):
    """Дисбаланс выше допуска v3.2 и монотонно убывает (8,7 % -> 6,0 %), невязка дошла до пола SU2: невязка засчитана по
    полу в обеих версиях, но точка — reached_base (не выполнен только дисбаланс); полка не засчитана (P2 — невязка ещё
    падает, P3 — расход на выходе не застыл), и снятая охрана полки вердикт не меняет."""
    d, field = _run(tmp_path, "imb", ser_imbalance())
    recs = C3.evaluate_run_versions(d, None, field)
    for v in recs.values():
        assert v["verdict"] == "reached_base" and v["failed"] == ["imbalance_le_tol"]
        assert v["residual_branch"] == "floor" and v["su2_floor"]
        assert v["values"]["imbalance_mean"] == pytest.approx(0.060, abs=2e-4)
        assert v["values"]["imbalance_mean"] > 3 * C3.CRIT_V32["imb_tol"]
    pl = recs["v3.3"]["plateau"]
    assert {"P2_slope_flat", "P3_integrals_frozen"} <= set(pl["failed"])
    assert pl["values"]["slope_per_100_iter_plateau"] == pytest.approx(-0.034, abs=1e-3)
    loose = C3.evaluate_run_v33(d, None, field, crit=LOOSE)
    assert loose["verdict"] == "reached_base" and loose["failed"] == ["imbalance_le_tol"]


def test_v33_plateau_with_drifting_eta_not_success(tmp_path):
    """Полка невязки, π и расходы застыли, но η дрейфует на 2e-5 за 1000 итераций: стационарность v3.2 (размах 1e-3 за
    1000) выполнена — established; полка v3.3 закрыта только размахом η за 3000 (6e-5 > 1e-5) — тоже established."""
    d, field = _run(tmp_path, "eta", ser_restart(eta_drift=2e-8))
    recs = C3.evaluate_run_versions(d, None, field)
    assert recs["v3.2"]["verdict"] == recs["v3.3"]["verdict"] == "established"
    assert recs["v3.2"]["criteria"]["eta_stable"] is True
    pl = recs["v3.3"]["plateau"]
    assert pl["failed"] == ["P3_integrals_frozen"] and pl["unchecked"] == []
    assert pl["ranges_ok"] == {"eta_range_plateau": False, "pr_range_rel_plateau": True, "m_in_range_rel_plateau": True,
                               "m_out_range_rel_plateau": True}
    assert pl["values"]["eta_range_plateau"] == pytest.approx(6e-5, rel=1e-3)
    assert recs["v3.3"]["values"]["eta_range"] == pytest.approx(2e-5, rel=1e-3)


def test_v33_cold_start_drop_success_both(tmp_path):
    """Холодный старт с падением >= 3 порядков от начала base — success в обеих версиях по ветви падения; полка закрыта
    (база 3700 < 5000, невязка ещё спадает), так что success v3.3 держится на прежней ветви."""
    d, field = _run(tmp_path, "cold", ser_cold())
    recs = C3.evaluate_run_versions(d, None, field)
    for v in recs.values():
        assert v["verdict"] == "success" and v["residual_branch"] == "drop" and not v["su2_floor"]
        assert v["values"]["drop_from_base_ref"] >= 3.0
    pl = recs["v3.3"]["plateau"]                                      # база короче 5000, невязка ещё спадает
    assert not pl["ok"] and "P4_base_long" in pl["failed"] and pl["conditions"]["P1_drop_from_zero"] is True


@pytest.mark.parametrize("kind,cond", [("near_cold", "P1_drop_from_zero"), ("converging", "P2_slope_flat"),
                                       ("short_base", "P4_base_long"), ("field_bad", "P5_field_clean")])
def test_v33_each_guard_closes_plateau(tmp_path, kind, cond):
    """Каждое условие охраны полки закрывает ветвь само: ряд как у точки с рестартом, нарушено ровно одно условие —
    established в обеих версиях. near_cold — холодный старт −6,0 (падение 2,1 < 3); converging — невязка ещё падает
    (−0,02 порядка на 100 итераций, за базу 2,7 < 3); short_base — база 4000 < 5000; field_bad — нефизичных узлов 5e-4
    (field_physical v3.2 выполнен: <= 1e-3)."""
    ser, fb = {"near_cold": (ser_restart(rho0=-6.0), 0.0),
               "converging": (ser_restart(rho_slope=-2e-4), 0.0),
               "short_base": (ser_restart(n_base=4000, tau_rho=150.0, tau_int=100.0), 0.0),
               "field_bad": (ser_restart(), 5e-4)}[kind]
    d, field = _run(tmp_path, kind, ser, field_bad=fb)
    recs = C3.evaluate_run_versions(d, None, field)
    assert recs["v3.2"]["verdict"] == recs["v3.3"]["verdict"] == "established", recs["v3.3"]["failed"]
    assert recs["v3.3"]["plateau"]["failed"] == [cond] and recs["v3.3"]["residual_branch"] == "none"
    assert recs["v3.3"]["failed"] == ["residual_converged"]


def test_v33_never_worse_than_v32_on_numbers():
    """v3.3 строго шире v3.2: на сетке придуманных чисел (FIXTURE) вердикт v3.3 не хуже; различаются только
    established -> success по ветви полки; прочие флаги совпадают."""
    import itertools
    rank = C3.VERDICT_RANK
    seen = set()
    grid = itertools.product((0.5, 3.1), (-8.0, -10.0003), (0.0, 0.02), (0.01, 0.02), (800, 4000, 6000),
                             (0.0, 5e-5, 5e-4, None), (0.72, 1.05), (True, False), (3.5, 2.0), (0.0, 0.0005),
                             (0.0, 3e-5), (True, False), (0.0, 0.8))
    for d3, rl, sl3, imb, bi, bad, eta, sign, dz, slp, rng, full, cyc in grid:
        n = nums(drop_from_base_ref=d3, rho_last=rl, imbalance_mean=imb, base_iters=bi, field_bad_frac=bad, eta_last=eta,
                 sign_ok=sign, drop_from_zero=dz, drop_from_zero_plateau=dz - cyc, plateau_window_full=full,
                 slope_per_100_iter_plateau=slp,
                 eta_range_plateau=rng, pr_range_rel_plateau=rng / 2, m_in_range_rel_plateau=0.0,
                 m_out_range_rel_plateau=0.0, m_out_range_rel=1e-6, slope_per_100_iter=sl3 - 0.01)
        a, b = C3.v32_from_numbers(n), C3.v33_from_numbers(n)
        assert rank[b["verdict"]] >= rank[a["verdict"]], n
        if a["verdict"] != b["verdict"]:
            assert (a["verdict"], b["verdict"], b["residual_branch"]) == ("established", "success", "plateau"), n
        assert {k: v for k, v in a["criteria"].items() if k != "residual_converged"} == \
               {k: v for k, v in b["criteria"].items() if k != "residual_converged"}
        if b["residual_branch"] == "plateau":                       # P1 — по худшей строке окна, не по последней
            assert n["drop_from_zero_plateau"] >= C3.CRIT_V33["plateau_drop_zero_min"], n
        seen.add((a["verdict"], b["verdict"]))
    assert ("established", "success") in seen and ("established", "established") in seen   # ветвь работает и закрыта


def test_v33_plateau_numbers_short_window_and_summary_rows():
    """Окно полки короче 3000 итераций — P2 и P3 не выполнены (False); у строк сводки окна нет — не проверены (None), ветвь
    закрыта: на 7edd по сводке v3.3 = v3.2 (блок v33 вердикта — то же и оценка established-строк по условиям, не
    зависящим от окна). P1 по сводке — только верхняя граница: худшей строки окна нет, падение до последней строки
    >= 3 — P1 не проверено (None), < 3 — не выполнено (False)."""
    s = ser_restart(n_base=2500)
    pn = C3.plateau_numbers(s, s["base_start"], 3000)
    assert pn["plateau_window_full"] is False and pn["slope_per_100_iter_plateau"] is None
    pl = C3.plateau_check(nums(drop_from_zero=3.5, base_iters=2500, **pn))
    assert pl["conditions"]["P2_slope_flat"] is False and pl["conditions"]["P3_integrals_frozen"] is False
    r = {"verdict": "cap", "divergence": None, "drops": {"drop_from_base_ref": 1.5, "rho_last": -8.0, "rho_zero": -4.7,
                                                         "drop_from_zero": 3.3},
         "values_v3": {"base_iters": 9000, "pr_last": 3.0, "eta_last": 0.7, "rms_rho_slope_per_100_iter": 0.0,
                       "sign_ok_window": True, "imbalance_mean": 0.01, "eta_range": 0.0, "pr_range_rel": 0.0,
                       "m_in_range_rel": 0.0}, "values": {"field_bad_frac": 0.0}}
    n = C3.numbers_from_merged_row(r)
    assert n["drop_from_zero"] == 3.3 and n["slope_per_100_iter_plateau"] is None and n["drop_from_zero_plateau"] is None
    assert n["rho_max_plateau"] is None
    b = C3.v33_from_numbers(n)
    assert b["verdict"] == "established" and set(b["plateau"]["unchecked"]) == {"P1_drop_from_zero", "P2_slope_flat",
                                                                                "P3_integrals_frozen"}
    r["drops"]["drop_from_zero"] = 2.9
    b = C3.v33_from_numbers(C3.numbers_from_merged_row(r))
    assert b["plateau"]["conditions"]["P1_drop_from_zero"] is False and "P1_drop_from_zero" in b["plateau"]["failed"]


def test_verdict_v33_block(doc):
    """Блок v33 вердикта 7edd: вердикты v3.2 и v3.3 по сводке совпадают (окна полки нет), каждую established-строку
    исключает условие полки, не зависящее от окна или ограниченное окном 1000 снизу; постановка L3 — по v3.2."""
    v = doc["v33"]
    assert v["thresholds"] == {k: C3.CRIT_V33[k] for k in C3.PLATEAU_KEYS} and v["provenance"] == C3.V33_PROVENANCE
    assert v["counts"] == doc["v32"]["counts"] and v["rows_changed_verdict"] == [] and v["rows_worse"] == 0
    assert v["plateau_checkable_from_summary"] is False and v["candidates_from_summary"] == []
    est = {x["label"]: x["excluded_by"] for x in v["established_v32_estimate"]}
    assert len(est) == doc["v32"]["counts"]["established"] == 8
    assert all("P1_drop_from_zero" in est[k] for k in ("c11_kv3_r1", "c12_kv3_r2", "s1_rmuscl_kv3_r1"))
    assert est["c13_kv3_r1"] == ["P3_integrals_frozen (окно 1000)"]                 # ещё сходится: P3 по окну 1000
    assert doc["method"]["v33_rule"] == C3.V33_NOTE and doc["l3_setup"]["criteria_version"] == "v3.2"


def test_l3_point_record_v33_alongside_and_line_by_version():
    """Точка L3: v3.2 решает ворота, v3.3 пишется рядом (verdict_v33, ветви невязки обеих версий, условия полки, числа);
    линия и проба по v3.3 — по ключу version (справочно), по умолчанию — v3.2."""
    mj = {"d1": {"m": 21.0, "PR": 3.5, "rpm": 30000.0, "double_sided": False}, "su2": {"periodic": {"angle_deg": 40.0}}}
    v32 = {"verdict": "established", "failed": ["residual_converged"], "criteria": {}, "residual_branch": "none",
           "version": "v3.2", "imb_tol": 0.0166, "values": {"m_in_last": 1.0, "pr_last": 3.4, "eta_last": 0.7}}
    v33 = dict(v32, verdict="success", failed=[], residual_branch="plateau", version="v3.3",
               plateau={"ok": True, "conditions": {"P1_drop_from_zero": True}, "failed": [], "unchecked": []},
               values={"m_in_last": 1.0, "pr_last": 3.4, "eta_last": 0.7, "rho_zero": -4.7, "drop_from_zero": 3.4,
                       "drop_from_zero_plateau": 3.35, "rho_max_plateau": -8.05, "rho_max_plateau_row": 12000,
                       "rho_range_plateau": 0.05, "slope_per_100_iter_plateau": 0.0, "eta_range_plateau": 0.0})  # FIXTURE
    rec = L3.point_record("/x/p080", "r01_j131_c1", 0.8, mj, None, v32, {"m_passage_1d": 1.1}, v33)
    assert rec["verdict_v32"] == "established" and rec["criteria_version"] == "v3.2"
    assert rec["verdict_v33"] == "success" and rec["criteria_alongside"] == "v3.3"
    assert rec["residual_branch_v32"] == "none" and rec["residual_branch_v33"] == "plateau"
    assert rec["plateau_v33"]["ok"] is True and rec["drop_from_zero"] == 3.4 and rec["rho_zero"] == -4.7
    assert set(RANGES) <= set(rec) and "slope_per_100_iter_plateau" in rec and "field_bad_frac" in rec
    assert (rec["drop_from_zero_plateau"], rec["rho_max_plateau"], rec["rho_max_plateau_row"], rec["rho_range_plateau"]) \
        == (3.35, -8.05, 12000, 0.05)                                   # опора P1 — худшая строка окна полки
    err = L3.point_record("/x/p080", "r01_j131_c1", 0.8, mj, None, v32, None, {"verdict": "error", "error": "x"})
    assert err["verdict_v33"] == "error" and err["error_v33"] == "x" and err["verdict_v32"] == "established"
    st = {"args": {"m": 21.0}, "meanline": {"PRs": 3.5, "eta_p": 0.86}}
    pts = pts_fixture(n_ok=3)
    for p in pts[3:5]:
        p["verdict_v33"] = "success"
    for p in pts[:3] + pts[5:]:
        p["verdict_v33"] = p["verdict_v32"]
    s2, s3 = L3.line_summary(pts, st), L3.line_summary(pts, st, version="v3.3")
    assert s2["success"] == 3 and s3["success"] == 5 and s3["criteria_versions"] == ["v3.3"]
    assert not L3.probe_pass(s2, True)["pass"] and L3.probe_pass(s3, True, version="v3.3")["pass"]
    assert L3.probe_pass(s3, True)["checks"]["criteria_current"] is False       # ворота — только v3.2
    src = open(L3.__file__, encoding="utf-8").read()
    assert "evaluate_run_v33(" in src and "point_verdict_v33(" in src


def _l3_rec(stage, pf, verdict_v32, m):
    return {"stage": stage, "label": L3.point_label(pf), "pfrac": pf, "p_out_Pa": 1e5 * (1 + pf), "m_wheel": m,
            "m_frac_1d": None, "pr_tt": 3.0 + pf, "eta_tt": 0.72, "imbalance_mean": 0.01, "iters_total": 15000,
            "criteria_version": "v3.2", "verdict_v32": verdict_v32, "d1": {"m": 21.0, "PR": 3.5, "rpm": 3e4}}


def test_reverdict_v33_on_fixture_dirs(tmp_path):
    """Перевердикт папок задач (FIXTURE): точка с полкой — established -> success, холодный старт — success в обеих,
    помпаж — reached_base в обеих; хуже не стало ни у кого, заведомо плохая точка не получила success, пересчёт v3.2
    совпал с записью на машине; попытки _lost пропущены; линия колеса — по v3.2 и по v3.3. Нарушение любой проверки —
    код 3."""
    import reverdict_v33 as RV
    root = tmp_path / "runs" / "fx"
    job = root / "l3v3p-w1"
    _run(job, "p080", ser_restart(), l3=_l3_rec("w1", 0.8, "established", 22.0))
    _run(job, "p090", ser_cold(), l3=_l3_rec("w1", 0.9, "success", 21.5))
    _run(job, "p120", ser_surge(), l3=_l3_rec("w1", 1.2, "reached_base", 19.0))
    _run(root / "_lost" / "a1" / "l3v3p-w1", "p080", ser_cold(), l3=_l3_rec("w1", 0.8, "success", 22.0))
    cases = tmp_path / "l3_cases_fx.json"                             # FIXTURE задания: расход и π одномерной модели
    json.dump({"variants": [{"key": "v_fx", "stages": [{"id": "w1", "args": {"m": 21.0},
                                                         "meanline": {"PRs": 3.5, "eta_p": 0.86}}]}]},
              open(cases, "w", encoding="utf-8"))
    out = tmp_path / "rv.json"
    rc = RV.main(["--in", f"fx={root}", "--out", str(out), "--must-not-success", "fx:w1/p120",
                  "--cases", f"fx={cases}"])
    d = json.load(open(out, encoding="utf-8"))
    assert rc == 0 and d["passed"], d["checks"]
    assert d["points"] == 3 and d["problems"] == [] and d["errors"] == []
    assert d["transitions"] == {"established -> success": 1, "reached_base -> reached_base": 1, "success -> success": 1}
    assert d["rows_better"] == 1 and d["rows_worse"] == 0 and d["changed"][0]["point"] == "p080"
    w = d["runs"]["fx"]["wheels"]["w1"]
    assert (w["p080"]["verdict_v32"], w["p080"]["verdict_v33"], w["p080"]["residual_branch_v33"]) == \
           ("established", "success", "plateau")
    assert w["p090"]["residual_branch_v32"] == w["p090"]["residual_branch_v33"] == "drop"
    assert w["p120"]["plateau_v33"]["ok"] is False and all(x["recorded_matches"] for x in w.values())
    assert w["p080"]["values"]["drop_from_zero"] == pytest.approx(3.4, abs=1e-6) and w["p080"]["values"]["pr_1d"] == 3.5
    assert w["p080"]["dir"] == os.path.join("l3v3p-w1", "p080") and w["p080"]["field_source"] == "fact_record.json field"
    ln = d["runs"]["fx"]["lines_l3"]["w1"]
    assert ln["v3.2"]["line"]["success"] == 1 and ln["v3.3"]["line"]["success"] == 2
    assert ln["v3.3"]["line"]["m_1d"] == 21.0 and d["cases"]["fx"]["sha256"] == V.sha256(str(cases))
    assert d["code_sha256"][f"{RV.REL}/criteria_v3.py"] == V.sha256(C3.__file__)
    assert RV.main(["--in", f"fx={root}", "--out", str(out), "--must-not-success", "*:w1/p09*"]) == 3
    assert json.load(open(out, encoding="utf-8"))["checks"]["must_not_success_ok"] is False
    json.dump(_l3_rec("w1", 0.9, "established", 21.5), open(job / "p090" / "l3_point.json", "w", encoding="utf-8"))
    assert RV.main(["--in", f"fx={root}", "--out", str(out)]) == 3              # пересчёт v3.2 расходится с записью
    assert json.load(open(out, encoding="utf-8"))["recorded_mismatch"]
    assert RV.main(["--in", f"fx={tmp_path / 'nope'}", "--out", str(out)]) == 1


# ----------------------------------------------------------------------------------------------- v3.3: правки по скептикам
def ser_cycle(mean, amp, period=None, end="trough", seed=None, n_base=13500, base_start=1500, rho0=-4.70, rho_b=-6.50):
    """FIXTURE невязка на полке с циклом или шумом при застывших интегралах (интегралы, расходы, η и π — как у
    ser_restart): холодный старт rho0, к началу base — rho_b, в базе переход к среднему mean (затухает с 600 итерациями) и
    размах ±amp, нарастающий так же (опорная строка базы — ровно rho_b). Цикл — косинус с периодом period итераций
    (целое число периодов в окне — наклон МНК около нуля), шум — равномерный (seed). end — фаза последней строки:
    trough — впадина (mean − amp), crest — гребень (mean + amp)."""
    s = ser_restart(n_base=n_base, base_start=base_start, rho0=rho0, rho_b=rho_b)
    rnd = random.Random(seed)
    sign = -1.0 if end == "trough" else 1.0
    rho = s["rho"][:base_start]
    for k in range(n_base):
        if period:
            w = sign * math.cos(2.0 * math.pi * (k - (n_base - 1)) / period)
        else:
            w = rnd.uniform(-1.0, 1.0) if k < n_base - 1 else sign
        g = 1.0 - math.exp(-k / 600.0)
        rho.append(mean + (rho_b - mean) * (1.0 - g) + amp * g * w)
    s["rho"] = rho
    return s


# имя -> (среднее, размах, период; None — шум): падение от холодного старта −4,70 до впадины >= 3, до гребня < 3
CYCLES = {"cycle_p10": (-7.0, 1.0, 10), "cycle_p4": (-7.0, 1.0, 4), "cycle_p8_wide": (-7.0, 1.5, 8),
          "mean_ok_crest_not": (-7.8, 0.3, 10), "noise": (-7.60, 0.15, None)}


@pytest.mark.parametrize("name", sorted(CYCLES))
def test_v33_cycle_or_noise_on_plateau_not_success_any_phase(tmp_path, name):
    """Замечание скептика 1: цикл или шум rms[Rho] на полке с нулевым наклоном при застывших интегралах. До правки P1
    мерил падение до последней строки: впадина в конце давала success по полке, гребень — established (вердикт от фазы).
    Теперь P1 — до худшей (максимальной) строки окна полки: обе фазы — established, полку закрывает только P1, хотя до
    последней строки (впадины) падение >= 3. mean_ok_crest_not — среднее падение по окну 3,1 >= 3, до худшей строки 2,8:
    ловит и замену худшей строки средним. Ровная полка (ser_restart) — по-прежнему success (test_v33_restart_...)."""
    mean, amp, period = CYCLES[name]
    got = {}
    for end in ("trough", "crest"):
        ser = ser_cycle(mean, amp, period, end, seed=7)
        d, field = _run(tmp_path, f"{name}_{end}", ser)
        recs = C3.evaluate_run_versions(d, None, field)
        v32, v33 = recs["v3.2"], recs["v3.3"]
        assert v32["verdict"] == "established" and v32["failed"] == ["residual_converged"], (end, v32["failed"])
        assert v33["verdict"] == "established" and v33["residual_branch"] == "none", (end, v33["plateau"]["values"])
        pl, vals = v33["plateau"], v33["values"]
        assert pl["failed"] == ["P1_drop_from_zero"] and pl["unchecked"] == []          # P2–P5 выполнены: держит только P1
        assert abs(vals["slope_per_100_iter_plateau"]) <= C3.CRIT_V33["plateau_slope_abs_max"]
        lo, hi = vals["plateau_window_rows"]
        row = vals["rho_max_plateau_row"]
        assert lo <= row <= hi and vals["rho_max_plateau"] == ser["rho"][row] == max(ser["rho"][lo:hi + 1])
        assert vals["drop_from_zero_plateau"] == pytest.approx(-4.70 - vals["rho_max_plateau"], abs=1e-12)
        assert vals["drop_from_zero_plateau"] < 3.0 and vals["rho_range_plateau"] > amp
        assert pl["values"]["drop_from_zero_plateau"] == vals["drop_from_zero_plateau"]
        if period:
            assert vals["rho_max_plateau"] == pytest.approx(mean + amp, abs=1e-6)
        if end == "trough":                                             # по последней строке P1 был бы выполнен
            assert vals["drop_from_zero"] >= 3.0 and vals["rho_last"] == pytest.approx(mean - amp, abs=1e-6)
        got[end] = v33["verdict"]
    assert got["trough"] == got["crest"]                                # вердикт не зависит от фазы последней строки
    if name == "mean_ok_crest_not":
        n = len(ser["rho"])
        w = ser["rho"][n - 3000:]
        assert -4.70 - sum(w) / len(w) >= 3.0                           # среднее падение по окну >= 3


def test_v33_p1_worst_row_of_window_on_numbers():
    """P1 по числам: решает падение до худшей строки окна (drop_from_zero_plateau), а не до последней строки; без худшей
    строки (сводка, нечисло в окне) — верхняя граница: падение до последней строки < 3 — не выполнено, иначе не проверено."""
    base = dict(drop_from_zero=3.4, plateau_window_full=True, slope_per_100_iter_plateau=0.0, eta_range_plateau=0.0,
                pr_range_rel_plateau=0.0, m_in_range_rel_plateau=0.0, m_out_range_rel_plateau=0.0, base_iters=13500)
    p1 = lambda **kw: C3.plateau_check(nums(**dict(base, **kw)))["conditions"]["P1_drop_from_zero"]    # noqa: E731
    assert p1(drop_from_zero_plateau=3.05) is True
    assert p1(drop_from_zero_plateau=2.8) is False                      # до последней 3,4, до худшей строки окна 2,8
    assert p1(drop_from_zero_plateau=float("nan")) is False
    assert p1(drop_from_zero_plateau=None) is None
    assert p1(drop_from_zero_plateau=None, drop_from_zero=2.5) is False
    assert C3.plateau_check(nums(**dict(base, drop_from_zero_plateau=3.05)))["ok"] is True
    ok = C3.v33_from_numbers(nums(**dict(base, drop_from_zero_plateau=3.05, drop_from_base_ref=1.6, rho_last=-8.1)))
    no = C3.v33_from_numbers(nums(**dict(base, drop_from_zero_plateau=2.8, drop_from_base_ref=1.6, rho_last=-8.1)))
    assert (ok["verdict"], ok["residual_branch"]) == ("success", "plateau")
    assert (no["verdict"], no["residual_branch"]) == ("established", "none")
    s = ser_restart()
    s["rho"][-5] = float("nan")                                          # нечисло в окне: худшей строки нет
    pn = C3.plateau_numbers(s, s["base_start"], 3000)
    assert pn["plateau_window_full"] is True and pn["rho_max_plateau"] is None and pn["rho_max_plateau_row"] is None


def _rv_root(tmp_path):
    """FIXTURE папки задач для --must-not-success: p080 — полка (v3.2 established, v3.3 success — только по v3.3), p110 —
    цикл невязки (established в обеих), p120 — помпаж (reached_base в обеих)."""
    root = tmp_path / "runs" / "fx"
    job = root / "l3v3p-w1"
    _run(job, "p080", ser_restart(), l3=_l3_rec("w1", 0.8, "established", 22.0))
    _run(job, "p110", ser_cycle(-7.0, 1.0, 10, "trough"), l3=_l3_rec("w1", 1.1, "established", 20.0))
    _run(job, "p120", ser_surge(), l3=_l3_rec("w1", 1.2, "reached_base", 19.0))
    return root


def test_reverdict_must_not_success_v33_only_and_unmatched(tmp_path):
    """Замечание скептика 2: --must-not-success ловит точку, которая стала success только по v3.3 (главный риск — заведомо
    плохая точка проходит по полке), а шаблон без совпадений (опечатка в метке, колесе или точке) — не пройденная
    проверка (must_not_success_matched false, must_not_success_unmatched), а не пустой успех. Совпавшие точки — в выводе."""
    import reverdict_v33 as RV
    root, out = _rv_root(tmp_path), tmp_path / "rv.json"

    def run(*specs):
        rc = RV.main(["--in", f"fx={root}", "--out", str(out), "--must-not-success", *specs])
        return rc, json.load(open(out, encoding="utf-8"))
    rc, d = run("fx:w1/p110", "fx:w1/p12*")                            # заведомо плохие: не success, шаблоны совпали
    assert rc == 0 and d["passed"] and d["checks"]["must_not_success_matched"] is True, d["checks"]
    assert d["must_not_success_unmatched"] == [] and d["must_not_success_violated"] == []
    assert d["must_not_success_matched"] == {                          # уровня сетки в записях и пути нет — mesh None
        "fx:w1/p110": [{"point": "fx:w1/p110", "mesh": None, "v32": "established", "v33": "established",
                        "error": False}],
        "fx:w1/p12*": [{"point": "fx:w1/p120", "mesh": None, "v32": "reached_base", "v33": "reached_base",
                        "error": False}]}
    p110 = d["runs"]["fx"]["wheels"]["w1"]["p110"]
    assert p110["plateau_v33"]["failed"] == ["P1_drop_from_zero"]       # числа P1 — в выводе перевердикта
    assert p110["values"]["drop_from_zero_plateau"] < 3.0 <= p110["values"]["drop_from_zero"]
    assert p110["values"]["rho_max_plateau"] == pytest.approx(-6.0, abs=1e-6) and p110["values"]["rho_range_plateau"] > 1.9
    rc, d = run("fx:w1/p080")                                           # success только по v3.3 — нарушение
    assert rc == 3 and not d["passed"] and d["checks"]["must_not_success_ok"] is False
    assert d["checks"]["must_not_success_matched"] is True
    assert len(d["must_not_success_violated"]) == 1
    assert "v3.2 established, v3.3 success" in d["must_not_success_violated"][0]
    for typo in ("fx:w1/p12O", "fx:w_fx/p120", "zz:w1/p120"):           # опечатка в точке, колесе, метке прогона
        rc, d = run("fx:w1/p120", typo)
        assert rc == 3 and not d["passed"], typo
        assert d["checks"]["must_not_success_ok"] is True and d["checks"]["must_not_success_matched"] is False
        assert d["must_not_success_unmatched"] == [typo] and d["must_not_success_matched"][typo] == []
        assert [h["point"] for h in d["must_not_success_matched"]["fx:w1/p120"]] == ["fx:w1/p120"]
    rc, d = run()                                                       # без шаблонов — проверять нечего
    assert rc == 0 and d["checks"]["must_not_success_matched"] is True and d["must_not_success_matched"] == {}
