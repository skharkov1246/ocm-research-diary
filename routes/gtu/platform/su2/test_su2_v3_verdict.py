"""Тесты вердикта SU2 v3 (su2_v3_verdict.py), критериев v3.1 и v3.2 (criteria_v3.py) и линии частоты уровня 3
(l3_line.py) без SU2 и без AWS. Истории, точки линии и строки сводки в тестах придуманы (FIXTURE): по формату — как у SU2 v8.6.0
и factorial_su2, числа не из расчётов. Проверки на настоящих данных — по сводке прогона 7edd и файлу вердикта."""
import csv
import json
import math
import os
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
