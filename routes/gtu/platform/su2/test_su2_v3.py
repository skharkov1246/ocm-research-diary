"""Тесты стратегии SU2 v3 (criteria_v3.py, правки sweep_ramp.py, factorial_su2.py и run_case.py, make_jobs_su2_v3.py)
без SU2 и без AWS. Все истории, рестарты, сетки и записи расчётов придуманы (FIXTURE): по формату похожи на файлы
SU2 v8.6.0, но числа не взяты из расчётов. Главные проверки стратегии: история как у сошедшегося эталона (невязка
падает, расход и π/η установились) — success; плато — не success."""
import csv
import json
import math
import os
import struct
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "aws"))
sys.dont_write_bytecode = True

import criteria_v3 as C3  # noqa: E402
import run_case as RC  # noqa: E402
import sweep_ramp as SW  # noqa: E402

np = pytest.importorskip("numpy")
import factorial_su2 as FS  # noqa: E402
import make_jobs_su2_v3 as MJ  # noqa: E402


# ----------------------------------------------------------------------------------------------- ряды FIXTURE
def series_converging(n=4000, rho0=-3.0, orders=6.0, tau=700.0, m=0.12, pr=4.2, eta=0.80, imb=0.001):
    """FIXTURE «как у Jones»: rms[Rho] спадает экспонентой на orders порядков, расход и π/η установились с
    затухающими колебаниями (к последним 1000 строкам размах ~1e-4 доли)."""
    rho = [rho0 - orders * (1 - math.exp(-i / tau)) for i in range(n)]
    osc = [0.05 * math.exp(-i / 300.0) * math.sin(i / 20.0) for i in range(n)]
    m_in = [m * (1 + o) for o in osc]
    m_out = [-x * (1 - imb) for x in m_in]
    prs = [pr * (1 + 0.2 * o) for o in osc]
    etas = [eta + 0.2 * o for o in osc]
    return {"rho": rho, "m_in": m_in, "m_out": m_out, "pr": prs, "eta": etas}


def series_plateau(n=4000, base_start=1500, oscillating=False):
    """FIXTURE плато: невязка от нулевой строки упала на 4,5 порядка, но к началу base уже стоит (−4 -> −4,5),
    дальше — полка. oscillating — предельный цикл: расход и η колеблются, не затухая."""
    rho = [(-4.0 * i / base_start) if i < base_start else -4.0 - 0.5 * (1 - math.exp(-(i - base_start) / 200.0))
           for i in range(n)]
    amp = 0.01 if oscillating else 0.0
    m_in = [0.12 * (1 + amp * math.sin(i / 15.0)) for i in range(n)]
    m_out = [-0.12 * 0.999 for _ in range(n)]
    pr = [4.2 for _ in range(n)]
    eta = [0.80 + amp * math.sin(i / 15.0) for i in range(n)]
    return {"rho": rho, "m_in": m_in, "m_out": m_out, "pr": pr, "eta": eta}


def test_jones_like_history_is_success():
    s = series_converging()
    e = C3.evaluate_series(s, 300, {"ok": True}, {"ok": True})
    assert e["verdict"] == "success", e["criteria"]
    assert all(e["criteria"].values())
    assert 3.0 <= e["drops"]["drop_from_base_start"] < 4.0 and not e["converged_skill"]
    assert e["values"]["rms_rho_slope_per_100_iter"] <= 0.0
    assert e["values"]["imbalance_mean"] == pytest.approx(0.001, rel=1e-6)
    e2 = C3.evaluate_series(s, 100, {"ok": True}, {"ok": True})          # от начала base > 4 порядков
    assert e2["verdict"] == "success" and e2["converged_skill"]


def test_plateau_is_not_success():
    s = series_plateau()
    e = C3.evaluate_series(s, 1500, {"ok": True}, {"ok": True})
    # от нулевой строки — 4,5 порядка (v2 засчитала бы), от начала base — 0,5: established, не success (D5)
    assert e["drops"]["drop_from_zero"] == pytest.approx(4.5, abs=1e-3)
    assert e["drops"]["drop_from_base_start"] < 1.0
    assert e["verdict"] == "established" and not e["criteria"]["residual_drop_ge_3"]
    e_osc = C3.evaluate_series(series_plateau(oscillating=True), 1500, {"ok": True}, {"ok": True})
    assert e_osc["verdict"] == "reached_base"
    assert not e_osc["criteria"]["eta_stable"] and not e_osc["criteria"]["inflow_stable"]


def test_growth_backflow_nan_and_short_base():
    s = series_converging()
    grow = dict(s, rho=s["rho"][:3000] + [s["rho"][2999] + 0.002 * k for k in range(1000)])
    assert C3.evaluate_series(grow, 300, None, None)["criteria"]["residual_not_growing"] is False
    assert C3.evaluate_series(grow, 300, None, None)["verdict"] == "reached_base"
    back = dict(s, m_out=[abs(x) for x in s["m_out"]])
    eb = C3.evaluate_series(back, 300, None, None)
    assert not eb["values"]["sign_ok_window"] and not eb["criteria"]["imbalance_le_0p5pct"]
    nan = dict(s, rho=s["rho"][:-1] + [float("nan")])
    assert C3.evaluate_series(nan, 300, None, None)["verdict"] == "diverged"
    assert C3.evaluate_series(s, None, None, None)["verdict"] == "not_base"
    short = {k: v[:1200] for k, v in s.items()}       # база 900 строк < окна 1000: стабильность не доказана
    es = C3.evaluate_series(short, 300, None, None)
    assert es["verdict"] == "reached_base" and not es["criteria"]["eta_stable"]
    eta_bad = dict(s, eta=[0.80 + 0.002 * math.sin(i / 9.0) for i in range(4000)])
    ee = C3.evaluate_series(eta_bad, 300, None, None)
    assert not ee["criteria"]["eta_stable"] and ee["verdict"] == "reached_base"
    # непроверенные поле и π/η не валят вердикт, но перечислены
    assert set(C3.evaluate_series(s, 300, None, None)["unchecked"]) == {"field_physical", "pr_eta_physical"}


def test_residual_drops_three_references():
    d = C3.residual_drops([float("nan"), -2.0, -1.0, -3.0, -5.0, -6.5], 3)
    assert d["rho_zero"] == -2.0 and d["rho_max"] == -1.0 and d["row_of_max"] == 2
    assert d["drop_from_zero"] == 4.5 and d["drop_from_max"] == 5.5 and d["drop_from_base_start"] == 3.5


# ----------------------------------------------------------------------------------------------- эталон (шаг 0.5)
def etalon_files(n_iter=6000, every=10, converged=True):
    """FIXTURE экран и история эталона в формате Jones (APU_turbocharger): строки экрана после «Begin Solver»
    |iter|avg0|avg1|rms[Rho][0]|rms[RhoE][0]|rms[Rho][1]|; история TURBO_PERF — оба расхода положительны."""
    lines = ["FIXTURE", "------------------------------ Begin Solver -----------------------------"]
    for it in range(0, n_iter, every):
        if converged:
            r0, r1 = -3.0 - 6.0 * (1 - math.exp(-it / 900.0)), -2.5 - 6.0 * (1 - math.exp(-it / 900.0))
        else:
            r0, r1 = -3.0 - min(it, 800) / 400.0, -2.5 - min(it, 800) / 400.0
        lines.append(f"|{it:>12d}|{-4.0:>12.5f}|{-4.1:>12.5f}|{r0:>12.6f}|{r0 + 1:>12.6f}|{r1:>12.6f}|")
    rows = [["Outer_Iter", "MassFlowIn_1[1]", "MassFlowOut_2[1]", "PRTS[1]", "TotStaticEff[1]"]]
    for it in range(n_iter):
        o = 0.05 * math.exp(-it / 300.0) * math.sin(it / 20.0)
        if not converged:
            o = 0.01 * math.sin(it / 15.0)
        m = 0.30 * (1 + o)
        rows.append([it, m, m * 0.999, 3.1 * (1 + 0.2 * o), 82.0 + 20.0 * o])
    buf = []
    w = csv.writer(_Lines(buf), quoting=csv.QUOTE_NONNUMERIC)
    for r in rows:
        w.writerow(r)
    return "\n".join(lines) + "\n", "".join(buf)


class _Lines:
    def __init__(self, buf):
        self.buf = buf

    def write(self, s):
        self.buf.append(s)


def test_etalon_converged_is_success_with_turbo_perf_signs():
    log, hist = etalon_files()
    e = C3.evaluate_etalon(log, hist, "jones", 500)
    assert e["screen_rows"] == 600 and e["screen_step_iter"] == 10.0 and e["history_rows"] == 6000
    assert e["v3"]["verdict"] == "success", e["v3"]["criteria"]
    assert e["v3"]["values"]["sign_ok_window"]                 # MassFlowOut_2 со знаком минус (m_out_sign)
    assert e["v3"]["values"]["eta_last"] == pytest.approx(0.82, abs=1e-3)
    assert e["v2"]["verdict"] == "success"
    log2, hist2 = etalon_files(converged=False)
    e2 = C3.evaluate_etalon(log2, hist2, "jones", 500)
    assert e2["v3"]["verdict"] != "success" and e2["v2"]["verdict"] != "success"
    assert C3.ETALON_COLS["jones"]["m_out_sign"] == -1.0
    assert "error" in C3.evaluate_etalon("нет строк", hist, "jones", 500)


def test_etalon_cli_reads_gz(tmp_path):
    import gzip
    log, hist = etalon_files()
    lp, hp, op = tmp_path / "su2.log.gz", tmp_path / "history.csv", tmp_path / "e.json"
    with gzip.open(lp, "wt", encoding="utf-8") as f:
        f.write(log)
    hp.write_text(hist, encoding="utf-8")
    assert C3.main(["etalon", "--log", str(lp), "--hist", str(hp), "--out", str(op)]) == 0
    assert json.loads(op.read_text(encoding="utf-8"))["v3"]["verdict"] == "success"


# ----------------------------------------------------------------------------------------------- единицы наклона
def test_slope_units_rows_per_iter():
    """Замечание Codex P2 (PR #62): slope_per_100 — порядков на 100 строк; на 100 итераций — умножить на строк/итерацию.
    FIXTURE: log10 rms[Rho] падает линейно с известной скоростью; ряд каждой итерации (rows_per_iter = 1) и каждой
    10-й (0,1, как экран эталона) дают один и тот же наклон на 100 итераций и один и тот же флаг роста невязки."""
    n, b0 = 3000, 500
    for rate, grows in ((-0.3, False), (0.004, False), (0.008, True)):      # порядков на 100 итераций; порог +0,005
        rho = [-3.0 + rate / 100.0 * i for i in range(n)]
        e1 = C3.evaluate_series({"rho": rho}, b0, None, None)
        e10 = C3.evaluate_series({"rho": rho[::10]}, b0 // 10, None, None, rows_per_iter=0.1)
        for e in (e1, e10):
            assert e["values"]["rms_rho_slope_per_100_iter"] == pytest.approx(rate, rel=1e-9, abs=1e-12), rate
            assert e["criteria"]["residual_not_growing"] is (not grows), rate
            assert e["values"]["base_iters"] == n - b0


def etalon_linear_log(rates, n_iter=6000, every=10):
    """FIXTURE экран эталона Jones: rms[Rho] зон (столбцы 2 и 4 criteria_v3.ETALON_COLS) меняется линейно с заданной
    скоростью rates = (зона 2, зона 4), порядков на 100 итераций; строка экрана — раз в every итераций."""
    lines = ["FIXTURE", "------------------------------ Begin Solver -----------------------------"]
    for it in range(0, n_iter, every):
        r0, r1 = -9.0 + rates[0] / 100.0 * it, -8.5 + rates[1] / 100.0 * it
        lines.append(f"|{it:>12d}|{-4.0:>12.5f}|{-4.1:>12.5f}|{r0:>12.6f}|{r0 + 1:>12.6f}|{r1:>12.6f}|")
    return "\n".join(lines) + "\n"


def test_etalon_slope_per_100_iter_screen_every_10():
    """Наклон невязки эталона (v3: за 1000 итераций по зонам; v2 slope_200: за 200 итераций) по экрану раз в 10 итераций
    равен истинному наклону на 100 итераций и совпадает с экраном каждой итерации. До исправления экран раз в 10 итераций
    давал наклон в 100 раз больше: +0,004 становилось +0,4 и проваливало оба порога (v3 +0,005, v2 +0,05)."""
    rates = (-0.3, 0.004)
    _, hist = etalon_files()
    for every in (10, 1):
        e = C3.evaluate_etalon(etalon_linear_log(rates, every=every), hist, "jones", 500)
        assert e["screen_step_iter"] == float(every)
        for j, rate in zip(("2", "4"), rates):
            assert e["v3"]["per_zone_residual"][j]["slope_per_100_iter"] == pytest.approx(rate, abs=1e-5), (every, j)
            assert e["v2"]["values"]["slope_200"][j] == pytest.approx(rate, abs=1e-4), (every, j)
        assert e["v3"]["criteria"]["residual_not_growing"] is True, every
        assert e["v2"]["criteria"]["slope_le_0p05"] is True, every


def test_revise_v2_row_estimates():
    ok = {"label": "c09_kv3_r1", "verdict": "established",
          "values": {"imbalance_mean": 0.004, "field_bad_frac": 0.0, "rho_drop_orders": 2.1}}
    r = C3.revise_v2_row(ok)
    assert r["v3_estimate"] == "established_or_lower" and r["needs_from_s3"]
    assert "не граница" in r["estimate_kind"] and "v3_upper_bound" not in r
    assert C3.revise_v2_row(dict(ok, verdict="diverged"))["v3_estimate"] == "diverged"
    assert C3.revise_v2_row(dict(ok, verdict="stuck"))["v3_estimate"] == "not_base"
    bad = dict(ok, values=dict(ok["values"], imbalance_mean=0.02))
    assert C3.revise_v2_row(bad)["v3_estimate"] == "reached_base"


# ----------------------------------------------------------------------------------------------- sweep_ramp
COLS = ["Inner_Iter", "rms[Rho]", "Avg_Massflow(inlet)", "Avg_Massflow(outlet)", "Avg_TotalPress(inlet)",
        "Avg_TotalPress(outlet)", "Avg_TotalTemp(inlet)", "Avg_TotalTemp(outlet)", "PRTT", "TotTotEff", "Avg CFL"]
CTX = {"est": 300000.0, "fs_p": 90750.0, "pr_1d": 4.3, "omega_nom": 1500.0, "deadline": 1e12, "work": "/nonexistent",
       "m_pass_1d": 1.2}


def write_history(path, n, backflow=False, rho0=-4.0, rho1=-7.5, pr=3.2, tr=1.55):
    """FIXTURE история шага: rms[Rho] линейно rho0 -> rho1, расход 1,0 с дисбалансом 0,2 %."""
    eta = (pr ** (0.4 / 1.4) - 1) / (tr - 1)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow([f'"{c}"' for c in COLS])
        for i in range(n):
            mo = 0.998 if backflow else -0.998
            w.writerow([i, rho0 + (rho1 - rho0) * i / max(n - 1, 1), 1.0, mo, 101325.0, 101325.0 * pr, 288.15,
                        288.15 * tr, pr, 100 * eta, 12.0])


class FakeRunner:
    def __init__(self, tmp, backflow_steps=()):
        self.tmp, self.back, self.calls = tmp, set(backflow_steps), []

    def __call__(self, st, state, chunk):
        self.calls.append((st["name"], chunk))
        d = os.path.join(self.tmp, st["_dir"])
        os.makedirs(d, exist_ok=True)
        hp = os.path.join(d, f"history_{st['_dir']}.csv")
        n = int(st["iter"]) if chunk == 0 else int(st["hold"]["iter"])
        write_history(hp, n, backflow=st["name"] in self.back)
        return {"status": "finished", "seconds": 1.0, "histories": [hp], "restart": os.path.join(d, "restart.dat"),
                "log": {}}


def strat_v3(stop="nan_or_cap"):
    return {"id": "t_fixture", "title": "FIXTURE", "transforms": ["hist"], "set": {}, "stop": stop,
            "steps": [{"name": "a_spin", "frac": 1.0, "load": 0.6, "iter": 300, "ramp": 100, "gate": "intermediate",
                       "hold": {"iter": 200, "max": 2}},
                      {"name": "base", "frac": 1.0, "load": 0.75, "iter": 1200, "pramp": 150, "gate": "final3",
                       "to_cap": True, "full_output": True, "hold": {"iter": 400, "max": 0}}]}


def test_nan_or_cap_forces_advance_and_records_verdict(tmp_path):
    fr = FakeRunner(str(tmp_path), backflow_steps=("a_spin",))
    s = SW.run_strategy(strat_v3(), dict(CTX), runner=fr)
    assert fr.calls == [("a_spin", 0), ("a_spin", 1), ("a_spin", 2), ("base", 0)]
    # база v3 — без удержаний: после одного запуска до потолка вердикт по гейту final3 (только запись)
    assert [r["decision"] for r in s["steps"]] == ["hold", "hold", "advance_forced", "hold_exhausted"]
    assert s["verdict"] == "success" and s["stop_policy"] == "nan_or_cap"
    assert len(s["forced_advances"]) == 1 and s["forced_advances"][0]["step"] == "a_spin"
    assert s["rho_base_first"] == pytest.approx(-4.0)
    assert s["criteria"]["drops"]["drop_from_base_first"] == pytest.approx(3.5)
    # тот же сценарий по правилам v2 (останов по гейту) — stuck на разгоне
    fr2 = FakeRunner(str(tmp_path / "v2"), backflow_steps=("a_spin",))
    s2 = SW.run_strategy(strat_v3(stop="gate"), dict(CTX), runner=fr2)
    assert s2["verdict"] == "stuck" and s2["verdict_step"] == "a_spin"


def test_validate_strategy_v3_rules():
    SW.validate_strategy(strat_v3())
    bad = strat_v3()
    bad["steps"][0]["to_cap"] = True
    with pytest.raises(SystemExit):
        SW.validate_strategy(bad)
    with pytest.raises(SystemExit):
        SW.validate_strategy(dict(strat_v3(), stop="never"))
    short = strat_v3()
    short["steps"][1]["iter"] = 900               # окно final3 — 1000 итераций
    with pytest.raises(SystemExit):
        SW.validate_strategy(short)


def test_gate_check_final3_drops_from_base_start():
    m = {"rows": 1500, "sign_ok": True, "imbalance_mean": 0.002, "m_in_change": 2e-4, "rms_rho_slope_per_100": -0.01,
         "rms_rho_last": -8.5, "PR_tt": 3.2, "TR_tt": 1.5, "eta_tt": 0.8, "eta_range": 5e-4, "PR_change": 2e-4,
         "eta_change": 2e-4}
    g = SW.gate_check(m, "final3", -2.0, 4.3, {"zero": -2.0, "max": -1.0, "base_first": -5.0})
    assert g["success"] and g["drops"] == {"drop_from_zero": 6.5, "drop_from_max": 7.5, "drop_from_base_first": 3.5}
    g2 = SW.gate_check(m, "final3", -2.0, 4.3, {"zero": -2.0, "max": -1.0, "base_first": -6.0})
    assert g2["established"] and not g2["success"] and g2["rho_drop_orders"] == 2.5
    assert SW.gate_check(m, "final", -2.0, 4.3)["success"]        # v2: от нулевой строки — 6,5 порядка
    g3 = SW.gate_check(dict(m, eta_range=3e-3), "final3", -2.0, 4.3, {"base_first": -5.0})
    assert not g3["pass"] and any("η" in r for r in g3["reasons"])


def test_step_argv_full_output_and_n2_ramp(tmp_path):
    st = dict(strat_v3()["steps"][1])
    ctx = dict(CTX, case="core130", level="coarse", geom_out="/g", np=8, mpi_args="--oversubscribe", shroud="slip",
               vaneless="slip", work=str(tmp_path))
    j = " ".join(SW.step_argv(ctx, strat_v3(), st, "plan.json", 2.0e5, 600, "/o", {}))
    assert f"--set VOLUME_OUTPUT={SW.FULL_VOLUME_OUTPUT}" in j and "--set RESTART_COMPACT=NO" in j
    j0 = " ".join(SW.step_argv(ctx, strat_v3(), dict(strat_v3()["steps"][0]), "plan.json", 2.0e5, 600, "/o", {}))
    assert "VOLUME_OUTPUT" not in j0 and "RESTART_COMPACT" not in j0
    steps = SW.n2_ramp_steps("n2_", 1.0, 1000, 5, 0.75)
    assert [s["frac"] for s in steps] == [0.2, 0.4, 0.6, 0.8, 1.0]
    assert all(s["ramp"] == s["pramp"] == 200 and s["iter"] == 210 and s["gate"] == "none" for s in steps)
    p = [SW.throttle_p(s["frac"], s["load"], 3e5, 9e4) for s in steps]
    assert all(b > a for a, b in zip(p, p[1:]))
    with pytest.raises(SystemExit):
        SW.n2_ramp_steps("x", 1.0, 5, 5, 0.75)


def test_check_cfl_adapt_param():
    assert RC.check_cfl_adapt_param("0.1, 1.2, 5.0, 30.0") == [0.1, 1.2, 5.0, 30.0]
    assert RC.check_cfl_adapt_param("(0.5, 1.05, 0.5, 5.0, 0.1)")[4] == 0.1
    for bad in ("1.2, 0.1, 5, 30", "0.1, 1.2, 30, 5", "0.1, 1.2, 5, 30, 2.0", "0.1, 1.2, 5", "a, b, c, d"):
        with pytest.raises(SystemExit):
            RC.check_cfl_adapt_param(bad)
    assert RC.NUMERICS["SPANWISE_KIND"] == "EQUISPACED" and RC.NUMERICS["RESTART_COMPACT"] == "YES"


def test_su2_case_explicit_defaults_and_one_section_guard():
    import su2_case as S
    c = dict(name="x", iter=1, omega=1.0, p_out=1.0, T01=288.15, p01=101325.0, angle=30.0, per_master="periodic_1",
             per_slave="periodic_2", shroud="slip", vaneless="slip", mesh="m.su2")
    kv = dict(S.build_config(c))
    assert kv["GILES_EXTRA_RELAXFACTOR"] == "(0.1, 0.1)" and kv["WRT_RESTART_COMPACT"] == "YES"
    assert kv["SPANWISE_KIND"] == "EQUISPACED" and kv["VOLUME_OUTPUT"] == "(COORDINATES, SOLUTION, PRIMITIVE)"
    kv2 = dict(S.build_config(dict(c, numerics={"giles_extra": "0.3, 0.1", "restart_compact": "no",
                                                "volume_output": SW.FULL_VOLUME_OUTPUT, "nspan": 5})))
    assert kv2["GILES_EXTRA_RELAXFACTOR"] == "(0.3, 0.1)" and kv2["WRT_RESTART_COMPACT"] == "NO"
    assert kv2["NUM_SPANWISE_SECTIONS"] == "5" and "RESIDUAL" in kv2["VOLUME_OUTPUT"]
    with pytest.raises(ValueError):
        S.build_config(dict(c, numerics={"nspan": 1}))


# ----------------------------------------------------------------------------------------------- factorial: стратегии
def test_every_v3_combo_and_variant_builds():
    combos = MJ.build_combos()
    s1 = MJ.step1_combos()
    s3 = MJ.step3_combos("c01", combos)
    design = {"version": 3, "run": {"iter_cap": 15000}, "combos": dict(combos, **s1, **s3)}
    mj = {"d1": {"C1": 150.0, "T1": 300.0, "PR": 4.0}}
    seen = set()
    for c in design["combos"]:
        st = FS.build_combo_strategy(design, c, mj)
        last = st["steps"][-1]
        if st["builder"] in ("v3", "jones"):
            assert st["stop"] == "nan_or_cap" and last["to_cap"] and last["full_output"] and last["gate"] == "final3"
            assert last["hold"]["max"] == 0
            assert all(s["hold"]["max"] <= 10 for s in st["steps"])
            assert st["set"]["SPANWISE_KIND"] == "EQUISPACED" and int(st["set"]["NSPAN"]) >= 2
        else:
            assert c == "v2c40" and last["gate"] == "final" and last["hold"] == {"iter": 400, "max": 40}
        key = json.dumps([st["steps"], st["set"], st.get("turb"), st.get("transforms"), st.get("shroud")],
                         sort_keys=True)
        if c == "s3_c01_mesh_y1":       # отличается только сеткой пакета (bl_y1), стратегия — как у c01
            assert key == json.dumps([FS.build_combo_strategy(design, "c01", mj)[k] for k in ("steps", "set", "turb")]
                                     + [["hist"], None], sort_keys=True)
            continue
        seen.add(key)
    assert len(seen) == len(design["combos"]) - 1        # остальные сочетания различны
    j = FS.build_combo_strategy(design, "s1_jones", mj)
    assert j["set"]["RELAX_OUT"] == "1.0" and all(s["frac"] <= 0.5 for s in j["steps"])
    assert not j["steps"][-1]["muscl"]
    assert sorted(s3) == ["s3_c01_mesh_y1", "s3_c01_shroud_rot"]
    assert FS.build_combo_strategy(design, "s3_c01_shroud_rot", mj)["shroud"] == "rotating"
    # OUTLIER_MITIGATION_PARAM (D26) — у v3 и шага 1, у контроля v2c40 — нет (D14)
    assert FS.V3_OUTLIER_LINE in FS.build_combo_strategy(design, "c01", mj)["extra"]
    assert FS.V3_OUTLIER_LINE in FS.build_combo_strategy(design, "s1_jones", mj)["extra"]
    assert FS.V3_OUTLIER_LINE not in json.dumps(FS.build_combo_strategy(design, "v2c40", mj))
    with pytest.raises(SystemExit):
        MJ.step3_combos("v2c40", combos)


def test_step3_unsupported_and_muscl_on_variants():
    combos = MJ.build_combos()
    mj = {"d1": {"C1": 150.0, "T1": 300.0, "PR": 4.0}}
    lv = dict(combos["c01"]["levels"], _id="c01")
    for v in FS.STEP3_UNSUPPORTED:          # вход Riemann и неподвижная покрышка не строятся (D13, D27)
        with pytest.raises(SystemExit):
            FS.build_strategy_v3(lv, mj, {}, v)
    with pytest.raises(SystemExit):         # muscl_on — только у сочетания первого порядка
        FS.build_strategy_v3(lv, mj, {}, "muscl_on")
    first = [c for c in sorted(combos) if combos[c]["levels"].get("limiter") == "nomuscl"
             and combos[c]["builder"] == "v3"][0]
    s3 = MJ.step3_combos(first, combos)
    assert list(s3) == [f"s3_{first}_muscl_on"]             # D35: победитель nomuscl — только с muscl_on
    st = FS.build_combo_strategy({"version": 3, "run": {}, "combos": s3}, f"s3_{first}_muscl_on", mj)
    base = st["steps"][-1]
    assert base["name"] == "base" and base["muscl"] and base["muscl_ramp"] == 1000
    assert not any(s.get("muscl") for s in st["steps"][:-1])
    with pytest.raises(SystemExit):
        MJ.step3_combos("нет_такого", combos)


def test_make_runner_to_cap_runs_rest_of_cap_in_one_launch(tmp_path, monkeypatch):
    seen = []
    monkeypatch.setattr(SW, "run_step_subprocess", lambda ctx, argv, out: seen.append(argv) or
                        {"status": "finished", "histories": []})
    st = {"name": "base", "_dir": "05_base", "frac": 1.0, "iter": 1200, "pramp": 300, "to_cap": True, "_p_out": 2e5,
          "hold": {"iter": 400, "max": 0}}
    ctx = dict(CTX, work=str(tmp_path), case="core130", level="coarse", geom_out="/g", np=2, mpi_args="",
               shroud="slip", vaneless="slip")
    info = {}
    run = FS.make_runner({"steps": [st]}, ctx, {"d1": {}}, 15000, info)
    info["iters_run"] = 2300
    run(st, {}, 0)
    plan = json.load(open(tmp_path / "_plans" / "05_base.json", encoding="utf-8"))
    assert plan[0]["iter"] == 12700 and info["to_cap_iter"] == 12700
    info["iters_run"] = 14990                            # остаток меньше рампы: не короче рампы + 10
    run(dict(st, _dir="06_base"), {}, 0)
    assert json.load(open(tmp_path / "_plans" / "06_base.json", encoding="utf-8"))[0]["iter"] == 310
    run2 = FS.make_runner({"steps": [st]}, dict(ctx, mini_iter=3), {"d1": {}}, 15000, {})
    run2(dict(st, _dir="07_base", iter=3), {}, 0)
    assert json.load(open(tmp_path / "_plans" / "07_base.json", encoding="utf-8"))[0]["iter"] == 3


# ----------------------------------------------------------------------------------------------- factorial: поле
def write_restart(path, names, data):
    with open(path, "wb") as f:
        f.write(struct.pack("<5i", 535532, len(names), data.shape[0], 8, 0))
        for nm in names:
            f.write(nm.encode() + b"\0" * (33 - len(nm)))
        f.write(np.ascontiguousarray(data, dtype="<f8").tobytes())
        f.write(struct.pack("<2i", 7, 9))       # FIXTURE хвост


def tiny_case(tmp_path, n=40):
    """FIXTURE: n точек на оси r, маркеры hub (0–4), blade (5–9), shroud (35–39), inlet, outlet; узел 20 холодный."""
    xyz = np.zeros((n, 3))
    xyz[:, 0] = np.linspace(0.01, 0.10, n)
    xyz[:, 2] = np.linspace(0.0, 0.05, n)
    rho, T = 1.2, 300.0
    e = rho * FS.R_GAS * T / (FS.GAMMA - 1)
    names = ["x", "y", "z", "Density", "Momentum_x", "Momentum_y", "Momentum_z", "Energy", "Turb_Kin_Energy", "Omega",
             "Grid_Velocity_x", "Grid_Velocity_y", "Grid_Velocity_z",
             "Pressure", "Temperature", "Y_Plus", "Residual_Density", "Limiter_Density"]
    d = np.zeros((n, len(names)))
    d[:, :3] = xyz
    d[:, 3], d[:, 7], d[:, 8], d[:, 9] = rho, e, 0.5, 900.0
    d[20, 7] = e * 0.01                       # 3 К
    d[:, 10], d[:, 11] = -xyz[:, 1], xyz[:, 0]   # скорость сетки (ω = 1 рад/с)
    d[:, 15] = np.arange(n, dtype=float)      # Y_Plus = номер узла
    d[:, 16] = 1e-6
    d[0, 16] = 1.0                            # верхний 1 % невязки — узел 0 (втулка)
    rp = tmp_path / "restart_full.dat"
    write_restart(rp, names, d)
    mesh = tmp_path / "tiny.su2"
    tri = lambda ids: "\n".join(f"5 {a} {a + 1} {a + 2}" for a in ids[:-2])   # noqa: E731
    mk = {"hub": list(range(0, 5)), "blade": list(range(5, 10)), "shroud": list(range(35, 40)),
          "inlet": list(range(10, 13)), "outlet": list(range(30, 33))}
    body = ["NDIME= 3", "NELEM= 1", "10 0 1 2 3 0", f"NPOIN= {n}"] + [f"{x} {y} {z} {i}" for i, (x, y, z) in
                                                                    enumerate(xyz)]
    body.append(f"NMARK= {len(mk)}")
    for tag, ids in mk.items():
        body += [f"MARKER_TAG= {tag}", f"MARKER_ELEMS= {len(ids) - 2}", tri(ids)]
    mesh.write_text("\n".join(body) + "\n", encoding="utf-8")
    return rp, mesh, names, d


def test_field_aggregates_and_compaction(tmp_path):
    pytest.importorskip("scipy")
    rp, mesh, names, d = tiny_case(tmp_path)
    mk = FS.mesh_marker_nodes(str(mesh))
    assert mk["npoin"] == 40 and list(mk["markers"]["blade"]) == [5, 6, 7, 8, 9]
    agg = FS.field_aggregates(str(rp), str(mesh), {"T01": 300.0, "r2": 0.10})
    assert agg["points"] == 40 and agg["fields"] == len(names)
    assert agg["bad"]["count"] == 1 and sum(agg["bad"]["r_over_r2_hist_bad"]) == 1
    assert sum(agg["bad"]["nearest_wall_bad"].values()) == 1
    assert agg["y_plus"]["blade"]["50"] == pytest.approx(7.0) and agg["y_plus"]["hub"]["1"] < 1.0
    top = agg["res_density_top1pct"]
    assert top["n_top"] == 1 and top["share_of_top"]["wall_hub"] == 1.0
    assert sum(top["share_of_all"].values()) == pytest.approx(1.0)
    c = FS.compact_restart(str(rp))
    assert c["compacted"] and c["fields_from"] == 18 and c["fields"] == 13 and c["bytes"] < c["bytes_from"]
    r = FS.read_restart(str(rp))
    assert r["names"] == ["x", "y", "z", "Density", "Momentum_x", "Momentum_y", "Momentum_z", "Energy",
                          "Turb_Kin_Energy", "Omega", "Grid_Velocity_x", "Grid_Velocity_y", "Grid_Velocity_z"]
    assert np.array_equal(r["data"], d[:, :13]) and r["tail"] == struct.pack("<2i", 7, 9)
    assert FS.compact_restart(str(rp))["compacted"] is False          # повторно — без изменений
    other = tmp_path / "other.su2"                                       # сетка не от этого рестарта
    other.write_text(mesh.read_text(encoding="utf-8").replace("NPOIN= 40", "NPOIN= 39"), encoding="utf-8")
    assert "error" in FS.field_aggregates(str(rp), str(other), {"T01": 300.0, "r2": 0.10})


def test_env_info_reports_itype(monkeypatch):
    monkeypatch.setenv("GTU_ITYPE", "c7a.16xlarge")
    e = FS.env_info()
    assert e["itype"] == "c7a.16xlarge" and e["nproc"] == os.cpu_count()
    assert set(e) == {"su2_cfd", "su2_cfd_md5", "itype", "cpu_model", "openblas_core", "nproc"}


# ----------------------------------------------------------------------------------------------- factorial: сводка v3
def rec3(combo, wheel, rep, digest, itype, verdict="success", pr=3.2, eta=0.80, levels=None, builder="v3"):
    lv = levels or {k: FS.FACTORS_V3[i]["levels"][0]["id"] for i, k in enumerate(FS.FACTOR_KEYS_V3)}
    c3 = {"verdict": verdict, "converged_skill": False, "criteria": {"no_nan": verdict != "diverged"},
          "values": {"pr_last": pr, "eta_last": eta, "imbalance_mean": 0.002, "rms_rho_slope_per_100_iter": -0.01},
          "drops": {"drop_from_base_start": 3.4 if verdict == "success" else 1.0}}
    tc = {"all_but_repeat": verdict == "success", "values": {"rho_drop_orders": 5.0, "imbalance_mean": 0.002}}
    return {"label": FS.run_label(combo, wheel, rep), "combo": combo, "wheel": wheel, "rep": rep, "levels": lv,
            "builder": builder, "verdict": "success" if verdict == "success" else "reached_base",
            "criteria_v3": c3, "task_criteria": tc, "digest": {"combined": digest, "files": {"01/h.csv": digest}},
            "mesh": {"md5": "m"}, "env": {"itype": itype}, "iters_total": 15000}


def test_merge_v3_bitwise_and_cross_type_pairs(tmp_path):
    lv2 = {k: FS.FACTORS_V3[i]["levels"][-1]["id"] for i, k in enumerate(FS.FACTOR_KEYS_V3)}
    recs = [rec3("c01", "core130", 1, "d1", "c7a.16xlarge"), rec3("c01", "core130", 2, "d1", "c7a.16xlarge"),
            rec3("c02", "core130", 1, "d2", "c7a.16xlarge", levels=lv2),
            rec3("c02", "core130", 2, "d3", "c7i.16xlarge", levels=lv2, pr=3.2001, eta=0.8004),
            rec3("c03", "core130", 1, "d4", "c7a.16xlarge", levels=lv2),
            rec3("c03", "core130", 2, "d5", "c7a.16xlarge", levels=lv2),
            rec3("c04", "core130", 1, "d6", "c7a.16xlarge"),
            rec3("c04", "core130", 2, "d7", "c7i.16xlarge", eta=0.81)]
    paths = []
    for r in recs:
        d = tmp_path / r["label"]
        d.mkdir()
        (d / "fact_record.json").write_text(json.dumps(r), encoding="utf-8")
        paths.append(str(d / "fact_record.json"))
    res = FS.merge(paths, {"version": 3, "oa_combos": ["c01", "c02", "c03", "c04"]}, str(tmp_path))
    assert res["repeat"]["compared"] == 4 and res["repeat"]["matched"] == 2
    assert res["repeat"]["mismatched"] == [
        {"labels": ["c03_c130_r1", "c03_c130_r2"], "itypes": ["c7a.16xlarge", "c7a.16xlarge"], "kind": "bitwise",
         "np": [None, None]},
        {"labels": ["c04_c130_r1", "c04_c130_r2"], "itypes": ["c7a.16xlarge", "c7i.16xlarge"], "kind": "cross_type",
         "np": [None, None]}]
    rows = {x["label"]: x for x in res["rows"]}
    assert rows["c02_c130_r2"]["repeat_kind"] == "cross_type" and rows["c02_c130_r2"]["success"]
    assert rows["c02_c130_r1"]["repeat_first_diff"]["cross_type"]["match"]
    assert not rows["c04_c130_r1"]["success"] and rows["c01_c130_r1"]["repeat_kind"] == "bitwise"
    assert res["success_runs"] == ["c01_c130_r1", "c01_c130_r2", "c02_c130_r1", "c02_c130_r2"]
    assert res["verdicts_v3"] == {"success": 8}
    assert set(res["permutation_test"]["success"]) == set(FS.FACTOR_KEYS_V3)
    assert res["worse_than_level1"]["verdict_rank"]["turb"]["level1"] == "sst"
    eff = res["effects"]["core130"]["oa"]["factors"]["turb"]
    assert eff["levels"]["sst"]["n"]["success"] == 2 and eff["levels"]["sa"]["n"]["success"] == 2


def test_cross_type_match_rules():
    a = rec3("c01", "core130", 1, "d1", "c7a.16xlarge")
    assert FS.cross_type_match(a, rec3("c01", "core130", 2, "d2", "c7i.16xlarge", pr=3.2031))["match"]
    assert not FS.cross_type_match(a, rec3("c01", "core130", 2, "d2", "c7i.16xlarge", pr=3.21))["match"]
    assert not FS.cross_type_match(a, rec3("c01", "core130", 2, "d2", "c7i.16xlarge", verdict="established"))["match"]


def test_main_effects_counts_and_best_level():
    rows = [{"levels": {"f": "a"}, "y": 1.0}, {"levels": {"f": "a"}, "y": None}, {"levels": {"f": "b"}, "y": 0.0},
            {"levels": {"f": "b"}, "y": 0.0}]
    e = FS.main_effects(rows, ["f"], {"y": lambda r: r["y"]})["factors"]["f"]
    assert e["levels"]["a"]["n"]["y"] == 1 and e["levels"]["b"]["n"]["y"] == 2
    assert e["best_level"]["y"] == "a" and e["eta2"]["y"] == 1.0
    flat = FS.main_effects([dict(r, y=0.0) for r in rows], ["f"], {"y": lambda r: r["y"]})["factors"]["f"]
    assert flat["best_level"]["y"] is None and flat["range"]["y"] == 0.0


# ----------------------------------------------------------------------------------------------- пакет заданий
@pytest.fixture(scope="module")
def jobs_doc(tmp_path_factory):
    p = tmp_path_factory.mktemp("v3") / "plan_v3.json"
    return MJ.build(str(p)), json.load(open(p, encoding="utf-8")), str(p)


def test_l18_balanced_and_row1_is_c09():
    q = MJ.design_quality(MJ.L18)
    assert q["all_pairs_balanced"] and q["row1_all_level1"] and q["runs"] == 18
    combos = MJ.build_combos()
    v2 = json.load(open(MJ.V2_PLAN, encoding="utf-8"))["combos"]["c09"]["levels"]
    c01 = combos["c01"]["levels"]
    assert c01["turb"] == v2["turb"] and c01["limiter"] == "venkat" and c01["nspan"] == "n10"
    assert len([c for c in combos if combos[c]["source"] == "oa"]) == 18 and combos["pred"]["levels"] == MJ.PRED


def test_jobs_doc_packs_repeats_and_limits(jobs_doc):
    doc, plan, path = jobs_doc
    assert len(doc["jobs"]) == 13 and doc["jobs"][0]["name"] == "su2-v3-etalon0"
    assert doc["defaults"]["fallback_types"] == [] and all(j["fallback_types"] == [] for j in doc["jobs"])
    assert all(20 <= j["max_min"] <= 720 for j in doc["jobs"])
    assert doc["estimate"]["runs"] == {"v3": 80, "step1": 16, "step3": 0}
    rl = plan["repeat_layout"]
    assert (rl["pairs"], rl["pairs_same_part"], rl["ok"], rl["bitwise_pairs"], rl["perturbed_pairs"]) == (40, 0, True, 4,
                                                                                                         36)
    assert rl["bitwise"] == ["c01/core130", "c01/kv3_stage1", "v2c40/core130", "v2c40/kv3_stage1"]
    sha = FS.design_sha(path)
    for j in doc["jobs"][1:]:
        p = next(p for p in plan["packs"] if p["job"] == j["name"])
        assert len(p["runs"]) <= 8 and f"--pack {p['pack']} " in j["command"] and sha in j["command"]
        assert j["max_min"] * 60 > p["time_limit_s"]
        assert sum(r["np"] for r in p["runs"]) <= MJ.MAX_PROCS
        for r in p["runs"]:     # D25: повтор 1 — np 8, повтор 2 — np 7, кроме пар побитной сверки
            want = 8 if r["rep"] == 1 or (p["kind"] == "v3" and r["combo"] in MJ.BITWISE_COMBOS) else 7
            assert r["np"] == want, (p["job"], r)
        # коды 3 (сетка) и 4 (не та ветка) валят задачу, остальные — только в pack_exit.txt
        last = j["command"].split("\n")[-1]
        assert "rc=$?" in last and "[ $rc -eq 3 ] || [ $rc -eq 4 ]; then exit $rc" in last
    assert doc["estimate"]["launch"]["flags"] == "--regions eu-north-1 --retries 3"
    assert "jobs_aws_su2_etalon0.json" in doc["_comment"] and "отдельно не запускать" in doc["_comment"]
    for need in ("char_points.py", "frame3_geom.py", "gtu_explore.py", "gtu_explore_results.json", "requirements.txt"):
        assert any(r.endswith(need) for r in doc["requires_in_branch"]), need
    for need in doc["requires_in_branch"]:        # план — во временной папке теста, остальное — в репозитории
        assert need.endswith(os.path.basename(path)) or os.path.isfile(os.path.join(MJ.M.REPO, need)), need
    et = [c for c in doc["merge"]["commands"] if "criteria_v3.py etalon" in c]
    assert len(et) == 2 and all("su2-v3-etalon0/logs/scratch_jones_native_r" in c for c in et)
    assert doc["estimate"]["usd_expected"]["total"][1] < doc["estimate"]["upper_bound_usd"] < 2000
    assert plan["gated"]["step1b"]["status"].startswith("задач нет") and plan["step3_combos"] == []


def test_etalon_job_checks_testcases_sha256(jobs_doc):
    doc = jobs_doc[0]
    cmd = doc["jobs"][0]["command"].split("\n")
    i = next(k for k, ln in enumerate(cmd) if "rev-parse HEAD" in ln)
    assert "sha256sum -c --strict" in cmd[i + 1] and MJ.REL + "/testcases_v860.sha256" in cmd[i + 1]
    lines = MJ.tc_sha_lines()
    assert len(lines) == 21 and all(len(ln.split()[0]) == 64 for ln in lines)
    raw = open(MJ.TC_SHA, encoding="utf-8").read()
    assert "#" not in raw and all(ln.split("  ", 1)[1].startswith("turbomachinery/") for ln in raw.splitlines())
    for need in ("testcases_v860.sha256", "criteria_v3.py", "etalon_step0.py"):
        assert any(r.endswith(need) for r in doc["requires_in_branch"])


def test_step3_packs_gated_by_winner(tmp_path):
    nodes0 = dict(MJ.NODES)
    doc = MJ.build(str(tmp_path / "plan3.json"), step3="c07")
    plan = json.load(open(tmp_path / "plan3.json", encoding="utf-8"))
    assert MJ.NODES == nodes0                       # шаг 3 не подменяет глобальные узлы
    s3 = [p for p in plan["packs"] if p["kind"] == "step3"]
    assert {p["mesh"] for p in s3} == {"bl", "bl_y1"} and len(s3) == 4
    assert sorted(plan["step3_combos"]) == ["s3_c07_mesh_y1", "s3_c07_shroud_rot"]
    y1 = [p for p in s3 if p["mesh"] == "bl_y1"]
    assert all(p["nodes"] == 2 * MJ.NODES[p["wheel"]] for p in y1)
    assert all(j["max_min"] <= 720 for j in doc["jobs"]) and len(doc["jobs"]) == 17
    assert doc["estimate"]["runs"]["step3"] == 8 and set(plan["gated"]["step3"]["unsupported"]) == {"riemann_in",
                                                                                                   "shroud_wall"}


# ----------------------------------------------------------------------------------------------- поправки по ревью
def test_noisy_shelf_with_tiny_rise_is_success_steeper_is_not():
    """FIXTURE шумная полка: к концу rms[Rho] стоит, шум ±0,05 порядка; подъём +0,003 порядка на 100 итераций — в
    допуске (D34), +0,02 — нет."""
    s = series_converging(n=6000)
    n = len(s["rho"])

    def shelf(rise_per_iter):
        return [r + 0.05 * math.sin(i / 7.0) + (rise_per_iter * (i - (n - 1000)) if i >= n - 1000 else 0.0)
                for i, r in enumerate(s["rho"])]
    e = C3.evaluate_series(dict(s, rho=shelf(3e-5)), 300, {"ok": True}, {"ok": True})
    sl = e["values"]["rms_rho_slope_per_100_iter"]
    assert 0.0 < sl <= C3.CRIT["slope_max"] and e["verdict"] == "success", (sl, e["criteria"])
    e2 = C3.evaluate_series(dict(s, rho=shelf(2e-4)), 300, {"ok": True}, {"ok": True})
    assert not e2["criteria"]["residual_not_growing"] and e2["verdict"] != "success"


def test_base_ref_row_after_pressure_ramp_on_ladder():
    combos = MJ.build_combos()
    mj = {"d1": {"C1": 150.0, "T1": 300.0, "PR": 4.0}}
    design = {"version": 3, "run": {"iter_cap": 15000}, "combos": combos}
    shift = {}
    for c in ("c01", "c02", "c03"):                 # строки 1–3 L18: F3 = ref, ladder, slow_n2
        st = FS.build_combo_strategy(design, c, mj)
        shift[combos[c]["levels"]["ramp"]] = C3.base_ref_shift(st)
    assert shift == {"ref": 0, "ladder": 300, "slow_n2": 0}
    # FIXTURE: в первые 300 итераций базы невязка подскакивает на порядок (рампа давления 0,60 -> 0,75)
    rho = [-3.0] * 300 + [-3.0 + i / 300.0 for i in range(300)] + [-2.0 - 3.5 * i / 2400.0 for i in range(2400)]
    e0 = C3.evaluate_series({"rho": rho}, 300, None, None)
    e1 = C3.evaluate_series({"rho": rho}, 300, None, None, base_ref_shift=300)
    assert e0["base_ref_row"] == 300 and e1["base_ref_row"] == 600
    assert e0["drops"]["drop_from_base_ref"] == pytest.approx(2.5, abs=0.01)
    assert e1["drops"]["drop_from_base_ref"] == pytest.approx(3.5, abs=0.01)
    assert e1["criteria"]["residual_drop_ge_3"] and not e0["criteria"]["residual_drop_ge_3"]


def test_merge_perturbed_pair_and_both_diverged(tmp_path):
    lv2 = {k: FS.FACTORS_V3[i]["levels"][-1]["id"] for i, k in enumerate(FS.FACTOR_KEYS_V3)}
    recs = [dict(rec3("c01", "core130", 1, "d1", "c7a.16xlarge"), np=8),
            dict(rec3("c01", "core130", 2, "d2", "c7a.16xlarge", pr=3.2005), np=7),
            dict(rec3("c02", "core130", 1, "d3", "c7a.16xlarge", levels=lv2, verdict="diverged"), np=8),
            dict(rec3("c02", "core130", 2, "d4", "c7a.16xlarge", levels=lv2, verdict="diverged"), np=7)]
    for r in recs[2:]:
        r["criteria_v3"]["drops"] = {}
        r["criteria_v3"]["values"] = {}
    paths = []
    for r in recs:
        d = tmp_path / r["label"]
        d.mkdir()
        (d / "fact_record.json").write_text(json.dumps(r), encoding="utf-8")
        paths.append(str(d / "fact_record.json"))
    res = FS.merge(paths, {"version": 3, "oa_combos": ["c01", "c02"]}, str(tmp_path))
    rows = {x["label"]: x for x in res["rows"]}
    assert rows["c01_c130_r1"]["repeat_kind"] == "perturbed" and rows["c01_c130_r1"]["success"]
    assert rows["c01_c130_r1"]["repeat_first_diff"]["perturbed"]["match"]
    assert rows["c02_c130_r1"]["repeat_kind"] == "perturbed" and rows["c02_c130_r1"]["repeat_match"]
    assert rows["c02_c130_r1"]["repeat_first_diff"]["perturbed"]["note"].startswith("оба без")
    assert res["repeat"]["matched"] == 2 and res["repeat"]["mismatched"] == []
    # D29: у разошедшихся — худшие значения, n_none рядом
    turb = res["effects"]["core130"]["oa"]["factors"]["turb"]["levels"]
    assert turb[lv2["turb"]]["rho_drop_orders_w"] == -2.0 and turb[lv2["turb"]]["slope_per_100_w"] == 1.0
    assert turb[lv2["turb"]]["log10_imbalance_w"] == 0.0 and turb[lv2["turb"]]["n_none"]["rho_drop_orders"] == 1
    assert turb["sst"]["rho_drop_orders_w"] == pytest.approx(3.4)


def test_main_effects_n_none():
    rows = [{"levels": {"f": "a"}, "y": 1.0}, {"levels": {"f": "a"}, "y": None}, {"levels": {"f": "b"}, "y": 0.0}]
    e = FS.main_effects(rows, ["f"], {"y": lambda r: r["y"]})["factors"]["f"]
    assert e["levels"]["a"]["n_none"]["y"] == 1 and e["levels"]["b"]["n_none"]["y"] == 0


def test_oa_extras_interaction_and_free_columns():
    combos = MJ.build_combos()
    design = {"combos": combos, "array": {"free_columns_0based": MJ.FREE_COLUMNS}}
    oa = [c for c in sorted(combos) if combos[c]["source"] == "oa"]
    add = {"sst": 0.0, "sa": 1.0}
    lim = {lv["id"]: k for k, lv in enumerate(FS.FACTORS_V3[1]["levels"])}
    rows_add = [{"combo": c, "levels": combos[c]["levels"], "y": add[combos[c]["levels"]["turb"]]
                 + lim[combos[c]["levels"]["limiter"]]} for c in oa]
    r = FS.oa_extras(rows_add, design, {"y": lambda x: x["y"]})["y"]
    assert r["n"] == 18 and set(r["f1_x_f2_cell_n"].values()) == {3}
    assert r["f1_x_f2_ss"] == pytest.approx(0.0, abs=1e-9)           # аддитивный отклик — взаимодействия нет
    assert set(r["free_columns_1based"]) == {"7", "8"}
    assert all(v["ss"] == pytest.approx(0.0, abs=1e-9) for v in r["free_columns_1based"].values())
    first = FS.FACTORS_V3[1]["levels"][0]["id"]
    rows_int = [dict(x, y=1.0 if (x["levels"]["turb"], x["levels"]["limiter"]) == ("sst", first) else 0.0)
                for x in rows_add]
    r2 = FS.oa_extras(rows_int, design, {"y": lambda x: x["y"]})["y"]
    assert r2["f1_x_f2_ss"] > 0 and r2["f1_x_f2_eta2"] > 0.2
    assert FS.oa_extras(rows_add[:5], design, {"y": lambda x: x["y"]})["y"] == {"n": 5}


def test_keep_step_files_copies_turbomachinery_only_when_asked(tmp_path):
    work = tmp_path / "w"
    (work / "TURBOMACHINERY").mkdir(parents=True)
    for f in ("spanwise_division_outflow", "outflow_spanwise_kinematic_values.dat"):
        (work / "TURBOMACHINERY" / f).write_text("FIXTURE\n", encoding="utf-8")
    (work / "history_base.csv").write_text('"Inner_Iter"\n0\n', encoding="utf-8")
    got = SW.keep_step_files(str(work), str(tmp_path / "o1"), turbo=True)
    assert "TURBOMACHINERY/spanwise_division_outflow" in got and "history_base.csv" in got
    assert (tmp_path / "o1" / "TURBOMACHINERY" / "outflow_spanwise_kinematic_values.dat").is_file()
    got2 = SW.keep_step_files(str(work), str(tmp_path / "o2"))
    assert not any(g.startswith("TURBOMACHINERY") for g in got2)
    assert not (tmp_path / "o2" / "TURBOMACHINERY").exists()


def test_run_series_reads_linsol_turb(tmp_path):
    d = tmp_path / "01_base"
    d.mkdir()
    cols = ["Inner_Iter", "rms[Rho]", "LinSolRes", "LinSolResTurb", "Linear_Solver_Iterations", "LinSolIterTurb"]
    with open(d / "history_01.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow([f'"{c}"' for c in cols])
        for i in range(5):
            w.writerow([i, -4.0 - 0.1 * i, -3.5, -1.5, 10, 4])      # FIXTURE: турбулентность — худшая невязка
    summ = {"steps": [{"step": "base", "dir": "01_base", "decision": "hold_exhausted"}]}
    s = C3.run_series(str(tmp_path), summ, {"steps": [{"name": "base"}]})
    assert s["_base_start"] == 0 and s["linsol_res_turb"] == [-1.5] * 5 and s["linsol_iter_turb"] == [4.0] * 5
    assert s["linsol_res"] == [-3.5] * 5 and s["linsol_iter"] == [10.0] * 5


def _pack_args(tmp_path, design, sha):
    import argparse
    return argparse.Namespace(design=design, design_sha=sha, pack=0, np=None, work=str(tmp_path / "w"),
                              out=str(tmp_path / "o"), time_limit=None, iter_cap=None, job_max_min=None,
                              mini_iter=None, su2_src=None)


def test_cmd_pack_np_per_run_and_exit_codes(tmp_path, monkeypatch, jobs_doc):
    _, plan, path = jobs_doc
    pk = plan["packs"][0]
    mesh_dir = tmp_path / "w" / "geom" / f"{pk['wheel']}_{pk['mesh']}"
    mesh_dir.mkdir(parents=True)
    su2, _ = RC.mesh_paths(FS.WHEELS[pk["wheel"]]["case"], "coarse", str(mesh_dir))
    open(su2, "w").write("FIXTURE\n")
    (mesh_dir / "mesh_info.json").write_text("{}", encoding="utf-8")
    seen = []

    class FakePopen:
        def __init__(self, cmd, **kw):
            seen.append(cmd)

        def wait(self):
            return 0
    monkeypatch.setattr(FS.subprocess, "Popen", FakePopen)
    monkeypatch.setattr(FS, "env_info", lambda: {"itype": "FIXTURE", "su2_cfd_md5": "x", "su2_cfd": "x",
                                                 "cpu_model": "x", "openblas_core": "x", "nproc": 64})
    monkeypatch.setenv("NPROC", "64")
    sha = FS.design_sha(path)
    assert FS.cmd_pack(_pack_args(tmp_path, path, sha)) == 2          # fact_record нет — код 2, не 3 и не 4
    got = {c[c.index("--combo") + 1] + "_r" + c[c.index("--rep") + 1]: int(c[c.index("--np") + 1]) for c in seen}
    want = {f"{r['combo']}_r{r['rep']}": r["np"] for r in pk["runs"]}
    assert got == want and sorted(set(want.values())) == [7, 8]
    summ = json.load(open(tmp_path / "o" / "pack_summary.json", encoding="utf-8"))
    assert sum(summ["np_runs"].values()) == sum(want.values()) <= MJ.MAX_PROCS and "warning" not in summ
    assert FS.cmd_pack(_pack_args(tmp_path, path, "0" * 64)) == 4      # не та ветка


def test_ledger_stats_and_spot_loss_model(tmp_path):
    """FIXTURE журнал раннера: две машины в регионе A (одна потеряна), одна закрыта сверкой; цены и MaxPrice."""
    t0 = 1796256000.0   # 2026-12-03T00:00:00Z
    ev = [{"ev": "quotas", "ts": t0, "quotas": [["reg-a", "spot", 448, "FIXTURE"], ["reg-a", "on-demand", 448, "x"]]},
          {"ev": "launch", "ts": t0 + 1, "t_launch": t0 + 1, "iid": "i-1", "region": "reg-a", "az": "reg-aa",
           "itype": "c7a.16xlarge", "market": "spot", "spot_usd_h": 0.70, "max_usd_h": 2.0},
          {"ev": "end", "ts": t0 + 3601, "t_end": t0 + 3601, "iid": "i-1", "outcome": "done"},
          {"ev": "launch", "ts": t0 + 2, "t_launch": t0 + 2, "iid": "i-2", "region": "reg-a", "az": "reg-ab",
           "itype": "c7a.16xlarge", "market": "spot", "spot_usd_h": 0.90, "max_usd_h": 2.1},
          {"ev": "end", "ts": t0 + 1802, "t_end": t0 + 1802, "iid": "i-2", "outcome": "lost"},
          {"ev": "launch", "ts": t0 + 3, "t_launch": t0 + 3, "iid": "i-3", "region": "reg-a", "az": "reg-aa",
           "itype": "c7i.16xlarge", "market": "spot", "spot_usd_h": 1.5, "max_usd_h": 3.0},
          {"ev": "end", "ts": t0 + 5403, "iid": "i-3", "outcome": "reconciled"},
          {"ev": "launch", "ts": t0 - 86400, "t_launch": t0 - 86400, "iid": "i-0", "region": "reg-a", "az": "reg-aa",
           "itype": "c7a.16xlarge", "market": "spot", "spot_usd_h": 0.10, "max_usd_h": 9.0}]
    p = tmp_path / "ledger.jsonl"
    p.write_text("\n".join(json.dumps(e) for e in ev) + "\nне json\n", encoding="utf-8")
    assert MJ.ledger_stats(str(p), "2026-12-03", "c7a.16xlarge", until="2026-12-03T00:00:01.5")["reg-a"][
        "spot_usd_h"]["n"] == 1                                                     # окно сверху: только i-1
    st = MJ.ledger_stats(str(p), "2026-12-03", "c7a.16xlarge", until=None)["reg-a"]
    assert st["spot_usd_h"] == {"n": 2, "min": 0.70, "median": 0.80, "max": 0.90}      # c7i и окно до since — вне
    assert st["max_usd_h"] == [2.0, 2.1] and st["quota_spot_vcpu"] == 448
    assert st["last_by_zone"] == {"reg-aa": 0.70, "reg-ab": 0.90}
    assert st["spot_machines"] == 3 and st["spot_lost"] == 1 and st["spot_reconciled"] == 1
    assert st["lost_per_machine_h"] == [pytest.approx(1 / 3.0, abs=1e-3), pytest.approx(1 / 1.5, abs=1e-3)]
    assert MJ.ledger_stats(str(tmp_path / "нет.jsonl")) == {}
    x = MJ.expected_with_losses(4.0, 0.1, retries=3)
    p1 = 1 - math.exp(-0.4)
    assert x["p_loss"] == pytest.approx(p1) and x["p_fail_all"] == pytest.approx(p1 ** 4)
    assert x["hours"] == pytest.approx((1 - math.exp(-0.4)) / 0.1 * (1 - p1 ** 4) / (1 - p1))
    assert 4.0 < x["hours"] < 4.0 * math.exp(0.4) and MJ.expected_with_losses(4.0, 0.0)["hours"] == 4.0


def test_estimate_from_ledger_fixture(jobs_doc):
    doc = jobs_doc[0]
    e = doc["estimate"]
    fake = {"eu-north-1": {"spot_usd_h": {"n": 3, "min": 0.6, "median": 0.7, "max": 0.8}, "max_usd_h": [2.0, 2.2],
                           "last_by_zone": {"eu-north-1a": 0.7}, "quota_spot_vcpu": 448,
                           "lost_per_machine_h": [0.05, 0.1]}}
    plan_packs = MJ.build_packs(MJ.build_combos(), MJ.step1_combos())
    est = MJ.estimate(plan_packs, doc["jobs"][0], {"usd": "FIXTURE"}, fake)
    assert est["usd_expected"]["spot_price_usd_h"] == 0.7 and "медиана" in est["usd_expected"]["spot_price_source"]
    assert "MaxPrice 2.2" in est["upper_bound_rule"] and est["spot_losses"]["lost_per_machine_h"] == 0.1
    assert est["upper_bound_usd_all_retries"] == pytest.approx(est["upper_bound_usd"] * (MJ.RETRIES + 1), rel=1e-3)
    assert est["machine_hours"]["total_with_spot_losses"] > est["machine_hours"]["total"][1]
    assert list(est["wall_clock_h"])[0] == "quota7_eu-north-1" and "FIXTURE" in est["step0_note"]
    assert e["launch"]["regions"] == ["eu-north-1"]
