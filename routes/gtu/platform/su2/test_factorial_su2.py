"""Тесты factorial_su2.py и make_jobs_su2_factorial.py без SU2 и без AWS. Истории, рестарты и записи расчётов
придуманы (SYNTHETIC): похожи на файлы SU2 по формату, но не взяты из расчётов."""
import csv
import itertools
import json
import os
import struct
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "aws"))
sys.dont_write_bytecode = True

np = pytest.importorskip("numpy")
import factorial_su2 as FS  # noqa: E402
import make_jobs_su2_factorial as MF  # noqa: E402

D1 = {"C1": 150.0, "T1": 288.0, "T01": 300.0, "p01": 101325.0}   # SYNTHETIC вход


@pytest.fixture(scope="module")
def design():
    return MF.build_design()


def test_oa_is_orthogonal_strength_2(design):
    q = design["quality"]["oa"]
    assert q["rows"] == 36 and q["distinct_rows"] == 36
    assert q["all_pairs_balanced"] and q["max_abs_corr_between_main_effect_columns"] == 0.0


def test_search_oa_reproducible_and_balanced():
    sizes = [3, 3, 2, 2]
    a = MF.search_oa(36, sizes, 7)
    assert a == MF.search_oa(36, sizes, 7)
    for i, j in itertools.combinations(range(len(sizes)), 2):
        cnt = {}
        for r in a:
            cnt[(r[i], r[j])] = cnt.get((r[i], r[j]), 0) + 1
        assert set(cnt.values()) == {36 // (sizes[i] * sizes[j])}


def test_augmentation_per_mesh_and_interaction_model_estimable(design):
    combos = design["combos"]
    assert len(combos) == 48 and len(design["aug"]) == 12
    mesh = [v["levels"]["mesh"] for v in combos.values()]
    assert all(mesh.count(m) == 16 for m in FS.LEVELS["mesh"])
    rows = {tuple(sorted(v["levels"].items())) for v in combos.values()}
    assert len(rows) == 48
    q = design["quality"]["all"]
    assert q["interaction_model_rank"] == q["interaction_model_params"]


def test_every_combo_gives_valid_strategy(design):
    for c, v in design["combos"].items():
        st = FS.build_strategy(dict(v["levels"], _id=c), {"d1": D1}, {"iter": 400, "max": 40})
        names = [s["name"] for s in st["steps"]]
        assert st["steps"][-1]["gate"] == "final" and names[-1] == "base"
        lv = v["levels"]
        assert ("o2" in names) == FS.LEVELS["scheme"][lv["scheme"]]["muscl"]
        assert ("to_p" in names) == (lv["outlet"] == "massflow")
        assert bool(st["euler_steps"]) == (lv["turb"] == "euler_sst")
        if lv["mesh"] == "blwf":
            assert st["extra_rans"] == [FS.WF_LINE]
        if lv["init"] == "axial1d":
            assert abs(float(st["set"]["INIT_MACH"]) - 150.0 / (1.4 * 287.058 * 288.0) ** 0.5) < 1e-4


def test_packs_repeats_on_other_machine_and_fit_cores(design):
    packs = MF.build_packs(design["combos"])
    assert len(packs) == 24
    where = {}
    for p in packs:
        assert len(p["runs"]) <= MF.RUNS_PER_MACHINE and p["np"] * len(p["runs"]) <= 64
        for r in p["runs"]:
            where.setdefault((p["wheel"], r["combo"]), {})[r["rep"]] = p["pack"]
    assert len(where) == 96
    for k, reps in where.items():
        assert set(reps) == {1, 2} and reps[1] != reps[2], k


def test_euler_template_transform():
    tpl = open(FS.RC.TEMPLATE, encoding="utf-8").read()
    out, applied, _ = FS.derive_template(tpl, ["euler"], "slip", "slip")
    assert applied == ["euler"]
    assert "SOLVER= EULER" in out and "KIND_TURB_MODEL= NONE" in out
    assert "\nMARKER_EULER= (" in out and "\nMARKER_HEATFLUX=" not in out
    for gone in ("${TURB}", "${SA_OPTIONS}", "${WALLS}", "${SHROUD_LINE}", "${EULER_LINE}", "RMS_TKE"):
        assert gone not in out


def write_synthetic_restart(path, npt=5, names=None):
    names = names or ["x", "y", "z", "Density", "Momentum_x", "Momentum_y", "Momentum_z", "Energy", "Pressure"]
    data = np.arange(npt * len(names), dtype="<f8").reshape(npt, len(names)) + 1.0
    with open(path, "wb") as f:
        f.write(struct.pack("<5i", 535532, len(names), npt, 8, 0))
        for nm in names:
            f.write(nm.encode() + b"\0" * (33 - len(nm)))
        f.write(data.tobytes())
        f.write(struct.pack("<2i", 0, 0))   # SYNTHETIC хвост (метаданные)
    return data


def test_restart_turb_columns_inserted_after_conservatives(tmp_path):
    src, dst = tmp_path / "e.dat", tmp_path / "s.dat"
    data = write_synthetic_restart(src)
    c = FS.add_turb_columns(str(src), str(dst), 0.5, 900.0)
    assert c["fields_in"] == 9 and c["fields_out"] == 11
    r = FS.read_restart(str(dst))
    assert r["names"][8:10] == ["Turb_Kin_Energy", "Omega"] and r["names"][10] == "Pressure"
    assert np.array_equal(r["data"][:, :8], data[:, :8]) and np.array_equal(r["data"][:, 10], data[:, 8])
    assert np.all(r["data"][:, 8] == 0.5) and np.all(r["data"][:, 9] == 900.0)
    assert r["tail"] == struct.pack("<2i", 0, 0)
    with pytest.raises(SystemExit):
        FS.add_turb_columns(str(dst), str(tmp_path / "x.dat"), 0.5, 900.0)


def test_field_check_flags_cold_nodes(tmp_path):
    p = tmp_path / "f.dat"
    names = ["x", "y", "z", "Density", "Momentum_x", "Momentum_y", "Momentum_z", "Energy"]
    rho, T = 1.2, 300.0
    e = rho * FS.R_GAS * T / 0.4
    rows = [[0, 0, 0, rho, 0, 0, 0, e]] * 999 + [[0, 0, 0, rho, 0, 0, 0, e * 0.01]]   # один узел при 3 К
    with open(p, "wb") as f:
        f.write(struct.pack("<5i", 535532, len(names), len(rows), 8, 0))
        for nm in names:
            f.write(nm.encode() + b"\0" * (33 - len(nm)))
        f.write(np.array(rows, dtype="<f8").tobytes())
    fc = FS.field_check(str(p), {"T01": 300.0})
    assert fc["bad"] == 1 and fc["ok"]          # 0,1 % — на пороге
    assert abs(fc["T_min_K"] - 3.0) < 1e-6


def write_hist(path, vals, t0=0.0):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(['"Time(sec)"', '"Inner_Iter"', '"rms[Rho]"'])
        for i, v in enumerate(vals):
            w.writerow([f"{t0 + i:.3f}", i, f"{v:.6e}"])


def test_digest_ignores_time_and_finds_first_difference(tmp_path):
    a, b, c = (tmp_path / n for n in "abc")
    for d in (a, b, c):
        (d / "01_s").mkdir(parents=True)
    write_hist(a / "01_s" / "history_x.csv", [-1.0, -2.0, -3.0], t0=0.0)
    write_hist(b / "01_s" / "history_x.csv", [-1.0, -2.0, -3.0], t0=55.0)
    write_hist(c / "01_s" / "history_x.csv", [-1.0, -2.0, -3.1], t0=0.0)
    da, db, dc = (FS.run_digest(str(d)) for d in (a, b, c))
    assert da["combined"] == db["combined"] != dc["combined"]
    fd = FS.first_difference(str(a), str(c), "01_s/history_x.csv")
    assert fd["row"] == 3 and fd["column"] == "rms[Rho]"


def test_iteration_cap_runner_stops_without_running():
    st = {"name": "base", "_dir": "01_base", "frac": 1.0, "iter": 10, "hold": {"iter": 5, "max": 1}}
    info = {}
    run = FS.make_runner({"steps": [st]}, {"work": "/nonexistent"}, {"d1": D1}, 100, info)
    info["iters_run"] = 100
    res = run(st, {}, 0)
    assert res["status"] == "timeout" and info["iter_cap_hit"] and res["histories"] == []


def record(combo, levels, wheel, rep, ok, digest, verdict="success", drop=4.2, imb=0.004):
    tc = {"imbalance_le_1pct": ok, "residual_drop_ge_3": ok, "residual_drop_ge_4": ok, "residual_not_growing": ok,
          "pr_eta_physical": ok, "field_physical": ok, "no_nan": ok, "all_but_repeat": ok,
          "values": {"rho_drop_orders": drop, "imbalance_mean": imb}}
    return {"label": FS.run_label(combo, wheel, rep), "combo": combo, "levels": levels, "wheel": wheel, "rep": rep,
            "verdict": verdict, "task_criteria": tc, "digest": {"combined": digest, "files": {"01/h.csv": digest}},
            "mesh": {"md5": "m"}}


def test_merge_pairs_repeats_and_effects(tmp_path):
    lv_a = {k: list(FS.LEVELS[k])[0] for k in FS.FACTOR_KEYS}
    lv_b = dict(lv_a, scheme="jst")
    recs = [record("c00", lv_a, "core130", 1, True, "d1"), record("c00", lv_a, "core130", 2, True, "d1"),
            record("c01", lv_b, "core130", 1, False, "d2", verdict="diverged", drop=1.0, imb=0.2),
            record("c01", lv_b, "core130", 2, False, "d3", verdict="diverged", drop=1.0, imb=0.2)]
    paths = []
    for r in recs:
        d = tmp_path / r["label"]
        d.mkdir()
        (d / "fact_record.json").write_text(json.dumps(r), encoding="utf-8")
        paths.append(str(d / "fact_record.json"))
    res = FS.merge(paths, {"oa_combos": ["c00", "c01"]}, str(tmp_path))
    assert res["repeat"] == {"compared": 2, "matched": 1, "not_comparable": [],
                             "mismatched": [{"labels": ["c01_c130_r1", "c01_c130_r2"], "itypes": [None, None],
                                             "kind": "bitwise", "np": [None, None]}]}
    assert res["success_runs"] == ["c00_c130_r1", "c00_c130_r2"]
    sch = res["effects"]["core130"]["oa"]["factors"]["scheme"]
    assert sch["levels"][lv_a["scheme"]]["success"] == 1.0 and sch["levels"]["jst"]["success"] == 0.0
    assert sch["eta2"]["success"] == 1.0
    assert res["combos_ranked"][0]["combo"] == "c00"


def test_jobs_doc_shapes(tmp_path):
    doc = MF.build(str(tmp_path / "plan.json"))
    assert len(doc["jobs"]) == 24
    mins = [j["max_min"] for j in doc["jobs"]]
    assert all(20 <= m <= 720 for m in mins)
    plan = json.load(open(tmp_path / "plan.json", encoding="utf-8"))
    for j in doc["jobs"]:
        p = next(p for p in plan["packs"] if p["job"] == j["name"])
        assert j["max_min"] * 60 > p["time_limit_s"] + (MF.BOOT_MIN + MF.SETUP_MIN) * 60
        assert f"--pack {p['pack']} " in j["command"] and FS.design_sha(str(tmp_path / "plan.json")) in j["command"]
    assert doc["estimate"]["usd"]["total_expected"] < doc["estimate"]["upper_bound_usd"] < 2000


def test_task_criteria_requires_steady_inflow():
    """Критерий задачи совпадает с гейтом базы sweep_ramp: расход на входе за 200 итераций меняется <= 0,5 %."""
    crit = {"sign_ok": True, "imbalance_mean": 0.004, "rho_drop_orders": 3.5, "physical": {"ok": True},
            "m_in_change": 0.002}   # SYNTHETIC
    summ = {"verdict": "success", "criteria": crit,
            "steps": [{"gate": {"established": True}, "metrics": {"rms_rho_slope_per_100": -0.01}}]}
    field = {"ok": True, "bad_frac": 0.0}
    assert FS.task_criteria(summ, field)["all_but_repeat"]
    summ2 = dict(summ, criteria=dict(crit, m_in_change=0.02))
    tc = FS.task_criteria(summ2, field)
    assert not tc["inflow_steady"] and not tc["all_but_repeat"]
    assert tc["values"]["m_in_change"] == 0.02


def test_stop_by_time_is_not_a_repeat_mismatch(tmp_path):
    """Повтор, остановленный сроком (часами), не сравнивается побитно: not_comparable, а не mismatched."""
    assert FS.stopped_by_time("срок на базе", False) and not FS.stopped_by_time("срок на базе", True)
    assert FS.stopped_by_time("timeout на шаге base", False) and not FS.stopped_by_time("timeout на шаге base", True)
    assert not FS.stopped_by_time("удержание исчерпано: дисбаланс", False)
    lv = {k: list(FS.LEVELS[k])[0] for k in FS.FACTOR_KEYS}
    a = record("c00", lv, "core130", 1, True, "d1", verdict="established")
    b = dict(record("c00", lv, "core130", 2, True, "d2", verdict="established"), stopped_by_time=True)
    paths = []
    for r in (a, b):
        d = tmp_path / r["label"]
        d.mkdir()
        (d / "fact_record.json").write_text(json.dumps(r), encoding="utf-8")
        paths.append(str(d / "fact_record.json"))
    res = FS.merge(paths, None, str(tmp_path))
    assert res["repeat"]["mismatched"] == [] and res["repeat"]["not_comparable"] == ["c00_c130_r1"]
    assert res["stopped_by_time"] == ["c00_c130_r2"] and res["success_runs"] == []
