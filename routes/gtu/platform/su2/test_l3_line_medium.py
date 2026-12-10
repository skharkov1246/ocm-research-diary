"""Тесты линии частоты L3 на сетке medium (l3_line_medium.py) без SU2 и без сборки сетки: на уровне coarse аргументы
impeller.py и bl_build.py — ровно как у l3_line.py, на medium — те же, кроме уровня, основы и слоя grid_medium (как сетка
medium 8bd7, та же толщина); точка — l3_line.cmd_point под level_patch с записью уровня и сетки; пакет — l3_line.cmd_pack,
подпроцессы которого — этот файл (и путь возвращается при сбое); merge — проблемы при разных сетках, не том уровне, sha256
и повторе точек. Пакеты и точки в тестах придуманы (FIXTURE); задания колёс и постановка — настоящие файлы ветки."""
import argparse
import json
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

import l3_line_medium as LM  # noqa: E402

L3, GM = LM.L3, LM.GM
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
CASES = os.path.join(ROOT, "routes/gtu/funnel/aws/l3_v3/l3_cases_KV-3_m3900_choke.json")


@pytest.fixture(scope="module")
def st():
    return L3.load_stage(CASES, "r01_j131_c1")


@pytest.fixture(scope="module")
def setup_mesh():
    return L3.load_setup(L3.VERDICT)["mesh"]


def _val(argv, key):
    return argv[argv.index(key) + 1]


def test_coarse_argv_equals_l3_line(st, setup_mesh):
    assert LM.impeller_argv(st, "/FIXTURE/tet", "coarse") == L3.impeller_argv(st, "/FIXTURE/tet")
    assert LM.bl_argv("/FIXTURE/tet", "/FIXTURE/out", setup_mesh, "coarse") == L3.bl_argv("/FIXTURE/tet", "/FIXTURE/out",
                                                                                           setup_mesh)
    assert LM.layer(setup_mesh, "coarse") == {"h1": float(setup_mesh["h1_m"]), "growth": float(setup_mesh["growth"]),
                                              "layers": int(setup_mesh["layers"])}


def test_medium_argv_only_level_base_and_layer_differ(st, setup_mesh):
    a, b = LM.impeller_argv(st, "/FIXTURE/tet"), L3.impeller_argv(st, "/FIXTURE/tet")
    assert _val(a, "--level") == "medium"
    assert [x for i, x in enumerate(a) if i != a.index("--level") + 1] == [x for i, x in enumerate(b) if i != b.index("--level") + 1]
    m, c = LM.bl_argv("/FIXTURE/tet", "/FIXTURE/out", setup_mesh), L3.bl_argv("/FIXTURE/tet", "/FIXTURE/out", setup_mesh)
    assert _val(m, "--level") == "medium"
    assert _val(m, "--base") == os.path.join("/FIXTURE/tet", "passage_custom_medium.su2")
    assert _val(m, "--base-json") == os.path.join("/FIXTURE/tet", "impeller_custom_medium.json")
    changed = {"--level", "--base", "--base-json", "--h1", "--growth", "--layers"}
    keep = [i for i, x in enumerate(c) if not (i > 0 and c[i - 1] in changed)]
    assert [m[i] for i in keep] == [c[i] for i in keep]


def test_medium_layer_equals_grid_medium_8bd7(setup_mesh):
    """Слой medium = слой сетки medium прогона 8bd7 (grid_medium.mesh_params), толщина та же, что у coarse."""
    lay, ref = LM.layer(setup_mesh), GM.mesh_params("medium")
    assert ref["h1"] == pytest.approx(lay["h1"], rel=1e-12) and ref["growth"] == pytest.approx(lay["growth"], rel=1e-12)
    assert ref["layers"] == lay["layers"] and ref["r_layer"] == pytest.approx(lay["r_layer"], rel=1e-12)
    m = LM.mesh_build(setup_mesh)
    c = LM.mesh_build(setup_mesh, "coarse")
    t_c = setup_mesh["h1_m"] * (setup_mesh["growth"] ** setup_mesh["layers"] - 1) / (setup_mesh["growth"] - 1)
    assert m["thickness_m"] == pytest.approx(t_c, rel=1e-9) and c["thickness_m"] == pytest.approx(t_c, rel=1e-12)
    assert m["thickness_m"] == pytest.approx(ref["thickness_m"], rel=1e-12)
    assert m["level"] == "medium" and m["layers"] > setup_mesh["layers"] and m["r_layer"] > 1.5
    with pytest.raises(SystemExit):
        LM.layer(setup_mesh, "fine")


def test_pack_runs_l3_pack_with_this_file_and_restores(monkeypatch):
    seen = {}
    orig = L3.__file__

    def fake_pack(a):
        seen["file"] = L3.__file__
        raise RuntimeError("FIXTURE сбой пакета")
    monkeypatch.setattr(L3, "cmd_pack", fake_pack)
    with pytest.raises(RuntimeError):
        LM.cmd_pack(argparse.Namespace())
    assert seen["file"] == os.path.abspath(LM.__file__) and L3.__file__ == orig


def test_point_under_level_patch_records_mesh(tmp_path, monkeypatch):
    mesh_dir, out = tmp_path / "mesh", tmp_path / "p110"
    mesh_dir.mkdir()
    out.mkdir()
    (mesh_dir / "mesh_info.json").write_text(json.dumps({"NPOIN": 777777, "md5": "FIXTURE-md5", "level": "medium"}))
    seen = {}

    def fake_point(a):
        import run_case as RC
        seen["mesh"] = RC.mesh_paths("custom", "coarse", str(mesh_dir))[0]
        (out / "l3_point.json").write_text(json.dumps({"label": "p110", "verdict_v32": "FIXTURE"}))
        return 0
    monkeypatch.setattr(L3, "cmd_point", fake_point)
    rc = LM.cmd_point(argparse.Namespace(level="medium", out=str(out), mesh_dir=str(mesh_dir)))
    rec = json.loads((out / "l3_point.json").read_text())
    assert rc == 0 and seen["mesh"].endswith("_medium.su2")
    assert (rec["mesh_level"], rec["mesh_nodes"], rec["mesh_md5"]) == ("medium", 777777, "FIXTURE-md5")
    import run_case as RC
    assert RC.mesh_paths("custom", "coarse", str(mesh_dir))[0].endswith("_coarse.su2")   # подмена снята


def test_parser_level_default_medium(monkeypatch):
    for cmd in (["mesh", "--cases", "c", "--stage", "s", "--out", "o"],
                ["point", "--cases", "c", "--stage", "s", "--mesh-dir", "m", "--work", "w", "--out", "o", "--pfrac", "1.1",
                 "--np", "30", "--time-limit", "100"]):
        seen = {}
        monkeypatch.setattr(LM, "cmd_mesh", lambda a: seen.setdefault("a", a) and 0)
        monkeypatch.setattr(LM, "cmd_point", lambda a: seen.setdefault("a", a) and 0)
        assert LM.main(cmd) == 0 and seen["a"].level == "medium"
        assert LM.main(cmd + ["--level", "coarse"]) == 0


def _pack(d, md5="FIXTURE-a", nodes=700000, level="medium", setup="S", cases="C", error=None):
    return {"dir": d, "mesh_md5": md5, "mesh_nodes": nodes, "mesh_level": level, "setup_sha256": setup,
            "cases_sha256": cases, "error": error}


def _point(label, pf, verdict="success", level="medium"):
    return {"label": label, "pfrac": pf, "p_out_Pa": pf * 3e5, "m_wheel": 24.0 - pf, "m_frac_1d": 1.0, "pr_tt": 4.0 * pf,
            "eta_tt": 0.85, "imbalance_mean": 0.01, "iters_total": 15000, "criteria_version": "v3.2",
            "verdict_v32": verdict, "verdict_v33": verdict, "mesh_level": level}


def test_merge_clean_and_problems(st):
    pk = [_pack("m1"), _pack("m2")]
    pts = [_point("p100", 1.0), _point("p110", 1.1)]
    probs, w = LM.merge_stage("r01_j131_c1", pk, pts, st, None, "S", "C")
    assert probs == [] and w["mesh_md5"] == "FIXTURE-a" and w["line"]["success"] == 2 and w["line_v33"]["success"] == 2
    assert [p["label"] for p in w["points"]] == ["p100", "p110"]
    cases = {"сетки пакетов разные": ([_pack("m1"), _pack("m2", md5="FIXTURE-b")], pts),
             "уровень сетки не medium": ([_pack("m1", level="coarse"), _pack("m2")], pts),
             "sha256 постановки": ([_pack("m1", setup="X"), _pack("m2")], pts),
             "sha256 заданий": ([_pack("m1"), _pack("m2", cases="X")], pts),
             "точки повторяются": (pk, pts + [_point("p110", 1.1)]),
             "FIXTURE ошибка": ([_pack("m1", error="FIXTURE ошибка"), _pack("m2")], pts)}
    for what, (packs, points) in cases.items():
        probs, _ = LM.merge_stage("r01_j131_c1", packs, points, st, None, "S", "C")
        assert any(what in p for p in probs), (what, probs)
    # пакеты medium, но одна точка записана на coarse — тоже «уровень сетки не medium»
    probs, _ = LM.merge_stage("r01_j131_c1", pk, [_point("p100", 1.0), _point("p110", 1.1, level="coarse")], st, None,
                              "S", "C")
    assert any("уровень сетки не medium" in p for p in probs), probs


def test_merge_marks_unfinished_points(st):
    """Остановлена сроком или established раньше потолка без останова по потолку — пометка unfinished (не проблема);
    success раньше потолка — останов по успеху (FIXTURE)."""
    pts = [dict(_point("p100", 1.0, "established"), iters_total=15000),
           dict(_point("p105", 1.05, "established"), iters_total=9000, iter_cap_hit=False),
           dict(_point("p108", 1.08, "success"), iters_total=4000),
           dict(_point("p110", 1.1, "reached_base"), stopped_by_time=True)]
    probs, w = LM.merge_stage("r01_j131_c1", [_pack("m1")], pts, st, None, "S", "C", iter_cap=15000)
    assert probs == [] and set(w["unfinished"]) == {"p105", "p110"} and w["unfinished"]["p110"] == "stopped_by_time"
    assert all("iter_cap_hit" in p and "stopped_by_time" in p for p in w["points"])
    assert LM.unfinished_points(pts, None) == {"p110": "stopped_by_time"}


def test_cmd_merge_two_machines_and_lost_attempt(tmp_path, monkeypatch):
    """Прогон FIXTURE: две машины колеса r01 (по точке) и копия первой в _lost/ (неполная попытка после прерывания спота) —
    _lost пропущен, точки не повторяются, итог пройден; без пропуска была бы проблема «точки повторяются»."""
    setup_sha, cases_sha = L3.sha256(L3.VERDICT), L3.sha256(CASES)
    run = tmp_path / "runs" / "FIXTURE-run"

    def machine(d, label, pf):
        d.mkdir(parents=True)
        (d / "l3_pack_summary.json").write_text(json.dumps(
            {"stage": "r01_j131_c1", "pfracs": [pf], "np": 30, "setup_sha256": setup_sha, "cases_sha256": cases_sha,
             "mesh_info": {"md5": "FIXTURE-md5", "NPOIN": 700000, "level": "medium", "seconds": 1.0}}))
        (d / label).mkdir()
        (d / label / "l3_point.json").write_text(json.dumps(dict(_point(label, pf), stage="r01_j131_c1")))
    machine(run / "su2-medstall-r01-m1" / "r01_j131_c1_m1", "p100", 1.0)
    machine(run / "su2-medstall-r01-m2" / "r01_j131_c1_m2", "p110", 1.1)
    machine(run / "_lost" / "a1" / "su2-medstall-r01-m1" / "r01_j131_c1_m1", "p100", 1.0)
    out = tmp_path / "merge_FIXTURE.json"
    monkeypatch.chdir(tmp_path)
    rc = LM.main(["merge", "--in", str(run), "--cases", CASES, "--setup", L3.VERDICT, "--expect", "r01_j131_c1",
                  "--out", str(out)])
    doc = json.loads(out.read_text())
    assert rc == 0 and doc["passed"] and doc["problems"] == [] and len(doc["skipped_lost"]) == 1
    w = doc["wheels"]["r01_j131_c1"]
    assert [p["label"] for p in w["points"]] == ["p100", "p110"] and len(w["packs"]) == 2
    assert w["mesh_md5"] == "FIXTURE-md5" and w["line"]["success"] == 2
