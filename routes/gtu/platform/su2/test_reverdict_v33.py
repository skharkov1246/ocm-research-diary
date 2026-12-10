"""Тесты перевердикта reverdict_v33.py с учётом сетки точки: одна и та же точка колеса на двух сетках одного прогона
(grid_medium.py: coarse и medium под одной меткой factorial_su2, как в 8bd7) — обе в счёте, ключ ТОЧКА@СЕТКА; одна сетка
дважды — проблема; у прогона одной сетки ключи прежние; --must-not-success без '@' ловит точку на любой сетке; линии L3 —
по каждой сетке отдельно. Папки задач, истории шагов и записи точек в тестах придуманы (FIXTURE): по формату — как у
factorial_su2, grid_medium и l3_line(_medium), числа не из расчётов. Ряды историй — из test_su2_v3_verdict (FIXTURE)."""
import json
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

import criteria_v3 as C3  # noqa: E402
import reverdict_v33 as RV  # noqa: E402
import test_su2_v3_verdict as TV  # noqa: E402  (FIXTURE ряды историй и запись папки расчёта)


def _jload(p):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def _jdump(x, p):
    with open(p, "w", encoding="utf-8") as f:
        json.dump(x, f, ensure_ascii=False)


def grid_dir(job, wheel, level, ser, dirname=None, fact_level=None, grid_level=None):
    """FIXTURE точка grid_medium.py one: папка <колесо>_<уровень> пакета, fact_record.json с меткой factorial_su2 —
    одной на обе сетки (c06_<колесо>_r1, как c06_kv3_r1 в 8bd7) — и mesh.build.level, grid_point.json с level.
    fact_level / grid_level — уровни в записях, если не level (None — как level; '' — записи уровня нет)."""
    d, _ = TV._run(job, dirname or f"{wheel}_{level}", ser, wheel=wheel, label=f"c06_{wheel}_r1")
    fl = level if fact_level is None else fact_level
    gl = level if grid_level is None else grid_level
    fp = os.path.join(d, "fact_record.json")
    fr = _jload(fp)
    fr["mesh"] = {"dir": f"{wheel}_{level}", "NPOIN": 1000, "build": {"kind": "bl", **({"level": fl} if fl else {})}}
    _jdump(fr, fp)
    if gl:
        _jdump({"wheel": wheel, "level": gl, "label": f"{wheel}_{gl}", "mesh": {"mesh": f"bl_{gl}", "level": gl}},
               os.path.join(d, "grid_point.json"))
    return d


def l3_dir(job, name, ser, stage, pf, v32, m, mesh_level=None):
    """FIXTURE точка линии L3: l3_line.py point (уровня сетки в записи нет) или l3_line_medium.py point (mesh_level)."""
    rec = TV._l3_rec(stage, pf, v32, m)
    if mesh_level:
        rec["mesh_level"] = mesh_level
    d, _ = TV._run(job, name, ser, l3=rec, wheel=stage)
    return d


def two_mesh_root(tmp_path):
    """FIXTURE прогон как 8bd7: колесо w1, точка c06_w1_r1 на coarse (помпаж: reached_base в обеих версиях) и на medium
    (полка: v3.2 established, v3.3 success)."""
    root = tmp_path / "runs" / "8x"
    job = root / "su2-med-w1"
    grid_dir(job, "w1", "coarse", TV.ser_surge())
    grid_dir(job, "w1", "medium", TV.ser_restart())
    return root


def run_rv(root, out, *specs, label="8x", extra=()):
    rc = RV.main(["--in", f"{label}={root}", "--out", str(out), *extra] + (["--must-not-success", *specs] if specs else []))
    return rc, _jload(out)


# ----------------------------------------------------------------------------------------------- уровень сетки
def test_mesh_levels_are_impeller_levels():
    sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "geom")))
    import impeller as IMP
    assert RV.MESH_LEVELS == tuple(IMP.LEVELS)


@pytest.mark.parametrize("rel,want", [
    (os.path.join("su2-med-kv3", "kv3_medium"), ("medium", "kv3_medium")),        # папка уровня grid_medium pack
    (os.path.join("su2-med-kv3", "kv3_coarse"), ("coarse", "kv3_coarse")),
    (os.path.join("su2-medstall-r14-m1", "r14_j422_c2_p112", "p112"), (None, None)),  # med, medstall, m1 — не уровень
    (os.path.join("su2-l3-midgrid-6fe6", "r01_j131_c1_p112", "p112"), (None, None)),
    (os.path.join("coarse_vs_medium", "p1"), (None, None)),                       # два уровня в одной папке — пропуск
    (os.path.join("fine", "w1_coarse", "p1"), ("coarse", "w1_coarse")),           # самая глубокая папка с уровнем
    ("Mesh-Medium", ("medium", "Mesh-Medium")),
    (".", (None, None)),
])
def test_mesh_from_path(rel, want):
    assert RV.mesh_from_path(rel) == want


def test_mesh_of_content_first_path_second(tmp_path):
    """Записи раньше пути: grid_point.json level раньше fact_record.json mesh.build.level; без записей — путь; записи
    расходятся — conflict; путь не совпал с записями — path_conflict (предупреждение)."""
    root = tmp_path / "r"
    d = grid_dir(root / "job", "w1", "medium", TV.ser_cold())
    ms = RV.mesh_of(d, str(root))
    assert (ms["mesh"], ms["source"], ms["conflict"], ms["path_conflict"]) == \
           ("medium", "grid_point.json level", False, False)
    assert ms["content"] == {"grid_point.json level": "medium", "grid_point.json mesh.level": "medium",
                             "fact_record.json mesh.build.level": "medium"}
    d = grid_dir(root / "job", "w2", "coarse", TV.ser_cold(), fact_level="", grid_level="")   # записей уровня нет
    ms = RV.mesh_of(d, str(root))
    assert (ms["mesh"], ms["source"], ms["content"]) == ("coarse", "путь: папка w2_coarse", {})
    d = grid_dir(root / "job", "w3", "medium", TV.ser_cold(), fact_level="coarse")             # записи расходятся
    ms = RV.mesh_of(d, str(root))
    assert ms["mesh"] == "medium" and ms["conflict"] is True and ms["path_conflict"] is False
    d = grid_dir(root / "job", "w4", "coarse", TV.ser_cold(), fact_level="medium", grid_level="medium")
    ms = RV.mesh_of(d, str(root))                                       # папка *_coarse, в записях medium
    assert (ms["mesh"], ms["path"], ms["path_conflict"]) == ("medium", "coarse", True)
    d = l3_dir(root / "l3m-w5", "p080", TV.ser_cold(), "w5", 0.8, "success", 22.0, mesh_level="medium")
    assert RV.mesh_of(d, str(root))["source"] == "l3_point.json mesh_level"
    d = l3_dir(root / "l3v3p-w6", "p080", TV.ser_cold(), "w6", 0.8, "success", 22.0)
    assert RV.mesh_of(d, str(root))["mesh"] is None


# ----------------------------------------------------------------------------------------------- две сетки одной точки
def test_two_meshes_same_point_both_counted(tmp_path):
    """Точка c06_w1_r1 колеса w1 на coarse и medium одного прогона (как 8bd7): обе в счёте под ключами ТОЧКА@СЕТКА,
    проблем нет, код 0; сетка — в записи точки, в changed и в счётчиках по сеткам."""
    root, out = two_mesh_root(tmp_path), tmp_path / "rv.json"
    rc, d = run_rv(root, out, "8x:w1/c06_w1_r1@coarse")
    assert rc == 0 and d["passed"], (d["checks"], d["problems"])
    assert d["points"] == 2 and d["problems"] == [] and d["checks"]["inputs_found"] is True
    r = d["runs"]["8x"]
    assert r["mesh_keys"] is True and r["meshes"] == {"coarse": 1, "medium": 1} and r["points"] == 2
    w = r["wheels"]["w1"]
    assert sorted(w) == ["c06_w1_r1@coarse", "c06_w1_r1@medium"]
    assert (w["c06_w1_r1@coarse"]["mesh"], w["c06_w1_r1@coarse"]["mesh_source"]) == ("coarse", "grid_point.json level")
    assert w["c06_w1_r1@medium"]["dir"] == os.path.join("su2-med-w1", "w1_medium")
    assert (w["c06_w1_r1@coarse"]["verdict_v32"], w["c06_w1_r1@coarse"]["verdict_v33"]) == ("reached_base", "reached_base")
    assert (w["c06_w1_r1@medium"]["verdict_v32"], w["c06_w1_r1@medium"]["verdict_v33"]) == ("established", "success")
    assert r["counts_v32"] == {"established": 1, "reached_base": 1} and r["counts_v33"] == {"reached_base": 1, "success": 1}
    assert r["counts_by_mesh"] == {"coarse": {"points": 1, "v32": {"reached_base": 1}, "v33": {"reached_base": 1}},
                                   "medium": {"points": 1, "v32": {"established": 1}, "v33": {"success": 1}}}
    assert d["changed"] == [{"run": "8x", "wheel": "w1", "point": "c06_w1_r1@medium", "mesh": "medium",
                             "v32": "established", "v33": "success", "branch_v33": "plateau", "change": "better"}]
    assert d["counts_by_mesh"] == {
        "coarse": {"points": 1, "errors": 0, "transitions": {"reached_base -> reached_base": 1}, "better": 0, "worse": 0},
        "medium": {"points": 1, "errors": 0, "transitions": {"established -> success": 1}, "better": 1, "worse": 0}}
    assert d["transitions"] == {"established -> success": 1, "reached_base -> reached_base": 1}
    assert d["must_not_success_matched"]["8x:w1/c06_w1_r1@coarse"] == [
        {"point": "8x:w1/c06_w1_r1@coarse", "mesh": "coarse", "v32": "reached_base", "v33": "reached_base",
         "error": False}]
    assert r["lines_l3"] == {} and d["mesh_warnings"] == []


def test_worse_entry_carries_mesh(tmp_path, monkeypatch):
    """Строка «хуже» несёт сетку: при обращённом порядке вердиктов (только для теста) established -> success на medium —
    хуже, в worse — 8x:w1/c06_w1_r1@medium, в счётчике сетки medium worse 1, код 3."""
    root, out = two_mesh_root(tmp_path), tmp_path / "rv.json"
    monkeypatch.setattr(RV.C3, "VERDICT_RANK", {k: -v for k, v in C3.VERDICT_RANK.items()})
    rc, d = run_rv(root, out)
    assert rc == 3 and d["checks"]["worse_none"] is False
    assert d["worse"] == ["8x:w1/c06_w1_r1@medium"] and d["rows_worse"] == 1
    assert d["changed"][0]["mesh"] == "medium" and d["changed"][0]["change"] == "worse"
    assert d["counts_by_mesh"]["medium"]["worse"] == 1 and d["counts_by_mesh"]["coarse"]["worse"] == 0


def test_must_not_success_across_meshes(tmp_path):
    """Шаблон без '@' (как 9 шаблонов прогона: МЕТКА:КОЛЕСО/ТОЧКА и 7edd:*/c11_kv3_*) совпадает с точкой на обеих сетках
    и ловит success на medium; '@coarse' — только coarse (нарушения нет); '@*' — обе; '@fine' — без совпадений, код 3."""
    root, out = two_mesh_root(tmp_path), tmp_path / "rv.json"
    rc, d = run_rv(root, out, "8x:w1/c06_w1_r1")
    assert rc == 3 and d["checks"]["must_not_success_ok"] is False and d["checks"]["must_not_success_matched"] is True
    assert [(h["point"], h["mesh"]) for h in d["must_not_success_matched"]["8x:w1/c06_w1_r1"]] == \
           [("8x:w1/c06_w1_r1@coarse", "coarse"), ("8x:w1/c06_w1_r1@medium", "medium")]
    assert d["must_not_success_violated"] == \
           ["8x:w1/c06_w1_r1@medium (8x:w1/c06_w1_r1): v3.2 established, v3.3 success"]
    rc, d = run_rv(root, out, "8x:*/c06_*_r*", "*:w1/c06_w1_r1@*")
    assert rc == 3 and all(len(d["must_not_success_matched"][s]) == 2 for s in ("8x:*/c06_*_r*", "*:w1/c06_w1_r1@*"))
    rc, d = run_rv(root, out, "8x:w1/c06_w1_r1@medium")
    assert rc == 3 and [h["mesh"] for h in d["must_not_success_matched"]["8x:w1/c06_w1_r1@medium"]] == ["medium"]
    rc, d = run_rv(root, out, "8x:w1/c06_w1_r1@coarse", "8x:w1/c06_w1_r1@fine")
    assert rc == 3 and d["checks"]["must_not_success_ok"] is True and d["checks"]["must_not_success_matched"] is False
    assert d["must_not_success_unmatched"] == ["8x:w1/c06_w1_r1@fine"]
    assert RV.matches("x:w/p", "x", "w", "p") and RV.matches("x:w/p", "x", "w", "p", "medium")
    assert RV.matches("x:w/p@medium", "x", "w", "p", "medium") and not RV.matches("x:w/p@medium", "x", "w", "p", "coarse")
    assert not RV.matches("x:w/p@medium", "x", "w", "p") and not RV.matches("x:w/p@*", "x", "w", "p")
    assert not RV.matches("y:w/p", "x", "w", "p", "medium")


# ----------------------------------------------------------------------------------------------- одна сетка дважды
def test_same_mesh_twice_is_problem(tmp_path):
    """Точка одной сетки дважды — проблема (inputs_found false, код 3), второй расчёт пропущен: и в прогоне с двумя
    сетками (ключ ТОЧКА@СЕТКА), и в прогоне одной сетки (прежний ключ и прежний текст проблемы)."""
    root, out = two_mesh_root(tmp_path), tmp_path / "rv.json"
    grid_dir(root / "su2-med-w1", "w1", "medium", TV.ser_cold(), dirname="w1_medium_rep")
    rc, d = run_rv(root, out)
    assert rc == 3 and d["checks"]["inputs_found"] is False and d["points"] == 2
    assert d["problems"] == [f"8x: w1/c06_w1_r1@medium дважды ({os.path.join('su2-med-w1', 'w1_medium')} и "
                             f"{os.path.join('su2-med-w1', 'w1_medium_rep')}) — второй пропущен"]
    first = d["runs"]["8x"]["wheels"]["w1"]["c06_w1_r1@medium"]
    assert first["verdict_v33"] == "success"   # первый (полка), не повтор
    assert first["dir"] == os.path.join("su2-med-w1", "w1_medium")   # второй расчёт пропущен, а не записан поверх
    one = tmp_path / "runs" / "1x"
    grid_dir(one / "job", "w1", "medium", TV.ser_cold())
    grid_dir(one / "job", "w1", "medium", TV.ser_cold(), dirname="w1_medium_rep")
    rc, d = run_rv(one, out, label="1x")
    assert rc == 3 and d["checks"]["inputs_found"] is False and d["runs"]["1x"]["mesh_keys"] is False
    assert d["problems"] == [f"1x: w1/c06_w1_r1 дважды ({os.path.join('job', 'w1_medium')} и "
                             f"{os.path.join('job', 'w1_medium_rep')}) — второй пропущен"]


def test_conflicting_mesh_records_are_problem(tmp_path):
    """Уровень сетки в записях точки расходится (grid_point.json medium, fact_record.json coarse) — проблема, код 3;
    уровень по пути расходится с записями — только предупреждение (mesh_warnings), код 0."""
    root, out = tmp_path / "runs" / "cx", tmp_path / "rv.json"
    grid_dir(root / "job", "w1", "medium", TV.ser_cold(), fact_level="coarse")
    rc, d = run_rv(root, out, label="cx")
    assert rc == 3 and d["checks"]["inputs_found"] is False and len(d["problems"]) == 1
    assert "уровень сетки в записях расходится" in d["problems"][0] and d["problems"][0].startswith("cx:w1/c06_w1_r1:")
    root = tmp_path / "runs" / "px"
    grid_dir(root / "job", "w1", "coarse", TV.ser_cold(), fact_level="medium", grid_level="medium")
    rc, d = run_rv(root, out, label="px")
    assert rc == 0 and d["problems"] == [] and len(d["mesh_warnings"]) == 1 and "по пути coarse" in d["mesh_warnings"][0]
    assert d["runs"]["px"]["wheels"]["w1"]["c06_w1_r1"]["mesh"] == "medium"


# ----------------------------------------------------------------------------------------------- прогон одной сетки
def test_single_mesh_run_keys_unchanged(tmp_path):
    """Прогон одной сетки (L3 на medium, как l3_line_medium: mesh_level в l3_point.json) — ключи точек и линии прежние
    (ТОЧКА, КОЛЕСО), сетка — полем; шаблон '@medium' сверяется и при ключе без '@'. Прогон без уровня сетки (как прежние
    L3 coarse и перебор 7edd) — ключи прежние, сетка None, счётчик сетки unknown."""
    root, out = tmp_path / "runs" / "med", tmp_path / "rv.json"
    job = root / "su2-medstall-w1-m1"
    l3_dir(job, "p080", TV.ser_restart(), "w1", 0.8, "established", 22.0, mesh_level="medium")
    l3_dir(job, "p090", TV.ser_cold(), "w1", 0.9, "success", 21.5, mesh_level="medium")
    l3_dir(job, "p120", TV.ser_surge(), "w1", 1.2, "reached_base", 19.0, mesh_level="medium")
    rc, d = run_rv(root, out, "med:w1/p120", "med:w1/p120@medium", label="med")
    assert rc == 0 and d["passed"], (d["checks"], d["problems"])
    r = d["runs"]["med"]
    assert r["mesh_keys"] is False and r["meshes"] == {"medium": 3}
    assert sorted(r["wheels"]["w1"]) == ["p080", "p090", "p120"] and list(r["lines_l3"]) == ["w1"]
    assert all(e["mesh"] == "medium" and e["mesh_source"] == "l3_point.json mesh_level" for e in r["wheels"]["w1"].values())
    assert r["lines_l3"]["w1"]["mesh"] == "medium" and r["lines_l3"]["w1"]["v3.3"]["line"]["points"] == 3
    assert d["changed"][0]["point"] == "p080" and d["changed"][0]["mesh"] == "medium"
    assert [h["point"] for h in d["must_not_success_matched"]["med:w1/p120@medium"]] == ["med:w1/p120"]
    rc, d = run_rv(root, out, "med:w1/p120@coarse", label="med")
    assert rc == 3 and d["must_not_success_unmatched"] == ["med:w1/p120@coarse"]
    old = tmp_path / "runs" / "old"                                    # без уровня сетки: как прежний вывод
    job = old / "l3v3p-w1"
    l3_dir(job, "p080", TV.ser_restart(), "w1", 0.8, "established", 22.0)
    l3_dir(job, "p120", TV.ser_surge(), "w1", 1.2, "reached_base", 19.0)
    rc, d = run_rv(old, out, "old:w1/p120", label="old")
    assert rc == 0 and d["passed"]
    r = d["runs"]["old"]
    assert r["mesh_keys"] is False and sorted(r["wheels"]["w1"]) == ["p080", "p120"] and list(r["lines_l3"]) == ["w1"]
    assert all(e["mesh"] is None and e["mesh_source"] is None for e in r["wheels"]["w1"].values())
    assert r["counts_by_mesh"] == {RV.MESH_NONE: {"points": 2, "v32": {"established": 1, "reached_base": 1},
                                                  "v33": {"reached_base": 1, "success": 1}}}
    assert d["must_not_success_matched"]["old:w1/p120"][0]["point"] == "old:w1/p120"


# ----------------------------------------------------------------------------------------------- линии L3 по сеткам
def test_l3_lines_per_mesh(tmp_path):
    """Линия частоты колеса w1 не смешивает сетки: coarse (уровень по пути l3-w1-coarse — в записях l3_line.py его нет)
    и medium (l3_point.json mesh_level) одного прогона — две линии w1@coarse и w1@medium со своими точками и вердиктами;
    одноимённые точки p080 и p090 обеих сеток — в счёте."""
    root, out = tmp_path / "runs" / "lx", tmp_path / "rv.json"
    jc, jm = root / "l3-w1-coarse", root / "l3m-w1"
    l3_dir(jc, "p080", TV.ser_restart(), "w1", 0.8, "established", 22.0)
    l3_dir(jc, "p090", TV.ser_cold(), "w1", 0.9, "success", 21.5)
    l3_dir(jc, "p120", TV.ser_surge(), "w1", 1.2, "reached_base", 19.0)
    l3_dir(jm, "p080", TV.ser_cold(), "w1", 0.8, "success", 22.2, mesh_level="medium")
    l3_dir(jm, "p090", TV.ser_surge(), "w1", 0.9, "reached_base", 21.0, mesh_level="medium")
    cases = tmp_path / "l3_cases_fx.json"                             # FIXTURE задания: расход и π одномерной модели
    _jdump({"variants": [{"key": "v_fx", "stages": [{"id": "w1", "args": {"m": 21.0},
                                                      "meanline": {"PRs": 3.5, "eta_p": 0.86}}]}]}, cases)
    rc, d = run_rv(root, out, "lx:w1/p120", label="lx", extra=("--cases", f"lx={cases}"))
    assert rc == 0 and d["passed"], (d["checks"], d["problems"])
    r = d["runs"]["lx"]
    assert r["mesh_keys"] is True and r["meshes"] == {"coarse": 3, "medium": 2} and d["points"] == 5
    assert sorted(r["wheels"]["w1"]) == ["p080@coarse", "p080@medium", "p090@coarse", "p090@medium", "p120@coarse"]
    assert r["wheels"]["w1"]["p080@coarse"]["mesh_source"] == "путь: папка l3-w1-coarse"
    assert sorted(r["lines_l3"]) == ["w1@coarse", "w1@medium"]
    lc, lm = r["lines_l3"]["w1@coarse"], r["lines_l3"]["w1@medium"]
    assert (lc["mesh"], lm["mesh"]) == ("coarse", "medium")
    assert lc["v3.2"]["line"]["points"] == 3 and lm["v3.2"]["line"]["points"] == 2
    assert lc["v3.3"]["line"]["verdicts"] == {"p080": "success", "p090": "success", "p120": "reached_base"}
    assert lm["v3.3"]["line"]["verdicts"] == {"p080": "success", "p090": "reached_base"}
    assert lc["v3.2"]["line"]["verdicts"] == {"p080": "established", "p090": "success", "p120": "reached_base"}
    assert lc["v3.3"]["line"]["m_1d"] == lm["v3.3"]["line"]["m_1d"] == 21.0
    assert [h["point"] for h in d["must_not_success_matched"]["lx:w1/p120"]] == ["lx:w1/p120@coarse"]
    os.rename(jc, root / "l3v3p-w1")             # уровня нет ни в записях, ни в пути: точки без сетки — своя группа
    rc, d = run_rv(root, out, label="lx", extra=("--cases", f"lx={cases}"))
    assert rc == 0 and d["passed"], (d["checks"], d["problems"])
    r = d["runs"]["lx"]
    assert r["mesh_keys"] is True and r["meshes"] == {RV.MESH_NONE: 3, "medium": 2}
    assert sorted(r["wheels"]["w1"]) == ["p080", "p080@medium", "p090", "p090@medium", "p120"]
    assert sorted(r["lines_l3"]) == ["w1", "w1@medium"] and r["lines_l3"]["w1"]["mesh"] is None
    assert r["lines_l3"]["w1"]["v3.2"]["line"]["points"] == 3 and r["lines_l3"]["w1@medium"]["v3.2"]["line"]["points"] == 2
