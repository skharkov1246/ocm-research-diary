"""Тесты пакета AWS «линия SU2 на сетке medium у границы срыва» (make_jobs_su2_medium_stall.py) без AWS: точки r01 и их
метки, машины (процессы <= 61, одна волна в квоте 384 vCPU), правило включения r14 (< 15 долл. ожидаемо с потерями) и
верхняя граница пакета (< 60 долл.), пины sha256 по всей цепочке импорта, физика — как у плотной сетки 2942 (файлы и
l3_setup), строки снимка в сборке контейнера, проверка итога на машине (корректный Python, уровень medium, v3.2 и рядом v3.3),
срок и сторож не меньше оценки, срок SU2 — пересчётом формулы (с членом запусков x3), охват перепривязанной точки и границы
срыва, потолок раннера (min(итого журнала + 60, 2000) долл., строка CEIL исполняется без AWS, предел — при «итого» FIXTURE
1950), цепочка сведения без collect (merge --jobs); записанный файл задач — совпадает со сборкой (файл живого запуска — с
прежней сборкой потолка без предела), runner.py plan записан с кодом 0, прогноз раннера по r14 — рядом. Коммит снимка в сборочных тестах — FIXTURE; задания, журнал раннера, вердикт, замеры и
итог перепривязки — настоящие файлы ветки."""
import ast
import copy
import json
import os
import re
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

import make_jobs_su2_medium_stall as G  # noqa: E402

L3 = G.L3
FIXTURE_COMMIT = "f1c7f1c7" * 5          # FIXTURE: 40 знаков, в истории его нет


@pytest.fixture(scope="module")
def doc():
    orig = G.pin_commit
    G.pin_commit = lambda: FIXTURE_COMMIT
    try:
        return G.build()
    finally:
        G.pin_commit = orig


def test_r01_points_and_labels(doc):
    pts = [p for p in doc["input"]["points"] if p["stage"] == "r01_j131_c1"]
    assert sorted(p["pfrac"] for p in pts) == [1.0, 1.05, 1.08, 1.1, 1.12, 1.13, 1.14, 1.15]
    assert all(p["label"] == L3.point_label(p["pfrac"]) for p in pts)
    assert sorted(p["label"] for p in pts) == ["p100", "p105", "p108", "p110", "p112", "p113", "p114", "p115"]
    assert all(p["mesh_level"] == "medium" and p["iter_cap"] == 15000 for p in pts)
    # через машину: точки одной машины в линии не соседние (k, k + 4)
    line = sorted(p["pfrac"] for p in pts)
    for pk in doc["packs"]:
        if pk["stage"] == "r01_j131_c1":
            i, j = (line.index(x) for x in pk["pfracs"])
            assert len(pk["pfracs"]) == 2 and j - i == 4


def test_machines_one_wave_and_budget(doc):
    e = doc["estimate"]
    assert e["machines"] == len(doc["jobs"]) <= G.QUOTA_VCPU // G.VCPU == 6
    assert all(pk["procs"] <= G.PROCS_MAX for pk in doc["packs"])
    assert e["upper_bound_usd"] < G.TOTAL_MAX_USD
    assert e["usd_expected"][0] <= e["usd_expected"][1] <= e["usd_with_spot_losses"] + 1e-9
    assert doc["estimate"]["prices"]["max_price_region"] >= doc["estimate"]["prices"]["spot_max"] * 1.2
    assert "--regions eu-north-1" in doc["run_command"] and "--retries 3" in doc["run_command"]
    # потолок раннера: итого журнала + 60 долл. — повторы тоже не выходят за 60 долл. сверх журнала
    assert doc["run_command"].startswith(G.ceiling_command() + " && ") and '--ceiling "$CEIL"' in doc["run_command"]
    assert doc["ceiling"]["envelope_usd"] == G.TOTAL_MAX_USD == 60.0 and doc["ceiling"]["command"] == G.ceiling_command()
    assert "--vcpu-quota-per-region eu-north-1=384" in doc["plan_command"]
    assert "--branch claude/lucid-allen-yvps5d" in doc["plan_command"]


def test_packing_reason_recorded(doc):
    """Упаковка точек по машинам объяснена: по точке на машину — 14 машин, в волну входит 6."""
    assert "14 машин" in doc["_comment"] and "14 машин" in G.__doc__
    assert len(doc["input"]["points"]) == 14 and G.QUOTA_VCPU // G.VCPU == 6


def test_r14_decision_rule(doc, monkeypatch):
    d = doc["r14_decision"]
    assert d["include"] == all(d["checks"].values())
    assert d["checks"]["extra_expected_lt_max"] == (d["extra"]["usd_with_spot_losses"] < G.R14_MAX_USD)
    # условие цены — ожидаемая с потерями; верхняя граница одной попытки r14 записана рядом и названа в правиле
    assert d["cost_metric"] == "usd_with_spot_losses" and d["upper_bound_one_attempt_usd"] == d["extra"]["upper_bound_usd"]
    assert d["upper_bound_one_attempt_lt_max"] == (d["extra"]["upper_bound_usd"] < G.R14_MAX_USD)
    assert f"{d['extra']['upper_bound_usd']:g}" in d["rule"] and "одну попытку" in d["rule"]
    r14 = [p for p in doc["input"]["points"] if p["stage"] == "r14_j422_c2"]
    if d["include"]:
        assert sorted(p["pfrac"] for p in r14) == [0.8, 0.9, 1.0, 1.1, 1.15, 1.2]
    else:
        assert r14 == []
    # тот же расчёт при пороге FIXTURE 1 долл. — r14 не входит, машин 4
    monkeypatch.setattr(G, "R14_MAX_USD", 1.0)
    monkeypatch.setattr(G, "pin_commit", lambda: FIXTURE_COMMIT)
    d2 = G.build()
    assert not d2["r14_decision"]["include"] and d2["estimate"]["machines"] == 4
    assert {p["stage"] for p in d2["input"]["points"]} == {"r01_j131_c1"}


def test_pins_cover_import_chain():
    """Все модули ветки, которые импортирует цепочка l3_line_medium.py -> ... (и скрипты подпроцессов), — в пинах."""
    dirs = ["routes/gtu/platform/su2", "routes/gtu/platform/geom", "routes/gtu", "routes/gtu/frame3"]
    pinned, todo, seen, missing = set(G.PIN_CODE), [f for f in G.PIN_CODE if f.endswith(".py")], set(), set()
    while todo:
        f = todo.pop()
        if f in seen:
            continue
        seen.add(f)
        for n in ast.walk(ast.parse(open(G._p(f), encoding="utf-8").read())):
            names = ([a.name.split(".")[0] for a in n.names] if isinstance(n, ast.Import) else
                     [n.module.split(".")[0]] if isinstance(n, ast.ImportFrom) and n.module and n.level == 0 else [])
            for nm in names:
                for d in dirs:
                    p = f"{d}/{nm}.py"
                    if os.path.isfile(G._p(p)):
                        (todo.append(p) if p in pinned else missing.add((f, p)))
                        break
    assert not missing
    for script in ("routes/gtu/platform/geom/impeller.py", "routes/gtu/platform/geom/bl_build.py"):   # подпроцессы l3_line
        assert script in pinned


def test_defaults_snapshot_lines(doc):
    cs = doc["defaults"]["container_setup"]
    assert sum(1 for x in cs if FIXTURE_COMMIT in x) == 1
    chk = [x for x in cs if "sha256sum --check" in x]
    assert len(chk) == 1
    for f, h in doc["input"]["code_sha256"].items():
        assert f"{h} {f}" in chk[0]
    assert set(doc["input"]["code_sha256"]) == set(G.PIN_FILES)
    base = G.load(G.BASE)
    assert len(cs) == len(base["defaults"]["container_setup"])
    assert doc["defaults"]["instance_type"] == base["defaults"]["instance_type"]


def test_physics_same_as_midgrid(doc):
    ph = doc["physics"]
    assert ph["l3_setup_equal_midgrid"] and ph["criteria_version"] == "v3.2" and ph["criteria_alongside"] == "v3.3"
    assert ph["solver_commit"] == G.load(G.MIDGRID)["input"]["solver_commit"]
    pins = G.base_pins(G.load(G.BASE))
    assert all(pins[f] == G.sha_rel(f) for f in G.SAME_AS_MIDGRID)
    # порча FIXTURE: другой sha256 файла физики у основы — отказ
    bad = copy.deepcopy(G.load(G.BASE))
    i = next(k for k, x in enumerate(bad["defaults"]["container_setup"]) if "sha256sum --check" in x)
    bad["defaults"]["container_setup"][i] = bad["defaults"]["container_setup"][i].replace(pins[G.SAME_AS_MIDGRID[0]], "0" * 64)
    with pytest.raises(SystemExit):
        G.setup_check(bad)


def _verify_body(cmd):
    return cmd.split("<<'PYVERIFY'\n", 1)[1].split("\nPYVERIFY", 1)[0]


def test_commands_and_verify_block(doc):
    by = {pk["job"]: pk for pk in doc["packs"]}
    for j in doc["jobs"]:
        pk, c = by[j["name"]], j["command"]
        assert j["max_min"] == pk["max_min"] <= 720
        assert "l3_line_medium.py pack" in c and f"--stage {pk['stage']}" in c
        assert "--pfracs " + ",".join(f"{x:.2f}" for x in pk["pfracs"]) in c
        assert f"--np {pk['np']}" in c and f"--time-limit {pk['time_limit_s']}" in c
        assert f"--cases-sha {doc['input']['code_sha256'][G.CASES]}" in c
        assert c.rstrip().endswith('test "$rc" = 0') and "|| rc=$?" in c
        body = _verify_body(c)
        ast.parse(body)
        assert "'medium'" in body and "'v3.2'" in body and "'v3.3'" in body and "0.0166" in body
        assert f"< {pk['min_nodes_check']}" in body and pk["min_nodes_check"] >= 2 * pk["nodes_coarse"]
        for lab in pk["labels"]:
            assert f"('{lab}'," in body


def test_verify_block_on_fixture_outputs(doc, tmp_path):
    """Проверка итога на машине — на выводе FIXTURE: полный — код 0, без точки или на coarse — отказ."""
    import subprocess
    pk = doc["packs"][0]
    body = _verify_body(next(j["command"] for j in doc["jobs"] if j["name"] == pk["job"]))
    root = tmp_path / pk["out_dir"]
    root.mkdir()

    def write(level="medium", nodes=None, drop=None, pack_level=None):
        (root / "l3_pack_summary.json").write_text(json.dumps(
            {"stage": pk["stage"], "pfracs": pk["pfracs"],
             "mesh_info": {"level": pack_level or level, "NPOIN": nodes or pk["nodes_medium_estimate"][0],
                           "md5": "FIXTURE"}}))
        for lab, pf in zip(pk["labels"], pk["pfracs"]):
            (root / lab).mkdir(exist_ok=True)
            p = root / lab / "l3_point.json"
            if lab == drop:
                p.unlink(missing_ok=True)
                continue
            p.write_text(json.dumps({"stage": pk["stage"], "pfrac": pf, "mesh_level": level, "criteria_version": "v3.2",
                                     "verdict_v32": "established", "criteria_alongside": "v3.3", "verdict_v33": "success",
                                     "imb_tol": 0.0166, "p_out_Pa": 1.0, "m_wheel": 1.0, "pr_tt": 1.0,
                                     "iters_total": 15000, "seconds_total": 1.0}))

    def run():
        return subprocess.run([sys.executable, "-", str(tmp_path)], input=body, capture_output=True, text=True).returncode
    write()
    assert run() == 0
    write(level="coarse")
    assert run() != 0
    write(pack_level="coarse")                    # сетка пакета coarse, точки записаны как medium — отказ
    assert run() != 0
    write(nodes=pk["nodes_coarse"])
    assert run() != 0
    write(drop=pk["labels"][-1])
    assert run() != 0
    write()                                       # точка записана с другим pfrac — отказ
    lab = pk["labels"][0]
    rec = json.loads((root / lab / "l3_point.json").read_text())
    (root / lab / "l3_point.json").write_text(json.dumps(dict(rec, pfrac=rec["pfrac"] + 0.01)))
    assert run() != 0
    write()                                       # пакет medium, но одна точка записана на coarse — отказ (M3)
    rec = json.loads((root / lab / "l3_point.json").read_text())
    (root / lab / "l3_point.json").write_text(json.dumps(dict(rec, mesh_level="coarse")))
    assert run() != 0
    write()                                       # у точки нет mesh_level — отказ
    rec = json.loads((root / lab / "l3_point.json").read_text())
    (root / lab / "l3_point.json").write_text(json.dumps({k: v for k, v in rec.items() if k != "mesh_level"}))
    assert run() != 0
    write()                                       # остановка сроком не отказ: точка печатается, решает su2_reline
    rec = json.loads((root / lab / "l3_point.json").read_text())
    (root / lab / "l3_point.json").write_text(json.dumps(dict(rec, stopped_by_time=True)))
    r = subprocess.run([sys.executable, "-", str(tmp_path)], input=body, capture_output=True, text=True)
    assert r.returncode == 0 and "stopped_by_time True" in r.stdout and "estimate" in r.stdout


def test_ceiling_command_offline():
    """Строка CEIL исполняется без AWS (runner.py status читает журнал) и даёт «итого» журнала + 60 долл."""
    import subprocess
    r = subprocess.run(["bash", "-c", G.ceiling_command() + ' && echo "$CEIL"'], capture_output=True, text=True,
                       cwd=G.ROOT, timeout=120)
    st = subprocess.run([sys.executable, G._p(G.RUNNER), "status"], capture_output=True, text=True, cwd=G.ROOT, timeout=120)
    total = float(re.search(r"^итого ([0-9.]+) из", st.stdout, re.M).group(1))
    assert r.returncode == 0 and float(r.stdout.strip()) == pytest.approx(total + 60.0, abs=0.05)


def _ceil_with_total(cmd: str, total: float) -> float:
    """Строка CEIL на «итого» журнала FIXTURE: runner.py status заменён печатью строки итога (без журнала и AWS)."""
    import subprocess
    fake = cmd.replace(f"python3 {G.RUNNER} status", f"printf 'итого {total:.2f} из 2000.00, остаток 0 долл.\\n'")
    assert fake != cmd
    r = subprocess.run(["bash", "-c", fake + ' && echo "$CEIL"'], capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, r.stderr
    return float(r.stdout.strip())


def test_ceiling_capped_at_owner_fuse(doc):
    """CEIL = min(итого + 60, 2000): при «итого» журнала FIXTURE 1950 — 2000 (прежняя форма без предела дала бы 2010 —
    сверх предохранителя владельца), при 750,47 — 810,47; предел — --ceiling раннера по умолчанию (2000, 14.11.2026);
    правило говорит, что запас может вырасти, когда машины других прогонов закрываются дешевле своей границы."""
    assert _ceil_with_total(G.ceiling_command(), 1950.0) == 2000.0
    assert _ceil_with_total(G.ceiling_command(), 750.47) == pytest.approx(810.47)
    assert _ceil_with_total(G.ceiling_command(None), 1950.0) == pytest.approx(2010.0)      # прежняя форма — без предела
    src = open(G._p(G.RUNNER), encoding="utf-8").read()
    dflt = re.search(r'add_argument\("--ceiling", type=float, default=([0-9.]+)', src)
    assert dflt and float(dflt.group(1)) == G.CEILING_CAP_USD == 2000.0
    assert doc["ceiling"]["cap_usd"] == 2000.0 and "min(" in doc["ceiling"]["command"]
    assert doc["run_command"].startswith(G.ceiling_command() + " && ")
    rule = doc["ceiling"]["rule"]
    assert "min(" in rule and "может вырасти" in rule and "только строже" not in rule
    assert "только строже" in G.ceiling_rule(legacy=True)                     # прежняя редакция — неверная, только для --check


def test_time_limit_formula(doc):
    """Срок SU2 = потолок x C_sizing x узлы (верх) / np + запуски x (a + b x узлы) x LAUNCH_K_MEDIUM + 300 с, вверх до минуты
    — пересчёт по записанной модели времени, отдельно от генератора; член запусков с множителем x3 в сроке есть."""
    tm = doc["time_model"]
    cap = int(L3.load_setup(G._p(G.SETUP))["iter_cap"])
    a, b = G.MJ3.LAUNCH_S
    assert G.MJM.LAUNCH_K_MEDIUM == 3
    for pk in doc["packs"]:
        n_hi = pk["nodes_coarse"] * tm["ratio_hi"]
        launch = tm["launches_max"] * (a + b * n_hi) * G.MJM.LAUNCH_K_MEDIUM
        lim = cap * tm["C_sizing_us"] * 1e-6 * n_hi / pk["np"] + launch + 300
        assert pk["time_limit_s"] == int(-(-lim // 60) * 60), pk["job"]
        assert pk["time_limit_s"] >= cap * tm["C_sizing_us"] * 1e-6 * n_hi / pk["np"] + launch + 300
        assert launch > 600                       # без множителя запусков срок был бы короче больше чем на минуту


def test_time_limits_not_below_estimate(doc):
    for pk in doc["packs"]:
        assert pk["time_limit_s"] >= pk["run_min_expected"][1] * 60
        assert pk["max_min"] >= pk["machine_min_sizing"] >= pk["machine_min_expected"][1]
        assert pk["nodes_medium_estimate"][0] < pk["nodes_medium_estimate"][1]
    tm = doc["time_model"]
    assert tm["C_sizing_us"] >= tm["C_hi_us"] * G.C_SIZING_K - 0.01
    assert 3.5 < tm["ratio_lo"] < tm["ratio_hi"] < 4.5        # отношение узлов medium/coarse 8bd7


def test_coverage_of_relined_point_and_stall_edge(doc):
    c = doc["coverage_r01"]
    rel = G.load(G.RELINE)["wheels"]["r01_j131_c1"]
    assert c["relined_inside"] and c["stall_edge_inside"] and c["throttle_1d_inside"]
    assert c["throttle_1d_pfrac"] == round(rel["throttle_1d"]["point"]["pfrac"], 4)
    assert c["relined_pfrac"] == round(rel["relined"]["pfrac"], 4) and c["stall_edge_pfrac"] == rel["stall_edge"]["pfrac"]


def test_merge_commands_chain(doc):
    """Цепочка без collect (run --live сам кладёт последнюю попытку; collect без --attempt положил бы первую поверх):
    merge --jobs по файлу задач (снимок, ожидаемые пакеты и точки, _DONE.json), затем su2_reline.py --medium."""
    cmds = doc["merge"]["commands"]
    assert len(cmds) == 2 and not any(" collect " in c for c in cmds)
    assert "l3_line_medium.py merge" in cmds[0] and f"--jobs {G.REL_OUT}" in cmds[0] and "--expect" in cmds[0]
    assert "runs/<run_id>" in cmds[0] and "--setup" not in cmds[0]
    assert "su2_reline.py --medium" in cmds[1] and "--out" in cmds[1]
    note = doc["merge"]["note"]
    assert "--attempt N" in note and "summary.json" in note
    # пересборка — через «;»: код 1 у merge не останавливает su2_reline (merge_invalid пишет он), код цепочки — его код
    assert doc["merge"]["chain"] == "; ".join(doc["merge"]["commands"]) and " && " not in doc["merge"]["chain"]
    assert "до первого ненулевого кода" not in note and "не останавливает su2_reline.py --medium" in note
    assert "код цепочки — код su2_reline" in note and "--exclude-point" in note
    assert "справочное r14_j422_c2 с merge_invalid код не меняет" in note


def test_merge_chain_runs_reline_after_failed_merge(doc, tmp_path):
    """Семантика цепочки в bash: merge заменён на команду с кодом 1, su2_reline — на запись метки с кодом 0, 1 или 2.
    Пересборка («;»): su2_reline идёт и после кода 1 у merge, код цепочки — код su2_reline; прежняя редакция (&&) —
    su2_reline не идёт, код цепочки — код merge (FIXTURE)."""
    import subprocess
    cmds = doc["merge"]["commands"]
    sep = doc["merge"]["chain"][len(cmds[0]):len(doc["merge"]["chain"]) - len(cmds[1])]
    assert sep == "; "
    mark = tmp_path / "reline_ran_FIXTURE"

    def run(sep, merge_rc, reline_rc):
        if mark.exists():
            mark.unlink()
        chain = f"(exit {merge_rc}){sep}{{ touch {mark}; exit {reline_rc}; }}"
        return subprocess.run(["bash", "-c", chain], capture_output=True, text=True, timeout=30).returncode, mark.exists()
    for reline_rc in (0, 1):
        assert run(sep, 1, reline_rc) == (reline_rc, True)
        assert run(sep, 0, reline_rc) == (reline_rc, True)
    assert run(" && ", 1, 0) == (1, False)              # прежняя редакция: решение не пишется


def test_legacy_merge_block_matches_live_jobs_file():
    """Прежняя редакция (build(legacy=True)) — блок merge файла задач живого запуска: цепочка через && и прежняя заметка;
    файл не пересобирается (прогон идёт по нему), --check принимает его как прежнюю сборку."""
    if not os.path.isfile(G.OUT):
        pytest.skip("файл задач ещё не собран (второй коммит)")
    have = json.load(open(G.OUT, encoding="utf-8"))
    if have["input"]["source_commit"] != G.LIVE_UNCAPPED_COMMIT:
        pytest.skip("файл задач пересобран: прежней редакции нет")
    legacy = G.merge_block(have["merge"]["commands"], legacy=True)
    assert have["merge"] == legacy and have["merge"]["chain"] == " && ".join(have["merge"]["commands"])
    assert "до первого ненулевого кода" in have["merge"]["note"]
    new = G.merge_block(have["merge"]["commands"])
    assert new["commands"] == legacy["commands"] and new["chain"] == "; ".join(legacy["commands"])
    assert G.build(legacy=True)["merge"] == legacy


def test_committed_jobs_file():
    """Записанный файл задач — как сборка (кроме plan_check), plan записан без AWS с кодом 0, одна волна."""
    if not os.path.isfile(G.OUT):
        pytest.skip("файл задач ещё не собран (второй коммит)")
    have = json.load(open(G.OUT, encoding="utf-8"))
    pc = have["plan_check"]
    assert pc["exit_code"] == 0 and pc["machines"] == have["estimate"]["machines"] == len(have["jobs"])
    assert len(pc["waves"]) == 1 and pc["command"] == have["plan_command"]
    # прогноз раннера по r14 (сумма «новая» строк [бюджет]) записан рядом с двумя другими мерами цены r14
    if have["r14_decision"]["include"]:
        r14 = [v for k, v in pc["new_usd_by_job"].items() if "-r14-" in k]
        assert len(r14) == 2 and have["r14_decision"]["runner_plan_forecast_usd"] == round(sum(r14), 2)
        assert pc["new_usd_by_wheel"]["r14"] == have["r14_decision"]["runner_plan_forecast_usd"]
    assert have["input"]["source_commit"] == G.pin_commit()
    assert re.fullmatch(r"[0-9a-f]{40}", have["input"]["source_commit"])
    assert G.main(["--check"]) == 0
    # файл задач живого запуска собран до предела 2000: run_command и ceiling — в прежней форме (файл не пересобирается,
    # прогон идёт по нему); пересборка генератором запишет min(итого + 60, 2000)
    if have["input"]["source_commit"] == G.LIVE_UNCAPPED_COMMIT and "min(" not in have["run_command"]:
        assert have["run_command"].startswith(G.ceiling_command(None) + " && ")
        assert have["ceiling"]["rule"] == G.ceiling_rule(legacy=True) and "cap_usd" not in have["ceiling"]
        assert "min(" in G.build()["run_command"] and G.build()["ceiling"]["cap_usd"] == G.CEILING_CAP_USD
