"""Тесты уровня 3 SU2 v3 воронки (make_jobs_l23.py --l3-v3-probe / --l3-v3) без AWS: отбор (v3.3 по умолчанию, v3.2 флагом),
выбор колёс пробы, команды задач, сверка sha256 кода и входов (и полнота пинов по цепочке импорта), сторож и срок, смета (и
сценарий «до потолка»), ворота полного L3 (итог пробы на той же постановке, решения владельца), неизменность чужих файлов задач.
Итоги пробы и ссылки на решения в тестах придуманы (FIXTURE); отбор, задания и вердикт — настоящие файлы ветки."""
import ast
import hashlib
import json
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

import make_jobs_l23 as L  # noqa: E402

OTHER = ("jobs_l2.json", "jobs_l3.json", "funnel_budget.json", os.path.join("aws", "RUNS.json"))
DEC = ["--decision-threshold", "FIXTURE-решение-1", "--decision-mesh-medium", "FIXTURE-решение-2"]


def _sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest() if os.path.isfile(path) else None


@pytest.fixture(scope="module")
def wheels():
    return L.l3v3_wheels()


def test_selection_default_v33_and_v32_flag(wheels):
    sel = L.l3v3_selection()
    assert sel["key"] == L.L3V3_SELECT_DEFAULT == "v33" and sel["l3_key"] == "summary.l3.v33"
    res = json.load(open(L._p(L.L3V3_SELECT["v33"][0]), encoding="utf-8"))
    assert sel["variants"] == res["summary"]["l3"]["v33"] and sel["sha256"] == _sha(L._p(sel["path"]))
    cases = json.load(open(L._p(L.L3V3["cases"]), encoding="utf-8"))
    n_st = {v["key"]: len(v["stages"]) for v in cases["variants"]}
    assert {w["variant"] for w in wheels} == set(sel["variants"])
    assert len(wheels) == sum(n_st[k] for k in sel["variants"]) and len({w["stage"] for w in wheels}) == len(wheels)
    assert all(w["stage"] in L.L3V3_NODES and L.L3V3_NODES[w["stage"]] > 100000 for w in wheels)
    assert [w["rank"] for w in wheels] == sorted(w["rank"] for w in wheels)
    w32 = L.l3v3_wheels("v32")                                   # v3.2 — по флагу, для сравнения
    assert len(w32) == 18 and all(w["stage"] in L.L3V3_NODES for w in w32)
    assert [p["stage"] for p in L.l3v3_probe_pick(w32)] == ["r01_j131_c1", "r25_j1018_c1", "r10_j757_c2"]
    with pytest.raises(SystemExit):
        L.l3v3_selection("v99")


def test_probe_pick_rule(wheels):
    p = L.l3v3_probe_pick(wheels)
    assert len(p) == 3 and len({x["stage"] for x in p}) == 3
    top = min(wheels, key=lambda w: (w["rank"], w["stage_n"]))
    assert p[0]["stage"] == top["stage"] and top["rank"] == 1 and top["stage_n"] == 1
    assert p[1]["m1t"] == max(w["m1t"] for w in wheels if w["stage"] != p[0]["stage"])
    assert p[2]["b2_d2"] == min(w["b2_d2"] for w in wheels if w["stage"] not in (p[0]["stage"], p[1]["stage"]))
    # совпадение признаков — берётся следующее
    fake = [dict(stage="a", rank=1, stage_n=1, m1t=1.5, b2_d2=0.02), dict(stage="b", rank=2, stage_n=1, m1t=1.2, b2_d2=0.03),
            dict(stage="c", rank=3, stage_n=1, m1t=1.1, b2_d2=0.05)]                                  # FIXTURE
    assert [x["stage"] for x in L.l3v3_probe_pick(fake)] == ["a", "b", "c"]


def _imports(path):
    tree = ast.parse(open(path, encoding="utf-8").read())
    out = set()
    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            out |= {a.name.split(".")[0] for a in n.names}
        elif isinstance(n, ast.ImportFrom) and n.module and n.level == 0:
            out.add(n.module.split(".")[0])
    return out


def test_pins_cover_code_chain():
    """каждый модуль ветки, который задача исполняет (l3_line.py, его подпроцессы impeller.py, bl_build.py, run_case.py и всё, что они
    импортируют из папок su2, geom и routes/gtu), и шаблон конфигурации — в пинах sha256 первой строки container_setup"""
    sys.path.insert(0, os.path.join(L.GTU, "platform", "su2"))
    import l3_line as L3                                         # noqa: E402
    import run_case as RC                                        # noqa: E402
    dirs = [os.path.join(L.GTU, "platform", "su2"), os.path.join(L.GTU, "platform", "geom"), L.GTU]
    todo = [L3.__file__, L3.IMPELLER, L3.BL_BUILD, RC.__file__]
    seen = set()
    while todo:
        f = os.path.normpath(os.path.abspath(todo.pop()))
        if f in seen:
            continue
        seen.add(f)
        for m in _imports(f):
            for d in [os.path.dirname(f)] + dirs:
                c = os.path.join(d, m + ".py")
                if os.path.isfile(c):
                    todo.append(c)
                    break
    pinned = {os.path.normpath(L._p(f)) for f in L.L3V3_CODE}
    chain = {os.path.relpath(f, L.REPO) for f in seen}
    assert chain <= {os.path.relpath(f, L.REPO) for f in pinned}, sorted(chain - {os.path.relpath(f, L.REPO) for f in pinned})
    assert "routes/gtu/gtu_explore.py" in chain and "routes/gtu/platform/su2/criteria_v3.py" in chain
    assert os.path.normpath(RC.TEMPLATE) in pinned


@pytest.fixture(scope="module")
def probe(tmp_path_factory):
    before = {f: _sha(os.path.join(HERE, f)) for f in OTHER}
    out = tmp_path_factory.mktemp("l3") / "probe.json"
    assert L.main(["--l3-v3-probe", "--no-plan", "--out-l3", str(out)]) == 0
    after = {f: _sha(os.path.join(HERE, f)) for f in OTHER}
    assert before == after                                       # jobs_l2/l3, funnel_budget, RUNS не тронуты
    return json.load(open(out, encoding="utf-8"))


def test_probe_jobs_commands_and_pins(probe, wheels):
    p = L.l3v3_probe_pick(wheels)
    assert [w["stage"] for w in probe["wheels"]] == sorted((x["stage"] for x in p), key=[w["stage"] for w in wheels].index)
    assert len(probe["jobs"]) == 3 and {j["name"] for j in probe["jobs"]} == {f"l3v3p-{x['stage'].replace('_', '-')}" for x in p}
    assert probe["input"]["selection"]["key"] == "v33" and probe["input"]["selection"]["wheels"] == len(wheels)
    files = probe["input"]["code_sha256"]
    for f in L.L3V3_CODE + (L.L3V3["verdict"], L.L3V3["cases"]):
        assert files[f] == _sha(L._p(f)), f                      # пины — текущие файлы ветки
    chk = probe["defaults"]["container_setup"][0]
    assert "sha256sum --check --strict" in chk and all(f in chk for f in files)
    assert "install_su2.sh" in " ".join(probe["defaults"]["container_setup"])
    assert probe["defaults"]["fallback_types"] == [] and probe["defaults"]["instance_type"] == "c7a.16xlarge"
    for j in probe["jobs"]:
        c = j["command"]
        assert "routes/gtu/platform/su2/l3_line.py pack" in c
        assert f"--cases-sha {files[L.L3V3['cases']]}" in c and f"--setup-sha {files[L.L3V3['verdict']]}" in c
        assert "--pfracs 0.5,0.6,0.7,0.8,0.9,1,1.1,1.2" in c and "--np 7" in c and f"--job-max-min {j['max_min']}" in c
        assert "if [ $rc -eq 3 ] || [ $rc -eq 4 ]; then exit $rc; fi" in c
        assert j["max_min"] <= 720
    assert "оценки давления выхода" in probe["input"]["pfracs_about"]


def test_probe_times_and_estimate(probe, wheels):
    vd = json.load(open(L._p(L.L3V3["verdict"]), encoding="utf-8"))
    cap, csz = vd["l3_setup"]["iter_cap"], vd["time_model"]["C_sizing_us"]
    c_cap = vd["time_model"]["C_us_first_order_success"][1]
    for pk in probe["packs"]:
        assert pk["nodes"] == L.L3V3_NODES[pk["stage"]]
        assert pk["time_limit_s"] >= cap * csz * 1e-6 * pk["nodes"] / L.L3V3_NP        # срок не режет потолок итераций
        assert pk["max_min"] * 60 > pk["time_limit_s"] + 15 * 60                       # сторож > срока + загрузка и сборка
        assert pk["run_min_expected"][0] <= pk["run_min_expected"][1] < pk["run_min_at_cap"] < pk["run_min_at_cap_sizing"]
        assert pk["run_min_at_cap"] >= cap * c_cap * 1e-6 * pk["nodes"] / L.L3V3_NP / 60  # точка у помпажа до потолка
        assert pk["machine_min_expected"][1] < pk["machine_min_at_cap"] < pk["max_min"]   # и это внутри сторожа
    e = probe["estimate"]
    assert e["launch"]["regions"] == ["eu-north-1"] and e["launch"]["retries"] == 3
    assert e["points"] == 24 and e["jobs"] == 3
    assert 0 < e["usd_expected"]["total"][0] <= e["usd_expected"]["total"][1] < e["at_cap"]["usd"] < e["upper_bound_usd"]
    assert e["machine_hours"]["expected"][1] < e["at_cap"]["machine_hours"]
    assert e["wall_clock_h"] < e["at_cap"]["wall_clock_h"]
    assert e["upper_bound_usd_all_retries"] == pytest.approx(e["upper_bound_usd"] * 4, abs=0.25)        # оба округлены до 0,1
    assert e["ledger"]["since"] == L.L3V3_LEDGER[0] and e["ledger"]["until"] == L.L3V3_LEDGER[1]
    f = probe["full_l3_preview"]
    assert f["jobs"] == len(wheels) and f["estimate"]["points"] == 8 * len(wheels)
    assert f["estimate"]["at_cap"]["usd"] > f["estimate"]["usd_expected"]["total"][1]
    g = probe["gates"]["etalon_v32"]                             # ворота шага 0.5 — по v3.2 (порог от эталона)
    assert g["ok"] is None and "v32.gate.ok" in g["check"] and "imbalance_rows_le_tol" in g["check"] and "1,66 %" in g["check"]
    assert "etalon_v31" not in probe["gates"] and "reached_base" in g["v31_result"] and "rows_within_tol True" in g["expected"]
    assert probe["verdict_fitness"]["full_l3"] is False and probe["verdict_fitness"]["gates_full_l3"]
    assert probe["setup"]["combo"] == "c06" and probe["setup"]["launches_max"] == 17
    assert "l3_line.py merge" in probe["merge"]["command"] and L.L3V3["probe_results"] in probe["merge"]["command"]


def test_l3_consumers_use_criteria_v32(probe):
    """Порог дисбаланса и критерии в файле задач и в решении владельца для полного L3 — v3.2 (из вердикта и criteria_v3)."""
    sys.path.insert(0, os.path.join(L.GTU, "platform", "su2"))
    import criteria_v3 as C3                                     # noqa: E402
    vd = json.load(open(L._p(L.L3V3["verdict"]), encoding="utf-8"))
    tol = C3.CRIT_V32["imb_tol"]
    assert tol == 0.0166 and vd["l3_setup"]["criteria_thresholds"]["imb_tol"] == tol
    s = probe["setup"]
    assert s["imb_tol"] == tol and s["criteria_version"] == "v3.2" and "evaluate_run_v32" in s["criteria"]
    assert s["imb_tol_provenance"]["raw"] == pytest.approx(0.0166243) and s["imb_tol_provenance"]["factor"] == 1.1
    assert s["imb_tol_provenance"]["etalon_run"] == "20261204T031346Z-7edd"
    assert s["imb_tol_provenance"]["rows"] == {"1": 0.009759, "2": 0.015113}           # выгрузка шага 0.5 (f3d6d16)
    assert "втором окне (день)" in s["imb_tol_provenance"]["decision"] and "утрен" not in s["imb_tol_provenance"]["decision"]
    assert "v3.2" in probe["probe"]["pass_rule"] and "1,66 %" in probe["probe"]["checks_not"]
    what = {k: w for k, _, w in L.L3V3_DECISIONS}["threshold"]
    assert f"{tol * 100:.2f}".replace(".", ",") + " %" in what and "v3.2" in what and "1,5 %" in what
    assert "1,66 %" in probe["verdict_fitness"]["gates_full_l3"]["owner"]


def _probe_ok(wheels, **over):
    """FIXTURE итог пробы, проходящий ворота: текущие вердикт и задания, колёса пробы по текущему отбору"""
    vsha, csha = _sha(L._p(L.L3V3["verdict"])), _sha(L._p(L.L3V3["cases"]))
    st = [p["stage"] for p in L.l3v3_probe_pick(wheels)]
    d = {"passed": True, "missing": [], "problems": [], "setup_sha256": vsha, "cases_sha256": csha, "expected": st,
         "wheels": {s: {"probe": {"pass": True}, "setup_sha256": vsha, "cases_sha256": csha} for s in st}}
    d.update(over)
    return d


def test_full_l3_gates(tmp_path, wheels):
    out = tmp_path / "full.json"
    pr = tmp_path / "probe.json"

    def run(doc, extra=DEC):
        if doc is not None:
            json.dump(doc, open(pr, "w", encoding="utf-8"))
        return L.main(["--l3-v3", "--no-plan", "--probe-results", str(pr), "--out-l3", str(out)] + list(extra))

    with pytest.raises(SystemExit, match="нет итога пробы"):
        run(None)
    with pytest.raises(SystemExit, match="решение владельца"):                   # без решений владельца — отказ
        run(_probe_ok(wheels), extra=[])
    with pytest.raises(SystemExit, match="--decision-mesh-medium"):
        run(_probe_ok(wheels), extra=DEC[:2])
    bad = _probe_ok(wheels)
    bad.pop("passed")                                            # нет passed — не открывает (passed is True, а не «не False»)
    for doc, why in ((bad, "passed"), (_probe_ok(wheels, passed="yes"), "passed"),
                     (_probe_ok(wheels, passed=False, missing=["r14_j422_c2"]), "passed"),
                     (_probe_ok(wheels, setup_sha256="0" * 64), "постановка пробы"),             # FIXTURE: вердикт пересобран
                     (_probe_ok(wheels, cases_sha256="0" * 64), "задания пробы"),                # FIXTURE
                     (_probe_ok(wheels, expected=["r01_j131_c1", "r25_j1018_c1", "r10_j757_c2"]), "колёса пробы")):
        with pytest.raises(SystemExit, match=why):
            run(doc)
    w_bad = _probe_ok(wheels)
    s0 = next(iter(w_bad["wheels"]))
    w_bad["wheels"][s0]["setup_sha256"] = "0" * 64                                                 # FIXTURE
    with pytest.raises(SystemExit, match="не на текущих"):
        run(w_bad)
    assert not out.exists()
    assert run(_probe_ok(wheels)) == 0
    d = json.load(open(out, encoding="utf-8"))
    assert len(d["jobs"]) == len(wheels) and d["gates"]["probe"]["ok"] is True
    assert all(g["ok"] and g["decision"].startswith("FIXTURE") for g in d["gates"]["owner"].values())
    assert set(d["gates"]["owner"]) == {"threshold", "mesh_medium"}
    assert "1,66 %" in d["gates"]["owner"]["threshold"]["what"] and d["setup"]["imb_tol"] == 0.0166
    assert all(j["name"].startswith("l3v3-") for j in d["jobs"])
    with pytest.raises(SystemExit):
        L.main(["--l3-v3", "--l3-v3-probe", "--no-plan"])


def test_committed_probe_file_is_current(wheels):
    """jobs_l3_v3_probe.json в ветке: plan код 0, пины sha256 совпадают с текущими файлами (иначе задача откажет на машине), отбор и
    колёса пробы — по текущему итогу уровня 2 (иначе пересобрать --l3-v3-probe)."""
    path = os.path.join(HERE, L.L3V3["out_probe"])
    d = json.load(open(path, encoding="utf-8"))
    assert d["plan_check"]["exit_code"] == 0 and d["gates"]["plan"]["ok"] is True
    e = d["estimate"]                                            # граница по MaxPrice раннера не выше границы с запасом
    assert 0 < e["plan_max_price_usd_h"] <= float(e["upper_bound_rule"].split("регионам ")[1].split()[0])
    assert e["usd_expected"]["total"][1] < e["upper_bound_usd_plan_maxprice"] <= e["upper_bound_usd"]
    for f, h in d["input"]["code_sha256"].items():
        assert _sha(L._p(f)) == h, f
    sel = L.l3v3_selection(d["input"]["selection"]["key"])
    assert d["input"]["selection"]["variants"] == sel["variants"]
    assert [p["stage"] for p in d["probe"]["picked"]] == [p["stage"] for p in L.l3v3_probe_pick(L.l3v3_wheels(sel["key"]))]
