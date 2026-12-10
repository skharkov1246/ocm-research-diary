"""Тесты уровня 3 SU2 v3 воронки (make_jobs_l23.py --l3-v3-probe / --l3-v3) без AWS: отбор (v3.3 по умолчанию, v3.2 флагом),
выбор колёс пробы, команды задач, сверка sha256 кода и входов (и полнота пинов по цепочке импорта), сторож и срок, смета (и
сценарий «до потолка»), ворота полного L3 (итог пробы на той же постановке, решения владельца), неизменность чужих файлов задач;
задания уровня 3 с правилом запаса по запиранию (--l3-choke-cases): угол атаки, расход 1D внутри предсказанной линии, оба сечения
входа, отказ throat_choke (вход мал - пересчёт уровня 1, в задачи не идёт), передача в impeller.py, ворота l3ch_check и отказы
сборщика; отбор v3.4 choke (--l3-v34-select, --l3-select v34): все колёса отбора проходят правило, отказы переписи повторяются,
отбор - правило v3.3 по записанной переписи (дважды одинаково), входы сверены по sha256, задания отбора совпадают со сборкой и с
заданиями v3.3 у общих колёс, полный L3 v3.4 открывается пробой на заданиях v3.3 только при тех же записях колёс пробы.
Итоги пробы, ссылки на решения и порча заданий в тестах придуманы (FIXTURE); отбор, задания и вердикт — настоящие файлы ветки."""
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
    f = probe["full_l3_preview"]                                 # превью полного L3 - без колёс с отказом правила запирания
    ref = [w["stage"] for w in wheels if w["stage"] in REFUSED]
    assert f["refused_throat_choke"] == ref and len(ref) == 3 and "пересчёт уровня 1" in f["gate"]
    assert f["jobs"] == len(wheels) - len(ref) and f["estimate"]["points"] == 8 * f["jobs"]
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


PROBE_0199 = ["r01_j131_c1", "r25_j1018_c1", "r14_j422_c2"]       # колёса пробы 0199 по правилу (запирание 0,925–0,985 расчётного)
REFUSED = ["r08_j2187_c1", "r04_j3_c1", "r46_j764_c1"]           # запирающему сечению не хватает раскрытия до -8 град (README)


def _cases():
    return json.load(open(L._p(L.L3V3["cases"]), encoding="utf-8"))


def _stage(doc, sid):
    return next(s for v in doc["variants"] for s in v["stages"] if s["id"] == sid)


def test_choke_cases_rule_and_wheels(wheels):
    """задания уровня 3: объединение отборов v3.3 и v3.2, ступени - как в заданиях L2 v3.1 плюс угол атаки по правилу; запас по
    запиранию (наименьший по сечениям входа) >= K у обоих сечений, угол в [CHOKE_INC_MIN, 0], 0 - только если запаса хватало;
    расход одномерной модели внутри предсказанной линии и при худшей ошибке модели (запирание x (1 - CHOKE_TOL) > расход);
    колёса без запаса и при CHOKE_INC_MIN - отказ throat_choke, без угла; колёса пробы - те же, что у 0199, и не в отказе"""
    I, CC = L._geom_mods()
    d = _cases()
    assert L.L3V3["cases"] == L.L3CH["out"] and d["source"]["path"] == L.L3CH["src"] and d["date"] == L.L3CH["date"]
    assert d["source"]["sha256"] == _sha(L._p(L.L3CH["src"])) and d["choke_rule"]["K"] == I.CHOKE_K == 1.04
    assert d["choke_rule"]["model"] == I.CHOKE_MODEL and d["choke_rule"]["B"] == I.CHOKE_B
    keys, sels = [], L.l3ch_selects()
    assert sels == (["v33", "v32"], L.L3CH["out"]) and set(d["selection"]) == {"v33", "v32"}       # v34 - свой файл заданий
    for k in sels[0]:
        keys += [v for v in L.l3v3_selection(k)["variants"] if v not in keys]
    assert [v["key"] for v in d["variants"]] == keys and d["n_variants"] == 11 and d["n_stages"] == 22
    src = {s["id"]: s for v in json.load(open(L._p(L.L3CH["src"]), encoding="utf-8"))["variants"] for s in v["stages"]}
    opened = zero = 0
    for v in d["variants"]:
        for s in v["stages"]:
            c = s["choke"]
            if c.get("refused"):
                assert s["id"] in REFUSED and c["refused"]["code"] == "throat_choke" and "-8" in c["refused"]["reason"]
                assert s["args"] == src[s["id"]]["args"] and "incidence" not in s["args"]
                assert c["margin_at_zero_incidence"] < c["margin_at_inc_min"] < I.CHOKE_K
                continue
            a = dict(s["args"])
            inc = a.pop("incidence")
            assert a == src[s["id"]]["args"] and s["meanline"] == src[s["id"]]["meanline"]
            assert I.CHOKE_INC_MIN <= inc <= 0.0 and round(inc, 2) == inc and c["incidence_deg"] == inc
            assert c["margin"] >= I.CHOKE_K and c["m_choke"] == pytest.approx(c["margin"] * a["m"], rel=1e-12)
            assert all(x["margin"] >= I.CHOKE_K for x in c["sections"].values()) and set(c["sections"]) == {"main", "split"}
            assert c["m_choke"] == pytest.approx(c["sections"][c["limit"]]["m_choke"], rel=1e-12)
            assert c["m_choke"] * (1 - I.CHOKE_TOL) > a["m"], s["id"]        # расход 1D внутри линии и при худшей ошибке
            assert (inc == 0.0) == (c["margin_at_zero_incidence"] >= I.CHOKE_K)
            if inc < 0.0:
                opened += 1
                assert c["margin"] < I.CHOKE_K + 0.005                       # раскрыто не больше нужного
            else:
                zero += 1
    sm = d["summary"]
    assert sorted(d["refused"]) == sorted(REFUSED) and sm["refused"] == 3 and (sm["opened"], sm["at_zero_incidence"]) == (opened, zero)
    assert opened + zero + 3 == 22 and sm["limit"] == {"split": 19}
    assert [p["stage"] for p in L.l3v3_probe_pick(wheels)] == PROBE_0199 and not set(PROBE_0199) & set(REFUSED)
    ok = [s["id"] for v in d["variants"] for s in v["stages"] if s["id"] not in REFUSED]
    assert L.l3ch_check(d, ok) == []
    assert L.l3ch_refused(d) == {s: _stage(d, s)["choke"]["refused"] for s in REFUSED}


def test_choke_cases_probe_wheels_were_choked_and_now_open():
    """колёса пробы: в 0199 запирание SU2 ниже расхода 1D; с правилом предсказанное запирание (та же калибровка) - выше"""
    I, CC = L._geom_mods()
    cal = json.load(open(L._p(L.L3CH["calibration"]), encoding="utf-8"))
    d = _cases()
    for sid in PROBE_0199:
        w, c = cal["wheels"][sid], _stage(d, sid)["choke"]
        assert w["m_su2_over_1d"] < 1.0 and c["margin_at_zero_incidence"] == pytest.approx(w["pred_margin_1d"], rel=1e-9)
        assert c["incidence_deg"] < 0.0 and c["margin"] >= I.CHOKE_K


def test_l3_line_passes_incidence_to_impeller(tmp_path):
    """l3_line.impeller_argv передаёт угол атаки; impeller.py по этой команде (без сетки) даёт записанный запас"""
    import subprocess
    sys.path.insert(0, os.path.join(L.GTU, "platform", "su2"))
    import l3_line as L3                                         # noqa: E402
    assert "incidence" in L3.IMPELLER_KEYS
    st = L3.load_stage(L._p(L.L3V3["cases"]), "r25_j1018_c1")
    a = L3.impeller_argv(st, str(tmp_path))
    assert a.count("--incidence") == 1 and float(a[a.index("--incidence") + 1]) == st["args"]["incidence"] < 0.0
    r = subprocess.run(a + ["--no-mesh"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-500:]
    ch = json.load(open(tmp_path / "impeller_custom_coarse.json", encoding="utf-8"))["choke"]
    assert ch["incidence_deg"] == st["args"]["incidence"] and ch["margin"] == pytest.approx(st["choke"]["margin"], rel=1e-9)
    st0 = L3.load_stage(L._p(L.L3CH["src"]), "r25_j1018_c1")          # задания L2 без угла - ключа нет (как раньше)
    assert "--incidence" not in L3.impeller_argv(st0, str(tmp_path))


def test_choke_gate_refuses_tampered(tmp_path, monkeypatch):
    d = _cases()

    def bad(mut, stages=PROBE_0199):
        x = json.loads(json.dumps(d))
        mut(x)
        return " | ".join(L.l3ch_check(x, stages))

    def drop_inc(x):
        s = _stage(x, "r25_j1018_c1")                                        # FIXTURE: угол сброшен в 0
        s["args"]["incidence"] = 0.0
        s["choke"]["incidence_deg"] = 0.0

    assert "нет блока choke_rule" in bad(lambda x: x.pop("choke_rule"))
    assert "choke_rule.B" in bad(lambda x: x["choke_rule"].update(B=0.1))                                     # FIXTURE
    assert "choke_rule.K" in bad(lambda x: x["choke_rule"].update(K=1.0))                                     # FIXTURE
    assert "choke_rule.calibration_sha256" in bad(lambda x: x["choke_rule"].update(calibration_sha256="0" * 64))  # FIXTURE
    assert "исходные задания" in bad(lambda x: x["source"].update(sha256="0" * 64))                            # FIXTURE
    assert "нет args.incidence" in bad(lambda x: _stage(x, "r14_j422_c2")["args"].pop("incidence"))
    msg = bad(drop_inc)
    assert "r25_j1018_c1: запас по запиранию" in msg and "< 1.04" in msg and "пересчётом" in msg
    assert "пересчётом" in bad(lambda x: _stage(x, "r01_j131_c1")["choke"].update(margin=1.2))                # FIXTURE
    assert "incidence_deg" in bad(lambda x: _stage(x, "r01_j131_c1")["choke"].update(incidence_deg=-9.0))     # FIXTURE
    assert "нет в заданиях" in bad(lambda x: None, ["r99_j0_c1"])                                             # FIXTURE
    assert "отказ правила запаса по запиранию (throat_choke)" in bad(lambda x: None, ["r04_j3_c1"])
    assert "кроме incidence" in bad(lambda x: _stage(x, "r14_j422_c2")["args"].update(nu=0.5))                 # FIXTURE
    assert "choke_rule.model" in bad(lambda x: x["choke_rule"].update(model="main"))                          # FIXTURE
    p = tmp_path / "cases.json"                                  # файл задач на испорченных заданиях не собирается
    x = json.loads(json.dumps(d))
    x["choke_rule"]["B"] = 0.1                                                                                 # FIXTURE
    json.dump(x, open(p, "w", encoding="utf-8"), ensure_ascii=False)
    monkeypatch.setitem(L.L3V3, "cases", str(p))
    with pytest.raises(SystemExit, match="ворота запирания"):
        L.main(["--l3-v3-probe", "--no-plan", "--out-l3", str(tmp_path / "probe.json")])
    assert not (tmp_path / "probe.json").exists()


def test_choke_cases_builder_guards(tmp_path, monkeypatch):
    out = tmp_path / "c.json"
    src = json.load(open(L._p(L.L3CH["src"]), encoding="utf-8"))
    x = json.loads(json.dumps(src))
    next(v for v in x["variants"] if v["key"] == "r14_j422")["stages"][0]["args"]["incidence"] = -1.0       # FIXTURE
    p = tmp_path / "src_inc.json"
    json.dump(x, open(p, "w", encoding="utf-8"), ensure_ascii=False)
    monkeypatch.setitem(L.L3CH, "src", str(p))
    with pytest.raises(SystemExit, match="уже есть incidence"):
        L.main(["--l3-choke-cases", "--out-l3", str(out)])
    x = json.loads(json.dumps(src))
    x["variants"] = [v for v in x["variants"] if v["key"] != "r25_j1018"]                                     # FIXTURE
    p2 = tmp_path / "src_miss.json"
    json.dump(x, open(p2, "w", encoding="utf-8"), ensure_ascii=False)
    monkeypatch.setitem(L.L3CH, "src", str(p2))
    with pytest.raises(SystemExit, match="нет вариантов отбора"):
        L.main(["--l3-choke-cases", "--out-l3", str(out)])
    monkeypatch.setitem(L.L3CH, "calibration", "routes/gtu/platform/geom/FIXTURE_missing.json")
    with pytest.raises(SystemExit, match="нет калибровки"):
        L.l3ch_rule()
    assert not out.exists()
    with pytest.raises(SystemExit):
        L.main(["--l3-choke-cases", "--l3-v3-probe"])


def test_committed_choke_cases_are_current(tmp_path):
    """aws/l3_v3/l3_cases_KV-3_m3900_choke.json в ветке совпадает со сборкой текущим кодом (иначе --l3-choke-cases)"""
    I, CC = L._geom_mods()
    out = tmp_path / "cases.json"
    assert L.main(["--l3-choke-cases", "--l3-workers", "4", "--out-l3", str(out)]) == 0      # пул процессов - тот же итог
    assert CC._close(json.load(open(out, encoding="utf-8")), _cases()) == []
    # файл закреплён sha256 в задачах пробы L3 на AWS: сборка обязана совпасть побайтно, а не с допуском
    assert hashlib.sha256(out.read_bytes()).hexdigest() == L._sha_rel(L.L3V3["cases"])


def _probe_ok(wheels, **over):
    """FIXTURE итог пробы, проходящий ворота: текущие вердикт и задания, колёса пробы по текущему отбору"""
    vsha, csha = _sha(L._p(L.L3V3["verdict"])), _sha(L._p(L.L3V3["cases"]))
    st = [p["stage"] for p in L.l3v3_probe_pick(wheels)]
    d = {"passed": True, "missing": [], "problems": [], "setup_sha256": vsha, "cases_sha256": csha, "expected": st,
         "wheels": {s: {"probe": {"pass": True}, "setup_sha256": vsha, "cases_sha256": csha} for s in st}}
    d.update(over)
    return d


def test_full_l3_gates(tmp_path, wheels, monkeypatch):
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
    with pytest.raises(SystemExit, match="throat_choke"):        # колёса отбора с отказом правила запирания - полный L3 не собрать
        run(_probe_ok(wheels))
    assert not out.exists()
    monkeypatch.setattr(L, "l3ch_check", lambda doc, stages: [])  # FIXTURE: ворота запирания открыты (после пересчёта уровня 1)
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


# --------------------------------------------------------------------------- отбор v3.4 choke
V34 = ["r01_j131", "r11_j3147", "r26_j53", "r45_j93", "r21_j428", "r50_j484", "r14_j422", "r25_j1018"]
V34_REPLACED = {"r08_j2187": "r11_j3147", "r04_j3": "r45_j93", "r46_j764": "r50_j484"}   # выбыл (отказ колеса) -> вошёл


def _sel34():
    return json.load(open(L._p(L.L3V34["select"]), encoding="utf-8"))


def test_v34_selection_file():
    """файл отбора v3.4: входы - текущие (sha256), правило запаса - текущее; отбор - правило v3.3 по записанной переписи, дважды
    одинаково; все колёса отбора прошли правило (запас >= K, угол в [CHOKE_INC_MIN, 0]); выбыли ровно 3 варианта отбора v3.3 с
    отказом колеса, каждого заменил следующий того же архетипа; у колёс, общих с заданиями v3.3, перепись = задания (тот же путь)"""
    I, CC = L._geom_mods()
    d = _sel34()
    assert L.l3v34_check(d) == []
    sel = L.l3v3_selection("v34")
    assert sel["variants"] == d["summary"]["l3"]["v34"] == V34 and sel["sha256"] == _sha(L._p(L.L3V34["select"]))
    assert d["base"]["sha256"] == _sha(L._p(L.L3V3_SELECT["v33"][0])) and d["base"]["variants"] == L.l3v3_selection("v33")["variants"]
    assert d["source"] == dict(path=L.L3CH["src"], sha256=_sha(L._p(L.L3CH["src"]))) and d["choke_rule"] == L.l3ch_rule()
    rows, vk = L._l3v34_rows(L.l3v3_selection("v33"))
    ok = {x["key"]: x["passed"] for x in d["variants"]}
    assert L.l3v34_pick(rows, vk, ok) == L.l3v34_pick(rows, vk, dict(ok)) == V34                    # детерминированно
    assert (d["n_variants"], d["n_wheels"], d["n_choke_pass"], d["n_v33_pass"]) == (50, 99, 37, 37)
    assert d["n_v33_and_choke_pass"] == sum(1 for r in rows if r[vk]["pass"] and ok[r["key"]]) == 27
    by = {x["key"]: x for x in d["variants"]}
    for k in V34:
        assert by[k]["passed"] and by[k]["v33_pass"] and by[k]["in_v34"]
        for w in by[k]["wheels"]:
            assert w["passed"] and w["margin"] >= I.CHOKE_K and I.CHOKE_INC_MIN <= w["incidence_deg"] <= 0.0
            assert (w["incidence_deg"] == 0.0) == (w["margin_at_zero_incidence"] >= I.CHOKE_K)
    l3 = d["summary"]["l3"]
    assert {r["out"]: r["in"] for r in l3["replaced"]} == V34_REPLACED
    assert l3["kept"] == [k for k in d["base"]["variants"] if k not in V34_REPLACED] and len(l3["kept"]) == 5
    for r in l3["replaced"]:
        assert r["refused"] == [w["id"] for w in by[r["out"]]["wheels"] if not w["passed"]] and len(r["refused"]) == 1
        assert by[r["in"]]["arch"] == by[r["out"]]["arch"] == r["arch"] and r["rank_l1_in"] > r["rank_l1_out"]
        between = [x for x in d["archetypes"][r["arch"]] if r["rank_l1_out"] < x["rank_l1"] < r["rank_l1_in"]]
        assert [x["key"] for x in between] == [x["key"] for x in r["skipped"]]
        assert all(x["in_v34"] or not (x["v33_pass"] and x["choke_pass"]) for x in between)    # пропущен - не прошёл или уже в отборе
    assert all(len(v) <= 2 for v in ({a: [k for k in V34 if by[k]["arch"] == a] for a in l3["arch_v34"]}).values())
    base = {s["id"]: s["choke"] for v in _cases()["variants"] for s in v["stages"]}
    n = 0
    for x in d["variants"]:
        for w in x["wheels"]:
            if w["id"] not in base:
                continue
            n += 1
            c = base[w["id"]]
            if c.get("refused"):
                assert not w["passed"] and w["margin_at_inc_min"] == c["margin_at_inc_min"] and w["reason"] == c["refused"]["reason"]
            else:
                assert w["passed"] and (w["incidence_deg"], w["margin"], w["limit"]) == (c["incidence_deg"], c["margin"], c["limit"])
            assert w["margin_at_zero_incidence"] == c["margin_at_zero_incidence"]
    assert n == 22
    bad = json.loads(json.dumps(d))
    next(x for x in bad["variants"] if x["key"] == "r08_j2187")["passed"] = True                          # FIXTURE: порча
    assert "проход варианта" in " | ".join(L.l3v34_check(bad))
    bad = json.loads(json.dumps(d))
    bad["base"]["sha256"] = "0" * 64                                                                      # FIXTURE
    assert "базовый итог L2" in " | ".join(L.l3v34_check(bad))


def test_v34_refusals_recomputed():
    """каждое колесо переписи с отказом throat_choke (14 колёс 13 вариантов) - пересчёт тем же путём (_l3ch_stage), 4 процесса:
    отказ и числа те же, что записаны; варианты отбора v3.4 среди них нет"""
    d = _sel34()
    src = {s["id"]: s for v in json.load(open(L._p(L.L3CH["src"]), encoding="utf-8"))["variants"] for s in v["stages"]}
    ref = [(x["key"], w) for x in d["variants"] for w in x["wheels"] if not w["passed"]]
    assert len(ref) == 14 and len({k for k, _ in ref}) == 13 and not {k for k, _ in ref} & set(V34)
    out = L._l3ch_map([src[w["id"]] for _, w in ref], workers=4)
    for (k, w), (s, err) in zip(ref, out):
        assert err is None and s["choke"]["refused"]["code"] == "throat_choke" == w["refused"]
        c = s["choke"]
        assert (c["margin_at_zero_incidence"], c["margin_at_inc_min"], c["limit_at_inc_min"], c["refused"]["reason"]) == \
            (w["margin_at_zero_incidence"], w["margin_at_inc_min"], w["limit_at_inc_min"], w["reason"])


def test_committed_v34_cases_are_current(tmp_path):
    """aws/l3_v3/l3_cases_KV-3_m3900_v34_choke.json = сборка текущим кодом (4 процесса); все 16 колёс без отказа, ворота l3ch_check
    открыты; записи колёс, общих с заданиями v3.3, совпадают; угол и запас - как в переписи; узлы сетки замерены, проба по
    правилу - те же 3 колеса, что у заданий v3.3"""
    I, CC = L._geom_mods()
    out = tmp_path / "v34.json"
    assert L.main(["--l3-choke-cases", "--l3-select", "v34", "--l3-workers", "4", "--out-l3", str(out)]) == 0
    d = json.load(open(L._p(L.L3V34["cases"]), encoding="utf-8"))
    assert CC._close(json.load(open(out, encoding="utf-8")), d) == []
    assert L.l3v3_cases("v34") == L.L3V34["cases"] == L.l3ch_selects("v34")[1] and L.l3v3_cases("v33") == L.L3V3["cases"]
    assert [v["key"] for v in d["variants"]] == V34 and list(d["selection"]) == ["v34"] and d["refused"] == []
    assert d["selection"]["v34"]["sha256"] == _sha(L._p(L.L3V34["select"])) and d["source"] == _cases()["source"]
    ids = [s["id"] for v in d["variants"] for s in v["stages"]]
    assert len(ids) == 16 and L.l3ch_check(d, ids) == []
    base = {s["id"]: s for v in _cases()["variants"] for s in v["stages"]}
    scan = {w["id"]: w for x in _sel34()["variants"] for w in x["wheels"]}
    shared = [i for i in ids if i in base]
    assert len(shared) == 10 and all(_stage(d, i) == base[i] for i in shared)
    for i in ids:
        c = _stage(d, i)["choke"]
        assert c["margin"] >= I.CHOKE_K and (c["incidence_deg"], c["margin"], c["limit"]) == \
            (scan[i]["incidence_deg"], scan[i]["margin"], scan[i]["limit"])
    w = L.l3v3_wheels("v34")
    assert [x["stage"] for x in w] == ids and all(L.L3V3_NODES.get(i, 0) > 100000 for i in ids)
    assert [p["stage"] for p in L.l3v3_probe_pick(w)] == PROBE_0199


def test_v34_full_l3_gate_and_guard(tmp_path):
    """полный L3 v3.4: проба на заданиях v3.3 открывает ворота, если записи колёс пробы в обоих файлах те же; запись колеса пробы
    другая - отказ; файл задач другого отбора без --out-l3 не перезаписывается"""
    out, pr = tmp_path / "full34.json", tmp_path / "probe.json"
    w34 = L.l3v3_wheels("v34")
    ok = _probe_ok(L.l3v3_wheels())                              # FIXTURE: итог пробы на заданиях v3.3 (L3V3 cases)
    assert ok["cases_sha256"] == _sha(L._p(L.L3V3["cases"])) != _sha(L._p(L.L3V34["cases"]))
    assert L.l3v3_probe_gate(ok, w34, L.L3V34["cases"]) == []
    json.dump(ok, open(pr, "w", encoding="utf-8"))
    args = ["--l3-v3", "--l3-select", "v34", "--no-plan", "--probe-results", str(pr), "--out-l3", str(out)] + DEC
    assert L.main(args) == 0
    d = json.load(open(out, encoding="utf-8"))
    assert len(d["jobs"]) == 16 and d["gates"]["probe"]["ok"] is True and d["input"]["cases"] == L.L3V34["cases"]
    assert d["input"]["selection"]["key"] == "v34" and d["input"]["selection"]["variants"] == V34
    h = _sha(L._p(L.L3V34["cases"]))
    assert d["input"]["code_sha256"][L.L3V34["cases"]] == h and L.L3V3["cases"] not in d["input"]["code_sha256"]
    assert all(f"--cases {L.L3V34['cases']} --cases-sha {h}" in j["command"] for j in d["jobs"])
    assert f"--cases {L.L3V34['cases']}" in d["merge"]["command"]
    x = json.load(open(L._p(L.L3V34["cases"]), encoding="utf-8"))
    _stage(x, "r25_j1018_c1")["meanline"]["M1t"] = 1.0                                                  # FIXTURE: другое колесо пробы
    p = tmp_path / "v34_bad.json"
    json.dump(x, open(p, "w", encoding="utf-8"), ensure_ascii=False)
    msg = " | ".join(L.l3v3_probe_gate(ok, w34, str(p)))
    assert "задания пробы" in msg and "r25_j1018_c1: запись колеса пробы разная" in msg
    assert "задания пробы" in " | ".join(L.l3v3_probe_gate(dict(ok, cases_sha256="0" * 64), w34, L.L3V34["cases"]))   # FIXTURE
    before = _sha(os.path.join(HERE, L.L3V3["out_probe"]))
    with pytest.raises(SystemExit, match="не перезаписывается"):
        L.main(["--l3-v3-probe", "--l3-select", "v34", "--no-plan"])
    assert _sha(os.path.join(HERE, L.L3V3["out_probe"])) == before
    with pytest.raises(SystemExit):
        L.main(["--l3-v34-select", "--l3-choke-cases"])


def test_duplicate_stage_id_refused(tmp_path, monkeypatch):
    """повтор id ступени в заданиях (FIXTURE): l3_line.py берёт первую запись, словари проверок - последнюю; ворота пробы
    (l3v3_same_probe_wheels) и заданий (l3ch_check) отказывают, а не сверяют не ту запись"""
    import copy
    src = L.L3V3_SELECT_CASES["v34"]
    doc = json.load(open(L._p(src), encoding="utf-8"))
    st = next(s for v in doc["variants"] for s in v["stages"] if s["id"] == "r25_j1018_c1")
    extra = copy.deepcopy(doc["variants"][0])
    extra["id"] = "zz_extra_FIXTURE"
    bad_st = copy.deepcopy(st)
    bad_st["args"]["incidence"] = -7.5
    extra["stages"] = [bad_st]
    doc["variants"].insert(0, extra)
    assert L._dup_stage_ids(doc) == ["r25_j1018_c1"]
    rel = "routes/gtu/funnel/aws/l3_v3/FIXTURE_dup_cases.json"
    path = L._p(rel)
    try:
        with open(path, "w", encoding="utf-8") as f:
            json.dump(doc, f, ensure_ascii=False)
        other, bad = L.l3v3_same_probe_wheels(L._sha_rel(L.L3V3["cases"]), rel, ["r25_j1018_c1"])
        assert other == L.L3V3["cases"] and any("повтор id колёс в файле текущем" in b for b in bad)
        assert any("повтор id колёс в заданиях" in b for b in L.l3ch_check(doc, ["r25_j1018_c1"]))
    finally:
        os.remove(path)
