"""Проверки уровня 2 воронки (funnel_l2.py) и файлов задач уровней 2-3 (make_jobs_l23.py). Корпуса придуманы (SYNTHETIC);
CalculiX и SU2 не вызываются, кроме одной пробы disk.py, если ccx установлен."""
import json, math, os, shutil, sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import funnel_l2 as L2          # noqa: E402


def _variant(r, arch="кластер", turb="О"):
    """придуманный вариант отбора уровня 1 (SYNTHETIC): два центробежных колеса, осевая турбина, силовая турбина"""
    st = dict(PRs=3.0, eta_p=0.85, D2=0.40, b2=0.03, beta2b_deg=40.0, D1t=0.28, D1h=0.11, Zfull=11.0, cl=3e-4, M1t=1.1, U2=470.0, phi=0.1)
    disc = dict(R=0.11, sigma_d_MPa=450.0, t_rim=0.02, t_hub=0.04, ratio=2.0)
    return dict(div_rank=r, j=100 + r, idx=1000 + r, arch=arch, niche=f"{arch}|2р|2Ц|{turb}|P|нет|сварка:печать", scheme="SYNTHETIC",
                score=7.0 - 0.01 * r, eta_th_shaft_pct=30.0, n_rpm=23000.0, G=24.0, pi=9.0, t41_C=1030.0,
                concept=dict(cores=2, rotor_join="сварка", turb=turb, mat_tw="CM247LC"),
                meanline=dict(compressor=[st, dict(st, PRs=2.6, D2=0.38, dbl=False)], turbine=dict(stages=[{}, {}], D4=0.3)),
                geometry=dict(compressor=[dict(type="центробежная", blades=11, splitters=11), dict(type="центробежная", blades=11, splitters=0)],
                              combustor=dict(type="кольцевая", D=0.44, L=0.26, injectors=9), power_turbine=dict(n_rpm=14950.0)),
                strength=dict(comp=[dict(stage=1, material_data="in713c", T_in_C=15.0, T_out_C=150.0),
                                    dict(stage=2, material_data="in713c", T_in_C=150.0, T_out_C=300.0)],
                              turb=dict(T_blade_C=780.0, T_rim_C=780.0, disc=disc), pt=dict(T_blade_C=700.0, disc=dict(disc, R=0.15))))


@pytest.fixture()
def cases(tmp_path):
    src = tmp_path / "top50_SYNTHETIC.json"
    src.write_text(json.dumps(dict(kv="KV-3", M=7, code_sha="SYNTHETIC", selected=[_variant(r) for r in range(1, 8)]), ensure_ascii=False))
    out = tmp_path / "cases.json"
    return L2.prepare(str(src), 50, str(out)), str(out)


def test_prepare_stages_and_inlets(cases):
    doc, _ = cases
    v = doc["variants"][0]
    assert [s["id"] for s in v["stages"]] == ["r01_j101_c1", "r01_j101_c2"]
    a1, a2 = v["stages"][0]["args"], v["stages"][1]["args"]
    assert a1["m"] == pytest.approx(12.0) and a1["t01"] == pytest.approx(288.15) and a1["p01"] == pytest.approx(101325.0)
    assert a2["p01"] == pytest.approx(101325.0 * 3.0, rel=1e-6)                       # вход 2-й ступени - за 1-й
    assert a2["t01"] == pytest.approx(288.15 * 3.0 ** (0.4 / (1.4 * 0.85)), rel=1e-4)
    assert a2.get("no_splitters") and not a1.get("no_splitters")
    assert {d["id"].split(":")[1] for d in v["disks"]} == {"comp1", "comp2", "turb_disc", "pt_disc"}
    assert any(p["id"].endswith("turbine_cfd") for p in v["pending"]) and any(p["id"].endswith("comb1d") for p in v["pending"])


def test_axial_disc_profile():
    disc = dict(R=0.12, sigma_d_MPa=400.0, t_rim=0.02)
    c = L2._axial_disc_case("x", disc, 15000.0, 750.0)
    assert c["profile"]["t"][-1] == pytest.approx(0.02)
    assert c["rim"]["p_MPa"] == pytest.approx(400.0)                                  # равнопрочный: σr на ободе = σ_d
    assert all(a >= b for a, b in zip(c["profile"]["t"], c["profile"]["t"][1:]))     # к ободу тоньше
    assert c["T_C"]["T"][-1] == pytest.approx(750.0) and c["T_C"]["T"][0] == pytest.approx(750.0 - L2.T_HUB_DROP)


def test_single_split_by_variant(cases):
    doc, _ = cases
    S = 3
    seen = []
    for k in range(S):
        seen += [v["key"] for v in L2.mine(doc, S, [k])]
    assert sorted(seen) == sorted(v["key"] for v in doc["variants"])                 # каждый вариант - ровно в одной части
    assert L2.parse_shards("0,2", 3) == [0, 2] and L2.parse_shards("all", 3) == [0, 1, 2]
    with pytest.raises(ValueError):
        L2.parse_shards("3", 3)


def test_su2_commands(cases):
    doc, _ = cases
    st = doc["variants"][0]["stages"][0]
    c1, c2 = L2.su2_commands(st, "coarse", "/w", "/o", 64, 400, "plan_sweep_SYNTHETIC.json", 2)
    assert "--case" in c1 and c1[c1.index("--case") + 1] == "custom" and c1[c1.index("--d2") + 1] == str(st["args"]["d2"])
    assert c2[c2.index("--np-per-point") + 1] == "16" and c2[c2.index("--base-strategy") + 1] == "plan_sweep_SYNTHETIC.json"
    assert int(c2[c2.index("--time-limit") + 1]) == 200 * 60                          # срок делится между оставшимися ступенями
    _, c2b = L2.su2_commands(st, "medium", "/w", "/o", 64, 400)
    assert c2b[c2b.index("--base-plan") + 1] == "smoke075" and c2b[c2b.index("--np-per-point") + 1] == "8"


def _part(path, cases_path, k, S, res):
    d = dict(level=2, cases=os.path.basename(cases_path), cases_sha256=L2._sha(cases_path), shard=k, shards=S, results=res)
    path.write_text(json.dumps(d, ensure_ascii=False))


def test_merge_completeness(cases, tmp_path):
    doc, cp = cases
    S = 2
    pdir = tmp_path / "parts"
    pdir.mkdir()
    for k in range(S):
        vs = L2.mine(doc, S, [k])
        fea = {d["id"]: dict(burst_margin_120=1.2, life_local_h=1e6) for v in vs for d in v["disks"]}
        geom = {s["id"]: dict(rc=0) for v in vs for s in v["stages"]}
        _part(pdir / f"funnel_l2_t_s{k}.json", cp, k, S, dict(geom=geom, fea=fea))
    args = L2.argparse.Namespace(cases=cp, inp=str(pdir), what="geom,fea", shards=S, out_dir=str(tmp_path / "m"))
    assert L2.merge(args) == 0
    r = json.load(open(tmp_path / "m" / "funnel_l2_results.json", encoding="utf-8"))
    assert r["completeness"]["ok"] and r["n_pass"] == 7 and len(r["l3_select"]) == 2   # не больше 2 на архетип
    os.remove(pdir / "funnel_l2_t_s1.json")
    assert L2.merge(args) == 2                                                         # потеря части - отказ
    _part(pdir / "funnel_l2_t_s1.json", cp, 1, S, dict(geom={}, fea={}))
    _part(pdir / "funnel_l2_t_s1b.json", cp, 1, S, dict(geom={"x": dict(rc=1)}, fea={}))
    with pytest.raises(SystemExit):                                                    # часть дважды с разным содержанием
        L2.merge(args)


@pytest.mark.skipif(shutil.which("ccx") is None, reason="нет ccx")
def test_axial_disc_runs_in_disk_py(tmp_path):
    c = L2._axial_disc_case("syn_disc", dict(R=0.11, sigma_d_MPa=450.0, t_rim=0.02), 20000.0, 700.0)
    c["mesh"] = dict(nr=20, nz=4)
    r = L2.ST.run_disk_fea(c, str(tmp_path / "d"))
    assert r["equilibrium_ok"] and math.isfinite(r["burst_margin_120"])


def test_jobs_l23_files_exist_and_parse():
    for f in ("jobs_l2.json", "jobs_l3.json"):
        p = os.path.join(HERE, f)
        if not os.path.exists(p):
            pytest.skip("файлы задач ещё не собраны (make_jobs_l23.py)")
        d = json.load(open(p, encoding="utf-8"))
        assert d["jobs"] and all(set(j) <= {"name", "command", "max_min", "container", "container_setup", "disk_gb", "python", "pip"}
                                 for j in d["jobs"])
        assert d["plan_check"]["exit_code"] == 0
        assert "pending_jobs" in d and d["estimate"]["usd"]["total_expected"] > 0


def test_merge_l1_applies_aws_fea(tmp_path):
    """итог CalculiX лучших 300 (jobs_l1_fea.json) отсеивает до отбора 50 вариант с запасом при 120 % < 1,0 (SYNTHETIC)"""
    import merge_l1 as M1
    p = tmp_path / "fea_SYNTHETIC.json"
    p.write_text(json.dumps(dict(results=[dict(key="j1:comp1", result=dict(burst_margin_120=0.95)),
                                          dict(key="j1:comp2", result=dict(burst_margin_120=1.30)),
                                          dict(key="j2:comp1", result=dict(burst_margin_120=1.10)),
                                          dict(key="j3:turb", error="ccx упал")]), ensure_ascii=False))
    recs = [dict(j=1, feasible=True, reject="", reject_detail=""), dict(j=2, feasible=True, reject="", reject_detail=""),
            dict(j=3, feasible=True, reject="", reject_detail="")]
    by, n_bad = M1.apply_fea_results(recs, str(p))
    assert n_bad == 1 and not recs[0]["feasible"] and "fea_burst" in recs[0]["reject"] and "comp1: 0.95" in recs[0]["reject_detail"]
    assert recs[1]["feasible"] and recs[2]["feasible"] and set(by) == {1, 2, 3}


# --------------------------------------------------------------------------- вход L1 v3: ОЦ, выбор по div_rank, проба, отказ до счёта
def _variant_oc(r):
    """придуманный вариант ОЦ (SYNTHETIC): две осевые ступени и центробежная; одномерная модель уровня 1 - только центробежная"""
    v = _variant(r, arch="безмасляный", turb="Р")
    st = v["meanline"]["compressor"][0]
    v["meanline"]["compressor"] = [dict(st, PRs=3.0)]
    v["pi"] = 9.0                                                                     # π осевой части = 9 / 3 = 3
    v["geometry"]["compressor"] = [dict(stage=1, type="осевая", D=0.3), dict(stage=2, type="осевая", D=0.32),
                                   dict(stage=3, type="центробежная", blades=9, splitters=9)]
    v["strength"]["comp"] = [dict(stage=3, material_data="ti64", T_in_C=120.0, T_out_C=260.0)]
    v["strength"]["turb"] = dict(T_blade_C=900.0, T_rim_C=900.0)
    v["concept"]["mat_tw"] = "CM247LC"
    return v


def _top50(tmp_path, variants, name="top50_SYNTHETIC.json"):
    p = tmp_path / name
    p.write_text(json.dumps(dict(kv="KV-3", M=len(variants), code_sha="SYNTHETIC", selected=variants), ensure_ascii=False))
    return str(p)


def test_prepare_oc_centrifugal_behind_axial(tmp_path):
    """центробежное колесо ОЦ не теряется: ml[0] - третья ступень геометрии; вход - за осевой частью (π / Π PRs), T - уровня 1"""
    doc = L2.prepare(_top50(tmp_path, [_variant_oc(1)]), 50, str(tmp_path / "c.json"))
    v = doc["variants"][0]
    assert [s["id"] for s in v["stages"]] == ["r01_j101_c3"] and v["stages"][0]["stage"] == 3
    a = v["stages"][0]["args"]
    assert a["p01"] == pytest.approx(3 * 101325.0, rel=1e-6) and a["t01"] == pytest.approx(393.15)
    assert "осевыми" in v["stages"][0]["inlet_basis"]
    assert sorted(p["id"] for p in v["pending"] if p["what"].startswith("CFD ступени")) == ["r01_j101_c1", "r01_j101_c2"]
    assert {d["id"].split(":")[1] for d in v["disks"]} == {"comp3", "turb", "pt_disc"}  # радиальная турбина - диск rturb


def test_prepare_oc_inlet_without_level1_T(tmp_path):
    v = _variant_oc(1)
    v["strength"]["comp"][0].pop("T_in_C")
    doc = L2.prepare(_top50(tmp_path, [v]), 50, str(tmp_path / "c.json"))
    a = doc["variants"][0]["stages"][0]["args"]
    assert a["t01"] == pytest.approx(288.15 * 3.0 ** (0.4 / (1.4 * L2.AX_ETA_P)), abs=0.01)


def test_prepare_stage_count_mismatch_refused(tmp_path):
    v = _variant_oc(1)
    v["meanline"]["compressor"].append(dict(v["meanline"]["compressor"][0]))       # 2 записи на 1 неосевую ступень
    with pytest.raises(ValueError):
        L2.prepare(_top50(tmp_path, [v]), 50, str(tmp_path / "c.json"))


def test_prepare_ranks(tmp_path):
    src = _top50(tmp_path, [_variant(r) for r in range(1, 8)])
    doc = L2.prepare(src, 50, str(tmp_path / "c.json"), ranks=[5, 2])
    assert [v["div_rank"] for v in doc["variants"]] == [2, 5] and doc["input"]["ranks"] == [2, 5]
    assert [v["key"] for v in L2.mine(doc, 2, [1])] == ["r02_j102"]                  # часть - по div_rank, как у полного списка
    with pytest.raises(ValueError):
        L2.prepare(src, 50, str(tmp_path / "c2.json"), ranks=[9])


def test_probe_custom_paths_keep_default_files(tmp_path, monkeypatch):
    """проба по другому отбору пишет свои файлы и не трогает файлы прежней пробы (geom и CalculiX подменены - SYNTHETIC)"""
    defaults = [os.path.join(HERE, f) for f in ("l2_cases_probe_KV-3.json", "funnel_l2_probe_results.json")]
    before = {p: (L2._sha(p) if os.path.exists(p) else None) for p in defaults}
    monkeypatch.setattr(L2, "fea_preflight", lambda disks: [])
    monkeypatch.setattr(L2, "_geom_one", lambda st, *a, **k: (st["id"], dict(rc=0, seconds=1.0, summary=dict(U2=470.0, mesh_nodes=1000))))
    monkeypatch.setattr(L2, "_fea_one", lambda d, *a, **k: (d["id"], dict(burst_margin_120=1.2, life_local_h=1e6, seconds=0.5)))
    src = _top50(tmp_path, [_variant(r) for r in range(1, 6)] + [_variant_oc(6)])
    cases, res = tmp_path / "cases_probe.json", tmp_path / "probe_results.json"
    rc = L2.probe(2, src, 10, [1, 6], str(cases), str(res), str(tmp_path / "t"), "SYNTHETIC", mesh=True)
    r = json.load(open(res, encoding="utf-8"))
    assert rc == 0 and r["n"] == 2 and r["probe_input"]["ranks"] == [1, 6] and r["timing"]["fea_disk_s"]
    assert r["timing"]["geom_mesh"] and set(r["timing"]["geom_s_by_wheel"]) == {s for row in r["rows"] for s in row["geom"]}
    assert r["rows"][0]["geom"]["r01_j101_c1"]["U2"] == 470.0                     # сводка колеса - в итоге пробы
    assert json.load(open(cases, encoding="utf-8"))["n_variants"] == 2
    assert {p: (L2._sha(p) if os.path.exists(p) else None) for p in defaults} == before
    assert not os.listdir(tmp_path / "t")                                             # рабочие папки удалены


def test_fea_preflight(monkeypatch):
    import importlib.util, shutil as sh
    disks = [dict(id="x", case=dict(profile_interp="pchip"))]
    monkeypatch.setattr(sh, "which", lambda name: None)
    monkeypatch.setattr(importlib.util, "find_spec", lambda name: None)
    bad = L2.fea_preflight(disks)
    assert any("ccx" in b for b in bad) and any("scipy" in b for b in bad)
    assert L2.fea_preflight([]) == []


def test_run_refuses_before_compute(cases, tmp_path, monkeypatch):
    _, cp = cases
    monkeypatch.setattr(L2, "fea_preflight", lambda disks: ["нет scipy (SYNTHETIC)"])
    called = []
    monkeypatch.setattr(L2, "run_fea", lambda *a, **k: called.append(1) or {})
    monkeypatch.setattr(L2, "_fea_one", lambda *a, **k: called.append(1) or ("x", {}))
    monkeypatch.setattr(L2, "_geom_one", lambda *a, **k: called.append(1) or ("x", {}))
    args = L2.argparse.Namespace(cases=cp, what="geom,fea", shards=2, shard="all", workers=1, level="coarse", no_mesh=True, base_strategy=None,
                                 job_max_min=60.0, dry=False, stage=None, pfracs=None, tag="", work=str(tmp_path / "w"), out=str(tmp_path / "o"))
    with pytest.raises(SystemExit):
        L2.run(args)
    assert not called


def test_run_geom_retries_without_step_on_signal(cases, tmp_path, monkeypatch):
    """impeller.py убит сигналом (сбой при записи STEP) - повтор с --no-step, колесо в счёт, пометка step_ok = False"""
    doc, cp = cases
    st = doc["variants"][0]["stages"][:1]
    calls = []

    def fake_run(cmd, timeout_s):
        calls.append(cmd)
        cp = L2.subprocess.CompletedProcess(cmd, -11 if "--no-step" not in cmd else 0, "", "SYNTHETIC segfault")
        cp.cpu_s, cp.maxrss_MB = 2.0, 100.0
        return cp
    monkeypatch.setattr(L2, "_impeller_run", fake_run)
    r = L2.run_geom(st, str(tmp_path / "w"), 1, no_mesh=True)[st[0]["id"]]
    assert r["rc"] == 0 and r["step_ok"] is False and r["first_rc"] == -11 and "--no-step" in calls[1]
    assert r["cpu_s"] == 4.0 and r["maxrss_MB"] == 100.0                             # время - вместе с повтором
    S = 1
    pdir = tmp_path / "parts"
    pdir.mkdir()
    geom = {s["id"]: dict(rc=0) for v in doc["variants"] for s in v["stages"]}
    geom[st[0]["id"]] = r
    fea = {d["id"]: dict(burst_margin_120=1.2, life_local_h=1e6) for v in doc["variants"] for d in v["disks"]}
    _part(pdir / "funnel_l2_t_s0.json", cp, 0, S, dict(geom=geom, fea=fea))
    assert L2.merge(L2.argparse.Namespace(cases=cp, inp=str(pdir), what="geom,fea", shards=S, out_dir=str(tmp_path / "m"))) == 0
    row = json.load(open(tmp_path / "m" / "funnel_l2_results.json", encoding="utf-8"))["rows"][0]
    assert row["geom_ok"] and row["pass"] and "STEP" in row["notes"][0] and row["geom"][st[0]["id"]]["step_ok"] is False


def test_make_jobs_l2_only_from_cases(cases, tmp_path):
    """jobs по готовому файлу заданий: в jobs - только geom+fea, части покрыты ровно по разу; SU2 - за воротами; отказы"""
    import make_jobs_l23 as MJ
    doc, cp = cases
    top = str(tmp_path / "top50_SYNTHETIC.json")
    fea = tmp_path / "fea_SYNTHETIC.json"
    fea.write_text(json.dumps(dict(results=[dict(key="j101:comp1", error="ModuleNotFoundError: No module named 'scipy'"),
                                            dict(key="j999:comp1", result=dict(burst_margin_120=0.9))]), ensure_ascii=False))
    d = MJ.level2_from_cases(top, cp, "syn", 10, 3, 10, l1_fea=str(fea))
    assert [j["name"] for j in d["jobs"]] == ["l2-syn-geomfea-m0", "l2-syn-geomfea-m1", "l2-syn-geomfea-m2"]
    got = sorted(int(x) for j in d["jobs"] for x in j["command"].split("--shard ")[1].split()[0].split(","))
    assert got == list(range(10))                                                     # каждая часть - ровно в одной задаче
    assert all("--what su2" not in j["command"] for j in d["jobs"])
    g = d["su2_gated"]
    # 7 вариантов на 10 частей: части 7-9 пусты - задач SU2 для них нет
    assert len(g["jobs"]) == 7 and g["estimate"]["empty_shards"] == [7, 8, 9] and all("--what su2" in j["command"] for j in g["jobs"])
    assert not any(g["gates"][k]["ok"] for k in ("sweep", "mesh_bl", "strength")) and "открыты" in d["gates"]["su2"]
    assert not d["gates"]["geomfea"]["owner_axial_disc_T"]["ok"]
    assert all(j["container_setup"][0].startswith("printf ") and "sha256sum --check" in j["container_setup"][0] for j in d["jobs"])
    assert all(f"--wheel-timeout {L2.WHEEL_TIMEOUT_S:g}" in j["command"] for j in d["jobs"])
    assert cp in d["input"]["code_sha256"] and "routes/gtu/funnel/funnel_l2.py" in d["input"]["code_sha256"]
    assert d["l1_fea"]["errors"] == 1 and d["l1_fea"]["top50_cases"] == 1 and d["l1_fea"]["top50_computed"] == 0
    assert d["estimate"]["wheels"] == 14 and d["estimate"]["disks"] == 28 and d["estimate"]["upper_bound_usd"]["total"] > 0
    with pytest.raises(SystemExit):
        MJ.su2_release(d, str(tmp_path / "su2.json"))                                 # ворота закрыты - отказ
    with pytest.raises(SystemExit):
        MJ.level2_from_cases(top, cp, "syn", 9, 3, 10)                                # меньше 10 частей
    other = _top50(tmp_path, [_variant(r) for r in range(1, 4)], "other_SYNTHETIC.json")
    with pytest.raises(SystemExit):
        MJ.level2_from_cases(other, cp, "syn", 10, 3, 10)                             # задания собраны не по этому отбору


def test_jobs_l2_v3_file():
    p = os.path.join(HERE, "jobs_l2_v3.json")
    if not os.path.exists(p):
        pytest.skip("jobs_l2_v3.json ещё не собран (make_jobs_l23.py --v3)")
    d = json.load(open(p, encoding="utf-8"))
    assert d["plan_check"]["exit_code"] == 0 and d["jobs"]
    assert all("geomfea" in j["name"] and "--what geom,fea" in j["command"] for j in d["jobs"])
    assert all(set(j) <= {"name", "command", "max_min", "container", "container_setup", "disk_gb", "python", "pip"} for j in d["jobs"])
    S = d["input"]["shards"]["geomfea"]
    got = sorted(int(x) for j in d["jobs"] for x in j["command"].split("--shard ")[1].split()[0].split(","))
    assert S >= 10 and got == list(range(S))
    cases = os.path.join(L2.REPO, d["input"]["cases"])
    assert L2._sha(cases) == d["input"]["cases_sha256"]                              # задания не менялись после сборки файла задач
    assert d["su2_gated"]["jobs"] and not all(v["ok"] for v in d["su2_gated"]["gates"].values())
    # код, по которому собран файл задач, - тот же, что в рабочей копии (иначе задача откажет на сверке sha256): пересобрать
    for path, sha in d["input"]["code_sha256"].items():
        assert L2._sha(os.path.join(L2.REPO, path)) == sha, f"{path} изменился после сборки jobs_l2_v3.json - make_jobs_l23.py --v3"
    assert all(j["container_setup"][0].startswith("printf ") for j in d["jobs"])


# --------------------------------------------------------------------------- проверка находок: _lost, тайм-аут, пул, пометки, ворота SU2
def _parts_for(doc, cp, S, d, sec=1.0, res_geom=None):
    os.makedirs(d, exist_ok=True)
    for k in range(S):
        vs = L2.mine(doc, S, [k])
        geom = {s["id"]: dict(rc=0, seconds=sec) for v in vs for s in v["stages"]}
        geom.update({x: y for x, y in (res_geom or {}).items() if x in geom})
        fea = {x["id"]: dict(burst_margin_120=1.2, life_local_h=1e6, seconds=sec) for v in vs for x in v["disks"]}
        p = os.path.join(d, f"funnel_l2_geom-fea_coarse_s{k:02d}of{S}.json")
        with open(p, "w", encoding="utf-8") as fh:
            json.dump(dict(level=2, cases=os.path.basename(cp), cases_sha256=L2._sha(cp), shard=k, shards=S,
                           results=dict(geom=geom, fea=fea)), fh, ensure_ascii=False)


def test_merge_skips_lost_attempts(cases, tmp_path):
    """runs/<run_id>/_lost/a1/<задача>/ - неполная попытка после прерывания спота (поле seconds другое): merge её пропускает"""
    doc, cp = cases
    run = tmp_path / "runs" / "RID_SYNTHETIC"
    _parts_for(doc, cp, 2, str(run / "l2-syn-geomfea-m0"), sec=10.0)
    _parts_for(doc, cp, 2, str(run / "_lost" / "a1" / "l2-syn-geomfea-m0"), sec=12.5)
    args = L2.argparse.Namespace(cases=cp, inp=str(run), what="geom,fea", shards=2, out_dir=str(tmp_path / "m"))
    assert L2.merge(args) == 0
    r = json.load(open(tmp_path / "m" / "funnel_l2_results.json", encoding="utf-8"))
    assert len(r["skipped_lost"]) == 2 and r["completeness"]["ok"]
    args.inp = str(run / "_lost" / "a1" / "l2-syn-geomfea-m0")                     # потерянная попытка - явно по её папке
    assert L2.merge(args) == 0


def test_impeller_timeout_recorded(cases, tmp_path, monkeypatch):
    """зависший процесс: rc = "timeout" (снят), не сигнал - повтора без STEP нет; убитый сигналом - rc < 0; процессорное время и
    пик памяти - по самому процессу (os.wait4). Процессы настоящие и короткие (не impeller.py)"""
    r = L2._impeller_run(["sleep", "5"], 0.5)
    assert r.returncode == "timeout" and "тайм-ауту" in r.stderr and r.cpu_s is not None and not L2._killed(r.returncode)
    r = L2._impeller_run([sys.executable, "-c", "import os, signal; os.kill(os.getpid(), signal.SIGSEGV)"], 30)
    assert r.returncode == -11 and L2._killed(r.returncode) and L2._killed(139)
    r = L2._impeller_run([sys.executable, "-c", "import os; print(os.environ['OMP_NUM_THREADS'], 'x' * 200000)"], 30)
    assert r.returncode == 0 and r.stdout.startswith("1 ") and len(r.stdout) > 200000 and r.maxrss_MB > 0
    doc, _ = cases
    st = doc["variants"][0]["stages"][0]
    calls = []

    def fake_run(cmd, timeout_s):
        calls.append(timeout_s)
        cp = L2.subprocess.CompletedProcess(cmd, "timeout", "", "SYNTHETIC hang")
        cp.cpu_s, cp.maxrss_MB = 7.0, 50.0
        return cp
    monkeypatch.setattr(L2, "_impeller_run", fake_run)
    _, g = L2._geom_one(st, str(tmp_path / "w"), timeout_s=7)
    assert g["rc"] == "timeout" and calls == [7] and g["step_ok"] is None


def test_run_pooled_writes_all_parts(cases, tmp_path, monkeypatch):
    """geom+fea частей задачи - один пул; каждая часть - отдельный файл, ключи - в порядке файла заданий, отпечаток кода в части"""
    import threading
    doc, cp = cases
    monkeypatch.setattr(L2, "fea_preflight", lambda disks: [])
    slow = doc["variants"][0]["stages"][0]["id"]                                       # колесо части 0
    gate = threading.Event()
    others = [tmp_path / "o" / f"funnel_l2_geom-fea_coarse_s{k:02d}of3.json" for k in (1, 2)]

    def geom(st, *a, **k):
        if st["id"] == slow:                      # «зависшее» колесо части 0 не держит части 1, 2: ждёт, пока они записаны
            t = L2.time.time()
            while L2.time.time() - t < 10 and not all(p.exists() for p in others):
                L2.time.sleep(0.02)
            if all(p.exists() for p in others):
                gate.set()
        return st["id"], dict(rc=0, seconds=0.1)

    def fea(d, *a, **k):
        return d["id"], dict(burst_margin_120=1.2, life_local_h=1e6, seconds=0.1)
    monkeypatch.setattr(L2, "_geom_one", geom)
    monkeypatch.setattr(L2, "_fea_one", fea)
    args = L2.argparse.Namespace(cases=cp, what="geom,fea", shards=3, shard="all", workers=4, level="coarse", no_mesh=False,
                                 wheel_timeout=5, base_strategy=None, job_max_min=60.0, dry=False, stage=None, pfracs=None, tag="",
                                 work=str(tmp_path / "w"), out=str(tmp_path / "o"))
    assert L2.run(args) == 0
    for k in range(3):
        p = json.load(open(tmp_path / "o" / f"funnel_l2_geom-fea_coarse_s{k:02d}of3.json", encoding="utf-8"))
        vs = L2.mine(doc, 3, [k])
        assert list(p["results"]["geom"]) == [s["id"] for v in vs for s in v["stages"]] and p["pooled"]
        assert list(p["results"]["fea"]) == [d["id"] for v in vs for d in v["disks"]]
        assert "routes/gtu/funnel/funnel_l2.py" in p["code_sha256"] and p["date"] == L2._today()
    assert gate.is_set()                                                              # части 1, 2 записаны до конца колеса части 0


def test_merge_marks_unchecked_strength_and_code(tmp_path):
    """колесо из Al (нет свойств в materials.json) - пометка strength_unchecked, не отсев; части разного кода - неполнота"""
    v = _variant(1)
    v["strength"]["comp"][0]["material_data"] = None
    v["strength"]["comp"][0]["mat"] = "Al"
    cp = str(tmp_path / "c.json")
    doc = L2.prepare(_top50(tmp_path, [v, _variant(2)]), 50, cp)
    pdir = tmp_path / "parts"
    _parts_for(doc, cp, 2, str(pdir))
    args = L2.argparse.Namespace(cases=cp, inp=str(pdir), what="geom,fea", shards=2, out_dir=str(tmp_path / "m"))
    assert L2.merge(args) == 0
    r = json.load(open(tmp_path / "m" / "funnel_l2_results.json", encoding="utf-8"))
    row = r["rows"][0]
    assert row["pass"] and row["strength_unchecked"] == ["r01_j101:comp1"] and any("не проверена" in n for n in row["notes"])
    assert "strength_unchecked" not in r["rows"][1] and r["l3_select_strength_unchecked"] == ["r01_j101"]
    p1 = pdir / "funnel_l2_geom-fea_coarse_s01of2.json"
    p = json.load(open(p1, encoding="utf-8"))
    p["code_sha256"] = {"routes/gtu/funnel/funnel_l2.py": "SYNTHETIC"}
    p1.write_text(json.dumps(p, ensure_ascii=False))
    assert L2.merge(args) == 2                                                         # части посчитаны разным кодом
    r = json.load(open(tmp_path / "m" / "funnel_l2_results.json", encoding="utf-8"))
    assert any("разным кодом" in x for x in r["completeness"]["problems"])


def test_prepare_date_and_passed(tmp_path):
    """prepare: дата - параметр (по умолчанию сегодня); --passed - только прошедшие, части плотные (slot % S), неполный итог - отказ"""
    src = _top50(tmp_path, [_variant(r) for r in range(1, 8)])
    full = L2.prepare(src, 50, str(tmp_path / "c.json"), date="2026-12-03")
    assert full["date"] == "2026-12-03" and L2.prepare(src, 50, str(tmp_path / "c0.json"))["date"] == L2._today()
    res = tmp_path / "funnel_l2_results.json"
    rows = [dict(key=v["key"], pass_=v["div_rank"] in (3, 7)) for v in full["variants"]]
    res.write_text(json.dumps(dict(completeness=dict(ok=True), whats=["geom", "fea"], inputs=[dict(sha256=L2._sha(str(tmp_path / "c.json")))],
                                   rows=[dict(key=x["key"], **{"pass": x["pass_"]}) for x in rows]), ensure_ascii=False))
    d = L2.prepare(src, 50, str(tmp_path / "su2.json"), passed=str(res))
    assert [v["key"] for v in d["variants"]] == ["r03_j103", "r07_j107"] and [v["slot"] for v in d["variants"]] == [0, 1]
    assert d["select"]["mode"] == "passed" and [len(L2.mine(d, 10, [k])) for k in range(3)] == [1, 1, 0]
    res.write_text(json.dumps(dict(completeness=dict(ok=False), rows=[]), ensure_ascii=False))
    with pytest.raises(ValueError):
        L2.prepare(src, 50, str(tmp_path / "su2b.json"), passed=str(res))


def test_su2_gates_bound_to_code(cases, tmp_path, monkeypatch):
    """ворота SU2: mesh_bl - по командам su2_commands; sweep - по вердикту сводки перебора; strength - по заданиям prepare --passed;
    --su2-out по полному файлу заданий - отказ даже при открытых sweep и mesh_bl"""
    import make_jobs_l23 as MJ
    doc, cp = cases
    top = str(tmp_path / "top50_SYNTHETIC.json")
    assert L2.su2_mesh_bl() is False                                                  # bl_inflate.py в командах SU2 нет
    orig = L2.su2_commands
    monkeypatch.setattr(L2, "su2_commands", lambda *a, **k: [orig(*a, **k)[0], ["python", L2.BL_INFLATE, "--out", "x"], orig(*a, **k)[1]])
    assert L2.su2_mesh_bl() is True
    monkeypatch.setattr(L2, "su2_commands", orig)
    plan = tmp_path / "plan_sweep_SYNTHETIC.json"
    plan.write_text(json.dumps(dict(id="vSYN", steps=[]), ensure_ascii=False))
    sw = tmp_path / "sweep_SYNTHETIC.json"
    sw.write_text(json.dumps(dict(run_id="SYNTHETIC", strategies=dict(vSYN=dict(success_wheels=[], wheels=dict(kv3_stage1=dict(
        verdict="stuck"))))), ensure_ascii=False))
    monkeypatch.setattr(MJ, "SWEEP_PLAN", str(plan))
    assert not MJ._sweep_gate(str(sw))["ok"] and MJ._sweep_gate(str(sw))["verdict"] == "stuck"
    sw.write_text(json.dumps(dict(strategies=dict(vSYN=dict(success_wheels=["kv3_stage1"]))), ensure_ascii=False))
    assert MJ._sweep_gate(str(sw))["ok"] and not MJ._sweep_gate(None)["ok"]
    monkeypatch.setattr(L2, "su2_mesh_bl", lambda: True)
    d = MJ.level2_from_cases(top, cp, "syn", 10, 2, 10, sweep_results=str(sw))
    g = d["su2_gated"]["gates"]
    assert g["sweep"]["ok"] and g["mesh_bl"]["ok"] and not g["strength"]["ok"]
    with pytest.raises(SystemExit):
        MJ.su2_release(d, str(tmp_path / "su2_out.json"))                            # прочность не пройдена - отказ
    # итог уровня 2 по этому файлу заданий -> prepare --passed -> ворота strength открыты, SU2 - только по прошедшим
    pdir = tmp_path / "parts"
    _parts_for(doc, cp, 2, str(pdir))
    assert L2.merge(L2.argparse.Namespace(cases=cp, inp=str(pdir), what="geom,fea", shards=2, out_dir=str(tmp_path / "m"))) == 0
    res = str(tmp_path / "m" / "funnel_l2_results.json")
    r = json.load(open(res, encoding="utf-8"))
    for row in r["rows"]:
        row["pass"] = row["key"] in ("r02_j102", "r05_j105")
    json.dump(r, open(res, "w", encoding="utf-8"), ensure_ascii=False)
    su2c = str(tmp_path / "su2_cases.json")
    L2.prepare(top, 50, su2c, passed=res)
    d = MJ.level2_from_cases(top, cp, "syn", 10, 2, 10, sweep_results=str(sw), su2_cases=su2c)
    s = d["su2_gated"]
    assert s["gates"]["strength"]["ok"] and s["cases"] == su2c and len(s["jobs"]) == 2 and s["estimate"]["wheels"] == 4
    assert all(f"--cases {su2c}" in j["command"] for j in s["jobs"])
    out = MJ.su2_release(d, str(tmp_path / "su2_out.json"))
    assert len(out["jobs"]) == 2 and out["input"]["su2_cases"] == su2c


def test_code_check_cmd_refuses_changed_file(tmp_path):
    """первая строка container_setup: sha256sum по файлам клона - совпали: код 0; файл изменён: отказ (код не 0)"""
    import subprocess
    import make_jobs_l23 as MJ
    f = tmp_path / "code_SYNTHETIC.py"
    f.write_text("print('SYNTHETIC')\n")
    cmd = MJ.code_check_cmd({"code_SYNTHETIC.py": L2._sha(str(f))})
    assert subprocess.run(["bash", "-e", "-c", cmd], cwd=tmp_path, capture_output=True).returncode == 0
    f.write_text("print('SYNTHETIC changed')\n")
    p = subprocess.run(["bash", "-e", "-c", cmd], cwd=tmp_path, capture_output=True, text=True)
    assert p.returncode != 0 and "отказ" in p.stdout


def test_pool_wall_time():
    import make_jobs_l23 as MJ
    assert MJ._pool_wall_s(50, 93, 65.0, 3.0, 64) == pytest.approx(65.0)              # колёса разом, диски - на свободных потоках
    assert MJ._pool_wall_s(3, 0, 10.0, 1.0, 2) == pytest.approx(20.0)
