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
    assert {d["id"].split(":")[1] for d in v["disks"]} == {"comp1", "comp2", "turb_disc", "turb_disc_upper", "turb_disc_bore",
                                                           "turb_disc_iso", "pt_disc", "pt_disc_upper", "pt_disc_bore", "pt_disc_iso"}
    assert {d["id"].split(":")[1]: d.get("sens") for d in v["disks"] if d.get("sens")} == {
        "turb_disc_upper": "T_rim_upper", "pt_disc_upper": "T_rim_upper", "turb_disc_bore": "bore", "pt_disc_bore": "bore",
        "turb_disc_iso": "iso", "pt_disc_iso": "iso"}
    by = {d["id"].split(":")[1]: d["case"] for d in v["disks"]}
    assert by["turb_disc"]["profile"]["r"][0] == 0.0 and by["turb_disc_upper"]["profile"]["r"][0] == 0.0       # вердикт - сплошной
    assert by["turb_disc_bore"]["profile"]["r"][0] == pytest.approx(L2.R_BORE * by["turb_disc"]["profile"]["r"][-1])
    assert by["turb_disc_bore"]["bound"] == "a" and by["turb_disc_upper"]["bound"] == "upper" and by["turb_disc_iso"]["bound"] == "a"
    # диск вердикта - «a»: обод на T_DISC_RIM_DROP холоднее лопатки, ступица на T_HUB_DROP холоднее обода (решение «a»; находка: возврат
    # вердикта к ободу = T лопатки тесты не ловили)
    for tag, Tb in (("turb_disc", 780.0), ("pt_disc", 700.0)):
        c = by[tag]
        assert c["bound"] == "a" and c["T_blade_C"] == Tb and c["T_C"]["T"][-1] == pytest.approx(Tb - L2.T_DISC_RIM_DROP)
        assert c["T_C"]["T"][0] == pytest.approx(Tb - L2.T_DISC_RIM_DROP - L2.T_HUB_DROP) and c["design"]["hub_drop_K"] == L2.T_HUB_DROP
        assert by[tag + "_upper"]["T_C"]["T"][-1] == pytest.approx(Tb)
        assert all(x == pytest.approx(Tb - L2.T_DISC_RIM_DROP) for x in by[tag + "_iso"]["T_C"]["T"])        # изотермический
    assert v["rotor_join"] == "сварка"
    assert any(p["id"].endswith("turbine_cfd") for p in v["pending"]) and any(p["id"].endswith("comb1d") for p in v["pending"])


def test_axial_disc_profile():
    disc = dict(R=0.12, sigma_d_MPa=400.0, t_rim=0.02)
    c = L2._axial_disc_case("x", disc, 15000.0, 750.0)                                 # 750 - T лопатки; вариант «a», сплошной
    assert c["profile"]["t"][-1] == pytest.approx(0.02) and c["material"] == "in713c" and c["profile"]["r"][0] == 0.0
    assert c["rim"]["p_MPa"] == pytest.approx(400.0)                                  # равнопрочный: σr на ободе = σ_d
    assert all(a >= b for a, b in zip(c["profile"]["t"], c["profile"]["t"][1:]))     # к ободу тоньше
    T_rim = 750.0 - L2.T_DISC_RIM_DROP                                                 # 618 °C при 132 K (до 19.12.2026 - 600 °C при 150 K)
    assert c["T_C"]["T"][-1] == pytest.approx(T_rim) and c["T_C"]["T"][0] == pytest.approx(T_rim - L2.T_HUB_DROP)
    u = L2._axial_disc_case("x", disc, 15000.0, 750.0, "upper")
    assert u["T_C"]["T"][-1] == pytest.approx(750.0) and u["profile"] == c["profile"]
    with pytest.raises(ValueError):
        L2._axial_disc_case("x", disc, 15000.0, 750.0, "b")
    with pytest.raises(ValueError):
        L2._axial_disc_case("x", disc, 15000.0, 750.0, "a", 0.95)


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
    assert L2.merge(args) == 2                                                         # обе копии части 1 неполны - отказ (потеряны)
    r = json.load(open(tmp_path / "m" / "funnel_l2_results.json", encoding="utf-8"))
    assert any("потеряны" in x for x in r["completeness"]["problems"]) and r["superseded"][0]["kept_complete"] is False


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
    """итог CalculiX лучших 300 (jobs_l1_fea.json) отсеивает до отбора 50 вариант с запасом при 120 % < 1,0 (SYNTHETIC); доля
    случаев без результата выше merge_l1.FEA_ERR_MAX - отказ (статус не врёт, 03.12.2026)"""
    import merge_l1 as M1
    p = tmp_path / "fea_SYNTHETIC.json"
    items = [dict(key="j1:comp1", result=dict(burst_margin_120=0.95)), dict(key="j1:comp2", result=dict(burst_margin_120=1.30)),
             dict(key="j2:comp1", result=dict(burst_margin_120=1.10)), dict(key="j3:turb", error="ccx упал")]
    pad = [dict(key=f"j{100 + i}:comp1", result=dict(burst_margin_120=1.2)) for i in range(20)]       # FIXTURE: доля ошибок 1 из 24
    p.write_text(json.dumps(dict(results=items + pad), ensure_ascii=False))
    recs = [dict(j=1, feasible=True, reject="", reject_detail=""), dict(j=2, feasible=True, reject="", reject_detail=""),
            dict(j=3, feasible=True, reject="", reject_detail="")]
    by, n_bad = M1.apply_fea_results(recs, str(p))
    assert n_bad == 1 and not recs[0]["feasible"] and "fea_burst" in recs[0]["reject"] and "comp1: 0.95" in recs[0]["reject_detail"]
    assert recs[1]["feasible"] and recs[2]["feasible"] and {1, 2, 3} <= set(by)
    p.write_text(json.dumps(dict(results=items), ensure_ascii=False))                 # 1 из 4 без результата > 5 % - отказ
    with pytest.raises(SystemExit):
        M1.apply_fea_results([dict(j=1, feasible=True, reject="", reject_detail="")], str(p))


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
    assert {d["id"].split(":")[1] for d in v["disks"]} == {"comp3", "turb", "pt_disc", "pt_disc_upper", "pt_disc_bore",
                                                           "pt_disc_iso"}                                         # радиальная - rturb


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
    ow = d["gates"]["geomfea"]["owner_axial_disc_T"]
    assert ow["ok"] and ow["decision"] == "a" and ow["bore_decision"] == "solid" and ow["cases_follow_decision"] and ow["creep_curve_l1"]
    hb = ow["bore"]["hoop_over_sigma_d"]
    assert hb["bore:turb_disc"]["min"] > 1.0 and hb["verdict:turb_disc"]["max"] == pytest.approx(1.0, abs=1e-3)
    assert d["merge"]["commands"][0].count("/l2-syn-geomfea-m") == 3                  # merge --in - по папкам задач
    assert all(j["container_setup"][0].startswith("printf ") and "sha256sum --check" in j["container_setup"][0] for j in d["jobs"])
    assert all(f"--wheel-timeout {L2.WHEEL_TIMEOUT_S:g}" in j["command"] for j in d["jobs"])
    assert cp in d["input"]["code_sha256"] and "routes/gtu/funnel/funnel_l2.py" in d["input"]["code_sha256"]
    assert d["l1_fea"]["errors"] == 1 and d["l1_fea"]["top50_cases"] == 1 and d["l1_fea"]["top50_computed"] == 0
    assert d["estimate"]["wheels"] == 14 and d["estimate"]["disks"] == 70 and d["estimate"]["upper_bound_usd"]["total"] > 0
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
    assert all(j["container_setup"][0].startswith("printf ") for j in d["jobs"])
    if d.get("launched"):
        # файл запущен (прогон по коммиту launched.commit): он - запись запущенного; код рабочей копии с тех пор менялся законно,
        # сверка кода - в файле задач следующего прогона (jobs_l2_v31_fea.json)
        assert d["launched"]["run_id"] and d["launched"]["commit"]
        return
    # код, по которому собран файл задач, - тот же, что в рабочей копии (иначе задача откажет на сверке sha256): пересобрать
    for path, sha in d["input"]["code_sha256"].items():
        assert L2._sha(os.path.join(L2.REPO, path)) == sha, f"{path} изменился после сборки jobs_l2_v3.json - make_jobs_l23.py --v3"


def test_jobs_l2_v31_fea_file():
    """файл задач повторного счёта прочности: только fea, части покрыты по разу, код и задания - как в рабочей копии, колёса
    заданий совпадают с заданиями прогона geomfea, merge - по папкам задач обоих прогонов"""
    p = os.path.join(HERE, "jobs_l2_v31_fea.json")
    if not os.path.exists(p):
        pytest.skip("jobs_l2_v31_fea.json ещё не собран (make_jobs_l23.py --l2-fea-only)")
    d = json.load(open(p, encoding="utf-8"))
    assert d["plan_check"]["exit_code"] == 0 and d["jobs"]
    assert all("-fea-m" in j["name"] and "--what fea " in j["command"] for j in d["jobs"])
    S = d["input"]["shards"]["fea"]
    got = sorted(int(x) for j in d["jobs"] for x in j["command"].split("--shard ")[1].split()[0].split(","))
    assert S >= 10 and got == list(range(S))
    if d.get("launched"):
        # файл запущен (прогон launched.run_id по коммиту launched.commit): он - запись запущенного; код рабочей копии с тех пор менялся
        # законно (impeller.py, слияние funnel_l2.py) - сверка кода в файле задач следующего прогона (jobs_l2_v31_rerun.json); код
        # прогона - код частей итога v3.1 (его code_sha256), папки задач итога - этого прогона
        L = d["launched"]
        res = json.load(open(os.path.join(L2.REPO, d["merge"]["commands"][-1].split("--out-dir ")[1].split()[0], "funnel_l2_results.json"),
                             encoding="utf-8"))
        assert L["run_id"] and L["commit"] and L["code_sha256_run"] == res["code_sha256"]
        assert all(f"/{L['run_id']}/" in x for x in res["inputs"][0]["dirs"])
    else:
        for path, sha in d["input"]["code_sha256"].items():
            assert L2._sha(os.path.join(L2.REPO, path)) == sha, f"{path} изменился после сборки jobs_l2_v31_fea.json - make_jobs_l23.py --l2-fea-only"
    new = json.load(open(os.path.join(L2.REPO, d["input"]["cases"]), encoding="utf-8"))
    old = json.load(open(os.path.join(L2.REPO, d["input"]["geom_cases"]), encoding="utf-8"))
    assert L2._stage_fp(new) == L2._stage_fp(old) and L2._sha(os.path.join(L2.REPO, d["input"]["geom_cases"])) == d["input"]["geom_cases_sha256"]
    mc = [c for c in d["merge"]["commands"] if " merge " in c]
    assert len(mc) == 1 and mc[0] == d["merge"]["commands"][-1]
    assert d["gates"]["decision"]["ok"] and all(f"/{j['name']}" in mc[0] for j in d["jobs"])
    assert "--geom-in" in mc[0] and d["input"]["geom_run"] in mc[0]
    # колёса прогона geomfea посчитаны по версии заданий запущенного коммита: она извлекается git show и идёт вторым --geom-cases
    gl = d["input"]["geom_cases_launched"]
    assert d["gates"]["geom_cases_launched"]["ok"] and gl["sha256"] == gl["jobs_cases_sha256_at_commit"]
    geom_cases_arg = mc[0].split("--geom-cases ")[1].split(" --")[0].split()
    assert geom_cases_arg[0] == d["input"]["geom_cases"]
    if not gl["same_as_current"]:
        assert d["merge"]["commands"][0] == f"git show {gl['commit']}:{gl['path']} > {gl['extract']}" and geom_cases_arg[1] == gl["extract"]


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


# --------------------------------------------------------------------------- v3.1: решение «a», части задач, приоритет колёс, материал
def _disc_fixture(material=None):
    """придуманный равнопрочный диск осевой ступени (FIXTURE): R, σ_d, t_об - порядка дисков отбора L1 v3"""
    d = dict(R=0.12, sigma_d_MPa=440.0, t_rim=0.025, governed_by="разрушение при 120 %")
    if material:
        d["material"] = material
    return d


@pytest.mark.skipif(shutil.which("ccx") is None, reason="нет ccx")
def test_axial_disc_a_margin_not_below_upper(tmp_path):
    """FIXTURE-диск: запас и ресурс при ободе Tb - T_DISC_RIM_DROP (вариант «a») не ниже, чем при ободе = Tb (верхняя граница); сплошной диск
    (вердикт, как уровень 1) - запас не ниже, чем у того же профиля с отверстием R_BORE (чувствительность *_bore)"""
    out = {}
    for b, rb in (("a", 0.0), ("upper", 0.0), ("bore", L2.R_BORE)):
        c = L2._axial_disc_case(f"fixture_disc_{b}", _disc_fixture("CM247LC"), 21000.0, 760.0, "upper" if b == "upper" else "a", rb)
        c["mesh"] = dict(nr=20, nz=4)
        out[b] = L2.run_disk(c, str(tmp_path / b))
    assert all(x["equilibrium_ok"] for x in out.values()) and all(x["creep"]["dT_cap"] == 25.0 for x in out.values())
    assert out["a"]["burst_margin_120"] >= out["upper"]["burst_margin_120"]
    assert out["a"]["life_local_h"] >= out["upper"]["life_local_h"]
    assert out["a"]["burst_margin_120"] > out["bore"]["burst_margin_120"]


def test_axial_disc_design_and_material():
    """материал диска - сплав уровня 1 (плотность профиля - его же); σθ,ср/σ_d по равновесию полудиска: сплошной (вердикт) - 1,
    с отверстием R_BORE (*_bore) - больше 1; набор дисков ступени берёт R_BORE в момент сборки"""
    c = L2._axial_disc_case("fixture", _disc_fixture("CM247LC"), 21000.0, 760.0)
    m = c["material"]
    assert m["alloy"] == "CM247LC" and m["density"] == pytest.approx(L2.ST.MK.MAT["CM247LC"]["rho"])
    assert "lmp" not in m and m["creep_l1"]["dT_cap"] == L2.ST.creep_material("CM247LC")[0]                  # кривая уровня 1
    assert c["design"]["hoop_over_sigma_d"] == pytest.approx(1.0, abs=1e-3) and c["design"]["r_bore_over_R"] == 0.0
    b = L2._axial_disc_case("fixture", _disc_fixture("CM247LC"), 21000.0, 760.0, "a", L2.R_BORE)
    assert b["design"]["hoop_over_sigma_d"] > 1.0 and b["design"]["r_bore_over_R"] == L2.R_BORE
    assert b["profile"]["t"] != c["profile"]["t"] and b["profile"]["t"][-1] == pytest.approx(c["profile"]["t"][-1])
    old = L2.R_BORE
    try:
        L2.R_BORE = 0.1
        ds = {d["id"]: d for d in L2._axial_disc_set("k", "turb_disc", "td", _disc_fixture(), 21000.0, 760.0)}
        assert ds["k:turb_disc_bore"]["case"]["design"]["r_bore_over_R"] == 0.1 and ds["k:turb_disc"]["case"]["design"]["r_bore_over_R"] == 0.0
        assert {x: d.get("of") for x, d in ds.items()} == {"k:turb_disc": None, "k:turb_disc_upper": "k:turb_disc", "k:turb_disc_bore": "k:turb_disc",
                                                           "k:turb_disc_iso": "k:turb_disc"}
    finally:
        L2.R_BORE = old


def test_merge_verdict_by_a_upper_is_sensitivity(cases, tmp_path):
    """вердикт - по дискам «a» (сплошным); диски *_upper и *_bore - колонки upper_bound и bore_sens и пометки, не отказ; провал «a» -
    отказ при любых чувствительностях (числа FIXTURE)"""
    doc, cp = cases
    S = 2
    pdir = tmp_path / "parts"
    pdir.mkdir()
    for k in range(S):
        vs = L2.mine(doc, S, [k])
        fea = {}
        for v in vs:
            for d in v["disks"]:
                up, bore = d["id"].endswith("_upper"), d["id"].endswith("_bore")
                bad_a = v["key"] == "r02_j102" and d["id"].endswith(":turb_disc")
                fea[d["id"]] = dict(burst_margin_120=0.87 if up else 0.885 if bore else (0.95 if bad_a else 1.05),
                                    life_local_h=4000.0 if up else 1e6)
                if v["key"] == "r03_j103":            # меньший запас варианта - у колеса, которого чувствительность не касается
                    fea[d["id"]]["burst_margin_120"] = 1.01 if d["id"].endswith(":comp1") else 1.02 if up else fea[d["id"]]["burst_margin_120"]
        _part(pdir / f"funnel_l2_t_s{k}.json", cp, k, S, dict(geom={s["id"]: dict(rc=0) for v in vs for s in v["stages"]}, fea=fea))
    assert L2.merge(L2.argparse.Namespace(cases=cp, inp=str(pdir), what="geom,fea", shards=S, out_dir=str(tmp_path / "m"))) == 0
    r = json.load(open(tmp_path / "m" / "funnel_l2_results.json", encoding="utf-8"))
    by = {x["key"]: x for x in r["rows"]}
    assert by["r01_j101"]["pass"] and by["r01_j101"]["burst_120_min"] == pytest.approx(1.05)
    ub = by["r01_j101"]["upper_bound"]
    assert (ub["burst_120_min"], ub["life_h_min"], ub["pass_strength"]) == (0.87, 4000.0, False)
    assert ub["replaced"]["discs"] == ["pt_disc_upper", "turb_disc_upper"] and ub["replaced"]["life_h_min"] == 4000.0
    assert any("верхней границе" in n for n in by["r01_j101"]["notes"]) and "turb_disc_upper" in by["r01_j101"]["fea"]
    bs = by["r01_j101"]["bore_sens"]
    assert bs["burst_120_min"] == pytest.approx(0.885) and bs["life_h_min"] == 1e6 and not bs["pass_strength"]
    assert bs["hoop_over_sigma_d"]["turb_disc_bore"] > 1.0 and any("сквозной вал" in n for n in by["r01_j101"]["notes"])
    u3 = by["r03_j103"]["upper_bound"]                                                 # находка: колонка - не только общее меньшее
    assert u3["burst_120_min"] == pytest.approx(1.01) and u3["replaced"]["burst_120_min"] == pytest.approx(1.02)
    assert u3["replaced"]["burst_120"] == {"pt_disc_upper": 1.02, "turb_disc_upper": 1.02} and not u3["replaced"]["pass_strength"]
    note3 = next(n for n in by["r03_j103"]["notes"] if "верхней границе" in n)
    assert "turb_disc_upper запас 1.020, ресурс 4000 ч" in note3 and "меньшее по варианту: запас 1.010" in note3
    assert not by["r02_j102"]["pass"] and any("0.95" in f for f in by["r02_j102"]["fails"])
    assert not any("сквозной вал" in n for n in by["r02_j102"].get("notes", []))       # отказ по вердикту - без пометки чувствительности
    assert r["n_pass"] == 6 and r["upper_bound"]["n"] == 7 and r["upper_bound"]["n_pass_strength"] == 0
    assert "перепад ступицы" in r["upper_bound"]["rule"] and "поле температур уровня 1" in r["isothermal"]["rule"]
    assert r["bore_sens"]["n"] == 7 and r["bore_sens"]["n_pass_strength"] == 0
    assert r["isothermal"]["n"] == 7 and r["isothermal"]["n_pass_strength"] == 7                            # *_iso проходят (FIXTURE)


def _part_full(path, cases_path, doc, k, S, sec=1.0, finished=None, drop=None, code=None):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    vs = L2.mine(doc, S, [k])
    geom = {s["id"]: dict(rc=0, seconds=sec) for v in vs for s in v["stages"] if s["id"] != drop}
    fea = {d["id"]: dict(burst_margin_120=1.2, life_local_h=1e6, seconds=sec) for v in vs for d in v["disks"]}
    d = dict(level=2, cases=os.path.basename(cases_path), cases_sha256=L2._sha(cases_path), shard=k, shards=S,
             results=dict(geom=geom, fea=fea), code_sha256=code or {"routes/gtu/funnel/funnel_l2.py": "FIXTURE"})
    if finished:
        d["finished_utc"] = finished
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(d, fh, ensure_ascii=False)


def test_merge_task_dirs_latest_complete(cases, tmp_path):
    """дерево каталогов (FIXTURE): папки задач двух прогонов + _lost/; часть 1 посчитана дважды - берётся последняя завершённая;
    у части 0 поздняя копия неполная - берётся полная; одно время и разное содержание - отказ"""
    doc, cp = cases
    S = 2
    r1, r2 = tmp_path / "runs" / "RID1_FIXTURE", tmp_path / "runs" / "RID2_FIXTURE"
    _part_full(str(r1 / "l2-fx-geomfea-m0" / "funnel_l2_geom-fea_coarse_s00of2.json"), cp, doc, 0, S, 10.0, "2026-12-03T23:10:00.000000Z")
    _part_full(str(r1 / "l2-fx-geomfea-m1" / "funnel_l2_geom-fea_coarse_s01of2.json"), cp, doc, 1, S, 11.0, "2026-12-03T23:11:00.000000Z")
    _part_full(str(r1 / "_lost" / "a1" / "l2-fx-geomfea-m1" / "funnel_l2_geom-fea_coarse_s01of2.json"), cp, doc, 1, S, 99.0,
               "2026-12-03T23:30:00.000000Z")
    _part_full(str(r2 / "l2-fx-geomfea-m1" / "funnel_l2_geom-fea_coarse_s01of2.json"), cp, doc, 1, S, 12.0, "2026-12-03T23:20:00.000000Z")
    late0 = L2.mine(doc, S, [0])[0]["stages"][0]["id"]
    _part_full(str(r2 / "l2-fx-geomfea-m0" / "funnel_l2_geom-fea_coarse_s00of2.json"), cp, doc, 0, S, 13.0, "2026-12-03T23:25:00.000000Z",
               drop=late0)
    (r2 / "l2-fx-geomfea-m0" / "funnel_l2_geom-fea_coarse_s00of2_cut.json").write_text('{"level": 2, "shard"')   # обрезанная выгрузка
    dirs = [str(r1), str(r2 / "l2-fx-geomfea-m0"), str(r2 / "l2-fx-geomfea-m1")]          # весь прогон 1 (с _lost/) и папки задач 2
    args = L2.argparse.Namespace(cases=cp, inp=dirs, what="geom,fea", shards=S, out_dir=str(tmp_path / "m"))
    assert L2.merge(args) == 0
    r = json.load(open(tmp_path / "m" / "funnel_l2_results.json", encoding="utf-8"))
    sup = {x["part"]: x for x in r["superseded"]}
    assert "RID2_FIXTURE/l2-fx-geomfea-m1" in sup["geom:s1"]["kept"] and sup["geom:s1"]["kept_complete"]
    assert "RID1_FIXTURE/l2-fx-geomfea-m0" in sup["geom:s0"]["kept"]                   # поздняя копия части 0 неполна
    assert len(r["skipped_lost"]) == 1 and len(r["unreadable"]) == 1 and r["completeness"]["ok"]
    args_l = L2.argparse.Namespace(cases=cp, inp=dirs + [str(r1 / "_lost")], what="geom,fea", shards=S, out_dir=str(tmp_path / "m2"))
    assert L2.merge(args_l) == 0                                                       # корень _lost/ в --in тоже не подмешивается
    r_l = json.load(open(tmp_path / "m2" / "funnel_l2_results.json", encoding="utf-8"))
    assert {x["part"]: x["kept"] for x in r_l["superseded"]} == {k: v["kept"] for k, v in sup.items()} and len(r_l["skipped_lost"]) == 2
    _part_full(str(r2 / "l2-fx-geomfea-m1" / "funnel_l2_geom-fea_coarse_s01of2_copy.json"), cp, doc, 1, S, 14.0, "2026-12-03T23:20:00.000000Z")
    os.utime(r2 / "l2-fx-geomfea-m1" / "funnel_l2_geom-fea_coarse_s01of2_copy.json",
             (0, os.path.getmtime(r2 / "l2-fx-geomfea-m1" / "funnel_l2_geom-fea_coarse_s01of2.json")))
    with pytest.raises(SystemExit):                                                    # одно время, разное содержание
        L2.merge(args)


def test_merge_geom_from_previous_run(tmp_path):
    """колёса - из частей прежнего прогона (--geom-in, --geom-cases), прочность - из нового; разные колёса - отказ"""
    src = _top50(tmp_path, [_variant(r) for r in range(1, 5)])
    old, new = str(tmp_path / "cases_old.json"), str(tmp_path / "cases_new.json")
    d_old = L2.prepare(src, 50, old, date="2026-12-01")
    d_new = L2.prepare(src, 50, new, date="2026-12-03")
    assert L2._sha(old) != L2._sha(new) and L2._stage_fp(d_old) == L2._stage_fp(d_new)
    S = 2
    for k in range(S):
        _part_full(str(tmp_path / "runs" / "G" / f"l2-fx-geomfea-m{k}" / f"funnel_l2_geom-fea_coarse_s{k:02d}of2.json"), old, d_old, k, S,
                   code={"routes/gtu/funnel/funnel_l2.py": "FIXTURE-old"})
        vs = L2.mine(d_new, S, [k])
        p = tmp_path / "runs" / "F" / f"l2-fx-fea-m{k}" / f"funnel_l2_fea_coarse_s{k:02d}of2.json"
        p.parent.mkdir(parents=True)
        p.write_text(json.dumps(dict(level=2, cases=os.path.basename(new), cases_sha256=L2._sha(new), shard=k, shards=S,
                                     code_sha256={"routes/gtu/funnel/funnel_l2.py": "FIXTURE-new"},
                                     results=dict(fea={d["id"]: dict(burst_margin_120=1.1, life_local_h=1e6) for v in vs for d in v["disks"]}))))
    args = L2.argparse.Namespace(cases=new, inp=[str(tmp_path / "runs" / "F" / f"l2-fx-fea-m{k}") for k in range(S)], what="geom,fea",
                                 shards=S, out_dir=str(tmp_path / "m"), geom_in=[str(tmp_path / "runs" / "G" / f"l2-fx-geomfea-m{k}")
                                                                                 for k in range(S)], geom_cases=old, geom_shards=None)
    assert L2.merge(args) == 0
    r = json.load(open(tmp_path / "m" / "funnel_l2_results.json", encoding="utf-8"))
    assert r["completeness"]["ok"] and r["n_pass"] == 4 and r["inputs"][1]["stages_same"] and r["code_sha256"]["routes/gtu/funnel/funnel_l2.py"] == "FIXTURE-new"
    assert all(row["geom_ok"] for row in r["rows"])
    args_main = L2.argparse.Namespace(**dict(vars(args), inp=[str(tmp_path / "runs" / "G" / "l2-fx-geomfea-m0")], geom_in=None, geom_cases=None))
    with pytest.raises(SystemExit):                                                    # части прежнего прогона без --geom-cases
        L2.merge(args_main)
    d_bad = json.load(open(old, encoding="utf-8"))
    d_bad["variants"][0]["stages"][0]["args"]["d2"] += 0.01
    json.dump(d_bad, open(old, "w", encoding="utf-8"), ensure_ascii=False)
    for k in range(S):                       # части - по изменённому файлу (sha совпадает): отказ может дать только сверка колёс
        pg = tmp_path / "runs" / "G" / f"l2-fx-geomfea-m{k}" / f"funnel_l2_geom-fea_coarse_s{k:02d}of2.json"
        pd = json.load(open(pg, encoding="utf-8"))
        pd["cases_sha256"] = L2._sha(old)
        pg.write_text(json.dumps(pd, ensure_ascii=False))
    with pytest.raises(SystemExit, match="колёса"):                                    # колёса разные - колёса прежнего прогона не годятся
        L2.merge(args)


def test_wheel_priority_flagged_first(cases, tmp_path, monkeypatch):
    """колёса с предсказанными предупреждениями impeller.py - первыми в пуле (1 поток: порядок вызовов = порядок пула); rc timeout -
    отказ колеса в итоге и список geom_timeouts"""
    doc, cp = cases
    monkeypatch.setattr(L2, "fea_preflight", lambda disks: [])
    last = doc["variants"][-1]["stages"][-1]["id"]
    monkeypatch.setattr(L2, "wheel_flags", lambda stages: ({last: dict(first=True, why=["D1s/D2 0.800 > 0.75 (FIXTURE)"])}, None))
    order, tmo = [], []

    def geom(st, *a, **k):                    # вызов пула: _geom_one(st, work, level, no_mesh, timeout_s)
        order.append(st["id"])
        tmo.append(a[3] if len(a) > 3 else k.get("timeout_s"))
        return st["id"], dict(rc="timeout" if st["id"] == last else 0, seconds=0.1)
    monkeypatch.setattr(L2, "_geom_one", geom)
    monkeypatch.setattr(L2, "_fea_one", lambda d, *a, **k: (d["id"], dict(burst_margin_120=1.2, life_local_h=1e6)))
    args = L2.argparse.Namespace(cases=cp, what="geom,fea", shards=2, shard="all", workers=1, level="coarse", no_mesh=False, wheel_timeout=5,
                                 base_strategy=None, job_max_min=60.0, dry=False, stage=None, pfracs=None, tag="", work=str(tmp_path / "w"),
                                 out=str(tmp_path / "o"))
    assert L2.run(args) == 0
    assert order[0] == last and len(order) == sum(len(v["stages"]) for v in doc["variants"])
    assert set(tmo) == {5}                                                             # --wheel-timeout доходит до каждого колеса
    k = next(k for k in range(2) if any(s["id"] == last for v in L2.mine(doc, 2, [k]) for s in v["stages"]))
    p = json.load(open(tmp_path / "o" / f"funnel_l2_geom-fea_coarse_s{k:02d}of2.json", encoding="utf-8"))
    assert p["wheel_priority"]["first"] == [last] and p["finished_utc"].endswith("Z")
    assert list(p["results"]["geom"])[-1] == last                                      # порядок ключей в части - как в заданиях
    assert L2.merge(L2.argparse.Namespace(cases=cp, inp=str(tmp_path / "o"), what="geom,fea", shards=2, out_dir=str(tmp_path / "m"))) == 0
    r = json.load(open(tmp_path / "m" / "funnel_l2_results.json", encoding="utf-8"))
    row = next(x for x in r["rows"] if x["key"] == doc["variants"][-1]["key"])
    assert r["geom_timeouts"] == [last] and not row["pass"] and any("код timeout" in f for f in row["fails"])


def test_wheel_flags_predicts_impeller_warnings():
    """одномерная увязка impeller.Impeller (без Gmsh): D1s/D2 > 0,75 - first; обычное колесо - нет (аргументы FIXTURE)"""
    try:
        sys.path.append(os.path.dirname(L2.IMPELLER))
        import impeller  # noqa: F401
    except Exception as e:                                                             # noqa: BLE001
        pytest.skip(f"impeller.py не импортируется: {e}")
    base = dict(m=3.0, pr=3.0, rpm=30000.0, d2=0.30, z=11, b2=0.02, beta2b=40.0, d1s=0.18, nu=0.4, gap=3e-4, t01=288.15, p01=101325.0)
    big = dict(base, d1s=0.24)
    fast = dict(base, rpm=45000.0, pr=4.0, d1s=0.20)                                   # трансзвуковой вход при D1s/D2 0,67
    fl, err = L2.wheel_flags([dict(id="fx_ok", args=base), dict(id="fx_big", args=big), dict(id="fx_bad", args=dict(base, pr=0.5)),
                              dict(id="fx_fast", args=fast)])
    assert fl["fx_fast"]["first"] and fl["fx_fast"]["M1s_rel"] > L2.WARN_M1S_REL and fl["fx_fast"]["D1s_D2"] < L2.WARN_D1S_D2
    assert len(fl["fx_fast"]["why"]) == 1 and fl["fx_fast"]["why"][0].startswith("M1s,отн")
    assert err is None and not fl["fx_ok"]["first"] and fl["fx_ok"]["D1s_D2"] == pytest.approx(0.6, abs=1e-3)
    assert fl["fx_big"]["first"] and fl["fx_big"]["D1s_D2"] == pytest.approx(0.8, abs=1e-3) and "D1s/D2" in fl["fx_big"]["why"][0]
    assert fl["fx_bad"]["first"] and "увязка" in fl["fx_bad"]["why"][0]


def test_radial_disk_material_by_concept(tmp_path):
    """диск радиальной турбины - сплав концепции (как уровень 1): CM247LC - плотность 8500, ползучесть +25 K; K418 - 8000, 0 K"""
    doc = L2.prepare(_top50(tmp_path, [_variant_oc(1)]), 50, str(tmp_path / "c.json"))
    t = next(d for d in doc["variants"][0]["disks"] if d["id"].endswith(":turb"))
    m = t["case"]["material"]
    assert isinstance(m, dict) and m["alloy"] == "CM247LC" and m["density"] == pytest.approx(L2.ST.MK.MAT["CM247LC"]["rho"])
    assert "CM247LC" in t["case"]["note"]
    assert m["creep_l1"]["dT_cap"] == 25.0 and "lmp" not in m
    k = L2.alloy_material("K418")
    base = json.load(open(L2.FEA_MATERIALS, encoding="utf-8"))["in713c"]
    assert k["density"] == pytest.approx(8000.0) and k["creep_l1"]["dT_cap"] == 0.0
    assert k["uts_MPa"] == base["uts_MPa"] and L2.alloy_material("in713c") == "in713c"
    if shutil.which("ccx"):
        c = dict(t["case"], mesh=dict(nr=20, nz=4))
        r = L2.run_disk(c, str(tmp_path / "d"))
        assert r["equilibrium_ok"] and math.isfinite(r["burst_margin_120"]) and r["creep"]["dT_cap"] == 25.0
        assert r["life_local_h"] == pytest.approx(L2.ST.rupture_hours(r["creep"]["local_at"]["vm_MPa"], r["creep"]["local_at"]["T_C"], 25.0)[0])


def test_make_jobs_fea_only(tmp_path):
    """--l2-fea-only: задачи только fea (>= 10 частей, каждая ровно раз), merge - папки задач fea и geomfea прежнего прогона;
    отказы: меньше 10 частей, разные колёса, задания без дисков *_upper"""
    import make_jobs_l23 as MJ
    src = _top50(tmp_path, [_variant(r) for r in range(1, 8)])
    old, new = str(tmp_path / "cases_old.json"), str(tmp_path / "cases_new.json")
    L2.prepare(src, 50, old, date="2026-12-01")
    L2.prepare(src, 50, new, date="2026-12-03")
    gj = tmp_path / "jobs_geom_FIXTURE.json"
    gj.write_text(json.dumps(dict(jobs=[dict(name="l2-fx-geomfea-m0"), dict(name="l2-fx-geomfea-m1")],
                                  input=dict(shards=dict(geomfea=10), cases_sha256=L2._sha(old))), ensure_ascii=False))
    d = MJ.level2_fea_only(src, old, new, "fx", 10, 2, "RID_FIXTURE", str(gj))
    assert [j["name"] for j in d["jobs"]] == ["l2-fx-fea-m0", "l2-fx-fea-m1"] and all("--what fea " in j["command"] for j in d["jobs"])
    got = sorted(int(x) for j in d["jobs"] for x in j["command"].split("--shard ")[1].split()[0].split(","))
    assert got == list(range(10)) and d["estimate"]["disks"] == 70 and d["estimate"]["disks_sens"] == 42
    cmd = d["merge"]["commands"][0]
    assert "--geom-in" in cmd and "RID_FIXTURE/l2-fx-geomfea-m1" in cmd and "<run_id>/l2-fx-fea-m0" in cmd and f"--geom-cases {old}" in cmd
    assert d["gates"]["decision"]["ok"] and not d["gates"]["geom_parts"]["ok"] and d["estimate"]["upper_bound_usd"]["total"] > 0
    assert all(j["container_setup"][0].startswith("printf ") for j in d["jobs"])
    assert "тот же" in d["gates"]["stages_same"]["note"]
    src2 = _top50(tmp_path, [dict(_variant(r), calculix=dict(comp1=dict(burst_margin=1.2))) for r in range(1, 8)],
                  name="top50_v2_SYNTHETIC.json")                                      # отбор дополнен итогами CalculiX уровня 1
    new2 = str(tmp_path / "cases_new2.json")
    L2.prepare(src2, 50, new2, date="2026-12-03")
    d2 = MJ.level2_fea_only(src2, old, new2, "fx", 10, 2, "RID_FIXTURE", str(gj))       # колёса - по прежней версии отбора: годятся
    assert "прежней версии" in d2["gates"]["stages_same"]["note"] and d2["input"]["geom_cases_top50_sha256"] != d2["input"]["top50_sha256"]
    with pytest.raises(SystemExit):
        MJ.level2_fea_only(src, old, new2, "fx", 10, 2, "RID_FIXTURE", str(gj))          # новые задания - не по указанному отбору
    with pytest.raises(SystemExit):
        MJ.level2_fea_only(src, old, new, "fx", 9, 2, "RID_FIXTURE", str(gj))           # меньше 10 частей
    nd = json.load(open(new, encoding="utf-8"))
    for v in nd["variants"]:
        v["disks"] = [x for x in v["disks"] if not x.get("sens")]
    bad = str(tmp_path / "cases_nosens.json")
    json.dump(nd, open(bad, "w", encoding="utf-8"), ensure_ascii=False)
    with pytest.raises(SystemExit):
        MJ.level2_fea_only(src, old, bad, "fx", 10, 2, "RID_FIXTURE", str(gj))          # задания без решения «a»
    od = json.load(open(old, encoding="utf-8"))
    od["variants"][1]["stages"][0]["args"]["b2"] += 0.001
    json.dump(od, open(old, "w", encoding="utf-8"), ensure_ascii=False)
    with pytest.raises(SystemExit):
        MJ.level2_fea_only(src, old, new, "fx", 10, 2, "RID_FIXTURE", str(gj))          # колёса разные


def test_make_jobs_l23_disc_drop_texts_follow_constant(cases, tmp_path, monkeypatch):
    """тексты новых файлов задач уровня 2 - пояснение решения «a», need ворот owner_axial_disc_T, _comment --l2-fea-only и note ворот
    decision - берут перепад «лопатка − обод» из funnel_space.T41_DISC_DROP (сейчас 132 K), числом он не записан: подмена константы
    (FIXTURE 77 K) меняет все тексты; замер пробы в пояснении помечен 150 K (проба собрана до решения (b))"""
    import funnel_space as FS
    import make_jobs_l23 as MJ
    doc, cp = cases
    top = str(tmp_path / "top50_SYNTHETIC.json")
    old, new = str(tmp_path / "cases_old.json"), str(tmp_path / "cases_new.json")
    L2.prepare(top, 50, old, date="2026-12-01")
    L2.prepare(top, 50, new, date="2026-12-03")
    gj = tmp_path / "jobs_geom_FIXTURE.json"
    gj.write_text(json.dumps(dict(jobs=[dict(name="l2-fx-geomfea-m0")], input=dict(shards=dict(geomfea=10), cases_sha256=L2._sha(old))),
                             ensure_ascii=False))

    def texts():
        ow = MJ.level2_from_cases(top, cp, "syn", 10, 3, 10)["gates"]["geomfea"]["owner_axial_disc_T"]
        f = MJ.level2_fea_only(top, old, new, "fx", 10, 2, "RID_FIXTURE", str(gj))
        return ow["decision_note"], ow["need"], f["_comment"], f["gates"]["decision"]["note"]

    assert MJ.disc_drop_K() == FS.T41_DISC_DROP == L2.T_DISC_RIM_DROP == 132.0
    for drop in (132, 77):
        if drop != 132:
            monkeypatch.setattr(FS, "T41_DISC_DROP", float(drop))                       # FIXTURE: другой перепад
        note, need, comment, note2 = texts()
        assert note == note2 == MJ.axial_disc_decision_note()
        assert f"на {drop} K холоднее лопатки, как уровень 1" in note and "Замер при перепаде 150 K - проба" in note
        assert "при решении 03.12.2026 - 150 K" in note                                  # история решения - прежние 150 K
        assert f"при ободе на {drop} K холоднее" in need and f"обод Tb - {drop} K, без отверстия" in comment
        assert not any("Tb - 150)" in t or "на 150 K холоднее" in t or "обод Tb - 150," in t for t in (note, need, comment))


def test_readme_150k_make_jobs_l23_matches_code_and_files():
    """README узла, перепад 132 K: строка таблицы «было/стало» о make_jobs_l23 и пункт «Где 150 K остаётся и почему» о нём совпадают с
    кодом и файлами. Тексты новых файлов задач берут T41_DISC_DROP - пункт не говорит, что они описывают закоммиченные задания;
    названные в пункте файлы задач - ровно файлы make_jobs_l23 со «150 K» в тексте перепада, у каждого блок launched (их не
    перезаписывают); каждая строка make_jobs_l23.py со «150 K» - история (решение 03.12, замер пробы, задания v3.1)"""
    import glob
    import re
    readme = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()
    head, rest = readme.split("\nГде 150 K остаётся и почему:\n")
    sec = rest.split("\nОстальные «150» в узле")[0]
    items = [x for x in re.split(r"\n- ", "\n" + sec.strip())[1:] if x.startswith("`make_jobs_l23.py`")]
    assert len(items) == 1, items
    item = items[0]
    assert "Описывают закоммиченные задания" not in item and "T41_DISC_DROP" in item
    for marker in ("при решении 03.12.2026", "Замер при", "funnel_l2_probe_v31_fea_results.json", "launched"):
        assert marker in item, marker
    rows = [ln for ln in head.split("\n|")[-12:] if ln.startswith(" `make_jobs_l23.py`")]
    assert len(rows) == 1 and "disc_drop_K()" in rows[0] and "T41_DISC_DROP" in rows[0], rows
    t = re.search(r"test_funnel_l2\.py::(\w+)", rows[0]).group(1)
    assert t == "test_make_jobs_l23_disc_drop_texts_follow_constant" and callable(globals().get(t))
    named = set(re.findall(r"`(jobs_l2[\w.]*\.json)`", item))
    with150 = set()
    for f in sorted(glob.glob(os.path.join(HERE, "jobs_*.json"))):
        d = json.load(open(f, encoding="utf-8"))
        txt = json.dumps(d, ensure_ascii=False)
        if "make_jobs_l23" in d.get("_comment", "") and re.search(r"Tb - 150\b|на 150 K холоднее", txt):
            with150.add(os.path.basename(f))
    assert named == with150 == {"jobs_l2_v3.json", "jobs_l2_v31_fea.json"}, (named, with150)
    for f in named:
        assert json.load(open(os.path.join(HERE, f), encoding="utf-8"))["launched"]["commit"], f
    history = ("при решении 03.12.2026 - 150 K", "Замер при перепаде 150 K", "собраны при 150 K", "150 K - до решения (b)",
               "замер пробы - при 150 K")
    src = [ln for ln in open(os.path.join(HERE, "make_jobs_l23.py"), encoding="utf-8") if "150 K" in ln or re.search(r"Tb - 150\b", ln)]
    assert src and all(any(h in ln for h in history) for ln in src), [ln for ln in src if not any(h in ln for h in history)]


# --------------------------------------------------------------------------- проверка 04.12.2026: кривая ползучести, поле, стяжка, слияние
@pytest.mark.skipif(shutil.which("ccx") is None, reason="нет ccx")
def test_creep_l1_nodes_matches_disk_py(tmp_path):
    """ресурс по кривой уровня 1 во всех узлах (creep_l1_nodes) при dT_cap = 0 - тот же, что disk.py считает по in713c: те же узлы,
    напряжения, температуры, кривая (FIXTURE-диск; K418 с плотностью IN-713C против in713c)"""
    DK = L2._disk_module()
    c = L2._axial_disc_case("fixture_nc", dict(R=0.12, sigma_d_MPa=300.0, t_rim=0.025), 21000.0, 900.0)
    c["mesh"] = dict(nr=20, nz=4)
    ra = DK.run_case(dict(c, material="in713c"), workdir=str(tmp_path / "a"), keep=False)
    m = L2.alloy_material("K418")
    m["density"] = json.load(open(L2.FEA_MATERIALS, encoding="utf-8"))["in713c"]["density"]
    rb = L2.run_disk(dict(c, material=m), str(tmp_path / "b"))
    assert not ra["creep"]["local_extrapolated"] and not rb["creep"]["local_extrapolated"] and rb["creep"]["nodes"] > 100
    assert rb["life_local_h"] == pytest.approx(ra["creep"]["local_min_h"], rel=1e-6)
    assert rb["life_s1_h"] == pytest.approx(ra["creep"]["local_s1_min_h"], rel=1e-6)
    assert rb["creep"]["local_at"]["r_mm"] == pytest.approx(ra["creep"]["local_at"]["r_mm"])
    assert rb["burst_margin_120"] == pytest.approx(ra["burst"]["margin"] / L2.ST.OVERSPEED) and not (tmp_path / "b").exists()
    assert set(L2.ST.run_disk_fea(dict(c, material="in713c"), str(tmp_path / "c"))) <= set(rb)        # поля - как у run_disk_fea


def test_shifted_lmp_points_are_not_level1():
    """почему у сплава уровня 1 нет блока lmp: точки IN-713C со сдвигом температуры на dT_cap (прежний alloy_material) дают в disk.py у
    IN718 ресурс в разы больше кривой уровня 1, а in713c при T - dT_cap - ровно её (точка FIXTURE: σ 370 МПа, T 500 °C)"""
    DK = L2._disk_module()
    base = json.load(open(L2.FEA_MATERIALS, encoding="utf-8"))["in713c"]["lmp"]
    dT = L2.ST.creep_material("IN718")[0]
    shifted = DK.LMP(dict(C=base["C"], data=[[r[0] + dT, r[1], r[2]] for r in base["data"]]))
    l1 = L2.ST.rupture_hours(370.0, 500.0, dT)[0]
    assert shifted.life_h(370.0, 500.0)[0] / l1 > 3.0
    assert DK.LMP(base).life_h(370.0, 500.0 - dT)[0] == pytest.approx(l1, rel=1e-6)
    for a in ("IN718", "CM247LC", "K418", "Haynes282"):
        m = L2.alloy_material(a)
        assert "lmp" not in m and m["creep_l1"]["dT_cap"] == L2.ST.creep_material(a)[0]


@pytest.mark.skipif(shutil.which("ccx") is None, reason="нет ccx")
def test_isothermal_disc_is_level1_field(tmp_path):
    """изотермический диск при T обода «a» (*_iso - поле уровня 1): запас при 120 % - запас уровня 1 sqrt(σв(T обода) / σ_d) / 1,2
    (сплошной равнопрочный диск, σθ,ср = σ_d) в пределах 0,5 %: вердикт по запасу повторяет проект уровня 1. Перепад ступицы вердикта
    запас и ресурс только поднимает (FIXTURE-диск CM247LC)"""
    disc = dict(R=0.12, sigma_d_MPa=300.0, t_rim=0.025, material="CM247LC")
    out = {}
    for tag, hd in (("hub", L2.T_HUB_DROP), ("iso", 0.0)):
        c = L2._axial_disc_case(f"fixture_iso_{tag}", disc, 21000.0, 900.0, "a", 0.0, hd)
        c["mesh"] = dict(nr=20, nz=4)
        out[tag] = L2.run_disk(c, str(tmp_path / tag))
    T_rim = 900.0 - L2.T_DISC_RIM_DROP
    l1 = math.sqrt(L2.ST._uts("in713c", T_rim)[0] / disc["sigma_d_MPa"]) / L2.ST.OVERSPEED
    assert out["iso"]["burst_margin_120"] == pytest.approx(l1, rel=5e-3)
    assert out["hub"]["burst_margin_120"] >= out["iso"]["burst_margin_120"]
    assert out["hub"]["life_local_h"] >= out["iso"]["life_local_h"]


def test_sens_burst_tolerance_isothermal_only():
    """допуск запаса - только колонка isothermal: запас 0,9995 - шум решения ccx у диска, равного уровню 1 по построению (проба v3.1:
    0,99999), колонка проходит; 0,998 - нет. upper_bound и bore_sens (физическое значение) и вердикт допуска не имеют. Числа FIXTURE"""
    assert 0.0 < L2.SENS_BURST_TOL <= 1e-3
    assert L2.SENS_COLUMNS["iso"]["burst_tol"] == L2.SENS_BURST_TOL
    assert all("burst_tol" not in c for k, c in L2.SENS_COLUMNS.items() if k != "iso")
    main = ["rF:turb_disc", "rF:comp1"]
    sens = {"rF:turb_disc_x": dict(sens="iso", of="rF:turb_disc")}

    def col(b_x, tol):
        res = {"rF:turb_disc": dict(burst_margin_120=1.02, life_local_h=9e5), "rF:comp1": dict(burst_margin_120=1.3),
               "rF:turb_disc_x": dict(burst_margin_120=b_x, life_local_h=8e5)}
        return L2._sens_column(res, main, sens, "iso", tol)

    ok, bad, strict = col(0.9995, L2.SENS_BURST_TOL), col(0.998, L2.SENS_BURST_TOL), col(0.9995, 0.0)
    assert ok["pass_strength"] and ok["replaced"]["pass_strength"] and ok["replaced"]["discs"] == ["turb_disc_x"]
    assert not bad["pass_strength"] and not bad["replaced"]["pass_strength"]
    assert not strict["pass_strength"] and not strict["replaced"]["pass_strength"]      # колонки без допуска (upper, bore)
    assert ok["burst_120_min"] == 0.9995 and bad["replaced"]["burst_120_min"] == 0.998
    assert 0.9995 < L2.PASS["burst_120_min"]                  # в вердикте тот же запас - отказ
    assert L2._sens_column({}, main, {}, "iso") is None


def test_merge_tie_bolt_assembled_rotor(tmp_path):
    """сборный ротор: стяжка сквозь диск турбины (turb_disc_bore) прочность не проходит - tie_bolt.stub_end_required и строка в notes,
    не отказ; у сварного ротора пометки нет (числа FIXTURE)"""
    v1 = _variant(1)
    v1["concept"]["rotor_join"] = "сборный"
    cp = str(tmp_path / "c.json")
    doc = L2.prepare(_top50(tmp_path, [v1, _variant(2)]), 50, cp)
    assert doc["variants"][0]["rotor_join"] == "сборный"
    pdir = tmp_path / "parts"
    pdir.mkdir()
    for k in range(2):
        vs = L2.mine(doc, 2, [k])
        fea = {d["id"]: dict(burst_margin_120=0.885 if d["id"].endswith("_bore") else 1.05, life_local_h=1e6) for v in vs for d in v["disks"]}
        _part(pdir / f"funnel_l2_t_s{k}.json", cp, k, 2, dict(geom={s["id"]: dict(rc=0) for v in vs for s in v["stages"]}, fea=fea))
    assert L2.merge(L2.argparse.Namespace(cases=cp, inp=str(pdir), what="geom,fea", shards=2, out_dir=str(tmp_path / "m"))) == 0
    r = json.load(open(tmp_path / "m" / "funnel_l2_results.json", encoding="utf-8"))
    by = {x["key"]: x for x in r["rows"]}
    t = by["r01_j101"]["tie_bolt"]
    assert by["r01_j101"]["pass"] and t["stub_end_required"] and t["turb_disc_bore"]["burst_120"] == 0.885
    assert any("стяжка заканчивается в цапфе" in n for n in by["r01_j101"]["notes"]) and by["r01_j101"]["rotor_join"] == "сборный"
    assert "tie_bolt" not in by["r02_j102"] and r["tie_bolt"]["stub_end_required"] == ["r01_j101"] and r["tie_bolt"]["n"] == 1


def test_merge_latest_by_finished_utc_not_file_time(cases, tmp_path):
    """runner.py collect ставит файлу время скачивания: копия части, посчитанная позже (finished_utc), но скачанная раньше, - всё равно
    берётся она, а не та, у которой время файла позже"""
    doc, cp = cases
    S = 2
    late = tmp_path / "runs" / "R2_FIXTURE" / "l2-fx-geomfea-m1" / "funnel_l2_geom-fea_coarse_s01of2.json"
    early = tmp_path / "runs" / "R1_FIXTURE" / "l2-fx-geomfea-m1" / "funnel_l2_geom-fea_coarse_s01of2.json"
    _part_full(str(late), cp, doc, 1, S, 22.0, "2026-12-04T03:00:00.000000Z")
    _part_full(str(early), cp, doc, 1, S, 11.0, "2026-12-04T01:00:00.000000Z")
    os.utime(late, (1_000_000, 1_000_000))
    os.utime(early, (2_000_000, 2_000_000))
    _part_full(str(tmp_path / "runs" / "R1_FIXTURE" / "l2-fx-geomfea-m0" / "funnel_l2_geom-fea_coarse_s00of2.json"), cp, doc, 0, S)
    args = L2.argparse.Namespace(cases=cp, inp=[str(tmp_path / "runs" / "R1_FIXTURE"), str(tmp_path / "runs" / "R2_FIXTURE")],
                                 what="geom,fea", shards=S, out_dir=str(tmp_path / "m"))
    assert L2.merge(args) == 0
    r = json.load(open(tmp_path / "m" / "funnel_l2_results.json", encoding="utf-8"))
    sup = {x["part"]: x for x in r["superseded"]}
    assert "R2_FIXTURE/l2-fx-geomfea-m1" in sup["geom:s1"]["kept"]
    assert next(x for x in r["inputs"] if x.get("part") == "geom:s1")["finished_utc"] == "2026-12-04T03:00:00.000000Z"


def test_merge_geom_parts_from_launched_cases_version(tmp_path):
    """части колёс посчитаны по версии файла заданий из клона при запуске (те же колёса, другое поле date - как у 4c2c и f058984):
    одна текущая версия в --geom-cases - отказ; обе версии - слияние, в итоге sha256 частей колёс"""
    src = _top50(tmp_path, [_variant(r) for r in range(1, 5)])
    cur, at_launch, new = (str(tmp_path / f"cases_{x}.json") for x in ("cur", "launch", "new"))
    L2.prepare(src, 50, cur, date="2026-12-03")
    d_l = L2.prepare(src, 50, at_launch, date="2026-11-14")
    d_new = L2.prepare(src, 50, new, date="2026-12-04")
    S = 2
    for k in range(S):
        _part_full(str(tmp_path / "runs" / "G" / f"l2-fx-geomfea-m{k}" / f"funnel_l2_geom-fea_coarse_s{k:02d}of2.json"), at_launch, d_l, k, S)
        vs = L2.mine(d_new, S, [k])
        p = tmp_path / "runs" / "F" / f"l2-fx-fea-m{k}" / f"funnel_l2_fea_coarse_s{k:02d}of2.json"
        p.parent.mkdir(parents=True)
        p.write_text(json.dumps(dict(level=2, cases=os.path.basename(new), cases_sha256=L2._sha(new), shard=k, shards=S,
                                     results=dict(fea={d["id"]: dict(burst_margin_120=1.1, life_local_h=1e6) for v in vs for d in v["disks"]}))))
    base = dict(cases=new, inp=[str(tmp_path / "runs" / "F" / f"l2-fx-fea-m{k}") for k in range(S)], what="geom,fea", shards=S,
                out_dir=str(tmp_path / "m"), geom_in=[str(tmp_path / "runs" / "G" / f"l2-fx-geomfea-m{k}") for k in range(S)], geom_shards=None)
    with pytest.raises(SystemExit, match="другому файлу заданий"):
        L2.merge(L2.argparse.Namespace(**base, geom_cases=[cur]))
    assert L2.merge(L2.argparse.Namespace(**base, geom_cases=[cur, at_launch])) == 0
    r = json.load(open(tmp_path / "m" / "funnel_l2_results.json", encoding="utf-8"))
    assert r["completeness"]["ok"] and r["inputs"][1]["parts_cases_sha256"] == [L2._sha(at_launch)]


def test_make_jobs_fea_only_checks_separately(tmp_path, monkeypatch):
    """--l2-fea-only: каждая сверка ловит своё (находка: «колёса разные» ловила соседняя сверка sha256): колёса разные при совпавшем
    sha в файле задач; sha файла задач другой при тех же колёсах; диск вердикта при ободе = T лопатки; прогон колёс с коммитом
    запуска - сверка по версии файла заданий в нём (git show), merge получает обе версии"""
    import make_jobs_l23 as MJ
    src = _top50(tmp_path, [_variant(r) for r in range(1, 8)])
    old, new, at_launch = (str(tmp_path / f"cases_{x}.json") for x in ("old", "new", "launch"))
    L2.prepare(src, 50, old, date="2026-12-01")
    L2.prepare(src, 50, new, date="2026-12-03")
    L2.prepare(src, 50, at_launch, date="2026-11-14")
    gj = tmp_path / "jobs_geom_FIXTURE.json"

    def jobs(sha, launched=None):
        d = dict(jobs=[dict(name="l2-fx-geomfea-m0"), dict(name="l2-fx-geomfea-m1")], input=dict(shards=dict(geomfea=10), cases_sha256=sha))
        if launched:
            d["launched"] = dict(run_id="RID_FIXTURE", commit=launched)
        gj.write_text(json.dumps(d, ensure_ascii=False))
    jobs(L2._sha(old))
    assert MJ.level2_fea_only(src, old, new, "fx", 10, 2, "RID_FIXTURE", str(gj))["input"]["geom_cases_launched"] is None
    jobs("0" * 64)
    with pytest.raises(SystemExit, match="изменился"):                                 # те же колёса, sha файла задач другой
        MJ.level2_fea_only(src, old, new, "fx", 10, 2, "RID_FIXTURE", str(gj))
    od = json.load(open(old, encoding="utf-8"))
    od["variants"][1]["stages"][0]["args"]["b2"] += 0.001
    bad_old = str(tmp_path / "cases_old_bad.json")
    json.dump(od, open(bad_old, "w", encoding="utf-8"), ensure_ascii=False)
    jobs(L2._sha(bad_old))
    with pytest.raises(SystemExit, match="колёса"):                                    # sha совпал, колёса разные
        MJ.level2_fea_only(src, bad_old, new, "fx", 10, 2, "RID_FIXTURE", str(gj))
    nd = json.load(open(new, encoding="utf-8"))
    c = next(d for d in nd["variants"][0]["disks"] if d["id"].endswith(":turb_disc"))["case"]
    c["bound"], c["T_C"]["T"] = "upper", [x + L2.T_DISC_RIM_DROP for x in c["T_C"]["T"]]
    mut = str(tmp_path / "cases_upper_verdict.json")
    json.dump(nd, open(mut, "w", encoding="utf-8"), ensure_ascii=False)
    assert not MJ._disc_bounds_in(nd)
    jobs(L2._sha(old))
    with pytest.raises(SystemExit, match="«a»"):                                       # диск вердикта при ободе = T лопатки
        MJ.level2_fea_only(src, old, mut, "fx", 10, 2, "RID_FIXTURE", str(gj))
    nd = json.load(open(new, encoding="utf-8"))
    case = next(d for d in nd["variants"][0]["disks"] if d["id"].endswith(":turb_disc"))["case"]
    case["material"] = L2.alloy_material("IN718")
    assert MJ._creep_l1_in(nd)
    case["material"]["lmp"] = dict(C=20.0, data=[])                                   # прежний вид: точки со сдвигом
    assert not MJ._creep_l1_in(nd)
    # прогон колёс уже запущен по коммиту: части несут sha версии файла заданий в нём
    blobs = {old: open(at_launch, "rb").read(), str(gj): json.dumps(dict(input=dict(cases_sha256=L2._sha(at_launch)))).encode()}
    monkeypatch.setattr(MJ, "_git_show", lambda commit, path: blobs.get(path) if commit == "FIXTURE0" else None)
    jobs(L2._sha(old), launched="FIXTURE0")
    d = MJ.level2_fea_only(src, old, new, "fx", 10, 2, "RID_FIXTURE", str(gj))
    lg = d["input"]["geom_cases_launched"]
    assert lg["sha256"] == L2._sha(at_launch) and not lg["same_as_current"] and d["gates"]["geom_cases_launched"]["ok"]
    c0, c1 = d["merge"]["commands"]
    assert c0 == f"git show FIXTURE0:{old} > {lg['extract']}" and f"--geom-cases {old} {lg['extract']} " in c1
    jobs(L2._sha(old), launched="FIXTURE_MISSING")
    with pytest.raises(SystemExit, match="коммите запуска"):
        MJ.level2_fea_only(src, old, new, "fx", 10, 2, "RID_FIXTURE", str(gj))
    blobs[old] = open(bad_old, "rb").read()
    jobs(L2._sha(old), launched="FIXTURE0")
    with pytest.raises(SystemExit, match="колёса"):                                    # в коммите запуска колёса другие
        MJ.level2_fea_only(src, old, new, "fx", 10, 2, "RID_FIXTURE", str(gj))


def test_main_refuses_launched_files(cases, tmp_path, monkeypatch):
    """файл задач с блоком launched - запись запущенного прогона: --l2-only и --l2-fea-only его не перезаписывают"""
    import make_jobs_l23 as MJ
    doc, cp = cases
    monkeypatch.setattr(MJ, "HERE", str(tmp_path))
    f = tmp_path / "jobs_fx_launched.json"
    body = json.dumps(dict(launched=dict(run_id="RID_FIXTURE", commit="FIXTURE"), jobs=[]), ensure_ascii=False)
    f.write_text(body)
    with pytest.raises(SystemExit, match="запущен"):
        MJ.main(["--l2-fea-only", "--out-l2", f.name])
    with pytest.raises(SystemExit, match="запущен"):
        MJ.main(["--l2-only", "--top50", str(tmp_path / "top50_SYNTHETIC.json"), "--cases", cp, "--out-l2", f.name, "--tag", "fx"])
    assert f.read_text() == body


def test_wheel_timeout_and_flags_without_impeller(cases, tmp_path, monkeypatch):
    """тайм-аут колеса - 600 с (около 8 × наибольшего процессорного времени колеса 75,1 с в пробе v3 и 1,75 × худшего настенного
    342,1 с - комментарий у WHEEL_TIMEOUT_S); impeller.py не импортируется - порядок колёс прежний (файл заданий), причина - в части"""
    assert L2.WHEEL_TIMEOUT_S == 600 and L2.WHEEL_TIMEOUT_S >= 1.75 * 342.1 and L2.WHEEL_TIMEOUT_S >= 7.9 * 75.1
    monkeypatch.setitem(sys.modules, "impeller", None)                                 # import impeller -> ImportError
    fl, err = L2.wheel_flags([dict(id="fx", args={})])
    assert fl == {} and "не импортируется" in err
    doc, cp = cases
    monkeypatch.setattr(L2, "fea_preflight", lambda disks: [])
    order = []
    monkeypatch.setattr(L2, "_geom_one", lambda st, *a, **k: (order.append(st["id"]), (st["id"], dict(rc=0)))[1])
    monkeypatch.setattr(L2, "_fea_one", lambda d, *a, **k: (d["id"], dict(burst_margin_120=1.2, life_local_h=1e6)))
    args = L2.argparse.Namespace(cases=cp, what="geom,fea", shards=1, shard="all", workers=1, level="coarse", no_mesh=False, wheel_timeout=None,
                                 base_strategy=None, job_max_min=60.0, dry=False, stage=None, pfracs=None, tag="", work=str(tmp_path / "w"),
                                 out=str(tmp_path / "o"))
    assert L2.run(args) == 0
    assert order == [s["id"] for v in doc["variants"] for s in v["stages"]]
    p = json.load(open(tmp_path / "o" / "funnel_l2_geom-fea_coarse_s00of1.json", encoding="utf-8"))
    assert "не импортируется" in p["wheel_priority"]["error"] and p["wheel_priority"]["first"] == []


def test_merge_command_line(tmp_path):
    """merge из командной строки, как в merge.commands: несколько --in и --geom-in, две версии --geom-cases, --geom-shards"""
    src = _top50(tmp_path, [_variant(r) for r in range(1, 5)])
    old, at_launch, new = (str(tmp_path / f"cases_{x}.json") for x in ("old", "launch", "new"))
    L2.prepare(src, 50, old, date="2026-12-01")
    d_l = L2.prepare(src, 50, at_launch, date="2026-11-14")
    d_new = L2.prepare(src, 50, new, date="2026-12-03")
    for k in range(2):
        _part_full(str(tmp_path / "G" / f"g{k}" / f"funnel_l2_geom-fea_coarse_s{k:02d}of2.json"), at_launch, d_l, k, 2)
    for k in range(3):
        vs = L2.mine(d_new, 3, [k])
        p = tmp_path / "F" / f"f{k}" / f"funnel_l2_fea_coarse_s{k:02d}of3.json"
        p.parent.mkdir(parents=True)
        p.write_text(json.dumps(dict(level=2, cases=os.path.basename(new), cases_sha256=L2._sha(new), shard=k, shards=3,
                                     results=dict(fea={d["id"]: dict(burst_margin_120=1.1, life_local_h=1e6) for v in vs for d in v["disks"]}))))
    out = tmp_path / "m"
    assert L2.main(["merge", "--cases", new, "--in", str(tmp_path / "F" / "f0"), str(tmp_path / "F" / "f1"), "--in", str(tmp_path / "F" / "f2"),
                    "--geom-in", str(tmp_path / "G" / "g0"), str(tmp_path / "G" / "g1"), "--geom-cases", old, at_launch, "--geom-shards", "2",
                    "--what", "geom,fea", "--shards", "3", "--out-dir", str(out)]) == 0
    r = json.load(open(out / "funnel_l2_results.json", encoding="utf-8"))
    assert r["completeness"]["ok"] and r["n_pass"] == 4 and len(r["inputs"][0]["dirs"]) == 3 and r["inputs"][1]["shards"] == 2


# --------------------------------------------------------------------------- уровень 2 v3.2: расчётное поле дисков (funnel_l2_thermal.py)
import funnel_l2_thermal as L2T          # noqa: E402

# числа FIXTURE (придуманы): (запас при 120 %, ресурс ч) по ключу варианта и диску; robust - с членом огибающей, который решает ресурс
_TH_FIX = {
    # r01 - проходит и там и там; ресурс огибающей у pt_disc ниже допущения (вердикт тот же); сборный: стяжка сквозь диск - нет
    ("r01_j101", "turb_disc"): dict(a200=(1.02, 1e6), robust=(1.03, 2e5, "computed_solid_purge_hx05"), central=(1.04, 9e5),
                                    nopurge=(1.015, 50.0), iso=(0.99995, 3e4), bore_r=(0.88, 5e4), bore_c=(1.01, 1e6)),
    ("r01_j101", "pt_disc"): dict(a200=(1.2, 1e5), robust=(1.15, 6e4, "computed_solid_purge_rimhi"), central=(1.17, 4e5)),
    # r02 - v3.1 проходит, v3.2 нет: огибающая (h × 0,5) даёт ресурс диска турбины 12 000 ч, центральная оценка проходит
    ("r02_j102", "turb_disc"): dict(a200=(1.021, 2e5), robust=(1.03, 1.2e4, "computed_solid_purge_hx05"), central=(1.04, 1e5)),
    # r03 - v3.1 не проходит (ресурс СТ по допущению 20 000 ч), v3.2 проходит (30 000 ч)
    ("r03_j103", "pt_disc"): dict(a200=(1.3, 2e4), robust=(1.31, 3e4, "computed_solid_purge_rimhi"), central=(1.32, 5e5)),
    # r06 - диск турбины с отверстием в заданиях: вердикт - robust_bore_purge (сплошной здесь не проходит)
    ("r06_j106", "turb_disc"): dict(a200=(0.98, 1e6), robust=(0.97, 1e6, "computed_solid_purge"), central=(0.975, 1e6),
                                    a200_bore=(1.05, 1e6), bore_r=(1.04, 5e5), bore_c=(1.045, 9e5)),
    # r07 - третий в архетипе A: v3.1 проходит (в отбор не попал - не больше 2 на архетип), v3.2 нет (обод горячее: 20 000 ч)
    ("r07_j107", "turb_disc"): dict(a200=(1.02, 1e6), robust=(1.03, 2e4, "computed_solid_purge_rimhi"), central=(1.04, 5e5)),
}
_TH_ARCH = {1: "A", 2: "A", 3: "A", 4: "B", 5: "C", 6: "D", 7: "A"}


def _th_col(b, life, members=None, tol=0.0):
    out = {"burst_margin_120": b, "life_local_h": life, "pass": b >= 1.0 - tol and (life is None or life >= 25000.0)}
    if members:
        out.update(members=list(members), life_governed_by=members[0], burst_governed_by=members[0], equilibrium_ok=True)
    return out


def _th_disc(did, kind, f):
    """диск итога теплового расчёта (FIXTURE): колонки mech, поля rim_vs_assumed_K, граничные условия продувки"""
    a = f.get("a200", (1.2, 1e6))
    rb = f.get("robust", a + ("computed_solid_purge",))
    m = dict(assume200_solid=_th_col(*a), computed_solid_purge=_th_col(*f.get("central", a)),
             computed_solid_nopurge=_th_col(*f.get("nopurge", a)), iso_solid=_th_col(*f.get("iso", a), tol=L2.SENS_BURST_TOL),
             robust_solid_purge=_th_col(rb[0], rb[1], (rb[2], "computed_solid_purge")),
             assume200_bore=_th_col(*f.get("a200_bore", (0.88, 1e6))), computed_bore_purge=_th_col(*f.get("bore_c", (0.885, 1e6))),
             computed_bore_nopurge=_th_col(*f.get("bore_n", (0.87, 1e3))), iso_bore=_th_col(*f.get("bore_i", (0.86, 10.0)), tol=L2.SENS_BURST_TOL))
    br = f.get("bore_r", (0.882, 2e4))
    m["robust_bore_purge"] = _th_col(br[0], br[1], ("computed_bore_purge_hx05", "computed_bore_purge"))
    cooled = kind == "turb"
    G = 12.0
    bc = dict(G_core=G, cooled_rotor=cooled, alloy="IN718" if kind == "pt" else "CM247LC",
              m_face_F1_kg_s=(0.03 if cooled else 0.0025) * G, m_face_F3_kg_s=0.0025 * G,
              m_total_kg_s=((0.03 + 0.0025) if cooled else 0.005) * G)
    return dict(id=did, variant=did.split(":")[0], kind=kind, T_blade_C=780.0, T_rim_assumed_C=630.0, governed_by_l1="разрушение при 120 %",
                rim_vs_assumed_K=dict(solid_purge=-5.0, solid_purge_rimhi=10.0, solid_purge_hx05=25.0), bc=dict(purge=bc), mech=m)


def _v32_inputs(tmp_path):
    """вход свода v3.2 (FIXTURE): отбор L1 из 7 вариантов, задания prepare, итог v3.1 - funnel_l2.merge по придуманным частям,
    итог теплового расчёта - диски вердикта осевых ступеней с колонками disc_thermal"""
    vs = []
    for r in range(1, 8):
        v = _variant(r, arch=_TH_ARCH[r])
        if r == 1:
            v["concept"]["rotor_join"] = "сборный"
        vs.append(v)
    top = _top50(tmp_path, vs, "top50_v32_FIXTURE.json")
    cp = str(tmp_path / "cases_v32_FIXTURE.json")
    doc = L2.prepare(top, 50, cp, date="2026-12-04")
    for v in doc["variants"]:                     # r06: диск турбины с отверстием в заданиях (конструкция bore)
        for d in v["disks"]:
            if d["id"] == "r06_j106:turb_disc":
                d["case"]["design"]["r_bore_over_R"] = 0.2
    with open(cp, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False)
    pdir = tmp_path / "parts_v32"
    pdir.mkdir()
    fea, geom = {}, {}
    for v in doc["variants"]:
        for s in v["stages"]:
            geom[s["id"]] = dict(rc=1 if s["id"] == "r05_j105_c2" else 0)          # r05 - отказ геометрии колеса
        for d in v["disks"]:
            tag = d["id"].split(":", 1)[1]
            f = _TH_FIX.get((v["key"], tag), {})
            b, life = f.get("a200_bore", f.get("a200")) if tag == "turb_disc" and v["key"] == "r06_j106" else f.get("a200", (1.2, 1e6))
            base, _, sfx = tag.rpartition("_")
            fb = _TH_FIX.get((v["key"], base), {})
            if d.get("sens") and base in L2T.AXIAL and sfx in ("iso", "bore"):      # колонки чувствительности = iso_solid, assume200_bore
                b, life = fb.get("iso", fb.get("a200", (1.2, 1e6))) if sfx == "iso" else fb.get("a200_bore", (0.88, 1e6))
                fea[d["id"]] = dict(burst_margin_120=b, life_local_h=life)
                continue
            fea[d["id"]] = dict(burst_margin_120=b, life_local_h=life) if tag in L2T.AXIAL else dict(burst_margin_120=1.3, life_local_h=None)
            if v["key"] == "r04_j104" and tag == "comp1":
                fea[d["id"]]["burst_margin_120"] = 1.1893155                # колесо решает меньшее по варианту (FIXTURE): полная точность
    _part(pdir / "funnel_l2_v32_s0.json", cp, 0, 1, dict(geom=geom, fea=fea))
    assert L2.merge(L2.argparse.Namespace(cases=cp, inp=str(pdir), what="geom,fea", shards=1, out_dir=str(tmp_path / "m"))) == 0
    l2p = str(tmp_path / "m" / "funnel_l2_results.json")
    discs = [_th_disc(d["id"], "turb" if d["id"].endswith("turb_disc") else "pt", _TH_FIX.get(tuple(d["id"].split(":", 1)), {}))
             for v in doc["variants"] for d in v["disks"] if d["id"].split(":", 1)[1] in L2T.AXIAL]
    th = dict(cases_sha256=L2._sha(cp), completeness=dict(ok=True, expected=len(discs), got=len(discs)),
              inputs=[dict(file="RID_FIXTURE/m0/disc_thermal_s00.json", top50_sha256=L2._sha(top), code_sha256={"x": "FIXTURE"})],
              decisions=[dict(id="d9", what="огибающая (FIXTURE)")], discs=discs)
    thp = str(tmp_path / "thermal_FIXTURE.json")
    with open(thp, "w", encoding="utf-8") as fh:
        json.dump(th, fh, ensure_ascii=False)
    return l2p, cp, thp, top


def _v32(tmp_path):
    l2p, cp, thp, top = _v32_inputs(tmp_path)
    return L2T.run(l2p, cp, thp, top, str(tmp_path / "v32.json"), cycle=False, date="2026-12-04", run_id="RID_FIXTURE")


def test_v32_verdict_column_and_bore(tmp_path):
    """вердикт v3.2 - огибающая с продувкой (robust_solid_purge), допущение 200 K - колонка сравнения; диск с отверстием в заданиях -
    robust_bore_purge; отказ геометрии v3.1 сохраняется; ворота сверки с итогом v3.1 проходят (FIXTURE)"""
    doc = _v32(tmp_path)
    assert doc["completeness"]["ok"], doc["completeness"]
    by = {r["key"]: r for r in doc["rows"]}
    assert by["r02_j102"]["discs"]["turb_disc"]["column"] == "robust_solid_purge"
    assert not by["r02_j102"]["v32"]["pass"] and by["r02_j102"]["v32_central"]["pass"] and by["r02_j102"]["v31"]["pass"]
    assert by["r02_j102"]["v32"]["life_h_min"] == pytest.approx(1.2e4) and by["r02_j102"]["v32"]["life_by"] == "turb_disc"
    assert by["r02_j102"]["discs"]["turb_disc"]["assumed"]["life_local_h"] == pytest.approx(2e5)          # колонка сравнения
    r6 = by["r06_j106"]
    assert r6["construction"] == {"turb_disc": "bore", "pt_disc": "solid"} and r6["discs"]["turb_disc"]["column"] == "robust_bore_purge"
    assert r6["v32"]["pass"] and r6["discs"]["turb_disc"]["verdict"]["burst_margin_120"] == pytest.approx(1.04)
    assert r6["discs"]["turb_disc"]["assumed"]["column"] == "assume200_bore"
    assert not by["r05_j105"]["v32"]["pass"] and any("геометрия" in f for f in by["r05_j105"]["v32"]["fails"])
    assert by["r05_j105"]["change"] == "без изменений"
    # изотермический: допуск запаса SENS_BURST_TOL - только в этой колонке (0,99995 проходит), в вердикте допуска нет
    assert by["r01_j101"]["discs"]["turb_disc"]["iso"]["pass"]
    assert by["r01_j101"]["nopurge"]["pass"] is False and by["r01_j101"]["nopurge"]["life_h_min"] == pytest.approx(50.0)   # без продувки
    assert L2T.disc_ok(0.99995, None) is False and L2T.disc_ok(0.99995, None, burst_tol=L2.SENS_BURST_TOL) is True
    assert L2T.disc_ok(1.2, 24999.0) is False and L2T.disc_ok(1.2, None) is True


def test_v32_counters_worse_better_and_reason(tmp_path):
    """счётчики «хуже / лучше / без изменений» по вердикту варианта и по числам (сумма прячет потерю); причина ухудшения - диск,
    член огибающей, центральная оценка и допущение v3.1 (FIXTURE)"""
    doc = _v32(tmp_path)
    ch = doc["summary"]["changes"]
    assert (ch["хуже"], ch["лучше"], ch["без_изменений"]) == (2, 1, 4)
    assert ch["worse"] == ["r02_j102", "r07_j107"] and ch["better"] == ["r03_j103"] and ch["fail_both"] == ["r05_j105"]
    assert "r01_j101" in ch["unchanged_but_life_lower"]                     # вердикт тот же, ресурс СТ 100 000 -> 60 000 ч
    by = {r["key"]: r for r in doc["rows"]}
    assert by["r01_j101"]["life_change"] == "ниже" and by["r03_j103"]["life_change"] == "выше"
    assert by["r01_j101"]["burst_change"] == "выше"                           # запас решает диск турбины: 1,02 -> 1,03
    w = doc["worse_off"]
    assert [x["key"] for x in w] == ["r02_j102", "r07_j107"] and [x["in_l3_v31"] for x in w] == [True, False]
    txt = " ".join(w[0]["reason"])
    assert "turb_disc" in txt and "12000 ч < 25000" in txt and "computed_solid_purge_hx05" in txt and "+25.0 K" in txt
    assert "центральная оценка - запас 1.040, ресурс 100000 ч (проходит)" in txt and "ресурс 200000 ч (проходит)" in txt
    d = doc["summary"]["discs"]
    assert d["verdict_vs_assumed"]["life"]["ниже"] == 5 and d["members"]["life"]["computed_solid_purge_hx05"] == 2   # r01 оба, r02, r06, r07
    t = doc["summary"]["tie_bolt"]                                            # r01 сборный: стяжка сквозь диск - по огибающей нет
    assert t["n"] == 1 and t["stub_end_required"] == ["r01_j101"] and t["stub_end_required_central"] == []


def test_v32_l3_select_rule_and_changes(tmp_path):
    """отбор на уровень 3 по вердикту v3.2 - правило funnel_l2.merge (ворота: повтор l3_select итога v3.1, посчитанного merge);
    кто выбыл и кто вошёл; не больше 2 на архетип, до 10, по убыванию оценки (FIXTURE)"""
    doc = _v32(tmp_path)
    assert doc["gates"]["l3_rule_reproduces_v31"]["ok"]
    l3 = doc["summary"]["l3"]
    assert l3["v31"] == ["r01_j101", "r02_j102", "r04_j104", "r06_j106"]           # A: r01, r02 (r07 - третий в A), B, D
    assert l3["v32"] == ["r01_j101", "r03_j103", "r04_j104", "r06_j106"]
    assert l3["dropped"] == ["r02_j102"] and l3["added"] == ["r03_j103"] and l3["stop_point"] is True    # меньше 5 - точка остановки
    rows = [dict(key=f"k{i}", arch=f"a{i}", score_l1=1.0 + i, pass_=True) for i in range(12)]
    assert L2T.l3_select(rows, "pass_") == [f"k{i}" for i in range(11, 1, -1)]         # до 10, по убыванию оценки
    rows += [dict(key="x1", arch="a11", score_l1=99.0, pass_=True), dict(key="x2", arch="a11", score_l1=98.0, pass_=False)]
    assert L2T.l3_select(rows, "pass_")[:2] == ["x1", "k11"] and "k10" in L2T.l3_select(rows, "pass_")


def test_v32_gates_catch_mismatch(tmp_path):
    """ворота сверки: допущение 200 K теплового прогона против дисков итога v3.1, пересчёт вердикта v3.1, округление 3 знаков у
    дисков без теплового расчёта, pass колонок файла против пересчёта (FIXTURE)"""
    l2p, cp, thp, top = _v32_inputs(tmp_path)
    l2, cases, th = (json.load(open(p, encoding="utf-8")) for p in (l2p, cp, thp))
    rows, g = L2T.build(l2, cases, th)
    assert all(x["ok"] for x in g.values())
    th2 = json.loads(json.dumps(th))
    th2["discs"][0]["mech"]["assume200_solid"]["life_local_h"] = 123.0
    assert not L2T.build(l2, cases, th2)[1]["assumed_equals_v31"]["ok"]
    th3 = json.loads(json.dumps(th))
    th3["discs"][0]["mech"]["robust_solid_purge"]["pass"] = False                   # файл говорит «не проходит», числа - проходит
    assert not L2T.build(l2, cases, th3)[1]["file_pass_matches"]["ok"]
    l2b = json.loads(json.dumps(l2))
    l2b["rows"][3]["pass"] = False
    assert not L2T.build(l2b, cases, th)[1]["v31_verdict_recomputed"]["ok"]
    l2c = json.loads(json.dumps(l2))
    l2c["rows"][0]["fea"]["comp1"]["burst_margin_120"] = 1.0                     # 3 знака: 0,9996 или 1,0004 - не различить
    assert not L2T.build(l2c, cases, th)[1]["rounding_not_deciding"]["ok"]
    l2d = json.loads(json.dumps(l2))
    l2d["l3_select"] = l2d["l3_select"][::-1]
    assert not L2T.build(l2d, cases, th)[1]["l3_rule_reproduces_v31"]["ok"]
    th4 = json.loads(json.dumps(th))
    th4["cases_sha256"] = "FIXTURE"
    bad = L2T.run(l2p, cp, _dump(tmp_path / "th4.json", th4), top, None, cycle=False, run_id="RID_FIXTURE")
    assert bad["status"] == "неполно" and "cases_same" in bad["completeness"]["failed"]
    assert L2T.main(["--l2", l2p, "--cases", cp, "--thermal", thp, "--top50", top, "--out", str(tmp_path / "o.json"), "--no-cycle"]) == 2  # прогон не a5a5


def _dump(p, d):
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(d, fh, ensure_ascii=False)
    return str(p)


def test_v32_variant_strength_texts_as_merge():
    """тексты отказов и диск, который решает, - как funnel_l2.merge; ресурс None - бесконечный (FIXTURE)"""
    s = L2T.variant_strength(dict(a=dict(burst_margin_120=0.95, life_local_h=None), b=dict(burst_margin_120=1.2, life_local_h=2e4)))
    assert s["fails"] == ["запас по разрушению при 120 % 0.95 < 1.0", "ресурс по ползучести 20000 ч < 25000"]
    assert (s["burst_by"], s["life_by"], s["life_h_min"]) == ("a", "b", 2e4)
    s = L2T.variant_strength(dict(a=dict(burst_margin_120=None, life_local_h=None)))
    assert s["fails"] == ["CalculiX не посчитал часть дисков"]
    assert L2T.change(True, False) == "хуже" and L2T.change(False, True) == "лучше" and L2T.change(True, True) == "без изменений"
    assert L2T._cmp(1e5, 6e4) == "ниже" and L2T._cmp(2e4, 3e4) == "выше" and L2T._cmp(None, 1e6) == "ниже" and L2T._cmp(1.0, 1.0) == "равно"
    # допуск запаса SENS_BURST_TOL - только у изотермического: у вердикта 0,9995 - отказ
    d = L2T.axial_disc_row(_th_disc("k_FIXTURE:turb_disc", "turb", dict(robust=(0.9995, 1e6, "computed_solid_purge_hx05"), iso=(0.9995, 1e6))), "solid")
    assert d["verdict"]["pass"] is False and d["iso"]["pass"] is True and d["column"] == "robust_solid_purge"


def test_v32_purge_fraction_and_formula():
    """продувка: доля по граничным условиям (охлаждаемый ротор - только грань F3 сверх охлаждения лопаток, силовая турбина - одна на
    двигатель); оценка потери КПД - Δη ≈ -η·x_p·(w_c/w_net)/m_c (числа FIXTURE)"""
    discs = [dict(kind="turb", bc=dict(purge=dict(G_core=10.0, cooled_rotor=True, m_face_F3_kg_s=0.025, m_total_kg_s=0.325))),
             dict(kind="pt", bc=dict(purge=dict(G_core=10.0, cooled_rotor=False, m_face_F3_kg_s=0.025, m_total_kg_s=0.05)))]
    f1 = L2T.purge_fraction(discs, 1)
    assert f1["x_gg"] == pytest.approx(0.0025) and f1["x_pt"] == pytest.approx(0.005) and f1["x_purge"] == pytest.approx(0.0075)
    f2 = L2T.purge_fraction(discs, 2)
    assert f2["x_pt"] == pytest.approx(0.0025) and f2["x_purge"] == pytest.approx(0.005)
    unc = [dict(kind="turb", bc=dict(purge=dict(G_core=10.0, cooled_rotor=False, m_face_F3_kg_s=0.025, m_total_kg_s=0.05)))]
    assert L2T.purge_fraction(unc, 1)["x_gg"] == pytest.approx(0.005)
    assert L2T.purge_loss_formula(0.30, 350.0, 225.0, 0.875, 0.01) == pytest.approx(-0.30 * 0.01 * (350.0 / 225.0) / 0.875)
    assert L2T.purge_loss_formula(0.30, 350.0, 225.0, 0.875, 0.0) == 0.0


def test_v32_design_blocks(tmp_path):
    """следствия: несовместимость стяжки с отверстием (диски турбины с отверстием не проходят) и продувка вне цикла - из строк
    исходников; доля продувки по граничным условиям (FIXTURE)"""
    doc = _v32(tmp_path)
    rb = doc["design_consequences"]["rotor_without_through_bolt"]
    assert rb["bore_numbers"]["turb"]["verdict"]["n_pass"] == 1                     # только r06 (FIXTURE: отверстие проходит)
    assert {o["id"] for o in rb["options"]} >= {"hirth_curvic_peripheral", "friction_weld", "monoblock"}
    assert rb["parts_model_rules"]["gg"]["found"] and rb["process_genes"]["join"]["found"]
    pu = doc["design_consequences"]["purge"]
    assert pu["x_purge_range"] == [pytest.approx(0.005), pytest.approx(0.005)]      # 2 ядра: ГГ 0,25 % (F3), СТ 0,5 % / 2
    assert pu["cycle_accounting"]["sources"]["purge_default"]["found"] and "d_eta_pp" not in pu
    assert pu["cycle_accounting"]["sources"]["purge_default"]["version"].startswith(("git HEAD", "рабочая копия"))
    bc = rb["bore_numbers"]["all_bore_columns"]["turb"]
    assert bc["robust_bore_purge"]["burst_120_min"] == pytest.approx(0.88) and bc["iso_bore"]["burst_120_min"] == pytest.approx(0.86)   # r01: 0,88


def test_v32_results_file_consistent():
    """итог v3.2 в репозитории: полнота, счётчики сходятся со строками, отбор - l3_select по вердикту v3.2 строк"""
    p = os.path.join(HERE, "aws", "l2_v31", "funnel_l2_v32_thermal_results.json")
    if not os.path.exists(p):
        pytest.skip("funnel_l2_v32_thermal_results.json ещё не собран (funnel_l2_thermal.py)")
    d = json.load(open(p, encoding="utf-8"))
    assert d["completeness"]["ok"] and all(g["ok"] for g in d["gates"].values())
    rows, s = d["rows"], d["summary"]
    ch = s["changes"]
    assert ch["хуже"] + ch["лучше"] + ch["без_изменений"] == s["n"] == len(rows)
    assert ch["worse"] == [r["key"] for r in rows if r["v31"]["pass"] and not r["v32"]["pass"]]
    assert ch["better"] == [r["key"] for r in rows if not r["v31"]["pass"] and r["v32"]["pass"]]
    assert s["n_pass_v32"] == sum(r["v32"]["pass"] for r in rows)
    assert s["l3"]["v32"] == L2T.l3_select([dict(r, p32=r["v32"]["pass"]) for r in rows], "p32")
    assert d["sources"]["thermal"]["run_id"] == L2T.RUN_ID and all(r["discs"][t]["column"].startswith("robust_") for r in rows for t in r["discs"])
    # признак экстраполяции кривой - у каждого диска вердикта; «не решено» и условные изменения сходятся со строками
    assert {"life_point_reproduces", "sens_columns_match_v31"} <= set(d["gates"])
    assert all(isinstance(r["discs"][t]["verdict"].get("life_extrapolated"), bool) for r in rows for t in r["discs"])
    ext = sorted(f"{r['key']}:{t}" for r in rows for t in r["discs"] if r["discs"][t]["verdict"]["life_extrapolated"])
    assert sorted(s["discs"]["life_extrapolated_verdict"]) == ext
    assert s["unresolved"]["v32"] == [r["key"] for r in rows if r["v32"]["status"] != "решено"]
    assert ch["conditional"] == [r["key"] for r in rows if r["change"] != "без изменений" and r["change_status"] != "решено"]
    assert s["l3"]["dropped_conditional"] == [k for k in s["l3"]["dropped"] if k in ch["conditional"]]
    assert s["n_pass_strength_v32"] == sum(r["v32"]["pass_strength"] for r in rows) >= s["n_pass_v32"]


# --------------------------------------------------------------------------- v3.2: исправления по проверке (экстраполяция кривой,
# причина отказа, точность v3.1, только прочность, чувствительность отбора, строки исходников из HEAD, колонки чувствительности)
def _at(th, did, col, T_C, hours, r_mm=100.0, R_mm=None, dT=25.0):
    """FIXTURE: колонка диска с точкой life_local_at (σ - по кривой уровня 1 на ресурс hours при T_C), ресурс - пересчёт в этой точке"""
    x = next(x for x in th["discs"] if x["id"] == did)
    s = L2.ST.sigma_allow(T_C, hours, dT)[0]
    life = L2.ST.rupture_hours(s, T_C, dT)[0]
    m = x["mech"].setdefault(col, {"burst_margin_120": 1.03, "pass": True})
    m.update(life_local_h=life, life_local_at=dict(r_mm=r_mm, z_mm=0.0, T_C=T_C, vm_MPa=s))
    m["pass"] = m["burst_margin_120"] >= 1.0 and life >= 25000.0
    if R_mm:
        x["R_mm"] = R_mm
    return x, s, life


def _v32_extrap_inputs(tmp_path):
    """FIXTURE: r02 - решающий ресурс огибающей (h × 0,5) за данными кривой (P ниже данных), допущение 200 K - в данных;
    r07 - ресурс огибающей (обод горячее) в данных"""
    l2p, cp, thp, top = _v32_inputs(tmp_path)
    th = json.load(open(thp, encoding="utf-8"))
    x, s_q, life_q = _at(th, "r02_j102:turb_disc", "computed_solid_purge_hx05", 707.0, 12000.0, r_mm=100.0, R_mm=100.0)
    rb = x["mech"]["robust_solid_purge"]
    rb.update(life_local_h=life_q, life_governed_by="computed_solid_purge_hx05")
    _, s_a, life_a = _at(th, "r02_j102:turb_disc", "assume200_solid", 690.0, 2e5, r_mm=97.0)
    x["mech"]["assume200_solid"]["burst_margin_120"] = 1.021
    x7, _, life7 = _at(th, "r07_j107:turb_disc", "computed_solid_purge_rimhi", 780.0, 2e4, r_mm=100.0, R_mm=120.0)   # узел не на ободе
    x7["mech"]["robust_solid_purge"].update(life_local_h=life7, life_governed_by="computed_solid_purge_rimhi")
    thp2 = _dump(tmp_path / "thermal_extrap_FIXTURE.json", th)
    return l2p, cp, thp2, top, dict(s_q=s_q, s_a=s_a, life_q=life_q, life_a=life_a)


def test_v32_extrapolated_life_unresolved(tmp_path):
    """ресурс за данными кривой уровня 1: признак пересчитан по life_local_at (strength_l1.rupture_hours), проход или отказ диска -
    «не решено», вердикт варианта при обоих исходах разный - статус «не решено», изменение и выбытие из отбора - условные; диск в
    данных - решено; ворота: ресурс точки = ресурс колонки (FIXTURE)"""
    l2p, cp, thp, top, k = _v32_extrap_inputs(tmp_path)
    doc = L2T.run(l2p, cp, thp, top, None, cycle=False, run_id="RID_FIXTURE")
    assert doc["completeness"]["ok"], doc["completeness"]
    assert doc["gates"]["life_point_reproduces"]["ok"] and doc["gates"]["life_point_reproduces"]["n_points"] == 3
    by = {r["key"]: r for r in doc["rows"]}
    q = by["r02_j102"]["discs"]["turb_disc"]["verdict"]
    assert q["life_extrapolated"] is True and q["unresolved"] is True and q["life_extrap_side"] == "ниже данных"
    assert q["life_P"] < L2T.lm_data()["P_lo"] and q["life_at"]["r_over_R"] == pytest.approx(1.0)
    assert by["r02_j102"]["discs"]["turb_disc"]["assumed"]["life_extrapolated"] is False
    v = by["r02_j102"]["v32"]
    assert v["pass"] is False and v["status"].startswith("не решено") and v["unresolved_discs"] == ["turb_disc"]
    assert v["pass_if_unresolved_pass"] is True and v["pass_if_unresolved_fail"] is False
    assert by["r02_j102"]["change"] == "хуже" and by["r02_j102"]["change_status"].startswith("условно")
    q7 = by["r07_j107"]["discs"]["turb_disc"]["verdict"]
    assert q7["life_extrapolated"] is False and q7["unresolved"] is False and by["r07_j107"]["change_status"] == "решено"
    s = doc["summary"]
    assert s["unresolved"]["v32"] == ["r02_j102"] and s["changes"]["conditional"] == ["r02_j102"]
    assert s["l3"]["dropped"] == ["r02_j102"] and s["l3"]["dropped_conditional"] == ["r02_j102"]
    assert s["l3"]["sensitivity"]["unresolved_as_pass"][:2] == ["r01_j101", "r02_j102"]
    assert s["discs"]["life_extrapolated_verdict"] == ["r02_j102:turb_disc"]
    assert s["discs"]["governing_node"]["at_rim"]["turb"] == 1 and s["discs"]["governing_node"]["r_over_R_min"] == pytest.approx(100.0 / 120.0)
    w = next(x for x in doc["worse_off"] if x["key"] == "r02_j102")
    txt = " ".join(w["reason"])
    assert "экстраполяция, не расчёт" in txt and "Мизес" in txt and "от одной температуры" in txt and w["change_status"].startswith("условно")
    # причина: ресурс от одной температуры (σ узла допущения при T узла вердикта) и от одного напряжения (σ узла вердикта при T допущения)
    sp = by["r02_j102"]["discs"]["turb_disc"]["life_split"]
    assert sp["T_only_h"] == pytest.approx(L2.ST.rupture_hours(k["s_a"], 707.0, 25.0)[0], rel=1e-9)
    assert sp["S_only_h"] == pytest.approx(L2.ST.rupture_hours(k["s_q"], 690.0, 25.0)[0], rel=1e-9)
    assert sp["dT_node_K"] == pytest.approx(17.0) and sp["larger_factor"] in ("температура", "напряжение")
    assert sp["larger_factor"] == ("напряжение" if sp["S_only_h"] < sp["T_only_h"] else "температура")
    # ворота: ресурс колонки не равен ресурсу её точки - признак экстраполяции не по той точке
    th = json.load(open(thp, encoding="utf-8"))
    next(x for x in th["discs"] if x["id"] == "r02_j102:turb_disc")["mech"]["computed_solid_purge_hx05"]["life_local_h"] *= 1.01
    bad = L2T.run(l2p, cp, _dump(tmp_path / "th_bad.json", th), top, None, cycle=False, run_id="RID_FIXTURE")
    assert "life_point_reproduces" in bad["completeness"]["failed"]


def test_v32_life_point_and_member_text():
    """life_point - флаг strength_l1.rupture_hours в точке; «обод горячее» у блиска - h боковых граней ребра × 0,5, у ёлочного
    замка - φ 0,5 вместо φ замка; сравнение на одинаковой точности (FIXTURE)"""
    s_in = L2.ST.sigma_allow(780.0, 2e4, 25.0)[0]
    s_out = L2.ST.sigma_allow(707.0, 1.2e4, 25.0)[0]
    p_in, p_out = L2T.life_point(dict(vm_MPa=s_in, T_C=780.0), 25.0, 25000.0), L2T.life_point(dict(vm_MPa=s_out, T_C=707.0), 25.0, 25000.0)
    assert p_in["extrapolated"] is False and p_in["side"] is None and p_in["life_h"] == pytest.approx(2e4) and p_in["in_data"] is True
    s_band = L2.ST.sigma_allow(723.0, 2e4, 25.0)[0]                                # P ≈ 23 600: ниже данных, в полосе ×0,97
    p_band = L2T.life_point(dict(vm_MPa=s_band, T_C=723.0), 25.0)
    assert p_band["extrapolated"] is False and p_band["in_data"] is False
    assert p_out["extrapolated"] is True and p_out["side"] == "ниже данных" and p_out["P"] < p_out["P_thr"]
    assert "h боковых граней ребра × 0,5" in L2T.member_what("computed_solid_purge_rimhi", dict(blisk=True, phi_att=1.0))
    assert "замок φ 0,5 вместо φ 0.35" in L2T.member_what("computed_solid_purge_rimhi", dict(blisk=False, phi_att=0.35))
    assert L2T.member_what("computed_solid_purge_hx05", {}) == "h всех граней × 0,5"
    assert L2T._cmp(1.2893155, 1.289) == "ниже" and L2T._cmp(1.2893155, 1.289, digits=3) == "равно"
    d = dict(burst_margin_120=1.01, life_local_h=1e4, life_extrapolated=True)
    assert L2T.unresolved(d) is True and L2T.unresolved(dict(d, burst_margin_120=0.99)) is False      # отказ решает запас
    assert L2T.unresolved(dict(d, life_extrapolated=False)) is False


def test_v32_v31_as_recorded_and_precision(tmp_path):
    """v3.1 в итоге v3.2 - как записано (rows[].burst_120_min полной точности); колесо, которое решает меньшее по варианту в v3.1, -
    полной точности и в v3.2; колесо с 3 знаками - сравнение на 3 знаках (FIXTURE)"""
    doc = _v32(tmp_path)
    by = {r["key"]: r for r in doc["rows"]}
    r4 = by["r04_j104"]
    assert r4["v31"]["burst_120_min"] == 1.1893155 and r4["v32"]["burst_120_min"] == 1.1893155 and r4["v32"]["burst_by"] == "comp1"
    assert r4["v32"]["burst_precision"].startswith("полная") and r4["burst_change"] == "равно"
    (tmp_path / "b").mkdir()
    l2p, cp, thp, top = _v32_inputs(tmp_path / "b")
    l2 = json.load(open(l2p, encoding="utf-8"))
    rows = {r["key"]: r for r in l2["rows"]}
    rows["r01_j101"]["burst_120_min"] = 1.0204                  # тепловой прогон 1,02, v3.1 записано 1,0204 (3 знака равны)
    rows["r04_j104"]["fea"]["comp2"]["burst_margin_120"] = 1.189  # два колеса по 1,189 - какое решало в v3.1, не установить
    doc2 = L2T.run(_dump(tmp_path / "l2b.json", l2), cp, thp, top, None, cycle=False, run_id="RID_FIXTURE")
    assert doc2["gates"]["v31_verdict_recomputed"]["ok"]
    b2 = {r["key"]: r for r in doc2["rows"]}
    assert b2["r01_j101"]["v31"]["burst_120_min"] == 1.0204
    assert b2["r04_j104"]["v32"]["burst_120_min"] == 1.189 and b2["r04_j104"]["v32"]["burst_precision"] == "3 знака"
    assert b2["r04_j104"]["v31"]["burst_120_min"] == 1.1893155 and b2["r04_j104"]["burst_change"] == "равно"


def test_v32_strength_only_and_l3_sensitivity(tmp_path):
    """n_pass_* - вердикт уровня 2 (с отказом геометрии), n_pass_strength_* - только прочность; отбор при замене d9 центральной
    оценкой, d1 - полем без продувки (FIXTURE)"""
    s = _v32(tmp_path)["summary"]
    assert (s["n_pass_v31"], s["n_pass_strength_v31"]) == (5, 6) and (s["n_pass_v32"], s["n_pass_strength_v32"]) == (4, 5)
    assert (s["n_pass_v32_central"], s["n_pass_strength_v32_central"]) == (6, 7) and (s["n_pass_nopurge"], s["n_pass_strength_nopurge"]) == (3, 4)
    sens = s["l3"]["sensitivity"]
    assert sens["central"] == ["r01_j101", "r02_j102", "r04_j104", "r06_j106"]
    assert sens["nopurge"] == ["r02_j102", "r04_j104", "r07_j107"] and sens["fail_nopurge"] == ["r01_j101", "r03_j103", "r06_j106"]
    assert [m["key"] for m in s["l3"]["members_v32"]] == s["l3"]["v32"]


def test_v32_sens_columns_gate(tmp_path):
    """колонки чувствительности теплового прогона против дисков *_iso, *_bore итога v3.1: сверх округления и 1e-4 - ворота (FIXTURE)"""
    l2p, cp, thp, top = _v32_inputs(tmp_path)
    l2, cases, th = (json.load(open(p, encoding="utf-8")) for p in (l2p, cp, thp))
    g = L2T.build(l2, cases, th)[1]["sens_columns_match_v31"]
    assert g["ok"] and g["n_differ_beyond_rounding"] == 0
    th2 = json.loads(json.dumps(th))
    next(x for x in th2["discs"] if x["id"] == "r01_j101:turb_disc")["mech"]["iso_solid"]["life_local_h"] = 3e4 * (1 + 5e-5)
    g2 = L2T.build(l2, cases, th2)[1]["sens_columns_match_v31"]
    assert g2["ok"] and g2["n_differ_beyond_rounding"] == 1 and g2["max_rel"] == pytest.approx(5e-5)
    next(x for x in th2["discs"] if x["id"] == "r01_j101:turb_disc")["mech"]["iso_solid"]["life_local_h"] = 3e4 * 1.01
    assert not L2T.build(l2, cases, th2)[1]["sens_columns_match_v31"]["ok"]
    th3 = json.loads(json.dumps(th))
    next(x for x in th3["discs"] if x["id"] == "r03_j103:pt_disc")["mech"]["assume200_bore"]["burst_margin_120"] = 0.95
    assert not L2T.build(l2, cases, th3)[1]["sens_columns_match_v31"]["ok"]


def test_v32_grep_src_reads_head(tmp_path):
    """строки исходника - из зафиксированной версии (git HEAD); рабочая копия отличается - отметка и её строки (FIXTURE)"""
    import subprocess
    repo = tmp_path / "repo_FIXTURE"
    repo.mkdir()
    f = repo / "src_FIXTURE.py"
    f.write_text("a = 1\nTIE = 'стяжка'\n", encoding="utf-8")
    git = ["git", "-C", str(repo), "-c", "user.email=fixture@example.invalid", "-c", "user.name=FIXTURE"]
    subprocess.run(git[:3] + ["init", "-q"], check=True)
    subprocess.run(git + ["add", "."], check=True)
    subprocess.run(git + ["commit", "-q", "-m", "FIXTURE"], check=True)
    g = L2T.grep_src(str(f), "стяжка", repo=str(repo))
    assert g["version"].startswith("git HEAD") and g["hits"][0]["line"] == 2 and g["working_copy_differs"] is False
    f.write_text("# сдвиг\na = 1\nb = 2\n", encoding="utf-8")                     # рабочая копия другого потока: строки нет
    g2 = L2T.grep_src(str(f), "стяжка", repo=str(repo))
    assert g2["found"] and g2["hits"][0]["line"] == 2 and g2["sha256"] == g["sha256"]
    assert g2["working_copy_differs"] is True and g2["working_copy_same_text"] is False and g2["working_copy_lines"] == []
    u = repo / "new_FIXTURE.py"
    u.write_text("TIE = 'стяжка'\n", encoding="utf-8")
    assert L2T.grep_src(str(u), "стяжка", repo=str(repo))["version"].startswith("рабочая копия")



# --------------------------------------------------------------------------- уровень 2 v3.3: решение 04.12.2026 (второе окно) - диск
# СТ сплошной, воздух за компрессором (итог дисков СТ, колонки *_exit), кривая «минимальная ×2» (funnel_l2_thermal.py --pt-thermal)
_EXIT_COLS = (("robust_solid_purge", "robust_solid_purge_exit"), ("computed_solid_purge", "computed_solid_purge_exit"),
              ("robust_bore_purge", "robust_bore_purge_exit"), ("computed_bore_purge", "computed_bore_purge_exit"))


def _v33_pt(thp, tmp_path, edit=None):
    """итог дисков СТ (FIXTURE, как прогон с отбором за 1-й ступенью): основные колонки - воздух за 1-й ступенью (другие числа, в
    вердикт v3.3 не входят), колонки *_exit - копия колонок v1.1 того же диска (тот же воздух)"""
    th = json.load(open(thp, encoding="utf-8"))
    discs = []
    for x in th["discs"]:
        if x["kind"] != "pt":
            continue
        y = json.loads(json.dumps(x))
        for c11, cx in _EXIT_COLS:
            y["mech"][cx] = json.loads(json.dumps(x["mech"][c11]))
            y["mech"][c11] = dict(x["mech"][c11], life_local_h=1.0, **{"pass": False})    # FIXTURE: 1-я ступень - не в вердикте
        y["mech"]["robust_solid_purge_exit"]["members"] = [m.replace("_purge", "_purge_exit")
                                                            for m in x["mech"]["robust_solid_purge"]["members"]]
        y["mech"]["robust_solid_purge_exit"]["life_governed_by"] = y["mech"]["robust_solid_purge_exit"]["members"][0]
        y["rim_vs_assumed_K"] = dict(solid_purge=-30.0, solid_purge_exit=-5.0, solid_purge_exit_rimhi=10.0, solid_purge_exit_hx05=25.0)
        y["bleed"] = dict(source="stage1", ok=True, ratio=1.4)
        y["bleed_alt"] = dict(exit=dict(computed=True, ok=True, ratio=2.7))
        discs.append(y)
    pt = dict(cases_sha256=th["cases_sha256"], completeness=dict(ok=True, expected=len(discs), got=len(discs)),
              inputs=[dict(file="PT_FIXTURE/m0/disc_thermal_s00.json", top50_sha256=th["inputs"][0]["top50_sha256"],
                           code_sha256={"x": "FIXTURE-pt"})], version="1.2", config=dict(bleed_by_kind={"pt": "stage1"}), discs=discs)
    if edit:
        edit(pt)
    return _dump(tmp_path / "pt_FIXTURE.json", pt)


def _v33(tmp_path, dv=None, edit=None):
    l2p, cp, thp, top = _v32_inputs(tmp_path)
    ptp = _v33_pt(thp, tmp_path, edit)
    return L2T.run(l2p, cp, thp, top, str(tmp_path / "v33.json"), cycle=False, date="2026-12-04", run_id="RID_FIXTURE",
                   pt_p=ptp, dv_p=dv, pt_run_id="PT_FIXTURE"), (l2p, cp, thp, top, ptp)


def test_v33_x2_and_pt_exit_columns(tmp_path):
    """v3.3: диск СТ - колонка robust_solid_purge_exit итога СТ (не основная колонка 1-й ступени), ресурс / 2 (d13); диск ГГ - v1.1 / 2;
    допущение 200 K - как v3.1 (×1); r03 (ресурс СТ 30 000 ч) проходил в v3.2 и не проходит по ×2 (15 000 ч) - «хуже к v3.2»;
    строки v32 (пересчёт), v33_typical (типовая) и all_x2 (FIXTURE)"""
    doc, _ = _v33(tmp_path)
    assert doc["completeness"]["ok"], doc["completeness"]
    assert doc["version"] == "3.3" and doc["verdict_rule"]["factor"] == 2.0 and doc["verdict_rule"]["pt"]["type"] == "solid"
    assert doc["gates"]["pt_exit_matches_v11"]["ok"] and doc["gates"]["pt_exit_matches_v11"]["max_rel"] == 0.0
    by = {r["key"]: r for r in doc["rows"]}
    r3 = by["r03_j103"]
    q = r3["discs"]["pt_disc"]["verdict"]
    assert q["column"] == "robust_solid_purge_exit" and q["life_local_h"] == pytest.approx(1.5e4) and q["life_typical_h"] == pytest.approx(3e4)
    assert q["pass"] is False and q["pass_typical"] is True and q["source"].startswith("итог дисков СТ")
    assert r3["discs"]["pt_disc"]["assumed"]["life_local_h"] == pytest.approx(2e4) and "life_factor" not in r3["discs"]["pt_disc"]["assumed"]
    assert not r3["v33"]["pass"] and r3["v32"]["pass"] and r3["v33_typical"]["pass"] and r3["change_vs_v32"] == "хуже"
    assert r3["change"] == "без изменений" and any("«минимальная ×2»" in f for f in r3["v33"]["fails"])
    txt = " ".join(r3["reason"])
    assert "ресурс по «минимальной ×2» (типовая 30000 ч / 2) 15000 ч < 25000" in txt and "computed_solid_purge_exit_rimhi" in txt
    assert "+10.0 K" in txt                                                         # поле члена *_exit (итог СТ), не 1-й ступени
    r1 = by["r01_j101"]
    assert r1["v33"]["pass"] and r1["discs"]["turb_disc"]["verdict"]["life_local_h"] == pytest.approx(1e5)       # 2e5 / 2
    assert r1["discs"]["pt_disc"]["verdict"]["life_local_h"] == pytest.approx(3e4)                                # 6e4 / 2
    assert r1["discs"]["turb_disc"]["nopurge"]["life_local_h"] == pytest.approx(25.0)                              # 50 / 2
    r6 = by["r06_j106"]                                                             # ГГ с отверстием в заданиях - по заданиям
    assert r6["construction"] == {"turb_disc": "bore", "pt_disc": "solid"} and r6["discs"]["turb_disc"]["column"] == "robust_bore_purge"
    assert r6["v33"]["pass"] and r6["discs"]["turb_disc"]["verdict"]["life_local_h"] == pytest.approx(2.5e5)
    s = doc["summary"]
    assert (s["n_pass_v31"], s["n_pass_v32"], s["n_pass_v33"], s["n_pass_v33_typical"]) == (5, 4, 3, 4)
    assert s["changes_vs_v32"]["worse"] == ["r03_j103"] and s["changes"]["worse"] == ["r02_j102", "r07_j107"]
    assert s["l3"]["v33"] == ["r01_j101", "r04_j104", "r06_j106"] and s["l3"]["v32"] == ["r01_j101", "r03_j103", "r04_j104", "r06_j106"]
    assert s["l3"]["dropped_vs_v32"] == ["r03_j103"] and s["l3"]["added_vs_v32"] == []
    assert s["l3"]["sensitivity"]["typical"] == s["l3"]["v32"] and s["n_pass_all_x2"] <= s["n_pass_v33"]
    assert [x["key"] for x in doc["worse_vs_v32"]] == ["r03_j103"] and doc["worse_vs_v32"][0]["in_l3_v32"] is True
    assert set(doc["decisions"]) >= {"d12", "d13", "d14"} and "routes/gtu/platform/fea/disc_thermal.py" in doc["code_sha256"]
    dec = doc["decisions"]                                    # d12 отменено вторым окном для дисков СТ, d13 закрыт, d14 действует
    assert dec["d12"]["status_v33"].startswith("ОТМЕНЕНО") and "для дисков СТ" in dec["d12"]["status_v33"]
    assert dec["d13"]["status_v33"].startswith("ЗАКРЫТ") and dec["d14"]["status_v33"].endswith("действует")
    assert any(t.startswith("v3.3:") for t in doc["limitations"]) and doc["rebuild"].startswith("python3 routes/gtu/funnel/funnel_l2_thermal.py --pt-thermal")


def test_purge_cycle_verdict_by_location():
    """учёт продувки в цикле - по месту находки слова (FIXTURE): в цикле воронки или gtu_cycle - «проверить вручную»; только в блоках
    процесса - в процессе есть, в цикле воронки нет (без «проверить вручную»); нигде - не учтена"""
    no, yes = dict(found=False, hits=[]), dict(found=True, hits=[dict(line=1, text="FIXTURE purge")])

    def terms(fs, gc, pb):
        return dict(funnel_space=fs, gtu_cycle=gc, process_blocks=[no, pb, no])
    v = L2T.purge_cycle_verdict(terms(no, no, yes))
    assert (v["in_funnel_cycle"], v["in_process"]) == (False, True) and "проверить вручную" not in v["verdict"]
    assert "funnel_space.py" in v["verdict"] and "process_blocks" in v["verdict"]
    for t in (terms(yes, no, no), terms(no, yes, yes)):
        w = L2T.purge_cycle_verdict(t)
        assert w["in_funnel_cycle"] and "проверить вручную" in w["verdict"]
    n = L2T.purge_cycle_verdict(terms(no, no, no))
    assert not n["in_funnel_cycle"] and not n["in_process"] and n["verdict"] == L2T.PURGE_NOT_IN_CYCLE


def test_runs_rim_drop_150_in_v31_v33_texts(tmp_path):
    """задания L2 v3.1 и прогоны a5a5, 080b собраны при ободе Tb - 150 K: тексты своды v3.2 / v3.3 (modeled_v31, причина отказа
    «к допущению Tb - ...») пишут 150 K, а не действующий перепад funnel_l2.T_DISC_RIM_DROP = 132 K (решение (b), 19.12.2026);
    записанные итоги v3.2 и v3.3 - тоже 150 K (FIXTURE-вход для свода)"""
    import funnel_space as FS
    assert L2T.RUNS_RIM_DROP == 150.0 and L2.T_DISC_RIM_DROP == FS.T41_DISC_DROP == 132.0
    hub = f"ступица -{L2.T_HUB_DROP:.0f} K"
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    for doc in (_v32(tmp_path / "a"), _v33(tmp_path / "b")[0]):
        txt = [t for r in doc["rows"] for t in r["modeled_v31"]["verdict"].values()]
        assert txt and all(f"обод Tb - 150 K, {hub}" in t for t in txt), txt
        why = " ".join(x for r in doc["rows"] for x in (r.get("reason") or []))
        assert "к допущению Tb - 150" in why and "Tb - 132" not in why
    for name in ("funnel_l2_v32_thermal_results.json", "funnel_l2_v33_thermal_results.json"):
        raw = open(os.path.join(HERE, "aws", "l2_v31", name), encoding="utf-8").read()
        assert "обод Tb - 150 K" in raw and "к допущению Tb - 150" in raw and "Tb - 132" not in raw, name


def test_v33_role_columns_pt_forced_solid():
    """v3.3: диск СТ с отверстием в заданиях L2 - вердикт по сплошному (d14), допущение 200 K - по заданиям (вердикт v3.1); v3.2 - по
    заданиям; итога СТ нет - ошибка (FIXTURE)"""
    x = _th_disc("k_FIXTURE:pt_disc", "pt", {})
    xp = json.loads(json.dumps(x))
    for c11, cx in _EXIT_COLS:
        xp["mech"][cx] = xp["mech"][c11]
    xp["bleed"], xp["bleed_alt"] = dict(source="stage1", ok=True), dict(exit=dict(computed=True, ok=True))
    d_case = dict(id="k_FIXTURE:pt_disc", case=dict(design=dict(r_bore_over_R=0.2)))
    r33 = L2T.rule_spec("3.3")
    cons, roles = L2T.role_columns("pt_disc", d_case, x, xp, r33)
    assert cons == "solid" and roles["verdict"][1:] == ("robust_solid_purge_exit", 2.0) and roles["verdict"][0] is xp
    assert roles["assumed"] == (x, "assume200_bore", 1.0) and roles["v32"] == (x, "robust_bore_purge", 1.0)
    assert roles["bore_verdict"][1] == "robust_bore_purge_exit" and roles["nopurge"] == (x, "computed_solid_nopurge", 2.0)
    assert L2T.role_columns("pt_disc", d_case, x, xp, L2T.rule_spec("3.2"))[0] == "bore"
    cg, rg = L2T.role_columns("turb_disc", d_case, x, None, r33)
    assert cg == "bore" and rg["verdict"] == (x, "robust_bore_purge", 2.0) and rg["verdict_typical"] == (x, "robust_bore_purge", 1.0)
    with pytest.raises(ValueError):
        L2T.role_columns("pt_disc", d_case, x, None, r33)
    with pytest.raises(ValueError):
        L2T.rule_spec("3.9")
    assert L2T.member_what("computed_solid_purge_exit_hx05", {}) == "h всех граней × 0,5"
    assert L2T.member_field("computed_solid_purge_exit_rimhi") == "solid_purge_exit_rimhi"
    assert L2T.member_field("computed_solid_purge") == "solid_purge" and L2T.member_what("assume200_solid", {}) == "-"


def test_v33_gates_pt_exit_and_disc_verdict(tmp_path):
    """ворота v3.3: колонка СТ «за компрессором» не равна v1.1 - pt_exit_matches_v11; прогон СТ не тот - pt_run_id; вердикт дисков
    (второй способ) расходится - disc_verdict_matches; входы вердикта дисков не те - disc_verdict_inputs (FIXTURE)"""
    doc, (l2p, cp, thp, top, ptp) = _v33(tmp_path)

    def dv_doc(rows, pt_sha=None):
        """FIXTURE: вердикт дисков в форме disc_thermal.py verdict (variants[].turb / pt) по строкам свода"""
        vs = []
        for r in rows:
            v = dict(key=r["key"])
            for k, t in (("turb", "turb_disc"), ("pt", "pt_disc")):
                if t in r["discs"]:
                    q = r["discs"][t]["verdict"]
                    v[k] = {"present": True, "id": f"{r['key']}:{t}", "pass": q["pass"], "column": r["discs"][t]["column"],
                            "life_min_x2_h": q["life_local_h"], "burst_margin_120": q["burst_margin_120"]}
            vs.append(v)
        return dict(variants=vs, completeness=dict(ok=True), inputs=dict(pt=dict(sha256=pt_sha or L2._sha(ptp)), cases=dict(sha256=L2._sha(cp))))
    good = _dump(tmp_path / "dv_FIXTURE.json", dv_doc(doc["rows"]))
    ok = L2T.run(l2p, cp, thp, top, None, cycle=False, run_id="RID_FIXTURE", pt_p=ptp, dv_p=good, pt_run_id="PT_FIXTURE")
    g = ok["gates"]["disc_verdict_matches"]
    assert ok["completeness"]["ok"] and g["n"] == g["n_axial"] == sum(len(r["discs"]) for r in doc["rows"]) > 0
    bad_rows = json.loads(json.dumps(doc["rows"]))
    bad_rows[2]["discs"]["pt_disc"]["verdict"]["pass"] = True                       # r03: вердикт дисков «проходит»
    bad = L2T.run(l2p, cp, thp, top, None, cycle=False, run_id="RID_FIXTURE", pt_p=ptp, pt_run_id="PT_FIXTURE",
                  dv_p=_dump(tmp_path / "dv_bad_FIXTURE.json", dv_doc(bad_rows)))
    assert bad["status"] == "неполно" and bad["gates"]["disc_verdict_matches"]["mismatches"] == [dict(disc="r03_j103:pt_disc", what=["pass"])]
    other = L2T.run(l2p, cp, thp, top, None, cycle=False, run_id="RID_FIXTURE", pt_p=ptp, pt_run_id="PT_FIXTURE",
                    dv_p=_dump(tmp_path / "dv_other_FIXTURE.json", dv_doc(doc["rows"], pt_sha="FIXTURE")))
    assert "disc_verdict_inputs" in other["completeness"]["failed"]

    def skew(pt):
        pt["discs"][0]["mech"]["robust_solid_purge_exit"]["life_local_h"] *= 1.01
    sk = tmp_path / "skew"
    sk.mkdir()
    d2, _ = _v33(sk, edit=skew)
    assert not d2["gates"]["pt_exit_matches_v11"]["ok"] and "pt_exit_matches_v11" in d2["completeness"]["failed"]
    wrong = L2T.run(l2p, cp, thp, top, None, cycle=False, run_id="RID_FIXTURE", pt_p=ptp)        # прогон СТ не 080b
    assert "pt_run_id" in wrong["completeness"]["failed"]
    with pytest.raises(SystemExit):
        L2T.main(["--disc-verdict", good, "--out", str(tmp_path / "x.json")])                    # только с --pt-thermal
    # без --pt-thermal - v3.2 как прежде: ни строк v33, ни ворот итога СТ
    v32 = L2T.run(l2p, cp, thp, top, None, cycle=False, run_id="RID_FIXTURE")
    assert v32["version"] == "3.2" and "v33" not in v32["rows"][0] and "pt_exit_matches_v11" not in v32["gates"]


def test_v33_results_file_consistent():
    """итог v3.3 в репозитории: ворота, счётчики сходятся со строками, отбор - l3_select по вердикту v3.3; строки v32 - те же, что
    итог v3.2; не проходят ровно те варианты, у которых не проходит диск во вердикте дисков (второй способ)"""
    p = os.path.join(HERE, "aws", "l2_v31", "funnel_l2_v33_thermal_results.json")
    if not os.path.exists(p):
        pytest.skip("funnel_l2_v33_thermal_results.json ещё не собран (funnel_l2_thermal.py --pt-thermal)")
    d = json.load(open(p, encoding="utf-8"))
    assert d["version"] == "3.3" and d["completeness"]["ok"] and all(g["ok"] for g in d["gates"].values())
    assert {"pt_exit_matches_v11", "disc_verdict_matches", "pt_run_id"} <= set(d["gates"]) and d["sources"]["pt_thermal"]["run_id"] == L2T.PT_RUN_ID
    rows, s = d["rows"], d["summary"]
    assert s["n_pass_v33"] == sum(r["v33"]["pass"] for r in rows) and s["n_pass_v32"] == sum(r["v32"]["pass"] for r in rows)
    assert s["l3"]["v33"] == L2T.l3_select([dict(r, p=r["v33"]["pass"]) for r in rows], "p")
    assert s["changes_vs_v32"]["worse"] == [r["key"] for r in rows if r["v32"]["pass"] and not r["v33"]["pass"]]
    assert all(r["discs"]["pt_disc"]["column"] == "robust_solid_purge_exit" and r["discs"]["pt_disc"]["construction"] == "solid" for r in rows)
    assert all(r["discs"][t]["verdict"]["life_factor"] == 2.0 for r in rows for t in r["discs"])
    p32 = os.path.join(HERE, "aws", "l2_v31", "funnel_l2_v32_thermal_results.json")
    if os.path.exists(p32):
        v32 = {r["key"]: r["v32"]["pass"] for r in json.load(open(p32, encoding="utf-8"))["rows"]}
        assert {r["key"]: r["v32"]["pass"] for r in rows} == v32
    dvp = os.path.join(L2.REPO, d["sources"]["disc_verdict"]["file"])
    if os.path.exists(dvp) and L2._sha(dvp) == d["sources"]["disc_verdict"]["sha256"]:
        dv = json.load(open(dvp, encoding="utf-8"))
        nonstr = {r["key"] for r in rows if any(not f.startswith(L2T.STRENGTH_FAIL) for f in r["v33"]["fails"])}
        assert {r["key"] for r in rows if not r["v33"]["pass"]} - nonstr == set(dv["summary"]["fail_any"])


# --------------------------------------------------------------------------- повторный счёт подмножества: make_jobs_l23.py --only-keys,
# funnel_l2.py merge --rerun-in; причина отказа колеса - последняя строка stderr impeller.py рядом с кодом
_FAIL_TAIL = ("Traceback (most recent call last):\n  File \"impeller.py\", line 1, in <module>\nBuildFailed: объём 1.5e-03 > 1e-03 (FIXTURE)\n"
              "ОТКАЗ volume_check [BuildFailed]: объём тела против суммы частей 1.5e-03 > 1e-03 (FIXTURE)\n")


def _rerun_fixture(tmp_path):
    """основной прогон (FIXTURE, 2 части): у r02 колесо c2 - код 1 (причина - последней строкой stderr), у r03 колесо c1 - повтор без
    STEP; итог основного прогона - base/funnel_l2_results.json. Возврат: отбор, задания, итог, аргументы merge основного прогона"""
    src = _top50(tmp_path, [_variant(r) for r in range(1, 8)])
    cp = str(tmp_path / "cases.json")
    doc = L2.prepare(src, 50, cp, date="2026-12-04")
    dirs = [str(tmp_path / "runs" / "MAIN_FIXTURE" / f"l2-fx-geomfea-m{k}") for k in range(2)]
    for k in range(2):
        p = os.path.join(dirs[k], f"funnel_l2_geom-fea_coarse_s{k:02d}of2.json")
        _part_full(p, cp, doc, k, 2, code={"routes/gtu/funnel/funnel_l2.py": "FIXTURE-main"})
        d = json.load(open(p, encoding="utf-8"))
        g = d["results"]["geom"]
        if "r02_j102_c2" in g:
            g["r02_j102_c2"] = dict(rc=1, seconds=15.3, stderr_tail=_FAIL_TAIL)
        if "r03_j103_c1" in g:
            g["r03_j103_c1"] = dict(rc=0, seconds=345.1, step_ok=False, first_rc=-11)
        with open(p, "w", encoding="utf-8") as fh:
            json.dump(d, fh, ensure_ascii=False)
    base_args = dict(cases=cp, inp=dirs, what="geom,fea", shards=2)
    assert L2.merge(L2.argparse.Namespace(**base_args, out_dir=str(tmp_path / "base"))) == 0
    return src, cp, str(tmp_path / "base" / "funnel_l2_results.json"), base_args


def _rerun_parts(tmp_path, sub, S=10, fea=None, drop_shard=None):
    sd = json.load(open(sub, encoding="utf-8"))
    rd = str(tmp_path / "runs" / "RERUN_FIXTURE" / "l2-fxr-geomfea-m0")
    shutil.rmtree(rd, ignore_errors=True)
    for k in range(S):
        if k == drop_shard:
            continue
        p = os.path.join(rd, f"funnel_l2_geom-fea_coarse_s{k:02d}of{S}.json")
        _part_full(p, sub, sd, k, S, code={"routes/gtu/funnel/funnel_l2.py": "FIXTURE-rerun"})
        d = json.load(open(p, encoding="utf-8"))
        for x in d["results"]["geom"].values():
            x["step_ok"] = True
        d["results"]["fea"].update({x: dict(d["results"]["fea"][x], **y) for x, y in (fea or {}).items() if x in d["results"]["fea"]})
        with open(p, "w", encoding="utf-8") as fh:
            json.dump(d, fh, ensure_ascii=False)
    return rd


def test_merge_wheel_failure_reason_from_stderr(tmp_path):
    """отказ колеса: к «(код N)» дописана последняя строка stderr impeller.py («ОТКАЗ <code> [<kind>]: ...»), в сводке колеса -
    stderr_last; тайм-аут - пометка funnel_l2; у построенного колеса поля нет"""
    import make_jobs_l23 as MJ
    _, _, base_p, _ = _rerun_fixture(tmp_path)
    r = json.load(open(base_p, encoding="utf-8"))
    by = {x["key"]: x for x in r["rows"]}
    want = "ОТКАЗ volume_check [BuildFailed]: объём тела против суммы частей 1.5e-03 > 1e-03 (FIXTURE)"
    assert by["r02_j102"]["fails"] == [f"геометрия колеса не построена: r02_j102_c2 (код 1: {want})"] and not by["r02_j102"]["pass"]
    assert by["r02_j102"]["geom"]["r02_j102_c2"]["stderr_last"] == want and "stderr_last" not in by["r02_j102"]["geom"]["r02_j102_c1"]
    assert by["r03_j103"]["pass"] and any(n.startswith("STEP не записан") for n in by["r03_j103"]["notes"])
    assert L2._stderr_last(dict(rc="timeout", stderr_tail="...\n[funnel_l2] снят по тайм-ауту 600 с")) == "[funnel_l2] снят по тайм-ауту 600 с"
    assert L2._stderr_last(dict(rc="error", error="OSError: FIXTURE")) == "OSError: FIXTURE" and L2._stderr_last(dict(rc=1)) == ""
    assert len(L2._stderr_last(dict(stderr_tail="x" * 1000))) == 300
    # кандидаты повторного счёта: колесо не построено или STEP не записан
    rk = MJ.rerun_keys(r)
    assert list(rk) == ["r02_j102", "r03_j103"] and rk["r02_j102"][0]["rc"] == 1 and rk["r03_j103"][0]["step_ok"] is False


def test_merge_rerun_subset(tmp_path):
    """повторный счёт подмножества (--rerun-in, --rerun-cases): колёса вариантов подмножества - из повтора (10 частей, 8 пустых),
    прочность - основного прогона, повтор прочности - сверка; отказы: прочность повтора другая, нет части, варианты разные, без geom"""
    import make_jobs_l23 as MJ
    src, cp, base_p, base_args = _rerun_fixture(tmp_path)
    sub = str(tmp_path / "cases_rerun.json")
    sd = MJ.subset_cases(cp, ["r03_j103", "r02_j102"], sub)
    assert [v["key"] for v in sd["variants"]] == ["r02_j102", "r03_j103"] and [v["slot"] for v in sd["variants"]] == [0, 1]
    assert sd["select"]["mode"] == "only_keys" and sd["select"]["sha256"] == L2._sha(cp) and sd["input"] == json.load(open(cp))["input"]
    assert [len(L2.mine(sd, 10, [k])) for k in range(10)] == [1, 1] + [0] * 8
    rd = _rerun_parts(tmp_path, sub)
    rr = dict(rerun_in=[rd], rerun_cases=sub, rerun_shards=10)
    assert L2.merge(L2.argparse.Namespace(**base_args, **rr, out_dir=str(tmp_path / "m"))) == 0
    r = json.load(open(tmp_path / "m" / "funnel_l2_results.json", encoding="utf-8"))
    by = {x["key"]: x for x in r["rows"]}
    assert r["completeness"]["ok"] and r["n_pass"] == 7 and by["r02_j102"]["pass"] and by["r02_j102"]["geom_ok"]
    assert not any("STEP" in n for n in by["r03_j103"].get("notes", [])) and by["r03_j103"]["geom"]["r03_j103_c1"]["step_ok"] is True
    assert by["r02_j102"]["rerun"]["was"]["r02_j102_c2"]["rc"] == 1 and by["r02_j102"]["rerun"]["fea_same"] and "rerun" not in by["r01_j101"]
    rb = r["rerun"]
    assert rb["keys"] == ["r02_j102", "r03_j103"] and rb["fea_check"]["ok"] and rb["fea_check"]["max_rel"] == 0.0 and rb["fea_check"]["n_values"] == 40
    assert sorted(rb["geom_replaced"]) == ["r02_j102_c1", "r02_j102_c2", "r03_j103_c1", "r03_j103_c2"]
    assert r["inputs"][0]["file"] == "cases.json" and r["inputs"][1]["role"].startswith("повторный счёт") and r["inputs"][1]["shards"] == 10
    assert r["code_sha256"] == {"routes/gtu/funnel/funnel_l2.py": "FIXTURE-main"} and r["inputs"][1]["code_sha256"]["routes/gtu/funnel/funnel_l2.py"] == "FIXTURE-rerun"
    assert sum(1 for x in r["inputs"] if str(x.get("part", "")).startswith("rerun:geom:")) == 10
    # то же из командной строки
    assert L2.main(["merge", "--cases", cp, "--in", *base_args["inp"], "--what", "geom,fea", "--shards", "2", "--rerun-in", rd,
                    "--rerun-cases", sub, "--rerun-shards", "10", "--out-dir", str(tmp_path / "m_cli")]) == 0
    # прочность повтора не совпала с основным прогоном - неполнота, код 2
    _rerun_parts(tmp_path, sub, fea={"r02_j102:turb_disc": dict(burst_margin_120=1.2 * (1 + 1e-4))})
    assert L2.merge(L2.argparse.Namespace(**base_args, **rr, out_dir=str(tmp_path / "m2"))) == 2
    r2 = json.load(open(tmp_path / "m2" / "funnel_l2_results.json", encoding="utf-8"))
    assert not r2["rerun"]["fea_check"]["ok"] and r2["rerun"]["fea_check"]["mismatches"][0]["disc"] == "r02_j102:turb_disc"
    assert any("не совпала" in p for p in r2["completeness"]["problems"]) and not {x["key"]: x for x in r2["rows"]}["r02_j102"]["rerun"]["fea_same"]
    # шум сборки ccx в допуске - не отказ
    _rerun_parts(tmp_path, sub, fea={"r02_j102:turb_disc": dict(burst_margin_120=1.2 * (1 + 1e-7))})
    assert L2.merge(L2.argparse.Namespace(**base_args, **rr, out_dir=str(tmp_path / "m3"))) == 0
    # нет части повтора с колесом - потеря, код 2
    _rerun_parts(tmp_path, sub, drop_shard=0)
    assert L2.merge(L2.argparse.Namespace(**base_args, **rr, out_dir=str(tmp_path / "m4"))) == 2
    r4 = json.load(open(tmp_path / "m4" / "funnel_l2_results.json", encoding="utf-8"))
    assert any("повторный счёт geom: нет частей [0]" in p for p in r4["completeness"]["problems"])
    assert any(p.startswith("повторный счёт fea: потеряны") for p in r4["completeness"]["problems"]) and r4["rerun"]["fea_check"]["ok"]
    _rerun_parts(tmp_path, sub)
    # варианты подмножества другие (аргументы impeller.py) - отказ до слияния
    bad = json.load(open(sub, encoding="utf-8"))
    bad["variants"][0]["stages"][0]["args"]["d2"] += 0.01
    bad_p = str(tmp_path / "cases_rerun_bad.json")
    json.dump(bad, open(bad_p, "w", encoding="utf-8"), ensure_ascii=False)
    with pytest.raises(SystemExit, match="разные"):
        L2.merge(L2.argparse.Namespace(**base_args, **dict(rr, rerun_cases=bad_p), out_dir=str(tmp_path / "m5")))
    with pytest.raises(SystemExit, match="без geom"):
        L2.merge(L2.argparse.Namespace(**dict(base_args, what="fea"), **rr, out_dir=str(tmp_path / "m7")))
    with pytest.raises(SystemExit, match="вместе"):
        L2.merge(L2.argparse.Namespace(**base_args, rerun_in=[rd], rerun_cases=None, rerun_shards=None, out_dir=str(tmp_path / "m8")))
    rd2 = _rerun_parts(tmp_path, sub, S=2)                                             # части повтора в --in основного прогона
    with pytest.raises(SystemExit, match="--rerun-in"):
        L2.merge(L2.argparse.Namespace(**dict(base_args, inp=base_args["inp"] + [rd2]), out_dir=str(tmp_path / "m6")))


def _edit_part(rd, k, S, fn):
    """FIXTURE: правка части k из S в папке задачи на месте"""
    p = os.path.join(rd, f"funnel_l2_geom-fea_coarse_s{k:02d}of{S}.json")
    d = json.load(open(p, encoding="utf-8"))
    fn(d)
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(d, fh, ensure_ascii=False)


def _dump_json(path, doc):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False)
    return str(path)


def test_merge_rerun_negative(tmp_path):
    """повторный счёт, отказы: ресурс None (бесконечный) против числа, error у одной стороны, задание диска подмножества другое, два
    отпечатка кода повтора, задвоенные варианты подмножества и ключи частей повтора, потеря колеса повтора при наличии части; тайм-ауты
    итога с заменой колёс; stderr_last - только у отказа"""
    import make_jobs_l23 as MJ
    src, cp, base_p, base_args = _rerun_fixture(tmp_path)
    sub = str(tmp_path / "cases_rerun.json")
    MJ.subset_cases(cp, ["r02_j102", "r03_j103"], sub)

    def merge(name, rd, rerun_cases=sub):
        rc = L2.merge(L2.argparse.Namespace(**base_args, rerun_in=[rd], rerun_cases=rerun_cases, rerun_shards=10,
                                            out_dir=str(tmp_path / name)))
        return rc, json.load(open(tmp_path / name / "funnel_l2_results.json", encoding="utf-8"))
    # None - бесконечный ресурс: совпадает только с None
    assert L2._rel_diff(None, None) == 0.0 and L2._rel_diff(None, 1e6) == math.inf and L2._rel_diff(1e6, None) == math.inf
    rd = _rerun_parts(tmp_path, sub, fea={"r02_j102:turb_disc": dict(life_local_h=None)})
    rc, r = merge("n1", rd)
    fc = r["rerun"]["fea_check"]
    assert rc == 2 and not fc["ok"] and fc["max_rel"] is None
    assert fc["mismatches"] == [dict(disc="r02_j102:turb_disc", what="life_local_h", main=1e6, rerun=None, rel=None)]
    # ошибка disk.py у одной стороны - расхождение без сравнения чисел
    rd = _rerun_parts(tmp_path, sub, fea={"r03_j103:turb_disc": dict(error="ccx FIXTURE")})
    rc, r = merge("n2", rd)
    fc = r["rerun"]["fea_check"]
    assert rc == 2 and not fc["ok"] and fc["mismatches"] == [dict(disc="r03_j103:turb_disc", what="error", main=None, rerun="ccx FIXTURE")]
    by = {x["key"]: x for x in r["rows"]}
    assert by["r03_j103"]["rerun"]["fea_same"] is False and by["r02_j102"]["rerun"]["fea_same"] is True
    # задание диска подмножества другое (колёса те же) - отказ до слияния: отпечаток варианта несёт и диски
    rd = _rerun_parts(tmp_path, sub)
    for change in (lambda v: v["disks"][0]["case"].update(rpm=v["disks"][0]["case"]["rpm"] * 1.01),
                   lambda v: v["disks"][-1].update(sens="FIXTURE")):
        bad = json.load(open(sub, encoding="utf-8"))
        change(bad["variants"][0])
        with pytest.raises(SystemExit, match="разные"):
            merge("n3", rd, _dump_json(tmp_path / "cases_rerun_bad.json", bad))
    # задвоенный вариант подмножества - отказ
    dup = json.load(open(sub, encoding="utf-8"))
    dup["variants"].append(dict(dup["variants"][0], slot=2))
    with pytest.raises(SystemExit, match="задвоены"):
        merge("n3", rd, _dump_json(tmp_path / "cases_rerun_dup.json", dup))
    # два отпечатка кода в частях повтора - неполнота
    _edit_part(rd, 1, 10, lambda d: d.update(code_sha256={"routes/gtu/funnel/funnel_l2.py": "FIXTURE-rerun-other"}))
    rc, r = merge("n4", rd)
    assert rc == 2 and any("разным кодом" in p and "повторный счёт" in p for p in r["completeness"]["problems"])
    # ключ колеса повтора в двух частях - неполнота
    rd = _rerun_parts(tmp_path, sub)
    s0 = json.load(open(os.path.join(rd, "funnel_l2_geom-fea_coarse_s00of10.json"), encoding="utf-8"))
    _edit_part(rd, 1, 10, lambda d: d["results"]["geom"].update(r02_j102_c1=s0["results"]["geom"]["r02_j102_c1"]))
    rc, r = merge("n5", rd)
    assert rc == 2 and "повторный счёт geom: r02_j102_c1 задвоен" in r["completeness"]["problems"]
    # колесо повтора потеряно, а часть есть - неполнота, колесо в итоге не построено
    rd = _rerun_parts(tmp_path, sub)
    _edit_part(rd, 0, 10, lambda d: d["results"]["geom"].pop("r02_j102_c2"))
    rc, r = merge("n6", rd)
    assert rc == 2 and "повторный счёт geom: потеряны ['r02_j102_c2']" in r["completeness"]["problems"]
    assert not {x["key"]: x for x in r["rows"]}["r02_j102"]["geom_ok"]
    # тайм-ауты итога: колесо повтора с тайм-аутом - в geom_timeouts; тайм-аут основного прогона у заменённого колеса - нет, у варианта
    # вне подмножества - остаётся (части основного прогона правятся последними: выше они нужны как есть)
    tmo = dict(rc="timeout", seconds=600.2, stderr_tail="...\n[funnel_l2] снят по тайм-ауту 600 с")
    for k in range(2):
        def put(d):
            g = d["results"]["geom"]
            g.update({x: dict(tmo) for x in ("r03_j103_c2", "r05_j105_c1") if x in g})
        _edit_part(base_args["inp"][k], k, 2, put)
    rd = _rerun_parts(tmp_path, sub)
    _edit_part(rd, 0, 10, lambda d: d["results"]["geom"].update(r02_j102_c1=dict(tmo)))
    rc, r = merge("n7", rd)
    by = {x["key"]: x for x in r["rows"]}
    assert rc == 0 and r["geom_timeouts"] == ["r02_j102_c1", "r05_j105_c1"]
    assert by["r02_j102"]["fails"] == ["геометрия колеса не построена: r02_j102_c1 (код timeout: [funnel_l2] снят по тайм-ауту 600 с)"]
    assert by["r03_j103"]["geom_ok"] and by["r03_j103"]["rerun"]["was"]["r03_j103_c2"]["rc"] == "timeout"
    # stderr_last - только у отказа: предупреждения построенного колеса причиной не становятся
    assert "stderr_last" not in L2._geom_row(dict(rc=0, step_ok=False, stderr_tail="предупреждение FIXTURE"))
    assert L2._geom_row(dict(rc=1, stderr_tail="ОТКАЗ x [y]: FIXTURE"))["stderr_last"] == "ОТКАЗ x [y]: FIXTURE"


def test_make_jobs_only_keys_gates_negative(tmp_path, monkeypatch):
    """--only-keys, ворота на отказ: impeller.py тот же, что в коде итога (повтор даст те же отказы); подмножество на диске не совпало с
    исходными заданиями (сверка - по файлу, перечитанному с диска). Закрепление данных материала и make_model.py (подмножество -
    последним), сторож на 2 × тайм-аут колеса с подготовкой машины после T0, пометка «предварительно» - только если задана"""
    import make_jobs_l23 as MJ
    src, cp, base_p, _ = _rerun_fixture(tmp_path)
    sub = str(tmp_path / "aws" / "cases_rerun.json")
    keys = list(MJ.rerun_keys(json.load(open(base_p, encoding="utf-8"))))
    imp = "routes/gtu/platform/geom/impeller.py"
    b = json.load(open(base_p, encoding="utf-8"))
    b["code_sha256"][imp] = L2._sha(L2.IMPELLER)                                   # итог посчитан тем же impeller.py
    d = MJ.level2_rerun(src, cp, keys, sub, "fxr", 10, 1, base_results=_dump_json(tmp_path / "base_same_imp.json", b))
    g = d["gates"]["impeller_changed"]
    assert g["ok"] is False and g["base_results"] == g["now"] == L2._sha(L2.IMPELLER)
    real = MJ.subset_cases

    def spoiled(cases, keys_, out):                                                # файл на диске - не тот, что в памяти
        doc = real(cases, keys_, out)
        bad = json.load(open(MJ._p(out), encoding="utf-8"))
        bad["variants"][0]["disks"][0]["case"]["rpm"] *= 1.01
        _dump_json(MJ._p(out), bad)
        return doc
    monkeypatch.setattr(MJ, "subset_cases", spoiled)
    d2 = MJ.level2_rerun(src, cp, keys, sub, "fxr", 10, 1, base_results=base_p)
    assert d2["gates"]["variants_same"]["ok"] is False and d2["input"]["sub_cases_sha256"] == L2._sha(sub)
    monkeypatch.setattr(MJ, "subset_cases", real)
    d3 = MJ.level2_rerun(src, cp, keys, sub, "fxr", 10, 1, base_results=base_p, preliminary="FIXTURE: предварительно")
    assert d3["gates"]["variants_same"]["ok"] and d3["gates"]["impeller_changed"]["ok"]
    cs, line0 = d3["input"]["code_sha256"], d3["jobs"][0]["container_setup"][0]
    assert set(MJ.RERUN_PINS) == {"routes/gtu/platform/fea/materials.json", "routes/gtu/funnel/make_model.py"} and list(cs)[-1] == sub
    assert all(cs[p] == L2._sha(os.path.join(L2.REPO, p)) and f"{cs[p]} {p}" in line0 for p in MJ.RERUN_PINS)
    assert d3["gates"]["code"]["pins"] == list(MJ.RERUN_PINS) and "ok" not in d3["gates"]["code"]
    need = MJ.RUNNER_UPLOAD_RESERVE_MIN + MJ.BOOT_MIN + MJ.SETUP_GEOM_MIN + 2 * L2.WHEEL_TIMEOUT_S / 60 + MJ.MARGIN_MIN
    assert d3["estimate"]["machine_min"]["worst_wheel_hang"] == [round(need, 1)] and d3["jobs"][0]["max_min"] >= math.ceil(need)
    assert d3["merge"]["preliminary"] == d3["expect"]["preliminary"] == d3["gates"]["decision"]["not_covered"] == "FIXTURE: предварительно"
    assert d3["merge"]["where"].endswith(". FIXTURE: предварительно") and "предварительно" in d3["_comment"]
    assert "preliminary" not in d2["merge"] and "preliminary" not in (d2["expect"] or {}) and d2["gates"]["decision"]["not_covered"] is None
    assert "код 1 - исключение" in d3["merge"]["stop"] and "--what geom" in d3["merge"]["stop"]


def test_jobs_l2_v31_rerun_thermal_command_from_repo_root(tmp_path, monkeypatch):
    """шаг v3.2 слияния jobs_l2_v31_rerun.json (funnel_l2_thermal.py) - строкой команды из корня репозитория, со сверкой с циклом:
    импорт gtu_cycle делает os.chdir в routes/gtu, относительный --out после него уезжал (FileNotFoundError, код 1). --out - во
    временную папку относительным путём; итог v3.2 в репозитории не трогается"""
    import shlex
    pytest.importorskip("cantera")
    p = os.path.join(HERE, "jobs_l2_v31_rerun.json")
    if not os.path.exists(p):
        pytest.skip("jobs_l2_v31_rerun.json ещё не собран (make_jobs_l23.py --only-keys auto)")
    argv = shlex.split(json.load(open(p, encoding="utf-8"))["merge"]["commands"][-1])
    assert argv[:2] == ["python3", "routes/gtu/funnel/funnel_l2_thermal.py"] and "--no-cycle" not in argv
    i = argv.index("--out") + 1
    real_out = os.path.join(L2.REPO, argv[i])
    before = L2._sha(real_out) if os.path.exists(real_out) else None
    monkeypatch.chdir(L2.REPO)
    argv[i] = os.path.relpath(str(tmp_path / "v32_FIXTURE.json"), L2.REPO)
    monkeypatch.delitem(sys.modules, "gtu_cycle", raising=False)                  # импорт заново - с его os.chdir
    assert L2T.main(argv[2:]) in (0, 2) and (tmp_path / "v32_FIXTURE.json").exists()
    assert (L2._sha(real_out) if os.path.exists(real_out) else None) == before


def test_make_jobs_only_keys(tmp_path, monkeypatch):
    """--only-keys: подмножество заданий (варианты как есть, slot по div_rank, побайтно то же при повторной сборке), одна машина на 10
    частей, код и подмножество - в сверке sha256, слияние - с --rerun-in; auto - варианты итога без кода 0 или без STEP; отказы"""
    import make_jobs_l23 as MJ
    src, cp, base_p, _ = _rerun_fixture(tmp_path)
    sub = str(tmp_path / "aws" / "cases_rerun.json")
    keys = list(MJ.rerun_keys(json.load(open(base_p, encoding="utf-8"))))
    d = MJ.level2_rerun(src, cp, keys, sub, "fxr", 10, 1, base_results=base_p, keys_mode="auto")
    assert [j["name"] for j in d["jobs"]] == ["l2-fxr-geomfea-m0"] and d["jobs"][0]["max_min"] >= 30
    cmd = d["jobs"][0]["command"]
    assert f"--cases {sub} --what geom,fea " in cmd and cmd.split("--shard ")[1].split()[0] == ",".join(map(str, range(10)))
    assert f"--wheel-timeout {L2.WHEEL_TIMEOUT_S:g}" in cmd and d["jobs"][0]["container_setup"][0].startswith("printf ")
    assert sub in d["input"]["code_sha256"] and cp not in d["input"]["code_sha256"] and "routes/gtu/funnel/funnel_l2.py" in d["input"]["code_sha256"]
    e = d["estimate"]
    assert e["variants"] == 2 and e["wheels"] == 4 and e["disks"] == 20 and e["empty_shards"] == list(range(2, 10))
    assert e["upper_bound_usd"]["total"] > 0 and e["t_wheel_aws"]["subset_wheels_s"]["r02_j102_c2"] == 15.3
    g = d["gates"]
    assert all(g[k]["ok"] for k in ("keys", "variants_same", "base_results", "decision", "impeller_changed"))
    assert g["keys"]["mode"] == "auto" and g["keys"]["not_in_results_problems"] == [] and g["keys"]["results_problems_not_in_keys"] == []
    mc = d["merge"]["commands"]
    assert len(mc) == 1 and "<ключи слияния итога>" in mc[0] and f"--rerun-cases {sub} --rerun-shards 10" in mc[0]
    assert "<run_id>/l2-fxr-geomfea-m0" in mc[0]
    x = d["expect"]["v31"]
    assert x["n_pass_before"] == 6 and x["n_pass_after"] == 7 and {v["key"]: v["pass_after"] for v in x["variants"]} == {"r02_j102": True, "r03_j103": True}
    sd = json.load(open(sub, encoding="utf-8"))
    full = {v["key"]: v for v in json.load(open(cp, encoding="utf-8"))["variants"]}
    assert all(L2._variant_fp(v) == L2._variant_fp(full[v["key"]]) and v["pending"] == full[v["key"]]["pending"] for v in sd["variants"])
    b1 = open(sub, "rb").read()
    MJ.level2_rerun(src, cp, list(reversed(keys)), sub, "fxr", 10, 1, base_results=base_p)
    assert open(sub, "rb").read() == b1                                                # побайтно тот же (sha256 закреплён в задаче)
    d2 = MJ.level2_rerun(src, cp, keys, sub, "fxr", 10, 2, base_results=base_p)
    got = sorted(int(s) for j in d2["jobs"] for s in j["command"].split("--shard ")[1].split()[0].split(","))
    assert len(d2["jobs"]) == 2 and got == list(range(10))
    with pytest.raises(SystemExit):
        MJ.level2_rerun(src, cp, keys, sub, "fxr", 9, 1, base_results=base_p)          # меньше 10 частей
    with pytest.raises(SystemExit, match="r99_j999"):
        MJ.level2_rerun(src, cp, ["r99_j999"], sub, "fxr", 10, 1, base_results=base_p)  # нет такого варианта
    with pytest.raises(SystemExit, match="один путь"):
        MJ.level2_rerun(src, cp, keys, cp, "fxr", 10, 1, base_results=base_p)
    other = str(tmp_path / "cases_other.json")
    L2.prepare(src, 50, other, date="2026-12-01")
    with pytest.raises(SystemExit, match="собран не по"):
        MJ.level2_rerun(src, other, keys, sub, "fxr", 10, 1, base_results=base_p)    # итог посчитан по другому файлу заданий
    # командная строка: файл задач, auto, отказы вместе с другими режимами и для запущенного файла
    monkeypatch.setattr(MJ, "HERE", str(tmp_path))
    monkeypatch.setattr(MJ.J0, "plan_check", lambda path, out: dict(exit_code=0, lines=["[план] FIXTURE"]))
    argv = ["--only-keys", "auto", "--cases", cp, "--top50", src, "--rerun-results", base_p, "--rerun-cases-out", sub, "--tag", "fxr",
            "--out-l2", "jobs_fx_rerun.json"]
    assert MJ.main(argv) == 0
    jf = json.load(open(tmp_path / "jobs_fx_rerun.json", encoding="utf-8"))
    assert jf["gates"]["plan"]["ok"] and jf["input"]["keys"] == keys and len(jf["jobs"]) == 1 and jf["input"]["keys_mode"] == "auto"
    with pytest.raises(SystemExit, match="вместе"):
        MJ.main(argv + ["--l2-fea-only"])
    jf["launched"] = dict(run_id="RID_FIXTURE", commit="FIXTURE")
    (tmp_path / "jobs_fx_rerun.json").write_text(json.dumps(jf, ensure_ascii=False))
    with pytest.raises(SystemExit, match="запущен"):
        MJ.main(argv)


def test_jobs_l2_v31_rerun_file():
    """файл задач повторного счёта колёс L2 v3.1 (make_jobs_l23.py --only-keys auto): подмножество - варианты заданий v3.1 как есть,
    ключи - все варианты итога v3.1 с колесом без кода 0 или без STEP, код и подмножество - как в рабочей копии, слияние - в итог v3.1
    с папками основного прогона и --rerun-in, затем v3.2"""
    import make_jobs_l23 as MJ
    p = os.path.join(HERE, "jobs_l2_v31_rerun.json")
    if not os.path.exists(p):
        pytest.skip("jobs_l2_v31_rerun.json ещё не собран (make_jobs_l23.py --only-keys auto)")
    d = json.load(open(p, encoding="utf-8"))
    assert d["plan_check"]["exit_code"] == 0 and d["jobs"] and all("-geomfea-m" in j["name"] and "--what geom,fea " in j["command"]
                                                                   for j in d["jobs"])
    S = d["input"]["shards"]["geomfea"]
    got = sorted(int(x) for j in d["jobs"] for x in j["command"].split("--shard ")[1].split()[0].split(","))
    assert S >= 10 and got == list(range(S))
    base = json.load(open(os.path.join(L2.REPO, d["input"]["base_results"]), encoding="utf-8"))
    if base.get("rerun"):                     # итог уже слит с повтором: ключи - его
        assert base["rerun"]["keys"] == d["input"]["keys"] and base["rerun"]["sha256"] == d["input"]["sub_cases_sha256"]
    elif d["input"]["keys_mode"] == "auto":
        assert d["input"]["keys"] == sorted(MJ.rerun_keys(base), key=lambda k: int(k[1:].split("_")[0]))
    sub = json.load(open(os.path.join(L2.REPO, d["input"]["sub_cases"]), encoding="utf-8"))
    full = {v["key"]: v for v in json.load(open(os.path.join(L2.REPO, d["input"]["cases"]), encoding="utf-8"))["variants"]}
    assert [v["key"] for v in sub["variants"]] == d["input"]["keys"]
    assert all(L2._variant_fp(v) == L2._variant_fp(full[v["key"]]) for v in sub["variants"])
    assert sub["select"]["sha256"] == L2._sha(os.path.join(L2.REPO, d["input"]["cases"])) == base["inputs"][0]["sha256"]
    g = d["gates"]
    assert all(g[k]["ok"] for k in ("keys", "variants_same", "impeller_changed", "base_results", "decision", "plan"))
    mc = [c for c in d["merge"]["commands"] if " merge " in c]
    assert len(mc) == 1 and "<run_id>" not in mc[0].split("--rerun-in")[0] and base["inputs"][0]["dirs"][0] in mc[0]
    assert f"--rerun-cases {d['input']['sub_cases']} --rerun-shards {S}" in mc[0] and "--geom-in" in mc[0]
    assert all(f"<run_id>/{j['name']}" in mc[0] for j in d["jobs"]) and "funnel_l2_thermal.py" in d["merge"]["commands"][-1]
    # прочность-сверка зависит от данных материала и make_model.py - они в сверке задачи; v3.2 по прежнему тепловому итогу - предварительно
    assert set(MJ.RERUN_PINS) <= set(d["input"]["code_sha256"]) and list(d["input"]["code_sha256"])[-1] == d["input"]["sub_cases"]
    assert "предварительно" in d["merge"]["preliminary"] and d["merge"]["preliminary"] == d["expect"]["preliminary"]
    assert d["jobs"][0]["max_min"] >= math.ceil(MJ.RUNNER_UPLOAD_RESERVE_MIN + MJ.BOOT_MIN + MJ.SETUP_GEOM_MIN + 2 * L2.WHEEL_TIMEOUT_S / 60
                                                 + MJ.MARGIN_MIN)
    if d.get("launched"):
        assert d["launched"]["run_id"] and d["launched"]["commit"]
        return
    for path, sha in d["input"]["code_sha256"].items():
        if path in MJ.RERUN_PINS:
            # файлы других потоков (их рабочая копия может быть в правке): задача клонирует ветку - сверка с git HEAD
            assert _committed_sha(path) == sha, (f"{path} в HEAD не тот, что при сборке jobs_l2_v31_rerun.json - пересобрать в чистой копии "
                                                 "HEAD (make_jobs_l23.py --only-keys auto)")
            continue
        assert L2._sha(os.path.join(L2.REPO, path)) == sha, f"{path} изменился после сборки jobs_l2_v31_rerun.json - make_jobs_l23.py --only-keys auto"


def _committed_sha(rel):
    """sha256 файла в git HEAD (его клонирует задача); нет git или файла в HEAD - рабочей копии"""
    import hashlib, subprocess
    try:
        blob = subprocess.run(["git", "-C", L2.REPO, "show", f"HEAD:{rel}"], capture_output=True, check=True, timeout=30).stdout
        return hashlib.sha256(blob).hexdigest()
    except (OSError, subprocess.SubprocessError):
        return L2._sha(os.path.join(L2.REPO, rel))
