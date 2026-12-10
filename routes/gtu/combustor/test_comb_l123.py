"""Тесты уровней 1-3 воронки камеры: входы, генераторы кейсов, разбор итогов, сеть акустических элементов, слияние,
пакеты задач (без AWS). Сетка OpenFOAM проверяется, если blockMesh есть в окружении (иначе тест пропускается).
Значения в рядах для разбора и слияния - выдуманные, помечены SYNTHETIC. Запуск: python -m pytest -q test_comb_l123.py
"""
import json, math, os, shutil, subprocess, sys, tempfile

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import comb_acoustic as CA  # noqa: E402
import comb_cfd as CF       # noqa: E402
import comb_cfd3d as C3     # noqa: E402
import comb_l1 as L1        # noqa: E402
import comb_post as CP      # noqa: E402
import merge_l1 as M1       # noqa: E402
import prepare_l1 as P      # noqa: E402

DEBUG = os.path.join(HERE, "comb_l0_debug_results.json")


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    out = tmp_path_factory.mktemp("l1") / "l1_inputs.json"
    P.main([DEBUG, "--k", "12", "--out", str(out)])
    return json.load(open(out, encoding="utf-8")), str(out)


def test_prepare_deterministic_and_diverse(inputs, tmp_path):
    d, _ = inputs
    assert d["k"] == 12 and len(d["entries"]) == 12
    assert len(d["niches"]) == 12                                   # по кругу ниш: все разные
    out2 = tmp_path / "again.json"
    P.main([DEBUG, "--k", "12", "--out", str(out2)])
    assert json.load(open(out2, encoding="utf-8"))["fingerprint"] == d["fingerprint"]
    for e in d["entries"]:
        assert len(e["loads"]) == 3 and e["loads"][0]["load"] == 1.0
        assert e["loads"][0]["hot_init"]["T"] >= P.T_IGN_MIN


def test_shard_partition():
    for n, S in ((500, 25), (40, 20), (12, 6)):
        allidx = sorted(sum((L1.shard_indices(n, k, S) for k in range(S)), []))
        assert allidx == list(range(n))


def test_cell_mass_flow_matches_element(inputs, tmp_path):
    """осевая скорость на входе канала даёт расход воздуха элемента (клин -> полный элемент)"""
    d, _ = inputs
    for k, e in enumerate(d["entries"]):
        desc = CF.build_cell_case(e, 0, str(tmp_path / f"c{k}"))
        g = CF.cell_geometry(e, 0)
        assert desc["fuel_mode"] == "profile"                       # щель выключена (RING = False, README)
        U = CP.read_field(str(tmp_path / f"c{k}" / "0" / "U"))["boundary"]["inlet_air"]["value"]
        rs, nr = desc["rs"], desc["nr"]
        j0 = 1 if g["r_in"] > 0 else 0
        j1 = rs.index(g["r_ch"]) - 1
        A = [math.pi * (b * b - a * a) for j in range(j0, j1 + 1)
             for a, b in zip(*CF._graded_edges(rs[j], rs[j + 1], nr[j], 1.0))]
        m_air = 0.0
        L = e["loads"][0]
        for (ux, uy, uz), ph, a in zip(U, desc["phi_profile"]["phi"], A):
            Y = CF.mix_Y(ph, e["far_st"])
            m_air += CF.rho_of(L["p3_Pa"], L["T3_K"], Y) * (1 - Y["CH4"]) * uz * a
        assert abs(m_air / g["m_air_main"] - 1) < 1e-6


def test_profile_mean_phi(inputs):
    """профиль смеси: средняя phi по расходу воздуха = phi элемента (с самостратификацией - по доле a_eff)"""
    d, _ = inputs
    for e in d["entries"]:
        for li in range(3):
            g = CF.cell_geometry(e, li)
            r = np.linspace(g["r_in"], g["r_ch"], 4001)[1:] - 0.5 * (g["r_ch"] - g["r_in"]) / 4000
            ph = np.array(CF._profile_phi(e, li, g, r))
            w = r                                                   # площадь кольца ~ r dr
            want = (g["m_fuel_main"] / g["m_air_main"]) / e["far_st"]
            assert abs((ph * w).sum() / w.sum() - want) / want < 2e-3


def test_generators_3d(inputs, tmp_path):
    d, _ = inputs
    for k, e in enumerate(d["entries"][:4]):
        a = C3.build_element3d_case(e, 0, str(tmp_path / f"e{k}"))
        assert a["n_cells"] > 0 and "inlet_fuel" in a["patches"]
        if a["mode"] == "cyclic":
            assert {"cyc_lo", "cyc_hi"} <= set(a["patches"])
        h = e["loads"][0]["hot_init"]
        b = C3.build_liner3d_cht_case(e, dict(T=h["T_eq"], Y=h["Y"]), str(tmp_path / f"l{k}"))
        assert b["n_cells"] > 0 and os.path.exists(tmp_path / f"l{k}" / "Allmesh")


@pytest.mark.skipif(shutil.which("blockMesh") is None, reason="нет OpenFOAM")
def test_blockmesh_checkmesh(inputs, tmp_path):
    d, _ = inputs
    e = d["entries"][6]
    case = tmp_path / "c"
    CF.build_cell_case(e, 0, str(case), of="1912")
    env = dict(os.environ)
    subprocess.run(["blockMesh"], cwd=case, capture_output=True, env=env, timeout=300)
    r = subprocess.run(["checkMesh"], cwd=case, capture_output=True, text=True, env=env, timeout=300)
    if "etc entry" in (r.stdout + r.stderr):
        pytest.skip("окружение OpenFOAM не подключено")
    assert "Mesh OK." in r.stdout
    m = CP.Mesh(str(case))                                         # объём клина = аналитика
    g = CF.cell_geometry(e, 0)
    V = CF.TAN_A * (g["r_ch"] ** 2 * g["l_ch"] + g["R_c"] ** 2 * g["L_cell"])
    assert abs(m.V.sum() / V - 1) < 1e-4


def test_emissions_15pct_SYNTHETIC():
    X = {"H2O": 0.10, "O2": 0.135, "NO": 9e-6, "CO": 4.5e-6, "CO2": 0.04}     # SYNTHETIC
    em = CP.emissions(X)
    o2d = 100 * 0.135 / 0.9
    assert abs(em["O2_dry_pct"] - o2d) < 1e-12
    assert abs(em["NOx_ppm15"] - 1e6 * 9e-6 / 0.9 * (20.9 - 15) / (20.9 - o2d)) < 1e-9


def test_phi_atoms_fresh_and_burnt():
    Y = CF.mix_Y(0.6, 0.0580163)
    assert abs(CP.phi_atoms(Y) - 0.6) < 2e-3                         # GRI-веса против таблицы MW генератора
    # сгоревшая бедная смесь phi 0,6: CO2 + 2 H2O на CH4, остаток O2
    nC = Y["CH4"] / 16.043
    Yb = dict(Y)
    Yb["CH4"] = 0.0
    Yb["CO2"] = Y["CO2"] + nC * 44.009
    Yb["H2O"] = 2 * nC * 18.015
    Yb["O2"] = Y["O2"] - 2 * nC * 31.998
    assert abs(CP.phi_atoms(Yb) - 0.6) < 2e-3


def test_acoustic_selfcheck():
    r = CA.selfcheck()
    assert r["all_ok"], r


def test_ftf_identification_SYNTHETIC():
    rng = np.random.default_rng(1)
    dt, n, tau = 1e-4, 20000, 1.2e-3                                  # SYNTHETIC: n - tau, n = 0,8
    u = rng.standard_normal(n)
    k = int(round(tau / dt))
    q = np.zeros(n)
    q[k:] = 0.8 * u[:-k]
    r = CA.identify_ftf(u, q, dt, n_taps=32, freqs=[100.0, 300.0])
    for f, F in zip(r["f"], r["F"]):
        assert abs(abs(F) - 0.8) < 0.02
        assert abs(np.angle(F * np.exp(1j * 2 * np.pi * f * tau))) < 0.05


def _part(tmp, shard, shards, n, fp="f" * 16, code="c" * 16):
    rows = [dict(pos=i, idx=i, why="SYNTHETIC", cases={}, status="ошибка") for i in range(shard, n, shards)]
    p = dict(schema=L1.SCHEMA, kv="KV-3", n=n, shard=shard, shards=shards, inputs_fingerprint=fp, code_hash=code,
             level="coarse", iters=CF.ITERS, generate_only=False, rows=rows, runtime_s=0.0)
    f = os.path.join(tmp, f"comb_l1_KV-3_n{n}_s{shard:03d}of{shards:03d}.json")
    json.dump(p, open(f, "w"))
    return f


def test_merge_completeness_SYNTHETIC(tmp_path):
    for k in range(4):
        _part(str(tmp_path), k, 4, 10)
    ok, rep, rows = M1.check_complete(M1.load_parts([str(tmp_path)]))
    assert ok and len(rows) == 10
    os.remove(os.path.join(tmp_path, "comb_l1_KV-3_n10_s002of004.json"))
    ok, rep, _ = M1.check_complete(M1.load_parts([str(tmp_path)]))
    assert not ok and rep["missing_shards"] == [2]
    _part(str(tmp_path), 2, 4, 10, fp="0" * 16)
    ok, rep, _ = M1.check_complete(M1.load_parts([str(tmp_path)]))
    assert not ok and any("inputs_fingerprint" in x for x in rep["problems"])


def test_jobs_files_load_offline():
    sys.path.insert(0, os.path.join(HERE, "..", "platform", "aws"))
    import runner
    for f in ("jobs_calib.json", "jobs_l1_probe.json", "jobs_l1.json", "jobs_l2.json", "jobs_l3.json"):
        p = os.path.join(HERE, f)
        if not os.path.exists(p):
            pytest.skip("пакеты ещё не собраны (make_jobs_l123.py)")
        jobs = runner.load_jobs(p)
        assert jobs and len({j.name for j in jobs}) == len(jobs)
        d = json.load(open(p, encoding="utf-8"))
        if f not in ("jobs_calib.json", "jobs_l1_probe.json"):     # эталон и проба - одна машина (README)
            assert 10 <= len(d["jobs"]) <= 50                         # правило прогонов: 10-50 частей
        assert d["plan_check"]["exit_code"] == 0


def test_jobs_calib_v3_probe3_file():
    """jobs_calib_v3_probe3.json (README камеры, «Проба 3»): раннер его читает, plan_check код 0, две машины по 210 мин,
    ядер на машине ≤ 64, задачи - те же, что собирает код (make_jobs_l123.pkg_calib_v3_probe3 по тем же сводкам), у
    каждого варианта разбора - свой вызов цепочки и тег; разбор и ворота - sandiaD_probe3_digest.py"""
    p = os.path.join(HERE, "jobs_calib_v3_probe3.json")
    if not os.path.exists(p):
        pytest.skip("jobs_calib_v3_probe3.json ещё не собран (make_jobs_l123.py --only calib_v3_probe3)")
    sys.path.insert(0, os.path.join(HERE, "..", "platform", "aws"))
    import runner
    import make_jobs_l123 as MJ
    import sandiaD_probe3_digest as D3
    jobs = runner.load_jobs(p)
    d = json.load(open(p, encoding="utf-8"))
    assert [j.name for j in jobs] == ["calib-sandiaD-v3-probe3-a", "calib-sandiaD-v3-probe3-b"]
    assert all(j.max_min == 210 for j in jobs) and d["defaults"]["instance_type"] == "c7a.16xlarge"
    assert d["plan_check"]["exit_code"] == 0 and d["plan_check"]["forecast_usd"] is not None
    assert "--assume-price" in d["plan_check"]["command"] and "--regions" in d["plan_check"]["command"]
    assert max(d["estimate"]["cores"]["per_machine"].values()) <= MJ.VCPU
    fresh = MJ.pkg_calib_v3_probe3()
    assert [j["command"] for j in d["jobs"]] == [j["command"] for j in fresh["jobs"]]
    assert d["estimate"]["cases"] == json.loads(json.dumps(fresh["estimate"]["cases"]))
    assert d["gates"]["collapse"] == D3.COLLAPSE and d["acceptance"] == D3.acceptance()
    for c in D3.CASES:
        cmd = d["jobs"][0 if c["machine"] == "A" else 1]["command"]
        assert sum(f"--tag {c['tag']} " in ln for ln in cmd.splitlines()) == 1, c["id"]
    b = d["jobs"][1]["command"]
    assert "--init cold --cold 5300 --np 44" in b and "--cold 1500" not in b and "--tag r6 " not in b     # R6 - в пробу 4
    assert "--coflow v2 --tag r5 --np 12" in b                            # R5 - на B, np 12, как P1
    r1 = next(c for c in d["estimate"]["cases"] if c["id"] == "R1")
    assert r1["iterations_needed"] == D3.IGNITION_CHECK["min_iters"] == 600 and r1["fits"]["planning"]
    assert r1["expected_verdict"] == "IGNITION_ONLY" == D3.CASE["R1"]["expect"]           # записано до прогона
    assert r1["iterations_window"]["expected"] < D3.FLAME["iters_est"]["low"] + D3.SURVIVE_MIN
    assert d["estimate"]["flame"] == D3.FLAME and all(c["fits"]["planning"] for c in d["estimate"]["cases"])
    assert d["estimate"]["ignition_check"] == D3.IGNITION_CHECK
    r11 = next(c for c in d["estimate"]["cases"] if c["id"] == "R11")                     # круг 4: H5 вместо R2
    assert r11["affordable_estimate"] == {"expected": False, "planning": False}
    assert "nOuterCorrectors 2" in r11["s_per_iter_basis"] and r11["contention"]["machine_cores"] == 51
    assert d["estimate"]["cores"]["per_machine"] == {"A": 51, "B": 62} and "R2" not in D3.CASE
    dq = d["estimate"]["dropped"][0]
    assert dq["id"] == "Q1+Q2+Q3" and dq["fits"] == {"expected": False, "planning": False}
    a = d["jobs"][0]["command"]
    assert "--mesh m3g --edc v2005 --tag r11 --rdt-damping 0.5 --n-outer 2 --np 12" in a and "--tag r2 " not in a
    assert "setup_N_h5" in a and "setup_N_combo" not in a
    assert "--turb kEpsilonPope" in a and "--hot-a 30 --write-a 10" in a and "--pilot bulk --tag r4 --np 12" in a
    assert d["defaults"]["container"] == MJ.IMG_PROBE3 and "@sha256:" in d["defaults"]["container"]
    assert all(j.container == MJ.IMG_PROBE3 for j in jobs)


# --------------------------------------------------------------------------- исправления проверки 04.12.2026 (FIXTURE)
def test_liner_minor_species_FIXTURE(inputs, tmp_path):
    """выход ячейки несёт H2O2, HO2, NO2, N2O, O...: у трубы - свои файлы полей (раньше KeyError 'H2O2' в rho_of)"""
    d, _ = inputs
    e = d["entries"][0]
    Y = dict(N2=0.72, O2=0.12, H2O=0.09, CO2=0.05, AR=0.0125, H2O2=2e-6, HO2=1e-6, NO2=3e-6, N2O=1e-6,
             O=1e-4, H=1e-6, CH2O=1e-7)                                                            # FIXTURE
    s = sum(Y.values())
    Y = {k: v / s for k, v in Y.items()}
    case = tmp_path / "l"
    desc = CF.build_liner_case(e, dict(T=1700.0, Y=Y, m_dot_can=0.4), str(case))                  # FIXTURE
    for sp in ("H2O2", "HO2", "NO2", "N2O", "O", "H", "CH2O", "Ydefault"):
        assert (case / "0" / sp).exists(), sp
    assert set(Y) <= set(desc["species_fields"]) and desc["species_fields"][:len(CF.MAJOR)] == CF.MAJOR
    assert CF.rho_of(1.5e6, 1700.0, Y) > 0
    assert CF.gri_mw() == CP.mol_weights()[0]                           # те же 52 вещества и массы, что у разбора
    with pytest.raises(KeyError):
        CF.species_fields(dict(x=dict(Y=dict(XYZ=1e-3))))                                          # FIXTURE
    with pytest.raises(KeyError):
        CF.rho_of(1e5, 300.0, dict(N2=0.9, XYZ=0.1))                                                # FIXTURE
    cd = open(case / "system" / "controlDict").read()                    # точки сетки - 15 знаков, поля - 9 (Allrun)
    assert f"writePrecision  {CF.MESH_WRITE_PRECISION};" in cd and "functions" not in cd
    al = open(case / "Allrun").read()
    assert f"writePrecision -set {CF.FIELD_WRITE_PRECISION}" in al and 'grep -q "Mesh OK."' in al


@pytest.mark.skipif(shutil.which("blockMesh") is None, reason="нет OpenFOAM")
def test_thin_cavity_and_film_mesh_FIXTURE(inputs, tmp_path):
    """нижний предел SLOT_MIN у полости TVC и слоя охлаждения трубы: сетка проходит checkMesh (раньше полость 54 мкм и
    слой 0,2 мкм - вытянутые ячейки и неплоский клин)"""
    d, _ = inputs
    e = json.loads(json.dumps(d["entries"][0]))
    e["concept"].update(scheme="TVC", a_aux=1e-6)                         # FIXTURE: полость почти без расхода
    g = CF.cell_geometry(e, 0)
    assert g["cav"]["h"] == CF.SLOT_MIN or g["R_c"] - g["cav"]["h"] <= g["r_ch"] * 1.01 + 1e-12
    h = e["loads"][0]["hot_init"]
    fake = dict(T=h["T_eq"], Y=h["Y"], m_dot_can=1e4)                     # FIXTURE: ядро так быстро, что слой < 1 мкм
    cases = [(tmp_path / "c", lambda c: CF.build_cell_case(e, 0, str(c), of="1912")),
             (tmp_path / "l", lambda c: CF.build_liner_case(d["entries"][0], fake, str(c), of="1912"))]
    for case, build in cases:
        desc = build(case)
        if desc["kind"] == "liner":
            assert desc["t_film"] >= CF.SLOT_MIN or desc["t_film"] == pytest.approx(
                0.3 * math.pi * (desc["r_hi"] ** 2 - desc["r_lo"] ** 2) / (2 * math.pi * desc["r_hi"])
                / (2 if desc["annular"] else 1))
        subprocess.run(["blockMesh"], cwd=case, capture_output=True, timeout=300)
        r = subprocess.run(["checkMesh"], cwd=case, capture_output=True, text=True, timeout=300)
        if "etc entry" in (r.stdout + r.stderr):
            pytest.skip("окружение OpenFOAM не подключено")
        assert "Mesh OK." in r.stdout, case.name


def test_is_medium_spread_over_shards():
    for n, S, ge in ((500, 25, 10), (500, 20, 10), (50, 10, 10)):
        per = [sum(L1.is_medium(i, S, ge) for i in L1.shard_indices(n, k, S)) for k in range(S)]
        assert sum(per) == sum(L1.is_medium(i, S, ge) for i in range(n))
        if n // S % ge == 0:
            assert per == [n // S // ge] * S                     # поровну: 500 / 25 / 10 - по 2 на часть
    assert sum(L1.is_medium(i, 25, 10) for i in range(500)) == 50
    assert L1.is_medium(0, 1, 10) and not any(L1.is_medium(i, 1, 10) for i in range(1, 6))   # проба: позиция 0
    assert not any(L1.is_medium(i, 25, 0) for i in range(500))


def test_machine_deadline_and_workers():
    t = 1.0e9                                                                                      # FIXTURE
    dl = L1.machine_deadline(100, now=t, uptime_s=600.0)
    assert dl == t - 600.0 + (100 - L1.UPLOAD_RESERVE_MIN - L1.DEADLINE_MARGIN_MIN) * 60.0
    assert L1.machine_deadline(0) is None
    assert L1.parse_workers("3") == 3 and L1.parse_workers("all") == (os.cpu_count() or 1)
    assert 1 <= L1.parse_workers("cores") <= (os.cpu_count() or 1)
    with pytest.raises(ValueError):
        L1.parse_workers("0")


def _fake_log_FIXTURE(nb):
    head = "/*  OpenFOAM FIXTURE */\nCreate time\n\n"
    its = "".join(f"Time = {k}\n\nDILUPBiCGStab:  Solving for Ux, Initial residual = 0.1, No Iterations 1\n"
                  f"ExecutionTime = {k} s  ClockTime = {k} s\n\n" for k in range(1, nb + 1))
    return head + its + "End\n"


def test_trim_log_FIXTURE():
    txt = _fake_log_FIXTURE(3000)
    out = L1.trim_log(txt)
    kept = [int(x.split()[2]) for x in out.splitlines() if x.startswith("Time = ")]
    assert kept[:5] == [1, 2, 3, 4, 5] and kept[-10:] == list(range(2991, 3001))
    assert 251 in kept and 2751 in kept and 252 not in kept
    assert len(kept) == len(set(range(5)) | set(range(0, 3000, 250)) | set(range(2990, 3000)))
    assert out.startswith("/*  OpenFOAM FIXTURE */") and out.rstrip().endswith("End") and "журнал урезан" in out
    assert len(out) < len(txt) / 50
    short = _fake_log_FIXTURE(12)
    assert L1.trim_log(short) == short


def test_merge_unfinished_shard_FIXTURE(tmp_path):
    for k in range(4):
        _part(str(tmp_path), k, 4, 10, fp="f" * 16)
    f = os.path.join(tmp_path, "comb_l1_KV-3_n10_s001of004.json")
    p = json.load(open(f))
    p.update(finished=False, cases_done=3, cases_expected=10, note="остановлено сигналом 15")      # FIXTURE
    json.dump(p, open(f, "w"))
    ok, rep, rows = M1.check_complete(M1.load_parts([str(tmp_path)]))
    assert not ok and rep["unfinished_shards"] == [1] and len(rows) == 10
    assert any("не дошла до конца" in x and "3 из 10" in x for x in rep["problems"])


def test_simulate_shard_pool_FIXTURE():
    import make_jobs_l123 as MJ
    rows = [dict(pos=i, cells=[4000 + 100 * i, 3000, 2000], liner=3500, medium=12000) for i in range(0, 40, 4)]  # FIXTURE
    cs = lambda c: float(c)                                                                         # FIXTURE: 1 с на ячейку
    cpu = sum(sum(r["cells"]) + r["liner"] + (r["medium"] if L1.is_medium(r["pos"], 4, 10) else 0) for r in rows)
    assert MJ.simulate_shard(rows, 4, 10, cs, 1) == cpu                                       # один процесс - сумма
    crit = max(max(r["cells"][0] + r["liner"], r["medium"] if L1.is_medium(r["pos"], 4, 10) else 0) for r in rows)
    assert MJ.simulate_shard(rows, 4, 10, cs, 64) == crit                                     # процессов хватает всем
    t2 = MJ.simulate_shard(rows, 4, 10, cs, 2)
    assert cpu / 2 <= t2 <= cpu and t2 >= crit


def test_merge_targets_none_ppm_FIXTURE():
    """выход - воздух (O2 сухой > 20 %): comb_post даёт ppm = None, цель - «нет значения», а не падение слияния"""
    assert M1._num_max(1.0, None) is None and M1._num_max(2.0, 3.0) == 3.0                      # FIXTURE
    em = CP.emissions({"O2": 0.2095, "N2": 0.78, "H2O": 0.0, "NO": 1e-7})                       # FIXTURE: воздух
    assert em["NOx_ppm15"] is None and M1._num_max(em["NOx_ppm15"], 5.0) is None


# --------------------------------------------------------------------------- ворота L1: вердикт Sandia D v2 (FIXTURE)
def _verdict_FIXTURE(G, tmp, name, variant=None, case_verdict="проходит", undecided=False, drop=(), mandatory_verdict=None,
                     **over):
    """выдуманный файл вердикта sandiaD_check.py пакета v2 (все значения FIXTURE, кроме сумм и имён кейсов плана этой
    копии): все 25 кейсов плана «есть результаты», вердикт «не проходит», кроме кейса name (case_verdict); drop - кейсы
    плана, которых в файле нет; mandatory_verdict - вердикт обоих обязательных кейсов (кроме name)"""
    import sandiaD_check as S
    exp = G.expected()
    plan_cases = json.load(open(os.path.join(G.REPO, G.PLAN_REL), encoding="utf-8"))["plan"]["cases"]
    cs = dict(applies=True, items={"NO": dict(decided="FIXTURE: различим")})
    cases = {}
    for pc in plan_cases:
        n = pc["case"]
        if n in drop:
            continue
        v = "не проходит"                                                                           # FIXTURE
        if n == name:
            v = case_verdict
        elif n in exp["mandatory"] and mandatory_verdict is not None:
            v = mandatory_verdict
        c = dict(status="есть результаты", verdict=v, worst_exceedance=0.5, chemistry_sensitivity=cs)  # FIXTURE
        if n == name and undecided:
            c["chemistry_sensitivity"] = dict(applies=True, items={"NO": dict(decided=S.UNDECIDED)})
        cases[f"FIXTURE/calib-sandiaD-v2-p00/{n}"] = c
    pk = S.package_verdict(cases)
    if pk["L1_allowed"]:
        pk["variant_for_L1"] = dict(variant or dict(C1=1.44, mesh="m1", chem="tdac", comb="EDC", init="cold"))
    pk["plan"] = S.package_summary(cases, plan_cases)["plan"]
    doc = dict(schema="sandiaD_check/2", status="сверено", run_dirs=["FIXTURE"], generated_utc="FIXTURE",
               plan=dict(file=exp["plan_file"], sha256=exp["plan_sha256"], cases=exp["plan_cases"],
                         mandatory=exp["mandatory"]),
               criteria=dict(sha256_core_stations_pass_if_then=exp["criteria_core_sha256"], before_run=True),
               code=dict(path=exp["checker"], sha256=exp["checker_sha256"]), cases=cases, package=pk)
    for k, v in over.items():
        doc[k] = v
    d = tmp / name
    d.mkdir(parents=True, exist_ok=True)
    (d / "sandiaD_check_results.json").write_text(json.dumps(doc, ensure_ascii=False), encoding="utf-8")
    return str(d / "sandiaD_check_results.json")


def test_l1_gate_codes_FIXTURE(tmp_path, monkeypatch):
    import l1_gate as G
    monkeypatch.setattr(G, "VERDICT_GLOB", str(tmp_path / "*" / "sandiaD_check_results.json"))
    assert G.evaluate()["code"] == G.NO_VERDICT                                 # вердикта v2 нет - L1 не запускать
    # итог v1 (без плана v2) при поиске не в счёт, явным --verdict - не годен
    fdab = os.path.join(HERE, "calib_aws", "20261203T221510Z-fdab", "sandiaD_check_results.json")
    if os.path.exists(fdab):
        assert G.evaluate([fdab])["code"] == G.INVALID
    ok = _verdict_FIXTURE(G, tmp_path, "SandiaD_C1_1.44_m1_tdac_EDC")
    r = G.evaluate()
    assert r["code"] == G.OK and r["L1_changes_needed"] == [] and len(r["verdicts"]) == 1 and not r["warnings"]
    assert r["verdicts"][0]["plan_recount"]["complete"] is True
    assert G.main(["--verdict", ok, "--out", str(tmp_path / "g.json")]) == 0
    assert json.load(open(tmp_path / "g.json", encoding="utf-8"))["code"] == 0
    # тот же кейс, но вариант tight / C1 1,6 - шаблон L1 (comb_cfd.py) другой: код 62, правка не здесь
    tight = _verdict_FIXTURE(G, tmp_path, "SandiaD_C1_1.6_m2_tight_EDC",
                             variant=dict(C1=1.6, mesh="m2", chem="tight", comb="EDC", init="fdab"))
    r = G.evaluate([tight])
    assert r["code"] == G.TEMPLATE and any(x.startswith("C1:") for x in r["L1_changes_needed"])
    assert any(x.startswith("химия:") for x in r["L1_changes_needed"])
    assert G.evaluate()["code"] == G.CONFLICT                                   # два годных файла - разные кейсы
    no = _verdict_FIXTURE(G, tmp_path / "n", "SandiaD_C1_1.52_m1_tdac_PaSR", case_verdict="не проходит")
    assert G.evaluate([no])["code"] == G.NOT_ALLOWED
    isat = _verdict_FIXTURE(G, tmp_path / "i", "SandiaD_C1_1.44_m2_tdac_EDC", undecided=True)
    r = G.evaluate([isat])
    assert r["code"] == G.NOT_ALLOWED and "не определён" in r["reason"]        # проходит, но пункт в допуске ISAT


def test_l1_gate_search_ignores_v1_and_mixed_FIXTURE(tmp_path, monkeypatch):
    """при поиске: итог без плана v2 (как fdab) не в счёт - код 60 и путь в ignored; годный и негодный файл вместе - 63"""
    import l1_gate as G
    monkeypatch.setattr(G, "VERDICT_GLOB", str(tmp_path / "*" / "sandiaD_check_results.json"))
    v1 = _verdict_FIXTURE(G, tmp_path, "v1_FIXTURE")
    doc = json.load(open(v1, encoding="utf-8"))
    doc.pop("plan")                                                     # FIXTURE: итог v1 - без плана v2
    doc["package"] = dict(verdict="L1 не разрешён", L1_allowed=False)
    open(v1, "w", encoding="utf-8").write(json.dumps(doc, ensure_ascii=False))
    r = G.evaluate()
    assert r["code"] == G.NO_VERDICT and [x["file"] for x in r["ignored"]] == [G.rel(v1)] and not r["verdicts"]
    _verdict_FIXTURE(G, tmp_path, "SandiaD_C1_1.44_m1_tdac_EDC")
    assert G.evaluate()["code"] == G.OK                                 # годный v2 рядом с v1 - решает v2
    bad = _verdict_FIXTURE(G, tmp_path, "SandiaD_C1_1.44_m2_tdac_EDC", code=dict(sha256="0" * 64))  # FIXTURE: чужой код
    r = G.evaluate()
    assert r["code"] == G.INVALID and G.rel(bad) in r["reason"]         # негодный не прячется за годным


def test_l1_gate_incomplete_plan_FIXTURE(tmp_path, monkeypatch):
    """решение владельца 04.12.2026 - весь план: вердикт неполного плана L1 не разрешает (код 65), даже «L1 разрешён»"""
    import l1_gate as G
    monkeypatch.setattr(G, "VERDICT_GLOB", str(tmp_path / "*" / "sandiaD_check_results.json"))
    mand = G.expected()["mandatory"]
    assert len(mand) == 2
    part = _verdict_FIXTURE(G, tmp_path / "a", "SandiaD_C1_1.44_m1_tdac_EDC", drop=tuple(mand))  # дошла одна машина
    doc = json.load(open(part, encoding="utf-8"))
    assert doc["package"]["L1_allowed"] is True and doc["package"]["plan"]["complete"] is False
    r = G.evaluate([part])
    assert r["code"] == G.INCOMPLETE and all(m in r["reason"] for m in mand)
    assert r["verdicts"][0]["plan_recount"]["with_results"] == 23 and not r["verdicts"][0]["problems"]
    # все кейсы с результатами, но у обязательного нет вердикта «проходит» / «не проходит»
    undef = _verdict_FIXTURE(G, tmp_path / "b", "SandiaD_C1_1.44_m1_tdac_EDC", mandatory_verdict="не определён")
    r = G.evaluate([undef])
    assert r["code"] == G.INCOMPLETE and r["verdicts"][0]["plan_recount"]["mandatory_without_verdict"] == mand
    # «не разрешён» по неполному плану - тоже 65 (досчитать), а не 61 (разбор моделей)
    no = _verdict_FIXTURE(G, tmp_path / "c", "SandiaD_C1_1.52_m1_tdac_PaSR", case_verdict="не проходит", drop=(mand[0],))
    assert G.evaluate([no])["code"] == G.INCOMPLETE
    # полный план рядом с неполным: решает полный, неполный - в предупреждениях
    full = _verdict_FIXTURE(G, tmp_path / "d", "SandiaD_C1_1.44_m1_tdac_EDC")
    r = G.evaluate([part, full])
    assert r["code"] == G.OK and len(r["warnings"]) == 1 and G.rel(part) in r["warnings"][0]
    # записанная полнота не сходится с пересчётом по кейсам (второй способ) - файл не годен
    doc["package"]["plan"]["complete"] = True                                                    # FIXTURE: подлог
    open(part, "w", encoding="utf-8").write(json.dumps(doc, ensure_ascii=False))
    r = G.evaluate([part])
    assert r["code"] == G.INVALID and any("полнота плана" in p for p in r["verdicts"][0]["problems"])
    doc["package"].pop("plan")                                                                   # FIXTURE: без --plan
    open(part, "w", encoding="utf-8").write(json.dumps(doc, ensure_ascii=False))
    assert G.evaluate([part])["code"] == G.INVALID


def test_l1_gate_invalid_FIXTURE(tmp_path):
    import l1_gate as G
    exp = G.expected()
    bad = {"plan": dict(file=exp["plan_file"], sha256="0" * 64),                        # FIXTURE: другая версия плана
           "criteria": dict(sha256_core_stations_pass_if_then="0" * 64, before_run=True),  # FIXTURE: другие критерии
           "code": dict(sha256="0" * 64),                                                  # FIXTURE: другой код сверки
           "status": "нет данных", "schema": "sandiaD_check/1"}                            # FIXTURE
    for k, v in bad.items():
        f = _verdict_FIXTURE(G, tmp_path / k, "SandiaD_C1_1.44_m1_tdac_EDC", **{k: v})
        r = G.evaluate([f])
        assert r["code"] == G.INVALID and r["verdicts"][0]["problems"], k
    # критерии те же, но не записаны до прогона
    f = _verdict_FIXTURE(G, tmp_path / "br", "SandiaD_C1_1.44_m1_tdac_EDC", criteria=dict(
        sha256_core_stations_pass_if_then=exp["criteria_core_sha256"], before_run=False))          # FIXTURE
    r = G.evaluate([f])
    assert r["code"] == G.INVALID and r["verdicts"][0]["problems"] == ["criteria.before_run не true"]
    # другая версия файла плана: причина различает «тот же план, другие байты» и «другой план»
    same = _verdict_FIXTURE(G, tmp_path / "ps", "SandiaD_C1_1.44_m1_tdac_EDC", plan=dict(
        file=exp["plan_file"], sha256="0" * 64, cases=exp["plan_cases"], mandatory=exp["mandatory"]))   # FIXTURE
    p = G.evaluate([same])["verdicts"][0]["problems"]
    assert len(p) == 1 and "пересобран после прогона v2" in p[0] and "изменился план" not in p[0]
    other = _verdict_FIXTURE(G, tmp_path / "po", "SandiaD_C1_1.44_m1_tdac_EDC", plan=dict(
        file=exp["plan_file"], sha256="0" * 64, cases=exp["plan_cases"] - 1, mandatory=exp["mandatory"][:1]))  # FIXTURE
    p = G.evaluate([other])["verdicts"][0]["problems"]
    assert len(p) == 1 and "изменился план" in p[0]
    # записанный вердикт не сходится с пересчётом по кейсам (второй способ): «разрешён» при провале кейса
    f = _verdict_FIXTURE(G, tmp_path / "t", "SandiaD_C1_1.44_m1_tdac_EDC", case_verdict="не проходит")
    doc = json.load(open(f, encoding="utf-8"))
    doc["package"].update(verdict="L1 разрешён", L1_allowed=True, case_for_L1=next(iter(doc["cases"])),
                          variant_for_L1=dict(C1=1.44, chem="tdac", comb="EDC"))                # FIXTURE
    open(f, "w", encoding="utf-8").write(json.dumps(doc, ensure_ascii=False))
    r = G.evaluate([f])
    assert r["code"] == G.INVALID and any("пересчёт" in p for p in r["verdicts"][0]["problems"])
    assert G.evaluate([str(tmp_path / "нет.json")])["code"] == G.INVALID


def test_calib_v2_rebuild_refused_after_verdict_FIXTURE(tmp_path, monkeypatch):
    """jobs_calib_v2.json с посчитанным по нему вердиктом не пересобирается (иначе ворота L1 - код 63)"""
    import l1_gate as G
    import make_jobs_l123 as MJ
    monkeypatch.setattr(G, "VERDICT_GLOB", str(tmp_path / "*" / "sandiaD_check_results.json"))
    assert MJ.calib_v2_bound_verdicts() == []
    f = _verdict_FIXTURE(G, tmp_path, "SandiaD_C1_1.44_m1_tdac_EDC")
    assert MJ.calib_v2_bound_verdicts() == [G.rel(f)]
    for argv in (["--only", "calib_v2"], []):                       # и явно, и по умолчанию (--only - все пакеты)
        with pytest.raises(SystemExit) as ex:
            MJ.main(argv)
        assert ex.value.code == 2
    _verdict_FIXTURE(G, tmp_path, "SandiaD_C1_1.44_m1_tdac_EDC", plan=dict(file=G.PLAN_REL, sha256="0" * 64))  # FIXTURE
    assert MJ.calib_v2_bound_verdicts() == []                       # вердикт по другой версии файла - не держит


# закреплённые файлы пакетов L1 - явным списком (не через make_jobs_l123.L1_PINNED_CODE): код кейса, ворота, сверка, вход
L1_PINNED_EXPECTED = {"routes/gtu/combustor/" + f for f in (
    "comb_l1.py", "comb_cfd.py", "comb_post.py", "cfd/foam/reactionsGRI", "cfd/foam/thermo.compressibleGasGRI",
    "cfd/foam/radiationProperties", "l1_gate.py", "sandiaD_check.py", "sandiaD_check3.py", "cfd/sandiaD_inlet.py",
    "cfd/sandiaD_mesh.py", "l1_inputs_KV-3_from_parts.json")}


def test_l1_code_check_line_rejects_changed_file(tmp_path):
    """первая строка container_setup пакетов L1: на копиях закреплённых файлов - код 0; изменён байт любого из них -
    отказ (не 0) до apt; набор закреплённых файлов - явный список"""
    if shutil.which("sha256sum") is None:
        pytest.skip("нет sha256sum")
    repo = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
    for f in ("jobs_l1_probe.json", "jobs_l1.json"):
        p = os.path.join(HERE, f)
        if not os.path.exists(p):
            pytest.skip(f"{f} не собран (make_jobs_l123.py)")
        j = json.load(open(p, encoding="utf-8"))
        files = j["input"]["code_sha256"]
        assert set(files) == L1_PINNED_EXPECTED, f
        line = j["defaults"]["container_setup"][0]
        root = tmp_path / f
        for rp in files:
            (root / rp).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(os.path.join(repo, rp), root / rp)

        def run():
            return subprocess.run(["bash", "-e", "-c", line], cwd=root, capture_output=True, text=True, timeout=120)
        r = run()
        assert r.returncode == 0, r.stdout + r.stderr
        for rp in files:
            b = bytearray((root / rp).read_bytes())
            b[len(b) // 2] ^= 0x01
            (root / rp).write_bytes(bytes(b))
            r = run()
            assert r.returncode != 0 and "отказ" in r.stdout, f"{f}: подмена {rp} не поймана"
            shutil.copyfile(os.path.join(repo, rp), root / rp)
        (root / sorted(files)[0]).unlink()                          # файла нет - тоже отказ
        assert run().returncode != 0


def test_l1_gate_plan_cases_and_jobs_lines(tmp_path):
    """шаблон L1 против 25 кейсов плана v2; строки ворот и сверки сумм в файлах задач исполняются в этой копии"""
    import l1_gate as G
    pc = G.plan_case_changes()
    assert len(pc["cases"]) == 25 and pc["need_changes"] == 25 - len(pc["ready_as_configured"])
    for r in pc["cases"]:                                       # готовы без правки - ровно варианты шаблона comb_cfd.py
        same = (r["C1"] == pc["template"]["C1"] and r["comb"] == pc["template"]["comb"]
                and r["chem"] == pc["template"]["chem"])
        assert same == (not r["L1_changes_needed"]), r["case"]
    for f in ("jobs_l1_probe.json", "jobs_l1.json"):
        p = os.path.join(HERE, f)
        if not os.path.exists(p):
            pytest.skip(f"{f} не собран (make_jobs_l123.py)")
        j = json.load(open(p, encoding="utf-8"))
        assert j["gates"]["template"]["by_case"] == {r["case"]: r["L1_changes_needed"] for r in pc["cases"]}
        if shutil.which("sha256sum") is None:
            continue
        repo = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
        chk = subprocess.run(["bash", "-e", "-c", j["defaults"]["container_setup"][0]], cwd=repo, capture_output=True,
                             text=True, timeout=120)
        assert chk.returncode == 0, chk.stdout + chk.stderr           # суммы кода и входа = файлы копии
        gl = j["jobs"][0]["command"].split("\n")[1]
        out = tmp_path / f
        out.mkdir()
        g = subprocess.run(["bash", "-c", gl], cwd=repo, capture_output=True, text=True, timeout=300,
                           env=dict(os.environ, GTU_OUT=str(out)))
        res = json.load(open(out / "_l1_gate.json", encoding="utf-8"))
        assert g.returncode == res["code"] and g.returncode in G.CODES
