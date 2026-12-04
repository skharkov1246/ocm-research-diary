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
