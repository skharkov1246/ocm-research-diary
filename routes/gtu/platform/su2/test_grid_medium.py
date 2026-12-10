"""Тесты сеточной сходимости coarse -> medium на победителе SU2 v3 (grid_medium.py, make_jobs_su2_medium.py) без AWS и без SU2:
сборка файла задач (пины sha256 по цепочке импорта, сторож и срок не меньше оценки, смета), сетка coarse — та же, что в переборе
7edd, подмена уровня для factorial_su2.cmd_one, критерий и вердикт merge на придуманных числах (FIXTURE), сверка coarse-повтора с
7edd. Числа точек в тестах придуманы (FIXTURE); вердикт, план, журнал раннера и сводка 7edd — настоящие файлы ветки."""
import argparse
import ast
import copy
import hashlib
import json
import math
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

import grid_medium as GM  # noqa: E402
import make_jobs_su2_medium as MJM  # noqa: E402

FS, MJ3 = MJM.FS, MJM.MJ3
GTU = os.path.join(MJM.REPO, "routes", "gtu")


def _sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


@pytest.fixture(scope="module")
def doc(tmp_path_factory):
    out = tmp_path_factory.mktemp("med") / "jobs.json"
    jobs = os.path.join(HERE, "jobs_su2_v3_medium.json")
    before = _sha(jobs) if os.path.isfile(jobs) else None
    assert MJM.main(["--no-plan", "--out", str(out)]) == 0
    assert (_sha(jobs) if os.path.isfile(jobs) else None) == before          # файл ветки не тронут
    return json.load(open(out, encoding="utf-8"))


# ----------------------------------------------------------------------------------------------- сборка
def test_build_jobs_and_defaults(doc):
    src = json.load(open(os.path.join(HERE, "jobs_aws_su2_kv3_v3.json"), encoding="utf-8"))["defaults"]
    d = doc["defaults"]
    assert d["instance_type"] == "c7a.16xlarge" and d["fallback_types"] == []
    assert d["container_setup"][1:] == src["container_setup"]
    assert {j["name"] for j in doc["jobs"]} == {"su2-med-kv3", "su2-med-c130"}
    sha = doc["input"]["setup_sha256"]
    assert sha == _sha(os.path.join(MJM.REPO, MJM.SETUP_REL))
    for j in doc["jobs"]:
        p = next(x for x in doc["packs"] if x["job"] == j["name"])
        c = j["command"]
        assert f"{MJM.REL}/grid_medium.py pack --wheel {p['wheel']} --runs medium:53,coarse:8" in c
        assert f"--setup-sha {sha}" in c and "--pfrac 0.75" in c and "--su2-src /opt/SU2-src" in c
        assert f"--time-limit {p['time_limit_s']} " in c and f"--job-max-min {j['max_min']} " in c
        assert j["max_min"] == p["max_min"]
        a = GM.build_parser().parse_args(c.split("grid_medium.py ", 1)[1].split(" > ")[0].replace('"', "").split())
        assert a.cmd == "pack" and GM.parse_runs(a.runs) == [("medium", 53), ("coarse", 8)]
    s = doc["setup"]
    assert s["combo"] == "c06" and s["iter_cap"] == 15000 and s["pfrac"] == 0.75 and s["strategy_equals_7edd"]
    assert s["launches_max"] == 17 and s["steps"][-1] == "base"
    assert s["levels"] == json.load(open(MJM.PLAN_V3, encoding="utf-8"))["combos"]["c06"]["levels"]
    assert [x.split()[:3] for x in doc["merge"]["commands"]] == [["python3", f"{MJM.REL}/grid_medium.py", "merge"],
                                                                  ["python3", f"{MJM.REL}/grid_medium.py", "report"]]


def test_pins_are_current_files(doc):
    files = doc["input"]["code_sha256"]
    assert set(files) == set(MJM.CODE + MJM.DATA)
    for f, h in files.items():
        assert h == _sha(os.path.join(MJM.REPO, f)), f
    chk = doc["defaults"]["container_setup"][0]
    assert chk.startswith("printf ") and "| sha256sum --check --strict --quiet - ||" in chk
    for f, h in files.items():
        assert f"{h} {f}" in chk
    assert "exit 1" in chk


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
    """каждый модуль ветки, который задача исполняет: grid_medium.py и подпроцессы (grid_medium.py mesh/one, factorial_su2.py rc —
    шаг стратегии, run_case.py, impeller.py, если сетки нет), всё, что они импортируют из su2, geom, routes/gtu и frame3
    (bl_build импортирует frame3_geom динамически — по имени в тексте), шаблон, сборка SU2 и входы колёс — в пинах"""
    import bl_build as B  # noqa: E402  (GEOM в sys.path — через grid_medium.mesh_params)
    import run_case as RC  # noqa: E402
    GM.mesh_params("coarse")
    dirs = [HERE, os.path.join(GTU, "platform", "geom"), GTU, os.path.join(GTU, "frame3")]
    todo = [GM.__file__, FS.__file__, RC.__file__, B.__file__, os.path.join(GTU, "platform", "geom", "impeller.py")]
    seen = set()
    while todo:
        f = os.path.normpath(os.path.abspath(todo.pop()))
        if f in seen:
            continue
        seen.add(f)
        mods = _imports(f)
        if os.path.basename(f) == "bl_build.py":
            assert "frame3_geom" in open(f, encoding="utf-8").read()
            mods.add("frame3_geom")
        for m in mods:
            for d in [os.path.dirname(f)] + dirs:
                c = os.path.join(d, m + ".py")
                if os.path.isfile(c):
                    todo.append(c)
                    break
    pinned = {os.path.normpath(os.path.join(MJM.REPO, f)) for f in MJM.CODE + MJM.DATA}
    chain = {os.path.relpath(f, MJM.REPO) for f in seen}
    rel_pinned = {os.path.relpath(f, MJM.REPO) for f in pinned}
    assert chain <= rel_pinned, sorted(chain - rel_pinned)
    for need in ("routes/gtu/gtu_explore.py", "routes/gtu/frame3/frame3_geom.py", f"{MJM.REL}/criteria_v3.py",
                 f"{MJM.REL}/sweep_ramp.py", "routes/gtu/platform/geom/bl_inflate.py"):
        assert need in chain, need
    assert os.path.normpath(RC.TEMPLATE) in pinned
    for f in (f"{MJM.REL}/install_su2.sh", MJM.SETUP_REL, "routes/gtu/gtu_explore_results.json",
              "routes/gtu/frame3/frame3_point_results.json"):
        assert f in rel_pinned


def test_watchdog_and_limits_cover_estimate(doc):
    vd = MJM.verdict()
    cap, csz = vd["l3_setup"]["iter_cap"], vd["time_model"]["C_sizing_us"]
    for p in doc["packs"]:
        assert p["procs"] == 61 <= MJ3.MAX_PROCS and p["max_min"] <= 720
        for r in p["runs"]:
            # второй способ: потолок 15 000 итераций x C_sizing 18 мкс (/0,8 при np > 8) x узлы / np
            eff = 0.8 if r["np"] > 8 else 1.0
            t_cap = cap * csz / eff * 1e-6 * r["nodes"] / r["np"]
            assert p["time_limit_s"] >= t_cap and p["time_limit_s"] >= r["run_min_at_cap"] * 60
            assert r["run_min_expected"][0] <= r["run_min_expected"][1] <= r["run_min_at_cap"] <= r["run_min_sizing"]
            assert r["nodes"] == MJM.NODES[(p["wheel"], r["level"])]
            # нижняя оценка — тоже с EFF (ревью 04.12, п. 6): не меньше итераций c06 coarse x C_lo / EFF без запусков
            c_lo = vd["time_model"]["C_us_winner"][0]
            it_c = MJM.coarse_iters(vd)[p["wheel"]]
            assert r["C_us_expected"][0] == pytest.approx(c_lo / eff, abs=0.01)
            assert r["run_min_expected"][0] * 60 >= it_c * c_lo / eff * 1e-6 * r["nodes"] / r["np"] - 3
            # запуски medium в сроке — x LAUNCH_K_MEDIUM к модели (ревью 04.12, п. 4): срок минус итерации и 5 мин покрывает их
            launch_s = MJ3.LAUNCH_S[0] + MJ3.LAUNCH_S[1] * r["nodes"]
            k = MJM.LAUNCH_K_MEDIUM if r["level"] == "medium" else 1.0
            assert MJM.LAUNCH_K_MEDIUM >= 3 and r["launch_k_sizing"] == k
            assert r["run_min_sizing"] * 60 - t_cap - 300 >= k * doc["setup"]["launches_max"] * launch_s - 6
        need = (MJ3.BOOT_MIN + MJ3.SETUP_MIN + p["mesh_min_sizing"] + p["time_limit_s"] / 60 + MJM.AGGR_MIN + MJ3.FINISH_MIN
                + MJ3.RUNNER_RESERVE_MIN)
        assert p["max_min"] >= need
        assert p["max_min"] >= p["machine_min_sizing"] >= p["machine_min_at_cap"] >= p["machine_min_expected"][1]
        assert p["mesh_min_sizing"] >= 3 * max(MJM.MESH_S[(p["wheel"], lv)] for lv in ("coarse", "medium")) / 60 - 1e-9
        assert p["mem_gb_su2"] < 0.8 * 128
    # 7edd: coarse c06 r1 — 6543,9 с (KV-3) и 1744,5 с (core130) на 8 процессах — внутри ожидаемого машинного времени
    for w, s in (("kv3_stage1", 6543.9), ("core130", 1744.5)):
        p = next(x for x in doc["packs"] if x["wheel"] == w)
        r = next(x for x in p["runs"] if x["level"] == "coarse")
        assert r["run_min_expected"][0] * 60 * 0.85 <= s <= r["run_min_at_cap"] * 60


def test_estimate_ledger_and_bounds(doc):
    e = doc["estimate"]
    lg = MJ3.ledger_stats(since=MJM.LEDGER_WINDOW[0], until=MJM.LEDGER_WINDOW[1])
    assert e["usd_expected"]["spot_price_usd_h"] == lg["eu-north-1"]["spot_usd_h"]["median"]
    assert e["launch"]["flags"] == "--regions eu-north-1 --retries 3"
    lo, hi = e["usd_expected"]["total"]
    assert 0 < lo <= hi <= e["usd_expected"]["with_spot_losses"] <= e["upper_bound_usd"]
    assert hi <= e["usd_expected"]["at_cap"] <= e["upper_bound_usd"]
    assert e["upper_bound_usd_all_retries"] == pytest.approx(4 * e["upper_bound_usd"], abs=0.25)
    assert e["machine_hours"]["expected"][1] <= e["machine_hours"]["with_spot_losses"]


# ----------------------------------------------------------------------------------------------- сетка и уровень
def _cell(h1, g, y):
    """шаг слоя по нормали на расстоянии y от стенки (геометрическая стопка): h1 + (g − 1) y"""
    return h1 + (g - 1.0) * y


def test_mesh_params_and_ratio():
    c, m = GM.mesh_params("coarse"), GM.mesh_params("medium")
    b = FS.MESH_LEVELS["bl"]["build"]
    assert (c["h1"], c["growth"], c["layers"]) == (b["h1"], b["growth"], b["layers"])
    assert m["h0_b2"] < c["h0_b2"] and m["hb_b2"] < c["hb_b2"]
    # слой medium — систематическое сгущение слоя coarse (ревью 04.12, п. 1): та же толщина, шаг по нормали меньше в одно
    # и то же число раз у стенки, в середине и на границе слоя, и это число близко к сгущению тетраэдров (5/3 и 12/7)
    assert m["layers"] == 24 and m["h1"] == pytest.approx(6.0349e-6, rel=1e-4) and m["growth"] == pytest.approx(1.12070, rel=1e-5)
    assert m["thickness_m"] == pytest.approx(c["thickness_m"], rel=1e-12)
    ratios = [_cell(c["h1"], c["growth"], y) / _cell(m["h1"], m["growth"], y) for y in (0.0, 1e-4, 3e-4, c["thickness_m"])]
    assert max(ratios) - min(ratios) < 1e-9 and ratios[0] == pytest.approx(m["r_layer"])
    rt = GM.tet_size_ratio("medium")
    assert rt["h0"] == pytest.approx(5 / 3) and rt["hb"] == pytest.approx(12 / 7)
    assert abs(math.log(m["r_layer"] / rt["mean"])) < 0.025
    for w in MJM.WHEEL_ORDER:
        r = (MJM.NODES[(w, "medium")] / MJM.NODES[(w, "coarse")]) ** (1 / 3)
        assert r >= GM.GRID_RULE["r_min"]
    with pytest.raises(SystemExit):
        GM.mesh_params("fine")


def test_refine_layer_rule():
    for h1, g, n, rt in ((10e-6, 1.2, 15, 1.69), (10e-6, 1.2, 15, 2.0), (5e-6, 1.15, 10, 1.5)):
        x = GM.refine_layer(h1, g, n, rt)
        t_c, t_m = h1 * (g ** n - 1) / (g - 1), x["h1"] * (x["growth"] ** x["layers"] - 1) / (x["growth"] - 1)
        assert t_m == pytest.approx(t_c, rel=1e-12) and x["layers"] > n
        assert x["r_layer"] == pytest.approx((g - 1) / (x["growth"] - 1)) == pytest.approx(h1 / x["h1"])
        # целое число слоёв выбрано лучшим: соседние дают r дальше от цели
        for k in (x["layers"] - 1, x["layers"] + 1):
            rk = (g - 1) / (g ** (n / k) - 1)
            assert abs(math.log(rk / rt)) >= abs(math.log(x["r_layer"] / rt))
    with pytest.raises(SystemExit):
        GM.refine_layer(10e-6, 1.0, 15, 1.5)


def test_bl_argv_coarse_equals_factorial_mesh(monkeypatch, tmp_path):
    """сетка coarse grid_medium — те же аргументы bl_build, что у factorial_su2.cmd_mesh (сетка bl перебора 7edd)"""
    GM.mesh_params("coarse")
    import bl_build as B  # noqa: E402
    got = []
    monkeypatch.setattr(B, "main", lambda argv: got.append(list(argv)) or 1)
    for w in FS.WHEELS:
        got.clear()
        assert FS.cmd_mesh(argparse.Namespace(wheel=w, mesh="bl", out=str(tmp_path))) == 1
        assert got == [GM.bl_argv(w, "coarse", str(tmp_path))]
        med = GM.bl_argv(w, "medium", str(tmp_path))
        m = GM.mesh_params("medium")
        assert med[med.index("--level") + 1] == "medium" and med[med.index("--layers") + 1] == "24"
        assert float(med[med.index("--h1") + 1]) == m["h1"] and float(med[med.index("--growth") + 1]) == m["growth"]


def test_level_patch_relevels_and_restores(monkeypatch):
    import run_case as RC  # noqa: E402
    import sweep_ramp as SW  # noqa: E402
    seen = []
    monkeypatch.setattr(SW, "main", lambda argv=None: seen.append(list(argv)) or 0)
    orig_paths, orig_main = RC.mesh_paths, SW.main
    with GM.level_patch("medium"):
        su2, js = RC.mesh_paths("core130", "coarse", "/x")
        assert su2 == "/x/passage_core130_medium.su2" and js == "/x/impeller_core130_medium.json"
        assert SW.main(["run", "--level", "coarse", "--np", "53"]) == 0
    assert seen == [["run", "--level", "medium", "--np", "53"]]
    assert RC.mesh_paths is orig_paths and SW.main is orig_main
    # factorial_su2.cmd_one зовёт именно RC.mesh_paths и SW.main модулей (подмена работает) и шаг — с ctx['level']
    src = open(FS.__file__, encoding="utf-8").read()
    i = src.index("def cmd_one(")
    body = src[i:src.index("\ndef ", i + 10)]
    assert 'RC.mesh_paths(w["case"], "coarse", a.mesh_dir)' in body and "rc = SW.main(argv)" in body
    assert '"--level", ctx["level"]' in open(SW.__file__, encoding="utf-8").read()


def test_parse_runs():
    assert GM.parse_runs("medium:53,coarse:8") == [("medium", 53), ("coarse", 8)]
    for bad in ("medium:0", "fine:4", "medium:4,medium:2", "medium"):
        with pytest.raises(SystemExit):
            GM.parse_runs(bad)


# ----------------------------------------------------------------------------------------------- критерий и merge (FIXTURE)
def _numbers(imb, pr, eta, eta_range=1e-4):
    return {"no_nan": True, "base_reached": True, "base_iters": 4000, "field_bad_frac": 0.0, "pr_last": pr, "eta_last": eta,
            "pr_1d": None, "drop_from_base_ref": 4.2, "rho_last": -9.1, "slope_per_100_iter": -0.01, "sign_ok": True,
            "imbalance_mean": imb, "eta_range": eta_range, "pr_range_rel": 2e-4, "m_in_range_rel": 2e-4,
            "m_out_range_rel": None}


def _mesh(wheel, level, **over):
    """сетка точки: узлы, тетраэдры и стенка — локальные сборки (MESH_LOCAL), слой — mesh_params; md5 — FIXTURE"""
    m = MJM.MESH_LOCAL[(wheel, level)]
    out = {"NPOIN": m["NPOIN"], "tet_nodes": m["tet_nodes"], "wall_nodes": m["wall_nodes"], "md5": f"FIXTURE-{wheel}-{level}",
           "build": GM.mesh_params(level)}
    out.update(over)
    return out


def _point(wheel, level, imb, pr=2.91, eta=0.657, m=1.0986, eta_range=1e-4, p_out=310000.0, omega=2324.464, signed=None,
           mesh=None):
    import criteria_v3 as C3  # noqa: E402
    n = _numbers(imb, pr, eta, eta_range)
    v = C3.v31_from_numbers(n)
    return {"wheel": wheel, "level": level, "np": 53 if level == "medium" else 8, "label": GM.point_label(wheel, level),
            "mesh": mesh or _mesh(wheel, level),
            "p_out_Pa": p_out, "omega_rad_s": omega, "verdict_v31": v["verdict"], "failed_v31": v["failed"],
            "criteria_v31": v["criteria"], "v31_numbers": n, "pr_tt": pr, "eta_tt": eta, "PRTT_su2": pr,
            "TotTotEff_su2": eta * 100, "imbalance_mean": imb, "imbalance_signed_last": imb if signed is None else signed,
            "m_in_passage": m, "m_out_passage": -m * (1 - imb), "iters_total": 4389, "seconds_total": 1744.5}


NODES = {w: (MJM.NODES[(w, "coarse")], MJM.NODES[(w, "medium")]) for w in ("kv3_stage1", "core130")}


def _pack(root, wheel, imb_c, imb_m, setup_sha, **kw):
    d = root / f"su2-med-{FS.WHEELS[wheel]['short']}"
    pts = {"coarse": _point(wheel, "coarse", imb_c),
           "medium": _point(wheel, "medium", imb_m, **kw)}
    for lv, pt in pts.items():
        (d / pt["label"]).mkdir(parents=True)
        (d / pt["label"] / "grid_point.json").write_text(json.dumps(pt), encoding="utf-8")
    summ = {"wheel": wheel, "setup_sha256": setup_sha, "compare": GM.compare_wheel(pts), "env": {"su2_cfd_md5": "FIXTURE"}}
    (d / "grid_pack_summary.json").write_text(json.dumps(summ), encoding="utf-8")
    return d, pts


@pytest.fixture()
def setup_sha():
    return _sha(GM.VERDICT)


def _merge(tmp_path, imbs, setup_sha, ref=None, **kw):
    dirs = [str(_pack(tmp_path, w, ic, im, setup_sha, **kw)[0]) for w, (ic, im) in imbs.items()]
    return GM.merge(dirs, GM.VERDICT, ref, list(MJM.WHEEL_ORDER))


def test_rule_thresholds_for_both_wheels():
    """r по областям этих сеток (узлы, тетраэдры, стенка, слой) — в узком диапазоне >= 1,3: сгущение систематическое; пороги
    отношения дисбалансов — по краям диапазона"""
    for w in NODES:
        rm = GM.r_measures(_mesh(w, "coarse"), _mesh(w, "medium"))
        assert all(x is not None for x in rm.values()), rm
        lo, hi = min(rm.values()), max(rm.values())
        assert GM.GRID_RULE["r_min"] <= lo and hi / lo < 1.15, rm
        assert 0.55 < 1 / hi < 1 / lo < 0.7 and hi ** -0.5 < 0.8 and lo ** -0.2 > 0.9


def test_old_medium_layer_is_not_checked():
    """слой bl_inflate.LEVEL_BL['medium'] (5 мкм x 1,2 x 20): на границе слоя шаг почти тот же, что у coarse (r ~1,03) —
    по такому сгущению вердикт не выносится (not_checked), а не not_grid_error по r узлов"""
    import bl_inflate as BLI  # noqa: E402
    b = BLI.LEVEL_BL["medium"]
    old = dict(GM.mesh_params("medium"), h1=b["h1"], growth=b["growth"], layers=b["layers"],
               thickness_m=BLI.bl_thickness(b["h1"], b["growth"], b["layers"]))
    rm = GM.r_measures(_mesh("core130", "coarse"), _mesh("core130", "medium", build=old))
    assert rm["layer_wall"] == pytest.approx(2.0) and rm["layer_top"] < 1.05
    pts = {"coarse": _point("core130", "coarse", 0.00957),
           "medium": _point("core130", "medium", 0.0094, mesh=_mesh("core130", "medium", build=old))}
    c = GM.compare_wheel(pts)
    assert c["verdict"] == "not_checked" and any("по областям" in x for x in c["reasons"])


def test_merge_grid_error(tmp_path, setup_sha):
    doc = _merge(tmp_path, {"kv3_stage1": (0.00516, 0.0030), "core130": (0.00957, 0.0062)}, setup_sha)
    assert doc["verdict"] == "grid_error" and doc["passed"] and not doc["problems"] and not doc["missing"]
    c = doc["wheels"]["core130"]["compare"]
    r = (MJM.NODES[("core130", "medium")] / MJM.NODES[("core130", "coarse")]) ** (1 / 3)
    assert c["imbalance"]["p_observed"] == pytest.approx(math.log(0.00957 / 0.0062) / math.log(r))
    assert c["nodes"]["r"] == pytest.approx(r) and c["same_bc"]["ok"] and c["converged"]["medium"]["ok"]
    rm = c["r"]["measures"]                                   # второй способ: r по областям — вручную по сеткам
    lc, lm = GM.mesh_params("coarse"), GM.mesh_params("medium")
    assert rm["tet_nodes"] == pytest.approx((192745 / 49965) ** (1 / 3))
    assert rm["wall_nodes"] == pytest.approx((25142 / 10974) ** 0.5)
    assert rm["layer_wall"] == pytest.approx(lc["h1"] / lm["h1"]) == pytest.approx(rm["layer_top"])
    assert c["r"]["lo"] == pytest.approx(rm["wall_nodes"]) and c["r"]["hi"] == pytest.approx(rm["layer_wall"])
    assert c["imbalance"]["p_range"] == pytest.approx([math.log(0.00957 / 0.0062) / math.log(c["r"][k]) for k in ("hi", "lo")])
    assert doc["then"] == GM.THEN["grid_error"]
    lines = GM.report_lines(doc)
    assert lines[0].startswith("вердикт: grid_error") and any("дисбаланс, %: 0.957 -> 0.62" in x for x in lines)


def test_merge_not_grid_error_dominates(tmp_path, setup_sha):
    doc = _merge(tmp_path, {"kv3_stage1": (0.00516, 0.0030), "core130": (0.00957, 0.0094)}, setup_sha)
    assert doc["per_wheel"] == {"kv3_stage1": "grid_error", "core130": "not_grid_error"}
    assert doc["verdict"] == "not_grid_error" and not doc["passed"]


def test_merge_inconclusive(tmp_path, setup_sha):
    doc = _merge(tmp_path, {"kv3_stage1": (0.00516, 0.0030), "core130": (0.00957, 0.00957 * 0.87)}, setup_sha)
    assert doc["per_wheel"]["core130"] == "inconclusive" and doc["verdict"] == "inconclusive" and not doc["passed"]


def test_merge_not_checked_unconverged_and_missing(tmp_path, setup_sha):
    doc = _merge(tmp_path, {"kv3_stage1": (0.00516, 0.0030), "core130": (0.00957, 0.006)}, setup_sha, eta_range=5e-3)
    assert doc["per_wheel"] == {"kv3_stage1": "not_checked", "core130": "not_checked"} and doc["verdict"] == "not_checked"
    assert any("eta_stable" in x for x in doc["wheels"]["core130"]["compare"]["reasons"])
    doc2 = GM.merge([str(_pack(tmp_path / "b", "core130", 0.00957, 0.006, setup_sha)[0])], GM.VERDICT, None,
                    list(MJM.WHEEL_ORDER))
    assert doc2["missing"] == ["kv3_stage1"] and doc2["verdict"] == "not_checked" and not doc2["passed"]


def test_merge_different_bc_not_checked(tmp_path, setup_sha):
    doc = _merge(tmp_path, {"core130": (0.00957, 0.006)}, setup_sha, p_out=320000.0)
    assert doc["per_wheel"]["core130"] == "not_checked" and not doc["wheels"]["core130"]["compare"]["same_bc"]["ok"]


def test_merge_problems_sha_and_tampering(tmp_path, setup_sha):
    doc = _merge(tmp_path, {"kv3_stage1": (0.00516, 0.003), "core130": (0.00957, 0.006)}, "FIXTURE" + setup_sha[7:])
    assert doc["verdict"] == "grid_error" and not doc["passed"] and len(doc["problems"]) == 2
    assert all("sha256 постановки" in p for p in doc["problems"])
    d, pts = _pack(tmp_path / "t", "core130", 0.00957, 0.006, setup_sha)
    s = json.loads((d / "grid_pack_summary.json").read_text(encoding="utf-8"))
    s["compare"]["verdict"] = "grid_error_FIXTURE"
    (d / "grid_pack_summary.json").write_text(json.dumps(s), encoding="utf-8")
    pm = copy.deepcopy(pts["medium"])
    pm["verdict_v31"] = "diverged"
    (d / pm["label"] / "grid_point.json").write_text(json.dumps(pm), encoding="utf-8")
    doc2 = GM.merge([str(d)], GM.VERDICT, None, ["core130"])
    assert any("пересчёт по точкам расходятся" in p for p in doc2["problems"])
    assert any("вердикт v3.1 точки diverged" in p for p in doc2["problems"]) and not doc2["passed"]


def test_repeat_vs_7edd():
    ref = GM.ref_rows(GM.REF_7EDD, "c06")
    assert set(ref) == {"kv3_stage1", "core130"}
    assert ref["core130"]["iters_total"] == 4389 and ref["core130"]["np"] == 8
    assert ref["core130"]["imbalance_mean"] == pytest.approx(0.00957, abs=5e-5)
    assert ref["kv3_stage1"]["imbalance_mean"] == pytest.approx(0.00516, abs=5e-5)
    r = ref["core130"]
    pt = {"np": 8, "mesh": {"NPOIN": r["mesh_nodes"]}, "iters_total": r["iters_total"],
          **{k: r[k] for k in ("pr_tt", "eta_tt", "m_in_passage", "imbalance_mean")}}
    v = GM.repeat_vs_ref(pt, r)
    assert v["identical"] and v["within_tol"] and v["np_same"] and v["nodes_same"]
    pt2 = dict(pt, pr_tt=r["pr_tt"] * 1.002)                     # FIXTURE: π на 0,2 % другая
    v2 = GM.repeat_vs_ref(pt2, r)
    assert not v2["identical"] and not v2["within_tol"]
    assert GM.repeat_vs_ref(None, r) == {"checked": False}


def test_merge_with_7edd_ref_flags_drift(tmp_path, setup_sha):
    ref = GM.ref_rows(GM.REF_7EDD, "c06")["core130"]
    d, pts = _pack(tmp_path, "core130", ref["imbalance_mean"], 0.006, setup_sha)
    pc = dict(pts["coarse"], pr_tt=ref["pr_tt"] * 1.01, eta_tt=ref["eta_tt"], iters_total=ref["iters_total"])
    (d / pc["label"] / "grid_point.json").write_text(json.dumps(pc), encoding="utf-8")
    s = json.loads((d / "grid_pack_summary.json").read_text(encoding="utf-8"))
    s["compare"] = GM.compare_wheel({"coarse": pc, "medium": pts["medium"]})
    (d / "grid_pack_summary.json").write_text(json.dumps(s), encoding="utf-8")
    doc = GM.merge([str(d)], GM.VERDICT, GM.REF_7EDD, ["core130"])
    assert doc["wheels"]["core130"]["coarse_vs_7edd"]["checked"]
    assert any("расходится с 7edd" in p for p in doc["problems"]) and not doc["passed"]


# ----------------------------------------------------------------------------------------------- ревью 04.12, п. 2 (FIXTURE)
def _v31_criteria():
    """флаги v3.1 сошедшейся точки (criteria_v3.v31_from_numbers) и какие из них — необязательные (None — не проверено)"""
    import criteria_v3 as C3  # noqa: E402
    n = dict(_numbers(0.005, 2.91, 0.657), field_bad_frac=0.0, m_out_range_rel=1e-4)
    crit = C3.v31_from_numbers(n)["criteria"]
    assert all(v is True for v in crit.values()), crit
    optional = {k for k, v in C3.v31_from_numbers(_numbers(0.005, 2.91, 0.657) | {"field_bad_frac": None})["criteria"].items()
                if v is None}
    return crit, optional


def test_converged_requires_every_v31_flag_but_imbalance():
    """каждый флаг v3.1, кроме порога дисбаланса, обязателен: False — не сошёлся; обязательный без значения — не сошёлся;
    необязательный (поле, выход) без значения — не мешает. Список берётся из criteria_v3, а не из CONV_KEYS."""
    crit, optional = _v31_criteria()
    assert optional == {"field_physical", "outflow_stable"}
    imb_keys = {k for k in crit if k.startswith("imbalance")}
    assert imb_keys == {"imbalance_le_1p5pct"}
    assert GM.converged_wo_imbalance({"criteria_v31": crit}) == (True, [])
    assert GM.converged_wo_imbalance({"criteria_v31": dict(crit, imbalance_le_1p5pct=False)})[0]
    for k in crit:
        if k in imb_keys:
            continue
        ok, bad = GM.converged_wo_imbalance({"criteria_v31": dict(crit, **{k: False})})
        assert not ok and k in bad, k
        c2 = dict(crit, **{k: None})
        ok2, bad2 = GM.converged_wo_imbalance({"criteria_v31": c2})
        assert ok2 == (k in optional), k
        if k not in optional:
            assert k in bad2
        c3 = {x: v for x, v in crit.items() if x != k}
        assert GM.converged_wo_imbalance({"criteria_v31": c3})[0] == (k in optional), k


def test_grid_verdict_priority():
    def wv(**per):
        return GM.grid_verdict({w: {"compare": {"verdict": v}} for w, v in per.items()}, sorted(per))["verdict"]
    assert wv(a="not_grid_error", b="not_checked") == "not_grid_error"
    assert wv(a="not_checked", b="not_grid_error") == "not_grid_error"
    assert wv(a="not_grid_error", b="grid_error") == "not_grid_error"
    assert wv(a="grid_error", b="not_checked") == "not_checked"
    assert wv(a="grid_error", b="inconclusive") == "inconclusive"
    assert wv(a="inconclusive", b="not_checked") == "not_checked"
    assert wv(a="grid_error", b="grid_error") == "grid_error"
    g = GM.grid_verdict({"a": {"compare": {"verdict": "grid_error"}}}, ["a", "b"])
    assert g["verdict"] == "not_checked" and g["per_wheel"] == {"a": "grid_error", "b": "not_checked"}
    assert GM.grid_verdict({}, [])["verdict"] == "not_checked"


def test_repeat_vs_ref_catches_eta_and_pr():
    ref = GM.ref_rows(GM.REF_7EDD, "c06")["kv3_stage1"]
    pt = {"np": 8, "mesh": {"NPOIN": ref["mesh_nodes"]}, "iters_total": ref["iters_total"],
          **{k: ref[k] for k in ("pr_tt", "eta_tt", "m_in_passage", "imbalance_mean")}}
    assert GM.repeat_vs_ref(pt, ref)["within_tol"]
    for k in ("pr_tt", "eta_tt"):
        for f in (1.0015, 0.9985):                                  # FIXTURE: на 0,15 % в обе стороны
            v = GM.repeat_vs_ref(dict(pt, **{k: ref[k] * f}), ref)
            assert not v["within_tol"] and not v["identical"], (k, f)
        assert GM.repeat_vs_ref(dict(pt, **{k: ref[k] * 1.0005}), ref)["within_tol"]
    v = GM.repeat_vs_ref(dict(pt, iters_total=ref["iters_total"] + 1), ref)
    assert v["within_tol"] and not v["identical"]
    assert GM.repeat_vs_ref(dict(pt, eta_tt=None), ref)["within_tol"] is False


def test_merge_different_omega_not_checked(tmp_path, setup_sha):
    doc = _merge(tmp_path, {"core130": (0.00957, 0.006)}, setup_sha, omega=2324.464 * 1.01)
    c = doc["wheels"]["core130"]["compare"]
    assert doc["per_wheel"]["core130"] == "not_checked" and not c["same_bc"]["ok"]
    assert c["same_bc"]["omega_rel"] == pytest.approx(0.01) and c["same_bc"]["p_out_rel"] == 0


def test_pack_refuses_wrong_setup_sha(monkeypatch, tmp_path):
    """неверный --setup-sha — код 4 до сетки и SU2 (если проверку убрать, тест падает на первом же запуске подпроцесса)"""
    def boom(*a, **k):
        raise AssertionError("pack пошёл дальше проверки sha256 постановки")
    monkeypatch.setattr(GM.subprocess, "Popen", boom)
    monkeypatch.setattr(FS, "env_info", boom)
    out, work = tmp_path / "out", tmp_path / "work"
    argv = ["pack", "--wheel", "core130", "--setup", GM.VERDICT, "--time-limit", "60", "--work", str(work), "--out", str(out)]
    assert GM.main(argv + ["--setup-sha", "FIXTURE" + _sha(GM.VERDICT)[7:]]) == 4
    assert not out.exists() and not work.exists()


def test_point_record_takes_numbers_from_v31(tmp_path):
    """point_record: π, η, дисбаланс и расходы — из чисел v3.1 (окно базы), SU2-величины — из task_criteria, давление
    выхода — из сводки разгона, частота — из JSON колеса; C — по времени, итерациям, np и узлам (FIXTURE)"""
    mj = {"su2": {"rotation_rate_rad_s": [0.0, 0.0, 2324.464], "mass_flow_passage_kg_s": 1.1}}
    minfo = {"mesh": "bl_medium", "level": "medium", "NPOIN": 796153, "tet_nodes": 192745, "wall_nodes": 25142,
             "md5": "FIXTURE", "build": GM.mesh_params("medium"), "first_layer_median_yplus": 6.1, "bytes": 1}
    fact = {"iters_total": 5000, "seconds_total": 3000.0, "verdict": "base", "verdict_step": "base", "iter_cap_hit": False,
            "stopped_by_time": False, "field": {"bad_frac": 0.0}, "digest": {"combined": "FIXTURE"},
            "env": {"su2_cfd_md5": "FIXTURE"}, "itype": "c7a.16xlarge",
            "task_criteria": {"values": {"imbalance_mean": 0.777, "pr_last": 7.77, "eta_last": 0.777, "PRTT_su2": 2.95,
                                         "TotTotEff_su2": 66.0, "m_in_last": 7.0, "m_out_last": -7.0}}}
    v31 = {"verdict": "success", "failed": [], "criteria": {"no_nan": True}, "v3_verdict": "reached_base", "su2_floor": True,
           "values": {"imbalance_mean": 0.0061, "pr_last": 2.91, "eta_last": 0.657, "m_in_last": 1.0986,
                      "m_out_last": -1.0919, "rho_last": -10.0, "drop_from_base_ref": 4.2, "base_iters": 4000}}
    summ = {"p_base_target": 233570.44}
    r = GM.point_record("core130", "medium", 53, 0.75, mj, minfo, fact, v31, summ)
    assert r["imbalance_mean"] == 0.0061 and r["pr_tt"] == 2.91 and r["eta_tt"] == 0.657
    assert r["m_in_passage"] == 1.0986 and r["m_out_passage"] == -1.0919
    assert r["imbalance_signed_last"] == pytest.approx((1.0986 - 1.0919) / 1.0986)
    assert r["PRTT_su2"] == 2.95 and r["TotTotEff_su2"] == 66.0
    assert r["p_out_Pa"] == 233570.44 and r["omega_rad_s"] == 2324.464 and r["m_passage_1d"] == 1.1
    assert r["C_us"] == pytest.approx(3000.0 / 5000 * 53 / 796153 * 1e6)
    assert r["verdict_v31"] == "success" and r["verdict_v3"] == "reached_base" and r["su2_floor"] is True
    assert "m_in_last" not in r["v31_numbers"] and r["v31_numbers"]["imbalance_mean"] == 0.0061
    assert r["mesh"]["NPOIN"] == 796153 and r["mesh"]["wall_nodes"] == 25142 and "bytes" not in r["mesh"]
    assert r["mesh"]["build"]["layers"] == 24 and r["label"] == "c130_medium"
    e = GM.point_record("core130", "medium", 53, 0.75, mj, minfo, None, None, None)
    assert e["verdict_v31"] == "error" and e["imbalance_mean"] is None and e["C_us"] is None


# ----------------------------------------------------------------------------------------------- ревью 04.12, п. 1, 6 (FIXTURE)
def _cmp(imb_c, imb_m, wheel="core130", mesh_m=None, **kw):
    return GM.compare_wheel({"coarse": _point(wheel, "coarse", imb_c, signed=kw.pop("signed_c", None)),
                             "medium": _point(wheel, "medium", imb_m, mesh=mesh_m, **kw)})


def test_verdict_must_hold_over_r_range():
    """вывод — только если он один на всём диапазоне r по областям: отношение, которое даёт grid_error при наименьшем r
    и не даёт при наибольшем, — inconclusive; то же для not_grid_error"""
    c = _cmp(0.01, 0.0065)
    lo, hi = c["r"]["lo"], c["r"]["hi"]
    assert lo < c["nodes"]["r"] <= hi and c["verdict"] == "grid_error"
    assert c["imbalance"]["ratio_confirm_max"] == pytest.approx(hi ** -0.5)
    assert c["imbalance"]["ratio_refute_min"] == pytest.approx(lo ** -0.2)
    q = (lo ** -0.5 + hi ** -0.5) / 2                # p >= 0,5 при r_lo, p < 0,5 при r_hi
    c2 = _cmp(0.01, 0.01 * q)
    assert c2["imbalance"]["p_range"][1] >= 0.5 > c2["imbalance"]["p_range"][0] and c2["verdict"] == "inconclusive"
    q2 = (lo ** -0.2 + hi ** -0.2) / 2               # p < 0,2 при r_hi, p >= 0,2 при r_lo
    c3 = _cmp(0.01, 0.01 * q2)
    assert c3["imbalance"]["p_range"][0] < 0.2 <= c3["imbalance"]["p_range"][1] and c3["verdict"] == "inconclusive"
    assert _cmp(0.01, 0.0101)["verdict"] == "not_grid_error"          # рост дисбаланса
    assert _cmp(0.01, 0.0)["verdict"] == "grid_error"                   # medium без дисбаланса: p = inf


def test_sign_flip_is_inconclusive():
    c = _cmp(0.00957, 0.004, signed_c=0.0095, signed=-0.004)
    assert c["verdict"] == "inconclusive" and c["imbalance"]["sign_flip"] and c["imbalance"]["same_sign"] is False
    assert any("знак" in x for x in c["notes"])
    # ниже порога 0,1 % смена знака — разброс расхода: вердикт по порядку
    c2 = _cmp(0.00957, 0.0004, signed_c=0.0095, signed=-0.0004)
    assert c2["verdict"] == "grid_error" and not c2["imbalance"]["sign_flip"] and c2["imbalance"]["same_sign"] is False
    c3 = _cmp(0.00957, 0.004, signed_c=0.0095, signed=0.004)
    assert c3["verdict"] == "grid_error" and c3["imbalance"]["same_sign"] is True and not c3["notes"]


def test_prior_evidence_second_order_kv3():
    pe = GM.prior_evidence(GM.REF_7EDD, MJM.PLAN_V3)
    assert set(pe) == {"kv3_stage1"} and pe["kv3_stage1"]["combos"] == ["c11", "c12"]
    lo, hi = pe["kv3_stage1"]["imbalance_range"]
    assert 0.00036 < lo < hi < 0.00061 and len(pe["kv3_stage1"]["rows"]) == 4
    assert all(r["verdict_v3"] == "established" for r in pe["kv3_stage1"]["rows"])
    c06 = GM.ref_rows(GM.REF_7EDD, "c06")["kv3_stage1"]["imbalance_mean"]
    assert hi < c06 / 8
