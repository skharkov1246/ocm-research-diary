"""Тесты входов уровня 1 из уровня 0 v2 (prepare_l1.py, ветка v2) и пакетов L1 и пробы (make_jobs_l123.pkg_l1).

Быстрые: отбор по ярусам на выдуманных сериях (значения помечены FIXTURE), пакет на выдуманных сетках (FIXTURE),
файлы входов и пакетов в каталоге. Медленные (пересчёт comb_v2.evaluate, ~2 с на вариант): малый отбор из итогов
слияния AWS (l0_aws_v2/, 8 вариантов) и путь из частей comb_l0_v2 (12 вариантов). Запуск:
  python -m pytest -q test_prepare_l1_v2.py                    # всё (~1-2 мин на 4 ядрах)
  python -m pytest -q test_prepare_l1_v2.py -k "not slow"      # без пересчёта (медленные - с суффиксом _slow)
"""
import json, math, os, sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import comb_cfd as CF       # noqa: E402
import comb_post as CP      # noqa: E402
import prepare_l1 as P      # noqa: E402

AWS = os.path.join(HERE, "l0_aws_v2")
MAIN = os.path.join(AWS, "comb_l0v2_KV-3_n524288_results.json")
B0 = os.path.join(AWS, "comb_l0v2_KV-3_n131072_b0_results.json")
B2 = os.path.join(AWS, "comb_l0v2_KV-3_n131072_b2_results.json")
INPUTS = os.path.join(HERE, "l1_inputs_KV-3_from_parts.json")     # вход пакетов L1 (решение владельца 04.12.2026)
INPUTS_MERGED = os.path.join(HERE, "l1_inputs_KV-3.json")          # прежний вход по итогам слияния (для сравнения)
# закреплённый код пакетов L1 - явным списком (не через make_jobs_l123.L1_PINNED_CODE): код кейса, ворота, сверка Sandia D
L1_PINNED_CODE_EXPECTED = {"routes/gtu/combustor/" + f for f in (
    "comb_l1.py", "comb_cfd.py", "comb_post.py", "cfd/foam/reactionsGRI", "cfd/foam/thermo.compressibleGasGRI",
    "cfd/foam/radiationProperties", "l1_gate.py", "sandiaD_check.py",
    "sandiaD_check3.py", "cfd/sandiaD_inlet.py", "cfd/sandiaD_mesh.py")}


# --------------------------------------------------------------------------- отбор по ярусам (FIXTURE)
def _cand(i, scheme, passive, chamber="выносная", injector="струи", **kw):
    x = dict(idx=i, score=None, new_value=None, value_cross=None, stable_30_100=False, stable_cross=False,
             in_domain=False, scheme=scheme, passive=passive, niche=f"{scheme}|{chamber}|{injector}|{passive}",
             pareto=False, known=[], src=["FIXTURE"])
    x.update(kw)
    return x


def _series_FIXTURE(name, beta, shift, override=None):
    """выдуманная серия: ячейки и пул (значения FIXTURE); shift сдвигает индексы, чтобы серии частично совпадали;
    override - {ячейка: (индекс, значение)}"""
    cells_def = [("LPP|гидравлика", 10 + shift, 5.0), ("LPP|каналы", 11 + shift, 7.0), ("MM|струи", 12, 9.0),
                 ("FLOX|нет", 13 + shift, 4.0), ("TVC|гидравлика+струи", 14 + shift, 6.0), ("RQL|нет", 15, 11.0)]
    cells_def = [(k, *(override or {}).get(k, (i, v))) for k, i, v in cells_def]
    cands, cells = {}, {}
    for key, i, v in cells_def:
        s, p = key.split("|")
        cands[i] = _cand(i, s, p, new_value=v, src=["cell_best"])
        cells[key] = dict(idx=i, value=v, feasible=1, stable_30_100=0)
    cands[100 + shift] = _cand(100 + shift, "TVC", "струи", new_value=8.0, stable_30_100=True, in_domain=False,
                               src=["pareto"], score=0.5)
    cands[101 + shift] = _cand(101 + shift, "LPP", "струи", new_value=9.5, stable_30_100=True, in_domain=True,
                               src=["pareto"], score=0.4)
    cands[102 + shift] = _cand(102 + shift, "MM", "каналы", new_value=20.0, value_cross=3.0, stable_cross=True,
                               src=["nearest_cross_ignition"])
    cands[103 + shift] = _cand(103 + shift, "MM", "струи", new_value=10.0, stable_30_100=True, in_domain=False,
                               src=["pareto"], score=0.3)                 # устойчивый в ячейке, где β не влияет
    for j in range(8):
        cands[200 + j + shift] = _cand(200 + j + shift, "RQL", "нет", injector=("струи", "вихревые")[j % 2],
                                       new_value=12.0 + j, score=0.9 - 0.01 * j, src=["top"], pareto=j == 0)
    by_cell = {k: dict(stable_30_100=0) for k in cells}
    return dict(name=name, beta=beta, n=1000, seed=1, kv="KV-3", cands=cands, cells=cells, by_cell=by_cell)


def test_select_v2_tiers_quotas_dedupe_FIXTURE():
    # у b2 лучший в ячейке LPP|каналы - тот же индекс 11, что у основной (другое значение: β влияет)
    ser = [_series_FIXTURE("main", 1.0, 0), _series_FIXTURE("b0", 0.0, 1000),
           _series_FIXTURE("b2", 2.0, 2000, override={"LPP|каналы": (11, 3.0)})]
    picks, quotas, probe_n = P.select_v2(ser, 20, alt_share=0.1)
    assert quotas == dict(main=16, b0=2, b2=2) and len(picks) == 20
    # головка пробы: по одному на схему (LPP, MM, FLOX, TVC, RQL) + «каналы», если ни один представитель их не имеет
    head = picks[:probe_n]
    assert probe_n == 6 and [p["cand"]["scheme"] for p in head[:5]] == list(P.SCHEMES_V2)
    assert "каналы" in head[5]["cand"]["passive"] and all(p["tier"] == 0 for p in head)
    assert head[0]["idx"] == 10                                   # LPP: наименьшее значение цели в схеме (5 < 7)
    tiers = [p["tier"] for p in picks if p["series"] == "main"]
    assert tiers == sorted(tiers)                                 # ярусы по порядку
    t2 = [p for p in picks if p["tier"] == 2 and p["series"] == "main"]
    assert [p["idx"] for p in t2] == [101, 100, 103]              # сначала в области облика, затем по значению
    assert any(p["tier"] == 3 and p["idx"] == 102 for p in picks)
    t3 = next(p for p in picks if p["tier"] == 3 and p["idx"] == 102)
    assert "только с поджиганием" in t3["why"] and "без поджигания - 20" in t3["why"]
    t4 = [p for p in picks if p["tier"] == 4 and p["series"] == "main"]
    assert len({p["cand"]["niche"] for p in t4[:2]}) == 2         # по кругу ниш, а не подряд из одной
    # индекс повторяется только на ярусе 1 серии чувствительности (та же геометрия, другой закон - другой вход L1)
    seen = {}
    for p in picks:
        if p["idx"] in seen:
            assert p["tier"] == 1 and p["series"] != "main" and p["dup_of"] == seen[p["idx"]]
            assert "та же геометрия" in p["why"]
        seen.setdefault(p["idx"], []).append(p["series"])
    assert [(p["series"], p["idx"]) for p in picks if p["dup_of"]] == [("b2", 11)]
    assert len({(p["series"], p["idx"]) for p in picks}) == len(picks)
    assert all(p["idx"] not in (12, 15) for p in picks if p["series"] != "main")   # общие ячейки ушли в основную
    # ячейки, где у серий чувствительности тот же лучший вариант (β не влияет): не нужны на ярусе 1, дальше - можно
    assert P.beta_insensitive_cells(ser[1:]) == {"MM|струи", "RQL|нет"}
    big, _, _ = P.select_v2(ser, 60, alt_share=0.2)
    alt = [p for p in big if p["series"] != "main"]
    cell = lambda p: f'{p["cand"]["scheme"]}|{p["cand"]["passive"]}'
    assert alt and all(cell(p) not in ("MM|струи", "RQL|нет") for p in alt if p["tier"] == 1)
    assert {p["idx"] for p in alt if p["tier"] == 2 and cell(p) == "MM|струи"} == {1103, 2103}
    assert any(p["tier"] == 4 and cell(p) == "RQL|нет" for p in alt)
    assert any(p["cand"]["scheme"] == "RQL" for p in big if p["series"] == "main")
    again, _, _ = P.select_v2(ser, 20, alt_share=0.1)
    assert [(p["series"], p["idx"]) for p in again] == [(p["series"], p["idx"]) for p in picks]


def test_check_vs_l0_detects_mismatch_FIXTURE():
    cp = dict(new_value=4.0, dp_total=0.03, T_wall_K=800.0, PF=0.1, mass_kg=10.0, parts=5, dyn_index=1.0,
              NOx=[10.0, 5.0, 2.0, 1.0], CO=[1.0, 2.0, 3.0, 4.0], eta=[1.0, 1.0, 0.99, 0.9], margin_lbo=[2.0, 2.0, 1.5, 1.2],
              stable_30_100=False, new_binding="eta_30", hard_fail=["nox_gas"], in_domain=True,
              feed=dict(dp_comb=0.03, NOx_100=10.0, NOx_30=1.0, CO_100=1.0, CO_30=4.0, T_metal_max_K=800.0, PF=0.1,
                        m_comb=10.0))
    known = [dict(kind="compact", src="FIXTURE", row=dict(cp, score=0.5))]
    ok = P.check_vs_l0(cp, 0.5, known)
    assert ok["ok"] and ok["within_tol"] and ok["max_rel_diff"] == 0.0
    bad = P.check_vs_l0(dict(cp, new_value=4.2), 0.5, known)
    assert not bad["ok"] and bad["worst_field"] == "FIXTURE:new_value"
    disc = P.check_vs_l0(dict(cp, new_binding="NOx_100"), 0.5, known)
    assert not disc["ok"] and disc["discrete_mismatch"]
    # NOx и CO ниже 1 ppm (зона не горит) - по абсолютной разнице: 4e-4 против 1e-4 ppm - в допуске, 0,05 ppm - нет
    small = dict(cp, NOx=[10.0, 5.0, 2.0, 4e-4], CO=[1.0, 2.0, 3.0, 2e-3])                     # FIXTURE
    noise = P.check_vs_l0(dict(small, NOx=[10.0, 5.0, 2.0, 1e-4]), 0.5, [dict(known[0], row=dict(small, score=0.5))])
    assert noise["ok"] and noise["within_tol"] and noise["max_rel_diff_no_floor"] > 0.5 and noise["pairs_below_floor"] == 2
    big = P.check_vs_l0(dict(small, NOx=[10.0, 5.0, 2.0, 0.05]), 0.5, [dict(known[0], row=dict(small, score=0.5))])
    assert not big["ok"] and big["worst_field"] == "FIXTURE:NOx[3]"
    assert not P.check_vs_l0(dict(cp, NOx=[10.0, 5.0, 2.0, 1.05]), 0.5, known)["ok"]          # выше 1 ppm - относительная
    # связывающий член: при равных членах (полнота 0 на 30 и 50 % - оба 100) расхождение имени - не отказ
    terms = dict(eta_30=100.0, eta_50=100.0, NOx_100=3.0)                                       # FIXTURE
    tie = P.check_vs_l0(dict(cp, new_binding="eta_50"), 0.5, known, terms)
    assert tie["ok"] and not tie["discrete_mismatch"] and tie["binding_ties"]
    real = P.check_vs_l0(dict(cp, new_binding="NOx_100"), 0.5, known, dict(terms, eta_30=2.0, eta_50=1.0, NOx_100=4.0))
    assert not real["ok"] and real["discrete_mismatch"]


# --------------------------------------------------------------------------- пакеты L1 и пробы (FIXTURE)
def test_pkg_l1_and_probe_FIXTURE():
    import comb_l1 as L1
    import make_jobs_l123 as MJ
    T = dict(cold_s_per_cell_iter=5e-5, hot_s_per_cell_iter=2.8e-4)        # FIXTURE (порядок обкатки)
    rows = [dict(pos=i, idx=i, cells=[4000 + 10 * i] * 3, liner=3000, medium=10000) for i in range(50)]   # FIXTURE
    mesh = dict(file="FIXTURE", fingerprint="FIXTURE", rows=rows)
    pk = MJ.pkg_l1(T, mesh, n=50, shards=10)
    est = pk["estimate"]
    assert len(pk["jobs"]) == 10 and est["variants_per_shard"] == 5
    assert sum(x["variants"] for x in est["per_shard"]) == 50
    med = [i for i in range(50) if L1.is_medium(i, 10, 10)]                # medium - как comb_l1.is_medium
    assert est["mesh"]["medium_positions"] == med == [0, 19, 28, 37, 46]
    assert est["cases"] == 50 * 4 + len(med)                               # 3 ячейки + труба; medium по is_medium
    assert est["case_timeout_min"] * 60 >= 1.5 * est["max_case_s"]
    for x, j in zip(est["per_shard"], pk["jobs"]):
        # сторож машины у каждой части свой: подготовка + 1,5 × max(пул на 64, пул на 32) + выгрузка
        assert j["max_min"] == x["max_min"] >= est["setup_min"] + 1.5 * x["pool_s_fallback"] / 60 + est["upload_min"]
        assert x["pool_s_64"] == pytest.approx(x["critical_path_s"], abs=0.2)    # 21 кейс на 64 процесса: путь
        assert x["pool_s_fallback"] >= x["pool_s_64"]
        assert "--workers cores" in j["command"] and f"--machine-min {x['max_min']}" in j["command"]
    assert est["max_min"] == max(est["max_min_by_shard"]) == pk["defaults"]["max_min"]
    assert est["outputs_gb"] == pytest.approx(sum(x["outputs_mb"] for x in est["per_shard"]) / 1024, rel=1e-3)
    sec = est["second_pass_from_scratch"]
    assert sec["iterations"] == MJ.PROBE_ITERS and "с нуля" in sec["note"] and sec["machine_hours_expected"] > 0
    assert "весь префикс" in pk["merge"]["download"]
    pr = MJ.pkg_l1(T, dict(mesh, rows=rows[:6]), n=6, shards=1, prefix="comb-l1-probe", iters=MJ.PROBE_ITERS,
                   probe=True)
    assert [j["name"] for j in pr["jobs"]] == ["comb-l1-probe"]
    cmd = pr["jobs"][0]["command"]
    assert "--n 6 --shard 0 --shards 1" in cmd and "--iters 1500,7000,500" in cmd and "--workers cores" in cmd
    assert pr["criteria"]["before_run"] and pr["estimate"]["iterations"]["hot"] == 7000
    # путь пробы: ячейка 100 % на сетке medium (позиция 0) длиннее пути «ячейка 100 % -> труба»
    per_cell = 1500 * 5e-5 + 7000 * 2.8e-4
    pe = pr["estimate"]
    assert pe["mesh"]["medium_positions"] == [0] and pe["critical_path_case"] == "medium"
    assert abs(pe["critical_path_s"] - max(10000, rows[5]["cells"][0] + 3000) * per_cell) < 1e-6
    assert pe["cases"] == 6 * 4 + 1
    # ворота Sandia D v2 и суммы кода (решение владельца 04.12.2026): первая строка команды - l1_gate.py, первая строка
    # container_setup - sha256sum --check по input.code_sha256; вход по умолчанию - l1_inputs_KV-3_from_parts.json
    for p in (pk, pr):
        assert p["input"]["file"] == "routes/gtu/combustor/l1_inputs_KV-3_from_parts.json"
        files = p["input"]["code_sha256"]
        assert set(files) == L1_PINNED_CODE_EXPECTED | {p["input"]["file"]}
        cs = p["defaults"]["container_setup"]
        assert cs[0].startswith("printf ") and "sha256sum --check --strict" in cs[0] and cs[1:] == MJ.CSETUP
        assert all(f"{sha} {path}" in cs[0] for path, sha in files.items())
        for j in p["jobs"]:
            lines = j["command"].split("\n")
            assert lines[0] == MJ.ROOT_ENV and lines[1] == MJ.gate_line() and lines[2].startswith("python3 -u ")
            assert lines[1].startswith("python3 routes/gtu/combustor/l1_gate.py") and lines[1].endswith("|| exit $?")
        g = p["gates"]
        assert {"code", "sandiaD_v2", "template"} <= set(g) and ("probe" in g) == (p is pk)
        assert g["sandiaD_v2"]["exit_codes"]["0"].startswith("L1 разрешён")
        assert len(g["template"]["by_case"]) == g["template"]["plan_cases"] == 25
    v = MJ.pkg_l1(T, dict(mesh, rows=rows[:6]), n=6, shards=1, prefix="comb-l1-probe", iters=MJ.PROBE_ITERS, probe=True,
                  gate_verdict="routes/gtu/combustor/calib_aws/FIXTURE/sandiaD_check_results.json")
    assert "--verdict routes/gtu/combustor/calib_aws/FIXTURE/sandiaD_check_results.json --out" in v["jobs"][0]["command"]
    w = MJ.pkg_l1(T, dict(mesh, rows=rows[:6]), n=6, shards=1, prefix="comb-l1-probe", iters=MJ.PROBE_ITERS, probe=True,
                  chem_ratio=(10.0, "FIXTURE"))
    wi = w["estimate"]["chem_tight_whatif"]
    hot, cold = 7000 * 2.8e-4, 1500 * 5e-5                                   # FIXTURE: итерации пробы и цены выше
    assert wi["ratio_hot_iteration"] == 10.0 and pr["estimate"]["chem_tight_whatif"] is None
    assert wi["core_hours_coarse"]["tight"] == pytest.approx(
        sum(c * (cold + 10.0 * hot) for r in rows[:6] for c in r["cells"] + [r["liner"]]) / 3600)
    assert wi["longest_coarse_case_h_one_core"] == pytest.approx(rows[5]["cells"][0] * (cold + 10.0 * hot) / 3600)


# --------------------------------------------------------------------------- файлы каталога
def _inputs(path=INPUTS):
    if not os.path.exists(path):
        pytest.skip(f"{os.path.basename(path)} не собран (prepare_l1.py)")
    return json.load(open(path, encoding="utf-8"))


@pytest.mark.parametrize("path", [INPUTS, INPUTS_MERGED], ids=["from_parts", "merged"])
def test_inputs_file_v2_consistent(path):
    d = _inputs(path)
    assert d["schema"] == P.SCHEMA_V2 and d["k"] == len(d["entries"]) == sum(d["quotas"].values())
    assert d["l0_check"]["ok"] == d["k"] and not d["l0_check"]["problems"]
    assert d["l0_check"]["max_rel_diff"] <= P.CHECK_FAIL and d["l0_check"]["floor_ppm"] == P.PPM_FLOOR
    assert all(e["l0_check"]["ok"] for e in d["entries"])
    insens = set(d["series_share_basis"]["cells_beta_insensitive"])      # ярус 1 серий чувствительности - ячейки с β
    assert all(f'{e["concept"]["scheme"]}|{e["concept"]["passive"]}' not in insens
               for e in d["entries"] if e["series"] != "main" and e["tier"] == 1)
    assert len({(e["series"], e["idx"]) for e in d["entries"]}) == d["k"]
    seen = {}
    for e in d["entries"]:                       # повтор индекса - только ярус 1 серии чувствительности, с пометкой
        if e["idx"] in seen:
            assert e["tier"] == 1 and e["series"] != "main" and e["same_geometry_as"] == seen[e["idx"]]
        seen.setdefault(e["idx"], []).append(e["series"])
    sel = d["selection"]
    assert sel["unique_idx"] == len(seen) and sel["same_geometry_two_series"] == d["k"] - len(seen)
    assert sel["stable_30_100_nominal"] <= sel["stable_30_100_own_law"] + sum(1 for e in d["entries"]
                                                                              if e["l0_nominal"])
    assert sel["not_stable_30_100"] == d["k"] - sel["stable_30_100_own_law"]
    assert sel["burns_100_50"] == sum(e["l0_burns_100_50"] for e in d["entries"])
    for e in d["entries"]:
        assert (e["l0_nominal"] is None) == (e["series"] == "main")      # серии β != 1 - ещё при номинальном законе
        assert (e["l0_load_flag"] is None) == bool(e["l0"]["stable_30_100"])
    ns = d["niches_space"]
    assert ns["covered"] + ns["uncovered"] == ns["total"] == len(set(ns["uncovered_list"])) + ns["covered"]
    assert len(d["niches"]) == ns["covered"]                          # серии - вложенные префиксы Соболя основной
    head = d["entries"][:d["probe_head"]["n"]]
    assert set(P.SCHEMES_V2) <= {e["concept"]["scheme"] for e in head}
    for src in d["l0"]:                                              # отпечатки кода и данных - те же, что у AWS
        assert src["code_hash"] == d["code_hash_l0_now"] and src["data_hash"] == d["data_hash_now"]
        assert src["bc_key"] == d["bc_key"]
        p = os.path.join(HERE, src["source"])
        if os.path.exists(p):
            assert P._sha16(p) == src["source_sha256_16"]
    for e in d["entries"]:
        assert [L["load"] for L in e["loads"]] == [1.0, 0.5, 0.3]
        for L in e["loads"]:
            assert abs(sum(c["share"] for c in L["circ"].values()) - 1) < 1e-4
            if L["anchor"]:
                assert L["x_pilot"] == L["circ"][L["anchor"]]["share"]
            assert L["hot_init"]["T"] >= P.T_IGN_MIN


def test_jobs_probe_and_l1_match_inputs():
    import make_jobs_l123 as MJ
    d = _inputs()
    rel = "routes/gtu/combustor/l1_inputs_KV-3_from_parts.json"
    for f, n, shards in (("jobs_l1_probe.json", d["probe_head"]["n"], 1), ("jobs_l1.json", d["k"], 25)):
        p = os.path.join(HERE, f)
        if not os.path.exists(p):
            pytest.skip(f"{f} не собран (make_jobs_l123.py)")
        j = json.load(open(p, encoding="utf-8"))
        assert len(j["jobs"]) == shards and j["plan_check"]["exit_code"] == 0
        assert all(f"--n {n} " in x["command"] and f"--inputs {rel} " in x["command"] for x in j["jobs"])
        assert j["estimate"]["mesh"]["inputs_fingerprint"] == d["fingerprint"] == j["input"]["fingerprint"]
        assert j["estimate"]["mesh"]["source"] == rel and j["input"]["file"] == rel
        assert all(x["command"].split("\n")[1].startswith("python3 routes/gtu/combustor/l1_gate.py") for x in j["jobs"])
        # закреплённые суммы = файлы этой копии (после коммита - ветки): иначе пакет пересобрать
        files = j["input"]["code_sha256"]
        assert set(files) == L1_PINNED_CODE_EXPECTED | {rel}
        for path, sha in files.items():
            assert MJ.sha256_file(os.path.join(MJ.REPO, path)) == sha, f"{path}: сумма не та - пересобрать {f}"
        assert j["defaults"]["container_setup"][0] == MJ.code_check_cmd(files)
        import comb_l1 as L1
        assert j["input"]["comb_l1_code_hash"] == L1.code_hash()
        assert j["estimate"]["chem_tight_whatif"]["ratio_hot_iteration"] > 1


# --------------------------------------------------------------------------- медленные: пересчёт по индексу
def _check_cell_v2(e, tmp_path, k):
    """ячейка comb_cfd по входу v2: расход воздуха основного канала и средняя phi профиля; опорный контур в геометрии"""
    for li, L in enumerate(e["loads"]):
        g = CF.cell_geometry(e, li)
        if L["anchor"] in ("pilot", "grpA"):
            assert g["pilot"] and abs(g["pilot"]["m_air"] / (L["anchor_air_frac"] * e["concept"]["a_pz"] * L["W_air"]
                                                             / e["concept"]["n_el"]) - 1) < 1e-9
            phi_p = (g["pilot"]["m_fuel"] / g["pilot"]["m_air"]) / e["far_st"]
            assert abs(phi_p / L["circ"][L["anchor"]]["phi"] - 1) < 2e-3          # phi пилота = phi контура v2
        else:
            assert g["pilot"] is None
        assert (g["cav"] is not None) == (e["concept"]["scheme"] == "TVC")
        assert (g["quench"] is not None) == (e["concept"]["scheme"] == "RQL")
        phi_main = (g["m_fuel_main"] / g["m_air_main"]) / e["far_st"]
        main_k = "grpB" if "grpB" in L["circ"] else "main"
        assert abs(phi_main / L["circ"][main_k]["phi"] - 1) < 2e-3                 # основной контур v2
        r = np.linspace(g["r_in"], g["r_ch"], 4001)[1:] - 0.5 * (g["r_ch"] - g["r_in"]) / 4000
        ph = np.array(CF._profile_phi(e, li, g, r))
        assert abs((ph * r).sum() / r.sum() - phi_main) / phi_main < 2e-3
    desc = CF.build_cell_case(e, 0, str(tmp_path / f"c{k}"))
    assert desc["n_cells"] > 0
    U = CP.read_field(str(tmp_path / f"c{k}" / "0" / "U"))["boundary"]["inlet_air"]["value"]
    assert len(U) == len(desc["phi_profile"]["phi"])


def test_v2_small_selection_from_aws_merged_slow(tmp_path):
    for p in (MAIN, B0, B2):
        if not os.path.exists(p):
            pytest.skip("нет итогов слияния L0 v2 (l0_aws_v2/)")
    out = tmp_path / "l1.json"
    rc = P.main([MAIN, B0, B2, "--k", "8", "--alt-share", "0.125", "--out", str(out), "--workers", "4"])
    d = json.load(open(out, encoding="utf-8"))
    assert rc == 0 and d["k"] == 8 and d["quotas"] == dict(main=6, b0=1, b2=1)
    assert d["probe_head"]["n"] == 6 and d["probe_head"]["schemes"][:5] == list(P.SCHEMES_V2)
    assert any("каналы" in x for x in d["probe_head"]["passive"])
    assert d["l0_check"]["ok"] == 8 and d["l0_check"]["max_rel_diff"] <= P.CHECK_TOL
    assert {e["series"] for e in d["entries"]} == {"main", "b0", "b2"}
    assert {e["beta"] for e in d["entries"] if e["series"] == "b2"} == {2.0}
    for k, e in enumerate(d["entries"]):
        _check_cell_v2(e, tmp_path, k)
    full = _inputs() if os.path.exists(INPUTS) else None             # головка совпадает с файлом каталога
    if full:
        assert full["probe_head"]["idx"] == d["probe_head"]["idx"]


def test_v2_from_parts_slow(tmp_path):
    import comb_l0_v2 as L0
    n, S = 12, 2
    parts = tmp_path / "parts"
    for k in range(S):
        L0.run("KV-3", n, k, S, str(parts), workers=2, quiet=True)
    assert P.is_v2([str(parts)]) and not P.is_v2([os.path.join(HERE, "comb_l0_debug_results.json")])
    out = tmp_path / "l1.json"
    rc = P.main([str(parts), "--k", "4", "--out", str(out), "--workers", "2"])
    d = json.load(open(out, encoding="utf-8"))
    assert rc == 0 and d["l0"][0]["source_kind"] == "parts" and d["l0"][0]["n"] == n
    assert 1 <= d["k"] <= 4 and d["l0_check"]["ok"] == d["k"]
    for k, e in enumerate(d["entries"]):
        _check_cell_v2(e, tmp_path, k)
    out2 = tmp_path / "l1b.json"
    P.main([str(parts), "--k", "4", "--out", str(out2), "--workers", "1"])
    assert json.load(open(out2, encoding="utf-8"))["fingerprint"] == d["fingerprint"]   # повтор, другой пул процессов
