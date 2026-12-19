"""Проверки kv1_v23_summary.json: файл сводки против исходных файлов, пересчёт чисел другим способом (не кодом скрипта).

  python3 -m pytest -q routes/gtu/process/test_kv1_v23_summary.py
"""
import json
import os
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
SUMMARY = os.path.join(HERE, "kv1_v23_summary.json")
PROFILES = ("simple", "simple_plus", "sc", "full")


def _load(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


@pytest.fixture(scope="module")
def S():
    return _load(SUMMARY)


def _walk_rows(o, out):
    """все словари сводки с uid, КПД и массой - обход дерева целиком (скрипт берёт строки по списку разделов)"""
    if isinstance(o, dict):
        eff = o.get("eff", o.get("eff_el"))
        mass = o.get("mass", o.get("mass_t"))
        if isinstance(o.get("uid"), str) and isinstance(eff, (int, float)) and isinstance(mass, (int, float)) and mass > 0:
            out.setdefault(o["uid"], (float(eff), float(mass), o))
        for v in o.values():
            _walk_rows(v, out)
    elif isinstance(o, list):
        for v in o:
            _walk_rows(v, out)
    return out


def _raw(profile):
    return _load(os.path.join(HERE, f"process_aws_v23_{profile}_KV-1.json"))


@pytest.mark.parametrize("profile", PROFILES)
def test_best_eff_and_fit_recomputed(S, profile):
    rows = _walk_rows(_raw(profile), {})
    uid_e = max(rows, key=lambda u: rows[u][0])
    uid_f = max(rows, key=lambda u: rows[u][0] / rows[u][1])
    P = S["profiles"][profile]
    assert P["best_eff"]["uid"] == uid_e and P["best_eff"]["eff_el"] == rows[uid_e][0]
    assert P["best_fit"]["uid"] == uid_f
    assert P["best_fit"]["kpd_per_t"] == pytest.approx(rows[uid_f][0] / rows[uid_f][1], abs=1e-3)
    # КПД на тонну файла (fit) = КПД / масса
    assert P["best_fit"]["kpd_per_t_file"] == pytest.approx(rows[uid_f][0] / rows[uid_f][1], rel=2e-4)


@pytest.mark.parametrize("profile", PROFILES)
def test_pareto_front_nondominated(S, profile):
    rows = _walk_rows(_raw(profile), {})
    front = S["profiles"][profile]["pareto_eff_mass"]
    ids = {r["uid"] for r in front}
    for u, (e, m, _) in rows.items():
        dominated = any((e2 >= e and m2 <= m) and (e2 > e or m2 < m) for (e2, m2, _) in rows.values())
        assert (u in ids) == (not dominated), u


def test_candidates_match_files(S):
    roles = [c["role"] for c in S["candidates"]]
    assert roles == ["лучший КПД на клеммах", "лучший КПД на тонну", "самый консервативный по TRL"]
    allrows = {}
    for p in PROFILES:
        for u, v in _walk_rows(_raw(p), {}).items():
            allrows[(p, u)] = v
    e_best = max(allrows, key=lambda k: allrows[k][0])
    f_best = max(allrows, key=lambda k: allrows[k][0] / allrows[k][1])
    c1, c2, c3 = S["candidates"]
    assert (c1["profile"], c1["uid"]) == e_best and (c2["profile"], c2["uid"]) == f_best
    trl_max = max(v[2].get("trl") or 0 for v in allrows.values())
    assert c3["trl"] == trl_max
    for c in S["candidates"]:
        e, m, _ = allrows[(c["profile"], c["uid"])]
        assert (c["eff_el"], c["mass_t"]) == (e, m)
        assert c["vs_passport"]["eff_pp"] == pytest.approx(e - 24.3, abs=1e-3)


def test_passport_point_and_package(S):
    fl = _load(os.path.join(GTU, "fleet", "gtu_fleet_saturn20.json"))
    gs = next(r for r in fl["records"] if r["variant"] == "GS")
    assert (gs["power_kW"], gs["eff_pct"], gs["exh_flow_kg_s"], gs["exh_temp_C"]) == (1210, 24.3, 6.54, 505)
    mp = S["model_point"]
    assert mp["G0_air"] == round(gs["exh_flow_kg_s"] / 1.017, 2)          # воздух = выхлоп / (1 + FAR), FAR 0,017
    assert mp["W_exh0"] == gs["exh_flow_kg_s"] and mp["EGT0"] == gs["exh_temp_C"]
    # приросты строк detail_top: воздух строки (G сводки) против точки и множители потерь тракта (навык gtu-dropin, разд. 5)
    n = 0
    for p in PROFILES:
        rows = _walk_rows(_raw(p), {})
        for r in _raw(p)["detail_top"]:
            G = rows[r["uid"]][2].get("G")
            if G is None:
                G = next((x.get("G") for x in _raw(p)["top"] if x["uid"] == r["uid"]), None)
            if G is not None:
                assert 100 * (G / mp["G0_air"] - 1) == pytest.approx(r["interface"]["dG_pct"], abs=0.06)
                n += 1
    assert n >= 20
    for r in S["package_detail_top"]["rows"]:
        W1 = mp["W_exh0"] * (1 + r["dWexh_pct"] / 100)
        t1 = mp["EGT0"] + r["dEGT"]
        assert r["dp_exhaust_x"] == pytest.approx((W1 / mp["W_exh0"]) ** 2 * (t1 + 273.15) / (mp["EGT0"] + 273.15), abs=1e-3)
        ok_soft = max(r["dG_pct"], r["dWexh_pct"]) <= 20 and r["dEGT"] <= 100
        assert ok_soft == (r["tightest"] in ("строгий", "базовый", "мягкий"))


def test_pareto_and_exhaust_groups(S):
    """группы фронта делят его целиком; группы выхлопа: π и T41 - из подписи строки detail_top, независимо от скрипта"""
    import re
    front = S["pareto_all"]
    assert sum(g["n"] for g in S["pareto_groups"]) == len(front)
    for g in S["pareto_groups"]:
        rr = [r for r in front if ("рекуператор" if re.search(r"Р \d\.\d+", r["label"]) else
                                   "паровой риформинг" if "паровой риформинг" in r["label"] else "нет") == g["heat_use"]]
        assert len(rr) == g["n"] and [min(r["mass_t"] for r in rr), max(r["mass_t"] for r in rr)] == g["mass_t"]
    lab = {(p, r["uid"]): r["label"] for p in PROFILES for r in _raw(p)["detail_top"]}
    rows = S["package_detail_top"]["rows"]
    assert sum(g["n"] for g in S["package_detail_top"]["egt_groups"]) == len(rows) == len(lab)
    for g in S["package_detail_top"]["egt_groups"]:
        for c, v in g["cool"].items():
            rr = [r for r in rows if r["tightest"] == g["tightest"] and re.search(rf"осевая×\w+ {c} ", lab[(r["profile"], r["uid"])])]
            assert len(rr) == v["n"]
            pr = [float(re.search(r"π([\d.]+)", lab[(r["profile"], r["uid"])]).group(1)) for r in rr]
            t41 = [int(re.search(r"T41 (\d+)", lab[(r["profile"], r["uid"])]).group(1)) for r in rr]
            assert [min(pr), max(pr)] == v["PR"] and [min(t41), max(t41)] == v["T41"]


def test_scenarios_equal_gtu_family(S):
    code = "import json, sys; sys.path.insert(0, sys.argv[1]); import gtu_family as F; print(json.dumps(F.SCEN))"
    r = subprocess.run([sys.executable, "-c", code, GTU], capture_output=True, text=True, timeout=120)
    sc = json.loads(r.stdout.strip().splitlines()[-1])
    assert {k: {kk: float(vv) for kk, vv in v.items()} for k, v in sc.items()} == S["scenarios"]


def test_9da4_cost_from_ledger(S):
    """стоимость прогона 9da4 - простым разбором журнала (сумма по машинам)"""
    tot = 0.0
    starts, ends = {}, {}
    with open(os.path.join(GTU, "platform", "aws", "ledger.jsonl"), encoding="utf-8") as f:
        for line in f:
            if "-9da4" in line:
                d = json.loads(line)
                if d["ev"] == "launch":
                    starts[d["iid"]] = d
                if d["ev"] == "end":
                    ends[d["iid"]] = d["t_end"]
    for iid, d in starts.items():
        tot += (ends[iid] - d["t_launch"]) / 3600 * (d["spot_usd_h"] + d["ebs_usd_h"] + d["ip_usd_h"]) + d["xfer_usd"]
    assert len(starts) == 6
    assert S["funnel"]["cost_9da4"]["total_usd"] == pytest.approx(tot, abs=1e-3)
    assert round(tot, 2) == 1.09


def test_l0_convergence_numbers(S):
    d = _load(os.path.join(GTU, "funnel", "l0_aws_v3", "funnel_l0_results_KV-1_n200000.json"))
    rows = [r for r in d["convergence"]["rows"] if r["N"] <= d["n"]]
    g = S["funnel"]["have"]["l0_runs"][0]["convergence_growth"][-1]
    assert (g["new_niches"], g["niches_half"]) == (rows[-1]["new_feasible_niches_vs_half"], rows[-2]["feasible_niches"])


def test_l0_estimator_and_calib_wheels(S):
    """смета оценщика: способ проверен на v3d KV-3 (совпадение с файлом), KV-1 - та же формула с другой точкой; колёса калибровки L1 -
    прямо из файла калибровки, колёса KV-1 - из detail_top сводок"""
    es = S["funnel"]["cost_kv1_l0_estimator"]
    jl0 = _load(os.path.join(GTU, "funnel", "jobs_l0_v3d_kv3.json"))
    assert es["kv3_v3d_check"]["match"] and es["kv3_v3d_check"]["file"] == jl0["estimate"]["usd"]["total_expected"]
    k1 = es["kv1_v3d_200000"]
    assert (k1["concepts"], k1["machines"], k1["shards"]) == (200000, 6, 30)
    assert "--kv KV-1 --n 200000" in k1["merge"][0] and "l0_aws_v3d" in k1["merge"][0]
    # время на концепцию KV-1 меньше, чем KV-3 (проба v3): смета KV-1 ниже сметы KV-3 при том же N
    assert k1["total_expected_usd"] < es["kv3_v3d_check"]["file"]
    cal = _load(os.path.join(GTU, "funnel", "l1_calib_3d.json"))["wheels"]
    w = S["funnel"]["have"]["l1_calib_wheels"]
    assert w["calib_3d"]["U2_ms"] == [min(x["U2"] for x in cal), max(x["U2"] for x in cal)]
    d2 = [c["D2_m"] for p in PROFILES for r in _raw(p)["detail_top"] for c in r["compressor"] if c["type"] == "Ц"]
    assert w["kv1_detail_top"]["D2_m"] == [min(d2), max(d2)] and max(d2) < w["calib_3d"]["D2_m"][0]


def test_readme_section_matches_summary(S):
    """раздел README собран из kv1_v23_summary.json (readme --check): README не отстаёт от итога; ключевые числа раздела - из файла"""
    sys.path.insert(0, HERE)
    import kv1_v23_summary as K
    text = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()
    sec = K.readme_section(S)
    assert K.readme_apply(text, sec) == text
    assert text.count(K.README_H) == 1 and text.count("| `kv1_v23_summary.py` → ") == 1
    c = {x["role"]: x for x in S["candidates"]}["лучший КПД на клеммах"]
    assert f"{c['eff_el']:.3f}".replace(".", ",") in sec and f"`{c['uid']}`" in sec
    assert f"{S['model_point']['w0']:.1f}".replace(".", ",") + " кДж/кг" in sec


def _replayed(S):
    return [c for c in S["candidates"] if c.get("replay")]


def test_replayed_genomes_reproduce_summary(S):
    """геном повтора острова -> process_eval.evaluate в отдельном процессе с профилем сводки: КПД на тонну = числу сводки"""
    reps = _replayed(S)
    if not reps:
        pytest.skip("повторов в сводке нет")
    for c in reps:
        prof = "" if c["profile"] == "full" else c["profile"]
        code = ("import json, sys; sys.path.insert(0, sys.argv[1]); import process_eval as PE; "
                "r = PE.evaluate(json.loads(sys.argv[2]), 'KV-1'); print(json.dumps([r['feasible'], r.get('fitness'), r.get('eff_el')]))")
        env = dict(os.environ, GTU_PROCESS_PROFILE=prof)
        r = subprocess.run([sys.executable, "-c", code, HERE, json.dumps(c["replay"]["genome"])], capture_output=True, text=True,
                           timeout=600, env=env)
        feas, fit, eff = json.loads(r.stdout.strip().splitlines()[-1])
        assert feas and c["replay"]["reproduced"]
        assert fit == pytest.approx(c["kpd_per_t_file"], abs=1e-3)
        assert eff == pytest.approx(c["eff_el"], abs=1e-3)
