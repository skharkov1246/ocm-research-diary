"""Проверки kv1_v23_summary.json и раздела README: файл сводки против исходных файлов, пересчёт чисел другим способом (не кодом
скрипта), ключевые числа раздела README - из пересчёта теста, а не из итога.

  python3 -m pytest -q routes/gtu/process/test_kv1_v23_summary.py
"""
import json
import os
import re
import shutil
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
SUMMARY = os.path.join(HERE, "kv1_v23_summary.json")
README = os.path.join(HERE, "README.md")
HEAD = "### KV-1 (Saturn 20 GS): итоги процесса v2.3 и путь к расчётной точке"
PROFILES = ("simple", "simple_plus", "sc", "full")
LEDGER = os.path.join(GTU, "platform", "aws", "ledger.jsonl")
FUN = os.path.join(GTU, "funnel")


def _load(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


@pytest.fixture(scope="module")
def S():
    return _load(SUMMARY)


@pytest.fixture(scope="module")
def SEC():
    """раздел KV-1 README - от заголовка до следующего заголовка ## / ### (простым разбором, не кодом скрипта)"""
    text = open(README, encoding="utf-8").read()
    rest = text.split(HEAD, 1)[1]
    m = re.search(r"\n#{2,3} ", rest)
    return rest[:m.start()] if m else rest


def fmt(x, n):
    """число как в README: запятая, минус «−»"""
    return f"{x:.{n}f}".replace(".", ",").replace("-", "−")


def sg(x, n):
    return ("+" if x > 0 else "") + fmt(x, n)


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


def _merged(o, out):
    """uid -> слияние всех словарей с этим uid (первое не пустое значение поля), обход дерева целиком"""
    if isinstance(o, dict):
        if isinstance(o.get("uid"), str) and o.get("label"):
            e = out.setdefault(o["uid"], {})
            for k, v in o.items():
                if e.get(k) is None and v is not None:
                    e[k] = v
        for v in o.values():
            _merged(v, out)
    elif isinstance(o, list):
        for v in o:
            _merged(v, out)
    return out


def _raw(profile):
    return _load(os.path.join(HERE, f"process_aws_v23_{profile}_KV-1.json"))


def _fleet():
    return {r["variant"]: r for r in _load(os.path.join(GTU, "fleet", "gtu_fleet_saturn20.json"))["records"]}


def _scen():
    code = "import json, sys; sys.path.insert(0, sys.argv[1]); import gtu_family as F; print(json.dumps(F.SCEN))"
    r = subprocess.run([sys.executable, "-c", code, GTU], capture_output=True, text=True, timeout=120)
    sc = json.loads(r.stdout.strip().splitlines()[-1])
    return {k: {kk: float(vv) for kk, vv in v.items()} for k, v in sc.items()}


def _drive(label):
    """привод - пятая часть подписи («..., LPP кольцевая, свободная СТ, ...»)"""
    return [s.strip() for s in label.split(",")][4]


def _cool(label):
    return re.search(r"(?:осевая|радиальная)×\S+ (\S+) ", label).group(1)


# =========================================================================== строки сводок и лучшие
@pytest.mark.parametrize("profile", PROFILES)
def test_best_eff_and_fit_recomputed(S, profile):
    raw = _raw(profile)
    rows = _walk_rows(raw, {})
    mg = _merged(raw, {})
    uid_e = max(rows, key=lambda u: rows[u][0])
    uid_f = max(rows, key=lambda u: rows[u][0] / rows[u][1])
    assert uid_f == max(mg, key=lambda u: mg[u]["fit"])               # fit файла и КПД / масса выбирают одну строку
    P = S["profiles"][profile]
    assert P["best_eff"]["uid"] == uid_e and P["best_eff"]["eff_el"] == rows[uid_e][0]
    assert P["best_fit"]["uid"] == uid_f
    assert P["best_fit"]["kpd_per_t"] == mg[uid_f]["fit"]             # КПД/т - fit сводки (из неокруглённых КПД и массы)
    assert P["best_fit"]["kpd_per_t"] == pytest.approx(rows[uid_f][0] / rows[uid_f][1], rel=2e-4)
    # все строки сводки, включая pareto_parts.by_exh (recup_lane.summary_rows их не собирает)
    assert P["rows_stored"] == len(rows)


@pytest.mark.parametrize("profile", PROFILES)
def test_pareto_front_nondominated(S, profile):
    rows = _walk_rows(_raw(profile), {})
    front = S["profiles"][profile]["pareto_eff_mass"]
    ids = {r["uid"] for r in front}
    for u, (e, m, _) in rows.items():
        dominated = any((e2 >= e and m2 <= m) and (e2 > e or m2 < m) for (e2, m2, _) in rows.values())
        assert (u in ids) == (not dominated), u


def test_profile_table_in_readme(S, SEC):
    """строки таблицы профилей README - из сырых сводок: оценок, строк, лучшая КПД/т (fit файла)"""
    for p in PROFILES:
        raw = _raw(p)
        rows = _walk_rows(raw, {})
        mg = _merged(raw, {})
        uf = max(mg, key=lambda u: mg[u]["fit"])
        row = next(ln for ln in SEC.splitlines() if ln.startswith(f"| {p} |"))
        cells = [c.strip() for c in row.strip("|").split("|")]
        assert cells[1] == f"{raw['evals']:,}".replace(",", " ") and cells[4] == str(len(rows))
        assert cells[5] == f"{fmt(mg[uf]['eff'], 3)}, {fmt(mg[uf]['mass'], 4)}, {fmt(mg[uf]['fit'], 3)}, {mg[uf]['trl']}"


# =========================================================================== кандидаты
def _allrows():
    out = {}
    for p in PROFILES:
        for u, v in _merged(_raw(p), {}).items():
            if v.get("eff") is not None or v.get("eff_el") is not None:
                out[(p, u)] = v
    return out


def _cool_order():
    """порядок классов охлаждения - опции гена cool в process_space.py (разбор исходника); K2 - сразу после K"""
    src = open(os.path.join(HERE, "process_space.py"), encoding="utf-8").read()
    opts = json.loads(re.search(r'id="cool", kind="cat", opts=(\[[^\]]*\])', src).group(1))
    return lambda c: (opts.index(c[0]), len(c))


def test_candidates_match_files(S, SEC):
    roles = [c["role"] for c in S["candidates"]]
    assert roles == ["лучший КПД на клеммах", "лучший КПД на тонну", "самый консервативный по TRL"]
    allr = _allrows()
    eff = {k: v.get("eff", v.get("eff_el")) for k, v in allr.items()}
    e_best = max(allr, key=lambda k: eff[k])
    f_best = max(allr, key=lambda k: allr[k]["fit"])
    c1, c2, c3 = S["candidates"]
    assert (c1["profile"], c1["uid"]) == e_best and (c2["profile"], c2["uid"]) == f_best
    # консервативный: TRL max -> самый узкий профиль -> класс охлаждения (порядок гена) -> без флага ползучести -> fit
    trl_max = max(v.get("trl") or 0 for v in allr.values())
    co = _cool_order()
    crk = {False: 0, None: 1, True: 2}
    c3_exp = min((k for k, v in allr.items() if v.get("trl") == trl_max),
                 key=lambda k: (PROFILES.index(k[0]), co(_cool(allr[k]["label"])), crk[allr[k].get("creep")], -allr[k]["fit"]))
    assert (c3["profile"], c3["uid"]) == c3_exp and c3["trl"] == trl_max
    assert f"4. Расчётная точка первого образца — `{c3_exp[1]}`" in SEC
    gs = _fleet()["GS"]
    for c in S["candidates"]:
        v = allr[(c["profile"], c["uid"])]
        assert (c["eff_el"], c["mass_t"], c["kpd_per_t"]) == (v.get("eff", v.get("eff_el")), v.get("mass", v.get("mass_t")), v["fit"])
        assert c["vs_passport"]["eff_pp"] == pytest.approx(c["eff_el"] - gs["eff_pct"], abs=1e-3)
        fuel = 100 * (gs["eff_pct"] / c["eff_el"] - 1)                 # топливо при той же мощности: КПД паспорта / КПД строки
        assert c["vs_passport"]["fuel_same_power_pct"] == pytest.approx(fuel, abs=0.006)
        assert f"- {c['role']} — " in SEC and f"Топливо {sg(fuel, 1)} %." in SEC.split(f"- {c['role']} — ", 1)[1].split("\n")[0]
        n = c.get("n_rpm") or c["detail"]["n_rpm"]
        assert c["vs_passport"]["n_rpm_vs_turbine_max_rpm"] == pytest.approx(n / gs["extra"]["turbine_max_rpm"], abs=1e-4)
        row = next(ln for ln in SEC.splitlines() if ln.startswith(f"| {c['role']} |"))
        assert f"| {fmt(v['fit'], 3)} | {c['trl']} |" in row
    assert f"топливо {sg(100 * (gs['eff_pct'] / c1['eff_el'] - 1), 1)} %" in SEC


def test_trl_limiting_from_items(S, SEC):
    """что ограничивает TRL кандидата - пункты trl_items, равные его TRL (у лучшего КПД/т: камера RDC, а не печать - у неё TRL 4)"""
    c2 = S["candidates"][1]
    items = next(x for x in _raw(c2["profile"])["detail_top"] if x["uid"] == c2["uid"])["trl_items"]
    low = {x["tech"] for x in items if x["trl"] == c2["trl"]}
    assert low and all("печать" not in t for t in low)
    assert all(any(t.split(": ")[-1].upper() in s.upper() for s in c2["trl_limiting"]) for t in low)
    assert f"`{c2['uid']}` (TRL {c2['trl']}: {', '.join(c2['trl_limiting'])})" in SEC and "печать" not in ", ".join(c2["trl_limiting"])


# =========================================================================== паспорт и пакет
def test_passport_point_and_package(S, SEC):
    fl = _fleet()
    gs = fl["GS"]
    assert (gs["power_kW"], gs["eff_pct"], gs["exh_flow_kg_s"], gs["exh_temp_C"]) == (1210, 24.3, 6.54, 505)
    mp = S["model_point"]
    assert mp["G0_air"] == round(gs["exh_flow_kg_s"] / 1.017, 2)          # воздух = выхлоп / (1 + FAR), FAR 0,017
    assert mp["W_exh0"] == gs["exh_flow_kg_s"] and mp["EGT0"] == gs["exh_temp_C"]
    # приросты строк detail_top: воздух строки (G сводки) против точки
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
    # потери тракта (навык gtu-dropin, разд. 5): вход - квадрат расхода, выхлоп - квадрат расхода выхлопа × отношение температур
    g_pub = gs["extra"]["inlet_airflow_kg_s"]
    assert g_pub == 5.8
    for r in S["package_detail_top"]["rows"]:
        G1 = mp["G0_air"] * (1 + r["dG_pct"] / 100)
        W1 = mp["W_exh0"] * (1 + r["dWexh_pct"] / 100)
        t1 = mp["EGT0"] + r["dEGT"]
        assert r["dp_inlet_x"] == pytest.approx((G1 / mp["G0_air"]) ** 2, abs=1e-3)
        assert r["dp_exhaust_x"] == pytest.approx((W1 / mp["W_exh0"]) ** 2 * (t1 + 273.15) / (mp["EGT0"] + 273.15), abs=1e-3)
        assert r["dG_pct_inlet_pub"] == pytest.approx(100 * (G1 / g_pub - 1), abs=0.01)    # к опубликованному входу 5,8, а не к G0
        ok_soft = max(r["dG_pct"], r["dWexh_pct"]) <= 20 and r["dEGT"] <= 100
        assert ok_soft == (r["tightest"] in ("строгий", "базовый", "мягкий"))


def test_pass_counts_per_scenario(S, SEC):
    """сколько строк detail_top проходит каждый сценарий - прямой подсчёт по порогам gtu_family.SCEN (к G0 и к входу 5,8 кг/с)"""
    sc = _scen()
    pk = S["package_detail_top"]
    rows = pk["rows"]
    assert len(rows) == pk["n"] == sum(len(_raw(p)["detail_top"]) for p in PROFILES)
    cnt = {k: sum(1 for r in rows if max(r["dG_pct"], r["dWexh_pct"]) <= 100 * v["alpha"] + 1e-9 and r["dEGT"] <= v["dT"] + 1e-9)
           for k, v in sc.items()}
    cnt_pub = {k: sum(1 for r in rows if max(r["dG_pct_inlet_pub"], r["dWexh_pct"]) <= 100 * v["alpha"] + 1e-9 and r["dEGT"] <= v["dT"] + 1e-9)
               for k, v in sc.items()}
    assert pk["pass_counts"] == cnt and pk["pass_counts_inlet_pub"] == cnt_pub
    for k, v in sc.items():
        assert f"{k} ({sg(100 * v['alpha'], 0) if v['alpha'] else '0'} %, {sg(v['dT'], 0)} °C) — {cnt[k]}" in SEC
    assert (f"строгий сценарий проходят {cnt_pub['строгий']} из {len(rows)} вместо {cnt['строгий']} (базовый — {cnt_pub['базовый']}, "
            f"мягкий — {cnt_pub['мягкий']})") in SEC
    assert f"к 5,8 кг/с строгий сценарий проходят {cnt_pub['строгий']} из {len(rows)}, а не {cnt['строгий']}" in SEC
    # группы выхлопа: π и T41 - из подписи строки detail_top
    lab = {(p, r["uid"]): r["label"] for p in PROFILES for r in _raw(p)["detail_top"]}
    assert sum(g["n"] for g in pk["egt_groups"]) == len(rows) == len(lab)
    for g in pk["egt_groups"]:
        for c, v in g["cool"].items():
            rr = [r for r in rows if r["tightest"] == g["tightest"] and _cool(lab[(r["profile"], r["uid"])]) == c]
            assert len(rr) == v["n"]
            pr = [float(re.search(r"π([\d.]+)", lab[(r["profile"], r["uid"])]).group(1)) for r in rr]
            t41 = [int(re.search(r"T41 (\d+)", lab[(r["profile"], r["uid"])]).group(1)) for r in rr]
            assert [min(pr), max(pr)] == v["PR"] and [min(t41), max(t41)] == v["T41"]


def test_scenarios_equal_gtu_family(S):
    assert _scen() == S["scenarios"]


def _mid_replay(rp, mp):
    """воздух, выхлоп и его температура повтора - точные величины оценщика (detail.flow_exact); каждая обязана лежать в пересечении
    интервалов округления записи оценщика (flow_record: 4, 4 и 2 знака), interface (3, 3 и 1 знак) и приростов interface к точке
    пакета (2, 2 и 1 знак) и округляться в каждое из этих полей; свой расчёт теста"""
    rec, it, ex = rp["detail"]["flow_record"], rp["detail"]["interface"], rp["detail"]["flow_exact"]

    def inside(x, *iv):
        lo, hi = max(a for a, _ in iv), min(b for _, b in iv)
        assert lo <= x <= hi, (x, iv)
        return x
    pm = lambda v, h: (v - h, v + h)          # noqa: E731
    G = inside(ex["G_air"], pm(rec["G_air"], 5e-5), pm(it["G_air"], 5e-4), tuple(mp["G0_air"] * (1 + x / 100) for x in pm(it["dG_pct"], 5e-3)))
    W = inside(ex["W_exh"], pm(rec["W_exh"], 5e-5), pm(it["W_exh"], 5e-4), tuple(mp["W_exh0"] * (1 + x / 100) for x in pm(it["dWexh_pct"], 5e-3)))
    T = inside(ex["EGT_C"], pm(rec["EGT_C"], 5e-3), pm(it["EGT_C"], 5e-2), tuple(mp["EGT0"] + x for x in pm(it["dEGT"], 5e-2)))
    assert (round(G, 4), round(W, 4), round(T, 2)) == (rec["G_air"], rec["W_exh"], rec["EGT_C"])
    assert (round(G, 3), round(W, 3), round(T, 1)) == (it["G_air"], it["W_exh"], it["EGT_C"])
    assert (round(100 * (G / mp["G0_air"] - 1), 2), round(100 * (W / mp["W_exh0"] - 1), 2), round(T - mp["EGT0"], 1)) == \
        (it["dG_pct"], it["dWexh_pct"], it["dEGT"])
    return G, W, T


def test_exact_flow_machinery():
    """точные величины повтора: _RoundLog пишет аргументы round модуля и возвращает модулю прежнее имя; flow_exact берёт число, округлённое
    и в запись (4, 4, 2 знака), и в interface (3, 3, 1) - одно; нет или не одно - SystemExit; exact_bounds - только внутри интервала"""
    import types
    sys.path.insert(0, HERE)
    import kv1_v23_summary as K
    mod = types.ModuleType("m")
    exec("def f(G, W, T):\n    return round(G, 4), round(W, 4), round(T, 2), round(G, 3), round(W, 3), round(T, 1), round(G * 2.0, 4)", mod.__dict__)
    with K._RoundLog(mod) as lg:
        r = mod.f(5.1153646, 5.0942233, 218.0602827)
    assert "round" not in mod.__dict__ and r == (5.1154, 5.0942, 218.06, 5.115, 5.094, 218.1, 10.2307) and len(lg.calls) == 7
    rec, it = dict(G_air=r[0], W_exh=r[1], EGT_C=r[2]), dict(G_air=r[3], W_exh=r[4], EGT_C=r[5])
    assert K.flow_exact(lg.calls, rec, it) == dict(G_air=5.1153646, W_exh=5.0942233, EGT_C=218.0602827)
    with pytest.raises(SystemExit, match="однозначно"):                   # interface без того же числа
        K.flow_exact(lg.calls, rec, dict(it, G_air=5.116))
    with pytest.raises(SystemExit, match="однозначно"):                   # два разных числа с теми же округлениями
        K.flow_exact(lg.calls + [(5.1153647, 4, 5.1154), (5.1153647, 3, 5.115)], rec, it)
    fb = dict(G=[5.11535, 5.115386], W=[5.09415, 5.09425], T=[218.055, 218.065])
    assert K.exact_bounds(fb, dict(G_air=5.1153646, W_exh=5.0942233, EGT_C=218.0602827))["G"] == [5.1153646, 5.1153646]
    for k, x in (("G_air", 5.1154), ("W_exh", 5.0944), ("EGT_C", 218.07)):
        with pytest.raises(SystemExit, match="вне интервала"):
            K.exact_bounds(fb, dict(dict(G_air=5.1153646, W_exh=5.0942233, EGT_C=218.0602827), **{k: x}))


def test_replay_exact_checked_against_record(tmp_path, S):
    """точная величина повтора сверяется с интервалом записи оценщика (flow_record, 4 знака), а не только с interface: число внутри
    interface (3 знака) и приростов (2 знака), но вне записи - summary отказывает"""
    sys.path.insert(0, HERE)
    import kv1_v23_summary as K
    mp, uid = S["model_point"], S["candidates"][0]["uid"]
    f = next(os.path.join(HERE, "kv1_replay", n) for n in sorted(os.listdir(os.path.join(HERE, "kv1_replay"))) if uid.replace(":", "_") in n)
    r = _load(f)
    rec, it = r["detail"]["flow_record"], r["detail"]["interface"]
    x = rec["G_air"] - 5e-5 - 1e-5                                          # чуть ниже интервала записи
    lo = max(it["G_air"] - 5e-4, mp["G0_air"] * (1 + (it["dG_pct"] - 5e-3) / 100))
    hi = min(it["G_air"] + 5e-4, mp["G0_air"] * (1 + (it["dG_pct"] + 5e-3) / 100))
    assert lo < x < hi                                                      # внутри interface и приростов
    r["detail"]["flow_exact"]["G_air"] = x
    bad = tmp_path / os.path.basename(f)
    bad.write_text(json.dumps(r, ensure_ascii=False), encoding="utf-8")
    other = [os.path.join(HERE, "kv1_replay", n) for n in sorted(os.listdir(os.path.join(HERE, "kv1_replay"))) if uid.replace(":", "_") not in n]
    with pytest.raises(SystemExit, match="вне интервала"):
        K.build([str(bad)] + other)


def test_replay_package_from_replay_detail(S, SEC):
    """у кандидатов с повтором острова пакет посчитан по записи повтора (запись оценщика и interface - пересечение интервалов
    округления, середина), а не по строке сводки; текст README - одно округление этой середины"""
    sc = _scen()
    mp = S["model_point"]
    g_pub = _fleet()["GS"]["extra"]["inlet_airflow_kg_s"]
    reps = {}
    for f in os.listdir(os.path.join(HERE, "kv1_replay")):
        r = _load(os.path.join(HERE, "kv1_replay", f))
        reps[r["uid"]] = r
    done, V = 0, {}
    for c in S["candidates"]:
        if c["uid"] not in reps:
            assert not c.get("replay")
            continue
        G, W, T = V[c["uid"]] = _mid_replay(reps[c["uid"]], mp)
        pk = c["package"]
        dG, dW, dT = 100 * (G / mp["G0_air"] - 1), 100 * (W / mp["W_exh0"] - 1), T - mp["EGT0"]
        assert (pk["G_air"], pk["W_exh"], pk["EGT_C"]) == (round(G, 4), round(W, 4), round(T, 2))
        assert (pk["dG_pct"], pk["dWexh_pct"], pk["dEGT"]) == (round(dG, 2), round(dW, 2), round(dT, 1))
        assert pk["dp_inlet_x"] == round((G / mp["G0_air"]) ** 2, 3)
        ok = [k for k in ("строгий", "базовый", "мягкий") if max(dG, dW) <= 100 * sc[k]["alpha"] + 1e-9 and dT <= sc[k]["dT"] + 1e-9]
        assert pk["tightest"] == (ok[0] if ok else "не проходит")
        dGa = 100 * (G / g_pub - 1)
        ok_a = [k for k in ("строгий", "базовый", "мягкий") if max(dGa, dW) <= 100 * sc[k]["alpha"] + 1e-9 and dT <= sc[k]["dT"] + 1e-9]
        assert pk["inlet_pub"]["tightest"] == (ok_a[0] if ok_a else "не проходит")
        assert pk["inlet_pub"]["dG_pct"] == round(dGa, 2) and pk["inlet_pub"]["dp_inlet_x"] == round((G / g_pub) ** 2, 3)
        assert c["detail"]["package"]["inlet_pub"]["dG_pct"] == round(dGa, 2)
        # текст README - одно округление середины (не округление округлённых до 0,01 чисел итога)
        para = SEC.split(f"Повтор острова `{c['uid']}`", 1)[1].split("\n")[0]
        assert (f"воздух {fmt(G, 3)} кг/с ({sg(dG, 1)} %), выхлоп {fmt(W, 3)} кг/с ({sg(dW, 1)} %) при "
                f"{fmt(T, 1)} °C ({sg(dT, 1)} °C), сценарий — {pk['tightest']}, к входу 5,8 кг/с — {pk['inlet_pub']['tightest']}") in para
        row = next(ln for ln in SEC.splitlines() if ln.startswith(f"| {c['role']} |"))
        assert row.endswith(f"| {sg(dG, 1)} % / {sg(dW, 1)} % / {sg(dT, 1)} °C | {pk['tightest']} |")
        done += 1
    assert done == 2
    ce, cc = S["candidates"][0], S["candidates"][2]
    (Ge, _, Te), (Gc, _, _) = V[ce["uid"]], V[cc["uid"]]
    # лучший КПД: воздух −20,4 % (запись 5,1154, interface −20,45 % - пересечение −20,4456…−20,445 %), не −20,5 - округление −20,45
    assert sg(100 * (Ge / mp["G0_air"] - 1), 1) == "−20,4" and ce["package"]["dG_pct"] == -20.45
    assert (f"повтор острова — воздух {sg(100 * (Ge / mp['G0_air'] - 1), 1)} %, выхлоп {fmt(Te, 0)} °C "
            f"({sg(Te - mp['EGT0'], 0)} °C), сценарий {ce['package']['tightest']}") in SEC
    assert (f"Повтор острова: воздух {sg(100 * (Gc / mp['G0_air'] - 1), 1)} % к G0 (к опубликованным 5,8 кг/с — "
            f"{sg(100 * (Gc / g_pub - 1), 1)} %)") in SEC
    # консервативная точка к 5,8 кг/с: точное 14,885…% - 14,89 (середина интервала записи дала бы 14,88: интервал 14,8836…14,8853)
    assert cc["package"]["inlet_pub"]["dG_pct"] == 14.89 and 14.885 < 100 * (Gc / g_pub - 1) < 14.8855
    # «−20,5» - только в оговорке о границе округления G0 (к неокруглённому G0), не как воздух к G0 слота
    assert SEC.count("−20,5") == SEC.count("(−20,4 → −20,5 %") == 1


# =========================================================================== фронт: использование тепла выхлопа
def test_pareto_heat_use_groups(S, SEC):
    """группы фронта по использованию тепла выхлопа: подготовка топлива - варианты blocks/fuel.OPTIONS, которые берут тепло или газ
    выхлопа (их название), а не правило скрипта; рекуператор - «Р 0.xx», IBC; группа - старший способ"""
    code = ("import json, sys; sys.path.insert(0, sys.argv[1]); from blocks import fuel as F; "
            "print(json.dumps({k: v['name'] for k, v in F.OPTIONS.items()}, ensure_ascii=False))")
    r = subprocess.run([sys.executable, "-c", code, HERE], capture_output=True, text=True, timeout=120)
    opts = json.loads(r.stdout.strip().splitlines()[-1])
    fuel_exh = [k for k, v in opts.items() if k != "нет" and "выхлоп" in v]
    assert set(fuel_exh) == set(opts) - {"нет"}

    def uses(label):
        tok = [s.strip() for s in label.split(",")]
        u = set()
        for t in tok:
            if re.match(r"Р 0\.\d+", t):
                u.add("рекуператор")
            if t == "IBC":
                u.add("IBC")
            for k in fuel_exh:
                if t == k or t.startswith(k + " "):
                    u.add(k)
        return u
    order = ["рекуператор", "IBC", "паровой риформинг", "сухой риформинг", "подогрев"]
    front = S["pareto_all"]
    want = {}
    for p in front:
        u = uses(p["label"])
        g = next((k for k in order if k in u), "нет")
        assert p["heat_use"] == g and set(p["heat_uses"]) == u, p["uid"]
        want.setdefault(g, []).append(p)
    G = {g["heat_use"]: g for g in S["pareto_groups"]}
    assert set(G) == set(want)
    for g, pts in want.items():
        assert G[g]["n"] == len(pts) and G[g]["mass_t"] == [min(x["mass_t"] for x in pts), max(x["mass_t"] for x in pts)]
        also = {}
        for x in pts:
            for k in uses(x["label"]) - {g}:
                also[k] = also.get(k, 0) + 1
        assert dict(G[g]["also"]) == also
        assert f"{G[g]['name']} — {len(pts)} " in SEC
    # точки с подогревом топлива выхлопом не в группе «без утилизации»
    assert all(not uses(x["label"]) for x in want.get("нет", []))
    assert any("подогрев" in uses(x["label"]) for x in front)


# =========================================================================== исполнение MD
def test_md_rule_and_best(S, SEC):
    """MD (приводной пакет): жёсткие правила blocks/shaft - быстроходный и прямой запрещены; лучшие - только со свободной СТ"""
    code = ("import json, sys; sys.path.insert(0, sys.argv[1]); from blocks import shaft as B; "
            "print(json.dumps({d: [x['code'] for x in B.static_rules(dict(shaft=dict(drive=d), build=dict(cores=1)), dict(variant='привод')) "
            "if x['hard'] and not x['ok']] for d in ('прямой', 'свободная СТ', 'быстроходный')}, ensure_ascii=False))")
    r = subprocess.run([sys.executable, "-c", code, HERE], capture_output=True, text=True, timeout=120)
    rej = json.loads(r.stdout.strip().splitlines()[-1])
    assert rej == {"прямой": ["single_shaft_md"], "свободная СТ": [], "быстроходный": ["hs_generator_only"]}
    drops = {}
    for p in PROFILES:
        mg = _merged(_raw(p), {})
        ok = {u: v for u, v in mg.items() if v.get("eff") is not None and _drive(v["label"]) == "свободная СТ"}
        uf = max(ok, key=lambda u: ok[u]["fit"])
        ue = max(ok, key=lambda u: ok[u]["eff"])
        P = S["profiles"][p]
        assert P["md_rule"]["drives"] == ["свободная СТ"]
        assert P["best_fit_md"]["uid"] == uf and P["best_eff_md"]["uid"] == ue
        assert P["best_eff_md"]["scheme"]["drive"] == "свободная СТ"
        uall = max(mg, key=lambda u: mg[u]["fit"])
        drops[p] = 100 * (ok[uf]["fit"] / mg[uall]["fit"] - 1)
        assert f"{p} `{uf}` {fmt(ok[uf]['eff'], 3)} % при {fmt(ok[uf]['mass'], 4)} т ({fmt(ok[uf]['fit'], 3)} %/т" in SEC
    assert ", ".join(f"{fmt(-v, 1)} % ({p})" for p, v in drops.items()) in SEC
    assert "у прямого привода" not in SEC and "оценка: строки посчитаны к точке генератора GS" in SEC


# =========================================================================== прежние прогоны
def test_earlier_runs_from_files(S, SEC):
    names = {"v1 full": "process_aws_KV-1.json", "v1 simple": "process_aws_simple_KV-1.json",
             "v1 simple_plus": "process_aws_simple_plus_KV-1.json", "v2 full": "process_aws_v2_full_KV-1.json",
             "v2 simple": "process_aws_v2_simple_KV-1.json", "v2 simple_plus": "process_aws_v2_simple_plus_KV-1.json"}
    assert list(S["earlier_runs"]) == list(names)
    for k, f in names.items():
        d = _load(os.path.join(HERE, f))
        b = d["best"]
        rows = _walk_rows(d, {})
        ue = max(rows, key=lambda u: rows[u][0])
        mg = _merged(d, {})
        E = S["earlier_runs"][k]
        assert (E["best_fit"]["uid"], E["best_fit"]["kpd_per_t"], E["best_fit"]["eff_el"], E["best_fit"]["mass_t"]) == \
            (b["uid"], b["fit"], b["eff"], b["mass"])
        assert (E["best_eff_stored"]["uid"], E["best_eff_stored"]["eff_el"], E["best_eff_stored"]["mass_t"]) == (ue, rows[ue][0], rows[ue][1])
        assert (f"| {k} (`{f}`) | {d['evals']:,} | ".replace(",", " ") + f"{fmt(b['eff'], 3)}, {fmt(b['mass'], 4)}, {fmt(b['fit'], 3)}, {b['trl']} | "
                f"{fmt(rows[ue][0], 3)}, {fmt(rows[ue][1], 4)}, {mg[ue].get('trl')} |") in SEC


# =========================================================================== стоимость L0
def _ledger_run(suffix):
    starts, ends = {}, {}
    with open(LEDGER, encoding="utf-8") as f:
        for line in f:
            if suffix in line:
                d = json.loads(line)
                if d["ev"] == "launch":
                    starts[d["iid"]] = d
                if d["ev"] == "end":
                    ends[d["iid"]] = d["t_end"]
    return starts, ends


def _l0_elapsed(rel):
    return sum(c["elapsed_s"] for c in _load(os.path.join(FUN, rel))["timing"]["calls"])


@pytest.mark.parametrize("suffix,key,total", [("9da4", "cost_9da4", 1.09), ("c112", "cost_c112", 1.46)])
def test_run_cost_from_ledger(S, suffix, key, total):
    """стоимость прогонов 9da4 (L0 v3d KV-3) и c112 (L0 v3e KV-3) - простым разбором журнала: по машинам (диск в цене машины - до
    4-го знака) и в сумме"""
    starts, ends = _ledger_run("-" + suffix)
    assert len(starts) == 6 and set(ends) == set(starts)
    M = {m["job"]: m for m in S["funnel"][key]["machines"]}
    comp = xfer = 0.0
    for iid, d in starts.items():
        h = (ends[iid] - d["t_launch"]) / 3600
        c = h * (d["spot_usd_h"] + d["ebs_usd_h"] + d["ip_usd_h"])
        assert M[d["job"]]["usd"] == round(c, 4) and round(h * (d["spot_usd_h"] + d["ip_usd_h"]), 4) != round(c, 4)
        comp += c
        xfer += d["xfer_usd"]
    C = S["funnel"][key]
    assert C["compute_disk_ip_usd"] == round(comp, 3) and C["transfer_usd"] == round(xfer, 3)
    assert C["total_usd"] == pytest.approx(comp + xfer, abs=1e-3) and round(comp + xfer, 2) == total


def test_kv1_l0_cost_estimates(S, SEC):
    """четыре способа сметы L0 KV-1 N 200 000 - пересчёт по журналу и итогам L0, а не кодом скрипта"""
    def run(suffix):
        st, en = _ledger_run(suffix)
        mins = sum((en[i] - d["t_launch"]) / 60 for i, d in st.items())
        usd = sum((en[i] - d["t_launch"]) / 3600 * (d["spot_usd_h"] + d["ebs_usd_h"] + d["ip_usd_h"]) for i, d in st.items())
        return mins, usd, sum(d["xfer_usd"] for d in st.values()), st
    F = S["funnel"]
    # (2) 9da4 в масштабе: счёт KV-1 / KV-3 прогона v3c (настенное время частей)
    m9, u9, x9, _ = run("-9da4")
    ratio = _l0_elapsed("l0_aws_v3c/funnel_l0_results_KV-1_n200000.json") / _l0_elapsed("l0_aws_v3c/funnel_l0_results_KV-3_n200000.json")
    comp9 = _l0_elapsed("l0_aws_v3d/funnel_l0_results_KV-3_n200000.json") / 60
    kv1_min = (m9 - comp9) + comp9 * ratio
    kv1_usd = kv1_min * u9 / m9
    E = F["cost_kv1_l0_estimate"]
    assert ratio < 1 and E["ratio_kv1_kv3_v3c"] == pytest.approx(ratio, abs=1e-4)
    assert E["kv1_machine_min"] == pytest.approx(kv1_min, abs=0.02) and E["kv1_compute_disk_ip_usd"] == pytest.approx(kv1_usd, abs=6e-4)
    assert f"машинное время KV-1 {fmt(kv1_min, 1)} мин" in SEC and f"{fmt(round(kv1_usd, 3), 3)} долл. (3) Аналог" in SEC
    # (3) c112 в масштабе: прогон v3e KV-3 (код плана), счёт - настенное время частей его итога, то же отношение v3c
    mE, uE, xE, stE = run("-c112")
    assert len(stE) == 6 and all(d["job"].startswith("l0-v3e-m") for d in stE.values())
    compE = _l0_elapsed("l0_aws_v3e/funnel_l0_results_KV-3_n200000.json") / 60
    kE_min = (mE - compE) + compE * ratio
    kE_usd = kE_min * uE / mE
    EE = F["cost_kv1_l0_from_c112"]
    assert EE["kv1_machine_min"] == pytest.approx(kE_min, abs=0.02) and EE["kv1_compute_disk_ip_usd"] == pytest.approx(kE_usd, abs=6e-4)
    assert EE["kv1_transfer_usd"] == pytest.approx(xE, abs=1e-9) == 1.2
    assert (f"с тем же отношением KV-1 / KV-3 — {fmt(kE_min, 1)} мин (подготовка {fmt(mE - compE, 1)} мин — как у c112), "
            f"{fmt(round(kE_usd, 3), 3)} долл. (4) Оценщик") in SEC
    # оценщик против факта того же файла задач (v3e KV-3): смета файла / машины + диск + IPv4 c112
    f3 = _load(os.path.join(FUN, "jobs_l0_v3e_kv3.json"))["estimate"]["usd"]["total_expected"]
    assert F["cost_kv1_l0_estimator"]["kv3_v3e_fact"]["compute_disk_ip_usd"] == round(uE, 3)
    assert f"дал {fmt(f3, 3)} долл. против {fmt(round(uE, 3), 3)} фактических у c112 (тот же файл задач) — в {fmt(f3 / round(uE, 3), 1)} раза" in SEC
    # (1) прямой прогон KV-1 09d9 (N 400 000): счёт вдвое меньше при N 200 000
    m0, u0, x0, st0 = run("-09d9")
    assert len(st0) == 6 and all(d["job"].startswith("l0-v3-kv1-n400000") for d in st0.values())
    comp0 = _l0_elapsed("l0_aws_v3/funnel_l0_results_KV-1_n400000.json") / 60
    k0_min = (m0 - comp0) + comp0 / 2
    k0_usd = k0_min * u0 / m0
    E0 = F["cost_kv1_l0_from_09d9"]
    assert E0["kv1_machine_min"] == pytest.approx(k0_min, abs=0.02) and E0["kv1_compute_disk_ip_usd"] == pytest.approx(k0_usd, abs=6e-4)
    assert E0["transfer_usd_09d9"] == pytest.approx(x0, abs=1e-9) == 1.2
    assert f"{fmt(k0_min, 1)} машино-мин, {fmt(round(k0_usd, 3), 3)} долл." in SEC
    # передача: 0,2 на машину вне us-east-1 -> до 1,2 на 6 машин; диапазон итога
    T = F["cost_transfer"]
    assert T["max_usd"] == pytest.approx(6 * 0.2) and x9 == pytest.approx(0.8)
    est = F["cost_kv1_l0_estimator"]["kv1_v3e_200000"]["total_expected_usd"]
    lo, hi = min(kv1_usd, k0_usd, kE_usd, est), max(kv1_usd, k0_usd, kE_usd, est)
    R = F["cost_kv1_l0_range"]
    assert R["no_transfer_usd"] == [pytest.approx(lo, abs=6e-4), pytest.approx(hi, abs=6e-4)]
    assert R["with_transfer_usd"][1] == pytest.approx(hi + 1.2, abs=1e-3)
    assert f"с передачей — до {fmt(hi + 1.2, 2)} долл." in SEC and f"без передачи {fmt(round(lo, 3), 3)}–" in SEC


def test_l0_convergence_numbers(S):
    d = _load(os.path.join(FUN, "l0_aws_v3", "funnel_l0_results_KV-1_n200000.json"))
    rows = [r for r in d["convergence"]["rows"] if r["N"] <= d["n"]]
    g = S["funnel"]["have"]["l0_runs"][0]["convergence_growth"][-1]
    assert (g["new_niches"], g["niches_half"]) == (rows[-1]["new_feasible_niches_vs_half"], rows[-2]["feasible_niches"])


def test_l0_estimator_and_calib_wheels(S, SEC):
    """смета оценщика: способ проверен на v3e KV-3 (совпадение с файлом задач, собранным на текущем коде уровня 0), KV-1 - та же
    формула с другой точкой; колёса калибровки L1 - прямо из файла калибровки, колёса KV-1 - из detail_top сводок"""
    es = S["funnel"]["cost_kv1_l0_estimator"]
    jl0 = _load(os.path.join(FUN, "jobs_l0_v3e_kv3.json"))
    assert es["kv3_v3e_check"]["match"] and es["kv3_v3e_check"]["file"] == jl0["estimate"]["usd"]["total_expected"]
    assert jl0["input"]["l0_code_sha"] == S["funnel"]["have"]["l0_code_sha_now"]
    k1 = es["kv1_v3e_200000"]
    assert (k1["concepts"], k1["machines"], k1["shards"]) == (200000, 6, 30)
    assert "--kv KV-1 --n 200000" in k1["merge"][0] and "--out-dir routes/gtu/funnel/l0_aws_v3e " in k1["merge"][0]
    assert k1["total_expected_usd"] < es["kv3_v3e_check"]["file"]
    cal = _load(os.path.join(FUN, "l1_calib_3d.json"))["wheels"]
    w = S["funnel"]["have"]["l1_calib_wheels"]
    assert w["calib_3d"]["U2_ms"] == [min(x["U2"] for x in cal), max(x["U2"] for x in cal)]
    d2 = [c["D2_m"] for p in PROFILES for r in _raw(p)["detail_top"] for c in r["compressor"] if c["type"] == "Ц"]
    u2 = [c["U2_ms"] for p in PROFILES for r in _raw(p)["detail_top"] for c in r["compressor"] if c["type"] == "Ц"]
    assert w["kv1_detail_top"]["D2_m"] == [min(d2), max(d2)] and max(d2) < w["calib_3d"]["D2_m"][0]
    # окружная скорость: верх KV-1 не выше калибровки, низ ниже её нижнего края - так и в тексте
    cu = [min(x["U2"] for x in cal), max(x["U2"] for x in cal)]
    assert max(u2) <= cu[1] and min(u2) < cu[0]
    assert f"низ ниже её нижнего края ({min(u2):.0f} < {cu[0]:.0f})" in SEC


def test_l0_code_sha_current(S):
    """отпечаток кода L0 в сводке = текущему коду = PLAN_CODE_SHA плана воронки (код L0 изменился - summary откажет: обновить план
    воронки и PLAN_CODE_SHA, затем summary и readme)"""
    code = "import sys; sys.path.insert(0, sys.argv[1]); import funnel_l0 as L; print(L.code_sha())"
    r = subprocess.run([sys.executable, "-c", code, FUN], capture_output=True, text=True, timeout=120)
    plan = re.search(r'^PLAN_CODE_SHA = "([0-9a-f]+)"', open(os.path.join(HERE, "kv1_v23_summary.py"), encoding="utf-8").read(), re.M).group(1)
    assert S["funnel"]["have"]["l0_code_sha_now"] == r.stdout.strip().splitlines()[-1] == plan, \
        "код L0 изменился: обновить план воронки и PLAN_CODE_SHA, затем python3 kv1_v23_summary.py summary && python3 kv1_v23_summary.py readme"


def test_funnel_plan_guards(tmp_path, monkeypatch):
    """план воронки не переживает смену состояния: другой код L0; v3e KV-3 не посчитан (нет итогов или отбора, нет конца машины или
    прогона в журнале, исход машины не done, итоги не на коде плана); файла задач L1 v3.6 нет, он собран не на отборе v3e KV-3 (вход,
    записи, M, машины) или вход L1 v3.6 отклонён (прогон и итоги L1 v3.6 - test_l1_v36_ledger_guards и test_l1_v36_results_guards); нет
    статуса «применено» отложенных патчей - summary отказывает (обновить план), а не пишет устаревший текст"""
    sys.path.insert(0, HERE)
    import kv1_v23_summary as K
    monkeypatch.setattr(K, "PLAN_CODE_SHA", "0" * 16)
    with pytest.raises(SystemExit, match="код L0 изменился"):
        K.funnel_plan({})
    monkeypatch.undo()
    st = K.v3e_run_status()
    assert st["status"] == "посчитан" and st["machines"] == 6 and st["select"]["n"] == st["results"]["selected"] == 3841
    for attr in ("V3E_KV3_RESULTS", "V3E_KV3_SELECT"):                                   # итогов или отбора нет - как до слияния
        monkeypatch.setattr(K, attr, "l0_aws_v3e/нет_файла.json")
        with pytest.raises(SystemExit, match="не посчитан"):
            K.v3e_run_status()
        monkeypatch.undo()
    monkeypatch.setattr(K, "V3E_KV3_RESULTS", "l0_aws_v3d/funnel_l0_results_KV-3_n200000.json")     # итог другого кода (v3d)
    with pytest.raises(SystemExit, match="не на коде плана"):
        K.v3e_run_status()
    monkeypatch.undo()
    # по одному признаку на копиях файлов v3e: код итога, код отбора, число отбора итога (меньше и больше), точка отбора - каждый отдельно
    res0, sel0 = (_load(os.path.join(FUN, f)) for f in (K.V3E_KV3_RESULTS, K.V3E_KV3_SELECT))
    assert res0["kv"] == sel0["kv"] == "KV-3"
    for attr, doc, edit in (("V3E_KV3_RESULTS", res0, lambda d: d["merge_checks"].update(code_sha="0" * 16)),
                            ("V3E_KV3_SELECT", sel0, lambda d: d.update(code_sha="0" * 16)),
                            ("V3E_KV3_RESULTS", res0, lambda d: d["selection"].update(n_selected=d["selection"]["n_selected"] - 1)),
                            ("V3E_KV3_RESULTS", res0, lambda d: d["selection"].update(n_selected=d["selection"]["n_selected"] + 1)),
                            ("V3E_KV3_SELECT", sel0, lambda d: d.update(kv="KV-1"))):
        d = json.loads(json.dumps(doc))
        edit(d)
        f = tmp_path / f"v3e_{attr}.json"
        f.write_text(json.dumps(d, ensure_ascii=False), encoding="utf-8")
        monkeypatch.setattr(K, attr, str(f))                       # абсолютный путь: os.path.join(FUN, путь) берёт его
        with pytest.raises(SystemExit, match="не на коде плана .* или не согласованы"):
            K.v3e_run_status()
        monkeypatch.undo()
    with pytest.raises(SystemExit, match="не посчитан"):
        K.v3e_run_status("20991231T000000Z-none")                                            # прогона нет в журнале
    lines = [ln for ln in open(K.LEDGER, encoding="utf-8") if K.V3E_KV3_RUN in ln]
    one_end = next(ln for ln in lines if '"ev": "end"' in ln)
    for drop, why in ((one_end, "не посчитан"), ('"ev": "run_end"', "не посчитан")):    # одна машина или прогон без конца
        led = tmp_path / f"ledger_{len(drop)}.jsonl"
        led.write_text("".join(ln for ln in lines if drop not in ln), encoding="utf-8")
        monkeypatch.setattr(K, "LEDGER", str(led))
        with pytest.raises(SystemExit, match=why):
            K.v3e_run_status()
        monkeypatch.undo()
    led = tmp_path / "ledger_fail.jsonl"                                                      # исход одной машины - не done, у прочих done
    fail = [ln.replace('"outcome": "done"', '"outcome": "failed"') if ln == one_end else ln for ln in lines]
    assert sum('"outcome": "failed"' in ln for ln in fail) == 1 and sum('"outcome": "done"' in ln for ln in fail) == st["machines"] - 1
    led.write_text("".join(fail), encoding="utf-8")
    monkeypatch.setattr(K, "LEDGER", str(led))
    with pytest.raises(SystemExit, match="исходы машин"):
        K.v3e_run_status()
    monkeypatch.undo()
    s36 = K.l1_v36_status()
    fea_now = _l1()[1].l1_v36()["fea"]["status"]                  # состояние CalculiX - своим разбором журнала и ветки (test_fea_states)
    assert (s36["built"], s36["status"], s36["load_select_problems"], s36["fea"]["status"]) == (True, "посчитан", [], fea_now)
    assert (s36["select_n"], s36["skipped_single_hybrids"], s36["entries"], s36["machines"]) == (3841, 36, 3805, 6)
    assert (s36["results"]["solved"], s36["results"]["feasible"], s36["fea"]["cases"], s36["run"]["machines"]) == (3805, 205, 376, 6)
    assert not hasattr(K, "L1_V36_LAUNCH")                                                    # дата запуска - из журнала, не константа
    monkeypatch.setattr(K, "L1_V36_JOBS", "нет_файла.json")                                    # файла задач L1 v3.6 нет
    with pytest.raises(SystemExit, match="нет - план"):
        K.l1_v36_status()
    monkeypatch.undo()
    monkeypatch.setattr(K, "L1_V36_JOBS", "jobs_l1_v35.json")                               # файл задач другого входа (v3.5)
    with pytest.raises(SystemExit, match="собран не на отборе"):
        K.l1_v36_status()
    monkeypatch.undo()
    j36 = _load(os.path.join(FUN, K.L1_V36_JOBS))           # по одному признаку на копиях файла задач: записи, M, машины, ожидание входа
    for i, edit in enumerate((lambda d: d["input"].update(entries=d["input"]["entries"] - 1),
                              lambda d: d["input"].update(n_skipped_single_hybrids=0),
                              lambda d: d["input"].update(M_requested=d["input"]["M_requested"] + 1),
                              lambda d: d["input"].update(M=d["input"]["M"] - 1),
                              lambda d: d["input"].update(pending=True),
                              lambda d: d["estimate"].update(machines=d["estimate"]["machines"] + 1),
                              lambda d: d["estimate"].update(variants=d["estimate"]["variants"] - 1))):
        d = json.loads(json.dumps(j36))
        edit(d)
        f = tmp_path / f"jobs36_{i}.json"
        f.write_text(json.dumps(d, ensure_ascii=False), encoding="utf-8")
        monkeypatch.setattr(K, "L1_V36_JOBS", str(f))
        with pytest.raises(SystemExit, match="собран не на отборе"):
            K.l1_v36_status()
        monkeypatch.undo()
    M1 = sys.modules["make_jobs_l1"]
    monkeypatch.setitem(M1.PROFILES["v36"], "input", "routes/gtu/funnel/l0_aws_v3d/funnel_l0_select_KV-3_n200000.json")
    with pytest.raises(SystemExit, match="не принят"):                                       # вход на другом коде - load_select отклонит
        K.l1_v36_status()
    monkeypatch.undo()
    L1 = sys.modules["funnel_l1"]
    for flag in ("DISC_V36", "BLADE2_V36"):                                                    # правило v3.6 уровня 1 выключено
        monkeypatch.setattr(L1, flag, False)
        assert sys.modules["make_jobs_l1"].v35_ready(M1.PROFILES["v36"]) == (True, [])      # готовность сборки флаг не видит
        with pytest.raises(SystemExit, match="не принят .*флаги v3.6 выключены"):
            K.l1_v36_status()
        monkeypatch.undo()
    for f in K.HELD_PATCHES:
        (tmp_path / f).write_text("")
    (tmp_path / "README.md").write_text("**Статус (19.12.2026): не применено.**\n", encoding="utf-8")
    monkeypatch.setattr(K, "HELD", str(tmp_path))
    with pytest.raises(AssertionError, match="применено"):
        K.funnel_plan({})


def _l1(monkeypatch=None):
    """kv1_v23_summary (K) и независимый разбор test_kv1_v23_check (C) - для сверки состояний уровня 1 v3.6 двумя способами"""
    sys.path.insert(0, HERE)
    import kv1_v23_summary as K
    import test_kv1_v23_check as C
    return K, C


def _ledger_with(tmp_path, name, keep=lambda d: True, edit=lambda d: d, extra=()):
    """копия журнала раннера (FIXTURE): строки, которые оставляет keep, правка edit каждой строки, дописанные события extra (SYNTHETIC)"""
    out = []
    for ln in open(LEDGER, encoding="utf-8"):
        d = json.loads(ln)
        if keep(d):
            out.append(json.dumps(edit(d), ensure_ascii=False))
    out += [json.dumps(d, ensure_ascii=False) for d in extra]
    f = tmp_path / name
    f.write_text("\n".join(out) + "\n", encoding="utf-8")
    return str(f)


def test_l1_v36_ledger_guards(tmp_path, monkeypatch):
    """прогон уровня 1 v3.6 по журналу раннера: run_start со списком jobs и все события этого прогона; общее имя l1-starts2x - только
    внутри него (прежние прогоны L1 его тоже запускали); прогона нет, их два, нет конца машины, исход не done, нет run_end или статус не ok,
    состав задач не тот, поправка концов (end_fix) - summary отказывает (FIXTURE-копии журнала, SYNTHETIC-события); вторая машина задачи с
    исходом done - не отказ, машин в итоге - по запускам журнала"""
    K, C = _l1()
    s36 = K.l1_v36_status()
    rid = s36["run"]["run_id"]
    assert rid == C.l1_v36()["run_id"] and s36["run"]["date"] == C.l1_v36()["date"] == C.day(
        next(d["ts"] for d in map(json.loads, open(LEDGER, encoding="utf-8")) if d.get("run_id") == rid and d["ev"] == "run_start"))
    s2 = [json.loads(ln) for ln in open(LEDGER, encoding="utf-8") if '"l1-starts2x"' in ln]
    own2 = [d for d in s2 if d.get("run_id") == rid and d.get("job") == "l1-starts2x"]
    assert len({d["run_id"] for d in s2}) > 1 and {d["ev"] for d in own2} == {"budget", "launch", "end"}
    assert s36["run"]["ledger_events"]["launch"] == len(s36["jobs"]) == 6 and s36["run"]["cost"]["machines"][0]["job"] == "l1-starts2x"
    # прежний l1-starts2x (SYNTHETIC: другой прогон без задач v3.6) не считается - итог тот же
    extra = [dict(ev="run_start", run_id="SYNTHETIC-starts2x", jobs=["l1-starts2x"], ts=1797800000.0),
             dict(ev="launch", run_id="SYNTHETIC-starts2x", job="l1-starts2x", iid="i-SYNTHETIC0", t_launch=1797800001.0)]
    monkeypatch.setattr(K, "LEDGER", _ledger_with(tmp_path, "led_s2.jsonl", extra=extra))
    r2 = K.l1_v36_status()["run"]
    assert r2["cost"].pop("rule").startswith("журнал раннера led_s2.jsonl:") and r2 == dict(s36["run"], cost={k: v for k, v in s36["run"]["cost"].items() if k != "rule"})
    monkeypatch.undo()
    own = lambda d: d.get("run_id") == rid                                                    # noqa: E731
    one_end = lambda d: own(d) and d["ev"] == "end" and d["job"] == "l1-v36-m2"               # noqa: E731
    cases = [
        ("no_run", dict(keep=lambda d: not own(d)), r"прогонов с задачами l1-v36-\* в ledger.jsonl: 0"),
        ("no_run_end", dict(keep=lambda d: not (own(d) and d["ev"] == "run_end")), "нет run_end со статусом ok"),
        ("one_end", dict(keep=lambda d: not one_end(d)), "не у каждой задачи запуск и конец машины"),
        ("failed", dict(edit=lambda d: dict(d, outcome="failed") if one_end(d) else d), "исходы машин"),
        ("no_s2", dict(keep=lambda d: not (own(d) and d.get("job") == "l1-starts2x")), "не у каждой задачи запуск"),
        ("jobs5", dict(edit=lambda d: dict(d, jobs=[j for j in d["jobs"] if j != "l1-starts2x"]) if own(d) and d["ev"] == "run_start" else d),
         "задачи run_start прогона"),
        ("jobs7", dict(edit=lambda d: dict(d, jobs=d["jobs"] + ["l1-v36-m5"]) if own(d) and d["ev"] == "run_start" else d), "задачи run_start"),
        ("status", dict(edit=lambda d: dict(d, results=dict(d["results"], **{"l1-starts2x": dict(d["results"]["l1-starts2x"], status="failed")}))
                        if own(d) and d["ev"] == "run_end" else d), "нет run_end со статусом ok"),
        ("second", dict(extra=[dict(ev="run_start", run_id="SYNTHETIC-l1v36", jobs=["l1-v36-m0"], ts=1797800000.0)]),
         r"прогонов с задачами l1-v36-\* в ledger.jsonl: 2"),
        ("stray", dict(extra=[dict(ev="launch", run_id="SYNTHETIC-stray", job="l1-v36-m1", iid="i-SYNTHETIC1", t_launch=1797800000.0)]),
         r"ledger.jsonl: 2"),
        ("end_fix", dict(extra=[dict(ev="end_fix", run_id=rid, job="l1-v36-m0", iid="i-SYNTHETIC2", t_end=1797800000.0)]), "end_fix"),
    ]
    for name, kw, why in cases:
        monkeypatch.setattr(K, "LEDGER", _ledger_with(tmp_path, f"led_{name}.jsonl", **kw))
        with pytest.raises(SystemExit, match="не посчитан: .*" + why):
            K.l1_v36_status()
        monkeypatch.undo()
    # вторая машина задачи (SYNTHETIC: копии budget, launch, end l1-v36-m0 с другим iid, исход done) - прогон посчитан, машин 7 по журналу
    m0 = [dict(d, iid="i-SYNTHETIC4") for d in map(json.loads, open(LEDGER, encoding="utf-8"))
          if own(d) and d.get("job") == "l1-v36-m0" and d["ev"] in ("budget", "launch", "end")]
    assert sorted(d["ev"] for d in m0) == ["budget", "end", "launch"]
    led = _ledger_with(tmp_path, "led_relaunch.jsonl", extra=m0)
    monkeypatch.setattr(K, "LEDGER", led)
    r7 = K.l1_v36_status()["run"]
    n_launch = sum(1 for d in map(json.loads, open(led, encoding="utf-8")) if own(d) and d["ev"] == "launch")
    assert r7["machines"] == n_launch == len(r7["cost"]["machines"]) == len(s36["jobs"]) + 1 and r7["ledger_events"]["launch"] == n_launch
    monkeypatch.undo()


def test_l1_v36_results_guards(tmp_path, monkeypatch):
    """итог слияния уровня 1 v3.6 против файла задач (FIXTURE-копии итога в каталоге --out-dir копии файла задач): kv, M, решено, части,
    пропуски и повторы, отбор входа (sha256, отпечаток, код уровня 0, замечания), код уровня 1, sha256 общих с пином файлов; итога нет;
    случаи CalculiX другого итога, вход задачи CalculiX - не файл случаев слияния, отбор в ветке изменён после сборки - summary отказывает.
    Копии без правки проходят (правка - единственная причина отказа)"""
    K, C = _l1()
    j36 = _load(os.path.join(FUN, K.L1_V36_JOBS))
    s36 = K.l1_v36_status()
    res_rel = s36["results"]["file"]
    res0 = _load(os.path.join(GTU, "..", "..", res_rel))
    out = s36["results"]["dir"]

    def jobs_to(d_out, cases=None):
        d = json.loads(json.dumps(j36))
        d["merge"]["command"] = d["merge"]["command"].replace(f"--out-dir {out} ", f"--out-dir {d_out} ")
        if cases:
            d["merge"]["command"] = d["merge"]["command"].replace(f"--fea-cases-out {s36['fea']['cases_file']}", f"--fea-cases-out {cases}")
        f = tmp_path / f"jobs_{len(list(tmp_path.iterdir()))}.json"
        f.write_text(json.dumps(d, ensure_ascii=False), encoding="utf-8")
        return str(f)

    csv_src = os.path.join(GTU, "..", "..", out, res0["files"]["csv"])

    def put(dname, doc, csv_rows=True):
        """копия итога (и CSV слияния - построчно тот же; csv_rows=False - без CSV) в каталоге tmp"""
        dd = tmp_path / dname
        dd.mkdir()
        (dd / os.path.basename(res_rel)).write_text(json.dumps(doc, ensure_ascii=False), encoding="utf-8")
        if csv_rows:
            (dd / res0["files"]["csv"]).write_bytes(open(csv_src, "rb").read())
        return str(dd)

    _fea_isolate(tmp_path, monkeypatch, K)               # повторное слияние ветки - CSV каталога ветки, не копии: без следов CalculiX
    monkeypatch.setattr(K, "L1_V36_JOBS", jobs_to(put("same", res0)))                       # копия без правки - проходит
    assert K.l1_v36_status()["results"] == dict(s36["results"], dir=str(tmp_path / "same"), file=str(tmp_path / "same" / os.path.basename(res_rel)))
    monkeypatch.undo()
    pin = "routes/gtu/funnel/funnel_l1.py"
    edits = [("kv", lambda d: d.update(kv="KV-1")), ("M", lambda d: d.update(M=d["M"] - 1)), ("n", lambda d: d["summary"].update(n=d["summary"]["n"] - 1)),
             ("rows", lambda d: d["merge_checks"].update(n_rows=d["merge_checks"]["n_rows"] + 1)),
             ("files", lambda d: d["merge_checks"].update(files=d["merge_checks"]["files"] - 1)),
             ("expected", lambda d: d["merge_checks"].update(shards_expected=d["merge_checks"]["shards_expected"] + 1)),
             ("missing", lambda d: d["merge_checks"].update(missing=[7])), ("dup", lambda d: d["merge_checks"].update(duplicates=1)),
             ("conflict", lambda d: d["merge_checks"].update(duplicate_conflict=[3])), ("unread", lambda d: d["merge_checks"].update(unreadable=["x"])),
             ("idx", lambda d: d["merge_checks"].update(indices_ok=False)), ("sha", lambda d: d["input"].update(sha256="0" * 64)),
             ("fp", lambda d: d["input"].update(fingerprint="0" * 16)), ("l0", lambda d: d["input"].update(l0_code_sha="0" * 16)),
             ("probl", lambda d: d["input"].update(problems=["SYNTHETIC"])), ("selfile", lambda d: d["input"].update(file="SYNTHETIC.json")),
             ("l1code", lambda d: d.update(code_sha="0" * 16)),
             ("pin", lambda d: [x.update(sha256="0" * 64) for x in d["inputs"] if x["file"] == pin]),
             ("feasible", lambda d: d["summary"].update(feasible=d["summary"]["feasible"] - 6)),
             ("eligible", lambda d: d["summary"].update(eligible=d["summary"]["eligible"] + 1)),
             ("csvname", lambda d: d["files"].update(csv="SYNTHETIC.csv")),
             ("calls", lambda d: d["timing"].update(calls=d["timing"]["calls"][1:])),
             ("callvar", lambda d: d["timing"]["calls"][0].update(variants=d["timing"]["calls"][0]["variants"] + 1))]
    why = dict(kv="kv: ", M="M: ", n="решено: ", rows="строк слияния: ", files="частей: ", expected="частей ожидалось: ", missing="missing: ",
               dup="повторов: ", conflict="duplicate_conflict: ", unread="unreadable: ", idx="индексы: ", sha="sha256 отбора: ",
               fp="отпечаток выборки: ", l0="код уровня 0: ", probl="замечания входа: ", selfile="файл отбора: ", l1code="код уровня 1: ",
               pin=f"sha256 {pin}: ", feasible="допустимых в CSV: ", eligible="прошедших в CSV: ", csvname="CSV слияния: ",
               calls="части вызовов timing: ", callvar="вариантов вызовов timing: ")
    assert set(why) == {n for n, _ in edits}
    for name, edit in edits:
        d = json.loads(json.dumps(res0))
        edit(d)
        assert d != res0, name
        monkeypatch.setattr(K, "L1_V36_JOBS", jobs_to(put(name, d)))
        with pytest.raises(SystemExit, match="не сходятся с .*" + re.escape(why[name])):
            K.l1_v36_status()
        monkeypatch.undo()
    monkeypatch.setattr(K, "L1_V36_JOBS", jobs_to(put("nocsv", res0, csv_rows=False)))      # CSV слияния нет в каталоге итога
    with pytest.raises(SystemExit, match="не сходятся с .*CSV в ветке: False != True"):
        K.l1_v36_status()
    monkeypatch.undo()
    # итог слияния с заполненным calculix.results (FIXTURE), а прогона CalculiX в журнале нет (журнал без прогонов CalculiX) - отказ; тот
    # же журнал и итог без правки - проходит
    _, C = _l1()
    for name, filled in (("cx_none", None), ("cx_FIXTURE", dict(file="SYNTHETIC.json", n=1))):
        d = json.loads(json.dumps(res0))
        d["calculix"]["results"] = filled
        _fea_isolate(tmp_path, monkeypatch, K)
        monkeypatch.setattr(K, "L1_V36_JOBS", jobs_to(put(name, d)))
        if filled is None:
            assert K.l1_v36_status()["fea"]["status"] == "собран, не запущен"
        else:
            with pytest.raises(SystemExit, match="заполнен calculix.results, а прочность CalculiX .* «собран, не запущен»"):
                K.l1_v36_status()
        monkeypatch.undo()
    (tmp_path / "empty").mkdir()
    monkeypatch.setattr(K, "L1_V36_JOBS", jobs_to(str(tmp_path / "empty")))                 # итога слияния нет
    with pytest.raises(SystemExit, match="не посчитан: .*итога слияния .* в ветке нет"):
        K.l1_v36_status()
    monkeypatch.undo()
    # случаи CalculiX: копия файла случаев и файла задач CalculiX (вход - копия); без правки - проходит, другой итог (M, kv, код) - отказ
    M1 = sys.modules["make_jobs_l1"]
    fc0 = _load(os.path.join(GTU, "..", "..", s36["fea"]["cases_file"]))
    fj0 = _load(os.path.join(FUN, s36["fea"]["jobs_file"]))
    for name, edit in (("same", None), ("M", lambda d: d.update(M=d["M"] + 1)), ("kv", lambda d: d.update(kv="KV-1")),
                       ("code", lambda d: d.update(code_sha="0" * 16)), ("empty", lambda d: d.update(cases=[]))):
        d = json.loads(json.dumps(fc0))
        if edit:
            edit(d)
        fc = tmp_path / f"cases_{name}.json"
        fc.write_text(json.dumps(d, ensure_ascii=False), encoding="utf-8")
        fj = tmp_path / f"fea_jobs_{name}.json"
        fj.write_text(json.dumps(dict(fj0, input=dict(fj0["input"], file=str(fc))), ensure_ascii=False), encoding="utf-8")
        _fea_isolate(tmp_path, monkeypatch, K)                          # итоги CalculiX ветки - другого файла случаев: без них
        monkeypatch.setattr(K, "L1_V36_JOBS", jobs_to(out, cases=str(fc)))
        monkeypatch.setitem(M1.PROFILES["v36"], "fea_file", str(fj))
        if edit is None:
            assert K.l1_v36_status()["fea"]["cases"] == s36["fea"]["cases"]
        else:
            with pytest.raises(SystemExit, match="не сходятся с .*случа"):
                K.l1_v36_status()
        monkeypatch.undo()
    # варианты CalculiX - по ключам случаев, а не по прошедшим правила: копия случаев без случаев одного варианта (FIXTURE) - вариантов
    # на один меньше, чем прошли правила v3.6; итогов CalculiX и прогона нет (изоляция) - состояние «собран, не запущен»
    v0 = fc0["cases"][0]["key"].split(":")[0]
    d = dict(fc0, cases=[c for c in fc0["cases"] if c["key"].split(":")[0] != v0])
    fc = tmp_path / "cases_dropvar.json"
    fc.write_text(json.dumps(d, ensure_ascii=False), encoding="utf-8")
    fj = tmp_path / "fea_jobs_dropvar.json"
    fj.write_text(json.dumps(dict(fj0, input=dict(fj0["input"], file=str(fc))), ensure_ascii=False), encoding="utf-8")
    _fea_isolate(tmp_path, monkeypatch, K)
    monkeypatch.setattr(K, "L1_V36_JOBS", jobs_to(out, cases=str(fc)))
    monkeypatch.setitem(M1.PROFILES["v36"], "fea_file", str(fj))
    f = K.l1_v36_status()["fea"]
    want = len({c["key"].split(":")[0] for c in d["cases"]})
    assert (f["variants"], f["cases"]) == (want, len(d["cases"])) and want == s36["results"]["feasible"] - 1 < len(d["cases"])
    monkeypatch.undo()
    # вход файла задач CalculiX - не файл случаев слияния (--fea-cases-out копии) - отказ
    fc = tmp_path / "cases_same.json"
    monkeypatch.setattr(K, "L1_V36_JOBS", jobs_to(out, cases=str(fc)))
    with pytest.raises(SystemExit, match=re.escape(f"вход {s36['fea']['jobs_file']} {fj0['input']['file']} - не {fc}")):
        K.l1_v36_status()
    monkeypatch.undo()
    # отбор входа в ветке после сборки изменён (FIXTURE: те же записи и пробел в конце - sha256 не тот, что в итоге и пине) - отказ
    sel_rel = M1.PROFILES["v36"]["input"]
    (tmp_path / "sel").mkdir()
    sf = tmp_path / "sel" / os.path.basename(sel_rel)
    sf.write_bytes(open(os.path.join(GTU, "..", "..", sel_rel), "rb").read() + b" ")
    d = json.loads(json.dumps(j36))
    d["input"]["file"] = str(sf)
    d["input"]["code_sha256"][str(sf)] = d["input"]["code_sha256"][sel_rel]
    jf = tmp_path / "jobs_sel_FIXTURE.json"
    jf.write_text(json.dumps(d, ensure_ascii=False), encoding="utf-8")
    monkeypatch.setitem(M1.PROFILES["v36"], "input", str(sf))
    monkeypatch.setattr(K, "L1_V36_JOBS", str(jf))
    with pytest.raises(SystemExit, match="не сходятся с .*sha256 отбора в ветке: ") as e:
        K.l1_v36_status()
    assert "sha256 отбора: " not in str(e.value)                                                # пин и итог - одного отбора; другой - файл ветки
    monkeypatch.undo()


def _fea_isolate(tmp_path, monkeypatch, K, extra=()):
    """прочность CalculiX уровня 1 v3.6 без следов настоящего запуска (на любом дереве - до и после прогона CalculiX): журнал - копия без
    прогонов задач CalculiX и с событиями extra (SYNTHETIC), каталоги итогов и повторных слияний - пустые каталоги tmp (FIXTURE), в aws -
    пустой l1_v36_fea/. Возврат - путь журнала и каталоги (для C.fea_state)"""
    names = [x["name"] for x in _load(os.path.join(FUN, sys.modules["make_jobs_l1"].PROFILES["v36"]["fea_file"]))["jobs"]]
    rids = {d.get("run_id") for d in map(json.loads, open(LEDGER, encoding="utf-8"))
            if d.get("job") in names or set(d.get("jobs") or []) & set(names)}
    led = _ledger_with(tmp_path, f"led_fea_{len(list(tmp_path.iterdir()))}.jsonl", keep=lambda d: d.get("run_id") not in rids, extra=extra)
    aws, rm = tmp_path / "aws_FIXTURE", tmp_path / "remerge_FIXTURE"
    (aws / "l1_v36_fea").mkdir(parents=True, exist_ok=True)
    rm.mkdir(exist_ok=True)
    monkeypatch.setattr(K, "LEDGER", led)
    monkeypatch.setattr(K, "L1_V36_FEA_GLOB", str(aws / "l1_v36*"))
    monkeypatch.setattr(K, "L1_V36_REMERGE_GLOB", str(rm / "*remerge*.json"))
    return dict(path=led, aws=str(aws), remerge_dir=str(rm), names=names)


def _fea_run(rid, ts, names, status="ok", outcome="done"):
    """события прогона CalculiX (SYNTHETIC): run_start, launch и end машины, run_end со статусом status; status=None - без конца"""
    ev = [dict(ev="run_start", run_id=rid, jobs=list(names), ts=ts)]
    if status is None:
        return ev
    for i, n in enumerate(names):
        iid = f"i-SYNTHETIC{rid[-4:]}{i}"
        ev += [dict(ev="launch", run_id=rid, job=n, iid=iid, t_launch=ts + 5, spot_usd_h=0.7, ebs_usd_h=0.003, ip_usd_h=0.005, region="SYNTHETIC",
                    itype="SYNTHETIC", xfer_usd=0.0),
               dict(ev="end", run_id=rid, job=n, iid=iid, outcome=outcome, t_end=ts + 300, ts=ts + 300)]
    return ev + [dict(ev="run_end", run_id=rid, ts=ts + 310, results={n: dict(status=status) for n in names})]


def _fea_results(where, keys, run_id=None, job=None, inp="funnel_l1_fea_cases.json"):
    """итог CalculiX (FIXTURE) в каталоге where: funnel_l1_fea_results.json с ключами keys и метка _DONE.json прогона run_id (None - без
    метки)"""
    os.makedirs(where, exist_ok=True)
    f = os.path.join(where, "funnel_l1_fea_results.json")
    with open(f, "w", encoding="utf-8") as fh:
        json.dump(dict(method="FIXTURE", input=inp, n=len(keys), results=[dict(key=k, result={}) for k in keys]), fh)
    if run_id:
        with open(os.path.join(where, "_DONE.json"), "w", encoding="utf-8") as fh:
            json.dump(dict(run_id=run_id, job=job, phase="done", exit_code=0), fh)
    return f


def test_fea_states(tmp_path, monkeypatch, S):
    """прочность CalculiX уровня 1 v3.6 - состояние из журнала (последний run_start задачи и его run_end) и ветки (итоги под aws/l1_v36*,
    метка _DONE.json, повторное слияние), без правки кода, двумя способами (kv1_v23_summary и свой разбор test_kv1_v23_check).
    Текущее состояние - не литерал: сверка двух способов на дереве как есть (до и после настоящего прогона). Затем на изолированном
    журнале и пустых каталогах (FIXTURE; событий задачи нет, пустой l1_v36_fea/ - не итог): «собран, не запущен»; run_start - «запущен»;
    run_end failed - «не удался»; run_end ok - «посчитан, итогов в ветке нет»; итог с меткой прогона - «посчитан», с повторным слиянием -
    его счёт; итог без метки - «посчитан»; перезапуск - решает последний. Итог другого прогона, итог без запуска или при неудаче, итог
    других случаев, повторное слияние другого итога слияния, событие без run_start - отказ. Дата итога - самая поздняя дата источников.
    План (пункт 1) печатает состояние словами"""
    K, C = _l1()
    tx = lambda t: t.replace(" - ", " — ")                                                     # noqa: E731 - README: тире
    s36 = K.l1_v36_status()
    fea, L = s36["fea"], C.l1_v36()
    # дерево как есть: состояние и слова плана - те, что даёт свой разбор, какими бы они ни были
    assert fea["status"] == L["fea"]["status"] in K.FEA_STATES and {k: fea[k] for k in L["fea"] if k != "text"} == {k: v for k, v in L["fea"].items() if k != "text"}
    assert tx(K.fea_clause(fea)) == L["fea"]["text"] and S["funnel"]["have"]["l1_v36_kv3"]["fea"] == fea
    keys = [c["key"] for c in _load(os.path.join(GTU, "..", "..", fea["cases_file"]))["cases"]]
    l1 = dict(csv=L["csv"], M=s36["results"]["M"], feasible=s36["results"]["feasible"])

    def both(iso, want=None):
        """состояние двумя способами; want - ожидаемый статус"""
        f = K.l1_v36_status()["fea"]
        o = C.fea_state(fea["jobs"], fea["cases_file"], keys, l1, path=iso["path"], aws=iso["aws"], remerge_dir=iso["remerge_dir"])
        assert {k: f[k] for k in o if k != "text"} == {k: v for k, v in o.items() if k != "text"} and tx(K.fea_clause(f)) == o["text"]
        if want:
            assert f["status"] == want, (f["status"], want)
        return f, o

    def refuse(iso, why):
        with pytest.raises(SystemExit, match="журнал и ветка не сходятся|не случаев|повторное слияние .* не сходится"):
            K.l1_v36_status()
        with pytest.raises(AssertionError, match=why):
            C.fea_state(fea["jobs"], fea["cases_file"], keys, l1, path=iso["path"], aws=iso["aws"], remerge_dir=iso["remerge_dir"])

    # событий задачи нет, пустой aws/l1_v36_fea/ - «собран, не запущен» (пустой каталог - не итог)
    iso = _fea_isolate(tmp_path, monkeypatch, K)
    f0, o0 = both(iso, "собран, не запущен")
    assert (o0["text"], f0["runs"], f0["launched"], f0["results"], f0["ledger_events"]) == ("собран, не запущен", [], None, [], 0)
    monkeypatch.undo()
    ts = 1797762900.0                                                                          # 20.12.2026 10:35 UTC (SYNTHETIC)
    rid = "20261220T103500Z-SYNTHETIC"
    # run_start без run_end (и пустой l1_v36_fea/) - «запущен»; план и дата итога - по нему
    iso = _fea_isolate(tmp_path, monkeypatch, K, extra=_fea_run(rid, ts, fea["jobs"], status=None))
    f1, o1 = both(iso, "запущен")
    assert o1["text"] == f"запущен 20.12.2026 (прогон {rid}), конца прогона в журнале ещё нет" and f1["ledger_events"] == 1
    fu = K.funnel_plan(S["profiles"])
    assert fu["have"]["l1_v36_kv3"]["fea"] == f1 and tx(fu["plan"][0]).endswith(f"): {o1['text']}. KV-1 этот прогон не считает.")
    assert K.summary_date(fu) == "2026-12-20"
    monkeypatch.undo()
    # машина с исходом failed, run_end со статусом failed - «не удался»
    iso = _fea_isolate(tmp_path, monkeypatch, K, extra=_fea_run(rid, ts, fea["jobs"], status="failed", outcome="failed"))
    f2, o2 = both(iso, "не удался")
    assert o2["text"] == f"запуск 20.12.2026 не удался (прогон {rid}: {fea['jobs'][0]} — failed), итогов нет"
    monkeypatch.undo()
    # run_end ok, итогов в ветке нет - «посчитан, итогов в ветке нет»
    ok_run = _fea_run(rid, ts, fea["jobs"])
    iso = _fea_isolate(tmp_path, monkeypatch, K, extra=ok_run)
    f3, o3 = both(iso, "посчитан, итогов в ветке нет")
    assert o3["text"] == f"посчитан (прогон {rid}, 20.12.2026; run_end со статусом ok), итогов в ветке ещё нет" and f3["run_status"] == {fea["jobs"][0]: "ok"}
    # итог с меткой этого прогона (каталог раннера fea_<run_id>/) - «посчитан»
    fdir = os.path.join(iso["aws"], "l1_v36", f"fea_{rid}")
    fres = _fea_results(fdir, keys, rid, fea["jobs"][0])
    f4, o4 = both(iso, "посчитан")
    assert f4["results"] == [os.path.relpath(fres, os.path.join(GTU, "..", ".."))] and f4["remerge"] is None
    assert o4["text"] == f"посчитан (прогон {rid}, 20.12.2026), итоги — {os.path.relpath(fdir, os.path.join(GTU, '..', '..'))}/"
    # повторное слияние с этим итогом (FIXTURE, свои числа) - его счёт в плане
    csv_sha = C._sha_file(L["csv"])
    rmd = dict(inputs=dict(csv=L["csv"], csv_sha256=csv_sha, fea_results=fres, fea_results_sha256=C._sha_file(fres)),
               rule=dict(life_min_h=25000.0), counts=dict(records=l1["M"], feasible_before=l1["feasible"], feasible_after=l1["feasible"] - 6,
                                                          rejected_life=5, rejected_burst=1))
    rmf = os.path.join(iso["remerge_dir"], "l1_v36_fea_life_remerge.json")
    with open(rmf, "w", encoding="utf-8") as fh:
        json.dump(rmd, fh)
    f5, o5 = both(iso, "посчитан")
    assert f5["remerge"] == dict(file=os.path.relpath(rmf, os.path.join(GTU, "..", "..")), feasible_before=l1["feasible"],
                                 feasible_after=l1["feasible"] - 6, rejected_life=5, rejected_burst=1, life_min_h=25000.0)
    assert o5["text"].endswith(f"; повторное слияние {os.path.relpath(rmf, os.path.join(GTU, '..', '..'))} (ресурс диска не меньше 25 000 ч): прошли "
                               f"{l1['feasible'] - 6} из {l1['feasible']}, отсеяно по ресурсу 5, по запасу при 120 % — 1")
    fu = K.funnel_plan(S["profiles"])
    assert tx(fu["plan"][0]).endswith(f"): {o5['text']}. KV-1 этот прогон не считает.")
    # повторное слияние не того итога слияния уровня 1 (допустимых до правила - другое число) - отказ
    with open(rmf, "w", encoding="utf-8") as fh:
        json.dump(dict(rmd, counts=dict(rmd["counts"], feasible_before=l1["feasible"] + 1)), fh)
    refuse(iso, "повторное слияние .* не того итога слияния")
    os.remove(rmf)
    # итог не тех случаев (на один ключ меньше) - отказ
    _fea_results(fdir, keys[1:], rid, fea["jobs"][0])
    refuse(iso, "не тех случаев")
    # итог с меткой другого прогона - отказ
    _fea_results(fdir, keys, "20261219T000000Z-SYNTHETIC", fea["jobs"][0])
    refuse(iso, "другого прогона")
    monkeypatch.undo()
    # итог без метки (как ждёт merge.final: aws/l1_v36_fea/) при прогоне ok - «посчитан»; тот же итог без запуска в журнале - отказ
    iso = _fea_isolate(tmp_path, monkeypatch, K, extra=ok_run)
    flat = os.path.join(iso["aws"], "l1_v36_fea")
    for x in os.listdir(os.path.join(iso["aws"], "l1_v36", f"fea_{rid}")):
        os.remove(os.path.join(iso["aws"], "l1_v36", f"fea_{rid}", x))
    _fea_results(flat, keys)
    f6, o6 = both(iso, "посчитан")
    assert o6["text"] == f"посчитан (прогон {rid}, 20.12.2026), итоги — {os.path.relpath(flat, os.path.join(GTU, '..', '..'))}/"
    # тот же итог ещё и в каталоге раннера с меткой - «посчитан», оба каталога; другой итог там же - отказ (итоги различаются)
    tagged = os.path.join(iso["aws"], "l1_v36", f"fea_{rid}")
    shutil.copy(os.path.join(flat, "funnel_l1_fea_results.json"), tagged)
    with open(os.path.join(tagged, "_DONE.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(run_id=rid, job=fea["jobs"][0]), fh)
    f8, o8 = both(iso, "посчитан")
    assert len(f8["results"]) == 2 and o8["text"].endswith("итоги — " + ", ".join(sorted(
        os.path.relpath(x, os.path.join(GTU, "..", "..")) + "/" for x in (flat, tagged))))
    d8 = _load(os.path.join(tagged, "funnel_l1_fea_results.json"))
    with open(os.path.join(tagged, "funnel_l1_fea_results.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(d8, method="FIXTURE-другой"), fh)
    refuse(iso, "различаются")
    shutil.rmtree(tagged)
    monkeypatch.undo()
    iso = _fea_isolate(tmp_path, monkeypatch, K)
    refuse(iso, "без запуска")
    monkeypatch.undo()
    iso = _fea_isolate(tmp_path, monkeypatch, K, extra=_fea_run(rid, ts, fea["jobs"], status="failed"))        # итог при неудаче - отказ
    refuse(iso, "не со статусом ok")
    monkeypatch.undo()
    os.remove(os.path.join(flat, "funnel_l1_fea_results.json"))
    # перезапуск: первый прогон ok, поздний (записан в журнал первым) - только run_start - решает поздний: «запущен 21.12.2026»
    late = "20261221T080000Z-SYNTHETIC"
    iso = _fea_isolate(tmp_path, monkeypatch, K, extra=_fea_run(late, ts + 86400 - 9300, fea["jobs"], status=None) + ok_run)
    f7, o7 = both(iso, "запущен")
    assert (f7["runs"], f7["launched"], f7["ledger_events"]) == ([rid, late], "21.12.2026", 1 + len(ok_run))
    assert K.summary_date(K.funnel_plan(S["profiles"])) == "2026-12-21"
    monkeypatch.undo()
    # событие задачи без run_start - отказ
    stray = dict(ev="launch", run_id="SYNTHETIC-fea", job=fea["jobs"][0], iid="i-SYNTHETIC3", t_launch=ts)
    iso = _fea_isolate(tmp_path, monkeypatch, K, extra=[stray])
    refuse(iso, "без run_start")
    monkeypatch.undo()


def test_summary_date(S):
    """дата итога - самая поздняя из датированных источников (W03): итог семейства и калибровка L1 (поле date), статус отложенных патчей,
    прогоны v3e KV-3 и L1 v3.6, запуск CalculiX; в итоге - она же; позже любой источник - дата итога вслед за ним"""
    K, C = _l1()
    fu = S["funnel"]
    h = fu["have"]
    assert S["date"] == K.summary_date(fu) == max(_load(os.path.join(GTU, "gtu_family_results.json"))["date"],
                                                   _load(os.path.join(FUN, "l1_calib_3d.json"))["date"],
                                                   *("-".join(x.split(".")[::-1]) for x in (h["held"]["status_date"], h["jobs_l0_v3e_kv3"]["run"]["date"],
                                                                                             h["l1_v36_kv3"]["run"]["date"])))
    for path, day in ((("held", "status_date"), "21.12.2026"), (("jobs_l0_v3e_kv3", "run", "date"), "22.12.2026"),
                      (("l1_v36_kv3", "run", "date"), "23.12.2026"), (("l1_v36_kv3", "fea", "launched"), "24.12.2026")):
        f2 = json.loads(json.dumps(fu))
        node = f2["have"]
        for k in path[:-1]:
            node = node[k]
        node[path[-1]] = day
        assert K.summary_date(f2) == "-".join(day.split(".")[::-1]), path


# =========================================================================== README и воспроизводимость
def test_readme_section_matches_summary(S):
    """раздел README собран из kv1_v23_summary.json (readme --check): README не отстаёт от итога; ключевые числа раздела - из файла"""
    sys.path.insert(0, HERE)
    import kv1_v23_summary as K
    text = open(README, encoding="utf-8").read()
    sec = K.readme_section(S)
    assert K.readme_apply(text, sec) == text
    assert text.count(K.README_H) == 1 and text.count("| `kv1_v23_summary.py` → ") == 1
    c = {x["role"]: x for x in S["candidates"]}["лучший КПД на клеммах"]
    assert f"{c['eff_el']:.3f}".replace(".", ",") in sec and f"`{c['uid']}`" in sec
    assert f"{S['model_point']['w0']:.1f}".replace(".", ",") + " кДж/кг" in sec


def test_readme_apply_keeps_later_sections(S):
    """README процесса - журнал: раздел KV-1 заменяется на месте, разделы после него (в том числе с блоком кода и «#» внутри) остаются"""
    sys.path.insert(0, HERE)
    import kv1_v23_summary as K
    text = open(README, encoding="utf-8").read()
    sec = K.readme_section(S)
    tail = "\n### Следующий лейн (проба)\n\nтекст лейна\n\n```bash\n# комментарий\n```\n\n## Ещё раздел\n\nконец\n"
    t2 = text + tail
    assert K.readme_apply(t2, sec) == t2
    stale = t2.replace(sec, sec.replace("**Выводы**", "**Выводы (старые)**"))
    assert stale != t2 and K.readme_apply(stale, sec) == t2
    # строка test_process.py с другим текстом ячейки - якорь находится
    t3 = t2.replace("| `test_process.py` | 11 проверок pytest |", "| `test_process.py` | 12 проверок pytest |")
    assert K.readme_apply(t3, sec).count("| `kv1_v23_summary.py` → ") == 1


def test_readme_section_span_fence_and_level1(S):
    """section_span: блок кода со строками «#», «##», «###» внутри заменяемого раздела раздел не обрывает, заголовок уровня 4 внутри - тоже;
    заголовок уровня 1 после раздела - конец раздела, текст после него остаётся"""
    sys.path.insert(0, HERE)
    import kv1_v23_summary as K
    text = open(README, encoding="utf-8").read()
    sec = K.readme_section(S)
    # в настоящем разделе блок кода тоже содержит строку «# …»: сверка README (test_readme_section_matches_summary) идёт через неё
    fence = sec.split("```bash\n", 1)[1].split("```", 1)[0]
    assert any(ln.startswith("# ") for ln in fence.splitlines())
    base = text[:text.index(K.README_H)]
    old = (K.README_H + " (старая версия)\n\nдо блока\n\n```bash\n# комментарий\n## не заголовок\n### и это не заголовок\n```\n\n"
           "после блока — старый текст\n\n#### подзаголовок уровня 4 — внутри раздела\n\nещё старый текст\n")
    later = "\n# Раздел уровня 1\n\nтекст уровня 1\n\n## Раздел уровня 2\n\nтекст уровня 2\n"
    t = base + old + later
    i, j = K.section_span(t, K.README_H)
    assert (i, t[i:j]) == (len(base), old + "\n")          # до строки «# Раздел уровня 1», пустая строка перед ней - в разделе
    out = K.readme_apply(t, sec)
    assert all(x not in out for x in ("старый текст", "не заголовок", "уровня 4", "до блока"))
    assert out == base + sec + later and K.readme_apply(out, sec) == out


def test_readme_apply_new_section_and_files_row():
    """README без раздела KV-1: раздел дописывается в конец через одну пустую строку (хвост переводов строки README - к одному); строка
    файла в таблице «Файлы» - сразу после строки test_process.py, прежняя строка kv1_v23_summary.py убирается; повтор - без изменений"""
    sys.path.insert(0, HERE)
    import kv1_v23_summary as K
    sec = K.README_H + " (проба)\n\nтекст раздела\n"
    head = "# Процесс\n\n| файл | что |\n|---|---|\n| `process_space.py` | пространство |\n"
    anchor = "| `test_process.py` | 12 проверок pytest |\n"
    tail = "| `recup_lane.py` | рекуператор |\n\n## Журнал\n\nзапись\n\n\n"
    t = head + anchor + "| `kv1_v23_summary.py` → `старый итог` | прежняя строка |\n" + tail
    out = K.readme_apply(t, sec)
    assert out == head + anchor + K.README_ROW + tail.rstrip("\n") + "\n\n" + sec
    assert K.readme_apply(out, sec) == out
    with pytest.raises(SystemExit):           # без строки test_process.py строке файла некуда встать
        K.readme_apply(head + tail, sec)


def test_readme_section_span_any_fence():
    """блок кода с любым открытием (```python, просто ```) внутри раздела: строки «#», «##», «###» в нём - не заголовки"""
    sys.path.insert(0, HERE)
    import kv1_v23_summary as K
    old = (K.README_H + " (старая)\n\n```python\n# не заголовок\n## и это\n```\n\nмежду блоками\n\n```\n### тоже не заголовок\n```\n\n"
           "старый текст\n")
    later = "\n## Следующий раздел\n\nтекст\n"
    t = "# Процесс\n\n" + old + later
    i, j = K.section_span(t, K.README_H)
    assert t[i:j] == old + "\n"
    assert K.readme_apply(t.replace("# Процесс\n", "# Процесс\n| `test_process.py` | x |\n"), "новый\n").endswith("новый\n" + later)


@pytest.mark.parametrize("name", sorted(os.listdir(os.path.join(HERE, "kv1_replay"))))
def test_redetail_reproduces_replay_file(name, tmp_path):
    """деталь файла повтора (стык пакета, сценарии к G0 и к 5,8 кг/с, габарит против пакета, теплообменники, TRL) - текущим кодом
    detail() по геному файла (redetail в отдельном процессе с профилем файла) = записи файла"""
    f = os.path.join(HERE, "kv1_replay", name)
    r = _load(f)
    out = tmp_path / "rd.json"
    env = dict(os.environ, GTU_PROCESS_PROFILE="" if r["profile"] == "full" else r["profile"])
    p = subprocess.run([sys.executable, os.path.join(HERE, "kv1_v23_summary.py"), "redetail", "--in", f, "--out", str(out)],
                       capture_output=True, text=True, timeout=600, env=env)
    assert p.returncode == 0, p.stderr[-2000:]
    new, old = _load(str(out))["detail"], r["detail"]
    fe_new, fe_old = new.pop("flow_exact"), old.pop("flow_exact")       # точные величины - до последнего бита платформы
    assert new == old and fe_new.keys() == fe_old.keys()
    assert all(fe_new[k] == pytest.approx(fe_old[k], rel=1e-12) for k in fe_old)
    assert open(f, encoding="utf-8").read().endswith("}\n") and open(out, encoding="utf-8").read().endswith("}\n")


def test_readme_labels_from_data(S, SEC):
    """подписи раздела - из данных: сценарии, температура выхлопа и пакет паспорта, опубликованный вход; формулировка частоты GS"""
    gs = _fleet()["GS"]
    assert f"°C к {gs['exh_temp_C']} °C" in SEC and f"ширина пакета {fmt(gs['pkg_W_m'], 1)} м" in SEC
    assert "опубликована только максимальная частота 22 300 об/мин («Max. Speed: 22,300 rpm»)" in SEC
    assert "номинальная частота входа эпициклического редуктора пакета не опубликована" in SEC
    assert "выхлоп — ×(W1/W0)²·T1/T0 по расходу выхлопа W" in SEC and "(G1/G0)²·T1/T0" in SEC
    assert "UNRESOLVED" in SEC


def _replayed(S):
    return [c for c in S["candidates"] if c.get("replay")]


def test_replay_files_and_reproduced_flag(S):
    """файлы повторов kv1_replay/ - вход summary по умолчанию: геном и деталь = сводке; флаг «воспроизведён» - КПД/т, КПД и масса"""
    reps = _replayed(S)
    assert len(reps) == 2
    for c in reps:
        f = os.path.join(HERE, "kv1_replay", f"replay_{c['profile']}_{c['uid'].replace(':', '_')}.json")
        r = _load(f)
        assert r["uid"] == c["uid"] and r["genome"] == c["replay"]["genome"] and r["detail"] == c["detail"]
        raw = _merged(_raw(c["profile"]), {})[c["uid"]]
        ok = (abs(r["detail"]["fitness"] - raw["fit"]) <= 1e-3 and abs(r["detail"]["eff_el"] - raw["eff"]) <= 1e-3
              and abs(r["detail"]["mass_t"] - raw["mass"]) <= 1e-4)
        assert c["replay"]["reproduced"] == ok is True
        assert set(c["replay"]["checks"]) == {"fitness", "eff_el", "mass_t"}


def test_replay_checks_all_three():
    """флаг «воспроизведён» требует совпадения КПД на тонну, КПД на клеммах и массы - не только цели"""
    sys.path.insert(0, HERE)
    import kv1_v23_summary as K
    row = dict(fit=61.303, eff=27.826, mass=0.4539)
    assert K.replay_checks(dict(fitness=61.303, eff_el=27.826, mass_t=0.4539), row)[1] is True
    assert K.replay_checks(dict(fitness=61.303, eff_el=27.84, mass_t=0.4539), row)[1] is False
    assert K.replay_checks(dict(fitness=61.303, eff_el=27.826, mass_t=0.4545), row)[1] is False
    assert K.replay_checks(dict(fitness=61.31, eff_el=27.826, mass_t=0.4539), row)[1] is False
    assert K.replay_checks(dict(fitness=None, eff_el=27.826, mass_t=0.4539), row)[1] is False


def test_summary_reproducible(S, tmp_path):
    """summary без аргументов (повторы - kv1_replay/) воспроизводит kv1_v23_summary.json байт в байт: итог не устарел от входов"""
    out = tmp_path / "s.json"
    r = subprocess.run([sys.executable, os.path.join(HERE, "kv1_v23_summary.py"), "summary", "--out", str(out)],
                       capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stderr[-2000:]
    assert out.read_bytes() == open(SUMMARY, "rb").read(), \
        "итог устарел: python3 kv1_v23_summary.py summary && python3 kv1_v23_summary.py readme"


def test_replayed_genomes_reproduce_summary(S):
    """геном повтора острова -> process_eval.evaluate в отдельном процессе с профилем сводки: КПД на тонну = числу сводки"""
    reps = _replayed(S)
    if not reps:
        pytest.skip("повторов в сводке нет")
    for c in reps:
        prof = "" if c["profile"] == "full" else c["profile"]
        code = ("import json, sys; sys.path.insert(0, sys.argv[1]); import process_eval as PE; "
                "r = PE.evaluate(json.loads(sys.argv[2]), 'KV-1'); print(json.dumps([r['feasible'], r.get('fitness'), r.get('eff_el'), r.get('mass_t')]))")
        env = dict(os.environ, GTU_PROCESS_PROFILE=prof)
        r = subprocess.run([sys.executable, "-c", code, HERE, json.dumps(c["replay"]["genome"])], capture_output=True, text=True,
                           timeout=600, env=env)
        feas, fit, eff, mass = json.loads(r.stdout.strip().splitlines()[-1])
        assert feas and c["replay"]["reproduced"]
        assert fit == pytest.approx(c["kpd_per_t"], abs=1e-3)
        assert eff == pytest.approx(c["eff_el"], abs=1e-3) and mass == pytest.approx(c["mass_t"], abs=1e-4)
