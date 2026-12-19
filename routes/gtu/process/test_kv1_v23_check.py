"""Независимая проверка раздела README «KV-1 (Saturn 20 GS): итоги процесса v2.3 …» и kv1_v23_summary.json.

Каждое число и каждый вывод раздела пересчитываются из исходных файлов - сводки AWS v2.3 и прежние, повторы kv1_replay/, паспорт fleet,
gtu_family_results.json, файлы воронки, журнал раннера, исходники модели (разбором или в отдельном процессе) - без импорта
kv1_v23_summary.py, и сверяются с итогом (JSON) и с текстом README (фрагменты). Последняя проверка - покрытие: каждое число раздела
вне блока кода стоит внутри проверенного фрагмента (непроверенное число в разделе - отказ).

  python3 -m pytest -q routes/gtu/process/test_kv1_v23_check.py
"""
import ast
import functools
import gzip
import json
import math
import os
import re
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(GTU))
FUN = os.path.join(GTU, "funnel")
LEDGER = os.path.join(GTU, "platform", "aws", "ledger.jsonl")
SUMMARY = os.path.join(HERE, "kv1_v23_summary.json")
README = os.path.join(HERE, "README.md")
HEAD = "### KV-1 (Saturn 20 GS): итоги процесса v2.3 и путь к расчётной точке"
PROFILES = ("simple", "simple_plus", "sc", "full")
ORDER = ("строгий", "базовый", "мягкий")
KV = "KV-1"
G_PUB = None        # опубликованный вход GS - из паспорта (fleet), ниже


# =========================================================================== формат чисел README (запятая, минус «−», тысячи - пробел)
def fmt(x, n):
    return f"{x:.{n}f}".replace(".", ",").replace("-", "−")


def th(x):
    return f"{int(x):,}".replace(",", " ")


def sg(x, n):
    return ("+" if x > 0 else "") + fmt(x, n)


def rg(a, b, n):
    fa, fb = fmt(a, n), fmt(b, n)
    return fa if fa == fb else f"{fa}–{fb}"


def rgs(a, b, n):
    fa, fb = sg(a, n), sg(b, n)
    return fa if fa == fb else f"{fa}…{fb}"


def pl(n, one, few, many):
    n = abs(int(n))
    return one if n % 10 == 1 and n % 100 != 11 else (few if 2 <= n % 10 <= 4 and not 12 <= n % 100 <= 14 else many)


def mm(v):
    return [min(v), max(v)]


# =========================================================================== входы
def load(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


@functools.lru_cache(None)
def S():
    return load(SUMMARY)


@functools.lru_cache(None)
def SEC():
    """раздел KV-1 README: от заголовка до следующего заголовка уровня 1-3 вне блока кода (свой разбор)"""
    lines = open(README, encoding="utf-8").read().splitlines(keepends=True)
    at = [i for i, ln in enumerate(lines) if ln.startswith(HEAD)]
    assert len(at) == 1, at
    out, fence = [lines[at[0]]], False
    for ln in lines[at[0] + 1:]:
        if ln.startswith("```"):
            fence = not fence
        elif not fence and re.match(r"#{1,3} ", ln):
            break
        out.append(ln)
    return "".join(out)


def para(start):
    """строка раздела (абзац), начинающаяся с start"""
    got = [ln for ln in SEC().splitlines() if ln.startswith(start)]
    assert len(got) == 1, (start, len(got))
    return got[0]


@functools.lru_cache(None)
def raw(name):
    return load(os.path.join(HERE, name))


def v23(p):
    return raw(f"process_aws_v23_{p}_{KV}.json")


@functools.lru_cache(None)
def mrows(name):
    """uid -> слияние всех словарей сводки с этим uid (первое непустое значение поля), обход всего дерева; только с подписью, КПД и
    массой. eff, mass, fit - поля строки (fit - цель MAP-Elites; без неё КПД / масса)"""
    acc = {}

    def walk(o):
        if isinstance(o, dict):
            if isinstance(o.get("uid"), str):
                e = acc.setdefault(o["uid"], {})
                for k, v in o.items():
                    if e.get(k) is None and v is not None:
                        e[k] = v
            for v in o.values():
                walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)
    walk(raw(name))
    out = {}
    for u, e in acc.items():
        eff, mass = e.get("eff", e.get("eff_el")), e.get("mass", e.get("mass_t"))
        if e.get("label") and isinstance(eff, (int, float)) and isinstance(mass, (int, float)) and mass > 0:
            out[u] = dict(e, eff=float(eff), mass=float(mass), fit=e["fit"] if e.get("fit") is not None else eff / mass)
    return out


def rows(p):
    return mrows(f"process_aws_v23_{p}_{KV}.json")


@functools.lru_cache(None)
def fleet():
    return {r["variant"]: r for r in load(os.path.join(GTU, "fleet", "gtu_fleet_saturn20.json"))["records"]}


@functools.lru_cache(None)
def slot():
    return next(x for x in load(os.path.join(GTU, "gtu_family_results.json"))["slots"]
                if x["model"] == "Saturn 20" and x["variant"] == "генератор")


@functools.lru_cache(None)
def model():
    """факты модели в отдельном процессе (не через kv1_v23_summary): gtu_family.SCEN и FAR, варианты blocks/fuel, жёсткие отказы
    blocks/shaft для приводного пакета, funnel_l0.code_sha, оценщик make_jobs_l0 для L0 v3d KV-1 N 200 000"""
    code = r'''
import json, os, sys
gtu, here, fun = sys.argv[1:4]
for p in (gtu, here, fun):
    sys.path.insert(0, p)
cwd = os.getcwd()
import gtu_family as F
os.chdir(cwd)
from blocks import fuel as BF, shaft as BS
import funnel_l0 as L0
import funnel_space as FS
import make_jobs_l0 as J
out = dict(lineup=FS.LINEUP, kv1_point=list(FS.KV.get("KV-1", ())), scen=F.SCEN, far=F.FAR, fuel={k: v["name"] for k, v in BF.OPTIONS.items()},
           md_rej={d: [x["code"] for x in BS.static_rules(dict(shaft=dict(drive=d), build=dict(cores=1)), dict(variant="привод"))
                       if x["hard"] and not x["ok"]] for d in BS.DRIVES},
           code_sha=L0.code_sha(), v3_conv=J.V3_CONV, v3_dir=J.V3_DIR, v3d=dict(J.PROFILES["v3d"]), v3_kv1=J.v3_kv1_profile(400000))
P, S_, M_, jobs, merge = J.build(dict(J.PROFILES["v3d"], file="x.json", runs=[("KV-1", 200000)]))
t, b, _ = J.measured_v3(P["runs"])
e = J.estimate(P, S_, M_, jobs, t, b, J.SAFETY_V3)
out["est_kv1"] = dict(concepts=e["concepts"], machines=e["machines"], shards=e["shards"], machine_min=e["machine_min"],
                      exp=e["usd"]["total_expected"], up=e["upper_bound_usd"], merge=merge)
P, S_, M_, jobs, merge = J.build("v3d")
t, b, _ = J.measured_v3(P["runs"])
e = J.estimate(P, S_, M_, jobs, t, b, J.SAFETY_V3)
out["est_kv3"] = dict(exp=e["usd"]["total_expected"], up=e["upper_bound_usd"])
print(json.dumps(out, ensure_ascii=False, default=str))
'''
    r = subprocess.run([sys.executable, "-c", code, GTU, HERE, FUN], capture_output=True, text=True, timeout=300, cwd=HERE)
    assert r.returncode == 0, r.stderr[-2000:]
    m = json.loads(r.stdout.strip().splitlines()[-1])
    m["scen"] = {k: {kk: float(vv) for kk, vv in v.items()} for k, v in m["scen"].items()}
    return m


@functools.lru_cache(None)
def make_keys():
    """семьи изготовления - ключи process_space.MAKE (разбор исходника)"""
    tree = ast.parse(open(os.path.join(HERE, "process_space.py"), encoding="utf-8").read())
    node = next(n for n in tree.body if isinstance(n, ast.Assign) and any(getattr(t, "id", None) == "MAKE" for t in n.targets))
    return tuple(ast.literal_eval(k) for k in node.value.keys)


@functools.lru_cache(None)
def cool_order():
    """классы охлаждения - порядок опций гена cool process_space (U < N < K < P < C); K2 - сразу после K"""
    src = open(os.path.join(HERE, "process_space.py"), encoding="utf-8").read()
    opts = json.loads(re.search(r'id="cool", kind="cat", opts=(\[[^\]]*\])', src).group(1))
    return lambda c: (opts.index(c[0]), len(c))


# =========================================================================== подпись строки сводки -> схема (свой разбор)
@functools.lru_cache(None)
def scheme(label):
    p = [s.strip() for s in label.split(",")]
    m = re.match(r"(осевая|радиальная)×(\S+) (\S+) (\S+)", p[1])
    fam = [s for s in p if s in make_keys()]
    assert m and len(fam) == 1, label
    rec = re.search(r"(?:^|, )Р (0\.\d+) ", label)
    return dict(comp=p[0].split(" ")[0], turb=m.group(1), nt=m.group(2), cls=m.group(3), tmat=m.group(4), sc1="1-я ступень SC" in label,
                comb=p[3].split(" ")[0], drive=p[4], family=fam[0], recup=float(rec.group(1)) if rec else None, ic="ПО" in p,
                bear=next((b for b in ("лепестковые", "магнит") if b in p), None),
                pi=float(re.search(r"π([\d.]+)", label).group(1)), t41=int(re.search(r"T41 (\d+)", label).group(1)))


def scheme_txt(label):
    f = scheme(label)
    parts = [f["comp"], f"{f['turb']}×{f['nt']} {f['cls']} {f['tmat']}" + (" (1-я ступень SC)" if f["sc1"] else ""), f["comb"], f["drive"],
             f["family"]]
    parts += (["Р " + fmt(f["recup"], 2)] if f["recup"] else []) + (["ПО"] if f["ic"] else []) + ([f["bear"]] if f["bear"] else [])
    return ", ".join(parts)


@functools.lru_cache(None)
def heat_uses(label):
    """способы использования тепла выхлопа по подписи: «Р 0.xx» - рекуператор, «IBC», подготовка топлива - варианты blocks/fuel,
    название которых говорит о выхлопе"""
    fuel = [k for k, v in model()["fuel"].items() if k != "нет" and "выхлоп" in v]
    u = set()
    for t in (s.strip() for s in label.split(",")):
        if re.match(r"Р 0\.\d+", t):
            u.add("рекуператор")
        if t == "IBC":
            u.add("IBC")
        u.update(k for k in fuel if t == k or t.startswith(k + " "))
    return frozenset(u)


HEAT_ORDER = ("рекуператор", "IBC", "паровой риформинг", "сухой риформинг", "подогрев")      # старший способ - первым
HEAT_NAME = {"нет": "без утилизации", "подогрев": "подогрев топлива выхлопом", "сухой риформинг": "сухой риформинг на рециркуляте",
             "паровой риформинг": "паровой риформинг топлива", "IBC": "IBC", "рекуператор": "рекуператор"}


def heat_group(label):
    u = heat_uses(label)
    return next((k for k in HEAT_ORDER if k in u), "нет")


# =========================================================================== пакет (gtu-dropin разд. 5, сценарии gtu_family.SCEN)
def point():
    gs, s = fleet()["GS"], slot()
    return dict(G0=s["G_air"], W0=gs["exh_flow_kg_s"], T0=gs["exh_temp_C"], G_pub=gs["extra"]["inlet_airflow_kg_s"])


def tightest(dG, dW, dT):
    """самый узкий проходимый сценарий: расход (воздух и выхлоп, %) не выше alpha и прирост температуры выхлопа не выше dT"""
    sc = model()["scen"]
    ok = [k for k in ORDER if max(dG, dW) <= 100 * sc[k]["alpha"] + 1e-9 and dT <= sc[k]["dT"] + 1e-9]
    return ok[0] if ok else "не проходит"


def pkg(G1, W1, t1):
    pt = point()
    dG, dW, dT = 100 * (G1 / pt["G0"] - 1), 100 * (W1 / pt["W0"] - 1), t1 - pt["T0"]
    dGa = 100 * (G1 / pt["G_pub"] - 1)
    return dict(dG=dG, dW=dW, dT=dT, dGa=dGa, tight=tightest(dG, dW, dT), tight_a=tightest(dGa, dW, dT),
                dp_in=(G1 / pt["G0"]) ** 2, dp_ex=(W1 / pt["W0"]) ** 2 * (t1 + 273.15) / (pt["T0"] + 273.15))


@functools.lru_cache(None)
def detail_rows():
    """все строки detail_top четырёх сводок: приросты к точке пакета - из interface строки, π и T41 - из подписи"""
    pt = point()
    out = []
    for p in PROFILES:
        for r in v23(p)["detail_top"]:
            it = r["interface"]
            G1, W1, t1 = pt["G0"] * (1 + it["dG_pct"] / 100), pt["W0"] * (1 + it["dWexh_pct"] / 100), pt["T0"] + it["dEGT"]
            f = scheme(r["label"])
            out.append(dict(p=p, uid=r["uid"], cls=f["cls"], pi=f["pi"], t41=f["t41"], it=it, **pkg(G1, W1, t1)))
    return out


# =========================================================================== фрагменты по разделам (каждая функция и сверяет JSON)
def frags_passport():
    gs, md, s, mp = fleet()["GS"], fleet()["MD"], slot(), S()["model_point"]
    far = model()["far"]

    def quote(src, key):
        q = [x for x in re.findall(r"'([^']*)'", src) if key in x]
        assert q, (key, src)
        return q[0]
    G0 = round(gs["exh_flow_kg_s"] / (1 + far), 2)
    P_shaft = s["P_kW"] / s["eta_gen"]
    assert s["G_air"] == G0 == mp["G0_air"] and mp["far"] == far
    assert s["eta_gen"] == pytest.approx(0.972 * 0.985, abs=1e-6) and "0,972·0,985" in s["eta_gen_src"]
    assert s["P_shaft_kW"] == round(P_shaft) == mp["P_shaft_kW"] and s["w0"] == round(P_shaft / (gs["exh_flow_kg_s"] / (1 + far)), 1) == mp["w0"]
    assert s["rpm0"] == gs["extra"]["turbine_max_rpm"] == mp["n_pkg"] and gs["engine_kg"] is None and gs["shafts"] == "single"
    assert S()["passport"]["GS"]["eff_pct"] == gs["eff_pct"] and S()["passport"]["GS"]["inlet_airflow_kg_s"] == gs["extra"]["inlet_airflow_kg_s"]
    gen = re.sub(r"\d{4,}", lambda m_: th(int(m_.group())), gs["extra"]["gen_rpm"]).replace(" or ", " или ")
    return [
        f"GS): {th(gs['power_kW'])} кВт на клеммах, КПД {fmt(gs['eff_pct'], 1)} % («{quote(gs['sources']['eff_pct'], 'Engine efficiency')}»), "
        f"выхлоп {fmt(gs['exh_flow_kg_s'], 2)} кг/с («{quote(gs['sources']['exh_flow_kg_s'], 'Exhaust Flow')}») при {gs['exh_temp_C']} °C, "
        f"π {fmt(gs['PR'], 1)}, одновальный;",
        f"опубликована только максимальная частота {th(gs['extra']['turbine_max_rpm'])} об/мин («{quote(gs['sources']['out_rpm'], 'Max. Speed')}»)",
        f"(выход {gen} об/мин); пакет {fmt(gs['pkg_L_m'], 1)} × {fmt(gs['pkg_W_m'], 1)} × {fmt(gs['pkg_H_m'], 1)} м, {th(gs['pkg_kg'])} кг; "
        "масса двигателя не опубликована",
        f"воздух G0 = {fmt(gs['exh_flow_kg_s'], 2)} / {fmt(1 + far, 3)} = {fmt(G0, 2)} кг/с, на валу {th(round(P_shaft))} кВт (КПД генератора и "
        f"редуктора {fmt(s['eta_gen'], 3)} — допущение 0,972·0,985:",
        f"удельная работа на валу при G0 — {fmt(s['w0'], 1)} кДж/кг; частота пакета в модели — {th(s['rpm0'])} об/мин",
        # MD (абзац исполнения MD)
        f"Исполнение MD (привод, {th(md['power_kW'])} кВт на валу — «{quote(md['sources']['power_kW'], 'Output Power')}», два вала)",
        f"на валу {th(round(P_shaft))} кВт, один выход, а не к MD — {th(md['power_kW'])} кВт на валу, два вала",
        f"газогенератор до {th(md['extra']['gp_max_rpm'])}, силовая турбина до {th(md['extra']['pt_max_rpm'])} об/мин — "
        f"«{md['extra']['speed_conflict'].split('.')[0]}»",
        "Saturn 20",
    ]


def frags_profiles():
    out = []
    for p in PROFILES:
        d, R, P = v23(p), rows(p), S()["profiles"][p]
        uf, ue = max(R, key=lambda u: R[u]["fit"]), max(R, key=lambda u: R[u]["eff"])
        front = [u for u, r in R.items()
                 if not any(q["eff"] >= r["eff"] and q["mass"] <= r["mass"] and (q["eff"] > r["eff"] or q["mass"] < r["mass"]) for q in R.values())]
        trl = {}
        for u in front:
            trl[str(R[u].get("trl"))] = trl.get(str(R[u].get("trl")), 0) + 1
        assert (P["rows_stored"], P["best_fit"]["uid"], P["best_eff"]["uid"]) == (len(R), uf, ue)
        assert sorted(x["uid"] for x in P["pareto_eff_mass"]) == sorted(front) and P["pareto_trl_counts"] == dict(sorted(trl.items()))
        assert P["best_fit"]["kpd_per_t"] == R[uf]["fit"] and P["best_eff"]["eff_el"] == R[ue]["eff"]
        out.append(f"| {p} | {th(d['evals'])} | {th(d['feasible'])} ({fmt(100 * d['feasible_share'], 1)} %) | {th(d['niches']['feasible'])} | "
                   f"{len(R)} | {fmt(R[uf]['eff'], 3)}, {fmt(R[uf]['mass'], 4)}, {fmt(R[uf]['fit'], 3)}, {R[uf]['trl']} | "
                   f"{fmt(R[ue]['eff'], 3)}, {fmt(R[ue]['mass'], 4)}, {R[ue]['trl']} | "
                   f"{len(front)} ({', '.join(f'{k}: {n}' for k, n in sorted(trl.items()))}) |")
    return out


def frags_leaders():
    """строки «Схемы лидеров»: схема - из подписи, частота - n_rpm строки, воздух - G строки к G0 точки модели, флаг ползучести"""
    G0, out = point()["G0"], []
    for p in PROFILES:
        R = rows(p)
        for key, name in ((lambda u: R[u]["fit"], "КПД/т"), (lambda u: R[u]["eff"], "КПД")):
            u = max(R, key=key)
            r = R[u]
            P = S()["profiles"][p]["best_fit" if name == "КПД/т" else "best_eff"]
            assert P["uid"] == u and P["n_rpm"] == r["n_rpm"] and P["G_air"] == r["G"] and P["creep"] == r.get("creep")
            assert P["dG_pct"] == pytest.approx(100 * (r["G"] / G0 - 1), abs=0.006)
            out.append(f"- {p}, лучшая по {name} `{u}`: {scheme_txt(r['label'])}; {th(r['n_rpm'])} об/мин, воздух {sg(100 * (r['G'] / G0 - 1), 1)} % "
                       f"к G0{', флаг ползучести' if r.get('creep') else ''}.")
    # пункт TRL быстроходного вала - из trl_items строк detail_top
    hs = {(x["tech"], x["trl"], x["basis"]) for p in PROFILES for r in v23(p)["detail_top"] for x in r["trl_items"]
          if x["tech"].startswith("сменная зубчатая пара")}
    assert len(hs) == 1
    (tech, trl, basis), = hs
    assert (S()["hs_shaft_trl"]["trl"], S()["hs_shaft_trl"]["basis"]) == (trl, basis)
    out.append(f"пункт TRL {trl} модели «{basis}»; «прямой» — вал на частоте пакета, в модели {th(slot()['rpm0'])} об/мин")
    out.append(f"сменную пару редуктора пакета (TRL {trl} — оценка)")
    return out


def frags_md():
    rej = model()["md_rej"]
    ok_drives = [d for d, v in rej.items() if not v]
    assert ok_drives == ["свободная СТ"] and rej["прямой"] == ["single_shaft_md"] and rej["быстроходный"] == ["hs_generator_only"]
    out, drops = [], {}
    for p in PROFILES:
        R = rows(p)
        md = {u: r for u, r in R.items() if scheme(r["label"])["drive"] in ok_drives}
        uf, ue = max(md, key=lambda u: md[u]["fit"]), max(md, key=lambda u: md[u]["eff"])
        P = S()["profiles"][p]
        assert P["md_rule"]["drives"] == ok_drives and P["best_fit_md"]["uid"] == uf and P["best_eff_md"]["uid"] == ue
        drops[p] = 100 * (md[uf]["fit"] / max(r["fit"] for r in R.values()) - 1)
        r = md[uf]
        out.append(f"{p} `{uf}` {fmt(r['eff'], 3)} % при {fmt(r['mass'], 4)} т ({fmt(r['fit'], 3)} %/т, TRL {r['trl']})")
    out.append("со свободной СТ КПД на тонну ниже на " + ", ".join(f"{fmt(-v, 1)} % ({p})" for p, v in drops.items()))
    # лидеры КПД/т всех профилей - быстроходный вал (вывод 3)
    assert all(scheme(rows(p)[max(rows(p), key=lambda u: rows(p)[u]["fit"])]["label"])["drive"] == "быстроходный" for p in PROFILES)
    out.append("Лидеры КПД на тонну во всех четырёх профилях — с быстроходным валом")
    return out


@functools.lru_cache(None)
def front_all():
    allr = [(p, u, r) for p in PROFILES for u, r in rows(p).items()]
    fr = [(p, u, r) for p, u, r in allr if not any(q["eff"] >= r["eff"] and q["mass"] <= r["mass"] and (q["eff"] > r["eff"] or q["mass"] < r["mass"])
                                                   for _, _, q in allr)]
    return sorted(fr, key=lambda x: (x[2]["mass"], -x[2]["eff"]))


def frags_front():
    fr = front_all()
    pa = S()["pareto_all"]
    assert [(x["profile"], x["uid"]) for x in pa] == [(p, u) for p, u, _ in fr]
    profs = sorted({p for p, _, _ in fr}, key=PROFILES.index)
    trl = {}
    for _, _, r in fr:
        trl[r["trl"]] = trl.get(r["trl"], 0) + 1
    first, last = fr[0][2], fr[-1][2]
    out = [f"Общий фронт «КПД — масса» всех четырёх сводок — {len(fr)} {pl(len(fr), 'точка', 'точки', 'точек')}, "
           + (f"все из профиля {profs[0]}" if len(profs) == 1 else "из профилей")
           + f": от {fmt(first['eff'], 3)} % при {fmt(first['mass'], 4)} т (TRL {first['trl']}) до {fmt(last['eff'], 3)} % при "
           f"{fmt(last['mass'], 4)} т (TRL {last['trl']}); TRL на фронте: " + ", ".join(f"{t} — {n}" for t, n in sorted(trl.items())) + "."]
    groups = {}
    for p, u, r in fr:
        groups.setdefault(heat_group(r["label"]), []).append(r)
        assert next(x for x in pa if x["uid"] == u)["heat_use"] == heat_group(r["label"])
        assert set(next(x for x in pa if x["uid"] == u)["heat_uses"]) == heat_uses(r["label"])
    G = {g["heat_use"]: g for g in S()["pareto_groups"]}
    assert set(G) == set(groups)
    for g, rr in groups.items():
        ff = [scheme(r["label"]) for r in rr]
        also = {}
        for r in rr:
            for k in heat_uses(r["label"]) - {g}:
                also[k] = also.get(k, 0) + 1
        rec = [f["recup"] for f in ff if f["recup"]]
        J = G[g]
        assert (J["n"], J["mass_t"], J["eff_el"], J["trl"]) == (len(rr), mm([r["mass"] for r in rr]), mm([r["eff"] for r in rr]),
                                                                mm([r["trl"] for r in rr]))
        assert (J["combustor"], J["tmat"], J["family"], J["recup"]) == (sorted({f["comb"] for f in ff}), sorted({f["tmat"] for f in ff}),
                                                                          sorted({f["family"] for f in ff}), mm(rec) if rec else None)
        assert dict(J["also"]) == also
        t = (f"{HEAT_NAME[g]} — {len(rr)} {pl(len(rr), 'точка', 'точки', 'точек')}, {rg(*mm([r['mass'] for r in rr]), 4)} т, КПД "
             f"{rg(*mm([r['eff'] for r in rr]), 3)} %, TRL {rg(*mm([r['trl'] for r in rr]), 0)}, камеры {', '.join(sorted({f['comb'] for f in ff}))}, "
             f"лопатки {', '.join(sorted({f['tmat'] for f in ff}))}, изготовление: {', '.join(sorted({f['family'] for f in ff}))}")
        if rec:
            t += f", степень регенерации {fmt(min(rec), 2)}–{fmt(max(rec), 2)}"
        if also:
            t += " (из них ещё и " + ", ".join(f"{HEAT_NAME[k]} — {also[k]}" for k in reversed(HEAT_ORDER) if k in also) + ")"
        out.append(t)
    # лёгкий конец фронта и «КПД выше X - только с рекуператором»
    light = [r for g in ("нет", "подогрев") for r in groups.get(g, [])]
    heavy = [r for g, rr in groups.items() if g not in ("нет", "подогрев") for r in rr]
    assert max(r["mass"] for r in light) < min(r["mass"] for r in heavy)
    lf = {k: sorted({scheme(r["label"])[k] for r in light}) for k in ("family", "tmat", "comb")}
    assert all(len(v) == 1 for v in lf.values()) and {r["trl"] for r in light} == {3}
    top = max(r["eff"] for p, u, r in fr if "рекуператор" not in heat_uses(r["label"]))
    assert all("рекуператор" in heat_uses(r["label"]) for _, _, r in fr if r["eff"] > top)
    names = [{"нет": "без утилизации", "подогрев": "с подогревом топлива выхлопом"}[g] for g in ("нет", "подогрев") if g in groups]
    out.append(f"Лёгкий конец фронта — {' и '.join(names)} ({len(light)} {pl(len(light), 'точка', 'точки', 'точек')}, до "
               f"{fmt(max(r['mass'] for r in light), 4)} т) — только изготовление «{lf['family'][0]}», лопатки {lf['tmat'][0]} и камеры "
               f"{lf['comb'][0]} (TRL 3); КПД выше {fmt(top, 3)} % на фронте — только с рекуператором.")
    return out


def frags_package():
    D, pk, sc = detail_rows(), S()["package_detail_top"], model()["scen"]
    n = len(D)
    assert pk["n"] == n and sc == S()["scenarios"]
    cnt = {k: sum(1 for r in D if r["tight"] in ORDER[:i + 1]) for i, k in enumerate(ORDER)}
    cnt_a = {k: sum(1 for r in D if r["tight_a"] in ORDER[:i + 1]) for i, k in enumerate(ORDER)}
    assert pk["pass_counts"] == cnt and pk["pass_counts_inlet_pub"] == cnt_a
    rG, rW, rT, rA = mm([r["dG"] for r in D]), mm([r["dW"] for r in D]), mm([r["dT"] for r in D]), mm([r["dGa"] for r in D])
    assert pk["ranges"]["dG_pct"] == pytest.approx(rG, abs=0.006) and pk["ranges"]["dWexh_pct"] == pytest.approx(rW, abs=0.006)
    assert pk["ranges"]["dEGT"] == pytest.approx(rT, abs=0.06) and pk["dG_pct_inlet_pub"] == pytest.approx(rA, abs=0.006)
    assert rG[1] < 0 and rW[1] < 0                     # «Все … строки берут меньше воздуха и дают меньше выхлопа»
    by_uid = {(r["profile"], r["uid"]): r for r in pk["rows"]}
    for r in D:
        J = by_uid[(r["p"], r["uid"])]
        assert (J["tightest"], J["tightest_inlet_pub"], J["PR"], J["T41"], J["cool"]) == (r["tight"], r["tight_a"], r["pi"], r["t41"], r["cls"])
        assert J["dp_inlet_x"] == pytest.approx(r["dp_in"], abs=6e-4) and J["dp_exhaust_x"] == pytest.approx(r["dp_ex"], abs=6e-4)
    pt = point()

    def scl(k):
        a = 100 * sc[k]["alpha"]
        return f"{sg(a, 0) if a else fmt(a, 0)} %, {sg(sc[k]['dT'], 0)} °C"
    out = [f"строки `detail_top` всех сводок, {n} {pl(n, 'запись', 'записи', 'записей')} с деталями;",
           f"воздух {rgs(*rG, 1)} %, выхлоп {rgs(*rW, 1)} %, температура выхлопа {rgs(*rT, 1)} °C к {pt['T0']} °C. Проходят: "
           + ", ".join(f"{k} ({scl(k)}) — {cnt[k]}" for k in ORDER) + f" из {n}. Все {n} {pl(n, 'строка', 'строки', 'строк')} берут меньше",
           f"(удельная работа выше нужной {fmt(slot()['w0'], 1)} кДж/кг на валу)"]
    head = {"строгий": "Строгий", "базовый": "Базовый (и не строгий)", "мягкий": "Только мягкий", "не проходит": "Ни один"}
    groups = {}
    for r in D:
        groups.setdefault(r["tight"], []).append(r)
    JG = {g["tightest"] if g["tightest"] else "не проходит": g for g in pk["egt_groups"]}
    assert set(JG) == set(groups)
    for k in ORDER + ("не проходит",):
        if k not in groups:
            continue
        rr = groups[k]
        assert JG[k]["n"] == len(rr) and JG[k]["dEGT"] == pytest.approx(mm([r["dT"] for r in rr]), abs=0.06)
        t = f"{head[k]} — {len(rr)} (выхлоп {rgs(*mm([r['dT'] for r in rr]), 1)} °C): "
        parts = []
        for c in sorted({r["cls"] for r in rr}):
            rc = [r for r in rr if r["cls"] == c]
            J = JG[k]["cool"][c]
            assert (J["n"], J["PR"], J["T41"]) == (len(rc), mm([r["pi"] for r in rc]), mm([r["t41"] for r in rc]))
            t41 = mm([r["t41"] for r in rc])
            parts.append(f"класс {c} — {len(rc)} при π {rg(*mm([r['pi'] for r in rc]), 2)} и T41 "
                         f"{t41[0] if t41[0] == t41[1] else f'{t41[0]}–{t41[1]}'} °C")
        out.append(t + ", ".join(parts) + ".")
    # «Холодный выхлоп дают высокое π при классе K или умеренная T41 при классе N»; горячий конец (только мягкий)
    st, not_st = groups["строгий"], [r for r in D if r["tight"] != "строгий"]
    assert {r["cls"] for r in st} == {"K", "N"}
    assert min(r["pi"] for r in st if r["cls"] == "K") > max(r["pi"] for r in not_st if r["cls"] == "K")
    assert max(r["t41"] for r in st if r["cls"] == "N") < min(r["t41"] for r in not_st)
    out.append("Холодный выхлоп дают высокое π при классе K или умеренная T41 при классе N;")
    hot = groups["мягкий"]
    hc = sorted({r["cls"] for r in hot})
    out.append(f"{' и '.join(hc)} при π {rg(*mm([r['pi'] for r in hot]), 2)} и T41 {min(r['t41'] for r in hot)}–{max(r['t41'] for r in hot)} °C "
               f"греют выхлоп на {fmt(min(r['dT'] for r in hot), 0)}–{fmt(max(r['dT'] for r in hot), 0)} °C.")
    # опубликованный вход 5,8 кг/с
    gs, md = fleet()["GS"], fleet()["MD"]
    q_in = [x for x in re.findall(r"'([^']*)'", gs["sources"]["inlet_airflow_kg_s"]) if "Inlet Airflow" in x][0]
    q_md = [x for x in re.findall(r"'([^']*)'", md["sources"]["inlet_airflow_kg_s"]) if "Inlet Airflow" in x][0]
    gp = fmt(pt["G_pub"], 1)
    out.append(f"в паспорте воздух на входе опубликован {gp} кг/с («{q_in}») при выхлопе {fmt(pt['W0'], 2)} (расхождение отмечено в паспорте; "
               f"у исполнения MD — {fmt(md['extra']['inlet_airflow_kg_s'], 1)} кг/с, «{q_md}» — сверить с изготовителем); к {gp} кг/с воздух строк "
               f"{rgs(*rA, 1)} %, и строгий сценарий проходят {cnt_a['строгий']} из {n} вместо {cnt['строгий']} (базовый — {cnt_a['базовый']}, "
               f"мягкий — {cnt_a['мягкий']}).")
    # выводы 2 и 5
    stK = [r for r in st if r["cls"] == "K"]
    out.append(f"строгий сценарий проходят только класс K при π {rg(*mm([r['pi'] for r in stK]), 1)} или класс N при T41 до "
               f"{max(r['t41'] for r in st if r['cls'] == 'N')} °C. Лидеры КПД на тонну с низким π и классами {'/'.join(hc)} греют выхлоп на "
               f"{fmt(min(r['dT'] for r in hot), 0)}–{fmt(max(r['dT'] for r in hot), 0)} °C")
    out.append(f"5. Расход на входе паспорта ({gp} кг/с) расходится с выхлопом ({fmt(pt['W0'], 2)} кг/с): к {gp} кг/с строгий сценарий проходят "
               f"{cnt_a['строгий']} из {n}, а не {cnt['строгий']}.")
    # справка: выбор семейства gtu_family (слот Saturn 20 генератор, строгий)
    fr = slot()["строгий"]
    assert S()["family_ref"]["строгий"]["dEGT"] == fr["dEGT"]
    out.append(f"строгий сценарий — {fr['arch']} {fr['cool']}, π {fmt(fr['PR'], 1)}, T41 {fr['T41']} °C, КПД {fmt(fr['eta'], 1)} %, воздух "
               f"{sg(fr['dG'], 1)} %, выхлоп {sg(fr['dEGT'], 0)} °C, вал {th(fr['n_out'])} об/мин ({fr['rpm_fit']}).")
    return out


# =========================================================================== кандидаты и повторы
@functools.lru_cache(None)
def replays():
    out = {}
    for f in sorted(os.listdir(os.path.join(HERE, "kv1_replay"))):
        r = load(os.path.join(HERE, "kv1_replay", f))
        out[r["uid"]] = r
    return out


@functools.lru_cache(None)
def cands():
    allr = {(p, u): r for p in PROFILES for u, r in rows(p).items()}
    c1 = max(allr, key=lambda k: allr[k]["eff"])
    c2 = max(allr, key=lambda k: allr[k]["fit"])
    tmax = max(r.get("trl") or 0 for r in allr.values())
    co, crk = cool_order(), {False: 0, None: 1, True: 2}
    c3 = min((k for k, r in allr.items() if r.get("trl") == tmax),
             key=lambda k: (PROFILES.index(k[0]), co(scheme(allr[k]["label"])["cls"]), crk[allr[k].get("creep")], -allr[k]["fit"]))
    out = []
    for role, (p, u) in (("лучший КПД на клеммах", c1), ("лучший КПД на тонну", c2), ("самый консервативный по TRL", c3)):
        r = allr[(p, u)]
        rp = replays().get(u)
        if rp:      # повтор острова: стык пакета - по записи повтора
            it = rp["detail"]["interface"]
            G1, W1, t1, items, trl = it["G_air"], it["W_exh"], it["EGT_C"], rp["detail"]["trl_items"], rp["detail"]["trl"]
            n_rpm = rp["detail"]["n_rpm"]
        else:       # без повтора - interface строки detail_top
            dt = next(x for x in v23(p)["detail_top"] if x["uid"] == u)
            it, pt = dt["interface"], point()
            G1, W1, t1 = pt["G0"] * (1 + it["dG_pct"] / 100), pt["W0"] * (1 + it["dWexh_pct"] / 100), pt["T0"] + it["dEGT"]
            items, trl, n_rpm = dt["trl_items"], dt["trl"], r["n_rpm"]
        assert trl == r["trl"]
        low = {}
        for x in items:
            if x["trl"] == trl:     # «rdc» и «камера: RDC» - один пункт «камера RDC»
                low.setdefault(x["tech"].split(": ")[-1].lower().replace(" ", "_"), x["tech"])
        names = ["камера " + t.split(": ", 1)[1] if t.startswith("камера: ") else t.replace("_", " ") for t in
                 (next((x["tech"] for x in items if x["trl"] == trl and x["tech"].startswith("камера: ") and
                        x["tech"].split(": ")[-1].lower().replace(" ", "_") == k), v) for k, v in low.items())]
        out.append(dict(role=role, p=p, uid=u, r=r, rp=rp, it=it, n_rpm=n_rpm, pkg=pkg(G1, W1, t1), G1=G1, W1=W1, t1=t1, limiting=names))
    return out


def frags_candidates():
    gs = fleet()["GS"]
    out = []
    J = {c["role"]: c for c in S()["candidates"]}
    for c in cands():
        r, k, x = c["r"], c["pkg"], J[c["role"]]
        assert (x["profile"], x["uid"], x["eff_el"], x["mass_t"], x["kpd_per_t"], x["trl"]) == (c["p"], c["uid"], r["eff"], r["mass"], r["fit"], r["trl"])
        assert x["package"]["tightest"] == k["tight"] and x["package"]["inlet_pub"]["tightest"] == k["tight_a"]
        assert x["package"]["dG_pct"] == pytest.approx(k["dG"], abs=0.006) and x["package"]["dEGT"] == pytest.approx(k["dT"], abs=0.06)
        assert x["package"]["P_margin_at_G_cap_pct"] == c["it"]["P_margin_at_G_cap_pct"] and x["trl_limiting"] == c["limiting"]
        fuel = 100 * (gs["eff_pct"] / r["eff"] - 1)
        assert x["vs_passport"]["fuel_same_power_pct"] == pytest.approx(fuel, abs=0.006)
        out.append(f"| {c['role']} | {c['p']} `{c['uid']}` | {fmt(r['eff'], 3)} ({sg(r['eff'] - gs['eff_pct'], 2)}) | {fmt(r['mass'], 4)} | "
                   f"{fmt(r['fit'], 3)} | {r['trl']} | {scheme_txt(r['label'])} | {th(c['n_rpm'])} | {sg(k['dG'], 1)} % / {sg(k['dW'], 1)} % / "
                   f"{sg(k['dT'], 1)} °C | {k['tight']} |")
        out.append(f"Топливо {sg(fuel, 1)} %. Запас мощности при расходе на допуске пакета — {sg(c['it']['P_margin_at_G_cap_pct'], 1)} %. "
                   f"К опубликованному входу {fmt(point()['G_pub'], 1)} кг/с воздух {sg(k['dGa'], 1)} %, сценарий — {k['tight_a']}. "
                   f"TRL {r['trl']} ограничивают: {', '.join(c['limiting'])}.")
    out.append(f"точка модели {th(slot()['P_kW'])} кВт на клеммах")
    # повторы острова
    for c in cands():
        rp = c["rp"]
        if not rp:
            continue
        d, k, r = rp["detail"], c["pkg"], c["r"]
        ok = abs(d["fitness"] - r["fit"]) <= 1e-3 and abs(d["eff_el"] - r["eff"]) <= 1e-3 and abs(d["mass_t"] - r["mass"]) <= 1e-4
        env, pt = d["envelope_m"], fleet()["GS"]
        Wf, Hf = env["W"] <= pt["pkg_W_m"], env["H"] <= pt["pkg_H_m"]
        x = next(y for y in S()["candidates"] if y["uid"] == c["uid"])
        assert x["replay"]["reproduced"] == ok and x["replay"]["evals_replayed"] == rp["evals_replayed"]
        assert x["package"]["envelope_vs_pkg"]["W_fits"] == Wf and x["package"]["envelope_vs_pkg"]["H_fits"] == Hf
        hx = "; ".join(f"{n}: сердцевина {fmt(v['V_core_m3'], 2)} м³, {fmt(v['mass_kg'] / 1000, 2)} т" for n, v in (d.get("hx") or {}).items())
        out.append(f"Повтор острова `{c['uid']}` ({th(rp['evals_replayed'])} {pl(rp['evals_replayed'], 'оценка', 'оценки', 'оценок')}, КПД/т, КПД и "
                   f"масса совпали со сводкой: {'да' if ok else 'НЕТ'}): воздух {fmt(c['G1'], 3)} кг/с ({sg(k['dG'], 1)} %), выхлоп {fmt(c['W1'], 3)} кг/с "
                   f"({sg(k['dW'], 1)} %) при {fmt(c['t1'], 1)} °C ({sg(k['dT'], 1)} °C), сценарий — {k['tight']}, к входу {fmt(point()['G_pub'], 1)} кг/с — "
                   f"{k['tight_a']}; потери тракта: вход ×{fmt(k['dp_in'], 3)}, выхлоп ×{fmt(k['dp_ex'], 3)}; двигатель по модели массы "
                   f"{fmt(d['L_engine_m'], 2)} м × ⌀{fmt(d['D_case_max_m'], 2)} м")
        out.append(f"{fmt(env['L'], 2)} × {fmt(env['W'], 2)} × {fmt(env['H'], 2)} м (ширина пакета {fmt(pt['pkg_W_m'], 1)} м — "
                   f"{'входит' if Wf else 'не входит'}, высота {fmt(pt['pkg_H_m'], 1)} м — {'входит' if Hf else 'не входит'})"
                   + (f"; теплообменники — {hx}" if hx else "") + f"; TRL ограничивают: {', '.join(c['limiting'])}; ресурс по кривой ×2 "
                   f"{th(round(d['life_x2_h']))} ч.")
    # выводы 1 и 4
    ce, cf, cc = cands()
    P = {p: rows(p) for p in PROFILES}
    best = {p: max(R.values(), key=lambda r: r["eff"]) for p, R in P.items()}
    assert all(b["eff"] > gs["eff_pct"] for b in best.values())          # «обходит Saturn 20 GS … в каждом профиле»
    bs, fe, fc = best["simple"], scheme(ce["r"]["label"]), scheme(cc["r"]["label"])
    assert not scheme(bs["label"])["recup"] and fe["recup"] and fe["tmat"] == "SC"
    out.append(f"1. По КПД KV-1 обходит Saturn 20 GS ({fmt(gs['eff_pct'], 1)} %) в каждом профиле: без рекуператора, лопатки "
               f"{scheme(bs['label'])['tmat']} (simple) — до {fmt(bs['eff'], 3)} % ({sg(bs['eff'] - gs['eff_pct'], 1)} п. п.), с рекуператором "
               f"{fmt(fe['recup'], 2)} и монокристаллом (full) — {fmt(ce['r']['eff'], 3)} % ({sg(ce['r']['eff'] - gs['eff_pct'], 1)} п. п., топливо "
               f"{sg(100 * (gs['eff_pct'] / ce['r']['eff'] - 1), 1)} %) ценой массы {fmt(ce['r']['mass'], 2)} т против {fmt(cc['r']['mass'], 2)} т у литой схемы.")
    k = cc["pkg"]
    sc = model()["scen"]["строгий"]
    only_flow = k["tight"] != "строгий" and k["dT"] <= sc["dT"] and max(k["dG"], k["dW"]) > 100 * sc["alpha"]
    creep = (cc["rp"] or {}).get("detail", {}).get("creep") or cc["r"].get("creep")
    cw = re.search(r"creep_cw: ([^,]+),", v23("simple")["top_no_creep"]["rule"]).group(1)
    assert S()["creep_flag"]["text"] == cw
    out.append(f"4. Расчётная точка первого образца — `{cc['uid']}` ({fc['family']}, лопатки {fc['tmat']}; TRL {cc['r']['trl']}, "
               f"{fmt(cc['r']['eff'], 3)} %, {fmt(cc['r']['mass'], 2)} т): узкий профиль {cc['p']}, класс {fc['cls']}, π {fmt(fc['pi'], 1)}, "
               f"T41 {fc['t41']} °C. Повтор острова: воздух {sg(k['dG'], 1)} % к G0 (к опубликованным {fmt(point()['G_pub'], 1)} кг/с — "
               f"{sg(k['dGa'], 1)} %), выхлоп {sg(k['dW'], 1)} %, его температура {sg(k['dT'], 1)} °C — сценарий {k['tight']}"
               + (": строгий не проходит только по расходу — у этой точки, в отличие от строк `detail_top`, ограничивает расход, а не выхлоп"
                  if only_flow else "")
               + f"; потери входа ×{fmt(k['dp_in'], 3)}, запас мощности при расходе на допуске пакета {sg(cc['it']['P_margin_at_G_cap_pct'], 1)} %"
               + (f"; флаг ползучести — {cw.replace('300-400', '300–400')}, нужен расчёт ползучести" if creep else "")
               + f"; TRL ограничивают: {', '.join(cc['limiting'])}. `{ce['uid']}` — цель по КПД следующей ступени (рекуператор, SC): повтор "
               f"острова — воздух {sg(ce['pkg']['dG'], 1)} %, выхлоп {fmt(ce['t1'], 0)} °C ({sg(ce['pkg']['dT'], 0)} °C), сценарий "
               f"{ce['pkg']['tight']};")
    out.append(f"`{cf['uid']}` (TRL {cf['r']['trl']}: {', '.join(cf['limiting'])}) — направление, не точка первого образца.")
    return out


def frags_earlier():
    names = {"v1 full": "process_aws_KV-1.json", "v1 simple": "process_aws_simple_KV-1.json",
             "v1 simple_plus": "process_aws_simple_plus_KV-1.json", "v2 full": "process_aws_v2_full_KV-1.json",
             "v2 simple": "process_aws_v2_simple_KV-1.json", "v2 simple_plus": "process_aws_v2_simple_plus_KV-1.json"}
    assert list(S()["earlier_runs"]) == list(names)
    out = []
    for k, f in names.items():
        d, R = raw(f), mrows(f)
        b = d["best"]
        ue = max(R, key=lambda u: R[u]["eff"])
        E = S()["earlier_runs"][k]
        assert (E["evals"], E["best_fit"]["uid"], E["best_eff_stored"]["uid"]) == (d["evals"], b["uid"], ue)
        out.append(f"| {k} (`{f}`) | {th(d['evals'])} | {fmt(b['eff'], 3)}, {fmt(b['mass'], 4)}, {fmt(b['fit'], 3)}, {b['trl']} | "
                   f"{fmt(R[ue]['eff'], 3)}, {fmt(R[ue]['mass'], 4)}, {R[ue]['trl']} |")
    return out


# =========================================================================== воронка
def l0(rel):
    return load(os.path.join(FUN, rel))


def growth(d):
    """прирост допустимых ниш последнего удвоения: новые ниши строки N / допустимые ниши строки N/2 (правило make_jobs_l0: «при N/2»)"""
    rr = [r for r in d["convergence"]["rows"] if r["N"] <= d["n"]]
    a, b = rr[-2], rr[-1]
    assert abs(b["N"] / a["N"] - 2) < 1e-3                 # предыдущая строка - выборка вдвое меньше
    return b["new_feasible_niches_vs_half"], a["feasible_niches"], b["new_feasible_niches_vs_half"] / a["feasible_niches"]


def frags_funnel():
    M, F, out = model(), S()["funnel"], []
    h = F["have"]
    r200, r400 = l0("l0_aws_v3/funnel_l0_results_KV-1_n200000.json"), l0("l0_aws_v3/funnel_l0_results_KV-1_n400000.json")
    rc1 = l0("l0_aws_v3c/funnel_l0_results_KV-1_n200000.json")
    assert M["v3_kv1"].get("out_dir") is None and M["v3_dir"] == "l0_aws_v3"
    s0 = r200["selection"]
    assert (h["funnel_point"]["lineup"], h["funnel_point"]["KV1"]) == (M["lineup"], M["kv1_point"])
    out.append(f"точка `funnel_space.KV` KV-1 = {' '.join(M['kv1_point'])} (раскладка {M['lineup']}); ")
    out.append(f"прогоны L0 v3 KV-1 — N {th(r200['n'])} и {th(r400['n'])} (`{M['v3_dir']}/`, допустимых {fmt(100 * r200['summary']['feasible_share'], 1)} %, "
               f"отбор {th(s0['n_selected'])} и {th(r400['selection']['n_selected'])} при цели {th(s0['target'])}), v3c — N {th(rc1['n'])}; шаг "
               f"сходимости `make_jobs_l0.py --v3-kv1 N` (пишет в `{M['v3_dir']}/`")
    # «Нет» 1: профиль v3d для KV-1 - как v3d (части, машины, слияние)
    v3d = M["v3d"]
    assert "KV-1" not in str(v3d["runs"]) and "KV-3" in str(v3d["runs"])
    out.append(f"шаг --v3-kv1 пишет в {M['v3_dir']}/ (записи прогонов v3). Нужен профиль runs=[(\"KV-1\", 200000)], {v3d['shards']} частей, "
               f"{v3d['machines']} машин, out_dir {v3d['out_dir']}, merge top {v3d['merge']['top']} / target {v3d['merge']['target']} (как v3d) → "
               f"jobs_l0_v3d_kv1.json и команда слияния merge_l0.py --kv KV-1 --n 200000 --out-dir routes/gtu/funnel/{v3d['out_dir']}.")
    # «Нет» 2: отпечатки кода L0
    sel = sorted({x["merge_checks"]["code_sha"] for x in (r200, r400, rc1)})
    held = sorted(f for f in os.listdir(os.path.join(ROOT, ".agent", "held", "2026-12-10")) if f.endswith(".patch"))
    src = open(os.path.join(FUN, "funnel_l0.py"), encoding="utf-8").read()
    files = ast.literal_eval(re.search(r"def code_sha\(\):.*?for f in (\([^)]*\)):", src, re.S).group(1))
    p2 = re.findall(r"^diff --git a/routes/gtu/funnel/(\S+) ", open(os.path.join(ROOT, ".agent", "held", "2026-12-10", held[1]), encoding="utf-8").read(), re.M)
    both = [f for f in files if f in p2]
    assert M["code_sha"] == h["l0_code_sha_now"] and M["code_sha"] not in sel and both and held[1].startswith("0002")
    out.append(f"отпечаток кода L0 на дату сводки {M['code_sha']} (тест сводки сверяет его с текущим кодом); отборы KV-1 v3 и v3c — {', '.join(sel)}: "
               f"уровень 1 их не примет (funnel_l1.load_select); code_sha читает {' и '.join(both)}, которые правит патч 0002 (.agent/held/2026-12-10)")
    out.append(f"1. Дождаться слияния патчей {'/'.join(f[:4] for f in held)} (L1 v3.5 r5, v3.6; .agent/held/2026-12-10)")
    assert [f[:4] for f in held] == ["0001", "0002"] and "v35-r5" in held[0] and "v36" in held[1]
    # «Нет» 3: уровень 1 - только KV-3, KV-1 - масштабированием TOP_N отобранных
    jl1 = load(os.path.join(FUN, "jobs_l1_v35.json"))
    src_m1 = open(os.path.join(FUN, "merge_l1.py"), encoding="utf-8").read()
    top_n = int(re.search(r"^TOP_N = (\d+)", src_m1, re.M).group(1))
    assert "select_KV-3" in jl1["jobs"][0]["command"] and "--kv KV-3" in jl1["merge"]["command"]
    assert re.search(r"def run_merge\(.*?scale_kv=\(\"KV-1\"", src_m1, re.S)
    out.append(f"KV-1 входит в воронку только масштабированием {top_n} отобранных KV-3 (merge_l1.scale")
    # «Нет» 4: колёса калибровки L1 против колёс KV-1
    cal = load(os.path.join(FUN, "l1_calib_3d.json"))["wheels"]
    kv = set()
    for s in {w["source"] for w in cal}:
        with gzip.open(os.path.join(ROOT, s), "rt", encoding="utf-8") as f:
            kv.add(json.load(f)["source"]["kv"])
    wh = [(c["D2_m"], r["n_rpm"], c["U2_ms"]) for p in PROFILES for r in v23(p)["detail_top"] for c in r["compressor"] if c["type"] == "Ц"]
    for d2, n, u2 in wh + [(w["D2"], w["rpm"], w["U2"]) for w in cal]:
        assert u2 == pytest.approx(math.pi * d2 * n / 60, rel=2e-3)        # U2 = π·D2·n/60
    kD, kN, kU = mm([x[0] for x in wh]), mm([x[1] for x in wh]), mm([x[2] for x in wh])
    cD, cN, cU = mm([w["D2"] for w in cal]), mm([w["rpm"] for w in cal]), mm([w["U2"] for w in cal])
    assert kD[1] < cD[0] and kN[0] > cN[1]                                  # «вне диапазона KV-1 по размеру и частоте»
    up = "не выше калибровки" if kU[1] <= cU[1] else "выше калибровки"
    lo = f", низ ниже её нижнего края ({kU[0]:.0f} < {cU[0]:.0f})" if kU[0] < cU[0] else ""

    def r0(v):
        return "–".join(th(round(x)) for x in v)
    out.append(f"калибровка прочности L1 (l1_calib_3d.json, {len(cal)} колёс 3D {', '.join(sorted(kv))}) — вне диапазона KV-1 по размеру и частоте: "
               f"D2 центробежных колёс KV-1 (detail_top, колёс — {len(wh)}) {rg(*kD, 3)} м против {rg(*cD, 3)}, {r0(kN)} об/мин против {r0(cN)}; "
               f"по окружной скорости U2 {r0(kU)} м/с против {r0(cU)} — верх {up}{lo}.")
    # «Нет» 5: отбор KV-1 больше M уровня 1
    src_l1 = open(os.path.join(FUN, "make_jobs_l1.py"), encoding="utf-8").read()
    M1 = int(re.search(r'PROFILES\["v35"\] = dict\([^)]*?\bM=(\d+)', src_l1, re.S).group(1))
    assert s0["n_selected"] > M1 and s0["K_per_niche"] == 1
    out.append(f"отбор KV-1 v3 при N {th(r200['n'])} — {th(s0['n_selected'])} записей при цели {th(s0['target'])} (ниш {th(s0['feasible_niches'])}, "
               f"по одной на нишу): M уровня 1 = {th(M1)} обрежет отбор")
    # план, п. 3: сходимость
    n2, h2, sh2 = growth(r200)
    n4, h4, sh4 = growth(r400)
    g = h["l0_runs"][0]["convergence_growth"][-1]
    assert (g["new_niches"], g["niches_half"]) == (n2, h2) and g["share"] == pytest.approx(sh2, abs=6e-5) and sh2 < M["v3_conv"]
    out.append(f"3. N = {th(r200['n'])}: по правилу сходимости v3 (прирост допустимых ниш при удвоении < {fmt(100 * M['v3_conv'], 0)} %) KV-1 v3 "
               f"сошёлся уже при {th(r200['n'])} ({th(n2)} новых из {th(h2)} = {fmt(100 * sh2, 1)} %); {th(r400['n'])} дал {th(n4)} новых ниш "
               f"({fmt(100 * sh4, 2)} %).")
    # план, п. 5: лидеры КПД/т - их признаки
    lead = [scheme(rows(p)[max(rows(p), key=lambda u: rows(p)[u]["fit"])]["label"]) for p in PROFILES]
    out.append("попадают ли ниши лидеров КПД на тонну процесса v2.3 KV-1 (компрессор " + ", ".join(sorted({x["comp"] for x in lead}))
               + "; турбина " + ", ".join(sorted({x["turb"] for x in lead})) + "; камеры " + ", ".join(sorted({x["comb"] for x in lead}))
               + "; вал " + ", ".join(sorted({x["drive"] for x in lead})) + ")")
    return out


def _ledger(suffix):
    st, en = {}, {}
    with open(LEDGER, encoding="utf-8") as f:
        for line in f:
            if suffix in line:
                d = json.loads(line)
                if not str(d.get("run_id", "")).endswith(suffix):
                    continue
                if d["ev"] == "launch":
                    st[d["iid"]] = d
                elif d["ev"] == "end":
                    en[d["iid"]] = d["t_end"]
    mins = sum((en[i] - d["t_launch"]) / 60 for i, d in st.items())
    usd = sum((en[i] - d["t_launch"]) / 3600 * (d["spot_usd_h"] + d["ebs_usd_h"] + d["ip_usd_h"]) for i, d in st.items())
    return dict(run_id=next(iter(st.values()))["run_id"], n=len(st), mins=mins, usd=usd, xfer=sum(d["xfer_usd"] or 0 for d in st.values()),
                xmax=max(d["xfer_usd"] or 0 for d in st.values()), regions=sorted({d["region"] for d in st.values()}))


def frags_cost():
    F, M = S()["funnel"], model()
    el = lambda rel: sum(c["elapsed_s"] for c in l0(rel)["timing"]["calls"]) / 60          # noqa: E731 - минуты счёта (настенное время частей)
    a9, a0 = _ledger("-9da4"), _ledger("-09d9")
    c400 = el("l0_aws_v3/funnel_l0_results_KV-1_n400000.json")
    n400 = l0("l0_aws_v3/funnel_l0_results_KV-1_n400000.json")["n"]
    k0 = (a0["mins"] - c400) + c400 * 200000 / n400
    k0u = k0 * a0["usd"] / a0["mins"]
    ratio = el("l0_aws_v3c/funnel_l0_results_KV-1_n200000.json") / el("l0_aws_v3c/funnel_l0_results_KV-3_n200000.json")
    c3 = el("l0_aws_v3d/funnel_l0_results_KV-3_n200000.json")
    k9 = (a9["mins"] - c3) + c3 * ratio
    k9u = k9 * a9["usd"] / a9["mins"]
    e1, e3 = M["est_kv1"], M["est_kv3"]
    jl0 = load(os.path.join(FUN, "jobs_l0_v3d_kv3.json"))["estimate"]
    jl1 = load(os.path.join(FUN, "jobs_l1_v35.json"))["estimate"]
    assert (e3["exp"], e3["up"]) == (jl0["usd"]["total_expected"], jl0["upper_bound_usd"])          # оценщик проверен на KV-3
    E = F["cost_kv1_l0_estimator"]["kv1_v3d_200000"]
    assert (E["machines"], E["machine_min"], E["total_expected_usd"], E["upper_bound_usd"]) == (e1["machines"], e1["machine_min"], e1["exp"], e1["up"])
    xmax = max(a9["xmax"], a0["xmax"])
    lo, hi = min(k0u, k9u, e1["exp"]), max(k0u, k9u, e1["exp"])
    assert max(k0u, k9u) < a9["usd"] and e1["exp"] < jl0["usd"]["total_expected"]      # «все три способа ставят KV-1 L0 дешевле KV-3 L0»
    J0, J9, R = F["cost_kv1_l0_from_09d9"], F["cost_kv1_l0_estimate"], F["cost_kv1_l0_range"]
    assert J0["kv1_machine_min"] == pytest.approx(k0, abs=0.006) and J9["kv1_machine_min"] == pytest.approx(k9, abs=0.006)
    assert R["no_transfer_usd"] == [pytest.approx(lo, abs=6e-4), pytest.approx(hi, abs=6e-4)]
    assert R["with_transfer_usd"][1] == pytest.approx(hi + a9["n"] * xmax, abs=1e-3)
    return [
        f"(1) Прямой прогон KV-1 `{a0['run_id']}` (L0 v3 KV-1 N {th(n400)}, {a0['n']} машин, регионы {', '.join(a0['regions'])}; код v3, не v3d): "
        f"{fmt(a0['mins'], 2)} машино-мин, из них счёт {fmt(c400, 2)} (сумма настенного времени частей итога), подготовка {fmt(a0['mins'] - c400, 2)}; "
        f"машины + диск + IPv4 {fmt(a0['usd'], 3)} долл., передача {fmt(a0['xfer'], 1)} долл.; при N 200 000 счёт вдвое меньше — {fmt(k0, 1)} машино-мин, "
        f"{fmt(k0u, 3)} долл.",
        f"(2) Аналог KV-3 L0 v3d `{a9['run_id']}`: {a9['n']} машин, {fmt(a9['mins'], 2)} машино-мин, машины + диск + IPv4 {fmt(a9['usd'], 3)} долл., "
        f"передача {fmt(a9['xfer'], 1)} долл., всего {fmt(a9['usd'] + a9['xfer'], 3)} долл.; счёт KV-1 / KV-3 в прогоне v3c — {fmt(ratio, 3)}, машинное "
        f"время KV-1 {fmt(k9, 1)} мин (подготовка {fmt(a9['mins'] - c3, 1)} мин — как у 9da4), {fmt(k9u, 3)} долл. (3) Оценщик",
        f"дал смету файла `jobs_l0_v3d_kv3.json`: {fmt(e3['exp'], 3)} долл. — совпало): {e1['machines']} машин, {fmt(e1['machine_min'], 2)} мин на машину, "
        f"{fmt(e1['exp'], 2)} долл. ожидаемо, верх {fmt(e1['up'], 2)} долл. (без передачи раннера)",
        f"для KV-3 дал {fmt(jl0['usd']['total_expected'], 3)} долл. против {fmt(a9['usd'], 3)} фактических у 9da4 — в "
        f"{fmt(jl0['usd']['total_expected'] / round(a9['usd'], 3), 1)} раза выше журнала. Все три способа ставят KV-1 L0 дешевле KV-3 L0 без передачи.",
        f"Передача раннера — {fmt(xmax, 1)} долл. на машину вне us-east-1, в us-east-1 — 0: от 0 до {fmt(a9['n'] * xmax, 1)} долл. на {a9['n']} машин "
        f"(9da4 — {fmt(a9['xfer'], 1)}, 09d9 — {fmt(a0['xfer'], 1)}). Итого KV-1 L0 (оценка): без передачи {fmt(lo, 3)}–{fmt(hi, 2)} долл., с передачей — "
        f"до {fmt(hi + a9['n'] * xmax, 2)} долл. (верх оценщика с передачей — {fmt(e1['up'] + a9['n'] * xmax, 2)}).",
        f"Уровень 1 KV-3 v3.5 для сравнения — смета {fmt(jl1['usd']['total_expected'], 2)} долл. ожидаемо, верх {fmt(jl1['upper_bound_usd'], 2)} "
        f"(`jobs_l1_v35.json`, {th(jl1['variants'])} {pl(jl1['variants'], 'вариант', 'варианта', 'вариантов')} расчёта)",
        "Стоимость L0 KV-1 N 200 000 — оценка тремя способами",
    ]


# ссылки на документы и правила (не данные расчёта): разделы навыка gtu-dropin, номера пунктов
STATIC = ["навык gtu-dropin, разд. 5:", "(навык gtu-dropin, разд. 9)", "(навык gtu-dropin, разд. 4:"]
TOPICS = (frags_passport, frags_profiles, frags_leaders, frags_md, frags_front, frags_package, frags_candidates, frags_earlier, frags_funnel,
          frags_cost)


def _check(frags):
    miss = [f for f in frags if f not in SEC()]
    assert not miss, "нет в разделе README:\n" + "\n".join(miss)


@pytest.mark.parametrize("topic", TOPICS, ids=lambda f: f.__name__)
def test_section_fragments(topic):
    """фрагменты раздела, собранные пересчётом из исходных файлов, есть в README; поля JSON - те же числа"""
    _check(topic())


def test_static_references():
    """ссылки раздела на навык gtu-dropin: разделы 4, 5, 9 есть и о том, о чём говорит текст"""
    _check(STATIC)
    heads = dict(re.findall(r"^## (\d+)\. (.*)$", open(os.path.join(ROOT, ".claude", "skills", "gtu-dropin", "SKILL.md"), encoding="utf-8").read(), re.M))
    assert "запросить у заказчика" in heads["4"] and "прирост расхода и температуры выхлопа" in heads["5"] and "ошибки" in heads["9"].lower()


def _no_code(text):
    """блоки кода - не текст раздела (позиции сохраняются)"""
    return re.sub(r"```.*?```", lambda m: " " * len(m.group(0)), text, flags=re.S)


def _no_enum(text):
    """номера пунктов списков («2. …» в начале строки) - не числа раздела (позиции сохраняются)"""
    return re.sub(r"(?m)^\d+\. ", lambda m: " " * len(m.group(0)), text)


NUM = re.compile(r"(?<![\w.,/:\-])[+−]?\d+(?: \d{3})*(?:,\d+)?(?![\w\-]|[.,]\d)")


def test_every_number_is_verified():
    """каждое число раздела вне блока кода стоит внутри фрагмента, проверенного выше (непроверенное число - отказ)"""
    sec = _no_code(SEC())
    cov = [False] * len(sec)
    for f in [f for t in TOPICS for f in t()] + STATIC:
        i = sec.find(f)
        while i >= 0:
            cov[i:i + len(f)] = [True] * len(f)
            i = sec.find(f, i + 1)
    bad = [(m.group(0), sec[max(0, m.start() - 50):m.end() + 20]) for m in NUM.finditer(_no_enum(sec)) if not all(cov[m.start():m.end()])]
    assert not bad, "\n".join(f"{n!r}: …{ctx}…" for n, ctx in bad)


def test_code_block_commands():
    """блок кода: повторы острова - те же uid и профили, что у кандидатов с повтором"""
    code = re.findall(r"```bash\n(.*?)```", SEC(), re.S)
    assert len(code) == 1
    for c in cands():
        if c["rp"]:
            env = "" if c["p"] == "full" else c["p"]
            assert f"GTU_PROCESS_PROFILE={env} python3 kv1_v23_summary.py replay --profile {c['p']} --uid {c['uid']} " in code[0]
