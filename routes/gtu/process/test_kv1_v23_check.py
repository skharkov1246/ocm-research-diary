"""Независимая проверка раздела README «KV-1 (Saturn 20 GS): итоги процесса v2.3 …» и kv1_v23_summary.json.

Каждое число и каждый вывод раздела пересчитываются из исходных файлов - сводки AWS v2.3 и прежние, повторы kv1_replay/ (геном
повтора оценивается заново: process_eval в отдельном процессе - evaluated), паспорт fleet, gtu_family_results.json, файлы воронки, журнал
раннера, исходники модели (разбором или в отдельном процессе) - без импорта kv1_v23_summary.py, и сверяются с итогом (JSON) и с текстом README (фрагменты). Последняя проверка - покрытие: каждое число раздела
вне блока кода стоит внутри проверенного фрагмента (непроверенное число в разделе - отказ).

  python3 -m pytest -q routes/gtu/process/test_kv1_v23_check.py
"""
import ast
import csv
import datetime
import functools
import glob
import gzip
import hashlib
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
    blocks/shaft для приводного пакета, funnel_l0.code_sha и файлы, которые он хэширует, профиль v3e и пины V3E_PIN make_jobs_l0,
    оценщик make_jobs_l0 для L0 v3e KV-1 N 200 000 и v3e KV-3 (сверка со сметой файла задач, слагаемые сметы); готовность сборки L1 v3.6
    (make_jobs_l1.v35_ready профиля v36) и отпечаток выборки отбора v3e KV-3 в этом окружении (funnel_space.fingerprint); правила
    профилей process_space (семьи изготовления, сплавы турбины) - для пояснения выбора консервативного кандидата"""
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
out = dict(lineup=FS.LINEUP, kv1_point=list(FS.KV.get("KV-1", ())), kv1_lineups={k: list(v.get("KV-1", ())) for k, v in FS.LINEUPS.items()}, scen=F.SCEN, far=F.FAR, fuel={k: v["name"] for k, v in BF.OPTIONS.items()},
           md_rej={d: [x["code"] for x in BS.static_rules(dict(shaft=dict(drive=d), build=dict(cores=1)), dict(variant="привод"))
                       if x["hard"] and not x["ok"]] for d in BS.DRIVES},
           code_sha=L0.code_sha(), v3_conv=J.V3_CONV, v3_dir=J.V3_DIR, v3e=dict(J.PROFILES["v3e"]), v3e_pin=list(J.V3E_PIN),
           v3_kv1=J.v3_kv1_profile(400000))
P, S_, M_, jobs, merge = J.build(dict(J.PROFILES["v3e"], file="x.json", runs=[("KV-1", 200000)]))
t, b, _ = J.measured_v3(P["runs"])
e = J.estimate(P, S_, M_, jobs, t, b, J.SAFETY_V3)
out["est_kv1"] = dict(concepts=e["concepts"], machines=e["machines"], shards=e["shards"], machine_min=e["machine_min"],
                      exp=e["usd"]["total_expected"], up=e["upper_bound_usd"], max_min=P["max_min"], merge=merge, usd=e["usd"])
P, S_, M_, jobs, merge = J.build("v3e")
t, b, _ = J.measured_v3(P["runs"])
e = J.estimate(P, S_, M_, jobs, t, b, J.SAFETY_V3)
out["est_kv3"] = dict(exp=e["usd"]["total_expected"], up=e["upper_bound_usd"], concepts=e["concepts"], machines=e["machines"],
                      shards=e["shards"], machine_min=e["machine_min"], max_min=P["max_min"], merge=merge)
import make_jobs_l1 as J1
out["v36_ready"] = list(J1.v35_ready(J1.PROFILES["v36"]))
sel = json.load(open(os.path.join(fun, J.PROFILES["v3e"]["out_dir"], "funnel_l0_select_KV-3_n200000.json"), encoding="utf-8"))
out["v3e_sel_fp"] = dict(file=sel["fingerprint"], local=FS.fingerprint(int(sel["n"]), int(sel["seed"])))
import process_space as PS
from blocks import _track as T
out["ps"] = dict(profiles={p: {k: v for k, v in PS.PROFILES[p].items() if k in ("make", "forge", "tc", "tmat", "st1")}
                           for p in ("simple", "simple_plus", "sc")},
                 make={f: {k: v for k, v in m.items() if k.endswith("_make")} for f, m in PS.MAKE.items()}, make_gene=list(PS.MAKE_GENE),
                 forged=PS.FORGED_INVEST, tc=PS.TC_PRACTICE, opts={g["id"]: g["opts"] for g in PS.GENES if g["id"] in ("forge", "tc")},
                 mat_tw=T.FS().MAT_TW)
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
def ndp():
    """знаки округления величин стыка пакета - разбором blocks/evaluator.py: запись оценщика (out.update: G_air, W_exh, EGT_C) и
    interface (G_air, W_exh, EGT_C и приросты к точке tgt0); поле G строки сводки - G_air записи (process_elites: G=rec.get("G_air"))"""
    src = open(os.path.join(HERE, "blocks", "evaluator.py"), encoding="utf-8").read()
    i = src.index('out["interface"] = dict(')
    rec, it = src[:i], src[i:i + 800]
    last = lambda pat: int(re.findall(pat, rec)[-1])          # noqa: E731 - запись: последнее присваивание до interface
    first = lambda pat: int(re.findall(pat, it)[0])           # noqa: E731 - interface: первое в его dict(...)
    nd = dict(rec=dict(G_air=last(r"G_air=round\(G, (\d)\)"), W_exh=last(r"W_exh=round\(W_exh, (\d)\)"), EGT_C=last(r"EGT_C=round\(EGT, (\d)\)")),
              it=dict(G_air=first(r"G_air=round\(G, (\d)\)"), W_exh=first(r"W_exh=round\(W_exh, (\d)\)"), EGT_C=first(r"EGT_C=round\(EGT, (\d)\)"),
                      dG_pct=first(r'dG_pct=round\(\(G / tgt0\["G0"\] - 1\) \* 100, (\d)\)'),
                      dWexh_pct=first(r'dWexh_pct=round\(\(W_exh / tgt0\["W_exh0"\] - 1\) \* 100, (\d)\)'),
                      dEGT=first(r'dEGT=round\(EGT - tgt0\["EGT0"\], (\d)\)')))
    assert 'G=rec.get("G_air")' in open(os.path.join(HERE, "process_elites.py"), encoding="utf-8").read()
    return nd


def span(src):
    """пересечение интервалов округления: src - (значение, знаков, a, b), величина = a·значение + b (a > 0); без значения - пропуск"""
    lo, hi, n = -math.inf, math.inf, 0
    for v, nd, a, b in src:
        if v is None:
            continue
        h = 0.5 * 10.0 ** -nd
        lo, hi, n = max(lo, a * (v - h) + b), min(hi, a * (v + h) + b), n + 1
    assert n and lo <= hi, (src, lo, hi)
    return [lo, hi]


EVAL = r'''
import builtins, json, sys
sys.path.insert(0, sys.argv[1])
import process_eval as PE
from blocks import evaluator as BE
calls = []
def logged(x, *nd):
    y = builtins.round(x, *nd)
    if nd and isinstance(x, float):
        calls.append([x, nd[0], y])
    return y
BE.round = logged
rec = PE.evaluate(json.loads(sys.argv[2]), sys.argv[3], detail=True, uid=sys.argv[4])
del BE.round
print(json.dumps(dict(rec=rec, calls=calls), ensure_ascii=False, default=str))
'''


@functools.lru_cache(None)
def evaluated(p, uid):
    """повтор острова пересчитан здесь: геном файла kv1_replay/ -> process_eval.evaluate(detail=True) в отдельном процессе с профилем
    сводки (GTU_PROCESS_PROFILE, как в задаче AWS), без kv1_v23_summary. rec - запись оценщика целиком (числа раздела о повторе и поле
    detail итога сверяются с ней, а не с записью файла повтора); exact - точные воздух, выхлоп и температура выхлопа той же оценки: аргумент
    round модуля blocks.evaluator, округлённый и в запись blocks, и в interface (знаки - ndp()), - одно число на величину"""
    rp = replays()[(p, uid)]
    env = dict(os.environ, GTU_PROCESS_PROFILE="" if p == "full" else p)
    r = subprocess.run([sys.executable, "-B", "-c", EVAL, HERE, json.dumps(rp["genome"]), KV, uid], capture_output=True, text=True,
                       timeout=600, env=env, cwd=HERE)
    assert r.returncode == 0, r.stderr[-2000:]
    out = json.loads(r.stdout.strip().splitlines()[-1])
    rec, nd = out["rec"], ndp()
    bl = rec["blocks"]
    exact = {}
    for k in ("G_air", "W_exh", "EGT_C"):
        xs = ({x for x, n, y in out["calls"] if n == nd["rec"][k] and y == bl[k]}
              & {x for x, n, y in out["calls"] if n == nd["it"][k] and y == bl["interface"][k]})
        assert len(xs) == 1, (uid, k, sorted(xs))
        exact[k] = xs.pop()
    assert rec["uid"] == uid and rec["feasible"]
    return dict(rec=rec, exact=exact)


@functools.lru_cache(None)
def flow(p, uid):
    """[низ, верх] воздуха G (кг/с), выхлопа W (кг/с) и его температуры T (°C) строки (профиль, uid) - пересечение интервалов округления
    всех её источников. Есть повтор острова - запись blocks и interface пересчёта генома (evaluated), а величина - точная той же
    оценки (обязана лежать в интервале); нет - поле G строки сводки и interface строки detail_top (приросты к точке пакета: точка -
    паспорт и слот модели, у файла повтора - его package_point)"""
    nd, pt = ndp(), point()
    rp = replays().get((p, uid))
    if rp:
        e = evaluated(p, uid)
        bl = e["rec"]["blocks"]
        rec, it, g_row = {k: bl[k] for k in ("G_air", "W_exh", "EGT_C")}, bl["interface"], None
        pp = rp["detail"]["package_point"]
        assert (pp["G0"], pp["W_exh0"], pp["EGT0"]) == (pt["G0"], pt["W0"], pt["T0"])
    else:
        rec, g_row = {}, rows(p)[uid].get("G")
        it = next((x["interface"] for x in v23(p)["detail_top"] if x["uid"] == uid), {})
    R, N = nd["rec"], nd["it"]
    out = dict(G=span([(rec.get("G_air"), R["G_air"], 1, 0), (g_row, R["G_air"], 1, 0), (it.get("G_air"), N["G_air"], 1, 0),
                       (it.get("dG_pct"), N["dG_pct"], pt["G0"] / 100, pt["G0"])]),
               W=span([(rec.get("W_exh"), R["W_exh"], 1, 0), (it.get("W_exh"), N["W_exh"], 1, 0),
                       (it.get("dWexh_pct"), N["dWexh_pct"], pt["W0"] / 100, pt["W0"])]) if rec or it else None,
               T=span([(rec.get("EGT_C"), R["EGT_C"], 1, 0), (it.get("EGT_C"), N["EGT_C"], 1, 0), (it.get("dEGT"), N["dEGT"], 1, pt["T0"])])
               if rec or it else None)
    if rp:            # повтор: точные величины оценщика по геному (пересчёт) - внутри интервалов всех источников, интервал - точка
        ex = e["exact"]
        for q, k in (("G", "G_air"), ("W", "W_exh"), ("T", "EGT_C")):
            assert out[q][0] <= ex[k] <= out[q][1], (uid, k, ex[k], out[q])
            out[q] = [ex[k], ex[k]]
    return out


def at(p, uid):
    """величины стыка строки - середины интервалов flow (одно округление - при печати)"""
    return {k: None if v is None else 0.5 * (v[0] + v[1]) for k, v in flow(p, uid).items()}


def air(p, uid):
    """прирост воздуха строки к G0 точки пакета, %"""
    return 100 * (at(p, uid)["G"] / point()["G0"] - 1)


@functools.lru_cache(None)
def detail_rows():
    """все строки detail_top четырёх сводок: стык - середины интервалов всех источников строки (flow), π и T41 - из подписи"""
    out = []
    for p in PROFILES:
        for r in v23(p)["detail_top"]:
            x = at(p, r["uid"])
            f = scheme(r["label"])
            out.append(dict(p=p, uid=r["uid"], cls=f["cls"], pi=f["pi"], t41=f["t41"], it=r["interface"], G1=x["G"], W1=x["W"], t1=x["T"],
                            **pkg(x["G"], x["W"], x["T"])))
    return out


# =========================================================================== фрагменты по разделам (каждая функция и сверяет JSON)
SHAFTS = {"single": "один вал", "two": "два вала"}                # поле shafts паспорта fleet - словами
DRIVE_WORDS = {"быстроходный": "быстроходный вал через редуктор пакета", "прямой": "одновальный прямой привод",
               "свободная СТ": "свободная силовая турбина"}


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
        f"Исполнение MD (привод, {th(md['power_kW'])} кВт на валу — «{quote(md['sources']['power_kW'], 'Output Power')}», {SHAFTS[md['shafts']]})",
        f"на валу {th(round(P_shaft))} кВт, один выход, а не к MD — {th(md['power_kW'])} кВт на валу, {SHAFTS[md['shafts']]}",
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
    """строки «Схемы лидеров»: схема - из подписи, частота - n_rpm строки, воздух к G0 точки модели - середина интервала всех источников
    строки (flow: повтор острова, поле G строки, interface detail_top) - то же число, что у кандидатов и строк пакета; флаг ползучести"""
    out = []
    for p in PROFILES:
        R = rows(p)
        for key, name in ((lambda u: R[u]["fit"], "КПД/т"), (lambda u: R[u]["eff"], "КПД")):
            u = max(R, key=key)
            r = R[u]
            P = S()["profiles"][p]["best_fit" if name == "КПД/т" else "best_eff"]
            assert P["uid"] == u and P["n_rpm"] == r["n_rpm"] and P["G_air"] == r["G"] and P["creep"] == r.get("creep") and "dG_pct" not in P
            out.append(f"- {p}, лучшая по {name} `{u}`: {scheme_txt(r['label'])}; {th(r['n_rpm'])} об/мин, воздух {sg(air(p, u), 1)} % "
                       f"к G0{', флаг ползучести' if r.get('creep') else ''}.")
    # пункт TRL быстроходного вала - из trl_items строк detail_top
    hs = {(x["tech"], x["trl"], x["basis"]) for p in PROFILES for r in v23(p)["detail_top"] for x in r["trl_items"]
          if x["tech"].startswith("сменная зубчатая пара")}
    assert len(hs) == 1
    (tech, trl, basis), = hs
    assert (S()["hs_shaft_trl"]["trl"], S()["hs_shaft_trl"]["basis"]) == (trl, basis)
    out.append(f"пункт TRL {trl} модели «{basis}»; «прямой» — вал на частоте пакета, в модели {th(slot()['rpm0'])} об/мин")
    # граница округления G0 слота (2 знака): у каких напечатанных приростов воздуха лидеров и кандидатов последний знак к неокруглённому
    # выхлоп паспорта / (1 + FAR) другой
    gs, pt, far = fleet()["GS"], point(), model()["far"]
    g0x = gs["exh_flow_kg_s"] / (1 + far)
    assert round(pt["G0"], 2) == pt["G0"] == round(g0x, 2) != round(g0x, 4)
    role, flips = {c["uid"]: c["role"] for c in cands()}, {}
    for p, u in [(p, max(rows(p), key=lambda u_: rows(p)[u_][k])) for p in PROFILES for k in ("fit", "eff")] + [(c["p"], c["uid"]) for c in cands()]:
        G = at(p, u)["G"]
        a, x = sg(100 * (G / pt["G0"] - 1), 1), sg(100 * (G / g0x - 1), 1)
        if a != x:
            flips.setdefault(u, f"`{u}` ({a} → {x} %" + (f", кандидат «{role[u]}»" if u in role else "") + ")")
    fl = list(flips.values())
    assert fl
    out.append(f"Воздух «к G0» — к G0 слота `gtu_family_results.json` ({fmt(pt['G0'], 2)} кг/с, слот хранит 2 знака); к неокруглённому "
               f"{fmt(gs['exh_flow_kg_s'], 2)} / {fmt(1 + far, 3)} = {fmt(g0x, 4)} кг/с последний знак другой у " + ", ".join(fl[:-1])
               + (" и " if len(fl) > 1 else "") + f"{fl[-1]} — эта цифра зависит от округления слота.")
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
        assert P["md_rule"]["rejects"] == {d: v for d, v in rej.items() if v}
        drops[p] = 100 * (md[uf]["fit"] / max(r["fit"] for r in R.values()) - 1)
        r = md[uf]
        out.append(f"{p} `{uf}` {fmt(r['eff'], 3)} % при {fmt(r['mass'], 4)} т ({fmt(r['fit'], 3)} %/т, TRL {r['trl']})")
    out.append("со свободной СТ КПД на тонну ниже на " + ", ".join(f"{fmt(-v, 1)} % ({p})" for p, v in drops.items()))
    out.append("жёсткие правила `blocks/shaft` запрещают приводному пакету " + " и ".join(
        f"{DRIVE_WORDS[d]} ({', '.join(f'`{c}`' for c in rej[d])})" for d in ("быстроходный", "прямой")) + f" — допустима только "
        f"{DRIVE_WORDS[ok_drives[0]]}.")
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
        out[(r["profile"], r["uid"])] = r
    return out


NUMW = {2: "двух", 3: "трёх", 4: "четырёх"}


def turb_mats(p):
    """способы изготовления (колесо турбины, горячая часть) и сплавы турбины профиля: семьи гена make профиля и семьи генов forge и tc
    (если ген профиля допускает не «нет»), сплавы колеса - funnel_space.MAT_TW способа колеса в пределах правила tmat, плюс st1"""
    ps = model()["ps"]
    P = ps["profiles"].get(p, {})                        # full - без правил профиля
    fam = list(P.get("make", ps["make_gene"]))
    if any(o != "нет" for o in P.get("forge", ps["opts"]["forge"])):
        fam.append(ps["forged"])
    if ps["tc"] in P.get("tc", ps["opts"]["tc"]):
        fam.append(ps["tc"])
    tw = sorted({ps["make"][f]["turb_make"] for f in fam})
    hot = {ps["make"][f]["hot_make"] for f in fam}
    mats = {m for t in tw for m in ps["mat_tw"][t] if m in P.get("tmat", ps["mat_tw"][t])} | set(P.get("st1") or [])
    return tw, hot, mats


@functools.lru_cache(None)
def narrow():
    """пояснение порядка профилей у консервативного кандидата: первый профиль - самый узкий по материалам турбины (строго уже
    каждого следующего): «литьё K418, без CM247LC, монокристалла и печати»"""
    tm = {p: turb_mats(p) for p in PROFILES}
    tw, hot, mats = tm[PROFILES[0]]
    assert tw == ["литьё"] and hot == {"литьё"} and all(mats < tm[p][2] for p in PROFILES[1:])
    assert any("печать" in tm[p][0] or "печать" in tm[p][1] for p in PROFILES[1:])
    off = [{"SC": "монокристалла"}.get(m, m) for m in model()["ps"]["mat_tw"]["литьё"] if m not in mats]
    assert len(mats) == 1 and off
    return f"{tw[0]} {next(iter(mats))}, без {', '.join(off)} и печати"
# правило выбора кандидата -> его пояснение в итоге и README (why): величина, по которой выбран, названа тем же ключом, что и выбор ниже
TOP_KEY = {"eff": "КПД на клеммах", "fit": "КПД на тонну (цель MAP-Elites)"}


@functools.lru_cache(None)
def cands():
    allr = {(p, u): r for p in PROFILES for u, r in rows(p).items()}
    src = f"среди сохранённых строк всех {NUMW[len(PROFILES)]} сводок v2.3"
    c1 = max(allr, key=lambda k: allr[k]["eff"])
    c2 = max(allr, key=lambda k: allr[k]["fit"])
    tmax = max(r.get("trl") or 0 for r in allr.values())
    co, crk = cool_order(), {False: 0, None: 1, True: 2}
    tied = [k for k, r in allr.items() if r.get("trl") == tmax]
    c3 = min(tied, key=lambda k: (PROFILES.index(k[0]), co(scheme(allr[k]["label"])["cls"]), crk[allr[k].get("creep")], -allr[k]["fit"]))
    # классы охлаждения в пояснении - порядок гена cool от первого до старшего класса среди строк наибольшего TRL
    top = max((scheme(allr[k]["label"])["cls"] for k in tied), key=co)
    opts = json.loads(re.search(r'id="cool", kind="cat", opts=(\[[^\]]*\])',
                                open(os.path.join(HERE, "process_space.py"), encoding="utf-8").read()).group(1))
    cl = [c for c in opts if co(c) <= co(top)]
    why = {"лучший КПД на клеммах": f"наибольший {TOP_KEY['eff']} {src}", "лучший КПД на тонну": f"наибольший {TOP_KEY['fit']} {src}",
           "самый консервативный по TRL": (f"наибольший TRL; при равенстве — профиль по порядку {', '.join(PROFILES)} ({PROFILES[0]} — самый "
                                          f"узкий по материалам турбины: {narrow()}), ниже класс охлаждения турбины ({' < '.join(cl)}), без флага "
                                          f"ползучести, затем {TOP_KEY['fit'].split(' (')[0]}")}
    out = []
    for role, (p, u) in (("лучший КПД на клеммах", c1), ("лучший КПД на тонну", c2), ("самый консервативный по TRL", c3)):
        r = allr[(p, u)]
        rp = replays().get((p, u))
        x = at(p, u)            # стык пакета - середины интервалов всех источников (повтор острова - пересчёт генома и его interface)
        G1, W1, t1 = x["G"], x["W"], x["T"]
        if rp:                  # повтор острова - пересчёт генома здесь (evaluated), не запись файла повтора
            e = evaluated(p, u)["rec"]
            it, items, trl, n_rpm = e["blocks"]["interface"], e["blocks"]["trl"]["items"], e["trl"], e["n_rpm"]
        else:       # без повтора - строка detail_top
            dt = next(y for y in v23(p)["detail_top"] if y["uid"] == u)
            it, items, trl, n_rpm = dt["interface"], dt["trl_items"], dt["trl"], r["n_rpm"]
        assert trl == r["trl"]
        low = {}
        for x in items:
            if x["trl"] == trl:     # «rdc» и «камера: RDC» - один пункт «камера RDC»
                low.setdefault(x["tech"].split(": ")[-1].lower().replace(" ", "_"), x["tech"])
        names = ["камера " + t.split(": ", 1)[1] if t.startswith("камера: ") else t.replace("_", " ") for t in
                 (next((x["tech"] for x in items if x["trl"] == trl and x["tech"].startswith("камера: ") and
                        x["tech"].split(": ")[-1].lower().replace(" ", "_") == k), v) for k, v in low.items())]
        out.append(dict(role=role, p=p, uid=u, r=r, rp=rp, it=it, n_rpm=n_rpm, pkg=pkg(G1, W1, t1), G1=G1, W1=W1, t1=t1, limiting=names,
                        why=why[role]))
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
        if c["rp"]:          # повтор: точные величины - числа пакета в JSON - их округление (у консервативной к 5,8 кг/с - 14,89, не 14,88)
            assert (x["package"]["dG_pct"], x["package"]["dWexh_pct"], x["package"]["dEGT"], x["package"]["inlet_pub"]["dG_pct"]) == \
                (round(k["dG"], 2), round(k["dW"], 2), round(k["dT"], 1), round(k["dGa"], 2))
        fuel = 100 * (gs["eff_pct"] / r["eff"] - 1)
        assert x["vs_passport"]["fuel_same_power_pct"] == pytest.approx(fuel, abs=0.006)
        out.append(f"| {c['role']} | {c['p']} `{c['uid']}` | {fmt(r['eff'], 3)} ({sg(r['eff'] - gs['eff_pct'], 2)}) | {fmt(r['mass'], 4)} | "
                   f"{fmt(r['fit'], 3)} | {r['trl']} | {scheme_txt(r['label'])} | {th(c['n_rpm'])} | {sg(k['dG'], 1)} % / {sg(k['dW'], 1)} % / "
                   f"{sg(k['dT'], 1)} °C | {k['tight']} |")
        out.append(f"- {c['role']} — {c['why']}. Топливо {sg(fuel, 1)} %. Запас мощности при расходе на допуске пакета — {sg(c['it']['P_margin_at_G_cap_pct'], 1)} %. "
                   f"К опубликованному входу {fmt(point()['G_pub'], 1)} кг/с воздух {sg(k['dGa'], 1)} %, сценарий — {k['tight_a']}. "
                   f"TRL {r['trl']} ограничивают: {', '.join(c['limiting'])}.")
    out.append(f"точка модели {th(slot()['P_kW'])} кВт на клеммах")
    # повторы острова: числа - пересчёт генома файла повтора здесь (evaluated: process_eval в отдельном процессе), не запись файла
    for c in cands():
        rp = c["rp"]
        if not rp:
            continue
        d, k, r = evaluated(c["p"], c["uid"])["rec"], c["pkg"], c["r"]
        ok = abs(d["fitness"] - r["fit"]) <= 1e-3 and abs(d["eff_el"] - r["eff"]) <= 1e-3 and abs(d["mass_t"] - r["mass"]) <= 1e-4
        sz = d["blocks"]["sizing"]
        env, pt = sz["engine"]["envelope"], fleet()["GS"]
        hxd = {n: v for n, v in (sz.get("hx") or {}).items() if isinstance(v, dict)}       # теплообменники модели размеров
        Wf, Hf = env["W"] <= pt["pkg_W_m"], env["H"] <= pt["pkg_H_m"]
        x = next(y for y in S()["candidates"] if y["uid"] == c["uid"])
        assert x["replay"]["reproduced"] == ok and x["replay"]["evals_replayed"] == rp["evals_replayed"]
        # «рекуператор — сбоку»: схема с рекуператором (подпись «Р 0.xx») - у записи повтора теплообменник «рекуператор», а формула
        # габарита funnel_l0.envelope ставит вынесенный рекуператор сбоку - ширина больше высоты
        side = bool(scheme(r["label"])["recup"])
        assert side == ("рекуператор" in hxd)
        assert "вынесенный рекуператор - сбоку" in open(os.path.join(FUN, "funnel_l0.py"), encoding="utf-8").read()
        assert not side or env["W"] > env["H"]
        assert x["package"]["envelope_vs_pkg"]["W_fits"] == Wf and x["package"]["envelope_vs_pkg"]["H_fits"] == Hf
        hx = "; ".join(f"{n}: сердцевина {fmt(v['V_core_m3'], 2)} м³, {fmt(v['mass_kg'] / 1000, 2)} т" for n, v in hxd.items())
        out.append(f"Повтор острова `{c['uid']}` ({th(rp['evals_replayed'])} {pl(rp['evals_replayed'], 'оценка', 'оценки', 'оценок')}, КПД/т, КПД и "
                   f"масса совпали со сводкой: {'да' if ok else 'НЕТ'}): воздух {fmt(c['G1'], 3)} кг/с ({sg(k['dG'], 1)} %), выхлоп {fmt(c['W1'], 3)} кг/с "
                   f"({sg(k['dW'], 1)} %) при {fmt(c['t1'], 1)} °C ({sg(k['dT'], 1)} °C), сценарий — {k['tight']}, к входу {fmt(point()['G_pub'], 1)} кг/с — "
                   f"{k['tight_a']}; потери тракта: вход ×{fmt(k['dp_in'], 3)}, выхлоп ×{fmt(k['dp_ex'], 3)}; двигатель по модели массы "
                   f"{fmt(d['L_engine'], 2)} м × ⌀{fmt(d['D_case_max'], 2)} м, габарит по формуле воронки L0 (`funnel_l0.envelope`, оценка"
                   + ("; рекуператор — сбоку" if side else "") + ") "
                   f"{fmt(env['L'], 2)} × {fmt(env['W'], 2)} × {fmt(env['H'], 2)} м (ширина пакета {fmt(pt['pkg_W_m'], 1)} м — "
                   f"{'входит' if Wf else 'не входит'}, высота {fmt(pt['pkg_H_m'], 1)} м — {'входит' if Hf else 'не входит'})"
                   + (f"; теплообменники — {hx}" if hx else "") + f"; TRL ограничивают: {', '.join(c['limiting'])}; ресурс по кривой ×2 "
                   f"{th(round(d['life_hot_min_x2_h']))} ч.")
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
    creep = evaluated(cc["p"], cc["uid"])["rec"]["creep"] if cc["rp"] else cc["r"].get("creep")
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


def day(ts):
    """дата события журнала раннера (ts - секунды UTC) - ДД.ММ.ГГГГ (свой разбор, через datetime)"""
    return datetime.datetime.fromtimestamp(ts, datetime.timezone.utc).strftime("%d.%m.%Y")


def runs_of(names, path=LEDGER):
    """прогоны журнала раннера, где есть задачи names (в списке jobs события или в поле job): {run_id: [все события прогона]}"""
    names = set(names)
    rows = [json.loads(ln) for ln in open(path, encoding="utf-8")]
    ids = {d.get("run_id") for d in rows if d.get("job") in names or names & set(d.get("jobs") or [])}
    out = {}
    for d in rows:
        if d.get("run_id") in ids:
            out.setdefault(d.get("run_id"), []).append(d)
    return out


REL = "routes/gtu/funnel/"


def _sha_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def fea_found(cases_rel, keys, aws):
    """итоги CalculiX уровня 1 v3.6 - свой обход: каталоги aws с именем «l1_v36…», в них на любой глубине funnel_l1_fea_results.json;
    вход - файл случаев (имя, n, ключи), прогон - метка _DONE.json рядом (нет - None)"""
    out = []
    for top in sorted(os.listdir(aws)):
        if not (top.startswith("l1_v36") and os.path.isdir(os.path.join(aws, top))):
            continue
        for dirpath, _, files in os.walk(os.path.join(aws, top)):
            if "funnel_l1_fea_results.json" not in files:
                continue
            f = os.path.join(dirpath, "funnel_l1_fea_results.json")
            d = load(f)
            got = sorted(x["key"] for x in d["results"])
            assert d["input"] == cases_rel.rsplit("/", 1)[-1] and d["n"] == len(got) and got == sorted(keys), f"итог {f} - не тех случаев"
            tag = os.path.join(dirpath, "_DONE.json")
            run = load(tag) if os.path.isfile(tag) else {}
            out.append(dict(path=f, file=os.path.relpath(f, ROOT), run_id=run.get("run_id"), job=run.get("job"), sha=_sha_file(f)))
    return sorted(out, key=lambda x: x["file"])


def fea_state(names, cases_rel, keys, l1, path=LEDGER, aws=os.path.join(FUN, "aws"), remerge_dir=FUN):
    """прочность CalculiX уровня 1 v3.6 - свой разбор журнала и ветки. Последний по ts run_start задач names решает: нет - «собран, не
    запущен»; без run_end - «запущен»; run_end - статус ok у всех задач: итог в ветке - «посчитан» (и повторное слияние с этим итогом -
    его счёт), нет - «посчитан, итогов в ветке нет»; иначе «не удался». Несогласие журнала и ветки - AssertionError. l1 - csv, M,
    feasible слияния уровня 1 v3.6. text - слова плана README"""
    runs = runs_of(names, path)
    st = sorted((d["ts"], rid) for rid, ev in runs.items() for d in ev if d["ev"] == "run_start")
    assert len(st) == len(runs), "события CalculiX без run_start"
    last = st[-1][1] if st else None
    ends = [d for d in runs.get(last, []) if d["ev"] == "run_end"]
    assert len(ends) <= 1
    rstat = {n: ends[0]["results"].get(n, {}).get("status") for n in names} if ends else None
    ok = bool(ends) and set(rstat.values()) == {"ok"}
    found = fea_found(cases_rel, keys, aws)
    assert found == [] or ok, "итоги CalculiX без запуска в журнале или при прогоне не со статусом ok"
    assert all(x["run_id"] in (None, last) and (x["run_id"] is None or x["job"] in names) for x in found), "итог с меткой другого прогона"
    assert len({x["sha"] for x in found}) <= 1, "итоги CalculiX различаются"
    rm = None
    for fn in sorted(os.listdir(remerge_dir)):
        if not ("remerge" in fn and fn.endswith(".json")):
            continue
        d = load(os.path.join(remerge_dir, fn))
        src = os.path.abspath(os.path.join(FUN, d["inputs"]["fea_results"]))
        if not any(os.path.abspath(x["path"]) == src for x in found):
            continue
        assert rm is None, "повторных слияний итога CalculiX несколько"
        c = d["counts"]
        assert os.path.abspath(os.path.join(FUN, d["inputs"]["csv"])) == os.path.abspath(l1["csv"]) and d["inputs"]["csv_sha256"] == _sha_file(l1["csv"]), \
            f"повторное слияние {fn} не того CSV"
        assert d["inputs"]["fea_results_sha256"] == _sha_file(src) and c["records"] == l1["M"] and c["feasible_before"] == l1["feasible"], \
            f"повторное слияние {fn} не того итога слияния уровня 1"
        rm = dict(file=os.path.relpath(os.path.join(remerge_dir, fn), ROOT), feasible_before=c["feasible_before"], feasible_after=c["feasible_after"],
                  rejected_life=c["rejected_life"], rejected_burst=c["rejected_burst"], life_min_h=d["rule"]["life_min_h"])
    out = dict(runs=[r for _, r in st], launched=day(st[-1][0]) if st else None, run_status=rstat, results=[x["file"] for x in found],
               remerge=rm, ledger_events=sum(len(ev) for ev in runs.values()))
    cut = lambda f: f[len(REL):] if f.startswith(REL) else f                       # noqa: E731
    if last is None:
        return dict(out, status="собран, не запущен", text="собран, не запущен")
    if not ends:
        return dict(out, status="запущен", text=f"запущен {out['launched']} (прогон {last}), конца прогона в журнале ещё нет")
    if not ok:
        bad = ", ".join(f"{n} — {v}" for n, v in rstat.items() if v != "ok")
        return dict(out, status="не удался", text=f"запуск {out['launched']} не удался (прогон {last}: {bad}), итогов нет")
    if not found:
        return dict(out, status="посчитан, итогов в ветке нет",
                    text=f"посчитан (прогон {last}, {out['launched']}; run_end со статусом ok), итогов в ветке ещё нет")
    text = f"посчитан (прогон {last}, {out['launched']}), итоги — " + ", ".join(sorted({cut(os.path.dirname(f)) + "/" for f in out["results"]}))
    if rm:
        text += (f"; повторное слияние {cut(rm['file'])} (ресурс диска не меньше {th(round(rm['life_min_h']))} ч): прошли {th(rm['feasible_after'])} из "
                 f"{th(rm['feasible_before'])}, отсеяно по ресурсу {th(rm['rejected_life'])}, по запасу при 120 % — {th(rm['rejected_burst'])}")
    return dict(out, status="посчитан", text=text)


@functools.lru_cache(None)
def l1_v36():
    """уровень 1 v3.6 KV-3 - свой разбор: файл задач (профиль v36 make_jobs_l1.py), свои задачи - имена, которых нет в других файлах задач
    уровня 1 (общее l1-starts2x - нет); прогон - журнал раннера (run_start со всеми задачами, запуск и конец done у каждой, run_end ok);
    итог слияния (--out-dir, --suffix команды merge) и случаи CalculiX (--fea-cases-out) - против файла задач и отбора; состояние CalculiX"""
    src = open(os.path.join(FUN, "make_jobs_l1.py"), encoding="utf-8").read()
    p36 = re.search(r'PROFILES\["v36"\] = dict\((.*?)\n\S', src, re.S).group(1)
    f36, fea36 = re.search(r'\bfile="(\S+?)"', p36).group(1), re.search(r'\bfea_file="(\S+?)"', p36).group(1)
    sel_rel = re.search(r'\binput=f"\{REL\}/(\S+?)"', p36).group(1)
    j36, fj = load(os.path.join(FUN, f36)), load(os.path.join(FUN, fea36))
    names, fea_names = [x["name"] for x in j36["jobs"]], [x["name"] for x in fj["jobs"]]
    other = set()
    for f in glob.glob(os.path.join(FUN, "jobs_l1*.json")):
        if os.path.basename(f) not in (f36, fea36):
            other |= {x["name"] for x in load(f).get("jobs") or []}
    own = set(names) - other
    assert own and "l1-starts2x" in names and "l1-starts2x" in other and not set(fea_names) & set(names)
    runs = runs_of(own)
    assert len(runs) == 1, sorted(runs)
    (rid, ev), = runs.items()
    rs = [d for d in ev if d["ev"] == "run_start"]
    la = {d["iid"]: d["job"] for d in ev if d["ev"] == "launch"}
    en = {d["iid"]: d["outcome"] for d in ev if d["ev"] == "end"}
    rend = [d for d in ev if d["ev"] == "run_end"]
    assert len(rs) == 1 and sorted(rs[0]["jobs"]) == sorted(names) and set(la.values()) == set(names)
    assert set(en) == set(la) and set(en.values()) == {"done"} and not any(d["ev"] == "end_fix" for d in ev)
    assert len(rend) == 1 and {k: v["status"] for k, v in rend[0]["results"].items()} == {n: "ok" for n in names}
    # l1-starts2x: в журнале и в прежних прогонах L1 - считаются только события этого прогона
    s2_all = sum(1 for ln in open(LEDGER, encoding="utf-8") if json.loads(ln).get("job") == "l1-starts2x")
    s2 = sum(1 for d in ev if d.get("job") == "l1-starts2x")
    assert 0 < s2 < s2_all
    tok = j36["merge"]["command"].split()
    opt = {tok[i][2:]: tok[i + 1] for i in range(len(tok) - 1) if tok[i].startswith("--")}
    res_rel = f"{opt['out-dir']}/funnel_l1_results{opt['suffix']}.json"
    res = load(os.path.join(ROOT, res_rel))
    mk, ri, i36 = res["merge_checks"], res["input"], j36["input"]
    sel_path = os.path.join(FUN, sel_rel)
    sv = load(sel_path)
    sha = hashlib.sha256(open(sel_path, "rb").read()).hexdigest()
    assert res["kv"] == opt["kv"] and res["M"] == int(opt["m"]) == i36["M"] == j36["estimate"]["variants"] == res["summary"]["n"] == mk["n_rows"]
    assert mk["files"] == mk["shards_expected"] == int(opt["shards"]) == j36["estimate"]["shards"] and mk["duplicates"] == 0 and mk["indices_ok"]
    assert not any(mk[k] for k in ("missing", "duplicate_same", "duplicate_conflict", "meta_mismatch", "index_errors", "unreadable"))
    assert ri["sha256"] == sha == i36["code_sha256"][REL + sel_rel] and ri["fingerprint"] == sv["fingerprint"] and ri["l0_code_sha"] == sv["code_sha"]
    assert res["code_sha"] == i36["l1_code_sha"] and not ri["problems"] and ri["file"] == os.path.basename(sel_rel)
    assert all(x["sha256"] == i36["code_sha256"][x["file"]] for x in res["inputs"] if x["file"] in i36["code_sha256"])
    fc = load(os.path.join(ROOT, opt["fea-cases-out"]))
    assert (fc["kv"], fc["M"], fc["code_sha"]) == (res["kv"], res["M"], res["code_sha"]) and fc["cases"] and fj["input"]["file"] == opt["fea-cases-out"]
    # CSV слияния - свой разбор (csv.reader): строк = решено, флаги feasible и eligible = summary; части вызовов timing - все, вариантов - M
    csv_path = os.path.join(ROOT, opt["out-dir"], f"funnel_l1{opt['suffix']}.csv")
    assert res["files"]["csv"] == os.path.basename(csv_path)
    with open(csv_path, encoding="utf-8", newline="") as f:
        rd = csv.reader(f)
        head = next(rd)
        body = list(rd)
    csv_n = dict(rows=len(body), feasible=sum(r[head.index("feasible")] == "1" for r in body), eligible=sum(r[head.index("eligible")] == "1" for r in body))
    assert csv_n == dict(rows=res["summary"]["n"], feasible=res["summary"]["feasible"], eligible=res["summary"]["eligible"])
    assert sorted(k for c in res["timing"]["calls"] for k in c["shards"]) == list(range(int(opt["shards"])))
    assert sum(c["variants"] for c in res["timing"]["calls"]) == res["M"]
    fea = fea_state(fea_names, opt["fea-cases-out"], [c["key"] for c in fc["cases"]], dict(csv=csv_path, M=res["M"], feasible=csv_n["feasible"]))
    assert res["calculix"]["results"] is None or fea["status"] == "посчитан"      # итог CalculiX в итоге слияния - только после прогона
    cnt = {}
    for d in ev:
        cnt[d["ev"]] = cnt.get(d["ev"], 0) + 1
    return dict(f36=f36, fea36=fea36, j36=j36, names=names, fea_names=fea_names, run_id=rid, date=day(rs[0]["ts"]), launches=len(la), ev=cnt,
                res_rel=res_rel, res=res, out_dir=opt["out-dir"], cases_rel=opt["fea-cases-out"], cases=len(fc["cases"]),
                cases_variants=len({c["key"].split(":")[0] for c in fc["cases"]}), top=fc["top"],
                fea=fea, csv=csv_path, csv_n=csv_n, cost=_ledger("-" + rid.rsplit("-", 1)[1]))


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
    # «Нет» 1: профиль v3e для KV-1 - как v3e (части, машины, пины кода уровня 0, слияние, файл задач с runner.py plan)
    v3e, src_j0 = M["v3e"], open(os.path.join(FUN, "make_jobs_l0.py"), encoding="utf-8").read()
    wv3e = re.findall(r'build\("(\w+)"\)', re.search(r"def write_v3e\(.*?\n(?=def |\Z)", src_j0, re.S).group(0))
    jv3e = load(os.path.join(FUN, v3e["file"]))
    src_f0 = open(os.path.join(FUN, "funnel_l0.py"), encoding="utf-8").read()
    files = ast.literal_eval(re.search(r"def code_sha\(\):.*?for f in (\([^)]*\)):", src_f0, re.S).group(1))
    assert "KV-1" not in str(v3e["runs"]) and "KV-3" in str(v3e["runs"]) and wv3e == ["v3e"] and "plan_check" in jv3e
    assert v3e["pins"] == M["v3e_pin"] and sorted(M["v3e_pin"]) == sorted(files) and not M["v3_kv1"].get("pins")
    assert not os.path.exists(os.path.join(FUN, "jobs_l0_v3e_kv1.json"))
    out.append(f"профиля «v3e для KV-1» нет — v3e считает только KV-3, write_v3e собирает только его ({v3e['file']}); шаг --v3-kv1 пишет в "
               f"{M['v3_dir']}/ (записи прогонов v3, без сверки кода). Нужен профиль runs=[(\"KV-1\", 200000)], {v3e['shards']} частей, "
               f"{v3e['machines']} машин, out_dir {v3e['out_dir']}, сверка sha256 {len(v3e['pins'])} файлов кода уровня 0 (V3E_PIN), merge top "
               f"{v3e['merge']['top']} / target {v3e['merge']['target']} (как v3e) и запись файла задач с runner.py plan (как write_v3e) → "
               f"jobs_l0_v3e_kv1.json и команда слияния merge_l0.py --kv KV-1 --n 200000 --out-dir routes/gtu/funnel/{v3e['out_dir']}.")
    # «Нет» 2: отборы KV-1 - на старом коде уровня 0; текущий код - тот, на котором собран файл задач v3e KV-3
    sel = []                         # (версия - каталог прогона, N, code_sha файла отбора) - каждая пара из своего файла
    for d, n in (("l0_aws_v3", 200000), ("l0_aws_v3", 400000), ("l0_aws_v3c", 200000)):
        sx = load(os.path.join(FUN, d, f"funnel_l0_select_KV-1_n{n}.json"))
        rx = l0(f"{d}/funnel_l0_results_KV-1_n{n}.json")
        assert sx["code_sha"] == rx["merge_checks"]["code_sha"] and sx["n"] == n
        sel.append((d.replace("l0_aws_", ""), n, sx["code_sha"]))
    src_l1f = open(os.path.join(FUN, "funnel_l1.py"), encoding="utf-8").read()
    assert re.search(r"def load_select\(.*?code_sha", src_l1f, re.S)
    assert M["code_sha"] == h["l0_code_sha_now"] == jv3e["input"]["l0_code_sha"] and M["code_sha"] not in {x[2] for x in sel}
    out.append(f"отборы KV-1 на прежнем коде уровня 0 — {', '.join(f'{v} N {th(n)}: {c}' for v, n, c in sel)}: уровень 1 их не примет "
               f"(funnel_l1.load_select) — код уровня 0 на дату сводки {M['code_sha']} (тест сводки сверяет его с текущим кодом), на нём собран "
               f"{v3e['file']} (input.l0_code_sha) и посчитан v3e KV-3; KV-1 считать уровнем 0 заново на этом коде.")
    # план, п. 1: патчи применены (статус README отложенных патчей и флаги v3.6 уровня 1), v3e KV-3 запущен - итогов нет
    hdir = os.path.join(ROOT, ".agent", "held", "2026-12-10")
    held = sorted(f for f in os.listdir(hdir) if f.endswith(".patch"))
    st = re.search(r"^\*\*Статус \((\d\d\.\d\d\.\d{4})\): применено\.\*\*", open(os.path.join(hdir, "README.md"), encoding="utf-8").read(), re.M)
    assert [f[:4] for f in held] == ["0001", "0002"] and "v35-r5" in held[0] and "v36" in held[1] and st
    assert all(re.search(rf"^{k} = True\b", src_l1f, re.M) for k in ("DISC_V36", "BLADE2_V36"))      # 0002 применён: правила v3.6 включены
    run = h["jobs_l0_v3e_kv3"]["run"]
    rid = re.fullmatch(r"(\d{4})(\d\d)(\d\d)T\d{6}Z-[0-9a-f]{4}", run["run_id"])
    day = f"{rid.group(3)}.{rid.group(2)}.{rid.group(1)}"
    launch, end, run_end = set(), {}, 0                # журнал раннера: запуск и конец каждой машины, конец прогона
    with open(LEDGER, encoding="utf-8") as f:
        for ln in f:
            if run["run_id"] in ln:
                d = json.loads(ln)
                if d.get("run_id") != run["run_id"]:
                    continue
                if d["ev"] == "launch":
                    launch.add(d["iid"])
                elif d["ev"] == "end":
                    end[d["iid"]] = d["outcome"]
                run_end += d["ev"] == "run_end"
    assert launch and set(end) == launch and set(end.values()) == {"done"} and run_end == 1
    (kv3, n3), = v3e["runs"]
    rv = l0(f"{v3e['out_dir']}/funnel_l0_results_{kv3}_n{n3}.json")
    sv = load(os.path.join(FUN, v3e["out_dir"], f"funnel_l0_select_{kv3}_n{n3}.json"))
    assert rv["merge_checks"]["code_sha"] == sv["code_sha"] == M["code_sha"] and rv["selection"]["n_selected"] == len(sv["selected"])
    assert run["status"] == "посчитан" and run["date"] == day and run["machines"] == len(launch)
    # L1 v3.6 KV-3: вход - этот отбор; сборка готова (v35_ready), отпечаток выборки и код уровня 0 сходятся (как проверяет load_select)
    src_mj1 = open(os.path.join(FUN, "make_jobs_l1.py"), encoding="utf-8").read()
    p36 = re.search(r'PROFILES\["v36"\] = dict\((.*?)\n\S', src_mj1, re.S).group(1)
    in36, m36 = re.search(r'\binput=f"\{REL\}/(\S+?)"', p36).group(1), int(re.search(r"\bM=(\d+)", p36).group(1))
    f36 = re.search(r'\bfile="(jobs_l1_v36\.json)"', p36).group(1)
    fea36 = re.search(r'\bfea_file="(\S+?)"', p36).group(1)
    assert in36 == f"{v3e['out_dir']}/funnel_l0_select_{kv3}_n{n3}.json"
    assert M["v36_ready"] == [True, []] and M["v3e_sel_fp"]["file"] == M["v3e_sel_fp"]["local"] == sv["fingerprint"]
    assert len(sv["selected"]) <= m36
    # файл задач L1 v3.6 собран на этом отборе: записей - отбор без одновальных гибридов (ниша «1р» архетипа «гибрид»), M не обрезает,
    # смета - на эти варианты и все задачи файла; посчитан: прогон в журнале раннера, итог слияния и случаи CalculiX - в ветке (l1_v36)
    j36 = load(os.path.join(FUN, f36))
    i36, e36 = j36["input"], j36["estimate"]
    hyb = sum(1 for x in sv["selected"] if x["arch"] == "гибрид" and x["niche"].split("|")[1] == "1р")
    assert i36["n_skipped_single_hybrids"] == hyb and i36["skip_single_hybrids"]
    assert i36["file"] == f"routes/gtu/funnel/{in36}" and not i36["pending"] and i36["entries"] + i36["n_skipped_single_hybrids"] == len(sv["selected"])
    assert i36["M"] == i36["entries"] == e36["variants"] and i36["M_requested"] == m36 and e36["machines"] == len(j36["jobs"])
    L = l1_v36()
    assert (L["f36"], L["fea36"]) == (f36, fea36) and os.path.exists(os.path.join(FUN, fea36))
    rs, a = L["res"]["summary"], L["cost"]
    L36 = h["l1_v36_kv3"]
    assert (L36["status"], L36["built"], L36["run"]["run_id"], L36["fea"]["status"]) == ("посчитан", True, L["run_id"], L["fea"]["status"])
    out.append(f"1. Сделано: патчи {'/'.join(f[:4] for f in held)} применены (статус {st.group(1)}, .agent/held/2026-12-10); код уровня 0 — "
               f"{M['code_sha']}; на нём уровень 0 v3e {kv3} {th(n3)} посчитан: прогон {run['run_id']} ({day}, {len(launch)} машин, конец каждой и "
               f"конец прогона — в ledger.jsonl), итоги и отбор — {v3e['out_dir']}/: допустимых {th(rv['summary']['feasible'])} "
               f"({fmt(100 * rv['summary']['feasible_share'], 1)} %), отбор {th(len(sv['selected']))} при цели {th(rv['selection']['target'])} "
               f"(ниш {th(rv['selection']['feasible_niches'])}), code_sha {sv['code_sha']}. Уровень 1 v3.6 KV-3 посчитан (оценка — модели уровня 1): "
               f"вход принят (make_jobs_l1.v35_ready, funnel_l1.load_select — без замечаний), файл задач {f36} (make_jobs_l1.py --v36): "
               f"{th(i36['entries'])} {pl(i36['entries'], 'вариант', 'варианта', 'вариантов')} — отбор {th(len(sv['selected']))} без "
               f"{th(i36['n_skipped_single_hybrids'])} одновальных гибридов, M = {th(m36)} не обрезает; {e36['machines']} "
               f"{pl(e36['machines'], 'машина', 'машины', 'машин')}, смета {fmt(e36['usd']['total_expected'], 2)} долл. ожидаемо, верх "
               f"{fmt(e36['upper_bound_usd'], 2)}. Прогон {L['run_id']} ({L['date']}, {L['launches']} {pl(L['launches'], 'машина', 'машины', 'машин')}; "
               f"run_start со всеми задачами файла, конец каждой машины с исходом done и конец прогона — в ledger.jsonl): по журналу "
               f"{fmt(a['usd'] + a['xfer'], 3)} долл. (машины + диск + IPv4 {fmt(a['usd'], 3)}, передача {fmt(a['xfer'], 1)}); итоги — "
               f"{L['out_dir'][len(REL):]}/: решено {th(rs['n'])} из {th(L['res']['M'])} (частей {L['res']['merge_checks']['files']} из "
               f"{L['res']['merge_checks']['shards_expected']}, пропусков и повторов нет), прошли правила v3.6 {th(rs['feasible'])} "
               f"({fmt(100 * rs['feasible'] / rs['n'], 1)} %). Прочность CalculiX — {fea36} (задача {', '.join(L['fea_names'])}, вход "
               f"{L['cases_rel'][len(REL):]} — {th(L['cases'])} {pl(L['cases'], 'случай', 'случая', 'случаев')}: колёса {th(L['cases_variants'])} "
               f"{pl(L['cases_variants'], 'варианта', 'вариантов', 'вариантов')}, отбор лучших — до {th(L['top'])}): {L['fea']['text']}. KV-1 этот "
               "прогон не считает.")
    out.append(f"2. Профиль L0 «v3e-kv1» в make_jobs_l0.py (выше) → jobs_l0_v3e_kv1.json на коде {M['code_sha']}, runner.py plan (без AWS), смета; "
               "запуск — в сессии с ключами.")
    # «Нет» 3: уровень 1 v3.6 - только KV-3 (вход - отбор v3e), KV-1 - масштабированием TOP_N отобранных
    src_l1 = open(os.path.join(FUN, "make_jobs_l1.py"), encoding="utf-8").read()
    v36 = re.search(r'PROFILES\["v36"\] = dict\((.*?)\n\S', src_l1, re.S).group(1)
    v36_in = re.search(r'\binput=f"\{REL\}/(\S+?)"', v36).group(1)
    M1 = int(re.search(r"\bM=(\d+)", v36).group(1))
    src_m1 = open(os.path.join(FUN, "merge_l1.py"), encoding="utf-8").read()
    top_n = int(re.search(r"^TOP_N = (\d+)", src_m1, re.M).group(1))
    assert v36_in == f"{v3e['out_dir']}/funnel_l0_select_{kv3}_n{n3}.json" and set(re.findall(r"--kv (KV-\d)", src_l1)) == {"KV-3"}
    assert "select_KV-1" not in src_l1 and re.search(r"def run_merge\(.*?scale_kv=\(\"KV-1\"", src_m1, re.S) and 'add_argument("--no-scale"' in src_m1
    out.append(f"make_jobs_l1.py: вход v3.6 — только отбор KV-3 ({v36_in}), слияние --kv KV-3; профиля KV-1 нет")
    out.append(f"KV-1 входит в воронку только масштабированием {top_n} отобранных KV-3 (merge_l1.scale")
    # план, п. 4: вход L1 KV-1 - отбор v3e KV-1 (каталог out_dir v3e), без масштабирования
    assert not os.path.exists(os.path.join(FUN, "jobs_l1_v36_kv1.json"))
    out.append(f"4. Слияние merge_l0 → отбор KV-1 в ветку → профиль L1 v3.6 KV-1 в make_jobs_l1.py (вход {v3e['out_dir']}/funnel_l0_select_KV-1_n200000.json, "
               "--kv KV-1, --no-scale) → jobs_l1_v36_kv1.json, plan.")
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
    # «Нет» 5: отбора v3e KV-1 нет - прогноз по отбору v3 (больше M уровня 1), правило усечения - до профиля L1 v3.6 KV-1
    assert s0["n_selected"] > M1 and s0["K_per_niche"] == 1 and s0["n_selected"] > s0["target"]
    assert s0["reasons"]["ниша"] == s0["feasible_niches"] and sum(s0["reasons"].values()) >= s0["n_selected"]     # «с пересечениями»
    assert not os.path.exists(os.path.join(FUN, v3e["out_dir"], "funnel_l0_select_KV-1_n200000.json"))
    out.append(f"отбора KV-1 на коде уровня 0 v3e ещё нет (отборы v3 уровень 1 не примет — выше), а правила усечения для него нет: прогноз "
               f"(оценка) — отбор KV-1 v3 при N {th(r200['n'])} дал {th(s0['n_selected'])} записей при цели {th(s0['target'])} (ниш "
               f"{th(s0['feasible_niches'])}, по одной на нишу; причины отбора: {', '.join(f'{k} {th(v)}' for k, v in s0['reasons'].items())} — "
               f"с пересечениями); если отбор v3e KV-1 (merge target {v3e['merge']['target']}) так же превысит цель, "
               f"M уровня 1 v3.6 = {th(M1)} его обрежет — правило решить до профиля L1 v3.6 KV-1 (план, пункт 4).")
    # план, п. 3: сходимость
    n2, h2, sh2 = growth(r200)
    n4, h4, sh4 = growth(r400)
    g = h["l0_runs"][0]["convergence_growth"][-1]
    assert (g["new_niches"], g["niches_half"]) == (n2, h2) and g["share"] == pytest.approx(sh2, abs=6e-5) and sh2 < M["v3_conv"]
    out.append(f"3. N = {th(r200['n'])}: по правилу сходимости v3 (прирост допустимых ниш при удвоении < {fmt(100 * M['v3_conv'], 0)} %) KV-1 v3 "
               f"сошёлся уже при {th(r200['n'])} ({th(n2)} новых из {th(h2)} = {fmt(100 * sh2, 1)} %); {th(r400['n'])} дал {th(n4)} новых ниш "
               f"({fmt(100 * sh4, 2)} %). Код уровня 0 с v3 менялся — правило проверить на итогах v3e KV-1.")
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
                xmax=max(d["xfer_usd"] or 0 for d in st.values()), regions=sorted({d["region"] for d in st.values()}),
                zero=sorted({d["region"] for d in st.values() if not d["xfer_usd"]}))


def frags_cost():
    F, M = S()["funnel"], model()
    el = lambda rel: sum(c["elapsed_s"] for c in l0(rel)["timing"]["calls"]) / 60          # noqa: E731 - минуты счёта (настенное время частей)
    a9, a0, aE = _ledger("-9da4"), _ledger("-09d9"), _ledger("-c112")
    c400 = el("l0_aws_v3/funnel_l0_results_KV-1_n400000.json")
    n400 = l0("l0_aws_v3/funnel_l0_results_KV-1_n400000.json")["n"]
    k0 = (a0["mins"] - c400) + c400 * 200000 / n400
    k0u = k0 * a0["usd"] / a0["mins"]
    ratio = el("l0_aws_v3c/funnel_l0_results_KV-1_n200000.json") / el("l0_aws_v3c/funnel_l0_results_KV-3_n200000.json")
    c3 = el("l0_aws_v3d/funnel_l0_results_KV-3_n200000.json")
    k9 = (a9["mins"] - c3) + c3 * ratio
    k9u = k9 * a9["usd"] / a9["mins"]
    cE = el("l0_aws_v3e/funnel_l0_results_KV-3_n200000.json")
    kE = (aE["mins"] - cE) + cE * ratio
    kEu = kE * aE["usd"] / aE["mins"]
    e1, e3 = M["est_kv1"], M["est_kv3"]
    jl0 = load(os.path.join(FUN, "jobs_l0_v3e_kv3.json"))["estimate"]
    L = l1_v36()                       # уровень 1 v3.6 KV-3 для сравнения: прогон по журналу и смета его файла задач
    assert L["res"]["M"] == L["j36"]["estimate"]["variants"] and L["cost"]["n"] == L["launches"]
    # «смета и верх передачу раннера не включают»: ожидаемое - спот (alt) + диск/IPv4 + S3 + выгрузка оценщика, и выгрузка меньше
    # передачи раннера одной машины (xfer_usd журнала); верх - правило раннера без передачи
    eu = L["j36"]["estimate"]["usd"]
    assert eu["total_expected"] == pytest.approx(eu["spot_alt"] + eu["disk_ipv4"] + eu["s3_month"] + eu["transfer"], abs=6e-4)
    assert 0 <= eu["transfer"] < L["cost"]["xmax"] / 10 and L["cost"]["xfer"] > 0
    assert re.fullmatch(r"раннер: \(MaxPrice \+ диск \+ IPv4\) × \(max_min \+ 10\) / 60 на машину", L["j36"]["estimate"]["upper_bound_rule"])
    assert (e3["exp"], e3["up"]) == (jl0["usd"]["total_expected"], jl0["upper_bound_usd"])          # оценщик проверен на KV-3
    E = F["cost_kv1_l0_estimator"]["kv1_v3e_200000"]
    assert (E["machines"], E["machine_min"], E["total_expected_usd"], E["upper_bound_usd"]) == (e1["machines"], e1["machine_min"], e1["exp"], e1["up"])
    xmax = max(a9["xmax"], a0["xmax"], aE["xmax"])
    zero = sorted(set(a9["zero"]) | set(a0["zero"]) | set(aE["zero"]))        # регион без передачи раннера (корзина) - один
    assert len(zero) == 1
    ways = (k0u, k9u, kEu, e1["exp"])
    nw = {4: ("четыре", "четырьмя")}[len(ways)]
    lo, hi = min(ways), max(ways)
    assert max(k0u, k9u, kEu) < min(a9["usd"], aE["usd"]) and e1["exp"] < jl0["usd"]["total_expected"]   # «все четыре способа … дешевле KV-3 L0»
    J0, J9, JE, R = F["cost_kv1_l0_from_09d9"], F["cost_kv1_l0_estimate"], F["cost_kv1_l0_from_c112"], F["cost_kv1_l0_range"]
    assert J0["kv1_machine_min"] == pytest.approx(k0, abs=0.006) and J9["kv1_machine_min"] == pytest.approx(k9, abs=0.006)
    assert JE["kv1_machine_min"] == pytest.approx(kE, abs=0.006) and aE["n"] == 6 and aE["xfer"] == pytest.approx(1.2)
    assert R["no_transfer_usd"] == [pytest.approx(lo, abs=6e-4), pytest.approx(hi, abs=6e-4)]
    assert R["with_transfer_usd"][1] == pytest.approx(hi + a9["n"] * xmax, abs=1e-3)
    return [
        f"(1) Прямой прогон KV-1 `{a0['run_id']}` (L0 v3 KV-1 N {th(n400)}, {a0['n']} машин, регионы {', '.join(a0['regions'])}; код v3, не v3e): "
        f"{fmt(a0['mins'], 2)} машино-мин, из них счёт {fmt(c400, 2)} (сумма настенного времени частей итога), подготовка {fmt(a0['mins'] - c400, 2)}; "
        f"машины + диск + IPv4 {fmt(a0['usd'], 3)} долл., передача {fmt(a0['xfer'], 1)} долл.; при N 200 000 счёт вдвое меньше — {fmt(k0, 1)} машино-мин, "
        f"{fmt(k0u, 3)} долл.",
        f"(2) Аналог KV-3 L0 v3d `{a9['run_id']}`: {a9['n']} машин, {fmt(a9['mins'], 2)} машино-мин, машины + диск + IPv4 {fmt(a9['usd'], 3)} долл., "
        f"передача {fmt(a9['xfer'], 1)} долл., всего {fmt(a9['usd'] + a9['xfer'], 3)} долл.; счёт KV-1 / KV-3 в прогоне v3c — {fmt(ratio, 3)}, машинное "
        f"время KV-1 {fmt(k9, 1)} мин (подготовка {fmt(a9['mins'] - c3, 1)} мин — как у 9da4), {fmt(k9u, 3)} долл. (3) Аналог KV-3 L0 v3e "
        f"`{aE['run_id']}` (код уровня 0 плана, тот же профиль v3e, что нужен KV-1): {aE['n']} машин, {fmt(aE['mins'], 2)} машино-мин, из них счёт "
        f"{fmt(cE, 2)}, машины + диск + IPv4 {fmt(aE['usd'], 3)} долл., передача {fmt(aE['xfer'], 1)} долл., всего {fmt(aE['usd'] + aE['xfer'], 3)} "
        f"долл.; с тем же отношением KV-1 / KV-3 — {fmt(kE, 1)} мин (подготовка {fmt(aE['mins'] - cE, 1)} мин — как у c112), {fmt(kEu, 3)} долл. "
        "(4) Оценщик",
        f"дал смету файла `jobs_l0_v3e_kv3.json`: {fmt(e3['exp'], 3)} долл. — совпало): {e1['machines']} машин, {fmt(e1['machine_min'], 2)} мин на машину, "
        f"{fmt(e1['exp'], 2)} долл. ожидаемо, верх {fmt(e1['up'], 2)} долл. (без передачи раннера)",
        f"для v3e KV-3 дал {fmt(jl0['usd']['total_expected'], 3)} долл. против {fmt(aE['usd'], 3)} фактических у c112 (тот же файл задач) — в "
        f"{fmt(jl0['usd']['total_expected'] / round(aE['usd'], 3), 1)} раза выше журнала. Все {nw[0]} способа ставят KV-1 L0 дешевле KV-3 L0 без передачи.",
        f"Передача раннера — {fmt(xmax, 1)} долл. на машину вне {zero[0]}, в {zero[0]} — 0: от 0 до {fmt(a9['n'] * xmax, 1)} долл. на {a9['n']} машин "
        f"(9da4 — {fmt(a9['xfer'], 1)}, 09d9 — {fmt(a0['xfer'], 1)}, c112 — {fmt(aE['xfer'], 1)}). Итого KV-1 L0 (оценка): без передачи "
        f"{fmt(lo, 3)}–{fmt(hi, 2)} долл., с передачей — "
        f"до {fmt(hi + a9['n'] * xmax, 2)} долл. (верх оценщика с передачей — {fmt(e1['up'] + a9['n'] * xmax, 2)}).",
        f"Уровень 1 KV-3 v3.6 для сравнения — прогон `{L['run_id']}` (`{L['f36']}`, {th(L['res']['M'])} "
        f"{pl(L['res']['M'], 'вариант', 'варианта', 'вариантов')} расчёта): по журналу {fmt(L['cost']['usd'], 3)} долл. без передачи раннера (с ней "
        f"{fmt(L['cost']['usd'] + L['cost']['xfer'], 3)}) при смете {fmt(L['j36']['estimate']['usd']['total_expected'], 2)} долл. ожидаемо, верх "
        f"{fmt(L['j36']['estimate']['upper_bound_usd'], 2)} — смета и верх передачу раннера не включают; времени L1 для KV-1 нет",
        f"Стоимость L0 KV-1 N 200 000 — оценка {nw[1]} способами",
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


QN = r"([+−]?\d+(?:,\d+)?)"


def _num(s):
    """напечатанное число -> (значение, знаков после запятой)"""
    return float(s.replace("−", "-").replace(",", ".")), len(s.split(",")[1]) if "," in s else 0


def printed_values():
    """все напечатанные значения величин кандидатов в разделе: {(uid, величина): [строка, …]} - строки лидеров, таблица кандидатов,
    пояснения ролей, абзацы повторов острова, выводы 1 и 4 (свой разбор текста, не фрагменты выше)"""
    sec, got, prof = SEC(), {}, {}
    add = lambda uid, q, s: got.setdefault((uid, q), []).append(s)          # noqa: E731
    roles = ("лучший КПД на клеммах", "лучший КПД на тонну", "самый консервативный по TRL")
    role_uid = {}
    for m in re.finditer(r"^- (\w+), лучшая по (?:КПД/т|КПД) `(KV-1:\d+:\d+)`: .*?, воздух " + QN + " % к G0", sec, re.M):
        prof[m.group(2)] = m.group(1)
        add(m.group(2), "dG", m.group(3))
    for m in re.finditer(r"^\| (" + "|".join(roles) + r") \| (\w+) `([^`]+)` \| " + QN + r" \(" + QN + r"\) \| " + QN + r" \| .*\| "
                         + QN + " % / " + QN + " % / " + QN + r" °C \| [^|]+ \|$", sec, re.M):
        role_uid[m.group(1)] = u = m.group(3)
        assert prof.setdefault(u, m.group(2)) == m.group(2)
        for q, s in zip(("eff", "eff_pp", "mass", "dG", "dW", "dT"), m.groups()[3:]):
            add(u, q, s)
    for m in re.finditer(r"^- (" + "|".join(roles) + r") — .*$", sec, re.M):
        u, ln = role_uid[m.group(1)], m.group(0)
        for q, pat in (("fuel", r"Топливо " + QN + r" %\."), ("P_margin", r"Запас мощности при расходе на допуске пакета — " + QN + " %"),
                       ("dGa", r"К опубликованному входу [\d,]+ кг/с воздух " + QN + " %")):
            for x in re.findall(pat, ln):
                add(u, q, x)
    for m in re.finditer(r"Повтор острова `([^`]+)` \([^)]*\): воздух " + QN + r" кг/с \(" + QN + r" %\), выхлоп " + QN + r" кг/с \(" + QN
                         + r" %\) при " + QN + r" °C \(" + QN + r" °C\).*?потери тракта: вход ×" + QN, sec):
        for q, s in zip(("G", "dG", "W", "dW", "T", "dT", "dp_in"), m.groups()[1:]):
            add(m.group(1), q, s)
    ce, cc = role_uid[roles[0]], role_uid[roles[2]]
    m = re.search(r"с рекуператором [\d,]+ и монокристаллом \(full\) — " + QN + r" % \(" + QN + r" п\. п\., топливо " + QN + r" %\) ценой "
                  r"массы " + QN + " т против " + QN + " т у литой схемы", sec)
    for q, s in zip(("eff", "eff_pp", "fuel", "mass"), m.groups()[:4]):
        add(ce, q, s)
    add(cc, "mass", m.group(5))
    m = re.search(r"Расчётная точка первого образца — `" + re.escape(cc) + r"` \([^;]*; TRL \d, " + QN + " %, " + QN + r" т\): .*?Повтор острова: "
                  r"воздух " + QN + r" % к G0 \(к опубликованным [\d,]+ кг/с — " + QN + r" %\), выхлоп " + QN + " %, его температура " + QN
                  + r" °C.*?потери входа ×" + QN + ", запас мощности при расходе на допуске пакета " + QN + " %", sec)
    for q, s in zip(("eff", "mass", "dG", "dGa", "dW", "dT", "dp_in", "P_margin"), m.groups()):
        add(cc, q, s)
    m = re.search(r"`" + re.escape(ce) + r"` — цель по КПД следующей ступени \(рекуператор, SC\): повтор острова — воздух " + QN + " %, выхлоп "
                  + QN + r" °C \(" + QN + r" °C\)", sec)
    for q, s in zip(("dG", "T", "dT"), m.groups()):
        add(ce, q, s)
    return got, role_uid, prof


def test_one_quantity_one_value():
    """одна величина - одно число по всему разделу: у каждой величины кандидата (воздух, выхлоп, его температура - абсолютные и к точке
    пакета, воздух к входу 5,8 кг/с, КПД, к паспорту, топливо, масса, запас мощности, потери входа) все напечатанные значения с одним
    числом знаков совпадают строкой, с разным - округления одного числа; величины стыка - внутри интервала всех источников строки
    (flow: число, округлённое дважды или из менее точного источника, выпадает - так было с «воздух −20,5 %» при −20,4456…−20,445)"""
    got, role_uid, prof = printed_values()
    pt, gs = point(), fleet()["GS"]
    byu = {c["uid"]: c for c in cands()}
    assert set(role_uid.values()) == set(byu)
    # сколько раз величина напечатана (разбор нашёл все места): воздух лучшего КПД - лидеры, таблица, повтор, вывод 4
    n = {k: len(v) for k, v in got.items()}
    ce, cf, cc = (role_uid[r] for r in ("лучший КПД на клеммах", "лучший КПД на тонну", "самый консервативный по TRL"))
    assert (n[(ce, "dG")], n[(ce, "dT")], n[(ce, "eff_pp")], n[(ce, "fuel")], n[(ce, "mass")], n[(ce, "dp_in")]) == (4, 3, 2, 2, 2, 1)
    assert (n[(cc, "dG")], n[(cc, "dGa")], n[(cc, "dW")], n[(cc, "dT")], n[(cc, "eff")], n[(cc, "mass")], n[(cc, "P_margin")],
            n[(cc, "dp_in")]) == (3, 2, 3, 3, 2, 3, 2, 2)
    assert (n[(cf, "dG")], n[(cf, "dT")]) == (2, 1) and len({u for u, q in got if q == "dG"}) == 9      # 8 лидеров + c3
    for (u, q), vals in got.items():
        nums = [_num(s) for s in vals]
        for nd in {d for _, d in nums}:
            assert len({s for s, (_, d) in zip(vals, nums) if d == nd}) == 1, (u, q, vals)        # один знак - одна строка
        lo = max(v - 0.5 * 10 ** -d for v, d in nums)
        hi = min(v + 0.5 * 10 ** -d for v, d in nums)
        assert lo <= hi + 1e-9, (u, q, vals)                                                     # разные знаки - одно число
        fb, eff = flow(prof[u], u), rows(prof[u])[u]["eff"]
        src = dict(G=fb["G"], W=fb["W"], T=fb["T"], dG=[100 * (x / pt["G0"] - 1) for x in fb["G"]],
                   dW=fb["W"] and [100 * (x / pt["W0"] - 1) for x in fb["W"]], dT=fb["T"] and [x - pt["T0"] for x in fb["T"]],
                   dGa=[100 * (x / pt["G_pub"] - 1) for x in fb["G"]], eff=[eff] * 2, eff_pp=[eff - gs["eff_pct"]] * 2,
                   fuel=[100 * (gs["eff_pct"] / eff - 1)] * 2).get(q)
        if src:      # напечатанное число - округление точки внутри интервала источников (касание края - не попадание)
            assert max(lo, src[0]) < min(hi, src[1]) or src[0] == src[1] and lo - 1e-9 <= src[0] <= hi + 1e-9, (u, q, vals, src)


def test_files_table_row():
    """строка kv1_v23_summary.py в таблице «Файлы» README процесса - одна, сразу после строки test_process.py"""
    lines = open(README, encoding="utf-8").read().splitlines()
    at = [i for i, ln in enumerate(lines) if ln.startswith("| `kv1_v23_summary.py` → `kv1_v23_summary.json` |")]
    assert len(at) == 1 and lines[at[0] - 1].startswith("| `test_process.py` |")


def test_code_block_commands():
    """блок кода: повторы острова - те же uid и профили, что у кандидатов с повтором"""
    code = re.findall(r"```bash\n(.*?)```", SEC(), re.S)
    assert len(code) == 1
    for c in cands():
        if c["rp"]:
            env = "" if c["p"] == "full" else c["p"]
            assert f"GTU_PROCESS_PROFILE={env} python3 kv1_v23_summary.py replay --profile {c['p']} --uid {c['uid']} " in code[0]
