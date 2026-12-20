"""Раздел README «Итог L1 v3.6 KV-3»: каждое число - пересчёт из файлов, а не из текста.

Источники: итоги слияния L1 v3.6 и v3.5 (aws/l1_v36/, aws/l1_v35/: CSV всех вариантов, итог merge_l1, отбор 50, случаи CalculiX),
журнал AWS platform/aws/ledger.jsonl, итог повторного слияния v3.5, файлы задач и исходники правил (как текст). Писателя раздела нет:
он написан вручную, а тест считает каждое число своим кодом - merge_l1, funnel_l1 и runner не импортируются. Отбор 50 и его
сходимость повторяются своей реализацией жадного правила; она сверяется с div_rank CSV (полный отбор) и с полями итога.
Сторож: каждое число раздела вне `кода` лежит внутри проверенной фразы, файлы в `кавычках-кода` существуют. Растяжка CalculiX:
раздел и статус части L1 v3.6 говорят «CalculiX L1 v3.6 посчитан» - верно, когда в ветке есть ровно один его прогон в журнале
(run_start и run_end с кодом 0 у задач jobs_l1_v36_fea.json), итог funnel_l1_fea_results.json этого прогона под aws/l1_v36/ и повторное
слияние l1_v36_fea_life_remerge.json с этим итогом (fea_done; следы ищет fea_evidence). До 19.12.2026 раздел говорил «следующий шаг -
CalculiX» под обратной растяжкой.
"""
import csv
import datetime
import functools
import glob
import hashlib
import json
import math
import os
import re
import statistics
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(GTU))
README = os.path.join(HERE, "README.md")
LEDGER = os.path.join(GTU, "platform", "aws", "ledger.jsonl")
HEAD = "### Итог L1 v3.6 KV-3 ("
VERS = {"v36": dict(dir=os.path.join(HERE, "aws", "l1_v36"), job="l1-v36-m", l0="l0_aws_v3e"),
        "v35": dict(dir=os.path.join(HERE, "aws", "l1_v35"), job="l1-v35-m", l0="l0_aws_v3d")}
SEL_FILE = "funnel_l0_select_KV-3_n200000.json"
ENV_CODES = ("envelope", "env_W", "env_L", "env_H")


# =========================================================================== формат чисел README
def fi(n):
    """целое с пробелом между разрядами: 3 805"""
    return f"{int(n):,}".replace(",", " ")


def fd(x, k):
    """десятичная запятая, k знаков"""
    return f"{float(x):.{k}f}".replace(".", ",")


def pct(a, b):
    return fd(100.0 * a / b, 1)


def norm(text):
    """перенос строки (с отступами вокруг) - пробел: фразы не зависят от переноса"""
    return re.sub(r"[ \t]*\n[ \t]*", " ", text)


# =========================================================================== файлы
@functools.lru_cache(None)
def results(v):
    p = glob.glob(os.path.join(VERS[v]["dir"], "funnel_l1_results_KV-3_m*.json"))
    assert len(p) == 1, p
    return json.load(open(p[0], encoding="utf-8"))


@functools.lru_cache(None)
def rows(v):
    p = glob.glob(os.path.join(VERS[v]["dir"], "funnel_l1_KV-3_m*.csv"))
    assert len(p) == 1 and os.path.basename(p[0]) == results(v)["files"]["csv"], p
    return tuple(csv.DictReader(open(p[0], encoding="utf-8")))


@functools.lru_cache(None)
def top50(v):
    return json.load(open(os.path.join(VERS[v]["dir"], results(v)["files"]["top50"]), encoding="utf-8"))


@functools.lru_cache(None)
def fea_cases(v):
    return json.load(open(os.path.join(VERS[v]["dir"], "funnel_l1_fea_cases.json"), encoding="utf-8"))


def src(*parts):
    return open(os.path.join(GTU, *parts), encoding="utf-8").read()


FEA_JOBS = "jobs_l1_v36_fea.json"


def fea_evidence(ledger=LEDGER, here=HERE, res=None):
    """следы запуска или итогов CalculiX уровня 1 v3.6 (задачи файла FEA_JOBS): событие задачи в журнале AWS (run_start со списком jobs
    или любое событие с полем job), итог funnel_l1_fea_results.json на любой глубине под aws/l1_v36*, повторное слияние (*remerge*.json)
    с итогом CalculiX из aws/l1_v36*, заполненный calculix.results итога слияния v3.6 (res). Пусто - CalculiX не запускался"""
    names = {j["name"] for j in json.load(open(os.path.join(here, FEA_JOBS), encoding="utf-8"))["jobs"]}
    out = []
    for n, line in enumerate(open(ledger, encoding="utf-8"), 1):
        try:
            r = json.loads(line)
        except json.JSONDecodeError:
            continue
        if r.get("job") in names or (r.get("ev") == "run_start" and names & set(r.get("jobs") or [])):
            out.append(f"{os.path.basename(ledger)}:{n} {r.get('ev')} {r.get('run_id')}")
    out += sorted(os.path.relpath(f, here) for f in glob.glob(os.path.join(here, "aws", "l1_v36*", "**", "funnel_l1_fea_results.json"),
                                                               recursive=True))
    for f in sorted(glob.glob(os.path.join(here, "*remerge*.json"))):
        fr = (json.load(open(f, encoding="utf-8")).get("inputs") or {}).get("fea_results") or ""
        if os.path.basename(f).startswith("l1_v36") or re.match(r"aws/l1_v36", fr):
            out.append(os.path.relpath(f, here))
    calc = (res if res is not None else results("v36")).get("calculix") or {}
    if calc.get("results") is not None:
        out.append("calculix.results итога слияния L1 v3.6")
    return out


def fea_done():
    """CalculiX L1 v3.6 посчитан: ровно один прогон задач FEA_JOBS в журнале (run_start и run_end с кодом 0 у каждой задачи), итог
    раннера aws/l1_v36/fea_<run_id>/funnel_l1_fea_results.json и повторное слияние l1_v36_fea_life_remerge.json с этим итогом (sha256)
    и CSV L1 v3.6 - иначе утверждения «CalculiX посчитан» неверны. Возвращает (run_id, итог повторного слияния)"""
    names = {j["name"] for j in json.load(open(os.path.join(HERE, FEA_JOBS), encoding="utf-8"))["jobs"]}
    ev = [json.loads(ln) for ln in open(LEDGER, encoding="utf-8") if ln.strip()]
    rid = [r["run_id"] for r in ev if r.get("ev") == "run_start" and names & set(r.get("jobs") or [])]
    assert len(rid) == 1, ("прогонов CalculiX L1 v3.6 в журнале не один", rid)
    end = [r for r in ev if r.get("ev") == "run_end" and r.get("run_id") == rid[0]]
    assert len(end) == 1 and all((end[0].get("results") or {}).get(n, {}).get("exit_code") == 0 for n in names), end
    res = "/".join(("aws", "l1_v36", f"fea_{rid[0]}", "funnel_l1_fea_results.json"))
    rm = json.load(open(os.path.join(HERE, "l1_v36_fea_life_remerge.json"), encoding="utf-8"))
    assert rm["inputs"]["fea_results"] == res and rm["inputs"]["csv"] == "aws/l1_v36/funnel_l1_KV-3_m3805.csv"
    assert rm["inputs"]["fea_results_sha256"] == hashlib.sha256(open(os.path.join(HERE, res), "rb").read()).hexdigest()
    ev_now = fea_evidence()
    assert os.path.normpath(res) in ev_now and "l1_v36_fea_life_remerge.json" in ev_now
    assert "calculix.results итога слияния L1 v3.6" not in ev_now
    return rid[0], rm


def feas(v):
    return [r for r in rows(v) if r["feasible"] == "1"]


def is_true(x):
    return x in ("1", "True", "true")


def codes(r):
    """коды отказа варианта без номера ступени (как сводка: хвост из цифр и «_» отброшен)"""
    return [re.sub(r"[_\d]+$", "", c) for c in (r["reject"] or "").split("|") if c]


@functools.lru_cache(None)
def reject_counts(v):
    occ, var = Counter(), Counter()
    for r in rows(v):
        cs = codes(r)
        occ.update(cs)
        var.update(set(cs))
    return occ, var


def top5(v):
    occ, _ = reject_counts(v)
    return sorted(occ.items(), key=lambda kv: (-kv[1], kv[0]))[:5]


def div_ranked(v):
    """отбор 50 по столбцу div_rank CSV (j по месту)"""
    rs = [r for r in rows(v) if r["div_rank"] not in ("", "None")]
    rs = sorted(rs, key=lambda r: int(float(r["div_rank"])))
    return [int(r["j"]) for r in rs if 1 <= int(float(r["div_rank"])) <= top_n()]


def top_n():
    n = top50("v36")["rule"]["top_n"]
    assert n == top50("v35")["rule"]["top_n"]
    return n


# =========================================================================== свой жадный отбор 50 разных
# константы - те, с которыми писались итоги; годность проверяется тем, что отбор на всех вариантах повторяет div_rank CSV обоих
# прогонов место в место (test_own_greedy_reproduces_selection)
DISC = dict(arch=3.0, rotors=2.0, comp=2.0, turb=2.0, cool=2.0, recup=2.0, rotor_join=1.0, m_cw=1.0, m_tw=1.0, cores=1.0, nt=1.0,
            npt=1.0, comb=1.0, bear=1.0, inlet=1.0, n_ax=1.0, mat_tw=1.0, mat_cw=1.0, m_hot=1.0, mat_hot=1.0, m_comb=1.0, m_case=1.0,
            hot_integral=1.0, recup_integral=1.0, conn=1.0, cartridge=1.0, split_bl=1.0, case_arch=1.0)
CONT = dict(t41=(850.0, 1350.0, False), pi=(2.5, 22.0, True), eps_rec=(0.0, 0.92, False), eta_th_shaft=(20.0, 45.0, False),
            V_env=(2.0, 60.0, True), mass_kg=(500.0, 20000.0, True))
CONT_W, LAM, D0 = 4.0, 1.0, 0.15


def _n01(v, lo, hi, lg):
    if v in ("", None):
        return 0.0
    v = float(v)
    x = (math.log(max(v, 1e-9)) - math.log(lo)) / (math.log(hi) - math.log(lo)) if lg else (v - lo) / (hi - lo)
    return min(1.0, max(0.0, x))


def _dist(a, b):
    dd = sum(w for k, w in DISC.items() if a[k] != b[k])
    dc = math.sqrt(sum((_n01(a[k], *CONT[k]) - _n01(b[k], *CONT[k])) ** 2 for k in CONT) / len(CONT))
    return (dd + CONT_W * dc) / (sum(DISC.values()) + CONT_W)


def above(rs, v):
    """кандидаты отбора: допустимые с итоговой оценкой, взвешенная оценка не ниже порога"""
    thr = top50(v)["rule"]["score_min"]
    return [r for r in rs if r["feasible"] == "1" and r["score"] != "" and float(r["score_w"]) >= thr]


def greedy(rs, v):
    niche_max = top50(v)["rule"]["niche_max"]
    cand = sorted(above(rs, v), key=lambda r: (-float(r["score"]), int(r["j"])))
    sel, dmin, cnt = [], {}, Counter()
    while len(sel) < top_n():
        best = bv = None
        for r in cand:
            if r["j"] in {s["j"] for s in sel} or cnt[r["niche"]] >= niche_max:
                continue
            v_ = float(r["score"]) - (LAM * math.exp(-dmin[r["j"]] / D0) if sel else 0.0)
            if bv is None or v_ > bv + 1e-12 or (abs(v_ - bv) <= 1e-12 and int(r["j"]) < int(best["j"])):
                best, bv = r, v_
        if best is None:
            break
        sel.append(best)
        cnt[best["niche"]] += 1
        for r in cand:
            d = _dist(r, best)
            dmin[r["j"]] = min(dmin.get(r["j"], d), d)
    return [int(r["j"]) for r in sel]


@functools.lru_cache(None)
def convergence(v):
    """(m, выше порога, отобрано, совпало с полным) для M/4 и M/2 - своим отбором"""
    rs, M = rows(v), len(rows(v))
    full = set(greedy(rs, v))
    out = []
    for m in (M // 4, M // 2):
        sub = [r for r in rs if int(r["j"]) < m]
        s = greedy(sub, v)
        out.append((m, len(above(sub, v)), len(s), len(set(s) & full)))
    return tuple(out)


# =========================================================================== журнал AWS (своя арифметика)
@functools.lru_cache(None)
def run_ids():
    """прогон L1 каждой версии - единственный run_start с задачами «l1-v3x-m*»"""
    out = {}
    for v, d in VERS.items():
        ids = {r["run_id"] for r in ledger_all() if r.get("ev") == "run_start"
               and any(str(j).startswith(d["job"]) for j in r.get("jobs", []))}
        assert len(ids) == 1, (v, ids)
        out[v] = ids.pop()
    return out


@functools.lru_cache(None)
def ledger_all():
    """записи журнала; испорченная строка - метка «_damaged»: допустима только после конца прогона v3.6 (журнал пишется дальше)"""
    out = []
    for n, line in enumerate(open(LEDGER, encoding="utf-8"), 1):
        if not line.strip():
            continue
        try:
            out.append(json.loads(line))
        except json.JSONDecodeError:
            out.append({"ev": "_damaged", "line": n})
    return tuple(out)


@functools.lru_cache(None)
def ledger_prefix():
    """журнал до записи run_end прогона v3.6 включительно - «к концу прогона»; испорченных строк в нём нет"""
    recs = ledger_all()
    rid = [r for r in recs if r.get("ev") == "run_start" and any(str(j).startswith("l1-v36-m") for j in r.get("jobs", []))]
    assert len(rid) == 1
    k = max(i for i, r in enumerate(recs) if r.get("ev") == "run_end" and r.get("run_id") == rid[0]["run_id"])
    pre = recs[:k + 1]
    assert not [r for r in pre if r.get("ev") == "_damaged"]
    return pre


@functools.lru_cache(None)
def machines():
    """стоимость каждой машины префикса: (спот + диск + IPv4) × max(60 с, конец − запуск) + передача; конец - поздняя запись
    end/end_fix (t_end, у end без него - ts); запись сверки «not-found» раньше срока машину не закрывает"""
    launches, ends = {}, {}
    for r in ledger_prefix():
        iid = r.get("iid")
        if not iid:
            continue
        if r.get("ev") == "launch":
            launches.setdefault(iid, []).append(r)
        elif r.get("ev") in ("end", "end_fix"):
            t = r.get("t_end", r.get("ts") if r.get("ev") == "end" else None)
            if t is not None:
                ends.setdefault(iid, []).append((float(t), r))
    out = {}
    for iid, ls in launches.items():
        t0 = min(float(x.get("t_launch", x["ts"])) for x in ls)
        mx = lambda k: max(float(x.get(k) or 0.0) for x in ls)            # noqa: E731
        price = mx("spot_usd_h") or mx("max_usd_h")
        assert price > 0, iid                                     # у каждой машины префикса цена в записи launch есть
        allot = mx("allot_min")
        strong = [t for t, r in ends.get(iid, []) if not (r.get("outcome") == "reconciled" and r.get("state") == "not-found"
                                                          and t < t0 + allot * 60.0 - 1.0)]
        te = max(t for t, _ in ends[iid]) if strong else None
        usd = (price + mx("ebs_usd_h") + mx("ip_usd_h")) * max(60.0, te - t0) / 3600.0 + mx("xfer_usd") if strong else None
        out[iid] = dict(run_id=ls[0].get("run_id"), job=ls[0].get("job"), region=ls[0].get("region"), market=ls[0].get("market"),
                        itype=ls[0].get("itype"), spot=mx("spot_usd_h"), xfer=mx("xfer_usd"), t0=t0, t_end=te, usd=usd,
                        closed=bool(strong))
    return out


def run_machines(v):
    rid = run_ids()[v]
    return [m for m in machines().values() if m["run_id"] == rid]


def run_usd(v):
    return sum(m["usd"] for m in run_machines(v))


def run_date(v):
    ts = next(r["ts"] for r in ledger_all() if r.get("ev") == "run_start" and r.get("run_id") == run_ids()[v])
    return datetime.datetime.fromtimestamp(ts, datetime.timezone.utc).strftime("%d.%m.%Y")


# =========================================================================== величины раздела
@functools.lru_cache(None)
def facts(v):
    rs, f = rows(v), feas(v)
    res = results(v)
    occ, var = reject_counts(v)
    by_arch_n = Counter(r["arch"] for r in rs)
    by_arch_f = Counter(r["arch"] for r in f)
    sel = div_ranked(v)
    jrow = {int(r["j"]): r for r in rs}
    sel_arch = Counter(jrow[j]["arch"] for j in sel)
    b_el = max(f, key=lambda r: (float(r["eta_el"]), -int(r["j"])))
    b_sc = max(f, key=lambda r: (float(r["score"]), -int(r["j"])))
    fc = fea_cases(v)["cases"]
    fc_j = {c["key"].split(":")[0] for c in fc}
    conv = convergence(v)
    mc = res["merge_checks"]
    return dict(
        n=len(rs), n_conc=len({r["idx"] for r in rs}), f=len(f), elig=len(above(rs, v)),
        l0f=sum(is_true(r["l0_feasible"]) for r in rs),
        l0f_l1inf=sum(is_true(r["l0_feasible"]) and r["feasible"] != "1" for r in rs),
        l0inf_l1f=sum(not is_true(r["l0_feasible"]) and r["feasible"] == "1" for r in rs),
        parts=mc["files"], parts_exp=mc["shards_expected"], occ=occ, var=var,
        by_arch_n=by_arch_n, by_arch_f=by_arch_f, sel=sel, sel_arch=sel_arch, niches=len({jrow[j]["niche"] for j in sel}),
        b_el=b_el, b_sc=b_sc, fc_n=len(fc), fc_vars=len(fc_j), fc_j=fc_j, conv=conv,
        env=", ".join(f"{c} {fi(occ[c])}" for c in ENV_CODES if occ[c]),
        usd=run_usd(v))


def arch_list(cnt):
    return ", ".join(f"{a} {fi(k)}" for a, k in sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0])) if k)


def conv_cell(row):
    m, el, sel, ov = row
    return f"{ov} из {sel}" + (f" (выше порога только {el})" if sel < top_n() else "")


@functools.lru_cache(None)
def phrases():
    """фразы раздела с числами - каждая собрана из пересчитанных величин; утверждения без чисел проверены рядом (assert)"""
    a, b = facts("v36"), facts("v35")
    res = results("v36")
    T = top_n()
    rid = run_ids()
    P = [f"### Итог L1 v3.6 KV-3 (прогон {rid['v36']}, {run_date('v36')})"]
    # «всё - оценка уровня 1»: так помечен итог
    assert "оценка уровня 1" in top50("v36")["note"]
    P.append("Всё в разделе, кроме расхода, — оценка модели уровня 1 (одномерные модели ступеней, привязанные к формулам трека), а не "
             "измерение; расход — учёт по записям журнала AWS, а не модель.")
    # счёт: концепции и варианты оси «корпус», части и машины
    per_idx = Counter(r["idx"] for r in rows("v36"))
    assert set(per_idx.values()) <= {1, 2}
    for idx in (i for i, k in per_idx.items() if k == 2):
        assert len({r["case_arch"] for r in rows("v36") if r["idx"] == idx}) == 2
    calls = res["timing"]["calls"]
    per = {len(c["shards"]) for c in calls}
    assert len(per) == 1 and sorted(s for c in calls for s in c["shards"]) == list(range(a["parts_exp"]))
    n_part_m = len([m for m in run_machines("v36") if m["job"].startswith(VERS["v36"]["job"])])
    assert n_part_m == len(calls)
    P.append(f"**Счёт.** {fi(a['n'])} вариантов отбора уровня 0 v3e — {fi(a['n_conc'])} концепций (у "
             f"{fi(sum(k == 2 for k in per_idx.values()))} концепций по два варианта оси «корпус»). Частей {a['parts']} из "
             f"{a['parts_exp']}, по {per.pop()} на каждой из {n_part_m} машин;")
    # допустимые
    thr = top50("v36")["rule"]["score_min"]
    assert a["f"] == a["elig"] and a["l0inf_l1f"] == 0
    P.append(f"Все правила v3.6 прошли {fi(a['f'])} вариантов из {fi(a['n'])} — {pct(a['f'], a['n'])} %; все {fi(a['f'])} и выше "
             f"порога отбора (взвешенная оценка не ниже {fd(thr, 1)}), то есть `feasible` = `eligible`.")
    P.append(f"Допустимы на уровне 0, но не на уровне 1 — {fi(a['l0f_l1inf'])} из {fi(a['l0f'])} допустимых на уровне 0; обратного "
             "перехода нет ни у одного варианта.")
    assert {r["rotors"] for r in feas("v36")} == {"2"}
    P.append(f"У всех {fi(a['f'])} допустимых два вала.")
    # причины отказа: пять кодов, срабатывания и варианты, пределы правил
    assert sum(a["occ"].values()) > a["n"] - a["f"]
    t5 = top5("v36")
    assert [c for c, _ in t5] == ["soft_G", "tM2h", "tRh", "yield_c", "creep_bl"]
    for c, k in t5:
        P.append(f"| `{c}` | {fi(k)} | {fi(a['var'][c])} | ")
    G0 = res["target"]["G0"]
    lims = {m.group(1) for r in rows("v36") for m in [re.search(r"\bsoft_G: [0-9.eE+-]+ при пределе ([0-9.]+)", r["reject_detail"] or "")]
            if m}
    assert len(lims) == 1
    lim = float(lims.pop())
    alpha = lim / G0 - 1.0
    m = re.search(r'_rule\("soft_G".*?"мягкий допуск: расход до \+(\d+) % \(решение владельца (\d\d\.\d\d\.\d{4})\)"',
                  src("funnel", "funnel_space.py"), re.S)
    assert m and int(m.group(1)) == round(100 * alpha) and abs(G0 * (1 + int(m.group(1)) / 100) - lim) < 1e-3
    P.append(f"| `soft_G` | {fi(a['occ']['soft_G'])} | {fi(a['var']['soft_G'])} | расход двигателя больше исходного "
             f"({fd(G0, 2)} кг/с) более чем на {round(100 * alpha)} %, предел {fd(lim, 3)} кг/с — мягкий допуск, решение владельца "
             f"{m.group(2)} |")
    rl = res["rules_l1"]
    fl1 = src("funnel", "funnel_l1.py")
    assert "число Маха за сопловым аппаратом у втулки" in fl1 and "реактивность у втулки" in fl1
    P.append(f"число Маха за сопловым аппаратом осевой турбины газогенератора у втулки больше {fd(rl['HUB_M2_MAX'], 1)} (свободный вихрь)")
    P.append(f"реактивность ступени осевой турбины газогенератора у втулки меньше {rl['R_HUB_MIN']:g} (свободный вихрь)")
    # yield_c: правило проходит при yr_L1 <= 1/k_hub - отказ, когда больше; k_hub - из калибровки 3D
    yc = re.search(r"текучесть ступицы колеса компрессора: yr_L1 = \(σ_мех \+ c_th·σ_th\)/σ0,2\(T1\) (<=|>=) 1/k_hub", src("funnel", "strength_l1_3d.py"))
    assert yc and json.load(open(os.path.join(HERE, "l1_calib_3d.json"), encoding="utf-8")).get("k_hub")
    P.append(f"| `yield_c` | {fi(a['occ']['yield_c'])} | {fi(a['var']['yield_c'])} | текучесть ступицы колеса компрессора: (σ_мех + c_th·σ_th)/σ0,2(T1) "
             f"{dict([('<=', 'больше'), ('>=', 'меньше')])[yc.group(1)]} 1/k_hub (k_hub — калибровка по 3D, `l1_calib_3d.json`) |")
    # creep_bl: отказ - корень лопатки против длительной прочности; турбина ГГ у всех отказавших - одного типа (столбец turb CSV)
    assert 'R.append(_rule("creep_bl", sig <= s_al' in fl1 and "корень лопатки турбины против длительной прочности" in fl1
    tb = {r["turb"] for r in rows("v36") if "creep_bl" in codes(r)}
    assert len(tb) == 1
    P.append(f"| `creep_bl` | {fi(a['occ']['creep_bl'])} | {fi(a['var']['creep_bl'])} | напряжение в корне лопатки "
             f"{dict([('О', 'осевой'), ('Р', 'радиальной')])[tb.pop()]} турбины газогенератора больше допустимого по длительной прочности "
             f"за {fi(res['strength_facts']['RUPTURE_H'])} ч (худшая ступень) |")
    # архетипы: таблица целиком, по убыванию допустимых, затем вариантов
    assert a["by_arch_n"]["простой ротор"] == 0 and results("v36")["summary"]["by_arch"]["простой ротор"]["n"] == 0
    P.append("Простого ротора во входе нет.")
    order = sorted(a["by_arch_n"], key=lambda k: (-a["by_arch_f"][k], -a["by_arch_n"][k], k))
    tab = [f"| архетип | вариантов | допустимых | в отборе {T} |", "|---|---:|---:|---:|"]
    tab += [f"| {k} | {fi(a['by_arch_n'][k])} | {fi(a['by_arch_f'][k])} | {fi(a['sel_arch'][k])} |" for k in order]
    P.append(" ".join(tab))
    assert a["sel_arch"]["RDC"] == 0 and a["by_arch_f"]["RDC"] > 0
    P.append(f"Отбор {T} разных — {len(a['sel_arch'])} архетипа и {a['niches']} ниши; из {fi(a['by_arch_f']['RDC'])} допустимых RDC в "
             "него не попал ни один.")
    # лучшие
    e, s = a["b_el"], a["b_sc"]
    assert e["div_rank"] and s["div_rank"]
    P.append(f"Наибольший КПД на клеммах среди {fi(a['f'])} допустимых — {fd(e['eta_el'], 2)} % (на валу {fd(e['eta_th_shaft'], 2)} %): "
             f"вариант j {e['j']}, концепция idx {e['idx']}, {e['arch']}, итоговая оценка {fd(e['score'], 4)}, место "
             f"{int(float(e['div_rank']))} в отборе {T}.")
    P.append(f"Наибольшая итоговая оценка — {fd(s['score'], 4)}: вариант j {s['j']}, концепция idx {s['idx']}, {s['arch']}, КПД на "
             f"клеммах {fd(s['eta_el'], 2)} % (на валу {fd(s['eta_th_shaft'], 2)} %), место {int(float(s['div_rank']))}.")
    of = sorted(float(r["eta_th_shaft"]) for r in feas("v36") if r["arch"] == s["arch"])
    assert len(of) % 2 == 1 and abs(statistics.median(of) - float(s["eta_th_shaft"])) > 0.5
    P.append(f"Поле `eta_th` безмасляного в `summary.by_arch` ({fd(statistics.median(of), 3)}) — медиана КПД на валу его {fi(len(of))} "
             "допустимых, а не КПД лучшего варианта.")
    ge = re.search(r"def eta_el_pct.*?\n    return eta_th \* 100 \* (0\.\d+) \* (0\.\d+)\n", src("funnel", "funnel_space.py"), re.S)
    k1, k2 = float(ge.group(1)), float(ge.group(2))
    assert res["target"]["variant"] == "генератор" and not res["target"].get("eta_gen")
    # оба столбца округлены до 3 знаков: расхождение не больше 0,0005 + 0,0005·k1·k2 < 0,001
    assert all(abs(float(r["eta_el"]) - float(r["eta_th_shaft"]) * k1 * k2) < 1e-3 for r in feas("v36"))
    P.append(f"КПД на клеммах — КПД на валу × {fd(k1, 3)} × {fd(k2, 3)} (`funnel_space.eta_el_pct`, генератор с редуктором); у "
             f"допустимых он от {fd(min(float(r['eta_el']) for r in feas('v36')), 2)} до "
             f"{fd(max(float(r['eta_el']) for r in feas('v36')), 2)} %.")
    # сходимость отбора
    (m4, el4, s4, ov4), (m2, el2, s2, ov2) = a["conv"]
    assert s4 == s2 == T
    P.append(f"**Сходимость отбора** (`convergence.rows`). Отбор {T} тем же правилом")
    P.append(f"не больше {top50('v36')['rule']['niche_max']} на нишу) повторён на первых M/4 = {fi(m4)} и M/2 = {fi(m2)} вариантах")
    P.append(f"С отбором на всех {fi(a['n'])} совпали {ov4} из {T} и {ov2} из {T} (выше порога на этих частях — {el4} и {el2} "
             f"вариантов): отбор по числу вариантов не сошёлся, вторая половина счёта заменила {T - ov2} из {T}.")
    # CalculiX
    fc = fea_cases("v36")
    kinds = Counter(c["key"].split(":")[1].rstrip("0123456789") for c in fc["cases"])
    mats = Counter(c["case"]["material"] for c in fc["cases"])
    assert set(kinds) == {"comp", "turb"} and set(mats) == {"ti64", "in713c"}
    assert a["fc_j"] == {f"j{r['j']}" for r in feas("v36")}                                   # все допустимые
    assert kinds["turb"] == sum(r["turb"] == "Р" for r in feas("v36"))                       # по диску на радиальную турбину
    _, rm = fea_done()                          # «CalculiX посчитан»: прогон, итог и повторное слияние - в ветке
    assert results("v36")["calculix"]["results"] is None and "--fea-results" in json.load(
        open(os.path.join(HERE, "jobs_l1_v36.json"), encoding="utf-8"))["merge"]["final"]
    P.append(f"**CalculiX.** `merge_l1 --fea-cases-out` записал {fi(a['fc_n'])} случаев `disk.py` по всем {fi(a['fc_vars'])} "
             f"допустимым (предел — {fc['top']} вариантов, поле "
             f"`top`): {fi(kinds['comp'])} диска колёс компрессора и {fi(kinds['turb'])} диска радиальных турбин; сплавы — ti64 у "
             f"{fi(mats['ti64'])}, in713c у {fi(mats['in713c'])}.")
    c6 = rm["counts"]
    sel6 = {int(r["j"]) for r in rows("v36") if r.get("div_rank")}
    gone6 = len(sel6 - {x["j"] for x in rm["selected_after"]})
    assert c6["feasible_before"] == a["f"] and len(sel6) == T and gone6 == c6["prior_top50_rejected"]
    P.append("В итоге слияния CalculiX нет (`calculix.results` пусто): правило ресурса диска применено повторным слиянием из CSV")
    P.append(f"допустимых {fi(a['f'])} → {fi(c6['feasible_after'])}, из отбора {T} выбыли {gone6}")
    rm = json.load(open(os.path.join(HERE, "l1_v35_fea_life_remerge.json"), encoding="utf-8"))
    gone = len(set(b["sel"]) - {x["j"] for x in rm["selected_after"]})
    assert gone == rm["counts"]["prior_top50_rejected"]
    P.append(f"у L1 v3.5 после CalculiX выбыли {gone} из {T} (`l1_v35_fea_life_remerge.json`)")
    # расход
    ms = run_machines("v36")
    one = lambda k: {m[k] for m in ms}                                                          # noqa: E731
    assert len(one("itype")) == len(one("market")) == len(one("region")) == len(one("spot")) == len(one("xfer")) == 1
    parts_m = [m for m in ms if m["job"].startswith(VERS["v36"]["job"])]
    other = [m for m in ms if m not in parts_m]
    assert [m["job"] for m in other] == ["l1-starts2x"]
    mins = [(m["t_end"] - m["t0"]) / 60.0 for m in parts_m]
    jl = {j["name"]: j["command"] for j in json.load(open(os.path.join(HERE, "jobs_l1_v36.json"), encoding="utf-8"))["jobs"]}
    st = {n: int(re.search(r"--starts (\d+)", c).group(1)) for n, c in jl.items()}
    top2 = int(re.search(r"--top (\d+)", jl["l1-starts2x"]).group(1))
    k_st = {st[n] for n in jl if n.startswith(VERS["v36"]["job"])}
    assert len(k_st) == 1 and st["l1-starts2x"] % next(iter(k_st)) == 0 and top2 < a["n"]          # часть вариантов, кратно стартам частей
    word = {2: "удвоенным", 3: "утроенным", 4: "учетверённым"}[st["l1-starts2x"] // k_st.pop()]
    P.append(f"{len(ms)} машин {one('itype').pop()} {one('market').pop()} в {one('region').pop()} по {fd(one('spot').pop(), 4)} долл./ч: "
             f"{len(parts_m)} машин частей и `l1-starts2x` (часть вариантов с {word} числом стартов — проверка оптимизатора).")
    P.append(f"Машины частей шли от {fd(min(mins), 1)} до {fd(max(mins), 1)} мин, `l1-starts2x` — "
             f"{fd((other[0]['t_end'] - other[0]['t0']) / 60.0, 1)} мин.")
    xf = sum(m["xfer"] for m in ms)
    P.append(f"Итого {fd(a['usd'], 2)} долл., из них передача {fd(xf, 2)} (по {fd(one('xfer').pop(), 2)} на машину).")
    allm = machines()
    assert all(m["closed"] for m in allm.values())                                             # незакрытых машин нет
    total = sum(m["usd"] for m in allm.values())
    ceiling = json.load(open(os.path.join(HERE, "funnel_budget.json"), encoding="utf-8"))["budget"]["ceiling"]
    P.append(f"Всего по журналу к концу прогона — {fd(total, 2)} из {ceiling:.0f} долл. потолка (`funnel_budget.json`); незакрытых "
             "машин нет.")
    # ошибка модели на паспортах: не измерена; родственная цепочка L04 - другой компрессор
    comp = Counter(r["comp"] for r in feas("v36"))
    assert all("Ц" in c for c in comp)
    l04 = src("validation", "l1_on_oem_passports.py")
    assert "ML.cc_stage(" in fl1 and "cc_stage" not in l04 and 'FS.eta_comp("О"' in l04
    assert all(x in fl1 and x in l04 for x in ("FS._core(", "ML.ax_turbine("))
    P.append(f"Ошибка модели `funnel_l1` на паспортах серийных машин не измерена: у всех {fi(a['f'])} допустимых есть центробежная "
             "ступень (" + ", ".join(f"{fi(k)} — «{c}»" for c, k in comp.most_common()) + "; КПД — `meanline_l1.cc_stage`)")
    # цепочка «L1» L04 - «как L0, турбины - meanline_l1.ax_turbine»; компрессор L0 - формула eta_comp('О') (таблица методов L04)
    md = src("validation", "l1_on_oem_passports.md")
    assert "| `L0` | формулы воронки: `eta_comp('О')`" in md and "| `L1` | как L0, турбины — `meanline_l1.ax_turbine`" in md
    P.append("считает компрессор серийных машин формулой уровня 0 для осевых ступеней — её ошибка на паспортах описана там и на "
             "варианты воронки не переносится.")
    # против v3.5
    for v in VERS:
        sha = hashlib.sha256(open(os.path.join(HERE, VERS[v]["l0"], SEL_FILE), "rb").read()).hexdigest()
        assert results(v)["input"]["sha256"] == sha, v
    assert glob.glob(os.path.join(REPO, ".agent", "held", "2026-12-10", "0002-*.patch"))
    assert re.search(r"^BLADE2_HARD = False\b", fl1, re.M)
    assert any("yield_bl2" in (r["soft"] or "") for r in rows("v36")) and not any("yield_bl2" in (r["reject"] or "") for r in rows("v36"))
    P.append(f"**Против L1 v3.5** (`aws/l1_v35/`, прогон `{rid['v35']}`). Вход и правила разные: у v3.5 — отбор уровня 0 v3d "
             "(`l0_aws_v3d/`), у v3.6 — v3e (`l0_aws_v3e/`); правила v3.6 — патч `0002` (диск сборного ротора, гибриды, ступени 2+; "
             "текучесть ступеней 2+ пока мягкий флаг, а не отказ) и габарит в отсеке пакета.")
    bv = lambda x: (x["b_el"], x["b_sc"])                                                       # noqa: E731
    t = ["| | L1 v3.5 | L1 v3.6 |", "|---|---:|---:|",
         f"| вариантов (концепций) | {fi(b['n'])} ({fi(b['n_conc'])}) | {fi(a['n'])} ({fi(a['n_conc'])}) |",
         f"| частей | {b['parts']} из {b['parts_exp']} | {a['parts']} из {a['parts_exp']} |",
         f"| допустимых | {fi(b['f'])} ({pct(b['f'], b['n'])} %) | {fi(a['f'])} ({pct(a['f'], a['n'])} %) |",
         f"| допустимы на уровне 0, не на уровне 1 | {fi(b['l0f_l1inf'])} | {fi(a['l0f_l1inf'])} |",
         "| пять частых причин отказа | " + " | ".join(", ".join(f"{c} {fi(k)}" for c, k in top5(v)) for v in ("v35", "v36")) + " |",
         f"| отказы по габариту | {b['env']} | {a['env']} |",
         f"| допустимых по архетипам | {arch_list(b['by_arch_f'])} | {arch_list(a['by_arch_f'])} |",
         f"| отбор {T} по архетипам | {arch_list(b['sel_arch'])} | {arch_list(a['sel_arch'])} |",
         f"| ниш в отборе | {b['niches']} | {a['niches']} |",
         "| наибольший КПД на клеммах (на валу), % | " + " | ".join(
             f"{fd(x[0]['eta_el'], 2)} ({fd(x[0]['eta_th_shaft'], 2)}), {x[0]['arch']}" for x in (bv(b), bv(a))) + " |",
         "| наибольшая итоговая оценка | " + " | ".join(f"{fd(x[1]['score'], 4)}, {x[1]['arch']}" for x in (bv(b), bv(a))) + " |",
         "| совпало с отбором на всех: M/4; M/2 | " + " | ".join("; ".join(conv_cell(r) for r in x["conv"]) for x in (b, a)) + " |",
         f"| случаев CalculiX (вариантов) | {fi(b['fc_n'])} ({fi(b['fc_vars'])}) | {fi(a['fc_n'])} ({fi(a['fc_vars'])}) |",
         f"| расход прогона, долл. | {fd(b['usd'], 2)} | {fd(a['usd'], 2)} |"]
    assert b["fc_vars"] == b["f"]
    P.append(" ".join(t))
    return tuple(P)


def section():
    text = open(README, encoding="utf-8").read()
    assert text.count(HEAD) == 1
    a = text.index(HEAD)
    m = re.search(r"^#{1,3} ", text[a + len(HEAD):], re.M)
    return text[a:a + len(HEAD) + m.start()]


# =========================================================================== тесты
def test_phrases_in_section():
    """каждая фраза с числами - в разделе (переносы строк - пробелы)"""
    s = norm(section())
    missing = [p for p in phrases() if p not in s]
    assert not missing, missing


NUM = re.compile(r"(?<![\w.,/\-])\d+(?:[ ,.]\d+)*(?![\w/\-])")


def test_no_unchecked_numbers():
    """сторож: каждое число раздела вне `кода` лежит внутри проверенной фразы; прогоны раздела - только два прогона L1"""
    s = norm(section())
    cov = []
    for p in phrases():
        i = s.find(p)
        while i >= 0:
            cov.append((i, i + len(p)))
            i = s.find(p, i + 1)
    code = [(m.start(), m.end()) for m in re.finditer(r"`[^`]*`", s)]
    free = [(m.start(), m.group()) for m in NUM.finditer(s) if not any(a <= m.start() < b for a, b in code)]
    bad = [t for i, t in free if not any(a <= i and i + len(t) <= b for a, b in cov)]
    assert not bad, bad
    assert set(re.findall(r"\d{8}T\d{6}Z-[0-9a-f]{4}", s)) == set(run_ids().values())


def test_code_paths_exist():
    """файлы в `кода` раздела и ссылка на L04 существуют (имена с M - те же, что у итога)"""
    s = section()
    toks = [t for t in re.findall(r"`([^`\s]+)`", s) if re.search(r"(\.(json|csv|py|md|jsonl)|/)$", t) and not t.startswith(".")]
    assert len(toks) >= 10
    bases = (HERE, VERS["v36"]["dir"], GTU, REPO)
    for t in toks:
        ok = any(os.path.exists(os.path.join(b, t)) for b in bases) or ("/" not in t and glob.glob(os.path.join(GTU, "**", t), recursive=True))
        assert ok, t
    m = re.search(r"\]\((\.\./validation/l1_on_oem_passports\.md)\)", s)
    assert m and os.path.exists(os.path.join(HERE, m.group(1)))
    fs = results("v36")["files"]
    assert set(fs) == {"csv", "top50", "top50_csv"} and fs["top50_csv"] == fs["top50"][:-len(".json")] + ".csv"
    assert f"`{fs['csv']}`" in s and f"`{fs['top50']}` (и `.csv`)" in s


def test_no_claim_against_oem():
    """раздел не сравнивает КПД вариантов с паспортом OEM и не переносит ошибку чужой цепочки"""
    s = section()
    assert "Taurus" not in s and "п. п." not in s and "+2,83" not in s
    assert "не измерена" in s and "не переносится" in s


def test_status_header_and_files_row():
    """заголовок части L1 v3.6 и абзац статуса: посчитано (прогон из журнала), CalculiX посчитан (прогон из журнала, повторное
    слияние); строка таблицы «Файлы»"""
    fid, _ = fea_done()
    text = open(README, encoding="utf-8").read()
    rid = run_ids()["v36"]
    h = [ln for ln in text.splitlines() if ln.startswith("## L1 v3.6 и уровень 0 v3e (")]
    assert len(h) == 1 and "L1 v3.6 посчитаны на AWS" in h[0] and "CalculiX L1 v3.6 посчитан" in h[0] and "следующий шаг" not in h[0]
    st = norm(text[text.index(h[0]):text.index(HEAD)])
    assert f"посчитан: прогон `{rid}`" in st and "следующий шаг" not in st.lower()
    assert ("CalculiX (`jobs_l1_v36_fea.json`, вход `aws/l1_v36/funnel_l1_fea_cases.json`) посчитан из той же ветки: прогон "
            f"`{fid}`, повторное слияние — `l1_v36_fea_life_remerge.json`") in st
    row = [ln for ln in text.splitlines() if ln.startswith("| `aws/l1_v36/`, `test_l1_v36_readme.py` |")]
    assert len(row) == 1 and f"прогон `{rid}`" in row[0]
    # текст генератора в файлах задач не тронут
    assert "НЕ ЗАПУСКАЛОСЬ" in json.load(open(os.path.join(HERE, "jobs_l0_v3e_kv3.json"), encoding="utf-8"))["_comment"]


def test_calculix_tripwire(tmp_path):
    """растяжка CalculiX L1 v3.6: настоящий прогон в ветке (fea_done); на копии журнала без него каждый след по отдельности находится -
    run_start задачи в копии журнала (SYNTHETIC), итог в каталоге раннера aws/l1_v36/fea_<run_id>/ и в aws/l1_v36_fea/ (FIXTURE),
    повторное слияние l1_v36_fea_life_remerge.json и под другим именем с итогом из aws/l1_v36*, заполненный calculix.results; пустой
    каталог aws/l1_v36_fea/ и повторное слияние v3.5 - не след"""
    fid, _ = fea_done()                                                                      # настоящий прогон - в ветке
    here = tmp_path / "funnel_FIXTURE"
    (here / "aws" / "l1_v36_fea").mkdir(parents=True)                                        # пустой каталог - не итог
    (here / FEA_JOBS).write_bytes(open(os.path.join(HERE, FEA_JOBS), "rb").read())
    (here / "l1_v35_fea_life_remerge.json").write_bytes(open(os.path.join(HERE, "l1_v35_fea_life_remerge.json"), "rb").read())
    raw = b"".join(ln for ln in open(LEDGER, "rb") if fid.encode() not in ln)              # копия журнала без прогона CalculiX
    led = tmp_path / "ledger_FIXTURE.jsonl"
    led.write_bytes(raw)
    res0 = results("v36")
    ev = lambda r=res0: fea_evidence(str(led), str(here), r)                                  # noqa: E731
    assert ev() == []
    name = json.load(open(here / FEA_JOBS, encoding="utf-8"))["jobs"][0]["name"]
    start = dict(ev="run_start", run_id="20261220T000000Z-SYNTHETIC", jobs=[name], ts=1797724800.0)
    led.write_bytes(raw + (json.dumps(start) + "\n").encode())
    n_line = raw.count(b"\n") + 1
    assert ev() == [f"ledger_FIXTURE.jsonl:{n_line} run_start {start['run_id']}"]
    led.write_bytes(raw + (json.dumps(dict(ev="budget", run_id="SYNTHETIC", job=name)) + "\n").encode())    # событие задачи без run_start
    assert len(ev()) == 1
    led.write_bytes(raw)
    for sub in (os.path.join("l1_v36", "fea_20261220T000000Z-SYNTHETIC"), "l1_v36_fea"):
        f = here / "aws" / sub / "funnel_l1_fea_results.json"
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(json.dumps(dict(method="FIXTURE", n=0, results=[])), encoding="utf-8")
        assert ev() == [os.path.join("aws", sub, "funnel_l1_fea_results.json")]
        f.unlink()
    for fn, src_res in (("l1_v36_fea_life_remerge.json", "aws/l1_v36/fea_SYNTHETIC/funnel_l1_fea_results.json"),
                        ("other_remerge.json", "aws/l1_v36_fea/funnel_l1_fea_results.json")):
        f = here / fn
        f.write_text(json.dumps(dict(title="FIXTURE", inputs=dict(fea_results=src_res))), encoding="utf-8")
        assert ev() == [fn]
        f.unlink()
    assert ev(dict(res0, calculix=dict(res0["calculix"], results=dict(n=1)))) == ["calculix.results итога слияния L1 v3.6"]
    assert ev() == []


def test_own_greedy_reproduces_selection():
    """свой жадный отбор на всех вариантах = div_rank CSV и порядок отбора top50 JSON - в обоих прогонах"""
    for v in VERS:
        own = greedy(rows(v), v)
        assert own == div_ranked(v) == [x["j"] for x in top50(v)["selected"]], v


def test_json_fields_agree_with_csv():
    """поля итога слияния, отбора и случаев CalculiX = пересчёт из CSV (вторая дорога к тем же числам)"""
    for v in VERS:
        x, res = facts(v), results(v)
        sm = res["summary"]
        assert (sm["n"], sm["feasible"], sm["eligible"], sm["l0_feasible_l1_infeasible"], sm["l0_infeasible_l1_feasible"]) == \
            (x["n"], x["f"], x["elig"], x["l0f_l1inf"], x["l0inf_l1f"]) == (res["M"], x["f"], x["f"], x["l0f_l1inf"], 0)
        assert dict(x["occ"]) == sm["reject_reasons"]
        assert {k: d["n"] for k, d in sm["by_arch"].items() if d["n"]} == dict(x["by_arch_n"])
        assert {k: d["feasible"] for k, d in sm["by_arch"].items() if d["feasible"]} == dict(x["by_arch_f"])
        best = max((d for d in sm["by_arch"].values() if d.get("best_score") is not None), key=lambda d: d["best_score"])
        assert (best["best_j"], best["best_idx"], best["best_score"]) == (int(x["b_sc"]["j"]), int(x["b_sc"]["idx"]), float(x["b_sc"]["score"]))
        sel = res["selection"]
        assert sel["archetypes"] == dict(x["sel_arch"]) and sel["niches"] == x["niches"] and sel["n"] == top_n()
        rows_c = res["convergence"]["rows"]
        assert [(r["M"], r["eligible"], r["selected"], r["overlap_with_full"]) for r in rows_c[:2]] == list(x["conv"])
        assert rows_c[2]["M"] == x["n"] and rows_c[2]["overlap_with_full"] == top_n()
        mc = res["merge_checks"]
        assert mc["n_rows"] == x["n"] and mc["duplicates"] == 0 and mc["indices_ok"]
        assert not any(mc[k] for k in ("missing", "duplicate_same", "duplicate_conflict", "meta_mismatch", "index_errors", "unreadable"))
        fc = fea_cases(v)
        assert fc["M"] == x["n"] and fc["code_sha"] == res["code_sha"] and fc["top"] == 300
    assert results("v36")["summary"]["n_concepts"] == facts("v36")["n_conc"]
    oil = results("v36")["summary"]["by_arch"]["безмасляный"]
    of = sorted(float(r["eta_th_shaft"]) for r in feas("v36") if r["arch"] == "безмасляный")
    assert oil["eta_th"] == of[len(of) // 2]                                               # поле - медиана, не лучший вариант


def test_ledger_run_links_and_totals():
    """прогоны из журнала: части итога посчитаны на машинах своего прогона; расход - своей арифметикой и через бюджет на старте"""
    for v in VERS:
        ms = [m for m in run_machines(v) if m["job"].startswith(VERS[v]["job"])]
        calls = results(v)["timing"]["calls"]
        assert len(ms) == len(calls)
        for c in calls:
            t = datetime.datetime.fromisoformat(c["started"]).timestamp()
            assert any(m["t0"] <= t <= m["t_end"] for m in ms), c["started"]
        rid = run_ids()[v]
        st = [r for r in ledger_prefix() if r.get("ev") == "run_end" and r.get("run_id") == rid]
        assert st and all(x["status"] == "ok" for x in st[-1]["results"].values())
    # бюджет раннера на старте прогона v3.6 (в работе ничего нет: committed 0) = своя сумма машин, закрытых до него; плюс прогон = итог
    rid = run_ids()["v36"]
    bud = next(r for r in ledger_prefix() if r.get("ev") == "budget" and r.get("run_id") == rid)
    assert bud["committed"] == 0
    before = sum(m["usd"] for m in machines().values() if m["t0"] < bud["ts"] and m["run_id"] != rid)
    assert abs(bud["spent"] - before) < 0.01, (bud["spent"], before)
    total = sum(m["usd"] for m in machines().values())
    assert abs(bud["spent"] + run_usd("v36") - total) < 0.01
    assert run_ids()["v36"].startswith("".join(reversed(run_date("v36").split(".")))[:8])
