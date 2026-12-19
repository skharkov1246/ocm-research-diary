"""Высота лопаток и ошибка уровня 1 на паспортах (19.12.2026, трек gas-turbine, issue #59): сколько ошибки одномерной модели
осевой турбины уровня 1 (meanline_l1.ax_turbine, Kacker & Okapuu, привязка AX_SHIFT на опорной ступени с лопатками 33-43 мм)
объясняет высота лопаток, и что поправка на высоту делает с разностью «KV-3 минус Taurus 60 GS той же моделью» и с ранжированием
кандидатов уровня 1. Всё, кроме паспортных чисел, - оценка.

Вход (только чтение):
  * l1_on_oem_passports.json (L04) - записи 12 паспортных машин: цепочки L1 (eta_p) и L1raw (eta_p_model), ошибка КПД на стыке
    пакета d_eta_pp = модель минус паспорт, геометрия турбин уровня 1 aux.l1_gg / aux.l1_pt (H_last, Dm, ψ, M2_max, AR_R_min),
    выборки summary.<цепочка>.independent / all_simple, вердикт verdict.claim (разность KV-3 минус Taurus 60 GS);
  * market/gg_fixed_geometry.json → fixed_state.stages (GG1, PT1, PT2: Dm_mm, H3_mm, work_kJ_kg) - замороженная проточная
    часть KV-3 GG1 (её же считают числа claim.gg1 'calibrated' и 'raw'); market/gg_match_margin.json → winner.models.raw.stages
    (H3_mm записи gg_match 'raw');
  * funnel/aws/l1_v35/funnel_l1_KV-3_m3644.csv - слияние уровня 1 v3.5 для KV-3 (допустимые варианты), funnel/
    l1_v35_fea_life_remerge.json - отказы по ресурсу диска CalculiX (последнее слияние). Высоты лопаток в CSV нет: точка каждого
    допустимого варианта пересчитывается funnel_l1.solve_l1 (без оптимизации; КПД на клеммах сверяется с CSV).

Метод (подробно - поле method итога):
  1. Таблица: паспортные записи, у которых и L1, и L1raw решены (status ok). Признак высоты f - по последней ступени каждой
     осевой турбины (H_last из aux), объединение турбин - среднее по удельной работе n·ψ·U² (U = π·Dm·n/60; основное), только
     турбина ГГ или только последняя ступень двигателя (чувствительность). f ∈ {H, мм; ln H; H/Dm}.
  2. МНК d_eta_pp ~ a + b·f и нулевая модель (константа); перекрёстная проверка с выбрасыванием одной точки (LOO), ско LOO
     модели против нулевой; 95 % интервал наклона по t (n − 2 степеней) и по бутстрепу пар (seed, B - в итоге); выборки: все
     точки, без точки с наибольшей |ошибкой|, independent L04 и она без такой точки; вторая запись ошибки - с поправкой на
     устройство ядра (structure_vs_gtu_cycle.<цепочка>.d_vs_core_pp).
  3. Поправка поддержана, только если на основном признаке (среднее по работе) и у обеих выборок «все точки» и «без точки с
     наибольшей ошибкой»: ско LOO модели меньше нулевой, оба интервала наклона не содержат нуля, знак наклона один. Иначе -
     «поправка не поддержана», числа L04 не меняются; что сделал бы наклон по точечной оценке и по краям интервала - справочно.
     Знак наклона - точечная оценка: подбор без машин класса охлаждения K, без каждой одной точки и без каждой пары точек
     (sign_check); край интервала бутстрепа у нуля - при десяти зёрнах (boot_seed_check). Наклон и LOO мерят только разброс ошибки
     между машинами; средний оптимизм проверяется значением прямой у высоты нулевой надбавки модели (anchor_check): высоты
     последней ступени, при которой цепочка на Taurus 60 GS даёт КПД турбины, равный КПД опорной ступени привязки (оценка).
  4. Физическая проверка: цепочка L1 / L1raw L04 на Taurus 60 GS с расходом через модель турбины ×k (высота лопаток ≈ ×k при тех же
     Dm, U, n, ψ, φ; T41 и плотность пересчитываются; класс охлаждения - как в основном решении), числа лопаток по Цвейфелю при
     H/b 1,3 (как цепочка) или прежние (удлинение падает); высоты-цели (ГГ KV-3, средняя по работе KV-3, опорная ступень) - k
     подбирается под высоту; высота нулевой надбавки - скан k и интерполяция. Собственный наклон модели по высоте сравнивается
     с подобранным.
  5. Применение: разность KV-3 минус Taurus 60 GS той же моделью (verdict.claim L04) и ранжирование допустимых вариантов
     уровня 1 KV-3 по КПД на клеммах (50 лучших: сколько сдвинулись больше чем на 5 мест, сколько выбыли, у скольких место хуже).

Запуск из корня репозитория (около двух минут: 207 точек solve_l1 и цепочки L04 на Taurus 60 GS; AWS не вызывается):
  python3 routes/gtu/validation/l1_height_correction.py          # -> l1_height_correction.json и .md рядом
  python3 routes/gtu/validation/l1_height_correction.py --md-only # только md из готового JSON
"""
import argparse
import csv
import datetime
import hashlib
import json
import math
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
FUN = os.path.join(GTU, "funnel")
REPO = os.path.dirname(os.path.dirname(GTU))

PASS_JSON = os.path.join(HERE, "l1_on_oem_passports.json")
KV3_GEOM = os.path.join(GTU, "market", "gg_fixed_geometry.json")
KV3_MATCH = os.path.join(GTU, "market", "gg_match_margin.json")
L1_CSV = os.path.join(FUN, "aws", "l1_v35", "funnel_l1_KV-3_m3644.csv")
L1_REMERGE = os.path.join(FUN, "l1_v35_fea_life_remerge.json")
OUT = os.path.join(HERE, "l1_height_correction.json")
MD = os.path.join(HERE, "l1_height_correction.md")

CHAINS = ("L1", "L1raw")
CLAIM_CHAIN = {"calibrated": "L1", "raw": "L1raw", "gg_match_raw": "L1raw"}
FEATS = ("H_mm", "lnH", "H_Dm")
FEAT_UNIT = {"H_mm": "п. п. на мм", "lnH": "п. п. на единицу ln H", "H_Dm": "п. п. на единицу H/Dm"}
DEFS = ("work", "gg", "exit")
PRIMARY_DEF = "work"
SAMPLES = ("all", "no_max_abs", "independent", "independent_no_max_abs")
DECISION_SAMPLES = ("all", "no_max_abs")
YVARS = ("d_eta", "d_eta_struct")
CI = 0.95
BOOT_B = 4000
BOOT_SEED = 20261219
BOOT_SEEDS_CHECK = tuple(BOOT_SEED + k for k in range(10))   # основное зерно и девять соседних: край интервала бутстрепа у нуля
ANCHOR_FEATS = ("H_mm", "lnH")             # признаки проверки среднего у высоты нулевой надбавки (H/Dm там - от Dm Taurus 60 GS)
TOP_N = 50
RANK_SHIFT = 5
SCALES = (0.3, 0.5, 0.7, 1.0, 1.3)          # высота лопаток Taurus 60 GS ×k (физическая проверка); k высот-целей - подбором
ZC_SCALES = tuple(round(0.40 + 0.025 * i, 3) for i in range(9))   # скан высоты нулевой надбавки: k 0,40…0,60 через 0,025
H_TOL_MM = 0.005                            # точность подбора k под высоту-цель последней ступени, мм
KV3_SEED, KV3_N = 20261114, 200000          # выборка уровня 0 KV-3 (concept: idx, n, seed - как в top50 L1 v3.5)


def _sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def _rel(p):
    return os.path.relpath(os.path.realpath(p), REPO)


def load(p):
    return json.load(open(p, encoding="utf-8"))


# =========================================================================== признак высоты
def fval(f, H_m, Dm):
    """значение признака одной турбины по высоте последней ступени H_m (м) и среднему диаметру Dm (м)"""
    if f == "H_mm":
        return H_m * 1e3
    if f == "lnH":
        return math.log(H_m * 1e3)
    if f == "H_Dm":
        return H_m / Dm
    raise ValueError(f)


def combine(turbs, f, how):
    """признак двигателя по турбинам [dict(kind, H_m, Dm, w)] (только осевые): 'work' - среднее по удельной работе,
    'gg' - турбина ГГ (одновальная - единственная), 'exit' - последняя турбина по ходу газа. None - нет осевой турбины нужного вида"""
    if how == "work":
        W = sum(t["w"] for t in turbs)
        return sum(t["w"] * fval(f, t["H_m"], t["Dm"]) for t in turbs) / W if turbs and W > 0 else None
    if how == "gg":
        t = [x for x in turbs if x["kind"] == "gg"]
        return fval(f, t[0]["H_m"], t[0]["Dm"]) if t else None
    if how == "exit":
        t = [x for x in turbs if x["kind"] == "pt"] or [x for x in turbs if x["kind"] == "gg"]
        return fval(f, t[-1]["H_m"], t[-1]["Dm"]) if t else None
    raise ValueError(how)


def features(turbs):
    return {how: {f: combine(turbs, f, how) for f in FEATS} for how in DEFS}


def passport_turbines(pp, ch):
    """осевые турбины уровня 1 паспортной точки из aux цепочки: ГГ (одновальная - вся турбина) и СТ; удельная работа n·ψ·U²"""
    a = ch["aux"]
    out = []
    for kind, key, ri, ns in (("gg", "l1_gg", 0, pp["n_gg"]), ("pt", "l1_pt", 1, pp["n_pt"])):
        t = a.get(key)
        if not t:
            continue
        U = math.pi * t["Dm"] * pp["rpm"][ri] / 60.0
        out.append(dict(kind=kind, H_m=t["H_last"], Dm=t["Dm"], w=ns * t["psi"] * U * U, psi=t["psi"], n_st=ns,
                        M2_max=t["M2_max"], AR_R_min=t["AR_R_min"]))
    return out


def model_of(pp):
    """семейство машины: «SGT-100» из «SGT-100 (5.7 MW)»"""
    return str(pp["model"]).split(" (")[0]


def name_of(pp):
    """короткое имя машины (как L04 _name): «SGT-100 MD 5,7»"""
    v = str(pp["variant"]).replace(" MW", "").replace(".", ",")
    return f"{model_of(pp)} {v}"


# =========================================================================== таблица
def table(pj):
    """строки: паспортные записи со status ok у L1 и L1raw; исключённые - с причиной из итога L04"""
    rows, excluded = [], []
    for r in pj["records"]:
        pp = r["passport"]
        st = {c: (r["chains"].get(c) or {}).get("status") for c in CHAINS}
        if not all(s == "ok" for s in st.values()):
            why, status, reason = [], {}, {}
            for c in CHAINS:
                ch = r["chains"].get(c) or {}
                e = ch if "status" in ch else (ch.get("eps_kv3") or {})     # рекуперативная запись: блоки eps_kv3 / sweep / eps_for_*
                status[c], reason[c] = e.get("status"), e.get("reason", "")
                why.append(f"{c}: {'' if 'status' in ch else 'рекуперативная, при ε KV-3 '}{status[c]} ({reason[c]})")
            excluded.append(dict(id=pp["id"], name=name_of(pp), model=model_of(pp), recup=bool(pp.get("recup")), why="; ".join(why),
                                 status=status, reason=reason))
            continue
        row = dict(id=pp["id"], name=name_of(pp), model=model_of(pp), shafts=pp["shafts"], n_gg=pp["n_gg"], n_pt=pp["n_pt"],
                   rpm=pp["rpm"], generator=bool(pp["generator"]), eta_gen_src=pp["eta_gen_src"])
        for c in CHAINS:
            ch = r["chains"][c]
            tb = passport_turbines(pp, ch)
            sv = (r.get("structure_vs_gtu_cycle") or {}).get(c) or {}
            row[c] = dict(d_eta_pp=ch["d_eta_pp"], d_vs_core_pp=sv.get("d_vs_core_pp"), cool=ch["cool"], T41_C=ch["T41_C"],
                          eta_gg=ch["aux"]["eta_gg"], eta_pt=ch["aux"]["eta_pt"], turbines=tb, feat=features(tb),
                          psi_gg=tb[0]["psi"], M2_max=max(t["M2_max"] for t in tb), AR_R_min=min(t["AR_R_min"] for t in tb))
        rows.append(row)
    return rows, excluded


def y_of(row, chain, yvar):
    d = row[chain]
    if yvar == "d_eta":
        return d["d_eta_pp"]
    if yvar == "d_eta_struct":
        return d["d_eta_pp"] + (d["d_vs_core_pp"] or 0.0)
    raise ValueError(yvar)


def sample_ids(rows, chain, yvar, pj):
    """ids выборок: all - все строки; no_max_abs - без точки с наибольшей |ошибкой| этой цепочки и записи; independent - пересечение
    со списком independent L04 (без Taurus 60 GS и MD); independent_no_max_abs - она без своей точки с наибольшей |ошибкой|"""
    ids = [r["id"] for r in rows]
    by = {r["id"]: y_of(r, chain, yvar) for r in rows}

    def drop_max(s):
        k = max(s, key=lambda i: abs(by[i]))
        return [i for i in s if i != k], k
    ind = [i for i in ids if i in set(pj["summary"][chain]["independent"]["ids"])]
    a, da = drop_max(ids)
    b, db = drop_max(ind)
    return dict(all=(ids, None), no_max_abs=(a, da), independent=(ind, None), independent_no_max_abs=(b, db))


# =========================================================================== подбор
def ols(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxx = sum((a - mx) ** 2 for a in x)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    b = sxy / sxx
    a = my - b * mx
    sse = sum((yy - a - b * xx) ** 2 for xx, yy in zip(x, y))
    syy = sum((yy - my) ** 2 for yy in y)
    s = math.sqrt(sse / (n - 2)) if n > 2 else float("nan")
    return dict(a=a, b=b, n=n, x_mean=mx, y_mean=my, sxx=sxx, sse=sse, s=s, se_b=s / math.sqrt(sxx), r2=1 - sse / syy if syy else 0.0)


def t975(df):
    from scipy.stats import t
    return float(t.ppf(0.5 + CI / 2, df))


def loo(x, y):
    """перекрёстная проверка с выбрасыванием одной точки: остатки модели a + b·f и нулевой модели (среднее остальных)"""
    em, en = [], []
    for i in range(len(x)):
        xs, ys = x[:i] + x[i + 1:], y[:i] + y[i + 1:]
        o = ols(xs, ys)
        em.append(y[i] - (o["a"] + o["b"] * x[i]))
        en.append(y[i] - sum(ys) / len(ys))

    def rms(e):
        return math.sqrt(sum(v * v for v in e) / len(e))
    return dict(rmse=rms(em), rmse_null=rms(en), resid=em, resid_null=en,
                n_worse=sum(1 for a, b in zip(em, en) if abs(a) > abs(b)))


def percentile(v, q):
    """перцентиль q (0…1) отсортированного списка с линейной интерполяцией (как numpy 'linear')"""
    pos = q * (len(v) - 1)
    k = int(math.floor(pos))
    if k + 1 >= len(v):
        return v[-1]
    return v[k] + (v[k + 1] - v[k]) * (pos - k)


def boot(x, y, B=BOOT_B, seed=BOOT_SEED):
    """бутстреп пар: B выборок с возвращением (random.Random(seed)); выборки с одним значением признака (Sxx = 0) пропускаются и
    считаются; интервал наклона - перцентили (1 − CI)/2 и (1 + CI)/2"""
    rng = random.Random(seed)
    n = len(x)
    bs, deg = [], 0
    for _ in range(B):
        idx = [rng.randrange(n) for _ in range(n)]
        xs, ys = [x[i] for i in idx], [y[i] for i in idx]
        mx = sum(xs) / n
        sxx = sum((a - mx) ** 2 for a in xs)
        if sxx <= 1e-12 * (1.0 + mx * mx):
            deg += 1
            continue
        my = sum(ys) / n
        bs.append(sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / sxx)
    bs.sort()
    return dict(lo=percentile(bs, (1 - CI) / 2), hi=percentile(bs, (1 + CI) / 2), median=percentile(bs, 0.5), n_used=len(bs),
                n_degenerate=deg, frac_positive=sum(1 for b in bs if b > 0) / len(bs))


def fit(x, y, ids):
    o = ols(x, y)
    tq = t975(o["n"] - 2)
    ci = [o["b"] - tq * o["se_b"], o["b"] + tq * o["se_b"]]
    lo = loo(x, y)
    bt = boot(x, y)
    return dict(n=o["n"], ids=ids, a=o["a"], b=o["b"], x_mean=o["x_mean"], y_mean=o["y_mean"], r2=o["r2"], s=o["s"],
                se_b=o["se_b"], t975=tq, ci_t=ci, ci_boot=[bt["lo"], bt["hi"]], boot_n_used=bt["n_used"],
                boot_n_degenerate=bt["n_degenerate"], boot_frac_positive=bt["frac_positive"],
                ci_t_excludes_0=bool(ci[0] > 0 or ci[1] < 0), ci_boot_excludes_0=bool(bt["lo"] > 0 or bt["hi"] < 0),
                loo_rmse=lo["rmse"], loo_rmse_null=lo["rmse_null"], loo_better=bool(lo["rmse"] < lo["rmse_null"]),
                loo_skill=1 - (lo["rmse"] / lo["rmse_null"]) ** 2, loo_n_worse=lo["n_worse"],
                loo_resid=dict(zip(ids, lo["resid"])), loo_resid_null=dict(zip(ids, lo["resid_null"])))


def all_fits(rows, pj):
    out = {}
    for c in CHAINS:
        out[c] = {}
        for yv in YVARS:
            out[c][yv] = {}
            sm = sample_ids(rows, c, yv, pj)
            by = {r["id"]: r for r in rows}
            for how in DEFS:
                out[c][yv][how] = {}
                for f in FEATS:
                    out[c][yv][how][f] = {}
                    for s in SAMPLES:
                        ids, dropped = sm[s]
                        x = [by[i][c]["feat"][how][f] for i in ids]
                        y = [y_of(by[i], c, yv) for i in ids]
                        r = fit(x, y, ids)
                        r["dropped"] = dropped
                        out[c][yv][how][f][s] = r
    return out


def decision(fits):
    """поправка поддержана (цепочка, признак) - только на основном признаке и записи d_eta, если у обеих выборок DECISION_SAMPLES
    ско LOO меньше нулевой, интервалы t и бутстрепа не содержат нуля и знак наклона один; выбор - наименьшее ско LOO (все точки)"""
    out = {}
    for c in CHAINS:
        per = {}
        for f in FEATS:
            fs = [fits[c]["d_eta"][PRIMARY_DEF][f][s] for s in DECISION_SAMPLES]
            ok = all(r["loo_better"] and r["ci_t_excludes_0"] and r["ci_boot_excludes_0"] for r in fs)
            same_sign = len({r["b"] > 0 for r in fs}) == 1
            per[f] = dict(supported=bool(ok and same_sign), loo_better=[r["loo_better"] for r in fs],
                          ci_t_excludes_0=[r["ci_t_excludes_0"] for r in fs], ci_boot_excludes_0=[r["ci_boot_excludes_0"] for r in fs],
                          same_sign=same_sign)
        sup = [f for f in FEATS if per[f]["supported"]]
        sel = min(sup, key=lambda f: fits[c]["d_eta"][PRIMARY_DEF][f]["all"]["loo_rmse"]) if sup else None
        out[c] = dict(per_feature=per, selected=sel, text="поправка не поддержана" if sel is None else f"поправка по {sel}")
    return out


def variant_counts(fits):
    """по всем вариантам (цепочка × запись ошибки × объединение турбин × признак × выборка): у скольких интервал не содержит нуля и
    ско LOO меньше нулевой - против выбора задним числом"""
    n = n_t = n_b = n_loo = n_all = n_pos = 0
    for c in CHAINS:
        for yv in YVARS:
            for how in DEFS:
                for f in FEATS:
                    for s in SAMPLES:
                        r = fits[c][yv][how][f][s]
                        n += 1
                        n_t += r["ci_t_excludes_0"]
                        n_b += r["ci_boot_excludes_0"]
                        n_loo += r["loo_better"]
                        n_all += r["ci_t_excludes_0"] and r["ci_boot_excludes_0"] and r["loo_better"]
                        n_pos += r["b"] > 0
    return dict(n=n, ci_t_excludes_0=n_t, ci_boot_excludes_0=n_b, loo_better=n_loo, all_three=n_all, slope_positive=n_pos)


def vkey(c, yv, how, f, s):
    return "|".join((c, yv, how, f, s))


def boot_seed_check(rows, fits, seeds=BOOT_SEEDS_CHECK):
    """край интервала бутстрепа у нуля зависит от зерна: флаг «интервал бутстрепа не содержит нуля» всех вариантов при каждом
    зерне seeds (основное - из подбора), счёт по зёрнам; основные варианты (work, d_eta, выборки решения), у которых флаг меняется"""
    by = {r["id"]: r for r in rows}
    flags = {}
    for c in CHAINS:
        for yv in YVARS:
            for how in DEFS:
                for f in FEATS:
                    for s in SAMPLES:
                        F = fits[c][yv][how][f][s]
                        x = [by[i][c]["feat"][how][f] for i in F["ids"]]
                        y = [y_of(by[i], c, yv) for i in F["ids"]]
                        fl = []
                        for sd in seeds:
                            if sd == BOOT_SEED:
                                fl.append(F["ci_boot_excludes_0"])
                                continue
                            bt = boot(x, y, seed=sd)
                            fl.append(bool(bt["lo"] > 0 or bt["hi"] < 0))
                        flags[vkey(c, yv, how, f, s)] = fl
    counts = [sum(1 for v in flags.values() if v[k]) for k in range(len(seeds))]
    prim = [vkey(c, "d_eta", PRIMARY_DEF, f, s) for c in CHAINS for f in FEATS for s in DECISION_SAMPLES]
    return dict(seeds=list(seeds), counts=counts, count_min=min(counts), count_max=max(counts), flags=flags,
                primary=prim, primary_unstable=[k for k in prim if len(set(flags[k])) > 1])


def sign_check(rows, fits):
    """знак наклона - точечная оценка: подбор без машин класса охлаждения K (охлаждаемые, по цепочке) и наклон без каждой одной
    точки (все точки; основной признак, запись d_eta)"""
    by = {r["id"]: r for r in rows}
    out = {}
    for c in CHAINS:
        kid = [r["id"] for r in rows if r[c]["cool"] == "K"]
        ids = [r["id"] for r in rows if r[c]["cool"] != "K"]
        out[c] = dict(class_K_ids=kid, class_K_names=[by[i]["name"] for i in kid], by_feat={})
        for f in FEATS:
            A = fits[c]["d_eta"][PRIMARY_DEF][f]["all"]
            nk = fit([by[i][c]["feat"][PRIMARY_DEF][f] for i in ids], [by[i][c]["d_eta_pp"] for i in ids], ids)
            jk = {}
            for i in A["ids"]:
                rest = [j for j in A["ids"] if j != i]
                jk[i] = ols([by[j][c]["feat"][PRIMARY_DEF][f] for j in rest], [by[j][c]["d_eta_pp"] for j in rest])["b"]
            # перебор всех пар точек: какие пары по тому же правилу «задают знак» (выбрано после взгляда на данные - справочно)
            def without(drop):
                rest = [q for q in A["ids"] if q not in drop]
                return tfit([by[q][c]["feat"][PRIMARY_DEF][f] for q in rest], [by[q][c]["d_eta_pp"] for q in rest])
            prs, n_pairs = [], 0
            for i1, i in enumerate(A["ids"]):
                for j in A["ids"][i1 + 1:]:
                    n_pairs += 1
                    F2 = without((i, j))
                    if sign_rule(F2, A["b"]):
                        prs.append(dict(ids=[i, j], names=[by[i]["name"], by[j]["name"]], n=F2["n"], b=F2["b"], ci_t=F2["ci_t"],
                                        class_K_pair=bool(i in kid and j in kid)))
            singles = [i for i in A["ids"] if sign_rule(without((i,)), A["b"])]
            out[c]["by_feat"][f] = dict(
                no_class_K=nk, jackknife_b=jk, jackknife_range=[min(jk.values()), max(jk.values())],
                b_all=A["b"], sign_set_by_class_K=sign_rule(nk, A["b"]), pairs_tested=n_pairs, pairs_setting_sign=prs,
                singles_setting_sign=singles)
    return out


def tfit(x, y):
    """наклон МНК и его интервал по t (без LOO и бутстрепа)"""
    o = ols(x, y)
    tq = t975(o["n"] - 2)
    return dict(n=o["n"], b=o["b"], ci_t=[o["b"] - tq * o["se_b"], o["b"] + tq * o["se_b"]])


def sign_rule(F, b_all):
    """«знак задают выброшенные точки»: без них интервал t содержит нуль и наклон по модулю меньше половины наклона на всех точках"""
    return bool(F["ci_t"][0] <= 0 <= F["ci_t"][1] and abs(F["b"]) < abs(b_all) / 2)


def line_at(x, y, x0):
    """значение прямой МНК в x0 и его 95 % интервал по t (интервал среднего, не новой точки)"""
    o = ols(x, y)
    tq = t975(o["n"] - 2)
    p = o["a"] + o["b"] * x0
    se = o["s"] * math.sqrt(1.0 / o["n"] + (x0 - o["x_mean"]) ** 2 / o["sxx"])
    ci = [p - tq * se, p + tq * se]
    return dict(x0=x0, pred=p, ci_t=ci, excludes_0=bool(ci[0] > 0 or ci[1] < 0), n=o["n"], y_mean=o["y_mean"],
                x_min=min(x), x_max=max(x))


def anchor_check(pj, rows, fits, sc, phys):
    """средний оптимизм против высоты: ошибка по прямой подбора у высоты нулевой надбавки модели (physical.chains.<цепочка>.
    zero_credit: высота последней ступени, при которой цепочка на Taurus 60 GS даёт η_p турбины с привязкой, равный КПД опорной
    ступени l1_anchor.target; оценка) - выборки all, no_max_abs и без машин класса K. Опорная ступень (l1_anchor.H3_m) - для
    сравнения: её высота нулевой надбавкой не является (physical...secant.anchor_H)"""
    by = {r["id"]: r for r in rows}
    out = dict(H_anchor_mm=pj["l1_anchor"]["H3_m"] * 1e3, target_eta_p=pj["l1_anchor"]["target"],
               anchor_d_eta_tc=pj["l1_anchor"]["d_eta_tc"], anchor_src=pj["l1_anchor"]["src"], zero_credit={}, chains={})
    for c in CHAINS:
        z = phys["chains"][c]["zero_credit"]
        a = phys["chains"][c]["modes"]["zweifel"]["secant"]["anchor_H"]
        out["zero_credit"][c] = dict(H_mm=z["H_mm"], lnH=z["lnH"], d_eta_t60_pp=z["d_eta_pp"], check_eta_p=z["check"]["eta_p"],
                                     eta_p_at_anchor_H=a["eta_p"], delta_at_anchor_H_pp=a["delta_pp"],
                                     H3_stages_mm_at_anchor_H=a["H3_stages_mm"], d_eta_tc_mean_at_anchor_H=a["d_eta_tc_mean"])
        out["chains"][c] = {}
        for f in ANCHOR_FEATS:
            x0 = z[f]
            r = {}
            for s in ("all", "no_max_abs", "no_class_K"):
                ids = sc[c]["by_feat"][f]["no_class_K"]["ids"] if s == "no_class_K" else fits[c]["d_eta"][PRIMARY_DEF][f][s]["ids"]
                r[s] = line_at([by[i][c]["feat"][PRIMARY_DEF][f] for i in ids], [by[i][c]["d_eta_pp"] for i in ids], x0)
            out["chains"][c][f] = r
    return out


# =========================================================================== KV-3
def kv3_turbines(geom, match):
    """турбины KV-3 GG1 по замороженной проточной части (fixed_state: ГГ - GG1, СТ - последняя ступень PT2, работа СТ - PT1 + PT2);
    запись gg_match 'raw' - свои H3 (winner.models.raw.stages), Dm и работа - из fixed_state (оценка: gg_match_margin их не пишет)"""
    st = geom["fixed_state"]["stages"]
    gg, pts = st["GG1"], [st[k] for k in sorted(st) if k.startswith("PT")]
    w_pt = sum(p["work_kJ_kg"] for p in pts) * 1e3

    def tb(h_gg_mm, h_pt_mm):
        return [dict(kind="gg", H_m=h_gg_mm / 1e3, Dm=gg["Dm_mm"] / 1e3, w=gg["work_kJ_kg"] * 1e3),
                dict(kind="pt", H_m=h_pt_mm / 1e3, Dm=pts[-1]["Dm_mm"] / 1e3, w=w_pt)]
    last_pt = sorted(k for k in st if k.startswith("PT"))[-1]
    ms = match["winner"]["models"]["raw"]["stages"]
    frozen = tb(gg["H3_mm"], pts[-1]["H3_mm"])
    return dict(calibrated=dict(turbines=frozen, src=f"market/gg_fixed_geometry.json → fixed_state.stages (GG1, {last_pt})"),
                raw=dict(turbines=frozen, src="та же замороженная проточная часть (raw_fixed_power - те же сечения)"),
                gg_match_raw=dict(turbines=tb(ms["GG1"]["H3_mm"], ms[last_pt]["H3_mm"]),
                                  src="market/gg_match_margin.json → winner.models.raw.stages (H3); Dm и работа - fixed_state (оценка)"))


def apply_claim(pj, fits, dec, kv3, t60, phys):
    """разность KV-3 минус Taurus 60 GS той же моделью: изменение от поправки −b·(f_KV3 − f_T60) (оценка); поправка не поддержана -
    разность L04 без изменений, точечный наклон и края интервалов - справочно"""
    vc = pj["verdict"]["claim"]
    pub = dict(calibrated=vc["calibrated"]["like_for_like_adv_pp"], raw=vc["raw"]["like_for_like_adv_pp"],
               gg_match_raw=vc["raw"]["like_for_like_gg_match_pp"])
    out = {}
    for rec, c in CLAIM_CHAIN.items():
        fk = features(kv3[rec]["turbines"])
        ft = t60[c]["feat"]
        sel = dec[c]["selected"]
        r = dict(chain=c, published_pp=pub[rec], kv3_feat=fk, t60_feat=ft, src=kv3[rec]["src"], by_def={})
        for how in DEFS:
            r["by_def"][how] = {}
            for f in FEATS:
                F = fits[c]["d_eta"][how][f]["all"]
                F1 = fits[c]["d_eta"][how][f]["no_max_abs"]
                S = phys["chains"][c]["modes"]["zweifel"]["secant"]["kv3_gg_H"]["slope"][f]
                df = fk[how][f] - ft[how][f]
                r["by_def"][how][f] = dict(
                    d_feat=df, change_point_pp=-F["b"] * df,
                    change_ci_t_pp=sorted([-F["ci_t"][0] * df, -F["ci_t"][1] * df]),
                    change_ci_boot_pp=sorted([-F["ci_boot"][0] * df, -F["ci_boot"][1] * df]),
                    change_point_no_max_abs_pp=-F1["b"] * df,
                    change_ci_t_no_max_abs_pp=sorted([-F1["ci_t"][0] * df, -F1["ci_t"][1] * df]),
                    change_if_height_credit_spurious_pp=-S * df)
        r["applied"] = sel is not None
        r["corrected_pp"] = pub[rec] + (r["by_def"][PRIMARY_DEF][sel]["change_point_pp"] if sel else 0.0)
        out[rec] = r
    return out


def whatif_sd(pj, rows, fits):
    """справочно: ско ошибки модели (выборка independent L04 и она без точки с наибольшей |ошибкой|, знаменатель n − 1, как L04 stats)
    после поправки −b·(f − f̄) по точечному наклону (все точки, основной признак); проверка «разность больше двух ско»"""
    by = {r["id"]: r for r in rows}
    vc = pj["verdict"]["claim"]
    out = {}
    for rec, c in (("calibrated", "L1"), ("raw", "L1raw")):
        out[rec] = {}
        for f in FEATS:
            F = fits[c]["d_eta"][PRIMARY_DEF][f]["all"]

            def sd(ids):
                v = [by[i][c]["d_eta_pp"] - F["b"] * (by[i][c]["feat"][PRIMARY_DEF][f] - F["x_mean"]) for i in ids]
                m = sum(v) / len(v)
                return math.sqrt(sum((a - m) ** 2 for a in v) / (len(v) - 1))
            ind = [i for i in pj["verdict"]["bands"][c]["ids"] if i in by]
            drop = pj["verdict"]["bands"][c]["without_max_abs"]["dropped"]
            s1, s2 = sd(ind), sd([i for i in ind if i != drop])
            out[rec][f] = dict(sd_independent_pp=s1, n=len(ind), sd_without_max_abs_pp=s2, dropped=drop,
                               published_sd_pp=vc[rec]["tool_err_sd_pp"], published_sd_without_max_abs_pp=vc[rec]["without_max_abs"]["sd_pp"])
    return out


# =========================================================================== физическая проверка (Taurus 60 GS)
def physical(pj, t60, kv3, scales=SCALES, zc_scales=ZC_SCALES):
    """цепочки L1 / L1raw L04 на Taurus 60 GS, расход через модель турбины ×k (высота лопаток ≈ ×k; Dm, U, n, ψ, φ - те же, T41 и плотность пересчитываются;
    класс охлаждения - основного решения): числа лопаток по Цвейфелю при H/b 1,3 ('zweifel', путь цепочки) или основного решения
    ('fixed_z'). Высоты-цели (ГГ KV-3, средняя по работе KV-3, опорная ступень привязки) - точно: k подбирается секущей по
    достигнутой высоте (H_TOL_MM). Возврат: точки, собственный наклон модели (секущая от k = 1 до точки высоты-цели) и высота
    нулевой надбавки (zero_credit: скан zc_scales, где КПД турбины с привязкой η_p равен l1_anchor.target, линейная интерполяция
    и расчёт в интерполированной точке)"""
    import glob
    sys.path.insert(0, HERE)
    cwd = os.getcwd()
    import l1_on_oem_passports as P
    os.chdir(cwd)
    ML = P.ML
    pairs = P.F.eta_gen_pairs(sorted(glob.glob(os.path.join(P.FLEET, "*.json"))))
    pp = P.passport(next(m for m in P.MACHINES if m["id"] == "taurus60:GS"), pairs)
    stored = next(r for r in pj["records"] if r["passport"]["id"] == "taurus60:GS")["chains"]
    kvf = features(kv3["calibrated"]["turbines"])
    anc = pj["l1_anchor"]
    tgt = dict(kv3_gg_H=kvf["gg"]["H_mm"], kv3_work_H=kvf["work"]["H_mm"], anchor_H=anc["H3_m"] * 1e3)
    out = dict(machine="taurus60:GS", target_eta_p=anc["target"], shift=anc["shift"], H_targets_mm=tgt, h_tol_mm=H_TOL_MM, chains={})
    orig_l1, orig_zw = P.l1_turbine, P.zweifel

    def run(c, k, cool, z0=None):
        """точка цепочки c при расходе через модель турбины ×k; z0 - прежние числа лопаток (fixed_z), None - по Цвейфелю"""
        cap = {}

        def hook(t, G, U, n, nst):
            r = orig_l1(t, G * k, U, n, nst)
            m = ML.ax_turbine(t["T_in"], t["p_in"], t["b"], t["m"] * G * k, U, n, t["w"], nst, P.PHI_T, r["zn"], r["zt"])
            cap.update(d_eta_tc_mean=sum(s["d_eta_tc"] for s in m["stages"]) / len(m["stages"]),
                       k_cl_mm=m["stages"][-1]["k_cl"] * 1e3, AR_R_last=m["stages"][-1]["AR_R"],
                       H3_stages_mm=[s["H3"] * 1e3 for s in m["stages"]])
            return r
        P.l1_turbine = hook
        if z0 is not None:
            P.zweifel = lambda *a: z0
        try:
            o = P.Chain(c, cool=cool).solve(pp)
        finally:
            P.l1_turbine, P.zweifel = orig_l1, orig_zw
        if o.get("status") != "ok":
            return dict(k=k, status=o.get("status"), reason=o.get("reason"))
        g = o["aux"]["l1_gg"]
        return dict(k=k, status="ok", H_last_mm=g["H_last"] * 1e3, H_Dm=g["H_last"] / g["Dm"], zn=g["zn"], zt=g["zt"],
                    AR_R_min=g["AR_R_min"], eta_turb=o["aux"]["eta_gg"], eta_p=g["eta_p"], eta_p_model=g["eta_p_model"],
                    d_eta_pp=o["d_eta_pp"], T41_C=o["T41_C"], above_class=o["above_class"], **cap)

    def at_height(c, cool, Ht, p1):
        """k, при котором достигнутая высота последней ступени (путь цепочки) равна Ht с точностью H_TOL_MM: секущая по H(k)
        от точки k = 1 и k = Ht / H(k = 1); возврат - точка и число расчётов цепочки"""
        a, b = p1, run(c, Ht / p1["H_last_mm"], cool)
        for it in range(1, 31):
            if b.get("status") != "ok":
                raise RuntimeError(f"{c}: нет решения при k {b['k']}")
            if abs(b["H_last_mm"] - Ht) < H_TOL_MM:
                return b, it
            k = b["k"] + (Ht - b["H_last_mm"]) * (b["k"] - a["k"]) / (b["H_last_mm"] - a["H_last_mm"])
            a, b = b, run(c, k, cool)
        raise RuntimeError(f"{c}: высота {Ht} мм не достигнута")

    for c in CHAINS:
        base = P.Chain(c).solve(pp)
        cool = base["cool"]
        z0 = (base["aux"]["l1_gg"]["zn"], base["aux"]["l1_gg"]["zt"])
        p1 = run(c, 1.0, cool)
        hit = {lab: at_height(c, cool, h, p1) for lab, h in tgt.items()}
        kt = {lab: v[0]["k"] for lab, v in hit.items()}
        ks = sorted(set(scales) | set(kt.values()))
        res = dict(base_d_eta_pp=base["d_eta_pp"], stored_d_eta_pp=stored[c]["d_eta_pp"],
                   reproduces_stored=abs(base["d_eta_pp"] - stored[c]["d_eta_pp"]) < 1e-6, cool=cool, z0=list(z0),
                   k_target=kt, iterations={lab: v[1] for lab, v in hit.items()}, modes={})
        for mode in ("zweifel", "fixed_z"):
            pts = [run(c, k, cool, None if mode == "zweifel" else z0) for k in ks]
            b1 = next(p for p in pts if p["k"] == 1.0)
            for p in pts:
                if p.get("status") == "ok":
                    p["delta_vs_k1_pp"] = p["d_eta_pp"] - b1["d_eta_pp"]
            sec = {}
            if mode == "zweifel":
                f1 = dict(H_mm=b1["H_last_mm"], lnH=math.log(b1["H_last_mm"]), H_Dm=b1["H_Dm"])
                for lab, kv in kt.items():
                    p = next(q for q in pts if q["k"] == kv)
                    fk = dict(H_mm=p["H_last_mm"], lnH=math.log(p["H_last_mm"]), H_Dm=p["H_Dm"])
                    sec[lab] = dict(k=p["k"], iterations=res["iterations"][lab], H_target_mm=tgt[lab], H_reached_mm=p["H_last_mm"],
                                    delta_pp=p["delta_vs_k1_pp"], eta_p=p["eta_p"], eta_p_minus_target=p["eta_p"] - anc["target"],
                                    d_eta_tc_mean=p["d_eta_tc_mean"], H3_stages_mm=p["H3_stages_mm"],
                                    slope={f: (p["d_eta_pp"] - b1["d_eta_pp"]) / (fk[f] - f1[f]) for f in FEATS})
            dev = [p["H_last_mm"] / (p["k"] * b1["H_last_mm"]) - 1 for p in pts if p.get("status") == "ok" and p["k"] != 1.0]
            res["modes"][mode] = dict(points=pts, secant=sec, H_dev_vs_kH=[min(dev), max(dev)])
        # высота нулевой надбавки: η_p турбины с привязкой (путь цепочки) = КПД опорной ступени привязки
        zs = [run(c, k, cool) for k in zc_scales]
        if any(p.get("status") != "ok" for p in zs):
            raise RuntimeError(f"{c}: скан нулевой надбавки без решения")
        j = next((i for i in range(len(zs) - 1) if zs[i]["eta_p"] <= anc["target"] <= zs[i + 1]["eta_p"]), None)
        if j is None:
            raise RuntimeError(f"{c}: η_p {anc['target']} вне скана k {zc_scales[0]}…{zc_scales[-1]}")
        lo, hi = zs[j], zs[j + 1]
        w = (anc["target"] - lo["eta_p"]) / (hi["eta_p"] - lo["eta_p"])

        def lin(key, lo=lo, hi=hi, w=w):
            return lo[key] + w * (hi[key] - lo[key])
        Hs, ks_ = lin("H_last_mm"), lin("k")
        chk = run(c, ks_, cool)
        res["zero_credit"] = dict(
            points=[{q: p[q] for q in ("k", "H_last_mm", "H_Dm", "eta_p", "eta_p_model", "d_eta_pp")} for p in zs],
            bracket_k=[lo["k"], hi["k"]], weight=w, H_mm=Hs, lnH=math.log(Hs), H_Dm=lin("H_Dm"), k=ks_,
            d_eta_pp=lin("d_eta_pp"), delta_vs_k1_pp=lin("d_eta_pp") - p1["d_eta_pp"],
            check=dict(k=ks_, H_last_mm=chk["H_last_mm"], eta_p=chk["eta_p"], eta_p_minus_target=chk["eta_p"] - anc["target"],
                       d_eta_pp=chk["d_eta_pp"]),
            eta_p_minus_model_minus_shift_max=max(abs(p["eta_p"] - p["eta_p_model"] - anc["shift"]) for p in zs))
        out["chains"][c] = res
    return out


def physical_vs_fit(phys, fits):
    """собственный наклон модели S (секущая, путь цепочки, до высоты ГГ KV-3) против подобранного b: при гипотезе «надбавка модели
    за высоту ложна» ожидается b = S; совместимая с паспортами настоящая чувствительность - S − b (по интервалу t; оценка: наклон
    между машинами принят равным наклону на одной машине)"""
    out = {}
    for c in CHAINS:
        out[c] = {}
        for f in FEATS:
            S = phys["chains"][c]["modes"]["zweifel"]["secant"]["kv3_gg_H"]["slope"][f]
            r = {}
            for s in DECISION_SAMPLES:
                F = fits[c]["d_eta"]["gg"][f][s]       # Taurus 60 GS одновальный: признак = турбина ГГ = последняя ступень
                Fw = fits[c]["d_eta"][PRIMARY_DEF][f][s]
                r[s] = dict(b=Fw["b"], ci_t=Fw["ci_t"], S_inside_ci_t=bool(Fw["ci_t"][0] <= S <= Fw["ci_t"][1]),
                            zero_inside_ci_t=bool(Fw["ci_t"][0] <= 0 <= Fw["ci_t"][1]),
                            true_sensitivity_ci=sorted([S - Fw["ci_t"][0], S - Fw["ci_t"][1]]), b_gg_def=F["b"])
            out[c][f] = dict(S_model=S, **r)
    return out


# =========================================================================== кандидаты уровня 1 KV-3
INT_COLS = {"zc", "zt", "zn", "nt", "npt", "rotors", "cores", "n_ax", "hot_integral", "recup_integral", "cartridge", "split_bl"}


def candidates(csv_path=L1_CSV, remerge_path=L1_REMERGE, js=None):
    """допустимые варианты слияния L1 v3.5 KV-3: точка пересчитывается funnel_l1.solve_l1 (концепция FS.concept + корпус +
    дискретные и непрерывные оси записи); осевые турбины - высота последней ступени, Dm, удельная работа ядра. js - только эти j"""
    sys.path.insert(0, FUN)
    sys.path.insert(0, GTU)
    cwd = os.getcwd()
    import funnel_l1 as L1
    import funnel_space as FS
    os.chdir(cwd)
    rows = [r for r in csv.DictReader(open(csv_path, encoding="utf-8")) if r["feasible"] == "1"]
    if js is not None:
        rows = [r for r in rows if int(r["j"]) in set(js)]
    rej = {int(r["j"]) for r in load(remerge_path)["rejected"]}
    tgt = FS.target("KV-3")
    out = []
    for r in rows:
        c = FS.apply_case(FS.concept(int(r["idx"]), KV3_N, "KV-3", KV3_SEED), r["case_arch"])
        for a in FS.CAT:
            if a != "arch":
                c[a] = int(r[a]) if a in INT_COLS else r[a]
        for a in L1.CONT_AXES:
            if r[a] != "":
                c[a] = int(float(r[a])) if a in INT_COLS else float(r[a])
        s = L1.solve_l1(c, tgt)
        p = s["perf"]
        tb = []
        if r["turb"] == "О":
            tb.append(dict(kind="gg", axial=True, H_m=float(s["tm"]["H_last"]), Dm=float(s["tm"]["Dm"]), w=float(p["r"]["t"]["w"])))
        else:
            tb.append(dict(kind="gg", axial=False, H_m=None, Dm=None, w=float(p["r"]["t"]["w"])))
        if s["pm"]:
            tb.append(dict(kind="pt", axial=True, H_m=float(s["pm"]["H_last"]), Dm=float(s["pm"]["Dm"]), w=float(p["r"]["pt"]["w"])))
        out.append(dict(j=int(r["j"]), idx=int(r["idx"]), turb=r["turb"], eta_el=float(r["eta_el"]),
                        eta_el_solved=float(FS.eta_el_pct(p["eta_th"], tgt)), eligible_life=int(r["j"]) not in rej, turbines=tb))
    return out


def cand_correction(cand, f, b, x_ref):
    """поправка КПД на клеммах варианта, п. п.: −b·s_ax·(f̄_ax − x_ref); f̄_ax - среднее по работе осевых турбин, s_ax - их доля
    работы (радиальная турбина ГГ вне выборки паспортов - её доля без поправки), x_ref - средний признак подбора"""
    ax = [t for t in cand["turbines"] if t["axial"]]
    if not ax:
        return 0.0
    W = sum(t["w"] for t in cand["turbines"])
    s_ax = sum(t["w"] for t in ax) / W
    fa = combine(ax, f, "work")
    return -b * s_ax * (fa - x_ref)


def rank_changes(cands, delta, top=TOP_N, shift=RANK_SHIFT):
    """места по убыванию КПД (при равенстве - по j) до и после поправки delta[j]; счёт по 50 лучшим до поправки"""
    r0 = sorted(cands, key=lambda c: (-c["eta_el"], c["j"]))
    r1 = sorted(cands, key=lambda c: (-(c["eta_el"] + delta[c["j"]]), c["j"]))
    p0 = {c["j"]: k + 1 for k, c in enumerate(r0)}
    p1 = {c["j"]: k + 1 for k, c in enumerate(r1)}
    topj = [c["j"] for c in r0[:top]]
    d = [p1[j] - p0[j] for j in topj]
    return dict(n_pop=len(cands), top=top, moved_gt=sum(1 for v in d if abs(v) > shift), left_top=sum(1 for j in topj if p1[j] > top),
                worse=sum(1 for v in d if v > 0), better=sum(1 for v in d if v < 0), same=sum(1 for v in d if v == 0),
                max_abs_shift=max(abs(v) for v in d), corr_range_pp=[min(delta.values()), max(delta.values())])


def ranking(cands, fits, dec, zc):
    """ранжирование допустимых вариантов (после правила ресурса и до него) по КПД на клеммах: поправка выбранная (или нет) и
    справочно - точечный наклон и края 95 % интервала t (цепочка L1 - варианты считаны eta_p с привязкой; основной признак).
    x_ref поправки - средний признак подбора (основное: в среднем по паспортам поправка нулевая) и справочно - признак высоты
    нулевой надбавки модели zc (physical.chains.L1.zero_credit); от x_ref зависят только места вариантов с радиальной турбиной ГГ
    (доля осевой работы s_ax < 1)"""
    pops = dict(eligible_after_life=[c for c in cands if c["eligible_life"]], feasible_before_life=cands)
    sel = dec["L1"]["selected"]
    out = dict(selected=sel, x_ref=dict(passport_mean={f: fits["L1"]["d_eta"][PRIMARY_DEF][f]["all"]["x_mean"] for f in FEATS},
                                        zero_credit={f: zc[f] for f in FEATS}), populations={})
    for pn, pop in pops.items():
        rr = dict(n=len(pop), n_radial_gg=sum(1 for c in pop if not c["turbines"][0]["axial"]))
        if sel is None:
            rr["applied"] = rank_changes(pop, {c["j"]: 0.0 for c in pop})
        else:
            F = fits["L1"]["d_eta"][PRIMARY_DEF][sel]["all"]
            rr["applied"] = rank_changes(pop, {c["j"]: cand_correction(c, sel, F["b"], F["x_mean"]) for c in pop})
        for key, xr in (("whatif", out["x_ref"]["passport_mean"]), ("whatif_zero_credit", out["x_ref"]["zero_credit"])):
            rr[key] = {}
            for f in FEATS:
                F = fits["L1"]["d_eta"][PRIMARY_DEF][f]["all"]
                rr[key][f] = {lab: dict(b=b, **rank_changes(pop, {c["j"]: cand_correction(c, f, b, xr[f]) for c in pop}))
                              for lab, b in (("point", F["b"]), ("ci_t_lo", F["ci_t"][0]), ("ci_t_hi", F["ci_t"][1]))}
        out["populations"][pn] = rr
    return out


def boot_distinct(ns, B=BOOT_B, seed=BOOT_SEED):
    """число разных точек в выборках бутстрепа пар при n точках (та же последовательность random.Random(seed), что у boot): доля
    выборок, где разных точек не больше трёх, и среднее число разных точек"""
    out = {}
    for n in sorted(set(ns), reverse=True):
        rng = random.Random(seed)
        hist = {}
        for _ in range(B):
            d = len({rng.randrange(n) for _ in range(n)})
            hist[d] = hist.get(d, 0) + 1
        out[str(n)] = dict(n=n, B=B, hist={str(k): hist[k] for k in sorted(hist)},
                           share_le3=sum(v for k, v in hist.items() if k <= 3) / B, mean_distinct=sum(k * v for k, v in hist.items()) / B)
    return out


# =========================================================================== итог
def _n(x, d=2, sign=True):
    """число для текста: десятичная запятая, минус U+2212"""
    s = f"{x:+.{d}f}" if sign else f"{x:.{d}f}"
    return s.replace("-", "−").replace(".", ",")


def _iv(v, d=2):
    return f"{_n(v[0], d)}…{_n(v[1], d)}"


FD = {"H_mm": 3, "lnH": 2, "H_Dm": 1}       # знаков после запятой у наклона в тексте
HLAB = {"kv3_gg_H": "ГГ KV-3", "kv3_work_H": "средняя по работе KV-3", "anchor_H": "опорная ступень привязки"}
KLAB = {"point": "точечный", "ci_t_lo": "нижний край", "ci_t_hi": "верхний край"}


def _vs0(ci):
    """интервал против нуля - словами"""
    return "больше нуля" if ci[0] > 0 else ("меньше нуля" if ci[1] < 0 else "от нуля не отличима")


# что интервал наклона b исключает: b = 0 - надбавка модели за высоту верна; b = S - надбавка целиком ложна
RULES_OUT = {(True, True): "содержит и 0, и S — не исключено ни то, что надбавка модели верна, ни то, что она целиком ложна",
             (True, False): "содержит 0, но не S — целиком ложная надбавка исключена, верная — нет",
             (False, True): "содержит S, но не 0 — верная надбавка исключена, целиком ложная — нет",
             (False, False): "не содержит ни 0, ни S"}


def conclusion(res):
    """вывод для владельца: 4 коротких предложения (до 300 знаков, без цепочек через точку с запятой) - только из чисел итога;
    формулировки выбираются по знакам и проверкам; подробности - в разделах ниже"""
    F, dec, T = res["fits"], res["decision"], res["table"]
    f = "lnH"
    pc = int(res["params"]["ci"] * 100)
    dn = T["dropped_name"]
    a1, a0 = F["L1"]["d_eta"][PRIMARY_DEF][f]["all"], F["L1"]["d_eta"][PRIMARY_DEF][f]["no_max_abs"]
    none = all(dec[c]["selected"] is None for c in CHAINS)
    z1, z0 = (a1["ci_t"][0] <= 0 <= a1["ci_t"][1]), (a0["ci_t"][0] <= 0 <= a0["ci_t"][1])
    head = ("Наклон ошибки уровня 1 по высоте лопаток от нуля не отличим" if z1 and z0 else
            "Наклон ошибки уровня 1 по высоте лопаток отличим от нуля не на всех выборках" if z1 or z0 else
            "Наклон ошибки уровня 1 по высоте лопаток отличим от нуля")
    prs = res["sign_check"]["L1"]["by_feat"][f]["pairs_setting_sign"]
    sgn = "минус" if a1["b"] < 0 else "плюс"
    s1 = (f"{head} (L1, ln H: {_n(a1['b'])} п. п. на единицу ln H, {pc} % интервал {_iv(a1['ci_t'])}, {a1['n']} точек), "
          + (f"знак {sgn} задают отдельные пары точек (таких пар {len(prs)}), " if prs else
             f"знак {sgn} не задаёт ни одна пара точек, ")
          + ("и поправка на высоту не поддержана ни для L1, ни для L1raw." if none else
             f"поправка: L1 — {dec['L1']['text']}, L1raw — {dec['L1raw']['text']}."))
    an = res["anchor_check"]
    zc = an["zero_credit"]["L1"]
    A1, A0 = an["chains"]["L1"][f]["all"], an["chains"]["L1"][f]["no_max_abs"]
    pos1, pos0 = A1["excludes_0"] and A1["pred"] > 0, A0["excludes_0"] and A0["pred"] > 0
    lead = ("Средний оптимизм высотой лопаток не объясняется" if pos1 and pos0 else
            f"Без {dn} средний оптимизм высотой лопаток не объясняется, на всех точках — не различить" if pos0 else
            "Связь среднего оптимизма с высотой лопаток не различить")
    s2 = (f"{lead}: у высоты, где модель на Taurus 60 GS даёт КПД привязки {_n(an['target_eta_p'], 3, False)} (оценка "
          f"{_n(zc['H_mm'], 1, False)} мм), ошибка L1 по прямой {_n(A0['pred'])} п. п. ({_iv(A0['ci_t'])}) без {dn} и "
          f"{_n(A1['pred'])} ({_iv(A1['ci_t'])}) на {A1['n']} точках.")
    ap = res["apply_claim"]
    w = res["inputs_l04"]["within_error"]
    inside = not any(w["above_2sqrt2sd"] + w["above_2sqrt2sd_without_max_abs"]) and all(w["gg_match_same_tests"])
    s3 = (f"Для KV-3 против Taurus 60 GS {'поправки нет' if none else 'поправка есть'}: разность той же моделью "
          f"{'остаётся' if none else 'становится'} {_n(ap['calibrated']['corrected_pp'])} (L1) / {_n(ap['raw']['corrected_pp'])} "
          f"(L1raw) / {_n(ap['gg_match_raw']['corrected_pp'])} (gg_match) п. п., "
          + ("в пределах ошибки модели на паспортах (меньше 2·√2 ско во всех проверках L04)." if inside else
             "но хотя бы в одной проверке L04 больше 2·√2 ско ошибки модели на паспортах."))
    rk = res["ranking"]["populations"]["eligible_after_life"]
    pw = rk["whatif"][f]
    mv = max(pw["ci_t_lo"]["moved_gt"], pw["ci_t_hi"]["moved_gt"])
    ch = rk["applied"]["moved_gt"] or rk["applied"]["left_top"]
    s4 = (f"Ранжирование допустимых вариантов уровня 1 KV-3 ({rk['n']}) {'меняется' if ch else 'не меняется'}"
          + (f", но на краях интервала наклона из {pw['point']['top']} лучших больше чем на {RANK_SHIFT} мест сдвинулись бы до {mv}, "
             "и для порядка кандидатов нужна геометрия проточной части серийной турбины (нужен эксперимент)." if mv > 0 else "."))
    return [s1, s2, s3, s4]


def build(fast_cands=None):
    pj = load(PASS_JSON)
    geom, match = load(KV3_GEOM), load(KV3_MATCH)
    rows, excluded = table(pj)
    fits = all_fits(rows, pj)
    dec = decision(fits)
    t60 = next(r for r in rows if r["id"] == "taurus60:GS")
    kv3 = kv3_turbines(geom, match)
    phys = physical(pj, t60, kv3)
    cands = fast_cands if fast_cands is not None else candidates()
    files = [PASS_JSON, KV3_GEOM, KV3_MATCH, L1_CSV, L1_REMERGE, os.path.join(HERE, "l1_on_oem_passports.py"),
             os.path.join(FUN, "meanline_l1.py"), os.path.join(FUN, "funnel_l1.py"), os.path.join(FUN, "funnel_space.py"),
             os.path.abspath(__file__)]
    sm = sample_ids(rows, "L1", "d_eta", pj)
    vc = pj["verdict"]["claim"]
    res = dict(
        task="L1-H: сколько ошибки уровня 1 на паспортах объясняет высота лопаток; что поправка делает с KV-3 против Taurus 60 GS и с "
             "ранжированием кандидатов уровня 1 (оценка)",
        date=datetime.date.today().isoformat(),
        software="python " + sys.version.split()[0] + ", scipy " + __import__("scipy").__version__,
        inputs=[dict(file=_rel(p), sha256=_sha(p)) for p in files],
        method=dict(
            table="записи l1_on_oem_passports.json со status ok у L1 и L1raw; признак высоты - по последней ступени каждой осевой "
                  "турбины (aux.l1_gg / aux.l1_pt: H_last, Dm), объединение турбин двигателя: work - среднее по удельной работе "
                  "n·ψ·U² (U = π·Dm·n/60, частота паспорта; основное), gg - турбина ГГ (у одновальной - вся турбина), exit - "
                  "последняя ступень двигателя (СТ у двухвальной); признаки H (мм), ln H, H/Dm; удлинение AR_R_min - в таблице, не "
                  "признак: цепочка задаёт число лопаток по Цвейфелю при H/b 1,3, разброс - от округления",
            fit="МНК d_eta_pp ~ a + b·f; нулевая модель - константа; перекрёстная проверка с выбрасыванием одной точки (LOO): "
                "ско остатков модели и нулевой (среднее остальных точек), число точек, у которых модель хуже нулевой; интервал "
                f"наклона {int(CI * 100)} % по t (n − 2 степеней) и бутстреп пар (B {BOOT_B}, random.Random({BOOT_SEED}), "
                "перцентили, выборки с Sxx = 0 пропускаются); boot_distinct - число разных точек в выборках бутстрепа (та же "
                "последовательность) при числе точек основных строк",
            samples="all - все точки таблицы; no_max_abs - без точки с наибольшей |ошибкой| (по цепочке и записи); independent - "
                    "список summary.<цепочка>.independent.ids L04 (без Taurus 60 GS и MD); independent_no_max_abs - она без своей "
                    "точки с наибольшей |ошибкой|",
            yvars="d_eta - ошибка L04 (модель минус паспорт, п. п.); d_eta_struct - плюс structure_vs_gtu_cycle.<цепочка>.d_vs_core_pp "
                  "(запись gtu_cycle вместо ядра: у одновальной класса K воздух ротора работает)",
            decision="поправка поддержана, только если на признаке объединения work и записи d_eta у обеих выборок all и no_max_abs: "
                     "ско LOO меньше нулевой, интервалы t и бутстрепа не содержат нуля, знак наклона один; из поддержанных - наименьшее "
                     "ско LOO на all; иначе - поправка не поддержана, числа L04 не меняются (точечный наклон и края интервала - справочно)",
            boot_seeds=f"флаг «интервал бутстрепа не содержит нуля» всех вариантов пересчитан при {len(BOOT_SEEDS_CHECK)} зёрнах "
                       f"({BOOT_SEEDS_CHECK[0]}…{BOOT_SEEDS_CHECK[-1]}): видно, у каких вариантов край интервала у нуля держится на "
                       "ошибке Монте-Карло; решение от зерна не зависит, пока интервал t содержит нуль",
            sign_check="знак наклона - точечная оценка: подбор без машин класса охлаждения K (по цепочке), наклон без каждой одной "
                       "точки и перебор всех пар точек (основной признак, запись d_eta); «знак задают» выброшенные точки - если без них "
                       "интервал t содержит нуль и наклон по модулю меньше половины наклона на всех точках; группировка по классу K и "
                       "перебор пар выбраны после взгляда на данные - справочно",
            anchor_check="средний оптимизм сидит в свободном члене, а наклон и перекрёстная проверка мерят только разброс между "
                         "машинами; проверка среднего: значение прямой подбора и его 95 % интервал по t у высоты нулевой надбавки "
                         "модели - высоты последней ступени, при которой цепочка на Taurus 60 GS даёт политропный КПД турбины с "
                         "привязкой, равный КПД опорной ступени l1_anchor.target (physical.chains.<цепочка>.zero_credit; оценка модели "
                         "для геометрии Taurus 60 GS; привязка принята верной); признаки H и ln H; опорная ступень l1_anchor.H3_m "
                         "нулевой надбавкой не является (physical.chains.<цепочка>.modes.zweifel.secant.anchor_H)",
            physical="цепочки L1 / L1raw L04 (Chain.solve) на Taurus 60 GS: в l1_turbine расход через модель турбины ×k - высота "
                     "лопаток ≈ ×k (T41 и плотность пересчитываются, достигнутая высота - H_last_mm точки) при тех же Dm, U, n, ψ, φ, "
                     "T41-поиске под мощность и классе охлаждения основного решения; числа лопаток - по Цвейфелю при H/b 1,3 (zweifel, "
                     "путь цепочки) или основного решения (fixed_z, удлинение ×k); высоты-цели - ГГ KV-3, средняя по работе KV-3 и "
                     f"опорная ступень привязки: k подбирается секущей по достигнутой высоте (точность {_n(H_TOL_MM, 3, False)} мм, путь цепочки); "
                     "собственный наклон модели S - секущая от k = 1 до точки высоты ГГ KV-3; высота нулевой надбавки (zero_credit) - "
                     f"скан k {_n(ZC_SCALES[0], 2, False)}…{_n(ZC_SCALES[-1], 2, False)} через {_n(ZC_SCALES[1] - ZC_SCALES[0], 3, False)}, линейная интерполяция высоты, k и "
                     "ошибки по η_p турбины с привязкой между соседними точками, где η_p переходит через l1_anchor.target, и расчёт "
                     "цепочки в интерполированном k (check); у L1raw тот же критерий (η_p − η_p модели = AX_SHIFT при φ 0,5)",
            apply="разность KV-3 минус Taurus 60 GS той же моделью (verdict.claim L04: calibrated - L1, raw и gg_match - L1raw) "
                  "меняется на −b·(f_KV3 − f_T60); если бы вся надбавка модели за высоту была ложной - на −S·(f_KV3 − f_T60), S - собственный "
                  "наклон модели (physical); KV-3 - замороженная проточная часть gg_fixed_geometry.json (ГГ - GG1, СТ - PT2, "
                  "работа СТ - PT1 + PT2), gg_match - свои H3 из gg_match_margin.json; ско ошибки модели - справочно после поправки "
                  "по точечному наклону",
            ranking=f"допустимые варианты слияния L1 v3.5 KV-3 ({_rel(L1_CSV)}): точка пересчитана funnel_l1.solve_l1 (КПД на клеммах "
                    f"совпадает с CSV); места по убыванию КПД на клеммах CSV (при равенстве - по j); счёт по {TOP_N} лучшим: сдвиг больше "
                    f"{RANK_SHIFT} мест, выбыли из {TOP_N}, место хуже / лучше; поправка −b·s_ax·(f̄_ax − x_ref), у радиальной "
                    "турбины ГГ (вне выборки паспортов) её доля работы без поправки; x_ref - средний признак подбора (основное: "
                    "поправка в среднем по паспортам нулевая) и справочно - признак высоты нулевой надбавки L1 (whatif_zero_credit); "
                    "от x_ref зависят только места вариантов с радиальной турбиной ГГ; популяции - после правила ресурса диска "
                    "(l1_v35_fea_life_remerge.json) и до него"),
        params=dict(ci=CI, boot_B=BOOT_B, boot_seed=BOOT_SEED, boot_seeds_check=list(BOOT_SEEDS_CHECK), top_n=TOP_N,
                    rank_shift=RANK_SHIFT, scales=list(SCALES), primary_def=PRIMARY_DEF, decision_samples=list(DECISION_SAMPLES),
                    anchor_feats=list(ANCHOR_FEATS), zc_scales=list(ZC_SCALES), h_tol_mm=H_TOL_MM),
        inputs_l04=dict(like_for_like_pp=dict(calibrated=vc["calibrated"]["like_for_like_adv_pp"], raw=vc["raw"]["like_for_like_adv_pp"],
                                              gg_match_raw=vc["raw"]["like_for_like_gg_match_pp"]),
                        sd=dict(calibrated=vc["calibrated"]["tool_err_sd_pp"], raw=vc["raw"]["tool_err_sd_pp"]),
                        sd_wo=dict(calibrated=vc["calibrated"]["without_max_abs"]["sd_pp"], raw=vc["raw"]["without_max_abs"]["sd_pp"]),
                        l1_anchor_H3_mm=pj["l1_anchor"]["H3_m"] * 1e3, l1_anchor_target=pj["l1_anchor"]["target"],
                        within_error=dict(above_2sqrt2sd=list(pj["verdict"]["publish"]["like_for_like_above_2sqrt2sd"]),
                                          above_2sqrt2sd_without_max_abs=list(
                                              pj["verdict"]["publish"]["like_for_like_above_2sqrt2sd_without_max_abs"]),
                                          gg_match_same_tests=[vc[k]["gg_match_same_tests"] for k in ("calibrated", "raw")]),
                        src="l1_on_oem_passports.json → verdict.claim.<calibrated|raw>.like_for_like_adv_pp, like_for_like_gg_match_pp, "
                            "tool_err_sd_pp, without_max_abs.sd_pp, gg_match_same_tests; verdict.publish.like_for_like_above_2sqrt2sd"
                            "[_without_max_abs] (calibrated, raw); l1_anchor.H3_m, target"),
        table=dict(rows=rows, n=len(rows), excluded=excluded, dropped=sm["no_max_abs"][1],
                   dropped_name=next(r["name"] for r in rows if r["id"] == sm["no_max_abs"][1])),
        fits=fits, variant_counts=variant_counts(fits), boot_seed_check=boot_seed_check(rows, fits), decision=dec, kv3=kv3)
    res["sign_check"] = sign_check(rows, fits)
    res["anchor_check"] = anchor_check(pj, rows, fits, res["sign_check"], phys)
    res["boot_distinct"] = boot_distinct([fits[c]["d_eta"][PRIMARY_DEF][f][s]["n"] for c in CHAINS for f in FEATS
                                          for s in DECISION_SAMPLES])
    res["apply_claim"] = apply_claim(pj, fits, dec, kv3, t60, phys)
    res["whatif_sd"] = whatif_sd(pj, rows, fits)
    res["physical"] = phys
    res["physical_vs_fit"] = physical_vs_fit(phys, fits)
    res["candidates"] = dict(n=len(cands), max_abs_eta_el_mismatch=max(abs(c["eta_el"] - c["eta_el_solved"]) for c in cands),
                             list=cands)
    res["ranking"] = ranking(cands, fits, dec, phys["chains"]["L1"]["zero_credit"])
    res["conclusion"] = conclusion(res)
    return res


# =========================================================================== md (только из итога)
def md(res):
    T, F, dec = res["table"], res["fits"], res["decision"]
    pc = int(res["params"]["ci"] * 100)
    L = ["# Высота лопаток и ошибка уровня 1 на паспортах", "",
         f"{res['date'][8:10]}.{res['date'][5:7]}.{res['date'][:4]}, трек `gas-turbine` (issue #59). Скрипт — "
         "[`l1_height_correction.py`](l1_height_correction.py), итог — [`l1_height_correction.json`](l1_height_correction.json), "
         "тест — [`test_l1_height_correction.py`](test_l1_height_correction.py). Вход — итог L04 "
         "[`l1_on_oem_passports.json`](l1_on_oem_passports.json) и геометрия KV-3 `market/gg_fixed_geometry.json`. "
         "Весь текст и все числа ниже записаны скриптом из итога; тест сверяет md с JSON побайтно. **Всё, кроме паспортных чисел, — "
         "оценка.**", "",
         "## Вывод для владельца", ""]
    L += [f"- {s}" for s in res["conclusion"]]
    L += ["", "## Метод", ""]
    L += [f"- `{k}`: {v.replace(' - ', ' — ')}." for k, v in res["method"].items()]
    L += ["", f"## Точки ({T['n']}; `table.rows`)", "",
          "Высота — последняя ступень каждой осевой турбины по модели уровня 1 (средний диаметр из окружной скорости и паспортной "
          "частоты, высота из расхода) — оценка модели, не паспортная геометрия. H̄ и H/Dm̄ — среднее по удельной работе турбин.", "",
          "| машина | валы | класс L1 / L1raw | ошибка L1 / L1raw, п. п. | H ГГ / СТ, мм | H̄, мм | H/Dm ГГ / СТ | H/Dm̄ | ψ ГГ | M2 max | AR_R min | ядро → gtu_cycle L1, п. п. |",
          "|---|---|---|---:|---|---:|---|---:|---:|---:|---:|---:|"]
    for r in T["rows"]:
        a, b = r["L1"], r["L1raw"]
        tb = a["turbines"]
        hs = " / ".join(_n(t["H_m"] * 1e3, 1, False) for t in tb)
        hd = " / ".join(_n(t["H_m"] / t["Dm"], 3, False) for t in tb)
        L.append(f"| {r['name']} | {'один' if r['shafts'] == 'single' else 'два'} | {a['cool']} / {b['cool']} | "
                 f"{_n(a['d_eta_pp'])} / {_n(b['d_eta_pp'])} | {hs} | {_n(a['feat']['work']['H_mm'], 1, False)} | {hd} | "
                 f"{_n(a['feat']['work']['H_Dm'], 3, False)} | {_n(a['psi_gg'], 2, False)} | {_n(a['M2_max'], 2, False)} | "
                 f"{_n(a['AR_R_min'], 2, False)} | {_n(a['d_vs_core_pp'])} |")
    L += ["", "Исключены (`table.excluded`):", ""]
    L += [f"- {e['name']} — {e['why']}." for e in T["excluded"]]
    L += ["", f"## Подбор: ошибка ~ a + b·f (`fits.<цепочка>.d_eta.{PRIMARY_DEF}.<признак>.<выборка>`)", "",
          f"Признак — среднее по работе турбин. Выборки: все точки и без {T['dropped_name']} (наибольшая |ошибка|). Интервал наклона "
          f"{pc} % — по t и бутстрепу; «хуже» — у скольких точек остаток перекрёстной проверки по модулю больше, чем без поправки.", "",
          "| цепочка | признак (наклон в) | выборка | n | наклон b | интервал t | интервал бутстрепа | R² | ско LOO: модель / без поправки, п. п. | точек хуже |",
          "|---|---|---|---:|---:|---|---|---:|---|---:|"]
    for c in CHAINS:
        for f in FEATS:
            for s in DECISION_SAMPLES:
                x = F[c]["d_eta"][PRIMARY_DEF][f][s]
                d = FD[f]
                L.append(f"| {c} | {f} ({FEAT_UNIT[f]}) | {'все' if s == 'all' else 'без ' + T['dropped_name']} | {x['n']} | "
                         f"{_n(x['b'], d)} | {_iv(x['ci_t'], d)} | {_iv(x['ci_boot'], d)} | {_n(x['r2'], 2, False)} | "
                         f"{_n(x['loo_rmse'], 2, False)} / {_n(x['loo_rmse_null'], 2, False)} | {x['loo_n_worse']} из {x['n']} |")
    vc = res["variant_counts"]
    bc = res["boot_seed_check"]
    nrow = len(CHAINS) * len(FEATS)
    pr = [F[c]["d_eta"][PRIMARY_DEF][f][s] for c in CHAINS for f in FEATS for s in DECISION_SAMPLES]
    nar = {s: sum(1 for c in CHAINS for f in FEATS
                  if (F[c]["d_eta"][PRIMARY_DEF][f][s]["ci_boot"][1] - F[c]["d_eta"][PRIMARY_DEF][f][s]["ci_boot"][0])
                  < (F[c]["d_eta"][PRIMARY_DEF][f][s]["ci_t"][1] - F[c]["d_eta"][PRIMARY_DEF][f][s]["ci_t"][0]))
           for s in DECISION_SAMPLES}
    i0 = bc["seeds"].index(res["params"]["boot_seed"])

    def vlab(k):
        c, _, _, f, s = k.split("|")
        return f"{c} {f} {'все' if s == 'all' else 'без ' + T['dropped_name']}"
    bd = res["boot_distinct"]
    bn = sorted((bd[k] for k in bd), key=lambda v: -v["n"])
    L += ["", f"Наклон и R² — разброс ошибки между машинами; средний оптимизм сидит в свободном члене a и здесь не проверяется "
          f"(проверка — ниже, `anchor_check`). При {min(x['n'] for x in pr)}–{max(x['n'] for x in pr)} точках бутстреп пар "
          f"неустойчив: выборок бутстрепа, где не больше трёх разных точек, — "
          + " и ".join(f"{_n(v['share_le3'] * 100, 1, False)} % при {v['n']} точках" for v in bn)
          + f" (`boot_distinct`; доля каждого хвоста интервала — {_n((1 - res['params']['ci']) / 2 * 100, 1, False)} %, в среднем "
          "разных точек " + " и ".join(f"{_n(v['mean_distinct'], 1, False)} из {v['n']}" for v in bn)
          + f"), интервал бутстрепа уже интервала t у {nar['all']} из {nrow} строк «все» и у {nar['no_max_abs']} из {nrow} строк "
          f"«без {T['dropped_name']}» (у остальных шире), а край у нуля зависит от зерна; поэтому правило требует обоих интервалов и "
          "перекрёстной проверки.", "",
          f"Решение (`decision`): L1 — {dec['L1']['text']}, L1raw — {dec['L1raw']['text']}. Все варианты "
          f"(`variant_counts`: цепочка × запись ошибки × объединение турбин × признак × выборка, {vc['n']}): интервал t не содержит "
          f"нуля у {vc['ci_t_excludes_0']}, бутстрепа — у {vc['ci_boot_excludes_0']}, ско LOO меньше нулевой у {vc['loo_better']}, "
          f"всё сразу — у {vc['all_three']}; наклон положительный (длинные лопатки — больше оптимизм) у {vc['slope_positive']} из "
          f"{vc['n']}, но все варианты считаны на тех же {T['n']} машинах и независимыми свидетельствами не являются. Зерно бутстрепа "
          f"(`boot_seed_check`, {len(bc['seeds'])} зёрен {bc['seeds'][0]}…{bc['seeds'][-1]}): интервал бутстрепа не содержит нуля у "
          f"{bc['count_min']}–{bc['count_max']} вариантов (у основного зерна — {bc['counts'][i0]}); у основных строк таблицы флаг "
          f"меняется с зерном у {len(bc['primary_unstable'])} из {len(bc['primary'])}"
          + (f" ({', '.join(vlab(k) for k in bc['primary_unstable'])})" if bc["primary_unstable"] else "")
          + ("; на решение это не влияет — интервал t у всех содержит нуль." if vc["ci_t_excludes_0"] == 0 else "."), ""]
    sc, an = res["sign_check"], res["anchor_check"]
    L += ["## Знак наклона и средний оптимизм (`sign_check`, `anchor_check`)", "",
          f"Знак наклона на всех точках — точечная оценка. Ниже — подбор без машин класса охлаждения K (L1: "
          f"{', '.join(sc['L1']['class_K_names'])}; L1raw: {', '.join(sc['L1raw']['class_K_names'])}) и наклон, если выбросить любую "
          f"одну точку. «Знак задают машины класса K» — без них интервал t содержит нуль, а наклон по модулю меньше половины.", "",
          "| цепочка | признак (наклон в) | b, все точки | без класса K: n | b | интервал t | интервал бутстрепа | без одной точки: b от…до | знак задают машины класса K |",
          "|---|---|---:|---:|---:|---|---|---|---|"]
    for c in CHAINS:
        for f in FEATS:
            x = sc[c]["by_feat"][f]
            k = x["no_class_K"]
            d = FD[f]
            L.append(f"| {c} | {f} ({FEAT_UNIT[f]}) | {_n(x['b_all'], d)} | {k['n']} | {_n(k['b'], d)} | {_iv(k['ci_t'], d)} | "
                     f"{_iv(k['ci_boot'], d)} | {_iv(x['jackknife_range'], d)} | {'да' if x['sign_set_by_class_K'] else 'нет'} |")
    npt = {sc[c]["by_feat"][f]["pairs_tested"] for c in CHAINS for f in FEATS}
    sgl = [(c, f, i) for c in CHAINS for f in FEATS for i in sc[c]["by_feat"][f]["singles_setting_sign"]]
    oth = any(not q["class_K_pair"] for c in CHAINS for f in FEATS for q in sc[c]["by_feat"][f]["pairs_setting_sign"])
    L += ["", f"Перебор всех пар точек ({', '.join(str(v) for v in sorted(npt))} на признак; "
          "`sign_check.<цепочка>.by_feat.<признак>.pairs_setting_sign`): тому же правилу отвечают пары ниже — "
          + ("не только пара класса K; " if oth else "только пара класса K; ")
          + ("ни одна точка поодиночке правилу не отвечает. " if not sgl else
             f"поодиночке правилу отвечают: {', '.join(f'{c} {f} {i}' for c, f, i in sgl)}. ")
          + "Группировка по классу K и перебор пар выбраны после взгляда на данные — справочно.", "",
          "| цепочка | признак (наклон в) | без пары | n | b | интервал t | пара класса K |", "|---|---|---|---:|---:|---|---|"]
    for c in CHAINS:
        for f in FEATS:
            for q in sc[c]["by_feat"][f]["pairs_setting_sign"]:
                L.append(f"| {c} | {f} ({FEAT_UNIT[f]}) | {' и '.join(q['names'])} | {q['n']} | {_n(q['b'], FD[f])} | "
                         f"{_iv(q['ci_t'], FD[f])} | {'да' if q['class_K_pair'] else 'нет'} |")
    zc = an["zero_credit"]
    tg = _n(an["target_eta_p"], 3, False)
    L += ["", f"Средний оптимизм против высоты. Высота нулевой надбавки — высота последней ступени, при которой цепочка на Taurus 60 GS "
          f"даёт политропный КПД турбины с привязкой, равный КПД опорной ступени привязки {tg} (`physical.chains.<цепочка>.zero_credit`: "
          "скан по k, интерполяция, проверочный расчёт): "
          + " и ".join(f"{_n(zc[c]['H_mm'], 1, False)} мм ({c}; в проверочном расчёте η_p {_n(zc[c]['check_eta_p'], 4, False)})"
                       for c in CHAINS)
          + " — оценка модели для геометрии Taurus 60 GS (у других машин ψ, Dm и число ступеней другие). Опорная ступень привязки "
          f"({_n(an['H_anchor_mm'], 1, False)} мм) нулевой надбавкой не является: с последней ступенью этой высоты модель на "
          "Taurus 60 GS даёт η_p " + " / ".join(_n(zc[c]["eta_p_at_anchor_H"], 3, False) for c in CHAINS)
          + " (L1 / L1raw), и ошибка меняется на " + " / ".join(_n(zc[c]["delta_at_anchor_H_pp"]) for c in CHAINS)
          + f" п. п. к k = 1: у турбины Taurus 60 GS число ступеней {len(zc['L1']['H3_stages_mm_at_anchor_H'])}, выходная высота по ступеням "
          + " / ".join(_n(h, 1, False) for h in zc["L1"]["H3_stages_mm_at_anchor_H"]) + " мм (L1), средняя потеря на радиальный "
          f"зазор {_n(zc['L1']['d_eta_tc_mean_at_anchor_H'], 4, False)} против {_n(an['anchor_d_eta_tc'], 4, False)} у опорной "
          f"ступени ({an['anchor_src']}; зазор k = max(0,4 мм, 0,001·(Dm + H)) зависит и от Dm). Ниже — значение прямой "
          f"подбора у высоты нулевой надбавки и его {pc} % интервал по t (интервал среднего). При гипотезе «весь средний оптимизм — "
          "ложная надбавка модели за высоту» (и верной привязке) ожидаемая ошибка там — нуль; у самого Taurus 60 GS ошибка цепочки "
          "в этой точке — " + " / ".join(_n(zc[c]["d_eta_t60_pp"]) for c in CHAINS) + " п. п. (L1 / L1raw, интерполяция скана).", "",
          "| цепочка | признак | выборка | n | средняя ошибка, п. п. | признак точек: от…до / нулевой надбавки | ошибка у высоты нулевой надбавки, п. п. (95 %) | против нуля |",
          "|---|---|---|---:|---:|---|---|---|"]
    for c in CHAINS:
        for f in ANCHOR_FEATS:
            for s, lab in (("all", "все"), ("no_max_abs", "без " + T["dropped_name"]), ("no_class_K", "без класса K")):
                x = an["chains"][c][f][s]
                d = 1 if f == "H_mm" else 2
                L.append(f"| {c} | {f} | {lab} | {x['n']} | {_n(x['y_mean'])} | {_n(x['x_min'], d, False)}…{_n(x['x_max'], d, False)} / "
                         f"{_n(x['x0'], d, False)} | {_n(x['pred'])} ({_iv(x['ci_t'])}) | {_vs0(x['ci_t'])} |")
    L.append("")
    dv = [res["physical"]["chains"][c]["modes"]["zweifel"]["H_dev_vs_kH"] for c in CHAINS]
    tg = _n(res["physical"]["target_eta_p"], 3, False)
    L += ["## Своя чувствительность модели к высоте: Taurus 60 GS (`physical`)", "",
          "Цепочка L04 с расходом через модель турбины ×k: высота лопаток ≈ ×k при тех же Dm, U, n, ψ, φ; класс охлаждения — основного "
          "решения; T41 — под паспортную мощность, поэтому достигнутая высота (столбец H) отличается от k·H(k = 1) на "
          f"{_n(min(v[0] for v in dv) * 100, 1)}…{_n(max(v[1] for v in dv) * 100, 1)} % (тем больше, чем меньше k). «Цвейфель» — "
          "число лопаток при H/b 1,3 (путь цепочки); «прежние лопатки» — число лопаток основного решения (удлинение падает вместе "
          "с высотой).", ""]
    for c in CHAINS:
        P = res["physical"]["chains"][c]
        L += [f"**{c}** (основное решение воспроизводит итог L04: {'да' if P['reproduces_stored'] else 'нет'}, ошибка "
              f"{_n(P['base_d_eta_pp'])} п. п.; класс {P['cool']}).", "",
              "| k | H, мм | H/Dm | КПД турбины (Цвейфель) | средняя потеря на зазор | ошибка, п. п. | к k = 1, п. п. | к k = 1, прежние лопатки, п. п. |",
              "|---:|---:|---:|---:|---:|---:|---:|---:|"]
        zw = P["modes"]["zweifel"]["points"]
        fz = {p["k"]: p for p in P["modes"]["fixed_z"]["points"]}
        for p in zw:
            q = fz.get(p["k"], {})
            L.append(f"| {_n(p['k'], 3, False)} | {_n(p['H_last_mm'], 1, False)} | {_n(p['H_Dm'], 3, False)} | "
                     f"{_n(p['eta_turb'], 4, False)} | {_n(p['d_eta_tc_mean'], 4, False)} | {_n(p['d_eta_pp'])} | "
                     f"{_n(p['delta_vs_k1_pp'])} | {_n(q['delta_vs_k1_pp']) if q.get('status') == 'ok' else 'нет решения'} |")
        sc_ = P["modes"]["zweifel"]["secant"]
        z = P["zero_credit"]
        L += ["", "Высоты-цели (k подобран под высоту, `modes.zweifel.secant`):", "",
              "| высота-цель | H цели, мм | k | расчётов цепочки | H достигнута, мм | H по ступеням, мм | η_p с привязкой | средняя потеря на зазор | ошибка к k = 1, п. п. |",
              "|---|---:|---:|---:|---:|---|---:|---:|---:|"]
        L += [f"| {HLAB[lab]} | {_n(x['H_target_mm'], 2, False)} | {_n(x['k'], 4, False)} | {x['iterations']} | "
              f"{_n(x['H_reached_mm'], 2, False)} | {' / '.join(_n(h, 1, False) for h in x['H3_stages_mm'])} | {_n(x['eta_p'], 4, False)} | "
              f"{_n(x['d_eta_tc_mean'], 4, False)} | {_n(x['delta_pp'])} |" for lab, x in sc_.items()]
        L += ["",
              f"Высота нулевой надбавки (`zero_credit`): η_p турбины с привязкой против КПД привязки {tg} по скану k.", "",
              "| k | H, мм | η_p с привязкой | η_p модели | ошибка, п. п. |", "|---:|---:|---:|---:|---:|"]
        L += [f"| {_n(q['k'], 3, False)} | {_n(q['H_last_mm'], 2, False)} | {_n(q['eta_p'], 5, False)} | {_n(q['eta_p_model'], 5, False)} | "
              f"{_n(q['d_eta_pp'])} |" for q in z["points"]]
        L += ["", f"Интерполяция между k {_n(z['bracket_k'][0], 3, False)} и {_n(z['bracket_k'][1], 3, False)}: H "
              f"{_n(z['H_mm'], 2, False)} мм (ln H {_n(z['lnH'], 3, False)}, H/Dm {_n(z['H_Dm'], 3, False)}), k {_n(z['k'], 4, False)}, ошибка "
              f"Taurus 60 GS {_n(z['d_eta_pp'])} п. п. (к k = 1 {_n(z['delta_vs_k1_pp'])}); расчёт цепочки в этом k: H "
              f"{_n(z['check']['H_last_mm'], 2, False)} мм, η_p {_n(z['check']['eta_p'], 5, False)} (отклонение от {tg} — "
              f"{_n(z['check']['eta_p_minus_target'] * 1e4, 2)}·10⁻⁴), ошибка {_n(z['check']['d_eta_pp'])} п. п.; |η_p − η_p модели − "
              f"AX_SHIFT| в скане {'меньше 10⁻⁹' if z['eta_p_minus_model_minus_shift_max'] < 1e-9 else _n(z['eta_p_minus_model_minus_shift_max'], 6, False)}.", ""]
    sg = {c: res["physical"]["chains"][c]["modes"]["zweifel"]["secant"]["kv3_gg_H"] for c in CHAINS}
    pv = res["physical_vs_fit"]["L1"]["lnH"]
    L += ["Собственный наклон модели S (секущая от k = 1 до точки высоты ГГ KV-3, по достигнутым признакам, путь цепочки) против "
          "подобранного b (`physical_vs_fit`). При гипотезе «надбавка модели за высоту ложна» ожидается b = S; настоящая "
          "чувствительность, совместимая с паспортами, — S − b по интервалу t (оценка: наклон между машинами принят равным наклону на "
          f"одной машине). Точка высоты ГГ KV-3 ({_n(sg['L1']['H_target_mm'], 1, False)} мм) посчитана при k, подобранном под эту "
          f"высоту: k {' / '.join(_n(sg[c]['k'], 4, False) for c in CHAINS)}, ошибка меняется на "
          f"{' / '.join(_n(sg[c]['delta_pp']) for c in CHAINS)} п. п. (L1 / L1raw). L1, ln H: интервал на "
          f"{F['L1']['d_eta'][PRIMARY_DEF]['lnH']['all']['n']} точках {RULES_OUT[(pv['all']['zero_inside_ci_t'], pv['all']['S_inside_ci_t'])]}; "
          f"без {T['dropped_name']} — {RULES_OUT[(pv['no_max_abs']['zero_inside_ci_t'], pv['no_max_abs']['S_inside_ci_t'])]} (точка "
          "выброшена после подбора).", "",
          f"| цепочка | признак | S модели | b, все точки ({pc} %) | S внутри | b, без {T['dropped_name']} | S внутри | настоящая чувствительность (все / без) |",
          "|---|---|---:|---|---|---|---|---|"]
    for c in CHAINS:
        for f in FEATS:
            p = res["physical_vs_fit"][c][f]
            d = FD[f]
            L.append(f"| {c} | {f} | {_n(p['S_model'], d)} | {_n(p['all']['b'], d)} ({_iv(p['all']['ci_t'], d)}) | "
                     f"{'да' if p['all']['S_inside_ci_t'] else 'нет'} | {_n(p['no_max_abs']['b'], d)} ({_iv(p['no_max_abs']['ci_t'], d)}) | "
                     f"{'да' if p['no_max_abs']['S_inside_ci_t'] else 'нет'} | {_iv(p['all']['true_sensitivity_ci'], d)} / "
                     f"{_iv(p['no_max_abs']['true_sensitivity_ci'], d)} |")
    A = res["apply_claim"]
    L += ["", "## KV-3 минус Taurus 60 GS той же моделью (`apply_claim`)", "",
          f"Разность L04 (`inputs_l04.like_for_like_pp`) и её изменение от поправки −b·(f_KV3 − f_T60) (подбор по всем точкам; "
          f"интервал — {pc} % t, в скобках — без {T['dropped_name']}). Признак — среднее по работе турбин. "
          f"{'Поправка не применяется (не поддержана) — итоговая разность равна разности L04.' if not any(A[k]['applied'] for k in A) else ''}", "",
          "| запись KV-3 | цепочка | разность L04, п. п. | признак | KV-3 / Taurus 60 GS | изменение по точечному b | по интервалу | без точки: точечный b / интервал | если надбавка модели ложна (−S·Δf) | итог, п. п. |",
          "|---|---|---:|---|---|---:|---|---|---:|---:|"]
    for rec, r in A.items():
        for f in FEATS:
            x = r["by_def"][PRIMARY_DEF][f]
            d = 3 if f == "H_Dm" else 2
            L.append(f"| {rec} | {r['chain']} | {_n(r['published_pp'])} | {f} | {_n(r['kv3_feat'][PRIMARY_DEF][f], d, False)} / "
                     f"{_n(r['t60_feat'][PRIMARY_DEF][f], d, False)} | {_n(x['change_point_pp'])} | {_iv(x['change_ci_t_pp'])} | "
                     f"{_n(x['change_point_no_max_abs_pp'])} / {_iv(x['change_ci_t_no_max_abs_pp'])} | "
                     f"{_n(x['change_if_height_credit_spurious_pp'])} | {_n(r['corrected_pp'])} |")
    c = A["calibrated"]
    L += ["", "Если признак — только турбина ГГ (`by_def.gg`) или только последняя ступень (`by_def.exit`), изменение по точечному b "
          "(ln H, calibrated): " + f"{_n(c['by_def']['gg']['lnH']['change_point_pp'])} (интервал {_iv(c['by_def']['gg']['lnH']['change_ci_t_pp'])}) "
          f"и {_n(c['by_def']['exit']['lnH']['change_point_pp'])} ({_iv(c['by_def']['exit']['lnH']['change_ci_t_pp'])}) п. п.; "
          f"высота ГГ KV-3 {_n(c['kv3_feat']['gg']['H_mm'], 1, False)} мм, последней ступени СТ "
          f"{_n(c['kv3_feat']['exit']['H_mm'], 1, False)} мм, у Taurus 60 GS — {_n(c['t60_feat']['gg']['H_mm'], 1, False)} мм "
          f"(привязка уровня 1 — опорная ступень с выходной высотой {_n(res['inputs_l04']['l1_anchor_H3_mm'], 1, False)} мм).", ""]
    dr = next(r for r in T["rows"] if r["id"] == T["dropped"])
    fam = dr["model"]
    fx = [e for e in T["excluded"] if e["model"] == fam]
    rd = F["L1"]["d_eta"][PRIMARY_DEF]["lnH"]["all"]
    if fx:
        L += [f"С {fam} разности той же моделью нет: {' и '.join(e['name'] for e in fx)} уровнем 1 не решены "
              f"({'; '.join(sorted({e['reason']['L1'] for e in fx}))}), а {T['dropped_name']} — "
              f"{'генераторная установка' if dr['generator'] else 'механический привод (мощность на валу, не на клеммах)'}; как точка "
              f"ошибки (ψ ГГ {_n(dr['L1']['psi_gg'], 2, False)}, M2 {_n(dr['L1']['M2_max'], 2, False)}) она задаёт разброс модели L04 "
              f"(ско {_n(res['inputs_l04']['sd']['calibrated'], 2, False)} / {_n(res['inputs_l04']['sd']['raw'], 2, False)}, без неё "
              f"{_n(res['inputs_l04']['sd_wo']['calibrated'], 2, False)} / {_n(res['inputs_l04']['sd_wo']['raw'], 2, False)}), и высота "
              f"его не снимает: остаток перекрёстной проверки {_n(rd['loo_resid'][T['dropped']])} п. п. с поправкой на высоту и "
              f"{_n(rd['loo_resid_null'][T['dropped']])} без неё (L1, ln H, все точки).", ""]
    W = res["whatif_sd"]
    L += [f"Ско ошибки модели после поправки по точечному b (справочно, `whatif_sd`; выборка independent / без {T['dropped_name']}). "
          "Поправка подобрана на тех же точках, поэтому это нижняя оценка; честная мера — ско перекрёстной проверки выше.", "",
          "| запись | признак | ско L04, п. п. | после поправки, п. п. |", "|---|---|---|---|"]
    for rec in ("calibrated", "raw"):
        for f in FEATS:
            x = W[rec][f]
            L.append(f"| {rec} | {f} | {_n(x['published_sd_pp'], 2, False)} / {_n(x['published_sd_without_max_abs_pp'], 2, False)} | "
                     f"{_n(x['sd_independent_pp'], 2, False)} / {_n(x['sd_without_max_abs_pp'], 2, False)} |")
    R = res["ranking"]
    C = res["candidates"]
    L += ["", "## Ранжирование кандидатов уровня 1 KV-3 (`ranking`)", "",
          f"Допустимые варианты слияния L1 v3.5: {C['n']}, точка каждого пересчитана `funnel_l1.solve_l1`, наибольшее расхождение КПД на "
          f"клеммах с CSV — {_n(C['max_abs_eta_el_mismatch'], 4, False)} п. п. Поправка {'не применяется' if R['selected'] is None else R['selected']}: "
          f"места не меняются. Справочно — что сделал бы наклон L1 (все точки) по точечной оценке и по краям {pc} % интервала t. "
          "Поправка варианта −b·s_ax·(f̄_ax − x_ref); x_ref — средний признак подбора (основное: в среднем по паспортам поправка "
          "нулевая; H " + _n(R["x_ref"]["passport_mean"]["H_mm"], 1, False) + " мм, ln H " + _n(R["x_ref"]["passport_mean"]["lnH"], 3, False)
          + ", H/Dm " + _n(R["x_ref"]["passport_mean"]["H_Dm"], 3, False) + ") и справочно — признак высоты нулевой надбавки L1 (H "
          + _n(R["x_ref"]["zero_credit"]["H_mm"], 1, False) + " мм, ln H " + _n(R["x_ref"]["zero_credit"]["lnH"], 3, False) + ", H/Dm "
          + _n(R["x_ref"]["zero_credit"]["H_Dm"], 3, False) + "). У чисто осевых вариантов x_ref даёт всем один сдвиг и мест не "
          "меняет; от него зависят места вариантов с радиальной турбиной ГГ (доля осевой работы s_ax < 1) — их больше до правила "
          "ресурса.", "",
          f"| популяция | признак | наклон | x_ref | диапазон поправки, п. п. | из {TOP_N} лучших: сдвиг больше {RANK_SHIFT} мест | выбыли | место хуже / лучше | наибольший сдвиг |",
          "|---|---|---|---|---|---:|---:|---|---:|"]
    for pn, P in R["populations"].items():
        lab = f"{'после правила ресурса' if pn == 'eligible_after_life' else 'до правила ресурса'} ({P['n']}, радиальная ГГ — {P['n_radial_gg']})"
        a = P["applied"]
        L.append(f"| {lab} | — | поправка не поддержана | — | {_iv(a['corr_range_pp'])} | {a['moved_gt']} | {a['left_top']} | "
                 f"{a['worse']} / {a['better']} | {a['max_abs_shift']} |")
        for f in FEATS:
            for k in ("point", "ci_t_lo", "ci_t_hi"):
                for key, xl in (("whatif", "средний паспортов"), ("whatif_zero_credit", "нулевая надбавка")):
                    x = P[key][f][k]
                    L.append(f"| {lab} | {f} | {_n(x['b'], FD[f])} ({KLAB[k]}) | {xl} | "
                             f"{_iv(x['corr_range_pp'])} | {x['moved_gt']} | {x['left_top']} | {x['worse']} / {x['better']} | {x['max_abs_shift']} |")
    L += ["", "## Чего здесь нет", "",
          "- Настоящей геометрии серийных турбин: высоты, хорды и зазоры по модели уровня 1 — оценка; признак — по последней ступени "
          "каждой турбины (в итоге L04 нет высот прочих ступеней). Нужна геометрия проточной части одной серийной турбины — нужен эксперимент "
          "(обмер или данные изготовителя).",
          "- Радиальных турбин в выборке паспортов нет: у вариантов с радиальной турбиной ГГ её доля работы без поправки.",
          "- Наклон между машинами принят равным наклону на одной машине (физическая проверка) — оценка; у машин с длинными и короткими "
          "лопатками различаются и другие свойства (класс охлаждения, ψ, число Маха, устройство ядра).",
          "- Признаков и выборок много; правило поправки задано до подбора и смотрит только на основной признак — число вариантов, где "
          "интервал не содержит нуля, показано выше. Выборки без точки с наибольшей ошибкой и без машин класса K, перебор пар точек "
          "и второй x_ref ранжирования выбраны после взгляда на данные — справочно.",
          f"- Проверка среднего оптимизма у высоты нулевой надбавки опирается на привязку уровня 1 (КПД опорной ступени "
          f"{_n(res['inputs_l04']['l1_anchor_target'], 3, False)} при ψ 1,2) и на геометрию Taurus 60 GS: неверная привязка сдвигает "
          "всю прямую, у других машин высота нулевой надбавки другая — оценка, нужен эксперимент (КПД серийной ступени с известной "
          "геометрией).", ""]
    return "\n".join(L)


def clean(o):
    """числа numpy (np.float64, np.bool_, np.int64) -> встроенные типы для JSON"""
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if type(o).__module__ == "numpy":
        return o.item()
    return o


def write(res, out=OUT, md_path=MD):
    tmp = out + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(clean(res), fh, ensure_ascii=False, indent=1)
        fh.write("\n")
    os.replace(tmp, out)
    write_md(load(out), md_path)


def write_md(res, md_path=MD):
    with open(md_path, "w", encoding="utf-8") as fh:
        fh.write(md(res))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--md", default=MD)
    ap.add_argument("--md-only", action="store_true", help="только md из готового JSON")
    ap.add_argument("--reuse-candidates", action="store_true",
                    help="варианты уровня 1 - из готового JSON (без пересчёта solve_l1; для проверки правок подбора)")
    a = ap.parse_args(argv)
    if a.md_only:
        write_md(load(a.out), a.md)
        return
    fc = load(a.out)["candidates"]["list"] if a.reuse_candidates else None
    res = build(fc)
    write(res, a.out, a.md)
    d = res["decision"]
    print(f"L1: {d['L1']['text']}; L1raw: {d['L1raw']['text']}; точек {res['table']['n']}, вариантов {res['candidates']['n']}")


if __name__ == "__main__":
    main()
