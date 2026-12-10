#!/usr/bin/env python3
"""Калибровка запирания входа колеса (impeller.CHOKE_B, CHOKE_TOL, CHOKE_MODEL) по расчётам SU2 v3.2 (сочетание c06, сетка bl, зазор 0).

Запирание SU2:
  * линии частоты пробы L3 (routes/gtu/funnel/aws/l3_v3/l3_v3_probe_results.json, прогон 20261206T140807Z-0199): плато расхода -
    точки подряд от наименьшей доли давления, расход которых отстаёт от наибольшего меньше PLATEAU_REL; колесо заперто, если в
    плато не меньше PLATEAU_MIN точек; запирание - медиана плато (вердикт точки не важен: на плато расход совпадает до 1e-5);
  * одиночные точки 0,75 KV-3 ступени 1 и core130 (сетка coarse прогона 8bd7, то же сочетание c06) - косвенно: в переборе 7edd при
    той же доле расход по сочетаниям (схемы, модели турбулентности, рампы) разнится меньше SPREAD_M_MAX при разбросе π больше
    SPREAD_PR_MIN (вертикальная линия); расход - c06 8bd7 coarse, рядом medium.
Модель: m_geo по сечениям входа - impeller.Impeller.throat/choke (main - горло входа, split - у кромки полулопатки; M = 1 по
всему сечению, газ SU2); колёса строятся как в SU2: L3 - аргументы l3_line.impeller_argv (зазор 0), KV-3 и core130 -
bl_build.case_build_args (зазор 0).
Гипотезы (HYPOTHESES): какое сечение запирает и с каким загромождением B; подгонка - по колёсам пробы (role fit, прямое
запирание), проверка - колёса вне подгонки и скользящий контроль по всем (параметры без колеса -> ошибка его предсказания).
Выбор - наименьшая ошибка скользящего контроля на колёсах с плато; при равенстве до CHOICE_TIE - осторожнее (ниже среднее
предсказание). Плюс то, что уровень 1 думает о горле (meanline_l1: условное горло при M 0,8 на среднем радиусе - запас 1,038
по построению) и второй способ для горла входа (классическая формула в плоскости кромки).

  python3 choke_calibration.py            # пишет choke_calibration.json
  python3 choke_calibration.py --check    # сверка с файлом (код 1 - расхождение)
"""
import argparse
import hashlib
import json
import math
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
GTU = os.path.join(REPO, "routes", "gtu")
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import impeller as I  # noqa: E402

OUT = os.path.join(HERE, "choke_calibration.json")
PROBE = "routes/gtu/funnel/aws/l3_v3/l3_v3_probe_results.json"
MEDIUM = "routes/gtu/platform/su2/aws/su2_grid_medium_20261204T184603Z-8bd7.json"
FACT = "routes/gtu/platform/su2/aws/su2_factorial_v3_20261204T031346Z-7edd.json"
PLATEAU_REL = 1e-3      # точка на плато: расход не меньше (1 - 1e-3) наибольшего
PLATEAU_MIN = 3         # заперто: на плато не меньше 3 точек подряд от наименьшей доли давления
SPREAD_M_MAX = 0.005    # косвенно заперто: разброс расхода по сочетаниям 7edd < 0,5 % ...
SPREAD_PR_MIN = 0.02    # ... при разбросе π > 2 %
COMBO = "c06"
SECTIONS = ("main", "split")
# гипотеза -> (сечения, как берутся B); запирание - наименьшее по сечениям гипотезы (1 - B) m_geo
HYPOTHESES = {
    "main": "горло входа; B = 1 - среднее (запирание SU2 / m_geo горла) по колёсам подгонки",
    "split": "сечение у кромки полулопатки (два подканала); B = 1 - среднее (запирание SU2 / m_geo сечения)",
    "min_sep": "наименьшее из двух сечений; B каждого - своя подгонка (как будто оно запирает все колёса подгонки)",
    "min": ("наименьшее из двух сечений; B полулопатки - подгонка (как split); B горла входа - наибольшее, при котором горло "
            "пропускает запирание SU2 всех колёс подгонки: 1 - наибольшее (запирание SU2 / m_geo горла) - их запирает не горло"),
}
CHOICE_TIE = 1e-3       # равенство гипотез по скользящему контролю на колёсах с плато - до 0,1 п. п.


def _p(rel):
    return os.path.join(REPO, rel)


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def plateau(line):
    """плато расхода линии частоты: точки подряд от наименьшей доли с расходом >= (1 - PLATEAU_REL) наибольшего"""
    pts = sorted((r for r in line if isinstance(r.get("m_wheel"), (int, float)) and math.isfinite(r["m_wheel"])),
                 key=lambda r: r["pfrac"])
    if not pts:
        return []
    mmax = max(r["m_wheel"] for r in pts)
    out = []
    for r in pts:
        if r["m_wheel"] < (1 - PLATEAU_REL) * mmax:
            break
        out.append(r)
    return out


def l3_impeller(st, **extra):
    """колесо уровня 3 так же, как l3_line.impeller_argv: аргументы ступени (с incidence, если задан), зазор 0; extra - прочие
    параметры Impeller (choke_margin - правило запаса по запиранию, make_jobs_l23.l3_choke_cases)"""
    a = st["args"]
    over = dict(Z=int(a["z"]), b2=a["b2"], beta2b=a["beta2b"], D1s=a["d1s"], nu=a["nu"], gap=0.0, **extra)
    if a.get("incidence") is not None:
        over["incidence"] = float(a["incidence"])
    if a.get("no_splitters"):
        over["splitters"] = False
    if a.get("double_sided"):
        over["double_sided"] = True
    return I.Impeller(m=a["m"], PR=a["pr"], rpm=a["rpm"], D2=a["d2"], T01=a["t01"], p01=a["p01"], **over)


def bl_impeller(case):
    """KV-3 ступень 1 и core130 так же, как сетка bl перебора v3 (bl_build.case_build_args, зазор 0)"""
    import bl_build as B
    name, kw = B.case_build_args(case)
    if name == "core130":
        return I.Impeller(**I.case_inputs("core130"), gap=0.0)
    kw = dict(kw, gap=0.0)
    return I.Impeller(**kw)


def l1_notional(st):
    """условное горло уровня 1 (meanline_l1.cc_stage): площадь при относительном M 0,8 на среднем радиусе входа - запас по
    запиранию flux(1)/flux(0,8) по построению; сравнение с геометрическим горлом одной стороны"""
    sys.path.insert(0, os.path.join(GTU, "funnel"))
    import meanline_l1 as ML
    a = st["args"]
    ms = a["m"] / (2 if a.get("double_sided") else 1)
    ind = ML.inducer(a["t01"], a["p01"], ms, a["rpm"], a["nu"])
    E, R = ML._E(), ML._E().RA
    W1 = math.hypot(ind["c1"], a["rpm"] * math.pi / 30 * ind["r1"])
    T0r = E.T_h(E.h(ind["T1"]) + 0.5 * W1 * W1)
    p0r = ind["p1"] * math.exp((E.s0(T0r) - E.s0(ind["T1"])) / R)
    return dict(A_th_side_m2=ms / ML.flux_M(T0r, p0r, ML.A["m_thd"]), M_th=ML.A["m_thd"],
                margin=ML.flux_M(T0r, p0r, 1.0) / ML.flux_M(T0r, p0r, ML.A["m_thd"]), D1t_m=ind["D1t"])


def throat_simple(imp, n=61):
    """второй способ (классический): горло в плоскости входной кромки Z x интеграл ((2 pi r / Z) cos beta_b - t) dr от втулки до
    периферии, t - полная толщина, tg beta_b = r x (линейно по высоте dtheta/dz кромок втулки и периферии); M = 1 - gstar(r)"""
    d, p = imp.d1, imp.p
    Z = int(p["Z"])
    rr = [d["r1h"] + (d["r1s"] - d["r1h"]) * k / n for k in range(n + 1)]
    kh, ks = math.tan(math.radians(d["beta1h"])) / d["r1h"], math.tan(math.radians(d["beta1s"])) / d["r1s"]
    A = mg = 0.0
    for r0, r1 in zip(rr, rr[1:]):
        r = 0.5 * (r0 + r1)
        s = (r - d["r1h"]) / (d["r1s"] - d["r1h"])
        tb = r * (kh * (1 - s) + ks * s)
        w = 2 * math.pi * r / Z / math.sqrt(1 + tb * tb) - (p["t_hub"] + (p["t_tip"] - p["t_hub"]) * s) * d["D2"]
        A += Z * w * (r1 - r0)
        mg += Z * w * (r1 - r0) * float(imp.gstar(r))
    sides = 2 if d["double_sided"] else 1
    return dict(A_side_m2=A, m_geo=mg * sides)


def _fit_stats(use, key, fit):
    """второй способ для горла входа: B по колёсам fit и скользящий контроль по всем; ratio = запирание SU2 / m_geo способа key"""
    r = {k: w["m_su2"] / w[key] for k, w in use.items()}
    b = 1 - statistics.fmean(r[k] for k in fit)
    loo = {k: (statistics.fmean(r[x] for x in use if x != k)) / r[k] - 1 for k in use}
    return dict(B_raw=b, residual={k: (1 - b) / r[k] - 1 for k in use}, residual_loo=loo,
                max_abs_residual_loo=max(abs(x) for x in loo.values()))


def hyp_fit(h, geo, y, ks):
    """B сечений гипотезы h по колёсам ks: geo[k][сечение] - m_geo, y[k] - запирание SU2"""
    r = {sec: [y[k] / geo[k][sec] for k in ks] for sec in SECTIONS}
    if h in SECTIONS:
        return {h: 1 - statistics.fmean(r[h])}
    if h == "min_sep":
        return {sec: 1 - statistics.fmean(r[sec]) for sec in SECTIONS}
    if h == "min":
        return dict(main=1 - max(r["main"]), split=1 - statistics.fmean(r["split"]))
    raise KeyError(h)


def hyp_pred(B, g):
    """запирание по гипотезе: наименьшее (1 - B) m_geo по сечениям B; -> (расход, сечение)"""
    v = {sec: (1 - b) * g[sec] for sec, b in B.items()}
    lim = min(v, key=v.get)
    return v[lim], lim


def hypotheses(geo, y, fit):
    """сравнение гипотез: подгонка по fit, ошибки по всем колёсам, скользящий контроль (параметры без колеса), выбор"""
    out = {}
    for h, text in HYPOTHESES.items():
        B = hyp_fit(h, geo, y, fit)
        res = {k: hyp_pred(B, geo[k])[0] / y[k] - 1 for k in geo}
        loo = {}
        for k in geo:
            loo[k] = hyp_pred(hyp_fit(h, geo, y, [x for x in geo if x != k]), geo[k])[0] / y[k] - 1
        rec = dict(text=text, B_raw=B, residual=res, limit={k: hyp_pred(B, geo[k])[1] for k in geo}, residual_loo=loo,
                   max_abs_residual_fit=max(abs(res[k]) for k in fit), max_abs_residual_loo_fit=max(abs(loo[k]) for k in fit),
                   max_abs_residual_loo=max(abs(x) for x in loo.values()), mean_residual=statistics.fmean(res.values()))
        if h in SECTIONS:
            rr = [y[k] / geo[k][h] for k in fit]
            rec["ratio_spread_fit"] = (max(rr) - min(rr)) / max(rr)
        out[h] = rec
    best = min(r["max_abs_residual_loo_fit"] for r in out.values())
    cands = [h for h, r in out.items() if r["max_abs_residual_loo_fit"] <= best + CHOICE_TIE]
    pick = min(cands, key=lambda h: out[h]["mean_residual"])
    rule = (f"наименьшая |ошибка| скользящего контроля на колёсах с плато ({', '.join(fit)}); при равенстве до "
            f"{CHOICE_TIE * 100:.1f} п. п. - осторожнее: ниже средняя ошибка (предсказание запирания) по всем колёсам")
    why = "; ".join(f"{h}: плато {out[h]['max_abs_residual_loo_fit'] * 100:.2f} %, все {out[h]['max_abs_residual_loo'] * 100:.2f} %, "
                    f"средняя {out[h]['mean_residual'] * 100:+.2f} %" for h in out)
    return out, dict(hypothesis=pick, candidates=cands, rule=rule, scores=why)


def collect():
    pr = json.load(open(_p(PROBE), encoding="utf-8"))
    cases_rel = pr["cases"]
    if sha256(_p(cases_rel)) != pr["cases_sha256"]:
        raise SystemExit(f"{cases_rel}: sha256 не тот, на котором считалась проба")
    cases = json.load(open(_p(cases_rel), encoding="utf-8"))
    stages = {s["id"]: s for v in cases["variants"] for s in v["stages"]}
    wheels = {}
    for sid, w in sorted(pr["wheels"].items()):
        pl = plateau(w["line"]["line"])
        if len(pl) < PLATEAU_MIN:
            wheels[sid] = dict(role="not_choked", plateau_points=len(pl))
            continue
        st = stages[sid]
        imp = l3_impeller(st)
        wheels[sid] = dict(role="fit", source=PROBE, m_1d=st["args"]["m"], m_su2=statistics.median(r["m_wheel"] for r in pl),
                           evidence=dict(kind="линия частоты: плато расхода", plateau_pfracs=[r["pfrac"] for r in pl],
                                         plateau_verdicts=[r["verdict"] for r in pl],
                                         plateau_spread_rel=(max(r["m_wheel"] for r in pl) - min(r["m_wheel"] for r in pl))
                                         / max(r["m_wheel"] for r in pl)),
                           M1s_rel=imp.d1["M1s_rel"], l1=l1_notional(st), _imp=imp)
    med = json.load(open(_p(MEDIUM), encoding="utf-8"))
    fact = json.load(open(_p(FACT), encoding="utf-8"))
    if med["combo"] != COMBO:
        raise SystemExit(f"{MEDIUM}: сочетание {med['combo']}, нужно {COMBO}")
    for case in ("kv3_stage1", "core130"):
        imp = bl_impeller(case)
        pts = med["wheels"][case]["points"]
        n = int(imp.p["Z"]) * (2 if imp.d1["double_sided"] else 1)
        rows = [r for r in fact["rows"] if r["wheel"] == case and str(r.get("combo", "")).startswith("c")
                and r.get("verdict_v3") in ("success", "established", "reached_base")]
        ms = [r["values_v3"]["m_in_last"] for r in rows]
        prs = [r["values_v3"]["pr_last"] for r in rows]
        sm, sp = (max(ms) - min(ms)) / max(ms), (max(prs) - min(prs)) / max(prs)
        wheels[case] = dict(role="held_out" if sm < SPREAD_M_MAX and sp > SPREAD_PR_MIN else "not_choked",
                            source=MEDIUM, m_1d=imp.d1["m"], m_su2=pts["coarse"]["m_in_passage"] * n,
                            m_su2_medium=pts["medium"]["m_in_passage"] * n,
                            evidence=dict(kind="одна точка 0,75 - косвенно: разброс по сочетаниям 7edd", rows=len(rows),
                                          combos=sorted({r["combo"] for r in rows}), m_spread_rel=sm, pr_spread_rel=sp,
                                          rule=f"разброс расхода < {SPREAD_M_MAX} при разбросе π > {SPREAD_PR_MIN}"),
                            M1s_rel=imp.d1["M1s_rel"], _imp=imp)
    return pr, wheels


def calibrate():
    pr, wheels = collect()
    use = {k: w for k, w in wheels.items() if w["role"] in ("fit", "held_out")}
    geo = {}
    for k, w in use.items():
        imp = w.pop("_imp")
        ch = imp.choke()
        if set(ch["sections"]) != set(SECTIONS):
            raise SystemExit(f"{k}: сечения {sorted(ch['sections'])} - для калибровки нужны оба (колесо с полулопатками)")
        geo[k] = {sec: ch["sections"][sec]["m_geo"] for sec in SECTIONS}
        w["throat_simple"] = throat_simple(imp)
        w["_m_geo"], w["_m_simple"] = geo[k]["main"], w["throat_simple"]["m_geo"]
        mn, spl = ch["sections"]["main"], ch["sections"]["split"]
        w["throat"] = dict({x: mn[x] for x in ("m_geo", "A_side_m2", "o_hub_mm", "o_mid_mm", "o_tip_mm", "m_le")}, grid=ch["grid"])
        w["split"] = {x: spl[x] for x in ("m_geo", "A_side_m2", "o_mid_mm", "o_mid_sub_mm", "m_split_end", "m_main_end")}
        w["split_over_main_geo"] = geo[k]["split"] / geo[k]["main"]
        w["ratio_su2_geo"] = {sec: w["m_su2"] / geo[k][sec] for sec in SECTIONS}
        w["B_wheel"] = {sec: 1 - w["ratio_su2_geo"][sec] for sec in SECTIONS}
        w["m_1d_over_geo"] = {sec: w["m_1d"] / geo[k][sec] for sec in SECTIONS}
        w["m_su2_over_1d"] = w["m_su2"] / w["m_1d"]
        if "l1" in w:
            w["l1"]["A_geo_over_l1"] = mn["A_side_m2"] / w["l1"]["A_th_side_m2"]
    fit = sorted(k for k, w in use.items() if w["role"] == "fit")
    y = {k: w["m_su2"] for k, w in use.items()}
    hyp, choice = hypotheses(geo, y, fit)
    h = choice["hypothesis"]
    B_raw = hyp[h]["B_raw"]
    B = {sec: round(b, 3) for sec, b in B_raw.items()}
    for k, w in use.items():
        m_ch, lim = hyp_pred(B, geo[k])
        w["pred_margin_1d"] = m_ch / w["m_1d"]
        w["limit"] = lim
        w["residual"] = m_ch / w["m_su2"] - 1
        w["residual_loo"] = hyp[h]["residual_loo"][k]
    max_fit = max(abs(use[k]["residual"]) for k in fit)
    held = sorted(k for k, w in use.items() if w["role"] == "held_out")
    max_held = max((abs(use[k]["residual"]) for k in held), default=None)
    max_loo = hyp[h]["max_abs_residual_loo"]
    tol = math.ceil(max_loo * 1000) / 1000
    methods = {"throat_3d": _fit_stats(use, "_m_geo", fit), "throat_simple": _fit_stats(use, "_m_simple", fit)}
    for w in use.values():
        w.pop("_m_geo"), w.pop("_m_simple")
    return dict(
        about=("Калибровка запирания входа колеса (impeller.CHOKE_B, CHOKE_TOL, CHOKE_MODEL) по SU2 v3.2 (c06, сетка bl, зазор 0): "
               "запирание SU2 / m_geo сечений входа (горло входа и сечение у кромки полулопатки, M = 1, газ SU2), гипотезы о "
               "запирающем сечении и их сравнение. Числа - оценка модели (RANS одного канала, первый порядок, без зазора). "
               "Сгенерировано choke_calibration.py."),
        sources={"probe": dict(path=PROBE, sha256=sha256(_p(PROBE)), cases=pr["cases"], cases_sha256=pr["cases_sha256"],
                               run_id="20261206T140807Z-0199"),
                 "grid_medium": dict(path=MEDIUM, sha256=sha256(_p(MEDIUM)), run_id="20261204T184603Z-8bd7"),
                 "factorial": dict(path=FACT, sha256=sha256(_p(FACT)), run_id="20261204T031346Z-7edd"),
                 "impeller_sha256": sha256(os.path.join(HERE, "impeller.py"))},
        rules=dict(plateau_rel=PLATEAU_REL, plateau_min=PLATEAU_MIN, spread_m_max=SPREAD_M_MAX, spread_pr_min=SPREAD_PR_MIN,
                   fit="B сечений - по гипотезе (hypotheses) по колёсам role fit; B округляется до 0,001",
                   choice=choice["rule"],
                   tol="CHOKE_TOL = наибольшая |ошибка| скользящего контроля выбранной гипотезы по всем колёсам, вверх до 0,001",
                   K=f"правило уровня 3: запирание >= {I.CHOKE_K} x расход ({I.CHOKE_K} >= 1 + CHOKE_TOL)"),
        wheels=wheels,
        hypotheses=hyp,
        choice=choice,
        fit=dict(wheels=fit, hypothesis=h, B_raw=B_raw, B=B, max_abs_residual=max_fit),
        methods=dict(methods, about="второй способ только для горла входа (гипотеза main)",
                     choice=("throat_3d (impeller.throat): скользящий контроль "
                             f"{methods['throat_3d']['max_abs_residual_loo'] * 100:.1f} % против "
                             f"{methods['throat_simple']['max_abs_residual_loo'] * 100:.1f} % у классической формулы "
                             "в плоскости кромки")),
        check=dict(held_out=held, max_abs_residual_held_out=max_held, max_abs_residual_loo=max_loo, tol=tol,
                   constants_match=bool(h == I.CHOKE_MODEL and B == I.CHOKE_B and tol == I.CHOKE_TOL
                                        and I.CHOKE_K >= 1 + tol)),
        constants=dict(CHOKE_MODEL=I.CHOKE_MODEL, CHOKE_B=dict(I.CHOKE_B), CHOKE_TOL=I.CHOKE_TOL, CHOKE_K=I.CHOKE_K,
                       CHOKE_INC_MIN=I.CHOKE_INC_MIN, CHOKE_GRID=list(I.CHOKE_GRID), CHOKE_SPLIT_DM=I.CHOKE_SPLIT_DM,
                       gas=dict(gamma=I.CHOKE_GAMMA, R=I.CHOKE_R)))


def _close(a, b, path=""):
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            return [f"{path}: ключи {sorted(set(a) ^ set(b))}"]
        return [x for k in a for x in _close(a[k], b[k], f"{path}.{k}")]
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [f"{path}: длина {len(a)} != {len(b)}"]
        return [x for i, (u, v) in enumerate(zip(a, b)) for x in _close(u, v, f"{path}[{i}]")]
    if isinstance(a, float) and isinstance(b, (int, float)) and not isinstance(b, bool):
        return [] if math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12) else [f"{path}: {a} != {b}"]
    return [] if a == b else [f"{path}: {a!r} != {b!r}"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="сверить с choke_calibration.json, ничего не писать")
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args(argv)
    doc = json.loads(json.dumps(calibrate(), ensure_ascii=False))
    if a.check:
        old = json.load(open(a.out, encoding="utf-8"))
        bad = _close(doc, old)
        for x in bad[:20]:
            print("расхождение", x)
        print("choke_calibration.json:", "актуален" if not bad else f"устарел ({len(bad)} расхождений)")
        return 1 if bad else 0
    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
        fh.write("\n")
    f, c, hy = doc["fit"], doc["check"], doc["hypotheses"]
    print(f"гипотеза {f['hypothesis']} ({doc['choice']['scores']})")
    print(f"B = {f['B']} (сырое {', '.join(f'{k} {v:.5f}' for k, v in f['B_raw'].items())}, колёса {f['wheels']}); ошибка подгонки "
          f"до {f['max_abs_residual'] * 100:.2f} %, вне подгонки {c['held_out']} до {(c['max_abs_residual_held_out'] or 0) * 100:.2f} %, "
          f"скользящий контроль до {c['max_abs_residual_loo'] * 100:.2f} % -> CHOKE_TOL {c['tol']}; константы impeller совпадают: "
          f"{c['constants_match']}")
    for k, w in doc["wheels"].items():
        if "throat" in w:
            print(f"  {k}: {w['role']}, SU2/1D {w['m_su2_over_1d']:.4f}, SU2/m_geo горло {w['ratio_su2_geo']['main']:.4f} "
                  f"полулопатка {w['ratio_su2_geo']['split']:.4f}, запирает {w['limit']}, ошибка {w['residual'] * 100:+.2f} % "
                  f"(скользящий {w['residual_loo'] * 100:+.2f} %)")
    m = doc["methods"]
    print(f"  второй способ для горла входа (классическое горло в плоскости кромки): B {m['throat_simple']['B_raw']:+.4f}, "
          f"скользящий контроль до {m['throat_simple']['max_abs_residual_loo'] * 100:.2f} % (горло 3D: "
          f"{m['throat_3d']['max_abs_residual_loo'] * 100:.2f} %)")
    return 0 if c["constants_match"] else 2


if __name__ == "__main__":
    sys.exit(main())
