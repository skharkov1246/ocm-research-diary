"""Независимая сверка kv1_v23_summary.json целиком: каждое поле итога пересчитывается из исходных файлов (сводки AWS v2.3 и прежние,
повторы kv1_replay/, паспорт fleet, gtu_family_results.json, файлы воронки, журнал раннера, исходники - разбором или в отдельном процессе)
без импорта kv1_v23_summary.py; помощники разбора - test_kv1_v23_check.py. Сверка - равенство поддеревьев целиком (same): новое,
пропавшее или изменённое поле итога без пересчёта здесь - отказ. Тексты правил и пояснений (rule, basis, note, source, status, title)
сверяются тоже целиком: их числа, имена и оговорки собраны здесь из источников (знаки округления - разбором blocks/evaluator.py, цитаты -
паспорт fleet, N и машины прогонов - итоги L0 и журнал раннера, валы MD - паспорт, отказы привода - blocks/shaft, каталоги прогонов,
оговорки статуса - навык gtu-dropin и сводки), а величины, которые печатает и README, сверены с ним (одна величина - одно значение).
Строки плана воронки сверяются с README один к одному, а README - фрагментами test_kv1_v23_check.

  python3 -m pytest -q routes/gtu/process/test_kv1_v23_json.py
"""
import ast
import gzip
import json
import os
import re
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import test_kv1_v23_check as C          # noqa: E402 - независимый разбор исходных файлов (без kv1_v23_summary)

ORDER = ("строгий", "базовый", "мягкий")
HEAT_USE = ("нет", "подогрев", "сухой риформинг", "паровой риформинг", "IBC", "рекуператор")     # группы фронта: от лёгкой к тяжёлой
EARLIER = {"v1 full": "process_aws_KV-1.json", "v1 simple": "process_aws_simple_KV-1.json",
           "v1 simple_plus": "process_aws_simple_plus_KV-1.json", "v2 full": "process_aws_v2_full_KV-1.json",
           "v2 simple": "process_aws_v2_simple_KV-1.json", "v2 simple_plus": "process_aws_v2_simple_plus_KV-1.json"}


def same(got, exp, where="", nested=()):
    """словарь итога = ожидаемому: те же ключи (ожидаемые + nested), значения ожидаемых равны (тексты - тоже, строкой целиком);
    nested - вложенные словари, сверяемые отдельным вызовом same сразу после"""
    assert set(got) == set(exp) | set(nested), (where, sorted(set(got) ^ (set(exp) | set(nested))))
    assert all(isinstance(got[k], dict) for k in nested), where
    for k, v in exp.items():
        assert got[k] == v, (where, k, got[k], v)


def quote(src, key):
    """цитата паспорта: первая '...' строки источника fleet, в которой есть key"""
    q = [x for x in re.findall(r"'([^']*)'", src or "") if key in x]
    assert q, (key, src)
    return q[0]


def dmy(iso):
    y, m, d = iso.split("-")
    return f"{d}.{m}.{y}"


def iso(day):
    d, m, y = day.split(".")
    return f"{y}-{m}-{d}"


VERDICT = "routes/gtu/dropin/gtu_dropin_saturn20.json"       # навык gtu-dropin: routes/gtu/dropin/gtu_dropin_<модель>.json, модель - как в имени паспорта
PRICE = ("spot_usd_h", "ebs_usd_h", "ip_usd_h")                # цены машины записи launch журнала раннера (спот, диск, IPv4)


def rng(v):
    v = [x for x in v if x is not None]
    return [min(v), max(v)] if v else None


def fit(r):
    return r["fit"] if r.get("fit") is not None else r["eff"] / r["mass"]


# =========================================================================== строки сводки (свой разбор списков сводки)
def sections():
    """списки строк сводки, которые собирает recup_lane.summary_rows (разбор исходника recup_lane.py)"""
    tree = ast.parse(open(os.path.join(HERE, "recup_lane.py"), encoding="utf-8").read())
    node = next(n for n in tree.body if isinstance(n, ast.Assign) and any(getattr(t, "id", None) == "SECTIONS" for t in n.targets))
    return ast.literal_eval(node.value)


def srows(name):
    """строки сводки по спискам: best, top, SECTIONS, лучшие по дескрипторам, фронты ниш (с нишей), detail_top (eff_el -> eff, mass_t ->
    mass); первое непустое значение поля; _src - из каких списков; затем строки pareto_parts.by_exh, которых нет. Только с КПД и массой"""
    d, rows = C.raw(name), {}

    def add(r, src):
        if not isinstance(r, dict) or not r.get("label"):
            return
        e = rows.setdefault(r.get("uid") or r["label"], dict(r, _src=[]))
        e["_src"].append(src)
        for k, v in r.items():
            if e.get(k) is None and v is not None:
                e[k] = v
    add(d.get("best"), "best")
    for r in d.get("top") or []:
        add(r, "top")
    for s in sections():
        for r in (d.get(s) or {}).get("rows") or []:
            add(r, s)
    for dn, dd in (d.get("best_by_descriptor") or {}).items():
        for r in dd.values():
            add(r, "по дескриптору: " + dn)
    for fr in d.get("fronts_top_niches") or []:
        for r in fr.get("points") or []:
            add(dict(r, niche=fr["niche"]), "фронт ниши")
    for r in d.get("detail_top") or []:
        add(dict(r, eff=r.get("eff_el"), mass=r.get("mass_t")), "detail_top")
    seen = {r.get("uid") for r in rows.values()}
    for k, v in ((d.get("pareto_parts") or {}).get("by_exh") or {}).items():
        for r in v.get("rows") or []:
            if r.get("uid") and r.get("label") and r["uid"] not in seen:
                rows[r["uid"]] = dict(r, _src=[f"pareto_parts.by_exh: {k}"])
                seen.add(r["uid"])
    return [r for r in rows.values() if r.get("eff") is not None and r.get("mass")]


def v23rows(p):
    return srows(f"process_aws_v23_{p}_KV-1.json")


def test_rows_two_ways():
    """строки сводки двумя способами: по спискам (srows) и обходом всего дерева (test_kv1_v23_check.mrows) - те же uid, КПД, масса, fit"""
    for p in C.PROFILES:
        a, b = {r["uid"]: r for r in v23rows(p)}, C.rows(p)
        assert set(a) == set(b)
        assert all((a[u]["eff"], a[u]["mass"], fit(a[u])) == (b[u]["eff"], b[u]["mass"], b[u]["fit"]) for u in a)


def scheme_json(label):
    f = C.scheme(label)
    return dict(comp=f["comp"], turb=f["turb"], stages=f["nt"], cool=f["cls"], tmat=f["tmat"], sc_st1=f["sc1"], combustor=f["comb"],
                drive=f["drive"], family=f["family"], recup=f["recup"] or 0.0, ic=f["ic"], bearings=f["bear"] or "масло")


def brief(r, p):
    out = dict(uid=r["uid"], profile=p, eff_el=r["eff"], eff_shaft=r.get("eff_shaft"), mass_t=r["mass"],
               mass_band_t=[r.get("mass_lo"), r.get("mass_hi")] if r.get("mass_lo") is not None else None,
               kpd_per_t=round(fit(r), 3), kpd_per_t_ratio=round(r["eff"] / r["mass"], 3), trl=r.get("trl"), parts=r.get("parts"),
               pnp=r.get("pnp"), svc=r.get("svc"), creep=r.get("creep"), life_x2_h=r.get("life_x2_h"), G_air=r.get("G"), n_rpm=r.get("n_rpm"),
               label=r["label"], niche=r.get("niche"), scheme=scheme_json(r["label"]), sources=sorted(set(r["_src"])))
    if r.get("interface"):
        out["interface"] = r["interface"]
    return out


def front(rows):
    fr = [r for r in rows if not any(q["eff"] >= r["eff"] and q["mass"] <= r["mass"] and (q["eff"] > r["eff"] or q["mass"] < r["mass"])
                                     for q in rows)]
    return sorted(fr, key=lambda r: (r["mass"], -r["eff"]))


def md_drives():
    return [d for d, v in C.model()["md_rej"].items() if not v]


# =========================================================================== паспорт, точка модели, сценарии
def test_passport_point_scenarios():
    J = C.S()
    keys = ("power_kW", "heat_rate_kJ_kWh", "eff_pct", "exh_flow_kg_s", "exh_temp_C", "PR", "comp_stages", "turb_stages", "shafts",
            "out_rpm", "pkg_L_m", "pkg_W_m", "pkg_H_m", "pkg_kg", "engine_kg")
    src_keys = ("power_kW", "eff_pct", "exh_flow_kg_s", "exh_temp_C", "PR", "out_rpm", "pkg_kg", "inlet_airflow_kg_s")
    exp = dict(file="routes/gtu/fleet/gtu_fleet_saturn20.json")
    for v, r in C.fleet().items():
        if v in ("GS", "MD"):
            ex = r.get("extra") or {}
            exp[v] = dict({k: r.get(k) for k in keys}, inlet_airflow_kg_s=ex.get("inlet_airflow_kg_s"), rating_basis=ex.get("rating_basis"),
                          turbine_max_rpm=ex.get("turbine_max_rpm"), gp_max_rpm=ex.get("gp_max_rpm"), pt_max_rpm=ex.get("pt_max_rpm"),
                          speed_conflict=(ex.get("speed_conflict") or "").split(".")[0] or None, gen_rpm=ex.get("gen_rpm"),
                          sources={k: x for k, x in (r.get("sources") or {}).items() if k in src_keys})
    same(J["passport"], exp, where="passport")
    s, gs = C.slot(), C.fleet()["GS"]
    assert (s["model"], s["variant"]) == ("Saturn 20", "генератор")       # слот генератора GS (паспорт - GS)
    same(J["model_point"], dict(G0_air=s["G_air"], W_exh0=gs["exh_flow_kg_s"], EGT0=s["EGT0"], P_kW=s["P_kW"], P_shaft_kW=s["P_shaft_kW"],
                                n_pkg=s["rpm0"], eta0=s["eta0"], eta_gen=s.get("eta_gen"), eta_gen_src=s.get("eta_gen_src"), w0=s.get("w0"),
                                far=C.model()["far"], file=f"routes/gtu/gtu_family_results.json (слот {s['model']} {s['variant']})"), where="model_point")
    fr = {k: {f: (s.get(k) or {}).get(f) for f in ("arch", "cool", "PR", "T41", "eta", "G", "dG", "EGT", "dEGT", "n_out", "rpm_fit")} for k in ORDER}
    fdate = C.load(os.path.join(C.GTU, "gtu_family_results.json"))["date"]
    same(J["family_ref"], dict(fr, date=fdate, note=f"выбор семейства gtu_family.py (уровень цикла, итог gtu_family_results.json от {dmy(fdate)}) "
                                                     "для того же слота - справка"), where="family_ref")
    assert f"(уровень цикла, итог `gtu_family_results.json` от {dmy(fdate)}): строгий сценарий" in C.SEC()     # та же дата в README
    assert J["scenarios"] == C.model()["scen"]
    same({k: J[k] for k in ("title", "script")}, dict(title=C.HEAD[4:], script="routes/gtu/process/kv1_v23_summary.py"))
    assert C.SEC().splitlines()[0] == f"{C.HEAD} ({dmy(J['date'])})"                 # заголовок раздела README - название и дата итога


# =========================================================================== профили
@pytest.mark.parametrize("p", C.PROFILES)
def test_profile_block(p):
    d, R = C.v23(p), v23rows(p)
    by_trl = {}
    for r in R:
        if r.get("trl") is not None:
            by_trl.setdefault(r["trl"], []).append(r)
    co, crk = C.cool_order(), {False: 0, None: 1, True: 2}
    cons = min((r for r in R if r.get("trl") is not None), key=lambda r: (-r["trl"], co(C.scheme(r["label"])["cls"]), crk[r.get("creep")], -fit(r)))
    md = [r for r in R if C.scheme(r["label"])["drive"] in md_drives()]
    fr = front(R)
    exp = dict(
        file=f"routes/gtu/process/process_aws_v23_{p}_KV-1.json", profile=d["config"].get("profile") or "full (все блоки)",
        version=d["config"]["version"], space=d["config"]["space"], merge=d["merge"]["status"], evals=d["evals"], feasible=d["feasible"],
        feasible_share=d["feasible_share"], niches_feasible=d["niches"]["feasible"], rejects_top5=dict(list(d["rejects_top"].items())[:5]),
        rows_stored=len(R), best_fit=brief(max(R, key=fit), p), best_eff=brief(max(R, key=lambda r: r["eff"]), p), most_conservative=brief(cons, p),
        best_fit_by_trl={str(t): brief(max(v, key=fit), p) for t, v in sorted(by_trl.items())},
        best_fit_md=brief(max(md, key=fit), p), best_eff_md=brief(max(md, key=lambda r: r["eff"]), p),
        best_eff_by_trl={str(t): dict(uid=b["uid"], eff_el=b["eff"], mass_t=b["mass"]) for t, b in
                         ((t, max(v, key=lambda r: r["eff"])) for t, v in sorted(by_trl.items()))},
        pareto_eff_mass=[dict(uid=r["uid"], eff_el=r["eff"], mass_t=r["mass"], kpd_per_t=round(fit(r), 3), trl=r.get("trl"), label=r["label"])
                         for r in fr],
        pareto_trl_counts={str(t): sum(1 for r in fr if r.get("trl") == t) for t in sorted({r.get("trl") for r in fr}, key=str)},
        detail_top=[dict(uid=r["uid"], eff_el=r["eff_el"], mass_t=r["mass_t"], kpd_per_t=r["kpd_per_t"], trl=r["trl"], n_rpm=r["n_rpm"],
                         interface=r["interface"], label=r["label"]) for r in d.get("detail_top") or []])
    P = C.S()["profiles"][p]
    same(P, exp, nested=("md_rule",), where=p)
    same(P["md_rule"], md_rule(), where=p + " md_rule")


def md_rule():
    """правило исполнения MD: допустимый привод и жёсткие отказы blocks/shaft для приводного пакета (в отдельном процессе), валы MD -
    паспорт fleet, модель - слот модели процесса"""
    rej = {d: v for d, v in C.model()["md_rej"].items() if v}
    ok = md_drives()
    assert len(ok) == 1
    words = [d for d in C.DRIVE_WORDS if d in rej]                    # порядок текста: быстроходный, прямой
    assert set(words) == set(rej)
    text = (f"исполнение MD (привод) {C.slot()['model']}: жёсткие правила blocks/shaft.static_rules для приводного пакета - "
            + " и ".join(f"{C.DRIVE_WORDS[d]} ({', '.join(rej[d])})" for d in words) + f" запрещены, допустима только {C.DRIVE_WORDS[ok[0]]}. "
            "Оценка: строки посчитаны к точке генератора GS (model_point: мощность на валу генераторного пакета, один выход), а не к MD (своя "
            f"мощность на валу, {C.SHAFTS[C.fleet()['MD']['shafts']]})")
    return dict(drives=ok, rejects=rej, text=text)


def test_raw_facts_and_front():
    J = C.S()
    hs = {(x["tech"], x["trl"], x["basis"]) for p in C.PROFILES for r in C.v23(p)["detail_top"] for x in r["trl_items"]
          if x["tech"].startswith("сменная зубчатая пара")}
    (tech, trl, basis), = hs
    same(J["hs_shaft_trl"], dict(tech=tech, trl=trl, basis=basis, source="detail_top[].trl_items сводок v2.3"))      # где взяты: выше
    cw = {re.search(r"creep_cw: ([^,]+),", C.v23(p)["top_no_creep"]["rule"]).group(1) for p in C.PROFILES}
    assert len(cw) == 1
    same(J["creep_flag"], dict(text=cw.pop(), source="top_no_creep.rule сводок v2.3 (creep_cw)"))
    allr = [dict(r, _p=p) for p in C.PROFILES for r in v23rows(p)]
    fr = front(allr)

    def uses(label):          # порядок итога: рекуператор, подготовка топлива выхлопом, IBC
        u = C.heat_uses(label)
        return [k for k in ("рекуператор", "подогрев", "паровой риформинг", "сухой риформинг", "IBC") if k in u]
    assert J["pareto_all"] == [dict(profile=r["_p"], uid=r["uid"], eff_el=r["eff"], mass_t=r["mass"], kpd_per_t=round(fit(r), 3), trl=r.get("trl"),
                                    heat_use=C.heat_group(r["label"]), heat_uses=uses(r["label"]), label=r["label"]) for r in fr]
    groups = []
    for g in HEAT_USE:
        rr = [r for r in fr if C.heat_group(r["label"]) == g]
        if not rr:
            continue
        ff = [C.scheme(r["label"]) for r in rr]
        also = {}
        for r in rr:
            for k in C.heat_uses(r["label"]) - {g}:
                also[k] = also.get(k, 0) + 1
        groups.append(dict(heat_use=g, name=C.HEAT_NAME[g], n=len(rr), mass_t=rng([r["mass"] for r in rr]), eff_el=rng([r["eff"] for r in rr]),
                           trl=rng([r.get("trl") for r in rr]), combustor=sorted({f["comb"] for f in ff}), tmat=sorted({f["tmat"] for f in ff}),
                           family=sorted({f["family"] for f in ff}), recup=rng([f["recup"] for f in ff if f["recup"]]),
                           also=[[k, also[k]] for k in HEAT_USE if k in also]))
    assert J["pareto_groups"] == groups


def test_earlier_runs():
    J = C.S()["earlier_runs"]
    assert list(J) == list(EARLIER)
    for k, f in EARLIER.items():
        d, R = C.raw(f), srows(f)
        b, be = d.get("best") or {}, max(R, key=lambda r: r["eff"])
        same(J[k], dict(file=f"routes/gtu/process/{f}", version=(d.get("config") or {}).get("version"), evals=d.get("evals"), feasible=d.get("feasible"),
                        best_fit=dict(uid=b.get("uid"), kpd_per_t=b.get("fit"), eff_el=b.get("eff"), mass_t=b.get("mass"), trl=b.get("trl"),
                                      label=b.get("label")),
                        best_eff_stored=dict(uid=be["uid"], eff_el=be["eff"], mass_t=be["mass"], trl=be.get("trl"), label=be["label"])), where=k)


# =========================================================================== стык пакета
def package(p, uid):
    """стык строки в середине интервалов всех источников (test_kv1_v23_check.flow; у повтора острова - точные величины оценщика
    flow_exact внутри этих интервалов): приросты к точке пакета и к входу 5,8 кг/с, потери тракта, вердикт по сценариям
    gtu_family.SCEN; G_air, W_exh, EGT_C - эти величины (4, 4 и 2 знака) - свой расчёт"""
    x, pt, sc = C.at(p, uid), C.point(), C.model()["scen"]
    G, W, T = x["G"], x["W"], x["T"]
    dG, dW, dT, dGa = G / pt["G0"] - 1, W / pt["W0"] - 1, T - pt["T0"], G / pt["G_pub"] - 1
    ver = {k: bool(max(dG, dW) <= v["alpha"] + 1e-12 and dT <= v["dT"] + 1e-9) for k, v in sc.items()}
    ver_a = {k: bool(max(dGa, dW) <= v["alpha"] + 1e-12 and dT <= v["dT"] + 1e-9) for k, v in sc.items()}
    first = lambda v: next((k for k in ORDER if v.get(k)), "не проходит")          # noqa: E731
    K = 273.15
    return dict(dG_pct=round(100 * dG, 2), dWexh_pct=round(100 * dW, 2), dEGT=round(dT, 1), dp_inlet_x=round((G / pt["G0"]) ** 2, 3),
                dp_exhaust_x=round((W / pt["W0"]) ** 2 * (T + K) / (pt["T0"] + K), 3), exh_volume_x=round((W / pt["W0"]) * (T + K) / (pt["T0"] + K), 3),
                verdict=ver, tightest=first(ver), inlet_pub=dict(G0=pt["G_pub"], dG_pct=round(100 * dGa, 2), dp_inlet_x=round((G / pt["G_pub"]) ** 2, 3),
                                                                 verdict=ver_a, tightest=first(ver_a)),
                G_air=round(G, 4), W_exh=round(W, 4), EGT_C=round(T, 2))


def test_package_detail_top():
    J = C.S()["package_detail_top"]
    rows = []
    for p in C.PROFILES:
        G_row = {r["uid"]: r.get("G") for r in v23rows(p)}
        for r in C.v23(p)["detail_top"]:
            f, s = package(p, r["uid"]), C.scheme(r["label"])
            rows.append(dict(profile=p, uid=r["uid"], eff_el=r["eff_el"], mass_t=r["mass_t"], trl=r["trl"], n_rpm=r["n_rpm"], PR=s["pi"], T41=s["t41"],
                             cool=s["cls"], G_air=G_row.get(r["uid"]), interface=r["interface"], dG_pct=f["dG_pct"], dWexh_pct=f["dWexh_pct"],
                             dEGT=f["dEGT"], EGT_C=f["EGT_C"], tightest=f["tightest"], dG_pct_inlet_pub=f["inlet_pub"]["dG_pct"],
                             tightest_inlet_pub=f["inlet_pub"]["tightest"], dp_inlet_x=f["dp_inlet_x"], dp_exhaust_x=f["dp_exhaust_x"],
                             P_margin_at_G_cap_pct=r["interface"].get("P_margin_at_G_cap_pct")))
    groups = []
    for k in ORDER + ("не проходит",):
        rr = [r for r in rows if r["tightest"] == k]
        if rr:
            groups.append(dict(tightest=k, n=len(rr), dEGT=rng([r["dEGT"] for r in rr]), PR=rng([r["PR"] for r in rr]), T41=rng([r["T41"] for r in rr]),
                               cool={c: dict(n=sum(1 for r in rr if r["cool"] == c), PR=rng([r["PR"] for r in rr if r["cool"] == c]),
                                             T41=rng([r["T41"] for r in rr if r["cool"] == c]), dG_pct=rng([r["dG_pct"] for r in rr if r["cool"] == c]))
                                     for c in sorted({r["cool"] for r in rr})}))
    cnt = lambda key: {k: sum(1 for r in rows if r[key] in ORDER[:i + 1]) for i, k in enumerate(ORDER)}          # noqa: E731
    same(J, dict(rows=rows, n=len(rows), pass_counts=cnt("tightest"), pass_counts_inlet_pub=cnt("tightest_inlet_pub"), egt_groups=groups,
                 dG_pct_inlet_pub=rng([r["dG_pct_inlet_pub"] for r in rows]),
                 ranges=dict(dG_pct=rng([r["dG_pct"] for r in rows]), dWexh_pct=rng([r["dWexh_pct"] for r in rows]), dEGT=rng([r["dEGT"] for r in rows])),
                 flow_rule=flow_rule(), inlet_pub_rule=inlet_pub_rule()))


def flow_rule():
    """правило величин стыка: знаки округления источников - разбором blocks/evaluator.py (C.ndp: запись оценщика и interface; поле G
    строки сводки - G_air записи), те же, по которым C.flow строит интервалы"""
    nd = C.ndp()
    R, N = nd["rec"], nd["it"]
    assert R["G_air"] == R["W_exh"] and N["G_air"] == N["W_exh"] and N["dG_pct"] == N["dWexh_pct"]
    return ("воздух G, выхлоп W и его температура T строки пакета - пересечение интервалов округления всех источников (запись оценщика "
            f"blocks: G_air и W_exh - {R['G_air']} {C.pl(R['G_air'], 'знак', 'знака', 'знаков')}, EGT_C - {R['EGT_C']}; поле G строки сводки - "
            f"{R['G_air']}; interface: G_air и W_exh - {N['G_air']}, EGT_C - {N['EGT_C']}, dG_pct и dWexh_pct - {N['dG_pct']}, dEGT - "
            f"{N['dEGT']}); число - середина интервала, округление одно - при записи и печати")


def inlet_pub_rule():
    """правило «к опубликованному входу»: число и цитата - паспорт GS (fleet); README печатает их же"""
    gs = C.fleet()["GS"]
    g, w, q = C.fmt(gs["extra"]["inlet_airflow_kg_s"], 1), C.fmt(gs["exh_flow_kg_s"], 2), quote(gs["sources"]["inlet_airflow_kg_s"], "Inlet Airflow")
    assert f"в паспорте воздух на входе опубликован {g} кг/с («{q}») при выхлопе {w} " in C.SEC()
    return f"воздух к опубликованному входу {g} кг/с (паспорт: «{q}», расходится с выхлопом {w} кг/с - сверить с изготовителем), выхлоп - к {w}"


# =========================================================================== кандидаты
def replay_detail(p, uid):
    """поле detail кандидата с повтором острова - свой пересчёт генома файла повтора (C.evaluated: process_eval в отдельном процессе):
    величины записи оценщика под именами итога; поля, общие с detail_top сводки (8 самых тяжёлых строк модели массы, ступени
    компрессора), - по определению detail_top в process_elites.py (разбор); пункты TRL, ограничивающие концепцию, - пункты с наименьшим
    TRL; точка пакета - слот gtu_family и паспорт fleet; стык - середины интервалов (у повтора - точные величины), габарит - против
    пакета паспорта. flow_exact - отдельно (точные float)"""
    e = C.evaluated(p, uid)
    rec = e["rec"]
    bl = rec["blocks"]
    it, sz, tr = bl["interface"], bl["sizing"], bl["trl"]
    env, hx = sz["engine"]["envelope"], {k: v for k, v in (sz.get("hx") or {}).items() if isinstance(v, dict)}
    src = open(os.path.join(C.HERE, "process_elites.py"), encoding="utf-8").read()
    n_rows = int(re.search(r'mass_top_rows=\[\[x\["name"\], round\(x\["mass_kg"\]\)\] for x in \(m\.get\("rows"\) or \[\]\)\[:(\d+)\]\]', src).group(1))
    ckeys = ast.literal_eval(re.search(r'compressor=\[\{k: s\.get\(k\) for k in (\([^)]*\))\}', src).group(1))
    heavy = sorted(rec["mass"]["rows"], key=lambda x: -x["mass_kg"])[:n_rows]
    low = min(x["trl"] for x in tr["items"])
    gs, s = C.fleet()["GS"], C.slot()
    pk = {k: v for k, v in package(p, uid).items() if k not in ("G_air", "W_exh", "EGT_C")}
    pk["envelope_vs_pkg"] = dict(pkg_LWH_m=[gs["pkg_L_m"], gs["pkg_W_m"], gs["pkg_H_m"]], W_m=env["W"], H_m=env["H"],
                                 W_fits=env["W"] <= gs["pkg_W_m"], H_fits=env["H"] <= gs["pkg_H_m"])
    return dict(feasible=rec["feasible"], eff_el=rec["eff_el"], eff_shaft=rec["eff_shaft"], mass_t=rec["mass_t"], kpd_per_t=rec["kpd_per_t"],
                fitness=rec["fitness"], trl=rec["trl"], parts=rec["parts"], pnp=rec["pnp"], label=rec["label"], life_x2_h=rec["life_hot_min_x2_h"],
                n_rpm=rec["n_rpm"], trl_limiting=[x["tech"] for x in tr["items"] if x["trl"] == low], warnings=rec["warnings"], reject=rec["reject"],
                engine_full_t=rec["engine_full_t"], mass_noframe_t=rec["mass_noframe_t"], hx_t=rec["hx_t"], frame_t=rec["frame_t"],
                L_engine_m=rec["L_engine"], D_case_max_m=rec["D_case_max"], envelope_m=dict(L=env["L"], W=env["W"], H=env["H"]),
                hx={k: dict(V_core_m3=v["V_core_m3"], mass_kg=v["mass_kg"], A_m2=v["A_m2"]) for k, v in hx.items()} or None,
                plugplay=bl["plugplay"]["states"], compressor=[{k: x.get(k) for k in ckeys} for x in bl["blocks"]["compressor"]["stages"]],
                turbine=bl["blocks"]["turbine"]["geometry"], trl_items=tr["items"], mass_top_rows=[[x["name"], round(x["mass_kg"])] for x in heavy],
                life_hot_h=rec["life_hot_h"], creep=rec["creep"],
                package_point=dict(model=s["model"], variant=s["variant"], P_kW=float(s["P_kW"]), P_shaft_kW=float(s["P_shaft_kW"]),
                                   G0=float(s["G_air"]), W_exh0=float(gs["exh_flow_kg_s"]), EGT0=float(s["EGT0"]), n_pkg=float(s["rpm0"]),
                                   pkg_LWH=[gs["pkg_L_m"], gs["pkg_W_m"], gs["pkg_H_m"]]),
                interface={k: it[k] for k in ("G_air", "dG_pct", "W_exh", "dWexh_pct", "W_exh_cap", "EGT_C", "dEGT", "P_margin_at_G_cap_pct")},
                flow_record={k: bl[k] for k in ("G_air", "W_exh", "EGT_C")}, package=pk), e["exact"]


def test_replay_detail_independent():
    """запись с деталями файла повтора и поле detail кандидата - против своего пересчёта генома (replay_detail): длина и диаметр двигателя,
    габарит воронки L0, теплообменники, ресурс ×2, пункты TRL, interface, строки массы - не только КПД/т, КПД и масса"""
    J = {c["uid"]: c for c in C.S()["candidates"]}
    assert len(C.replays()) == 2 and all(u in J for _, u in C.replays())
    for (p, u), rp in C.replays().items():
        exp, ex = replay_detail(p, u)
        for got in (rp["detail"], J[u]["detail"]):
            same(got, exp, nested=("flow_exact",), where=u)
            assert got["flow_exact"].keys() == ex.keys() and all(got["flow_exact"][k] == pytest.approx(ex[k], rel=1e-12) for k in ex), u
        # числа README о повторе (длина и диаметр, габарит, теплообменники, ресурс) - из этих же полей (сверка фрагментами - C)
        assert exp["L_engine_m"] > exp["D_case_max_m"] and exp["life_x2_h"] > 0


def test_candidates():
    J, gs = C.S()["candidates"], C.fleet()["GS"]
    roles = {"лучший КПД на клеммах", "лучший КПД на тонну", "самый консервативный по TRL"}
    assert [c["role"] for c in J] == [c["role"] for c in C.cands()] and set(c["role"] for c in J) == roles
    for x, c in zip(J, C.cands()):
        p, u = c["p"], c["uid"]
        r = next(y for y in v23rows(p) if y["uid"] == u)
        exp = dict(brief(r, p), role=c["role"], why=c["why"].replace(" — ", " - "))      # пояснение - из правила выбора (C.cands)
        rp = C.replays().get((p, u))
        dt = next((y for y in C.v23(p)["detail_top"] if y["uid"] == u), None)
        assert ("package" in x) == bool(r.get("interface") or rp)
        if r.get("interface") or rp:
            exp["package"] = dict(package(p, u), P_margin_at_G_cap_pct=c["it"].get("P_margin_at_G_cap_pct"))
            if rp:
                dexp = replay_detail(p, u)[0]
                exp["package"]["envelope_vs_pkg"] = dexp["package"]["envelope_vs_pkg"]
                pk = {k: v for k, v in exp["package"].items() if k not in ("G_air", "W_exh", "EGT_C", "P_margin_at_G_cap_pct")}
                assert rp["detail"]["package"] == pk == dexp["package"]          # стык в записи повтора - тот же расчёт
            # основа чисел пакета: повтор острова (точные величины по геному) или строка detail_top (interface и поле G строки, если есть)
            basis = ("повтор острова: точные величины оценщика по геному (flow_exact - в интервалах округления flow_record и interface)" if rp
                     else "detail_top сводки (запись с деталями при слиянии AWS)" + (" и поле G строки" if r.get("G") is not None else ""))
            assert rp or dt
            same(x["package"], dict(exp.pop("package"), basis=basis), where=u)
        if dt:
            exp["detail_top"] = {k: dt.get(k) for k in ("compressor", "turbine", "trl_items", "warnings", "L_engine", "D_case_max", "engine_t",
                                                         "mass_top_rows", "life_hot_h", "service", "reproduced")}
        if dt or rp:
            exp["trl_limiting"] = c["limiting"]
        if rp:            # КПД/т, КПД и масса повтора - пересчёт генома (C.evaluated), не запись файла
            dd, row = C.evaluated(p, u)["rec"], C.rows(p)[u]
            checks = dict(fitness=[dd["fitness"], row["fit"], 1e-3], eff_el=[dd["eff_el"], row["eff"], 1e-3], mass_t=[dd["mass_t"], row["mass"], 1e-4])
            exp["replay"] = dict({k: rp[k] for k in ("evals_replayed", "wall_s", "config_hash", "workers", "command")}, checks=checks,
                                 reproduced=all(abs(a - b) <= t for a, b, t in checks.values()), genome=rp["genome"])
        n = r.get("n_rpm") or (C.evaluated(p, u)["rec"]["n_rpm"] if rp else None)
        same(x["vs_passport"], dict(eff_pp=round(r["eff"] - gs["eff_pct"], 3), fuel_same_power_pct=round(100 * (gs["eff_pct"] / r["eff"] - 1), 2),
                                    n_rpm_vs_turbine_max_rpm=round(n / gs["extra"]["turbine_max_rpm"], 4),
                                    n_rpm_rule=("частота вала / максимальная опубликованная частота турбины GS "
                                                f"(«{quote(gs['sources']['out_rpm'], 'Max. Speed')}»); номинальная частота входа редуктора пакета "
                                                "не опубликована - отношение к номиналу неизвестно (оценка)")), where=u)
        # detail (запись с деталями повтора) - test_replay_detail_independent: свой пересчёт генома
        same({k: v for k, v in x.items() if k not in ("package", "vs_passport", "detail")}, exp, where=u)
        assert ("detail" in x) == bool(rp)


# =========================================================================== воронка
def l0_file(rel):
    d = C.l0(rel)
    conv = [r for r in (d.get("convergence") or {}).get("rows") or [] if r["N"] <= d["n"]]
    calls = (d.get("timing") or {}).get("calls") or []
    return dict(file=f"routes/gtu/funnel/{rel}", kv=d["kv"], n=d["n"], code_sha=d["merge_checks"].get("code_sha"), feasible=d["summary"]["feasible"],
                feasible_share=d["summary"]["feasible_share"], selected=d["selection"]["n_selected"], target=d["selection"]["target"],
                feasible_niches=d["selection"]["feasible_niches"], k_per_niche=d["selection"].get("K_per_niche"),
                target_exceeded=d["selection"].get("target_exceeded"), reasons=d["selection"].get("reasons"),
                convergence_growth=[dict(N=b["N"], new_niches=b["new_feasible_niches_vs_half"], niches_half=a["feasible_niches"],
                                         share=round(b["new_feasible_niches_vs_half"] / a["feasible_niches"], 4))
                                    for a, b in zip(conv, conv[1:]) if b.get("new_feasible_niches_vs_half") is not None and a.get("feasible_niches")],
                machine_calls=len(calls), elapsed_s_sum=round(sum(c["elapsed_s"] for c in calls), 1),
                core_s_per_concept=round(sum(c["elapsed_s"] * c["workers"] for c in calls) / d["n"], 5) if calls else None)


def ledger(suffix):
    """прогон по журналу раннера: события launch и end по машинам (свой разбор)"""
    st, en = {}, {}
    with open(C.LEDGER, encoding="utf-8") as f:
        for line in f:
            if suffix in line:
                d = json.loads(line)
                if not str(d.get("run_id", "")).endswith(suffix):
                    continue
                if d["ev"] == "launch":
                    st[d["iid"]] = d
                elif d["ev"] == "end":
                    en[d["iid"]] = d
    mach = []
    for i, d in st.items():
        h = (en[i]["t_end"] - d["t_launch"]) / 3600
        mach.append(dict(job=d["job"], region=d["region"], itype=d["itype"], min=round(h * 60, 2),
                         usd=round(h * sum(d[k] for k in PRICE), 4), xfer_usd=d.get("xfer_usd")))
    mins = sum((en[i]["t_end"] - d["t_launch"]) / 60 for i, d in st.items())
    usd = sum((en[i]["t_end"] - d["t_launch"]) / 3600 * sum(d[k] for k in PRICE) for i, d in st.items())
    xfer = sum(d.get("xfer_usd") or 0.0 for d in st.values())
    return dict(run_id=next(iter(st.values()))["run_id"], machines=sorted(mach, key=lambda m: m["job"]), machine_min=round(mins, 2),
                compute_disk_ip_usd=round(usd, 3), transfer_usd=round(xfer, 3), total_usd=round(usd + xfer, 3),
                rule=f"журнал раннера ledger.jsonl: (t_end - t_launch) × ({' + '.join(PRICE)}) по машинам + xfer_usd"), mins, usd


def test_funnel_have():
    M, h = C.model(), C.S()["funnel"]["have"]
    FUN = C.FUN
    src = {f: open(os.path.join(FUN, f), encoding="utf-8").read() for f in ("make_jobs_l0.py", "make_jobs_l1.py", "merge_l1.py", "funnel_l0.py",
                                                                               "funnel_l1.py")}
    hdir = os.path.join(C.ROOT, ".agent", "held", "2026-12-10")
    st = re.search(r"^\*\*Статус \((\d\d\.\d\d\.\d{4})\): применено\.\*\*", open(os.path.join(hdir, "README.md"), encoding="utf-8").read(), re.M)
    v3e = M["v3e"]
    jl0, jk1 = (C.load(os.path.join(FUN, f)) for f in ("jobs_l0_v3e_kv3.json", "jobs_l0_v3_kv1_n400000.json"))
    v36 = re.search(r'PROFILES\["v36"\] = dict\((.*?)\n\S', src["make_jobs_l1.py"], re.S).group(1)
    run = h["jobs_l0_v3e_kv3"]["run"]
    rid = re.fullmatch(r"(\d{4})(\d\d)(\d\d)T\d{6}Z-[0-9a-f]{4}", run["run_id"])
    ev, launch, end = {}, set(), {}                  # прогон v3e KV-3 по журналу раннера: события, машины, исходы
    with open(C.LEDGER, encoding="utf-8") as f:
        for ln in f:
            d = json.loads(ln)
            if d.get("run_id") == run["run_id"]:
                ev[d["ev"]] = ev.get(d["ev"], 0) + 1
                if d["ev"] == "launch":
                    launch.add(d["iid"])
                elif d["ev"] == "end":
                    end[d["iid"]] = d["outcome"]
    assert launch and set(end) == launch and set(end.values()) == {"done"} and ev.get("run_end") == 1
    (kv3, n3), = v3e["runs"]
    res_rel, sel_rel = (f"{v3e['out_dir']}/funnel_l0_{k}_{kv3}_n{n3}.json" for k in ("results", "select"))
    sel = C.load(os.path.join(FUN, sel_rel))
    assert sel["code_sha"] == C.l0(res_rel)["merge_checks"]["code_sha"] == M["code_sha"]
    v36_in = re.search(r'\binput=f"\{REL\}/(\S+?)"', v36).group(1)
    v36_file = re.search(r'\bfile="(\S+?)"', v36).group(1)
    probs = ([] if sel["fingerprint"] == M["v3e_sel_fp"]["local"] else ["отпечаток"]) + ([] if sel["code_sha"] == M["code_sha"] else ["код"])
    wh = [(c["D2_m"], r["n_rpm"], c["U2_ms"]) for p in C.PROFILES for r in C.v23(p)["detail_top"] for c in r["compressor"] if c.get("type") == "Ц"]
    cal = C.load(os.path.join(FUN, "l1_calib_3d.json"))
    cal_kv = set()
    for s in sorted({w["source"] for w in cal["wheels"]}):
        with gzip.open(os.path.join(C.ROOT, s), "rt", encoding="utf-8") as f:
            cal_kv.add(json.load(f)["source"]["kv"])
    exp = dict(
        l0_code_sha_now=M["code_sha"],
        l0_code_files=list(ast.literal_eval(re.search(r"def code_sha\(\):.*?for f in (\([^)]*\)):", src["funnel_l0.py"], re.S).group(1))),
        held=dict(dir=".agent/held/2026-12-10", patches=sorted(f for f in os.listdir(hdir) if f.endswith(".patch")), status_date=st.group(1),
                  l1_v36_flags={k: bool(re.search(rf"^{k} = True\b", src["funnel_l1.py"], re.M)) for k in ("DISC_V36", "BLADE2_V36")}),
        l0_runs=[l0_file(f) for f in ("l0_aws_v3/funnel_l0_results_KV-1_n200000.json", "l0_aws_v3/funnel_l0_results_KV-1_n400000.json",
                                      "l0_aws_v3c/funnel_l0_results_KV-1_n200000.json", "l0_aws_v3c/funnel_l0_results_KV-3_n200000.json",
                                      "l0_aws_v3d/funnel_l0_results_KV-3_n200000.json")],
        make_jobs_l0=dict(profiles_runs={f: re.search(r'file="' + re.escape(f) + r'", runs=(\[[^\]]*\])', src["make_jobs_l0.py"]).group(1)
                                         for f in ("jobs_l0_v3.json", "jobs_l0_v3d_kv3.json", "jobs_l0_v3e_kv3.json")},
                          v3_kv1_step="def v3_kv1_profile" in src["make_jobs_l0.py"], v3_kv1_out_dir=M["v3_dir"], v3e_out_dir=v3e["out_dir"],
                          v3e_pins=M["v3e_pin"], v3e_merge=dict(top=v3e["merge"]["top"], target=v3e["merge"]["target"]),
                          write_v3e_builds=re.findall(r'build\("(\w+)"\)', re.search(r"def write_v3e\(.*?\n(?=def |\Z)", src["make_jobs_l0.py"], re.S).group(0)),
                          v3_conv=M["v3_conv"]),
        jobs_l0_v3_kv1_n400000=dict(merge=jk1["merge"]["commands"][0], estimate_usd=jk1["estimate"]["usd"]["total_expected"],
                                    s_per_concept_core=jk1["estimate"]["s_per_concept_core_measured"]),
        jobs_l0_v3e_kv3=dict(runs=v3e["runs"], l0_code_sha=jl0["input"]["l0_code_sha"], branch=jl0["input"]["branch"],
                             estimate_usd=jl0["estimate"]["usd"]["total_expected"], upper_usd=jl0["estimate"]["upper_bound_usd"],
                             s_per_concept_core=jl0["estimate"]["s_per_concept_core_measured"]),
        make_jobs_l1=dict(v36_input=re.search(r'\binput=f"\{REL\}/(\S+?)"', v36).group(1), merge_kv=re.findall(r"--kv (KV-\d)", src["make_jobs_l1.py"]),
                          kv1_input="select_KV-1" in src["make_jobs_l1.py"], v36_M=int(re.search(r"\bM=(\d+)", v36).group(1)),
                          merge_l1_top_n=int(re.search(r"^TOP_N = (\d+)", src["merge_l1.py"], re.M).group(1)),
                          merge_l1_scale_kv=list(ast.literal_eval(re.search(r"def run_merge\(.*?scale_kv=(\([^)]*\))", src["merge_l1.py"], re.S).group(1))),
                          merge_l1_no_scale='add_argument("--no-scale"' in src["merge_l1.py"]),
        l1_calib_wheels=dict(kv1_detail_top=dict(n=len(wh), D2_m=rng([x[0] for x in wh]), n_rpm=rng([x[1] for x in wh]), U2_ms=rng([x[2] for x in wh])),
                             calib_3d=dict(file="routes/gtu/funnel/l1_calib_3d.json", status=cal.get("status"), n=len(cal["wheels"]), kv=sorted(cal_kv),
                                           D2_m=rng([w["D2"] for w in cal["wheels"]]), n_rpm=rng([w["rpm"] for w in cal["wheels"]]),
                                           U2_ms=rng([w["U2"] for w in cal["wheels"]]))))
    # уровень 1 v3.6 KV-3: файл задач собран на этом отборе (записи - отбор без одновальных гибридов, M не обрезает, смета - на все
    # задачи файла) и посчитан: прогон - журнал раннера (C.l1_v36: свои задачи файла, l1-starts2x - только внутри прогона), стоимость -
    # свой разбор журнала (ledger), итог слияния и случаи CalculiX - из файлов ветки; состояние CalculiX - журнал и ветка (C.fea_state)
    j36 = C.load(os.path.join(FUN, v36_file))
    i36, e36 = j36["input"], j36["estimate"]
    hyb = sum(1 for x in sel["selected"] if x["arch"] == "гибрид" and x["niche"].split("|")[1] == "1р")
    fea36 = re.search(r'\bfea_file="(\S+?)"', v36).group(1)
    L = C.l1_v36()
    res = C.load(os.path.join(C.ROOT, L["res_rel"]))
    fc = C.load(os.path.join(C.ROOT, L["cases_rel"]))
    out36 = re.search(r"--out-dir (\S+)", j36["merge"]["command"]).group(1)
    cost36 = ledger(L["run_id"].rsplit("-", 1)[1])[0]
    fs = C.fea_state([j["name"] for j in C.load(os.path.join(FUN, fea36))["jobs"]], L["cases_rel"], [c["key"] for c in fc["cases"]],
                     dict(csv=os.path.join(C.ROOT, out36, res["files"]["csv"]), M=res["M"], feasible=res["summary"]["feasible"]))
    assert L["res_rel"] == f"{out36}/funnel_l1_results{re.search(r'--suffix (\S+)', j36['merge']['command']).group(1)}.json"
    exp["l1_v36_kv3"] = dict(jobs_file=v36_file, built=True, input=f"routes/gtu/funnel/{v36_in}", select_n=len(sel["selected"]),
                             entries=len(sel["selected"]) - hyb, skipped_single_hybrids=hyb, M=len(sel["selected"]) - hyb,
                             M_requested=int(re.search(r"\bM=(\d+)", v36).group(1)), variants=len(sel["selected"]) - hyb,
                             machines=len(j36["jobs"]), jobs=[j["name"] for j in j36["jobs"]], estimate_usd=e36["usd"]["total_expected"],
                             upper_usd=e36["upper_bound_usd"], ready=M["v36_ready"][0], why=M["v36_ready"][1], load_select_problems=probs,
                             command="python3 routes/gtu/funnel/make_jobs_l1.py --v36", status="посчитан",
                             run=dict(run_id=L["run_id"], date=L["date"], machines=L["launches"], ledger_events=L["ev"], cost=cost36),
                             results=dict(dir=out36, file=L["res_rel"], kv=res["kv"], M=res["M"], solved=res["summary"]["n"],
                                          feasible=res["summary"]["feasible"], shards=res["merge_checks"]["files"],
                                          shards_expected=res["merge_checks"]["shards_expected"], missing=len(res["merge_checks"]["missing"]),
                                          duplicates=res["merge_checks"]["duplicates"], code_sha=res["code_sha"], input_sha256=res["input"]["sha256"],
                                          input_fingerprint=res["input"]["fingerprint"]),
                             fea=dict(jobs_file=fea36, jobs=L["fea_names"], cases_file=L["cases_rel"], cases=len(fc["cases"]),
                                      variants=len({c["key"].split(":")[0] for c in fc["cases"]}), top=fc["top"],
                                      **{k: v for k, v in fs.items() if k != "text"}))
    assert (i36["file"], i36["entries"], i36["n_skipped_single_hybrids"], i36["M"], i36["M_requested"], i36["pending"], e36["variants"],
            e36["machines"]) == (f"routes/gtu/funnel/{v36_in}", len(sel["selected"]) - hyb, hyb, len(sel["selected"]) - hyb,
                                 exp["l1_v36_kv3"]["M_requested"], False, len(sel["selected"]) - hyb, len(j36["jobs"]))
    assert v36_in == sel_rel and not probs and res["summary"]["n"] == res["M"] == e36["variants"] and cost36["run_id"] == L["run_id"]
    assert sum(cost36[k] for k in ("compute_disk_ip_usd", "transfer_usd")) == pytest.approx(cost36["total_usd"], abs=1.5e-3)
    # README печатает то же: прогон, его дата, стоимость по журналу, решено, прошли, случаи CalculiX, состояние CalculiX
    sec = C.SEC()
    assert (f"Прогон {L['run_id']} ({L['date']}, " in sec and f"по журналу {C.fmt(cost36['total_usd'], 3)} долл. (машины + диск + IPv4 "
            f"{C.fmt(cost36['compute_disk_ip_usd'], 3)}, передача {C.fmt(cost36['transfer_usd'], 1)})" in sec
            and f"решено {C.th(res['summary']['n'])} из {C.th(res['M'])}" in sec and f"прошли правила v3.6 {C.th(res['summary']['feasible'])}" in sec
            and f"— {C.th(len(fc['cases']))} {C.pl(len(fc['cases']), 'случай', 'случая', 'случаев')}:" in sec and f"): {fs['text']}. KV-1 этот прогон не считает." in sec)
    jexp = exp.pop("jobs_l0_v3e_kv3")
    same(h, exp, nested=("funnel_point", "jobs_l0_v3e_kv3"), where="funnel.have")
    pts = {tuple(v) for v in M["kv1_lineups"].values()}
    assert pts == {tuple(M["kv1_point"])} and len(M["kv1_lineups"]) == 2           # одна точка KV-1 в обеих раскладках
    same(h["funnel_point"], dict(lineup=M["lineup"], KV1=M["kv1_point"], lineups=sorted(M["kv1_lineups"]),
                                 note=f"funnel_space.KV: точка KV-1 = {' '.join(M['kv1_point'])} в обеих раскладках"))
    same(h["jobs_l0_v3e_kv3"], jexp, nested=("run",))
    same(run, dict(run_id=run["run_id"], status="посчитан", date=f"{rid.group(3)}.{rid.group(2)}.{rid.group(1)}", ledger_events=ev,
                   machines=len(launch), results=l0_file(res_rel),
                   select=dict(file=f"routes/gtu/funnel/{sel_rel}", kv=sel["kv"], n=len(sel["selected"]), code_sha=sel["code_sha"]),
                   source=f"журнал раннера ledger.jsonl и файлы {os.path.dirname(res_rel)}/ ветки"))


def test_funnel_costs():
    F, M = C.S()["funnel"], C.model()
    c9, m9, u9 = ledger("9da4")
    c09, m09, u09 = ledger("09d9")
    cE, mE, uE = ledger("c112")
    same(F["cost_9da4"], c9)
    same(F["cost_09d9"], c09)
    same(F["cost_c112"], cE)
    e1, e3 = M["est_kv1"], M["est_kv3"]
    N1 = e1["concepts"]                    # выборка уровня 0 KV-1 плана - концепции оценщика профиля v3e KV-1
    run_of = lambda r: f"{r['file'].split('/')[-2].replace('l0_aws_', '')} {r['kv']} {C.th(r['n'])}"      # noqa: E731 - «v3d KV-3 200 000»
    runs = [l0_file(f) for f in ("l0_aws_v3/funnel_l0_results_KV-1_n400000.json", "l0_aws_v3c/funnel_l0_results_KV-1_n200000.json",
                                 "l0_aws_v3c/funnel_l0_results_KV-3_n200000.json", "l0_aws_v3d/funnel_l0_results_KV-3_n200000.json")]
    r400, v3c1, v3c3, v3d3 = runs
    # (2) 9da4 в масштабе: настенный счёт частей - поле elapsed_s_sum итогов L0 (0,1 с)
    ratio, rate = v3c1["elapsed_s_sum"] / v3c3["elapsed_s_sum"], u9 / m9
    over = m9 - v3d3["elapsed_s_sum"] / 60
    k9 = over + v3d3["elapsed_s_sum"] / 60 * ratio
    assert (v3c1["n"], v3c1["kv"], v3c3["kv"], v3c1["machine_calls"]) == (v3c3["n"], "KV-1", "KV-3", v3c3["machine_calls"])
    same(F["cost_kv1_l0_estimate"], dict(ratio_kv1_kv3_v3c=round(ratio, 4), machine_min_9da4=c9["machine_min"],
                                         compute_min_9da4=round(v3d3["elapsed_s_sum"] / 60, 2), overhead_min_9da4=round(over, 2),
                                         usd_per_machine_min=round(rate, 5), kv1_machine_min=round(k9, 2), kv1_compute_disk_ip_usd=round(k9 * rate, 3),
                                         kv1_transfer_usd=c9["transfer_usd"], kv1_total_usd=round(k9 * rate + c9["transfer_usd"], 3),
                                         rule=(f"оценка: прогон 9da4 (L0 {run_of(v3d3)}, {len(c9['machines'])} машин) - машинное время = подготовка + "
                                               f"счёт; счёт KV-1 = счёт {v3d3['kv']} 9da4 × отношение настенного счёта KV-1 / {v3c3['kv']} прогона v3c "
                                               f"(один код, N {C.th(v3c1['n'])}, те же {v3c1['machine_calls']} машин); подготовка и передача - как у 9da4")))
    # (1) 09d9 (N 400 000) в масштабе N 200 000
    comp, rate0 = r400["elapsed_s_sum"] / 60, u09 / m09
    k0 = (m09 - comp) + comp * N1 / r400["n"]
    v400 = r400["file"].split("/")[-2].replace("l0_aws_", "")
    same(F["cost_kv1_l0_from_09d9"], dict(run_id=c09["run_id"], machines=len(c09["machines"]), regions=sorted({m["region"] for m in c09["machines"]}),
                                          machine_min_09d9=c09["machine_min"], compute_min_09d9=round(comp, 2), overhead_min_09d9=round(m09 - comp, 2),
                                          usd_per_machine_min=round(rate0, 5), compute_disk_ip_usd_09d9=c09["compute_disk_ip_usd"],
                                          transfer_usd_09d9=c09["transfer_usd"], kv1_machine_min=round(k0, 2),
                                          kv1_compute_disk_ip_usd=round(k0 * rate0, 3),
                                          rule=(f"оценка: прогон 09d9 (L0 {v400} {r400['kv']} N {C.th(r400['n'])}, {len(c09['machines'])} машин, код "
                                                f"{v400} - не v3e) - машинное время = подготовка + счёт; счёт N {C.th(N1)} = счёт 09d9 × {C.th(N1)} / "
                                                f"{C.th(r400['n'])} (сумма настенного времени частей итога n{r400['n']}); подготовка и цена машино-минуты - "
                                                "как у 09d9")))
    # (3) c112 (v3e KV-3, код плана) в масштабе: счёт - настенное время частей итога v3e, то же отношение v3c
    v3e3 = l0_file("l0_aws_v3e/funnel_l0_results_KV-3_n200000.json")
    rateE, compE = uE / mE, v3e3["elapsed_s_sum"] / 60
    kE = (mE - compE) + compE * ratio
    same(F["cost_kv1_l0_from_c112"], dict(run_id=cE["run_id"], machine_min_run=cE["machine_min"], compute_min_run=round(compE, 2),
                                          overhead_min_run=round(mE - compE, 2), usd_per_machine_min=round(rateE, 5), kv1_machine_min=round(kE, 2),
                                          kv1_compute_disk_ip_usd=round(kE * rateE, 3), kv1_transfer_usd=cE["transfer_usd"],
                                          kv1_total_usd=round(kE * rateE + cE["transfer_usd"], 3),
                                          rule=(f"оценка: прогон c112 (L0 {run_of(v3e3)}, {len(cE['machines'])} машин, код уровня 0 плана - тот же "
                                                f"профиль v3e, что нужен KV-1) - машинное время = подготовка + счёт; счёт KV-1 = счёт {v3e3['kv']} c112 "
                                                "(сумма настенного времени частей итога v3e) × отношение настенного счёта KV-1 / KV-3 прогона v3c; "
                                                "подготовка, цена машино-минуты и передача - как у c112")))
    # (4) оценщик make_jobs_l0 (в отдельном процессе): v3e KV-3 = смета файла задач и факт c112, KV-1 - та же формула
    jl0 = C.load(os.path.join(C.FUN, "jobs_l0_v3e_kv3.json"))["estimate"]
    # «без передачи раннера»: ожидаемая смета оценщика - сумма слагаемых спот, диск и IPv4, S3, выгрузка S3 (xfer раннера в ней нет);
    # «файл задач не собирался» - jobs_l0_v3e_kv1.json нет
    parts = {"spot_alt": "спот по ценам PRICE", "disk_ipv4": "диск, IPv4", "s3_month": "S3", "transfer": "выгрузка"}
    assert set(e1["usd"]) == set(parts) | {"spot_expected", "total_expected"} and e1["usd"]["total_expected"] == round(sum(e1["usd"][k] for k in parts), 3)
    assert not os.path.exists(os.path.join(C.FUN, "jobs_l0_v3e_kv1.json"))
    same(F["cost_kv1_l0_estimator"], dict(
        kv3_v3e_check=dict(in_memory=e3["exp"], file=jl0["usd"]["total_expected"],
                           match=e3["exp"] == jl0["usd"]["total_expected"] and e3["up"] == jl0["upper_bound_usd"]),
        kv3_v3e_fact=dict(run_id=cE["run_id"], compute_disk_ip_usd=cE["compute_disk_ip_usd"],
                          ratio_estimate_to_fact=round(jl0["usd"]["total_expected"] / cE["compute_disk_ip_usd"], 2)),
        kv1_v3e_200000=dict(concepts=e1["concepts"], machines=e1["machines"], shards=e1["shards"], machine_min=e1["machine_min"],
                            total_expected_usd=e1["exp"], upper_bound_usd=e1["up"], max_min=e1["max_min"], merge=e1["merge"]),
        rule=("оценщик make_jobs_l0 (build + estimate, в памяти; файл задач не собирался): время пробы v3 на концепцию × запас SAFETY_V3, "
              f"{', '.join(parts.values())}; без передачи раннера")))
    allm = c9["machines"] + c09["machines"] + cE["machines"]
    xm = max(m["xfer_usd"] or 0.0 for m in allm)
    zero = sorted({m["region"] for m in allm if not m["xfer_usd"]})          # передача раннера 0 - регион корзины; вне его - xm на машину
    assert len(zero) == 1 and all((m["xfer_usd"] or 0.0) == (0.0 if m["region"] in zero else xm) for m in allm)
    tr = dict(per_machine_usd=xm, zero_region=zero[0], machines=len(c9["machines"]), min_usd=0.0, max_usd=round(xm * len(c9["machines"]), 3),
              seen={c9["run_id"]: c9["transfer_usd"], c09["run_id"]: c09["transfer_usd"], cE["run_id"]: cE["transfer_usd"]},
              rule=f"журнал раннера: xfer_usd на машину вне {zero[0]}, в {zero[0]} - 0 (допущение раннера); {len(c9['machines'])} машин")
    same(F["cost_transfer"], tr)
    ways = {f"{c9['run_id'][-4:]} в масштабе": round(k9 * rate, 3), f"{c09['run_id'][-4:]} в масштабе": round(k0 * rate0, 3),
            f"{cE['run_id'][-4:]} в масштабе": round(kE * rateE, 3), "оценщик ожидаемо": e1["exp"]}
    four = tuple(ways.values())
    nw = {4: ("четыре", "четырьмя")}[len(ways)]
    same(F["cost_kv1_l0_range"], dict(no_transfer_usd=[min(four), max(four)], with_transfer_usd=[min(four), round(max(four) + tr["max_usd"], 3)],
                                      estimator_upper_with_transfer_usd=round(e1["up"] + tr["max_usd"], 3), methods=list(ways),
                                      rule=f"оценка: {nw[0]} способа без передачи ({', '.join(ways)}) и с передачей 0 … max_usd"))
    # README печатает те же: число способов, регион без передачи
    sec = C.SEC()
    assert f"оценка {nw[1]} способами" in sec and f"Все {nw[0]} способа ставят" in sec and f"на машину вне {zero[0]}, в {zero[0]} — 0:" in sec


def test_status():
    """статус итога - строкой целиком; его оговорки - из источников: «только ISO» и «сценарии - для перебора, не допуск пакета» - навык
    gtu-dropin; «допуск заказчика не получен» - файла вердикта навыка нет (модель в имени - как в имени паспорта; в вердикт идёт только
    допуск заказчика); «нижняя оценка» - в каждой сводке строк меньше, чем оценок (сохранены списки лучших, не архив); дата итога - самая
    поздняя из датированных источников (итог семейства, калибровка L1, статус отложенных патчей, прогоны v3e KV-3 и L1 v3.6, запуск
    CalculiX); README говорит то же, дата - в заголовке раздела"""
    J = C.S()
    skill = re.sub(r"\s+", " ", open(os.path.join(C.ROOT, ".claude", "skills", "gtu-dropin", "SKILL.md"), encoding="utf-8").read())
    assert "в вердикт идёт только допуск заказчика" in skill and "модель — как в имени паспорта" in skill and "Считается только ISO" in skill
    assert "приняты для перебора и допусками пакета не являются" in skill
    assert os.path.exists(os.path.join(C.GTU, "fleet", "gtu_fleet_saturn20.json")) and not os.path.exists(os.path.join(C.ROOT, VERDICT))
    assert all(C.v23(p)["evals"] > len(v23rows(p)) for p in C.PROFILES)
    assert J["status"] == ("оценка уровня облика: цепочка блоков, модель массы, правила воронки - модели трека; стык пакета - только ISO, "
                           f"допуск заказчика не получен (вердикта {VERDICT} нет; сценарии gtu_family.SCEN - для перебора, не допуск пакета); "
                           "сводки хранят списки лучших и фронты ниш, а не архив - лучшее по КПД среди сохранённых строк - нижняя оценка")
    sec = C.SEC()
    assert "стык пакета — только ISO, допуска заказчика нет" in sec and "«лучшая по КПД» — лучшая среди сохранённых строк (нижняя оценка)" in sec
    assert "сценарии `gtu_family.SCEN` — для перебора, не допуск пакета" in sec
    # дата итога - самая поздняя дата датированных источников: поле date итога семейства и калибровки L1, статус отложенных патчей,
    # прогоны v3e KV-3 и L1 v3.6 KV-3 и запуск CalculiX, если он есть (журнал раннера - свой разбор C.l1_v36, C.fea_state)
    L = C.l1_v36()
    hdir = os.path.join(C.ROOT, ".agent", "held", "2026-12-10")
    st = re.search(r"^\*\*Статус \((\d\d\.\d\d\.\d{4})\): применено\.\*\*", open(os.path.join(hdir, "README.md"), encoding="utf-8").read(), re.M)
    rid = re.fullmatch(r"(\d{4})(\d\d)(\d\d)T\d{6}Z-[0-9a-f]{4}", J["funnel"]["have"]["jobs_l0_v3e_kv3"]["run"]["run_id"])   # сверен в test_funnel_have
    v3e_day = f"{rid.group(3)}.{rid.group(2)}.{rid.group(1)}"
    dates = [C.load(os.path.join(C.GTU, "gtu_family_results.json"))["date"], C.load(os.path.join(C.FUN, "l1_calib_3d.json"))["date"],
             iso(st.group(1)), iso(v3e_day), iso(L["date"])] + ([iso(L["fea"]["launched"])] if L["fea"]["launched"] else [])
    assert re.fullmatch(r"\d{4}-\d\d-\d\d", J["date"]) and J["date"] == max(dates)
    assert sec.splitlines()[0] == f"{C.HEAD} ({dmy(J['date'])})"                         # заголовок раздела - дата итога


def test_funnel_texts_one_to_one():
    """«Нет» и план воронки итога = строки README один к одному (README сверен фрагментами test_kv1_v23_check.frags_funnel)"""
    F, sec = C.S()["funnel"], C.SEC()
    tx = lambda s: s.replace(" - ", " — ").replace(" -> ", " → ")          # noqa: E731
    assert set(F) == {"have", "missing", "plan", "cost_9da4", "cost_09d9", "cost_c112", "cost_kv1_l0_estimate", "cost_kv1_l0_from_09d9",
                      "cost_kv1_l0_from_c112", "cost_kv1_l0_estimator", "cost_transfer", "cost_kv1_l0_range"}
    no = [ln for ln in sec.splitlines() if ln.startswith("- Нет: ")]
    assert no == [f"- Нет: {tx(m)}." for m in F["missing"]] and len(no) == 5
    i = sec.index(tx(F["plan"][0]))
    assert sec[i:].split("\n\n")[0].splitlines() == [tx(p) for p in F["plan"]] and [p[:3] for p in F["plan"]] == ["1. ", "2. ", "3. ", "4. ", "5. "]


def test_top_level_keys():
    """итог - только поддеревья, сверенные выше"""
    assert list(C.S()) == ["title", "date", "script", "status", "passport", "model_point", "family_ref", "scenarios", "profiles", "hs_shaft_trl",
                           "creep_flag", "pareto_all", "pareto_groups", "earlier_runs", "package_detail_top", "candidates", "funnel"]
    assert list(C.S()["profiles"]) == list(C.PROFILES)
