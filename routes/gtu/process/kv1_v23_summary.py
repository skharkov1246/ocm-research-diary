#!/usr/bin/env python3
"""KV-1 (Saturn 20 GS, ~1,2 МВт): разбор сводок процесса v2.3 и путь к расчётной точке.

  summary  - сводки AWS v2.3 KV-1 (process_aws_v23_{simple,simple_plus,sc,full}_KV-1.json: все сохранённые строки, как
             recup_lane.summary_rows, и строки pareto_parts.by_exh, которых он не собирает) и прежние прогоны KV-1 (v1, v2): лучшие
             по профилям (КПД на клеммах, КПД на тонну, TRL), фронт «КПД - масса», сравнение с паспортом Saturn 20 GS (fleet),
             посадка в пакет по допускам навыка gtu-dropin (разд. 5: вход ×(G1/G0)²; выхлоп - по его расходу W, с топливом:
             ×(W1/W0)²·T1/T0, в навыке - по воздуху (G1/G0)²·T1/T0; сценарии gtu_family.SCEN), три кандидата в расчётную точку,
             план воронки L0/L1 для KV-1 (только чтение файлов воронки, задания не собираются) -> kv1_v23_summary.json.
             Повторы острова по умолчанию - файлы kv1_replay/ (REPLAYS); --replay заменяет их, --no-replay - без повторов
  replay   - повтор острова MAP-Elites до номера элиты (сводка хранит uid, а не геном): та же конфигурация (отпечаток
             конфигурации сверяется с merge.config_hash сводки до счёта), остров детерминирован; геном -> запись с деталями ->
             стык пакета Saturn 20 GS. Профиль - переменной окружения, как в задаче AWS:
             GTU_PROCESS_PROFILE=simple python3 kv1_v23_summary.py replay --profile simple --uid KV-1:009:00384574 --workers 3 --out r.json
  redetail - запись с деталями по геному файла повтора текущим кодом (профиль - из окружения)
  readme   - раздел README процесса «KV-1 (Saturn 20 GS): итоги процесса v2.3 ...» из kv1_v23_summary.json (--check - сверка);
             заменяется только этот раздел (до следующего заголовка уровня 1-3 вне блока кода), разделы после него остаются

  python3 kv1_v23_summary.py summary [--replay r1.json --replay r2.json | --no-replay] [--out kv1_v23_summary.json]
  python3 kv1_v23_summary.py readme [--check]
Все числа - из файлов сводок, паспорта и повтора; модели трека - уровень облика (оценка); стык пакета - только ISO. Сводки хранят
списки лучших и фронты ниш, а не архив: «лучшая по КПД» - лучшая среди сохранённых строк (нижняя оценка).
"""
import argparse
import ast
import glob
import hashlib
import json
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

KV = "KV-1"
OUT = os.path.join(HERE, "kv1_v23_summary.json")
PROFILES = ("simple", "simple_plus", "sc", "full")
V23 = {p: f"process_aws_v23_{p}_{KV}.json" for p in PROFILES}
EARLIER = {   # прежние прогоны AWS KV-1 (другой код модели - числа не сравнимы напрямую с v2.3)
    "v1 full": "process_aws_KV-1.json", "v1 simple": "process_aws_simple_KV-1.json", "v1 simple_plus": "process_aws_simple_plus_KV-1.json",
    "v2 full": "process_aws_v2_full_KV-1.json", "v2 simple": "process_aws_v2_simple_KV-1.json",
    "v2 simple_plus": "process_aws_v2_simple_plus_KV-1.json",
}
FLEET = os.path.join(GTU, "fleet", "gtu_fleet_saturn20.json")
# вердикт пакета навыка gtu-dropin (разд. 5: «в вердикт идёт только допуск заказчика»; файл routes/gtu/dropin/gtu_dropin_<модель>.json,
# модель - как в имени паспорта): файла нет - допуск заказчика не получен (status итога); появился - status устарел, summary откажет
VERDICT = os.path.join(GTU, "dropin", "gtu_dropin_" + os.path.basename(FLEET).replace("gtu_fleet_", ""))
FAMILY = os.path.join(GTU, "gtu_family_results.json")
REPLAY_DIR = os.path.join(HERE, "kv1_replay")
REPLAYS = [os.path.join(REPLAY_DIR, f) for f in ("replay_full_KV-1_008_00222816.json", "replay_simple_KV-1_009_00384574.json")]
T0_K = 273.15
COOL_RANK = {"U": 0, "N": 1, "K": 2, "K2": 3, "P": 4, "C": 5}     # консервативнее - меньше (классы process_space)
CREEP_RANK = {False: 0, None: 1, True: 2}                         # флаг «нужен расчёт ползучести»: нет < неизвестно < есть


def rel(p):
    return os.path.relpath(p, os.path.dirname(os.path.dirname(GTU)))


def load(name):
    with open(os.path.join(HERE, name), encoding="utf-8") as f:
        return json.load(f)


def scen():
    """сценарии допуска пакета gtu_family.SCEN - разбором исходника (импорт gtu_family меняет рабочую папку и тянет цикл)"""
    src = open(os.path.join(GTU, "gtu_family.py"), encoding="utf-8").read()
    for node in ast.parse(src).body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == "SCEN" for t in node.targets):
            return {ast.literal_eval(k): {kw.arg: float(ast.literal_eval(kw.value)) for kw in v.keywords}
                    for k, v in zip(node.value.keys, node.value.values)}
    raise RuntimeError("SCEN не найден в gtu_family.py")


def family_far():
    """доля топлива в расходе выхлопа gtu_family.FAR (воздух G0 = выхлоп / (1 + FAR)) - разбором исходника"""
    src = open(os.path.join(GTU, "gtu_family.py"), encoding="utf-8").read()
    for node in ast.parse(src).body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == "FAR" for t in node.targets):
            return float(ast.literal_eval(node.value))
    raise RuntimeError("FAR не найден в gtu_family.py")


def passport():
    """Saturn 20 GS и MD - паспорт fleet (числа и их цитаты-источники как в файле)"""
    recs = json.load(open(FLEET, encoding="utf-8"))["records"]
    keys = ("power_kW", "heat_rate_kJ_kWh", "eff_pct", "exh_flow_kg_s", "exh_temp_C", "PR", "comp_stages", "turb_stages", "shafts",
            "out_rpm", "pkg_L_m", "pkg_W_m", "pkg_H_m", "pkg_kg", "engine_kg")
    out = {}
    for r in recs:
        if r["variant"] not in ("GS", "MD"):
            continue
        ex = r.get("extra") or {}
        out[r["variant"]] = dict({k: r.get(k) for k in keys}, inlet_airflow_kg_s=ex.get("inlet_airflow_kg_s"),
                                 rating_basis=ex.get("rating_basis"), turbine_max_rpm=ex.get("turbine_max_rpm"),
                                 gp_max_rpm=ex.get("gp_max_rpm"), pt_max_rpm=ex.get("pt_max_rpm"),
                                 speed_conflict=(ex.get("speed_conflict") or "").split(".")[0] or None, gen_rpm=ex.get("gen_rpm"),
                                 sources={k: v for k, v in (r.get("sources") or {}).items()
                                          if k in ("power_kW", "eff_pct", "exh_flow_kg_s", "exh_temp_C", "PR", "out_rpm", "pkg_kg",
                                                   "inlet_airflow_kg_s")})
    return out


def model_point():
    """точка пакета KV-1 в модели процесса (gtu_family_results.json, слот Saturn 20 ген): G0 = выхлоп / 1,017, P на валу = P / ETA_GEN"""
    s = next(x for x in json.load(open(FAMILY, encoding="utf-8"))["slots"] if x["model"] == "Saturn 20" and x["variant"] == "генератор")
    return s


def family_date():
    """дата итога gtu_family_results.json (поле date, ISO): справка выбора семейства - на эту дату"""
    return json.load(open(FAMILY, encoding="utf-8"))["date"]


def _dmy(iso):
    y, m, d = iso.split("-")
    return f"{d}.{m}.{y}"


def family_ref(slot):
    """выбор семейства gtu_family (уровень цикла, итог gtu_family_results.json) для того же слота - справка, не процесс v2.3"""
    out = {}
    for k in ("строгий", "базовый", "мягкий"):
        v = slot.get(k) or {}
        out[k] = {f: v.get(f) for f in ("arch", "cool", "PR", "T41", "eta", "G", "dG", "EGT", "dEGT", "n_out", "rpm_fit")}
    return out


# =========================================================================== строки сводок
def rows_of(path):
    """строки сводки: recup_lane.summary_rows и строки pareto_parts.by_exh (фронт «КПД на тонну - детали» по выхлопу), которых
    summary_rows не собирает; ключ - uid"""
    import recup_lane as RL
    rows = RL.summary_rows([os.path.join(HERE, path)])
    seen = {r.get("uid") for r in rows}
    for k, v in ((load(path).get("pareto_parts") or {}).get("by_exh") or {}).items():
        for r in v.get("rows") or []:
            if r.get("uid") and r.get("label") and r["uid"] not in seen:
                rows.append(dict(r, _file=os.path.basename(path), _src=[f"pareto_parts.by_exh: {k}"]))
                seen.add(r["uid"])
    return [r for r in rows if r.get("eff") is not None and r.get("mass")]


def fit_of(r):
    """КПД на тонну: fit строки сводки (цель MAP-Elites, из неокруглённых КПД и массы); без него - КПД / масса строки"""
    return r["fit"] if r.get("fit") is not None else r["eff"] / r["mass"]


def parse(lab):
    import recup_lane as RL
    return RL.parse_label(lab)


def label_nums(lab):
    """π и T41 из подписи строки сводки («π7.78», «T41 1074»)"""
    m1, m2 = re.search(r"π([\d.]+)", lab), re.search(r"T41 (\d+)", lab)
    return (float(m1.group(1)) if m1 else None), (int(m2.group(1)) if m2 else None)


# способы использования тепла выхлопа: группа фронта - старший способ в этом порядке (от лёгкого к тяжёлому), прочие - «вместе с»
HEAT_USE = (("нет", "без утилизации"), ("подогрев", "подогрев топлива выхлопом"), ("сухой риформинг", "сухой риформинг на рециркуляте"),
            ("паровой риформинг", "паровой риформинг топлива"), ("IBC", "IBC"), ("рекуператор", "рекуператор"))


def heat_uses(lab):
    """способы использования тепла выхлопа по подписи: рекуператор («Р 0.92»), подготовка топлива blocks/fuel (подогрев топливного
    газа выхлопом, паровой риформинг теплом выхлопа, сухой риформинг на рециркуляте выхлопа - recup_lane.parse_label, поле fuel),
    IBC на выхлопе. Пустой список - без утилизации"""
    f = parse(lab)
    out = []
    if f["recup"]:
        out.append("рекуператор")
    if f["fuel"] != "нет":
        out.append(f["fuel"])
    if f["ibc"]:
        out.append("IBC")
    return out


def heat_use(lab):
    """группа фронта: старший способ использования тепла выхлопа (HEAT_USE) или «нет»"""
    u = heat_uses(lab)
    return next((k for k, _ in reversed(HEAT_USE) if k in u), "нет")


def check_fuel_options():
    """все варианты подготовки топлива blocks/fuel, кроме «нет», берут тепло или газ выхлопа (их название) и есть в HEAT_USE"""
    from blocks import fuel as BF
    keys = {k for k, _ in HEAT_USE}
    for k, v in BF.OPTIONS.items():
        if k != "нет":
            assert "выхлоп" in v["name"] and k in keys, (k, v["name"])


def _rng(v):
    v = [x for x in v if x is not None]
    return [min(v), max(v)] if v else None


def pareto_groups(front):
    """фронт «КПД - масса» по старшему способу использования тепла выхлопа: число точек, диапазоны массы, КПД, TRL, камеры, материалы,
    семейства; also - сколько точек группы используют выхлоп ещё и другим способом"""
    check_fuel_options()
    out = []
    for g, name in HEAT_USE:
        rr = [r for r in front if heat_use(r["label"]) == g]
        if not rr:
            continue
        ff = [parse(r["label"]) for r in rr]
        also = {}
        for r in rr:
            for u in heat_uses(r["label"]):
                if u != g:
                    also[u] = also.get(u, 0) + 1
        out.append(dict(heat_use=g, name=name, n=len(rr), mass_t=_rng([r["mass"] for r in rr]), eff_el=_rng([r["eff"] for r in rr]),
                        trl=_rng([r.get("trl") for r in rr]), combustor=sorted({f["scheme"] for f in ff}),
                        tmat=sorted({f["tmat"] for f in ff}), family=sorted({f["family"] for f in ff}),
                        recup=_rng([f["recup"] for f in ff if f["recup"]]),
                        also=[[k, also[k]] for k, _ in HEAT_USE if k in also]))
    return out


def brief(r, prof=None):
    f = parse(r["label"])
    out = dict(uid=r["uid"], profile=prof, eff_el=r["eff"], eff_shaft=r.get("eff_shaft"), mass_t=r["mass"],
               mass_band_t=[r.get("mass_lo"), r.get("mass_hi")] if r.get("mass_lo") is not None else None,
               kpd_per_t=round(fit_of(r), 3), kpd_per_t_ratio=round(r["eff"] / r["mass"], 3), trl=r.get("trl"), parts=r.get("parts"), pnp=r.get("pnp"),
               svc=r.get("svc"), creep=r.get("creep"), life_x2_h=r.get("life_x2_h"), G_air=r.get("G"), n_rpm=r.get("n_rpm"),
               label=r["label"], niche=r.get("niche"),
               scheme=dict(comp=f["comp"], turb=f["turb"], stages=f["nt"], cool=f["cls"], tmat=f["tmat"], sc_st1=f["sc_st1"],
                           combustor=f["scheme"], drive=f["drive"], family=f["family"], recup=f["recup"], ic=f["ic"], bearings=f["bear"]),
               sources=sorted(set(r["_src"])))
    if r.get("interface"):
        out["interface"] = r["interface"]
    return out


def pareto_eff_mass(rows):
    """недоминируемые по (КПД на клеммах max, масса min)"""
    out = []
    for r in rows:
        if not any((q["eff"] >= r["eff"] and q["mass"] <= r["mass"]) and (q["eff"] > r["eff"] or q["mass"] < r["mass"]) for q in rows):
            out.append(r)
    return sorted(out, key=lambda r: (r["mass"], -r["eff"]))


SHAFTS_RU = {"single": "один вал", "two": "два вала"}             # поле shafts паспорта fleet
DRIVE_RU = {"быстроходный": "быстроходный вал через редуктор пакета", "прямой": "одновальный прямой привод",
            "свободная СТ": "свободная силовая турбина"}            # приводы blocks/shaft.DRIVES - словами текста (порядок текста)


def md_rules():
    """приводы для приводного пакета (исполнение MD, вариант не «генератор»): допустимые и {привод: коды жёстких отказов
    blocks/shaft.static_rules}"""
    from blocks import shaft as BS
    rej = {d: [x["code"] for x in BS.static_rules(dict(shaft=dict(drive=d), build=dict(cores=1)), dict(variant="привод"))
               if x["hard"] and not x["ok"]] for d in BS.DRIVES}
    assert set(rej) == set(DRIVE_RU), sorted(rej)
    return [d for d in BS.DRIVES if not rej[d]], {d: rej[d] for d in DRIVE_RU if rej[d]}


def md_drives():
    """приводы, допустимые для приводного пакета (исполнение MD): без жёстких отказов blocks/shaft.static_rules при варианте не «генератор»"""
    return md_rules()[0]


def md_rule_text(model, md):
    """правило исполнения MD - из жёстких отказов blocks/shaft (md_rules) и числа валов MD паспорта (md - запись MD passport())"""
    ok, rej = md_rules()
    assert len(ok) == 1, ok
    return (f"исполнение MD (привод) {model}: жёсткие правила blocks/shaft.static_rules для приводного пакета - "
            + " и ".join(f"{DRIVE_RU[d]} ({', '.join(c)})" for d, c in rej.items())
            + f" запрещены, допустима только {DRIVE_RU[ok[0]]}. Оценка: строки посчитаны к точке генератора GS (model_point: мощность на "
            f"валу генераторного пакета, один выход), а не к MD (своя мощность на валу, {SHAFTS_RU[md['shafts']]})")


def conservative_key(r):
    """консервативность: TRL выше; класс охлаждения ниже (U < N < K ...); без флага ползучести; затем КПД на тонну"""
    f = parse(r["label"])
    return (-(r.get("trl") or 0), COOL_RANK.get(f["cls"], 9), CREEP_RANK.get(r.get("creep"), 1), -fit_of(r))


def profile_block(prof, path, md_text):
    d = load(path)
    rows = rows_of(path)
    by_trl = {}
    for r in rows:
        if r.get("trl") is not None:
            by_trl.setdefault(r["trl"], []).append(r)
    best_fit, best_eff = max(rows, key=fit_of), max(rows, key=lambda r: r["eff"])
    cons = min((r for r in rows if r.get("trl") is not None), key=conservative_key)
    front = pareto_eff_mass(rows)
    mdd = md_drives()
    md = [r for r in rows if parse(r["label"])["drive"] in mdd]
    det = [dict(uid=r["uid"], eff_el=r["eff_el"], mass_t=r["mass_t"], kpd_per_t=r["kpd_per_t"], trl=r["trl"], n_rpm=r["n_rpm"],
                interface=r["interface"], label=r["label"]) for r in d.get("detail_top") or []]
    return dict(
        file=rel(os.path.join(HERE, path)), profile=d["config"].get("profile") or "full (все блоки)", version=d["config"]["version"],
        space=d["config"]["space"], merge=d["merge"]["status"], evals=d["evals"], feasible=d["feasible"], feasible_share=d["feasible_share"],
        niches_feasible=d["niches"]["feasible"], rejects_top5=dict(list(d["rejects_top"].items())[:5]), rows_stored=len(rows),
        best_fit=brief(best_fit, prof), best_eff=brief(best_eff, prof), most_conservative=brief(cons, prof),
        best_fit_by_trl={str(t): brief(max(v, key=fit_of), prof) for t, v in sorted(by_trl.items())},
        best_fit_md=brief(max(md, key=fit_of), prof) if md else None,
        best_eff_md=brief(max(md, key=lambda r: r["eff"]), prof) if md else None,
        md_rule=dict(drives=mdd, rejects=md_rules()[1], text=md_text),
        best_eff_by_trl={str(t): dict(uid=max(v, key=lambda r: r["eff"])["uid"], eff_el=max(v, key=lambda r: r["eff"])["eff"],
                                      mass_t=max(v, key=lambda r: r["eff"])["mass"]) for t, v in sorted(by_trl.items())},
        pareto_eff_mass=[dict(uid=r["uid"], eff_el=r["eff"], mass_t=r["mass"], kpd_per_t=round(fit_of(r), 3), trl=r.get("trl"),
                              label=r["label"]) for r in front],
        pareto_trl_counts={str(t): sum(1 for r in front if r.get("trl") == t) for t in sorted({r.get("trl") for r in front}, key=str)},
        detail_top=det)


def earlier_block():
    out = {}
    for k, path in EARLIER.items():
        d = load(path)
        b = d.get("best") or {}
        rows = rows_of(path)
        be = max(rows, key=lambda r: r["eff"])
        out[k] = dict(file=rel(os.path.join(HERE, path)), version=(d.get("config") or {}).get("version"), evals=d.get("evals"),
                      feasible=d.get("feasible"), best_fit=dict(uid=b.get("uid"), kpd_per_t=b.get("fit"), eff_el=b.get("eff"),
                                                                mass_t=b.get("mass"), trl=b.get("trl"), label=b.get("label")),
                      best_eff_stored=dict(uid=be["uid"], eff_el=be["eff"], mass_t=be["mass"], trl=be.get("trl"), label=be["label"]))
    return out


def raw_facts():
    """из сводок v2.3: пункт TRL быстроходного вала (trl_items строк detail_top) и что значит флаг ползучести (правило top_no_creep,
    creep_cw) - для текста README, а не словами скрипта"""
    hs, creep = set(), set()
    LS, CR, CK = "detail_top", "top_no_creep", "creep_cw"        # где взяты: список строк с trl_items, правило и его ключ
    for p in PROFILES:
        d = load(V23[p])
        for r in d.get(LS) or []:
            for x in r.get("trl_items") or []:
                if x["tech"].startswith("сменная зубчатая пара"):
                    hs.add((x["tech"], x["trl"], x["basis"]))
        m = re.search(CK + r": ([^,]+),", (d.get(CR) or {}).get("rule") or "")
        if m:
            creep.add(m.group(1))
    assert len(hs) == 1 and len(creep) == 1, (hs, creep)
    (tech, trl, basis), = hs
    return dict(hs_shaft_trl=dict(tech=tech, trl=trl, basis=basis, source=f"{LS}[].trl_items сводок v2.3"),
                creep_flag=dict(text=creep.pop(), source=f"{CR}.rule сводок v2.3 ({CK})"))


# =========================================================================== стык пакета (gtu-dropin разд. 5 и порядок отбора разд. 6)
def fit_package(G1, W1, t1, pt, sc):
    """G1 - воздух, W1 - выхлоп, t1 - температура выхлопа, °C; pt - точка пакета (G0, W_exh0, EGT0); sc - сценарии SCEN.
    Возврат: приросты, множители потерь тракта и вердикт по сценариям («проходит» - dG ≤ alpha и dEGT ≤ dT)"""
    G0, W0, t0 = pt["G0"], pt["W_exh0"], pt["EGT0"]
    dG = G1 / G0 - 1.0
    dW = W1 / W0 - 1.0 if W1 is not None else None
    dT = t1 - t0 if t1 is not None else None
    out = dict(dG_pct=round(100 * dG, 2), dWexh_pct=None if dW is None else round(100 * dW, 2), dEGT=None if dT is None else round(dT, 1),
               dp_inlet_x=round((G1 / G0) ** 2, 3))
    if W1 is not None and t1 is not None:
        out.update(dp_exhaust_x=round((W1 / W0) ** 2 * (t1 + T0_K) / (t0 + T0_K), 3), exh_volume_x=round((W1 / W0) * (t1 + T0_K) / (t0 + T0_K), 3))
    flow = max(dG, dW if dW is not None else dG)
    out["verdict"] = {k: (None if dT is None else bool(flow <= v["alpha"] + 1e-12 and dT <= v["dT"] + 1e-9)) for k, v in sc.items()}
    passed = [k for k in ("строгий", "базовый", "мягкий") if out["verdict"].get(k)]
    out["tightest"] = passed[0] if passed else (None if dT is None else "не проходит")
    g_alt = pt.get("G0_inlet_pub")
    if g_alt:      # паспорт: воздух на входе опубликован 5,8 кг/с при выхлопе 6,54 - расхождение (notes паспорта); вход - к 5,8
        dGa = G1 / g_alt - 1.0
        flow_a = max(dGa, dW if dW is not None else dGa)
        va = {k: (None if dT is None else bool(flow_a <= v["alpha"] + 1e-12 and dT <= v["dT"] + 1e-9)) for k, v in sc.items()}
        pa = [k for k in ("строгий", "базовый", "мягкий") if va.get(k)]
        out["inlet_pub"] = dict(G0=g_alt, dG_pct=round(100 * dGa, 2), dp_inlet_x=round((G1 / g_alt) ** 2, 3), verdict=va,
                                tightest=pa[0] if pa else (None if dT is None else "не проходит"))
    return out


# знаки округления величин стыка пакета (blocks/evaluator.py): запись оценщика (blocks) и поле G строки сводки - G_air и W_exh 4, EGT_C 2;
# interface - G_air и W_exh 3, EGT_C 1, dG_pct и dWexh_pct 2, dEGT 1 (проценты и dEGT - от неокруглённых величин к точке пакета)
ND = dict(record=dict(G_air=4, W_exh=4, EGT_C=2), row=dict(G=4), interface=dict(G_air=3, W_exh=3, EGT_C=1, dG_pct=2, dWexh_pct=2, dEGT=1))


def flow_rule():
    """правило величин стыка пакета - из знаков ND (одно значение: правило в итоге и интервалы flow_bounds)"""
    R, N = ND["record"], ND["interface"]
    assert R["G_air"] == R["W_exh"] and N["G_air"] == N["W_exh"] and N["dG_pct"] == N["dWexh_pct"], ND
    return ("воздух G, выхлоп W и его температура T строки пакета - пересечение интервалов округления всех источников (запись оценщика "
            f"blocks: G_air и W_exh - {R['G_air']} {_pl(R['G_air'], 'знак', 'знака', 'знаков')}, EGT_C - {R['EGT_C']}; поле G строки сводки - "
            f"{ND['row']['G']}; interface: G_air и W_exh - {N['G_air']}, EGT_C - {N['EGT_C']}, dG_pct и dWexh_pct - {N['dG_pct']}, dEGT - "
            f"{N['dEGT']}); число - середина интервала, округление одно - при записи и печати")


def _span(*src):
    """интервал величины по источникам (значение, знаков после запятой, монотонная функция в величину): пересечение интервалов
    округления; источник без значения пропускается"""
    lo, hi = -float("inf"), float("inf")
    for v, nd, f in src:
        if v is None:
            continue
        h = 0.5 * 10.0 ** -nd
        a, b = sorted((f(v - h), f(v + h)))
        lo, hi = max(lo, a), min(hi, b)
    if not lo <= hi or lo == -float("inf") or hi == float("inf"):
        raise SystemExit(f"источники величины стыка пакета не согласуются или их нет: [{lo}, {hi}]")
    return [lo, hi]


def flow_bounds(pt, rec=None, it=None, G_row=None):
    """[низ, верх] воздуха G, выхлопа W (кг/с) и его температуры T (°C) строки пакета по всем источникам (flow_rule); pt - точка пакета
    (G0, W_exh0, EGT0), rec - запись оценщика (flow_record повтора), it - interface, G_row - поле G строки сводки"""
    rec, it, I = rec or {}, it or {}, (lambda x: x)
    R, N = ND["record"], ND["interface"]
    G = _span((rec.get("G_air"), R["G_air"], I), (G_row, ND["row"]["G"], I), (it.get("G_air"), N["G_air"], I),
              (it.get("dG_pct"), N["dG_pct"], lambda q: pt["G0"] * (1 + q / 100.0)))
    W = _span((rec.get("W_exh"), R["W_exh"], I), (it.get("W_exh"), N["W_exh"], I),
              (it.get("dWexh_pct"), N["dWexh_pct"], lambda q: pt["W_exh0"] * (1 + q / 100.0)))
    T = _span((rec.get("EGT_C"), R["EGT_C"], I), (it.get("EGT_C"), N["EGT_C"], I), (it.get("dEGT"), N["dEGT"], lambda q: pt["EGT0"] + q))
    return dict(G=G, W=W, T=T)


def mid(v):
    return 0.5 * (v[0] + v[1])


FLOW_EXACT = dict(G_air="G", W_exh="W", EGT_C="T")      # поле flow_exact повтора -> величина flow_bounds


def exact_bounds(fb, fe):
    """повтор острова: точные величины оценщика по геному (flow_exact) вместо интервала - каждая обязана лежать в пересечении
    интервалов округления всех источников (fb = flow_bounds записи оценщика и interface); иначе запись повтора не согласована"""
    out = {}
    for k, q in FLOW_EXACT.items():
        x = fe.get(k)
        if x is None or not fb[q][0] <= x <= fb[q][1]:
            raise SystemExit(f"flow_exact.{k} = {x} вне интервала округления источников {fb[q]} - пересобрать повтор: redetail")
        out[q] = [x, x]
    return out


class _RoundLog:
    """аргументы round() модуля во время одной оценки: величина до округления, знаки, результат (оценщик пишет G_air, W_exh, EGT_C
    округлёнными - точное значение остаётся только в аргументе round)"""

    def __init__(self, mod):
        self.mod, self.calls = mod, []

    def __enter__(self):
        import builtins
        self.prev = self.mod.__dict__.get("round")

        def logged(x, *nd):
            y = builtins.round(x, *nd)
            self.calls.append((x, nd[0] if nd else None, y))
            return y
        self.mod.round = logged
        return self

    def __exit__(self, *exc):
        if self.prev is None:
            del self.mod.round
        else:
            self.mod.round = self.prev
        return False


def flow_exact(calls, rec, it):
    """точные воздух, выхлоп и температура выхлопа одной оценки: то число, которое оценщик округлил и в запись blocks (ND record:
    4, 4 и 2 знака), и в interface (3, 3 и 1) - одно значение в обоих вызовах round; не одно или нет - SystemExit"""
    out = {}
    for k in FLOW_EXACT:
        a = {x for x, nd, y in calls if nd == ND["record"][k] and isinstance(x, float) and y == rec.get(k)}
        b = {x for x, nd, y in calls if nd == ND["interface"][k] and isinstance(x, float) and y == it.get(k)}
        xs = a & b
        if len(xs) != 1:
            raise SystemExit(f"точное {k} оценки не найдено однозначно в аргументах round blocks.evaluator: {sorted(xs)}")
        out[k] = float(xs.pop())
    return out


def pkg_at(fb, pt, sc):
    """fit_package в середине интервалов flow_bounds; G_air, W_exh, EGT_C - середины (4, 4 и 2 знака)"""
    r = fit_package(mid(fb["G"]), mid(fb["W"]), mid(fb["T"]), pt, sc)
    r.update(G_air=round(mid(fb["G"]), 4), W_exh=round(mid(fb["W"]), 4), EGT_C=round(mid(fb["T"]), 2))
    return r


def pkg_from_interface(it, pt, sc, G=None):
    """строка detail_top: interface (dG_pct, dWexh_pct, dEGT к точке пакета) и поле G строки сводки (4 знака, если есть) ->
    flow_bounds -> fit_package в середине интервалов"""
    r = pkg_at(flow_bounds(pt, it=it, G_row=G), pt, sc)
    r.update(P_margin_at_G_cap_pct=it.get("P_margin_at_G_cap_pct"),
             basis="detail_top сводки (запись с деталями при слиянии AWS)" + (" и поле G строки" if G is not None else ""))
    return r


BASIS_REPLAY = "повтор острова: точные величины оценщика по геному (flow_exact - в интервалах округления flow_record и interface)"


# =========================================================================== повтор острова
class _Found(Exception):
    pass


class _Catch:
    """обёртка оценщика острова: на пакете с целевым uid - запомнить геном и остановить остров"""

    def __init__(self, ev, uid):
        self.ev, self.uid, self.genome, self.n = ev, uid, None, 0

    def map(self, G, kv, uids):
        res = self.ev.map(G, kv, uids)
        self.n += len(uids)
        if self.uid in uids:
            self.genome = [float(v) for v in G[uids.index(self.uid)]]
            self.compact = res[uids.index(self.uid)][0]
            raise _Found
        return res


def replay(profile, uid, workers=1, log=print):
    import process_elites as PEL
    import process_space as PS
    from evo.core import islands as EI
    want = profile if profile != "full" else ""
    if PS.PROFILE != want:
        raise SystemExit(f"GTU_PROCESS_PROFILE={PS.PROFILE!r}, нужен {want!r} (как в задаче AWS профиля {profile})")
    d = load(V23[profile])
    c = d["config"]
    kv, isl, num = uid.split(":")
    isl, num = int(isl), int(num)
    if PS.space_hash() != c["space"]:
        raise SystemExit(f"отпечаток пространства {PS.space_hash()} != {c['space']} сводки")
    cfg = PEL.run_config(kv, c["n_islands"], c["evals"], c["init_frac"], c["batch"], c["seed"])
    h = EI.config_hash(cfg)
    if h != d["merge"]["config_hash"]:
        raise SystemExit(f"отпечаток конфигурации {h} != {d['merge']['config_hash']} сводки")
    seeds = PEL.seed_genomes(kv)
    n_init = int(round(c["init_frac"] * c["evals"]))
    t0 = time.time()
    ev = PEL.Evaluator(workers)
    cat = _Catch(ev, uid)
    try:
        if num < len(seeds) + n_init:          # затравки и фаза «по индексу» - по номеру, без острова
            G = seeds[num] if num < len(seeds) else PS.genomes(isl * n_init + num - len(seeds), 1, kv, c["seed"])[0]
            cat.genome = [float(v) for v in G]
            cat.n = 0
        else:
            PEL.run_island(isl, kv, c["evals"], c["init_frac"], c["batch"], c["seed"], cat, log=log, seeds=seeds)
    except _Found:
        pass
    finally:
        ev.close()
    if cat.genome is None:
        raise SystemExit(f"{uid}: номер вне острова")
    return dict(uid=uid, profile=profile, genome=[round(v, 12) for v in cat.genome], evals_replayed=cat.n,
                wall_s=round(time.time() - t0, 1), config_hash=h, space=c["space"], workers=int(workers))


def detail(profile, uid, genome):
    """запись с деталями по геному (профиль - из окружения процесса) и стык пакета Saturn 20 GS"""
    import process_eval as PE
    from blocks import _track as T
    from blocks import evaluator as BE
    with _RoundLog(BE) as lg:
        rec = PE.evaluate(genome, KV, detail=True, uid=uid)
    pt = T.package_target(KV)
    bl = rec.get("blocks") or {}
    it = bl.get("interface") or {}
    sz = bl.get("sizing") or {}
    env = (sz.get("engine") or {}).get("envelope") or {}
    hx = sz.get("hx") or {}
    tr = bl.get("trl") or {}
    out = dict(feasible=rec["feasible"], eff_el=rec.get("eff_el"), eff_shaft=rec.get("eff_shaft"), mass_t=rec.get("mass_t"),
               kpd_per_t=rec.get("kpd_per_t"), fitness=rec.get("fitness"), trl=rec.get("trl"), parts=rec.get("parts"), pnp=rec.get("pnp"),
               label=rec.get("label"), life_x2_h=rec.get("life_hot_min_x2_h"), n_rpm=rec.get("n_rpm"),
               trl_limiting=[x["tech"] for x in tr.get("items", []) if x["trl"] == tr.get("min")], warnings=rec.get("warnings"),
               reject=rec.get("reject"), engine_full_t=rec.get("engine_full_t"), mass_noframe_t=rec.get("mass_noframe_t"),
               hx_t=rec.get("hx_t"), frame_t=rec.get("frame_t"), L_engine_m=rec.get("L_engine"), D_case_max_m=rec.get("D_case_max"),
               envelope_m=dict(L=env.get("L"), W=env.get("W"), H=env.get("H")) if env else None,
               hx={k: dict(V_core_m3=v.get("V_core_m3"), mass_kg=v.get("mass_kg"), A_m2=v.get("A_m2")) for k, v in hx.items()
                   if isinstance(v, dict)} or None,
               plugplay=(bl.get("plugplay") or {}).get("states"),
               compressor=[{k: x.get(k) for k in ("type", "pi", "eta_p", "D2_m", "U2_ms", "mat")}
                           for x in (bl.get("blocks", {}).get("compressor", {}).get("stages") or [])],
               turbine=bl.get("blocks", {}).get("turbine", {}).get("geometry"), trl_items=tr.get("items", []),
               mass_top_rows=[[x["name"], round(x["mass_kg"])] for x in ((rec.get("mass") or {}).get("rows") or [])[:8]],
               life_hot_h=rec.get("life_hot_h"), creep=rec.get("creep"),
               package_point=dict(model=pt["model"], variant=pt["variant"], P_kW=pt["P_kW"], P_shaft_kW=pt["P_shaft_kW"], G0=pt["G0"],
                                  W_exh0=pt["W_exh0"], EGT0=pt["EGT0"], n_pkg=pt["n_pkg"], pkg_LWH=[pt["pkg_L"], pt["pkg_W"], pt["pkg_H"]]))
    if it:
        out["interface"] = dict(G_air=it.get("G_air"), dG_pct=it.get("dG_pct"), W_exh=it.get("W_exh"), dWexh_pct=it.get("dWexh_pct"),
                                W_exh_cap=it.get("W_exh_cap"), EGT_C=it.get("EGT_C"), dEGT=it.get("dEGT"),
                                P_margin_at_G_cap_pct=it.get("P_margin_at_G_cap_pct"))
        # точнее interface (воздух и выхлоп - 3 знака, температура - 1): те же величины записи оценщика (blocks: 4 и 2 знака)
        out["flow_record"] = dict(G_air=bl.get("G_air"), W_exh=bl.get("W_exh"), EGT_C=bl.get("EGT_C"))
        # точные величины той же оценки (аргументы round оценщика); сверка - в интервалах округления всех источников
        out["flow_exact"] = flow_exact(lg.calls, out["flow_record"], it)
        pk = dict(pt, G0_inlet_pub=passport()["GS"]["inlet_airflow_kg_s"])
        fb = exact_bounds(flow_bounds(pk, rec=out["flow_record"], it=it), out["flow_exact"])
        out["package"] = fit_package(mid(fb["G"]), mid(fb["W"]), mid(fb["T"]), pk, scen())
        if env:
            W, H = pt["pkg_W"], pt["pkg_H"]
            out["package"]["envelope_vs_pkg"] = dict(pkg_LWH_m=[pt["pkg_L"], W, H], W_m=env.get("W"), H_m=env.get("H"),
                                                     W_fits=env.get("W") is not None and float(env["W"]) <= W,
                                                     H_fits=env.get("H") is not None and float(env["H"]) <= H)
    return out


# =========================================================================== итог
def trl_limiting(items, trl):
    """пункты TRL, равные TRL концепции (что его ограничивает), без повторов: «rdc» и «камера: RDC» - один пункт «камера RDC»"""
    out, seen = [], {}
    for x in items:
        if trl is None or x.get("trl") != trl:
            continue
        t = x["tech"]
        key = t.split(": ", 1)[-1].lower().replace(" ", "_")
        disp = ("камера " + t.split(": ", 1)[1]) if t.startswith("камера: ") else t.replace("_", " ")
        if key in seen:
            if disp.startswith("камера "):
                out[seen[key]] = disp
            continue
        seen[key] = len(out)
        out.append(disp)
    return out


def replay_checks(dd, r):
    """повтор воспроизвёл строку сводки: КПД на тонну, КПД на клеммах и масса записи повтора против строки ([повтор, сводка, допуск])"""
    chk = dict(fitness=[dd.get("fitness"), r["fit"], 1e-3], eff_el=[dd.get("eff_el"), r["eff"], 1e-3], mass_t=[dd.get("mass_t"), r["mass"], 1e-4])
    return chk, all(a is not None and abs(a - s_) <= tol for a, s_, tol in chk.values())


_NUMW = {2: "двух", 3: "трёх", 4: "четырёх"}
MAT_GEN = {"SC": "монокристалла"}       # сплав турбины - словом после «без» (остальные - марка)


def turbine_materials(prof):
    """материалы турбины профиля process_space.PROFILES (full - правил нет): способы колеса турбины и горячей части семей изготовления,
    которые допускают гены make, forge и tc профиля (с запасом), сплавы колеса (tmat; без правила - все сплавы способа funnel_space.MAT_TW)
    и сплав рабочей лопатки 1-й ступени (st1)"""
    import process_space as PS
    from blocks import _track as T
    FS = T.FS()                        # funnel_space, как его берёт decode
    P = {} if prof == "full" else PS.PROFILES[prof]
    opts = {g["id"]: g["opts"] for g in PS.GENES if g["id"] in ("forge", "tc")}
    fams = list(P.get("make", PS.MAKE_GENE))
    fams += [PS.FORGED_INVEST] if any(o != "нет" for o in P.get("forge", opts["forge"])) else []
    fams += [PS.TC_PRACTICE] if PS.TC_PRACTICE in P.get("tc", opts["tc"]) else []
    makes = sorted({PS.MAKE[f][k] for f in fams for k in ("turb_make", "hot_make")})
    tm = sorted({PS.MAKE[f]["turb_make"] for f in fams})
    mats = [m for t in tm for m in FS.MAT_TW[t] if m in P.get("tmat", FS.MAT_TW[t])] + list(P.get("st1") or [])
    return dict(makes=makes, turb_make=tm, mats=mats, all_cast=FS.MAT_TW["литьё"])


def narrow_text():
    """«литьё K418, без CM247LC, монокристалла и печати»: материалы турбины первого профиля PROFILES - строго уже каждого следующего"""
    tms = {p: turbine_materials(p) for p in PROFILES}
    a = tms[PROFILES[0]]
    assert a["makes"] == a["turb_make"] == ["литьё"] and all(set(a["mats"]) < set(tms[p]["mats"]) for p in PROFILES[1:]), tms
    assert any("печать" in tms[p]["makes"] for p in PROFILES[1:])
    off = [MAT_GEN.get(m, m) for m in a["all_cast"] if m not in a["mats"]] + ["печати"]
    return f"{a['turb_make'][0]} {', '.join(a['mats'])}, без {', '.join(off[:-1])} и {off[-1]}"


def candidates(prof, rep, pt, sc):
    """три кандидата: лучший КПД на клеммах, лучший КПД на тонну, самый консервативный по TRL (по всем профилям v2.3)"""
    allr = [(p, r) for p in PROFILES for r in rows_of(V23[p])]
    p1, r1 = max(allr, key=lambda x: x[1]["eff"])
    p2, r2 = max(allr, key=lambda x: fit_of(x[1]))
    p3, r3 = min(((p, r) for p, r in allr if r.get("trl") is not None),
                 key=lambda x: (conservative_key(x[1])[0], PROFILES.index(x[0])) + conservative_key(x[1])[1:])
    # пояснения выбора - из самого правила: число сводок, порядок профилей, классы охлаждения от первого до старшего среди строк
    # наибольшего TRL (порядок COOL_RANK)
    src = f"среди сохранённых строк всех {_NUMW[len(PROFILES)]} сводок v2.3"
    top = max((parse(r["label"])["cls"] for _, r in allr if r.get("trl") == r3.get("trl")), key=lambda c: COOL_RANK.get(c, 9))
    cl = " < ".join(c for c in sorted(COOL_RANK, key=COOL_RANK.get) if COOL_RANK[c] <= COOL_RANK[top])
    out = []
    for role, p, r, why in (
            ("лучший КПД на клеммах", p1, r1, f"наибольший КПД на клеммах {src}"),
            ("лучший КПД на тонну", p2, r2, f"наибольший КПД на тонну (цель MAP-Elites) {src}"),
            ("самый консервативный по TRL", p3, r3,
             f"наибольший TRL; при равенстве - профиль по порядку {', '.join(PROFILES)} ({PROFILES[0]} - самый узкий по материалам турбины: "
             f"{narrow_text()}), ниже класс охлаждения турбины ({cl}), без флага ползучести, затем КПД на тонну")):
        b = brief(r, p)
        b.update(role=role, why=why)
        if r.get("interface"):
            b["package"] = pkg_from_interface(r["interface"], pt, sc, G=r.get("G"))
            dt = next((x for x in load(V23[p]).get("detail_top") or [] if x["uid"] == r["uid"]), None)
            if dt:
                b["detail_top"] = {k: dt.get(k) for k in ("compressor", "turbine", "trl_items", "warnings", "L_engine", "D_case_max", "engine_t",
                                                          "mass_top_rows", "life_hot_h", "service", "reproduced")}
                b["trl_limiting"] = trl_limiting(dt.get("trl_items") or [], r.get("trl"))
        rp = rep.get(r["uid"])
        if rp:
            b["replay"] = {k: rp[k] for k in ("evals_replayed", "wall_s", "config_hash", "workers", "command") if k in rp}
            dd = rp["detail"]
            b["replay"]["checks"], b["replay"]["reproduced"] = replay_checks(dd, r)
            b["replay"]["genome"] = rp["genome"]
            b["trl_limiting"] = trl_limiting(dd.get("trl_items") or [], dd.get("trl"))
            b["detail"] = rp["detail"]
            it = rp["detail"].get("interface")
            if it:
                if not (rp["detail"].get("flow_record") and rp["detail"].get("flow_exact")):
                    raise SystemExit(f"повтор {r['uid']}: нет flow_record или flow_exact (запись оценщика) - пересобрать: "
                                     "kv1_v23_summary.py redetail")
                fb = exact_bounds(flow_bounds(pt, rec=rp["detail"]["flow_record"], it=it), rp["detail"]["flow_exact"])
                b["package"] = dict(pkg_at(fb, pt, sc), P_margin_at_G_cap_pct=it.get("P_margin_at_G_cap_pct"),
                                    envelope_vs_pkg=(rp["detail"].get("package") or {}).get("envelope_vs_pkg"),
                                    basis=BASIS_REPLAY)
        out.append(b)
    return out


def inlet_pub_rule(gs):
    """правило «к опубликованному входу» - из паспорта GS (число и цитата источника - те же, что в разделе README)"""
    return (f"воздух к опубликованному входу {_fmt(gs['inlet_airflow_kg_s'], 1)} кг/с (паспорт: «{_q(gs['sources']['inlet_airflow_kg_s'], 'Inlet Airflow')}», "
            f"расходится с выхлопом {_fmt(gs['exh_flow_kg_s'], 2)} кг/с - сверить с изготовителем), выхлоп - к {_fmt(gs['exh_flow_kg_s'], 2)}")


def n_rpm_rule(gs):
    """правило отношения частоты вала - к максимальной опубликованной частоте турбины GS (цитата источника - как в разделе README)"""
    return (f"частота вала / максимальная опубликованная частота турбины GS («{_q(gs['sources']['out_rpm'], 'Max. Speed')}»); номинальная "
            "частота входа редуктора пакета не опубликована - отношение к номиналу неизвестно (оценка)")


def detail_top_fit(pt, sc):
    """посадка всех строк detail_top четырёх сводок (запись с деталями при слиянии) - сколько проходит каждый сценарий"""
    rows = []
    for p in PROFILES:
        G_row = {r["uid"]: r.get("G") for r in rows_of(V23[p])}         # воздух строки сводки (4 знака) - точнее interface.dG_pct
        for r in load(V23[p]).get("detail_top") or []:
            f = pkg_from_interface(r["interface"], pt, sc, G=G_row.get(r["uid"]))
            pr, t41 = label_nums(r["label"])
            rows.append(dict(profile=p, uid=r["uid"], eff_el=r["eff_el"], mass_t=r["mass_t"], trl=r["trl"], n_rpm=r["n_rpm"],
                             PR=pr, T41=t41, cool=parse(r["label"])["cls"], G_air=G_row.get(r["uid"]), interface=r["interface"],
                             dG_pct=f["dG_pct"], dWexh_pct=f["dWexh_pct"], dEGT=f["dEGT"], EGT_C=f["EGT_C"], tightest=f["tightest"],
                             dG_pct_inlet_pub=f["inlet_pub"]["dG_pct"], tightest_inlet_pub=f["inlet_pub"]["tightest"],
                             dp_inlet_x=f["dp_inlet_x"], dp_exhaust_x=f["dp_exhaust_x"], P_margin_at_G_cap_pct=f["P_margin_at_G_cap_pct"]))
    order = ("строгий", "базовый", "мягкий")
    cnt = {k: sum(1 for r in rows if r["tightest"] in order[:i + 1]) for i, k in enumerate(order)}
    groups = []     # что делает выхлоп горячим: π, T41 и класс охлаждения по самому узкому проходимому сценарию (или «не проходит»)
    for k in order + ("не проходит",):
        rr = [r for r in rows if r["tightest"] == k]
        if rr:
            groups.append(dict(tightest=k, n=len(rr), dEGT=_rng([r["dEGT"] for r in rr]), PR=_rng([r["PR"] for r in rr]),
                               T41=_rng([r["T41"] for r in rr]),
                               cool={c: dict(n=sum(1 for r in rr if r["cool"] == c), PR=_rng([r["PR"] for r in rr if r["cool"] == c]),
                                             T41=_rng([r["T41"] for r in rr if r["cool"] == c]), dG_pct=_rng([r["dG_pct"] for r in rr if r["cool"] == c]))
                                     for c in sorted({r["cool"] for r in rr})}))
    cnt_pub = {k: sum(1 for r in rows if r["tightest_inlet_pub"] in order[:i + 1]) for i, k in enumerate(order)}
    return dict(rows=rows, n=len(rows), flow_rule=flow_rule(), pass_counts=cnt, pass_counts_inlet_pub=cnt_pub, egt_groups=groups,
                inlet_pub_rule=inlet_pub_rule(passport()["GS"]),
                dG_pct_inlet_pub=[min(r["dG_pct_inlet_pub"] for r in rows), max(r["dG_pct_inlet_pub"] for r in rows)],
                ranges=dict(dG_pct=[min(r["dG_pct"] for r in rows), max(r["dG_pct"] for r in rows)],
                            dWexh_pct=[min(r["dWexh_pct"] for r in rows), max(r["dWexh_pct"] for r in rows)],
                            dEGT=[min(r["dEGT"] for r in rows), max(r["dEGT"] for r in rows)]))


# =========================================================================== воронка: что есть для KV-1 и чего нет (только чтение)
FUN = os.path.join(GTU, "funnel")
LEDGER = os.path.join(GTU, "platform", "aws", "ledger.jsonl")


PRICE_KEYS = ("spot_usd_h", "ebs_usd_h", "ip_usd_h")     # цены машины в записи launch журнала: спот, диск, IPv4 (долл./ч)


def run_cost(run_suffix, exact=False):
    """стоимость прогона по журналу раннера: машинное время (launch -> end) × (спот + диск + IPv4) + передача (xfer_usd события).
    exact=True - ещё и неокруглённые машино-минуты и стоимость (для смет, чтобы не округлять дважды)"""
    L, E = {}, {}
    with open(LEDGER, encoding="utf-8") as f:
        for line in f:
            if run_suffix not in line:
                continue
            d = json.loads(line)
            if not str(d.get("run_id", "")).endswith(run_suffix):
                continue
            if d["ev"] == "launch":
                L[d["iid"]] = d
            elif d["ev"] == "end":
                E[d["iid"]] = d
    mach, comp, xfer = [], 0.0, 0.0
    for iid, d in L.items():
        h = (E[iid]["t_end"] - d["t_launch"]) / 3600.0
        c = h * sum(d[k] for k in PRICE_KEYS)
        comp += c
        xfer += d.get("xfer_usd") or 0.0
        mach.append(dict(job=d["job"], region=d["region"], itype=d["itype"], min=round(h * 60, 2), usd=round(c, 4), xfer_usd=d.get("xfer_usd")))
    run_id = next(iter(L.values()))["run_id"] if L else None
    mins = sum((E[i]["t_end"] - d["t_launch"]) / 60.0 for i, d in L.items())
    out = dict(run_id=run_id, machines=sorted(mach, key=lambda m: m["job"]), machine_min=round(mins, 2),
               compute_disk_ip_usd=round(comp, 3), transfer_usd=round(xfer, 3), total_usd=round(comp + xfer, 3),
               rule=f"журнал раннера {os.path.basename(LEDGER)}: (t_end - t_launch) × ({' + '.join(PRICE_KEYS)}) по машинам + xfer_usd")
    return (out, dict(machine_min=mins, usd=comp, xfer=xfer)) if exact else out


def pct(x, n):
    return f"{100 * x:.{n}f}".replace(".", ",")


def l0_file(rel_path):
    d = json.load(open(os.path.join(FUN, rel_path), encoding="utf-8"))
    conv = (d.get("convergence") or {}).get("rows") or []
    growth = []
    conv = [r for r in conv if r["N"] <= d["n"]]          # строки с N больше выборки повторяют полную выборку
    for a, b in zip(conv, conv[1:]):
        if b.get("new_feasible_niches_vs_half") is not None and a.get("feasible_niches"):
            growth.append(dict(N=b["N"], new_niches=b["new_feasible_niches_vs_half"], niches_half=a["feasible_niches"],
                               share=round(b["new_feasible_niches_vs_half"] / a["feasible_niches"], 4)))
    t = d.get("timing") or {}
    calls = t.get("calls") or []
    core_s = sum(c["elapsed_s"] * c["workers"] for c in calls)
    return dict(file=f"routes/gtu/funnel/{rel_path}", kv=d["kv"], n=d["n"], code_sha=d["merge_checks"].get("code_sha"),
                feasible=d["summary"]["feasible"], feasible_share=d["summary"]["feasible_share"],
                selected=d["selection"]["n_selected"], target=d["selection"]["target"], feasible_niches=d["selection"]["feasible_niches"],
                k_per_niche=d["selection"].get("K_per_niche"), target_exceeded=d["selection"].get("target_exceeded"),
                reasons=d["selection"].get("reasons"),
                convergence_growth=growth, machine_calls=len(calls), elapsed_s_sum=round(sum(c["elapsed_s"] for c in calls), 1),
                core_s_per_concept=round(core_s / d["n"], 5) if calls else None)


ROOT = os.path.dirname(os.path.dirname(GTU))
HELD = os.path.join(ROOT, ".agent", "held", "2026-12-10")
HELD_PATCHES = ["0001-l1-v35-r5-calib.patch", "0002-l1-v36-disc-rules.patch"]
HELD_STATUS = re.compile(r"^\*\*Статус \((\d\d\.\d\d\.\d{4})\): применено\.\*\*", re.M)      # строка статуса README отложенных патчей
# отпечаток кода L0 (funnel_l0.code_sha), при котором написан план воронки: патчи HELD_PATCHES применены (статус README
# .agent/held/2026-12-10), на этом коде собран файл задач уровня 0 v3e KV-3 (jobs_l0_v3e_kv3.json, input.l0_code_sha). Код L0
# изменился - summary откажет: обновить план (пункты 1-2, «Нет» про профиль и отпечаток) и это значение, затем summary и readme
PLAN_CODE_SHA = "a669a9fe45edc6cb"
# уровень 0 v3e KV-3 (jobs_l0_v3e_kv3.json) посчитан: прогон V3E_KV3_RUN - запуск и конец каждой машины и конец прогона в журнале
# раннера ledger.jsonl, итоги и отбор - V3E_KV3_RESULTS и V3E_KV3_SELECT на коде PLAN_CODE_SHA. Прогон не закончен или итогов нет -
# план (пункт 1) устарел: summary откажет - обновить план, затем summary и readme
V3E_KV3_RUN = "20261219T145919Z-c112"
V3E_KV3_RESULTS = "l0_aws_v3e/funnel_l0_results_KV-3_n200000.json"
V3E_KV3_SELECT = "l0_aws_v3e/funnel_l0_select_KV-3_n200000.json"
# уровень 1 v3.6 KV-3: файл задач L1_V36_JOBS (make_jobs_l1.py --v36) собран на отборе V3E_KV3_SELECT и посчитан. Прогон - в журнале
# раннера: run_start, в списке jobs которого есть задачи файла с префиксом L1_V36_JOB, и все события этого прогона (общее имя l1-starts2x
# шестой задачи считается только внутри него - прежние прогоны L1 тоже его запускали); дата и стоимость - из журнала, итоги слияния -
# каталог --out-dir команды merge файла задач. Прочность CalculiX (fea_file профиля v36) - состояние из журнала и ветки (fea_status:
# последний run_start задачи, его run_end, итоги FEA_RESULTS под L1_V36_FEA_GLOB, повторное слияние): «собран, не запущен» / «запущен» /
# «не удался» / «посчитан, итогов в ветке нет» / «посчитан» меняется перегенерацией summary и readme, без правки кода. Файла задач нет,
# он не на этом отборе, прогон не посчитан или не сходится с файлом задач - план (пункт 1) устарел: summary откажет - обновить план, затем
# summary и readme
L1_V36_JOBS = "jobs_l1_v36.json"
L1_V36_JOB = "l1-v36-"
L1_MERGE_CHECKS = ("missing", "duplicate_same", "duplicate_conflict", "meta_mismatch", "index_errors", "unreadable")   # merge_checks итога L1: пусто


def v3e_run_status(run_id=V3E_KV3_RUN):
    """прогон v3e KV-3 по журналу раннера и файлам ветки. «Посчитан» - у каждой запущенной машины есть конец с исходом done, есть конец
    прогона (run_end), итоги и отбор лежат в ветке на коде PLAN_CODE_SHA и число отбора итога = записям отбора; иначе SystemExit"""
    ev, launch, end = {}, set(), {}
    with open(LEDGER, encoding="utf-8") as f:
        for line in f:
            if run_id in line:
                d = json.loads(line)
                if d.get("run_id") == run_id:
                    ev[d["ev"]] = ev.get(d["ev"], 0) + 1
                    if d["ev"] == "launch":
                        launch.add(d["iid"])
                    elif d["ev"] == "end":
                        end[d["iid"]] = d.get("outcome")
    why = []
    if not launch or set(end) != launch or not ev.get("run_end"):
        why.append(f"в ledger.jsonl нет запуска, конца каждой машины или конца прогона (машин {len(launch)}, концов {len(end)}, "
                   f"run_end {ev.get('run_end', 0)})")
    if any(o != "done" for o in end.values()):
        why.append(f"исходы машин {sorted(set(end.values()))}, не только done")
    miss = [f for f in (V3E_KV3_RESULTS, V3E_KV3_SELECT) if not os.path.exists(os.path.join(FUN, f))]
    if miss:
        why.append(f"нет {', '.join(miss)}")
    if why:
        raise SystemExit(f"уровень 0 v3e KV-3 ({run_id}) не посчитан: {'; '.join(why)} - обновить план воронки (пункт 1), затем summary и readme")
    res = l0_file(V3E_KV3_RESULTS)
    sel = json.load(open(os.path.join(FUN, V3E_KV3_SELECT), encoding="utf-8"))
    if (res["code_sha"], sel["code_sha"]) != (PLAN_CODE_SHA, PLAN_CODE_SHA) or res["selected"] != len(sel["selected"]) or res["kv"] != sel["kv"]:
        raise SystemExit(f"итоги и отбор v3e KV-3 не на коде плана {PLAN_CODE_SHA} или не согласованы: итог {res['code_sha']} "
                         f"(отбор {res['selected']}), отбор {sel['code_sha']} ({len(sel['selected'])} записей) - обновить план воронки")
    d = re.match(r"(\d{4})(\d\d)(\d\d)T", run_id)
    return dict(run_id=run_id, status="посчитан", date=f"{d.group(3)}.{d.group(2)}.{d.group(1)}", ledger_events=ev, machines=len(launch),
                results=res, select=dict(file=f"routes/gtu/funnel/{V3E_KV3_SELECT}", kv=sel["kv"], n=len(sel["selected"]), code_sha=sel["code_sha"]),
                source=f"журнал раннера {os.path.basename(LEDGER)} и файлы {os.path.dirname(V3E_KV3_RESULTS)}/ ветки")


def _day(ts):
    """дата события журнала раннера (ts - секунды UTC) - ДД.ММ.ГГГГ"""
    return time.strftime("%d.%m.%Y", time.gmtime(ts))


def ledger_runs(names):
    """прогоны журнала раннера с задачами names: run_start, в списке jobs которого есть задача из names, или событие задачи из names
    (launch, budget, end - поле job). Возврат {run_id: dict(ts, jobs, ev, launch, end, results)}: ts и jobs - из run_start (нет - None),
    ev - число событий по видам, launch {iid: задача}, end {iid: исход}, results - итоги run_end. Собираются все события прогона - так общее
    имя задачи (l1-starts2x) считается только внутри прогона с задачами names, а не по всему журналу"""
    names = set(names)
    recs = []
    with open(LEDGER, encoding="utf-8") as f:
        for line in f:
            recs.append(json.loads(line))
    ids = {d.get("run_id") for d in recs
           if d.get("job") in names or (d.get("ev") == "run_start" and names & set(d.get("jobs") or []))}
    runs = {}
    for d in recs:
        if d.get("run_id") not in ids:
            continue
        r = runs.setdefault(d.get("run_id"), dict(ts=None, jobs=None, ev={}, launch={}, end={}, results=None))
        r["ev"][d["ev"]] = r["ev"].get(d["ev"], 0) + 1
        if d["ev"] == "run_start":
            r["ts"], r["jobs"] = d["ts"], list(d.get("jobs") or [])
        elif d["ev"] == "launch":
            r["launch"][d["iid"]] = d["job"]
        elif d["ev"] == "end":
            r["end"][d["iid"]] = d.get("outcome")
        elif d["ev"] == "run_end":
            r["results"] = d.get("results") or {}
    return runs


# итоги CalculiX уровня 1 v3.6 в ветке: FEA_RESULTS на любой глубине каталогов FUN/L1_V36_FEA_GLOB (раннер кладёт их в
# <каталог>/fea_<run_id>/ с меткой FEA_DONE, merge.final файла задач ждёт aws/l1_v36_fea/); повторные слияния merge_l1 --remerge-csv -
# FUN/L1_V36_REMERGE_GLOB, к итогу CalculiX - по inputs.fea_results
L1_V36_FEA_GLOB = os.path.join("aws", "l1_v36*")
L1_V36_REMERGE_GLOB = "*remerge*.json"
FEA_RESULTS = "funnel_l1_fea_results.json"
FEA_DONE = "_DONE.json"


def _sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def fea_results_in_branch(cases_file, case_keys):
    """итоги CalculiX уровня 1 v3.6 в ветке: FEA_RESULTS под FUN/L1_V36_FEA_GLOB (пустой каталог итогом не считается). У каждого - прогон
    и задача из метки FEA_DONE рядом (метки нет - None). Итог не того входа (input - не файл случаев cases_file, n - не число итогов, ключи
    итогов - не ключи случаев case_keys) - SystemExit"""
    out = []
    for p in sorted(glob.glob(os.path.join(FUN, L1_V36_FEA_GLOB, "**", FEA_RESULTS), recursive=True)):
        d = json.load(open(p, encoding="utf-8"))
        keys = [x.get("key") for x in d.get("results") or []]
        if d.get("input") != os.path.basename(cases_file) or d.get("n") != len(keys) or sorted(keys) != sorted(case_keys):
            raise SystemExit(f"итог CalculiX {rel(p)} - не случаев {cases_file} (вход {d.get('input')}, n {d.get('n')}, итогов {len(keys)}, "
                             f"случаев {len(case_keys)}) - обновить план воронки (пункт 1)")
        done = os.path.join(os.path.dirname(p), FEA_DONE)
        tag = json.load(open(done, encoding="utf-8")) if os.path.exists(done) else {}
        out.append(dict(file=rel(p), path=p, run_id=tag.get("run_id"), job=tag.get("job"), sha256=_sha(p)))
    return out


def remerge_of(found, l1):
    """повторное слияние merge_l1 --remerge-csv (FUN/L1_V36_REMERGE_GLOB), сделанное из итога CalculiX found (inputs.fea_results), - не
    больше одного; его CSV - CSV слияния уровня 1 v3.6 l1 (путь и sha256), итог CalculiX - тот же по sha256, записей - M, допустимых до
    правила - прошедших правила v3.6. Иначе SystemExit. Нет такого файла - None"""
    paths = {os.path.normpath(x["path"]): x["sha256"] for x in found}
    out = []
    for p in sorted(glob.glob(os.path.join(FUN, L1_V36_REMERGE_GLOB))):
        d = json.load(open(p, encoding="utf-8"))
        i, c = d.get("inputs") or {}, d.get("counts") or {}
        src = os.path.normpath(os.path.join(FUN, i.get("fea_results") or ""))
        if src not in paths:
            continue
        pairs = [("CSV", os.path.normpath(os.path.join(FUN, i.get("csv") or "")), os.path.normpath(l1["csv"])),
                 ("sha256 CSV", i.get("csv_sha256"), _sha(l1["csv"])), ("sha256 итога CalculiX", i.get("fea_results_sha256"), paths[src]),
                 ("записей", c.get("records"), l1["M"]), ("допустимых до правила", c.get("feasible_before"), l1["feasible"])]
        diff = [f"{k}: {a!r} != {b!r}" for k, a, b in pairs if a != b]
        if diff:
            raise SystemExit(f"повторное слияние {rel(p)} не сходится с итогом уровня 1 v3.6: {'; '.join(diff)} - обновить план воронки (пункт 1)")
        out.append(dict(file=rel(p), feasible_before=c["feasible_before"], feasible_after=c["feasible_after"], rejected_life=c["rejected_life"],
                        rejected_burst=c["rejected_burst"], life_min_h=(d.get("rule") or {}).get("life_min_h")))
    if len(out) > 1:
        raise SystemExit(f"повторных слияний итога CalculiX уровня 1 v3.6 несколько ({', '.join(x['file'] for x in out)}) - обновить план воронки")
    return out[0] if out else None


FEA_STATES = ("собран, не запущен", "запущен", "не удался", "посчитан, итогов в ветке нет", "посчитан")


def fea_status(names, cases_file, case_keys, l1):
    """состояние прочности CalculiX уровня 1 v3.6 (задачи names) по журналу раннера и ветке. Решает последний по времени run_start задач:
    событий нет - «собран, не запущен»; run_start без run_end - «запущен»; run_end со статусом ok у каждой задачи - «посчитан», если
    итог в ветке (fea_results_in_branch: метка FEA_DONE с run_id этого прогона или итог без метки), иначе «посчитан, итогов в ветке нет»;
    run_end с другим статусом задачи - «не удался». Посчитан и есть повторное слияние с этим итогом (remerge_of) - его счёт допустимых.
    Журнал и ветка не сходятся - события задачи без run_start, итог с меткой другого прогона или задачи, итог без запуска или при
    прогоне не со статусом ok, разные итоги - SystemExit. l1 - CSV, M и прошедшие правила слияния уровня 1 v3.6 (для remerge_of)"""
    runs = ledger_runs(names)
    started = sorted((r["ts"], rid) for rid, r in runs.items() if r["ts"] is not None)
    last = started[-1][1] if started else None
    r = runs.get(last)
    run_status = None if r is None or r["results"] is None else {n: (r["results"].get(n) or {}).get("status") for n in names}
    ok = run_status is not None and all(v == "ok" for v in run_status.values())
    found = fea_results_in_branch(cases_file, case_keys)
    why = []
    if len(started) != len(runs):
        why.append(f"прогонов с событиями задачи без run_start {len(runs) - len(started)}")
    why += [f"итог {x['file']} - прогона {x['run_id']} (задача {x['job']}), последний запуск в журнале - {last}" for x in found
            if x["run_id"] is not None and (x["run_id"] != last or x["job"] not in names)]
    if found and not ok:
        why.append(f"итоги {', '.join(x['file'] for x in found)} в ветке, а " + (f"прогон {last} не закончен со статусом ok ({run_status})" if last
                                                                                    else "запуска задачи в журнале нет"))
    if len({x["sha256"] for x in found}) > 1:
        why.append(f"итоги {', '.join(x['file'] for x in found)} различаются")
    if why:
        raise SystemExit(f"прочность CalculiX уровня 1 v3.6 ({', '.join(names)}): журнал и ветка не сходятся ({'; '.join(why)}) - обновить план "
                         "воронки (пункт 1)")
    status = (FEA_STATES[0] if last is None else FEA_STATES[1] if run_status is None else FEA_STATES[2] if not ok
              else FEA_STATES[4] if found else FEA_STATES[3])
    return dict(status=status, runs=[rid for _, rid in started], launched=_day(started[-1][0]) if started else None, run_status=run_status,
                results=[x["file"] for x in found], remerge=remerge_of(found, l1) if found else None,
                ledger_events=sum(sum(x["ev"].values()) for x in runs.values()))


def fea_clause(fea):
    """состояние прочности CalculiX словами плана (пункт 1)"""
    st, run = fea["status"], (fea["runs"] or [None])[-1]
    if st == "посчитан":
        dirs = sorted({os.path.dirname(f).replace("routes/gtu/funnel/", "") + "/" for f in fea["results"]})
        out = f"посчитан (прогон {run}, {fea['launched']}), итоги - {', '.join(dirs)}"
        rm = fea["remerge"]
        if rm:
            out += (f"; повторное слияние {rm['file'].replace('routes/gtu/funnel/', '')} (ресурс диска не меньше {_fmt(round(rm['life_min_h']))} ч): "
                    f"прошли {_fmt(rm['feasible_after'])} из {_fmt(rm['feasible_before'])}, отсеяно по ресурсу {_fmt(rm['rejected_life'])}, "
                    f"по запасу при 120 % - {_fmt(rm['rejected_burst'])}")
        return out
    if st == "посчитан, итогов в ветке нет":
        return f"посчитан (прогон {run}, {fea['launched']}; run_end со статусом ok), итогов в ветке ещё нет"
    if st == "не удался":
        bad = ", ".join(f"{k} - {v}" for k, v in fea["run_status"].items() if v != "ok")
        return f"запуск {fea['launched']} не удался (прогон {run}: {bad}), итогов нет"
    if st == "запущен":
        return f"запущен {fea['launched']} (прогон {run}), конца прогона в журнале ещё нет"
    return "собран, не запущен"


def l1_v36_status():
    """уровень 1 v3.6 KV-3: файл задач L1_V36_JOBS собран на отборе v3e KV-3 (вход - файл профиля v36, записей = отбор без
    одновальных гибридов, M не обрезает, смета - на эти варианты и все задачи файла), вход по-прежнему принят (make_jobs_l1.v35_ready
    профиля v36, флаги v3.6 уровня 1, funnel_l1.load_select без замечаний) и посчитан: в журнале раннера ровно один прогон с задачами
    L1_V36_JOB (ledger_runs), его run_start - все задачи файла, у каждой запуск, конец каждой машины с исходом done, run_end со статусом ok
    у каждой задачи; итог слияния (--out-dir, --suffix команды merge) сходится с файлом задач: kv, M = вариантам = решённым, части
    (--shards) без пропусков и повторов, отбор входа (sha256 = пину файла задач и файлу ветки, отпечаток и код уровня 0 - как у отбора),
    код уровня 1, sha256 общих с пином файлов; случаи CalculiX (--fea-cases-out) - того же итога. Иначе план (пункт 1) устарел: SystemExit.
    Числа - из итога слияния и журнала (оценка: модели уровня 1)"""
    import csv
    import importlib
    path = os.path.join(FUN, L1_V36_JOBS)
    if not os.path.exists(path):
        raise SystemExit(f"{L1_V36_JOBS} нет - план (пункт 1) считает файл задач уровня 1 v3.6 KV-3 собранным и посчитанным: обновить план "
                         "воронки, затем summary и readme")
    sys.path.insert(0, FUN)
    M1 = importlib.import_module("make_jobs_l1")
    L1 = importlib.import_module("funnel_l1")
    P = M1.PROFILES["v36"]
    ok, why = M1.v35_ready(P)
    _, problems = L1.load_select(os.path.join(ROOT, P["input"]), strict=False)
    if not (ok and L1.DISC_V36 and L1.BLADE2_V36 and not problems):
        raise SystemExit(f"вход уровня 1 v3.6 KV-3 не принят ({'; '.join(why + problems) or 'флаги v3.6 выключены'}) - обновить план воронки")
    j = json.load(open(path, encoding="utf-8"))
    inp, est = j.get("input") or {}, j.get("estimate") or {}
    sel = json.load(open(os.path.join(ROOT, P["input"]), encoding="utf-8"))
    sel_n = len(sel["selected"])
    jobs = [x["name"] for x in j["jobs"]]
    got = {k: inp.get(k) for k in ("file", "pending", "entries", "n_skipped_single_hybrids", "M", "M_requested")}
    if (got["file"] != P["input"] or got["pending"] is not False or None in got.values()
            or got["entries"] + got["n_skipped_single_hybrids"] != sel_n or got["M"] != got["entries"] or got["M_requested"] != P["M"]
            or est.get("variants") != got["entries"] or est.get("machines") != len(jobs)):
        raise SystemExit(f"{L1_V36_JOBS} собран не на отборе {P['input']} (вход {got}, отбор {sel_n}, вариантов {est.get('variants')}, машин "
                         f"{est.get('machines')} на {len(jobs)} задач) - обновить план воронки (пункт 1), затем summary и readme")
    mc = j["merge"]["command"]
    arg = {k: re.search(rf"--{k} (\S+)", mc).group(1) for k in ("kv", "m", "shards", "out-dir", "suffix", "fea-cases-out")}
    fj = json.load(open(os.path.join(FUN, P["fea_file"]), encoding="utf-8"))
    fea_names = [x["name"] for x in fj["jobs"]]
    own = [n for n in jobs if n.startswith(L1_V36_JOB)]
    if not own or set(fea_names) & set(jobs):
        raise SystemExit(f"задачи {L1_V36_JOBS} {jobs}: нет задач {L1_V36_JOB}* или есть задачи CalculiX {fea_names} - обновить план воронки")
    # прогон по журналу раннера
    runs = ledger_runs(own)
    bad = []
    if len(runs) != 1:
        bad.append(f"прогонов с задачами {L1_V36_JOB}* в ledger.jsonl: {len(runs)} ({', '.join(map(str, runs))})")
    else:
        (rid, r), = runs.items()
        if r["jobs"] is None or sorted(r["jobs"]) != sorted(jobs):
            bad.append(f"задачи run_start прогона {rid} {r['jobs']} - не задачи файла {jobs}")
        if set(r["launch"].values()) != set(jobs) or set(r["end"]) != set(r["launch"]):
            bad.append(f"не у каждой задачи запуск и конец машины (запущены {sorted(set(r['launch'].values()))}, машин {len(r['launch'])}, "
                       f"концов {len(r['end'])})")
        if any(o != "done" for o in r["end"].values()):
            bad.append(f"исходы машин {sorted(set(map(str, r['end'].values())))}, не только done")
        if r["results"] is None or sorted(r["results"]) != sorted(jobs) or any((v or {}).get("status") != "ok" for v in r["results"].values()):
            bad.append("нет run_end со статусом ok у каждой задачи")
        if r["ev"].get("end_fix"):
            bad.append("поправки концов (end_fix) - стоимость по run_cost их не учитывает")
    res_file = f"{arg['out-dir']}/funnel_l1_results{arg['suffix']}.json"
    if not os.path.exists(os.path.join(ROOT, res_file)):
        bad.append(f"итога слияния {res_file} в ветке нет")
    if bad:
        raise SystemExit(f"уровень 1 v3.6 KV-3 не посчитан: {'; '.join(bad)} - обновить план воронки (пункт 1), затем summary и readme")
    # итог слияния против файла задач
    res = json.load(open(os.path.join(ROOT, res_file), encoding="utf-8"))
    mk, ri, sm = res["merge_checks"], res["input"], res["summary"]
    pin = inp.get("code_sha256") or {}
    sha_sel = hashlib.sha256(open(os.path.join(ROOT, P["input"]), "rb").read()).hexdigest()
    pairs = [("kv", res["kv"], arg["kv"]), ("M", res["M"], int(arg["m"])), ("M файла задач", res["M"], got["M"]),
             ("вариантов сметы", res["M"], est["variants"]), ("решено", sm["n"], res["M"]), ("строк слияния", mk["n_rows"], res["M"]),
             ("частей", mk["files"], int(arg["shards"])), ("частей ожидалось", mk["shards_expected"], int(arg["shards"])),
             ("частей сметы", est.get("shards"), int(arg["shards"])), ("повторов", mk["duplicates"], 0), ("индексы", mk["indices_ok"], True),
             ("файл отбора", ri["file"], os.path.basename(P["input"])), ("sha256 отбора", ri["sha256"], pin.get(P["input"])),
             ("sha256 отбора в ветке", sha_sel, ri["sha256"]), ("отпечаток выборки", ri["fingerprint"], sel["fingerprint"]),
             ("код уровня 0", ri["l0_code_sha"], sel["code_sha"]), ("замечания входа", ri["problems"], []),
             ("код уровня 1", res["code_sha"], inp.get("l1_code_sha"))]
    pairs += [(k, mk[k], []) for k in L1_MERGE_CHECKS]
    pairs += [(f"sha256 {x['file']}", x.get("sha256"), pin[x["file"]]) for x in res.get("inputs") or [] if x["file"] in pin]
    # CSV слияния (те же записи построчно): строк = решено, допустимых и прошедших = summary; части и варианты вызовов timing - все части и M
    csv_name = (res.get("files") or {}).get("csv")
    csv_path = os.path.join(ROOT, arg["out-dir"], csv_name or "")
    rows = None
    if csv_name and os.path.isfile(csv_path):
        with open(csv_path, encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
    calls = (res.get("timing") or {}).get("calls") or []
    pairs += [("CSV слияния", csv_name, f"funnel_l1{arg['suffix']}.csv"), ("CSV в ветке", rows is not None, True)]
    if rows is not None:
        pairs += [("строк CSV", len(rows), sm["n"]), ("допустимых в CSV", sum(x["feasible"] == "1" for x in rows), sm["feasible"]),
                  ("прошедших в CSV", sum(x["eligible"] == "1" for x in rows), sm["eligible"])]
    pairs += [("части вызовов timing", sorted(k for c in calls for k in c["shards"]), list(range(int(arg["shards"])))),
              ("вариантов вызовов timing", sum(c["variants"] for c in calls), res["M"])]
    diff = [f"{k}: {a!r} != {b!r}" for k, a, b in pairs if a != b]
    fc = json.load(open(os.path.join(ROOT, arg["fea-cases-out"]), encoding="utf-8"))
    diff += [f"случаи CalculiX {k}: {fc.get(k)!r} != {res.get(k)!r}" for k in ("kv", "M", "code_sha") if fc.get(k) != res.get(k)]
    if not fc.get("cases") or fj["input"]["file"] != arg["fea-cases-out"]:
        diff.append(f"случаев CalculiX {len(fc.get('cases') or [])}, вход {P['fea_file']} {fj['input']['file']} - не {arg['fea-cases-out']}")
    if diff:
        raise SystemExit(f"итоги уровня 1 v3.6 KV-3 ({res_file}) не сходятся с {L1_V36_JOBS}: {'; '.join(diff)} - обновить план воронки "
                         "(пункт 1), затем summary и readme")
    case_keys = [c["key"] for c in fc["cases"]]
    fea = fea_status(fea_names, arg["fea-cases-out"], case_keys, dict(csv=csv_path, M=res["M"], feasible=sm["feasible"]))
    if (res.get("calculix") or {}).get("results") is not None and fea["status"] != "посчитан":
        raise SystemExit(f"в итоге {res_file} заполнен calculix.results, а прочность CalculiX ({P['fea_file']}) - «{fea['status']}» по журналу и "
                         "ветке - обновить план воронки (пункт 1)")
    return dict(jobs_file=L1_V36_JOBS, built=True, input=P["input"], select_n=sel_n, entries=inp["entries"],
                skipped_single_hybrids=inp["n_skipped_single_hybrids"], M=inp["M"], M_requested=inp["M_requested"], variants=est["variants"],
                machines=est["machines"], jobs=jobs, estimate_usd=est["usd"]["total_expected"], upper_usd=est["upper_bound_usd"],
                ready=ok, why=why, load_select_problems=problems, command="python3 routes/gtu/funnel/make_jobs_l1.py --v36", status="посчитан",
                run=dict(run_id=rid, date=_day(r["ts"]), machines=len(r["launch"]), ledger_events=r["ev"], cost=run_cost(rid)),
                results=dict(dir=arg["out-dir"], file=res_file, kv=res["kv"], M=res["M"], solved=sm["n"], feasible=sm["feasible"],
                             shards=mk["files"], shards_expected=mk["shards_expected"], missing=len(mk["missing"]), duplicates=mk["duplicates"],
                             code_sha=res["code_sha"], input_sha256=ri["sha256"], input_fingerprint=ri["fingerprint"]),
                fea=dict(jobs_file=P["fea_file"], jobs=fea_names, cases_file=arg["fea-cases-out"], cases=len(fc["cases"]),
                         variants=len({k.split(":")[0] for k in case_keys}), top=fc["top"], **fea))


def funnel_point(FS):
    """точка KV-1 воронки: funnel_space.KV текущей раскладки; одна и та же во всех раскладках LINEUPS (иначе SystemExit)"""
    pts = {tuple(L.get(KV, ())) for L in FS.LINEUPS.values()}
    if pts != {tuple(FS.KV.get(KV, ()))}:
        raise SystemExit(f"точка {KV} воронки различается по раскладкам {sorted(FS.LINEUPS)}: {sorted(pts)} - обновить итог")
    return dict(lineup=FS.LINEUP, KV1=list(FS.KV[KV]), lineups=sorted(FS.LINEUPS),
                note=f"funnel_space.KV: точка {KV} = {' '.join(FS.KV[KV])} в "
                     + ("обеих раскладках" if len(FS.LINEUPS) == 2 else f"раскладках {', '.join(sorted(FS.LINEUPS))}"))


N_KV1 = 200000         # выборка уровня 0 KV-1 в плане (профиль v3e KV-1, сметы ниже)
USD_EST = {"spot_alt": "спот по ценам PRICE", "disk_ipv4": "диск, IPv4", "s3_month": "S3", "transfer": "выгрузка"}   # смета оценщика: слагаемые
_NUMS = {2: ("два", "двумя"), 3: ("три", "тремя"), 4: ("четыре", "четырьмя"), 5: ("пять", "пятью")}


def _run_of(r):
    """«v3d KV-3 200 000» - версия (папка итога l0_aws_*), KV и выборка итога l0_file"""
    return f"{r['file'].split('/')[-2].replace('l0_aws_', '')} {r['kv']} {_fmt(r['n'])}"


def funnel_plan(prof):
    import gzip
    import importlib
    sys.path.insert(0, FUN)
    L0 = importlib.import_module("funnel_l0")
    FS = importlib.import_module("funnel_space")
    J = importlib.import_module("make_jobs_l0")
    sha_now = L0.code_sha()
    if sha_now != PLAN_CODE_SHA:
        raise SystemExit(f"код L0 изменился с плана воронки ({PLAN_CODE_SHA} -> {sha_now}) - обновить пункты 1-2 плана, «Нет» про профиль "
                         "и отпечаток и PLAN_CODE_SHA, затем summary и readme")
    held = sorted(f for f in os.listdir(HELD) if f.endswith(".patch"))
    assert held == HELD_PATCHES, held                                   # отложенные патчи 10.12 - их и описывает статус ниже
    st = HELD_STATUS.search(open(os.path.join(HELD, "README.md"), encoding="utf-8").read())
    assert st, "статус «применено» в .agent/held/2026-12-10/README.md не найден - план считает патчи применёнными"
    jl0 = json.load(open(os.path.join(FUN, "jobs_l0_v3e_kv3.json"), encoding="utf-8"))
    jk1 = json.load(open(os.path.join(FUN, "jobs_l0_v3_kv1_n400000.json"), encoding="utf-8"))
    src_l0 = open(os.path.join(FUN, "make_jobs_l0.py"), encoding="utf-8").read()
    src_l1 = open(os.path.join(FUN, "make_jobs_l1.py"), encoding="utf-8").read()
    src_m1 = open(os.path.join(FUN, "merge_l1.py"), encoding="utf-8").read()
    src_f0 = open(os.path.join(FUN, "funnel_l0.py"), encoding="utf-8").read()
    src_fl1 = open(os.path.join(FUN, "funnel_l1.py"), encoding="utf-8").read()
    code_files = list(ast.literal_eval(re.search(r"def code_sha\(\):.*?for f in (\([^)]*\)):", src_f0, re.S).group(1)))
    assert J.v3_kv1_profile(400000).get("out_dir") is None             # шаг --v3-kv1 пишет в V3_DIR (v3)
    v3e = J.PROFILES["v3e"]
    have = dict(
        funnel_point=funnel_point(FS),
        l0_code_sha_now=sha_now, l0_code_files=code_files,
        held=dict(dir=rel(HELD), patches=held, status_date=st.group(1),
                  l1_v36_flags={k: bool(re.search(rf"^{k} = True\b", src_fl1, re.M)) for k in ("DISC_V36", "BLADE2_V36")}),
        l0_runs=[l0_file("l0_aws_v3/funnel_l0_results_KV-1_n200000.json"), l0_file("l0_aws_v3/funnel_l0_results_KV-1_n400000.json"),
                 l0_file("l0_aws_v3c/funnel_l0_results_KV-1_n200000.json"), l0_file("l0_aws_v3c/funnel_l0_results_KV-3_n200000.json"),
                 l0_file("l0_aws_v3d/funnel_l0_results_KV-3_n200000.json")],
        make_jobs_l0=dict(profiles_runs={f: re.search(r'file="' + f + r'", runs=(\[[^\]]*\])', src_l0).group(1)
                                         for f in ("jobs_l0_v3.json", "jobs_l0_v3d_kv3.json", "jobs_l0_v3e_kv3.json")},
                          v3_kv1_step="def v3_kv1_profile" in src_l0, v3_kv1_out_dir=J.V3_DIR, v3e_out_dir=v3e["out_dir"],
                          v3e_pins=list(v3e["pins"]), v3e_merge=dict(top=v3e["merge"]["top"], target=v3e["merge"]["target"]),
                          write_v3e_builds=re.findall(r'build\("(\w+)"\)', re.search(r"def write_v3e\(.*?\n(?=def |\Z)", src_l0, re.S).group(0)),
                          v3_conv=J.V3_CONV),
        jobs_l0_v3_kv1_n400000=dict(merge=jk1["merge"]["commands"][0], estimate_usd=jk1["estimate"]["usd"]["total_expected"],
                                    s_per_concept_core=jk1["estimate"]["s_per_concept_core_measured"]),
        jobs_l0_v3e_kv3=dict(runs=[list(x) for x in v3e["runs"]], l0_code_sha=jl0["input"]["l0_code_sha"], branch=jl0["input"]["branch"],
                             estimate_usd=jl0["estimate"]["usd"]["total_expected"], upper_usd=jl0["estimate"]["upper_bound_usd"],
                             s_per_concept_core=jl0["estimate"]["s_per_concept_core_measured"], run=v3e_run_status()),
        l1_v36_kv3=l1_v36_status(),
        make_jobs_l1=dict(v36_input=re.search(r'PROFILES\["v36"\] = dict\([^)]*?\binput=f"\{REL\}/(\S+?)"', src_l1, re.S).group(1),
                          merge_kv=re.findall(r"--kv (KV-\d)", src_l1), kv1_input=("select_KV-1" in src_l1),
                          v36_M=int(re.search(r'PROFILES\["v36"\] = dict\([^)]*?\bM=(\d+)', src_l1, re.S).group(1)),
                          merge_l1_top_n=int(re.search(r"^TOP_N = (\d+)", src_m1, re.M).group(1)),
                          merge_l1_scale_kv=list(ast.literal_eval(re.search(r"def run_merge\(.*?scale_kv=(\([^)]*\))", src_m1, re.S).group(1))),
                          merge_l1_no_scale='add_argument("--no-scale"' in src_m1),
    )
    # колёса: центробежные ступени строк detail_top KV-1 против колёс калибровки прочности L1 (3D KV-3)
    kw = [(c["D2_m"], r["n_rpm"], c["U2_ms"]) for p in PROFILES for r in load(V23[p]).get("detail_top") or []
          for c in r.get("compressor") or [] if c.get("type") == "Ц"]
    cal = json.load(open(os.path.join(FUN, "l1_calib_3d.json"), encoding="utf-8"))
    cal_kv = set()        # чьи колёса в калибровке: source.kv итогов 3D, из которых взяты колёса
    for src in sorted({w["source"] for w in cal["wheels"]}):
        with gzip.open(os.path.join(ROOT, src), "rt", encoding="utf-8") as f:
            cal_kv.add(json.load(f)["source"]["kv"])
    have["l1_calib_wheels"] = dict(
        kv1_detail_top=dict(n=len(kw), D2_m=_rng([x[0] for x in kw]), n_rpm=_rng([x[1] for x in kw]), U2_ms=_rng([x[2] for x in kw])),
        calib_3d=dict(file="routes/gtu/funnel/l1_calib_3d.json", status=cal.get("status"), n=len(cal["wheels"]), kv=sorted(cal_kv),
                      D2_m=_rng([w["D2"] for w in cal["wheels"]]), n_rpm=_rng([w["rpm"] for w in cal["wheels"]]),
                      U2_ms=_rng([w["U2"] for w in cal["wheels"]])))
    # смета L0 KV-1 200 000 вторым способом: оценщик make_jobs_l0 (build + estimate в памяти, файл задач не пишется; проверка способа -
    # тот же расчёт для профиля v3e KV-3 должен дать смету файла jobs_l0_v3e_kv3.json)
    def _est(prof):
        P, S_, M_, jobs, merge = J.build(prof)
        t, b, _ = J.measured_v3(P["runs"])
        e = J.estimate(P, S_, M_, jobs, t, b, J.SAFETY_V3)
        # «без передачи раннера»: ожидаемая смета - сумма слагаемых USD_EST (спот, диск и IPv4, S3, выгрузка S3), xfer раннера в ней нет
        assert e["usd"]["total_expected"] == round(sum(e["usd"][k] for k in USD_EST), 3), e["usd"]
        return dict(concepts=e["concepts"], machines=e["machines"], shards=e["shards"], machine_min=e["machine_min"],
                    total_expected_usd=e["usd"]["total_expected"], upper_bound_usd=e["upper_bound_usd"], max_min=P["max_min"], merge=merge)
    e3 = _est("v3e")
    e1 = _est(dict(v3e, file="jobs_l0_v3e_kv1.json", runs=[(KV, N_KV1)]))
    estimator = dict(rule=("оценщик make_jobs_l0 (build + estimate, в памяти; файл задач не собирался): время пробы v3 на концепцию × "
                           f"запас SAFETY_V3, {', '.join(USD_EST.values())}; без передачи раннера"),
                     kv3_v3e_check=dict(in_memory=e3["total_expected_usd"], file=jl0["estimate"]["usd"]["total_expected"],
                                        match=e3["total_expected_usd"] == jl0["estimate"]["usd"]["total_expected"]
                                        and e3["upper_bound_usd"] == jl0["estimate"]["upper_bound_usd"]),
                     kv1_v3e_200000=e1)
    c9, x9 = run_cost("9da4", exact=True)
    v3c1, v3c3, v3d3 = have["l0_runs"][2], have["l0_runs"][3], have["l0_runs"][4]
    ratio = v3c1["elapsed_s_sum"] / v3c3["elapsed_s_sum"]
    rate = x9["usd"] / x9["machine_min"]                                # долл. за машино-минуту прогона 9da4 (смесь зон)
    over_min = x9["machine_min"] - v3d3["elapsed_s_sum"] / 60.0             # подготовка, выгрузка, гашение - не счёт
    kv1_min = over_min + v3d3["elapsed_s_sum"] / 60.0 * ratio
    nv3c = v3c1["machine_calls"]                                        # машин v3c: вызовы итогов KV-1 и KV-3 (по одному на машину)
    assert nv3c == v3c3["machine_calls"], "v3c KV-1 и KV-3 - не на одном числе машин"
    assert v3c1["n"] == v3c3["n"] and (v3c1["kv"], v3c3["kv"]) == (KV, "KV-3")
    est = dict(rule=(f"оценка: прогон 9da4 (L0 {_run_of(v3d3)}, {len(c9['machines'])} машин) - машинное время = подготовка + счёт; счёт {KV} = "
                     f"счёт {v3d3['kv']} 9da4 × отношение настенного счёта {KV} / {v3c3['kv']} прогона v3c (один код, N {_fmt(v3c1['n'])}, те же "
                     f"{nv3c} машин); подготовка и передача - как у 9da4"),
               ratio_kv1_kv3_v3c=round(ratio, 4), machine_min_9da4=c9["machine_min"], compute_min_9da4=round(v3d3["elapsed_s_sum"] / 60.0, 2),
               overhead_min_9da4=round(over_min, 2), usd_per_machine_min=round(rate, 5), kv1_machine_min=round(kv1_min, 2),
               kv1_compute_disk_ip_usd=round(kv1_min * rate, 3), kv1_transfer_usd=c9["transfer_usd"],
               kv1_total_usd=round(kv1_min * rate + c9["transfer_usd"], 3))
    # тот же способ на прогоне v3e KV-3 (код уровня 0 плана, тот же профиль v3e, что нужен KV-1): итог - его results в l0_aws_v3e/
    v3e_res = have["jobs_l0_v3e_kv3"]["run"]["results"]
    cE, xE = run_cost(V3E_KV3_RUN.rsplit("-", 1)[1], exact=True)
    rateE = xE["usd"] / xE["machine_min"]
    overE = xE["machine_min"] - v3e_res["elapsed_s_sum"] / 60.0
    kv1E = overE + v3e_res["elapsed_s_sum"] / 60.0 * ratio
    estE = dict(rule=(f"оценка: прогон c112 (L0 {_run_of(v3e_res)}, {len(cE['machines'])} машин, код уровня 0 плана - тот же профиль v3e, "
                      f"что нужен {KV}) - машинное время = подготовка + счёт; счёт {KV} = счёт {v3e_res['kv']} c112 (сумма настенного времени частей итога "
                      f"v3e) × отношение настенного счёта {KV} / {v3c3['kv']} прогона v3c; подготовка, цена машино-минуты и передача - как у c112"),
                run_id=cE["run_id"], machine_min_run=cE["machine_min"], compute_min_run=round(v3e_res["elapsed_s_sum"] / 60.0, 2),
                overhead_min_run=round(overE, 2), usd_per_machine_min=round(rateE, 5), kv1_machine_min=round(kv1E, 2),
                kv1_compute_disk_ip_usd=round(kv1E * rateE, 3), kv1_transfer_usd=cE["transfer_usd"],
                kv1_total_usd=round(kv1E * rateE + cE["transfer_usd"], 3))
    estimator["kv3_v3e_fact"] = dict(run_id=cE["run_id"], compute_disk_ip_usd=cE["compute_disk_ip_usd"],
                                     ratio_estimate_to_fact=round(estimator["kv3_v3e_check"]["file"] / cE["compute_disk_ip_usd"], 2))
    # прямой прогон KV-1: 09d9 = L0 v3 KV-1 N 400 000 (единственный прогон KV-1 в журнале; его итог - l0_aws_v3/..._KV-1_n400000.json)
    c09, x09 = run_cost("09d9", exact=True)
    r400 = have["l0_runs"][1]
    comp400 = r400["elapsed_s_sum"] / 60.0
    over09 = x09["machine_min"] - comp400
    rate09 = x09["usd"] / x09["machine_min"]
    min09 = over09 + comp400 * N_KV1 / r400["n"]
    v400 = r400["file"].split("/")[-2].replace("l0_aws_", "")
    est09 = dict(rule=(f"оценка: прогон 09d9 (L0 {v400} {r400['kv']} N {_fmt(r400['n'])}, {len(c09['machines'])} машин, код {v400} - не v3e) - "
                       f"машинное время = подготовка + счёт; счёт N {_fmt(N_KV1)} = счёт 09d9 × {_fmt(N_KV1)} / {_fmt(r400['n'])} (сумма настенного "
                       f"времени частей итога n{r400['n']}); подготовка и цена машино-минуты - как у 09d9"),
                 run_id=c09["run_id"], machines=len(c09["machines"]), regions=sorted({m["region"] for m in c09["machines"]}),
                 machine_min_09d9=c09["machine_min"], compute_min_09d9=round(comp400, 2), overhead_min_09d9=round(over09, 2),
                 usd_per_machine_min=round(rate09, 5), compute_disk_ip_usd_09d9=c09["compute_disk_ip_usd"], transfer_usd_09d9=c09["transfer_usd"],
                 kv1_machine_min=round(min09, 2), kv1_compute_disk_ip_usd=round(min09 * rate09, 3))
    # передача раннера: xfer_usd на машину вне us-east-1 (в us-east-1 - 0); машин как у 9da4 - от 0 до машин × xfer
    allm = c9["machines"] + c09["machines"] + cE["machines"]
    xm = max(m["xfer_usd"] or 0.0 for m in allm)
    zero = sorted({m["region"] for m in allm if not m["xfer_usd"]})          # регионы без передачи (корзина раннера)
    assert len(zero) == 1 and all((m["xfer_usd"] or 0.0) == (0.0 if m["region"] in zero else xm) for m in allm), (zero, xm)
    nmach = len(c9["machines"])
    transfer = dict(rule=f"журнал раннера: xfer_usd на машину вне {zero[0]}, в {zero[0]} - 0 (допущение раннера); {nmach} машин",
                    per_machine_usd=xm, zero_region=zero[0], machines=nmach, min_usd=0.0, max_usd=round(xm * nmach, 3),
                    seen={c9["run_id"]: c9["transfer_usd"], c09["run_id"]: c09["transfer_usd"], cE["run_id"]: cE["transfer_usd"]})
    conv1 = have["l0_runs"][0]["convergence_growth"]
    r0, r1, mj0, mj1 = have["l0_runs"][0], have["l0_runs"][1], have["make_jobs_l0"], have["make_jobs_l1"]
    w, c = have["l1_calib_wheels"]["kv1_detail_top"], have["l1_calib_wheels"]["calib_3d"]
    sel_runs = [(r["file"].split("/")[-2].replace("l0_aws_", ""), r["n"], r["code_sha"]) for r in have["l0_runs"][:3]]   # отборы KV-1
    sel_sha = sorted({x[2] for x in sel_runs})
    mk = re.search(r"--top (\d+) --target (\d+)", e1["merge"][0])
    # утверждения текста ниже - проверка данных до записи
    rn, v3e_run = have["jobs_l0_v3e_kv3"], have["jobs_l0_v3e_kv3"]["run"]
    assert mj0["v3_kv1_step"] and all("KV-3" in mj0["profiles_runs"][f] and KV not in mj0["profiles_runs"][f]
                                      for f in ("jobs_l0_v3d_kv3.json", "jobs_l0_v3e_kv3.json"))    # «v3e считает только KV-3»
    assert mj0["write_v3e_builds"] == ["v3e"] and e1["machines"] == v3e["machines"] and e1["shards"] == v3e["shards"]
    assert rn["l0_code_sha"] == sha_now and all(have["held"]["l1_v36_flags"].values())    # «на нём собран v3e», «патчи применены»
    l1n = have["l1_v36_kv3"]
    assert v3e_run["status"] == "посчитан" and v3e_run["results"]["code_sha"] == v3e_run["select"]["code_sha"] == sha_now
    assert mj1["v36_input"] == V3E_KV3_SELECT and l1n["input"].endswith("/" + V3E_KV3_SELECT) and l1n["built"]   # «вход L1 v3.6 - этот отбор»
    assert l1n["select_n"] == v3e_run["select"]["n"] and l1n["M_requested"] == mj1["v36_M"] and l1n["select_n"] <= mj1["v36_M"]  # «M не обрежет»
    lr, lres, fea = l1n["run"], l1n["results"], l1n["fea"]
    assert l1n["status"] == "посчитан" and lres["solved"] == lres["M"] == l1n["variants"] and lr["machines"] >= len(l1n["jobs"])
    assert lres["missing"] == lres["duplicates"] == 0 and lres["shards"] == lres["shards_expected"]          # «пропусков и повторов нет»
    assert sha_now not in sel_sha                                                          # «уровень 1 их не примет»
    assert ("select_KV-3" in mj1["v36_input"] and mj1["v36_input"].startswith(mj0["v3e_out_dir"] + "/") and set(mj1["merge_kv"]) == {"KV-3"}
            and not mj1["kv1_input"] and KV in mj1["merge_l1_scale_kv"] and mj1["merge_l1_no_scale"])
    assert w["D2_m"][1] < c["D2_m"][0] and w["n_rpm"][0] > c["n_rpm"][1]                # «вне диапазона по размеру и частоте»
    assert r0["selected"] > mj1["v36_M"] and r0["target_exceeded"] and r0["k_per_niche"] == 1   # «M обрежет отбор», «по одной на нишу»
    assert conv1[-1]["share"] < mj0["v3_conv"]                                             # «сошёлся уже при 200 000»

    def r(v, n):          # диапазон: без знаков - с разделителем тысяч
        return "–".join(_fmt(int(round(x))) if n == 0 else _fmt(x, n) for x in v)
    v3e_dir, kv1_sel = mj0["v3e_out_dir"], f"{mj0['v3e_out_dir']}/funnel_l0_select_{KV}_n200000.json"
    missing = [
        f"make_jobs_l0.py: профиля «v3e для KV-1» нет - v3e считает только KV-3, write_v3e собирает только его (jobs_l0_v3e_kv3.json); "
        f"шаг --v3-kv1 пишет в {mj0['v3_kv1_out_dir']}/ (записи прогонов v3, без сверки кода). Нужен профиль runs=[(\"{KV}\", 200000)], "
        f"{e1['shards']} частей, {e1['machines']} машин, out_dir {v3e_dir}, сверка sha256 {len(mj0['v3e_pins'])} файлов кода уровня 0 (V3E_PIN), "
        f"merge top {mk.group(1)} / target {mk.group(2)} (как v3e) и запись файла задач с runner.py plan (как write_v3e) -> "
        f"jobs_l0_v3e_kv1.json и команда слияния merge_l0.py --kv {KV} --n 200000 --out-dir routes/gtu/funnel/{v3e_dir}",
        f"отборы KV-1 на прежнем коде уровня 0 - {', '.join(f'{v} N {_fmt(n)}: {h}' for v, n, h in sel_runs)}: уровень 1 их не примет "
        f"(funnel_l1.load_select) - код уровня 0 на дату сводки {sha_now} (тест сводки сверяет его с текущим кодом), на нём собран "
        "jobs_l0_v3e_kv3.json (input.l0_code_sha) и посчитан v3e KV-3; KV-1 считать уровнем 0 заново на этом коде",
        f"make_jobs_l1.py: вход v3.6 - только отбор KV-3 ({mj1['v36_input']}), слияние --kv {mj1['merge_kv'][0]}; профиля KV-1 нет "
        f"(funnel_l1.py берёт kv из файла отбора - технически KV-1 считается). KV-1 входит в воронку только масштабированием "
        f"{mj1['merge_l1_top_n']} отобранных KV-3 (merge_l1.scale, на машине сессии)",
        f"калибровка прочности L1 (l1_calib_3d.json, {c['n']} колёс 3D {', '.join(c['kv'])}) - вне диапазона KV-1 по размеру и частоте: "
        f"D2 центробежных колёс KV-1 (detail_top, колёс — {w['n']}) {r(w['D2_m'], 3)} м против {r(c['D2_m'], 3)}, "
        f"{r(w['n_rpm'], 0)} об/мин против {r(c['n_rpm'], 0)}; по окружной скорости U2 {r(w['U2_ms'], 0)} м/с против {r(c['U2_ms'], 0)} - верх "
        + ("не выше калибровки" if w["U2_ms"][1] <= c["U2_ms"][1] else "выше калибровки")
        + (f", низ ниже её нижнего края ({r(w['U2_ms'][:1], 0)} < {r(c['U2_ms'][:1], 0)})" if w["U2_ms"][0] < c["U2_ms"][0] else "")
        + ". Перенос калибровки - экстраполяция по масштабу, нужна проверка 3D хотя бы на одном колесе KV-1",
        f"отбора KV-1 на коде уровня 0 v3e ещё нет (отборы v3 уровень 1 не примет - выше), а правила усечения для него нет: прогноз (оценка) - "
        f"отбор KV-1 v3 при N {_fmt(r0['n'])} дал {_fmt(r0['selected'])} записей при цели {_fmt(r0['target'])} (ниш "
        f"{_fmt(r0['feasible_niches'])}, по одной на нишу; причины отбора: {', '.join(f'{k} {_fmt(v)}' for k, v in r0['reasons'].items())} - "
        f"с пересечениями); если отбор v3e KV-1 (merge target {mk.group(2)}) так же превысит цель, "
        f"M уровня 1 v3.6 = {_fmt(mj1['v36_M'])} его обрежет - правило решить до профиля L1 v3.6 KV-1 (план, пункт 4)",
    ]
    lead = [prof[p]["best_fit"]["scheme"] for p in PROFILES]
    plan = [
        f"1. Сделано: патчи {'/'.join(h[:4] for h in held)} применены (статус {have['held']['status_date']}, .agent/held/2026-12-10); код "
        f"уровня 0 - {sha_now}; на нём уровень 0 v3e {v3e['runs'][0][0]} {_fmt(v3e['runs'][0][1])} посчитан: прогон {v3e_run['run_id']} "
        f"({v3e_run['date']}, {v3e_run['machines']} машин, конец каждой и конец прогона - в ledger.jsonl), итоги и отбор - {v3e_dir}/: "
        f"допустимых {_fmt(v3e_run['results']['feasible'])} ({_fmt(100 * v3e_run['results']['feasible_share'], 1)} %), отбор "
        f"{_fmt(v3e_run['select']['n'])} при цели {_fmt(v3e_run['results']['target'])} (ниш {_fmt(v3e_run['results']['feasible_niches'])}), "
        f"code_sha {v3e_run['select']['code_sha']}. Уровень 1 v3.6 KV-3 посчитан (оценка - модели уровня 1): вход принят (make_jobs_l1.v35_ready, "
        f"funnel_l1.load_select - без замечаний), файл задач {l1n['jobs_file']} ({l1n['command'].split('/')[-1]}): {_fmt(l1n['variants'])} "
        f"{_pl(l1n['variants'], 'вариант', 'варианта', 'вариантов')} - отбор {_fmt(l1n['select_n'])} без {_fmt(l1n['skipped_single_hybrids'])} "
        f"одновальных гибридов, M = {_fmt(l1n['M_requested'])} не обрезает; {l1n['machines']} {_pl(l1n['machines'], 'машина', 'машины', 'машин')}, "
        f"смета {_fmt(l1n['estimate_usd'], 2)} долл. ожидаемо, верх {_fmt(l1n['upper_usd'], 2)}. Прогон {lr['run_id']} ({lr['date']}, "
        f"{lr['machines']} {_pl(lr['machines'], 'машина', 'машины', 'машин')}; run_start со всеми задачами файла, конец каждой машины с исходом done "
        f"и конец прогона - в ledger.jsonl): по журналу {_fmt(lr['cost']['total_usd'])} долл. (машины + диск + IPv4 "
        f"{_fmt(lr['cost']['compute_disk_ip_usd'])}, передача {_fmt(lr['cost']['transfer_usd'], 1)}); итоги - "
        f"{lres['dir'].replace('routes/gtu/funnel/', '')}/: решено {_fmt(lres['solved'])} из {_fmt(lres['M'])} (частей {lres['shards']} из "
        f"{lres['shards_expected']}, пропусков и повторов нет), прошли правила v3.6 {_fmt(lres['feasible'])} "
        f"({_fmt(100 * lres['feasible'] / lres['solved'], 1)} %). Прочность CalculiX - {fea['jobs_file']} (задача {', '.join(fea['jobs'])}, вход "
        f"{fea['cases_file'].replace('routes/gtu/funnel/', '')} - {_fmt(fea['cases'])} {_pl(fea['cases'], 'случай', 'случая', 'случаев')}: колёса "
        f"{_fmt(fea['variants'])} {_pl(fea['variants'], 'варианта', 'вариантов', 'вариантов')}, отбор лучших - до {_fmt(fea['top'])}): "
        f"{fea_clause(fea)}. KV-1 этот прогон не считает.",
        f"2. Профиль L0 «v3e-kv1» в make_jobs_l0.py (выше) -> jobs_l0_v3e_kv1.json на коде {sha_now}, runner.py plan (без AWS), смета; "
        "запуск - в сессии с ключами.",
        (f"3. N = {_fmt(r0['n'])}: по правилу сходимости v3 (прирост допустимых ниш при удвоении < {pct(mj0['v3_conv'], 0)} %) KV-1 v3 сошёлся "
         f"уже при {_fmt(r0['n'])} ({_fmt(conv1[-1]['new_niches'])} новых из {_fmt(conv1[-1]['niches_half'])} = {pct(conv1[-1]['share'], 1)} %); "
         f"{_fmt(r1['n'])} дал {_fmt(r1['convergence_growth'][-1]['new_niches'])} новых ниш "
         f"({pct(r1['convergence_growth'][-1]['share'], 2)} %). Код уровня 0 с v3 менялся - правило проверить на итогах v3e KV-1."),
        f"4. Слияние merge_l0 -> отбор KV-1 в ветку -> профиль L1 v3.6 KV-1 в make_jobs_l1.py (вход {kv1_sel}, --kv {KV}, "
        "--no-scale) -> jobs_l1_v36_kv1.json, plan.",
        "5. Сверка воронки с процессом: попадают ли ниши лидеров КПД на тонну процесса v2.3 KV-1 (компрессор "
        + ", ".join(sorted({x["comp"] for x in lead})) + "; турбина " + ", ".join(sorted({x["turb"] for x in lead})) + "; камеры "
        + ", ".join(sorted({x["combustor"] for x in lead})) + "; вал " + ", ".join(sorted({x["drive"] for x in lead})) + ") в допустимые "
        "ниши отбора L0; лидеры процесса - затравки (process_seeds.json - отбор L0 v3) следующего поиска.",
    ]
    ways = {f"{c9['run_id'][-4:]} в масштабе": est["kv1_compute_disk_ip_usd"], f"{c09['run_id'][-4:]} в масштабе": est09["kv1_compute_disk_ip_usd"],
            f"{cE['run_id'][-4:]} в масштабе": estE["kv1_compute_disk_ip_usd"], "оценщик ожидаемо": estimator["kv1_v3e_200000"]["total_expected_usd"]}
    lo, hi = min(ways.values()), max(ways.values())
    rng = dict(rule=f"оценка: {_NUMS[len(ways)][0]} {_pl(len(ways), 'способ', 'способа', 'способов')} без передачи ({', '.join(ways)}) и с передачей 0 … max_usd",
               methods=list(ways), no_transfer_usd=[lo, hi], with_transfer_usd=[lo, round(hi + transfer["max_usd"], 3)],
               estimator_upper_with_transfer_usd=round(estimator["kv1_v3e_200000"]["upper_bound_usd"] + transfer["max_usd"], 3))
    return dict(have=have, missing=missing, plan=plan, cost_9da4=c9, cost_09d9=c09, cost_c112=cE, cost_kv1_l0_estimate=est,
                cost_kv1_l0_from_09d9=est09, cost_kv1_l0_from_c112=estE, cost_kv1_l0_estimator=estimator, cost_transfer=transfer,
                cost_kv1_l0_range=rng)


def summary_date(fu):
    """дата итога (ISO) - самая поздняя из датированных источников, которые читает summary: итог gtu_family_results.json и калибровка
    l1_calib_3d.json (поле date), статус отложенных патчей (.agent/held/2026-12-10), прогоны v3e KV-3 и L1 v3.6 KV-3 и запуск CalculiX
    уровня 1 v3.6, если он есть (журнал раннера). Поле date итогов и отборов воронки - FS.DATE (дата модели, не прогона) - не берётся"""
    h = fu["have"]
    fea = h["l1_v36_kv3"]["fea"]
    days = [h["held"]["status_date"], h["jobs_l0_v3e_kv3"]["run"]["date"], h["l1_v36_kv3"]["run"]["date"]] + ([fea["launched"]] if fea["launched"] else [])
    cal = json.load(open(os.path.join(FUN, "l1_calib_3d.json"), encoding="utf-8"))["date"]
    return max([family_date(), cal] + ["-".join(reversed(x.split("."))) for x in days])


# статус итога; оговорки проверяет test_kv1_v23_json (вердикта нет, сценарии - для перебора и только ISO по навыку gtu-dropin, строк в
# сводке меньше оценок - лучшее по КПД - нижняя оценка)
STATUS = ("оценка уровня облика: цепочка блоков, модель массы, правила воронки - модели трека; стык пакета - только ISO, допуск заказчика "
          "не получен (вердикта {verdict} нет; сценарии gtu_family.SCEN - для перебора, не допуск пакета); сводки хранят списки лучших и "
          "фронты ниш, а не архив - лучшее по КПД среди сохранённых строк - нижняя оценка")


def build(replay_paths=()):
    sc = scen()
    pp = passport()
    slot = model_point()
    pt = dict(G0=slot["G_air"], W_exh0=pp["GS"]["exh_flow_kg_s"], EGT0=slot["EGT0"], P_kW=slot["P_kW"], P_shaft_kW=slot["P_shaft_kW"],
              n_pkg=slot["rpm0"], eta0=slot["eta0"], G0_inlet_pub=pp["GS"]["inlet_airflow_kg_s"])
    assert pt["n_pkg"] == pp["GS"]["turbine_max_rpm"], "частота пакета модели != максимальной частоте турбины GS паспорта"
    far = family_far()
    assert pt["G0"] == round(pt["W_exh0"] / (1 + far), 2), "G0 точки модели != выхлоп паспорта / (1 + FAR)"
    if os.path.exists(VERDICT):
        raise SystemExit(f"{rel(VERDICT)} есть - допуск заказчика получен: обновить status и посадку в пакет (сценарии gtu_family.SCEN - не "
                         "допуск), затем summary и readme")
    rep = {}
    for p in replay_paths:
        r = json.load(open(p, encoding="utf-8"))
        rep[r["uid"]] = r
    md_text = md_rule_text(slot["model"], pp["MD"])
    prof = {p: profile_block(p, V23[p], md_text) for p in PROFILES}
    allrows = [dict(r, _prof=p) for p in PROFILES for r in rows_of(V23[p])]
    front = pareto_eff_mass(allrows)
    cands = candidates(prof, rep, pt, sc)
    gs = pp["GS"]
    for c in cands:
        n = c.get("n_rpm") or (c.get("detail") or {}).get("n_rpm")
        c["vs_passport"] = dict(eff_pp=round(c["eff_el"] - gs["eff_pct"], 3), fuel_same_power_pct=round(100 * (gs["eff_pct"] / c["eff_el"] - 1), 2),
                                n_rpm_vs_turbine_max_rpm=None if not n else round(n / gs["turbine_max_rpm"], 4),
                                n_rpm_rule=n_rpm_rule(gs))
    out = dict(
        title=README_H[4:], date=None, script=rel(os.path.abspath(__file__)),
        status=STATUS.format(verdict=rel(VERDICT)),
        passport=dict(file="routes/gtu/fleet/gtu_fleet_saturn20.json", GS=gs, MD=pp["MD"]),
        model_point=dict(file=f"{rel(FAMILY)} (слот {slot['model']} {slot['variant']})", G0_air=pt["G0"], W_exh0=pt["W_exh0"],
                         EGT0=pt["EGT0"], P_kW=pt["P_kW"], P_shaft_kW=pt["P_shaft_kW"], n_pkg=pt["n_pkg"], eta0=pt["eta0"],
                         eta_gen=slot.get("eta_gen"), eta_gen_src=slot.get("eta_gen_src"), w0=slot.get("w0"), far=far),
        family_ref=dict(note=f"выбор семейства gtu_family.py (уровень цикла, итог {os.path.basename(FAMILY)} от {_dmy(family_date())}) для того же "
                             "слота - справка", date=family_date(), **family_ref(slot)),
        scenarios=sc,
        profiles=prof,
        **raw_facts(),
        pareto_all=[dict(profile=r["_prof"], uid=r["uid"], eff_el=r["eff"], mass_t=r["mass"], kpd_per_t=round(fit_of(r), 3), trl=r.get("trl"),
                         heat_use=heat_use(r["label"]), heat_uses=heat_uses(r["label"]), label=r["label"]) for r in front],
        pareto_groups=pareto_groups(front),
        earlier_runs=earlier_block(),
        package_detail_top=detail_top_fit(pt, sc),
        candidates=cands,
        funnel=funnel_plan(prof),       # последним, как и прежде: план воронки добавляет каталог воронки в sys.path
    )
    out["date"] = summary_date(out["funnel"])
    return out


# =========================================================================== раздел README процесса (числа - только из kv1_v23_summary.json)
README = os.path.join(HERE, "README.md")
README_H = "### KV-1 (Saturn 20 GS): итоги процесса v2.3 и путь к расчётной точке"
README_ROW = ("| `kv1_v23_summary.py` → `kv1_v23_summary.json` | KV-1 (Saturn 20 GS) по сводкам v2.3: лучшие по профилям, фронт «КПД — масса», "
              "паспорт, посадка в пакет, три кандидата в расчётную точку, план воронки L0/L1; `replay` — геном элиты повтором острова "
              "(повторы — `kv1_replay/`); `readme` — раздел README; тесты `test_kv1_v23_summary.py`, `test_kv1_v23_check.py` и `test_kv1_v23_json.py` "
              "(сверка раздела README и итога целиком пересчётом из исходных файлов, без импорта скрипта) |\n")
README_ANCHOR = re.compile(r"^\| `test_process\.py` \|[^\n]*\n", re.M)     # строка test_process.py таблицы «Файлы» (текст ячейки любой)


def _fmt(x, n=None):
    if x is None:
        return "—"
    if isinstance(x, str):
        return x
    if isinstance(x, bool):
        return "да" if x else "нет"
    if isinstance(x, int) and n is None:
        s = f"{x:,}".replace(",", " ")
        return s
    if n is None:
        n = 3
    s = f"{x:.{n}f}".replace(".", ",")
    return s.replace("-", "−")


def _sg(x, n=1):
    if x is None:
        return "—"
    s = _fmt(x, n)
    return ("+" + s) if x > 0 else s


def _rg(a, b, n=None, sep="–", sign=False):
    fa = (_sg(a, n if n is not None else 1) if sign else _fmt(a, n))
    fb = (_sg(b, n if n is not None else 1) if sign else _fmt(b, n))
    return fa if fa == fb else f"{fa}{sep}{fb}"


def _u(v, unit):
    return v if v == "—" else f"{v} {unit}"


def _pl(n, one, few, many):
    n = abs(int(n))
    if n % 10 == 1 and n % 100 != 11:
        return one
    if 2 <= n % 10 <= 4 and not 12 <= n % 100 <= 14:
        return few
    return many


def _scheme(b):
    s = b["scheme"]
    parts = [s["comp"], f"{s['turb']}×{s['stages']} {s['cool']} {s['tmat']}" + (" (1-я ступень SC)" if s["sc_st1"] else ""), s["combustor"],
             s["drive"], s["family"]]
    if s["recup"]:
        parts.append(f"Р {_fmt(s['recup'], 2)}")
    if s["ic"]:
        parts.append("ПО")
    if s["bearings"] != "масло":
        parts.append(s["bearings"])
    return ", ".join(p for p in parts if p)


def _q(src, pat):
    """цитата паспорта из строки источника fleet: первая '...' с шаблоном pat"""
    m = re.search(r"'([^']*" + pat + r"[^']*)'", src or "")
    assert m, (pat, src)
    return m.group(1)


def _scl(v):
    """подпись сценария SCEN: прирост расхода и температуры выхлопа"""
    return f"{_sg(100 * v['alpha'], 0)} %, {_sg(v['dT'], 0)} °C"


def _pct(a, b):
    return 100.0 * (a / b - 1.0)


def bounds_of(x, mp):
    """интервалы стыка пакета (flow_bounds) из полей итога: кандидат с повтором - точные detail.flow_exact (сверены с интервалами
    detail.flow_record и detail.interface); кандидат или строка detail_top - interface и поле G строки сводки (G_air); иначе None"""
    pt = dict(G0=mp["G0_air"], W_exh0=mp["W_exh0"], EGT0=mp["EGT0"])
    dt = x.get("detail") or {}
    if dt.get("interface"):
        fb = flow_bounds(pt, rec=dt.get("flow_record"), it=dt["interface"])
        return exact_bounds(fb, dt["flow_exact"]) if dt.get("flow_exact") else fb
    if x.get("interface"):
        return flow_bounds(pt, it=x["interface"], G_row=x.get("G_air"))
    return None


def pk_view(c, mp, g_pub, eff_pp):
    """числа кандидата для текста - одно округление середины интервала по всем источникам (bounds_of, flow_rule); в JSON приросты
    округлены до 0,01, второе округление до 0,1 сдвигает последний знак. КПД к паспорту и топливо - из КПД строки"""
    out = dict(eff_pp=c["eff_el"] - eff_pp, fuel=_pct(eff_pp, c["eff_el"]))
    fb = bounds_of(c, mp)
    if not fb:
        return out
    G, W, T = mid(fb["G"]), mid(fb["W"]), mid(fb["T"])
    out.update(G=G, W=W, T=T, dG=_pct(G, mp["G0_air"]), dW=_pct(W, mp["W_exh0"]), dT=T - mp["EGT0"], dGa=_pct(G, g_pub))
    return out


def readme_section(d):
    """текст раздела README по итогу summary; утверждения раздела, выведенные из данных, проверяются assert"""
    gs = d["passport"]["GS"]
    md = d["passport"]["MD"]
    mp = d["model_point"]
    sc = d["scenarios"]
    V = {c["uid"]: pk_view(c, mp, gs["inlet_airflow_kg_s"], gs["eff_pct"]) for c in d["candidates"]}
    # воздух (кг/с) по (профиль, uid): кандидаты и строки пакета - середина интервала всех источников (bounds_of); прирост к G0 - от него
    AIRG = {(r["profile"], r["uid"]): pk_view(r, mp, gs["inlet_airflow_kg_s"], gs["eff_pct"])["G"] for r in d["package_detail_top"]["rows"]}
    AIRG.update({(c["profile"], c["uid"]): V[c["uid"]]["G"] for c in d["candidates"] if "G" in V[c["uid"]]})
    AIRV = {k: _pct(G, mp["G0_air"]) for k, G in AIRG.items()}
    HN = dict(HEAT_USE)
    g_in = _fmt(gs["inlet_airflow_kg_s"], 1)
    pkW, pkH = _fmt(gs["pkg_W_m"], 1), _fmt(gs["pkg_H_m"], 1)
    out = []
    A = out.append
    assert "### " + d["title"] == README_H
    A(f"{README_H} ({_dmy(d['date'])})")
    A("")
    A("Разбор четырёх сводок AWS v2.3 KV-1 (`process_aws_v23_{simple,simple_plus,sc,full}_KV-1.json`) и прежних прогонов KV-1, сравнение с "
      "паспортом Saturn 20 GS, посадка в пакет, три кандидата в расчётную точку и что нужно для воронки L0/L1. Итог — `kv1_v23_summary.json` "
      "(`kv1_v23_summary.py summary`, повторы острова — `kv1_replay/`), тесты `test_kv1_v23_summary.py`, `test_kv1_v23_check.py` и "
      "`test_kv1_v23_json.py` (два последних пересчитывают из исходных файлов, не импортируя скрипт, числа и выводы раздела и итог "
      "целиком; повтор острова — заново по геному файла повтора: `process_eval` в отдельном процессе). Числа стыка пакета — середина "
      "пересечения интервалов округления всех источников строки, у повторов острова — точные "
      "величины оценщика по геному (внутри тех же интервалов); округление одно — при печати. Все числа — оценка уровня облика (цепочка "
      "блоков, модель массы, правила воронки); стык пакета — только ISO, допуска заказчика нет. Сводки хранят списки лучших и фронты ниш, а не "
      "архив: «лучшая по КПД» — лучшая среди сохранённых строк (нижняя оценка).")
    A("")
    assert gs["turbine_max_rpm"] == mp["n_pkg"] and gs["engine_kg"] is None                # «масса двигателя не опубликована»
    assert mp["G0_air"] == round(gs["exh_flow_kg_s"] / (1 + mp["far"]), 2)
    shafts = {"single": "одновальный", "two": "двухвальный"}[gs["shafts"]]
    gen_rpm = re.sub(r"\d{4,}", lambda m: _fmt(int(m.group())), gs["gen_rpm"]).replace(" or ", " или ")
    A(f"**Паспорт** (`fleet/gtu_fleet_saturn20.json`, GS): {_fmt(gs['power_kW'])} кВт на клеммах, КПД {_fmt(gs['eff_pct'], 1)} % («{_q(gs['sources']['eff_pct'], 'Engine efficiency')}»), "
      f"выхлоп {_fmt(gs['exh_flow_kg_s'], 2)} кг/с («{_q(gs['sources']['exh_flow_kg_s'], 'Exhaust Flow')}») при {_fmt(gs['exh_temp_C'])} °C, π {_fmt(gs['PR'], 1)}, {shafts}; "
      f"у турбины опубликована только максимальная частота {_fmt(gs['turbine_max_rpm'])} об/мин («{_q(gs['sources']['out_rpm'], 'Max. Speed')}»), номинальная частота "
      f"входа эпициклического редуктора пакета не опубликована (выход {gen_rpm} об/мин); пакет "
      f"{_fmt(gs['pkg_L_m'], 1)} × {pkW} × {pkH} м, {_fmt(gs['pkg_kg'])} кг; масса двигателя не опубликована. Точка модели "
      f"(`gtu_family_results.json`): воздух G0 = {_fmt(gs['exh_flow_kg_s'], 2)} / {_fmt(1 + mp['far'], 3)} = {_fmt(mp['G0_air'], 2)} кг/с, на валу {_fmt(mp['P_shaft_kW'])} кВт "
      f"(КПД генератора и редуктора {_fmt(mp['eta_gen'], 3)} — {mp['eta_gen_src'].replace(' (', ': ').rstrip(')')}); удельная работа на валу при G0 — {_fmt(mp['w0'], 1)} кДж/кг; "
      f"частота пакета в модели — {_fmt(int(round(mp['n_pkg'])))} об/мин, то есть максимальная опубликованная (оценка).")
    A("")
    A("| профиль | оценок | допустимых | ниш с допустимыми | строк в сводке | лучшая КПД/т: КПД %, т, КПД/т, TRL | лучшая по КПД: КПД %, т, TRL | фронт «КПД — масса»: точек (TRL) |")
    A("|---|---|---|---|---|---|---|---|")
    for p, v in d["profiles"].items():
        bf, be = v["best_fit"], v["best_eff"]
        tr = ", ".join(f"{k}: {n}" for k, n in v["pareto_trl_counts"].items())
        A(f"| {p} | {_fmt(v['evals'])} | {_fmt(v['feasible'])} ({_fmt(100 * v['feasible_share'], 1)} %) | {_fmt(v['niches_feasible'])} | {v['rows_stored']} | "
          f"{_fmt(bf['eff_el'])}, {_fmt(bf['mass_t'], 4)}, {_fmt(bf['kpd_per_t'])}, {bf['trl']} | {_fmt(be['eff_el'])}, {_fmt(be['mass_t'], 4)}, {be['trl']} | "
          f"{len(v['pareto_eff_mass'])} ({tr}) |")
    A("")
    A("Строки сводки — все сохранённые (`recup_lane.summary_rows`) и строки `pareto_parts.by_exh`, которых он не собирает. КПД/т — поле `fit` "
      "сводки (цель MAP-Elites, из неокруглённых КПД и массы): отношение округлённых КПД и массы может отличаться в третьем знаке.")
    A("")
    hs = d["hs_shaft_trl"]
    A("Схемы лидеров (подпись строки сводки; вал: «быстроходный» — свой вал через редуктор пакета со сменной зубчатой парой, пункт TRL "
      f"{hs['trl']} модели «{hs['basis']}»; «прямой» — вал на частоте пакета, в модели {_fmt(int(round(mp['n_pkg'])))} об/мин):")
    A("")
    for p, v in d["profiles"].items():
        for t, name in (("best_fit", "КПД/т"), ("best_eff", "КПД")):
            b = v[t]
            A(f"- {p}, лучшая по {name} `{b['uid']}`: {_scheme(b)}; {_fmt(b['n_rpm']) if b['n_rpm'] else '—'} об/мин"
              + (f", воздух {_sg(AIRV.get((p, b['uid']), _pct(b['G_air'], mp['G0_air'])))} % к G0"
                 if b.get("G_air") is not None else "") + (", флаг ползучести" if b.get("creep") else "") + ".")
    A("")
    # граница округления G0: G0 слота хранится с 2 знаками; у каких напечатанных приростов воздуха (лидеры, кандидаты) последний знак
    # к неокруглённому выхлоп / (1 + FAR) другой
    g0x = gs["exh_flow_kg_s"] / (1 + mp["far"])
    role = {c["uid"]: c["role"] for c in d["candidates"]}
    flips = {}
    for (p, u), G in [((p, v[t]["uid"]), AIRG.get((p, v[t]["uid"]), v[t]["G_air"])) for p, v in d["profiles"].items()
                      for t in ("best_fit", "best_eff") if v[t].get("G_air") is not None] + [((c["profile"], c["uid"]), AIRG[(c["profile"], c["uid"])])
                                                                                            for c in d["candidates"] if (c["profile"], c["uid"]) in AIRG]:
        a, x = _sg(_pct(G, mp["G0_air"])), _sg(_pct(G, g0x))
        if a != x:
            flips[u] = f"`{u}` ({a} → {x} %" + (f", кандидат «{role[u]}»" if u in role else "") + ")"
    fl = list(flips.values())
    A(f"Воздух «к G0» — к G0 слота `gtu_family_results.json` ({_fmt(mp['G0_air'], 2)} кг/с, слот хранит 2 знака); к неокруглённому "
      f"{_fmt(gs['exh_flow_kg_s'], 2)} / {_fmt(1 + mp['far'], 3)} = {_fmt(g0x, 4)} кг/с последний знак другой "
      + (f"у {', '.join(fl[:-1]) + ' и ' if len(fl) > 1 else ''}{fl[-1]} — эта цифра зависит от округления слота."
         if fl else "ни у одного напечатанного прироста воздуха."))
    A("")
    mr = {json.dumps(v["md_rule"], ensure_ascii=False, sort_keys=True) for v in d["profiles"].values()}
    assert len(mr) == 1
    mr = d["profiles"][PROFILES[0]]["md_rule"]
    md_ok = mr["drives"][0]
    assert mr["drives"] == [md_ok] and all(v["best_fit_md"]["scheme"]["drive"] == md_ok for v in d["profiles"].values())
    md_sh = SHAFTS_RU[md["shafts"]]
    A(f"Исполнение MD (привод, {_fmt(md['power_kW'])} кВт на валу — «{_q(md['sources']['power_kW'], 'Output Power')}», {md_sh}): жёсткие правила "
      "`blocks/shaft` запрещают приводному пакету " + " и ".join(f"{DRIVE_RU[k]} ({', '.join(f'`{x}`' for x in c)})" for k, c in mr["rejects"].items())
      + f" — допустима только {DRIVE_RU[md_ok]}. Лучшие со свободной СТ (оценка: строки посчитаны к точке генератора GS — "
      f"на валу {_fmt(mp['P_shaft_kW'])} кВт, один выход, а не к MD — {_fmt(md['power_kW'])} кВт на валу, {md_sh}): " + "; ".join(
        f"{p} `{v['best_fit_md']['uid']}` {_fmt(v['best_fit_md']['eff_el'])} % при {_fmt(v['best_fit_md']['mass_t'], 4)} т "
        f"({_fmt(v['best_fit_md']['kpd_per_t'])} %/т, TRL {v['best_fit_md']['trl']})"
        for p, v in d["profiles"].items()) + ". Частота в подписях — ротора газогенератора. Частоты MD в паспорте не разрешены: газогенератор до "
      f"{_fmt(md['gp_max_rpm'])}, силовая турбина до {_fmt(md['pt_max_rpm'])} об/мин — «{md['speed_conflict']}» (`extra.speed_conflict` fleet: возможна "
      "перестановка, сверить с изготовителем).")
    A("")
    pa = d["pareto_all"]
    G = {g["heat_use"]: g for g in d["pareto_groups"]}
    assert sum(g["n"] for g in d["pareto_groups"]) == len(pa)
    light_keys = [k for k in ("нет", "подогрев") if k in G]
    light = [r for r in pa if r["heat_use"] in light_keys]
    heavy = [r for r in pa if r["heat_use"] not in light_keys]
    assert light and max(r["mass_t"] for r in light) < min(r["mass_t"] for r in heavy)         # лёгкий конец - начало фронта по массе
    lf = {k: sorted({x for g in light_keys for x in G[g][k]}) for k in ("family", "tmat", "combustor")}
    assert {r["trl"] for r in light} == {3} and all(len(v) == 1 for v in lf.values())
    top_other = max(g["eff_el"][1] for g in d["pareto_groups"] if g["heat_use"] != "рекуператор")
    assert G["рекуператор"]["eff_el"][0] > top_other
    assert all("рекуператор" in r["heat_uses"] for r in pa if r["eff_el"] > top_other)        # «КПД выше … — только с рекуператором»
    fr_prof = sorted({r["profile"] for r in pa}, key=PROFILES.index)
    light_end = (f"Лёгкий конец фронта — {' и '.join({'нет': 'без утилизации', 'подогрев': 'с подогревом топлива выхлопом'}[k] for k in light_keys)} "
                 f"({len(light)} {_pl(len(light), 'точка', 'точки', 'точек')}, до "
                 f"{_fmt(max(r['mass_t'] for r in light), 4)} т) — только изготовление «{lf['family'][0]}», лопатки {lf['tmat'][0]} и камеры "
                 f"{lf['combustor'][0]} (TRL 3); КПД выше {_fmt(top_other)} % на фронте — только с рекуператором.")
    A(f"Общий фронт «КПД — масса» всех четырёх сводок — {len(pa)} {_pl(len(pa), 'точка', 'точки', 'точек')}, "
      + (f"все из профиля {fr_prof[0]}" if len(fr_prof) == 1 else "из профилей " + ", ".join(
          f"{p} — {sum(1 for r in pa if r['profile'] == p)}" for p in fr_prof)) + f": от {_fmt(pa[0]['eff_el'])} % при {_fmt(pa[0]['mass_t'], 4)} т "
      f"(TRL {pa[0]['trl']}) до {_fmt(pa[-1]['eff_el'])} % при {_fmt(pa[-1]['mass_t'], 4)} т (TRL {pa[-1]['trl']}); TRL на фронте: "
      + ", ".join(f"{t} — {sum(1 for r in pa if r['trl'] == t)}" for t in sorted({r['trl'] for r in pa})) + ". По использованию тепла выхлопа "
      "(группа — старший способ: рекуператор, IBC, риформинг топлива, подогрев топлива выхлопом; подогрев, паровой и сухой риформинг "
      "`blocks/fuel` берут тепло или газ выхлопа): " + "; ".join(
        f"{g['name']} — {g['n']} {_pl(g['n'], 'точка', 'точки', 'точек')}, "
        f"{_rg(g['mass_t'][0], g['mass_t'][1], 4)} т, КПД {_rg(g['eff_el'][0], g['eff_el'][1])} %, TRL {_rg(g['trl'][0], g['trl'][1])}, камеры "
        f"{', '.join(g['combustor'])}, лопатки {', '.join(g['tmat'])}, изготовление: {', '.join(g['family'])}"
        + (f", степень регенерации {_fmt(g['recup'][0], 2)}–{_fmt(g['recup'][1], 2)}" if g.get('recup') else "")
        + (" (из них ещё и " + ", ".join(f"{HN[k]} — {n}" for k, n in g["also"]) + ")" if g.get("also") else "")
        for g in d["pareto_groups"]) + ". " + light_end)
    A("")
    pk = d["package_detail_top"]
    RV = {(r["profile"], r["uid"]): pk_view(r, mp, gs["inlet_airflow_kg_s"], gs["eff_pct"]) for r in pk["rows"]}   # одно округление
    dgr, dwr, dtr, dga = ([RV[(r["profile"], r["uid"])][k] for r in pk["rows"]] for k in ("dG", "dW", "dT", "dGa"))
    assert max(dgr) < 0 and max(dwr) < 0          # все строки: воздуха и выхлопа меньше точки пакета

    def grp_dT(g):        # прирост температуры выхлопа строк группы (самый узкий проходимый сценарий) - по RV
        return [RV[(r["profile"], r["uid"])]["dT"] for r in pk["rows"] if r["tightest"] == g["tightest"]]
    hot = next(g for g in pk["egt_groups"] if g["tightest"] == "мягкий")
    hot_txt = (f"{' и '.join(hot['cool'])} при π {_rg(hot['PR'][0], hot['PR'][1], 2)} и T41 {hot['T41'][0]}–{hot['T41'][1]} °C греют выхлоп на "
               f"{_fmt(min(grp_dT(hot)), 0)}–{_fmt(max(grp_dT(hot)), 0)} °C.")
    st = next(g for g in pk["egt_groups"] if g["tightest"] == "строгий")
    assert set(st["cool"]) == {"K", "N"}
    # «Холодный выхлоп дают высокое π при классе K или умеренная T41 при классе N»: у строгих K π выше, чем у всех нестрогих K; у
    # строгих N T41 ниже, чем у всех нестрогих строк
    not_st = [r for r in pk["rows"] if r["tightest"] != "строгий"]
    stN = [RV[(r["profile"], r["uid"])]["dG"] for r in pk["rows"] if r["tightest"] == "строгий" and r["cool"] == "N"]
    assert st["cool"]["K"]["PR"][0] > max(r["PR"] for r in not_st if r["cool"] == "K")
    assert st["cool"]["N"]["T41"][1] < min(r["T41"] for r in not_st)
    A(f"**Посадка в пакет Saturn 20 GS** (строки `detail_top` всех сводок, {pk['n']} {_pl(pk['n'], 'запись', 'записи', 'записей')} с деталями; навык gtu-dropin, разд. 5: вход ×(G1/G0)²; "
      "выхлоп — ×(W1/W0)²·T1/T0 по расходу выхлопа W с топливом, в навыке — по воздуху (G1/G0)²·T1/T0 без доли топлива; сценарии "
      "`gtu_family.SCEN` — для перебора, не допуск пакета): воздух "
      f"{_sg(min(dgr))}…{_sg(max(dgr))} %, выхлоп {_sg(min(dwr))}…{_sg(max(dwr))} %, "
      f"температура выхлопа {_sg(min(dtr))}…{_sg(max(dtr))} °C к {_fmt(int(round(mp['EGT0'])))} °C. Проходят: "
      + ", ".join(f"{k} ({_scl(sc[k])}) — {pk['pass_counts'][k]}" for k in ("строгий", "базовый", "мягкий")) +
      f" из {pk['n']}. Все {pk['n']} {_pl(pk['n'], 'строка', 'строки', 'строк')} берут меньше воздуха и дают меньше выхлопа, чем Saturn 20 по выхлопу паспорта (удельная работа выше нужной "
      f"{_fmt(mp['w0'], 1)} кДж/кг на валу): по расходу пакет не ограничивает, ограничивает температура выхлопа. " + " ".join(
        f"{({'строгий': 'Строгий', 'базовый': 'Базовый (и не строгий)', 'мягкий': 'Только мягкий'}).get(g['tightest'], 'Ни один')} — {g['n']} "
        f"(выхлоп {_rg(min(grp_dT(g)), max(grp_dT(g)), 1, '…', True)} °C): "
        + ", ".join(f"класс {c} — {v['n']} при π {_rg(v['PR'][0], v['PR'][1], 2)} и T41 {_rg(str(v['T41'][0]), str(v['T41'][1]))} °C" for c, v in g["cool"].items())
        + "." for g in pk["egt_groups"]) + " Холодный выхлоп дают высокое π при классе K или умеренная T41 при классе N; " + hot_txt
      + f" **Сумма прячет потерю:** в паспорте воздух на входе опубликован {g_in} кг/с («{_q(gs['sources']['inlet_airflow_kg_s'], 'Inlet Airflow')}») при выхлопе "
      f"{_fmt(gs['exh_flow_kg_s'], 2)} (расхождение отмечено в паспорте; у исполнения MD — {_fmt(md['inlet_airflow_kg_s'], 1)} кг/с, «{_q(md['sources']['inlet_airflow_kg_s'], 'Inlet Airflow')}» — "
      f"сверить с изготовителем); к {g_in} кг/с воздух строк {_sg(min(dga))}…{_sg(max(dga))} %, и строгий сценарий "
      f"проходят {pk['pass_counts_inlet_pub']['строгий']} из {pk['n']} вместо {pk['pass_counts']['строгий']} (базовый — "
      f"{pk['pass_counts_inlet_pub']['базовый']}, мягкий — {pk['pass_counts_inlet_pub']['мягкий']}). `gtu_dropin.py` "
      "не запускался: строки Saturn 20 в его `SLOT` нет, скрипт перезаписывает свой итог (навык gtu-dropin, разд. 9).")
    A("")
    fr = d["family_ref"]["строгий"]
    A(f"Справка — выбор семейства `gtu_family.py` для того же слота (уровень цикла, итог `{mp['file'].split('/')[-1].split(' ')[0]}` от "
      f"{_dmy(d['family_ref']['date'])}): строгий сценарий — {fr['arch']} {fr['cool']}, π "
      f"{_fmt(fr['PR'], 1)}, T41 {fr['T41']} °C, КПД {_fmt(fr['eta'], 1)} %, воздух {_sg(fr['dG'])} %, выхлоп {_sg(fr['dEGT'], 0)} °C, вал {_fmt(int(fr['n_out']))} об/мин "
      f"({fr['rpm_fit']}).")
    A("")
    A(f"**Три кандидата в расчётную точку** (по всем четырём сводкам; мощность у всех — паспортная, точка модели {_fmt(int(mp['P_kW']))} кВт на клеммах; "
      "топливо — при той же мощности к паспорту; пакет — к воздуху G0 и выхлопу паспорта):")
    A("")
    A("| роль | строка | КПД на клеммах, % (к паспорту, п. п.) | масса, т | КПД/т | TRL | схема | вал, об/мин | пакет: воздух / выхлоп / t выхлопа | сценарий |")
    A("|---|---|---|---|---|---|---|---|---|---|")
    for c in d["candidates"]:
        pkc = c.get("package") or {}
        v = V[c["uid"]]
        A(f"| {c['role']} | {c['profile']} `{c['uid']}` | {_fmt(c['eff_el'])} ({_sg(v['eff_pp'], 2)}) | {_fmt(c['mass_t'], 4)} | "
          f"{_fmt(c['kpd_per_t'])} | {c['trl']} | {_scheme(c)} | {_fmt(c['n_rpm']) if c.get('n_rpm') else (_fmt(c['detail']['n_rpm']) if c.get('detail') else '—')} | "
          f"{_u(_sg(v.get('dG')), '%')} / {_u(_sg(v.get('dW')), '%')} / {_u(_sg(v.get('dT')), '°C')} | {pkc.get('tightest') or '—'} |")
    A("")
    for c in d["candidates"]:
        pkc = c.get("package") or {}
        extra = ""
        if pkc.get("P_margin_at_G_cap_pct") is not None:
            extra += f" Запас мощности при расходе на допуске пакета — {_sg(pkc['P_margin_at_G_cap_pct'], 1)} %."
        if pkc.get("inlet_pub"):
            extra += f" К опубликованному входу {g_in} кг/с воздух {_sg(V[c['uid']]['dGa'])} %, сценарий — {pkc['inlet_pub']['tightest']}."
        if c.get("trl_limiting"):
            extra += f" TRL {c['trl']} ограничивают: {', '.join(c['trl_limiting'])}."
        A(f"- {c['role']} — {c['why'].replace(' - ', ' — ')}. Топливо {_sg(V[c['uid']]['fuel'], 1)} %.{extra}")
    A("")
    # детали повторов
    for c in d["candidates"]:
        dt = c.get("detail")
        if not dt:
            continue
        pkc = c.get("package") or {}
        ev = pkc.get("envelope_vs_pkg") or {}
        hx = dt.get("hx") or {}
        # «рекуператор — сбоку» (габарит воронки L0): теплообменник записи с деталями = рекуператор схемы (подпись «Р 0.xx»)
        assert ("рекуператор" in hx) == bool(c["scheme"]["recup"]), (c["uid"], sorted(hx), c["scheme"]["recup"])
        hxs = "; ".join(f"{k}: сердцевина {_fmt(v.get('V_core_m3'), 2)} м³, {_fmt(v.get('mass_kg') / 1000 if v.get('mass_kg') else None, 2)} т" for k, v in hx.items())
        rp = c["replay"]
        LWH = ev.get("pkg_LWH_m") or [None, None, None]
        A(f"Повтор острова `{c['uid']}` ({_fmt(rp['evals_replayed'])} {_pl(rp['evals_replayed'], 'оценка', 'оценки', 'оценок')}, КПД/т, КПД и масса совпали со сводкой: "
          f"{'да' if rp['reproduced'] else 'НЕТ'}): "
          f"воздух {_fmt(V[c['uid']]['G'], 3)} кг/с ({_sg(V[c['uid']]['dG'])} %), выхлоп {_fmt(V[c['uid']]['W'], 3)} кг/с ({_sg(V[c['uid']]['dW'])} %) при "
          f"{_fmt(V[c['uid']]['T'], 1)} °C ({_sg(V[c['uid']]['dT'])} °C), сценарий — {pkc.get('tightest')}, к входу {g_in} кг/с — "
          f"{(pkc.get('inlet_pub') or {}).get('tightest')}; потери тракта: вход ×{_fmt(pkc.get('dp_inlet_x'))}, выхлоп ×{_fmt(pkc.get('dp_exhaust_x'))}; "
          f"двигатель по модели массы {_fmt(dt.get('L_engine_m'), 2)} м × ⌀{_fmt(dt.get('D_case_max_m'), 2)} м, габарит по формуле воронки L0 (`funnel_l0.envelope`, оценка{'; рекуператор — сбоку' if 'рекуператор' in hx else ''}) "
          f"{_fmt((dt.get('envelope_m') or {}).get('L'), 2)} × {_fmt((dt.get('envelope_m') or {}).get('W'), 2)} × {_fmt((dt.get('envelope_m') or {}).get('H'), 2)} м "
          f"(ширина пакета {_fmt(LWH[1], 1)} м — {'входит' if ev.get('W_fits') else 'не входит'}, высота {_fmt(LWH[2], 1)} м — {'входит' if ev.get('H_fits') else 'не входит'})"
          + (f"; теплообменники — {hxs}" if hxs else "") + f"; TRL ограничивают: {', '.join(c.get('trl_limiting') or []) or '—'}; "
          f"ресурс по кривой ×2 {_fmt(int(round(dt['life_x2_h'])) if dt.get('life_x2_h') is not None else None)} ч.")
        A("")
    A("| прогон (прежний код — числа с v2.3 напрямую не сравнимы) | оценок | лучшая КПД/т: КПД %, т, КПД/т, TRL | лучшая по КПД: КПД %, т, TRL |")
    A("|---|---|---|---|")
    for k, v in d["earlier_runs"].items():
        b, e = v["best_fit"], v["best_eff_stored"]
        A(f"| {k} (`{v['file'].split('/')[-1]}`) | {_fmt(v['evals'])} | {_fmt(b['eff_el'])}, {_fmt(b['mass_t'], 4)}, {_fmt(b['kpd_per_t'])}, {b['trl']} | "
          f"{_fmt(e['eff_el'])}, {_fmt(e['mass_t'], 4)}, {e['trl']} |")
    A("")
    fu = d["funnel"]
    h = fu["have"]
    r0, r1 = h["l0_runs"][0], h["l0_runs"][1]
    P = d["profiles"]
    C = {c["role"]: c for c in d["candidates"]}
    ce, cf, cc = C["лучший КПД на клеммах"], C["лучший КПД на тонну"], C["самый консервативный по TRL"]
    sc_strict = sc["строгий"]
    vc = V[cc["uid"]]
    md_drop = {p: round(100 * (v["best_fit_md"]["kpd_per_t"] / v["best_fit"]["kpd_per_t"] - 1), 1) for p, v in P.items()}
    A("**Выводы** (предварительно — уровень облика, стык пакета только ISO):")
    A("")
    bs = P['simple']['best_eff']
    assert not bs['scheme']['recup'] and ce['scheme']['recup'] and ce['scheme']['tmat'] == 'SC'
    assert all(v['best_fit']['scheme']['drive'] == 'быстроходный' for v in P.values())
    assert all(v['best_eff']['eff_el'] > gs['eff_pct'] for v in P.values())                 # «обходит … в каждом профиле»
    A(f"1. По КПД KV-1 обходит Saturn 20 GS ({_fmt(gs['eff_pct'], 1)} %) в каждом профиле: без рекуператора, лопатки {bs['scheme']['tmat']} (simple) — до "
      f"{_fmt(bs['eff_el'])} % ({_sg(bs['eff_el'] - gs['eff_pct'], 1)} п. п.), с рекуператором {_fmt(ce['scheme']['recup'], 2)} и "
      f"монокристаллом (full) — {_fmt(ce['eff_el'])} % ({_sg(V[ce['uid']]['eff_pp'], 1)} п. п., топливо {_sg(V[ce['uid']]['fuel'], 1)} %) "
      f"ценой массы {_fmt(ce['mass_t'], 2)} т против {_fmt(cc['mass_t'], 2)} т у литой схемы.")
    A(f"2. У строк `detail_top` (лучшие по КПД на тонну) пакет ограничивает температура выхлопа, а не расход: строгий сценарий проходят "
      f"только класс K при π "
      f"{_rg(st['cool']['K']['PR'][0], st['cool']['K']['PR'][1], 1)} или класс N при T41 до {st['cool']['N']['T41'][1]} °C. Лидеры КПД на тонну "
      f"с низким π и классами {'/'.join(hot['cool'])} греют выхлоп на {_fmt(min(grp_dT(hot)), 0)}–{_fmt(max(grp_dT(hot)), 0)} °C — им нужен допуск котла и тракта от заказчика.")
    A(f"3. Лидеры КПД на тонну во всех четырёх профилях — с быстроходным валом через сменную пару редуктора пакета (TRL {hs['trl']} — оценка). Для "
      f"исполнения MD такой вал закрыт, как и одновальный прямой привод; со свободной СТ КПД на тонну ниже на "
      + ", ".join(f"{-v:.1f}".replace(".", ",") + f" % ({p})" for p, v in md_drop.items()) + " (оценка: строки посчитаны к точке генератора GS).")
    A(f"4. Расчётная точка первого образца — `{cc['uid']}` ({cc['scheme']['family']}, лопатки {cc['scheme']['tmat']}; TRL {cc['trl']}, {_fmt(cc['eff_el'])} %, {_fmt(cc['mass_t'], 2)} т): узкий профиль "
      f"{cc['profile']}, класс {cc['scheme']['cool']}, π {cc['label'].split('π')[1].split(' ')[0].replace('.', ',')}, T41 {cc['label'].split('T41 ')[1].split(',')[0]} °C. "
      + (f"Повтор острова: воздух {_sg(vc['dG'])} % к G0 (к опубликованным {g_in} кг/с — {_sg(vc['dGa'])} %), "
         f"выхлоп {_sg(vc['dW'])} %, его температура {_sg(vc['dT'])} °C — сценарий {cc['package']['tightest']}"
         + (": строгий не проходит только по расходу — у этой точки, в отличие от строк `detail_top`, ограничивает расход, а не выхлоп"
            if cc['package']['tightest'] != "строгий" and vc['dT'] <= sc_strict['dT']
            and max(vc['dG'], vc['dW']) > sc_strict['alpha'] * 100 else "")
         + f"; потери входа ×{_fmt(cc['package']['dp_inlet_x'])}, запас мощности при расходе на допуске пакета "
         f"{_sg(cc['package']['P_margin_at_G_cap_pct'], 1)} %"
         + (f"; флаг ползучести — {re.sub(r'(\d)-(\d)', r'\1–\2', d['creep_flag']['text'])}, нужен расчёт ползучести"
            if cc.get('creep') or (cc.get('detail') or {}).get('creep') else "")
         + f"; TRL ограничивают: {', '.join(cc.get('trl_limiting') or [])}. "
         if (cc.get('replay') or {}).get('reproduced') and cc.get('package') else
         f"По строкам `detail_top` класса N (T41 до {st['cool']['N']['T41'][1]} °C) выхлоп ожидается в строгом сценарии; расход неизвестен — "
         f"у них воздух {_rg(min(stN), max(stN), 1, '…', True)} % к G0, а у этой точки T41 ниже; "
         "проверка — повтором острова (команда ниже). ")
      + f"`{ce['uid']}` — цель по КПД следующей ступени (рекуператор, SC)"
      + (f": повтор острова — воздух {_sg(V[ce['uid']]['dG'])} %, выхлоп {_fmt(V[ce['uid']]['T'], 0)} °C ({_sg(V[ce['uid']]['dT'], 0)} °C), "
         f"сценарий {ce['package']['tightest']}; котлу-утилизатору пакета, если он есть, тепла почти не остаётся — спросить заказчика"
         if (ce.get('replay') or {}).get('reproduced') and ce.get('package') else "") + "; "
      + f"`{cf['uid']}` (TRL {cf['trl']}: {', '.join(cf.get('trl_limiting') or []) or '—'}) — направление, не точка "
      "первого образца.")
    A(f"5. Расход на входе паспорта ({g_in} кг/с) расходится с выхлопом ({_fmt(gs['exh_flow_kg_s'], 2)} кг/с): к {g_in} кг/с строгий сценарий проходят "
      f"{pk['pass_counts_inlet_pub']['строгий']} из {pk['n']}, а не {pk['pass_counts']['строгий']}. До выбора точки — запрос изготовителю и заказчику (навык "
      "gtu-dropin, разд. 4: расход, Δp фильтра, противодавление и расчётные температуры выхлопа).")
    A("")
    A("**Воронка L0/L1 для KV-1 — план, задания не собирались** (файлы воронки правит параллельный лейн):")
    A("")
    r2 = h["l0_runs"][2]
    v3dir = h["make_jobs_l0"]["v3_kv1_out_dir"]
    assert r0["file"].split("/")[-2] == r1["file"].split("/")[-2] == v3dir and r0["kv"] == r1["kv"] == r2["kv"] == KV
    A(f"- Есть: точка `funnel_space.KV` KV-1 = {' '.join(h['funnel_point']['KV1'])} (раскладка {h['funnel_point']['lineup']}); прогоны L0 v3 KV-1 — "
      f"N {_fmt(r0['n'])} и {_fmt(r1['n'])} (`{v3dir}/`, допустимых {_fmt(100 * r0['feasible_share'], 1)} %, отбор {_fmt(r0['selected'])} и {_fmt(r1['selected'])} при цели "
      f"{_fmt(r0['target'])}), v3c — N {_fmt(r2['n'])}; шаг сходимости `make_jobs_l0.py --v3-kv1 N` (пишет в `{v3dir}/` — записи прогонов v3).")
    for m in fu["missing"]:
        A(f"- Нет: {m.replace(' - ', ' — ').replace(' -> ', ' → ')}.")
    A("")
    for p in fu["plan"]:
        A(f"{p.replace(' - ', ' — ').replace(' -> ', ' → ')}")
    A("")
    c9, c09, est, e09 = fu["cost_9da4"], fu["cost_09d9"], fu["cost_kv1_l0_estimate"], fu["cost_kv1_l0_from_09d9"]
    cE, eE = fu["cost_c112"], fu["cost_kv1_l0_from_c112"]
    es, tr, rg = fu["cost_kv1_l0_estimator"], fu["cost_transfer"], fu["cost_kv1_l0_range"]
    k1, fk = es["kv1_v3e_200000"], es["kv3_v3e_fact"]
    l36 = h["l1_v36_kv3"]
    kv3_file = es["kv3_v3e_check"]["file"]
    assert fk["run_id"] == cE["run_id"] and fk["compute_disk_ip_usd"] == cE["compute_disk_ip_usd"]
    assert (max(est["kv1_compute_disk_ip_usd"], e09["kv1_compute_disk_ip_usd"], eE["kv1_compute_disk_ip_usd"])
            < min(c9["compute_disk_ip_usd"], cE["compute_disk_ip_usd"]) and k1["total_expected_usd"] < kv3_file)
    nw = _NUMS[len(rg["methods"])]
    A(f"Стоимость L0 KV-1 N 200 000 — оценка {nw[1]} способами (журнал раннера `ledger.jsonl`: (t_end − t_launch) × (спот + диск + IPv4) по "
      f"машинам; оценщик `make_jobs_l0.py`). (1) Прямой прогон KV-1 `{e09['run_id']}` (L0 v3 KV-1 N 400 000, {e09['machines']} машин, регионы "
      f"{', '.join(e09['regions'])}; код v3, не v3e): {_fmt(e09['machine_min_09d9'], 2)} машино-мин, из них счёт {_fmt(e09['compute_min_09d9'], 2)} (сумма "
      f"настенного времени частей итога), подготовка {_fmt(e09['overhead_min_09d9'], 2)}; машины + диск + IPv4 {_fmt(e09['compute_disk_ip_usd_09d9'])} долл., "
      f"передача {_fmt(e09['transfer_usd_09d9'], 1)} долл.; при N 200 000 счёт вдвое меньше — {_fmt(e09['kv1_machine_min'], 1)} машино-мин, "
      f"{_fmt(e09['kv1_compute_disk_ip_usd'])} долл. (2) Аналог KV-3 L0 v3d `{c9['run_id']}`: {len(c9['machines'])} машин, {_fmt(c9['machine_min'], 2)} машино-мин, "
      f"машины + диск + IPv4 {_fmt(c9['compute_disk_ip_usd'])} долл., передача {_fmt(c9['transfer_usd'], 1)} долл., всего {_fmt(c9['total_usd'])} долл.; счёт "
      f"KV-1 / KV-3 в прогоне v3c — {_fmt(est['ratio_kv1_kv3_v3c'], 3)}, машинное время KV-1 {_fmt(est['kv1_machine_min'], 1)} мин (подготовка "
      f"{_fmt(est['overhead_min_9da4'], 1)} мин — как у 9da4), {_fmt(est['kv1_compute_disk_ip_usd'])} долл. (3) Аналог KV-3 L0 v3e `{eE['run_id']}` "
      f"(код уровня 0 плана, тот же профиль v3e, что нужен KV-1): {len(cE['machines'])} машин, {_fmt(eE['machine_min_run'], 2)} машино-мин, из них "
      f"счёт {_fmt(eE['compute_min_run'], 2)}, машины + диск + IPv4 {_fmt(cE['compute_disk_ip_usd'])} долл., передача {_fmt(cE['transfer_usd'], 1)} "
      f"долл., всего {_fmt(cE['total_usd'])} долл.; с тем же отношением KV-1 / KV-3 — {_fmt(eE['kv1_machine_min'], 1)} мин (подготовка "
      f"{_fmt(eE['overhead_min_run'], 1)} мин — как у c112), {_fmt(eE['kv1_compute_disk_ip_usd'])} долл. (4) Оценщик `make_jobs_l0.py` в памяти (файл "
      f"задач не собирался; тот же расчёт для v3e KV-3 дал смету файла `jobs_l0_v3e_kv3.json`: {_fmt(es['kv3_v3e_check']['in_memory'])} долл. — "
      f"{'совпало' if es['kv3_v3e_check']['match'] else 'НЕ СОВПАЛО'}): {k1['machines']} машин, {_fmt(k1['machine_min'], 2)} мин на машину, "
      f"{_fmt(k1['total_expected_usd'], 2)} долл. ожидаемо, верх {_fmt(k1['upper_bound_usd'], 2)} долл. (без передачи раннера); время пробы он берёт на "
      f"общем контейнере с запасом и для v3e KV-3 дал {_fmt(kv3_file)} долл. против {_fmt(fk['compute_disk_ip_usd'])} фактических у c112 (тот же "
      f"файл задач) — в {_fmt(fk['ratio_estimate_to_fact'], 1)} раза выше журнала. Все {nw[0]} {_pl(len(rg['methods']), 'способ', 'способа', 'способов')} ставят KV-1 L0 дешевле KV-3 L0 без передачи. Передача "
      f"раннера — {_fmt(tr['per_machine_usd'], 1)} долл. на машину вне {tr['zero_region']}, в {tr['zero_region']} — 0: от 0 до {_fmt(tr['max_usd'], 1)} долл. на "
      f"{tr['machines']} машин (9da4 — {_fmt(c9['transfer_usd'], 1)}, 09d9 — {_fmt(c09['transfer_usd'], 1)}, c112 — {_fmt(cE['transfer_usd'], 1)}). "
      "Итого KV-1 L0 (оценка): без передачи "
      f"{_fmt(rg['no_transfer_usd'][0])}–{_fmt(rg['no_transfer_usd'][1], 2)} долл., с передачей — до {_fmt(rg['with_transfer_usd'][1], 2)} долл. (верх оценщика "
      f"с передачей — {_fmt(rg['estimator_upper_with_transfer_usd'], 2)}). Уровень 1 KV-3 v3.6 для сравнения — прогон `{l36['run']['run_id']}` "
      f"(`{l36['jobs_file']}`, {_fmt(l36['variants'])} {_pl(l36['variants'], 'вариант', 'варианта', 'вариантов')} расчёта): по журналу "
      f"{_fmt(l36['run']['cost']['compute_disk_ip_usd'])} долл. без передачи раннера (с ней {_fmt(l36['run']['cost']['total_usd'])}) при смете "
      f"{_fmt(l36['estimate_usd'], 2)} долл. ожидаемо, верх {_fmt(l36['upper_usd'], 2)} — смета и верх передачу раннера не включают; времени L1 "
      "для KV-1 нет — смета по `runner.py plan` после сборки.")
    A("")
    A("```bash")
    A("python3 kv1_v23_summary.py summary                    # -> kv1_v23_summary.json (секунды); повторы — kv1_replay/, --replay <файл> заменяет их")
    A("python3 kv1_v23_summary.py readme                     # этот раздел README из kv1_v23_summary.json; --check - только сверка")
    A("GTU_PROCESS_PROFILE=simple python3 kv1_v23_summary.py redetail --in <повтор> --out <файл>   # деталь по геному текущим кодом")
    A("GTU_PROCESS_PROFILE=simple python3 kv1_v23_summary.py replay --profile simple --uid KV-1:009:00384574 --workers 4 --out <файл>")
    A("GTU_PROCESS_PROFILE= python3 kv1_v23_summary.py replay --profile full --uid KV-1:008:00222816 --workers 4 --out <файл>")
    A("python3 -m pytest -q test_kv1_v23_summary.py test_kv1_v23_check.py test_kv1_v23_json.py")
    A("# код L0 изменился (funnel_l0.code_sha != PLAN_CODE_SHA), итогов v3e KV-3 нет, файла jobs_l1_v36.json нет, прогон L1 v3.6 KV-3 не посчитан "
      "или не сходится с файлом задач (ledger.jsonl, aws/l1_v36/): summary откажет - обновить план воронки, затем summary и readme")
    A(f"# запуск и итоги CalculiX уровня 1 v3.6 ({l36['fea']['jobs_file']}): только summary и readme - состояние из ledger.jsonl (последний "
      f"run_start задачи и его run_end) и ветки ({L1_V36_FEA_GLOB}/**/{FEA_RESULTS}, метка {FEA_DONE}, {L1_V36_REMERGE_GLOB})")
    A("```")
    return "\n".join(out) + "\n"


def section_span(text, head):
    """[начало, конец) раздела с заголовком head: до следующего заголовка уровня 1-3 вне блока кода или до конца файла"""
    i = text.index(head)
    pos = text.find("\n", i)
    pos = len(text) if pos < 0 else pos + 1
    fence = False
    for ln in text[pos:].splitlines(keepends=True):
        if ln.startswith("```"):
            fence = not fence
        elif not fence and re.match(r"#{1,3} ", ln):
            return i, pos
        pos += len(ln)
    return i, len(text)


def readme_apply(text, sec):
    """раздел README_H заменяется на месте (разделы после него остаются), без него - дописывается в конец; строка файла в таблице
    «Файлы» - после строки test_process.py (README_ANCHOR)"""
    if README_H in text:
        i, j = section_span(text, README_H)
        rest = text[j:]
        text = text[:i] + sec + ("\n" + rest if rest else "")
    else:
        text = text.rstrip("\n") + "\n\n" + sec
    old = [ln for ln in text.splitlines(keepends=True) if ln.startswith("| `kv1_v23_summary.py` → ")]
    for ln in old:
        text = text.replace(ln, "")
    m = README_ANCHOR.search(text)
    if not m:
        raise SystemExit("README: нет строки test_process.py в таблице «Файлы»")
    return text[:m.end()] + README_ROW + text[m.end():]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sp = sub.add_parser("replay")
    sp.add_argument("--profile", required=True, choices=PROFILES)
    sp.add_argument("--uid", required=True)
    sp.add_argument("--workers", default="1")
    sp.add_argument("--out", required=True)
    sp = sub.add_parser("redetail", help="запись с деталями по геному файла replay текущим кодом (профиль - из окружения)")
    sp.add_argument("--in", dest="inp", required=True)
    sp.add_argument("--out", required=True)
    sp = sub.add_parser("readme", help="раздел README процесса из итога summary (--check - сверка без записи, код 1 при расхождении)")
    sp.add_argument("--in", dest="inp", default=OUT)
    sp.add_argument("--readme", default=README)
    sp.add_argument("--check", action="store_true")
    sp = sub.add_parser("summary")
    sp.add_argument("--replay", action="append", default=[], help="файл итога replay (можно несколько; по умолчанию - REPLAYS из kv1_replay/)")
    sp.add_argument("--no-replay", action="store_true", help="без повторов острова")
    sp.add_argument("--out", default=OUT)
    a = ap.parse_args(argv)
    if a.cmd == "replay":
        r = replay(a.profile, a.uid, int(a.workers), log=lambda s: print(s, flush=True))
        env = f"GTU_PROCESS_PROFILE={a.profile if a.profile != 'full' else ''} "
        r["command"] = f"{env}python3 routes/gtu/process/kv1_v23_summary.py replay --profile {a.profile} --uid {a.uid} --workers N --out <файл>"
        with open(a.out, "w", encoding="utf-8") as f:          # геном - до записи с деталями (повтор долгий)
            json.dump(r, f, ensure_ascii=False, indent=1)
            f.write("\n")
        r["detail"] = detail(a.profile, a.uid, r["genome"])
        with open(a.out, "w", encoding="utf-8") as f:
            json.dump(r, f, ensure_ascii=False, indent=1)
            f.write("\n")
        print(a.out, "fitness", r["detail"].get("fitness"))
        return 0
    if a.cmd == "redetail":
        import process_space as PS
        r = json.load(open(a.inp, encoding="utf-8"))
        want = r["profile"] if r["profile"] != "full" else ""
        if PS.PROFILE != want:
            raise SystemExit(f"GTU_PROCESS_PROFILE={PS.PROFILE!r}, нужен {want!r}")
        r["detail"] = detail(r["profile"], r["uid"], r["genome"])
        with open(a.out, "w", encoding="utf-8") as f:
            json.dump(r, f, ensure_ascii=False, indent=1)
            f.write("\n")
        print(a.out, "fitness", r["detail"].get("fitness"))
        return 0
    if a.cmd == "readme":
        sec = readme_section(json.load(open(a.inp, encoding="utf-8")))
        text = open(a.readme, encoding="utf-8").read()
        new = readme_apply(text, sec)
        if a.check:
            print("README: раздел KV-1 актуален" if new == text else "README: раздел KV-1 расходится с итогом")
            return 0 if new == text else 1
        if new != text:
            with open(a.readme, "w", encoding="utf-8") as f:
                f.write(new)
        print(rel(a.readme), "обновлён" if new != text else "без изменений")
        return 0
    res = build([] if a.no_replay else (a.replay or REPLAYS))
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
        f.write("\n")
    print(rel(a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
