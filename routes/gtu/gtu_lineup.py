"""Линейка типоразмеров двигателя-заменителя KV-1 … KV-n.

Решение владельца 14.11.2026: типоразмеры газогенератора называются KV-1, KV-2 и
так далее — порядковыми номерами по росту мощности на валу. Основа — мягкий допуск
пакета (решение того же дня) и охват 75 % расхода: frames["мягкий"] из
gtu_family_results.json. Номер типоразмера — его место по мощности на валу верхнего
(самого мощного) исполнения, которое он закрывает. Это раскладка RULE = "1411":
функция lineup(), файл gtu_lineup_results.json (правило 14.11.2026; файл пересчитан 04.12.2026 только
из-за чистки закрытого документа: в KV-4 ушёл Taurus 70 привод, n 3 → 2, P_вал min 8,29 → 8,40 МВт; остальное то же).

Решение владельца 04.12.2026 «Линейка по нужной работе, KV-6 по Mars 100» (разбор KV-6
04.12.2026) — раскладка RULE = "w" (по умолчанию): функция lineup_w(), файл
gtu_lineup_w_results.json.
  * Нужная удельная работа исполнения w = P_вал / ((1 + alpha)·G0): G0 — расход воздуха
    исходной установки (выхлоп / 1,017, слот gtu_family: G_air), alpha = 0,2 — мягкий
    допуск пакета по расходу; P_вал генераторного исполнения — мощность на клеммах,
    делённая на КПД генератора с редуктором по паспорту (gtu_family.ETA_GEN_PASSPORT).
  * Исполнения с w > W_SIMPLE_MAX уходят из простой линейки в ветку «с запасом»
    (монокристаллическая 1-я ступень — отдельный лейн): простая литая машина (K418,
    класс K, T41 1100 °C, ресурс 25 000 ч) даёт по подробным моделям 252–254 кДж/кг.
  * Остальные раскладываются по типоразмерам тем же правилом охвата 75 % расхода
    (gtu_family.frames) по расходу нового двигателя (слот gtu_family, сценарий «мягкий»).
  * Представитель типоразмера — исполнение с наибольшей нужной w (при равенстве до
    W_TIE — генераторное: частота вала пакета задана генератором).
  * Номер KV-n — номер типоразмера 14.11.2026, в котором был представитель: имена прежних
    расчётов сохраняются, KV-6 — типоразмер Mars 100 (решение владельца); номер, у которого
    в простой линейке не осталось представителя, не занимается.
  * Расчётная точка размера (point) — представитель, если размер не закреплён в
    POINT_PIN (закрепление — до решения владельца, с причиной в файле итога).
  * Каждая запись паспортов fleet — ровно в одном месте: размер, ветка или «вне линейки» с причиной
    (рекуператор; семья не закрыла; нет данных паспорта — пустое поле, в том числе после чистки
    закрытого документа 04.12.2026). Исполнения, которые решение 04.12.2026 относит к ветке, но
    нужную w которых без открытого источника не посчитать, — «вне линейки» с пометкой решения.

Скрипт ничего не пересчитывает в цикле: он читает результат gtu_family.py и паспорта fleet (только
состав записей и пустые поля).

Запуск: python3 gtu_lineup.py            → gtu_lineup_w_results.json (решение 04.12.2026)
        python3 gtu_lineup.py --rule 1411 → gtu_lineup_results.json (раскладка 14.11.2026; только от семейства
            с допущением КПД генератора: GTU_ETA_GEN_PASSPORT=0 python3 gtu_family.py, затем снова python3 gtu_family.py)
"""
import argparse
import datetime
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)

SCENARIO = "мягкий"   # решение владельца 14.11.2026
TOL = 0.051           # расходы в результате округлены до 0,1 (типоразмер) и 0,01 (исполнение)
RULE = "w"            # переключатель: "w" - решение 04.12.2026; "1411" - прежняя раскладка (lineup, gtu_lineup_results.json)
SPAN = 0.75           # охват расхода типоразмера (gtu_family.frames, решение 14.11.2026)
W_SIMPLE_MAX = 254.0  # кДж/кг: верх лучших подробных моделей простой литой машины (разбор KV-6 04.12.2026) - оценка
W_SIMPLE_NOTE = ("верх удельной работы простой литой машины (K418, класс K - охлаждаются сопловой аппарат и рабочая лопатка 1-й "
                 "ступени, T41 <= 1100 °C, ресурс >= 25 000 ч) по подробным моделям: уровень 0 v3 - 252,0 (T1) … 259,6 (T3, без "
                 "запаса окна), процесс v2 simple (локальный мини-прогон) - 253,3–253,7 у ближайших элит KV-6 (разбор KV-6 04.12.2026, разделы 2.3 и 3.2; "
                 "скрипты разбора в репозиторий не вошли - data/known_gaps.json, gtu-lineup-0412-sources); граница 254 - оценка, "
                 "погрешность моделей 1–2 %")
W_TIE = 0.05          # кДж/кг: равенство нужной w (округление P_вал до 1 кВт и G0 до 0,01 кг/с)
F_FAMILY = "gtu_family_results.json"
F_1411 = "gtu_lineup_results.json"
F_W = "gtu_lineup_w_results.json"
# Закрепление расчётной точки размера до решения владельца (решение владельца принимается отдельно, с вариантами).
POINT_PIN = {
    "KV-3": (("Taurus 60", "генератор"),
             "главная точка трека: на Taurus 60 построены уровни 1-3 воронки, frame3, SU2 и CalculiX KV-3; по правилу «наибольшая "
             "нужная w» представитель KV-3 - SGT-100 5,7 МВт привод (249,0 против 230,5 кДж/кг) - точка KV-3 ждёт решения "
             "владельца"),
}
# Решение владельца 04.12.2026: в ветку «с запасом» - Titan 130 ×2, Taurus 65, Taurus 70 ×2, SGT-400 13/15 МВт ×4 (сверено по
# паспортам: Taurus 65 - только генераторное исполнение). Список - для сверки расчёта с решением (branch_decision в файле итога).
BRANCH_DECISION = (("Titan 130", "генератор"), ("Titan 130", "привод"), ("Taurus 65", "генератор"), ("Taurus 70", "генератор"),
                   ("Taurus 70", "привод"), ("SGT-400 (13 MW version)", "генератор"), ("SGT-400 (13 MW version)", "привод"),
                   ("SGT-400 (15 MW version)", "генератор"), ("SGT-400 (15 MW version)", "привод"))
FLOW_TOL = 0.001      # «у скольких стало хуже» по расходу: изменение доли G исполнения / G рамки размера больше этого
FLEET_FIELDS = (("power_kW", "мощность"), ("exh_flow_kg_s", "расход выхлопа"), ("exh_temp_C", "температура выхлопа"))


def base_model(m):
    return re.sub(r"\s*(\(.*?\))", "", m).strip()


def lineup(fam, scenario=SCENARIO):
    out = []
    for f in fam["frames"][scenario]:
        mem = [s for s in fam["slots"] if s.get(scenario) and f["G_min"] - TOL <= s[scenario]["G"] <= f["G_frame"] + TOL]
        if len(mem) != f["n"]:
            raise ValueError(f"типоразмер {f}: исполнений найдено {len(mem)}, в результате {f['n']}")
        out.append(dict(
            G_frame_kg_s=f["G_frame"], G_min_kg_s=f["G_min"], n=f["n"],
            P_shaft_MW_min=round(min(s["P_shaft_kW"] for s in mem) / 1000, 2),
            P_shaft_MW_max=round(max(s["P_shaft_kW"] for s in mem) / 1000, 2),
            members=[dict(model=s["model"], variant=s["variant"], P_kW=s["P_kW"], P_shaft_kW=s["P_shaft_kW"],
                          arch=s[scenario]["arch"], cool=s[scenario]["cool"], G_kg_s=s[scenario]["G"])
                     for s in sorted(mem, key=lambda s: s["P_shaft_kW"])],
            models=sorted({base_model(s["model"]) for s in mem}),
        ))
    out.sort(key=lambda x: (x["P_shaft_MW_max"], x["G_frame_kg_s"]))
    for i, x in enumerate(out, 1):
        x["name"] = f"KV-{i}"
    return out


# =========================================================================== решение 04.12.2026: линейка по нужной работе
def alpha_of(fam, scenario=SCENARIO):
    return float(fam["scenarios"][scenario]["alpha"])


def w_need(s, alpha):
    """нужная удельная работа исполнения, кДж/кг: P_вал / ((1 + alpha)·G0), G0 - расход воздуха исходной установки"""
    return s["P_shaft_kW"] / ((1.0 + alpha) * s["G_air"])


def frames_members(items, span=SPAN):
    """то же правило, что gtu_family.frames (наибольший расход - рамка, в неё все с G >= span·G_frame, дальше - следующий),
    но с составом: [(G_frame, [элементы])] по росту расхода; элемент - (G, что угодно)"""
    srt = sorted(items, key=lambda t: t[0])
    out, i = [], len(srt) - 1
    while i >= 0:
        Gf = srt[i][0]
        mem = [t for t in srt if span * Gf <= t[0] <= Gf]
        out.append((Gf, mem))
        i -= len(mem)
        while i >= 0 and srt[i][0] >= span * Gf:
            i -= 1
    return out[::-1]


def _key(m):
    return (m["model"], m["variant"])


def fleet_records(fam):
    """все записи паспортов fleet, по которым считалось семейство (fam["inputs"]): [(модель, исполнение), пустые поля, файл]"""
    out = []
    for p in fam["inputs"]:
        d = json.load(open(os.path.join(HERE, p), encoding="utf-8"))
        for r in d.get("models", d.get("records", [])) if isinstance(d, dict) else d:
            model = r.get("model") or (d.get("model") if isinstance(d, dict) else None)
            gen = str(r.get("variant", "")).upper().startswith(("GS", "PG"))
            miss = [nm for k, nm in FLEET_FIELDS if r.get(k) in (None, "", 0)]
            out.append(dict(model=model, variant="генератор" if gen else "привод", missing=miss, src=os.path.basename(p)))
    return out


def outside_of(fam, scenario=SCENARIO, decision=BRANCH_DECISION):
    """«вне линейки» с причиной: слоты, которые семья не закрыла (рекуператор, нет схемы), и записи паспортов без слота (пустые поля);
    у исполнений из решения о ветке - пометка решения (нужная w без открытого источника не считается)"""
    slot = {_key(s): s for s in fam["slots"]}
    out = [dict(model=s["model"], variant=s["variant"], why="рекуперативная установка (считается отдельно)" if s.get("recup")
                else "семья не закрыла исполнение") for s in fam["slots"] if not s.get(scenario)]
    for r in fleet_records(fam):
        if _key(r) in slot:
            continue
        why = ("нет данных паспорта: " + ", ".join(r["missing"]) + " - поле пустое (нет открытого источника или не опубликовано), "
               "нужная w не считается") if r["missing"] else "нет слота семейства"
        e = dict(model=r["model"], variant=r["variant"], why=why, src=r["src"])
        if _key(r) in decision:
            e["decision_0412"] = ("решение владельца 04.12.2026 относит исполнение к ветке «с запасом»; без открытого источника "
                                  "расхода выхлопа нужная w не считается - в ветку по решению, не по расчёту")
        out.append(e)
    return out


def _rep(mem):
    """представитель: наибольшая нужная w; равенство до W_TIE - генераторное, затем больший расход нового двигателя"""
    wmax = max(m["w_need_kJkg"] for m in mem)
    top = [m for m in mem if m["w_need_kJkg"] >= wmax - W_TIE]
    return max(top, key=lambda m: (m["variant"] == "генератор", m["w_need_kJkg"], m["G_kg_s"]))


def _member(s, alpha, scenario, kv1411):
    c = s[scenario]
    return dict(model=s["model"], variant=s["variant"], P_kW=s["P_kW"], P_shaft_kW=s["P_shaft_kW"],
                eta_gen=s.get("eta_gen"), eta_gen_src=s.get("eta_gen_src"), G0_kg_s=s["G_air"], EGT0_C=s["EGT0"],
                w_need_kJkg=round(w_need(s, alpha), 1), G_kg_s=c["G"], arch=c["arch"], cool=c["cool"], T41_C=c["T41"],
                w_family_kJkg=c["w"], kv_1411=kv1411.get(_key(s)))


def lineup_w(fam, lu1411, scenario=SCENARIO, w_max=W_SIMPLE_MAX, pin=None):
    """линейка по нужной работе (решение 04.12.2026): (размеры простой линейки, ветка «с запасом», вне линейки)"""
    pin = POINT_PIN if pin is None else pin
    alpha = alpha_of(fam, scenario)
    kv1411 = {_key(m): f["name"] for f in lu1411 for m in f["members"]}
    closed = [s for s in fam["slots"] if s.get(scenario)]
    outside = outside_of(fam, scenario)
    mems = [_member(s, alpha, scenario, kv1411) for s in closed]
    simple = [m for m in mems if m["w_need_kJkg"] <= w_max]
    branch = sorted((m for m in mems if m["w_need_kJkg"] > w_max), key=lambda m: -m["w_need_kJkg"])
    sizes, used = [], set()
    for Gf, mem in frames_members([(m["G_kg_s"], m) for m in simple]):
        mem = [m for _, m in mem]
        rep = _rep(mem)
        name = rep["kv_1411"]
        if not name or name in used:
            raise ValueError(f"размер с представителем {_key(rep)}: номер 14.11.2026 {name!r} не найден или занят")
        used.add(name)
        old = next(f for f in lu1411 if f["name"] == name)
        p_mv, p_note = (pin[name][0], pin[name][1]) if name in pin else (_key(rep), None)
        point = next((m for m in mem if _key(m) == tuple(p_mv)), None)
        if point is None:
            raise ValueError(f"{name}: закреплённая точка {p_mv} не входит в размер")
        G_min = min(m["G_kg_s"] for m in mem)
        old_keys, new_keys = {_key(m) for m in old["members"]}, {_key(m) for m in mem}
        sizes.append(dict(
            name=name, G_frame_kg_s=round(Gf, 2), G_min_kg_s=round(G_min, 2), span=round(G_min / Gf, 3), n=len(mem),
            P_shaft_MW_min=round(min(m["P_shaft_kW"] for m in mem) / 1000, 2),
            P_shaft_MW_max=round(max(m["P_shaft_kW"] for m in mem) / 1000, 2),
            w_need_min_kJkg=min(m["w_need_kJkg"] for m in mem), w_need_max_kJkg=max(m["w_need_kJkg"] for m in mem),
            representative=dict(model=rep["model"], variant=rep["variant"], w_need_kJkg=rep["w_need_kJkg"],
                                P_shaft_kW=rep["P_shaft_kW"], G0_kg_s=rep["G0_kg_s"], G_kg_s=rep["G_kg_s"]),
            point=dict(model=point["model"], variant=point["variant"], w_need_kJkg=point["w_need_kJkg"], pinned=p_note is not None,
                       note=p_note, members_above_point=sum(m["w_need_kJkg"] > point["w_need_kJkg"] + W_TIE for m in mem)),
            members=sorted(mem, key=lambda m: m["P_shaft_kW"]),
            models=sorted({base_model(m["model"]) for m in mem}),
            vs_1411=dict(representative_1411=_rep_1411(old), joined=sorted(" ".join(k) for k in new_keys - old_keys),
                         left=sorted(" ".join(k) for k in old_keys - new_keys)),
        ))
    sizes.sort(key=lambda x: (x["P_shaft_MW_max"], x["G_frame_kg_s"]))
    groups = [dict(G_frame_kg_s=round(Gf, 2), G_min_kg_s=round(min(m["G_kg_s"] for _, m in g), 2),
                   members=[" ".join(_key(m)) for _, m in sorted(g, key=lambda t: t[1]["P_shaft_kW"])],
                   w_need_max_kJkg=max(m["w_need_kJkg"] for _, m in g))
              for Gf, g in frames_members([(m["G_kg_s"], m) for m in branch])]
    return sizes, dict(members=branch, groups_provisional=groups), outside


def _rep_1411(f):
    """представитель 14.11.2026 (выбор воронки и blocks/_track): генераторное исполнение с наибольшим расходом нового двигателя"""
    gen = [m for m in f["members"] if m["variant"] == "генератор"]
    m = max(gen, key=lambda m: m["G_kg_s"])
    return " ".join(_key(m))


def coverage_check(fam, sizes, branch, outside=None, scenario=SCENARIO):
    """каждое закрытое семьёй исполнение - ровно в одном месте: размер простой линейки или ветка «с запасом»; с outside - и каждая
    запись паспортов fleet ровно в одном месте: размер, ветка или «вне линейки»"""
    closed = sorted(_key(s) for s in fam["slots"] if s.get(scenario))
    got = sorted([_key(m) for x in sizes for m in x["members"]] + [_key(m) for m in branch["members"]])
    res = dict(closed=len(closed), placed=len(got), ok=closed == got)
    if outside is not None:
        fleet = sorted(_key(r) for r in fleet_records(fam))
        allp = sorted(got + [_key(m) for m in outside])
        res.update(fleet_records=len(fleet), outside=len(outside), fleet_ok=fleet == allp)
        res["ok"] = res["ok"] and res["fleet_ok"]
    return res


def branch_decision_check(branch, outside, decision=BRANCH_DECISION):
    """сверка ветки «с запасом» с решением владельца: по расчёту (нужная w > W_SIMPLE_MAX) + вне линейки с пометкой решения"""
    calc = {_key(m) for m in branch["members"]}
    by_dec = {_key(m) for m in outside if m.get("decision_0412")}
    dec = set(decision)
    return dict(decision=len(dec), by_calc=len(calc & dec), by_decision_no_open_source=sorted(" ".join(k) for k in by_dec),
                calc_not_in_decision=sorted(" ".join(k) for k in calc - dec),
                decision_not_placed=sorted(" ".join(k) for k in dec - calc - by_dec), ok=(calc | by_dec) == dec and not (calc - dec))


def member_changes(fam, lu1411, sizes, alpha, scenario=SCENARIO):
    """у скольких стало хуже (правка «в среднем лучше»): каждое исполнение простой линейки 04.12 против раскладки 14.11 -
    (1) закрывает ли его расчётная точка размера по нужной w (было: точка 14.11 - генераторное с наибольшим расходом; w - по
    текущему слоту у обеих); (2) доля расхода G исполнения / G рамки размера (было - файл 14.11, стало - текущий слот)"""
    slot = {_key(s): s for s in fam["slots"]}
    old_frame, old_pt, old_G = {}, {}, {}
    for f in lu1411:
        pt = tuple(_rep_1411(f).rsplit(" ", 1))
        for m in f["members"]:
            # рамка 14.11 - наибольший расход члена (G_frame файла округлён до 0,1 - доля считалась бы с ошибкой округления)
            old_frame[_key(m)], old_pt[_key(m)], old_G[_key(m)] = max(z["G_kg_s"] for z in f["members"]), pt, m["G_kg_s"]
    rows = []
    for x in sizes:
        wp = x["point"]["w_need_kJkg"]
        for m in x["members"]:
            k = _key(m)
            if k not in old_frame:
                continue
            w_old_pt = round(w_need(slot[old_pt[k]], alpha), 1)
            r0, r1 = old_G[k] / old_frame[k], m["G_kg_s"] / x["G_frame_kg_s"]
            rows.append(dict(member=" ".join(k), kv_1411=m["kv_1411"], kv=x["name"], w_need_kJkg=m["w_need_kJkg"],
                             covered_1411=m["w_need_kJkg"] <= w_old_pt + W_TIE, covered=m["w_need_kJkg"] <= wp + W_TIE,
                             flow_share_1411=round(r0, 3), flow_share=round(r1, 3),
                             flow=("хуже" if r1 < r0 - FLOW_TOL else "лучше" if r1 > r0 + FLOW_TOL else "так же")))
    cnt = lambda f: sum(1 for r in rows if f(r))  # noqa: E731
    return dict(rule="покрытие: нужная w исполнения <= w расчётной точки размера + 0,05; расход: доля G исполнения / G рамки "
                     f"размера, изменение больше {FLOW_TOL} - хуже (меньше доля - машина дальше от расчётного расхода рамки) или лучше",
                n=len(rows), covered_worse=cnt(lambda r: r["covered_1411"] and not r["covered"]),
                covered_better=cnt(lambda r: r["covered"] and not r["covered_1411"]),
                flow_worse=cnt(lambda r: r["flow"] == "хуже"), flow_better=cnt(lambda r: r["flow"] == "лучше"),
                flow_same=cnt(lambda r: r["flow"] == "так же"),
                changed=[r for r in rows if r["flow"] != "так же" or r["covered"] != r["covered_1411"]])


def points_shortfall(sizes, key="point"):
    """сколько исполнений требуют больше нужной w, чем расчётная точка размера (их точка размера не закрывает)"""
    out = {}
    for x in sizes:
        w0 = x[key]["w_need_kJkg"]
        out[x["name"]] = [" ".join(_key(m)) for m in x["members"] if m["w_need_kJkg"] > w0 + W_TIE]
    return out


def eta_sensitivity(fam, sizes, branch, scenario=SCENARIO, w_max=W_SIMPLE_MAX):
    """разброс паспортного КПД генератора с редуктором: у генераторных исполнений без пары - крайние значения разброса
    вместо допущения; меняется ли состав (простая линейка / ветка) и представители размеров"""
    ep = fam.get("eta_gen_passport") or {}
    spread = ep.get("spread")
    if not spread:
        return None
    alpha = alpha_of(fam, scenario)
    res = {}
    for e in spread:
        moved, reps = [], {}
        for x in sizes + [dict(name="ветка", members=branch["members"])]:
            mem = []
            for m in x["members"]:
                m = dict(m)
                if m["variant"] == "генератор" and str(m.get("eta_gen_src", "")).startswith("допущение"):
                    m["w_need_kJkg"] = round(m["P_kW"] / e / ((1 + alpha) * m["G0_kg_s"]), 1)
                if (m["w_need_kJkg"] > w_max) != (x["name"] == "ветка"):
                    moved.append(" ".join(_key(m)))
                mem.append(m)
            if x["name"] != "ветка":
                reps[x["name"]] = " ".join(_key(_rep(mem)))
        res[f"{e:.5f}"] = dict(moved=moved, representatives=reps,
                               representatives_changed=[k for k, v in reps.items()
                                                        if v != " ".join(_key(next(z for z in sizes if z["name"] == k)["representative"]))])
    return dict(spread=spread, by_eta=res)


def build_w(fam, lu1411):
    sizes, branch, outside = lineup_w(fam, lu1411)
    alpha, slot = alpha_of(fam), {_key(s): s for s in fam["slots"]}
    old_short = {}
    for f in lu1411:                    # 14.11.2026: точка размера - генераторное исполнение с наибольшим расходом
        wr = w_need(slot[tuple(_rep_1411(f).rsplit(" ", 1))], alpha)
        old_short[f["name"]] = [" ".join(_key(m)) for m in f["members"] if w_need(slot[_key(m)], alpha) > wr + W_TIE]
    return dict(
        method="Линейка по нужной работе (решение владельца 04.12.2026 «Линейка по нужной работе, KV-6 по Mars 100»): нужная "
               "удельная работа исполнения w = P_вал / ((1 + alpha)·G0), G0 = выхлоп / 1,017 (слот gtu_family_results.json), alpha = "
               f"{alpha_of(fam)} (мягкий допуск пакета 14.11.2026); исполнения с w > {W_SIMPLE_MAX} кДж/кг - в ветку «с запасом»; "
               "остальные - по типоразмерам правилом охвата 75 % расхода нового двигателя (gtu_family.frames, сценарий «мягкий»); "
               "представитель - наибольшая нужная w (равенство до 0,05 - генераторное); номер KV-n - номер типоразмера 14.11.2026, "
               "в котором был представитель. Цикл не пересчитывается. Все w - модели трека на уровне облика (оценка).",
        software="python3",
        date=datetime.date.today().isoformat(),
        script="routes/gtu/gtu_lineup.py",
        inputs=[F_FAMILY, F_1411],
        decision="решение владельца 04.12.2026: «Линейка по нужной работе, KV-6 по Mars 100»; ветка «с запасом» - монокристаллическая "
                 "1-я ступень, отдельный лейн",
        scenario=SCENARIO, alpha=alpha_of(fam), w_simple_max_kJkg=W_SIMPLE_MAX, w_simple_max_note=W_SIMPLE_NOTE, span=SPAN,
        eta_gen=dict(fam.get("eta_gen_passport") or {}, sensitivity=eta_sensitivity(fam, sizes, branch)),
        lineup=sizes,
        branch_margin=dict(branch, note="исполнения с нужной w выше простой литой машины - в ветку «с запасом» (отдельный лейн); "
                                        "группы по тому же правилу охвата 75 % расхода - предварительно, состав размеров ветки "
                                        "решает её лейн"),
        outside=outside,
        branch_decision=branch_decision_check(branch, outside),
        coverage=coverage_check(fam, sizes, branch, outside),
        member_changes=member_changes(fam, lu1411, sizes, alpha),
        shortfall=dict(rule="исполнения размера с нужной w больше, чем у расчётной точки размера (+0,05): точка их не закрывает",
                       before_1411={k: v for k, v in old_short.items()},
                       before_1411_count=sum(len(v) for v in old_short.values()),
                       after_point=points_shortfall(sizes, "point"),
                       after_point_count=sum(len(v) for v in points_shortfall(sizes, "point").values()),
                       after_representative_count=sum(len(v) for v in points_shortfall(sizes, "representative").values())),
        names_free=sorted({f["name"] for f in lu1411} - {x["name"] for x in sizes}),
    )


def build_1411(fam):
    return dict(
        method="Раскладка исполнений по типоразмерам газогенератора из gtu_family_results.json (сценарий «мягкий», "
               "охват 75 % расхода); номер KV-n — место типоразмера по мощности на валу верхнего исполнения "
               "(решение владельца 14.11.2026).",
        software="python3",
        date=datetime.date.today().isoformat(),
        inputs=[F_FAMILY],
        scenario=SCENARIO,
        lineup=lineup(fam),
    )


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--rule", default=RULE, choices=["w", "1411"])
    a = ap.parse_args(argv)
    fam = json.load(open(F_FAMILY, encoding="utf-8"))
    if a.rule == "1411":
        if fam.get("eta_gen_passport"):
            # раскладка 14.11.2026 - с допущением КПД генератора: файл 14.11 - вход правила w (kv_1411, before_1411), а точки
            # раскладки 1411 воронки и процесса читают его составы; пересчёт по паспортному семейству сдвинул бы их молча
            raise SystemExit("gtu_lineup.py --rule 1411: семейство посчитано с паспортным КПД генератора (eta_gen_passport). "
                             "Раскладка 14.11.2026 считается от семейства с допущением: GTU_ETA_GEN_PASSPORT=0 python3 gtu_family.py && "
                             "python3 gtu_lineup.py --rule 1411 && python3 gtu_family.py && python3 gtu_lineup.py")
        res = build_1411(fam)
        json.dump(res, open(F_1411, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        for x in res["lineup"]:
            print(f"{x['name']:5s} G {x['G_min_kg_s']:>6.1f}…{x['G_frame_kg_s']:<6.1f} кг/с  "
                  f"P вала {x['P_shaft_MW_min']:>5.2f}…{x['P_shaft_MW_max']:<5.2f} МВт  n={x['n']:>2}  {', '.join(x['models'])}")
        return res
    lu1411 = json.load(open(F_1411, encoding="utf-8"))["lineup"]
    res = build_w(fam, lu1411)
    json.dump(res, open(F_W, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    for x in res["lineup"]:
        r, p = x["representative"], x["point"]
        print(f"{x['name']:5s} G {x['G_min_kg_s']:>6.2f}…{x['G_frame_kg_s']:<6.2f} кг/с  P вала {x['P_shaft_MW_min']:>5.2f}…"
              f"{x['P_shaft_MW_max']:<5.2f} МВт  n={x['n']:>2}  w {x['w_need_min_kJkg']:.1f}…{x['w_need_max_kJkg']:.1f}  "
              f"представитель {r['model']} {r['variant']} ({r['w_need_kJkg']})"
              + (f"  точка {p['model']} {p['variant']} ({p['w_need_kJkg']}, закреплена)" if p["pinned"] else ""))
    print("ветка «с запасом»:", ", ".join(f"{m['model']} {m['variant']} {m['w_need_kJkg']}" for m in res["branch_margin"]["members"]))
    print("свободные номера:", res["names_free"], " охват:", res["coverage"], " решение о ветке:", res["branch_decision"]["ok"])
    mc = res["member_changes"]
    print(f"у скольких хуже (из {mc['n']}): покрытие {mc['covered_worse']}, расход {mc['flow_worse']}; лучше: покрытие "
          f"{mc['covered_better']}, расход {mc['flow_better']}; так же по расходу {mc['flow_same']}")
    return res


if __name__ == "__main__":
    main()
