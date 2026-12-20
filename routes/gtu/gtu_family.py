"""Семейство двигателей-заменителей для линейки Solar и Siemens до 20 МВт.
Критерий владельца (14.11.2026): минимум движущихся частей, безусловная надёжность; мощность, частота
выходного вала и габарит - как у исходной установки; КПД может быть ниже.

Для каждой установки (модель x исполнение) перебираются архитектуры по возрастанию сложности:
  1В-1Ц  одновальный, одно центробежное колесо + турбина (только генератор: частота вала задана редуктором);
  2В-1Ц  двухвальный: газогенератор (одно центробежное колесо + одна ступень турбины) + свободная силовая турбина;
  2В-2Ц  двухвальный, два центробежных колеса на валу газогенератора;
и классы охлаждения: U - без охлаждения (T41 <= 1000 C), N - охлаждаемый только сопловой аппарат
(неподвижная литая деталь, T41 <= 1050 C), K - охлаждаемые сопловой аппарат и рабочая лопатка 1-й ступени (T41 <= 1200 C).
Для допуска по расходу alpha (прирост расхода к исходному) ищется наименьшая температура газа, при которой
удельная работа даёт исходную мощность; при равенстве - наибольший КПД.
Модель цикла - gtu_cycle.cycle (калибровка по SGT-400 и Taurus 60). Одновальная схема считается тем же циклом
(без потерь переходного канала - оценка в пользу двухвальной не более 0,3 п. п.).
Вход: файлы паспортов (аргументы командной строки или fleet/*.json). Выход: gtu_family_results.json."""
import json, math, glob, sys, os
from concurrent.futures import ProcessPoolExecutor
from gtu_cycle import cycle
import gtu_explore as E
import os as _os; _os.chdir(_os.path.dirname(_os.path.abspath(__file__)))

ARCH = {
    "1В-1Ц": dict(name="одновальный, одно центробежное колесо", rotors=1, nc=1, eta_pc=0.855, PR=[x / 4 for x in range(12, 28)]),
    "1В-2Ц": dict(name="одновальный, два центробежных колеса", rotors=1, nc=2, eta_pc=0.860, PR=[x / 2 for x in range(12, 33)]),
    "2В-1Ц": dict(name="двухвальный, одно центробежное колесо", rotors=2, nc=1, eta_pc=0.855, PR=[x / 4 for x in range(12, 28)]),
    "2В-2Ц": dict(name="двухвальный, два центробежных колеса", rotors=2, nc=2, eta_pc=0.860, PR=[x / 2 for x in range(12, 33)]),
}
COOL = {
    "U": dict(name="без охлаждения", T=[900, 925, 950, 975, 1000], xn=0.0, xr=0.0, rank=0),
    "N": dict(name="охлаждаемый сопловой аппарат", T=[1025, 1050], xn=0.03, xr=0.0, rank=1),
    "K": dict(name="охлаждаемые сопловой аппарат и рабочая лопатка", T=[1075, 1100, 1125, 1150, 1175, 1200], xn=0.055, xr=0.055, rank=2),
}
SCEN = {   # допуск: прирост расхода через вход и выхлоп пакета; прирост температуры выхлопа
    "строгий": dict(alpha=0.0, dT=25),
    "базовый": dict(alpha=0.10, dT=50),
    "мягкий": dict(alpha=0.20, dT=100),
}
D2_MAX = 0.90                    # м, наибольшая поковка титанового колеса (принято)
RECUP = ("Mercury",)             # рекуперативные установки: рекуператор пакета сохраняется, считаются отдельно
ETA_GEN = 0.972 * 0.985          # генератор и редуктор: перевод кВт на клеммах в кВт на валу двигателя (допущение)
FAR = 0.017                      # доля топлива в расходе выхлопа (оценка): расход воздуха = выхлоп / (1 + FAR)
# Решение владельца 04.12.2026 («Линейка по нужной работе», п. f): КПД генератора с редуктором - по паспортам. Где у одной
# машины есть генераторное (GS/PG) и приводное (MD) исполнения при одних условиях ISO - тот же двигатель в той же точке:
# та же схема валов, тот же расход и температура выхлопа, тот же расход топлива (мощность × удельный расход тепла), -
# КПД генератора с редуктором = отношение мощностей GS/MD (вторая проверка - отношение удельных расходов тепла MD/GS).
# Где пары нет - ETA_GEN (допущение 0,972·0,985), с пометкой в слоте. Переключатель: False - прежний расчёт (ETA_GEN у всех
# генераторных исполнений), результат совпадает с прежним до знака (проверено: gtu_family_results.json, 0 отличий кроме даты).
# Правка 19.12.2026 (L07): расход топлива против паспорта (fuel_pct) - по КПД после штрафа частоты одновального вала и с
# переводом вал -> клеммы тем же КПД генератора с редуктором, что и мощность (slot_eta_gen, fuel_vs_passport); до правки
# fuel_pct брал КПД до штрафа и сравнивал КПД на валу с паспортным на клеммах. Правка меняет fuel_pct при любом положении
# переключателя; поле eta_pkg (КПД на стыке пакета) - новое. Остальные поля итога - прежние (test_gtu_family.py).
ETA_GEN_PASSPORT = os.environ.get("GTU_ETA_GEN_PASSPORT", "1") != "0"
PAIR_TOL = dict(exh_rel=0.002, egt_K=1.0, fuel_rel=0.002)   # «одни условия»: выхлоп ±0,2 %, его температура ±1 K, топливо ±0,2 %


def _run(args):
    ak, ck, PR, T = args
    a, c = ARCH[ak], COOL[ck]
    try:
        r = cycle(PR, T, eta_pc=a["eta_pc"], eta_pt_gg=0.865, eta_pt_pt=0.885, x_ngv=c["xn"], x_rot=c["xr"], x_leak=0.015, W1=1.0)
        return dict(arch=ak, cool=ck, PR=PR, T41=T, w=r["sp_work_kJkg"], eta=r["eff"] * 100, EGT=r["EGT_C"], T3=r["T3_C"],
                    GG_ER=r["GG_ER"], PT_ER=r["PT_ER"])
    except Exception:
        return None


def grid():
    jobs = []
    for ak in ("1В-1Ц", "2В-2Ц"):          # 2В-1Ц имеет тот же цикл, что 1В-1Ц
        for ck, c in COOL.items():
            for PR in ARCH[ak]["PR"]:
                for T in c["T"]:
                    jobs.append((ak, ck, PR, T))
    with ProcessPoolExecutor(max_workers=4) as ex:
        pts = [p for p in ex.map(_run, jobs, chunksize=8) if p]
    pts += [dict(p, arch="2В-1Ц") for p in pts if p["arch"] == "1В-1Ц"]
    pts += [dict(p, arch="1В-2Ц") for p in pts if p["arch"] == "2В-2Ц"]
    return pts


def num(x):
    try:
        return float(str(x).replace(",", "").split()[0])
    except Exception:
        return None


def rpm_of(rec):
    """номинальная частота выходного вала: первое число в поле out_rpm"""
    v = rec.get("out_rpm")
    if isinstance(v, (int, float)):
        return float(v)
    if not v:
        return None
    import re
    m = re.findall(r"\d[\d\s,]*", str(v))
    vals = [float(x.replace(",", "").replace(" ", "")) for x in m if x.replace(",", "").replace(" ", "").isdigit()]
    vals = [x for x in vals if 1000 <= x <= 40000]
    return vals[0] if vals else None


def stages_sum(v):
    import re
    if v is None:
        return 0
    if isinstance(v, (int, float)):
        return int(v)
    # Пояснения в скобках не считать: в сверенных паспортах «18 (LP 10 + HP 8)»
    # и «15 (14-stage core + 1 zero-stage boost)» — это 18 и 15 ступеней, а не 36 и 30.
    # Слагаемые вне скобок («GP 2 (reaction) + PT 2», «1 HP + 2 LP + 3 PT») суммируются.
    s = re.sub(r"\([^()]*\)", " ", str(v))
    return sum(int(x) for x in re.findall(r"\b\d+\b", s) if int(x) < 30)


def _shafts_kind(v):
    return str(v or "").strip().lower().split()[0] if v else ""


def eta_gen_pairs(paths, tol=None):
    """КПД генератора с редуктором по паспортам: пары GS/PG и MD одной модели при одних условиях ISO (PAIR_TOL).
    Возвращает {модель: запись пары}; пары, не прошедшие условия, - тоже, с ok=False и причиной (для показа разброса)."""
    tol = dict(PAIR_TOL, **(tol or {}))
    out = {}
    for p in paths:
        d = json.load(open(p))
        recs = [dict(r, model=r.get("model") or (d.get("model") if isinstance(d, dict) else None))
                for r in (d.get("models", d.get("records", [])) if isinstance(d, dict) else d)]
        for g in recs:
            if not str(g.get("variant", "")).upper().startswith(("GS", "PG")):
                continue
            for m in recs:
                if m["model"] != g["model"] or not str(m.get("variant", "")).upper().startswith("MD"):
                    continue
                Pg, Pm = num(g.get("power_kW")), num(m.get("power_kW"))
                Wg, Wm = num(g.get("exh_flow_kg_s")), num(m.get("exh_flow_kg_s"))
                Tg, Tm = num(g.get("exh_temp_C")), num(m.get("exh_temp_C"))
                Hg, Hm = num(g.get("heat_rate_kJ_kWh")), num(m.get("heat_rate_kJ_kWh"))
                if not all((Pg, Pm, Wg, Wm, Tg, Tm, Hg, Hm)):
                    # пары не сравнить: в итог - только какие поля пусты (числа записей не переносятся: пустое поле паспорта -
                    # нет открытого источника или не опубликовано; чистка закрытого документа 04.12.2026)
                    miss = [f"{nm} {vk}" for vk, vals in (("GS", (Pg, Wg, Tg, Hg)), ("MD", (Pm, Wm, Tm, Hm)))
                            for nm, v in zip(("мощность", "расход выхлопа", "температура выхлопа", "удельный расход тепла"), vals) if not v]
                    out.setdefault(g["model"], dict(model=g["model"], src=os.path.basename(p), ok=False,
                                                    why="нет данных для сравнения: " + ", ".join(miss)))
                    continue
                why = []
                if _shafts_kind(g.get("shafts")) != _shafts_kind(m.get("shafts")):
                    why.append(f"разные схемы валов ({_shafts_kind(g.get('shafts'))} / {_shafts_kind(m.get('shafts'))})")
                if abs(Wg / Wm - 1) > tol["exh_rel"]:
                    why.append(f"расход выхлопа {Wg} / {Wm} кг/с")
                if abs(Tg - Tm) > tol["egt_K"]:
                    why.append(f"температура выхлопа {Tg:g} / {Tm:g} °C")
                if abs(Pg * Hg / (Pm * Hm) - 1) > tol["fuel_rel"]:
                    why.append(f"расход топлива отличается на {(Pg * Hg / (Pm * Hm) - 1) * 100:+.2f} %")
                out[g["model"]] = dict(model=g["model"], src=os.path.basename(p), P_gen_kW=Pg, P_md_kW=Pm,
                                       eta=round(Pg / Pm, 5), eta_hr=round(Hm / Hg, 5), exh_kg_s=[Wg, Wm], egt_C=[Tg, Tm],
                                       fuel_rel_pct=round((Pg * Hg / (Pm * Hm) - 1) * 100, 4), ok=not why,
                                       why="; ".join(why) or None)
    return out


def eta_gen_of(model, pairs):
    """(КПД генератора с редуктором, источник) генераторного исполнения модели: паспортная пара или допущение ETA_GEN"""
    pr = pairs.get(model)
    if pr and pr["ok"]:
        return pr["eta"], "паспорт: отношение мощностей GS/MD при одних условиях ISO"
    return ETA_GEN, "допущение 0,972·0,985 (пары GS/MD при одних условиях ISO в паспортах нет)"


def slots(paths):
    out = []
    pairs = eta_gen_pairs(paths) if ETA_GEN_PASSPORT else {}
    for p in paths:
        d = json.load(open(p))
        for r in d.get("models", d.get("records", [])) if isinstance(d, dict) else d:
            r = dict(r)
            r.setdefault("model", d.get("model") if isinstance(d, dict) else None)
            P, G, T = num(r.get("power_kW")), num(r.get("exh_flow_kg_s")), num(r.get("exh_temp_C"))
            if not (P and G and T):
                continue
            var = str(r.get("variant", "")).upper()
            gen = var.startswith(("GS", "PG"))
            eg, eg_src = eta_gen_of(r["model"], pairs) if (gen and ETA_GEN_PASSPORT) else (ETA_GEN, None)
            Psh = P / eg if gen else P
            out.append(dict(model=r["model"], variant="генератор" if gen else "привод", P_kW=P, P_shaft_kW=round(Psh),
                            G_air=round(G / (1 + FAR), 2), EGT0=T, eta0=num(r.get("eff_pct")), rpm0=rpm_of(r),
                            shafts0=r.get("shafts"), PR0=num(r.get("PR")), comp0=r.get("comp_stages"), turb0=r.get("turb_stages"),
                            pkg=(num(r.get("pkg_L_m")), num(r.get("pkg_W_m")), num(r.get("pkg_H_m"))),
                            w0=round(Psh / (G / (1 + FAR)), 1), src=os.path.basename(p),
                            wheels0=stages_sum(r.get("comp_stages")) + stages_sum(r.get("turb_stages")),
                            recup=any(k in str(r["model"]) for k in RECUP)))
            if ETA_GEN_PASSPORT:        # только при включённом переключателе: выключенный даёт прежний файл до знака
                out[-1].update(eta_gen=round(eg, 5) if gen else 1.0, eta_gen_src=eg_src if gen else "привод: мощность на валу")
    return out


def best_for(slot, pts, ak, ck, alpha, dT=None):
    Gcap = slot["G_air"] * (1 + alpha)
    w_req = slot["P_shaft_kW"] / Gcap
    cand = [p for p in pts if p["arch"] == ak and p["cool"] == ck and p["w"] >= w_req
            and (dT is None or p["EGT"] <= slot["EGT0"] + dT)]
    if not cand:
        return None
    Tmin = min(p["T41"] for p in cand)
    p = max((p for p in cand if p["T41"] == Tmin), key=lambda p: p["eta"])
    G = slot["P_shaft_kW"] / p["w"]
    eta_sh = p["eta"]           # КПД на валу, %, без округления; штраф частоты одновального вала (ниже) вычитается из него
    res = dict(arch=ak, cool=ck, PR=p["PR"], T41=p["T41"], w=round(p["w"], 1), eta=round(p["eta"], 1), G=round(G, 2),
               dG=round((G / slot["G_air"] - 1) * 100, 1), EGT=round(p["EGT"]), dEGT=round(p["EGT"] - slot["EGT0"]),
               fuel_pct=None)       # заполняется в конце (fuel_vs_passport) - после штрафа частоты
    # колесо компрессора (первое): диаметр и собственная частота
    PRs1 = p["PR"] if ARCH[ak]["nc"] == 1 else p["PR"] ** 0.5
    st = E.comp_stage(E.T0, E.P0, PRs1, G, "ti")
    res.update(D2=round(st["D2"], 3), n_gg=round(st["rpm"]), U2=round(st["U2"]))
    if st["D2"] <= D2_MAX:
        res["wheel"] = "односторонний вход"
    elif st["D2"] / math.sqrt(2) <= D2_MAX:
        res.update(wheel="двусторонний вход", D2=round(st["D2"] / math.sqrt(2), 3), n_gg=round(st["rpm"] * math.sqrt(2)))
    else:
        ngg = math.ceil((st["D2"] / math.sqrt(2) / D2_MAX) ** 2)
        res.update(wheel=f"{ngg} газогенератора параллельно, двусторонний вход", D2=round(st["D2"] / math.sqrt(2 * ngg), 3),
                   n_gg=round(st["rpm"] * math.sqrt(2 * ngg)), n_gg_units=ngg)
        if ak in ("1В-1Ц", "1В-2Ц"):
            return None
    # габарит: корпус центробежного компрессора ~1,9 D2 плюс 0,5 м на обвязку против меньшего из ширины и высоты пакета
    W, H = slot["pkg"][1], slot["pkg"][2]
    env = 1.9 * res["D2"] + 0.5
    res["envelope_m"] = round(env, 2)
    res["envelope_ok"] = None if not (W and H) else bool(env <= min(W, H))
    if ak in ("1В-1Ц", "1В-2Ц"):
        # частота вала одновального двигателя должна совпасть с частотой входа редуктора пакета
        need = slot["rpm0"]
        if not need:
            return None
        k = need / st["rpm"]
        # коэффициент расхода 0,06...0,11 вместо 0,085 -> частота x0,84...1,14; двусторонний вход -> x1,41
        if 0.84 <= k <= 1.14:
            eta_sh = p["eta"] - 1.5 * abs(math.log(k)) / math.log(1.14)
            res.update(rpm_fit="прямо", rpm_k=round(k, 2), eta=round(eta_sh, 1))
        elif 0.84 * 1.414 <= k <= 1.14 * 1.414:
            if res["wheel"] == "односторонний вход":
                res.update(wheel="двусторонний вход", D2=round(st["D2"] / math.sqrt(2), 3), n_gg=round(st["rpm"] * math.sqrt(2)))
                res["envelope_m"] = round(1.9 * res["D2"] + 0.5, 2)
                res["envelope_ok"] = None if not (W and H) else bool(res["envelope_m"] <= min(W, H))
            eta_sh = p["eta"] - 0.5 - 1.5 * abs(math.log(k / 1.414)) / math.log(1.14)
            res.update(rpm_fit="двусторонний вход колеса", rpm_k=round(k, 2), eta=round(eta_sh, 1))
        else:
            return None
        res["n_out"] = round(need)
    else:
        # силовая турбина под исходную частоту: окружная скорость <= 380 м/с, нагрузка ступени <= 1,6
        need = slot["rpm0"] or 9500
        dh = p["w"] * 1e3 / 0.99 * (1.0)          # работа СТ на кг воздуха ~ удельная работа цикла
        U = None
        for z in (1, 2, 3):
            Uz = math.sqrt(dh / z / 1.6)
            if Uz <= 380:
                U, zpt = Uz, z
                break
        if U is None:
            U, zpt = 380.0, 3
        res.update(pt_stages=zpt, pt_D=round(60 * U / (math.pi * need), 2), n_out=round(need))
    res["parts"] = dict(rotors=ARCH[ak]["rotors"], wheels=ARCH[ak]["nc"] + (1 if ARCH[ak]["rotors"] == 1 else 1 + res.get("pt_stages", 0)),
                        cooled=COOL[ck]["rank"])
    eg = slot_eta_gen(slot)
    res["fuel_pct"] = fuel_vs_passport(slot["eta0"], eta_sh, eg)
    res["eta_pkg"] = round(eta_sh * eg, 1)
    return res


def slot_eta_gen(slot):
    """КПД генератора с редуктором слота - тот же, которым slots() перевёл мощность клемм в мощность на валу: поле eta_gen
    (паспортная пара GS/MD или допущение ETA_GEN; у привода 1,0); без поля (переключатель ETA_GEN_PASSPORT выключен) -
    ETA_GEN у генераторного исполнения, 1,0 у приводного"""
    eg = slot.get("eta_gen")
    if eg:
        return eg
    return ETA_GEN if slot["variant"] == "генератор" else 1.0


def fuel_vs_passport(eta0, eta_shaft, eg):
    """расход топлива заменителя против исходной установки при одной мощности на стыке пакета, %: eta0 - КПД паспорта на стыке
    (клеммы у генератора, вал у привода), eta_shaft - КПД модели на валу после штрафа частоты, eg - slot_eta_gen.
    Топливо модели P_вал/eta_shaft = P_стык/(eg·eta_shaft), паспорта P_стык/eta0 -> отношение eta0/(eta_shaft·eg)."""
    return round((eta0 / (eta_shaft * eg) - 1) * 100) if eta0 else None


def choose(slot, pts, alpha, dT=None):
    order = []
    for ak in (["1В-1Ц", "1В-2Ц"] if slot["variant"] == "генератор" else []) + ["2В-1Ц", "2В-2Ц"]:
        for ck in ("U", "N", "K"):
            order.append((ak, ck))
    # сортировка по сложности: охлаждение важнее числа роторов для надёжности; затем роторы; затем колёса
    order.sort(key=lambda t: (COOL[t[1]]["rank"], ARCH[t[0]]["rotors"], ARCH[t[0]]["nc"]))
    for ak, ck in order:
        r = best_for(slot, pts, ak, ck, alpha, dT)
        if r:
            return r
    return None


def frames(chosen, span=0.75):
    """минимальное число геометрических типоразмеров газогенератора: типоразмер с расходом Gf обслуживает
    установки с расходом от span*Gf до Gf (дросселирование температурой газа)"""
    Gs = sorted(c["G"] for c in chosen if c)
    out, i = [], len(Gs) - 1
    while i >= 0:
        Gf = Gs[i]
        members = [g for g in Gs if span * Gf <= g <= Gf]
        out.append(dict(G_frame=round(Gf, 1), n=len(members), G_min=round(min(members), 1)))
        i -= len(members)
        while i >= 0 and Gs[i] >= span * Gf:
            i -= 1
    return out[::-1]


if __name__ == "__main__":
    paths = sys.argv[1:] or sorted(glob.glob("fleet/*.json"))
    S = slots(paths)
    pts = grid()
    res = []
    for s in S:
        row = dict(s)
        for k, sc in SCEN.items():
            row[k] = None if s["recup"] else choose(s, pts, sc["alpha"], sc["dT"])
        row["без_ограничения_выхлопа"] = None if s["recup"] else choose(s, pts, 0.10, None)
        res.append(row)
    fam = {k: frames([r[k] for r in res]) for k in list(SCEN) + ["без_ограничения_выхлопа"]}
    fam_deep = {k: frames([r[k] for r in res], span=0.6) for k in SCEN}
    meta = {"method": "0D-цикл (gtu_cycle.cycle, Cantera GRI-Mech 3.0, метан, ISO) + одномерный размер колеса (gtu_explore.comp_stage); "
                      "отбор схем по минимуму движущихся частей и охлаждаемых деталей",
            "software": "cantera " + __import__("cantera").__version__ + ", python3",
            "date": __import__("datetime").date.today().isoformat(), "inputs": [os.path.relpath(p) for p in paths]}
    extra = {}
    if ETA_GEN_PASSPORT:
        pr = eta_gen_pairs(paths)
        ok = [v["eta"] for v in pr.values() if v["ok"]]
        extra["eta_gen_passport"] = dict(
            decision="решение владельца 04.12.2026 (линейка по нужной работе, п. f): КПД генератора с редуктором по паспортам",
            rule="пара GS/PG и MD одной модели при одних условиях ISO (схема валов, расход и температура выхлопа, расход топлива "
                 f"в пределах {PAIR_TOL}) - КПД = P_GS / P_MD; вторая проверка - HR_MD / HR_GS; иначе допущение ETA_GEN",
            assumption=round(ETA_GEN, 5), pairs=sorted(pr.values(), key=lambda v: (not v["ok"], "eta" not in v, v["model"])),
            spread=[min(ok), max(ok)] if ok else None)
    json.dump(dict(**meta, arch=ARCH, cool=COOL, scenarios=SCEN, d2_max=D2_MAX, slots=res, frames=fam, frames_span06=fam_deep, **extra),
              open("gtu_family_results.json", "w"), ensure_ascii=False, indent=1, default=float)
    for r in res:
        line = f"{r['model'][:22]:22s} {r['variant'][:3]} P={r['P_kW']:>6.0f} G={r['G_air']:>5.1f} w0={r['w0']:>5.0f} n={r['rpm0']} |"
        for k in list(SCEN) + ["без_ограничения_выхлопа"]:
            c = r[k]
            line += (f" {k[:4]}: {c['arch']}/{c['cool']} T{c['T41']} π{c['PR']} η{c['eta']} G{c['dG']:+.0f}% ΔT{c['dEGT']:+d} D{c['D2']} |" if c else f" {k[:4]}: —  |")
        print(line)
    print(json.dumps(fam, ensure_ascii=False))
