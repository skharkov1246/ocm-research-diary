"""Единый вызов evaluate(concept): КПД, мощность, расход и температура выхлопа против допуска пакета, детали, готовность,
размеры для модели массы - по шести блокам «топливо -> вал».

Порядок (уровень облика; всё - оценка, модели не правятся - только вызываются):
  1. совместимость по описанию (compat.check_static);
  2. воронка: концепция воронки (concept.to_funnel) -> funnel_l0.solve (быстрый цикл + геометрия + поправки КПД по геометрии)
     -> КПД ступеней компрессора и турбин, число ступеней «auto»; у быстроходного вала - частота по φ первой ступени и повтор;
  3. цепочка блоков (chain.run) с этими КПД: промохлаждение, рекуператор, подогрев, рост давления, подогрев топлива, IBC;
     химическая рекуперация - приращение из перебора циклов (fuel.reform_delta);
  4. геометрия при расходе цепочки (funnel_space.derive с расходом и температурами цепочки), правила воронки (check),
     детали / обслуживание / Plug&Play / изготовимость (funnel_space.model_inputs + модели воронки), добавочные узлы
     теплообмена (cycles.parts), размеры сердцевин (cycles.size_hx), готовность (наименьший TRL);
  5. допуск пакета: воздух и выхлоп до +20 %, выхлоп до +100 °C (решение владельца 14.11.2026).
eta.source = «задано» - КПД узлов из концепции (калибровка, сверка с перебором циклов и gtu_cycle), геометрия - та же.
"""
import copy
import math
import time

from . import _track as T
from . import chain, combustor, compat, compressor, fuel, hx, rotor, shaft, turbine
from . import concept as _concept
from .concept import label, normalize, stage_types, to_funnel

RULE_GROUP_SECONDARY = ("выбросы",)      # не отсеивают: ни одна схема уровня 0 камеры не выполняет цели выбросов


# =========================================================================== воронка: КПД, число ступеней, геометрия
def _nominal_etas(fc):
    FS = T.FS()
    E = FS._E()
    typ = FS.stage_types(fc)
    pis = FS.stages_pi(fc)
    mats = FS._stage_mats(fc)
    mus = FS.stage_mus(fc)
    comp = [FS.eta_comp(t, p, m, k, fc["inlet"], mu) for k, (t, p, m, mu) in enumerate(zip(typ, pis, mats, mus))]
    if fc["turb"] == "О":
        gg = E.eta_axial(fc["lt"])
    else:
        gg = 0.86 * max(0.05, 1 - ((fc["lt"] - 0.70) / 0.70) ** 2)
    return dict(comp=comp, gg=gg, pt=FS.ETA_NOM["pt"])


def funnel_pass(C, tgt, pgain=0.0):
    """концепция воронки с числом ступеней «auto», её решение и КПД узлов. Возврат: fc, sol, etas, nt, npt, note"""
    FS, L0 = T.FS(), T.L0()
    t = C["turbine"]
    nt0 = int(t["nt"]) if t["nt"] != "auto" else (3 if t["type"] == "О" else 1)
    npt0 = int(t["npt"]) if t["npt"] != "auto" else 2
    fc = to_funnel(C, tgt, nt=nt0, npt=npt0, pgain=pgain)
    nt, npt = nt0, npt0
    if t["nt"] == "auto" or (C["rotors"] == 2 and t["npt"] == "auto"):
        p = FS.quick_perf(fc, tgt)
        if p["ok"]:
            tt = p["r"]["t"]
            Umax = FS.turb_umax(fc)[0]
            nt = turbine.nt_auto(C, tt["w"], Umax, dhs_fn=lambda k: FS._stage_dhs(tt, k))
            if p["r"]["pt"]:
                npt = turbine.npt_auto(C, p["r"]["pt"]["w"], fc["kUpt"] * FS.U_PT_MAX)
            fc = to_funnel(C, tgt, nt=nt, npt=npt, pgain=pgain)
            if _concept.M2_AUTO and FS.V2_RULES["m2"]:
                nt, npt, fc = _m2_auto(C, tgt, fc, nt, npt, pgain)
    sol = L0.solve(fc, tgt)
    note = "воронка: funnel_l0.solve (быстрый цикл quick_perf, геометрия derive, поправки КПД corrections)"
    if sol["g"] is not None and sol["perf"]["ok"]:
        perf = sol["perf"]
        etas = dict(comp=[s["eta"] for s in perf["comp"]], gg=perf["eta_gg"], pt=perf["eta_pt"] or FS.ETA_NOM["pt"])
    else:
        etas = _nominal_etas(fc)
        note = f"воронка не построила решение ({sol.get('fail')}); КПД - номинальные формулы воронки (eta_comp, eta_axial / U/C0)"
    return fc, sol, etas, nt, npt, note


def _m2_auto(C, tgt, fc, nt, npt, pgain):
    """v2 (п. 3): число ступеней «auto» осевой турбины газогенератора и силовой турбины растёт (до 3), пока наибольшее число
    Маха за сопловым аппаратом выше funnel_space.M2_MAX (ступени - funnel_space.turb_stages по быстрому циклу)"""
    FS = T.FS()
    t = C["turbine"]
    for _ in range(4):
        p = FS.quick_perf(fc, tgt)
        if not p["ok"]:
            break
        ts = FS.turb_stages(fc, p)
        up = False
        m2g, m2p = FS.m2_max(ts["gg"]), FS.m2_max(ts["pt"])
        if t["nt"] == "auto" and t["type"] == "О" and nt < 3 and m2g is not None and m2g > FS.M2_MAX:
            nt, up = nt + 1, True
        if C["rotors"] == 2 and t["npt"] == "auto" and npt < 3 and m2p is not None and m2p > FS.M2_MAX:
            npt, up = npt + 1, True
        if not up:
            break
        fc = to_funnel(C, tgt, nt=nt, npt=npt, pgain=pgain)
    return nt, npt, fc


HS_GRID = 10                # точек сетки частоты быстроходного вала в окне shaft.HS_RATIO (лог-равномерно)


def pick_highspeed(C, tgt0, sol0):
    """частота быстроходного вала: кандидаты - φ-оптимум первой центробежной ступени (shaft.n_highspeed) и сетка HS_GRID в окне
    отношения частот; выбор - наименьшее суммарное нарушение правил воронки (funnel_space.check, violation), при равенстве -
    наибольший КПД быстрого цикла. Возврат: n, таблица кандидатов"""
    FS = T.FS()
    lo, hi = shaft.HS_RATIO
    cands = [tgt0["n_pkg"] * lo * (hi / lo) ** (k / (HS_GRID - 1)) for k in range(HS_GRID)]
    if sol0["g"] is not None:
        typ = stage_types(C)
        k0 = next(k for k, x in enumerate(typ) if x != "О")
        cands.append(shaft.n_highspeed(tgt0["n_pkg"], sol0["g"]["stages"][k0]["phi"], typ[k0])[0])
    rows = []
    for n in sorted(set(round(x / 10.0) * 10.0 for x in cands)):
        tgt = T.package_target(C["kv"], n_out=n)
        fc, sol, etas, nt, npt, _ = funnel_pass(C, tgt)
        if sol["g"] is None or not sol["perf"]["ok"]:
            rows.append(dict(n=n, violation=None, eta=None))
            continue
        bad = [r for r in FS.check(fc, tgt, sol["perf"], sol["g"]) if not r["ok"]]
        rows.append(dict(n=n, violation=FS.violation(bad), eta=round(sol["perf"]["eta_th"] * 100, 3), reject=[r["code"] for r in bad]))
    ok = [r for r in rows if r["violation"] is not None]
    if not ok:
        return tgt0["n_pkg"], rows
    best = min(ok, key=lambda r: (r["violation"], -r["eta"]))
    return best["n"], rows


def chain_spec(C, etas, PRb_obj, npt=None):
    """спецификация цепочки chain.run; v2.2 - продувка полостей дисков (rotor.V22['purge']: ключ purge, npt - ступеней СТ)"""
    xn, xr, xn2, xr2 = turbine.cool_fracs(C)
    cores = C["build"]["cores"]
    d = dict(stages=compressor.stage_list(C, etas["comp"]), ic_after=compressor.ic_after(C), ic=compressor.ic_params(),
                xl=0.015 + (0.01 if cores > 1 else 0.0), xn=xn, xr=xr, xn2=xn2, xr2=xr2,
                rec=hx.recup_params(C) if C["hx"]["recup"] else None, PRb=PRb_obj, t41=float(C["turbine"]["t41"]),
                shaft="single" if C["rotors"] == 1 else "free", eta_gg=etas["gg"] - combustor.eta_t_penalty(C), eta_pt=etas.get("pt"),
                dp_duct=0.025 if cores > 1 else 0.01, reheat=hx.reheat_params(C) if C["hx"]["reheat"] else None,
                fuel=fuel.chain_spec(C), ibc=hx.ibc_params() if C["hx"]["ibc"] else None)
    if rotor.V22["purge"]:
        d["purge"] = rotor.purge_spec(C, C["turbine"].get("nt_used"), npt)
    return d


def _etas_given(C, etas_f):
    e = C["eta"]
    n = len(stage_types(C))
    comp = e["comp"] if isinstance(e["comp"], (list, tuple)) else [float(e["comp"])] * n
    return dict(comp=list(comp), gg=float(e["gg"]), pt=float(e.get("pt") or e["gg"]))


def _patched_perf(perf, ch, C, G, EGT, eff, w):
    """быстрый цикл воронки с расходом, температурами и КПД цепочки - для геометрии, правил и моделей воронки"""
    p = dict(perf)
    r = copy.deepcopy(perf["r"])
    last = ch["sections"][-1]
    if C["rotors"] == 1:
        r["t"].update(T_out=last["T_out"], p_out=last["p_out"], m=last["m"])
    elif r.get("pt"):
        r["pt"].update(T_out=last["T_out"], p_out=last["p_out"], m=last["m"], T_in=last["T_in"], p_in=last["p_in"])
        r["pt"]["w"] = last["w"]          # v2: работа СТ - цепочки, согласованно с её T_in, p_in (ступени, M2, ресурс; прежде не читалась)
    p.update(r=r, G=G, EGT=EGT, eta_th=eff, w=w / 1e3, T2=ch["T2"] - 273.15,
             T5=(ch["T_rec_in"] if ch["T_rec_in"] else ch["T_turb_exit"]) - 273.15)
    return p


# =========================================================================== Plug&Play: поправки блоков к модели воронки
def _pp_set(items, key, state, value, note):
    it = items.get(key)
    if it is None:
        return
    if value < it["value"]:
        items[key] = dict(state=state, value=value, weight=it["weight"], note=note + ("; " + it["note"] if it.get("note") else ""))


# v2 (03.12.2026), план рычагов упрощения, model_fixes п. 16: «нет данных» - не частичное соответствие. Модель воронки
# (plugplay_model.STATE) засчитывает «нет данных» как 0,6 - как переходник; здесь такие интерфейсы показываются отдельно
# (no_data, их доля веса no_data_w), а в балл входят нижней границей PNP_NODATA_VALUE 0,2 (наименьшее не блокирующее состояние,
# «переделка»); верхняя граница балла (score_hi) - с 1,0 («сохраняется»). «Нет данных» также: опоры и рама одноядерного
# двигателя без вынесенного рекуператора (модель ставит «переходник», а точек опор пакета во флоте нет - fleet без полей
# опор) и выхлоп при пакетном диффузоре (ген exh: вход диффузора пакета неизвестен - «нужны размеры пакета»).
V2_PNP_NODATA = True
PNP_NODATA_VALUE = 0.2

# v2 (03.12.2026), рычаги упрощения (levers_plan.json ranked; README process, «v2: гены рычагов и фронт»): переключатели правил и
# поправок, все по умолчанию включены; сами гены (process_space conn / oil / support / mount / hotcase / fuelman / npt / foil /
# forge) по умолчанию - «как сейчас». Все выключены - числа до этого шага (при генах «как сейчас»).
V2G = dict(
    conn_rule=True,     # pnp-1: хомутовые быстроразъёмы - корпус D <= CLAMP_D_MAX без горизонтального разъёма (иначе отказ conn_clamp)
    oh_rule=True,       # bearings-3: консольная турбина ГГ - nt <= 2 или радиальная (иначе отказ oh_compact); флаг «нужна роторная динамика»
    pnp_ecu=True,       # pnp-3: свой регулятор в картридже - «САУ» 0,6 при магнитных подшипниках без свободной СТ
    pnp_start=True,     # pnp-2а: стартёр пакета на коробке приводов ГГ - «пуск» 0,6 при свободной СТ и E/E0 <= 1,5 (process_eval)
    mount_pnp=True,     # pnp-4: лапы - «опоры и рама» 1,0 только при точках опор пакета во флоте (tgt mounts; сейчас их нет)
    gg_governor=True,   # pnp-3: регулятор газогенератора свободной СТ на масле - 30 кг (process_eval) и 1 деталь
    trl_new=True,       # ревью 04.12.2026: записи TRL одноступенчатой СТ (5) и литого коллектора топлива (6)
)
# v2, ревью 04.12.2026 (решение владельца 03.12.2026 п. 3 «считать оба варианта»; levers_plan ranked structure-2): пакетный
# диффузор - до размеров его входа в отбор идёт НИЖНЯЯ граница: выходной напор последней турбины не восстанавливается (доля
# EXH_PKG_LOSS_F), масса диффузора снимается без доли K (mass_model V2_FIXES['exh_pkg_lower']); верхняя граница (то же
# противодавление, диффузор × K) - в полях записи kpd_per_t_pkg_hi / kpd_per_t_exh_alt_hi. Второй вариант той же машины -
# второй прогон цепочки (exh_alt_eff).
V2_EXH_LOWER = True
EXH_PKG_LOSS_F = 0.8         # доля динамического напора за последней турбиной, теряемая без своего диффузора (план structure-2:
#                              «нижняя граница (диффузора нет, доля потерь f ≈ 0.8)»; база зачитывает напор почти целиком,
#                              p_exh 1,02, q/P0 ≈ 0,10) - оценка
FOIL_ROTOR_EXP_KG = 65.0     # лепестковые: опыт до 65 кг (флаг «вне опыта» выше); жёсткий предел - mass_model A foil_rotor_max_kg 150
TRL_V2G = {
    "консоль_2": (7, "консольная турбина газогенератора, 2 ступени (levers_plan ranked[4]: TRL 7) - оценка"),
    "консоль_1": (8, "консольная турбина газогенератора, 1 ступень или радиальная (ranked[4]: радиальная - 8; осевая одноступенчатая "
                     "приравнена) - оценка"),
    "лепестковые": (4, "лепестковые газовые подшипники ротора газотурбинного двигателя (ranked[11]: TRL 4 по evid; прецедент "
                       "150 мм / 65 кг - гибридный лепестково-магнитный подшипник на стенде)"),
    # ревью 04.12.2026: варианты генов, у которых план даёт TRL ниже 9, а записи не было
    "СТ_1": (5, "одноступенчатая свободная силовая турбина (ranked rotor-2: TRL <= 5, пока не проверено в SU2: M2 и КПД ступени) - оценка"),
    "коллектор": (6, "литой коллектор топлива в корпусе камеры со сменными форсунками (ranked combustor-3: TRL 6-8 по описанию, не "
                     "проверено; взята нижняя граница) - оценка"),
}


def exh_eta_penalty(C, fc, sol):
    """снижение политропного КПД последней турбины без восстановления выходного напора (пакетный диффузор, нижняя граница):
    EXH_PKG_LOSS_F·(φ·U)²/2 / Δh_s - как funnel_space.leaving_loss (φ·U - осевая скорость за ротором; у радиальной турбины - та же
    оценка по φ концепции). Возврат (ключ турбины 'gg' | 'pt', Δη) или (None, 0)"""
    perf = (sol or {}).get("perf")
    if not perf or not perf.get("ok"):
        return None, 0.0
    if C["rotors"] == 2 and perf["r"].get("pt"):
        key, phi, U, w, eta = "pt", fc["phipt"], perf["Upt"], perf["r"]["pt"]["w"], perf["eta_pt"] or T.FS().ETA_NOM["pt"]
    else:
        key, phi, U, w, eta = "gg", fc["phit"], perf["Ut"], perf["r"]["t"]["w"], perf["eta_gg"]
    return key, EXH_PKG_LOSS_F * (phi * U) ** 2 / 2.0 / max(w / max(eta, 0.3), 1.0)


def _etas_exh(etas, pen, on):
    if not on or not pen[0]:
        return etas
    e = dict(etas)
    e[pen[0]] = e[pen[0]] - pen[1]
    return e


def v2g_inputs(C, tgt, bom, sv, pp, mk):
    """v2: поправки ведомости, модулей обслуживания и интерфейсов по генам рычагов (по умолчанию генов - без изменений)"""
    b = C["build"]
    foil = b.get("bear") == "лепестковые"
    bom = dict(bom, hot_mono=b.get("hotcase") == "моноблок", fuel_cast=b.get("fuelman") == "литой коллектор",
               oil_cast=b.get("oil") == "литые каналы",
               gg_governor=bool(V2G["gg_governor"] and C["rotors"] == 2 and b.get("bear") == "масло"))
    if b.get("fuelman") == "литой коллектор" or foil:
        mods = []
        for m in sv["modules"]:
            if foil and m["name"] == "контроллер магнитных подшипников":
                continue                                # лепестковым контроллер не нужен
            if b.get("fuelman") == "литой коллектор" and m["name"] == "камера":
                m = dict(m, pipes=1)                    # коллектор в корпусе камеры: один подвод газа вместо трубки на форсунку
            mods.append(m)
        sv = dict(sv, modules=mods, amb=bool(sv.get("amb")) and not foil)
    return bom, sv, pp, mk


def v2g_rules(C, g2, nt):
    """v2: правила совместимости генов рычагов (жёсткие) и флаги (мягкие: в warnings, выполнимость не меняют)"""
    PM = T.PM()
    b, t = C["build"], C["turbine"]
    out = []
    if V2G["conn_rule"] and b.get("conn") == "быстроразъём":
        D = float(g2["D_case"])
        split = b.get("case") == "разъём" or (b.get("case_make") != "печать" and D > PM.SPLIT_D)
        out.append(dict(code="conn_clamp", hard=True, ok=(D <= PM.CLAMP_D_MAX + 1e-9) and not split, val=round(D, 4), lim=PM.CLAMP_D_MAX,
                        group="сборка", text=f"хомутовые быстроразъёмы: корпус D <= {PM.CLAMP_D_MAX} м без горизонтального разъёма "
                                             f"(литой корпус больше {PM.SPLIT_D} м - с разъёмом)"))
    if b.get("support") == "консольная":
        if V2G["oh_rule"]:
            out.append(dict(code="oh_compact", hard=True, ok=(t["type"] == "Р" or int(nt) <= 2), val=int(nt), lim=2, group="сборка",
                            text="консольная турбина газогенератора: не больше 2 осевых ступеней или радиальная"))
        out.append(dict(code="rotor_dynamics", hard=False, ok=False, group="сборка",
                        text="нужна роторная динамика: консольный ротор (calculix-rotor, диаграмма Кэмпбелла) до принятия"))
    if C["rotors"] == 2 and t.get("npt") == 1:
        out.append(dict(code="pt1_su2", hard=False, ok=False, group="турбина",
                        text="одноступенчатая силовая турбина: нужен SU2 (число Маха за сопловым аппаратом и КПД ступени)"))
    return out


def v2g_trl(C, nt):
    """v2: записи TRL генов рычагов"""
    b, t = C["build"], C["turbine"]
    out = []
    if b.get("support") == "консольная":
        key = "консоль_1" if (t["type"] == "Р" or int(nt) <= 1) else "консоль_2"
        out.append((f"опоры: {key.replace('_', ', ступеней ')}", *TRL_V2G[key]))
    if b.get("bear") == "лепестковые":
        out.append(("подшипники: лепестковые", *TRL_V2G["лепестковые"]))
    if V2G["trl_new"] and C["rotors"] == 2 and t.get("npt") == 1:
        out.append(("силовая турбина: 1 ступень (ген npt)", *TRL_V2G["СТ_1"]))
    if V2G["trl_new"] and b.get("fuelman") == "литой коллектор":
        out.append(("камера: литой коллектор топлива", *TRL_V2G["коллектор"]))
    return out


def plugplay_blocks(C, tgt, ppr):
    PP = T.PP()
    items = copy.deepcopy(ppr["items"])
    items = shaft.plugplay_fix(C, tgt, items)
    no_data = list(ppr["no_data"])
    b = C["build"]
    if b.get("bear") == "лепестковые" and "масло" in items:
        items["масло"] = dict(items["масло"], state="сохраняется", value=1.0,
                              note="лепестковые газовые подшипники: двигателю масло не нужно")
    it = items.get("САУ")
    if (V2G["pnp_ecu"] and it and it["state"] == "переделка" and b.get("bear") == "магнит" and C["rotors"] == 1
            and b.get("cores", 1) == 1 and C["combustor"]["scheme"] not in ("RDC", "ВР") and C["rotors"] <= tgt["rotors0"]):
        items["САУ"] = dict(it, state="переходник", value=0.6,
                            note="свой регулятор в картридже (pnp-3): контроллер магнитных подшипников в безопасной зоне, питание от "
                                 "ИБП, сигналы готовности и отказа - на штатные входы пакета")
    it = items.get("опоры и рама")
    if V2G["mount_pnp"] and it and b.get("mount") == "лапы" and tgt.get("mounts") and it["state"] == "переходник":
        items["опоры и рама"] = dict(it, state="сохраняется", value=1.0, note="лапы на штатных точках опор пакета (pnp-4)")
    if V2_PNP_NODATA:
        it = items.get("опоры и рама")
        if it and it["state"] == "переходник" and not tgt.get("mounts"):
            items["опоры и рама"] = dict(it, state="нет данных", note="точки опор пакета неизвестны (во флоте нет полей опор); " +
                                         it.get("note", ""))
        it = items.get("выхлоп")
        if it and C["build"].get("exh") == "пакетный" and it["state"] != "невозможно":
            items["выхлоп"] = dict(it, state="нет данных", note="диффузор пакета остаётся: размеры его входа неизвестны "
                                                                "(нужны размеры пакета); " + it.get("note", ""))
        no_data = [k for k, v in items.items() if v["state"] == "нет данных"]
    prep = C["fuel"]["prep"]
    if prep == "подогрев":
        _pp_set(items, "топливо", "переходник", 0.6, "подогреватель топлива на выхлопе, горячий газ к форсункам")
    elif prep == "паровой риформинг":
        _pp_set(items, "топливо", "переделка", 0.2, "риформер, вода: водоподготовка, насос, бак - в пакете нет")
    elif prep == "сухой риформинг":
        _pp_set(items, "топливо", "переделка", 0.2, "риформер и компрессор рециркуляции выхлопа")
    if C["compressor"]["intercool"] != "нет" or C["hx"]["ibc"]:
        _pp_set(items, "опоры и рама", "переделка", 0.2, "вынесенные охладители с вентиляторами")
        _pp_set(items, "укрытие", "переделка", 0.2, "место и вентиляция под охладители")
    if C["hx"]["ibc"]:
        _pp_set(items, "выхлоп", "переходник", 0.6, "IBC в выхлопном тракте (разрежение за турбиной IBC)")
    if C["hx"]["reheat"]:
        _pp_set(items, "топливо", "переходник", 0.6, "второй коллектор к межтурбинной камере")
        _pp_set(items, "САУ", "переделка", 0.2, "вторая камера: розжиг, деление топлива, защита")
    blocked = [k for k, v in items.items() if v["state"] == "невозможно"]
    if V2_PNP_NODATA:
        val = lambda k, v, nd: nd if v["state"] == "нет данных" else v["value"]     # noqa: E731
        score = 0.0 if blocked else 10.0 * sum(PP.WEIGHTS[k] * val(k, v, PNP_NODATA_VALUE) for k, v in items.items())
        score_hi = 0.0 if blocked else 10.0 * sum(PP.WEIGHTS[k] * val(k, v, 1.0) for k, v in items.items())
    else:
        score = 0.0 if blocked else 10.0 * sum(PP.WEIGHTS[k] * v["value"] for k, v in items.items())
        score_hi = score
    return dict(score=round(score, 3), score_hi=round(score_hi, 3), blocked=blocked, no_data=no_data,
                no_data_w=round(sum(PP.WEIGHTS[k] for k in no_data), 3), items=items)


# =========================================================================== главный вызов
def evaluate(concept, detail=False):
    t_start = time.time()
    FS, L0, PM, SM, MK, CY = T.FS(), T.L0(), T.PM(), T.SM(), T.MK(), T.CY()
    C = normalize(concept)
    tgt0 = T.package_target(C["kv"])
    rules = compat.check_static(C, tgt0)
    tgt = tgt0
    fc, sol, etas_f, nt, npt, eta_note = funnel_pass(C, tgt)
    hs_scan = None
    if C["shaft"]["drive"] == "быстроходный":
        n_hs, hs_scan = pick_highspeed(C, tgt0, sol)
        tgt = T.package_target(C["kv"], n_out=C["shaft"].get("n_out") or n_hs)
        fc, sol, etas_f, nt, npt, eta_note = funnel_pass(C, tgt)
    given = C["eta"].get("source") == "задано"
    etas = _etas_given(C, etas_f) if given else etas_f
    if given:
        eta_note = "задано в концепции (калибровка / сверка); геометрия - воронка"
    PRb_obj = combustor.PRb(C, float(C["turbine"]["t41"]))
    C["turbine"]["nt_used"] = nt                                   # число охлаждаемых ступеней K2 - не больше ступеней (v2)
    pkg = C["build"].get("exh") == "пакетный"
    pen = exh_eta_penalty(C, fc, sol) if V2_EXH_LOWER else (None, 0.0)
    ch = chain.run(chain_spec(C, _etas_exh(etas, pen, pkg), PRb_obj, npt))
    if ch.get("ok") and callable(PRb_obj) and not given:          # рост давления: КПД воронки при том же p4/p3
        fc, sol, etas_f, nt, npt, eta_note = funnel_pass(C, tgt, pgain=ch["PRb"] - 1.0)
        etas = etas_f
        C["turbine"]["nt_used"] = nt
        pen = exh_eta_penalty(C, fc, sol) if V2_EXH_LOWER else (None, 0.0)
        ch = chain.run(chain_spec(C, _etas_exh(etas, pen, pkg), PRb_obj, npt))
    ch_alt = chain.run(chain_spec(C, _etas_exh(etas, pen, not pkg), PRb_obj, npt)) if (ch.get("ok") and pen[0]) else None
    delta = fuel.reform_delta(C)
    C["turbine"]["nt_used"], C["turbine"]["npt_used"] = nt, (npt if C["rotors"] == 2 else 0)
    out = dict(name=label(C), kv=C["kv"], package=dict(model=tgt0["model"], variant=tgt0["variant"], P_shaft_kW=tgt0["P_shaft_kW"],
                                                         P_kW=tgt0["P_kW"], G0=tgt0["G0"], W_exh0=tgt0["W_exh0"], EGT0=tgt0["EGT0"],
                                                         eta0_pct=tgt0["eta0"], n_pkg=tgt0["n_pkg_true"], pi0=tgt0["pi0"],
                                                         engine_kg0=tgt0["engine_kg0"]),
               eta_source=eta_note, nt=nt, npt=npt if C["rotors"] == 2 else 0)
    if not ch.get("ok"):
        rules.append(dict(code="chain", hard=True, ok=False, group="цикл", text=ch.get("why", "цепочка не замкнулась")))
        return _finish(out, C, rules, t_start, concept_n=C)
    if delta is not None and not delta.get("ok"):
        rules.append(dict(code="reform", hard=True, ok=False, group="цикл", text=delta.get("why")))
        return _finish(out, C, rules, t_start, concept_n=C)
    # ---------------------------------------------------------------- итог цикла (с приращением химической рекуперации)
    A = CY.A
    d_eff = delta["d_eff"] if delta else 0.0
    k_w = delta["k_w"] if delta else 1.0
    eff = ch["eff"] + d_eff
    w = ch["wnet"] * k_w
    EGT = ch["T_stack"] - 273.15 + (delta["d_EGT"] if delta else 0.0)
    m_exh = ch["m_exh"] + (delta["d_mexh"] if delta else 0.0)
    P = tgt0["P_shaft_kW"]
    G = P * 1e3 / w
    W_exh = G * m_exh
    gen = tgt0["variant"] == "генератор"
    k_el = A["eta_gen"] * A["eta_gb"] if gen else 1.0
    out.update(eff_shaft=round(eff * 100, 3), eff_el=round(eff * k_el * 100, 3), k_el=k_el, w_kJkg=round(w / 1e3, 3), G_air=round(G, 4),
               W_exh=round(W_exh, 4), EGT_C=round(EGT, 2), T41_C=C["turbine"]["t41"], PR=C["compressor"]["pi"],
               T3_C=round(ch["T3"] - 273.15, 2), T_rec_in_C=round(ch["T_rec_in"] - 273.15, 2) if ch["T_rec_in"] else None,
               T_turb_exit_C=round(ch["T_turb_exit"] - 273.15, 2), fuel_kg_s=round(G * ch["fuel"], 5),
               P_shaft_kW=P, P_el_kW=round(P * k_el, 1), water_t_h=round(G * delta["water_t_h_per_kgs"], 3) if delta else 0.0)
    # второй вариант границы поставки по выхлопу (решение владельца 03.12.2026 п. 3): КПД той же машины с другим диффузором
    e_alt = (ch_alt["eff"] + d_eff) if (ch_alt and ch_alt.get("ok")) else eff
    out["exh_alt_eff"] = dict(variant="свой" if pkg else "пакетный", eff_el=round(e_alt * k_el * 100, 3),
                              d_eta_last=round(pen[1], 5) if pen[0] else 0.0, turbine=pen[0], loss_f=EXH_PKG_LOSS_F if V2_EXH_LOWER else 0.0,
                              basis="пакетный - нижняя граница: выходной напор последней турбины не восстанавливается (доля потерь "
                                    f"{EXH_PKG_LOSS_F}, оценка; levers_plan structure-2)" if V2_EXH_LOWER else
                                    "пакетный - при том же противодавлении (верхняя граница)")
    if ch.get("purge"):                   # v2.2: продувка полостей дисков - доли, отбор, потеря КПД против той же цепочки без неё
        sp0 = chain_spec(C, _etas_exh(etas, pen, pkg), PRb_obj, npt)
        sp0.pop("purge", None)
        out["purge"] = rotor.purge_record(ch, chain.run(sp0), k_el)
        rules += rotor.purge_rules(C, ch)
    # ---------------------------------------------------------------- допуск пакета (стык)
    soft = T.PP().SOFT
    G_cap = tgt0["G0"] * (1 + soft["alpha"])
    W_cap = tgt0["W_exh0"] * (1 + soft["alpha"]) if tgt0["W_exh0"] else None
    EGT_cap = tgt0["EGT0"] + soft["dT"]
    out["interface"] = dict(G_air=round(G, 3), G_cap=round(G_cap, 3), dG_pct=round((G / tgt0["G0"] - 1) * 100, 2),
                            W_exh=round(W_exh, 3), W_exh_cap=round(W_cap, 3) if W_cap else None,
                            dWexh_pct=round((W_exh / tgt0["W_exh0"] - 1) * 100, 2) if tgt0["W_exh0"] else None,
                            EGT_C=round(EGT, 1), EGT_cap_C=EGT_cap, dEGT=round(EGT - tgt0["EGT0"], 1), n_out_rpm=tgt0["n_pkg_true"],
                            P_at_G_cap_kW=round(w * G_cap / 1e3, 1), P_margin_at_G_cap_pct=round((w * G_cap / 1e3 / P - 1) * 100, 2),
                            rule="мягкий допуск: воздух и выхлоп до +20 %, выхлоп до +100 °C (решение владельца 14.11.2026)")
    rules.append(dict(code="pkg_Wexh", hard=True, ok=(W_cap is None) or W_exh <= W_cap + 1e-9, val=round(W_exh, 4),
                      lim=round(W_cap, 4) if W_cap else None, group="пакет",
                      text="мягкий допуск: расход выхлопа до +20 % паспорта (fleet, генераторное исполнение)"))
    if C["hx"]["recup"]:
        trm = hx.T_rec_max(C)
        rules.append(dict(code="recup_T", hard=True, ok=ch["T_rec_in"] - 273.15 <= trm + 1e-6, val=round(ch["T_rec_in"] - 273.15, 2),
                          lim=trm, group="теплообмен", text="газ на входе в рекуператор (LIM T_rec_max или задано)"))
    rules += combustor.rules(C, ch)
    # ---------------------------------------------------------------- геометрия и правила воронки при расходе цепочки
    g2, perf2 = None, None
    if sol["perf"] is not None and sol["perf"].get("ok") and sol["g"] is not None:
        perf2 = _patched_perf(sol["perf"], ch, C, G, EGT, eff, w)
        try:
            g2 = FS.derive(fc, tgt, perf2)
        except (ValueError, ZeroDivisionError, OverflowError) as e:
            rules.append(dict(code="geometry", hard=True, ok=False, group="воронка", text=f"геометрия не строится: {e}"))
    else:
        rules.append(dict(code="funnel_solve", hard=True, ok=False, group="воронка",
                          text=f"воронка не построила точку: {sol.get('fail')}"))
    sz = hx.sizes(C, ch, G)
    if g2 is not None and C["hx"]["recup"]:
        g2["rec"] = hx.funnel_rec(C, sz, g2.get("rec"))
    if g2 is not None and turbine.V2_STAGES_CHAIN:                # v2, ревью: ступени турбин по сечениям цепочки (M2, AN², ресурс)
        try:
            perf2["turb_stages"] = turbine.chain_stages(C, fc, perf2, g2, ch, G)
        except (ValueError, ZeroDivisionError, OverflowError) as e:
            rules.append(dict(code="turb_stages", hard=True, ok=False, group="воронка", text=f"ступени турбины не строятся: {e}"))
            g2 = None
    if g2 is not None:
        for r in FS.check(fc, tgt, perf2, g2, soft=True):
            if r["code"] in ("recup_T", "T41_class"):          # свои: предел газа задаётся концепцией; T41 - в turbine.static_rules
                continue
            rules.append(dict(r, hard=not r.get("soft"), group="воронка"))      # v2.1: мягкие (creep_check) - предупреждения
        rules += shaft.rules(C, tgt0, g2["n"])
        lf = turbine.life_hot(C, fc, perf2, g2, ch, G)             # v2: ресурс горячей части по ступеням (LIFE_MIN)
        out["life_hot"] = lf
        rules += turbine.life_rules(C, lf)
        rules += v2g_rules(C, g2, nt)
        rules += rotor.pt_rules(C, npt)                             # v2.2: стяжка СТ через отверстия дисков - мягкий флаг
    # ---------------------------------------------------------------- теплообменники, IBC, добавочные узлы
    ibc_w = hx.ibc_wheel(C, ch, G, g2["n"] if g2 else tgt0["n_pkg"]) if C["hx"]["ibc"] else None
    hard_fail = [r for r in rules if r.get("hard") and not r["ok"] and r.get("group") not in RULE_GROUP_SECONDARY]
    aux = hx.aux_parts(C, sz, ibc_w, limits_all=not any(r["code"] in ("soft_G", "soft_EGT", "pkg_Wexh") for r in hard_fail))
    # ---------------------------------------------------------------- детали, обслуживание, Plug&Play, изготовимость, TRL
    if g2 is not None:
        bom, sv, pp, mk = FS.model_inputs(fc, tgt, perf2, g2)
        bom, sv, pp, mk = v2g_inputs(C, tgt0, bom, sv, pp, mk)
        rj = rotor.joint(C, fc, g2, nt)                             # v2.2: стык сборного ротора (ген rjoint)
        if rj:
            bom = dict(bom, rotor_joint=rj["bom"])
            sv = rotor.service_fix(sv, rj)
            rules += rj["rules"]
            out["rotor_joint"] = {k: v for k, v in rj.items() if k not in ("bom", "rules", "trl")}
        if C["hx"]["recup"] and C["hx"]["recup_make"] == "фольга":
            mk = dict(mk, techs=[x for x in mk["techs"] if x != "печать_рекуператор"])
        pr, sr, ppr, mr = PM.count(bom), SM.score(sv), T.PP().score(pp), MK.score(mk)
        ppb = plugplay_blocks(C, tgt0, ppr)
        n_eff_tot = pr["n_eff"] + aux["added"]
        trl_items = [(x, MK.trl_rec(x)["trl"], MK.trl_rec(x)["basis"]) for x in mk["techs"]]      # v2.1: правки TRL каталога
        trl_items += compressor.trl_items(C) + hx.trl_items(C) + shaft.trl_items(C) + v2g_trl(C, nt) + turbine.trl_items(C)
        if rj:
            trl_items += rj["trl"]
        tf, tfb = fuel.trl(C["fuel"]["prep"])
        if C["fuel"]["prep"] != "нет":
            trl_items.append((f"топливо: {C['fuel']['prep']}", tf, tfb))
        tc, tcb = combustor.trl(C)
        if tc is not None:
            trl_items.append((f"камера: {C['combustor']['scheme']}", tc, tcb))
        trl_min = min(t for _, t, _ in trl_items)
        out["parts"] = dict(engine=dict(parts=pr["parts"], assemblies=pr["assemblies"], moving=pr["moving"], cooled=pr["cooled"],
                                        fasteners=pr["fasteners"], unique=pr["unique"], n_eff=round(float(pr["n_eff"]), 2)),
                            aux=aux, n_eff_total=round(float(n_eff_tot), 2),
                            s_parts_engine=pr["score"], s_parts_total=round(PM.score_from_neff(n_eff_tot), 3),
                            source="funnel/parts_model.count (двигатель) + organic/cycles.parts (добавочные узлы, по 1 эфф. детали)")
        out["service"] = dict(score=sr["score"], heaviest=sr["heaviest"], steps=sr["steps"], tools=sr["tools"], wrongable=sr["wrongable"])
        out["plugplay"] = dict(score=ppb["score"], score_hi=ppb["score_hi"], no_data_w=ppb["no_data_w"], blocked=ppb["blocked"],
                               no_data=ppb["no_data"],
                               states={k: v["state"] for k, v in ppb["items"].items()}, pnp_cycles=aux["pnp"],
                               score_funnel_model=ppr["score"], water=bool(aux["water"]))
        out["make"] = dict(score=mr["score"], weeks=mr["weeks"], techs=mk["techs"])
        out["trl"] = dict(min=trl_min, k_trl=round(L0.trl_factor(trl_min), 4),
                          items=[dict(tech=x, trl=t, basis=b) for x, t, b in sorted(trl_items, key=lambda z: z[1])],
                          rule="готовность - наименьший TRL; множитель (0,5 + 0,5·TRL/9) - решение владельца 15.11.2026")
        env = L0.envelope(fc, tgt, g2)
        s_eta = L0.s_eta_of(eff * k_el * 100, tgt0["eta0"])
        s_size = L0.s_size_of(env["V"], env["V_bay"])
        s_em, _ = L0.effmake(s_eta, s_size, mr["score"])
        s = dict(parts=round(PM.score_from_neff(n_eff_tot), 3), plugplay=ppb["score"], service=sr["score"], effmake=round(s_em, 3))
        out["funnel_score"] = dict(score=round(L0.final_score(s, trl_min), 4), weighted=round(L0.weighted(s), 4), parts=s,
                                   note="оценка воронки (веса владельца 0,35 / 0,25 / 0,20 / 0,20 × множитель TRL) - для сравнения "
                                        "с воронкой; КПД на тонну - модель массы (отдельно)")
        out["sizing"] = sizing(C, fc, tgt, g2, env, sz)
    # ---------------------------------------------------------------- блоки
    out["blocks"] = dict(
        fuel=fuel.report(C, ch, delta),
        compressor=compressor.report(C, ch, g2, perf2),
        combustor=combustor.report(C, ch, PRb_obj),
        turbine=turbine.report(C, ch, g2, etas, nt, npt if C["rotors"] == 2 else 0),
        hx=hx.report(C, ch, sz, ibc_w),
        shaft=shaft.report(C, tgt, g2, ch, G, P),
    )
    if hs_scan is not None:
        out["blocks"]["shaft"]["n_scan"] = hs_scan
    if detail:
        out["chain"] = _jsonable(ch)
        out["funnel_concept"] = {k: v for k, v in fc.items()}
    return _finish(out, C, rules, t_start, concept_n=C)


def _finish(out, C, rules, t_start, concept_n):
    FS = T.FS()
    bad = [r for r in rules if r.get("hard") and not r["ok"] and r.get("group") not in RULE_GROUP_SECONDARY]
    soft_bad = [r for r in rules if not r["ok"] and (not r.get("hard") or r.get("group") in RULE_GROUP_SECONDARY)]
    out["feasible"] = not bad
    out["reject"] = [r["code"] for r in bad]
    out["warnings"] = [r["code"] for r in soft_bad]
    out["violation"] = FS.violation([dict(r) for r in bad])
    out["emissions_ok"] = all(r["ok"] for r in rules if r.get("group") == "выбросы")
    out["rules"] = [{k: v for k, v in r.items()} for r in rules]
    out["concept"] = concept_n
    out["runtime_s"] = round(time.time() - t_start, 4)
    out["status"] = "оценка уровня облика: КПД узлов, пределы, потери, детали и TRL - принятые величины трека и оценки"
    return _jsonable(out)


def sizing(C, fc, tgt, g, env, sz):
    """размеры для модели массы: двигатель (воронка derive / envelope), сердцевины теплообменников (cycles.size_hx), материалы.
    Массы модулей - формулы воронки (оболочки и колёса по подобию gtu_explore.finalize) - не калиброваны по массам машин."""
    MK = T.MK()
    st = g["stages"]
    rho = lambda m: MK.rho(m)
    tech = hx.TECH[C["hx"]["recup_make"]] if C["hx"]["recup"] else "lpbf"
    hx_sel = {k: v.get(tech) for k, v in sz.items()}
    return dict(
        engine=dict(n_rpm=round(g["n"]), cores=fc["cores"], Dc=round(g["Dc"], 4), D_case=round(g["D_case"], 4),
                    L_case=round(g["L_case"], 4), L_rotor=round(g["L_rot"], 4), D_hot=round(g["D_hot"], 4), L_hot=round(g["L_hot"], 4),
                    D_comb=round(g["D_comb"], 4), L_comb=round(g["L_comb"], 4), n_inj=g["n_inj"], D_env=round(g["D_env"], 4),
                    compressor=[dict(type=s["type"], D2=round(s["D"], 4), b2=round(s["b2"], 5) if "b2" in s else None, U2=round(s["U"], 1),
                                     mat=s["mat"], rho=rho(s["mat"])) for s in st],
                    turbine=dict(type=fc["turb"], nt=fc["nt"], D=round(g["tg"]["D"], 4), Dtip=round(g["tg"]["Dtip"], 4),
                                 h_last=round(g["tg"]["h"], 4) if g["tg"].get("h") else None, mat=fc["mat_tw"], rho=rho(fc["mat_tw"])),
                    power_turbine=(dict(npt=fc["npt"], D=round(g["pt"]["D"], 4), Dtip=round(g["pt"]["Dtip"], 4), h_last=round(g["pt"]["h"], 4))
                                   if g["pt"] else None),
                    hot=dict(make=fc["m_hot"], mat=fc["mat_hot"], rho=rho(fc["mat_hot"])), case=dict(make=fc["m_case"], arch=fc.get("case_arch")),
                    envelope=dict(L=round(env["L"], 3), W=round(env["W"], 3), H=round(env["H"], 3), V=round(env["V"], 3))),
        hx=hx_sel, hx_tech=tech,
        module_mass_funnel_kg={k: round(v, 1) for k, v in g["mass"].items()},
        mass_funnel_estimate_kg=round(env["mass"]),
        hx_core_mass_kg=round(sum((v or {}).get("mass_kg", 0.0) for v in hx_sel.values()), 1),
        note="массы - формулы воронки (funnel_space.derive, funnel_l0.envelope MASS_K 1,25) и сердцевины cycles.size_hx: не "
             "калиброваны по массам машин - вход модели массы, не итог")


def _jsonable(x):
    if isinstance(x, dict):
        return {k: _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, float):
        return round(x, 6) if math.isfinite(x) else None
    if hasattr(x, "item"):
        return _jsonable(x.item())
    return x
