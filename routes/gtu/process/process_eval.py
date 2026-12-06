#!/usr/bin/env python3
"""Оценка сквозной концепции «топливо -> вал»: блоки (process/blocks) + модель массы (process/mass) -> КПД, масса, кВт/кг,
«КПД на тонну», детали, Plug&Play, готовность, допустимость с причинами.

Критерий владельца 15.11.2026 «КПД на тонну»: для типоразмера с фиксированной мощностью на валу (стык пакета) - КПД
на клеммах (у генераторных пакетов; у приводных - на валу) и масса агрегата-заменителя: двигатель + камера +
теплообменники + корпус и рама модуля; генератор, редуктор, вход и выхлоп пакета не входят. «КПД на тонну» = КПД % /
масса т. КПД - цепочка блоков (сверка с frame3 -0,50 п. п. при калибровке трека ±2 п. п., blocks_results.json);
масса - модель, калиброванная по 8 реальным двигателям (промышленная практика Solar: K 2,91, LOO 20,3 % - v2 03.12.2026, трубы
масла и уплотнения без K; до v2 - K 2,79, LOO 22,8 %; mass_calibration.json). Ничего не подгоняется под концепцию: обе модели
только вызываются.

v2 (03.12.2026, levers_plan.json model_fixes п. 1, 2, 7, 11, 13, 17 и ген exh - README процесса, раздел «v2 (03.12.2026)»):
корпус и жаровая труба камеры (и межтурбинной) - из набора способа концепции; трубы масла по размеру опор и уплотнения - без K;
картридж - фланцы стыков крепления газогенератора; силос не удлиняет двигатель; масса без рамы - отдельно (сравнение с
паспортом двигателя, Taurus 60 3290 кг); геометрия ступеней компрессора и турбин модели массы - из блоков (одна окружная скорость);
ген exh «свой / пакетный диффузор» - пакетный снимает диффузор и укорачивает раму, помечается «нужны размеры пакета», у каждой
допустимой концепции считается и второй вариант (exh_alt).

Порядок:
  1. decode генома (process_space) -> концепция блоков;
  2. быстрый отказ по статическим правилам совместимости (blocks.compat.check_static) - без расчёта цикла;
  3. blocks.evaluate: КПД, расход и выхлоп против допуска пакета, детали, Plug&Play, TRL, размеры, правила;
  4. только у допустимых по блокам и без «невозможно» в Plug&Play: паспорт для модели массы (расход, ступени и их π,
     частоты валов, выхлоп турбины, камера, подшипники, способ изготовления корпусов) -> mass_model.size_from_passport;
     к блокам массы двигателя добавляется то, чего паспортный путь не видит (всё - оценка, помечено в строках):
       межтурбинная камера подогрева (блок камеры при давлении и температуре газа перед ней), колёса IBC и улитки,
       сердцевины теплообменников (поверхность cycles.size_hx из блоков; риформер и парогенератор - cycles.hx_list,
       пересчёт по расходу), катализатор риформера (объёмная скорость, оценка), вентиляторы охладителей и рециркуляции
       (кг/кВт двигателя, оценка), газоходы вынесенных теплообменников (лист, оценка), плотность сплавов концепции
       вместо сплавов практики (колёса турбины, сопловые аппараты, осевые ступени компрессора);
     -> mass_model.evaluate (ротор + K·неподвижная часть + теплообменники + подшипники + рама), полоса - LOO и k_колл.
Выход (record): feasible, reject (коды) и reasons (тексты), КПД на клеммах и на валу, масса (полоса), кВт/кг, КПД на тонну,
то же с множителем готовности (0,5 + 0,5·TRL/9, решение владельца 15.11.2026), детали (эффективные), Plug&Play, TRL,
допуск пакета, частота вала, габариты, ниша.

  python3 process_eval.py --selfcheck       # опорные концепции: frame3 по четырём способам, рекуператор, ... (stdout JSON)
"""
import argparse
import copy
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "mass")):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import process_space as PS  # noqa: E402
import heat_recovery as HR  # noqa: E402
import blocks  # noqa: E402
from blocks import _track as T  # noqa: E402
from blocks import compat  # noqa: E402
from blocks.concept import normalize  # noqa: E402
import mass_model as MM  # noqa: E402

PRACTICE = "industrial"     # K промышленной практики (Solar): двигатели KV - литые/печатные промышленные; авиационная - нижняя граница
# «гибрид» для модели массы: холодная часть - точное литьё КНР (как cast_invest), горячая часть, камера и диффузор - печать LPBF
# (как lpbf); регистрируется в словаре модели массы при импорте (файл mass_model.py не меняется)
HYBRID_SET = dict(cold=("Al", "cast_invest"), inlet=("Al", "cast_invest"), warm=("steel", "cast_invest"),
                  comb_case=("IN718", "lpbf"), hot_case=("IN718", "lpbf"), diffuser=("IN625", "lpbf"), liner=("HastX", "lpbf"))
MM.PROCESS_SETS.setdefault("hybrid", HYBRID_SET)
# v2 (kv6_path шаг 3): «ковка + литьё КНР» - корпуса, камера и горячая часть точного литья КНР (как cast_invest); колёса компрессора
# кованые - на массу ротора способ не влияет (ротор - по размерам и плотности сплава)
MM.PROCESS_SETS.setdefault("forged_invest", dict(MM.PROCESS_SETS["cast_invest"]))

# v2 (03.12.2026), гены рычагов упрощения -> паспорт модели массы (process_space build -> mass_model spec)
SUPPORT_SPEC = {"межопорная": "between", "консольная": "overhung"}
OIL_SPEC = {"трубы": "pipes", "литые каналы": "cast"}
HOTCASE_SPEC = {"раздельно": "separate", "моноблок": "mono"}
GG_GOVERNOR_KG = 30.0       # pnp-3: регулятор газогенератора свободной СТ на масле, как контроллер магнитных (mass_model A amb_ctrl_kg)
# pnp-2а: исходные двигатели пакетов для E/E0 (энергия раскрутки газогенератора J·n² против исходного ротора; паспорта fleet:
# gtu_fleet_taurus60.json, gtu_fleet_saturn20.json - исполнение GS, одновальное; число форсунок на ротор не влияет). Без записи
# (KV-6 Titan 130 и др.) - «нет данных»
PNP_E0_SPEC = {
    "KV-3": dict(id="t60gs", practice="industrial", P_kW=5670, P_is_electric=True, eta_pct=31.5, m_air_kg_s=21.5, PR=12.2, T_exh_C=510,
                 comp=[dict(type="A", n=12)], turb_gg=dict(type="A", n=3), turb_pt=None, rpm_gg=14950, rpm_pt=None,
                 combustor=dict(kind="annular", n_inj=12)),
    "KV-1": dict(id="s20gs", practice="industrial", P_kW=1210, P_is_electric=True, eta_pct=24.3, m_air_kg_s=5.8, PR=6.7, T_exh_C=505,
                 comp=[dict(type="A", n=8)], turb_gg=dict(type="A", n=3), turb_pt=None, rpm_gg=22300, rpm_pt=None,
                 combustor=dict(kind="annular", n_inj=10)),
}
START_E_ADAPT = 1.5         # pnp-2а: стартёр пакета на коробке приводов ГГ годен при E/E0 <= 1,5 (levers_plan ranked[2])
J_KCF = 0.5                 # J колеса = KCF·m·R² (0,5 - сплошной диск, верхняя оценка для колёс; разбор pnp-2)
_E0 = {}

# v2: геометрия ступеней модели массы из блоков (model_fixes п. 17); False - прежний размерный путь модели массы (для замеров)
V2_GEOM_FROM_BLOCKS = True
EXH_SPEC = {"свой": "own", "пакетный": "pkg"}     # ген exh process_space -> mass_model spec['exh']
EXH_FLAG = "нужны размеры пакета"                 # решение владельца 03.12.2026: вариант с пакетным диффузором - запрос заказчику

HX_MASS_TYPE = {"foil": "psr", "lpbf": "plate_print"}     # технология сердцевины блоков (cycles.HX_TECH) -> тип модели массы
A_EVAL = dict(
    kg_per_kW_fan=6.0, duct_v=30.0, duct_L=2.0, ghsv_h=5000.0, cat_rho=900.0, ibc_rt_k=1.0,
    basis=dict(
        fan="вентилятор с асинхронным двигателем: 6 кг на кВт мощности привода (двигатели IE3 4-полюсные 50-100 кВт - около 5-7 кг/кВт, "
            "по памяти; корпус вентилятора включён) - оценка",
        duct="газоходы вынесенного теплообменника: по два на сторону (подвод и отвод), длина 2 м, скорость 30 м/с, лист стали со "
             "стенкой по давлению (mass_model.block_shell, способ sheet); группа «теплообменники» (без K практики) - оценка",
        reheat="межтурбинная камера: блок камеры модели массы (кольцевая, D_mean - средний диаметр турбины газогенератора) при давлении "
               "газа перед ней и температуре воздуха за компрессором (как основная камера: корпус охлаждается воздухом; горячий газ на "
               "входе - быстрая последовательная камера, площадь отсчёта по правилу основной) - оценка",
        ibc="IBC: колесо компрессора k·ρ·D2³ (D2 - блок hx.ibc_wheel: на валу двигателя или своё при φ > 0,15), диффузор и корпус 1,45 D2, "
            "колесо радиальной турбины того же диаметра и улитка; свой вал - вал по модели массы - оценка",
        reformer="риформер и парогенератор (сухой - риформер): сердцевина cycles.hx_list (технология концепции) при той же π, T41 и "
                 "блоках, поверхность × (расход концепции / расход перебора циклов); катализатор - объёмная скорость 5000 1/ч по "
                 "влажному сырью (паровой: CH4 + пар S/C; сухой: CH4 × (1 + R)) при 900 кг/м³ - оценка по памяти; водоподготовка, "
                 "бак и насос - вне массы агрегата (в ведомости деталей - есть)",
        density="колёса турбины, сопловые аппараты и осевые ступени компрессора: масса блока практики × ρ сплава концепции / ρ сплава "
                "практики (форма та же; для керамики Si3N4 / CMC форма была бы другой) - оценка; плотности - funnel/make_model.MAT",
        pgc_wave="волновой ротор (ВР): барабан с каналами не моделирован - добавлена масса, равная массе блока камеры (не подыгрывать) - оценка",
    ),
)

_CAL = None


def calibration():
    global _CAL
    if _CAL is None:
        _CAL = MM.load_calibration()
    return _CAL


def _rho(mat):
    if mat == "Ni":
        mat = "IN718"
    return MM.rho_mat(mat)          # v2.1: одна точка правды (mass_model.rho_mat -> make_model.rho); выключено - RHO, затем MAT


# =========================================================================== паспорт для модели массы
def mass_spec(C, r):
    """паспорт концепции в форме mass_db (size_from_passport) по результату blocks.evaluate"""
    c, t, b = C["compressor"], C["turbine"], C["build"]
    comp_rep = r["blocks"]["compressor"]["stages"]
    sz = r["sizing"]["engine"]
    geo = V2_GEOM_FROM_BLOCKS
    groups = []
    ax = [s for s in comp_rep if s["type"] == "О"]
    if ax:
        ga = dict(type="A", n=len(ax), pi=[s["pi"] for s in ax])
        if geo and all(s.get("D2_m") and s.get("htr") for s in ax):
            ga["stages_geo"] = [dict(D_tip=s["D2_m"], htr=s["htr"]) for s in ax]     # v2 (п. 17): периферия и втулка блоков
        groups.append(ga)
    first_c = True
    for k, s in enumerate(comp_rep):
        if s["type"] == "О":
            continue
        sides = 2 if (c["inlet"] == "двух" and first_c and not ax) else 1
        gc = dict(type="C", sides=sides, pi=s["pi"], mat=("IN718" if c["mat"] == "Ni" else c["mat"]))
        if c["mat"] == "Al" and c.get("make") == "литьё" and MM.MK.V21_MAT.get("al_split"):
            gc["mat"] = "AlCast"            # ревью 04.12.2026 (make_model.V21_MAT['al_split']): литое Al колесо - плотность литого Al
        if c.get("mat_last") and k == len(comp_rep) - 1 and c["mat"] != "Ni":
            gc["mat"] = c["mat_last"]                                                   # v2.1, ген cwlast: последняя ступень
        if geo and s.get("D2_m"):
            gc["D2"] = s["D2_m"]                                                        # v2 (п. 17): диаметр колеса блоков
        groups.append(gc)
        first_c = False
    rotors = 2 if C["shaft"]["drive"] == "свободная СТ" else 1
    free = rotors == 2
    n_eng = sz["n_rpm"]
    pkg_n = r["package"]["n_pkg"]
    tb = r["blocks"]["turbine"]
    tgg = dict(type="A" if t["type"] == "О" else "R", n=int(r["nt"]))
    tpt = dict(type="A", n=int(r["npt"])) if free else None
    if geo:                                                                             # v2 (п. 17): турбины блоков
        g0, gp = tb.get("geometry") or {}, tb.get("pt_geometry") or {}
        if tgg["type"] == "A" and g0.get("D_m") and g0.get("h_last_m"):
            tgg.update(Dm=g0["D_m"], h_last=g0["h_last_m"])
        elif tgg["type"] == "R" and g0.get("D_m"):
            tgg.update(D=g0["D_m"])
        if tpt and gp.get("D_m") and gp.get("h_last_m"):
            tpt.update(Dm=gp["D_m"], h_last=gp["h_last_m"])
    spec = dict(id="concept", name=r["name"][:80], practice=PRACTICE, process=C["_mass_process"], kv=C.get("kv"),
                P_kW=r["P_shaft_kW"], eta_pct=r["eff_el"], m_air_kg_s=r["G_air"], PR=c["pi"],
                T_exh_C=r["T_turb_exit_C"], comp=groups,
                turb_gg=tgg, turb_pt=tpt, rpm_gg=n_eng, rpm_pt=(pkg_n if free else None),
                combustor=dict(kind="annular" if C["combustor"]["chamber"] == "кольцевая" else "silo", n_inj=int(sz["n_inj"]),
                               integral=False),     # оболочка: участок оболочки над камерой - тот же цилиндр, его масса остаётся
                                                    # (mass_model integral=True убрал бы её совсем - подыграло бы оболочке)
                bearings=dict(kind={"магнит": "magnetic", "лепестковые": "foil"}.get(b["bear"], "oil_pkg"), n_radial=2 * rotors,
                              n_thrust=rotors),
                frame=dict(L=None, kind="paws" if b.get("mount") == "лапы" else "cradle"), hx=[], case_arch=b.get("case"),
                exh=EXH_SPEC.get(b.get("exh", "свой"), "own"),
                support=SUPPORT_SPEC[b.get("support", "межопорная")], oil=OIL_SPEC[b.get("oil", "трубы")],
                hotcase=HOTCASE_SPEC[b.get("hotcase", "раздельно")])
    return spec


def rotor_J(geom, spool="gg"):
    """момент инерции ротора по строкам модели массы (разбор pnp-2, оценка): осевые ступени - лопатки и замки на Dm/2, диск -
    сплошной D 0,75·Dm; центробежное колесо и колесо радиальной турбины - J_KCF·m·(D/2)²; вал - сплошной цилиндр. spool gg -
    без силовой турбины, pt - только она. Возврат: J, кг·м²"""
    dims = geom["dims"]
    J = 0.0
    for r in geom["rows"]:
        if r["group"] != "rotor":
            continue
        n, d, m = r["name"], r.get("detail", {}), r["mass_kg"]
        is_pt = n.startswith("силовая турбина") or n == "вал силовой турбины"
        if (spool == "gg") == is_pt:
            continue
        if "диски и лопатки" in n:
            if n.startswith("компрессор осевой"):
                Dm = dims["comp" + n.split(":")[0].split()[-1]]["Dm"]
            elif n.startswith("турбина газогенератора"):
                Dm = dims["turb_gg"]["Dm"]
            else:
                Dm = dims["turb_lp"]["Dm"]
            ring = d.get("blades_kg", 0.0) + d.get("attach_kg", 0.0)
            disk = d.get("disks_kg", 0.0)
            sc = m / max(ring + disk, 1e-9)
            J += sc * (ring * (Dm / 2) ** 2 + disk * (0.75 * Dm) ** 2 / 8)
        elif n.startswith("колесо центробежное"):
            J += J_KCF * m * (d["D2"] / 2) ** 2
        elif n.startswith("колесо радиальной турбины"):
            J += J_KCF * m * (d["D"] / 2) ** 2
        elif n.startswith("вал"):
            J += m * d["D"] ** 2 / 8
        elif n.startswith("фланец стыка ротора"):          # v2.2: фланцы стыков Hirth + болты - кольцо на окружности болтов
            J += m * (d["D_b"] / 2) ** 2
    return float(J)


def _rpm_gg(geom):
    d = geom["dims"]
    for k in ("turb_gg", "comp1", "comp2"):
        if d.get(k) and d[k].get("rpm"):
            return float(d[k]["rpm"])
    return None


def e0_start(kv):
    """J0·n0² исходного газогенератора пакета (PNP_E0_SPEC) по той же модели массы; None - нет записи"""
    if kv not in _E0:
        sp = PNP_E0_SPEC.get(kv)
        if sp is None:
            _E0[kv] = None
        else:
            g = MM.size_from_passport(sp)
            _E0[kv] = rotor_J(g, "gg") * _rpm_gg(g) ** 2
    return _E0[kv]


def _process_set(C):
    """материалы и способы корпусов концепции: практика + набор способа (как mass_model.size_from_passport)"""
    pr = dict(MM.PRACTICE[PRACTICE])
    if C.get("_mass_process") and MM.PROCESS_SETS.get(C["_mass_process"]):
        pr.update(MM.PROCESS_SETS[C["_mass_process"]])
    return pr


def _hx_row(name, s, tech):
    return dict(name=name, type=HX_MASS_TYPE[tech], A_m2=float(s["A_m2"]))


def _duct_rows(name, m, p_bar, T_C, n=2):
    """газоходы: n труб длиной duct_L, диаметр по скорости duct_v (A_EVAL basis.duct)"""
    rho = p_bar * 1e5 / (287.0 * (T_C + 273.15))
    D = math.sqrt(4 * m / (rho * A_EVAL["duct_v"]) / math.pi)
    row = MM.block_shell(f"газоходы: {name}", D, A_EVAL["duct_L"] * n, p_bar, T_C, "steel", "sheet", group="hx")
    row["basis"] = A_EVAL["basis"]["duct"]
    return row


def extra_rows(C, r, geom, G):
    """блоки массы сверх паспортного пути (A_EVAL basis); возврат: строки rows двигателя (static/rotor) и список hx"""
    rows, hxl, notes = [], [], []
    hx_tech = r["sizing"]["hx_tech"]
    szh = r["sizing"]["hx"]
    blk = r["blocks"]
    # ---- сердцевины теплообменников блоков
    for name, s in szh.items():
        if s and s.get("ok"):
            hxl.append(_hx_row(name, s, hx_tech))
    comp = blk["compressor"]
    p2, T2, T3 = comp.get("p2_bar"), comp.get("T2_C"), r.get("T3_C")
    if C["hx"]["recup"] and szh.get("рекуператор"):
        if not C["hx"].get("recup_integral"):
            rows.append(_duct_rows("рекуператор, воздух (подвод)", G, p2, T2, n=1))
            rows.append(_duct_rows("рекуператор, воздух (отвод)", G, p2, T3, n=1))
        rows.append(_duct_rows("рекуператор, газ", r["W_exh"], 1.05, r["T_turb_exit_C"], n=2))
    ic = comp.get("ic")
    if ic:
        rows.append(_duct_rows("промохладитель, воздух", G, ic.get("p_bar", p2 / 2.0) if ic.get("p_bar") else max(p2 / 2.5, 1.5),
                               ic["T_in_C"], n=2))
        wf = ic["W_fan_kJ_per_kg_air"] * G
        rows.append(MM._row("вентилятор промохладителя с двигателем", "hx", A_EVAL["kg_per_kW_fan"] * wf, A_EVAL["basis"]["fan"],
                            W_fan_kW=round(wf, 1)))
    # ---- межтурбинная камера (подогрев)
    if C["hx"]["reheat"]:
        sec = blk["turbine"].get("sections") or []
        if sec:
            s0 = sec[0]
            Dm = geom["dims"].get("turb_gg", {}).get("Dm") or geom["dims"].get("turb_gg", {}).get("D") or 0.5
            cdict = dict(kind="annular", m_air=G, p_bar=s0["p_out_bar"], T_C=T2 if T3 is None else min(T2, T3),
                         D_mean=Dm, n_inj=int(r["sizing"]["engine"]["n_inj"]))
            if MM.V2_FIXES["comb_case_process"]:       # v2 (п. 1): корпус и жаровая труба - из набора способа концепции
                ps = _process_set(C)
                cdict.update(case=tuple(ps["comb_case"]), liner_mat=ps["liner"][0], liner_process=ps["liner"][1])
            crow, _ = MM.block_combustor(cdict, PRACTICE)
            for x in crow:
                x["name"] = "подогрев: " + x["name"]
                x["basis"] = A_EVAL["basis"]["reheat"]
            rows += crow
    # ---- IBC
    if C["hx"]["ibc"]:
        w = blk["hx"].get("ibc_wheel")
        res = blk["hx"].get("ibc_result") or {}
        if w:
            D2 = w["D2_opt"] if w["own_shaft"] else w["D2_shaft"]
            for x in (MM.block_wheel_cf("IBC: колесо компрессора", D2, "IN718" if w else "Ti64", 1),
                      MM.block_cf_static("IBC: диффузор", D2, "steel"),
                      MM.block_shell("IBC: корпус компрессора", 1.45 * D2, 0.55 * D2, 1.05, 200.0, "steel", "cast_invest"),
                      MM.block_wheel_rt("IBC: колесо турбины", A_EVAL["ibc_rt_k"] * D2, "K418"),
                      MM.block_shell("IBC: улитка турбины", 1.6 * D2, 0.5 * D2, 1.05, 450.0, "steel", "cast_invest")):
                x["basis"] = A_EVAL["basis"]["ibc"]
                rows.append(x)
            if w["own_shaft"]:
                rows.append(MM.block_shaft("IBC: свой вал", 0.15 * 1.6 * D2, 1.2 * D2))
        if res.get("W_fan"):
            wf = res["W_fan"] * G / 1e3
            rows.append(MM._row("вентилятор охладителя IBC с двигателем", "hx", A_EVAL["kg_per_kW_fan"] * wf, A_EVAL["basis"]["fan"],
                                W_fan_kW=round(wf, 1)))
        rows.append(_duct_rows("охладитель IBC, газ", r["W_exh"], 0.9, r["T_turb_exit_C"], n=2))
    # ---- риформер
    prep = C["fuel"]["prep"]
    if prep in ("паровой риформинг", "сухой риформинг"):
        CY = T.CY()
        tcr = "steam" if prep == "паровой риформинг" else "egr"
        from blocks import fuel as FU
        Cn = normalize(PS.blocks_concept(C))
        prm = dict(T41_C=float(Cn["turbine"]["t41"]), x_rh=float(Cn["hx"]["x_rh"]), sc=float(Cn["fuel"]["sc"]), R_egr=float(Cn["fuel"]["R_egr"]))
        res = CY.evaluate(FU.cycles_topo(Cn, tcr), float(Cn["compressor"]["pi"]), prm, detail=True)
        k = G / float(res["W_air"]) if res.get("ok") else 0.0
        found = False
        if res.get("ok"):
            for s in CY.hx_list(res, hx_tech):
                if s.get("name") in ("риформер + парогенератор", "риформер"):
                    hxl.append(dict(name=s["name"], type=HX_MASS_TYPE[hx_tech], A_m2=float(s["A_m2"]) * k))
                    found = True
            if tcr == "egr" and res.get("W_rc_kW"):
                wrc = float(res["W_rc_kW"]) * k
                rows.append(MM._row("вентилятор рециркуляции выхлопа с двигателем", "hx", A_EVAL["kg_per_kW_fan"] * wrc,
                                    A_EVAL["basis"]["fan"], W_kW=round(wrc, 1)))
        if not found:
            notes.append("риформер: cycles.hx_list не дал сердцевину - масса сердцевины не учтена")
        ch4 = r["fuel_kg_s"]
        nm3h_ch4 = ch4 / 16.04 * 22.414 * 3600
        feed = nm3h_ch4 * (1 + (Cn["fuel"]["sc"] if tcr == "steam" else Cn["fuel"]["R_egr"]))
        V = feed / A_EVAL["ghsv_h"]
        rows.append(MM._row("катализатор риформера", "hx", V * A_EVAL["cat_rho"], A_EVAL["basis"]["reformer"], V_m3=round(V, 3)))
    return rows, hxl, notes


def _rescale_density(geom, C):
    """масса блоков ротора и аппаратов по плотности сплавов концепции (A_EVAL basis.density)"""
    t, c = C["turbine"], C["compressor"]
    pr = _process_set(C)
    tw, hot, cm = _rho(t["mat"]), _rho(t["hot_mat"]), _rho(c["mat"])
    for row in geom["rows"]:
        n = row["name"]
        k = None
        if n.startswith("турбина газогенератора: диски") or n.startswith("силовая турбина: диски"):
            k = tw / _rho(pr["turb_rotor"]) if n.startswith("турбина газогенератора") else None
        elif n.startswith("колесо радиальной турбины"):
            k = tw / _rho(pr["vanes_t"])
        elif "сопловые аппараты" in n and n.startswith("турбина газогенератора") or n.startswith("сопловой аппарат радиальной"):
            k = hot / _rho(pr["vanes_t"])
        elif n.startswith("компрессор осевой") and "диски" in n:
            k = cm / _rho(pr["comp_rotor"])
        if k is not None and abs(k - 1.0) > 1e-9:
            row["mass_kg"] *= k
            row.setdefault("detail", {})["rho_scale"] = round(k, 4)
            row["basis"] = row["basis"] + "; " + A_EVAL["basis"]["density"]
            if n.startswith("компрессор осевой"):     # ревью 04.12.2026: масса строки линейна по ρ - пересчёт = материал концепции
                row["detail"]["mat_concept"] = "IN718" if c["mat"] == "Ni" else c["mat"]


def mass_of(C, r, detail=False):
    """масса агрегата-заменителя по результату блоков. Возврат: dict mass_model.evaluate + spec, notes"""
    spec = mass_spec(C, r)
    geom = MM.size_from_passport(spec)
    _rescale_density(geom, C)
    rows, hxl, notes = extra_rows(C, r, geom, r["G_air"])
    for fl in (r.get("rotor_joint") or {}).get("flanges") or []:     # v2.2: фланцы стыков ротора Hirth + болты (оценка)
        geom["rows"].append(MM._row(fl["name"], "rotor", fl["mass_kg"], fl["basis"], D_b=fl["D_b"]))
    if blocks.evaluator.V2G["gg_governor"] and C["shaft"]["drive"] == "свободная СТ" and C["build"]["bear"] == "масло":
        rows.append(MM._row("регулятор газогенератора свободной СТ (pnp-3)", "bearings", GG_GOVERNOR_KG,
                            "v2, pnp-3 (levers_plan ranked[1]): регулятор ГГ свободной СТ на масле в модели не был - 30 кг, как "
                            "контроллер магнитных подшипников (mass_model A amb_ctrl_kg) - оценка"))
    J_gg, n_gg = rotor_J(geom, "gg"), _rpm_gg(geom)
    E0 = e0_start(C["kv"])
    rot_rows = [x for x in geom["rows"] if x["group"] == "rotor"]
    m_pt = sum(x["mass_kg"] for x in rot_rows if x["name"].startswith("силовая турбина") or x["name"] == "вал силовой турбины")
    spool_kg = [round(sum(x["mass_kg"] for x in rot_rows) - m_pt, 1)] + ([round(m_pt, 1)] if m_pt else [])
    if C["combustor"]["scheme"] == "ВР":
        m_c = sum(x["mass_kg"] for x in geom["rows"] if x["name"].startswith("камера"))
        rows.append(MM._row("волновой ротор: барабан и окна (как камера)", "static", m_c, A_EVAL["basis"]["pgc_wave"]))
    geom["rows"] += rows
    geom["hx"] = hxl
    ev = MM.evaluate(geom, cal=calibration())
    # строки группы «теплообменники», добавленные сюда (газоходы, вентиляторы, катализатор, вентилятор рециркуляции), входят в итог
    # mass_model.evaluate, но не в его полосу (там - только сердцевины geom["hx"]): добавляются к обеим границам (с рамой)
    extra_hx = sum(x["mass_kg"] for x in rows if x["group"] == "hx")
    k_fr = 1.0 + (MM.A["cradle_k"] if geom.get("frame") else 0.0)
    lo_kg, hi_kg = ev["total_lo_kg"] + extra_hx * k_fr, ev["total_hi_kg"] + extra_hx * k_fr
    eta = r["eff_el"]
    ev["kpd_per_t_range"] = [round(MM.kpd_per_tonne(eta, hi_kg), 3), round(MM.kpd_per_tonne(eta, lo_kg), 3)]
    if spec.get("exh") == "pkg":
        lo = blocks.evaluator.V2_EXH_LOWER or MM.V2_FIXES["exh_pkg_lower"]
        notes.append(f"пакетный диффузор: {EXH_FLAG} (вход и длина пакетного диффузора - запрос заказчику); " +
                     ("в отбор - нижняя граница: выходной напор последней турбины не восстанавливается, масса диффузора снята без "
                      "доли K; верхняя граница - kpd_per_t_pkg_hi" if lo else "КПД - при том же противодавлении выхлопа (верхняя граница)"))
    out = dict(total_kg=ev["total_kg"], total_lo_kg=round(lo_kg, 1), total_hi_kg=round(hi_kg, 1), engine_kg=ev["engine_kg"],
               engine_full_kg=ev["engine_full_kg"], core_kg=ev["core_kg"], kpd_per_t_noframe=ev.get("kpd_per_t_noframe"),
               hx_kg=ev["hx_kg"], bearings_extra_kg=ev["bearings_extra_kg"], frame_kg=ev["frame_kg"], kW_per_kg=ev.get("kW_per_kg"),
               kpd_per_t=ev.get("kpd_per_t"), kpd_per_t_range=ev.get("kpd_per_t_range"), K=ev["K"], groups_raw=ev["groups_raw"],
               exh=spec.get("exh"), exh_alt=ev.get("exh_alt"), pkg_hi=ev.get("pkg_hi"),
               dims=dict(L_engine=geom["dims"].get("L_engine"), D_case_max=geom["dims"].get("D_case_max"),
                         comp=[geom["dims"].get(f"comp{k}") for k in range(1, 5) if geom["dims"].get(f"comp{k}")],
                         turb_gg=geom["dims"].get("turb_gg"), turb_lp=geom["dims"].get("turb_lp"),
                         supports=geom["dims"].get("supports"), combustor=geom["dims"].get("combustor"),
                         case_arch=geom["dims"].get("case_arch"), exh=geom["dims"].get("exh")),
               notes=notes, J_gg=round(J_gg, 5), n_gg=n_gg, rotor_spool_kg=spool_kg,
               E_ratio=(round(J_gg * n_gg ** 2 / E0, 4) if (E0 and n_gg) else None))
    if detail:
        out["rows"] = sorted(ev["rows"], key=lambda x: -x["mass_kg"])
        out["spec"] = spec
    return out


def _pnp_start(C, r, rec, m):
    """pnp-2а (levers_plan ranked[2]): свободная СТ - стартёр пакета на коробке приводов газогенератора. «Пуск» 0,2 («переделка»,
    газогенератору нужен свой стартёр) -> 0,6 («переходник»), если энергия раскрутки E/E0 = J·n²/(J0·n0²) <= START_E_ADAPT 1,5
    (проверка - в самой ветке); E/E0 не посчитано (нет исходного двигателя в PNP_E0_SPEC) - «нет данных» (в балл - 0,2, в верхнюю
    границу - 1,0). Меняет rec pnp / pnp_hi / pnp_no_data(_w); возврат - заметка или None"""
    if not blocks.evaluator.V2G["pnp_start"] or C["shaft"]["drive"] != "свободная СТ" or C["build"].get("cores", 1) > 1:
        return None
    st = (r.get("plugplay") or {}).get("states") or {}
    if st.get("пуск") != "переделка":
        return None
    w = T.PP().WEIGHTS["пуск"]
    er = m.get("E_ratio")
    rec["E_ratio_start"] = er
    if er is None:
        if blocks.evaluator.V2_PNP_NODATA:
            rec["pnp_hi"] = round(rec["pnp_hi"] + 10.0 * w * (1.0 - 0.2), 3)
            rec["pnp_no_data"] = list(rec.get("pnp_no_data") or []) + ["пуск"]
            rec["pnp_no_data_w"] = round((rec.get("pnp_no_data_w") or 0.0) + w, 3)
        return "пуск: E/E0 не посчитано (исходный двигатель пакета не задан) - нет данных"
    if er <= START_E_ADAPT:
        rec["pnp"] = round(rec["pnp"] + 10.0 * w * (0.6 - 0.2), 3)
        rec["pnp_hi"] = round(rec["pnp_hi"] + 10.0 * w * (0.6 - 0.2), 3)
        return f"пуск: стартёр пакета на коробке приводов ГГ, E/E0 {er:.3f} <= {START_E_ADAPT}"
    return f"пуск: E/E0 {er:.3f} > {START_E_ADAPT} - стартёр пакета не годится, свой стартёр"


def _v2g_mass_rules(C, m):
    """v2: правила генов рычагов по массе ротора - лепестковые: ротор (каждый вал) не тяжелее mass_model A foil_rotor_max_kg 150 кг
    (жёсткий отказ), выше FOIL_ROTOR_EXP_KG 65 кг - флаг «вне опыта». Возврат: (отказы, флаги)"""
    bad, flags = [], []
    if C["build"]["bear"] == "лепестковые":
        mx = max(m["rotor_spool_kg"])
        lim = MM.A["foil_rotor_max_kg"]
        if mx > lim:
            bad.append(dict(code="foil_rotor", text=f"лепестковые подшипники: ротор {mx:.0f} кг больше {lim:.0f} кг", val=mx, lim=lim))
        elif mx > blocks.evaluator.FOIL_ROTOR_EXP_KG:
            flags.append(f"лепестковые: ротор {mx:.0f} кг - вне опыта (до {blocks.evaluator.FOIL_ROTOR_EXP_KG:.0f} кг)")
    return bad, flags


def _v2_fields(C, r, m):
    """v2 (03.12.2026): поля записи - масса без рамы и двигатель против паспорта (model_fixes п. 13), граница поставки по выхлопу
    (ген exh, решение владельца «считать оба варианта»: второй вариант той же машины)"""
    eff = r["eff_el"]
    out = dict(engine_full_t=round(m["engine_full_kg"] / 1e3, 4), mass_noframe_t=round(m["core_kg"] / 1e3, 4),
               kpd_per_t_noframe=round(MM.kpd_per_tonne(eff, m["core_kg"]), 3))
    e0 = (r.get("package") or {}).get("engine_kg0")
    if e0:      # масса двигателя без рамы против массы исходного двигателя пакета (Taurus 60 MD 3290 кг, паспорт fleet)
        out.update(engine_kg0=float(e0), engine_vs_engine0=round(m["engine_full_kg"] / float(e0), 4))
    exh = C["build"].get("exh", "свой")
    ae = r.get("exh_alt_eff") or {}
    eff_alt = ae.get("eff_el") or eff                # КПД той же машины с другим диффузором (второй прогон цепочки)
    lower = bool(blocks.evaluator.V2_EXH_LOWER or MM.V2_FIXES["exh_pkg_lower"])
    out.update(exh=exh, needs_pkg_dims=(exh == "пакетный"), exh_bound=("нижняя" if lower else "верхняя") if exh == "пакетный" else None)
    ea = m.get("exh_alt")
    kpt = MM.kpd_per_tonne
    if ea and exh == "свой":            # второй вариант - пакетный: нижняя граница (в отбор пошла бы она) и верхняя
        out.update(exh_alt="пакетный", mass_t_exh_alt=round(ea["total_kg"] / 1e3, 4), kpd_per_t_exh_alt=round(kpt(eff_alt, ea["total_kg"]), 3),
                   mass_t_exh_alt_hi=round(ea["total_kg_hi_bound"] / 1e3, 4),
                   kpd_per_t_exh_alt_hi=round(kpt(eff, ea["total_kg_hi_bound"]), 3), eff_el_exh_alt=round(eff_alt, 3))
    elif ea:                            # второй вариант - свой диффузор; верхняя граница самого пакетного - pkg_hi
        out.update(exh_alt="свой", mass_t_exh_alt=round(ea["total_kg"] / 1e3, 4), kpd_per_t_exh_alt=round(kpt(eff_alt, ea["total_kg"]), 3),
                   eff_el_exh_alt=round(eff_alt, 3))
        ph = m.get("pkg_hi")
        if ph:
            out.update(mass_t_pkg_hi=round(ph["total_kg"] / 1e3, 4), kpd_per_t_pkg_hi=round(kpt(eff_alt, ph["total_kg"]), 3))
    return out


# =========================================================================== оценка
STATIC_ONLY_CODES = ()
# v2 (03.12.2026), план рычагов, model_fixes п. 8: статический отказ (правила по описанию, без цикла) получал нарушение 1,0 -
# меньше, чем почти допустимые после расчёта с несколькими превышениями, и тянул турнир недопустимых ниш (ni_wheel_join -
# 339 из 384 ниш острова AWS simple KV-6). Теперь нарушение статического отказа = STATIC_VIOL_BASE + сумма нарушений правил:
# не рассчитанная концепция всегда дальше от допустимой, чем рассчитанная (как сбой блоков - 10), а между собой - по числу
# и величине нарушений.
V2_STATIC_VIOL = True
STATIC_VIOL_BASE = 10.0
# лейн КПД KV-3 (06.12.2026): отказ по нижнему TRL (process_space.MIN_TRL, по выбору) - нарушение 0,05 на каждую единицу TRL ниже
# порога: такая концепция по физике допустима, поэтому как родитель недопустимых ниш она ближе к допустимой, чем отказ правил (оценка)
TRL_MIN_VIOL = 0.05


def objective(kpt_value, eff_el):
    """цель отбора MAP-Elites (поле fitness записи): по умолчанию - КПД на тонну; process_space.OBJECTIVE == "eff" - КПД на клеммах, %"""
    return float(eff_el) if PS.OBJECTIVE == "eff" else kpt_value


def v2_rule_switches():
    """переключатели правил выполнимости и кодирования v2 (README, раздел v2, «Правила выполнимости и кодирование»):
    имя -> (словарь или модуль, ключ). Все по умолчанию включены; все выключены - числа до этих правок"""
    from blocks import combustor as b_comb, compressor as b_comp, concept as b_conc, evaluator as b_eval, turbine as b_turb
    FS = T.FS()
    return {"mono_alloy": (PS.V2_DECODE, "mono_alloy"), "mono_alloy_rule": (b_comp, "V2_MONO_ALLOY"),
            "ni_wheel": (PS.V2_DECODE, "ni_wheel"), "static_viol": (sys.modules[__name__], "V2_STATIC_VIOL"),
            "m2": (FS.V2_RULES, "m2"), "m2_auto": (b_conc, "M2_AUTO"), "pt_utip": (FS.V2_RULES, "pt_utip"),
            "life": (b_turb, "V2_LIFE"), "ncool": (PS.V2_DECODE, "ncool"), "comb": (b_comb, "V2_COMB"),
            "pnp_nodata": (b_eval, "V2_PNP_NODATA"),
            # v2, гены рычагов упрощения (blocks.evaluator.V2G): правила совместимости и поправки Plug&Play / массы
            "conn_rule": (b_eval.V2G, "conn_rule"), "oh_rule": (b_eval.V2G, "oh_rule"), "pnp_ecu": (b_eval.V2G, "pnp_ecu"),
            "pnp_start": (b_eval.V2G, "pnp_start"), "mount_pnp": (b_eval.V2G, "mount_pnp"), "gg_governor": (b_eval.V2G, "gg_governor"),
            # v2, ревью 04.12.2026: ступени турбины по сечениям цепочки, воздух охлаждения перед следующей ступенью, AN² по
            # ступеням, ресурс каждого радиального колеса, керамика без кривой - отказ
            "stages_chain": (b_turb, "V2_STAGES_CHAIN"), "dilute": (b_turb, "V2_DILUTE"), "ansq_stages": (FS.V2_RULES, "ansq_stages"),
            "radial_wheels": (b_turb, "V2_RADIAL_WHEELS"), "life_nodata": (b_turb, "V2_LIFE_NODATA"),
            # ревью: пакетный диффузор - нижняя граница КПД (выходной напор не восстанавливается)
            "exh_lower": (b_eval, "V2_EXH_LOWER"), "trl_new": (b_eval.V2G, "trl_new")}


def v21_switches():
    """переключатели v2.1 (04.12.2026, каталог материалов routes/gtu/materials): имя -> (словарь, ключ). make_model.V21_MAT (пределы,
    плотности, TRL), mass_model.V21_FIXES (плотность одной точкой, допускаемые напряжения, корпуса), process_space.V21_MAT (гены tc,
    cwlast, nmat). Все по умолчанию включены; все выключены - числа v2 (2466 элит baseline_all - отличий 0, README материалов)"""
    MK = T.MK()
    return {**{f"v21_{k}": (MK.V21_MAT, k) for k in MK.V21_MAT},
            **{f"v21_mm_{k}": (MM.V21_FIXES, k) for k in MM.V21_FIXES},
            **{f"v21_ps_{k}": (PS.V21_MAT, k) for k in PS.V21_MAT}}


def set_v21(on=True, **only):
    """set_v21(False) - все правки v2.1 выключены; set_v21(True, v21_rho=False) - все включены, кроме заданных. Возврат прежних"""
    old = {}
    for k, (d, key) in v21_switches().items():
        old[k] = d[key]
        d[key] = only.get(k, on)
    return old


def v22_switches():
    """переключатели v2.2 (04.12.2026, ротор и продувка - blocks/rotor.py V22): ген стыка сборного ротора rjoint, стыки Hirth + болты
    между горячими дисками при стяжке до цапфы, продувка полостей дисков в цикле. Все по умолчанию включены; все выключены - числа
    v2.1 (2466 элит baseline_all - отличий 0, README процесса, раздел v2.2)"""
    from blocks import rotor as b_rot
    return {f"v22_{k}": (b_rot.V22, k) for k in b_rot.V22}


def set_v22(on=True, **only):
    """set_v22(False) - все правки v2.2 выключены; set_v22(True, v22_purge=False) - все включены, кроме заданных. Возврат прежних"""
    old = {}
    for k, (d, key) in v22_switches().items():
        old[k] = d[key]
        d[key] = only.get(k, on)
    return old


V23_REC = dict(creep=True)     # v2.3: поле creep записи (флаг ползучести колеса компрессора, creep_cw) - для сводок best_no_creep
#                                (process_elites.no_creep); выключено - запись без поля, как до v2.3


def v23_switches():
    """переключатели v2.3 (04.12.2026, blocks/turbine.V23): life_x2 - правило life_hot по кривой «минимальная ×2» (решение владельца
    04.12.2026; выключено - типовая кривая, как v2.2), ngv_x2 - предел металла неохлаждаемого СА по той же кривой (решение: «одна для
    турбины и каналов охлаждения»), radial_x2 - предел T41 неохлаждаемого радиального литого колеса (900 °C на 25 000 ч) по той же
    кривой, sc_st1 - монокристаллическая 1-я ступень профиля «sc» (выключено - профиль «sc» = simple_plus с
    осевой турбиной класса K и колесом K418), sc_an2_ccx - напряжение монокристаллической лопатки 1-й ступени с поправкой формы по
    CalculiX (предел AN² по CalculiX); creep_rec (V23_REC) - поле creep записи (флаг «нужен расчёт ползучести» - сводки
    best_no_creep). Все выключены - числа и записи v2.2 без отличий (README процесса, раздел v2.3)"""
    from blocks import turbine as b_turb
    sw = {f"v23_{k}": (b_turb.V23, k) for k in b_turb.V23}
    sw.update({f"v23_{k}_rec": (V23_REC, k) for k in V23_REC})
    return sw


def set_v23(on=True, **only):
    """set_v23(False) - правки v2.3 выключены; set_v23(True, v23_sc_st1=False) - все включены, кроме заданных. Возврат прежних"""
    old = {}
    for k, (d, key) in v23_switches().items():
        old[k] = d[key]
        d[key] = only.get(k, on)
    return old


def set_v2_rules(**kw):
    """set_v2_rules(m2=False, life=True, ...) - включить / выключить правила v2; возврат прежних значений"""
    sw, old = v2_rule_switches(), {}
    for k, v in kw.items():
        obj, key = sw[k]
        if isinstance(obj, dict):
            old[k] = obj[key]
            obj[key] = v
        else:
            old[k] = getattr(obj, key)
            setattr(obj, key, v)
    return old


def _static_fail(C):
    """быстрый отказ: жёсткие статические правила совместимости (без цикла)"""
    Cn = normalize(PS.blocks_concept(C))
    tgt = T.package_target(Cn["kv"])
    R = compat.check_static(Cn, tgt)
    bad = [x for x in R if x.get("hard") and not x["ok"]]
    return bad, R


def _compact_reasons(rules, limit=6):
    return [dict(code=x["code"], text=str(x.get("text", ""))[:160], val=x.get("val"), lim=x.get("lim")) for x in rules[:limit]]


def evaluate(x=None, kv="KV-3", concept=None, detail=False, uid="", mass_always=False):
    """геном x (или готовая концепция process_space.decode) -> запись оценки. Никаких исключений наружу: сбой модели -
    недопустимо с причиной. mass_always - масса и у недопустимой по блокам (для сверок; feasible не меняется)."""
    t0 = time.process_time()
    C = concept if concept is not None else PS.decode(x, kv)
    cell = PS.descriptors(C)
    rec = dict(uid=uid, kv=C["kv"], cell=list(cell), cell_label=PS.cell_label(cell), label=PS.summary(C), repairs=C["_repairs"],
               feasible=False, fitness=None)
    try:
        bad, _ = _static_fail(C)
    except (ValueError, KeyError) as e:
        rec.update(stage="схема", reject=["schema"], reasons=[dict(code="schema", text=str(e)[:160])], violation=1.0)
        rec["cpu_s"] = round(time.process_time() - t0, 5)
        return rec
    if bad:
        v = T.FS().violation(bad)
        rec.update(stage="совместимость", reject=[b["code"] for b in bad], reasons=_compact_reasons(bad),
                   violation=round(STATIC_VIOL_BASE + v, 4) if V2_STATIC_VIOL else v)
        rec["cpu_s"] = round(time.process_time() - t0, 5)
        return rec
    try:
        r = blocks.evaluate(PS.blocks_concept(C))
    except Exception as e:  # noqa: BLE001 - модель трека не должна ронять перебор: отказ с причиной
        rec.update(stage="блоки", reject=["blocks_error"], reasons=[dict(code="blocks_error", text=f"{type(e).__name__}: {e}"[:160])],
                   violation=10.0)
        rec["cpu_s"] = round(time.process_time() - t0, 5)
        return rec
    rec.update(eff_shaft=r.get("eff_shaft"), eff_el=r.get("eff_el"), G_air=r.get("G_air"), EGT_C=r.get("EGT_C"),
               violation=r.get("violation"), warnings=r.get("warnings", []), nt=r.get("nt"), npt=r.get("npt"),
               life_hot_h=(r.get("life_hot") or {}).get("h"), n_cooled=(r.get("life_hot") or {}).get("n_cooled"))
    lf = r.get("life_hot") or {}
    if lf.get("curve"):                     # v2.3: ресурс по кривой вердикта «минимальная ×2»; life_hot_h - типовая (справочно)
        rec.update(life_curve=lf["curve"], life_hot_min_x2_h=lf.get("h_min_x2"))
    if lf.get("sc_st1"):                    # v2.3: монокристаллическая 1-я ступень - запас по пределу AN² (таблица, оценка)
        rec.update(mat_st1=lf["sc_st1"]["mat"], sc_an2_margin=lf["sc_st1"]["AN2_margin"])
    if r.get("rotor_joint"):                # v2.2: стык сборного ротора - вариант гена и действующий вид
        rj = r["rotor_joint"]
        rec.update(rjoint=rj["gene"], rjoint_used=rj["used"], rjoint_bolted=len(rj["joints"]))
    if r.get("purge"):                      # v2.2: продувка полостей дисков - доля G, потеря КПД, источник долей
        pu = r["purge"]
        rec.update(purge_pct_G=round(pu["x_total"] * 100, 3), purge_d_eff_pp=pu.get("d_eff_el_pp"), purge_src=pu["source"])
    if r.get("interface"):
        it = r["interface"]
        rec["interface"] = dict(dG_pct=it["dG_pct"], dWexh_pct=it["dWexh_pct"], dEGT=it["dEGT"], P_margin_at_G_cap_pct=it["P_margin_at_G_cap_pct"])
    if r.get("parts"):
        rec.update(parts=r["parts"]["n_eff_total"], parts_engine=r["parts"]["engine"]["parts"], parts_added=r["parts"]["aux"]["added"],
                   pnp=r["plugplay"]["score"], pnp_blocked=r["plugplay"]["blocked"], pnp_cycles=r["plugplay"]["pnp_cycles"],
                   pnp_hi=r["plugplay"].get("score_hi"), pnp_no_data=r["plugplay"].get("no_data"),
                   pnp_no_data_w=r["plugplay"].get("no_data_w"),
                   trl=r["trl"]["min"], k_trl=r["trl"]["k_trl"], service=r["service"]["score"], make_score=r["make"]["score"],
                   n_rpm=r["sizing"]["engine"]["n_rpm"], funnel_score=r["funnel_score"]["score"])
    bad = [x for x in r["rules"] if x.get("hard") and not x["ok"] and x.get("group") not in blocks.evaluator.RULE_GROUP_SECONDARY]
    if not r["feasible"]:
        rec.update(stage="блоки", reject=r["reject"], reasons=_compact_reasons(bad))
        if mass_always and r.get("sizing"):
            try:
                m = mass_of(C, r, detail=detail)
                rec.update(mass_t=round(m["total_kg"] / 1e3, 4), mass_lo_t=round(m["total_lo_kg"] / 1e3, 4),
                           mass_hi_t=round(m["total_hi_kg"] / 1e3, 4), engine_t=round(m["engine_kg"] / 1e3, 4),
                           hx_t=round(m["hx_kg"] / 1e3, 4), frame_t=round(m["frame_kg"] / 1e3, 4), kW_per_kg=m["kW_per_kg"],
                           kpd_per_t_if_feasible=m["kpd_per_t"])
                if detail:
                    rec["mass"] = m
            except Exception as e:  # noqa: BLE001
                rec["mass_error"] = f"{type(e).__name__}: {e}"[:160]
        rec["cpu_s"] = round(time.process_time() - t0, 5)
        if detail:
            rec["blocks"] = r
        return rec
    if r["plugplay"]["blocked"]:
        rec.update(stage="Plug&Play", reject=["pnp_blocked"], violation=1.0,
                   reasons=[dict(code="pnp_blocked", text="Plug&Play: «невозможно» по " + ", ".join(r["plugplay"]["blocked"]))])
        rec["cpu_s"] = round(time.process_time() - t0, 5)
        return rec
    if PS.MIN_TRL and rec.get("trl") is not None and rec["trl"] < PS.MIN_TRL:     # лейн КПД (06.12.2026), по выбору
        rec.update(stage="TRL", reject=["trl_min"], violation=round(TRL_MIN_VIOL * (PS.MIN_TRL - rec["trl"]), 4),
                   reasons=[dict(code="trl_min", text=f"наименьший TRL {rec['trl']} ниже {PS.MIN_TRL} (GTU_PROCESS_MIN_TRL)")])
        rec["cpu_s"] = round(time.process_time() - t0, 5)
        return rec
    try:
        m = mass_of(C, r, detail=detail)
    except Exception as e:  # noqa: BLE001
        rec.update(stage="масса", reject=["mass_error"], reasons=[dict(code="mass_error", text=f"{type(e).__name__}: {e}"[:160])],
                   violation=1.0)
        rec["cpu_s"] = round(time.process_time() - t0, 5)
        return rec
    if not (m["total_kg"] and m["total_kg"] > 0 and math.isfinite(m["total_kg"])):
        rec.update(stage="масса", reject=["mass_nan"], reasons=[dict(code="mass_nan", text="масса не определена")], violation=1.0)
        rec["cpu_s"] = round(time.process_time() - t0, 5)
        return rec
    bad_m, flags = _v2g_mass_rules(C, m)
    if bad_m:
        rec.update(stage="подшипники", reject=[b["code"] for b in bad_m], reasons=_compact_reasons(bad_m),
                   violation=T.FS().violation(bad_m), mass_t=round(m["total_kg"] / 1e3, 4))
        rec["cpu_s"] = round(time.process_time() - t0, 5)
        return rec
    note = _pnp_start(C, r, rec, m)
    if note:
        flags.append(note)
    flags += [x["text"] for x in r["rules"] if not x["ok"] and x["code"] in ("rotor_dynamics", "pt1_su2", "rjoint_bolt_holes",
                                                                           "rjoint_pt_bore", "purge_pt_pressure", "purge_pt_stage1")]
    creep = [x["text"] for x in r["rules"] if not x["ok"] and x.get("soft") and x["code"].startswith("creep_cw")]
    flags += creep                          # v2.1: creep_check
    if m.get("case_T_over"):                # ревью 04.12.2026 (mass_model case_limit): корпус выше предела материала - пометка
        flags.append("корпус выше предела материала каталога (нужен расчёт или другой сплав): " + "; ".join(m["case_T_over"])[:300])
    kpt = m["kpd_per_t"]
    rec.update(feasible=True, stage="допустима", reject=[], reasons=[], violation=0.0, fitness=objective(kpt, rec["eff_el"]),
               mass_t=round(m["total_kg"] / 1e3, 4), mass_lo_t=round(m["total_lo_kg"] / 1e3, 4), mass_hi_t=round(m["total_hi_kg"] / 1e3, 4),
               engine_t=round(m["engine_kg"] / 1e3, 4), hx_t=round(m["hx_kg"] / 1e3, 4), frame_t=round(m["frame_kg"] / 1e3, 4),
               kW_per_kg=m["kW_per_kg"], kpd_per_t=kpt, kpd_per_t_range=m["kpd_per_t_range"],
               fit_trl=round(kpt * rec["k_trl"], 4), L_engine=m["dims"]["L_engine"], D_case_max=m["dims"]["D_case_max"],
               mass_notes=m["notes"])
    rec.update(_v2_fields(C, r, m))
    if V23_REC["creep"]:                    # v2.3: флаг «нужен расчёт ползучести» (колесо Ti64, T2 300-400 °C) - сводки best_no_creep
        rec["creep"] = bool(creep)
    rec.update(HR.record_fields(r))         # решение владельца 03.12.2026 п. 2: ТЭЦ / ORC отдельно, в отбор не входит
    if flags:
        rec["flags"] = flags
    rec["cpu_s"] = round(time.process_time() - t0, 5)
    if detail:
        rec["mass"] = m
        rec["blocks"] = r
        rec["concept"] = PS.blocks_concept(C)
    return rec


# =========================================================================== самопроверка
def reference_concepts():
    """опорные концепции: точка frame3 (блоки reference.frame3_concept) в четырёх семьях изготовления; та же с рекуператором и
    подогревом (как пример модели массы); быстроходный и радиальный варианты"""
    from blocks import reference as REF, turbine as b_turb
    base = REF.frame3_concept()
    out = []
    for mk in PS.MAKE_KEYS:
        if mk == PS.TC_PRACTICE:            # v2.1: ТК-практика - радиальная турбина; опорная точка frame3 - осевая
            continue
        C = copy.deepcopy(base)
        M = PS.MAKE[mk]
        C["compressor"]["make"] = M["comp_make"]
        tmat = "SC" if M["turb_make"] == "литьё" else "Haynes282"
        hmat = "K438" if M["hot_make"] == "литьё" else "Haynes282"
        tl = b_turb.t41_limit_t(dict(type="О", cool="U", mat=tmat, make=M["turb_make"], hot_mat=hmat))[0]   # v2.3: СА по кривой вердикта
        C["turbine"].update(make=M["turb_make"], hot_make=M["hot_make"], mat=tmat, hot_mat=hmat, t41=min(1000.0, tl))
        C["build"].update(comb_make=M["comb_make"], case_make=M["case_make"], case="разъём" if mk == "традиционная" else "картридж")
        C.setdefault("fuel", dict(prep="нет"))
        C.setdefault("hx", dict(recup=0.0, reheat=False, ibc=False))
        C.update(_make=mk, _mass_process=M["mass_process"], _repairs=[], name=f"frame3, {mk}")
        out.append(C)
    C = copy.deepcopy(out[0])
    C["compressor"]["pi"] = 13.5
    C["hx"] = dict(recup=0.90, recup_make="фольга", reheat=True, x_rh=0.35, ibc=False)
    C["name"] = "frame3 + рекуператор 0,90 (фольга) + подогрев, традиционная"
    out.append(C)
    C = copy.deepcopy(out[3])
    C["hx"] = dict(recup=0.90, recup_make="фольга", reheat=True, x_rh=0.35, ibc=False)
    C["name"] = "frame3 + рекуператор 0,90 (фольга) + подогрев, печать"
    out.append(C)
    return out


def _full(C):
    """концепция со всеми полями (DEFAULT блоков) и служебными полями process_space"""
    Cn = normalize({k: v for k, v in C.items() if not k.startswith("_") and k != "name"})
    Cn.update({k: v for k, v in C.items() if k.startswith("_")})
    Cn["name"] = C.get("name")
    Cn.pop("rotors", None)
    return Cn


def selfcheck():
    out = []
    for C in reference_concepts():
        Cf = _full(C)
        rec = evaluate(concept=Cf, detail=True, mass_always=True)
        row = {k: rec.get(k) for k in ("label", "feasible", "reject", "eff_el", "mass_t", "mass_lo_t", "mass_hi_t", "kW_per_kg", "kpd_per_t",
                                       "kpd_per_t_if_feasible", "engine_t", "hx_t", "frame_t", "parts", "pnp", "trl", "G_air", "cpu_s")}
        row["name"] = C.get("name")
        if rec.get("mass"):
            row["top_rows"] = [(x["name"], round(x["mass_kg"])) for x in rec["mass"]["rows"][:8]]
        out.append(row)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--selfcheck", action="store_true")
    ap.add_argument("--index", type=int, default=None, help="оценить концепцию генератора с этим индексом")
    ap.add_argument("--kv", default="KV-3")
    a = ap.parse_args(argv)
    if a.selfcheck:
        print(json.dumps(selfcheck(), ensure_ascii=False, indent=1, default=str))
    if a.index is not None:
        rec = evaluate(PS.genome_at(a.index, a.kv), a.kv, detail=False, uid=str(a.index))
        print(json.dumps(rec, ensure_ascii=False, indent=1, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
