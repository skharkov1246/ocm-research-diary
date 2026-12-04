#!/usr/bin/env python3
"""Модель массы агрегата-заменителя «топливо -> вал» по блокам, калиброванная по реальным машинам (уровень облика).

Зачем. Критерий владельца 15.11.2026 «КПД на тонну»: для типоразмера с фиксированной мощностью на валу (стык пакета)
считаются КПД и масса агрегата-заменителя - двигатель + камера + теплообменники + корпус и рама модуля; генератор,
редуктор, вход и выхлоп пакета НЕ входят. Показатели: КПД, масса, удельная мощность кВт/кг, «КПД на тонну» = КПД % /
масса т, фронт Парето «КПД - масса». Масса не должна подыгрывать: блоки калибруются по реальным двигателям.

Что делает модуль.
  1. Блоки массы (функции block_*): колёса и роторы по размерам и материалу (центробежное колесо - коэффициент формы
     по объёму CAD-тел frame3; осевые ступени - диск + лопатки; радиальная турбина; вал), корпуса по диаметру, давлению,
     материалу и способу изготовления (литьё в песок, точное литьё КНР, поковка/сварка, печать LPBF, лист), камера
     по объёму (кольцевая, трубчатая, выносная) - жаровая труба, корпус, форсунки; теплообменники по поверхности и
     стенке (первичная поверхность, пластинчато-ребристый, печатные пластины, печатный TPMS, трубчатый, риформер);
     подшипники (на масле пакета, своя маслосистема, магнитные с электроникой, лепестковые), опоры, крепёж, рама модуля.
  2. Размеры по паспортным параметрам (size_from_passport): расход, степень сжатия, ступени, частоты, температура
     выхлопа -> диаметры, высоты лопаток, длины, давления и температуры по проточной части (простая 0D-термодинамика
     с постоянными свойствами - только для размеров).
  3. Калибровка: масса двигателя = Σ ротор (по размерам, без множителя) + K_практики × Σ неподвижная часть
     (корпуса, аппараты, камера, опоры, крепёж и всё, чего блоки не видят: обвязка, коробка приводов, трубы).
     K - один параметр на практику («промышленная» - Solar; «авиационная» - GE LM, SGT-A05), МНК в логарифмах;
     проверка - исключение по одной машине (LOO), сравнение с наивной степенной зависимостью от мощности.
     v2, шаг 6: масса машин калибровки - двигатель без рамы («Gas Turbine Assembly»), Taurus 70 - по фунтам (A_BASIS
     k_cal); wall_rule_coupling - согласованная чувствительность к правилу стенки (сдвиг правила + перекалибровка K).
  4. evaluate(geom) - масса концепции с полосой неопределённости, кВт/кг, КПД на тонну; pareto_front - фронт.

Запуск:  python3 mass_model.py            -> mass_calibration.json (калибровка, проверки, примеры KV-3)
         python3 -m pytest -q test_mass_model.py
Все коэффициенты, кроме взятых из расчётов трека (frame3, organic) и источников mass_db.json, - оценка (поле basis).
"""
import copy
import datetime
import hashlib
import json
import math
import os
import sys

import numpy as np
from scipy.optimize import minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
PROCESS = os.path.dirname(HERE)
GTU = os.path.dirname(PROCESS)
REPO = os.path.abspath(os.path.join(GTU, "..", ".."))
FUNNEL = os.path.join(GTU, "funnel")
if FUNNEL not in sys.path:
    sys.path.append(FUNNEL)
import make_model as MK  # noqa: E402  (только таблица плотностей MAT; файл не меняется)

DATE = "2026-11-15"
DB_FILE = os.path.join(HERE, "mass_db.json")
OUT_FILE = os.path.join(HERE, "mass_calibration.json")
F_FRAME3_POINT = os.path.join(GTU, "frame3", "frame3_point_results.json")
F_FRAME3_GEOM = os.path.join(GTU, "frame3", "frame3_geom_results.json")
F_CYCLES = os.path.join(GTU, "organic", "cycles", "cycles_results.json")
F_FLEET = os.path.join(GTU, "fleet")
G0 = 9.80665

# =========================================================================== материалы
# плотности: из funnel/make_model.MAT (одна точка правды трека) + недостающие (справочные значения, оценка)
RHO = {k: MK.MAT[k]["rho"] for k in ("Ti64", "Al", "K418", "IN718", "HastX", "IN625", "steel", "SC", "CM247LC", "Haynes282")}
RHO_BASIS = {k: f"funnel/make_model.MAT['{k}'].rho" for k in RHO}
for _k, _v, _b in (("NodIron", 7100.0, "чугун с шаровидным графитом (корпуса Solar - 'Nodular Iron', TPS); 7100 - справочное, оценка"),
                   ("SS410", 7740.0, "нерж. 410 (корпус камеры Solar - '410 Stainless Steel', TPS); 7740 - справочное, оценка"),
                   ("SS347", 7960.0, "нерж. 347 (фольга рекуператора первичной поверхности, Mercury 50 - по выдержке поиска); 7960 - справочное, оценка"),
                   ("IN800", 7940.0, "Incoloy 800 (трубы риформера); 7940 - справочное, оценка"),
                   ("SiFe", 7650.0, "электротехническая сталь (магнитные подшипники); 7650 - справочное, оценка")):
    RHO[_k] = _v
    RHO_BASIS[_k] = _b

# допускаемое окружное напряжение стенки корпуса, МПа, от температуры металла (кусочно-линейно) - ОЦЕНКА:
# примерно треть предела текучести или предел ползучести на 1e5 ч по памяти; уточняется прочностью (CalculiX) позже
ALLOW = {
    "NodIron": [(20, 100.0), (350, 100.0), (450, 40.0)],
    "steel": [(20, 140.0), (400, 140.0), (500, 80.0), (550, 40.0)],
    "SS410": [(20, 120.0), (450, 120.0), (550, 60.0)],
    "Ti64": [(20, 250.0), (300, 250.0), (400, 180.0), (450, 120.0)],
    "Al": [(20, 80.0), (150, 80.0), (200, 40.0)],
    "IN718": [(20, 300.0), (650, 300.0), (700, 150.0), (750, 60.0)],
    "HastX": [(20, 120.0), (700, 120.0), (850, 60.0), (900, 30.0)],
    "IN625": [(20, 140.0), (650, 140.0), (800, 60.0), (900, 25.0)],
    "K418": [(20, 200.0), (750, 200.0), (850, 120.0), (950, 60.0)],
}


# v2.1 (04.12.2026): каталог материалов (routes/gtu/materials/materials_catalog.json; make_model.MAT_V21). Каждая правка - своим
# ключом V21_FIXES (по умолчанию включены; все выключены - числа v2). Калибровка K (mass_calibration.json) записана при выключенных
# правках v2.1; машины калибровки (практики industrial и aero без набора способа) правки не трогают - K и LOO те же при всех
# включённых и всех выключенных (industrial 2,8127, aero 1,0091; test_v21_calibration_k_unchanged), пересчёт не нужен.
V21_FIXES = dict(
    rho_single=True,        # плотность - одна точка правды make_model.rho (MAT; при V21_MAT['rho'] - каталог MAT_V21), таблица RHO - запасная
    allow=True,             # допускаемые напряжения стенок по каталогу (ALLOW_V21): HX 39 МПа при 850 °C, ВЧШГ 70 МПа до 343 °C, WCB, WC6, ...
    cast_invest_cold=True,  # холодный корпус точного литья из Al - только при металле <= 150 °C (литой Al), выше - литая сталь WCB
    trad_plus=True,         # «традиционная+» (литьё в песок): тёплый корпус WCB (<= 425 °C), корпус турбины WC6 (<= 550), корпус камеры
                            # KV-1 - WCB (T2 250-310 °C), выхлопной диффузор - SiMo при газе выше 510 °C (ВЧШГ - до 510, н/п)
    # ---- ревью 04.12.2026 (только концепции с набором способа spec['process']; машины калибровки не трогаются - K тот же)
    case_limit=True,        # предел материала корпуса по температуре (CASE_T_MAX_V21): литая WCB выше 425 °C -> WC6; диффузор ВЧШГ выше
                            # 510 °C -> SiMo, SiMo выше 650 °C -> 1.4848 / HK40 (литьё, без давления) во всех наборах, и в tc_practice;
                            # металл выше предела материала (за последней точкой ALLOW_V21, 410 выше 475 °C) - пометка строки T_over
    comb_cast_wc6=True,     # корпус камеры литьём в песок из 410 (литой CA15 - уровень C каталога, прецедента нет) -> WC6 (кроме
                            # TRAD_PLUS_COMB_WCB - там WCB)
)
# точки (T °C, σ МПа); статусы - каталог (оценка или н/п, по памяти ASME); за последней точкой - не выше прежней таблицы (ниже не
# становится легче, чем v2); WC6 ниже 500 °C - 75 МПа (нижняя граница каталога при 500, данных ниже нет - консервативно)
ALLOW_V21 = {
    "HastX": [(20, 120.0), (700, 120.0), (850, 39.0), (900, 24.0)],          # оценка: LMP 30 000 ч (было 60 / 30 - неконсервативно)
    "NodIron": [(20, 70.0), (343, 70.0)],                                     # выше 343 °C - только детали без давления (каталог)
    "WCB": [(20, 110.4), (370, 100.8), (400, 81.6), (425, 66.4)],             # н/п: (20,138)(370,126)(400,102)(425,83) × 0,8 по памяти ASME
    "WC6": [(500, 75.0), (550, 38.0)],                                        # н/п: нижние границы 75-85 и 38-45
    "HK40case": [(20, 120.0), (700, 45.0), (800, 20.0), (900, 8.0), (1000, 3.0)],   # оценка; Δp <= 2-3 бар (правило в модели массы нет)
}
# ревью 04.12.2026: точки Ni-resist D-5S и кованого IN718 убраны - ни один набор способа их не выбирал (роли улитки СТ в модели нет;
# IN718 корпусов - практика aero и печать, обе в калибровке K / печатный сплав). 1.4848 / HK40 - диффузор при газе выше 650 °C (case_limit)
ALLOW_V21_STATUS = dict(HastX="оценка", NodIron="оценка", WCB="не проверено", WC6="не проверено", HK40case="оценка")
AL_CAST_T_MAX = 150.0       # литой Al (ZL114A / C355): металл <= 150 °C (оценка каталога, make_model.MAT_V21['AlCast'])
COLD_STEEL_V21 = "WCB"      # замена литого Al холодного корпуса выше 150 °C (литая углеродистая сталь, <= 425 °C)
EXH_NODIRON_MAX = 510.0     # газ в выхлопном диффузоре из ВЧШГ, °C (н/п; оценка по температуре выхлопа серийного пакета - каталог)
EXH_SIMO_MAX = 650.0        # газ в диффузоре SiMo без нагрузки, °C (каталог: под нагрузкой 550, без нагрузки 650 - не проверено)
WARM_STEEL_V21 = "WC6"      # литая сталь корпуса выше предела WCB (425 °C)
# предел металла корпуса по материалу, °C (case_limit): под давлением; для диффузора (block_cone, без давления) - DIFF_T_MAX_V21
CASE_T_MAX_V21 = dict(WCB=425.0, WC6=550.0, NodIron=343.0, SS410=475.0, SiMo=550.0, HK40case=700.0)
DIFF_T_MAX_V21 = dict(NodIron=EXH_NODIRON_MAX, SiMo=EXH_SIMO_MAX, HK40case=900.0)
# статусы пределов (каталог; не повышены): WCB, WC6, SS410, SiMo - по памяти ASME / справочникам, источник не цитируется; ВЧШГ 343 -
# предел каталога под давлением; диффузор ВЧШГ 510 - по температуре выхлопа серийного пакета; HK40 - оценка по ALLOW_V21
CASE_T_MAX_V21_STATUS = dict(WCB="не проверено", WC6="не проверено", NodIron="оценка", SS410="не проверено", SiMo="не проверено",
                             HK40case="оценка")
DIFF_T_MAX_V21_STATUS = dict(NodIron="не проверено", SiMo="не проверено", HK40case="оценка")


def rho_mat(mat):
    """плотность, кг/м³: v2.1 (V21_FIXES['rho_single']) - make_model.rho (MAT или каталог MAT_V21), без записи - RHO; выключено -
    таблица RHO (как v2), без записи - make_model.rho"""
    if V21_FIXES["rho_single"]:
        v = MK.rho(mat)
        return RHO[mat] if v is None else v
    v = RHO.get(mat)
    if v is None:
        v = MK.rho(mat)
        if v is None:
            raise KeyError(mat)
    return v


def sigma_allow(mat, T_C):
    """допускаемое напряжение, Па (оценка; таблица ALLOW; v2.1 - ALLOW_V21, за последней точкой - не выше прежней таблицы)"""
    pts = ALLOW.get(mat) or ALLOW["steel"]
    T = [p[0] for p in pts]
    s = [p[1] for p in pts]
    old = 1e6 * float(np.interp(T_C, T, s))
    if V21_FIXES["allow"] and mat in ALLOW_V21:
        p2 = ALLOW_V21[mat]
        new = 1e6 * float(np.interp(T_C, [p[0] for p in p2], [p[1] for p in p2]))
        return min(new, old) if T_C > p2[-1][0] else new
    return old


def case_mat(pair, T_C):
    """материал и способ корпуса роли (pair) при температуре металла T_C: v2.1 cast_invest_cold - литой Al выше 150 °C -> WCB;
    case_limit - WCB выше 425 °C -> WC6"""
    mat, proc = pair
    if V21_FIXES["cast_invest_cold"] and mat == "Al" and T_C > AL_CAST_T_MAX:
        mat = COLD_STEEL_V21
    return case_lim((mat, proc), T_C)


def case_lim(pair, T_C):
    """ревью 04.12.2026 (V21_FIXES['case_limit']): литая WCB выше своего предела (425 °C) -> WC6; выключено - pair без изменений"""
    mat, proc = pair
    if V21_FIXES["case_limit"] and mat == "WCB" and T_C > CASE_T_MAX_V21["WCB"]:
        return WARM_STEEL_V21, proc
    return mat, proc


def _t_over(mat, T_C, table):
    """предел материала превышен (case_limit): число предела или None; выключено - None"""
    lim = table.get(mat) if V21_FIXES["case_limit"] else None
    return lim if (lim is not None and T_C > lim) else None


# способ изготовления корпуса: наименьшая стенка t_min, стенка по жёсткости/литейности k_D·D, множитель фланцев и рёбер
# (оценка; литьё в песок - толстая стенка крупных отливок; точное литьё КНР; поковка/сварка - авиационные кольца;
#  печать LPBF - тонкая стенка с рёбрами, фланцы заодно; лист - кожухи и газоходы)
PROC = {
    "cast_sand": dict(t_min=0.010, k_D=0.015, k_flange=1.35, name="литьё в песок"),
    "cast_invest": dict(t_min=0.004, k_D=0.008, k_flange=1.25, name="точное литьё (КНР)"),
    "forged_fab": dict(t_min=0.003, k_D=0.006, k_flange=1.30, name="поковка, сварка (авиационная)"),
    "lpbf": dict(t_min=0.002, k_D=0.005, k_flange=1.10, name="печать LPBF"),
    "sheet": dict(t_min=0.0015, k_D=0.003, k_flange=1.15, name="лист"),
}
PROC_BASIS = "оценка: t = max(t_min, k_D·D, p·D/(2σ_доп)); масса оболочки = π·D·L·t·ρ·k_flange"

# =========================================================================== допущения (оценка, если не указано иное)
A = dict(
    cp_a=1005.0, g_a=1.4, R_a=287.05, cp_g=1150.0, g_g=1.333, R_g=287.0, T0=288.15, p0=101325.0,
    eta_pc={"industrial": 0.88, "aero": 0.90}, eta_pt=0.88, eta_cf=0.84,
    dp_comb=0.04, p_exh_k=1.03,
    G_sp={"industrial": 185.0, "aero": 200.0}, htr1=0.50, htr_hp=0.60,
    U_tip_c={"industrial": 380.0, "aero": 420.0},
    c0_c=0.012, kc_c=0.30, Lst_c=2.2,
    c0_t=0.020, kc_t=0.35, Lst_t=2.0, h_Dm_max=0.30,
    psi_t={"industrial": 1.6, "aero": 1.8}, phi_t=0.55,
    lam_cf=0.68, phi_cf=0.085, nu_rt=0.70,
    sig_c=1.3, karea_c=0.056, taper_c=0.85, datt_c=0.5,
    sig_t=1.5, karea_t=0.15, karea_t_lp=0.08, hD_karea=(0.10, 0.25), taper_t=0.80, datt_t=0.84,
    U_ref_disk=420.0, fU_min=0.2,
    cax_c=0.8, w_rim_cax=1.15, att_fill=0.52,
    a_disk=None, b_disk=None,
    k_vane=1.2, k_ngv=1.5,
    k_cf_single=None, k_cf_double=None, k_bore=0.95,
    k_rt=0.099, k_cf_dif=0.03, k_rt_noz=0.02,
    shaft_d=0.15, shaft_fill=0.5,
    U_ref={"annular": 10.0, "can": 12.0, "silo": 8.0}, LH_annular=3.0, LD_can=3.0, H_liner=0.7,
    t_liner={"sheet": 0.0015, "lpbf": 0.0012}, k_liner=1.6, k_tp=0.3,
    m_inj={"industrial": 4.0, "aero": 2.5},
    k_frame_bh=3.0, k_fastener=0.02, m_pipe_bearing=15.0,
    T_case_hot_C=450.0,
    amb_p=0.4e6, amb_margin=3.0, amb_axial=4.0, amb_ctrl_kg=30.0, amb_backup_kg=3.0,
    foil_kg=2.0, foil_rotor_max_kg=150.0,
    oil_own_base=120.0, oil_own_per_kW=0.015,
    cradle_k=0.08, cradle_per_m=60.0,
    # v2 (03.12.2026, model_fixes п. 2): трубы масла по размеру опоры, уплотнения отдельно, обе строки без K (A_BASIS['oil_lines'])
    oil_n_lines=3, oil_k_route=1.5, oil_od_ref=(0.025, 0.050, 0.032), oil_od_min=(0.010, 0.016, 0.012),
    oil_wall=(0.0020, 0.0025, 0.0020), oil_k_fit=1.5,
    seal_n=2, seal_k_len=0.40, seal_k_thk=0.12,
    # v2 (model_fixes п. 7): картридж - 2 стыка крепления газогенератора в корпусе Ø0,5·D (как funnel/parts_model)
    cart_n_joints=2, cart_kD=0.5, cart_k_w=6.0, cart_k_a=2.0,
    # v2 (03.12.2026), гены рычагов упрощения (spec support / oil / hotcase / frame.kind; по умолчанию - как прежде)
    oh_kD=0.6, oil_cast_k_strut=0.5, mono_k_flange=0.25,
    # ревью 04.12.2026: силос сбоку - вдоль оси двигателя и рамы его след 1,1·D камеры (A_BASIS['silo'])
    silo_kD_foot=1.1,
)
A_BASIS = {
    "thermo": "постоянные cp, γ; КПД политропный компрессора 0,88 / 0,90, турбины 0,88 - оценка (только для размеров проточной части)",
    "G_sp": "удельный расход на входе осевого компрессора 185 / 200 кг/(с·м²), втулочное отношение 0,50 (ВД 0,60) - оценка",
    "U_tip_c": "окружная скорость на периферии первой ступени, если частота не дана, 380 / 420 м/с - оценка",
    "blades": "лопатки: хорда c = 12 мм + 0,30 h (компрессор) / 20 мм + 0,35 h (турбина), длина ступени 2,2 / 2,0 c - оценка; "
              "венец V = π·Dm·σ·k_пл·c·h·сужение: турбина σ 1,5, k_пл 0,15, сужение 0,80 (frame3_fea: шаг по Цвейфелю 0,826 c_a, "
              "turb_k_area 0,15, сужение 0,7/0,6/0,4); компрессор σ 1,3, k_пл 0,056 (t/c 0,08 × 0,7), сужение 0,85 - оценка",
    "disks": "диск осевой ступени: m_диска = a·ρ·D_жив³ + b·m_обода (обод = лопатки + замки: кольцо π·D_обода·1,15 c_a·d_зам·0,52, "
             "d_зам 0,84 c турбина / 0,5 c компрессор; D_жив = Dm - h - 2 d_зам); a, b - МНК по трём дискам турбины KV-3, "
             "рассчитанным на прочность (frame3_fea_results.json → parts.turbN.profile, rim_mass_kg; U_m 420 м/с); для компрессора те же a, b - оценка",
    "disk_U": "диск и замки масштабируются по напряжениям от вращения: × max(0,2; (U_m/420 м/с)²) (σ ∝ ρU²; 420 м/с - средняя скорость "
              "турбины KV-3, на которой посчитаны диски frame3_fea) - оценка; лопатки турбины тоньше при длинном пере: k_пл 0,15 при h/Dm ≤ 0,10 "
              "-> 0,08 при h/Dm ≥ 0,25 (лопатки НД/силовой турбины) - оценка",
    "h_Dm_max": "высота лопатки последней ступени не больше 0,30 Dm: если по ψ выходит больше, диаметр растёт по расходу (тихоходные силовые турбины) - оценка",
    "k_cf": "центробежное колесо m = k·ρ·D2³: k по объёму CAD-тел frame3 (frame3_geom_results.json → stages.stageN.solid.volume_m3 / D2³): одностороннее - ступень 2, двустороннее - ступень 1; без отверстия; с отверстием ×0,95 (оценка)",
    "k_rt": "радиальная турбина m = 0,099·ρ·D³ (0,0825·1,2 - gtu_explore.finalize), аппарат 0,02·ρ·D³ (funnel_space.derive) - оценка",
    "turbine": "коэффициент нагрузки ψ = Δh/U² 1,6 / 1,8, расхода φ = c_a/U 0,55, U/C0 радиальной 0,70 - оценка",
    "centrifugal": "коэффициент работы λ = w/U2² 0,68 (frame3: 0,648 и 0,716 - среднее), оптимальный φ = 0,085 (funnel_space.PHI_OPT['Ц']); осевая длина 0,30 D2 (одност.) / 0,65 D2 (двуст.) - по frame3; корпус ступени 1,45 D2 - оценка",
    "combustor": "площадь отсчёта A = G/(ρ3·U_ref), U_ref 10 (кольцевая) / 12 (трубчатая) / 8 (выносная) м/с; жаровая труба высотой 0,7 H, длиной 3 H; стенка 1,5 мм (лист) / 1,2 мм (печать), ×1,6 на фронтовое устройство и кольца; форсунка 4 / 2,5 кг; переходные патрубки 0,3 массы труб - оценка",
    "frames": "опоры подшипников (кольцо, стойки, ступица): 3·ρ·D²·t·k_фланца на опору при местном диаметре корпуса, t - стенка способа "
              "изготовления; крепёж 2 % неподвижной части; трубы масла 15 кг на подшипник - оценка",
    "case_hot": "металл корпуса турбины 450 °C (охлаждаемый/теплоизолированный) - оценка",
    "amb": "магнитный подшипник: удельная несущая способность 0,4 МПа на проекцию (B²/2μ0 при 1,0-1,2 Тл = 0,40-0,57 МПа × геометрия), запас 3 по весу ротора, осевой - 4 веса ротора; статор 2,2 D; контроллер 30 кг (funnel_space.derive), страховочные подшипники 3 кг - оценка",
    "foil": "лепестковый газовый подшипник 2 кг; опыт - роторы до 150 кг (оценка, не проверено)",
    "inlet_frame_cf": "у центробежной машины входной корпус 0,9 D2, передняя опора 0,6 D2 (у глаза колеса) - оценка",
    "cradle": "рама модуля: 0,08 опираемой массы + 60 кг на метр длины, сталь - оценка (без калибровки: рамы двигателей в открытых данных не отделены от рам пакетов); "
              "масса двигателя для сравнения с паспортом (Taurus 60 «Gas Turbine Assembly» 3290 кг, TPS стр. 9) - engine_full_kg, без рамы",
    "oil_lines": "v2 (03.12.2026): трубы масла на каждую опору (картер) - подвод, слив, суфлёр (3 линии); длина трассы 1,5 D опоры (0,5 D по "
                 "стойке от корпуса до подшипника + 1,0 D снаружи по корпусу до коллектора); наружный диаметр линий при D опоры 1 м - 25 / 50 / "
                 "32 мм (стенка 2,0 / 2,5 / 2,0 мм), растёт пропорционально D (расход масла ∝ потерям в подшипниках ∝ d_вала², скорость в трубе "
                 "постоянна), не меньше 10 / 16 / 12 мм; арматура, кронштейны и фитинги ×1,5; сталь - оценка. Заменяет прежние 15 кг на "
                 "подшипник без источника (×K = 41,8 кг): строка не зависела от размера машины (levers_plan.json, model_fixes п. 2)",
    "seals": "v2: уплотнения масляных опор - 2 на опору (лабиринт или графитовое кольцо с обоймой), кольцо по валу: длина 0,40 d, толщина "
             "0,12 d (d - диаметр вала у опоры), сталь - оценка",
    "oil_K": "v2, решение по K: трубы масла и уплотнения - явные строки группы «bearings» без множителя K. Основания: (1) K по своему "
             "определению уже включает всё, чего блоки не видят, в том числе внешнюю обвязку («трубы» в описании K) - умножение явной "
             "строки на K считает ту же обвязку второй раз; (2) строки магнитных и лепестковых подшипников - тоже без K, и сравнение типов "
             "подшипников определяют явные массы, а не K × константа без источника; (3) калибровка K учитывает эти строки как известную "
             "часть массы машин калибровки (m = ротор + K·неподвижная + трубы и уплотнения), поэтому сумма по машинам калибровки не "
             "подыгрывает",
    "cartridge": "v2 (model_fixes п. 7): «картридж» - газогенератор вынимается целиком: 2 стыка крепления в корпусе Ø0,5·D_корпуса "
                 "(как funnel/parts_model: «картридж: 2 стыка крепления в корпусе Ø0,5·D»), на стык - пара фланцев шириной 6 t и толщиной "
                 "2 t (t - стенка корпуса способа изготовления на этом диаметре, mass_model.wall_t), группа static (× K, как фланцы прочих "
                 "корпусов) - оценка. «Разъём» - опорная практика калибровки (корпуса Solar с горизонтальным разъёмом, ротор вынимается "
                 "отдельно): его фланцы уже внутри K, отдельной строки нет. «Оболочка» - без изменений",
    "silo": "v2 (model_fixes п. 11): выносная камера (силос) стоит сбоку двигателя - её длина в длину двигателя не входит; корпус силоса - "
            "из набора способа изготовления концепции (как у кольцевой камеры, п. 1). Ревью 04.12.2026: длина 0 - нижняя граница "
            "(рама не учитывала место под камерой сбоку, переходного корпуса к турбине в строках нет) - вдоль оси берётся след камеры "
            "silo_kD_foot 1,1·D камеры (не больше её длины), оценка; переходный корпус (улитка) к турбине по-прежнему не считается",
    "exh": "v2, решение владельца 03.12.2026 «Считать оба варианта»: exh='own' - свой выхлопной диффузор (как прежде); exh='pkg' - "
           "диффузор пакета остаётся: строка диффузора и его длина (рама короче) уходят из массы агрегата; вариант помечается "
           "«нужны размеры пакета» (вход и длина пакетного диффузора - запрос заказчику). КПД считается при том же противодавлении "
           "выхлопа (блоки, p_exh 1,02): это верхняя граница, пока не известна геометрия входа пакетного диффузора. Ревью "
           "04.12.2026: в отбор идёт нижняя граница - масса диффузора снимается без доли K (exh_pkg_lower: K отвечает и за невидимую "
           "блокам обвязку, которая с диффузором не уходит; строка «доля K диффузора, остающаяся» без K), КПД - без восстановления "
           "выходного напора последней турбины (blocks.evaluator EXH_PKG_LOSS_F 0,8); верхняя граница (× K, то же противодавление) - "
           "exh_alt / pkg_hi",
    "overhung": "v2, ген support (levers_plan ranked[4]): консольная турбина газогенератора - задняя опора газогенератора переносится "
                "за последнее колесо компрессора, её местный диаметр 0,6 D2 последней центробежной ступени (у втулки колеса) вместо "
                "1,15 D турбины; опора силовой турбины остаётся. Разбор: 5805 при 1,45 D2 / D2 / 0,6 D2 - 10,18 / 10,28 / 10,41 %/т; "
                "взято 0,6 D2 - оценка, нужна роторная динамика (calculix-rotor, диаграмма Кэмпбелла)",
    "oil_cast": "v2, ген oil (ranked[3]): масляные каналы передней (холодной) опоры отлиты в корпусе опоры и стойке - трубы этой опоры "
                "(подвод, слив, суфлёр по стойке и снаружи по корпусу) уходят; вместо них - стенки каналов по длине стойки 0,5 D опоры "
                "(металл стенок труб без арматуры ×1,5), группа «bearings» без K, как трубы (A_BASIS oil_K) - оценка. Горячие опоры "
                "(за турбинами) каналов не получают",
    "mono": "v2, ген hotcase (ranked[8]): наружный корпус кольцевой камеры и корпус турбины газогенератора - одна стальная отливка "
            "(сопловой аппарат остаётся отдельной деталью): из припуска на фланцы k_flange двух корпусов (4 фланца) уходит один "
            "фланец стыка - 1/4 припуска пары - оценка",
    "k_cal": "v2, шаг 6 (04.12.2026, model_fixes п. 14): K промышленной практики калибруется по массе двигателя без рамы - строка "
             "паспорта 'Gas Turbine Assembly' (двигатель с камерой, без пускового устройства, рамы и маслосистемы пакета): Taurus 60 "
             "3290 кг (TPS60CSMD/309), Taurus 70 5107 кг (TPS70CSMD/309, таблица 1: '5630 kg (11,260 lb)' - кг и фунты расходятся; принято "
             "по фунтам, mass_db.json engines[taurus70_md].mass_choice: в таблицах Solar основная единица - фунты, все прочие строки той "
             "же таблицы и документы того же шаблона пересчитаны 0,4536, а 5630 = 11 260 / 2), Titan 250 19 050 кг (как было). Модель "
             "двигателя - ротор + K·неподвижная + трубы и уплотнения (без рамы и теплообменников). Согласование с правилом стенки "
             "k_D·D: K и стенки литья в песок у машин калибровки почти вырождены (стенку задаёт k_D·D у большей части неподвижной "
             "массы - доли в calibration.wall_rule_coupling.governing_share), поэтому "
             "K пересчитывается при любой правке PROC (тест test_written_calibration_is_current), а влияние правила стенки на "
             "концепции считается с перекалиброванным K (calibration.wall_rule_coupling); второй параметр (t_min или k_D песка) "
             "вместе с K по трём машинам уходит в нефизичные значения - не принят",
    "paws": "v2, ген mount (ranked[5]): двигатель стоит лапами на штатных точках пакета без своей рамы модуля: вместо рамы "
            "(0,08 опираемой массы + 60 кг на метр) - лапы 0,08 опираемой массы (frame8 разбора) - оценка; точки опор пакета во флоте "
            "не заданы (Plug&Play «опоры и рама» - «нет данных»)",
}

# v2 (03.12.2026): исправления модели по плану рычагов упрощения (levers_plan.json, model_fixes). Каждое - своим ключом, чтобы
# пересчитать «было -> стало» по одному (правило «сумма прячет потерю»); по умолчанию все включены. Выключение одного - только
# для замеров: калибровку K при этом пересчитывать тем же кодом (calibrate), mass_calibration.json записан со всеми включёнными.
V2_FIXES = dict(
    comb_case_process=True,   # п. 1: корпус и жаровая труба камеры - из набора способа концепции (PROCESS_SETS), а не практики
    oil_lines=True,           # п. 2: трубы масла по размеру опоры, уплотнения отдельно, без K (A_BASIS oil_lines, seals, oil_K)
    cartridge=True,           # п. 7: картридж - фланцы 2 стыков крепления газогенератора (A_BASIS cartridge)
    silo_no_length=True,      # п. 11: длина силоса не входит в длину двигателя (A_BASIS silo)
    taurus70_lb=True,         # п. 14 (шаг 6): Taurus 70 в калибровке K - по фунтам 5107 кг, а не напечатанные 5630 кг (A_BASIS k_cal)
    silo_footprint=True,      # ревью 04.12.2026: силос сбоку - в длину двигателя и рамы входит след камеры A silo_kD_foot·D (было 0)
    exh_pkg_lower=True,       # ревью 04.12.2026: пакетный диффузор - масса диффузора снимается без доли K (нижняя граница, A_BASIS exh)
)


def _k_cf_from_frame3():
    """коэффициенты формы центробежного колеса по объёмам CAD-тел frame3: k = V / D2³ (одностороннее - ступень 2,
    двустороннее - ступень 1); если файла нет - 0,069 / 0,118 (те же числа, записанные 15.11.2026)"""
    try:
        g = json.load(open(F_FRAME3_GEOM))
        p = json.load(open(F_FRAME3_POINT))
        out = {}
        for key, st in (("double", "stage1"), ("single", "stage2")):
            V = g["stages"][st]["solid"]["volume_m3"]
            D2 = p[st]["D2_m"]
            out[key] = dict(k=V / D2 ** 3, V=V, D2=D2, sides=g["stages"][st]["solid"]["sides"], r_bore=g["stages"][st]["solid"]["r_bore"])
        return out
    except (OSError, KeyError, ValueError):
        return {"double": dict(k=0.1176, V=None, D2=None), "single": dict(k=0.0690, V=None, D2=None)}


F_FRAME3_FEA = os.path.join(GTU, "frame3", "frame3_fea_results.json")


def _disk_from_frame3_fea():
    """a, b модели диска по трём дискам турбины KV-3 из frame3_fea (МНК без свободного члена):
    m_диска = a·ρ·D_жив³ + b·m_обода; m_диска = ρ·∫2πr·t(r)dr (профиль parts.turbN.profile), m_обода = rim_mass_kg,
    D_жив = 2·r_live_rim. Если файла нет - a 0,0719, b 1,13 (те же числа, посчитанные 15.11.2026)"""
    try:
        d = json.load(open(F_FRAME3_FEA))
        X, y, rows = [], [], []
        for k in ("turb1", "turb2", "turb3"):
            part = d["parts"][k]
            r = np.array(part["profile"]["r"])
            t = np.array(part["profile"]["t"])
            rho = 7916.0 if "713" in str(part["material"]) else 8190.0
            m_d = rho * float(np.trapezoid(2 * np.pi * r * t, r))
            m_rim = part["geometry"]["rim_mass_kg"]
            Dl = 2 * part["geometry"]["r_live_rim_m"]
            X.append([rho * Dl ** 3, m_rim])
            y.append(m_d)
            rows.append(dict(part=k, disk_kg=round(m_d, 2), rim_kg=round(m_rim, 2), D_live=round(Dl, 4), rho=rho))
        (a, b), *_ = np.linalg.lstsq(np.array(X), np.array(y), rcond=None)
        pred = np.array(X) @ np.array([a, b])
        for rw, pp in zip(rows, pred):
            rw["fit_kg"] = round(float(pp), 2)
        return dict(a=float(a), b=float(b), rows=rows, rho_basis="IN-713C 7916 (platform/fea/materials.json)")
    except (OSError, KeyError, ValueError):
        return dict(a=0.0719, b=1.13, rows=None)


DISK = _disk_from_frame3_fea()
A["a_disk"] = DISK["a"]
A["b_disk"] = DISK["b"]
K_CF = _k_cf_from_frame3()
A["k_cf_single"] = K_CF["single"]["k"]
A["k_cf_double"] = K_CF["double"]["k"]

PRACTICE = {
    "industrial": dict(
        name="промышленная (литые корпуса, тяжёлые диски; Solar)",
        cold=("NodIron", "cast_sand"), warm=("steel", "cast_sand"), comb_case=("SS410", "cast_sand"),
        hot_case=("steel", "cast_sand"), diffuser=("NodIron", "cast_sand"), inlet=("NodIron", "cast_sand"),
        comp_rotor="steel", turb_rotor="IN718", liner=("HastX", "sheet"), vanes_c="steel", vanes_t="K418",
        include_inlet=True, include_diffuser=True),
    "aero": dict(
        name="авиационная (кованые и сварные корпуса из Ti и Ni, лёгкие диски; GE LM, SGT-A05)",
        cold=("Ti64", "forged_fab"), warm=("IN718", "forged_fab"), comb_case=("IN718", "forged_fab"),
        hot_case=("IN718", "forged_fab"), diffuser=("IN718", "sheet"), inlet=("Ti64", "forged_fab"),
        comp_rotor="Ti64", turb_rotor="IN718", liner=("HastX", "sheet"), vanes_c="Ti64", vanes_t="K418",
        include_inlet=False, include_diffuser=False),
}

# способ изготовления неподвижной части концепции (замена материалов и способа во всех корпусах практики): материалы печати LPBF -
# Ti64, IN718, IN625 (печатаемые сплавы - funnel/make_model.MAT['print']); точное литьё КНР - литая сталь ZG и ZL114A (навык casting-spec)
PROCESS_SETS = {
    "cast_sand": None,
    "cast_invest": dict(cold=("Al", "cast_invest"), warm=("steel", "cast_invest"), comb_case=("steel", "cast_invest"),
                        hot_case=("steel", "cast_invest"), diffuser=("steel", "cast_invest"), inlet=("Al", "cast_invest")),
    "lpbf": dict(cold=("Ti64", "lpbf"), warm=("IN718", "lpbf"), comb_case=("IN718", "lpbf"), hot_case=("IN718", "lpbf"),
                 diffuser=("IN625", "lpbf"), inlet=("Ti64", "lpbf"), liner=("HastX", "lpbf")),
    # v2.1: «ТК-практика» (process_space MAKE) - корпус компрессора ВЧШГ (литьё в песок), тёплый корпус WCB, корпуса камеры и турбины
    # WC6 (под давлением p3/p4: 1.4848, SiMo и Ni-resist D-5S - только улитка силовой турбины при Δp <= 2-3 бар, роли в модели нет),
    # диффузор ВЧШГ, жаровая труба - лист Hastelloy X (каталог, план встраивания п. 3)
    "tc_practice": dict(cold=("NodIron", "cast_sand"), warm=("WCB", "cast_sand"), comb_case=("WC6", "cast_sand"),
                        hot_case=("WC6", "cast_sand"), diffuser=("NodIron", "cast_sand"), inlet=("NodIron", "cast_sand"),
                        liner=("HastX", "sheet")),
}


# v2.1 «традиционная+» (V21_FIXES['trad_plus']): правка набора practice industrial по ролям для концепций с литьём в песок
TRAD_PLUS = dict(warm=("WCB", "cast_sand"), hot_case=("WC6", "cast_sand"))
TRAD_PLUS_COMB_WCB = ("KV-1",)      # корпус камеры SS410 -> WCB только у KV-1 (план: SS410 - KV-3 / KV-6; прочие KV - открытый вопрос)

GROUPS = ("rotor", "static", "hx", "bearings", "frame")
GROUP_NAMES = {"rotor": "ротор (по размерам, без множителя)", "static": "неподвижная часть (× K практики)",
               "hx": "теплообменники (свои множители, полоса)",
               "bearings": "подшипники и их обвязка без K: трубы масла и уплотнения (v2), магнитные с электроникой, лепестковые",
               "frame": "рама модуля (оценка)"}


# =========================================================================== блоки массы
def _row(name, group, mass, basis, **detail):
    return dict(name=name, group=group, mass_kg=float(mass), basis=basis, detail=detail)


def wall_t(D, p_bar, T_C, mat, process):
    """толщина стенки оболочки, м: max(t_min, k_D·D, p·D/(2σ)) (оценка; PROC, ALLOW)"""
    pr = PROC[process]
    dp = max(p_bar - 1.013, 0.0) * 1e5
    return max(pr["t_min"], pr["k_D"] * D, dp * D / (2.0 * sigma_allow(mat, T_C)))


def block_shell(name, D, L, p_bar=1.013, T_C=20.0, mat="steel", process="cast_sand", group="static"):
    t = wall_t(D, p_bar, T_C, mat, process)
    m = math.pi * D * L * t * rho_mat(mat) * PROC[process]["k_flange"]
    over = _t_over(mat, T_C, CASE_T_MAX_V21) if p_bar > 1.1 else None
    return _row(name, group, m, PROC_BASIS, D=round(D, 4), L=round(L, 4), t_mm=round(t * 1e3, 2), p_bar=round(p_bar, 2),
                T_C=round(T_C), mat=mat, process=process,
                **(dict(T_over=over, T_over_status=CASE_T_MAX_V21_STATUS.get(mat)) if over else {}))


def block_cone(name, D1, D2, L, p_bar=1.013, T_C=20.0, mat="steel", process="cast_sand"):
    Dm = 0.5 * (D1 + D2)
    s = math.hypot(L, 0.5 * abs(D2 - D1))
    t = wall_t(max(D1, D2), p_bar, T_C, mat, process)
    m = math.pi * Dm * s * t * rho_mat(mat) * PROC[process]["k_flange"]
    over = _t_over(mat, T_C, DIFF_T_MAX_V21 if p_bar <= 1.1 else CASE_T_MAX_V21)
    st = (DIFF_T_MAX_V21_STATUS if p_bar <= 1.1 else CASE_T_MAX_V21_STATUS).get(mat)
    return _row(name, "static", m, PROC_BASIS + " (конус)", D1=round(D1, 4), D2=round(D2, 4), L=round(L, 4),
                t_mm=round(t * 1e3, 2), mat=mat, process=process, **(dict(T_over=over, T_over_status=st) if over else {}))


def block_wheel_cf(name, D2, mat="Ti64", sides=1, bore=False):
    k = A["k_cf_double"] if sides == 2 else A["k_cf_single"]
    m = k * rho_mat(mat) * D2 ** 3 * (A["k_bore"] if bore else 1.0)
    return _row(name, "rotor", m, A_BASIS["k_cf"], D2=round(D2, 4), k=round(k, 4), sides=sides, mat=mat, bore=bore)


def block_wheel_rt(name, D, mat="K418"):
    return _row(name, "rotor", A["k_rt"] * rho_mat(mat) * D ** 3, A_BASIS["k_rt"], D=round(D, 4), mat=mat)


def _stage_parts(Dm, h, c, rho, kind, U=None):
    """одна осевая ступень: (масса лопаток, масса замков, масса диска, D_жив) - модель A_BASIS['blades'], ['disks'], ['disk_U'];
    U - средняя окружная скорость, м/с (None - как у дисков frame3_fea)"""
    t = kind != "comp"
    if t:
        ka = float(np.interp(h / Dm, A["hD_karea"], (A["karea_t"], A["karea_t_lp"])))
        sig, tap, datt = A["sig_t"], A["taper_t"], A["datt_t"]
    else:
        sig, ka, tap, datt = A["sig_c"], A["karea_c"], A["taper_c"], A["datt_c"]
    fU = 1.0 if U is None else max(A["fU_min"], (U / A["U_ref_disk"]) ** 2)
    m_bl = rho * math.pi * Dm * sig * ka * c * h * tap
    D_rim = max(Dm - h, 0.06)
    d_att = datt * c
    m_att = rho * math.pi * D_rim * A["w_rim_cax"] * A["cax_c"] * c * d_att * A["att_fill"] * fU
    D_live = max(D_rim - 2 * d_att, 0.04)
    m_disk = (A["a_disk"] * rho * D_live ** 3 + A["b_disk"] * (m_bl + m_att)) * fU
    return m_bl, m_att, m_disk, D_live


def block_axial_rotor(name, stages, mat, kind="comp"):
    """осевые ступени: лопатки + замки + диск; stages - [dict(Dm, h, c, mat?)]"""
    mb = ma = md = 0.0
    for s in stages:
        b, a, d, _ = _stage_parts(s["Dm"], s["h"], s["c"], rho_mat(s.get("mat", mat)), kind, s.get("U"))
        mb, ma, md = mb + b, ma + a, md + d
    return _row(name, "rotor", mb + ma + md, A_BASIS["disks"] + "; " + A_BASIS["blades"], n=len(stages),
                blades_kg=round(mb, 1), attach_kg=round(ma, 1), disks_kg=round(md, 1), mat=mat, kind=kind)


def block_vanes(name, stages, mat, kind="comp"):
    """направляющие и сопловые аппараты: венец как у лопаток × полки (1,2 компрессор / 1,5 турбина)"""
    k = A["k_vane"] if kind == "comp" else A["k_ngv"]
    m = sum(_stage_parts(s["Dm"], s["h"], s["c"], rho_mat(s.get("mat", mat)), kind)[0] * k for s in stages)
    return _row(name, "static", m, A_BASIS["blades"] + f"; полки ×{k}", n=len(stages), mat=mat, kind=kind)


def block_shaft(name, D, L, mat="steel", fill=None):
    fill = A["shaft_fill"] if fill is None else fill
    return _row(name, "rotor", rho_mat(mat) * math.pi / 4 * D ** 2 * L * fill, "вал: сталь, заполнение 0,5 (полый/стяжка) - оценка",
                D=round(D, 4), L=round(L, 4), mat=mat)


def block_cf_static(name, D2, mat):
    return _row(name, "static", A["k_cf_dif"] * rho_mat(mat) * D2 ** 3, "лопаточный диффузор и обратный канал 0,03·ρ·D2³ - оценка",
                D2=round(D2, 4), mat=mat)


def block_rt_nozzle(name, D, mat="K418"):
    return _row(name, "static", A["k_rt_noz"] * rho_mat(mat) * D ** 3, A_BASIS["k_rt"], D=round(D, 4), mat=mat)


def block_frames(name, Ds, mat="steel", process="cast_sand"):
    """опоры подшипников: на каждую опору 3·ρ·D²·t·k_фланца (Ds - местные диаметры корпуса), t - стенка способа (A_BASIS['frames'])"""
    pr = PROC[process]
    m = sum(A["k_frame_bh"] * rho_mat(mat) * D ** 2 * max(pr["t_min"], pr["k_D"] * D) * pr["k_flange"] for D in Ds)
    return _row(name, "static", m, A_BASIS["frames"], n=len(Ds), D=[round(D, 3) for D in Ds], mat=mat, process=process)


def _mono_hotcase(rows, comb_case, hot_case):
    """v2, ген hotcase (A_BASIS['mono']): строки «камера: наружный корпус» и корпуса турбины газогенератора теряют 1/4 припуска на
    фланцы пары (k_flange способа каждой строки). Без одной из строк (выносная камера) - ValueError: моноблок не строится"""
    rc = next((r for r in rows if r["name"] == "камера: наружный корпус"), None)
    rt = next((r for r in rows if r["name"] in ("турбина газогенератора: корпус", "корпус (улитка) радиальной турбины")), None)
    if rc is None or rt is None:
        raise ValueError("hotcase=mono: нужны наружный корпус кольцевой камеры и корпус турбины газогенератора")
    for r, (_, proc) in ((rc, comb_case), (rt, hot_case)):
        kf = PROC[proc]["k_flange"]
        dm = A["mono_k_flange"] * r["mass_kg"] * (1.0 - 1.0 / kf)
        r["mass_kg"] -= dm
        r["detail"]["mono_minus_kg"] = round(dm, 2)
        r["basis"] = r["basis"] + "; " + A_BASIS["mono"]


def block_combustor(c, practice):
    """камера: c = dict(kind, m_air, p_bar, T_C, D_mean?, n_cans?, n_inj?, liner_process?, case=(mat, process)?, integral?)
    integral=True - корпус камеры заодно с корпусом двигателя (печатная оболочка): отдельного корпуса нет"""
    pr = PRACTICE[practice]
    kind = c.get("kind", "annular")
    rho3 = c["p_bar"] * 1e5 / (A["R_a"] * (c["T_C"] + 273.15))
    Aref = c["m_air"] / (rho3 * A["U_ref"][kind])
    lproc = c.get("liner_process", pr["liner"][1])
    t_l = A["t_liner"]["lpbf" if lproc == "lpbf" else "sheet"]
    mat_l = c.get("liner_mat", pr["liner"][0])
    case_mat, case_proc = case_lim(c.get("case", pr["comb_case"]), c["T_C"])
    rows = []
    if kind == "annular":
        Dm = c["D_mean"]
        H = Aref / (math.pi * Dm)
        Hl = A["H_liner"] * H
        Ll = A["LH_annular"] * Hl
        m_l = 2 * math.pi * Dm * Ll * t_l * rho_mat(mat_l) * A["k_liner"]
        rows.append(_row("камера: жаровая труба", "static", m_l, A_BASIS["combustor"], kind=kind, A_ref=round(Aref, 4), H=round(H, 4),
                         D_mean=round(Dm, 4), L_liner=round(Ll, 4), t_mm=t_l * 1e3, mat=mat_l))
        L_case = 1.3 * Ll
        if not c.get("integral"):
            rows.append(block_shell("камера: наружный корпус", Dm + H + 0.06, L_case, c["p_bar"], c["T_C"], case_mat, case_proc))
            Din = Dm - H - 0.06
            if Din > 0.10:
                rows.append(block_shell("камера: внутренний корпус", Din, L_case, c["p_bar"], c["T_C"], case_mat, case_proc))
        geom = dict(L=L_case, D=Dm + H + 0.06)
    else:
        n = int(c.get("n_cans", 1)) if kind == "can" else 1
        Dc = math.sqrt(4 * Aref / n / math.pi)
        Lc = A["LD_can"] * Dc
        Dl = 0.75 * Dc
        m_l = n * math.pi * Dl * Lc * t_l * rho_mat(mat_l) * A["k_liner"] * (1 + A["k_tp"])
        rows.append(_row("камера: жаровые трубы и патрубки", "static", m_l, A_BASIS["combustor"], kind=kind, n=n, D_can=round(Dc, 4),
                         L=round(Lc, 4), t_mm=t_l * 1e3, mat=mat_l))
        if not c.get("integral"):
            sh = block_shell("камера: корпус", 1.1 * Dc, Lc, c["p_bar"], c["T_C"], case_mat, case_proc)
            sh["mass_kg"] *= n
            sh["detail"]["n"] = n
            rows.append(sh)
        geom = dict(L=Lc, D=1.1 * Dc)
    n_inj = int(c.get("n_inj", 12))
    rows.append(_row("камера: форсунки и коллектор", "static", n_inj * A["m_inj"][practice], A_BASIS["combustor"], n_inj=n_inj))
    return rows, geom


# --------------------------------------------------------------------------- теплообменники
HX_TYPES = {
    "psr": dict(name="первичная поверхность, гофрированная фольга (Solar Mercury, Capstone)", t=0.10e-3, mat="SS347", k_core=1.15,
                k_hdr=(1.5, 2.0, 2.5), basis="фольга 0,1 мм (Mercury 50: 'about 0.1 mm wall' - по выдержке поиска); k_core 1,15 (кромки, "
                "прокладки) и коллекторы/корпус k_hdr 1,5-2,5 - оценка"),
    "plate_fin": dict(name="пластинчато-ребристый паяный", t=0.25e-3, mat="SS347", k_core=1.25, k_hdr=(1.5, 2.0, 2.5),
                      basis="эквивалентная стенка 0,25 мм (пластина + рёбра) - оценка"),
    "plate_print": dict(name="печатные пластины LPBF с опорами", t=0.35e-3, mat="IN625", k_core=1.45, k_hdr=(1.2, 1.5, 1.8),
                        basis="стенка 0,35 мм (organic/thermal); опоры листа ×1,38-1,58 (organic/verify_phys: 4,48-5,13 т против 3,25 т "
                        "без опор) -> 1,45; печатные коллекторы заодно k_hdr 1,2-1,8 - оценка"),
    "tpms_print": dict(name="печатная решётка TPMS (гироид) LPBF", t=0.30e-3, mat="IN625", k_core=1.0, k_hdr=(1.2, 1.5, 1.8),
                       basis="стенка 0,25-0,35 мм (organic/thermal/tpms_results.json; 0,30 - середина); листовая TPMS самонесущая k_core 1,0; "
                       "печатные коллекторы заодно k_hdr 1,2-1,8 - оценка"),
    "tube": dict(name="трубчатый (кожухотрубный, промежуточный охладитель)", t=1.0e-3, mat="steel", k_core=1.3, k_hdr=(1.5, 2.0, 2.5),
                 basis="трубка 1,0 мм, решётки и перегородки ×1,3, корпус и коллекторы k_hdr 1,5-2,5 - оценка"),
    "reformer": dict(name="риформер трубчатый с катализатором", t=2.0e-3, mat="IN800", k_core=1.3, k_hdr=(1.5, 2.0, 2.5), cat_rho=900.0,
                     basis="трубы 2 мм Incoloy 800, катализатор 900 кг/м³ насыпной - оценка"),
}


def hx_area(Q_kW=None, eps=None, C_min_kW_K=None, U_W_m2K=120.0, Cr=1.0):
    """поверхность противоточного теплообменника (по одной стороне), м²: NTU по ε и Cr; U 120 Вт/(м²·К) - gtu_explore.finalize
    (REC_K funnel_space); при Cr = 1 NTU = ε/(1-ε)"""
    if eps is None or C_min_kW_K is None:
        raise ValueError("нужны eps и C_min_kW_K")
    if abs(Cr - 1.0) < 1e-9:
        ntu = eps / (1 - eps)
    else:
        ntu = math.log((1 - eps * Cr) / (1 - eps)) / (1 - Cr)
    return ntu * C_min_kW_K * 1e3 / U_W_m2K


def block_hx(h, level=1):
    """теплообменник: h = dict(name, type, A_m2, t_wall_mm?, mat?, V_cat_m3?); level 0/1/2 - нижняя/средняя/верхняя k_hdr"""
    T = HX_TYPES[h["type"]]
    t = h.get("t_wall_mm", T["t"] * 1e3) * 1e-3
    mat = h.get("mat", T["mat"])
    core = h["A_m2"] * t * rho_mat(mat) * T["k_core"]
    tot = core * T["k_hdr"][level]
    cat = h.get("V_cat_m3", 0.0) * T.get("cat_rho", 0.0)
    return _row(h.get("name", "теплообменник"), "hx", tot + cat, T["basis"], type=h["type"], A_m2=round(h["A_m2"], 1),
                t_mm=round(t * 1e3, 3), mat=mat, core_kg=round(core, 1), k_hdr=T["k_hdr"][level], catalyst_kg=round(cat, 1))


# --------------------------------------------------------------------------- подшипники и рама
def block_oil_lines(supports):
    """v2: трубы масла по опорам (A_BASIS['oil_lines']); supports - [dict(D, d_shaft)], D - местный диаметр корпуса у опоры, м"""
    m, per = 0.0, []
    for s in supports:
        if s.get("oil_cast"):               # v2, ген oil: каналы отлиты в корпусе опоры - труб нет (block_oil_cast)
            per.append(0.0)
            continue
        mj = _oil_kg_m(float(s["D"])) * A["oil_k_route"] * float(s["D"])
        per.append(round(mj, 2))
        m += mj
    return _row("подшипники скольжения: трубы масла", "bearings", m, A_BASIS["oil_lines"] + "; " + A_BASIS["oil_K"],
                n_sumps=len(supports), D=[round(float(s["D"]), 3) for s in supports], per_sump_kg=per)


def _oil_kg_m(D):
    """погонная масса трёх линий масла опоры диаметра D с арматурой (A_BASIS['oil_lines'])"""
    return sum(rho_mat("steel") * math.pi * max(dmin, dref * D) * w
               for dref, dmin, w in zip(A["oil_od_ref"], A["oil_od_min"], A["oil_wall"])) * A["oil_k_fit"]


def block_oil_cast(supports):
    """v2, ген oil: стенки литых масляных каналов опор с oil_cast (A_BASIS['oil_cast']); None, если таких опор нет"""
    cs = [s for s in supports if s.get("oil_cast")]
    if not cs:
        return None
    m = sum(_oil_kg_m(float(s["D"])) / A["oil_k_fit"] * A["oil_cast_k_strut"] * float(s["D"]) for s in cs)
    return _row("литые масляные каналы опоры (стенки в корпусе и стойке)", "bearings", m, A_BASIS["oil_cast"] + "; " + A_BASIS["oil_K"],
                n_sumps=len(cs), D=[round(float(s["D"]), 3) for s in cs])


def block_oil_seals(supports):
    """v2: уплотнения масляных опор (A_BASIS['seals']): seal_n колец на опору по диаметру вала"""
    m = sum(A["seal_n"] * rho_mat("steel") * math.pi * s["d_shaft"] * (A["seal_k_len"] * s["d_shaft"]) * (A["seal_k_thk"] * s["d_shaft"])
            for s in supports)
    return _row("подшипники скольжения: уплотнения", "bearings", m, A_BASIS["seals"] + "; " + A_BASIS["oil_K"],
                n_sumps=len(supports), d_shaft=[round(float(s["d_shaft"]), 4) for s in supports])


def block_bearings(b, rotor_kg, P_kW, supports=None):
    """b = dict(kind: oil_pkg | oil_own | magnetic | foil, n_radial, n_thrust). Возвращает строки (группы static и bearings).
    supports - опоры [dict(D, d_shaft)] из size_from_passport (dims['supports']): по ним v2 считает трубы масла и уплотнения;
    без них (или при V2_FIXES['oil_lines'] = False) - прежняя строка 15 кг на подшипник в группе static (× K)"""
    kind = b.get("kind", "oil_pkg")
    nr, nt = int(b.get("n_radial", 2)), int(b.get("n_thrust", 1))
    rows = []
    if kind in ("oil_pkg", "oil_own"):
        if V2_FIXES["oil_lines"] and supports:
            rows.append(block_oil_lines(supports))
            rows.append(block_oil_seals(supports))
            oc = block_oil_cast(supports)
            if oc is not None:
                rows.append(oc)
        else:
            rows.append(_row("подшипники скольжения: трубы и уплотнения", "static", (nr + nt) * A["m_pipe_bearing"], A_BASIS["frames"],
                             n=nr + nt))
        if kind == "oil_own":
            rows.append(_row("своя маслосистема (бак, насос, охладитель)", "bearings", A["oil_own_base"] + A["oil_own_per_kW"] * P_kW,
                             "120 кг + 0,015 кг/кВт - оценка (у пакета Solar маслосистема своя и в агрегат-заменитель не входит)"))
    elif kind == "magnetic":
        F = A["amb_margin"] * G0 * rotor_kg / max(nr, 1)
        D = math.sqrt(F / A["amb_p"])
        m_r = nr * rho_mat("SiFe") * math.pi / 4 * ((2.2 * D) ** 2 - D ** 2) * D * 0.6
        m_sleeve = nr * rho_mat("SiFe") * math.pi / 4 * (D ** 2 - (0.6 * D) ** 2) * D
        Fa = A["amb_axial"] * G0 * rotor_kg
        Aa = Fa / A["amb_p"]
        m_a = nt * rho_mat("SiFe") * Aa * 0.04 * 3
        m_ctrl = A["amb_ctrl_kg"] + (nr + nt) * A["amb_backup_kg"]
        rows.append(_row("магнитные подшипники: статоры, втулки, осевой диск", "bearings", m_r + m_sleeve + m_a, A_BASIS["amb"],
                         D_radial=round(D, 4), F_radial_N=round(F), F_axial_N=round(Fa)))
        rows.append(_row("магнитные подшипники: контроллер и страховочные", "bearings", m_ctrl, A_BASIS["amb"]))
    elif kind == "foil":
        rows.append(_row("лепестковые газовые подшипники", "bearings", (nr + nt) * A["foil_kg"], A_BASIS["foil"],
                         beyond_experience=rotor_kg > A["foil_rotor_max_kg"]))
    else:
        raise ValueError(f"неизвестный тип подшипников {kind}")
    return rows


def block_cradle(L, m_supported, kind="cradle"):
    """рама модуля (A_BASIS['cradle']); kind='paws' - лапы на штатных точках пакета без рамы (v2, ген mount; A_BASIS['paws'])"""
    if kind == "paws":
        return _row("лапы опор двигателя (без рамы модуля)", "frame", A["cradle_k"] * m_supported, A_BASIS["paws"])
    return _row("рама модуля", "frame", A["cradle_k"] * m_supported + A["cradle_per_m"] * L, A_BASIS["cradle"], L=round(L, 3))


# =========================================================================== термодинамика для размеров
def _comp_stage(T, p, pi, eta_p):
    T2 = T * pi ** ((A["g_a"] - 1) / (A["g_a"] * eta_p))
    return T2, p * pi, A["cp_a"] * (T2 - T)


def size_from_passport(spec):
    """размеры проточной части и блоки по паспорту. spec - запись mass_db.json (m_air_kg_s, PR, P_kW, T_exh_C, comp, turb_gg,
    turb_pt, rpm_gg, rpm_pt, combustor, practice) или концепция KV в той же форме. Возвращает geom для evaluate()."""
    pr_name = spec.get("practice", "industrial")
    P = dict(PRACTICE[pr_name])
    if spec.get("process"):
        P.update(PROCESS_SETS[spec["process"]] or {})
        if spec["process"] == "cast_sand" and V21_FIXES["trad_plus"]:
            P.update(TRAD_PLUS)
            if spec.get("kv") in TRAD_PLUS_COMB_WCB:
                P["comb_case"] = ("WCB", "cast_sand")
            if (spec.get("T_exh_C") or 500.0) > EXH_NODIRON_MAX:
                P["diffuser"] = ("SiMo", "cast_sand")
        if spec["process"] == "cast_sand" and V21_FIXES["comb_cast_wc6"] and tuple(P["comb_case"]) == ("SS410", "cast_sand") \
                and spec.get("kv") not in TRAD_PLUS_COMB_WCB:
            P["comb_case"] = ("WC6", "cast_sand")       # ревью 04.12.2026: литой CA15 - уровень C каталога
        if V21_FIXES["case_limit"]:                     # ревью 04.12.2026: диффузор по температуре газа во всех наборах способа
            T_exh = spec.get("T_exh_C") or 500.0
            if P["diffuser"][0] == "NodIron" and T_exh > EXH_NODIRON_MAX:
                P["diffuser"] = ("SiMo", P["diffuser"][1])
            if P["diffuser"][0] == "SiMo" and T_exh > EXH_SIMO_MAX:
                P["diffuser"] = ("HK40case", P["diffuser"][1])
    eta_pc = A["eta_pc"][pr_name]
    P_shaft = spec["P_kW"] * 1e3
    if spec.get("P_is_electric"):
        P_shaft = spec["P_kW"] * 1e3 / spec.get("eta_gen", 0.985) + spec.get("loss_gear_kW", 0.0) * 1e3
    m = spec.get("m_air_kg_s")
    # группы ступеней компрессора с давлением по ступеням (равные π ступеней, если не даны)
    groups = copy.deepcopy(spec["comp"])
    n_all = sum(g.get("n", 1) for g in groups)
    pis = []
    for g in groups:
        if "pi" in g:
            pis.append([g["pi"]] * g.get("n", 1) if not isinstance(g["pi"], list) else g["pi"])
    if not pis:
        pi_s = spec["PR"] ** (1.0 / n_all)
        for g in groups:
            g["pis"] = [pi_s] * g.get("n", 1)
    else:
        for g, pl in zip(groups, pis):
            g["pis"] = pl
    # компрессор: состояния
    T, p = A["T0"], A["p0"]
    w_c = {"gg": 0.0, "lp": 0.0}
    states = []
    for g in groups:
        sp = g.get("spool", "gg")
        sp = "lp" if sp == "lp" else "gg"
        g["_states"] = []
        for pi in g["pis"]:
            eta = A["eta_cf"] if g["type"] == "C" else eta_pc
            T2, p2, w = _comp_stage(T, p, pi, eta)
            g["_states"].append((T, p, T2, p2, w))
            w_c[sp] += w
            T, p = T2, p2
        states.extend(g["_states"])
    T2c, p2c = T, p
    wc_tot = w_c["gg"] + w_c["lp"]
    p3 = p2c
    p4 = p3 * (1 - A["dp_comb"])
    p5 = A["p0"] * A["p_exh_k"]
    # расход и температура на входе в турбину
    if m is None:
        T4 = spec["T4_K"]
        er = p4 / p5
        T5 = T4 * er ** (-(A["g_g"] - 1) / A["g_g"] * A["eta_pt"])
        w_t = A["cp_g"] * (T4 - T5)
        m = P_shaft / (w_t - wc_tot)
        m_basis = "из мощности и принятой T4 (оценка)"
    else:
        m_basis = "паспорт"
        w_t = wc_tot + P_shaft / m
        T4 = spec["T_exh_C"] + 273.15 + w_t / A["cp_g"]
    # частоты
    rows, dims = [], dict(m_air=m, m_basis=m_basis, T2_C=T2c - 273.15, p3_bar=p3 / 1e5, T4_C=T4 - 273.15, wc_kJkg=wc_tot / 1e3,
                          wt_kJkg=w_t / 1e3, P_shaft_kW=P_shaft / 1e3)
    rpm = {"gg": spec.get("rpm_gg"), "lp": spec.get("rpm_pt")}
    comp_stages_geo = []
    L_comp = 0.0
    D_case_comp = []
    cf_D2 = []
    rho01 = A["p0"] / (A["R_a"] * A["T0"])
    A1 = None
    for gi, g in enumerate(groups):
        sp = "lp" if g.get("spool") == "lp" else "gg"
        T_in, p_in = g["_states"][0][0], g["_states"][0][1]
        if g["type"] == "A":
            rho_in = p_in / (A["R_a"] * T_in)
            if A1 is None:
                A1 = m / A["G_sp"][pr_name]
                Ag = A1
                htr = A["htr1"]
            else:
                Ag = A1 * rho01 / rho_in
                htr = A["htr_hp"]
            Dt = math.sqrt(4 * Ag / (math.pi * (1 - htr ** 2)))
            Dm = 0.5 * Dt * (1 + htr)
            geo_in = g.get("stages_geo")       # v2 (model_fixes п. 17): геометрия ступеней из блоков [dict(D_tip, htr)]
            if geo_in and len(geo_in) != len(g["_states"]):
                geo_in = None
            if geo_in:
                Dt = float(geo_in[0]["D_tip"])
                Dm = 0.5 * Dt * (1 + float(geo_in[0]["htr"]))
            if rpm[sp] is None:
                rpm[sp] = 60 * A["U_tip_c"][pr_name] / (math.pi * Dt)
            stg = []
            for k_st, (Ti, pi_, To, po, w) in enumerate(g["_states"]):
                rho = pi_ / (A["R_a"] * Ti)
                if geo_in:      # та же периферия и втулка, что в блоках: окружная скорость модели массы = блоков
                    Dt_k, htr_k = float(geo_in[k_st]["D_tip"]), float(geo_in[k_st]["htr"])
                    Dm_k, h = 0.5 * Dt_k * (1 + htr_k), 0.5 * Dt_k * (1 - htr_k)
                else:
                    Dm_k, h = Dm, Ag * rho_in / rho / (math.pi * Dm)
                c = A["c0_c"] + A["kc_c"] * h
                mat = P["comp_rotor"] if not (pr_name == "aero" and To - 273.15 > 420) else "IN718"
                stg.append(dict(Dm=Dm_k, h=h, c=c, T_C=To - 273.15, p_bar=po / 1e5, mat=mat, U=math.pi * Dm_k * rpm[sp] / 60))
                L_comp += A["Lst_c"] * c
            g["_geo"] = stg
            comp_stages_geo += stg
            rows.append(block_axial_rotor(f"компрессор осевой {gi + 1}: диски и лопатки", stg, P["comp_rotor"], "comp"))
            rows.append(block_vanes(f"компрессор осевой {gi + 1}: направляющие аппараты", stg, P["vanes_c"], "comp"))
            # корпус: холодная и тёплая части (граница 300 °C)
            Lc_cold = sum(A["Lst_c"] * s["c"] for s in stg if s["T_C"] < 300)
            Lc_warm = sum(A["Lst_c"] * s["c"] for s in stg if s["T_C"] >= 300)
            Dcase = max(s["Dm"] + s["h"] for s in stg) * 1.10 if geo_in else (Dm + stg[0]["h"]) * 1.10
            D_case_comp.append(Dcase)
            if Lc_cold > 0:
                Tcold = max(s["T_C"] for s in stg if s["T_C"] < 300)
                rows.append(block_shell(f"корпус компрессора {gi + 1} (холодный)", Dcase, Lc_cold, max(s["p_bar"] for s in stg if s["T_C"] < 300),
                                        Tcold, *case_mat(P["cold"], Tcold)))
            if Lc_warm > 0:
                Twarm = max(s["T_C"] for s in stg)
                rows.append(block_shell(f"корпус компрессора {gi + 1} (тёплый)", Dcase, Lc_warm, max(s["p_bar"] for s in stg),
                                        Twarm, *case_lim(P["warm"], Twarm)))
            dims[f"comp{gi + 1}"] = dict(type="A", Dt1=round(Dt, 4), Dm=round(Dm, 4), h1=round(stg[0]["h"], 4), h_last=round(stg[-1]["h"], 4),
                                         rpm=round(rpm[sp]), U_tip1=round(math.pi * Dt * rpm[sp] / 60, 1), n=len(stg),
                                         geom="блоки" if geo_in else "G_sp")
        else:  # центробежная ступень (одна запись = одна ступень)
            sides = g.get("sides", 1)
            (Ti, pi_, To, po, w) = g["_states"][0]
            U2 = math.sqrt(w / A["lam_cf"])
            if g.get("D2") and rpm[sp]:        # v2 (п. 17): диаметр колеса из блоков - окружная скорость та же, что в блоках
                U2 = math.pi * float(g["D2"]) * rpm[sp] / 60
            if rpm[sp] is None:
                rho1 = pi_ / (A["R_a"] * Ti)
                D2 = math.sqrt((m / sides) / (rho1 * U2 * A["phi_cf"]))
                rpm[sp] = 60 * U2 / (math.pi * D2)
            D2 = 60 * U2 / (math.pi * rpm[sp])
            mat = g.get("mat", "Ti64" if To - 273.15 < 420 else "IN718")
            rows.append(block_wheel_cf(f"колесо центробежное {gi + 1}", D2, mat, sides, g.get("bore", False)))
            cold_cf = case_mat(P["cold"], To - 273.15)
            warm_cf = case_lim(P["warm"], To - 273.15)
            rows.append(block_cf_static(f"диффузор и обратный канал {gi + 1}", D2, warm_cf[0] if To - 273.15 >= 300 else cold_cf[0]))
            Lst = (0.65 if sides == 2 else 0.30) * D2 + 0.25 * D2
            rows.append(block_shell(f"корпус центробежной ступени {gi + 1}", 1.45 * D2, Lst, po / 1e5, To - 273.15,
                                    *(warm_cf if To - 273.15 >= 300 else cold_cf)))
            L_comp += Lst
            D_case_comp.append(1.45 * D2)
            cf_D2.append(D2)
            dims[f"comp{gi + 1}"] = dict(type="C", D2=round(D2, 4), U2=round(U2, 1), rpm=round(rpm[sp]), sides=sides,
                                         pi=round(po / pi_, 3), T_out_C=round(To - 273.15, 1), geom="блоки" if g.get("D2") else "λ")
    # турбины
    tg = spec.get("turb_gg") or {}
    tp = spec.get("turb_pt")
    w_pt_load = P_shaft / m
    if tp:
        w_gg, w_pt = w_c["gg"], w_c["lp"] + w_pt_load
    else:
        w_gg, w_pt = wc_tot + w_pt_load, 0.0
    turb_list = [("gg", tg, w_gg)] + ([("lp", tp, w_pt)] if tp else [])
    T_in, w_done = T4, 0.0
    L_turb = 0.0
    D_tip_t = []
    last_tip = None
    for key, t, w in turb_list:
        n_rpm = rpm[key] if rpm.get(key) else rpm["gg"]
        if key == "lp" and spec.get("rpm_pt"):
            n_rpm = spec["rpm_pt"]
        if t.get("type", "A") == "A":
            nst = int(t.get("n", 1))
            dh = w / nst
            p_in_grp = p4 * (p5 / p4) ** (w_done / w_t)
            # состояния по ступеням (не зависят от диаметра)
            sts, Tg, wd = [], T_in, w_done
            for i in range(nst):
                T_out = Tg - dh / A["cp_g"]
                wd += dh
                p_out = p4 * (p5 / p4) ** (wd / w_t)
                sts.append((T_out, p_out / (A["R_g"] * T_out)))
                Tg = T_out
            U = math.sqrt(dh / A["psi_t"][pr_name])
            Dm = 60 * U / (math.pi * n_rpm)
            # тихоходная силовая турбина: h последней ступени <= h_Dm_max·Dm -> диаметр по расходу (A_BASIS['h_Dm_max'])
            Q_last = m / sts[-1][1]
            Dm_flow = (Q_last / (math.pi * A["h_Dm_max"] * A["phi_t"] * math.pi * n_rpm / 60)) ** (1 / 3)
            dm_by = "psi"
            phi = A["phi_t"]
            if t.get("Dm") and t.get("h_last"):
                # v2 (п. 17): средний диаметр и высота последней лопатки из блоков - окружная скорость та же, что в блоках;
                # высоты прочих ступеней - по расходу с тем же φ, что даёт h последней (сплошность)
                Dm, dm_by = float(t["Dm"]), "блоки"
                U = math.pi * Dm * n_rpm / 60
                phi = Q_last / (math.pi * Dm * U * float(t["h_last"]))
            elif Dm_flow > Dm:
                Dm, dm_by = Dm_flow, "flow"
                U = math.pi * Dm * n_rpm / 60
            stg = []
            for (T_out, rho) in sts:
                h = (m / rho) / (math.pi * Dm * phi * U)
                c = A["c0_t"] + A["kc_t"] * h
                stg.append(dict(Dm=Dm, h=h, c=c, T_C=T_out - 273.15, U=U))
                L_turb += A["Lst_t"] * c
            T_in, w_done = sts[-1][0], wd
            name = "турбина газогенератора" if key == "gg" else "силовая турбина"
            rows.append(block_axial_rotor(f"{name}: диски и лопатки", stg, P["turb_rotor"], "turb"))
            rows.append(block_vanes(f"{name}: сопловые аппараты", stg, P["vanes_t"], "turb"))
            Dcase = (Dm + stg[-1]["h"]) * 1.15
            Lt = sum(A["Lst_t"] * s["c"] for s in stg)
            rows.append(block_shell(f"{name}: корпус", Dcase, Lt, p_in_grp / 1e5, A["T_case_hot_C"], *P["hot_case"]))
            D_tip_t.append(Dm + stg[-1]["h"])
            last_tip = Dm + stg[-1]["h"]
            dims["turb_" + key] = dict(type="A", n=nst, Dm=round(Dm, 4), U=round(U, 1), rpm=round(n_rpm), h1=round(stg[0]["h"], 4),
                                       h_last=round(stg[-1]["h"], 4), Dm_by=dm_by, psi=round(dh / U ** 2, 3))
        else:  # радиальная турбина
            dhs = w / A["eta_pt"]
            U = A["nu_rt"] * math.sqrt(2 * dhs)
            if t.get("D"):                      # v2 (п. 17): диаметр колеса из блоков
                U = math.pi * float(t["D"]) * n_rpm / 60
            D = 60 * U / (math.pi * n_rpm)
            T_in -= w / A["cp_g"]
            w_done += w
            rows.append(block_wheel_rt("колесо радиальной турбины", D, P["vanes_t"]))
            rows.append(block_rt_nozzle("сопловой аппарат радиальной турбины", D, P["vanes_t"]))
            rows.append(block_shell("корпус (улитка) радиальной турбины", 1.6 * D, 0.5 * D, p4 / 1e5, A["T_case_hot_C"], *P["hot_case"]))
            L_turb += 0.5 * D
            D_tip_t.append(D)
            last_tip = 0.6 * D
            dims["turb_" + key] = dict(type="R", D=round(D, 4), U=round(U, 1), rpm=round(n_rpm), D_by="блоки" if t.get("D") else "ν")
    # валы
    Dmax_gg = max([s["Dm"] + s["h"] for s in comp_stages_geo] + cf_D2 + D_tip_t[:1] + [0.1])
    rows.append(block_shaft("вал газогенератора", A["shaft_d"] * Dmax_gg, L_comp + L_turb * (0.5 if tp else 1.0) + 0.5 * Dmax_gg))
    if tp:
        rows.append(block_shaft("вал силовой турбины", A["shaft_d"] * D_tip_t[-1], L_turb * 0.5 + 0.5 * D_tip_t[-1]))
    # камера
    comb = dict(spec.get("combustor") or {"kind": "annular"})
    D_mean = comb.get("D_mean") or max(max(D_case_comp) / 1.10, D_tip_t[0] if D_tip_t else 0.3)
    comb.update(m_air=m, p_bar=p3 / 1e5, T_C=T2c - 273.15, D_mean=D_mean)
    if V2_FIXES["comb_case_process"]:
        # v2 (model_fixes п. 1): корпус и жаровая труба камеры - из набора способа концепции (PROCESS_SETS поверх практики);
        # прежде block_combustor брал корпус практики (литьё в песок SS410) при любом способе
        comb.setdefault("case", tuple(P["comb_case"]))
        comb.setdefault("liner_mat", P["liner"][0])
        comb.setdefault("liner_process", P["liner"][1])
    crow, cgeo = block_combustor(comb, pr_name)
    rows += crow
    hotcase = spec.get("hotcase") or "separate"     # v2, ген hotcase: separate (как прежде) | mono - моноблок корпусов камеры и турбины ГГ
    if hotcase not in ("separate", "mono"):
        raise ValueError(f"hotcase: {hotcase} (separate | mono)")
    if hotcase == "mono":
        _mono_hotcase(rows, comb.get("case") or tuple(P["comb_case"]), tuple(P["hot_case"]))
    # вход и выхлопной диффузор
    first = dims.get("comp1", {})
    D_in = (0.9 * first["D2"]) if first.get("type") == "C" else max(D_case_comp[0] / 1.10, 0.3) * 1.3   # вход: у глаза колеса / у первой ступени
    L_in = 0.4 * D_in
    if P["include_inlet"]:
        rows.append(block_shell("входной корпус", D_in, L_in, 1.013, 20.0, *P["inlet"]))
    L_dif = 0.0
    exh = spec.get("exh") or "own"          # v2: граница поставки по выхлопу (A_BASIS['exh']): own - свой диффузор, pkg - пакетный
    if exh not in ("own", "pkg"):
        raise ValueError(f"exh: {exh} (own | pkg)")
    exh_alt = None
    if P["include_diffuser"]:
        L_dif_own = 1.0 * last_tip
        dif = block_cone("выхлопной диффузор", last_tip, 1.6 * last_tip, L_dif_own, 1.05, spec["T_exh_C"] if spec.get("T_exh_C") else 500.0,
                         *P["diffuser"])
        if exh == "own":
            L_dif = L_dif_own
            rows.append(dif)
        exh_alt = dict(now=exh, diffuser_row=dif, L_dif=L_dif_own)
    # опоры
    n_spools = 2 if tp else 1
    D_case_max = max(D_case_comp + [1.15 * d for d in D_tip_t])
    D_front = (0.6 * first["D2"]) if first.get("type") == "C" else D_case_comp[0]   # передняя опора: у глаза колеса / у первой ступени
    Ds_fr = [D_front] + [1.15 * d for d in D_tip_t]                                # + опора за каждой турбиной
    support = spec.get("support") or "between"      # v2, ген support: between - межопорная (как прежде), overhung - консольная
    if support not in ("between", "overhung"):
        raise ValueError(f"support: {support} (between | overhung)")
    if support == "overhung" and D_tip_t:
        Ds_fr[1] = A["oh_kD"] * (cf_D2[-1] if cf_D2 else D_case_comp[-1])         # A_BASIS['overhung']: опора ГГ за компрессором
    rows.append(block_frames("опоры подшипников (корпуса, стойки)", Ds_fr, *P["warm"]))
    d_gg = A["shaft_d"] * Dmax_gg
    d_pt = A["shaft_d"] * D_tip_t[-1] if tp else d_gg
    supports = [dict(D=D, d_shaft=(d_pt if (tp and j == len(Ds_fr) - 1) else d_gg)) for j, D in enumerate(Ds_fr)]
    oil = spec.get("oil") or "pipes"                # v2, ген oil: pipes - трубы (как прежде), cast - литые каналы холодной опоры
    if oil not in ("pipes", "cast"):
        raise ValueError(f"oil: {oil} (pipes | cast)")
    if oil == "cast":
        supports[0]["oil_cast"] = True
    # картридж (v2, model_fixes п. 7): 2 стыка крепления газогенератора в корпусе Ø0,5·D (A_BASIS['cartridge'])
    if V2_FIXES["cartridge"] and spec.get("case_arch") == "картридж":
        Dc_gg = max(D_case_comp)
        Dj = A["cart_kD"] * Dc_gg
        tj = wall_t(Dj, p3 / 1e5, T2c - 273.15, *P["warm"])
        m_cart = A["cart_n_joints"] * 2 * rho_mat(P["warm"][0]) * math.pi * Dj * (A["cart_k_w"] * tj) * (A["cart_k_a"] * tj)
        rows.append(_row("картридж: фланцы стыков крепления газогенератора", "static", m_cart, A_BASIS["cartridge"],
                         D=round(Dj, 4), t_mm=round(tj * 1e3, 2), n_joints=A["cart_n_joints"], mat=P["warm"][0], process=P["warm"][1]))
    L_comb_axial = cgeo["L"]
    if V2_FIXES["silo_no_length"] and comb["kind"] == "silo":          # v2 (п. 11): силос сбоку - вдоль оси только его след
        L_comb_axial = min(cgeo["L"], A["silo_kD_foot"] * cgeo["D"]) if V2_FIXES["silo_footprint"] else 0.0
    L_eng = (L_in if P["include_inlet"] else 0.0) + L_comp + L_comb_axial + L_turb + L_dif
    dims.update(L_engine=round(L_eng, 3), D_case_max=round(D_case_max, 3), combustor=dict(kind=comb["kind"], L=round(cgeo["L"], 3),
                                                                                         D=round(cgeo["D"], 3), L_in_engine=round(L_comb_axial, 3)),
                supports=[dict(D=round(s["D"], 4), d_shaft=round(s["d_shaft"], 4), **({"oil_cast": True} if s.get("oil_cast") else {}))
                          for s in supports], exh=exh, case_arch=spec.get("case_arch"), support=support, oil=oil)
    geom = dict(name=spec.get("name", spec.get("id", "?")), practice=pr_name, rows=rows, dims=dims,
                bearings=spec.get("bearings", {"kind": "oil_pkg", "n_radial": 2 * n_spools, "n_thrust": n_spools}),
                hx=spec.get("hx", []), frame=spec.get("frame"), P_shaft_kW=P_shaft / 1e3, eta_pct=spec.get("eta_pct"),
                supports=supports, exh_alt=exh_alt)
    return geom


# =========================================================================== оценка массы концепции
_CAL = {}


def load_calibration(path=OUT_FILE):
    """K и σ (LOO) по практикам из mass_calibration.json"""
    if path not in _CAL:
        d = json.load(open(path))
        _CAL[path] = {k: dict(K=v["K"], sigma_log=v["loo"]["rms_log"]) for k, v in d["calibration"]["per_practice"].items()}
    return _CAL[path]


def raw_blocks(geom):
    """все строки блоков без множителя K: строки геометрии + подшипники + крепёж + теплообменники (средние) + рама"""
    rows = [dict(r) for r in geom["rows"]]
    m_rot = sum(r["mass_kg"] for r in rows if r["group"] == "rotor")
    P_kW = geom.get("P_shaft_kW") or 0.0
    rows += block_bearings(geom.get("bearings") or {"kind": "oil_pkg"}, m_rot, P_kW, geom.get("supports"))
    m_st = sum(r["mass_kg"] for r in rows if r["group"] == "static")
    rows.append(_row("крепёж", "static", A["k_fastener"] * m_st, A_BASIS["frames"]))
    for h in geom.get("hx") or []:
        rows.append(block_hx(h, 1))
    return rows


def sums(rows):
    return {g: sum(r["mass_kg"] for r in rows if r["group"] == g) for g in GROUPS}


def evaluate(geom, K=None, sigma_log=None, cal=None):
    """масса агрегата: ротор + K·неподвижная + теплообменники + подшипники сверх масляных + рама; полоса: двигатель ×exp(±σ_LOO),
    теплообменники - нижний/верхний k_hdr; рама - на опираемую массу. Возвращает dict с блоками и итогами"""
    pr = geom.get("practice", "industrial")
    if K is None or sigma_log is None:
        c = (cal or load_calibration())[pr]
        K = c["K"] if K is None else K
        sigma_log = c["sigma_log"] if sigma_log is None else sigma_log
    rows = raw_blocks(geom)
    ea = geom.get("exh_alt")
    d_st = ea["diffuser_row"]["mass_kg"] * (1 + A["k_fastener"]) if ea else 0.0
    if ea and ea["now"] == "pkg" and V2_FIXES["exh_pkg_lower"]:
        # нижняя граница пакетного варианта: диффузор уходит своей массой, доля K (невидимая блокам обвязка) остаётся - без K
        rows.append(_row("выхлопной диффузор пакета: остающаяся доля K (нижняя граница)", "bearings", (K - 1.0) * d_st, A_BASIS["exh"],
                         diffuser_kg=round(d_st, 1), K=round(K, 4)))
    s = sums(rows)
    eng = s["rotor"] + K * s["static"]
    hx_lo = sum(block_hx(h, 0)["mass_kg"] for h in geom.get("hx") or [])
    hx_hi = sum(block_hx(h, 2)["mass_kg"] for h in geom.get("hx") or [])
    core = eng + s["hx"] + s["bearings"]
    fr = geom.get("frame")
    L_fr = (fr.get("L") or geom.get("dims", {}).get("L_engine", 3.0)) if fr else None
    fk = (fr.get("kind") or "cradle") if fr else None
    m_frame = 0.0
    if fr:
        r = block_cradle(L_fr, core, fk)
        rows.append(r)
        m_frame = r["mass_kg"]
    tot = core + m_frame
    lo = eng * math.exp(-sigma_log) + hx_lo + s["bearings"]
    hi = eng * math.exp(sigma_log) + hx_hi + s["bearings"]
    if fr:
        lo += block_cradle(L_fr, lo, fk)["mass_kg"]
        hi += block_cradle(L_fr, hi, fk)["mass_kg"]
    # v2 (model_fixes п. 13): двигатель без рамы - для сравнения с паспортом (Taurus 60 3290 кг - двигатель без рамы пакета);
    # рама - отдельной строкой (оценка без калибровки, A_BASIS['cradle'])
    eng_full = eng + s["bearings"]
    out = dict(name=geom.get("name"), practice=pr, K=K, sigma_log=sigma_log, groups_raw={k: round(v, 1) for k, v in s.items()},
               engine_kg=round(eng, 1), engine_full_kg=round(eng_full, 1), core_kg=round(core, 1),
               hx_kg=round(s["hx"], 1), bearings_extra_kg=round(s["bearings"], 1), frame_kg=round(m_frame, 1),
               total_kg=round(tot, 1), total_lo_kg=round(lo, 1), total_hi_kg=round(hi, 1),
               rows=[dict(r, mass_kg=round(r["mass_kg"] * (K if r["group"] == "static" else 1.0), 2)) for r in rows])
    over = [f"{r['name']}: {r['detail']['mat']} {r['detail'].get('T_C', '')} °C > {r['detail']['T_over']:.0f} "
            f"({r['detail'].get('T_over_status') or 'не проверено'})" for r in rows if r.get("detail", {}).get("T_over")]
    if over:                                    # ревью 04.12.2026 (case_limit): металл / газ выше предела материала каталога
        out["case_T_over"] = over
    # v2: второй вариант границы поставки по выхлопу (решение владельца «считать оба варианта») - та же машина со своим
    # диффузором или с пакетным: диффузор (× K, с крепежом 2 %) и его длина в раме
    if ea:
        # ревью 04.12.2026: пакетный вариант - вилка: нижняя граница (диффузор без доли K, exh_pkg_lower) и верхняя (× K)
        lo_on = V2_FIXES["exh_pkg_lower"]
        if ea["now"] == "own":                 # own -> pkg: минус диффузор
            core_hi = core - K * d_st
            core_lo = core - (d_st if lo_on else K * d_st)
            core_own = core
            L_alt = (L_fr if fr.get("L") else L_fr - ea["L_dif"]) if fr else None
        else:                                  # pkg -> own: плюс диффузор (и минус строка остающейся доли K)
            core_own = core - ((K - 1.0) * d_st if lo_on else 0.0) + K * d_st
            core_hi = core - ((K - 1.0) * d_st if lo_on else 0.0)
            core_lo = core
            L_alt = (L_fr if fr.get("L") else L_fr + ea["L_dif"]) if fr else None
        frm = (lambda c, L: block_cradle(L, c, fk)["mass_kg"] if fr else 0.0)       # noqa: E731
        if ea["now"] == "own":
            core_alt, core_alt_hi = core_lo, core_hi
            fr_alt, fr_alt_hi = frm(core_lo, L_alt), frm(core_hi, L_alt)
        else:
            core_alt = core_alt_hi = core_own
            fr_alt = fr_alt_hi = frm(core_own, L_alt)
        out["exh_alt"] = dict(variant="pkg" if ea["now"] == "own" else "own", total_kg=round(core_alt + fr_alt, 1),
                              total_kg_hi_bound=round(core_alt_hi + fr_alt_hi, 1),
                              core_kg=round(core_alt, 1), frame_kg=round(fr_alt, 1), diffuser_kg=round(K * d_st, 1),
                              diffuser_raw_kg=round(d_st, 1), L_dif=round(ea["L_dif"], 3), pkg_lower=lo_on)
        if ea["now"] == "pkg":                 # верхняя граница самого пакетного варианта (× K)
            out["pkg_hi"] = dict(total_kg=round(core_hi + frm(core_hi, L_fr), 1), core_kg=round(core_hi, 1))
    P = geom.get("P_shaft_kW")
    eta = geom.get("eta_pct")
    if P:
        out["kW_per_kg"] = round(P / tot, 4)
    if eta:
        out["eta_pct"] = eta
        out["kpd_per_t"] = round(kpd_per_tonne(eta, tot), 3)
        out["kpd_per_t_range"] = [round(kpd_per_tonne(eta, hi), 3), round(kpd_per_tonne(eta, lo), 3)]
        out["kpd_per_t_noframe"] = round(kpd_per_tonne(eta, core), 3)
        if ea:
            out["exh_alt"]["kpd_per_t"] = round(kpd_per_tonne(eta, out["exh_alt"]["total_kg"]), 3)
            out["exh_alt"]["kpd_per_t_hi_bound"] = round(kpd_per_tonne(eta, out["exh_alt"]["total_kg_hi_bound"]), 3)
            if out.get("pkg_hi"):
                out["pkg_hi"]["kpd_per_t"] = round(kpd_per_tonne(eta, out["pkg_hi"]["total_kg"]), 3)
    return out


def kpd_per_tonne(eta_pct, mass_kg):
    """показатель владельца: КПД, % / масса, т"""
    return eta_pct / (mass_kg / 1000.0)


def pareto_front(items, eta_key="eta_pct", mass_key="total_kg"):
    """недоминируемые по (КПД max, масса min); возвращает индексы в порядке роста массы"""
    idx = sorted(range(len(items)), key=lambda i: (items[i][mass_key], -items[i][eta_key]))
    front, best = [], -1e300
    for i in idx:
        if items[i][eta_key] > best + 1e-12:
            front.append(i)
            best = items[i][eta_key]
    return front


# =========================================================================== калибровка
def engine_model_parts(spec):
    """(m_rot, m_static_raw, geom, m_fixed) двигателя по паспорту, без теплообменников и рамы; m_fixed - группа «bearings»
    (v2: трубы масла и уплотнения, без K - A_BASIS['oil_K']; у магнитных - их строки)"""
    g = size_from_passport(spec)
    s = sums(raw_blocks(g))
    return s["rotor"], s["static"], g, s["bearings"]


def _pred(p, K):
    """масса двигателя по частям калибровки: ротор + K·неподвижная + без K (трубы масла и уплотнения v2)"""
    r, s, f = (tuple(p) + (0.0,))[:3]
    return r + K * s + f


def fit_K(parts, masses):
    """K практики: min Σ (ln(m_rot + K·m_st + m_fix) - ln m)²; parts - [(m_rot, m_st)] или [(m_rot, m_st, m_fix)]"""
    def f(lk):
        K = math.exp(lk)
        return sum((math.log(_pred(p, K)) - math.log(mm)) ** 2 for p, mm in zip(parts, masses))
    res = minimize_scalar(f, bounds=(math.log(0.05), math.log(50.0)), method="bounded", options=dict(xatol=1e-10))
    return math.exp(res.x)


def _stats(errs_log):
    e = np.asarray(errs_log)
    return dict(rms_log=float(np.sqrt(np.mean(e ** 2))), mean_log=float(np.mean(e)), max_abs_pct=float(np.max(np.abs(np.expm1(e))) * 100),
                rms_pct=float(np.sqrt(np.mean(np.expm1(e) ** 2)) * 100))


def cal_mass(e):
    """масса двигателя машины калибровки, кг: принятая mass_kg; при V2_FIXES['taurus70_lb'] = False - напечатанная в источнике
    (mass_kg_printed, если запись её хранит: Taurus 70 5630 кг) - так калибровка шага 1 воспроизводится (A_BASIS['k_cal'])"""
    if not V2_FIXES["taurus70_lb"] and e.get("mass_kg_printed") is not None:
        return float(e["mass_kg_printed"])
    return float(e["mass_kg"])


def _alt_mass(e):
    """другая кандидатура массы машины с конфликтом источника (mass_choice): при принятой - альтернативная, и наоборот"""
    ch = e.get("mass_choice")
    if not ch:
        return None
    return float(ch["alt_kg"] if cal_mass(e) == float(ch["accepted_kg"]) else ch["accepted_kg"])


def _loo_rows(parts, ms):
    """K по всем, K без i-й машины и прогноз i-й (исключение по одной): [(K_i, прогноз_i, ошибка_лог_i)], K"""
    K = fit_K(parts, ms)
    rows = []
    for i in range(len(ms)):
        Ki = fit_K(parts[:i] + parts[i + 1:], ms[:i] + ms[i + 1:])
        p = _pred(parts[i], Ki)
        rows.append((Ki, p, math.log(p) - math.log(ms[i])))
    return K, rows


def calibrate(db):
    engines = [e for e in db["engines"] if e["use"] == "calibration"]
    out = dict(per_practice={}, table=[],
               basis=("масса двигателя без рамы: строка паспорта 'Gas Turbine Assembly' (двигатель с камерой, без пускового устройства, "
                      "рамы и маслосистемы пакета) - против модели ротор + K·неподвижная + трубы и уплотнения (без рамы и "
                      "теплообменников); A_BASIS['k_cal']"),
               v2_date="2026-12-04", taurus70_lb=V2_FIXES["taurus70_lb"])
    parts_all = {}
    for e in engines:
        r, s, g, fx = engine_model_parts(e)
        parts_all[e["id"]] = (r, s, g, fx)

    def _p3(eid):
        r, s, _, fx = parts_all[eid]
        return (r, s, fx)
    for pr in ("industrial", "aero"):
        es = [e for e in engines if e["practice"] == pr]
        parts = [_p3(e["id"]) for e in es]
        ms = [cal_mass(e) for e in es]
        K = fit_K(parts, ms)
        ins = [math.log(_pred(p, K)) - math.log(mm) for p, mm in zip(parts, ms)]
        loo, rows = [], []
        for i, e in enumerate(es):
            Ki = fit_K(parts[:i] + parts[i + 1:], ms[:i] + ms[i + 1:])
            r, s, fx = parts[i]
            pred = _pred(parts[i], Ki)
            loo.append(math.log(pred) - math.log(ms[i]))
            lo, hi = e.get("mass_range_kg", [ms[i], ms[i]])
            rows.append(dict(id=e["id"], name=e["name"], practice=pr, mass_kg=ms[i], mass_range_kg=[lo, hi], P_kW=e["P_kW"],
                             **({"mass_kg_printed": e["mass_kg_printed"]} if e.get("mass_kg_printed") is not None else {}),
                             kW_per_kg=round(e["P_kW"] / ms[i], 3), rotor_kg=round(r, 1), static_raw_kg=round(s, 1),
                             fixed_noK_kg=round(fx, 1), rotor_share_pct=round(100 * r / _pred(parts[i], K), 1),
                             pred_insample_kg=round(_pred(parts[i], K), 1),
                             K_loo=round(Ki, 4), pred_loo_kg=round(pred, 1), err_loo_pct=round(100 * (pred / ms[i] - 1), 1),
                             within_source_range=bool(lo * 0.999 <= pred <= hi * 1.001),
                             dims=parts_all[e["id"]][2]["dims"]))
        out["per_practice"][pr] = dict(name=PRACTICE[pr]["name"], n=len(es), K=round(K, 4), insample=_stats(ins), loo=_stats(loo),
                                       machines=[e["id"] for e in es])
        out["table"] += rows
    # одна K на все машины (без деления на практику) - показать, что практика нужна
    pr_all = [_p3(e["id"]) for e in engines]
    ms_all = [cal_mass(e) for e in engines]
    K1 = fit_K(pr_all, ms_all)
    loo1 = []
    for i in range(len(engines)):
        Ki = fit_K(pr_all[:i] + pr_all[i + 1:], ms_all[:i] + ms_all[i + 1:])
        loo1.append(math.log(_pred(pr_all[i], Ki)) - math.log(ms_all[i]))
    out["single_K_all"] = dict(K=round(K1, 4), loo=_stats(loo1), note="одна K без деления на практику - для сравнения")
    # наивные модели: m = a·P^b и m = P/q (по практике), LOO
    base = {}
    for pr in ("industrial", "aero"):
        es = [e for e in engines if e["practice"] == pr]
        P = np.array([e["P_kW"] for e in es], float)
        M = np.array([cal_mass(e) for e in es], float)
        lp, lm = np.log(P), np.log(M)
        e_pow, e_q = [], []
        for i in range(len(es)):
            msk = np.arange(len(es)) != i
            b, a = np.polyfit(lp[msk], lm[msk], 1)
            e_pow.append(a + b * lp[i] - lm[i])
            q = np.mean(lm[msk] - lp[msk])
            e_q.append(q + lp[i] - lm[i])
        b, a = np.polyfit(lp, lm, 1)
        base[pr] = dict(power_law=dict(a=float(math.exp(a)), b=float(b), loo=_stats(e_pow)),
                        const_specific=dict(kW_per_kg=float(math.exp(-np.mean(lm - lp))), loo=_stats(e_q)))
    out["baselines"] = base
    # чувствительность (v2, п. 14): Taurus 70 - другая кандидатура источника (5630 кг напечатанных при принятых по фунтам 5107 кг)
    es = [e for e in engines if e["practice"] == "industrial"]
    parts = [_p3(e["id"]) for e in es]
    t70 = next(e for e in es if e["id"] == "taurus70_md")
    alt = _alt_mass(t70) or (5107.0 if cal_mass(t70) != 5107.0 else 5630.0)
    ms = [alt if e["id"] == "taurus70_md" else cal_mass(e) for e in es]
    K_alt, rows_alt = _loo_rows(parts, ms)
    out["sensitivity_taurus70_alt"] = dict(
        mass_kg=alt, K=round(K_alt, 4), loo=_stats([r[2] for r in rows_alt]),
        table=[dict(id=e["id"], mass_kg=m, pred_insample_kg=round(_pred(p, K_alt), 1), K_loo=round(r[0], 4), pred_loo_kg=round(r[1], 1),
                    err_loo_pct=round(100 * math.expm1(r[2]), 1)) for e, p, m, r in zip(es, parts, ms, rows_alt)],
        note=f"Taurus 70 = {alt:.0f} кг (другая кандидатура строки 'Gas Turbine Assembly 5630 kg (11,260 lb)') вместо принятых "
             f"{cal_mass(t70):.0f} кг")
    # только Taurus 60 - машина класса KV-3 (оценка снизу для K; не принята: одна машина, LOO невозможен)
    t60 = next(i for i, e in enumerate(es) if e["id"] == "taurus60_md")
    out["K_taurus60_only"] = dict(K=round(fit_K([parts[t60]], [cal_mass(es[t60])]), 4),
                                  note="K по одному Taurus 60 (класс KV-3) - справочно, в модель не идёт")
    return out


# --------------------------------------------------------------------------- связь K с правилом стенки (v2, п. 14)
WALL_FACTORS = (0.8, 1.2)
WALL_GRID = (0.25, 0.4, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0)


def wall_governing_share(geom):
    """доли сырой неподвижной массы по члену стенки max(t_min, k_D·D, p·D/(2σ)), который её задаёт: оболочки и конусы - по
    строке, опоры - по каждой опоре (масса ∝ D²·t), прочее (аппараты, жаровая труба, форсунки, крепёж, фланцы) - 'other'"""
    acc = dict(t_min=0.0, k_D=0.0, p=0.0, other=0.0)
    for r in raw_blocks(geom):
        if r["group"] != "static":
            continue
        d = r["detail"]
        if r["name"].startswith("опоры подшипников"):
            pr = PROC[d["process"]]
            ws = [D ** 2 * max(pr["t_min"], pr["k_D"] * D) for D in d["D"]]
            for D, w in zip(d["D"], ws):
                acc["k_D" if pr["k_D"] * D > pr["t_min"] else "t_min"] += r["mass_kg"] * w / sum(ws)
        elif "t_mm" in d and "process" in d and d["process"] in PROC and not r["name"].startswith("камера: жаров") \
                and not r["name"].startswith("картридж"):
            pr = PROC[d["process"]]
            D = d.get("D") or max(d.get("D1", 0.0), d.get("D2", 0.0))
            tp = max(d.get("p_bar", 1.013) - 1.013, 0.0) * 1e5 * D / (2.0 * sigma_allow(d["mat"], d.get("T_C", 20.0)))
            acc[max((pr["t_min"], "t_min"), (pr["k_D"] * D, "k_D"), (tp, "p"))[1]] += r["mass_kg"]
        else:
            acc["other"] += r["mass_kg"]
    tot = sum(acc.values()) or 1.0
    return {k: round(v / tot, 4) for k, v in acc.items()}


def wall_rule_coupling(db):
    """v2, model_fixes п. 14: согласование K с правилом стенки k_D·D (A_BASIS['k_cal']).
    1) доли неподвижной массы машин калибровки по члену стенки; 2) правило стенки × f (k_D, t_min, k_flange - у всех способов
    вместе и только у литья в песок): K перекалибруется по тем же машинам, LOO, и масса примеров KV-3 (frame3: песок, точное литьё
    КНР, печать) с перекалиброванным K - «согласованная» чувствительность концепций к правилу стенки; 3) второй параметр вместе с K
    (t_min или k_D песка по сетке WALL_GRID): лучший по выборке и LOO - показать, идентифицируется ли правило стенки по машинам"""
    ind = [e for e in db["engines"] if e["use"] == "calibration" and e["practice"] == "industrial"]
    ms = [cal_mass(e) for e in ind]
    saved = copy.deepcopy(PROC)

    def _restore():
        PROC.clear()
        PROC.update(copy.deepcopy(saved))

    def _parts(es=ind):
        return [(lambda r, s, g, f: (r, s, f))(*engine_model_parts(e)) for e in es]

    def _examples(K):
        out = {}
        for proc in ("cast_sand", "cast_invest", "lpbf"):
            g = size_from_passport(kv3_spec(process=None if proc == "cast_sand" else proc))
            out[proc] = evaluate(g, K=K, sigma_log=0.0)["total_kg"]
        return out
    try:
        share = {e["id"]: wall_governing_share(size_from_passport(e)) for e in ind}
        P0 = _parts()
        K0, rows0 = _loo_rows(P0, ms)
        ex0 = _examples(K0)
        pert = []
        for key in ("k_D", "t_min", "k_flange"):
            for scope in ("all", "cast_sand"):
                for f in WALL_FACTORS:
                    for pn, pv in PROC.items():
                        if scope == "all" or pn == "cast_sand":
                            pv[key] = saved[pn][key] * f
                    Pk = _parts()
                    Kk, rk = _loo_rows(Pk, ms)
                    ex = _examples(Kk)
                    ex_fixK = _examples(K0)
                    _restore()
                    pert.append(dict(param=key, scope=scope, factor=f, K=round(Kk, 4), K_ratio=round(Kk / K0, 4),
                                     loo_rms_pct=round(_stats([r[2] for r in rk])["rms_pct"], 2),
                                     err_insample_pct={e["id"]: round(100 * (_pred(p, Kk) / m - 1), 1) for e, p, m in zip(ind, Pk, ms)},
                                     kv3_total_d_pct={k: round(100 * (ex[k] / ex0[k] - 1), 2) for k in ex},
                                     kv3_total_d_pct_K_fixed={k: round(100 * (ex_fixK[k] / ex0[k] - 1), 2) for k in ex}))
        two = []
        for key in ("t_min", "k_D"):
            grid = []
            for f in WALL_GRID:
                PROC["cast_sand"][key] = saved["cast_sand"][key] * f
                Pk = _parts()
                _restore()
                Kf = fit_K(Pk, ms)
                grid.append(dict(factor=f, K=round(Kf, 4), parts=Pk,
                                 rss_log=sum((math.log(_pred(p, Kf) / m)) ** 2 for p, m in zip(Pk, ms))))
            best = min(grid, key=lambda x: x["rss_log"])
            loo = []
            for i in range(len(ind)):
                def rss_wo(gr, i=i):
                    pp = [p for j, p in enumerate(gr["parts"]) if j != i]
                    mm = [m for j, m in enumerate(ms) if j != i]
                    Kf = fit_K(pp, mm)
                    return sum((math.log(_pred(p, Kf) / m)) ** 2 for p, m in zip(pp, mm)), Kf
                gi = min(grid, key=lambda gr: rss_wo(gr)[0])
                Ki = rss_wo(gi)[1]
                loo.append(dict(id=ind[i]["id"], factor=gi["factor"], K=round(Ki, 4),
                                err_pct=round(100 * (_pred(gi["parts"][i], Ki) / ms[i] - 1), 1)))
            two.append(dict(param=key, grid=[dict(factor=g["factor"], K=g["K"], rss_log=round(g["rss_log"], 5)) for g in grid],
                            best_factor=best["factor"], best_value=round(saved["cast_sand"][key] * best["factor"], 5),
                            best_at_grid_edge=best["factor"] in (WALL_GRID[0], WALL_GRID[-1]), loo=loo,
                            loo_rms_pct=round(float(np.sqrt(np.mean([(x["err_pct"] / 100.0) ** 2 for x in loo]))) * 100, 2)))
    finally:
        _restore()
    return dict(governing_share=share, K=round(K0, 4), loo_rms_pct=round(_stats([r[2] for r in rows0])["rms_pct"], 2),
                kv3_examples_kg={k: round(v, 1) for k, v in ex0.items()}, perturbations=pert, two_param=two,
                note=("K и правило стенки литья в песок у машин калибровки почти вырождены: стенку задаёт в основном k_D·D, поэтому "
                      "правка правила стенки без перекалибровки K (kv3_total_d_pct_K_fixed) завышает её влияние на концепции; "
                      "согласованная чувствительность - kv3_total_d_pct (K перекалиброван). two_param: второй параметр стенки песка "
                      "вместе с K по трём машинам; лучший на краю сетки или нефизичный - правило стенки по массам машин не "
                      "идентифицируется, принят один параметр K"))


# =========================================================================== проверки и примеры
def _fleet_packages():
    """удельная масса пакетов по паспортам fleet (кг/кВт): чтение, без правки"""
    rows = []
    for fn in sorted(os.listdir(F_FLEET)):
        if not fn.endswith(".json"):
            continue
        d = json.load(open(os.path.join(F_FLEET, fn)))
        for r in d.get("records", []):
            if r.get("pkg_kg") and r.get("power_kW"):
                rows.append(dict(model=r.get("model", d.get("model")), variant=r.get("variant"), P_kW=r["power_kW"], pkg_kg=r["pkg_kg"],
                                 kg_per_kW=round(r["pkg_kg"] / r["power_kW"], 2), engine_kg=r.get("engine_kg"),
                                 source=f"routes/gtu/fleet/{fn}"))
    return rows


def kv3_spec(practice="industrial", geom=True, **over):
    """KV-3 простой цикл по frame3_point_results.json: 25,55 кг/с, π 4,49 × 3,007, вал 14 950 об/мин, осевая турбина 3 ступени.
    geom=True (v2, model_fixes п. 17) - диаметры колёс D2, средний диаметр турбины и высота последней лопатки frame3 (та же
    геометрия, что у моста блоки -> модель массы); geom=False - размерный путь модели массы (λ 0,68, ψ) - его проверка frame3_sizing"""
    p = json.load(open(F_FRAME3_POINT))
    cyc = p["cycle"]["frame3"]
    s1, s2 = p["stage1"], p["stage2"]
    z = int(p["turbine"]["selected_z"])
    opt = p["turbine"]["options"][str(z)]
    c1, c2, tg = dict(type="C", sides=2, pi=s1["PR"]), dict(type="C", sides=1, pi=s2["PR"]), dict(type="A", n=z)
    if geom:
        c1["D2"], c2["D2"] = s1["D2_m"], s2["D2_m"]
        tg.update(Dm=opt["Dm"], h_last=opt["stages"][-1]["h_exit_m"])
    spec = dict(id="kv3_simple", name="KV-3 простой (frame3)", practice=practice, P_kW=cyc["P_shaft_kW"], eta_pct=round(100 * cyc["eff_el"], 2),
                m_air_kg_s=s1["m_total_kg_s"], PR=round(s1["PR"] * s2["PR"], 3), T_exh_C=cyc["EGT_C"],
                comp=[c1, c2], turb_gg=tg, turb_pt=None, rpm_gg=s1["n_rpm"], rpm_pt=None,
                combustor=dict(kind="annular", n_inj=12), bearings=dict(kind="oil_pkg", n_radial=2, n_thrust=1),
                frame=dict(L=None))
    spec.update(over)
    return spec


def checks(db, cal):
    out = {}
    calk = {k: dict(K=v["K"], sigma_log=v["loo"]["rms_log"]) for k, v in cal["per_practice"].items()}
    # 1. KG2-3 (радиальная промышленная, проверка)
    kg = next(e for e in db["engines"] if e["id"] == "kg2_3")
    spec = dict(kg, T4_K=1150.0, combustor=dict(kind="silo", n_inj=1))
    g = size_from_passport(spec)
    ev = evaluate(g, cal=calk)
    out["kg2_3_radial"] = dict(real_kg=kg["mass_kg"], pred_kg=ev["engine_full_kg"], band_kg=[ev["total_lo_kg"], ev["total_hi_kg"]],
                               err_pct=round(100 * (ev["engine_full_kg"] / kg["mass_kg"] - 1), 1), dims=g["dims"],
                               note="π 4,0 и T4 1150 K - оценка (в источнике нет); единственная найденная масса всё-радиальной промышленной машины")
    # 1а. Taurus 60 (v2, model_fixes п. 13): масса двигателя без рамы против паспорта 3290 кг («Gas Turbine Assembly», TPS стр. 9);
    # рама модуля модели - отдельно (оценка без калибровки), в сравнение с паспортом двигателя не входит
    t60 = next((t for t in cal["table"] if t["id"] == "taurus60_md"), None)
    if t60:
        e60 = next(e for e in db["engines"] if e["id"] == "taurus60_md")
        g60 = size_from_passport(e60)
        fr60 = block_cradle(g60["dims"]["L_engine"], t60["pred_insample_kg"])["mass_kg"]
        out["taurus60_engine"] = dict(real_engine_kg=t60["mass_kg"], model_engine_insample_kg=t60["pred_insample_kg"],
                                      model_engine_loo_kg=t60["pred_loo_kg"],
                                      err_insample_pct=round(100 * (t60["pred_insample_kg"] / t60["mass_kg"] - 1), 1),
                                      err_loo_pct=t60["err_loo_pct"], model_frame_kg=round(fr60, 1), L_engine_m=g60["dims"]["L_engine"],
                                      note="сравнение по массе двигателя без рамы (engine_full_kg = ротор + K·неподвижная + трубы и "
                                           "уплотнения); рама модуля (0,08 опираемой + 60 кг/м, оценка) - отдельно и в паспортную "
                                           "массу двигателя не входит")
    # 2. frame3: размеры по паспортному пути против геометрии frame3
    p = json.load(open(F_FRAME3_POINT))
    g3 = size_from_passport(kv3_spec(geom=False))
    out["frame3_sizing"] = dict(D2_model=[g3["dims"]["comp1"]["D2"], g3["dims"]["comp2"]["D2"]], D2_frame3=[p["stage1"]["D2_m"], p["stage2"]["D2_m"]],
                                D2_err_pct=[round(100 * (g3["dims"]["comp1"]["D2"] / p["stage1"]["D2_m"] - 1), 1),
                                            round(100 * (g3["dims"]["comp2"]["D2"] / p["stage2"]["D2_m"] - 1), 1)],
                                turb_Dm_model=g3["dims"]["turb_gg"]["Dm"],
                                turb_Dm_frame3=p["turbine"]["options"][str(p["turbine"]["selected_z"])]["Dm"],
                                note="проверка размерного пути: λ 0,68 (среднее двух ступеней frame3) против своих λ ступеней")
    # 3. рекуператор Mercury 50: модель первичной поверхности против разности пакетов Mercury 50 - Centaur 50
    m_air = 17.69 / 1.015
    C_air = m_air * 1.07
    for eps in (0.85, 0.90):
        Aa = hx_area(eps=eps, C_min_kW_K=C_air, U_W_m2K=143.2, Cr=1 / 1.08)
        rows = [block_hx(dict(type="psr", A_m2=Aa), lv)["mass_kg"] for lv in (0, 1, 2)]
        out.setdefault("mercury50_recuperator", {})[f"eps_{eps}"] = dict(A_m2=round(Aa, 1), mass_lo_mid_hi_kg=[round(x) for x in rows])
    out["mercury50_recuperator"].update(package_delta_kg=45700 - 37785, U_basis="U 143,2 Вт/(м²·К) - фольга organic/cycles (hx foil)",
                                        eps_basis="ε рекуператора Mercury 50 не опубликован в открытых источниках - 0,85 и 0,90 оценка",
                                        verdict="модель должна давать меньше разности пакетов (в разность входят газоходы, удлинение пакета, "
                                                "разница двигателей)")
    # 4. SGT-A05: граница Siemens
    a05 = next(t for t in cal["table"] if t["id"] == "sgta05_kb5")
    out["sgta05_bound"] = dict(siemens_upper_kg=766, centrax_kg=800, pred_loo_kg=a05["pred_loo_kg"])
    # 5. удельные массы пакетов fleet (кг/кВт) и отношения «модуль / двигатель»
    pk = _fleet_packages()
    out["fleet_packages_kg_per_kW"] = dict(min=min(r["kg_per_kW"] for r in pk), max=max(r["kg_per_kW"] for r in pk), n=len(pk), rows=pk)
    out["skid_to_engine"] = [dict(id=x["id"], ratio=round(x["mass_kg"] / x["engine_kg"], 2)) for x in db["packages"] if x.get("engine_kg")]
    return out


def examples(cal):
    """KV-3 простой (frame3) и KV-3 + рекуператор 0,90 + подогрев «как есть» (organic/cycles, компрессор KV-3 π 13,5) при разных
    способах изготовления корпусов, сердцевинах рекуператора и подшипниках: масса, кВт/кг, КПД на клеммах, КПД на тонну; фронт Парето
    строится внутри промышленной K (авиационная практика - нижняя граница массы, отдельно)"""
    calk = {k: dict(K=v["K"], sigma_log=v["loo"]["rms_log"]) for k, v in cal["per_practice"].items()}
    items = []
    PROC_RU = {"cast_sand": "литьё в песок", "cast_invest": "точное литьё КНР", "lpbf": "печать LPBF", "forged_fab": "авиац. практика"}
    simple = [("industrial", "cast_sand", "oil_pkg"), ("industrial", "cast_sand", "magnetic"), ("industrial", "cast_invest", "oil_pkg"),
              ("industrial", "lpbf", "oil_pkg"), ("industrial", "lpbf", "magnetic"), ("aero", "forged_fab", "oil_pkg")]
    for pr, proc, bk in simple:
        sp = kv3_spec(pr, bearings=dict(kind=bk, n_radial=2, n_thrust=1), process=None if proc in ("cast_sand", "forged_fab") else proc)
        sp["name"] = f"KV-3 простой; {PROC_RU[proc]}; {'масло пакета' if bk == 'oil_pkg' else 'магнитные'}"
        ev = evaluate(size_from_passport(sp), cal=calk)
        ev.update(process=proc, concept="простой", eta_basis="КПД на клеммах frame3 (cycle.frame3.eff_el)")
        items.append(ev)
    try:
        cy = json.load(open(F_CYCLES))
        r = next(x for x in cy["results"] if x.get("key") == "R90-ic-RH-ibc-none-none")["pr135"]
        A_foil = r["hx"]["foil"][0]["A_m2"]
        A_lpbf = r["hx"]["lpbf"][0]["A_m2"]
        for proc in ("cast_sand", "lpbf"):
            for typ, Aa in (("psr", A_foil), ("tpms_print", A_lpbf), ("plate_print", A_lpbf)):
                sp = kv3_spec("industrial", process=None if proc == "cast_sand" else proc)
                sp.update(name=f"KV-3 + рекуп. 0,90 + подогрев (как есть); {PROC_RU[proc]}; сердцевина {typ}", m_air_kg_s=r["W_air"],
                          P_kW=r["W_air"] * r["w_kJkg"], eta_pct=round(100 * r["eff_el"], 2), T_exh_C=r["T_rec_in_C"],
                          hx=[dict(name="рекуператор", type=typ, A_m2=Aa)])
                ev = evaluate(size_from_passport(sp), cal=calk)
                ev.update(process=proc, concept="рекуператор 0,90 + подогрев", eta_basis="КПД на клеммах organic/cycles (pr135.eff_el)",
                          note=("межтурбинная камера подогрева отдельным блоком не добавлена (её корпус - внутри корпуса турбины, оценка); "
                                "турбина в размерах - перепад до входа в рекуператор; поверхность рекуператора - organic/cycles (hx foil / lpbf A_m2)"))
                items.append(ev)
    except (OSError, StopIteration, KeyError):
        pass
    for ev in items:
        ev.pop("rows", None)
    ind = [i for i, ev in enumerate(items) if ev["practice"] == "industrial"]
    front = [ind[j] for j in pareto_front([items[i] for i in ind])]
    return dict(items=items, pareto_industrial_idx=front, pareto_industrial=[items[i]["name"] for i in front],
                best_kpd_per_t_industrial=max((items[i] for i in ind), key=lambda e: e["kpd_per_t"])["name"],
                note="фронт и лучший «КПД на тонну» - только внутри промышленной K; авиационная практика - нижняя граница массы")


def _sha(path):
    try:
        return hashlib.sha256(open(path, "rb").read()).hexdigest()[:16]
    except OSError:
        return None


def build():
    db = json.load(open(DB_FILE))
    t0 = datetime.datetime.now()
    cal = calibrate(db)
    cal["wall_rule_coupling"] = wall_rule_coupling(db)     # v2, п. 14: согласование K с правилом стенки (A_BASIS['k_cal'])
    chk = checks(db, cal)
    ex = examples(cal)
    eng_db = []
    for e in db["engines"] + db["reference_only"]:
        eng_db.append(dict(id=e["id"], name=e["name"], practice=e["practice"], use=e.get("use", "reference"), mass_kg=e["mass_kg"],
                           P_kW=e["P_kW"], kW_per_kg=round(e["P_kW"] / e["mass_kg"], 3), eta_pct=e.get("eta_pct"),
                           status="; ".join(sorted({v["status"] for v in (e.get("sources") or {"s": e.get("source", {})}).values() if v.get("status")}))))
    res = dict(
        title="Модель массы агрегата-заменителя по блокам, калиброванная по реальным двигателям (уровень облика)",
        method=("блоки массы по размерам и материалам (колёса - коэффициент формы CAD frame3, осевые ступени - диск + лопатки, корпуса - стенка "
                "по давлению, материалу и способу изготовления, камера по объёму, теплообменники по поверхности и стенке, подшипники, рама); "
                "размеры по паспорту - 0D-термодинамика с постоянными свойствами; калибровка: m = Σ ротор + K_практики·Σ неподвижная, "
                "МНК в логарифмах, проверка исключением по одной машине (LOO) и сравнение со степенной зависимостью от мощности"),
        software="Python 3, numpy, scipy (minimize_scalar)",
        date=DATE, status="оценка уровня облика: калибровка по 8 двигателям (3 промышленных, 5 авиационных); блоковое деление массы не проверено "
        "по реальным машинам (известны только итоги); теплообменники и рама не калиброваны (полоса)",
        inputs=dict(db=os.path.relpath(DB_FILE, REPO), db_sha16=_sha(DB_FILE), frame3_point=os.path.relpath(F_FRAME3_POINT, REPO),
                    frame3_geom=os.path.relpath(F_FRAME3_GEOM, REPO), cycles=os.path.relpath(F_CYCLES, REPO), fleet=os.path.relpath(F_FLEET, REPO),
                    densities="routes/gtu/funnel/make_model.py: MAT[*].rho", code_sha16=_sha(os.path.abspath(__file__))),
        assumptions=dict(A={k: v for k, v in A.items()}, basis=A_BASIS, rho=RHO, rho_basis=RHO_BASIS, allow_MPa=ALLOW, process=PROC,
                         v21=dict(fixes=V21_FIXES, allow_MPa=ALLOW_V21, allow_status=ALLOW_V21_STATUS, trad_plus=TRAD_PLUS),
                         process_basis=PROC_BASIS, practice=PRACTICE, hx_types=HX_TYPES, k_cf_frame3=K_CF),
        criterion=dict(name="КПД на тонну", formula="КПД, % / масса агрегата-заменителя, т",
                       mass_scope="двигатель + камера + теплообменники + корпус и рама модуля; генератор, редуктор, вход и выхлоп пакета не входят",
                       also=["КПД", "масса", "кВт/кг (мощность на валу / масса)", "фронт Парето КПД - масса"]),
        database=dict(engines=eng_db, packages=db["packages"], not_used=db["not_used"], legend=db["status_legend"]),
        calibration=cal, checks=chk, examples=ex,
        how_to_use=("import mass_model as MM; g = MM.size_from_passport(spec) (spec - как запись mass_db.json или MM.kv3_spec()); "
                    "ev = MM.evaluate(g) -> total_kg, total_lo_kg/total_hi_kg, kW_per_kg, kpd_per_t; свои блоки: g['rows'] - список строк "
                    "MM.block_* (группы rotor/static/hx/bearings/frame), g['hx'] - [dict(type, A_m2)], g['bearings'] - dict(kind); "
                    "MM.pareto_front(list_of_evaluations)"),
        not_done=[
            "нет открытой массы двигателя с центробежным компрессором и современной радиальной схемой (OPRA OP16, Kawasaki M1A, Capstone - только пакеты); "
            "K промышленной практики получен на осевых Solar и переносится на центробежные KV по допущению; единственная проверка - KG2-3 (1970-е, "
            "π и T4 приняты)",
            "доли блоков (ротор / корпуса / камера) не сверены с реальными машинами - известны только итоговые массы",
            "теплообменники не калиброваны по реальной массе (открыта только разность пакетов Mercury 50 - Centaur 50 как верхняя граница)",
            "рама модуля - оценка без калибровки (рамы пакетов Solar включают маслосистему, пуск, кожух - не отделить)",
            "печатные и литые КНР корпуса считаются стенкой своего способа, но множитель K - промышленной или авиационной практики: "
            "реальная масса печатной оболочки лежит между ними (показаны обе)",
            "двухвальный LM6000 сведён к средней линии на каждую группу ступеней; LM2500 и LM2500+ - силовая турбина принята 6-ступенчатой 3600 об/мин",
            "хосты geaerospace.com, wikipedia.org, vericor.com, motorsich.com, trid.trb.org, cloudfront Capstone не разрешены сетью сессии - "
            "их числа только по выдержке поиска",
        ],
        runtime_s=round((datetime.datetime.now() - t0).total_seconds(), 2),
    )
    return res


def main():
    res = build()
    with open(OUT_FILE, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    cal = res["calibration"]
    for pr, v in cal["per_practice"].items():
        print(f"{pr:10s} n={v['n']} K={v['K']:.3f}  in-sample rms {v['insample']['rms_pct']:.1f} %  LOO rms {v['loo']['rms_pct']:.1f} %, "
              f"max {v['loo']['max_abs_pct']:.1f} %")
    for t in cal["table"]:
        print(f"  {t['id']:14s} real {t['mass_kg']:7.0f}  LOO {t['pred_loo_kg']:8.0f} ({t['err_loo_pct']:+.1f} %)  rotor {t['rotor_share_pct']:.0f} %")
    for ev in res["examples"]["items"]:
        print(f"  {ev['name'][:70]:70s} {ev['total_kg']:7.0f} кг [{ev['total_lo_kg']:.0f}-{ev['total_hi_kg']:.0f}]  "
              f"{ev.get('kW_per_kg', 0):.2f} кВт/кг  КПД/т {ev.get('kpd_per_t', 0):.2f}")
    print("записано", os.path.relpath(OUT_FILE, REPO))


if __name__ == "__main__":
    main()
