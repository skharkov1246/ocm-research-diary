#!/usr/bin/env python3
"""Утилизация тепла выхлопа: ТЭЦ (горячая вода) и ORC - отдельно от двигателя (решение владельца 03.12.2026, п. 2).

Решение владельца: модуль ТЭЦ / ORC - отдельный; электрический КПД и использование топлива - раздельно; масса модуля - отдельно
от «КПД на тонну» двигателя (в отбор не входит); паротурбинного цикла нет. Ориентир владельца: ORC +1,4…1,8 МВт (39,5…41,2 %
электрический), тепло до 120 / 90 °C -> 81,9 / 85,6 % использования топлива (класс Taurus 60).

Модель (оценка уровня облика, каждое число - из расчёта ниже):
  - состав выхлопа - полное сгорание метана в сухом воздухе (Cantera gri30: N2, O2, Ar, CO2, H2O) при отношении топливо / воздух
    из блоков (fuel_kg_s / G_air); подготовка топлива (риформинг) состав почти не меняет - не учитывается (оценка);
  - тепло Q = m_выхлопа · (h(T_выхлопа) - h(T_уходящих)) при постоянном составе, давление 1,013 бар; конденсации нет
    (точка росы выхлопа ГТУ с избытком воздуха 3-4 - около 40-45 °C, ниже 90 °C; оценка);
  - потери теплообменника утилизатора в окружающую среду - доля LOSS 2 % от Q (оценка: изоляция котла-утилизатора);
  - топливо - P_эл / η_эл (LHV), использование топлива = (P_эл + Q · (1 - LOSS)) / Q_топлива;
  - ORC: газ охлаждается до T_ORC_OUT 170 °C (испаритель органического цикла с промежуточным масляным контуром; оценка), мощность
    ORC = η_ORC · Q_ORC, η_ORC - параметр (по умолчанию 0,18…0,22 - полоса, оценка для органического цикла с горячим источником
    450-550 °C), электрический КПД «+ORC» = (P_эл + P_ORC) / Q_топлива;
  - массы модулей - оценки по удельной массе (ORC_KG_PER_KW на кВт ORC, HEAT_KG_PER_KW на кВт тепла), не проверено: нужен
    запрос поставщику; в «КПД на тонну» двигателя не входят.
Ревью 04.12.2026 (README процесса, раздел v2, «Ревью»):
  - КПД ORC масштабируется множителем Карно источника: полоса 0,18…0,22 обоснована для газа 510 -> 170 °C (опора класса Taurus 60);
    при другой температуре выхлопа η_ORC = полоса · (1 - T_конд/T_лог)/(1 - T_конд/T_лог,опора), T_лог - среднелогарифмическая
    температура газа от выхлопа до 170 °C, конденсация 40 °C (CARNOT_T_COND_C); множитель не больше 1 (выше опоры полоса не
    поднимается - оценка). У рекуперированных схем с выхлопом 170-450 °C прежняя полоса завышала ORC;
  - вода в выхлопе: впрыск / пар риформинга (water_t_h блоков) входит в состав выхлопа (больше теплоёмкость и тепло);
  - обращённый цикл Брайтона (IBC): тепло берётся там, где оно есть, - газ за турбиной IBC до max(уходящие, T охладителя IBC)
    (охладитель IBC частично заменяется водогрейным теплообменником; его воздушная часть остаётся для остатка до T_cool) плюс газ
    за компрессором IBC до уходящих; ORC - так же, с газом за турбиной IBC. Прежде тепло бралось только за компрессором IBC
    (200-260 °C), и использование топлива у IBC было занижено почти вдвое (энергобаланс не замыкался).

Сверка с ориентиром владельца (класс Taurus 60: 21,8 кг/с, 510 °C, 5,67 МВт, 31,5 %) - test_process.py, test_heat_recovery_*:
без потерь 83,0 / 86,8 %, с потерями 2 % - 81,9 / 85,7 %, ORC 1,43…1,75 МВт, 39,5…41,2 %.

  python3 heat_recovery.py --m 21.8 --T 510 --P 5670 --eta 31.5      # один расчёт (stdout JSON)
"""
import argparse
import json
import sys

LHV_CH4 = 50.025e6          # Дж/кг, низшая теплота сгорания метана (NIST, 802,3 кДж/моль / 16,04 г/моль)
P_ATM = 101325.0
T_HEAT_OUT_C = (120.0, 90.0)   # температура уходящих газов при отпуске тепла (ориентир владельца 03.12.2026)
T_ORC_OUT_C = 170.0          # газ за испарителем ORC (оценка)
ETA_ORC = (0.18, 0.22)       # КПД ORC: тепло газа -> электроэнергия, полоса (оценка)
LOSS = 0.02                  # потери утилизатора в окружающую среду, доля тепла (оценка)
CARNOT_T_COND_C = 40.0       # конденсация ORC для множителя Карно источника (оценка; воздушный конденсатор)
ETA_ORC_REF_SRC_C = 510.0    # источник, для которого обоснована полоса ETA_ORC (класс Taurus 60, ориентир владельца)
V2_ORC_CARNOT = True         # ревью 04.12.2026: масштаб η_ORC по множителю Карно источника (False - полоса при любой температуре)
V2_WATER = True              # ревью: вода впрыска / риформинга - в составе выхлопа
V2_IBC_SOURCE = True         # ревью: у IBC тепло - за турбиной IBC (до T охладителя) и за компрессором IBC
ORC_KG_PER_KW = 12.0         # масса модуля ORC (испаритель, турбина-генератор, конденсатор воздушный, рама), кг/кВт эл. - оценка, не проверено
HEAT_KG_PER_KW = 2.5         # масса водогрейного котла-утилизатора, кг/кВт тепла - оценка, не проверено
FLAG = "массы модулей утилизации - оценка по удельной массе, не проверено (нужен запрос поставщику)"
AIR = {"N2": 0.78084, "O2": 0.20946, "AR": 0.00934, "CO2": 0.00036}     # сухой воздух, мольные доли

_GAS = None


def _gas():
    global _GAS
    if _GAS is None:
        import cantera as ct
        _GAS = ct.Solution("gri30.yaml")
    return _GAS


def exhaust_Y(far, y_water=0.0):
    """массовые доли продуктов полного сгорания CH4 + 2 O2 -> CO2 + 2 H2O в воздухе при отношении топливо / воздух far (по массе);
    y_water - массовая доля добавочного водяного пара в выхлопе (впрыск, риформинг; ревью 04.12.2026)"""
    gas = _gas()
    gas.TPX = 300.0, P_ATM, AIR
    Mair = gas.mean_molecular_weight
    n_air = 1.0 / Mair                       # кмоль воздуха на кг
    n_f = far / 16.043                       # кмоль CH4 на кг воздуха
    n = {k: v * n_air for k, v in AIR.items()}
    if 2.0 * n_f > n["O2"]:
        raise ValueError(f"far {far}: топлива больше стехиометрии")
    n["O2"] -= 2.0 * n_f
    n["CO2"] = n.get("CO2", 0.0) + n_f
    n["H2O"] = 2.0 * n_f
    tot = sum(n.values())
    gas.TPX = 300.0, P_ATM, {k: v / tot for k, v in n.items()}
    Y = gas.Y.copy()
    if y_water > 0.0:
        Y = Y * (1.0 - y_water)
        Y[gas.species_index("H2O")] += y_water
    return Y


def carnot_k(T_src_C, T_out_C=T_ORC_OUT_C, T_cond_C=CARNOT_T_COND_C, T_ref_C=ETA_ORC_REF_SRC_C):
    """множитель КПД ORC по источнику: (1 - T_конд/T_лог) / (1 - T_конд/T_лог,опора), T_лог - среднелогарифмическая температура газа
    от T_src до T_out (K); не больше 1"""
    import math

    def tlm(a, b):
        a, b = a + 273.15, b + 273.15
        return (a - b) / math.log(a / b) if abs(a - b) > 1e-6 else a
    if T_src_C <= T_out_C + 1.0:
        return 0.0
    Tc = T_cond_C + 273.15
    return min(1.0, (1.0 - Tc / tlm(T_src_C, T_out_C)) / (1.0 - Tc / tlm(T_ref_C, T_out_C)))


def dew_point_C(Y):
    """точка росы выхлопа при 1 атм по парциальному давлению воды (Антуан, вода 1-100 °C) - проверка «конденсации нет»"""
    import math
    gas = _gas()
    gas.TPY = 400.0, P_ATM, Y
    x = gas.X[gas.species_index("H2O")]
    pw = x * P_ATM / 133.322                     # мм рт. ст.
    if pw <= 0:
        return None
    return 1730.63 / (8.07131 - math.log10(pw)) - 233.426


def _dh(Y, T1_C, T2_C):
    """h(T1) - h(T2), Дж/кг, состав Y постоянный, давление 1 атм"""
    gas = _gas()
    gas.TPY = T1_C + 273.15, P_ATM, Y
    h1 = gas.enthalpy_mass
    gas.TPY = T2_C + 273.15, P_ATM, Y
    return h1 - gas.enthalpy_mass


def recover(m_exh, T_exh_C, P_el_kW, eta_el_pct, far=None, T_heat_out_C=T_HEAT_OUT_C, T_orc_out_C=T_ORC_OUT_C, eta_orc=ETA_ORC,
            loss=LOSS, m_water=0.0, ibc=None):
    """тепло и ORC по выхлопу. m_exh - расход выхлопа, кг/с; T_exh_C - температура выхлопа (после рекуператора, если он есть);
    P_el_kW, eta_el_pct - электрическая мощность и КПД двигателя; far - топливо / воздух (по массе; None - из баланса топлива
    P_el / η_эл / LHV и расхода выхлопа); m_water - пар впрыска / риформинга в выхлопе, кг/с; ibc - обращённый цикл Брайтона на
    выхлопе: dict(T_t_out_C, T_cool_C) - газ за турбиной IBC и за охладителем IBC (T_exh_C - тогда газ за компрессором IBC).
    Возврат - словарь режимов «только эл.», «+ORC», «+тепло»"""
    Q_fuel = P_el_kW / (eta_el_pct / 100.0)                  # кВт
    m_f = Q_fuel * 1e3 / LHV_CH4
    yw = min(max(m_water / m_exh, 0.0), 0.5) if (V2_WATER and m_water) else 0.0
    if far is None:
        far = m_f / max(m_exh * (1.0 - yw) - m_f, 1e-9)
    Y = exhaust_Y(far, yw)

    def q_path(T_out):
        """тепло газа до T_out, кВт: у IBC - за турбиной IBC до max(T_out, T_cool) и за компрессором IBC до T_out"""
        q = 0.0
        if ibc and V2_IBC_SOURCE:
            Tt, Tc = ibc["T_t_out_C"], ibc["T_cool_C"]
            if Tt > max(T_out, Tc):
                q += m_exh * _dh(Y, Tt, max(T_out, Tc))
        if T_exh_C > T_out:
            q += m_exh * _dh(Y, T_exh_C, T_out)
        return q / 1e3 * (1.0 - loss)
    heat = {}
    for T in T_heat_out_C:
        Q = q_path(T)
        heat[f"{T:.0f}"] = dict(Q_kW=round(Q, 1), fuel_use_pct=round(100.0 * (P_el_kW + Q) / Q_fuel, 3))
    Q_orc = q_path(T_orc_out_C)
    T_src = max(T_exh_C, ibc["T_t_out_C"]) if (ibc and V2_IBC_SOURCE) else T_exh_C
    k_c = carnot_k(T_src, T_orc_out_C) if V2_ORC_CARNOT else 1.0
    eta_orc = [e * k_c for e in eta_orc]
    P_orc = [round(e * Q_orc, 1) for e in eta_orc]
    eta_orc_el = [round(100.0 * (P_el_kW + p) / Q_fuel, 3) for p in P_orc]
    Qmax = max(h["Q_kW"] for h in heat.values()) if heat else 0.0
    return {
        "только эл.": dict(eta_el_pct=round(eta_el_pct, 3), P_el_kW=round(P_el_kW, 1)),
        "+ORC": dict(Q_orc_kW=round(Q_orc, 1), P_orc_kW=P_orc, eta_el_pct=eta_orc_el, eta_orc=[round(e, 4) for e in eta_orc],
                     carnot_k=round(k_c, 4), T_src_C=round(T_src, 1), T_out_C=T_orc_out_C, module_t=round(ORC_KG_PER_KW * P_orc[-1] / 1e3, 2)),
        "+тепло": dict(heat, module_t=round(HEAT_KG_PER_KW * Qmax / 1e3, 2)),
        "inputs": dict(m_exh=m_exh, T_exh_C=T_exh_C, P_el_kW=P_el_kW, eta_el_pct=eta_el_pct, far=round(far, 6),
                       Q_fuel_kW=round(Q_fuel, 1), loss=loss, y_water=round(yw, 5), ibc=ibc,
                       dew_point_C=(round(dew_point_C(Y), 1) if dew_point_C(Y) is not None else None)),
        "flag": FLAG,
    }


def record_fields(r):
    """поля записи перебора (process_eval.evaluate) по результату блоков: отдельно от «КПД на тонну», в отбор не входят"""
    if not (r.get("W_exh") and r.get("EGT_C") is not None and r.get("P_el_kW") and r.get("eff_el")):
        return {}
    G, mf = r.get("G_air"), r.get("fuel_kg_s")
    far = (mf / G) if (G and mf) else None
    m_w = float(r.get("water_t_h") or 0.0) / 3.6
    ib = ((r.get("blocks") or {}).get("hx") or {}).get("ibc_result")
    ibc = None
    if ib and not ib.get("useless") and ib.get("T_t_out") and ib.get("T_cool"):
        ibc = dict(T_t_out_C=round(float(ib["T_t_out"]) - 273.15, 2), T_cool_C=round(float(ib["T_cool"]) - 273.15, 2))
    try:
        h = recover(float(r["W_exh"]), float(r["EGT_C"]), float(r["P_el_kW"]), float(r["eff_el"]), far=far, m_water=m_w, ibc=ibc)
    except (ValueError, ZeroDivisionError):
        return {}
    o, t = h["+ORC"], h["+тепло"]
    return dict(hr_orc_kW=o["P_orc_kW"], hr_eta_el_orc_pct=o["eta_el_pct"], hr_orc_module_t=o["module_t"], hr_orc_carnot_k=o["carnot_k"],
                hr_heat120_kW=t["120"]["Q_kW"], hr_fuel_use120_pct=t["120"]["fuel_use_pct"],
                hr_heat90_kW=t["90"]["Q_kW"], hr_fuel_use90_pct=t["90"]["fuel_use_pct"], hr_heat_module_t=t["module_t"],
                hr_source=("IBC: за турбиной IBC до T охладителя + за компрессором IBC" if (ibc and V2_IBC_SOURCE) else "выхлоп"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--m", type=float, required=True, help="расход выхлопа, кг/с")
    ap.add_argument("--T", type=float, required=True, help="температура выхлопа, °C")
    ap.add_argument("--P", type=float, required=True, help="электрическая мощность, кВт")
    ap.add_argument("--eta", type=float, required=True, help="электрический КПД, %%")
    ap.add_argument("--loss", type=float, default=LOSS)
    a = ap.parse_args(argv)
    print(json.dumps(recover(a.m, a.T, a.P, a.eta, loss=a.loss), ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
