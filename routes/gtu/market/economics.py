#!/usr/bin/env python3
"""Compare full-load, electricity-only fuel bills for the Taurus 60 GS frame.

Run `python3 routes/gtu/market/economics.py` from any checkout to print the
default scenario. Set --prices (USD/GJ LHV) and --hours for a customer case.
Costs are undiscounted scenario values at equal generator-terminal output.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
FLEET = "routes/gtu/fleet/gtu_fleet_taurus60.json"
SIMPLE = "routes/gtu/process/process_aws_v23e_simple_k1_KV-3.json"
RECUP = "routes/gtu/process/recup_dropin_KV-3_a63a.json"
COMPACT_ID = "KV-3:007:00924263"
SIDE_FIT_ID = "KV-3:007:00952479"
HEAT_ID = "KV-3:010:00731158"
HEAT_001_ID = "KV-3:001:00937349"
HEAT_008_ID = "KV-3:008:00812745"
GJ_PER_MWH = 3.6


def load_inputs():
    paths = (FLEET, SIMPLE, RECUP)
    raw = {p: (ROOT / p).read_bytes() for p in paths}
    fleet, simple, recup = [json.loads(raw[p]) for p in paths]
    sources = {p: hashlib.sha256(raw[p]).hexdigest() for p in paths}
    reference, = [r for r in fleet["records"] if r["variant"] == "GS"]
    # 1 kJ/kWh = 0.001 GJ/MWh. The two OEM fields round independently.
    ref_rate = reference["heat_rate_kJ_kWh"] / 1000
    eta = reference["eff_pct"]
    if not math.isclose(100 * GJ_PER_MWH / ref_rate, eta, abs_tol=0.05):
        raise ValueError("Generator efficiency and the OEM heat rate disagree")
    if simple["kv"] != "KV-3" or simple["config"]["profile"] != "simple_k1":
        raise ValueError("Expected the KV-3 simple_k1 search")
    if simple["objective"]["objective"] != "eff" or simple["best"]["viol"] != 0:
        raise ValueError("Expected the feasible simple-cycle efficiency leader")

    best = simple["best"]
    cases = {
        "taurus60_gs": {
            "id": "Taurus 60 GS", "evidence": "Паспорт генераторной установки",
            "efficiency_pct_at_terminals": eta, "fuel_gj_lhv_per_mwh_e": ref_rate,
            "source": FLEET, "selection": "Паспортная точка GS, ISO, полная нагрузка",
            "oem_heat_rate_citation": reference["sources"]["heat_rate_kJ_kWh"],
        },
        "kv3_simple": {
            "id": best["uid"], "evidence": "Модель профиля simple_k1",
            "efficiency_pct_at_terminals": best["eff"], "model_mass_t": best["mass"],
            "fuel_gj_lhv_per_mwh_e": 100 * GJ_PER_MWH / best["eff"],
            "source": SIMPLE, "selection": "Лидер по электрическому КПД в сохранённой сводке simple_k1",
        },
    }

    rows = [r for r in recup["rows"] if r["feasible"] and r["reproduced"] and r["on_front"]]
    compact, = [r for r in rows if r["uid"] == COMPACT_ID]
    side, = [r for r in rows if r["uid"] == SIDE_FIT_ID]
    heat, = [r for r in rows if r["uid"] == HEAT_ID]
    heat_001, = [r for r in rows if r["uid"] == HEAT_001_ID]
    heat_008, = [r for r in rows if r["uid"] == HEAT_008_ID]
    peak = max(rows, key=lambda r: r["eff_el"])
    for key, row, rule in (
        ("kv3_recup_compact", compact, "Зафиксированная точка фронта КПД–масса из разбора посадки a63a"),
        ("kv3_recup_side", side, "Сравнительный вариант с боковым размещением в номинальной ширине рамы"),
        ("kv3_recup_heat", heat, "Сравнительный вариант с большей долей теплового потенциала выхлопа"),
        ("kv3_recup_peak", peak, "Максимальный КПД в сохранённых воспроизведённых точках фронта a63a"),
        ("kv3_recup_heat_001", heat_001, "Боковой отбор с сохранением ≥90% потенциала выхлопа выше 120 °C"),
        ("kv3_recup_heat_008", heat_008, "Боковой отбор с сохранением ≥90% потенциала выхлопа выше 120 °C"),
    ):
        fit = row["dropin"]
        if not fit["package"].startswith("Taurus 60 (генератор)"):
            raise ValueError(f"{row['uid']} has a different reference package")
        gas_rate = 100 * GJ_PER_MWH / row["eff_el"]
        package = fit["pkg_fit"]
        cases[key] = {
            "id": row["uid"], "evidence": "Модель профиля recup_k1",
            "efficiency_pct_at_terminals": row["eff_el"], "model_mass_t": row["mass_t"],
            "fuel_gj_lhv_per_mwh_e": gas_rate,
            "source": RECUP, "selection": rule,
            "side_layout_width_m": fit["pkg_fit"]["side_W_m"],
            "oem_package_width_m": fit["pkg_fit"]["pkg_LWH_m"][1],
            "exhaust_heat_above_120_c_relative_to_reference": fit["exh_heat_above_120C_x"],
            "passes_nominal_side_fit_fuel_and_heat90": (
                gas_rate < ref_rate and package["side_fits"] and package["H_fits"]
                and fit["exh_heat_above_120C_x"] >= .90
            ),
        }
    return reference["power_kW"] / 1000, cases, sources


def fuel_scenario(power_mw, hours, price, rates):
    """Rates use GJ of fuel (LHV) per MWh at generator terminals."""
    if not math.isfinite(hours) or not 0 <= hours <= 8760:
        raise ValueError("Hours must be between 0 and 8760 for this 365-day scenario")
    if not math.isfinite(price) or price < 0:
        raise ValueError("The fuel price must be finite and nonnegative")
    electricity = power_mw * hours
    reference = rates["taurus60_gs"]
    costs = {}
    for key, rate in rates.items():
        fuel = electricity * rate
        avoided_fuel = electricity * (reference - rate)
        costs[key] = {
            "annual_fuel_gj_lhv": round(fuel, 2),
            "fuel_usd_per_mwh_e": round(rate * price, 3),
            "annual_fuel_usd": round(fuel * price, 2),
            "annual_avoided_fuel_gj_lhv_vs_taurus": round(avoided_fuel, 2),
            "fuel_saving_usd_per_mwh_e_vs_taurus": round((reference - rate) * price, 3),
            "annual_fuel_saving_usd_vs_taurus": round(avoided_fuel * price, 2),
        }
    return {"full_load_hours": hours, "gas_price_usd_per_gj_lhv": price,
            "electricity_mwh_e": round(electricity, 2), "cases": costs}


def report(hours, prices):
    power_mw, cases, sources = load_inputs()
    rates = {k: v["fuel_gj_lhv_per_mwh_e"] for k, v in cases.items()}
    for case in cases.values():
        rate = case["fuel_gj_lhv_per_mwh_e"]
        case["avoided_fuel_pct_vs_taurus"] = round(100 * (1 - rate / rates["taurus60_gs"]), 3)
        case["fuel_gj_lhv_per_mwh_e"] = round(rate, 6)
    return {
        "scope": "Одинаковая электрическая выработка на клеммах в паспортной точке ISO, работа на полной нагрузке",
        "reference_electric_mw": power_mw,
        "source_sha256": sources,
        "cases": cases,
        "assumptions": [
            "Цены и годовые часы задаются сценарием. Часы означают работу на полной нагрузке и останов в оставшееся время.",
            "Модельные варианты условно выдают ту же мощность на клеммах. Достижение этой мощности и КПД на площадке требует подтверждения.",
            "Экономия положительна при меньшей топливной составляющей. Нулевая стоимость недоотпуска тепла предполагает электрогенерацию без оплачиваемого полезного тепла.",
            "Показатель тепла выхлопа выше 120 °C выражает отношение теплового потенциала, без привязки к отпуску тепла потребителю.",
            "Вне границ расчёта находятся частичная нагрузка, пуски, деградация, доступность, собственные нужды площадки, обслуживание и переоснащение.",
        ],
        "scenarios": [fuel_scenario(power_mw, h, p, rates) for h in hours for p in prices],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hours", type=float, nargs="+", default=[2000, 6000, 8000],
                        help="full-load operating hours/year; remaining hours offline")
    parser.add_argument("--prices", type=float, nargs="+", default=[3.0, 6.0, 12.0],
                        help="delivered gas price(s), USD/GJ on an LHV basis")
    args = parser.parse_args()
    try:
        result = report(args.hours, args.prices)
    except ValueError as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
