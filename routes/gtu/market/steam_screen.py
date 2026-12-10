"""Unfired saturated steam at full load for the shortlist, with boiler make-up."""
import argparse
import csv
import math
import json
import sys

import cantera as ct

from fit_screen import DETAILS, FLEET, GTU, screen

sys.path.insert(0, str(GTU / "process"))
import heat_recovery as hr

REFERENCE = "Taurus 60 GS"


def steam_properties(pressure_bar_abs, feed_c, approach_k):
    """Energies in J/kg relative to feedwater and economizer outlet."""
    water = ct.Water()
    pressure_pa = pressure_bar_abs * 1e5
    water.PQ = pressure_pa, 1
    sat_k, vapor_h = water.T, water.h
    if approach_k <= 0 or feed_c + 273.15 >= sat_k - approach_k:
        raise ValueError("Economizer outlet must lie between feedwater and saturation")
    water.TP = sat_k - approach_k, pressure_pa
    evap = vapor_h - water.h
    water.TP = feed_c + 273.15, pressure_pa
    return sat_k - 273.15, vapor_h - water.h, evap


def steam_capacity(flow, inlet_c, fractions, steam, stack_c, pinch_k):
    """Maximum steam flow in kg/s subject to stack temperature and evaporator pinch."""
    sat_c, water_dh, evap_dh = steam

    def gas_duty(outlet):
        return (1 - hr.LOSS) * flow * hr._dh(fractions, inlet_c, outlet) if inlet_c > outlet else 0.0

    stack_limit = gas_duty(stack_c) / water_dh
    pinch_limit = gas_duty(sat_c + pinch_k) / evap_dh
    return min(stack_limit, pinch_limit), "stack" if stack_limit < pinch_limit else "pinch"


def inputs():
    ref, = (r for r in json.loads(FLEET.read_bytes())["records"] if r["variant"] == "GS")
    selected = {r["uid"] for r in screen() if r["fuel_WH_heat90_pass"]}
    cases = [(REFERENCE, ref["heat_rate_kJ_kWh"] / 1000, ref["exh_flow_kg_s"], ref["exh_temp_C"])]
    for row in json.loads(DETAILS.read_bytes())["rows"]:
        if row["uid"] in selected:
            d = row["dropin"]
            cases.append((row["uid"], 360 / row["eff_el"], d["W_exh"], d["EGT_C"]))
    return ref["power_kW"] / 1000, cases


def results(pressures=(5, 11.31325, 20), pinches=(10, 15, 25), demands=(8, 12, 14),
            feed_c=105, approach_k=5, stack_c=120, boiler_eff=.90, hours=6000, gas_price=6):
    values = (*pressures, *pinches, *demands, feed_c, approach_k, stack_c, boiler_eff, hours, gas_price)
    if not all(math.isfinite(x) for x in values):
        raise ValueError("Inputs must be finite")
    if min(pressures) <= 0 or max(pressures) >= 220.64 or min(pinches) <= 0 or min(demands) < 0:
        raise ValueError("Specify subcritical positive pressures, positive pinches, and nonnegative steam demand")
    if not (0 < boiler_eff <= 1 and 0 <= hours <= 8784 and gas_price >= 0 and stack_c > feed_c):
        raise ValueError("Check boiler efficiency, annual hours, gas price and stack temperature above feedwater")
    power, cases = inputs()
    ref_hr = cases[0][1]
    result = []
    for pressure in pressures:
        steam = steam_properties(pressure, feed_c, approach_k)
        for pinch in pinches:
            for uid, heat_rate, flow, inlet in cases:
                fuel_kg_s = power * heat_rate / 3.6 * 1e6 / hr.LHV_CH4
                fractions = hr.exhaust_Y(fuel_kg_s / (flow - fuel_kg_s))
                capacity, limit = steam_capacity(flow, inlet, fractions, steam, stack_c, pinch)
                if uid == REFERENCE:
                    ref_capacity = capacity
                for demand in demands:
                    delta_steam = min(ref_capacity, demand / 3.6) - min(capacity, demand / 3.6)
                    delta_heat_mw = delta_steam * steam[1] / 1e6
                    turbine_saving = power * (ref_hr - heat_rate)
                    boiler_penalty = 3.6 * delta_heat_mw / boiler_eff
                    result.append(dict(
                        pressure_bar_abs=pressure, pinch_K=pinch, uid=uid, demand_t_h=demand,
                        steam_capacity_t_h=round(capacity * 3.6, 4), binding=limit,
                        lost_steam_vs_reference_t_h=round(delta_steam * 3.6, 4),
                        lost_useful_heat_MW=round(delta_heat_mw, 4),
                        turbine_fuel_saved_GJ_h=round(turbine_saving, 4),
                        boiler_extra_fuel_GJ_h=round(boiler_penalty, 4),
                        net_fuel_saved_USD_y=round((turbine_saving - boiler_penalty) * hours * gas_price)))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pressure-bar-abs", nargs="+", type=float, default=[5, 11.31325, 20])
    parser.add_argument("--pinch-k", nargs="+", type=float, default=[10, 15, 25])
    parser.add_argument("--demand-t-h", nargs="+", type=float, default=[8, 12, 14])
    parser.add_argument("--feed-c", type=float, default=105)
    parser.add_argument("--approach-k", type=float, default=5)
    parser.add_argument("--stack-c", type=float, default=120)
    parser.add_argument("--boiler-eff", type=float, default=.90)
    parser.add_argument("--hours", type=float, default=6000)
    parser.add_argument("--gas-usd-gj", type=float, default=6)
    args = parser.parse_args()
    try:
        rows = results(args.pressure_bar_abs, args.pinch_k, args.demand_t_h, args.feed_c,
                       args.approach_k, args.stack_c, args.boiler_eff, args.hours, args.gas_usd_gj)
    except (ValueError, ct.CanteraError) as err:
        parser.error(str(err))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
