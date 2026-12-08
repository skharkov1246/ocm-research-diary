"""Screen the complete published a63a sample at equal electricity and steam delivery."""
import csv
import json
import math
import sys

from fit_screen import DETAILS, FLEET, screen
from steam_screen import hr, steam_capacity, steam_properties
import process_eval as model
import recup_lane


PRESSURE_BAR = 11.31325
PINCHES = (10, 15, 25)
DEMANDS = (8, 12)
HOURS, PRICE, BOILER_EFF = 6000, 6, .90


def verify_genome(concept, gs_kw):
    uid = concept["uid"]
    record = model.evaluate(concept["g"], "KV-3", detail=True, uid=uid)
    if not record["feasible"]:
        raise ValueError(f"{uid}: replay infeasible")
    b = record["blocks"]
    archived = concept["dropin"]
    for prop, expected, tolerance in (("P_el_kW", gs_kw, .5), ("eff_el", concept["eff_el"], .001),
            ("W_exh", archived["W_exh"], .00051), ("EGT_C", archived["EGT_C"], .051),
            ("G_air", archived["G_air"], .00051)):
        if not math.isclose(b[prop], expected, rel_tol=0, abs_tol=tolerance):
            raise ValueError(f"{uid}: {prop}={b[prop]}, expected {expected}")
    if b["water_t_h"] or b["concept"]["hx"]["ibc"]:
        raise ValueError(f"{uid}: injected steam or a second exhaust heat path requires a separate balance")
    fuel_at_common_power = gs_kw * 1000 / (concept["eff_el"]/100) / hr.LHV_CH4
    if not math.isclose(b["fuel_kg_s"], fuel_at_common_power, rel_tol=.0002):
        raise ValueError(f"{uid}: modeled fuel flow differs from terminal-power heat rate")
    return b


def capacity(flow, temp_c, turbine_gj_h, steam, pinch):
    fuel = turbine_gj_h * 1e9 / 3600 / hr.LHV_CH4
    fractions = hr.exhaust_Y(fuel / (flow - fuel))
    cap, binding = steam_capacity(flow, temp_c, fractions, steam, 120, pinch)
    return cap * 3.6, binding


def results():
    ref, = (r for r in json.loads(FLEET.read_bytes())["records"] if r["variant"] == "GS")
    kw = ref["power_kW"]
    ref_fuel = kw / 1000 * (ref["heat_rate_kJ_kWh"] / 1000)
    steam = steam_properties(PRESSURE_BAR, 105, 5)
    boiler_gj_per_t = steam[1] / 1e6 / BOILER_EFF
    gs_caps = {p: capacity(ref["exh_flow_kg_s"], ref["exh_temp_C"], ref_fuel, steam, p)[0] for p in PINCHES}
    fit = {r["uid"]: r for r in screen()}
    with recup_lane._state():
        for concept in json.loads(DETAILS.read_bytes())["rows"]:
            uid = concept["uid"]
            f, d = fit[uid], concept["dropin"]
            b = verify_genome(concept, kw)
            turbine_fuel = kw / 1000 * 360 / concept["eff_el"]
            turbine_saved = ref_fuel - turbine_fuel
            for pinch in PINCHES:
                cap, binding = capacity(d["W_exh"], d["EGT_C"], turbine_fuel, steam, pinch)
                gs_cap = gs_caps[pinch]
                parity = cap + turbine_saved / boiler_gj_per_t
                for demand in DEMANDS:
                    boiler_t_h = max(0., demand - cap)
                    gs_boiler = max(0., demand - gs_cap) * boiler_gj_per_t
                    boiler = boiler_t_h * boiler_gj_per_t
                    station_saved = (ref_fuel + gs_boiler) - (turbine_fuel + boiler)
                    yield dict(uid=uid, pressure_bar_abs=PRESSURE_BAR, pinch_K=pinch, demand_t_h=demand,
                        side_width_m=f["side_width_m"], height_m=f["height_m"],
                        total_width_margin_mm=f["total_width_margin_mm"], side_WH_pass=f["side_WH_pass"],
                        side_WH30mm_pass=int(f["side_WH_pass"] and f["total_width_margin_mm"] >= 60),
                        old_fuel_WH_heat90_pass=f["fuel_WH_heat90_pass"], heat_index_120C=f["exhaust_heat_above_120C_vs_GS"],
                        terminal_kW=b["P_el_kW"], shaft_kW=b["P_shaft_kW"], water_t_h=b["water_t_h"],
                        exhaust_kg_s=d["W_exh"], exhaust_C=d["EGT_C"], shaft_power_margin_at_air_cap_pct=d["P_margin_at_G_cap_pct"],
                        gs_steam_capacity_t_h=round(gs_cap, 6), steam_capacity_t_h=round(cap, 6), binding=binding,
                        steam_enthalpy_rise_kJ_kg=round(steam[1]/1000, 5), backup_steam_t_h=round(boiler_t_h, 6),
                        gs_turbine_GJ_h=round(ref_fuel, 7), gs_boiler_GJ_h=round(gs_boiler, 7),
                        turbine_GJ_h=round(turbine_fuel, 7), boiler_GJ_h=round(boiler, 7),
                        turbine_fuel_saved_GJ_h=round(turbine_saved, 7), station_fuel_saved_GJ_h=round(station_saved, 7),
                        net_fuel_saved_USD_y=round(station_saved * HOURS * PRICE),
                        fuel_parity_demand_t_h=round(parity, 6) if cap <= parity <= gs_cap else "")


if __name__ == "__main__":
    rows = list(results())
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
