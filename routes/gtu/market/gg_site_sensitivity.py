"""Which sites suit recuperated KV-3: steam-demand parity and the sign of the efficiency sensitivity by site type.

python routes/gtu/market/gg_site_sensitivity.py > /tmp/gg_site_sensitivity.json
python routes/gtu/market/gg_site_sensitivity.py --pinch-k 10 --boiler-eff 0.85   # another site steam basis

GG1-012659d80533 on the fixed annulus (gg_fixed_geometry.json), both loss models, 5.67 MW at the terminals, against
Taurus 60 GS at equal electricity and steam. Efficiency sensitivity is an estimate: at constant power, a change of
electrical efficiency by d percentage points changes the fuel; all extra fuel heat goes to the exhaust (energy balance
above 15 °C with the exhaust composition of the new fuel-air ratio), and the unfired boiler is re-rated. The 82 published
a63a designs are rescreened with archive_steam.results on the same steam basis.
"""
import argparse
import json
from pathlib import Path

import archive_steam as arc

HERE = Path(__file__).resolve().parent
FIXED = HERE / "gg_fixed_geometry.json"
MODELS = ("calibrated_design", "raw_fixed_power")
POWER_MW = 5.67
DEMANDS = (0, 8, 12)
STEPS = (-1, 0, 1)
hr = arc.hr


def exhaust_temperature(flow, fractions, enthalpy_flow_w):
    """Exhaust temperature (°C) whose enthalpy flow above 15 °C equals the target (bisection, 80 halvings)."""
    lo, hi = 100., 900.
    for _ in range(80):
        mid = .5 * (lo + hi)
        if flow * hr._dh(fractions, mid, 15) < enthalpy_flow_w:
            lo = mid
        else:
            hi = mid
    return .5 * (lo + hi)


def fractions(flow, fuel_gj_h):
    fuel = fuel_gj_h * 1e9 / 3600 / hr.LHV_CH4
    return hr.exhaust_Y(fuel / (flow - fuel))


def plain(x):
    """A whole number as int, so that a basis typed as flags (--feed-c 105) writes the same JSON as the defaults."""
    x = float(x)
    return int(x) if x.is_integer() else x


def calculate(pressure_bar_abs=arc.PRESSURE_BAR, pinch_k=15, feed_c=arc.FEED_C, boiler_eff=arc.BOILER_EFF):
    pressure_bar_abs, pinch_k, feed_c, boiler_eff = map(plain, (pressure_bar_abs, pinch_k, feed_c, boiler_eff))
    fixed = json.loads(FIXED.read_bytes())
    if "steam_basis" in fixed:
        raise ValueError("gg_fixed_geometry.json must hold the published steam basis")
    steam = arc.steam_properties(pressure_bar_abs, feed_c, 5)
    boiler_gj_t = steam[1] / 1e6 / boiler_eff
    gs, = (r for r in json.loads(arc.FLEET.read_bytes())["records"] if r["variant"] == "GS")
    gs_fuel = gs["power_kW"] / 1000 * gs["heat_rate_kJ_kWh"] / 1000
    gs_cap = arc.capacity(gs["exh_flow_kg_s"], gs["exh_temp_C"], gs_fuel, steam, pinch_k)[0]

    def saving(fuel_gj_h, capacity, demand):
        gs_boiler = max(0., demand - gs_cap) * boiler_gj_t
        boiler = max(0., demand - capacity) * boiler_gj_t
        return ((gs_fuel + gs_boiler) - (fuel_gj_h + boiler)) * arc.HOURS * arc.PRICE

    models = {}
    for name in MODELS:
        m = fixed["local_section_match"][name]
        eta0, flow0, t0 = m["eff_el_pct"], m["exhaust_kg_s"], m["exhaust_C"]
        fuel0 = POWER_MW * 360 / eta0
        y0 = fractions(flow0, fuel0)
        energy0 = flow0 * hr._dh(y0, t0, 15)
        rows = []
        for d in STEPS:
            fuel = POWER_MW * 360 / (eta0 + d)
            flow = flow0 + (fuel - fuel0) * 1e9 / 3600 / hr.LHV_CH4
            y = fractions(flow, fuel)
            temp = t0 if d == 0 else exhaust_temperature(flow, y, energy0 + (fuel - fuel0) * 1e9 / 3600)
            cap = arc.capacity(flow, temp, fuel, steam, pinch_k)[0]
            rows.append(dict(d_eff_pp=d, eff_el_pct=round(eta0 + d, 3), exhaust_C=round(temp, 2),
                             steam_capacity_t_h=round(cap, 4),
                             saving_USD_y={str(D): round(saving(fuel, cap, D)) for D in DEMANDS}))
        base = rows[STEPS.index(0)]["saving_USD_y"]
        s8, s12 = base["8"], base["12"]
        models[name] = dict(
            rows=rows,
            per_pp_USD_y={str(D): dict(minus_1=rows[0]["saving_USD_y"][str(D)] - base[str(D)],
                                       plus_1=rows[2]["saving_USD_y"][str(D)] - base[str(D)]) for D in DEMANDS},
            parity_demand_t_h=round(8 + 4 * s8 / (s8 - s12), 4) if s8 > 0 > s12 else None)
    archive = {}
    designs = list(arc.results(pressure_bar_abs, arc.PINCHES, feed_c, boiler_eff))
    for pinch in arc.PINCHES:
        for demand in arc.DEMANDS:
            sel = [r for r in designs if r["pinch_K"] == pinch and r["demand_t_h"] == demand]
            archive[f"pinch{pinch}_demand{demand}"] = dict(designs=len(sel), saving=sum(r["station_fuel_saved_GJ_h"] > 0 for r in sel))
    parity = [r["fuel_parity_demand_t_h"] for r in designs if r["pinch_K"] == arc.PINCHES[1] and r["demand_t_h"] == 8
              and r["fuel_parity_demand_t_h"] != ""]
    return dict(
        candidate=fixed["id"], status="условный: не проходит L1 v3.5 (gg_l1v35_check.json)",
        basis=dict(pressure_bar_abs=pressure_bar_abs, pinch_k=pinch_k, feed_c=feed_c, boiler_eff=boiler_eff,
                   hours=arc.HOURS, gas_USD_GJ=arc.PRICE, power_MW=POWER_MW),
        estimate="оценка: вся дополнительная теплота топлива уходит в выхлоп при той же мощности; котёл без дожига",
        gs_steam_capacity_t_h=round(gs_cap, 4), models=models,
        archive_a63a=dict(counts=archive, parity_demand_t_h_at_pinch15=dict(n=len(parity), min=min(parity), max=max(parity))))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    cli.add_argument("--pressure-bar-abs", type=float, default=arc.PRESSURE_BAR)
    cli.add_argument("--pinch-k", type=float, default=15)
    cli.add_argument("--feed-c", type=float, default=arc.FEED_C)
    cli.add_argument("--boiler-eff", type=float, default=arc.BOILER_EFF)
    a = cli.parse_args()
    print(json.dumps(calculate(a.pressure_bar_abs, a.pinch_k, a.feed_c, a.boiler_eff), indent=2, ensure_ascii=False, allow_nan=False))
