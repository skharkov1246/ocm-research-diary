"""Seasonal equal-grid-export and useful-heat fuel balance for the KV-3 shortlist."""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

from economics import FLEET, RECUP, ROOT

HERE = Path(__file__).resolve().parent
SHAFT = ROOT / "routes/gtu/shaft/shaft_results.json"
UIDS = ("KV-3:010:00731158", "KV-3:001:00937349", "KV-3:008:00812745")
ISO = "T+15_L100"


def csv_rows(path):
    with open(path, newline="", encoding="utf-8-sig") as src:
        return list(csv.DictReader(src))


def number(row, field, lo=0.0, hi=math.inf, optional=False, positive=False):
    cell = row[field]
    if optional and cell == "":
        return None
    try:
        x = float(cell)
    except (ValueError, TypeError):
        raise ValueError(f"{row.get('period')}: {field} must be a number") from None
    if not math.isfinite(x) or not lo <= x <= hi or (positive and x == 0):
        raise ValueError(f"{row.get('period')}: {field} outside its allowed range")
    return x


def inputs():
    fleet = json.loads((ROOT / FLEET).read_bytes())
    gs, = [r for r in fleet["records"] if r["variant"] == "GS"]
    ref = (gs["power_kW"]/1000, gs["heat_rate_kJ_kWh"]/1000)
    modes = json.loads(SHAFT.read_bytes())["units"]["taurus60_gs"]["rows"]
    design = {r["uid"]: r["eff_el"] for r in json.loads((ROOT / RECUP).read_bytes())["rows"]
              if r["uid"] in UIDS and r["feasible"] and r["reproduced"] and r["on_front"]}
    screened = {r["uid"] for r in csv_rows(HERE / "fit_screen.csv") if r["fuel_WH_heat90_pass"] == "1"}
    if set(design) != set(UIDS) or screened != set(UIDS):
        raise ValueError("Missing feasible reproduced shortlisted design")
    return ref, {r["regime"]: r for r in modes}, design


def reference(row, ref, modes):
    regime = row["gs_regime"]
    p = number(row, "site_gs_terminal_mw", positive=True, optional=True)
    rate = number(row, "site_gs_fuel_gj_mwh", lo=3.6, optional=True)
    if (p is None) != (rate is None):
        raise ValueError(f"{row['period']}: supply both site GS power and heat rate")
    if p is not None:
        return p, rate, "site_input"
    if regime == ISO:
        return ref[0], ref[1], "OEM_ISO"
    if regime not in modes:
        raise ValueError(f"{row['period']}: no GS model point for {regime}. Supply site data or use an exact model point.")
    mode = modes[regime]
    return mode["P_el_kW"]/1000, 360/mode["eta_el_pct"], "GS_shaft_model"


def threshold(numerator, budget):
    return 100 * numerator / budget if numerator > 0 and budget > 0 else None


def calculate(profile, candidates):
    ref, modes, design = inputs()
    periods = {}
    for row in profile:
        period = row["period"].strip()
        if not period or period in periods:
            raise ValueError("Each profile period needs a distinct nonempty name")
        gs_mw, rate, gs_source = reference(row, ref, modes)
        aux = number(row, "gs_aux_mw")
        if aux >= gs_mw:
            raise ValueError(f"{period}: GS auxiliaries leave no grid export")
        periods[period] = dict(gs_terminal_mw=gs_mw, gs_fuel_gj_mwh=rate, gs_source=gs_source,
                               net_mw=gs_mw-aux, hours=number(row, "hours", hi=8760),
                               price=number(row, "gas_usd_gj_lhv"),
                               boiler_eta=number(row, "boiler_eta_pct", hi=100, positive=True)/100)
    if not periods or sum(p["hours"] for p in periods.values()) > 8760:
        raise ValueError("Expected distinct non-overlapping periods totalling at most 8760 hours")

    rows, seen = [], set()
    for c in candidates:
        period, uid = c["period"].strip(), c["uid"].strip()
        if period not in periods or uid not in design or (period, uid) in seen:
            raise ValueError(f"Unknown or duplicate candidate {period}/{uid}")
        seen.add((period, uid))
        p = periods[period]
        required = p["net_mw"] + number(c, "variant_aux_mw")
        capacity = number(c, "site_variant_capacity_mw", positive=True, optional=True)
        if capacity is not None and required > capacity + 1e-10 and p["hours"] > 0:
            raise ValueError(f"{period}/{uid}: required {required:.4f} MW exceeds available {capacity:.4f} MW")
        eta = number(c, "site_variant_eta_pct", positive=True, hi=100, optional=True)
        if eta is not None:
            eta_source = "site_input"
        elif p["gs_source"] == "OEM_ISO" and math.isclose(required, ref[0], abs_tol=0.000001, rel_tol=0):
            eta, eta_source = design[uid], "KV3_design_model"
        else:
            eta_source = "unknown"
        heat_loss = number(c, "heat_deficit_mwth")
        boiler_gjh = 3.6*heat_loss/p["boiler_eta"]
        base_gjh = p["gs_terminal_mw"]*p["gs_fuel_gj_mwh"]
        budget = base_gjh-boiler_gjh
        req_eta = threshold(3.6*required, budget)
        candidate_gjh = 360*required/eta if eta is not None else None
        bill_saving = None if p["hours"]*p["price"] else 0
        if candidate_gjh is not None:
            bill_saving = (budget-candidate_gjh)*p["hours"]*p["price"]
        rows.append(dict(period=period, uid=uid, gs_source=p["gs_source"], hours=p["hours"],
                         gas_usd_gj_lhv=p["price"], gs_terminal_mw=p["gs_terminal_mw"],
                         equal_grid_mw=p["net_mw"], variant_terminal_mw=required,
                         capacity_basis="site_input" if capacity is not None else "unverified",
                         gs_eta_pct=360/p["gs_fuel_gj_mwh"], gs_fuel_gj_h=base_gjh,
                         heat_deficit_mwth=heat_loss, boiler_fuel_gj_h=boiler_gjh,
                         required_variant_eta_pct=req_eta,
                         required_pct_of_design=req_eta*100/design[uid] if req_eta is not None else None,
                         gas_parity_possible=req_eta is not None and req_eta <= 100,
                         variant_eta_pct=eta, variant_eta_source=eta_source, variant_fuel_gj_h=candidate_gjh,
                         gs_eta_pct_at_parity=threshold(3.6*p["gs_terminal_mw"], candidate_gjh+boiler_gjh)
                         if candidate_gjh is not None else None, fuel_saving_usd=bill_saving))
    if seen != {(t, uid) for t in periods for uid in UIDS}:
        raise ValueError("Each period needs one row for each of the three shortlist UIDs")
    return rows, [annual(uid, design[uid], [r for r in rows if r["uid"] == uid]) for uid in UIDS]


def annual(uid, design_eta, rows):
    net_mwh = sum(r["equal_grid_mw"]*r["hours"] for r in rows)
    base_gj = sum(r["gs_fuel_gj_h"]*r["hours"] for r in rows)
    heat_gj = sum(r["boiler_fuel_gj_h"]*r["hours"] for r in rows)
    gas_left, usd_left = 0.0, 0.0
    unknown_gj_weight, unknown_usd_weight, unknown_mwh = 0.0, 0.0, 0.0
    for r in rows:
        h, price = r["hours"], r["gas_usd_gj_lhv"]
        budget = (r["gs_fuel_gj_h"]-r["boiler_fuel_gj_h"])*h
        if r["variant_fuel_gj_h"] is not None:
            budget -= r["variant_fuel_gj_h"]*h
        else:
            e = r["variant_terminal_mw"]*h
            unknown_mwh += e
            unknown_gj_weight += 3.6*e
            unknown_usd_weight += 3.6*e*price
        gas_left += budget
        usd_left += budget*price
    req_fuel = threshold(unknown_gj_weight, gas_left)
    req_cost = threshold(unknown_usd_weight, usd_left)
    def stress(offset):
        if req_cost is None or not 0 < req_cost+offset <= 100:
            return None
        return usd_left - 100*unknown_usd_weight/(req_cost+offset)
    return dict(uid=uid, hours=sum(r["hours"] for r in rows), equal_grid_mwh=net_mwh,
                gs_gas_gj=base_gj, boiler_gas_gj=heat_gj, unknown_variant_terminal_mwh=unknown_mwh,
                unknown_gas_budget_gj=gas_left if unknown_mwh else None,
                unknown_cost_budget_usd=usd_left if unknown_usd_weight else None,
                required_unknown_harmonic_eta_gas_pct=req_fuel,
                required_unknown_harmonic_eta_cost_pct=req_cost,
                required_unknown_cost_pct_of_design=req_cost*100/design_eta if req_cost is not None else None,
                saving_usd_eta_minus_2pp=stress(-2), saving_usd_eta_plus_2pp=stress(2),
                annual_gas_saving_gj=gas_left if not unknown_mwh else None,
                annual_gas_cost_saving_usd=usd_left if not unknown_usd_weight else None)


def write_csv(rows, stream):
    w = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
    w.writeheader()
    for row in rows:
        w.writerow({k: round(v, 6) if isinstance(v, float) else v for k,v in row.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", type=Path, default=HERE / "duty_cycle_profile.csv")
    parser.add_argument("--candidates", type=Path, default=HERE / "duty_cycle_candidates.csv")
    parser.add_argument("--view", choices=["annual", "periods"], default="annual")
    args = parser.parse_args()
    try:
        periods, totals = calculate(csv_rows(args.profile), csv_rows(args.candidates))
    except (ValueError, KeyError) as err:
        parser.error(str(err))
    write_csv(totals if args.view == "annual" else periods, sys.stdout)


if __name__ == "__main__":
    main()
