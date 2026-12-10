"""KV-3 stationary-plant duct capacity at the ISO design point. Output is CSV."""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
GTU = HERE.parent


def read_csv(path):
    with open(path, newline="", encoding="utf-8-sig") as file:
        return list(csv.DictReader(file))


def design():
    family = json.loads((GTU / "gtu_family_results.json").read_bytes())
    fleet = json.loads((GTU / "fleet/gtu_fleet_taurus60.json").read_bytes())
    GS, = [v for v in fleet["records"] if v["variant"] == "GS"]
    slot, = [s for s in family["slots"] if s["model"] == "Taurus 60" and s["variant"] == "генератор"]
    uid_list = [v["uid"] for v in read_csv(HERE / "fit_screen.csv") if v["fuel_WH_heat90_pass"] == "1"]
    variants = json.loads((GTU / "process/recup_dropin_KV-3_a63a.json").read_bytes())["rows"]
    ref_air, ref_exh = slot["G_air"], GS["exh_flow_kg_s"]
    tolerance = family["scenarios"]["мягкий"]["alpha"]
    air_lim, exh_lim = ref_air*(1+tolerance), ref_exh*(1+tolerance)
    out = []
    for uid in uid_list:
        option, = [v for v in variants if v["uid"] == uid and v["feasible"] and v["reproduced"]]
        d = option["dropin"]
        a, e = d["G_air"], d["W_exh"]
        temp_ratio = (d["EGT_C"]+273.15)/(slot["EGT0"]+273.15)
        dp_air = (a/ref_air)**2
        dp_exh = (e/ref_exh)**2*temp_ratio
        air_margin = 100*(air_lim/a-1)
        if abs(air_margin-d["P_margin_at_G_cap_pct"]) > 0.006:
            raise ValueError(f"{uid}: could not reproduce saved power margin")
        for actual, saved in [(dp_air, d["dp_inlet_x"]), (dp_exh, d["dp_exhaust_x"]),
                              (e/ref_exh*temp_ratio, d["exh_volume_x"])]:
            if abs(actual-saved) > .0007:
                raise ValueError(f"{uid}: could not reproduce saved duct ratios")
        if not math.isclose(exh_lim, d["W_exh_cap"], abs_tol=.0005):
            raise ValueError("Inconsistent exhaust cap")
        out.append(dict(uid=uid, rated_electric_mw=slot["P_kW"]/1000, design_shaft_kw=slot["P_shaft_kW"],
                        shaft_specific_work_kj_kg=slot["P_shaft_kW"]/a,
                        inlet_needed_kg_s=a, inlet_soft_cap_kg_s=air_lim, inlet_reserve_kg_s=air_lim-a,
                        inlet_reduction_from_soft_cap_pct=100*(1-a/air_lim),
                        power_margin_inlet_pct=air_margin, exhaust_needed_kg_s=e,
                        exhaust_soft_cap_kg_s=exh_lim, exhaust_reserve_kg_s=exh_lim-e,
                        exhaust_reduction_from_soft_cap_pct=100*(1-e/exh_lim), exhaust_C=d["EGT_C"],
                        inlet_loss_ratio_same_area=dp_air, exhaust_loss_ratio_same_area=dp_exh,
                        inlet_ref_loss_max_fraction=1/dp_air, exhaust_ref_loss_max_fraction=1/dp_exh,
                        inlet_area_ratio_equal_loss=math.sqrt(dp_air), exhaust_area_ratio_equal_loss=math.sqrt(dp_exh),
                        exhaust_volume_ratio=e/ref_exh*temp_ratio, inlet_ref_flow_kg_s=ref_air,
                        exhaust_ref_flow_kg_s=ref_exh))
    if len(out) != 3:
        raise ValueError("Expected three shortlisted variants")
    return out


def sensitivity(variants):
    rows = []
    for r in variants:
        for path in ("inlet", "exhaust"):
            for pct in (-3, -2, -1, 0, 1, 3):
                air = r["inlet_soft_cap_kg_s"]*(1 + pct/100 if path == "inlet" else 1)
                exh = r["exhaust_soft_cap_kg_s"]*(1 + pct/100 if path == "exhaust" else 1)
                ratio = min(air/r["inlet_needed_kg_s"], exh/r["exhaust_needed_kg_s"])
                rows.append(dict(uid=r["uid"], varied_path=path, shift_pct_from_soft_cap=pct,
                                 inlet_limit_kg_s=air, exhaust_limit_kg_s=exh,
                                 power_screened_mw=r["rated_electric_mw"]*min(1.0, ratio),
                                 reaches_target_in_screen=ratio >= 1))
    return rows


def positive(row, field):
    cell = row[field].strip()
    if not cell:
        return None
    x = float(cell)
    if not math.isfinite(x) or x <= 0:
        raise ValueError(f"{row['condition']}/{row['path']}: {field} must be finite and positive")
    return x


def site(variants, observations):
    results, seen = [], set()
    for raw in observations:
        state, path = raw["condition"].strip(), raw["path"].strip()
        if not state or path not in ("inlet", "exhaust") or (state,path) in seen:
            raise ValueError("Provide unique condition/inlet and condition/exhaust records")
        seen.add((state, path))
        direct = positive(raw, "direct_capacity_kg_s")
        flow = positive(raw, "measured_flow_kg_s")
        measured = positive(raw, "measured_loss_kpa")
        allowed = positive(raw, "allowed_loss_kpa")
        rho0 = positive(raw, "reference_density_kg_m3")
        rho1 = positive(raw, "candidate_density_kg_m3")
        area = positive(raw, "effective_area_m2")
        velocity = positive(raw, "allowed_velocity_m_s")
        if any(x is not None for x in (flow, measured, allowed, rho0)) and None in (flow, measured, rho0, rho1):
            raise ValueError("Flow, measured loss and both densities are needed for pressure scaling")
        if (area is not None or velocity is not None) and (rho1 is None or velocity is None):
            raise ValueError("Velocity screening requires candidate density and allowed velocity")
        dp_cap = flow*math.sqrt(allowed/measured*rho1/rho0) if allowed is not None else None
        velocity_cap = rho1*area*velocity if area is not None else None
        caps = [x for x in (direct, dp_cap, velocity_cap) if x is not None]
        cap = min(caps) if caps else None
        for r in variants:
            required = r[f"{path}_needed_kg_s"]
            results.append(dict(condition=state, path=path, uid=r["uid"], required_kg_s=required,
                                direct_capacity_kg_s=direct, pressure_capacity_kg_s=dp_cap, velocity_capacity_kg_s=velocity_cap,
                                pressure_at_required_kpa=measured*(required/flow)**2*rho0/rho1 if measured is not None else None,
                                min_area_at_velocity_limit_m2=required/(rho1*velocity) if velocity is not None else None,
                                governing_known_capacity_kg_s=cap, flow_ratio=cap/required if cap is not None else None,
                                meets_this_path=None if cap is None else cap>=required))
    for state, _ in seen:
        if not {(state,"inlet"),(state,"exhaust")}.issubset(seen):
            raise ValueError(f"{state}: include both paths, leave unavailable measurements blank")
    if not seen:
        raise ValueError("No site records")
    lookup = {(r["condition"],r["uid"],r["path"]):r["flow_ratio"] for r in results}
    rated = {r["uid"]:r["rated_electric_mw"] for r in variants}
    for r in results:
        ratios = [lookup[(r["condition"],r["uid"],path)] for path in ("inlet","exhaust")]
        known = [v for v in ratios if v is not None]
        r["meets_both_paths"] = False if any(v < 1 for v in known) else (True if len(known) == 2 else None)
        r["both_paths_power_screened_mw"] = rated[r["uid"]]*min(1, *known) if len(known)==2 else None
    return results


def write_csv(rows, stream):
    w = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
    w.writeheader()
    for row in rows:
        w.writerow({k: round(v, 6) if isinstance(v, float) else v for k,v in row.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--view", choices=("design","sensitivity","site"), default="design")
    parser.add_argument("--site", type=Path, default=HERE / "duct_margin_site_template.csv")
    args = parser.parse_args()
    try:
        cases = design()
        if args.view == "sensitivity":
            cases = sensitivity(cases)
        elif args.view == "site":
            cases = site(cases, read_csv(args.site))
        write_csv(cases, sys.stdout)
    except (ValueError, KeyError) as err:
        parser.error(str(err))
