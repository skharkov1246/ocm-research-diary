"""Screen the single-shaft KV-3:001:00937349 / Taurus 60 GS interface at 50 and 60 Hz."""
import argparse
import csv
import json
import math
import sys
import tomllib
from pathlib import Path

HERE = Path(__file__).resolve().parent
GTU = HERE.parent
UID = "KV-3:001:00937349"


def facts():
    with (GTU / "shaft/shaft_taurus60_gs.toml").open("rb") as file:
        train = tomllib.load(file)["train"]
    ref, = (r for r in json.loads((GTU/"fleet/gtu_fleet_taurus60.json").read_bytes())["records"]
            if r["variant"] == "GS")
    variant, = (r for r in json.loads((GTU/"process/recup_dropin_KV-3_a63a.json").read_bytes())["rows"]
                if r["uid"] == UID and r["feasible"] and r["reproduced"])
    fit = variant["dropin"]
    if len(fit["rotor_spool_kg"]) != 1 or "быстроходный" not in variant["label"]:
        raise ValueError(f"{UID} is no longer the archived single-shaft arrangement")
    return dict(n0=float(ref["extra"]["turbine_max_speed_rpm"]), n=float(fit["n_rpm"]),
                kw=float(ref["power_kW"]), poles=train["gen_poles"], egear=train["eta_red_ref"]["value"],
                egen=train["eta_gen_ref"]["value"], energy_ratio=fit["start_E_ratio"],
                rotor_kg=fit["rotor_spool_kg"][0], start_status=fit["pnp_states"]["пуск"])


def grid(data, working_speed=None, gear_eff_pct=None, generator_eff_pct=None):
    n0 = data["n0"] if working_speed is None else working_speed
    n = data["n"]
    gear = data["egear"] if gear_eff_pct is None else gear_eff_pct/100
    generator = data["egen"] if generator_eff_pct is None else generator_eff_pct/100
    if not math.isfinite(n0) or n0 <= 0 or not 0 < gear <= 1 or not 0 < generator <= 1:
        raise ValueError("Expected positive finite working speed and efficiencies in (0,100]%")
    high_kw = data["kw"]/(gear*generator)
    low_kw = data["kw"]/generator
    def torque_knm(kw, rpm):
        return kw/(2*math.pi*rpm/60)
    change = n/n0
    rows = []
    for hz in (50,60):
        sync = 120*hz/data["poles"]
        rows.append(dict(uid=UID, grid_hz=hz, generator_poles=data["poles"], generator_sync_rpm=sync,
                         old_working_speed_basis="site_input" if working_speed is not None else "model_uses_Taurus_max",
                         old_engine_on_grid_rpm=n0, archived_candidate_design_rpm=n,
                         assumed_old_ratio=n0/sync, ratio_required_for_design_rpm=n/sync,
                         ratio_change_pct=100*(change-1), design_speed_with_old_ratio_unloaded_generator_rpm=sync*change,
                         design_speed_with_old_ratio_electrical_hz=hz*change,
                         target_terminal_kw=data["kw"], assumed_gear_efficiency=gear, assumed_generator_efficiency=generator,
                         required_high_speed_shaft_kw=high_kw, required_generator_shaft_kw=low_kw,
                         required_input_torque_old_ratio_knm=torque_knm(high_kw,n0),
                         required_input_torque_new_ratio_knm=torque_knm(high_kw,n),
                         generator_shaft_torque_knm=torque_knm(low_kw,sync),
                         terminal_kw_at_old_rpm_if_torque_held_at_design=data["kw"]/change,
                         generator_inertia_reflected_to_high_shaft_ratio=1/change**2))
    return rows


def inertia(data):
    # Reuse the project's modeled reference J_0 n_0^2. The archived energy ratio is rounded.
    sys.path.insert(0,str(GTU / "process"))
    try:
        from process_eval import e0_start
        e0 = e0_start("KV-3")
    finally:
        sys.path.pop(0)
    n0, n, ratio = data["n0"], data["n"], data["energy_ratio"]
    j0, j = e0/n0**2, ratio*e0/n**2
    def nominal_mj(moment,rpm):
        return .5*moment*(2*math.pi*rpm/60)**2/1e6
    return [dict(uid=UID, rotor_mass_model_kg=data["rotor_kg"], original_speed_in_inertia_model_rpm=n0,
                 candidate_design_rpm=n, original_model_rotor_J_kg_m2=j0, candidate_inferred_J_kg_m2=j,
                 inertia_ratio=j/j0, stored_relative_rotor_energy=ratio,
                 original_bare_rotor_at_original_speed_mj=nominal_mj(j0,n0),
                 candidate_bare_rotor_at_original_speed_mj=nominal_mj(j,n0),
                 candidate_bare_rotor_at_design_speed_mj=nominal_mj(j,n),
                 starting_adequacy_archive=data["start_status"])]


def write_csv(rows, stream):
    w = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
    w.writeheader()
    for row in rows:
        w.writerow({k:round(v,7) if isinstance(v,float) else v for k,v in row.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--view",choices=("grid","inertia"),default="grid")
    parser.add_argument("--site-working-rpm",type=float,help="measured original high-speed shaft rpm at grid frequency")
    parser.add_argument("--gear-eff-pct",type=float,help="efficiency of the assessed gearbox at the specified power, in percent")
    parser.add_argument("--gen-eff-pct",type=float,help="efficiency of the generator at the specified power, in percent")
    args = parser.parse_args()
    try:
        d = facts()
        if args.view == "inertia" and any(v is not None for v in (args.site_working_rpm,args.gear_eff_pct,args.gen_eff_pct)):
            parser.error("The rotor inertia model uses the original archived reference; use --view grid for site inputs")
        result = inertia(d) if args.view == "inertia" else grid(d,args.site_working_rpm,args.gear_eff_pct,args.gen_eff_pct)
        write_csv(result,sys.stdout)
    except (ValueError, ModuleNotFoundError) as err:
        parser.error(str(err))
