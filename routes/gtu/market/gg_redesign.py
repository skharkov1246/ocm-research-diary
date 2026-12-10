"""Screen integrated one-stage GG variants of the two published 014 parents; emit six representative rows."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import sys
from pathlib import Path

from scipy.stats import qmc

import archive_steam as steam
import stage_alternative_014 as stages


PARAMS = {
    "pi": ("compressor", 7.5, 8.75), "split": ("compressor", .54, .60),
    "kcm": ("compressor", .33, .35), "lt": ("turbine", 1.20, 1.58),
    "phit": ("turbine", .61, .79), "phipt": ("turbine", .67, .80),
    "eps": ("hx", .700, .718), "t41": ("turbine", 1048., 1094.),
    "kUpt": ("turbine", .89, .97), "mu2": ("compressor", .65, .79),
}
PS = stages.alt.ps


def physical_genome(parent, spec):
    g = list(parent["g"])
    decoded = PS.decode(g, "KV-3")
    for key, value in spec.items():
        if key == "kD":
            decoded["build"]["kD_case"] = value
        elif key == "mu2":
            decoded["compressor"]["mu"][-1] = value
        elif key == "eps":
            decoded["hx"]["recup"] = value
        else:
            decoded[PARAMS[key][0]][key] = value
    encoded = PS.encode(decoded)
    for key in spec:
        g[PS.GI[key]] = encoded[PS.GI[key]]
    actual = PS.decode(g, "KV-3")
    if (actual["turbine"]["nt"], actual["turbine"]["n_cool"], actual["turbine"]["cool"],
            actual["shaft"]["drive"], actual["turbine"]["npt"]) != (1, 1, "K", "свободная СТ", "auto"):
        raise ValueError("Original topology or cooling changed")
    return g


def assess(parent, spec, steam_props, ref):
    uid = parent["uid"]
    g = physical_genome(parent, spec)
    digest = hashlib.sha256(json.dumps(g, separators=(",",":")).encode()).hexdigest()
    rec, _, _, chain, _, sections = stages.alt.capture_cycle(g, uid)
    bl = rec["blocks"]
    if not rec["feasible"]:
        return None
    hard = [r for r in bl["rules"] if r.get("hard")]
    if not all(r["ok"] for r in hard) or rec["reject"] or bl["water_t_h"]:
        raise ValueError("Hard rule or water balance disagrees with recup_k1")
    if not spec and (rec["eff_el"], rec["mass_t"], rec["life_hot_min_x2_h"]) != (
            parent["eff_el"], parent["mass_t"], parent["life_x2_h"]):
        raise ValueError("Archived parent did not reproduce")
    # The second pass repeats the cycle and supplies both physical turbine sections to the coupled meanline verifier.
    replay = dict(uid=uid, eff_el=rec["eff_el"], mass_t=rec["mass_t"], life_x2_h=rec["life_hot_min_x2_h"])
    c = stages.analyze(replay, 1, g, expected_npt=bl["npt"])
    power = ref["power_kW"]/1000
    if (abs(c["terminal_kw"]-ref["power_kW"]) > .5 or c["cooling_flags"] != [(True,True)]
            or len(c["gg"]) != 1 or len(c["pt"]) != bl["npt"]
            or not math.isclose(chain["wc"],sum(s["w"] for s in chain["stages"]))):
        raise ValueError("Power, number of rows, or compressor work changed on replay")
    turbine_gj_h = power*360/c["eff"]
    gs_fuel = power*ref["heat_rate_kJ_kWh"]/1000
    gs_cap, _ = steam.capacity(ref["exh_flow_kg_s"], ref["exh_temp_C"], gs_fuel, steam_props, 15)
    cap, _ = steam.capacity(c["exhaust"], c["egt"], turbine_gj_h, steam_props, 15)
    make_up = max(8-cap,0.)
    boiler_gj_h = make_up*steam_props[1]/1e6/steam.BOILER_EFF
    gs_boiler = max(8-gs_cap,0.)*steam_props[1]/1e6/steam.BOILER_EFF
    saving = (gs_fuel+gs_boiler-turbine_gj_h-boiler_gj_h)*steam.HOURS*steam.PRICE
    rules = {r["code"]:r for r in c["rules"]}
    failed = [r["code"] for r in c["rules"] if not r["ok"]]
    target, exit_p = c["target_pt"], c["pt"][-1]["pout"]
    w, h = c["size"]["side_W_m"], c["size"]["H_m"]
    result = dict(id="GG1-"+digest[:12], parent=uid, GG=1, PT=bl["npt"],
        compressor_work_kJ_kg_air=chain["wc"]/1000, GG_work_kJ_kg_inlet_gas=sections[0][0]["w_tot"]/1000,
        terminal_kW=bl["P_el_kW"], shaft_kW=bl["P_shaft_kW"], eff_pct=bl["eff_el"], life_h=c["life"],
        air_kg_s=c["air"], rpm_GG=c["rpm_gg"], rpm_PT=c["rpm_pt"], side_width_m=w, height_m=h,
        side_30mm_pass=int(w <= 2.54 and h <= 3.2), hard_pass=len(hard), L1_count=len(c["rules"]),
        L1_failed="|".join(failed), compressor_W2_W1t=rules["dH4"]["val"], GG_M2hub=rules["tM2h_1"]["val"],
        GG_Rhub=rules["tRh_1"]["val"], exhaust_target_kPa=target/1000, exhaust_L1_kPa=exit_p/1000,
        exhaust_delta_pct=(exit_p/target-1)*100, steam_t_h=cap, backup_t_h=make_up,
        turbine_GJ_h=turbine_gj_h, backup_GJ_h=boiler_gj_h, saving_USD_y=saving)
    return dict(id=result["id"], parent=uid, sha256=digest, g=g, spec=spec, result=result)


def write_base_cycles(path, seeds):
    selected = {}
    same_settings = {}
    for seed in seeds:
        ratio = seed["spec"]["pi"]
        key = f"{seed['parent'][-3:]}-pi{ratio:.4f}"
        selected[key] = seed
        signature = ",".join(str(seed["spec"][k]) for k in PARAMS)
        same_settings.setdefault(signature, []).append(key)
    if len(selected) != len(seeds):
        raise ValueError("Duplicate parent and compressor ratio")
    path.write_text(json.dumps(dict(selected=selected, shared_trial_settings=list(same_settings.values())),
                               indent=2, ensure_ascii=False)+"\n")


def run(cycles_path=None):
    parents = {r["uid"]:r for r in json.loads(stages.alt.model.ARCHIVE.read_bytes())["rows"]}
    ref, = (r for r in json.loads(steam.FLEET.read_bytes())["records"] if r["variant"]=="GS")
    props = steam.steam_properties(steam.PRESSURE_BAR, 105, 5)
    points = qmc.Sobol(len(PARAMS), scramble=True, seed=702).random_base2(8)
    spec_rows = [{key:round(lo+x*(hi-lo), 1 if key=="t41" else 4)
                  for x,(key,(_,lo,hi)) in zip(xs, PARAMS.items())} for xs in points]
    base, sampled, refined = {}, [], []
    with stages.alt.model.recup_lane._state():
        for uid in stages.UIDS:
            base[uid] = assess(parents[uid], {}, props, ref)
            for spec in spec_rows:
                item = assess(parents[uid], spec, props, ref)
                if item:
                    sampled.append(item)
        seeds = [i for i in sampled if not i["result"]["L1_failed"]]
        if cycles_path is not None:
            write_base_cycles(cycles_path, seeds)
        for seed in seeds:
            for kd,eps in itertools.product((1.70,1.73,1.76,1.80,1.84), (seed["spec"]["eps"],.70)):
                spec = dict(seed["spec"], kD=kd, eps=eps)
                item = assess(parents[seed["parent"]], spec, props, ref)
                if item:
                    refined.append(item)
    options = [i for i in sampled+refined if not i["result"]["L1_failed"] and i["result"]["side_30mm_pass"]
               and i["result"]["saving_USD_y"]>0]
    for i in list(base.values())+sampled+refined:
        r = i["result"]
        r["reduction_pct"] = 100*(1-r["compressor_work_kJ_kg_air"]/base[i["parent"]]["result"]["compressor_work_kJ_kg_air"])
    target = [i for i in options if i["result"]["reduction_pct"] >= 14]
    def best(seq, field):
        return max(seq, key=lambda i:(i["result"][field],-i["result"]["side_width_m"]))
    chosen = {"parent_079":base[stages.UIDS[0]], "parent_203":base[stages.UIDS[1]],
        "economy":best(options,"saving_USD_y"), "unload14":best(target,"saving_USD_y"),
        "min_pressure":min(options,key=lambda i:(abs(i["result"]["exhaust_delta_pct"]),i["result"]["side_width_m"])),
        "max_gg_reaction":best(options,"GG_Rhub")}
    count = dict(sampled=2*len(spec_rows), production_pass=len(sampled), L1_pass=len(seeds),
                 packaging_trials=len(seeds)*10, packaging_production_pass=len(refined),
                 packaging_L1_pass=sum(not i["result"]["L1_failed"] for i in refined),
                 qualified_genomes=len({i["sha256"] for i in options}), target_14_genomes=len({i["sha256"] for i in target}))
    return chosen, count


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--genomes", type=Path)
    cli.add_argument("--cycles", type=Path, help="write the eight production- and L1-pass genomes before packaging changes")
    args = cli.parse_args()
    selected, counts = run(args.cycles)
    if args.genomes:
        args.genomes.write_text(json.dumps(dict(counts=counts, selected=selected), indent=2, ensure_ascii=False)+"\n")
    rows = [dict(role=role, **{k:round(v,6) if isinstance(v,float) else v for k,v in item["result"].items()})
            for role,item in selected.items()]
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
