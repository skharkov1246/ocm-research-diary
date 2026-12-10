"""Reproduce the two production recup_k1 parents and search their cooled 2-GG-stage derivatives."""
import argparse
import csv
import hashlib
import itertools
import json
import sys
from pathlib import Path

import archive_steam as steam
import stage_alternative_014 as stages


ps = stages.alt.ps
ARCHIVE = stages.alt.model.ARCHIVE


def points(uid, src):
    p0, k0 = src["compressor"]["pi"], src["turbine"]["kUpt"]
    t0 = src["turbine"]["t41"]
    yield 1, t0, p0, k0
    yield 2, t0, p0, k0
    for t, p in itertools.product((900, 940, 960, 980, 1000, 1020, 1040, 1080, 1100),
                                  (6, 8, 10, p0, 12, 14, 16, 19, 22)):
        yield 2, t, p, k0
    for t, p in itertools.product((966, 967, 967.3, 967.5, 967.8, 968),
                                  (10.6, 10.65, 10.7, p0, 10.75, 10.8, 11., 12.)):
        yield 2, t, p, k0
    for t, k in itertools.product((960, 964, 966, 968, 970, 974, 980),
                                  (.85, .89, .90, .91, .92, .926, .95, k0)):
        yield 2, t, p0, k
    # Keep auto selection of the physical PT stage count active while varying its speed and compressor ratio.
    k = .922 if uid == stages.UIDS[0] else .90
    for t, p in itertools.product((960, 962, 964, 965, 966, 967, 968, 969, 970),
                                  (10.7, 11, 11.3, 11.6, 11.9, 12.2, 12.6, 13.)):
        yield 2, t, p, k


def genome(row, nt, t, p, k):
    g = list(row["g"])
    src = ps.decode(g, "KV-3")
    desired = ps.decode(g, "KV-3")
    desired["turbine"].update(nt=nt, t41=t, kUpt=k)
    desired["compressor"]["pi"] = p
    encoded = ps.encode(desired)
    for gene, group, prop in (("nt","turbine","nt"), ("t41","turbine","t41"),
                              ("pi","compressor","pi"), ("kUpt","turbine","kUpt")):
        if desired[group][prop] != src[group][prop]:
            i = ps.GI[gene]
            g[i] = encoded[i]
    c = ps.decode(g, "KV-3")
    if (c["turbine"]["nt"], c["turbine"]["t41"], c["compressor"]["pi"], c["turbine"]["kUpt"]) != (nt,t,p,k):
        raise ValueError("Requested settings cannot be decoded in recup_k1")
    if (c["turbine"]["n_cool"], c["turbine"]["cool"], c["turbine"]["npt"]) != (1, "K", "auto"):
        raise ValueError("Cooling or power-turbine selection changed")
    return g


def study():
    rows = {r["uid"]: r for r in json.loads(ARCHIVE.read_bytes())["rows"]}
    gs, = (r for r in json.loads(steam.FLEET.read_bytes())["records"] if r["variant"] == "GS")
    power = gs["power_kW"]/1000
    ref_fuel = power * gs["heat_rate_kJ_kWh"]/1000
    water = steam.steam_properties(steam.PRESSURE_BAR, 105, 5)
    ref_cap, _ = steam.capacity(gs["exh_flow_kg_s"], gs["exh_temp_C"], ref_fuel, water, 15)
    gs_boiler = max(0., 8-ref_cap)*water[1]/1e6/steam.BOILER_EFF
    results, sources, details = [], {}, {}
    with stages.alt.model.recup_lane._state():
        for uid in stages.UIDS:
            row = rows[uid]
            base = ps.decode(row["g"], "KV-3")
            sources[uid] = dict(genome=row["g"], decoded=base)
            for nt,t,p,k in dict.fromkeys(points(uid, base)):
                g = genome(row, nt, t, p, k)
                rec = stages.alt.model.pe.evaluate(g, "KV-3", detail=True, uid=uid+"-k1-study")
                b = rec["blocks"]
                if b["nt"] != nt or b["npt"] not in (1,2,3) or b["water_t_h"]:
                    raise ValueError("Unexpected cycle or exhaust composition")
                prod_fail = [r for r in b["rules"] if r.get("hard") and not r["ok"]]
                if set(rec["reject"]) != {r["code"] for r in prod_fail}:
                    raise ValueError("Production verdict disagrees with detailed rules")
                design = dict(parent=uid, GG=nt, PT=b["npt"], T41_C=t, compressor_PR=p, kUpt=k,
                    production_pass=int(rec["feasible"]), production_failures="|".join(rec["reject"]),
                    life_h=rec["life_hot_min_x2_h"], air_kg_s=b["G_air"], terminal_kW=b["P_el_kW"],
                    eff_pct=b["eff_el"], side_width_m="", height_m="", steam_t_h="", backup_t_h="", net_USD_y="",
                    L1_rules="", L1_failures="", exit_p_delta_pct="")
                if rec["feasible"] or (nt==2 and t==base["turbine"]["t41"] and p==base["compressor"]["pi"] and k==base["turbine"]["kUpt"]):
                    c = stages.analyze(row, nt, g, expected_npt=b["npt"])
                    if len(c["gg"]) != nt or len(c["pt"]) != b["npt"] or abs(c["terminal_kw"]-power*1000) > .5:
                        raise ValueError("Output or stage count differs on independent replay")
                    fuel = power*360/c["eff"]
                    cap, _ = steam.capacity(c["exhaust"], c["egt"], fuel, water, 15)
                    backup = max(0., 8-cap)
                    saved = (ref_fuel+gs_boiler-fuel-backup*water[1]/1e6/steam.BOILER_EFF)*steam.HOURS*steam.PRICE
                    failures = [r for r in c["rules"] if not r["ok"]]
                    design.update(side_width_m=c["size"]["side_W_m"], height_m=c["size"]["H_m"],
                        steam_t_h=round(cap,5), backup_t_h=round(backup,5), net_USD_y=round(saved),
                        L1_rules=len(c["rules"]), L1_failures="|".join(r["code"] for r in failures),
                        exit_p_delta_pct=round(100*(c["pt"][-1]["pout"]/c["target_pt"]-1),5))
                    group = f"{uid}/{nt}+{b['npt']}"
                    if rec["feasible"] and (group not in details or saved>details[group]["saving_unrounded_USD_y"]):
                        details[group] = dict(design=design.copy(), saving_unrounded_USD_y=saved, genome=g,
                            decoded=ps.decode(g,"KV-3"), production_hard_rules=[r for r in b["rules"] if r.get("hard")],
                            L1_rules=c["rules"], cooling_flags=c["cooling_flags"], GG=c["gg"], PT=c["pt"],
                            target_exhaust_Pa=c["target_pt"], pressure_recovery=c["recovery"], mixing_error_K=c["t_mixing_error"])
                results.append(design)
    return results, dict(archive_sha256=hashlib.sha256(ARCHIVE.read_bytes()).hexdigest(),
                         reference_steam_t_h=ref_cap, source=sources, best_by_station_fuel=details)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--evidence", type=Path, help="write unchanged parents plus detailed highest-saving process-pass for each topology")
    args = cli.parse_args()
    values, evidence = study()
    if args.evidence:
        args.evidence.write_text(json.dumps(evidence, ensure_ascii=False, indent=2, default=lambda x:x.item())+"\n")
    writer = csv.DictWriter(sys.stdout, fieldnames=values[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(values)
