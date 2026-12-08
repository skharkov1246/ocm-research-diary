"""Replay the selected GG1 design and expose project warnings omitted from the hard-rule count."""
import hashlib
import json
from pathlib import Path

import gg_match as match
from blocks import combustor


MARKET = Path(__file__).parent
ROOT = MARKET.parents[2]
SOURCE = MARKET / "gg_match_margin.json"


def summary():
    winner = json.loads(SOURCE.read_bytes())["winner"]
    sha = hashlib.sha256(json.dumps(winner["g"], separators=(",",":")).encode()).hexdigest()
    if len(winner["g"]) != 53 or sha != winner["sha256"]:
        raise ValueError("Winner genome does not reproduce its hash")
    models = {}
    with match.alt.model.recup_lane._state():
        bound = match.capture(winner)
        chamber_key, l0 = combustor.best_pair(bound["C"])
        targets = {t["id"]:t for t in json.loads(Path(combustor.T.F_COMB_TARGETS).read_bytes())["targets"]}
        nox = targets["nox_gas"]
        chamber = dict(key=chamber_key, source_index=l0["idx"], source_hard_ok=l0["hard_ok"],
            metric=nox["metric"], chamber_target_kind=nox["kind"],
            NOx_ppmvd={str(k):l0[f"NOx_{k}"] for k in combustor.LOADS_L0},
            CO_ppmvd={str(k):l0[f"CO_{k}"] for k in combustor.LOADS_L0},
            no_data_load_pct=combustor.LOADS_NODATA,
            main_target=nox["target"], lower_target=nox["also"])
        for form in ("calibrated","raw"):
            sol = match.solve(bound, form, resize=True)
            result = match.result(bound, sol, form, resize=True, detail=True)
            eta_c = [eta for _,eta in sol["spec"]["stages"]]
            replay = match.capture(winner,(eta_c,sol["trial"][1],sol["trial"][2]))
            blocks = replay["rec"]["blocks"]
            rules = {r["code"]:r for r in blocks["rules"]}
            hard = [key for key,v in rules.items() if v.get("hard")]
            if any(not rules[key]["ok"] for key in hard) or replay["rec"]["reject"]:
                raise ValueError("A hard engine rule failed")
            purge = sol["ch"]["purge"]
            check = purge["pt_check"]
            air = sol["air"]
            d12 = sol["spec"]["purge"]["pt_d12"]
            chosen = check["stage"]
            pg = blocks["purge"]
            stages = result["continuity_stages"]
            for key,sp,lim,loads in combustor.targets_loads()[0]:
                max_sample = max(l0[f"{sp}_{load}"] for load in loads)
                if rules[key]["val"] != round(max_sample,2) or rules[key]["lim"] != lim:
                    raise ValueError(f"{key} does not match the stored combustor-library samples")
            failed = {k:{field:v.get(field) for field in ("hard","group","val","lim","text")}
                      for k,v in rules.items() if not v["ok"]}
            models[form] = dict(hard_pass_codes=hard,
                native_L1_pass_codes=[r["code"] for r in sol["rules"] if r["ok"]],
                continuity_L1_status=result["continuity_l1"], continuity_L1_count=result["l1_rule_count"],
                engine_emissions_ok=blocks["emissions_ok"], failed_warning_rules=failed,
                axial_compressor_stages_fixed_in_matching=len(sol["spec"]["stages"])-1,
                centrifugal_eta_used=sol["trial"][0], centrifugal_eta_internal=sol["usable_cc"]["eta_p_model"],
                purge=dict(stage_one_supply_bar_abs=check["supply1_bar"], stage_one_required_bar_abs=check["need_bar"],
                    selected_compressor_stage=chosen+1, path_pressure_loss_fraction=d12["loss"],
                    required_over_PT_inlet_fraction=d12["margin"],
                    selected_supply_bar_abs=sol["ch"]["stages"][chosen]["p2"]*(1-d12["loss"])/1e5,
                    selected_required_bar_abs=sol["ch"]["sections"][1]["p_in"]*(1+d12["margin"])/1e5,
                    inlet_air_kg_s=air, GG_fraction=purge["x_gg"], PT_fraction=purge["x_pt"],
                    GG_kg_s=air*purge["x_gg"], PT_kg_s=air*purge["x_pt"],
                    returns_after_last_turbine=bool(purge["lost"]), compressor_work_saved_J_kg=purge["wc_saved"],
                    all_purge_vs_no_purge_efficiency_pp=pg["d_eff_el_pp"],
                    all_purge_vs_no_purge_specific_work_pct=pg["d_w_pct"]),
                sizing=dict(GG_rpm=result["gg_rpm"], PT_rpm=result["pt_rpm"],
                    GG_mean_diameter_mm=stages[0]["Dm"]*1000, PT_mean_diameter_mm=stages[-1]["Dm"]*1000,
                    GG_exit_height_mm=stages[0]["H3"]*1000, PT2_exit_height_mm=stages[-1]["H3"]*1000,
                    GG_speed_m_s=rules["U_turb"]["val"], GG_allowed_speed_m_s=rules["U_turb"]["lim"],
                    width_m=result["side_width_m"], height_m=result["height_m"]))
    source_files = (SOURCE, Path(combustor.T.F_COMB_L0), Path(combustor.T.F_COMB_TARGETS))
    return dict(id=winner["id"], genome_genes=53, genome_sha256=sha, chamber=chamber, models=models,
                source_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in source_files})


if __name__ == "__main__":
    print(json.dumps(summary(),indent=2,ensure_ascii=False,allow_nan=False))
