"""GG1-012659d80533 against the funnel L1 v3.5 strength rules and the exhaust-head lower bound.

python routes/gtu/market/gg_l1v35_check.py > /tmp/gg_l1v35_check.json

Read-only use of the funnel rules (strength_l1_3d: rule D for PT blades, rule C for compressor wheels; funnel_l1 rule
switches) and of the project process model (exh_alt_eff, loss fraction f = 0.8). Everything is an estimate of the
one-dimensional models; no CalculiX, SU2 or Cantera network is run here. Combustor numbers are read from gg_combustor.json.
"""
import json
import math
from pathlib import Path

import gg_match as match
import strength_l1_3d as S3
import make_model as MK
import funnel_l1 as L1

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "gg_match_margin.json"
COMBUSTOR = HERE / "gg_combustor.json"
TARGETS = HERE.parent / "combustor" / "targets.json"
FIXED = HERE / "gg_fixed_geometry.json"
FORMS = ("calibrated", "raw")


def r(x, n=4):
    return round(float(x), n)


def blade(q):
    return dict(stage=int(q["stage"]), tau=r(q["tau"], 2), T_blade_C=r(q["T_blade_C"], 2), sigma_root_MPa=r(q["sigma_root_MPa"], 2),
                sigma_allow_25000h_MPa=r(q["sigma_allow_MPa"], 2), creep_ratio=r(q["creep_ratio"]),
                life_mean_h=round(float(q["life_h"])), overspeed_ratio=r(q["overspeed_ratio"]))


def rule(x):
    return dict(code=x["code"], ok=bool(x["ok"]), val=r(x["val"]), lim=r(x["lim"]))


def pt_alloy(C):
    """PT blade alloy and density from the decoded concept, as funnel_l1 (S3.pt_blade_alloy of turbine make and material)."""
    return S3.pt_blade_alloy(C["turbine"]["make"], C["turbine"]["mat"])


def exit_head(b, stage):
    """Static/total state after the last PT rotor at the mean radius: q/p0 = 1 - p/p0."""
    e = match.alt.model.track.FS()._E()
    gas = b["base"]["sections"][1]["b"]
    cx = stage.get("Cx") or stage["phi"] * b["U"][1]
    t3 = e.T_h(e.h(stage["T03"], gas) - cx ** 2 / 2, gas)
    gam = match.alt.model.ml.gam(t3, gas)
    mach = cx / math.sqrt(gam * e.Rg(gas) * t3)
    p0_p = (1 + (gam - 1) / 2 * mach ** 2) ** (gam / (gam - 1))
    return dict(Cx_m_s=r(cx, 1), M=r(mach, 3), q_over_p0=r(1 - 1 / p0_p))


def calculate():
    w = json.loads(SOURCE.read_bytes())["winner"]
    fixed = json.loads(FIXED.read_bytes())
    if (w["id"], w["sha256"]) != (fixed["id"], fixed["sha256"]):
        raise ValueError("Winner and fixed-geometry candidate differ")
    seed = dict(id=w["id"], sha256=w["sha256"], parent=w["parent"], g=w["g"])
    calib = S3.load_calib()
    out = {}
    with match.alt.model.recup_lane._state():
        b = match.capture(seed)
        C = b["C"]
        alloy, rho = pt_alloy(C)
        gg_alloy = C["turbine"].get("mat") or "K418"
        gg_rho = MK.MAT.get(gg_alloy, {}).get("rho", 8000.0)
        for form in FORMS:
            point = match.solve(b, form, resize=True)
            res = match.result(b, point, form, resize=True, detail=True)
            stages = res["continuity_stages"]
            per, mi = S3.axial_stages(stages[1:], rho, alloy, 0)
            pt_rules, _, _ = S3.axial_rules(per, mi, "pt")
            gg, _ = S3.axial_stages(stages[:1], gg_rho, gg_alloy, 1)
            wheels = []
            for k, cc in enumerate(point["ccs"]):
                if not cc:
                    continue
                solid = C["build"]["rotor_join"] in ("заодно", "сварка")
                dbl = bool(cc["dbl"]) if cc.get("dbl") is not None else None
                _, rules = S3.wheel_rules(k, C["compressor"]["mat"], C["turbine"]["mat"], cc["U2"], cc["D2"], cc["b2"],
                                          cc["beta2b_deg"], cc["T01"] - 273.15, cc["T02"] - 273.15, solid, calib,
                                          rule=L1._rule, t_ti_max=L1.T_TI_MAX, double_sided=dbl)
                wheels.append(dict(stage=k + 1, material=C["compressor"]["mat"], U2_m_s=r(cc["U2"], 1), D2_m=r(cc["D2"]),
                                   rules=[dict(rule(x), soft=bool(x.get("soft"))) for x in rules]))
            out[form] = dict(eff_el_pct_resized=r(res["eff_el"]), stage_reading="continuity_stages",
                             pt_blades=[blade(q) for q in per], pt_rules=[rule(x) for x in pt_rules],
                             gg_blade=dict(blade(gg[0]), alloy=gg_alloy), wheels=wheels,
                             pt2_exit=exit_head(b, stages[-1]))
        alt = b["rec"]["blocks"]["exh_alt_eff"]
        head = dict(process_eff_el_pct=r(b["rec"]["eff_el"], 3), lower_bound_eff_el_pct=r(alt["eff_el"], 3),
                    loss_f=alt["loss_f"], d_eta_last=r(alt["d_eta_last"], 5), turbine=alt["turbine"], basis=alt["basis"])
    comb = json.loads(COMBUSTOR.read_bytes())["candidate_100"]
    nox_target, = (t["target"]["max"] for t in json.loads(TARGETS.read_bytes())["targets"] if t["id"] == "nox_gas")
    combustor = dict(NOx_ppmvd_15O2=r(comb["gas"]["NOx"], 2), NOx_target_ppmvd=nox_target,
                     dp_required_kPa=r(comb["original_air_area_dp_required_Pa"] / 1000, 2),
                     dp_available_kPa=r(comb["cycle_dp_available_Pa"] / 1000, 2),
                     basis="оценка: сеть реакторов Cantera на границах GG1 и несжимаемое отверстие с фиксированным CD (gg_combustor.json)")
    fails = sorted({f"{form}:{x['code']}" for form, v in out.items() for x in v["pt_rules"] if not x["ok"]}
                   | {f"{form}:{x['code']}" for form, v in out.items() for wh in v["wheels"]
                      for x in wh["rules"] if not x["ok"] and not x["soft"]})
    if combustor["NOx_ppmvd_15O2"] > nox_target:
        fails.append("combustor:nox_gas")
    if combustor["dp_required_kPa"] > combustor["dp_available_kPa"]:
        fails.append("combustor:dp")
    efficiency = {form: r(fixed["local_section_match"][name]["eff_el_pct"], 3)
                  for form, name in (("calibrated", "calibrated_design"), ("raw", "raw_fixed_power"))}
    return dict(id=w["id"], sha256=w["sha256"],
                about="Проверка условного кандидата по правилам L1 v3.5 (strength_l1_3d, funnel_l1) и нижняя граница КПД "
                      "без восстановления динамического напора за PT2. Всё — оценка одномерных моделей.",
                status="условный: не проходит L1 v3.5" if fails else "проходит проверенные правила L1 v3.5",
                fails=fails, forms=out, exhaust_head=head, fixed_geometry_eff_el_pct=efficiency, combustor=combustor,
                calibration=dict(status=S3.calib_brief(calib).get("status"), n_wheels=S3.calib_brief(calib).get("n_wheels")))


if __name__ == "__main__":
    print(json.dumps(calculate(), indent=2, ensure_ascii=False, allow_nan=False))
