"""GG1-012659d80533 against the funnel L1 v3.5 strength rules, the combustor targets and the exhaust-head lower bound.

python routes/gtu/market/gg_l1v35_check.py > /tmp/gg_l1v35_check.json

The L1 v3.5 strength rules are those of funnel_l1.strength itself (STRENGTH_V35 axial branch, v3.6 flags DISC_V36 and
BLADE2_V36 of patch 0002 held off for the call - v35_rules), called on the stage rows and the
wheel state of each form: rule C of the compressor wheel (burst_c, T_ti, yield_c, te_c; blade_mid_c is a soft flag), rule D of
the GG and PT blades (blade_t, creep_bl, blade_pt, creep_pt) and the equal-strength discs disc_t and disc_pt; plus the
catalogue v2.1 wheel limits U_comp and T_cw (recheck_l1_rules.comp_check_v21), as the v35 set of recheck_l1_rules. Every hard
failure of that set goes to l1v35_fails. The turbine discs take the process geometry of the genome (match.capture) with the
disc annulus of the fixed rows read as funnel_space.derive defines it: mean diameter and exit blade height H3 of the last row
of the section (derive: h is the exit annulus height, the same h as in AN2 = pi*D*h*n^2; the rows' AN2 is pi*Dm*H3*n^2).
The project process model is used read-only for the exhaust head (exh_alt_eff, loss fraction f = 0.8). Everything is an
estimate of the one-dimensional models; no CalculiX, SU2 or Cantera network is run here. Combustor numbers are read from
gg_combustor.json and the NOx target from routes/gtu/combustor/targets.json; they are separate targets, not L1 v3.5 rules.

Forms (loss model x geometry):
- calibrated: calibrated losses; its matched geometry is the fixed annulus of gg_fixed_geometry.json (calibrated_design);
- raw_fixed_power, raw_fixed_T41: raw (internal) losses on the same fixed annulus (gg_offdesign_backpressure.point with the
  raw section anchors of gg_fixed_geometry.json): terminal power held (GG speed and T41 float) or T41 held. Blade and
  wheel geometry is the fixed one; temperatures are mean-radius states of ml.ax_turbine at that operating point;
- raw_resized (reference only): raw losses with the geometry resized to them (gg_match.solve resize=True), not the
  fixed annulus.
"""
import copy
import json
import math
import re
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

from scipy.optimize import brentq

import gg_match as match
import gg_offdesign_backpressure as fixed
import strength_l1_3d as S3
import make_model as MK
import funnel_l1 as L1
import funnel_space as FS
import recheck_l1_rules as RC
import strength_l1 as ST

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "gg_match_margin.json"
COMBUSTOR = HERE / "gg_combustor.json"
TARGETS = HERE.parent / "combustor" / "targets.json"
FIXED = HERE / "gg_fixed_geometry.json"
FORMS = ("calibrated", "raw")
FIXED_RAW = (("raw_fixed_power", "governed"), ("raw_fixed_T41", "fixed"))
GEOMETRY = dict(
    calibrated="фиксированная: калиброванный номинал (gg_fixed_geometry.json, calibrated_design)",
    raw_fixed_power="фиксированная: та же; исходные потери, удержание мощности 5,67 МВт (raw_fixed_power)",
    raw_fixed_T41="фиксированная: та же; исходные потери, T41 номинала (raw_fixed_T41)",
    raw_resized="справочно: размеры пересчитаны под исходные потери (gg_match.solve resize=True), не фиксированная геометрия")
ml = match.alt.model.ml


def r(x, n=4):
    return round(float(x), n)


def blade(q):
    return dict(stage=int(q["stage"]), tau=r(q["tau"], 2), T_blade_C=r(q["T_blade_C"], 2), sigma_root_MPa=r(q["sigma_root_MPa"], 2),
                sigma_allow_25000h_MPa=r(q["sigma_allow_MPa"], 2), creep_ratio=r(q["creep_ratio"]),
                life_mean_h=round(float(q["life_h"])), overspeed_ratio=r(q["overspeed_ratio"]))


def rule(x):
    return dict(code=x["code"], ok=bool(x["ok"]), val=r(x["val"]), lim=r(x["lim"]), soft=bool(x.get("soft")), text=x["text"])


def pt_alloy(C):
    """PT blade alloy and density from the decoded concept, as funnel_l1 (S3.pt_blade_alloy of turbine make and material)."""
    return S3.pt_blade_alloy(C["turbine"]["make"], C["turbine"]["mat"])


def wheel_mat(C, k, n):
    """Compressor wheel alloy of stage k of n, as funnel_l1 takes it (funnel_space._stage_mat of the funnel concept that
    process/blocks/concept.to_funnel builds): aluminium only on the first stage, Ti64 after it; the last stage from mat_last
    (gene cwlast) unless the wheels are nickel. The concept's compressor material is the first stage's."""
    c = dict(mat_cw=C["compressor"]["mat"])
    if C["compressor"].get("mat_last"):
        c["mat_cw_last"] = C["compressor"]["mat_last"]
    return FS._stage_mat(c, k, n)


def exit_head(b, stage, gas=None):
    """Static/total state after the last PT rotor at the mean radius: q/p0 = 1 - p/p0."""
    e = match.alt.model.track.FS()._E()
    gas = b["base"]["sections"][1]["b"] if gas is None else gas
    cx = stage.get("Cx") or stage["phi"] * b["U"][1]
    t3 = e.T_h(e.h(stage["T03"], gas) - cx ** 2 / 2, gas)
    gam = match.alt.model.ml.gam(t3, gas)
    mach = cx / math.sqrt(gam * e.Rg(gas) * t3)
    p0_p = (1 + (gam - 1) / 2 * mach ** 2) ** (gam / (gam - 1))
    return dict(Cx_m_s=r(cx, 1), M=r(mach, 3), q_over_p0=r(1 - 1 / p0_p))


def exit_axial_velocity(row, T03, p03, gas, flow):
    """Axial velocity that passes the PT flow through the fixed exit annulus pi*Dm*H3 at the exit total state."""
    e = match.alt.model.track.FS()._E()
    rg, area = e.Rg(gas), math.pi * row["Dm"] * row["H3"]

    def error(cx):
        t = e.T_h(e.h(T03, gas) - cx * cx / 2, gas)
        return p03 * math.exp((e.s0(t, gas) - e.s0(T03, gas)) / rg) / (rg * t) * cx * area - flow
    return brentq(error, 50., 600.)


def stage_states(b, d, ch, air, n_gg):
    """Mean-radius stage states (ml.ax_turbine) at an operating point of the fixed annulus: design phi, mean diameter kept
    (U scales with the shaft speed), work split equally between rows as in the design."""
    fc = b["fc"]
    gg, pt = ch["sections"]
    rg = ml.ax_turbine(gg["T_in"], gg["p_in"], gg["b"], gg["m"] * air, b["U"][0] * n_gg / d["n"], n_gg, gg["w"], 1,
                       fc["phit"], fc["zn"], fc["zt"])
    rp = ml.ax_turbine(pt["T_in"], pt["p_in"], pt["b"], pt["m"] * air, b["U"][1], d["n_pt"], pt["w"], 2,
                       fc["phipt"], fc["zn"], fc["zt"])
    return rg["stages"] + rp["stages"]


def operating_point(model, mode):
    """gg_offdesign_backpressure.point at ISO (0 kPa added) with the chain result and the impeller inlet state."""
    x, row = fixed.point(model, 0., mode)
    chains, impeller = [], []
    run, cc_off = fixed.chain.run, ml.cc_off

    def chain_spy(spec):
        chains.append(run(spec))
        return chains[-1]

    def cc_spy(st, T01, p01, m_side, n, *args, **kw):
        impeller.append(dict(T01=T01, n=n, out=cc_off(st, T01, p01, m_side, n, *args, **kw)))
        return impeller[-1]["out"]
    with patch.object(fixed.chain, "run", chain_spy), patch.object(ml, "cc_off", cc_spy):
        _, again = fixed.evaluate(model, x, 0., mode)
    if again != row:
        raise ValueError("Repeated off-design evaluation differs")
    return row, chains[-1], impeller[-1]


# L1 v3.5 = funnel_l1 with the v3.6 switches of patch 0002 off (19.12.2026): the GG disc stays printed IN718 without the rim
# limit (no disc_Trim_t), no yield_bl2 / yield_pt2. The check and the numbers published from it are v3.5; v3.6 is the default.
V35_FLAGS = dict(DISC_V36=False, BLADE2_V36=False)


@contextmanager
def v35_rules():
    """funnel_l1.strength with the L1 v3.5 rule set: V35_FLAGS set for the duration of the block, the previous values restored"""
    with patch.multiple(L1, **V35_FLAGS):
        yield


def funnel_call(b, rows, k_cc, wheel, n_gg, n_pt, height=None):
    """funnel_l1.strength itself on the given stage rows (GG row first, then the PT rows), the wheel state of stage k_cc and the
    shaft speeds. Turbine discs: process geometry of the genome with the disc annulus of the rows as funnel_space.derive takes
    it (mean diameter and exit height H3 of the last row of the section); height(row) replaces H3 for a sensitivity check."""
    height = height or (lambda q: q["H3"])
    g = copy.deepcopy(b["geom"])
    g["tg"] = dict(g["tg"], D=rows[0]["Dm"], h=height(rows[0]))
    g["pt"] = dict(g["pt"], D=rows[-1]["Dm"], h=height(rows[-1]))
    ccs = [None] * len(g["stages"])
    ccs[k_cc] = wheel
    sol = dict(n=n_gg, ccs=ccs, tm=dict(stages=rows[:1]), pm=dict(stages=rows[1:]))
    with v35_rules():
        return L1.strength(b["fc"], dict(n_pkg=n_pt), None, g, sol)


def v21_limits(b, k_cc, wheel):
    """Wheel limits of catalogue v2.1 for the non-axial stage (U_comp, hard T_cw), as recheck_l1_rules adds them to set v35."""
    mat = b["geom"]["stages"][k_cc]["mat"]
    wl = [(k_cc, mat, wheel["U2"], wheel["D2"], wheel["b2"], wheel["beta2b_deg"], wheel["T01"] - 273.15, wheel["T02"] - 273.15,
           "фиксированное колесо", wheel.get("dbl"))]
    return RC.comp_check_v21(dict(concept=b["fc"]), wl)


def disc(d, n, D, h, T_rim):
    return dict(material=d["material"], n_rpm=r(n, 1), Dm_m=r(D), h_m=r(h), R_rim_m=r(d["R"]), T_rim_C=r(T_rim, 2),
                sigma_d_MPa=r(d["sigma_d_MPa"], 2), governed_by=d["governed_by"], ratio=r(d["ratio"]), ratio_max=ST.DISC_RATIO_MAX)


def disc_to_limit(b, rows, k_cc, wheel, n_gg, n_pt, d):
    """One quantity changed, everything else held (estimate): the exponent rho*omega^2*R^2/(2*sigma_d) of the equal-strength
    disc must shrink by k = ln(DISC_RATIO_MAX)/ln(ratio): sigma_d up by 1/k, or the GG speed down to sqrt(k), or the live-rim
    radius down to sqrt(k); or the rim cooled by dT (funnel_l1.strength with the GG metal temperature lowered by dT)."""
    k = math.log(ST.DISC_RATIO_MAX) / math.log(d["ratio"])

    def excess(dT):
        cooled = [dict(rows[0], T_rel_in=rows[0]["T_rel_in"] - dT)] + rows[1:]
        out, _ = funnel_call(b, cooled, k_cc, wheel, n_gg, n_pt)
        return out["turb"]["disc"]["ratio"] - ST.DISC_RATIO_MAX
    dT = brentq(excess, 0., 300., xtol=1e-6)
    return dict(exponent_factor=r(k), sigma_d_needed_MPa=r(d["sigma_d_MPa"] / k, 1), sigma_d_factor=r(1 / k),
                gg_rpm_at_limit=r(n_gg * math.sqrt(k), 0), speed_factor=r(math.sqrt(k)), rim_radius_factor=r(math.sqrt(k)),
                rim_cooling_K=r(dT, 1),
                note="оценка: меняется одна величина, остальное как в правиле disc_t (сплав диска IN718 модели strength_l1)")


def strength(b, rows, k_cc, wheel, n_gg, n_pt):
    """The whole L1 v3.5 strength set (funnel_l1.strength and the v2.1 wheel limits) on given stage rows, wheel and speeds."""
    out, R = funnel_call(b, rows, k_cc, wheel, n_gg, n_pt)
    rules = [rule(x) for x in R + v21_limits(b, k_cc, wheel)]
    stage = k_cc + 1
    t, p = out["turb"], out["pt"]
    gg_disc = disc(t["disc"], n_gg, rows[0]["Dm"], rows[0]["H3"], t["T_blade_C"] - 150.0)
    if not gg_disc["ratio"] <= gg_disc["ratio_max"]:
        gg_disc["to_limit"] = disc_to_limit(b, rows, k_cc, wheel, n_gg, n_pt, t["disc"])
    mean, _ = funnel_call(b, rows, k_cc, wheel, n_gg, n_pt, height=lambda q: 0.5 * (q["H2"] + q["H3"]))
    first, _ = funnel_call(b, rows[:2], k_cc, wheel, n_gg, n_pt)
    discs = dict(
        gg=gg_disc,
        pt=disc(p["disc"], n_pt, rows[-1]["Dm"], rows[-1]["H3"], p["T_blade_C"] - 150.0),
        reference=dict(
            gg_ratio_mean_height=r(mean["turb"]["disc"]["ratio"]), pt_ratio_mean_height=r(mean["pt"]["disc"]["ratio"]),
            pt_ratio_first_row=r(first["pt"]["disc"]["ratio"]),
            note="справочно, не правила: высота лопатки (H2+H3)/2 вместо H3; диск СТ на венце PT1 (правило funnel_l1 — один "
                 "диск СТ по последнему венцу)"))
    return dict(pt_blades=[blade(q) for q in p["stages"]],
                gg_blade=dict(blade(t["stages"][0]), alloy=t["alloy"], n_cool=t["n_cool"]),
                discs=discs,
                wheels=[dict(stage=stage, material=b["geom"]["stages"][k_cc]["mat"], U2_m_s=r(wheel["U2"], 1), D2_m=r(wheel["D2"]),
                             rules=[x for x in rules if re.fullmatch(rf"\D+{stage}", x["code"])])],
                l1v35_rules=rules)


def lower_bound(b, model, pt_work, loss_f):
    """The process-model rule (blocks/evaluator.exh_eta_penalty) on the fixed annulus: the PT section efficiency anchor loses
    f*(phi*U)^2/2 / dh_s, dh_s = w/eta of the PT section at the design of this loss model; then the off-design match."""
    eta = model["sections"][1]["eta_d"]
    d_eta = loss_f * (b["fc"]["phipt"] * b["U"][1]) ** 2 / 2 / (pt_work / eta)
    low = dict(model, sections=[model["sections"][0], dict(model["sections"][1], eta_d=eta - d_eta)])
    out = dict(d_eta_pt=r(d_eta, 5))
    for label, mode in (("power_held", "governed"), ("T41_held", "fixed")):
        _, p = fixed.point(low, 0., mode)
        out[label] = dict(eff_el_pct=r(p["eff_el_pct"], 3), P_el_MW=r(p["P_el_MW"], 4), T41_C=r(p["T41_C"], 2),
                          T41_class_headroom_K=r(p["T41_class_headroom_K"], 2), gg_rpm=r(p["gg_rpm"], 1))
    return out


def calculate():
    w = json.loads(SOURCE.read_bytes())["winner"]
    fixed_json = json.loads(FIXED.read_bytes())
    if (w["id"], w["sha256"]) != (fixed_json["id"], fixed_json["sha256"]):
        raise ValueError("Winner and fixed-geometry candidate differ")
    if "steam_basis" in fixed_json:
        raise ValueError("gg_fixed_geometry.json must hold the published steam basis")
    seed = dict(id=w["id"], sha256=w["sha256"], parent=w["parent"], g=w["g"])
    calib = S3.load_calib()
    d = fixed.design()
    out = {}
    with match.alt.model.recup_lane._state():
        b = match.capture(seed)
        C = b["C"]
        # Wheel alloys per stage: the captured geometry (funnel_space._stage_mats) and the rule of funnel_l1 must agree.
        mats = [s["mat"] for s in b["geom"]["stages"]]
        if mats != [wheel_mat(C, k, len(mats)) for k in range(len(mats))]:
            raise ValueError("Captured wheel alloys differ from funnel_space._stage_mat")
        # funnel_l1.strength takes the blade alloys from the funnel concept (mat_tw, m_tw); the decoded concept must agree.
        fc = b["fc"]
        if fc["mat_tw"] != C["turbine"]["mat"] or S3.pt_blade_alloy(fc["m_tw"], fc["mat_tw"]) != pt_alloy(C):
            raise ValueError("Funnel concept and decoded concept differ in the turbine blade alloys")
        for form in FORMS:
            point = match.solve(b, form, resize=True)
            res = match.result(b, point, form, resize=True, detail=True)
            stages = res["continuity_stages"]
            (k_cc, cc), = ((k, cc) for k, cc in enumerate(point["ccs"]) if cc)
            name = "raw_resized" if form == "raw" else form
            out[name] = dict(geometry=GEOMETRY[name], eff_el_pct=r(res["eff_el"]), stage_reading="continuity_stages",
                             **strength(b, stages, k_cc, cc, *point["n"]), pt2_exit=exit_head(b, stages[-1]))
            if form == "calibrated":
                rows, cal_cc, cal_k, cal_n = stages, cc, k_cc, point["n"]
        # The disc annulus is read as funnel_space.derive defines it: the rows' AN2 is pi*Dm*H3*n^2, H3 the exit blade height.
        if not all(math.isclose(q["AN2"], math.pi * q["Dm"] * q["H3"] * cal_n[min(i, 1)] ** 2, rel_tol=1e-9)
                   for i, q in enumerate(rows)):
            raise ValueError("Stage rows do not carry AN2 = pi*Dm*H3*n^2")
        # The calibrated matched geometry is the fixed annulus: same speeds, the same stage states from the design chain,
        # and continuity at the PT2 exit returns the design axial velocity.
        same = stage_states(b, d, d["design_chain"], d["air"], d["n"])
        if not (math.isclose(cal_n[0], d["n"], rel_tol=1e-12) and math.isclose(cal_n[1], d["n_pt"], rel_tol=1e-12) and
                all(math.isclose(q["T_rel_in"], s["T_rel_in"], rel_tol=1e-9) for q, s in zip(rows, same, strict=True))):
            raise ValueError("Fixed annulus stage states do not reproduce the calibrated geometry")
        pt0 = d["design_chain"]["sections"][1]
        if not math.isclose(exit_axial_velocity(rows[-1], same[-1]["T03"], pt0["p_out"], pt0["b"], pt0["m"] * d["air"]),
                            b["fc"]["phipt"] * b["U"][1], rel_tol=1e-6):
            raise ValueError("Fixed PT2 exit annulus does not pass the design flow at the design axial velocity")
        if not math.isclose(cal_cc["D2"], d["cc"]["D2"], rel_tol=1e-12):
            raise ValueError("Fixed impeller differs from the calibrated geometry")
        raw = dict(d, sections=[dict(s, eta_d=eta) for s, eta in
                                zip(d["sections"], fixed_json["raw_fixed_annulus_eta_anchor"], strict=True)])
        raw_chain = None
        for name, mode in FIXED_RAW:
            row, ch, imp = operating_point(raw, mode)
            published = fixed_json["local_section_match"][name]
            if not (math.isclose(row["eff_el_pct"], published["eff_el_pct"], rel_tol=1e-9)
                    and math.isclose(row["pt_rpm"], d["n_pt"], rel_tol=1e-12)):
                raise ValueError(f"{name} does not reproduce gg_fixed_geometry.json")
            air, n_gg = row["air_kg_s"], row["gg_rpm"]
            states = stage_states(b, d, ch, air, n_gg)
            # Fixed blades: AN2 scales with the GG speed squared (PT speed is held); metal temperature of this point.
            fixed_rows = [dict(q, AN2=q["AN2"] * ((n_gg / d["n"]) ** 2 if i == 0 else 1.), T_rel_in=s["T_rel_in"],
                               T01=s["T01"], T03=s["T03"]) for i, (q, s) in enumerate(zip(rows, states, strict=True))]
            wheel = dict(d["cc"], U2=math.pi * d["cc"]["D2"] * imp["n"] / 60, T01=imp["T01"], T02=imp["out"]["T02"])
            pt = ch["sections"][1]
            cx = exit_axial_velocity(rows[-1], states[-1]["T03"], pt["p_out"], pt["b"], pt["m"] * air)
            out[name] = dict(geometry=GEOMETRY[name], eff_el_pct=r(row["eff_el_pct"]),
                             operating_point=dict(P_el_MW=r(row["P_el_MW"]), T41_C=r(row["T41_C"], 2), gg_rpm=r(n_gg, 1),
                                                  pt_rpm=r(row["pt_rpm"], 1), air_kg_s=r(air)),
                             stage_reading="fixed annulus rows (calibrated continuity_stages) + ml.ax_turbine states",
                             **strength(b, fixed_rows, cal_k, wheel, n_gg, row["pt_rpm"]),
                             pt2_exit=exit_head(b, dict(states[-1], Cx=cx), gas=pt["b"]))
            if name == "raw_fixed_power":
                raw_chain = ch
        alt = b["rec"]["blocks"]["exh_alt_eff"]
        head = dict(
            process_model=dict(eff_el_pct=r(b["rec"]["eff_el"], 3), lower_bound_eff_el_pct=r(alt["eff_el"], 3),
                               loss_f=alt["loss_f"], d_eta_last=r(alt["d_eta_last"], 5), turbine=alt["turbine"],
                               basis=alt["basis"],
                               note="модель процесса проекта (свой цикл и свой КПД генома), не фиксированная геометрия"),
            fixed_geometry=dict(
                calibrated=dict(eff_el_pct=r(fixed_json["local_section_match"]["calibrated_design"]["eff_el_pct"], 3),
                                **lower_bound(b, d, pt0["w"], alt["loss_f"])),
                raw_fixed_power=dict(eff_el_pct=r(fixed_json["local_section_match"]["raw_fixed_power"]["eff_el_pct"], 3),
                                     **lower_bound(b, raw, raw_chain["sections"][1]["w"], alt["loss_f"])),
                note="то же правило f = 0,8 на фиксированной геометрии: КПД сечения PT снижен на d_eta_pt, режим подобран "
                     "gg_offdesign_backpressure (power_held — 5,67 МВт, T41 растёт; T41_held — T41 номинала, мощность падает); "
                     "оценка"))
    comb = json.loads(COMBUSTOR.read_bytes())["candidate_100"]
    nox_target, = (t["target"]["max"] for t in json.loads(TARGETS.read_bytes())["targets"] if t["id"] == "nox_gas")
    combustor = dict(NOx_ppmvd_15O2=r(comb["gas"]["NOx"], 2), NOx_target_ppmvd=nox_target,
                     dp_required_kPa=r(comb["original_air_area_dp_required_Pa"] / 1000, 2),
                     dp_available_kPa=r(comb["cycle_dp_available_Pa"] / 1000, 2),
                     basis="оценка: сеть реакторов Cantera на границах GG1 и несжимаемое отверстие с фиксированным CD (gg_combustor.json)",
                     note="не правило L1 v3.5: NOx — цель nox_gas из routes/gtu/combustor/targets.json; перепад смесителя — "
                          "потребный против доступного в цикле (gg_combustor.json)")
    l1_fails = sorted(f"{form}:{x['code']}" for form, v in out.items() if form != "raw_resized"
                      for x in v["l1v35_rules"] if not x["ok"] and not x["soft"])
    combustor_fails = []
    if combustor["NOx_ppmvd_15O2"] > nox_target:
        combustor_fails.append("nox_gas")
    if combustor["dp_required_kPa"] > combustor["dp_available_kPa"]:
        combustor_fails.append("dp")
    efficiency = {form: r(fixed_json["local_section_match"][name]["eff_el_pct"], 3)
                  for form, name in (("calibrated", "calibrated_design"), ("raw", "raw_fixed_power"))}
    status = ("условный: не проходит правила L1 v3.5" if l1_fails else "проходит проверенные правила L1 v3.5") + \
        ("; камера сгорания не достигает своих целей" if combustor_fails else "")
    return dict(id=w["id"], sha256=w["sha256"],
                about="Проверка условного кандидата по правилам L1 v3.5 на фиксированной геометрии: весь набор прочности "
                      "funnel_l1.strength (колесо компрессора, лопатки ГГ и СТ, диски disc_t и disc_pt) и пределы колеса "
                      "каталога v2.1, как набор v35 recheck_l1_rules; отдельно — цели камеры сгорания и нижняя граница КПД без "
                      "восстановления динамического напора за PT2. Всё — оценка одномерных моделей.",
                rule_set=dict(source="funnel_l1.strength (STRENGTH_V35) + recheck_l1_rules.comp_check_v21",
                              codes=[x["code"] for x in out["calibrated"]["l1v35_rules"]],
                              disc_annulus="средний диаметр и высота лопатки на выходе H3 последнего венца секции, как h в "
                                           "funnel_space.derive (тот же h в AN2 = pi*D*h*n^2); прочее — геометрия процесса генома"),
                status=status, l1v35_fails=l1_fails, combustor_fails=combustor_fails,
                forms={k: out[k] for k in ("calibrated", "raw_fixed_power", "raw_fixed_T41", "raw_resized")}, exhaust_head=head,
                fixed_geometry_eff_el_pct=efficiency, combustor=combustor,
                calibration=dict(status=S3.calib_brief(calib).get("status"), n_wheels=S3.calib_brief(calib).get("n_wheels")))


if __name__ == "__main__":
    print(json.dumps(calculate(), indent=2, ensure_ascii=False, allow_nan=False))
