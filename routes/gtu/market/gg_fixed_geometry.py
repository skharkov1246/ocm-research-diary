"""Re-evaluate turbine losses on the calibrated GG1 annuli, then change only local section efficiency anchors."""
import json
import math
from pathlib import Path

from scipy.optimize import brentq

import gg_offdesign_backpressure as fixed


MARKET = Path(__file__).parent
ml = fixed.match.alt.model.ml


def section(rows, section_flow, U, gas_b, pin, design_pin, eta_design, zn, zt):
    """Fixed design diameters, heights, mean-radius velocity triangles, pitch and clearance."""
    E = fixed.match.alt.model.track.FS()._E()
    rg = E.Rg(gas_b)
    inlet = pin
    labels = []
    for row in rows:
        D, h2, h3 = row["Dm"], row["H2"], row["H3"]
        ca, psi = row["phi"]*U, row["psi"]
        dh = psi*U*U
        t01, t03 = row["T01"], row["T03"]
        h01, h03 = E.h(t01,gas_b), E.h(t03,gas_b)
        if not math.isclose(h01-h03,dh,rel_tol=0.00001):
            raise ValueError("Frozen work and interstage enthalpies differ")
        c2,w2,w3 = math.hypot(ca,psi*U), math.hypot(ca,(psi-1)*U), math.hypot(ca,U)
        t1,t2,t3 = [E.T_h(h-.5*v*v,gas_b) for h,v in ((h01,ca),(h01,c2),(h03,ca))]
        def density(t,p0,t0):
            return p0*math.exp((E.s0(t,gas_b)-E.s0(t0,gas_b))/rg)/(rg*t)
        h1 = section_flow/(density(t1,design_pin,t01)*ca*math.pi*D)
        rho1,rho2 = density(t1,pin,t01),density(t2,pin,t01)
        a1,a2,a3 = [math.sqrt(ml.gam(t,gas_b)*rg*t) for t in (t1,t2,t3)]
        angle2,beta2,beta3 = [math.radians(row[k]) for k in ("alpha2_deg","beta2_deg","beta3_deg")]
        stator = ml._row(math.pi*D/zn,0.,angle2,h2,rho2,c2,t2,gas_b,False,M_in=ca/a1,M_out=c2/a2,
                         htr_in=(D-h1)/(D+h1),dyn_ratio=rho1*ca**2/(rho2*c2**2))
        def raw_pressure(eta):
            t03s = E.T_h(h01-dh/eta,gas_b)
            return pin * math.exp((E.s0(t03s,gas_b)-E.s0(t01,gas_b))/rg)
        def eta_error(eta):
            rho3 = density(t3,raw_pressure(eta),t03)
            rotor = ml._row(math.pi*D/zt,beta2,beta3,(h2+h3)/2,rho3,w3,t3,gas_b,True,
                M_in=w2/a2,M_out=w3/a3,htr_in=(D-h2)/(D+h2),dyn_ratio=rho2*w2*w2/(rho3*w3*w3))
            lost_work = .5*(stator["zeta"]*c2*c2 + rotor["zeta"]*w3*w3)
            clearance_loss = .93*(row["k_cl"]/h3)*(D+h3)/D/math.cos(beta3)
            return dh/(dh+lost_work)*(1-clearance_loss)-eta
        eta = brentq(eta_error,.5,.995)
        p3 = raw_pressure(eta)
        design_p3 = design_pin*math.exp((E.s0(t03,gas_b)-E.s0(t01,gas_b))/(rg*eta_design))
        area = math.pi*D*h3
        if not math.isclose(density(t3,design_p3,t03)*ca*area,section_flow,rel_tol=1.e-7):
            raise ValueError("Calibrated annulus does not reproduce nominal mass flux")
        flow_at_original_angle = density(t3,p3,t03)*ca*area
        def flow_error(cx):
            t = E.T_h(h03-.5*cx*cx,gas_b)
            return density(t,p3,t03)*cx*area-section_flow
        required_cx = brentq(flow_error,.7*ca,1.3*ca)
        labels.append(dict(input_raw_kPa=pin/1000, output_raw_kPa=p3/1000, output_calibrated_kPa=design_p3/1000,
            Dm_mm=D*1000,H2_mm=h2*1000,H3_mm=h3*1000,constant_radial_tip_clearance_mm=row["k_cl"]*1000,
            nominal_flow_kg_s=section_flow, flow_at_frozen_exit_triangle_kg_s=flow_at_original_angle,
            exit_mass_mismatch_pct=100*(flow_at_original_angle/section_flow-1),work_kJ_kg=dh/1000,
            design_Cx_m_s=ca, Cx_to_match_mass_m_s=required_cx,
            exit_relative_flow_angle_change_deg=math.degrees(math.atan2(U,required_cx)-beta3)))
        pin,design_pin = p3,design_p3
    eta_p = (E.s0(rows[0]["T01"],gas_b)-E.s0(rows[-1]["T03"],gas_b))/(rg*math.log(inlet/pin))
    return labels,pin,eta_p


def calculate():
    d = fixed.design()
    w = json.loads((MARKET/"gg_match_margin.json").read_bytes())["winner"]
    with fixed.match.alt.model.recup_lane._state():
        b = fixed.match.capture(w)
        point = fixed.match.solve(b,"calibrated",resize=True)
        cal = fixed.match.result(b,point,"calibrated",resize=True,detail=True)
        rows = cal["continuity_stages"]
        gg,pt = point["ch"]["sections"]
        args = (b["fc"]["zn"],b["fc"]["zt"])
        def evaluate_group(group, states, idx, inlet):
            return section(states,group["m"]*d["air"],b["U"][idx],group["b"],inlet,group["p_in"],
                           d["sections"][idx]["eta_d"],*args)
        gg_rows,pg,raw_gg = evaluate_group(gg,rows[:1],0,gg["p_in"])
        pt_rows,pp,_ = evaluate_group(pt,rows[1:],1,pg*(1-d["spec"]["dp_duct"]))
        _,_,raw_pt = evaluate_group(pt,rows[1:],1,pt["p_in"])
        modified = dict(d,sections=[dict(s,eta_d=eta) for s,eta in zip(d["sections"],(raw_gg,raw_pt))])
        conditions = {}
        cooling = fixed.match.cooling
        ref, = (r for r in json.loads(cooling.steam.FLEET.read_bytes())["records"] if r["variant"]=="GS")
        props = cooling.steam.steam_properties(cooling.steam.PRESSURE_BAR,105,5)
        cols = ("T41_C","gg_rpm","pt_rpm","P_el_MW","air_kg_s","fuel_kg_s","eff_el_pct","PT_exit_kPa","downstream_kPa",
                "capacity_err_gg","capacity_err_pt","compressor_stall","T41_class_headroom_K","exhaust_C","exhaust_kg_s")
        for label,model,mode in (("calibrated_design",d,"fixed"),("raw_fixed_T41",modified,"fixed"),
                                 ("raw_fixed_power",modified,"governed"),("raw_fixed_speeds",modified,"fixed_both_rpm")):
            _,p = fixed.point(model,0.,mode)
            conditions[label] = {k:p[k] for k in cols}
            if label in ("calibrated_design","raw_fixed_power"):
                case=dict(terminal_kw=p["P_el_MW"]*1000,water_t_h=0,eff=p["eff_el_pct"],fuel_kg_s=p["fuel_kg_s"],
                          exhaust=p["exhaust_kg_s"],egt=p["exhaust_C"])
                cap,s8=cooling.station(case,ref,props)
                gas=ref["power_kW"]/1000*ref["heat_rate_kJ_kWh"]/1000
                gs_cap,_=cooling.steam.capacity(ref["exh_flow_kg_s"],ref["exh_temp_C"],gas,props,15)
                added_loss=(max(12-cap,0)-max(8-cap,0))-(max(12-gs_cap,0)-max(8-gs_cap,0))
                s12=s8-added_loss*props[1]/1e6/cooling.steam.BOILER_EFF*cooling.steam.HOURS*cooling.steam.PRICE
                conditions[label].update(steam_capacity_t_h=cap,station_fuel_saving_8_USD_y=s8,station_fuel_saving_12_USD_y=s12)
        return dict(id=w["id"],sha256=w["sha256"], turbine_model=ml.AX_MODEL,
            frozen_capacity_K=[s["K"] for s in d["sections"]],
            calibrated_eta_anchor=[s["eta_d"] for s in d["sections"]], raw_fixed_annulus_eta_anchor=[raw_gg,raw_pt],
            nominal_rpm_GG_PT=[d["n"],d["n_pt"]], downstream_target_kPa=conditions["calibrated_design"]["downstream_kPa"],
            fixed_state=dict(stages=dict(zip(("GG1","PT1","PT2"),gg_rows+pt_rows)),
                turbine_exit_target_kPa=pt["p_out"]/1000,turbine_exit_raw_kPa=pp/1000,
                turbine_exit_mismatch_pct=100*(pp/pt["p_out"]-1)), local_section_match=conditions)


if __name__=="__main__":
    print(json.dumps(calculate(),indent=2,ensure_ascii=False,allow_nan=False))
