"""Match one GG and two free PT stages with the project recuperated two-shaft thermodynamic cycle."""
import csv
import hashlib
import json
import math
import sys
from pathlib import Path
from unittest.mock import patch

from scipy.optimize import root

import stage_alternative as alt
import stage_alternative_cooling as cooling
from blocks import chain, turbine

SEEDS = Path(__file__).with_name('gg_redesign_genomes.json')
ROLES = ('economy', 'unload14')


def capture(seed, override=None):
    g = seed['g']
    if hashlib.sha256(json.dumps(g, separators=(',', ':')).encode()).hexdigest() != seed['sha256']:
        raise ValueError('Derivative genome hash differs')
    decoded = alt.ps.decode(g, 'KV-3')
    if override:
        decoded['eta'] = dict(source='задано', comp=override[0], gg=override[1], pt=override[2])
    run, stage_chain = chain.run, turbine.chain_stages
    specs, view = [], []

    def observe_run(spec):
        ch = run(spec)
        specs.append((ch, spec))
        return ch

    def observe_stage(C, fc, perf, geom, ch, air):
        view.append((C, fc, perf, geom, ch, air))
        return stage_chain(C, fc, perf, geom, ch, air)

    with patch.object(chain, 'run', observe_run), patch.object(turbine, 'chain_stages', observe_stage):
        rec = alt.model.pe.evaluate(concept=decoded, detail=True, uid=seed['id'])
    [(C, fc, perf, geom, ch, air)] = view
    [spec] = [s for q, s in specs if q is ch]
    if not (ch['ok'] and C['rotors'] == 2 and fc['cores'] == 1 and (fc['nt'], fc['npt']) == (1, 2)
            and C['turbine']['cool'] == 'K' and C['build']['exh'] == 'свой' and not spec['reheat']
            and not spec['ibc'] and C['fuel']['prep'] in ('нет','подогрев')):
        raise ValueError('Unexpected physical layout')
    if not override and not rec['feasible']:
        raise ValueError('Seed failed project cycle gates')
    return dict(seed=seed, C=C, fc=fc, perf=perf, geom=geom, base=ch, air=air, spec=spec, rec=rec,
                n=(geom['n'],60*geom['pt']['U']/(math.pi*geom['pt']['D'])), U=(perf['Ut'],perf['Upt']),
                shaft_w=air*ch['wnet'])


def section(bound, fc, sec, inlet_p, flow, k, correction):
    n, U = bound['n'][k], bound['U'][k]
    count, phi = (1, fc['phit']) if k == 0 else (2, fc['phipt'])
    r = alt.model.ml.ax_turbine(sec['T_in'], inlet_p, sec['b'], sec['m']*flow, U, n, sec['w'],
                               count, phi, fc['zn'], fc['zt'])
    eff = r['eta_p'] if correction == 'calibrated' else r['eta_p_model']
    e = alt.model.track.FS()._E()
    p = inlet_p * math.exp((e.s0(r['T_out'],sec['b'])-e.s0(sec['T_in'],sec['b']))/(e.Rg(sec['b'])*eff))
    if correction == 'raw' and not math.isclose(p,inlet_p/r['ER'],rel_tol=1.e-10):
        raise ValueError('Raw total pressure is not the blade-row expansion ratio')
    return r, p, eff


def evaluate(bound, trial, correction, resize=False):
    ec, eg, ep = trial
    spec = dict(bound['spec'])
    spec['eta_gg'], spec['eta_pt'] = eg, ep
    spec['stages'] = list(spec['stages'])
    spec['stages'][-1] = (spec['stages'][-1][0], ec)
    ch = chain.run(spec)
    if not ch['ok']:
        raise ValueError(ch['why'])
    air = bound['shaft_w']/ch['wnet']
    fc = bound['fc']
    if resize:
        # FS.derive uses the original rapid-cycle compressor wheel U and inlet density but the updated G.
        n = bound['n'][0]*math.sqrt(bound['air']/air)
        bound = dict(bound, n=(n,bound['n'][1]), geom=dict(bound['geom'], n=n))
    ccs = alt.compressor(fc, bound['geom'], ch, air)
    [cc] = [r for r in ccs if r]
    gg, pt = ch['sections']
    gr, pg, eg_new = section(bound, fc, gg, gg['p_in'], air, 0, correction)
    duct = 1 - spec['dp_duct']
    pr, pp, ep_new = section(bound, fc, pt, pg*duct, air, 1, correction)
    gas = alt.model.track.FS()._E()
    purge = ch.get('purge') or {}
    returned = 0. if purge.get('lost') else purge.get('x_gg', 0.)
    mix_mass = gg['m'] + spec['xr'] + returned
    mix_b = gg['m']*gg['b']/mix_mass
    mix_h = gg['m']*gas.h(gg['T_out'], gg['b']) + spec['xr']*gas.h(ch['T2'], 0)
    if returned:
        mix_h += returned*gas.h(purge['T_gg'], 0)
    if not (math.isclose(pt['m'],mix_mass) and math.isclose(pt['b'],mix_b)
            and math.isclose(pt['T_in'],gas.T_h(mix_h/mix_mass,mix_b),abs_tol=.002)):
        raise ValueError('GG outlet cooling/purge mixing disagrees with PT inlet')
    if not math.isclose(pt['p_in'], gg['p_out']*duct):
        raise ValueError('Unexpected intershaft pressure drop')
    mech = spec.get('eta_m',.99)
    gg_shaft = air*gg['m']*gg['w']*mech
    pt_shaft = air*pt['m']*pt['w']*mech
    imbalance = (gg_shaft-air*ch['wc'], pt_shaft-air*ch['W_fan']-bound['shaft_w'])
    if max(map(abs,imbalance)) > 1.e-4:
        raise ValueError(f'Shaft power mismatch in W: {imbalance}')
    rules = alt.model.level1.ml_rules(fc, dict(ccs=ccs, tm=gr, pm=pr))
    return dict(ch=ch, spec=spec, air=air, ccs=ccs, gg=gr, pt=pr, pg=pg, pp=pp,
                temp_in=(gg['T_in'],pt['T_in']), work=(gg['w'],pt['w']),
                shaft=(gg_shaft,pt_shaft), error=(pg/gg['p_out']-1,pp/ch['p_exit']-1), imbalance=imbalance,
                rules=rules, effective=(cc['eta_p'],eg_new,ep_new), usable_cc=cc, trial=list(trial), n=bound['n'])


def solve(bound, form, resize=False):
    spec = bound['spec']
    x0 = (spec['stages'][-1][1],spec['eta_gg'],spec['eta_pt'])

    def f(x):
        r = evaluate(bound,x,form,resize)
        return [model-trial for model,trial in zip(r['effective'],x)]

    sol = root(f,x0,tol=1.e-9)
    if not sol.success or max(map(abs,f(sol.x)))>1.e-7:
        raise ValueError('Cycle did not converge: '+sol.message)
    r = evaluate(bound,sol.x,form,resize)
    if max(map(abs,r['error'])) > 1.e-6:
        raise ValueError('Matched section boundary pressure mismatch')
    return r


def result(bound, r, form, resize=False, detail=False):
    """For calibrated sections, propagate a constant section poly-efficiency to obtain continuity areas for each row."""
    e, fc, ch = alt.model.track.FS()._E(), bound['fc'], r['ch']
    corrected = []
    for k,(section_data,blade) in enumerate(zip(ch['sections'], (r['gg'],r['pt']))):
        A, U, n = section_data, bound['U'][k], r['n'][k]
        b, m = A['b'], A['m']*r['air']
        pin = A['p_in']
        if k:
            pin = r['pg']*(1-r['spec']['dp_duct'])
        phi = fc['phipt'] if k else fc['phit']
        nst = len(blade['stages'])
        stages = []
        for s in blade['stages']:
            # Rows of calibrated ax_turbine retain raw internal throughflow areas; derive a mass-conserving alternative.
            if form == 'calibrated':
                q = alt.model.ml.ax_turbine(s['T01'],pin,b,m,U,n,A['w']/nst,1,phi,fc['zn'],fc['zt'])['stages'][0]
                p3 = pin * math.exp((e.s0(s['T03'],b)-e.s0(s['T01'],b))/(e.Rg(b)*r['effective'][k+1]))
                cx=U*phi
                t3=e.T_h(e.h(s['T03'],b)-cx**2/2,b)
                rho=p3*math.exp((e.s0(t3,b)-e.s0(s['T03'],b))/e.Rg(b))/(e.Rg(b)*t3)
                D=q['Dm']; h3=m/(rho*cx*math.pi*D)
                hr=(q['H2']+h3)/2
                aa=math.sqrt(alt.model.ml.gam(t3,b)*e.Rg(b)*t3)
                s=dict(q, stage=s['stage'], H3=h3, AN2=math.pi*D*h3*n*n,
                       reaction_hub=1-q['psi']/2/max(.05,1-hr/D)**2,
                       Mw3_tip=math.hypot(cx,U*(1+h3/D))/aa)
                pin=p3
            stages.append(s)
        corrected.append(stages)
    rules=alt.model.level1.ml_rules(fc,dict(ccs=r['ccs'],tm=dict(stages=corrected[0]),pm=dict(stages=corrected[1])))
    geom=dict(bound['geom'],n=r['n'][0])
    perf=dict(bound['perf'],eta_gg=r['trial'][1],eta_pt=r['trial'][2])
    ts=turbine.chain_stages(bound['C'],fc,perf,geom,ch,r['air'])
    for role,rows in zip(('gg','pt'), corrected):
        for target,s in zip(ts[role],rows,strict=True):
            target.update(AN2=s['AN2'],h3=s['H3'],T_rel_in=s['T_rel_in'],T01=s['T01'])
    lf=turbine.life_hot(bound['C'],fc,dict(perf,turb_stages=ts),geom,ch,r['air'])
    bl=bound['rec']['blocks']
    eff=100*ch['eff']*bl['k_el']
    [ref]=[v for v in json.loads(cooling.steam.FLEET.read_bytes())['records'] if v['variant']=='GS']
    props=cooling.steam.steam_properties(cooling.steam.PRESSURE_BAR,105,5)
    power=bl['P_el_kW']
    case=dict(terminal_kw=power,water_t_h=0,eff=eff,fuel_kg_s=r['air']*ch['fuel'],exhaust=r['air']*ch['m_exh'],egt=ch['T_stack']-273.15)
    steam,saving=cooling.station(case,ref,props)
    bad=lambda rules: ','.join(v['code'] for v in rules if not v['ok']) or 'pass'
    row=dict(id=bound['seed']['id'],model=form,gg_rpm=r['n'][0],pt_rpm=r['n'][1],air=r['air'],eff_el=eff,
             fuel=case['fuel_kg_s'],egt=case['egt'],exh=case['exhaust'],steam=steam,saving=saving,
             gg_shaft_MW=r['shaft'][0]/1e6,pt_shaft_MW=r['shaft'][1]/1e6,aux_fan_MW=r['air']*ch['W_fan']/1e6,
             terminal_MW=power/1e3,gg_kJkg=r['work'][0]/1e3,pt_kJkg=r['work'][1]/1e3,
             GG_in_kPa=ch['p4']/1000,GG_out_kPa=r['pg']/1000,GG_target_kPa=ch['sections'][0]['p_out']/1000,
             PT_in_kPa=r['pg']*(1-r['spec']['dp_duct'])/1000,PT_out_kPa=r['pp']/1000,PT_target_kPa=ch['p_exit']/1000,
             GG_pressure_pct=100*r['error'][0],PT_pressure_pct=100*r['error'][1],raw_pt_out_kPa=r['pg']*(1-r['spec']['dp_duct'])/r['pt']['ER']/1000,
             cc_eta=r['trial'][0],gg_eta=r['trial'][1],pt_eta=r['trial'][2],native_l1=bad(r['rules']),continuity_l1=bad(rules),
             GG_M2=corrected[0][0]['M2_hub'],GG_R=corrected[0][0]['reaction_hub'],PT2_R=corrected[1][-1]['reaction_hub'],
             GG_H3_mm=1000*corrected[0][0]['H3'],PT2_H3_mm=1000*corrected[1][-1]['H3'],
             life_h=lf['h_min_x2'],hard_process='unverified',hard_count=None,side_width_m=None,height_m=None,process_life_h=None,
             rpm_mode='derive' if resize else 'fixed',sha256=bound['seed']['sha256'])
    # Exact headroom to R_hub=0 in the free-vortex formula at fixed H2, Dm and loading.
    for label, s in (('GG',corrected[0][0]),('PT2',corrected[1][-1])):
        limit = 2*s['Dm']*(1-math.sqrt(s['psi']/2))-s['H2']
        row[label+'_H3_to_R0_mm'] = 1000*(limit-s['H3'])
    if resize or form=='source':
        if resize:
            compressor=[eta for _,eta in r['spec']['stages']]
            replay=capture(bound['seed'],(compressor,r['trial'][1],r['trial'][2]))
            if not (math.isclose(replay['n'][0],r['n'][0],rel_tol=1.e-8)
                    and math.isclose(replay['air'],r['air'],rel_tol=1.e-8)
                    and math.isclose(replay['base']['sections'][0]['p_out'],ch['sections'][0]['p_out'],rel_tol=1.e-8)):
                raise ValueError('Native project sizing and new operating point disagree')
        else:
            replay=bound
        rec=replay['rec']; pkg=alt.model.recup_lane.dropin_fields(rec)['pkg_fit']
        hard=[rule for rule in rec['blocks']['rules'] if rule.get('hard')]
        codes=sorted(set(rec['reject'])|{rule['code'] for rule in hard if not rule['ok']})
        row.update(hard_process=','.join(codes) or 'pass',hard_count=len(hard),side_width_m=pkg['side_W_m'],height_m=pkg['H_m'],
                   process_life_h=rec['life_hot_min_x2_h'])
        if detail:
            row['process_thermal_stages'] = rec['blocks']['life_hot']['stages']
            row['process_gate_rows'] = hard
    if detail:
        row['native_stages'] = r['gg']['stages'] + r['pt']['stages']
        row['continuity_stages'] = corrected[0] + corrected[1]
        row['l1_rule_count'] = len(rules)
        row['continuity_thermal_stages'] = lf['stages']
    return row


def run(path=SEEDS):
    seeds=json.loads(path.read_bytes())['selected']
    with alt.model.recup_lane._state():
        out = []
        for role in ROLES:
            b = capture(seeds[role]); s = b['spec']; x = (s['stages'][-1][1],s['eta_gg'],s['eta_pt'])
            out.append(result(b,evaluate(b,x,'raw'),'source'))
            for form in ('raw','calibrated'):
                for resize in (False,True):
                    out.append(result(b,solve(b,form,resize),form,resize))
        return out


if __name__ == '__main__':
    rows=run()
    writer=csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator='\n')
    writer.writeheader()
    writer.writerows({k:round(v,8) if isinstance(v,float) else v for k,v in row.items()} for row in rows)
