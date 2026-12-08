"""Local ISO exhaust-backpressure characteristic for GG1-012659d80533 with a single frozen calibrated geometry."""
import argparse
import csv
import json
import math
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.optimize import least_squares

import gg_match as match
from blocks import chain
import offdesign_l1 as od

MARKET = Path(__file__).parent
CASES = (0., .5, 1., 2.5, 5.)  # additional kPa at the downstream side of the recuperator


def exchanger_design(eps, cr, air):
    if not (0 < eps < 1 and 0 < cr <= 1):
        raise ValueError('Invalid exchanger anchor')
    ntu = eps/(1-eps) if cr == 1 else math.log((1-eps*cr)/(1-eps))/(1-cr)
    return dict(rec=True, G=air, NTU_d=ntu, Cr_d=cr)


def design():
    w = json.loads((MARKET/'gg_match_margin.json').read_bytes())['winner']
    if w['id'] != 'GG1-012659d80533':
        raise ValueError('The selected derivative is not the documented off-design machine')
    with match.alt.model.recup_lane._state():
        b = match.capture(w)
        point = match.solve(b,'calibrated',resize=True)
    spec, ch = point['spec'], point['ch']
    air, (n, n_pt) = point['air'], point['n']
    checks = (spec['ic_after'] == (1,), spec['fuel'] is None, spec['reheat'] is None, spec['shaft']=='free',
              spec['purge']['lost'], spec['eta_gg'] > 0, spec['eta_pt'] > 0,
              math.isclose(air,w['models']['calibrated']['air'],rel_tol=1.e-8))
    if not all(checks):
        raise ValueError('ISO cooling or topology does not reproduce')
    fs = match.alt.model.track.FS()
    mu = fs.stage_mus(b['fc'])
    axial = []
    for i, stage in enumerate(ch['stages'][:3]):
        u = math.sqrt(stage['w']/mu[i]); axial.append(dict(type='О',W_d=air,T1_d=stage['T1'],p1_d=stage['p1'],
                     n_d=n,U_d=u,psi_d=mu[i],eta_d=stage['eta']))
    [cc] = [s for s in point['ccs'] if s]
    sections = []
    for i,(section, count) in enumerate(zip(ch['sections'], (1,2), strict=True)):
        ratio = section['p_in']/section['p_out']
        sections.append(dict(K=od.capacity(air*section['m'],section['T_in'],section['p_in'],ratio),
                            rows=count,eta_d=spec['eta_gg'] if i==0 else spec['eta_pt'],U=b['U'][i],
                            nu_d=od._nu(b['U'][i],section['T_in'],section['b'],ratio**(1/count))))
    # Use secant heat-capacity rates from the already coupled design, and infer NTU from its specified effectiveness.
    ccold=ch['Q_rec']/(ch['T3']-ch['T2']); chot=ch['Q_rec']/(ch['T_rec_in']-ch['T_stack_rec'])
    rec = exchanger_design(spec['rec']['eps'],min(ccold,chot)/max(ccold,chot),air)
    ic = exchanger_design(spec['ic']['eps'],1/spec['ic']['Cr'],air)
    temp_rule=w['models']['calibrated']['temperature_rules']['T41_class']
    return dict(id=w['id'],sha256=w['sha256'],n=n,n_pt=n_pt,air=air,cc=cc,axial=axial,sections=sections,
                spec=spec,rec=rec,ic=ic,design_chain=ch,k_el=b['rec']['blocks']['k_el'],shaft_w=b['shaft_w'],
                T41_limit_C=temp_rule['lim'])


def compressor(d, flow, rpm):
    gas=match.alt.model.track.FS()._E()
    temp, p=gas.T0, gas.P0
    rows, stall=[],[]
    eps=od._eps(d['ic'],flow)
    for i,geom in enumerate(d['axial']):
        # Axial branch of offdesign_l1.comp_chain, at a1=0. Its inlet station is taken after the actual intercooler.
        ratio=(flow*temp/p)/(geom['W_d']*geom['T1_d']/geom['p1_d'])*geom['n_d']/rpm
        u=geom['U_d']*rpm/geom['n_d']
        psi=1-(1-geom['psi_d'])*ratio
        work=max(psi,.02)*u*u
        eta=max(.4,geom['eta_d']*(1-2*(ratio-1)**2))
        tout=gas.T_h(gas.h(temp)+work)
        pi=math.exp(eta*(gas.s0(tout)-gas.s0(temp))/gas.RA)
        rows.append((pi,eta))
        if ratio<.75:
            stall.append('axial'+str(i+1))
        temp,p=tout,p*pi
        if i==1:
            temp -= eps*(temp-gas.T0)
            p *= 1-d['spec']['ic']['dp']
    cc=d['cc']
    s=match.alt.model.ml.cc_off(cc,temp,p,flow/(2 if cc['dbl'] else 1),rpm)
    if not s.get('ok'):
        raise ValueError('Fixed compressor geometry outside the map: '+str(s.get('why')))
    rows.append((s['PRs'],s['eta_p']))
    stall.extend(od._stall(s))
    return rows,stall,s


def evaluate(d, x, dp_kPa, firing):
    gas=match.alt.model.track.FS()._E()
    flow,rpm=d['air']*x[0],d['n']*x[1]
    etas=x[2:4]
    t41=d['spec']['t41'] if firing=='fixed' else d['spec']['t41']+100*x[4]
    rows,stall,cc=compressor(d,flow,rpm)
    # p_exh is downstream of the recuperator, so the exhaust-side 1+dpg is applied exactly once, in chain.run.
    downstream=1.02*gas.P0+1000*dp_kPa
    spec=dict(d['spec'],stages=rows,t41=t41,eta_gg=etas[0],eta_pt=etas[1],p_exh=downstream/gas.P0,
              ic=dict(d['spec']['ic'],eps=od._eps(d['ic'],flow)),rec=dict(d['spec']['rec'],eps=od._eps(d['rec'],flow)))
    ch=chain.run(spec)
    if not ch['ok']:
        raise ValueError(ch['why'])
    if ch['purge']['pt_stage']!=d['design_chain']['purge']['pt_stage']:
        raise ValueError('Secondary air extraction moved; compressor stage flow must be reassembled')
    res,eff_err=[],[]
    for i,(geom,sec) in enumerate(zip(d['sections'],ch['sections'],strict=True)):
        ratio=sec['p_in']/sec['p_out']; u=geom['U']*(rpm/d['n'] if i==0 else 1.)
        cap=od.capacity(flow*sec['m'],sec['T_in'],sec['p_in'],ratio)
        res.append(cap/geom['K']-1)
        nu=od._nu(u,sec['T_in'],sec['b'],ratio**(1/geom['rows']))
        eff_err.append(od._eta_nu(geom['eta_d'],nu,geom['nu_d'])-etas[i])
    remaining=res+eff_err
    power=flow*ch['wnet']; gg,pt=ch['sections']
    if firing=='governed':
        remaining.append(power/d['shaft_w']-1)
    elif firing=='fixed_both_rpm':
        remaining.append(rpm/d['n']-1)
    gg_balance=flow*(.99*gg['m']*gg['w']-ch['wc'])
    pt_balance=flow*(.99*pt['m']*pt['w']-ch['W_fan'])-power
    if max(abs(gg_balance),abs(pt_balance))>1.e-4:
        raise ValueError('Mechanical shaft power balance failed')
    return np.array(remaining),dict(id=d['id'],added_kPa=dp_kPa,control=firing,T41_C=t41,air_kg_s=flow,gg_rpm=rpm,pt_rpm=d['n_pt'],
              P_el_MW=power*d['k_el']/1e6,eff_el_pct=ch['eff']*d['k_el']*100,fuel_kg_s=flow*ch['fuel'],
              T41_class_headroom_K=d['T41_limit_C']-t41,exhaust_kg_s=flow*ch['m_exh'],exhaust_C=ch['T_stack']-273.15,GG_exit_kPa=gg['p_out']/1000,
              PT_in_C=pt['T_in']-273.15,PT_exit_kPa=pt['p_out']/1000,downstream_kPa=downstream/1000,
              compressor_ratio=math.prod(s[0] for s in rows),
              compressor_stall='|'.join(stall),impeller_throat_ratio=cc['choke_i'],diffuser_throat_ratio=cc['choke_d'],
              capacity_err_gg=res[0],capacity_err_pt=res[1],recup_eps=spec['rec']['eps'],ic_eps=spec['ic']['eps'],
              GG_shaft_MW=flow*ch['wc']/1e6,PT_shaft_MW=(power+flow*ch['W_fan'])/1e6,fan_kW=flow*ch['W_fan']/1000)


def point(d, dp, mode, start=None):
    if mode not in ('fixed','governed','fixed_both_rpm'):
        raise ValueError('Unknown governor setting')
    initial=[1.,1.,d['spec']['eta_gg'],d['spec']['eta_pt']]+([0.] if mode!='fixed' else [])
    fun=lambda x:evaluate(d,x,dp,mode)[0]
    out=least_squares(fun,start if start is not None else initial,xtol=1.e-11,ftol=1.e-11,gtol=1.e-11,max_nfev=60)
    residual,row=evaluate(d,out.x,dp,mode)
    if not out.success or max(abs(residual))>2.e-6:
        raise ValueError(f'No attached matching solution at {dp} kPa, {mode}: {residual}')
    return out.x,row


def surge_line(d, op):
    """Use the production peak/stall criterion on the same intercooled map as the operating point."""
    gas=match.alt.model.track.FS()._E()
    def mapped(_,flow,rpm,T,a1=0,choke=None):
        if not math.isclose(T,gas.T0) or a1 or choke:
            raise ValueError('This line is for ISO at zero preswirl on the normal branch')
        try:
            rows,stall,_=compressor(d,flow,rpm)
        except ValueError as exc:
            return dict(out=None, ok=False, why=str(exc), stall=[])
        return dict(out=[dict(pi=pi) for pi,_ in rows],ok=not stall,why=None,stall=stall)
    with patch.object(od,'comp_chain',mapped):
        limit=od.surge(dict(G=d['air'],n_d=d['n']),op['gg_rpm'],gas.T0,op['air_kg_s'])
    if limit is None:
        raise ValueError('No surge estimate on this speed line')
    return dict(surge_margin=(limit['PR']/op['compressor_ratio'])*(op['air_kg_s']/limit['W'])-1,
                surge_flow_kg_s=limit['W'],surge_criterion=limit['criterion'],surge_at_map_edge=limit['left_edge'])


def run():
    d=design(); result=[]
    with match.alt.model.recup_lane._state():
        for mode in ('fixed','governed','fixed_both_rpm'):
            x=None
            for dp in CASES:
                x,row=point(d,dp,mode,x)
                row.update(surge_line(d,row))
                if dp == 0 and not (abs(row['T41_C']-d['spec']['t41'])<.01 and
                                    math.isclose(row['P_el_MW']*1.e6,d['shaft_w']*d['k_el'],rel_tol=1.e-5) and
                                    math.isclose(row['air_kg_s'],d['air'],rel_tol=1.e-5)):
                    raise ValueError('Frozen geometry does not reproduce the matched ISO station')
                result.append(row)
    return d,result


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--csv',required=True,type=Path)
    args=cli.parse_args()
    _,rows=run()
    with args.csv.open('w') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n'); writer.writeheader()
        for row in rows:
            writer.writerow({k:round(v,8) if isinstance(v,float) else v for k,v in row.items()})
