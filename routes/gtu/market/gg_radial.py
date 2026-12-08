"""Radial-equilibrium screen on the hot-flow GG rings of the two PT2 candidates."""
import argparse
import csv
import json
import math
import sys
from functools import lru_cache

import numpy as np
from scipy.optimize import bisect, brentq

from archive_aero_gg import UIDS, DETAILS, capture, ml, recup_lane, turbine


class Gas:
    """Vectorised linear interpolation of the same FastGas composition table."""
    def __init__(self, base, b):
        self.t = base.T_lo + base.dT * np.arange(base.nT)
        self.h_tab = (1-b) * np.array(base.HA) + b * np.array(base.HS)
        self.s_tab = (1-b) * np.array(base.SA) + b * np.array(base.SS)
        self.R = base.Rg(b)

    def h(self, t):
        return np.interp(t, self.t, self.h_tab)

    def T(self, h):
        if np.any(h <= self.h_tab[0]) or np.any(h >= self.h_tab[-1]):
            raise ValueError('Gas enthalpy beyond project table')
        return np.interp(h, self.h_tab, self.t)

    def s(self, t):
        return np.interp(t, self.t, self.s_tab)

    def sound(self, t):
        cp = (self.h(t+1)-self.h(t-1))/2
        return np.sqrt(self.R*t*cp/(cp-self.R))


def cases():
    inputs = json.loads(DETAILS.read_bytes())['rows']
    with recup_lane._state():
        for uid in UIDS:
            row, = (r for r in inputs if r['uid'] == uid)
            _, c, geom, chain, st, sections = capture(row)
            last, = st['gg']
            a, = (p for p, local in sections if local[0] is last)
            assert c['rotors'] == 2 and a['nst'] == 1 and last['cooled'] and chain['purge']['lost']
            assert a['mix'][0][0] > 0 and math.isclose(geom['n'],a['n'])
            tw = c['turbine']
            m = a['m']
            u, rpm = a['U'], a['n']
            fit = ml.ax_turbine(a['T0in'], a['p0in'], a['b'], m, u, rpm, a['w_tot'], 1, a['phi'], tw['zn'], tw['zt'])
            s, = fit['stages']
            gas = Gas(turbine.T.FS()._E(),a['b'])
            rm = s['Dm']/2
            yield dict(uid=uid, g=gas, m=m, U=u, om=rpm*math.pi/30, rpm=rpm, w=a['w_tot'],
                       h0=gas.h(a['T0in']), T0=a['T0in'], p0=a['p0in'], cx=u*a['phi'], rm=rm,
                       rh=rm-s['H2']/2, rt=rm+s['H2']/2, rh3=rm-s['H3']/2, rt3=rm+s['H3']/2,
                       H2=s['H2'], H3=s['H3'], p03=a['p0in']/fit['ER'], T03=s['T03'],
                       Rref=s['reaction_hub'], Mref=s['M2_hub'], coolant=m*a['mix'][0][0],
                       mechanical_efficiency=0.99)  # chain.run default on the free turbine cycle


@lru_cache(maxsize=8)
def quadrature(order):
    return np.polynomial.legendre.leggauss(order)


def ring(c, exponent, order=96):
    n = exponent
    nodes, weights = quadrature(order)
    width = c['rt']-c['rh']
    r = np.r_[c['rh'], c['rh'] + (nodes+1)*width/2, c['rt']]
    da = 2*np.pi*r*np.r_[0., weights*width/2, 0.]
    x, xt = r/c['rm'], c['rt']/c['rm']
    # cx(r)^2 = cx(tip)^2 + A^2 f(r); expm1 handles the limit near n=0.
    f = (2*np.log(xt/x) if n == 0 else (n+1)/n * (-xt**(2*n)*np.expm1(2*n*np.log(x/xt))))
    return r, da, x**n, f


def flow(c, args, qtip, amp):
    r, da, power_law, f = args
    gas = c['g']
    cx = np.sqrt(qtip*qtip + amp*amp*f)
    ct = amp*power_law
    v2 = cx**2 + ct**2
    t = gas.T(c['h0'] - v2/2)
    p = c['p0']*np.exp((gas.s(t)-gas.s(c['T0']))/gas.R)
    dm = da*p/(gas.R*t)*cx
    w = c['om']*r*ct
    return dict(cx=cx, ct=ct, v2=v2, t=t, p=p, dm=dm, w=w,
                m=sum(dm), wbar=np.dot(w,dm)/sum(dm))


def given_tip(c, n, args, q):
    if n == -1:
        return flow(c,args,q,c['w']/c['U'])
    lo = c['w']/c['U']*(c['rm']/c['rt'])**(n+1)
    hi = c['w']/c['U']*(c['rm']/c['rh'])**(n+1)
    amp = brentq(lambda a:flow(c,args,q,a)['wbar']-c['w'], lo, hi, xtol=1.e-10)
    return flow(c,args,q,amp)


def nozzle(c,n,args):
    # Follow the positive low-axial-speed branch connected to the archive state.
    # A high-axial-Mach branch, should it exist, is outside this continuation.
    low = 1.e-4
    floor = given_tip(c,n,args,low)['m']
    if floor > c['m']:
        return None, floor
    for high in np.arange(25., 626., 25.):
        if given_tip(c,n,args,high)['m'] >= c['m']:
            q = brentq(lambda q:given_tip(c,n,args,q)['m']-c['m'],low,high,xtol=1.e-9)
            return given_tip(c,n,args,q),floor
        low = high
    return None, floor


def exit_section(c, section, pressure_scale):
    # Isentropic across the span at station 3, with entropy set by the selected
    # reference total pressure at T03. Zero swirl then gives constant static p3,T3.
    g, m = c['g'], c['m']
    h03 = c['h0']-section['w']
    expected_area = math.pi*(c['rt3']**2-c['rh3']**2)
    min_h03 = min(h03)

    def outlet(q_min):
        h3 = min_h03 - q_min**2/2
        t3 = g.T(h3)
        p3 = pressure_scale*c['p03']*math.exp((g.s(t3)-g.s(c['T03']))/g.R)
        cx3 = np.sqrt(q_min*q_min+2*(h03-min_h03))
        da = section['dm'] * g.R*t3/(p3*cx3)
        return h3,t3,p3,cx3,da

    low = .01
    for high in np.arange(10., 611., 10.):
        if sum(outlet(low)[-1]) >= expected_area >= sum(outlet(high)[-1]):
            q = brentq(lambda u:sum(outlet(u)[-1])-expected_area,low,high)
            h3,t3,p3,cx3,da = outlet(q)
            if max(cx3)/g.sound(t3) >= 1:
                return None
            h2 = c['h0']-section['v2']/2
            h1 = c['h0']-c['cx']**2/2   # axial stator inlet, uniform archival velocity
            w = section['w']
            if h1 <= h3 or not math.isclose(sum(da), expected_area, rel_tol=1.e-8):
                raise ValueError('Exit area or stage static drop inconsistent')
            # dm and local shaft work travel with the same streamtube; da maps it
            # to the exit annulus. At the two walls f=0 and f=1 respectively.
            return dict(R_hub=(h2[0]-h3)/(h1-h3), R_work_hub=(h2[0]-h3)/w[0],
                        p3_kPa=p3/1000, T3_K=t3, ca3_hub=cx3[0], ca3_tip=cx3[-1],
                        area3_rel=(sum(da)/expected_area-1), h03_mass_err_J_kg=np.dot(h03,section['dm'])/m-(c['h0']-c['w']))
        low=high
    return None


def barrier(c, limit=1.2):
    g = c['g']
    factor = math.sqrt(1+2*math.log(c['rt']/c['rh']))
    v = c['w']/(c['om']*c['rt'])*factor
    temperature = g.T(c['h0']-.5*v*v)
    vmax = brentq(lambda a: a/g.sound(g.T(c['h0']-.5*a*a))-limit,100.,1000.)
    work_max = vmax*c['om']*c['rt']/factor
    min_rpm = c['rpm']*c['w']/work_max
    return dict(hub_M_bound=v/g.sound(temperature), limit_M_velocity_m_s=vmax,
                work_max_kJ_kg=work_max/1000, work_min_reduction_pct=100*(1-work_max/c['w']),
                rpm_min=min_rpm, rpm_min_increase_pct=100*(min_rpm/c['rpm']-1))


def evaluate(c,n,order=96):
    if not -1 <= n <= 0:
        raise ValueError('The analytic bound assumes −1 ≤ exponent ≤ 0')
    args = ring(c,n,order)
    section,floor = nozzle(c,n,args)
    out=dict(uid=c['uid'], exponent=round(n,5), quadrature=order, target_m_kg_s=c['m'],
             target_w_kJ_kg=c['w']/1000, coolant_after_kg_s=c['coolant'], rpm=c['rpm'],
             H2_mm=c['H2']*1000, H3_mm=c['H3']*1000, baseline_L1_Mhub=c['Mref'], baseline_L1_Rhub=c['Rref'],
             **barrier(c), mass_at_nearzero_ca_tip=floor, status='no_low_axial_branch')
    if section is None:
        return out
    g, s = c['g'], section
    mach=np.sqrt(s['v2'])/g.sound(s['t'])
    # Velocity in the frame of the rotating blade, stagnated isenthalpically.
    trel=g.T(g.h(s['t'])+.5*(s['cx']**2+(s['ct']-c['om']*args[0])**2))
    out.update(status='no_subsonic_exit_closure', mass_rel=s['m']/c['m']-1, work_rel=s['wbar']/c['w']-1,
               M2_hub=mach[0], M2_tip=mach[-1], ca2_hub=s['cx'][0], ca2_tip=s['cx'][-1],
               ctheta2_hub=s['ct'][0], ctheta2_tip=s['ct'][-1], T2_hub_K=s['t'][0],T2_tip_K=s['t'][-1],
               Trel2_hub_K=trel[0],Trel2_tip_K=trel[-1])
    outlet=exit_section(c,section,1.)
    if outlet:
        out.update(status='conditional_exit_closed', **outlet)
        for label,scale in [('low',.98),('high',1.02)]:
            v=exit_section(c,section,scale)
            out[f'Rhub_p03_{label}']=v['R_hub'] if v else None
    return out


def work_threshold(c, n, criterion, order=96):
    """Change only mean specific work while keeping the original rings, speed and inlet."""
    args = ring(c, n, order)
    def residual(fraction):
        trial = dict(c, w=c['w'] * fraction)
        state, _ = nozzle(trial, n, args)
        if state is None:
            raise ValueError('Mass-flow branch lost in the work bracket')
        if criterion == 'hub_M_1.20':
            mach = math.sqrt(state['v2'][0]) / c['g'].sound(state['t'][0])
            return mach - 1.20
        if criterion == 'conditional_hub_R_zero':
            outlet = exit_section(trial, state, 1.)
            if outlet is None:
                raise ValueError('Exit equilibrium lost in the work bracket')
            return -outlet['R_hub']
        raise ValueError('Unknown work threshold')
    if not residual(.5) < 0 < residual(1.):
        raise ValueError('Threshold is not bracketed by 50–100% of the original work')
    fraction = bisect(residual, .5, 1., xtol=1.e-12)
    result = evaluate(dict(c, w=c['w'] * fraction), n, order)
    return dict(uid=c['uid'], exponent=n, criterion=criterion, baseline_work_kJ_kg=c['w']/1000,
                fraction=fraction, reduction_pct=100*(1-fraction), work_kJ_kg=c['w']*fraction/1000,
                lost_gg_hot_power_MW=c['m']*c['w']*(1-fraction)/1e6,
                lost_gg_shaft_power_MW=c['mechanical_efficiency']*c['m']*c['w']*(1-fraction)/1e6,
                M2_hub=result['M2_hub'], status=result['status'], R_hub=result.get('R_hub'),
                R_work_hub=result.get('R_work_hub'), p3_kPa=result.get('p3_kPa'),
                T3_K=result.get('T3_K'), mass_rel=result['mass_rel'], work_rel=result['work_rel'])


def results(order,step):
    if not 8 <= order <= 512 or not 1 <= step <= 100:
        raise ValueError('Use 8–512 Gauss points and 1–100 exponent intervals')
    return [evaluate(c,float(n),order) for c in cases() for n in np.linspace(-1.,0.,step+1)]


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--order',type=int,default=96)
    p.add_argument('--intervals',type=int,default=40)
    p.add_argument('--work-thresholds', action='store_true',
                   help='Find the work at hub Mach 1.20 for the free vortex and the baseline grid minimum')
    a=p.parse_args()
    if a.work_thresholds:
        rows = [work_threshold(c, n, criterion, a.order) for c in cases() for n in (-1., -.825)
                for criterion in ('hub_M_1.20', 'conditional_hub_R_zero')]
    else:
        rows = results(a.order,a.intervals)
    fields=list(dict.fromkeys(k for row in rows for k in row))
    writer=csv.DictWriter(sys.stdout,fieldnames=fields,lineterminator='\n')
    writer.writeheader()
    writer.writerows({k:round(float(v),10) if isinstance(v,(float,np.floating)) else v for k,v in row.items()} for row in rows)
