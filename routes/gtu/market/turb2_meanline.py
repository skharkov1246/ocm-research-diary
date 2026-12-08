"""Reproduce one generator turbine stage on the a63a post-mixing conditions."""
import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path
from unittest.mock import patch

GTU = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(GTU / 'process'), str(GTU / 'funnel')]
import funnel_l1 as level1
import meanline_l1 as ml
import process_eval as pe
import recup_lane
from blocks import _track as track

UID = 'KV-3:001:00937349'
ARCHIVE = GTU / 'process' / 'recup_dropin_KV-3_a63a.json'


def stage_inputs(uid=UID):
    row, = (r for r in json.loads(ARCHIVE.read_bytes())['rows'] if r['uid'] == uid)
    fs = track.FS()
    with recup_lane._state(), patch.object(fs, 'axial_stages', wraps=fs.axial_stages) as calls:
        record = pe.evaluate(row['g'], recup_lane.KV, detail=True, uid=uid)
    if not (record['feasible'] and record['eff_el'] == row['eff_el'] and record['mass_t'] == row['mass_t']
            and record['life_hot_min_x2_h'] == row['life_x2_h']):
        raise ValueError('The selected archive record no longer reproduces')
    blocks = record['blocks']
    stage, = (s for s in blocks['life_hot']['stages'] if s['turbine'] == 'ГГ' and s['stage'] == 2)
    matches = []
    for params, kw in calls.call_args_list:
        if len(params) != 9 or not kw.get('mix') or not kw.get('n') or params[4] != 2:
            continue
        stages = fs.axial_stages(*params, **kw)
        last = stages[-1]
        if (round(last['AN2']) == stage['AN2'] and round(last['T_rel_in'] - 273.15, 1) == stage['T_metal_C']
                and (params, kw) not in matches):
            matches.append((params, kw))
    (params, kw), = matches
    tin, _, b, section_work, _, u, phi, eta_poly, section_pout = params
    first, second = fs.axial_stages(*params, **kw)
    if not (first['stage'] == 1 and second['stage'] == 2 and second['mu'] > 1 and not stage['cooled']
            and (len(kw['mix']) == 1 or kw['mix'][1][0] == 0)):
        raise ValueError('This diagnostic assumes air addition at the first-stage outlet only')
    # axial_stages mixes air (b=0) at constant pressure after the first rotor.
    mix_fraction, mix_temperature = kw['mix'][0]
    assert math.isclose(1 + mix_fraction, second['mu'])
    eb = track.FS()._E()
    h_hot = eb.h(tin, b) - first['psi'] * u**2
    b2 = b / second['mu']
    mixing_temperature = eb.T_h((h_hot + mix_fraction * eb.h(mix_temperature, 0.0)) / second['mu'], b2)
    assert math.isclose(mixing_temperature, second['T01'], abs_tol=1.e-6)
    design = blocks['concept']['turbine']
    return dict(uid=uid, archive_sha256=hashlib.sha256(ARCHIVE.read_bytes()).hexdigest(),
                stage=2, rotors=blocks['concept']['rotors'], nst=design['nt'], cooled=stage['cooled'],
                mass_before_stage1_kg_s=kw['m'], added_after_stage1_kg_s=mix_fraction * kw['m'],
                mix_air_K=mix_temperature, mu=second['mu'], b_before=b, b_after=b2,
                m=kw['m'] * second['mu'], U=u, n=kw['n'], phi=phi, T01=second['T01'], p01=second['p01'],
                w=second['psi'] * u**2, zn=design['zn'], zt=design['zt'], eta_p_blocks=eta_poly,
                section_pout=section_pout, section_tout=eb.T_h(eb.h(tin, b) - section_work, b),
                H3_blocks=second['h3'], AN2_blocks=second['AN2'],
                Trel2_blocks=second['T_rel_in'], M2_blocks=second['M2'], n_package=blocks['package']['n_pkg'])


def evaluate(uid=UID):
    x = stage_inputs(uid)
    result = ml.ax_turbine(x['T01'], x['p01'], x['b_after'], x['m'], x['U'], x['n'], x['w'], 1,
                           x['phi'], x['zn'], x['zt'])
    s, = result['stages']
    e, b = track.FS()._E(), x['b_after']
    rg = e.Rg(b)
    cx = x['phi'] * x['U']
    t03 = e.T_h(e.h(x['T01'], b) - x['w'], b)
    t3 = e.T_h(e.h(t03, b) - cx**2 / 2, b)
    p03_blocks = x['p01'] * math.exp((e.s0(t03, b) - e.s0(x['T01'], b)) / (x['eta_p_blocks'] * rg))
    p03_ml = x['p01'] / result['ER']
    recovery = math.exp((e.s0(t3, b) - e.s0(t03, b)) / rg)
    p3_blocks, p3_ml = p03_blocks * recovery, p03_ml * recovery
    # Station 2 is the nozzle outlet. Match the absolute quantities used in ax_turbine.
    ctheta2 = s['psi'] * x['U']
    c2 = math.hypot(cx, ctheta2)
    t2 = e.T_h(e.h(x['T01'], b) - 0.5 * c2**2, b)
    p2 = x['p01'] * math.exp((e.s0(t2, b) - e.s0(x['T01'], b)) / rg)
    assert math.isclose(x['m'], p2 / (rg*t2) * math.pi * s['Dm'] * s['H2'] * cx)
    for p, h in ((p3_blocks, x['H3_blocks']), (p3_ml, s['H3'])):
        if not math.isclose(p / (rg*t3) * math.pi * s['Dm'] * h * cx, x['m'], rel_tol=1.e-7):
            raise ValueError('Static rotor-exit continuity residual exceeds tolerance')
    assert math.isclose(s['T03'], t03) and math.isclose(s['T_rel_in'], x['Trel2_blocks'], abs_tol=.2)
    # ml_rules uses the stage label in its reports. In the actual engine this is stage 2.
    physical_stage = dict(s, stage=x['stage'])
    rules = level1.ml_rules({'turb': 'О'}, {'ccs': [], 'tm': {'stages': [physical_stage]}, 'pm': None})
    return dict(inputs=x, model=result['model'], Dm=s['Dm'], cx=cx, ctheta2=ctheta2, ctheta3=0.0,
                T2=t2, p2=p2, T03=t03, T3=t3, level1_rules=rules,
                p03_blocks=p03_blocks, p3_blocks=p3_blocks, p03_ml=p03_ml, p3_ml=p3_ml,
                p03_model_delta_pct=100*(p03_ml/p03_blocks-1), H3_model_delta_pct=100*(s['H3']/x['H3_blocks']-1),
                p03_section_delta_pct=100*(p03_ml/x['section_pout']-1), eta_p_raw=result['eta_p_model'],
                eta_p_reported=result['eta_p'], stage_result=physical_stage)


def shortlist():
    from fit_screen import screen

    rows = []
    for candidate in screen():
        if not candidate['fuel_WH_heat90_pass']:
            continue
        result = evaluate(candidate['uid'])
        inputs, stage = result['inputs'], result['stage_result']
        rules = {rule['code']: rule for rule in result['level1_rules']}
        mach, reaction = rules['tM2h_2'], rules['tRh_2']
        rows.append(dict(uid=inputs['uid'], stage_mass_kg_s=round(inputs['m'], 5),
                         inlet_T0_K=round(inputs['T01'], 3), inlet_p0_kPa=round(inputs['p01']/1000, 3),
                         n_rpm=inputs['n'], M2_mean=round(stage['M2'], 5), M2_hub=round(stage['M2_hub'], 5),
                         M2_hub_max=mach['lim'], reaction_mean=round(stage['reaction'], 5),
                         reaction_hub=round(stage['reaction_hub'], 5), reaction_hub_min=reaction['lim'],
                         both_hub_rules_pass=int(mach['ok'] and reaction['ok']),
                         failed_level1_rules='|'.join(code for code, rule in rules.items() if not rule['ok']),
                         H3_mm=round(1000*stage['H3'], 3), H3_blocks_mm=round(1000*inputs['H3_blocks'], 3),
                         p03_kPa=round(result['p03_ml']/1000, 3), p03_blocks_kPa=round(result['p03_blocks']/1000, 3)))
    if not rows:
        raise ValueError('The commercial shortlist is empty')
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--uid', default=UID, help='Full a63a UID for a single-stage JSON report')
    group.add_argument('--shortlist', action='store_true', help='Write a CSV for the commercial shortlist')
    options = parser.parse_args()
    if options.shortlist:
        rows = shortlist()
        writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    else:
        print(json.dumps(evaluate(options.uid), indent=2, ensure_ascii=False, allow_nan=False))
