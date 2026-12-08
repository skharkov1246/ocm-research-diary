"""Rank the independent 014 cycles by their weakest hub reaction under two matched loss models."""
import argparse
import copy
import hashlib
import json
import math
from pathlib import Path

from scipy.optimize import brentq

import gg_match as match

MARKET = Path(__file__).parent
FORMS = ('raw', 'calibrated')
STATIONS = ('GG1', 'PT1', 'PT2')


def representatives():
    published = json.loads(match.SEEDS.read_bytes())['selected']
    cycles = json.loads((MARKET/'gg_redesign_cycles.json').read_bytes())['selected']
    pool = [(key, published[key]) for key in ('economy','unload14','min_pressure','max_gg_reaction')]
    seen, unique, duplicates = {}, [], {}
    for key, seed in pool + list(cycles.items()):
        physical = match.alt.ps.decode(seed['g'], 'KV-3')
        # For an otherwise identical cycle use one compressor casing only. Prefer the already published package representative.
        del physical['build']['kD_case']
        signature = json.dumps(physical, sort_keys=True, ensure_ascii=False)
        if signature in seen:
            duplicates[key] = seen[signature]
        else:
            seen[signature] = key
            unique.append((key, seed))
    return unique, duplicates


def new_speed(seed, value):
    ps = match.alt.ps
    original = ps.decode(seed['g'], 'KV-3')
    expected = copy.deepcopy(original)
    expected['turbine']['kUpt'] = value
    g = list(seed['g'])
    i = ps.GI['kUpt']
    g[i] = ps.encode(expected)[i]
    if ps.decode(g,'KV-3') != expected or not .85 <= value <= 1:
        raise ValueError('PT speed change altered another decoded field')
    sha = hashlib.sha256(json.dumps(g,separators=(',',':')).encode()).hexdigest()
    return dict(id='GG1-'+sha[:12], parent=seed['parent'], g=g, sha256=sha)


def thermal(stage):
    st = match.alt.model.track.ST()
    sigma = stage['sigma_MPa']
    shift, _ = st.creep_material(stage['mat'])
    def gap(temp):
        hours, _ = st.rupture_hours(sigma,temp,shift)
        return math.log(hours/50000)
    cap = brentq(gap, 450, 1100)
    return dict(station=('GG' if stage['turbine']=='ГГ' else 'PT')+str(stage['stage']), material=stage['mat'],
                metal_C=stage['T_metal_C'], stress_MPa=sigma, threshold_metal_C=cap,
                thermal_margin_K=cap-stage['T_metal_C'], model_extrapolated=bool(stage['extrapolated']))


def model_row(b, form):
    solution = match.solve(b, form, resize=True)
    r = match.result(b, solution, form, resize=True, detail=True)
    native, corrected = r['native_stages'], r['continuity_stages']
    stages = {}
    for name, old, s in zip(STATIONS,native,corrected,strict=True):
        cap = 2*s['Dm']*(1-math.sqrt(s['psi']/2))-s['H2']
        stages[name]=dict(native_R=old['reaction_hub'],continuity_R=s['reaction_hub'],M2_hub=s['M2_hub'],
                          H3_mm=1000*s['H3'],H3_to_R0_mm=1000*(cap-s['H3']))
    station, reading, r_min = min(((name,reading,s[reading]) for name,s in stages.items()
                                  for reading in ('native_R','continuity_R')), key=lambda x:x[2])
    worst_hot = min(r['process_thermal_stages'], key=lambda x:x['life_min_x2_h'])
    hot = thermal(worst_hot)
    base_steam = match.cooling.steam
    ref = next(x for x in json.loads(base_steam.FLEET.read_bytes())['records'] if x['variant']=='GS')
    props = base_steam.steam_properties(base_steam.PRESSURE_BAR,105,5)
    gs_fuel = ref['power_kW']/1000*ref['heat_rate_kJ_kWh']/1000
    gs_cap, _ = base_steam.capacity(ref['exh_flow_kg_s'],ref['exh_temp_C'],gs_fuel,props,15)
    def gas_at(demand):
        boiler = props[1]/1.e6/base_steam.BOILER_EFF
        turbine = ref['power_kW']/1000*360/r['eff_el']
        return (gs_fuel+max(0,demand-gs_cap)*boiler-turbine-max(0,demand-r['steam'])*boiler)*base_steam.PRICE*base_steam.HOURS
    if not math.isclose(r['saving'],gas_at(8),abs_tol=.001):
        raise ValueError('Economic boundary differs from the original match calculation')
    hard = r['hard_process']=='pass' and r['hard_count']==38
    gates = {q['code']:q for q in r['process_gate_rows']}
    return dict(id=r['id'],sha256=r['sha256'], model=form, terminal_MW=r['terminal_MW'], eff_el=r['eff_el'], steam=r['steam'],
                saving=r['saving'], saved_12_usd_y=gas_at(12), width=r['side_width_m'], height=r['height_m'],
                gg_rpm=r['gg_rpm'],pt_rpm=r['pt_rpm'],air=r['air'],exhaust_kg_s=r['exh'],exhaust_C=r['egt'],
                exhaust_target_kPa=r['PT_target_kPa'], exhaust_L1_kPa=r['PT_out_kPa'],
                worst_R=r_min,weakest_stage=station,weakest_reading=reading,stages=stages,
                process_life_h=r['process_life_h'],life_margin_h=r['process_life_h']-25000,
                continuity_life_h=r['life_h'],hottest_life_constraint=hot,
                life_ratio=r['process_life_h']/25000,hard_count=r['hard_count'],hard=r['hard_process'],
                L1_count=r['l1_rule_count'],native_L1=r['native_l1'],continuity_L1=r['continuity_l1'],
                passes=bool(hard and r['l1_rule_count']==19 and r['native_l1']==r['continuity_l1']=='pass'
                            and r['process_life_h']>=25000 and r['life_h']>=25000 and r['side_width_m']<=2.54
                            and r['height_m']<=3.2 and r['saving']>0),
                # Explicit source temperature thresholds in addition to the calculated stress-specific headroom.
                temperature_rules={k:{'val':v['val'],'lim':v['lim']} for k,v in gates.items()
                                   if k in ('T41_class','ngv_T2','pt_ngv_T2','recup_T') and 'val' in v and 'lim' in v})


def examine(label, seed):
    d=match.alt.ps.decode(seed['g'],'KV-3')
    rec=match.alt.model.pe.evaluate(seed['g'],'KV-3',detail=True,uid=seed['id'])
    out=dict(label=label,id=seed['id'],sha256=seed['sha256'],parent=seed['parent'],kUpt=d['turbine']['kUpt'],
             source_ngg=rec.get('nt'),source_npt=rec.get('npt'),source_hard=rec['reject'],models={})
    if (out['source_ngg'],out['source_npt'])!=(1,2) or not rec['feasible']:
        out.update(passes=False,min_R=None)
        return out
    bound=match.capture(seed)
    out['models']={form:model_row(bound,form) for form in FORMS}
    out['passes']=all(x['passes'] for x in out['models'].values())
    out['min_R']=min(x['worst_R'] for x in out['models'].values())
    return out


def compute():
    with match.alt.model.recup_lane._state():
        samples,duplicates=representatives()
        by_key=dict(samples)
        all_cases=[examine(key,seed) for key,seed in samples]
        # One independent PT setting intervention on each retained cycle. No other design gene changes.
        for key,seed in samples:
            old=match.alt.ps.decode(seed['g'],'KV-3')['turbine']['kUpt']
            value=round(min(old+.0168,1.),4)
            if value != old:
                trial=new_speed(seed,value)
                trial_key=f'{key}-u{value:.4f}'
                by_key[trial_key]=trial
                all_cases.append(examine(trial_key,trial))
        eligible=[c for c in all_cases if c['passes']]
        if not eligible:
            raise ValueError('No common solution to screen')
        best=max(eligible,key=lambda c:(c['min_R'],min(r['saving'] for r in c['models'].values())))
        # A local symmetric speed sensitivity around the successful machine, still inside the standard gene range.
        middle=best['kUpt']
        for delta in (-.005,.005):
            value=round(middle+delta,4)
            if not .85<=value<=1.:
                continue
            trial=new_speed(by_key[best['label']],value)
            if trial['sha256'] in {c['sha256'] for c in all_cases}:
                continue
            trial_key=f"{best['label']}-u{value:.4f}"
            by_key[trial_key]=trial
            all_cases.append(examine(trial_key,trial))
        best=max((c for c in all_cases if c['passes']),key=lambda c:(c['min_R'],min(r['saving'] for r in c['models'].values())))
        return dict(case_count=len(all_cases),unique_seed_count=len(samples),duplicate_casings=duplicates,
                    pass_count=sum(c['passes'] for c in all_cases),winner=dict(best,g=by_key[best['label']]['g']),cases=all_cases)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    data=compute()
    args.output.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
