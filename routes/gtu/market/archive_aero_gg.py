"""Gas-generator rotor upstream of the cooling discharge for the two a63a PT2 passes."""
import csv
import json
import math
import sys
from pathlib import Path

from archive_aero import DETAILS, capture, level1, ml, recup_lane, turbine
from blocks.chain import mix

UIDS = ('KV-3:014:00987079', 'KV-3:014:00909203')
TAIL_RESULTS = Path(__file__).with_name('archive_aero.csv')


def require_close(actual, expected, boundary):
    if not math.isclose(actual, expected, rel_tol=1.e-7, abs_tol=1.e-8):
        raise ValueError(f'{boundary}: {actual} differs from {expected}')


def check_rotor(row):
    record, concept, geom, chain, stages, sections = capture(row)
    gg_stages = stages.get('gg') or []
    if not (concept['rotors'] == 2 and concept['turbine']['type'] == 'О' and not concept['hx']['reheat']
            and record['nt'] == len(gg_stages) == 1 and record['npt'] == len(stages['pt']) == 2
            and chain['purge']['lost']):
        raise ValueError(f'{row["uid"]}: shaft layout, cooling or axial-stage count changed')
    end, = gg_stages
    params, = (a for a, captured in sections if len(captured) == 1 and captured[0] is end)
    gg, pt = chain['sections']
    if end['section'] != gg['name'] or not end['cooled'] or not end['ngv_cooled']:
        raise ValueError('Expected the cooled gas-generator stage')
    air_fraction, air_t = params['mix'][0]
    if not (params['nst'] == end['stage'] == 1 and len(params['mix']) == 1 and air_fraction > 0.):
        raise ValueError('Expected one coolant stream downstream of the gas-generator rotor')
    require_close(params['n'], geom['n'], 'gas-generator speed')
    require_close(end['mu'], 1.0, 'mass at the first nozzle')
    require_close(params['p0in'], gg['p_in'], 'gas-generator inlet pressure')
    require_close(params['T0in'], gg['T_in'], 'gas-generator inlet temperature')
    require_close(params['w_tot'], gg['w'], 'work per kg of pre-discharge gas')
    gas = turbine.T.FS()._E()
    m, b = params['m'], params['b']
    air = m * air_fraction
    require_close(air_fraction, chain['xr'] / gg['m'], 'rotor coolant on GG gas mass basis')
    # The cycle has already included nozzle cooling in the GG inlet. Only rotor coolant returns here.
    m_mixed, t_mixed, b_mixed = mix(gas, [(m, gg['T_out'], b), (air, air_t, 0.)])
    pt_params, = (a for a, captured in sections if captured[0] is stages['pt'][0])
    require_close(m_mixed, pt_params['m'], 'mass after mixing against PT inlet')
    require_close(t_mixed, pt['T_in'], 'enthalpy after mixing against PT inlet')
    require_close(b_mixed, pt['b'], 'composition after mixing against PT inlet')
    design = concept['turbine']
    result = ml.ax_turbine(params['T0in'], params['p0in'], b, m, params['U'], params['n'], params['w_tot'],
                           1, params['phi'], design['zn'], design['zt'])
    stage, = result['stages']
    require_close(stage['T03'], gg['T_out'], 'total temperature before cooling discharge')
    require_close(stage['M2'], end['M2'], 'midspan nozzle exit Mach')
    require_close(stage['T_rel_in'], end['T_rel_in'], 'relative total rotor inlet temperature')
    cx = params['U'] * params['phi']
    t3 = gas.T_h(gas.h(stage['T03'], b) - cx**2 / 2.0, b)
    rg = gas.Rg(b)
    static_ratio = math.exp((gas.s0(t3, b) - gas.s0(stage['T03'], b)) / rg)
    p03_ml = params['p0in'] / result['ER']
    p03_blocks = params['p0in'] * math.exp((gas.s0(stage['T03'], b) - gas.s0(params['T0in'], b))
                                          / (rg * params['eta_p']))
    require_close(p03_blocks, gg['p_out'], 'GG exit total pressure on the unmodified cycle')
    hot_flux_ml = p03_ml * static_ratio / (rg * t3) * cx * math.pi * stage['Dm']
    hot_flux_blocks = p03_blocks * static_ratio / (rg * t3) * cx * math.pi * stage['Dm']
    require_close(stage['H3'] * hot_flux_ml, m, 'isolated rotor exit mass')
    # axial_stages sizes H3 with mass after return, but with the gas density before return.
    require_close(end['h3'] * hot_flux_blocks, m_mixed, 'published blocks height mass basis')
    h_blocks_hot = m / hot_flux_blocks
    rules = level1.ml_rules({'turb': 'О'}, {'ccs': [], 'tm': result, 'pm': None})
    if len(rules) != 6:
        raise ValueError('The native gas-generator rule set has changed')
    failed = [rule['code'] for rule in rules if not rule['ok']]
    return dict(uid=row['uid'], gg_stages=len(gg_stages), gg_stage=end['stage'],
                gg_rpm=round(params['n'], 3), pt_rpm=round(pt_params['n'], 3), U_m_s=params['U'], phi=params['phi'],
                inlet_T0_K=round(end['T01'], 3), inlet_p0_kPa=round(end['p01']/1000, 3),
                work_kJ_kg=round(gg['w']/1000, 3), mass_rotor_in_kg_s=round(m, 6),
                coolant_kg_s=round(air, 6), coolant_pct_rotor_in=round(100*air_fraction, 5),
                coolant_K=round(air_t, 3), mass_mixed_kg_s=round(m_mixed, 6), b_rotor=round(b, 7), b_mixed=round(b_mixed, 7),
                T03_pre_K=round(stage['T03'], 3), T0_mixed_K=round(t_mixed, 3),
                p03_pre_ml_kPa=round(p03_ml/1000, 3), p03_pre_cycle_kPa=round(gg['p_out']/1000, 3),
                p03_pre_delta_pct=round(100*(p03_ml/gg['p_out']-1), 5), p0_pt_in_cycle_kPa=round(pt['p_in']/1000, 3),
                H3_pre_ml_mm=round(stage['H3']*1000, 4), H3_pre_blocks_same_mass_mm=round(h_blocks_hot*1000, 4),
                H3_blocks_with_air_mm=round(end['h3']*1000, 4), M2=round(stage['M2'], 5),
                Mw3=round(stage['Mw3'], 5), reaction=round(stage['reaction'], 5), M2_hub=round(stage['M2_hub'], 5),
                reaction_hub=round(stage['reaction_hub'], 5), Mw3_tip=round(stage['Mw3_tip'], 5),
                rules_count=len(rules), pre_discharge_pass=int(not failed), failed_rules='|'.join(failed))


def results():
    archive = json.loads(DETAILS.read_bytes())['rows']
    with TAIL_RESULTS.open(encoding='utf-8') as file:
        tail = {r['uid']: r for r in csv.DictReader(file)}
    with recup_lane._state():
        rows = []
        for uid in UIDS:
            if tail[uid]['role'] != 'pt' or tail[uid]['stage'] != '2' or tail[uid]['six_pass'] != '1':
                raise ValueError(f'{uid}: previous PT2 qualification changed')
            raw, = (r for r in archive if r['uid'] == uid)
            rows.append(check_rotor(raw))
    return rows


if __name__ == '__main__':
    rows = results()
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
