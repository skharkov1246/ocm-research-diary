"""Check the last axial turbine stage of each a63a generator configuration."""
import argparse
import csv
import inspect
import json
import math
import sys
from unittest.mock import patch

from fit_screen import DETAILS, GTU, screen

sys.path[:0] = [str(GTU / 'process'), str(GTU / 'funnel')]
import funnel_l1 as level1
import meanline_l1 as ml
import process_eval as pe
import recup_lane
from blocks import turbine


class Inapplicable(ValueError):
    """The isolated axial stage would represent a different flow or operating point."""


def capture(row):
    """Observe the physical sections of the accepted cycle, outside its rpm searches."""
    fs = turbine.T.FS()
    run_axial, run_chain = fs.axial_stages, turbine.chain_stages
    sections, chains = [], []

    def observe_axial(*args, **kwargs):
        params = inspect.signature(run_axial).bind(*args, **kwargs).arguments
        stages = run_axial(*args, **kwargs)
        sections.append((params, stages))
        return stages

    def observe_chain(concept, fc, perf, geom, chain, flow):
        with patch.object(fs, 'axial_stages', observe_axial):
            stages = run_chain(concept, fc, perf, geom, chain, flow)
        chains.append((concept, geom, chain, stages))
        return stages

    with patch.object(turbine, 'chain_stages', observe_chain):
        record = pe.evaluate(row['g'], recup_lane.KV, detail=True, uid=row['uid'])
    if not (row['reproduced'] and row['feasible'] and record['feasible'] and record['label'] == row['label']):
        raise Inapplicable('published_configuration_not_reproduced')
    if len(chains) != 1:
        raise Inapplicable('physical_cycle_not_identified')
    concept, geom, chain, stages = chains[0]
    return record, concept, geom, chain, stages, sections


def select_stage(concept, geom, chain, stages, sections, requested_role=None, stage_number=None):
    rotors = concept['rotors']
    if rotors not in (1, 2):
        raise Inapplicable('unsupported_shaft_layout')
    tail = 'gg' if rotors == 1 else 'pt'
    role = requested_role or tail
    sequence = stages.get(role)
    if not sequence:
        raise Inapplicable('requested_turbine_not_axial')
    if stage_number is None:
        target = sequence[-1]
        if role == tail and target['section'] != chain['sections'][-1]['name']:
            raise Inapplicable('physical_turbine_exit_not_identified')
    else:
        candidates = [s for s in sequence if s['stage'] == stage_number]
        if len(candidates) != 1:
            raise Inapplicable('requested_stage_not_identified')
        target = candidates[0]
    # chain_stages annotates the actual objects returned by axial_stages with
    # their physical section and stage number. Distinct hot sections can repeat local indices.
    matches = [(a, i) for a, local in sections for i, stage in enumerate(local, 1) if stage is target]
    if len(matches) != 1 or matches[0][1] != target['stage_in_section'] or not target.get('h3') or target['T_rel_in'] is None:
        raise Inapplicable('exit_station_not_identified')
    params, _ = matches[0]
    rpm = geom['n'] if role == 'gg' else 60 * geom['pt']['U'] / (math.pi * geom['pt']['D'])
    if not math.isclose(params['n'], rpm):
        raise Inapplicable('shaft_speed_mismatch')
    return role, params, target


def evaluate_row(row, fit, requested_role=None, stage_number=None):
    out = dict(uid=row['uid'], archive_eta_pct=row['eff_el'], screening_heat90=fit['fuel_WH_heat90_pass'],
               screening_side_WH=fit['side_WH_pass'], screening_heat_fraction=fit['exhaust_heat_above_120C_vs_GS'],
               status='not_evaluated', reason='')
    try:
        record, concept, geom, chain, stages, sections = capture(row)
        out.update(rotors=concept['rotors'], drive=concept['shaft']['drive'], reheat=int(bool(concept['hx']['reheat'])),
                   n_GG=record['nt'], n_PT=record['npt'], eff_replay_delta_pp=round(record['eff_el']-row['eff_el'],6),
                   mass_replay_delta_t=round(record['mass_t']-row['mass_t'],6),
                   life_replay_delta_h=round(record['life_hot_min_x2_h']-row['life_x2_h'],3))
        if any(out[key] != 0 for key in ('eff_replay_delta_pp', 'mass_replay_delta_t', 'life_replay_delta_h')):
            raise Inapplicable('published_cycle_outputs_not_reproduced')
        role, a, end = select_stage(concept, geom, chain, stages, sections, requested_role, stage_number)
        stage = end['stage']
        index = end['stage_in_section'] - 1
        mix = a.get('mix') or []
        x_after = mix[index][0] if index < len(mix) else 0.
        mass = a['m'] * end['mu']
        composition = a['b'] / end['mu']
        work = end['psi'] * a['U']**2
        out.update(role=role, stage=stage, section=end['section'], stage_in_section=index+1,
                   gg_rpm=round(geom['n'], 3),
                   rpm=round(a['n'],3), U_m_s=round(a['U'],3), phi=a['phi'],
                   mass_in_kg_s=round(mass,5), air_after_kg_s=round(a['m']*x_after,5),
                   T01_K=round(end['T01'],3), p01_kPa=round(end['p01']/1000,3), b_in=round(composition,7),
                   work_kJ_kg=round(work/1000,4), H3_blocks_mm=round(end['h3']*1000,3))
        if x_after != 0:
            raise Inapplicable('cooling_or_purge_added_at_last_rotor_exit')
        if not math.isclose(work, a['w_tot']/a['nst']/end['mu']):
            raise Inapplicable('specific_work_basis_mismatch')
        blades = concept['turbine']
        result = ml.ax_turbine(end['T01'], end['p01'], composition, mass, a['U'], a['n'], work, 1,
                               a['phi'], blades['zn'], blades['zt'])
        s, = result['stages']
        s = dict(s, stage=stage)
        e = turbine.T.FS()._E()
        cx = a['U']*a['phi']
        T3 = e.T_h(e.h(s['T03'],composition) - .5*cx**2, composition)
        p03 = end['p01']/result['ER']
        rg = e.Rg(composition)
        static_ratio = math.exp((e.s0(T3, composition) - e.s0(s['T03'], composition)) / rg)
        p3 = p03 * static_ratio
        p03_blocks = end['p01'] * math.exp((e.s0(s['T03'], composition) - e.s0(end['T01'], composition))
                                           / (rg * a['eta_p']))
        m_blocks = math.pi * s['Dm'] * end['h3'] * cx * p03_blocks * static_ratio / (rg*T3)
        if not math.isclose(m_blocks, mass, rel_tol=1.e-7):
            raise Inapplicable('cycle_stage_mass_flux_mismatch')
        if not math.isclose(math.pi*s['Dm']*s['H3']*cx*p3/(rg*T3), mass, rel_tol=1.e-7):
            raise Inapplicable('last_rotor_mass_flux_mismatch')
        if not math.isclose(s['T_rel_in'],end['T_rel_in'],abs_tol=.2):
            raise Inapplicable('rotor_inlet_temperature_mismatch')
        common = level1.ml_rules({'turb':'О'}, {'ccs':[], 'tm':{'stages':[s]}, 'pm':None})
        native = common if role == 'gg' else level1.ml_rules(
            {'turb':'О'}, {'ccs':[], 'tm':{'stages':[]}, 'pm':{'stages':[s]}})
        if len(common) != 6 or len(native) != (6 if role == 'gg' else 4):
            raise Inapplicable('unexpected_native_rules')
        out.update(status='evaluated', M2=round(s['M2'],5), Mw3=round(s['Mw3'],5),
                   reaction=round(s['reaction'],5), M2_hub=round(s['M2_hub'],5),
                   reaction_hub=round(s['reaction_hub'],5), Mw3_tip=round(s['Mw3_tip'],5),
                   H3_mm=round(s['H3']*1000,3), T03_K=round(s['T03'],3), Trel2_K=round(s['T_rel_in'],3),
                   p03_kPa=round(p03/1000,3), p03_blocks_kPa=round(p03_blocks/1000,3),
                   native_rule_count=len(native), native_pass=int(all(r['ok'] for r in native)),
                   native_failed='|'.join(r['code'] for r in native if not r['ok']),
                   six_pass=int(all(r['ok'] for r in common)),
                   six_failed='|'.join(r['code'] for r in common if not r['ok']))
    except Inapplicable as error:
        out['reason'] = str(error)
    except (ArithmeticError, ValueError) as error:
        out['reason'] = f'cycle_or_meanline_error: {error}'
    return out


def archive():
    details = json.loads(DETAILS.read_bytes())['rows']
    fit = {r['uid']:r for r in screen()}
    if len(details) != len(fit) or {r['uid'] for r in details} != fit.keys():
        raise ValueError('Different candidates in the archive and commercial screening')
    with recup_lane._state():
        return [evaluate_row(row,fit[row['uid']]) for row in details]


def power_stages(rows):
    details = {r['uid']: r for r in json.loads(DETAILS.read_bytes())['rows']}
    fit = {r['uid']: r for r in screen()}
    expanded = []
    with recup_lane._state():
        for row in rows:
            if row.get('role') != 'pt' or row.get('six_pass') != 1:
                continue
            for number in range(1, row['n_PT'] + 1):
                expanded.append(evaluate_row(details[row['uid']], fit[row['uid']], 'pt', number))
    return expanded


def write_csv(rows, stream):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    writer = csv.DictWriter(stream, fieldnames=fields, lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--power-stages', action='store_true',
                        help='Report all power-turbine stages of the candidates passing the final-stage six checks')
    options = parser.parse_args()
    rows = archive()
    write_csv(power_stages(rows) if options.power_stages else rows, sys.stdout)
