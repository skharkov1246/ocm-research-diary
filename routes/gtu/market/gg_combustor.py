"""Reproduce the LPP 92034 control and evaluate its reactor network at one matched load."""
import json
import math
import sys
from pathlib import Path
from unittest.mock import patch

import cantera as ct
import numpy as np

import gg_match as match

HERE = Path(__file__).resolve().parent
COMB = HERE.parent / 'combustor'
sys.path.insert(0, str(COMB))
import comb_crn as crn
import comb_v2 as v2


def candidate_boundary(control, seed):
    with match.alt.model.recup_lane._state():
        bound = match.capture(seed)
        r = match.solve(bound, 'calibrated', resize=True)
    ch = r['ch']
    if (bound['C']['combustor']['scheme'], bound['C']['combustor']['chamber']) != ('LPP', 'кольцевая'):
        raise ValueError('Different combustor family')
    [compressor] = [row for row in r['ccs'] if row]
    p, temp, fuel_t = ch['p3'], ch['T3'], ch['T_fuel']
    if fuel_t != 288.15 or bound['C']['fuel']['prep'] != 'нет':
        raise ValueError('The L0 methane network assumes 288.15 K fuel')
    air, fuel = r['air'] * ch['mc'], r['air'] * ch['fuel']
    gas = ct.Solution('gri30.yaml')
    gas.TPX = temp, p, crn.AIR
    stoich = control['far_st_CH4']
    phi = fuel / air / stoich
    load = dict(load=1., p3_Pa=p, T3_K=temp, W_air=air, W_fuel=fuel, phi_ov=phi,
                rho3=gas.density, mu3=gas.viscosity, T4_K=ch['T4'])
    crn._mixed(phi, 'CH4:1', p, temp, fuel_t, gas)
    gas.equilibrate('HP')
    load['T4_adiab_K'] = gas.T
    gas.TP = ch['T4'], p
    gas.equilibrate('TP')
    load['rho4'] = gas.density

    # Same methane HP table grid and interpolation convention as comb_crn.compute_boundary.
    grid = np.array(control['eq_table']['rows'])[:, 0]
    table = []
    for value in grid:
        crn._mixed(value, 'CH4:1', p, temp, fuel_t, gas)
        gas.equilibrate('HP')
        table.append((gas.T, gas.density))
    values = np.asarray(table)

    def products(value):
        if not grid[0] <= value <= grid[-1]:
            raise ValueError('Outside the methane equilibrium table')
        return tuple(float(np.interp(value, grid, column)) for column in values.T)

    bc = dict(loads=[load], D2_m=compressor['D2'], far_st_CH4=stoich,
              LHV_J_kg=control['LHV_J_kg'], eq_T=products)
    return bc, dict(T41_K=ch['T41'], fuel_T_K=fuel_t, air_inlet_kg_s=r['air'],
                    cycle_dp_fraction=1-ch['PRb'], D2_m=compressor['D2'],
                    engine_sizing={k:bound['geom'][k] for k in ('D_comb','L_comb','n_inj')})


def solve_gas(concept, geometry, bc):
    load, engine = bc['loads'][0], crn.kin()
    air, fuel = load['W_air'], load['W_fuel']
    inlet = engine.fresh(air, fuel, load['T3_K'], 288.15, load['p3_Pa'])
    with patch.object(engine, 'emissions', wraps=engine.emissions) as emissions:
        gas = crn.gas_network(concept, geometry, bc, 0)
    outlet = emissions.call_args.args[0]
    delta_mass = outlet.m - inlet.m
    # Compare total enthalpy fluxes using identical Cantera chemical reference enthalpies.
    energy_error = outlet.m * outlet.h - inlet.m * inlet.h
    result = {k:float(gas[k]) for k in ('NOx','CO','eta_c','O2_dry','T_exit','T_hot','phi_main',
                                         'S_eff','margin_lbo','lit_frac')}
    result.update(T_exit_minus_cycle_K=gas['T_exit']-load['T4_K'],
                  mass_error_kg_s=delta_mass, mass_error_pct_charge=100*delta_mass/inlet.m,
                  enthalpy_error_W=energy_error, enthalpy_error_pct_fuel_LHV=100*energy_error/(fuel*bc['LHV_J_kg']['CH4']))
    return result


def screen_alternatives(candidate, cycle):
    """Check packaging for three existing ring designs on identical full-load conditions."""
    archive = json.loads((COMB/'l0_aws_v2/comb_l0v2_KV-3_n524288_results.json').read_text())
    reference = v2.boundary(write=False)
    best = archive['feed_to_engine_funnel']['best']
    same_passive = best['LPP|струи|кольцевая']
    low_nox = best['LPP|гидравлика+струи|кольцевая']
    nearest = next(row for row in archive['nearest_to_new_target']
                   if row['scheme'] == 'LPP' and row['chamber'] == 'кольцевая')
    rows = [('same passive scheme',same_passive),('hydraulic and jets',low_nox),
            ('best combined load objective among saved ring LPP',dict(nearest['feed'],idx=nearest['idx']))]
    out = []
    for reason,row in rows:
        c = v2.concept(row['idx'], archive['completeness']['ref']['n'], seed=archive['completeness']['ref']['seed'])
        old = v2.derive(c, reference)
        if c['scheme'] != 'LPP' or c['chamber'] != 'кольцевая' or row['fuel_valves'] != 1:
            raise ValueError('Different alternative architecture')
        def envelope(bc):
            # For these LPP splits, circuit air and rated fuel fractions depend only on
            # the design, not on pressure or flow. No archived jet sizes are reused here.
            zones = v2.zone_masses_v2(c, bc, old['circuits'])
            vol = sum(z['m'] * z['tau']/z['rho'] for z in zones)
            dims = crn.CS.geometry(c,bc,vol)
            l = bc['loads'][0]
            area = c['a_pz']*l['W_air']/(crn.CS.CD_AIR*math.sqrt(2*l['rho3']*c['dp_inj']*l['p3_Pa']))
            diam = math.sqrt(4*area/(math.pi*c['n_el']))
            length = dims['L_mod'] + (c['l_mix']+c['l_ej'])*diam
            return dict(D_m=dims['D_env'],L_m=length,d_air_mm=diam*1000)
        baseline = envelope(reference)
        if not (math.isclose(baseline['D_m'],row['D_comb'],rel_tol=1e-5)
                and math.isclose(baseline['L_m'],row['L_comb'],rel_tol=1e-5)):
            raise ValueError('Control envelope differs from v2 archive')
        dims = envelope(candidate)
        fit = dims['D_m'] <= cycle['engine_sizing']['D_comb'] and dims['L_m'] <= cycle['engine_sizing']['L_comb']
        out.append(dict(idx=row['idx'], comparison=reason, passive=c['passive'],injector=c['injector'],
                        elements=c['n_el'],feed_valves=row['fuel_valves'],archive_NOx_100=row['NOx_100'],
                        archive_CO_30=row['CO_30'], archive_burnt_30=row['burnt'][3],
                        archive_size=baseline, size_at_candidate_100=dims,current_package_fits=bool(fit)))
    return out


def main():
    src = json.loads((COMB/'l0_aws/comb_l0_KV-3_n262144_results.json').read_text())
    reference = src['feed_to_engine_funnel']['best']['LPP|кольцевая']
    archive = src['completeness']['ref']
    if crn.CS.code_hash() != archive['code_hash'] or reference['idx'] != 92034:
        raise ValueError('Unexpected archived chemistry or design')
    control = crn.boundary(write=False)
    if control['key'] != archive['bc_key']:
        raise ValueError('Unexpected archived boundary')
    c = crn.CS.concept(reference['idx'], archive['n'], seed=archive['seed'])
    old_geo = crn.CS.derive(c, control)
    old = solve_gas(c, old_geo, control)
    for k in ('NOx','CO'):
        if not math.isclose(old[k],reference[k+'_100'],rel_tol=1e-4):
            raise ValueError('Historical control mismatch: '+k)

    seed = json.loads((HERE/'gg_match_margin.json').read_text())['winner']
    bc, cycle = candidate_boundary(control, seed)
    load = bc['loads'][0]
    geo = crn.CS.derive(c, bc)
    gates = crn.CS.check(c, geo, bc)
    # Retain an out-of-domain answer strictly as a diagnostic of the failed selection.
    gas = solve_gas(c, geo, bc)
    dp = crn.pressure_loss(c, geo, bc, gas)
    # Can the reference air area carry the desired primary-zone air through the available drop?
    area = old_geo['A_air_m2']
    air_dp = (c['a_pz']*load['W_air']/(crn.CS.CD_AIR*area))**2/(2*load['rho3'])
    budget = cycle['cycle_dp_fraction']*load['p3_Pa']
    # Uncertainty of the three residence times and unmixedness: one-at-a-time, illustrative.
    sensitivity = []
    for group in ('residence_times','S_unmix'):
        for factor in (.9,1.1):
            concept, local_geo = c.copy(),geo.copy()
            if group == 'residence_times':
                for key in ('tau_pz_ms','tau_bo_ms','tau_dil_ms'):
                    concept[key] *= factor
            else:
                local_geo['S_unmix'] *= factor
            comparison = solve_gas(concept, local_geo, bc)
            sensitivity.append(dict(parameter=group,factor=factor,NOx=comparison['NOx'],CO=comparison['CO']))
    fields = ('d_air_mm','d_jet_mm','S_unmix','A_air_m2','a_cool','a_dil','V_L','D_env','L_mod','p_fuel_ratio')
    conditions = ('load','p3_Pa','T3_K','T4_K','T4_adiab_K','W_air','W_fuel','rho3','phi_ov')
    def select(data, keys):
        return {key:data[key] for key in keys}
    return dict(candidate=seed['id'], candidate_sha256=seed['sha256'], load_pct=100,
                mechanism='gri30.yaml', cantera_version=ct.__version__, concept_index=reference['idx'],
                code_hash=archive['code_hash'], control_boundary_hash=archive['bc_key'],
                network_inputs=select(c,('injector','n_el','a_pz','tau_pz_ms','tau_bo_ms','tau_dil_ms','dp_inj','passive')),
                units={'NOx':'ppmvd at 15% O2, NO + NO2','CO':'ppmvd at 15% O2','O2_dry':'percent'},
                archived_alternatives=screen_alternatives(bc,cycle),
                control=dict(published=select(reference,('NOx_100','CO_100','dp_comb')),
                             state=select(control['loads'][0],conditions),geometry=select(old_geo,fields),gas=old),
                candidate_100=dict(cycle=cycle,state=select(load,conditions),
                                   geometry=select(geo,fields),gas=gas,
                                   resized_dp_fraction=dp['dp_total'],resized_screening_flags=gates,
                                   diagnostic_outside_screen=bool(gates),
                                   min_air_elements_at_max_diameter=math.ceil(geo['A_air_m2']/(math.pi*(.001*crn.CS.INJ[c['injector']]['d_air'][1])**2/4)),
                                   original_air_area_dp_required_Pa=air_dp,cycle_dp_available_Pa=budget,
                                   original_injector_dp_over_total_budget=air_dp/budget,
                                   sensitivity=sensitivity))


if __name__ == '__main__':
    print(json.dumps(main(), ensure_ascii=False, indent=2, allow_nan=False))
