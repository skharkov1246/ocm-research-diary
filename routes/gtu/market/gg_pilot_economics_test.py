"""Incremental pilot DCF on one fixed GG1 annulus with two loss models (gg_fixed_geometry.json), equal delivery."""
import argparse
import csv
import json
from pathlib import Path

import pytest
from gg_pilot_economics import MODELS, SOURCE, fuel_rates, scenario, source_models, table


def calc(model='calibrated', hours=6000, price=6., share=.2, years=5, discount=10., om=0., quote=0., outage=0.):
    return scenario(model, fuel_rates()[model], hours, price, share, years, discount, om, quote, outage)


@pytest.mark.parametrize('model', ['calibrated', 'raw'])
def test_two_fuel_endpoints_reproduce_source(model):
    saved = json.loads(SOURCE.read_bytes())['local_section_match'][MODELS[model]]
    for share, field in ((0, 'station_fuel_saving_8_USD_y'), (1, 'station_fuel_saving_12_USD_y')):
        assert calc(model, share=share)['signed_fuel_saving_USD_y'] == pytest.approx(saved[field], abs=.005)


@pytest.mark.parametrize('model', ['calibrated', 'raw'])
def test_fuel_basis_matches_turbine_and_boiler_balance(model):
    details = source_models()[model]
    with SOURCE.with_name('archive_steam.csv').open() as stream:
        gs = next(r for r in csv.DictReader(stream) if r['pinch_K'] == '15' and r['demand_t_h'] == '8')
    per_tonne = float(gs['steam_enthalpy_rise_kJ_kg'])/1000/.90
    gs_cap = float(gs['gs_steam_capacity_t_h'])
    gs_fuel = float(gs['gs_turbine_GJ_h'])
    tested_fuel = 5.67 * 360 / details['eff_el_pct']
    for demand, rate in zip((8, 12), fuel_rates()[model]):
        extra_steam = max(0, demand-details['steam_capacity_t_h']) - max(0, demand-gs_cap)
        assert rate == pytest.approx(gs_fuel-tested_fuel-extra_steam*per_tonne, abs=1.e-5)


def test_mixed_scenario_and_incremental_capex_om():
    rows = [calc(m) for m in ('calibrated', 'raw')]
    # (0,8·s8 + 0,2·s12)·3,790787 (5 лет, 10 %) по gg_fixed_geometry.json; пересчитано вручную 10.12.2026
    assert [r['signed_installed_premium_ceiling_USD'] for r in rows] == pytest.approx([185616,188985],abs=.6)
    assert [r['hours_12_t_h'] for r in rows] == [1200,1200]
    r = calc(om=25000, quote=100000, outage=7000)
    assert r['signed_installed_premium_ceiling_USD'] == pytest.approx(83846.46, abs=.01)
    assert r['NPV_at_quote_USD'] == pytest.approx(-16153.54, abs=.01)
    assert r['signed_fuel_saving_USD_y'] == rows[0]['signed_fuel_saving_USD_y']


def test_model_disagreement_and_hours_price():
    # Break-even shares 0,33067 (calibrated) and 0,33305 (raw): the models disagree only between them.
    assert calc(share=.332)['signed_installed_premium_ceiling_USD'] < 0 < calc('raw', share=.332)['signed_installed_premium_ceiling_USD']
    assert calc(share=.35)['signed_installed_premium_ceiling_USD'] < calc('raw', share=.35)['signed_installed_premium_ceiling_USD'] < 0
    assert calc(hours=4500,price=4)['signed_installed_premium_ceiling_USD'] == pytest.approx(calc()['signed_installed_premium_ceiling_USD']/2, abs=.01)
    five_cashflows = calc(years=5,discount=0)
    assert five_cashflows['signed_installed_premium_ceiling_USD'] == pytest.approx(5*five_cashflows['signed_fuel_saving_USD_y'],abs=.03)


def test_share_threshold_is_conditional_on_quote_and_costs():
    r = calc(om=25000, quote=100000)
    assert r['share_domain'] == 'at_or_below'
    assert r['max_share_12_for_NPV_ge_0'] == pytest.approx(.1935559)
    assert abs(calc(share=r['max_share_12_for_NPV_ge_0'], om=25000, quote=100000)['NPV_at_quote_USD']) < .02
    assert calc(om=500000)['share_domain'] == 'none'
    assert calc(price=0,quote=-1)['share_domain'] == 'all'
    assert calc(hours=0,om=1)['share_domain'] == 'none'


@pytest.mark.parametrize('invalid', [{'hours':8761}, {'share':-1}, {'price':float('nan')}, {'discount':-100}, {'years':0}])
def test_invalid_inputs(invalid):
    with pytest.raises(ValueError):
        calc(**invalid)


def test_published_scenario_grid():
    args = argparse.Namespace(hours=[4500,6000,7500],gas=[4,6,8],share_12=[0,.1,.2,.3,.35,1],
                              extra_om=[0,25000],years=5,real_rate=10,quote_premium=0,initial_outage=0)
    rows = list(table(args))
    path = Path(__file__).with_name('gg_pilot_economics.csv')
    with path.open() as stream:
        saved = list(csv.DictReader(stream))
    assert len(rows) == len(saved) == 216
    for generated, committed in zip(rows,saved):
        assert all(str(v) == committed[k] if v is not None else committed[k] == '' for k,v in generated.items())


def test_source_is_the_published_steam_basis():
    data = json.loads(SOURCE.read_bytes())
    assert 'steam_basis' not in data
    assert set(source_models()) == {'calibrated', 'raw'}
