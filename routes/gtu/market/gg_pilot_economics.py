"""Installed-cost premium for GG1-012659d80533 versus GS at equal electricity and steam.

Source: gg_fixed_geometry.json (one fixed calibrated annulus, two loss models at 5.67 MW). The candidate is conditional:
it does not pass funnel L1 v3.5 rules (gg_l1v35_check.json)."""
import argparse
import csv
import itertools
import json
import math
import sys
from pathlib import Path

from pilot_capex import ceiling

UID = 'GG1-012659d80533'
GENOME = '012659d80533fe10d9227bd143feaed38dc202f396a984eea661ec5a15555f4d'
SOURCE = Path(__file__).with_name('gg_fixed_geometry.json')
# Loss models on the same fixed annulus: calibrated anchors, and raw (internal) losses with terminal power held.
MODELS = {'calibrated': 'calibrated_design', 'raw': 'raw_fixed_power'}
# Basis of station_fuel_saving_* in gg_fixed_geometry.py (archive_steam.HOURS/PRICE).
SOURCE_HOURS, SOURCE_PRICE = 6000, 6


def source_models():
    data = json.loads(SOURCE.read_bytes())
    if data['id'] != UID or data['sha256'] != GENOME:
        raise ValueError(f'The fixed-geometry candidate is no longer {UID}')
    if 'steam_basis' in data:
        raise ValueError('The source was computed for a site steam basis, not the published one')
    return {key: data['local_section_match'][name] for key, name in MODELS.items()}


def fuel_rates():
    rates = {}
    for key, model in source_models().items():
        if not math.isclose(model['P_el_MW'], 5.6698, abs_tol=.0001):
            raise ValueError(f'Unmatched terminal power for {key}')
        low, high = (model[field]/(SOURCE_PRICE*SOURCE_HOURS)
                     for field in ('station_fuel_saving_8_USD_y', 'station_fuel_saving_12_USD_y'))
        if not (math.isfinite(low) and math.isfinite(high) and low > high):
            raise ValueError(f'Invalid mode savings for {key}')
        rates[key] = low, high
    return rates


def scenario(model, rates, hours, gas_price, high_share, years, rate_pct, extra_om,
             installed_quote_premium=0., initial_extra_outage=0.):
    values = (hours, gas_price, high_share, rate_pct, extra_om, installed_quote_premium, initial_extra_outage)
    if not all(math.isfinite(x) for x in values) or not (0 <= hours <= 8760 and 0 <= high_share <= 1):
        raise ValueError('Hours must be 0–8760 and the high-steam fraction must be 0–1')
    if gas_price < 0 or initial_extra_outage < 0 or years < 1:
        raise ValueError('Use nonnegative gas price and initial downtime cost, and a positive horizon')
    low, high = rates
    fuel_gj = ((1-high_share)*low + high_share*high)*hours
    annual_fuel = gas_price*fuel_gj
    annual_net = annual_fuel - extra_om
    factor = ceiling(1., years, rate_pct, 0.)
    capex_limit = ceiling(annual_net, years, rate_pct, initial_extra_outage)
    # A signed crossing outside [0,1] means all shares pass or none do.
    if hours*gas_price*(low-high) > 0:
        crossing = (hours*gas_price*low - extra_om - (installed_quote_premium+initial_extra_outage)/factor) / (hours*gas_price*(low-high))
        if crossing < 0:
            share, domain = None, 'none'
        elif crossing >= 1:
            share, domain = 1., 'all'
        else:
            share, domain = round(crossing, 8), 'at_or_below'
    elif capex_limit >= installed_quote_premium:
        share, domain = 1., 'all'
    else:
        share, domain = None, 'none'
    return dict(uid=UID, model=model, hours_full_load_y=hours, gas_USD_GJ_LHV=gas_price, share_12_t_h=high_share,
                hours_8_t_h=round(hours*(1-high_share), 4), hours_12_t_h=round(hours*high_share,4),
                years=years, real_rate_pct=rate_pct, annual_extra_OM_USD=extra_om, initial_extra_outage_USD=initial_extra_outage,
                signed_fuel_saving_GJ_y=round(fuel_gj, 4), signed_fuel_saving_USD_y=round(annual_fuel,2),
                signed_net_operating_advantage_USD_y=round(annual_net,2), signed_installed_premium_ceiling_USD=round(capex_limit,2),
                quote_premium_USD=installed_quote_premium, NPV_at_quote_USD=round(capex_limit-installed_quote_premium,2),
                max_share_12_for_NPV_ge_0=share, share_domain=domain)


def table(args):
    rates = fuel_rates()
    for model, h, p, share, om in itertools.product(rates, args.hours, args.gas, args.share_12, args.extra_om):
        yield scenario(model, rates[model], h, p, share, args.years, args.real_rate, om,
                       args.quote_premium, args.initial_outage)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--hours', nargs='+', type=float, default=[4500,6000,7500])
    parser.add_argument('--gas', nargs='+', type=float, default=[4,6,8], help='constant real USD/GJ LHV')
    parser.add_argument('--share-12', nargs='+', type=float, default=[0,.1,.2,.3,.35,1],
                        help='fraction of generating hours with 12 t/h steam demand; all other generating hours have 8 t/h')
    parser.add_argument('--years', type=int, default=5)
    parser.add_argument('--real-rate', type=float, default=10, help='percent per year')
    parser.add_argument('--extra-om', nargs='+', type=float, default=[0,25000], help='incremental real USD/year versus GS')
    parser.add_argument('--quote-premium', type=float, default=0, help='incremental installed cost at year 0 versus GS')
    parser.add_argument('--initial-outage', type=float, default=0, help='incremental production loss at year 0 outside installed cost')
    try:
        rows = list(table(parser.parse_args()))
    except (ValueError, OverflowError) as exc:
        parser.error(str(exc))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
