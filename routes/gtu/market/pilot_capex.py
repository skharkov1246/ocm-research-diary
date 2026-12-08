"""Incremental installed-cost ceiling against a site alternative, in real USD."""
import argparse
import csv
import itertools
import math
import sys
from pathlib import Path

from economics import load_inputs


STEAM = Path(__file__).with_name("steam_screen.csv")


def ceiling(annual_advantage, years, rate_pct, initial_outage_cost):
    """Constant end-of-year cash flows, rate in percent, outage cost at time zero."""
    if years < 1 or rate_pct <= -100:
        raise ValueError("Срок должен быть положительным, реальная ставка — выше −100%.")
    rate = rate_pct / 100
    annuity = years if rate == 0 else -math.expm1(-years * math.log1p(rate)) / rate
    return annual_advantage * annuity - initial_outage_cost


def table(args):
    if not all(math.isfinite(x) for x in [args.hours, args.gas_usd_gj, args.pressure_bar_abs,
            args.pinch_k, args.extra_om_usd_y, args.extra_outage_usd_y, args.initial_outage_usd,
            args.reference_advantage_usd_y, *args.demand_t_h, *args.real_rate_pct]):
        raise ValueError("Все входные величины должны быть конечными числами.")
    if not 0 <= args.hours <= 8760 or args.gas_usd_gj < 0:
        raise ValueError("Допустимы 0–8760 часов и неотрицательная цена топлива.")
    baseline = args.reference_capex_usd
    if baseline is not None and (not math.isfinite(baseline) or baseline < 0):
        raise ValueError("Установленная стоимость базового решения должна быть конечной и ≥ 0.")
    power, cases, _ = load_inputs()
    candidates = [c for c in cases.values() if c.get("passes_nominal_side_fit_fuel_and_heat90")]
    reference_rate = cases["taurus60_gs"]["fuel_gj_lhv_per_mwh_e"]
    with STEAM.open() as source:
        annual_steam_savings = {(r["uid"], float(r["demand_t_h"])): float(r["net_fuel_saved_USD_y"])
            for r in csv.DictReader(source)
            if float(r["pressure_bar_abs"]) == args.pressure_bar_abs and float(r["pinch_K"]) == args.pinch_k}
    for candidate, demand in itertools.product(candidates, args.demand_t_h):
        uid = candidate["id"]
        if demand == 0:
            gas_saved = power * (reference_rate - candidate["fuel_gj_lhv_per_mwh_e"])
            saved_usd = gas_saved * args.hours * args.gas_usd_gj
        else:
            if (uid, demand) not in annual_steam_savings:
                raise ValueError(f"В steam_screen.csv нет режима для {uid}, {demand} т/ч, "
                                 f"{args.pressure_bar_abs} бар абс., напор {args.pinch_k} K.")
            # Published dollars already include the make-up boiler for both machines.
            saved_usd = annual_steam_savings[uid, demand] * (args.hours / 6000) * (args.gas_usd_gj / 6)
        annual = saved_usd - args.extra_om_usd_y - args.extra_outage_usd_y - args.reference_advantage_usd_y
        for years, rate in itertools.product(args.years, args.real_rate_pct):
            premium = ceiling(annual, years, rate, args.initial_outage_usd)
            yield dict(uid=uid, steam_demand_t_h=demand,
                       pressure_bar_abs=args.pressure_bar_abs if demand else "",
                       pinch_K=args.pinch_k if demand else "", full_load_hours=args.hours,
                       gas_usd_GJ_LHV=args.gas_usd_gj, years=years, real_rate_pct=rate,
                       fuel_saving_vs_GS_USD_y=round(saved_usd, 2),
                       reference_operating_advantage_vs_GS_USD_y=args.reference_advantage_usd_y,
                       extra_OM_USD_y=args.extra_om_usd_y, extra_outage_USD_y=args.extra_outage_usd_y,
                       net_annual_advantage_USD_y=round(annual, 2),
                       initial_extra_outage_USD=args.initial_outage_usd,
                       signed_max_installed_capex_premium_USD=round(premium, 2),
                       reference_installed_capex_USD=baseline if baseline is not None else "",
                       max_pilot_installed_capex_USD=round(baseline + premium, 2) if baseline is not None else "")


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--years", type=int, nargs="+", default=[3, 5, 10])
    p.add_argument("--real-rate-pct", type=float, nargs="+", default=[5, 10, 15])
    p.add_argument("--demand-t-h", type=float, nargs="+", default=[0, 8, 12, 14],
                   help="0 for electricity only; otherwise use a published steam demand")
    p.add_argument("--pressure-bar-abs", type=float, default=11.31325)
    p.add_argument("--pinch-k", type=float, default=15)
    p.add_argument("--hours", type=float, default=6000, help="full-load hours, identical for both options")
    p.add_argument("--gas-usd-gj", type=float, default=6)
    p.add_argument("--extra-om-usd-y", type=float, default=0, help="pilot minus site alternative")
    p.add_argument("--extra-outage-usd-y", type=float, default=0, help="recurring incremental lost margin")
    p.add_argument("--initial-outage-usd", type=float, default=0, help="one-time incremental outage at time zero")
    p.add_argument("--reference-advantage-usd-y", type=float, default=0,
                   help="annual fuel cost of modeled GS less fuel cost of the site alternative at equal delivery")
    p.add_argument("--reference-capex-usd", type=float, help="known installed cost of site alternative at time zero")
    return p


if __name__ == "__main__":
    cli = parser()
    try:
        rows = list(table(cli.parse_args()))
    except (ValueError, OverflowError) as exc:
        cli.error(str(exc))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
