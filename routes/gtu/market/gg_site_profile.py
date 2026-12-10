"""Estimate full-load fuel savings for a site's hourly steam demand and backup boiler capacity."""
import argparse
import csv
import json
import math
from datetime import datetime, timedelta, timezone
from pathlib import Path

from economics import FLEET, ROOT
from gg_pilot_economics import UID

HERE = Path(__file__).resolve().parent
FIELDS = ("timestamp_utc", "regime", "steam_demand_t_h", "gas_USD_per_GJ_LHV", "available_boiler_t_h")
# Steam basis of archive_steam.csv (pinch 15 K rows) and gg_fixed_geometry.json; archive_steam_test checks the constants.
PUBLISHED_STEAM = dict(pressure_bar_abs=11.31325, pinch_k=15., feed_c=105.)


def number(row, field):
    try:
        value = float(row[field])
    except (ValueError, TypeError):
        raise ValueError(f"{field}: укажите число") from None
    if not math.isfinite(value) or value < 0:
        raise ValueError(f"{field}: требуется конечное неотрицательное число")
    return value


def reference():
    with (HERE / "archive_steam.csv").open(newline="") as src:
        row = next(r for r in csv.DictReader(src) if r["pinch_K"] == "15")
    gs, = (r for r in json.loads((ROOT / FLEET).read_bytes())["records"] if r["variant"] == "GS")
    return dict(capacity=float(row["gs_steam_capacity_t_h"]), fuel=float(row["gs_turbine_GJ_h"]),
                power=gs["power_kW"] / 1000, enthalpy=float(row["steam_enthalpy_rise_kJ_kg"]) / 1000)


def site_steam(design, pressure_bar_abs, pinch_k, feed_c):
    """GS reference and steam from the GG1 exhaust recomputed for the site's steam (archive_steam.capacity)."""
    import archive_steam as arc
    if not (0 < pressure_bar_abs < 220.64 and pinch_k > 0 and math.isfinite(feed_c)):
        raise ValueError("Давление пара — докритическое положительное, напор испарителя — положительный")
    props = arc.steam_properties(pressure_bar_abs, feed_c, 5)
    gs, = (r for r in json.loads((ROOT / FLEET).read_bytes())["records"] if r["variant"] == "GS")
    power = gs["power_kW"] / 1000
    fuel = power * gs["heat_rate_kJ_kWh"] / 1000
    ref = dict(capacity=arc.capacity(gs["exh_flow_kg_s"], gs["exh_temp_C"], fuel, props, pinch_k)[0],
               fuel=fuel, power=power, enthalpy=props[1] / 1e6)
    steam = {}
    for name in ("calibrated_design", "raw_fixed_power"):
        model = design["local_section_match"][name]
        steam[name] = arc.capacity(model["exhaust_kg_s"], model["exhaust_C"], power * 360 / model["eff_el_pct"],
                                   props, pinch_k)[0]
    return ref, steam


def calculate(stream, boiler_efficiency=.90, pressure_bar_abs=PUBLISHED_STEAM["pressure_bar_abs"],
              pinch_k=PUBLISHED_STEAM["pinch_k"], feed_c=PUBLISHED_STEAM["feed_c"]):
    """Hourly balance. The default steam basis reads the published files; any other pressure (bar abs.),
    evaporator pinch (K) or feedwater temperature (°C) recomputes both exhausts and adds steam_basis to the result."""
    if not 0 < boiler_efficiency <= 1:
        raise ValueError("КПД котла должен быть больше нуля и не выше единицы")
    design = json.loads((HERE / "gg_fixed_geometry.json").read_bytes())
    if design["id"] != UID:
        raise ValueError("Идентификатор расчётного двигателя изменился")
    if "steam_basis" in design:
        raise ValueError("gg_fixed_geometry.json посчитан для пара площадки (steam_basis), нужен опубликованный базис")
    basis = dict(pressure_bar_abs=pressure_bar_abs, pinch_k=pinch_k, feed_c=feed_c)
    if basis == PUBLISHED_STEAM:
        ref = reference()
        steam = {name: design["local_section_match"][name]["steam_capacity_t_h"]
                 for name in ("calibrated_design", "raw_fixed_power")}
    else:
        ref, steam = site_steam(design, pressure_bar_abs, pinch_k, feed_c)
    rows = csv.DictReader(stream)
    if tuple(rows.fieldnames or ()) != FIELDS:
        raise ValueError("Столбцы файла должны совпадать с hourly_site_template.csv")
    cases = {}
    totals = {}
    for name in ("calibrated_design", "raw_fixed_power"):
        model = design["local_section_match"][name]
        cases[name] = (steam[name], ref["power"] * 360 / model["eff_el_pct"])
        totals[name] = dict(comparable_hours=0, insufficient_boiler_hours=0,
                            peak_required_boiler_t_h=0., max_steam_shortfall_t_h=0.,
                            fuel_saved_GJ_comparable_hours=0., fuel_saved_USD_comparable_hours=0.,
                            fuel_saved_USD_common_hours=0.)
    result = dict(candidate=UID, nominal_terminal_MW=design["local_section_match"]["calibrated_design"]["P_el_MW"], boiler_efficiency=boiler_efficiency,
                  input_hours=0, nominal_hours=0, offdesign_hours=0, stopped_hours=0,
                  missing_hours_within_span=0, common_comparable_hours=0, models=totals)
    if basis != PUBLISHED_STEAM:
        result["steam_basis"] = dict(basis, gs_steam_capacity_t_h=round(ref["capacity"], 6),
                                     steam_capacity_t_h={k: round(v, 6) for k, v in steam.items()},
                                     source="archive_steam.capacity, пересчёт для площадки")
    first = previous = None
    for i, row in enumerate(rows, 2):
        try:
            if None in row or any(v is None for v in row.values()):
                raise ValueError("неверное количество столбцов")
            when = datetime.fromisoformat(row["timestamp_utc"])
            if when.utcoffset() != timedelta(0) or when != when.replace(minute=0, second=0, microsecond=0):
                raise ValueError("нужна отметка начала часа в UTC")
            if previous is not None and when <= previous:
                raise ValueError("нужны уникальные часы в порядке возрастания")
            if first is None:
                first = when
            if previous is not None:
                result["missing_hours_within_span"] += (when-previous) // timedelta(hours=1) - 1
            previous = when
            mode = row["regime"]
            if mode not in ("nominal", "offdesign", "stopped"):
                raise ValueError("неизвестный режим")
            result["input_hours"] += 1
            result[mode + "_hours"] += 1
            if mode != "nominal":
                continue
            demand, price, boiler = (number(row, key) for key in FIELDS[2:])
            gs_makeup = max(0., demand - ref["capacity"])
            common = demand - min(ref["capacity"], *(case[0] for case in cases.values())) <= boiler + 1e-8
            if common:
                result["common_comparable_hours"] += 1
            for name, (capacity, fuel) in cases.items():
                t = totals[name]
                makeup = max(0., demand - capacity)
                t["peak_required_boiler_t_h"] = max(t["peak_required_boiler_t_h"], makeup)
                shortfall = max(0., max(gs_makeup, makeup) - boiler)
                if shortfall > 1e-8:
                    t["insufficient_boiler_hours"] += 1
                    t["max_steam_shortfall_t_h"] = max(t["max_steam_shortfall_t_h"], shortfall)
                    continue
                saving = ref["fuel"] - fuel + (gs_makeup - makeup) * ref["enthalpy"] / boiler_efficiency
                t["comparable_hours"] += 1
                t["fuel_saved_GJ_comparable_hours"] += saving
                t["fuel_saved_USD_comparable_hours"] += price * saving
                if common:
                    t["fuel_saved_USD_common_hours"] += price * saving
        except ValueError as exc:
            raise ValueError(f"Строка {i}: {exc}") from exc
    if first is None:
        raise ValueError("Нет почасовых данных")
    result["first_hour_utc"] = first.isoformat()
    result["last_hour_utc"] = previous.astimezone(timezone.utc).isoformat()
    for t in totals.values():
        for key, value in t.items():
            if isinstance(value, float):
                t[key] = round(value, 6)
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input", type=Path)
    cli.add_argument("--boiler-efficiency", type=float, default=.9)
    cli.add_argument("--pressure-bar-abs", type=float, default=PUBLISHED_STEAM["pressure_bar_abs"],
                     help="давление насыщенного пара, бар абс.")
    cli.add_argument("--pinch-k", type=float, default=PUBLISHED_STEAM["pinch_k"], help="напор испарителя, K")
    cli.add_argument("--feed-c", type=float, default=PUBLISHED_STEAM["feed_c"], help="питательная вода, °C")
    args = cli.parse_args()
    with args.input.open(encoding="utf-8-sig", newline="") as data:
        print(json.dumps(calculate(data, args.boiler_efficiency, args.pressure_bar_abs, args.pinch_k, args.feed_c),
                         ensure_ascii=False, indent=2))
