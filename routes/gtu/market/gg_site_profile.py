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


def calculate(stream, boiler_efficiency=.90):
    if not 0 < boiler_efficiency <= 1:
        raise ValueError("КПД котла должен быть больше нуля и не выше единицы")
    design = json.loads((HERE / "gg_fixed_geometry.json").read_bytes())
    if design["id"] != UID:
        raise ValueError("Идентификатор расчётного двигателя изменился")
    ref = reference()
    rows = csv.DictReader(stream)
    if tuple(rows.fieldnames or ()) != FIELDS:
        raise ValueError("Столбцы файла должны совпадать с hourly_site_template.csv")
    cases = {}
    totals = {}
    for name in ("calibrated_design", "raw_fixed_power"):
        model = design["local_section_match"][name]
        cases[name] = (model["steam_capacity_t_h"], ref["power"] * 360 / model["eff_el_pct"])
        totals[name] = dict(comparable_hours=0, insufficient_boiler_hours=0,
                            peak_required_boiler_t_h=0., max_steam_shortfall_t_h=0.,
                            fuel_saved_GJ_comparable_hours=0., fuel_saved_USD_comparable_hours=0.,
                            fuel_saved_USD_common_hours=0.)
    result = dict(candidate=UID, nominal_terminal_MW=design["local_section_match"]["calibrated_design"]["P_el_MW"], boiler_efficiency=boiler_efficiency,
                  input_hours=0, nominal_hours=0, offdesign_hours=0, stopped_hours=0,
                  missing_hours_within_span=0, common_comparable_hours=0, models=totals)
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
    args = cli.parse_args()
    with args.input.open(encoding="utf-8-sig", newline="") as data:
        print(json.dumps(calculate(data, args.boiler_efficiency), ensure_ascii=False, indent=2))
