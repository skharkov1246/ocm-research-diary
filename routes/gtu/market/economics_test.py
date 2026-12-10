"""Reproduce the fuel scenarios with Python's standard-library unittest."""
import csv
import json
import unittest
from pathlib import Path

import economics


class StationaryFuelTest(unittest.TestCase):
    def test_oem_fuel_and_electricity_dimensions(self):
        screen = economics.report([6000], [6])
        scenario, = screen["scenarios"]
        row = scenario["cases"]["taurus60_gs"]
        electric_kwh = 5670 * 6000
        fuel_gj = electric_kwh * 11430 / 1_000_000  # OEM heat rate in kJ/kWh
        self.assertEqual(scenario["electricity_mwh_e"], electric_kwh / 1000)
        self.assertAlmostEqual(row["annual_fuel_gj_lhv"], fuel_gj, places=2)
        self.assertAlmostEqual(row["annual_fuel_usd"], fuel_gj * 6, places=2)

    def test_power_balance_independent_of_heat_rate_formula(self):
        screen = economics.report([6000], [6])
        scenario, = screen["scenarios"]
        baseline = scenario["cases"]["taurus60_gs"]["annual_fuel_usd"]
        for key in screen["cases"].keys() - {"taurus60_gs"}:
            efficiency = screen["cases"][key]["efficiency_pct_at_terminals"] / 100
            thermal_power_mj_per_s = 5.67 / efficiency
            fuel_gj = thermal_power_mj_per_s * 6000 * 3600 / 1000
            row = scenario["cases"][key]
            self.assertAlmostEqual(row["annual_fuel_gj_lhv"], fuel_gj, places=2)
            self.assertAlmostEqual(row["annual_fuel_saving_usd_vs_taurus"],
                                   baseline - fuel_gj * 6, places=2)
        simple_saving = scenario["cases"]["kv3_simple"]["annual_fuel_saving_usd_vs_taurus"]
        compact_saving = scenario["cases"]["kv3_recup_compact"]["annual_fuel_saving_usd_vs_taurus"]
        peak_saving = scenario["cases"]["kv3_recup_peak"]["annual_fuel_saving_usd_vs_taurus"]
        self.assertLess(simple_saving, 0)
        self.assertGreater(compact_saving, 0)
        self.assertGreater(peak_saving, compact_saving)

    def test_unloaded_year_and_linear_prices_and_hours(self):
        screen = economics.report([0, 3000, 6000], [0, 3, 6])
        cases = {(s["full_load_hours"], s["gas_price_usd_per_gj_lhv"]):
                 s["cases"]["kv3_recup_compact"] for s in screen["scenarios"]}
        self.assertEqual(cases[0, 6]["annual_fuel_usd"], 0)
        self.assertEqual(cases[0, 6]["annual_fuel_gj_lhv"], 0)
        self.assertEqual(cases[6000, 0]["annual_fuel_saving_usd_vs_taurus"], 0)
        self.assertEqual(cases[6000, 0]["annual_fuel_gj_lhv"], cases[6000, 6]["annual_fuel_gj_lhv"])
        for h, p in ((3000, 6), (6000, 3)):
            self.assertAlmostEqual(2 * cases[h, p]["annual_fuel_saving_usd_vs_taurus"],
                                   cases[6000, 6]["annual_fuel_saving_usd_vs_taurus"], delta=.011)

    def test_invalid_scenarios(self):
        for hours, price in ((-1, 6), (8761, 6), (float("nan"), 6), (6000, -1), (6000, float("inf"))):
            with self.subTest(hours=hours, price=price), self.assertRaises(ValueError):
                economics.fuel_scenario(5.67, hours, price, {"taurus60_gs": 11.43})

    def test_published_scenario_regenerates(self):
        saved = Path(__file__).with_name("economics_results.json")
        self.assertEqual(economics.report([2000, 6000, 8000], [3, 6, 12]),
                         json.loads(saved.read_text()))

    def test_shortlist_matches_fit_and_steam_screens(self):
        power, cases, _ = economics.load_inputs()
        shortlist = {c["id"]: c for c in cases.values()
                     if c.get("passes_nominal_side_fit_fuel_and_heat90")}
        with Path(__file__).with_name("fit_screen.csv").open() as source:
            fit = {r["uid"]: r for r in csv.DictReader(source) if r["fuel_WH_heat90_pass"] == "1"}
        self.assertEqual(len(fit), 3)
        self.assertEqual(shortlist.keys(), fit.keys())
        with Path(__file__).with_name("steam_screen.csv").open() as source:
            steam = list(csv.DictReader(source))
        for uid, item in shortlist.items():
            rate = item["fuel_gj_lhv_per_mwh_e"]
            self.assertAlmostEqual(rate, float(fit[uid]["heat_rate_model_GJ_MWh"]), places=4)
            saved_gj_h = power * (cases["taurus60_gs"]["fuel_gj_lhv_per_mwh_e"] - rate)
            rows = [r for r in steam if r["uid"] == uid]
            self.assertEqual(len(rows), 27)
            for row in rows:
                self.assertAlmostEqual(saved_gj_h, float(row["turbine_fuel_saved_GJ_h"]), places=4)
                # Steam CSV retains four decimal places in lost heat and whole USD annually.
                lost_mw = float(row["lost_useful_heat_MW"])
                net_usd = (saved_gj_h - 3.6 * lost_mw / .90) * 6000 * 6
                self.assertAlmostEqual(net_usd, float(row["net_fuel_saved_USD_y"]), delta=7.71)


if __name__ == "__main__":
    unittest.main()
