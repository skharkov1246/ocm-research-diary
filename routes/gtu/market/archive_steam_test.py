import csv
import io
from pathlib import Path
import unittest

import archive_steam as arc


class ArchiveSteamTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = list(arc.results())

    def test_artifact_and_all_replays(self):
        rows = self.rows
        self.assertEqual(len({(r["uid"], r["pinch_K"], r["demand_t_h"]) for r in rows}), 82 * 3 * 2)
        self.assertEqual(len(rows), 492)
        self.assertEqual({(r["terminal_kW"], r["shaft_kW"], r["water_t_h"]) for r in rows}, {(5669.8, 5922., 0.)})
        stream = io.StringIO()
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        self.assertEqual(stream.getvalue(), Path(__file__).with_name("archive_steam.csv").read_text())

    def test_station_balance_and_shortlist(self):
        with Path(__file__).with_name("steam_screen.csv").open() as f:
            previous = {(r["uid"], float(r["pinch_K"]), float(r["demand_t_h"])): r for r in csv.DictReader(f)
                        if float(r["pressure_bar_abs"]) == arc.PRESSURE_BAR}
        matched = 0
        for r in self.rows:
            expected_steam = min(r["steam_capacity_t_h"], r["demand_t_h"]) + r["backup_steam_t_h"]
            self.assertAlmostEqual(expected_steam, r["demand_t_h"], places=5)
            # t/h to kg/h × kJ/kg to GJ/h, then divide by boiler efficiency.
            boiler = r["backup_steam_t_h"] * r["steam_enthalpy_rise_kJ_kg"] / 1000 / arc.BOILER_EFF
            fuel_delta = r["gs_turbine_GJ_h"] + r["gs_boiler_GJ_h"] - (r["turbine_GJ_h"] + boiler)
            self.assertAlmostEqual(boiler, r["boiler_GJ_h"], places=5)
            self.assertAlmostEqual(fuel_delta * arc.HOURS * arc.PRICE, r["net_fuel_saved_USD_y"], delta=.56)
            old = previous.get((r["uid"], r["pinch_K"], r["demand_t_h"]))
            if old:
                matched += 1
                self.assertEqual(r["net_fuel_saved_USD_y"], int(old["net_fuel_saved_USD_y"]))
        self.assertEqual(matched, 3 * 3 * 2)

    def test_optional_boiler_changes_no_clearance_result(self):
        nominal = [r for r in self.rows if r["pinch_K"] == 15 and r["demand_t_h"] == 8]
        self.assertEqual(sum(r["station_fuel_saved_GJ_h"] > 0 for r in nominal), 69)
        with_clearance = [r for r in nominal if r["side_WH30mm_pass"]]
        self.assertEqual(len(with_clearance), 6)
        self.assertTrue(all(r["station_fuel_saved_GJ_h"] > 0 and r["backup_steam_t_h"] > 0
                            and not r["old_fuel_WH_heat90_pass"] for r in with_clearance))
        large_demand = [r for r in self.rows if r["pinch_K"] == 15 and r["demand_t_h"] == 12]
        self.assertTrue(all(r["station_fuel_saved_GJ_h"] < 0 for r in large_demand))
        for r in with_clearance:
            cutoff_t_h = r["fuel_parity_demand_t_h"]
            steam_from_boiler = cutoff_t_h - r["steam_capacity_t_h"]
            extra_gas = steam_from_boiler * r["steam_enthalpy_rise_kJ_kg"] / 1000 / arc.BOILER_EFF
            self.assertLess(cutoff_t_h, r["gs_steam_capacity_t_h"])
            self.assertAlmostEqual(extra_gas, r["turbine_fuel_saved_GJ_h"], places=5)


if __name__ == "__main__":
    unittest.main()
