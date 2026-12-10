"""Steam-demand parity and the sign of the efficiency sensitivity by site type."""
import csv
import json
import unittest

import gg_site_sensitivity as sens


class SiteSensitivityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = sens.calculate()

    def test_artifact_reproduces(self):
        self.assertEqual(self.data, json.loads((sens.HERE / "gg_site_sensitivity.json").read_bytes()))

    def test_base_rows_equal_fixed_geometry(self):
        fixed = json.loads(sens.FIXED.read_bytes())["local_section_match"]
        for name, m in self.data["models"].items():
            base, = (r for r in m["rows"] if r["d_eff_pp"] == 0)
            self.assertAlmostEqual(base["steam_capacity_t_h"], fixed[name]["steam_capacity_t_h"], places=4)
            self.assertLessEqual(abs(base["saving_USD_y"]["8"] - fixed[name]["station_fuel_saving_8_USD_y"]), 1)
            self.assertLessEqual(abs(base["saving_USD_y"]["12"] - fixed[name]["station_fuel_saving_12_USD_y"]), 1)
            s8, s12 = fixed[name]["station_fuel_saving_8_USD_y"], fixed[name]["station_fuel_saving_12_USD_y"]
            self.assertAlmostEqual(m["parity_demand_t_h"], 8 + 4 * s8 / (s8 - s12), places=4)

    def test_sensitivity_sign_depends_on_site(self):
        for m in self.data["models"].values():
            no_steam, steam8 = m["per_pp_USD_y"]["0"], m["per_pp_USD_y"]["8"]
            self.assertLess(no_steam["minus_1"], -50000)        # no steam: lower efficiency costs fuel
            self.assertGreater(steam8["minus_1"], 10000)         # steam-short site: lower efficiency saves boiler gas
            self.assertLess(steam8["plus_1"], 0)
            lower = [r["steam_capacity_t_h"] for r in m["rows"]]
            self.assertEqual(lower, sorted(lower, reverse=True))

    def test_archive_counts_match_published_csv(self):
        with (sens.HERE / "archive_steam.csv").open() as f:
            rows = list(csv.DictReader(f))
        for key, v in self.data["archive_a63a"]["counts"].items():
            pinch, demand = key.removeprefix("pinch").split("_demand")
            sel = [r for r in rows if r["pinch_K"] == pinch and r["demand_t_h"] == demand]
            self.assertEqual(v, dict(designs=len(sel), saving=sum(float(r["station_fuel_saved_GJ_h"]) > 0 for r in sel)))
        self.assertEqual(self.data["archive_a63a"]["counts"]["pinch15_demand12"]["saving"], 0)


if __name__ == "__main__":
    unittest.main()
