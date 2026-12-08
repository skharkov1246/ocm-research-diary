import csv
import io
import unittest
from pathlib import Path

import pilot_capex as pilot


class PilotCapexTest(unittest.TestCase):
    def test_artifact_and_cross_source_consistency(self):
        rows = list(pilot.table(pilot.parser().parse_args([])))
        self.assertEqual(len(rows), 108)
        out = io.StringIO()
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        self.assertEqual(out.getvalue(), Path(__file__).with_name("pilot_capex.csv").read_text())
        for r in rows:
            pv = sum(r["net_annual_advantage_USD_y"] / (1 + r["real_rate_pct"]/100)**t
                     for t in range(1, r["years"]+1))
            self.assertAlmostEqual(r["signed_max_installed_capex_premium_USD"], pv, delta=.06)
            self.assertEqual(r["max_pilot_installed_capex_USD"], "")
        for uid in {r["uid"] for r in rows}:
            subset = [r for r in rows if r["uid"] == uid and r["years"] == 5 and r["real_rate_pct"] == 10]
            margin = {r["steam_demand_t_h"]: r["fuel_saving_vs_GS_USD_y"] for r in subset}
            self.assertAlmostEqual(margin[0], margin[8], delta=.5)
            self.assertGreater(margin[8], 0)
            self.assertLess(margin[14], margin[12])
            self.assertLess(margin[12], 0)

    def test_incremental_cashflows_and_zero_rate(self):
        args = pilot.parser().parse_args(["--years", "2", "--real-rate-pct", "0", "--hours", "3000",
            "--gas-usd-gj", "3", "--demand-t-h", "12", "--extra-om-usd-y", "4000", "--extra-outage-usd-y", "500",
            "--initial-outage-usd", "200", "--reference-advantage-usd-y", "800", "--reference-capex-usd", "700000"])
        first = next(pilot.table(args))
        yearly = -26586 / 4 - 4000 - 500 - 800
        self.assertEqual(first["net_annual_advantage_USD_y"], yearly)
        self.assertEqual(first["signed_max_installed_capex_premium_USD"], 2 * yearly - 200)
        self.assertEqual(first["max_pilot_installed_capex_USD"], 700000 + 2 * yearly - 200)
        self.assertEqual(pilot.ceiling(0, 10, 0, 0), 0)

    def test_invalid_inputs(self):
        for flags in (["--demand-t-h", "16"], ["--hours", "-1"], ["--years", "0"],
                      ["--real-rate-pct", "-100"], ["--reference-capex-usd", "nan"]):
            with self.subTest(flags=flags), self.assertRaises(ValueError):
                list(pilot.table(pilot.parser().parse_args(flags)))


if __name__ == "__main__":
    unittest.main()
