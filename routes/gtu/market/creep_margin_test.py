import csv
from pathlib import Path
import unittest

from creep_margin import calculate


class CreepMarginTest(unittest.TestCase):
    def test_shortlist_and_curve_uncertainty(self):
        results = calculate()
        self.assertEqual(len(results), 3)
        for row in results:
            self.assertLess(row["plus10K_h"], 25000)
            self.assertGreater(row["archive_h"], 25000)
            self.assertGreater(row["P_below_data_pct"], 0)
            self.assertFalse(row["outside_LMP_range_check"])
            self.assertLess(row["omit_one_min_MPa"], row["stress_MPa"])
            self.assertGreater(row["omit_one_max_MPa"], row["stress_MPa"])
        preferred, = (r for r in results if r["uid"] == "KV-3:001:00937349")
        self.assertAlmostEqual(preferred["limit_C"], 689.36, places=2)
        with Path(__file__).with_name("creep_margin.csv").open() as saved:
            csv_rows = list(csv.DictReader(saved))
        self.assertEqual(csv_rows, [{k: str(v) for k,v in row.items()} for row in results])
