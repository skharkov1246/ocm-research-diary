import unittest

import gg_match as model


class MatchTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = model.run()

    def test_baselines_reproduce_archive_pressure_and_model_checks(self):
        base = [r for r in self.rows if r["model"] == "source"]
        self.assertEqual(len(base), 2)
        self.assertAlmostEqual(base[0]["PT_pressure_pct"], 11.236688, places=5)
        self.assertAlmostEqual(base[1]["PT_pressure_pct"], 11.291189, places=5)
        for r in base:
            self.assertEqual(r["hard_count"], 38)
            self.assertEqual(r["native_l1"], "pass")

    def test_section_and_power_match_is_not_an_outlet_pressure_offset(self):
        for r in self.rows:
            if r["model"] == "source":
                continue
            self.assertLess(abs(r["GG_pressure_pct"]), 1.e-6)
            self.assertLess(abs(r["PT_pressure_pct"]), 1.e-6)
            self.assertAlmostEqual(r["PT_in_kPa"], .99*r["GG_out_kPa"], places=8)
            self.assertGreater(r["pt_shaft_MW"], r["terminal_MW"])
            self.assertEqual(r["pt_rpm"], 14950)
            if r["model"] == "raw":
                self.assertAlmostEqual(r["PT_target_kPa"], r["raw_pt_out_kPa"], places=6)
            else:
                self.assertGreater(r["raw_pt_out_kPa"], r["PT_target_kPa"])

    def test_separate_native_and_fixed_speed_results(self):
        native = [r for r in self.rows if r["rpm_mode"] == "derive" and r["model"] == "calibrated"]
        best, marginal = native
        self.assertEqual(best["continuity_l1"], "tRh_1")
        self.assertEqual(marginal["continuity_l1"], "pass")
        self.assertTrue(0.06 < marginal["PT2_H3_to_R0_mm"] < 0.09)
        for r in native:
            self.assertEqual(r["hard_process"], "pass")
            self.assertGreater(r["process_life_h"], 25000)
        fixed = [r for r in self.rows if r["rpm_mode"] == "fixed" and r["model"] == "calibrated"]
        self.assertTrue(all(r["hard_process"] == "unverified" for r in fixed))
        self.assertTrue(all(r["continuity_l1"] == "pass" for r in fixed))
