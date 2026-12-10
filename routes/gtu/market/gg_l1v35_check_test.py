"""The conditional status of GG1-012659d80533 is reproducible from the funnel L1 v3.5 rules."""
import json
import unittest

import gg_l1v35_check as chk


class ConditionalCandidateTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = chk.calculate()

    def test_artifact_reproduces(self):
        self.assertEqual(self.data, json.loads((chk.HERE / "gg_l1v35_check.json").read_bytes()))

    def test_reasons_for_conditional_status(self):
        d = self.data
        self.assertTrue(d["status"].startswith("условный"))
        for code in ("calibrated:creep_pt", "raw:creep_pt", "calibrated:yield_c4", "combustor:nox_gas", "combustor:dp"):
            self.assertIn(code, d["fails"])
        pt1 = d["forms"]["calibrated"]["pt_blades"][0]
        self.assertEqual(pt1["stage"], 1)
        self.assertAlmostEqual(pt1["sigma_root_MPa"] / pt1["sigma_allow_25000h_MPa"], pt1["creep_ratio"], places=3)
        self.assertGreater(pt1["creep_ratio"], 1.04)
        self.assertLess(pt1["life_mean_h"], 25000)
        wheel, = d["forms"]["calibrated"]["wheels"]
        yield_rule, = (x for x in wheel["rules"] if x["code"] == "yield_c4")
        self.assertGreater(yield_rule["val"], yield_rule["lim"])
        head = d["exhaust_head"]
        self.assertEqual(head["loss_f"], 0.8)
        self.assertLess(head["lower_bound_eff_el_pct"], head["process_eff_el_pct"] - 3)
        self.assertGreater(d["forms"]["calibrated"]["pt2_exit"]["q_over_p0"], 0.10)
        c = d["combustor"]
        self.assertGreater(c["NOx_ppmvd_15O2"], 30 * c["NOx_target_ppmvd"])
        self.assertGreater(c["dp_required_kPa"], c["dp_available_kPa"])

    def test_pt_blade_alloy_from_concept(self):
        # The PT blade alloy follows the concept's turbine make and material (FIXTURE concepts below), not a constant.
        self.assertEqual(chk.pt_alloy(dict(turbine=dict(make="литьё", mat="K418"))), ("K418", 8000.0))
        self.assertEqual(chk.pt_alloy(dict(turbine=dict(make="печать", mat="CM247LC"))), ("CM247LC", 8500.0))
        self.assertEqual(chk.pt_alloy(dict(turbine=dict(make="керамика", mat="Si3N4"))), ("K418", 8000.0))


if __name__ == "__main__":
    unittest.main()
