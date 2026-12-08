import json
import unittest

import stage_alternative as alt


class StageAlternativeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.original, cls.modified = alt.run()

    def test_derivation_is_a_single_gene(self):
        [row] = [r for r in json.loads(alt.model.ARCHIVE.read_bytes())["rows"] if r["uid"] == alt.model.UID]
        with alt.model.recup_lane._state():
            baseline, changed = (alt.genotype(row, n) for n in (2, 3))
        self.assertEqual(row["g"], baseline)
        self.assertEqual([i for i in range(len(changed)) if baseline[i] != changed[i]], [alt.ps.GI["nt"]])

    def test_complete_rule_and_station_coverage(self):
        for case in (self.original, self.modified):
            wheels = case["wheels"]
            self.assertEqual(len(wheels), case["nt"])
            self.assertEqual(len(case["rules"]), 5 + 6*len(wheels))
            self.assertEqual(case["compressor_stages"], 4)
            self.assertGreater(wheels[1]["m"], wheels[0]["m"])
            for a, b in zip(wheels, wheels[1:]):
                self.assertEqual(a["pout"], b["p01"])
                self.assertAlmostEqual(a["m"]*a["work"], b["m"]*b["work"], places=5)

    def test_cycle_and_blade_failures(self):
        self.assertTrue(self.original["process_ok"])
        self.assertFalse(self.modified["process_ok"])
        self.assertEqual({r["code"] for r in self.modified["process_failed"]}, {"ngv_T2", "life_hot", "turb_ansq"})
        self.assertEqual([r["code"] for r in self.modified["rules"] if not r["ok"]], ["dH4", "tRh_2", "tM2h_3", "tRh_3"])
        self.assertAlmostEqual(self.modified["life"], 1446.4)
        self.assertAlmostEqual(self.modified["pressure_delta"], 0.1078, places=4)
        self.assertAlmostEqual(self.original["pressure_delta"], 0.0523, places=4)
