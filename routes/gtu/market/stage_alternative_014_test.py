import unittest

import stage_alternative_014 as alt
import stage_alternative_cooling as cooling


class TwoShaftAlternativeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = alt.run()

    def test_inlet_closes_through_both_shafts_and_mixer(self):
        for case in self.cases:
            gg, pt = case["gg"], case["pt"]
            self.assertEqual(len(gg), case["nt"])
            self.assertEqual(len(pt), 2)
            self.assertAlmostEqual(case["rpm_pt"], 14950.)
            self.assertAlmostEqual(case["recovery"], 0.99)
            self.assertAlmostEqual(pt[0]["p01"], gg[-1]["pout"]*0.99)
            self.assertLess(abs(case["t_mixing_error"]), 0.005)
            self.assertAlmostEqual(pt[1]["p01"], pt[0]["pout"])
            self.assertEqual(len(case["rules"]), 5 + 6*len(gg) + 4*len(pt))

    def test_aerodynamics_and_hot_section_have_separate_verdicts(self):
        for base, changed in zip(self.cases[::2], self.cases[1::2]):
            self.assertEqual(base["uid"], changed["uid"])
            self.assertTrue(base["cycle"])
            self.assertFalse(changed["cycle"])
            self.assertGreater(base["life"], 25000)
            self.assertTrue(41 < changed["life"] < 43)
            self.assertEqual((changed["limiting"]["turbine"], changed["limiting"]["stage"]), ("ГГ", 2))
            self.assertEqual({r["code"] for r in changed["failed"]}, {"life_hot", "ngv_T2"})
            self.assertEqual({r["code"] for r in base["rules"] if not r["ok"]}, {"dH4", "tM2h_1", "tRh_1"})
            self.assertEqual({r["code"] for r in changed["rules"] if not r["ok"]}, {"dH4"})
            self.assertTrue(changed["size"]["side_fits"] and changed["size"]["H_fits"])
            self.assertTrue(0.10 < changed["pt"][-1]["pout"]/changed["target_pt"]-1 < 0.12)


class ExtendedCoolingTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pairs = cooling.run()

    def test_out_of_profile_air_and_thermal_shift(self):
        self.assertEqual(alt.alt.ps.PROFILES["recup_k1"]["ncool"], [1])
        for original, extended in self.pairs:
            self.assertEqual(original["cooling_flags"], [(True, True), (False, False)])
            self.assertEqual(extended["cooling_flags"], [(True, True), (True, True)])
            self.assertAlmostEqual(sum(original["gg_mix_kg_s"])/original["air"], .055)
            self.assertAlmostEqual(sum(extended["gg_mix_kg_s"])/extended["air"], .165)
            self.assertEqual({r["code"] for r in extended["failed"]}, {"life_hot"})
            self.assertEqual((extended["limiting"]["turbine"], extended["limiting"]["stage"]), ("ГГ", 1))
            self.assertTrue(2600 < extended["life"] < 2800)

    def test_pressure_and_economy_are_recomputed_at_changed_mass_flow(self):
        for original, extended in self.pairs:
            self.assertLess(extended["eff"], original["eff"])
            self.assertGreater(extended["steam_t_h"], original["steam_t_h"])
            self.assertTrue(21000 < extended["saving_usd_y"] < 24000)
            self.assertTrue(0.13 < extended["pt"][-1]["pout"]/extended["target_pt"]-1 < 0.15)
            self.assertEqual({r["code"] for r in extended["rules"] if not r["ok"]}, {"dH4"})
