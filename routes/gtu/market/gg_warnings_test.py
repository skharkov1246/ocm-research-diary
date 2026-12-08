import json
import unittest

import gg_warnings as warnings


class FinalistWarningsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = warnings.summary()

    def test_artifact_gate_counts_and_emissions(self):
        saved = json.loads((warnings.MARKET/"gg_warnings.json").read_bytes())
        self.assertEqual(json.loads(json.dumps(self.data)),saved)
        chamber = self.data["chamber"]
        self.assertEqual((chamber["source_index"],chamber["source_hard_ok"],chamber["chamber_target_kind"]),(92034,False,"hard"))
        for r in self.data["models"].values():
            self.assertEqual(len(set(r["hard_pass_codes"])),38)
            self.assertEqual(len(set(r["native_L1_pass_codes"])),19)
            self.assertEqual((r["continuity_L1_status"],r["continuity_L1_count"]),("pass",19))
            self.assertFalse(r["engine_emissions_ok"])
            flags = r["failed_warning_rules"]
            self.assertEqual(set(flags),{"nox_gas","nox_low","rjoint_pt_bore","purge_pt_stage1"})
            self.assertTrue(all(not v["hard"] for v in flags.values()))
            for name,goal in (("nox_gas","main_target"),("nox_low","lower_target")):
                hi = max(chamber["NOx_ppmvd"][str(p)] for p in chamber[goal]["load_pct"])
                self.assertEqual(flags[name]["val"],round(hi,2))
                self.assertGreater(hi,flags[name]["lim"])

    def test_purge_mass_pressure_and_distinct_annuli(self):
        for r in self.data["models"].values():
            p = r["purge"]
            self.assertAlmostEqual((p["GG_kg_s"]+p["PT_kg_s"])/p["inlet_air_kg_s"],.01)
            self.assertEqual(p["selected_compressor_stage"],4)
            self.assertTrue(p["returns_after_last_turbine"])
            self.assertLess(p["stage_one_supply_bar_abs"],p["stage_one_required_bar_abs"])
            self.assertGreater(p["selected_supply_bar_abs"],p["selected_required_bar_abs"])
            self.assertEqual(p["compressor_work_saved_J_kg"],0)
        a,b = [self.data["models"][k]["sizing"] for k in ("calibrated","raw")]
        self.assertAlmostEqual(a["PT_mean_diameter_mm"],b["PT_mean_diameter_mm"])
        self.assertGreater(a["GG_mean_diameter_mm"]-b["GG_mean_diameter_mm"],3.5)
        self.assertGreater(a["PT2_exit_height_mm"]-b["PT2_exit_height_mm"],2.67)


if __name__=="__main__":
    unittest.main()
