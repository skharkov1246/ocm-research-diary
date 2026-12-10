import json
import unittest

import gg_fixed_geometry as geo


class SharedAnnulusTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=geo.calculate()

    def test_artifact_and_frozen_exit_triangles(self):
        self.assertEqual(self.data,json.loads((geo.MARKET/"gg_fixed_geometry.json").read_bytes()))
        z=self.data["fixed_state"]
        rows=z["stages"]
        self.assertAlmostEqual(rows["PT1"]["input_raw_kPa"],.99*rows["GG1"]["output_raw_kPa"])
        self.assertEqual(rows["PT2"]["input_raw_kPa"],rows["PT1"]["output_raw_kPa"])
        for r in rows.values():
            ratio=r["flow_at_frozen_exit_triangle_kg_s"]/r["nominal_flow_kg_s"]
            # At the fixed exit temperature and velocity, density is proportional to total pressure.
            self.assertAlmostEqual(ratio,r["output_raw_kPa"]/r["output_calibrated_kPa"],places=7)
            self.assertLess(r["Cx_to_match_mass_m_s"],r["design_Cx_m_s"])
        self.assertAlmostEqual(z["turbine_exit_mismatch_pct"],1.811770,places=5)

    def test_operating_point_controls_geometry_and_steam_boundary(self):
        p=self.data["local_section_match"]
        base=p["calibrated_design"]
        self.assertAlmostEqual(p["raw_fixed_T41"]["T41_C"],base["T41_C"],places=4)
        self.assertAlmostEqual(p["raw_fixed_speeds"]["gg_rpm"],base["gg_rpm"],delta=.001)
        self.assertAlmostEqual(p["raw_fixed_power"]["P_el_MW"],base["P_el_MW"],places=6)
        self.assertLess(p["raw_fixed_power"]["T41_C"],base["T41_C"]-5)
        self.assertGreater(p["raw_fixed_T41"]["P_el_MW"],base["P_el_MW"]+.09)
        for label,r in p.items():
            self.assertAlmostEqual(r["pt_rpm"],14950)
            self.assertAlmostEqual(r["downstream_kPa"],103.3515)
            self.assertLess(max(abs(r[k]) for k in ("capacity_err_gg","capacity_err_pt")),2e-6)
            if label in ("raw_fixed_power","calibrated_design"):
                self.assertGreater(r["station_fuel_saving_8_USD_y"],0)
                self.assertLess(r["station_fuel_saving_12_USD_y"],0)
            else:
                self.assertNotIn("station_fuel_saving_8_USD_y",r)

    def test_site_steam_basis_changes_only_steam_fields(self):
        site=geo.calculate(pinch_k=10,boiler_eff=.85)
        self.assertEqual(site["steam_basis"]["pinch_k"],10)
        self.assertEqual(site["fixed_state"],self.data["fixed_state"])
        steam_keys={"steam_capacity_t_h","station_fuel_saving_8_USD_y","station_fuel_saving_12_USD_y"}
        for label,r in self.data["local_section_match"].items():
            other=site["local_section_match"][label]
            self.assertEqual({k:v for k,v in other.items() if k not in steam_keys},{k:v for k,v in r.items() if k not in steam_keys})
            if "steam_capacity_t_h" in r:
                self.assertGreater(other["steam_capacity_t_h"],r["steam_capacity_t_h"])  # smaller pinch, more steam
        self.assertNotIn("steam_basis",geo.calculate(pinch_k=15.,boiler_eff=.9,feed_c=105.,pressure_bar_abs=11.31325))
        with self.assertRaises(ValueError):
            geo.calculate(boiler_eff=0)


if __name__=="__main__":
    unittest.main()
