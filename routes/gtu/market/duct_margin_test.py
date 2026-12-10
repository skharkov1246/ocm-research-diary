"""Air/exhaust screening regression and unit checks (Python standard library)."""
import io
import unittest

import duct_margin as dm


class DuctMarginTest(unittest.TestCase):
    def setUp(self):
        self.rows = dm.design()
        self.form = dm.read_csv(dm.HERE / "duct_margin_site_template.csv")[:2]

    def test_artifacts_match_sources_and_unit_balance(self):
        for name, rows in (("design", self.rows), ("sensitivity", dm.sensitivity(self.rows))):
            buf = io.StringIO()
            dm.write_csv(rows, buf)
            self.assertEqual(buf.getvalue(), (dm.HERE / f"duct_margin_{name}.csv").read_text())
        for r in self.rows:
            # Convert J/kg x kg/s to electric MW via the effective shaft-to-terminals ratio.
            eta = 5.67e6 / (5922*1000)
            p = r["inlet_needed_kg_s"]*(r["shaft_specific_work_kj_kg"]*1000)*eta/1e6
            self.assertAlmostEqual(p, 5.67)
            reserve = r["power_margin_inlet_pct"]/100
            self.assertAlmostEqual(r["inlet_reduction_from_soft_cap_pct"]/100, reserve/(1+reserve))

    def test_sensitivity_and_joint_exhaust_limit(self):
        s = dm.sensitivity(self.rows)
        winners = [r["uid"] for r in s if r["varied_path"] == "inlet" and r["shift_pct_from_soft_cap"] == -1
                   and r["reaches_target_in_screen"]]
        self.assertEqual(winners, ["KV-3:001:00937349"])
        self.assertFalse(any(r["reaches_target_in_screen"] for r in s if r["varied_path"] == "inlet" and r["shift_pct_from_soft_cap"] == -2))
        inputs = [dict(self.form[0], direct_capacity_kg_s="28"), dict(self.form[1], direct_capacity_kg_s="25")]
        output = dm.site(self.rows, inputs)
        self.assertTrue(all(not r["meets_both_paths"] for r in output))
        self.assertAlmostEqual(output[0]["both_paths_power_screened_mw"], 5.67*25/25.546)

    def test_density_velocity_and_pressure_units(self):
        # Synthetic duct: independent dynamic-pressure relation loss = K rho v^2/2 (Pa).
        air = dict(self.form[0], measured_flow_kg_s="20", measured_loss_kpa=".5", allowed_loss_kpa="1.25",
                   reference_density_kg_m3="1.25", candidate_density_kg_m3="1", effective_area_m2="2", allowed_velocity_m_s="13")
        result = dm.site(self.rows, [air, self.form[1]])[0]
        self.assertAlmostEqual(result["pressure_capacity_kg_s"], 20*(2.5/1.25)**.5)
        self.assertAlmostEqual(result["velocity_capacity_kg_s"], 26)
        k = (.5*1000) / (.5*1.25*(20/(1.25*2))**2)
        v = 25.582/(1*2)
        self.assertAlmostEqual(result["pressure_at_required_kpa"], .5*k*1*v**2/1000)
        self.assertAlmostEqual(result["min_area_at_velocity_limit_m2"], 25.582/13)
        self.assertIsNone(result["meets_both_paths"])

    def test_missing_and_invalid_records(self):
        self.assertTrue(all(r["meets_both_paths"] is None for r in dm.site(self.rows,self.form)))
        fail = [dict(self.form[0], direct_capacity_kg_s="25"), self.form[1]]
        self.assertTrue(all(r["meets_both_paths"] is False for r in dm.site(self.rows,fail)))
        for updates in (dict(allowed_loss_kpa="2"),dict(candidate_density_kg_m3="nan"),dict(allowed_velocity_m_s="10")):
            with self.subTest(updates=updates), self.assertRaises(ValueError):
                dm.site(self.rows, [dict(self.form[0], **updates), self.form[1]])
        with self.assertRaises(ValueError):
            dm.site(self.rows, self.form[:1])


if __name__ == "__main__":
    unittest.main()
