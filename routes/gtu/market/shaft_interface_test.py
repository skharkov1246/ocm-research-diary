"""Validate the net-power, speed and rotor-energy conversions for the selected UID."""
import importlib.util
import io
import math
import unittest

import shaft_interface as si


class ShaftInterfaceTest(unittest.TestCase):
    def setUp(self):
        self.data = si.facts()

    def compare_saved(self, rows, label):
        stream = io.StringIO()
        si.write_csv(rows, stream)
        self.assertEqual(stream.getvalue(), (si.HERE/f"shaft_interface_{label}.csv").read_text())

    def test_synchronism_both_grids(self):
        rows = si.grid(self.data)
        self.compare_saved(rows,"grid")
        for r in rows:
            self.assertAlmostEqual(r["assumed_old_ratio"]*r["generator_sync_rpm"], 14950)
            self.assertAlmostEqual(r["ratio_required_for_design_rpm"]*r["generator_sync_rpm"],15110)
            hypothetical_rpm = 15110/r["assumed_old_ratio"]
            electrical_hz = hypothetical_rpm/60 * (r["generator_poles"]/2)
            self.assertAlmostEqual(electrical_hz, r["design_speed_with_old_ratio_electrical_hz"])

    def test_torques_and_units(self):
        for r in si.grid(self.data):
            out_torque = r["required_input_torque_new_ratio_knm"]*r["ratio_required_for_design_rpm"]*.985
            self.assertAlmostEqual(out_torque,r["generator_shaft_torque_knm"])
            watts = out_torque*1000 * r["generator_sync_rpm"]*2*math.pi/60 * .972
            self.assertAlmostEqual(watts,5670e3,places=5)
            self.assertAlmostEqual(r["required_input_torque_new_ratio_knm"]*15110,
                                   r["required_input_torque_old_ratio_knm"]*14950)

    def test_measured_working_speed_and_efficiencies(self):
        r, _ = si.grid(self.data,14700,98,97)
        self.assertEqual(r["old_working_speed_basis"],"site_input")
        self.assertAlmostEqual(r["required_high_speed_shaft_kw"]*.98*.97,5670)
        self.assertAlmostEqual(r["ratio_change_pct"],100*(15110/14700-1))
        for args in ((0,None,None),(None,-1,97),(None,101,97),(math.inf,None,None)):
            with self.subTest(args=args), self.assertRaises(ValueError):
                si.grid(self.data,*args)

    @unittest.skipUnless(importlib.util.find_spec("cantera"), "requires thermodynamic model environment")
    def test_only_bare_rotor_energy(self):
        values = si.inertia(self.data)
        self.compare_saved(values,"inertia")
        r, = values
        self.assertEqual(r["starting_adequacy_archive"],"нет данных")
        candidate = r["candidate_bare_rotor_at_design_speed_mj"]
        self.assertAlmostEqual(candidate/r["original_bare_rotor_at_original_speed_mj"],1.191)
        self.assertAlmostEqual(candidate/r["candidate_bare_rotor_at_original_speed_mj"],(15110/14950)**2)


if __name__ == "__main__":
    unittest.main()
