"""Physical and dimensional checks independent of the saved CSV."""
import unittest

from steam_screen import REFERENCE, hr, inputs, results, steam_capacity, steam_properties


class SteamScreenTest(unittest.TestCase):
    def test_water_and_reference_steam_against_independent_sources(self):
        sat, delta, _ = steam_properties(11.31325, 105, 5)
        self.assertAlmostEqual(sat, 185.3, delta=0.2)
        self.assertAlmostEqual(delta / 1e3, 2340.64, delta=2.0)
        ref, = (r for r in results() if r["uid"] == REFERENCE and r["pinch_K"] == 15
                and r["pressure_bar_abs"] == 11.31325 and r["demand_t_h"] == 12)
        self.assertAlmostEqual(ref["steam_capacity_t_h"], 13.1, delta=0.2)

    def test_both_pinch_and_stack_can_limit(self):
        _, cases = inputs()
        _, _, ref_flow, temp = cases[0]
        fractions = hr.exhaust_Y(.017)
        steam = steam_properties(11.31325, 105, 5)
        base, binding = steam_capacity(ref_flow, temp, fractions, steam, 120, 15)
        self.assertEqual(binding, "pinch")
        reduced, binding = steam_capacity(ref_flow, temp, fractions, steam, 300, 15)
        self.assertEqual(binding, "stack")
        self.assertLess(reduced, base)
        zero, _ = steam_capacity(ref_flow, 180, fractions, steam, 120, 15)
        self.assertEqual(zero, 0)

    def test_equal_steam_delivery_and_boiler_fuel(self):
        rows = results()
        self.assertEqual(len(rows), 108)
        self.assertEqual(len({(r["uid"], r["pressure_bar_abs"], r["pinch_K"], r["demand_t_h"])
                              for r in rows}), len(rows))
        design = [r for r in rows if r["pressure_bar_abs"] == 11.31325 and r["pinch_K"] == 15]
        for r in design:
            if r["uid"] == REFERENCE:
                self.assertEqual(r["net_fuel_saved_USD_y"], 0)
                continue
            if r["demand_t_h"] == 8:
                self.assertEqual(r["lost_useful_heat_MW"], 0)
                self.assertGreater(r["net_fuel_saved_USD_y"], 0)
            else:
                self.assertLess(r["net_fuel_saved_USD_y"], 0)
            # Convert t/h to kg/s and independent NIST enthalpy in MJ/kg.
            q = r["lost_steam_vs_reference_t_h"] / 3.6 * 2.34064
            self.assertAlmostEqual(q, r["lost_useful_heat_MW"], delta=.002)
            self.assertAlmostEqual(r["boiler_extra_fuel_GJ_h"], q * 3.6 / .90, delta=.01)

    def test_user_hours_price_and_zero_demand(self):
        rows = results([11.31325], [15], [0], hours=3000, gas_price=12)
        by_uid = {r["uid"]: r for r in results() if r["pressure_bar_abs"] == 11.31325
                  and r["pinch_K"] == 15 and r["demand_t_h"] == 8}
        for r in rows:
            self.assertEqual(r["net_fuel_saved_USD_y"], by_uid[r["uid"]]["net_fuel_saved_USD_y"])
        with self.assertRaises(ValueError):
            results(boiler_eff=0)
        with self.assertRaises(ValueError):
            results(demands=[-1])
