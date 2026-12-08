"""Run python3 -m unittest discover -s routes/gtu/market -p duty_cycle_test.py."""
import copy
import io
import unittest

import duty_cycle as dc


class DutyCycle(unittest.TestCase):
    def setUp(self):
        self.p = dc.csv_rows(dc.HERE / "duty_cycle_profile.csv")
        self.v = dc.csv_rows(dc.HERE / "duty_cycle_candidates.csv")

    def test_selects_screened_uids_and_regenerates_outputs(self):
        rows, annual = dc.calculate(self.p, self.v)
        for tag, data in [("periods", rows), ("annual", annual)]:
            buf = io.StringIO()
            dc.write_csv(data, buf)
            self.assertEqual(buf.getvalue(), (dc.HERE / f"duty_cycle_{tag}.csv").read_text())
        self.assertEqual({a["uid"] for a in annual}, set(dc.UIDS))
        self.assertTrue(all(a["annual_gas_cost_saving_usd"] is None for a in annual))
        self.assertEqual(sum(r["variant_eta_source"] == "unknown" for r in rows), 9)

    def test_full_load_against_prior_fuel_model(self):
        p = dict(self.p[1], hours="6000", gs_aux_mw="0")
        variants = [dict(v, variant_aux_mw="0", heat_deficit_mwth="0") for v in self.v if v["period"] == "shoulder"]
        _, results = dc.calculate([p], variants)
        for r, eta in zip(results, (32.478, 32.352, 32.224)):
            fuel_ref = 5670*6000*11430/1e6
            turbine_gj = (5.67/(eta/100))*6000*3600/1000
            self.assertAlmostEqual(r["annual_gas_saving_gj"], fuel_ref-turbine_gj, places=6)
        self.assertAlmostEqual(results[0]["annual_gas_cost_saving_usd"], 70538.49, places=2)

    def test_shaft_modes_against_fuel_mass_and_net_meter(self):
        _, modes, _ = dc.inputs()
        p = self.p[0]
        v = [dict(c, variant_aux_mw="0.15") for c in self.v if c["period"] == p["period"]]
        rows, _ = dc.calculate([p], v)
        r = rows[0]
        fuel_gj_h = modes[p["gs_regime"]]["W_fuel_kg_s"]*50.03*3600/1000
        self.assertAlmostEqual(r["gs_fuel_gj_h"], fuel_gj_h, places=6)
        self.assertAlmostEqual(r["gs_terminal_mw"]-.1, r["variant_terminal_mw"]-.15)
        self.assertAlmostEqual(r["boiler_fuel_gj_h"], 4)
        target = r["required_variant_eta_pct"]
        self.assertAlmostEqual(360*r["variant_terminal_mw"]/target + 4, fuel_gj_h)

    def test_weighted_annual_thresholds_at_variable_prices(self):
        p = copy.deepcopy(self.p)
        p[0]["gas_usd_gj_lhv"] = "12"
        _, totals = dc.calculate(p, self.v)
        for key, balance in (("cost", "annual_gas_cost_saving_usd"), ("gas","annual_gas_saving_gj")):
            thresholds = {r["uid"]: r[f"required_unknown_harmonic_eta_{key}_pct"] for r in totals}
            variants = [dict(v, site_variant_eta_pct=thresholds[v["uid"]]) if v["period"] != "shoulder" else v for v in self.v]
            _, results = dc.calculate(p, variants)
            for x in results:
                self.assertAlmostEqual(x[balance], 0, places=6)
        self.assertNotAlmostEqual(totals[0]["required_unknown_harmonic_eta_cost_pct"],
                                  totals[0]["required_unknown_harmonic_eta_gas_pct"], places=2)

    def test_measurement_overrides_zero_price_and_impossible_heat(self):
        p = dict(self.p[0], gs_regime="site", site_gs_terminal_mw="4", site_gs_fuel_gj_mwh="13",
                 gas_usd_gj_lhv="0")
        variants = [dict(c, heat_deficit_mwth="14") for c in self.v if c["period"] == p["period"]]
        rows, totals = dc.calculate([p], variants)
        self.assertEqual(rows[0]["gs_source"], "site_input")
        self.assertFalse(rows[0]["gas_parity_possible"])
        self.assertIsNone(rows[0]["required_variant_eta_pct"])
        self.assertIsNone(totals[0]["annual_gas_saving_gj"])
        self.assertEqual(totals[0]["annual_gas_cost_saving_usd"], 0)

    def test_rejects_bad_inputs_and_unavailable_capacity(self):
        for col, value in (("hours","9000"), ("gs_regime","T+11_L60"), ("site_gs_terminal_mw","4"),
                           ("boiler_eta_pct","0"), ("gas_usd_gj_lhv","nan")):
            with self.subTest(col=col), self.assertRaises(ValueError):
                dc.calculate([dict(self.p[0], **{col:value})]+self.p[1:], self.v)
        with self.assertRaises(ValueError):
            dc.calculate(self.p, [dict(self.v[0], site_variant_capacity_mw="2")]+self.v[1:])
        with self.assertRaises(ValueError):
            dc.calculate(self.p, self.v[:-1])


if __name__ == "__main__":
    unittest.main()
