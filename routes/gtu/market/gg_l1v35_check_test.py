"""The conditional status of GG1-012659d80533 is reproducible from the funnel L1 v3.5 rules."""
import copy
import json
import math
import unittest
from unittest.mock import patch

import gg_l1v35_check as chk

FIXED_FORMS = ("calibrated", "raw_fixed_power", "raw_fixed_T41")


def funnel_calibrated():
    """funnel_l1.strength called here, not through the check: the calibrated matched point with the disc annulus of the rows
    (mean diameter, exit height H3 of the section's last row, as funnel_space.derive)."""
    w = json.loads(chk.SOURCE.read_bytes())["winner"]
    seed = dict(id=w["id"], sha256=w["sha256"], parent=w["parent"], g=w["g"])
    with chk.match.alt.model.recup_lane._state():
        b = chk.match.capture(seed)
        point = chk.match.solve(b, "calibrated", resize=True)
        rows = chk.match.result(b, point, "calibrated", resize=True, detail=True)["continuity_stages"]
    g = copy.deepcopy(b["geom"])
    g["tg"] = dict(g["tg"], D=rows[0]["Dm"], h=rows[0]["H3"])
    g["pt"] = dict(g["pt"], D=rows[-1]["Dm"], h=rows[-1]["H3"])
    sol = dict(n=point["n"][0], ccs=point["ccs"], tm=dict(stages=rows[:1]), pm=dict(stages=rows[1:]))
    with chk.v35_rules():                                      # L1 v3.5: v3.6 switches of patch 0002 off
        _, rules = chk.L1.strength(b["fc"], dict(n_pkg=point["n"][1]), None, g, sol)
    return rules


class ConditionalCandidateTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seen = []
        real = chk.L1.strength

        def spy(*args):
            out, rules = real(*args)
            cls.seen.append({x["code"] for x in rules})
            return out, rules
        with patch.object(chk.L1, "strength", spy):
            cls.data = chk.calculate()

    def test_artifact_reproduces(self):
        self.assertEqual(self.data, json.loads((chk.HERE / "gg_l1v35_check.json").read_bytes()))

    def test_reasons_for_conditional_status(self):
        d = self.data
        self.assertTrue(d["status"].startswith("условный"))
        # On the fixed geometry two L1 v3.5 rules fail in all three forms: PT1 creep (rule D) and the GG turbine disc
        # (equal-strength disc, hub/rim thickness ratio over DISC_RATIO_MAX).
        self.assertEqual(d["l1v35_fails"], sorted(f"{form}:{code}" for form in FIXED_FORMS for code in ("creep_pt", "disc_t")))
        for form in FIXED_FORMS:
            gg = d["forms"][form]["discs"]["gg"]
            self.assertGreater(gg["ratio"], gg["ratio_max"])
            self.assertEqual(gg["ratio_max"], 6.0)
            self.assertLess(gg["to_limit"]["speed_factor"], 1.0)
            self.assertGreater(gg["to_limit"]["sigma_d_factor"], 1.0)
            # One change alone brings the ratio to the limit: exp(ln(ratio)*k) = 6.
            self.assertAlmostEqual(gg["ratio"] ** gg["to_limit"]["exponent_factor"], 6.0, delta=0.01)
            self.assertLess(d["forms"][form]["discs"]["pt"]["ratio"], 6.0)
        # The resized raw geometry is a reference only; the combustor targets are not L1 v3.5 rules.
        self.assertFalse([c for c in d["l1v35_fails"] if c.startswith(("raw_resized:", "combustor"))])
        self.assertEqual(d["combustor_fails"], ["nox_gas", "dp"])
        pt1 = d["forms"]["calibrated"]["pt_blades"][0]
        self.assertEqual(pt1["stage"], 1)
        self.assertAlmostEqual(pt1["sigma_root_MPa"] / pt1["sigma_allow_25000h_MPa"], pt1["creep_ratio"], places=3)
        self.assertGreater(pt1["creep_ratio"], 1.04)
        self.assertLess(pt1["life_mean_h"], 25000)
        # The stage-4 wheel is Ti64 (aluminium is the first stage only) and passes rule C: hub yield, burst, Ti64 temperature.
        wheel, = d["forms"]["calibrated"]["wheels"]
        self.assertEqual((wheel["stage"], wheel["material"]), (4, "Ti64"))
        self.assertTrue(all(x["ok"] for x in wheel["rules"]))
        yield_rule, = (x for x in wheel["rules"] if x["code"] == "yield_c4")
        self.assertLess(yield_rule["val"], yield_rule["lim"])
        self.assertIn("T_ti4", [x["code"] for x in wheel["rules"]])
        self.assertGreater(d["forms"]["calibrated"]["pt2_exit"]["q_over_p0"], 0.10)
        c = d["combustor"]
        self.assertGreater(c["NOx_ppmvd_15O2"], 30 * c["NOx_target_ppmvd"])
        self.assertGreater(c["dp_required_kPa"], c["dp_available_kPa"])

    def test_gg_disc_and_to_limit_follow_the_disc_formula(self):
        # The GG disc of every fixed form and its to_limit (published in the operator PDF, README, HANDOFF and the partner
        # brief) are pinned to the equal-strength disc of strength_l1.disc_axial, ratio = exp(rho*omega^2*R^2/(2*sigma_d)), at
        # the form's own GG speed read from gg_fixed_geometry.json, not from the check.
        speeds = json.loads(chk.FIXED.read_bytes())["local_section_match"]
        own = dict(calibrated=speeds["calibrated_design"]["gg_rpm"], raw_fixed_power=speeds["raw_fixed_power"]["gg_rpm"],
                   raw_fixed_T41=speeds["raw_fixed_T41"]["gg_rpm"])
        rho, dT_cap = chk.MK.MAT["IN718"]["rho"], chk.MK.MAT["IN718"]["dT_cap"]   # GG disc of funnel_l1 (not a blisk): IN718

        def ratio(n, R, sigma_d):
            return math.exp(rho * (2 * math.pi * n / 60) ** 2 * R ** 2 / (2 * sigma_d * 1e6))
        for form, n in own.items():
            g = self.data["forms"][form]["discs"]["gg"]
            lim = g["to_limit"]
            self.assertEqual(g["material"], "IN718")
            # The form's own GG speed reaches the disc rule (raw_fixed_power runs 57 rpm below the nominal, raw_fixed_T41 8 above).
            self.assertAlmostEqual(g["n_rpm"], n, delta=0.06, msg=form)
            if form != "calibrated":
                self.assertEqual(g["n_rpm"], self.data["forms"][form]["operating_point"]["gg_rpm"], form)
            # disc_axial called here at that speed with the published geometry and rim temperature; the explicit formula too.
            own_disc = chk.ST.disc_axial(rho, n, g["Dm_m"], g["h_m"], 1.0, g["T_rim_C"], "IN718", dT_cap)
            self.assertAlmostEqual(own_disc["sigma_d_MPa"], g["sigma_d_MPa"], delta=0.02, msg=form)
            self.assertEqual(own_disc["governed_by"], g["governed_by"], form)
            self.assertAlmostEqual(own_disc["ratio"] / g["ratio"], 1.0, delta=6e-4, msg=form)
            self.assertAlmostEqual(ratio(n, g["R_rim_m"], g["sigma_d_MPa"]) / g["ratio"], 1.0, delta=6e-4, msg=form)
            # One change alone: the exponent shrinks by k = ln 6 / ln ratio, so sigma_d rises by 1/k and the GG speed and the
            # live-rim radius fall by sqrt(k) (the exponent goes with n^2 and R^2).
            k = math.log(g["ratio_max"]) / math.log(g["ratio"])
            self.assertAlmostEqual(lim["exponent_factor"], k, delta=1e-4, msg=form)
            self.assertAlmostEqual(lim["sigma_d_factor"], 1 / k, delta=1e-4, msg=form)
            self.assertAlmostEqual(lim["speed_factor"], math.sqrt(k), delta=1e-4, msg=form)
            self.assertAlmostEqual(lim["rim_radius_factor"], math.sqrt(k), delta=1e-4, msg=form)
            self.assertAlmostEqual(lim["gg_rpm_at_limit"], n * math.sqrt(k), delta=0.6, msg=form)
            self.assertAlmostEqual(lim["sigma_d_needed_MPa"], g["sigma_d_MPa"] / k, delta=0.1, msg=form)
            # The disc formula at each limit returns the ratio limit 6.
            self.assertAlmostEqual(ratio(lim["gg_rpm_at_limit"], g["R_rim_m"], g["sigma_d_MPa"]), 6.0, delta=0.01, msg=form)
            self.assertAlmostEqual(ratio(n, g["R_rim_m"] * lim["rim_radius_factor"], g["sigma_d_MPa"]), 6.0, delta=0.01, msg=form)
            self.assertAlmostEqual(ratio(n, g["R_rim_m"], lim["sigma_d_needed_MPa"]), 6.0, delta=0.01, msg=form)

    def test_every_funnel_rule_is_in_the_check(self):
        # Every rule code funnel_l1.strength (v3.5) produces for this GG form is in the check output with its value; the
        # check is not a subset of the funnel rules. The call below is made here, independently of the check.
        own = funnel_calibrated()
        cal = {x["code"]: x for x in self.data["forms"]["calibrated"]["l1v35_rules"]}
        self.assertFalse({x["code"] for x in own} - set(cal))
        for x in own:
            self.assertEqual((cal[x["code"]]["ok"], cal[x["code"]]["soft"]), (x["ok"], bool(x.get("soft"))), x["code"])
            self.assertAlmostEqual(cal[x["code"]]["val"], x["val"], delta=1e-3 * max(1.0, abs(x["val"])))
            self.assertAlmostEqual(cal[x["code"]]["lim"], x["lim"], delta=1e-3 * max(1.0, abs(x["lim"])))
        self.assertIn("disc_t", cal)
        self.assertIn("disc_pt", cal)
        # Every funnel_l1.strength call inside calculate() (all forms) yields codes the output of every form carries.
        self.assertGreaterEqual(len(self.seen), 4)
        seen = set().union(*self.seen)
        for name, form in self.data["forms"].items():
            codes = {x["code"] for x in form["l1v35_rules"]}
            self.assertFalse(seen - codes, name)
            # Catalogue v2.1 wheel limits as in the v35 set of recheck_l1_rules.
            self.assertTrue({"U_comp4", "T_cw4"} <= codes, name)
        self.assertEqual(self.data["rule_set"]["codes"], [x["code"] for x in self.data["forms"]["calibrated"]["l1v35_rules"]])
        # l1v35_fails is exactly the hard failures of the fixed forms.
        hard = sorted(f"{name}:{x['code']}" for name in FIXED_FORMS for x in self.data["forms"][name]["l1v35_rules"]
                      if not x["ok"] and not x["soft"])
        self.assertEqual(self.data["l1v35_fails"], hard)

    def test_gg_blade_alloy_from_the_funnel_concept(self):
        # The GG blade alloy and cooled-row count come from funnel_l1.strength (mat_tw, MK.rotor_cooled), not constants.
        w = json.loads(chk.SOURCE.read_bytes())["winner"]
        seed = dict(id=w["id"], sha256=w["sha256"], parent=w["parent"], g=w["g"])
        with chk.match.alt.model.recup_lane._state():
            fc = chk.match.capture(seed)["fc"]
        cooled = chk.MK.rotor_cooled(fc["cool"], fc["m_tw"])
        for form in self.data["forms"].values():
            self.assertEqual(form["gg_blade"]["alloy"], fc["mat_tw"])
            self.assertEqual(form["gg_blade"]["n_cool"], min(int(fc.get("n_cool") or 1), 1) if cooled else 0)
            creep_bl, = (x for x in form["l1v35_rules"] if x["code"] == "creep_bl")
            self.assertAlmostEqual(creep_bl["val"], form["gg_blade"]["sigma_root_MPa"], delta=0.01)

    def test_raw_losses_on_the_fixed_annulus(self):
        f = self.data["forms"]
        cal, power, t41, resized = (f[k] for k in ("calibrated", "raw_fixed_power", "raw_fixed_T41", "raw_resized"))
        for raw in (power, t41):
            # Same blades and PT speed: the same root stress; the same impeller diameter.
            self.assertEqual([q["sigma_root_MPa"] for q in raw["pt_blades"]], [q["sigma_root_MPa"] for q in cal["pt_blades"]])
            self.assertEqual(raw["wheels"][0]["D2_m"], cal["wheels"][0]["D2_m"])
            self.assertEqual(raw["operating_point"]["pt_rpm"], 14950.0)
            pt1 = raw["pt_blades"][0]
            self.assertAlmostEqual(pt1["sigma_root_MPa"] / pt1["sigma_allow_25000h_MPa"], pt1["creep_ratio"], places=3)
        # The resized raw point has its own annulus and impeller (the reason it is a reference only).
        self.assertNotEqual(resized["pt_blades"][0]["sigma_root_MPa"], cal["pt_blades"][0]["sigma_root_MPa"])
        self.assertNotEqual(resized["wheels"][0]["D2_m"], cal["wheels"][0]["D2_m"])
        # Power held: lower T41 and a cooler PT1; T41 held: more power, hotter than at held power.
        self.assertAlmostEqual(power["operating_point"]["P_el_MW"], 5.6698, places=4)
        self.assertAlmostEqual(t41["operating_point"]["T41_C"], 1054.2, places=6)
        self.assertLess(power["pt_blades"][0]["T_blade_C"], t41["pt_blades"][0]["T_blade_C"])
        self.assertLess(t41["pt_blades"][0]["T_blade_C"], cal["pt_blades"][0]["T_blade_C"])
        self.assertLess(power["pt_blades"][0]["creep_ratio"], t41["pt_blades"][0]["creep_ratio"])
        self.assertGreater(power["pt_blades"][0]["creep_ratio"], 1.0)
        effs = self.data["fixed_geometry_eff_el_pct"]
        self.assertLessEqual(abs(power["eff_el_pct"] - effs["raw"]), 0.0006)
        self.assertLessEqual(abs(cal["eff_el_pct"] - effs["calibrated"]), 0.0006)

    def test_lower_bound_names_its_model(self):
        head = self.data["exhaust_head"]
        process = head["process_model"]
        self.assertEqual(process["loss_f"], 0.8)
        self.assertLess(process["lower_bound_eff_el_pct"], process["eff_el_pct"] - 3)
        for name, base in (("calibrated", 35.487), ("raw_fixed_power", 35.811)):
            g = head["fixed_geometry"][name]
            self.assertEqual(g["eff_el_pct"], base)
            self.assertGreater(g["d_eta_pt"], 0.09)
            held, hot = g["power_held"], g["T41_held"]
            self.assertAlmostEqual(held["P_el_MW"], 5.6698, places=4)
            self.assertLess(held["eff_el_pct"], base - 2)
            self.assertGreater(held["T41_C"], 1054.2 + 25)
            self.assertGreater(held["T41_class_headroom_K"], 0)
            self.assertAlmostEqual(hot["T41_C"], 1054.2, places=6)
            self.assertLess(hot["P_el_MW"], 5.6698)
            self.assertLess(hot["eff_el_pct"], held["eff_el_pct"])

    def test_wheel_alloy_per_stage(self):
        # Wheel alloy per stage as funnel_l1 (funnel_space._stage_mat), FIXTURE concepts: aluminium only on the first stage,
        # Ti64 after it; mat_last (gene cwlast) on the last stage unless the wheels are nickel.
        al = dict(compressor=dict(mat="Al"))
        self.assertEqual([chk.wheel_mat(al, k, 4) for k in range(4)], ["Al", "Ti64", "Ti64", "Ti64"])
        self.assertEqual(chk.wheel_mat(dict(compressor=dict(mat="Al", mat_last="Ti6242")), 3, 4), "Ti6242")
        self.assertEqual(chk.wheel_mat(dict(compressor=dict(mat="Ni", mat_last="Ti6242")), 3, 4), "Ni")
        self.assertEqual(chk.wheel_mat(dict(compressor=dict(mat="Ti64", mat_last=None)), 3, 4), "Ti64")
        # Every form rates the centrifugal stage 4 of this genome as Ti64, not the first stage's aluminium.
        for form in self.data["forms"].values():
            wheel, = form["wheels"]
            self.assertEqual((wheel["stage"], wheel["material"]), (4, "Ti64"))

    def test_pt_blade_alloy_from_concept(self):
        # The PT blade alloy follows the concept's turbine make and material (FIXTURE concepts below), not a constant.
        self.assertEqual(chk.pt_alloy(dict(turbine=dict(make="литьё", mat="K418"))), ("K418", 8000.0))
        self.assertEqual(chk.pt_alloy(dict(turbine=dict(make="печать", mat="CM247LC"))), ("CM247LC", 8500.0))
        self.assertEqual(chk.pt_alloy(dict(turbine=dict(make="керамика", mat="Si3N4"))), ("K418", 8000.0))


if __name__ == "__main__":
    unittest.main()
