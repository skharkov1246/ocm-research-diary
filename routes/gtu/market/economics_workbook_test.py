"""Verify Excel formula caches and recalculate boundary cases with LibreOffice."""
import csv
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from openpyxl import load_workbook

from economics import HEAT_ID, HEAT_001_ID, HEAT_008_ID, report
from economics_workbook import KEYS, L1V35_WORDS, OUTPUT, build, l1v35_reasons


class SiteWorkbookTest(unittest.TestCase):
    def test_original_caches_and_reproduction(self):
        with tempfile.TemporaryDirectory() as name:
            rebuilt = Path(name) / "scenario.xlsx"
            build(rebuilt)
            self.assertEqual(OUTPUT.read_bytes(), rebuilt.read_bytes())
        expected, = report([6000], [6])["scenarios"]
        workbook = load_workbook(OUTPUT, data_only=True)
        self.assertEqual(workbook.sheetnames, ["Сценарий", "Данные площадки", "Источники", "Спрос на пар"])
        sheet = workbook["Сценарий"]
        for row, key in enumerate(KEYS, 22):
            expected_saving = expected["cases"][key]["annual_fuel_saving_usd_vs_taurus"]
            self.assertAlmostEqual(sheet[f"F{row}"].value, expected_saving, places=2)
        self.assertAlmostEqual(sheet["G25"].value, .489850605, places=8)
        with Path(__file__).with_name("steam_screen.csv").open() as source:
            fuel = {r["uid"]: float(r["turbine_fuel_saved_GJ_h"]) for r in csv.DictReader(source)}
        for r, t, uid in [(35, 41, HEAT_ID), (36, 42, HEAT_001_ID), (37, 43, HEAT_008_ID)]:
            self.assertEqual(sheet[f"A{r}"].value, uid)
            self.assertEqual(sheet[f"A{t}"].value, uid)
            threshold_from_steam = fuel[uid] * .90 / 3.6
            self.assertAlmostEqual(sheet[f"G{t}"].value, threshold_from_steam, delta=.000013)
            self.assertAlmostEqual(sheet[f"F{t}"].value, fuel[uid] * 6000 * 6, delta=1.81)

        steam = workbook["Спрос на пар"]
        with Path(__file__).with_name("archive_steam.csv").open() as source:
            expected = {r["uid"]: r for r in csv.DictReader(source)
                        if r["pinch_K"] == "15" and r["demand_t_h"] == "8"}
        end = 7 + len(expected)
        self.assertEqual(steam.auto_filter.ref, f"A7:J{end}")
        for uid, _, _, _, _, makeup, _, _, saving, mixed in steam.iter_rows(min_row=8, max_row=end, values_only=True):
            self.assertAlmostEqual(makeup, float(expected[uid]["backup_steam_t_h"]), places=5)
            self.assertAlmostEqual(saving, float(expected[uid]["net_fuel_saved_USD_y"]), delta=.56)
            self.assertEqual(mixed, saving)
        fixed = json.loads(Path(__file__).with_name("gg_fixed_geometry.json").read_text())
        models = fixed["local_section_match"]
        self.assertIn(fixed["id"], steam[f"A{end+2}"].value)
        self.assertIn("условный", steam[f"A{end+2}"].value)
        # The note names every L1 v3.5 rule that fails in gg_l1v35_check.json, in words; an unknown rule stops the build.
        check = json.loads(Path(__file__).with_name("gg_l1v35_check.json").read_text())
        for code in {c.split(":", 1)[1] for c in check["l1v35_fails"]}:
            self.assertIn(L1V35_WORDS[code], steam[f"A{end+3}"].value)
        self.assertIn("диск турбины ГГ", steam[f"A{end+3}"].value)
        with self.assertRaises(ValueError):
            l1v35_reasons(dict(check, l1v35_fails=check["l1v35_fails"] + ["calibrated:new_rule"]))
        with self.assertRaises(ValueError):
            l1v35_reasons(dict(check, l1v35_fails=[]))
        for i, model in enumerate(("raw_fixed_power", "calibrated_design"), end+5):
            self.assertAlmostEqual(steam[f"I{i}"].value, models[model]["station_fuel_saving_8_USD_y"], delta=1)
            self.assertAlmostEqual(steam[f"E{i}"].value, models[model]["steam_capacity_t_h"], places=5)
            self.assertEqual(steam[f"B{i}"].value, 2.471)

    def test_creep_pt_words_name_the_worst_pt_stage(self):
        # «ползучесть лопатки PT1» holds only while PT1 is the worst PT creep row in every form where creep_pt fails.
        check = json.loads(Path(__file__).with_name("gg_l1v35_check.json").read_text())
        forms = sorted({c.split(":", 1)[0] for c in check["l1v35_fails"] if c.endswith(":creep_pt")})
        self.assertEqual(forms, ["calibrated", "raw_fixed_T41", "raw_fixed_power"])
        for form in forms:
            blades = check["forms"][form]["pt_blades"]
            self.assertEqual(blades[0]["stage"], 1)
            self.assertEqual(blades[0]["creep_ratio"], max(q["creep_ratio"] for q in blades))
        self.assertIn("ползучесть лопатки PT1", l1v35_reasons(check))
        # FIXTURE drift: PT2 becomes the worst creep row in one failing form (any of them) — the build stops.
        for form in forms:
            drift = json.loads(json.dumps(check))
            drift["forms"][form]["pt_blades"][1]["creep_ratio"] = drift["forms"][form]["pt_blades"][0]["creep_ratio"] + 0.01
            with self.assertRaisesRegex(ValueError, "PT1"):
                l1v35_reasons(drift)
        # The guard follows the failing forms only: drift in the reference form raw_resized does not stop the build.
        drift = json.loads(json.dumps(check))
        drift["forms"]["raw_resized"]["pt_blades"][1]["creep_ratio"] = 2.0
        self.assertEqual(l1v35_reasons(drift), l1v35_reasons(check))

    @unittest.skipUnless(shutil.which("soffice"), "LibreOffice is needed to evaluate Excel formulas")
    def test_recalculate_edited_inputs(self):
        base = 70538.48712359
        error = "Проверьте ввод"
        scenarios = {
            "Default": ({}, base), "Heat1": ({"B25": 1}, base-144000),
            "HeatParity": ({"B25": .48985060502494}, 0),
            "ZeroHours": ({"B6": 0, "B25": 1}, 0), "FreeGas": ({"B7": 0, "B25": 1}, 0),
            "Boiler100": ({"B8": 1, "B25": 1}, base-129600),
            "Year8760": ({"B6": 8760}, base*8760/6000),
            "ZeroBoiler": ({"B8": 0}, error), "OversizedYear": ({"B6": 8761}, error),
            "NegativeHeat": ({"B25": -1}, error), "BlankHeat": ({"B25": None}, error),
            "NoGasPrice": ({"B7": None}, error),
            "ThreeHeatInputs": ({"B25": .25, "B42": .50, "B43": .75}, base-36000),
        }
        with tempfile.TemporaryDirectory() as name:
            temp = Path(name)
            original = temp / "cases.xlsx"
            workbook = load_workbook(OUTPUT)
            for tag, (inputs, _) in scenarios.items():
                sheet = workbook.copy_worksheet(workbook["Сценарий"])
                sheet.title = tag
                for cell, value in inputs.items():
                    sheet[cell] = value
            for name, demand in [("Steam12", 12), ("Steam16", 16), ("SteamBlank", None)]:
                sheet = workbook.copy_worksheet(workbook["Спрос на пар"])
                sheet.title = name
                sheet["B3"] = demand
            for name, high_hours in [("MixedSteam", 3000), ("TooManyHours", 6001)]:
                sheet = workbook.copy_worksheet(workbook["Спрос на пар"])
                sheet.title = name
                sheet["E6"] = high_hours
            workbook.save(original)
            out = temp / "result"
            out.mkdir()
            subprocess.run(["soffice", "-env:UserInstallation=" + (temp/"profile").as_uri(),
                            "--headless", "--convert-to", "xlsx", "--outdir", str(out), str(original)],
                           check=True, capture_output=True, timeout=120)
            result = load_workbook(out/original.name, data_only=True)
            for tag, (_, expected) in scenarios.items():
                with self.subTest(tag=tag):
                    actual = result[tag]["F25"].value
                    if expected == error:
                        self.assertEqual(actual, expected)
                    else:
                        self.assertAlmostEqual(actual, expected, places=5)
            updated = result["ThreeHeatInputs"]
            for row, initial, heat_mw in [(41, base, .25), (42, 61726.61483679, .50),
                                          (43, 52704.31102284, .75)]:
                self.assertEqual(updated[f"B{row}"].value, heat_mw)
                self.assertAlmostEqual(updated[f"F{row}"].value, initial-144000*heat_mw, places=5)
                self.assertAlmostEqual(updated[f"G{row}"].value, initial/144000, places=8)
            self.assertEqual(result["NegativeHeat"]["F41"].value, error)
            for row, values in enumerate(result["Steam12"].iter_rows(min_row=8, values_only=True), 8):
                if values[0] == "KV-3:014:00987079":
                    break
            else:
                self.fail("Один из вариантов с боковым запасом отсутствует")
            self.assertAlmostEqual(result["Steam12"][f"I{row}"].value, -218936, delta=1)
            saturated = result["Steam16"]
            extra_gas = ((saturated["B4"].value - saturated[f"E{row}"].value)
                         * saturated["E4"].value / 1000 / .90)
            self.assertAlmostEqual(saturated[f"H{row}"].value, extra_gas, places=6)
            self.assertEqual(result["SteamBlank"][f"I{row}"].value, error)
            self.assertAlmostEqual(result["MixedSteam"][f"J{row}"].value,
                                   (155776-218936)/2, delta=1)
            self.assertEqual(result["TooManyHours"][f"J{row}"].value, error)


if __name__ == "__main__":
    unittest.main()
