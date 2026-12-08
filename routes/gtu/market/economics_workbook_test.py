"""Verify Excel formula caches and recalculate boundary cases with LibreOffice."""
import csv
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from openpyxl import load_workbook

from economics import HEAT_ID, HEAT_001_ID, HEAT_008_ID, report
from economics_workbook import KEYS, OUTPUT, build


class SiteWorkbookTest(unittest.TestCase):
    def test_original_caches_and_reproduction(self):
        with tempfile.TemporaryDirectory() as name:
            rebuilt = Path(name) / "scenario.xlsx"
            build(rebuilt)
            self.assertEqual(OUTPUT.read_bytes(), rebuilt.read_bytes())
        expected, = report([6000], [6])["scenarios"]
        workbook = load_workbook(OUTPUT, data_only=True)
        self.assertEqual(workbook.sheetnames, ["Сценарий", "Данные площадки", "Источники"])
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


if __name__ == "__main__":
    unittest.main()
