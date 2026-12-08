"""Постобработка сохранённых результатов; без запуска CalculiX."""
import gzip
import json
from pathlib import Path
import unittest

from reverdict_burst_120 import BURST_REASON, recalculate


def archive(hard, soft, prior, extrapolated, direct):
    part = dict(id="comp1", status="ok", verdict=prior, reasons_hard=hard, reasons_soft=soft,
                static=dict(fractions=[1.0, 1.2], steps=[{"rpm_frac": 1.0}, {"rpm_frac": 1.2}]),
                burst=dict(margin_120=extrapolated, margin_120_direct=direct))
    row = dict(j=7, idx=9, parts=[part], pending=[], errors=[], verdict=prior,
               reasons_hard=["comp1: " + s for s in hard], reasons_soft=["comp1: " + s for s in soft],
               summary=dict(parts=1, parts_ok=1, burst_min_120=extrapolated))
    checks = dict(indices_ok=True, files=1, shards=1, n=1, missing=[], duplicate_conflict=[], meta_mismatch=[],
                  index_errors=[], unreadable=[])
    return dict(cases="example.json", code_sha="fixture", cases_sha256="fixture", criteria_basis="fixture",
                criteria=dict(burst_120_min=1.0), merge_checks=checks, variants=[row])


class BurstReverdictTests(unittest.TestCase):
    def test_false_pass_reaches_both_export_formats(self):
        doc = recalculate(archive([], [], "годен", 1.05, 0.97))
        p = doc["results"][0]
        self.assertEqual(p["key"], "j7:comp1")
        self.assertEqual(p["result"]["burst_margin_120"], 0.97)
        self.assertEqual(p["result"]["verdict"], "отказ")
        variant = doc["variants"][0]
        self.assertEqual(variant["summary"]["burst_min_120"], 0.97)
        self.assertEqual(variant["verdict"], "отказ")
        self.assertIn("0.97 < 1", variant["reasons_hard"][0])
        self.assertEqual(doc["comparison"], dict(parts=1, variants=1, changed_burst_decisions=1,
                                                  changed_part_verdicts=1, changed_variant_verdicts=1))

    def test_clear_old_burst_preserve_archived_other_reasons(self):
        for hard, soft, expected in [(["ползучесть"], [], "отказ"), ([], ["МЦУ"], "условно"), ([], [], "годен")]:
            with self.subTest(expected=expected):
                old = [BURST_REASON + "0.995 < 1.0"] + hard
                v = recalculate(archive(old, soft, "отказ", 0.995, 1.008))["variants"][0]
                self.assertEqual(v["reasons_hard"], ["comp1: " + s for s in hard])
                self.assertEqual(v["reasons_soft"], ["comp1: " + s for s in soft])
                self.assertEqual(v["verdict"], expected)

    def test_missing_direct_or_threshold_at_archive_precision(self):
        for direct in (None, float("nan"), 1.0):
            with self.subTest(direct=direct):
                with self.assertRaises(ValueError):
                    recalculate(archive([], [], "годен", 1.05, direct))

    def test_missing_actual_step_or_part_cannot_pass(self):
        doc = archive([], [], "годен", 1.1, 1.1)
        doc["variants"][0]["parts"][0]["static"] = dict(fractions=[1.0], steps=[{"rpm_frac": 1.0}])
        with self.assertRaisesRegex(ValueError, "шаг статики"):
            recalculate(doc)
        doc = archive([], [], "годен", 1.1, 1.1)
        doc["variants"][0]["pending"] = ["comp2"]
        with self.assertRaisesRegex(ValueError, "неполон"):
            recalculate(doc)

    def test_bfd5_archive(self):
        path = Path(__file__).parent / "l3_v33" / "fea3d_results_l3_v33.json.gz"
        with gzip.open(path, "rt", encoding="utf-8") as f:
            original = json.load(f)
        doc = recalculate(original)
        self.assertEqual(doc["comparison"], dict(parts=48, variants=8, changed_burst_decisions=0,
                                                  changed_part_verdicts=0, changed_variant_verdicts=0))
        for before, after in zip(original["variants"], doc["variants"]):
            self.assertEqual((before["reasons_hard"], before["reasons_soft"]),
                             (after["reasons_hard"], after["reasons_soft"]))
            self.assertEqual(after["verdict"], "отказ")
            self.assertEqual(after["summary"]["burst_min_120"],
                             min(part["burst"]["margin_120_direct"] for part in before["parts"]))


if __name__ == "__main__":
    unittest.main()
