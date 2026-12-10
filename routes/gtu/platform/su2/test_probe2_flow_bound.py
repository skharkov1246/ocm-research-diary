"""Проверка границы 6fe6 штатными воротами по всем возможным исходам ветви полки."""
import itertools
import unittest

import l3_line
import probe2_flow_bound as bounds


class Probe2FlowBoundTest(unittest.TestCase):
    def test_all_plateau_outcomes(self):
        merged = bounds.load(bounds.DATA / "l3_v3_probe2_results.json")
        report = bounds.report()["wheels"]
        variants = bounds.load(bounds.ROOT / merged["cases"])["variants"]
        stages = {s["id"]: s for v in variants for s in v["stages"]}
        expected = {"r01_j131_c1": (64, 0), "r14_j422_c2": (4, 4), "r25_j1018_c1": (8, 0)}
        for stage, (total, passed) in expected.items():
            with self.subTest(stage=stage):
                wheel = merged["wheels"][stage]
                rows = wheel["line"]["line"]
                established = [i for i, row in enumerate(rows) if row["verdict"] == "established"]
                failures = []
                for flags in itertools.product((False, True), repeat=len(established)):
                    promoted = {i for i, flag in zip(established, flags) if flag}
                    points = [dict(row, label=l3_line.point_label(row["pfrac"]),
                                   verdict_v33="success" if i in promoted else row["verdict"])
                              for i, row in enumerate(rows)]
                    line = l3_line.line_summary(points, stages[stage], version="v3.3")
                    gate = l3_line.probe_pass(line, wheel["probe"]["checks"]["mesh_built"], version="v3.3")
                    failures.append({k for k, ok in gate["checks"].items() if not ok})
                self.assertEqual(len(failures), total)
                self.assertEqual(failures.count(set()), passed)
                self.assertEqual(set.intersection(*failures), set(report[stage]["necessarily_failed_checks"]))


if __name__ == "__main__":
    unittest.main()
