import csv
import json
from pathlib import Path
import unittest

import k1_trade as trade


HERE = Path(__file__).parent


class CooledFirstStageTradeTest(unittest.TestCase):
    def test_published_counts_and_parent_genomes(self):
        with (HERE/"k1_trade.csv").open() as source:
            rows = list(csv.DictReader(source))
        variants = [r for r in rows if r["GG"] == "2"]
        keys = {(r["parent"], r["T41_C"], r["compressor_PR"], r["kUpt"]) for r in variants}
        self.assertEqual(len(keys), len(variants))
        self.assertEqual(len(variants), 507)
        accepted = [r for r in variants if r["production_pass"] == "1"]
        self.assertEqual(sum(r["PT"] == "2" for r in accepted), 7)
        self.assertEqual(sum(r["PT"] == "1" for r in accepted), 13)
        self.assertTrue(all(r["L1_failures"] and float(r["net_USD_y"]) < 0 for r in accepted))
        sources = json.loads((HERE/"k1_trade_evidence.json").read_text())["source"]
        originals = {r["uid"]:r["g"] for r in json.loads(trade.ARCHIVE.read_bytes())["rows"]}
        with trade.stages.alt.model.recup_lane._state():
            for uid, source in sources.items():
                self.assertEqual(source["genome"], originals[uid])
                self.assertEqual(source["decoded"], trade.ps.decode(source["genome"], "KV-3"))

    def test_physical_stage_counts_fuel_and_pressure_for_both_best_variants(self):
        archive = {r["uid"]: r for r in json.loads(trade.ARCHIVE.read_bytes())["rows"]}
        evidence = json.loads((HERE/"k1_trade_evidence.json").read_text())
        with trade.stages.alt.model.recup_lane._state():
            for name, saved in evidence["best_by_station_fuel"].items():
                d = saved["design"]
                if d["GG"] != 2:
                    continue
                with self.subTest(case=name):
                    parent = archive[d["parent"]]
                    g = trade.genome(parent, 2, d["T41_C"], d["compressor_PR"], d["kUpt"])
                    self.assertEqual(g, saved["genome"])
                    actual = trade.stages.analyze(parent, 2, g, expected_npt=d["PT"])
                    self.assertTrue(actual["cycle"])
                    self.assertEqual(actual["cooling_flags"], [(True,True),(False,False)])
                    self.assertEqual((len(actual["gg"]), len(actual["pt"])), (2, d["PT"]))
                    self.assertEqual(actual["failed"], [])
                    self.assertEqual(actual["pt"][0]["p01"], actual["gg"][-1]["pout"]*actual["recovery"])
                    delta_pct = 100*(actual["pt"][-1]["pout"]/actual["target_pt"]-1)
                    self.assertAlmostEqual(delta_pct, d["exit_p_delta_pct"], places=5)
                    self.assertEqual(d["L1_rules"], len(actual["rules"]))
                    # Check annual gas using independent NIST enthalpy in MJ/kg; steam columns are rounded.
                    net = 5.67 * (11.43-360/d["eff_pct"]) - d["backup_t_h"]*2.34064/.90
                    self.assertAlmostEqual(net*36000, d["net_USD_y"], delta=125)
                    self.assertAlmostEqual(d["steam_t_h"]+d["backup_t_h"], 8)


if __name__ == "__main__":
    unittest.main()
