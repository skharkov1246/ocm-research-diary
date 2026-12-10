import csv
import hashlib
import json
from pathlib import Path
import unittest

import gg_redesign as study


class PhysicalCompressorStudyTest(unittest.TestCase):
    def test_selected_genomes_replay_archive_and_both_physical_shafts(self):
        here = Path(__file__).parent
        data = json.loads((here/"gg_redesign_genomes.json").read_text())
        with (here/"gg_redesign.csv").open() as source:
            results = {r["role"]:r for r in csv.DictReader(source)}
        parents = {r["uid"]:r for r in json.loads(study.stages.alt.model.ARCHIVE.read_bytes())["rows"]}
        ref, = (r for r in json.loads(study.steam.FLEET.read_bytes())["records"] if r["variant"]=="GS")
        props = study.steam.steam_properties(study.steam.PRESSURE_BAR, 105, 5)
        with study.stages.alt.model.recup_lane._state():
            for role,item in data["selected"].items():
                with self.subTest(role=role):
                    g = study.physical_genome(parents[item["parent"]],item["spec"])
                    self.assertEqual(g,item["g"])
                    self.assertEqual(hashlib.sha256(json.dumps(g,separators=(",",":")).encode()).hexdigest(),item["sha256"])
                    r = study.assess(parents[item["parent"]],item["spec"],props,ref)["result"]
                    self.assertEqual((r["GG"],r["PT"],r["L1_count"]), (1,2,19))
                    self.assertAlmostEqual(r["steam_t_h"]+r["backup_t_h"],8)
                    self.assertAlmostEqual(r["saving_USD_y"],float(results[role]["saving_USD_y"]), places=5)
                    if role.startswith("parent_"):
                        self.assertEqual(g, parents[item["parent"]]["g"])
                    else:
                        self.assertGreaterEqual(r["life_h"],25000)
                        self.assertTrue(r["side_30mm_pass"])
                        self.assertEqual(r["L1_failed"],"")
                        self.assertGreater(r["exhaust_L1_kPa"],r["exhaust_target_kPa"])
                    if role=="unload14":
                        self.assertGreater(float(results[role]["reduction_pct"]),14)


if __name__ == "__main__":
    unittest.main()
