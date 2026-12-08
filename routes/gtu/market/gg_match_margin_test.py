import hashlib
import json
import unittest

import gg_match_margin as margin


class MinimaxTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((margin.MARKET/'gg_match_margin.json').read_bytes())

    def test_ranking_checks_all_hubs_gates_and_economic_boundaries(self):
        rows = self.data['cases']
        self.assertEqual(len(rows), len({r['sha256'] for r in rows}))
        for case in rows:
            if not case['models']:
                self.assertFalse(case['passes'])
                continue
            minimum = min(station[reading] for row in case['models'].values()
                          for station in row['stages'].values() for reading in ('native_R', 'continuity_R'))
            self.assertEqual(case['min_R'], minimum)
            if case['passes']:
                for r in case['models'].values():
                    self.assertEqual((r['hard_count'],r['L1_count']),(38,19))
                    self.assertEqual((r['hard'],r['native_L1'],r['continuity_L1']),('pass','pass','pass'))
                    self.assertGreater(r['saving'], 0)
        top = max((x for x in rows if x['passes']), key=lambda q:q['min_R'])
        self.assertEqual(top['id'],self.data['winner']['id'])

    def test_replay_winner_from_published_genome(self):
        w = self.data['winner']
        self.assertEqual(hashlib.sha256(json.dumps(w['g'],separators=(',',':')).encode()).hexdigest(), w['sha256'])
        with margin.match.alt.model.recup_lane._state():
            row=margin.examine(w['label'],w)
        self.assertEqual(row['id'], 'GG1-012659d80533')
        for kind, calc in row['models'].items():
            archived=w['models'][kind]
            self.assertAlmostEqual(calc['eff_el'],archived['eff_el'],places=6)
            self.assertAlmostEqual(calc['saving'],archived['saving'],places=3)
            self.assertAlmostEqual(calc['saved_12_usd_y'],archived['saved_12_usd_y'],places=3)
            self.assertLess(calc['saved_12_usd_y'],0)
            self.assertGreater(calc['worst_R'],0.035)
            self.assertGreater(calc['hottest_life_constraint']['thermal_margin_K'],17)

    def test_only_one_gene_changes_and_casing_duplicate_is_removed(self):
        with margin.match.alt.model.recup_lane._state():
            seeds,duplicates=margin.representatives()
            self.assertEqual(duplicates,{'079-pi7.9521':'min_pressure'})
            seed=dict(seeds)['max_gg_reaction']
            trial=margin.new_speed(seed,.965)
        self.assertEqual(trial['sha256'],self.data['winner']['sha256'])
        self.assertEqual([i for i,(left,right) in enumerate(zip(seed['g'],trial['g'])) if left!=right],
                         [margin.match.alt.ps.GI['kUpt']])
