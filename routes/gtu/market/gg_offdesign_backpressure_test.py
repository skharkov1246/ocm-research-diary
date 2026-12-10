import math
import unittest
from unittest.mock import patch

import gg_offdesign_backpressure as study


class FixedGeometryTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.design, cls.rows = study.run()

    def test_ic_and_frozen_throats_replay_the_actual_iso_station(self):
        d = self.design
        ch = d['design_chain']
        self.assertAlmostEqual(ch['stages'][1]['T2']-ch['stages'][2]['T1'],70.384,places=2)
        self.assertAlmostEqual(d['cc']['A_th'],.02784817,places=7)
        self.assertAlmostEqual(d['cc']['A_thd'],.01438825,places=7)
        for g, s in zip(d['sections'], ch['sections'], strict=True):
            target = study.od.capacity(d['air']*s['m'],s['T_in'],s['p_in'],s['p_in']/s['p_out'])
            self.assertAlmostEqual(g['K'],target,places=12)
        for r in self.rows:
            if r['added_kPa']==0:
                self.assertAlmostEqual(r['T41_C'],1054.2,places=3)
                self.assertAlmostEqual(r['eff_el_pct'],35.487474,places=5)

    def test_pressure_boundary_and_three_distinct_governors(self):
        d=self.design
        for row in self.rows:
            self.assertAlmostEqual(row['pt_rpm'],14950,places=6)
            self.assertAlmostEqual(row['PT_exit_kPa'],row['downstream_kPa']*1.035,places=6)
            self.assertLess(max(abs(row[k]) for k in ('capacity_err_gg','capacity_err_pt')),2.e-6)
            self.assertFalse(row['compressor_stall'])
            self.assertFalse(row['surge_at_map_edge'])
            self.assertGreater(row['surge_margin'],study.od.SM_MIN)
        far={r['control']:r for r in self.rows if r['added_kPa']==5}
        self.assertAlmostEqual(far['fixed']['P_el_MW'],5.35394,places=4)
        self.assertAlmostEqual(far['governed']['P_el_MW'],d['shaft_w']*d['k_el']/1e6,places=5)
        self.assertAlmostEqual(far['fixed_both_rpm']['gg_rpm'],d['n'],places=4)
        self.assertGreater(far['governed']['T41_C']-d['spec']['t41'],17)

    def test_solving_another_point_never_resizes_the_wheel_or_turbine(self):
        d=self.design
        with patch.object(study.match.alt.model.ml,'cc_stage',side_effect=AssertionError('wheel resized')), \
             patch.object(study.match.alt.model.ml,'ax_turbine',side_effect=AssertionError('turbine resized')):
            _,row=study.point(d,1.,'governed')
            sm=study.surge_line(d,row)
        self.assertTrue(math.isclose(row['impeller_throat_ratio'],0.96325906,rel_tol=1.e-5))
        self.assertTrue(math.isclose(sm['surge_margin'],.38340087,rel_tol=1.e-4))
