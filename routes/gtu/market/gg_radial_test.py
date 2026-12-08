"""Check conservation, the analytic bound, the conditional outlet and both work thresholds."""
import numpy as np
import pytest
from gg_radial import barrier, cases, evaluate, given_tip, nozzle, ring, work_threshold


@pytest.fixture(scope='module', params=[0, 1])
def case(request):
    return list(cases())[request.param]


def test_free_vortex_reproduces_baseline_after_integrating_mass(case):
    r = evaluate(case, -1)
    assert r['status'] == 'conditional_exit_closed'
    assert abs(r['M2_hub'] - case['Mref']) < .0001
    assert abs(r['ca2_hub'] - case['cx']) < .2
    assert r['ca2_hub'] == r['ca2_tip']
    assert r['ca3_hub'] == pytest.approx(r['ca3_tip'], abs=1.e-9)
    assert r['R_hub'] == pytest.approx(r['R_work_hub'], abs=1.e-9)
    assert r['R_hub'] < 0 and not np.isclose(r['R_hub'], case['Rref'])
    assert max(map(abs, [r['mass_rel'], r['work_rel'], r['area3_rel']])) < 1.e-8


def test_radial_momentum_and_work_at_intermediate_exponent(case):
    args = ring(case, -.5, 96)
    r, *_ = args
    s, _ = nozzle(case,-.5,args)
    # Numerical dp/dr on the two walls is not used to close the interior.
    gradient = np.gradient(s['p'], r, edge_order=2)
    balance = s['p']/(case['g'].R*s['t'])*s['ct']**2/r
    assert np.max(np.abs(gradient[2:-2]/balance[2:-2]-1)) < .002
    assert np.all(s['cx'] > 0) and s['cx'][0] > s['cx'][-1]
    assert np.dot(s['dm'], s['w']) == pytest.approx(case['w']*case['m'], rel=1.e-8)
    fine = evaluate(case,-.5,160)
    coarse = evaluate(case,-.5,48)
    assert abs(fine['R_hub']-coarse['R_hub']) < 1.e-5
    assert abs(fine['M2_hub']-coarse['M2_hub']) < 1.e-5
    assert abs(fine['h03_mass_err_J_kg']) < .001 and fine['area3_rel'] == pytest.approx(0, abs=1.e-8)
    assert max(fine['Rhub_p03_low'],fine['Rhub_p03_high']) < 0


def test_flat_swirl_and_necessary_bound(case):
    b = barrier(case)
    assert b['hub_M_bound'] > 1.24
    assert b['rpm_min'] > case['rpm'] and b['work_max_kJ_kg'] < case['w']/1000
    lim = barrier(dict(case,w=b['work_max_kJ_kg']*1000))
    assert lim['hub_M_bound'] == pytest.approx(1.20)
    r = evaluate(case,0)
    assert r['status'] == 'no_low_axial_branch' and r['mass_at_nearzero_ca_tip'] > case['m']
    assert 'M2_hub' not in r and 'R_hub' not in r
    for n in (-1, -.8, -.5, -.2, 0):
        a = ring(case,n,48)
        state = given_tip(case,n,a,100.)
        mach = np.sqrt(state['v2'][0])/case['g'].sound(state['t'][0])
        assert mach >= b['hub_M_bound']


@pytest.mark.parametrize('n', [-1., -.825])
def test_work_thresholds_are_distinct(case,n):
    m = work_threshold(case,n,'hub_M_1.20',48)
    r = work_threshold(case,n,'conditional_hub_R_zero',48)
    assert m['M2_hub'] == pytest.approx(1.2) and m['R_hub'] < -.02
    assert r['R_hub'] == pytest.approx(0, abs=1.e-8) and r['M2_hub'] < 1.17
    assert m['fraction'] > r['fraction'] and 13 < r['reduction_pct'] < 15
    assert r['lost_gg_shaft_power_MW'] == pytest.approx(.99*r['lost_gg_hot_power_MW'])
