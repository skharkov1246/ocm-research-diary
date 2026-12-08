import csv
from pathlib import Path

import pytest

from archive_aero_gg import UIDS, results


@pytest.fixture(scope='module')
def fresh():
    return {r['uid']: r for r in results()}


@pytest.mark.parametrize('uid,mass,coolant,rpm,mh,rh', [
    (UIDS[0], 19.459586, 1.144907, 21491.695, 1.41338, -0.24013),
    (UIDS[1], 19.628417, 1.154780, 21549.958, 1.41272, -0.23708),
])
def test_gg_clean_rotor_boundary(fresh, uid, mass, coolant, rpm, mh, rh):
    r = fresh[uid]
    assert r['gg_stages'] == r['gg_stage'] == 1
    assert r['gg_rpm'] == pytest.approx(rpm, abs=.002) and r['pt_rpm'] == 14950
    assert r['mass_rotor_in_kg_s'] == pytest.approx(mass, abs=1.e-6)
    assert r['coolant_kg_s'] == pytest.approx(coolant, abs=1.e-6)
    assert r['mass_mixed_kg_s'] == pytest.approx(mass+coolant, abs=2.e-6)
    assert r['T0_mixed_K'] < r['T03_pre_K'] and r['p0_pt_in_cycle_kPa'] < r['p03_pre_cycle_kPa']
    assert r['H3_blocks_with_air_mm'] / r['H3_pre_blocks_same_mass_mm'] == pytest.approx(1+coolant/mass, abs=3.e-6)
    assert r['rules_count'] == 6 and r['pre_discharge_pass'] == 0
    assert r['failed_rules'] == 'tM2h_1|tRh_1'
    assert r['M2_hub'] == pytest.approx(mh, abs=1.e-5) and r['reaction_hub'] == pytest.approx(rh, abs=1.e-5)


def test_archived_csv_reproduces(fresh):
    with Path(__file__).with_name('archive_aero_gg.csv').open(encoding='utf-8') as file:
        archived = list(csv.DictReader(file))
    assert [{k: str(v) for k, v in row.items()} for row in fresh.values()] == archived
