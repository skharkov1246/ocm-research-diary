"""Regress the archived stages, station selection, shaft speed and rule scopes."""
import csv
import io
from collections import Counter
from pathlib import Path

import pytest
import archive_aero as aero

HERE = Path(__file__).resolve().parent
PASSING = {'KV-3:014:00987079', 'KV-3:014:00909203'}


@pytest.fixture(scope='module')
def archive_rows():
    return {r['uid']: r for r in aero.archive()}


def test_all_records_reproduce(archive_rows):
    rows = list(archive_rows.values())
    assert len(rows) == 82
    assert all(r['status'] == 'evaluated' and not r['reason'] for r in rows)
    assert all(r['eff_replay_delta_pp'] == r['mass_replay_delta_t'] == r['life_replay_delta_h'] == 0 for r in rows)
    assert all(r['air_after_kg_s'] == 0 for r in rows)
    assert Counter(r['role'] for r in rows) == {'gg': 56, 'pt': 26}
    assert {r['uid'] for r in rows if r['six_pass']} == PASSING
    assert {r['uid'] for r in rows if r['native_pass']} == PASSING
    csv_output = io.StringIO()
    aero.write_csv(rows, csv_output)
    assert csv_output.getvalue() == (HERE / 'archive_aero.csv').read_text()


def test_three_commercial_points_against_independent_baseline(archive_rows):
    with (HERE / 'turb2_meanline_shortlist.csv').open() as stream:
        pts = list(csv.DictReader(stream))
    assert len(pts) == 3
    for p in pts:
        row = archive_rows[p['uid']]
        assert row['role'] == 'gg' and row['native_rule_count'] == 6
        assert row['six_failed'] == p['failed_level1_rules']
        for name in ('M2_hub', 'reaction_hub', 'H3_mm', 'H3_blocks_mm', 'p03_kPa', 'p03_blocks_kPa'):
            assert row[name] == float(p[name])


def test_local_stage_after_reheat_differs_from_global_stage(archive_rows):
    r = archive_rows['KV-3:008:00639917']
    assert (r['role'], r['stage'], r['stage_in_section'], r['section']) == ('gg', 2, 1, 'турбина после подогрева')
    assert r['rpm'] == r['gg_rpm'] == 12580
    assert r['mass_in_kg_s'] == pytest.approx(25.35030)
    assert r['T01_K'] == pytest.approx(1123.450)


def test_direct_drive_returns_stage_one_cooling(archive_rows):
    r = archive_rows['KV-3:017:00966301']
    assert (r['drive'], r['stage_in_section'], r['n_PT']) == ('прямой', 2, 0)
    assert r['rpm'] == r['gg_rpm'] == 14950
    assert r['mass_in_kg_s'] == pytest.approx(20.3588881013 * 1.0586540563, abs=1.e-5)


def test_power_turbine_has_own_shaft_and_rule_set(archive_rows):
    r = archive_rows['KV-3:007:00924263']
    assert (r['role'], r['section'], r['stage_in_section'], r['n_PT']) == ('pt', 'силовая турбина', 2, 2)
    assert r['rpm'] == 14950 and round(r['gg_rpm']) == 20385
    assert r['native_rule_count'] == 4 and r['native_failed'] == 'ptRh_2'
    assert r['mass_in_kg_s'] == pytest.approx(20.94648)
    assert r['six_failed'] == 'tRh_2'


def test_every_power_stage_for_two_candidates(archive_rows):
    expanded = aero.power_stages(list(archive_rows.values()))
    assert {(r['uid'], r['stage']) for r in expanded} == {(uid, i) for uid in PASSING for i in (1, 2)}
    assert all(r['role'] == 'pt' and r['rpm'] == 14950 and r['native_rule_count'] == 4 for r in expanded)
    for r in expanded:
        if r['stage'] == 2:
            assert r == archive_rows[r['uid']]
        else:
            assert r['T01_K'] > archive_rows[r['uid']]['T01_K'] and r['p01_kPa'] > archive_rows[r['uid']]['p01_kPa']
    csv_output = io.StringIO()
    aero.write_csv(expanded, csv_output)
    assert csv_output.getvalue() == (HERE / 'archive_aero_pt.csv').read_text()


def test_no_axial_station_is_not_recorded_as_a_pass():
    with pytest.raises(aero.Inapplicable, match='not_axial'):
        aero.select_stage({'rotors': 2}, {}, {}, {'pt': None}, [])
