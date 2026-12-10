import io
import json
from pathlib import Path

import pytest

import gg_site_profile
from gg_site_profile import FIELDS, HERE, PUBLISHED_STEAM, calculate, reference, site_steam


def series(*rows):
    return io.StringIO(",".join(FIELDS) + "\n" + "\n".join(rows))


def test_hourly_savings_both_models_and_excluded_hours():
    source = json.loads((HERE / "gg_fixed_geometry.json").read_bytes())["local_section_match"]
    result = calculate(series("2026-01-01T00:00Z,nominal,8,6,9","2026-01-01T01:00Z,nominal,12,6,9",
                              "2026-01-01T03:00Z,offdesign,,,","2026-01-01T04:00Z,stopped,,,",
                              "2026-01-01T05:00Z,nominal,8,6,1.55"))
    assert (result["missing_hours_within_span"], result["offdesign_hours"], result["stopped_hours"]) == (1, 1, 1)
    assert result["common_comparable_hours"] == 2
    for name, counts in (("calibrated_design", (3, 0)), ("raw_fixed_power", (2, 1))):
        t = result["models"][name]
        assert (t["comparable_hours"], t["insufficient_boiler_hours"]) == counts
        expected = ((counts[0]-1)*source[name]["station_fuel_saving_8_USD_y"] + source[name]["station_fuel_saving_12_USD_y"])/6000
        assert t["fuel_saved_USD_comparable_hours"] == pytest.approx(expected, abs=.0001)
        common = (source[name]["station_fuel_saving_8_USD_y"] + source[name]["station_fuel_saving_12_USD_y"]) / 6000
        assert t["fuel_saved_USD_common_hours"] == pytest.approx(common, abs=.0001)


def test_one_hour_above_both_capacities_and_zero_fuel_price():
    rows = ("2024-02-29T04:00+00:00,nominal,20,0,50", "2024-02-29T05:00+00:00,nominal,24,0,50")
    both = calculate(series(*rows))
    one = calculate(series(rows[0]))
    for name, t in both["models"].items():
        assert t["fuel_saved_USD_comparable_hours"] == 0
        assert t["fuel_saved_GJ_comparable_hours"] == pytest.approx(2*one["models"][name]["fuel_saved_GJ_comparable_hours"], abs=2e-6)


@pytest.mark.parametrize("record", ["2026-01-01T00:30Z,nominal,8,6,1", "2026-01-01T00:00,nominal,8,6,1",
    "2026-01-01T00:00Z,nominal,-1,6,2", "2026-01-01T00:00Z,nominal,8,6,inf",
    "2026-01-01T00:00Z,nominal,8,6,","2026-01-01T00:00Z,unknown,8,6,2"])
def test_invalid_observations(record):
    with pytest.raises(ValueError, match="Строка 2"):
        calculate(series(record))


def test_duplicate_utc_and_template_headers():
    assert Path(__file__).with_name("hourly_site_template.csv").read_text().strip() == ",".join(FIELDS)
    with pytest.raises(ValueError, match="Строка 3"):
        calculate(series("2026-01-01T01:00Z,stopped,,,", "2026-01-01T01:00+00:00,nominal,8,6,9"))


def test_site_steam_recomputes_published_basis_and_marks_other_conditions():
    design = json.loads((HERE / "gg_fixed_geometry.json").read_bytes())
    ref, steam = site_steam(design, **PUBLISHED_STEAM)
    stored = reference()
    for key, tolerance in (("capacity", 1e-6), ("fuel", 1e-7), ("power", 0), ("enthalpy", 1e-8)):
        assert ref[key] == pytest.approx(stored[key], abs=tolerance)
    for name, capacity in steam.items():
        assert capacity == pytest.approx(design["local_section_match"][name]["steam_capacity_t_h"], abs=1e-9)
    rows = ("2026-01-01T00:00Z,nominal,8,6,9", "2026-01-01T01:00Z,nominal,12,6,9")
    published = calculate(series(*rows))
    assert "steam_basis" not in published
    assert calculate(series(*rows), pinch_k=15, feed_c=105, pressure_bar_abs=11.31325) == published
    site = calculate(series(*rows), pinch_k=10)
    assert site["steam_basis"]["pinch_k"] == 10
    for name, t in site["models"].items():
        assert t["fuel_saved_USD_comparable_hours"] > published["models"][name]["fuel_saved_USD_comparable_hours"]
    with pytest.raises(ValueError):
        calculate(series(*rows), pressure_bar_abs=0)


def test_fixed_geometry_with_site_steam_basis_is_refused(tmp_path, monkeypatch):
    # A gg_fixed_geometry.json written for a site steam basis must not feed the published-basis balance.
    design = json.loads((HERE / "gg_fixed_geometry.json").read_bytes())
    assert "steam_basis" not in design
    (tmp_path / "gg_fixed_geometry.json").write_text(json.dumps(dict(design, steam_basis=dict(pinch_k=10))))
    monkeypatch.setattr(gg_site_profile, "HERE", tmp_path)
    with pytest.raises(ValueError, match="steam_basis"):
        calculate(series("2026-01-01T00:00Z,nominal,8,6,9"))
