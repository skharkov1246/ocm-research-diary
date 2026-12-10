"""The operator brief reads only the published steam basis of gg_fixed_geometry.json."""
import json

import pytest

import operator_pdf as op


def test_fixed_geometry_refuses_site_steam_basis(tmp_path):
    published = json.loads((op.HERE / "gg_fixed_geometry.json").read_bytes())
    assert "steam_basis" not in published
    assert op.fixed_geometry() == published
    site = tmp_path / "gg_fixed_geometry.json"
    site.write_text(json.dumps(dict(published, steam_basis=dict(pinch_k=10))))
    with pytest.raises(ValueError, match="steam basis"):
        op.fixed_geometry(site)


def test_draw_goes_through_the_guard(monkeypatch):
    pdf = op.HERE / "KV-3-operator.pdf"
    before = pdf.read_bytes()

    def refuse(path=None):
        raise ValueError("gg_fixed_geometry.json must hold the published steam basis")

    monkeypatch.setattr(op, "fixed_geometry", refuse)
    with pytest.raises(ValueError, match="steam basis"):
        op.draw()
    assert pdf.read_bytes() == before
