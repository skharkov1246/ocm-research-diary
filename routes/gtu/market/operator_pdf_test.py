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


def test_page4_names_every_l1v35_failure():
    check = json.loads((op.HERE / "gg_l1v35_check.json").read_bytes())
    fixed = op.fixed_geometry()
    text = op.l1v35_text(check, fixed).replace("\u00a0", " ")
    fails = {code.split(":", 1)[1] for code in check["l1v35_fails"]}
    assert fails == {"creep_pt", "disc_t"}
    disc = check["forms"]["calibrated"]["discs"]["gg"]
    assert "лопатка PT1" in text and "диск турбины ГГ" in text and op.num(disc["ratio"], 2) in text
    assert "если 80 % этого напора теряется" in text and "по тому же правилу" not in text
    assert "предварительно" in text
    # The rework list before the pilot follows l1v35_fails (in code order) and then the combustor targets.
    assert "До пилота нужны доработка лопатки PT1, диска ГГ и камеры, предел площадки и измерения." in text
    only_disc = dict(check, l1v35_fails=[c for c in check["l1v35_fails"] if c.endswith(":disc_t")])
    assert "нужны доработка диска ГГ и камеры, предел" in op.l1v35_text(only_disc, fixed).replace(" ", " ")
    no_combustor = dict(check, combustor_fails=[])
    assert "нужны доработка лопатки PT1 и диска ГГ, предел" in op.l1v35_text(no_combustor, fixed).replace(" ", " ")
    # A failing rule the page has no words for, or a fixed form failing a rule the calibrated form passes, stops the build.
    for extra in ("calibrated:blade_t", "raw_fixed_power:disc_pt"):
        with pytest.raises(ValueError, match="names"):
            op.l1v35_text(dict(check, l1v35_fails=check["l1v35_fails"] + [extra]), fixed)


def test_page4_text_stays_in_its_box(monkeypatch):
    # The published text ends inside the box; one line more stops the build before the file is written.
    check = json.loads((op.HERE / "gg_l1v35_check.json").read_bytes())
    lines = op.glued(op.l1v35_text(check, op.fixed_geometry()), 10.5, 718)
    assert 424 + 14.5 * (len(lines) - 1) <= 386 + 146 - 4
    pdf = op.HERE / "KV-3-operator.pdf"
    before = pdf.read_bytes()
    monkeypatch.setattr(op, "l1v35_text", lambda check, fixed: " ".join(["слово"] * 200))
    with pytest.raises(ValueError, match="runs out of its box"):
        op.draw()
    assert pdf.read_bytes() == before


def test_ref_accepts_branch_names_with_slash(monkeypatch):
    # Refs are checked before anything is drawn; a valid one reaches the first data read (refused here on purpose).
    def stop(path=None):
        raise RuntimeError("reached drawing")
    monkeypatch.setattr(op, "fixed_geometry", stop)
    monkeypatch.setattr(op, "Brief", lambda: (_ for _ in ()).throw(RuntimeError("reached drawing")))
    for ref in ("main", "claude/lucid-allen-yvps5d", "d53bcc472a494e12f6a34dc4a9e457b3b83cd575", "v1.2"):
        with pytest.raises(RuntimeError, match="reached drawing"):
            op.draw(ref)
    for ref in ("", "a b", "a?b", "a#b", "/main", "main/", "a//b", "a/../b", ".hidden", "a/.b", "x.lock", "ref."):
        with pytest.raises(ValueError, match="ref must be"):
            op.draw(ref)
