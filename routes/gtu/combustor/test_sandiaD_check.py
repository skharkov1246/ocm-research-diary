"""Тесты sandiaD_check.py на придуманных данных (FIXTURE): каждый критерий ловится у порога с обеих сторон.

Все профили, составы и файлы здесь выдуманы (имена FIXTURE_*), к Sandia D и TNF отношения не имеют.
Пороги в тестах берутся из разобранного текста критериев (и придуманного, и настоящего jobs_calib.json),
поэтому тесты проверяют логику сверки, а не конкретные числа.

Запуск: python -m pytest -q routes/gtu/combustor/test_sandiaD_check.py   (несколько секунд)
"""
import hashlib
import json
import math
import os
import struct
import sys
import zipfile
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sandiaD_check as S  # noqa: E402

JOBS = Path(os.environ.get("SANDIAD_JOBS", HERE / "jobs_calib.json"))
# sha256 сути criteria.sandiaD (stations, pass_if, then) на момент прогона 20261203T221510Z-fdab; та же сумма
# у коммита fa60b23 от 15.11.2026 — критерии записаны до прогона. Менять задним числом нельзя.
CRITERIA_CORE_SHA256 = "269a6d6cc1e3c094f97c46ec527127f7cab0d751ec97d45dc70b97ae8f30e7a6"

# ---------------------------------------------------------------------------------- придуманные критерии
FIXTURE_CRIT = {
    "stations": "ось и радиальные профили z/D = 7,5; 15; 30; 45; 60; 75 (FIXTURE)",
    "pass_if": [
        "T на оси: положение максимума в пределах ±12 % по z/D, величина максимума ±80 K",
        "радиальные профили T и доли смешения на z/D = 15, 30, 45: СКО отклонения ≤ 8 % максимума профиля",
        "CO: максимум профиля в пределах множителя 1,8",
        "NO на z/D = 30-60: в пределах множителя 2,5 (FIXTURE)",
    ],
    "then": "FIXTURE",
}


def _crit_sources():
    out = [("fixture", FIXTURE_CRIT)]
    if JOBS.exists():
        out.append(("jobs_calib", json.loads(JOBS.read_text(encoding="utf-8"))["criteria"]["sandiaD"]))
    return out


@pytest.fixture(params=_crit_sources(), ids=lambda p: p[0])
def crit(request):
    return S.parse_criteria(request.param[1])


# ---------------------------------------------------------------------------------- придуманный «эксперимент»
FIXTURE_D = 0.008          # м, придуманный диаметр
FIXTURE_ZMAX = 0.55        # м, конец придуманной области: x/d ≤ 68,75; станция 75 вне области
FIXTURE_AXIS_XD = np.arange(1.0, 81.0, 1.0)
FIXTURE_R_D = np.array([-0.6, -0.3, 0.0, 0.3, 0.3, 0.6, 1.0, 1.4, 1.8, 2.4, 3.0, 4.0])
FIXTURE_STATIONS = [7.5, 15.0, 30.0, 45.0, 60.0, 75.0]
SPIKE_R = 1.4


def _g(x, c, w):
    return np.exp(-((x - c) / w) ** 2)


def f_axis(var, x):
    return {"T": 300.0 + 1600.0 * _g(x, 45.0, 14.0), "F": 1.0 / (1.0 + np.exp((x - 40.0) / 10.0)),
            "CO": 0.04 * _g(x, 38.0, 9.0), "NO": 5e-5 * _g(x, 50.0, 15.0)}[var]


def f_radial(var, r, z):
    r0, w = 1.0 + 0.01 * z, 0.8 + 0.03 * z
    return {"T": 300.0 + 1400.0 * _g(r, r0, w), "F": f_axis("F", z) * _g(r, 0.0, 0.6 + 0.03 * z),
            "CO": 0.03 * (1 + 0.01 * z) * _g(r, r0, w), "NO": 4e-5 * _g(r, r0, w)}[var]


def _table(cols: dict, axial: bool) -> dict:
    t = {("x/d" if axial else "r/d"): cols.pop("coord")}
    t.update({"T(K)": cols["T"], "F": cols["F"], "YCOLIF": cols["CO"], "YCO": 2.5 * cols["CO"], "YNO": cols["NO"]})
    return t


def fixture_exp() -> dict:
    exp = {"axis": _table({"coord": FIXTURE_AXIS_XD, **{v: f_axis(v, FIXTURE_AXIS_XD) for v in S.EXP_COL}}, True)}
    for z in FIXTURE_STATIONS:
        exp[z] = _table({"coord": FIXTURE_R_D, **{v: f_radial(v, np.abs(FIXTURE_R_D), z) for v in S.EXP_COL}}, False)
    return exp


class FixtureModel:
    """Придуманный «расчёт»: те же функции + мутации. r < 0 не принимает (свёртку по |r| делает проверка)."""

    def __init__(self, **mut):
        self.m = mut

    def __call__(self, var, r, z):
        r, z = np.asarray(r, float), np.asarray(z, float)
        if np.any(r < 0):
            return np.full(r.shape, np.nan)
        x = z / FIXTURE_D
        if np.all(r == 0) and np.unique(z).size > 1:                     # ось
            s = self.m.get("axis_T_stretch", 0.0) if var == "T" else 0.0
            v = f_axis(var, x / (1.0 + s))
            if var == "T":
                v = v + self.m.get("axis_T_add", 0.0) * _g(x / (1.0 + s), 45.0, 14.0)
            k, lo, hi = self.m.get("axis_scale", {}).get(var, (1.0, -1e9, 1e9))
            v = np.where((x >= lo) & (x <= hi), v * k, v)
        else:
            st = round(float(z[0]) / FIXTURE_D, 6)
            rd = r / FIXTURE_D
            v = f_radial(var, rd, st) * self.m.get("scale", {}).get((st, var), 1.0)
            v = v + self.m.get("add", {}).get((st, var), 0.0)
            sp = self.m.get("spike", {}).get((st, var))
            if sp:
                v = v + np.where(np.abs(rd - SPIKE_R) < 1e-9, sp, 0.0)
        return np.where(z <= FIXTURE_ZMAX, v, np.nan)


def ev(crit, **mut):
    return S.evaluate(crit, fixture_exp(), FixtureModel(**mut), FIXTURE_D)


def by_id(res, cid):
    return next(r for r in res["criteria"] if r["id"] == cid)


def item(res, cid, contains):
    return next(i for i in by_id(res, cid)["items"] if contains in i["what"])


# ---------------------------------------------------------------------------------- разбор критериев
def test_parse_fixture_numbers():
    c = S.parse_criteria(FIXTURE_CRIT)
    assert c["stations"] == [7.5, 15.0, 30.0, 45.0, 60.0, 75.0]
    assert c["axis_T"]["pos_tol_rel"] == pytest.approx(0.12) and c["axis_T"]["T_tol_K"] == 80.0
    assert c["radial_TF"]["stations"] == [15.0, 30.0, 45.0]
    assert c["radial_TF"]["rms_tol_rel"] == pytest.approx(0.08)
    assert c["CO_max"]["factor"] == pytest.approx(1.8)
    assert c["NO"]["zD_range"] == [30.0, 60.0] and c["NO"]["factor"] == pytest.approx(2.5)


def test_parse_follows_text():
    alt = json.loads(json.dumps(FIXTURE_CRIT))
    alt["pass_if"][1] = "радиальные профили T и доли смешения на z/D = 15, 45: СКО отклонения ≤ 5 % максимума профиля"
    alt["pass_if"][3] = "NO на z/D = 15–45: в пределах множителя 4"
    c = S.parse_criteria(alt)
    assert c["radial_TF"]["stations"] == [15.0, 45.0] and c["radial_TF"]["rms_tol_rel"] == pytest.approx(0.05)
    assert c["NO"]["zD_range"] == [15.0, 45.0] and c["NO"]["factor"] == 4.0


@pytest.mark.parametrize("bad", [
    lambda p: p[:3],                                                     # критерий пропал
    lambda p: p + ["H2: что-то ещё FIXTURE"],                            # неизвестный критерий
    lambda p: [p[0].replace("±80 K", "±K")] + p[1:],                     # нет числа
    lambda p: p[:2] + ["CO: максимум профиля в пределах FIXTURE"] + p[3:],
])
def test_parse_rejects(bad):
    alt = json.loads(json.dumps(FIXTURE_CRIT))
    alt["pass_if"] = bad(alt["pass_if"])
    with pytest.raises(S.CriteriaError):
        S.parse_criteria(alt)


@pytest.mark.skipif(not JOBS.exists(), reason="нет jobs_calib.json")
def test_real_criteria_parse_and_frozen():
    craw = json.loads(JOBS.read_text(encoding="utf-8"))["criteria"]["sandiaD"]
    c = S.parse_criteria(craw)
    assert {"axis_T", "radial_TF", "CO_max", "NO", "stations"} <= set(c)
    assert craw.get("before_run") is True
    assert S.criteria_core_sha256(craw) == CRITERIA_CORE_SHA256, "criteria.sandiaD изменены после прогона"


# ---------------------------------------------------------------------------------- сверка: тождество
def test_identity_passes(crit):
    res = ev(crit)
    assert res["verdict"] == S.VERDICT_PASS, res["failed"]
    co75 = item(res, "CO_max", "z/D 75")
    assert co75["comparable"] is False and co75["pass"] is None     # станция вне придуманной области
    ax = by_id(res, "axis_T")
    assert ax["points_outside_domain"] == int((FIXTURE_AXIS_XD * FIXTURE_D > FIXTURE_ZMAX).sum())


def test_radial_uses_all_points_folded(crit):
    res = ev(crit)
    for it in by_id(res, "radial_TF")["items"]:
        assert it["points"] == len(FIXTURE_R_D)                      # r < 0 свёрнуты по |r|, не потеряны


# ---------------------------------------------------------------------------------- критерий 1: ось
@pytest.mark.parametrize("k,ok", [(0.8, True), (1.25, False), (-1.25, False)])
def test_axis_position(crit, k, ok):
    res = ev(crit, axis_T_stretch=k * crit["axis_T"]["pos_tol_rel"])
    assert item(res, "axis_T", "положение")["pass"] is ok
    assert item(res, "axis_T", "максимум T")["pass"] is True
    assert by_id(res, "axis_T")["pass"] is ok
    assert {r["id"] for r in res["criteria"] if not r["pass"]} == (set() if ok else {"axis_T"})


@pytest.mark.parametrize("k,ok", [(0.9, True), (1.1, False), (-1.1, False), (-0.9, True)])
def test_axis_T_magnitude(crit, k, ok):
    res = ev(crit, axis_T_add=k * crit["axis_T"]["T_tol_K"])
    assert item(res, "axis_T", "максимум T")["pass"] is ok
    assert item(res, "axis_T", "положение")["pass"] is True
    assert res["verdict"] == (S.VERDICT_PASS if ok else S.VERDICT_FAIL)


# ---------------------------------------------------------------------------------- критерий 2: радиальные T и F
def _emax(st, var):
    return float(np.max(f_radial(var, np.abs(FIXTURE_R_D), st)))


@pytest.mark.parametrize("var", ["T", "F"])
@pytest.mark.parametrize("k,ok", [(0.9, True), (1.1, False), (-1.1, False)])
def test_radial_offset_each_station(crit, var, k, ok):
    tol = crit["radial_TF"]["rms_tol_rel"]
    for st in crit["radial_TF"]["stations"]:
        res = ev(crit, add={(st, var): k * tol * _emax(st, var)})
        it = next(i for i in by_id(res, "radial_TF")["items"] if i["station_zD"] == st and i["var"] == var)
        assert it["pass"] is ok, (st, var, it)
        assert res["verdict"] == (S.VERDICT_PASS if ok else S.VERDICT_FAIL)
        assert set(res["failed"]) == (set() if ok else {"radial_TF"})


def test_radial_other_station_ignored(crit):
    others = [z for z in crit["stations"] if z not in crit["radial_TF"]["stations"]]
    add = {(z, v): 10.0 * _emax(z, v) for z in others for v in ("T", "F")}
    assert ev(crit, add=add)["verdict"] == S.VERDICT_PASS


def test_radial_is_rms_not_mean_abs(crit):
    """Отклонение в одной точке: среднее модуля ниже порога, СКО выше — должен не пройти."""
    st, tol = crit["radial_TF"]["stations"][0], crit["radial_TF"]["rms_tol_rel"]
    n = len(FIXTURE_R_D)
    d = 0.5 * n * tol * _emax(st, "T")              # mean|dev| = 0,5·порога, СКО = 0,5·√n·порога
    res = ev(crit, spike={(st, "T"): d})
    assert by_id(res, "radial_TF")["pass"] is False


def test_radial_is_rms_not_max_abs(crit):
    """Ровный сдвиг 0,8 порога и одна точка 1,6 порога: СКО ниже порога, наибольший модуль выше — проходит."""
    st, tol = crit["radial_TF"]["stations"][0], crit["radial_TF"]["rms_tol_rel"]
    thr = tol * _emax(st, "F")
    res = ev(crit, add={(st, "F"): 0.8 * thr}, spike={(st, "F"): 0.8 * thr})
    assert by_id(res, "radial_TF")["pass"] is True


# ---------------------------------------------------------------------------------- критерий 3: CO
@pytest.mark.parametrize("k,ok", [(0.9, True), (1.1, False)])
@pytest.mark.parametrize("up", [True, False])
def test_CO_factor_each_station(crit, k, ok, up):
    f = crit["CO_max"]["factor"]
    s = k * f if up else 1.0 / (k * f)
    for st in [z for z in crit["stations"] if z * FIXTURE_D <= FIXTURE_ZMAX]:
        res = ev(crit, scale={(st, "CO"): s})
        assert item(res, "CO_max", f"z/D {st:g}")["pass"] is ok, (st, s)
        assert set(res["failed"]) == (set() if ok else {"CO_max"})


def test_CO_axis_included(crit):
    f = crit["CO_max"]["factor"]
    res = ev(crit, axis_scale={"CO": (1.1 * f, -1e9, 1e9)})
    assert item(res, "CO_max", "ось")["pass"] is False and res["failed"] == ["CO_max"]


def test_CO_uses_LIF_column(crit):
    """В придуманной таблице YCO (Раман) = 2,5·YCOLIF; расчёт равен YCOLIF — сверка с YCO не прошла бы."""
    assert crit["CO_max"]["factor"] < 2.5
    assert by_id(ev(crit), "CO_max")["pass"] is True


# ---------------------------------------------------------------------------------- критерий 4: NO
def _no_stations(crit):
    lo, hi = crit["NO"]["zD_range"]
    return [z for z in crit["stations"] if lo <= z <= hi]


@pytest.mark.parametrize("k,ok", [(0.9, True), (1.1, False)])
@pytest.mark.parametrize("up", [True, False])
def test_NO_factor_in_range(crit, k, ok, up):
    f = crit["NO"]["factor"]
    s = k * f if up else 1.0 / (k * f)
    for st in _no_stations(crit):
        res = ev(crit, scale={(st, "NO"): s})
        assert item(res, "NO", f"z/D {st:g}")["pass"] is ok, (st, s)
        assert set(res["failed"]) == (set() if ok else {"NO"})


def test_NO_outside_range_ignored(crit):
    f = crit["NO"]["factor"]
    inside = set(_no_stations(crit))
    scale = {(z, "NO"): 3.0 * f for z in crit["stations"] if z not in inside}
    lo, hi = crit["NO"]["zD_range"]
    res = ev(crit, scale=scale, axis_scale={"NO": (100.0 * f, -1e9, lo - 1.0)})   # вне окна ось завышена так,
    assert by_id(res, "NO")["pass"] is True                                        # что без окна не прошла бы


def test_NO_axis_window(crit):
    f = crit["NO"]["factor"]
    lo, hi = crit["NO"]["zD_range"]
    res = ev(crit, axis_scale={"NO": (1.1 * f, lo, hi)})
    assert item(res, "NO", "на оси")["pass"] is False and res["failed"] == ["NO"]


# ---------------------------------------------------------------------------------- пакет
def test_package_verdict():
    P, F_, N = S.VERDICT_PASS, S.VERDICT_FAIL, S.VERDICT_NODATA_MODEL
    r = S.package_verdict({"FIXTURE_a": {"verdict": F_, "C1": 1.0}, "FIXTURE_b": {"verdict": P, "C1": 2.0,
                                                                                 "worst_exceedance": 0.5}})
    assert r["L1_allowed"] and r["C1_for_L1"] == 2.0 and r["case_for_L1"] == "FIXTURE_b"
    r = S.package_verdict({"FIXTURE_a": {"verdict": P, "C1": 1.0, "worst_exceedance": 0.9},
                           "FIXTURE_b": {"verdict": P, "C1": 2.0, "worst_exceedance": 0.4}})
    assert r["C1_for_L1"] == 2.0 and sorted(r["passing_cases"]) == ["FIXTURE_a", "FIXTURE_b"]
    r = S.package_verdict({"FIXTURE_a": {"verdict": F_, "C1": 1.0}, "FIXTURE_b": {"verdict": N, "C1": 2.0}})
    assert not r["L1_allowed"] and r["verdict"] == "L1 не разрешён" and r["cases_without_data"] == ["FIXTURE_b"]
    r = S.package_verdict({"FIXTURE_a": {"verdict": N}})
    assert not r["L1_allowed"] and r["verdict"] == S.VERDICT_UNDEF


# ---------------------------------------------------------------------------------- доля смешения
FIXTURE_SPDB = {
    "CH4": {"W": 16.043, "elements": {"C": 1, "H": 4}}, "O2": {"W": 31.998, "elements": {"O": 2}},
    "N2": {"W": 28.014, "elements": {"N": 2}}, "CO2": {"W": 44.009, "elements": {"C": 1, "O": 2}},
    "H2O": {"W": 18.015, "elements": {"H": 2, "O": 1}}, "CO": {"W": 28.010, "elements": {"C": 1, "O": 1}},
}
FIXTURE_FUEL = {"CH4": 0.2, "O2": 0.18, "N2": 0.62}
FIXTURE_AIR = {"O2": 0.233, "N2": 0.767}


def _mix(a, b, f):
    keys = set(a) | set(b)
    return {k: f * a.get(k, 0.0) + (1 - f) * b.get(k, 0.0) for k in keys}


def _burn(Y):
    """Полное сгорание CH4 + 2 O2 -> CO2 + 2 H2O по массе (O2 в избытке)."""
    W = {k: v["W"] for k, v in FIXTURE_SPDB.items()}
    n = Y["CH4"] / W["CH4"]
    out = dict(Y)
    out["CH4"] = 0.0
    out["O2"] = Y["O2"] - 2 * n * W["O2"]
    out["CO2"] = out.get("CO2", 0.0) + n * W["CO2"]
    out["H2O"] = out.get("H2O", 0.0) + 2 * n * W["H2O"]
    assert out["O2"] > 0
    return out


@pytest.mark.parametrize("with_O", [True, False])
def test_bilger_streams_mixing_and_reaction(with_O):
    b = S.Bilger(FIXTURE_FUEL, FIXTURE_AIR, FIXTURE_SPDB, with_O=with_O)
    assert b(FIXTURE_FUEL) == pytest.approx(1.0, abs=1e-12)
    assert b(FIXTURE_AIR) == pytest.approx(0.0, abs=1e-12)
    m = _mix(FIXTURE_FUEL, FIXTURE_AIR, 0.1)                          # бедная смесь: O2 хватает на сгорание
    assert b(m) == pytest.approx(0.1, abs=1e-12)
    assert b(_burn(m)) == pytest.approx(0.1, abs=1e-12)              # F сохраняется при реакции


def test_bilger_third_stream_by_hand():
    """Третий поток (как пилот) — значение по формуле Бильгера, посчитанное здесь вручную."""
    third = {"CO2": 0.11, "H2O": 0.09, "CO": 0.004, "O2": 0.056, "N2": 0.74}
    WC, WH, WO = S.ATOMIC_W["C"], S.ATOMIC_W["H"], S.ATOMIC_W["O"]

    def Z(Y):
        zc = sum(Y.get(s, 0) * FIXTURE_SPDB[s]["elements"].get("C", 0) * WC / FIXTURE_SPDB[s]["W"] for s in Y)
        zh = sum(Y.get(s, 0) * FIXTURE_SPDB[s]["elements"].get("H", 0) * WH / FIXTURE_SPDB[s]["W"] for s in Y)
        zo = sum(Y.get(s, 0) * FIXTURE_SPDB[s]["elements"].get("O", 0) * WO / FIXTURE_SPDB[s]["W"] for s in Y)
        return zc, zh, zo

    def beta(Y):
        zc, zh, zo = Z(Y)
        return 2 * zc / WC + zh / (2 * WH) - zo / WO

    expect = (beta(third) - beta(FIXTURE_AIR)) / (beta(FIXTURE_FUEL) - beta(FIXTURE_AIR))
    assert S.Bilger(FIXTURE_FUEL, FIXTURE_AIR, FIXTURE_SPDB)(third) == pytest.approx(expect, rel=1e-12)
    zc, zh, _ = Z(third)
    zcf, zhf, _ = Z(FIXTURE_FUEL)
    expect_ch = (2 * zc / WC + zh / (2 * WH)) / (2 * zcf / WC + zhf / (2 * WH))
    assert S.Bilger(FIXTURE_FUEL, FIXTURE_AIR, FIXTURE_SPDB, with_O=False)(third) == pytest.approx(expect_ch, rel=1e-12)
    assert abs(expect - expect_ch) > 1e-3                            # варианты различимы на третьем потоке


# ---------------------------------------------------------------------------------- чтение файлов OpenFOAM
def _hdr(cls, fmt):
    return (f'FoamFile\n{{\n    version     2.0;\n    format      {fmt};\n    arch        "LSB;label=32;scalar=64";\n'
            f'    class       {cls};\n    object      FIXTURE_T;\n}}\n// * * * //\n\n').encode()


FIXTURE_TRICKY = struct.unpack("<d", b"//)}{(;/")[0]                # байты, похожие на разметку


def test_binary_field_roundtrip(tmp_path):
    internal = np.array([300.0, 1880.5, FIXTURE_TRICKY, -1.25e-7, 2036.0])
    side = np.array([1.0, FIXTURE_TRICKY, 3.0])
    b = _hdr("volScalarField", "binary")
    b += b"dimensions      [0 0 0 1 0 0 0];\n\ninternalField   nonuniform List<scalar> \n5\n("
    b += internal.astype("<f8").tobytes() + b")\n;\n\nboundaryField\n{\n"
    b += b"    FIXTURE_in\n    {\n        type            fixedValue;\n        value           uniform 294;\n    }\n"
    b += b"    FIXTURE_out\n    {\n        type            inletOutlet;\n        inletValue      uniform 300;\n"
    b += b"        value           nonuniform List<scalar> \n3\n(" + side.astype("<f8").tobytes() + b");\n    }\n"
    b += b"    FIXTURE_wedge\n    {\n        type            wedge;\n    }\n}\n\n// *** //\n"
    p = tmp_path / "FIXTURE_T"
    p.write_bytes(b)
    f = S.read_field(p, 5, {"FIXTURE_in": 2, "FIXTURE_out": 3, "FIXTURE_wedge": 0})
    assert np.array_equal(f["internal"], internal)
    assert np.array_equal(f["patches"]["FIXTURE_in"]["value"], [294.0, 294.0])
    assert np.array_equal(f["patches"]["FIXTURE_out"]["value"], side)
    assert f["patches"]["FIXTURE_wedge"]["type"] == "wedge"


def test_ascii_field_and_word_with_parens(tmp_path):
    b = _hdr("volScalarField", "ascii")
    b += b"dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> 3(0.1 0.2 0.3);\n"
    b += b"boundaryField\n{\n    FIXTURE_in { type fixedValue; value uniform 0.5; }\n}\n"
    p = tmp_path / "FIXTURE_Y"
    p.write_bytes(b)
    f = S.read_field(p, 3, {"FIXTURE_in": 1})
    assert np.allclose(f["internal"], [0.1, 0.2, 0.3]) and f["patches"]["FIXTURE_in"]["value"][0] == 0.5
    d = S._Foam(b"species 3 ( CH4 CH2(S) N2 ) ;\nCH2(S) { specie { molWeight 14.027; } }\n").entries()
    assert d["species"][1] == ["CH4", "CH2(S)", "N2"] and d["CH2(S)"]["specie"]["molWeight"] == "14.027"


def test_tnf_table_parse():
    txt = ("File: FIXTURE.Yfav\r\nFIXTURE flame\r\nProfile of Favre average mass fractions\r\n"
           "   r/d    F       T(K)   YCO       YCOrms    YCOLIF    YCOrms\r\n"
           "  -0.50  0.5000  1500.  1.00E-02  1.00E-03  2.00E-02  2.00E-03\r\n"
           "   0.00  0.9000   300.  0.00E+00  0.00E+00  1.00E-03  1.00E-04\r\n")
    t = S.parse_tnf_table(txt)
    assert list(t["r/d"]) == [-0.5, 0.0] and list(t["YCOLIFrms"]) == [2e-3, 1e-4] and list(t["YCOrms"]) == [1e-3, 0.0]
    assert "Favre" in t["_kind"]
    with pytest.raises(ValueError):
        S.parse_tnf_table(txt + "   1.00  0.1\r\n")
    assert S.tnf_member("axis") == "DCL.Yfav" and S.tnf_member(7.5) == "D075.Yfav" and S.tnf_member(45.0) == "D45.Yfav"


def _fixture_tnf_dir(tmp_path, sha_override=None):
    d = tmp_path / "FIXTURE_tnf"
    d.mkdir(parents=True)
    zp = d / S.TNF_ZIP_NAME
    with zipfile.ZipFile(zp, "w") as zf:
        for st in ["axis"] + FIXTURE_STATIONS:
            col = "r/d"
            zf.writestr(S.TNF_MEMBER_DIR + S.tnf_member(st),
                        f"File: FIXTURE\nFIXTURE\nProfile of Favre average mass fractions\n   {col}  F  T(K)\n"
                        "   0.00  1.0  300.\n")
    sha = sha_override or hashlib.sha256(zp.read_bytes()).hexdigest()
    (d / "SOURCE.md").write_text(f"| Файл | URL | Байт | SHA256 |\n|---|---|---|---|\n"
                                 f"| {S.TNF_ZIP_NAME} | https://FIXTURE.example/{S.TNF_ZIP_NAME} | 1 | {sha} |\n",
                                 encoding="utf-8")
    return d


def test_load_tnf_ok_and_refusals(tmp_path):
    ok = S.load_tnf(_fixture_tnf_dir(tmp_path), FIXTURE_STATIONS)
    assert ok["ok"] and "x/d" in ok["tables"]["axis"] and ok["url"].startswith("https://FIXTURE")
    bad = S.load_tnf(_fixture_tnf_dir(tmp_path / "b", sha_override="0" * 64), FIXTURE_STATIONS)
    assert not bad["ok"] and "sha256" in bad["reason"]
    assert not S.load_tnf(tmp_path / "FIXTURE_none", FIXTURE_STATIONS)["ok"]


def test_raw_set_and_profile_sampler(tmp_path):
    p = tmp_path / "Radial_15_T_NO.xy"
    p.write_text("0 1500 1e-5\n0.01 1000 2e-5\n0.02 300 0\n")
    sname, cols = S.read_raw_set(p, ["Centerline", "Radial_15", "Radial_150"])
    assert sname == "Radial_15" and list(cols) == ["distance", "T", "NO"]
    q = tmp_path / "Centerline_T_NO.xy"
    q.write_text("0 300 0\n0.5 1300 1e-4\n")
    _, ax = S.read_raw_set(q, ["Centerline", "Radial_15"])
    ps = S.ProfileSampler({"Radial_15": cols, "Centerline": ax}, {"Radial_15": (0.108, 0.108),
                          "Centerline": (0.0, 0.5)}, "Centerline", (0.0, 0.5))
    assert ps.linear("T", np.array([0.005, -0.005]), np.array([0.108, 0.108])) == pytest.approx([1250, 1250])
    assert ps.linear("T", np.array([0.0, 0.0]), np.array([0.25, 0.6]))[0] == pytest.approx(800)
    assert np.isnan(ps.linear("T", np.array([0.0, 0.0]), np.array([0.25, 0.6]))[1])


# ---------------------------------------------------------------------------------- выборка по полям
def test_field_sampler_mirror_domain_cell():
    r = (np.arange(10) + 0.5) * 1e-3
    z = (np.arange(50) + 0.5) * 1e-2
    R, Z = np.meshgrid(r, z, indexing="ij")
    rz = np.column_stack([R.ravel(), Z.ravel()])
    boxes = np.column_stack([rz[:, 0] - 0.5e-3, rz[:, 0] + 0.5e-3, rz[:, 1] - 0.5e-2, rz[:, 1] + 0.5e-2])
    vals = {"T": 1000.0 + 2000.0 * rz[:, 1], "F": (rz[:, 0] / 1e-3) ** 2}
    fs = S.FieldSampler(rz, boxes, vals, (0.0, 0.5))
    pr, pz = np.array([0.0, 2.2e-3, 0.0]), np.array([0.123, 0.3, 0.6])
    t = fs.linear("T", pr, pz)
    assert t[:2] == pytest.approx(1000 + 2000 * pz[:2]) and np.isnan(t[2])     # точно на оси и вне области
    f0 = fs.linear("F", np.array([0.0, -0.0]), np.array([0.2, 0.2]))
    assert f0[0] == pytest.approx(0.25) and f0[1] == pytest.approx(0.25)       # зеркало: нулевой градиент на оси
    assert fs.cell("T", np.array([2.2e-3]), np.array([0.301]))[0] == pytest.approx(1000 + 2000 * 0.305)


# ---------------------------------------------------------------------------------- прогон без данных
def test_run_without_tnf_and_without_results(tmp_path):
    rd = tmp_path / "FIXTURE_run"
    case = rd / S.JOB_NAME / "SandiaD_C1_1.7"
    (case / "constant").mkdir(parents=True)
    (case / "constant" / "turbulenceProperties").write_text(
        "FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\n"
        "simulationType RAS;\nRAS { RASModel kEpsilon; turbulence on; }\n")
    jobs = tmp_path / "FIXTURE_jobs.json"
    jobs.write_text(json.dumps({"criteria": {"sandiaD": FIXTURE_CRIT}}, ensure_ascii=False), encoding="utf-8")
    out = tmp_path / "FIXTURE_out.json"
    res = S.run(rd, jobs, tmp_path / "FIXTURE_no_tnf", out)
    assert res["status"] == "нет данных" and res["package"]["verdict"] == S.VERDICT_UNDEF
    c = res["cases"]["SandiaD_C1_1.7"]
    assert c["verdict"] == S.VERDICT_NODATA_MODEL and c["C1"] == 1.44 and "C1_mismatch" in c
    assert json.loads(out.read_text(encoding="utf-8"))["code_hash"] == S.code_hash()


# ================================================================================== правки по находкам проверки
# ---------------------------------------------------------------------------------- ось без сетки точек
FIXTURE_COARSE_XD = np.arange(5.0, 81.0, 5.0)


def _coarse_axis_exp(peak=47.0, Tpk=1950.0):
    """Ось эксперимента с шагом 5 (как у TNF): T — парабола с вершиной между узлами (FIXTURE)."""
    T = Tpk - 0.9 * (FIXTURE_COARSE_XD - peak) ** 2
    return {"axis": {"x/d": FIXTURE_COARSE_XD, "T(K)": T}}


def _peak_model(peak_xd, Tpk):
    def sample(var, r, z):
        x = np.asarray(z, float) / FIXTURE_D
        return Tpk - 0.9 * (x - peak_xd) ** 2
    return sample


@pytest.mark.parametrize("k,ok", [(0.8, True), (1.2, False), (-1.2, False)])
def test_axis_continuous_position(crit, k, ok):
    exp = _coarse_axis_exp()
    pm = 47.0 * (1.0 + k * crit["axis_T"]["pos_tol_rel"])
    c = S.axis_T_continuous(_peak_model(pm, 1950.0), FIXTURE_D, (0.0, FIXTURE_ZMAX), exp, crit["axis_T"])
    assert c["exp_peak_x_d_parabola"] == pytest.approx(47.0, abs=1e-6)          # вершина параболы — точно
    assert c["exp_peak_T_K_parabola"] == pytest.approx(1950.0, abs=1e-6)
    assert c["deviation_pos"] == pytest.approx(abs(k) * crit["axis_T"]["pos_tol_rel"], abs=1e-3)   # шаг выборки
    assert c["pass_pos"] is ok and c["pass_T"] is True and c["pass"] is ok
    assert c["exp_grid_step_at_peak_rel"] == pytest.approx(5.0 / 45.0)


@pytest.mark.parametrize("k,ok", [(0.9, True), (1.1, False), (-1.1, False)])
def test_axis_continuous_T(crit, k, ok):
    exp = _coarse_axis_exp()
    dT = k * crit["axis_T"]["T_tol_K"]
    c = S.axis_T_continuous(_peak_model(47.0, 1950.0 + dT), FIXTURE_D, (0.0, FIXTURE_ZMAX), exp, crit["axis_T"])
    assert c["dT_K"] == pytest.approx(dT, abs=0.05) and c["pass_T"] is ok and c["pass_pos"] is True


# ---------------------------------------------------------------------------------- разброс по вариантам счёта
def test_item_ranges_borderline(crit):
    base = ev(crit)
    st = crit["radial_TF"]["stations"][0]
    thr = crit["radial_TF"]["rms_tol_rel"] * _emax(st, "T")
    var_fail = ev(crit, add={(st, "T"): 1.1 * thr})
    var_ok = ev(crit, add={(st, "T"): 0.5 * thr})
    rb = S.item_ranges(base, {"FIXTURE_a": var_fail, "FIXTURE_b": var_ok})
    key = f"radial_TF: z/D {st:g}: T — СКО отклонения"
    assert rb["borderline_items"] == [key]
    lo, hi = rb["items"][key]["deviation_range"]
    assert lo == pytest.approx(0.0, abs=1e-9) and hi == pytest.approx(1.1 * thr, rel=1e-4)
    it = item(base, "radial_TF", f"z/D {st:g}: T")
    assert it["robust"] is False and it["deviation_range_variants"] == [lo, hi]
    assert all(i["robust"] for r in base["criteria"] for i in r["items"] if i is not it)
    rb2 = S.item_ranges(var_fail, {"FIXTURE_a": var_fail})
    assert rb2["failed_in_all_variants"] == [key] and rb2["borderline_items"] == []


# ---------------------------------------------------------------------------------- чтение критерия CO
def test_CO_axis_only_reading(crit):
    f = crit["CO_max"]["factor"]
    st = crit["radial_TF"]["stations"][0]
    only_co = ev(crit, scale={(st, "CO"): 1.1 * f})
    c = S.co_axis_only(only_co)
    assert only_co["failed"] == ["CO_max"] and c["pass"] is True and c["failed_if_axis_only"] == []
    assert c["verdict_criteria_if_axis_only"] == S.VERDICT_PASS and c["case_verdict_depends_on_CO_reading"] is True
    thr = crit["radial_TF"]["rms_tol_rel"] * _emax(st, "F")
    both = ev(crit, scale={(st, "CO"): 1.1 * f}, add={(st, "F"): 1.5 * thr})
    c2 = S.co_axis_only(both)
    assert c2["failed_if_axis_only"] == ["radial_TF"] and c2["case_verdict_depends_on_CO_reading"] is False
    ax_bad = ev(crit, axis_scale={"CO": (1.1 * f, -1e9, 1e9)})
    assert S.co_axis_only(ax_bad)["pass"] is False


def test_worst_exceedance_defined(crit):
    res = ev(crit)
    assert "worst_exceedance_definition" in res and "ln" in res["worst_exceedance_definition"]


# ---------------------------------------------------------------------------------- ворота здоровья решателя
def _flags(**over):
    f = {k: True for k in S.PASS_REQUIRES}
    f.update({k: True for k in S.FAIL_REQUIRES})
    f.update(over)
    return f


def test_gate_pass_needs_health():
    assert S.gate_verdict(S.VERDICT_PASS, _flags())[0] == S.VERDICT_PASS
    for k in S.PASS_REQUIRES:
        v, why = S.gate_verdict(S.VERDICT_PASS, _flags(**{k: False}))
        assert v == S.VERDICT_UNDEF and k in why, k
        assert S.gate_verdict(S.VERDICT_PASS, {kk: vv for kk, vv in _flags().items() if kk != k})[0] == S.VERDICT_UNDEF
    assert S.gate_verdict(S.VERDICT_PASS, _flags(residuals_ok=False))[0] == S.VERDICT_UNDEF
    assert S.gate_verdict(S.VERDICT_PASS, _flags(residuals_ok=True))[0] == S.VERDICT_PASS


def test_gate_fail_needs_stable_failure():
    v, why = S.gate_verdict(S.VERDICT_FAIL, _flags(mass_balanced=False, fields_steady=False))
    assert v == S.VERDICT_FAIL and "не установилось" in why
    assert S.gate_verdict(S.VERDICT_FAIL, _flags())[0] == S.VERDICT_FAIL
    for k in S.FAIL_REQUIRES:
        assert S.gate_verdict(S.VERDICT_FAIL, _flags(**{k: False}))[0] == S.VERDICT_UNDEF, k
    r = S.package_verdict({"FIXTURE_a": {"verdict": S.VERDICT_UNDEF, "C1": 1.0}})
    assert not r["L1_allowed"] and r["verdict"] == S.VERDICT_UNDEF


def _health_stub(hist):
    return {"health": {"history_last_writes": hist, "tails": {"ends_with_End": {"FIXTURE": True}},
                       "boundary_T": {"FIXTURE": {"equal": True}}, "species_sum": {"min": 1.0, "max": 1.0},
                       "inlet_mass_flow_check": {"FIXTURE": {"rel_diff": 0.0}},
                       "log_warnings": {"FIXTURE": {"fatal": 0}},
                       "chemistry_iterations": {"last": 100}}, "latest_time": 100.0}


def test_solver_health_unknown_is_not_ok():
    one = S.solver_health(_health_stub([{"time": 100.0, "net_mass_over_inflow": None}]))["flags"]
    assert one["mass_balanced"] is False and one["fields_steady"] is False
    good = S.solver_health(_health_stub([{"time": 100.0, "net_mass_over_inflow": 0.001,
                                          "max_abs_dT_K_per_500_iterations": 0.1}]))["flags"]
    assert good["mass_balanced"] is True and good["fields_steady"] is True
    bad = S.solver_health(_health_stub([{"time": 100.0, "net_mass_over_inflow": -0.02,
                                         "max_abs_dT_K_per_500_iterations": 6.0}]))["flags"]
    assert bad["mass_balanced"] is False and bad["fields_steady"] is False
    old_only = S.solver_health(_health_stub([{"time": 100.0, "net_mass_over_inflow": 0.0,
                                              "max_abs_dT_K_vs_prev": 0.1}]))["flags"]     # скорости нет — не проверено
    assert old_only["fields_steady"] is False


def test_verdict_stability_without_previous_writes(tmp_path, crit):
    (tmp_path / "100").mkdir()
    (tmp_path / "100" / "T").write_text("FIXTURE")
    vs, evs = S.verdict_stability(tmp_path, ev(crit), crit, fixture_exp(), {}, None, np.zeros((1, 2)),
                                  np.zeros((1, 4)), (0.0, 1.0), FIXTURE_D)
    assert vs["previous"] == [] and evs == [] and vs["verdict_same"] is False


def test_log_residuals(tmp_path):
    assert S.log_residuals(tmp_path) is None
    (tmp_path / "log.reactingFoam").write_text(
        "Time = 99\n\nSolving for Ux, Initial residual = 0.5, Final residual = 0.01, No Iterations 1\n"
        "Time = 100\n\nSolving for Ux, Initial residual = 2e-4, Final residual = 1e-6, No Iterations 1\n"
        "Solving for p, Initial residual = 8e-4, Final residual = 1e-7, No Iterations 3\n"
        "Solving for p, Initial residual = 5e-2, Final residual = 1e-7, No Iterations 3\n"   # второй корректор FIXTURE
        "ExecutionTime = 1 s\n\nEnd\n")
    r = S.log_residuals(tmp_path)
    assert r["time"] == "100" and r["initial_residuals"] == {"Ux": 2e-4, "p": 8e-4}
    assert r["ok"] is (8e-4 <= S.HEALTH_LIMITS["max_initial_residual_last_iter"])
    st = _health_stub([{"time": 100.0, "net_mass_over_inflow": 0.0, "max_abs_dT_K_per_500_iterations": 0.0}])
    st["health"]["residuals_last_iteration"] = dict(r, ok=False)
    assert S.solver_health(st)["flags"]["residuals_ok"] is False


# ---------------------------------------------------------------------------------- химия: ISAT/DAC
FIXTURE_CHEM = """FoamFile { version 2; format ascii; class dictionary; object chemistryProperties; }
chemistryType { solver ode; method TDAC; }
reduction { active on; tolerance 1e-4; method DAC; initialSet { FIXTURE_A ; FIXTURE_B ; } }
tabulation { active on; tolerance 0.002; method ISAT; scaleFactor { otherSpecies 1; Temperature 5000; } }
"""


def test_chemistry_setup_and_isat(tmp_path, crit):
    (tmp_path / "constant").mkdir()
    (tmp_path / "constant" / "chemistryProperties").write_text(FIXTURE_CHEM)
    (tmp_path / "TDAC").mkdir()
    it = np.arange(1, 21)
    found = np.where(it <= 10, 0, 9)                          # 10 ячеек; до итерации 10 таблица не отвечала
    (tmp_path / "TDAC" / "found_isat.out").write_text("".join(f"{a} {b}\n" for a, b in zip(it, found, strict=True)))
    (tmp_path / "TDAC" / "size_isat.out").write_text("20 77\n")
    (tmp_path / "TDAC" / "nActiveSpecies.out").write_text("5 3\n12 7\n15 9\n20 8\n")
    ch = S.chemistry_setup(tmp_path, 10, 20.0, window=10)
    tb = ch["tabulation"]
    assert tb["active"] and tb["species_abs_tol_est"] == pytest.approx(0.002)
    assert tb["T_tol_K_est"] == pytest.approx(10.0)
    assert ch["reduction"]["initialSet"] == ["FIXTURE_A", "FIXTURE_B"] and ch["method"] == "TDAC"
    w = ch["tdac_last_window"]
    assert w["iterations"] == [11, 20] and w["retrieved_fraction"] == pytest.approx(0.9)
    assert w["direct_integrations"] == 10
    assert w["table_leaves_last"] == 77 and w["active_species_min_median_max"] == [7.0, 8.0, 9.0]
    # пункты против допуска: CO на первой станции радиального критерия — модель 1,1·f (провал), допуск 0,002
    f = crit["CO_max"]["factor"]
    st = crit["radial_TF"]["stations"][0]
    res = ev(crit, scale={(st, "CO"): 1.1 * f})
    co = item(res, "CO_max", f"z/D {st:g}")
    chem = {"tabulation": {"active": True, "species_abs_tol_est": 0.25 * co["exp"], "T_tol_K_est": 10.0}}
    s1 = S.isat_sensitivity(res, chem)["items"][f"CO_max: {co['what']}"]
    assert s1["decided"] == S.UNDECIDED                       # отношение 1,1·f ± 0,25 перекрывает границу f
    chem2 = {"tabulation": {"active": True, "species_abs_tol_est": 0.01 * co["exp"], "T_tol_K_est": 10.0}}
    assert S.isat_sensitivity(res, chem2)["items"][f"CO_max: {co['what']}"]["decided"].startswith("не проходит")
    low = ev(crit, scale={(st, "CO"): 1.0 / (1.1 * f)})        # провал снизу: нижняя граница считается от m − tol
    co_l = item(low, "CO_max", f"z/D {st:g}")
    chem3 = {"tabulation": {"active": True, "species_abs_tol_est": 0.1 * co_l["exp"], "T_tol_K_est": 10.0}}
    assert S.isat_sensitivity(low, chem3)["items"][f"CO_max: {co_l['what']}"]["decided"] == S.UNDECIDED
    keys = S.isat_sensitivity(res, chem2)["items"]
    assert not any("положение" in k for k in keys)            # положение максимума допуском T не оценивается
    assert any(k.startswith("axis_T: максимум") for k in keys)
    fkey = next(k for k in keys if ": F — СКО" in k)
    assert "не зависит" in keys[fkey]["decided"]
    assert S.isat_sensitivity(res, {"tabulation": {"active": False}})["applies"] is False


def test_isat_radial_T_bound(crit):
    st = crit["radial_TF"]["stations"][0]
    thr = crit["radial_TF"]["rms_tol_rel"] * _emax(st, "T")
    res = ev(crit, add={(st, "T"): 1.5 * thr})
    key = f"radial_TF: z/D {st:g}: T — СКО отклонения"
    tight = {"tabulation": {"active": True, "species_abs_tol_est": 1e-9, "T_tol_K_est": 0.2 * thr}}
    loose = {"tabulation": {"active": True, "species_abs_tol_est": 1e-9, "T_tol_K_est": 0.7 * thr}}
    assert S.isat_sensitivity(res, tight)["items"][key]["decided"].startswith("не проходит")
    assert S.isat_sensitivity(res, loose)["items"][key]["decided"] == S.UNDECIDED


# ---------------------------------------------------------------------------------- поле смешения и скорость
def test_mixing_diagnostics(crit):
    b = S.Bilger(FIXTURE_FUEL, FIXTURE_AIR, FIXTURE_SPDB)
    WC, WH, WO = S.ATOMIC_W["C"], S.ATOMIC_W["H"], S.ATOMIC_W["O"]

    def beta(Y):
        z = {e: sum(Y.get(s, 0) * FIXTURE_SPDB[s]["elements"].get(e, 0) * S.ATOMIC_W[e] / FIXTURE_SPDB[s]["W"]
                    for s in Y) for e in "CHO"}
        return 2 * z["C"] / WC + z["H"] / (2 * WH) - z["O"] / WO

    fst = -beta(FIXTURE_AIR) / (beta(FIXTURE_FUEL) - beta(FIXTURE_AIR))            # β смеси = 0, вручную
    x_st = 40.0 + 10.0 * np.log(1.0 / fst - 1.0)                                  # обращение f_axis("F")
    exp = fixture_exp()
    for s in (0.0, 0.1):
        m = S.mixing_diagnostics(lambda v, r, z, s=s: f_axis(v, np.asarray(z) / FIXTURE_D / (1 + s)), exp, FIXTURE_D,
                                 (0.0, FIXTURE_ZMAX), b)
        assert m["F_st"] == pytest.approx(fst, rel=1e-5)
        assert m["L_st_over_D_model"] == pytest.approx(x_st * (1 + s), rel=1e-3)
        assert m["L_st_over_D_exp"] == pytest.approx(x_st, rel=2e-3)
        assert m["L_st_rel_diff"] == pytest.approx(s, abs=3e-3)
        assert m["within_doc_5pct"] is (s <= 0.05)


def _fixture_ldv_dir(tmp_path, sha_override=None):
    d = tmp_path / "FIXTURE_ldv"
    d.mkdir(parents=True)
    zp = d / S.LDV_ZIP_NAME
    rows = "".join(f"  {x:.4f}  {60.0 - 0.8 * x:.4f}  1.0  0.0  1.0\n" for x in np.arange(0.5, 70.0, 2.5))
    with zipfile.ZipFile(zp, "w") as zf:
        zf.writestr(S.LDV_AXIAL_MEMBER, " # FIXTURE LDV\n #\n"
                    "  X/D[-]  <U>[m/s]  <u`u`>[m2/s2]  <V>[m/s]  <v`v`>[m2/s2]\n" + rows)
    sha = sha_override or hashlib.sha256(zp.read_bytes()).hexdigest()
    (d / "SOURCE.md").write_text(f"| Файл | URL | Байт | SHA256 |\n|---|---|---|---|\n"
                                 f"| {S.LDV_ZIP_NAME} | https://FIXTURE.example/{S.LDV_ZIP_NAME} | 1 | {sha} |\n",
                                 encoding="utf-8")
    return d


def test_ldv_and_velocity_diagnostics(tmp_path):
    ldv = S.load_ldv_axial(_fixture_ldv_dir(tmp_path))
    assert ldv["ok"] and ldv["x_d"][0] == pytest.approx(0.5) and ldv["U"][0] == pytest.approx(59.6)
    bad = S.load_ldv_axial(_fixture_ldv_dir(tmp_path / "b", sha_override="0" * 64))
    assert not bad["ok"] and "sha256" in bad["reason"]
    v = S.velocity_diagnostics(lambda r, z: 0.9 * (60.0 - 0.8 * np.asarray(z) / FIXTURE_D), ldv, FIXTURE_D,
                               (0.0, FIXTURE_ZMAX))
    assert v["at_x_d"]["30"]["ratio"] == pytest.approx(0.9) and v["mean_bias_m_s"] < 0
    assert S.velocity_diagnostics(None, bad, FIXTURE_D, (0.0, 1.0))["status"] == "нет данных LDV"


# ---------------------------------------------------------------------------------- геометрия сетки
@pytest.mark.parametrize("deg", [5.0, 10.0])
def test_wedge_angle(deg):
    x = np.array([0.0, 0.001, 0.01, 0.1])
    t = np.tan(np.radians(deg / 2))
    pts = np.vstack([np.column_stack([x, x * t, np.zeros(4)]), np.column_stack([x, -x * t, np.ones(4)])])
    w = S.wedge_angle(pts)
    assert w["angle_deg"] == pytest.approx(deg) and w["half_angle_deg"] == pytest.approx(deg / 2)
    assert w["full_burner_per_wedge"] == pytest.approx(360.0 / deg)


def _tensor_grid(nr=10, nz=50, dr=1e-3, dz=1e-2):
    r = (np.arange(nr) + 0.5) * dr
    z = (np.arange(nz) + 0.5) * dz
    R, Z = np.meshgrid(r, z, indexing="ij")
    rz = np.column_stack([R.ravel(), Z.ravel()])
    boxes = np.column_stack([rz[:, 0] - dr / 2, rz[:, 0] + dr / 2, rz[:, 1] - dz / 2, rz[:, 1] + dz / 2])
    return rz, boxes


def test_mesh_resolution():
    rz, boxes = _tensor_grid()
    m = S.mesh_resolution(rz, boxes, FIXTURE_D, [15.0, 30.0, 75.0], (0.0, 0.5))
    assert m["tensor_grid"] and m["n_r_centres"] == 10 and m["n_z_centres"] == 50
    assert m["cells_across_jet_radius"] == 4                   # центры 0,5…3,5 мм < D/2 = 4 мм
    assert m["dz_over_D_at_station"]["15"] == pytest.approx(0.01 / FIXTURE_D) and "75" not in m["dz_over_D_at_station"]
    assert S.mesh_resolution(rz[1:], boxes[1:], FIXTURE_D, [], (0.0, 0.5))["tensor_grid"] is False


def test_tensor_sampler_bilinear_and_mirror():
    rz, _ = _tensor_grid()
    f = 300.0 + 2e5 * rz[:, 0] + 1e3 * rz[:, 1] + 4e6 * rz[:, 0] * rz[:, 1]
    ts = S.TensorSampler(rz, {"T": f}, (0.0, 0.5))
    assert ts.ok
    pr, pz = np.array([2.2e-3, 7.3e-3]), np.array([0.123, 0.301])
    assert ts.linear("T", pr, pz) == pytest.approx(300 + 2e5 * pr + 1e3 * pz + 4e6 * pr * pz)
    r0 = rz[:, 0].min()
    assert ts.linear("T", np.array([0.0]), np.array([0.2]))[0] == pytest.approx(300 + 2e5 * r0 + 200 + 4e6 * r0 * 0.2)
    assert np.isnan(ts.linear("T", np.array([1e-3]), np.array([0.6]))[0])
    assert S.TensorSampler(rz[1:], {"T": f[1:]}, (0.0, 0.5)).ok is False


def test_hybrid_sampler_takes_F_from_fields():
    class P:
        def linear(self, name, r, z):
            return np.full(np.shape(r), 1.0)

    class Fd:
        def linear(self, name, r, z):
            return np.full(np.shape(r), 2.0)

    h = S.HybridSampler(P(), Fd())
    assert h.linear("F", [0.0], [0.1])[0] == 2.0 and h.linear("T", [0.0], [0.1])[0] == 1.0


# ---------------------------------------------------------------------------------- настоящий кейс: проводка ворот и F
REAL_ROOT = Path(os.environ.get("SANDIAD_COMBUSTOR_DIR", HERE))      # корень combustor (для прогона мутаций из копии)
REAL_CASE = REAL_ROOT / "calib_aws" / "20261203T221510Z-fdab" / S.JOB_NAME / "SandiaD_C1_1.44"
REAL_TNF = REAL_ROOT / "calib_aws" / "tnf_data"


@pytest.mark.skipif(not (REAL_CASE / "5000" / "T").exists() or not (REAL_TNF / S.TNF_ZIP_NAME).exists(),
                    reason="нет кейса прогона или данных TNF")
def test_real_case_gate_and_postprocessing_F(tmp_path, monkeypatch):
    """Кейс прогона с придуманным postProcessing (FIXTURE: профили взяты из полей, F в нём нет — только 9 видов) и
    принудительно «проходящими» критериями: вердикт обязан стать «не определён» (решение не сошлось), а F в
    критериях — по полям, а не по 9 видам выборки."""
    case = tmp_path / "SandiaD_C1_1.44"
    case.mkdir()
    for p in REAL_CASE.iterdir():
        keep = ("constant", "system", "0.orig", "TDAC", "4800", "4900", "5000")
        if p.name in keep or p.name.startswith(("log.", "_")):
            (case / p.name).symlink_to(p)
    crit_ = S.parse_criteria(json.loads(JOBS.read_text(encoding="utf-8"))["criteria"]["sandiaD"])
    sd = S.sampledict_sets(case)
    mesh = S.read_mesh(case / "constant" / "polyMesh")
    geo = S.mesh_geometry(mesh)
    rz = np.column_stack([np.abs(geo["cell_centres"][:, 0]), geo["cell_centres"][:, 2]])
    names = ["T", "CO", "CO2", "H2", "H2O", "N2", "O2", "OH", "CH4", "NO"]
    vals = {n: S.read_field(case / "5000" / n, mesh["nCells"])["internal"] for n in names}
    fs = S.FieldSampler(rz, S.cell_boxes_rz(mesh), vals, (-0.1, 0.5))
    out_dir = case / "postProcessing" / "sets" / "5000"
    out_dir.mkdir(parents=True)
    for sname, rec in sd["sets"].items():
        a, b, n = np.array(rec["start"]), np.array(rec["end"]), int(rec["nPoints"])
        t = np.linspace(0.0, 1.0, n)
        pts = a + t[:, None] * (b - a)
        dist = np.linalg.norm(pts - a, axis=1)
        cols = [dist] + [fs.linear(nm, np.abs(pts[:, 0]), pts[:, 2]) for nm in names]
        arr = np.column_stack(cols)
        arr = arr[np.all(np.isfinite(arr), axis=1)]
        np.savetxt(out_dir / (sname + "_" + "_".join(names) + ".xy"), arr)
    real_eval = S.evaluate

    def forced_pass(*a, **k):                                   # FIXTURE: критерии «проходят»
        r = real_eval(*a, **k)
        for c in r["criteria"]:
            c["pass"] = True
            for i in c["items"]:
                if i.get("pass") is not None:
                    i["pass"] = True
        r["verdict"], r["failed"] = S.VERDICT_PASS, []
        return r

    monkeypatch.setattr(S, "evaluate", forced_pass)
    tnf = S.load_tnf(REAL_TNF, crit_["stations"])
    out = S.analyse_case(case, crit_, tnf, S.load_ldv_axial(REAL_TNF))
    assert out["verdict_criteria"] == S.VERDICT_PASS
    assert out["verdict"] == S.VERDICT_UNDEF and "mass_balanced" in out["verdict_reason"]
    assert S.package_verdict({case.name: out})["L1_allowed"] is False
    tb = out["health"]["chemistry"]["tabulation"]
    assert tb["tol_over_field_max"]["NO"] > 1.0 > tb["tol_over_field_max"]["CO"]   # допуск ISAT больше пика NO
    assert "F — по полям" in out["profiles_source"] and out["F_subset_vs_fields_max_abs"] > 0.01
    rad = next(c for c in out["criteria"] if c["id"] == "radial_TF")
    fl = out["check_fields_linear"]["numbers"]
    for i in rad["items"]:
        if i["var"] == "F":
            assert i["deviation"] == pytest.approx(fl[f"radial_TF: {i['what']}"][2], rel=1e-9)


# v2: postProcess (sets, raw, v2512) пишет один файл на набор, имя — набор и виды по алфавиту; вид, который решатель не
# записал (из Ydefault, ещё не активен в TDAC), в выборку не попадает: log.sample «Cannot find registered field matching
# 2(NO NO2)» — контроль с холодного старта пробы 4343. Раньше analyse_case падал KeyError: 'NO' (ProfileSampler.linear,
# из model_aggregates), и с ним вся сверка пакета 21fe + 4343.
SYNTHETIC_V2_FIELDS = ["T", "CO", "CO2", "H2", "H2O", "N2", "O2", "OH", "CH4", "NO", "NO2", "N2O", "H", "O"]


@pytest.mark.skipif(not (REAL_CASE / "5000" / "T").exists() or not (REAL_TNF / S.TNF_ZIP_NAME).exists(),
                    reason="нет кейса прогона или данных TNF")
def test_v2_sample_without_NO_takes_NO_from_fields(tmp_path):
    """Сетка и поля кейса fdab, но в записи 5000 нет NO и NO2 (как у вида из Ydefault), а выборка postProcessing — файлы
    SYNTHETIC с именами как у v2512 (<набор>_CH4_CO_CO2_H_H2_H2O_N2_N2O_O_O2_OH_T.xy): сверка не падает, T и CO — из
    выборки, NO — по полям (Ydefault uniform 0), предупреждение и источник профилей это называют."""
    case = tmp_path / "SYNTHETIC_run" / "SandiaD_C1_1.44_m1_tdac_EDC_cold"
    case.mkdir(parents=True)
    for p in REAL_CASE.iterdir():
        if p.name in ("constant", "system", "0.orig", "TDAC", "4800", "4900") or p.name.startswith(("log.", "_")):
            (case / p.name).symlink_to(p)
    (case / "5000").mkdir()
    for f in (REAL_CASE / "5000").iterdir():
        if f.name not in ("NO", "NO2"):
            (case / "5000" / f.name).symlink_to(f)
    crit_ = S.parse_criteria(json.loads(JOBS.read_text(encoding="utf-8"))["criteria"]["sandiaD"])
    sd = S.sampledict_sets(case)
    mesh = S.read_mesh(case / "constant" / "polyMesh")
    geo = S.mesh_geometry(mesh)
    rz = np.column_stack([np.abs(geo["cell_centres"][:, 0]), geo["cell_centres"][:, 2]])
    names = sorted(n for n in SYNTHETIC_V2_FIELDS if (case / "5000" / n).exists())
    assert "NO" not in names and {"T", "CO"} <= set(names)
    fs = S.FieldSampler(rz, S.cell_boxes_rz(mesh), {n: S.read_field(case / "5000" / n, mesh["nCells"])["internal"]
                                                    for n in names}, (-0.1, 0.5))
    out_dir = case / "postProcessing" / "sample" / "5000"
    out_dir.mkdir(parents=True)
    t_offset = 7.0                                   # SYNTHETIC: сдвиг T выборки, чтобы видеть, откуда взят профиль
    for sname, rec in sd["sets"].items():
        a, b, n = np.array(rec["start"]), np.array(rec["end"]), int(rec["nPoints"])
        pts = a + np.linspace(0.0, 1.0, n)[:, None] * (b - a)
        cols = [np.linalg.norm(pts - a, axis=1)] + [fs.linear(nm, np.abs(pts[:, 0]), pts[:, 2]) + (t_offset if nm == "T"
                                                                                                   else 0.0)
                                                     for nm in names]
        arr = np.column_stack(cols)
        np.savetxt(out_dir / f"{sname}_{'_'.join(names)}.xy", arr[np.all(np.isfinite(arr), axis=1)],
                   header="SYNTHETIC: профили по полям кейса fdab, не вывод OpenFOAM", comments="# ")
    assert (out_dir / "Radial_075_CH4_CO_CO2_H_H2_H2O_N2_N2O_O_O2_OH_T.xy").exists()
    out = S.analyse_case(case, crit_, S.load_tnf(REAL_TNF, crit_["stations"]), S.load_ldv_axial(REAL_TNF))
    assert out["status"] == "есть результаты" and out["verdict_criteria"] in (S.VERDICT_PASS, S.VERDICT_FAIL)
    assert any("NO нет в выборке postProcessing" in w for w in out["warnings"])
    assert any(w.startswith("NO нет в записи 5000 — взято по 0/Ydefault") for w in out["warnings"])
    assert "для T, CO;" in out["profiles_source"] and "F, NO — по полям" in out["profiles_source"]
    agg = out["model_aggregates"]
    assert agg["axis_NOmax"] == 0.0                                              # Ydefault uniform 0
    T_fields = float(np.nanmax(fs.linear("T", np.zeros(2001), np.linspace(0.0, 0.5, 2001))))
    assert agg["axis_Tmax_K"] == pytest.approx(T_fields + t_offset, abs=0.5)    # T — из выборки, не из полей
    no = next(c for c in out["criteria"] if c["id"] == "NO")
    assert no["pass"] is False and all(i["deviation"] == 0.0 for i in no["items"] if i["comparable"])


# ================================================================================== калибровка v2: несколько кейсов
FIXTURE_TP = ("FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\n"
              "simulationType RAS;\nRAS { RASModel kEpsilon; turbulence on; printCoeffs on; kEpsilonCoeffs { C1 %s; } }\n")
FIXTURE_CP = ("FoamFile { version 2.0; format ascii; class dictionary; object combustionProperties; }\n"
              "combustionModel %s;\nEDCCoeffs { version v2005; }\nPaSRCoeffs { Cmix 1.0; }\n")
FIXTURE_CHEM_TIGHT = """FoamFile { version 2; format ascii; class dictionary; object chemistryProperties; }
chemistryType { solver ode; method TDAC; }
reduction { active on; tolerance 1e-4; method DAC; initialSet { CO ; CH4 ; HO2 ; NO ; NO2 ; N2O ; HCN ; } }
tabulation { active on; tolerance %s; method ISAT; scaleFactor { otherSpecies 1; Temperature 10000; NO 0.1; } }
"""


def _fixture_case(root: Path, name: str, *, c1="1.6", comb="PaSR", tol="1e-4", variant=None, log_c1=None,
                  log_comb=None, status=None) -> Path:
    """Кейс-заготовка без полей (FIXTURE): словари, _variant.json, сжатый журнал, _status.json."""
    import gzip
    c = root / name
    (c / "constant").mkdir(parents=True)
    (c / "constant" / "turbulenceProperties").write_text(FIXTURE_TP % c1)
    (c / "constant" / "combustionProperties").write_text(FIXTURE_CP % comb)
    (c / "constant" / "chemistryProperties").write_text(FIXTURE_CHEM_TIGHT % tol)
    if variant is not None:
        (c / "_variant.json").write_text(json.dumps(variant), encoding="utf-8")
    if log_c1 is not None or log_comb is not None:
        txt = (f"Selecting combustion model {log_comb or comb}\nkEpsilonCoeffs\n{{\n    Cmu 0.09;\n    C1 {log_c1 or c1};\n"
               "    C2 1.92;\n}\nTime = 5001\nExecutionTime = 1 s\nEnd\n")
        with gzip.open(c / "log.reactingFoam.gz", "wt") as fh:
            fh.write(txt)
    if status is not None:
        (c / "_status.json").write_text(json.dumps(status))
    return c


def _fixture_variant(C1=1.6, mesh="m1", chem="tight", comb="PaSR", **kw):
    v = {"schema": "sandiaD_variant/1", "requested": {"C1": C1, "mesh": mesh, "chem": chem, "comb": comb,
                                                      "init": "case", "init_case": "FIXTURE_src"},
         "times": {"start": 5000, "chemistry_from": 5000, "end": 6500}, "mesh": {"cells_expected": 5170}}
    v.update(kw)
    return v


def test_case_name_regex_v2_and_control():
    m = S.CASE_NAME_RE.match("SandiaD_C1_1.6_m2_tight_PaSR")
    assert m and m.group("mesh") == "m2" and m.group("chem") == "tight" and m.group("comb") == "PaSR"
    assert S.CASE_NAME_RE.match("SandiaD_C1_1.44").group("mesh") is None                       # v1
    assert S.CASE_NAME_RE.match("SandiaD_C1_1.44_m1_tdac_EDC_cold").group("tag") == "cold"     # контроль
    assert S.CASE_NAME_RE.match("SandiaD_C1_1.6_m1_tight_FIXTURE") is None


def test_variant_and_effective_setup_match(tmp_path):
    c = _fixture_case(tmp_path, "SandiaD_C1_1.6_m1_tight_PaSR", variant=_fixture_variant(), log_c1="1.6")
    v = S.case_variant(c)
    assert v["source"] == "_variant.json" and v["chem"] == "tight" and v["init_case"] == "FIXTURE_src"
    eff = S.effective_setup(c)                                   # журнал сжат (.gz) — читается
    assert eff["C1"] == 1.6 and eff["C1_log"] == 1.6 and eff["comb"] == "PaSR" and eff["comb_log"] == "PaSR"
    chem = S.chemistry_setup(c, 5170, 6500.0)
    vc = S.variant_check(v, eff, chem, 5170)
    assert vc["ok"] is True and vc["mismatches"] == []


def test_variant_mismatch_blocks_pass(tmp_path):
    # заявлено C1 1,6, PaSR, tight, m1; действует: словарь C1 1,5, журнал EDC, допуск ISAT 0,003, ячеек 5169 (FIXTURE)
    c = _fixture_case(tmp_path, "SandiaD_C1_1.6_m1_tight_PaSR", c1="1.5", tol="0.003", variant=_fixture_variant(),
                      log_c1="1.6", log_comb="EDC")
    v, eff = S.case_variant(c), S.effective_setup(c)
    vc = S.variant_check(v, eff, S.chemistry_setup(c, 5169, 6500.0), 5169)
    txt = " | ".join(vc["mismatches"])
    assert vc["ok"] is False
    assert "C1: заявлено 1.6, turbulenceProperties — 1.5" in txt and "журнал решателя — EDC" in txt
    assert "допуск ISAT 0.003" in txt and "5169" in txt
    st = _health_stub([{"time": 100.0, "net_mass_over_inflow": 0.0, "max_abs_dT_K_per_500_iterations": 0.0}])
    st["variant_check"] = vc
    sh = S.solver_health(st)
    assert sh["flags"]["setup_as_declared"] is False and "setup_as_declared" in sh["pass_requires"]
    flags = dict(sh["flags"], verdict_stable_last_writes=True, verdict_same_last_writes=True)
    v_, why = S.gate_verdict(S.VERDICT_PASS, flags)
    assert v_ == S.VERDICT_UNDEF and "setup_as_declared" in why
    st["variant_check"] = {"source": "имя кейса", "ok": True, "mismatches": []}           # без _variant.json — флага нет
    assert "setup_as_declared" not in S.solver_health(st)["flags"]


def test_parallel_tdac_aggregation_and_tails(tmp_path):
    for k, rows in ((0, [(5001, 600), (5002, 640), (5003, 650)]), (1, [(5002, 300), (5003, 310)])):
        d = tmp_path / f"processor{k}" / "TDAC"
        d.mkdir(parents=True)
        (d / "found_isat.out").write_text("".join(f"{t} {v}\n" for t, v in rows))
        (d / "cpu_solve.out").write_text("".join(f"{t} 0.5\n" for t, _ in rows))
    assert [p.parent.name for p in S.tdac_dirs(tmp_path)] == ["processor0", "processor1"]
    fo = S.tdac_table(tmp_path, "found_isat.out", "sum")
    assert fo[:, 0].tolist() == [5002.0, 5003.0] and fo[:, 1].tolist() == [940.0, 960.0]   # общие времена, сумма
    assert S.tdac_table(tmp_path, "found_isat.out", "mean")[:, 1].tolist() == [470.0, 480.0]
    (tmp_path / "_tails.txt").write_text("==> log.reactingFoam <==\nEnd\n\nFinalising parallel run\n\n"
                                         "==> log.decomposePar <==\n\nEnd\n\n==> log.sample <==\nFIXTURE error\n")
    t = S.tails_status(tmp_path)["ends_with_End"]
    assert t == {"log.reactingFoam": True, "log.decomposePar": True, "log.sample": False}


def test_sampledict_of_script_parses(tmp_path):
    """sampleDict, который пишет cfd/calib_sandiaD.sh (объект sets в functions), читается проверкой: 7 наборов,
    cellPoint, исправленная станция Radial_15, NO в полях — сценарий и проверка не расходятся."""
    sh = (HERE / "cfd" / "calib_sandiaD.sh").read_text(encoding="utf-8")
    body = sh.split("cat > \"$D/system/sampleDict\" <<'EOF'\n", 1)[1].split("\nEOF\n", 1)[0]
    (tmp_path / "system").mkdir()
    (tmp_path / "system" / "sampleDict").write_text(body)
    sd = S.sampledict_sets(tmp_path)
    assert sd["function_object"] is True and sd["interpolationScheme"] == "cellPoint" and sd["setFormat"] == "raw"
    assert len(sd["sets"]) == 7 and sd["sets"]["Radial_15"]["end"] == [0.024, 0.0, 0.108]
    assert {"NO", "CO", "T", "OH"} <= set(sd["fields"])
    zs = sorted(r["start"][2] for n, r in sd["sets"].items() if n != "Centerline")
    assert zs == [0.054, 0.108, 0.216, 0.324, 0.432, 0.54]                          # z/D 7,5 … 75 при D = 7,2 мм


def test_package_summary_factors_pairs_plan():
    P, F_, N = S.VERDICT_PASS, S.VERDICT_FAIL, S.VERDICT_NODATA_MODEL
    healthy = {"flags": {"a": True}, "pass_requires": ["a"], "not_ok": []}

    def case(C1, mesh, chem, comb, verdict, failed, dev, worst):
        return {"variant": {"C1": C1, "mesh": mesh, "chem": chem, "comb": comb, "init": "fdab", "source": "_variant.json"},
                "status": "есть результаты" if verdict != N else "нет результатов", "verdict": verdict,
                "verdict_criteria": verdict if verdict != N else None, "failed": failed, "worst_exceedance": worst,
                "criteria": [{"id": "axis_T", "pass": "axis_T" not in failed}, {"id": "NO", "pass": "NO" not in failed}],
                "deviation_of_threshold": dev, "solver_health": healthy, "variant_check": {"ok": True}}
    cases = {
        "SandiaD_C1_1.6_m1_tight_EDC": case(1.6, "m1", "tight", "EDC", F_, ["NO"], {"NO: FIXTURE": 1.3}, 1.3),
        "SandiaD_C1_1.6_m2_tight_EDC": case(1.6, "m2", "tight", "EDC", P, [], {"NO: FIXTURE": 0.8}, 0.8),
        "SandiaD_C1_1.44_m1_tdac_EDC": case(1.44, "m1", "tdac", "EDC", F_, ["axis_T", "NO"], {"NO: FIXTURE": 1.6}, 1.6),
    }
    plan = [{"case": k, "mandatory": k == "SandiaD_C1_1.6_m2_tight_EDC"} for k in cases] + \
           [{"case": "SandiaD_C1_1.6_m2_tight_PaSR", "mandatory": True}]
    pk = S.package_summary(cases, plan)
    assert pk["by_factor"]["C1"]["1.6"]["verdicts"] == {F_: 1, P: 1}
    assert pk["by_factor"]["chem"]["tdac"]["criteria_pass"] == {"axis_T": "0/1", "NO": "0/1"}
    assert pk["by_factor"]["mesh"]["m2"]["worst_exceedance_min_median"] == [0.8, 0.8]
    (pair,) = pk["mesh_pairs"]
    assert pair["m1"] == "SandiaD_C1_1.6_m1_tight_EDC" and pair["same_failed_set"] is False
    assert pair["deviation_of_threshold_m2_minus_m1"]["NO: FIXTURE"] == pytest.approx(-0.5)
    pl = pk["plan"]
    assert pl["planned"] == 4 and pl["missing"] == ["SandiaD_C1_1.6_m2_tight_PaSR"] and pl["complete"] is False
    assert pl["mandatory"] == {"SandiaD_C1_1.6_m2_tight_EDC": P, "SandiaD_C1_1.6_m2_tight_PaSR": "нет в собранных файлах"}
    pv = S.package_verdict(cases)
    assert pv["L1_allowed"] and pv["case_for_L1"] == "SandiaD_C1_1.6_m2_tight_EDC"
    res = {"cases": cases, "package": dict(pv, **pk), "run_markers": {}}
    iss = " | ".join(S.collect_issues({**res, "cases": {}}))
    assert "нет 1: SandiaD_C1_1.6_m2_tight_PaSR" in iss and "провалены разные критерии" in iss
    assert "обязательный кейс SandiaD_C1_1.6_m2_tight_PaSR" in iss


def test_run_multi_job_without_tnf(tmp_path):
    """Прогон из двух задач calib-sandiaD-v2-pNN (FIXTURE): кейсы обеих задач, ключи, коды машин и цепочек, полнота."""
    rd = tmp_path / "FIXTURE_run_v2"
    j0, j1 = rd / f"{S.JOB_NAME}-v2-p00", rd / f"{S.JOB_NAME}-v2-p01"
    _fixture_case(j0, "SandiaD_C1_1.6_m2_tdac_EDC", comb="EDC", tol="0.003",
                  variant=_fixture_variant(mesh="m2", chem="tdac", comb="EDC"),
                  status={"case": "FIXTURE", "phase": "hot", "exit_code": 30})
    _fixture_case(j1, "SandiaD_C1_1.6_m1_tight_PaSR", variant=_fixture_variant())
    (j0 / "_DONE.json").write_text(json.dumps({"exit_code": 30, "phase": "command", "t_cmd": 10, "t_end": 70}))
    (j1 / "_DONE.json").write_text(json.dumps({"exit_code": 0, "phase": "done", "t_cmd": 10, "t_end": 20}))
    (j0 / "_chain_SandiaD_C1_1.6_m2_tdac_EDC.json").write_text(json.dumps(
        {"chain": "FIXTURE", "stage_a": {"case": "SandiaD_C1_1.6_m2_tdac_EDC", "exit_code": 30},
         "stage_b": {"case": "SandiaD_C1_1.6_m2_tight_EDC", "exit_code": 2}}))
    jobs = tmp_path / "FIXTURE_jobs.json"
    jobs.write_text(json.dumps({"criteria": {"sandiaD": FIXTURE_CRIT}}, ensure_ascii=False), encoding="utf-8")
    plan = tmp_path / "FIXTURE_plan.json"
    plan.write_text(json.dumps({"plan": {"cases": [{"case": "SandiaD_C1_1.6_m2_tdac_EDC"},
                                                   {"case": "SandiaD_C1_1.6_m1_tight_PaSR"},
                                                   {"case": "SandiaD_C1_1.6_m2_tight_EDC", "mandatory": True}]}}))
    out = tmp_path / "FIXTURE_out.json"
    res = S.run([rd], jobs, tmp_path / "FIXTURE_no_tnf", out, plan=plan)
    assert res["schema"] == "sandiaD_check/2" and res["status"] == "нет данных"
    assert set(res["cases"]) == {"SandiaD_C1_1.6_m2_tdac_EDC", "SandiaD_C1_1.6_m1_tight_PaSR"}
    assert res["cases"]["SandiaD_C1_1.6_m2_tdac_EDC"]["job"].endswith("-v2-p00")
    assert len(res["run_markers"]) == 2 and "run_marker" not in res
    assert all(c["verdict"] == S.VERDICT_NODATA_MODEL for c in res["cases"].values())
    pl = res["package"]["plan"]
    assert pl["missing"] == ["SandiaD_C1_1.6_m2_tight_EDC"] and pl["with_results"] == 0
    iss = " | ".join(res["issues"])
    assert "-v2-p00: задание завершилось с кодом 30" in iss
    assert "SandiaD_C1_1.6_m2_tight_EDC: код 2" in iss                     # цепочка: ступень tight
    assert "задание завершилось с кодом 0, хотя кейс не посчитан" in iss and "-v2-p01" in iss
    assert "фаза hot, код 30" in res["cases"]["SandiaD_C1_1.6_m2_tdac_EDC"]["reason"]
    # тот же кейс поштучно (--case) рядом с прогоном — ключи с задачей, без потери кейса
    res2 = S.run([rd], jobs, tmp_path / "FIXTURE_no_tnf", out, cases=[j1 / "SandiaD_C1_1.6_m1_tight_PaSR"])
    assert len(res2["cases"]) == 3 and any(k.startswith("case/") for k in res2["cases"])


def test_v2_chain_dry_run(tmp_path):
    """cfd/calib_v2_chain.sh --dry-run: ступень tight продолжает кейс tdac той же цепочки, сроки ступеней по доле."""
    import subprocess
    r = subprocess.run(["bash", str(HERE / "cfd" / "calib_v2_chain.sh"), "--c1", "1.6", "--mesh", "m2", "--comb", "PaSR",
                        "--np", "8", "--stages", "tdac,tight", "--init", "fdab", "--hot-a", "100", "--hot-b", "50",
                        "--deadline", "2000000000", "--share-a", "25", "--out", str(tmp_path), "--dry-run"],
                       capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, r.stderr
    a, b = r.stdout.strip().splitlines()
    assert "--chem tdac" in a and "--init fdab" in a and "--name SandiaD_C1_1.6_m2_tdac_PaSR" in a
    assert "--chem tight" in b and f"--init case:{tmp_path}/SandiaD_C1_1.6_m2_tdac_PaSR" in b
    assert "--stop-at 2000000000" in b
    ch = json.loads((tmp_path / "_chain_SandiaD_C1_1.6_m2_tdac_PaSR.json").read_text())
    assert ch["stage_a"]["deadline"] < ch["deadline"] and ch["dry_run"] is True
    bad = subprocess.run(["bash", str(HERE / "cfd" / "calib_v2_chain.sh"), "--c1", "FIXTURE", "--dry-run"],
                         capture_output=True, text=True, timeout=60)
    assert bad.returncode == 2


V2_JOBS = HERE / "jobs_calib_v2.json"


@pytest.mark.skipif(not V2_JOBS.exists(), reason="нет jobs_calib_v2.json")
def test_v2_package_plan_consistent():
    """Пакет v2: 24 кейса полного плана + контроль, обязательные в плане, каждый кейс плана ставится цепочкой задачи,
    имена задач — с префиксом JOB_NAME (их находит sandiaD_check), критерии — ссылка на неизменённые criteria.sandiaD."""
    import re as _re
    pk = json.loads(V2_JOBS.read_text(encoding="utf-8"))
    cases = pk["plan"]["cases"]
    names = [c["case"] for c in cases]
    assert len(names) == len(set(names)) == 25
    full = {(c["C1"], c["mesh"], c["chem"], c["comb"]) for c in cases if not c["control"]}
    assert len(full) == 24
    assert {"SandiaD_C1_1.6_m2_tight_EDC", "SandiaD_C1_1.6_m2_tight_PaSR"} <= {c["case"] for c in cases if c["mandatory"]}
    assert all(S.CASE_NAME_RE.match(n) for n in names)
    made = set()
    for j in pk["jobs"]:
        assert j["name"].startswith(S.JOB_NAME) and 20 <= j["max_min"] <= 720
        for m in _re.finditer(r"--c1 (\S+) --mesh (\S+) --comb (\S+) .*?--stages (\S+) --init (\S+)", j["command"]):
            c1, mesh, comb, stages, init = m.groups()
            made.add(f"SandiaD_C1_{c1}_{mesh}_tdac_{comb}" + ("_cold" if init == "cold" else ""))
            if "tight" in stages:
                made.add(f"SandiaD_C1_{c1}_{mesh}_tight_{comb}")
    assert made == set(names)
    assert pk["criteria_ref"]["sha256_core_stations_pass_if_then"] == CRITERIA_CORE_SHA256
    assert pk["plan_check"]["exit_code"] == 0



# ================================================================================== ревью 04.12.2026: ворота и пакет
def _stub_v2(hist, run=None, latest=6500.0, end=6500.0, last_chem=None):
    st = _health_stub(hist)
    st["latest_time"] = latest
    st["health"]["chemistry_iterations"]["last"] = int(last_chem if last_chem is not None else latest)
    st["verdict_stability"] = {"verdict_same": True, "previous": [{"max_drift_of_threshold": 0.01},
                                                                  {"max_drift_of_threshold": 0.002}]}
    st["variant_check"] = {"source": "_variant.json", "ok": True}
    st["variant"] = {"source": "_variant.json", "times": {"start": 5000, "chemistry_from": 5000, "end": end},
                     "run": run}
    return st


def test_stopped_early_blocks_pass():
    """Остановка по сроку (writeNow через 10 итераций после плановой записи, FIXTURE): раньше dT за короткий интервал
    (1,2 K) давал fields_steady, а stopped_early в воротах не был — «проходит». Теперь: скорость 60 K/500 итераций
    и флаг run_complete False."""
    hist = [{"time": 6250.0, "net_mass_over_inflow": 0.004, "max_abs_dT_K_per_500_iterations": 60.0},
            {"time": 6260.0, "net_mass_over_inflow": 0.004, "max_abs_dT_K_vs_prev": 1.2, "iterations_since_prev": 10.0,
             "max_abs_dT_K_per_500_iterations": 60.0}]
    sh = S.solver_health(_stub_v2(hist, {"stopped_early": True, "last_time": 6260.0}, latest=6260.0))
    assert sh["flags"]["run_complete"] is False and sh["flags"]["fields_steady"] is False
    assert "run_complete" in sh["pass_requires"]
    v, why = S.gate_verdict(S.VERDICT_PASS, sh["flags"])
    assert v == S.VERDICT_UNDEF and "run_complete" in why
    ok = [{"time": 6500.0, "net_mass_over_inflow": 0.004, "max_abs_dT_K_per_500_iterations": 4.9}]
    sh = S.solver_health(_stub_v2(ok, {"stopped_early": False, "last_time": 6500.0}))
    assert sh["flags"]["run_complete"] is True and S.gate_verdict(S.VERDICT_PASS, sh["flags"])[0] == S.VERDICT_PASS
    for run, latest in (({"stopped_early": False, "last_time": 6500.0}, 6250.0),     # запись не та
                        (None, 6500.0),                                               # блока run нет
                        ({"stopped_early": False, "last_time": 6000.0}, 6500.0),
                        ({"stopped_early": True, "last_time": 6500.0}, 6500.0),      # срок, запись совпала с концом
                        ({"last_time": 6500.0}, 6500.0)):                             # ключа stopped_early нет
        assert S.solver_health(_stub_v2(ok, run, latest=latest, last_chem=latest))["flags"]["run_complete"] is False
    assert "run_complete" not in S.solver_health(_health_stub(ok))["flags"]          # v1 без _variant.json


def test_fields_steady_is_rate_per_500_iterations():
    """Порог dT — скорость: 3 K за 250 итераций (tight) = 6 K/500 — не установилось (раньше проходило: 3 ≤ 5)."""
    for rate, ok in ((6.0, False), (5.0, True), (4.9, True)):
        h = [{"time": 6500.0, "net_mass_over_inflow": 0.0, "max_abs_dT_K_per_500_iterations": rate}]
        assert S.solver_health(_health_stub(h))["flags"]["fields_steady"] is ok


def test_chemistry_iterations_incomplete_flag():
    h = [{"time": 100.0, "net_mass_over_inflow": 0.0, "max_abs_dT_K_per_500_iterations": 0.0}]
    st = _health_stub(h)
    assert S.solver_health(st)["flags"]["chemistry_iterations_complete"] is True
    st["health"]["chemistry_iterations"]["last"] = 90
    assert S.solver_health(st)["flags"]["chemistry_iterations_complete"] is False


def test_sample_log_not_in_normal_end():
    h = [{"time": 100.0, "net_mass_over_inflow": 0.0, "max_abs_dT_K_per_500_iterations": 0.0}]
    st = _health_stub(h)
    st["health"]["tails"]["ends_with_End"] = {"log.reactingFoam": True, "log.sample": False}
    sh = S.solver_health(st)
    assert sh["flags"]["normal_end_all_logs"] is True and sh["logs_not_in_normal_end"] == ["log.sample"]
    st["health"]["tails"]["ends_with_End"]["log.reconstructPar"] = False
    assert S.solver_health(st)["flags"]["normal_end_all_logs"] is False


def _stab_case(tmp_path, times):
    tmp_path.mkdir(parents=True, exist_ok=True)
    for t in times:
        (tmp_path / str(t)).mkdir()
        (tmp_path / str(t) / "T").write_text("FIXTURE")
    return tmp_path


def test_verdict_stability_three_writes_and_initial_excluded(tmp_path, crit, monkeypatch):
    """Устойчивость — по трём записям (две предыдущие); начальная запись кейса (≤ times.chemistry_from) не в счёт."""
    monkeypatch.setattr(S, "read_field", lambda p, n, *a: {"internal": np.zeros(n)})
    e0 = ev(crit)
    monkeypatch.setattr(S, "evaluate", lambda *a, **k: e0)

    class FixtureSampler:                                         # FIXTURE: без триангуляции — evaluate подменён
        def __init__(self, *a, **k):
            self.linear = None

    monkeypatch.setattr(S, "FieldSampler", FixtureSampler)
    args = (e0, crit, fixture_exp(), {}, lambda Y: np.zeros(1), np.zeros((1, 2)), np.zeros((1, 4)), (0.0, 1.0), FIXTURE_D)
    c = _stab_case(tmp_path / "a", [5000, 5500, 6000, 6500])
    vs, evs = S.verdict_stability(c, *args, t_min=5000)
    assert [r["time"] for r in vs["previous"]] == [5500.0, 6000.0] and vs["verdict_same"] is True
    assert vs["items_deviation_pass_by_time"]["times"] == [5500.0, 6000.0, 6500.0]
    vs, _ = S.verdict_stability(c, *args, t_min=5500)               # одна предыдущая запись счёта — не проверено
    assert [r["time"] for r in vs["previous"]] == [6000.0] and vs["verdict_same"] is False
    vs, _ = S.verdict_stability(c, *args)                            # v1: без t_min — две последние предыдущие
    assert [r["time"] for r in vs["previous"]] == [5500.0, 6000.0]


def test_deviation_vector_skips_zero_ratio():
    e = {"criteria": [{"id": "CO_max", "items": [{"what": "FIXTURE ось", "deviation": 0.0, "threshold": 2.0}]},
                      {"id": "NO", "items": [{"what": "FIXTURE 30", "deviation": 2.0, "threshold": 2.5}]},
                      {"id": "axis_T", "items": [{"what": "FIXTURE T", "deviation": -50.0, "threshold": 100.0}]}]}
    d = S._deviation_vector(e)
    assert "CO_max: FIXTURE ось" not in d and d["axis_T: FIXTURE T"] == 0.5
    assert d["NO: FIXTURE 30"] == pytest.approx(math.log(2.0) / math.log(2.5))


def test_empty_patch_nonuniform_0(tmp_path):
    """reconstructPar 1912 пишет у пустого патча «value nonuniform 0;» — читается как пустой массив (FIXTURE)."""
    b = _hdr("volScalarField", "ascii") + b"dimensions [0 0 0 1 0 0 0];\ninternalField nonuniform List<scalar> 2(1 2);\n"
    b += b"boundaryField\n{\n    FIXTURE_empty { type calculated; value nonuniform 0; }\n"
    b += b"    FIXTURE_in { type fixedValue; value uniform 3; }\n}\n"
    p = tmp_path / "FIXTURE_T"
    p.write_bytes(b)
    f = S.read_field(p, 2, {"FIXTURE_empty": 0, "FIXTURE_in": 1})
    assert f["patches"]["FIXTURE_empty"]["value"].shape == (0,) and f["patches"]["FIXTURE_in"]["value"].tolist() == [3.0]


def test_initialSet_missing_species_is_mismatch(tmp_path):
    c = _fixture_case(tmp_path, "SandiaD_C1_1.6_m1_tight_PaSR", variant=_fixture_variant(), log_c1="1.6")
    chem = (c / "constant" / "chemistryProperties").read_text().replace("NO ; NO2 ; ", "")
    (c / "constant" / "chemistryProperties").write_text(chem)
    vc = S.variant_check(S.case_variant(c), S.effective_setup(c), S.chemistry_setup(c, 5170, 6500.0), 5170)
    assert vc["ok"] is False and any("NO" in m and "initialSet" in m for m in vc["mismatches"])


def test_plan_incomplete_when_case_without_results():
    cases = {"SandiaD_C1_1.6_m2_tight_EDC": {"variant": {"C1": 1.6, "mesh": "m2", "chem": "tight", "comb": "EDC"},
                                             "status": "нет результатов", "verdict": S.VERDICT_NODATA_MODEL}}
    pl = S.package_summary(cases, [{"case": "SandiaD_C1_1.6_m2_tight_EDC", "mandatory": True}])["plan"]
    assert pl["missing"] == [] and pl["without_results"] == ["SandiaD_C1_1.6_m2_tight_EDC"] and pl["complete"] is False


def _isat(decided_NO):
    return {"applies": True, "species_abs_tol_est": 3e-3, "T_tol_K_est": 1.0,
            "items": {"NO: FIXTURE z/D 30": {"decided": decided_NO},
                      "CO_max: FIXTURE ось": {"decided": "проходит при любом сдвиге"}}}


def test_package_requires_isat_decided():
    """Кейс «проходит» с пунктом NO в пределах допуска ISAT (tdac 0,003 при NO около 1e-4) L1 не разрешает; кейс tight
    с решёнными пунктами — разрешает (FIXTURE)."""
    P = S.VERDICT_PASS
    tdac = {"verdict": P, "C1": 1.44, "worst_exceedance": 0.3, "chemistry_sensitivity": _isat(S.UNDECIDED)}
    r = S.package_verdict({"FIXTURE_tdac": tdac})
    assert r["L1_allowed"] is False and r["verdict"] == S.VERDICT_UNDEF
    assert r["passing_not_eligible_isat"] == {"FIXTURE_tdac": ["NO: FIXTURE z/D 30"]}
    tight = {"verdict": P, "C1": 1.6, "worst_exceedance": 0.7, "chemistry_sensitivity": _isat("проходит при любом сдвиге")}
    r = S.package_verdict({"FIXTURE_tdac": tdac, "FIXTURE_tight": tight})
    assert r["L1_allowed"] and r["case_for_L1"] == "FIXTURE_tight" and r["C1_for_L1"] == 1.6     # не меньший worst
    iss = " | ".join(S.collect_issues({"cases": {}, "package": r, "run_markers": {}}))
    assert "FIXTURE_tdac: «проходит», но L1 не разрешает" in iss


def test_l1_template_reads_comb_cfd_and_changes():
    tpl = S.l1_template()
    assert tpl["comb"] == "EDC" and tpl["chem"] == "tdac" and tpl["tabulation_tolerance"] == 0.003
    assert tpl["C1"] == 1.44 and "по умолчанию" in tpl["C1_source"]
    ch = S.l1_changes({"C1": 1.6, "comb": "PaSR", "chem": "tight"}, tpl)
    assert len(ch) == 3 and ch[0].startswith("C1: калибровка 1.6")
    assert S.l1_changes({"C1": 1.44, "comb": "EDC", "chem": "tdac"}, tpl) == []
    assert S.l1_changes({"C1": 1.6}, {"source": None, "note": "FIXTURE"})[0].startswith("настройки L1 не прочитаны")


def test_issues_stopped_early_and_skipped_stage():
    case = {"status": "есть результаты", "artifacts": {"postProcessing": True, "logs": ["log.reactingFoam"]},
            "variant": {"run": {"stopped_early": True, "last_time": 6260.0, "end_time_requested": 6500.0,
                                "sample": "failed"}}}
    res = {"cases": {"FIXTURE_case": case}, "package": {}, "run_markers": {},
           "chains": {"FIXTURE/chain": {"stage_a": {"case": "FIXTURE_a", "exit_code": 33},
                                        "stage_b": {"case": "FIXTURE_b", "exit_code": 40,
                                                    "skipped": "FIXTURE tight не запущен"}}}}
    iss = " | ".join(S.collect_issues(res))
    assert "FIXTURE_case: счёт остановлен по сроку на итерации 6260.0 из 6500.0" in iss and "run_complete" in iss
    assert "FIXTURE_b: код 40 (FIXTURE tight не запущен)" in iss and "выборка sample не удалась" in iss


@pytest.mark.skipif(not (REAL_CASE / "5000" / "T").exists() or not (REAL_TNF / S.TNF_ZIP_NAME).exists(),
                    reason="нет кейса прогона или данных TNF")
def test_real_case_missing_phi_ydefault_and_rate(tmp_path):
    """Кейс прогона fdab (симлинки) с правками FIXTURE: у записи 4900 нет phi (как у записи 0 холодного старта) —
    баланс массы None, без падения; в записи 5000 нет CO — CO берётся из Ydefault (uniform 0,001, FIXTURE), а не 0;
    скорость dT = max|ΔT| · 500 / 100 итераций."""
    case = tmp_path / "SandiaD_C1_1.44"
    case.mkdir()
    for p in REAL_CASE.iterdir():
        if p.name in ("constant", "system", "TDAC", "4800") or p.name.startswith(("log.", "_")):
            (case / p.name).symlink_to(p)
    for name, skip in (("0.orig", "Ydefault"), ("4900", "phi"), ("5000", "CO")):
        (case / name).mkdir()
        for f in (REAL_CASE / name).iterdir():
            if f.name != skip:
                (case / name / f.name).symlink_to(f)
    yd = (REAL_CASE / "0.orig" / "Ydefault").read_text().replace("internalField   uniform 0;",
                                                                   "internalField   uniform 0.001;")
    assert "uniform 0.001;" in yd
    (case / "0.orig" / "Ydefault").write_text(yd)
    crit_ = S.parse_criteria(json.loads(JOBS.read_text(encoding="utf-8"))["criteria"]["sandiaD"])
    out = S.analyse_case(case, crit_, S.load_tnf(REAL_TNF, crit_["stations"]))
    hist = {r["time"]: r for r in out["health"]["history_last_writes"]}
    assert hist[4900.0]["net_mass_over_inflow"] is None and hist[5000.0]["net_mass_over_inflow"] is not None
    r5 = hist[5000.0]
    assert r5["iterations_since_prev"] == 100.0
    assert r5["max_abs_dT_K_per_500_iterations"] == pytest.approx(5 * r5["max_abs_dT_K_vs_prev"], rel=1e-5)
    assert any("CO нет в записи 5000" in w and "0.001" in w for w in out.get("warnings", []))
    co_ax = next(i for c in out["criteria"] if c["id"] == "CO_max" for i in c["items"] if "ось" in i["what"])
    assert co_ax["model"] == pytest.approx(1e-3, rel=1e-6)
    assert out["solver_health"]["flags"]["fields_steady"] is False


MAKE_JOBS = HERE / "make_jobs_l123.py"


@pytest.mark.skipif(not V2_JOBS.exists(), reason="нет jobs_calib_v2.json")
def test_v2_package_matches_generator():
    """jobs_calib_v2.json совпадает с пересборкой make_jobs_l123.pkg_calib_v2 (без plan_check — его пишет runner.py
    plan): правка генератора без пересборки файла ловится."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("make_jobs_l123_FIXTURE", MAKE_JOBS)
    mj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mj)
    pk = json.loads(V2_JOBS.read_text(encoding="utf-8"))
    pk.pop("plan_check")
    gen = json.loads(json.dumps(mj.pkg_calib_v2(pk["estimate"]["parts"]), ensure_ascii=False))
    assert gen == pk
