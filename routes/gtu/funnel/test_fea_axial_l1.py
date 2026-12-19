"""Осевые диски турбины L1 v3.6 в CalculiX (fea_axial_l1.py, итоги l1_v36_fea_axial*.json, раздел README).

Проверки:
  a. построитель случая: профиль - равнопрочный Стодолы аналитически (ρ - make_model.MAT, ω - частота уровня 1, не из самой
     записи диска), равновесие полудиска с σr = σθ = σ_d; давление на ободе = тяга лопаток / площадь торца; на FIXTURE-диске из
     самой strength_l1.disc_axial тяга - из массы лопаток; поле температур; материал - как быстрая модель;
  b. проверка способа: числа JSON - пересчёт признака прохода, повтор тонкого диска в ccx (без ccx - пропуск);
  c. итог: повтор ccx для двух дисков (без ccx - пропуск); огибающая полосы - наименьшее из трёх полей; сводки - независимым
     пересчётом по списку дисков и функцией модуля;
  d. повторное слияние: файл итога = d0ff как есть + осевые диски огибающей; счёт допустимых и отсеянных - независимо по CSV и
     итогам; отобранные - допустимые; чувствительность - функцией модуля во временной папке;
  e. пересчёт точки уровня 1 (диск j из top50) совпадает с записанным; входы (sha256) - текущие файлы;
  f. README: числа раздела «Осевые диски турбины в CalculiX» равны JSON.
Придуманные числа - FIXTURE (правило 18). Запуск: python3 -m pytest -q -p no:cacheprovider test_fea_axial_l1.py"""
import csv
import hashlib
import json
import math
import os
import re
import shutil
import sys
from collections import Counter

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fea_axial_l1 as FA        # noqa: E402
import make_model as MK          # noqa: E402
import merge_l1 as MG            # noqa: E402
import strength_l1 as ST         # noqa: E402

REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
DOC = json.load(open(FA.OUT, encoding="utf-8"))
RES = json.load(open(FA.OUT_RESULTS, encoding="utf-8"))
RM = json.load(open(FA.OUT_REMERGE, encoding="utf-8"))
D0FF = json.load(open(FA.FEA36, encoding="utf-8"))
ROWS = {int(r["j"]): r for r in csv.DictReader(open(FA.CSV36, encoding="utf-8"))}
TOP = {int(v["j"]): v for v in json.load(open(FA.TOP50, encoding="utf-8"))["selected"]}
NEED_CCX = pytest.mark.skipif(shutil.which("ccx") is None, reason="нет ccx - повтор CalculiX пропущен")
LIFE_MIN, BURST_MIN = 25000.0, 1.0


def _disc(j=3656, kind="turb"):
    return TOP[j]["strength"][kind]["disc"]


# =========================================================================== a. построитель случая
@pytest.mark.parametrize("j,kind", [(3656, "turb"), (3656, "pt"), (64, "turb"), (64, "pt")])
def test_profile_is_stodola_equal_strength(j, kind):
    """t(r)/t(0) = exp(-ρω²r²/(2σ_d)) с ρ из make_model.MAT и ω из частоты уровня 1 (CSV n_rpm для турбины, n_pkg точки для СТ),
    t(R) = t_обода записи; равновесие полудиска плоского диска при σr = σθ = σ_d: σ_d·∫t dr = σ_d·t_об·R + ρω²∫r²t dr"""
    disc = _disc(j, kind)
    rho = MK.MAT[disc["material"]]["rho"]
    import funnel_space as FS
    n = float(ROWS[j]["n_rpm"]) if kind == "turb" else FS.target("KV-3")["n_pkg"]     # СТ - частота пакета (funnel_l1.strength)
    om = 2 * math.pi * n / 60
    sd = disc["sigma_d_MPa"] * 1e6
    rs, t = FA.profile(disc)
    R = disc["R"]
    assert rs[0] == 0.0 and rs[-1] == pytest.approx(R, rel=1e-15) and len(rs) == FA.N_PROF
    for r, tk in zip(rs, t):
        assert tk / t[0] == pytest.approx(math.exp(-rho * om ** 2 * r * r / (2 * sd)), rel=2e-3)   # округление записи (5 знаков)
    assert t[-1] == pytest.approx(disc["t_rim"], rel=1e-12) and t[0] == pytest.approx(disc["t_hub"], rel=1e-3)
    # равновесие полудиска (Симпсон по мелкой сетке аналитического профиля)
    g = FA.geometry(disc)
    m = 2000
    h = R / m
    w = [1 if k in (0, m) else (4 if k % 2 else 2) for k in range(m + 1)]
    tt = [g["t_hub"] * math.exp(-g["a"] * (k * h / R) ** 2) for k in range(m + 1)]
    i0 = sum(wk * tk for wk, tk in zip(w, tt)) * h / 3
    i2 = sum(wk * (k * h) ** 2 * tk for k, (wk, tk) in enumerate(zip(w, tt))) * h / 3
    assert sd * i0 == pytest.approx(sd * g["t_rim"] * R + g["rho"] * g["omega"] ** 2 * i2, rel=1e-9)


def test_rim_load_is_blade_pull_from_disc_axial():
    """диск из самой быстрой модели (strength_l1.disc_axial, входы FIXTURE): тяга лопаток F = m·ω²·Dm/2 из массы лопаток, давление
    случая на торце обода = F / (2πR·t_об) = σ_d, ρ и частота случая = входам disc_axial"""
    rho, n, Dm, H, m_bl, T_rim = 8190.0, 16000.0, 0.42, 0.06, 3.5, 600.0      # FIXTURE
    dk = ST.disc_axial(rho, n, Dm, H, m_bl, T_rim, "IN718_forged", -161.4)     # FIXTURE: входы выдуманы
    om = 2 * math.pi * n / 60
    F = m_bl * om ** 2 * Dm / 2
    g = FA.geometry(dk)
    c = FA.make_case(dk, 0.0, "fixture")
    assert g["F_blades_N"] == pytest.approx(F, rel=1e-12)
    assert c["rim"]["p_MPa"] * 1e6 * 2 * math.pi * dk["R"] * c["profile"]["t"][-1] == pytest.approx(F, rel=1e-12)
    assert c["rim"]["p_MPa"] == pytest.approx(dk["sigma_d_MPa"], rel=1e-12)
    assert g["rho"] == pytest.approx(rho, rel=1e-12) and c["rpm"] == pytest.approx(n, rel=1e-12)
    assert c["material"]["density"] == pytest.approx(rho, rel=1e-12)


def test_case_builder_all_discs():
    """у всех 366 дисков ρ случая (2σ_d·a/U²) = плотность сплава make_model.MAT, частота случая (U/R) = частота уровня 1 (CSV n_rpm
    для ГТ, n_pkg для СТ): запись диска согласована с профилем Стодолы"""
    for d in DOC["discs"]:
        assert d["rho_make_model"] == MK.MAT[d["disc"]["material"]]["rho"]
        assert d["rho"] == pytest.approx(d["rho_make_model"], rel=1e-4), d["key"]
        assert d["rpm"] == pytest.approx(d["rpm_level1"], rel=1e-4), d["key"]
        if d["kind"] == "turb":
            # частота пересчитанной точки против CSV (округление CSV до 1 об/мин и осей до 6 знаков): до 3,5e-5
            assert d["rpm_level1"] == pytest.approx(float(ROWS[d["j"]]["n_rpm"]), rel=1e-4)
        g = FA.geometry(d["disc"])
        assert g["p_rim_MPa"] == pytest.approx(d["disc"]["sigma_d_MPa"], rel=1e-12)
        assert d["F_blades_N"] == pytest.approx(g["F_blades_N"], rel=1e-5)


def test_field_texts():
    """вердикт назван только у поля MAIN; поля и полоса - как в модуле"""
    m = DOC["method"]
    assert m["main"] == FA.MAIN == "envelope" and list(m["fields"]) == list(FA.FIELDS) + [FA.MAIN]
    assert m["fields"] == {f: FA.FIELD_TEXT[f] for f in m["fields"]}          # текст модуля = текст итога
    for f, t in m["fields"].items():
        assert ("(вердикт)" in t) == (f == FA.MAIN), (f, t)
        assert not t.endswith("вердикт") or f == FA.MAIN, (f, t)


@pytest.mark.parametrize("drop", [0.0, 129.4, 240.0])                    # FIXTURE: перепады выдуманы
def test_temperature_field_quadratic(drop):
    disc = _disc()
    c = FA.make_case(disc, drop, "fixture")
    rs, T = c["T_C"]["r"], c["T_C"]["T"]
    assert T[-1] == pytest.approx(disc["T_rim_C"]) and T[0] == pytest.approx(disc["T_rim_C"] - drop)
    for r, Tk in zip(rs, T):
        assert Tk == pytest.approx(disc["T_rim_C"] - drop * (1 - (r / disc["R"]) ** 2), abs=1e-9)


def test_material_as_fast_model():
    """свойства IN-713C (σв без сдвига, как strength_l1._uts), сдвиг кривой dT_cap записи - в creep_l1"""
    disc = _disc()
    m = FA.make_case(disc, 0.0, "fixture")["material"]
    base = json.load(open(FA.MATERIALS, encoding="utf-8"))["in713c"]
    assert m["uts_MPa"] == base["uts_MPa"] and m["E_GPa"] == base["E_GPa"] and m["alpha_mean_1e6"] == base["alpha_mean_1e6"]
    assert m["creep_l1"]["dT_cap"] == disc["dT_cap"] == -161.4
    uts, _ = ST._uts("in713c", disc["T_rim_C"])
    assert disc["uts_MPa"] == pytest.approx(uts, rel=1e-6)
    f = FA.fast(disc)
    assert f["burst_recalc"] == pytest.approx(disc["burst_margin_120"], rel=1e-4)
    life, _ = ST.rupture_hours(disc["sigma_d_MPa"], disc["T_rim_C"], disc["dT_cap"])
    assert f["life_h"] == pytest.approx(life) and (disc["governed_by"] != "длительная прочность" or life == pytest.approx(25000.0, rel=2e-3))


def test_hub_drops_from_thermal_file():
    th = json.load(open(FA.THERMAL, encoding="utf-8"))
    d = FA.hub_drops()
    for kind in ("turb", "pt"):
        xs = sorted(x["thermal"]["solid_purge"]["summary"]["dT_rim_hub_K"] for x in th["discs"] if x["kind"] == kind)
        n = len(xs)
        med = xs[n // 2] if n % 2 else 0.5 * (xs[n // 2 - 1] + xs[n // 2])
        assert (d[kind]["lo"], d[kind]["hi"], d[kind]["n"]) == (xs[0], xs[-1], n) and d[kind]["med"] == pytest.approx(med)
    assert DOC["method"]["hub_drop_K"]["band"] == json.loads(json.dumps(d))
    assert FA.field_drop("iso", "pt", d) == 0.0 and FA.field_drop("l2", "turb", d) == 200.0
    with pytest.raises(ValueError):
        FA.field_drop("FIXTURE", "turb", d)


def test_plan_is_default_and_runs_no_ccx(monkeypatch, capsys):
    def boom(*a, **k):
        raise AssertionError("план не должен звать ccx")
    monkeypatch.setattr(FA.DK, "run_case", boom)
    assert FA.main([]) == 0
    assert "AWS не нужен" in capsys.readouterr().out


# =========================================================================== b. проверка способа
def test_method_check_numbers():
    mc = DOC["method_check"]
    thin = [x for x in mc["rows"] if x["thickness_scale"] < 1]
    real = [x for x in mc["rows"] if x["thickness_scale"] == 1]
    assert len(thin) == len(real) == 4 and mc["passed"] is True
    assert mc["max_thin_dev_web"] == max(x["mid_dev_web"] for x in thin) <= FA.METHOD_TOL == 5e-3
    ok = (all(x["mid_dev_web"] <= mc["tol"]["mid_dev_web"] for x in thin)
          and all(abs(x["hoop_mean_over_sigma_d"] - 1) <= mc["tol"]["hoop_mean"] for x in mc["rows"])
          and all(abs(x["burst_margin_120"] / x["burst_fast"] - 1) <= mc["tol"]["burst_vs_fast"] for x in mc["rows"]))
    assert ok
    # диск настоящей толщины - отклонение растёт с толщиной ступицы: толстый диск турбины - десятки процентов
    by = {(x["disc"], x["mesh"]["nr"]): x for x in real}
    t = by[("j3656:aturb", 80)]
    p = by[("j3656:apt", 80)]
    assert t["t_hub_over_R"] > p["t_hub_over_R"] and t["mid_dev_web"] > 10 * p["mid_dev_web"]


@NEED_CCX
def test_method_check_thin_disc_rerun():
    row = next(x for x in DOC["method_check"]["rows"] if x["disc"] == "j3656:apt" and x["thickness_scale"] < 1 and x["mesh"]["nr"] == 80)
    r = FA.run_one(FA.make_case(_disc(3656, "pt"), 0.0, "test_mc", FA.MESH, FA.THIN_SCALE))
    assert r["mid_dev_web"] == pytest.approx(row["mid_dev_web"], rel=1e-4)
    assert r["burst_margin_120"] == pytest.approx(row["burst_margin_120"], rel=1e-6)


# =========================================================================== c. итог
@NEED_CCX
def test_results_reproducible():
    keys = [DOC["discs"][0]["key"], next(d["key"] for d in DOC["discs"] if d["source"] == "replay" and d["part"] == "apt")]
    out = FA.verify(keys=keys)
    assert len(out) == 4 and all(x["ok"] for x in out), out


def test_envelope_is_min_of_band():
    for d in DOC["discs"]:
        lives = [(d["fields"][f]["life_local_h"] if d["fields"][f]["life_local_h"] is not None else math.inf, f) for f in FA.BAND]
        bursts = [(d["fields"][f]["burst_margin_120"], f) for f in FA.BAND]
        lv, lf = min(lives)
        assert (d["envelope"]["life_local_h"] if d["envelope"]["life_local_h"] is not None else math.inf) == lv
        assert d["envelope"]["life_by"] == lf
        assert d["envelope"]["burst_margin_120"] == min(bursts)[0]
        assert d["envelope"] == FA.envelope(d["fields"])


def _recount(field):
    """независимый пересчёт сводки поля по списку дисков"""
    bmin = BURST_MIN - 1e-3 if field == "iso" else BURST_MIN
    disc_fail = Counter()
    var_life, var_burst, var_x2 = set(), set(), set()
    for d in DOC["discs"]:
        r = d["envelope"] if field == "envelope" else d["fields"][field]
        life, b = r["life_local_h"], r["burst_margin_120"]
        if life is not None and life < LIFE_MIN:
            disc_fail[(d["part"], "life")] += 1
            var_life.add(d["j"])
        if life is not None and life < 2 * LIFE_MIN:
            var_x2.add(d["j"])
        if b is not None and b < bmin:
            disc_fail[(d["part"], "burst")] += 1
            var_burst.add(d["j"])
    bad = var_life | var_burst
    arch = Counter(ROWS[j]["arch"] for j in bad)
    return disc_fail, var_life, var_burst, var_x2, bad, arch


@pytest.mark.parametrize("field", list(FA.FIELDS) + ["envelope"])
def test_summary_recount(field):
    disc_fail, var_life, var_burst, var_x2, bad, arch = _recount(field)
    for s in (DOC["summary"][field], FA.summarize(DOC["discs"], {int(j): dict(arch=r["arch"]) for j, r in ROWS.items()}, [field])[field]):
        assert s["variants_fail"] == len(bad) and s["variants_fail_life"] == len(var_life) and s["variants_fail_burst"] == len(var_burst)
        assert s["variants_fail_life_x2"] == len(var_x2) and s["fail_j"] == sorted(bad) and s["fail_by_arch"] == dict(arch)
        rows = [(d, d["envelope"] if field == "envelope" else d["fields"][field]) for d in DOC["discs"]]
        lr = {d["key"]: r["life_local_h"] / d["fast"]["life_h"] for d, r in rows}
        br = [r["burst_margin_120"] / d["fast"]["burst_margin_120"] for d, r in rows]
        assert s["discs_life_below_fast"] == sum(1 for x in lr.values() if x < 1)
        assert s["discs_burst_below_fast"] == sum(1 for x in br if x < 1 - 1e-3)
        assert s["discs_life_extrapolated"] == sum(1 for d, r in rows
                                                   if (d["fields"][r["life_by"]] if field == "envelope" else r)["life_extrapolated"])
        for part in ("aturb", "apt"):
            xs = sorted(x for k, x in lr.items() if k.endswith(":" + part))
            m = len(xs)
            med = xs[m // 2] if m % 2 else 0.5 * (xs[m // 2 - 1] + xs[m // 2])
            st = s["life_over_fast_by_part"][part]
            assert st["n"] == m and st["min"] == pytest.approx(xs[0], rel=1e-4) and st["max"] == pytest.approx(xs[-1], rel=1e-4)
            assert st["median"] == pytest.approx(med, rel=1e-4)
        assert s["burst_over_fast"]["min"] == pytest.approx(min(br), rel=1e-4)
        for part in ("aturb", "apt"):
            assert s["discs"][part].get("fail_life", 0) == disc_fail[(part, "life")]
            assert s["discs"][part].get("fail_burst", 0) == disc_fail[(part, "burst")]
            assert s["discs"][part]["n"] == sum(1 for d in DOC["discs"] if d["part"] == part)


def test_iso_burst_equals_fast_model():
    """при равномерной температуре запас при 120 % CalculiX = быстрой модели (равновесие полудиска): у всех дисков в пределах 1e-3"""
    worst = max(abs(d["fields"]["iso"]["burst_margin_120"] / d["fast"]["burst_margin_120"] - 1) for d in DOC["discs"])
    assert worst <= FA.BURST_ISO_TOL
    assert all(d["fields"]["iso"]["equilibrium_ok"] for d in DOC["discs"])
    assert all(d["fields"][f]["equilibrium_ok"] for d in DOC["discs"] for f in FA.FIELDS)


def test_variants_complete():
    v = DOC["variants"]
    recs = MG.load_csv_recs(FA.CSV36)
    MG.apply_fea_results(recs, FA.FEA36)
    feas = sorted(r["j"] for r in recs if r["feasible"])
    assert v["n"] == v["expected"] == len(feas) == 183 and not v["dropped"]
    assert sorted({d["j"] for d in DOC["discs"]}) == feas
    assert len(DOC["discs"]) == v["discs"] == sum(1 + (int(ROWS[j]["rotors"]) == 2) for j in feas)
    assert {d["j"] for d in DOC["discs"] if d["source"] == "top50"} == set(feas) & set(TOP)


def test_thickness_table():
    tab = DOC["thickness_iso"]
    assert sum(x["n"] for x in tab) == len(DOC["discs"])
    assert sum(x["fail_life"] for x in tab) == sum(DOC["summary"]["iso"]["discs"][p].get("fail_life", 0) for p in ("aturb", "apt"))
    assert tab == FA.thickness_table(DOC["discs"], "iso") or json.loads(json.dumps(FA.thickness_table(DOC["discs"], "iso"))) == tab


def test_case_fields_slim_and_flags():
    """поля случая в JSON - CASE_KEEP + перепад; пометки disk.py - сводкой по всем случаям основного счёта"""
    keep = set(FA.CASE_KEEP) | {"hub_drop_K"}
    for d in DOC["discs"]:
        assert set(d["fields"]) == set(FA.FIELDS)
        for f in FA.FIELDS:
            assert set(d["fields"][f]) == keep, (d["key"], f)
            assert d["fields"][f]["hub_drop_K"] == pytest.approx(
                FA.field_drop(f, d["kind"], DOC["method"]["hub_drop_K"]["band"]), rel=1e-6)
    fl = DOC["flags"]
    assert fl["n_cases"] == len(DOC["discs"]) * len(FA.FIELDS) == DOC["timings"]["ccx_cases"]
    assert all(0 < it["n"] <= fl["n_cases"] and (it["cases"] is None) == (it["n"] == fl["n_cases"]) for it in fl["items"])


def test_fast_model_record_consistent():
    """быстрая модель в итоге = пересчёт по записи диска (запас при 120 %, ресурс кривой уровня 1)"""
    for d in DOC["discs"]:
        f = FA.fast(d["disc"])
        assert d["fast"]["life_h"] == pytest.approx(f["life_h"], rel=1e-6)
        assert d["fast"]["burst_margin_120"] == d["disc"]["burst_margin_120"]
        assert d["fast"]["burst_recalc"] == pytest.approx(d["disc"]["burst_margin_120"], rel=2e-4)
        if d["disc"]["governed_by"] == "длительная прочность":
            assert f["life_h"] == pytest.approx(LIFE_MIN, rel=2e-3)
        else:
            assert f["life_h"] >= LIFE_MIN * (1 - 2e-3)


# =========================================================================== d. повторное слияние
def test_results_file_is_d0ff_plus_envelope():
    items = RES["results"]
    n0 = len(D0FF["results"])
    assert items[:n0] == D0FF["results"]
    ax = {it["key"]: it["result"] for it in items[n0:]}
    assert set(ax) == {d["key"] for d in DOC["discs"]} and all(k.split(":")[1] in ("aturb", "apt") for k in ax)
    assert not set(ax) & {it["key"] for it in D0FF["results"]}
    for d in DOC["discs"]:
        assert ax[d["key"]]["life_local_h"] == d["envelope"]["life_local_h"]
        assert ax[d["key"]]["burst_margin_120"] == d["envelope"]["burst_margin_120"]
    assert DOC["outputs"]["results"]["sha256"] == hashlib.sha256(open(FA.OUT_RESULTS, "rb").read()).hexdigest()
    assert DOC["outputs"]["remerge"]["sha256"] == hashlib.sha256(open(FA.OUT_REMERGE, "rb").read()).hexdigest()
    assert RM["inputs"]["fea_results_sha256"] == DOC["outputs"]["results"]["sha256"]


def _feasible_after(axial_res, burst_ax=BURST_MIN):
    """независимо: допустимые CSV минус отказ CalculiX d0ff (ресурс < 25 000 ч или запас < 1,0) минус отказ осевого диска"""
    bad = set()
    for it in D0FF["results"]:
        r = it.get("result") or {}
        if (r.get("life_local_h") is not None and r["life_local_h"] < LIFE_MIN) or \
                (r.get("burst_margin_120") is not None and r["burst_margin_120"] < BURST_MIN):
            bad.add(int(it["key"].split(":")[0][1:]))
    life_ax, burst_ax_bad = set(), set()
    for k, r in axial_res.items():
        j = int(k.split(":")[0][1:])
        if r["life_local_h"] is not None and r["life_local_h"] < LIFE_MIN:
            life_ax.add(j)
        if r["burst_margin_120"] is not None and r["burst_margin_120"] < burst_ax:
            burst_ax_bad.add(j)
    feas0 = {j for j, r in ROWS.items() if r["feasible"] == "1"}
    return feas0, feas0 - bad - life_ax - burst_ax_bad, (feas0 & (bad | life_ax)), feas0 & burst_ax_bad


def test_remerge_counts_independent():
    ax = {d["key"]: d["envelope"] for d in DOC["discs"]}
    feas0, feas1, life_rej, burst_rej = _feasible_after(ax)
    c = RM["counts"]
    assert c["feasible_before"] == len(feas0) == 205 and c["feasible_after"] == len(feas1)
    assert c["rejected_now"] == len(feas0 - feas1) and c["rejected_life"] == len(life_rej) and c["rejected_burst"] == len(burst_rej)
    prior = [j for j, r in ROWS.items() if r["div_rank"] not in ("", None)]
    assert c["prior_top50_rejected"] == sum(1 for j in prior if j not in feas1)
    sel = [r["j"] for r in RM["selected_after"]]
    assert set(sel) <= feas1 and c["selected_after"] == len(sel) == min(50, len(feas1))
    assert {r["j"] for r in RM["rejected"]} == feas0 - feas1
    assert DOC["remerge"]["main"]["feasible_after"] == c["feasible_after"] and DOC["remerge"]["main"]["selected_j"] == sel


def test_vs_life_remerge_independent():
    """отбор после осевых дисков против отбора после d0ff - независимо по спискам selected_j и l1_v36_fea_life_remerge.json"""
    prev = [r["j"] for r in json.load(open(FA.REMERGE36, encoding="utf-8"))["selected_after"]]
    allsel = dict(DOC["remerge"]["sensitivity"], envelope=DOC["remerge"]["main"])
    assert set(DOC["remerge"]["vs_life_remerge"]) == set(allsel)
    for f, cnt in allsel.items():
        x = DOC["remerge"]["vs_life_remerge"][f]
        now = cnt["selected_j"]
        assert x["prev_selected"] == len(prev) == 50
        assert x["overlap"] == len(set(prev) & set(now)) == len(prev) - len(x["dropped"])
        assert x["dropped"] == [j for j in prev if j not in now] and x["added"] == [j for j in now if j not in prev]
    assert DOC["remerge"]["main"]["selected_j"] == [r["j"] for r in RM["selected_after"]]


def test_remerge_rerun_from_results(tmp_path):
    """повторное слияние по записанному файлу итога даёт тот же отбор (код merge_l1 как есть)"""
    d = MG.remerge_csv(FA.CSV36, FA.OUT_RESULTS, str(tmp_path / "r.json"), ver=FA.VER)
    assert FA.remerge_counts(d) == DOC["remerge"]["main"]
    assert [r["j"] for r in d["selected_after"]] == [r["j"] for r in RM["selected_after"]]


@pytest.mark.parametrize("field", ["iso", "med", "l2"])
def test_remerge_sensitivity(field, tmp_path):
    s = DOC["remerge"]["sensitivity"][field]
    ax = {d["key"]: d["fields"][field] for d in DOC["discs"]}
    feas0, feas1, life_rej, burst_rej = _feasible_after(ax, BURST_MIN - (1e-3 if field == "iso" else 0.0))
    assert s["feasible_after"] == len(feas1) and s["rejected_life"] == len(life_rej) and s["rejected_burst"] == len(burst_rej)
    assert FA.remerge_tmp(DOC["discs"], field, D0FF, str(tmp_path)) == s


# =========================================================================== e. пересчёт точки, входы
def test_replay_matches_stored():
    rp = DOC["replay"]
    assert rp["compared_with_top50"] == 2 * len({d["j"] for d in DOC["discs"] if d["source"] == "top50"}) == 90
    assert rp["max_rel_diff"] <= 1e-3
    assert rp["flags"] == {k: v for k, v in json.load(open(FA.JOBS_L1, encoding="utf-8"))["rules_v36"].items() if k in rp["flags"]}


def test_replay_one_point_fresh():
    j = 504
    jj, x = FA._replay_one(ROWS[j])
    assert jj == j and x["ok"] and not x["bad"]
    for kind in ("turb", "pt"):
        d, k = FA.disc_diff(TOP[j]["strength"][kind]["disc"], x["strength"][kind]["disc"])
        assert d <= 1e-3, (kind, k, d)


def test_inputs_sha():
    for it in DOC["inputs"]:
        p = os.path.join(REPO, it["file"])
        assert hashlib.sha256(open(p, "rb").read()).hexdigest() == it["sha256"], it["file"]


def test_d0ff_inputs_unchanged():
    """итог d0ff и прежнее повторное слияние не тронуты (их sha256 - в l1_v36_fea_life_remerge.json)"""
    prev = json.load(open(FA.REMERGE36, encoding="utf-8"))["inputs"]
    assert hashlib.sha256(open(FA.FEA36, "rb").read()).hexdigest() == prev["fea_results_sha256"]
    assert hashlib.sha256(open(FA.CSV36, "rb").read()).hexdigest() == prev["csv_sha256"]


# =========================================================================== f. README
def _section():
    text = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()
    head = "### Осевые диски турбины в CalculiX (L1 v3.6, локально)"
    assert text.count(head) == 1
    s = text.split(head, 1)[1]
    return re.split(r"\n#{2,3} ", s, maxsplit=1)[0]


def _ru(x, nd=0):
    s = f"{x:,.{nd}f}".replace(",", " ").replace(".", ",")
    return s


def _pl(n, one, few, many):
    n = abs(int(n))
    return one if (n % 10 == 1 and n % 100 != 11) else (few if (2 <= n % 10 <= 4 and not 12 <= n % 100 <= 14) else many)


def _pct(x, nd=1):
    return _ru(x * 100, nd) + " %"


def _missing(want, s):
    return [w for w in want if w not in s]


def test_readme_method_numbers():
    """способ, проверка способа, пересчёт: числа раздела = JSON"""
    s = " ".join(_section().split())                      # переносы строк раздела - как пробелы
    v, mc, rp, tm = DOC["variants"], DOC["method_check"], DOC["replay"], DOC["timings"]
    band = DOC["method"]["hub_drop_K"]["band"]
    rows = {(x["disc"], x["thickness_scale"], x["mesh"]["nr"]): x for x in mc["rows"]}
    t, p = rows[("j3656:aturb", 1.0, 80)], rows[("j3656:apt", 1.0, 80)]
    want = [f"у всех {v['n']} допустимых", f"{tm['workers']} процесса, {_ru(tm['total_s'])} с",
            f"ГТ: {band['turb']['n']} дисков, {_ru(band['turb']['lo'], 1)} / {_ru(band['turb']['med'], 1)} / {_ru(band['turb']['hi'], 1)} K",
            f"СТ: {band['pt']['n']} дисков, {_ru(band['pt']['lo'], 1)} / {_ru(band['pt']['med'], 1)} / {_ru(band['pt']['hi'], 1)} K",
            f"Δ = {_ru(DOC['method']['hub_drop_K']['l2'])} K",
            f"все {v['n']} допустимых после d0ff, у каждого диск ГТ и диск СТ: {v['discs']} дисков, {tm['ccx_cases']} расчётов ccx (5 полей)",
            f"ещё {DOC['mesh_convergence']['n']} на мелкой сетке", f"{v['from_top50']} — из `funnel_l1_top50`, {v['replayed']} — пересчётом",
            f"top50 на {rp['compared_with_top50']} дисках", f"расхождение {_pct(rp['max_rel_diff'], 3)}",
            f"толщиной × {_ru(mc['thin_scale'], 2)}", f"не больше чем на {_pct(mc['max_thin_dev_web'], 2)} на полотне",
            f"допуск {_pct(mc['tol']['mid_dev_web'], 1)}", "Проверка пройдена" if mc["passed"] else "НЕ ПРОЙДЕНА",
            f"(t_ст/R = {_ru(t['t_hub_over_R'], 2)}) отклонение от σ_d на полотне {_pct(t['mid_dev_web'], 0)}, пик Мизеса "
            f"{_ru(t['vm_max_over_sigma_d'], 2)} σ_d в центре и ресурс {_ru(t['life_local_h'])} ч вместо {_ru(t['life_fast_h'])} ч",
            f"(t_ст/R = {_ru(p['t_hub_over_R'], 2)}) — {_pct(p['mid_dev_web'], 1)}, {_ru(p['vm_max_over_sigma_d'], 2)} σ_d и {_ru(p['life_local_h'])} ч"]
    # сверка кривой disk.py (IN-713C без сдвига) с кривой уровня 1 по материалам, поле iso
    g = {}
    for d in DOC["discs"]:
        r = d["fields"]["iso"]
        g.setdefault((d["disc"]["material"], d["disc"]["dT_cap"]), []).append(r["life_in713c_h"] / r["life_local_h"])
    k = {m: (dT, sorted(x)) for (m, dT), x in g.items()}
    assert set(k) == {"K418", "CM247LC", "IN718_forged", "IN718"} and sum(len(x) for _, x in k.values()) == len(DOC["discs"])

    def med(xs):
        n = len(xs)
        return xs[n // 2] if n % 2 else 0.5 * (xs[n // 2 - 1] + xs[n // 2])

    def fm(z):
        return _ru(z, 0) if z >= 100 else _ru(z, 3)
    kk = k["K418"][1]
    want += [f"(dT_cap = {_ru(k['K418'][0])} K) — {fm(med(kk))} (от {fm(kk[0])} до {fm(kk[-1])})",
             f"у CM247LC (dT_cap = +{_ru(k['CM247LC'][0])} K) — {fm(med(k['CM247LC'][1]))}",
             f"у IN718_forged ({_ru(k['IN718_forged'][0], 1)} K) — {fm(med(k['IN718_forged'][1]))}",
             f"у IN718 ({_ru(k['IN718'][0])} K) — {fm(med(k['IN718'][1]))}"]
    assert k["K418"][0] == 0 and max(abs(x - 1) for x in kk) < 0.05          # «без сдвига кривые близки»
    assert med(k["IN718"][1]) > 100 and med(k["IN718_forged"][1]) > 100   # «на порядки мягче»
    assert mc["passed"] and t["vm_max_at"]["r_mm"] < 0.01 * _disc(3656, "turb")["R"] * 1e3     # «в центре»
    assert not v["dropped"] and "Ничего не отброшено" in s
    miss = _missing(want, s)
    assert not miss, miss


def test_readme_fields_table():
    """таблица полей: строка за строкой из summary"""
    s = _section()
    sm, band = DOC["summary"], DOC["method"]["hub_drop_K"]["band"]
    l2 = _ru(DOC["method"]["hub_drop_K"]["l2"])
    lab = dict(iso="`iso`", lo="`lo`", med="`med`", hi="`hi`", l2="`l2`", envelope="огибающая (вердикт)")
    want = []
    for f in ("iso", "lo", "med", "hi", "l2", "envelope"):
        x = sm[f]
        dd = {"iso": "0 / 0", "l2": f"{l2} / {l2}", "envelope": "`lo` … `hi`"}.get(f) or f"{_ru(band['turb'][f], 1)} / {_ru(band['pt'][f], 1)}"
        want.append(f"| {lab[f]} | {dd} | {x['discs']['aturb'].get('fail_life', 0)} | {x['discs']['apt'].get('fail_life', 0)} | "
                    f"{x['variants_fail']} | {_ru(x['life_over_fast']['median'], 2)} ({_ru(x['life_over_fast']['min'], 3)}) | "
                    f"{x['discs_life_below_fast']} |")
    miss = _missing(want, s)
    assert not miss, miss


def test_readme_findings_numbers():
    """выводы: запас, оптимизм быстрой модели, кто отказывает, архетипы, сетка, толщина, оговорки"""
    s = " ".join(_section().split())
    sm, mcv = DOC["summary"], DOC["mesh_convergence"]
    iso, e = sm["iso"], sm["envelope"]
    grad = ("lo", "med", "hi", "l2")
    gbo = min(sm[f]["burst_over_fast"]["min"] for f in grad)
    gbx = max(sm[f]["burst_over_fast"]["max"] for f in grad)
    ft = [d for d in DOC["discs"] if d["part"] == "aturb" and d["envelope"]["life_local_h"] < LIFE_MIN]
    fp = [d for d in DOC["discs"] if d["part"] == "apt" and d["envelope"]["life_local_h"] < LIFE_MIN]
    n_p = sum(1 for d in DOC["discs"] if d["part"] == "apt" and d["disc"]["material"] == "IN718" and d["t_hub_over_R"] >= 1)
    n_bg = sum(1 for d in DOC["discs"] if d["part"] == "aturb" and d["disc"]["material"] in ("CM247LC", "K418"))
    want = [f"выше на {_pct(gbo - 1, 1)}–{_pct(gbx - 1, 1)}",
            f"оптимистична по ресурсу у всех {iso['discs_life_below_fast']} дисков",
            f"{_ru(iso['life_over_fast']['median'], 2)} быстрой модели по медиане (ГТ {_ru(iso['life_over_fast_by_part']['aturb']['median'], 2)}, "
            f"СТ {_ru(iso['life_over_fast_by_part']['apt']['median'], 2)}), наименьшее — {_ru(iso['life_over_fast']['min'], 3)}",
            f"ниже быстрой модели у {e['discs_life_below_fast']} из {len(DOC['discs'])} дисков; медиана {_ru(e['life_over_fast']['median'], 2)}, у ГТ "
            f"{_ru(e['life_over_fast_by_part']['aturb']['median'], 2)} (наименьшее {_ru(e['life_over_fast_by_part']['aturb']['min'], 3)}), у СТ "
            f"{_ru(e['life_over_fast_by_part']['apt']['median'], 2)} (наименьшее {_ru(e['life_over_fast_by_part']['apt']['min'], 3)})",
            f"Отказы вердикта — {e['variants_fail']} {_pl(e['variants_fail'], 'вариант', 'варианта', 'вариантов')} из {DOC['variants']['n']}",
            f"{len(ft)} {_pl(len(ft), 'диск', 'диска', 'дисков')} ГТ и {len(fp)} {_pl(len(fp), 'диск', 'диска', 'дисков')} СТ",
            f"(из {n_p} таких дисков)", f"{n_bg} {_pl(n_bg, 'диск', 'диска', 'дисков')} ГТ из `CM247LC` и `K418`",
            "По архетипам (огибающая): " + ", ".join(f"{k} {n}" for k, n in e["fail_by_arch"].items()),
            f"отказали бы {e['variants_fail_life_x2']} вариантов",
            f"Сетка: {mcv['n']} {_pl(mcv['n'], 'диск', 'диска', 'дисков')}", f"не больше чем на {_pct(mcv['max_abs_life_rel'], 1)}, пик Мизеса — на "
            f"{_pct(mcv['max_abs_vm_rel'], 2)}", f"у {iso['discs_life_extrapolated']} дисков ресурс получен за пределами данных кривой",
            f"Во всех {DOC['flags']['n_cases']} случаях часть узлов горячее таблицы σ0,2"]
    rows = []
    for row in DOC["thickness_iso"]:
        lo, hi = row["t_hub_over_R"]
        rng = f"{_ru(lo, 2)}–{_ru(hi, 2)}" if hi is not None else f"≥ {_ru(lo, 2)}"
        rows.append(f"| {rng} | {row['n']} | {_ru(row['vm_max_over_sigma_d']['median'], 2)} | {_ru(row['vm_max_over_sigma_d']['max'], 2)} | "
                    f"{row['fail_life']} |")
    assert gbo > 1 and all(sm[f]["discs_burst_below_fast"] == 0 and sm[f]["variants_fail_burst"] == 0 for f in sm)
    assert mcv["verdict_flips"] == 0 and "вердикт не изменился ни у одного" in s
    assert all(sm[f]["discs_life_extrapolated"] == 0 for f in grad + ("envelope",)) and "в полях с перепадом — ни у одного" in s
    assert DOC["flags"]["items"][0]["text"].startswith("σN: N узлов горячее таблицы предела текучести")
    assert DOC["flags"]["items"][0]["n"] == DOC["flags"]["n_cases"]
    miss = _missing(want, s) + _missing(rows, _section())
    assert not miss, miss


def test_readme_failure_claims():
    """утверждения раздела о том, кто отказывает: сплав, правило выбора σ_d, толщина ступицы, поле и место наименьшего ресурса"""
    fails = [d for d in DOC["discs"] if d["envelope"]["life_local_h"] < LIFE_MIN]
    assert all(d["disc"]["governed_by"] == "длительная прочность" for d in fails)
    ft = [d for d in fails if d["part"] == "aturb"]
    fp = [d for d in fails if d["part"] == "apt"]
    assert {d["disc"]["material"] for d in ft} == {"IN718_forged"} and {d["disc"]["material"] for d in fp} == {"IN718"}
    assert len(ft) == sum(1 for d in DOC["discs"] if d["part"] == "aturb" and d["disc"]["material"] == "IN718_forged")
    assert min(d["t_hub_over_R"] for d in ft) >= 0.5 and min(d["t_hub_over_R"] for d in fp) >= 1.0
    assert all(d["envelope"]["life_by"] == "hi" for d in ft) and all(d["envelope"]["life_by"] == "lo" for d in fp)
    for d in ft:                                           # «у обода»
        assert d["fields"]["hi"]["life_at"]["r_mm"] >= 0.8 * d["disc"]["R"] * 1e3
    for d in fp:                                           # «у центра и в середине полотна» - не у обода
        assert d["fields"]["lo"]["life_at"]["r_mm"] < 0.8 * d["disc"]["R"] * 1e3
    ok = [d for d in DOC["discs"] if d["part"] == "aturb" and d["disc"]["material"] in ("CM247LC", "K418")]
    assert all(disc_ok for d in ok for disc_ok in (all(FA.disc_pass(d["fields"][f], burst_min=FA.burst_min_of(f))) for f in FA.FIELDS))
    assert all(d["disc"]["governed_by"] == "разрушение при 120 %" for d in ok)


def test_readme_remerge_numbers():
    """повторное слияние: счёт, архетипы, против отбора d0ff, лидеры, таблица выбывших, вошедшие, чувствительность"""
    s = " ".join(_section().split())
    sec = _section()
    c = RM["counts"]
    e = DOC["summary"]["envelope"]
    prev = json.load(open(FA.REMERGE36, encoding="utf-8"))
    vs = DOC["remerge"]["vs_life_remerge"]
    sens = DOC["remerge"]["sensitivity"]
    want = [f"Допустимых {c['feasible_before']} → {c['feasible_after']}: отсеяно {c['rejected_now']} ({c['rejected_now'] - e['variants_fail']} "
            f"{_pl(c['rejected_now'] - e['variants_fail'], 'вариант', 'варианта', 'вариантов')} с радиальной турбиной по d0ff и "
            f"{e['variants_fail']} — по осевому диску), по запасу — {c['rejected_burst']}",
            f"выбыло {c['prior_top50_rejected']}, совпадение {c['overlap']}",
            _ru(c["mean_score_before"], 4) + " → " + _ru(c["mean_score_after"], 4),
            f"хуже {c['positions_worse']}, лучше {c['positions_better']}", f"Ниш {c['niches_before']} → {c['niches_after']}",
            f"совпадение {vs['envelope']['overlap']}, выбыло {len(vs['envelope']['dropped'])}, вошло {len(vs['envelope']['added'])}",
            f"`iso` — допустимых {sens['iso']['feasible_after']}, `med` — {sens['med']['feasible_after']} (совпадение с отбором после d0ff "
            f"{vs['med']['overlap']}), `l2` — {sens['l2']['feasible_after']} (совпадение {vs['l2']['overlap']}), огибающая — {c['feasible_after']} "
            f"(совпадение {vs['envelope']['overlap']})"]
    for k in set(c["archetypes_before"]) | set(c["archetypes_after"]):
        want.append(f"{k} {c['archetypes_before'].get(k, 0)} → {c['archetypes_after'].get(k, 0)}")
    # лидеры - независимо по CSV и отсеянным
    rej_now = {r["j"] for r in RM["rejected"]}
    rej_prev = {r["j"] for r in prev["rejected"]}
    feas_now = [j for j, r in ROWS.items() if r["feasible"] == "1" and j not in rej_now]
    feas_prev = [j for j, r in ROWS.items() if r["feasible"] == "1" and j not in rej_prev]
    be, be0 = (max(x, key=lambda j: float(ROWS[j]["eta_el"])) for x in (feas_now, feas_prev))
    bs, bs0 = (max(x, key=lambda j: float(ROWS[j]["score"])) for x in (feas_now, feas_prev))
    assert be == be0 and bs != bs0 and bs0 in rej_now
    r0 = next(r for r in RM["rejected"] if r["j"] == bs0)
    lv0 = min(v for k, v in r0["fea_life_h"].items() if k in ("aturb", "apt") and v is not None)
    want += [f"Лидер по КПД остаётся — idx {ROWS[be]['idx']} ({ROWS[be]['arch']}, {_ru(float(ROWS[be]['eta_el']), 2)} % на клеммах)",
             f"Лидер по оценке idx {ROWS[bs0]['idx']} (j = {bs0}, {_ru(float(ROWS[bs0]['score']), 3)}) выбыл — ресурс диска ГТ {_ru(lv0)} ч",
             f"новый лидер — idx {ROWS[bs]['idx']} ({ROWS[bs]['arch']}, {_ru(float(ROWS[bs]['score']), 3)})"]
    miss = _missing(want, s)
    # таблица выбывших из отбора после d0ff: независимо - отбор d0ff минус отбор теперь
    sel_prev = [r["j"] for r in prev["selected_after"]]
    sel_now = {r["j"] for r in RM["selected_after"]}
    dropped = [j for j in sel_prev if j not in sel_now]
    assert dropped == vs["envelope"]["dropped"] and set(dropped) <= rej_now      # выбыли только отсеянные
    rank = {r["j"]: r["div_rank"] for r in prev["selected_after"]}
    rj = {r["j"]: r for r in RM["rejected"]}
    env = {d["key"]: d["envelope"] for d in DOC["discs"]}
    for j in dropped:
        lives = {k: v for k, v in rj[j]["fea_life_h"].items() if k in ("aturb", "apt") and v is not None and v < LIFE_MIN}
        part = min(lives, key=lives.get)
        assert lives[part] == pytest.approx(env[f"j{j}:{part}"]["life_local_h"], abs=0.05)   # merge_l1 округляет до 0,1 ч
        row = (f"| {j} | {rj[j]['idx']} | {rj[j]['arch']} | {rank[j]} | {'ГТ' if part == 'aturb' else 'СТ'} | {_ru(lives[part])} | "
               f"`{env[f'j{j}:{part}']['life_by']}` |")
        if row not in sec:
            miss.append(row)
    added = [j for j in [r["j"] for r in RM["selected_after"]] if j not in set(sel_prev)]
    assert sorted(added) == sorted(vs["envelope"]["added"])
    vosh = sec.split("Вошли: ", 1)[1].split("\n", 1)[0]
    assert vosh.rstrip(".") == ", ".join(f"{j} ({ROWS[j]['arch']})" for j in vs["envelope"]["added"])
    assert not miss, miss


def test_readme_files_row():
    text = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()
    files = text.split("## Файлы", 1)[1].split("\n## ", 1)[0]
    for name in ("fea_axial_l1.py", "test_fea_axial_l1.py", "l1_v36_fea_axial.json", "l1_v36_fea_axial_results.json",
                 "l1_v36_fea_axial_remerge.json"):
        assert name in files, name
