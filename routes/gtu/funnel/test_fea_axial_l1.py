"""Осевые диски турбины L1 v3.6 в CalculiX (fea_axial_l1.py, итоги l1_v36_fea_axial*.json, раздел README).

Проверки:
  a. построитель случая: профиль - равнопрочный Стодолы аналитически (ρ - make_model.MAT, ω - частота уровня 1, не из самой
     записи диска), равновесие полудиска с σr = σθ = σ_d; давление на ободе = тяга лопаток / площадь торца; на FIXTURE-диске из
     самой strength_l1.disc_axial тяга - из массы лопаток; поле температур (квадрат радиуса и профиль источника); члены полосы -
     независимо по файлу теплового расчёта; материал - как быстрая модель;
  b. зоны ресурса: node_lives на FIXTURE-решении (свой disk.inp и disk.frd) и на решении ccx против перебора узлов; инварианты зон
     у всех случаев итога;
  c. проверка способа: признаки прохода - пересчётом по строкам, допуск ресурса - по кривой, решение Ламе - на FIXTURE-полях с
     решением в замкнутом виде; повтор ccx (без ccx - пропуск);
  d. итог: повтор ccx для двух дисков (без ccx - пропуск); огибающие - наименьшее из членов; сводки - независимым пересчётом по
     списку дисков (с классами по зонам, наибольшим главным и пиком Мизеса) и функцией модуля; сходимость по сеткам - пересчётом;
  e. повторное слияние: файл итога = d0ff как есть + осевые диски огибающей; счёт допустимых и отсеянных - независимо по CSV и
     итогам; отобранные - допустимые; чувствительность - независимо и функцией модуля во временной папке;
  f. пересчёт точки уровня 1 (диск j из top50) совпадает с записанным; проверка округления у точек с другими правилами; входы
     (sha256) - текущие файлы;
  g. README: числа и утверждения раздела «Осевые диски турбины в CalculiX» - из JSON и констант модуля.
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

import numpy as np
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
TH = json.load(open(FA.THERMAL, encoding="utf-8"))
NEED_CCX = pytest.mark.skipif(shutil.which("ccx") is None, reason="нет ccx - повтор CalculiX пропущен")
LIFE_MIN, BURST_MIN = 25000.0, 1.0
BAND = ("lo", "med", "hi", "steep", "flat")
QBAND = ("qlo", "qmed", "qhi")
VIEWS = list(FA.FIELDS) + ["envelope", "qenvelope"]


def _disc(j=3656, kind="turb"):
    return TOP[j]["strength"][kind]["disc"]


def _view(d, v):
    return d[v] if v in ("envelope", "qenvelope") else d["fields"][v]


def _ok(x):
    return x is None or x >= LIFE_MIN


def _members_indep():
    """члены полосы - независимо по файлу теплового расчёта"""
    out = {}
    for kind in ("turb", "pt"):
        xs = []
        for x in TH["discs"]:
            if x["kind"] != kind:
                continue
            mp = x["thermal"]["solid_purge"]["midplane"]
            r, T = np.array(mp["r_mm"]), np.array(mp["T_C"])
            th = (T[-1] - T) / (T[-1] - T[0])
            xs.append((x["id"], x["thermal"]["solid_purge"]["summary"]["dT_rim_hub_K"], float(np.interp(0.5, r / r[-1], th)), r / r[-1], th))
        n = len(xs)
        d = sorted(xs, key=lambda q: (q[1], q[0]))
        s = sorted(xs, key=lambda q: (q[2], q[0]))
        out[kind] = dict(lo=d[0], med=d[(n - 1) // 2], hi=d[-1], steep=s[-1], flat=s[0], n=n, halves=[q[2] for q in xs])
    return out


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
            assert d["rpm_level1"] == pytest.approx(float(ROWS[d["j"]]["n_rpm"]), rel=1e-4)
        g = FA.geometry(d["disc"])
        assert g["p_rim_MPa"] == pytest.approx(d["disc"]["sigma_d_MPa"], rel=1e-12)
        assert d["F_blades_N"] == pytest.approx(g["F_blades_N"], rel=1e-5)
        assert d["t_rim_over_R"] == pytest.approx(d["disc"]["t_rim"] / d["disc"]["R"], rel=1e-4)


def test_field_texts():
    """вердикт назван только у MAIN; поля, полоса и огибающие - как в модуле"""
    m = DOC["method"]
    assert m["main"] == FA.MAIN == "envelope" and list(m["fields"]) == list(FA.FIELDS) + [FA.MAIN, FA.QMAIN]
    assert m["band"] == list(FA.BAND) == list(BAND) and m["qband"] == list(FA.QBAND) == list(QBAND)
    assert m["fields"] == {f: FA.FIELD_TEXT[f] for f in m["fields"]}
    for f, t in m["fields"].items():
        assert ("(вердикт)" in t) == (f == FA.MAIN), (f, t)


@pytest.mark.parametrize("drop", [0.0, 129.4, 240.0])                    # FIXTURE: перепады выдуманы
def test_temperature_field_quadratic(drop):
    disc = _disc()
    c = FA.make_case(disc, drop, "fixture")
    rs, T = c["T_C"]["r"], c["T_C"]["T"]
    assert T[-1] == pytest.approx(disc["T_rim_C"]) and T[0] == pytest.approx(disc["T_rim_C"] - drop)
    for r, Tk in zip(rs, T):
        assert Tk == pytest.approx(disc["T_rim_C"] - drop * (1 - (r / disc["R"]) ** 2), abs=1e-9)
    assert c["design"]["shape"] == "квадрат радиуса"


@pytest.mark.parametrize("kind,role", [("turb", "steep"), ("pt", "flat"), ("pt", "med")])
def test_temperature_field_source_shape(kind, role):
    """T(r) = T_об - Δ·θ(r/R): θ - нормированный профиль средней плоскости диска-источника (по файлу теплового расчёта)"""
    ind = _members_indep()[kind][role]
    disc = _disc(3656, kind)
    mem = FA.thermal_members()[kind][role]
    c = FA.make_case(disc, mem["dT_K"], "fixture", member=mem)
    rs, T = c["T_C"]["r"], c["T_C"]["T"]
    for r, Tk in zip(rs, T):
        assert Tk == pytest.approx(disc["T_rim_C"] - ind[1] * float(np.interp(r / disc["R"], ind[3], ind[4])), abs=2e-3)
    assert T[-1] == pytest.approx(disc["T_rim_C"], abs=1e-9) and T[0] == pytest.approx(disc["T_rim_C"] - ind[1], abs=1e-9)
    assert c["design"]["shape"] == ind[0] and c["design"]["hub_drop_K"] == ind[1]


def test_thermal_members_independent():
    """члены lo, med (нижняя медиана), hi - по перепаду; steep, flat - по θ(1/2); θ(1/2) прежней формы 0,75 ниже всех источников"""
    ind = _members_indep()
    got = FA.thermal_members()
    assert DOC["method"]["thermal_members"] == json.loads(json.dumps(got))
    for kind in ("turb", "pt"):
        assert got[kind]["n"] == ind[kind]["n"] == sum(1 for x in TH["discs"] if x["kind"] == kind)
        for role in BAND:
            assert got[kind][role]["id"] == ind[kind][role][0], (kind, role)
            assert got[kind][role]["dT_K"] == ind[kind][role][1]
            assert got[kind][role]["theta_half"] == pytest.approx(ind[kind][role][2], rel=1e-5)
        hv = sorted(ind[kind]["halves"])
        assert got[kind]["theta_half"]["min"] == pytest.approx(hv[0], rel=1e-5) and got[kind]["theta_half"]["max"] == pytest.approx(hv[-1], rel=1e-5)
        assert hv[0] > 0.75 == got[kind]["theta_half_quadratic"] == 1 - 0.5 ** 2
    drops = FA.hub_drops()
    assert got["turb"]["lo"]["dT_K"] == drops["turb"]["lo"] and got["pt"]["hi"]["dT_K"] == drops["pt"]["hi"]


def test_field_spec():
    m, dr = DOC["method"]["thermal_members"], DOC["method"]["hub_drop_K"]["band"]
    assert FA.field_spec("iso", "pt", m, dr) == (0.0, None) and FA.field_spec("l2", "turb", m, dr) == (200.0, None)
    for q in QBAND:
        assert FA.field_spec(q, "pt", m, dr) == (dr["pt"][q[1:]], None)
    for f in BAND:
        drop, mem = FA.field_spec(f, "turb", m, dr)
        assert mem is m["turb"][f] and drop == m["turb"][f]["dT_K"]
    with pytest.raises(ValueError):
        FA.field_spec("FIXTURE", "turb", m, dr)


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
    d = FA.hub_drops()
    for kind in ("turb", "pt"):
        xs = sorted(x["thermal"]["solid_purge"]["summary"]["dT_rim_hub_K"] for x in TH["discs"] if x["kind"] == kind)
        n = len(xs)
        med = xs[n // 2] if n % 2 else 0.5 * (xs[n // 2 - 1] + xs[n // 2])
        assert (d[kind]["lo"], d[kind]["hi"], d[kind]["n"]) == (xs[0], xs[-1], n) and d[kind]["med"] == pytest.approx(med)
    assert DOC["method"]["hub_drop_K"]["band"] == json.loads(json.dumps(d))


def test_plan_is_default_and_runs_no_ccx(monkeypatch, capsys):
    def boom(*a, **k):
        raise AssertionError("план не должен звать ccx")
    monkeypatch.setattr(FA.DK, "run_case", boom)
    assert FA.main([]) == 0
    assert "AWS не нужен" in capsys.readouterr().out


# =========================================================================== b. зоны ресурса
def _frd_line(n, vals):
    return " -1" + f"{n:10d}" + "".join(f"{v:12.5E}" for v in vals)


def test_node_lives_fixture(tmp_path):
    """FIXTURE-решение: торец обода R = 0,1 м, t_об = 0,02 м (узлы торца z = ±0,01 и 0), угол (R, 0,01) - самое напряжённое место;
    у каждой зоны свой наименьший ресурс: все узлы - угол; c0,125 - узел в 0,004 м от угла (0,2 t); правило (0,25 t) - узел в
    0,006 м (0,3 t); c0,5 и торец в средней плоскости - (R, 0); тело (r <= R - t) - узел r = 0,05"""
    R, t = 0.1, 0.02                                                       # FIXTURE: торец обода, м
    nodes = {1: (R, 0.01), 2: (R, 0.006), 3: (R, 0.004), 4: (R, 0.0), 5: (R, -0.01), 6: (0.05, 0.0), 7: (0.0, 0.0), 8: (0.085, 0.0)}  # FIXTURE
    s = {1: 900e6, 2: 700e6, 3: 600e6, 4: 500e6, 5: 100e6, 6: 300e6, 7: 200e6, 8: 400e6}             # FIXTURE: σθ, Па
    with open(tmp_path / "disk.inp", "w", encoding="utf-8") as fh:
        fh.write("*HEADING\nFIXTURE\n*NODE\n" + "".join(f"{k}, {r:.9e}, {z:.9e}\n" for k, (r, z) in nodes.items()) + "*ELEMENT\n")
    lines = [" -4  STRESS"] + [_frd_line(k, [0.0, 0.0, s[k], 0.0, 0.0, 0.0]) for k in nodes] + [" -3"]   # FIXTURE
    lines += [" -4  NDTEMP"] + [_frd_line(k, [700.0]) for k in nodes] + [" -3"]                      # FIXTURE: 700 °C
    (tmp_path / "disk.frd").write_text("\n".join(lines) + "\n", encoding="utf-8")
    dT = 0.0                                                               # FIXTURE: без сдвига кривой
    out = FA.node_lives({"T_C": 700.0}, str(tmp_path), dT)                 # FIXTURE: 700 °C
    life = {k: ST.rupture_hours(s[k] / 1e6, 700.0, dT)[0] for k in nodes}  # FIXTURE: 700 °C
    assert out["t_face_mm"] == pytest.approx(20.0) and out["R_mm"] == pytest.approx(100.0)
    assert out["life_all_h"] == pytest.approx(life[1]) and out["life_all_at"]["z_mm"] == pytest.approx(10.0)
    assert out["life_c0125_h"] == pytest.approx(life[2])                   # узел 2: 0,004 м от угла >= 0,125·t = 0,0025 м
    assert out["life_local_h"] == pytest.approx(life[3])                   # узел 3: 0,006 м от угла >= 0,25·t = 0,005 м, узел 2 - в зоне
    assert out["life_at"]["d_corner_mm"] == pytest.approx(6.0) and out["life_zone"] == "rim"
    assert out["life_c05_h"] == pytest.approx(life[4]) and out["life_rim_mid_h"] == pytest.approx(life[4])
    assert out["life_body_h"] == pytest.approx(life[6])                    # узел 8 (r = 0,085 > R - t = 0,08) - обод, не тело
    assert out["life_s1_all_h"] == pytest.approx(life[1]) and out["life_s1_h"] == pytest.approx(life[3])


@NEED_CCX
def test_node_lives_vs_brute_force(tmp_path):
    """решение ccx одного случая: node_lives против перебора узлов этого теста (свои разбор disk.inp, расстояние до угла, маски)"""
    d = next(x for x in DOC["discs"] if x["key"] == "j3656:aturb")
    m = DOC["method"]["thermal_members"]
    drop, mem = FA.field_spec("steep", "turb", m, DOC["method"]["hub_drop_K"]["band"])
    case = FA.make_case(d["disc"], drop, "test_nl", None, 1.0, mem)
    FA.DK.run_case(case, workdir=str(tmp_path), keep=True)
    out = FA.node_lives(case, str(tmp_path), d["disc"]["dT_cap"])
    xy = {}
    txt = (tmp_path / "disk.inp").read_text(encoding="utf-8").split("*NODE\n", 1)[1].split("*", 1)[0]
    for ln in txt.strip().splitlines():
        k, r, z = ln.split(",")
        xy[int(k)] = (float(r), float(z))
    frd = FA.DK.parse_frd(str(tmp_path / "disk.frd"))
    R = max(v[0] for v in xy.values())
    zs = [v[1] for v in xy.values() if abs(v[0] - R) < 1e-12]
    tt = max(zs) - min(zs)
    assert tt == pytest.approx(d["disc"]["t_rim"], rel=1e-9)
    lv = {}
    for k, (r, z) in xy.items():
        sr, sz, st, trz = frd["STRESS"][k][:4]
        vm = math.sqrt(0.5 * ((sr - sz) ** 2 + (sz - st) ** 2 + (st - sr) ** 2) + 3 * trz ** 2) / 1e6
        lv[k] = (ST.rupture_hours(vm, frd["NDTEMP"][k][0], d["disc"]["dT_cap"])[0], min(math.hypot(r - R, z - max(zs)), math.hypot(r - R, z - min(zs))), r)
    assert out["life_all_h"] == pytest.approx(min(v[0] for v in lv.values()), rel=1e-9)
    assert out["life_local_h"] == pytest.approx(min(v[0] for v in lv.values() if v[1] >= 0.25 * tt - 1e-12), rel=1e-9)
    assert out["life_c05_h"] == pytest.approx(min(v[0] for v in lv.values() if v[1] >= 0.5 * tt - 1e-12), rel=1e-9)
    assert out["life_body_h"] == pytest.approx(min(v[0] for v in lv.values() if v[2] <= R - tt + 1e-12), rel=1e-9)
    assert out["life_all_h"] < out["life_local_h"]                         # у этого диска наименьший ресурс - в зоне угла


def test_zone_invariants_all_cases():
    """у всех случаев итога: все узлы <= c0,125 <= правило <= c0,5 <= торец в средней плоскости; правило <= тело; узел правила - вне
    зоны угла (>= CORNER_FRAC·t_об от угла), зона узла правила - по r против R - t_об"""
    assert FA.CORNER_FRAC == 0.25 and FA.CORNER_SENS == (0.125, 0.5) and FA.RIM_T == 1.0
    for d in DOC["discs"]:
        t_mm, R_mm = d["disc"]["t_rim"] * 1e3, d["disc"]["R"] * 1e3
        for f in FA.FIELDS:
            r = d["fields"][f]
            seq = [r["life_all_h"], r["life_c0125_h"], r["life_local_h"], r["life_c05_h"], r["life_rim_mid_h"]]
            seq = [math.inf if x is None else x for x in seq]
            assert all(a <= b * (1 + 1e-6) for a, b in zip(seq, seq[1:])), (d["key"], f, seq)
            assert (math.inf if r["life_local_h"] is None else r["life_local_h"]) <= (math.inf if r["life_body_h"] is None else r["life_body_h"]) * (1 + 1e-6)
            if r["life_local_h"] is not None:
                assert r["life_at"]["d_corner_mm"] >= FA.CORNER_FRAC * t_mm * (1 - 1e-5), (d["key"], f)
                assert r["life_zone"] == ("body" if r["life_at"]["r_mm"] <= R_mm - t_mm + 1e-4 else "rim"), (d["key"], f)
            if r["life_all_h"] is not None and r["life_local_h"] is not None and r["life_all_h"] < r["life_local_h"] * (1 - 1e-6):
                assert math.hypot(r["life_all_at"]["r_mm"] - R_mm, abs(r["life_all_at"]["z_mm"]) - t_mm / 2) < FA.CORNER_FRAC * t_mm * (1 + 1e-5)
            assert r["life_s1_all_h"] is None or r["life_s1_h"] is None or r["life_s1_all_h"] <= r["life_s1_h"] * (1 + 1e-6)


# =========================================================================== c. проверка способа
def test_lame_thermal_fixture():
    """решение Ламе модуля на FIXTURE-случаях с решением в замкнутом виде: равномерный нагрев - только вращение и давление; поле
    T = T0 + k·r - термические σr = αEk(R - r)/3, σθ = αEk(R - 2r)/3 (Тимошенко)"""
    E, a, nu, rho, rpm, p, R = 200.0, 13.0, 0.3, 8000.0, 12000.0, 150.0, 0.12        # FIXTURE
    rs = list(np.linspace(0, R, 41))
    base = dict(profile=dict(r=rs), material=dict(E_GPa=[[0, E], [2000, E]], alpha_mean_1e6=[[0, a], [2000, a]], nu=nu, density=rho),
                rpm=rpm, rim=dict(p_MPa=p), T_C=dict(r=rs, T=[500.0] * 41))                       # FIXTURE: 500 °C
    om = 2 * math.pi * rpm / 60
    xs = [0.0, 0.03, 0.07, R]                                                          # FIXTURE: точки сверки, м
    for x, (sr, st) in zip(xs, FA.lame_thermal(base, xs)):
        assert sr == pytest.approx(p + (3 + nu) / 8 * rho * om ** 2 * (R ** 2 - x ** 2) / 1e6, rel=1e-12)
        assert st == pytest.approx(p + rho * om ** 2 / 8 * ((3 + nu) * R ** 2 - (1 + 3 * nu) * x ** 2) / 1e6, rel=1e-12)
    k = 1500.0                                                                          # FIXTURE: K/м
    lin = dict(base, rpm=0.0, rim=dict(p_MPa=0.0), T_C=dict(r=rs, T=[20.0 + k * r for r in rs]))  # FIXTURE: T = 20 °C + k·r
    for x, (sr, st) in zip(xs, FA.lame_thermal(lin, xs)):
        assert sr == pytest.approx(a * 1e-6 * E * 1e9 * k * (R - x) / 3 / 1e6, abs=1e-9)
        assert st == pytest.approx(a * 1e-6 * E * 1e9 * k * (R - 2 * x) / 3 / 1e6, abs=1e-9)


def test_life_band():
    """допуск ресурса = допуск напряжений METHOD_TOL по кривой уровня 1"""
    disc = _disc()
    lo, hi = FA.life_band(disc["sigma_d_MPa"], disc["T_rim_C"], disc["dT_cap"])
    L = ST.rupture_hours(disc["sigma_d_MPa"], disc["T_rim_C"], disc["dT_cap"])[0]
    assert lo == pytest.approx(ST.rupture_hours(disc["sigma_d_MPa"] * 1.005, disc["T_rim_C"], disc["dT_cap"])[0] / L)
    assert hi == pytest.approx(ST.rupture_hours(disc["sigma_d_MPa"] * 0.995, disc["T_rim_C"], disc["dT_cap"])[0] / L)
    assert lo < 1 < hi


def test_method_check_numbers():
    mc = DOC["method_check"]
    rows, uni = mc["rows"], mc["uniform"]
    thin = [x for x in rows if x["thickness_scale"] < 1]
    real = [x for x in rows if x["thickness_scale"] == 1]
    assert len(thin) == len(real) == 4 and len(uni) == 4 and mc["passed"] is True and all(mc["checks"].values())
    assert set(mc["checks"]) == {"thin_web", "thin_life", "hoop_mean", "burst", "equilibrium", "uniform_all", "uniform_life"}
    assert mc["max_thin_dev_web"] == max(x["mid_dev_web"] for x in thin) <= FA.METHOD_TOL == 5e-3
    assert mc["max_uniform_dev_all"] == max(x["dev_all"] for x in uni) <= FA.METHOD_TOL
    # сводки проверки - пересчёт по строкам
    assert mc["max_thin_dev_all"] == max(x["mid_dev_all"] for x in thin) and mc["max_uniform_dev_rim"] == max(x["dev_rim"] for x in uni)
    for key, rr, k in (("thin_life_over_fast", thin, "life_over_fast"), ("thin_life_all_over_fast", thin, "life_all_over_fast"),
                       ("uniform_life_over_lame", uni, "life_over_lame")):
        assert mc[key] == dict(min=min(x[k] for x in rr), max=max(x[k] for x in rr)), key
    for x in thin:
        assert x["life_all_over_fast"] == pytest.approx(x["life_all_h"] / x["life_fast_h"], rel=1e-6)
    for x in uni:
        assert x["life_over_lame"] == pytest.approx(x["life_local_h"] / x["life_lame_h"], rel=1e-6)
    for x in thin:
        disc = _disc(3656, "turb" if x["disc"].endswith("aturb") else "pt")
        lo, hi = FA.life_band(disc["sigma_d_MPa"], disc["T_rim_C"], disc["dT_cap"])
        assert x["life_band"] == [pytest.approx(lo, rel=1e-4), pytest.approx(hi, rel=1e-4)]
        assert lo <= x["life_local_h"] / x["life_fast_h"] <= hi
        assert x["life_over_fast"] == pytest.approx(x["life_local_h"] / x["life_fast_h"], rel=1e-6)
    for x in uni:
        assert x["life_band"][0] <= x["life_local_h"] / x["life_lame_h"] <= x["life_band"][1]
        assert x["sigma_max_over_sigma_d"] > 1                                           # термические напряжения у обода - не малые
    assert all(abs(x["hoop_mean_over_sigma_d"] - 1) <= mc["tol"]["hoop_mean"] for x in rows)
    assert all(abs(x["burst_margin_120"] / x["burst_fast"] - 1) <= mc["tol"]["burst_vs_fast"] for x in rows)
    by = {(x["disc"], x["mesh"]["nr"]): x for x in real}
    t, p = by[("j3656:aturb", 80)], by[("j3656:apt", 80)]
    assert t["t_hub_over_R"] > p["t_hub_over_R"] and t["mid_dev_web"] > 10 * p["mid_dev_web"]
    assert {x["member"] for x in uni} == {DOC["method"]["thermal_members"][k][FA.UNIFORM_MEMBER]["id"] for k in ("turb", "pt")}


def test_node_records_consistent_all_fields():
    """узел наименьшего ресурса в каждой записи (правило, все узлы, σ1): Мизес и σ1 - из компонент напряжений узла, ресурс -
    кривая уровня 1 в этом узле при его температуре, расстояние до угла - из (r, z) и торца ±t_об/2; правило - вне зоны угла"""
    n = 0
    for d in DOC["discs"]:
        dT, R, t = d["disc"]["dT_cap"], d["disc"]["R"] * 1e3, d["disc"]["t_rim"] * 1e3
        for f, x in d["fields"].items():
            for at_key, life_key, kind in (("life_at", "life_local_h", "vm"), ("life_all_at", "life_all_h", "vm"),
                                           ("life_s1_at", "life_s1_h", "s1")):
                a = x[at_key]
                sr, sz, st, trz = a["sr_MPa"], a["sz_MPa"], a["st_MPa"], a["trz_MPa"]
                if kind == "vm":
                    s = math.sqrt(0.5 * ((sr - sz) ** 2 + (sz - st) ** 2 + (st - sr) ** 2) + 3 * trz ** 2)
                else:
                    s = max(st, 0.5 * (sr + sz) + math.hypot(0.5 * (sr - sz), trz))
                assert a[f"{kind}_MPa"] == pytest.approx(s, rel=2e-6, abs=1e-4), (d["key"], f, at_key)
                L = ST.rupture_hours(a[f"{kind}_MPa"], a["T_C"], dT)[0]
                if x[life_key] is None:
                    assert L is None or not math.isfinite(L), (d["key"], f, at_key)
                else:
                    assert (0.0 if L is None else L) == pytest.approx(x[life_key], rel=2e-5, abs=1e-6), (d["key"], f, at_key)
                dist = min(math.hypot(a["r_mm"] - R, a["z_mm"] - t / 2), math.hypot(a["r_mm"] - R, a["z_mm"] + t / 2))
                assert a["d_corner_mm"] == pytest.approx(dist, abs=2e-4), (d["key"], f, at_key)
                if at_key != "life_all_at":
                    assert a["d_corner_mm"] >= FA.CORNER_FRAC * t - 2e-4
                n += 1
    assert n == 3 * len(DOC["discs"]) * len(FA.FIELDS)


@NEED_CCX
def test_method_check_thin_disc_rerun():
    row = next(x for x in DOC["method_check"]["rows"] if x["disc"] == "j3656:apt" and x["thickness_scale"] < 1 and x["mesh"]["nr"] == 80)
    r = FA.run_one(FA.make_case(_disc(3656, "pt"), 0.0, "test_mc", FA.MESH, FA.THIN_SCALE))
    assert r["mid_dev_web"] == pytest.approx(row["mid_dev_web"], rel=1e-4)
    assert r["burst_margin_120"] == pytest.approx(row["burst_margin_120"], rel=1e-6)
    assert r["life_local_h"] == pytest.approx(row["life_local_h"], rel=1e-6)


@NEED_CCX
def test_method_check_uniform_rerun():
    row = next(x for x in DOC["method_check"]["uniform"] if x["disc"] == "j3656:apt" and x["mesh"]["nr"] == 80)
    mem = DOC["method"]["thermal_members"]["pt"][FA.UNIFORM_MEMBER]
    c = FA.uniform_case(_disc(3656, "pt"), mem, "test_uni", FA.MESH)
    r = FA.run_one(c, midplane=True)
    an = FA.lame_thermal(c, [x / 1e3 for x in r["midplane"]["r_mm"]])
    sd = _disc(3656, "pt")["sigma_d_MPa"]
    dev = max(max(abs(h - b), abs(q - a)) / sd for h, q, (a, b) in zip(r["midplane"]["hoop_MPa"], r["midplane"]["radial_MPa"], an))
    assert dev == pytest.approx(row["dev_all"], rel=1e-3) and r["life_local_h"] == pytest.approx(row["life_local_h"], rel=1e-6)


# =========================================================================== d. итог
@NEED_CCX
def test_results_reproducible():
    keys = [DOC["discs"][0]["key"], next(d["key"] for d in DOC["discs"] if d["source"] == "replay" and d["part"] == "apt")]
    out = FA.verify(keys=keys)
    assert len(out) == 4 and all(x["ok"] for x in out), out


@pytest.mark.parametrize("env,members", [("envelope", BAND), ("qenvelope", QBAND)])
def test_envelope_is_min_of_members(env, members):
    keys = ("life_local_h", "life_all_h", "life_body_h", "life_c0125_h", "life_c05_h", "life_rim_mid_h", "life_s1_h", "life_s1_all_h")
    for d in DOC["discs"]:
        e = d[env]
        for k in keys:
            v = min((math.inf if d["fields"][f][k] is None else d["fields"][f][k]) for f in members)
            assert (math.inf if e[k] is None else e[k]) == v, (d["key"], env, k)
        lv = [(math.inf if d["fields"][f]["life_local_h"] is None else d["fields"][f]["life_local_h"], i, f) for i, f in enumerate(members)]
        f = min(lv)[2]
        assert e["life_by"] == f and e["life_zone"] == d["fields"][f]["life_zone"] and e["life_extrapolated"] == d["fields"][f]["life_extrapolated"]
        assert e["burst_margin_120"] == min(d["fields"][m]["burst_margin_120"] for m in members)
        assert e == FA.envelope(d["fields"], members)


def _recount(view):
    """независимый пересчёт сводки вида по списку дисков"""
    bmin = BURST_MIN - 1e-3 if view == "iso" else BURST_MIN
    fail = Counter()
    var = {k: set() for k in ("life", "burst", "x2", "body", "all", "s1", "s1_all", "corner")}
    for d in DOC["discs"]:
        r = _view(d, view)
        life, b = r["life_local_h"], r["burst_margin_120"]
        if not _ok(life):
            fail[(d["part"], "life")] += 1
            var["life"].add(d["j"])
            if not _ok(r["life_body_h"]):
                fail[(d["part"], "body")] += 1
                var["body"].add(d["j"])
            else:
                fail[(d["part"], "rim")] += 1
        elif not _ok(r["life_all_h"]):
            fail[(d["part"], "corner")] += 1
            var["corner"].add(d["j"])
        if life is not None and life < 2 * LIFE_MIN:
            var["x2"].add(d["j"])
        if b is not None and b < bmin:
            fail[(d["part"], "burst")] += 1
            var["burst"].add(d["j"])
        for k, nm in (("life_all_h", "all"), ("life_s1_h", "s1"), ("life_s1_all_h", "s1_all")):
            if not _ok(r[k]):
                fail[(d["part"], nm)] += 1
                var[nm].add(d["j"])
    return fail, var


@pytest.mark.parametrize("view", VIEWS)
def test_summary_recount(view):
    fail, var = _recount(view)
    bad = var["life"] | var["burst"]
    arch = Counter(ROWS[j]["arch"] for j in bad)
    for s in (DOC["summary"][view], FA.summarize(DOC["discs"], {int(j): dict(arch=r["arch"]) for j, r in ROWS.items()}, [view])[view]):
        assert s["variants_fail"] == len(bad) and s["variants_fail_life"] == len(var["life"]) and s["variants_fail_burst"] == len(var["burst"])
        assert s["variants_fail_life_x2"] == len(var["x2"]) and s["fail_j"] == sorted(bad) and s["fail_by_arch"] == dict(arch)
        assert s["variants_fail_body"] == len(var["body"]) and s["fail_body_j"] == sorted(var["body"])
        assert s["variants_fail_rim_only"] == len(bad - var["body"] - var["burst"])
        assert s["variants_corner_only"] == len(var["all"] - bad) and s["corner_only_j"] == sorted(var["all"] - bad)
        assert s["variants_fail_all"] == len(var["all"] | var["burst"])
        assert s["variants_fail_s1"] == len(var["s1"] | var["burst"]) and s["variants_fail_s1_all"] == len(var["s1_all"] | var["burst"])
        rows = [(d, _view(d, view)) for d in DOC["discs"]]
        lr = {d["key"]: r["life_local_h"] / d["fast"]["life_h"] for d, r in rows}
        s1 = [r["life_s1_h"] / d["fast"]["life_h"] for d, r in rows]
        br = [r["burst_margin_120"] / d["fast"]["burst_margin_120"] for d, r in rows]
        assert s["discs_life_below_fast"] == sum(1 for x in lr.values() if x < 1)
        assert s["discs_s1_below_fast"] == sum(1 for x in s1 if x < 1)
        assert s["s1_over_fast"]["median"] == pytest.approx(float(np.median(s1)), rel=1e-4)
        assert s["discs_burst_below_fast"] == sum(1 for x in br if x < 1 - 1e-3)
        assert s["discs_life_extrapolated"] == sum(1 for _, r in rows if r["life_extrapolated"])
        for part in ("aturb", "apt"):
            xs = sorted(x for k, x in lr.items() if k.endswith(":" + part))
            st = s["life_over_fast_by_part"][part]
            assert st["n"] == len(xs) and st["min"] == pytest.approx(xs[0], rel=1e-4) and st["max"] == pytest.approx(xs[-1], rel=1e-4)
            assert st["median"] == pytest.approx(float(np.median(xs)), rel=1e-4)
            dd = s["discs"][part]
            for k, nm in (("life", "fail_life"), ("burst", "fail_burst"), ("body", "fail_body"), ("rim", "fail_rim"),
                          ("corner", "corner_only"), ("all", "fail_all"), ("s1", "fail_s1"), ("s1_all", "fail_s1_all")):
                assert dd.get(nm, 0) == fail[(part, k)], (view, part, nm)
            assert dd["n"] == sum(1 for d in DOC["discs"] if d["part"] == part)
        assert s["burst_over_fast"]["min"] == pytest.approx(min(br), rel=1e-4)
        if view not in ("envelope", "qenvelope"):                          # пик Мизеса / σ_d - пересчёт
            vm = sorted(r["vm_max_MPa"] / d["sigma_d_MPa"] for d, r in rows)
            st = s["vm_max_over_sigma_d"]
            assert (st["n"], st["min"], st["max"]) == (len(vm), pytest.approx(vm[0], rel=1e-4), pytest.approx(vm[-1], rel=1e-4))
            assert st["median"] == pytest.approx(float(np.median(vm)), rel=1e-4)
        else:
            assert "vm_max_over_sigma_d" not in s


def test_iso_burst_equals_fast_model():
    """при равномерной температуре запас при 120 % CalculiX = быстрой модели (равновесие полудиска): у всех дисков в пределах 1e-3"""
    worst = max(abs(d["fields"]["iso"]["burst_margin_120"] / d["fast"]["burst_margin_120"] - 1) for d in DOC["discs"])
    assert worst <= FA.BURST_ISO_TOL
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
    assert json.loads(json.dumps(FA.thickness_table(DOC["discs"], "iso"))) == tab


def test_case_fields_slim_and_flags():
    """поля случая в JSON - CASE_KEEP + перепад и форма; у членов полосы - форма источника, у q-полей, l2 и iso - квадрат радиуса"""
    keep = set(FA.CASE_KEEP) | {"hub_drop_K", "shape"}
    mem = DOC["method"]["thermal_members"]
    for d in DOC["discs"]:
        assert set(d["fields"]) == set(FA.FIELDS)
        for f in FA.FIELDS:
            r = d["fields"][f]
            assert set(r) == keep, (d["key"], f)
            drop, m = FA.field_spec(f, d["kind"], mem, DOC["method"]["hub_drop_K"]["band"])
            assert r["hub_drop_K"] == pytest.approx(drop, rel=1e-6) and r["shape"] == ("квадрат радиуса" if m is None else m["id"])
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


def test_mesh_convergence_recount():
    """выбор дисков, изменения по сеткам, перевороты вердикта, падение ресурса по всем узлам, сходимость по размеру зоны угла"""
    mc = DOC["mesh_convergence"]
    rows = mc["rows"]
    want = {}
    for d in DOC["discs"]:
        e = d["envelope"]
        if e["life_local_h"] is not None and 0.5 * LIFE_MIN <= e["life_local_h"] <= 2 * LIFE_MIN:
            want[d["key"]] = ("near", e["life_by"])
        elif e["life_all_h"] is not None and e["life_all_h"] < LIFE_MIN and _ok(e["life_local_h"]):
            want[d["key"]] = ("corner_only", e["life_all_by"])
    assert {r["key"]: (r["reason"], r["field"]) for r in rows} == want and mc["n"] == len(rows)
    by = {d["key"]: d for d in DOC["discs"]}
    keys = list(mc["max_abs_rel_fine_fine2"])
    for r in rows:
        main = by[r["key"]]["fields"][r["field"]]
        for k in keys:
            v = r["values"][k]
            assert v[0] == main[k] if k != "vm_max_MPa" else True
            if v[0] and v[1]:
                assert r["rel_main_fine"][k] == pytest.approx(v[1] / v[0] - 1, rel=1e-3, abs=1e-7)
            if v[1] and v[2]:
                assert r["rel_fine_fine2"][k] == pytest.approx(v[2] / v[1] - 1, rel=1e-3, abs=1e-7)
        assert r["verdict_rule"] == [_ok(x) for x in r["values"]["life_local_h"]]
        assert r["verdict_all"] == [_ok(x) for x in r["values"]["life_all_h"]]
        la = r["values"]["life_all_h"]
        assert r["all_falling"] == bool(la[0] and la[0] > la[1] > la[2])
    for k in keys:
        xs = [abs(r["rel_fine_fine2"][k]) for r in rows if r["rel_fine_fine2"][k] is not None]
        assert mc["max_abs_rel_fine_fine2"][k] == pytest.approx(max(xs), rel=1e-3)
    assert mc["verdict_flips"] == sum(1 for r in rows if len(set(r["verdict_rule"])) > 1)
    assert mc["all_falling"] == sum(1 for r in rows if r["all_falling"])
    assert mc["rule_converged"] == (mc["max_abs_rel_fine_fine2"]["life_local_h"] <= FA.CONV_TOL)
    cf = mc["corner_frac"]
    assert cf["0.25"]["key"] == "life_local_h" and cf["0"]["key"] == "life_all_h"
    for q in cf.values():
        assert q["max_abs_rel_fine_fine2"] == mc["max_abs_rel_fine_fine2"][q["key"]]
    # значимые для вердикта: наименьшее из трёх сеток <= CONV_RELEVANT × 25 000 ч (пик Мизеса - всегда)
    for k in keys:
        for w in ("rel_fine_fine2", "rel_main_fine"):
            xs = [abs(r[w][k]) for r in rows if r[w][k] is not None and
                  (k == "vm_max_MPa" or min(x for x in r["values"][k] if x is not None) <= FA.CONV_RELEVANT * LIFE_MIN)]
            got = mc[f"max_abs_{w}_relevant"][k]
            assert got == (pytest.approx(max(xs), rel=1e-3) if xs else None), (k, w)
        assert mc["converged"][k] == ((mc["max_abs_rel_fine_fine2_relevant"][k] or 0.0) <= FA.CONV_TOL)
    for q in cf.values():
        assert q["converged"] == mc["converged"][q["key"]]


# =========================================================================== e. повторное слияние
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
        assert ax[d["key"]]["life_rule"] == "life_local_h" and ax[d["key"]]["field"] == "envelope"
    assert DOC["outputs"]["results"]["sha256"] == hashlib.sha256(open(FA.OUT_RESULTS, "rb").read()).hexdigest()
    assert DOC["outputs"]["remerge"]["sha256"] == hashlib.sha256(open(FA.OUT_REMERGE, "rb").read()).hexdigest()
    assert RM["inputs"]["fea_results_sha256"] == DOC["outputs"]["results"]["sha256"]


def _feasible_after(axial, burst_ax=BURST_MIN):
    """независимо: допустимые CSV минус отказ CalculiX d0ff (ресурс < 25 000 ч или запас < 1,0) минус отказ осевого диска;
    axial: {ключ: (запас, ресурс)}"""
    bad = set()
    for it in D0FF["results"]:
        r = it.get("result") or {}
        if (r.get("life_local_h") is not None and r["life_local_h"] < LIFE_MIN) or \
                (r.get("burst_margin_120") is not None and r["burst_margin_120"] < BURST_MIN):
            bad.add(int(it["key"].split(":")[0][1:]))
    life_ax, burst_ax_bad = set(), set()
    for k, (b, life) in axial.items():
        j = int(k.split(":")[0][1:])
        if life is not None and life < LIFE_MIN:
            life_ax.add(j)
        if b is not None and b < burst_ax:
            burst_ax_bad.add(j)
    feas0 = {j for j, r in ROWS.items() if r["feasible"] == "1"}
    return feas0, feas0 - bad - life_ax - burst_ax_bad, (feas0 & (bad | life_ax)), feas0 & burst_ax_bad


def test_remerge_counts_independent():
    ax = {d["key"]: (d["envelope"]["burst_margin_120"], d["envelope"]["life_local_h"]) for d in DOC["discs"]}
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


@pytest.mark.parametrize("view,life_key", list(FA.SENS))
def test_remerge_sensitivity(view, life_key, tmp_path):
    name = FA.sel_name(view, life_key)
    s = DOC["remerge"]["sensitivity"][name]
    ax = {d["key"]: (_view(d, view)["burst_margin_120"], _view(d, view)[life_key]) for d in DOC["discs"]}
    feas0, feas1, life_rej, burst_rej = _feasible_after(ax, BURST_MIN - (1e-3 if view == "iso" else 0.0))
    assert s["feasible_after"] == len(feas1) and s["rejected_life"] == len(life_rej) and s["rejected_burst"] == len(burst_rej)
    assert FA.remerge_tmp(DOC["discs"], view, D0FF, str(tmp_path), life_key) == s
    assert set(DOC["remerge"]["sensitivity"]) == {FA.sel_name(v, k) for v, k in FA.SENS}


# =========================================================================== f. пересчёт точки, входы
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


def test_replay_rounding():
    """точки с другими правилами: у каждой - проверка округления (4 сдвига осей на ±5e-7), признак top50 - по top50; запись диска при
    сдвиге - против пересчёта без сдвига; одна точка вне top50 - пересчёт со сдвигом заново"""
    rp = DOC["replay"]
    rd, rc = rp["rule_diff"], rp["rounding"]
    assert [x["j"] for x in rd] == [x["j"] for x in rc] and rd
    for a, b in zip(rd, rc):
        assert a["in_top50"] == b["in_top50"] == (a["j"] in TOP)
        assert b["replay"] == a["replay"] and len(b["perturbed"]) == len(FA.ROUND_SIGNS) == 4
        assert b["max_rel"] == max(max(p["max_rel"].values()) for p in b["perturbed"])
        assert b["csv_rules_reached"] == any(set(p["bad"]) == set(b["csv"]) for p in b["perturbed"])
    assert rp["rounding_max_rel"] == max(x["max_rel"] for x in rc)
    assert FA.ROUND_HALF == 5e-7 and "round(x, 6)" in rp["method"]
    x = next(q for q in rc if not q["in_top50"])
    _, base = FA._replay_one(ROWS[x["j"]])
    _, pert = FA._replay_one(ROWS[x["j"]], tuple(x["perturbed"][0]["signs"]))
    for kind in ("turb", "pt"):
        a, b = (base["strength"].get(kind) or {}).get("disc"), (pert["strength"].get(kind) or {}).get("disc")
        if a:
            assert FA.disc_diff(a, b)[0] == pytest.approx(x["perturbed"][0]["max_rel"][kind], rel=1e-3, abs=1e-12)
    assert sorted(pert["bad"]) == x["perturbed"][0]["bad"]


def test_inputs_sha():
    for it in DOC["inputs"]:
        p = os.path.join(REPO, it["file"])
        assert hashlib.sha256(open(p, "rb").read()).hexdigest() == it["sha256"], it["file"]


def test_d0ff_inputs_unchanged():
    """итог d0ff и прежнее повторное слияние не тронуты (их sha256 - в l1_v36_fea_life_remerge.json)"""
    prev = json.load(open(FA.REMERGE36, encoding="utf-8"))["inputs"]
    assert hashlib.sha256(open(FA.FEA36, "rb").read()).hexdigest() == prev["fea_results_sha256"]
    assert hashlib.sha256(open(FA.CSV36, "rb").read()).hexdigest() == prev["csv_sha256"]


# =========================================================================== g. README
HEAD = "### Осевые диски турбины в CalculiX (L1 v3.6, локально)"
PN = {"aturb": "ГТ", "apt": "СТ"}


def _section():
    text = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()
    assert text.count(HEAD) == 1
    s = text.split(HEAD, 1)[1]
    return re.split(r"\n#{2,3} ", s, maxsplit=1)[0]


def _flat():
    return " ".join(_section().split())                      # переносы строк раздела - как пробелы


def _ru(x, nd=0):
    return f"{x:,.{nd}f}".replace(",", " ").replace(".", ",").replace("-", "−")


def _pl(n, one, few, many):
    n = abs(int(n))
    return one if (n % 10 == 1 and n % 100 != 11) else (few if (2 <= n % 10 <= 4 and not 12 <= n % 100 <= 14) else many)


def _gd(n):
    return "диска" if (n % 10 == 1 and n % 100 != 11) else "дисков"


def _pct(x, nd=1):
    return _ru(x * 100, nd) + " %"


def _missing(want, s):
    return [w for w in want if w not in s]


def _env_fail():
    return [d for d in DOC["discs"] if not _ok(d["envelope"]["life_local_h"])]


def _gov_at(d):
    """узел наименьшего ресурса огибающей: член - по наименьшему ресурсу правила среди членов полосы (не life_by записи)"""
    f = min(BAND, key=lambda f: d["fields"][f]["life_local_h"] if d["fields"][f]["life_local_h"] is not None else math.inf)
    assert d["fields"][f]["life_local_h"] == d["envelope"]["life_local_h"]
    return f, d["fields"][f]["life_at"]


def test_iso_case_equals_method_check_main_row():
    """поле iso диска j3656 и строка проверки способа настоящей толщины на основной сетке - один и тот же расчёт"""
    rows = {(x["disc"], x["thickness_scale"], x["mesh"]["nr"]): x for x in DOC["method_check"]["rows"]}
    for part in ("aturb", "apt"):
        r = rows[(f"j3656:{part}", 1.0, FA.MESH["nr"])]
        d = next(x for x in DOC["discs"] if x["key"] == f"j3656:{part}")
        f = d["fields"]["iso"]
        assert f["vm_max_MPa"] == pytest.approx(r["vm_max_over_sigma_d"] * r["sigma_d_MPa"], rel=2e-5)
        assert f["life_all_h"] == pytest.approx(r["life_all_h"], rel=2e-6)
        assert f["burst_margin_120"] == pytest.approx(r["burst_margin_120"], rel=2e-6)
        assert d["sigma_d_MPa"] == pytest.approx(r["sigma_d_MPa"], rel=1e-6)


def test_readme_method_numbers():
    """вступление, способ, поле температур, правило зон, пороги, варианты и пересчёт: числа и слова раздела - из JSON и констант"""
    s = _flat()
    v, rp, tm, mth = DOC["variants"], DOC["replay"], DOC["timings"], DOC["method"]
    mem, drops = _members_indep(), mth["hub_drop_K"]["band"]
    ccx = re.search(r"\d+\.\d+", FA.DK.ccx_version()).group(0)
    want = [f"у всех {v['n']} допустимых", f"(`disk.py`, ccx {ccx}, CAX8) локально: {tm['workers']} процесса, {_ru(tm['total_s'])} с",
            f"колонка `{FA.THERMAL_COL}`; ГТ — турбина газогенератора, {mem['turb']['n']} дисков; СТ — силовая турбина, {mem['pt']['n']} дисков",
            f"Δ = {_ru(mth['hub_drop_K']['l2'])} K по квадрату радиуса (`funnel_l2.T_HUB_DROP`)",
            f"перепады {_ru(drops['turb']['lo'], 1)} / {_ru(drops['turb']['med'], 1)} / {_ru(drops['turb']['hi'], 1)} K у ГТ и "
            f"{_ru(drops['pt']['lo'], 1)} / {_ru(drops['pt']['med'], 1)} / {_ru(drops['pt']['hi'], 1)} K у СТ по квадрату радиуса"]
    # члены полосы - таблица из файла теплового расчёта (не из JSON итога)
    sec = _section()
    for f in BAND:
        a, b = mem["turb"][f], mem["pt"][f]
        row = (f"| `{f}` | {a[0]} | {_ru(a[1], 1)} | {_ru(a[2], 3)} | {b[0]} | {_ru(b[1], 1)} | {_ru(b[2], 3)} |")
        assert row in sec, row
    for k, nm in (("turb", "ГТ"), ("pt", "СТ")):
        h = sorted(mem[k]["halves"])
        mid = h[len(h) // 2] if len(h) % 2 else 0.5 * (h[len(h) // 2 - 1] + h[len(h) // 2])
        want.append(f"{nm} {_ru(h[0], 3)}–{_ru(h[-1], 3)}" + (" " if nm == "СТ" else " (медиана ") + ("" if nm == "СТ" else f"{_ru(mid, 3)})"))
        want.append(f"(медиана {_ru(mid, 3)})")
    q = 1 - 0.5 ** 2                                       # доля перепада у R/2 формы по квадрату радиуса
    assert q == DOC["method"]["thermal_members"]["turb"]["theta_half_quadratic"]
    want.append(f"даёт θ(1/2) = {_ru(q, 2)}: она положе источника")
    assert all(h > q for k in ("turb", "pt") for h in mem[k]["halves"])     # «положе источника»
    same = [f for f in BAND if f != "hi" and mem["turb"][f][0] == mem["turb"]["hi"][0]]
    if same:
        want.append(f"У ГТ `hi` и `{same[0]}` — один диск-источник")
    # правило зон, пороги
    want += [f"узлы ближе {_ru(FA.CORNER_FRAC, 2)}·t_об к углу (R, ±t_об/2)",
             f"сходятся и {_ru(FA.CORNER_SENS[0], 3)}, и {_ru(FA.CORNER_FRAC, 2)}, и {_ru(FA.CORNER_SENS[1], 1)} t_об",
             f"с зонами {_ru(FA.CORNER_SENS[0], 3)} и {_ru(FA.CORNER_SENS[1], 1)} t_об",
             "r ≤ R − " + ("" if FA.RIM_T == 1 else _ru(FA.RIM_T, 2) + "·") + "t_об и торца обода в средней плоскости",
             f"местный ресурс ≥ {_ru(FA.LIFE_MIN_H)} ч, запас по разрушающей частоте при 120 % ≥ {_ru(FA.BURST_MIN, 1)} "
             f"(в поле `iso` ≥ {_ru(FA.BURST_MIN - FA.ISO_BURST_TOL, 3)}"]
    assert FA.LIFE_MIN_H == MG.FEA_LIFE_MIN_H == ST.RUPTURE_H and FA.BURST_MIN == MG.FEA_BURST_MIN
    mc = DOC["mesh_convergence"]["corner_frac"]
    assert all(mc[k]["converged"] for k in mc if k != "0") and not mc["0"]["converged"]      # «сходятся и ..., не по всем узлам»
    # варианты, пересчёт, округление
    rd = rp["rule_diff"]
    n_top = sum(1 for x in rd if int(x["j"]) in TOP)
    assert n_top == sum(1 for x in rd if x["in_top50"])
    rc = rp["rounding"]
    want += [f"{v['discs']} дисков, {tm['ccx_cases']} расчётов ccx ({len(FA.FIELDS)} полей) и ещё {DOC['mesh_convergence']['n'] * 2} на второй и третьей сетках",
             f"{v['from_top50']} — из `funnel_l1_top50`, {v['replayed']} — пересчётом", f"top50 на {rp['compared_with_top50']} дисках",
             f"расхождение {_pct(rp['max_rel_diff'], 3)}", f"У {len(rd)} точек пересчёт даёт правило уровня 1, которого в CSV нет",
             f"{n_top} из top50 (сверены выше), {len(rd) - n_top} — только пересчёт",
             f"не больше чем на {_pct(max(x['max_rel'] for x in rc), 3)}, правила CSV достигаются у "
             + (f"всех {len(rc)}" if all(x["csv_rules_reached"] for x in rc) else f"{sum(1 for x in rc if x['csv_rules_reached'])} из {len(rc)}")]
    assert tm["conv_cases"] == 2 * DOC["mesh_convergence"]["n"] and tm["ccx_cases"] == len(FA.FIELDS) * v["discs"]
    # сверка кривой disk.py с кривой уровня 1 (поле iso)
    g = {}
    for d in DOC["discs"]:
        r = d["fields"]["iso"]
        g.setdefault((d["disc"]["material"], d["disc"]["dT_cap"]), []).append(r["life_in713c_h"] / r["life_local_h"])
    k = {m: (dT, sorted(x)) for (m, dT), x in g.items()}
    assert set(k) == {"K418", "CM247LC", "IN718_forged", "IN718"}

    def med(xs):
        n = len(xs)
        return xs[n // 2] if n % 2 else 0.5 * (xs[n // 2 - 1] + xs[n // 2])

    def fm(z):
        return _ru(z, 0) if z >= 100 else _ru(z, 3)
    kk = k["K418"][1]
    want += [f"(dT_cap = {_ru(k['K418'][0])} K) — {fm(med(kk))} (от {fm(kk[0])} до {fm(kk[-1])})",
             f"(dT_cap = +{_ru(k['CM247LC'][0])} K) — {fm(med(k['CM247LC'][1]))}",
             f"у IN718_forged ({_ru(k['IN718_forged'][0], 1)} K) — {fm(med(k['IN718_forged'][1]))}",
             f"у IN718 ({_ru(k['IN718'][0])} K) — {fm(med(k['IN718'][1]))}"]
    assert k["K418"][0] == 0 and max(abs(x - 1) for x in kk) < 0.05          # «без сдвига кривые близки»
    assert med(k["IN718"][1]) > 100 and med(k["IN718_forged"][1]) > 100   # «на порядки мягче»
    assert not v["dropped"] and "Ничего не отброшено" in s
    miss = _missing(want, s)
    assert not miss, miss


def test_readme_method_check():
    """проверка способа: тонкий равнопрочный диск (напряжения и ресурс), тонкий диск постоянной толщины против Ламе, настоящая
    толщина - числа из строк проверки"""
    s = _flat()
    mc = DOC["method_check"]
    thin = [x for x in mc["rows"] if x["thickness_scale"] != 1.0]
    lof = [x["life_local_h"] / x["life_fast_h"] for x in thin]
    band = {x["disc"]: x["life_band"] for x in thin}
    uni = mc["uniform"]
    lol = [x["life_over_lame"] for x in uni]
    rows = {(x["disc"], x["thickness_scale"], x["mesh"]["nr"]): x for x in mc["rows"]}
    t, p = rows[("j3656:aturb", 1.0, FA.MESH["nr"])], rows[("j3656:apt", 1.0, FA.MESH["nr"])]
    want = [f"толщиной × {_ru(FA.THIN_SCALE, 2)} при равномерной температуре",
            f"не больше чем на {_pct(max(x['mid_dev_web'] for x in thin), 2)} на полотне (r ≤ 0,9 R; допуск {_pct(FA.METHOD_TOL, 1)})",
            f"Ресурс правила — {_ru(min(lof), 3)}–{_ru(max(lof), 3)} быстрой модели; допуск — отклонение напряжений {_pct(FA.METHOD_TOL, 1)}",
            f"{_ru(band['j3656:aturb'][0], 3)}–{_ru(band['j3656:aturb'][1], 3)} у ГТ, {_ru(band['j3656:apt'][0], 3)}–{_ru(band['j3656:apt'][1], 3)} у СТ",
            f"Правило лежит до {_pct(1 - min(lof), 1)} ниже быстрой модели даже там, где она точна",
            f"отклонение до {_pct(max(x['mid_dev_all'] for x in thin), 2)} при r = R",
            f"с полем температур члена `{FA.UNIFORM_MEMBER}` против решения Ламе",
            f"отличаются не больше чем на {_pct(max(x['dev_all'] for x in uni), 2)} σ_d (у торца обода — {_pct(max(x['dev_rim'] for x in uni), 2)})",
            f"ресурс — {_ru(min(lol), 4)}–{_ru(max(lol), 4)} ресурса по Ламе",
            "Проверка пройдена" if mc["passed"] else "Проверка НЕ ПРОЙДЕНА",
            f"(t_ст/R = {_ru(t['t_hub_over_R'], 2)}) отклонение от σ_d на полотне {_pct(t['mid_dev_web'], 0)}, пик Мизеса "
            f"{_ru(t['vm_max_over_sigma_d'], 2)} σ_d в центре и ресурс {_ru(t['life_local_h'])} ч вместо {_ru(t['life_fast_h'])} ч",
            f"(t_ст/R = {_ru(p['t_hub_over_R'], 2)}) — {_pct(p['mid_dev_web'], 1)}, {_ru(p['vm_max_over_sigma_d'], 2)} σ_d и {_ru(p['life_local_h'])} ч"]
    assert all(abs(x["mid_dev_all_at_r_mm"] - _disc(3656, "turb" if x["disc"].endswith("aturb") else "pt")["R"] * 1e3) < 0.01 for x in thin
               if x["mid_dev_all"] == max(y["mid_dev_all"] for y in thin))                       # «при r = R»
    assert t["vm_max_at"]["r_mm"] < 0.01 * _disc(3656, "turb")["R"] * 1e3                         # «в центре»
    assert all(lo <= x <= hi for x, (lo, hi) in zip(lof, [x["life_band"] for x in thin])) and min(lof) < 1
    miss = _missing(want, s)
    assert not miss, miss


def _dcol(f):
    mem, drops, l2 = _members_indep(), DOC["method"]["hub_drop_K"]["band"], _ru(DOC["method"]["hub_drop_K"]["l2"])
    if f == "iso":
        return "0 / 0"
    if f == "l2":
        return f"{l2} / {l2}"
    if f == "envelope":
        return f"`{BAND[0]}` … `{BAND[-1]}`"
    if f == "qenvelope":
        return f"`{QBAND[0]}` … `{QBAND[-1]}`"
    if f in QBAND:
        return f"{_ru(drops['turb'][f[1:]], 1)} / {_ru(drops['pt'][f[1:]], 1)}"
    return f"{_ru(mem['turb'][f][1], 1)} / {_ru(mem['pt'][f][1], 1)}"


LAB = dict({f: f"`{f}`" for f in FA.FIELDS}, envelope="огибающая (вердикт)", qenvelope="`qenvelope` (прежний вердикт)")


def test_readme_fields_tables():
    """обе таблицы полей: строка за строкой - из независимого пересчёта сводок по списку дисков"""
    sec = _section()
    want = []
    def med(xs):
        n = len(xs)
        return xs[n // 2] if n % 2 else 0.5 * (xs[n // 2 - 1] + xs[n // 2])
    for f in VIEWS:
        fail, var = _recount(f)
        bad = var["life"] | var["burst"]
        rows = [(d, _view(d, f)) for d in DOC["discs"]]
        lr = {p: sorted(r["life_local_h"] / d["fast"]["life_h"] for d, r in rows if d["part"] == p and r["life_local_h"] is not None)
              for p in ("aturb", "apt")}
        allr = sorted(lr["aturb"] + lr["apt"])
        want.append(f"| {LAB[f]} | {_dcol(f)} | {fail[('aturb', 'life')]} | {fail[('apt', 'life')]} | {len(bad)} | "
                    f"{_ru(med(lr['aturb']), 2)} / {_ru(med(lr['apt']), 2)} ({_ru(allr[0], 3)}) | {sum(1 for q in allr if q < 1)} |")
        want.append(f"| {LAB[f]} | {len(bad)} | {len(var['body'])} | {len(bad - var['body'] - var['burst'])} | {len(var['all'] - bad)} | "
                    f"{len(var['all'] | var['burst'])} | {len(var['s1'] | var['burst'])} | {len(var['x2'])} |")
    miss = _missing(want, sec)
    assert not miss, miss


def test_readme_findings_numbers():
    """выводы: запас, оптимизм быстрой модели, холодный центр, σ1, архетипы, экстраполяция кривой, сходимость, толщина"""
    s = _flat()
    sm, mcv, mc = DOC["summary"], DOC["mesh_convergence"], DOC["method_check"]
    discs = DOC["discs"]
    grad = [f for f in FA.FIELDS if f != "iso"]
    br = [_view(d, f)["burst_margin_120"] / d["fast"]["burst_margin_120"] for f in grad for d in discs]
    assert min(br) > 1 and all(not FA.disc_pass(_view(d, f), burst_min=FA.burst_min_of(f))[0] is False for f in VIEWS for d in discs)
    iso = [d["fields"]["iso"]["life_local_h"] / d["fast"]["life_h"] for d in discs]
    want = [f"выше на {_pct(FA._sig(min(br), 5) - 1, 1)}–{_pct(FA._sig(max(br), 5) - 1, 1)} (холодный центр прочнее)",
            f"оптимистична по ресурсу у всех {sum(1 for q in iso if q < 1)} дисков", f"наименьшее — {_ru(min(iso), 3)}"]
    assert sum(1 for q in iso if q < 1) == len(discs)                               # «у всех»
    # холодный центр: СТ выше быстрой модели по медиане, ГТ - ниже у всех
    e = {p: sorted(d["envelope"]["life_local_h"] / d["fast"]["life_h"] for d in discs if d["part"] == p) for p in ("aturb", "apt")}
    n_p = sum(1 for q in e["apt"] if q < 1)
    assert float(np.median(e["apt"])) > 1 and max(e["aturb"]) < 1                 # «выше» у СТ, «у всех» ГТ ниже
    qe = sorted(d["qenvelope"]["life_local_h"] / d["fast"]["life_h"] for d in discs if d["part"] == "aturb")
    assert float(np.median(qe)) > 1                                                  # «у ГТ было наоборот»
    want += [f"(медиана {_ru(float(np.median(e['apt'])), 2)}; ниже — у {n_p} {_gd(n_p)}, наименьшее {_ru(e['apt'][0], 3)})",
             f"термические напряжения разгружают обод. У дисков ГТ — наоборот: ресурс ниже быстрой модели у всех {len(e['aturb'])} (медиана {_ru(float(np.median(e['aturb'])), 3)}, наибольшее {_ru(e['aturb'][-1], 3)})",
             f"(`hi`, {_ru(_members_indep()['turb']['hi'][1], 1)} K)", f"`qenvelope` {_ru(float(np.median(qe)), 2)}): вывод зависит от формы"]
    # σ1: отказы, место и величина - пересчётом
    s1v = {d["j"] for d in discs if not _ok(d["envelope"]["life_s1_h"])}
    s1d = [d for d in discs if not _ok(d["envelope"]["life_s1_h"])]
    face, other = [], []
    for d in s1d:
        f = min(BAND, key=lambda f: d["fields"][f]["life_s1_h"] if d["fields"][f]["life_s1_h"] is not None else math.inf)
        a = d["fields"][f]["life_s1_at"]
        q = a["s1_MPa"] / d["sigma_d_MPa"]
        onR = abs(a["r_mm"] / (d["disc"]["R"] * 1e3) - 1) < 1e-6
        (face if onR and q <= 1 + FA.METHOD_TOL else other).append((d, q))
        assert a["s1_MPa"] == pytest.approx(max(a["st_MPa"], 0.5 * (a["sr_MPa"] + a["sz_MPa"]) + math.hypot(0.5 * (a["sr_MPa"] - a["sz_MPa"]), a["trz_MPa"])), rel=1e-5)
    fr = [d["envelope"]["life_s1_h"] / d["fast"]["life_h"] for d, _ in face]
    per = [len({d["j"] for d in discs if not _ok(d["fields"][f]["life_s1_h"])}) for f in BAND]
    assert all(d["part"] == "apt" for d, _ in other) and len(face) > len(other)        # «почти все», «остальные - СТ»
    want += [f"отказывают {len(s1v)} {_pl(len(s1v), 'вариант', 'варианта', 'вариантов')} огибающей ({min(per)}–{max(per)} в каждом члене полосы)",
             f"У {len(face)} из {len(s1d)} дисков с отказом по σ1 наименьший ресурс — на торце обода",
             f"σ1/σ_d = {_ru(min(q for _, q in face), 4)}–{_ru(max(q for _, q in face), 4)}, ресурс {_ru(min(fr), 4)}–{_ru(max(fr), 4)} быстрой модели",
             f"Остальные {len(other)} — диски СТ с σ1 > {_ru(1 + FA.METHOD_TOL, 3)} σ_d в теле"]
    # архетипы, «минимальная ×2»
    bad = {d["j"] for d in _env_fail()}
    arch = Counter(ROWS[j]["arch"] for j in bad)
    x2 = {d["j"] for d in discs if d["envelope"]["life_local_h"] is not None and d["envelope"]["life_local_h"] < 2 * LIFE_MIN}
    want += ["По архетипам (огибающая): " + ", ".join(f"{k} {n}" for k, n in sorted(arch.items(), key=lambda t: -t[1])),
             f"отказали бы {len(x2)} {_pl(len(x2), 'вариант', 'варианта', 'вариантов')} — справка"]
    # экстраполяция кривой: напряжение выше данных - по самой кривой
    L = ST._data()["lmp"]
    ex = [d for d in discs if d["envelope"]["life_extrapolated"]]
    for d in ex:
        f, a = _gov_at(d)
        assert ST.rupture_hours(a["vm_MPa"] * 1.001, a["T_C"], d["disc"]["dT_cap"])[1]
        lo_s = 10 ** (L["a"] + L["b"] * L["P_range"][0] * 0.97 + L["c"] * (L["P_range"][0] * 0.97) ** 2)   # σ на нижней границе P
        assert a["vm_MPa"] > lo_s                                                    # «напряжение выше наибольшего в данных»
    exf = [f for f in FA.FIELDS if f != "iso" and any(d["fields"][f]["life_extrapolated"] for d in discs)]
    assert {_gov_at(d)[0] for d in ex} <= {"hi", "flat"} and set(exf) == {"hi", "flat"}
    exp = [d for d in ex if _ok(d["envelope"]["life_local_h"])]
    want += [f"у {len(ex)} {_gd(len(ex))} огибающей — все в поле `hi`",
             f"из них {len(exp)} {_pl(len(exp), 'диск', 'диска', 'дисков')} проходят (" + ", ".join(f"{m} {n}" for m, n in Counter(d["disc"]["material"] for d in exp).most_common()) + ")",
             f"при равномерной температуре — у {sum(1 for d in discs if d['fields']['iso']['life_extrapolated'])} {_gd(sum(1 for d in discs if d['fields']['iso']['life_extrapolated']))}, "
             f"в полях `hi`, `flat` — у {sum(1 for d in discs if d['fields']['hi']['life_extrapolated'])} {_gd(sum(1 for d in discs if d['fields']['hi']['life_extrapolated']))}"]
    # сходимость - пересчётом по строкам
    rows = mcv["rows"]

    def mx(k, w, rel_only=False):
        xs = [abs(r[w][k]) for r in rows if r[w][k] is not None and (not rel_only or min(x for x in r["values"][k] if x is not None) <= FA.CONV_RELEVANT * LIFE_MIN)]
        return max(xs)
    big = [r for r in rows if r["rel_fine_fine2"]["life_body_h"] is not None and abs(r["rel_fine_fine2"]["life_body_h"]) > FA.CONV_TOL]
    bmin = min(min(r["values"]["life_body_h"]) for r in big)
    k = int(math.floor(math.log10(bmin)))
    sci = f"{_ru(bmin / 10 ** k, 1)}·10" + str(k).translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))
    nfall = sum(1 for r in rows if r["values"]["life_all_h"][0] > r["values"]["life_all_h"][1] > r["values"]["life_all_h"][2])
    flips = sum(1 for r in rows if len({_ok(x) for x in r["values"]["life_local_h"]}) > 1)
    flips_all = sum(1 for r in rows if len({_ok(x) for x in r["values"]["life_all_h"]}) > 1)
    nn = sum(1 for r in rows if r["reason"] == "near")
    want += [f"Сетка: {len(rows)} {_pl(len(rows), 'диск', 'диска', 'дисков')} — {nn} с ресурсом вердикта в {_ru(FA.FINE_BAND[0], 1)}–{_ru(FA.FINE_BAND[1], 0)} × 25 000 ч и "
             f"{len(rows) - nn} с отказом только в зоне угла",
             f"на сетках {FA.MESH_FINE['nr']} × {FA.MESH_FINE['nz']} и {FA.MESH_FINE2['nr']} × {FA.MESH_FINE2['nz']}",
             f"не больше чем на {_pct(mx('life_local_h', 'rel_main_fine'), 1)} ({FA.MESH['nr']} × {FA.MESH['nz']} → {FA.MESH_FINE['nr']} × {FA.MESH_FINE['nz']}) и на "
             f"{_pct(mx('life_local_h', 'rel_fine_fine2'), 2)} ({FA.MESH_FINE['nr']} × {FA.MESH_FINE['nz']} → {FA.MESH_FINE2['nr']} × {FA.MESH_FINE2['nz']}) — сошёлся",
             f"на {_pct(mx(FA.LIFE_SENS_KEYS[0], 'rel_fine_fine2'), 2)} и {_pct(mx(FA.LIFE_SENS_KEYS[1], 'rel_fine_fine2'), 2)}, на торце в средней плоскости — на "
             f"{_pct(mx('life_rim_mid_h', 'rel_fine_fine2'), 2)}",
             f"меняется на {_pct(mx('life_all_h', 'rel_fine_fine2'), 1)} на третьей сетке и падает с каждой сеткой у {nfall} из {len(rows)}: не сходится",
             f"при ресурсе до {_ru(FA.CONV_RELEVANT, 0)} × 25 000 ч — на {_pct(mx('life_body_h', 'rel_fine_fine2', True), 2)}; больше {_pct(FA.CONV_TOL, 0)} — только у тел с ресурсом "
             f"не меньше {sci} ч (до {_pct(mx('life_body_h', 'rel_fine_fine2'), 0)})",
             f"Пик Мизеса — на {_pct(mx('vm_max_MPa', 'rel_fine_fine2'), 2)}"]
    assert mx("life_local_h", "rel_fine_fine2") <= FA.CONV_TOL < mx("life_all_h", "rel_fine_fine2")   # «сошёлся», «не сходится»
    assert mx("life_body_h", "rel_fine_fine2", True) <= FA.CONV_TOL and bmin > FA.CONV_RELEVANT * LIFE_MIN
    assert flips == 0 and "Вердикт по правилу не изменился ни у одного" in s
    assert (flips_all == 0) == ("по всем узлам — тоже" in s)
    # толщина ступицы (iso)
    sec = _section()
    for row in DOC["thickness_iso"]:
        lo, hi = row["t_hub_over_R"]
        sel = [d for d in discs if d["t_hub_over_R"] >= lo and (hi is None or d["t_hub_over_R"] < hi)]
        vm = sorted(d["fields"]["iso"]["vm_max_MPa"] / d["sigma_d_MPa"] for d in sel)
        rng = f"{_ru(lo, 2)}–{_ru(hi, 2)}" if hi is not None else f"≥ {_ru(lo, 2)}"
        r = f"| {rng} | {len(sel)} | {_ru(float(np.median(vm)), 2)} | {_ru(vm[-1], 2)} | {sum(1 for d in sel if not _ok(d['fields']['iso']['life_local_h']))} |"
        assert r in sec, r
    assert DOC["flags"]["items"][0]["text"].startswith("σN: N узлов горячее таблицы предела текучести")
    assert DOC["flags"]["items"][0]["n"] == DOC["flags"]["n_cases"] == len(FA.FIELDS) * len(discs)
    want.append(f"Во всех {DOC['flags']['n_cases']} случаях часть узлов горячее таблицы σ0,2")
    miss = _missing(want, s)
    assert not miss, miss


def test_readme_failure_claims():
    """кто отказывает и где: сплавы, правило выбора σ_d, толщина ступицы, член, зона, механизм у обода - из записей дисков"""
    s = _flat()
    fails = _env_fail()
    ft = [d for d in fails if d["part"] == "aturb"]
    fp = [d for d in fails if d["part"] == "apt"]
    bad = {d["j"] for d in fails}
    want = [f"Отказы вердикта — {len(bad)} {_pl(len(bad), 'вариант', 'варианта', 'вариантов')} из {DOC['variants']['n']}, все по ресурсу: "
            f"{len(ft)} {_pl(len(ft), 'диск', 'диска', 'дисков')} ГТ и {len(fp)} {_pl(len(fp), 'диск', 'диска', 'дисков')} СТ"]
    # ГТ: у обода, член hi, механизм
    gov = [(_gov_at(d), d) for d in ft]
    assert {f for (f, _), _ in gov} <= {"hi", "flat"}                   # у ГТ hi и flat - один диск-источник
    assert all(d["fields"]["hi"]["life_local_h"] == d["envelope"]["life_local_h"] for d in ft)        # «в поле `hi`»
    assert all(abs(a["r_mm"] / (d["disc"]["R"] * 1e3) - 1) < 1e-4 for (_, a), d in gov)          # «у обода (r = R)»
    dt = [a["d_corner_mm"] / (d["disc"]["t_rim"] * 1e3) for (_, a), d in gov]
    sr = [a["sr_MPa"] / d["sigma_d_MPa"] for (_, a), d in gov]
    st = sorted(a["st_MPa"] for (_, a), _ in gov)
    vm = [a["vm_MPa"] / d["sigma_d_MPa"] for (_, a), d in gov]
    assert min(dt) >= FA.CORNER_FRAC - 1e-3 and max(dt) <= 0.5 + 1e-3 and max(st) < 0
    for (_, a), _ in gov:
        assert a["vm_MPa"] == pytest.approx(math.sqrt(0.5 * ((a["sr_MPa"] - a["sz_MPa"]) ** 2 + (a["sz_MPa"] - a["st_MPa"]) ** 2 + (a["st_MPa"] - a["sr_MPa"]) ** 2)
                                                      + 3 * a["trz_MPa"] ** 2), rel=1e-5)
    mt = Counter(d["disc"]["material"] for d in ft)
    rupt = [d for d in ft if d["disc"]["governed_by"] == "длительная прочность"]
    burst = [d for d in ft if d["disc"]["governed_by"] != "длительная прочность"]
    n718 = sum(1 for d in DOC["discs"] if d["part"] == "aturb" and d["disc"]["material"] == "IN718_forged")
    assert {d["disc"]["material"] for d in rupt} == {"IN718_forged"} and len(rupt) == n718            # «все диски ГТ из этого сплава»
    assert all(d["disc"]["governed_by"] == "разрушение при 120 %" for d in burst)
    qft = [d for d in DOC["discs"] if d["part"] == "aturb" and not _ok(d["qenvelope"]["life_local_h"])]
    assert not ({d["key"] for d in burst} & {d["key"] for d in qft})                                  # «только с профилем источника»
    mb = ", ".join(f"{n} `{m}`" for m, n in sorted(Counter(d["disc"]["material"] for d in burst).items()))
    want += [f"ГТ — все у обода (r = R) в поле `hi`, узел наименьшего ресурса между границей зоны угла и средней плоскостью (расстояние до "
             f"угла {_ru(min(dt), 2)}–{_ru(max(dt), 2)} t_об). Там σr = {_ru(min(sr), 3)}–{_ru(max(sr), 3)} σ_d от тяги лопаток, σθ от перепада сжимающие "
             f"({_ru(st[0])} … {_ru(st[-1])} МПа, медиана {_ru(float(np.median(st)))}), и напряжение по Мизесу растёт до {_ru(min(vm), 2)}–{_ru(max(vm), 2)} σ_d",
             f"{len(rupt)} из {len(ft)} — `{'`, `'.join(sorted({d['disc']['material'] for d in rupt}))}` (это все диски ГТ из этого сплава)",
             f"ещё {len(burst)} ({mb}) выбраны по разрушению", f"(`qenvelope`: {len(qft)} {_pl(len(qft), 'диск', 'диска', 'дисков')} ГТ, все `"
             + "`, `".join(sorted({d["disc"]["material"] for d in qft})) + "`)",
             f"t_ст/R ≥ {_ru(math.floor(min(d['t_hub_over_R'] for d in ft) * 100) / 100, 2)}."]
    assert sum(mt.values()) == len(ft)
    # СТ: сплав, правило, тело/обод, место
    assert {d["disc"]["material"] for d in fp} == {"IN718"} and all(d["disc"]["governed_by"] == "длительная прочность" for d in fp)
    body = [d for d in fp if not _ok(d["envelope"]["life_body_h"])]
    rim = [d for d in fp if _ok(d["envelope"]["life_body_h"])]
    centre = [d for d in body if _gov_at(d)[1]["r_mm"] <= 0.01 * d["disc"]["R"] * 1e3]
    assert all(_gov_at(d)[0] == "lo" for d in centre) and all(_gov_at(d)[0] in ("hi", "flat") for d in body if d not in centre)
    assert all(_gov_at(d)[0] in ("hi", "flat") and abs(_gov_at(d)[1]["r_mm"] / (d["disc"]["R"] * 1e3) - 1) < 1e-4 for d in rim)
    want += [f"СТ — все `IN718`, выбраны по длительной прочности, t_ст/R ≥ {_ru(math.floor(min(d['t_hub_over_R'] for d in fp) * 100) / 100, 2)}",
             f"Отказ в теле диска — у {len(body)} {_gd(len(body))}: у {len(centre)} наименьший ресурс — в центре в поле `lo`",
             f"у {len(body) - len(centre)} — у обода в поле `hi`. Ещё у {len(rim)} {_gd(len(rim))} — только у обода в поле `hi`"]
    # классы по вариантам, средняя плоскость торца, угол
    vb = {d["j"] for d in fails if not _ok(d["envelope"]["life_body_h"])}
    ro = [d for d in fails if _ok(d["envelope"]["life_body_h"])]
    rmf = [d for d in ro if not _ok(d["envelope"]["life_rim_mid_h"])]
    rmp = [d for d in ro if _ok(d["envelope"]["life_rim_mid_h"])]
    co = {d["j"] for d in DOC["discs"] if not _ok(d["envelope"]["life_all_h"])} - bad
    va = {d["j"] for d in DOC["discs"] if not _ok(d["envelope"]["life_all_h"])}
    want += [f"Отказ в теле диска: {len(vb)} {_pl(len(vb), 'вариант', 'варианта', 'вариантов')} — вердикт модели",
             f"Только у обода: {len(bad - vb)} {_pl(len(bad - vb), 'вариант', 'варианта', 'вариантов')} — оценка, нужен расчёт обода с замком",
             f"Из этих {len(ro)} {_gd(len(ro))} у {len(rmf)} ресурс ниже 25 000 ч и на торце в средней плоскости",
             f"Ещё {len(co)} {_pl(len(co), 'вариант', 'варианта', 'вариантов')} отказывают только в зоне угла (по всем узлам — {len(va)})"]
    if rmp:
        want.append(f"у {len(rmp)} ({', '.join(d['key'] for d in rmp)}) — только между зоной угла и средней плоскостью")
    miss = _missing(want, s)
    assert not miss, miss


def test_readme_remerge_numbers():
    """повторное слияние: счёт, архетипы, против отбора d0ff, лидеры (по CSV), таблица выбывших, вошедшие, чувствительность"""
    s = _flat()
    sec = _section()
    c = RM["counts"]
    prev = json.load(open(FA.REMERGE36, encoding="utf-8"))
    bad = {d["j"] for d in _env_fail()}
    want = [f"Допустимых {c['feasible_before']} → {c['feasible_after']}: отсеяно {c['rejected_now']} ({c['rejected_now'] - len(bad)} "
            f"{_pl(c['rejected_now'] - len(bad), 'вариант', 'варианта', 'вариантов')} с радиальной турбиной по d0ff и {len(bad)} — по осевому диску), "
            f"по запасу — {c['rejected_burst']}",
            f"выбыло {c['prior_top50_rejected']}, совпадение {c['overlap']}", _ru(c["mean_score_before"], 4) + " → " + _ru(c["mean_score_after"], 4),
            f"хуже {c['positions_worse']}, лучше {c['positions_better']}", f"Ниш {c['niches_before']} → {c['niches_after']}"]
    for k in set(c["archetypes_before"]) | set(c["archetypes_after"]):
        want.append(f"{k} {c['archetypes_before'].get(k, 0)} → {c['archetypes_after'].get(k, 0)}")
    sel_prev = [r["j"] for r in prev["selected_after"]]
    sel_now = [r["j"] for r in RM["selected_after"]]
    dropped = [j for j in sel_prev if j not in set(sel_now)]
    added = [j for j in sel_now if j not in set(sel_prev)]
    want.append(f"совпадение {len(set(sel_prev) & set(sel_now))}, выбыло {len(dropped)}, вошло {len(added)}")
    # лидеры - по CSV и отсеянным
    rej_now = {r["j"] for r in RM["rejected"]}
    rej_prev = {r["j"] for r in prev["rejected"]}
    feas_now = [j for j, r in ROWS.items() if r["feasible"] == "1" and j not in rej_now]
    feas_prev = [j for j, r in ROWS.items() if r["feasible"] == "1" and j not in rej_prev]
    be, be0 = (max(x, key=lambda j: float(ROWS[j]["eta_el"])) for x in (feas_now, feas_prev))
    bs, bs0 = (max(x, key=lambda j: float(ROWS[j]["score"])) for x in (feas_now, feas_prev))
    assert be == be0 and bs != bs0 and bs0 in rej_now
    dk = {d["key"]: d for d in DOC["discs"]}

    def weakest(j, key="life_local_h"):
        return min((p for p in ("aturb", "apt")), key=lambda p: dk[f"j{j}:{p}"]["envelope"][key] if dk[f"j{j}:{p}"]["envelope"][key] is not None else math.inf)
    la = []
    for nm, j in (("по КПД остаётся", be), ("по оценке теперь", bs)):
        p, pa = weakest(j), weakest(j, "life_all_h")
        lv, lall = dk[f"j{j}:{p}"]["envelope"]["life_local_h"], dk[f"j{j}:{pa}"]["envelope"]["life_all_h"]
        assert _ok(lv)
        la.append(lall)
        want.append(f"Лидер {nm} — idx {ROWS[j]['idx']} (j = {j}, {ROWS[j]['arch']}, "
                    + (f"{_ru(float(ROWS[j]['eta_el']), 2)} % на клеммах" if j == be else _ru(float(ROWS[j]["score"]), 3))
                    + f"): ресурс диска {PN[p]} по правилу {_ru(lv)} ч, по всем узлам {_ru(lall)} ч" + (" — отказ в зоне угла" if not _ok(lall) else ""))
    if all(not _ok(x) for x in la):
        want.append("Лидеры — оценка: оба проходят только по правилу (вне зоны угла)")
    p0 = weakest(bs0)
    e0 = dk[f"j{bs0}:{p0}"]["envelope"]
    want.append(f"Прежний лидер по оценке idx {ROWS[bs0]['idx']} (j = {bs0}, {_ru(float(ROWS[bs0]['score']), 3)}) выбыл: ресурс диска {PN[p0]} "
                f"{_ru(e0['life_local_h'])} ч по правилу, {_ru(e0['life_rim_mid_h'])} ч на торце в средней плоскости, {_ru(e0['life_all_h'])} ч по всем узлам (поле `{e0['life_by']}`)")
    miss = _missing(want, s)
    # таблица выбывших
    assert set(dropped) <= rej_now                        # выбыли только отсеянные
    rank = {r["j"]: r["div_rank"] for r in prev["selected_after"]}
    rj = {r["j"]: r for r in RM["rejected"]}
    for j in dropped:
        lives = {k: v for k, v in rj[j]["fea_life_h"].items() if k in ("aturb", "apt") and v is not None and v < LIFE_MIN}
        part = min(lives, key=lives.get)
        ee = dk[f"j{j}:{part}"]["envelope"]
        assert lives[part] == pytest.approx(ee["life_local_h"], abs=0.05)                   # merge_l1 округляет до 0,1 ч
        row = (f"| {j} | {rj[j]['idx']} | {rj[j]['arch']} | {rank[j]} | {PN[part]} | {_ru(ee['life_local_h'])} | `{ee['life_by']}` | "
               f"{'тело' if not _ok(ee['life_body_h']) else 'только обод'} | {_ru(ee['life_rim_mid_h'])} |")
        if row not in sec:
            miss.append(row)
    vosh = sec.split("Вошли: ", 1)[1].split("\n", 1)[0]
    assert vosh.rstrip(".") == ", ".join(f"{j} ({ROWS[j]['arch']})" for j in added)
    # чувствительность: таблица - по JSON повторных слияний (их пересчёт - test_remerge_sensitivity)
    sens, vsl = DOC["remerge"]["sensitivity"], DOC["remerge"]["vs_life_remerge"]
    assert set(sens) == {k for k, _ in [(FA.sel_name(v, lk), 0) for v, lk in FA.SENS]}
    rows = [ln for ln in sec.splitlines() if ln.startswith("| ") and ln.count("|") == 4 and ln.split("|")[2].strip().isdigit()]
    got = sorted((int(ln.split("|")[2]), int(ln.split("|")[3])) for ln in rows)
    exp = sorted([(c["feasible_after"], len(set(sel_prev) & set(sel_now)))] + [(sens[k]["feasible_after"], vsl[k]["overlap"]) for k in sens])
    assert got == exp, (got, exp)
    assert f"| вердикт | {c['feasible_after']} | {len(set(sel_prev) & set(sel_now))} |" in sec
    assert "| `qenvelope` по всем узлам (прежний вердикт этого раздела) | " + f"{sens['qenvelope/all']['feasible_after']} |" in sec
    assert not miss, miss


PREV_COMMIT = "428604d"                 # итог этого модуля до исправления (квадрат радиуса, ресурс по всем узлам)


def test_readme_previous_verdict_is_qenvelope_all():
    """«прежний вердикт этого раздела» = `qenvelope` по всем узлам: отказы и допустимые после слияния совпадают с итогом коммита
    PREV_COMMIT (без истории git - пропуск)"""
    import subprocess
    rel_ = os.path.relpath(FA.OUT, REPO)
    try:
        old = json.loads(subprocess.run(["git", "-C", REPO, "show", f"{PREV_COMMIT}:{rel_}"], capture_output=True, check=True).stdout)
    except (subprocess.CalledProcessError, FileNotFoundError, ValueError):
        pytest.skip("нет истории git с прежним итогом")
    q = DOC["summary"]["qenvelope"]
    assert q["variants_fail_all"] == old["summary"]["envelope"]["variants_fail"]
    assert DOC["remerge"]["sensitivity"]["qenvelope/all"]["feasible_after"] == old["remerge"]["main"]["feasible_after"]
    ax = {d["key"]: (d["qenvelope"]["burst_margin_120"], d["qenvelope"]["life_all_h"]) for d in DOC["discs"]}
    assert len(_feasible_after(ax)[1]) == old["remerge"]["main"]["feasible_after"]
    oldd = {d["key"]: d for d in old["discs"]}
    for d in DOC["discs"]:                                 # поля qlo, qmed, qhi = прежние lo, med, hi (ресурс по всем узлам)
        for f in QBAND:
            assert d["fields"][f]["life_all_h"] == oldd[d["key"]]["fields"][f[1:]]["life_local_h"]


def test_readme_next_step_and_caveats():
    """оговорки и следующий шаг: утверждения - из данных"""
    s = _flat()
    fp = [d for d in _env_fail() if d["part"] == "apt"]
    want = [f"у СТ — `IN718` с толстой ступицей (t_ст/R ≥ {_ru(math.floor(min(d['t_hub_over_R'] for d in fp) * 100) / 100, 2)}) в центре",
            "Отказы только у обода — оценка, нужен расчёт обода с замком",
            "Вердикт — по Мизесу; по наибольшему главному напряжению отказов много больше"]
    ft = [d for d in _env_fail() if d["part"] == "aturb"]
    assert {d["disc"]["material"] for d in ft if d["disc"]["governed_by"] == "длительная прочность"} == {"IN718_forged"}
    assert "у ГТ — `IN718_forged` у обода при наибольшем перепаде" in s
    assert any(d["envelope"]["life_extrapolated"] and _ok(d["envelope"]["life_local_h"]) and d["part"] == "aturb" for d in DOC["discs"])
    assert "кривая сплава при высоких напряжениях (экстраполяция у прошедших ГТ)" in s
    miss = _missing(want, s)
    assert not miss, miss


def test_readme_files_row():
    """строка таблицы «Файлы»: файлы модуля и число полей - из модуля"""
    text = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()
    files = text.split("## Файлы", 1)[1].split("\n## ", 1)[0]
    row = next(ln for ln in files.splitlines() if "`fea_axial_l1.py`" in ln)
    for name in ("fea_axial_l1.py", "test_fea_axial_l1.py", "l1_v36_fea_axial.json", "l1_v36_fea_axial_results.json",
                 "l1_v36_fea_axial_remerge.json"):
        assert f"`{name}`" in row, name
    assert f"{DOC['variants']['n']} варианта × 2 диска × {len(FA.FIELDS)} полей температур" in row
