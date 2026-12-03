#!/usr/bin/env python3
"""Проверки генератора CalculiX семейства «корпус-оболочка и рама» (shell_ccx.py) — pytest.

Быстрые (без ccx, < 1 с каждая):
 1. Полосы отстройки (решение владельца 03.12.2026): центры 1× и 2× частоты ротора, 50 и 100 Гц, ±15 %; верх покрытия
    мод 1,1·1,15·2·f_op; band_check — запас, нарушение, неполное покрытие.
 2. Схемы опор: строки *BOUNDARY (rear_lat — по умолчанию, determinate, both_x).
 3. Подпись моды на сетке c000 без ccx: жёсткий сдвиг по x — доля x ≥ 0,99, гармоника n = 1 ≥ 0,99, доля ротора =
    m_r / M ± 1 %; только ротор по оси — «ротор осевая»; овализация стенки — «оболочка n ≥ 2».
 4. Массы: *MASS = 767,17 + 150 + 18 кг (с внутренними деталями и бобышками) и 767,17 кг без них.
 5. Картридж: стойки до обечайки (длина во входе против быстрой модели ± 5 мм), обечайка не вывернута, цилиндры обечайки —
    масса в пределах 3 % от быстрой модели, пружины посадки (Σk = K_SPIGOT поперёк в каждой плоскости).
 6. Роль случая: canonical → element_check.
 7. Вход ccx: опоры, шаг частот до f_cover, шаги k_x и k_y, материалы жёстких связей; разбор .dat (фикстура).

С ccx (отдельная группа test_ccx_*: пропуск без ccx; грубая сетка, 1 поток, ≤ 70 с на случай): регрессия прежней схемы
(determinate, без обечайки и масс 03.12.2026) против чисел плана 03.12.2026 — c028 20,95 Гц, k_x 1,56·10⁷, k_y 4,57·10⁸;
c000 k_x 1,51·10⁸, k_y 4,07·10⁸; c021 100,26 Гц; c028 с массами 19,4 Гц; c028 по схеме rear_lat с обечайкой.
Числа плана — фикстуры (пометка FIXTURE): получены прежним генератором на грубой сетке.
"""
import functools
import json
import math
import os
import shutil
import sys
import tempfile

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")   # один поток: на занятой машине многопоточный BLAS при импорте shell_model идёт минутами

import numpy as np  # noqa: E402
import pytest  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import shell_ccx as SC  # noqa: E402
import shell_model as SM  # noqa: E402

CASES = json.load(open(os.path.join(HERE, "verify_elites.json"), encoding="utf-8"))["cases"]
HAS_CCX = shutil.which("ccx") is not None
needs_ccx = pytest.mark.skipif(not HAS_CCX, reason="нет ccx (CalculiX) в PATH")


def _params(tag):
    c = CASES[int(tag[1:])]
    p = SM.reference_params(c["variant"], c["reference"]) if c["kind"] == "reference" else SM.decode(c["genome"])
    return p, c["variant"]


@functools.lru_cache(maxsize=None)
def _model(tag, cartridge="sleeve", mounts=SC.MOUNTS_DEFAULT, extra_masses=True):
    p, v = _params(tag)
    m = SC.build_model(p, v, "coarse", cartridge=cartridge)
    asm = SC.assemble(m, mounts=mounts, extra_masses=extra_masses)
    path = os.path.join(tempfile.mkdtemp(prefix="shell_ccx_"), "case.inp")
    info = SC.write_inp(m, path, asm, n_modes=12, f_cover=SC.cover_target_Hz(), statics=True)
    return m, asm, info, path


# =========================================================================== 1. полосы отстройки
def test_bands_kv3():
    f_op = SM.INP["f_op"]
    b = {x["name"]: x for x in SC.bands_for([f_op])}
    assert set(b) == {"50 Гц", "100 Гц", "1× ротор", "2× ротор"}
    assert abs(b["1× ротор"]["fc"] - f_op) < 1e-9 and abs(b["2× ротор"]["fc"] - 2 * f_op) < 1e-9
    for x in b.values():
        assert abs(x["lo"] - 0.85 * x["fc"]) < 1e-9 and abs(x["hi"] - 1.15 * x["fc"]) < 1e-9
    assert abs(SC.cover_target_Hz([f_op]) - 1.1 * 1.15 * 2 * f_op) < 1e-9
    # два ротора — полосы у каждого
    assert len(SC.bands_for([200.0, 300.0])) == 6     # FIXTURE: условные частоты роторов


def test_band_check_margin_and_status():
    f_op = 249.1667                                    # FIXTURE: f_op KV-3 (14 950 об/мин)
    freqs = [20.95, 100.26, 139.29, 250.0, 300.0]      # FIXTURE: условные частоты мод
    r = SC.band_check(freqs, [f_op], cover_Hz=700.0)
    rows = {x["f_Hz"]: x for x in r["rows"]}
    assert rows[100.26]["band"] == "100 Гц" and not rows[100.26]["ok"]
    assert abs(rows[100.26]["margin"] - (abs(100.26 / 100.0 - 1) - 0.15)) < 1e-4
    assert rows[250.0]["band"] == "1× ротор" and not rows[250.0]["ok"]
    assert rows[300.0]["ok"] and abs(rows[300.0]["margin"] - (300.0 / f_op - 1 - 0.15)) < 1e-4
    assert rows[139.29]["ok"] and rows[20.95]["ok"]
    assert r["status"] == "нарушение" and r["n_violations"] == 2 and not r["ok"]
    r2 = SC.band_check([20.95, 139.29, 300.0], [f_op], cover_Hz=400.0)   # FIXTURE
    assert r2["status"] == "неполное покрытие" and r2["uncovered"] == ["2× ротор"] and not r2["ok"]
    r3 = SC.band_check([20.95, 139.29, 300.0], [f_op], cover_Hz=650.0)   # FIXTURE
    assert r3["status"] == "ok" and r3["ok"]


def test_band_table_single_source():
    tab, src = SC.freq_bands_table()
    assert abs(float(tab["half_width"]) - 0.15) < 1e-12
    if hasattr(SM, "FREQ_BANDS"):
        assert src == "shell_model.FREQ_BANDS"
    names = [b["name"] for b in SC.bands_for([100.0], tab)]      # FIXTURE: условная частота ротора
    assert len(names) == 4


# =========================================================================== 2. схемы опор
def test_mount_schemes():
    assert SC.MOUNTS_DEFAULT == "rear_lat"
    lines = {s: [x for n in ("MA", "MB", "MR") for x in SC._bc_lines(n, SC.MOUNT_SCHEMES[s][n])] for s in SC.MOUNT_SCHEMES}
    assert lines["rear_lat"] == ["NMA,1,3", "NMB,2,3", "NMR,1,2"]
    assert lines["determinate"] == ["NMA,1,3", "NMB,2,3", "NMR,2,2"]
    assert lines["both_x"] == ["NMA,1,3", "NMB,1,3", "NMR,2,2"]
    _, _, _, path = _model("c000")
    txt = open(path).read()
    assert "*BOUNDARY\nNMA,1,3\nNMB,2,3\nNMR,1,2\n" in txt


# =========================================================================== 3. подпись моды без ccx
def test_signature_rigid_x_on_c000_mesh():
    m, asm, info, _ = _model("c000")
    mp = SC.mass_points(m, asm, info)
    sig = SC.mode_signature(m, mp, lambda ns: np.tile([1.0, 0.0, 0.0], (len(ns), 1)))
    assert sig["dir"]["x"] >= 0.99 and sig["ring"]["n1"] >= 0.99 and sig["rigid"] >= 0.99
    share = SM.INP["m_rotor"] / float(mp["m"].sum())
    assert abs(sig["energy"]["ротор"] - share) <= 0.01 * share
    assert sig["kind"] == "двигатель вбок (x)"


def test_signature_rotor_axial_and_ovalization():
    m, asm, info, _ = _model("c000")
    mp = SC.mass_points(m, asm, info)
    rot = set(asm["rotor_nodes"])

    def axial(ns):
        return np.array([[0.0, 0.0, 1.0] if int(n) in rot else [0.0, 0.0, 0.0] for n in ns])
    s1 = SC.mode_signature(m, mp, axial)
    assert s1["kind"] == "ротор осевая" and s1["energy"]["ротор"] > 0.99
    wall = set(m["used"].tolist())
    Xr, Yr = m["X"].ravel(), m["Y"].ravel()

    def oval(ns):
        out = np.zeros((len(ns), 3))
        for k, n in enumerate(ns):
            n = int(n)
            if n in wall:
                th = math.atan2(Yr[n - 1], Xr[n - 1]); ur = math.cos(2 * th)
                out[k] = (ur * math.cos(th), ur * math.sin(th), 0.0)
        return out
    s2 = SC.mode_signature(m, mp, oval)
    assert s2["kind"] == "оболочка n ≥ 2" and s2["ring"]["n2"] > 0.99


# =========================================================================== 4. массы
def test_point_masses_as_cheap_model():
    for tag in ("c000", "c028"):
        _, asm, _, _ = _model(tag)
        tot = sum(len(ns) * m for (_s, ns, m, _g) in asm["masses"])
        exp = SM.INP["m_rotor"] + SM.INP["m_hot"] + SM.M_INTERNAL + SC.M_MOUNTS
        assert abs(tot - exp) < 1e-6 * exp, (tag, tot, exp)
        assert abs(SM.INP["m_rotor"] + SM.INP["m_hot"] - 767.17) < 0.01      # FIXTURE: план 03.12.2026, п. 3.5
    _, asm0, _, _ = _model("c028", cartridge="legacy", mounts="determinate", extra_masses=False)
    assert abs(sum(len(ns) * m for (_s, ns, m, _g) in asm0["masses"]) - (SM.INP["m_rotor"] + SM.INP["m_hot"])) < 1e-6
    # внутренние детали — на кольцах зон 1–2 (у картриджа — на обечайке)
    m, asm, _, _ = _model("c028")
    ns = next(ns for (s, ns, _m, _g) in asm["masses"] if s == "M_INT")
    sl = m["sleeve"]; id0 = int(sl["nid"].min())
    zz = np.asarray(sl["Z"]).ravel()[np.array(ns) - id0]
    assert zz.min() >= SM.INP["zones"][1]["z0"] - 1e-9 and zz.max() <= SM.INP["zones"][2]["z1"] + 1e-9


# =========================================================================== 5. картридж
def _strut_len(m, asm, key):
    xe = {k: (x, y, z) for (k, x, y, z, T) in asm["extra"]}
    by = {}
    for (a, b, jj) in asm["beams"][key]:
        pa, pb = np.array(SC._xyz_of(m, xe, a)), np.array(SC._xyz_of(m, xe, b))
        by[jj] = by.get(jj, 0.0) + float(np.linalg.norm(pb - pa))
    return by


def test_cartridge_sleeve():
    m, asm, info, path = _model("c028")
    geo = m["geo"]; sl = m["sleeve"]
    assert m["cartridge"] == "sleeve" and sl is not None
    # стойки во входе: длина против быстрой модели (strut_frame L до r_req) ± 5 мм — у c028 0,159 / 0,344 м; в ccx конец стойки —
    # на внутренней поверхности обечайки (r_req − t/2), поэтому сравниваем с L, укороченной на t/2 по наклону стойки
    for key, fr, zk in (("STRUT_F", "front", 0), ("STRUT_R", "rear", 4)):
        Ls = _strut_len(m, asm, key)
        L, L0 = geo["frames"][fr]["L"], SM.INP["zones"][zk]["r_req"] - SM.R_HUB
        L_in = L * (L0 - 0.5 * SC.SLEEVE_T) / L0
        assert all(abs(v - L_in) <= 0.005 for v in Ls.values()), (key, Ls, L_in)
        assert all(abs(v - L) <= 0.0075 for v in Ls.values()), (key, Ls, L)
    assert abs(geo["frames"]["front"]["L"] - 0.159) < 0.001 and abs(geo["frames"]["rear"]["L"] - 0.344) < 0.001   # FIXTURE: план, п. 3.4
    # концы стоек и пальцев — на обечайке
    id0, id1 = int(sl["nid"].min()), int(sl["nid"].max())
    for key in ("STRUT_F", "STRUT_R", "FINGER"):
        tips = {b for (a, b, jj) in asm["beams"][key] if id0 <= b <= id1}
        assert len(tips) == len({jj for (_a, _b, jj) in asm["beams"][key]}), key
    # обечайка не вывернута; цилиндры — масса как в быстрой модели (m_cart_case) ± 3 %
    Es = sl["E"]
    P = np.stack([sl["X"].ravel()[Es - id0], sl["Y"].ravel()[Es - id0], np.asarray(sl["Z"]).ravel()[Es - id0]], -1)
    assert SC._hex_jacobian_min(P).min() > 0
    V = np.abs(SC._hex_volumes(P))
    cyl = np.array([sl["kind"][i] == "cyl" and sl["kind"][i + 1] == "cyl" and sl["zone"][i] == sl["zone"][i + 1]
                    for i in range(len(sl["z"]) - 1)])
    m_cyl = float(V.reshape(len(sl["z"]) - 1, -1)[cyl].sum() * SM.mat_props("ti64", 20.0)["rho"])
    dz = np.gradient(SM.ZG)
    m_fast = float(np.sum(2 * math.pi * SM.R_REQ * 0.008 * dz) * 4430.0)
    assert abs(m_cyl / m_fast - 1.0) <= 0.03, (m_cyl, m_fast)
    ms = SC.sleeve_mass_split(m)                               # то же в результате прогона (mass_check.sleeve) — второй способ
    assert abs(ms["cylinders_kg"] - m_cyl) < 0.01 and abs(ms["fast_m_cart_case_kg"] - m_fast) < 0.01 and ms["steps_kg"] > 0
    # посадка: в каждой плоскости Σk по x и по y = K_SPIGOT; по оси — одна плоскость (фланец выемки)
    kx = sum(k for (s, a, b, d, k) in asm["springs"] if s == "SP_X")
    kz = sum(k for (s, a, b, d, k) in asm["springs"] if s == "SP_Z")
    assert abs(kx - 3 * SM.K_SPIGOT) < 1e-6 * SM.K_SPIGOT and abs(kz - SM.K_SPIGOT) < 1e-6 * SM.K_SPIGOT
    txt = open(path).read()
    assert "*ELEMENT, TYPE=SPRING2, ELSET=SP_X" in txt and "*SOLID SECTION, ELSET=ESLEEVE, MATERIAL=SLEEVE" in txt


def test_shell_variant_unchanged_by_cartridge_branch():
    m, asm, _, _ = _model("c000")
    m0, asm0, _, _ = _model("c000", cartridge="legacy")
    assert m["sleeve"] is None and m0["sleeve"] is None and len(asm["patch_beams"]) == len(asm0["patch_beams"])
    assert not asm["springs"]


# =========================================================================== 6. роль случая
def test_case_roles():
    assert SC._role({"kind": "canonical"}) == "element_check"
    assert SC._role({"kind": "reference"}) == "system_reference"
    assert SC._role({"kind": "elite"}) == "elite"
    assert SC._role({"kind": "canonical", "role": "element_check"}) == "element_check"
    c48 = next(c for c in CASES if c["kind"] == "canonical")
    assert SC._role(c48) == "element_check"


# =========================================================================== 7. вход ccx и разбор вывода
def test_inp_cards():
    _, asm, info, path = _model("c028")
    txt = open(path).read()
    assert f"*FREQUENCY\n12,0.,{SC.cover_target_Hz():.4f}\n" in txt
    assert "*STEP, PERTURBATION" not in txt
    assert txt.count("*STEP\n*STATIC") == 3                       # шаг 1 + шаги k_x, k_y
    nA, nB = asm["rotor_nodes"]
    assert f"{nA},1,{0.5 * SC.STATIC_F:.6e}" in txt and f"{nB},2,{0.5 * SC.STATIC_F:.6e}" in txt
    assert "ELSET=B_ROTOR, MATERIAL=STIFF0," in txt and "ELSET=B_SPIDER_HOT, MATERIAL=STIFF," in txt
    assert "MATERIAL=PATCHS," in txt and "*EL FILE, FREQUENCY=0" in txt
    assert "*EL PRINT, ELSET=EMASS, TOTALS=ONLY\nEMAS" in txt


def test_parse_dat_prints(tmp_path):
    dat = tmp_path / "case.dat"
    dat.write_text("""
 displacements (vx,vy,vz) for set NROT and time  0.1000000E+01

        11  1.000000E-03  2.000000E-03  0.000000E+00
        12  1.000000E-03  2.000000E-03  0.000000E+00

 total mass for set EMASS and time  0.1000000E+01

        2.361633E+02

 total mass moment of inertia (xx,yy,zz,xy,xz,yz) for set EMASS and time  0.1000000E+01

        2.1E+01  2.0E+01  8.4E+01  3.2E-02 -5.7E-02 -3.5E+00

     E I G E N V A L U E   O U T P U T

 MODE NO    EIGENVALUE                       FREQUENCY
                                     REAL PART            IMAGINARY PART
                           (RAD/TIME)      (CYCLES/TIME     (RAD/TIME)

      1   0.1732924E+05   0.1316406E+03   0.2095125E+02   0.0000000E+00
      2   0.2570000E+06   0.5069517E+03   0.8068349E+02   0.0000000E+00

 displacements (vx,vy,vz) for set NROT and time  0.1000000E+01

        11  1.640000E-03  2.000000E-03  0.000000E+00
        12  1.640000E-03  2.000000E-03  0.000000E+00
""")  # FIXTURE: формат .dat ccx 2.21, числа условные
    blocks, emas = SC.parse_dat_prints(str(dat))
    assert [s for s, _ in blocks] == ["NROT", "NROT"] and abs(emas - 236.1633) < 1e-9    # FIXTURE
    assert abs(blocks[1][1][11][0] - blocks[0][1][11][0] - 6.4e-4) < 1e-12
    assert SC.parse_freq(str(dat)) == [20.95125, 80.68349]      # FIXTURE


# =========================================================================== с ccx (грубая сетка, 1 поток)
@functools.lru_cache(maxsize=None)
def _ccx(tag, **kw):
    p, v = _params(tag)
    out = tempfile.mkdtemp(prefix=f"shell_ccx_{tag}_")
    kw = dict(dict(n_modes=6, cover_retry=0, threads=1), **kw)
    th = kw.pop("threads")
    return SC.run(p, v, out, "coarse", None, tag="case", threads=th, **kw)


LEGACY = dict(mounts="determinate", cartridge="legacy", extra_masses=False)


@needs_ccx
def test_ccx_regression_c028_determinate():
    r = _ccx("c028", **LEGACY)
    assert r["rc"] == 0, r.get("rc")
    assert abs(r["freq_Hz"][0] / 20.95 - 1) <= 0.03                     # FIXTURE: план 03.12.2026, п. 1.1
    assert abs(r["k_x_N_m"] / 1.56e7 - 1) <= 0.15                       # FIXTURE: план, п. 1.1 (статика)
    assert abs(r["k_y_N_m"] / 4.57e8 - 1) <= 0.15                       # FIXTURE
    m1 = r["modes"][0]
    assert abs(m1["energy"]["стенка"] - 0.15) <= 0.03 and m1["dir"]["x"] >= 0.9   # FIXTURE: план, п. 3.1
    assert m1["kind"] == "двигатель вбок (x)"
    mc = r["mass_check"]
    assert abs(mc["emas_ccx_kg"] / mc["elements_own_kg"] - 1) <= 0.02
    assert r["bands"]["status"] == "нарушение"                          # 20,95 Гц вне полос, но выше — 100 Гц и f_op
    # балки по наборам: физический максимум — не в узлах жёстких связей
    assert set(r["beam_vm_max_MPa"]) == {"STRUT_F", "STRUT_R", "FINGER"} and all(v and v > 0 for v in r["beam_vm_max_MPa"].values())
    assert "ROTOR" in r["stiff_vm_max_MPa_nonphysical"]


@needs_ccx
def test_ccx_regression_c000_static():
    r = _ccx("c000", **LEGACY)
    assert r["rc"] == 0, r.get("rc")
    assert abs(r["freq_Hz"][0] / 70.7 - 1) <= 0.03                      # FIXTURE: план, п. 3.4 (оболочка не меняется)
    assert abs(r["k_x_N_m"] / 1.51e8 - 1) <= 0.15                       # FIXTURE: план, п. 1.1
    assert abs(r["k_y_N_m"] / 4.07e8 - 1) <= 0.15                       # FIXTURE


@needs_ccx
def test_ccx_regression_c021_not_hot():
    r = _ccx("c021", **LEGACY)
    assert r["rc"] == 0, r.get("rc")
    assert abs(r["freq_Hz"][0] / 100.26 - 1) <= 0.03                    # FIXTURE: план, п. 3.3
    assert r["modes"][0]["kind"] != "горячая часть на клетке"
    assert any(v["f_Hz"] == round(r["freq_Hz"][0], 3) and v["band"] == "100 Гц" for v in r["bands"]["violations"])


@needs_ccx
def test_ccx_masses_c028():
    r = _ccx("c028", mounts="determinate", cartridge="legacy", extra_masses=True)
    assert r["rc"] == 0, r.get("rc")
    assert abs(r["freq_Hz"][0] / 19.4 - 1) <= 0.03                      # FIXTURE: план, п. 3.5
    mc = r["mass_check"]
    exp = mc["elements_own_kg"] + 767.17 + 150.0 + 18.0                 # FIXTURE: план, п. 3.5
    assert abs((mc["emas_ccx_kg"] + mc["point_masses_kg"]) / exp - 1) <= 0.02


@needs_ccx
def test_ccx_c028_rear_lat_sleeve():
    r = _ccx("c028")
    assert r["rc"] == 0, r.get("rc")
    assert r["mounts"] == "rear_lat" and r["cartridge"] == "sleeve" and r["mount_hold"]["MR"] == "xy"
    assert r["freq_Hz"][0] > 1.0                                        # нет мод жёсткого тела: посадка держит обечайку
    assert r["k_x_N_m"] > 1.56e7                                        # FIXTURE: шпонка сзади держит x — жёстче determinate
    mc = r["mass_check"]
    assert abs(mc["emas_ccx_kg"] / mc["elements_own_kg"] - 1) <= 0.02
    assert abs(mc["point_masses_kg"] - (767.17 + 150.0 + 18.0)) <= 0.02 * 935.17   # FIXTURE
    assert r["bands"]["cover_Hz"] == r["modes_cover_Hz"] and not r["modes_cover_complete"]


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-v"]))
