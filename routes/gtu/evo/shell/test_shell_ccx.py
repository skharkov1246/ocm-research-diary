#!/usr/bin/env python3
"""Проверки генератора CalculiX семейства «корпус-оболочка и рама» (shell_ccx.py) — pytest.

Быстрые (без ccx, < 1 с каждая):
 1. Полосы отстройки (решение владельца 03.12.2026): центры 1× и 2× частоты ротора, 50 и 100 Гц, ±15 %; верх покрытия
    мод 1,1·1,15·2·f_op; band_check — запас, нарушение, неполное покрытие.
 2. Схемы опор: строки *BOUNDARY (rear_lat — по умолчанию, determinate, both_x); постановка шага 1 — по умолчанию шпонка по
    горячему (решение владельца 04.12.2026): шапка и шаг 1 входа — как у determinate, шаги жёсткости — как у запертого роста,
    шаг частот — плюс строка NMR,1,1; запертый рост — hot_fit=False. Путь заданий AWS без ccx: командная строка --batch →
    run_batch → _one → run (без флага hot_fit None, --locked-growth — False, --hot-fit — True, ключ случая главнее флага).
 3. Подпись моды на сетке c000 без ccx: жёсткий сдвиг по x — доля x ≥ 0,99, гармоника n = 1 ≥ 0,99, доля ротора =
    m_r / M ± 1 %; только ротор по оси — «ротор осевая»; овализация стенки — «оболочка n ≥ 2»; обечайка c028 по оси —
    «картридж вдоль оси (n = 0)».
 4. Массы: *MASS = 767,17 + 150 + 18 кг (с внутренними деталями и бобышками) и 767,17 кг без них.
 5. Картридж: стойки до обечайки (длина во входе против быстрой модели ± 5 мм), обечайка не вывернута, цилиндры обечайки —
    масса в пределах 3 % от быстрой модели, пружины посадки (Σk = K_SPIGOT поперёк в каждой плоскости).
 6. Роль случая: canonical → element_check.
 7. Вход ccx: опоры, шаг частот до f_cover, шаги k_x и k_y, материалы жёстких связей; разбор .dat (фикстура).

С ccx (отдельная группа test_ccx_*: пропуск без ccx; грубая сетка, 1 поток, ≤ 70 с на случай): регрессия прежней схемы
(determinate, без обечайки и масс 03.12.2026) против чисел плана 03.12.2026 — c028 20,95 Гц, k_x 1,56·10⁷, k_y 4,57·10⁸;
c000 k_x 1,51·10⁸, k_y 4,07·10⁸; c021 100,26 Гц; схемы опор: c028 both_x 29,06 и rear_lat 74,33 Гц, c021 rear_lat
139,29 Гц; c028 с массами 19,4 Гц; c028 по схеме rear_lat с обечайкой;
c042 с преднагружением (PERTURBATION) — f1 + 5 ± 2 %; рабочая постановка прочности (решение владельца 04.12.2026, шпонка
по горячему) c000 с полными нагрузками шага 1 против запертого роста и determinate — частоты и жёсткости как у запертого,
шаг 1 как у determinate, реакция MA по x — ноль, смещение задней опоры — половина роста между цапфами, рост между цапфами
при одном нагреве в шаге 1 — 2·α·ΔT·r_o·cos δ ± 15 %, вклад давления — разностью «полные нагрузки минус нагрев».
Быстрая проверка того же без ccx — вход ccx побайтно (test_hot_fit_step1_is_determinate: c000, c028 обоих конструкций).
Числа плана — фикстуры (пометка FIXTURE): получены прежним генератором на грубой сетке.
"""
import atexit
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
_TMP = tempfile.mkdtemp(prefix="shell_ccx_test_")       # входы и прогоны ccx — во временной папке, удаляется по выходу
atexit.register(shutil.rmtree, _TMP, True)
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
    path = os.path.join(tempfile.mkdtemp(prefix=f"inp_{tag}_", dir=_TMP), "case.inp")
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
    # запас в логарифмах (ревью 04.12.2026): max(ln(lo/f), ln(f/hi)), края fc·0,85 и fc·1,15
    assert abs(rows[100.26]["margin"] - max(math.log(85.0 / 100.26), math.log(100.26 / 115.0))) < 1e-4   # запас округлён до 1e-4
    assert rows[250.0]["band"] == "1× ротор" and not rows[250.0]["ok"]
    assert rows[300.0]["ok"] and abs(rows[300.0]["margin"] - math.log(300.0 / (1.15 * f_op))) < 1e-4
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
    # решение владельца 04.12.2026: по умолчанию шпонка подогнана по горячему — в шаге 1 MR держит только y, x у MR
    # закрепляется в шаге частот (и в шагах жёсткости — вся схема заново)
    _, _, _, path = _model("c000")
    txt = open(path).read()
    assert SC.HOT_FIT_DEFAULT is True
    assert "*BOUNDARY\nNMA,1,3\nNMB,2,3\nNMR,2,2\n" in txt and "*FREQUENCY" in txt.split("*BOUNDARY\nNMR,1,1\n")[0]
    assert txt.count("*BOUNDARY, OP=NEW\nNMA,1,3\nNMB,2,3\nNMR,1,2\n") == 3     # шаги k_x, k_y, k_z — вся схема rear_lat
    # запертый рост (колонка чувствительности): шаг 1 держит всю схему, в шаге частот добавлять нечего
    m, asm, _, _ = _model("c000")
    lock = os.path.join(os.path.dirname(path), "lock.inp")
    info = SC.write_inp(m, lock, asm, n_modes=12, f_cover=SC.cover_target_Hz(), statics=True, hot_fit=False)
    tl = open(lock).read()
    assert "*BOUNDARY\nNMA,1,3\nNMB,2,3\nNMR,1,2\n" in tl and "NMR,1,1" not in tl
    assert info["hot_fit"] is False and info["step1_hold"]["MR"] == "xy"


def _steps(txt):
    """(шапка до первого шага, шаг 1, шаг частот, шаги жёсткости)"""
    parts = txt.split("*STEP")
    return parts[0], parts[1], parts[2], parts[3:]


@pytest.mark.parametrize("tag,cart", [("c000", "sleeve"), ("c028", "sleeve"), ("c028", "legacy")])
def test_hot_fit_step1_is_determinate(tag, cart):
    """решение владельца 04.12.2026 (рабочая постановка — шпонка по горячему): вход ccx rear_lat с подгонкой совпадает
    побайтно с determinate в шапке и шаге 1 (те же связи, нагрузки, температура: рабочую прочность дают и случаи determinate
    пакета v2), с запертым ростом — в шагах жёсткости (основа cold: вся схема заново); шаг частот отличается только строкой
    *BOUNDARY NMR,1,1 — та же система, что у запертого"""
    m, _, _, _ = _model(tag, cartridge=cart)
    d = tempfile.mkdtemp(prefix=f"hf_{tag}_", dir=_TMP)
    txt = {}
    for key, mounts, hf in (("fit", "rear_lat", None), ("lock", "rear_lat", False), ("det", "determinate", None)):
        asm = SC.assemble(m, mounts=mounts)
        fn = os.path.join(d, f"{key}.inp")
        SC.write_inp(m, fn, asm, n_modes=12, f_cover=None, statics=True, hot_fit=hf)
        txt[key] = _steps(open(fn).read())
    fit, lock, det = txt["fit"], txt["lock"], txt["det"]
    assert fit[0] == det[0] and fit[1] == det[1]                    # шапка и шаг 1 — как determinate
    assert fit[0] != lock[0] and fit[3] == lock[3]                   # шаги жёсткости — как у запертого
    assert fit[2].replace("*BOUNDARY\nNMR,1,1\n", "") == lock[2]   # шаг частот: + закрепление шпонки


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


def test_signature_cartridge_axial():
    """обечайка картриджа с внутренними деталями сдвинута по оси (наружная стенка и ротор стоят) — «картридж», не «корпус»"""
    m, asm, info, _ = _model("c028")
    mp = SC.mass_points(m, asm, info)
    sl = m["sleeve"]; id0, id1 = int(sl["nid"].min()), int(sl["nid"].max())
    sig = SC.mode_signature(m, mp, lambda ns: np.array([[0.0, 0.0, 1.0] if id0 <= int(n) <= id1 else [0.0, 0.0, 0.0]
                                                         for n in ns]))
    # остаток — половины масс стоек и пальцев в их концах на обечайке (≈ 2 %)
    assert sig["energy"]["обечайка"] + sig["energy"]["внутренние детали"] > 0.95 and sig["ring"]["on"] == "обечайка"
    assert sig["rigid"] < SC.MODE_RULES["rigid"] and sig["kind"] == "картридж вдоль оси (n = 0)"


# =========================================================================== 4. массы
def test_point_masses_as_cheap_model():
    for tag in ("c000", "c028"):
        _, asm, _, _ = _model(tag)
        tot = sum(len(ns) * m for (_s, ns, m, _g) in asm["masses"])
        exp = SM.INP["m_rotor"] + SM.INP["m_hot"] + SM.M_INTERNAL + SC.M_MOUNTS
        assert abs(tot - exp) < 1e-6 * exp, (tag, tot, exp)
        assert SM.M_INTERNAL == 150.0 and SC.M_MOUNTS == 18.0                 # FIXTURE: оценки модели (кг), см. shell_model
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
    assert txt.count("*STEP\n*STATIC") == 4                       # шаг 1 + шаги k_x, k_y, k_z (static_z, ревью 04.12.2026)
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


# =========================================================================== ревью 04.12.2026: подписи мод, пары, пакет
def test_mode_kind_six_rigid_directions():
    """тангаж и рыскание — свои подписи (прежде тангаж складывался с вертикалью, рыскание — с боковым смещением)"""
    base = dict(energy={g: 0.0 for g in SC.GROUPS}, rigid=0.95, dir=dict(x=0.0, y=0.5, z=0.0), rotor_dir=dict(x=0.0, y=1.0, z=0.0))
    base["energy"]["ротор"] = 0.6
    for key, lab in SM.RIGID6.items():
        rd = {v: (0.9 if k == key else 0.02) for k, v in SM.RIGID6.items()}   # FIXTURE: условные доли
        assert SC.mode_kind(dict(base, rigid_dir=rd)) == SM.rigid6_kind(key) == "двигатель " + lab


def test_mode_pairs_by_family():
    """пары ccx ↔ модель: по семейству класса и ближайшей ln f; мода модели — не более одного раза; корпус — без пары"""
    ccx = [dict(f_Hz=66.4, kind="двигатель вбок (x)"), dict(f_Hz=74.7, kind="двигатель вдоль оси (z)"),   # FIXTURE: условные
           dict(f_Hz=105.9, kind="двигатель тангаж (вокруг x)"), dict(f_Hz=235.5, kind="корпус изгиб (n = 1)"),
           dict(f_Hz=250.0, kind="двигатель тангаж (вокруг x)")]
    cheap = [dict(f=68.9, kind="двигатель вбок (x)"), dict(f=79.4, kind="ротор осевая на рамах"),        # FIXTURE: условные
             dict(f=106.1, kind="двигатель тангаж (вокруг x)"), dict(f=139.0, kind="двигатель вертикально (y)")]
    pr = SC.mode_pairs(ccx, cheap)
    assert [p["cheap_f_Hz"] for p in pr] == [68.9, 79.4, 106.1, None, None]
    assert pr[1]["cls"] == "z" and abs(pr[1]["ratio"] - 79.4 / 74.7) < 1e-12
    assert pr[3]["cls"] == "case" and pr[4]["ratio"] is None             # вторая мода тангажа — модель уже занята
    far = SC.mode_pairs([dict(f_Hz=95.5, kind="ротор осевая")], [dict(f=251.0, kind="ротор осевая на рамах")])   # FIXTURE
    assert far[0]["cheap_f_Hz"] is None                                  # дальше, чем вдвое, — не пара


def test_run_batch_reads_cases_with_tag(tmp_path, monkeypatch):
    """ревью 04.12.2026: run_batch передавал ключ tag дважды (TypeError на каждом случае). Своё у случая главнее умолчаний,
    метка — из файла или по номеру, часть k — случаи k mod n_parts"""
    cases = [dict(kind="elite", uid=f"u{k}", variant="оболочка", genome=[0.5] * SM.DIM, tag=f"c{k:03d}") for k in range(5)]
    cases[3].pop("tag")
    cases[1]["mounts"] = "determinate"
    path = tmp_path / "cases.json"
    path.write_text(json.dumps(dict(cases=cases)), encoding="utf-8")
    seen = []
    monkeypatch.setattr(SC, "_one", lambda job: seen.append(job) or dict(uid=job["uid"], tag=job["tag"]))

    class _Pool:
        def __init__(self, *a, **k):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def map(self, f, xs, chunksize=1):
            return [f(x) for x in xs]

    import multiprocessing as mp
    monkeypatch.setattr(mp, "get_context", lambda *a, **k: type("C", (), {"Pool": _Pool})())
    res = SC.run_batch(str(path), 1, 2, 1, "coarse", 1, str(tmp_path), mounts="rear_lat", n_modes=3, hot_fit=False)
    assert [r["tag"] for r in res] == ["c001", "c003"]
    assert seen[0]["mounts"] == "determinate" and seen[1]["mounts"] == "rear_lat"   # своё у случая главнее
    assert all(j["mesh"] == "coarse" and j["threads"] == 1 and j["n_modes"] == 3 for j in seen)
    # решение владельца 04.12.2026: --locked-growth (hot_fit=False) доходит до каждого случая — False не «не задано»
    assert [j.get("hot_fit") for j in seen] == [False, False]
    assert (tmp_path / "ccx_part_001.json").exists()
    # без флага ключа нет (у случая — HOT_FIT_DEFAULT в run); ключ hot_fit: false у случая главнее --hot-fit
    cases[1]["hot_fit"] = False
    path.write_text(json.dumps(dict(cases=cases)), encoding="utf-8")
    for flag, want in ((None, [False, "нет"]), (True, [False, True])):
        seen.clear()
        SC.run_batch(str(path), 1, 2, 1, "coarse", 1, str(tmp_path), mounts="rear_lat", hot_fit=flag)
        assert [j.get("hot_fit", "нет") for j in seen] == want, (flag, seen)


def _fake_run(calls):
    def run(p, variant, out, mesh="coarse", canonical=None, tag="case", threads=2, **kw):
        calls.append(dict(kw, variant=variant, canonical=canonical is not None))
        if canonical is not None:
            return dict(rc=0, freq_Hz=[500.0])                              # FIXTURE: условная частота элемента
        return dict(rc=0, freq_Hz=[70.0, 80.0], perturbation=bool(kw.get("perturbation")), pad_bc=kw.get("pad_bc") or "clamp",
                    zones={}, k_x_N_m=1.0e8, k_y_N_m=2.0e8, k_z_N_m=1.5e8, static=dict(u_hot_over_rotor_z=0.4),  # FIXTURE
                    modes=[dict(f_Hz=70.0, kind="двигатель вбок (x)"), dict(f_Hz=80.0, kind="двигатель вдоль оси (z)")])
    return run


def test_one_with_fake_run(tmp_path, monkeypatch):
    """_one: run, затем быстрая модель с той же схемой, условием на цапфах и основой E (ревью 04.12.2026: прежде модель
    считалась до run и без них); проверка элемента — без быстрой модели"""
    calls = []
    monkeypatch.setattr(SC, "run", _fake_run(calls))
    cases = {c["tag"]: c for c in json.load(open(os.path.join(HERE, "verify_elites.json"), encoding="utf-8"))["cases"]}
    for tag, extra in (("c000", dict(pad_bc="pin")), ("c021", dict(perturbation=True, hot_fit=False)), ("c048", {})):
        job = dict(cases[tag], out=str(tmp_path), mesh="coarse", threads=1, tag=tag, **extra)
        r = SC._one(job)
        assert "error" not in r, r.get("error")
        if cases[tag]["kind"] == "canonical":
            assert r["uid"] == "canonical" and "compare" not in r
            continue
        cmp_ = r["compare"]
        assert cmp_["ccx_k_z_N_m"] == 1.5e8 and cmp_["ccx_u_hot_over_rotor_z"] == 0.4
        assert cmp_["cheap_freq_E"] == ("hot" if extra.get("perturbation") else "cold")
        assert cmp_["cheap_pad_bc"] == extra.get("pad_bc", "clamp")
        assert [p["cls"] for p in cmp_["mode_pairs"]] == ["x", "z"]
        if tag == "c000":                                              # у c000 rear_lat модель — 75 и 107 Гц: пары есть
            assert all(p["cheap_f_Hz"] for p in cmp_["mode_pairs"]), cmp_["mode_pairs"]
    assert calls[0]["pad_bc"] == "pin" and calls[1]["perturbation"] is True and calls[2]["canonical"]
    # решение владельца 04.12.2026: у случая без ключа run получает None (→ HOT_FIT_DEFAULT, подгонка по горячему), у случая
    # с hot_fit: false — False (запертый рост); подмена умолчания в _one (job.get("hot_fit", False)) молча заперла бы пакет
    assert calls[0]["hot_fit"] is None and calls[1]["hot_fit"] is False


def _serial_pool(monkeypatch):
    """пул процессов run_batch — по одному в этом процессе (подменённый run виден, вызовы собираются в список)"""
    class _Pool:
        def __init__(self, *a, **k):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def map(self, f, xs, chunksize=1):
            return [f(x) for x in xs]

    import multiprocessing as mp
    monkeypatch.setattr(mp, "get_context", lambda *a, **k: type("C", (), {"Pool": _Pool})())


def test_cli_batch_hot_fit_flags(tmp_path, monkeypatch):
    """путь заданий AWS целиком без ccx (решение владельца 04.12.2026): командная строка shell_ccx --batch → run_batch → _one →
    run. Без флага run получает hot_fit None (→ подгонка по горячему), --locked-growth — False, --hot-fit — True; ключ
    hot_fit: false у случая главнее флага; --hot-fit и --locked-growth вместе — отказ разбора"""
    calls = []
    monkeypatch.setattr(SC, "run", _fake_run(calls))
    _serial_pool(monkeypatch)
    c0 = dict(CASES[0])
    cases = [dict(c0, tag="c000"), dict(c0, tag="c000_lock", hot_fit=False)]
    path = tmp_path / "cases.json"
    path.write_text(json.dumps(dict(cases=cases)), encoding="utf-8")
    base = ["--batch", str(path), "--part", "0", "--n-parts", "1", "--workers", "1", "--mesh", "coarse", "--threads", "1",
            "--out", str(tmp_path / "out")]
    for flags, want in (([], [None, False]), (["--locked-growth"], [False, False]), (["--hot-fit"], [True, False])):
        calls.clear()
        SC.main(base + flags)
        assert [c["hot_fit"] for c in calls] == want, (flags, calls)
        for tag in ("c000", "c000_lock"):
            assert "error" not in json.load(open(tmp_path / "out" / tag / "ccx_result.json", encoding="utf-8"))
    with pytest.raises(SystemExit):
        SC.main(base + ["--hot-fit", "--locked-growth"])


# =========================================================================== с ccx (грубая сетка, 1 поток)
@functools.lru_cache(maxsize=None)
def _ccx(tag, **kw):
    p, v = _params(tag)
    out = tempfile.mkdtemp(prefix=f"ccx_{tag}_", dir=_TMP)
    kw = dict(dict(n_modes=6, cover_retry=0, threads=1, keep_frd=False), **kw)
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
    # нет ложного теплового рассогласования у пятен и паука ступицы: при α = 0 у них было STRUT_R 1597, FINGER 1979 МПа;
    # прежний генератор (все связи α 13e-6) — 538 и 844 МПа; допускаем +25 %
    assert r["beam_vm_max_MPa"]["STRUT_R"] <= 1.25 * 538.0                # FIXTURE: прежний генератор, грубая сетка
    assert r["beam_vm_max_MPa"]["FINGER"] <= 1.25 * 844.0                 # FIXTURE


@needs_ccx
def test_ccx_regression_c000_freq():
    r = _ccx("c000", **dict(LEGACY, n_modes=1, statics=False))
    assert r["rc"] == 0, r.get("rc")
    assert abs(r["freq_Hz"][0] / 70.7 - 1) <= 0.03                      # FIXTURE: план, п. 3.4 (оболочка не меняется)


@needs_ccx
def test_ccx_regression_c000_static_cold():
    """статика в холодной основе (по умолчанию с 04.12.2026: E при 20 °C, как частоты без PERTURBATION) и осевая k_z"""
    r = _ccx("c000", **dict(LEGACY, n_modes=1))
    assert r["rc"] == 0, r.get("rc")
    assert r["E_basis"]["static"].startswith("E(20 °C)")
    assert abs(r["k_x_N_m"] / 1.768e8 - 1) <= 0.05                      # FIXTURE: прогон 04.12.2026 (calib, D1), грубая сетка
    assert abs(r["k_y_N_m"] / 4.643e8 - 1) <= 0.05                      # FIXTURE: то же
    assert abs(r["k_z_N_m"] / 1.798e8 - 1) <= 0.05                      # FIXTURE: то же
    assert abs(r["static"]["u_hot_over_rotor_z"] / 0.441 - 1) <= 0.05   # FIXTURE: то же


@needs_ccx
def test_ccx_regression_c000_static_hot():
    """прежняя основа статики (E при температурах шага 1, шаг 1 вычтен) — прежние числа плана"""
    r = _ccx("c000", **dict(LEGACY, n_modes=1, static_E="hot", static_z=False))
    assert r["rc"] == 0, r.get("rc")
    assert abs(r["k_x_N_m"] / 1.51e8 - 1) <= 0.05                       # FIXTURE: план, п. 1.1 (1,507·10⁸)
    assert abs(r["k_y_N_m"] / 4.07e8 - 1) <= 0.05                       # FIXTURE: план (4,073·10⁸)


@needs_ccx
def test_ccx_thermal_lock_reaction():
    """ревью 04.12.2026: схема rear_lat держит x на MA и MR — тепловой рост в шаге 1 заперт, реакции по x ~3,5·10⁵ Н;
    с подгонкой по горячему (hot_fit) связь шпонки в шаге 1 свободна — реакции нет. Только нагрев, без частот и статики"""
    kw = dict(mounts="rear_lat", n_modes=1, statics=False, step1_loads="thermal", extra_masses=False, f_cover=0)
    lock = _ccx("c000", hot_fit=False, **kw)
    fit = _ccx("c000", **kw)                                            # по умолчанию — подгонка по горячему (04.12.2026)
    for r in (lock, fit):
        assert r["rc"] == 0, r.get("rc")
    assert lock["thermal_lock_step1"] == {"MR": "x"} and lock["growth"] == "locked" and "чувствительн" in lock["strength_step1_note"]
    assert fit["hot_fit"] and not fit["thermal_lock_step1"] and fit["growth"] == "hot_fit"
    rx_lock = lock["support_reaction_step1"]["pads_N"]["MA"][0]
    rx_fit = fit["support_reaction_step1"]["pads_N"]["MA"][0]
    assert abs(rx_lock) > 1e5, rx_lock                                  # FIXTURE: порог (прогон 04.12.2026: −3,6·10⁵ Н)
    assert abs(rx_fit) < 1e3, rx_fit                                    # FIXTURE: порог (прогон 04.12.2026: 5·10⁻⁷ Н)


@needs_ccx
def test_ccx_hot_fit_full_loads_c000():
    """решение владельца 04.12.2026 — рабочая постановка прочности: шпонка подогнана по горячему. Полные нагрузки шага 1
    (давление и нагрев). Частоты и жёсткости — как у запертого роста (те же связи в шагах 2–4); шаг 1 — как у determinate
    (те же числа); реакция по x у MA — ноль (x держит одна MA), у запертого — ~3·10⁵ Н парой с MR; смещение оси у задней
    опоры (подгонка шпонки) — половина роста между цапфами; рост между цапфами при одном нагреве в шаге 1 — как свободный
    рост 2·α·ΔT·r_o·cos δ в пределах 15 % (второй способ; оценка не видит местной конструкции у цапф), вклад давления —
    разность «полные нагрузки минус нагрев» (фикстура прогона 04.12.2026)"""
    kw = dict(mounts="rear_lat", n_modes=3, static_z=False, f_cover=0)
    fit, lock = _ccx("c000", **kw), _ccx("c000", hot_fit=False, **kw)
    det = _ccx("c000", **dict(kw, mounts="determinate"))
    for r in (fit, lock, det):
        assert r["rc"] == 0, r.get("error")
    assert (fit["growth"], lock["growth"], det["growth"]) == ("hot_fit", "locked", "free")
    assert max(abs(a / b - 1) for a, b in zip(fit["freq_Hz"], lock["freq_Hz"])) < 1e-9
    assert abs(fit["k_x_N_m"] / lock["k_x_N_m"] - 1) < 1e-9 and abs(fit["k_y_N_m"] / lock["k_y_N_m"] - 1) < 1e-9
    for zn, v in fit["zones"].items():
        assert abs(v["vm_p99_MPa"] - det["zones"][zn]["vm_p99_MPa"]) < 1e-9, zn
    assert fit["beam_vm_max_MPa"] == det["beam_vm_max_MPa"]
    rf_fit, rf_lock = fit["support_reaction_step1"]["pads_N"], lock["support_reaction_step1"]["pads_N"]
    assert abs(rf_fit["MA"][0]) < 1e3 and rf_fit["MR"][0] is None                 # FIXTURE: порог (прогон 04.12.2026: 0 Н)
    assert rf_lock["MA"][0] < -1e5 and rf_lock["MR"][0] > 1e5                     # FIXTURE: порог (−3,28·10⁵ / +3,20·10⁵ Н)
    assert abs(rf_lock["MA"][0] + rf_lock["MR"][0]) < 0.1 * abs(rf_lock["MA"][0])  # пара по x
    pu = fit["pad_u_step1"]
    assert pu["MA"]["mean_mm"] == [0.0, 0.0, 0.0] and pu["MR"]["free"] == ["x", "z"]
    assert abs(pu["rear_over_mb_x"] - 0.5) <= 0.02                                # прогон 04.12.2026: 0,495
    # второй способ для роста между цапфами — свободный рост стенки 2·α·ΔT·r_o·cos δ; с ним сравнивается прогон с одним
    # нагревом в шаге 1 (давления оценка не видит). С полными нагрузками у c000 совпадение случайно: нагрев +8 % и давление
    # −7 % гасят друг друга (у c028 то же сравнение — 1,36; hot_fit_check.json), поэтому вклад давления — отдельно, разностью
    th = _ccx("c000", mounts="rear_lat", n_modes=1, statics=False, step1_loads="thermal", f_cover=0)
    assert th["rc"] == 0 and th["growth"] == "hot_fit", th.get("error")
    m, _, _, _ = _model("c000")
    p = m["p"]
    zs = m["geo"]["minfo"]["z_side"]
    T = float(SM.T_wall(zs))
    dr = SM.mat_props(m["geo"]["mat"], T)["alpha"] * (T - 20.0) * float(np.interp(zs, m["z"], m["r_o"]))
    ux_mb = -2.0 * dr * math.cos(math.radians(p["mount_drop"])) * 1e3
    ux_th = th["pad_u_step1"]["MB"]["mean_mm"][0]
    assert abs(ux_th / ux_mb - 1) <= 0.15, (ux_th, ux_mb)         # прогон 04.12.2026: −4,24 против −3,92 мм (ccx выше на 8,3 %)
    assert abs(th["pad_u_step1"]["rear_over_mb_x"] - 0.5) <= 0.02  # и при одном нагреве ось у MR уходит на половину роста
    dp = abs(pu["MB"]["mean_mm"][0]) - abs(ux_th)                  # вклад давления в рост между цапфами, мм
    assert -0.45 <= dp <= -0.15, dp                                # FIXTURE: прогон 04.12.2026 (hot_fit_check.json) −0,31 мм
    assert lock["pad_u_step1"]["MR"]["mean_mm"][0] == 0.0 and "rear_key_x_mm" not in lock["pad_u_step1"]
    zl, zf = lock["zones"], fit["zones"]
    assert zl["корпус камеры сгорания"]["vm_p99_MPa"] > 1.1 * zf["корпус камеры сгорания"]["vm_p99_MPa"]   # прогон: 325 / 273


@needs_ccx
def test_ccx_regression_c021_not_hot():
    r = _ccx("c021", **dict(LEGACY, n_modes=2, statics=False))
    assert r["rc"] == 0, r.get("rc")
    assert abs(r["freq_Hz"][0] / 100.26 - 1) <= 0.03                    # FIXTURE: план, п. 3.3
    assert r["modes"][0]["kind"] != "горячая часть на клетке"
    assert any(v["f_Hz"] == round(r["freq_Hz"][0], 3) and v["band"] == "100 Гц" for v in r["bands"]["violations"])


@needs_ccx
def test_ccx_mount_schemes_c028_c021():
    """п. 3 плана: схемы опор на прежней конструкции (без обечайки и масс) — c028 both_x 29,06 и rear_lat 74,33 Гц,
    c021 rear_lat 139,29 Гц ± 3 % (опыты с опорами, план 03.12.2026, п. 1.1)"""
    kw = dict(cartridge="legacy", extra_masses=False, n_modes=2, statics=False)
    for tag, mounts, f_plan in (("c028", "both_x", 29.06), ("c028", "rear_lat", 74.33),   # FIXTURE: план, п. 3.3
                                ("c021", "rear_lat", 139.29)):                            # FIXTURE
        r = _ccx(tag, mounts=mounts, **kw)
        assert r["rc"] == 0 and r["mounts"] == mounts, (tag, mounts, r.get("rc"))
        assert abs(r["freq_Hz"][0] / f_plan - 1) <= 0.03, (tag, mounts, r["freq_Hz"][:2], f_plan)


@needs_ccx
def test_ccx_masses_c028():
    r = _ccx("c028", mounts="determinate", cartridge="legacy", extra_masses=True, n_modes=2, statics=False)
    assert r["rc"] == 0, r.get("rc")
    assert abs(r["freq_Hz"][0] / 19.4 - 1) <= 0.03                      # FIXTURE: план, п. 3.5
    mc = r["mass_check"]
    exp = mc["elements_own_kg"] + 767.17 + 150.0 + 18.0                 # FIXTURE: план, п. 3.5
    assert abs((mc["emas_ccx_kg"] + mc["point_masses_kg"]) / exp - 1) <= 0.02


@needs_ccx
def test_ccx_c028_rear_lat_sleeve():
    r = _ccx("c028", static_z=False)                                    # без шага k_z: случай ≤ 70 с
    assert r["rc"] == 0, r.get("rc")
    assert r["mounts"] == "rear_lat" and r["cartridge"] == "sleeve" and r["mount_hold"]["MR"] == "xy"
    assert r["freq_Hz"][0] > 1.0                                        # нет мод жёсткого тела: посадка держит обечайку
    assert r["k_x_N_m"] > 1.56e7                                        # FIXTURE: шпонка сзади держит x — жёстче determinate
    # регрессия нового умолчания (этот генератор, 04.12.2026, грубая сетка, полный шаг частот до 630 Гц — 101 мода)
    assert abs(r["freq_Hz"][0] / 62.38 - 1) <= 0.03                     # FIXTURE: этот генератор, 04.12.2026
    assert r["modes"][0]["kind"] == "двигатель вбок (x)"
    # статика — холодная основа (по умолчанию с 04.12.2026); calib_static_ccx.json c028 rear_lat
    assert abs(r["k_x_N_m"] / 2.070e8 - 1) <= 0.05 and abs(r["k_y_N_m"] / 4.647e8 - 1) <= 0.05   # FIXTURE: прогон 04.12.2026
    mc = r["mass_check"]
    assert abs(mc["emas_ccx_kg"] / mc["elements_own_kg"] - 1) <= 0.02
    assert abs(mc["point_masses_kg"] - (767.17 + 150.0 + 18.0)) <= 0.02 * 935.17   # FIXTURE
    assert r["bands"]["cover_Hz"] == r["modes_cover_Hz"] and not r["modes_cover_complete"]


@needs_ccx
def test_ccx_perturbation_c042():
    """п. 7 плана: частоты с преднагружением шага 1 (давление, температура) — f1 выше на 5 ± 2 %"""
    kw = dict(LEGACY, n_modes=3, statics=False)
    r0, r1 = _ccx("c042", **kw), _ccx("c042", perturbation=True, **kw)
    assert r0["rc"] == 0 and r1["rc"] == 0 and r1["perturbation"] and not r0["perturbation"]
    assert abs(r1["freq_Hz"][0] / r0["freq_Hz"][0] - 1.05) <= 0.02           # FIXTURE: план 03.12.2026, п. 7


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-v"]))
