#!/usr/bin/env python3
"""Проверки частот системы shell_model (план исправлений 03.12.2026, п. 8–12; pytest).

Быстрые (без ccx, < 1 с каждая):
 8а. Жёсткий предел: корпус, ротор, горячая часть жёсткие — f = √(k_pad/M)/2π; пятно, держащее только вертикаль, при
     жёстком пакете даёт k_y = k_n.
 8б. Пятно сплошной стенки: k_pad(2t)/k_pad(t) = 2^{5/2}.
 8в. C_PAD, подобранный по статике c000 (схема determinate), предсказывает k_x c021 и c028 в пределах ±30 %.
 9.  Балка Тимошенко: при GA → ∞ (и GA = None) — прежняя beam_modes до 1e-6; консоль-труба R 0,5 м, t 8 мм —
     δ_ccx/δ_Тимошенко = 0,993 ± 0,01 при L 0,5 / 1,08 / 4 м (числа ccx — FIXTURE из tube_static.json).
 10. Сдвиг пальцев клетки: при b/L → 0 — прежняя k_θ; c000, жёсткая стенка — горячая часть 282 Гц ± 5 % (ccx 281).
 11. Осевая ротора: c000, жёсткая стенка (ноги стоек жёсткие) — 159–164 Гц ± 5 %.
 Сверх плана: список мод modes_all, флаг legacy (прежние objs и cons), схемы опор, список Доннелла, скорость ≤ ×1,5;
 решатель всех мод ниже f_max (инерция LDLᵀ и невязка, ложных 0 Гц нет); полосы ±15 %, FREQ_UNC, бобышка и кольцо.

Числа ccx в тестах — фикстуры (FIXTURE): статика и частоты грубой сетки из плана 03.12.2026 (скептик B1, B2) и собственных
прогонов статики ccx с выбранной схемой опор (c021, грубая сетка, 1 поток).
"""
import copy
import json
import math
import os
import sys
import time

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import shell_model as SM  # noqa: E402

_CASES = {c["tag"]: c for c in json.load(open(os.path.join(HERE, "verify_elites.json"), encoding="utf-8"))["cases"]}
_CACHE = {}


def _case(tag):
    c = _CASES[tag]
    p = SM.reference_params(c["variant"], c["reference"]) if c["kind"] == "reference" else SM.decode(c["genome"])
    return p, c["variant"]


def _modes(tag, mounts="determinate", freq_E="hot"):
    key = (tag, mounts, freq_E)
    if key not in _CACHE:
        p, v = _case(tag)
        _CACHE[key] = SM.evaluate_params(p, v, mounts=mounts, freq_E=freq_E)["modes"]
    return _CACHE[key]


def _beam_inputs(n=41):
    """придуманный корпус для проверок балки (не элита): длина 3,2 м, EI и погонная масса меняются по длине"""
    z = np.linspace(0.0, 3.2, n)
    EI = 2.0e9 * (1.0 + 0.5 * np.sin(2.0 * z))
    mz = 300.0 + 80.0 * np.cos(1.3 * z)
    return z, EI, mz


# ------------------------------------------------------------------------------------------------ 8а
def test_8a_rigid_limit():
    z, _, mz = _beam_inputs(5)
    M = float(np.sum(0.5 * (mz[:-1] + mz[1:]) * np.diff(z))) + SM.INP["m_rotor"] + SM.INP["m_hot"]
    # одно пятно k у узла 2, поворот корпуса закреплён, балка, рамы и клетка в 10⁷ раз жёстче пятна — остаётся поступательная
    # мода всей массы на k. Допуск 1e-3: ошибка жёсткого предела ~1e-7, обусловленность задачи на собственные значения ~1e-5
    for k in (1.0e4, 1.0e5):
        big = 1.0e7 * k
        EI = np.full_like(z, big)
        r = SM.beam_system(EI, mz, z, [(z[2], k)], big, big, big, float(z[3]), rot_springs=[(z[2], big)], n_modes=1)
        f_exact = math.sqrt(k / M) / (2 * math.pi)
        assert abs(r["f"][0] / f_exact - 1.0) < 1e-3, (k, r["f"][0], f_exact)
    # пятно внизу (нормаль по вертикали), держит только y, пакет жёсткий: k_y = k_n; держит y и x — добавляется k_t по x
    w = SM.wall_sandwich(0.55, 0.010, 0.0, 1.1e11, 0.32, 1.0)
    pad = dict(th=-0.5 * math.pi, k_n=SM.k_pad_normal(w), k_t=SM.k_inplane(w))
    Ky = SM.pad_tensor(pad, "y", K_pkg=1e30)
    assert abs(Ky[1, 1] / pad["k_n"] - 1.0) < 1e-9 and Ky[0, 0] == 0.0
    Kxy = SM.pad_tensor(pad, "xy", K_pkg=1e30)
    assert abs(Kxy[0, 0] / pad["k_t"] - 1.0) < 1e-9 and abs(Kxy[0, 1]) < 1e-6 * pad["k_n"]
    # и в балке: этот k_n как единственная опора — та же формула √(k_pad/M)/2π
    big = 1.0e7 * Ky[1, 1]
    r2 = SM.beam_system(np.full_like(z, big), mz, z, [(z[2], Ky[1, 1])], big, big, big, float(z[3]), rot_springs=[(z[2], big)],
                        n_modes=1)
    assert abs(r2["f"][0] / (math.sqrt(Ky[1, 1] / M) / (2 * math.pi)) - 1.0) < 1e-3, r2["f"][0]


# ------------------------------------------------------------------------------------------------ 8б
def test_8b_pad_scaling():
    E, nu = 1.1e11, 0.32
    for R in (0.4, 0.55, 0.7):
        for t in (0.004, 0.008, 0.012):
            k1 = SM.k_pad_normal(SM.wall_sandwich(R, t, 0.0, E, nu, 1.0))
            k2 = SM.k_pad_normal(SM.wall_sandwich(R, 2 * t, 0.0, E, nu, 1.0))
            assert abs(k2 / k1 / 2 ** 2.5 - 1.0) < 1e-12, (R, t, k2 / k1)
    # сэндвич той же толщины: решётка (Er < 1) мягче сплошной стенки, но жёстче обшивок без решётки
    ks = SM.k_pad_normal(SM.wall_sandwich(0.55, 0.012, 0.0, E, nu, 1.0))
    kc = SM.k_pad_normal(SM.wall_sandwich(0.55, 0.012, 0.008, E, nu, 0.2))
    k0 = SM.k_pad_normal(SM.wall_sandwich(0.55, 0.012, 0.008, E, nu, 0.0))
    assert k0 < kc < ks


# ------------------------------------------------------------------------------------------------ 8в
K_X_CCX = {"c000": 1.507e8,   # FIXTURE: статика ccx, грубая сетка, determinate (план 03.12.2026, п. 1.1; скептик B2)
           "c028": 1.557e7,   # FIXTURE: то же (план, п. 1.1)
           "c021": 5.964e8}   # FIXTURE: собственный прогон статики ccx, грубая сетка, 1 поток, determinate


def test_8c_cpad_out_of_sample():
    r000 = _modes("c000")["k_x"] / K_X_CCX["c000"]
    assert abs(r000 - 1.0) < 0.02, r000                     # подбор
    for tag in ("c021", "c028"):
        r = _modes(tag)["k_x"] / K_X_CCX[tag]
        assert 0.7 <= r <= 1.3, (tag, r)                    # вне выборки ±30 %


def test_8c_cpad_is_the_c000_fit():
    """C_PAD модуля — это подбор по c000: повторный подбор (C_FOOT, C_FOOT_R модуля) даёт то же значение ±1 %"""
    from scipy.optimize import brentq
    p, v = _case("c000")
    c0 = SM.C_PAD
    try:
        def g(lc):
            SM.C_PAD = math.exp(lc)
            return math.log(SM.evaluate_params(p, v, mounts="determinate")["modes"]["k_x"] / K_X_CCX["c000"])
        c_fit = math.exp(brentq(g, math.log(0.5 * c0), math.log(2.0 * c0), xtol=1e-4))
    finally:
        SM.C_PAD = c0
    assert abs(c_fit / c0 - 1.0) < 0.01, (c_fit, c0)


# ------------------------------------------------------------------------------------------------ 9
def test_9_timoshenko_limit_equals_old_beam():
    z, EI, mz = _beam_inputs()
    mounts = [(0.9, 2.0e11), (2.6, 1.0e11)]
    args = (EI, mz, z, mounts, 3.0e8, 2.0e8, 5.0e7, 2.9)
    f_old = SM.beam_modes(*args)
    f_eb = SM.beam_system(*args)["f"]
    f_inf = SM.beam_system(*args, GA=np.full_like(z, 1e30))["f"]
    assert np.max(np.abs(f_eb / f_old - 1.0)) < 1e-6, (f_eb, f_old)
    assert np.max(np.abs(f_inf / f_old - 1.0)) < 1e-6, (f_inf, f_old)
    # конечная сдвиговая жёсткость только понижает частоты
    f_t = SM.beam_system(*args, GA=np.full_like(z, 1.0e9))["f"]
    assert np.all(f_t < f_old * (1 + 1e-9))


TUBE_CCX = [(0.5, 5.795404e-05),     # FIXTURE: tube_static.json, R05_L05_t8, ux_ccx, м
            (1.08, 1.772829e-04),    # FIXTURE: tube_static.json, R05_L108_t8
            (4.0, 3.791261e-03)]     # FIXTURE: tube_static.json, R05_L4_t8_slender


def _cantilever_tip(L, R, t, E, nu, P, n_el=8):
    G = E / (2 * (1 + nu))
    EI, GA = E * math.pi * R ** 3 * t, SM.KAPPA_TUBE * G * 2 * math.pi * R * t
    nd = 2 * (n_el + 1)
    K = np.zeros((nd, nd))
    le = L / n_el
    for e in range(n_el):
        ke, _ = SM._beam_elem(EI, GA, 1.0, le)
        K[2 * e:2 * e + 4, 2 * e:2 * e + 4] += ke
    F = np.zeros(nd); F[-2] = P
    u = np.linalg.solve(K[2:, 2:], F[2:])
    return float(u[-2]), P * L ** 3 / (3 * EI) + P * L / GA


def test_9_tube_cantilever_vs_ccx():
    R, t, E, nu, P = 0.5, 0.008, 2.0e11, 0.3, 1.0e5     # FIXTURE: вход tube_static.json (P восстановлено по d_EB)
    for L, ux in TUBE_CCX:
        d, d_exact = _cantilever_tip(L, R, t, E, nu, P)
        assert abs(d / d_exact - 1.0) < 1e-9, (L, d, d_exact)   # элемент точен для консоли с силой на конце
        ratio = ux / d                                          # как ratio_ccx_timo в tube_static.json
        assert abs(ratio - 0.993) <= 0.01, (L, ratio)          # FIXTURE: ratio_ccx_timo из tube_static.json


# ------------------------------------------------------------------------------------------------ 10
def test_10_finger_shear_limit():
    p, _ = _case("c000")
    q = copy.deepcopy(p)
    q["hf_b"], q["hf_t"] = 1e-4, 1e-4
    for dr in (0.0, 0.05):
        a, b = SM.hot_cage(q, dr_offset=dr, shear=False), SM.hot_cage(q, dr_offset=dr, shear=True)
        assert abs(b["k_th"] / a["k_th"] - 1.0) < 1e-5 and abs(b["k_r"] / a["k_r"] - 1.0) < 1e-5
    # умолчание — прежняя модель: L = s·L_span, без сдвига
    a = SM.hot_cage(p)
    assert abs(a["L"] - p["hf_shape"] * p["hf_span"]) < 1e-12 and a["phi_th"] == 0.0
    # у элиты сдвиг заметен: k_θ падает в 1 + φ раз
    b = SM.hot_cage(p, shear=True)
    assert abs(b["k_th"] * (1 + b["phi_th"]) / a["k_th"] - 1.0) < 1e-12 and b["phi_th"] > 0.1


def test_10_hot_part_rigid_wall_c000():
    f = _modes("c000", SM.MOUNTS_DEFAULT)["cage"]["f_rigid_case"]
    f_ccx = 281.0                      # FIXTURE: ccx, c000, стенка жёсткая (план 03.12.2026, разд. 1.3)
    assert abs(f / 282.0 - 1.0) <= 0.05 and abs(f / f_ccx - 1.0) <= 0.05, f


# ------------------------------------------------------------------------------------------------ 11
def test_11_rotor_axial_rigid_wall_c000(monkeypatch):
    rigid = lambda N, chord, w: dict(k_fn=np.inf, k_ft=np.inf, k_fr=np.inf)   # noqa: E731
    monkeypatch.setattr(SM, "strut_feet", rigid)
    p, v = _case("c000")
    m = SM.evaluate_params(p, v)["modes"]
    f = m["f_ax_rotor_rigid_case"]
    assert 159.0 * 0.95 <= f <= 164.0 * 1.05, f           # FIXTURE: ccx 159–164 Гц (план, разд. 1.3; шаг сетки)
    # податливые ноги понижают осевую частоту
    monkeypatch.undo()
    assert _modes("c000", SM.MOUNTS_DEFAULT)["f_ax_rotor_rigid_case"] < f


# ------------------------------------------------------------------------------------------------ сверх плана
def test_modes_all_list():
    for tag in ("c000", "c021", "c028"):
        m = _modes(tag, SM.MOUNTS_DEFAULT)
        fs = [x["f"] for x in m["modes_all"]]
        assert fs == sorted(fs) and all(0.0 < f <= m["f_top"] for f in fs)
        assert abs(m["f_top"] - 1.1 * 1.15 * 2.0 * SM.INP["f_op"]) < 1e-9
        kinds = " | ".join(x["kind"] for x in m["modes_all"])
        assert "ротор осевая" in kinds and "(верт.)" in kinds and "(бок.)" in kinds
        assert m["f_min"] == fs[0]
        assert set(m["modes_all"][0]) >= {"f", "kind"}
    p, v = _case("c000")
    r = SM.evaluate_params(p, v)
    assert [x["f"] for x in r["modes_all"]] == [x["f"] for x in r["modes"]["modes_all"]]
    assert all(set(x) == {"f", "kind"} for x in r["modes_all"])
    assert r["objs"]["mounts"] == SM.MOUNTS_DEFAULT == "rear_lat"


def test_legacy_flag_reproduces_old_objs():
    """legacy=True — прежняя модель целиком; путь по умолчанию отличается только критерием частот: прежние objs (f_min_Hz,
    f_shell_Hz, f_beam_Hz, масса) и все ограничения, кроме freq, — те же; прежний cons["freq"] — в objs cons_freq_old"""
    for tag in ("c000", "c021", "c028"):
        p, v = _case(tag)
        old = SM.evaluate_params(p, v, legacy=True)
        new = SM.evaluate_params(p, v)
        assert "modes" not in old and "f_min_sys_Hz" not in old["objs"] and "freq" not in old
        for k in ("f_min_Hz", "f_shell_Hz", "mass_kg"):
            a, b = old["objs"][k], new["objs"][k]
            assert abs(a - b) <= 1e-9 * max(1.0, abs(a)), (tag, k, a, b)
        assert np.allclose(old["objs"]["f_beam_Hz"], new["objs"]["f_beam_Hz"], rtol=1e-9, atol=0.0)
        assert old["cons"].keys() == new["cons"].keys()
        for k in old["cons"]:
            if k != "freq":
                assert abs(old["cons"][k] - new["cons"][k]) <= 1e-9 * max(1.0, abs(old["cons"][k])), (tag, k)
        assert new["objs"]["cons_freq_old"] == old["cons"]["freq"]
        assert abs((new["objs"]["CV"] - new["cons"]["freq"]) - (old["objs"]["CV"] - old["cons"]["freq"])) < 1e-9
    x = SM.encode(_case("c000")[0])
    a, b = SM.evaluate(x, "оболочка", legacy=True), SM.evaluate(x, "оболочка")
    assert a["objs"]["CV"] == 0.0 and a["fitness"] > -10.0                       # прежний критерий: c000 допустим
    assert b["objs"]["CV"] > 0.0 and b["fitness"] == pytest.approx(-10.0 - b["objs"]["CV"], rel=1e-12)   # полосы: нет


def test_mount_schemes():
    m = {s: _modes("c000", s) for s in SM.MOUNT_SCHEMES}
    assert m["determinate"]["k_x"] < m["rear_lat"]["k_x"]
    assert m["determinate"]["k_x"] < m["both_x"]["k_x"]
    assert abs(m["determinate"]["k_y"] / m["rear_lat"]["k_y"] - 1.0) < 0.05
    assert m["determinate"]["fb_lat"][0] < m["rear_lat"]["fb_lat"][0]
    p, v = _case("c000")
    with pytest.raises(KeyError):
        SM.evaluate_params(p, v, mounts="все xyz")
    assert SM.MOUNT_SCHEMES["rear_lat"] == dict(MA="xyz", MB="yz", MR="xy")    # решение владельца 03.12.2026


def test_donnell_list_contains_minimum():
    R, L, t, E, nu, rho = 0.55, 0.8, 0.006, 1.1e11, 0.32, 4430.0
    Am, Dm = E * t / (1 - nu * nu), E * t ** 3 / (12 * (1 - nu * nu))
    args = (R, L, Am, Am, nu * Am, E * t / (2 * (1 + nu)), Dm, Dm, nu * Dm, Dm * (1 - nu) / 2, rho * t)
    f1, m1, n1 = SM.shell_freq_donnell(*args)
    lst = SM.shell_freqs_donnell(*args, 3.0 * f1)
    assert lst and abs(lst[0][0] / f1 - 1.0) < 1e-12 and (lst[0][1], lst[0][2]) == (m1, n1)
    assert all(f < 3.0 * f1 for f, _, _ in lst) and [f for f, _, _ in lst] == sorted(f for f, _, _ in lst)
    # полнота: перебор m ≤ 30, n ≤ 120 не находит частот ниже предела сверх списка
    brute = 0
    for m in range(1, 31):
        for n in range(2, 121):
            lam, k = m * math.pi / L, n / R
            det = Am * Am - (nu * Am) ** 2
            Db = Dm * lam ** 4 + 2 * (nu * Dm + Dm * (1 - nu)) * lam ** 2 * k ** 2 + Dm * k ** 4
            den = Am * k ** 4 + (det / (E * t / (2 * (1 + nu))) - 2 * nu * Am) * lam ** 2 * k ** 2 + Am * lam ** 4
            w2 = (Db + det * lam ** 4 / (R * R * den)) / (rho * t)
            brute += math.sqrt(w2) / (2 * math.pi) < 3.0 * f1
    assert brute == len(lst), (brute, len(lst))


PERF = pytest.mark.skipif(os.environ.get("SHELL_PERF") != "1",
                          reason="замер скорости — группа perf (SHELL_PERF=1): на занятой машине отношение времён шумит")


@PERF
def test_speed_vs_legacy():
    """evaluate_params с модами системы не медленнее прежнего более чем в 1,5 раза (лучшее из пяти повторов: при загрузке
    машины ~10 на 4 ядрах лучшее из трёх давало 1,41–1,79 у одного и того же кода, 04.12.2026)"""
    X = np.random.Generator(np.random.PCG64(7)).random((8, SM.DIM))
    ps = [SM.decode(x) for x in X]
    best = {True: np.inf, False: np.inf}
    for _ in range(5):                                   # повторы вперемешку — общая нагрузка машины сказывается на обоих
        for legacy in (True, False):
            t0 = time.perf_counter()
            for p in ps:
                SM.evaluate_params(p, "оболочка", legacy=legacy)
            best[legacy] = min(best[legacy], time.perf_counter() - t0)
    assert best[False] / best[True] <= 1.5, best


# ------------------------------------------------------------------------------------------------ критерий частот (A, C)
def test_freq_bands_table():
    """таблица полос — решение владельца 03.12.2026: полуширина 0,15, центры 1× и 2× каждого ротора, 50 и 100 Гц"""
    tab = SM.FREQ_BANDS
    assert tab["half_width"] == 0.15 and "решение владельца 03.12.2026" in tab["source"]
    assert all("решение владельца 03.12.2026" in e["source"] for e in tab["centers"])
    f_op = SM.INP["f_op"]
    assert SM.rotor_freqs() == [f_op]                               # KV-3: один вал
    b = {x["name"]: x for x in SM.freq_bands()}
    assert set(b) == {"1× ротор", "2× ротор", "50 Гц", "100 Гц"}
    assert b["1× ротор"]["fc"] == f_op and b["2× ротор"]["fc"] == 2 * f_op
    for x in b.values():
        assert abs(x["lo"] / x["fc"] - 0.85) < 1e-12 and abs(x["hi"] / x["fc"] - 1.15) < 1e-12
    assert abs(SM.freq_cover_Hz() - 1.1 * 1.15 * 2 * f_op) < 1e-9
    two = SM.freq_bands([200.0, 300.0])                            # FIXTURE: условные частоты двух роторов
    assert len(two) == 6 and sum("(ротор 2)" in x["name"] for x in two) == 2
    with pytest.raises(ValueError):
        SM.freq_bands(unc=0.9)


HWL = 0.5 * math.log(1.15 / 0.85)       # полуширина полосы в логарифмах при unc = 1


def _lm(f, fc, u=1.0):
    """свой пересчёт запаса в логарифмах: края fc·0,85/u и fc·1,15·u"""
    return max(math.log(0.85 * fc / u / f), math.log(f / (1.15 * fc * u)))


def test_band_margin_and_depth():
    """запас и заглубление в логарифмах (ревью 04.12.2026); края полосы при unc = 1 прежние: fc·0,85 и fc·1,15"""
    f_op = SM.INP["f_op"]
    modes = [dict(f=f_op, kind="a"), dict(f=1.1501 * f_op, kind="b"), 100.0, 92.5, 70.0, 30.0, 2 * f_op * 0.9]   # FIXTURE: условные моды
    r = SM.band_margin(modes)
    assert [x["band"] for x in r] == ["1× ротор", "1× ротор", "100 Гц", "100 Гц", "100 Гц", "50 Гц", "2× ротор"]
    assert abs(r[0]["margin"] - _lm(f_op, f_op)) < 1e-12 and abs(r[0]["depth"] - math.log(1.15) / HWL) < 1e-12
    assert r[0]["kind"] == "a" and not r[0]["ok"]
    assert abs(r[1]["margin"] - math.log(1.1501 / 1.15)) < 1e-12 and r[1]["depth"] == 0.0 and r[1]["ok"]   # сразу за краем
    assert abs(r[2]["depth"] - math.log(1.15) / HWL) < 1e-12 and r[2]["kind"] is None
    assert abs(r[3]["depth"] - math.log(92.5 / 85.0) / HWL) < 1e-12                       # ближе к нижнему краю
    assert abs(r[4]["margin"] - math.log(85.0 / 70.0)) < 1e-12 and r[4]["ok"] and r[4]["depth"] == 0.0
    assert r[5]["ok"] and abs(r[5]["margin"] - math.log(42.5 / 30.0)) < 1e-12
    assert abs(r[6]["depth"] - math.log(0.9 / 0.85) / HWL) < 1e-12
    fc = SM.freq_check(modes)
    assert abs(fc["cons"] - math.log(1.15) / HWL) < 1e-12 and fc["n_in_band"] == 4 and fc["worst"]["f"] in (f_op, 100.0)
    assert SM.freq_check([])["cons"] == 0.0
    # заглубление 1 — в среднем геометрическом краёв
    gm = f_op * math.sqrt(0.85 * 1.15)
    assert abs(SM.band_margin([gm])[0]["depth"] - 1.0) < 1e-12


def test_band_upper_edge_symmetric_in_log():
    """ревью 04.12.2026: расширение на неопределённость симметрично в логарифмах. Прежняя линейная полоса 2× при u = 1,3 —
    [fc·(0,85 − ln 1,3), fc·(1,15 + ln 1,3)], верх ≈ 1,412·fc: мода 1,45·fc проходила. Теперь верх fc·1,15·1,3 = 1,495·fc"""
    f2 = 2 * SM.INP["f_op"]
    u = 1.3                                                           # FIXTURE: условный множитель
    b = {x["name"]: x for x in SM.freq_bands(unc=u)}["2× ротор"]
    assert abs(b["lo"] - f2 * 0.85 / u) < 1e-9 and abs(b["hi"] - f2 * 1.15 * u) < 1e-9
    assert abs(math.log(b["hi"] / f2) - math.log(f2 / b["lo"]) - math.log(1.15 * 0.85)) < 1e-12
    r = SM.band_margin([1.45 * f2], unc=u)[0]                         # FIXTURE: условная мода у верхнего края
    assert r["band"] == "2× ротор" and not r["ok"] and abs(r["margin"] - _lm(1.45 * f2, f2, u)) < 1e-12
    assert 1.45 > 1.15 + math.log(u)                                  # прежняя линейная полоса её пропускала
    # края симметричны в логарифмах: моды за краем в одно и то же число раз — один и тот же запас (u = 1,05, чтобы полоса 1×
    # не заходила на нижний край полосы 2×, как при u = 1,3)
    u2 = 1.05                                                         # FIXTURE: условный множитель
    lo_edge = SM.band_margin([f2 * 0.85 / u2 / 1.001], unc=u2)[0]     # FIXTURE: сразу под нижним краем
    hi_edge = SM.band_margin([f2 * 1.15 * u2 * 1.001], unc=u2)[0]     # FIXTURE: сразу над верхним краем
    assert lo_edge["band"] == hi_edge["band"] == "2× ротор"
    assert lo_edge["ok"] and hi_edge["ok"] and abs(lo_edge["margin"] - math.log(1.001)) < 1e-12
    assert abs(lo_edge["margin"] - hi_edge["margin"]) < 1e-12


def test_freq_unc_widening():
    """FREQ_UNC расширяет полосы до fc·0,85/u … fc·1,15·u: мода в 1,18·f_op вне полосы при u = 1 и в полосе при u = e^0,05"""
    f_op = SM.INP["f_op"]
    m = [1.18 * f_op]                                              # FIXTURE: условная мода
    assert SM.band_margin(m)[0]["ok"]
    u = math.exp(0.05)                                             # FIXTURE: условный множитель
    r = SM.band_margin(m, unc=u)[0]
    assert not r["ok"] and abs(r["margin"] - _lm(1.18 * f_op, f_op, u)) < 1e-12
    assert abs(r["depth"] - (-_lm(1.18 * f_op, f_op, u)) / (HWL + 0.05)) < 1e-12
    assert abs(SM.freq_cover_Hz(unc=u) - 1.1 * 1.15 * u * 2 * f_op) < 1e-9


def test_cons_freq_is_max_band_depth():
    """cons["freq"] — наибольшее заглубление в логарифмах по всем модам modes_all (свой пересчёт), прежний
    критерий в ограничение не входит; статус — «модель не откалибрована по ccx», множитель 1"""
    centers = [SM.INP["f_op"], 2 * SM.INP["f_op"], 50.0, 100.0]
    for tag in ("c000", "c021", "c028"):
        p, v = _case(tag)
        r = SM.evaluate_params(p, v)
        depth = max(max(0.0, -_lm(m["f"], fc)) / HWL for m in r["modes_all"] for fc in centers)   # в логарифмах
        assert abs(r["cons"]["freq"] - depth) < 1e-12, (tag, r["cons"]["freq"], depth)
        n_in = sum(1 for m in r["modes_all"] if any(abs(m["f"] / fc - 1.0) < 0.15 for fc in centers))
        o = r["objs"]
        assert o["freq_n_in_band"] == n_in and o["freq_n_modes"] == len(r["modes_all"])
        assert o["freq_status"] == SM.FREQ_STATUS_UNCAL == "модель не откалибрована по ccx" and o["freq_unc"] == 1.0
        assert r["freq"]["unc"]["calibrated"] is False and r["freq_status"] == o["freq_status"]
        assert r["freq"]["cons_old"] == o["cons_freq_old"]
    ev = SM.evaluate(SM.encode(_case("c000")[0]), "оболочка")
    assert ev["freq_status"] == "модель не откалибрована по ccx" and set(ev["meta"]["cons"]) >= {"freq", "u_wall"}


def test_freq_unc_calibrated_status(monkeypatch):
    p, v = _case("c021")
    base = SM.evaluate_params(p, v)
    monkeypatch.setattr(SM, "FREQ_UNC", 1.3)                        # FIXTURE: условный множитель
    monkeypatch.setattr(SM, "FREQ_UNC_SOURCE", "калибровка по ccx (пример: results-JSON, ключ прогона)")   # FIXTURE
    r = SM.evaluate_params(p, v)
    assert r["objs"]["freq_unc"] == 1.3 and r["objs"]["freq_status"].startswith("откалибрована по ccx")
    assert r["objs"]["freq_n_in_band"] >= base["objs"]["freq_n_in_band"]
    assert r["freq"]["unc"]["half_width"] == 0.15
    assert all(abs(b["half_width_log"] - (HWL + math.log(1.3))) < 1e-12 for b in r["freq"]["bands"])


def test_ccx_uses_model_bands():
    """одна точка правды: shell_ccx берёт таблицу, полосы и запас из shell_model (без расширения на неопределённость)"""
    import shell_ccx as SC
    tab, src = SC.freq_bands_table()
    assert tab is SM.FREQ_BANDS and src == "shell_model.FREQ_BANDS"
    assert not hasattr(SC, "FREQ_BANDS_LOCAL")
    assert SC.bands_for() == SM.freq_bands(unc=1.0)
    freqs = [20.95, 100.26, 139.29, 250.0, 300.0]                      # FIXTURE: условные частоты мод
    rows = SC.band_check(freqs, cover_Hz=700.0)["rows"]
    for a, b in zip(rows, SM.band_margin(freqs, unc=1.0)):
        assert a["band"] == b["band"] and a["margin"] == round(b["margin"], 4) and a["ok"] == b["ok"]


# ------------------------------------------------------------------------------------------------ бобышка, кольцо, конус (B)
def _wall(t=0.010, R=0.55, E=1.1e11, nu=0.32):                    # FIXTURE: условная стенка
    return SM.wall_sandwich(R, t, 0.0, E, nu, 1.0), E, nu


def test_plate_disc_limits():
    w, E, nu = _wall()
    kf = w["A"] / w["R"] ** 2
    assert abs(SM.plate_disc_k(1e-5, w["D"], kf) / (8.0 * math.sqrt(w["D"] * kf)) - 1.0) < 1e-3    # точечная сила
    k0 = SM.plate_disc_k(SM.R_PAD, w["D"], kf)
    assert abs(SM.plate_boss_k(SM.R_PAD, 0.1, w["D"], w["D"], kf, nu) / k0 - 1.0) < 1e-9            # бобышка той же жёсткости
    assert abs(SM.plate_boss_k(SM.R_PAD, 0.1, 1e6 * w["D"], w["D"], kf, nu) / SM.plate_disc_k(0.1, w["D"], kf) - 1.0) < 1e-4
    assert SM.plate_boss_k(SM.R_PAD, SM.R_PAD, 5 * w["D"], w["D"], kf, nu) == k0                    # кольца бобышки нет
    ks = [SM.plate_disc_k(a, w["D"], kf) for a in (0.02, 0.04, 0.06, 0.08, 0.12)]   # FIXTURE: радиусы пятна
    assert all(a < b for a, b in zip(ks, ks[1:]))


def test_boss_factor():
    w, E, nu = _wall()
    d = SM.BOSS_DEFAULT
    assert SM.boss_factor(w, d["boss_r"], d["boss_h"], E, nu) == 1.0
    fr = [SM.boss_factor(w, r, 0.04, E, nu) for r in (0.06, 0.07, 0.10, 0.14)]     # FIXTURE: радиусы бобышки
    fh = [SM.boss_factor(w, 0.07, h, E, nu) for h in (0.0, 0.01, 0.04, 0.08)]      # FIXTURE: высоты бобышки
    assert all(a < b for a, b in zip(fr, fr[1:])) and all(a < b for a, b in zip(fh, fh[1:]))
    assert abs(fh[2] - 1.0) < 1e-12 and 0.5 < fh[0] < 1.0 and 1.0 < fr[-1] < 2.5
    # без бобышки (h = 0) — жёсткое пятно R_PAD на голой стенке
    kf = w["A"] / w["R"] ** 2
    K_def = SM.plate_boss_k(SM.R_PAD, d["boss_r"] + 0.5 * SM.BOSS_FILLET, SM.boss_D(w, d["boss_h"], E, nu), w["D"], kf, nu)
    assert abs(fh[0] - SM.plate_disc_k(SM.R_PAD, w["D"], kf) / K_def) < 1e-9
    assert SM.boss_D(w, 0.0, E, nu) == pytest.approx(w["D"], rel=1e-12)
    # объём бобышки: h·π·(R² + R·f + 2f²/7) против численного интеграла профиля рельефа
    from core import shapes as S
    rr = np.linspace(0.0, 0.07 + SM.BOSS_FILLET, 20001)
    V_num = float(np.trapezoid(0.04 * S.rib_profile(rr, 0.07, SM.BOSS_FILLET) * 2 * math.pi * rr, rr)) if hasattr(np, "trapezoid") \
        else float(np.trapz(0.04 * S.rib_profile(rr, 0.07, SM.BOSS_FILLET) * 2 * math.pi * rr, rr))
    assert abs(SM.boss_volume(0.07, 0.04) / V_num - 1.0) < 1e-6


def test_boss_and_ring_in_model():
    """бобышка и кольцо видны в k_pad, k_x системы и массе; прежняя конструкция (геном прежней длины) — без изменений"""
    p, v = _case("c000")
    assert {k: p[k] for k in SM.GENE_DEFAULTS} == SM.GENE_DEFAULTS
    base = SM.evaluate_params(p, v, mounts="determinate")
    pads0 = base["modes"]["pads"]
    assert all(pd["boss_factor"] == 1.0 and pd["k_ring"] == 0.0 for pd in pads0.values())
    assert base["objs"]["m_mounts_kg"] == SM.M_MOUNTS and base["objs"]["m_mring_kg"] == 0.0
    # кольцо: прибавка k_n у цапф MA, MB по формуле, у задней опоры нет; k_x растёт; масса — по сечению
    q = dict(p, mring="есть", mring_h=0.06, mring_w=0.05)          # FIXTURE: условное кольцо
    ring = SM.evaluate_params(q, v, mounts="determinate")
    pr = ring["modes"]["pads"]
    w = SM.wall_window(SM.profiles(p, v), base["modes"]["pads"]["MA"]["z"], *_e_nu_er(p, v))
    k_r = SM.mount_ring_k(w, 0.06, 0.05 + p["rib_fillet"], _e_nu_er(p, v)[0])
    for nm in ("MA", "MB"):
        assert abs(pr[nm]["k_n"] - pads0[nm]["k_n"] - k_r) <= 1e-9 * pr[nm]["k_n"] and pr[nm]["k_ring"] == k_r
    assert pr["MR"]["k_n"] == pads0["MR"]["k_n"]
    assert ring["modes"]["k_x"] > base["modes"]["k_x"]
    dm = ring["objs"]["mass_kg"] - base["objs"]["mass_kg"]
    assert abs(dm - ring["objs"]["m_mring_kg"]) < 1e-9 and ring["objs"]["m_mring_kg"] > 0
    # бобышка: больше — жёстче и тяжелее (3 бобышки), k_n = k_pad·множитель
    b = dict(p, boss_r=0.12, boss_h=0.07)
    big = SM.evaluate_params(b, v, mounts="determinate")
    for nm in ("MA", "MB", "MR"):
        f = big["modes"]["pads"][nm]["boss_factor"]
        assert f > 1.0 and abs(big["modes"]["pads"][nm]["k_n"] / pads0[nm]["k_n"] - f) < 1e-12
    assert big["modes"]["k_x"] > base["modes"]["k_x"]
    rho = SM.mat_props("ti64" if p["route"] == "печать" else p["cast_mat"], 20.0)["rho"]
    dV = SM.boss_volume(0.12, 0.07) - SM.boss_volume(0.07, 0.04)
    assert abs(big["objs"]["mass_kg"] - base["objs"]["mass_kg"] - 3 * rho * dV) < 1e-9


def _e_nu_er(p, v):
    """E, ν, Er стенки, как в evaluate_params"""
    prof = SM.profiles(p, v)
    mp = SM.mat_props("ti64" if p["route"] == "печать" else p["cast_mat"], float(np.mean(SM.T_wall(prof["z"]))))
    Er, _ = SM.lattice_rel(float(np.mean(prof["rho"])))
    return mp["E"], mp["nu"], Er


def test_cone_enters_axial_stiffness():
    """конусность стоек (f_cone, r_cone) входит в осевую жёсткость рам и f_ax: при жёстких ногах и без навала
    k_z = N·(k_a·sin²χ + 12·E·I_сильн/L³·cos²χ) (план, п. 11); у c000 осевая ротора растёт с конусом"""
    E = 1.1e11
    for chi in (0.0, 15.0, 35.0):
        fs = SM.frame_stiffness(8, 0.30, 0.0, 0.0, chi, 0.10, 0.15, E)
        c = math.radians(chi)
        assert abs(fs["k_z"] / (8 * (fs["k_a"] * math.sin(c) ** 2 + fs["k_s"] * math.cos(c) ** 2)) - 1.0) < 1e-9, chi
        assert abs(fs["L"] - 0.30 / math.cos(c)) < 1e-12
    p, v = _case("c000")
    f = []
    for cone in (0.0, 15.0, 30.0, 45.0):                           # FIXTURE: углы конуса стоек
        q = dict(p, f_cone=cone, r_cone=cone)
        f.append(SM.evaluate_params(q, v)["modes"]["f_ax_rotor_rigid_case"])
    assert all(a < b for a, b in zip(f, f[1:])), f


def test_old_genome_is_old_design():
    """геном прежней длины (до генов п. 13) раскодируется в прежнюю конструкцию; pad_genome — та же форма полной длины"""
    x_old = np.asarray(_CASES["c000"]["genome"], float)
    assert len(x_old) == SM.DIM_V1 < SM.DIM
    p = SM.decode(x_old)
    assert {k: p[k] for k in SM.GENE_DEFAULTS} == SM.GENE_DEFAULTS
    x_full = SM.pad_genome(x_old)
    assert len(x_full) == SM.DIM and np.array_equal(x_full[:SM.DIM_V1], x_old)
    q = SM.decode(x_full)
    for g in SM.G:
        a, b = p[g["name"]], q[g["name"]]
        assert (abs(a - b) < 1e-12) if g["kind"] == "real" else a == b, g["name"]
    assert SM.evaluate(x_old, "оболочка")["fitness"] == SM.evaluate(x_full, "оболочка")["fitness"]
    with pytest.raises(ValueError):
        SM.decode(x_old[:-1])


def test_beam_system_all_modes_solver(monkeypatch):
    """все моды ниже f_max (полосы смотрят каждую моду): у M узлов поворота масса ~1e-4 (cond M ~ 1e15). Проверка двумя
    способами на случайных геномах (затравка 5 — FIXTURE): (1) число корней ниже середин между найденными частотами и ниже
    f_max — по инерции LDLᵀ(K − ω²M) (закон Сильвестра); (2) невязка ‖Kv − ω²Mv‖/‖Kv‖ < 1e−8; ложных 0 Гц нет.
    Прежний решатель (прямая задача, подмножество по значению) давал ложные 0 Гц у 22 % вызовов и ошибки до 15×."""
    from scipy.linalg import eigh, ldl
    calls, orig = [], SM.beam_system

    def rec(*a, **k):
        r = orig(*a, **k)
        if k.get("f_max") is not None:
            calls.append((a, k, r))
        return r
    monkeypatch.setattr(SM, "beam_system", rec)
    rng = np.random.default_rng(5)                      # FIXTURE: затравка выборки геномов
    for v in ("оболочка", "картридж"):
        for _ in range(4):
            SM.evaluate_params(SM.decode(rng.random(SM.DIM)), v)
    assert len(calls) == 16
    for a, k, r in calls:
        K, M, _, _ = SM.beam_system_matrices(*a, GA=k.get("GA"), rot_springs=k.get("rot_springs", ()))
        f = np.asarray(r["f"])
        assert len(f) and f[0] > 1.0, f
        probes = [(0.5 * (f[j] + f[j + 1]), j + 1) for j in range(len(f) - 1) if f[j + 1] - f[j] > 1e-6 * f[j + 1]]
        for fp, n_below in probes + [(k["f_max"], len(f))]:
            _, D, _ = ldl(K - (2 * math.pi * fp) ** 2 * M)
            assert int((np.linalg.eigvalsh(D) < 0).sum()) == n_below, (fp, n_below, f)
        _, U = eigh(M, K, subset_by_value=(1.0 / (2 * math.pi * k["f_max"]) ** 2, np.inf))
        assert U.shape[1] == len(f)
        for j in range(len(f)):
            u = U[:, ::-1][:, j]; s = (2 * math.pi * f[j]) ** 2
            assert np.linalg.norm(K @ u - s * (M @ u)) / np.linalg.norm(K @ u) < 1e-8


# ------------------------------------------------------------------------------------------------ ccx (отдельная группа)
def _has_ccx():
    import shutil
    return shutil.which("ccx") is not None


def _ccx_static(tag, scheme, out):
    """статика ccx (грубая сетка, 1 поток) через shell_ccx.run со схемой опор: k_x, k_y, Н/м (силы на массы ротора, шаг 1
    вычтен). Частот — одна мода (статике они не нужны)."""
    import inspect
    import shell_ccx as SC
    if "mounts" not in inspect.signature(SC.run).parameters:
        pytest.skip("shell_ccx.run без параметра mounts — схема опор в ccx не задаётся")
    p, v = _case(tag)
    res = SC.run(p, v, out, mesh="coarse", tag="case", threads=1, mounts=scheme, n_modes=1, f_cover=0, statics=True,
                 keep_frd=False, static_E="cold", static_z=False)
    assert res.get("rc") == 0 and res.get("k_x_N_m") and res.get("k_y_N_m"), res.get("error", res)
    return res["k_x_N_m"], res["k_y_N_m"]


@pytest.mark.skipif(not _has_ccx(), reason="нет ccx")
def test_ccx_static_c000_rear_lat(tmp_path):
    """схема по умолчанию (цапфы + задняя шпонка) вне подбора: статика ccx c000 — k_x модели в +25 % / −10 % (холодная
    основа у обеих, calib_static.json 04.12.2026: модель/ccx 1,13 — завышение, опасная сторона: жёсткость MR у задней рамы
    в модели выше), k_y в ±10 %"""
    kx, ky = _ccx_static("c000", "rear_lat", str(tmp_path))
    m = _modes("c000", "rear_lat", freq_E="cold")         # та же основа E, что у статики ccx по умолчанию (20 °C)
    assert 0.90 <= m["k_x"] / kx <= 1.25, (m["k_x"], kx)
    assert abs(m["k_y"] / ky - 1.0) <= 0.10, (m["k_y"], ky)


# ------------------------------------------------------------------------------- ревью 04.12.2026: моды, основа E, осевая
def test_rigid6_labels_and_classes():
    """шесть движений жёсткого тела — одна таблица (SM.RIGID6) для модели и ccx; тангаж и рыскание — отдельные классы"""
    assert list(SM.RIGID6) == ["x", "y", "z", "rx", "ry", "rz"]
    assert SM.rigid6_kind("rx") == "двигатель тангаж (вокруг x)"
    cases = {"двигатель вбок (x)": "x", "двигатель вертикально (y)": "y", "двигатель тангаж (вокруг x)": "rx",
             "двигатель рыскание (вокруг y)": "ry", "двигатель крен (вокруг оси)": "rz", "двигатель вдоль оси (z)": "z",
             "ротор осевая": "rotor_z", "ротор осевая на рамах": "rotor_z", "ротор вертикальная": "rotor_y",
             "ротор на рамах (верт.)": "rotor_y", "ротор боковая (x)": "rotor_x", "ротор на рамах (бок.)": "rotor_x",
             "горячая часть на клетке": "hot", "горячая часть на клетке (кручение)": "hot", "корпус осевая на опорах": "z",
             "картридж вдоль оси (n = 0)": "z", "оболочка n ≥ 2": "case", "корпус изгиб (n = 1)": "case", "смешанная": "other",
             None: "other"}
    for k, c in cases.items():
        assert SM.mode_class(k) == c, (k, SM.mode_class(k))
    assert SM.mode_family("rotor_z") == SM.mode_family("z") == "z" and SM.mode_family("rx") == "rx"


def test_plane_modes_split_pitch_from_vertical():
    """тангаж и рыскание быстрой модели — по доле момента инерции поворота вокруг центра масс (eff_rot), смещения — по
    eff_trans; у c000 determinate есть мода «двигатель вбок (x)» и мода «двигатель тангаж (вокруг x)»"""
    m = _modes("c000", "determinate", freq_E="cold")
    kinds = [x["kind"] for x in m["modes_all"]]
    assert "двигатель вбок (x)" in kinds and "двигатель тангаж (вокруг x)" in kinds
    for x in m["vert"] + m["lat"]:
        assert 0.0 <= x["eff_rot"] <= 1.0 + 1e-9 and 0.0 <= x["eff_trans"] <= 1.0 + 1e-9
        if x["kind"].startswith("двигатель"):
            assert max(x["eff_trans"], x["eff_rot"]) >= SM.RIGID_MIN
            assert (SM.mode_class(x["kind"]) in ("rx", "ry")) == (x["eff_rot"] > x["eff_trans"])


def test_axial_static_series_and_case_factor(monkeypatch):
    """осевая статика под силой на роторе: рамы и корпус последовательно, u корпуса / u ротора = k_rot/(k_rot + k_case);
    C_CASE_AX масштабирует осевую жёсткость пятен (рыскание не трогает)"""
    m = _modes("c000", "determinate", freq_E="cold")
    kr, kc = m["k_rot_ax"], m["k_case_ax"]
    assert abs(m["k_z"] - 1.0 / (1.0 / kr + 1.0 / kc)) < 1e-9 * m["k_z"]
    assert abs(m["u_case_over_rotor_z"] - kr / (kr + kc)) < 1e-12
    p, v = _case("c000")
    monkeypatch.setattr(SM, "C_CASE_AX", 1.0)                       # FIXTURE: прежнее значение (без калибровки)
    m1 = SM.evaluate_params(p, v, mounts="determinate", freq_E="cold")["modes"]
    assert m1["k_case_ax"] > 5 * kc and abs(m1["k_rot_ax"] / kr - 1) < 1e-12
    assert [x["f"] for x in m1["lat"]] == [x["f"] for x in m["lat"]]   # рыскание и бок — без C_CASE_AX


def test_calibration_constants_match_json():
    """константы осевой модели — из calib_static.json (calib_static.py); проверка вне подбора у оболочки"""
    d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "calib_static.json"), encoding="utf-8"))
    for k, v in d["constants"].items():
        assert abs(getattr(SM, k) / v - 1) < 1e-3, (k, getattr(SM, k), v)
    assert d["source"] == "calib_static_ccx.json" and "20 °C" in d["method"]
    assert d["out_of_sample"]["оболочка"]["max_abs_log"] < 0.25        # FIXTURE: порог проверки вне подбора (k_x, k_y, k_z)
    s = d["before_after"]["summary"]
    assert s["n"] == s["better"] + s["worse"] + s["same"] and len(s["worse_items"]) == s["worse"]
    # осевые пары оболочки (частоты в подбор не входили): ±12 %
    for c in d["cases"]:
        if c["variant"] != "оболочка":
            continue
        ax = [q for q in c["mode_pairs"] if q["ratio"] and SM.mode_family(q["cls"]) == "z"]
        assert ax and all(abs(q["ratio"] - 1) <= 0.12 for q in ax), (c["tag"], c["mounts"], ax)   # FIXTURE: порог


def test_cold_basis_and_pad_bc():
    """основа E частот: cold — E при 20 °C (как ccx без PERTURBATION), жёстче hot; pad_bc pin снимает поворот цапф MA, MB
    вокруг x (тангаж не выше, чем у clamp); недопустимые значения — ошибка"""
    p, v = _case("c000")
    hot = SM.evaluate_params(p, v, mounts="determinate")
    cold = SM.evaluate_params(p, v, mounts="determinate", freq_E="cold")
    assert hot["objs"]["freq_E"] == "hot" and cold["objs"]["freq_E"] == "cold"
    for k in ("k_x_sys", "k_y_sys", "k_z_sys"):
        assert cold["objs"][k] > hot["objs"][k], k
    pin = SM.evaluate_params(p, v, mounts="determinate", freq_E="cold", pad_bc="pin")
    assert pin["objs"]["pad_bc"] == "pin" and cold["objs"]["pad_bc"] == "clamp"

    def pitch(r):
        return min(x["f"] for x in r["modes_all"] if SM.mode_class(x["kind"]) == "rx")
    assert pitch(pin) <= pitch(cold) + 1e-9
    with pytest.raises(KeyError):
        SM.evaluate_params(p, v, pad_bc="hinge")
    with pytest.raises((KeyError, ValueError)):
        SM.evaluate_params(p, v, freq_E="warm")


# снимок мод системы по умолчанию (rear_lat, clamp, основа hot) после калибровки осевой модели 04.12.2026: первые пять мод —
# частота и класс SM.mode_class. Ловит непреднамеренные изменения модели; при намеренных — пересчитать и объяснить в PR.
SNAP_MODES = {   # FIXTURE: снимок этого кода (04.12.2026), не эталон
    "c000": [(74.80, "rotor_z"), (99.00, "rx"), (106.83, "x"), (130.55, "y"), (184.35, "z")],
    "c021": [(124.22, "rotor_z"), (201.33, "rx"), (220.34, "x"), (248.73, "z"), (273.00, "y")],
    "c028": [(54.77, "rx"), (57.03, "rotor_z"), (83.53, "x"), (114.36, "y"), (185.98, "ry")],
}


def test_modes_snapshot_default():
    for tag, snap in SNAP_MODES.items():
        p, v = _case(tag)
        r = SM.evaluate_params(p, v)
        got = [(m["f"], SM.mode_class(m["kind"])) for m in r["modes_all"][:5]]
        assert [c for _, c in got] == [c for _, c in snap], (tag, got)
        assert all(abs(f / fs - 1) < 1e-3 for (f, _), (fs, _) in zip(got, snap)), (tag, got)
