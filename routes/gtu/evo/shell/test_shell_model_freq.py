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
 Сверх плана: список мод modes_all, флаг legacy (прежние objs и cons), схемы опор, список Доннелла, скорость ≤ ×1,5.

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


def _modes(tag, mounts="determinate"):
    key = (tag, mounts)
    if key not in _CACHE:
        p, v = _case(tag)
        _CACHE[key] = SM.evaluate_params(p, v, mounts=mounts)["modes"]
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
    R, t, E, nu, P = 0.5, 0.008, 2.0e11, 0.3, 1.0e5     # вход tube_static.json (P восстановлено по d_EB)
    for L, ux in TUBE_CCX:
        d, d_exact = _cantilever_tip(L, R, t, E, nu, P)
        assert abs(d / d_exact - 1.0) < 1e-9, (L, d, d_exact)   # элемент точен для консоли с силой на конце
        ratio = ux / d                                          # как ratio_ccx_timo в tube_static.json
        assert abs(ratio - 0.993) <= 0.01, (L, ratio)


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
    for tag in ("c000", "c021", "c028"):
        p, v = _case(tag)
        old = SM.evaluate_params(p, v, legacy=True)
        new = SM.evaluate_params(p, v)
        assert "modes" not in old and "f_min_sys_Hz" not in old["objs"]
        for k in ("f_min_Hz", "f_shell_Hz", "CV", "mass"):
            a, b = old["objs"].get(k), new["objs"].get(k)
            if isinstance(a, float):
                assert abs(a - b) <= 1e-9 * max(1.0, abs(a)), (tag, k, a, b)
        assert np.allclose(old["objs"]["f_beam_Hz"], new["objs"]["f_beam_Hz"], rtol=1e-9, atol=0.0)
        assert old["cons"].keys() == new["cons"].keys()
        for k in old["cons"]:
            assert abs(old["cons"][k] - new["cons"][k]) <= 1e-9 * max(1.0, abs(old["cons"][k])), (tag, k)
    x = SM.encode(_case("c000")[0])
    assert SM.evaluate(x, "оболочка", legacy=True)["fitness"] == pytest.approx(SM.evaluate(x, "оболочка")["fitness"], rel=1e-12)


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


def test_speed_vs_legacy():
    """evaluate_params с модами системы не медленнее прежнего более чем в 1,5 раза (лучшее из трёх повторов)"""
    X = np.random.Generator(np.random.PCG64(7)).random((8, SM.DIM))
    ps = [SM.decode(x) for x in X]
    best = {True: np.inf, False: np.inf}
    for _ in range(3):                                   # повторы вперемешку — общая нагрузка машины сказывается на обоих
        for legacy in (True, False):
            t0 = time.perf_counter()
            for p in ps:
                SM.evaluate_params(p, "оболочка", legacy=legacy)
            best[legacy] = min(best[legacy], time.perf_counter() - t0)
    assert best[False] / best[True] <= 1.5, best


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
                 keep_frd=False)
    assert res.get("rc") == 0 and res.get("k_x_N_m") and res.get("k_y_N_m"), res.get("error", res)
    return res["k_x_N_m"], res["k_y_N_m"]


@pytest.mark.skipif(not _has_ccx(), reason="нет ccx")
def test_ccx_static_c000_rear_lat(tmp_path):
    """схема по умолчанию (цапфы + задняя шпонка) вне подбора: статика ccx c000 — k_x модели в +25 % / −10 % (прогон
    03.12.2026: ccx 2,975·10⁸, модель 3,41·10⁸ — +15 %, завышение — опасная сторона), k_y в ±10 %"""
    kx, ky = _ccx_static("c000", "rear_lat", str(tmp_path))
    m = _modes("c000", "rear_lat")
    assert 0.90 <= m["k_x"] / kx <= 1.25, (m["k_x"], kx)
    assert abs(m["k_y"] / ky - 1.0) <= 0.10, (m["k_y"], ky)
