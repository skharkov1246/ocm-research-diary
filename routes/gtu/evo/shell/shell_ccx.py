#!/usr/bin/env python3
"""Проверка элит семейства «корпус-оболочка и рама» прямым расчётом CalculiX (ccx 2.21) на гладкой геометрии.

Сетка — отображённая (структурированная) по (θ, z, r): стенка — 3 слоя C3D8I по толщине (обшивка / решётка или металл /
обшивка), рельеф рёбер — четвёртый слой высотой h(z, θ) из того же C²-профиля, что у рендера (усреднён по ячейке:
масса сохраняется). Ступенек вокселей нет: поверхность стенки — B-сплайн профиля, рельеф — гладкая функция.
Решётка — однородный материал с E* = E·E_rel(ρ*) (закон гироида organic/structure lattice_results.json → law).

Стойки рам и пальцы клетки — балки B31 (прямоугольник той же площади и наименьшего момента инерции, что у профиля);
корпуса подшипников и горячая часть — «пауки» из жёстких балок; ротор — жёсткая балка с двумя массами *MASS на
расстоянии ±L/√12 от центра масс (тот же момент инерции, что у стержня в дешёвой модели); горячая часть — масса.
Массы — как в быстрой модели: ротор и горячая часть (767,17 кг), внутренние статорные детали M_INTERNAL = 150 кг —
равномерно на внутренние узлы колец зон 1–2 (у картриджа — на его обечайку), бобышки опор 18 кг — по 6 кг на пятно.
Картридж (план 03.12.2026, п. 3.4): обечайка 8 мм Ti-6Al-4V по r_req зон (ступенчатая, C3D8I в один слой), стойки рам
и пальцы клетки крепятся к ней; посадка в наружный корпус — пружины SPRING2 в плоскостях рам и клетки (суммарно K_SPIGOT
поперёк, у фланца выемки — и по оси).

Опоры (схема — параметр --mounts, таблица MOUNT_SCHEMES; по умолчанию rear_lat — решение владельца 03.12.2026
«цапфы + задняя шпонка»): цапфа A — x, y, z (неподвижная точка); цапфа B — y, z (скользит по x); задняя опора снизу — y и
x (шпонка по оси). determinate (задняя только y) и both_x (x на обеих цапфах) — для чувствительности.
Рабочая постановка прочности (решение владельца 04.12.2026): шпонка подогнана по горячему — связи, запирающие тепловой
рост (THERMAL_LOCK: rear_lat — MR по x, both_x — MB по x), в шаге 1 свободны, в шагах 2–5 закреплены (hot_fit, по
умолчанию). Запертый рост — колонка чувствительности (--locked-growth): в шаге 1 вся схема, тепловая реакция опор входит в
напряжения. Колодки цапф — защемление (--pad-bc clamp, по умолчанию) до замера на пакете проверки (решение 04.12.2026).

Шаги: (1) статика — давление на внутреннюю поверхность по зонам, осевые силы диафрагм и задней крышки (p·πr²),
температура стенки T(z), стойки и пальцы — свои температуры, рассогласование горячей части 3,39 мм (organic/print_review)
— нагревом её «паука»; (2) собственные частоты до f_cover = 1,1·(верх полос отстройки) ≈ 630 Гц у KV-3 — число мод
подбирается (повтор с бо́льшим числом, если верх не достигнут); (3–4) статика с силой по x и по y на массы ротора —
жёсткость k_x, k_y двигателя на опорах (шаг 1 вычитается: задача линейна).

Выход (ccx_result.json): частоты и подпись каждой моды по кинетической энергии (доли стенки, обечайки, ротора,
горячей части, балок, внутренних деталей и бобышек; доли x, y, z; гармоники n = 0, 1, 2 на кольце наибольшей энергии;
доля движения как жёсткого тела) и тип моды из этих долей; проверка полос отстройки (band_check: решение владельца
03.12.2026, ±15 % вокруг 1× и 2× частоты каждого ротора, 50 и 100 Гц); k_x, k_y; постановка шага 1 (growth: hot_fit —
рабочая, locked — запертый рост, free — статически определимо), реакции и смещения пятен опор шага 1 (u_x задней опоры —
подгонка шпонки по горячему); напряжения по Мизесу в стенке (без
полос у опор и мест крепления балок — особые точки балочной модели) и по зонам; напряжения балок по наборам STRUT_F,
STRUT_R, FINGER; жёсткие связи (ROTOR, SPIDER, PATCH) — отдельным полем «нефизично»; масса модели (EMAS ccx + *MASS)
против своей; сверка с дешёвой моделью.

  python3 shell_ccx.py --merged merged_V.json --uid <uid> --variant V [--mesh coarse|fine] [--mounts rear_lat] --out DIR
        [--static-E cold|hot] [--no-static-z] [--pad-bc clamp|pin] [--locked-growth]   (ревью 04.12.2026: основа E статики —
        по умолчанию 20 °C, как частоты без PERTURBATION; шаг k_z; цапфа-шарнир; решение 04.12.2026: шпонка, подогнанная по
        горячему, — по умолчанию (--hot-fit оставлен и ничего не меняет), запертый рост — --locked-growth)
  python3 shell_ccx.py --reference "литой с фланцами" --variant оболочка --out DIR
  python3 shell_ccx.py --canonical --out DIR          (проверка элемента: гладкий цилиндр против формулы Доннелла)
  python3 shell_ccx.py --batch verify_elites.json --part K --n-parts N --workers W --threads T --mesh fine --out DIR
"""
import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import shell_geom as SG  # noqa: E402
import shell_model as SM  # noqa: E402

MESH = dict(coarse=dict(nz=56, nt=96, sub=3), fine=dict(nz=120, nt=240, sub=2))
# Жёсткие связи — не детали: E ≫ стали, плотность 1 кг/м³ (масса пренебрежима).
STIFF = dict(E=2.0e13, nu=0.3, rho=1.0, alpha=13e-6)    # паук горячей части: через его α задаётся рассогласование dr_hot
STIFF0 = dict(STIFF, alpha=0.0)                         # ротор: без теплового расширения (план 03.12.2026, п. 1.5)
# Материалы жёстких связей (E 2·10¹³ Па, ρ 1 кг/м³) по наборам. Опыт c028 (грубая сетка, determinate, шаг 1; напряжения
# STRUT_F / STRUT_R / FINGER, МПа): все связи α 13·10⁻⁶ (прежний генератор) — 264 / 538 / 844; по плану α = 0 у ротора,
# пятен и паука ступиц — 192 / 1597 / 1979 (жёсткое пятно не даёт стенке расширяться, паук — ступице: ложное усилие);
# принято ниже — 305 / 589 / 985; то же с ротором α 13·10⁻⁶ — 260 / 580 / 986.
#   ROTOR — STIFF0 (план); паук ступицы — STIFF (α 13·10⁻⁶ ≈ корпус подшипника: его рост (T_hub − 20)·r_hub входит в
#   рассогласование стоек быстрой модели, strut_frame); паук горячей части — STIFF (через его α задаётся dr_hot); пятна
#   крепления — α материала стенки (обечайки) по T: пятно — часть корня стойки и растёт вместе со стенкой.
#   Жёсткий ротор связывает ступицы: при пауке ступиц с α 13·10⁻⁶ в нём 16 ГПа (ротор STIFF) и 22 ГПа (STIFF0) «нефизично»,
#   при α = 0 у пауков — 55 МПа, но тогда ложное усилие в стойках; нужна плавающая задняя опора ротора (открытый вопрос).
RIGID_MAT = dict(ROTOR="STIFF0", SPIDER_HUB="STIFF", SPIDER_HOT="STIFF", PATCH="PATCHW / PATCHS (α стенки / обечайки)")

# Схемы крепления двигателя в пакете: какие направления держит пятно опоры (x — поперёк, y — вертикаль, z — ось).
# Одна точка правды — shell_model.MOUNT_SCHEMES (быстрая модель); если её нет — та же таблица здесь.
_MOUNT_SCHEMES_LOCAL = {
    "rear_lat": dict(MA="xyz", MB="yz", MR="xy"),       # решение владельца 03.12.2026 «цапфы + задняя шпонка» (по умолчанию)
    "determinate": dict(MA="xyz", MB="yz", MR="y"),     # прежняя схема (статически определимо) — для чувствительности
    "both_x": dict(MA="xyz", MB="xyz", MR="y"),         # x на обеих цапфах — для чувствительности
}
MOUNT_SCHEMES = getattr(SM, "MOUNT_SCHEMES", _MOUNT_SCHEMES_LOCAL)
MOUNTS_DEFAULT = getattr(SM, "MOUNTS_DEFAULT", "rear_lat")
# связи, запирающие тепловой рост (shell_model.MOUNT_THERMAL_LOCK): hot_fit=True — свободны в шаге 1, закреплены в шагах 2–5
THERMAL_LOCK = getattr(SM, "MOUNT_THERMAL_LOCK", {"rear_lat": dict(MR="x"), "determinate": {}, "both_x": dict(MB="x")})
# рабочая постановка прочности — шпонка, подогнанная по горячему (решение владельца 04.12.2026; shell_model.HOT_FIT_DEFAULT)
HOT_FIT_DEFAULT = getattr(SM, "HOT_FIT_DEFAULT", True)
# тепловой рост в шаге 1: hot_fit — запирающие связи сняты (рабочая постановка); locked — заперт (чувствительность);
# free — схема статически определима (запирающих связей нет); подписи — одно место, shell_model.GROWTH_POSTURE
GROWTH = SM.GROWTH_POSTURE
PAD_BCS = getattr(SM, "PAD_BCS", ("clamp", "pin"))
PAD_BC_DEFAULT = getattr(SM, "PAD_BC_DEFAULT", "clamp")
PIN_PADS = ("MA", "MB")    # цапфы: при pad_bc = pin — *RIGID BODY, поворот вокруг поперечной оси x свободен; MR — защемлена
STATIC_E = ("cold", "hot")  # основа E шагов жёсткости: cold — 20 °C (как шаг частот без PERTURBATION), hot — T шага 1

SLEEVE_T = 0.008           # м, обечайка картриджа (как в быстрой модели: m_cart_case, кольца рам картриджа — 8 мм)
SLEEVE_MAT = "ti64"        # её материал (быстрая модель: ρ 4430, E при 300 °C)
M_MOUNTS = getattr(SM, "M_MOUNTS", 18.0)   # кг, бобышки цапф и тяги 3 × 6 кг (быстрая модель: m_mounts в evaluate_params)
STATIC_F = 1.0e5           # Н, суммарная сила на массы ротора в шагах жёсткости (задача линейна: величина не важна)
N_MODES_DEFAULT = 120      # мод в первом запуске шага частот (с верхом f_cover ccx вернёт только моды ниже верха)
N_MODES_MAX = 400          # предел при повторе
F_COVER_FACTOR = 1.1       # f_cover = 1,1 · верх самой высокой полосы отстройки (запас 10 %)

# Полосы отстройки (решение владельца 03.12.2026, окно с вариантами «Полоса отстройки ±15 %»): ни одна собственная
# частота системы не лежит в полосе ±15 % вокруг 1× и 2× частоты вращения каждого ротора и вокруг 50 и 100 Гц.
# Заменяет прежнее «все частоты ≥ 1,15·f_op» (shell_model.F_MARGIN). Одна точка правды — shell_model: таблица FREQ_BANDS,
# полосы freq_bands, запас band_margin (здесь — без расширения на неопределённость модели: ccx — эталон, unc = 1).

# Тип моды по долям энергии (пороги — допущение; порядок проверки — сверху вниз)
MODE_RULES = dict(rigid=0.75,    # доля энергии движения как жёсткого тела → «двигатель …» (направление — наибольшая доля)
                  hot=0.5,       # доля горячей части → «горячая часть на клетке»
                  rotor=0.5,     # доля ротора → «ротор …» (направление — доля ротора по x, y, z ≥ 0,5)
                  cart=0.5,      # доля обечайки и внутренних деталей картриджа → «картридж …» (по гармоникам кольца)
                  beams=0.4,     # доля стоек и пальцев → «стойки и пальцы (местная)»
                  case=0.5,      # доля корпуса (стенка + обечайка + внутренние детали + бобышки) → по гармоникам кольца
                  harm=0.5)      # доля гармоники на кольце наибольшей энергии
GROUPS = ("стенка", "обечайка", "ротор", "горячая часть", "балки", "внутренние детали", "бобышки опор")
CASE_GROUPS = ("стенка", "обечайка", "внутренние детали", "бобышки опор")
PHYS_BEAMS = ("STRUT_F", "STRUT_R", "FINGER")
STIFF_BEAMS = ("ROTOR", "SPIDER_HUB", "SPIDER_HOT", "PATCH")


# =========================================================================== частоты: полосы отстройки
def rotor_freqs():
    """частоты вращения роторов, Гц (KV-3 — один ротор: f_op = n/60) — shell_model.rotor_freqs"""
    return SM.rotor_freqs()


def freq_bands_table():
    """(таблица, откуда): одна точка правды — shell_model.FREQ_BANDS"""
    return SM.FREQ_BANDS, "shell_model.FREQ_BANDS"


def bands_for(f_rotors=None, table=None):
    """полосы [lo, hi] вокруг центров (shell_model.freq_bands, без расширения на неопределённость модели)"""
    return SM.freq_bands(f_rotors, unc=1.0, table=table)


def cover_target_Hz(f_rotors=None, table=None):
    """до какой частоты нужны все моды: F_COVER_FACTOR · верх самой высокой полосы (KV-3: 1,1·1,15·2·f_op ≈ 630 Гц)"""
    return F_COVER_FACTOR * max(b["hi"] for b in bands_for(f_rotors, table))


def band_check(freqs, f_rotors=None, cover_Hz=None, table=None):
    """каждой моде — ближайшая полоса и запас |f/fc − 1| − полуширина (< 0 — мода в полосе); итог: ok, нарушение
    или неполное покрытие (верх какой-то полосы выше cover_Hz — моды выше покрытия не найдены, полоса не проверена)"""
    tab, src = (table, "аргумент") if table else freq_bands_table()
    bands = bands_for(f_rotors, tab)
    rows = [dict(mode=k + 1, f_Hz=round(r["f"], 3), band=r["band"], fc_Hz=round(r["fc"], 3), margin=round(r["margin"], 4), ok=r["ok"])
            for k, r in enumerate(SM.band_margin(freqs, f_rotors, unc=1.0, table=tab))]
    viol = [r for r in rows if not r["ok"]]
    uncovered = [b["name"] for b in bands if cover_Hz is not None and b["hi"] > cover_Hz]
    status = "нарушение" if viol else ("неполное покрытие" if uncovered else "ok")
    worst = min(rows, key=lambda r: r["margin"]) if rows else None
    return dict(status=status, ok=bool(status == "ok"), n_violations=len(viol), violations=viol, worst=worst,
                bands=[dict(name=b["name"], fc_Hz=round(b["fc"], 3), lo_Hz=round(b["lo"], 3), hi_Hz=round(b["hi"], 3),
                            covered=bool(cover_Hz is None or b["hi"] <= cover_Hz), source=b["source"]) for b in bands],
                half_width=bands[0]["half_width"] if bands else None, f_rotors_Hz=list(f_rotors or rotor_freqs()),
                cover_Hz=cover_Hz, uncovered=uncovered, table=src, rows=rows)


# =========================================================================== сетка
def _mat_cards(name, key, Ts, rel_E=1.0, rel_rho=1.0):
    lines = [f"*MATERIAL,NAME={name}", "*ELASTIC"]
    for T in Ts:
        mp = SM.mat_props(key, T)
        lines.append(f"{mp['E'] * rel_E:.6e},{mp['nu']:.4f},{T:.1f}")
    lines.append(f"*DENSITY\n{SM.mat_props(key, 20.0)['rho'] * rel_rho:.4f}")
    lines.append("*EXPANSION,ZERO=20.")
    for T in Ts:
        lines.append(f"{SM.mat_props(key, T)['alpha']:.6e},{T:.1f}")
    return lines


def _rigid_cards(name, key, Ts):
    """жёсткая связь с тепловым расширением материала key (по T): пятно крепления растёт вместе со стенкой"""
    lines = [f"*MATERIAL,NAME={name}", "*ELASTIC", f"{STIFF['E']:.4e},{STIFF['nu']}", f"*DENSITY\n{STIFF['rho']}", "*EXPANSION,ZERO=20."]
    lines += [f"{SM.mat_props(key, T)['alpha']:.6e},{T:.1f}" for T in Ts]
    return lines


def _sleeve(z_wall, nt, th, id0):
    """обечайка картриджа: меридиан — ступенчатая r_req(z) (цилиндры зон и кольцевые ступени на границах), узлы — на
    смещении ±t/2 по нормали меридиана (на углах — по биссектрисе), слой C3D8I. Ряды цилиндров совпадают с рядами
    стенки по z (пружины посадки — между узлами одного ряда)."""
    zs, zones = SM.INP["zs"], SM.INP["zones"]
    dz = float(z_wall[1] - z_wall[0])
    pts = []                                   # (z, r, зона, вид)
    for k in range(len(zones)):
        r, z0, z1 = zones[k]["r_req"], zs[k], zs[k + 1]
        if k > 0:
            rp = zones[k - 1]["r_req"]
            nst = max(1, int(round(abs(r - rp) / dz)))
            for q in range(1, nst):
                pts.append((z0, rp + (r - rp) * q / nst, k, "disk"))
            if abs(r - rp) < 1e-12:
                pts.pop() if pts and abs(pts[-1][0] - z0) < 1e-12 else None
        pts.append((z0, r, k, "cyl"))
        gap = 1.5 * SLEEVE_T                 # ряд у ступени ближе 1,5·t вывернул бы элемент угла (срез ±t/2 по оси)
        pts += [(float(v), r, k, "cyl") for v in z_wall if z0 + gap < v < z1 - gap]
        pts.append((z1, r, k, "cyl"))
    P = np.array([[a, b] for a, b, _, _ in pts])           # (z, r)
    n = len(P)
    seg = np.diff(P, axis=0)
    seg /= np.linalg.norm(seg, axis=1)[:, None]
    nseg = np.stack([-seg[:, 1], seg[:, 0]], 1)             # левая нормаль в (z, r): для цилиндра — +r
    off = np.zeros((n, 2))
    off[0], off[-1] = nseg[0], nseg[-1]
    for i in range(1, n - 1):
        a, b = nseg[i - 1], nseg[i]
        off[i] = (a + b) / max(1.0 + float(a @ b), 1e-6)    # срез под углом (миттер): толщина по обеим сторонам угла — t
    Pin, Pout = P - 0.5 * SLEEVE_T * off, P + 0.5 * SLEEVE_T * off
    nid = id0 + np.arange(n * nt * 2).reshape(n, nt, 2)
    zr = np.stack([Pin, Pout], 1)                            # (n, 2, 2): слой, (z, r)
    X = zr[:, None, :, 1] * np.cos(th)[None, :, None]
    Y = zr[:, None, :, 1] * np.sin(th)[None, :, None]
    Z = np.broadcast_to(zr[:, None, :, 0], (n, nt, 2))
    elems = []
    for i in range(n - 1):
        for j in range(nt):
            jj = (j + 1) % nt
            elems.append([nid[i, j, 0], nid[i, jj, 0], nid[i + 1, jj, 0], nid[i + 1, j, 0],
                          nid[i, j, 1], nid[i, jj, 1], nid[i + 1, jj, 1], nid[i + 1, j, 1]])
    E = np.array(elems, dtype=np.int64)
    zone = np.array([q[2] for q in pts]); kind = np.array([q[3] for q in pts])
    # ряд обечайки для ряда стенки: цилиндр той же зоны на том же z
    row_of = {}
    for iw, v in enumerate(z_wall):
        cand = [i for i in range(n) if kind[i] == "cyl" and abs(P[i, 0] - v) < 1e-9]
        if cand:
            row_of[iw] = cand[0]
    return dict(nid=nid, X=X, Y=Y, Z=Z, E=E, z=P[:, 0], r=P[:, 1], zone=zone, kind=kind, row_of=row_of, n_nodes=n * nt * 2,
                t=SLEEVE_T, mat=SLEEVE_MAT)


def build_model(p, variant, mesh="coarse", canonical=None, cartridge="sleeve"):
    """canonical = dict(R, L, t, E, nu, rho): гладкий цилиндр, торцы — шарнир (u_r = u_θ = 0), без балок и нагрузок.
    cartridge: "sleeve" — у картриджа обечайка и посадка (по умолчанию); "legacy" — как до 03.12.2026 (стойки и пальцы
    к наружной стенке) — для регрессии"""
    cfg = MESH[mesh]
    nz, nt, sub = cfg["nz"], cfg["nt"], cfg["sub"]
    if canonical:
        z = np.linspace(0.0, canonical["L"], nz + 1)
        r_i = np.full(nz + 1, canonical["R"] - canonical["t"] / 2)
        r_o = np.full(nz + 1, canonical["R"] + canonical["t"] / 2)
        core = np.zeros(nz + 1); ts = np.full(nz + 1, canonical["t"] / 3)
        H = np.zeros((nz + 1, nt)); geo = None
    else:
        geo = SM.evaluate_params(p, variant, with_geom=True)
        geo["variant"] = variant
        prof = geo["prof"]
        z = np.linspace(0.0, prof["z"][-1], nz + 1)
        r_i = np.interp(z, prof["z"], prof["r_i"]); r_o = np.interp(z, prof["z"], prof["r_o"])
        core = np.interp(z, prof["z"], prof["core"])
        t = r_o - r_i
        ts = np.where(core > 0.5, np.minimum(p["skin"], t / 2.5), t / 3.0)
        hf = SG.heightfield(p, variant, (sub * nz + 1, sub * nt), geo)
        Hf = hf["h"]
        # усреднение рельефа по окну ячейки (масса рёбер сохраняется на грубой сетке)
        H = np.zeros((nz + 1, nt))
        for i in range(nz + 1):
            i0, i1 = max(0, sub * i - sub // 2), min(Hf.shape[0], sub * i + sub // 2 + 1)
            blk = Hf[i0:i1]
            cols = [(sub * j + d) % Hf.shape[1] for j in range(nt) for d in range(-(sub // 2), sub // 2 + 1)]
            H[i] = blk[:, cols].reshape(blk.shape[0], nt, -1).mean(axis=(0, 2))
    th = np.linspace(0.0, 2 * math.pi, nt, endpoint=False)
    nl = 4
    # радиусы слоёв узлов: (nz+1, nt, nl+1)
    R = np.zeros((nz + 1, nt, nl + 1))
    R[..., 0] = r_i[:, None]; R[..., 1] = (r_i + ts)[:, None]; R[..., 2] = (r_o - ts)[:, None]; R[..., 3] = r_o[:, None]
    R[..., 4] = r_o[:, None] + np.maximum(H, 5e-4)
    nid = np.arange((nz + 1) * nt * (nl + 1)).reshape(nz + 1, nt, nl + 1) + 1
    X = R * np.cos(th)[None, :, None]; Y = R * np.sin(th)[None, :, None]; Z = np.broadcast_to(z[:, None, None], R.shape)
    elems, emat = [], []
    zc = 0.5 * (z[:-1] + z[1:])
    corec = np.interp(zc, z, core)
    for i in range(nz):
        for j in range(nt):
            jj = (j + 1) % nt
            for k in range(nl):
                if k == 3 and 0.25 * (H[i, j] + H[i, jj] + H[i + 1, j] + H[i + 1, jj]) < 1e-3:
                    continue
                n = [nid[i, j, k], nid[i, jj, k], nid[i + 1, jj, k], nid[i + 1, j, k],
                     nid[i, j, k + 1], nid[i, jj, k + 1], nid[i + 1, jj, k + 1], nid[i + 1, j, k + 1]]
                elems.append(n)
                emat.append("CORE" if (k == 1 and corec[i] > 0.5) else "WALL")
    E = np.array(elems)
    used = np.unique(E)
    if cartridge not in ("sleeve", "legacy"):
        raise ValueError(f"cartridge: sleeve | legacy, не {cartridge!r}")
    sl = _sleeve(z, nt, th, int(nid.max()) + 1) if (variant == "картридж" and cartridge == "sleeve" and not canonical) else None
    nmax = int(nid.max()) + (sl["n_nodes"] if sl else 0)
    model = dict(z=z, th=th, nid=nid, X=X, Y=Y, Z=Z, E=E, emat=emat, used=used, nz=nz, nt=nt, nl=nl, r_i=r_i, r_o=r_o, geo=geo,
                 H=H, core=core, canonical=canonical, p=p, variant=variant, sleeve=sl, nmax=nmax,
                 cartridge=("sleeve" if sl else ("legacy" if variant == "картридж" else None)))
    return model


def _dof_lines(target, hold):
    """«xyz» → строки *BOUNDARY «target,первая,последняя» (подряд идущие направления — одной строкой)"""
    d = sorted({"xyz".index(c) + 1 for c in hold})
    out, s = [], 0
    while s < len(d):
        e = s
        while e + 1 < len(d) and d[e + 1] == d[e] + 1:
            e += 1
        out.append(f"{target},{d[s]},{d[e]}"); s = e + 1
    return out


def _bc_lines(name, hold):
    """«xyz» → строки *BOUNDARY для набора N<name>"""
    return _dof_lines(f"N{name}", hold)


def _support_lines(asm, hold, rot=True):
    """строки *BOUNDARY опор по словарю {пятно: «xyz»}: защемлённое пятно — все его узлы; цапфа-шарнир (pad_bc = pin) —
    опорный узел *RIGID BODY, а у узла поворотов (rot=True) заперты повороты вокруг y и z (вокруг оси цапфы x — свободен)"""
    out = []
    for name in ("MA", "MB", "MR"):
        h = hold.get(name, "")
        if name in asm.get("pin", {}):
            ref, rnode = asm["pin"][name]
            out += _dof_lines(str(ref), h) if h else []
            if rot:
                out.append(f"{rnode},2,3")
        elif h:
            out += _bc_lines(name, h)
    return out


def hold_step1(asm, hot_fit):
    """что держат опоры в шаге 1: вся схема или (hot_fit) схема без связей, запирающих тепловой рост (THERMAL_LOCK)"""
    full = dict(asm["mount_hold"])
    if not hot_fit:
        return full
    lock = THERMAL_LOCK.get(asm["mounts"], {})
    return {k: "".join(c for c in v if c not in lock.get(k, "")) for k, v in full.items()}


def assemble(model, mounts=None, extra_masses=True, pad_bc=None):
    """все узлы, элементы, наборы, массы, опоры и нагрузки модели — без записи файла (write_inp форматирует).
    pad_bc — условие на колодках цапф MA, MB: clamp (защемлены, по умолчанию) или pin (шарнир вокруг оси x)"""
    mounts = MOUNTS_DEFAULT if mounts is None else mounts
    pad_bc = PAD_BC_DEFAULT if pad_bc is None else pad_bc
    if mounts not in MOUNT_SCHEMES:
        raise KeyError(f"схема опор {mounts!r}: допустимы {sorted(MOUNT_SCHEMES)}")
    if pad_bc not in PAD_BCS:
        raise KeyError(f"условие на колодке {pad_bc!r}: допустимы {list(PAD_BCS)}")
    p, geo = model["p"], model["geo"]
    z, th, nid, nz, nt = model["z"], model["th"], model["nid"], model["nz"], model["nt"]
    X, Y, Z = model["X"], model["Y"], model["Z"]
    sl = model["sleeve"]
    nmax = model["nmax"]
    extra = []                      # (id, x, y, z, T)
    nxt = [nmax + 1]

    def new_node(x, y, zz, T):
        k = nxt[0]; nxt[0] += 1
        extra.append((k, x, y, zz, T)); return k
    patch_beams = []                # (a, b, W|S) жёсткие балки от узла крепления к узлам пятна на стенке (W) или обечайке (S)

    def attach(iz, it, dz_n, dt_n, T):
        """узел крепления балки к стенке: пятно (2·dz_n+1)×(2·dt_n+1) узлов внутренней поверхности и столбец по толщине —
        как корень стойки со скруглением; точечное крепление к узлу объёмной сетки давало бы ложную местную податливость"""
        P = np.array([X[iz, it, 0], Y[iz, it, 0], Z[iz, it, 0]])
        P = P - 0.006 * np.array([P[0], P[1], 0.0]) / max(math.hypot(P[0], P[1]), 1e-9)   # на 6 мм внутрь: балки пятна — ненулевой длины
        tipn = new_node(*P, T)
        for di in range(-dz_n, dz_n + 1):
            for dj in range(-dt_n, dt_n + 1):
                i2, j2 = min(max(iz + di, 0), nz), (it + dj) % nt
                patch_beams.append((tipn, int(nid[i2, j2, 0]), "W"))
        for kk in (1, 2, 3):
            patch_beams.append((tipn, int(nid[iz, it, kk]), "W"))
        return tipn, P

    def attach_sleeve(iz, it, dz_n, dt_n):
        """крепление к обечайке: конец балки — узел внутренней поверхности обечайки в ряду стенки iz; жёсткое пятно —
        к соседним узлам того же цилиндра и узлу наружной поверхности"""
        row = sl["row_of"][iz]
        same = np.flatnonzero((sl["zone"] == sl["zone"][row]) & (sl["kind"] == "cyl"))
        lo, hi = int(same.min()), int(same.max())
        sn = sl["nid"]
        tip = int(sn[row, it, 0])
        seen = set()
        for di in range(-dz_n, dz_n + 1):
            for dj in range(-dt_n, dt_n + 1):
                r2, j2 = min(max(row + di, lo), hi), (it + dj) % nt
                if (r2, j2) != (row, it) and (r2, j2) not in seen:
                    seen.add((r2, j2)); patch_beams.append((tip, int(sn[r2, j2, 0]), "S"))
        patch_beams.append((tip, int(sn[row, it, 1]), "S"))
        return tip, np.array([sl["X"][row, it, 0], sl["Y"][row, it, 0], sl["Z"][row, it, 0]])
    beams = dict(STRUT_F=[], STRUT_R=[], FINGER=[], SPIDER_HUB=[], SPIDER_HOT=[], ROTOR=[])
    masses = []                     # (ELSET, [узлы], масса узла, группа)
    springs = []                    # (ELSET, a, b, dof, k)
    sections = {}
    temps = {}
    can = model["canonical"]
    pads, rotor_nodes, hub_nodes, hot_node = {}, [], [], None
    pin = {}                        # {цапфа: (опорный узел, узел поворотов)} при pad_bc = pin
    shell_mat = geo["mat"] if geo else None
    if not can:
        on_sleeve = sl is not None
        # ------------------------------------------------ пятна опор (наружный слой стенки, круг 0,06 м)
        for name, (zm, sm, _, _), thm in zip(("MA", "MB", "MR"), geo["mounts"], geo["minfo"]["th"]):
            sel = []
            for i in range(nz + 1):
                if abs(z[i] - zm) > 0.06:
                    continue
                for j in range(nt):
                    ds = ((th[j] - thm + math.pi) % (2 * math.pi) - math.pi) * model["r_o"][i]
                    if math.hypot(z[i] - zm, ds) <= 0.06:
                        sel.append(int(nid[i, j, 3]))
            pads[name] = sel
        # ------------------------------------------------ цапфы-шарниры: опорный узел и узел поворотов в центре пятна
        if pad_bc == "pin":
            Xr, Yr, Zr = X.ravel(), Y.ravel(), np.asarray(Z).ravel()
            for name in PIN_PADS:
                ix = np.asarray(pads[name], dtype=np.int64) - 1
                c = (float(Xr[ix].mean()), float(Yr[ix].mean()), float(Zr[ix].mean()))
                Tc = float(SM.T_wall(np.array([c[2]]))[0])
                pin[name] = (new_node(*c, Tc), new_node(*c, Tc))
        # ------------------------------------------------ рамы подшипников
        hubs = {}
        for front in (True, False):
            pre = "f_" if front else "r_"
            zc = SM.INP["z_fb"] if front else SM.INP["z_rb"]
            iz = int(np.argmin(np.abs(z - zc)))
            T_hub = SM.T_HUB[0] if front else SM.T_HUB[1]
            T_st = SM.INP["zones"][0]["T"] if front else SM.T_STRUT_REAR
            hub = new_node(0.0, 0.0, z[iz], T_hub)
            hubs[front] = hub
            N = p[pre + "n"]
            fr = geo["frames"]["front" if front else "rear"]
            chord, tc = p[pre + "chord"], p[pre + "tc"]
            for jj in range(N):
                tcj = (fr["t_service"] / chord) if jj == 0 else tc
                t = tcj * chord
                A = 0.685 * chord * t; I = 0.0393 * chord * t ** 3
                h_eq = math.sqrt(12 * I / A); b_eq = A / h_eq
                thj = 2 * math.pi * jj / N - math.pi / 2
                it = int(np.round((thj % (2 * math.pi)) / (2 * math.pi) * nt)) % nt
                dzc = float(z[1] - z[0])
                dz_n = max(1, int(round(0.5 * chord / dzc)))
                tip, tipxyz = attach_sleeve(iz, it, dz_n, 1) if on_sleeve else attach(iz, it, dz_n, 1, T_st)
                er = np.array([math.cos(thj), math.sin(thj), 0.0]); et = np.array([-math.sin(thj), math.cos(thj), 0.0])
                L0 = float(np.hypot(tipxyz[0], tipxyz[1])) - SM.R_HUB
                lean = math.tan(math.radians(p[pre + "lean"])) * L0
                cone = math.tan(math.radians(p[pre + "cone"])) * L0 * (1 if front else -1)
                root = er * SM.R_HUB - et * lean + np.array([0.0, 0.0, z[iz] - cone])
                rn = new_node(*root, T_hub)
                beams["SPIDER_HUB"].append((hub, rn))
                prev = rn
                for q in (1, 2, 3):
                    s = q / 4
                    bw = p[pre + "bow"] * L0 * 4 * s * (1 - s)
                    P = root + s * (tipxyz - root) + et * bw
                    m_ = new_node(*P, T_st)
                    beams["STRUT_F" if front else "STRUT_R"].append((prev, m_, jj))
                    prev = m_
                beams["STRUT_F" if front else "STRUT_R"].append((prev, tip, jj))
                sections[("F" if front else "R", jj)] = (h_eq, b_eq, et, A)
        hub_nodes = [hubs[True], hubs[False]]
        # ------------------------------------------------ ротор: жёсткая балка, массы ±L/√12 от центра масс
        zcg, d = SM.INP["rotor_cg"], SM.INP["rotor_L"] / math.sqrt(12.0)
        nA = new_node(0.0, 0.0, zcg - d, 20.0); nB = new_node(0.0, 0.0, zcg + d, 20.0)
        beams["ROTOR"] += [(hubs[True], nA), (nA, nB), (nB, hubs[False])]
        rotor_nodes = [nA, nB]
        masses.append(("M_ROT", [nA, nB], 0.5 * SM.INP["m_rotor"], "ротор"))
        # ------------------------------------------------ горячая часть на клетке
        z0 = SM.INP["zones"][4]["z0"]
        span = p["hf_span"]
        r_hot = SM.INP["r_hot"]
        iz1 = int(np.argmin(np.abs(z - (z0 + span))))
        T_case = float(SM.T_wall(z[iz1]))
        mp_c = SM.mat_props(SLEEVE_MAT if on_sleeve else shell_mat, T_case)
        # «паук» горячей части нагрет так, чтобы его кольцо ушло от корпуса (обечайки) на dr_hot (рассогласование print_review)
        T_hs = 20.0 + (SM.INP["dr_hot"] + mp_c["alpha"] * (T_case - 20.0) * r_hot) / (STIFF["alpha"] * r_hot)
        nh = new_node(0.0, 0.0, 0.5 * (z0 + z[-1]), T_hs)
        hot_node = nh
        masses.append(("M_HOT", [nh], SM.INP["m_hot"], "горячая часть"))
        N = p["hf_n"]
        sweep = math.sqrt(max(p["hf_shape"] ** 2 - 1.0, 0.0)) * span / r_hot
        for jj in range(N):
            th0 = 2 * math.pi * jj / N
            th1 = th0 + sweep
            it = int(np.round((th1 % (2 * math.pi)) / (2 * math.pi) * nt)) % nt
            rn = new_node(r_hot * math.cos(th0), r_hot * math.sin(th0), z0, T_hs)
            beams["SPIDER_HOT"].append((nh, rn))
            prev = rn
            tip, tipxyz = attach_sleeve(iz1, it, 1, 0) if on_sleeve else attach(iz1, it, 1, 0, T_case)
            rt = float(np.hypot(tipxyz[0], tipxyz[1]))
            for q in (1, 2, 3):
                s = q / 4
                a = th0 + sweep * s
                rr = r_hot + (rt - r_hot) * s
                m_ = new_node(rr * math.cos(a), rr * math.sin(a), z0 + span * s, 600.0)
                beams["FINGER"].append((prev, m_, jj)); prev = m_
            beams["FINGER"].append((prev, tip, jj))
        # ------------------------------------------------ массы быстрой модели: внутренние детали зон 1–2 и бобышки опор
        if extra_masses:
            zz1, zz2 = SM.INP["zones"][1]["z0"], SM.INP["zones"][2]["z1"]
            if on_sleeve:
                rows = [i for i in range(len(sl["z"])) if sl["kind"][i] == "cyl" and sl["zone"][i] in (1, 2)]
                ring = sorted({int(sl["nid"][i, j, 0]) for i in rows for j in range(nt)})
            else:
                ring = [int(nid[i, j, 0]) for i in range(nz + 1) if zz1 <= z[i] <= zz2 for j in range(nt)]
            masses.append(("M_INT", ring, SM.M_INTERNAL / len(ring), "внутренние детали"))
            for name in ("MA", "MB", "MR"):
                masses.append((f"M_{name}", pads[name], (M_MOUNTS / 3.0) / len(pads[name]), "бобышки опор"))
        # ------------------------------------------------ посадка картриджа: пружины между обечайкой и стенкой
        if on_sleeve:
            iz_f = int(np.argmin(np.abs(z - SM.INP["z_fb"]))); iz_r = int(np.argmin(np.abs(z - SM.INP["z_rb"])))
            k1 = SM.K_SPIGOT / nt            # x и y у каждой пары: поперечная жёсткость плоскости Σk = K_SPIGOT
            iz_ax = iz_f if p.get("extract", "вперёд") == "вперёд" else iz_r   # фланец — со стороны выемки: держит ось
            for iz_ in (iz_f, iz_r, iz1):
                row = sl["row_of"][iz_]
                for j in range(nt):
                    a, b = int(sl["nid"][row, j, 1]), int(nid[iz_, j, 0])
                    springs.append(("SP_X", a, b, 1, k1)); springs.append(("SP_Y", a, b, 2, k1))
                    if iz_ == iz_ax:
                        springs.append(("SP_Z", a, b, 3, k1))
        # ------------------------------------------------ температура стенки и обечайки
        Tz = SM.T_wall(z)
        used = set(model["used"].tolist())
        for i in range(nz + 1):
            for n in nid[i].ravel():
                if int(n) in used:
                    temps[int(n)] = float(Tz[i])
        if on_sleeve:
            Ts_ = SM.T_wall(sl["Z"][:, 0, :])
            for i in range(sl["nid"].shape[0]):
                for j in range(nt):
                    for k in (0, 1):
                        temps[int(sl["nid"][i, j, k])] = float(Ts_[i, k])
    for (k, x, y, zz, T) in extra:
        temps[k] = T
    return dict(extra=extra, patch_beams=patch_beams, beams=beams, sections=sections, masses=masses, springs=springs, temps=temps,
                pads=pads, rotor_nodes=rotor_nodes, hub_nodes=hub_nodes, hot_node=hot_node, mounts=mounts,
                mount_hold=dict(MOUNT_SCHEMES[mounts]), extra_masses=bool(extra_masses and not can), nmax=nmax,
                shell_mat=shell_mat, pad_bc=(None if can else pad_bc), pin=pin)


def write_inp(model, path, asm=None, n_modes=12, f_cover=None, statics=True, perturbation=False, mounts=None, extra_masses=True,
              hot_fit=None, static_E=None, static_z=True, step1_loads="all", pad_bc=None):
    """вход ccx. asm — из assemble (иначе собирается здесь с mounts, extra_masses, pad_bc). Возврат — сведения для разбора.
    hot_fit — связи THERMAL_LOCK схемы свободны в шаге 1 (шпонка подогнана по горячему), закреплены в шагах 2–5; None —
    HOT_FIT_DEFAULT (решение владельца 04.12.2026: рабочая постановка), False — запертый рост (чувствительность);
    static_E — основа E шагов жёсткости: cold (20 °C, нагрузки и температура шага 1 сняты — как шаг частот без
    PERTURBATION; по умолчанию) или hot (T и нагрузки шага 1 остаются, перемещения шага 1 вычитаются; по умолчанию при
    perturbation); static_z — шаг силы по оси z на ротор (осевая жёсткость); step1_loads — all | thermal (только нагрев)."""
    asm = asm or assemble(model, mounts=mounts, extra_masses=extra_masses, pad_bc=pad_bc)
    hot_fit = HOT_FIT_DEFAULT if hot_fit is None else bool(hot_fit)
    static_E = ("hot" if perturbation else "cold") if static_E is None else static_E
    if static_E not in STATIC_E:
        raise ValueError(f"static_E: {STATIC_E}, не {static_E!r}")
    if step1_loads not in ("all", "thermal"):
        raise ValueError(f"step1_loads: all | thermal, не {step1_loads!r}")
    p, geo = model["p"], model["geo"]
    z, nid, nz, nt = model["z"], model["nid"], model["nz"], model["nt"]
    X, Y, Z = model["X"], model["Y"], model["Z"]
    sl = model["sleeve"]
    can = model["canonical"]
    nmax = asm["nmax"]
    extra = asm["extra"]
    L = []
    L.append("*HEADING\nevo/shell: проверка элиты (CalculiX)")
    L.append("*NODE, NSET=NALL")
    used = set(model["used"].tolist())
    flat = nid.ravel()
    for n, x, y, zz in zip(flat, X.ravel(), Y.ravel(), Z.ravel()):
        if n in used:
            L.append(f"{n},{x:.6e},{y:.6e},{zz:.6e}")
    if sl:
        for n, x, y, zz in zip(sl["nid"].ravel(), sl["X"].ravel(), sl["Y"].ravel(), np.asarray(sl["Z"]).ravel()):
            L.append(f"{n},{x:.6e},{y:.6e},{zz:.6e}")
    for (k, x, y, zz, T) in extra:
        L.append(f"{k},{x:.6e},{y:.6e},{zz:.6e}")
    # ------------------------------------------------ элементы
    E = model["E"]
    ew, ec = [], []
    for k, (n, m) in enumerate(zip(E, model["emat"])):
        (ec if m == "CORE" else ew).append((k + 1, n))
    ne = len(E)
    if ew:
        L.append("*ELEMENT, TYPE=C3D8I, ELSET=EWALL")
        L += [f"{k}," + ",".join(str(int(v)) for v in n) for k, n in ew]
    if ec:
        L.append("*ELEMENT, TYPE=C3D8I, ELSET=ECORE")
        L += [f"{k}," + ",".join(str(int(v)) for v in n) for k, n in ec]
    eid = ne + 1
    es = []
    if sl:
        L.append("*ELEMENT, TYPE=C3D8I, ELSET=ESLEEVE")
        for n in sl["E"]:
            es.append((eid, n)); L.append(f"{eid}," + ",".join(str(int(v)) for v in n)); eid += 1
    beam_sets, elem_group = {}, {}
    for name, lst in asm["beams"].items():
        for item in lst:
            a, b = item[0], item[1]
            key = name if name in ("SPIDER_HUB", "SPIDER_HOT", "ROTOR") else f"{name}_{item[2]}"
            beam_sets.setdefault(key, []).append((eid, a, b))
            elem_group[eid] = name
            eid += 1
    for key, lst in beam_sets.items():
        L.append(f"*ELEMENT, TYPE=B31, ELSET=B_{key}")
        L += [f"{e},{a},{b}" for e, a, b in lst]
    patch_ids = []
    xyz = {int(n): (x, y, zz) for n, x, y, zz in zip(flat, X.ravel(), Y.ravel(), Z.ravel())}
    if sl:
        xyz.update({int(n): (x, y, zz) for n, x, y, zz in zip(sl["nid"].ravel(), sl["X"].ravel(), sl["Y"].ravel(),
                                                                 np.asarray(sl["Z"]).ravel())})
    xyz.update({k: (x, y, zz) for (k, x, y, zz, T) in extra})
    for (a, b, surf) in asm["patch_beams"]:
        L.append(f"*ELEMENT, TYPE=B31, ELSET=P{eid}\n{eid},{a},{b}")
        patch_ids.append((eid, a, b, surf)); elem_group[eid] = "PATCH"; eid += 1
    last_struct = eid - 1
    mass_sets = []
    for (es_name, nodes, m_each, grp) in asm["masses"]:
        L.append(f"*ELEMENT, TYPE=MASS, ELSET={es_name}")
        ids = []
        for n in nodes:
            L.append(f"{eid},{n}"); ids.append(eid); eid += 1
        mass_sets.append((es_name, m_each, grp, ids))
    sp_sets = {}
    for (es_name, a, b, dof, k) in asm["springs"]:
        sp_sets.setdefault(es_name, (dof, k, []))[2].append((eid, a, b)); eid += 1
    for es_name, (dof, k, lst) in sp_sets.items():
        L.append(f"*ELEMENT, TYPE=SPRING2, ELSET={es_name}")
        L += [f"{e},{a},{b}" for e, a, b in lst]
    # ------------------------------------------------ материалы и сечения
    Ts = [20.0, 200.0, 400.0, 600.0]
    if can:
        L.append(f"*MATERIAL,NAME=WALL\n*ELASTIC\n{can['E']:.6e},{can['nu']}\n*DENSITY\n{can['rho']}\n*EXPANSION,ZERO=20.\n1e-5")
    else:
        shell_mat = asm["shell_mat"]
        L += _mat_cards("WALL", shell_mat, Ts)
        Er, _ = SM.lattice_rel(float(np.mean(geo["prof"]["rho"])))
        L += _mat_cards("CORE", shell_mat, Ts, Er, float(np.mean(geo["prof"]["rho"])))
        L += _mat_cards("STRUTF", "ti64" if p["route"] != "литьё" else shell_mat, Ts)
        L += _mat_cards("STRUTR", "in718p", Ts + [800.0])
        L += _mat_cards("FINGER", "in718p", Ts + [800.0])
        if sl:
            L += _mat_cards("SLEEVE", SLEEVE_MAT, Ts)
        for nm, sd in (("STIFF", STIFF), ("STIFF0", STIFF0)):
            L.append(f"*MATERIAL,NAME={nm}\n*ELASTIC\n{sd['E']:.4e},{sd['nu']}\n*DENSITY\n{sd['rho']}\n*EXPANSION,ZERO=20.\n{sd['alpha']:.4e}")
        L += _rigid_cards("PATCHW", shell_mat, Ts)
        if sl:
            L += _rigid_cards("PATCHS", SLEEVE_MAT, Ts)
    if ew:
        L.append("*SOLID SECTION, ELSET=EWALL, MATERIAL=WALL")
    if ec:
        L.append("*SOLID SECTION, ELSET=ECORE, MATERIAL=CORE")
    if es:
        L.append("*SOLID SECTION, ELSET=ESLEEVE, MATERIAL=SLEEVE")
    beam_area = {}
    for key, lst in beam_sets.items():
        if key in ("SPIDER_HUB", "SPIDER_HOT"):
            mat = RIGID_MAT[key]
            L.append(f"*BEAM SECTION, ELSET=B_{key}, MATERIAL={mat}, SECTION=RECT\n0.06,0.06\n0.,0.,1.")
            area, rho = 0.06 * 0.06, STIFF["rho"]
        elif key == "ROTOR":
            L.append(f"*BEAM SECTION, ELSET=B_{key}, MATERIAL={RIGID_MAT['ROTOR']}, SECTION=RECT\n0.20,0.20\n1.,0.,0.")
            area, rho = 0.2 * 0.2, STIFF["rho"]
        elif key.startswith("STRUT"):
            fr = "F" if key.startswith("STRUT_F") else "R"
            jj = int(key.split("_")[-1])
            h_eq, b_eq, et, _A = asm["sections"][(fr, jj)]
            L.append(f"*BEAM SECTION, ELSET=B_{key}, MATERIAL={'STRUTF' if fr == 'F' else 'STRUTR'}, SECTION=RECT\n{h_eq:.5e},{b_eq:.5e}\n"
                     f"{et[0]:.5f},{et[1]:.5f},{et[2]:.5f}")
            area = h_eq * b_eq
            rho = SM.mat_props(("ti64" if p["route"] != "литьё" else asm["shell_mat"]) if fr == "F" else "in718p", 20.0)["rho"]
        elif key.startswith("FINGER"):
            jj = int(key.split("_")[-1])
            a = 2 * math.pi * jj / p["hf_n"]
            L.append(f"*BEAM SECTION, ELSET=B_{key}, MATERIAL=FINGER, SECTION=RECT\n{p['hf_t']:.5e},{p['hf_b']:.5e}\n"
                     f"{math.cos(a):.5f},{math.sin(a):.5f},0.")
            area, rho = p["hf_t"] * p["hf_b"], SM.mat_props("in718p", 20.0)["rho"]
        for (e_, a_, b_) in lst:
            beam_area[e_] = (area, rho, a_, b_)
    for (e_, a, b, surf) in patch_ids:
        d = np.array(xyz[b]) - np.array(xyz[a]); d /= (np.linalg.norm(d) + 1e-30)
        ref = np.array([0.0, 0.0, 1.0]) if abs(d[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        n1 = np.cross(d, ref); n1 /= np.linalg.norm(n1)
        L.append(f"*BEAM SECTION, ELSET=P{e_}, MATERIAL={'PATCHS' if surf == 'S' else 'PATCHW'}, SECTION=RECT\n0.012,0.012\n"
                 f"{n1[0]:.5f},{n1[1]:.5f},{n1[2]:.5f}")
        beam_area[e_] = (0.012 * 0.012, STIFF["rho"], a, b)
    for (es_name, m_each, grp, ids) in mass_sets:
        L.append(f"*MASS, ELSET={es_name}\n{m_each:.6f}")
    for es_name, (dof, k, lst) in sp_sets.items():
        L.append(f"*SPRING, ELSET={es_name}\n{dof},{dof}\n{k:.6e}")
    # ------------------------------------------------ наборы и опоры
    L.append(f"*ELSET, ELSET=EMASS, GENERATE\n1,{last_struct},1")
    pads = asm["pads"]
    pin = asm.get("pin", {})
    lock = THERMAL_LOCK.get(asm["mounts"], {}) if (hot_fit and not can) else {}
    lock = {k: v for k, v in lock.items() if v}
    rf_sets = []
    wall_rows = wall_probe_rows(model) if not can else {}
    ends = {int(a) for (a, b, _s) in asm["patch_beams"]} | {int(b) for (a, b, _s) in asm["patch_beams"]}
    pad_knots = {name: len(set(map(int, pads.get(name, []))) & ends) for name in ("MA", "MB", "MR")} if not can else {}
    if can:
        ends = [int(n) for n in np.concatenate([nid[0].ravel(), nid[-1].ravel()]) if n in used]
        L.append("*NSET, NSET=NENDS"); L += _chunks(ends)
        L.append("*TRANSFORM, NSET=NENDS, TYPE=C\n0.,0.,0.,0.,0.,1.")
        L.append("*BOUNDARY\nNENDS,1,2")
        mid = [int(v) for v in nid[nz // 2, :, 0]]        # кольцо посередине: осевое смещение (жёсткое смещение вдоль оси)
        L.append("*NSET, NSET=NMID"); L += _chunks(mid)
        L.append("*BOUNDARY\nNMID,3,3")
    else:
        for name in ("MA", "MB", "MR"):
            L.append(f"*NSET, NSET=N{name}"); L += _chunks(pads[name])
            if name in pin:
                L.append(f"*NSET, NSET=Q{name}\n{pin[name][0]}")
                L.append(f"*RIGID BODY, NSET=N{name}, REF NODE={pin[name][0]}, ROT NODE={pin[name][1]}")
            rf_sets.append((name, f"Q{name}" if name in pin else f"N{name}"))
        L.append("*BOUNDARY")
        L += _support_lines(asm, hold_step1(asm, bool(lock)))
        nrot = asm["hub_nodes"][:1] + asm["rotor_nodes"] + asm["hub_nodes"][1:] + [asm["hot_node"]]
        L.append("*NSET, NSET=NROT"); L += _chunks(nrot)
        nbm = [k for (k, *_r) in extra]
        L.append("*NSET, NSET=NBM"); L += _chunks(nbm)
        L.append("*NSET, NSET=NWZ"); L += _chunks(sorted({n for row in wall_rows.values() for n in row}))
    if not can:
        L.append("*INITIAL CONDITIONS, TYPE=TEMPERATURE\nNALL,20.")
    temps = asm["temps"]
    # ------------------------------------------------ шаг 1: давление, осевые силы, температура
    loads_rings = []
    if not can:
        L.append("*STEP\n*STATIC")
        L.append("*TEMPERATURE")
        L += [f"{n},{T:.2f}" for n, T in sorted(temps.items())]
        if step1_loads == "all":
            L.append("*DLOAD")
            zones = SM.INP["zones"]
            Zr = np.asarray(Z).ravel()
            inner = (E[:, 0] - 1) % (model["nl"] + 1) == 0           # внутренняя грань — S1 у элементов слоя 0
            zc_ = 0.25 * (Zr[E[:, 0] - 1] + Zr[E[:, 1] - 1] + Zr[E[:, 2] - 1] + Zr[E[:, 3] - 1])
            zi = SM._zone_of(zc_)
            for k in np.flatnonzero(inner):
                pg = zones[int(zi[k])]["p_g"]
                if pg > 0:
                    L.append(f"{k + 1},P1,{pg:.4e}")
            L.append("*CLOAD")
            bnds = [(zones[1]["z0"], zones[0]["p_g"], zones[1]["p_g"]), (zones[2]["z0"], zones[1]["p_g"], zones[2]["p_g"]),
                    (zones[3]["z0"], zones[2]["p_g"], zones[3]["p_g"]), (zones[4]["z0"], zones[3]["p_g"], zones[4]["p_g"]),
                    (z[-1], zones[4]["p_g"], 0.0)]
            for zb, pl, pr in bnds:
                F = (pl - pr) * math.pi * float(np.interp(zb, z, model["r_i"])) ** 2
                if abs(F) < 1.0:
                    continue
                i = int(np.argmin(np.abs(z - zb)))
                ring = [int(nid[i, j, 0]) for j in range(nt)]
                loads_rings.append(i)
                for n in ring:
                    L.append(f"{n},3,{F / nt:.5e}")
        L.append("*NODE PRINT, NSET=NROT\nU\n*NODE PRINT, NSET=NWZ\nU")
        for name in ("MA", "MB", "MR"):                         # смещения пятен опор шага 1 (рост корпуса, подгонка шпонки)
            L.append(f"*NODE PRINT, NSET=N{name}\nU")
        for _name, st in rf_sets:                               # реакции опор шага 1 (итог по пятну)
            L.append(f"*NODE PRINT, NSET={st}, TOTALS=ONLY\nRF")
        L.append("*EL PRINT, ELSET=EMASS, TOTALS=ONLY\nEMAS")
        L.append("*NODE FILE\nU\n*EL FILE\nS\n*END STEP")
    # ------------------------------------------------ шаг 2: частоты (до f_cover; ccx вернёт не больше n_modes)
    card = f"{int(n_modes)},0.,{f_cover:.4f}" if f_cover else f"{int(n_modes)}"
    L.append("*STEP, PERTURBATION" if (perturbation and not can) else "*STEP")
    L.append(f"*FREQUENCY\n{card}")
    if lock:                                                    # связи, свободные в шаге 1, в работе держат
        L.append("*BOUNDARY"); L += _support_lines(asm, lock, rot=False)
    L.append("*NODE FILE\nU")
    if not can:
        L.append("*EL FILE, FREQUENCY=0\nS\n*NODE PRINT, NSET=NBM\nU\n*EL PRINT, ELSET=EMASS, FREQUENCY=0\nEMAS")
    L.append("*END STEP")
    # ------------------------------------------------ шаги 3–5: сила по x, y (и z) на массы ротора → k_x, k_y, k_z
    comps = ()
    if statics and not can:
        nA, nB = asm["rotor_nodes"]
        comps = (1, 2, 3) if static_z else (1, 2)
        for comp in comps:
            fv = [0.0, 0.0, 0.0]
            fv[comp - 1] = 0.5 * STATIC_F
            L.append("*STEP\n*STATIC")
            if static_E == "cold":
                # холодная основа: опоры заново (вся схема), температура 20 °C, нагрузки шага 1 сняты — отклик только на F
                L.append("*BOUNDARY, OP=NEW"); L += _support_lines(asm, asm["mount_hold"])
                L.append("*TEMPERATURE\nNALL,20.")
                L.append("*DLOAD, OP=NEW")
                L.append("*CLOAD, OP=NEW")
                L += [f"{n},{comp},{fv[comp - 1]:.6e}" for n in (nA, nB)]
            else:
                # горячая основа: T и нагрузки шага 1 остаются, связи hot_fit держат смещение шага 1 (FIXED)
                if lock:
                    L.append("*BOUNDARY, FIXED"); L += _support_lines(asm, lock, rot=False)
                L.append("*CLOAD")
                L += [f"{n},{k + 1},{fv[k]:.6e}" for n in (nA, nB) for k in range(3)]
            L.append("*NODE PRINT, NSET=NROT\nU\n*NODE PRINT, NSET=NWZ\nU\n*NODE FILE, FREQUENCY=0\nU\n*EL FILE, FREQUENCY=0\nS\n"
                     "*END STEP")
    with open(path, "w") as f:
        f.write("\n".join(L) + "\n")
    return dict(nmax=nmax, extra=len(extra), elements=int(eid - 1), solids=ne + len(es), solids_wall=ne, solids_sleeve=len(es),
                beams=sum(len(v) for v in beam_sets.values()) + len(patch_ids), masses=[(n, m) for (_s, nodes, m, _g) in asm["masses"]
                                                                                       for n in nodes][:3],
                mass_sets=[(s, m, g, len(ids)) for (s, m, g, ids) in mass_sets], pads=pads, load_rings=loads_rings,
                mass_nodes=list(asm["rotor_nodes"]) + ([asm["hot_node"]] if asm["hot_node"] else []), elem_group=elem_group,
                beam_area=beam_area, last_struct=last_struct, n_modes=int(n_modes), f_cover=f_cover, statics=bool(statics and not can),
                perturbation=bool(perturbation and not can), springs=len(asm["springs"]), static_E=static_E,
                static_comps=[("x", "y", "z")[c - 1] for c in comps], hot_fit=bool(lock), thermal_lock=lock,
                step1_hold=(hold_step1(asm, bool(lock)) if not can else None), step1_loads=step1_loads,
                rf_sets=[name for name, _st in rf_sets], pad_bc=asm.get("pad_bc"), pad_knots=pad_knots, wall_rows=wall_rows)


def wall_probe_rows(model, n_ang=8):
    """узлы внутренней поверхности стенки для печати смещений в шагах жёсткости: n_ang углов в рядах z = 0, сечение цапф,
    задняя опора, клетка, задняя рама, торец — {подпись: [узлы]} (осевой отклик корпуса под силой на ротор)"""
    z, nid, nt = model["z"], model["nid"], model["nt"]
    mi = model["geo"]["minfo"]
    zs = {"торец передний": 0.0, "цапфы": mi["z_side"], "задняя опора": mi["z_rear"],
          "клетка": SM.INP["zones"][4]["z0"] + model["p"]["hf_span"], "задняя рама": SM.INP["z_rb"], "торец задний": float(z[-1])}
    cols = [int(round(k * nt / n_ang)) % nt for k in range(n_ang)]
    return {lab: [int(nid[int(np.argmin(np.abs(z - zz))), j, 0]) for j in cols] for lab, zz in zs.items()}


def _chunks(ids, k=12):
    return [",".join(str(i) for i in ids[s:s + k]) for s in range(0, len(ids), k)]


# =========================================================================== массы узлов
def _hex_jacobian_min(P):
    """P (ne, 8, 3) → наименьший определитель Якоби по узлам и точкам Гаусса (> 0 — элемент не вывернут)"""
    g = 1.0 / math.sqrt(3.0)
    sg = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]], float)
    pts = [sg[i] for i in range(8)] + [np.array([a, b, c]) for a in (-g, g) for b in (-g, g) for c in (-g, g)]
    out = np.full(P.shape[0], np.inf)
    for xi in pts:
        f = 1.0 + sg * xi
        dN = np.stack([sg[:, 0] * f[:, 1] * f[:, 2], sg[:, 1] * f[:, 0] * f[:, 2], sg[:, 2] * f[:, 0] * f[:, 1]], 1) / 8.0
        out = np.minimum(out, np.linalg.det(np.einsum("eni,nk->eik", P, dN)))
    return out


def _hex_volumes(P):
    """P (ne, 8, 3) → объём трилинейного шестигранника со знаком (Гаусс 2×2×2 — точно для трилинейного отображения)"""
    g = 1.0 / math.sqrt(3.0)
    sg = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]], float)
    V = np.zeros(P.shape[0])
    for a in (-g, g):
        for b in (-g, g):
            for c in (-g, g):
                f = 1.0 + sg * np.array([a, b, c])
                dN = np.stack([sg[:, 0] * f[:, 1] * f[:, 2], sg[:, 1] * f[:, 0] * f[:, 2], sg[:, 2] * f[:, 0] * f[:, 1]], 1) / 8.0
                V += np.linalg.det(np.einsum("eni,nk->eik", P, dN))
    return V


def element_masses(model):
    """массы сплошных элементов: стенка (WALL, CORE) и обечайка — (узлы (ne, 8), масса (ne,))"""
    out = {}
    Xr, Yr, Zr = model["X"].ravel(), model["Y"].ravel(), np.asarray(model["Z"]).ravel()
    E = np.asarray(model["E"])
    P = np.stack([Xr[E - 1], Yr[E - 1], Zr[E - 1]], -1)
    if model["canonical"]:
        rho = np.full(len(E), model["canonical"]["rho"])
    else:
        geo = model["geo"]
        r0 = SM.mat_props(geo["mat"], 20.0)["rho"]
        rel = float(np.mean(geo["prof"]["rho"]))
        rho = np.where(np.array(model["emat"]) == "CORE", r0 * rel, r0)
    out["стенка"] = (E, np.abs(_hex_volumes(P)) * rho)
    sl = model["sleeve"]
    if sl:
        Es = sl["E"]
        id0 = int(sl["nid"].min())
        Xs, Ys, Zs = sl["X"].ravel(), sl["Y"].ravel(), np.asarray(sl["Z"]).ravel()
        Ps = np.stack([Xs[Es - id0], Ys[Es - id0], Zs[Es - id0]], -1)
        out["обечайка"] = (Es, np.abs(_hex_volumes(Ps)) * SM.mat_props(SLEEVE_MAT, 20.0)["rho"])
    return out


def sleeve_mass_split(model):
    """масса обечайки по частям: цилиндры зон (с ними сверяется m_cart_case быстрой модели: 2π·r_req·0,008·dz·ρ Ti) и
    кольцевые ступени на границах зон (в быстрой модели их нет). None — без обечайки."""
    sl = model.get("sleeve")
    if not sl:
        return None
    Es, m = element_masses(model)["обечайка"]
    nt = len(Es) // (len(sl["z"]) - 1)
    row = np.arange(len(Es)) // nt
    k, zn = np.asarray(sl["kind"]), np.asarray(sl["zone"])
    cyl = (k[row] == "cyl") & (k[row + 1] == "cyl") & (zn[row] == zn[row + 1])
    rho = SM.mat_props(SLEEVE_MAT, 20.0)["rho"]
    fast = float(np.sum(2 * math.pi * SM.R_REQ * SLEEVE_T * np.gradient(SM.ZG)) * rho)
    m_cyl, m_step = float(m[cyl].sum()), float(m[~cyl].sum())
    return dict(cylinders_kg=round(m_cyl, 3), steps_kg=round(m_step, 3), fast_m_cart_case_kg=round(fast, 3),
                cylinders_to_fast=round(m_cyl / fast, 4) if fast else None,
                note="ступени между зонами (кольца на границах r_req) — в быстрой модели не учтены")


def mass_points(model, asm, info):
    """точки массы для энергии мод: (узел, масса, группа, x, y, z). Сплошные элементы — по 1/8 массы в узел; балки —
    A·L·ρ пополам в концы; *MASS — как задано."""
    nodes, mass, grp = [], [], []
    em = element_masses(model)
    for g, (E, m) in em.items():
        nodes.append(E.ravel()); mass.append(np.repeat(m / 8.0, 8)); grp.append(np.full(E.size, GROUPS.index(g)))
    xyz_extra = {k: (x, y, zz) for (k, x, y, zz, T) in asm["extra"]}
    bn, bm = [], []
    for e_, (area, rho, a, b) in info["beam_area"].items():
        if info["elem_group"].get(e_) not in PHYS_BEAMS:
            continue                                           # жёсткие связи: ρ = 1 кг/м³ — масса пренебрежима
        pa, pb = np.array(_xyz_of(model, xyz_extra, a)), np.array(_xyz_of(model, xyz_extra, b))
        m = area * float(np.linalg.norm(pb - pa)) * rho
        bn += [a, b]; bm += [0.5 * m, 0.5 * m]
    if bn:
        nodes.append(np.array(bn)); mass.append(np.array(bm)); grp.append(np.full(len(bn), GROUPS.index("балки")))
    for (_s, ns, m_each, g) in asm["masses"]:
        nodes.append(np.array(ns)); mass.append(np.full(len(ns), m_each)); grp.append(np.full(len(ns), GROUPS.index(g)))
    n = np.concatenate(nodes).astype(np.int64); m = np.concatenate(mass); g = np.concatenate(grp).astype(np.int64)
    key, inv = np.unique(n * 16 + g, return_inverse=True)          # одна точка на (узел, группа)
    m = np.bincount(inv, weights=m); n = key // 16; g = key % 16
    P = _xyz_many(model, xyz_extra, n)
    # масса узлов сетки стенки и обечайки (для кольца наибольшей энергии)
    solid = (g == GROUPS.index("стенка")) | (g == GROUPS.index("обечайка"))
    mnode = np.bincount(n[solid], weights=m[solid], minlength=int(model["nmax"]) + 1)
    return dict(node=n, m=m, g=g, xyz=P, mnode=mnode, element_kg={k: float(v[1].sum()) for k, v in em.items()},
                beams_kg=float(np.sum(bm)) if bm else 0.0)


def _xyz_of(model, xyz_extra, n):
    if n in xyz_extra:
        return xyz_extra[n]
    nid = model["nid"]
    if n <= int(nid.max()):
        k = n - 1
        return (model["X"].ravel()[k], model["Y"].ravel()[k], np.asarray(model["Z"]).ravel()[k])
    sl = model["sleeve"]
    k = n - int(sl["nid"].min())
    return (sl["X"].ravel()[k], sl["Y"].ravel()[k], np.asarray(sl["Z"]).ravel()[k])


def _xyz_many(model, xyz_extra, n):
    out = np.zeros((len(n), 3))
    nw = int(model["nid"].max())
    Xr, Yr, Zr = model["X"].ravel(), model["Y"].ravel(), np.asarray(model["Z"]).ravel()
    w = n <= nw
    out[w] = np.stack([Xr[n[w] - 1], Yr[n[w] - 1], Zr[n[w] - 1]], 1)
    sl = model["sleeve"]
    if sl is not None:
        id0 = int(sl["nid"].min()); s = (n >= id0) & (n < id0 + sl["n_nodes"])
        out[s] = np.stack([sl["X"].ravel()[n[s] - id0], sl["Y"].ravel()[n[s] - id0], np.asarray(sl["Z"]).ravel()[n[s] - id0]], 1)
    for i in np.flatnonzero(n > model["nmax"]):
        out[i] = xyz_extra[int(n[i])]
    return out


# =========================================================================== подпись моды
def _ring_harmonics(u, th):
    """u (nt, 3) на кольце → доли энергии гармоник n = 0, 1, 2 и n ≥ 3 (радиальная, окружная и осевая составляющие)"""
    c, s = np.cos(th), np.sin(th)
    comp = np.stack([u[:, 0] * c + u[:, 1] * s, -u[:, 0] * s + u[:, 1] * c, u[:, 2]], 1)
    F = np.fft.rfft(comp, axis=0) / len(th)
    e = np.sum(np.abs(F) ** 2, axis=1)
    e[1:] *= 2.0
    if len(th) % 2 == 0:
        e[-1] /= 2.0
    tot = max(float(e.sum()), 1e-300)
    return dict(n0=float(e[0] / tot), n1=float(e[1] / tot), n2=float(e[2] / tot), n3p=float(e[3:].sum() / tot))


def mode_signature(model, mp, getu, f_Hz=None):
    """доли кинетической энергии по группам масс и направлениям, гармоники на кольце наибольшей энергии, доля движения
    жёсткого тела; тип моды по MODE_RULES. getu(узлы) → смещения (n, 3)."""
    U = getu(mp["node"])
    m = mp["m"]
    e = m * np.sum(U * U, axis=1)
    tot = max(float(e.sum()), 1e-300)
    shares = {g: float(e[mp["g"] == k].sum() / tot) for k, g in enumerate(GROUPS)}
    d = {ax: float(np.sum(m * U[:, k] ** 2) / tot) for k, ax in enumerate("xyz")}
    rot = mp["g"] == GROUPS.index("ротор")
    er = max(float(e[rot].sum()), 1e-300)
    d_rot = {ax: float(np.sum(m[rot] * U[rot, k] ** 2) / er) for k, ax in enumerate("xyz")}
    # жёсткое тело: t = Σmu/M, Iω = Σ m r×u (r от центра масс); энергия M|t|² + ωᵀIω — проекция поля на 6 движений
    M = float(m.sum())
    c = (m[:, None] * mp["xyz"]).sum(0) / M
    r = mp["xyz"] - c
    t = (m[:, None] * U).sum(0) / M
    I = np.einsum("n,nij->ij", m, np.einsum("ni,ni->n", r, r)[:, None, None] * np.eye(3)[None] - r[:, :, None] * r[:, None, :])
    w = np.linalg.solve(I, (m[:, None] * np.cross(r, U)).sum(0))
    e_t = M * t * t
    e_w = np.diag(I) * w * w
    rigid = float((M * float(t @ t) + float(w @ I @ w)) / tot)
    # шесть движений раздельно (SM.RIGID6): тангаж — поворот вокруг x, рыскание — вокруг y (ревью 04.12.2026: прежде тангаж
    # складывался с вертикалью, рыскание — с боковым смещением)
    parts = {SM.RIGID6["x"]: e_t[0], SM.RIGID6["y"]: e_t[1], SM.RIGID6["z"]: e_t[2],
             SM.RIGID6["rx"]: e_w[0], SM.RIGID6["ry"]: e_w[1], SM.RIGID6["rz"]: e_w[2]}
    ps = max(sum(parts.values()), 1e-300)
    parts = {k: float(v / ps) for k, v in parts.items()}
    # кольцо наибольшей энергии (ряд сетки): на стенке или на обечайке — у кого больше доля энергии
    ring = None
    for gname, grid, z_rows in (("стенка", model["nid"][:, :, :4], model["z"]),
                                ("обечайка", model["sleeve"]["nid"] if model["sleeve"] else None,
                                 model["sleeve"]["z"] if model["sleeve"] else None)):
        if grid is None or (ring and shares[gname] <= shares[ring[0]]):
            continue
        G = grid.reshape(-1)
        u = getu(G).reshape(grid.shape + (3,))
        mg = mp["mnode"][np.minimum(grid, len(mp["mnode"]) - 1)]
        er_ = np.sum(mg[..., None] * u * u, axis=(1, 2, 3))
        i = int(np.argmax(er_))
        ur = (mg[i][..., None] * u[i]).sum(axis=1) / np.maximum(mg[i].sum(axis=1), 1e-300)[:, None]
        ring = (gname, float(z_rows[i]), _ring_harmonics(ur, model["th"]))
    sig = dict(f_Hz=f_Hz, energy={k: round(v, 4) for k, v in shares.items()}, dir={k: round(v, 4) for k, v in d.items()},
               rotor_dir={k: round(v, 4) for k, v in d_rot.items()}, rigid=round(rigid, 4),
               rigid_dir={k: round(v, 4) for k, v in parts.items()},
               eff_mass={ax: round(float(e_t[k] / tot), 4) for k, ax in enumerate("xyz")})
    if ring:
        sig["ring"] = dict(on=ring[0], z=round(ring[1], 4), **{k: round(v, 4) for k, v in ring[2].items()})
    sig["kind"] = mode_kind(sig)
    return sig


def _harm_kind(sig, pre, z_word):
    """тип по гармоникам кольца наибольшей энергии: pre — «корпус» / «картридж»"""
    h, R = sig["ring"], MODE_RULES
    if h["n2"] + h["n3p"] >= R["harm"]:
        return "оболочка n ≥ 2" if pre == "корпус" else f"{pre} оболочка n ≥ 2"
    if h["n1"] >= R["harm"]:
        return f"{pre} изгиб (n = 1)"
    if h["n0"] >= R["harm"]:
        return f"{pre} вдоль оси (n = 0)" if (z_word and sig["dir"]["z"] >= 0.5) else f"{pre} осесимметричная (n = 0)"
    return f"{pre} (смешанная)"


def mode_kind(sig):
    R = MODE_RULES
    en = sig["energy"]
    case = sum(en.get(g, 0.0) for g in CASE_GROUPS)
    # картридж: обечайка и внутренние детали на ней (у оболочки внутренние детали — на стенке, это корпус)
    cart = en.get("обечайка", 0.0) + en.get("внутренние детали", 0.0) if en.get("обечайка", 0.0) > 0 else 0.0
    if sig["rigid"] >= R["rigid"]:
        return "двигатель " + max(sig["rigid_dir"], key=sig["rigid_dir"].get)     # = SM.rigid6_kind(ключ)
    if en["горячая часть"] >= R["hot"]:
        return "горячая часть на клетке"
    if en["ротор"] >= R["rotor"]:
        rd = sig["rotor_dir"]
        if rd["z"] >= 0.5:
            return "ротор осевая"
        if rd["y"] >= 0.5:
            return "ротор вертикальная"
        if rd["x"] >= 0.5:
            return "ротор боковая (x)"
        return "ротор (смешанная)"
    if cart >= R["cart"] and "ring" in sig:
        return _harm_kind(sig, "картридж", True)
    if en["балки"] >= R["beams"]:
        return "стойки и пальцы (местная)"
    if case >= R["case"] and "ring" in sig:
        return _harm_kind(sig, "корпус", False)
    return "смешанная"


# =========================================================================== разбор вывода
def parse_frd_blocks(path):
    """все блоки .frd по порядку: [(имя, {узел: [значения]})] (для малых файлов; run() читает потоком — iter_frd)"""
    out, cur, name = [], None, None
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(" -4"):
                name = line.split()[1]; cur = {}
            elif line.startswith(" -3"):
                if cur is not None:
                    out.append((name, cur))
                cur = None
            elif cur is not None and line.startswith(" -1"):
                n = int(line[3:13])
                s = line.rstrip("\n")
                vals, pos = [], 13
                while pos + 12 <= len(s):
                    vals.append(float(s[pos:pos + 12])); pos += 12
                cur[n] = vals
    return out


def iter_frd(path, elem_ids=None):
    """поток .frd: ("nodes", ids, xyz), ("elems", {элемент: [узлы]} — только elem_ids), затем блоки (имя, ids, значения)"""
    mode, name, ids, vals = None, None, [], []
    ecur, elems, want = None, {}, set(elem_ids or ())
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if mode in ("N", "B") and line.startswith(" -1"):
                ids.append(int(line[3:13]))
                s = line.rstrip("\n")
                vals.append([float(s[p:p + 12]) for p in range(13, len(s) - 11, 12)])
                continue
            if mode == "E":
                if line.startswith(" -1"):
                    ecur = int(line[3:13]); ecur = ecur if ecur in want else None
                    continue
                if line.startswith(" -2"):
                    if ecur is not None:
                        elems.setdefault(ecur, []).extend(int(v) for v in line[3:].split())
                    continue
            if line.startswith("    2C"):
                mode, ids, vals = "N", [], []
            elif line.startswith("    3C"):
                mode, elems = "E", {}
            elif line.startswith(" -4"):
                mode, name, ids, vals = "B", line.split()[1], [], []
            elif line.startswith(" -3"):
                if mode == "N":
                    yield ("nodes", np.array(ids, dtype=np.int64), np.array(vals))
                elif mode == "E":
                    yield ("elems", elems, None)
                elif mode == "B":
                    w = max(len(v) for v in vals) if vals else 0
                    A = np.array([v + [0.0] * (w - len(v)) for v in vals]) if vals else np.zeros((0, 0))
                    yield (name, np.array(ids, dtype=np.int64), A)
                mode = None


def parse_freq(dat):
    fr, on = [], False
    with open(dat, errors="replace") as f:
        for line in f:
            if "E I G E N V A L U E   O U T P U T" in line:
                on = True; continue
            if on:
                s = line.split()
                if len(s) == 5 and s[0].isdigit():
                    fr.append(float(s[3]))
                elif fr and not s:
                    pass
                elif fr and s and not s[0].isdigit():
                    on = False
    return fr


def parse_dat_prints(dat):
    """блоки *NODE PRINT (перемещения) по порядку: [(набор, {узел: (ux, uy, uz)})] и масса EMAS (первая)"""
    blocks, cur, emas, want_m = [], None, None, False
    with open(dat, errors="replace") as f:
        for line in f:
            if "displacements (vx,vy,vz) for set" in line:
                cur = {}; blocks.append((line.split("for set")[1].split()[0], cur)); continue
            if "total mass for set" in line:
                want_m = emas is None; cur = None; continue
            s = line.split()
            if want_m and s:
                try:
                    emas = float(s[0]); want_m = False
                except ValueError:
                    pass
                continue
            if cur is not None:
                if len(s) == 4:
                    try:
                        cur[int(s[0])] = (float(s[1]), float(s[2]), float(s[3]))
                    except ValueError:
                        cur = None
                elif s:
                    cur = None
    return blocks, emas


def parse_dat_totals(dat):
    """итоги *NODE PRINT …, TOTALS=ONLY (RF): [(набор, время шага, (fx, fy, fz))] по порядку"""
    out, want = [], None
    with open(dat, errors="replace") as f:
        for line in f:
            if "total force (fx,fy,fz) for set" in line:
                tail = line.split("for set")[1].split()
                want = (tail[0], float(tail[-1])); continue
            if want is not None:
                s = line.split()
                if len(s) == 3:
                    try:
                        out.append((want[0], want[1], tuple(float(v) for v in s))); want = None
                    except ValueError:
                        want = None
                elif s:
                    want = None
    return out


def support_reaction(totals, rf_sets, hold=None, knots=None):
    """реакции опор шага 1 (время 1,0) по пятнам, Н: {пятно: [fx, fy, fz]} — только удерживаемые в шаге 1 направления
    (hold; свободные — None), суммы по осям и пятна с узлами крепления балок (knots): у такого узла ccx разворачивает балку
    в объём со связями, и RF пятна включает их силы — по свободным направлениям не ноль (c000: финальная балка клетки в
    пятне MR, RF_z ≈ 5·10⁴ Н при свободном z), по удерживаемым — с погрешностью того же порядка"""
    names = {f"N{n}": n for n in rf_sets} | {f"Q{n}": n for n in rf_sets}
    rf = {}
    for st, t, v in totals:
        if abs(t - 1.0) < 1e-9 and st in names and names[st] not in rf:
            h = (hold or {}).get(names[st], "xyz")
            rf[names[st]] = [round(x, 2) if ax in h else None for ax, x in zip("xyz", v)]
    tot = [round(sum(v[k] for v in rf.values() if v[k] is not None), 2) for k in range(3)] if rf else None
    return dict(pads_N=rf, sum_N=tot, pads_with_beam_knots={k: v for k, v in (knots or {}).items() if v},
                note="только удерживаемые в шаге 1 направления; пятна с узлами крепления балок — RF с силами связей разворота "
                     "балки (погрешность до ~10⁴ Н)")


def pad_displacement(blocks, hold=None):
    """смещения пятен опор в шаге 1 (первый блок NMA, NMB, NMR), мм: среднее и размах по узлам пятна, свободные в шаге 1
    направления. rear_lat с подгонкой по горячему (и determinate): x у MR свободен — u_x(MR) — смещение оси двигателя у
    задней опоры от теплового роста, на которое подгоняется шпонка; при симметричных цапфах и неподвижной MA оно ≈ ½·u_x(MB)
    (рост между цапфами делится пополам: MA держит x, ось уходит на Δr·cos δ, MB — на 2·Δr·cos δ)"""
    first = {}
    for s, b in blocks:
        if s in ("NMA", "NMB", "NMR") and s not in first and b:
            first[s] = b
    out = {}
    for s, b in first.items():
        name = s[1:]
        U = np.array(list(b.values()))
        h = (hold or {}).get(name, "")
        out[name] = dict(mean_mm=[round(float(v) * 1e3, 4) for v in U.mean(axis=0)],
                         free=[ax for ax in "xyz" if ax not in h],
                         spread_mm=[round(float(v) * 1e3, 4) for v in (U.max(axis=0) - U.min(axis=0))])
    if "MR" in out and "MB" in out and "x" in out["MR"]["free"] and "x" in out["MB"]["free"]:
        ux_r, ux_b = out["MR"]["mean_mm"][0], out["MB"]["mean_mm"][0]
        out["rear_key_x_mm"] = ux_r
        out["rear_over_mb_x"] = round(ux_r / ux_b, 4) if abs(ux_b) > 1e-9 else None
        out["note"] = ("x у MR свободен в шаге 1: u_x(MR) — смещение оси у задней опоры, на которое подгоняется шпонка по "
                       "горячему; ожидание при симметричных цапфах — ½·u_x(MB)")
    return out


def _vm(s):
    sxx, syy, szz, sxy, syz, szx = s[:6]
    return math.sqrt(0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2) + 3 * (sxy ** 2 + syz ** 2 + szx ** 2))


def _vm_arr(S):
    sxx, syy, szz, sxy, syz, szx = (S[:, k] for k in range(6))
    return np.sqrt(0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2) + 3 * (sxy ** 2 + syz ** 2 + szx ** 2))


# =========================================================================== расчёт
def run(p, variant, out, mesh="coarse", canonical=None, tag="case", threads=2, mounts=None, n_modes=None, f_cover=None,
        statics=True, cartridge="sleeve", extra_masses=True, perturbation=False, cover_retry=1, keep_frd=True,
        hot_fit=None, static_E=None, static_z=True, pad_bc=None, step1_loads="all"):
    """один случай. mounts — схема опор (MOUNT_SCHEMES, по умолчанию rear_lat); n_modes — мод в первом запуске (по
    умолчанию N_MODES_DEFAULT), f_cover — верх шага частот (по умолчанию cover_target_Hz); если найдено n_modes мод и верх
    не достигнут — повтор с бо́льшим числом (cover_retry раз); statics — шаги k_x, k_y (static_z — и k_z); static_E — основа
    E статики (cold — 20 °C, как частоты без PERTURBATION; по умолчанию); cartridge — sleeve | legacy; extra_masses —
    M_INTERNAL и бобышки опор (как в быстрой модели); perturbation — частоты с преднагружением шага 1; hot_fit — связи,
    запирающие тепловой рост (THERMAL_LOCK), свободны в шаге 1 (None — HOT_FIT_DEFAULT: рабочая постановка, решение
    владельца 04.12.2026; False — запертый рост, чувствительность); pad_bc — clamp | pin (колодки цапф); step1_loads — all |
    thermal (шаг 1 только с нагревом: проверка реакций опор от теплового роста)."""
    os.makedirs(out, exist_ok=True)
    mounts = MOUNTS_DEFAULT if mounts is None else mounts
    hot_fit = HOT_FIT_DEFAULT if hot_fit is None else bool(hot_fit)
    t0 = time.time()
    model = build_model(p, variant, mesh, canonical, cartridge=cartridge)
    asm = assemble(model, mounts=mounts, extra_masses=extra_masses, pad_bc=pad_bc)
    f_rot = rotor_freqs()
    if canonical:
        n_modes, f_cover, statics = (n_modes or 12), None, False
    else:
        f_cover = cover_target_Hz(f_rot) if f_cover is None else (f_cover or None)
        n_modes = N_MODES_DEFAULT if n_modes is None else int(n_modes)
    inp = os.path.join(out, tag + ".inp")
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), CCX_NPROC_EQUATION_SOLVER=str(threads))
    ccx = shutil.which("ccx")
    attempts = []
    while True:
        info = write_inp(model, inp, asm, n_modes=n_modes, f_cover=f_cover, statics=statics, perturbation=perturbation,
                         hot_fit=hot_fit, static_E=static_E, static_z=static_z, step1_loads=step1_loads)
        ta = time.time()
        r = subprocess.run([ccx, "-i", tag], cwd=out, capture_output=True, text=True, env=env, timeout=7200)
        with open(os.path.join(out, tag + ".log"), "w") as f:
            f.write(r.stdout[-20000:] + r.stderr[-5000:])
        dat = os.path.join(out, tag + ".dat")
        freqs = parse_freq(dat) if (r.returncode == 0 and os.path.exists(dat)) else []
        attempts.append(dict(n_modes=n_modes, rc=r.returncode, found=len(freqs), f_max_Hz=(max(freqs) if freqs else None),
                             seconds=round(time.time() - ta, 1)))
        if r.returncode != 0 or not f_cover or len(freqs) < n_modes or cover_retry <= 0 or n_modes >= N_MODES_MAX:
            break
        cover_retry -= 1
        grow = max(1.5, 1.15 * (f_cover / max(freqs[-1], 1.0)) ** 2)
        n_modes = int(min(N_MODES_MAX, math.ceil(n_modes * grow)))
    complete = bool(f_cover) and len(freqs) < n_modes
    res = dict(tag=tag, mesh=mesh, rc=r.returncode, seconds=round(time.time() - t0, 1),
               nodes=int(len(model["used"]) + (model["sleeve"]["n_nodes"] if model["sleeve"] else 0) + info["extra"]),
               solids=info["solids"], beams=info["beams"], springs=info["springs"], mounts=asm["mounts"],
               mount_hold=asm["mount_hold"], cartridge=model["cartridge"], extra_masses=asm["extra_masses"],
               perturbation=info["perturbation"], modes_requested=n_modes, ccx_attempts=attempts, pad_bc=info["pad_bc"],
               hot_fit=info["hot_fit"], step1_hold=info["step1_hold"], step1_loads=info["step1_loads"],
               E_basis=dict(freq=("E(T шага 1), *STEP, PERTURBATION" if info["perturbation"] else
                                  "E(20 °C): *FREQUENCY без PERTURBATION не видит температуру шага 1"),
                            static=(None if not info["statics"] else
                                    ("E(20 °C): температура 20 °C, нагрузки шага 1 сняты" if info["static_E"] == "cold" else
                                     "E(T шага 1): температура и нагрузки шага 1 остаются, перемещения шага 1 вычтены"))))
    if not canonical:
        lock_all = {k: v for k, v in THERMAL_LOCK.get(asm["mounts"], {}).items() if v}
        lock_held = {} if info["hot_fit"] else lock_all
        res["thermal_lock_step1"] = lock_held
        res["growth"] = "locked" if lock_held else ("hot_fit" if lock_all else "free")
        res["strength_posture"] = GROWTH[res["growth"]]
        res["strength_step1_note"] = (
            f"запертый рост: связи {lock_held} держат тепловой рост в шаге 1 (схема {asm['mounts']}, шпонка не подогнана по "
            f"горячему), в напряжениях шага 1 — тепловая реакция опор; колонка чувствительности, в отбор не брать (рабочая "
            f"постановка — подгонка по горячему, решение владельца 04.12.2026)" if lock_held else
            (f"рабочая постановка (решение владельца 04.12.2026): шпонка подогнана по горячему — связи {lock_all} в шаге 1 "
             f"свободны (шаг 1 держит то же, что determinate), в шагах частот и жёсткости закреплены" if lock_all else
             "тепловой рост свободен: схема статически определима"))
    frd = os.path.join(out, tag + ".frd")
    if r.returncode != 0 or not os.path.exists(frd):
        res["error"] = (r.stdout[-1500:] + r.stderr[-500:])
        return res
    res["freq_Hz"] = freqs
    if canonical:
        return res
    res["modes_cover_Hz"] = float(f_cover) if complete else (float(max(freqs)) if freqs else 0.0)
    res["modes_cover_complete"] = complete
    res["modes_cover_target_Hz"] = float(f_cover) if f_cover else None
    res["bands"] = band_check(freqs, f_rot, cover_Hz=res["modes_cover_Hz"])
    # ------------------------------------------------ .dat: перемещения NROT (статика), NBM (моды), EMAS
    blocks, emas = parse_dat_prints(dat)
    nrot = [b for s, b in blocks if s == "NROT"]
    nbm = [b for s, b in blocks if s == "NBM"][:len(freqs)]
    mp = mass_points(model, asm, info)
    m_point = sum(len(ns) * m_each for (_s, ns, m_each, _g) in asm["masses"])
    m_el_own = sum(mp["element_kg"].values()) + mp["beams_kg"]
    exp_point = SM.INP["m_rotor"] + SM.INP["m_hot"] + ((SM.M_INTERNAL + M_MOUNTS) if asm["extra_masses"] else 0.0)
    res["mass_check"] = dict(emas_ccx_kg=emas, elements_own_kg=round(m_el_own, 3), parts_own_kg={k: round(v, 3) for k, v in
                                                                                                    mp["element_kg"].items()},
                             beams_own_kg=round(mp["beams_kg"], 3), point_masses_kg=round(m_point, 3),
                             point_masses_expected_kg=round(exp_point, 3),
                             total_ccx_kg=(round(emas + m_point, 3) if emas is not None else None),
                             sleeve=sleeve_mass_split(model),
                             note="EMAS — сплошные элементы и балки (без *MASS); жёсткие связи ρ = 1 кг/м³")
    res["support_reaction_step1"] = support_reaction(parse_dat_totals(dat), info["rf_sets"], info["step1_hold"], info["pad_knots"])
    res["pad_u_step1"] = pad_displacement(blocks, info["step1_hold"])
    comps = info["static_comps"]
    if info["statics"] and len(nrot) >= 1 + len(comps):
        b0 = nrot[0]
        nA, nB = asm["rotor_nodes"]
        lab = dict(zip(asm["hub_nodes"][:1] + [nA, nB] + asm["hub_nodes"][1:] + [asm["hot_node"]],
                       ("ступица передняя", "ротор A", "ротор B", "ступица задняя", "горячая часть")))
        cold = info["static_E"] == "cold"
        st = dict(F_N=STATIC_F, E_basis=info["static_E"],
                  note=("сила F поровну на две массы ротора по x (шаг 3), y (шаг 4)" + (", z (шаг 5)" if "z" in comps else "") +
                        ("; холодная основа: E(20 °C), нагрузки и нагрев шага 1 сняты, перемещения — отклик на F" if cold else
                         "; горячая основа: E(T шага 1), перемещения шага 1 вычтены")))
        for q, (ax, b) in enumerate(zip(comps, nrot[-len(comps):])):
            k_ = "xyz".index(ax)
            du = {n: (b[n][k_] - (0.0 if cold else b0[n][k_])) for n in lab if n in b}
            u = 0.5 * (du[nA] + du[nB])
            st[f"k_{ax}_N_m"] = STATIC_F / u if abs(u) > 0 else None
            st[f"u_{ax}_m"] = {lab[n]: v for n, v in du.items()}
        nwz = [b for s_, b in blocks if s_ == "NWZ"]
        if len(nwz) >= 1 + len(comps):
            w0 = nwz[0]
            st["u_wall_mean_m"] = {ax: {lab: float(np.mean([b[n]["xyz".index(ax)] - (0.0 if cold else w0[n]["xyz".index(ax)])
                                                            for n in ns if n in b]))
                                        for lab, ns in info["wall_rows"].items()} for ax, b in zip(comps, nwz[-len(comps):])}
        if "z" in comps:
            uz = st["u_z_m"]
            st["u_hot_over_rotor_z"] = (uz["горячая часть"] / (0.5 * (uz["ротор A"] + uz["ротор B"]))
                                        if abs(uz["ротор A"] + uz["ротор B"]) > 0 else None)
        res["static"] = st
        res["k_x_N_m"], res["k_y_N_m"], res["k_z_N_m"] = st.get("k_x_N_m"), st.get("k_y_N_m"), st.get("k_z_N_m")
    # ------------------------------------------------ .frd потоком: напряжения шага 1, затем моды
    nid, z, nt = model["nid"], model["z"], model["nt"]
    used = set(model["used"].tolist())
    sl = model["sleeve"]
    geo = model["geo"]
    beam_ids = [e for e, g in info["elem_group"].items()]
    coords, elems = None, {}
    disp_seen, sigs = 0, []
    S_ = None
    pos_cache = {}
    for name, ids, A in iter_frd(frd, beam_ids):
        if name == "nodes":
            coords = (ids, A); continue
        if name == "elems":
            elems = ids; continue
        if name == "STRESS" and S_ is None:
            S_ = (ids, A)
            continue
        if name == "DISP":
            disp_seen += 1
            if disp_seen == 1:
                continue                                              # шаг 1
            k = disp_seen - 2
            if k >= len(freqs):
                continue
            key = (len(ids), int(ids[0]), int(ids[-1]))
            if key not in pos_cache:
                pos = np.full(int(ids.max()) + 1, -1, dtype=np.int64); pos[ids] = np.arange(len(ids)); pos_cache[key] = pos
            pos = pos_cache[key]
            Ub = nbm[k] if k < len(nbm) else {}

            def getu(ns, A=A, pos=pos, Ub=Ub):
                ns = np.asarray(ns, dtype=np.int64)
                out_ = np.zeros((len(ns), 3))
                ok = ns < len(pos)
                ix = np.where(ok, pos[np.minimum(ns, len(pos) - 1)], -1)
                hit = ix >= 0
                out_[hit] = A[ix[hit], :3]
                for q in np.flatnonzero(~hit):
                    v = Ub.get(int(ns[q]))
                    if v is not None:
                        out_[q] = v
                return out_
            sg = mode_signature(model, mp, getu, f_Hz=freqs[k])
            # место наибольшего |u| (сплошные узлы и узлы балок)
            u2 = np.sum(A[:, :3] ** 2, axis=1); im = int(np.argmax(u2)); nmx = int(ids[im]); umx = float(u2[im])
            for n_, v in Ub.items():
                if v[0] ** 2 + v[1] ** 2 + v[2] ** 2 > umx:
                    umx, nmx = v[0] ** 2 + v[1] ** 2 + v[2] ** 2, n_
            xm = _coord(coords, nmx, model, asm)
            sg["max_at_r_z"] = [round(math.hypot(xm[0], xm[1]), 3), round(xm[2], 3)]
            sigs.append(sg)
    if not keep_frd:
        try:
            os.remove(frd)
        except OSError:
            pass
    res["modes"] = sigs
    res["mode_rules"] = dict(MODE_RULES, note="тип — по долям кинетической энергии (mode_kind); пороги — допущение")
    if S_ is None:
        return res
    sid, SA = S_
    vm_all = _vm_arr(SA) if len(SA) else np.zeros(0)
    vm_of = dict(zip(sid.tolist(), vm_all.tolist()))
    S_wall = {n: None for n in sid.tolist() if n in used}
    shell_nodes = np.array(sorted(S_wall))
    vm = np.array([vm_of[n] for n in shell_nodes])
    # исключения: опоры (±0,10 м), кольца осевых сил (±2 ряда), места крепления балок (±2 ряда)
    excl = set()
    for i in range(model["nz"] + 1):
        for (zm, sm, _, _), thm in zip(geo["mounts"], geo["minfo"]["th"]):
            if abs(z[i] - zm) <= 0.10:
                for j in range(nt):
                    ds = ((model["th"][j] - thm + math.pi) % (2 * math.pi) - math.pi) * model["r_o"][i]
                    if math.hypot(z[i] - zm, ds) <= 0.10:
                        excl.update(int(v) for v in nid[i, j])
    spig_rows = []
    for i in info["load_rings"]:
        for di in range(-2, 3):
            if 0 <= i + di <= model["nz"]:
                excl.update(int(v) for v in nid[i + di].ravel())
    for front in (True, False):
        zc = SM.INP["z_fb"] if front else SM.INP["z_rb"]
        i = int(np.argmin(np.abs(z - zc)))
        spig_rows.append(i)
        for di in range(-2, 3):
            if 0 <= i + di <= model["nz"]:
                excl.update(int(v) for v in nid[i + di].ravel())
    z0 = SM.INP["zones"][4]["z0"]
    i = int(np.argmin(np.abs(z - (z0 + model["p"]["hf_span"]))))
    spig_rows.append(i)
    for di in range(-2, 3):
        if 0 <= i + di <= model["nz"]:
            excl.update(int(v) for v in nid[i + di].ravel())
    keep = np.array([n not in excl for n in shell_nodes])
    zn = {}
    for k_ in range(5):
        zz = SM.INP["zones"][k_]
        i0 = int(np.searchsorted(z, zz["z0"] + 0.25 * (zz["z1"] - zz["z0"])))
        i1 = int(np.searchsorted(z, zz["z1"] - 0.25 * (zz["z1"] - zz["z0"])))
        ns = [int(v) for v in nid[i0:i1 + 1, :, :4].ravel() if int(v) in S_wall and int(v) not in excl]
        if ns:
            vv = np.array([vm_of[n] for n in ns])
            zn[zz["name"]] = dict(vm_max_MPa=float(vv.max() / 1e6), vm_p99_MPa=float(np.percentile(vv, 99) / 1e6),
                                  vm_median_MPa=float(np.median(vv) / 1e6))
    res["shell_vm_max_MPa"] = float(vm[keep].max() / 1e6) if keep.any() else None
    res["shell_vm_p999_MPa"] = float(np.percentile(vm[keep], 99.9) / 1e6) if keep.any() else None
    res["shell_vm_max_incl_singular_MPa"] = float(vm.max() / 1e6)
    res["zones"] = zn
    if sl:
        ex_rows = set()
        for iw in spig_rows:
            r0 = sl["row_of"].get(iw)
            if r0 is not None:
                ex_rows.update(range(r0 - 2, r0 + 3))
        sv = np.array([vm_of[int(n)] for i_ in range(sl["nid"].shape[0]) if i_ not in ex_rows for n in sl["nid"][i_].ravel()
                       if int(n) in vm_of])
        if len(sv):
            res["sleeve_vm"] = dict(max_MPa=float(sv.max() / 1e6), p99_MPa=float(np.percentile(sv, 99) / 1e6),
                                    median_MPa=float(np.median(sv) / 1e6), note="без ±2 рядов у плоскостей посадки")
    # ------------------------------------------------ балки по наборам: узлы разложения (номера больше исходных)
    node_groups = {}
    for e_, ns in elems.items():
        g = info["elem_group"].get(e_)
        for n_ in ns:
            node_groups.setdefault(n_, set()).add(g)
    phys, stiff, at = {}, {}, {}
    for n_, gs in node_groups.items():
        v = vm_of.get(n_)
        if v is None or n_ <= nmax_all(info):
            continue
        if len(gs) == 1 and next(iter(gs)) in PHYS_BEAMS:
            g = next(iter(gs))
            if v > phys.get(g, -1.0):
                phys[g] = v; at[g] = n_
        for g in gs:
            if g in STIFF_BEAMS and v > stiff.get(g, -1.0):
                stiff[g] = v
    res["beam_vm_max_MPa"] = {g: (round(phys[g] / 1e6, 2) if g in phys else None) for g in PHYS_BEAMS}
    res["beam_vm_max_at_r_z"] = {g: _rz(coords, at[g]) for g in at}
    res["stiff_vm_max_MPa_nonphysical"] = {g: round(v / 1e6, 1) for g, v in stiff.items()}
    res["stiff_note"] = ("нефизично: жёсткие связи (E 2·10¹³ Па) — ротор, пауки, пятна крепления; узлы разложения, общие с "
                         "жёсткой связью, в наборы стоек и пальцев не входят")
    return res


def nmax_all(info):
    return info["nmax"] + info["extra"]


def _rz(coords, n):
    if coords is None:
        return None
    ids, A = coords
    i = int(np.searchsorted(ids, n))
    if i < len(ids) and ids[i] == n:
        return [round(math.hypot(A[i, 0], A[i, 1]), 3), round(A[i, 2], 3)]
    return None


def _coord(coords, n, model, asm):
    if coords is not None:
        ids, A = coords
        i = int(np.searchsorted(ids, n))
        if i < len(ids) and ids[i] == n:
            return A[i, :3]
    xe = {k: (x, y, zz) for (k, x, y, zz, T) in asm["extra"]}
    return np.array(_xyz_of(model, xe, int(n)))


def _evaluate(p, variant, mounts, res=None):
    """быстрая модель с той же схемой опор; при res — с тем же условием на цапфах и той же основой E частот, что у прогона
    ccx (шаг *FREQUENCY без PERTURBATION — E при 20 °C, с PERTURBATION — при температурах шага 1)"""
    kw = dict(mounts=mounts)
    if res is not None:
        kw["pad_bc"] = res.get("pad_bc") or PAD_BC_DEFAULT
        kw["freq_E"] = "hot" if res.get("perturbation") else "cold"
    return SM.evaluate_params(p, variant, with_geom=True, **kw)


def compare(res, geo):
    o = geo["objs"]
    zr = {r["zone"]: r for r in geo["zone_rows"]}
    rows = []
    for name, v in (res.get("zones") or {}).items():
        c = zr[name]
        rows.append(dict(zone=name, ccx_vm_p99_MPa=v["vm_p99_MPa"], ccx_vm_median_MPa=v["vm_median_MPa"],
                         cheap_membrane_MPa=c["sig_vm"] / 1e6, cheap_thermal_MPa=c["sig_th"] / 1e6,
                         cheap_peak_MPa=(c["Kt"] * c["sig_vm"] + c["sig_th"]) / 1e6))
    out = dict(zones=rows, cheap_f_beam_Hz=o["f_beam_Hz"], cheap_f_shell_Hz=o["f_shell_Hz"], ccx_modes=res.get("modes"),
               cheap_u_wall=o["u_wall"], cheap_u_cage=o["u_cage"], cheap_cage_sigma_MPa=geo["cage"]["sigma"] / 1e6)
    for k in ("f_min_sys_Hz", "f_vert_Hz", "f_lat_Hz", "f_ax_Hz", "k_x_sys", "k_y_sys", "k_z_sys", "u_case_over_rotor_z", "freq_E",
              "pad_bc"):
        if k in o:
            out["cheap_" + k] = o[k]
    out["ccx_k_x_N_m"], out["ccx_k_y_N_m"] = res.get("k_x_N_m"), res.get("k_y_N_m")
    out["ccx_k_z_N_m"] = res.get("k_z_N_m")
    out["ccx_u_hot_over_rotor_z"] = (res.get("static") or {}).get("u_hot_over_rotor_z")
    out["mode_pairs"] = mode_pairs(res.get("modes") or [], geo.get("modes_all") or [])
    return out


PAIR_MAX_RATIO = 2.0   # дальше, чем вдвое по частоте, — не пара (мода того же семейства, но другая)


def mode_pairs(ccx_modes, cheap_modes):
    """пары мод ccx ↔ быстрая модель по классу SM.mode_class (двигатель по шести движениям, ротор по направлению, горячая
    часть, корпус; осевые ротора и двигателя — одно семейство SM.mode_family): каждой моде ccx — ближайшая по ln f мода модели
    того же семейства не дальше PAIR_MAX_RATIO по частоте, каждая мода модели — не более одного раза; моды корпуса и
    смешанные — без пары.
    Без пары — cheap_f_Hz None (у модели нет моды этого класса ниже её верха)"""
    used, out = set(), []
    for m in ccx_modes:
        f, kind = m.get("f_Hz"), m.get("kind")
        cls = SM.mode_class(kind)
        best = None
        if f and cls not in ("other", "case"):
            for j, c in enumerate(cheap_modes):
                if j in used or SM.mode_family(SM.mode_class(c["kind"])) != SM.mode_family(cls) or c["f"] <= 0:
                    continue
                d = abs(math.log(c["f"] / f))
                if d <= math.log(PAIR_MAX_RATIO) and (best is None or d < best[0]):
                    best = (d, j)
        if best is not None:
            used.add(best[1])
            c = cheap_modes[best[1]]
            out.append(dict(cls=cls, ccx_f_Hz=f, ccx_kind=kind, cheap_f_Hz=c["f"], cheap_kind=c["kind"], ratio=c["f"] / f))
        else:
            out.append(dict(cls=cls, ccx_f_Hz=f, ccx_kind=kind, cheap_f_Hz=None, cheap_kind=None, ratio=None))
    return out


def _role(job):
    return job.get("role") or {"canonical": "element_check", "reference": "system_reference"}.get(job["kind"], "elite")


def _one(job):
    """один случай пакета: {kind: elite|reference|canonical, uid, variant, genome?, reference?, mounts?, role?}"""
    out = os.path.join(job["out"], job["tag"])
    o = dict(mounts=job.get("mounts"), n_modes=job.get("n_modes"), f_cover=job.get("f_cover"), statics=job.get("statics", True),
             cartridge=job.get("cartridge", "sleeve"), extra_masses=job.get("extra_masses", True),
             perturbation=job.get("perturbation", False), keep_frd=job.get("keep_frd", False), hot_fit=job.get("hot_fit"),
             static_E=job.get("static_E"), static_z=job.get("static_z", True), pad_bc=job.get("pad_bc"))
    try:
        if job["kind"] == "canonical":
            mp = SM.mat_props("ti64", 20.0)
            can = dict(R=0.6, L=0.5, t=0.012, E=mp["E"], nu=mp["nu"], rho=mp["rho"])
            res = run(None, None, out, job["mesh"], can, tag="canonical", threads=job["threads"], keep_frd=o["keep_frd"])
            Am = can["E"] * can["t"] / (1 - can["nu"] ** 2); Dm = can["E"] * can["t"] ** 3 / (12 * (1 - can["nu"] ** 2))
            f, m_, n_ = SM.shell_freq_donnell(can["R"], can["L"], Am, Am, can["nu"] * Am, can["E"] * can["t"] / (2 * (1 + can["nu"])),
                                              Dm, Dm, can["nu"] * Dm, Dm * (1 - can["nu"]) / 2, can["rho"] * can["t"])
            r = dict(uid="canonical", role=_role(job), ccx=res, donnell_Hz=f, ratio=(res["freq_Hz"][0] / f if res.get("freq_Hz") else None),
                     note="проверка элемента (гладкий цилиндр без балок, масс и опор) — не эталон двигателя; с элитами не сравнивать")
        else:
            p = SM.reference_params(job["variant"], job["reference"]) if job["kind"] == "reference" else SM.decode(job["genome"])
            mounts = o["mounts"] or MOUNTS_DEFAULT
            res = run(p, job["variant"], out, job["mesh"], None, tag="case", threads=job["threads"], mounts=mounts,
                      n_modes=o["n_modes"], f_cover=o["f_cover"], statics=o["statics"], cartridge=o["cartridge"],
                      extra_masses=o["extra_masses"], perturbation=o["perturbation"], keep_frd=o["keep_frd"],
                      hot_fit=o["hot_fit"], static_E=o["static_E"], static_z=o["static_z"], pad_bc=o["pad_bc"])
            geo = _evaluate(p, job["variant"], mounts, res)
            r = dict(uid=job["uid"], variant=job["variant"], role=_role(job), mounts=mounts, ccx=res, compare=compare(res, geo))
    except Exception as ex:  # noqa: BLE001
        r = dict(uid=job.get("uid"), role=_role(job) if "kind" in job else None, error=repr(ex)[:500])
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "ccx_result.json"), "w", encoding="utf-8") as f:
        json.dump(r, f, ensure_ascii=False, indent=1, default=_jdefault)
    return r


def _jdefault(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def run_batch(path, part, n_parts, workers, mesh, threads, out, **opts):
    """пакет случаев (verify_elites.json): случай k относится к части k mod n_parts; случаи части — параллельно в workers
    процессов. opts (mounts, n_modes, f_cover, statics, cartridge, extra_masses, perturbation, keep_frd, hot_fit, …) —
    умолчания для случаев, у которых своих нет (None — не задано: у случая без ключа hot_fit — HOT_FIT_DEFAULT)."""
    import multiprocessing as mp
    with open(path, encoding="utf-8") as f:
        cases = json.load(f)["cases"]
    dflt = {k: v for k, v in opts.items() if v is not None}
    # своё у случая главнее умолчаний; метка случая — из файла (tag) или по номеру (ключ tag передаётся один раз)
    mine = [dict(dflt, **dict(c, out=out, mesh=mesh, threads=threads, tag=c.get("tag") or f"c{k:03d}"))
            for k, c in enumerate(cases) if k % n_parts == part]
    print(f"[ccx] часть {part}/{n_parts}: случаев {len(mine)}, процессов {workers}, сетка {mesh}, потоков ccx {threads}, "
          f"опоры {dflt.get('mounts', MOUNTS_DEFAULT)}", flush=True)
    with mp.get_context("fork").Pool(max(1, workers)) as pool:
        res = pool.map(_one, mine, chunksize=1)
    with open(os.path.join(out, f"ccx_part_{part:03d}.json"), "w", encoding="utf-8") as f:
        json.dump(dict(part=part, n_parts=n_parts, mesh=mesh, results=res), f, ensure_ascii=False, default=_jdefault)
    return res


def main(argv=None):
    """командная строка; argv — список аргументов (по умолчанию sys.argv): разбор флагов закреплён тестом без ccx"""
    ap = argparse.ArgumentParser()
    ap.add_argument("--batch"); ap.add_argument("--part", type=int, default=0); ap.add_argument("--n-parts", type=int, default=1)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--merged"); ap.add_argument("--uid"); ap.add_argument("--variant", default="оболочка")
    ap.add_argument("--reference"); ap.add_argument("--canonical", action="store_true")
    ap.add_argument("--mesh", default="coarse", choices=list(MESH)); ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--mounts", default=MOUNTS_DEFAULT, choices=sorted(MOUNT_SCHEMES),
                    help="схема крепления в пакете; по умолчанию rear_lat — решение владельца 03.12.2026")
    ap.add_argument("--n-modes", type=int, default=None, help=f"мод в первом запуске (по умолчанию {N_MODES_DEFAULT})")
    ap.add_argument("--f-cover", type=float, default=None, help="верх шага частот, Гц (по умолчанию cover_target_Hz ≈ 630)")
    ap.add_argument("--no-statics", action="store_true", help="без шагов k_x, k_y")
    ap.add_argument("--cartridge", default="sleeve", choices=("sleeve", "legacy"))
    ap.add_argument("--no-extra-masses", action="store_true", help="без M_INTERNAL и бобышек опор (как до 03.12.2026)")
    ap.add_argument("--perturbation", action="store_true", help="частоты с преднагружением шага 1 (*STEP, PERTURBATION)")
    ap.add_argument("--keep-frd", action="store_true", help="в пакете не удалять .frd после разбора")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--hot-fit", dest="hot_fit", action="store_const", const=True, default=None,
                   help="связи, запирающие тепловой рост (rear_lat: MR по x; both_x: MB по x), в шаге 1 свободны — шпонка "
                        "подогнана по горячему; так и по умолчанию (решение владельца 04.12.2026)")
    g.add_argument("--locked-growth", dest="hot_fit", action="store_const", const=False,
                   help="запертый рост: в шаге 1 вся схема опор, тепловая реакция опор входит в напряжения (чувствительность)")
    ap.add_argument("--static-E", default=None, choices=STATIC_E, help="основа E шагов жёсткости (по умолчанию cold; hot — при "
                                                                       "--perturbation)")
    ap.add_argument("--no-static-z", action="store_true", help="без шага осевой силы на ротор (k_z)")
    ap.add_argument("--pad-bc", default=None, choices=PAD_BCS, help=f"колодки цапф: clamp (по умолчанию) или pin (шарнир вокруг x)")
    ap.add_argument("--out", required=True); ap.add_argument("--json")
    a = ap.parse_args(argv)
    opts = dict(mounts=a.mounts, n_modes=a.n_modes, f_cover=a.f_cover, statics=not a.no_statics, cartridge=a.cartridge,
                extra_masses=not a.no_extra_masses, perturbation=a.perturbation, hot_fit=a.hot_fit, static_E=a.static_E,
                static_z=not a.no_static_z, pad_bc=a.pad_bc)
    if a.batch:
        run_batch(a.batch, a.part, a.n_parts, a.workers, a.mesh, a.threads, a.out, keep_frd=a.keep_frd, **opts)
        return
    if a.canonical:
        mp = SM.mat_props("ti64", 20.0)
        can = dict(R=0.6, L=0.5, t=0.012, E=mp["E"], nu=mp["nu"], rho=mp["rho"])
        res = run(None, None, a.out, a.mesh, can, tag="canonical", threads=a.threads)
        Am = can["E"] * can["t"] / (1 - can["nu"] ** 2); Dm = can["E"] * can["t"] ** 3 / (12 * (1 - can["nu"] ** 2))
        f, m_, n_ = SM.shell_freq_donnell(can["R"], can["L"], Am, Am, can["nu"] * Am, can["E"] * can["t"] / (2 * (1 + can["nu"])),
                                          Dm, Dm, can["nu"] * Dm, Dm * (1 - can["nu"]) / 2, can["rho"] * can["t"])
        res.update(case=can, donnell_Hz=f, donnell_mode=[m_, n_], ratio=(res["freq_Hz"][0] / f if res.get("freq_Hz") else None))
        out = dict(uid="canonical", role="element_check", ccx=res)
    else:
        if a.reference:
            p = SM.reference_params(a.variant, a.reference); tag = "ref"; uid = "ref:" + a.reference; role = "system_reference"
        else:
            m = json.load(open(a.merged, encoding="utf-8"))
            e = next(x for x in m["archive"]["elites"] if x["uid"] == a.uid)
            p = SM.decode(e["genome"]); tag = a.uid.replace("-", "_"); uid = a.uid; role = "elite"
        res = run(p, a.variant, a.out, a.mesh, None, tag=tag, threads=a.threads, **opts)
        geo = _evaluate(p, a.variant, a.mounts, res)
        out = dict(uid=uid, variant=a.variant, role=role, mounts=a.mounts, ccx=res, compare=compare(res, geo))
    js = a.json or os.path.join(a.out, "ccx_result.json")
    with open(js, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=_jdefault)
    print(json.dumps(out, ensure_ascii=False, default=str)[:2500])


if __name__ == "__main__":
    main()
