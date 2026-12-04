#!/usr/bin/env python3
"""Сети охлаждения стенки горячей части KV-3 (семейство flow): геном cool_geom.py → прямой расчёт → MAP-Elites.

Оценщик: сеть каналов из cool_geom.build → отрезки → сокращённый решатель по образцу organic/thermal/vascular.py
(та же физика: Дарси — Вейсбах + Churchill, Gnielinski / Nu = 4,36, двумерная теплопроводность стенки, свойства воздуха
Cantera) на грубой сетке стенки и с векторной сборкой; добавлено то, чего в vascular нет:
  * шероховатость каналов маршрута (ε из cool_geom.ROUTES) — в трении Churchill и в Gnielinski через f (оценка);
  * вращение (рабочая лопатка): центробежная накачка ρω²(r_b² − r_a²)/2 в каждом отрезке и рост относительной полной
    температуры охладителя ω²(r_b² − r_a²)/(2cp) (сохранение ротальпии; Кориолис и плавучесть в теплоотдаче не учтены —
    гипотеза «влияние мало»);
  * смешение потоков в узлах с несколькими входами (петли сети reticulate);
  * поэлементный теплообмен по ε-NTU: T_вых = T_w + (T_вх − T_w)·exp(−UA/ṁcp) (устойчив при любом шаге).
Калибровка: calib — сокращённый решатель против полного vascular.evaluate (сетка 120 × 70 / 100 × 60; у рабочей лопатки —
этот же решатель на 120 × 78, вращения в vascular нет); calib-obj и verify — целевая величина перебора (расход при
пределе, допустимость) на сокращённой сетке против полной. Итог — flow_calibration.json и README.

Цель: наименьший расход охладителя (дросселем на подводе), при котором температура горячей поверхности всюду не выше
предела ресурса 25 000 ч для сплава маршрута по Ларсону — Миллеру. Кривая IN-713C platform/fea/materials.json — типовая
(средняя) кривая разрушения; предел берётся по минимальной кривой, оценённой как типовая со сроком ×LIFE_FACTOR = 2
(AMS 5391: не менее 30 ч там, где типовая даёт 60,2 ч; одна точка — оценка). Литьё — K418 ≈ IN713C без сдвига; печать —
Haynes 282, сдвиг −100 K по funnel/make_model.MAT (оценка). Напряжение: рабочая лопатка — центробежное + изгиб газом по
высоте (быстрая оценка средней линии evo/blades, CalculiX не проверено; для разрушения при ползучести берётся среднее по
сечению); неподвижные стенки — 90 МПа (≈ 89,6 — наименьшее напряжение в данных кривой, на краю данных; оценка сверху).
Ограничения: изготовимость маршрута (cool_geom.checks) и наименьшее дозирующее отверстие 0,5 мм; запас против заброса
газа у каждого выпуска (давление подвода с накачкой при плотностях из расчёта), ≥ 5 % у лопаток и ≥ 0,5 % у жаровой
трубы (оценка); число Маха
в каналах ≤ 0,5 (область несжимаемой модели); выход охладителя из всех выпусков; T_пов ≤ T_пред без допуска.

MAP-Elites: признаки — архитектура × маршрут × расход × неравномерность температуры поверхности (T_max − T_min);
острова независимы (зерно — core.islands.island_seed), слияние с контролем полноты и хэша конфигурации, по образцу
evo/blades/evo_blades.py.

Команды:
  python3 evo_flow.py calib --n 36 --out cal_A.json                 # сокращённый решатель против полного (vascular)
  python3 evo_flow.py calib --n 12 --tlim mid|route --sample elites --src DIR/flow_mini_results.json --out cal_A_el.json
  python3 evo_flow.py calib-obj --n 36 --sample spread|near|elites --out cal_obj.json  # целевая величина: сокращённая против полной
  python3 evo_flow.py calib-grid --out cal_obj.json                 # расход базовых сетей при пяти сетках стенки
  python3 evo_flow.py mini  --out DIR                               # мини-прогон на этой машине (workers ≤ 2)
  python3 evo_flow.py part  --part P --n-parts N --n-islands I --cases ngv:1000,blade1:1000 --evals E --verify-k 8 --out DIR
  python3 evo_flow.py merge-parts --case ngv:1000 --n-islands I --in DIR [DIR ...] --out merged.json
  python3 evo_flow.py verify --merged merged.json --case ngv:1000 --out verify_ngv.json     # элиты на полной сетке
  python3 evo_flow.py gallery --merged merged.json --case ngv:1000 --out gallery_ngv.png
  python3 evo_flow.py jobs  --parts 24 --evals 700 --verify-k 8 --cpu-from flow_mini_results.json flow_calibration.json \
      --cases ... --groups ... --out jobs_evo_flow.json             # задания AWS (только файл; полная команда — README)
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import json
import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
EVO = os.path.dirname(HERE)
GTU = os.path.dirname(EVO)
ROOT = os.path.dirname(os.path.dirname(GTU))
for _p in (HERE, EVO, os.path.join(GTU, "organic", "thermal"), os.path.join(GTU, "platform", "fea")):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import cool_geom as CG          # noqa: E402
import vascular as V            # noqa: E402
from core import archive as AR  # noqa: E402
from core import islands as IS  # noqa: E402

SCRATCH = os.environ.get("EVO_OUT", os.path.join(os.environ.get("TMPDIR", "/tmp"), "evo_flow"))
# хэш кода — всё, от чего зависит оценка и поиск (ревью 04.12.2026: core и disk.py в хэш не входили); данные — в CONFIG
CODE_FILES = [os.path.join(HERE, "evo_flow.py"), os.path.join(HERE, "cool_geom.py"),
              os.path.join(GTU, "organic", "thermal", "vascular.py"), os.path.join(EVO, "core", "archive.py"),
              os.path.join(EVO, "core", "islands.py"), os.path.join(EVO, "core", "shapes.py"),
              os.path.join(GTU, "platform", "fea", "disk.py")]
FRAME3 = os.path.join(GTU, "frame3", "frame3_point_results.json")
MATERIALS = os.path.join(GTU, "platform", "fea", "materials.json")


def _file_hash(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()[:16]

# =========================================================================== допущения (все числа — с источником)
LIFE_H = 25000.0          # решение владельца 03.12.2026 (routes/gtu/README.md, «Решения 03.12.2026»)
LIFE_FACTOR = 2.0         # кривая materials.json — типовая (средняя) кривая разрушения, данные до 1000 ч. Предел — по
#                           минимальной кривой: типовая со сроком ×2 (AMS 5391 для литого 713C: 982,2 °C, 151,7 МПа — не
#                           менее 30 ч, типовая кривая даёт 60,2 ч; одна точка, выдержка поиска — оценка). Ревью 04.12.2026:
#                           при ×1 (типовая) предел на 13,6–14,4 K выше. Полоса A (turb_v2) берёт ×1,25 на сходимость.
SIGMA_STATIC_MPA = 90.0   # неподвижные стенки (СА, жаровая труба) и нижняя граница у рабочей лопатки: ≈ наименьшее
#                           напряжение в данных кривой IN-713C (materials.json: 982,2 °C, 1000 ч, 89,6 МПа) — на
#                           краю данных (аппроксимация disk.LMP — на ≈ 1,4 K за краем, флаг lmp_extrap); изгиб газом
#                           лопатки СА — единицы МПа (оценка), термические напряжения не моделируются — потому оценка
#                           сверху
BFM_MIN = {"ngv": 0.05, "rotor": 0.05, "liner": 0.005}
#                         запас против заброса газа у каждого выпуска: давление подвода с накачкой до радиуса выпуска
#                         (плотности — из расчёта, консервативно; solve: bfm_stat) над давлением газа. Лопатки — 5 %: верх
#                         диапазона «2–5 %» (по памяти, первоисточник не открыт), консервативный выбор 04.12.2026 вместо
#                         2 %. У СА 1 наибольший возможный запас у входной кромки — 4,1 % (подвод 0,98·p3 против p01 =
#                         0,96·p3), выпуски там недопустимы. Жаровая труба — 0,5 % (давление газа вдоль стенки постоянно,
#                         весь перепад 3 % p3 — vascular; оценка)
BFM_K = 1000.0            # перевод недостачи запаса в кельвины для общего условия поиска давления (1 % запаса = 10 K)
MARGIN_MODE = "solution"  # "solution" — запас проверяется в каждой точке поиска с плотностями из расчёта; "floor_v1" —
#                           модель до 04.12.2026 (вечер): только нижняя граница поиска по порогу с плотностью при p_hi и Tc0
#                           (для учёта правок, «сумма прячет потерю»)
METER = True              # выпуски дозируются (отверстия разного сечения, K ≥ 1): расход выпуска ∝ теплу его площадки
DEM_GRID = (160, 100)      # выборка спроса для дозирования — своя, не зависит от сетки стенки (калибровка 03.12.2026)
METER_TOL, METER_ITERS = 0.02, 25
#                           при пределе — как vascular.meter_outlets; обычная практика охлаждаемых лопаток (оценка)
K_OUT_MAX = 1e4          # верхняя граница K для выпуска без ограничения отверстием (не достигается при D_HOLE_MIN)
D_HOLE_MIN = 0.5e-3      # наименьшее дозирующее отверстие выпуска: литьё — электроэрозионное сверление после отливки,
#                          печать — d_min маршрута (cool_geom.ROUTES['print']); 0,5 мм — оценка, консервативнее 0,3 мм
CD_HOLE = 1.0            # коэффициент расхода отверстия в K = (d/d_отв)^4/Cd²: 1 — наименьшее K при данном отверстии
#                          (консервативно для изготовимости). Ревью 04.12.2026: при K ≤ 1e4 элиты рабочей лопатки
#                          дозировались отверстиями 0,11–0,15 мм
T_TOL = 0.0              # допуск по T_пов − T_пред, K: без допуска (было 0,5 K — ресурс элит 24 570…24 990 ч)
G_TARGET = -0.25         # цель поиска давления, K: max(T − T_пред, запас) = −0,25 (с запасом на итерации свойств)
MACH_MAX = 0.5            # область несжимаемой модели каналов (vascular.py: предупреждение при M > 0,5)
K_OUT = 1.0               # потеря на выпуске, скоростной напор (как vascular.hydraulics)
P_TABLE = 1.3e6           # давление таблицы свойств воздуха (μ, k, cp от давления не зависят; ρ пересчитывается)
F_PANEL = {"ngv": 2, "ngv2": 2, "blade1": 2, "blade2": 2}   # сторон на лопатку (как vascular: x = 2·N·ṁ/G)

ROUTES_EVO = ("cast", "print", "print_afm")       # маршруты задачи: простой профиль — литьё, полный — печать
ROUTE_MAT = {
    "cast": dict(alloy="K418 (≈ IN713C), литьё по выплавляемым моделям с керамическими стержнями", dT_cap=0.0,
                 k_w=22.0, profile="простой",
                 src="длительная прочность — platform/fea/materials.json in713c.lmp (MatWeb, Nickel Institute публ. 337, "
                     "5 точек); K418 ≈ IN713C — навык casting-spec, funnel/make_model.MAT['K418']; k_w 22 Вт/(м·К) — "
                     "vascular.A['ngv'] (оценка)"),
    "print": dict(alloy="Haynes 282, печать LPBF", dT_cap=-100.0, k_w=22.0, profile="полный",
                  src="кривая IN-713C со сдвигом −100 K — funnel/make_model.MAT['Haynes282'] (оценка, не проверено); "
                      "k_w — vascular (оценка)"),
    "print_afm": dict(alloy="Haynes 282, печать LPBF + абразивная проливка каналов", dT_cap=-100.0, k_w=22.0,
                      profile="полный", src="как print; шероховатость после проливки — cool_geom.ROUTES (оценка)"),
}
# толщины стенки: горячий слой над плоскостью каналов t_skin = t_min + d/2, проводящая толщина t_w = t_skin + t_min
# (оценка; при печати и d = 0,6 мм даёт 0,7 / 1,1 мм против 0,6 / 1,0 мм в vascular.A['ngv'])

GAM, CPG, RG = 1.33, 1180.0, 287.0       # продукты сгорания — как vascular.ngv_case
PF = {"ngv": 0.20, "ngv2": 0.10, "blade1": 0.10, "blade2": 0.05}
#   неравномерность поля: СА 1 — 0,20 (vascular, оценка); за СА 1 смешивается — ротор 1 и СА 2 — 0,10, ротор 2 — 0,05
#   (оценка; по памяти, RTDF 0,05–0,15 у промышленных ГТУ — не проверено)
FEED_LOSS_NGV = 0.02     # потери подвода к СА (vascular.A['ngv'].feed_loss, оценка)
FEED_LOSS_ROT = 0.10     # потери подвода к корню рабочей лопатки через диск, доля p3 (оценка); накачка в диске не учтена
D_LE_OVER_C = 0.10       # диаметр входной кромки / хорда (vascular: 4 мм при 40 мм, оценка)
LE_CAP = True            # в зоне кромки x < πD/4 — только цилиндр (Frössling: 1,14·Re_D^0,5·Pr^0,4·k/D ×F_TU_LE), без закона
#                          пластины. В vascular там max(цилиндр, пластина 0,0296·Re_x^0,8): при x → 0 пластина растёт как
#                          x^−0,2 и превышает цилиндр при x < 0,35 мм (СА) и < 0,63 мм (рабочая 1), Re_x на пересечении
#                          ≈ 2,7·10³ и 7,7·10³ (по h_g случая, 04.12.2026) — область ламинарная, турбулентный закон
#                          неприменим. С законом vascular расход при пределе рос с измельчением сетки без сходимости: угловая
#                          ячейка «кромка × корень», h_g 4306 → 5310 → 5874 при 40 × 26 → 120 × 78 → 200 × 130. Сам по себе
#                          LE_CAP снижает h_g у кромки и расход (рабочая 1: −9,5…−13,7 % у 3 из 5 элит) — поэтому вместе с
#                          ним введён F_TU_LE. False — закон vascular (для сверки решателей)
F_TU_LE = 1.3            # усиление теплоотдачи входной кромки турбулентностью потока за камерой (множитель к цилиндру
#                          Frössling — в зоне кромки и в её спаде): гипотеза, по памяти +30…80 % при Tu 5–20 %, первоисточник
#                          не открыт; взят нижний край. 1,0 — ламинарный цилиндр (модель до 04.12.2026, вечер)
TLIM_EDGE = True         # предел ячейки — на её корневой грани (наибольшее напряжение в ячейке): грубая сетка не завышает
#                          предел у корня (на 40 × 26 центр первой ячейки на 2 K «свободнее» корня; 04.12.2026)
# средняя линия облика frame3 в генах evo/blades (meanline_l1.ax_turbine; blade_eval.evaluate('turb', baseline),
# расчёт 03.12.2026): хорда ротора, высота (H2 + H3)/2, втулка, число лопаток, сужение площади, напряжения в корне
ROTOR = {
    "blade1": dict(stage=1, chord=0.0433323, H=0.0339222, rh=0.2513134, zt=60, taper=0.6, sig_b_root=20.547,
                   sig_c_root_ref=140.928, rho=7916.0),
    "blade2": dict(stage=2, chord=0.0433323, H=0.0645100, rh=0.2360200, zt=60, taper=0.6, sig_b_root=36.702,
                   sig_c_root_ref=266.186, rho=7916.0),
}
K_SIG_ROTOR = 1.0        # множитель к напряжению рабочей лопатки (быстрая оценка blade_eval, CalculiX не проверено): 1 —
#                          среднее по сечению, по нему считают разрушение при ползучести (местные пики у галтели
#                          релаксируют; для малоцикловой усталости они важны — здесь не считается); чувствительность к
#                          ×1,10 и ×1,17 (ccx/быстрая у колеса ступени 2 полосы blades) — README
CASE_KEYS = ("ngv", "blade1", "ngv2", "blade2", "liner")
# сокращённая сетка: у NGV и жаровой трубы — мельче, чем в первой версии (40 × 24 и 34 × 20 давали +5 и +21 % к расходу
# против полной на базовых сетях; калибровка 03.12.2026)
# рабочие лопатки: 80 × 52 / 80 × 100 вместо 40 × 26 / 40 × 48 — элиты мини-прогона 04.12.2026 на 40 × 26 занижали расход
# до 18,6 % против 120 × 78; после LE_CAP и TLIM_EDGE 40 × 26 занижает до 6,5 %, 80 × 52 у литой элиты …191 — в пределах
# 0,5 % от 200 × 130 (у печати с проливкой в выборке near — на 7,9 % ниже 160 × 104, калибровка слой B);
# проверочная сетка лопаток — вдвое мельче сокращённой (время оценки почти не растёт: его задаёт гидравлика сети)
GRID_RED = {"ngv": (60, 36), "ngv2": (60, 66), "blade1": (80, 52), "blade2": (80, 100), "liner": (68, 40)}
GRID_FULL = {"ngv": (120, 70), "ngv2": (120, 130), "blade1": (160, 104), "blade2": (160, 198), "liner": (100, 60)}

# сетка признаков MAP-Elites
FLOW_EDGES = {"blade": [0.0, 0.15, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.5, 1e6],      # x, % G на венец
              "liner": [0.0, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8, 1.1, 1.5, 2.5, 1e6]}       # g, кг/(с·м²)
SPREAD_EDGES = [0.0, 50.0, 100.0, 150.0, 200.0, 275.0, 1e6]                          # T_max − T_min, K

CONFIG = dict(
    family="flow", run_key="kv3-flow-v1", base_seed=20261203,
    me=dict(batch=16, init_frac=0.15, sigma=0.08, s_iso=(0.01, 0.05), s_line=(0.1, 0.35),
            # поиск v2 (04.12.2026): половина потомков — от пула «допустимые; если их меньше доли top_q архива — лучшие
            # top_q по приспособленности (наименьшее нарушение)»; остальные — от всего архива, как core.archive.map_elites.
            # Острова 1…N стартуют с базовых сетей, возмущённых гауссом σ из seed_sigma (по номеру острова), по n_seed на
            # базовую. Причина — мини-прогон v1 на СА: 760 оценок, допустимая одна ячейка (сама базовая сеть), остров со
            # случайным стартом допустимых не нашёл; 192 из 193 элит недопустимы, равномерный выбор родителей их и плодил
            feas_frac=0.5, top_q=0.25, seed_sigma=(0.03, 0.12), n_seed=2),
    fitness="допустимые: −x (x — % расхода компрессора на венец; у жаровой трубы — g, кг/(с·м²)); "
            "недопустимые: −1000 − сумма нормированных нарушений",
    life_h=LIFE_H, sigma_static=SIGMA_STATIC_MPA, bfm_min=BFM_MIN, mach_max=MACH_MAX, routes=list(ROUTES_EVO),
    grid_red=GRID_RED, flow_edges=FLOW_EDGES, spread_edges=SPREAD_EDGES, pf=PF, feed_loss=[FEED_LOSS_NGV, FEED_LOSS_ROT],
    meter=METER, meter_tol=METER_TOL, meter_iters=METER_ITERS, dem_grid=DEM_GRID, k_out_max=K_OUT_MAX,
    point="routes/gtu/frame3/frame3_point_results.json",
    le_cap=LE_CAP, tlim_edge=TLIM_EDGE,
    # модель 04.12.2026, вечер (ревью): минимальная кривая, турбулентность у кромки, отверстие, запас по узлам, без допуска
    life_factor=LIFE_FACTOR, f_tu_le=F_TU_LE, d_hole_min=D_HOLE_MIN, cd_hole=CD_HOLE, t_tol=T_TOL, g_target=G_TARGET,
    bfm_def="подвод с накачкой, плотность из расчёта (консервативно)", bfm_k=BFM_K, k_sig_rotor=K_SIG_ROTOR,
    data_hash=dict(frame3=_file_hash(FRAME3), materials=_file_hash(MATERIALS)),
)


def stable_hash(o):
    return hashlib.sha256(json.dumps(o, sort_keys=True, ensure_ascii=False, default=str).encode()).hexdigest()[:16]


def config_hash():
    return stable_hash(CONFIG)


def code_hash():
    h = hashlib.sha256()
    for p in CODE_FILES:
        with open(p, "rb") as f:
            h.update(f.read())
    return h.hexdigest()[:16]


# =========================================================================== точка и материалы
_F3 = None
_LMP = None


def frame3():
    global _F3
    if _F3 is None:
        with open(FRAME3, encoding="utf-8") as f:
            d = json.load(f)
        pt = V.kv3_point()
        t = d["turbine"]["options"]["3"]
        _F3 = dict(pt=pt, stages=t["stages"], n_rpm=float(t["n"]), Dm=float(t["Dm"]))
    return _F3


def lmp():
    global _LMP
    if _LMP is None:
        import disk as DK          # platform/fea/disk.py — только чтение
        _LMP = DK.load_material("in713c")["_lmp"]
    return _LMP


def T_lim_C(sigma_MPa, route):
    """температура металла, °C, при которой ресурс по Ларсону — Миллеру равен LIFE_H при напряжении σ (векторно);
    второй выход — экстраполяция кривой"""
    L = lmp()
    s = np.maximum(np.asarray(sigma_MPa, float), 1.0)
    P = L.P_of_sigma_v(s)
    T = P / (L.C + math.log10(LIFE_H * LIFE_FACTOR)) - 273.15 + ROUTE_MAT[route]["dT_cap"]
    return T, (P < L.Pmin) | (P > L.Pmax)


def life_min_h(sigma_MPa, T_C, route):
    """наименьший ресурс по полю, ч, по минимальной кривой (типовая / LIFE_FACTOR)"""
    life, ex = lmp().life_h_v(np.asarray(sigma_MPa, float), np.asarray(T_C, float) - ROUTE_MAT[route]["dT_cap"])
    return float(np.min(life)) / LIFE_FACTOR, bool(np.any(ex))


def props(T, p):
    """свойства воздуха (vascular.air_props) при постоянном давлении таблицы; ρ — пересчёт на p"""
    pr = V.air_props(np.asarray(T, float), P_TABLE)
    pr = dict(pr)
    pr["rho"] = pr["rho"] * (p / P_TABLE)
    return pr


# =========================================================================== случаи (горячая сторона)
def rotor_sigma(key, s):
    """напряжение в лопатке ротора по относительной высоте s ∈ [0, 1], МПа: центробежное для сужения площади
    A ∝ (1 − (1 − √τ)s)² (как blade_geom.turbine_rotor_blade) + изгиб газом σ_b0·(1 − s)²/(c/c0)³ (оценка)"""
    g = ROTOR[key]
    om = frame3()["n_rpm"] * math.pi / 30.0
    kc = math.sqrt(g["taper"])
    ss = np.linspace(0.0, 1.0, 401)
    A = (1 - (1 - kc) * ss) ** 2
    r = g["rh"] + ss * g["H"]
    integ = _tail_integral(A * r, ss)                          # ∫_s^1 A r ds
    sig_c = g["rho"] * om * om * g["H"] * integ / A / 1e6
    k_ref = g["sig_c_root_ref"] / sig_c[0]                     # подгонка к корню blade_eval (сечения NACA, ≈ 1,4 %)
    c = 1 - (1 - kc) * ss
    sig_b = g["sig_b_root"] * (1 - ss) ** 2 / c ** 3
    sig = np.maximum(K_SIG_ROTOR * (k_ref * sig_c + sig_b), SIGMA_STATIC_MPA)   # к периферии — не ниже неподвижной стенки
    return np.interp(np.asarray(s, float), ss, sig), float(sig_c[0])


def _tail_integral(f, x):
    """∫_x^1 f dx' по трапециям (векторно)"""
    seg = (f[1:] + f[:-1]) / 2 * np.diff(x)
    return np.r_[np.cumsum(seg[::-1])[::-1], 0.0]


def make_case(key, T41_C=1000.0):
    """словарь случая: размеры, поля h_g(X, Y), T_g(X, Y), давление газа у выпусков p_ext(x), давление и температура
    подвода, вращение, предел температуры металла по высоте и маршруту, число стенок на венец"""
    F = frame3()
    pt = F["pt"]
    geo = CG.CASES[key]
    Lx, H = geo["Lx"], geo["H"]
    T3 = pt["T3"]
    T41 = T41_C + 273.15
    dT41 = T41_C - 1000.0
    p4 = pt["p3"] * (1 - pt["dp_comb"])
    sh_bar = float(np.exp(-((np.linspace(0, H, 400) - H / 2) / (0.22 * H)) ** 2).mean())

    def shape(Y):
        return np.exp(-((Y - H / 2) / (0.22 * H)) ** 2) - sh_bar
    C = dict(key=key, T41_C=T41_C, Lx=Lx, H=H, T3=T3, G=pt["G"], omega=0.0, r0=0.0, rad=None, src={})
    if key == "liner":
        a = V.A["liner"]

        def Tg(X, Y):
            x = X / a["Lx"]
            Te = T41 + a["Tg_exit_over_T41"]
            return np.where(x < 0.3, a["Tg_pz"], a["Tg_pz"] + (Te - a["Tg_pz"]) * (x - 0.3) / 0.7)

        def hg(X, Y):
            return np.full_like(X, a["h_conv"])
        p_out = pt["p3"] * (0.99 - a["dp_frac"])
        C.update(kind="liner", Tg=Tg, hg=hg, p_ext=lambda x: np.full_like(np.asarray(x, float), p_out), p_te=p_out,
                 p_hi=pt["p3"] * 0.99, Tc0=T3, rad=a["eps_rad"], n_walls=None, sigma=lambda s: np.full_like(s, SIGMA_STATIC_MPA),
                 src=dict(hot="vascular.liner_case (оценка: газ 1900 K, T41 + 150 K, 400 Вт/(м²·К), ε 0,20)",
                          sigma="90 МПа (≈ 89,6 — наименьшее в данных кривой) — неподвижная стенка (оценка сверху)"))
        return C
    k = 1 if key in ("ngv", "blade1") else 2
    st = F["stages"][k - 1]
    T01 = st["T01_C"] + 273.15 + dT41
    p01 = p4 if k == 1 else p4 / F["stages"][0]["ER"]
    c2 = st["c2"]
    if key in ("ngv", "ngv2"):
        a = V.A["ngv"]
        V1 = a["V1"]

        def Tg(X, Y):
            return T01 + PF[key] * (T41 - T3) * shape(Y)

        def vel(X):
            return V1 + (c2 - V1) * np.clip(X / Lx, 0, 1)

        def p_ext(x):
            Ts = T01 - vel(np.asarray(x, float)) ** 2 / (2 * CPG)
            return p01 * (Ts / T01) ** (GAM / (GAM - 1))

        def hg(X, Y):
            x = np.maximum(X, 1e-5)
            Vx = vel(X)
            Ts = T01 - Vx ** 2 / (2 * CPG)
            p = p01 * (Ts / T01) ** (GAM / (GAM - 1))
            rho = p / (RG * Ts)
            pr = V.gas_props_T(Ts, p01)
            h_t = 0.0296 * (rho * Vx * x / pr["mu"]) ** 0.8 * pr["Pr"] ** (1 / 3) * pr["k"] / x
            pr1 = V.gas_props_T(np.array([T01]), p01)
            rho1 = p01 / (RG * T01)
            ReD = rho1 * V1 * a["D_LE"] / pr1["mu"][0]
            hLE = 1.14 * ReD ** 0.5 * pr1["Pr"][0] ** 0.4 * pr1["k"][0] / a["D_LE"] * F_TU_LE
            xs = math.pi * a["D_LE"] / 4
            h_le = np.full_like(h_t, hLE) if LE_CAP else np.maximum(hLE, h_t)
            return np.where(X < xs, h_le, np.maximum(h_t, hLE * np.exp(-((X - xs) / xs) ** 2)))
        N = int(round(math.pi * F["Dm"] / (a["s_over_c"] * a["chord"])))
        C.update(kind="ngv", Tg=Tg, hg=hg, p_ext=p_ext, p_te=float(p_ext(Lx)), p_hi=pt["p3"] * (1 - FEED_LOSS_NGV), Tc0=T3,
                 n_walls=F_PANEL[key] * N, n_vanes=N, sigma=lambda s: np.full_like(np.asarray(s, float), SIGMA_STATIC_MPA),
                 src=dict(hot="vascular.ngv_case (тот же закон h_g, T_g, p): ступень %d, T01 = %.1f °C, c2 = %.1f м/с, "
                              "неравномерность %.2f (оценка)" % (k, T01 - 273.15, c2, PF[key]),
                          sigma="90 МПа (≈ 89,6 — наименьшее в данных кривой) — неподвижная стенка (оценка сверху)",
                          N="N = π·Dm/(0,8·0,040) — vascular (оценка)",
                          le="зона кромки x < πD/4: цилиндр Frössling ×%.2f (турбулентность потока — гипотеза)" % F_TU_LE))
        return C
    # ---------------- рабочая лопатка (относительная система)
    g = ROTOR[key]
    om = F["n_rpm"] * math.pi / 30.0
    T0r = st["T_rel_rotor_C"] + 273.15 + dT41
    w2, Mw3 = st["w2"], st["M_w3"]
    T2 = T01 - c2 ** 2 / (2 * CPG)                              # статическая за СА (как vascular p_out у выходной кромки)
    p2 = p01 * (T2 / T01) ** (GAM / (GAM - 1))
    T0r_i = T2 + w2 ** 2 / (2 * CPG)
    p0r_in = p2 * (T0r_i / T2) ** (GAM / (GAM - 1))
    w3 = math.sqrt(Mw3 ** 2 * GAM * RG * T0r_i / (1 + Mw3 ** 2 * GAM * RG / (2 * CPG)))
    T03 = st["T03_C"] + 273.15 + dT41
    c3 = c2 * math.cos(math.radians(st["alpha2_deg"]))          # осевой выход (cθ3 = 0)
    p03 = p01 / st["ER"]
    p3s = p03 * ((T03 - c3 ** 2 / (2 * CPG)) / T03) ** (GAM / (GAM - 1))
    p_te_iso = p0r_in * ((T0r_i - w3 ** 2 / (2 * CPG)) / T0r_i) ** (GAM / (GAM - 1))
    kap = p3s / p_te_iso                                         # потери полного давления в роторе — линейно по хорде
    D_LE = D_LE_OVER_C * g["chord"]

    def wv(X):
        return w2 + (w3 - w2) * np.clip(np.asarray(X, float) / Lx, 0, 1)

    def p_ext(x):
        x = np.asarray(x, float)
        Ts = T0r_i - wv(x) ** 2 / (2 * CPG)
        return p0r_in * (1 - (1 - kap) * np.clip(x / Lx, 0, 1)) * (Ts / T0r_i) ** (GAM / (GAM - 1))

    def Tg(X, Y):
        return T0r + PF[key] * (T41 - T3) * shape(Y)

    def hg(X, Y):
        x = np.maximum(X, 1e-5)
        Vx = wv(X)
        Ts = T0r_i - Vx ** 2 / (2 * CPG)
        p = p_ext(X)
        rho = p / (RG * Ts)
        pr = V.gas_props_T(Ts, p0r_in)
        h_t = 0.0296 * (rho * Vx * x / pr["mu"]) ** 0.8 * pr["Pr"] ** (1 / 3) * pr["k"] / x
        pr1 = V.gas_props_T(np.array([T0r]), p0r_in)
        rho1 = p0r_in / (RG * T0r)
        ReD = rho1 * w2 * D_LE / pr1["mu"][0]
        hLE = 1.14 * ReD ** 0.5 * pr1["Pr"][0] ** 0.4 * pr1["k"][0] / D_LE * F_TU_LE
        xs = math.pi * D_LE / 4
        h_le = np.full_like(h_t, hLE) if LE_CAP else np.maximum(hLE, h_t)
        return np.where(X < xs, h_le, np.maximum(h_t, hLE * np.exp(-((X - xs) / xs) ** 2)))
    cp3 = float(props(np.array([T3]), pt["p3"])["cp"][0])
    r_mid = g["rh"] + H / 2
    Tc0 = T3 + (om * r_mid) ** 2 / (2 * cp3)                    # ротальпия: подвод без предзакрутки (cθ = 0)
    p_root = pt["p3"] * (1 - FEED_LOSS_ROT)
    rho_c = float(props(np.array([Tc0]), p_root)["rho"][0])
    p_hi = p_root + rho_c * om ** 2 * (r_mid ** 2 - g["rh"] ** 2) / 2      # подвод (узел 0) на середине высоты
    sig0 = rotor_sigma(key, np.array([0.0]))[1]
    C.update(kind="rotor", Tg=Tg, hg=hg, p_ext=p_ext, p_te=float(p_ext(Lx)), p_hi=p_hi, p_root=p_root, Tc0=Tc0,
             omega=om, r0=g["rh"], n_walls=F_PANEL[key] * g["zt"], zt=g["zt"],
             sigma=lambda s: rotor_sigma(key, s)[0], sig_c_root=sig0,
             src=dict(hot="относительная система: T0rel = %.1f °C (frame3 T_rel_rotor + ΔT41), w2 = %.1f м/с, w3 = %.1f м/с "
                          "(M_w3 %.3f), давление газа у выпусков %.0f кПа (у кромки, w2) … %.0f кПа (выходная кромка, p3 по "
                          "ER ступени), h_g — как vascular (пластина + цилиндр кромки Ø %.1f мм ×%.2f на турбулентность — "
                          "гипотеза), неравномерность %.2f (оценка)" % (T0r - 273.15, w2, w3, Mw3, float(p_ext(0.0)) / 1e3,
                                                                      p3s / 1e3, D_LE * 1e3, F_TU_LE, PF[key]),
                      coolant="подвод через диск без предзакрутки: T_c = T3 + ω²r²/(2cp) (ротальпия), у середины высоты "
                              "%.1f °C; давление у корня (1 − %.2f)·p3 (оценка), накачка в лопатке — в расчёте" % (Tc0 - 273.15, FEED_LOSS_ROT),
                      sigma="центробежное (сужение %.2f; формула даёт в корне %.1f МПа, приведено к %.1f по blade_eval) + "
                            "изгиб газом %.1f МПа в корне ∝ (1 − s)²/(c/c0)³ (оценка); ×%.2f; не ниже %.0f МПа. Быстрая "
                            "оценка, CalculiX не проверено; галтель, полка и теплообмен с полкой не учтены, край у корня "
                            "теплоизолирован"
                            % (g["taper"], sig0, g["sig_c_root_ref"], g["sig_b_root"], K_SIG_ROTOR, SIGMA_STATIC_MPA)))
    return C


def panel(C, nx, ny):
    """сетка стенки: центры ячеек, h_g, T_g"""
    dx, dy = C["Lx"] / nx, C["H"] / ny
    X, Y = np.meshgrid((np.arange(nx) + 0.5) * dx, (np.arange(ny) + 0.5) * dy, indexing="ij")
    return dict(nx=nx, ny=ny, dx=dx, dy=dy, X=X, Y=Y, hg=C["hg"](X, Y), Tg=C["Tg"](X, Y))


def wall_params(route, d_mean):
    R = CG.ROUTES[route]
    t_skin = R["t_min"] + 0.5 * d_mean
    return dict(route=route, k_w=ROUTE_MAT[route]["k_w"], t_skin=t_skin, t_w=t_skin + R["t_min"], eps=R["eps"])


# =========================================================================== сеть → отрезки
def to_segments(net, step):
    """cool_geom.Network → отрезки: узлы сети сохраняются, ломаные режутся на отрезки длиной ≈ step (не короче исходного
    шага точек); рёбра подвода (feed) — один отрезок без теплообмена"""
    nodes = [tuple(map(float, q)) for q in net.nodes]
    a, b, d, kind, larc = [], [], [], [], []
    P0 = np.asarray(nodes, float)
    for e in net.edges:
        kd = {"ch": 0, "feed": 1, "link": 2}[e["kind"]]
        if kd == 1:
            a.append(e["a"]); b.append(e["b"]); d.append(e["d"]); kind.append(1)
            larc.append(float(np.hypot(*(P0[e["b"]] - P0[e["a"]]))))
            continue
        P = np.asarray(e["pts"], float)
        s = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
        Ltot = s[-1]
        n = max(1, int(round(Ltot / step)))
        n = min(n, len(P) - 1) if len(P) > 1 else 1
        t = np.linspace(0.0, Ltot, n + 1)
        Q = np.stack([np.interp(t, s, P[:, 0]), np.interp(t, s, P[:, 1])], 1)
        prev = e["a"]
        for j in range(1, n + 1):
            if j == n:
                cur = e["b"]
            else:
                nodes.append((float(Q[j, 0]), float(Q[j, 1])))
                cur = len(nodes) - 1
            a.append(prev); b.append(cur); d.append(e["d"]); kind.append(kd); larc.append(float(t[j] - t[j - 1]))
            prev = cur
    P = np.asarray(nodes, float)
    a = np.asarray(a, int); b = np.asarray(b, int); d = np.asarray(d, float); kind = np.asarray(kind, int)
    # длина отрезка — по дуге исходной ломаной (трение и площадь теплообмена не теряются при укрупнении), положение
    # элементов теплообмена — по хорде
    Lg = np.asarray(larc, float)
    deg = np.bincount(np.r_[a, b], minlength=len(P))
    outs = np.asarray([o for o in net.outlets], int)
    # отрезок у выпуска: единственный, касающийся узла выпуска
    seg_of = {}
    for i in range(len(a)):
        seg_of.setdefault(int(a[i]), []).append(i)
        seg_of.setdefault(int(b[i]), []).append(i)
    out_seg = np.asarray([seg_of[int(o)][0] for o in outs], int)
    return dict(P=P, a=a, b=b, d=d, kind=kind, Lg=Lg, L=np.maximum(Lg, d), A=math.pi * d ** 2 / 4, nn=len(P), ns=len(a),
                outlets=outs, out_seg=out_seg, deg=deg, multi_out=bool(np.any(deg[outs] > 1)))


# =========================================================================== решатель
def f_rough(Re, rr):
    return V.f_churchill_v(Re, rr)


def nu_v(Re, Pr, rr):
    """Nu: ламинар 4,36; Gnielinski с коэффициентом трения Churchill (с шероховатостью — оценка); переход 2300…4000
    линейно (как vascular.nu_pipe, векторно)"""
    Re = np.asarray(Re, float)

    def gn(R):
        ff = f_rough(R, rr)
        return (ff / 8) * (R - 1000) * Pr / (1 + 12.7 * np.sqrt(ff / 8) * (Pr ** (2 / 3) - 1))
    lam = 4.36
    g4 = gn(np.full_like(Re, 4000.0))
    w = np.clip((Re - 2300) / 1700, 0, 1)
    nu = np.where(Re >= 4000, gn(np.maximum(Re, 4000.0)), (1 - w) * lam + w * g4)
    return np.where(Re <= 2300, lam, nu)


def m_of_dp(dp, rho, mu, D, A, L, rr):
    """расход по перепаду (Дарси — Вейсбах + Churchill с шероховатостью), векторно — по образцу vascular._m_of_dp"""
    adp = np.maximum(np.abs(dp), 1e-9)
    m = A * D ** 2 / (32 * mu * L) * rho * adp
    for _ in range(40):
        Re = m * D / (A * mu)
        f = f_rough(Re, rr)
        g = f * L / D * m ** 2 / (2 * rho * A ** 2) - adp
        f2 = f_rough(Re * (1 + 1e-4), rr)
        slope = np.log(f2 / f) / np.log(1 + 1e-4)
        dg = f * L / D * m / (2 * rho * A ** 2) * (2 + slope)
        mn = np.clip(m - g / dg, 0.2 * m, 5 * m)
        if np.max(np.abs(mn / m - 1)) < 1e-10:
            m = mn
            break
        m = mn
    Re = m * D / (A * mu)
    f = f_rough(Re, rr)
    f2 = f_rough(Re * 1.0001, rr)
    slope = np.log(f2 / f) / np.log(1.0001)
    return np.sign(dp) * m, m / ((2 + slope) * adp)


def hydraulics(S, p_in, po, rho, mu, bf, rr, Ko=None, max_it=60):
    """узловые давления (Ньютон, якобиан — взвешенный лапласиан) с центробежной накачкой bf в отрезках; выпуск —
    потеря Ko·ρV²/2 до давления газа po у выпуска (Ko — дозирование, по умолчанию K_OUT)"""
    a, b, D, L, A = S["a"], S["b"], S["d"], S["L"], S["A"]
    nn, outs, so = S["nn"], S["outlets"], S["out_seg"]
    free = np.arange(1, nn)
    Ko = np.full(len(outs), K_OUT) if Ko is None else Ko

    def m_out(dp, rh_, A_):
        adp = np.maximum(np.abs(dp), 1e-9)
        m = A_ * np.sqrt(2 * rh_ * adp / Ko)
        return np.sign(dp) * m, m / (2 * adp)

    def resid(p):
        m, c = m_of_dp(p[a] - p[b] + bf, rho, mu, D, A, L, rr)
        mo, co = m_out(p[outs] - po, rho[so], A[so])
        R = np.zeros(nn)
        np.add.at(R, a, -m)
        np.add.at(R, b, m)
        np.add.at(R, outs, -mo)
        return R, m, c, mo, co

    def jac(c, co):
        rows = np.concatenate([a, b, a, b, outs])
        cols = np.concatenate([a, b, b, a, outs])
        vals = np.concatenate([c, c, -c, -c, co])
        J = sp.coo_matrix((vals, (rows, cols)), shape=(nn, nn)).tocsr()
        return J[free][:, free].tocsc()
    c0 = A * D ** 2 / (32 * mu * L) * rho
    co0 = A[so] * rho[so] * 10.0 / (Ko * 0.5 * rho[so] * 100.0)
    rhs = np.zeros(nn)
    np.add.at(rhs, b, c0 * bf)
    np.add.at(rhs, a, -c0 * bf)
    np.add.at(rhs, b[a == 0], c0[a == 0] * p_in)
    np.add.at(rhs, a[b == 0], c0[b == 0] * p_in)
    np.add.at(rhs, outs, co0 * po)
    p = np.zeros(nn)
    p[0] = p_in
    p[free] = spla.spsolve(jac(c0, co0), rhs[free])
    R, m, c, mo, co = resid(p)
    nr = np.linalg.norm(R[free])
    res = np.inf
    for it in range(max_it):
        dpn = spla.spsolve(jac(c, co), R[free])
        lam = 1.0
        for _ in range(30):
            pt_ = p.copy()
            pt_[free] += lam * dpn
            Rt, mt, ct, mot, cot = resid(pt_)
            nrt = np.linalg.norm(Rt[free])
            if nrt < nr or lam < 1e-6:
                break
            lam *= 0.5
        p, R, m, c, mo, co, nr = pt_, Rt, mt, ct, mot, cot, nrt
        res = nr / max(np.max(np.abs(m)), 1e-15)
        if res < 1e-7:
            break
    Re = np.abs(m) * D / (A * mu)
    m_in = float(np.sum(m[a == 0]) - np.sum(m[b == 0]))
    return dict(p=p, m=m, mo=mo, Re=Re, m_in=m_in, iters=it + 1, residual=float(res))


def thermal(C, pan, S, W, hyd, pr, rad_lin=None, rad_rhs=None):
    """связанная линейная задача: стенка (nx·ny) + температуры охладителя в узлах сети (смешение) + выходы элементов
    (ε-NTU); накачка ротальпии ω²Δ(r²)/2 входит в элементы"""
    nx, ny, dx, dy = pan["nx"], pan["ny"], pan["dx"], pan["dy"]
    nc, nn = nx * ny, S["nn"]
    P = S["P"]
    m = hyd["m"]
    am = np.abs(m)
    act = am > 1e-12 * max(am.max(), 1e-30)
    sidx = np.nonzero(act)[0]
    a_, b_ = S["a"][sidx], S["b"][sidx]
    up = np.where(m[sidx] >= 0, a_, b_)
    dn = np.where(m[sidx] >= 0, b_, a_)
    cp = pr["cp"][sidx]
    D = S["d"][sidx]
    Re = hyd["Re"][sidx]
    rr = W["eps"] / D
    hc = nu_v(Re, pr["Pr"][sidx], rr) * pr["k"][sidx] / D
    feed = S["kind"][sidx] == 1
    UA = np.where(feed, 0.0, hc * math.pi * D * S["Lg"][sidx])
    hmin = 0.7 * min(dx, dy)
    nsub = np.where(feed, 1, np.maximum(1, np.ceil(S["Lg"][sidx] / hmin).astype(int)))
    E = int(nsub.sum())
    es = np.repeat(np.arange(len(sidx)), nsub)               # элемент → активный отрезок
    start = np.cumsum(nsub) - nsub
    j = np.arange(E) - np.repeat(start, nsub)
    first = j == 0
    last = j == np.repeat(nsub - 1, nsub)
    frac = (j + 0.5) / np.repeat(nsub, nsub)
    xm = P[up[es]] + frac[:, None] * (P[dn[es]] - P[up[es]])
    ci = np.clip((xm[:, 0] / dx).astype(int), 0, nx - 1)
    cj = np.clip((xm[:, 1] / dy).astype(int), 0, ny - 1)
    cell = ci * ny + cj
    mcp = (am[sidx] * cp)[es]
    UAe = UA[es] / nsub[es]
    ee = np.exp(-UAe / mcp)
    Ge = mcp * (1 - ee)
    om = C["omega"]
    if om > 0:
        r = C["r0"] + P[:, 1]
        dh = om * om * (r[dn] ** 2 - r[up] ** 2) / 2 / cp            # рост температуры от накачки на отрезок
        dTe = (dh / nsub)[es]
    else:
        dTe = np.zeros(E)
    o_n, o_e = nc, nc + nn
    N = nc + nn + E
    rows, cols, vals = [], [], []
    rhs = np.zeros(N)
    # стенка: теплопроводность
    kt = W["k_w"] * W["t_w"]
    ii, jj = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
    idc = ii * ny + jj
    for (di, dj, cond) in ((1, 0, kt * dy / dx), (0, 1, kt * dx / dy)):
        msk = (ii + di < nx) & (jj + dj < ny)
        p_ = idc[msk]; q_ = (ii[msk] + di) * ny + (jj[msk] + dj)
        one = np.ones(p_.size)
        rows += [p_, q_, p_, q_]; cols += [q_, p_, p_, q_]; vals += [-cond * one, -cond * one, cond * one, cond * one]
    Ac = dx * dy
    hg_eff = 1.0 / (1.0 / pan["hg"] + W["t_skin"] / W["k_w"])
    rows.append(idc.ravel()); cols.append(idc.ravel()); vals.append((hg_eff * Ac).ravel())
    rhs[:nc] += (hg_eff * pan["Tg"] * Ac).ravel()
    if rad_lin is not None:
        rows.append(idc.ravel()); cols.append(idc.ravel()); vals.append((rad_lin * Ac).ravel())
        rhs[:nc] += (rad_rhs * Ac).ravel()
    # вход элемента: узел (первый элемент) или выход предыдущего
    col_in = np.where(first, o_n + up[es], o_e + np.arange(E) - 1)
    # стенка ← элементы: G (T_w − T_in)
    rows += [cell, cell]; cols += [cell, col_in]; vals += [Ge, -Ge]
    # элементы: T_e − e·T_in − (1 − e)·T_w = dT
    re = o_e + np.arange(E)
    rows += [re, re, re]; cols += [re, col_in, cell]; vals += [np.ones(E), -ee, -(1 - ee)]
    rhs[re] = dTe
    # узлы: Σ ṁ_i (T_last,i) − (Σ ṁ_i) T_n = 0; без притока и узел подвода — T = Tc0
    el = np.nonzero(last)[0]
    s_l = es[el]
    m_l = am[sidx][s_l]
    inflow = np.bincount(dn[s_l], weights=m_l, minlength=nn)
    has = inflow > 0
    has[0] = False
    rows += [o_n + dn[s_l]]; cols += [o_e + el]; vals += [m_l]
    nidx = np.arange(nn)
    rows += [o_n + nidx]; cols += [o_n + nidx]; vals += [np.where(has, -inflow, 1.0)]
    rhs[o_n + nidx] = np.where(has, 0.0, C["Tc0"])
    M = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N)).tocsc()
    x = spla.spsolve(M, rhs)
    Tw = x[:nc].reshape(nx, ny)
    Tn = x[o_n:o_e]
    Te = x[o_e:]
    seg_T = np.full(S["ns"], C["Tc0"])
    sumT = np.bincount(es, weights=Te, minlength=len(sidx))
    seg_T[sidx] = sumT / nsub
    mo = hyd["mo"]
    outs = S["outlets"]
    w = np.maximum(mo, 0)
    Tc_out = float(np.sum(w * Tn[outs]) / w.sum()) if w.sum() > 0 else float(C["Tc0"])
    Q = float(np.sum(Ge * (Tw.ravel()[cell] - x[col_in])))
    return dict(Tw=Tw, seg_T=seg_T, Tc_out=Tc_out, Q_cool_W=Q, n_elem=E)


def solve(C, pan, S, W, p_in, outer=2, Ko=None):
    """одна точка: давление подвода p_in → гидравлика и теплообмен (outer внешних итераций по свойствам)"""
    xo = S["P"][S["outlets"], 0]
    po = C["p_ext"](xo) if callable(C["p_ext"]) else np.full(len(xo), C["p_ext"])
    p_mean = 0.5 * (p_in + C["p_te"])
    Tc_seg = np.full(S["ns"], C["Tc0"] + 50.0)
    rr = W["eps"] / S["d"]
    r2 = (C["r0"] + S["P"][:, 1]) ** 2 if C["omega"] > 0 else None
    Tw = None
    for it in range(outer):
        pr = props(Tc_seg, p_mean)
        bf = pr["rho"] * C["omega"] ** 2 * (r2[S["b"]] - r2[S["a"]]) / 2 if r2 is not None else np.zeros(S["ns"])
        hyd = hydraulics(S, p_in, po, pr["rho"], pr["mu"], bf, rr, Ko)
        rl = rr_ = None
        if C["rad"]:
            Tw_ = Tw if Tw is not None else np.full((pan["nx"], pan["ny"]), 1100.0)
            Tr = pan["Tg"]
            rl = V.SIGMA * C["rad"] * (Tr ** 2 + Tw_ ** 2) * (Tr + Tw_)
            rr_ = rl * Tr
        th = thermal(C, pan, S, W, hyd, pr, rl, rr_)
        Tw = th["Tw"]
        Tc_seg = th["seg_T"]
    a = W["t_skin"] / W["k_w"]
    Ts = (Tw + a * pan["hg"] * pan["Tg"]) / (1 + a * pan["hg"])
    hg_eff = 1.0 / (1.0 / pan["hg"] + W["t_skin"] / W["k_w"])
    qg = hg_eff * (pan["Tg"] - Tw) + (rl * (pan["Tg"] - Tw) if rl is not None else 0.0)
    Q_gas = float(qg.sum() * pan["dx"] * pan["dy"])        # баланс: газ → стенка = стенка → охладитель (проверка сборки)
    vmax = float(np.max(np.abs(hyd["m"]) / (pr["rho"] * S["A"])))
    Mach = vmax / math.sqrt(1.4 * 287.05 * C["Tc0"])
    # запас против заброса газа у каждого выпуска — классическое определение: давление подвода (после дросселя) с накачкой
    # до радиуса выпуска над давлением газа у выпуска. Плотность накачки — консервативно по расчёту: где накачка помогает
    # (выпуск дальше от оси, чем подвод) — наименьшая (наибольшая температура охладителя, наименьшее давление газа), где
    # мешает — наибольшая (Tc0 при p_in). Узловой запас (давление в узле перед выпуском) — для сведения: при дросселе на
    # подводе он ниже, чем у равноценной сети с дозированием на выпусках (README, решение о запасе)
    outs = S["outlets"]
    if C["omega"] > 0:
        r_ = C["r0"] + S["P"][:, 1]
        dr2 = r_[outs] ** 2 - r_[0] ** 2
        rho_lo = float(props(np.array([max(float(np.max(Tc_seg)), C["Tc0"])]), float(np.min(po)))["rho"][0])
        rho_hi = float(props(np.array([C["Tc0"]]), p_in)["rho"][0])
        pump = np.where(dr2 > 0, rho_lo, rho_hi) * C["omega"] ** 2 * dr2 / 2
    else:
        pump = 0.0
    bfm_stat = float(np.min((p_in + pump) / po - 1.0))
    bfm_node = float(np.min(hyd["p"][outs] / po - 1.0))
    return dict(p_in=p_in, m_c=hyd["m_in"], Ts=Ts, T_max=float(Ts.max()), T_min=float(Ts.min()), T_mean=float(Ts.mean()),
                T_spread=float(Ts.max() - Ts.min()), T_std=float(Ts.std()), Tc_out=th["Tc_out"], Q_cool_W=th["Q_cool_W"],
                Q_gas_W=Q_gas, Mach_max=Mach, mo=hyd["mo"], po=po, hyd_res=hyd["residual"], Re_max=float(hyd["Re"].max()),
                bfm_stat=bfm_stat, bfm_node=bfm_node)


def p_floor(C, S, rho_c=None):
    """наименьшее давление подвода без заброса газа без расхода: наибольшее (давление газа у выпуска − накачка до его
    радиуса). Плотность накачки — при температуре охладителя Tc0 + 100 K (как дозирование) и давлении самого порога
    (итерация); прежняя плотность при p_hi и Tc0 завышала накачку в 2,3 раза (ревью 04.12.2026). Порог — начало поиска
    давления; сам запас проверяется в каждой точке поиска с плотностями из расчёта (solve: bfm_stat). rho_c — постоянная
    плотность (калибровка, тесты)"""
    xo = S["P"][S["outlets"], 0]
    po = C["p_ext"](xo)
    if C["omega"] <= 0:
        return float(np.max(po))
    r = C["r0"] + S["P"][:, 1]
    r0 = C["r0"] + S["P"][0, 1]
    dr2 = r[S["outlets"]] ** 2 - r0 ** 2
    if rho_c is None and MARGIN_MODE == "floor_v1":
        rho_c = float(props(np.array([C["Tc0"]]), C["p_hi"])["rho"][0])
    if rho_c is not None:
        return float(np.max(po - rho_c * C["omega"] ** 2 * dr2 / 2))
    pf = float(np.max(po))
    for _ in range(4):
        rho = float(props(np.array([C["Tc0"] + 100.0]), pf)["rho"][0])
        pf = float(np.max(po - rho * C["omega"] ** 2 * dr2 / 2))
    return pf


def tlim_field(C, pan, route):
    y = pan["Y"] - 0.5 * pan["dy"] if TLIM_EDGE else pan["Y"]
    s = np.maximum(y, 0.0) / C["H"]
    sig = C["sigma"](s[0])                       # по высоте
    T, ex = T_lim_C(sig, route)
    return np.broadcast_to(T[None, :] + 273.15, pan["Y"].shape), sig, bool(np.any(ex))


def _demand_points(C):
    d = C.get("_dem")
    if d is None:
        nx, ny = DEM_GRID
        X, Y = np.meshgrid((np.arange(nx) + 0.5) * C["Lx"] / nx, (np.arange(ny) + 0.5) * C["H"] / ny, indexing="ij")
        d = C["_dem"] = dict(P=np.stack([X.ravel(), Y.ravel()], 1), y=Y.ravel(), hg=C["hg"](X, Y).ravel(),
                             Tg=C["Tg"](X, Y).ravel())
    return d


def meter(C, pan, S, W, p_in, Tlim, iters=METER_ITERS, tol=METER_TOL):
    """дозирование выпусков при давлении подвода p_in: K_o ≥ 1 такие, что расход выпуска ∝ теплу его площадки (точки,
    ближайшие к выпуску, × h_g(T_g − T_пред)) — по образцу vascular.meter_outlets; только гидравлика. Спрос считается на
    своей выборке DEM_GRID (предел — по высоте, как в tlim_field), чтобы дозирование не зависело от сетки стенки"""
    from scipy.spatial import cKDTree
    outs = S["outlets"]
    dm = _demand_points(C)
    Tl = np.interp(dm["y"], pan["Y"][0], np.asarray(Tlim)[0])
    q = np.maximum(dm["hg"] * (dm["Tg"] - Tl), 0.0)
    if C["rad"]:
        q = q + V.SIGMA * C["rad"] * np.maximum(dm["Tg"] ** 4 - Tl ** 4, 0.0)
    _, near = cKDTree(S["P"][outs]).query(dm["P"])
    dem = np.bincount(near, weights=q, minlength=len(outs))
    w = dem / max(dem.sum(), 1e-30)
    xo = S["P"][outs, 0]
    po = C["p_ext"](xo)
    p_mean = 0.5 * (p_in + C["p_te"])
    pr = props(np.full(S["ns"], C["Tc0"] + 100.0), p_mean)
    rr = W["eps"] / S["d"]
    if C["omega"] > 0:
        r2 = (C["r0"] + S["P"][:, 1]) ** 2
        bf = pr["rho"] * C["omega"] ** 2 * (r2[S["b"]] - r2[S["a"]]) / 2
    else:
        bf = np.zeros(S["ns"])
    Ko = np.full(len(outs), K_OUT)
    Kmx = k_max_outlets(S)
    dev = np.inf
    for it in range(iters):
        hyd = hydraulics(S, p_in, po, pr["rho"], pr["mu"], bf, rr, Ko)
        mo = np.maximum(hyd["mo"], 1e-15)
        ratio = mo / np.maximum(w * mo.sum(), 1e-15)
        over = ratio > 1
        rel = over & (w > 1e-3 / len(w))              # выпуски без тепловой нагрузки закрываются до K_OUT_MAX — не в счёт
        dev = float(np.max(ratio[rel] - 1)) if rel.any() else 0.0
        if dev < tol:
            break
        Ko = np.clip(Ko * np.where(over, ratio, 1.0) ** 2, K_OUT, Kmx)
    return Ko, dict(iters=it + 1, dev_over=dev, share_unmetered=float(np.mean(Ko <= K_OUT * (1 + 1e-9))), K_max=float(Ko.max()),
                    d_hole_min_mm=float(np.min(hole_d(S, Ko))) * 1e3, n_at_hole_min=int(np.sum(Ko >= Kmx * (1 - 1e-9))))


def k_max_outlets(S):
    """наибольшее K выпуска: отверстие не меньше D_HOLE_MIN, K = (d/d_отв)^4/Cd² (не меньше K_OUT)"""
    d = S["d"][S["out_seg"]]
    return np.clip((d / D_HOLE_MIN) ** 4 / CD_HOLE ** 2, K_OUT, K_OUT_MAX)


def hole_d(S, Ko):
    """эквивалентное дозирующее отверстие выпуска, м: d·(K·Cd²)^(−1/4) (при K = 1 — сам канал)"""
    d = S["d"][S["out_seg"]]
    return np.where(np.asarray(Ko) <= K_OUT * (1 + 1e-9), d, d * (np.asarray(Ko) * CD_HOLE ** 2) ** -0.25)


def min_flow(C, pan, S, W, Tlim, xtol_frac=2e-3, metering=None, bfm=None):
    """наименьший расход: давление подвода между порогом заброса газа без расхода (×(1 + BFM_MIN)) и наибольшим, при
    котором выполнены оба условия — max(T_пов − T_пред) ≤ G_TARGET и запас против заброса у каждого выпуска ≥ BFM_MIN
    (solve: bfm_stat — давление подвода с накачкой при плотностях из расчёта): gc(p) = max(ΔT, BFM_K·(BFM_MIN − bfm_stat)),
    оба члена убывают с давлением. При дозировании K выпусков подбираются
    у нижней границы давления и дальше не меняются. Состояния: floor — у нижней границы оба условия выполнены; limit —
    активен предел температуры; margin — активен запас в узлах; hot — предел не держится и при наибольшем давлении;
    bfm — запаса нет и при наибольшем давлении"""
    metering = METER if metering is None else metering
    bmin = BFM_MIN[C["kind"]] if bfm is None else bfm
    pf = p_floor(C, S)
    lo = pf * (1 + bmin)
    hi = C["p_hi"]
    outer = 3 if C["rad"] else 2                      # излучение (жаровая труба) — на итерацию больше
    out = dict(p_floor=pf, bfm_avail=hi / pf - 1, metering=None, bfm_min=bmin)

    def parts(r):
        dB = BFM_K * (bmin - r["bfm_stat"]) if MARGIN_MODE == "solution" else -1e9
        return float(np.max(r["Ts"] - Tlim)), dB

    def fin(r, status):
        dT, dB = parts(r)
        out.update(r, feasible_T=dT <= T_TOL, feasible_bfm=(dB <= 0.0) and status != "bfm", status=status, g=dT,
                   g_bfm=max(dB / BFM_K, -1.0))
        return out
    if lo >= hi:
        return fin(solve(C, pan, S, W, hi, outer=3), "bfm")
    Ko = None
    if metering:
        Ko, out["metering"] = meter(C, pan, S, W, lo, Tlim)

    def gc(p):
        return max(parts(solve(C, pan, S, W, p, outer=outer, Ko=Ko))) - G_TARGET
    r_hi = solve(C, pan, S, W, hi, outer=outer, Ko=Ko)
    dT_hi, dB_hi = parts(r_hi)
    if max(dT_hi, dB_hi) > G_TARGET:
        r = solve(C, pan, S, W, hi, outer=3, Ko=Ko)
        return fin(r, "hot" if parts(r)[0] > T_TOL else ("bfm" if parts(r)[1] > 0 else "limit"))
    if gc(lo) <= 0:
        p_star, status = lo, "floor"
    else:
        p_star = brentq(gc, lo, hi, xtol=xtol_frac * (hi - lo), rtol=1e-6)
        status = None
    r = solve(C, pan, S, W, p_star, outer=3, Ko=Ko)
    step = 2 * xtol_frac * (hi - lo)
    for _ in range(8):                                # итерации outer=3 чуть теплее поисковых — шаг вверх
        if max(parts(r)) <= T_TOL or p_star >= hi:
            break
        p_star = min(hi, p_star + step)
        step *= 2
        r = solve(C, pan, S, W, p_star, outer=3, Ko=Ko)
    if status is None:
        dT, dB = parts(r)
        status = "limit" if dT >= dB else "margin"
    return fin(r, status)


# =========================================================================== оценка генома
_CASES = {}


def get_case(key, T41, grid="red"):
    k = (key, float(T41), grid)
    if k not in _CASES:
        C = make_case(key, T41)
        nx, ny = (GRID_RED if grid == "red" else GRID_FULL)[key]
        pan = panel(C, nx, ny)
        _CASES[k] = (C, pan)
    return _CASES[k]


def decode(g):
    """cool_geom.decode + маршрут из трёх (литьё, печать, печать + проливка); ген throttle не используется — давление
    подвода подбирается расчётом (наименьший расход при пределе)"""
    g = np.clip(np.asarray(g, float), 0.0, 1.0)
    p = CG.decode(g)
    p["route"] = ROUTES_EVO[CG._pick(g[CG.GI["route"]], len(ROUTES_EVO))]
    return p


def flow_metric(C, m_c):
    if C["kind"] == "liner":
        return m_c / (C["Lx"] * C["H"])                       # кг/(с·м²)
    return 100.0 * C["n_walls"] * m_c / C["G"]                # % G на венец


def evaluate(key, T41, g, grid="red", want_field=False):
    t0 = time.process_time()
    C, pan = get_case(key, T41, grid)
    p = decode(g)
    route = p["route"]
    net = CG.build(key, p)
    chk = CG.checks(net, route)
    chs = net.ch_edges()
    Lw = np.array([CG._plen(e["pts"]) for e in chs])
    dw = np.array([e["d"] for e in chs])
    d_mean = float(np.sum(Lw * dw) / max(Lw.sum(), 1e-12))
    W = wall_params(route, d_mean)
    S = to_segments(net, min(pan["dx"], pan["dy"]))
    Tlim, sig, extrap = tlim_field(C, pan, route)
    viol = dict(chk["viol"])
    xs_ch = np.concatenate([np.asarray(e["pts"])[:, 0] for e in chs])
    meta = dict(arch=p["arch"], route=route, n_outlets=len(net.outlets), n_seg=S["ns"], d_mean_mm=d_mean * 1e3,
                d_min_mm=chk["d_min_mm"], wall_min_mm=chk["wall_min_mm"], T_lim_min_C=float(Tlim.min() - 273.15),
                T_lim_max_C=float(Tlim.max() - 273.15), lmp_extrap=extrap, t_skin_mm=W["t_skin"] * 1e3,
                x_feed_mm=p["x_feed"] * C["Lx"] * 1e3, x_ch_min_mm=float(xs_ch.min()) * 1e3,
                Ld_max=float(np.max(Lw / dw)), L_ch_max_mm=float(Lw.max()) * 1e3)
    try:
        r = min_flow(C, pan, S, W, Tlim)
    except Exception as e:                                    # отказ решателя — недопустимо, причина в мета
        meta["why"] = f"решатель: {type(e).__name__}: {e}"[:200]
        viol["solver"] = 5.0
        cv = float(sum(viol.values()))
        return dict(fitness=-1000.0 - cv, desc=None, objs={}, meta=meta)
    x = flow_metric(C, r["m_c"])
    if r["g"] > T_TOL:
        viol["T"] = r["g"] / 100.0
    if not r["feasible_bfm"]:                                 # запас против заброса (с плотностями из расчёта)
        viol["bfm"] = max(r["g_bfm"], (r["p_floor"] * (1 + BFM_MIN[C["kind"]]) - C["p_hi"]) / C["p_hi"], 0.0) + 0.01
    if r["Mach_max"] > MACH_MAX:
        viol["mach"] = (r["Mach_max"] - MACH_MAX) / MACH_MAX
    n_ing = int(np.sum(r["mo"] <= 0))
    if n_ing:
        viol["ingestion"] = n_ing / max(len(r["mo"]), 1)
    cv = float(sum(viol.values()))
    feasible = cv <= 0
    life, _ = life_min_h(np.broadcast_to(sig[None, :], r["Ts"].shape), r["Ts"] - 273.15, route)
    meta.update(x=x, m_c_kg_s=r["m_c"], p_in_kPa=r["p_in"] / 1e3, p_floor_kPa=r["p_floor"] / 1e3,
                bfm=r["bfm_stat"], bfm_node=r["bfm_node"], bfm_floor=r["p_in"] / r["p_floor"] - 1,
                dp_kPa=(r["p_in"] - C["p_te"]) / 1e3,
                status=r["status"],
                T_max_C=r["T_max"] - 273.15, T_mean_C=r["T_mean"] - 273.15, T_min_C=r["T_min"] - 273.15,
                T_spread=r["T_spread"], T_std=r["T_std"], margin_K=-r["g"], Tc_out_C=r["Tc_out"] - 273.15,
                Q_cool_W=r["Q_cool_W"], Mach_max=r["Mach_max"], Re_max=r["Re_max"], ingest=n_ing, life_min_h=life,
                metering=r.get("metering"),
                viol={k: float(v) for k, v in viol.items()}, cv=cv, feasible=feasible,
                cpu_s=time.process_time() - t0)
    desc = np.array([float(CG.ARCH.index(p["arch"])), float(ROUTES_EVO.index(route)), x, r["T_spread"]])
    fit = -x if feasible else -1000.0 - cv
    out = dict(fitness=float(fit), desc=desc, objs=dict(x=x, T_spread=r["T_spread"]), meta=_round(meta))
    if want_field:
        out.update(net=net, Ts=r["Ts"], pan=pan, Tlim=Tlim, case=C)
    return out


def _round(o):
    if isinstance(o, dict):
        return {k: _round(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_round(v) for v in o]
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, (int, np.integer)):
        return int(o)
    if isinstance(o, (float, np.floating)):
        v = float(o)
        return v if not math.isfinite(v) else float(f"{v:.6g}")
    return o


# =========================================================================== MAP-Elites: острова, части, слияние
def grid_for(key):
    fe = FLOW_EDGES["liner" if key == "liner" else "blade"]
    return AR.GridSpec(["arch", "route", "flow", "spread"],
                       [np.arange(-0.5, len(CG.ARCH), 1.0), np.arange(-0.5, len(ROUTES_EVO), 1.0), fe, SPREAD_EDGES],
                       labels=[list(CG.ARCH), list(ROUTES_EVO),
                               [f"{fe[i]:g}…{fe[i + 1]:g}" if fe[i + 1] < 1e5 else f"≥{fe[i]:g}" for i in range(len(fe) - 1)],
                               [f"{SPREAD_EDGES[i]:g}…{SPREAD_EDGES[i + 1]:g}" if SPREAD_EDGES[i + 1] < 1e5 else f"≥{SPREAD_EDGES[i]:g}"
                                for i in range(len(SPREAD_EDGES) - 1)]])


def baseline_genomes():
    """начальные родители острова 0: прямые каналы, как база vascular (печать: 16 каналов Ø 0,6 мм; литьё — 10 каналов
    наибольшего объёма) и одно ветвление у литья (K = 1)"""
    out = []
    for route_u, n_par, v_eq in ((0.5, 16, 0.16e-3), (1 / 6, 10, 0.40e-3), (5 / 6, 16, 0.16e-3)):
        g = np.zeros(CG.DIM)
        g[CG.GI["arch"]] = 0.1                                    # parallel
        g[CG.GI["n_root"]] = (n_par - 4) / 24.0
        g[CG.GI["v_eq"]] = (v_eq - 0.06e-3) / 0.34e-3
        g[CG.GI["tilt"]] = 0.5
        g[CG.GI["route"]] = route_u
        g[CG.GI["k_murray"]] = 1.0
        g[CG.GI["asym"]] = 0.0
        g[CG.GI["gamma"]] = 0.5
        out.append(g)
    g = out[1].copy()                                             # литьё: 8 деревьев с одним ветвлением
    g[CG.GI["arch"]] = 0.3
    g[CG.GI["n_root"]] = math.log(8) / math.log(16)
    g[CG.GI["depth"]] = 0.1
    out.append(g)
    return out


def case_tag(key, T41):
    return f"{key}_{int(round(T41))}"


class _Pool:
    """подмножество архива как источник родителей (core.archive.make_children нужен только sample_genomes)"""

    def __init__(self, genomes):
        self.G = np.asarray(genomes, float)

    def sample_genomes(self, rng, k):
        return self.G[rng.integers(0, len(self.G), size=k)]


def elite_pool(archive, top_q):
    """пул родителей с упором на допустимость: все допустимые элиты, если их не меньше доли top_q архива; иначе лучшие
    top_q по приспособленности (допустимые впереди, затем — с наименьшей суммой нарушений)"""
    els = sorted(archive.elites.values(), key=lambda e: (-e["fitness"], e["uid"]))
    feas = [e for e in els if e["meta"].get("feasible")]
    n = max(2, int(math.ceil(top_q * len(els))))
    pick = feas if len(feas) >= n else els[:n]
    return _Pool([e["genome"] for e in pick])


def map_elites_fb(evaluate, dim, archive, rng, n_evals, batch, n_init, init, sigma, s_iso, s_line, uid_prefix,
                  feas_frac, top_q):
    """цикл MAP-Elites как core.archive.map_elites (начальные геномы → случайные до n_init → потомки), но доля feas_frac
    потомков каждого пакета — от elite_pool; та же история по пакетам"""
    hist, done = [], 0
    pending = [np.clip(np.asarray(g, float), 0.0, 1.0) for g in (init or [])]

    def run(G):
        nonlocal done
        res = evaluate(G)
        if len(res) != len(G):
            raise RuntimeError("evaluate вернул не столько результатов, сколько геномов")
        for g, r in zip(G, res):
            archive.try_add(g, r.get("fitness"), r.get("desc"), r.get("objs"), r.get("meta"), f"{uid_prefix}{done:09d}")
            done += 1
        b = archive.best()
        hist.append(dict(evals=done, filled=len(archive), coverage=archive.coverage(), best=(b["fitness"] if b else None),
                         feasible=sum(1 for e in archive.elites.values() if e["meta"].get("feasible"))))
    while pending and done < n_evals:
        k = min(batch, len(pending), n_evals - done)
        run(np.stack(pending[:k]))
        pending = pending[k:]
    while done < min(n_init, n_evals) or (len(archive) == 0 and done < n_evals):
        run(rng.random((min(batch, n_evals - done), dim)))
    while done < n_evals:
        k = min(batch, n_evals - done)
        kf = int(round(feas_frac * k)) if len(archive) >= 2 else 0
        G = []
        if kf:
            G.append(AR.make_children(rng, elite_pool(archive, top_q), kf, AR.DEFAULT_OPS, sigma, s_iso, s_line))
        if k - kf:
            G.append(AR.make_children(rng, archive, k - kf, AR.DEFAULT_OPS, sigma, s_iso, s_line))
        run(np.concatenate(G))
    return hist


def island_init(island, rng):
    """начальные геномы острова: остров 0 — базовые сети как есть; остальные — базовые, возмущённые гауссом σ по номеру
    острова (seed_sigma), по n_seed на каждую"""
    me = CONFIG["me"]
    base = baseline_genomes()
    if island == 0:
        return list(base)
    lo, hi = me["seed_sigma"]
    sig = lo + ((island * 0.7548776662466927) % 1.0) * (hi - lo)
    return [AR.gaussian(rng, b, sig) for b in base for _ in range(me["n_seed"])]


def run_island(island, key, T41, n_evals, out_dir=None, parents=None):
    t0, c0 = time.time(), time.process_time()
    me = CONFIG["me"]
    salt = f"{CONFIG['run_key']}|{key}|{int(round(T41))}"
    rng = IS.rng_for(CONFIG["base_seed"], island, salt)
    q = (island * 0.618033988749895) % 1.0
    s_iso = me["s_iso"][0] + q * (me["s_iso"][1] - me["s_iso"][0])
    s_line = me["s_line"][0] + ((island * 0.414213562) % 1.0) * (me["s_line"][1] - me["s_line"][0])
    arch = AR.Archive(grid_for(key))
    init = island_init(island, rng)
    if parents is not None:
        init += [np.asarray(x, float) for x in parents]

    def ev(G):
        res = []
        for gg in G:
            r = evaluate(key, T41, gg)
            res.append(dict(fitness=r["fitness"], desc=r["desc"], objs=r["objs"], meta=r["meta"]))
        return res
    hist = map_elites_fb(ev, CG.DIM, arch, rng, n_evals, batch=me["batch"],
                         n_init=max(me["batch"], int(me["init_frac"] * n_evals)), init=init,
                         sigma=me["sigma"], s_iso=s_iso, s_line=s_line, uid_prefix=f"{case_tag(key, T41)}:{island:05d}:",
                         feas_frac=me["feas_frac"], top_q=me["top_q"])
    feas = sum(1 for e in arch.elites.values() if e["meta"].get("feasible"))
    res = dict(family=CONFIG["family"], case=key, T41_C=T41, island=island,
               seed=IS.island_seed(CONFIG["base_seed"], island, salt), config_hash=config_hash(), code_hash=code_hash(),
               evals=n_evals, s_iso=s_iso, s_line=s_line, archive=arch.to_dict(), feasible_cells=feas,
               hist=hist[-1:] if hist else [],
               trace=[[h["evals"], h["filled"], h["feasible"], h["best"]] for h in hist[::max(1, len(hist) // 10)]],
               seconds=round(time.time() - t0, 2), cpu_seconds=round(time.process_time() - c0, 2))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, f"island_{case_tag(key, T41)}_{island:05d}.json"), "w", encoding="utf-8") as f:
            json.dump(_round(res), f, ensure_ascii=False)
    return res


def _island_job(args):
    island, key, T41, n_evals, out_dir = args
    return run_island(island, key, T41, n_evals, out_dir)


def run_islands(key, T41, islands, n_evals, out_dir, workers=1):
    jobs = [(i, key, T41, n_evals, out_dir) for i in islands]
    if workers <= 1 or len(jobs) <= 1:
        return [_island_job(j) for j in jobs]
    import multiprocessing as mp
    ctx = mp.get_context("fork")
    with ctx.Pool(min(workers, len(jobs))) as pool:
        return pool.map(_island_job, jobs, chunksize=1)     # порядок — по номеру острова


def archive_digest(arch):
    return stable_hash([[list(c), arch.elites[c]["uid"], round(arch.elites[c]["fitness"], 9)] for c in arch.cells()])


def parse_cases(s):
    out = []
    for item in s.split(","):
        k, t = item.split(":")
        if k not in CASE_KEYS:
            raise ValueError(f"случай {k}: нужен один из {CASE_KEYS}")
        out.append((k, float(t)))
    return out


def cmd_part(a):
    """одна часть на машине AWS: острова части по каждому случаю → архив части (слияние своих островов) с манифестом
    островов (номер, зерно, оценки, хэши, отпечаток) → лучшие элиты части. Файлы островов после слияния удаляются."""
    t0 = time.time()
    summary = dict(part=a.part, n_parts=a.n_parts, n_islands=a.n_islands, cases={})
    for key, T41 in parse_cases(a.cases):
        tc = time.time()
        isl = IS.islands_of_part(a.n_islands, a.n_parts, a.part)
        d_isl = os.path.join(a.out, "islands", case_tag(key, T41))
        res = run_islands(key, T41, isl, a.evals, d_isl, a.workers)
        merged, rep = IS.merge_archives(res, isl, config_hash())
        manifest = [dict(island=r["island"], seed=r["seed"], evals=r["evals"], config_hash=r["config_hash"],
                         code_hash=r["code_hash"], digest=archive_digest(AR.Archive.from_dict(r["archive"])),
                         feasible_cells=r["feasible_cells"], seconds=r["seconds"], cpu_seconds=r["cpu_seconds"],
                         trace=r.get("trace")) for r in res]
        # слой C калибровки в масштабе прогона: лучшие допустимые элиты части — на полной сетке (≈ 1–2 с ЦП на элиту)
        ver = None
        vk = int(getattr(a, "verify_k", 0) or 0)
        if vk > 0:
            els_v = [e for e in select_elites(merged, vk)[0] if e["meta"].get("feasible")]
            vs, vr = verify_elites(key, T41, els_v)
            ver = dict(grid_full=GRID_FULL[key], summary=vs, rows=vr)
        pp = os.path.join(a.out, f"part_{case_tag(key, T41)}_{a.part:03d}.json")
        with open(pp, "w", encoding="utf-8") as f:
            json.dump(_round(dict(case=key, T41_C=T41, part=a.part, n_parts=a.n_parts, n_islands=a.n_islands, islands=manifest,
                                  config_hash=config_hash(), code_hash=code_hash(), verify=ver, archive=merged.to_dict())),
                      f, ensure_ascii=False)
        for r in res:
            try:
                os.remove(os.path.join(d_isl, f"island_{case_tag(key, T41)}_{r['island']:05d}.json"))
            except OSError:
                pass
        feas = [e for e in merged.elites.values() if e["meta"].get("feasible")]
        cpu = [m["cpu_seconds"] / max(m["evals"], 1) for m in manifest]
        summary["cases"][case_tag(key, T41)] = dict(
            islands=len(isl), evals=sum(m["evals"] for m in manifest), filled=len(merged), feasible_cells=len(feas),
            best_x=min((-e["fitness"] for e in feas), default=None),
            cpu_s_per_eval=float(np.mean(cpu)) if cpu else None, seconds=round(time.time() - tc, 1),
            verify_full_grid=ver["summary"] if ver else None)
    summary["seconds"] = round(time.time() - t0, 1)
    with open(os.path.join(a.out, f"part_{a.part:03d}_summary.json"), "w", encoding="utf-8") as f:
        json.dump(_round(summary), f, ensure_ascii=False, indent=1)
    print(json.dumps(_round(summary), ensure_ascii=False)[:3000])


def part_files(dirs, tag):
    """файлы частей случая в папках (рекурсивно), без попыток, снятых прерыванием спота: раннер кладёт их в
    runs/<run_id>/_lost/a<N>/<задача>/ (runner.py, platform/aws/README) — как funnel/funnel_l2.py"""
    files = []
    for d in dirs:
        for fp in sorted(glob.glob(os.path.join(d, "**", f"part_{tag}_*.json"), recursive=True)):
            if "_lost" in os.path.normpath(os.path.relpath(fp, d)).split(os.sep):
                continue
            files.append(fp)
    return files


def merge_parts(key, T41, dirs, n_islands, allow_partial=False):
    """слияние архивов частей с контролем полноты по манифестам: объединение островов = range(n_islands), хэш
    конфигурации и кода у всех один, число островов прогона в файлах совпадает с n_islands. Повтор части (два файла с
    одними островами — повтор задачи раннером) с тем же отпечатком островов — один и тот же расчёт, берётся один раз; с
    другим — ошибка (разные прогоны в одной папке), как core.islands.merge_archives. Острова вне range(n_islands) —
    чужие. Слияние «лучший в ячейке» с разрешением равенства по uid ассоциативно — итог равен слиянию всех островов сразу"""
    tag = case_tag(key, T41)
    files = part_files(dirs, tag)
    cfg = config_hash()
    seen, dup_same, dup_diff, bad, foreign, n_isl_bad = {}, [], [], [], [], []
    merged = AR.Archive(grid_for(key))
    n_ev, n_skipped = 0, 0
    vrows = []
    for fp in files:
        with open(fp, encoding="utf-8") as f:
            d = json.load(f)
        if int(d.get("n_islands", n_islands)) != n_islands:
            n_isl_bad.append(os.path.relpath(fp))
        isl = [(int(m["island"]), m) for m in d["islands"]]
        same = [i for i, m in isl if i in seen and seen[i].get("digest") == m.get("digest")]
        diff = [i for i, m in isl if i in seen and seen[i].get("digest") != m.get("digest")]
        if isl and len(same) == len(isl):             # целиком повтор уже взятой части — тот же расчёт
            dup_same += same
            n_skipped += 1
            continue
        ok = True
        if same or diff:                              # частичное совпадение или другое содержимое — несогласованно
            dup_diff += same + diff
            ok = False
        for i, m in isl:
            if m["config_hash"] != cfg:
                bad.append(i); ok = False
            if not (0 <= i < n_islands):
                foreign.append(i); ok = False
            seen.setdefault(i, m)
        if ok or allow_partial:
            vrows += list((d.get("verify") or {}).get("rows") or [])
            A = AR.Archive.from_dict(d["archive"])
            if A.grid.to_dict() != merged.grid.to_dict():
                raise ValueError(f"{fp}: другая сетка признаков")
            for c in A.cells():
                e = A.elites[c]
                merged.try_add(e["genome"], e["fitness"], e["desc"], e["objs"], e["meta"], e["uid"])
            n_ev += sum(int(m["evals"]) for _, m in isl)
    codes = sorted({m["code_hash"] for m in seen.values()})
    missing = [i for i in range(n_islands) if i not in seen]
    rep = dict(case=key, T41_C=T41, parts=len(files), parts_skipped_same=n_skipped, expected=n_islands,
               received=sum(1 for i in seen if 0 <= i < n_islands), missing=missing[:50], n_missing=len(missing),
               duplicates=sorted(set(dup_diff)), duplicates_same=len(set(dup_same)), config_mismatch=sorted(set(bad)),
               foreign=sorted(set(foreign))[:50], n_islands_mismatch=n_isl_bad[:20], code_hashes=codes, evals=n_ev)
    rep["complete"] = not (missing or dup_diff or bad or foreign or n_isl_bad or len(codes) > 1)
    if not rep["complete"] and not allow_partial:
        raise ValueError(f"части неполны или несогласованы: нет островов {len(missing)}, повторы с другим содержимым "
                         f"{len(set(dup_diff))}, чужая конфигурация {len(set(bad))}, чужие острова {len(set(foreign))}, "
                         f"другое число островов в {len(n_isl_bad)} файлах, хэшей кода {len(codes)}")
    rep["filled"] = len(merged)
    rep["feasible_cells"] = sum(1 for e in merged.elites.values() if e["meta"].get("feasible"))
    rep["digest"] = archive_digest(merged)
    if vrows:                                         # проверки частей на полной сетке — поштучно (сумма прячет потерю)
        rep["verify_parts"] = verify_summary(vrows)
    return merged, rep


def cmd_merge_parts(a):
    (key, T41), = parse_cases(a.case)
    arch, rep = merge_parts(key, T41, a.inp, a.n_islands, a.allow_partial)
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(_round(dict(report=rep, archive=arch.to_dict())), f, ensure_ascii=False)
    print(json.dumps(_round(rep), ensure_ascii=False)[:2000])


# =========================================================================== элиты и галерея
def select_elites(arch, k=12):
    """в галерею: по одной лучшей допустимой на (архитектура, маршрут), затем — лучшие по расходу; если допустимых нет —
    наименьшее нарушение"""
    els = list(arch.elites.values())
    feas = [e for e in els if e["meta"].get("feasible")]
    if feas:
        best = {}
        for e in sorted(feas, key=lambda e: (-e["fitness"], e["uid"])):
            best.setdefault((e["meta"]["arch"], e["meta"]["route"]), e)
        out = sorted(best.values(), key=lambda e: (ROUTES_EVO.index(e["meta"]["route"]), -e["fitness"]))
        taken = {e["uid"] for e in out}                  # по uid: словари элит содержат массивы, `in` по ним неоднозначно
        rest = [e for e in sorted(feas, key=lambda e: (-e["fitness"], e["uid"])) if e["uid"] not in taken]
        return (out + rest)[:k], True
    return sorted(els, key=lambda e: (-e["fitness"], e["uid"]))[:k], False


def elite_record(key, T41, e):
    m = e["meta"]
    return _round(dict(uid=e["uid"], cell=list(e["cell"]), fitness=e["fitness"], arch=m.get("arch"), route=m.get("route"),
                       alloy=ROUTE_MAT[m.get("route", "cast")]["alloy"], x=m.get("x"), T_max_C=m.get("T_max_C"),
                       T_mean_C=m.get("T_mean_C"), T_spread=m.get("T_spread"), T_lim_min_C=m.get("T_lim_min_C"),
                       dp_kPa=m.get("dp_kPa"), bfm=m.get("bfm"), Mach_max=m.get("Mach_max"), n_outlets=m.get("n_outlets"),
                       d_min_mm=m.get("d_min_mm"), wall_min_mm=m.get("wall_min_mm"), life_min_h=m.get("life_min_h"),
                       status=m.get("status"), feasible=m.get("feasible"), viol=m.get("viol"), genes=decode(e["genome"]),
                       g=np.asarray(e["genome"]).tolist()))


def render_gallery(key, T41, elites, path, title=None, near=False, grid="full"):
    """галерея развёрток: поле температуры горячей поверхности (общая шкала), каналы (толщина ∝ диаметру), выпуски,
    место наименьшего запаса до предела (крест); подпись — архитектура, маршрут, расход, T_max и предел. Поле и числа —
    на проверочной сетке (grid="full"): на сокращённой расход элиты бывает занижен до 14,5 % (калибровка, слой B)"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.patheffects as pe
    if not elites:
        return None
    C = make_case(key, T41)
    rs = [evaluate(key, T41, e["genome"], grid=grid, want_field=True) for e in elites]
    n = len(rs)
    nc = min(4, n)
    nr = int(math.ceil(n / nc))
    asp = C["H"] / C["Lx"]
    w = 4.2
    fig, axs = plt.subplots(nr, nc, figsize=(w * nc + 1.2, nr * (w * asp + 1.25) + 0.7), squeeze=False)
    vmin = min(float(r["Ts"].min()) for r in rs) - 273.15
    vmax = max(float(r["Ts"].max()) for r in rs) - 273.15
    unit = "% G" if C["kind"] != "liner" else "кг/(с·м²)"
    im = None
    for ax, r in zip(axs.ravel(), rs):
        net, Ts, m = r["net"], r["Ts"], r["meta"]
        ext = [0, C["Lx"] * 1e3, 0, C["H"] * 1e3]
        im = ax.imshow((Ts - 273.15).T, origin="lower", extent=ext, cmap="magma", aspect="equal", vmin=vmin, vmax=vmax)
        chs = net.ch_edges()
        dmax = max(ch["d"] for ch in chs)
        for ch in chs:                       # светлая середина + чёрная обводка: видно и на тёмном, и на светлом конце шкалы
            P = ch["pts"] * 1e3
            lw = 0.5 + 1.6 * ch["d"] / dmax
            link = ch["kind"] != "ch"
            ax.plot(P[:, 0], P[:, 1], color="#a8ffa8" if link else "#8fdcff", lw=lw, ls=(0, (2, 1.2)) if link else "-",
                    solid_capstyle="round", path_effects=[pe.Stroke(linewidth=lw + 1.1, foreground="black"), pe.Normal()])
        xo = net.P[net.outlets] * 1e3
        ax.plot(xo[:, 0], xo[:, 1], "o", ms=3.0, mfc="white", mec="black", mew=0.6)
        k = int(np.argmax(Ts - r["Tlim"]))
        X, Y = r["pan"]["X"].ravel()[k] * 1e3, r["pan"]["Y"].ravel()[k] * 1e3
        ax.plot([X], [Y], "X", ms=8, mfc="#00ff66", mec="black", mew=0.9)
        lim = (f"{m['T_lim_min_C']:.0f}" if abs(m["T_lim_max_C"] - m["T_lim_min_C"]) < 1
               else f"{m['T_lim_min_C']:.0f}…{m['T_lim_max_C']:.0f}")
        bad = "" if m.get("feasible") else "\nНЕДОПУСТИМО: " + ", ".join(sorted(m.get("viol", {})))[:46]
        ax.set_title(f"{CG.ARCH_RU[m['arch']]} · {m['route']} ({ROUTE_MAT[m['route']]['profile']} профиль)\n"
                     f"расход {m.get('x', float('nan')):.3g} {unit}; T_max {m.get('T_max_C', float('nan')):.0f} °C; "
                     f"предел {lim} °C{bad}", fontsize=7.4)
        ax.set_xlabel("x, мм (от входной кромки)" if C["kind"] != "liner" else "x, мм (по оси камеры)", fontsize=7)
        ax.set_ylabel("y, мм (от втулки)" if C["kind"] == "rotor" else ("y, мм (по высоте)" if C["kind"] == "ngv"
                                                                        else "y, мм (по окружности)"), fontsize=7)
        ax.tick_params(labelsize=6)
    for ax in axs.ravel()[n:]:
        ax.axis("off")
    cb = fig.colorbar(im, ax=axs, shrink=0.9, pad=0.012, fraction=0.03)
    cb.set_label("температура горячей поверхности, °C", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    fig.suptitle((title or f"Сети охлаждения: {CG.CASES[key]['title']}, T41 = {T41:.0f} °C")
                 + (" — допустимых нет, показаны ближайшие" if near else "")
                 + f"\nсетка стенки {GRID_FULL[key][0]} × {GRID_FULL[key][1]} (проверочная)" * (grid == "full")
                 + "\nканалы — голубые линии (толщина ∝ диаметру), перемычки петель — зелёный пунктир, выпуски — белые кружки,"
                   "\nзелёный крест — наименьший запас до предела ресурса 25 000 ч (минимальная кривая ≈ типовая ×2 по сроку, оценка)"
                 + ("" if C["kind"] == "liner" else "; расход в % G — доля расхода компрессора на венец (все лопатки, обе стороны)"),
                 fontsize=9)
    fig.savefig(path, dpi=110, bbox_inches="tight")
    plt.close(fig)
    return path


def cmd_gallery(a):
    (key, T41), = parse_cases(a.case)
    with open(a.merged, encoding="utf-8") as f:
        d = json.load(f)
    arch = AR.Archive.from_dict(d["archive"])
    els, ok = select_elites(arch, a.k)
    render_gallery(key, T41, els, a.out, near=not ok)
    print(a.out)


def verify_elites(key, T41, els):
    """проверка отобранных элит на полной сетке (GRID_FULL): тот же расчёт, мельче стенка и отрезки; сколько элит
    перестали быть допустимыми и насколько сдвинулся расход — «сумма прячет потерю»"""
    rows = []
    for e in els:
        m0 = e["meta"]
        m = evaluate(key, T41, e["genome"], grid="full")["meta"]
        r = dict(uid=e["uid"], arch=m0.get("arch"), route=m0.get("route"), x_red=m0.get("x"), x_full=m.get("x"),
                 feasible_red=bool(m0.get("feasible")), feasible_full=bool(m.get("feasible")),
                 T_max_red_C=m0.get("T_max_C"), T_max_full_C=m.get("T_max_C"), status_full=m.get("status"),
                 viol_full=m.get("viol"))
        if r["x_red"] and r["x_full"]:
            r["dx_rel"] = r["x_red"] / r["x_full"] - 1
        rows.append(_round(r))
    return verify_summary(rows), rows


def verify_summary(rows):
    """сводка проверки элит на полной сетке: сколько допустимых на сокращённой остались допустимыми, сдвиг расхода"""
    fr = [r for r in rows if r["feasible_red"]]
    dx = np.array([r["dx_rel"] for r in fr if r["feasible_full"] and "dx_rel" in r])
    dT = [r["T_max_red_C"] - r["T_max_full_C"] for r in rows
          if r.get("T_max_red_C") is not None and r.get("T_max_full_C") is not None]
    summ = dict(n=len(rows), feasible_red=len(fr), still_feasible_full=sum(1 for r in fr if r["feasible_full"]),
                lost_on_full=[r["uid"] for r in fr if not r["feasible_full"]][:50],
                n_lost_on_full=sum(1 for r in fr if not r["feasible_full"]),
                gained_on_full=sum(1 for r in rows if r["feasible_full"] and not r["feasible_red"]),
                dT_max_mean=float(np.mean(dT)) if dT else None,
                dx_rel_mean=float(dx.mean()) if dx.size else None, dx_rel_min=float(dx.min()) if dx.size else None,
                dx_rel_max=float(dx.max()) if dx.size else None, n_red_lower_2pct=int(np.sum(dx < -0.02)))
    return _round(summ)


def cmd_verify(a):
    (key, T41), = parse_cases(a.case)
    with open(a.merged, encoding="utf-8") as f:
        d = json.load(f)
    arch = AR.Archive.from_dict(d["archive"])
    els = sorted([e for e in arch.elites.values() if a.include_infeasible or e["meta"].get("feasible")],
                 key=lambda e: (-e["fitness"], e["uid"]))
    if a.k > 0:
        els = els[:a.k]
    summ, rows = verify_elites(key, T41, els)
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(dict(case=case_tag(key, T41), grid_full=GRID_FULL[key], config_hash=config_hash(), code_hash=code_hash(),
                       summary=summ, rows=rows), f, ensure_ascii=False, indent=1)
    print(json.dumps(summ, ensure_ascii=False))


# =========================================================================== калибровка: сокращённый против полного
def to_vascular_net(net):
    """cool_geom.Network → vascular.Net: каждая пара соседних точек ломаной — отрезок (vascular сам делит на элементы)"""
    n = V.Net("cg_" + net.p["arch"])
    for q in net.nodes:
        n.node(float(q[0]), float(q[1]))
    n.manifold_segs = []
    for e in net.edges:
        if e["kind"] == "feed":
            n.add(e["a"], e["b"], 50 * 1e-3)
            n.manifold_segs.append(len(n.seg) - 1)
            continue
        P = np.asarray(e["pts"], float)
        prev = e["a"]
        for j in range(1, len(P)):
            cur = e["b"] if j == len(P) - 1 else n.node(float(P[j, 0]), float(P[j, 1]))
            n.add(prev, cur, float(e["d"]))
            prev = cur
    n.outlets = list(net.outlets)
    return n


def full_vascular(C, net, W, p_in, T_lim=None):
    """полный расчёт vascular.evaluate (сетка GRID_FULL, гладкие каналы — как в vascular); при T_lim — ещё и
    vascular.min_flow_for_limit"""
    nx, ny = GRID_FULL[C["key"]]
    pnl = V.Panel(C["Lx"], C["H"], nx, ny, W["k_w"], W["t_w"], C["hg"], C["Tg"], t_skin=W["t_skin"])
    if C["rad"]:
        pnl.rad = (C["rad"], pnl.Tg)
    vn = to_vascular_net(net)
    p_out = C["p_ext"] if C["kind"] != "liner" else C["p_te"]
    r = V.evaluate(pnl, vn, p_in, p_out, C["Tc0"], outer=3)
    out = dict(m_c=r["m_c"], T_max=r["T_max"], T_mean=r["T_mean"], T_spread=r["T_spread"])
    if T_lim is not None:
        # тот же поиск, что min_flow (нижняя граница — порог заброса × (1 + BFM_MIN), без дозирования), но каждая точка —
        # vascular.evaluate; vascular.min_flow_for_limit идёт до порога × (1 + 1e-5), где выпуски у входной кромки
        # меняют направление и vascular.thermal отказывает («сеть не дерево»)
        lo = V.p_floor(vn, p_out) * (1 + BFM_MIN[C["kind"]])
        hi = C["p_hi"]

        def g(p):
            return V.evaluate(pnl, vn, p, p_out, C["Tc0"], outer=2)["T_max"] - T_lim
        if g(hi) > 0:
            out["min_flow"] = dict(feasible=False, m_c=None, p_in=None)
        elif g(lo) <= 0:
            out["min_flow"] = dict(feasible=True, m_c=V.evaluate(pnl, vn, lo, p_out, C["Tc0"], outer=3)["m_c"], p_in=lo,
                                   status="floor")
        else:
            ps = brentq(g, lo, hi, xtol=2e-3 * (hi - lo), rtol=1e-6)
            out["min_flow"] = dict(feasible=True, m_c=V.evaluate(pnl, vn, ps, p_out, C["Tc0"], outer=3)["m_c"], p_in=ps,
                                   status="limit")
        out["min_flow"].update(lo=lo, hi=hi)
    return out


def min_flow_bounds(C, pan, S, W, T_lim, lo, hi):
    """слой A калибровки: тот же поиск, что у full_vascular (те же границы давления, только тепловой предел T_lim, без
    дозирования и запаса против заброса), но каждая точка — сокращённый решатель: сравнивается тепловая часть решателя,
    а не правила поиска (у min_flow порог без расхода и запас против заброса свои, у vascular их нет)"""
    def g(p):
        return solve(C, pan, S, W, p, outer=2)["T_max"] - T_lim
    if g(hi) > 0:
        return dict(feasible=False, feasible_T=False, m_c=None, p_in=None, status="hot")
    if g(lo) <= 0:
        return dict(feasible=True, feasible_T=True, m_c=solve(C, pan, S, W, lo, outer=3)["m_c"], p_in=lo, status="floor")
    ps = brentq(g, lo, hi, xtol=2e-3 * (hi - lo), rtol=1e-6)
    return dict(feasible=True, feasible_T=True, m_c=solve(C, pan, S, W, ps, outer=3)["m_c"], p_in=ps, status="limit")


def calib_sample(key, n, seed=7):
    """геномы для калибровки: деревья без петель (полный решатель vascular — только дерево), умеренный размер сети,
    все архитектуры по кругу; маршрут печать (ε в полном решателе нет — сравнение при ε = 0)"""
    rng = np.random.default_rng(seed)
    out = []
    arches = [0.1, 0.3, 0.5, 0.7]               # parallel, dichotomous, fishbone, htree
    tries = 0
    while len(out) < n and tries < 50 * n:
        tries += 1
        g = rng.random(CG.DIM)
        g[CG.GI["arch"]] = arches[len(out) % len(arches)]
        g[CG.GI["route"]] = 0.5
        p = decode(g)
        net = CG.build(key, p)
        npts = sum(len(e["pts"]) for e in net.edges)
        if npts > 1400:
            continue
        out.append(g)
    return out


def cmd_calib(a):
    """сокращённый решатель (GRID_RED, отрезки ≈ ячейка) против полного vascular.evaluate (GRID_FULL, точки ломаной)
    при одном давлении подвода; на части — ещё и наименьший расход при постоянном пределе (vascular.min_flow_for_limit)"""
    t0 = time.time()
    res = dict(title="Калибровка сокращённого решателя evo_flow по полному vascular.evaluate", date=time.strftime("%Y-%m-%d"),
               method=("одна и та же сеть cool_geom и одни граничные условия; сокращённый — сетка " + json.dumps(GRID_RED)
                       + ", ε-NTU по элементам ≈ 0,7 ячейки; полный — vascular.evaluate на " + json.dumps(GRID_FULL)
                       + ", элементы 0,5 ячейки; каналы гладкие (в vascular шероховатости нет), без вращения; у рабочей "
                       "лопатки полный — этот же решатель на полной сетке (вращения в vascular нет)"),
               tlim_mode=a.tlim, sample=a.sample, src=[os.path.basename(x) for x in (a.src or [])], cases={})
    for key in a.cases.split(","):
        C_red, pan = get_case(key, a.T41, "red")
        rows = []
        # calib — случайные деревья печати (почти у всех горячее пятно вне каналов: T_max мало зависит от расхода, окно
        # T_max узкое, и сравнение наименьшего расхода плохо обусловлено); elites — возмущённые допустимые элиты (как
        # calib-obj --sample elites), у которых предел держат каналы
        G = calib_sample(key, a.n, seed=a.seed) if a.sample == "calib" else obj_sample(key, a.n, seed=a.seed, mode="elites",
                                                                                       src=a.src)
        for i, g in enumerate(G):
            p = decode(g)
            net = CG.build(key, p)
            chs = net.ch_edges()
            Lw = np.array([CG._plen(e["pts"]) for e in chs]); dw = np.array([e["d"] for e in chs])
            W = wall_params(p["route"], float(np.sum(Lw * dw) / Lw.sum()))
            W["eps"] = 0.0
            S = to_segments(net, min(pan["dx"], pan["dy"]))
            rho_c = float(props(np.array([C_red["Tc0"]]), C_red["p_hi"])["rho"][0])
            pf = p_floor(C_red, S, rho_c)
            # давление: середина между порогом и наибольшим (по логарифму перепада) — типичный режим поиска
            frac = [0.15, 0.4, 1.0][i % 3]
            p_in = pf + frac * (C_red["p_hi"] - pf)
            tr = time.process_time()
            rr = solve(C_red, pan, S, W, p_in, outer=3)
            t_red = time.process_time() - tr
            tf = time.process_time()
            want_mf = i < a.n_minflow
            rot = C_red["kind"] == "rotor"
            # предел для сравнения наименьшего расхода (постоянный, один для обоих решателей): plus30 — T_max при наибольшем
            # давлении + 30 K (часто срабатывает порог заброса — сравнивается гидравлика); mid — середина между T_max при
            # наибольшем давлении и у порога (предел активен — сравнивается тепловая часть поиска)
            # route — предел литья при напряжении случая (неподвижные стенки: 90 МПа, постоянный; рабочая — по высоте), как
            # в переборе. Окно T_lo − T_hi (T_max у нижней границы и при наибольшем давлении, сокращённый) — обусловленность
            # обратной задачи: при узком окне сдвиг T_max на доли кельвина меняет наименьший расход в разы
            T_lim_const, T_hi, T_lo = None, None, None
            if want_mf and (a.tlim == "mid" or not rot):
                T_hi = solve(C_red, pan, S, W, C_red["p_hi"], outer=3)["T_max"]
                T_lo = solve(C_red, pan, S, W, pf * (1 + BFM_MIN[C_red["kind"]]), outer=3)["T_max"]
                if a.tlim == "mid":
                    T_lim_const = 0.5 * (T_hi + T_lo)
                elif a.tlim == "route":
                    T_lim_const = float(tlim_field(C_red, pan, "cast")[0].min())
                else:
                    T_lim_const = T_hi + 30.0
            try:
                if rot:                                   # вращения в vascular нет: полный = этот же решатель на GRID_FULL
                    Cf, panf = get_case(key, a.T41, "full")
                    Sf = to_segments(net, 0.5 * min(panf["dx"], panf["dy"]))
                    rf = solve(Cf, panf, Sf, W, p_in, outer=3)
                    fr = dict(m_c=rf["m_c"], T_max=rf["T_max"], T_mean=rf["T_mean"], T_spread=rf["T_spread"])
                    if want_mf:
                        Tlf = tlim_field(Cf, panf, "cast")[0] if T_lim_const is None else np.full(panf["X"].shape, T_lim_const)
                        mf_ = min_flow(Cf, panf, Sf, W, Tlf, metering=False)
                        fr["min_flow"] = dict(feasible=bool(mf_["feasible_T"]) and mf_["status"] != "hot", m_c=mf_["m_c"],
                                              p_in=mf_["p_in"])
                else:
                    fr = full_vascular(C_red, net, W, p_in, T_lim=T_lim_const if want_mf else None)
            except Exception as e:
                rows.append(dict(i=i, arch=p["arch"], error=f"{type(e).__name__}: {e}"[:160]))
                print(key, i, p["arch"], "ошибка полного решателя:", rows[-1]["error"], flush=True)
                continue
            t_full = time.process_time() - tf
            row = dict(i=i, arch=p["arch"], n_seg_red=S["ns"], p_in_kPa=p_in / 1e3,
                       red=dict(m_c=rr["m_c"], T_max=rr["T_max"], T_mean=rr["T_mean"], T_spread=rr["T_spread"]),
                       full=dict(m_c=fr["m_c"], T_max=fr["T_max"], T_mean=fr["T_mean"], T_spread=fr["T_spread"]),
                       cpu_red_s=t_red, cpu_full_s=t_full)
            row["dT_max"] = rr["T_max"] - fr["T_max"]
            row["dT_mean"] = rr["T_mean"] - fr["T_mean"]
            row["dm_rel"] = rr["m_c"] / fr["m_c"] - 1
            row["dspread"] = rr["T_spread"] - fr["T_spread"]
            if want_mf:
                if rot and T_lim_const is None:
                    Tl = tlim_field(C_red, pan, "cast")[0]
                    mr = min_flow(C_red, pan, S, W, Tl, metering=False)
                elif rot:                                 # тот же поиск, что у полного (этот же решатель на GRID_FULL)
                    Tl = np.full(pan["X"].shape, T_lim_const)
                    mr = min_flow(C_red, pan, S, W, Tl, metering=False)
                else:                                     # тот же поиск, что у full_vascular: те же границы, только предел
                    Tl = np.full(pan["X"].shape, T_lim_const)
                    mr = min_flow_bounds(C_red, pan, S, W, T_lim_const, fr["min_flow"]["lo"], fr["min_flow"]["hi"])
                mf = fr["min_flow"]
                sens = None
                if T_lim_const is not None and mr["status"] == "limit":
                    lo_s = fr["min_flow"]["lo"] if not rot else p_floor(C_red, S) * (1 + BFM_MIN[C_red["kind"]])
                    hi_s = fr["min_flow"]["hi"] if not rot else C_red["p_hi"]
                    m_m = min_flow_bounds(C_red, pan, S, W, T_lim_const - 1.0, lo_s, hi_s)
                    m_p = min_flow_bounds(C_red, pan, S, W, T_lim_const + 1.0, lo_s, hi_s)
                    m_0 = min_flow_bounds(C_red, pan, S, W, T_lim_const, lo_s, hi_s)
                    if m_m["feasible"] and m_p["feasible"] and m_0["m_c"]:
                        sens = (m_m["m_c"] - m_p["m_c"]) / (2.0 * m_0["m_c"])
                row["minflow"] = dict(T_lim_C=float(Tl.min()) - 273.15, red=dict(feasible=bool(mr["feasible_T"]) and mr["status"] != "hot",
                                                                             m_c=mr["m_c"], status=mr["status"], p_in=mr["p_in"]),
                                      full=dict(feasible=mf["feasible"], m_c=mf["m_c"], p_in=mf["p_in"], status=mf.get("status")),
                                      T_hi_C=None if T_hi is None else T_hi - 273.15,
                                      window_K=None if T_hi is None else T_lo - T_hi, dm_rel_per_K=sens)
                if mf["feasible"] and mr["status"] != "hot":
                    row["minflow"]["dm_rel"] = mr["m_c"] / mf["m_c"] - 1
            rows.append(row)
            print(key, i, p["arch"], f"dT_max {row['dT_max']:+.1f} K, dm {100 * row['dm_rel']:+.2f} %, "
                  f"cpu {t_red:.2f}/{t_full:.2f} s", row.get("minflow", {}).get("dm_rel"), flush=True)
        ok = [r for r in rows if "dT_max" in r]
        mfs = [r["minflow"]["dm_rel"] for r in ok if "minflow" in r and "dm_rel" in r["minflow"]]
        verdict = [r for r in ok if "minflow" in r]
        agree = sum(1 for r in verdict if r["minflow"]["red"]["feasible"] == r["minflow"]["full"]["feasible"])
        summ = dict(n=len(ok), n_err=len(rows) - len(ok),
                    dT_max_mean=float(np.mean([r["dT_max"] for r in ok])) if ok else None,
                    dT_max_absmax=float(np.max(np.abs([r["dT_max"] for r in ok]))) if ok else None,
                    dT_max_sd=float(np.std([r["dT_max"] for r in ok])) if ok else None,
                    dT_mean_mean=float(np.mean([r["dT_mean"] for r in ok])) if ok else None,
                    dm_rel_mean=float(np.mean([r["dm_rel"] for r in ok])) if ok else None,
                    dm_rel_absmax=float(np.max(np.abs([r["dm_rel"] for r in ok]))) if ok else None,
                    dspread_mean=float(np.mean([r["dspread"] for r in ok])) if ok else None,
                    dspread_absmax=float(np.max(np.abs([r["dspread"] for r in ok]))) if ok else None,
                    minflow_n=len(verdict), minflow_verdict_agree=agree,
                    # состояние поиска у сокращённого: floor — расход задаёт порог заброса (сверяется гидравлика), limit —
                    # активен тепловой предел, hot — предел не держится (обе стороны недопустимы)
                    minflow_states={st: sum(1 for r in verdict if r["minflow"]["red"]["status"] == st)
                                    for st in sorted({r["minflow"]["red"]["status"] for r in verdict})},
                    minflow_dm_rel_mean=float(np.mean(mfs)) if mfs else None,
                    minflow_dm_rel_absmax=float(np.max(np.abs(mfs))) if mfs else None,
                    minflow_red_feasible_full_not=sum(1 for r in verdict if r["minflow"]["red"]["feasible"]
                                                      and not r["minflow"]["full"]["feasible"]),
                    minflow_full_feasible_red_not=sum(1 for r in verdict if r["minflow"]["full"]["feasible"]
                                                      and not r["minflow"]["red"]["feasible"]),
                    minflow_window_K=[float(np.min(wk)), float(np.median(wk)), float(np.max(wk))] if (wk := [
                        r["minflow"]["window_K"] for r in verdict if r["minflow"].get("window_K") is not None]) else None,
                    minflow_dm_rel_per_K=[float(np.min(sk)), float(np.median(sk)), float(np.max(sk))] if (sk := [
                        r["minflow"]["dm_rel_per_K"] for r in verdict if r["minflow"].get("dm_rel_per_K") is not None]) else None,
                    cpu_red_mean_s=float(np.mean([r["cpu_red_s"] for r in ok])) if ok else None,
                    cpu_full_mean_s=float(np.mean([r["cpu_full_s"] for r in ok])) if ok else None)
        res["cases"][key] = dict(T41_C=a.T41, summary=summ, rows=rows)
        print(key, json.dumps(_round(summ), ensure_ascii=False), flush=True)
    res["seconds"] = round(time.time() - t0, 1)
    res["code_hash"] = code_hash()
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(_round(res), f, ensure_ascii=False, indent=1)


def obj_sample(key, n, seed=11, mode="spread", src=None):
    """геномы для калибровки целевой величины. spread — все архитектуры (с петлями) и все маршруты по кругу + четыре
    базовых (в основном недопустимые: проверка вердикта); near — базовые сети, возмущённые гауссом σ 0,02…0,10 по кругу
    (без отбора по результату — иначе «полный допустим, сокращённый нет» не увидеть): проверка расхода на допустимых"""
    rng = np.random.default_rng(seed)
    base = [np.asarray(g, float) for g in baseline_genomes()]
    if mode == "elites":
        # центры — допустимые элиты из файлов src (flow_mini_results.json: cases.*.elites[].g; merged_*.json: archive) того
        # же вида стенки (ngv2 — элиты ngv, blade2 — элиты blade1) и базовая литая сеть; возмущение σ 0,005…0,03 по кругу
        kind = {"ngv2": "ngv", "blade2": "blade1"}.get(key, key)
        cen = [base[1]]
        for fp in (src or []):
            with open(fp, encoding="utf-8") as f:
                d = json.load(f)
            if "archive" in d:
                cen += [np.asarray(e["genome"], float) for e in d["archive"]["elites"]
                        if e["meta"].get("feasible") and e["uid"].split(":")[0].split("_")[0] == kind]
            for c in d.get("cases", {}).values():
                if c.get("case") == kind:
                    cen += [np.asarray(e["g"], float) for e in c.get("elites", []) if e.get("feasible")]
        sig = (0.005, 0.01, 0.02, 0.03)
        return [AR.gaussian(rng, cen[i % len(cen)], sig[(i // len(cen)) % len(sig)]) for i in range(n)]
    if mode == "near":
        return [AR.gaussian(rng, base[i % len(base)], 0.02 + 0.08 * i / max(n - 1, 1)) for i in range(n)]
    out = list(base)
    i = 0
    while len(out) < n:
        g = rng.random(CG.DIM)
        g[CG.GI["arch"]] = (i % len(CG.ARCH) + 0.5) / len(CG.ARCH)
        g[CG.GI["route"]] = ((i // len(CG.ARCH)) % len(ROUTES_EVO) + 0.5) / len(ROUTES_EVO)
        i += 1
        net = CG.build(key, decode(g))
        if sum(len(e["pts"]) for e in net.edges) > 2500:
            continue
        out.append(g)
    return out[:n]


def obj_summary(rows):
    ok = [r for r in rows if "red" in r]
    both = [r for r in ok if r["red"]["feasible"] and r["full"]["feasible"]]
    dx = np.array([r["red"]["x"] / r["full"]["x"] - 1 for r in both]) if both else np.zeros(0)
    dT = np.array([r["red"]["T_max_C"] - r["full"]["T_max_C"] for r in ok])
    return _round(dict(
        n=len(ok), n_err=len(rows) - len(ok), both_feasible=len(both),
        verdict_agree=sum(1 for r in ok if r["red"]["feasible"] == r["full"]["feasible"]),
        red_feasible_full_not=sum(1 for r in ok if r["red"]["feasible"] and not r["full"]["feasible"]),
        full_feasible_red_not=sum(1 for r in ok if r["full"]["feasible"] and not r["red"]["feasible"]),
        status_agree=sum(1 for r in ok if r["red"]["status"] == r["full"]["status"]),
        dx_rel_mean=float(dx.mean()) if dx.size else None, dx_rel_sd=float(dx.std()) if dx.size else None,
        dx_rel_min=float(dx.min()) if dx.size else None, dx_rel_max=float(dx.max()) if dx.size else None,
        n_red_lower_2pct=int(np.sum(dx < -0.02)), n_red_higher_2pct=int(np.sum(dx > 0.02)),
        dT_max_mean=float(dT.mean()) if dT.size else None, dT_max_absmax=float(np.abs(dT).max()) if dT.size else None,
        cpu_red_mean_s=float(np.mean([r["red"]["cpu_s"] for r in ok])) if ok else None,
        cpu_full_mean_s=float(np.mean([r["full"]["cpu_s"] for r in ok])) if ok else None))


def cmd_calib_obj(a):
    """калибровка целевой величины перебора: evaluate на GRID_RED против evaluate на GRID_FULL (тот же решатель, те же
    пределы маршрута, дозирование, вращение) — расход при пределе, допустимость, T_max; итог дописывается в файл калибровки"""
    t0 = time.time()
    res = {}
    if os.path.exists(a.out):
        with open(a.out, encoding="utf-8") as f:
            res = json.load(f)
    sec = res.setdefault("objective", {})
    sec["method"] = ("evaluate(grid=red) против evaluate(grid=full): " + json.dumps(GRID_RED) + " против "
                     + json.dumps(GRID_FULL) + "; геномы — все архитектуры и маршруты по кругу + 4 базовых; "
                     "dx_rel = x_red/x_full − 1 по парам, допустимым в обоих; «опасно» — red допустим, full нет, "
                     "или x_red ниже x_full больше 2 %")
    tag = sec.setdefault(a.tag, dict(date=time.strftime("%Y-%m-%d"), cases={}))
    tag["sample"] = a.sample
    for item in a.cases.split(","):
        key, _, tt = item.partition(":")             # случай или случай:T41
        T41c = float(tt) if tt else a.T41
        rows = []
        for i, g in enumerate(obj_sample(key, a.n, seed=a.seed, mode=a.sample, src=a.src)):
            row = dict(i=i)
            try:
                for grid in ("red", "full"):
                    m = evaluate(key, T41c, g, grid=grid)["meta"]
                    row[grid] = dict(x=m.get("x"), feasible=bool(m.get("feasible")), status=m.get("status"),
                                     T_max_C=m.get("T_max_C"), cpu_s=m.get("cpu_s"), viol=m.get("viol"))
                row.update(arch=m["arch"], route=m["route"])
            except Exception as e:
                row = dict(i=i, error=f"{type(e).__name__}: {e}"[:160])
            rows.append(row)
            if "red" in row:
                print(key, i, row["arch"], row["route"], "x %.4g/%.4g" % (row["red"]["x"], row["full"]["x"]),
                      row["red"]["status"], row["full"]["status"], row["red"]["feasible"], row["full"]["feasible"], flush=True)
        tag["cases"][case_tag(key, T41c) if tt else key] = dict(T41_C=T41c, summary=obj_summary(rows), rows=_round(rows))
        print(item, json.dumps(obj_summary(rows), ensure_ascii=False), flush=True)
    tag["seconds"] = round(time.time() - t0, 1)
    tag["code_hash"] = code_hash()
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(_round(res), f, ensure_ascii=False, indent=1)


GRID_STUDY = {"ngv": [(40, 24), (60, 36), (80, 47), (120, 70), (160, 94)],
              "blade1": [(40, 26), (60, 39), (80, 52), (120, 78), (160, 104)],
              "liner": [(34, 20), (50, 30), (68, 40), (100, 60), (140, 84)]}


def cmd_calib_grid(a):
    """сходимость целевой величины по сетке стенки на базовых сетях (литьё: прямые каналы и дерево с одним ветвлением):
    evaluate при нескольких сетках; дописывается в файл калибровки (раздел grid_study)"""
    res = {}
    if os.path.exists(a.out):
        with open(a.out, encoding="utf-8") as f:
            res = json.load(f)
    sec = res.setdefault("grid_study", dict(method="evaluate на сетках GRID_STUDY, базовые сети 1 и 3 (литьё)", cases={}))
    base = baseline_genomes()
    keep = dict(GRID_FULL)
    try:
        for key in a.cases.split(","):
            rows = []
            for gi in (1, 3):
                for nx, ny in GRID_STUDY[key]:
                    GRID_FULL[key] = (nx, ny)
                    _CASES.pop((key, float(a.T41), "full"), None)
                    m = evaluate(key, a.T41, base[gi], grid="full")["meta"]
                    rows.append(_round(dict(genome=gi, arch=m["arch"], route=m["route"], grid=[nx, ny], x=m.get("x"),
                                            T_max_C=m.get("T_max_C"), status=m.get("status"), feasible=m.get("feasible"),
                                            cpu_s=m.get("cpu_s"))))
                    print(key, rows[-1], flush=True)
            sec["cases"][key] = rows
    finally:
        GRID_FULL.update(keep)
        for k in list(_CASES):
            if k[2] == "full":
                _CASES.pop(k)
    sec["code_hash"] = code_hash()
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(_round(res), f, ensure_ascii=False, indent=1)


# =========================================================================== мини-прогон
def cmd_mini(a):
    t0 = time.time()
    out = dict(title="Семейство «сети охлаждения» (evo/flow): мини-прогон (локально)", date=time.strftime("%Y-%m-%d"),
               config_hash=config_hash(), code_hash=code_hash(), n_islands=a.n_islands, evals_per_island=a.evals,
               workers=a.workers, cases={},
               assumptions=dict(life_h=LIFE_H, life_factor_min_curve=LIFE_FACTOR, sigma_static_MPa=SIGMA_STATIC_MPA,
                                bfm_min=BFM_MIN, bfm_def=CONFIG["bfm_def"], mach_max=MACH_MAX, f_tu_le=F_TU_LE,
                                d_hole_min_mm=D_HOLE_MIN * 1e3, cd_hole=CD_HOLE, t_tol_K=T_TOL, k_sig_rotor=K_SIG_ROTOR,
                                route_materials={k: dict(alloy=v["alloy"], dT_cap=v["dT_cap"], src=v["src"]) for k, v in ROUTE_MAT.items()},
                                route_geometry={k: dict(d_min_mm=CG.ROUTES[k]["d_min"] * 1e3, t_min_mm=CG.ROUTES[k]["t_min"] * 1e3,
                                                        eps_um=CG.ROUTES[k]["eps"] * 1e6, src=CG.ROUTES[k]["src"]) for k in ROUTES_EVO}))
    os.makedirs(a.out, exist_ok=True)
    for key, T41 in parse_cases(a.cases):
        tc = time.time()
        C, pan = get_case(key, T41)
        d_isl = os.path.join(a.out, "islands", case_tag(key, T41))
        res = run_islands(key, T41, list(range(a.n_islands)), a.evals, d_isl, a.workers)
        merged, rep = IS.merge_archives(res, range(a.n_islands), config_hash())
        with open(os.path.join(a.out, f"merged_{case_tag(key, T41)}.json"), "w", encoding="utf-8") as f:
            json.dump(_round(dict(report=rep, archive=merged.to_dict())), f, ensure_ascii=False)
        els, ok = select_elites(merged, a.k)
        tv = time.process_time()
        ver_summ, ver_rows = verify_elites(key, T41, els)
        ver_cpu = time.process_time() - tv
        gal = os.path.join(a.gallery_dir or a.out, f"gallery_{case_tag(key, T41)}.png")
        try:
            render_gallery(key, T41, els, gal, near=not ok)
        except Exception as e:                       # картинка не должна терять расчёт
            gal = f"ошибка рендера: {e!r}"
        allm = [e["meta"] for e in merged.elites.values()]
        feas = [e for e in merged.elites.values() if e["meta"].get("feasible")]
        by_route = {}
        for rt in ROUTES_EVO:
            fr = [e for e in feas if e["meta"]["route"] == rt]
            by_route[rt] = dict(feasible_cells=len(fr), best_x=min((e["meta"]["x"] for e in fr), default=None),
                                best_arch=(min(fr, key=lambda e: e["meta"]["x"])["meta"]["arch"] if fr else None))
        by_arch = {}
        for ar in CG.ARCH:
            fa = [e for e in feas if e["meta"]["arch"] == ar]
            by_arch[ar] = dict(feasible_cells=len(fa), best_x=min((e["meta"]["x"] for e in fa), default=None))
        viol_count = {}
        for m in allm:
            for k in (m.get("viol") or {}):
                viol_count[k] = viol_count.get(k, 0) + 1
        cpu = [r["cpu_seconds"] / max(r["evals"], 1) for r in res]
        Tl = tlim_field(C, pan, "cast")
        out["cases"][case_tag(key, T41)] = _round(dict(
            case=key, T41_C=T41, title=CG.CASES[key]["title"], kind=C["kind"], merge_report=rep,
            cells_total=merged.grid.n_cells, cells_filled=len(merged), cells_feasible=len(feas),
            by_route=by_route, by_arch=by_arch, violations_in_archive=viol_count,
            T_lim_cast_C=[float(Tl[0].min() - 273.15), float(Tl[0].max() - 273.15)],
            T_lim_print_C=[float(tlim_field(C, pan, "print")[0].min() - 273.15), float(tlim_field(C, pan, "print")[0].max() - 273.15)],
            p_hi_kPa=C["p_hi"] / 1e3, p_te_kPa=C["p_te"] / 1e3, Tc0_C=C["Tc0"] - 273.15, n_walls=C.get("n_walls"),
            sources=C["src"], gallery=os.path.relpath(gal, ROOT) if os.path.exists(str(gal)) else gal,
            elites=[elite_record(key, T41, e) for e in els], elites_are_near_feasible=not ok,
            verify_full_grid=dict(grid=GRID_FULL[key], summary=ver_summ, rows=ver_rows, cpu_s=ver_cpu),
            timing=dict(cpu_s_per_eval=float(np.mean(cpu)), wall_s=round(time.time() - tc, 1),
                        cpu_s_total=float(sum(r["cpu_seconds"] for r in res)))))
        print(case_tag(key, T41), json.dumps({k: out["cases"][case_tag(key, T41)][k] for k in
                                              ("cells_filled", "cells_feasible", "by_route", "timing")}, ensure_ascii=False),
              "проверка на полной сетке:", json.dumps(ver_summ, ensure_ascii=False), flush=True)
    out["seconds"] = round(time.time() - t0, 1)
    p = os.path.join(a.out, "flow_mini_results.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(_round(out), f, ensure_ascii=False, indent=1)
    print(p)


# =========================================================================== задания AWS (только файл; запуск — runner.py)
NPROC = 64                         # c7a.16xlarge: остров на ядро
PIP = ["numpy==2.5.3", "scipy==1.18.1", "cantera==3.2.0"]   # те же версии, что у идущего пакета evo/blades; matplotlib
#                                                          частям не нужен (галерея — после сбора, на машине разработки)


def build_jobs(parts, evals, cases, cpu_s_eval, n_islands_per_part=NPROC, verify_k=8, margin=1.6, groups=None):
    """N частей, на каждой — острова части по номеру (islands_of_part); оценок на остров evals. groups — группы случаев
    (список списков (случай, T41)): каждая группа части — отдельная задача (прерывание спота или сторож теряют одну группу,
    а не всю часть); без groups — одна задача на часть со всеми случаями. cpu_s_eval — время ЦП одной оценки, с: число
    или словарь {случай: с}; остров занимает одно ядро, поэтому срок задачи ≈ Σ по случаям группы evals × cpu + проверка
    verify_k элит на полной сетке"""
    n_isl = parts * n_islands_per_part
    groups = [list(cases)] if not groups else [list(g) for g in groups]
    flat = [c for g in groups for c in g]
    if sorted(flat) != sorted(cases) or len(set(flat)) != len(flat):
        raise ValueError("группы должны разбивать список случаев ровно один раз")

    def cpu(k):
        return float(cpu_s_eval.get(k, max(cpu_s_eval.values()))) if isinstance(cpu_s_eval, dict) else float(cpu_s_eval)

    def limits(gr):
        # запас margin: задача ждёт самый медленный из 64 островов (в мини-прогоне острова одного случая расходились на
        # ±17 %), а длинные острова чаще считают сети у предела (поиск давления дороже) — оценка
        cm = sum(evals * cpu(k) for k, _ in gr) / 60.0 * margin
        vm = verify_k * len(gr) * 3.0 / 60.0                                  # ≈ 1–3 с ЦП на элиту, последовательно
        return cm, vm, int(min(720, max(30, round(cm + vm + 15))))
    setup = ["apt-get update -q", "apt-get install -y -q --no-install-recommends python3 python3-venv python3-pip",
             "python3 -m venv /opt/evo", "/opt/evo/bin/pip install -q " + " ".join(PIP)]
    cs = ",".join(f"{k}:{int(t)}" for k, t in cases)
    jobs, lim = [], []
    for p in range(parts):
        for gi, gr in enumerate(groups):
            gcs = ",".join(f"{k}:{int(t)}" for k, t in gr)
            cm, vm, mm = limits(gr)
            if p == 0:
                lim.append((gcs, cm, vm, mm))
            cmd = (f"export EVO_OUT=/tmp/evo_flow MPLBACKEND=Agg\n"
                   f"/opt/evo/bin/python -u routes/gtu/evo/flow/evo_flow.py part --part {p} --n-parts {parts} "
                   f"--n-islands {n_isl} --cases {gcs} --evals {evals} --verify-k {verify_k} --workers \"$NPROC\" "
                   f"--out \"$GTU_OUT\"")
            name = f"flow-p{p:03d}" + (f"-g{gi}" if len(groups) > 1 else "")
            jobs.append(dict(name=name, container="ubuntu:24.04", container_setup=setup, command=cmd, max_min=mm))
    total = n_isl * evals * len(cases)
    compute_min = sum(x[1] for x in lim)
    verify_min = sum(x[2] for x in lim)
    max_min = max(x[3] for x in lim)
    cpu_txt = (", ".join(f"{k} {cpu(k):.2f}" for k in dict.fromkeys(k for k, _ in cases)) if isinstance(cpu_s_eval, dict)
               else f"{float(cpu_s_eval):.2f}")
    gtxt = "; ".join(f"группа {i} ({x[0]}): сторож {x[3]} мин (расчёт с запасом ×{margin:g} ≈ {x[1]:.0f} мин + проверка "
                     f"{verify_k} элит ≈ {x[2]:.0f} мин + установка)" for i, x in enumerate(lim))
    return dict(
        _comment=(f"Семейство «сети охлаждения» (routes/gtu/evo/flow, README): острова MAP-Elites по частям. Случаи {cs}; "
                  f"островов на случай {n_isl} ({parts} частей × {n_islands_per_part}), оценок на остров {evals}, всего оценок "
                  + f"{total:,}".replace(",", " ") + f"; задач {len(jobs)} ({parts} частей × {len(groups)} групп случаев). "
                  f"Время ЦП оценки, с: {cpu_txt} (наибольшее по случаю из мини-прогона, проб и калибровки у элит на машине разработки; оценка для AWS). {gtxt}. Ставить из "
                  "замороженной ветки или тега (runner --branch): машины клонируют ветку при старте, а merge-parts не "
                  "сольёт части с разными хэшами кода. Сгенерировано evo_flow.py jobs; после сбора — evo_flow.py "
                  "merge-parts --in runs/<run_id> по каждому случаю (контроль полноты, попытки _lost пропускаются, сводка "
                  "проверок частей), verify (элиты на полной сетке), gallery."),
        defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=30),
        jobs=jobs)


def cpu_from_results(d0, cpu):
    """время ЦП оценки по случаям (наибольшее) из файла итогов: разделы cases в корне и во вложенных разделах (проба
    probe_T41_1200, сравнение поиска и т. п.); запись случая — словарь с case и timing.cpu_s_per_eval"""
    def walk(o):
        if isinstance(o, dict):
            if "case" in o and isinstance(o.get("timing"), dict) and "cpu_s_per_eval" in o["timing"]:
                k = o["case"]
                cpu[k] = max(cpu.get(k, 0.0), float(o["timing"]["cpu_s_per_eval"]))
            for v in o.values():
                walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)
    walk(d0)
    return cpu


def cmd_jobs(a):
    cpu = a.cpu_s_eval
    if a.cpu_from:                                    # время ЦП по случаям — из итогов мини-прогона и замеров
        cpu = {}
        for fp in a.cpu_from:
            with open(fp, encoding="utf-8") as f:
                cpu_from_results(json.load(f), cpu)
        if cpu_missing := [k for k, _ in parse_cases(a.cases) if k not in cpu]:
            raise SystemExit(f"нет времени ЦП для случаев {cpu_missing}")
    groups = [parse_cases(g) for g in a.groups.split(";")] if a.groups else None
    d = build_jobs(a.parts, a.evals, parse_cases(a.cases), cpu, verify_k=a.verify_k, margin=a.margin, groups=groups)
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=1)
    print(d["_comment"])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("calib")
    s.add_argument("--cases", default="ngv,liner")
    s.add_argument("--T41", type=float, default=1000.0)
    s.add_argument("--n", type=int, default=36)
    s.add_argument("--n-minflow", type=int, default=10)
    s.add_argument("--seed", type=int, default=7)
    s.add_argument("--tlim", choices=("plus30", "mid", "route"), default="plus30",
                   help="предел сравнения наименьшего расхода: plus30 — T_max при наибольшем давлении + 30 K; mid — середина "
                        "окна T_max; route — предел литья, как в переборе (у рабочей лопатки при plus30 и route — по высоте)")
    s.add_argument("--sample", choices=("calib", "elites"), default="calib",
                   help="сети: calib — случайные деревья печати; elites — возмущённые допустимые элиты из --src")
    s.add_argument("--src", nargs="*", help="итоги мини-прогона / слитые архивы с элитами (для --sample elites)")
    s.add_argument("--out", default=os.path.join(HERE, "flow_calibration.json"))
    s.set_defaults(fn=cmd_calib)
    s = sub.add_parser("calib-obj")
    s.add_argument("--cases", default="ngv,blade1,liner")
    s.add_argument("--T41", type=float, default=1000.0)
    s.add_argument("--n", type=int, default=36)
    s.add_argument("--seed", type=int, default=11)
    s.add_argument("--tag", default="final")
    s.add_argument("--sample", choices=("spread", "near", "elites"), default="spread",
                   help="spread — все архитектуры и маршруты (вердикт); near — возмущения базовых сетей (расход); elites — "
                        "возмущения допустимых элит из --src (расход у допустимых)")
    s.add_argument("--src", nargs="*", default=None, help="файлы с элитами для --sample elites")
    s.add_argument("--out", default=os.path.join(HERE, "flow_calibration.json"))
    s.set_defaults(fn=cmd_calib_obj)
    s = sub.add_parser("calib-grid")
    s.add_argument("--cases", default="ngv,blade1,liner")
    s.add_argument("--T41", type=float, default=1000.0)
    s.add_argument("--out", default=os.path.join(HERE, "flow_calibration.json"))
    s.set_defaults(fn=cmd_calib_grid)
    s = sub.add_parser("mini")
    s.add_argument("--cases", default="ngv:1000,blade1:1000,liner:1000")
    s.add_argument("--n-islands", type=int, default=2)
    s.add_argument("--evals", type=int, default=120)
    s.add_argument("--k", type=int, default=12)
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--gallery-dir", default=None)
    s.add_argument("--out", default=os.path.join(SCRATCH, "mini"))
    s.set_defaults(fn=cmd_mini)
    s = sub.add_parser("part")
    s.add_argument("--part", type=int, required=True)
    s.add_argument("--n-parts", type=int, required=True)
    s.add_argument("--n-islands", type=int, required=True)
    s.add_argument("--cases", required=True)
    s.add_argument("--evals", type=int, default=600)
    s.add_argument("--workers", type=int, default=1)
    s.add_argument("--verify-k", type=int, default=8, help="лучших допустимых элит части — на полную сетку (0 — нет)")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_part)
    s = sub.add_parser("merge-parts")
    s.add_argument("--case", required=True)
    s.add_argument("--n-islands", type=int, required=True)
    s.add_argument("--in", dest="inp", nargs="+", required=True)
    s.add_argument("--allow-partial", action="store_true")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_merge_parts)
    s = sub.add_parser("gallery")
    s.add_argument("--case", required=True)
    s.add_argument("--merged", required=True)
    s.add_argument("--k", type=int, default=12)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_gallery)
    s = sub.add_parser("verify")
    s.add_argument("--case", required=True)
    s.add_argument("--merged", required=True)
    s.add_argument("--k", type=int, default=0, help="сколько лучших допустимых элит проверить (0 — все)")
    s.add_argument("--include-infeasible", action="store_true", help="проверять и недопустимые элиты (калибровка вердикта)")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_verify)
    s = sub.add_parser("jobs")
    s.add_argument("--parts", type=int, default=16)
    s.add_argument("--evals", type=int, default=600)
    s.add_argument("--cases", default="ngv:1000,blade1:1000,liner:1000,ngv:1100,blade1:1100,ngv2:1200,blade2:1200")
    s.add_argument("--cpu-s-eval", type=float, default=0.4, help="время ЦП оценки, с (если нет --cpu-from)")
    s.add_argument("--cpu-from", nargs="*", help="итоги мини-прогона / замера (flow_mini_results.json): время ЦП по случаям")
    s.add_argument("--verify-k", type=int, default=8)
    s.add_argument("--margin", type=float, default=1.6, help="запас на самый медленный остров части")
    s.add_argument("--groups", default=None, help="группы случаев через «;» — каждая группа части отдельной задачей")
    s.add_argument("--out", default=os.path.join(HERE, "jobs_evo_flow.json"))
    s.set_defaults(fn=cmd_jobs)
    a = ap.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
