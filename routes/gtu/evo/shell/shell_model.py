#!/usr/bin/env python3
"""Семейство «корпус-оболочка и рама» KV-3: геном → гладкая форма → дешёвые модели (мс на оценку).

Два варианта (решение владельца — считать оба): «оболочка» — цельная печатная оболочка газогенератора, ротор собирается
внутри (правило собираемости parts_model); «картридж» — наружный корпус с разъёмом, газогенератор (ротор, статорные
детали, горячая часть) вынимается целиком; канал корпуса должен пропускать картридж (монотонная огибающая).

Форма (только гладкие представления — урок organic/structure):
  * срединная поверхность стенки r_m(z) = E(z) + t(z)/2 + O(z): E — гладкая (LSE) огибающая требуемых радиусов зон,
    O ≥ 0 — B-сплайн смещений (8 точек, свойство выпуклой оболочки: O ≥ 0 ⇒ стенка не задевает внутренние узлы);
  * стенка — сплошная или «обшивка + решётка + обшивка» (гироид, алмаз, открытый Вороной) с переменной плотностью;
  * рёбра снаружи — рельеф C²-гладкого профиля со скруглением: классы «нет, осевые, кольца, ортогрид, диагрид,
    Вороной, ветвящиеся от опор (L-система, сужение по Мюррею — гипотеза)», порядок вращательной симметрии и
    асимметрия (искривление угла θ' = θ + a1·sin(θ − φ) + a2·sin(2θ − 1,3φ));
  * опоры: две боковые цапфы и задняя тяга; рамы подшипников — стойки-профили с навалом (lean), изгибом (bow) и
    конусностью (cone), бугорки на передней кромке передних стоек (гипотеза: в целях не учитываются);
  * горячая часть на «беличьей клетке» из гибких пальцев (радиально податливых, окружно жёстких) — податливая связь,
    которой не было в счёте organic/print_review (hot_integral: несовместность 3,39 мм по радиусу);
  * каналы: топливное дерево по Мюррею к 14 форсункам, масло в служебной стойке, отбор воздуха, датчики — в стенке
    или трубками снаружи.

Модели (все — оценка уровня облика, кроме взятых из файлов чисел): масса — интегрированием; частоты — оболочка
Доннелла с размазанными рёбрами по зонам и балочная модель корпуса на опорах с ротором на рамах и горячей частью на
клетке (обобщённая задача на собственные значения); прочность — мембранные напряжения от давления, температурные от
перепада по оси, концентрация у корня ребра, стойки (тепловое рассогласование с поворотом ступицы), пальцы клетки,
решётка (закон гироида — свой расчёт organic/structure); детали и крепёж — funnel/parts_model.count (одна точка правды,
с правилом собираемости) плюс правила семейства; ремонт — funnel/service_model.score; изготовимость — камеры
funnel/make_model (печать, ГИП, КТ), нависания, вынос порошка, литьё.
"""
import json
import math
import os
import sys

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # малые матрицы: многопоточный BLAS на занятой машине в десятки раз медленнее
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
EVO = os.path.dirname(HERE)
GTU = os.path.dirname(EVO)
ROOT = os.path.dirname(os.path.dirname(GTU))
sys.path.insert(0, EVO)
sys.path.insert(0, os.path.join(GTU, "funnel"))
from core import features as FT  # noqa: E402
from core import shapes as S  # noqa: E402
import make_model as MK  # noqa: E402
import parts_model as PM  # noqa: E402
import service_model as SM  # noqa: E402

F3P = os.path.join(GTU, "frame3", "frame3_point_results.json")
MATS = os.path.join(GTU, "platform", "fea", "materials.json")
LAT = os.path.join(GTU, "organic", "structure", "lattice_results.json")
PRV = os.path.join(GTU, "organic", "print_review", "print_review_results.json")
MAN = os.path.join(GTU, "organic", "structure", "manifold_results.json")

VARIANTS = ("оболочка", "картридж")
F_MARGIN = 1.15          # ПРЕЖНИЙ критерий «все частоты ≥ 1,15·f раб» — только для отчёта сравнения (objs cons_freq_old, legacy=True);
#                          в ограничении не участвует с 04.12.2026: его заменили полосы FREQ_BANDS (решение владельца 03.12.2026)
SF_YIELD = 1.5           # запас по пределу текучести (оценка, не нормативное значение)
K_ROUTE = {"печать": 0.9, "литьё_ti": 0.85, "литьё_сталь": 1.0}   # снижение прочности способа (оценка; печать — k_AM organic/structure)
K_MOUNT = 1.0e11         # Н/м: опоры пакета приняты жёсткими — считаются упругие моды корпуса и узлов; моды двигателя на раме
#                          пакета зависят от пакета (данных нет — запрос заказчику, навык gtu-dropin)
K_SPIGOT = 2.0e9         # Н/м, посадка картриджа в корпусе на плоскость (оценка)
C_KT = 0.15              # Kt = 1 + C_KT·√(H/r_f) у корня ребра (оценка; проверяется CalculiX)
SKIN_CHANNEL = 0.002     # м, стенка встроенного канала (оценка, как обшивка organic/structure)
T_STRUT_REAR = 430.0     # °C, стойки задней рамы в выхлопе (оценка: газ 458 °C)
T_HUB = (70.0, 150.0)    # °C, корпуса подшипников передний / задний (оценка)
R_HUB = 0.13             # м, наружный радиус корпуса подшипника (organic/structure/shell_topo GEO r_bear_o — оценка)
F_BEAR = 25e3            # Н, расчётная радиальная сила подшипника (shell_topo F_BEAR — оценка)
M_INTERNAL = 150.0       # кг, внутренние статорные детали зон компрессора (диффузоры, обратный канал; оценка)
SHOCK_G = 3.0            # перегрузка при перевозке и сейсмике для пальцев клетки (оценка)
BLOCKAGE_MAX = 0.15      # наибольшее загромождение проточной части стойками (оценка)
CAST_T_MIN = 0.008       # м, наименьшая стенка крупной стальной или титановой отливки (оценка)
PRINT_SKIN_MIN = 0.001   # м, наименьшая обшивка печатной стенки под давлением (оценка; элемент IN718 0,381 мм — print_review RULES)
PORE_MIN, PORE_LONG = 0.003, 0.005   # м, вынос порошка: ≥ 3 мм, при длине > 50 мм ≥ 5 мм (print_review RULES depowder_long_mm)

# ---- частоты системы: план исправлений 03.12.2026, п. 8–12, разделы 1.1, 1.3, 3, 4 (рабочий документ сессии, в репозитории
# его нет; решения и итоги — README семейства, раздел «Что пересчитывается», калибровка — calib_static.json)
# Схемы крепления двигателя в пакете: какие направления держит каждое пятно опоры (x — поперёк, y — вертикаль, z — ось
# двигателя). Тот же смысл, что *BOUNDARY в shell_ccx: MA — цапфа под углом −mount_drop, MB — зеркальная, MR — задняя снизу.
MOUNT_SCHEMES = {
    "rear_lat": dict(MA="xyz", MB="yz", MR="xy"),       # решение владельца 03.12.2026 «цапфы + задняя шпонка» (по умолчанию)
    "determinate": dict(MA="xyz", MB="yz", MR="y"),     # прежняя схема ccx (NMA 1–3, NMB 2–3, NMR 2) — для чувствительности
    "both_x": dict(MA="xyz", MB="xyz", MR="y"),         # x на обеих цапфах — для чувствительности
}
MOUNTS_DEFAULT = "rear_lat"
# Связи сверх статически определимых (6 связей на 6 движений жёсткого тела), которые запирают свободный тепловой рост
# корпуса. rear_lat: x держат MA (вне оси, θ = −mount_drop) и MR (на оси) — один сдвиг по x не даёт сразу −Δr·cos δ у MA и 0
# у MR, радиальный рост у MA гасит реакция опор. both_x: x держат обе цапфы — заперт рост между ними. Проверка ревью
# 04.12.2026 (ccx 2.21, грубая сетка, шаг 1): c000 rear_lat RF_x MR +3,2·10⁵ Н, MA −3,3·10⁵ Н; both_x MA/MB ±3,9·10⁵ Н.
# shell_ccx: hot_fit=True — эти связи в шаге 1 свободны (шпонка подогнана по горячему), в шагах 2–5 закреплены.
MOUNT_THERMAL_LOCK = {"rear_lat": dict(MR="x"), "determinate": {}, "both_x": dict(MB="x")}
# Рабочая постановка прочности — решение владельца 04.12.2026 (окно с вариантами, README трека «Решения 04.12.2026»): задняя
# шпонка подогнана по горячему — связи MOUNT_THERMAL_LOCK в шаге 1 (давление и нагрев) свободны, в шагах частот и жёсткости
# закреплены. Запертый рост (шпонка не подогнана или заклинена) — колонка чувствительности: shell_ccx --locked-growth,
# в сводке — отдельная группа, в отбор не идёт. Быстрая модель запирания не считает (тепловой рост свободен) — совпадает с
# рабочей постановкой. У rear_lat и both_x с подгонкой шаг 1 держит то же, что determinate (MA xyz, MB yz, MR y).
HOT_FIT_DEFAULT = True
# подписи постановки шага 1 (поле growth результата ccx) — одно место для shell_ccx.GROWTH и shell_report.GROWTH_NOTE
GROWTH_POSTURE = dict(hot_fit="рабочая постановка (решение владельца 04.12.2026): шпонка подогнана по горячему",
                      locked="запертый рост: шпонка не подогнана или заклинена — колонка чувствительности, не рабочая прочность",
                      free="свободный рост: схема статически определима")
# Условие на колодке цапфы: clamp — колодка защемлена (повороты заперты, как *BOUNDARY по всем узлам пятна в ccx; в быстрой
# модели — поворот пятна в плоскости стенки k_m у пятен, держащих y и z); pin — цапфа-шарнир: поворот вокруг оси цапфы
# (поперечная ось x) свободен (ccx: *RIGID BODY с опорным узлом; быстрая модель: без k_m тангажа у цапф MA, MB). Задняя опора
# MR — защемлена в обоих случаях. По умолчанию clamp — решение владельца 04.12.2026: защемление до замера на пакете проверки
# CalculiX (pin — для чувствительности, --pad-bc pin).
PAD_BCS = ("clamp", "pin")
PAD_BC_DEFAULT = "clamp"
R_PAD = 0.06            # м, радиус пятна опоры и полуширина окна стенки у опоры (как в shell_ccx: круг 0,06 м)
# Пятно на стенке: по нормали k_n = C_PAD·A^¼·D^¾/R^{3/2} (A, D — мембранная и изгибная жёсткость сэндвича в окне ±R_PAD,
# те же формулы Iw, Am, что у зон); в плоскости стенки — k_inplane (логарифмический член решения Кельвина), поворот пятна
# в плоскости — k_inplane_rot. Тензор податливости пятна складывается с 1/K_MOUNT по каждому удерживаемому направлению.
# C_PAD — предварительно, до калибровки по статике ccx пакета 1. Отправная точка — частотная форма calib.json
# (f1 = 10,25·√(k_form/M)/2π, LOO 29 %); пересчитана в статику: C_PAD подобран так, что k_x системы по схеме determinate
# у c000 равна статике ccx 1,507·10⁸ Н/м (план, п. 1.1; скептик B2, грубая сетка). Вне выборки: c021 0,99, c028 0,99
# (тест 8в).
C_PAD = 152.0
KAPPA_TUBE = 0.5         # коэффициент сдвига тонкостенной трубы в балке корпуса (Тимошенко; статика трубы в ccx: 0,993)
KAPPA_FINGER = 5.0 / 6.0  # коэффициент сдвига прямоугольного сечения пальца клетки
I_STRONG_C = 0.0378      # I_max профиля NACA 00xx = 0,0378·t·c³ (свой расчёт профиля; I_min = 0,0394·c·t³, A = 0,685·c·t)
# Нога стойки на стенке (п. 11, 12): по нормали k_fn = C_FOOT·A^¼·D^¾/R^{3/2}, поворот k_fr = C_FOOT_R·A^¼·D^¾/R^{3/2}·c²
# (c — хорда стойки), в плоскости стенки — та же оценка, что у пятна опоры (k_inplane). Оба — предварительно, до калибровки
# по статике ccx пакета 1: C_FOOT подобран по вертикальной статике c000 (k_y ccx 4,073·10⁸ Н/м, схема determinate; в
# холодной основе k_y модели 0,99 от ccx 4,643·10⁸ — calib_static.json). C_FOOT_R вместе с C_CASE_AX — подбор
# calib_static.py по осевой статике ccx (холодная основа, грубая сетка): k_rot = k_z/(1 − r), k_case = k_z/r c000 и c021,
# наименьшие квадраты в логарифмах; невязки k_rot −8 % и +11 %, k_case +2 % и −2 %. Прежнее 5,07 (минимакс по осевым
# модам при корпусе, по оси в 9 раз более жёстком, чем в ccx) давало u корпуса / u ротора 0,05 против 0,44 у ccx (c000).
# 84 — нога почти защемлена от поворота: осевая податливость рамы — изгиб стоек, а не поворот ног.
C_FOOT = 217.6
C_FOOT_R = 84.11
# Осевая податливость корпуса между рамами и z-опорами (ревью 04.12.2026): статика ccx под силой по оси на роторе показала,
# что корпус на цапфах по оси в разы мягче пятна k_t (c000: u горячей части / u ротора 0,44 против 0,05 у быстрой модели).
# Жёсткость корпуса по оси k_case = Σ ser(C_CASE_AX·k_t, K_pkg) по пятнам, держащим z; рыскание — без C_CASE_AX.
# Значение — калибровка calib_static.py по calib_static_ccx.json (статика ccx, холодная основа, грубая сетка; вместе с
# C_FOOT_R): у оболочки c000 и c021 r = u корпуса / u ротора 0,94 и 1,08 от ccx (прежде 0,12 и 0,09), k_z 0,96 и 1,07,
# осевая мода c000 1,06 (прежде 1,19), c021 0,93 (прежде 0,95). Картридж с обечайкой (sleeve) так не описывается: k_z c028
# 0,77 (прежде 1,92), r не сравнимо (клетка на обечайке) — отдельная калибровка посадки (calib_static.json, open issue).
C_CASE_AX = 0.1165
F_MODES_TOP = 1.1 * 1.15 * 2.0   # прежняя запись верха мод (1,1 · верх полосы 2·f_op); теперь верх — freq_cover_Hz() по FREQ_BANDS

# ---- критерий частот: решение владельца 03.12.2026 (окно с вариантами «Полоса отстройки ±15 %») — одна точка правды для
# быстрой модели и shell_ccx. Ни одна собственная частота системы не лежит в полосе ±half_width вокруг центров: 1× и 2×
# частоты вращения каждого ротора (INP["f_rotors"]), 50 и 100 Гц. Низкие моды двигателя на опорах допустимы вне полос.
# Заменяет прежнее «все частоты ≥ 1,15·f_op» (F_MARGIN). Ограничение cons["freq"] — наибольшее заглубление моды в полосу
# (hw − |f/fc − 1|)/hw по всем модам modes_all.
FREQ_BANDS = dict(
    half_width=0.15,
    source="решение владельца 03.12.2026 (окно с вариантами): полоса отстройки ±15 %",
    centers=[
        dict(name="1× ротор", per_rotor=1.0, source="решение владельца 03.12.2026: частота вращения каждого ротора f = n/60"),
        dict(name="2× ротор", per_rotor=2.0, source="решение владельца 03.12.2026: вторая гармоника вращения каждого ротора"),
        dict(name="50 Гц", f_Hz=50.0, source="решение владельца 03.12.2026: частота сети"),
        dict(name="100 Гц", f_Hz=100.0, source="решение владельца 03.12.2026: вторая гармоника сети и пакет"),
    ])
# Неопределённость быстрой модели по частотам: полосы расширяются до ±(half_width + ln FREQ_UNC). 1,0 — калибровки по ccx нет
# (полосы не расширены, freq_status «модель не откалибрована по ccx»). После калибровки (план, разд. 4.2: exp(σ_LOO) по типам
# мод) — значение и FREQ_UNC_SOURCE: results-JSON калибровки и ключ прогона.
FREQ_UNC = 1.0
FREQ_UNC_SOURCE = None
FREQ_STATUS_UNCAL = "модель не откалибрована по ccx"
FREQ_COVER = 1.1         # моды системы — до FREQ_COVER · верх самой высокой полосы (запас 10 %; как F_COVER_FACTOR в shell_ccx)

# ---- бобышка цапфы и опорное кольцо в плоскости цапф (план, п. 13; гены boss_r, boss_h, mring, mring_h, mring_w)
BOSS_FILLET = 0.03       # м, скругление бобышки (как в рельефе shell_geom; оценка)
BOSS_DEFAULT = dict(boss_r=0.07, boss_h=0.04)   # прежняя постоянная бобышка (рельеф до 04.12.2026; в ccx — четвёртый слой).
#                          C_PAD подобран по статике ccx с ней, поэтому множитель бобышки к k_pad нормирован на неё (= 1 точно)
M_MOUNTS = 18.0          # кг, опоры при бобышке по умолчанию (3 × 6 кг — оценка); у других размеров — плюс разность объёма бобышек
# гены, добавленные 04.12.2026, в конце генома: значения для геномов прежней длины (прежняя конструкция: бобышка по умолчанию,
# кольца в плоскости цапф нет); mring_h и mring_w при mring = «нет» не действуют
GENE_DEFAULTS = dict(boss_r=BOSS_DEFAULT["boss_r"], boss_h=BOSS_DEFAULT["boss_h"], mring="нет", mring_h=0.04, mring_w=0.04)


# =========================================================================== входы
def _interp_tab(tab, x):
    t = np.asarray(tab, float)
    return float(np.interp(x, t[:, 0], t[:, 1]))


def load_inputs():
    with open(F3P, encoding="utf-8") as f:
        fp = json.load(f)
    with open(MATS, encoding="utf-8") as f:
        mats = json.load(f)
    with open(LAT, encoding="utf-8") as f:
        lat = json.load(f)["law"]
    with open(PRV, encoding="utf-8") as f:
        prv = json.load(f)
    with open(MAN, encoding="utf-8") as f:
        man = json.load(f)
    s1, s2 = fp["stage1"], fp["stage2"]
    t3 = fp["turbine"]["options"][str(fp["turbine"]["selected_z"])]
    Dm = t3["Dm"]
    h3 = t3["stages"][-1]["h_exit_m"]
    D2max = max(s1["D2_m"], s2["D2_m"])
    r4r2 = fp["assumptions"]["r4r2"]
    PR = fp["split"]["pi"]
    p3 = 101.325e3 * PR
    p2 = s2["p01_kPa"] * 1e3
    cyc = fp["cycle"]["frame3"]
    # длины по правилу воронки (funnel_space: L_rot = Σ0,35·D2 + 0,15·Dm·n_t + 0,5·D2max); 0,5·D2max делится 0,3 / 0,7
    # между передней рамой и камерой (оценка)
    L_A = 0.3 * 0.5 * D2max
    L_B, L_C = 0.35 * s1["D2_m"], 0.35 * s2["D2_m"]
    L_D = 0.7 * 0.5 * D2max
    L_E = 0.15 * Dm * len(t3["stages"])
    zs = np.cumsum([0.0, L_A, L_B, L_C, L_D, L_E])
    Dtip = Dm + h3
    zones = [
        dict(name="передняя рама и вход", z0=zs[0], z1=zs[1], r_req=0.5 * 1.6 * s1["D1_tip_m"] + 0.02, p_g=0.0, T=s1["T01_C"],
             basis="r: входной коллектор D = 1,6·D1t (правило эскизов воронки) + 0,02 м; p — разрежение входа пренебрежимо"),
        dict(name="корпус ступени 1", z0=zs[1], z1=zs[2], r_req=0.5 * r4r2 * s1["D2_m"] + 0.04, p_g=p2 - 101.325e3, T=s1["T02_C"],
             basis="r: выход диффузора r4 = 1,55·r2 + 0,04 м на коллектор и обратный канал; p, T — за ступенью 1 (frame3)"),
        dict(name="корпус ступени 2", z0=zs[2], z1=zs[3], r_req=0.5 * r4r2 * s2["D2_m"] + 0.04, p_g=p3 - 101.325e3, T=s2["T02_C"],
             basis="r: r4 = 1,55·r2 + 0,04 м; p — за компрессором p3 = 101,325·πк; T — за ступенью 2 (frame3)"),
        dict(name="корпус камеры сгорания", z0=zs[3], z1=zs[4], r_req=0.5 * 1.1 * D2max + 0.05, p_g=p3 - 101.325e3, T=s2["T02_C"],
             basis="r: кольцевая камера D = 1,1·D2max (funnel_space) + 0,05 м; p, T — воздух за компрессором"),
        dict(name="корпус турбины", z0=zs[4], z1=zs[5], r_req=0.5 * 1.25 * Dtip + 0.03, p_g=p3 - 101.325e3, T=s2["T02_C"],
             basis="r: горячая часть D = 1,25·Dtip (funnel_space) + 0,03 м зазор клетки; p — воздух охлаждения за компрессором "
                   "(консервативно); T стенки — воздух за компрессором (горячая часть на клетке, оценка)"),
    ]
    # массы (формулы funnel_space.derive / gtu_explore.finalize — оценка)
    m_cw = 0.0825 * 4430.0 * (s1["D2_m"] ** 3 + s2["D2_m"] ** 3)
    m_tw = len(t3["stages"]) * 0.03 * 8000.0 * (1.15 * Dm) ** 3 * 1.5
    L_rot = float(zs[-1])
    m_shaft = 7850.0 * math.pi / 4 * (0.2 * D2max) ** 2 * L_rot * 0.5
    D_hot = 1.25 * Dtip; L_hot = 0.6 * D_hot
    m_hot = 8200.0 * math.pi * D_hot * L_hot * max(0.006, 0.012 * D_hot) + 0.02 * 8200.0 * Dm ** 3 * len(t3["stages"])
    hi = prv["hot_integral"]
    inp = dict(
        D2=[s1["D2_m"], s2["D2_m"]], D2max=D2max, Dm=Dm, Dtip=Dtip, PR=PR, p3=p3, p2=p2, n_rpm=s1["n_rpm"], f_op=s1["n_rpm"] / 60.0,
        # частоты вращения роторов, Гц (центры полос FREQ_BANDS): KV-3 — один вал, ступени 1, 2 и турбина на одних оборотах
        f_rotors=[n / 60.0 for n in sorted({float(s1["n_rpm"]), float(s2["n_rpm"])})],
        P_shaft_kW=cyc["P_shaft_kW"], EGT=cyc["EGT_C"], m_air=s1["m_total_kg_s"], L=L_rot, zones=zones, zs=zs.tolist(),
        m_rotor=m_cw + m_tw + m_shaft, m_rotor_parts=dict(cw=m_cw, tw=m_tw, shaft=m_shaft), m_hot=m_hot,
        r_hot=0.5 * D_hot, dr_hot=hi["dr_free_mm_at_r"]["dr_mm"] * 1e-3 * (0.5 * D_hot) / hi["dr_free_mm_at_r"]["r_m"],
        dr_hot_src=hi["dr_free_mm_at_r"], z_fb=0.5 * L_A, z_rb=zs[5] - 0.25 * L_E, rotor_cg=0.5 * L_rot, rotor_L=0.95 * L_rot,
        lat=lat, mats=dict(ti64=mats["ti64"], in713c=mats["in713c"]),
        r_tur_hub=0.5 * (Dm - h3), r_tur_tip=0.5 * (Dm + h3),
        fuel=dict(n_inj=PM.REF_BOM["comb"]["n_inj"], d_leaf=man["tree"]["d_mm"][-1] * 1e-3 if "d_mm" in man.get("tree", {}) else 0.0141,
                  k=2.41),
        sources=dict(point="routes/gtu/frame3/frame3_point_results.json", materials="routes/gtu/platform/fea/materials.json",
                     lattice="routes/gtu/organic/structure/lattice_results.json → law",
                     hot="routes/gtu/organic/print_review/print_review_results.json → hot_integral",
                     parts="routes/gtu/funnel/parts_model.py", service="routes/gtu/funnel/service_model.py",
                     printers="routes/gtu/funnel/make_model.py (PRINTERS, HIP_VESSELS, SHELL_RULES)"),
    )
    return inp


INP = load_inputs()


# =========================================================================== материалы
def mat_props(key, T):
    """E (Па), ν, α (1/К), ρ, σ0,2 (Па), σв (Па) при T °C; статус — в MAT_NOTES"""
    if key == "ti64":
        m = INP["mats"]["ti64"]
        return dict(E=_interp_tab(m["E_GPa"], T) * 1e9, nu=m["nu"], alpha=_interp_tab(m["alpha_mean_1e6"], T) * 1e-6, rho=m["density"],
                    sy=_interp_tab(m["ys_MPa"], T) * 1e6, su=_interp_tab(m["uts_MPa"], T) * 1e6)
    if key == "in718p":           # печатный IN718 — свойства IN-713C из materials.json как заместитель (как print_review)
        m = INP["mats"]["in713c"]
        return dict(E=_interp_tab(m["E_GPa"], T) * 1e9, nu=m["nu"], alpha=_interp_tab(m["alpha_mean_1e6"], T) * 1e-6, rho=8190.0,
                    sy=_interp_tab(m["ys_MPa"], T) * 1e6, su=_interp_tab(m["uts_MPa"], T) * 1e6)
    if key == "zg15":             # ZG15Cr1Mo1V: σ0,2 ≥ 440 МПа при 20 °C (casting-spec, по выдержке поиска); остальное — оценка
        k = 1.0 - 0.25 * min(max((T - 20.0) / 400.0, 0.0), 1.2)
        return dict(E=(200.0 - 0.05 * (T - 20.0)) * 1e9, nu=0.3, alpha=12.5e-6 + 2e-9 * (T - 20.0), rho=7850.0, sy=440e6 * k, su=590e6 * k)
    raise KeyError(key)


MAT_NOTES = {
    "ti64": "materials.json ti64 (E при 400 °C — экстраполяция; σ при 300 и 427 °C — оценка, там же)",
    "in718p": "печатный IN718 для пальцев клетки — свойства IN-713C из materials.json как заместитель (как organic/print_review), "
              "плотность 8190 (make_model MAT IN718)",
    "zg15": "ZG15Cr1Mo1V: σ0,2 ≥ 440, σв ≥ 590 МПа при 20 °C — casting-spec (по выдержке поиска); снижение с температурой "
            "(−25 % к 420 °C), E, α, ρ — оценка",
}


def lattice_pore(kind, L, rho, t_core):
    """проход порошка в решётке, м (правило подогнано по своей вокселизации участков стенки shell_geom.patch_escape,
    24 случая: шар проходит по доступному лабиринту, если доля недоступной пустоты ≤ 0,6 — patch_scan в README):
    гироид 0,36·L·√(1 − ρ)·min(1, t/L)^0,3; алмаз 0,24·L·√(1 − ρ)·min(1, t/L); открытый Вороной 0,6·L·(1 − ρ).
    У листовых TPMS два несвязанных лабиринта — отверстия выноса порошка нужны в каждом (правило, не учтено в деталях)."""
    if kind == "gyroid":
        return 0.36 * L * math.sqrt(max(1 - rho, 0.0)) * min(1.0, t_core / L) ** 0.3
    if kind == "diamond":
        return 0.24 * L * math.sqrt(max(1 - rho, 0.0)) * min(1.0, t_core / L)
    return 0.6 * L * (1 - rho)


def lattice_rel(rho):
    """E*/E и S*/σ (своя гомогенизация гироида, organic/structure lattice_results.json → law; для алмаза и Вороного
    принят тот же закон — оценка)"""
    L = INP["lat"]
    return float(np.interp(rho, L["rho"], L["E"])), float(np.interp(rho, L["rho"], L["S"]))


# =========================================================================== геном
G = []


def _g(name, lo, hi, kind="real", opts=None):
    G.append(dict(name=name, lo=lo, hi=hi, kind=kind, opts=opts))


for k in range(8):
    _g(f"off{k}", 0.0, 0.12)
for k in range(4):
    _g(f"t{k}", 0.004, 0.045)
for k in range(4):
    _g(f"core{k}", 0.0, 1.0)
_g("skin", 0.0008, 0.006)
_g("rho0", 0.10, 0.50); _g("rho1", 0.10, 0.50)
_g("lat_type", 0, 1, "cat", ["gyroid", "diamond", "voronoi"])
_g("cell", 0.006, 0.030)
_g("rib_type", 0, 1, "cat", ["нет", "осевые", "кольца", "ортогрид", "диагрид", "Вороной", "ветвящиеся"])
_g("rib_n", 0.0, 1.0); _g("rib_n2", 0.0, 1.0)
_g("rib_h", 0.0, 0.08); _g("rib_w", 0.004, 0.030); _g("rib_fillet", 0.002, 0.030)
_g("rib_angle", 15.0, 75.0); _g("rib_jitter", 0.0, 1.0)
_g("sym_n", 0, 1, "cat", [1, 2, 3, 4, 5, 6, 7, 8, 10, 12])
_g("asym1", 0.0, 0.6); _g("asym2", 0.0, 0.4); _g("asym_phase", 0.0, math.pi)
_g("mount_z", 0.25, 0.65); _g("mount_drop", 0.0, 45.0); _g("rear_z", 0.80, 0.97)
_g("f_n", 3, 12, "int"); _g("f_lean", 0.0, 40.0); _g("f_bow", 0.0, 0.2); _g("f_cone", 0.0, 50.0)
_g("f_chord", 0.04, 0.16); _g("f_tc", 0.08, 0.30); _g("f_tub", 0.0, 0.10)
_g("r_n", 3, 14, "int"); _g("r_lean", 0.0, 45.0); _g("r_bow", 0.0, 0.2); _g("r_cone", 0.0, 50.0)
_g("r_chord", 0.05, 0.18); _g("r_tc", 0.08, 0.30)
_g("ring_h", 0.0, 0.08); _g("ring_w", 0.01, 0.06)
_g("hf_n", 6, 48, "int"); _g("hf_t", 0.0015, 0.008); _g("hf_b", 0.01, 0.06); _g("hf_shape", 1.0, 3.0); _g("hf_span", 0.05, 0.20)
_g("emb", 0, 1, "int6")
_g("fuel_port", 0.0, 1.0); _g("murray_k", 2.0, 3.0)
_g("route", 0, 1, "cat", ["печать", "литьё", "гибрид"])
_g("cast_mat", 0, 1, "cat", ["zg15", "ti64"])
_g("build_dir", 0, 1, "cat", ["+z", "-z"])
_g("extract", 0, 1, "cat", ["вперёд", "назад"])
DIM_V1 = len(G)          # длина генома до 04.12.2026 (верификационные случаи verify_elites.json, прежние архивы и выбор владельца)
# план, п. 13 (04.12.2026): бобышка цапфы (радиус полки и высота; общая для трёх опор) и опорное кольцо в плоскости цапф.
# Высота бобышки — не меньше 0,03 м: без бобышки быстрая модель завышает жёсткость пятна (статика ccx, грубая сетка,
# determinate: c028 k_x модель/ccx 2,0, c000 — 1,17; вероятно, местное смятие сэндвича под пятном — его в модели нет);
# цапфе всё равно нужна посадочная бобышка.
_g("boss_r", 0.06, 0.14); _g("boss_h", 0.03, 0.08)
_g("mring", 0, 1, "cat", ["нет", "есть"]); _g("mring_h", 0.005, 0.08); _g("mring_w", 0.01, 0.08)
DIM = len(G)
GENE_INDEX = {g["name"]: i for i, g in enumerate(G)}


def decode(x):
    """геном [0, 1]^DIM → параметры. Геном прежней длины (DIM_V1, до генов п. 13) раскодируется в прежнюю конструкцию:
    недостающие гены — GENE_DEFAULTS"""
    x = np.clip(np.asarray(x, float), 0.0, 1.0)
    p = {}
    for v, g in zip(x, G):
        if g["kind"] == "real":
            p[g["name"]] = g["lo"] + v * (g["hi"] - g["lo"])
        elif g["kind"] == "int":
            p[g["name"]] = int(min(g["hi"], g["lo"] + math.floor(v * (g["hi"] - g["lo"] + 1))))
        elif g["kind"] == "int6":
            p[g["name"]] = int(min(5, math.floor(v * 6)))
        elif g["kind"] == "cat":
            o = g["opts"]
            p[g["name"]] = o[min(len(o) - 1, int(math.floor(v * len(o))))]
    if len(x) < DIM:
        if len(x) < DIM_V1:
            raise ValueError(f"геном длины {len(x)}: ожидается {DIM} (или прежняя {DIM_V1})")
        for g in G[len(x):]:
            p[g["name"]] = GENE_DEFAULTS[g["name"]]
    return p


def pad_genome(x):
    """геном прежней длины → полной (недостающие гены — кодировка GENE_DEFAULTS); полный — без изменений"""
    x = np.asarray(x, float)
    if len(x) >= DIM:
        return x.copy()
    return np.concatenate([x, encode(decode(x))[len(x):]])


def encode(p):
    """обратное отображение (середина бина для дискретных генов) — для опорных форм и выбора владельца"""
    x = np.zeros(DIM)
    for i, g in enumerate(G):
        v = p[g["name"]] if g["name"] in p else GENE_DEFAULTS[g["name"]]
        if g["kind"] == "real":
            x[i] = (v - g["lo"]) / (g["hi"] - g["lo"])
        elif g["kind"] == "int":
            x[i] = (v - g["lo"] + 0.5) / (g["hi"] - g["lo"] + 1)
        elif g["kind"] == "int6":
            x[i] = (v + 0.5) / 6
        else:
            x[i] = (g["opts"].index(v) + 0.5) / len(g["opts"])
    return np.clip(x, 0.0, 1.0)


# =========================================================================== геометрия
NZ = 161
ZG = np.linspace(0.0, INP["zs"][-1], NZ)


def T_wall(z):
    """температура стенки корпуса, °C: зона входа — T входа; ступени 1 и 2 — линейный рост от входа к выходу ступени;
    камера и турбина — воздух за компрессором (оценка)"""
    zs, zn = INP["zs"], INP["zones"]
    xp = [zs[0], zs[1], zs[2], zs[3], zs[5]]
    fp = [zn[0]["T"], zn[0]["T"], zn[1]["T"], zn[2]["T"], zn[2]["T"]]
    return np.interp(z, xp, fp)


def T_kink(z, h=1e-4):
    """перепад наклона T(z) на изломе, К/м (правый наклон минус левый)"""
    return float((T_wall(z + h) - T_wall(z)) / h - (T_wall(z) - T_wall(z - h)) / h)


def _zone_of(z):
    zs = INP["zs"]
    return np.clip(np.searchsorted(zs, z, side="right") - 1, 0, len(zs) - 2)


def envelope(variant, extract="вперёд", w=0.08):
    """гладкая огибающая требуемых радиусов: E = K_w * (расширение на w ступенчатой r_req), K — ядро (1 − u²)³ с носителем
    [−w, w]: среднее по окну расширенной функции не меньше r_req в центре окна, поэтому E ≥ r_req везде, и E гладкая (C³),
    переход между зонами — на длине 2w. Картридж: сначала накопленный максимум в сторону выемки (канал не сужается по пути)."""
    z = ZG
    dz = float(z[1] - z[0])
    req = np.array([INP["zones"][k]["r_req"] for k in _zone_of(z)])
    if variant == "картридж":
        req = np.maximum.accumulate(req[::-1])[::-1] if extract == "вперёд" else np.maximum.accumulate(req)
    n = int(math.ceil(w / dz))
    pad = np.pad(req, n, mode="edge")
    dil = np.array([pad[i:i + 2 * n + 1].max() for i in range(len(req))])
    u = np.arange(-n, n + 1) * dz / w
    ker = np.clip(1 - u * u, 0, None) ** 3
    ker /= ker.sum()
    return np.convolve(np.pad(dil, n, mode="edge"), ker, mode="valid")


ENV = {("оболочка", "вперёд"): envelope("оболочка"), ("оболочка", "назад"): envelope("оболочка"),
       ("картридж", "вперёд"): envelope("картридж", "вперёд"), ("картридж", "назад"): envelope("картридж", "назад")}
R_REQ = np.array([INP["zones"][k]["r_req"] for k in _zone_of(ZG)])


def profiles(p, variant):
    u = ZG / ZG[-1]
    E = ENV[(variant, p["extract"] if variant == "картридж" else "вперёд")]
    O = S.bspline_eval(np.array([p[f"off{k}"] for k in range(8)])[:, None], u)[:, 0]
    t = S.bspline_eval(np.array([p[f"t{k}"] for k in range(4)])[:, None], u)[:, 0]
    c = S.bspline_eval(np.array([p[f"core{k}"] for k in range(4)])[:, None], u)[:, 0]
    rho = p["rho0"] + (p["rho1"] - p["rho0"]) * u
    r_m = E + 0.5 * t + O
    core = np.clip((c - 0.45) / 0.1, 0.0, 1.0)                 # плавная граница зон с решёткой
    if p["route"] != "печать":
        core = np.zeros_like(core)                              # решётка только в печатной стенке
    t_core = np.maximum(t - 2 * p["skin"], 0.0) * core
    return dict(z=ZG, E=E, O=O, t=t, r_m=r_m, r_i=r_m - 0.5 * t, r_o=r_m + 0.5 * t, core=core, t_core=t_core, rho=rho)


# --------------------------------------------------------------------------- рёбра (отрезки на развёртке (z, s = R_ref·θ))
def _halton(i, b):
    f, r = 1.0, 0.0
    while i > 0:
        f /= b; r += f * (i % b); i //= b
    return r


def _subdiv(z0, s0, z1, s1, w, step=0.10):
    n = max(1, int(math.ceil(math.hypot(z1 - z0, s1 - s0) / step)))
    t = np.linspace(0, 1, n + 1)
    zz, ss = z0 + t * (z1 - z0), s0 + t * (s1 - s0)
    return [(zz[i], ss[i], zz[i + 1], ss[i + 1], w) for i in range(n)]


def rib_segments(p, R_ref, mounts):
    """отрезки рёбер (z0, s0, z1, s1, w) на развёртке; s ∈ [0, 2πR_ref) по окружности, θ = s/R_ref"""
    L = INP["zs"][-1]
    C = 2 * math.pi * R_ref
    typ = p["rib_type"]
    N = int(p["sym_n"])
    sec = C / N
    w = p["rib_w"]
    segs = []
    z_lo, z_hi = 0.02, L - 0.02
    if typ in ("осевые", "ортогрид"):
        k = 1 + int(p["rib_n"] * 3)
        for j in range(N):
            for i in range(k):
                s = j * sec + (i + 0.5) * sec / k
                segs += _subdiv(z_lo, s, z_hi, s, w)
    if typ in ("кольца", "ортогрид"):
        nr = 2 + int(p["rib_n2"] * 10)
        for i in range(nr):
            z = z_lo + (i + 0.5) * (z_hi - z_lo) / nr
            segs += _subdiv(z, 0.0, z, C, w, step=0.08)
    if typ == "диагрид":
        k = 1 + int(p["rib_n"] * 2)
        tb = math.tan(math.radians(p["rib_angle"]))
        for j in range(N):
            for i in range(k):
                s0 = j * sec + i * sec / k
                for sg in (1.0, -1.0):
                    segs += _subdiv(z_lo, s0, z_hi, s0 + sg * (z_hi - z_lo) * tb, w)
    if typ == "Вороной":
        from scipy.spatial import Voronoi
        ns = 3 + int(p["rib_n2"] * 12)
        jit = p["rib_jitter"]
        pts = []
        for i in range(ns):
            hz, hs = _halton(i + 1, 2), _halton(i + 1, 3)
            jz, js = _halton(i + 7, 5) - 0.5, _halton(i + 7, 7) - 0.5
            pts.append((z_lo + (z_hi - z_lo) * min(max(hz + 0.3 * jit * jz, 0.02), 0.98), sec * ((hs + 0.6 * jit * js) % 1.0)))
        base = np.array(pts)
        allp = []
        for j in range(-1, N + 1):
            allp.append(base + np.array([0.0, j * sec]))
        P = np.vstack(allp)
        P = np.vstack([P, P * np.array([-1, 1]) + np.array([2 * z_lo, 0]), P * np.array([-1, 1]) + np.array([2 * z_hi, 0])])
        vor = Voronoi(P)
        for (a, b) in vor.ridge_vertices:
            if a < 0 or b < 0:
                continue
            va, vb = vor.vertices[a], vor.vertices[b]
            if not (z_lo - 1e-9 <= va[0] <= z_hi + 1e-9 and z_lo - 1e-9 <= vb[0] <= z_hi + 1e-9):
                continue
            mid = 0.5 * (va[1] + vb[1])
            if 0.0 <= mid < C:
                segs += _subdiv(va[0], va[1], vb[0], vb[1], w)
    if typ == "ветвящиеся":
        it = 2 + int(p["rib_n2"] * 1.99)
        rules = {"X": "F[+X]F[-X]+X"}
        s_l = S.lsystem("X", rules, it)
        step = (0.12 + 0.20 * p["rib_n"]) / (1.6 ** it)
        rng = np.random.Generator(np.random.PCG64(20261115))
        for (zm, sm, head, mirror) in mounts:
            for mir in ((1, -1) if mirror else (1,)):
                tr = S.turtle2d(s_l, (zm, sm), head, step, mir * p["rib_angle"], shrink=1.0, rng=rng, jitter_deg=25.0 * p["rib_jitter"])
                for (a, b, dpt) in tr:
                    ww = w * 2.0 ** (-dpt / 3.0)              # сужение ветвей «по Мюррею» (k = 3) — гипотеза
                    segs += _subdiv(a[0], a[1], b[0], b[1], ww)
    # симметрия/асимметрия: искривление угла
    out = []
    a1, a2, ph = p["asym1"], p["asym2"], p["asym_phase"]
    for (z0, s0, z1, s1, ww) in segs:
        if not (min(z0, z1) >= -1e-9 and max(z0, z1) <= L + 1e-9):
            z0, z1 = np.clip([z0, z1], 0.0, L)
        th0, th1 = s0 / R_ref, s1 / R_ref
        if typ != "кольца":
            th0 = th0 + a1 * math.sin(th0 - ph) + a2 * math.sin(2 * th0 - 1.3 * ph)
            th1 = th1 + a1 * math.sin(th1 - ph) + a2 * math.sin(2 * th1 - 1.3 * ph)
        out.append((float(z0), th0 * R_ref, float(z1), th1 * R_ref, ww))
    if p["rib_h"] < 0.002 or typ == "нет":
        return []
    return out


def mounts_of(p, R_ref=0.55):
    """опоры: (z, s, направление роста рёбер °, зеркалить) — две боковые цапфы (ниже горизонта на mount_drop) и задняя тяга снизу"""
    L = INP["zs"][-1]
    zm, zr = p["mount_z"] * L, p["rear_z"] * L
    th_r = -math.radians(p["mount_drop"])
    th_l = math.pi + math.radians(p["mount_drop"])
    return [(zm, (th_r % (2 * math.pi)) * R_ref, 0.0, True), (zm, (th_l % (2 * math.pi)) * R_ref, 0.0, True),
            (zr, (1.5 * math.pi) * R_ref, 180.0, True)], dict(z_side=zm, z_rear=zr, th=[th_r, th_l, 1.5 * math.pi])


def rib_stats(segs, p, R_ref, area):
    """объём, ориентационные моменты (размазанные «толщины» рёбер по направлениям), угловое распределение"""
    H, rf = p["rib_h"], p["rib_fillet"]
    if not segs:
        return dict(V=0.0, Szz=0.0, Szs=0.0, Sss=0.0, Izz=0.0, Iss=0.0, Izs=0.0, L=0.0, n=0, ang=np.zeros(72), ent=0.0,
                    overhang_len=0.0, by_zone=np.zeros((5, 7)))
    a = np.array(segs)
    dz, ds = a[:, 2] - a[:, 0], a[:, 3] - a[:, 1]
    Ls = np.hypot(dz, ds)
    A = H * (a[:, 4] + rf)                       # площадь профиля рельефа H·(w + r_f): ∫ smoothstep5 = 1/2
    c, s = dz / np.maximum(Ls, 1e-12), ds / np.maximum(Ls, 1e-12)
    wv = A * Ls / area
    Ib = (a[:, 4] + rf) * H ** 3 / 12.0
    wi = Ib * Ls / area
    # угловое распределение: объём каждого отрезка — по 8 точкам вдоль него (отрезок шире ячейки 5° не даёт ложного «рисунка»)
    ang = np.zeros(72)
    tt = (np.arange(8) + 0.5) / 8
    th = ((a[:, 1:2] + tt[None, :] * (a[:, 3:4] - a[:, 1:2])) / R_ref) % (2 * math.pi)
    np.add.at(ang, (th / (2 * math.pi) * 72).astype(int).ravel() % 72, np.repeat(A * Ls / 8, 8))
    phi = np.mod(np.arctan2(s, c), math.pi)
    hist, _ = np.histogram(phi, bins=12, range=(0, math.pi), weights=A * Ls)
    pr = hist / max(hist.sum(), 1e-30)
    ent = float(-np.sum(pr[pr > 0] * np.log(pr[pr > 0])) / math.log(12))
    zmid = 0.5 * (a[:, 0] + a[:, 2])
    zi = _zone_of(zmid)
    # по зонам: Σ A·L·c⁴, Σ A·L·s⁴, Σ A·L, Σ A·L·c²s², Σ I·L·c⁴, Σ I·L·s⁴, Σ I·L·c²s² (c, s — косинус и синус угла ребра к оси)
    by_zone = np.zeros((5, 7))
    AL, IL = A * Ls, Ib * Ls
    for k in range(5):
        m = zi == k
        by_zone[k] = [np.sum(AL[m] * c[m] ** 4), np.sum(AL[m] * s[m] ** 4), np.sum(AL[m]), np.sum(AL[m] * c[m] ** 2 * s[m] ** 2),
                      np.sum(IL[m] * c[m] ** 4), np.sum(IL[m] * s[m] ** 4), np.sum(IL[m] * c[m] ** 2 * s[m] ** 2)]
    return dict(V=float(np.sum(A * Ls)), Szz=float(np.sum(wv * c ** 4)), Szs=float(np.sum(wv * c * c * s * s)), Sss=float(np.sum(wv * s ** 4)),
                Izz=float(np.sum(wi * c ** 4)), Iss=float(np.sum(wi * s ** 4)), Izs=float(np.sum(wi * c * c * s * s)),
                L=float(Ls.sum()), n=len(segs), ang=ang, ent=ent, c=c, s=s, Ls=Ls, A=A, by_zone=by_zone, zmid=zmid)


# =========================================================================== физика
def shell_freq_donnell(R, Lz, A11, A22, A12, A66, D11, D22, D12, D66, rho_s, m_max=3, n_max=14):
    """наименьшая частота ортотропной цилиндрической оболочки (Доннелл, шарнир по концам), Гц, и моды (m, n)"""
    best = (np.inf, 0, 0)
    det = A11 * A22 - A12 * A12
    for m in range(1, m_max + 1):
        lam = m * math.pi / Lz
        for n in range(2, n_max + 1):
            k = n / R
            Db = D11 * lam ** 4 + 2 * (D12 + 2 * D66) * lam ** 2 * k ** 2 + D22 * k ** 4
            den = A11 * k ** 4 + (det / A66 - 2 * A12) * lam ** 2 * k ** 2 + A22 * lam ** 4
            Mb = det * lam ** 4 / (R * R * den)
            w2 = (Db + Mb) / rho_s
            f = math.sqrt(max(w2, 0.0)) / (2 * math.pi)
            if f < best[0]:
                best = (f, m, n)
    return best


def membrane_shell(z, r_m, t, p_z):
    """безмоментная теория оболочки вращения: N_φ = p·R2/2, N_θ = p·R2·(1 − R2·κ1/2); R2 = r·√(1 + r'²), κ1 = −r''/(1 + r'²)^1,5.
    Кривизна сглажена по длине изгибного краевого эффекта 0,78·√(Rt) — у излома меридиана изгиб размывает его на эту длину
    (оценка). Возврат: σ_θ/p·…, точнее N_θ, N_φ (Н/м) на сетке z."""
    dz = float(z[1] - z[0])
    lam = 0.78 * math.sqrt(float(np.mean(r_m)) * float(np.mean(t)))
    w = max(1, int(round(lam / dz)))
    uu = np.arange(-2 * w, 2 * w + 1) / max(w, 1)
    ker = np.exp(-0.5 * (2 * uu) ** 2)               # гаусс, σ = λ/2
    ker /= ker.sum()
    rs = np.convolve(np.pad(r_m, 2 * w, mode="edge"), ker, mode="valid")
    r1 = np.gradient(rs, dz); r2 = np.gradient(r1, dz)
    R2 = rs * np.sqrt(1 + r1 ** 2)
    k1 = -r2 / (1 + r1 ** 2) ** 1.5
    Nphi = p_z * R2 / 2.0
    Nth = p_z * R2 * (1.0 - R2 * k1 / 2.0)
    return Nth, Nphi


def strut_frame(N, L0, lean_deg, bow, cone_deg, chord, tc, E, alpha, T_case, T_hub, T_strut, r_case, r_hub, d_service=0.0, rho=4430.0):
    """рама подшипника из N стоек-профилей (NACA 00tc, площадь 0,685·c·t, I_min ≈ 0,0393·c·t³ — оценка формы профиля).
    Изгиб (bow) — прогиб e = bow·L: осевая податливость L/EA + (8/15)·e²L/EI (Кастильяно, параболическая ось).
    Навал (lean) — поворот ступицы снимает радиальное тепловое рассогласование (энергетический минимум по повороту и осевому
    сдвигу ступицы). Возврат: боковая жёсткость, напряжения стоек, загромождение, масса."""
    psi, chi = math.radians(lean_deg), math.radians(cone_deg)
    L = L0 / max(math.cos(psi) * math.cos(chi), 0.2)
    t = tc * chord
    A = 0.685 * chord * t
    I = 0.0393 * chord * t ** 3
    e = bow * L
    k_a = 1.0 / (L / (E * A) + (8.0 / 15.0) * e * e * L / (E * I))
    k_t = 12.0 * E * I / L ** 3
    a = np.array([math.cos(psi) * math.cos(chi), math.sin(psi) * math.cos(chi), math.sin(chi)])
    K1 = k_a * np.outer(a, a) + k_t * (np.eye(3) - np.outer(a, a))
    Klat = 0.0
    for j in range(N):
        th = 2 * math.pi * j / N
        # проекция глобального x на локальные оси стойки (радиус, окружность, ось)
        ex_loc = np.array([math.cos(th), -math.sin(th), 0.0])
        Klat += ex_loc @ K1 @ ex_loc
    # тепловое рассогласование: корпус уходит от ступицы на δr (> 0 — стойка растягивается)
    dr = alpha * ((T_case - 20.0) * r_case - (T_hub - 20.0) * r_hub - (T_strut - 20.0) * L0)
    # ступица может повернуться (φ) и сдвинуться по оси (w): минимум энергии одной стойки (все одинаковы)
    #   u = (−δr, r_hub·φ, w) в локальных осях ступицы относительно корпуса
    M = K1[1:, 1:]
    b = -K1[1:, 0] * (-dr)
    if lean_deg > 0.5 or cone_deg > 0.5:
        try:
            uv = np.linalg.solve(M + 1e-12 * np.eye(2), b)
        except np.linalg.LinAlgError:
            uv = np.zeros(2)
    else:
        uv = np.zeros(2)
    u = np.array([-dr, uv[0], uv[1]])
    P_ax = k_a * (u @ a)
    V_tr = k_t * np.linalg.norm(u - (u @ a) * a)
    c_half = 0.5 * t
    s_ax = abs(P_ax) / A + abs(P_ax) * e * c_half / I
    s_b = (V_tr * L / 2.0) * c_half / I
    # нагрузка подшипника: боковая сила распределяется по стойкам пропорционально жёсткости (оценка)
    s_load = F_BEAR / max(N / 2.0, 1.0) / A * (1.0 + e * c_half * A / I)
    sig = s_ax + s_b + s_load
    blockage = N * t * (r_case - r_hub) / (math.pi * (r_case ** 2 - r_hub ** 2))
    t_serv = max(t, d_service + 2 * SKIN_CHANNEL)
    mass = rho * L * (A * (N - 1) + 0.685 * chord * t_serv)
    return dict(K_lat=float(Klat), sigma=float(sig), sig_thermal=float(s_ax + s_b), sig_load=float(s_load), k_axial=float(k_a), k_trans=float(k_t),
                dr_th=float(dr), blockage=float(blockage), mass=float(mass), L=float(L), t=float(t), t_service=float(t_serv),
                service_ok=bool(t_serv <= 0.35 * chord + 1e-9))


_RING_C = {}


def ring_coeff(N, nseg=144):
    """податливость кольца рамы: δ = c(N)·F·R³/(EI) — смещение жёсткой ступицы относительно поступательного смещения кольца при
    боковой силе F, переданной N жёсткими радиальными стойками на кольцо, которое держит оболочка касательным потоком
    q = F·sinθ/(πR) (классическая схема шпангоута). Считается своим плоским КЭ кольца (прямые балочные элементы на 144-угольнике)."""
    if N in _RING_C:
        return _RING_C[N]
    k = max(1, int(math.ceil(nseg / N)))
    n = N * k
    th = 2 * math.pi * np.arange(n) / n
    X = np.stack([np.cos(th), np.sin(th)], 1)
    nd = 3 * n + 2
    K = np.zeros((nd, nd)); Fv = np.zeros(nd)
    EA, EI = 1e4, 1.0
    for e in range(n):
        a, b = e, (e + 1) % n
        d = X[b] - X[a]; L = float(np.hypot(*d)); c, s_ = d / L
        kl = np.array([[EA / L, 0, 0, -EA / L, 0, 0], [0, 12 * EI / L ** 3, 6 * EI / L ** 2, 0, -12 * EI / L ** 3, 6 * EI / L ** 2],
                       [0, 6 * EI / L ** 2, 4 * EI / L, 0, -6 * EI / L ** 2, 2 * EI / L], [-EA / L, 0, 0, EA / L, 0, 0],
                       [0, -12 * EI / L ** 3, -6 * EI / L ** 2, 0, 12 * EI / L ** 3, -6 * EI / L ** 2],
                       [0, 6 * EI / L ** 2, 2 * EI / L, 0, -6 * EI / L ** 2, 4 * EI / L]])
        T = np.zeros((6, 6)); r = np.array([[c, s_, 0], [-s_, c, 0], [0, 0, 1]]); T[:3, :3] = r; T[3:, 3:] = r
        idx = [3 * a, 3 * a + 1, 3 * a + 2, 3 * b, 3 * b + 1, 3 * b + 2]
        K[np.ix_(idx, idx)] += T.T @ kl @ T
        # касательный поток оболочки (равномерно по элементу, на узлы поровну)
        tm = 0.5 * (th[a] + (th[b] if b else 2 * math.pi))
        q = math.sin(tm) / math.pi
        fx, fy = -q * math.sin(tm) * L, q * math.cos(tm) * L
        Fv[3 * a] += fx / 2; Fv[3 * a + 1] += fy / 2; Fv[3 * b] += fx / 2; Fv[3 * b + 1] += fy / 2
    ks = 1e6
    hx, hy = 3 * n, 3 * n + 1
    for j in range(N):
        i = j * k
        er = X[i]
        v = np.zeros(nd); v[3 * i] = er[0]; v[3 * i + 1] = er[1]; v[hx] = -er[0]; v[hy] = -er[1]
        K += ks * np.outer(v, v)
    Fv[hx] = 1.0
    K += 1e-9 * np.eye(nd)
    U = np.linalg.solve(K, Fv)
    c = float(U[hx] - np.mean(U[0:3 * n:3]))
    _RING_C[N] = c
    return c


for _N in [1] + list(range(3, 49)):
    ring_coeff(_N)           # заранее (кэш) — до ветвления процессов островов (N = 1 — опорное кольцо под цапфой)


def ring_I(R, t, ring_h, ring_w, t_extra=0.0):
    """изгибная жёсткость сечения кольца рамы в своей плоскости: полоса стенки шириной 2·0,78·√(Rt) и кольцо жёсткости
    ring_w × ring_h снаружи (составное сечение, ось — через общий центр тяжести)"""
    b = 2 * 0.78 * math.sqrt(R * t)
    A1, y1, I1 = b * t, 0.0, b * t ** 3 / 12
    A2, y2, I2 = ring_w * ring_h, 0.5 * t + 0.5 * ring_h, ring_w * ring_h ** 3 / 12
    yc = (A1 * y1 + A2 * y2) / (A1 + A2)
    return I1 + A1 * (y1 - yc) ** 2 + I2 + A2 * (y2 - yc) ** 2 + t_extra


def hot_cage(p, dr_offset=0.0, shear=False, T=600.0):
    """беличья клетка горячей части: N пальцев толщины t (радиально), ширины b (по окружности), осевой пролёт L_span, форма
    s ≥ 1 — длина развёртки L = s·L_span (изогнутые/винтовые пальцы). Изгиб с заделкой и направляющей: σ = 3Etδ/L²,
    k_r = Ebt³/L³, k_θ = Etb³/L³ / s² (изогнутый палец мягче в плоскости — оценка).
    dr_offset — радиальный вылет пальца (от r_hot до стенки): длина по фактической геометрии L = √((s·L_span)² + dr²).
    shear=True — поправка Тимошенко (п. 10 плана): k/(1 + φ), φ = 2(1+ν)/κ·(h/L)², κ = 5/6, h = b для k_θ, t для k_r
    (у элит b/L ≈ 0,58, φ ≈ 0,74–1,23). По умолчанию — прежняя модель (регрессия)."""
    # T — температура пальцев, °C (600 — оценка между корпусом и горячей частью; 20 — холодная основа частот, как ccx)
    mp = mat_props("in718p", T)
    N, t, b, s, Ls = p["hf_n"], p["hf_t"], p["hf_b"], p["hf_shape"], p["hf_span"]
    L = math.hypot(s * Ls, dr_offset) if dr_offset else s * Ls
    E = mp["E"]
    kr = E * b * t ** 3 / L ** 3
    kth = E * t * b ** 3 / L ** 3 / (s * s)
    phi_th = phi_r = 0.0
    if shear:
        phi_th = 2.0 * (1.0 + mp["nu"]) / KAPPA_FINGER * (b / L) ** 2
        phi_r = 2.0 * (1.0 + mp["nu"]) / KAPPA_FINGER * (t / L) ** 2
        kth /= 1.0 + phi_th
        kr /= 1.0 + phi_r
    K = N / 2.0 * (kr + kth)
    d = INP["dr_hot"]
    sig_th = 3.0 * E * t * d / L ** 2
    Vsh = INP["m_hot"] * 9.81 * SHOCK_G / max(N / 2.0, 1.0)
    sig_w = (Vsh * L / 2.0) * (0.5 * b) / (t * b ** 3 / 12.0)
    allow = 0.5 * mp["su"]                            # малоцикловая усталость, половина σв (оценка)
    gap_ok = t * 3 <= 0.03                             # три толщины в радиальном зазоре 0,03 м (оценка)
    mass = N * L * b * t * mp["rho"]
    # винтовой палец (угол α к оси, tg α = √(s² − 1)): кручение горячей части с осевым сдвигом держит изгиб по b (k_θ),
    # осевой сдвиг вдоль пальца — растяжение EA/L (для моды «горячая часть на клетке, кручение / ось»)
    k_ax = E * b * t / L
    return dict(K=float(K), sigma=float(sig_th + sig_w), sig_thermal=float(sig_th), sig_shock=float(sig_w), allow=float(allow), L=float(L),
                mass=float(mass), gap_ok=bool(gap_ok), E=float(E), k_r=float(kr), k_th=float(kth), k_ax=float(k_ax), phi_th=float(phi_th),
                phi_r=float(phi_r), N=int(N), helix=float(math.atan(math.sqrt(max(s * s - 1.0, 0.0)))))


def beam_modes(EI, mz, z, mounts_z, K_f, K_r, K_hot, z_hot, n_modes=4):
    """изгибные частоты системы в вертикальной плоскости: корпус — балка Эйлера — Бернулли (элементы по сетке z),
    опоры — пружины K_MOUNT; ротор — жёсткое тело (смещение, поворот) на пружинах рам K_f, K_r; горячая часть —
    точечная масса на клетке K_hot. Возврат: частоты, Гц (по возрастанию)."""
    from scipy.linalg import eigh
    n = len(z)
    nd = 2 * n + 3
    K = np.zeros((nd, nd)); Mm = np.zeros((nd, nd))
    for e in range(n - 1):
        le = z[e + 1] - z[e]
        ei = 0.5 * (EI[e] + EI[e + 1]); me = 0.5 * (mz[e] + mz[e + 1])
        ke = ei / le ** 3 * np.array([[12, 6 * le, -12, 6 * le], [6 * le, 4 * le * le, -6 * le, 2 * le * le],
                                      [-12, -6 * le, 12, -6 * le], [6 * le, 2 * le * le, -6 * le, 4 * le * le]])
        mloc = me * le / 420.0 * np.array([[156, 22 * le, 54, -13 * le], [22 * le, 4 * le * le, 13 * le, -3 * le * le],
                                           [54, 13 * le, 156, -22 * le], [-13 * le, -3 * le * le, -22 * le, 4 * le * le]])
        idx = [2 * e, 2 * e + 1, 2 * e + 2, 2 * e + 3]
        K[np.ix_(idx, idx)] += ke; Mm[np.ix_(idx, idx)] += mloc

    def node(zz):
        return int(np.argmin(np.abs(z - zz)))
    for zz, k in mounts_z:
        i = node(zz); K[2 * i, 2 * i] += k
    iy, ip, ih = 2 * n, 2 * n + 1, 2 * n + 2
    mr, It, zc = INP["m_rotor"], INP["m_rotor"] * INP["rotor_L"] ** 2 / 12.0, INP["rotor_cg"]
    Mm[iy, iy] += mr; Mm[ip, ip] += It
    for zb, kb in ((INP["z_fb"], K_f), (INP["z_rb"], K_r)):
        i = node(zb)
        # относительное смещение: y_r + (zb − zc)·φ − w_i
        v = np.zeros(nd); v[iy] = 1.0; v[ip] = zb - zc; v[2 * i] = -1.0
        K += kb * np.outer(v, v)
    i = node(z_hot)
    Mm[ih, ih] += INP["m_hot"]
    v = np.zeros(nd); v[ih] = 1.0; v[2 * i] = -1.0
    K += K_hot * np.outer(v, v)
    w2 = eigh(K, Mm, eigvals_only=True, subset_by_index=[0, n_modes - 1])
    return np.sqrt(np.maximum(w2, 0.0)) / (2 * math.pi)


# =========================================================================== частоты системы (план 03.12.2026, п. 8–12)
def _ser(*ks):
    """последовательное соединение пружин; бесконечность или None — жёсткое звено"""
    s = 0.0
    for k in ks:
        if k is None or k == np.inf:
            continue
        if k <= 0.0:
            return 0.0
        s += 1.0 / k
    return 1.0 / s if s > 0.0 else np.inf


def wall_sandwich(R, t, tc, E, nu, Er):
    """мембранная A и изгибная D жёсткость стенки (обшивка + решётка + обшивка; формулы Am, Iw — как в частотах зон) и форма
    точечной жёсткости цилиндра k_form = A^¼·D^¾/R^{3/2} (Н/м)"""
    ts = t - tc
    A = E / (1 - nu * nu) * (ts + Er * tc)
    if tc > 1e-6:
        tsk = 0.5 * ts
        Iw = 2 * (tsk ** 3 / 12 + tsk * (0.5 * (t - tsk)) ** 2) + Er * tc ** 3 / 12
    else:
        Iw = t ** 3 / 12
    D = E / (1 - nu * nu) * Iw
    return dict(R=float(R), t=float(t), tc=float(tc), A=float(A), D=float(D), nu=float(nu), k_form=float(A ** 0.25 * D ** 0.75 / R ** 1.5))


def wall_window(prof, zc, E, nu, Er, half=R_PAD):
    """сэндвич стенки, осреднённый в окне |z − zc| ≤ half"""
    z = prof["z"]
    d = np.abs(z - zc)
    w = d <= max(half, float(d.min()) + 1e-12)
    return wall_sandwich(float(np.mean(prof["r_m"][w])), float(np.mean(prof["t"][w])), float(np.mean(prof["t_core"][w])), E, nu, Er)


def k_pad_normal(w, C=None):
    """жёсткость пятна опоры по нормали к стенке, Н/м: k = C·A^¼·D^¾/R^{3/2} (C = C_PAD); у сплошной стенки ∝ t^{5/2}"""
    return (C_PAD if C is None else C) * w["k_form"]


def k_inplane(w, a=R_PAD):
    """жёсткость пятна радиуса a при сдвиге вдоль стенки (в её плоскости), Н/м: логарифмический член решения Кельвина для
    плоского напряжённого состояния, k = 2π·G·t·(1+κ)/(κ·ln(R/a)), κ = (3−ν)/(1+ν), G·t = A·(1−ν)/2, отсечка — радиус
    оболочки R. Оценка, не калибрована: проверяется статикой ccx (k_y и схема rear_lat, пакет 1)."""
    nu = w["nu"]
    kap = (3.0 - nu) / (1.0 + nu)
    return 2.0 * math.pi * w["A"] * (1.0 - nu) / 2.0 * (1.0 + kap) / (kap * math.log(max(w["R"] / a, 1.5)))


def k_inplane_rot(w, a=R_PAD):
    """поворот жёсткого пятна радиуса a вокруг нормали к стенке (в её плоскости), Н·м/рад: M = 4π·G·t·a²·θ (жёсткий диск в
    пластине, плоское напряжённое состояние; G·t = A·(1−ν)/2)"""
    return 4.0 * math.pi * w["A"] * (1.0 - w["nu"]) / 2.0 * a * a


def plate_disc_k(a, D, kf):
    """жёсткий диск радиуса a, заделанный в пластину D на винклеровом основании kf (Н/м³): K = F/w0, Н/м. Снаружи
    w = C1·ker(r/ℓ) + C2·kei(r/ℓ), ℓ = (D/kf)^¼; у края диска w = w0, w' = 0; сила — реакция основания под диском и снаружи
    (∫ρ·ker = ρ·kei', ∫ρ·kei = −ρ·ker'). Предел a → 0: K = 8·√(D·kf) (точечная сила)."""
    from scipy import special as sps
    ell = (D / kf) ** 0.25
    x = a / ell
    ker, kei, kerp, keip = sps.ker(x), sps.kei(x), sps.kerp(x), sps.keip(x)
    return float(kf * ell * ell * (math.pi * x * x - 2.0 * math.pi * x * (kerp ** 2 + keip ** 2) / (ker * keip - kei * kerp)))


def _kelvin_rows(x):
    """ber, bei, ker, kei при ρ = x (x — число или массив; ось 0 — функция, далее — форма x): значения, d/dρ, d²/dρ²,
    d(∇²)/dρ и первообразная ∫ρ·f dρ (∇²ber = −bei, ∇²bei = ber, ∇²ker = −kei, ∇²kei = ker)"""
    from scipy import special as sps
    x = np.asarray(x, float)
    f = np.array([sps.ber(x), sps.bei(x), sps.ker(x), sps.kei(x)])
    d = np.array([sps.berp(x), sps.beip(x), sps.kerp(x), sps.keip(x)])
    lap = np.array([-f[1], f[0], -f[3], f[2]])
    return f, d, lap - d / x, np.array([-d[1], d[0], -d[3], d[2]]), np.array([x * d[1], -x * d[0], x * d[3], -x * d[2]])


def plate_boss_k(a0, ab, D1, D2, kf, nu):
    """жёсткое пятно радиуса a0 в бобышке (кольцо a0 < r < ab, пластина D1) на стенке D2, основание kf общее: K = F/w0, Н/м.
    В кольце w = Σ A·{ber, bei, ker, kei}(r/ℓ1), снаружи w = Σ B·{ker, kei}(r/ℓ2); у пятна w = w0, w' = 0; на краю бобышки
    непрерывны w, w', M_r = −D(w'' + ν·w'/r), Q_r = −D·d(∇²w)/dr. Пределы: D1 = D2 — диск a0 (plate_disc_k), D1 → ∞ — диск ab."""
    if ab <= a0 * (1.0 + 1e-9):
        return plate_disc_k(a0, D2, kf)
    l1, l2 = (D1 / kf) ** 0.25, (D2 / kf) ** 0.25
    M, rhs = np.zeros((6, 6)), np.zeros(6)
    f, d, dd, dl, ii = _kelvin_rows([a0 / l1, ab / l1, ab / l2])     # три точки одним вызовом функций Кельвина
    f0, d0, i0 = f[:, 0], d[:, 0], ii[:, 0]
    f1, d1, dd1, dl1, i1 = f[:, 1], d[:, 1], dd[:, 1], dl[:, 1], ii[:, 1]
    f2, d2, dd2, dl2, i2 = f[:, 2], d[:, 2], dd[:, 2], dl[:, 2], ii[:, 2]
    M[0, :4], rhs[0] = f0, 1.0
    M[1, :4] = d0 / l1
    M[2, :4], M[2, 4:] = f1, -f2[2:]
    M[3, :4], M[3, 4:] = d1 / l1, -d2[2:] / l2
    M[4, :4], M[4, 4:] = D1 * (dd1 / l1 ** 2 + nu * d1 / (l1 * ab)), -D2 * (dd2[2:] / l2 ** 2 + nu * d2[2:] / (l2 * ab))
    M[5, :4], M[5, 4:] = D1 * dl1 / l1 ** 3, -D2 * dl2[2:] / l2 ** 3
    c = np.linalg.solve(M, rhs)
    F = math.pi * a0 * a0 + 2.0 * math.pi * l1 * l1 * float(c[:4] @ (i1 - i0)) - 2.0 * math.pi * l2 * l2 * float(c[4:] @ i2[2:])
    return float(kf * F)


def boss_D(w, boss_h, E, nu):
    """изгибная жёсткость стенки с бобышкой высоты boss_h (сплошной слой того же материала снаружи; составное сечение)"""
    Eb = E / (1.0 - nu * nu)
    Aw, Iw = w["A"] / Eb, w["D"] / Eb
    yb = 0.5 * w["t"] + 0.5 * boss_h
    yc = boss_h * yb / (Aw + boss_h)
    return Eb * (Iw + Aw * yc * yc + boss_h ** 3 / 12.0 + boss_h * (yb - yc) ** 2)


def boss_volume(boss_r, boss_h, fillet=BOSS_FILLET):
    """объём бобышки рельефа h·профиль(d) (полка boss_r, скругление smoothstep5): h·π·(R² + R·f + 2f²/7), м³"""
    return boss_h * math.pi * (boss_r * boss_r + boss_r * fillet + 2.0 * fillet * fillet / 7.0)


def boss_factor(w, boss_r, boss_h, E, nu):
    """множитель бобышки к жёсткости пятна по нормали: K(бобышка)/K(бобышка по умолчанию) на той же стенке. Модель —
    пластина на основании (стенка D, основание A/R² — окружная мембрана; местная оценка), жёсткое пятно R_PAD, бобышка —
    кольцо R_PAD … boss_r + скругление/2 с изгибной жёсткостью boss_D. Оценка: калибровать по статике ccx (пакет 1)."""
    if boss_r == BOSS_DEFAULT["boss_r"] and boss_h == BOSS_DEFAULT["boss_h"]:
        return 1.0
    kf = w["A"] / w["R"] ** 2

    def K(r, h):
        return plate_boss_k(R_PAD, r + 0.5 * BOSS_FILLET, boss_D(w, h, E, nu), w["D"], kf, nu)
    return K(boss_r, boss_h) / K(BOSS_DEFAULT["boss_r"], BOSS_DEFAULT["boss_h"])


def mount_ring_k(w, ring_h, ring_w, E):
    """опорное кольцо в плоскости цапф (ring_w × ring_h снаружи): прибавка к жёсткости пятна по нормали, параллельно стенке,
    k = E·ΔI/(c(1)·R³) — кольцо под одной радиальной силой, которую держит оболочка касательным потоком (ring_coeff(1));
    ΔI — прибавка кольца к сечению ring_I сверх полосы стенки"""
    R, t = w["R"], w["t"]
    dI = ring_I(R, t, ring_h, ring_w) - ring_I(R, t, 0.0, ring_w)
    return float(E * dI / (ring_coeff(1) * R ** 3))


def mount_pads(prof, minfo, E, nu, Er, C=None, p=None):
    """три пятна опор: z, угол θ, наружный радиус, жёсткость по нормали k_n (форма k_pad × множитель бобышки + опорное
    кольцо у цапф MA, MB), вдоль стенки k_t и поворот пятна вокруг нормали k_m. p — параметры формы (гены бобышки и кольца;
    None или геном прежней длины — бобышка по умолчанию, кольца нет)"""
    q = dict(GENE_DEFAULTS, **({k: p[k] for k in GENE_DEFAULTS if k in p} if p else {}))
    out, at_z = {}, {}
    for name, zc, th in (("MA", minfo["z_side"], minfo["th"][0]), ("MB", minfo["z_side"], minfo["th"][1]),
                         ("MR", minfo["z_rear"], minfo["th"][2])):
        if zc not in at_z:                             # стенка осесимметрична: MA и MB в одном сечении — одно окно стенки
            w0 = wall_window(prof, zc, E, nu, Er)
            at_z[zc] = (w0, boss_factor(w0, q["boss_r"], q["boss_h"], E, nu))
        w, bf = at_z[zc]
        k_ring = mount_ring_k(w, q["mring_h"], q["mring_w"] + (p["rib_fillet"] if p else 0.0), E) \
            if (q["mring"] == "есть" and name != "MR") else 0.0
        k_n = k_pad_normal(w, C) * bf + k_ring if (bf != 1.0 or k_ring) else k_pad_normal(w, C)
        out[name] = dict(z=float(zc), th=float(th), r=w["R"] + 0.5 * w["t"], k_n=k_n, k_t=k_inplane(w),
                         k_m=k_inplane_rot(w), wall=w, boss_factor=float(bf), k_ring=float(k_ring))
    return out


def pad_tensor(pad, held, K_pkg=K_MOUNT):
    """жёсткость пятна в плоскости сечения (x, y), 2×2: податливость стенки C = n·nᵀ/k_n + t·tᵀ/k_t (n — нормаль под углом θ,
    t — касательная) плюс пакет 1/K_pkg по каждому удержанному направлению; обращается только блок удержанных направлений
    (пятно, держащее одно y, скользит по x: k_y = 1/C_yy; держащее x и y — полный тензор со связью K_xy)"""
    c, s = math.cos(pad["th"]), math.sin(pad["th"])
    n, t = np.array([c, s]), np.array([-s, c])
    C = np.outer(n, n) / pad["k_n"] + np.outer(t, t) / pad["k_t"]
    idx = [i for i, d in enumerate("xy") if d in held]
    K = np.zeros((2, 2))
    if idx:
        K[np.ix_(idx, idx)] = np.linalg.inv(C[np.ix_(idx, idx)] + np.eye(len(idx)) / K_pkg)
    return K


def mount_springs(pads, scheme=MOUNTS_DEFAULT, K_pkg=K_MOUNT, pad_bc=PAD_BC_DEFAULT):
    """пружины опор по схеме для двух плоских моделей. Тензоры пятен одного сечения складываются; связь x–y (цапфа под углом
    mount_drop держит x и y) снимается конденсацией в сечении: k_x = K_xx − K_xy²/K_yy, k_y = K_yy − K_xy²/K_xx (другое
    направление держат только пятна этого сечения — оценка снизу). Поворот вокруг вертикали (рыскание): z-пятна Σ k_z·x² и
    поворот пятна, держащего x и z, в своей плоскости k_m·sin²θ; тангаж: поворот пятна, держащего y и z, в своей плоскости
    k_m·cos²θ (у боковых цапф вертикаль лежит в плоскости стенки). Повороты пятен из плоскости стенки (изгиб) не учтены —
    запас вниз. Каждое пятно — последовательно с пакетом K_pkg. Возврат: vert, lat [(z, k)], yaw, pitch [(z, k_φ)], k_ax —
    осевая жёсткость корпуса на z-пятнах Σ ser(C_CASE_AX·k_t, K_pkg) (калибровка calib_static.py; рыскание — без C_CASE_AX)."""
    hold = MOUNT_SCHEMES[scheme]
    planes = {}
    yaw, pitch, k_ax = [], [], 0.0
    for name, pd in pads.items():
        h = hold[name]
        planes[pd["z"]] = planes.get(pd["z"], np.zeros((2, 2))) + pad_tensor(pd, h, K_pkg)
        c2, s2 = math.cos(pd["th"]) ** 2, math.sin(pd["th"]) ** 2
        if "z" in h:
            kz = _ser(pd["k_t"], K_pkg)
            k_ax += _ser(C_CASE_AX * pd["k_t"], K_pkg)
            yaw.append((pd["z"], kz * pd["r"] ** 2 * c2 + (pd["k_m"] * s2 if "x" in h else 0.0)))
            if "y" in h:
                if not (pad_bc == "pin" and name in ("MA", "MB")):     # цапфа-шарнир: поворот вокруг x свободен
                    pitch.append((pd["z"], pd["k_m"] * c2))
    vert, lat = [], []
    for zz, K in planes.items():
        kxx, kyy, kxy = K[0, 0], K[1, 1], K[0, 1]
        if kxx > 0:
            lat.append((zz, kxx - (kxy * kxy / kyy if kyy > 0 else 0.0)))
        if kyy > 0:
            vert.append((zz, kyy - (kxy * kxy / kxx if kxx > 0 else 0.0)))
    return vert, lat, yaw, pitch, k_ax


def _beam_elem(ei, ga, me, L):
    """элемент балки Тимошенко (зависимая интерполяция; при ga = None — Эйлер — Бернулли): жёсткость и согласованная масса
    поступательной инерции (Friedman, Kosmatka 1993; при φ = 0 — обычная матрица 156/22/54/13 из beam_modes)"""
    f = 0.0 if ga is None else 12.0 * ei / (ga * L * L)
    ke = ei / ((1.0 + f) * L ** 3) * np.array([[12.0, 6 * L, -12.0, 6 * L], [6 * L, (4 + f) * L * L, -6 * L, (2 - f) * L * L],
                                               [-12.0, -6 * L, 12.0, -6 * L], [6 * L, (2 - f) * L * L, -6 * L, (4 + f) * L * L]])
    c = me * L / (210.0 * (1.0 + f) ** 2)
    a, b_, d_ = 70 * f * f + 147 * f + 78, (35 * f * f + 77 * f + 44) * L / 4, 35 * f * f + 63 * f + 27
    e_, g_, h_ = (35 * f * f + 63 * f + 26) * L / 4, (7 * f * f + 14 * f + 8) * L * L / 4, (7 * f * f + 14 * f + 6) * L * L / 4
    mloc = c * np.array([[a, b_, d_, -e_], [b_, g_, e_, -h_], [d_, e_, a, -b_], [-e_, -h_, -b_, g_]])
    return ke, mloc


_ASM = {}


def _beam_assemble(ei, ga, me, L, nd):
    """те же элементы, что _beam_elem, сразу для всех элементов (массивы длины n−1) и сборка в матрицы nd×nd"""
    ne = len(L)
    f = np.zeros(ne) if ga is None else 12.0 * ei / (ga * L * L)
    # порядок операций — как в _beam_elem (поэлементно те же числа до бита: прежние частоты воспроизводятся точно)
    L3 = np.array([x ** 3 for x in L])                # скалярный pow, как в _beam_elem (у массива ** 3 иное округление)
    s, Z = ei / ((1.0 + f) * L3), np.zeros(ne)
    ke = s[:, None, None] * np.stack([np.stack([12.0 + Z, 6 * L, -12.0 + Z, 6 * L], 1),
                                      np.stack([6 * L, (4 + f) * L * L, -6 * L, (2 - f) * L * L], 1),
                                      np.stack([-12.0 + Z, -6 * L, 12.0 + Z, -6 * L], 1),
                                      np.stack([6 * L, (2 - f) * L * L, -6 * L, (4 + f) * L * L], 1)], 1)
    c = me * L / (210.0 * (1.0 + f) ** 2)
    a, b_, d_ = 70 * f * f + 147 * f + 78, (35 * f * f + 77 * f + 44) * L / 4, 35 * f * f + 63 * f + 27
    e_, g_, h_ = (35 * f * f + 63 * f + 26) * L / 4, (7 * f * f + 14 * f + 8) * L * L / 4, (7 * f * f + 14 * f + 6) * L * L / 4
    mloc = c[:, None, None] * np.stack([np.stack([a, b_, d_, -e_], 1), np.stack([b_, g_, e_, -h_], 1),
                                        np.stack([d_, e_, a, -b_], 1), np.stack([-e_, -h_, -b_, g_], 1)], 1)
    key = (ne, nd)
    if key not in _ASM:
        r = 2 * np.arange(ne)[:, None, None] + np.arange(4)[None, :, None]
        cc = 2 * np.arange(ne)[:, None, None] + np.arange(4)[None, None, :]
        _ASM[key] = (r * nd + cc).ravel()
    idx = _ASM[key]
    K = np.bincount(idx, weights=ke.ravel(), minlength=nd * nd).reshape(nd, nd)
    Mm = np.bincount(idx, weights=mloc.ravel(), minlength=nd * nd).reshape(nd, nd)
    return K, Mm


def beam_system_matrices(EI, mz, z, springs, K_f, K_r, K_hot, z_hot, GA=None, rot_springs=()):
    """матрицы K, M системы beam_system в одной плоскости (те же числа, что прежде собирались внутри beam_system).
    Возврат: K, M, индексы (iy, ip, ih) — смещение и поворот ротора, смещение горячей части; (m_r, I_t) ротора."""
    n = len(z)
    nd = 2 * n + 3
    le = np.diff(z)
    ei = 0.5 * (EI[:-1] + EI[1:]); me = 0.5 * (mz[:-1] + mz[1:])
    ga = None if GA is None else 0.5 * (GA[:-1] + GA[1:])
    K, Mm = _beam_assemble(ei, ga, me, le, nd)

    def node(zz):
        return int(np.argmin(np.abs(z - zz)))
    for zz, k in springs:
        i = node(zz); K[2 * i, 2 * i] += k
    for zz, k in rot_springs:
        i = node(zz); K[2 * i + 1, 2 * i + 1] += k
    iy, ip, ih = 2 * n, 2 * n + 1, 2 * n + 2
    mr, It, zc = INP["m_rotor"], INP["m_rotor"] * INP["rotor_L"] ** 2 / 12.0, INP["rotor_cg"]
    Mm[iy, iy] += mr; Mm[ip, ip] += It
    for zb, kb in ((INP["z_fb"], K_f), (INP["z_rb"], K_r)):
        i = node(zb)
        v = np.zeros(nd); v[iy] = 1.0; v[ip] = zb - zc; v[2 * i] = -1.0
        K += kb * np.outer(v, v)
    i = node(z_hot)
    Mm[ih, ih] += INP["m_hot"]
    v = np.zeros(nd); v[ih] = 1.0; v[2 * i] = -1.0
    K += K_hot * np.outer(v, v)
    return K, Mm, (iy, ip, ih), (mr, It)


def beam_system(EI, mz, z, springs, K_f, K_r, K_hot, z_hot, GA=None, rot_springs=(), f_max=None, n_modes=4, shapes=False,
                static=False):
    """система в одной плоскости (вертикальной или горизонтальной): корпус — балка Тимошенко (GA_s по узлам; None — Эйлер —
    Бернулли, тогда при тех же опорах результат совпадает с beam_modes), опоры — поступательные пружины springs [(z, k)] и
    поворотные rot_springs [(z, k_φ)]; ротор — жёсткое тело (смещение, поворот) на рамах K_f, K_r; горячая часть — масса на
    клетке K_hot. f_max — все моды ниже f_max (иначе первые n_modes). shapes — доли кинетической энергии (корпус, ротор,
    горячая часть) каждой моды; static — жёсткость системы под силой на центр масс ротора (как статика ccx: силы на массы
    ротора, шаг 1 вычтен). Возврат: dict(f, share, k_rotor)."""
    from scipy.linalg import eigh
    n = len(z)
    nd = 2 * n + 3
    K, Mm, (iy, ip, ih), (mr, It) = beam_system_matrices(EI, mz, z, springs, K_f, K_r, K_hot, z_hot, GA=GA, rot_springs=rot_springs)
    if f_max is not None:
        # все моды ниже f_max — обратная постановка M·v = μ·K·v, ω² = 1/μ. У согласованной M узлов поворота масса ~1e-4
        # против сотен кг (cond M ~ 1e15), K обусловлена хорошо (~1e5). Прямая K·v = ω²·M·v с подмножеством по значению
        # (LAPACK gvx) теряла малые корни: на 600 случайных геномах 582 вызова с ошибкой > 1 %, до 15×, и ложные 0 Гц
        # у 132 (проверка 04.12.2026: невязка ‖Kv − ω²Mv‖/‖Kv‖ — 1,8 у прежней, 6·1e−13 у обратной; число корней ниже
        # пробных частот — по инерции LDLᵀ(K − ω²M), совпало с обратной). K положительно определена (опоры на землю).
        mu, V = eigh(Mm, K, subset_by_value=(1.0 / (2 * math.pi * f_max) ** 2, np.inf))
        w2, V = 1.0 / mu[::-1], V[:, ::-1]
        if not shapes:
            V = None
    elif shapes:
        w2, V = eigh(K, Mm, subset_by_index=[0, n_modes - 1])
    else:
        w2 = eigh(K, Mm, eigvals_only=True, subset_by_index=[0, n_modes - 1]); V = None
    out = dict(f=np.sqrt(np.maximum(w2, 0.0)) / (2 * math.pi))
    if shapes:
        nc = 2 * n
        e_case = np.einsum("ik,ij,jk->k", V[:nc], Mm[:nc, :nc], V[:nc])
        e_rot = mr * V[iy] ** 2 + It * V[ip] ** 2
        e_hot = INP["m_hot"] * V[ih] ** 2
        tot = np.maximum(e_case + e_rot + e_hot, 1e-30)
        out["share"] = np.stack([e_case / tot, e_rot / tot, e_hot / tot], 1)
        # доля эффективной массы поступательного движения (≈ 1 — двигатель смещается целиком, как жёсткое тело)
        r = np.zeros(nd); r[0:nc:2] = 1.0; r[iy] = 1.0; r[ih] = 1.0
        Mr = Mm @ r
        vMv = np.maximum(np.einsum("ik,ij,jk->k", V, Mm, V), 1e-30)
        out["eff_trans"] = (Mr @ V) ** 2 / (r @ Mr) / vMv
        # поворот жёсткого тела вокруг центра масс системы (тангаж или рыскание): w = z·φ, ψ = φ у корпуса и ротора, затем
        # M-ортогонально к поступательному r
        q = np.zeros(nd); q[0:nc:2] = z; q[1:nc:2] = 1.0; q[iy] = INP["rotor_cg"]; q[ip] = 1.0; q[ih] = z_hot
        q = q - (Mr @ q) / (r @ Mr) * r
        Mq = Mm @ q
        out["eff_rot"] = (Mq @ V) ** 2 / max(float(q @ Mq), 1e-30) / vMv
    if static:
        u = np.linalg.solve(K, np.eye(nd)[iy])
        out["k_rotor"] = float(1.0 / u[iy])
    return out


def strut_feet(N, chord, w):
    """нога стойки на стенке (окно стенки w у плоскости рамы): по нормали k_fn (форма k_pad, свой коэффициент C_FOOT),
    вдоль стенки k_ft (k_inplane, пятно радиуса chord/2), поворот в плоскости (r, z) k_fr = C_FOOT_R·k_form·c²"""
    return dict(k_fn=C_FOOT * w["k_form"], k_ft=k_inplane(w, max(0.5 * chord, 0.01)), k_fr=C_FOOT_R * w["k_form"] * chord ** 2)


def frame_stiffness(N, L0, lean_deg, bow, cone_deg, chord, tc, E, k_fn=np.inf, k_ft=np.inf, k_fr=np.inf):
    """рама подшипника на стенке с податливостью ног стоек (п. 11, 12 плана). Стойка — ось a (навал ψ, конус χ), осевая
    жёсткость k_a с изгибом оси (как strut_frame), изгиб поперёк: в слабой плоскости 12·E·I_min/L³, вдоль хорды (≈ ось
    двигателя) 12·E·I_max/L³ с поворотной пружиной ноги k_fr: k = 12EI/L³ − 36(EI)²/(L⁴·(4EI/L + k_fr)) (заделка → шарнир,
    предел 3EI/L³). Нога — пружины по нормали k_fn и вдоль стенки k_ft, последовательно со стойкой (тензоры 3×3 в осях
    радиус, окружность, ось). Боковая K_lat = N/2·(K_rr + K_θθ) (N ≥ 3), осевая k_z = N·K_zz."""
    psi, chi = math.radians(lean_deg), math.radians(cone_deg)
    L = L0 / max(math.cos(psi) * math.cos(chi), 0.2)
    t = tc * chord
    A = 0.685 * chord * t
    Iw = 0.0393 * chord * t ** 3
    Is = I_STRONG_C * t * chord ** 3
    e = bow * L
    k_a = 1.0 / (L / (E * A) + (8.0 / 15.0) * e * e * L / (E * Iw))
    k_w = 12.0 * E * Iw / L ** 3
    EIs = E * Is
    k_s = 12.0 * EIs / L ** 3
    if k_fr != np.inf:
        k_s -= 36.0 * EIs * EIs / L ** 4 / (4.0 * EIs / L + k_fr)
    a = np.array([math.cos(psi) * math.cos(chi), math.sin(psi) * math.cos(chi), math.sin(chi)])
    es = np.array([0.0, 0.0, 1.0]) - a[2] * a
    es /= max(np.linalg.norm(es), 1e-12)
    ew = np.cross(a, es)
    Ks = k_a * np.outer(a, a) + k_w * np.outer(ew, ew) + k_s * np.outer(es, es)
    C = np.linalg.inv(Ks) + np.diag([0.0 if k_fn == np.inf else 1.0 / k_fn, 0.0 if k_ft == np.inf else 1.0 / k_ft,
                                     0.0 if k_ft == np.inf else 1.0 / k_ft])
    Ke = np.linalg.inv(C)
    return dict(K_lat=float(N / 2.0 * (Ke[0, 0] + Ke[1, 1])), k_z=float(N * Ke[2, 2]), k_a=float(k_a), k_s=float(k_s), k_w=float(k_w), L=float(L))


def shell_freqs_donnell(R, Lz, A11, A22, A12, A66, D11, D22, D12, D66, rho_s, f_max, n_cap=200, m_cap=60):
    """все частоты ортотропной оболочки (Доннелл, шарнир по концам) с n ≥ 2 ниже f_max, Гц: [(f, m, n)] по возрастанию.
    При каждом n частота растёт с m — перебор m прекращается, когда наименьшая по n частота выше f_max."""
    det = A11 * A22 - A12 * A12
    w2max = (2 * math.pi * f_max) ** 2
    nb = int(R * (w2max * rho_s / max(D22, 1e-30)) ** 0.25) + 3     # выше nb изгиб по окружности один даёт f > f_max
    n = np.arange(2, max(3, min(nb, n_cap)) + 1, dtype=float)
    k = n / R
    out = []
    for m in range(1, m_cap + 1):
        lam = m * math.pi / Lz
        Db = D11 * lam ** 4 + 2 * (D12 + 2 * D66) * lam ** 2 * k ** 2 + D22 * k ** 4
        den = A11 * k ** 4 + (det / A66 - 2 * A12) * lam ** 2 * k ** 2 + A22 * lam ** 4
        w2 = (Db + det * lam ** 4 / (R * R * den)) / rho_s
        sel = np.where(w2 < w2max)[0]
        out += [(math.sqrt(max(w2[j], 0.0)) / (2 * math.pi), m, int(n[j])) for j in sel]
        if not len(sel):
            break
    return sorted(out)


# Шесть движений двигателя как жёсткого тела — одна точка правды подписей для быстрой модели и shell_ccx (ревью 04.12.2026:
# прежде тангаж складывался с вертикалью, рыскание — с боковым смещением, и пары мод ccx ↔ модель сводились неверно).
RIGID6 = {"x": "вбок (x)", "y": "вертикально (y)", "z": "вдоль оси (z)",
          "rx": "тангаж (вокруг x)", "ry": "рыскание (вокруг y)", "rz": "крен (вокруг оси)"}
RIGID_MIN = 0.5          # доля эффективной массы (или момента инерции), с которой мода — «двигатель на опорах»


def rigid6_kind(key):
    return "двигатель " + RIGID6[key]


def mode_class(kind):
    """класс моды для сведения пар ccx ↔ быстрая модель: x, y, z, rx, ry, rz (двигатель на опорах), rotor_x, rotor_y,
    rotor_z, hot, case, other. Понимает подписи обеих моделей."""
    k = kind or ""
    for key, lab in RIGID6.items():
        if k.startswith(rigid6_kind(key)):
            return key
    if k.startswith("ротор"):
        if "осев" in k:
            return "rotor_z"
        if "верт" in k:
            return "rotor_y"
        if "бок" in k:
            return "rotor_x"
        return "other"
    if k.startswith("горячая часть"):
        return "hot"
    if k.startswith(("корпус осевая", "картридж вдоль оси")):
        return "z"                    # корпус (у картриджа — обечайка с ротором) по оси
    if k.startswith(("корпус", "оболочка", "картридж")):
        return "case"
    return "other"


MODE_FAMILY = {"rotor_z": "z"}   # осевая: ccx относит её к движению двигателя по z (доля жёсткого тела велика), модель — к ротору


def mode_family(cls):
    """семейство класса для сведения пар: осевые моды ротора и двигателя — одно семейство (у ccx проекция на жёсткое тело
    ротора массой 569 кг на рамах велика, и подпись «двигатель вдоль оси»; у двухмассовой модели — «ротор осевая»)"""
    return MODE_FAMILY.get(cls, cls)


def _plane_modes(res, plane):
    """тип моды плоской модели: «двигатель …» (RIGID6), если эффективная масса поступательного движения или момент инерции
    поворота вокруг центра масс ≥ RIGID_MIN (двигатель движется почти целиком; в вертикальной плоскости — y или тангаж, в
    боковой — x или рыскание), иначе — по наибольшей доле кинетической энергии (корпус, ротор, горячая часть)"""
    names = ("корпус (изгиб)", "ротор на рамах", "горячая часть на клетке")
    kt, kr = {"верт.": ("y", "rx"), "бок.": ("x", "ry")}[plane]
    out = []
    er_all = res.get("eff_rot", np.zeros(len(res["f"])))
    for f, sh, ef, er in zip(res["f"], res["share"], res["eff_trans"], er_all):
        if max(ef, er) >= RIGID_MIN:
            kind = rigid6_kind(kt if ef >= er else kr)
        else:
            kind = f"{names[int(np.argmax(sh))]} ({plane})"
        out.append(dict(f=float(f), kind=kind, share=[round(float(x), 3) for x in sh], eff_trans=round(float(ef), 3),
                        eff_rot=round(float(er), 3)))
    return out


def system_modes(c, mounts=MOUNTS_DEFAULT, pad_bc=PAD_BC_DEFAULT):
    """все моды системы до F_MODES_TOP·f_op (п. 8–12 плана): вертикальная и горизонтальная плоскости (балка Тимошенко, опоры
    по схеме mounts с податливостью стенки под пятнами, рамы с податливостью ног стоек, клетка со сдвигом пальцев), осевые
    (корпус на z-пятнах, ротор на рамах), горячая часть на клетке (кручение с осевым сдвигом), оболочка по зонам (Доннелл).
    c — промежуточные величины evaluate_params."""
    p, variant, prof = c["p"], c["variant"], c["prof"]
    E, nu, Er = c["E"], c["nu"], c["Er"]
    f_top = freq_cover_Hz()
    pads = mount_pads(prof, c["minfo"], E, nu, Er, p=p)
    if pad_bc not in PAD_BCS:
        raise KeyError(f"условие на колодке {pad_bc!r}: допустимы {list(PAD_BCS)}")
    vert, lat, yaw, pitch, k_case_ax = mount_springs(pads, mounts, pad_bc=pad_bc)
    # рамы: стойки + ноги на стенке (у картриджа — на его обечайке 8 мм) + кольцо; у картриджа — посадка K_SPIGOT
    frames = {}
    for key, pre, zz, rr, Em in (("front", "f_", INP["z_fb"], c["rA"], c["mf"]["E"]), ("rear", "r_", INP["z_rb"], c["rE"], c["mr"]["E"])):
        if variant == "оболочка":
            w = wall_window(prof, zz, E, nu, Er)
        else:
            w = wall_sandwich(rr, 0.008, 0.0, c["E_ring"], c["nu_ring"], 1.0)
        ft = strut_feet(p[pre + "n"], p[pre + "chord"], w)
        fs = frame_stiffness(p[pre + "n"], rr - R_HUB, p[pre + "lean"], p[pre + "bow"], p[pre + "cone"], p[pre + "chord"], p[pre + "tc"], Em,
                             ft["k_fn"], ft["k_ft"], ft["k_fr"])
        K_lat = _ser(fs["K_lat"], c["rings"][key]["K_ring"])
        k_z = fs["k_z"]
        if variant == "картридж":
            K_lat, k_z = _ser(K_lat, K_SPIGOT), _ser(k_z, K_SPIGOT)
        frames[key] = dict(K_lat=K_lat, k_z=k_z, feet=ft, struts=fs)
    # клетка: длина пальца по геометрии (от r_hot до стенки или обечайки картриджа), сдвиг пальцев
    r_wall = float(np.interp(c["z_cage"], prof["z"], prof["r_i"])) if variant == "оболочка" else INP["zones"][4]["r_req"]
    cage = hot_cage(p, dr_offset=max(r_wall - 0.006 - INP["r_hot"], 0.0), shear=True, T=c.get("T_cage", 600.0))
    K_hot = _ser(cage["K"], c["rings"]["cage"]["K_ring"])
    if variant == "картридж":
        K_hot = _ser(K_hot, K_SPIGOT)
    # балка корпуса: EI как в прежней модели, сдвиг GA_s = κ·G·2π·r·t_экв (κ = 1/2)
    GA = KAPPA_TUBE * E / (2 * (1 + nu)) * 2 * math.pi * c["rmb"] * c["tb"]
    args = (c["EI"], c["mz_lin"], c["zb"])
    kw = dict(GA=GA, f_max=f_top, shapes=True, static=True)
    rv = beam_system(*args, vert, frames["front"]["K_lat"], frames["rear"]["K_lat"], K_hot, c["z_hot"], rot_springs=pitch, **kw)
    rl = beam_system(*args, lat, frames["front"]["K_lat"], frames["rear"]["K_lat"], K_hot, c["z_hot"], rot_springs=yaw, **kw)
    # осевые: корпус (с горячей частью и статором) на z-пятнах, ротор на рамах
    M_case = c["mass"] + INP["m_hot"] + M_INTERNAL + c["m_cart_case"]
    k_rot_ax = frames["front"]["k_z"] + frames["rear"]["k_z"]
    Ka = np.array([[k_case_ax + k_rot_ax, -k_rot_ax], [-k_rot_ax, k_rot_ax]])
    from scipy.linalg import eigh
    w2a, Va = eigh(Ka, np.diag([M_case, INP["m_rotor"]]))
    ax = []
    for j in range(2):
        e_case, e_rot = M_case * Va[0, j] ** 2, INP["m_rotor"] * Va[1, j] ** 2
        ax.append(dict(f=float(math.sqrt(max(w2a[j], 0.0)) / (2 * math.pi)),
                       kind="ротор осевая на рамах" if e_rot >= e_case else "корпус осевая на опорах",
                       share=[round(float(e_case / (e_case + e_rot)), 3), round(float(e_rot / (e_case + e_rot)), 3), 0.0]))
    f_rot_rigid_ax = math.sqrt(k_rot_ax / INP["m_rotor"]) / (2 * math.pi)
    # осевая статика под силой на роторе (как шаг ccx «сила по z на ротор»): рамы и корпус последовательно
    k_z = _ser(k_rot_ax, k_case_ax)
    u_case_over_rotor_z = k_rot_ax / (k_rot_ax + k_case_ax)
    # горячая часть: кручение с осевым сдвигом (изгиб пальцев по b, I_z = m·r_hot² — оценка сверху) и растяжение пальцев
    hot = [dict(f=math.sqrt(cage["N"] * cage["k_th"] / INP["m_hot"]) / (2 * math.pi), kind="горячая часть на клетке (кручение)",
                share=[0.0, 0.0, 1.0]),
           dict(f=math.sqrt(cage["N"] * cage["k_ax"] / INP["m_hot"]) / (2 * math.pi), kind="горячая часть на клетке (ось)",
                share=[0.0, 0.0, 1.0])]
    # оболочка по зонам — все (m, n) ниже f_top
    shell = []
    for zr in c["zone_shell"]:
        for f, mm, nn in shell_freqs_donnell(*zr["args"], f_top):
            shell.append(dict(f=float(f), kind=f"оболочка m={mm} n={nn} ({zr['zone']})", share=[1.0, 0.0, 0.0]))
    fv, fl = _plane_modes(rv, "верт."), _plane_modes(rl, "бок.")
    modes_all = sorted([m for m in fv + fl + ax + hot + shell if m["f"] <= f_top], key=lambda m: m["f"])
    f_min = min([m["f"] for m in modes_all] or [f_top])
    return dict(mounts=mounts, pad_bc=pad_bc, E_basis=c.get("E_basis", "hot"), f_top=f_top, fb_vert=[m["f"] for m in fv], fb_lat=[m["f"] for m in fl], f_ax=ax[0]["f"],
                f_ax_rotor_rigid_case=f_rot_rigid_ax, vert=fv, lat=fl, ax=ax, hot=hot, shell=shell, modes_all=modes_all, f_min=f_min,
                k_x=rl["k_rotor"], k_y=rv["k_rotor"], k_z=k_z, k_rot_ax=k_rot_ax, k_case_ax=k_case_ax,
                u_case_over_rotor_z=u_case_over_rotor_z,
                pads={k: {kk: v[kk] for kk in ("z", "th", "r", "k_n", "k_t", "boss_factor", "k_ring")} for k, v in pads.items()},
                frames={k: dict(K_lat=v["K_lat"], k_z=v["k_z"], **v["feet"]) for k, v in frames.items()},
                cage=dict(K=K_hot, K_fingers=cage["K"], L=cage["L"], phi_th=cage["phi_th"],
                          f_rigid_case=math.sqrt(cage["K"] / INP["m_hot"]) / (2 * math.pi)), GA=GA)


FREQ_E_BASES = ("hot", "cold")


def cold_basis(c, shell_mat, route):
    """промежуточные величины мод системы при E(20 °C) у всех деталей — основа шага частот ccx без PERTURBATION (ревью
    04.12.2026: калибровать по ccx при том же E). Жёсткости, линейные по E (EI балки, A·D зон оболочки, кольца рам),
    пересчитываются отношением E(20)/E(T) своего материала; пятна, рамы и пальцы — со свойствами при 20 °C."""
    m20 = mat_props(shell_mat, 20.0)
    r = m20["E"] / c["E"]
    mf20 = mat_props("ti64" if route != "литьё" else shell_mat, 20.0)
    mr20 = mat_props("in718p", 20.0)
    Er20 = m20["E"] if c["variant"] == "оболочка" else mat_props("ti64", 20.0)["E"]
    rr = Er20 / c["E_ring"]
    zs = [dict(z, args=tuple(a * r if 2 <= k <= 9 else a for k, a in enumerate(z["args"]))) for z in c["zone_shell"]]
    rings = {k: dict(v, K_ring=v["K_ring"] * rr) for k, v in c["rings"].items()}
    return dict(c, E=m20["E"], nu=m20["nu"], mf=mf20, mr=mr20, E_ring=Er20, nu_ring=mat_props("ti64", 20.0)["nu"], rings=rings,
                EI=c["EI"] * r, zone_shell=zs, T_cage=20.0, E_basis="cold")


# =========================================================================== критерий частот: полосы отстройки (FREQ_BANDS)
def rotor_freqs():
    """частоты вращения роторов, Гц (центры полос «1×» и «2×»; KV-3 — один вал)"""
    return [float(f) for f in INP["f_rotors"]]


def freq_bands(f_rotors=None, unc=None, table=None):
    """полосы [lo, hi] вокруг центров таблицы (FREQ_BANDS): per_rotor — у каждого ротора, f_Hz — абсолютные. Полуширина
    half_width (hw0) задаёт края fc·(1 ∓ hw0); множитель неопределённости модели unc (по умолчанию FREQ_UNC; для ccx — 1)
    расширяет их симметрично в логарифмах: lo = fc·(1 − hw0)/unc, hi = fc·(1 + hw0)·unc — мода, у которой f/unc или
    f·unc лежит в исходной полосе, попадает в расширенную (ревью 04.12.2026: линейное hw0 + ln unc у верхнего края уже)"""
    tab = FREQ_BANDS if table is None else table
    f_rotors = rotor_freqs() if f_rotors is None else [float(f) for f in f_rotors]
    u = FREQ_UNC if unc is None else float(unc)
    if not u >= 1.0:
        raise ValueError(f"множитель неопределённости частот {u!r}: должен быть ≥ 1")
    out = []
    for e in tab["centers"]:
        hw0 = float(e.get("half_width", tab["half_width"]))
        if "per_rotor" in e:
            fcs = [(e["name"] + (f" (ротор {k + 1})" if len(f_rotors) > 1 else ""), e["per_rotor"] * fr) for k, fr in enumerate(f_rotors)]
        else:
            fcs = [(e["name"], float(e["f_Hz"]))]
        for nm, fc in fcs:
            lo, hi = fc * (1.0 - hw0) / u, fc * (1.0 + hw0) * u
            out.append(dict(name=nm, fc=fc, lo=lo, hi=hi, half_width=hw0, unc=u, half_width_log=0.5 * math.log(hi / lo),
                            source=e.get("source", tab.get("source", ""))))
    return sorted(out, key=lambda b: b["fc"])


def freq_cover_Hz(f_rotors=None, unc=None, table=None):
    """до какой частоты нужны все моды: FREQ_COVER · верх самой высокой полосы (KV-3: 1,1 · 1,15 · 2 · f_op ≈ 630 Гц)"""
    return FREQ_COVER * max(b["hi"] for b in freq_bands(f_rotors, unc, table))


def _log_margin(f, b):
    """запас моды f до полосы b в логарифмах: > 0 — расстояние до ближайшего края снаружи, < 0 — заглубление внутрь"""
    f = max(float(f), 1e-12)
    return max(math.log(b["lo"] / f), math.log(f / b["hi"]))


def band_margin(modes, f_rotors=None, unc=None, table=None):
    """каждой моде (dict с "f" или число, Гц) — ближайшая полоса и запас margin = max(ln(lo/f), ln(f/hi)) (< 0 — мода в
    полосе; в логарифмах, поэтому края расширенной полосы симметричны), заглубление depth = max(0, −margin)/half_width_log
    ∈ [0, 1] (1 — мода в среднем геометрическом краёв √(lo·hi)). Возврат: список строк по порядку мод."""
    bands = freq_bands(f_rotors, unc, table)
    rows = []
    for m in modes:
        f = float(m["f"]) if isinstance(m, dict) else float(m)
        best = min(bands, key=lambda b: _log_margin(f, b))
        mg = _log_margin(f, best)
        rows.append(dict(f=f, kind=(m.get("kind") if isinstance(m, dict) else None), band=best["name"], fc=best["fc"], margin=mg,
                         depth=min(1.0, max(0.0, -mg) / best["half_width_log"]), ok=bool(mg >= 0.0)))
    return rows


def freq_unc_info():
    """множитель неопределённости частот, откуда он и статус критерия: без калибровки по ccx — FREQ_STATUS_UNCAL"""
    cal = FREQ_UNC_SOURCE is not None
    return dict(value=float(FREQ_UNC), source=FREQ_UNC_SOURCE if cal else "нет калибровки по ccx: множитель 1,0, полосы не расширены",
                calibrated=cal, status=(f"откалибрована по ccx: {FREQ_UNC_SOURCE}" if cal else FREQ_STATUS_UNCAL),
                half_width=float(FREQ_BANDS["half_width"]),
                widening=f"края fc·(1 − {FREQ_BANDS['half_width']})/{FREQ_UNC:g} … fc·(1 + {FREQ_BANDS['half_width']})·{FREQ_UNC:g}")


def freq_check(modes, f_rotors=None, unc=None, table=None):
    """критерий частот по списку мод: ограничение — наибольшее заглубление в полосу; моды в полосах, худшая мода"""
    rows = band_margin(modes, f_rotors, unc, table)
    inside = [r for r in rows if not r["ok"]]
    worst = min(rows, key=lambda r: r["margin"]) if rows else None
    return dict(cons=max([r["depth"] for r in rows] or [0.0]), n_in_band=len(inside), worst=worst, rows=rows)


# =========================================================================== каналы
CHANNELS = [  # (система, d, м, длина-оценка, назначение) — порядок встраивания по гену emb
    ("топливо", None, None, "дерево Мюррея: подвод → 14 форсунок (k = 2,41 — manifold_results)"),
    ("масло, передняя опора", 0.022, 0.30, "подвод Ø12 и слив Ø22 мм в служебной стойке (shell_topo RADIAL_CH)"),
    ("масло, задняя опора", 0.022, 0.45, "то же у задней рамы"),
    ("отбор воздуха", 0.020, 0.50, "2 × Ø20 мм к охлаждению диска турбины (shell_topo AXIAL_CH)"),
    ("датчики", 0.016, 0.60, "2 × Ø16 мм проводка термопар и давления (shell_topo AXIAL_CH)"),
]


def fuel_tree(p, prof, n_pts=2):
    n = INP["fuel"]["n_inj"]
    z_inj = INP["zones"][3]["z0"] + 0.25 * (INP["zones"][3]["z1"] - INP["zones"][3]["z0"])
    R = float(np.interp(z_inj, prof["z"], prof["r_m"]))
    C = 2 * math.pi * R
    port_s = (0.75 + 0.5 * (p["fuel_port"] - 0.5)) * C       # подвод — снизу ± четверть окружности
    port_z = INP["zones"][3]["z1"] - 0.02
    ss = (np.arange(n) + 0.5) / n * C
    # развёртка с переносом через шов к ближайшей стороне подвода
    ss = np.where(ss - port_s > C / 2, ss - C, np.where(port_s - ss > C / 2, ss + C, ss))
    T = np.stack([np.full(n, z_inj), ss], 1)
    order = np.argsort(ss)
    segs = S.murray_tree((port_z, port_s), T, INP["fuel"]["d_leaf"], k=p["murray_k"] if "murray_k" in p else INP["fuel"]["k"],
                         order=order, n_pts=n_pts)
    Ltot = sum(float(np.sum(np.linalg.norm(np.diff(sg["pts"], axis=0), axis=1))) for sg in segs)
    dmax = max(sg["d"] for sg in segs)
    return segs, dict(L=Ltot, d_max=dmax, R=R, z_inj=z_inj)


# =========================================================================== оценка
def evaluate_params(p, variant, with_geom=False, mounts=MOUNTS_DEFAULT, legacy=False, freq_E="hot", pad_bc=PAD_BC_DEFAULT):
    """оценка формы. По умолчанию — моды системы по п. 8–12 плана (out["modes"], out["modes_all"], objs f_min_sys_Hz,
    f_vert_Hz, f_lat_Hz, f_ax_Hz, k_x_sys, k_y_sys) и критерий частот владельца 03.12.2026: cons["freq"] — наибольшее
    заглубление моды в полосу ±15 % (FREQ_BANDS, band_margin), out["freq"] и objs freq_* (запас, полоса, статус
    freq_status — «модель не откалибрована по ccx», пока FREQ_UNC не задан калибровкой). Прежние objs f_min_Hz, f_beam_Hz
    (балка Эйлера — Бернулли на жёстких опорах) и cons_freq_old (прежний критерий ≥ 1,15·f_op) — только для сравнения.
    legacy=True — прежняя модель целиком (регрессия: прежний критерий в cons["freq"], без мод системы). mounts — схема
    крепления в пакете (MOUNT_SCHEMES). freq_E — основа E мод системы: hot (рабочая: стенка при средней T, стойки и
    пальцы при своих T; по умолчанию — для критерия) или cold (все при 20 °C — как шаг частот ccx без PERTURBATION; для
    сверки и калибровки по ccx). pad_bc — колодки цапф: clamp (по умолчанию) или pin (PAD_BCS)."""
    if freq_E not in FREQ_E_BASES:
        raise ValueError(f"freq_E: {FREQ_E_BASES}, не {freq_E!r}")
    scheme = mounts                     # имя схемы; ниже «mounts» — список пятен опор (геометрия, как прежде)
    if scheme not in MOUNT_SCHEMES:
        raise KeyError(f"схема опор {scheme!r}: допустимы {sorted(MOUNT_SCHEMES)}")
    prof = profiles(p, variant)
    z, r_m, t, r_i, r_o = prof["z"], prof["r_m"], prof["t"], prof["r_i"], prof["r_o"]
    dz = np.gradient(z)
    route = p["route"]
    shell_mat = "ti64" if route == "печать" else p["cast_mat"]
    zi = _zone_of(z)
    T_z = T_wall(z)
    T_mean = float(np.mean(T_z))
    mp = mat_props(shell_mat, T_mean)
    rho_m = mp["rho"]
    # ---------------- масса стенки
    t_s = np.where(prof["core"] > 0, np.minimum(p["skin"], 0.5 * t), 0.5 * t)
    t_c = prof["t_core"]
    t_solid_eq = t - t_c + prof["rho"] * t_c                       # металл в стенке на единицу площади / ρ
    m_wall = float(np.sum(2 * math.pi * r_m * t_solid_eq * dz) * rho_m)
    V_wall = float(np.sum(2 * math.pi * r_m * t * dz))
    V_core = float(np.sum(2 * math.pi * r_m * t_c * dz))
    lat_frac = V_core / V_wall
    area = float(np.sum(2 * math.pi * r_o * dz))
    R_ref = float(np.sum(r_o * dz) / np.sum(dz))
    mounts, minfo = mounts_of(p, R_ref)
    segs = rib_segments(p, R_ref, mounts)
    rs = rib_stats(segs, p, R_ref, area)
    m_ribs = rs["V"] * rho_m
    # ---------------- рамы
    E_case = mp["E"]
    rA = float(np.interp(INP["z_fb"], z, r_i)) if variant == "оболочка" else INP["zones"][0]["r_req"]
    rE = float(np.interp(INP["z_rb"], z, r_i)) if variant == "оболочка" else INP["zones"][4]["r_req"]
    emb = p["emb"]
    d_serv_f = 0.022 if emb >= 2 else 0.0
    d_serv_r = 0.022 if emb >= 3 else 0.0
    mf = mat_props("ti64" if route != "литьё" else shell_mat, INP["zones"][0]["T"])
    fr_f = strut_frame(p["f_n"], rA - R_HUB, p["f_lean"], p["f_bow"], p["f_cone"], p["f_chord"], p["f_tc"], mf["E"], mf["alpha"],
                       INP["zones"][0]["T"], T_HUB[0], INP["zones"][0]["T"], rA, R_HUB, d_serv_f, mf["rho"])
    mr = mat_props("in718p", T_STRUT_REAR)
    fr_r = strut_frame(p["r_n"], rE - R_HUB, p["r_lean"], p["r_bow"], p["r_cone"], p["r_chord"], p["r_tc"], mr["E"], mr["alpha"],
                       INP["zones"][4]["T"], T_HUB[1], T_STRUT_REAR, rE, R_HUB, d_serv_r, mr["rho"])
    # кольца рам: податливость кольца последовательно со стойками (ring_coeff — свой КЭ); у картриджа кольцо — на его обечайке 8 мм
    t_at = lambda zz: float(np.interp(zz, z, t)) if variant == "оболочка" else 0.008  # noqa: E731
    E_ring = mp["E"] if variant == "оболочка" else mat_props("ti64", 300.0)["E"]
    rings = {}
    z_cage = INP["zones"][4]["z0"] + p["hf_span"]
    for key, zz, Nn, Rr in (("front", INP["z_fb"], p["f_n"], rA), ("rear", INP["z_rb"], p["r_n"], rE), ("cage", z_cage, p["hf_n"],
                            float(np.interp(z_cage, z, r_i)) if variant == "оболочка" else INP["zones"][4]["r_req"])):
        I_r = ring_I(Rr, t_at(zz), p["ring_h"], p["ring_w"] + p["rib_fillet"])
        Kr = E_ring * I_r / (ring_coeff(int(Nn)) * Rr ** 3)
        rings[key] = dict(K_ring=Kr, I=I_r, R=Rr, mass=2 * math.pi * Rr * (p["ring_w"] + p["rib_fillet"]) * p["ring_h"] * rho_m)
    fr_f["K_struts"], fr_r["K_struts"] = fr_f["K_lat"], fr_r["K_lat"]
    fr_f["K_lat"] = 1.0 / (1.0 / fr_f["K_struts"] + 1.0 / rings["front"]["K_ring"])
    fr_r["K_lat"] = 1.0 / (1.0 / fr_r["K_struts"] + 1.0 / rings["rear"]["K_ring"])
    sy_f = mf["sy"] * K_ROUTE["печать"] / SF_YIELD
    sy_r = mr["sy"] * K_ROUTE["печать"] / SF_YIELD
    cage = hot_cage(p)
    cage["K_fingers"] = cage["K"]
    cage["K"] = 1.0 / (1.0 / cage["K_fingers"] + 1.0 / rings["cage"]["K_ring"])
    # ---------------- каналы
    fsegs, finfo = fuel_tree(p, prof)
    emb_list = [CHANNELS[k][0] for k in range(min(emb, 5))]
    t_wall_at = lambda zz: float(np.interp(zz, z, t))  # noqa: E731
    boss_m = 0.0
    ch_mass = 0.0
    pipes_ext = 0
    if "топливо" in emb_list:
        for sg in fsegs:
            Ls = float(np.sum(np.linalg.norm(np.diff(sg["pts"], axis=0), axis=1)))
            need = sg["d"] + 2 * SKIN_CHANNEL
            zz = float(sg["pts"][len(sg["pts"]) // 2, 0])
            avail = t_wall_at(zz) + (0.6 * p["rib_h"] if rs["L"] > 3.0 else 0.0)   # рёбра частой сетки несут канал (оценка)
            boss_m += max(0.0, need - avail) * need * Ls * rho_m
            ch_mass -= math.pi / 4 * sg["d"] ** 2 * Ls * rho_m * (need <= avail)
    else:
        pipes_ext += 1 + INP["fuel"]["n_inj"]                     # кольцо-коллектор + трубки к форсункам
        ch_mass += (finfo["L"] * 0.6) * math.pi * 0.012 * 0.0015 * 7850 + 0.5 * (1 + INP["fuel"]["n_inj"])
    for (nm, d, Lc, _) in CHANNELS[1:]:
        if nm in emb_list:
            ch_mass += math.pi * ((d / 2 + SKIN_CHANNEL) ** 2 - (d / 2) ** 2) * Lc * rho_m
        else:
            pipes_ext += 2
            ch_mass += 2 * (Lc * math.pi * d * 0.0015 * 7850 + 0.5)
    # ---------------- опоры (бобышки цапф и тяги: 3 × 6 кг при бобышке по умолчанию — оценка; другие размеры — плюс разность
    # объёма трёх бобышек), опорное кольцо в плоскости цапф (как кольца рам: (ring_w + скругление) × ring_h) и итоговая масса
    pb = dict(GENE_DEFAULTS, **{k: p[k] for k in GENE_DEFAULTS if k in p})
    m_mounts = M_MOUNTS + 3.0 * rho_m * (boss_volume(pb["boss_r"], pb["boss_h"]) - boss_volume(BOSS_DEFAULT["boss_r"], BOSS_DEFAULT["boss_h"]))
    m_mring = 0.0
    if pb["mring"] == "есть":
        r_mr = float(np.interp(minfo["z_side"], z, r_o)) + 0.5 * pb["mring_h"]
        m_mring = 2 * math.pi * r_mr * (pb["mring_w"] + p["rib_fillet"]) * pb["mring_h"] * rho_m
    m_rings = sum(r_["mass"] for r_ in rings.values())
    mass = m_rings + m_wall + m_ribs + fr_f["mass"] + fr_r["mass"] + cage["mass"] + boss_m + max(ch_mass, -0.5 * m_wall) + m_mounts + m_mring
    m_cart_case = 0.0
    if variant == "картридж":
        # корпус картриджа (статор внутри) — тонкая стальная/титановая обечайка 8 мм по требуемому радиусу (оценка)
        m_cart_case = float(np.sum(2 * math.pi * R_REQ * 0.008 * dz) * 4430.0)
    # ---------------- прочность стенки по зонам
    E, nu, alpha = mp["E"], mp["nu"], mp["alpha"]
    Er, Sr = lattice_rel(float(np.mean(prof["rho"])))
    route_k = K_ROUTE["печать"] if route == "печать" else (K_ROUTE["литьё_ti"] if shell_mat == "ti64" else K_ROUTE["литьё_сталь"])
    u_wall, u_core, worst = 0.0, 0.0, None
    sig_th_max = 0.0
    zone_rows = []
    rib_bz = rs["by_zone"]
    p_z = np.array([INP["zones"][k]["p_g"] for k in zi])
    Nth_z, Nphi_z = membrane_shell(z, r_m, t, p_z)
    for k, zn in enumerate(INP["zones"]):
        m = zi == k
        R = float(np.mean(r_m[m])); tt = float(np.mean(t[m])); tc = float(np.mean(t_c[m])); ts = tt - tc
        Lz = zn["z1"] - zn["z0"]
        circA = 2 * math.pi * R * Lz
        a_hoop = rib_bz[k, 1] / circA            # размазанная «толщина» рёбер по окружности (вклад в жёсткость s⁴)
        a_ax = rib_bz[k, 0] / circA
        t_hoop = ts + Er * tc + a_hoop
        t_ax = ts + Er * tc + a_ax
        # безмоментная теория оболочки вращения (кривизна меридиана), наибольшее по зоне
        t_hz = (t - t_c + Er * t_c)[m] + a_hoop
        t_az = (t - t_c + Er * t_c)[m] + a_ax
        sth_z = Nth_z[m] / t_hz
        sz_z = Nphi_z[m] / t_az
        svm_z = np.sqrt(sth_z ** 2 - sth_z * sz_z + sz_z ** 2)
        jm = int(np.argmax(svm_z))
        sth, sz, svm = float(sth_z[jm]), float(sz_z[jm]), float(svm_z[jm])
        mpz = mat_props(shell_mat, float(np.max(T_z[m])))
        allow = route_k * mpz["sy"] / SF_YIELD
        # температура стенки растёт линейно по длине каждой ступени (оценка); на границах зон — излом с перепадом
        # наклона ΔS. Решение для оболочки (балка на упругом основании, функция Грина): σ_x = 0,361·EαΔS√(Rt),
        # σ_θ = 0,196·EαΔS√(Rt), по Мизесу не больше 0,49·EαΔS√(Rt) (вывод — README)
        s_th = 0.0
        for zb_ in (zn["z0"], zn["z1"]):
            dS = abs(T_kink(zb_))
            s_th = max(s_th, 0.49 * mpz["E"] * mpz["alpha"] * dS * math.sqrt(R * tt))
        Kt = 1.0 + (C_KT * math.sqrt(min(p["rib_h"], tt) / p["rib_fillet"]) if (rib_bz[k, 2] > 0) else 0.0)
        speak = Kt * svm + s_th
        u = speak / allow
        uc = (Er / max(Sr, 1e-9)) * (sth / mpz["E"]) * mpz["E"] / (mpz["sy"] * route_k) if tc > 1e-6 else 0.0
        zone_rows.append(dict(zone=zn["name"], R=R, t=tt, t_core=tc, sig_hoop=sth, sig_vm=svm, sig_th=s_th, Kt=Kt, u=u, u_core=uc, allow=allow))
        if u > u_wall:
            u_wall, worst = u, zn["name"]
        u_core = max(u_core, uc)
        sig_th_max = max(sig_th_max, s_th)
    # ---------------- частоты: оболочка по зонам
    f_shell = np.inf; f_shell_mode = None
    zone_shell = []
    for k, zn in enumerate(INP["zones"]):
        row = zone_rows[k]
        R, tt, tc = row["R"], row["t"], row["t_core"]
        ts = tt - tc
        Lz = zn["z1"] - zn["z0"]
        Am = E / (1 - nu * nu) * (ts + Er * tc)
        if tc > 1e-6:
            tsk = 0.5 * ts
            Iw = 2 * (tsk ** 3 / 12 + tsk * (0.5 * (tt - tsk)) ** 2) + Er * tc ** 3 / 12
        else:
            Iw = tt ** 3 / 12
        Dw = E / (1 - nu * nu) * Iw
        circA = 2 * math.pi * R * Lz
        # рёбра зоны размазаны (Baruch & Singer — приём; эксцентриситет — переносом оси, оценка)
        Azz_r, Ass_r, Azs_r = rib_bz[k, 0] / circA, rib_bz[k, 1] / circA, rib_bz[k, 3] / circA
        Izz_r, Iss_r, Izs_r = rib_bz[k, 4] / circA, rib_bz[k, 5] / circA, rib_bz[k, 6] / circA
        A11 = Am + E * Azz_r; A22 = Am + E * Ass_r
        A12 = nu * Am + E * Azs_r; A66 = E / (2 * (1 + nu)) * (ts + Er * tc) + E * Azs_r
        ecc2 = (0.5 * tt + 0.5 * p["rib_h"]) ** 2
        D11 = Dw + E * (Izz_r + Azz_r * ecc2); D22 = Dw + E * (Iss_r + Ass_r * ecc2)
        D12 = nu * Dw + E * (Izs_r + Azs_r * ecc2); D66 = Dw * (1 - nu) / 2 + E * (Izs_r + Azs_r * ecc2)
        m_ns = (M_INTERNAL / 2.0) / circA if k in (1, 2) else 0.0
        rho_s = rho_m * (ts + prof["rho"].mean() * tc) + rho_m * rib_bz[k, 2] / max(circA, 1e-12) + m_ns
        f, mm, nn = shell_freq_donnell(R, Lz, A11, A22, A12, A66, D11, D22, D12, D66, rho_s)
        zone_shell.append(dict(zone=zn["name"], args=(R, Lz, A11, A22, A12, A66, D11, D22, D12, D66, rho_s)))
        if f < f_shell:
            f_shell, f_shell_mode = f, dict(zone=zn["name"], m=mm, n=nn)
    # ---------------- частоты: балочная модель системы
    zb = np.linspace(0.0, z[-1], 41)
    rmb = np.interp(zb, z, r_m); tb = np.interp(zb, z, t - t_c + Er * t_c)
    axr = np.zeros_like(zb)
    for k in range(5):
        circA = 2 * math.pi * zone_rows[k]["R"] * (INP["zones"][k]["z1"] - INP["zones"][k]["z0"])
        mzk = (zb >= INP["zones"][k]["z0"]) & (zb <= INP["zones"][k]["z1"])
        axr[mzk] = rib_bz[k, 0] / max(circA, 1e-12)
    EI = E * math.pi * rmb ** 3 * (tb + axr)
    mz_lin = 2 * math.pi * rmb * rho_m * np.interp(zb, z, t_solid_eq) + rs["V"] * rho_m / z[-1]
    mz_lin = mz_lin + np.where((zb > INP["zones"][1]["z0"]) & (zb < INP["zones"][2]["z1"]), M_INTERNAL / (INP["zones"][2]["z1"] - INP["zones"][1]["z0"]), 0.0)
    if variant == "картридж":
        mz_lin = mz_lin + 2 * math.pi * np.interp(zb, z, R_REQ) * 0.008 * 4430.0
        Kf = 1.0 / (1.0 / fr_f["K_lat"] + 1.0 / K_SPIGOT)
        Kr = 1.0 / (1.0 / fr_r["K_lat"] + 1.0 / K_SPIGOT)
        Kh = 1.0 / (1.0 / cage["K"] + 1.0 / K_SPIGOT)
    else:
        Kf, Kr, Kh = fr_f["K_lat"], fr_r["K_lat"], cage["K"]
    mz_lin = mz_lin + (fr_f["mass"] + fr_r["mass"] + m_mounts + m_mring) / z[-1]
    z_hot = INP["zones"][4]["z0"] + 0.5 * p["hf_span"]
    if legacy:
        fb = beam_modes(EI, mz_lin, zb, [(minfo["z_side"], 2 * K_MOUNT), (minfo["z_rear"], K_MOUNT)], Kf, Kr, Kh, z_hot)
        sysm = None
    else:
        # прежняя балка (те же числа до бита, быстрее): objs f_min_Hz, f_beam_Hz и cons_freq_old — только для сравнения
        fb = beam_system(EI, mz_lin, zb, [(minfo["z_side"], 2 * K_MOUNT), (minfo["z_rear"], K_MOUNT)], Kf, Kr, Kh, z_hot)["f"]
        csys = dict(p=p, variant=variant, prof=prof, E=E, nu=nu, Er=Er, minfo=minfo, rA=rA, rE=rE, mf=mf, mr=mr,
                    E_ring=E_ring, nu_ring=mat_props("ti64", 300.0)["nu"], rings=rings, z_cage=z_cage, z_hot=z_hot,
                    rmb=rmb, tb=tb, EI=EI, mz_lin=mz_lin, zb=zb, mass=mass, m_cart_case=m_cart_case,
                    zone_shell=zone_shell, T_cage=600.0, E_basis="hot", rho_m=rho_m, t_solid_eq=t_solid_eq)
        if freq_E == "cold":
            csys = cold_basis(csys, shell_mat, route)
        sysm = system_modes(csys, scheme, pad_bc=pad_bc)
    # прежний критерий «все частоты ≥ 1,15·f_op» по прежней балке — только для отчёта сравнения (и legacy=True)
    f_need = F_MARGIN * INP["f_op"]
    f_min = float(min(f_shell, fb[0]))
    cons_freq_old = max(0.0, (f_need - f_min) / f_need)
    # критерий владельца 03.12.2026: полосы ±15 % (FREQ_BANDS) по всем модам системы modes_all
    fq = freq_check(sysm["modes_all"]) if sysm is not None else None
    # ---------------- детали, крепёж, ремонт
    D_front, D_rear = 2 * float(r_o[0]) + 0.04, 2 * float(r_o[-1]) + 0.04      # фланцы концов (+0,04 м на бурт — оценка)
    split_D = None
    if variant == "картридж":
        zsplit = 0.0 if p["extract"] == "вперёд" else z[-1]
        split_D = 2 * float(np.interp(zsplit, z, r_o)) + 0.04
    method = "печать" if route == "печать" else "литьё"
    D_env = 2 * float(np.max(r_o)) + 2 * p["rib_h"]
    L_env = float(z[-1])
    bom = dict(PM.REF_BOM)
    bom.update(case=dict(method=method, D=D_env, pieces=1), case_arch=variant, hot_integral=True,
               comb=dict(kind="кольцевая", method="печать", n_inj=INP["fuel"]["n_inj"]), conn="быстроразъём")
    pieces, printer = 1, None
    if route == "печать":
        lp = [q for q in MK.printers_for(D_env, L_env, False) if q["proc"] == "LPBF"]
        if lp:
            printer = lp[0]["name"]
        else:
            pieces = max(2, math.ceil(max(D_env, L_env) / MK.largest_print_dim()))
        bom["case"]["pieces"] = pieces
    pm = PM.count(bom)
    d_parts, d_fast, d_pipe_j, rules = 0, 0, 0, []

    def per_joint(D):
        return 2 if D <= PM.CLAMP_D_MAX else math.ceil(math.pi * D / PM.BOLT_PITCH)
    # правило семейства: стыки на концах — по диаметру своего фланца (сужение силуэта к концам даёт хомут), прочие — по корпусу
    f_pm = pm["by_unit"]["крепёж фланцев"]["fasteners"]
    n_j = int(round(f_pm / per_joint(D_env)))
    Dl = ([D_front, D_rear] + [D_env] * max(0, n_j - 2)) if n_j >= 2 else [min(D_front, D_rear)] * n_j
    d_fast += sum(per_joint(D) for D in Dl) - f_pm
    rules.append(f"стыков корпуса {n_j}: концы Ø{D_front:.2f} / Ø{D_rear:.2f} м — {per_joint(D_front)} / {per_joint(D_rear)} ед. крепежа, "
                 f"прочие Ø{D_env:.2f} м — {per_joint(D_env)} (правило parts_model: хомут до {PM.CLAMP_D_MAX} м)")
    if variant == "оболочка":
        not_emb_oil = sum(1 for nm in ("масло, передняя опора", "масло, задняя опора") if nm not in emb_list)
        if "топливо" not in emb_list:
            d_parts += 2; d_pipe_j += 4; rules.append("топливо не встроено: кольцо и подвод трубками (+2 детали, +4 соединения)")
        if not_emb_oil:
            d_parts += 2 * not_emb_oil; d_pipe_j += 4 * not_emb_oil
            rules.append(f"масло не встроено у {not_emb_oil} опор: подвод и слив трубками (+2 детали и +4 соединения на опору)")
    else:
        emb_oil = sum(1 for nm in ("масло, передняя опора", "масло, задняя опора") if nm in emb_list)
        if emb_oil:
            d_parts += -2 * emb_oil + emb_oil; d_pipe_j += -4 * emb_oil
            rules.append(f"картридж: масло встроено у {emb_oil} опор — минус 2 трубки, плюс уплотнительное кольцо перехода на опору")
        if "топливо" in emb_list:
            d_parts += -1; d_pipe_j += -2
            rules.append("картридж: топливо встроено — минус подводящая трубка (рукав пакета остаётся)")
        d_parts += 2
        d_fast += 2 if split_D <= PM.CLAMP_D_MAX else math.ceil(math.pi * split_D / PM.BOLT_PITCH)
        rules.append("картридж: наружный корпус и съёмная крышка (+2 детали), стык крышки: хомут или болты по D (правило parts_model)")
    for nm in ("отбор воздуха", "датчики"):
        if nm not in emb_list:
            d_parts += 2; d_pipe_j += 4
    if route == "гибрид":
        Df = 2 * rA + 0.1; Dr = 2 * rE + 0.1
        d_parts += 2
        d_fast += math.ceil(math.pi * Df / PM.BOLT_PITCH) + math.ceil(math.pi * Dr / PM.BOLT_PITCH)
        rules.append("гибрид: печатные рамы подшипников вставками в литой корпус на болтах (+2 детали)")
    if pieces > 1:
        d_parts += pieces - 1
        d_fast += (pieces - 1) * math.ceil(math.pi * D_env / PM.BOLT_PITCH)
        rules.append(f"оболочка не входит в камеру LPBF: {pieces} части на болтовых стыках")
    parts = pm["parts"] + d_parts
    fasteners = pm["fasteners"] + d_fast
    n_eff = pm["n_eff"] + d_parts + PM.K_FASTENER * d_fast + 0.5 * d_pipe_j
    # ремонт (service_model.score — одна точка правды воронки)
    m_eng = mass + INP["m_rotor"] + INP["m_hot"] + M_INTERNAL
    ext_pipes = pipes_ext + 3
    joints_ext = [dict(type="хомут") if 2 * float(r_o[0]) <= PM.CLAMP_D_MAX else dict(type="болты", n_bolts=math.ceil(math.pi * 2 * float(r_o[0]) / PM.BOLT_PITCH)),
                  dict(type="хомут") if 2 * float(r_o[-1]) <= PM.CLAMP_D_MAX else dict(type="болты", n_bolts=math.ceil(math.pi * 2 * float(r_o[-1]) / PM.BOLT_PITCH))]
    if variant == "оболочка":
        mods = [dict(name="двигатель целиком", mass_kg=m_eng, joints=joints_ext, pipes=ext_pipes, cables=3, cables_keyed=False, align=True,
                     frequent=True, repair=SM.REPAIR_FACTORY)]
    else:
        m_cart = INP["m_rotor"] + INP["m_hot"] + M_INTERNAL + m_cart_case + fr_f["mass"] + fr_r["mass"] + cage["mass"]
        jt = dict(type="хомут") if split_D <= PM.CLAMP_D_MAX else dict(type="болты", n_bolts=math.ceil(math.pi * split_D / PM.BOLT_PITCH))
        mods = [dict(name="картридж газогенератора", mass_kg=m_cart, joints=[jt], pipes=max(0, ext_pipes - 3), cables=3, cables_keyed=False,
                     align=True, frequent=True, repair=SM.REPAIR_SWAP),
                dict(name="наружный корпус", mass_kg=mass, joints=joints_ext, pipes=3, cables=0, align=False, frequent=False)]
    svc = SM.score(dict(modules=mods, amb=False, single_connector=False))
    # ---------------- изготовимость
    cons = {}
    q = 1.0
    notes = []
    tmin = float(t.min())
    if route == "печать":
        sh = MK.shell_process(D_env)
        q *= MK.MAT["Ti64"]["print"] * sh["proc_q"]
        if not sh["hip"]:
            cons["hip"] = 1.0
        notes.append(f"ГИП: камера {sh['vessel']} м" if sh["hip"] else "ГИП невозможен")
        if lat_frac > 0.01:
            cons["skin"] = max(0.0, (PRINT_SKIN_MIN - p["skin"]) / PRINT_SKIN_MIN)
            pore = lattice_pore(p["lat_type"], p["cell"], float(np.mean(prof["rho"])), float(np.max(t_c)))
            cons["pore"] = max(0.0, (PORE_MIN - pore) / PORE_MIN)
            if pore < PORE_LONG:
                q *= 0.6; notes.append(f"поры решётки {pore * 1e3:.1f} мм < 5 мм при длинном пути выноса порошка")
        else:
            pore = None
        # нависание: рёбра, наклонённые к плите круче 45° (ось печати — ось двигателя)
        if rs["L"] > 0:
            ov = float(np.sum(rs["Ls"] * (np.abs(rs["s"]) > math.cos(math.radians(45.0))))) / rs["L"]
        else:
            ov = 0.0
        flare = np.gradient(r_o, z)
        sgn = 1.0 if p["build_dir"] == "+z" else -1.0
        ov_sil = float(np.sum(dz * (sgn * flare > 1.0)) / z[-1])
        ov_tot = 0.7 * ov + 0.3 * ov_sil
        q *= (1.0 - 0.5 * ov_tot)
        sv_cone = min(p["f_cone"], p["r_cone"])
        if sv_cone < 45.0:
            q *= 0.9; notes.append("стойки рам наклонены к плите круче 45°: поддержки (конус < 45°)")
    else:
        ov_tot, pore = 0.0, None
        lim = MK.CAST["static"]
        q *= (MK.MAT["steel"]["cast"] if shell_mat == "zg15" else MK.MAT["Ti64"]["cast"])
        if D_env > lim["max"]:
            q *= 0.4; notes.append("крупнее предела литья 1,5 м: из частей")
        elif D_env > lim["ok"]:
            q *= 0.6
        cons["cast_wall"] = max(0.0, (CAST_T_MIN - tmin) / CAST_T_MIN)
        if p["rib_fillet"] < 0.003:
            q *= 0.8
        if route == "гибрид":
            q *= 0.9
    cons["wall_print"] = max(0.0, (0.004 - tmin) / 0.004)
    cons["u_wall"] = max(0.0, u_wall - 1.0)
    cons["u_core"] = max(0.0, u_core - 1.0)
    cons["u_strut_f"] = max(0.0, fr_f["sigma"] / sy_f - 1.0)
    cons["u_strut_r"] = max(0.0, fr_r["sigma"] / sy_r - 1.0)
    cons["u_cage"] = max(0.0, cage["sigma"] / cage["allow"] - 1.0)
    cons["cage_gap"] = 0.0 if cage["gap_ok"] else 0.5
    cons["freq"] = cons_freq_old if fq is None else fq["cons"]
    cons["blockage"] = max(0.0, fr_f["blockage"] - BLOCKAGE_MAX) + max(0.0, fr_r["blockage"] - BLOCKAGE_MAX)
    cons["service_strut"] = 0.0 if (fr_f["service_ok"] and fr_r["service_ok"]) else 0.3
    CV = float(sum(cons.values()))
    # ---------------- дескрипторы и признаки
    sym = FT.angular_symmetry(rs["ang"]) if rs["V"] > 0 else dict(N_eff=0, mirror=0.0, asym=0.0, axisym=True)
    if sym.get("axisym") or sym["N_eff"] >= 12 or sym["N_eff"] == 0:
        sym_cls = 0
    elif sym["N_eff"] >= 6:
        sym_cls = 1
    elif sym["N_eff"] >= 3:
        sym_cls = 2
    elif sym["N_eff"] == 2 or sym["mirror"] <= 0.08:
        sym_cls = 3
    else:
        sym_cls = 4
    rib_cls = G[GENE_INDEX["rib_type"]]["opts"].index(p["rib_type"]) if rs["V"] > 0 else 0
    Psil = np.stack([z, r_o], 1)
    sm = FT.curve_smoothness(Psil)
    E_env = ENV[(variant, p["extract"] if variant == "картридж" else "вперёд")]
    turn_env = S.turning_total(np.stack([z, E_env + 0.5 * t.mean()], 1))
    curv = max(0.0, sm["turning"] - turn_env)              # кривизна силуэта сверх неизбежной (огибающая)
    desc = np.array([lat_frac, rib_cls, sym_cls, curv])
    feats = np.array([lat_frac, rib_cls / 6.0, sym_cls / 4.0, curv, rs["L"] / area, p["rib_h"], rs["ent"], p["f_lean"] / 40.0,
                      p["f_bow"] / 0.2, p["r_lean"] / 45.0, p["hf_shape"] / 3.0, float(r_o.min() / r_o.max()), p["f_tub"] / 0.1,
                      sm["inflections"] / 10.0])
    objs = dict(mass_kg=mass, n_eff=n_eff, parts=parts, fasteners=fasteners, pipe_joints=d_pipe_j, service=svc["score"], q=q,
                f_min_Hz=f_min, f_shell_Hz=float(f_shell), f_beam_Hz=[float(v) for v in fb], u_wall=u_wall, u_core=u_core,
                u_strut_f=fr_f["sigma"] / sy_f, u_strut_r=fr_r["sigma"] / sy_r, u_cage=cage["sigma"] / cage["allow"], CV=CV,
                lat_frac=lat_frac, D_env=D_env, L_env=L_env, printer=printer, pieces=pieces, overhang=ov_tot, pore_m=pore,
                smooth_fair=sm["fairness"], turning=sm["turning"], curv_excess=curv, inflections=sm["inflections"])
    out = dict(objs=objs, desc=desc, feats=feats, cons=cons, CV=CV)
    if sysm is not None:
        unc = freq_unc_info()
        wst = fq["worst"] or dict(f=None, kind=None, band=None, margin=None)
        objs.update(f_min_sys_Hz=float(sysm["f_min"]), f_vert_Hz=[float(v) for v in sysm["fb_vert"]], f_lat_Hz=[float(v) for v in sysm["fb_lat"]],
                    f_ax_Hz=float(sysm["f_ax"]), k_x_sys=float(sysm["k_x"]), k_y_sys=float(sysm["k_y"]), mounts=scheme,
                    freq_n_modes=len(fq["rows"]), freq_n_in_band=fq["n_in_band"], freq_margin_min=wst["margin"], freq_worst_f_Hz=wst["f"],
                    freq_worst_band=wst["band"], freq_worst_kind=wst["kind"], freq_unc=unc["value"], freq_status=unc["status"],
                    cons_freq_old=cons_freq_old, m_mounts_kg=float(m_mounts), m_mring_kg=float(m_mring), freq_E=sysm["E_basis"],
                    pad_bc=sysm["pad_bc"], k_z_sys=float(sysm["k_z"]), k_rot_ax_sys=float(sysm["k_rot_ax"]),
                    k_case_ax_sys=float(sysm["k_case_ax"]), u_case_over_rotor_z=float(sysm["u_case_over_rotor_z"]))
        out.update(modes=sysm, modes_all=[dict(f=m["f"], kind=m["kind"]) for m in sysm["modes_all"]],
                   freq=dict(criterion="полосы ±15 % вокруг 1× и 2× частоты каждого ротора, 50 и 100 Гц (решение владельца 03.12.2026)",
                             bands=freq_bands(), unc=unc, f_cover_Hz=float(sysm["f_top"]), n_in_band=fq["n_in_band"], worst=fq["worst"],
                             rows=fq["rows"], cons=fq["cons"], cons_old=cons_freq_old,
                             old_criterion=f"все частоты ≥ {F_MARGIN}·f_op = {f_need:.1f} Гц по прежней балке (только для сравнения)"),
                   freq_status=unc["status"])
    if with_geom:
        out.update(rings=rings, prof=prof, segs=segs, mounts=mounts, minfo=minfo, rib=rs, frames=dict(front=fr_f, rear=fr_r), cage=cage,
                   fuel=dict(segs=fsegs, info=finfo), zone_rows=zone_rows, f_shell_mode=f_shell_mode, pm=pm, rules=rules, svc=svc,
                   notes=notes, emb=emb_list, sym=sym, mat=shell_mat, bom_case=bom["case"], conn=bom["conn"], R_ref=R_ref)
    return out


# --------------------------------------------------------------------------- опорная (типовая OEM) форма и фитнес
def reference_params(variant="оболочка", kind="литой с фланцами"):
    """типовые формы изготовителей (для нормировки и новизны): литой стальной корпус с кольцевыми фланцами и прямыми
    радиальными стойками, трубки снаружи; вариант с осевыми рёбрами; гладкая оболочка без рёбер (оценка)"""
    p = decode(np.full(DIM, 0.5))
    # типовой литой корпус по гладкой огибающей, стенка 22 мм (оценка)
    p.update({f"off{k}": 0.0 for k in range(8)})
    p.update({f"t{k}": 0.022 for k in range(4)})
    p.update({f"core{k}": 0.0 for k in range(4)})
    p.update(route="литьё", cast_mat="zg15", rib_type="кольца", rib_n=0.0, rib_n2=0.3, rib_h=0.04, rib_w=0.03, rib_fillet=0.006,
             sym_n=1, asym1=0.0, asym2=0.0, asym_phase=0.0, f_n=8, f_lean=0.0, f_bow=0.0, f_cone=0.0, f_chord=0.10, f_tc=0.18,
             f_tub=0.0, r_n=10, r_lean=0.0, r_bow=0.0, r_cone=0.0, r_chord=0.12, r_tc=0.18, hf_n=48, hf_t=0.0015, hf_b=0.06,
             hf_shape=1.0, hf_span=0.10, emb=0, murray_k=2.41, build_dir="+z", extract="вперёд", mount_drop=0.0,
             ring_h=0.05, ring_w=0.04, **GENE_DEFAULTS)
    if kind == "литой с осевыми рёбрами":
        p.update(rib_type="ортогрид", rib_n=0.7, sym_n=4, rib_h=0.03)
    elif kind == "гладкая оболочка":
        p.update(rib_type="нет", rib_h=0.0)
    return p


REF_KINDS = ("литой с фланцами", "литой с осевыми рёбрами", "гладкая оболочка")
_REF_CACHE = {}


def reference(variant):
    if variant not in _REF_CACHE:
        rs = [evaluate_params(reference_params(variant, k), variant) for k in REF_KINDS]
        _REF_CACHE[variant] = dict(mass=rs[0]["objs"]["mass_kg"], n_eff=rs[0]["objs"]["n_eff"], feats=np.stack([r["feats"] for r in rs]),
                                   rows=[dict(kind=k, **{kk: r["objs"][kk] for kk in ("mass_kg", "n_eff", "parts", "fasteners", "service", "q",
                                                                                      "f_min_Hz", "u_wall", "CV")}) for k, r in zip(REF_KINDS, rs)])
    return _REF_CACHE[variant]


W_FIT = dict(n_eff=0.35, mass=0.25, service=0.20, q=0.20)   # веса — допущение (порядок приоритетов владельца); фронт — NSGA-II


def fitness(objs, variant):
    ref = reference(variant)
    f = -(W_FIT["n_eff"] * objs["n_eff"] / ref["n_eff"] + W_FIT["mass"] * objs["mass_kg"] / ref["mass"]
          + W_FIT["service"] * (1.0 - objs["service"] / 10.0) + W_FIT["q"] * (1.0 - objs["q"]))
    if objs["CV"] > 0:
        f = -10.0 - objs["CV"]
    return float(f)


def evaluate(x, variant, legacy=False, mounts=MOUNTS_DEFAULT, freq_E="hot", pad_bc=PAD_BC_DEFAULT):
    """оценка генома для эволюции: fitness, дескрипторы, objs, meta (признаки и ограничения по отдельности) и freq_status.
    freq_E — основа E мод системы (hot — рабочие температуры; cold — 20 °C, как частоты ccx без PERTURBATION); pad_bc —
    условие на цапфах (clamp | pin)"""
    p = decode(x)
    try:
        r = evaluate_params(p, variant, legacy=legacy, mounts=mounts, freq_E=freq_E, pad_bc=pad_bc)
    except (FloatingPointError, ValueError, np.linalg.LinAlgError, ZeroDivisionError) as ex:
        return dict(fitness=float("nan"), desc=None, objs=dict(error=repr(ex)[:200]))
    return dict(fitness=fitness(r["objs"], variant), desc=r["desc"], objs=r["objs"],
                meta=dict(feats=r["feats"].tolist(), cons={k: float(v) for k, v in r["cons"].items()}),
                freq_status=r["objs"].get("freq_status", "прежний критерий f ≥ 1,15·f_op (legacy)"))


DESC_NAMES = ["доля решётки", "топология рёбер", "симметрия", "кривизна силуэта"]
DESC_EDGES = [[0.0, 0.02, 0.15, 0.35, 0.6, 1.0001],
              [-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5],
              [-0.5, 0.5, 1.5, 2.5, 3.5, 4.5],
              [0.0, 0.25, 0.6, 1.1, 1.8, 50.0]]
DESC_LABELS = [["нет", "мало", "треть", "половина", "много"],
               list(G[GENE_INDEX["rib_type"]]["opts"]),
               ["осесимм.", "N 6–11", "N 3–5", "N 2 / зеркало", "асимм."],
               ["прямой", "мягкий", "волна", "сильная", "органика"]]
