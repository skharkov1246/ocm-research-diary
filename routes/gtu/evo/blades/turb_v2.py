#!/usr/bin/env python3
"""Турбина v2 семейства «лопатки и колёса»: класс охлаждения (U / K / K2), число ступеней 2–4, ресурс не ниже
25 000 ч каждой рабочей лопатки и каждого диска, маршрут изготовления и число деталей; колесо ступени 2 компрессора
с поправкой быстрой оценки ×1,17. Всё — оценка уровня облика.

Решения владельца (routes/gtu/README.md, «Решения 03.12.2026»): ресурс горячей части не ниже 25 000 ч — ограничение
(каждая ступень по ползучести, число охлаждаемых ступеней — явно); простой профиль — простые материалы, литьё по
выплавляемым моделям, серийные сплавы КНР (навык casting-spec), полный профиль допускает печать.

Модель (источник каждой величины — в словаре SRC и в README, раздел «Турбина v2»):
  * точка KV-3 — frame3_point_results.json (T41 = 1000 °C перед рабочим колесом 1 после подмешивания воздуха СА — как
    gtu_cycle.cycle; расход, степень расширения, работа, частота; T3 — температура воздуха охлаждения);
  * средняя линия — копия логики meanline_l1.ax_turbine (Kacker — Okapuu, привязка AX_SHIFT, потеря с выходной скоростью),
    но поступенчато с подмешиванием воздуха: воздух СА — на выходе СА (до ротора), воздух ротора — на выходе ротора
    (работы в этом роторе не совершает), смешение — по полной энтальпии (как gtu_cycle.cycle); потеря полного давления на
    смешение Δp0/p0 = γM²·x (гипотеза: выпуск без продольного импульса, по памяти — Shapiro 1953); утолщённая выходная
    кромка охлаждаемого ряда (T_TE_COOL) — через meanline_l1.ko_Y;
  * расход охлаждения ряда — Holland & Thake: x = K·ε/(1 − ε), ε = (T_газа − T_металла)/(T_газа − T3), K калибруется по
    классу K трека (5,5 % + 5,5 % при T41 1200 °C, gtu_family.COOL) — как organic/exergy/exergy.py:cooling_model; литьё
    η_c 0,5, печать 0,75 (оценка); нужная температура металла рабочей лопатки — из ресурса 25 000 ч по Ларсону — Миллеру
    при её напряжении; сопловой аппарат — предел металла по той же кривой ресурса (NGV_LIMIT "min2", решение владельца
    04.12 (2), как evo/flow: t_allow(σ 90 МПа, 25 000·2 ч) ≈ 896 °C — и для неохлаждаемого СА, и для подбора воздуха охлаждаемого;
    до 04.12 вечера — металл до 1000 °C, класс U трека, make_model.NGV_T41, переключатель "t1000"); привязка K — прежняя
    (класс K трека при металле 1000 °C, TM_ANCHOR_C);
  * КПД, сравнимый с неохлаждаемой турбиной: η_eq — политропный КПД неохлаждаемой турбины полного расхода, которой для той
    же мощности нужна та же степень расширения; η_cyc — КПД неохлаждаемой турбины, дающий тот же КПД цикла (учтён меньший
    расход топлива: воздух ротора минует камеру). Для класса U оба совпадают с КПД ax_turbine (тест);
  * лопатки — blade_geom.turbine_rotor_blade (центробежные + изгиб газом + смещения центров), ресурс — Ларсон — Миллер
    IN-713C (materials.json); K438 (≈ IN738LC) — та же кривая без сдвига (оценка, данных нет);
  * диски — disk1d.solve с поправкой k(h/r) по CalculiX (turb_v2_disk_calibration.json; нет файла — единая поправка пика
    disk1d_calibration.json → k_peak, консервативно), поле T — форма frame3_fea (T_rel: ступица на 200 K холоднее обода),
    обод — min(T_rel ступени, 750 °C): продувка полостей дисков из бюджета утечек x_leak 1,5 % цикла frame3 (решение
    этой сессии, вариант без продувки — DISK_FIELD = "hot");
  * маршрут: простой профиль — только литьё; цельнолитой блиск — если D_периферии ≤ 0,50 м (gtu_explore.LIM D_axcast) и
    ступень не охлаждается; иначе — диск + лопатки в ёлочном замке (1 + z деталей; обод нагружен лопатками, полками,
    шейками и «мёртвой» зоной замка — по frame3_fea); охлаждаемая лопатка — литьё K438 с керамическим стержнем;
  * геометрия существует, только если втулка r_h ≥ 0,2·r_m (иначе — недопустимо с нарушением по недостаче);
  * последняя ступень — свои средний диаметр, ca/U и доля работы (гены dm_L, phi_L, ws_L; промежуточные — линейно);
  * степень расширения — точки цикла (ER_MODE = "point", с 04.12): множитель s к мощности P_req подбирается так, чтобы давление
    за последней ступенью было p0in/ER точки; недостача мощности уходит в η_eq/η_cyc. Режим "power" (мощность точки, ER —
    сколько понадобится) — как meanline_l1.ax_turbine и семейство v1 (тест совпадения с v1);
  * воздух охлаждения ротора: насосная работа m_c·U_m² (воздух уходит с лопатки с окружной скоростью среднего радиуса) — потеря
    мощности вала, полная энтальпия выпущенного воздуха h(T3) + U_m²; охладитель в лопатке — относительная температура торможения
    у корня T3 + U_h²/(2cp) (ротальпия, без закрутки на входе в диск — подкрутки нет);
  * ресурс лопатки — время до разрушения по типовой кривой IN713C без экстраполяции в выгодную сторону: при σ ниже данных
    P = min(P(σ), Pmax) (нижняя граница; пометка life_extrap); вариант минимальной кривой (AMS 5391, одна точка: срок ÷ 2,0) —
    чувствительность в meta, не ограничение;
  * ресурс диска — быстрая оценка с запасом DISK_LIFE_MARGIN = наибольшему отношению быстрая/CalculiX по ресурсу в проверке
    «оставь один» текущей калибровки (до полной калибровки AWS: быстрая оценка консервативна по σ, но не по ресурсу).

Решения владельца 04.12.2026 (окна; переключатели — где меняется смысл, прежний вариант — значением переключателя):
  * (1) DISK_MODE = "select": допустимость элиты решает CalculiX диска каждой элиты (turb_v2_ccx.verdict_elite), быстрая оценка —
    только отбор: таблица k(h/r) — квантиль 0,99 по 1200 профилям AWS (turb_v2_disk_select.json), запас 1; "fast" — прежнее
    (огибающая q = 1 и запас «оставь один» из turb_v2_disk_calibration.json);
  * (2) LIFE_CURVE = "min2": ресурс 25 000 ч — по минимальной кривой, оценённой как типовая со сроком ×2 (AMS 5391, одна точка;
    как evo/flow LIFE_FACTOR) — для рабочих лопаток, дисков и подбора воздуха охлаждения; "typical" — прежнее. Сопловые аппараты —
    NGV_LIMIT = "min2" (с 04.12 вечера, ревью: до этого СА держался на металле 1000 °C — 238 ч по минимальной кривой при 90 МПа):
    предел металла СА t_allow_C(σ_СА 90 МПа, 25 000·2 ч) — ограничение газа перед неохлаждаемым СА и подбор воздуха охлаждаемого
    (на 1,25·25 000·2 ч, как рабочие лопатки); "t1000" — прежнее (1000 °C);
  * (3) продувка обода обязательна: DISK_FIELD = "hot" — только чувствительность;
  * (4) поле диска с продувкой (disc_thermal d1), весь воздух ротора по грани F1, по F3 — продувка 0,25 % G (d10); в вердикте
    CalculiX — рассчитанное поле disc_thermal; в быстрой оценке (отбор) обод — DISK_RIM: "dt4" (с 04.12 вечера) — правило по
    креплению и охлаждению ротора (блиск / вставные × охлаждаемый / нет) по тепловому расчёту дисков самой турбины v2 с теми же
    граничными условиями, что вердикт (turb_v2_rim_rule.json; turb_v2_ccx.py rim-rule), вне опоры по T лопатки в горячую сторону —
    недопустимо по отбору; "dt" — T лопатки − DT_RIM (огибающая d9 97 дисков disc_thermal_l2v31_results.json по признаку
    «охлаждаемый ротор», а не по креплению: у охлаждаемых там только блиски, у неохлаждаемых значение задаёт один блиск — ревью
    04.12); "cap750" — до 04.12 (обод min(T_rel, 750 °C), frame3_fea cooled_750).
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(os.path.dirname(HERE))
FUN = os.path.join(GTU, "funnel")
for _p in (HERE, FUN):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import meanline_l1 as ML          # noqa: E402
import funnel_l1 as FL             # noqa: E402
import funnel_space as FS          # noqa: E402
import blade_geom as BG            # noqa: E402
import blade_eval as BE            # noqa: E402
import core_local as C             # noqa: E402
import disk1d as D1                # noqa: E402

FRAME3 = os.path.join(GTU, "frame3", "frame3_point_results.json")
CAL_JSON = os.path.join(HERE, "turb_v2_disk_calibration.json")
SELECT_JSON = os.path.join(HERE, "turb_v2_disk_select.json")      # таблица отбора q 0,99 (решение владельца 04.12 (1))
# все файлы, от которых зависит оценка (замыкание местных импортов и данные): хэш — в code_hash прогона и калибровки
# (до 04.12 хэш кода не покрывал funnel/*, materials.json и точку frame3 — ревью 04.12)
DEP_FILES = ([os.path.join(HERE, f) for f in ("core_local.py", "blade_geom.py", "blade_eval.py", "disk1d.py", "turb_v2.py")]
             + [os.path.join(FUN, f) for f in ("meanline_l1.py", "funnel_l1.py", "funnel_space.py", "funnel_l0.py", "make_model.py",
                                               "parts_model.py", "plugplay_model.py", "service_model.py", "strength_l1.py",
                                               "offdesign_l1.py")]
             + [os.path.join(GTU, "platform", "fea", f) for f in ("disk.py", "materials.json")]
             + [FRAME3, os.path.join(GTU, "frame3", "frame3_fea_results.json"), os.path.join(GTU, "gtu_explore.py")])


def model_hash():
    return C.files_hash(DEP_FILES)

# =========================================================================== принятые величины (источник — SRC)
LIFE_H = 25000.0                 # решение владельца 03.12.2026
LIFE_SIZING = 1.25 * LIFE_H      # расход охлаждения подбирается на ресурс с запасом 25 % (≈ 4–5 K металла; сходимость итераций по воздуху)
BURST_MIN = BE.BURST_MIN         # 1,30 — как семейство v1
COOL_NAMES = ("U", "K", "K2")
N_COOLED = {"U": 0, "K": 1, "K2": 2}           # число охлаждаемых ступеней (СА + рабочая лопатка)
K_ANCHOR = dict(T41_C=1200.0, xn=0.055, xr=0.055)   # gtu_family.COOL["K"]: 5,5 % + 5,5 % при T41 до 1200 °C
TM_NGV_C = 1000.0                # make_model.NGV_T41["U"]: неохлаждаемый СА — газ до 1000 °C (NGV_LIMIT "t1000", до 04.12 вечера)
TM_ANCHOR_C = 1000.0             # металл, при котором класс K трека даёт 5,5 % + 5,5 % при 1200 °C (привязка K Holland & Thake —
                                 # прежний базис, явно: K — свойство охлаждения, а не предела металла; при NGV_LIMIT "min2" не меняется)
SIG_NGV_MPA = 90.0               # напряжение стенки СА для предела металла: ≈ наименьшее в данных кривой IN-713C (materials.json:
                                 # 982,2 °C, 1000 ч, 89,6 МПа), как evo/flow SIGMA_STATIC_MPA; ниже данных P = Pmax (t_allow_C) —
                                 # предел от σ ≤ 89,6 МПа не зависит (изгиб газом — единицы МПа, термические не моделируются)
NGV_LIMIT = os.environ.get("TURB_V2_NGV_LIMIT", "min2")     # "min2" — предел металла СА по минимальной кривой ×2 | "t1000"
ETA_C = {"cast": 0.5, "print": 0.75}           # exergy.cooling_model (оценка)
X_ROW_MAX = 0.055                # наибольший расход ряда в треке (класс K) — больше считаем вне класса
X_ROW_MIN = 0.010                # наименьший расход охлаждаемого ряда (СА и лопатка): канал стержня продувается всегда — без
                                 # воздуха ряд не охлаждаемый, а полый (оценка: порядок расходов литых конвективных рядов малых
                                 # ГТУ, по памяти; мини-прогон без нижней границы дал «K2» с нулевым воздухом — полая лопатка)
X_ITER_CAP = 0.10               # расход ряда, передаваемый в следующий проход итераций, не больше 10 % (вдвое выше класса):
                                 # при потребности ≥ 0,95 по эффективности (x = 1) сумма воздуха превышала расход, следующий проход шёл
                                 # с отрицательным расходом (NaN); нарушение считается от неограниченной потребности
T_TE_COOL = 1.5e-3               # выходная кромка охлаждаемого литого ряда, м (оценка = blade_geom.T_MIN["cast"])
RHO = {"K418": 7916.0, "K438": 8200.0}          # materials.json in713c; make_model.MAT["K438"]
D_AXCAST = 0.50                  # gtu_explore.LIM["D_axcast"]: цельнолитое осевое колесо до 0,50 м (оценка)
T_RIM_PURGE_C = 750.0            # frame3_fea: вариант cooled_750 (обод диска 750 °C при обдуве)
DISK_FIELD = os.environ.get("TURB_V2_DISK_FIELD", "purge")      # "purge" | "hot"
ER_MODE = os.environ.get("TURB_V2_ER_MODE", "point")         # "point" — ER точки цикла | "power" — мощность точки (как v1)
# решения владельца 04.12.2026 (окна)
LIFE_CURVE = os.environ.get("TURB_V2_LIFE_CURVE", "min2")    # (2) "min2" — минимальная кривая ×2 | "typical" — типовая (до 04.12)
LIFE_FACTOR_MIN = 2.0            # минимальная кривая = типовая со сроком ×2: AMS 5391 (литой 713C) — не менее 30 ч при 982,2 °C и
                                 # 151,7 МПа, типовая там 60,2 ч (одна точка, оценка); то же число — evo/flow LIFE_FACTOR
DISK_MODE = os.environ.get("TURB_V2_DISK_MODE", "select")   # (1) "select" — быстрая оценка только отбор (q 0,99, запас 1), вердикт —
                                 # CalculiX элиты | "fast" — вердикт быстрой оценкой (огибающая q 1, запас «оставь один»)
SELECT_Q = 0.99                  # квантиль таблицы отбора (решение (1))
DISK_RIM = os.environ.get("TURB_V2_DISK_RIM", "dt4")         # (4) "dt4" — правило по креплению (RIM_RULE) | "dt" — T лопатки − DT_RIM
                                 # | "cap750" — min(T_rel, 750 °C)
DT_RIM = {"cooled": 105.0, "uncooled": 117.0}   # T лопатки − T обода, K: огибающая d9 (центральная, «обод горячее», h × 0,5) теплового
                                 # расчёта дисков disc_thermal v1.1 (platform/fea/disc_thermal_l2v31_results.json, 97 дисков, оценка):
                                 # ротор с охлаждением лопаток (d10: воздух ротора по F1, по F3 0,25 % G) — обод до T лопатки − 105,36 K
                                 # (46 дисков, T лопатки 733–832 °C), без охлаждения ротора (продувка 0,5 % G поровну) — до T лопатки −
                                 # 117,91 K (51 диск, 622–824 °C); округлено в сторону горячего обода. Тест сверяет с файлом
DT_RIM_TB = {"cooled": (732.5, 832.2), "uncooled": (622.3, 823.5)}   # опора правила по T лопатки (вне — пометка disk_rim_extrap)
# DISK_RIM "dt4" (ревью 04.12 вечера): правило «dt» разбито по признаку «охлаждаемый ротор», а поле вердикта зависит от крепления:
# «cooled» 105,36 K — по 46 блискам (φ 1), а в турбине v2 охлаждаемые литые ступени — со вставными лопатками; «uncooled» 117,91 K
# задавал один неохлаждаемый блиск при T лопатки 823,5 °C. На дисках самой турбины v2 (143 диска, граничные условия вердикта) правило
# «dt» занижает обод у 77 (до 115 K: блиски и холодные задние ступени) и завышает у остальных (до 164 K: вставные охлаждаемые).
# Правило «dt4» — по категории крепление × охлаждение ротора (turb_v2_ccx.rim_cat): тепловой расчёт дисков турбины v2 с граничными
# условиями вердикта (turb_v2_ccx.py rim-rule → turb_v2_rim_rule.json; 35–36 дисков на категорию, три поля d9, наибольшее):
# T обода = T возд + c0 + c1·(T лопатки − T возд), не выше T лопатки и T_rel — верхняя опорная прямая (на данных недооценок 0,
# переоценка: медиана 7–14 K, наибольшая 14–39 K; «половина на половину» — горячее правила 3–4 диска из 35–36, до 8 K). T возд — T3
# точки (правило построено при 410,37 °C; другая точка — пересобрать). Вне опоры по T лопатки в горячую сторону — недопустимо по
# отбору (правило не проверено). Доля θ = const (наибольшая) переоценивала горячие ступени до 241 K: θ растёт к холодным малым дискам.
# Тест сверяет числа с файлом
RIM_RULE = {                     # turb_v2_rim_rule.json → rule: c0, K (вверх до 0,01), c1 (вверх до 1e-5), T возд, опора T лопатки
    "inserted_cooled": dict(c0=99.74, c1=0.23171, tc=410.37, tb=(617.2, 890.0)),
    "inserted_uncooled": dict(c0=92.24, c1=0.31982, tc=410.37, tb=(496.6, 921.0)),
    "blisk_cooled": dict(c0=42.27, c1=0.64111, tc=410.37, tb=(572.3, 881.9)),
    "blisk_uncooled": dict(c0=30.48, c1=0.72819, tc=410.37, tb=(493.7, 928.0)),
}
PUMP = True                      # насосная работа и относительная температура охладителя ротора (ревью 04.12)
S_TOL = 1e-7                     # допуск ln(p_end/p_точки) при подборе множителя мощности s
K_PN = 0.15                      # масса полки + шейки лопатки в замке = K_PN·ρ·c²·шаг у корня (подгонка по frame3_fea turb1..3)
FILL_DZ = 0.90                   # заполнение «мёртвой» зоны ёлочного замка (frame3_fea turb1: 6,34 кг против кольца 7,04 кг)
K_COMP2 = 1.17                   # колесо ступени 2: ccx / быстрая оценка, наибольшее по элитам мини-прогона 15.11 (1,166)
W_J, W_M = BE.W_J, BE.W_M
PROFILES = ("simple", "full")

SRC = dict(
    point="routes/gtu/frame3/frame3_point_results.json: cycle.frame3 (ER, W_exh, Wf, T3_C, wc_kJkg), turbine (work_needed_kJkg, "
          "options.3.n, options.3.stages[0].T01_C / T_rel_rotor_C)",
    T41="gtu_cycle.cycle: T41 — газ перед рабочим колесом 1 после подмешивания воздуха СА; frame3 — 1000 °C",
    cooling=("Holland & Thake (1980), Horlock et al. (2001) — структура x = K·ε/(1 − ε); калибровка K по gtu_family.COOL['K'] "
             "(5,5 % + 5,5 % при 1200 °C) при T3 точки — organic/exergy/exergy.py:cooling_model; η_c литьё 0,5 / печать 0,75 — оценка"),
    ngv_metal="make_model.NGV_T41['U'] = 1000 °C (класс U gtu_family: неохлаждаемый СА до 1000 °C)",
    mixing=("энтальпийное смешение — как gtu_cycle.cycle; потеря полного давления γM²·x — гипотеза (Shapiro 1953, коэффициенты "
            "влияния для подвода массы без продольного импульса, по памяти)"),
    te="T_TE_COOL 1,5 мм — оценка (наименьшая стенка литья blade_geom.T_MIN['cast']); неохлаждаемая — meanline_l1.T_TE 0,8 мм",
    lmp="platform/fea/materials.json → in713c.lmp (MatWeb, Nickel Institute публ. 337); K418 ≈ IN713C (make_model); K438 — та же "
        "кривая без сдвига (оценка: данных в треке нет; IN738LC по длительной прочности не хуже IN713C — не проверено)",
    disk="disk1d.solve + поправка k(h/r) по CalculiX (turb_v2_disk_calibration.json); поле T — frame3_fea (T_rel, ступица −200 K); "
         "обод ≤ 750 °C — frame3_fea cooled_750 при продувке из бюджета утечек x_leak 1,5 % (gtu_family._run)",
    route="gtu_explore.LIM['D_axcast'] = 0,50 м; навык casting-spec: K418 — колёса, K438 — лопатки (~900 °C, горячая коррозия); "
          "охлаждаемый литой блиск не входит в «надёжно испытанные варианты» (решение этой сессии) — лопатки в ёлочном замке",
    x_min=("X_ROW_MIN 1 % на охлаждаемый ряд (СА и лопатка) — оценка, по памяти: канал стержня продувается всегда; без нижней "
           "границы поиск находил «охлаждаемые» ряды с нулевым воздухом (полая литая лопатка без охлаждения); сверка: "
           "organic/thermal/vascular_results.json → cases.ngv, прямые каналы, T41 1000 °C — 0,80 % (печатный СА, PF 0,20, ≤ 950 °C)"),
    last_stage=("гены dm_L, phi_L, ws_L — форма меридиана, рост осевой скорости и распределение работы (обычные приёмы проектирования "
                "проточной части); промежуточные ступени — линейно; межступенчатый переход по осевой скорости своей ступени — оценка; "
                "мини-прогон 03.12 без них: 0 допустимых, у ближайших элит всех классов — только Mw3t и σ120 последней ступени"),
    iter_cap="X_ITER_CAP 10 % — устойчивость итераций по воздуху (решение 04.12), нарушение — от неограниченной потребности",
    comp2="blades_mini_results.json → comps.comp2.ccx_summary.ratio_max = 1,166 → ×1,17 до перекалибровки таблицы ступени 2",
    er_mode=("ER точки цикла (frame3 ER = 12,706): множитель мощности s подбирается до p_end = p0in/ER; до 04.12 — мощность точки, "
             "и у охлаждаемых и менее экономичных турбин последняя ступень считалась при давлении на 3,5–10 % ниже выхлопа цикла "
             "(ревью 04.12)"),
    pump=("насосная работа воздуха ротора m_c·U_m² и относительная температура охладителя T3 + U_h²/(2cp) — уравнение Эйлера и "
          "сохранение ротальпии; подкрутки воздуха нет (оценка: простой профиль)"),
    life=("ресурс лопатки — время до разрушения по ТИПОВОЙ кривой IN713C (MatWeb, Nickel Institute публ. 337), деформация "
          "ползучести 1 % не считается, запаса на разброс нет; при σ ниже данных (P(σ) > Pmax) — P = Pmax, нижняя граница; "
          "минимальная кривая — одна точка AMS 5391 (982 °C, 151,7 МПа, 30 ч; типовая даёт 60,2 ч → срок ÷ 2,0; срок в выдержке "
          "частично искажён) — чувствительность"),
    disk_margin=("запас ресурса диска = max отношения быстрая/CalculiX по ресурсу в «оставь один» калибровки "
                 "(turb_v2_disk_calibration.json → loo; ресурс диска ≥ запас × 25 000 ч); таблица k(h/r) — огибающая по "
                 "профилям калибровки, эталон CalculiX — сетка 320×48 (на 640×96 ресурс меняется не больше чем на 6 %); "
                 "локальная калибровка (число профилей — n_profiles файла) — оценка, полная — AWS"),
)

# =========================================================================== гены
G = BG.Gene
GENES_T2 = [
    G("cool", 0, 2, "choice", note="класс охлаждения: 0 — U, 1 — K (СА и лопатка ступени 1), 2 — K2 (две ступени)"),
    G("nst", 2, 4, "choice", note="число ступеней"),
    G("phi", 0.40, 0.80, note="ca/U"), G("U", 300.0, 420.0, note="окружная скорость на среднем диаметре, м/с"),
    G("zn", 24, 72, "int"), G("zt", 30, 100, "int"),
    G("taper", 0.25, 0.90, note="сужение лопаток ступеней 1…n−1 (площадь у периферии / у корня)"),
    G("taper_L", 0.25, 0.90, note="сужение лопатки последней ступени"),
    G("hwall", 1.0, 3.0, "switch", 0.3, "полость неохлаждаемой лопатки, мм (только печать — полный профиль)"),
    G("cwall", 1.5, 3.0, note="стенка охлаждаемой литой лопатки над каналами стержня, мм"),
    G("tmax_c", 0.12, 0.26), G("vortex", -1.0, 0.3, note="закон закрутки cθ ∝ r^n"),
    G("bow", 0.0, 0.25), G("lean", -15.0, 15.0), G("sweep", -15.0, 15.0),
    G("tub_A", 0.008, 0.05, "switch", 0.3, "бугорки ротора: амплитуда / хорда"), G("tub_n", 3, 8, "int"),
    G("w1", 0.6, 1.3), G("w2", 0.6, 1.3), G("w3", 0.6, 1.3), G("w4", 0.6, 1.3),
    G("fish", 0.10, 0.50, "switch", 0.3, "«рыбья кость» полотна диска"),
    G("route", 0, 1, "choice", note="0 — печать (только полный профиль), 1 — литьё"),
    # рычаги последней ступени (мини-прогон 03.12 без них: 0 допустимых во всех 9 слоях, у ближайших элит каждого класса
    # нарушены только Mw3 на периферии и σ при 120 % последней ступени — их задают выход турбины и частота, а не число
    # ступеней и не охлаждение). Промежуточные ступени — линейно по номеру; значения 1 / φ / 1 — прежняя модель (тест)
    G("dm_L", 0.75, 1.10, note="средний диаметр последней ступени / первой (форма меридиана проточной части)"),
    G("phi_L", 0.40, 1.10, note="ca/U последней ступени (рост осевой скорости к выходу)"),
    G("ws_L", 0.55, 1.10, note="работа последней ступени / средняя (остальные делят остаток поровну)"),
    # запас подбора воздуха охлаждаемых рабочих лопаток (с 04.12, после решений владельца): срок подбора × 10^lm_cool — металл
    # лопатки холоднее (≈ 44 K на порядок срока при 860 °C), а с ним по правилу DT_RIM и обод диска (вердикт — disc_thermal: конец
    # ребра обода при T лопатки); 0 — прежняя модель
    G("lm_cool", 0.0, 2.0, note="lg запаса срока подбора воздуха охлаждаемых рабочих лопаток (0 — прежний подбор)"),
]
GENE_NAMES = [g.name for g in GENES_T2]
N_GENES_V20 = 23                 # длина генома до рычагов последней ступени (мини-прогон 03.12, 23:54)
N_GENES_V21 = 26                 # длина генома до гена lm_cool (затравка и элиты 04.12)


def upgrade_genome(g):
    """геном до рычагов последней ступени (23 гена) → с рычагами (26): dm_L = 1, φ_L = φ, ws_L = 1 (та же турбина); 26 → текущий
    (27): lm_cool = 0 (прежний подбор воздуха)"""
    g = np.asarray(g, float)
    if len(g) == len(GENES_T2):
        return g
    if len(g) not in (N_GENES_V20, N_GENES_V21):
        raise ValueError(f"turb_v2: геном длины {len(g)}")
    if len(g) == N_GENES_V20:
        phi = GENES_T2[GENE_NAMES.index("phi")].value(g[GENE_NAMES.index("phi")])
        tail = [GENES_T2[GENE_NAMES.index(nm)].encode(v) for nm, v in (("dm_L", 1.0), ("phi_L", phi), ("ws_L", 1.0))]
        g = np.concatenate([g, np.clip(tail, 0.0, 1.0)])
    return np.concatenate([g, [GENES_T2[GENE_NAMES.index("lm_cool")].encode(0.0)]])


def stage_laws(p, nst):
    """окружная скорость, ca/U и доля средней работы по ступеням (первая — гены U, φ; последняя — dm_L, φ_L, ws_L)"""
    fr = [(k - 1) / (nst - 1) if nst > 1 else 0.0 for k in range(1, nst + 1)]
    U_st = [p["U"] * (1.0 + (p["dm_L"] - 1.0) * f) for f in fr]
    phi_st = [p["phi"] + (p["phi_L"] - p["phi"]) * f for f in fr]
    ws = [p["ws_L"] if k == nst else ((nst - p["ws_L"]) / (nst - 1) if nst > 1 else 1.0) for k in range(1, nst + 1)]
    if nst == 1:
        ws = [1.0]
    return U_st, phi_st, ws


def decode(x):
    if len(x) != len(GENES_T2):
        raise ValueError(f"turb_v2: геном длины {len(x)}, нужно {len(GENES_T2)}")
    return {g.name: g.value(xi) for g, xi in zip(GENES_T2, x)}


def encode(p):
    return np.array([min(1.0, max(0.0, g.encode(p[g.name]))) for g in GENES_T2])


# =========================================================================== точка и калибровки
_PT = {}


def point():
    if not _PT:
        d = json.load(open(FRAME3, encoding="utf-8"))
        cyc = d["cycle"]["frame3"]
        t3 = d["turbine"]["options"][str(d["turbine"]["selected_z"])]
        base = BE.point()["turb"]
        W, Wf = cyc["W_exh"], cyc["Wf"]
        _PT.update(T41=base["T0in"], p0in=base["p0in"], W_exh=W, Wf=Wf, W_air=W - Wf, far=Wf / (W - Wf), w=base["w"], n=base["n"],
                   T3=cyc["T3_C"] + 273.15, wc=cyc["wc_kJkg"] * 1e3, ER=cyc["ER"],
                   T01_1_C=t3["stages"][0]["T01_C"], T_rel1_C=t3["stages"][0]["T_rel_rotor_C"])
        _PT["P_req"] = W * base["w"]
        _PT["P_c"] = _PT["W_air"] * _PT["wc"]
    return _PT


def _phi(Tg, Tm, Tc):
    e = (Tg - Tm) / (Tg - Tc)
    return 0.0 if e <= 0 else e / (1 - e)


def cooling_K():
    """K_ngv, K_rot (литьё) — как exergy.cooling_model: класс K трека (xn = xr = 5,5 % при 1200 °C), металл СА при привязке —
    TM_ANCHOR_C (1000 °C), ротора — 1000 °C − ΔT_rel (frame3, ступень 1), охладитель — T3 точки. Привязка не зависит от предела
    металла СА (NGV_LIMIT): K — свойство схемы охлаждения, класс K трека задан при металле 1000 °C"""
    P = point()
    T3c = P["T3"] - 273.15
    dT_rel = P["T01_1_C"] - P["T_rel1_C"]
    Tcal = K_ANCHOR["T41_C"]
    return (K_ANCHOR["xn"] / _phi(Tcal, TM_ANCHOR_C, T3c), K_ANCHOR["xr"] / _phi(Tcal - dT_rel, TM_ANCHOR_C - dT_rel, T3c), dT_rel)


def ngv_metal_C(rule=None):
    """предел металла СА и температура подбора воздуха охлаждаемого СА, °C. "min2" (решение владельца 04.12 (2), как evo/flow):
    предел — t_allow_C(σ_СА 90 МПа, 25 000·2 ч) по типовой кривой со сроком ×2 (≈ 896 °C; P без экстраполяции в выгодную
    сторону), подбор — на 1,25·25 000·2 ч (запас LIFE_SIZING, как у рабочих лопаток); "t1000" — 1000 °C и то и другое (до 04.12
    вечера: металл 1000 °C — 238 ч по минимальной кривой при 90 МПа)"""
    rule = rule or NGV_LIMIT
    if rule == "t1000":
        return TM_NGV_C, TM_NGV_C
    if rule != "min2":
        raise ValueError(f"NGV_LIMIT: {rule}")
    lm = lmp_fast()
    return (t_allow_C(lm, SIG_NGV_MPA, LIFE_H * LIFE_FACTOR_MIN), t_allow_C(lm, SIG_NGV_MPA, LIFE_SIZING * LIFE_FACTOR_MIN))


_CAL = {}


def life_factor(curve=None):
    """во сколько раз срок по кривой ресурса меньше срока по типовой кривой IN713C: минимальная ×2 (решение владельца 04.12 (2)) —
    LIFE_FACTOR_MIN, типовая — 1"""
    return LIFE_FACTOR_MIN if (curve or LIFE_CURVE) == "min2" else 1.0


def _read_table(path, key="all"):
    if not os.path.exists(path):
        return None
    d = json.load(open(path, encoding="utf-8"))
    tab = (d.get("table") or {}).get(key)
    return (np.asarray(tab["x"], float), np.asarray(tab["k"], float)) if tab else None


def disk_ktable():
    """таблица k(h/r) дисков турбины по CalculiX: DISK_MODE "select" — таблица отбора q 0,99 (turb_v2_disk_select.json → table.all;
    решение владельца 04.12 (1); нет файла — исключение), "fast" — огибающая (turb_v2_disk_calibration.json → table.all; нет файла —
    единая поправка пика)"""
    if "t" not in _CAL:
        if DISK_MODE == "select" and not os.path.exists(SELECT_JSON):
            # режим "select" без таблицы отбора молча переходил на единую поправку пика k_peak (ревью 04.12) — другой отбор при
            # том же DISK_MODE; таблица обязательна
            raise FileNotFoundError(f"turb_v2: DISK_MODE select, нет таблицы отбора {os.path.basename(SELECT_JSON)}")
        _CAL["t"] = _read_table(SELECT_JSON if DISK_MODE == "select" else CAL_JSON)
        _CAL["kpeak"] = D1.k_peak_cal()
    return _CAL["t"], _CAL["kpeak"]


def set_disk_mode(mode):
    """переключить DISK_MODE и сбросить кэш таблицы и запаса"""
    global DISK_MODE
    if mode not in ("select", "fast"):
        raise ValueError(mode)
    DISK_MODE = mode
    _CAL.clear()


def cal_hash():
    return C.files_hash([CAL_JSON]) if os.path.exists(CAL_JSON) else None


def select_hash():
    """хэш таблицы отбора (DISK_MODE "select"); иначе None"""
    return C.files_hash([SELECT_JSON]) if (DISK_MODE == "select" and os.path.exists(SELECT_JSON)) else None


def disk_life_margin():
    """запас ресурса диска. DISK_MODE "select": 1 — быстрая оценка только отбор, вердикт — CalculiX элиты (решение владельца 04.12
    (1)). "fast": наибольшее отношение быстрая/CalculiX по ресурсу в проверке «оставь один» калибровки (и в самой калибровке), не
    меньше 1 (ревью 04.12; до 04.12 запаса не было, а быстрая оценка завышала ресурс до ×3,15). Нет файла — 1"""
    if "margin" not in _CAL:
        m = 1.0
        if DISK_MODE != "select" and os.path.exists(CAL_JSON):
            d = json.load(open(CAL_JSON, encoding="utf-8"))
            for key in ("check", "loo"):
                rr = (d.get(key) or {}).get("life_ratio_fast_to_ccx_range")
                if rr:
                    m = max(m, float(rr[1]))
        _CAL["margin"] = m
    return _CAL["margin"]


def disk_rim_C(T_blade_C, T_rel_C, cooled, rule=None, inserted=True, with_hot=False):
    """температура обода диска при продувке, не выше T_rel: "dt4" — правило по креплению и охлаждению ротора (RIM_RULE: T возд +
    c0 + c1·(T лопатки − T возд), не выше T лопатки; решение владельца 04.12 (4), ревью 04.12 вечера); "dt" — T лопатки − DT_RIM (огибающая d9 97 дисков
    по признаку «охлаждаемый ротор»); "cap750" — min(T_rel, 750 °C) (frame3_fea cooled_750, до 04.12). Возврат: T обода, вне опоры
    правила [, вне опоры в горячую сторону — with_hot]"""
    rule = rule or DISK_RIM
    if rule == "cap750":
        out = (min(T_rel_C, T_RIM_PURGE_C), False, False)
    elif rule == "dt4":
        c = RIM_RULE[("inserted" if inserted else "blisk") + ("_cooled" if cooled else "_uncooled")]
        Tc = point()["T3"] - 273.15
        if abs(Tc - c["tc"]) > 0.5:
            raise ValueError(f"DISK_RIM dt4: правило построено при T возд {c['tc']} °C, точка — {Tc:.2f} °C (turb_v2_ccx.py rim-rule)")
        lo, hi = c["tb"]
        T = min(T_blade_C, Tc + c["c0"] + c["c1"] * (T_blade_C - Tc))
        out = (min(T_rel_C, T), bool(not (lo <= T_blade_C <= hi)), bool(T_blade_C > hi))
    elif rule == "dt":
        cat = "cooled" if cooled else "uncooled"
        lo, hi = DT_RIM_TB[cat]
        out = (min(T_rel_C, T_blade_C - DT_RIM[cat]), bool(not (lo <= T_blade_C <= hi)), False)
    else:
        raise ValueError(f"DISK_RIM: {rule}")
    return out if with_hot else out[:2]


_MINC = {}


def min_curve_factor():
    """во сколько раз типовая кривая IN713C даёт срок больше минимального по AMS 5391 (materials.json → in713c.lmp.spec_min:
    одна точка, срок в выдержке частично искажён — оценка); ≈ 2,0"""
    if "f" not in _MINC:
        T, t, s = D1.material("in713c")["lmp"]["spec_min"][0][:3]
        life, _ = lmp_fast().life_h(float(s), float(T))
        _MINC["f"] = max(1.0, life / float(t))
    return _MINC["f"]


class FastLMP:
    """обращение lg σ(P) того же полинома, что platform/fea/disk.py:LMP (квадратное уравнение вместо 80 шагов бисекции; вне
    данных — та же касательная, те же пределы поиска Pmin − 30000 … Pmax + 30000). Совпадение с LMP — тест"""

    def __init__(self, lmp):
        self.C, self.P0, self.coef = lmp.C, lmp.P0, np.asarray(lmp.coef, float)
        self.Pmin, self.Pmax = lmp.Pmin, lmp.Pmax
        dp = np.polyder(self.coef)
        self.xl, self.xh = (self.Pmin - self.P0) / 1000.0, (self.Pmax - self.P0) / 1000.0
        self.yl, self.yh = np.polyval(self.coef, self.xl), np.polyval(self.coef, self.xh)
        self.dl, self.dh = np.polyval(dp, self.xl), np.polyval(dp, self.xh)
        self.lo, self.hi = self.Pmin - 30000.0, self.Pmax + 30000.0

    def P_of_sigma_v(self, s_MPa):
        ls = np.log10(np.asarray(s_MPa, float))
        c = self.coef
        x = np.empty_like(ls)
        a = ls >= self.yl
        bb = ls <= self.yh
        mid = ~(a | bb)
        x[a] = self.xl + (ls[a] - self.yl) / self.dl
        x[bb] = self.xh + (ls[bb] - self.yh) / self.dh
        if mid.any():
            if len(c) == 3 and abs(c[0]) > 1e-15:
                disc = np.maximum(c[1] ** 2 - 4 * c[0] * (c[2] - ls[mid]), 0.0)
                r1 = (-c[1] + np.sqrt(disc)) / (2 * c[0])
                r2 = (-c[1] - np.sqrt(disc)) / (2 * c[0])
                ok1 = (r1 >= self.xl - 1e-9) & (r1 <= self.xh + 1e-9) & (2 * c[0] * r1 + c[1] < 0)
                x[mid] = np.where(ok1, r1, r2)
            else:
                x[mid] = (ls[mid] - c[-1]) / c[-2]
        return np.clip(self.P0 + 1000.0 * x, self.lo, self.hi)

    def P_of_sigma(self, s_MPa):
        return float(self.P_of_sigma_v(np.array([s_MPa]))[0])

    def life_h_v(self, s_MPa, T_C):
        s = np.asarray(s_MPa, float)
        T = np.asarray(T_C, float) * np.ones_like(s)
        pos = s > 0
        P = self.P_of_sigma_v(np.where(pos, s, 1.0))
        e = P / (T + 273.15) - self.C
        life = np.where(pos & (e < 300), 10.0 ** np.minimum(e, 300), np.inf)
        return life, pos & ((P < self.Pmin) | (P > self.Pmax))

    def life_h(self, s_MPa, T_C):
        life, ex = self.life_h_v(np.array([s_MPa]), np.array([T_C]))
        return float(life[0]), bool(ex[0])

    def P_cap(self, s_MPa):
        """P(σ) без экстраполяции в выгодную сторону: σ ниже данных (P > Pmax) — P = Pmax (нижняя граница срока: кривая
        монотонна); вверх по σ (P < Pmin) — та же касательная, что у LMP (срок там мал, ограничение и так не проходит)"""
        P = self.P_of_sigma(max(s_MPa, 1.0))
        return min(P, self.Pmax), bool(P > self.Pmax or P < self.Pmin)

    def life_h_cap(self, s_MPa, T_C):
        """срок до разрушения (типовая кривая) с P = min(P(σ), Pmax); возврат: срок, экстраполяция (как life_h), срок без
        ограничения P"""
        P, ex = self.P_cap(s_MPa)
        Tk = float(T_C) + 273.15
        e = P / Tk - self.C
        e_raw = self.P_of_sigma(max(s_MPa, 1.0)) / Tk - self.C
        return (10.0 ** e if e < 300 else float("inf")), ex, (10.0 ** e_raw if e_raw < 300 else float("inf"))


_LMP = {}


def lmp_fast():
    if "x" not in _LMP:
        _LMP["x"] = FastLMP(D1.material("in713c")["_lmp"])
        if "in713c_nolmp" not in D1._MAT:          # тот же материал без блока lmp: ползучесть диска считаем здесь (FastLMP)
            D1._MAT["in713c_nolmp"] = dict(D1.material("in713c"), _lmp=None)
    return _LMP["x"]


def disk_solve(r, h, T, rpm, p_rim, ktab, kpeak, creep=True):
    """disk1d.solve для IN-713C + ресурс по Ларсону — Миллеру в точках Гаусса с той же поправкой k(h/r) (как в disk1d.solve,
    но обращение — FastLMP)"""
    fl = lmp_fast()
    kw = dict(k_table=ktab) if ktab is not None else dict(k_peak=kpeak)
    res = D1.solve(r, h, 1.0, T, "in713c_nolmp", rpm, p_rim_Pa=p_rim, return_field=creep, **kw)
    if creep:
        F = res.pop("field")
        rg, hg = F["r"], F["h"]
        Tg = np.interp(rg, r, T)
        m = D1.material("in713c_nolmp")
        vm = F["yr_raw"] * D1._tab(m["ys_MPa"], Tg) * 1e6
        if ktab is not None:
            kz = np.interp(hg / np.maximum(rg, 1e-6), ktab[0], ktab[1])
        else:
            kz = np.full_like(rg, kpeak)
        life, ex = fl.life_h_v(kz * vm / 1e6, Tg)
        j = int(np.argmin(life))
        res.update(creep_life_min_h=float(life[j]), creep_at_r=float(rg[j]), creep_at_T=float(Tg[j]), creep_extrapolated=bool(ex[j]))
    return res


# =========================================================================== ряд и средняя линия с охлаждением


def _row(s, a_in, a_out, H, rho, vel, T, b, rotor, M_in, M_out, htr_in, dyn_ratio, t_te):
    """как meanline_l1._row (модель «ko»), но с толщиной выходной кромки t_te"""
    bx = 2 * s * math.cos(a_out) ** 2 * (math.tan(a_in) + math.tan(a_out)) / ML.ZW
    bx = max(bx, 0.15 * s)
    stag = math.atan(0.5 * abs(math.tan(a_out) - math.tan(a_in)))
    chord = bx / max(0.2, math.cos(stag))
    Re = rho * vel * chord / ML.mu_gas(T)
    y = ML.ko_Y(math.degrees(a_in), -math.degrees(a_out) if rotor else math.degrees(a_out), M_in, M_out, s, chord, bx, H, htr_in, Re,
                rotor, dyn_ratio, t_te=t_te)
    return dict(b_ax=bx, chord=chord, AR=H / bx, pitch=s, zeta=ML.y_to_zeta(y["Y"], M_out, ML.gam(T, b)), Re=Re, Y=y["Y"], Yte=y["Yte"])


def _mix(m, h0, b, mc, hc):
    """смешение по полной энтальпии потока m (b — доля продуктов сгорания) и воздуха mc"""
    mm = m + mc
    return mm, (m * h0 + mc * hc) / mm, m * b / mm


def stage_design(E, k, T01, p01, b, m_rot, dh, U, n, phi, zn, zt, t_te_N, t_te_R):
    """одна ступень (логика ax_turbine): вход T01, p01 (после подмешивания воздуха СА), расход ротора m_rot, работа dh"""
    Rg = E.Rg(b)
    Dm = 60 * U / (math.pi * n)
    rm = Dm / 2
    psi = dh / U ** 2
    ca = phi * U
    a2 = math.atan(psi / phi)
    b2 = math.atan((psi - 1) / phi)
    b3 = math.atan(1 / phi)
    c2, w2, w3 = math.hypot(ca, psi * U), math.hypot(ca, (psi - 1) * U), math.hypot(ca, U)
    h01 = E.h(T01, b)
    T1 = E.T_h(h01 - 0.5 * ca * ca, b)
    p1 = p01 * math.exp((E.s0(T1, b) - E.s0(T01, b)) / Rg)
    rho1 = p1 / (Rg * T1)
    T2 = E.T_h(h01 - 0.5 * c2 * c2, b)
    p2 = p01 * math.exp((E.s0(T2, b) - E.s0(T01, b)) / Rg)
    rho2 = p2 / (Rg * T2)
    H2 = m_rot / (rho2 * ca * math.pi * Dm)
    T03 = E.T_h(h01 - dh, b)
    T3 = E.T_h(h01 - dh - 0.5 * ca * ca, b)
    aa1, aa2, aa3 = (math.sqrt(ML.gam(T, b) * Rg * T) for T in (T1, T2, T3))
    M1, M2, Mw2, Mw3 = ca / aa1, c2 / aa2, w2 / aa2, w3 / aa3
    H1 = m_rot / (rho1 * ca * math.pi * Dm)
    rowN = _row(math.pi * Dm / zn, 0.0, a2, H2, rho2, c2, T2, b, False, M1, M2, (Dm - H1) / (Dm + H1), (rho1 * ca * ca) / (rho2 * c2 * c2),
                t_te_N)
    eta = 0.9
    for _ in range(3):
        dhs = dh / eta
        T03s = E.T_h(h01 - dhs, b)
        p03 = p01 * math.exp((E.s0(T03s, b) - E.s0(T01, b)) / Rg)
        p3 = p03 * math.exp((E.s0(T3, b) - E.s0(T03, b)) / Rg)
        rho3 = p3 / (Rg * T3)
        H3 = m_rot / (rho3 * ca * math.pi * Dm)
        Hr = 0.5 * (H2 + H3)
        rowR = _row(math.pi * Dm / zt, b2, b3, Hr, rho3, w3, T3, b, True, Mw2, Mw3, (Dm - H2) / (Dm + H2), (rho2 * w2 * w2) / (rho3 * w3 * w3),
                    t_te_R)
        loss = rowN["zeta"] * 0.5 * c2 * c2 + rowR["zeta"] * 0.5 * w3 * w3
        eta0 = dh / (dh + loss)
        kc = max(0.4e-3, 0.001 * (Dm + H3))
        d_tc = 0.93 * (kc / H3) * ((Dm + H3) / Dm) / math.cos(b3)
        eta = eta0 * (1 - d_tc)
    cpg = ML.cp(T2, b)
    rh2 = max(0.05 * rm, rm - H2 / 2)
    c2h = math.hypot(ca, psi * U * rm / rh2)
    T2h = E.T_h(h01 - 0.5 * c2h * c2h, b)
    M2h = c2h / math.sqrt(ML.gam(T2h, b) * Rg * T2h)
    rhr = max(0.05 * rm, rm - Hr / 2)
    rt3 = rm + H3 / 2
    Mw3t = math.hypot(ca, U * rt3 / rm) / aa3
    return dict(stage=k, psi=psi, phi=phi, reaction=1 - psi / 2, alpha2_deg=math.degrees(a2), beta2_deg=math.degrees(b2),
                beta3_deg=math.degrees(b3), M1=M1, M2=M2, Mw3=Mw3, Mw2=Mw2, H2=H2, H3=H3, Dm=Dm, Dtip=Dm + H3,
                zeta_N=rowN["zeta"], zeta_R=rowR["zeta"], Yte_N=rowN["Yte"], Yte_R=rowR["Yte"], chord_R=rowR["chord"],
                bx_N=rowN["b_ax"], bx_R=rowR["b_ax"], AR_R=rowR["AR"], eta_tt=eta, M2_hub=M2h, reaction_hub=1 - (psi / 2) * (rm / rhr) ** 2,
                Mw3_tip=Mw3t, T_rel_in=T2 + 0.5 * w2 * w2 / cpg, T01=T01, T03=T03, p01=p01, p03=p03, dh=dh, m_rot=m_rot, b=b,
                gam3=ML.gam(T3, b), gam2=ML.gam(T2, b))


def eta_poly(E, T_in, T_out, ER, b):
    return (E.s0(T_in, b) - E.s0(T_out, b)) / (E.Rg(b) * math.log(ER))


def w_of_eta(E, T_in, eta, ER, b):
    """удельная работа неохлаждаемой турбины полного расхода при политропном КПД η и степени расширения ER"""
    T_out = E.T_s(E.s0(T_in, b) - eta * E.Rg(b) * math.log(ER), b)
    return E.h(T_in, b) - E.h(T_out, b)


def eta_of_w(E, T_in, w, ER, b):
    T_out = E.T_h(E.h(T_in, b) - w, b)
    return eta_poly(E, T_in, T_out, ER, b)


# =========================================================================== диск (блиск или диск под замки)


def _ref_stage(k, nst):
    """профиль диска frame3 (turb1..3) для ступени k из nst — по положению в проточной части"""
    if nst <= 1:
        return 1
    return int(round(1 + (k - 1) * 2 / (nst - 1)))


def turb_disk_v2(k_ref, bl, zt, p, rpm, T_rim_C, inserted, rho_blade, ktab, kpeak, n=161):
    """диск ступени: профиль frame3 turb{k_ref} подобием по радиусу (толщины — как frame3, как v1 turb_disk), толщина полотна
    × PCHIP(w1..w4), «рыбья кость» — эквивалентной толщиной. Блиск — обод (w_rim) до корня лопатки, нагрузка — лопатки;
    под замки — диск до живого обода r_live, нагрузка — лопатки, полки и шейки (K_PN) и «мёртвая» зона замка (FILL_DZ).
    Поле T — форма frame3 (T_rel: ступица на dT_hub холоднее обода), обод T_rim_C."""
    from scipy.interpolate import PchipInterpolator
    F = BE.point()["fea"]["turb%d" % k_ref]
    geo, pr = F["geometry"], F["profile"]
    var = F["variants"]["T_rel"]
    r0, t0 = np.asarray(pr["r"], float), np.asarray(pr["t"], float)
    r_hub0, r_live0, w_rim = geo["r_hub_m"], geo["r_live_rim_m"], geo["w_rim_m"]
    s = bl["rh"] / r_hub0
    r_live = r_live0 * s
    r_out = r_live if inserted else bl["rh"]
    r = np.linspace(0.0, r_out, n)
    h_web = np.interp(r / s, r0, t0)
    wk = PchipInterpolator([0.0, 0.35, 0.7, 1.0], [p["w1"], p["w2"], p["w3"], p["w4"]])(np.clip(r / r_live, 0, 1))
    h_live = float(np.interp(1.0, [0.0, 1.0], [0.0, 1.0]) * np.interp(r_live / s, r0, t0) * p["w4"])
    h = np.where(r <= r_live, h_web * wk, h_live)          # обод блиска — продолжение полотна (у v1 — ступенька до w_rim)
    h = np.maximum(h, 0.006)
    fish = np.zeros_like(r)
    if p["fish"] > 0:
        wf = BG.smoothstep((r / r_live - 0.35) / 0.08) * BG.smoothstep((0.85 - r / r_live) / 0.08)
        fish = p["fish"] * np.maximum(h - 0.008, 0) * wf
    h_eff = h - 0.5 * fish
    rT, TT = np.asarray(var["T_C"]["r"], float), np.asarray(var["T_C"]["T"], float)
    dT_ref = float(TT[-1] - TT[0])
    shape = (np.interp(r / s, rT, TT) - TT[-1]) / max(dT_ref, 1e-9)            # 0 у обода, −1 у оси
    T = T_rim_C + float(F["dT_hub_K"]) * shape
    om = rpm * math.pi / 30
    rho_d = D1.material("in713c")["density"]
    extra = dict(m_pn=0.0, m_dz=0.0)
    if inserted:
        h_ft = geo["h_firtree_m"] * s
        r_dz = r_live + h_ft / 2
        m_dz = FILL_DZ * 2 * math.pi * r_dz * h_ft * w_rim * rho_d
        pitch = 2 * math.pi * bl["rh"] / zt
        m_pn = K_PN * rho_blade * float(bl["chord"][0]) ** 2 * pitch
        r_pn = bl["rh"] - 0.0053 * s                                   # frame3 turb1: полка r_hub − 1,5 мм, шейка − 9 мм
        F_rim = zt * (bl["Fc"] + m_pn * om * om * r_pn) + m_dz * om * om * r_dz
        extra = dict(m_pn=m_pn, m_dz=m_dz, r_pn=r_pn, r_dz=r_dz, h_ft=h_ft)
    else:
        F_rim = zt * bl["Fc"]
    p_rim = F_rim / (2 * math.pi * r_out * h[-1])
    res = disk_solve(r, h_eff, T, rpm, p_rim, ktab, kpeak, creep=True)
    res120 = disk_solve(r, h_eff, T, 1.2 * rpm, p_rim * 1.44, ktab, kpeak, creep=False)
    mass, J = D1.mass_inertia(r, h_eff, rho_d)
    if inserted:
        mass += extra["m_dz"] + zt * extra["m_pn"]
        J += extra["m_dz"] * extra["r_dz"] ** 2 + zt * extra["m_pn"] * extra["r_pn"] ** 2
    m_ = (r > 0.1 * r_out) & (r < 0.95 * r_out)
    slope = float(np.max(np.abs(np.diff(h_eff) / np.diff(r))[m_[1:]])) if m_.any() else 0.0
    return dict(r=r, h=h, h_eff=h_eff, fish=fish, T=T, p_rim_MPa=p_rim / 1e6, mass=mass, J=J, s100=res, s120=res120,
                burst=res["burst_margin"], life=res.get("creep_life_min_h", float("inf")), w_rim=w_rim, r_live=r_live,
                r_out=r_out, inserted=bool(inserted), T_rim_C=float(T_rim_C), slope_max=slope, k_ref=k_ref, **extra)


# =========================================================================== оценка турбины v2


def _mach_rules(s, p, U):
    """числа Маха и реактивность (как blade_eval.eval_turb: закон закрутки cθ ∝ r^n у втулки)"""
    k = s["stage"]
    rm = s["Dm"] / 2
    Hr = 0.5 * (s["H2"] + s["H3"])
    rh = rm - Hr / 2
    nv = p["vortex"]
    R_hub = 1 - (s["psi"] / 2) * (rh / rm) ** (nv - 1)
    ca = s["phi"] * U
    c2h = math.hypot(ca, s["psi"] * U * (rh / rm) ** nv)
    M2h = s["M2_hub"] * c2h / math.hypot(ca, s["psi"] * U * rm / max(rm - s["H2"] / 2, 1e-6))
    cons = []
    for nm_, val, lim, up in (("M2", s["M2"], FL.M2T_MAX, True), ("Mw3", s["Mw3"], FL.MW3_MAX, True), ("R", s["reaction"], FL.R_MIN, False),
                              ("M2h", M2h, ML.HUB_M2_MAX, True), ("Rh", R_hub, ML.R_HUB_MIN, False),
                              ("Mw3t", s["Mw3_tip"], FL.MW3_MAX, True)):
        if (up and val > lim) or (not up and val < lim):
            cons.append((f"{nm_}{k}", val, lim if lim != 0 else 0.01))
    return cons, R_hub, M2h


def t_allow_C(lmp, sig_MPa, hours=LIFE_H):
    """наибольшая температура металла, при которой ресурс по Ларсону — Миллеру не ниже hours при напряжении sig (P без
    экстраполяции в выгодную сторону — FastLMP.P_cap, как ограничение ресурса)"""
    return lmp.P_cap(sig_MPa)[0] / (lmp.C + math.log10(hours)) - 273.15


def _combustor(E, P, x_ngv, x_rot):
    """камера: горячий поток + воздух СА1 → T41 перед ротором 1; топливо — на воздух камеры и СА1 (баланс энергии)"""
    x_sum = sum(x_ngv[1:]) + sum(x_rot)                       # воздух, минующий камеру (кроме СА1 — он до T41)
    m_air_hot = P["W_air"] * (1 - x_sum)                      # воздух камеры + воздух СА1 (до T41)
    Wf_c = P["far"] * m_air_hot
    m4 = P["W_air"] * (1 - x_sum - x_ngv[0]) + Wf_c            # поток через СА1 до подмешивания
    b4 = (Wf_c * (1 + E.AFST)) / m4                            # доля продуктов (линейна по массе)
    mc1 = x_ngv[0] * P["W_air"]                                # T4 из условия: смешение (m4, T4) + (x_ngv1·W_air, T3) → T41
    h41 = E.h(P["T41"], b4 * m4 / (m4 + mc1))
    h4 = ((m4 + mc1) * h41 - mc1 * E.h(P["T3"], 0.0)) / m4
    return dict(m4=m4, b4=b4, h4=h4, T4=E.T_h(h4, b4), Wf=Wf_c)


def _gas_path(E, P, cb, x_ngv, x_rot, M2p, s_P, nst, U_st, phi_st, w_share, cooled, n, zn, zt, p):
    """путь газа через ступени при множителе мощности s_P (без лопаток и дисков): воздух СА — на выходе СА, воздух ротора — на
    выходе ротора (насосная работа m_c·U_m², полная энтальпия выпущенного воздуха h(T3) + U_m² при PUMP), потери полного
    давления на смешение — гипотеза γM²·x. Возврат: ступени, ограничения пути газа, p_end, мощности; или dict(fail=(why, viol))"""
    hc = E.h(P["T3"], 0.0)
    m, h0, b, p0 = cb["m4"], cb["h4"], cb["b4"], P["p0in"]
    stages, cons, Tg_ngv, xn_req = [], [], [], [0.0] * nst
    P_gas = P_pump = 0.0
    for k in range(1, nst + 1):
        T_ngv_in = E.T_h(h0, b)
        Tg_ngv.append(T_ngv_in)
        # предел металла СА и температура подбора воздуха — ngv_metal_C (NGV_LIMIT: "min2" ≈ 896 / 891 °C, "t1000" — 1000 °C)
        if cooled[k - 1]:
            xn_req[k - 1] = max(X_ROW_MIN, p["_fK"] * p["_K_ngv"] * _phi(T_ngv_in - 273.15, p["_Tngv_size"], P["T3"] - 273.15))
        elif T_ngv_in - 273.15 > p["_Tngv_lim"] + 1e-6:
            cons.append((f"газ перед неохлаждаемым СА{k}", T_ngv_in - 273.15, p["_Tngv_lim"]))
        mc = x_ngv[k - 1] * P["W_air"]
        m_rot, h0m, bm = _mix(m, h0, b, mc, hc)
        T01 = E.T_h(h0m, bm)
        P_k = s_P * P["P_req"] / nst * w_share[k - 1]
        dh = P_k / m_rot
        t_te = T_TE_COOL if cooled[k - 1] else ML.T_TE
        # потеря полного давления на смешение воздуха СА (гипотеза): на выходе СА, M2 — из прошлого прохода (или 0,9)
        p01 = p0 * (1 - 1.3 * M2p[k - 1] ** 2 * mc / m_rot)
        try:
            s = stage_design(E, k, T01, p01, bm, m_rot, dh, U_st[k - 1], n, phi_st[k - 1], zn, zt, t_te, t_te)
        except (ValueError, ZeroDivisionError, OverflowError) as e:
            return dict(fail=(f"средняя линия турбины: {e}", 10.0))
        # втулка: лопатка не длиннее, чем позволяет средний радиус (r_h ≥ 0,2·r_m) — иначе геометрия не существует
        # (у v1 при U ≥ 340 м/с и 3 ступенях не встречалось; у v2 — при U → 300 м/с и 2 ступенях)
        # max(H2, NaN) встроенного max возвращает H2 — нечисловая высота (работа ступени вне таблиц свойств) иначе проходила бы
        # проверку втулки и роняла геометрию лопатки: такая ступень — недопустима, а не исключение
        hh = (s["H2"], s["H3"], s["Dm"], s["eta_tt"])
        hr_rel = 1.0 - max(s["H2"], s["H3"]) / s["Dm"] if all(map(math.isfinite, hh)) else float("nan")
        if not (hr_rel >= 0.2):
            return dict(fail=(f"втулка ступени {k}: r_h/r_m = {hr_rel:.2f} < 0,2",
                              5.0 + 10.0 * (0.2 - (hr_rel if math.isfinite(hr_rel) else -1.0))))
        c_, R_hub, M2h = _mach_rules(s, p, U_st[k - 1])
        cons += c_
        s.update(R_hub_v=R_hub, M2_hub_v=M2h, mc_ngv=mc)
        stages.append(s)
        # выход ротора: подмешивание воздуха ротора; воздух уходит с лопатки с окружной скоростью U_m (работа Эйлера U_m² на кг
        # воздуха — из мощности вала); потеря на смешение — гипотеза
        mcr = x_rot[k - 1] * P["W_air"]
        hcr = hc + (U_st[k - 1] ** 2 if PUMP else 0.0)
        P_gas += P_k
        P_pump += mcr * (U_st[k - 1] ** 2 if PUMP else 0.0)
        m, h0, b = _mix(m_rot, E.h(s["T03"], bm), bm, mcr, hcr)
        p0 = s["p03"] * (1 - s["gam3"] * s["Mw3"] ** 2 * mcr / m)
    if not (math.isfinite(p0) and p0 > 0):
        return dict(fail=("давление за турбиной не определено", 10.0))
    return dict(stages=stages, cons=cons, Tg_ngv=Tg_ngv, xn_req=xn_req, p_end=p0, m_end=m, h_end=h0, b_end=b, P_gas=P_gas,
                P_pump=P_pump, P_shaft=P_gas - P_pump, s_P=s_P)


def _solve_scale(path, gp, p_target, it_max=12):
    """множитель мощности s: ln(p_end(s)/p_target) = 0 (секущие от s = 1 и s = ln ER_точки / ln ER(1))"""
    if gp.get("fail"):
        return gp
    g0 = math.log(gp["p_end"] / p_target)
    if abs(g0) < S_TOL:
        return gp
    s0, s1 = 1.0, math.log(path.ER) / math.log(path.p0in / gp["p_end"])
    for _ in range(it_max):
        g1p = path(s1)
        if g1p.get("fail"):
            return g1p
        g1 = math.log(g1p["p_end"] / p_target)
        if abs(g1) < S_TOL:
            return g1p
        if g1 == g0:
            break
        s0, s1, g0 = s1, s1 - g1 * (s1 - s0) / (g1 - g0), g1
        if not (0.3 < s1 < 3.0):
            return dict(fail=(f"множитель мощности вне 0,3…3 ({s1:.3g})", 10.0))
    return dict(fail=("подбор множителя мощности не сошёлся", 10.0))


def evaluate(x, profile="simple", want_geom=False, use_ref=True, disk_field=None, er_mode=None, life_curve=None, disk_rim=None,
             ngv_limit=None):
    """оценка турбины v2. Переключатели (None — значение модуля): disk_field "purge" | "hot" (чувствительность), er_mode "point" |
    "power", life_curve "min2" | "typical", disk_rim "dt4" | "dt" | "cap750", ngv_limit "min2" | "t1000"; DISK_MODE — модульный
    (set_disk_mode: таблица и запас)"""
    P = point()
    E = ML._E()
    p = decode(x)
    cool = COOL_NAMES[int(p["cool"])]
    nst = int(p["nst"])
    ncool = min(N_COOLED[cool], nst)
    route = "cast" if profile == "simple" else ("print", "cast")[int(p["route"])]
    if route == "cast":
        p["hwall"] = 0.0
    disk_field = disk_field or DISK_FIELD
    er_mode = er_mode or ER_MODE
    life_curve = life_curve or LIFE_CURVE
    disk_rim = disk_rim or DISK_RIM
    ngv_limit = ngv_limit or NGV_LIMIT
    LF = life_factor(life_curve)              # срок по кривой ресурса = срок по типовой / LF
    U, n, phi, zn, zt = p["U"], P["n"], p["phi"], int(p["zn"]), int(p["zt"])
    U_st, phi_st, w_share = stage_laws(p, nst)
    d_nom = np.array([float(cool == "K") + 2 * float(cool == "K2") + 3 * (nst - 2), math.degrees(math.atan(1 / phi)), U, 1.0, 0.0])
    K_ngv, K_rot, dT_rel = cooling_K()
    fK = ETA_C["cast"] / ETA_C[route]
    p["_fK"], p["_K_ngv"] = fK, K_ngv
    T_ngv_lim, T_ngv_size = ngv_metal_C(ngv_limit)
    p["_Tngv_lim"], p["_Tngv_size"] = T_ngv_lim, T_ngv_size
    lmp = lmp_fast()
    uts_tab = np.asarray(D1.material("in713c")["uts_MPa"], float)
    b0 = E.bfrac(P["far"])
    hc = E.h(P["T3"], 0.0)
    ktab, kpeak = disk_ktable()
    cooled = [k <= ncool for k in range(1, nst + 1)]
    x_ngv = [0.0] * nst
    x_rot = [0.0] * nst
    out_pass = None
    resid = None
    n_pass = 1 if ncool == 0 else 3
    p_target = P["p0in"] / P["ER"]
    for ipass in range(n_pass):
        cb = _combustor(E, P, x_ngv, x_rot)
        M2p = [s_["M2"] for s_ in out_pass["stages"]] if out_pass else [0.9] * nst

        def path(sP, _cb=cb, _xn=list(x_ngv), _xr=list(x_rot), _M2=M2p):
            return _gas_path(E, P, _cb, _xn, _xr, _M2, sP, nst, U_st, phi_st, w_share, cooled, n, zn, zt, p)
        path.ER, path.p0in = P["ER"], P["p0in"]
        gp = path(1.0)
        if er_mode == "point":
            gp = _solve_scale(path, gp, p_target)
        if gp.get("fail"):
            return _infeasible(gp["fail"][0], gp["fail"][1], d_nom, p, cool, nst, route)
        stages, cons = gp["stages"], list(gp["cons"])
        blades, sig_list, Tmet_list, Tc_list = [], [], [], []
        x_ngv_new = [min(xr_, X_ITER_CAP) if cooled[i] else 0.0 for i, xr_ in enumerate(gp["xn_req"])]
        x_rot_new = list(x_rot)
        for k, s in enumerate(stages, start=1):
            m_rot = s["m_rot"]
            taper_k = p["taper_L"] if k == nst else p["taper"]
            if cooled[k - 1]:
                pk = dict(p, hwall=p["cwall"], taper=taper_k)
                rho_b = RHO["K438"]
                bl = BG.turbine_rotor_blade(dict(s, m_dot=m_rot, zt=zt), pk, n, rho=rho_b, route="print")
                bl["route_real"] = route
                bl["alloy"] = "K438"
            else:
                pk = dict(p, taper=taper_k)
                rho_b = RHO["K418"]
                bl = BG.turbine_rotor_blade(dict(s, m_dot=m_rot, zt=zt), pk, n, rho=rho_b, route=route)
                bl["route_real"] = route
                bl["alloy"] = "K418" if route == "cast" else "IN713C (печать)"
            sig = bl["sig_c_MPa"] + max(0.0, bl["sig_b_peak_MPa"])
            Tg = s["T_rel_in"] - 273.15
            Tc = P["T3"] - 273.15
            if cooled[k - 1]:
                # охладитель в лопатке — относительная температура торможения у корня: T3 + U_h²/(2cp) (ротальпия, без подкрутки)
                U_h = U_st[k - 1] * bl["rh"] / (0.5 * s["Dm"])
                Tc = (E.T_h(hc + 0.5 * U_h * U_h, 0.0) if PUMP else P["T3"]) - 273.15
                Ta = t_allow_C(lmp, sig, LIFE_SIZING * LF * 10.0 ** p["lm_cool"])
                if bl["hollow"] < 0.02:
                    cons.append((f"нет места для каналов стержня {k}", bl["hollow"], 0.02))
                e_req = max(0.0, (Tg - Ta) / (Tg - Tc))
                xr = max(X_ROW_MIN, fK * K_rot * (e_req / (1 - e_req)) if e_req < 0.95 else 1.0)
                x_rot_new[k - 1] = min(xr, X_ITER_CAP)
                eps_act = x_rot[k - 1] / (fK * K_rot + x_rot[k - 1]) if x_rot[k - 1] > 0 else 0.0
                T_met = Tg - eps_act * (Tg - Tc)
                if xr > X_ROW_MAX:
                    cons.append((f"охлаждение ротора {k} сверх класса K", xr, X_ROW_MAX))
                if gp["xn_req"][k - 1] > X_ROW_MAX:
                    cons.append((f"охлаждение СА{k} сверх класса K", gp["xn_req"][k - 1], X_ROW_MAX))
            else:
                T_met = Tg
            blades.append(bl)
            sig_list.append(sig)
            Tmet_list.append(T_met)
            Tc_list.append(Tc)
        resid = max([abs(a - b_) for a, b_ in zip(x_ngv_new + x_rot_new, x_ngv + x_rot)] + [0.0])
        out_pass = dict(gp, cons=cons, blades=blades, sig=sig_list, Tmet=Tmet_list, Tc=Tc_list, T4=cb["T4"], Wf=cb["Wf"],
                        x_ngv=list(x_ngv), x_rot=list(x_rot))
        x_ngv, x_rot = x_ngv_new, x_rot_new
        if ipass >= 1 and resid < 1e-3:
            break
    # ---- итоговый проход: x_ngv/x_rot прошлого прохода использованы в out_pass; ресурс лопаток по фактическому охлаждению
    o = out_pass
    stages, blades, cons = o["stages"], o["blades"], list(o["cons"])
    ER_need = P["p0in"] / o["p_end"]
    if ER_need <= 1.0:
        return _infeasible("степень расширения ≤ 1", 10.0, d_nom, p, cool, nst, route)
    # эквивалентная неохлаждаемая турбина полного расхода: работа вала (за вычетом насосной) при степени расширения пути газа
    # (режим "point" — ER точки; "power" — ER, нужная для мощности точки, как v1)
    w_net = o["P_shaft"] / P["W_exh"]
    eta_model = eta_of_w(E, P["T41"], w_net, ER_need, b0)
    shift = ML.ax_shift()
    # потеря с выходной скоростью — по осевой скорости последней ступени (FS.leaving_loss отсчитывает от ca = 0,5·U ступени 1)
    eta_eq = eta_model + shift - FS.leaving_loss(phi_st[-1] * U_st[-1] / U, U, w_net / max(0.5, eta_model + shift))
    # КПД цикла: мощность турбины при степени расширения точки ≈ W_exh·w(η_eq), топливо — по воздуху камеры и СА1
    w_av = w_of_eta(E, P["T41"], eta_eq, P["ER"], b0)
    P_t = P["W_exh"] * w_av
    LHV = E.LHV
    eff_c = (P_t - P["P_c"]) / (o["Wf"] * LHV)
    w_eq = (eff_c * P["Wf"] * LHV + P["P_c"]) / P["W_exh"]
    eta_cyc = eta_of_w(E, P["T41"], w_eq, P["ER"], b0)
    eff_ref = (P["W_exh"] * w_of_eta(E, P["T41"], eta_eq, P["ER"], b0) - P["P_c"]) / (P["Wf"] * LHV)
    # поправки приёмов (как v1)
    corr = {}
    gam_b = math.degrees(math.atan(4 * p["bow"]))
    tb = BE.TECH["turb_bow"]
    corr["turb_bow"] = BE._bump(gam_b, tb["opt"], tb["width"], tb["d_eta_max"], -0.006)
    corr["turb_vortex"] = BE.TECH["turb_vortex"]["k"] * (p["vortex"] + 1) ** 2
    if p["tub_A"] > 0:
        corr["tubercles"] = BE.TECH["tubercles"]["d_eta_per_Ac"] * p["tub_A"]
    eta = eta_cyc + sum(corr.values())
    # ---- лопатки и диски: ресурс, прочность, детали
    n_rpm = P["n"]
    margin = disk_life_margin()
    disks, st_out = [], []
    parts_total, parts_unique = 0, 0
    life_ratio = []
    for i, (s, bl) in enumerate(zip(stages, blades)):
        k = i + 1
        sig, T_met = o["sig"][i], o["Tmet"][i]
        life, ex, life_raw = lmp.life_h_cap(sig, T_met)
        life_c = life / LF                    # по кривой ресурса (минимальная ×2 — решение владельца 04.12 (2))
        uts = float(np.interp(T_met, uts_tab[:, 0], uts_tab[:, 1]))
        if life_c < LIFE_H:
            cons.append((f"ресурс лопатки {k}", life_c, LIFE_H))
        if 1.44 * sig > 0.8 * uts:
            cons.append((f"σ лопатки {k} при 120 %", 1.44 * sig, 0.8 * uts))
        if not bl["checks"]["valid"]:
            cons.append((f"геометрия лопатки {k}", 1.0, 0.0))
        # СА ступени: металл охлаждаемого — по фактическому воздуху (ε = x/(fK·K_ngv + x), охладитель T3), неохлаждаемого — газ;
        # ресурс — по минимальной кривой при σ_СА (P ≤ Pmax); при NGV_LIMIT "min2" ограничение у охлаждаемого (у неохлаждаемого
        # то же условие — «газ перед неохлаждаемым СА» на пути газа)
        Tg_n = o["Tg_ngv"][i] - 273.15
        xn_i = o["x_ngv"][i]
        T_ngv_met = Tg_n - (xn_i / (fK * K_ngv + xn_i)) * (Tg_n - (P["T3"] - 273.15)) if (cooled[i] and xn_i > 0) else Tg_n
        ngv_life_c = lmp.life_h_cap(SIG_NGV_MPA, T_ngv_met)[0] / LIFE_FACTOR_MIN
        if ngv_limit == "min2" and cooled[i] and ngv_life_c < LIFE_H:
            cons.append((f"ресурс СА{k}", ngv_life_c, LIFE_H))
        if cooled[i] and route == "cast":
            if bl["checks"]["wall_min_m"] < BG.T_MIN["cast"] - 1e-9:
                cons.append((f"стенка охлаждаемой лопатки {k}", bl["checks"]["wall_min_m"], BG.T_MIN["cast"]))
            if bl["checks"]["throat_hub_m"] <= 2 * BG.T_MIN["cast"]:
                cons.append((f"горло у втулки {k} (литьё)", bl["checks"]["throat_hub_m"], 2 * BG.T_MIN["cast"]))
        blisk = (route == "print") or (route == "cast" and not cooled[i] and s["Dtip"] <= D_AXCAST)
        inserted = not blisk
        T_rel_C = s["T_rel_in"] - 273.15
        if disk_field == "purge":
            T_rim, rim_ex, rim_hot = disk_rim_C(T_met, T_rel_C, cooled[i], disk_rim, inserted=inserted, with_hot=True)
            if rim_hot:                        # "dt4": правило обода вне опоры в горячую сторону — по отбору недопустимо
                cons.append((f"обод диска {k} вне опоры правила", T_met, RIM_RULE[("inserted" if inserted else "blisk")
                                                                                    + ("_cooled" if cooled[i] else "_uncooled")]["tb"][1]))
        else:
            T_rim, rim_ex = T_rel_C, False
        rho_b = RHO["K438"] if cooled[i] else RHO["K418"]
        dk = turb_disk_v2(_ref_stage(k, nst), bl, zt, p, n_rpm, T_rim, inserted, rho_b, ktab, kpeak)
        dlife_c = dk["life"] / LF
        if dlife_c < margin * LIFE_H:
            cons.append((f"ресурс диска {k}", dlife_c / margin, LIFE_H))
        if dk["burst"] < BURST_MIN:
            cons.append((f"разрушение диска {k}", dk["burst"], BURST_MIN))
        if dk["slope_max"] > BG.SLOPE_MAX:
            cons.append((f"диск {k} вне области калибровки", dk["slope_max"], BG.SLOPE_MAX))
        life_ratio += [life_c / LIFE_H, dlife_c / (margin * LIFE_H)]
        disks.append(dk)
        parts_total += 1 if blisk else 1 + zt
        parts_unique += 1 if blisk else 2
        st_out.append(dict(stage=k, cooled=bool(cooled[i]), blisk=bool(blisk), alloy_blade=bl["alloy"],
                           alloy_disk="K418 (≈ IN713C, литьё)" if route == "cast" else "IN713C (печать)",
                           psi=s["psi"], reaction=s["reaction"], R_hub=s["R_hub_v"], M2=s["M2"], M2_hub=s["M2_hub_v"], Mw3=s["Mw3"],
                           Mw3_tip=s["Mw3_tip"], T01_C=s["T01"] - 273.15, T_rel_C=T_rel_C, T_metal_C=T_met, T_gas_ngv_C=o["Tg_ngv"][i] - 273.15,
                           T_cool_rel_C=o["Tc"][i], x_ngv=o["x_ngv"][i], x_rot=o["x_rot"][i], sig_c_MPa=bl["sig_c_MPa"],
                           T_ngv_metal_C=T_ngv_met, ngv_life_min_curve_h=ngv_life_c,
                           sig_b_MPa=bl["sig_b_peak_MPa"], sig_MPa=sig, T_allow_C=t_allow_C(lmp, sig, LIFE_H * LF), life_h=life,
                           life_curve_h=life_c, life_h_raw=life_raw,
                           life_extrap=ex, uts_MPa=uts, sig120_ratio=1.44 * sig / (0.8 * uts),
                           hollow=bl["hollow"], disk_life_h=dk["life"], disk_life_curve_h=dlife_c, disk_life_margin=margin,
                           disk_burst=dk["burst"], disk_rim_extrap=rim_ex,
                           disk_p_rim_MPa=dk["p_rim_MPa"], disk_T_rim_C=dk["T_rim_C"], disk_inserted=dk["inserted"],
                           disk_slope=dk["slope_max"], m_blade_kg=bl["mass_blade"], m_disk_kg=dk["mass"], H=bl["H"], rh=bl["rh"],
                           Dtip=s["Dtip"], chord_root=float(bl["chord"][0]), twist_in_deg=bl["features"]["twist_in_deg"], eta_tt=s["eta_tt"],
                           Yte_N=s["Yte_N"], Yte_R=s["Yte_R"], U_m=U_st[i], phi=phi_st[i], ca=phi_st[i] * U_st[i], work_share=w_share[i],
                           p03=s["p03"], Dm=s["Dm"], zn=zn, zt=zt))
    mass = sum(dk["mass"] + zt * bl["mass_blade"] for dk, bl in zip(disks, blades))
    J = sum(dk["J"] + zt * bl["J_blade"] for dk, bl in zip(disks, blades))
    x_tot = sum(o["x_ngv"]) + sum(o["x_rot"])
    twist_L = abs(blades[-1]["features"]["twist_in_deg"])
    d = np.array([float(int(p["cool"]) * 3 + (nst - 2)), math.degrees(math.atan(1 / phi)), U, math.log10(max(parts_total, 1)), twist_L])
    ref = reference(profile) if use_ref else dict(mass=mass, J=J)
    leave = FS.leaving_loss(phi_st[-1] * U_st[-1] / U, U, w_net / max(0.5, eta_model + shift))
    fmin = min_curve_factor()
    meta = dict(comp="turb2", profile=profile, cool=cool, nst=nst, n_cooled=ncool, route=route, eta=eta, eta_cyc=eta_cyc, eta_eq=eta_eq,
                eta_model=eta_model, ER_need=ER_need, ER_point=P["ER"], er_mode=er_mode, P_scale=o["s_P"], P_pump_kW=o["P_pump"] / 1e3,
                P_shaft_MW=o["P_shaft"] / 1e6, leaving_loss=leave, ca_exit=phi_st[-1] * U_st[-1], eff_cycle=eff_c,
                eff_cycle_uncooled_same_eta=eff_ref, corrections=corr,
                x_cool_total=x_tot, x_ngv=o["x_ngv"], x_rot=o["x_rot"], cool_resid=resid, T4_C=o["T4"] - 273.15, Wf=o["Wf"],
                mass_kg=mass, J_kgm2=J, parts=parts_total, parts_unique=parts_unique, ngv_vanes=nst * zn, stages=st_out, Dm=stages[0]["Dm"],
                Dtip=max(s["Dtip"] for s in stages), length_m=sum(s["bx_N"] + s["bx_R"] for s in stages) * 1.35,
                disk_field=disk_field, disk_cal=(("select_q%.2f" % SELECT_Q if DISK_MODE == "select" else "table") if ktab is not None
                                                 else "k_peak"), disk_mode=DISK_MODE, disk_verdict="ccx" if DISK_MODE == "select" else "fast",
                disk_rim=disk_rim, life_curve=life_curve, life_factor=LF, disk_life_margin=margin, phi=phi, U=U,
                ngv_limit=ngv_limit, T_ngv_allow_C=T_ngv_lim, T_ngv_sizing_C=T_ngv_size,
                dm_L=p["dm_L"], phi_L=p["phi_L"], ws_L=p["ws_L"], lm_cool=p["lm_cool"],
                life_extrap=[st["stage"] for st in st_out if st["life_extrap"]], life_ratio_min=float(min(life_ratio)),
                min_curve_factor=fmin, life_ok_min_curve=bool(min(life_ratio) * LF >= fmin),
                disk_rim_extrap=[st["stage"] for st in st_out if st["disk_rim_extrap"]],
                sig120_max=max(st["sig120_ratio"] for st in st_out), Mw3_tip_last=st_out[-1]["Mw3_tip"],
                novelty_vec=novelty_vector(p, d, nst, cool).tolist(), features=blades[-1]["features"])
    if cons:
        out = _infeasible("; ".join(c[0] for c in cons), BE._viol(cons), d, None, cool, nst, route, meta)
    else:
        f = 100 * eta - W_J * (J / ref["J"] - 1) - W_M * (mass / ref["mass"] - 1)
        out = dict(f=float(f), d=d, feasible=True, meta=meta)
    if want_geom:
        out["geom"] = dict(blades=blades, disks=disks, stages=stages)
    return out


def _infeasible(why, viol, d, p, cool, nst, route, meta=None):
    m = dict(why=why, viol=viol, comp="turb2", cool=cool, nst=nst, route=route)
    if meta:
        m.update(meta)
        m["why"], m["viol"] = why, viol
    return dict(f=-1000.0 - viol, d=np.asarray(d, float), feasible=False, meta=m)


def novelty_vector(p, d, nst, cool):
    """признаки новизны (max-min в class_order и в затравке). Ген lm_cool — только при охлаждаемых ступенях: у класса U он на
    оценку не действует, и элиты U, одинаковые физически, не должны быть «непохожими» по нему (ревью 04.12; до того — p['lm_cool']/2
    всегда; пометка — evo_turb_v2.CONFIG model.novelty, в config_hash)"""
    lm = p.get("lm_cool", 0.0) if min(N_COOLED[cool], nst) > 0 else 0.0
    return np.array([(d[1] - 50) / 20, (d[2] - 300) / 120, d[3] / 2.7, d[4] / 80, (nst - 2) / 2, COOL_NAMES.index(cool) / 2,
                     math.degrees(math.atan(4 * p["bow"])) / 45, (p["sweep"] + 15) / 30, p["tub_A"] / 0.05, (p["taper_L"] - 0.25) / 0.65,
                     p["fish"] / 0.5, (p["dm_L"] - 0.75) / 0.35, (p["phi_L"] - 0.40) / 0.70, (p["ws_L"] - 0.55) / 0.55,
                     lm / 2.0])


def baseline_genes(cool="U", nst=3):
    """облик frame3 в генах v2 (как blade_eval.baseline_genes('turb')): φ 0,5, U 420, 40/60 лопаток, сужение 0,6, без приёмов"""
    p = dict(cool=COOL_NAMES.index(cool), nst=nst, phi=0.5, U=420.0, zn=40, zt=60, taper=0.6, taper_L=0.6, hwall=0.0, cwall=2.0,
             tmax_c=0.20, vortex=-1.0, bow=0.0, lean=0.0, sweep=0.0, tub_A=0.0, tub_n=4, w1=1.0, w2=1.0, w3=1.0, w4=1.0, fish=0.0, route=1,
             dm_L=1.0, phi_L=0.5, ws_L=1.0, lm_cool=0.0)
    return encode(p)


def from_v1_genes(g1, cool="U", nst=3):
    """геном семейства v1 (blade_geom.GENES_TURB) → геном v2 (класс, число ступеней; сужение последней = общему)"""
    p1 = BG.decode("turb", np.asarray(g1, float))
    p = dict(p1, cool=COOL_NAMES.index(cool), nst=nst, taper_L=p1["taper"], cwall=max(1.5, p1["hwall"] or 2.0), dm_L=1.0,
             phi_L=p1["phi"], ws_L=1.0, lm_cool=0.0)
    p["hwall"] = p1["hwall"]
    return encode(p)


_REF = {}


def reference(profile="simple"):
    if profile not in _REF:
        r = evaluate(baseline_genes("U", 3), profile, use_ref=False)
        _REF[profile] = dict(mass=r["meta"]["mass_kg"], J=r["meta"]["J_kgm2"], eta=r["meta"].get("eta"), raw=r)
    return _REF[profile]


# =========================================================================== колесо ступени 2 с поправкой ×1,17


def eval_comp2k(x, want_geom=False, use_ref=True):
    """колесо ступени 2 (blade_eval.eval_comp) с загрузкой диска × K_COMP2 = 1,17 — наибольшее отношение CalculiX / быстрая
    оценка по элитам мини-прогона 15.11 (поправка до перекалибровки таблицы ступени 2, оценка). Нарушение пересчитывается
    по той же формуле, что blade_eval._viol: |u − 1|/1 + 1e-3"""
    r = BE.evaluate("comp2", x, want_geom=want_geom, use_ref=use_ref)
    m = r["meta"]
    u0 = float(m.get("u_disk", 0.0))
    u1 = K_COMP2 * u0
    m["u_disk_raw"] = u0
    m["u_disk"] = u1
    m["k_comp2"] = K_COMP2
    m["yr100_k"] = K_COMP2 * float(m.get("yr100", 0.0))
    m["yr120_k"] = K_COMP2 * float(m.get("yr120", 0.0))
    v_old = (u0 - 1 + 1e-3) if u0 > 1 else 0.0
    v_new = (u1 - 1 + 1e-3) if u1 > 1 else 0.0
    if r["feasible"] and u1 <= 1:
        return r
    why = m.get("why") or ""
    parts = [w for w in why.split("; ") if w and w != "загрузка диска"]
    if u1 > 1:
        parts.append("загрузка диска (×1,17)")
    viol = float(m.get("viol", 0.0) or 0.0) - v_old + v_new
    m["why"], m["viol"] = "; ".join(parts), viol
    return dict(r, f=-1000.0 - viol, feasible=False, meta=m)


DESC_T2 = dict(names=["класс·3 + (ступеней − 2)", "угол выхода ротора β3, град", "окружная скорость U, м/с", "lg число деталей ротора",
                      "закрутка входа последней ступени, град"],
               lo=[0.0, 50.0, 300.0, 0.0, 0.0], hi=[8.0, 70.0, 420.0, 2.7, 80.0])
