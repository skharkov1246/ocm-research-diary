#!/usr/bin/env python3
"""Стационарное поле температур диска осевой турбины: осесимметричная теплопроводность в CalculiX.

Зачем. Уровень 2 воронки (../../funnel/funnel_l2.py, v3.1) берёт поле «обод = T лопатки − 150 K, ступица на 200 K холоднее
обода» (оценка frame3). При этом поле диски силовых турбин (IN718) проходят ресурс 25 000 ч, изотермические (обод = ступица) - нет:
ресурс решает допущение о перепаде. Этот модуль перепад считает.

Модель (всё - оценка; источники и статусы - SOURCES, решения - DECISIONS):
  * сетка - та же, что у disk.py (disk.Profile, disk.build_mesh: CAX8, узлы и номера совпадают), материал - k(T) сплава
    (K_TABLES), *HEAT TRANSFER, STEADY STATE;
  * боковые грани - вынужденная конвекция в полости ротор - статор с радиальным истечением охлаждающего воздуха: местное число
    Нуссельта свободного диска Nu_r = 0,0197·(n + 2,6)^0,2·Pr^0,6·Re^0,8 (турбулентно; ламинарно Nu = 0,326·Re^0,5) по числу
    Рейнольдса относительного вращения (1 − K)·Re_r, K - закрутка ядра по закону Poncet et al. от местного коэффициента расхода
    Cqr = λ_T·x^−2,6/(2π), λ_T = Cw·Re_φ^−0,8; температура отсчёта - T0 ядра − (KΩr)²/(2cp) + Pr^(1/3)·((1 − K)Ωr)²/(2cp);
  * воздух подводится у ступицы (r_feed = max(отверстие, 0,2 R)) с температурой за компрессором уровня 1, без закрутки; по радиусу
    он греется трением о ротор (момент свободного диска C_M = 0,0729·Re^−0,2 на сторону, при λ_T > 0,219 - пропорционально λ_T)
    и теплом диска (баланс энергии по полосам граней, точное решение на полосе); статор адиабатный. Стороны диска считаются
    раздельно (грань F1 - сторона подвода охлаждения лопаток, F3 - другая): у ротора с охлаждением лопаток весь расход на ротор
    идёт по F1, по F3 - только продувка PURGE_DEFAULT/2 (DECISIONS d10);
  * обод - тепло от лопатки через замок (вставные лопатки) или сплошное кольцо (блиск): ребро длиной L = 0,03·Dm (как
    strength_l1.disc_axial: живой обод R = 0,5·(Dm − H) − 0,03·Dm), конец ребра - при температуре лопатки, боковые грани ребра
    охлаждаются воздухом полости у обода (две стороны со своими h и T_ref); граничное условие на ободе - теплоотдача H к T_eq
    (*FILM на грани F2). Модель обода без источника и решает ресурс сплошного диска, поэтому вердикт-кандидат - огибающая
    (DECISIONS d9): центральная оценка, «обод горячее» (ёлочный замок φ = 0,5; блиск - h боковых граней ребра × 0,5) и h × 0,5;
  * ступица без отверстия (вердикт уровня 2) и с отверстием 0,2 R (колонка bore): грань отверстия и грани при r < r_feed -
    адиабатные (цапфа, стяжка: нет стока тепла в вал - поле горячее).
Выход: поле T(r, z) на узлах сетки disk.py -> *TEMPERATURE механического расчёта (apply_field: обёртка disk.write_inp заменяет
блок *TEMPERATURE по полю case["T_field"]; disk.py не правится), перепад обод - ступица, средняя и наибольшая температура сечения.
Ворота теплового расчёта (quality.passed): внешние итерации сошлись, сохранение МКЭ (тепло обода = тепло граней по решению ccx)
и замыкание по воздуху (тепло, которое забрал воздух полос, = тепло граней по решению ccx) - оба < 1 %.

Запуск:
  python3 disc_thermal.py selfcheck [--out f.json]          аналитика (Бессель, ряд 2D, k(T)) - совпадение <= 1 %
  python3 disc_thermal.py probe [--workers 2] [--tmp DIR]   4 диска пробы v3.1 -> disc_thermal_results.json
  python3 disc_thermal.py run --cases <l2_cases> --top50 <отбор L1> --shards 10 --shard 0,2 --workers N --out DIR   (задача AWS)
  python3 disc_thermal.py merge --cases <l2_cases> --in DIR [DIR ...] --shards 10 --out f.json
  python3 disc_thermal.py make-jobs --cases <l2_cases> --top50 <отбор L1> --shards 10 --out jobs.json [--plan-check]

Подключение к funnel_l2 (funnel_l2.py этим модулем не правится; пример для управляющей сессии):
    sys.path.insert(0, os.path.join(GTU, "platform", "fea")); import disc_thermal as DT
    # prepare (без ccx, JSON): граничные условия теплового расчёта рядом с диском вердикта - огибающая d9 (три поля)
    for tag, spec in DT.thermal_specs_envelope(item["case"], v_l1, item["id"]).items():   # central, rimhi, hx05
        disks.append(dict(id=f"{item['id']}_th_{tag}", case=dict(item["case"], thermal=spec), sens="thermal", of=item["id"]))
    # run (с ccx): поле температур считается перед прочностью, дальше - как обычно
    case = DT.ensure_field(it["case"], workdir_th)                         # добавляет case["T_field"]; ворота - RuntimeError
    res = run_disk(case, workdir)                                          # funnel_l2.run_disk: disk.py + ресурс уровня 1
    # вердикт диска (d9): DT.robust({tag: dict(res_tag, pass=...)}) - проходит, только если прошли все три поля
    # подключение меняет sha256 funnel_l2.py - задание jobs_disc_thermal_l2v31.json после него пересобрать (make-jobs)
"""
import argparse
import copy
import datetime
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(os.path.dirname(HERE))
REPO = os.path.dirname(os.path.dirname(GTU))
FUNNEL = os.path.join(GTU, "funnel")
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import disk as DK                                    # noqa: E402

VERSION = "1.1"
P0 = 101325.0
R_AIR = 287.05
GAMMA_G = 1.33           # показатель адиабаты продуктов сгорания для отношения давлений ступени (оценка)
DP_COMB = 0.04           # потери полного давления в камере, как gtu_cycle.cycle(dp_comb=0.04)
L_ATT_DM = 0.03          # высота замка / Dm: strength_l1.disc_axial, R = 0.5·(Dm − H) − 0.03·Dm
PHI_FIRTREE = 0.35       # доля металла в сечении ёлочного замка × коэффициент контакта (оценка без источника: половина окружности -
#                          выступы диска, контакт по зубьям ~0,7); блиск - 1,0 (сплошное кольцо)
PHI_FIRTREE_HI = 0.5     # огибающая «обод горячее» для ёлочного замка: верх диапазона оценки 0,2-0,5 (DECISIONS d9)
RIM_SIDE_H_HI = 0.5      # огибающая «обод горячее» для блиска (φ = 1 - физический верх): h боковых граней ребра × 0,5 (d9)
H_ENV = 0.5              # огибающая по теплоотдаче граней: h × 0,5 (d9)
PURGE_DEFAULT = 0.005    # отбор на продувку полостей, если у варианта нет охлаждения ротора: 0,5 % G ядра (нижняя граница 0,5-1 %;
#                          меньший расход - горячее обод и ступица, ниже ресурс, перепад при этом больше - DECISIONS d2)
LEAK_NOPURGE = 0.001     # «малая утечка»: утечка через лабиринт 0,1 % G ядра на диск (обе стороны, оценка), Cw малый, подсоса газа
#                          в модели нет - это не граница (DECISIONS d1)
R_FEED = 0.20            # подвод воздуха у ступицы: радиус / R (сплошной диск; с отверстием - радиус отверстия)
NU_FD_T = 0.0197         # свободный диск, турбулентно: Nu_r = 0.0197·(n + 2.6)^0.2·Pr^0.6·Re_r^0.8 (SOURCES nu_fd)
NU_FD_N = 0.0            # показатель степени перепада T_w − T_∞ ∝ r^n (принято 0: изотермический диск; по полю n > 0 и h выше на
#                          ((n + 2,6)/2,6)^0,2 - n = 0 даёт меньшее h, горячее диск; n по полю - summary.n_fit)
NU_FD_L = 0.326          # свободный диск, ламинарно: Nu_r = 0.326·Re_r^0.5 (воздух, Pr 0.71)
RE_TRANS = 2.5e5         # переход к турбулентности на свободном диске (2-3·10^5)
CM_FD = 0.0729           # момент свободного диска на одну сторону: C_M = 0.0729·Re_φ^−0.2 (SOURCES cm_fd)
CW_FD = 0.219            # подсос свободного диска: Cw = 0.219·Re_φ^0.8, λ_T = 0.219 (SOURCES cw_fd)
PONCET = (5.9, 0.63, 5.0 / 7.0)   # K = 2·(0.63 + 5.9·Cqr)^(5/7) − 1, Cqr < 0 - истечение наружу (SOURCES poncet)
# область, где формулы ещё имеют опору (флаг вне её): свободный диск - турбулентно при любом Re_φ из диапазона; закон закрутки
# Poncet - Re_φ 10^6-4·10^6 (SOURCES poncet), проверяется, только если закрутка ядра K > 0 хоть на одной полосе
RANGE = dict(Re_phi=(2e5, 1e7), Re_phi_poncet=(1e6, 4e6), lam_T=(0.0, 1.0))
AIR_BAL_LIMIT = 1e-2     # ворота: |тепло воздуха полос − тепло граней по ccx| / тепло граней
FE_BAL_LIMIT = 1e-2      # ворота: |тепло обода − тепло граней| / max (сохранение МКЭ, соответствие граней)


def criteria():
    """критерии прохода - из funnel_l2 (PASS, SENS_BURST_TOL), а не копией; дополнительно equilibrium_ok (ворота disk.py) -
    строже вердикта funnel_l2, где его нет"""
    L2 = _funnel_l2()
    return dict(burst_120_min=float(L2.PASS["burst_120_min"]), life_h_min=float(L2.PASS["life_h_min"]),
                iso_burst_tol=float(L2.SENS_BURST_TOL), equilibrium_ok=True,
                basis="funnel_l2.PASS burst_120_min / life_h_min, funnel_l2.SENS_BURST_TOL (изотермический); equilibrium_ok - "
                      "дополнительно (ворота равновесия disk.py), в вердикте funnel_l2 его нет",
                life="life_local_h - Мизес в узле, кривая уровня 1 (funnel_l2.run_disk / creep_l1_nodes)")

# k(T), Вт/(м·К) от °C. Статус: «по выдержке поиска» - число из выдержки поисковой системы, документ в сессии не открывался
# (хосты сайтов из сессии закрыты). Строки с пометкой extrapolated - линейное продолжение последнего участка: ccx за краем
# таблицы берёт крайнее значение, а диски турбин горячее 700 °C. Из расходящихся выдержек взята большая: в пробе большая k
# (диск и ребро обода вместе) даёт горячее обод и ступицу и меньший ресурс, перепад при этом чаще больше (DECISIONS d4).
_K_IN718 = dict(
    T_C=[21.0, 100.0, 200.0, 300.0, 400.0, 500.0, 600.0, 700.0, 800.0, 900.0, 1000.0],
    k=[11.4, 12.6, 14.3, 15.9, 17.5, 19.0, 20.6, 22.2, 23.8, 25.4, 27.0],
    extrapolated_from_C=700.0,
    source="Haynes International, HAYNES 718 alloy (UNS N07718), таблица теплопроводности W/m-°C: RT 11,4; 100 °C 12,6; 200 14,3; "
           "300 15,9; 400 17,5; 500 19,0; 600 20,6; 700 22,2 - https://haynesintl.com/en/?p=1936",
    status="по выдержке поиска (04.12.2026); при 21 °C 11,4 совпадает с Special Metals INCONEL 718 (выдержка: 11,4 W/m-K, "
           "https://www.specialmetals.com/documents/technical-bulletins/inconel/inconel-alloy-718.pdf). Другая выдержка "
           "(ssmalloys.com, «приближённо»): 16,5 при 600 °C, 18,3 при 800 °C - на 20 % ниже; взята большая (консервативно). "
           "800-1000 °C - экстраполяция наклоном 1,6 Вт/(м·К) на 100 K")
K_TABLES = {
    "IN718": dict(_K_IN718, alloy="IN718"),
    "Haynes282": dict(
        alloy="Haynes282",
        T_C=[21.0, 93.3, 204.4, 426.7, 537.8, 700.0, 800.0, 900.0, 1000.0],
        # выше 537,8 °C - наклон последнего участка (21,3 − 19,0)/(537,8 − 426,7) = 0,0207 Вт/(м·К²): 24,7 / 26,7 / 28,8 / 30,9
        k=[10.4, 11.8, 14.3, 19.0, 21.3, 24.7, 26.7, 28.8, 30.9],
        extrapolated_from_C=537.8,
        source="Ulbrich, Haynes 282 wire datasheet: 72 / 82 / 99 / 132 / 148 Btu·in/(ft²·h·°F) при 70 / 200 / 400 / 800 / 1000 °F, "
               "пересчёт ×0,1442 (в выдержке рядом стоят 10,3 / 12,0 / 14,1 / 18,5 / 22,6 W/m-°C с неверными °C) - "
               "https://www.ulbrich.com/uploads/data-sheets/Haynes®-282®-Wire-Alloy-282-Wire-UNS-N7208.pdf",
        status="по выдержке поиска (04.12.2026); при 21 °C 10,3 W/m-°C подтверждено второй выдержкой (Combined Metals); выше 538 °C - "
               "линейная экстраполяция наклоном последнего участка 0,0207 Вт/(м·К) на K (в v1.0 таблица шла ниже этого правила - "
               "исправлено в v1.1)"),
    # литые сплавы без своей таблицы: таблица IN718 (суррогат); при 20 °C IN-713C - 11 Вт/(м·°C) по выдержке TotalMateria
    # (https://www.totalmateria.com/en-us/material/3247510, без температуры) против 11,4 у IN718 - 4 %
    "IN713C": dict(_K_IN718, alloy="IN713C", surrogate="IN718",
                   status_alloy="таблицы IN-713C от температуры в сессии нет (Krajewski 2014 - только графики, по выдержке поиска); "
                                "при 20 °C - 11 Вт/(м·°C), TotalMateria (выдержка) против 11,4 у IN718; принята таблица IN718"),
    "K418": dict(_K_IN718, alloy="K418", surrogate="IN718",
                 status_alloy="K418 - близкий аналог IN713C (make_model); своей таблицы нет - таблица IN718 (как IN713C)"),
    "CM247LC": dict(_K_IN718, alloy="CM247LC", surrogate="IN718",
                    status_alloy="чисел в сессии нет (выдержки называют только базу NIMS https://www.ostec.or.jp/nmc/ndb/cgi-bin/NI/NK1.htm "
                                 "и TotalMateria без значений) - таблица IN718"),
}

SOURCES = dict(
    nu_fd=dict(what="местное Nu турбулентного свободного диска 0,0197·(n+2,6)^0,2·Pr^0,6·Re_r^0,8 (Dorfman; Owen J.M., Rogers R.H., "
                    "Flow and Heat Transfer in Rotating-Disc Systems, Vol. 1: Rotor-Stator Systems, 1989; Childs P.R.N., Rotating "
                    "Flow, 2011)",
               status="по памяти, книги не открывались; сверка двумя способами: при n = 0, Pr = 0,71 формула даёт 0,0194·Re^0,8, "
                      "выдержка поиска (Univ. of Naples, https://core.ac.uk/download/193467778.pdf) - Nu ≈ 0,0193·Re^0,8 по аналогии "
                      "Рейнольдса и трению Theodorsen & Regier",
               range="турбулентно, Re_r > 2,5·10^5 (ниже - ламинарно 0,326·Re^0,5), Pr ≈ 0,7; для диска в полости - по Re "
                     "относительного вращения (1 − K)·Re_r (оценка: усиления теплоотдачи сквозным потоком нет - h ниже). Переход "
                     "свободного диска (2,5·10^5) в полости со сквозным потоком не проверен: ламинарные полосы - флагом с их долей "
                     "(силовые турбины: 23-47 % активных полос, переход при x = 0,38-0,57; принудительно турбулентно - ступица "
                     "r01 pt с отверстием холоднее на 4 K, ревью 04.12.2026). n = 0 (NU_FD_N): по полю с продувкой n = 0,2-0,7 "
                     "(силовые турбины) и 1,1-1,5 (газогенератор) - h по полю выше на 1-9 %, принятое h ниже, диск горячее; у "
                     "малой утечки n от −0,3 до 0,15 - h по полю от −2 до +1 % (n по полю - summary.n_fit_F1/F3)"),
    cw_fd=dict(what="подсос свободного диска Cw = 0,219·Re_φ^0,8 (профиль 1/7, von Kármán 1921); λ_T = Cw·Re_φ^−0,8",
               status="по выдержке поиска: https://core.ac.uk/download/357525203.pdf (статья о вращающихся полостях); "
                      "thermopedia https://thermopedia.com/content/1101/ - λ_T ≈ 0,22 соответствует подсосу свободного диска"),
    cm_fd=dict(what="момент свободного диска на одну сторону C_M = 0,0729·Re_φ^−0,2 (Owen & Rogers 1989)",
               status="по памяти; выдержка thermopedia (https://thermopedia.com/content/1101/): при λ_T = 0,22 C_M равен моменту "
                      "свободного диска, при λ_T = 0 - около половины. Принято: C_M свободного диска при λ_T <= 0,219 (верхняя "
                      "оценка трения при малом расходе: в колонке «малая утечка» ядро закручено K ≈ 0,4, и трение там завышено - "
                      "C_M × 0,5 даёт обод r01 turb на 19 K холоднее; флаг в итоге) и × λ_T/0,219 выше - оценка без источника "
                      "(раскрутка сквозного потока; множитель до 4,3 на 97 дисках)"),
    poncet=dict(what="закрутка ядра полости ротор - статор с расходом K = 2·(5,9·Cqr + 0,63)^(5/7) − 1, Cqr = Q·Re_r^(1/5)/(2πΩr³) "
                     "< 0 при истечении наружу (Poncet S., Chauve M.-P., Schiestel R., Phys. Fluids 17, 075110, 2005)",
                status="определение Cqr - по выдержке поиска (Debuchy et al., Mechanics & Industry 2015, doi 10.1051/meca/2015022); "
                       "коэффициенты 5,9; 0,63; 5/7 - по памяти, поиском не подтверждены; при Cqr = 0 закон даёт K = 0,437 - близко к "
                       "0,426 Batchelor-ядра (Daily & Nece); K = 0 при λ_T·x^−2,6 = 0,267 - близко к подсосу свободного диска 0,219",
                range="турбулентный режим Бэтчелора, малый зазор G = s/b ~ 0,02-0,1, Re_φ ~ 10^6-4·10^6 (по памяти); вне - флаг "
                      "(RANGE Re_phi_poncet, проверяется при K > 0). Зазор G на уровне 2 не задан (статора в модели нет): режим "
                      "Бэтчелора принят, флаг при K > 0. Газогенератор: Re_φ 3,8-8,0·10^6, у 43 из 47 дисков выше 4·10^6"),
    air=dict(what="воздух: μ и k - Сазерленд (μ0 = 1,716·10^−5, S = 110,4 K; k0 = 0,0241, S = 194 K; White F.M., Viscous Fluid Flow), "
                  "cp - полином, подогнанный к Cantera 3.2.0 air.yaml (250-1200 K, 0,2 %)",
             status="сверено с Cantera 3.2.0 (air.yaml, смешанный перенос): μ ниже на 1-4,5 %, k - от −7 до +2,5 % в 250-1200 K "
                    "(тест test_air_props_vs_cantera)"),
    recovery=dict(what="коэффициент восстановления турбулентного пограничного слоя Pr^(1/3) (общепринятое, по памяти)"),
    attachment=dict(what="обод: ребро замка длиной 0,03·Dm (strength_l1.disc_axial), доля металла × контакт PHI_FIRTREE = 0,35 "
                         "для вставных лопаток (IN718, диски силовых турбин), 1,0 для блиска (сплав диска = сплав колеса концепции), "
                         "конец ребра - при T лопатки уровня 1 (относительная температура торможения на входе ротора, у охлаждаемых "
                         "минус DT_COOL - funnel_l1.strength)",
                    status="оценка без источника, решает ресурс сплошного диска: теплопроводности ёлочного замка и контактной "
                           "проводимости в сессии нет; ресурс сплошного диска ограничен у обода, и φ 0,5 или h × 0,5 переводят обод "
                           "выше допущения T лопатки − 150 K. Поэтому вердикт-кандидат - огибающая (DECISIONS d9): ёлочный замок "
                           "φ = 0,5, блиск - h боковых граней ребра × 0,5, и h × 0,5 для всех граней; подсоса газа к ободу "
                           "в модели нет (в пробе - чувствительность ingress_50)"),
    cavity=dict(what="давление в полости - полное давление за 1-й ступенью турбины (нижняя граница: за сопловым аппаратом "
                     "статическое давление выше; меньшее давление - меньше теплоотдача - консервативно): p3 = π·p0, p41 = 0,96·p3, "
                     "отношение давлений ступени (T01/T03)^(γ/((γ−1)·η_p)), γ = 1,33",
                status="оценка; проверка цепочки - давление за силовой турбиной против 1,02·p0 (поле p_exit_check)"),
    cool_air=dict(what="расход охлаждения ротора по классу варианта: make_model.COOL_AIR[cool][1] (K - 5,5 %, P печатное колесо - "
                       "3 %), make_model.rotor_cooled. Ротор с охлаждением лопаток: весь этот расход - по грани F1 (сторона "
                       "подвода к корням лопаток), по F3 - продувка PURGE_DEFAULT/2 (DECISIONS d10; в v1.0 весь расход делился "
                       "поровну на обе грани - в сторону холодного диска: обод r01 turb 594 °C против 624 °C при 0,25 % на грань). "
                       "У остальных и у силовой турбины - PURGE_DEFAULT 0,5 % G ядра поровну на две грани",
                  status="make_model (оценка уровня 0-1); сторона подвода - условно F1 (профиль симметричен)"),
    t_cool=dict(what="температура воздуха - за последней ступенью компрессора уровня 1 (strength.comp[].T_out_C, наибольшая), без "
                     "закрутки на входе в полость (без предварительной закрутки - горячее)", status="точка уровня 1; "
                     "чувствительность tcool_stage1 в пробе - отбор за 1-й ступенью (наименьшая T_out_C; давление отбора против "
                     "давления полости не проверено)"),
)

DECISIONS = [
    dict(id="d1", what="поле с продувкой - основа вердикта-кандидата (через огибающую d9); «малая утечка без подсоса газа» "
                       "(0,1 % G) - оценка, не граница и не вердикт",
         why="диск турбины без продувки полостей не проектируют (горячий газ подсасывается в полость); подсоса газа в модели нет, "
             "а трение в этой колонке завышено (ядро закручено, момент - свободного диска), поэтому граничной она не является",
         status="рекомендуемое, принято за владельца (недоступен) 04.12.2026; подтверждение - окном"),
    dict(id="d2", what=f"у варианта без охлаждения ротора (и у силовой турбины) - отбор {PURGE_DEFAULT:.1%} G ядра за компрессором",
         why="нижняя граница 0,5-1 % из постановки. Проба v1.1: меньший расход (малая утечка) - обод горячее на 38-88 K, ступица на "
             "20-39 K, ресурс сплошного диска ниже на всех 4 дисках, перепад обод - ступица при этом больше (на 4-54 K); удвоенный "
             "расход - обод холоднее на 5-7 K. Нижняя граница расхода - в сторону меньшего ресурса, а не меньшего перепада",
         status="рекомендуемое, с пометкой purge_default в итоге"),
    dict(id="d3", what="воздух берётся за последней ступенью компрессора (наибольшая T), без предварительной закрутки; статор, "
                       "грань отверстия и грани под цапфой (r < r_feed) - адиабатные",
         why="каждое - в сторону более горячего диска. Следствие: в этой модели ступица не может быть холоднее воздуха за "
             "компрессором. У 22 из 50 дисков силовых турбин v3.1 допущение 200 K ставит ступицу ниже этой температуры (до 90 K): "
             "с моделью это совместимо только при более холодном источнике (промежуточный отбор) или стоке тепла в вал, которых в "
             "ней нет. Чувствительность tcool_stage1 (воздух за 1-й ступенью) в пробе: ступица 197-222 °C, отверстие силовой "
             "турбины проходит - отказ отверстия зависит от этого выбора",
         status="рекомендуемое"),
    dict(id="d4", what="k(T) литых сплавов без своей таблицы (CM247LC, K418/IN713C) - таблица IN718 (Haynes, большая из выдержек)",
         why="проба v1.1: k × 1,2 для диска и ребра обода вместе (один сплав) - обод горячее на 9-11 K, ступица на 3-12 K, ресурс "
             "сплошного диска ниже на всех 4 дисках, перепад больше на 3 из 4. k × 1,2 только для диска - обратное: обод холоднее на "
             "5-8 K, перепад меньше, ресурс выше; ребро перевешивает. Большая таблица - в сторону меньшего ресурса через тепло обода, "
             "а не через выравнивание поля",
         status="рекомендуемое; чувствительности k_x1.2 (диск и ребро) и k_disc_x1.2 (только диск) в пробе"),
    dict(id="d5", what="конец ребра обода - при T лопатки уровня 1 (верхняя оценка платформы)",
         why="консервативно: платформа охлаждается снизу продувкой, её температура ниже", status="рекомендуемое"),
    dict(id="d6", what="в задание AWS - только 97 дисков осевых ступеней вердикта (turb_disc, pt_disc) и их варианты с отверстием; "
                       "колёса компрессоров и радиальных турбин - нет",
         why="допущение 200 K - только у дисков осевых ступеней; у колёс поле уровня 1 другого происхождения (T входа - T выхода "
             "ступени, T обода − 240 K) и полость другая", status="рекомендуемое"),
    dict(id="d7", what="радиальная ступень газогенератора без T01/T03 - отношение давлений ступени из ER одномерной модели",
         why="сходится с ходом назад от выхлопа (1,02·p0 через ступени силовой турбины) в пределах 0,15-5 % на трёх радиальных "
             "вариантах; основание - cavity_pressures()['hp_ratio_basis']", status="рекомендуемое"),
    dict(id="d8", what="время машины в задании AWS: max(волны по 64 диска × время диска, диски машины × процессорное время Python "
                       "диска) × запас - Python всех потоков машины идёт под одним GIL",
         why="проба пишет seconds_base (стена) и cpu_py_s (thread_time) каждого диска; без GIL-слагаемого оценка занижена "
             "примерно вдвое (ревью 04.12.2026)", status="рекомендуемое"),
    dict(id="d9", what="вердикт-кандидат - огибающая с продувкой: диск проходит, только если проходит центральная оценка, «обод "
                       f"горячее» (ёлочный замок φ = {PHI_FIRTREE_HI}; блиск - h боковых граней ребра × {RIM_SIDE_H_HI}) и h × "
                       f"{H_ENV} для всех граней; ресурс и запас - наименьшие из трёх",
         why="модель обода (ребро замка φ = 0,35) без источника и решает ресурс сплошного диска: ресурс ограничен у обода, а φ 0,5 "
             "и h × 0,5 переводят обод выше допущения T лопатки − 150 K (проба v1.1: центральная оценка на 2-22 K ниже допущения, "
             "огибающая - на 5-31 K выше). Центральная оценка выдаётся рядом",
         status="рекомендуемое (консервативное), принято за владельца 04.12.2026; подтверждение - окном"),
    dict(id="d10", what="ротор с охлаждением лопаток (класс K, P при охлаждаемом колесе): весь расход охлаждения ротора - по грани "
                        "F1, по грани F3 - продувка PURGE_DEFAULT/2; стороны считаются раздельно (свои марши воздуха и плёнки)",
         why="воздух охлаждения лопаток идёт к корням по одной стороне (или через расточку), другая видит только продувку; в v1.0 "
             "весь расход шёл поровну на обе грани - в сторону холодного диска. Симметричное деление - оптимистичная граница "
             "(чувствительность flow_sym в пробе: обод на 12-13 K холоднее)",
         status="рекомендуемое (консервативное), принято за владельца 04.12.2026"),
    dict(id="d11", what="трение в колонке «малая утечка» - момент свободного диска без поправки на закрутку ядра, с флагом "
                        "«завышено»", why="в сторону горячего диска; поправки с источником в сессии нет (C_M × 0,5 - "
                        "чувствительность cm_x0.5 в пробе)", status="рекомендуемое"),
]

# ============================================================================ материалы и воздух


def conductivity_rows(alloy, k_mult=1.0):
    """[(T_C, k)] для *CONDUCTIVITY и метаданные таблицы. Неизвестный сплав - таблица IN718 с флагом"""
    t = K_TABLES.get(alloy)
    flag = None
    if t is None:
        t, flag = K_TABLES["IN718"], f"сплав {alloy!r}: своей таблицы k(T) нет - таблица IN718"
    rows = [(T, k * k_mult) for T, k in zip(t["T_C"], t["k"])]
    meta = dict(alloy=alloy, table=t.get("surrogate") or t["alloy"], source=t["source"], status=t["status"],
                status_alloy=t.get("status_alloy"), extrapolated_from_C=t.get("extrapolated_from_C"), k_mult=k_mult, flag=flag)
    return rows, meta


def k_of_T(rows, T_C):
    xs, ys = zip(*rows)
    return float(np.interp(T_C, xs, ys))


def cp_air(T_K):
    x = (T_K - 600.0) / 1000.0
    return float(np.polyval([-250.8438399, 124.60800888, 218.01101131, 1050.52994215], x))


def air(T_K, p_Pa):
    """свойства сухого воздуха: ρ (идеальный газ), μ и k (Сазерленд, White), cp (полином по Cantera), Pr"""
    mu = 1.716e-5 * (T_K / 273.15) ** 1.5 * (273.15 + 110.4) / (T_K + 110.4)
    k = 0.0241 * (T_K / 273.15) ** 1.5 * (273.15 + 194.0) / (T_K + 194.0)
    cp = cp_air(T_K)
    return dict(rho=p_Pa / (R_AIR * T_K), mu=mu, k=k, cp=cp, Pr=mu * cp / k)


# ============================================================================ корреляции полости


def core_swirl(lam_T, x):
    """закрутка ядра K = V_θ/(Ωr) при местном Cqr = −λ_T·x^−2,6/(2π) (истечение наружу) по закону Poncet; 0 - область источника"""
    a5, a0, ex = PONCET
    cqr = -lam_T * max(x, 1e-6) ** -2.6 / (2 * math.pi)
    a = a0 + a5 * cqr
    if a <= 0.5 ** (1.0 / ex):
        return 0.0
    return max(0.0, 2.0 * a ** ex - 1.0)


def nu_rotor(Re_eff, Pr):
    """местное Nu ротора: свободный диск по числу Рейнольдса относительного вращения"""
    if Re_eff < RE_TRANS:
        return NU_FD_L * max(Re_eff, 0.0) ** 0.5
    return NU_FD_T * (NU_FD_N + 2.6) ** 0.2 * Pr ** 0.6 * Re_eff ** 0.8


def moment_fd(r, rho, mu, Om):
    """момент трения свободного диска радиуса r, одна сторона, турбулентно (C_M = 0,0729·Re^−0,2)"""
    if r <= 0:
        return 0.0
    Re = rho * Om * r * r / mu
    return 0.5 * CM_FD * Re ** -0.2 * rho * Om * Om * r ** 5


# ============================================================================ сетка: грани и интегралы

_G3 = (-math.sqrt(0.6), 0.0, math.sqrt(0.6))
_W3 = (5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0)


def _edge_integrals(xy, T=None):
    """квадратичная кромка (3 узла: конец, середина, конец): площадь поверхности вращения ∫2πr ds и ∫T·2πr ds"""
    xy = np.asarray(xy, float)
    A = I = 0.0
    for s, w in zip(_G3, _W3):
        N = np.array([0.5 * s * (s - 1), 1 - s * s, 0.5 * s * (s + 1)])
        dN = np.array([s - 0.5, -2 * s, s + 0.5])
        r = N @ xy[:, 0]
        ds = math.hypot(dN @ xy[:, 0], dN @ xy[:, 1])
        dA = 2 * math.pi * r * ds * w
        A += dA
        if T is not None:
            I += (N @ np.asarray(T, float)) * dA
    return A, I


def _mesh(case):
    prof = DK.Profile(case["profile"], case.get("profile_interp", "linear"))
    m = case.get("mesh", {})
    mesh = DK.build_mesh(prof, int(m.get("nr", 60)), int(m.get("nz", 8)))
    return prof, mesh


def _faces(mesh):
    """геометрия граней: по столбцу c - нижняя (F1 элемента je = 0) и верхняя (F3 элемента je = nz − 1) кромки, обод (F2 столбца
    NR − 1 по всем je), отверстие (F4 столбца 0)"""
    nodes, NR, nz, nid = mesh["nodes"], mesh["NR"], mesh["nz"], mesh["nid"]
    xy = lambda n: (nodes[n][0], nodes[n][1])  # noqa: E731
    cols = []
    for c in range(NR):
        bot = [nid(2 * c + d, 0) for d in range(3)]
        top = [nid(2 * c + d, 2 * nz) for d in range(3)]
        cols.append(dict(c=c, r0=nodes[bot[0]][0], rm=nodes[bot[1]][0], r1=nodes[bot[2]][0], bot=bot, top=top,
                         e_bot=c * nz + 1, e_top=c * nz + nz,
                         A_bot=_edge_integrals([xy(n) for n in bot])[0], A_top=_edge_integrals([xy(n) for n in top])[0]))
    rim = []
    for je in range(nz):
        nn = [nid(2 * NR, 2 * je + d) for d in range(3)]
        rim.append(dict(e=(NR - 1) * nz + je + 1, nodes=nn, A=_edge_integrals([xy(n) for n in nn])[0]))
    return cols, rim


# ============================================================================ тепловой расчёт ccx


def _ccx_env():
    return dict(os.environ, OMP_NUM_THREADS="1", CCX_NPROC_EQUATION_SOLVER="1", CCX_NPROC_RESULTS="1",
                CCX_NPROC_STIFFNESS="1", NUMBER_OF_PROCESSORS="1")


def write_heat_inp(path, mesh, krows, films, rim_film, T_init, dirichlet=None):
    """вход *HEAT TRANSFER, STEADY STATE на сетке disk.py. films - [(eid, 'F1'|'F3', T_sink, h)], rim_film - (T_eq, H) или None,
    dirichlet - {nid: T} (самопроверка)"""
    nodes, elems = mesh["nodes"], mesh["elems"]
    L = ["*HEADING", "disc_thermal.py", "*NODE"]
    for k in sorted(nodes):
        L.append(f"{k}, {nodes[k][0]:.9e}, {nodes[k][1]:.9e}")
    L.append("*ELEMENT, TYPE=CAX8, ELSET=EALL")
    for eid, conn, _ in elems:
        L.append(f"{eid}, " + ", ".join(str(n) for n in conn))
    ids = sorted(nodes)
    L.append("*NSET, NSET=NALL")
    for i in range(0, len(ids), 16):
        L.append(", ".join(str(n) for n in ids[i:i + 16]) + ",")
    L.append("*MATERIAL, NAME=M1\n*CONDUCTIVITY")
    L.extend(f"{k:.6g}, {T:.6g}" for T, k in krows)
    L.append("*DENSITY\n8000.\n*SPECIFIC HEAT\n500.")     # для стационарного счёта не нужны; ccx их принимает
    L.append("*SOLID SECTION, ELSET=EALL, MATERIAL=M1")
    L.append(f"*INITIAL CONDITIONS, TYPE=TEMPERATURE\nNALL, {T_init:.4f}")
    L.append("*STEP, INC=100\n*HEAT TRANSFER, STEADY STATE\n1., 1.")
    if dirichlet:
        L.append("*BOUNDARY")
        L.extend(f"{n}, 11, 11, {T:.6f}" for n, T in sorted(dirichlet.items()))
    if films or rim_film:
        L.append("*FILM")
        L.extend(f"{e}, {f}, {Ts:.6f}, {h:.6e}" for e, f, Ts, h in films)
        if rim_film:
            T_eq, H = rim_film
            NR, nz = mesh["NR"], mesh["nz"]
            L.extend(f"{(NR - 1) * nz + je + 1}, F2, {T_eq:.6f}, {H:.6e}" for je in range(nz))
    L.append("*NODE FILE\nNT\n*END STEP")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")


def run_heat(workdir, job="heat", timeout_s=600):
    pr = subprocess.run([DK.ccx_path(), "-i", job], cwd=workdir, capture_output=True, text=True, timeout=timeout_s,
                        env=_ccx_env())
    log = pr.stdout + pr.stderr
    with open(os.path.join(workdir, job + ".log"), "w", encoding="utf-8") as f:
        f.write(log)
    frd = os.path.join(workdir, job + ".frd")
    if pr.returncode != 0 or "*ERROR" in log or not os.path.exists(frd):
        raise RuntimeError(f"ccx (тепло) завершился с ошибкой (код {pr.returncode}); журнал: {workdir}/{job}.log")
    nt = DK.parse_frd(frd).get("NDTEMP")
    if not nt:
        raise RuntimeError(f"в {frd} нет NDTEMP")
    return {k: v[0] for k, v in nt.items()}


def march_air(bc, cols_act, Tw, Om, b, side=None):
    """баланс энергии воздуха одной стороны (side - 'F1' нижняя грань, 'F3' верхняя, None - средняя площадь) по полосам граней
    (столбцам сетки) от r_feed к ободу.
    На полосе (постоянные h, Δ, S): m·cp·dT0/ds = S − h·A·(T0 + Δ − Tw) - точное экспоненциальное решение; температура отсчёта
    плёнки полосы - средняя по полосе T0 + Δ, поэтому тепло полосы h·A·(Tw − T_ref) совпадает с приростом энтальпии воздуха
    минус трение (проверка баланса - в solve). Tw - средняя температура грани полосы, °C. Возврат - список полос"""
    m, p = float(bc["m_face_kg_s"]), float(bc["p_cav_Pa"])
    T0 = float(bc["T_cool_C"]) + 273.15
    a_in = air(T0, p)
    Re_phi = a_in["rho"] * Om * b * b / a_in["mu"]
    Cw = m / (a_in["mu"] * b)
    lam = Cw * Re_phi ** -0.8
    f_tf = max(1.0, lam / CW_FD)
    out = []
    for col in cols_act:
        a = air(T0, p)
        rm = col["rm"]
        K = core_swirl(lam, rm / b)
        Re_r = a["rho"] * Om * rm * rm / a["mu"]
        Re_eff = (1.0 - K) * Re_r
        h = nu_rotor(Re_eff, a["Pr"]) * a["k"] / rm * float(bc.get("h_mult", 1.0))
        rf = a["Pr"] ** (1.0 / 3.0)
        dlt = (-(K * Om * rm) ** 2 + rf * ((1.0 - K) * Om * rm) ** 2) / (2.0 * a["cp"])
        S = (Om * (moment_fd(col["r1"], a["rho"], a["mu"], Om) - moment_fd(col["r0"], a["rho"], a["mu"], Om)) * f_tf
             * float(bc.get("cm_mult", 1.0)) if bc.get("windage", True) else 0.0)
        A = col["A_bot"] if side == "F1" else col["A_top"] if side == "F3" else 0.5 * (col["A_bot"] + col["A_top"])
        hA = max(h * A, 1e-12)
        tau = hA / (m * a["cp"])
        Tw_K = Tw[col["c"]] + 273.15
        T_inf = Tw_K - dlt + S / hA
        e = math.exp(-min(tau, 700.0))
        T_out = T_inf + (T0 - T_inf) * e
        T_mean = T_inf + (T0 - T_inf) * ((1.0 - e) / tau if tau > 1e-9 else 1.0 - 0.5 * tau)
        out.append(dict(c=col["c"], r_mm=rm * 1e3, K=K, Re_r=Re_r, Re_eff=Re_eff, laminar=bool(Re_eff < RE_TRANS), h=h, Pr=a["Pr"],
                        dlt=dlt, S_W=S, A=A,
                        T0_in_C=T0 - 273.15, T0_out_C=T_out - 273.15, T_ref_C=T_mean + dlt - 273.15,
                        q_disc_to_air_W=hA * (Tw_K - T_mean - dlt)))
        T0 = T_out
    # конец области источника (K = 0): λ_T·x^−2,6 = 0,267 по закону закрутки
    x_e = min(1.0, (lam / 0.267) ** (1.0 / 2.6)) if lam > 0 else 0.0
    return out, dict(Re_phi=Re_phi, Cw=Cw, lam_T=lam, windage_factor=f_tf, rho_in=a_in["rho"], mu_in=a_in["mu"], x_source_end=x_e)


def rim_fin(bc, sides, krows, T_rim_guess):
    """обод: ребро замка (длина L, доля металла φ, толщина - толщина обода), конец ребра - при T платформы, две боковые грани -
    теплоотдача h_i полосы у обода своей стороны к её T_ref,i (sides - [(h, T_ref), ...] или одна полоса-словарь). Робен на ободе:
    q = H·(T_eq − T_обода), H = kφ·m·cth(mL), T_eq = T_∞ + (T_p − T_∞)/ch(mL), m = sqrt((h_1 + h_2)/(kφ·t)),
    T_∞ = (h_1·T_ref,1 + h_2·T_ref,2)/(h_1 + h_2). k - при средней температуре ребра; krows - таблица сплава без k_mult диска,
    множитель ребра - k_fin_mult. rim_side_h_mult - h боковых граней ребра (огибающая блиска d9), rim_side_ingress - доля подмеса
    газа к T_ref боковых граней (T_∞ -> T_∞ + f·(T_p − T_∞), чувствительность ingress_50, оценка без источника)"""
    T_p, L, phi, t = float(bc["T_platform_C"]), float(bc["L_att_m"]), float(bc["phi_att"]), float(bc["t_att_m"])
    if isinstance(sides, dict):
        sides = [(sides["h"], sides["T_ref_C"])] * 2
    kf = k_of_T(krows, 0.5 * (T_rim_guess + T_p)) * phi * float(bc.get("k_fin_mult", 1.0))
    hm = float(bc.get("rim_side_h_mult", 1.0))
    hs = [hm * float(h) for h, _ in sides]
    h_sum = sum(hs)
    Tr = sum(h * float(T) for h, (_, T) in zip(hs, sides)) / h_sum
    f_ing = float(bc.get("rim_side_ingress", 0.0))
    Tr = Tr + f_ing * (T_p - Tr)
    mf = math.sqrt(h_sum / (kf * t))
    mL = mf * L
    if mL < 1e-6:
        H, T_eq = kf / L, T_p
    else:
        H = kf * mf / math.tanh(mL)
        T_eq = Tr + (T_p - Tr) / math.cosh(mL)
    return dict(H=H, T_eq_C=T_eq, mL=mL, k_eff=kf, h_side=[round(h, 4) for h in hs], T_ref_side_C=Tr, T_platform_C=T_p, L_m=L,
                phi=phi, t_m=t, rim_side_h_mult=hm, rim_side_ingress=f_ing)


def _section_stats(mesh, NT):
    """средняя по площади меридионального сечения (как disk.py T_mean_C) и по объёму температура, наибольшая и наименьшая"""
    nodes, elems = mesh["nodes"], mesh["elems"]
    A = IT = V = IV = 0.0
    for eid, conn, col in elems:
        xy = np.array([[nodes[n][0], nodes[n][1]] for n in conn])
        Tn = np.array([NT[n] for n in conn])
        for jq in range(3):
            for iq in range(3):
                N, dxi, deta = DK.shape8(_G3[iq], _G3[jq])
                J = np.array([[dxi @ xy[:, 0], dxi @ xy[:, 1]], [deta @ xy[:, 0], deta @ xy[:, 1]]])
                dA = _W3[iq] * _W3[jq] * abs(np.linalg.det(J))
                r = float(N @ xy[:, 0])
                T = float(N @ Tn)
                A += dA
                IT += T * dA
                V += 2 * math.pi * r * dA
                IV += T * 2 * math.pi * r * dA
    vals = list(NT.values())
    return dict(T_mean_area_C=IT / A, T_mean_volume_C=IV / V, T_max_C=max(vals), T_min_C=min(vals))


def field_grid(mesh, NT):
    """поле на структурированной решётке узлов disk.py: r (2·NR + 1), ζ = (z − zc)/t от −0,5 до 0,5 (2·nz + 1), T[i][j];
    центры элементов (узлов в CAX8 нет) - среднее четырёх соседних срединных узлов (только для интерполяции)"""
    NR, nz, nid, nodes = mesh["NR"], mesh["nz"], mesh["nid"], mesh["nodes"]
    ni, nj = 2 * NR + 1, 2 * nz + 1
    G = [[None] * nj for _ in range(ni)]
    for i in range(ni):
        for j in range(nj):
            if not (i % 2 and j % 2):
                G[i][j] = NT[nid(i, j)]
    for i in range(1, ni, 2):
        for j in range(1, nj, 2):
            G[i][j] = 0.25 * (G[i - 1][j] + G[i + 1][j] + G[i][j - 1] + G[i][j + 1])
    r = [nodes[nid(i, 0)][0] for i in range(ni)]
    return dict(nr=NR, nz=nz, r=r, zeta=[j / (2 * nz) - 0.5 for j in range(nj)], T=[[round(x, 4) for x in row] for row in G])


def side_flows(bc):
    """расход воздуха граней F1 и F3, кг/с: m_face_F1_kg_s и m_face_F3_kg_s (раздельно, d10) или общий m_face_kg_s; × flow_mult"""
    m = bc.get("m_face_kg_s")
    m1, m3 = bc.get("m_face_F1_kg_s", m), bc.get("m_face_F3_kg_s", m)
    if m1 is None or m3 is None:
        raise KeyError("нет расхода воздуха граней: m_face_kg_s или m_face_F1_kg_s и m_face_F3_kg_s")
    f = float(bc.get("flow_mult", 1.0))
    return f * float(m1), f * float(m3)


def _n_fit(bands, Tw):
    """показатель n в T_w − T_ref ∝ r^n по полосам (МНК в логарифмах, только полосы с T_w − T_ref > 1 K)"""
    xs = [(math.log(bd["r_mm"]), math.log(Tw[bd["c"]] - bd["T_ref_C"])) for bd in bands if Tw[bd["c"]] - bd["T_ref_C"] > 1.0]
    if len(xs) < 3:
        return None
    x, y = np.array(xs).T
    return float(np.polyfit(x, y, 1)[0])


SIDES = (("F1", "bot", "e_bot"), ("F3", "top", "e_top"))


def solve(case, bc, workdir=None, keep=False, tol_K=0.1, max_it=30, relax=0.7):
    """поле температур диска. case - вход disk.py (профиль, сетка, материал), bc - граничные условия (bc_from_variant или своё):
    alloy, rpm, T_cool_C, p_cav_Pa, m_face_kg_s (или m_face_F1_kg_s и m_face_F3_kg_s), r_feed_m, T_platform_C, L_att_m, phi_att,
    t_att_m [, h_mult, k_mult (диск), k_fin_mult (ребро обода), cm_mult (трение), flow_mult, rim_side_h_mult, rim_side_ingress,
    windage]. Стороны F1 (нижняя грань) и F3 (верхняя) - свои марши воздуха и плёнки. Возврат: поле (field_grid), сводка, воздух
    по полосам обеих сторон, обод, балансы, ворота"""
    t0 = time.time()
    prof, mesh = _mesh(case)
    nodes, NR, nz, nid = mesh["nodes"], mesh["NR"], mesh["nz"], mesh["nid"]
    cols, rim = _faces(mesh)
    b = cols[-1]["r1"]
    r_in = cols[0]["r0"]
    bc = dict(bc)
    bc.setdefault("t_att_m", prof.at(b)[0])
    bc.setdefault("r_feed_m", max(r_in, R_FEED * b))
    Om = 2 * math.pi * float(bc["rpm"]) / 60.0
    alloy = bc.get("alloy", "IN718")
    krows, kmeta = conductivity_rows(alloy, float(bc.get("k_mult", 1.0)))
    krows_fin, _ = conductivity_rows(alloy, 1.0)                 # ребро обода: своя k без k_mult диска (множитель - k_fin_mult)
    m_side = dict(zip(("F1", "F3"), side_flows(bc)))
    r_feed = float(bc["r_feed_m"])
    act = [c for c in cols if c["rm"] >= r_feed - 1e-12]
    if not act:
        raise ValueError(f"r_feed {r_feed} за ободом {b}")
    T_init = 0.5 * (float(bc["T_cool_C"]) + float(bc["T_platform_C"]))
    Tw = {s: {c["c"]: T_init for c in act} for s, _, _ in SIDES}
    T_rim = T_init
    own = workdir is None
    workdir = workdir or tempfile.mkdtemp(prefix="disc_th_")
    os.makedirs(workdir, exist_ok=True)
    hist = []
    edge = lambda ns: _edge_integrals([(nodes[n][0], nodes[n][1]) for n in ns], [NT[n] for n in ns])  # noqa: E731
    try:
        for it in range(1, max_it + 1):
            bands, glob = {}, {}
            for s, _, _ in SIDES:
                bands[s], glob[s] = march_air(dict(bc, m_face_kg_s=m_side[s]), act, Tw[s], Om, b, side=s)
            fin = rim_fin(bc, [(bands[s][-1]["h"], bands[s][-1]["T_ref_C"]) for s, _, _ in SIDES], krows_fin, T_rim)
            films = []
            for i, col in enumerate(act):
                for s, _, ekey in SIDES:
                    films.append((col[ekey], s, bands[s][i]["T_ref_C"], bands[s][i]["h"]))
            write_heat_inp(os.path.join(workdir, "heat.inp"), mesh, krows, films, (fin["T_eq_C"], fin["H"]), T_init)
            NT = run_heat(workdir)
            Tw_new = {s: {} for s, _, _ in SIDES}
            for col in act:
                for s, key, _ in SIDES:
                    A, I = edge(col[key])
                    Tw_new[s][col["c"]] = I / A
            T_rim = NT[nid(2 * NR, nz)]
            d = max(abs(Tw_new[s][c] - Tw[s][c]) for s in Tw for c in Tw[s])
            hist.append(round(d, 4))
            if d < tol_K:
                break
            Tw = {s: {c: Tw[s][c] + relax * (Tw_new[s][c] - Tw[s][c]) for c in Tw[s]} for s in Tw}
        converged = hist[-1] < tol_K
        # сохранение МКЭ: тепло через обод = тепло с граней по одному решению ccx (при одних граничных условиях Робена это
        # проверка граней и их площадей, а не физики полости)
        Q_rim = 0.0
        for f in rim:
            A, I = edge(f["nodes"])
            Q_rim += fin["H"] * (fin["T_eq_C"] * A - I)
        Q_face, Q_side = 0.0, {}
        for s, key, _ in SIDES:
            q = 0.0
            for i, col in enumerate(act):
                A, I = edge(col[key])
                q += bands[s][i]["h"] * (I - bands[s][i]["T_ref_C"] * A)
            Q_side[s] = q
            Q_face += q
        fe_bal = abs(Q_rim - Q_face) / max(abs(Q_rim), abs(Q_face), 1e-9)
        # замыкание по воздуху: тепло, которое забрал воздух полос (при T грани, по которой шёл марш), против тепла граней по
        # решению ccx - сходимость внешних итераций и согласованность марша воздуха с плёнками
        q_air = sum(bd["q_disc_to_air_W"] for s in bands for bd in bands[s])
        air_bal = abs(q_air - Q_face) / max(abs(Q_face), abs(q_air), 1e-9)
        stats = _section_stats(mesh, NT)
        mid = [NT[nid(i, nz)] for i in range(2 * NR + 1)]
        rmid = [nodes[nid(i, nz)][0] for i in range(2 * NR + 1)]
        face = [0.5 * (NT[nid(i, 0)] + NT[nid(i, 2 * nz)]) for i in range(2 * NR + 1)]
        T_hub = mid[0]
        Tw_fin = {s: {} for s, _, _ in SIDES}
        for col in act:
            for s, key, _ in SIDES:
                A, I = edge(col[key])
                Tw_fin[s][col["c"]] = I / A
        n_fit = {s: _n_fit(bands[s], Tw_fin[s]) for s, _, _ in SIDES}
        allb = [bd for s in bands for bd in bands[s]]
        K_max = max(bd["K"] for bd in allb)
        n_lam = sum(1 for bd in allb if bd["laminar"])
        lam_T = max(glob[s]["lam_T"] for s in glob)
        Re_phi = glob["F1"]["Re_phi"]
        flags = []
        if kmeta.get("flag"):
            flags.append(kmeta["flag"])
        if kmeta.get("extrapolated_from_C") is not None and stats["T_max_C"] > kmeta["extrapolated_from_C"]:
            flags.append(f"k(T): температура до {stats['T_max_C']:.0f} °C - выше данных ({kmeta['extrapolated_from_C']:.0f} °C), "
                         "экстраполяция таблицы")
        if not (RANGE["Re_phi"][0] <= Re_phi <= RANGE["Re_phi"][1]):
            flags.append(f"Re_φ = {Re_phi:.3g} вне опоры корреляций свободного диска {RANGE['Re_phi']}")
        if K_max > 0:
            lo, hi = RANGE["Re_phi_poncet"]
            if not lo <= Re_phi <= hi:
                flags.append(f"закрутка ядра по закону Poncet (K до {K_max:.2f}) при Re_φ = {Re_phi:.3g} вне его опоры {lo:.0e}-{hi:.0e}")
            flags.append("зазор ротор - статор G на уровне 2 не задан: принят режим Бэтчелора (раздельные пограничные слои), "
                         "закон закрутки - для G ~ 0,02-0,1")
            if K_max > 0.1:
                flags.append(f"трение: момент свободного диска при закрутке ядра K до {K_max:.2f} - завышено (горячее; d11)")
        if n_lam:
            flags.append(f"ламинарные полосы свободного диска (Re_отн < {RE_TRANS:.1e}): {n_lam} из {len(allb)} "
                         f"({n_lam / len(allb):.0%}); переход в полости со сквозным потоком не проверен")
        if lam_T > RANGE["lam_T"][1]:
            flags.append(f"λ_T = {lam_T:.3g} > {RANGE['lam_T'][1]}: сквозной поток сильнее подсоса диска, усиление теплоотдачи "
                         "не учтено (h ниже), трение - оценка")
        if not converged:
            flags.append(f"внешние итерации не сошлись за {max_it}: изменение T грани {hist[-1]:.3g} K")
        gate_ok = bool(converged and fe_bal < FE_BAL_LIMIT and air_bal < AIR_BAL_LIMIT)
        last = {s: bands[s][-1] for s in bands}
        res = dict(
            summary=dict(T_rim_mid_C=T_rim, T_hub_mid_C=T_hub, dT_rim_hub_K=T_rim - T_hub, T_mid_half_R_C=float(np.interp(0.5 * b, rmid, mid)),
                         **stats, T_air_in_C=float(bc["T_cool_C"]), T_air_out_C=max(last[s]["T0_out_C"] for s in last),
                         T_air_out_F1_C=last["F1"]["T0_out_C"], T_air_out_F3_C=last["F3"]["T0_out_C"],
                         T_ref_rim_C=fin["T_ref_side_C"], h_min=min(x["h"] for x in allb), h_max=max(x["h"] for x in allb),
                         h_rim_F1=last["F1"]["h"], h_rim_F3=last["F3"]["h"], K_rim=max(last[s]["K"] for s in last), K_max=K_max,
                         Re_phi=Re_phi, m_face_F1_kg_s=m_side["F1"], m_face_F3_kg_s=m_side["F3"],
                         Cw_F1=glob["F1"]["Cw"], Cw_F3=glob["F3"]["Cw"], lam_T=lam_T, lam_T_F1=glob["F1"]["lam_T"],
                         lam_T_F3=glob["F3"]["lam_T"], windage_factor=max(glob[s]["windage_factor"] for s in glob),
                         windage_W_F1=sum(x["S_W"] for x in bands["F1"]), windage_W_F3=sum(x["S_W"] for x in bands["F3"]),
                         Q_rim_W=Q_rim, Q_faces_W=Q_face, Q_face_F1_W=Q_side["F1"], Q_face_F3_W=Q_side["F3"], Q_air_bands_W=q_air,
                         laminar_band_frac=n_lam / len(allb), n_fit_F1=n_fit["F1"], n_fit_F3=n_fit["F3"]),
            rim=fin,
            quality=dict(fe_balance=fe_bal, fe_balance_limit=FE_BAL_LIMIT, air_balance=air_bal, air_balance_limit=AIR_BAL_LIMIT,
                         what=dict(fe_balance="сохранение МКЭ: |тепло обода − тепло граней| по одному решению ccx (соответствие "
                                              "граней, не физика полости)",
                                   air_balance="замыкание по воздуху: |тепло, забранное воздухом полос, − тепло граней по ccx| / "
                                               "тепло граней"),
                         converged=converged, iterations=len(hist), dTw_history=hist, passed=gate_ok),
            midplane=dict(r_mm=[x * 1e3 for x in rmid], T_C=[round(x, 3) for x in mid], T_face_C=[round(x, 3) for x in face]),
            air={s: [{k: (round(v, 6) if isinstance(v, float) else v) for k, v in x.items()} for x in bands[s]] for s in bands},
            field=field_grid(mesh, NT), conductivity=kmeta, bc={k: v for k, v in bc.items() if k not in ("basis",)},
            mesh=dict(nr=NR, nz=nz), seconds=round(time.time() - t0, 2), flags=flags)
        if keep:
            res["workdir"] = workdir
        return res
    finally:
        if own and not keep:
            shutil.rmtree(workdir, ignore_errors=True)


# ============================================================================ поле -> disk.py (обёртка write_inp)


def field_node_temperatures(fld, mesh):
    """T узлов сетки disk.py по полю: при той же сетке - узел в узел, иначе - билинейно по (r, ζ)"""
    nodes, nz = mesh["nodes"], mesh["nz"]
    G = np.asarray(fld["T"], float)
    r = np.asarray(fld["r"], float)
    same = (int(fld.get("nr", -1)) == mesh["NR"] and int(fld.get("nz", -1)) == nz and len(r) == 2 * mesh["NR"] + 1)
    if same:
        rr = np.array([nodes[mesh["nid"](i, 0)][0] for i in range(len(r))])
        same = bool(np.allclose(rr, r, rtol=0, atol=1e-9))
    out = {}
    if same:
        for k, (_, _, i, j) in nodes.items():
            out[k] = float(G[i, j])
        return out
    from scipy.interpolate import RegularGridInterpolator
    f = RegularGridInterpolator((r, np.asarray(fld["zeta"], float)), G, bounds_error=False, fill_value=None)
    for k, (rk, _, i, j) in nodes.items():
        out[k] = float(f([[min(max(rk, r[0]), r[-1]), j / (2 * nz) - 0.5]])[0])
    return out


_ORIG_WRITE_INP = getattr(DK.write_inp, "_disc_thermal_orig", DK.write_inp)


def _write_inp_with_field(path, case, mat, prof, mesh, dens_fac, omega, p_rim):
    """disk.write_inp + замена блока *TEMPERATURE полем case["T_field"] (если есть); без поля - как disk.py"""
    _ORIG_WRITE_INP(path, case, mat, prof, mesh, dens_fac, omega, p_rim)
    fld = case.get("T_field")
    if not fld:
        return
    T = field_node_temperatures(fld, mesh)
    with open(path, encoding="utf-8") as fh:
        lines = fh.read().split("\n")
    i = lines.index("*TEMPERATURE")
    j = i + 1
    while j < len(lines) and not lines[j].startswith("*"):
        j += 1
    lines[i + 1:j] = [f"{k}, {T[k]:.4f}" for k in sorted(mesh["nodes"])]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines))


_write_inp_with_field._disc_thermal_orig = _ORIG_WRITE_INP
DK.write_inp = _write_inp_with_field      # обёртка: disk.run_case ищет write_inp в модуле при вызове; без T_field - как раньше


def apply_field(case, res, label="рассчитанное поле"):
    """вход disk.py с полем T(r, z) теплового расчёта: T_field (узлы - в *TEMPERATURE), T_C - средняя плоскость (справочно)"""
    c = copy.deepcopy({k: v for k, v in case.items() if k not in ("T_field", "thermal")})
    c["T_field"] = res["field"]
    c["T_C"] = dict(r=[x / 1e3 for x in res["midplane"]["r_mm"]], T=list(res["midplane"]["T_C"]))
    c["note"] = (case.get("note", "") + f"; поле температур - disc_thermal ({label}): обод {res['summary']['T_rim_mid_C']:.1f} °C, "
                 f"ступица {res['summary']['T_hub_mid_C']:.1f} °C").lstrip("; ")
    return c


# ============================================================================ граничные условия по варианту уровня 1


def _make_model():
    if FUNNEL not in sys.path:
        sys.path.insert(0, FUNNEL)
    import make_model as MK                                   # noqa: E402
    return MK


def _stage_ratio(st, eta):
    """полное отношение давлений ступени: осевая - по T01/T03 и политропному КПД турбины; радиальная (у ступени нет
    T01/T03) - ER одномерной модели (p0 вход / p0 выход: p41/ER^n сходится с ходом назад от выхлопа 1,02·p0 через
    ступени силовой турбины в пределах 0,2-5 % на трёх радиальных вариантах файла уровня 1)"""
    if "T01" in st and "T03" in st:
        return (float(st["T01"]) / float(st["T03"])) ** (GAMMA_G / ((GAMMA_G - 1.0) * float(eta)))
    if "ER" in st:
        return float(st["ER"])
    raise KeyError("у ступени нет ни T01/T03, ни ER - отношение давлений не определено")


def cavity_pressures(v):
    """полное давление за 1-й ступенью турбины газогенератора и силовой турбины (нижняя граница давления в полости диска)"""
    p3 = float(v["pi"]) * P0
    p41 = p3 * (1.0 - DP_COMB)
    hp = v["meanline"]["turbine"]
    r_hp = [_stage_ratio(s, hp["eta_p"]) for s in hp.get("stages") or []]
    out = dict(p3=p3, p41=p41, hp_stage_ratios=r_hp,
               hp_ratio_basis="T01/T03" if all("T01" in s for s in hp.get("stages") or []) else "ER (радиальная ступень)")
    if r_hp:
        out["turb"] = p41 / r_hp[0]
        p_pt_in = p41 / math.prod(r_hp)
        pt = v["meanline"].get("power_turbine")
        if pt and pt.get("stages"):
            r_pt = [_stage_ratio(s, pt["eta_p"]) for s in pt["stages"]]
            out.update(pt=p_pt_in / r_pt[0], pt_stage_ratios=r_pt, p_pt_in=p_pt_in, p_exit=p_pt_in / math.prod(r_pt),
                       p_exit_check=(p_pt_in / math.prod(r_pt)) / (1.02 * P0))
    return out


def disc_kind(disc_id):
    tag = disc_id.split(":", 1)[1]
    if tag.startswith("pt_disc"):
        return "pt"
    if tag.startswith("turb_disc"):
        return "turb"
    raise ValueError(f"{disc_id}: не диск осевой ступени (turb_disc / pt_disc)")


def bc_from_variant(case, v, disc_id, purge=True):
    """граничные условия теплового расчёта диска осевой ступени по варианту отбора уровня 1 (v - элемент selected файла
    funnel_l1_top50_*.json). purge=True - с продувкой (класс охлаждения или PURGE_DEFAULT), False - утечка LEAK_NOPURGE"""
    MK = _make_model()
    kind = disc_kind(disc_id)
    c = v["concept"]
    mat = case["material"]
    alloy = mat.get("alloy") if isinstance(mat, dict) else {"in713c": "IN713C", "ti64": "Ti64"}.get(mat, mat)
    G_core = float(v["G"]) / int(c.get("cores") or 1)
    T3 = max(float(w["T_out_C"]) for w in v["strength"]["comp"] if w.get("T_out_C") is not None)
    pr = cavity_pressures(v)
    if kind not in pr:
        raise ValueError(f"{disc_id}: нет ступеней турбины в одномерной модели - давление полости не определено")
    geo = v["geometry"]
    Dm = float(geo["turbine"]["D"]) if kind == "turb" else float(geo["power_turbine"]["Dm"])
    blisk = kind == "turb" and alloy == c.get("mat_tw")
    flags = []
    cool = c.get("cool")
    x_rot = MK.COOL_AIR.get(cool, (0.0, 0.0))[1]
    cooled_rotor = bool(kind == "turb" and MK.rotor_cooled(cool, c.get("m_tw")) and x_rot > 0)
    if purge:
        if cooled_rotor:
            m1, m3 = x_rot * G_core, 0.5 * PURGE_DEFAULT * G_core
            basis = (f"класс охлаждения {cool}: make_model.COOL_AIR - {x_rot:.1%} G ядра на ротор турбины, весь по грани F1 "
                     f"(сторона подвода к лопаткам); грань F3 - продувка {0.5 * PURGE_DEFAULT:.2%} G ядра (DECISIONS d10)")
            flags.append("flow_asym")
        else:
            m1 = m3 = 0.5 * PURGE_DEFAULT * G_core
            what = "силовая турбина" if kind == "pt" else "класс %s, колесо %s" % (cool, c.get("m_tw"))
            basis = (f"нет охлаждения ротора ({what}) - отбор {PURGE_DEFAULT:.1%} G ядра за компрессором поровну на две грани "
                     "(рекомендуемое, нижняя граница 0,5-1 %)")
            flags.append("purge_default")
    else:
        m1 = m3 = 0.5 * LEAK_NOPURGE * G_core
        basis = f"малая утечка без подсоса газа: {LEAK_NOPURGE:.1%} G ядра поровну на две грани (оценка, d1)"
    m_tot = m1 + m3
    r_in = float(case["profile"]["r"][0])
    R = float(case["profile"]["r"][-1])
    bc = dict(alloy=alloy, rpm=float(case["rpm"]), T_cool_C=T3, p_cav_Pa=pr[kind], m_face_F1_kg_s=m1, m_face_F3_kg_s=m3,
              r_feed_m=max(r_in, R_FEED * R), T_platform_C=float(case["T_blade_C"]), L_att_m=L_ATT_DM * Dm,
              phi_att=1.0 if blisk else PHI_FIRTREE, purge=bool(purge), kind=kind, blisk=blisk, cooled_rotor=cooled_rotor,
              x_rot=x_rot, G_core=G_core, m_total_kg_s=m_tot, Dm=Dm,
              T_comp_stages_C=[float(w["T_out_C"]) for w in v["strength"]["comp"] if w.get("T_out_C") is not None],
              basis=dict(flow=basis, T_cool="strength.comp: наибольшая T_out_C (за компрессором)",
                         p_cav=f"полное давление за 1-й ступенью {'турбины газогенератора' if kind == 'turb' else 'силовой турбины'}",
                         rim=("блиск: сплошное кольцо" if blisk else f"вставные лопатки: ёлочный замок, φ = {PHI_FIRTREE}")
                         + f", L = {L_ATT_DM}·Dm, конец ребра - T лопатки уровня 1"),
              p_exit_check=pr.get("p_exit_check"), flags=flags)
    return bc


# ============================================================================ API для funnel_l2


def thermal_spec(case, v, disc_id, purge=True):
    """граничные условия для prepare (JSON, без ccx): кладутся в case["thermal"]; поле считает ensure_field перед прочностью"""
    bc = bc_from_variant(case, v, disc_id, purge)
    return dict(bc, module="routes/gtu/platform/fea/disc_thermal.py", version=VERSION)


def thermal_specs_envelope(case, v, disc_id):
    """три спецификации огибающей d9 (с продувкой): central - центральная оценка, rimhi - обод горячее, hx05 - h × 0,5"""
    base = thermal_spec(case, v, disc_id, True)
    out = {"central": base}
    for tag, mult in envelope_members(base).items():
        out[tag] = dict(base, **mult, envelope=tag)
    return out


def ensure_field(case, workdir=None):
    """если у входа disk.py есть case["thermal"] и нет T_field - тепловой расчёт и вход с полем; иначе - вход как есть"""
    if case.get("T_field") or not case.get("thermal"):
        return case
    res = solve(case, case["thermal"], workdir=workdir)
    if not res["quality"]["passed"]:
        raise RuntimeError(f"{case.get('name')}: тепловой расчёт не прошёл ворота ({res['quality']})")
    out = apply_field(case, res, "с продувкой" if case["thermal"].get("purge", True) else "без продувки")
    out["thermal_summary"] = res["summary"]
    return out


def computed_case(case, v, disc_id, purge=True, workdir=None):
    """вход disk.py с рассчитанным полем (одной функцией): граничные условия по варианту + тепловой расчёт"""
    return ensure_field(dict(case, thermal=thermal_spec(case, v, disc_id, purge)), workdir)


# ============================================================================ прочность по полям (колонки итога)


def _funnel_l2():
    if FUNNEL not in sys.path:
        sys.path.insert(0, FUNNEL)
    import funnel_l2 as L2                                    # noqa: E402
    return L2


def _mech(case, workdir):
    L2 = _funnel_l2()
    r = L2.run_disk(case, workdir)
    keep = ("vm_max_MPa", "hoop_mean_MPa", "burst_margin", "burst_margin_120", "yield_ratio", "life_local_h", "life_s1_h",
            "equilibrium_ok", "seconds", "flags")
    out = {k: r.get(k) for k in keep}
    cr = r.get("creep") or {}
    out["life_local_at"] = cr.get("local_at")
    return out


def _pass(m, crit=None, iso=False):
    """проход по критериям funnel_l2 (criteria()); дополнительно equilibrium_ok"""
    crit = crit or criteria()
    b = m.get("burst_margin_120")
    life = m.get("life_local_h")
    tol = crit["iso_burst_tol"] if iso else 0.0
    return bool(m.get("equilibrium_ok") and b is not None and b >= crit["burst_120_min"] - tol
                and (life is None or life >= crit["life_h_min"]))


def _iso_case(case, T_C):
    c = copy.deepcopy(case)
    c["T_C"] = float(T_C)
    c["name"] = case["name"] + "_iso"
    c["note"] = case.get("note", "") + f"; изотермический при T обода {T_C:.1f} °C (disc_thermal)"
    return c


def _th_brief(res):
    s = res["summary"]
    return dict(summary={k: (round(v, 4) if isinstance(v, float) else v) for k, v in s.items()}, rim=res["rim"],
                quality=res["quality"], flags=res["flags"], seconds=res["seconds"],
                midplane=dict(r_mm=[round(x, 3) for x in res["midplane"]["r_mm"][::4]], T_C=res["midplane"]["T_C"][::4],
                              T_face_C=res["midplane"]["T_face_C"][::4]),
                air={side: [dict(r_mm=round(a["r_mm"], 2), K=round(a["K"], 4), h=round(a["h"], 2), T_ref_C=round(a["T_ref_C"], 2),
                                 T0_out_C=round(a["T0_out_C"], 2), laminar=a["laminar"]) for a in bands[::4]]
                     for side, bands in res["air"].items()})


ENV_TAGS = ("rimhi", "hx05")


def envelope_members(bc):
    """огибающая d9 к центральной оценке с продувкой: «обод горячее» (ёлочный замок - φ = PHI_FIRTREE_HI; блиск, где φ = 1 -
    физический верх, - h боковых граней ребра × RIM_SIDE_H_HI) и h × H_ENV для всех граней"""
    rim = (dict(rim_side_h_mult=RIM_SIDE_H_HI) if bc.get("blisk")
           else dict(phi_att=max(float(bc["phi_att"]), PHI_FIRTREE_HI)))
    return {"rimhi": rim, "hx05": dict(h_mult=H_ENV)}


def robust(members):
    """огибающая: проходит, только если прошли все члены (центральная, rimhi, hx05); ресурс и запас - наименьшие. Нет члена или
    ворота теплового расчёта не пройдены - pass None (не считается ни прошедшим, ни отказом)"""
    keys = list(members)
    ms = [members[k] for k in keys]
    if any(m is None for m in ms) or any(m.get("pass") is None for m in ms):
        miss = [k for k, m in members.items() if m is None or m.get("pass") is None]
        return {"pass": None, "members": keys, "incomplete": miss}
    lives = [(m["life_local_h"], k) for k, m in zip(keys, ms) if m.get("life_local_h") is not None]
    bs = [(m["burst_margin_120"], k) for k, m in zip(keys, ms) if m.get("burst_margin_120") is not None]
    return {"pass": all(m["pass"] for m in ms), "members": keys,
            "life_local_h": min(lives)[0] if lives else None, "life_governed_by": min(lives)[1] if lives else None,
            "burst_margin_120": min(bs)[0] if bs else None, "burst_governed_by": min(bs)[1] if bs else None,
            "equilibrium_ok": all(m.get("equilibrium_ok") for m in ms)}


def _sens_mult(spec, bc0):
    """множители чувствительности пробы по спецификации PROBE_SENS (особые: flow_sym - симметричное деление v1.0, tcool1 - воздух
    за 1-й ступенью компрессора)"""
    m = spec["mult"]
    if m == "sym":
        x = 0.5 * float(bc0["x_rot"]) * float(bc0["G_core"])
        return dict(m_face_F1_kg_s=x, m_face_F3_kg_s=x)
    if m == "tcool1":
        return dict(T_cool_C=min(bc0["T_comp_stages_C"]))
    return dict(m)


def _sens_applies(spec, bc0):
    only = spec.get("only")
    return (only is None or (only == "firtree" and not bc0.get("blisk")) or (only == "blisk" and bc0.get("blisk"))
            or (only == "cooled_rotor" and bc0.get("cooled_rotor")))


def run_disc(item, bore_item, v, tmp, sens=None):
    """один диск: тепловые поля (с продувкой / малая утечка) × (сплошной / отверстие 0,2 R), огибающая d9 к полю с продувкой и
    прочность по каждому полю, по допущению 200 K и изотермическому (колонки итога). sens - чувствительности пробы (PROBE_SENS)"""
    t0, c0 = time.time(), time.thread_time()
    crit = criteria()
    did = item["id"]
    case = item["case"]
    out = dict(id=did, variant=did.split(":")[0], kind=disc_kind(did), name=case["name"], rpm=case["rpm"],
               R_mm=case["profile"]["r"][-1] * 1e3, T_blade_C=case.get("T_blade_C"), T_rim_assumed_C=case["design"]["T_rim_C"],
               sigma_d_MPa=case["design"]["sigma_d_MPa"], governed_by_l1=case["design"].get("governed_by_l1"),
               bc={}, thermal={}, mech={}, rim_vs_assumed_K={}, errors={})
    wd = lambda tag: os.path.join(tmp, f"{case['name']}_{tag}")  # noqa: E731
    holes = [("solid", case)] + ([("bore", bore_item["case"])] if bore_item else [])
    runs = [(f"{hole}_{'purge' if purge else 'nopurge'}", cs, purge, None) for purge in (True, False) for hole, cs in holes]
    runs += [(f"{hole}_purge_{tag}", cs, True, tag) for hole, cs in holes for tag in ENV_TAGS]
    for key, cs, purge, env in runs:
        pk = "purge" if purge else "nopurge"
        try:
            bc = bc_from_variant(cs, v, did, purge)
            if env is None:
                out["bc"].setdefault(pk, {k: bc[k] for k in (
                    "T_cool_C", "p_cav_Pa", "m_face_F1_kg_s", "m_face_F3_kg_s", "m_total_kg_s", "G_core", "T_platform_C", "L_att_m",
                    "phi_att", "blisk", "cooled_rotor", "alloy", "basis", "p_exit_check", "flags")})
            else:
                mult = envelope_members(bc)[env]
                out["bc"].setdefault("envelope", {})[env] = mult
                bc = dict(bc, **mult)
            res = solve(cs, bc, workdir=wd("th_" + key))
            out["thermal"][key] = _th_brief(res)
            out["rim_vs_assumed_K"][key] = round(res["summary"]["T_rim_mid_C"] - float(cs["design"]["T_rim_C"]), 2)
            gate = bool(res["quality"]["passed"])
            if not gate:
                out["errors"][f"thermal_{key}"] = f"ворота теплового расчёта: {res['quality']}"
            m = _mech(apply_field(cs, res, key), wd("m_" + key))
            m["gate_failed"] = not gate                      # поле не прошло ворота: прочность справочно, pass = None
            out["mech"][f"computed_{key}"] = m
        except Exception as e:                       # noqa: BLE001 - отказ пишется, диск не рушит часть
            out["errors"][key] = f"{type(e).__name__}: {e}"
    for hole, cs in holes:
        for tag, c2 in ((f"assume200_{hole}", cs), (f"iso_{hole}", _iso_case(cs, cs["design"]["T_rim_C"]))):
            try:
                out["mech"][tag] = _mech(c2, wd("m_" + tag))
            except Exception as e:                       # noqa: BLE001
                out["errors"][tag] = f"{type(e).__name__}: {e}"
    for k, m in out["mech"].items():
        m["pass"] = None if m.get("gate_failed") else _pass(m, crit, iso=k.startswith("iso_"))
    for hole, _ in holes:
        base = f"computed_{hole}_purge"
        out["mech"][f"robust_{hole}_purge"] = robust({k: out["mech"].get(k) for k in [base] + [f"{base}_{t}" for t in ENV_TAGS]})
    out["seconds_base"] = round(time.time() - t0, 1)     # без чувствительности: эта доля идёт в оценку времени задания AWS
    out["cpu_py_s"] = round(time.thread_time() - c0, 2)  # процессорное время Python этого потока (под GIL - последовательно, d8)
    if sens:
        out["sens"] = {}
        for tag, spec in sens.items():
            for hole, cs in holes:
                if hole not in spec.get("holes", ("solid",)):
                    continue
                stag = tag if hole == "solid" else f"{tag}_{hole}"
                try:
                    bc0 = bc_from_variant(cs, v, did, spec.get("purge", True))
                    if not _sens_applies(spec, bc0):
                        continue
                    mult = _sens_mult(spec, bc0)
                    res = solve(cs, dict(bc0, **mult), workdir=wd("th_s_" + stag))
                    m = _mech(apply_field(cs, res, stag), wd("m_s_" + stag))
                    m["pass"] = _pass(m, crit) if res["quality"]["passed"] else None
                    out["sens"][stag] = dict(mult=mult, purge=spec.get("purge", True), hole=hole, thermal=dict(summary={
                        k: res["summary"][k] for k in ("T_rim_mid_C", "T_hub_mid_C", "dT_rim_hub_K", "T_mean_area_C", "T_max_C")},
                        rim_vs_assumed_K=res["summary"]["T_rim_mid_C"] - float(cs["design"]["T_rim_C"]), quality=res["quality"]),
                        mech=m)
                except Exception as e:                       # noqa: BLE001
                    out["errors"]["sens_" + stag] = f"{type(e).__name__}: {e}"
    out["seconds"] = round(time.time() - t0, 1)
    return out


# ============================================================================ задания уровня 2 -> части


def _sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def _rel(p):
    a = os.path.abspath(p)
    return os.path.relpath(a, REPO) if a.startswith(REPO + os.sep) else os.path.basename(p)


def axial_items(cases_doc):
    """диски осевых ступеней вердикта (:turb_disc, :pt_disc) и их варианты с отверстием (*_bore) по вариантам заданий"""
    out = []
    for vc in cases_doc["variants"]:
        by = {d["id"]: d for d in vc["disks"]}
        for d in vc["disks"]:
            tag = d["id"].split(":", 1)[1]
            if tag in ("turb_disc", "pt_disc"):
                out.append(dict(variant=vc["key"], div_rank=int(vc["div_rank"]), slot=vc.get("slot"), item=d,
                                bore=by.get(d["id"] + "_bore")))
    return out


def shard_of(x, shards):
    """одно деление, как funnel_l2: вариант с номером r в порядке div_rank -> часть (r - 1) % S"""
    return (x["div_rank"] - 1) % shards if x.get("slot") is None else int(x["slot"]) % shards


def _variants_l1(top50_path):
    d = json.load(open(top50_path, encoding="utf-8"))
    return {f"r{int(v['div_rank']):02d}_j{v['j']}": v for v in d["selected"]}


def code_sha():
    files = [os.path.abspath(__file__), os.path.join(HERE, "disk.py"), os.path.join(HERE, "materials.json"),
             os.path.join(FUNNEL, "funnel_l2.py"), os.path.join(FUNNEL, "strength_l1.py"), os.path.join(FUNNEL, "make_model.py")]
    return {_rel(p): _sha(p) for p in files if os.path.exists(p)}


def cmd_run(a):
    """диски частей a.shard: пул потоков, сбой одного диска пишется в его результат (не рушит части машины), часть пишется, как
    только готовы все её диски (как funnel_l2._run_pooled). code_sha256 - на старте; если код изменился за время счёта - флаг в
    частях и код возврата 3"""
    sha0 = code_sha()
    doc = json.load(open(a.cases, encoding="utf-8"))
    V = _variants_l1(a.top50)
    want = parse_shards(a.shard, a.shards)
    items = [x for x in axial_items(doc) if shard_of(x, a.shards) in want]
    os.makedirs(a.out, exist_ok=True)
    tmp = a.tmp or tempfile.mkdtemp(prefix="disc_th_run_")
    t0 = time.time()
    per = {k: dict(left=sum(1 for x in items if shard_of(x, a.shards) == k), got=[]) for k in want}
    changed = []

    def write(k):
        sha1 = code_sha()
        if sha1 != sha0:
            changed.append(k)
        p = os.path.join(a.out, f"disc_thermal_s{k:02d}.json")
        with open(p, "w", encoding="utf-8") as fh:
            json.dump(dict(module=_rel(__file__), version=VERSION, shard=k, shards=a.shards, cases=_rel(a.cases),
                           cases_sha256=_sha(a.cases), top50_sha256=_sha(a.top50), code_sha256=sha0,
                           code_changed_during_run=(sha1 != sha0), n=len(per[k]["got"]),
                           finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                           seconds=round(time.time() - t0, 1), discs=sorted(per[k]["got"], key=lambda r: r["id"])),
                      fh, ensure_ascii=False, indent=1, default=_jd)
        print(f"часть {k}: дисков {len(per[k]['got'])} -> {p}", flush=True)

    for k in want:
        if per[k]["left"] == 0:
            write(k)
    with ThreadPoolExecutor(max(1, a.workers)) as ex:
        futs = {ex.submit(run_disc, x["item"], x["bore"], V[x["variant"]], tmp): x for x in items}
        for f in as_completed(futs):
            x = futs[f]
            k = shard_of(x, a.shards)
            try:
                r = f.result()
            except Exception as e:                       # noqa: BLE001 - сбой обвязки одного диска не рушит части машины
                did = x["item"]["id"]
                r = dict(id=did, variant=x["variant"], kind=disc_kind(did), thermal={}, mech={},
                         errors={"run_disc": f"{type(e).__name__}: {e}"})
            per[k]["got"].append(r)
            per[k]["left"] -= 1
            if per[k]["left"] == 0:
                write(k)
    if changed:
        print(f"ОТКАЗ: код изменился за время счёта (части {changed}) - итог не связан с запущенным кодом", flush=True)
        return 3
    return 0


def parse_shards(spec, shards):
    ks = sorted({int(s) for s in str(spec).split(",") if s.strip() != ""})
    bad = [k for k in ks if not 0 <= k < shards]
    if bad:
        raise SystemExit(f"части {bad} вне 0..{shards - 1}")
    return ks


def _jd(o):
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    raise TypeError(type(o))


COLUMNS = (("robust_solid_purge", "вердикт-кандидат (d9): огибающая с продувкой - центральная, обод горячее, h × 0,5; "
                                   "наименьшие ресурс и запас"),
           ("computed_solid_purge", "рассчитанное поле, с продувкой - центральная оценка"),
           ("computed_solid_purge_rimhi", "рассчитанное поле, с продувкой, обод горячее (ёлочный замок φ 0,5; блиск - h ребра × 0,5)"),
           ("computed_solid_purge_hx05", "рассчитанное поле, с продувкой, h граней × 0,5"),
           ("computed_solid_nopurge", "малая утечка без подсоса газа (оценка, не граница; d1, d11)"),
           ("assume200_solid", "допущение 200 K (вердикт уровня 2 v3.1)"),
           ("iso_solid", "изотермический при T обода «a»"),
           ("robust_bore_purge", "отверстие 0,2 R: огибающая с продувкой (d9)"),
           ("computed_bore_purge", "отверстие 0,2 R: рассчитанное поле, с продувкой - центральная оценка"),
           ("computed_bore_purge_rimhi", "отверстие 0,2 R: с продувкой, обод горячее"),
           ("computed_bore_purge_hx05", "отверстие 0,2 R: с продувкой, h × 0,5"),
           ("computed_bore_nopurge", "отверстие 0,2 R: малая утечка без подсоса газа (оценка)"),
           ("assume200_bore", "отверстие 0,2 R: допущение 200 K"),
           ("iso_bore", "отверстие 0,2 R: изотермический"))
THERMAL_KEYS = ("solid_purge", "solid_purge_rimhi", "solid_purge_hx05", "solid_nopurge",
                "bore_purge", "bore_purge_rimhi", "bore_purge_hx05", "bore_nopurge")


def summarize(discs):
    """сводка колонок по видам дисков: прошли / не прошли / без вердикта (ворота теплового расчёта или неполная огибающая -
    pass None), диапазон ресурса и запаса, перепад обод - ступица и обод против допущения T лопатки − 150 K"""
    out = {}
    for kind in ("pt", "turb"):
        ds = [d for d in discs if d.get("kind") == kind]
        if not ds:
            continue
        cols = {}
        for col, what in COLUMNS:
            ms = [d["mech"][col] for d in ds if col in d.get("mech", {})]
            if not ms:
                continue
            lives = [m["life_local_h"] for m in ms if m.get("life_local_h") is not None]
            bs = [m["burst_margin_120"] for m in ms if m.get("burst_margin_120") is not None]
            cols[col] = dict(what=what, n=len(ms), n_pass=sum(1 for m in ms if m.get("pass") is True),
                             n_fail=sum(1 for m in ms if m.get("pass") is False),
                             n_no_verdict=sum(1 for m in ms if m.get("pass") is None),
                             life_h_min=min(lives) if lives else None, life_h_max=max(lives) if lives else None,
                             n_life_inf=sum(1 for m in ms if m.get("life_local_h") is None),
                             burst_120_min=min(bs) if bs else None, burst_120_max=max(bs) if bs else None)
        dts = {}
        for key in THERMAL_KEYS:
            sel = [d for d in ds if key in d.get("thermal", {})]
            if sel:
                x = [d["thermal"][key]["summary"] for d in sel]
                dts[key] = dict(dT_rim_hub_K=[min(s["dT_rim_hub_K"] for s in x), max(s["dT_rim_hub_K"] for s in x)],
                                rim_minus_assumed_K=[min(s["T_rim_mid_C"] - d["T_rim_assumed_C"] for s, d in zip(x, sel)),
                                                     max(s["T_rim_mid_C"] - d["T_rim_assumed_C"] for s, d in zip(x, sel))],
                                hub_minus_coolant_K=[min(s["T_hub_mid_C"] - s["T_air_in_C"] for s in x),
                                                     max(s["T_hub_mid_C"] - s["T_air_in_C"] for s in x)])
        out[kind] = dict(n=len(ds), columns=cols, thermal=dts,
                         n_discs_with_errors=sum(1 for d in ds if d.get("errors")),
                         n_thermal_gate_failed=sum(1 for d in ds if any(k.startswith("thermal_") for k in d.get("errors", {}))))
    return out


def cmd_merge(a):
    """сводит части; полнота: все диски ровно по разу, один code_sha256 и один top50_sha256 у частей, ни у одного диска нет ошибок
    и непройденных ворот теплового расчёта, ни одна часть не помечена code_changed_during_run - иначе код 2"""
    doc = json.load(open(a.cases, encoding="utf-8"))
    expect = {x["item"]["id"]: shard_of(x, a.shards) for x in axial_items(doc)}
    got, src = {}, []
    for d in a.inp:
        for root, _, files in os.walk(d):
            if "_lost" in root.split(os.sep):
                continue
            for f in sorted(files):
                if f.startswith("disc_thermal_s") and f.endswith(".json"):
                    p = os.path.join(root, f)
                    try:
                        part = json.load(open(p, encoding="utf-8"))
                    except Exception:                      # noqa: BLE001
                        continue
                    if part.get("cases_sha256") != _sha(a.cases):
                        continue
                    src.append(dict(file=os.path.join(*p.split(os.sep)[-3:]), shard=part["shard"], n=part["n"],
                                    finished_utc=part.get("finished_utc"), code_sha256=part.get("code_sha256"),
                                    top50_sha256=part.get("top50_sha256"),
                                    code_changed_during_run=bool(part.get("code_changed_during_run"))))
                    for r in part["discs"]:
                        prev = got.get(r["id"])
                        if prev is None or (part.get("finished_utc") or "") >= prev[0]:
                            got[r["id"]] = (part.get("finished_utc") or "", r)
    missing = sorted(set(expect) - set(got))
    extra = sorted(set(got) - set(expect))
    discs = [got[k][1] for k in sorted(got) if k in expect]
    shas = {json.dumps(s["code_sha256"], sort_keys=True) for s in src}
    tops = {s["top50_sha256"] for s in src}
    n_err = sum(1 for d in discs if d.get("errors"))
    n_gate = sum(1 for d in discs if any(k.startswith("thermal_") for k in d.get("errors", {})))
    n_changed = sum(1 for s in src if s["code_changed_during_run"])
    ok = bool(not missing and len(shas) <= 1 and len(tops) <= 1 and n_err == 0 and n_changed == 0)
    res = dict(title="поле температур дисков осевых ступеней уровня 2 v3.1: рассчитанное против допущения 200 K и изотермического",
               date=datetime.date.today().isoformat(), status="оценка", module=_rel(__file__), version=VERSION,
               cases=_rel(a.cases), cases_sha256=_sha(a.cases), inputs=src,
               completeness=dict(ok=ok, expected=len(expect), got=len(discs), missing=missing, unexpected=extra,
                                 code_sha_variants=len(shas), top50_sha_variants=len(tops), n_discs_with_errors=n_err,
                                 n_thermal_gate_failed=n_gate, n_parts_code_changed=n_changed),
               criteria=criteria(), columns=dict(COLUMNS), summary=summarize(discs), decisions=DECISIONS, sources=SOURCES,
               discs=discs)
    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=_jd)
    print(json.dumps(res["completeness"], ensure_ascii=False))
    print(json.dumps(res["summary"], ensure_ascii=False, indent=1, default=_jd))
    return 0 if ok else 2


# ============================================================================ самопроверка на аналитике


def _flat_case(R, t, r_in=0.0, nr=80, nz=4, name="FIXTURE_flat"):
    """FIXTURE: диск постоянной толщины для аналитики (не конструкция)"""
    return dict(name=name, material="in713c", rpm=0.0, profile=dict(r=[r_in, R], t=[t, t]), mesh=dict(nr=nr, nz=nz))


def _run_fixed(case, krows, films_fn, rim_film=None, dirichlet_fn=None, T_init=20.0, tag="sc"):
    _, mesh = _mesh(case)
    cols, _ = _faces(mesh)
    films = []
    for col in cols:
        f = films_fn(col)
        if f:
            films += [(col["e_bot"], "F1", f[0], f[1]), (col["e_top"], "F3", f[0], f[1])]
    d = tempfile.mkdtemp(prefix="disc_th_sc_")
    try:
        write_heat_inp(os.path.join(d, "heat.inp"), mesh, krows, films, rim_film, T_init,
                       dirichlet=dirichlet_fn(mesh) if dirichlet_fn else None)
        return mesh, run_heat(d)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def selfcheck():
    """аналитика (FIXTURE-диски постоянной толщины, k постоянна или линейна по T); допуск 1 % от перепада задачи"""
    from scipy.special import i0, i0e, i1, k0, k1
    out = {}
    R, Ta, TR, k = 0.15, 100.0, 500.0, 20.0
    rows_k = [(0.0, k), (1000.0, k)]

    def rim_dir(mesh):
        return {mesh["nid"](2 * mesh["NR"], j): TR for j in range(2 * mesh["nz"] + 1)}

    # 1) сплошной тонкий диск, Bi = h(t/2)/k = 0,005, ребро: θ = θ_R·I0(mr)/I0(mR)
    t, h = 0.004, 50.0
    mesh, NT = _run_fixed(_flat_case(R, t), rows_k, lambda c: (Ta, h), dirichlet_fn=rim_dir)
    m = math.sqrt(2 * h / (k * t))
    err = max(abs(NT[mesh["nid"](i, mesh["nz"])] - (Ta + (TR - Ta) * i0(m * mesh["nodes"][mesh["nid"](i, 0)][0]) / i0(m * R)))
              for i in range(2 * mesh["NR"] + 1)) / (TR - Ta)
    out["bessel_solid"] = dict(what="сплошной диск постоянной толщины, конвекция с граней, T обода задана: I0(mr)/I0(mR)",
                               Bi=h * t / 2 / k, mR=m * R, max_err_rel=err, ok=bool(err <= 0.01))
    # 2) отверстие a = 0,2 R, адиабатное: θ ∝ I0(mr)K1(ma) + K0(mr)I1(ma)
    a_ = 0.2 * R
    mesh, NT = _run_fixed(_flat_case(R, t, r_in=a_), rows_k, lambda c: (Ta, h), dirichlet_fn=rim_dir)
    f = lambda r: i0(m * r) * k1(m * a_) + k0(m * r) * i1(m * a_)  # noqa: E731
    err = max(abs(NT[mesh["nid"](i, mesh["nz"])] - (Ta + (TR - Ta) * f(mesh["nodes"][mesh["nid"](i, 0)][0]) / f(R)))
              for i in range(2 * mesh["NR"] + 1)) / (TR - Ta)
    out["bessel_bore"] = dict(what="диск с адиабатным отверстием 0,2 R: I0(mr)K1(ma) + K0(mr)I1(ma)", mR=m * R, max_err_rel=err,
                              ok=bool(err <= 0.01))
    # 3) обод - теплоотдача H к T_eq (как обод модели): θ = C·I0(mr), C = H·θ_eq/(k·m·I1(mR) + H·I0(mR))
    H, Teq = 400.0, 650.0
    mesh, NT = _run_fixed(_flat_case(R, t), rows_k, lambda c: (Ta, h), rim_film=(Teq, H))
    C = H * (Teq - Ta) / (k * m * i1(m * R) + H * i0(m * R))
    err = max(abs(NT[mesh["nid"](i, mesh["nz"])] - (Ta + C * i0(m * mesh["nodes"][mesh["nid"](i, 0)][0])))
              for i in range(2 * mesh["NR"] + 1)) / (Teq - Ta)
    out["bessel_robin_rim"] = dict(what="обод с теплоотдачей H к T_eq (Робен)", H=H, max_err_rel=err, ok=bool(err <= 0.01))
    # 4) толстый диск, Bi = 0,1: точный ряд θ = Σ A_n I0(λ_n r) cos(λ_n z), λ tg(λ t/2) = h/k
    t2, h2 = 0.04, 100.0
    mesh, NT = _run_fixed(_flat_case(R, t2, nr=80, nz=12), rows_k, lambda c: (Ta, h2), dirichlet_fn=rim_dir)
    from scipy.optimize import brentq
    bh, Bi = t2 / 2, h2 / k
    lams = [brentq(lambda L: L * math.tan(L * bh) - Bi, (n * math.pi + 1e-9) / bh, ((n + 0.5) * math.pi - 1e-9) / bh)
            for n in range(60)]

    def series(r, z):
        s = 0.0
        for L in lams:
            An = (math.sin(L * bh) / L) / (bh / 2 + math.sin(2 * L * bh) / (4 * L))
            x = L * r
            s += An * (i0e(x) / i0e(L * R)) * math.exp(x - L * R) * math.cos(L * z)    # I0(λr)/I0(λR) без переполнения
        return Ta + (TR - Ta) * s
    pts = [(i, j) for i in range(0, 2 * mesh["NR"] - 3, 8) for j in (0, mesh["nz"], 2 * mesh["nz"])]
    errs = [abs(NT[mesh["nid"](i, j)] - series(mesh["nodes"][mesh["nid"](i, j)][0], mesh["nodes"][mesh["nid"](i, j)][1]))
            for i, j in pts]
    err = max(errs) / (TR - Ta)
    fin = Ta + (TR - Ta) * i0(math.sqrt(2 * h2 / (k * t2)) * 0.5 * R) / i0(math.sqrt(2 * h2 / (k * t2)) * R)
    out["series_2d_thick"] = dict(what="толстый диск Bi = 0,1: точный двумерный ряд (60 членов), узлы средней плоскости и граней "
                                       "до r = R − 2 шага", Bi=h2 * bh / k, max_err_rel=err, ok=bool(err <= 0.01),
                                  fin_vs_series_at_half_R_K=fin - series(0.5 * R, 0.0))
    # 5) k(T) линейна: кольцо без конвекции, T заданы на отверстии и ободе; преобразование Кирхгофа Φ(T) = ∫k dT линейна по ln r
    k0_, kb = 12.0, 0.02
    rows_kt = [(T, k0_ + kb * T) for T in (0.0, 1000.0)]
    a5, T1, T2 = 0.03, 300.0, 700.0

    def dir2(mesh):
        dd = {mesh["nid"](2 * mesh["NR"], j): T2 for j in range(2 * mesh["nz"] + 1)}
        dd.update({mesh["nid"](0, j): T1 for j in range(2 * mesh["nz"] + 1)})
        return dd
    mesh, NT = _run_fixed(_flat_case(R, 0.01, r_in=a5, nr=40, nz=2), rows_kt, lambda c: None, dirichlet_fn=dir2, T_init=500.0)
    Phi = lambda T: k0_ * T + 0.5 * kb * T * T  # noqa: E731

    def T_an(r):
        P = Phi(T1) + (Phi(T2) - Phi(T1)) * math.log(r / a5) / math.log(R / a5)
        return (-k0_ + math.sqrt(k0_ * k0_ + 2 * kb * P)) / kb
    err = max(abs(NT[mesh["nid"](i, mesh["nz"])] - T_an(mesh["nodes"][mesh["nid"](i, 0)][0])) for i in range(2 * mesh["NR"] + 1))
    out["kirchhoff_kT"] = dict(what="k(T) = 12 + 0,02·T, кольцо 0,03-0,15 м, 300 -> 700 °C: Кирхгоф", max_err_rel=err / (T2 - T1),
                               ok=bool(err / (T2 - T1) <= 0.01))
    # 6) воздух: марш по полосам (точное экспоненциальное решение на полосе, трение S включено) против численного интегрирования
    #    той же задачи на каждой полосе: m·cp·dT0/dA = S/A − h·(T0 + Δ − Tw), RK4, 400 шагов (h, Δ, S, cp - как в марше: свойства
    #    при T0 входа полосы). Проверяются решение на полосе, T на выходе, T_ref плёнки (средняя T0 + Δ) и тепло полосы
    case = _flat_case(R, t)
    _, mesh = _mesh(case)
    cols, _ = _faces(mesh)
    m_air, Om_ = 0.02, 1500.0
    Tw = {c["c"]: 400.0 + 300.0 * (c["rm"] / R) ** 2 for c in cols}
    bands, _ = march_air(dict(m_face_kg_s=m_air, p_cav_Pa=3e5, T_cool_C=300.0), cols, Tw, Om_, R)
    T0 = 300.0
    e_out = e_ref = e_q = 0.0
    for bd in bands:
        cp = cp_air(T0 + 273.15)
        hh, dl, S, A = bd["h"], bd["dlt"], bd["S_W"], bd["A"]
        f = lambda T: (S / A - hh * (T + dl - Tw[bd["c"]])) / (m_air * cp)  # noqa: E731
        n, T, I = 400, T0, 0.0
        dA = A / n
        for _ in range(n):
            s1 = f(T)
            s2 = f(T + 0.5 * dA * s1)
            s3 = f(T + 0.5 * dA * s2)
            s4 = f(T + dA * s3)
            Tn = T + dA * (s1 + 2 * s2 + 2 * s3 + s4) / 6
            I += 0.5 * (T + Tn) * dA
            T = Tn
        T_ref = I / A + dl
        q = hh * A * (Tw[bd["c"]] - T_ref)
        e_out = max(e_out, abs(bd["T0_out_C"] - T))
        e_ref = max(e_ref, abs(bd["T_ref_C"] - T_ref))
        e_q = max(e_q, abs(bd["q_disc_to_air_W"] - q) / max(abs(q), 1.0))
        T0 = T
    span = max(Tw.values()) - 300.0
    out["air_band_ode"] = dict(what="марш воздуха по полосам с трением против RK4 той же задачи на каждой полосе: T0 выхода, T_ref "
                                    "плёнки, тепло полосы", max_err_rel=max(e_out / span, e_ref / span, e_q), T_out_err_K=e_out,
                               T_ref_err_K=e_ref, q_err_rel=e_q, ok=bool(max(e_out / span, e_ref / span, e_q) <= 0.01))
    # 7) ребро обода с двумя сторонами (h1, T1 и h2, T2), концы ребра: основание T_b, конец T_p - конечные разности 1D (4000
    #    узлов) против Робена rim_fin: тепло в основание kφ·dT/dx = H·(T_eq − T_b) при двух T_b
    krow_c = [(0.0, 20.0), (1000.0, 20.0)]
    bcf = dict(T_platform_C=650.0, L_att_m=0.012, phi_att=0.35, t_att_m=0.02)
    sides = [(800.0, 350.0), (200.0, 420.0)]
    fin = rim_fin(bcf, sides, krow_c, 500.0)
    kf = 20.0 * 0.35
    errs = []
    for Tb in (450.0, 600.0):
        N = 4000
        x = np.linspace(0.0, bcf["L_att_m"], N + 1)
        dx = x[1] - x[0]
        hs = sum(h for h, _ in sides)
        Tinf = sum(h * T for h, T in sides) / hs
        mm = hs / (kf * bcf["t_att_m"])
        from scipy.sparse import diags
        from scipy.sparse.linalg import spsolve
        main = np.full(N - 1, -2.0 / dx ** 2 - mm)
        off = np.full(N - 2, 1.0 / dx ** 2)
        rhs = np.full(N - 1, -mm * Tinf)
        rhs[0] -= Tb / dx ** 2
        rhs[-1] -= bcf["T_platform_C"] / dx ** 2
        Ti = spsolve(diags([off, main, off], [-1, 0, 1], format="csc"), rhs)
        Tx = np.concatenate([[Tb], Ti, [bcf["T_platform_C"]]])
        q_fd = kf * (-3 * Tx[0] + 4 * Tx[1] - Tx[2]) / (2 * dx)
        q_r = fin["H"] * (fin["T_eq_C"] - Tb)
        errs.append(abs(q_fd - q_r) / abs(q_r))
    out["rim_fin_fd"] = dict(what="ребро обода, две стороны с разными h и T_ref: 1D конечные разности против Робена (H, T_eq) при "
                                  "T_b 450 и 600 °C", max_err_rel=max(errs), mL=fin["mL"], ok=bool(max(errs) <= 0.01))
    out["all_ok"] = all(v["ok"] for v in out.values() if isinstance(v, dict))
    return out


# ============================================================================ проба: 4 диска пробы v3.1

PROBE_CASES = os.path.join(FUNNEL, "l2_cases_probe_v31_KV-3.json")
PROBE_TOP50 = os.path.join(FUNNEL, "aws", "l1_v3", "funnel_l1_top50_KV-3_m3900.json")
PROBE_IDS = ("r01_j131:pt_disc", "r19_j3459:pt_disc", "r01_j131:turb_disc", "r02_j72:turb_disc")
# чувствительности пробы (h × 0,5 и «обод горячее» - в огибающей d9 каждого диска): mult - множители bc или особые («sym» -
# симметричное деление расхода ротора v1.0, «tcool1» - воздух за 1-й ступенью компрессора); only - к каким дискам; purge - поле
# с продувкой или малая утечка; holes - сплошной / с отверстием
PROBE_SENS = {
    "h_x2": dict(mult=dict(h_mult=2.0)),
    "phi_0.2": dict(mult=dict(phi_att=0.2), only="firtree"),
    "k_x1.2": dict(mult=dict(k_mult=1.2, k_fin_mult=1.2)),
    "k_disc_x1.2": dict(mult=dict(k_mult=1.2)),
    "flow_x2": dict(mult=dict(flow_mult=2.0)),
    "flow_sym": dict(mult="sym", only="cooled_rotor"),
    "tcool_stage1": dict(mult="tcool1", holes=("solid", "bore")),
    "ingress_50": dict(mult=dict(rim_side_ingress=0.5)),
    "cm_x0.5": dict(mult=dict(cm_mult=0.5), purge=False),
}

# открытые данные о перепаде обод - ступица (порядок величины; статус - у каждой строки)
OPEN_DATA = [
    dict(what="диски ТВД авиадвигателей: ступица обычно ниже 1200 °F (649 °C), обод часто выше 1200 °F; расточка - обычно ниже "
              "1000 °F (538 °C)", dT_rim_bore_K=">= ~110 (по разности 1200 и 1000 °F)",
         source="патенты США по дисковым сплавам (US 6521175 и др.), https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/6521175",
         status="по выдержке поиска (04.12.2026), документ не открывался; авиационные диски с охлаждением расточки"),
    dict(what="стенд термообработки диска с двумя структурами: перепад расточка - обод больше 250 °F (139 K) держали > 3 ч в "
              "стационаре", dT_rim_bore_K="> 139 (стенд, не двигатель)",
         source="US 6478896, https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/6478896",
         status="по выдержке поиска; это не эксплуатационное поле, а достижимый перепад при принудительном охлаждении расточки"),
    dict(what="NASA, охлаждение ротора турбины: внутренние градиенты температуры диска от расхода охлаждающего воздуха",
         dT_rim_bore_K="чисел в выдержке нет", source="https://ntrs.nasa.gov/api/citations/19730065470/downloads/19730065470.pdf",
         status="по выдержке поиска, ntrs.nasa.gov из сессии закрыт"),
    dict(what="перепады обод - ступица дисков малых ГТУ и турбокомпрессоров в открытых статьях с числами не найдены (поиск "
              "04.12.2026; сайты статей из сессии закрыты: www.mechanics-industry.org, flore.unifi.it не разрешаются)",
         dT_rim_bore_K=None, source=None, status="не найдено"),
]


def cmd_selfcheck(a):
    r = selfcheck()
    print(json.dumps(r, ensure_ascii=False, indent=1, default=_jd))
    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            json.dump(r, fh, ensure_ascii=False, indent=1, default=_jd)
    return 0 if r["all_ok"] else 1


def mesh_check(item, v, tmp):
    """сходимость теплового поля по сетке: 40×6, 80×12 (как уровень 2), 160×24 - перепад и средняя температура"""
    out = {}
    for nr, nz in ((40, 6), (80, 12), (160, 24)):
        c = dict(item["case"], mesh=dict(nr=nr, nz=nz))
        res = solve(c, bc_from_variant(c, v, item["id"], True), workdir=os.path.join(tmp, f"mesh_{nr}x{nz}"))
        out[f"{nr}x{nz}"] = {k: res["summary"][k] for k in ("T_rim_mid_C", "T_hub_mid_C", "dT_rim_hub_K", "T_mean_area_C", "T_max_C")}
        out[f"{nr}x{nz}"].update(fe_balance=res["quality"]["fe_balance"], air_balance=res["quality"]["air_balance"])
    a, b = out["80x12"], out["160x24"]
    out["dT_change_80_to_160_K"] = b["dT_rim_hub_K"] - a["dT_rim_hub_K"]
    out["T_mean_change_80_to_160_K"] = b["T_mean_area_C"] - a["T_mean_area_C"]
    return out


def cmd_probe(a):
    t0 = time.time()
    sha0 = code_sha()                                  # на старте: итог связан с запущенным кодом (проверка в конце)
    doc = json.load(open(a.cases or PROBE_CASES, encoding="utf-8"))
    V = _variants_l1(a.top50 or PROBE_TOP50)
    items = {x["item"]["id"]: x for x in axial_items(doc)}
    ids = a.ids.split(",") if a.ids else list(PROBE_IDS)
    tmp = a.tmp or tempfile.mkdtemp(prefix="disc_th_probe_")
    os.makedirs(tmp, exist_ok=True)
    sc = selfcheck()
    print("самопроверка:", "все в допуске" if sc["all_ok"] else "ЕСТЬ ОТКАЗ", flush=True)

    def one(did):
        x = items[did]
        return run_disc(x["item"], x["bore"], V[x["variant"]], os.path.join(tmp, did.replace(":", "_")), sens=PROBE_SENS)
    with ThreadPoolExecutor(max(1, min(2, a.workers))) as ex:          # машина общая: не больше 2 потоков
        discs = list(ex.map(one, ids))
    mc = mesh_check(items[ids[0]]["item"], V[items[ids[0]]["variant"]], os.path.join(tmp, "mesh"))
    sha1 = code_sha()
    res = dict(title="поле температур дисков осевых ступеней: тепловой расчёт CalculiX против допущения 200 K (проба v3.1, 4 диска)",
               date=datetime.date.today().isoformat(), status="оценка", module=_rel(__file__), version=VERSION,
               software=f"CalculiX {DK.ccx_version()}, python {sys.version.split()[0]}, numpy {np.__version__}",
               cases=_rel(a.cases or PROBE_CASES), cases_sha256=_sha(a.cases or PROBE_CASES),
               top50=_rel(a.top50 or PROBE_TOP50), top50_sha256=_sha(a.top50 or PROBE_TOP50), code_sha256=sha0,
               code_changed_during_run=(sha1 != sha0), criteria=criteria(),
               columns=dict(COLUMNS), selfcheck=sc, mesh_check=dict(disc=ids[0], **mc), summary=summarize(discs),
               timing=dict(seconds_base_max=max(d["seconds_base"] for d in discs), cpu_py_s_max=max(d["cpu_py_s"] for d in discs),
                           note="seconds_base - стена диска без чувствительностей (общий перегруженный контейнер, 2 потока); "
                                "cpu_py_s - thread_time Python диска (под GIL - последовательно, d8)"),
               open_data=OPEN_DATA, decisions=DECISIONS, sources=SOURCES, probe_sens=PROBE_SENS,
               conductivity={k: {kk: vv for kk, vv in t.items()} for k, t in K_TABLES.items()},
               constants=dict(GAMMA_G=GAMMA_G, DP_COMB=DP_COMB, L_ATT_DM=L_ATT_DM, PHI_FIRTREE=PHI_FIRTREE,
                              PHI_FIRTREE_HI=PHI_FIRTREE_HI, RIM_SIDE_H_HI=RIM_SIDE_H_HI, H_ENV=H_ENV, PURGE_DEFAULT=PURGE_DEFAULT,
                              LEAK_NOPURGE=LEAK_NOPURGE, R_FEED=R_FEED, NU_FD_T=NU_FD_T, NU_FD_N=NU_FD_N, NU_FD_L=NU_FD_L,
                              RE_TRANS=RE_TRANS, CM_FD=CM_FD, CW_FD=CW_FD, PONCET=PONCET, RANGE=RANGE, AIR_BAL_LIMIT=AIR_BAL_LIMIT,
                              FE_BAL_LIMIT=FE_BAL_LIMIT),
               workers=min(2, a.workers), seconds=round(time.time() - t0, 1), discs=discs)
    out = a.out or os.path.join(HERE, "disc_thermal_results.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=_jd)
    for d in discs:
        th = d["thermal"].get("solid_purge", {}).get("summary", {})
        mr, mc_, ma, mi = (d["mech"].get(k, {}) for k in ("robust_solid_purge", "computed_solid_purge", "assume200_solid", "iso_solid"))
        print(f"{d['id']}: обод {th.get('T_rim_mid_C', float('nan')):.0f} °C (допущение {d['T_rim_assumed_C']:.0f}), "
              f"ступица {th.get('T_hub_mid_C', float('nan')):.0f}, перепад {th.get('dT_rim_hub_K', float('nan')):.0f} K; ресурс: "
              f"огибающая {mr.get('life_local_h')} ({mr.get('life_governed_by')}), центральная {mc_.get('life_local_h')}, "
              f"200 K {ma.get('life_local_h')}, изотерм. {mi.get('life_local_h')}; ошибки {d['errors'] or 'нет'}")
    print("записано:", out, f"({res['seconds']} с)")
    if sha1 != sha0:
        print("ВНИМАНИЕ: код изменился за время пробы - флаг code_changed_during_run")
        return 3
    return 0 if sc["all_ok"] and not any(d["errors"] for d in discs) else 1


# ============================================================================ задание AWS


def cmd_make_jobs(a):
    doc = json.load(open(a.cases, encoding="utf-8"))
    items = axial_items(doc)
    per = {k: [x for x in items if shard_of(x, a.shards) == k] for k in range(a.shards)}
    if a.shards < 10:
        raise SystemExit("частей должно быть не меньше 10 (дробление прогона)")
    t_disc = float(a.t_disc_s)
    t_py = float(a.t_py_s)
    sha = code_sha()
    files = dict(sha)
    files[_rel(a.cases)] = _sha(a.cases)
    files[_rel(a.top50)] = _sha(a.top50)
    check = ("printf '%s  %s\\n' " + " ".join(f"{h} {p}" for p, h in files.items())
             + " | sha256sum --check --strict --quiet - || { echo 'отказ: код или задания в клоне ветки не те, что при сборке файла "
               "задач (input.code_sha256) - закоммитить, запушить, пересобрать disc_thermal.py make-jobs'; exit 1; }")
    setup = [check, "apt-get update -q",
             "apt-get install -y -q --no-install-recommends python3 python3-venv calculix-ccx libgomp1 ca-certificates",
             "python3 -m venv /opt/venv",
             "/opt/venv/bin/pip install -q --no-cache-dir numpy==2.5.3 scipy==1.18.1",
             "/opt/venv/bin/python -c 'import numpy, scipy; print(\"py ok\", numpy.__version__, scipy.__version__)'",
             "ccx -v || true"]
    groups = [list(range(m, a.shards, a.machines)) for m in range(a.machines)]
    jobs, mach = [], []
    for m, ks in enumerate(groups):
        n = sum(len(per[k]) for k in ks)
        # 64 потока: волны по 64 диска (стена диска × 2) или Python всех дисков машины под одним GIL (× 1,5) - что дольше (d8)
        pool_wave, pool_gil = math.ceil(n / 64) * t_disc * 2 / 60, n * t_py * 1.5 / 60
        pool_min = max(pool_wave, pool_gil)
        exp_min = 4.0 + 3.0 + pool_min                # загрузка машины + apt/venv + пул
        mach.append(dict(job=f"disc-thermal-l2v31-m{m}", shards=ks, discs=n, pool_wave_min=round(pool_wave, 2),
                         pool_gil_min=round(pool_gil, 2), minutes_expected=round(exp_min, 1)))
        cmd = (f"/opt/venv/bin/python routes/gtu/platform/fea/disc_thermal.py run --cases {_rel(a.cases)} --top50 {_rel(a.top50)} "
               f"--shards {a.shards} --shard {','.join(map(str, ks))} --workers \"$NPROC\" --out \"$GTU_OUT\"\nrc=$?\n"
               "ls -l \"$GTU_OUT\" > \"$GTU_OUT/_parts_list.txt\"\nexit $rc")
        jobs.append(dict(name=f"disc-thermal-l2v31-m{m}", container="ubuntu:24.04", container_setup=setup,
                         max_min=int(max(30, math.ceil(1.5 * (exp_min + 8)))), command=cmd))
    mh = sum(x["minutes_expected"] for x in mach) / 60
    res = dict(
        _comment=("Тепловой расчёт дисков осевых ступеней (disc_thermal.py) и прочность по рассчитанному полю против допущения 200 K "
                  "и изотермического, задания уровня 2 v3.1. Раннер берёт только defaults и jobs. Сгенерировано disc_thermal.py "
                  "make-jobs; правки - в нём. НЕ ЗАПУСКАЛОСЬ."),
        defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=30),
        jobs=jobs,
        input=dict(cases=_rel(a.cases), cases_sha256=_sha(a.cases), top50=_rel(a.top50), top50_sha256=_sha(a.top50),
                   code_sha256=sha, module_version=VERSION),
        gates=dict(rule="все пункты - до runner.py run --live",
                   code=dict(check="первая строка container_setup: sha256sum --check по input.code_sha256, заданиям и отбору L1",
                             need="закоммитить и запушить в ветку файлы input.code_sha256 в этом виде (управляющая сессия). В проверку "
                                  "входят и funnel_l2.py, strength_l1.py, make_model.py: подключение disc_thermal к funnel_l2.py (или "
                                  "любая правка этих файлов и disc_thermal.py) меняет sha256 - после неё задание пересобрать "
                                  "disc_thermal.py make-jobs, иначе машина остановится на первой строке"),
                   probe=dict(file="routes/gtu/platform/fea/disc_thermal_results.json",
                              need="самопроверка all_ok и проба 4 дисков без ошибок - до запуска"),
                   decisions=[d["id"] + ": " + d["what"] for d in DECISIONS]),
        merge=dict(commands=[f"python3 routes/gtu/platform/fea/disc_thermal.py merge --cases {_rel(a.cases)} --in "
                             + " ".join(f"routes/gtu/platform/aws/runs/<run_id>/disc-thermal-l2v31-m{m}" for m in range(a.machines))
                             + f" --shards {a.shards} --out routes/gtu/platform/fea/disc_thermal_l2v31_results.json"],
                   where="итог - routes/gtu/platform/fea/disc_thermal_l2v31_results.json; полнота - все диски ровно по разу, один "
                         "code_sha256 (иначе код 2)"),
        criteria=[f"полнота: {len(items)} дисков осевых ступеней ({sum(disc_kind(x['item']['id']) == 'turb' for x in items)} турбин "
                  f"газогенератора, {sum(disc_kind(x['item']['id']) == 'pt' for x in items)} силовых турбин) ровно по разу",
                  "ворота теплового расчёта (quality.passed): внешние итерации сошлись, сохранение МКЭ (обод - грани) < 1 %, "
                  "замыкание по воздуху (тепло воздуха полос - тепло граней по ccx) < 1 %; диск с непройденными воротами - "
                  "pass None, merge - код 2",
                  "колонки по каждому диску: огибающая d9 (центральная, обод горячее, h × 0,5), рассчитанное поле с продувкой и "
                  "малая утечка, допущение 200 K, изотермический - сплошной и с отверстием 0,2 R; запас при 120 % и ресурс "
                  "life_local_h - по funnel_l2.PASS (criteria()), дополнительно equilibrium_ok",
                  "в вердикт уровня 2 колонки не входят до подключения управляющей сессией (DECISIONS d1, d9)"],
        estimate=dict(level="L2 v3.1, диски осевых ступеней", discs=len(items), shards=a.shards, machines=a.machines,
                      per_shard=[dict(shard=k, discs=len(per[k])) for k in range(a.shards)], per_machine=mach,
                      t_disc_s=dict(value=t_disc, basis="проба disc_thermal_results.json: наибольшее seconds_base диска (8 тепловых "
                                                        "+ 12 механических расчётов, без чувствительности) на общем перегруженном "
                                                        "контейнере, 2 потока"),
                      t_py_s=dict(value=t_py, basis="проба: наибольшее cpu_py_s диска (thread_time Python, под GIL - "
                                                    "последовательно)"),
                      ccx_runs_per_disc="8 тепловых полей (с продувкой, огибающая rimhi/hx05, малая утечка; сплошной и с отверстием) "
                                        "× (5-20 итераций ccx) + 12 механических disk.py",
                      machine_hours=round(mh, 3), usd_spot_expected=round(mh * 0.75, 2),
                      formula="машина = загрузка 4 мин + apt/venv 3 мин + max(волны по 64 диска × время диска × 2, диски × "
                              "Python диска × 1,5); сторож = max(30, 1,5 × (по плану + 8)) мин"))
    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    if a.plan_check:
        runner = os.path.join(GTU, "platform", "aws", "runner.py")
        cmd = [sys.executable, runner, "plan", a.out, "--branch", a.branch, "--assume-price", "0.748",
               "--assume-zone-prices", "us-east-1a=0.955,us-east-1b=0.748,us-east-1c=0.706"]
        pr = subprocess.run(cmd, capture_output=True, text=True, cwd=REPO, timeout=300)
        res["plan_check"] = dict(command="python3 routes/gtu/platform/aws/runner.py plan " + _rel(a.out) + " " + " ".join(cmd[4:]),
                                 exit_code=pr.returncode, lines=[x for x in (pr.stdout + pr.stderr).splitlines() if x.strip()][-30:],
                                 note="без обращения к AWS (plan); цены зон - допущение, как у jobs_l2_v31_fea.json")
        with open(a.out, "w", encoding="utf-8") as fh:
            json.dump(res, fh, ensure_ascii=False, indent=1)
        print("\n".join(res["plan_check"]["lines"]))
        print("plan: код", pr.returncode)
    print(f"записано: {a.out}; дисков {len(items)}, частей {a.shards}, машин {a.machines}")
    return 0


# ============================================================================ CLI


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("selfcheck")
    s.add_argument("--out")
    s = sub.add_parser("probe")
    s.add_argument("--cases")
    s.add_argument("--top50")
    s.add_argument("--ids", help="через запятую; по умолчанию PROBE_IDS")
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--tmp")
    s.add_argument("--out")
    s = sub.add_parser("run")
    s.add_argument("--cases", required=True)
    s.add_argument("--top50", required=True)
    s.add_argument("--shards", type=int, required=True)
    s.add_argument("--shard", required=True)
    s.add_argument("--workers", type=int, default=int(os.environ.get("NPROC", "1") or 1))
    s.add_argument("--out", default=os.environ.get("GTU_OUT", "."))
    s.add_argument("--tmp")
    s = sub.add_parser("merge")
    s.add_argument("--cases", required=True)
    s.add_argument("--in", dest="inp", nargs="+", required=True)
    s.add_argument("--shards", type=int, required=True)
    s.add_argument("--out", required=True)
    s = sub.add_parser("make-jobs")
    s.add_argument("--cases", required=True)
    s.add_argument("--top50", required=True)
    s.add_argument("--shards", type=int, default=10)
    s.add_argument("--machines", type=int, default=2)
    s.add_argument("--t-disc-s", default="60")
    s.add_argument("--t-py-s", default="10")
    s.add_argument("--out", required=True)
    s.add_argument("--plan-check", action="store_true")
    s.add_argument("--branch", default="claude/lucid-allen-yvps5d")
    a = ap.parse_args(argv)
    return dict(selfcheck=cmd_selfcheck, probe=cmd_probe, run=cmd_run, merge=cmd_merge, **{"make-jobs": cmd_make_jobs})[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
