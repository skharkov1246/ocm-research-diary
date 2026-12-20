#!/usr/bin/env python3
"""Разбор пробы 3 калибровки v3 Sandia D (README камеры, «Калибровка v3», «Проба 3»; пакет jobs_calib_v3_probe3.json,
make_jobs_l123.py --only calib_v3_probe3): вердикт «срыв» каждого варианта R0, R1, R3-R5, R7-R11 (записан до прогона,
разбор A пробы 2; R6 - в пробу 4; R2 = Q1 + Q2 + Q3 снят в круге 4 - диагноз моды оси заменил правило 4 пробы 2, R11 -
демпфирование LTS, H5), строгие ворота G1-G7 пробы 2 рядом, причина окончания счёта, мода периода 2 в осевом ряду
(axis_mode - флаг механизма у каждого варианта), счёт по воротам и правило волны A пробы 3 (wave_a_rule3).

Разбор журнала - функции sandiaD_probe_digest.py (проба 2; её вывод не меняется - test_probe2_digest_output_unchanged
против замороженной копии calib_aws/20261207T032543Z-6ec0/sandiaD_probe_digest_8fd6da0.py).
Отличия пробы 3:
- начало счёта с химией - times.chemistry_from из _variant.json варианта (холодный старт: --cold, не 5000);
- переходный участок - от него: отображённый старт - 10 итераций (как 5001-5010 пробы 2); холодный старт - 300 итераций
  воспламенения (alphaTemp 0,05 позволяет около 90 K за итерацию - оценка) для строгих ворот;
- признаки срыва (числовые): K1 FOAM FATAL или printStack (в том числе в фазе без химии, log.reactingFoam.cold) - на любой
  итерации; K6 Tmax ≥ 2999 K или nan, K7 max|U| ≥ 1000 м/с (fieldMinMax, --diag) - после первых 10; K3 bounding
  k|epsilon, K4 невязка p первого корректора > 0,5, K5 Flow min < 1e-7 с - после первых 10, у холодного старта - после
  300 итераций воспламенения (раньше - ignition_marks, не срыв). Холодный старт (R1, круг 4): K3 и K4 и после 300
  итераций - флаги (cold_flags: итерация, поле, min), не срыв; срыв R1 - только K1, K5, K6, K7 (FATAL, Tmax, |U| - разнос
  счёта). K2 - код выхода 30 или 31 в фазе счёта (cold, hot, reconstruct) при n_hot > 0 - признак окончания, а не
  расхождения: один K2 даёт TERMINATED (с причиной окончания), а не COLLAPSE;
- мода оси (axis_mode, круг 4; проба 2: место max(T) и min(p) у Q0, Q1, Q3 и Q4 - и без химии - через итерацию между
  соседними ячейками осевого ряда): место max(T) или min(p) по fieldMinMax чередуется между двумя ячейками (A, B, A, B:
  каждая итерация не как предыдущая и как позапрошлая) ≥ 10 итераций подряд - флаг механизма у каждого варианта (и в фазе
  без химии); не вердикт;
- круг 5 (проверка круга 4, до прогона): чтения по моде - только по моде в осевом ряду (чередование вне оси - отдельное
  поле off_axis), только при действительном контроле R0, у которого детектор сработал в осевом ряду, и если вариант
  дошёл до серии R0 + 10 итераций (иначе «не определено»); мера моды по значениям (value: серия смены знака первых
  разностей min(p) и max(T), средний |Δ|; amp - половина размаха периода 2 по вторым разностям на итерациях
  chemistry_from + 10 ... + 130 - отношение к R0 на общих итерациях, axis_mode_amplitude); сдвиг срыва против R0
  (collapse_delay: больше +50 итераций - частичный эффект, не опровержение); рост шага LTS по строкам setRDeltaT
  Overall (после демпфирования) и Flow (до) - dt_growth и damping_engaged (потолок демпфирования 1/(1 - X) за итерацию:
  на глобальных экстремумах не достигался - «unlikely», в отдельных ячейках не наблюдаемо);
- вердикт: SETUP - нет _status.json, код постановки (2, 10, 21-28) или код 30/31 вне фазы счёта (decompose, chemcheck -
  проверка словаря химии до счёта); COLLAPSE - есть числовой признак (K1, K3-K7; холодный старт - K1, K5-K7); NO_HOT - код 33 или нет итераций с
  химией; TERMINATED - только K2; холодный старт: SURVIVED - пламя установилось наблюдаемо (flameProbes: первая итерация
  established_iter, где T ≥ 1500 K на оси при z/D 30-45 и вне двух осевых рядов, r ≥ 6,2e-4 м, при z/D 30 и при z/D 45),
  держится до последней выборки и после established_iter ≥ 300 итераций, иначе IGNITION_ONLY; проверка воспламенения
  (ignition_check) - отдельно; остальные: SURVIVED - ≥ 300 итераций после переходного участка, иначе SHORT. Строгие
  ворота G1-G7 (PASS/FAIL/INCONCLUSIVE) - рядом (strict), правилу не нужны;
- причина окончания (termination): End в журнале, мягкий срок, FOAM FATAL, сигнал (printStack, «exited on signal»),
  MPI_ABORT, код постановки, неизвестно; фаза и wall_s из _status.json; FATAL фазы без химии - kind fatal, log_phase cold;
- поправка Pope (R7): правило Q5 пробы 2 и решатель не от root (run.solver_user), строки с skipped/clipped защиты оси,
  nan и в max|S|, и в max|Sp|; код 28 - NOT_RUN (инструменты среды); сборка кода кейса не прошла (Failed wmake, ошибки
  компилятора в dynamicCode) - BUILD_FAIL: исправить C++ и повторить R7, A8/A9 ждут, а не выходят из волны A.
- круг 6 (проверка круга 5, записано до прогона; время записи - коммит; acceptance() и тексты CASES не меняются - их копия
  уже в jobs_calib_v3_probe3.json, с которым запускаются машины; уточнения - ROUND6 и acceptance_round6(), там, где
  расходятся, действуют они): FATAL постановки (до конца первой итерации журнала фазы) - SETUP, не K1 (CONFIG_FATAL);
  SHORT/TERMINATED R3-R5, R11 дальше точки срыва R0 на ≥ 50 итераций - «пережил точку срыва контроля» (PAST_R0);
  ignition_check DOUBT при устойчивых флагах K3/K4 (ICHECK_PERSIST); место начала срыва (ONSET: у входа, вдали от ячеек
  моды - чтение H1/H2/H6 при моде); R3 - оба чтения (шов и выход на m3t не разделены); damping_engaged по глобальным
  экстремумам неинформативен по построению (DAMP_NOTE); R11 - повторная химия в шаге (R11_DOUBLE); разбор одной машины -
  частичный (PARTIAL: контроль R0 на другой машине - сводный разбор по обеим); первым пунктом горячего старта пробы 4 -
  одно демпфирование (PROBE4_H5_DAMP_ONLY).
- круг 7 (проверка круга 6, записано до прогона; ROUND7, acceptance_round7()): место начала срыва - по трассе
  fieldMinMax (ключ, ушедший первым; ONSET); FATAL до первой законченной итерации - по кейсу, причина по виду (IO ERROR -
  постановка, иначе - постановка или мгновенный срыв), R7 - SETUP_FAIL; TERMINATED после ≥ 300 итераций - уровня
  SURVIVED по счёту; R1 SURVIVED при DOUBT - разбор флагов первым; R1 без итога - PROBE4_R1_REPEAT; R11 без
  подтверждённого заявленного - повтор и в толковании; разбор машины - _part.json в корне каталога, в сводном разборе
  машина без кейсов - правила предварительно и повтор половины (PROBE4_REPEAT_HALF).
- круг 8 (проверка круга 7, записано до прогона; ROUND8, acceptance_round8()): журнал с химией без законченной итерации -
  SETUP при любом виде FATAL и у R1 после фазы без химии (CONFIG_FATAL_R8; FATAL до первой строки Time больше не роняет
  разбор), причина setup_pre_time; R7 - SETUP_FAIL при любом FATAL до первой строки Time не о поправке; «пережил точку
  срыва» - только при R0 COLLAPSE, ветка чтения по past_r0_kind (PAST_R0_R8); R1 IGNITION_ONLY: полный холодный старт
  первым только при PASS, SHORT - повтор R1, нет выборки flameProbes - «нет данных зондов» (IGNITION_R8).

Зависимость постановки R1 (круг 7): calib_sandiaD.sh при --init cold зовёт --probe-locations без || true (отказ - код
27), так что этот файл и sandiaD_probe_digest.py, пока идёт проба 3, должны импортироваться python3 контейнера, а вывод
--probe-locations - не меняться (sha256 - ROUND7['probe_locations_sha256'], тест).

  python3 sandiaD_probe3_digest.py --run-dir <каталог пробы> [--out <probe3_results.json>]
  python3 sandiaD_probe3_digest.py --run-dir <каталог прогона с calib-sandiaD-v3-probe3-a и -b> --out <...>/probe3_results.json
      # сводный разбор по обеим машинам - итоговый (на машине - probe3_results_A.json и _B.json, частичные: там
      # _part.json в корне каталога разбора)
  python3 sandiaD_probe3_digest.py --probe-locations    # точки flameProbes для controlDict (calib_sandiaD.sh)
Коды: 0 - записано; 2 - ключи; 3 - нет кейсов пробы (SandiaD3_*_r<число>).

Память (после прогона 2810; не чтение - ROUND6-ROUND8, acceptance*, COLLAPSE, VERDICTS, AXIS_MODE, DAMP, DELAY,
IGNITION_CHECK, CASES и тексты чтений не менялись): журналы - потоком. Прежний read_log собирал список всех строк журнала, а
журнал m3t машины B - 128,7 млн строк (6,45 ГБ без сжатия, замер сессии AWS): список больше 15 ГБ, разбор падал по памяти
(код 137). Теперь read_log даёт LogLines (каждый проход заново открывает и распаковывает файл; строки - те же, что у
прежнего списка), а журнал проходится один раз (scan_log: parse_log, bounding_detail, timescales, fatal_scan, последние 200
строк для termination и cold_summary, строки поправки Pope и сборки) - память не растёт с числом строк. Вывод - прежний байт
в байт (кроме code.sha256 этого файла), плюс ключ верхнего уровня log_stats - диагностика журналов, не чтение:
log_stats.by_variant[вариант].hot|cold - bytes (без сжатия), lines, time_lines, lines_before_first_time,
lines_per_time_step (median, max), top_shapes (8 частых «форм» строки: без префикса ранга «[N] », путь - <path>,
цифры подряд - #, затем первые 48 знаков), shapes_distinct, shapes_exact, shapes_pruned_lines. Путей каталогов в log_stats нет.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import sys
from collections import Counter, deque
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sandiaD_probe_digest as D  # noqa: E402

SCHEMA = "sandiaD_probe3/1"
OUT_NAME = "probe3_results.json"
EXCL = dict(mapped=10, cold=300, collapse=10)     # итераций после chemistry_from: строгие ворота / признаки срыва
SURVIVE_MIN = 300                                  # итераций после переходного участка без признаков срыва
COLLAPSE = [
    dict(id="K1", key="fatal", numeric=True, text="FOAM FATAL или printStack (и в фазе без химии, log.reactingFoam.cold)"),
    dict(id="K2", key="exit", numeric=False, codes=[30, 31],
         text="код выхода 30 (решатель) или 31 (reconstructPar) в фазе счёта при n_hot > 0 - признак окончания: один K2 - "
              "TERMINATED, не COLLAPSE"),
    dict(id="K3", key="bounding", numeric=True, text="bounding k|epsilon"),
    dict(id="K4", key="p0", numeric=True, max=0.5,
         text="невязка p первого корректора > 0,5 (срыв c5d5 - 0,98; G6 строгая - 0,1)"),
    dict(id="K5", key="flow_dt", numeric=True, min=1e-7,
         text="setRDeltaT Flow min < 1e-7 с (норма m3g около 7e-7, срыв 2,05e-8)"),
    dict(id="K6", key="Tmax", numeric=True, max=2999.0, text="Tmax ≥ 2999 K (предел термодинамики 3000 K) или nan"),
    dict(id="K7", key="Umax", numeric=True, max=1000.0,
         text="max|U| ≥ 1000 м/с или nan (fieldMinMax max(mag(U)), --diag; струя 49,6 м/с - разнос счёта)"),
]
NUMERIC = tuple(x["id"] for x in COLLAPSE if x["numeric"])
IGNITION_DEFER = ("K3", "K4", "K5")    # холодный старт: эти - после EXCL['cold'], раньше - ignition_marks (не срыв)
# холодный старт (R1, круг 4): срыв - только разнос счёта; K3 и K4 после воспламенения - флаги (cold_flags), не срыв:
# переходные bounding и скачки невязки p при проходе фронта по растянутой оси m3g (тысячи итераций; журнала холодного
# старта fdab с химией в репозитории нет - как часто они бывают, не проверить) иначе отняли бы правило 1 и пробу 4
COLD_COLLAPSE = ("K1", "K5", "K6", "K7")
COLD_FLAGS = ("K3", "K4")
# мода периода 2 в осевом ряду (круг 4; probe2_results.json 6ec0, diag_trace_before): место max(T) чередуется через
# итерацию между соседними ячейками осевого ряда (x 2,07e-4 м; z 0,2910 и 0,2879 у Q0, Q1, Q3; 0,2879 и 0,2849 у Q4 -
# без химии), min(p) - так же (z 0,4762 и 0,4713; у Q3 и Q4 - 0,4665 и 0,4713), размах около 20 Па; у Q2 (m2p) - нет.
# Флаг - не вердикт: COLLAPSE R3/R4/R5 при флаге не опровергает H2/H1/H6 (мода оси не устранена)
# Порог сдвига min(p) у R3 - 10 мм (две ячейки): пара min(p) Q3 сдвинута против Q0 на одну ячейку (4,8 мм) без переноса
# выхода. Детектор на трассах пробы 2 (diag_trace_before - 11 итераций до первого нарушения): Q1 max(T) 10, Q3 min(p) 10,
# Q4 11 и 11 - флаг; Q0 - 7 (мода с начала трассы 5126 рвётся на 5133, за 3 итерации до срыва), Q2 - нет
AXIS_MODE = dict(keys=("max(T)", "min(p)"), min_iters=10, round_m=1e-9, axis_r_max_m=6.2e-4, upstream_dz_m=0.010,
                 amp_span=[10, 130],
                 p2_ref=dict(source="probe2_results.json (6ec0): Q0 diag_trace_before 5126-5132",
                             x_m=2.073946897e-4, max_T_z=[0.2879389799, 0.2910356205],
                             min_p_z=[0.4712819004, 0.4761592804]),
                 text="мода оси (флаг механизма, не вердикт): место max(T) или min(p) по fieldMinMax чередуется между "
                      "двумя ячейками (A, B, A, B: каждая итерация не как предыдущая и как позапрошлая) ≥ 10 итераций "
                      "подряд; мода оси - обе ячейки при r < 6,2e-4 м (axis_row), чередование вне оси - отдельно "
                      "(off_axis), чтениям не служит; COLLAPSE R3, R4, R5 при моде оси не опровергает H2, H1, H6 (мода не "
                      "устранена); «без моды» читается, только если контроль R0 действителен, у R0 мода оси есть и "
                      "вариант дошёл до первой итерации серии R0 + 10, иначе - «не определено»; у R3 мода min(p) "
                      "исчезла (при тех же условиях) или сместилась вверх по потоку больше чем на 10 мм (две ячейки) "
                      "против R0 (или пробы 2) - приписывается выходу, а не шву; вниз по потоку больше 10 мм - к выходу, "
                      "чтение не записано, вывода нет; мера по значениям (value, amp на итерациях chemistry_from + "
                      "10 ... + 130) - сравнение размаха с R0 на общих итерациях (axis_mode_amplitude)")
# сдвиг срыва против R0 (круг 5, записано до прогона): R3, R4, R5, R11 сорвались позже первого признака срыва R0 больше
# чем на 50 итераций - частичный эффект изменения (срыв отложен), не опровержение его гипотезы
DELAY = dict(iters=50, ids=("R3", "R4", "R5", "R11"),
             text="сдвиг срыва Δ = first_collapse.iter - первый признак срыва R0 (R3, R4, R5, R11): Δ > +50 итераций - "
                  "частичный эффект (срыв отложен), не опровержение; Δ ≤ +50 - срыв на месте")
# демпфирование LTS (круг 5): setRDeltaT.H reactingFoam (v2512) - rDeltaT = max(rDeltaT, (1 - X) rDeltaT0) после
# сглаживания, с третьей итерации после старта: шаг ячейки растёт не больше чем в 1/(1 - X) раз за итерацию (0,5 - ×2;
# 1 - без демпфирования), уменьшение не ограничено. Наблюдаемое - строки «Overall» (после демпфирования) и «Flow» (до):
# отношение min и max шага к прошлой итерации. Каждая ячейка растёт не больше ×1/(1 - X) - глобальный min и max тоже;
# отношение Overall не подходит к потолку (≥ 0,95 потолка) ни разу - на глобальных экстремумах демпфирование не
# работало (damping_engaged «unlikely»; в отдельных ячейках - не наблюдаемо без rDeltaT в fieldMinMax)
DAMP = dict(near=0.95, ref_cap=2.0, skip_first=2,
            text="рост шага LTS (dt_growth): строки setRDeltaT Overall (после демпфирования) и Flow (до) - наибольшее "
                 "отношение min и max шага к прошлой итерации (первые 2 итерации после старта - без демпфирования, не в "
                 "счёт); потолок демпфирования 1/(1 - X) за итерацию (X = rDeltaTDampingCoeff; 0,5 - ×2); damping_engaged "
                 "- possible (отношение Overall ≥ 0,95 потолка хоть раз), unlikely (ни разу: на глобальных экстремумах "
                 "не работало, в отдельных ячейках не наблюдаемо), n/a (X = 1), None (строк Overall нет); у вариантов "
                 "без демпфирования - число итераций с отношением ≥ 2 (сработал бы ли потолок ×2)")
SOLVE_PHASES = ("cold", "hot", "reconstruct")      # код 30/31 вне них - постановка (decompose, chemcheck)
SETUP_CODES = [2, 10, 21, 22, 23, 24, 25, 26, 27, 28]
FDAB_REL = "calib_aws/20261203T221510Z-fdab/calib-sandiaD/SandiaD_C1_1.44"
# Пламя холодного старта (пересмотр 10.12.2026, круг 2; прежняя оценка снизу 1774 = 266 рядов / maxCo 0,15 занижала в
# разы). Замер - записи fdab (m1 учебника, тот же шаблон и химия, химия с 1500, запись каждые 100; m1_flame_writes, второй
# способ - test_probe3_flame_constants): T оси при z/D 30-45 ≥ 1500 K - между 2200 и 2300 итерациями с химией (1341 и
# 1978 K), вне осевого ряда при z/D 30 - между 2200 и 2300, при z/D 45 - между 2400 и 2500; всё вместе - запись 2500;
# горячий газ (T > 1500 K) до z 0,371 м - запись 2600 (0,3744 м). Между 2000 и 2600 фронт шёл около 20 итераций на ряд
# m1, до 2000 - около 80 (не 6,7 = 1/maxCo). Пересчёт на m3g (оценка): по рядам до z/D 45 (локальный шаг LTS ~ Δz по
# числу Куранта; m3g 253, m1 51) - ×4,96, 12 400 итераций; по радиальной ячейке оси (0,72 и 0,311 мм) - ×2,31, 5 790;
# maxDeltaT у шаблона v3 3e-4 против 1e-4 у m1 (в спутном потоке m3g шагает быстрее) - ещё одна причина считать это
# оценкой. Установилось - наблюдаемо: первая итерация flameProbes (каждые 10), где T ≥ 1500 K на оси (x = 1e-5 м) при
# z/D 30-45 И вне двух осевых рядов (r ≥ 6,2e-4 м - и выборка оси под подозрением: все Tmax Q0/Q4 пробы 2 в осевом ряду)
# при z/D 30 И при z/D 45; SURVIVED - ещё ≥ 300 итераций после неё и критерий держится в последней выборке.
FLAME = dict(D_m=0.0072, axis_zD=[30, 45], axis_T_min=1500.0, off_r_min_m=6.2e-4, off_zD=[30, 45],
             m1=dict(case=FDAB_REL, chem_from=1500, write=100, axis_1500=[2200, 2300], off30_1500=[2200, 2300],
                     off45_1500=[2400, 2500], established=2500, tip_z_m=0.3744, tip_1500_at=2600, rows_to_zD45=51,
                     axis_dr_mm=0.72, maxDeltaT=1e-4),
             m3g=dict(rows_to_zD45=253, axis_dr_mm=0.311092, maxDeltaT=3e-4),
             z_reach_m=0.37118, z_reach_source="probe2_results.json (6ec0): Q1 diag_at_first_violation max(T) z - "
                                               "дальний Tmax горячего старта (станция flameProbes reach)",
             scale=dict(rows=round(253 / 51, 4), axis_cell=round(0.72 / 0.311092, 4)),
             iters_est=dict(low=round(2500 * 0.72 / 0.311092), high=round(2500 * 253 / 51)),
             text="холодный старт: пламя установилось - первая итерация flameProbes (established_iter), где T ≥ 1500 K на "
                  "оси при z/D 30-45 и вне двух осевых рядов (r ≥ 6,2e-4 м) при z/D 30 и при z/D 45; SURVIVED - после "
                  "неё ≥ 300 итераций без признаков срыва и критерий держится в последней выборке; иначе IGNITION_ONLY - "
                  "правило 1 не срабатывает. Сколько итераций до неё на m3g - оценка 5 790-12 400 (fdab m1: 2500, ×2,31 "
                  "по ячейке оси, ×4,96 по рядам до z/D 45)")
# станции flameProbes (только холодный старт v3, calib_sandiaD.sh): z/D 7,5-45 и z 0,37118 м (дальний Tmax горячего
# старта); на каждой - ось и r/D 0,1-2,5 (r ≥ 0,72 мм > 6,2e-4); T каждые 10 итераций - время прихода пламени по станциям
# (скорость фронта для полного холодного старта пробы 4)
PROBES = dict(name="flameProbes", field="T", write=10, x_axis_m=1e-5,
              stations=[("zD7.5", 7.5 * 0.0072), ("zD15", 15 * 0.0072), ("zD30", 30 * 0.0072),
                        ("zD37.5", 37.5 * 0.0072), ("zD45", 45 * 0.0072), ("reach", 0.37118)],
              rD_off=[0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5], axis_stations=["zD30", "zD37.5", "zD45"],
              off_stations=dict(zD30="zD30", zD45="zD45"))
PROBE_MISSING = 1e30          # |T| больше - точка не найдена (значение-заглушка probes) - не учитывается
# проверка воспламенения холодного старта (R1, проба 3): 300 итераций воспламенения и ещё 300 без числового признака
IGNITION_CHECK = dict(min_iters=EXCL["cold"] + SURVIVE_MIN,
                      text="R1 - проверка воспламенения (ожидается IGNITION_ONLY: окно пробы 3 меньше оценки установления "
                           "пламени): PASS - без признака срыва холодного старта (K1, K5, K6, K7) ≥ 600 итераций с химией "
                           "(300 воспламенения + 300); K3 и K4 после воспламенения - флаги (flags: итерация, поле, min), "
                           "не срыв; COLLAPSE - K1, K5, K6 или K7 (FATAL, Flow min, Tmax ≥ 2999 K, |U| ≥ 1000 м/с); "
                           "SHORT - меньше 600; скорость фронта - станции flameProbes, с/итерацию - rate_profile (по 500 "
                           "итераций) - для полного холодного старта пробы 4")
VERDICTS = dict(COLLAPSE="числовой признак срыва K1, K3-K7 (итерация, признак); холодный старт - K1, K5-K7 (K3, K4 после "
                         "воспламенения - флаги)",
                SURVIVED=f"признаков срыва нет, итераций после переходного участка ≥ {SURVIVE_MIN} (холодный старт - после "
                         f"наблюдаемого установления пламени established_iter, критерий держится в последней выборке)",
                SHORT=f"признаков срыва нет, итераций после переходного участка < {SURVIVE_MIN}",
                IGNITION_ONLY="холодный старт без признаков срыва, но пламя не установилось (flameProbes) или после "
                              f"установления < {SURVIVE_MIN} итераций - о зоне срыва горячего старта не говорит",
                TERMINATED="только K2: код 30/31 без числового признака - окончание (termination.kind), не расхождение",
                NO_HOT="код 33 или нет итераций с химией (без срыва)",
                SETUP="нет _status.json, код постановки 2, 10, 21-28 или код 30/31 вне фазы счёта (decompose, chemcheck)")
POPE_RULE = dict(D.Q5_RULE, solver_user="не root (run.solver_user задан)", guard_lines="строки с skipped и clipped",
                 text="R7 (поправка Pope, решатель не от root, защита оси): 20 итераций без FATAL, строк popeCorrection "
                      "≥ 20, без nan (max|S| и max|Sp|), RASModel kEpsilon, run.solver_user задан, в строках есть "
                      "skipped/clipped; прошёл - A8 и A9 возвращаются в волну A, нет - остаются вне её; код 28 (wmake, "
                      "g++, setpriv, заголовки lnInclude или пользователь не готовы до счёта) - NOT_RUN: сигнал среды, не "
                      "вердикт поправки; сборка dynamicCode не прошла (Failed wmake, ошибки компилятора в dynamicCode, "
                      "make ***) - BUILD_FAIL: исправить C++ и повторить R7, A8 и A9 ждут (не выходят из волны A)",
                 hot_iters=30, build_fail="Failed wmake | <путь dynamicCode>:<строка>: error: | make: ***")
RE_BUILD_FAIL = re.compile(r"Failed wmake|dynamicCode/\S*:\d+(?::\d+)?:\s*(?:fatal )?error:|^\s*make(?:\[\d+\])?: \*\*\*")
Q4_LAST_ITER = 5278       # probe2_results.json (6ec0): Q4 last_iter - код 30 без FATAL; R8 короче - о H3 вывода нет
R0_EXPECT = dict(D.Q0_EXPECT, source="probe2_results.json (6ec0): Q0 FAIL@5136; c5d5_summary.json: P1 collapse_iter 5136",
                 text="контроль R0 (повтор P1 и Q0) действителен, если первое строгое нарушение - 5136 ± 3 при "
                      "подтверждённом _variant.json; иначе варианты горячего старта (R3-R5, R8-R11) не ранжируются, "
                      "холодный (R1) и Pope (R7) читаются")

# Варианты: id, хвост --tag, машина, изменение против P1 c5d5 (одно), ключи цепочки сверх общих, np, итераций с химией,
# запись, хранить, итераций без химии (холодный старт), вид старта, что проверяет, заявленное (requested) сверх базы.
BASE_EXPECT = dict(turb="kEpsilon", C1=1.52, mesh="m3g", chem="tdac", edc="v2005", init="fdab", max_dt=3e-4,
                   isat_tau_width_s=None, hot_chemistry="on", diag=True, coflow="tnf", pilot="tud", rdt_damping=None,
                   n_outer=None)
CASES = (
    dict(id="R0", tag="r0", machine="A", change="нет (повтор P1 и Q0); запись каждые 10, хранятся 6 - поля 5080-5130 "
         "до срыва остаются в processor*", args="", np=12, hot=160, write=10, keep=6, cold=None, start="mapped",
         why="детерминизм (контроль); поля перед срывом для разбора Δ(5130 - 5000) по ближнему полю, входу и шву", exp={}),
    dict(id="R1", tag="r1", machine="B", change="--init cold --cold 5300 (холодный старт учебника, без отображения); "
         "flameProbes; счёт с химией - до мягкого срока", args="--init cold --cold 5300", np=44, hot=12500, write=100,
         keep=3, cold=5300, start="cold", expect="IGNITION_ONLY",
         why="проверка воспламенения (IGNITION_CHECK): шаблон v3 на m3g без отображения fdab проходит воспламенение без "
             "срыва (ближнее поле, угол ось/вход, где сорвался Q0, горит уже в окне); установление пламени - 5 790-12 400 "
             "итераций с химией (оценка, FLAME) против окна около 1 600-3 100 - ожидается IGNITION_ONLY (записано до "
             "прогона); скорость фронта по станциям flameProbes и с/итерацию - для полного холодного старта в пробе 4 "
             "(продолжение последней записи R1, --init case:); 5300 без химии - 2,5 прохода по 320 ячейкам оси при 0,15 "
             "ячейки за итерацию (как 1500 на m1 учебника - оценка)",
         exp=dict(init="cold", cold_iters=5300)),
    dict(id="R3", tag="r3", machine="A", change="--mesh m3t (m3g без хвоста z > 0,4987 м: рядов 294, всё внутри fdab; "
         "выход на 498,694 мм вместо 650)", args="", mesh="m3t", np=12, hot=900, write=50, keep=3, cold=None,
         start="mapped",
         why="H2: шов дальнего поля - ряды 294-319 m3g после mapFields остаются со значениями 0.orig; m3t меняет и место "
             "выхода (inletOutlet на 498,694 мм, в горячем факеле, в 7-9 рядах ниже колебания min(p) оси пробы 2 при z "
             "0,466-0,476 м), и снимает крупные ячейки дальнего поля - оба исхода читаются двояко: «шов или положение "
             "выхода (не разделены)»; наблюдаемое (записано до прогона) - мода min(p): исчезла или сместилась вверх по "
             "потоку против R0 - приписывается выходу", exp=dict(mesh="m3t")),
    dict(id="R4", tag="r4", machine="A", change="--pilot bulk (пилот 11,4 м/с, I 6,28 % - как v2; A11)",
         args="", pilot="bulk", np=12, hot=600, write=50, keep=3, cold=None, start="mapped",
         why="H1 (часть): профиль пилота TUD против отображённого канала пилота fdab (k в 4-20 раз меньше); np 12, как у "
             "P1 и R0 - одно изменение", exp=dict(pilot="bulk")),
    dict(id="R5", tag="r5", machine="B", change="--coflow v2 (I 4,71 %, L 19,7 мм; отказ от T2; A10)",
         args="", coflow="v2", np=12, hot=600, write=50, keep=3, cold=None, start="mapped",
         why="H6: турбулентность спутного потока T2 (νt спутного в ~19 раз меньше - оценка); np 12, как у P1; на машине B "
             "(A занята R0, R3, R4, R11, R7); Q0 повторил P1 c5d5 другой машины до итерации - машины сравнимы",
         exp=dict(coflow="v2")),
    dict(id="R7", tag="r7", machine="A", change="--turb kEpsilonPope: решатель не от root (setpriv), защита оси в теле "
         "C++ (r < 3 r оси пропуск, |chi| ≤ 1, chi < 0 - неявный сток)", args="", turb="kEpsilonPope", np=2, hot=30,
         write=10, keep=3, cold=None, start="pope",
         why="поправка Pope собирается (dynamicCode не от root) и считает 30 итераций (ворота - 20 строк, запас 10); Q5 "
             "пробы 2 - FATAL checkSecurity", exp=dict(turb="kEpsilonPope")),
    dict(id="R8", tag="r8", machine="B", change="--frozen (повтор Q4; причина окончания счёта пишется)", args="--frozen",
         np=2, hot=1200, write=50, keep=3, cold=None, start="frozen",
         why="H3: расходится ли поток без химии от отображённого старта (Q4: G6 0,100097 на 5064, код 30 на 5278 без "
             "FATAL - причина не разобрана, R8 её пишет)", exp=dict(hot_chemistry="off")),
    dict(id="R9", tag="r9", machine="B", change="--frozen на --mesh m3t (без химии, без шва)", args="--frozen", mesh="m3t",
         np=2, hot=1200, write=50, keep=3, cold=None, start="frozen",
         why="H2 без химии: против R8 - вклад шва в переходный процесс потока; условный - читается, только если R8 "
             "COLLAPSE (записано до прогона)", exp=dict(hot_chemistry="off", mesh="m3t")),
    dict(id="R10", tag="r10", machine="B", change="--frozen с --pilot bulk (без химии)", args="--frozen", pilot="bulk",
         np=2, hot=1200, write=50, keep=3, cold=None, start="frozen",
         why="H1 без химии: против R8 - вклад несогласия входа пилота; условный, как R9",
         exp=dict(hot_chemistry="off", pilot="bulk")),
    dict(id="R11", tag="r11", machine="A", change="H5 (мода оси): PIMPLE.rDeltaTDampingCoeff 0,5 и nOuterCorrectors 2 "
         "(--rdt-damping 0.5 --n-outer 2; шаблон - 1 и 1); остальное - как Q0", args="--rdt-damping 0.5 --n-outer 2",
         np=12, hot=600, write=50, keep=3, cold=None, start="mapped", expect="COLLAPSE",
         why="H5: мода периода 2 в осевом ряду (проба 2 - у Q0, Q1, Q3 и у Q4 без химии) - связь LTS и давления в "
             "схлопнутых призмах оси (объём 1,27e-12 м3, отношение 7,2e5); демпфирование роста локального шага (рост не "
             "больше 1/(1 - 0,5) = ×2 за итерацию) и второй внешний корректор (p-U-h-Y связаны в шаге) - против неё; "
             "np 12 и горячий старт, как Q0 - одно изменение (два ключа одного механизма). Ожидание (записано до "
             "прогона, оценка): COLLAPSE с модой - H5 низкой уверенности. Потолок ×2 ограничивает только рост шага, а "
             "колебание моды (min(p) около 20 Па за итерацию, max(T) 0,05-0,24 K; у Q4 без химии - то же) шаг потока "
             "вдвое не меняет - потолок, вероятно, не сработает, и R11 проверяет главным образом nOuterCorrectors 2 "
             "(сработал ли - dt_growth.damping_engaged по строкам Overall). Q1 (maxDeltaT 1e-4) о шаге оси не говорит: "
             "maxDeltaT ограничивает ячейки с шагом больше 1e-4 с, а у осевых рядов Flow min около 7e-7 с (Куранта)",
         exp=dict(rdt_damping=0.5, n_outer=2)),
)
CASE = {c["id"]: c for c in CASES}
EXPECT = {c["id"]: dict(BASE_EXPECT, **c["exp"]) for c in CASES}
RE_POPE3 = re.compile(r"^(?:\[\d+\]\s*)?popeCorrection: .* skipped (\d+) clipped (\d+)")
RE_POPE_NAN = re.compile(r"^(?:\[\d+\]\s*)?popeCorrection: .*max\|Sp?\|\s+[-+]?nan", re.I)   # и max|S|, и max|Sp|
RE_SIGNAL = re.compile(r"exited on signal (\d+)|killed by signal (\d+)|terminated by signal (\d+)", re.I)
RE_MPI_ABORT = re.compile(r"MPI_ABORT|MPI_Abort")
RE_END = re.compile(r"^End\s*$")


def excl(case_id: str) -> int:
    """итераций переходного участка строгих ворот после chemistry_from"""
    return EXCL["cold"] if CASE[case_id]["start"] == "cold" else EXCL["mapped"]


# Память (после прогона 2810, не чтение): журнал - потоком (докстрока модуля, «Память»). Состояние прохода ограничено:
# последние TAIL_LINES строк (termination - 200, cold_summary.end - последние 50 из них), FATAL_AFTER строк после первого
# FATAL (fatal_scan), строки setRDeltaT до строки Time; растут только записи по итерациям (как у parse_log) и строки
# bounding холодного старта (bounding_detail - по событиям, не по строкам)
TAIL_LINES = 200
FATAL_AFTER = 20
LOG_STATS = dict(shape_chars=48, top=8, shapes_cap=20000, cache_cap=16384,
                 text="диагностика журналов (после прогона 2810), не чтение и не вердикт: bytes - байт без сжатия, lines - "
                      "строк, time_lines - строк «Time = N», lines_before_first_time - строк до первой из них, "
                      "lines_per_time_step - строк от строки Time до следующей (включая её; последний шаг - до конца "
                      "файла): median, max; top_shapes - 8 частых форм строки [форма, строк]: строка без префикса ранга "
                      "MPI «[N] », слово-путь (начинается с / или с двумя /) - <path>, цифры подряд - #, затем первые 48 "
                      "знаков; строки считаются как в Python (одиночный CR тоже конец строки, wc -l может дать меньше); "
                      "shapes_distinct - форм; shapes_exact false - форм было больше 20000, редкие отброшены "
                      "(shapes_pruned_lines строк), счёт частых - оценка снизу; путей каталогов нет")
RE_SHAPE_RANK = re.compile(r"^\[\d+\]\s*")
RE_SHAPE_PATH = re.compile(r"(?<!\S)(?:/\S*|\S*/\S*/\S*)")
RE_SHAPE_DIGITS = re.compile(r"\d+")


def line_shape(ln: str) -> str:
    """форма строки для log_stats: без префикса ранга «[N] », слово-путь - <path>, цифры подряд - #, затем первые 48
    знаков (замена цифр до обрезки: строки одного шаблона с числами разной длины - одна форма); на входе достаточно
    первых 2×48 знаков строки"""
    s = RE_SHAPE_RANK.sub("", ln, count=1)[:2 * LOG_STATS["shape_chars"]]
    return RE_SHAPE_DIGITS.sub("#", RE_SHAPE_PATH.sub("<path>", s))[:LOG_STATS["shape_chars"]]


def _median_counts(cnt: dict):
    """медиана по счётчику {значение: сколько раз} (середина двух средних при чётном числе)"""
    tot = sum(cnt.values())
    if not tot:
        return None
    lo, hi, acc, a = (tot - 1) // 2, tot // 2, 0, None
    for v in sorted(cnt):
        acc += cnt[v]
        if a is None and acc > lo:
            a = v
        if acc > hi:
            m = (a + v) / 2
            return int(m) if m == int(m) else m
    return None


class LogLines:
    """строки журнала потоком вместо списка (память): каждый проход заново открывает (и распаковывает) файл и отдаёт те
    же строки, что прежний список [ln.rstrip("\\n") for ln in fh] при open / gzip.open (p, "rt", errors="replace") -
    та же расшифровка, универсальные концы строк (CRLF и CR - как LF), последняя строка без перевода - как есть. После
    полного прохода - stats (log_stats; прерванный проход его не пишет). Длины, индекса, среза и истинности нет - TypeError
    (потребитель проходит журнал вперёд, scan_log); пустой файл - пустой проход; нет файла - read_log даёт ([], None)"""

    def __init__(self, path: Path):
        self.path = Path(path)
        self.stats = None
        self.passes = 0

    def __bool__(self):
        raise TypeError("LogLines: истинность не определена - пустой журнал и нет журнала различаются по имени из read_log")

    def __repr__(self):
        return f"LogLines({self.path.name!r})"

    def __iter__(self):
        self.passes += 1
        self.stats = None
        name = self.path.name
        op = gzip.open if name.endswith(".gz") else open
        width, cap, ccap = LOG_STATS["shape_chars"], LOG_STATS["shapes_cap"], LOG_STATS["cache_cap"]
        shapes, cache, steps = {}, {}, Counter()
        n = nt = pre = run = pruned = 0
        t_match, rank_sub = D.RE_TIME.match, RE_SHAPE_RANK.sub
        with op(self.path, "rt", errors="replace") as fh:
            for ln in fh:
                ln = ln.rstrip("\n")
                n += 1
                key = ln[:2 * width] if ln[:1] != "[" else rank_sub("", ln, count=1)[:2 * width]
                sh = cache.get(key)
                if sh is None:
                    sh = line_shape(key)
                    if len(cache) >= ccap:
                        cache.clear()
                    cache[key] = sh
                c = shapes.get(sh)
                if c is None:
                    if len(shapes) >= cap:          # редкие формы - прочь (оценка снизу), память ограничена
                        keep = sorted(shapes.items(), key=lambda kv: -kv[1])[:cap // 2]
                        pruned += sum(shapes.values()) - sum(v for _, v in keep)
                        shapes = dict(keep)
                    shapes[sh] = 1
                else:
                    shapes[sh] = c + 1
                if ln.startswith("Time = ") and t_match(ln):
                    if nt:
                        steps[run] += 1
                    else:
                        pre = n - 1
                    nt += 1
                    run = 0
                run += 1
                yield ln
            nbytes = fh.buffer.tell()               # конец файла: байт без сжатия
        if nt:
            steps[run] += 1
        else:
            pre = n
        top = sorted(shapes.items(), key=lambda kv: -kv[1])[:LOG_STATS["top"]]
        self.stats = dict(log=name, bytes=nbytes, lines=n, time_lines=nt, lines_before_first_time=pre,
                          lines_per_time_step=dict(median=_median_counts(steps), max=max(steps) if steps else None),
                          top_shapes=[[s, c] for s, c in top], shapes_distinct=len(shapes), shapes_exact=pruned == 0,
                          shapes_pruned_lines=pruned)


def read_log(case: Path, base: str):
    """(LogLines журнала, имя файла) - base.gz или base; нет файла - ([], None), как прежде (память: не список строк)"""
    for name in (base + ".gz", base):
        p = case / name
        if p.exists():
            return LogLines(p), name
    return [], None


RE_BOUND_MIN = re.compile(r"^(?:\[\d+\]\s*)?bounding (k|epsilon), min: (" + D._NUM + ")")


def bounding_detail(lines) -> dict:
    """строки «bounding k|epsilon, min: X ...» по итерациям -> {итерация: [(поле, min)]} (флаги K3 холодного старта:
    итерация, поле, min); lines - список или LogLines (память: тот же проход, что у разбора, - scan_log)"""
    return scan_log(lines, parse=False, bounding=True)["bounding"]


RE_TSCALE = re.compile(r"^\s*(Flow|Temperature|Composition|Overall)\s*=\s*(" + D._NUM + r"),\s*(" + D._NUM + ")")


def timescales(lines) -> dict:
    """строки setRDeltaT («Time scales min/max:» - Flow, Temperature, Composition, Overall; печатаются до «Time = N» -
    относятся к итерации N, как Flow у sandiaD_probe_digest.parse_log) -> {итерация: {flow|temperature|composition|
    overall: (min, max) с}}; lines - список или LogLines (память: scan_log)"""
    return scan_log(lines, parse=False)["timescales"]


def dt_growth(ts: dict, t0: int, coeff: float | None) -> dict:
    """рост шага LTS за итерацию (круг 5, DAMP): по строкам Overall (после сглаживания и демпфирования) и Flow (до) -
    наибольшее отношение min и max шага к прошлой итерации (подряд идущие итерации после t0 + DAMP['skip_first']);
    coeff - rDeltaTDampingCoeff варианта (None - 1); потолок 1/(1 - coeff); damping_engaged: possible | unlikely | n/a |
    None (строк Overall нет)"""
    x = 1.0 if coeff is None else float(coeff)
    cap = None if x >= 1.0 else 1.0 / (1.0 - x)
    its = sorted(n for n in ts if n > t0 + DAMP["skip_first"])

    def ratios(kind, j):
        r = []
        for a, b in zip(its, its[1:]):
            va, vb = (ts[a].get(kind) or (None, None))[j], (ts[b].get(kind) or (None, None))[j]
            if b == a + 1 and va and vb and va == va and vb == vb and va > 0 and abs(vb) != float("inf"):
                r.append((vb / va, b))
        return r
    out = dict(coeff=x, cap=cap, pairs=0)
    allr = []
    for kind in ("overall", "flow"):
        for j, side in ((0, "min"), (1, "max")):
            r = ratios(kind, j)
            best = max(r) if r else None
            out[f"{kind}_{side}_ratio_max"] = None if best is None else round(best[0], 6)
            out[f"{kind}_{side}_ratio_at"] = None if best is None else best[1]
            if kind == "overall":
                allr += r
                out["pairs"] = max(out["pairs"], len(r))
    out["overall_ratio_ge_2"] = sum(1 for v, _ in allr if v >= DAMP["ref_cap"])
    if not allr:
        eng = None
    elif cap is None:
        eng = "n/a"
    else:
        near = [n for v, n in allr if v >= DAMP["near"] * cap]
        out["overall_near_cap"] = len(near)
        out["overall_near_cap_first"] = min(near) if near else None
        eng = "possible" if near else "unlikely"
    out["damping_engaged"] = eng
    # круг 6 (DAMP_NOTE): глобальные экстремумы ячеек моды не видят - max шага прижат к maxDeltaT, min - первый ряд входа;
    # damping_engaged о ячейках моды неинформативен по построению
    out["mode_cells_visible"] = False
    out["note"] = DAMP_NOTE["short"]
    return out


RE_POPE_FATAL = re.compile(r"popeCorrection|checkSecurity|codedFvSource|CodedFvSource|dynamicCode")
RE_RANK = re.compile(r"^\s*(?:\[\d+\]\s*)?")


def _short_paths(s: str) -> str:
    """пути в строке сообщения - последние 3 части («…/system/fvSolution/PIMPLE»): каталоги машины в разбор не идут"""
    out = []
    for tok in s.split():
        q = tok.strip("\"'")
        if q.startswith("/") and q.count("/") > 3:
            tok = tok.replace(q, "…/" + "/".join(q.rstrip("/").split("/")[-3:]))
        out.append(tok)
    return " ".join(out)


def fatal_scan(lines) -> dict | None:
    """первая строка FOAM FATAL (IO) ERROR или printStack журнала (как sandiaD_probe_digest.parse_log) и сколько итераций
    этого журнала кончилось до неё (строк ExecutionTime после «Time = N»): config - ни одной (FATAL до первой строки Time
    или на первой итерации до её конца) - кандидат в FATAL постановки (CONFIG_FATAL, круг 6; решение - evaluate: журнал
    фазы без химии или журнал с химией без законченной итерации - SETUP, круг 8; iter None - до первой строки Time).
    message - первая непустая строка после строки FATAL
    (без «[ранг]», пути укорочены, ≤ 200 знаков; у printStack - сама строка), names_pope - в строке FATAL и 20 следующих
    есть popeCorrection, checkSecurity, codedFvSource или dynamicCode (R7: FATAL самой поправки); lines - список
    или LogLines (память: один проход вперёд, 20 строк после FATAL - scan_log)"""
    return scan_log(lines, parse=False)["fatal_scan"]


def _fatal_result(ln: str, cur, done: int, kind: str, after: list) -> dict:
    """итог fatal_scan по строке FATAL ln и строкам после неё (after, ≤ FATAL_AFTER): прежний срез lines[i:i + 21]"""
    block = [ln] + after
    nxt = [RE_RANK.sub("", x).strip() for x in after] if kind != "printStack" else []
    msg = next((x for x in nxt if x), RE_RANK.sub("", ln).strip())
    return dict(iter=cur, kind=kind, completed_before=done, config=done == 0,
                message=_short_paths(msg)[:200], names_pope=any(RE_POPE_FATAL.search(x) for x in block))


def scan_log(lines, t0: int = 0, *, parse: bool = True, bounding: bool = False, pope: bool = False) -> dict:
    """один проход вперёд по строкам журнала (список или LogLines; память - после прогона 2810, не чтение) вместо
    прежних проходов по списку, значения - те же: parsed - D.parse_log(lines, t0) (parse=False - без него); bounding -
    bounding_detail (при bounding=True, иначе None); timescales; fatal_scan; tail - последние TAIL_LINES строк (termination,
    cold_summary); exec_lines - строк ExecutionTime (cold_phase.done_iters); pope_guard_lines, pope_skipped_max,
    pope_clipped_max - строки RE_POPE3; pope_nan_line - есть строка RE_POPE_NAN; build_fail_lines - строк RE_BUILD_FAIL
    (при pope=True, иначе None). Строки проходят через parse_log генератором (tap): parse_log читает его до конца, и
    побочные счёты идут в том же проходе. Предфильтры - подстроки, без которых шаблон не совпадёт («Time = »,
    «ExecutionTime = », «FOAM FATAL» | «printStack», «bounding », «popeCorrection: », «|» у RE_POPE_NAN с re.I, «Failed
    wmake» | «dynamicCode/» | «: ***»)"""
    tail = deque(maxlen=TAIL_LINES)
    ts, bdet = {}, ({} if bounding else None)
    acc = dict(finished=False)
    t_match, e_match = D.RE_TIME.match, D.RE_EXEC.match
    f_match, c_match = D.RE_FATAL.match, D.RE_CRASH.match
    s_match, b_match, p3_match, pn_match = RE_TSCALE.match, RE_BOUND_MIN.match, RE_POPE3.match, RE_POPE_NAN.match
    bf_search = RE_BUILD_FAIL.search

    def tap():
        tail_append = tail.append
        cur, pend, done = None, {}, 0
        fat, after = None, None
        n_exec = n_pope = n_build = 0
        smax = cmax = None
        pnan = False
        for ln in lines:
            tail_append(ln)
            if after is not None and len(after) < FATAL_AFTER:
                after.append(ln)
            if ln.startswith("Time = "):
                m = t_match(ln)
                if m:
                    cur = int(float(m.group(1)))
                    if pend:
                        ts[cur], pend = pend, {}
                    yield ln                  # строка Time не совпадает ни с одним шаблоном ниже
                    continue
            if ln.startswith("ExecutionTime = ") and e_match(ln):
                n_exec += 1
                if cur is not None and fat is None:
                    done += 1
            elif fat is None and ("FOAM FATAL" in ln or "printStack" in ln) and (f_match(ln) or c_match(ln)):
                kind = ("FOAM FATAL IO ERROR" if "FATAL IO ERROR" in ln else "FOAM FATAL ERROR" if "FATAL" in ln
                        else "printStack")
                fat, after = (ln, cur, done, kind), []
            m = s_match(ln)
            if m:
                pend[m.group(1).lower()] = (float(m.group(2)), float(m.group(3)))
            if bounding and "bounding " in ln:
                m = b_match(ln)
                if m and cur is not None:
                    bdet.setdefault(cur, []).append((m.group(1), float(m.group(2))))
            if "popeCorrection: " in ln:
                m = p3_match(ln)
                if m:
                    n_pope += 1
                    a, b = int(m.group(1)), int(m.group(2))
                    smax = a if smax is None or a > smax else smax
                    cmax = b if cmax is None or b > cmax else cmax
            if not pnan and "|" in ln and pn_match(ln):
                pnan = True
            if pope and ("Failed wmake" in ln or "dynamicCode/" in ln or ": ***" in ln) and bf_search(ln):
                n_build += 1
            yield ln
        acc.update(finished=True, exec_lines=n_exec, pope_guard_lines=n_pope, pope_skipped_max=smax,
                   pope_clipped_max=cmax, pope_nan_line=pnan, build_fail_lines=n_build if pope else None,
                   fatal_scan=_fatal_result(fat[0], fat[1], fat[2], fat[3], after) if fat else None)

    if parse:
        parsed = D.parse_log(tap(), t0)
    else:
        parsed = None
        for _ in tap():
            pass
    if not acc["finished"]:          # parse_log читает строки до конца; иначе побочные счёты неполны - громко
        raise RuntimeError("scan_log: проход журнала не дошёл до конца")
    return dict(acc, parsed=parsed, bounding=bdet, timescales=ts, tail=list(tail))


def collapse_marks(P: dict, t0: int, start: str = "mapped", bdet: dict | None = None):
    """признаки срыва K1, K3-K7 -> (marks, ignition_marks, flags). K1 - на любой итерации; K3-K7 - после
    t0 + EXCL['collapse']; холодный старт: K3-K5 - после t0 + EXCL['cold'] (воспламенение), до того - в ignition_marks
    (не срыв); после воспламенения K3 и K4 - флаги (COLD_FLAGS: итерация, поле, min), не срыв - срыв холодного старта
    только COLD_COLLAPSE (K1, K5, K6, K7); K6, K7 - как у всех"""
    k = {x["id"]: x for x in COLLAPSE}
    out, ign, flags = [], [], []
    bdet = bdet or {}
    fat = P.get("fatal")
    if fat:
        out.append(dict(mark="K1", iter=fat["iter"], detail=f"{fat['kind']}"
                        f"{'' if fat['rank'] is None else ' на ранге %d' % fat['rank']}"))
    lo = t0 + EXCL["collapse"]
    cold = start == "cold"
    lo_ign = t0 + EXCL["cold"] if cold else lo
    for n in sorted(P["iters"]):
        if n <= lo:
            continue
        r = P["iters"][n]
        cand = []
        if r["bounding"]:
            det = bdet.get(n) or []
            cand.append(dict(mark="K3", iter=n, detail="bounding " + ", ".join(r["bounding"]),
                             **({"fields": [dict(field=f, min=v) for f, v in det]} if cold and det else {})))
        p0 = r["p0"]
        if p0 is not None and (p0 != p0 or p0 > k["K4"]["max"]):
            cand.append(dict(mark="K4", iter=n, detail=f"p первого корректора {p0:g}"))
        fm = r["flow_min"]
        if fm is not None and (fm != fm or fm < k["K5"]["min"]):
            cand.append(dict(mark="K5", iter=n, detail=f"Flow min {fm:.3g} с"))
        t = r["Tmax"]
        if t is not None and (t != t or t >= k["K6"]["max"]):
            cand.append(dict(mark="K6", iter=n, detail=f"Tmax {t:g} K"))
        u = ((r.get("diag") or {}).get("max(mag(U))") or {}).get("value")
        if u is not None and (u != u or u >= k["K7"]["max"]):
            cand.append(dict(mark="K7", iter=n, detail=f"max|U| {u:g} м/с"))
        for m in cand:
            if m["mark"] in IGNITION_DEFER and n <= lo_ign:
                ign.append(m)
            elif cold and m["mark"] in COLD_FLAGS:
                flags.append(m)
            else:
                out.append(m)
    order = {x["id"]: i for i, x in enumerate(COLLAPSE)}

    def key(v):
        return v["iter"] if v["iter"] is not None else -1, order[v["mark"]]
    return sorted(out, key=key), sorted(ign, key=key), sorted(flags, key=key)


def _loc(d: dict | None) -> tuple | None:
    """место fieldMinMax -> ключ ячейки (x, z), округлено до AXIS_MODE['round_m'] (y клина - около 1e-22, не в ключе)"""
    if not d or not d.get("location") or len(d["location"]) < 3:
        return None
    q = AXIS_MODE["round_m"]
    x, _, z = d["location"][:3]
    return round(round(x / q) * q, 12) + 0.0, round(round(z / q) * q, 12) + 0.0


def alternation(iters: dict, key: str, t_from: int | None = None) -> dict:
    """мода периода 2: самая длинная серия подряд идущих итераций, где место key (max(T) | min(p)) чередуется между двумя
    ячейками (A, B, A, B: не как предыдущая и как позапрошлая) -> dict(present - серия ≥ AXIS_MODE['min_iters'] итераций
    (None - строк fieldMinMax нет), longest, from, to, cells [(x, z) A, (x, z) B], axis_row - обе при r < axis_r_max_m,
    z_mean, runs - серий ≥ порога, iters_in_runs); пропуск итерации рвёт серию"""
    seq = [(n, _loc((iters[n].get("diag") or {}).get(key))) for n in sorted(iters)
           if t_from is None or n > t_from]
    seq = [(n, c) for n, c in seq if c is not None]
    if not seq:
        return dict(key=key, present=None, longest=0, diag_iters=0)
    runs, i = [], 0
    while i < len(seq) - 1:
        n0, a = seq[i]
        n1, b = seq[i + 1]
        if n1 != n0 + 1 or a == b:
            i += 1
            continue
        j = i + 1
        while j + 1 < len(seq) and seq[j + 1][0] == seq[j][0] + 1 and seq[j + 1][1] == seq[j - 1][1] \
                and seq[j + 1][1] != seq[j][1]:
            j += 1
        runs.append((j - i + 1, seq[i][0], seq[j][0], a, b))
        i = j
    mi = AXIS_MODE["min_iters"]
    long = [r for r in runs if r[0] >= mi]
    if not runs:
        return dict(key=key, present=False, longest=0, diag_iters=len(seq), runs=0, iters_in_runs=0, fraction=0.0)
    best = max(runs, key=lambda r: (r[0], -r[1]))
    ln, f, t, a, b = best
    # серия в осевом ряду (круг 5): самая длинная серия ≥ порога с обеими ячейками при r < axis_r_max_m - её начало
    # (axis_from) нужно чтениям «без моды» против R0, даже если самая длинная серия - вне оси
    ax = [r for r in long if all(c[0] < AXIS_MODE["axis_r_max_m"] for c in (r[3], r[4]))]
    axb = max(ax, key=lambda r: (r[0], -r[1])) if ax else None
    iir = sum(r[0] for r in long)
    return dict(key=key, present=ln >= mi, longest=ln, **{"from": f, "to": t}, cells=[list(a), list(b)],
                axis_row=all(c[0] < AXIS_MODE["axis_r_max_m"] for c in (a, b)), z_mean=round((a[1] + b[1]) / 2, 9),
                runs=len(long), iters_in_runs=iir, diag_iters=len(seq), fraction=round(iir / len(seq), 4),
                axis_present=axb is not None, axis_from=min(r[1] for r in ax) if ax else None,
                axis_z_mean=round((axb[3][1] + axb[4][1]) / 2, 9) if axb else None,
                off_axis_runs=len(long) - len(ax))


def value_alternation(iters: dict, key: str, t_from: int | None = None, span: tuple | None = None) -> dict:
    """мода периода 2 по значениям (круг 5; место min/max её размаха не мерит): первые разности значения key по
    подряд идущим итерациям; самая длинная серия смены знака (d_n d_(n+1) < 0) - longest (разностей), from, to,
    mean_abs_d - средний |Δ| в ней; amp - половина размаха периода 2: среднее |v(n+1) - 2 v(n) + v(n-1)| / 4 по итерациям
    span (от, до; включительно) - у чистого чередования ±a это a, у линейного хода - 0; amp_series - [[n, ...]] для
    сравнения с R0 на общих итерациях"""
    seq = []
    for n in sorted(iters):
        if t_from is not None and n <= t_from:
            continue
        v = ((iters[n].get("diag") or {}).get(key) or {}).get("value")
        if v is not None and v == v and abs(v) != float("inf"):
            seq.append((n, v))
    if len(seq) < 2:
        return dict(key=key, longest=0, mean_abs_d=None, amp=None, amp_iters=0, amp_series=[])
    d = [(n1, v1 - v0) for (n0, v0), (n1, v1) in zip(seq, seq[1:]) if n1 == n0 + 1]
    best, i = (0, None, None, None), 0
    while i < len(d):
        j = i
        while j + 1 < len(d) and d[j + 1][0] == d[j][0] + 1 and d[j][1] * d[j + 1][1] < 0:
            j += 1
        ln = j - i + 1 if j > i else 1
        if ln > best[0]:
            best = (ln, d[i][0], d[j][0], sum(abs(x[1]) for x in d[i:j + 1]) / ln)
        i = j + 1
    vals = dict(seq)
    ser = []
    for n in sorted(vals):
        if span and not span[0] <= n <= span[1]:
            continue
        if n - 1 in vals and n + 1 in vals:
            ser.append([n, float(f"{abs(vals[n + 1] - 2 * vals[n] + vals[n - 1]) / 4:.6g}")])
    return dict(key=key, longest=best[0], **{"from": best[1], "to": best[2]},
                mean_abs_d=None if best[3] is None else float(f"{best[3]:.6g}"),
                amp=float(f"{sum(x[1] for x in ser) / len(ser):.6g}") if ser else None, amp_iters=len(ser),
                amp_span=list(span) if span else None, amp_series=ser)


def axis_mode(P: dict, t0: int | None, cold: dict | None = None) -> dict:
    """флаг моды оси варианта (механизм, не вердикт): max(T) и min(p) в фазе с химией (после t0) и в фазе без химии
    (холодный старт); flag - есть серия ≥ AXIS_MODE['min_iters'] хоть где-то, axis_row - серия в осевом ряду (мода оси -
    её читают чтения), off_axis - ключи с серией только вне оси (отдельно, чтениям не служит); axis_from - первая
    итерация серии в осевом ряду фазы с химией; value - мера по значениям (value_alternation)"""
    out = {k: alternation(P["iters"], k, t0) for k in AXIS_MODE["keys"]}
    cm = (cold or {}).get("axis_mode") or {}
    parts = list(out.values()) + [v for v in cm.values() if isinstance(v, dict)]
    known = [x for x in parts if x.get("present") is not None]
    flag = any(x["present"] for x in known) if known else None
    lo, hi = AXIS_MODE["amp_span"]
    span = (t0 + lo, t0 + hi) if t0 is not None else None
    afr = [x["axis_from"] for x in out.values() if x.get("axis_from") is not None]
    return dict(flag=flag, axis_row=any(x.get("axis_present") for x in known) if known else None,
                off_axis=sorted({x["key"] for x in known if x.get("present") and not x.get("axis_present")}),
                axis_from=min(afr) if afr else None,
                fraction={k: x.get("fraction") for k, x in out.items()},
                value={k: value_alternation(P["iters"], k, t0, span) for k in AXIS_MODE["keys"]},
                hot=out, cold=cm or None,
                summary=("нет строк fieldMinMax (--diag) - не определено" if flag is None else
                         "; ".join(f"{x['key']} {x['cells'][0][1]:.4f}<->{x['cells'][1][1]:.4f} м, {x['longest']} итераций "
                                   f"с {x['from']}" + ("" if x.get("axis_present") else " (вне оси)")
                                   for x in known if x["present"]) or "нет"))


def _last(lines, n: int) -> list:
    """последние n строк: у списка - срез, иначе (LogLines) - один проход с окном deque (память)"""
    return lines[-n:] if isinstance(lines, (list, tuple)) else list(deque(lines, maxlen=n))


def termination(lines, st: dict | None, var: dict | None, P: dict, cold: dict | None = None) -> dict:
    """почему кончился счёт: end | deadline | fatal | signal | mpi_abort | setup | no_status | unknown; log_phase - журнал
    причины (hot - log.reactingFoam, cold - log.reactingFoam.cold); lines - строки журнала или только последние
    TAIL_LINES (scan_log.tail: смотрятся лишь они)"""
    code = (st or {}).get("exit_code")
    run = (var or {}).get("run") or {}
    tail = _last(lines, TAIL_LINES)
    sig = next((m for m in (RE_SIGNAL.search(ln) for ln in tail) if m), None)
    sig_n = int(next(g for g in sig.groups() if g)) if sig else None
    cold = cold or {}
    cfat = cold.get("fatal")
    log_phase = "hot"
    if st is None:
        kind = "no_status"
    elif code in SETUP_CODES:
        kind = "setup"
    elif P.get("fatal") and P["fatal"]["kind"] == "FOAM FATAL":
        kind = "fatal"
    elif cfat and cfat["kind"] == "FOAM FATAL" and not P.get("fatal"):
        kind, log_phase = "fatal", "cold"
    elif P.get("fatal") or sig:
        kind = "signal"
    elif cfat or cold.get("signal") is not None:
        kind, log_phase, sig_n = "signal", "cold", cold.get("signal")
    elif any(RE_MPI_ABORT.search(ln) for ln in tail):
        kind = "mpi_abort"
    elif cold.get("mpi_abort"):
        kind, log_phase = "mpi_abort", "cold"
    elif run.get("stopped_early") or code == 33:
        kind = "deadline"
    elif any(RE_END.match(ln) for ln in tail) and code in (0, 32):
        kind = "end"
    else:
        kind = "unknown"
    return dict(kind=kind, log_phase=log_phase, exit_code=code, phase=(st or {}).get("phase"),
                wall_s=(st or {}).get("wall_s"), signal=sig_n, stopped_early=run.get("stopped_early"),
                log_has_end=any(RE_END.match(ln) for ln in tail))


def _declared(var: dict | None, vid: str, expect: dict | None = None):
    """заявленное _variant.json против плана варианта (EXPECT[vid]; expect - план другой пробы, sandiaD_probe4_digest.py)"""
    exp = EXPECT[vid] if expect is None else expect
    if not var:
        return None, ["нет _variant.json"]
    req = var.get("requested") or {}
    mm = []
    for k, want in exp.items():
        got = req.get(k)
        if isinstance(want, float) and isinstance(got, (int, float)) and not isinstance(got, bool):
            same = abs(float(got) - want) <= 1e-9 * abs(want)
        else:
            same = got == want
        if not same:
            mm.append(f"{k}: заявлено {got!r}, план {want!r}")
    # круг 5: ключи H5 - и по чтению обратно (readback _variant.json, calib_sandiaD.sh), не только по заявленному;
    # нет значения (ключа нет в fvSolution) - умолчание решателя (1 и 1)
    rb = var.get("readback") or {}
    for k, rk, dflt in (("rdt_damping", "rDeltaTDampingCoeff", 1.0), ("n_outer", "nOuterCorrectors", 1)):
        if rk not in rb:
            continue
        want = exp.get(k)
        want = dflt if want is None else want
        got = dflt if rb[rk] is None else rb[rk]
        if not isinstance(got, (int, float)) or isinstance(got, bool) or abs(float(got) - float(want)) > 1e-9:
            mm.append(f"readback.{rk}: прочитано обратно {rb[rk]!r}, план {want!r}")
    return not mm, mm


def cold_summary(case: Path) -> dict | None:
    return _cold_summary(*read_log(case, "log.reactingFoam.cold"))


def _cold_summary(lines, name) -> dict | None:
    """сводка фазы без химии по строкам log.reactingFoam.cold (список или LogLines; один проход - scan_log)"""
    if not name:
        return None
    S = scan_log(lines, 0)
    C = S["parsed"]
    its = C["iters"]
    p0 = [r["p0"] for r in its.values() if r["p0"] is not None]
    spi, _ = D.s_per_iter(its, t_hot0=0)
    spc, _ = D.s_per_iter(its, field="clock", t_hot0=0)
    tail = S["tail"]
    sig = next((m for m in (RE_SIGNAL.search(ln) for ln in tail) if m), None)
    return dict(log=name, last_iter=C["last_iter"], fatal=C["fatal"], fatal_scan=S["fatal_scan"],
                done_iters=S["exec_lines"],     # круг 7: законченные итерации фазы
                bounding_iters=sum(1 for r in its.values() if r["bounding"]), p0_max=max(p0) if p0 else None,
                s_per_iter_last=spi, s_per_iter_clock_last=spc,
                rate_profile=rate_profile(its, 0),     # круг 5: ставка фазы без химии по блокам - читается и при SHORT
                end=any(RE_END.match(ln) for ln in tail[-50:]),
                signal=int(next(g for g in sig.groups() if g)) if sig else None,
                mpi_abort=any(RE_MPI_ABORT.search(ln) for ln in tail),
                axis_mode={k: alternation(its, k) for k in AXIS_MODE["keys"]})


def _foam_binary(path: Path, kind: str, start: int | None = None) -> tuple[list, int]:
    """список из файла OpenFOAM format binary (label 32 бит, scalar 64): kind label | scalar | vector; start - откуда
    искать «N (» (по умолчанию - после шапки); -> (значения, конец)"""
    import array
    b = path.read_bytes()
    i = b.index(b"\n// * *") if start is None else start
    m = re.compile(rb"(\d+)\s*\n?\(").search(b, i)
    n, s0 = int(m.group(1)), m.end()
    w = dict(label=4, scalar=8, vector=24)[kind]
    a = array.array("i" if kind == "label" else "d")
    a.frombytes(b[s0:s0 + w * n])
    if sys.byteorder != "little":
        a.byteswap()
    return list(a), s0 + w * n


def m1_flame_writes(case: Path | None = None) -> dict:
    """развитие пламени по записям fdab (m1 учебника, химия с 1500, запись каждые 100) - второй способ к FLAME['m1']:
    центры ячеек - средние центров граней (polyMesh binary), T каждой записи. -> по записям: T оси (первый радиальный ряд)
    при z/D 30-45, max T вне осевого ряда (r ≥ off_r_min) в ряду ближе всего к z/D 30 и 45, дальний z с T > 1500 K"""
    case = Path(case) if case else HERE / FDAB_REL
    pm = case / "constant" / "polyMesh"
    pts, _ = _foam_binary(pm / "points", "vector")
    offs, e = _foam_binary(pm / "faces", "label")
    flat, _ = _foam_binary(pm / "faces", "label", start=e + 1)
    own, _ = _foam_binary(pm / "owner", "label")
    nei, _ = _foam_binary(pm / "neighbour", "label")
    nc = max(max(own), max(nei)) + 1
    acc = [[0.0, 0.0, 0.0, 0] for _ in range(nc)]
    for f in range(len(offs) - 1):
        ids = flat[offs[f]:offs[f + 1]]
        c = [sum(pts[3 * k + j] for k in ids) / len(ids) for j in range(3)]
        for cell in (own[f], nei[f]) if f < len(nei) else (own[f],):
            a = acc[cell]
            a[0] += c[0]; a[1] += c[1]; a[2] += c[2]; a[3] += 1      # noqa: E702
    r = [a[0] / a[3] for a in acc]
    z = [a[2] / a[3] for a in acc]
    dr = FLAME["m1"]["axis_dr_mm"] / 1000.0
    D_ = FLAME["D_m"]
    rows_z = sorted({round(zz, 7) for zz, rr in zip(z, r) if zz > 0 and rr < dr})
    def row_near(zt):
        return min(rows_z, key=lambda zz: abs(zz - zt))
    z30, z45 = row_near(30 * D_), row_near(45 * D_)
    lo, hi = FLAME["axis_zD"][0] * D_, FLAME["axis_zD"][1] * D_
    ax = [i for i in range(nc) if r[i] < dr and lo <= z[i] <= hi]
    o30 = [i for i in range(nc) if abs(z[i] - z30) < 1e-6 and r[i] >= FLAME["off_r_min_m"]]
    o45 = [i for i in range(nc) if abs(z[i] - z45) < 1e-6 and r[i] >= FLAME["off_r_min_m"]]
    t0 = FLAME["m1"]["chem_from"]
    out = []
    for t in sorted(int(p.name) for p in case.iterdir() if p.name.isdigit() and int(p.name) >= t0):
        T, _ = _foam_binary(case / str(t) / "T", "scalar", start=(case / str(t) / "T").read_bytes().index(b"internalField"))
        hot = [z[i] for i in range(nc) if T[i] > FLAME["axis_T_min"] and z[i] > 0 and r[i] < 0.06]
        out.append(dict(time=t, chem=t - t0, axis=max(T[i] for i in ax), off30=max(T[i] for i in o30),
                        off45=max(T[i] for i in o45), tip_z=max(hot) if hot else None))
    Tm = FLAME["axis_T_min"]
    def first(key):
        return next((x["chem"] for x in out if x[key] >= Tm), None)
    est = next((x["chem"] for x in out if min(x["axis"], x["off30"], x["off45"]) >= Tm), None)
    tip = next((x["chem"] for x in out if (x["tip_z"] or 0) >= FLAME["z_reach_m"]), None)
    return dict(cells=nc, rows_to_zD45=sum(1 for zz in rows_z if zz <= 45 * D_), z_rows=(z30, z45), writes=out,
                axis_1500=first("axis"), off30_1500=first("off30"), off45_1500=first("off45"), established=est,
                tip_1500_at=tip)


def probe_points() -> list[dict]:
    """точки flameProbes: по станции - ось (x = 1e-5 м), затем r/D PROBES['rD_off']"""
    pts = []
    for st, z in PROBES["stations"]:
        pts.append(dict(station=st, kind="axis", x=PROBES["x_axis_m"], z=z))
        pts += [dict(station=st, kind="off", x=rd * FLAME["D_m"], z=z) for rd in PROBES["rD_off"]]
    return [dict(p, i=i) for i, p in enumerate(pts)]


def probe_locations_foam() -> str:
    """probeLocations для controlDict (calib_sandiaD.sh: functions.flameProbes)"""
    return "(" + " ".join(f"({p['x']:.6g} 0 {p['z']:.6g})" for p in probe_points()) + ")"


def read_probes(case: Path) -> dict | None:
    """postProcessing/flameProbes/<время>/T (probes, шапка «# Probe N (x y z)», строки «время T0 T1 ...») -> строки по
    времени с классом точки; несовпадение числа столбцов - строка пропускается; значение-заглушка - нет точки"""
    base = Path(case) / "postProcessing" / PROBES["name"]
    if not base.is_dir():
        return None
    files = []
    for f in base.glob(f"*/{PROBES['field']}"):
        try:
            files.append((float(f.parent.name), f))
        except ValueError:
            continue
    want = probe_points()
    rows, cols, bad = {}, None, 0
    for _, f in sorted(files, key=lambda x: x[0]):
        locs = []
        for ln in f.read_text(errors="replace").splitlines():
            s = ln.strip()
            if not s:
                continue
            if s.startswith("#"):
                m = re.match(r"#\s*Probe\s+\d+\s*\(([^)]*)\)", s)
                if m:
                    locs.append(tuple(float(x) for x in m.group(1).split()))
                continue
            try:
                v = [float(x) for x in s.split()]
            except ValueError:
                bad += 1
                continue
            n = len(locs) if locs else len(want)
            if len(v) != n + 1:
                bad += 1
                continue
            if locs:          # класс точки - по координатам шапки (не найденные решателем точки могут выпасть)
                cl = [next((w for w in want if abs(w["x"] - x) < 1e-7 and abs(w["z"] - zz) < 1e-6), None)
                      for x, _, zz in locs]
            else:
                cl = want
            cols = cl
            rows[int(round(v[0]))] = [(c, t) for c, t in zip(cl, v[1:])
                                      if c is not None and t == t and abs(t) < PROBE_MISSING]
    if not rows:
        return None
    return dict(dir=f"postProcessing/{PROBES['name']}", files=len(files), rows=rows, skipped_lines=bad,
                points=sum(1 for c in (cols or []) if c is not None))


def flame_arrival(pr: dict | None, t0: int) -> dict:
    """по выборке flameProbes после t0: established_iter - первая итерация, где T оси (z/D 30-45) ≥ 1500 K и вне осевых
    рядов ≥ 1500 K при z/D 30 и при z/D 45; приход на станции (max T станции ≥ 1500 K); след каждые 100 итераций"""
    Tm = FLAME["axis_T_min"]
    if not pr:
        return dict(probes=None, established_iter=None, held_to_end=None, final=None, station_arrival=None, trace=[])
    def metrics(vals):
        ax = [t for c, t in vals if c["kind"] == "axis" and c["station"] in PROBES["axis_stations"]]
        o = {k: [t for c, t in vals if c["kind"] == "off" and c["station"] == st] for k, st in
             PROBES["off_stations"].items()}
        m = dict(axis=max(ax) if ax else None, **{k: (max(v) if v else None) for k, v in o.items()})
        m["ok"] = all(x is not None and x >= Tm for x in m.values())
        return m
    est, arr, trace, last = None, {st: None for st, _ in PROBES["stations"]}, [], None
    for t in sorted(pr["rows"]):
        if t <= t0:
            continue
        vals = pr["rows"][t]
        m = metrics(vals)
        last = dict(time=t, **m)
        if est is None and m["ok"]:
            est = t
        for st in arr:
            if arr[st] is None and any(t_ >= Tm for c, t_ in vals if c["station"] == st):
                arr[st] = t
        if (t - t0) % 100 == 0:
            trace.append([t] + [None if m[k] is None else round(m[k], 1) for k in ("axis", "zD30", "zD45")])
    return dict(probes=dict(dir=pr["dir"], files=pr["files"], points=pr["points"], skipped_lines=pr["skipped_lines"],
                            first=min((t for t in pr["rows"] if t > t0), default=None),
                            last=max((t for t in pr["rows"] if t > t0), default=None)),
                established_iter=est, held_to_end=bool(last and last["ok"]), final=last, station_arrival=arr,
                trace=trace, trace_cols=["time", "axis_zD30_45", "off_zD30", "off_zD45"])


def _xy_max(f: Path, set_name: str, lo: float, hi: float) -> tuple[float | None, int]:
    """max T в файле sets «<набор>_<поле1>_<поле2>....xy» (setFormat raw: distance, затем поля; шапка «#» с именами -
    если есть; как sandiaD_check.read_raw_set) при lo ≤ distance ≤ hi"""
    stem = f.name[:-len(".xy")]
    fields = stem[len(set_name) + 1:].split("_") if stem.startswith(set_name + "_") else []
    names = ["distance"] + fields
    vals = []
    for ln in f.read_text(errors="replace").splitlines():
        s = ln.strip()
        if s.startswith("#"):
            hdr = s[1:].split()
            if "T" in hdr:
                names = hdr
            continue
        xs = s.split()
        if len(xs) != len(names) or "T" not in names:
            continue
        try:
            d, T = float(xs[0]), float(xs[names.index("T")])
        except ValueError:
            continue
        if lo - 1e-9 <= d <= hi + 1e-9 and T == T:
            vals.append(T)
    return (max(vals) if vals else None), len(vals)


def final_sample(case: Path) -> dict | None:
    """перекрёстная проверка flameProbes последней записью с выборкой (sample sets): T оси Centerline при z/D 30-45 и max T
    Radial_30, Radial_45 при r ≥ off_r_min -> dict(time, axis, zD30, zD45, ok) или None (выборки нет)"""
    pp = Path(case) / "postProcessing"
    if not pp.is_dir():
        return None
    best = None
    for f in pp.glob("*/*/Centerline_*.xy"):
        try:
            t = float(f.parent.name)
        except ValueError:
            continue
        if "T" in f.name[len("Centerline_"):-len(".xy")].split("_") and (best is None or t > best[0]):
            best = (t, f)
    if best is None:
        return None
    t, f = best
    D_ = FLAME["D_m"]
    ax, n = _xy_max(f, "Centerline", FLAME["axis_zD"][0] * D_, FLAME["axis_zD"][1] * D_)
    out = dict(time=t, file=f"postProcessing/{f.parent.parent.name}/{f.parent.name}/{f.name}", axis=ax, axis_points=n)
    for zd, key in ((30, "zD30"), (45, "zD45")):
        g = next(iter(sorted(f.parent.glob(f"Radial_{zd}_*.xy"))), None)
        out[key] = _xy_max(g, f"Radial_{zd}", FLAME["off_r_min_m"], 1.0)[0] if g else None
    out["ok"] = all(out[k] is not None and out[k] >= FLAME["axis_T_min"] for k in ("axis", "zD30", "zD45"))
    return out


def flame_state(n_hot: int, t0: int, last_iter: int | None, arrival: dict, final: dict | None) -> dict:
    """холодный старт: установилось ли пламя - наблюдаемо (flameProbes), держится ли к последней выборке, сколько
    итераций после установления; выборка последней записи - перекрёстная проверка (расхождение - флаг, не вердикт)"""
    est = arrival.get("established_iter")
    held = bool(arrival.get("held_to_end"))
    after = max(0, (last_iter or t0) - est) if est is not None else 0
    why = []
    fin = arrival.get("final") or {}
    if not arrival.get("probes"):
        why.append(f"нет выборки {PROBES['name']} (postProcessing/{PROBES['name']}/<время>/T)")
    elif est is None:
        why.append("T ≥ 1500 K на оси при z/D 30-45 и вне осевых рядов при z/D 30 и 45 не достигнута (последняя "
                   f"выборка {fin.get('time')}: ось {fin.get('axis')}, z/D 30 {fin.get('zD30')}, z/D 45 {fin.get('zD45')})")
    elif not held:
        why.append(f"пламя установилось на {est}, но в последней выборке {fin.get('time')} критерий не держится")
    if est is not None and held and after < SURVIVE_MIN:
        why.append(f"после установления пламени ({est}) {after} < {SURVIVE_MIN} итераций")
    disagree = None
    if final is not None and arrival.get("final") is not None:
        disagree = bool(final["ok"]) != bool(arrival["final"]["ok"])
    return dict(established=est is not None and held, established_iter=est, established_from=est, held_to_end=held,
                after_established=after, survived=est is not None and held and after >= SURVIVE_MIN,
                arrival=arrival, final_sample=final, final_sample_disagrees=disagree, not_established=why,
                iters_est=FLAME["iters_est"], n_hot=n_hot)


def rate_profile(iters: dict, t0: int, block: int = 500) -> list[list]:
    """с/итерацию по блокам итераций с химией (ExecutionTime и ClockTime): [от, до, exec, clock] - ставка для полного
    холодного старта пробы 4 (воспламенение растит таблицы ISAT: ставка по ходу счёта, а не по последним 100)"""
    pts = sorted((n, r.get("exec"), r.get("clock")) for n, r in iters.items() if n > t0 and r.get("exec") is not None)
    out = []
    for k in range(0, len(pts), block):
        seg = pts[k:k + block + 1]
        if len(seg) < 2:
            break
        dn = seg[-1][0] - seg[0][0]
        ce = (seg[-1][2] - seg[0][2]) / dn if dn and seg[-1][2] is not None and seg[0][2] is not None else None
        out.append([seg[0][0], seg[-1][0], round((seg[-1][1] - seg[0][1]) / dn, 4) if dn else None,
                    None if ce is None else round(ce, 4)])
    return out


def flag_persistence(iters: dict, t0: int, flags: list) -> dict:
    """устойчивость флагов K3/K4 холодного старта после воспламенения (круг 6, ICHECK_PERSIST): итераций с флагом, доля от
    итераций после t0 + EXCL['cold'], самая длинная серия подряд (n, n + 1, ...); persistent - серия ≥ run_min или доля >
    fraction_gt"""
    post = sum(1 for n in iters if n > t0 + EXCL["cold"])
    its = sorted({m["iter"] for m in flags if m.get("iter") is not None})
    best, best_from, run, frm, prev = 0, None, 0, None, None
    for n in its:
        run, frm = (run + 1, frm) if prev is not None and n == prev + 1 else (1, n)
        if run > best:
            best, best_from = run, frm
        prev = n
    frac = len(its) / post if post else 0.0
    return dict(flag_iters=len(its), post_ignition_iters=post, fraction=round(frac, 6), longest_run=best,
                longest_run_from=best_from, run_min=ICHECK_PERSIST["run_min"], fraction_gt=ICHECK_PERSIST["fraction_gt"],
                persistent=best >= ICHECK_PERSIST["run_min"] or frac > ICHECK_PERSIST["fraction_gt"])


def diag_trace(iters: dict, at: int, before: int = 10) -> list[dict]:
    """fieldMinMax итераций at - before ... at (как diag_trace_before пробы 2; круг 7, ONSET): [{iter, max(T), max(mag(U)),
    min(p)}] - только итерации со строками fieldMinMax"""
    return [dict(iter=n, **{k: iters[n]["diag"].get(k) for k in D.DIAG_KEYS})
            for n in range(at - before, at + 1) if n in iters and iters[n].get("diag")]


def digest_case(case: Path, vid: str) -> dict:
    return _digest_case(case, vid)[0]


def _digest_case(case: Path, vid: str) -> tuple[dict, dict]:
    """(разбор варианта, log_stats журналов: hot, cold) - журналы потоком, каждый - один проход"""
    st = json.loads((case / "_status.json").read_text(encoding="utf-8")) if (case / "_status.json").exists() else None
    var = json.loads((case / "_variant.json").read_text(encoding="utf-8")) if (case / "_variant.json").exists() else None
    t0 = int(float(((var or {}).get("times") or {}).get("chemistry_from") or 0)) or None
    lines, logname = read_log(case, "log.reactingFoam")
    clines, cname = read_log(case, "log.reactingFoam.cold")
    cold = _cold_summary(clines, cname)
    cs = CASE[vid]["start"] == "cold"
    r = evaluate(lines, logname, st, var, vid, case.name, t0, cold, read_probes(case) if cs else None,
                 final_sample(case) if cs else None)
    return r, {k: ll.stats for k, ll in (("hot", lines), ("cold", clines)) if isinstance(ll, LogLines)}


def _cause(cf: dict) -> str:
    """причина FATAL до первой законченной итерации (круг 7, поправка круга 8 - CONFIG_FATAL_R8): FOAM FATAL IO ERROR -
    setup (словарь, поле); FOAM FATAL ERROR до первой строки Time журнала - setup_pre_time (построение решателя: файл,
    словарь, модель - reactingFoam v2512 до первой строки Time строит поля и модели и считает первый setRDeltaT, химию не
    интегрирует); FOAM FATAL ERROR на первой итерации и printStack (сигнал, в том числе в первом setRDeltaT на начальных
    полях) - setup_or_instant (постановка или мгновенный срыв - не различено)"""
    if cf["kind"] == "FOAM FATAL IO ERROR":
        return "setup"
    if cf["kind"] == "FOAM FATAL ERROR" and cf.get("iter") is None:
        return "setup_pre_time"
    return "setup_or_instant"


def evaluate(lines, logname, st, var, vid, case="", t0=None, cold=None, probes=None, final=None, *, cdef=None,
             expect=None, io_rule=False) -> dict:
    """разбор варианта; cdef и expect - описание и план варианта другой пробы (по умолчанию CASE[vid], EXPECT[vid]);
    io_rule - замечание (b) круга 8 (проба 4, sandiaD_probe4_digest.py): FOAM FATAL IO ERROR после первой законченной
    итерации - не K1 (числовой признак), а K1io (не числовой): TERMINATED, если числовых признаков нет"""
    c = CASE[vid] if cdef is None else cdef
    if t0 is None:                                     # нет _variant.json: начало - по плану варианта
        t0 = c["cold"] if c["start"] == "cold" else 5000
    S = scan_log(lines, t0, bounding=c["start"] == "cold", pope=c["start"] == "pope")    # один проход (память)
    P = S["parsed"]
    frozen = D.hot_chemistry(var, "Q4" if c["start"] == "frozen" else "Q0") == "off"
    ex_hi = t0 + (excl(vid) if cdef is None else EXCL["cold"] if c["start"] == "cold" else EXCL["mapped"])
    vio = D.violations(P, st, frozen=frozen, exclude_hi=ex_hi)
    first = vio[0] if vio else None
    n_hot = P["n_hot"]
    gated = max(0, (P["last_iter"] or t0) - ex_hi)
    if first:
        strict = "FAIL"
    elif gated >= D.GATES[1]["min"]:
        strict = "PASS"
    else:
        strict = "INCONCLUSIVE"
    marks, ign, flags = collapse_marks(P, t0, c["start"], S["bounding"] if c["start"] == "cold" else None)
    # круг 6 (CONFIG_FATAL): FATAL до конца первой итерации журнала фазы (или до первой строки Time) - постановка, не K1;
    # круг 7: решение - по кейсу (у холодного старта считаются итерации фазы без химии); причина - cause (снято кругом 8
    # для журнала с химией: см. ниже)
    # круг 8 (CONFIG_FATAL_R8): журнал с химией без единой законченной итерации - SETUP при любом виде FATAL и у R1 после
    # законченной фазы без химии (она постановку химии - TDAC, ODE, механизм - не проверяет); FATAL до первой строки Time
    # журнала с химией у R1 давал K1 с итерацией None и падение разбора (TypeError в diag_trace) - без вывода машины B и
    # сводного; причина - по виду и месту (_cause)
    fs_hot = S["fatal_scan"] if P.get("fatal") else None
    fs_cold = (cold or {}).get("fatal_scan") if (cold or {}).get("fatal") else None
    cold_done = int((cold or {}).get("done_iters") or 0) if cold else 0
    cfg = None
    if fs_cold and fs_cold.get("config"):
        cfg = dict(fs_cold, log_phase="cold", completed_before_case=0)
    elif fs_hot and fs_hot.get("config") and not fs_cold:     # FATAL фазы без химии после её итераций - K1 ниже
        cfg = dict(fs_hot, log_phase="hot", completed_before_case=cold_done)
    if cfg is not None:
        cfg["cause"] = _cause(cfg)
        marks = [m for m in marks if m["mark"] != "K1"]
    elif cold and cold.get("fatal"):
        marks.insert(0, dict(mark="K1", iter=cold["fatal"]["iter"], detail="фаза без химии: " + cold["fatal"]["kind"]))
    if io_rule and cfg is None and fs_hot and fs_hot.get("kind") == "FOAM FATAL IO ERROR":
        k1 = [m for m in marks if m["mark"] == "K1"]
        marks = [m for m in marks if m["mark"] != "K1"] + [
            dict(mark="K1io", iter=m["iter"], detail=m["detail"] + " (FATAL IO после первой законченной итерации - "
                 "окончание, не признак расхождения)") for m in k1]
    code = (st or {}).get("exit_code")
    phase = (st or {}).get("phase")
    setup_phase = code in COLLAPSE[1]["codes"] and phase is not None and phase not in SOLVE_PHASES
    if st is not None and code in COLLAPSE[1]["codes"] and not setup_phase and n_hot > 0 and cfg is None \
            and not any(m["mark"] in ("K1", "K1io") for m in marks):
        marks.append(dict(mark="K2", iter=P["last_iter"], detail=f"_status.json: exit_code {code}, фаза {phase}"))
    numeric = [m for m in marks if m["mark"] in NUMERIC]   # K2 (numeric=False) - не срыв
    flame = flame_state(n_hot, t0, P["last_iter"], flame_arrival(probes, t0), final) if c["start"] == "cold" else None
    surv_from = flame["established_iter"] if flame else ex_hi
    surv_n = flame["after_established"] if flame else max(0, (P["last_iter"] or t0) - surv_from)
    if st is None or code in SETUP_CODES or setup_phase or cfg is not None:
        verdict = "SETUP"
    elif numeric:
        verdict = "COLLAPSE"
    elif code == 33 or n_hot == 0:
        verdict = "NO_HOT"
    elif marks:                                        # только K2: окончание без признака расхождения
        verdict = "TERMINATED"
    elif flame is not None:
        verdict = "SURVIVED" if flame["survived"] else "IGNITION_ONLY"
    elif surv_n >= SURVIVE_MIN:
        verdict = "SURVIVED"
    else:
        verdict = "SHORT"
    fm = numeric[0] if numeric else (marks[0] if marks else None)
    term = termination(S["tail"], st, var, P, cold)
    ok_decl, mism = _declared(var, vid, expect)
    np_ = ((var or {}).get("requested") or {}).get("np") or c["np"]
    spi, span = D.s_per_iter(P["iters"], t_hot0=t0)
    spc, _ = D.s_per_iter(P["iters"], field="clock", t_hot0=t0)
    eq = spi * np_ / 12.0 if spi is not None else None
    run = (var or {}).get("run") or {}
    icheck = None
    if flame is not None:
        v5 = ("COLLAPSE" if verdict == "COLLAPSE" else verdict if verdict in ("SETUP", "NO_HOT", "TERMINATED")
              else "PASS" if n_hot >= IGNITION_CHECK["min_iters"] else "SHORT")
        pers = flag_persistence(P["iters"], t0, flags)
        icheck = dict(verdict="DOUBT" if v5 == "PASS" and pers["persistent"] else v5, verdict_round5=v5,
                      n_hot=n_hot, min_iters=IGNITION_CHECK["min_iters"],
                      first_numeric=numeric[0] if numeric else None, expected_verdict=c.get("expect"),
                      flags=dict(Counter(m["mark"] for m in flags)), persistence=pers)
    if cfg is not None:
        summary = (f"SETUP (FATAL до первой законченной итерации: {cfg['kind']}, журнал {cfg['log_phase']}, итерация "
                   f"{cfg['iter']} - {CAUSE_TEXT[cfg['cause']]}; не срыв в смысле K-признаков)")
    elif verdict == "TERMINATED":
        summary = f"TERMINATED@{fm['iter']} ({term['kind']}, код {code})"
    elif fm and verdict == "COLLAPSE":
        summary = f"COLLAPSE@{fm['iter']} ({fm['mark']})"
    elif verdict == "IGNITION_ONLY":
        summary = (f"IGNITION_ONLY (n_hot {n_hot}; установление - оценка {FLAME['iters_est']['low']}-"
                   f"{FLAME['iters_est']['high']}; " + "; ".join(flame["not_established"]) + ")")
    else:
        summary = verdict + f" (n_hot {n_hot}, после участка {surv_n})"
    if flags and verdict != "COLLAPSE":
        summary += " с флагами " + ", ".join(f"{k}×{n}" for k, n in sorted(Counter(m["mark"] for m in flags).items()))
    am = axis_mode(P, t0, cold)
    rdtd = ((var or {}).get("requested") or {}).get("rdt_damping")
    if rdtd is None and "rdt_damping" not in ((var or {}).get("requested") or {}):
        rdtd = (EXPECT[vid] if expect is None else expect).get("rdt_damping")
    dtg = dt_growth(S["timescales"], t0, rdtd)
    out = dict(case=case, log=logname, verdict=verdict, summary=summary,
               first_collapse=fm, collapse_marks=dict(Counter(m["mark"] for m in marks)),
               ignition_marks=dict(Counter(m["mark"] for m in ign)),
               first_ignition_mark=ign[0] if ign else None,
               cold_flags=dict(Counter(m["mark"] for m in flags)), first_cold_flag=flags[0] if flags else None,
               cold_flag_list=flags[:50], axis_mode=am, dt_growth=dtg,
               strict=dict(verdict=strict, first_violation=first, n_violations=len(vio),
                           per_gate=dict(Counter(v["gate"] for v in vio)),
                           violations_at_first_iter=[v["gate"] for v in vio if first and v["iter"] == first["iter"]]),
               chemistry_from=t0, exclude_to=ex_hi, collapse_from=t0 + EXCL["collapse"],
               collapse_from_K3_K5=t0 + (EXCL["cold"] if c["start"] == "cold" else EXCL["collapse"]),
               survive_from=surv_from, survive_iters=surv_n, flame=flame, n_hot=n_hot,
               ignition_check=icheck,
               rate_profile=rate_profile(P["iters"], t0) if flame is not None else None,
               gated_iters=gated, last_iter=P["last_iter"], exit_code=code, np=np_,
               last_done_iter=max((n for n, x in P["iters"].items() if n > t0 and x.get("exec") is not None), default=None),
               config_fatal=cfg,
               s_per_iter_last=spi, s_per_iter_span_iters=span, s_per_iter_clock_last=spc, s_per_iter_np12_equiv=eq,
               affordable=(eq <= D.AFFORD["max_s_per_iter_np12"]) if eq is not None else None,
               termination=term, cold_phase=cold,
               diag_at_first_collapse=D._diag_at(P["iters"], fm.get("iter") if fm else None),
               diag_trace_before_collapse=(diag_trace(P["iters"], fm["iter"])       # круг 8: итерации нет - трассы нет
                                           if verdict == "COLLAPSE" and fm and fm.get("iter") is not None else None),
               diag_at_first_violation=D._diag_at(P["iters"], first["iter"] if first else None),
               hot_chemistry=("off" if frozen else "on"), declared_ok=ok_decl, declared_mismatches=mism,
               pope_lines_in_log=P["pope_lines"], pope_nan=P["pope_nan"] or S["pope_nan_line"],
               RASModel_in_log=P["RASModel"],
               pope_guard_lines=S["pope_guard_lines"], pope_skipped_max=S["pope_skipped_max"],
               pope_clipped_max=S["pope_clipped_max"],
               pope_build_failed=S["build_fail_lines"] > 0 if c["start"] == "pope" else None,
               pope_build_error_lines=S["build_fail_lines"] if c["start"] == "pope" else None,
               solver_user=run.get("solver_user"))
    if c["start"] == "pope":
        out["pope"] = pope_verdict(out)
    return out


def pope_verdict(r: dict) -> dict:
    """правило R7: Q5 пробы 2 + решатель не от root + строки защиты оси; код 28 - NOT_RUN (среда, не поправка); сборка
    кода кейса не прошла - BUILD_FAIL (исправить C++ и повторить R7)"""
    if r.get("exit_code") == 28:
        return dict(verdict="NOT_RUN", reasons=["код 28: wmake, g++/c++, setpriv, заголовки $FOAM_SRC или пользователь "
                                                "решателя не готовы до счёта - сигнал среды (container_setup), а не "
                                                "вердикт поправки"],
                    wave_a="A8 и A9 остаются вне волны A до повтора R7")
    if r.get("pope_build_failed"):
        return dict(verdict="BUILD_FAIL", reasons=[f"сборка dynamicCode popeCorrection не прошла (строк Failed wmake / "
                                                   f"error: / make *** - {r.get('pope_build_error_lines')}): ошибка в "
                                                   "C++ кейса или среде сборки, а не вердикт поправки на счёте"],
                    wave_a="A8 и A9 ждут повтора R7 после исправления C++ (из волны A не выводятся)")
    fc = r.get("first_collapse") or {}
    cf = r.get("config_fatal")
    if cf and not cf.get("names_pope") and (cf.get("cause") == "setup" or cf.get("iter") is None):
        # круг 7 (POPE_SETUP): FOAM FATAL IO ERROR до первой законченной итерации, не называющий поправку (popeCorrection,
        # checkSecurity, codedFvSource, dynamicCode), - постановка R7, а не вердикт поправки: как NOT_RUN и BUILD_FAIL;
        # поправка круга 8: и любой FATAL или printStack до первой строки Time (построение решателя и первый setRDeltaT -
        # поправка в них не вычисляется; v2512 печатает «cannot find file» как FOAM FATAL ERROR, не IO); FOAM FATAL ERROR
        # или printStack на первой итерации (после строки Time) - FAIL по правилу Q5 (20 итераций без FATAL)
        pre = cf.get("iter") is None
        return dict(verdict="SETUP_FAIL", reasons=[
            f"FATAL до первой законченной итерации ({cf.get('kind')}, журнал {cf.get('log_phase')}, "
            + ("до первой строки Time" if pre else f"итерация {cf.get('iter')}") + f": «{cf.get('message')}») не "
            f"называет поправку - постановка R7 ({CAUSE_TEXT[cf['cause']]})"
            + ("; до первой строки Time решатель только строит поля и модели и считает первый setRDeltaT - поправка Pope "
               "в них не вычисляется" if pre else "") + "; поправка Pope не считала ни одной итерации; не вердикт поправки"],
            wave_a="A8 и A9 ждут повтора R7 после исправления постановки (из волны A не выводятся)")
    q5 = D.q5_verdict(dict(r, fatal_iter=fc.get("iter") if fc.get("mark") == "K1" else (cf or {}).get("iter")))
    why = list(q5["reasons"])
    if cf:          # круг 6: FATAL до первой законченной итерации; круг 7 - кроме IO ERROR не о поправке (SETUP_FAIL)
        why.append(f"FATAL до первой законченной итерации ({cf['kind']}, журнал {cf['log_phase']}: «{cf.get('message')}»; "
                   + ("называет поправку" if cf.get("names_pope") else CAUSE_TEXT[cf["cause"]]) + "): поправка Pope не "
                   "считала ни одной итерации - по правилу Q5 (20 итераций без FATAL) FAIL")
    if not r.get("solver_user"):
        why.append("run не записан или run.solver_user не задан - решатель от root не исключён")
    if r.get("pope_guard_lines", 0) < D.Q5_RULE["pope_lines_min"]:
        why.append(f"строк popeCorrection с skipped/clipped {r.get('pope_guard_lines')} < {D.Q5_RULE['pope_lines_min']}")
    ok = not why
    return dict(verdict="PASS" if ok else "FAIL", reasons=why,
                wave_a="A8 и A9 возвращаются в волну A" if ok else "A8 и A9 остаются вне волны A")


def _surv(res: dict, vid: str) -> bool:
    r = res.get(vid)
    return bool(r) and r["verdict"] == "SURVIVED" and r.get("declared_ok") is True


def r0_control(r0: dict | None) -> dict:
    """контроль R0 - правило Q0 пробы 2 по строгим воротам (первое нарушение 5136 ± 3, заявленное подтверждено); круг 7:
    R0 SETUP или NO_HOT - так и называется (FATAL до первой законченной итерации - с видом), а не «FAIL на None»"""
    if r0 is None:
        return dict(D.q0_control(None), failure="нет R0")        # круг 6: имя варианта пробы 3, а не Q0
    s = r0["strict"]
    out = D.q0_control(dict(verdict=s["verdict"], first_violation=s["first_violation"], last_iter=r0["last_iter"],
                            declared_ok=r0["declared_ok"], declared_mismatches=r0["declared_mismatches"]))
    cf = r0.get("config_fatal")
    if r0.get("verdict") in ("SETUP", "NO_HOT") and (cf or out["failure"] is not None):     # действительный - не трогать
        why = (f"FATAL до первой законченной итерации: {cf.get('kind')}, журнал {cf.get('log_phase')} - "
               f"{CAUSE_TEXT[cf['cause']]}" if cf else f"код {r0.get('exit_code')}, фаза "
               f"{(r0.get('termination') or {}).get('phase')}")
        out = dict(out, valid=False, reproduces=False, failure=f"R0 {r0['verdict']} ({why})")
    return out


# H4 в пробе 4 (круг 5, записано до прогона): r0 0,02 мм снимает только вырожденную грань - объём первого ряда
# 0,5 (r1² - r0²) θ Δz при r1 0,311092 мм - 0,996 нынешнего, наименьший объём 1,27e-12 м3 и отношение 7,2e5 те же; m2 с
# той же схлопнутой осью (21fe) считал 12394-13591 итераций - одной грани для срыва мало. Объём - отдельным вариантом
PROBE4_H4 = ("H4 (грань): m3g с осью конечного радиуса r0 0,02 мм (внутренний патч symmetryPlane, без вырожденных призм) - "
             "меняет только вырожденную грань: объём первого ряда 0,996 нынешнего, отношение объёмов 7,2e5 то же; дожил "
             "- причинна вырожденная грань оси; сорвался - грань одна не причинна, объём не проверен (m2 с той же осью в "
             "21fe - 12394-13591 итераций: одной грани для срыва мало)")
PROBE4_H4_VOLUME = ("H4 (объём): m3g с удвоенным первым радиальным шагом (0,62 мм: объём осевого ряда около ×4, отношение "
                    "объёмов около /4 - оценка) или осью r0 = r1 (первый ряд - кольцо 0,31-0,62 мм, объём около ×3) - "
                    "отделяет «отношение объёмов» от «вырожденной грани»; читается в паре с H4 (грань)")
PROBE4 = [PROBE4_H4, PROBE4_H4_VOLUME,
          "возврат T4 (радиация) и проба outlet lInf 0,1 м (H6)",
          "--inlet pipe: трубки топлива и пилота 100 мм учебника перед z = 0 на сетке v3 (T1)"]
PROBE4_H4_N = 2          # пункты H5 пробы 4 - после пары H4 (грань, объём)
PROBE4_H5_REPEAT = ("повтор R11 (H5: --rdt-damping 0.5 --n-outer 2, np 12, горячий старт) с окном ≥ 310 итераций с химией: "
                    "в пробе 3 итога нет (SHORT, TERMINATED, SETUP, кейса нет или контроль R0 недействителен)")
# круг 5: R11 сорвался - потолок ×2 на колебаниях моды меньше ×2, вероятно, не срабатывал: то демпфирование, которое
# срабатывает, R11 не проверил. Круг 7 (поправка): «вероятно» - по оценке, не по dt_growth: глобальные строки Overall ячеек
# моды не видят (DAMP_NOTE) - сработал ли потолок там, не наблюдаемо
PROBE4_H5_TIGHT = ("H5 (тесное демпфирование): m3g + --rdt-damping 0.1-0.2 (потолок роста шага ×1,11-1,25 за итерацию) при "
                   "nOuterCorrectors 1 (цена как P1) и/или maxCo ниже 0,15 (действует на осевые ячейки - их шаг ограничен "
                   "числом Куранта; ключа --max-co в calib_sandiaD.sh нет - новый код): R11 сорвался; потолок ×2 колебаний "
                   "моды, по оценке, не касается (колебание min(p) около 20 Па за итерацию шаг потока вдвое не меняет), "
                   "а сработал ли он в ячейках моды - не наблюдаемо: dt_growth глобален (DAMP_NOTE)")
PROBE4_H5_SPLIT = ["m3g + --rdt-damping 0.5 без второго корректора (nOuterCorrectors 1: цена как P1) - снимает ли одно "
                   "демпфирование моду оси и срыв", "m3g + --n-outer 2 без демпфирования - держит ли один второй "
                   "корректор (R11 по замеру не по карману: два корректора - химия дважды за итерацию)"]
PROBE4_SEAM_OUTLET = ("Q0 + заполнение рядов 294-319 m3g продолжением ряда 293 после mapFields (новый код; выход остаётся "
                      "на 650 мм) - делит шов и положение выхода; второй способ - m3g с гладким уклоном без шва, выход 650 мм")
# полный холодный старт - проба 4; чего не хватает в коде (круг 4, записано до прогона пробы 3)
PROBE4_COLD_MISSING = [
    "calib_sandiaD.sh: functions.flameProbes ставится только при --init cold - продолжению --init case:<кейс R1> нужен "
    "ключ (например --flame-probes) или наследование от кейса холодного старта, иначе выборки пламени нет",
    "sandiaD_probe3_digest.py: логика пламени (established_iter, held_to_end, SURVIVED/IGNITION_ONLY по flameProbes, "
    "флаги K3/K4 холодного старта) - только при start == 'cold'; продолжению нужен свой вид старта с родословной "
    "холодного старта (иначе общее правило SURVIVED/SHORT)",
    "сдвиг итераций: chemistry_from продолжения - запись R1, а не 5300; начало химии, 300 итераций воспламенения и "
    "станции flameProbes должны переноситься из R1 (_variant.json продолжения - поле родословной)"]
PROBE4_COLD_LONGER = ("полный холодный старт: продолжение последней записи R1 (--init case:<кейс R1>, m3g, chemistry on) до "
                      "наблюдаемого установления пламени (flameProbes, FLAME) и ещё 300 итераций - длина по приходу "
                      "пламени на станции R1 (station_arrival) и ставке R1 (rate_profile), не по оценке FLAME; R1 "
                      "IGNITION_ONLY без срыва (ignition_check PASS) - первым в пробе 4. Точка продолжения - последняя "
                      "восстановленная запись времени в корне кейса SandiaD3_kE_C1_1.52_m3g_tdac_EDC05_r1 (после "
                      "reconstructPar processor*/<время> удаляются; кейс - в S3 прогона; --init case: копирует корневые "
                      "записи); R1 кончился до reconstructPar (FATAL, сторож) - запись только в processor*/<время>: "
                      "сначала reconstructPar -latestTime. До запуска не хватает кода: " + "; ".join(PROBE4_COLD_MISSING))
CONFIRM_NP = 12          # np P1/R0: дожившие на другом np (R1 - 44) подтверждаются на 12 до пересборки волны A

# ---------------------------------------------------------------------------------------------------------------- круг 6
# Проверка круга 5 (10.12.2026), записано до прогона пробы 3 - время записи: коммит. acceptance(), COLLAPSE, VERDICTS,
# AXIS_MODE, DAMP, DELAY, IGNITION_CHECK и тексты CASES не меняются: их копия - в jobs_calib_v3_probe3.json, с которым
# запускаются машины пробы 3 (test_comb_l123 сверяет файл с ними; файл заданий не пересобирается). Уточнения ниже
# действуют там, где расходятся с ними (ROUND6['supersedes'], acceptance_round6()); прежние имена исходов сохранены.
CAUSE_TEXT = dict(setup="постановка (словарь, поле)", setup_or_instant="постановка или мгновенный срыв - не различено",
                  # круг 8 (CONFIG_FATAL_R8): FOAM FATAL ERROR до первой строки Time журнала - счёта ещё нет
                  setup_pre_time="постановка (до первой строки Time: построение решателя - файл, словарь, модель; "
                                 "счёта ещё нет)")
CONFIG_FATAL = dict(
    text="FATAL до первой законченной итерации (круг 6, поправка круга 7): первая строка FOAM FATAL ERROR, FOAM FATAL IO "
         "ERROR или printStack раньше первой законченной итерации кейса (ни одной строки ExecutionTime после «Time = N», "
         "в том числе до первой строки Time; у холодного старта считаются и итерации фазы без химии, "
         "log.reactingFoam.cold) - SETUP (config_fatal: вид, журнал, итерация, первая строка сообщения message - пути "
         "укорочены, причина cause), а не K1 и не COLLAPSE: эволюции счёта, о которой судят признаки срыва, ещё нет - не "
         "срыв в смысле K-признаков, вывода нет. Причина - по виду, не утверждается сверх него: FOAM FATAL IO ERROR - "
         "постановка (словарь, поле); FOAM FATAL ERROR или printStack - постановка или мгновенный срыв, не различено (так "
         "же, «Integration steps greater than maximum», кончился и срыв P1 c5d5; прецеденты постановки - c5d5 P4, n_hot "
         "0, и Q5 пробы 2, n_hot 1; поправка круга 8: FOAM FATAL ERROR до первой строки Time - постановка, "
         "setup_pre_time). Холодный старт (поправка круга 8, CONFIG_FATAL_R8): FATAL любого вида журнала с химией до "
         "первой его законченной итерации после законченных итераций фазы без химии - тоже SETUP (фаза без химии "
         "постановку химии не проверяет; было в круге 7: FOAM FATAL ERROR или printStack там - K1). R11 "
         "с SETUP - в пробу 4 повтор R11 (PROBE4_H5_REPEAT), а не PROBE4_H5_TIGHT, чтения «H5 при этих настройках срыв "
         "не сняла» нет; R1 - чтения «холодный старт сорвался ... шаблон v3 на m3g неустойчив» нет, ignition_check "
         "SETUP, повтор проверки воспламенения (PROBE4_R1_REPEAT); R7 с FOAM FATAL IO ERROR не о поправке - вердикт "
         "поправки SETUP_FAIL (постановка R7: A8 и A9 ждут повтора, из волны A не выводятся; поправка круга 8 - и любой "
         "FATAL или printStack до первой строки Time не о поправке), с FATAL о поправке (popeCorrection, checkSecurity, "
         "codedFvSource, dynamicCode в строке FATAL и 20 следующих) или FOAM FATAL ERROR и printStack на первой итерации "
         "- FAIL по правилу Q5 (POPE_SETUP); R0 - контроль недействителен, «R0 "
         "SETUP (FATAL до первой законченной итерации: ...)». FATAL после хотя бы одной законченной итерации кейса - K1, "
         "числовой признак срыва, как раньше")
PAST_R0 = dict(
    iters=50, ids=("R3", "R4", "R5", "R11"),
    text="пережил точку срыва контроля (круг 6, поправка круга 7): R3, R4, R5, R11 SHORT или TERMINATED (числового "
         "признака срыва нет) при действительном контроле R0 той же пробы: N = последняя законченная итерация варианта "
         "(last_done_iter; нет - last_iter) - первый признак срыва R0 (5136 ± 3; поправка круга 8, PAST_R0_R8: R0 не "
         "COLLAPSE - точки срыва нет, «контроль R0 не сорвался - пережить нечего; о гипотезе вывода нет»; было - его "
         "первое строгое нарушение). N ≥ 50 - «пережил точку срыва контроля на N итераций»: свидетельство в пользу "
         "гипотезы варианта, слабее SURVIVED (300 итераций после участка не набрано), но не слабее «частичного эффекта» COLLAPSE с Δ > +50 "
         "(DELAY): срыв на следующей итерации дал бы Δ = N + 1 > 50, то есть N - нижняя граница сдвига срыва. TERMINATED "
         "с survive_iters ≥ 300 (счёт пройден, окончание K2 - например код 31 reconstructPar после счёта): «насчитал "
         "N ≥ 300 итераций без признака срыва, кончился K2 (фаза, код)» - по счёту свидетельство уровня SURVIVED, но "
         "правило волны A к нему не применяется (вердикт TERMINATED, не SURVIVED) - подтверждение повтором. N < 50 - о "
         "гипотезе вывода нет, как раньше (N < 0 - «кончился за |N| итераций до точки срыва R0»). R11: ключи H5 не "
         "отделены от повторной химии в шаге (R11_DOUBLE); повтор R11 в пробе 4 (PROBE4_H5_REPEAT) остаётся - итога "
         "SURVIVED или COLLAPSE у R11 нет. Контроль R0 недействителен или на другой машине - не ранжируется")
ICHECK_PERSIST = dict(
    run_min=10, fraction_gt=0.10,
    text="устойчивость флагов K3/K4 холодного старта (круг 6, поправка круга 7): итерации с флагом K3 (bounding k|ε) или "
         "K4 (невязка p первого корректора > 0,5) после 300 итераций воспламенения - серия ≥ 10 итераций подряд или "
         "доля > 10 % итераций после воспламенения - флаги устойчивые: ignition_check DOUBT вместо PASS (verdict_round5 "
         "- прежний), фраза «не числовой отказ шаблона v3» не пишется, cold_flags называет настоящий вердикт "
         "ignition_check (DOUBT, SHORT, ...), полный холодный старт (PROBE4_COLD_LONGER) - не первым в пробе 4, а после "
         "пункта H5 (сначала разбор флагов, cold_flag_list). R1 SURVIVED при DOUBT: правило 1 остаётся, но первым "
         "пунктом - разбор флагов до подтверждения на np 12 (flag_review_first), H1/H2 - «под сомнением: числовой отказ "
         "шаблона v3 не исключён». Почему 10 и 10 % - суждение, калибровки нет (журнала холодного старта с химией в "
         "репозитории нет): переходный bounding при проходе фронта через ячейку - событие на несколько итераций, фронт "
         "идёт по ряду около 20-80 итераций (m1 fdab, FLAME - оценка), поэтому у переходных флагов серии короче 10, а "
         "доля - не больше одной итерации из 10; 10 подряд - та же длина серии, что у моды оси (AXIS_MODE['min_iters']); "
         "10 итераций подряд или каждая десятая - уже не проход фронта, а неограниченное поле, которое держится")
ONSET = dict(
    keys=("max(T)", "min(p)"), axis_r_max_m=6.2e-4, mode_dz_m=0.010, inlet_z_max_m=0.10,
    trace_before=10, base=(10, 7), scan=(6, 0), jump_factor=10.0, jump_floor={"max(T)": 0.5, "min(p)": 50.0},
    rows=dict(inlet="ряды 0-148 m3g (149 из 320: центры z < 0,1 м)",
              mode="10 мм - 3 ряда m3g у пары max(T) (dz 3,1 мм) и 2 ряда у пары min(p) (dz 4,9 мм) с каждой стороны"),
    text="место начала срыва (круг 6, поправка круга 7 - по трассе, а не по одному снимку): diag_trace_before_collapse - "
         "fieldMinMax итерации первого признака срыва и 10 до неё (как diag_trace_before пробы 2). База - итерации "
         "-10...-7 от первого признака (4 итерации - два периода моды; нужно ≥ 2 со строками fieldMinMax), окно - "
         "-6...0. Ключ (max(T), min(p)) ушёл на итерации окна, если его ячейка не из ячеек базы этого ключа или значение "
         "за итерацию (только подряд идущие) изменилось больше чем в 10 раз против наибольшего |Δ| базы и не меньше "
         "0,5 K (max(T)) или 50 Па (min(p)). Начало - первая итерация окна, где ушёл хоть один ключ; место - по ушедшим "
         "ключам: ячейки моды - осевой ряд (r < 6,2e-4 м) и не дальше 10 мм по z от середины своей пары (своя серия оси "
         "варианта, иначе R0, иначе Q0 пробы 2: z 0,2895 и 0,4737 м; 3 ряда m3g у пары max(T), 2 - у пары min(p)); вход "
         "- z < 0,1 м (ряды 0-148 m3g); иначе - other. Ключ на своём месте без скачка (max(T) горящего факела всегда в "
         "паре моды) в место не идёт. site: mode_cells - ушли в ячейки моды (и, может быть, other), не у входа; inlet - "
         "ушли у входа (и, может быть, other), не в ячейки моды; mixed - на одной итерации и туда, и туда - не "
         "различено; other - только other; in_place - до первого признака включительно ни один ключ не ушёл (по "
         "fieldMinMax место не видно); early - ушёл уже на первой итерации окна (-6): начало, может быть, раньше трассы "
         "- не определено; unknown - нет трассы или базы. Пороги - суждение по трассам пробы 2 (6ec0; данных пробы 3 "
         "нет): в моде |Δ| max(T) до 0,24 K, дрейф Q4 без химии - 1,3 K за итерацию, |Δ| min(p) около 20-25 Па; мода "
         "рвётся у Q0 на 5133 (max(T) на ряд ниже, z 0,2849, min(p) к z 0,383 - mode_cells на 5133, за 3 итерации до "
         "5136) и у Q3 на 5133 (скачок -2,3 K и +237 Па в парах - mode_cells), а у входа ключи оказываются лишь на "
         "5135-5136 - следствие срыва, не начало. max|U| пишется рядом, в место не входит. Чтение: COLLAPSE R3, R4 или "
         "R5 с site inlet при моде оси (или неопределённой моде) - «ослаблена» (один прогон, не опровержение) вместо «не "
         "опровергнута»: срыв начался у входа, вдали от ячеек моды, а изменение варианта (пилот - H1, спутный поток - "
         "H6 - действуют у входа; R3 - H2) срыв у входа не сняло - для H1 и H6 информативно и при моде; Δ > +50 против "
         "R0 - по-прежнему частичный эффект; mode_cells, mixed, other, in_place, early, unknown - прежнее чтение. У R0 и "
         "R11 место пишется (mechanism.onset): у контроля R0 site inlet - мода как спусковой механизм срыва контроля по "
         "месту начала не подтверждена")
DAMP_NOTE = dict(
    short="глобальные экстремумы строк Overall ячеек моды не видят: max шага прижат к maxDeltaT, min - первый ряд входа "
          "(0,15 × 0,3 мм / 62,8 м/с ≈ 7,2e-7 с); damping_engaged о ячейках моды неинформативен по построению",
    text="демпфирование LTS (круг 6; поправка DAMP и CASES[R11]): dt_growth и damping_engaged считаются только по "
         "глобальным экстремумам строк setRDeltaT Overall, а они ячеек моды не видят: max шага прижат к maxDeltaT "
         "(rDeltaT.clamp_min(1/maxDeltaT) - дальнее медленное поле), min - первый ряд входа (Flow min P1 c5d5 7,175e-7 с "
         "≈ 0,15 × 0,3 мм / 62,785 м/с; max|U| - в (2,07e-4, 0, 0), срез струи), а не осевые ряды моды (dz 3,1-4,9 мм, "
         "шаг по числу Куранта порядка 1e-5-5e-5 с - оценка). Поэтому unlikely ожидаем по построению и о демпфировании "
         "в ячейках моды ничего не говорит, possible - тоже не о них; вывода «работал, вероятно, только nOuterCorrectors "
         "2» из damping_engaged нет (прежняя фраза разбора снята). Фраза CASES[R11] «у осевых рядов Flow min около 7e-7 "
         "с» неверна: 7e-7 - первый ряд входа; вывод о Q1 (maxDeltaT 1e-4) держится у пары max(T) (z 0,29 м), у пары "
         "min(p) (z 0,47 м) - на грани (оценка). Отношения - только по подряд идущим итерациям (b = a + 1): пропуск строк "
         "Overall рвёт пару (тест). Шаг в ячейках моды наблюдаем только probes поля rDeltaT в (2,07e-4, 0, z) при z "
         "0,2879, 0,2910, 0,4713, 0,4762 м (новый код calib_sandiaD.sh) - проба 4: решатель и calib_sandiaD.sh во время "
         "пробы 3 не меняются")
R11_DOUBLE = dict(
    text="R11 на уровне решателя (круг 6): nOuterCorrectors 2 повторяет весь цикл PIMPLE внутри шага - и "
         "reaction->correct() (EDC + TDAC/ISAT, решение химии), и решение P1 излучения - дважды за итерацию; часы ISAT "
         "(timeSteps_) идут вдвое быстрее: срок точки chPMaxLifeTime 1000 вызовов - 500 итераций, вне окна R11 353-473 "
         "итерации (оценка, эффект мал). Чтения R11 SURVIVED (с модой и без), Δ > +50 и «пережил точку срыва контроля» "
         "не отделяют H5 (демпфирование и связь p-U-h-Y в шаге) от повторной химии и излучения в шаге - «ключи H5 или "
         "повторная химия в шаге». Делит - одно демпфирование при nOuterCorrectors 1 (PROBE4_H5_DAMP_ONLY, цена как P1) - "
         "первым пунктом горячего старта пробы 4")
PARTIAL = dict(
    r0="контроль R0 на другой машине - сводный разбор по обеим",
    command="python3 routes/gtu/combustor/sandiaD_probe3_digest.py --run-dir <каталог прогона с "
            "calib-sandiaD-v3-probe3-a и calib-sandiaD-v3-probe3-b> --out <каталог прогона>/probe3_results.json",
    lost="машина {m} не дала кейсов",
    text="разбор одной машины (круг 6, поправка круга 7 - как отличить его от сводного): разбор машины (scope machine) - "
         "в корне каталога разбора есть _part.json (задание пишет $GTU_OUT/_part.json перед разбором: probe3_results_A.json "
         "- R0, R3, R4, R7, R11; probe3_results_B.json - R1, R5, R8, R9, R10); сводный (scope combined) - в корне "
         "_part.json нет (каталог прогона с calib-sandiaD-v3-probe3-a и -b, их _part.json - в подкаталогах). В разборе "
         "машины нет кейсов машины A - R0 нет не потому, что контроль недействителен: control - «контроль R0 на другой "
         "машине - сводный разбор по обеим», чтения горячего старта (R3-R5, R8-R11) - «не ранжируется здесь», mode_state "
         "- other_machine; нет кейсов машины B (R1, R5, R8-R10) - разбор тоже частичный; правило волны A не применяется "
         "(rule None, partial - каких машин нет); итог пробы 3 - только сводный разбор. В сводном разборе машина без "
         "кейсов (спот потерян, квота, сбой задания; _part.json её есть или нет) - не «на другой машине», а «машина X не "
         "дала кейсов» (lost): правила волны A применяются к имеющимся кейсам предварительно (provisional, build_wave_a "
         "false; правило 1 по R1 при машине B - окончательно), первым пунктом пробы 4 - повтор потерянной половины "
         "(PROBE4_REPEAT_HALF); R0 нет из-за потери машины A - контроль недействителен («нет R0: машина A не дала "
         "кейсов»), горячий старт не ранжируется; кейса R1 нет при машине B - повтор проверки воспламенения "
         "(PROBE4_R1_REPEAT)")
R3_BOTH = dict(
    text="R3 - оба чтения и для наблюдаемого (круг 6): выход m3t стоит на месте прежнего шва (498,694 мм - грань рядов "
         "293/294 m3g, z 0,49869 м; ряды 294-319 m3g после mapFields - значения 0.orig), так что на m3t шов и выход не "
         "разделены и в наблюдаемом. Мода min(p) в осевом ряду исчезла или сместилась вверх по потоку больше 10 мм против "
         "R0 - «согласуется с чтением 2 (выход); чтение 1 (шов) не исключено - делит проба 4 (PROBE4_SEAM_OUTLET)», а не "
         "«приписывается выходу, а не шву» (как и H2 при R3 SURVIVED: «шов или положение выхода (не разделены)»); на "
         "месте (|dz| ≤ 10 мм) - слабое свидетельство только против гашения моды выходом (чтение 2 в этой части), о шве "
         "как спусковом механизме срыва не говорит; вниз по потоку больше 10 мм - вывода нет, как раньше")
PROBE4_H5_DAMP_ONLY = ("H5 (одно демпфирование): m3g + --rdt-damping 0.2 (потолок роста шага ×1,25 за итерацию) при "
                       "nOuterCorrectors 1 - цена как P1, горячий старт, np 12, цепочкой после контроля R0 на машине A (в "
                       "пробе 3 этот слот A после конца R0 - около 535 итераций по ставке планирования P1, оценка - пустует: "
                       "задания пробы 3 уже запущены); отделяет демпфирование от второго корректора и повторной химии в "
                       "шаге (R11_DOUBLE), которые R11 не делит; первым пунктом горячего старта пробы 4 (круг 6)")
ROUND6 = dict(
    date="10.12.2026", basis="проверка круга 5 пробы 3 (до прогона): мелкие замечания двух проверяющих",
    preregistration="коммит с этим текстом - время записи чтений; jobs_calib_v3_probe3.json несёт acceptance круга 5",
    config_fatal=CONFIG_FATAL, past_r0=PAST_R0, ignition_persistence=ICHECK_PERSIST, onset=ONSET, damp_note=DAMP_NOTE,
    r11_double=R11_DOUBLE, partial=PARTIAL, r3_both=R3_BOTH, probe4_h5_damp_only=PROBE4_H5_DAMP_ONLY,
    supersedes=[
        dict(where="acceptance K1, VERDICTS COLLAPSE", was="K1 (FOAM FATAL или printStack) - на любой итерации, COLLAPSE",
             now="FATAL до конца первой итерации журнала фазы - SETUP (CONFIG_FATAL)",
             why="ошибка постановки давала COLLAPSE (K1): R11 - PROBE4_H5_TIGHT и «H5 срыв не сняла», R1 - «шаблон v3 "
                 "неустойчив»"),
        dict(where="mechanism H5 при R11 SHORT/TERMINATED; R3-R5 SHORT/TERMINATED", was="о H5 вывода нет / нет чтения",
             now="N ≥ 50 после точки срыва R0 - «пережил точку срыва контроля на N итераций» (PAST_R0)",
             why="R0 детерминирован (5136 у P1 c5d5 и Q0); запас окна R11 - 14 %: SHORT дожившего R11 правдоподобен, его "
                 "свидетельство терялось"),
        dict(where="IGNITION_CHECK, mechanism cold_flags, правило 6", was="PASS при любом числе флагов K3/K4",
             now="устойчивые флаги - ignition_check DOUBT, PROBE4_COLD_LONGER не первым (ICHECK_PERSIST)",
             why="сотни подряд bounding или p0 > 0,5 давали PASS и многочасовой холодный старт первым в пробе 4"),
        dict(where="AXIS_MODE text, CASES[R3].why, acceptance (R3), README", was="исчезла или вверх - приписывается "
             "выходу, а не шву", now="согласуется с чтением 2 (выход); чтение 1 (шов) не исключено (R3_BOTH)",
             why="выход m3t - на грани прежнего шва (z 0,49869 м): исход не различает шов и выход"),
        dict(where="_collapse_reading R3-R5 при моде", was="не опровергнута при любой моде",
             now="начало срыва у входа (ONSET site inlet) - ослаблена",
             why="место начала срыва хранится (diag_at_first_collapse), но не читалось"),
        dict(where="DAMP text, CASES[R11].why, _damp_text, README", was="unlikely - на глобальных экстремумах не "
             "работало; работал, вероятно, только nOuterCorrectors 2; у осевых рядов Flow min около 7e-7 с",
             now="damping_engaged неинформативен о ячейках моды по построению; 7e-7 - первый ряд входа (DAMP_NOTE)",
             why="max шага прижат к maxDeltaT, min - первый ряд входа"),
        dict(where="чтения R11 SURVIVED, Δ > +50", was="ключи H5", now="ключи H5 или повторная химия в шаге (R11_DOUBLE)",
             why="nOuterCorrectors 2 вызывает химию и P1 дважды за итерацию"),
        dict(where="r0_control, mechanism.control, wave_a_rule3 в разборе одной машины",
             was="контроль R0 недействителен (нет Q0), правило 6",
             now="контроль R0 на другой машине - сводный разбор по обеим; rule None (PARTIAL)",
             why="на машине B нет R0, на A - R1: частичный разбор объявлял контроль недействительным"),
        dict(where="правило 6 (next_probe)", was="первым - H4 (или полный холодный старт R1)",
             now="первым пунктом горячего старта - PROBE4_H5_DAMP_ONLY; полный холодный старт при ignition_check PASS - "
                 "первым, как раньше (машина холодного старта)",
             why="R11 не делит демпфирование и второй корректор с повторной химией"),
    ])

# ---------------------------------------------------------------------------------------------------------------- круг 7
# Проверка круга 6 (10.12.2026), записано до прогона пробы 3 - время записи: коммит. Тексты круга 6 выше поправлены на
# месте (CONFIG_FATAL, PAST_R0, ICHECK_PERSIST, ONSET, PARTIAL; пометка «поправка круга 7»); было, стало и почему -
# ROUND7['supersedes']. acceptance() и тексты CASES (копия в jobs_calib_v3_probe3.json) по-прежнему не меняются.
PROBE4_R1_REPEAT = ("повтор R1 (проверка воспламенения: --init cold --cold 5300, np 44, flameProbes, счёт с химией до "
                    "мягкого срока): в пробе 3 итога нет (SETUP, NO_HOT, SHORT, TERMINATED, IGNITION_ONLY с "
                    "ignition_check SHORT - поправка круга 8, или кейса нет) - без него вопрос "
                    "холодного старта (H1/H2 частью, длина и цена полного холодного старта) выпадает из пробы 4")
PROBE4_R1_FLAGS = ("разбор флагов K3/K4 R1 (cold_flag_list, ignition_check.persistence: поле, min, серия, доля) до "
                   "подтверждения на np 12: флаги устойчивые (ignition_check DOUBT) - числовой отказ шаблона v3 не "
                   "исключён; подтверждение на np 12 - с --diag, флаги считаются так же (ICHECK_PERSIST)")
PROBE4_REPEAT_HALF = ("повтор половины пробы 3 машины {m} ({ids}) тем же заданием calib-sandiaD-v3-probe3-{ml} "
                      "(jobs_calib_v3_probe3.json): в сводном разборе кейсов этой машины нет ({part}) - правила волны A по "
                      "половине пробы предварительны")
POPE_SETUP = dict(
    text="R7 с FATAL до первой законченной итерации (круг 7): FOAM FATAL IO ERROR (постановка: словарь, поле), не "
         "называющий поправку (popeCorrection, checkSecurity, codedFvSource, dynamicCode в строке FATAL и 20 следующих), - "
         "вердикт поправки SETUP_FAIL: постановка R7, «FATAL (вид, журнал, первая строка сообщения) - повторить R7 после "
         "исправления; A8 и A9 ждут, из волны A не выводятся», как NOT_RUN и BUILD_FAIL; FATAL, называющий поправку, и "
         "FOAM FATAL ERROR или printStack (постановка или мгновенный срыв - не различено) - FAIL по правилу Q5 (20 "
         "итераций без FATAL), как раньше (Q5 пробы 2 - FATAL checkSecurity). Поправка круга 8 (ROUND8): любой FATAL или "
         "printStack до первой строки Time журнала, не называющий поправку, - тоже SETUP_FAIL: до первой строки Time "
         "решатель строит поля и модели и считает первый setRDeltaT - поправка Pope в них не вычисляется, а v2512 "
         "печатает «cannot find file» как FOAM FATAL ERROR, не IO (журнал e42c пробы v2); FOAM FATAL ERROR или printStack "
         "на первой итерации (после строки Time) не о поправке - FAIL по Q5, как раньше")
ROUND7 = dict(
    date="10.12.2026", basis="проверка круга 6 пробы 3 (до прогона): два крупных и мелкие замечания двух проверяющих",
    preregistration="коммит с этим текстом - время записи чтений круга 7; jobs_calib_v3_probe3.json несёт acceptance "
                    "круга 5, круг 6 и 7 - в probe3_results.json (round6, round7)",
    pope_setup=POPE_SETUP, probe4_r1_repeat=PROBE4_R1_REPEAT, probe4_repeat_half=PROBE4_REPEAT_HALF,
    probe_locations_sha256="c0b8f9061de7badc800f2e49ab50bf9e0a881652916c85d2c420d32f405a4afc",
    setup_dependency="sandiaD_probe3_digest.py и sandiaD_probe_digest.py (импорт) - зависимость постановки R1: "
                     "calib_sandiaD.sh при --init cold зовёт --probe-locations без || true (отказ - код 27); пока идёт "
                     "проба 3, оба импортируются python3 контейнера (Ubuntu образа 2512), вывод --probe-locations - байт в "
                     "байт как у 5091d5e (sha256 вывода с переводом строки, 923 байта - probe_locations_sha256; тест)",
    supersedes=[
        dict(where="ONSET, onset_site, чтения R3-R5 при моде", was="место - по одному снимку diag_at_first_collapse; "
             "mode_cells - хоть один ключ в ячейках моды, проверка раньше входа",
             now="место - по трассе: ключ, ушедший первым на итерациях -6...0 (ячейка не из базы -10...-7 или скачок "
                 "значения); ключ на месте в место не идёт; mixed, in_place, early - прежнее чтение",
             why="max(T) горящего факела всегда в паре моды: любой срыв до переноса T назывался «в ячейках моды», и "
                 "смешанный случай (min(p) у входа, max(T) на месте) тоже; один снимок бывает следствием срыва (Q0: "
                 "min(p) z 0,383 - 0,496 - 0,070 на 5133-5135)"),
        dict(where="CONFIG_FATAL, evaluate, summary, mechanism H5/cold/config_fatal",
             was="по журналу фазы; «ошибка словаря, поля или кода кейса», «срыва счёта не было»",
             now="по кейсу (холодный старт - вместе с фазой без химии; там FOAM FATAL IO ERROR журнала с химией - SETUP, "
                 "FOAM FATAL ERROR и printStack - K1); причина по виду: IO ERROR - постановка, FATAL ERROR и printStack - "
                 "постановка или мгновенный срыв, не различено; message - первая строка сообщения",
             why="FATAL решателя химии на первой итерации с химией после законченной фазы без химии (как срыв P1 c5d5) "
                 "назывался ошибкой постановки; причина утверждалась без сообщения"),
        dict(where="pope_verdict при config_fatal, CONFIG_FATAL (R7)", was="FAIL: «A8 и A9 остаются вне волны A»",
             now="FOAM FATAL IO ERROR не о поправке - SETUP_FAIL: постановка R7, A8 и A9 ждут повтора (из волны A не "
                 "выводятся); FATAL о поправке и FOAM FATAL ERROR или printStack - FAIL по правилу Q5, как раньше "
                 "(POPE_SETUP)",
             why="ошибка постановки приписывалась поправке; NOT_RUN и BUILD_FAIL того же рода уже ждут повтора"),
        dict(where="_past_text (PAST_R0): TERMINATED", was="«слабее SURVIVED (до 300 итераций после участка не дошёл)» и "
             "при survive_iters ≥ 300",
             now="TERMINATED с survive_iters ≥ 300 - «насчитал N ≥ 300 итераций без признака срыва, кончился K2 (фаза, "
                 "код)»: по счёту - уровня SURVIVED, правило волны A не применяется (вердикт TERMINATED)",
             why="код 31 (reconstructPar после всего счёта, calib_sandiaD.sh) давал ложное «не дошёл»"),
        dict(where="_past_text (PAST_R0): N < 50", was="«кончился через -36 итераций от точки срыва»",
             now="N < 0 - «кончился за |N| итераций до точки срыва R0», 0 ≤ N < 50 - «через N итераций после»",
             why="отрицательное «через» читалось неверно"),
        dict(where="правило 1, mechanism H1/H2 и cold_flags (ICHECK_PERSIST)",
             was="DOUBT меняла только путь IGNITION_ONLY: R1 SURVIVED с DOUBT - правило 1 с подтверждением на np 12 сразу и "
                 "«шаблон v3 на m3g держится»; cold_flags писал «(ignition_check DOUBT)» и при SHORT",
             now="R1 SURVIVED с DOUBT - правило 1, первым пунктом разбор флагов до подтверждения на np 12 "
                 "(flag_review_first), H1/H2 «под сомнением»; cold_flags называет настоящий вердикт ignition_check",
             why="чтения противоречили друг другу"),
        dict(where="PROBE4_H5_TIGHT, wave_a_rule3.reason и mechanism H5 при R11 COLLAPSE",
             was="«потолок ×2 на колебаниях моды меньше ×2 не срабатывает (dt_growth R11)»",
             now="по оценке потолок ×2 колебаний моды не касается; сработал ли он в ячейках моды - не наблюдаемо "
                 "(dt_growth глобален, DAMP_NOTE)",
             why="DAMP_NOTE: глобальные экстремумы Overall ячеек моды не видят - вывода о них из dt_growth нет"),
        dict(where="правило 6 (пункт H5) и mechanism H5: R11 с неподтверждённым заявленным",
             was="до круга 6 - PROBE4_H5_TIGHT при любом заявленном; в круге 6 (без записи) правило 6 - повтор при "
                 "declared_ok не True, толкование - только при False",
             now="declared_ok не True (False - ключи не те, None - нет _variant.json) - итога нет: повтор R11 "
                 "(PROBE4_H5_REPEAT) и в правиле 6, и в толковании",
             why="срыв R11 с не теми или неизвестными ключами - не срыв при H5, тесное демпфирование по нему не "
                 "обосновано; разные условия давали противоречие при None"),
        dict(where="правило 6 (next_probe): R1 без итога", was="R1 SETUP, NO_HOT, SHORT, TERMINATED - пункта нет",
             now="PROBE4_R1_REPEAT сразу после пункта H5 (там же, где полный холодный старт при DOUBT)",
             why="вопрос холодного старта молча выпадал из пробы 4, а у R11 без итога повтор есть"),
        dict(where="r0_control, mechanism.control", was="R0 с FATAL постановки - «FAIL на None - вне 5136 ± 3»",
             now="«R0 SETUP (FATAL до первой законченной итерации: вид, журнал - причина)»",
             why="контроль без единой итерации назывался числовым FAIL"),
        dict(where="_missing_machines, _ctl, wave_a_rule3, mechanism.partial (PARTIAL)",
             was="частичность - только по кейсам: сводный разбор с потерянной машиной - как разбор одной машины (rule "
                 "None, next_probe None, «итог - сводный разбор»)",
             now="scope - по _part.json в корне каталога разбора; сводный с потерянной машиной - правила по имеющимся "
                 "кейсам предварительно, первым - повтор половины (PROBE4_REPEAT_HALF), «машина X не дала кейсов»",
             why="при потере спота у пробы 3 не было бы ни вердикта, ни плана пробы 4"),
        dict(where="README («Новое в коде», «Ограничения и пробелы»), сообщение коммита круга 6",
             was="«машины зовут разбор с || true - его правка счёт не меняет»",
             now="разбор - зависимость постановки R1 (setup_dependency): до конца пробы 3 импортируется, вывод "
                 "--probe-locations байт в байт как у 5091d5e (тест по sha256)",
             why="calib_sandiaD.sh зовёт --probe-locations при --init cold без || true; повтор спота клонирует вершину "
                 "ветки"),
    ])


# ---------------------------------------------------------------------------------------------------------------- круг 8
# Проверка круга 7 (10.12.2026), записано до прогона пробы 3 - время записи: коммит. Тексты кругов 6-7 выше поправлены на
# месте там, где неверны (CONFIG_FATAL, PAST_R0, POPE_SETUP; пометка «поправка круга 8»); было, стало и почему -
# ROUND8['supersedes']. acceptance() и тексты CASES (копия в jobs_calib_v3_probe3.json) по-прежнему не меняются.
CONFIG_FATAL_R8 = dict(
    text="FATAL журнала с химией без законченной итерации (круг 8; поправка CONFIG_FATAL круга 7): у R1 после законченной "
         "фазы без химии FATAL любого вида (FOAM FATAL IO ERROR, FOAM FATAL ERROR, printStack) в журнале с химией до "
         "первой его законченной итерации - в том числе до первой строки Time - SETUP, как у вариантов горячего старта: "
         "config_fatal (log_phase hot, completed_before_case - законченные итерации фазы без химии), ignition_check "
         "SETUP; чтения «шаблон v3 на m3g неустойчив» нет - «о шаблоне v3 на m3g вывода нет» (FOAM FATAL ERROR на первой "
         "итерации и printStack - «немедленный отказ с химией после N итераций фазы без химии: постановка химии или "
         "мгновенный срыв не различены»); в пробу 4 - повтор R1 (PROBE4_R1_REPEAT) сразу после пункта H5. Почему: фаза "
         "без химии постановку химии (TDAC, ODE, механизм) не проверяет - её итерации не свидетельство, что счёт с химией "
         "шёл. Различать мгновенный срыв химии по тексту сообщения («Integration steps greater than maximum» - срыв, "
         "«cannot find file», «Entry ... not found», «Unknown ...» - постановка) не записано: тот же текст «Integration "
         "steps» у P1 c5d5 - числовой срыв после 136 итераций, а на первой итерации он бывает и от словаря химии или "
         "начальных полей (суждение); сообщение хранится (config_fatal.message) - для разбора человеком. Причина "
         "(cause): FOAM FATAL IO ERROR - постановка (словарь, поле); FOAM FATAL ERROR до первой строки Time - постановка "
         "(setup_pre_time: reactingFoam v2512 до первой строки Time строит поля и модели и считает первый setRDeltaT - "
         "Qdot по прежним скоростям реакций, химия не интегрируется; порядок цикла reactingFoam.C v2512); FOAM FATAL "
         "ERROR на первой итерации и printStack (сигнал, в том числе в первом setRDeltaT на начальных полях) - постановка "
         "или мгновенный срыв, не различено. FATAL после хотя бы одной законченной итерации журнала с химией - K1, "
         "COLLAPSE, «шаблон v3 неустойчив», как раньше; FATAL фазы без химии после её законченных итераций - K1 "
         "(холодный старт сорвался), как раньше. Трасса diag_trace_before_collapse - только при итерации первого "
         "признака (не None): прежде FATAL до первой строки Time давал K1 с итерацией None и TypeError - разбор машины B "
         "и сводный не писали ничего, чтения R5, R8-R10 терялись")
PAST_R0_R8 = dict(
    text="PAST_R0 (круг 8): «пережил точку срыва контроля R0» - только при R0 COLLAPSE (числовой признак срыва, 5136 ± "
         "3). Контроль R0 действителен лишь по строгому признаку (первое строгое нарушение в 5136 ± 3, срыва нет: R0 "
         "SHORT, TERMINATED или SURVIVED) - «контроль R0 не сорвался (строгий признак G... на N) - точки срыва контроля "
         "нет, пережить нечего; о гипотезе вывода нет», past_r0 None, past_r0_kind no_collapse (так бывает: у Q4 пробы 2 "
         "строгий G6 на 5064 без срыва; у R0 маловероятно - Q0 и P1 c5d5 - K3 на 5136). Ветка чтения - по past_r0_kind "
         "(survived_level, past, near, before, no_collapse), а не по началу текста: R11 TERMINATED с N ≥ 50 и ≥ 300 "
         "итераций после участка - «насчитал N ≥ 300 ... уровня SURVIVED в пользу H5 (или повторной химии в шаге)», мода "
         "оси, R11_DOUBLE и повтор R11 (PROBE4_H5_REPEAT), без «о H5 вывода нет». Границы включительно: 300 после участка "
         "- уровня SURVIVED, 299 - слабее SURVIVED; N 50 - пережил, 49 - вывода нет (тесты)")
IGNITION_R8 = dict(
    text="R1 IGNITION_ONLY (круг 8): правило 6 - полный холодный старт (PROBE4_COLD_LONGER) первым только при "
         "ignition_check PASS (так записано в круге 6, код ставил его первым и при SHORT), при DOUBT - сразу после пункта "
         "H5; при SHORT (меньше 600 итераций с химией) или без проверки - проверка воспламенения без итога: повтор R1 "
         "(PROBE4_R1_REPEAT) сразу после пункта H5, полный холодный старт не ставится (продолжение R1 предполагает "
         "PASS; кода продолжения нет - PROBE4_COLD_MISSING). Нет выборки flameProbes - mechanism.cold «нет данных зондов "
         "пламени - установилось ли пламя, не наблюдаемо; вывода нет», а не «пламя не установилось»")
ROUND8 = dict(
    date="10.12.2026", basis="проверка круга 7 пробы 3 (до прогона): два крупных замечания (R1: FATAL журнала с химией без "
                             "законченной итерации) и мелкие",
    preregistration="коммит с этим текстом - время записи чтений круга 8; jobs_calib_v3_probe3.json несёт acceptance "
                    "круга 5, круги 6-8 - в probe3_results.json (round6, round7, round8)",
    config_fatal=CONFIG_FATAL_R8, past_r0=PAST_R0_R8, ignition=IGNITION_R8,
    probe_locations_sha256=ROUND7["probe_locations_sha256"],
    supersedes=[
        dict(where="CONFIG_FATAL, evaluate (R1: журнал с химией после законченной фазы без химии), mechanism.template",
             was="FOAM FATAL ERROR или printStack журнала с химией до первой его законченной итерации - K1, COLLAPSE, "
                 "«шаблон v3 на m3g неустойчив ... немедленный отказ решателя на первой итерации с химией (круг 7)»; "
                 "SETUP - только FOAM FATAL IO ERROR",
             now="FATAL любого вида журнала с химией без законченной итерации - SETUP (completed_before_case - итерации "
                 "фазы без химии), «о шаблоне v3 на m3g вывода нет», PROBE4_R1_REPEAT после пункта H5 - как у вариантов "
                 "горячего старта (CONFIG_FATAL_R8)",
             why="фаза без химии постановку химии (TDAC, ODE, механизм) не проверяет; то же сообщение у R3 - SETUP «не "
                 "различено»; FATAL до первой строки Time давал K1 с итерацией None"),
        dict(where="evaluate: diag_trace_before_collapse", was="трасса при любом первом признаке COLLAPSE",
             now="только при итерации первого признака (не None)",
             why="None - 10: TypeError, разбор машины B и сводный не писали ничего (чтения R5, R8-R10 терялись)"),
        dict(where="CAUSE_TEXT, _cause (config_fatal.cause)",
             was="FOAM FATAL IO ERROR - постановка; FOAM FATAL ERROR и printStack - постановка или мгновенный срыв",
             now="+ setup_pre_time: FOAM FATAL ERROR до первой строки Time - постановка (построение решателя, счёта ещё "
                 "нет); FOAM FATAL ERROR на первой итерации и printStack - не различено, как раньше",
             why="reactingFoam v2512 до первой строки Time строит поля и модели и считает первый setRDeltaT без "
                 "интегрирования химии; «счёта ещё нет» - а текст говорил «мгновенный срыв»"),
        dict(where="pope_verdict, POPE_SETUP (R7)",
             was="SETUP_FAIL - только FOAM FATAL IO ERROR не о поправке; FOAM FATAL ERROR или printStack до первой строки "
                 "Time - FAIL, «A8 и A9 остаются вне волны A»",
             now="любой FATAL или printStack до первой строки Time, не называющий поправку, - SETUP_FAIL (A8 и A9 ждут "
                 "повтора R7); на первой итерации FOAM FATAL ERROR или printStack не о поправке - FAIL по Q5, как раньше",
             why="до первой строки Time поправка Pope не вычисляется; v2512 печатает «cannot find file» как FOAM FATAL "
                 "ERROR (журнал e42c) - ошибка постановки приписывалась бы поправке"),
        dict(where="_past_info, _past_text, past_r0 (PAST_R0): R0 не COLLAPSE",
             was="точка - первое строгое нарушение R0: «пережил точку срыва контроля R0 ... в пользу H...»",
             now="«контроль R0 не сорвался (строгий признак G... на N) - точки срыва нет, пережить нечего; о H... вывода "
                 "нет»; past_r0 None, past_r0_kind no_collapse (PAST_R0_R8)",
             why="контроль действителен и без срыва (строгий G6 на 5136 без K-признака) - «точка срыва» была бы "
                 "неправдой"),
        dict(where="mechanism H5 при R11 SHORT/TERMINATED",
             was="ветка по началу текста «R11 ...: пережил»: TERMINATED уровня SURVIVED читался «о H5 вывода нет; ... "
                 "уровня SURVIVED в пользу H5» и без R11_DOUBLE",
             now="ветка по past_r0_kind (past, survived_level): чтение, мода оси, R11_DOUBLE, повтор R11",
             why="текст уровня SURVIVED начинается с «насчитал» - чтение противоречило само себе"),
        dict(where="правило 6 (next_probe), R1 IGNITION_ONLY",
             was="полный холодный старт первым при любом ignition_check, кроме DOUBT (и при SHORT); повтора R1 нет",
             now="первым - только при PASS; DOUBT - после пункта H5; SHORT или нет проверки - PROBE4_R1_REPEAT после "
                 "пункта H5, полный холодный старт не ставится (IGNITION_R8)",
             why="код расходился с записью круга 6 («первым - только при ignition_check PASS»); SHORT - проверка без "
                 "итога, как R1 SHORT"),
        dict(where="mechanism cold (R1 IGNITION_ONLY)",
             was="«пламя холодного старта не установилось» и без выборки flameProbes; при SHORT - ни слова о проверке",
             now="нет выборки - «нет данных зондов пламени - вывода нет»; SHORT - «проверка воспламенения без итога - "
                 "повтор R1»",
             why="отсутствие данных читалось как наблюдение «не установилось»"),
    ])

def _am(res: dict, vid: str):
    """флаг моды оси варианта: True | False | None (нет варианта или строк fieldMinMax)"""
    return ((res.get(vid) or {}).get("axis_mode") or {}).get("flag")


MACHINES = ("A", "B")


def _missing_machines(res: dict) -> list[str]:
    """машины пробы, кейсов которых в разборе нет (круг 6, PARTIAL): разбор одной машины - частичный ([] - обе есть или
    разбирать нечего)"""
    if not res:
        return []
    have = {CASE[k]["machine"] for k in res if k in CASE}
    return [m for m in MACHINES if m not in have]


class Results(dict):
    """итоги вариантов {id: разбор} и meta разбора (круг 7): scope - machine (в корне каталога разбора _part.json -
    разбор одной машины) или combined (сводный); part - _part.json машин {машина: ids, codes, setup_code}. Обычный dict
    (тесты, прямые вызовы) - scope combined"""
    meta: dict = {}


def _meta(res: dict) -> dict:
    return getattr(res, "meta", None) or {}


def _scope(res: dict) -> str:
    return _meta(res).get("scope") or "combined"


def _lost(res: dict) -> list[str]:
    """машины без кейсов в сводном разборе (круг 7, PARTIAL lost): спот потерян, квота, сбой задания"""
    return _missing_machines(res) if _scope(res) == "combined" else []


def _part_text(res: dict, m: str) -> str:
    pj = (_meta(res).get("part") or {}).get(m)
    if not pj:
        return f"_part.json машины {m} нет"
    return f"_part.json машины {m}: ids {pj.get('ids')}, коды {pj.get('codes')}, setup_code {pj.get('setup_code')}"


def _ctl(res: dict) -> dict:
    """контроль R0 разбора: r0_control; R0 нет, потому что нет кейсов машины A в разборе машины B (scope machine) -
    other_machine: не «недействителен», а «на другой машине - сводный разбор по обеим» (круг 6); в сводном разборе
    машина A потеряна - «нет R0: машина A не дала кейсов», контроль недействителен (круг 7)"""
    a_gone = res.get("R0") is None and CASE["R0"]["machine"] in _missing_machines(res)
    if a_gone and _scope(res) == "machine":
        return dict(valid=False, reproduces=False, failure=PARTIAL["r0"], first_violation_iter=None, other_machine=True)
    c = r0_control(res.get("R0"))
    if a_gone:
        c = dict(c, failure="нет R0: " + PARTIAL["lost"].format(m=CASE["R0"]["machine"]) + " (сводный разбор)")
    return dict(c, other_machine=False)


def _r0_axis(res: dict, key: str | None = None) -> dict:
    """контроль R0 для чтений по моде (круг 5): valid - r0_control; axis - у R0 мода в осевом ряду (по ключу key или
    любому); from - первая итерация её серии (axis_from); collapse - первый признак срыва R0; other_machine - R0 на
    другой машине (круг 6)"""
    r0 = res.get("R0") or {}
    am = r0.get("axis_mode") or {}
    if key is None:
        axis, frm = bool(am.get("axis_row")), am.get("axis_from")
    else:
        h = (am.get("hot") or {}).get(key) or {}
        axis, frm = bool(h.get("axis_present")), h.get("axis_from")
    ctl = _ctl(res)
    return dict(valid=ctl["valid"], other_machine=ctl["other_machine"], axis=axis and frm is not None, **{"from": frm},
                collapse=(r0.get("first_collapse") or {}).get("iter") if r0.get("verdict") == "COLLAPSE" else None)


def _mode_state(res: dict, vid: str, key: str | None = None) -> tuple[str, str]:
    """мода оси варианта для чтений (круг 5) -> (состояние, пояснение): invalid - контроль R0 недействителен (не
    ранжируется); other_machine - R0 на другой машине (круг 6: разбор одной машины - сводный разбор по обеим); present -
    мода в осевом ряду (axis_row; чередование вне оси - off_axis, не мода оси); nodiag - нет строк fieldMinMax; no_control
    - у R0 моды оси нет (детектор на контроле не сработал); short - вариант кончился раньше, чем серия R0 +
    AXIS_MODE['min_iters'] (мода могла не успеть); absent - моды оси нет при сработавшем контроле и достаточной длине.
    key - один ключ (min(p) - R3_outlet), иначе любой"""
    c = _r0_axis(res, key)
    if c["other_machine"]:
        return "other_machine", PARTIAL["r0"]
    if not c["valid"]:
        return "invalid", "контроль R0 недействителен - не ранжируется"
    r = res.get(vid) or {}
    am = r.get("axis_mode") or {}
    if key is None:
        flag, axis = am.get("flag"), am.get("axis_row")
    else:
        h = (am.get("hot") or {}).get(key) or {}
        flag, axis = h.get("present"), h.get("axis_present")
    if flag is None:
        return "nodiag", "нет строк fieldMinMax - мода оси не определена"
    if axis:
        return "present", "мода оси (axis_mode)"
    if not c["axis"]:
        return "no_control", "мода в контроле R0 не зафиксирована - не определено"
    need = c["from"] + AXIS_MODE["min_iters"]
    last = r.get("last_iter") or 0
    if last < need:
        return "short", (f"{vid} кончился на {last}, раньше {need} (серия моды R0 с {c['from']} + "
                         f"{AXIS_MODE['min_iters']}) - мода не определена")
    return "absent", (f"у R0 мода оси с {c['from']}" + ("; чередование вне оси - off_axis, не мода оси" if flag else ""))


def _delay(res: dict, vid: str) -> int | None:
    """сдвиг срыва против R0 (DELAY): первый признак срыва варианта - первый признак срыва R0 (оба COLLAPSE)"""
    r, b = res.get(vid) or {}, res.get("R0") or {}
    if r.get("verdict") != "COLLAPSE" or b.get("verdict") != "COLLAPSE":
        return None
    a, a0 = (r.get("first_collapse") or {}).get("iter"), (b.get("first_collapse") or {}).get("iter")
    return None if a is None or a0 is None else a - a0


def _late(res: dict, vid: str) -> bool:
    d = _delay(res, vid)
    return d is not None and d > DELAY["iters"]


def _delay_text(res: dict, vid: str) -> str:
    d = _delay(res, vid)
    if d is None:
        return ""
    if d > DELAY["iters"]:
        return (f"; срыв отложен на {d} итераций против R0 (> +{DELAY['iters']}) - частичный эффект, не опровержение")
    return f"; срыв на месте (Δ {d:+d} против R0)"


def _past_info(res: dict, vid: str) -> dict | None:
    """SHORT/TERMINATED вариант против точки срыва контроля (круг 6, PAST_R0; поправка круга 8 - PAST_R0_R8) -> dict(kind,
    n, a0, si, strict_iter, strict_gate) или None (не SHORT/TERMINATED, контроль R0 недействителен или на другой машине, нет
    итераций). kind (структурно, а не по тексту): survived_level - TERMINATED, N ≥ 50 и ≥ 300 итераций после участка; past
    - N ≥ 50; near - 0 ≤ N < 50; before - N < 0; no_collapse - контроль R0 действителен лишь по строгому признаку (5136 ±
    3), но не сорвался (не COLLAPSE): точки срыва нет - пережить нечего (n None)"""
    r = res.get(vid) or {}
    if r.get("verdict") not in ("SHORT", "TERMINATED"):
        return None
    ctl = _ctl(res)
    if not ctl["valid"]:
        return None
    b = res.get("R0") or {}
    if b.get("verdict") != "COLLAPSE":
        fv = (b.get("strict") or {}).get("first_violation") or {}
        return dict(kind="no_collapse", n=None, a0=None, si=r.get("survive_iters"),
                    strict_iter=ctl.get("first_violation_iter") or fv.get("iter"), strict_gate=fv.get("gate"),
                    r0_verdict=b.get("verdict"))
    a0 = (b.get("first_collapse") or {}).get("iter")
    last = r.get("last_done_iter") if r.get("last_done_iter") is not None else r.get("last_iter")
    if a0 is None or last is None:
        return None
    n, si = last - a0, r.get("survive_iters")
    if n >= PAST_R0["iters"] and r["verdict"] == "TERMINATED" and si is not None and si >= SURVIVE_MIN:
        kind = "survived_level"
    elif n >= PAST_R0["iters"]:
        kind = "past"
    elif n < 0:
        kind = "before"
    else:
        kind = "near"
    return dict(kind=kind, n=n, a0=a0, si=si)


def _past_r0(res: dict, vid: str) -> tuple[int, int] | None:
    """пережил ли SHORT/TERMINATED вариант точку срыва контроля (круг 6, PAST_R0) -> (N, итерация срыва R0) или None (не
    SHORT/TERMINATED, контроль R0 недействителен или на другой машине, нет итераций; круг 8 - R0 не COLLAPSE: точки срыва
    нет)"""
    p = _past_info(res, vid)
    return None if p is None or p["n"] is None else (p["n"], p["a0"])


def _past_kind(res: dict, vid: str) -> str | None:
    return (_past_info(res, vid) or {}).get("kind")


def _past_text(res: dict, vid: str, hyp: str) -> str | None:
    """чтение SHORT/TERMINATED против точки срыва R0 (круг 6, PAST_R0; круг 8 - по kind из _past_info): N ≥ 50 - пережил
    точку срыва контроля, TERMINATED с ≥ 300 после участка - уровня SURVIVED, иначе вывода нет; R0 не сорвался - пережить
    нечего; None - не читается (не SHORT/TERMINATED или контроль не действителен)"""
    p = _past_info(res, vid)
    if p is None:
        return None
    r = res[vid]
    v = r["verdict"]
    k, n, a0, si = p["kind"], p["n"], p["a0"], p["si"]
    if k == "no_collapse":
        # круг 8 (PAST_R0_R8): контроль действителен лишь по строгому признаку - точки срыва нет, «пережил» неверно
        return (f"{vid} {v}: контроль R0 не сорвался (R0 {p.get('r0_verdict')}; строгий признак "
                f"{p.get('strict_gate')} на {p.get('strict_iter')}, числового признака срыва нет) - точки срыва контроля "
                f"нет, пережить нечего; о {hyp} вывода нет")
    if k == "survived_level":
        # круг 7: счёт пройден (≥ 300 после участка), окончание K2 - например код 31 reconstructPar после счёта
        t = r.get("termination") or {}
        return (f"{vid} TERMINATED: насчитал {si} ≥ {SURVIVE_MIN} итераций после переходного участка без признака срыва "
                f"и пережил точку срыва контроля R0 ({a0}) на {n} итераций; кончился K2 (фаза {t.get('phase')}, код "
                f"{r.get('exit_code')}, {t.get('kind')}) - по счёту свидетельство уровня SURVIVED в пользу {hyp}, но "
                "правило волны A к нему не применяется (вердикт TERMINATED, не SURVIVED) - подтверждение повтором")
    if k == "past":
        sv = (f"после участка {si} < {SURVIVE_MIN} итераций" if si is not None
              else f"{SURVIVE_MIN} итераций после участка не набрано")
        return (f"{vid} {v}: пережил точку срыва контроля R0 ({a0}) на {n} итераций без признака срыва - свидетельство в "
                f"пользу {hyp}, слабее SURVIVED ({sv}): срыв снят или отложен не меньше чем на {n} итераций (нижняя "
                f"граница сдвига), не слабее частичного эффекта (срыв на следующей итерации - Δ {n + 1:+d} > "
                f"+{DELAY['iters']})")
    if k == "before":
        return (f"{vid} {v}: кончился за {-n} итераций до точки срыва контроля R0 ({a0}) - о {hyp} вывода нет")
    return (f"{vid} {v}: кончился через {n} итераций после точки срыва контроля R0 ({a0}) - меньше {PAST_R0['iters']}: о "
            f"{hyp} вывода нет")


def _pair_ref(res: dict, vid: str, k: str, ctl: str = "R0") -> tuple[float, str]:
    """середина пары моды для ключа k: своя серия оси варианта, иначе контроля ctl (R0), иначе Q0 пробы 2 (ONSET)"""
    own = ((res.get(vid) or {}).get("axis_mode") or {}).get("hot") or {}
    r0h = (((res.get(ctl) or {}).get("axis_mode") or {}).get("hot") or {})
    for h, s in ((own.get(k) or {}, vid), (r0h.get(k) or {}, ctl)):
        if h.get("axis_present") and h.get("axis_z_mean") is not None:
            return h["axis_z_mean"], s
    p2 = AXIS_MODE["p2_ref"]
    return sum(p2["max_T_z" if k == "max(T)" else "min_p_z"]) / 2, "Q0 пробы 2"


def _xz(d: dict | None) -> tuple | None:
    loc = (d or {}).get("location")
    return (abs(float(loc[0])), float(loc[2])) if loc and len(loc) >= 3 else None


def onset_site(res: dict, vid: str, *, ctl: str = "R0", dz_tol: float = 0.0) -> dict | None:
    """место начала срыва COLLAPSE варианта (круг 6, поправка круга 7 - ONSET): по трассе diag_trace_before_collapse -
    база (итерации -10...-7 от первого признака) и окно (-6...0); ключ ушёл - ячейка не из ячеек базы или скачок значения
    за итерацию (> jump_factor наибольших |Δ| базы и ≥ jump_floor); начало - первая итерация окна, где ушёл хоть один
    ключ; site по ушедшим ключам: mode_cells | inlet | mixed | other | in_place | early | unknown; None - не COLLAPSE.
    ctl - контроль для середины пары (проба 4 - U0); dz_tol - допуск сравнения |dz| ≤ 10 мм (замечание (c) круга 8:
    0,26 - 0,25 в двоичной записи - 0,010000000000000009; проба 3 - 0, проба 4 - AXIS_MODE['round_m'])"""
    r = res.get(vid) or {}
    if r.get("verdict") != "COLLAPSE":
        return None
    fc = (r.get("first_collapse") or {}).get("iter")
    tr = sorted((e for e in (r.get("diag_trace_before_collapse") or []) if e.get("iter") is not None),
                key=lambda e: e["iter"])
    d = r.get("diag_at_first_collapse") or {}
    u = d.get("max(mag(U))") or {}
    out = dict(site="unknown", iter=None, first_collapse_iter=fc, departed={}, umax=u.get("value"),
               umax_location=u.get("location"))
    if fc is None or not tr:
        return dict(out, text="нет трассы fieldMinMax до первого признака срыва")
    b_hi, b_lo = ONSET["base"]
    s_hi, s_lo = ONSET["scan"]
    base = [e for e in tr if fc - b_hi <= e["iter"] <= fc - b_lo]
    scan = [e for e in tr if fc - s_hi <= e["iter"] <= fc - s_lo]
    if len(base) < 2 or not scan:
        return dict(out, text=f"нет базы трассы (итераций fieldMinMax {fc - b_hi}...{fc - b_lo}: {len(base)} < 2) или окна")
    cells, jmax = {}, {}
    for k in ONSET["keys"]:
        cells[k] = {_loc(e.get(k)) for e in base if _loc(e.get(k)) is not None}
        dv = [abs(vb - va) for a, b in zip(base, base[1:]) if b["iter"] == a["iter"] + 1
              for va, vb in [((a.get(k) or {}).get("value"), (b.get(k) or {}).get("value"))]
              if va is not None and vb is not None and abs(vb - va) < float("inf")]
        jmax[k] = max(ONSET["jump_floor"][k], ONSET["jump_factor"] * max(dv, default=0.0))
    prev = base[-1]
    for e in scan:
        dep = {}
        for k in ONSET["keys"]:
            x = e.get(k) or {}
            c, xz = _loc(x), _xz(x)
            if c is None or xz is None:
                continue
            v, pv = x.get("value"), (prev.get(k) or {}).get("value")
            dvk = (v - pv) if (e["iter"] == prev["iter"] + 1 and v is not None and pv is not None) else None
            moved, jump = bool(cells[k]) and c not in cells[k], dvk is not None and (dvk != dvk or abs(dvk) > jmax[k])
            if not (moved or jump):
                continue
            ref, src = _pair_ref(res, vid, k, ctl)
            dz = xz[1] - ref
            where = ("mode" if xz[0] < ONSET["axis_r_max_m"] and abs(dz) <= ONSET["mode_dz_m"] + dz_tol else
                     "inlet" if xz[1] < ONSET["inlet_z_max_m"] else "other")
            dep[k] = dict(x=xz[0], z=xz[1], moved=moved, jump=jump, dv=None if dvk is None else float(f"{dvk:.6g}"),
                          jump_thr=float(f"{jmax[k]:.6g}"), pair_z=round(ref, 9), pair_src=src,
                          dz_mm=round(dz * 1000, 1), where=where)
        if dep:
            ws = {x["where"] for x in dep.values()}
            site = ("mixed" if {"mode", "inlet"} <= ws else "mode_cells" if "mode" in ws else "inlet" if "inlet" in ws
                    else "other")
            early = e is scan[0]          # ушёл уже на первой итерации окна - начало, может быть, раньше
            txt = f"итерация {e['iter']} ({e['iter'] - fc:+d} от первого признака {fc}): " + ", ".join(
                f"{k} r {x['x'] * 1000:.2f} мм, z {x['z']:.4f} м ({'ячейка сменилась' if x['moved'] else 'на месте'}"
                f"{'' if x['dv'] is None else ', Δ %+.4g' % x['dv']}{', скачок' if x['jump'] else ''}; от пары "
                f"{x['dz_mm']:+.1f} мм)" for k, x in dep.items())
            return dict(out, site="early" if early else site, site_departed=site, iter=e["iter"], departed=dep, text=txt)
        prev = e
    return dict(out, site="in_place", text=f"ключи на местах базы и без скачка до первого признака {fc} включительно")


SITE_TEXT = dict(mode_cells="в ячейках моды (первым ушёл ключ у пары моды)",
                 inlet="в ближнем поле входа (z < 0,1 м), вдали от ячеек моды",
                 mixed="на одной итерации ушли ключ у входа и ключ у пары моды - место не различено",
                 other="вне ячеек моды и вне ближнего поля входа",
                 in_place="по fieldMinMax не видно (места max(T) и min(p) не сдвинулись, скачка нет)",
                 early="раньше окна трассы (ключ ушёл уже на его первой итерации) - не определено",
                 unknown="не определено (нет трассы fieldMinMax)")


def _onset_note(res: dict, vid: str) -> str:
    o = onset_site(res, vid)
    if not o or o["site"] == "unknown":
        return ""
    return f"; начало срыва - {SITE_TEXT[o['site']]} ({o['text']}; ONSET)"


def mode_amplitude(res: dict, vid: str, ref: str = "R0") -> dict:
    """размах моды по значениям варианта против R0 на общих итерациях amp_span (круг 5): по ключу - amp варианта и R0
    (половина размаха периода 2), отношение, число и границы общих итераций; None - общих итераций нет"""
    a = ((res.get(vid) or {}).get("axis_mode") or {}).get("value") or {}
    b = ((res.get(ref) or {}).get("axis_mode") or {}).get("value") or {}
    out = {}
    for k in AXIS_MODE["keys"]:
        sa = {n: x for n, x in ((a.get(k) or {}).get("amp_series") or [])}
        sb = {n: x for n, x in ((b.get(k) or {}).get("amp_series") or [])}
        com = sorted(set(sa) & set(sb))
        if not com:
            out[k] = None
            continue
        ma, mb = sum(sa[n] for n in com) / len(com), sum(sb[n] for n in com) / len(com)
        out[k] = dict(common_iters=len(com), **{"from": com[0], "to": com[-1]}, amp=float(f"{ma:.6g}"),
                      amp_ref=float(f"{mb:.6g}"), ratio=float(f"{ma / mb:.4g}") if mb > 0 else None, ref=ref)
    return out


def _amp_text(res: dict, vid: str) -> str:
    x = mode_amplitude(res, vid).get("min(p)")
    if not x or x["ratio"] is None:
        return ""
    return (f"; размах моды min(p) против R0 на {x['common_iters']} общих итерациях {x['from']}-{x['to']}: "
            f"×{x['ratio']:.2f} ({x['amp']:.3g} против {x['amp_ref']:.3g} Па)")


def _damp_text(res: dict) -> str:
    g = (res.get("R11") or {}).get("dt_growth") or {}
    e = g.get("damping_engaged")
    # круг 6 (DAMP_NOTE): глобальные экстремумы ячеек моды не видят - вывода о ключах из damping_engaged нет
    if e == "possible":
        return (f"потолок ×2 на глобальных экстремумах шага достигался ({g.get('overall_near_cap')} итераций, первая "
                f"{g.get('overall_near_cap_first')}; damping_engaged possible) - о ячейках моды это не говорит: "
                + DAMP_NOTE["short"])
    if e == "unlikely":
        return ("потолок ×2 на глобальных экстремумах шага не достигался ни разу (наибольшее отношение Overall "
                f"{g.get('overall_min_ratio_max')} min, {g.get('overall_max_ratio_max')} max; damping_engaged unlikely) - "
                "ожидаемо по построению, о демпфировании в ячейках моды не говорит (" + DAMP_NOTE["short"]
                + "); сработало ли оно там - не наблюдаемо")
    return "сработало ли демпфирование - не наблюдаемо (строк Overall нет)"


def wave_a_rule3(res: dict) -> dict:
    """правило волны A пробы 3 (первое совпадение; README, «Проба 3»). Волна A строится, только если вариант дожил
    (SURVIVED) при подтверждённом заявленном:
    1 - R1 (холодный старт, пламя установилось - наблюдаемо, flameProbes) - волна A не сразу: сначала повтор последней
        записи R1 на np 12 (≥ 300 итераций; np 44 меняет таблицы ISAT по рангам), дожил - волна A с холодного старта;
    2 - R4 (--pilot bulk) - np 12, как P1: волна A + --pilot bulk (вопрос владельцу 5); дожил на другом np (переназначение
        ядер) - сначала повтор на np 12;
    3 - R5 (--coflow v2) - так же;
    4 - R3 (m3t) - шов или положение выхода (не разделены): волна A не строится, проба 4 делит их (PROBE4_SEAM_OUTLET);
    5 - R11 (H5: --rdt-damping 0.5 --n-outer 2, np 12) - по карману по замеру R11 (с/итерацию × np/12 ≤ 20): волна A +
        эти ключи; не по карману (по оценке ×2 - не по карману) - волна A не строится, проба 4 делит демпфирование и
        второй корректор (PROBE4_H5_SPLIT);
    6 - ничего: проба 4 (PROBE4: H4 - грань и объём, H6, T1; после пары H4 - повтор R11, если у R11 итога нет или
        контроль R0 недействителен, или тесное демпфирование (PROBE4_H5_TIGHT), если R11 сорвался; R1 IGNITION_ONLY -
        первым продолжение R1).
    R2 (Q1 + Q2 + Q3) снят в круге 4 (правило 4 пробы 2 заменено диагнозом моды оси; в окно не помещается).
    Контроль R0 недействителен - правила 2-5 (горячий старт) не применяются; правила 1 и 6 - да.
    Круг 6: разбор одной машины (нет кейсов A или B) - правило не применяется (rule None, partial; PARTIAL); в правиле 6
    первым пунктом горячего старта - одно демпфирование (PROBE4_H5_DAMP_ONLY); полный холодный старт R1 первым - только
    при ignition_check PASS, при DOUBT (устойчивые флаги K3/K4) - после пункта H5; R11 SURVIVED без подтверждённого
    заявленного - итога нет (повтор R11).
    Круг 7: rule None - только в разборе одной машины (scope machine, _part.json в корне); в сводном разборе машина без
    кейсов - правила по имеющимся кейсам предварительно (provisional), первым пунктом - повтор половины
    (PROBE4_REPEAT_HALF); R1 SURVIVED при ignition_check DOUBT - правило 1, первым - разбор флагов (PROBE4_R1_FLAGS); R1
    без итога (SETUP, NO_HOT, SHORT, TERMINATED, нет кейса при машине B) - PROBE4_R1_REPEAT после пункта H5.
    Круг 8 (IGNITION_R8): R1 IGNITION_ONLY - полный холодный старт первым только при ignition_check PASS, DOUBT - после
    пункта H5, SHORT или нет проверки - PROBE4_R1_REPEAT после пункта H5."""
    ctl = _ctl(res)
    r1 = res.get("R1") or {}
    base = dict(r0_control_valid=ctl["valid"], r0_control_failure=ctl["failure"],
                r0_first_violation_iter=ctl["first_violation_iter"],
                survived=sorted(k for k in res if _surv(res, k)),
                r1_verdict=r1.get("verdict"), r1_flame_established=(r1.get("flame") or {}).get("established"),
                r1_ignition_check=(r1.get("ignition_check") or {}).get("verdict"),
                r11_verdict=(res.get("R11") or {}).get("verdict"), r11_axis_mode=_am(res, "R11"),
                r11_mode_state=_mode_state(res, "R11")[0] if res.get("R11") else None,
                r11_damping_engaged=((res.get("R11") or {}).get("dt_growth") or {}).get("damping_engaged"),
                past_r0={k: (_past_r0(res, k) or (None,))[0] for k in PAST_R0["ids"] if k in res},
                past_r0_kind={k: _past_kind(res, k) for k in PAST_R0["ids"] if k in res},
                axis_mode_flagged=sorted((k for k in res if _am(res, k)), key=lambda k: int(k[1:])),
                axis_mode_axis_row=sorted((k for k in res if ((res[k] or {}).get("axis_mode") or {}).get("axis_row")),
                                          key=lambda k: int(k[1:])),
                pope=(res.get("R7") or {}).get("pope", {}).get("wave_a"))
    miss = _missing_machines(res)
    if miss and _scope(res) == "machine":
        ids = ", ".join(c["id"] for c in CASES if c["machine"] in miss)
        return dict(base, rule=None, partial=miss, build_wave_a=False, fix_args=None, next_probe=None,
                    reason=f"частичный разбор: нет кейсов машины {', '.join(miss)} ({ids}) - правило волны A только по "
                           f"сводному разбору обеих машин: {PARTIAL['command']}")
    out = _wave_a_rules(res, ctl, r1, base)
    lost = _lost(res)
    if not lost:
        return out
    # круг 7 (PARTIAL lost): сводный разбор, машина без кейсов - правила по имеющимся кейсам предварительно; правило 1
    # (R1) при машине B - окончательно (у него первый приоритет); первым пунктом - повтор потерянной половины
    rep = [PROBE4_REPEAT_HALF.format(m=x, ml=x.lower(), ids=", ".join(c["id"] for c in CASES if c["machine"] == x),
                                     part=_part_text(res, x)) for x in lost]
    final = out.get("rule") == 1 and CASE["R1"]["machine"] not in lost
    nxt = list(out.get("next_probe") or [])
    nxt = nxt + rep if final else rep + nxt
    return dict(out, partial=lost, lost=lost, provisional=not final,
                build_wave_a=bool(out.get("build_wave_a")) and final, next_probe=nxt,
                reason=("; ".join(PARTIAL["lost"].format(m=x) for x in lost) + " (сводный разбор) - "
                        + ("правило 1 окончательно (первый приоритет), повтор половины - после подтверждения R1"
                           if final else "правило по половине пробы предварительно, волна A не строится до повтора "
                                         "половины (PROBE4_REPEAT_HALF)") + "; " + out.get("reason", "")))


def _wave_a_rules(res: dict, ctl: dict, r1: dict, base: dict) -> dict:
    """правила 1-6 волны A пробы 3 по имеющимся кейсам (wave_a_rule3)"""
    if _surv(res, "R1"):
        c = CASE["R1"]
        est = (r1.get("flame") or {}).get("established_iter")
        doubt = (r1.get("ignition_check") or {}).get("verdict") == "DOUBT"      # круг 7: устойчивые флаги K3/K4
        return dict(base, rule=1, build_wave_a=False, variant="R1", fix_args=f"--init cold --cold {c['cold']}",
                    confirm=dict(variant="R1", np=CONFIRM_NP, args=f"--init case:<кейс R1> --hot {SURVIVE_MIN}",
                                 how="последняя запись R1 (пламя установилось) на np 12, ≥ 300 итераций без признаков "
                                     "срыва"),
                    flag_review_first=doubt,
                    next_probe=([PROBE4_R1_FLAGS] if doubt else [])
                    + [f"R1 на np {CONFIRM_NP}: последняя запись R1 (--init case:), ≥ {SURVIVE_MIN} итераций - "
                       f"np {(r1.get('np') or c['np'])} меняет таблицы ISAT по рангам; дожил - волна A с "
                       "холодного старта"],
                    reason=f"R1 (холодный старт, m3g) дожил с наблюдаемо установившимся пламенем (flameProbes: {est}): "
                           "волна A - с холодного старта, без отображения fdab, после подтверждения на np 12; цена кейса - "
                           "с/итерацию фаз без химии и с химией R1 (rate_profile) и итерации до установления пламени R1"
                           + ("; флаги K3/K4 устойчивые (ignition_check DOUBT; ICHECK_PERSIST) - до подтверждения на "
                              "np 12 разбор флагов: числовой отказ шаблона v3 не исключён" if doubt else ""),
                    readme_deviation="волна A - --init cold вместо --init fdab",
                    next_step="длина без химии 1500 (бывший R6) - по желанию до волны A: дешевле кейс")
    if ctl["valid"]:
        for rule, vid, args, dev in ((2, "R4", "--pilot bulk", "A11: пилот однородный 11,4 м/с вместо профиля TUD"),
                                     (3, "R5", "--coflow v2", "T2: спутный поток как v2 (I 4,71 %, L 19,7 мм)")):
            if _surv(res, vid):
                np_ = (res[vid].get("np") or CASE[vid]["np"])
                conf = np_ != CONFIRM_NP
                return dict(base, rule=rule, build_wave_a=not conf, variant=vid, fix_args=args, readme_deviation=dev,
                            confirm=dict(variant=vid, np=CONFIRM_NP, args=args) if conf else None,
                            next_probe=[f"{vid} на np {CONFIRM_NP} ({args}): подтверждение - np {np_} меняет таблицы ISAT "
                                        f"по рангам; дожил - волна A + {args}"] if conf else None,
                            reason=f"{vid} дожил на m3g с горячего старта fdab на np {np_}: волна A + {args}"
                                   + (f" после подтверждения на np {CONFIRM_NP}" if conf else ""))
        if _surv(res, "R3"):
            return dict(base, rule=4, build_wave_a=False, variant="R3", fix_args=None,
                        reason="R3 (m3t) дожил: причинен шов дальнего поля или положение выхода (не разделены: m3t "
                               "убирает ряды со значениями 0.orig и переносит выход inletOutlet ближе к колебанию min(p) "
                               "оси); m3t теряет станции z/D 75 - волна A не строится",
                        next_probe=[PROBE4_SEAM_OUTLET])
        if _surv(res, "R11"):
            r = res["R11"]
            aff = r.get("affordable")
            args = CASE["R11"]["args"]
            if aff is True:
                return dict(base, rule=5, build_wave_a=True, variant="R11", fix_args=args, confirm=None,
                            readme_deviation="PIMPLE: rDeltaTDampingCoeff 0,5 и nOuterCorrectors 2 (H5) вместо 1 и 1 "
                                             "учебника",
                            reason=f"R11 (H5) дожил на np 12 и по замеру по карману ({r.get('s_per_iter_np12_equiv')} "
                                   f"с/итерацию на np 12): волна A + {args}")
            return dict(base, rule=5, build_wave_a=False, variant="R11", fix_args=None, affordable=aff,
                        next_probe=list(PROBE4_H5_SPLIT),
                        reason="R11 (H5) дожил, но по замеру не по карману или ставки нет "
                               f"({r.get('s_per_iter_np12_equiv')} с/итерацию на np 12 против "
                               f"{D.AFFORD['max_s_per_iter_np12']:g}): волна A не строится, проба 4 делит демпфирование "
                               "и второй корректор")
    nxt = list(PROBE4)
    v11 = (res.get("R11") or {}).get("verdict")
    # круг 5: пункты H5 - после пары H4 (грань, объём); R11 без итога или контроль недействителен - повтор R11; R11
    # сорвался - тесное демпфирование (потолок ×2 на колебаниях моды меньше ×2, вероятно, не срабатывал)
    # круг 6: R11 с неподтверждённым заявленным (ключи H5 не те) - итога нет, как у SHORT/TERMINATED/SETUP
    r11_ok = (res.get("R11") or {}).get("declared_ok") is True
    h5 = None
    if v11 not in ("SURVIVED", "COLLAPSE") or not ctl["valid"] or not r11_ok:
        h5 = PROBE4_H5_REPEAT
    elif v11 == "COLLAPSE":
        h5 = PROBE4_H5_TIGHT
    if h5:
        nxt.insert(PROBE4_H4_N, h5)
    # круг 6: первым пунктом горячего старта - одно демпфирование (R11 не делит демпфирование и второй корректор с
    # повторной химией в шаге, R11_DOUBLE)
    nxt.insert(0, PROBE4_H5_DAMP_ONLY)
    ic = (r1.get("ignition_check") or {}).get("verdict")
    after_h5 = nxt.index(h5) + 1 if h5 else 1 + PROBE4_H4_N
    r1_none = r1.get("verdict") in ("SETUP", "NO_HOT", "SHORT", "TERMINATED") or (
        not r1 and CASE["R1"]["machine"] not in _missing_machines(res))
    ign_open = r1.get("verdict") == "IGNITION_ONLY" and ic not in ("PASS", "DOUBT")
    if r1.get("verdict") == "IGNITION_ONLY":
        if ic == "PASS":       # круг 8 (IGNITION_R8): первым - только при PASS, как записано в круге 6
            nxt.insert(0, PROBE4_COLD_LONGER)
        elif ic == "DOUBT":    # круг 6 (ICHECK_PERSIST): устойчивые флаги K3/K4 - не первым, после пункта H5
            nxt.insert(after_h5, PROBE4_COLD_LONGER)
        else:                  # круг 8: SHORT (или нет проверки) - проверка воспламенения без итога: повтор R1 после H5
            nxt.insert(after_h5, PROBE4_R1_REPEAT)
    elif r1_none:          # круг 7: R1 без итога (или кейса нет при машине B) - повтор проверки воспламенения
        nxt.insert(after_h5, PROBE4_R1_REPEAT)
    return dict(base, rule=6, build_wave_a=False, fix_args=None, next_probe=nxt,
                reason="ни один вариант не дожил" + ("" if ctl["valid"] else
                                                     " (контроль R0 недействителен - горячий старт не ранжируется)")
                + (" (R1 - IGNITION_ONLY: холодный старт не дошёл до зоны срывов, вывода о нём нет"
                   + ("; флаги K3/K4 устойчивые (ignition_check DOUBT) - полный холодный старт не первым, после "
                      "разбора флагов" if ic == "DOUBT" else "")
                   + (f"; проверка воспламенения без итога (ignition_check {ic}) - повтор R1 (PROBE4_R1_REPEAT) после "
                      "пункта H5, полный холодный старт не первым" if ign_open else "") + ")"
                   if r1.get("verdict") == "IGNITION_ONLY" else "")
                + (" (R11 сорвался: nOuterCorrectors 2 при потолке роста шага ×2 срыв не сняли; потолок ×2 колебаний "
                   "моды, по оценке, не касается, а сработал ли он в ячейках моды - не наблюдаемо (DAMP_NOTE): "
                   "демпфирование, касающееся колебаний меньше ×2, не проверено - в пробе 4 после H4 (грань, объём))"
                   if v11 == "COLLAPSE" and ctl["valid"] and r11_ok else "")
                + (f" (R1 {r1.get('verdict') or 'нет кейса'}: проверка воспламенения без итога - повтор, PROBE4_R1_REPEAT)"
                   if r1_none else "")
                + "; первым пунктом горячего старта пробы 4 - одно демпфирование при nOuterCorrectors 1 "
                  "(PROBE4_H5_DAMP_ONLY: R11 не делит ключи H5 и повторную химию в шаге)")


def _holds_past(res: dict, vid: str, ref: str) -> bool:
    """vid держится дольше срыва ref: SURVIVED или SHORT и последняя итерация дальше первого признака срыва ref"""
    r, b = res.get(vid) or {}, res.get(ref) or {}
    at = (b.get("first_collapse") or {}).get("iter")
    return r.get("verdict") in ("SURVIVED", "SHORT") and at is not None and (r.get("last_iter") or 0) > at


def _collapse_reading(res: dict, vid: str, hyp: str, what: str) -> str:
    """COLLAPSE R3/R4/R5 (записано до прогона; круг 5): при моде оси или неопределённой моде - гипотеза не опровергнута;
    без моды оси (контроль R0 с модой оси, вариант дошёл до её серии) - ослаблена; срыв позже R0 больше +50 итераций -
    частичный эффект, не опровержение; контроль R0 недействителен - не ранжируется. Круг 6: R0 на другой машине - не
    ранжируется здесь (PARTIAL); начало срыва в ближнем поле входа, вдали от ячеек моды (ONSET site inlet), при моде или
    неопределённой моде - ослаблена (не «не опровергнута»); Δ > +50 - по-прежнему частичный эффект"""
    st, why = _mode_state(res, vid)
    dl = _delay_text(res, vid)
    if st == "invalid":
        return f"{vid} сорвался: не ранжируется (контроль R0 недействителен)"
    if st == "other_machine":
        return f"{vid} сорвался: не ранжируется здесь ({why})"
    on = _onset_note(res, vid)
    if st == "absent":
        if _late(res, vid):
            return (f"{vid} сорвался без моды оси ({why}), но позже R0: {what} срыв не снимает, а откладывает - "
                    f"частичный эффект, {hyp} не опровергнута" + dl + on)
        return (f"{vid} сорвался без моды оси ({why}): {what} срыв не снимает - {hyp} ослаблена (один прогон, не "
                "опровержение)" + dl + on)
    o = onset_site(res, vid) or {}
    if o.get("site") == "inlet" and not _late(res, vid):
        mode = "при моде оси (axis_mode)" if st == "present" else f"({why})"
        return (f"{vid} сорвался {mode}, но срыв начался в ближнем поле входа, вдали от ячеек моды ({o['text']}; ONSET): "
                f"{what} срыв у входа не сняло - {hyp} ослаблена (один прогон, не опровержение); мода оси как спусковой "
                "механизм этого срыва по месту начала не подтверждена" + dl)
    if st == "present":
        return (f"{vid} сорвался при моде оси (axis_mode): {hyp} не опровергнута - мода оси не устранена, {what} "
                "проверяется только без неё" + dl + on)
    return (f"{vid} сорвался, {why}: {hyp} не опровергнута - мода оси не устранена или не определена, {what} проверяется "
            "только без неё" + dl + on)


def _r3_outlet(res: dict) -> str | None:
    """наблюдаемое R3 (записано до прогона; круг 5, поправка круга 6 - R3_BOTH): мода min(p) в осевом ряду против R0 (нет
    её у R0 - против пробы 2): исчезла или сместилась вверх по потоку больше чем на AXIS_MODE['upstream_dz_m'] -
    согласуется с чтением 2 (выход), чтение 1 (шов) не исключено - выход m3t стоит на месте прежнего шва, делит проба 4;
    вниз больше порога - вывода нет; |dz| ≤ порога - на месте: слабое свидетельство только против гашения моды выходом;
    исчезновение читается, только если у R0 мода min(p) оси есть и R3 дошёл до её серии + 10 (иначе не определено);
    контроль R0 недействителен - не ранжируется, на другой машине - не ранжируется здесь"""
    r3 = res.get("R3")
    p3 = (((r3 or {}).get("axis_mode") or {}).get("hot") or {}).get("min(p)") or {}
    if not r3 or p3.get("present") is None:
        return None
    st, why = _mode_state(res, "R3", "min(p)")
    if st == "invalid":
        return "R3: не ранжируется (контроль R0 недействителен)"
    if st == "other_machine":
        return f"R3: не ранжируется здесь ({why})"
    both = ("согласуется с чтением 2 (выход); чтение 1 (шов) не исключено - выход m3t на месте прежнего шва (z 0,49869 м), "
            "шов и выход не разделены, делит проба 4 (PROBE4_SEAM_OUTLET)")
    thr = AXIS_MODE["upstream_dz_m"]
    if st == "present":
        r0 = _r0_axis(res, "min(p)")
        h0 = (((res.get("R0") or {}).get("axis_mode") or {}).get("hot") or {}).get("min(p)") or {}
        if r0["axis"] and h0.get("axis_z_mean") is not None:
            ref, src = h0["axis_z_mean"], "R0"
        else:
            ref, src = sum(AXIS_MODE["p2_ref"]["min_p_z"]) / 2, "проба 2 (Q0)"
        z3 = p3.get("axis_z_mean") if p3.get("axis_z_mean") is not None else p3["z_mean"]
        dz = z3 - ref
        if dz < -thr:
            return (f"мода min(p) у R3 сместилась вверх по потоку на {-dz * 1000:.1f} мм (z {z3:.4f} против {ref:.4f} м "
                    f"у {src}): " + both)
        if dz > thr:
            return (f"мода min(p) у R3 сместилась вниз по потоку на {dz * 1000:.1f} мм (z {z3:.4f} против {ref:.4f} м у "
                    f"{src}) - к выходу; чтение не записано до прогона, вывода нет")
        return (f"мода min(p) у R3 на месте (|dz| {abs(dz) * 1000:.1f} ≤ {thr * 1000:.0f} мм: z {z3:.4f} против "
                f"{ref:.4f} м у {src}): выход её не сдвинул - слабое свидетельство только против гашения моды выходом "
                "(чтение 2 в этой части); о шве как спусковом механизме срыва не говорит")
    if st == "absent":
        return f"моды min(p) в осевом ряду у R3 нет ({why}): " + both
    return f"мода min(p) у R3: {why} - выход или шов по ней не определены"


def mechanism(res: dict) -> dict:
    """толкование (только чтение; правило - wave_a_rule3); расхождение - только по числовым признакам (COLLAPSE); мода оси
    (axis_mode) - флаг: COLLAPSE R3/R4/R5 при ней не опровергает H2/H1/H6 (записано до прогона). Круг 5: чтения по моде -
    только по моде в осевом ряду, при действительном контроле R0 с модой оси и достаточной длине варианта (_mode_state);
    сдвиг срыва против R0 (DELAY); размах моды против R0 (mode_amplitude); сработало ли демпфирование R11 (dt_growth).
    Контроль R0 недействителен - R3-R5, R8-R11 не ранжируются (R0_EXPECT). Круг 6: FATAL постановки - SETUP, чтений
    срыва нет (CONFIG_FATAL); SHORT/TERMINATED дальше точки срыва R0 - PAST_R0; устойчивые флаги R1 - ICHECK_PERSIST;
    место начала срыва - ONSET; R3 - оба чтения (R3_BOTH); damping_engaged - DAMP_NOTE; R11 - повторная химия в шаге
    (R11_DOUBLE); разбор одной машины - PARTIAL. Круг 8: R1 с FATAL журнала с химией без законченной итерации - SETUP, о
    шаблоне вывода нет (CONFIG_FATAL_R8); PAST_R0 по kind, R0 не COLLAPSE - пережить нечего (PAST_R0_R8); R1
    IGNITION_ONLY без flameProbes или с SHORT (IGNITION_R8)"""
    v = {k: (res.get(k) or {}).get("verdict") for k in CASE}
    ctl = _ctl(res)
    m = {}
    fl = sorted((k for k in res if _am(res, k)), key=lambda k: int(k[1:]))
    no = sorted((k for k in res if _am(res, k) is False), key=lambda k: int(k[1:]))
    nd = sorted((k for k in res if _am(res, k) is None), key=lambda k: int(k[1:]))
    if res:
        m["axis_mode"] = ("мода периода 2 оси (флаг, не вердикт): " + (", ".join(
            f"{k} ({res[k]['axis_mode']['summary']})" for k in fl) or "ни у кого") + (f"; нет - {', '.join(no)}" if no else "")
            + (f"; не определено (нет fieldMinMax) - {', '.join(nd)}" if nd else ""))
    cfg = {k: (res[k] or {}).get("config_fatal") for k in res if (res[k] or {}).get("config_fatal")}
    if cfg:
        m["config_fatal"] = ("FATAL до первой законченной итерации (SETUP, не срыв в смысле K-признаков; CONFIG_FATAL): "
                             + "; ".join(
            f"{k} - {c.get('kind')}, журнал {c.get('log_phase')}, итерация {c.get('iter')} "
            f"({CAUSE_TEXT.get(c.get('cause'), c.get('cause'))}; «{c.get('message')}»)"
            for k, c in sorted(cfg.items(), key=lambda kv: int(kv[0][1:]))))
    ic1 = ((res.get("R1") or {}).get("ignition_check") or {})
    pers = ic1.get("persistence") or {}
    if v["R1"] == "SURVIVED" and v["R0"] == "COLLAPSE":
        m["H1/H2"] = ("без отображения fdab шаблон v3 на m3g держится с пламенем в зоне срывов горячего старта: спусковой "
                      "механизм - горячий старт (вход или шов)"
                      + ("; при устойчивых флагах K3/K4 (ignition_check DOUBT; ICHECK_PERSIST) - под сомнением: числовой "
                         "отказ шаблона v3 не исключён, до разбора флагов (cold_flag_list) спусковым механизмом не читается"
                         if ic1.get("verdict") == "DOUBT" else ""))
    if v["R1"] == "COLLAPSE":
        at = ((res["R1"].get("first_collapse") or {}).get("iter"))
        est = (res["R1"].get("flame") or {}).get("established_iter")
        m["template"] = (f"холодный старт сорвался (итерация {at}, "
                         + ("после" if at is not None and est is not None and at >= est else "до")
                         + " установления пламени): шаблон v3 на m3g неустойчив и без отображения fdab; это не "
                           "отделяет ось клина (H4: все Tmax и точка срыва Q0 - в осевом ряду) от шаблона - H4 в пробе 4")
        # круг 8: прежняя приписка круга 7 («немедленный отказ решателя на первой итерации с химией - K1, не SETUP») снята:
        # журнал с химией без законченной итерации - SETUP (CONFIG_FATAL_R8), сюда не доходит
    elif v["R1"] == "IGNITION_ONLY":
        ic = ic1.get("verdict")
        fl1 = res["R1"].get("flame") or {}
        nopr = "arrival" in fl1 and not (fl1.get("arrival") or {}).get("probes")
        # круг 8 (IGNITION_R8): нет выборки flameProbes - «нет данных зондов пламени», а не «не установилось»
        m["cold"] = (("нет данных зондов пламени (выборки flameProbes нет: calib_sandiaD.sh ставит её при --init cold - "
                      "разобрать, почему нет) - установилось ли пламя, не наблюдаемо; о пламени и спусковом механизме "
                      "вывода нет" if nopr else
                      "пламя холодного старта не установилось (flameProbes; ожидалось - окно меньше оценки FLAME) - о "
                      "спусковом механизме вывода нет")
                     + ("; воспламенение без срыва (ignition_check PASS): ближнее поле m3g без отображения fdab держится - "
                        "полный холодный старт в пробе 4" if ic == "PASS" else "")
                     + ("; воспламенение без признака срыва, но флаги K3/K4 устойчивые (ignition_check DOUBT: серия "
                        f"{pers.get('longest_run')}, доля {pers.get('fraction')}; ICHECK_PERSIST) - проверка воспламенения "
                        "под сомнением, полный холодный старт в пробе 4 - не первым, после разбора флагов"
                        if ic == "DOUBT" else "")
                     + (f"; проверка воспламенения без итога (ignition_check {ic}: меньше "
                        f"{IGNITION_CHECK['min_iters']} итераций с химией) - повтор R1 в пробе 4 после пункта H5 "
                        "(PROBE4_R1_REPEAT), полный холодный старт - не первым (IGNITION_R8)"
                        if ic not in ("PASS", "DOUBT") else ""))
    elif v["R1"] == "SETUP" and (res["R1"].get("config_fatal")):
        c1 = res["R1"]["config_fatal"]
        nb = c1.get("completed_before_case") or 0
        inst = c1.get("log_phase") == "hot" and nb > 0 and c1.get("cause") == "setup_or_instant"
        m["cold"] = (f"R1 SETUP (FATAL до первой законченной итерации: {c1.get('kind')}, журнал {c1.get('log_phase')}"
                     + (", до первой строки Time" if c1.get("iter") is None and c1.get("cause") != "setup_pre_time"
                        else "") + " - "
                     + f"{CAUSE_TEXT.get(c1.get('cause'), c1.get('cause'))}"
                     + (f"; немедленный отказ с химией после {nb} законченных итераций фазы без химии - постановка химии "
                        "или мгновенный срыв не различены: фаза без химии постановку химии (TDAC, ODE, механизм) не "
                        "проверяет" if inst else "")
                     + "): не срыв в смысле K-признаков - о шаблоне v3 на m3g вывода нет; проверка воспламенения - повтор "
                       "в пробе 4 (PROBE4_R1_REPEAT; CONFIG_FATAL)")
    elif v["R1"] in ("SETUP", "NO_HOT", "SHORT", "TERMINATED"):
        m["cold"] = (f"R1 {v['R1']} (ignition_check {ic1.get('verdict')}): проверка воспламенения без итога - о шаблоне v3 "
                     "на m3g вывода нет; повтор в пробе 4 (PROBE4_R1_REPEAT)")
    if v["R1"] in ("SURVIVED", "IGNITION_ONLY") and (res["R1"].get("cold_flags") or {}):
        cf = ", ".join(f"{k}×{n}" for k, n in sorted(res["R1"]["cold_flags"].items()))
        if pers.get("persistent"):
            m["cold_flags"] = (f"флаги холодного старта (K3/K4 после воспламенения): {cf} - устойчивые (серия "
                               f"{pers.get('longest_run')} с {pers.get('longest_run_from')}, доля {pers.get('fraction')} из "
                               f"{pers.get('post_ignition_iters')} итераций; порог - серия ≥ {ICHECK_PERSIST['run_min']} или "
                               f"доля > {ICHECK_PERSIST['fraction_gt']:g}): не переходные - числовой отказ шаблона v3 не "
                               "исключён (" + ("ignition_check DOUBT" if ic1.get("verdict") == "DOUBT" else
                                              f"проверка воспламенения SHORT - меньше {IGNITION_CHECK['min_iters']} "
                                              "итераций с химией" if ic1.get("verdict") == "SHORT" else
                                              f"ignition_check {ic1.get('verdict')}") + ")")
        else:
            m["cold_flags"] = "флаги холодного старта (K3/K4 после воспламенения, не срыв): " + cf + \
                " - не числовой отказ шаблона v3"
    both = ("чтение 1 - шов (ряды 294-319 со значениями 0.orig убраны); чтение 2 - положение выхода (inletOutlet на "
            "498,694 мм, в 7-9 рядах ниже колебания min(p) оси при z 0,466-0,476 м)")
    if v["R3"] == "SURVIVED":
        m["H2"] = ("без хвоста m3g горячий старт держится: шов или положение выхода (не разделены) причинны - " + both
                   + " (решает проба 4)")
    elif v["R3"] == "COLLAPSE":
        m["H2"] = _collapse_reading(res, "R3", "H2", "ни шов, ни положение выхода (не разделены)") + " - " + both
    elif v["R3"] in ("SHORT", "TERMINATED"):
        t = _past_text(res, "R3", "H2 (шов или положение выхода - не разделены)")
        if t:
            m["H2"] = t + " - " + both
    out3 = _r3_outlet(res)
    if out3:
        m["R3_outlet"] = out3
    for vid, key, hyp, what, surv in (("R4", "H1_pilot", "H1 (пилот)", "однородный пилот",
                                       "однородный пилот снимает срыв: несогласие входа пилота причинно"),
                                      ("R5", "H6", "H6", "спутный поток v2", "спутный поток v2 снимает срыв: T2 причинно")):
        if v[vid] == "SURVIVED":
            m[key] = surv
        elif v[vid] == "COLLAPSE":
            m[key] = _collapse_reading(res, vid, hyp, what)
        elif v[vid] in ("SHORT", "TERMINATED"):
            t = _past_text(res, vid, hyp)
            if t:
                m[key] = t
    st11, why11 = _mode_state(res, "R11") if res.get("R11") else (None, "")
    damp, amp = _damp_text(res), _amp_text(res, "R11")
    dbl = ("; ключи H5 не отделены от повторной химии и излучения в шаге (R11_DOUBLE: nOuterCorrectors 2 решает химию и "
           "P1 дважды за итерацию)")
    if v["R11"] == "SURVIVED":
        if st11 == "absent":
            m["H5"] = ("R11 дожил без моды оси (" + why11 + "): демпфирование LTS (потолок ×2) и второй внешний корректор "
                       "вместе снимают моду периода 2 и срыв - H5 подтверждена как средство; какой из двух ключей - не "
                       "разделено (" + damp + "); место механизма не локализовано - общий численный стабилизатор погасил "
                       "бы и неустойчивость вне оси; H4 для доживания не нужна, но не опровергнута" + amp + dbl)
            m["R3_R4_R5"] = ("мода оси снята вместе со срывом (R11): COLLAPSE R3/R4/R5 с модой согласуется с ней как со "
                             "спусковым механизмом - H2/H1/H6 не проверены; повтор с ключами H5 - в пробе 4")
        elif st11 == "present":
            m["H5"] = ("R11 дожил с модой оси: ключи H5 (или повторная химия в шаге) держат счёт, но моду не снимают - "
                       "мода сама не срывает (или ключи гасят её рост)" + amp + "; H5 - частично, H4 (призмы оси) - в "
                       "пробе 4; " + damp + dbl)
        else:
            m["H5"] = f"R11 дожил; {why11} - H5 частично ({damp})" + dbl
    elif v["R11"] == "COLLAPSE":
        if st11 == "present":
            h5 = ("R11 сорвался с модой оси: nOuterCorrectors 2 при потолке роста шага ×2 не сняли ни моду, ни срыв; "
                  "потолок ×2 колебаний моды, по оценке, не касается, сработал ли он в ячейках моды - не наблюдаемо (" + damp
                  + "), так что демпфирование, касающееся колебаний меньше ×2, не проверено - H5 при 0,5 и 2 не "
                  "подтверждена, но не опровергнута; в пробе 4 - тесное демпфирование (PROBE4_H5_TIGHT) после H4, "
                  "первым пунктом горячего старта - одно демпфирование X 0,2 (PROBE4_H5_DAMP_ONLY)")
        elif st11 == "absent":
            h5 = ("R11 сорвался без моды оси (" + why11 + "): мода снята, срыв остался - мода не единственный спусковой "
                  "механизм, ключи H5 срыв не снимают; H4 - в пробе 4")
            m["R3_R4_R5"] = ("мода оси не обязательна для срыва (R11 сорвался без неё): COLLAPSE R3/R4/R5 с модой - "
                             "слабое свидетельство против H2/H1/H6, не опровержение")
        else:
            h5 = f"R11 сорвался; {why11}: H5 при этих настройках срыв не сняла ({damp}); H4 - в пробе 4"
        if _late(res, "R11"):
            h5 += (f"; срыв отложен на {_delay(res, 'R11')} итераций против R0 (> +{DELAY['iters']}) - частичный "
                   "эффект (мода, ключи H5 или повторная химия в шаге откладывают срыв), не опровержение")
        else:
            h5 += _delay_text(res, "R11")
        m["H5"] = h5 + amp + _onset_note(res, "R11")
    elif v["R11"] in ("SHORT", "TERMINATED"):
        t = _past_text(res, "R11", "H5 (или повторной химии в шаге)")
        if _past_kind(res, "R11") in ("past", "survived_level"):     # круг 8: по kind, не по началу текста
            m["H5"] = (t + f"; мода оси: {why11 or st11}" + dbl + "; повтор R11 в пробе 4 (PROBE4_H5_REPEAT) остаётся - "
                       "итога SURVIVED или COLLAPSE нет")
        else:
            m["H5"] = f"R11 {v['R11']} - о H5 вывода нет (повтор в пробе 4)" + (f"; {t}" if t else "")
    elif v["R11"] == "SETUP" and res["R11"].get("config_fatal"):
        c11 = res["R11"]["config_fatal"]
        m["H5"] = (f"R11 SETUP (FATAL до первой законченной итерации: {c11.get('kind')} - "
                   f"{CAUSE_TEXT.get(c11.get('cause'), c11.get('cause'))}): не срыв в смысле K-признаков - о H5 вывода "
                   "нет (повтор в пробе 4, PROBE4_H5_REPEAT; CONFIG_FATAL)")
    # круг 7: заявленное не подтверждено (False - ключи не те, None - нет _variant.json) - итога нет, как в правиле 6
    if res.get("R11") and res["R11"].get("declared_ok") is not True and "H5" in m:
        m["H5"] = ("R11: заявленное не подтверждено (" + "; ".join(res["R11"].get("declared_mismatches") or []) + ") - "
                   "о H5 вывода нет (повтор в пробе 4); прежнее чтение: " + m["H5"])
    ons = {k: onset_site(res, k) for k in res if (res[k] or {}).get("verdict") == "COLLAPSE"}
    ons = {k: o for k, o in ons.items() if o and o["site"] != "unknown"}
    if ons:
        m["onset"] = ("место начала срыва (ONSET; трасса diag_trace_before_collapse): " + "; ".join(
            f"{k} - {SITE_TEXT[o['site']]} ({o['text']})" for k, o in sorted(ons.items(), key=lambda kv: int(kv[0][1:])))
            + ("; у контроля R0 срыв начался у входа - мода как спусковой механизм срыва контроля по месту начала не "
               "подтверждена" if (ons.get("R0") or {}).get("site") == "inlet" else ""))
    r8_last = (res.get("R8") or {}).get("last_iter") or 0
    if v["R8"] == "SURVIVED" or (v["R8"] == "SHORT" and r8_last > Q4_LAST_ITER):
        m["H3"] = "без химии поток от отображённого старта не расходится (G6 пробы 2 у Q4 - строгая формальность)"
    elif v["R8"] == "SHORT":
        m["H3"] = (f"R8 короткий (последняя итерация {r8_last} ≤ {Q4_LAST_ITER} - конца Q4) - о H3 вывода нет")
    elif v["R8"] == "COLLAPSE":
        fc = res["R8"].get("first_collapse") or {}
        m["H3"] = f"без химии поток расходится ({fc.get('mark')} на {fc.get('iter')}): причина в потоке или постановке"
    elif v["R8"] == "TERMINATED":
        m["H3"] = ("R8 окончен без числового признака срыва (" + str((res["R8"].get("termination") or {}).get("kind"))
                   + ") - окончание не классифицировано, о расхождении потока вывода нет")
    # R9 и R10 - условные (записано до прогона): читаются, только если R8 сорвался числовым признаком
    if v["R8"] == "COLLAPSE":
        if _holds_past(res, "R9", "R8"):
            m["H2_frozen"] = "без химии шов причинен (R9 без шва держится дольше срыва R8)"
        if _holds_past(res, "R10", "R8"):
            m["H1_frozen"] = "без химии вход пилота причинен (R10 держится дольше срыва R8)"
    elif res.get("R9") or res.get("R10"):
        m["R9/R10"] = f"не читаются: R8 {v['R8']} (не COLLAPSE) - условные, записано до прогона"
    # контроль R0 недействителен (R0_EXPECT): варианты горячего старта R3-R5, R8-R11 не ранжируются - их чтения заменены;
    # круг 6: R0 на другой машине (разбор одной машины) - «не ранжируется здесь», сводный разбор по обеим (PARTIAL)
    hot = (("H2", "R3"), ("R3_outlet", "R3"), ("H1_pilot", "R4"), ("H6", "R5"), ("H5", "R11"), ("R3_R4_R5", "R11"),
           ("H3", "R8"), ("H2_frozen", "R9"), ("H1_frozen", "R10"), ("R9/R10", "R9"))
    if res and ctl.get("other_machine"):
        for key, vid in hot:
            if key in m:
                m[key] = ((f"{vid} {v[vid]}" if key != "R9/R10" else "R9/R10") + f": не ранжируется здесь "
                          f"({PARTIAL['r0']})")
        m["control"] = (f"{PARTIAL['r0']}: в каталоге нет кейсов машины A - варианты горячего старта R3-R5, R8-R11 здесь "
                        f"не ранжируются (это не «контроль недействителен»); холодный (R1) читается; итог - "
                        f"{PARTIAL['command']}")
    elif res and not ctl["valid"]:
        for key, vid in hot:
            if key in m:
                m[key] = (f"{vid} {v[vid]}" if key != "R9/R10" else "R9/R10") + ": не ранжируется (контроль R0 недействителен)"
        m["control"] = (f"контроль R0 недействителен ({ctl['failure']}): варианты горячего старта R3-R5, R8-R11 не "
                        "ранжируются; холодный (R1) и Pope (R7) читаются")
    miss = _missing_machines(res)
    lost = _lost(res)
    if lost:              # круг 7: сводный разбор, машина без кейсов - не «на другой машине»
        m["partial"] = ("; ".join(PARTIAL["lost"].format(m=x) + " (" + ", ".join(c["id"] for c in CASES if c["machine"] == x)
                                  + "; " + _part_text(res, x) + ")" for x in lost)
                        + " - разбор сводный: правила волны A по половине пробы предварительны, волна A не строится; "
                          "первым пунктом пробы 4 - повтор потерянной половины (PROBE4_REPEAT_HALF)")
    elif miss:
        m["partial"] = (f"частичный разбор: нет кейсов машины {', '.join(miss)} ("
                        + ", ".join(c["id"] for c in CASES if c["machine"] in miss) + ") - итог пробы 3 только по "
                        f"сводному разбору обеих машин: {PARTIAL['command']}")
    return m


def find_cases(run_dir: Path) -> dict:
    out = {}
    for st in sorted(Path(run_dir).rglob("_status.json")):
        mt = re.match(r"^SandiaD3_.*_r(\d+)$", st.parent.name)
        if mt and f"R{int(mt.group(1))}" in CASE:
            out.setdefault(f"R{int(mt.group(1))}", st.parent)
    return out


def digest(run_dir: Path) -> dict:
    cases = find_cases(run_dir)
    done = [(vid, _digest_case(p, vid)) for vid, p in sorted(cases.items(), key=lambda kv: int(kv[0][1:]))]
    res = Results((vid, r) for vid, (r, _) in done)
    # круг 7 (PARTIAL): разбор машины - _part.json в корне каталога разбора (задание пишет его перед разбором), иначе
    # сводный
    res.meta = dict(scope="machine" if (Path(run_dir) / "_part.json").is_file() else "combined",
                    part=_part_info(run_dir))
    return dict(schema=SCHEMA, run_dir=str(run_dir), collapse=COLLAPSE, strict_gates=D.GATES, exclude=EXCL,
                ignition_defer=list(IGNITION_DEFER), flame=FLAME, probes=PROBES, ignition_check=IGNITION_CHECK,
                survive_min=SURVIVE_MIN, verdicts=VERDICTS, affordable=D.AFFORD, pope_rule=POPE_RULE,
                cold_collapse=list(COLD_COLLAPSE), cold_flags=list(COLD_FLAGS), axis_mode=AXIS_MODE,
                axis_mode_by_variant={k: v["axis_mode"]["flag"] for k, v in res.items()},
                axis_mode_axis_row_by_variant={k: v["axis_mode"].get("axis_row") for k, v in res.items()},
                axis_mode_off_axis={k: v["axis_mode"].get("off_axis") for k, v in res.items() if v["axis_mode"].get("off_axis")},
                axis_mode_amplitude={k: mode_amplitude(res, k) for k in DELAY["ids"] if k in res and "R0" in res},
                mode_state={k: _mode_state(res, k)[0] for k in DELAY["ids"] if k in res},
                collapse_delay={k: _delay(res, k) for k in DELAY["ids"] if k in res}, delay_rule=DELAY,
                dt_growth_by_variant={k: v["dt_growth"].get("damping_engaged") for k, v in res.items()}, damp_rule=DAMP,
                r0_expect=R0_EXPECT, variants=res, missing=[k for k in CASE if k not in res],
                machines=dict(present=[m for m in MACHINES if m not in _missing_machines(res)],
                              missing=_missing_machines(res), part_json=_part_machines(run_dir),
                              cases={k: CASE[k]["machine"] for k in res}, scope=_scope(res), lost=_lost(res),
                              part=_part_info(run_dir)),
                partial=_missing_machines(res) or None, partial_rule=PARTIAL,
                config_fatal_by_variant={k: v["config_fatal"] for k, v in res.items() if v.get("config_fatal")},
                past_r0={k: (_past_r0(res, k) or (None,))[0] for k in PAST_R0["ids"] if k in res},
                past_r0_kind={k: _past_kind(res, k) for k in PAST_R0["ids"] if k in res},
                onset_site_by_variant={k: onset_site(res, k) for k, v in res.items() if v["verdict"] == "COLLAPSE"},
                ignition_persistence=((res.get("R1") or {}).get("ignition_check") or {}).get("persistence"),
                round6=ROUND6, acceptance_round6=acceptance_round6(), round7=ROUND7,
                acceptance_round7=acceptance_round7(), round8=ROUND8, acceptance_round8=acceptance_round8(),
                pope=(res.get("R7") or {}).get("pope"), wave_a_rule3=wave_a_rule3(res), mechanism=mechanism(res),
                code={f: dict(file=f"routes/gtu/combustor/{f}", sha256=hashlib.sha256((HERE / f).read_bytes()).hexdigest())
                      for f in ("sandiaD_probe3_digest.py", "sandiaD_probe_digest.py")},
                note="только агрегаты: числа, итерации, коды; строк журнала нет, кроме первой строки сообщения FATAL до "
                     "первой законченной итерации (config_fatal.message, пути укорочены)",
                # память (после прогона 2810): диагностика журналов, не чтение - единственный ключ сверх прежнего вывода
                log_stats=dict(note=LOG_STATS["text"], by_variant={vid: st for vid, (_, st) in done}))


def _part_info(run_dir: Path) -> dict:
    """_part.json прогона (задание пишет machine, ids, codes, setup_code после счёта): {машина: dict(ids, codes,
    setup_code, path)} - для сверки с кейсами (частичный разбор, потерянная машина; круг 7)"""
    out = {}
    for f in sorted(Path(run_dir).rglob("_part.json")):
        try:
            j = json.loads(f.read_text(encoding="utf-8"))
            mm = j.get("machine")
        except (OSError, ValueError, AttributeError):
            continue
        if mm in MACHINES and mm not in out:
            out[mm] = dict(ids=j.get("ids"), codes=j.get("codes"), setup_code=j.get("setup_code"),
                           path=str(f.relative_to(run_dir)))
    return out


def _part_machines(run_dir: Path) -> list:
    """машины из _part.json прогона (задание пишет machine после счёта) - для сверки с кейсами (частичный разбор)"""
    return sorted(_part_info(run_dir))


def acceptance_round6() -> list[str]:
    """уточнения круга 6 (записано до прогона, время записи - коммит): действуют поверх acceptance() - его копия в
    jobs_calib_v3_probe3.json не меняется (машины пробы 3 запускаются с ней)"""
    return ([ROUND6["preregistration"], CONFIG_FATAL["text"], PAST_R0["text"], ICHECK_PERSIST["text"], ONSET["text"],
             R3_BOTH["text"], DAMP_NOTE["text"], R11_DOUBLE["text"], PARTIAL["text"] + ": " + PARTIAL["command"],
             "проба 4, правило 6: первым пунктом горячего старта - " + PROBE4_H5_DAMP_ONLY + "; полный холодный старт R1 "
             "(PROBE4_COLD_LONGER) - первым, как раньше, только при ignition_check PASS, при DOUBT - после пункта H5; "
             "R11 с неподтверждённым заявленным - итога нет, повтор R11 (PROBE4_H5_REPEAT)"]
            + [f"заменяет: {x['where']} - было «{x['was']}», стало «{x['now']}» ({x['why']})" for x in ROUND6["supersedes"]])


def acceptance_round7() -> list[str]:
    """уточнения круга 7 (записано до прогона, время записи - коммит): тексты круга 6 поправлены на месте (в
    acceptance_round6()), здесь - новое и замены (ROUND7['supersedes'])"""
    return ([ROUND7["preregistration"], ROUND7["setup_dependency"], POPE_SETUP["text"],
             "проба 4, правило 6 (круг 7): R1 без итога (SETUP, NO_HOT, SHORT, TERMINATED; кейса нет при машине B) - "
             + PROBE4_R1_REPEAT + " - сразу после пункта H5; R1 SURVIVED при ignition_check DOUBT - правило 1, первым - "
             + PROBE4_R1_FLAGS + "; R11 с declared_ok не True - повтор R11 (PROBE4_H5_REPEAT); сводный разбор с машиной "
             "без кейсов - первым " + PROBE4_REPEAT_HALF.format(m="X", ml="x", ids="её варианты", part="_part.json")]
            + [f"заменяет: {x['where']} - было «{x['was']}», стало «{x['now']}» ({x['why']})" for x in ROUND7["supersedes"]])


def acceptance_round8() -> list[str]:
    """уточнения круга 8 (записано до прогона, время записи - коммит): тексты кругов 6-7 поправлены на месте (в
    acceptance_round6() и acceptance_round7()), здесь - новое и замены (ROUND8['supersedes'])"""
    return ([ROUND8["preregistration"], CONFIG_FATAL_R8["text"], PAST_R0_R8["text"], IGNITION_R8["text"]]
            + [f"заменяет: {x['where']} - было «{x['was']}», стало «{x['now']}» ({x['why']})" for x in ROUND8["supersedes"]])


def acceptance() -> list[str]:
    """строки acceptance пакета пробы 3 (make_jobs_l123.pkg_calib_v3_probe3)"""
    return ([f"{k['id']}: {k['text']}" for k in COLLAPSE]
            + [f"переходный участок после chemistry_from: признаки срыва - {EXCL['collapse']} итераций (холодный старт: "
               f"{', '.join(IGNITION_DEFER)} - {EXCL['cold']}, раньше - ignition_marks, не срыв); строгие ворота - "
               f"{EXCL['mapped']} (отображённый старт), {EXCL['cold']} (холодный старт, воспламенение)",
               "срыв (COLLAPSE) - только числовой признак " + ", ".join(NUMERIC) + "; один K2 - TERMINATED; код 30/31 вне "
               "фазы счёта (" + ", ".join(SOLVE_PHASES) + "; decompose, chemcheck - постановка) - SETUP",
               FLAME["text"], IGNITION_CHECK["text"],
               "вердикт: " + "; ".join(f"{k} - {v}" for k, v in VERDICTS.items()),
               "строгие ворота G1-G7 пробы 2 - рядом (strict: PASS/FAIL/INCONCLUSIVE, счёт по воротам); правилу не нужны",
               D.AFFORD["text"], POPE_RULE["text"], R0_EXPECT["text"],
               "правило волны A пробы 3 (первое совпадение) - wave_a_rule3 в probe3_results.json: 1 - R1 дожил с "
               f"наблюдаемо установившимся пламенем (ожидается IGNITION_ONLY): сначала последняя запись R1 на np {CONFIRM_NP}, "
               "затем волна A с холодного старта; 2 - R4 (--pilot bulk), 3 - R5 (--coflow v2) - на np 12, как P1: волна "
               "A + изменение (дожившему на другом np - сначала подтверждение на 12); 4 - R3 (m3t): шов или положение "
               "выхода (не разделены), проба 4 делит их; 5 - R11 (H5: --rdt-damping 0.5 --n-outer 2, np 12): по замеру "
               f"по карману (≤ {D.AFFORD['max_s_per_iter_np12']:g} с/итерацию на np 12) - волна A + эти ключи, иначе "
               "проба 4 делит демпфирование и второй корректор; 6 - ничего: проба 4 (H4 - грань r0 0,02 мм и объём "
               "осевого ряда; после них - повтор R11, если у него итога нет или R0 недействителен, или тесное "
               "демпфирование 0,1-0,2, если R11 сорвался; R1 IGNITION_ONLY - первым полный холодный старт продолжением "
               "R1); при недействительном R0 правила 2-5 не применяются; R2 (Q1 + Q2 + Q3) снят в круге 4 - диагноз моды "
               "оси заменил правило 4 пробы 2",
               AXIS_MODE["text"],
               "холодный старт (R1): срыв - только " + ", ".join(COLD_COLLAPSE) + " (FATAL, Flow min, Tmax ≥ 2999 K, "
               "|U| ≥ 1000 м/с); " + ", ".join(COLD_FLAGS) + " после воспламенения - флаги (cold_flags), не срыв",
               "толкование (mechanism): расхождение - только по числовым признакам; контроль R0 недействителен - R3-R5, "
               "R8-R11 не ранжируются; COLLAPSE R3/R4/R5 при моде оси (или неопределённой моде) не опровергает H2/H1/H6; "
               "«без моды» - только при моде оси у R0 и длине варианта до её серии + 10, иначе «не определено»; R3 - два "
               "чтения (шов; положение выхода против колебания min(p) оси), наблюдаемое - мода min(p) против R0 (вверх "
               "больше 10 мм или исчезла - выходу, вниз больше 10 мм - вывода нет); R11: SURVIVED без моды - H5 "
               "подтверждена как средство (какой ключ - не разделено, место не локализовано), с модой - частично (H4 в "
               "пробе 4), COLLAPSE с модой - nOuterCorrectors 2 при потолке ×2 моду не сняли, демпфирование на колебаниях "
               "меньше ×2 не проверено (dt_growth.damping_engaged; H5 не подтверждена, не опровергнута - тесное "
               "демпфирование в пробе 4), без моды - мода не единственный спусковой механизм; " + DELAY["text"] + "; "
               f"H3 - только при R8 SURVIVED или SHORT дальше {Q4_LAST_ITER} (конец Q4); R9/R10 условные - читаются, "
               "только если R8 COLLAPSE, и «держатся», если дошли дальше первого признака срыва R8; срыв R1 не отделяет "
               "ось клина (H4) от шаблона - H4 в пробе 4",
               DAMP["text"],
               "дожить 300-600 итераций не значит устойчиво на 8000",
               "разбор: python3 routes/gtu/combustor/sandiaD_probe3_digest.py --run-dir <каталог пробы>"])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run-dir", type=Path)
    ap.add_argument("--probe-locations", action="store_true", help="напечатать probeLocations flameProbes и выйти")
    ap.add_argument("--out", type=Path, default=None, help=f"по умолчанию <run-dir>/{OUT_NAME}")
    a = ap.parse_args(argv)
    if a.probe_locations:
        print(probe_locations_foam())
        return 0
    if a.run_dir is None:
        print("[probe3_digest] нужен --run-dir (или --probe-locations)", file=sys.stderr)
        return 2
    if not a.run_dir.is_dir():
        print(f"[probe3_digest] нет каталога {a.run_dir}", file=sys.stderr)
        return 2
    if not find_cases(a.run_dir):
        print(f"[probe3_digest] в {a.run_dir} нет кейсов пробы (SandiaD3_*_r<число> с _status.json)", file=sys.stderr)
        return 3
    res = digest(a.run_dir)
    out = a.out or (a.run_dir / OUT_NAME)
    out.write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({k: v["summary"] for k, v in res["variants"].items()}
                     | dict(wave_a_rule3=res["wave_a_rule3"]["rule"]), ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
