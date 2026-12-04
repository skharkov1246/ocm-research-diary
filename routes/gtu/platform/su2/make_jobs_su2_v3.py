#!/usr/bin/env python3
"""Пакет routes/gtu/platform/aws/runner.py: стратегия SU2 v3 для колёс KV-3 ступень 1 и core130 (README, раздел
«v3 (03.12.2026)»). Лестница доверия и компактный факторный перебор одним файлом заданий:

  шаг 0  — эталоны SU2 (etalon_step0.py, задача jobs_aws_su2_etalon0.json): TestCases клонируются на машине по тегу
           v8.6.0, коммит сверяется, затем sha256 каждого файла данных — по testcases_v860.sha256 (посчитан здесь по
           клону того же коммита и сверен с id объектов git);
  шаг 1  — наша сетка bl с численными ключами эталона Jones, 50 % частоты, p ∝ n², 10 000 итераций: 5 вариантов x 2
           колеса (машина на колесо; три варианта — возмущённым повтором np 7 на той же машине, D25);
  v3     — массив L18 (2^1 x 3^7): F1 турбулентность в двухуровневом столбце, F2 ограничитель во втором (взаимодействие
           F1 x F2 не смешано с остальными столбцами — считается в merge, oa_extra), F3–F6 — в столбцах 3–6, столбцы 7–8
           свободны («эффекты» — эталон шума, oa_extra); строка 1 = c09 v2; сверх массива — c40 v2 (контроль, как в v2)
           и предсказанное сочетание. 20 x 2 колеса x 2 повтора = 80 расчётов, 10 частей по 8 расчётов на c7a.16xlarge
           (только этот тип: fallback_types []), повтор — в другой части: повтор 1 — np 8, повтор 2 — np 7 (возмущённый:
           другое разбиение и порядок суммирования, сверка с допуском), побитно (np 8) — только c01 и v2c40 (D25);
           потолок 15 000 итераций, останов только по NaN или потолку, вердикт — после факта (criteria_v3.py);
  1б, 3  — по условию (план, не задачи): 1б — только если на S3 есть итоговые рестарты c09 и c40 v2; 3 — после того,
           как сочетание выполнит критерии v3 на обоих колёсах в обоих повторах (--step3 СОЧЕТАНИЕ соберёт задачи).

Пишет рядом:
  plan_factorial_v3.json     — факторы, массив, сочетания, пакеты, решения D1–D…, критерии (машина читает его);
  jobs_aws_su2_kv3_v3.json   — задачи раннера (шаг 0, шаг 1, 10 частей v3) + смета, сбор, вывод runner.py plan.

  python make_jobs_su2_v3.py                 # план, задачи, runner.py plan (без AWS)
  python make_jobs_su2_v3.py --no-plan       # без runner.py plan
  python make_jobs_su2_v3.py --step3 c07     # плюс задачи шага 3 на победителе (после критериев v3)
"""
from __future__ import annotations

import argparse
import datetime
import itertools
import json
import math
import os
import shutil
import statistics
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import criteria_v3 as C3  # noqa: E402
import factorial_su2 as FS  # noqa: E402
import make_jobs_su2_factorial as MF  # noqa: E402
import make_jobs_su2_kv3 as M  # noqa: E402

OUT_JOBS = os.path.join(HERE, "jobs_aws_su2_kv3_v3.json")
OUT_DESIGN = os.path.join(HERE, "plan_factorial_v3.json")
ETALON_JOBS = os.path.join(HERE, "jobs_aws_su2_etalon0.json")
TC_SHA = os.path.join(HERE, "testcases_v860.sha256")
V2_PLAN = os.path.join(HERE, "plan_factorial_v2.json")
V2_RESULTS = os.path.join(HERE, "aws", "su2_factorial_v2_20261203T190458Z-379b.json")
REL = FS.REL

# Стандартный ортогональный массив L18 (2^1 x 3^7), уровни 1..3 (Taguchi); проверка баланса пар — design_quality.
L18 = [
    [1, 1, 1, 1, 1, 1, 1, 1], [1, 1, 2, 2, 2, 2, 2, 2], [1, 1, 3, 3, 3, 3, 3, 3],
    [1, 2, 1, 1, 2, 2, 3, 3], [1, 2, 2, 2, 3, 3, 1, 1], [1, 2, 3, 3, 1, 1, 2, 2],
    [1, 3, 1, 2, 1, 3, 2, 3], [1, 3, 2, 3, 2, 1, 3, 1], [1, 3, 3, 1, 3, 2, 1, 2],
    [2, 1, 1, 3, 3, 2, 2, 1], [2, 1, 2, 1, 1, 3, 3, 2], [2, 1, 3, 2, 2, 1, 1, 3],
    [2, 2, 1, 2, 3, 1, 3, 2], [2, 2, 2, 3, 1, 2, 1, 3], [2, 2, 3, 1, 2, 3, 2, 1],
    [2, 3, 1, 3, 2, 3, 1, 2], [2, 3, 2, 1, 3, 1, 2, 3], [2, 3, 3, 2, 1, 2, 3, 1],
]
COLUMNS = {"turb": 0, "limiter": 1, "ramp": 2, "relax": 3, "cfl": 4, "nspan": 5}   # столбцы 6, 7 (с нуля) свободны
FREE_COLUMNS = [6, 7]
PRED = {"turb": "sst", "limiter": "wang", "ramp": "slow_n2", "relax": "u03", "cfl": "ref", "nspan": "n10"}
NP = 8
NP_PERTURBED = 7               # повтор 2 (и повторы шага 1): другое разбиение — возмущение на уровне округления (D25)
BITWISE_COMBOS = ("c01", "v2c40")   # пары побитной сверки (np 8 у обоих повторов): строка c09 и контроль v2 (D14, D25)
RUNS_PER_MACHINE = 8
CORES, MAX_PROCS = 64, 61   # c7a.16xlarge: 64 vCPU; процессов SU2 в части не больше 61 (3 ядра — система, агрегаты)
PARTS_PER_WHEEL = 5
ITER_CAP = FS.ITER_CAP_V3
ITER_CAP_STEP1 = FS.JONES_ITER
DISK_GB = 80
STEP1_REPS = ("jones", "u03", "rmuscl")       # повтор на той же машине (побитная сверка одного типа)
NODES = {"core130": 214575, "kv3_stage1": 503667}   # локальная сборка сетки bl без зазора 03.12.2026 (mesh_info)
# Время итерации t = C x узлы / np. C = 11,4–14,3 мкс — замер перебора v2 на c7a.16xlarge (8 расчётов x 8 процессов;
# стратегия v3, раздел 3; верх поднят до наблюдённого максимума v2 на bl/c7a при >= 1000 итерациях: 14,27 мкс kv3,
# 14,15 мкс core130); расчёты v2, дошедшие до потолка 5000 на bl, — 9,2–10,7 мкс (c09, c40; v2_timing()).
C_EXPECTED_LO, C_EXPECTED_HI = 11.4, 14.3
C_SIZING = 18.0          # срок задачи: верх замера x ~1,3 — расчёт не должен упираться в срок раньше потолка итераций
LAUNCH_S = (10.0, 1.7e-5)   # запуск шага: 10 с + 1,7e-5 с x узлы (make_jobs_su2_factorial.launch_s)
AGGR_MIN = 6.0           # агрегаты полного рестарта и ужатие (8 расчётов параллельно), оценка
BOOT_MIN, SETUP_MIN, FINISH_MIN, RUNNER_RESERVE_MIN = MF.BOOT_MIN, MF.SETUP_MIN, MF.FINISH_MIN, MF.RUNNER_RESERVE_MIN
MESH_MIN = {"kv3_stage1": 4.0, "core130": 3.0}   # сетка bl в один поток: kv3 локально 159–235 с (meshq/kv3_bl*)
# Журнал раннера (routes/gtu/platform/aws/ledger.jsonl): цены спота c7a, MaxPrice раннера и частота потерь спота по
# регионам — за окно [LEDGER_SINCE, LEDGER_UNTIL) (UTC; журнал пополняют идущие прогоны — верхняя граница окна держит
# смету воспроизводимой, для свежих цен её сдвигают); регион запуска перебора v3 — LAUNCH_REGIONS (D30)
LEDGER = os.path.normpath(os.path.join(HERE, "..", "aws", "ledger.jsonl"))
LEDGER_SINCE = "2026-12-03"
LEDGER_UNTIL = "2026-12-04T03:00:00"
ITYPE = "c7a.16xlarge"
LAUNCH_REGIONS = ("eu-north-1",)
RETRIES = 3

DECISIONS = [
    "D1. blwf исключён, пока SU2 не исправлен (функция стенки во вращающейся системе получает абсолютную скорость: "
    "SU2_CFD/src/solvers/CNSSolver.cpp:867) и исправление не проверено; tet исключён (нефизичные узлы у стенок); "
    "сетка — bl. blwf на исправленном SU2 — только шаг 3.",
    "D2. MASS_FLOW_OUTLET вместе с RANS не применять (в CTurbSolver::BC_Giles, CTurbSolver.cpp:68–90, ветки нет).",
    "D3. Разгон Эйлером и decouple не применять.",
    "D4. Релаксация выхода 1,0 в переборе не применяется; Jones с 1,0 — только вариант шага 1 (50 % частоты). Данными v2 "
    "исключение не обосновано: на bl все 5 сочетаний p1d_ref содержали и другие провальные уровни (c14 euler_sst, c17 "
    "jst + decouple, c26 и c32 decouple + cons, c41 jst + euler_sst); по всем сеткам до базы дошли 0 из 30 первых "
    "повторов p1d_ref против 4 из 36 у p1d (точный тест Фишера: одна сторона 0,08, две — 0,12). На полной частоте 1,0 "
    "не проверено; пройдёт s1_jones — релаксация 1,0 входит в перечень шага 3.",
    "D5. Падение rms[Rho] — от опорной строки базы >= 3 порядков: первая строка шага base, а у базы со сменой нагрузки "
    "(лестница: 0,60 -> 0,75) — первая строка после рампы давления, base_start + 300 (criteria_v3.base_ref_shift); "
    "плюс наклон за 1000 итераций <= +0,005 порядка на 100 (допуск на шум полки, D34) и стабильность за 1000 итераций. "
    "От нулевой строки, от максимума и от первой строки base — в запись; уровни сравниваются ещё по абсолютному log10 "
    "rms[Rho] на смещениях базы (D28).",
    "D6. Останов только по NaN или потолку 15 000 итераций (стратегия \"stop\": \"nan_or_cap\"); удержаний на "
    "промежуточных шагах не больше 10 по 200 итераций, затем принудительный переход (advance_forced); вердикт — после "
    "факта по сохранённой истории (criteria_v3.evaluate_run в fact_record.json).",
    "D7. Перебор v3 и шаг 1 — только c7a.16xlarge: runner.py принимает fallback_types [] (Job.fallback_types — список, "
    "проверка validate_job), запасного типа нет; пары повторов — один тип. install_su2.sh не менялся.",
    "D8. Стартовое поле — почти покой, M 0,05. D9. Рампа частоты обязательна (без скачка).",
    "D10. Рестарты (итоговый и перед NaN) — у всех расчётов v3 в выгрузку на S3, ужатые после агрегатов до координат, "
    "решения и скоростей сетки (набор WRT_RESTART_COMPACT= YES во вращающейся системе, CFlowCompOutput.cpp:60–65); в "
    "журнал и fact_record — только агрегаты (field_aggregates). Папка TURBOMACHINERY шага base (сечения и кинематика по "
    "высоте) — в выгрузку (sweep_ramp.keep_step_files).",
    "D11. База — один запуск SU2 до потолка (to_cap): локальный CFL сбрасывается к CFL_NUMBER при каждом построении "
    "решателя (CFVMFlowSolverBase.inl:271–275, CTurbSSTSolver.cpp:190–195) — порции по 400 итераций v2 обнуляли "
    "адаптацию CFL каждые 400 итераций. Полный вывод (PRIMITIVE, RESIDUAL, LIMITER; WRT_RESTART_COMPACT= NO, "
    "CConfig.cpp:1265) — только в шаге base.",
    "D12. F6: одно сечение EQUISPACED SU2 v8.6.0 не принимает — Segmentation fault в Turbo-Vertex Preprocessing "
    "(миниатюра 04.12.2026; шаг (max - min)/(n - 1), CPhysicalGeometry.cpp:5045); AUTOMATIC (умолчание, CConfig.cpp:1792, "
    "так у Jones) на нашей сетке — отказ «nSpan inflow 43, nSpan outflow 23». По стратегии взят запасной уровень 5. "
    "Шаг 1: «NSPAN 1 и 20» -> 5 и 20, вариант jones — 10 сечений шаблона.",
    "D13. Вход MARKER_RIEMANN в шаге 3 не строится: при MARKER_TURBOMACHINERY он идёт в BC_TurboRiemann "
    "(CIntegration.cpp:130–137), а там для маркера Riemann читается GetKind_Data_Giles (CEulerSolver.cpp:5804) — для "
    "имени вне MARKER_GILES это элемент за концом массива (CConfig.cpp:9839–9844), неопределённое поведение; миниатюра "
    "в 3 итерации корректности не доказывает (factorial_su2.STEP3_UNSUPPORTED). Тот же риск — у эталона "
    "centrifugal_blade в etalon_step0.py (CB_SET добавляет MARKER_TURBOMACHINERY к входу и выходу MARKER_RIEMANN).",
    "D14. Контроль v2c40 — точно как c40 v2 (стратегия v2: удержание базы 400 x 40, останов по гейту, откаты лестницы), "
    "потолок 15 000, np 8 у обоих повторов: первые 5000 итераций на c7a должны совпасть с v2 побитно. Шаблон получил "
    "явные значения v2: GILES_EXTRA_RELAXFACTOR (0.1, 0.1) и WRT_RESTART_COMPACT YES — умолчания SU2 (CConfig.cpp:1750, "
    "1265), VOLUME_OUTPUT — набор v2; SPANWISE_KIND EQUISPACED — значение шаблона v2, а не умолчание SU2 (умолчание — "
    "AUTOMATIC, CConfig.cpp:1792). Общая часть v3 (OUTLIER_MITIGATION_PARAM, D26) к v2c40 не относится.",
    "D15. Шаг 1: две машины — по колесу; на машине 5 вариантов (np 8) + возмущённый повтор jones, u03, rmuscl (np 7, "
    "D25): 61 процесс на 64 ядрах.",
    "D16. Шаги 1б и 3 — в плане, без задач: 1б — рестарты c09/c40 v2, вероятно, удалены (v2 хранил итоговый рестарт "
    "только у повтора 1 со всеми критериями, кроме повтора; у c09 и c40 падение < 3 порядков); 3 — после успеха v3.",
    "D17. Раскладка частей: на колесо 5 частей; повтор 1 сочетания k — часть k // 4 (np 8), повтор 2 — (k // 4 + 1) "
    "mod 5 (np 7, у c01 и v2c40 — np 8): в части 4 первых и 4 вторых повтора, 60 процессов (части с повтором c01 или "
    "v2c40 — 61) на 64 ядрах; np расчёта — в плане (runs[].np), factorial_su2 pack передаёт его каждому расчёту.",
    "D18. Оценка времени — C = 11,4–14,3 мкс на узел и процесс (замер v2 на c7a; верх — наблюдённый максимум v2 на "
    "bl/c7a при >= 1000 итераций), срок задачи — по C = 18 мкс и самому малому np части (7); сетка — kv3 4 мин, "
    "core130 3 мин.",
    "D19. F2 nomuscl: LIMITER остаётся в cfg, но при MUSCL_FLOW= NO SU2 ставит ограничитель NONE (CConfig.cpp:3998), "
    "группа LIMITER вывода тогда пропускается («Ignoring … volume output», COutput.cpp:1687–1710).",
    "D20. Полоса Giles на выходе центробежного колеса — 0,1·z_max (CEulerSolver.cpp:6464, z — координата сечений "
    "выхода, CPhysicalGeometry.cpp:5021–5028) и шире половины высоты сечений (core130: 0,0126 м против 0,0117 м, "
    "z = 0,1026–0,1261 м по spanwise_division_outflow миниатюры) при любом числе сечений: все сечения в полосе, у r03 "
    "релаксация среднего 0,10–0,26 (10 сечений), до 0,29 (5 и 20), а не 0,3. Уровни F4 неравноотстоящие: r03 по смыслу "
    "между u01 и u03; взаимодействия F4 x F6 через полосу почти нет. Фурье-релаксация в полосе — 0 (:6472, 6476), у нас "
    "она 0 и вне полосы.",
    "D21. Генератор v3 — отдельный make_jobs_su2_v3.py (константы машины и сметы — из make_jobs_su2_factorial.py и "
    "make_jobs_su2_kv3.py); make_jobs_su2_factorial.py и plan_factorial_v2.json не менялись — план v2 и его sha256 те же.",
    "D22. Эталон в критериях v3: расход TURBO_PERF — Density x Velocity[0] x Area по нормальной турбо-составляющей "
    "(SU2_CFD/src/output/CTurboOutput.cpp:77), у Jones MassFlowIn и MassFlowOut оба положительны; выход берётся со "
    "знаком минус (criteria_v3.ETALON_COLS, m_out_sign), критерий «вход > 0 > выход» общий с расчётами колеса.",
    "D23. Вердикты v2 по правилам v3 — оценка по сводке, а не граница (дисбаланс — окно 50 строк вместо 500 итераций, "
    "падение — от нулевой строки): aws/su2_factorial_v2_20261203T190458Z-379b_v3note.json, поле v3_estimate; граница — "
    "только по историям S3 (s3_aggregates_v2_to_request, п. 4); итог v2 не переписан.",
    "D24. Вход турбулентности у SA — умолчание SU2: ν̃ = FREESTREAM_NU_FACTOR · ν∞ = 3ν∞ (CTurbSASolver.cpp:113–114, "
    "867; CConfig.cpp:1554), μt/μ ≈ 0,21; Tu 5 % и μt/μ 100 читает только SST (CTurbSSTSolver.cpp:119–120, 764–765). "
    "F1 — «модель со своим стандартным входом», это смешение записано в титулах; уравнивать не стали: χ = 100 у SA "
    "вне диапазона [3, 5] из комментария SU2 (CTurbSASolver.cpp:110), а v2c40 (SA) должен остаться побитно как v2.",
    "D25. Повторы: побитная сверка v2 уже показала детерминизм (80 из 80 пар c7a ↔ c7a совпали), поэтому повтор 2 — "
    "возмущённый: тот же c7a, np 7 вместо 8 (другое разбиение и порядок суммирования), сверка как у межтипной пары — "
    "тот же вердикт v3, π и η в пределах 0,1 % (factorial_su2.cross_type_match; оба без базы или оба разошлись — по "
    "вердикту). Побитно (np 8 у обоих) — c01 и v2c40 на обоих колёсах (4 пары). Шаг 1: повторы jones, u03, rmuscl — "
    "np 7. Цена: части идут на 8/7 дольше.",
    "D26. Адаптация CFL без флип-флопа во всех расчётах v3 и шага 1: OUTLIER_MITIGATION_PARAM= (999999, 5, 2, 5) "
    "(значение-умолчание, config_template.cfg:1598) — само смягчение выбросов не включается (CEulerSolver.cpp:2585), "
    "но заданный ключ выключает флип-флоп (CSolver.cpp:1977). У многозонного Jones флип-флопа нет и так (INNER_ITER не "
    "задан -> nInnerIter = 1, CConfig.cpp:2829; Res_Count = 0, CSolver.cpp:1923), у однозонного канала Res_Count = 100 "
    "(CConfig.cpp:4656–4657), и на шумном плато флип-флоп прижимал CFL к нижнему пределу (CSolver.cpp:2029, 2089) — у "
    "cons к 0,5 — независимо от 5-го параметра. Для v2c40 ключ не ставится (D14).",
    "D27. Шаг 3: вход Riemann не строится (D13); неподвижная покрышка MARKER_SHROUD — только на сетке с радиальным "
    "зазором: SetShroudVelocity обнуляет скорость сетки во всех узлах маркера (CGeometry.cpp:3998–4013), в том числе "
    "общих с лопаткой, входом и периодичностью (сетка core130 bl: 246, 30, 115 + 115 узлов); вместо неё — shroud_rot "
    "(покрышка с прилипанием, вращается с колесом: MARKER_HEATFLUX без MARKER_SHROUD).",
    "D28. Длина базы не уравнивается (база до потолка 15 000 после разгона: при лестнице с MUSCL и всеми удержаниями — "
    "от 1 500 итераций, при ref — от 9 900): уравнять — до +70 % срока у худших частей при риске потери спота. Поэтому "
    "эффект F3 и сравнение уровней — по абсолютному log10 rms[Rho] на смещениях +1000, +3000, +6000, +9000 итераций от "
    "начала base (rho_abs_*, внутри колеса) и по base_iters рядом; падение от начала base не монотонно по качеству "
    "(расчёт, вошедший в базу несошедшимся, проходит его легче) — для success оно остаётся вместе со стабильностью "
    "(D5), для сравнения уровней не используется одно.",
    "D29. Отклики со значением только у выживших (падение, дисбаланс, наклон) — ещё и с худшим значением у разошедшихся "
    "(падение −2, дисбаланс 100 %, наклон +1 порядок на 100: *_w); рядом со средним уровня — n_none.",
    "D30. Запуск — регион eu-north-1, --retries 3 (runner.py: по умолчанию 1, повтор начинает часть заново). Журнал "
    "раннера 03.12.2026 00:00 – 04.12.2026 03:00 UTC (ledger_stats, все типы и задачи окна): потерь спота на "
    "машино-час — eu-north-1 0,03–0,08 (2 потери на 62 машино-часа), us-west-2 0,46–1,04, us-east-2 0,51–1,06, us-east-1 "
    "0,50–0,87 (нижняя — закрытые сверкой машины в знаменателе, верхняя — без них); части v3 идут 3–5 ч, вне "
    "eu-north-1 большая их доля теряется. Квота спота eu-north-1 — 448 vCPU (7 машин), очередь раннера ждёт квоту; "
    "по требованию (--on-demand-fallback) — не по умолчанию, только по решению запускающей сессии.",
    "D31. Шаг 1: s1_ns05 и s1_ns20 — диагностические, без повтора; success им не дают (повтор не проверен), в merge — "
    "success_no_repeat с оговоркой.",
    "D32. «Лучшее c09» v2 — ничья по вердикту, разрешённая порядком: c40 лучше по 5 откликам из 6 (падение kv3 1,71 "
    "против 0,75, core130 1,20 против −0,18; наклон; дисбаланс core130 2,97 % против 7,83 %), c09 — только по дисбалансу "
    "kv3 (0,31 % против 0,60 %). Сочетание не добавлено: ближайшее к c40 на процедуре v3 — c11 (sa, venkat, ladder, r03, "
    "ref; отличия — 5 сечений вместо 10 и старт из покоя вместо axial1d, D8); сравнение v2c40 с c11 отделяет процедуру "
    "(D6, D11, D26) вместе со стартом и сечениями. Ранжирование v3 ничьи порядком не решает (сумма падений и дисбаланса).",
    "D33. Смета — по журналу раннера (ledger_stats): ожидаемая цена — медиана спота c7a в регионе запуска за окно, "
    "верхняя граница — наибольший MaxPrice раннера (max_usd_h) того же окна на одну попытку и на все 4; ожидаемые "
    "потери спота — по верхней оценке частоты региона (expected_with_losses), стена — LPT на 7 машинах.",
    "D34. Наклон rms[Rho] за 1000 итераций — допуск +0,005 порядка на 100 итераций (за окно +0,05): без допуска на шумной "
    "полке вердикт решал шум.",
    "D35. В шаг 3 идёт победитель с MUSCL; победитель первого порядка (nomuscl) — только с вариантом muscl_on (второй "
    "порядок на базе, RAMP_MUSCL 1000), т. к. шаг 4 требует второго порядка.",
    "D36. Расхождение повторов v2 — вероятно, тип машины, механизм не установлен: все 16 межтипных пар — это ровно все "
    "пары kv3 blwf (c7i только у kv3-blwf-p0 и p3), пар kv3 blwf на одном типе не было; сборка с native и -ffast-math "
    "или сетка через ядро OpenBLAS — не различены (нужны md5 сеток с S3). D7 (только c7a) верно в любом случае.",
    "D37. SCREEN_OUTPUT шаблона с RMS_TKE у SA SU2 отбрасывает («Info: Ignoring the following screen output fields: "
    "RMS_TKE» — миниатюра c11 04.12.2026; у SA невязка турбулентности — RMS_NU_TILDE, CFlowOutput.cpp:1222–1290); на "
    "экране SA невязки турбулентности нет, в истории (RMS_RES, LINSOL с LinSolResTurb) — есть. Шаблон не менялся "
    "(побитная сверка v2c40).",
]


# ----------------------------------------------------------------------------------------------- план
def design_quality(rows: list) -> dict:
    """Баланс всех пар столбцов массива (каждая пара уровней встречается одинаково часто) и уровень 1 в строке 1."""
    ncol = len(rows[0])
    bal = True
    for i, j in itertools.combinations(range(ncol), 2):
        cnt = {}
        for r in rows:
            cnt[(r[i], r[j])] = cnt.get((r[i], r[j]), 0) + 1
        li, lj = len({r[i] for r in rows}), len({r[j] for r in rows})
        if len(cnt) != li * lj or len(set(cnt.values())) != 1:
            bal = False
    return {"array": "L18 (2^1 x 3^7)", "runs": len(rows), "all_pairs_balanced": bal,
            "row1_all_level1": rows[0] == [1] * ncol,
            "f1_x_f2_estimable": ("столбцы 1 и 2 L18 — пара, взаимодействие которой не смешано с остальными столбцами; "
                                  "считается в factorial_su2.merge (oa_extra: средние ячеек F1 x F2, SS и eta²)"),
            "free_columns_1based": [c + 1 for c in FREE_COLUMNS]}


def build_combos() -> dict:
    keys = FS.FACTOR_KEYS_V3
    lv_ids = {k: [lv["id"] for lv in FS.FACTORS_V3[i]["levels"]] for i, k in enumerate(keys)}
    combos = {}
    for n, row in enumerate(L18, 1):
        levels = {k: lv_ids[k][row[COLUMNS[k]] - 1] for k in keys}
        combos[f"c{n:02d}"] = {"levels": levels, "builder": "v3", "source": "oa", "row": row}
    if any(v["levels"] == PRED for v in combos.values()):
        raise SystemExit("предсказанное сочетание уже в массиве — переопределить")
    combos["pred"] = {"levels": dict(PRED), "builder": "v3", "source": "extra",
                      "note": "предсказанное по разборам: SST, WANG 0,05, slow_n2, равномерная 0,3, CFL ref, 10 сечений"}
    v2 = json.load(open(V2_PLAN, encoding="utf-8"))
    combos["v2c40"] = {"levels": dict(v2["combos"]["c40"]["levels"]), "builder": "v2", "source": "control",
                       "final_hold_iter": 400, "final_hold_max": 40,
                       "note": "c40 v2 точно (стратегия factorial_su2.build_strategy v2), потолок 15 000"}
    return combos


def step1_combos() -> dict:
    return {f"s1_{v}": {"levels": {"variant": v}, "builder": "jones", "variant": v, "source": "step1"}
            for v in FS.JONES_VARIANTS}


def step3_combos(winner: str, combos: dict) -> dict:
    """Шаг 3 на победителе v3. Победитель с MUSCL — одиночные факторы STEP3_VARIANTS; победитель первого порядка
    (F2 = nomuscl) — только вариант muscl_on (D35): шаг 4 требует второго порядка, остальные факторы — после его
    успеха, отдельной сборкой. Неподдержанные варианты (factorial_su2.STEP3_UNSUPPORTED) не строятся (D13, D27)."""
    if winner not in combos:
        raise SystemExit(f"шаг 3: сочетания {winner!r} нет в плане")
    w = combos[winner]
    if w.get("builder") != "v3":
        raise SystemExit(f"шаг 3 — на сочетании v3, а не {w.get('builder')}")
    first_order = not FS.LEVELS_V3["limiter"][w["levels"]["limiter"]]["muscl"]
    variants = FS.STEP3_MUSCL_ON if first_order else FS.STEP3_VARIANTS
    return {f"s3_{winner}_{v}": {"levels": dict(w["levels"]), "builder": "v3", "variant": v, "source": "step3",
                                 "base_combo": winner} for v in variants}


def s_per_iter(nodes: int, c_us: float, np_: int = NP) -> float:
    return c_us * 1e-6 * nodes / np_


def launches(strat: dict) -> int:
    """Запусков SU2 до потолка: шаги разгона с удержаниями (верх) + база."""
    n = 0
    for s in strat["steps"]:
        n += 1 + int((s.get("hold") or {}).get("max", 0))
    return n


def pack_times(wheel: str, iter_cap: int, strats: list, nps: list | None = None, nodes: int | None = None) -> dict:
    """Время части: расчёты идут параллельно, часть заканчивается с самым медленным — по самому малому np (np 7 у
    возмущённого повтора, D25); nodes — узлы сетки, если не NODES[wheel] (шаг 3, bl_y1); сетка — MESH_MIN[wheel],
    у большей сетки — пропорционально узлам."""
    n = int(nodes or NODES[wheel])
    np_min = int(min(nps)) if nps else NP
    mesh_min = MESH_MIN[wheel] * n / NODES[wheel]
    l_max = max(launches(s) for s in strats)
    l_typ = max(len(s["steps"]) for s in strats)
    ls = LAUNCH_S[0] + LAUNCH_S[1] * n
    lo = iter_cap * s_per_iter(n, C_EXPECTED_LO, np_min) + l_typ * ls
    hi = iter_cap * s_per_iter(n, C_EXPECTED_HI, np_min) + l_typ * ls
    lim = iter_cap * s_per_iter(n, C_SIZING, np_min) + l_max * ls + 300
    tl = int(math.ceil(lim / 60.0) * 60)
    fixed = BOOT_MIN + SETUP_MIN + mesh_min
    max_min = int(math.ceil(fixed + tl / 60 + AGGR_MIN + FINISH_MIN + RUNNER_RESERVE_MIN + 4))
    return {"run_min_expected": [round(lo / 60, 1), round(hi / 60, 1)], "time_limit_s": tl, "max_min": max_min,
            "machine_min_expected": [round(fixed + lo / 60 + AGGR_MIN + FINISH_MIN, 1),
                                     round(fixed + hi / 60 + AGGR_MIN + FINISH_MIN, 1)],
            "launches_max": l_max, "np_min": np_min, "mesh_min": round(mesh_min, 1)}


def rep_np(combo: str, rep: int) -> int:
    """np расчёта (D25): повтор 1 — 8; повтор 2 — 7 (возмущённый), у пар побитной сверки (BITWISE_COMBOS) — 8."""
    return NP if rep == 1 or combo in BITWISE_COMBOS else NP_PERTURBED


def check_procs(p: dict) -> None:
    tot = sum(int(r["np"]) for r in p["runs"])
    if tot > MAX_PROCS:
        raise SystemExit(f"пакет {p['job']}: процессов {tot} > {MAX_PROCS} (ядер {CORES})")


def build_packs(combos: dict, s1: dict) -> list:
    mj = {"d1": {"C1": 150.0, "T1": 300.0, "PR": 4.0}}
    v3c = [c for c in sorted(combos) if combos[c]["source"] in ("oa", "extra", "control")]
    if len(v3c) != PARTS_PER_WHEEL * RUNS_PER_MACHINE // 2:
        raise SystemExit(f"сочетаний {len(v3c)}: раскладка 5 частей x 8 расчётов ждёт 20")
    if any(c not in v3c for c in BITWISE_COMBOS):
        raise SystemExit(f"пар побитной сверки {BITWISE_COMBOS} нет среди сочетаний v3")
    design_stub = {"version": 3, "run": {"iter_cap": ITER_CAP}, "combos": dict(combos, **s1)}
    packs = []
    for wheel in ("kv3_stage1", "core130"):
        parts = [[] for _ in range(PARTS_PER_WHEEL)]
        for k, c in enumerate(v3c):
            parts[k // 4].append({"combo": c, "rep": 1, "np": rep_np(c, 1)})
            parts[(k // 4 + 1) % PARTS_PER_WHEEL].append({"combo": c, "rep": 2, "np": rep_np(c, 2)})
        for i, runs in enumerate(parts):
            strats = [FS.build_combo_strategy(design_stub, r["combo"], mj) for r in runs]
            p = {"pack": len(packs), "kind": "v3", "wheel": wheel, "mesh": "bl", "part": i, "np": NP,
                 "nodes": NODES[wheel], "iter_cap": ITER_CAP, "runs": runs,
                 "job": f"su2-v3-{FS.WHEELS[wheel]['short']}-p{i}"}
            p.update(pack_times(wheel, ITER_CAP, strats, [r["np"] for r in runs]))
            packs.append(p)
    for wheel in ("kv3_stage1", "core130"):
        runs = ([{"combo": c, "rep": 1, "np": NP} for c in sorted(s1)]
                + [{"combo": f"s1_{v}", "rep": 2, "np": NP_PERTURBED} for v in STEP1_REPS])
        strats = [FS.build_combo_strategy(design_stub, r["combo"], mj) for r in runs]
        p = {"pack": len(packs), "kind": "step1", "wheel": wheel, "mesh": "bl", "part": 0, "np": NP,
             "nodes": NODES[wheel], "iter_cap": ITER_CAP_STEP1, "runs": runs,
             "job": f"su2-v3-step1-{FS.WHEELS[wheel]['short']}"}
        p.update(pack_times(wheel, ITER_CAP_STEP1, strats, [r["np"] for r in runs]))
        packs.append(p)
    for p in packs:
        if len(p["runs"]) > RUNS_PER_MACHINE:
            raise SystemExit(f"пакет {p['job']}: {len(p['runs'])} расчётов > {RUNS_PER_MACHINE}")
        check_procs(p)
        if p["max_min"] > 720:
            raise SystemExit(f"пакет {p['job']}: сторож {p['max_min']} мин > 720")
    return packs


def check_repeats(packs: list) -> dict:
    """Повторы v3: пара (сочетание, колесо) — в разных частях; вид сверки по np (D25): одинаковый np — побитно,
    разный — возмущённая пара (тот же вердикт, π и η в 0,1 %)."""
    where, nps = {}, {}
    for p in packs:
        if p["kind"] != "v3":
            continue
        for r in p["runs"]:
            where.setdefault((r["combo"], p["wheel"]), {})[r["rep"]] = p["part"]
            nps.setdefault((r["combo"], p["wheel"]), {})[r["rep"]] = int(r.get("np", p["np"]))
    bad = [k for k, v in where.items() if len(v) != 2 or v[1] == v[2]]
    bitwise = sorted(f"{c}/{w}" for (c, w), v in nps.items() if len(v) == 2 and v[1] == v[2])
    return {"pairs": len(where), "pairs_same_part": len(bad), "ok": not bad, "bitwise_pairs": len(bitwise),
            "perturbed_pairs": len(where) - len(bitwise), "bitwise": bitwise}


# ----------------------------------------------------------------------------------------------- задачи
def command(pk: dict, sha: str, design_rel: str) -> str:
    """Команда части. Коды factorial_su2 pack: 4 — sha256 плана не совпал (не та ветка), 3 — сетка не построена:
    задача падает (раннер — статус не ok, без повтора: повтор только при потере машины); 2 — нет fact_record у части
    расчётов, 1 — прочее: код в pack_exit.txt, выгрузка остального идёт как обычно."""
    args = ["--design", design_rel, "--design-sha", sha, "--pack", str(pk["pack"]), "--work", "\"$W\"",
            "--out", "\"$GTU_OUT\"", "--su2-src", "/opt/SU2-src", "--job-max-min", str(pk["max_min"])]
    return "\n".join(list(M.ENV_LINES) + [f"python {REL}/factorial_su2.py pack " + " ".join(args)
                                          + " > \"$GTU_OUT/pack.out\" 2>&1 || { rc=$?; echo \"pack exit $rc\" >> "
                                            "\"$GTU_OUT/pack_exit.txt\"; if [ $rc -eq 3 ] || [ $rc -eq 4 ]; then exit $rc; "
                                            "fi; }"])


def etalon_job() -> dict:
    """Задача шага 0 из jobs_aws_su2_etalon0.json + проверка sha256 файлов TestCases после сверки коммита."""
    src = json.load(open(ETALON_JOBS, encoding="utf-8"))
    j = dict(src["jobs"][0])
    for k in ("instance_type", "fallback_types", "image", "container", "container_setup"):
        if k not in j and k in src["defaults"]:
            j[k] = src["defaults"][k]
    anchor = "test \"$(git -C \"$W/TestCases\" rev-parse HEAD)\" = 4d2b3728e93f657199c9eec1919c4a752e1159cb"
    lines = j["command"].split("\n")
    if anchor not in lines:
        raise SystemExit("шаг 0: в команде нет сверки коммита TestCases — файл эталона изменился")
    i = lines.index(anchor)
    chk = (f"( cd \"$W/TestCases\" && sha256sum -c --strict - ) < {REL}/{os.path.basename(TC_SHA)} "
           "> \"$GTU_OUT/_testcases_sha256.txt\" 2>&1")
    j["command"] = "\n".join(lines[:i + 1] + [chk] + lines[i + 1:])
    j["name"] = "su2-v3-etalon0"
    j["fallback_types"] = []
    return j


def tc_sha_lines() -> list:
    lines = [ln.strip() for ln in open(TC_SHA, encoding="utf-8") if ln.strip()]
    for ln in lines:
        h, path = ln.split(None, 1)
        if len(h) != 64 or not path.startswith("turbomachinery/"):
            raise SystemExit(f"{TC_SHA}: строка {ln!r}")
    return lines


def v2_timing() -> dict:
    """C (мкс на узел и процесс) расчётов v2 на bl, c7a.16xlarge, дошедших до >= 4000 итераций."""
    if not os.path.isfile(V2_RESULTS):
        return {}
    d = json.load(open(V2_RESULTS, encoding="utf-8"))
    out = {}
    for w, n in NODES.items():
        xs = sorted(r["seconds_total"] / r["iters_total"] * NP / n * 1e6 for r in d["rows"]
                    if r["wheel"] == w and r["levels"]["mesh"] == "bl" and (r.get("iters_total") or 0) >= 4000
                    and r.get("itype") == "c7a.16xlarge" and r["levels"]["turb"] != "euler_sst")
        out[w] = {"runs": len(xs), "C_us_min": round(xs[0], 2) if xs else None,
                  "C_us_max": round(xs[-1], 2) if xs else None}
    return out


def ledger_stats(path: str = LEDGER, since: str = LEDGER_SINCE, itype: str = ITYPE,
                 until: str | None = LEDGER_UNTIL) -> dict:
    """Журнал раннера за окно [since, until) (UTC; until None — до конца журнала) по регионам: цены спота itype при запуске (launch.spot_usd_h, рынок spot),
    последняя цена по зоне, MaxPrice раннера (max_usd_h), квота спота (событие quotas) и частота потерь спота —
    машины всех типов и задач окна (launch -> end, t_end поправлен end_fix). Потери на машино-час — две оценки:
    lo — закрытые сверкой машины в знаменателе (время до сверки, потерь среди них не считаем), hi — без них."""
    def ts(x):
        return datetime.datetime.fromisoformat(x).replace(tzinfo=datetime.timezone.utc).timestamp()
    t0, t1 = ts(since), (ts(until) if until else float("inf"))
    launch, end, fix, quotas = {}, {}, {}, {}
    if not os.path.isfile(path):
        return {}
    for ln in open(path, encoding="utf-8"):
        try:
            d = json.loads(ln)
        except ValueError:
            continue
        if not isinstance(d, dict) or not t0 <= float(d.get("ts", 0)) < t1:
            continue
        ev, iid = d.get("ev"), d.get("iid")
        if ev == "launch" and iid:
            launch[iid] = d
        elif ev == "end" and iid:
            end[iid] = d
        elif ev == "end_fix" and iid:
            fix[iid] = d
        elif ev == "quotas":
            for q in d.get("quotas") or []:
                if len(q) >= 3 and q[1] == "spot":
                    quotas[q[0]] = int(q[2])
    reg = {}
    for iid, la in sorted(launch.items(), key=lambda kv: kv[1]["ts"]):
        region = la.get("region") or (la.get("az") or "")[:-1]
        r = reg.setdefault(region, {"prices": [], "max": [], "zones": {}, "h_all": 0.0, "h_closed": 0.0,
                                    "machines": 0, "lost": 0, "reconciled": 0})
        spot = (la.get("market") or "spot") == "spot"
        if la.get("itype") == itype and spot and la.get("spot_usd_h"):
            r["prices"].append(float(la["spot_usd_h"]))
            r["zones"][la.get("az")] = float(la["spot_usd_h"])
            if la.get("max_usd_h"):
                r["max"].append(float(la["max_usd_h"]))
        e = end.get(iid)
        if not spot or e is None:
            continue
        t_end = (fix.get(iid) or e).get("t_end") or e.get("ts")
        h = max(0.0, (float(t_end) - float(la.get("t_launch", la["ts"]))) / 3600)
        r["machines"] += 1
        r["h_all"] += h
        if e.get("outcome") == "reconciled":
            r["reconciled"] += 1
        else:
            r["h_closed"] += h
        if e.get("outcome") == "lost":
            r["lost"] += 1
    out = {}
    for region, r in sorted(reg.items()):
        pr = sorted(r["prices"])
        lo = r["lost"] / r["h_all"] if r["h_all"] else None
        hi = r["lost"] / r["h_closed"] if r["h_closed"] else None
        out[region] = {
            "spot_usd_h": {"n": len(pr), "min": pr[0] if pr else None,
                           "median": round(statistics.median(pr), 4) if pr else None, "max": pr[-1] if pr else None},
            "last_by_zone": r["zones"], "max_usd_h": [min(r["max"]), max(r["max"])] if r["max"] else None,
            "quota_spot_vcpu": quotas.get(region), "spot_machines": r["machines"], "spot_lost": r["lost"],
            "spot_reconciled": r["reconciled"], "spot_machine_h": round(r["h_all"], 1),
            "lost_per_machine_h": [round(lo, 3) if lo is not None else None, round(hi, 3) if hi is not None else None]}
    return out


def expected_with_losses(t_h: float, lam: float, retries: int = RETRIES) -> dict:
    """Ожидаемое машинное время задачи длиной t_h при потерях спота с частотой lam (пуассоновский поток) и retries
    повторах с начала: попытка длится min(t, T), E = (1 - e^(-lam T)) / lam; попыток в среднем
    (1 - p^(R+1)) / (1 - p), p = 1 - e^(-lam T); провал всех R + 1 попыток — p^(R+1)."""
    if lam <= 0:
        return {"hours": t_h, "p_loss": 0.0, "p_fail_all": 0.0}
    p = 1 - math.exp(-lam * t_h)
    per_attempt = (1 - math.exp(-lam * t_h)) / lam
    n_att = (1 - p ** (retries + 1)) / (1 - p) if p < 1 else retries + 1
    return {"hours": per_attempt * n_att, "p_loss": p, "p_fail_all": p ** (retries + 1)}


def estimate(packs: list, etalon: dict, etalon_est: dict, ledger: dict | None = None) -> dict:
    ledger = ledger if ledger is not None else ledger_stats()
    region = LAUNCH_REGIONS[0]
    lg = ledger.get(region) or {}
    price = (lg.get("spot_usd_h") or {}).get("median")
    price_src = (f"медиана спота {ITYPE} в {region} по журналу раннера {LEDGER_SINCE} – {LEDGER_UNTIL} "
                 f"(n {lg['spot_usd_h']['n']}, {lg['spot_usd_h']['min']}–{lg['spot_usd_h']['max']})") if price else None
    if not price:
        price, price_src = M.PRICE_EXPECTED, "допущение make_jobs_su2_kv3.PRICE_EXPECTED (в журнале нет цен региона)"
    p_upper = max((v.get("max_usd_h") or [0, 0])[1] for v in ledger.values()) if ledger else 0
    up_src = f"наибольший MaxPrice раннера (max_usd_h) в журнале {LEDGER_SINCE} – {LEDGER_UNTIL}, все регионы"
    if not p_upper:
        p_upper, up_src = M.PRICE_UPPER, "make_jobs_su2_kv3.PRICE_UPPER (в журнале нет max_usd_h)"
    lam = (lg.get("lost_per_machine_h") or [None, None])[1] or 0.0
    usd_h = price + M.IPV4_USD_H + DISK_GB * M.DISK_USD_GB_H
    v3 = [p for p in packs if p["kind"] == "v3"]
    s1 = [p for p in packs if p["kind"] != "v3"]          # шаг 1 (и шаг 3, если собран)

    def mh(ps, i):
        return sum(p["machine_min_expected"][i] for p in ps) / 60
    et_min = (145.0, 175.0)          # оценка эталона: ~145 мин (jobs_aws_su2_etalon0.json, estimate.minutes_expected)
    out_gb = 0.0
    for p in packs:   # на расчёт: истории, журналы ~10 МБ + итоговый ужатый рестарт (13 полей по 8 байт на узел)
        out_gb += len(p["runs"]) * (0.01 + p["nodes"] * 13 * 8 / 1e9)
    one = sum((p_upper + DISK_GB * M.DISK_USD_GB_H + M.IPV4_USD_H) * (p["max_min"] + 10) / 60 for p in packs)
    one += (p_upper + 40 * M.DISK_USD_GB_H + M.IPV4_USD_H) * (etalon["max_min"] + 10) / 60
    tot = [mh(v3, 0) + mh(s1, 0) + et_min[0] / 60, mh(v3, 1) + mh(s1, 1) + et_min[1] / 60]
    durs_h = [p["machine_min_expected"][1] / 60 for p in packs] + [et_min[1] / 60]
    losses = [expected_with_losses(t, lam) for t in durs_h]
    tot_loss = sum(x["hours"] for x in losses)
    quota = lg.get("quota_spot_vcpu") or 448
    slots = max(1, quota // 64)
    storage = out_gb * (M.S3_USD_GB_MONTH + M.EGRESS_USD_GB)
    et_usd = [round(et_min[0] / 60 * usd_h, 1), round(et_min[1] / 60 * usd_h, 1)]
    return {
        "jobs": len(packs) + 1, "instance_type": f"{ITYPE}, без запасного (D7)",
        "launch": {"regions": list(LAUNCH_REGIONS), "retries": RETRIES,
                   "flags": f"--regions {','.join(LAUNCH_REGIONS)} --retries {RETRIES}", "why": "D30"},
        "runs": {"v3": sum(len(p["runs"]) for p in v3), "step1": sum(len(p["runs"]) for p in s1
                                                                       if p["kind"] == "step1"),
                 "step3": sum(len(p["runs"]) for p in s1 if p["kind"] == "step3")},
        "machine_hours": {"v3": [round(mh(v3, 0), 1), round(mh(v3, 1), 1)],
                          "step1_step3": [round(mh(s1, 0), 1), round(mh(s1, 1), 1)],
                          "step0": [round(et_min[0] / 60, 1), round(et_min[1] / 60, 1)],
                          "total": [round(tot[0], 1), round(tot[1], 1)],
                          "total_with_spot_losses": round(tot_loss, 1)},
        "usd_expected": {"v3": [round(mh(v3, 0) * usd_h, 1), round(mh(v3, 1) * usd_h, 1)],
                         "total": [round(tot[0] * usd_h + storage, 1), round(tot[1] * usd_h + storage, 1)],
                         "total_with_spot_losses": round(tot_loss * usd_h + storage, 1),
                         "rate_usd_h": round(usd_h, 4), "spot_price_usd_h": price, "spot_price_source": price_src},
        "spot_losses": {"region": region, "lost_per_machine_h": lam,
                        "rule": "верхняя оценка частоты потерь региона (ledger_stats, hi); expected_with_losses",
                        "p_loss_per_job": [round(min(x["p_loss"] for x in losses), 3),
                                           round(max(x["p_loss"] for x in losses), 3)],
                        "p_fail_all_attempts_max": round(max(x["p_fail_all"] for x in losses), 4)},
        "upper_bound_usd": round(one, 1),
        "upper_bound_usd_all_retries": round(one * (RETRIES + 1), 1),
        "upper_bound_rule": (f"раннер: (MaxPrice {p_upper} + диск + IPv4) x (max_min + 10)/60 на машину — {up_src}; "
                             f"all_retries — все {RETRIES + 1} попытки каждой задачи до сторожа"),
        "wall_clock_h": {f"quota{slots}_{region}": round(MF.lpt_makespan([d * 60 for d in durs_h], slots) / 60, 1),
                         "rule": f"LPT по верхнему времени задач на {slots} машинах (квота спота {quota} vCPU / 64), "
                                 "без потерь"},
        "outputs_gb_estimate": round(out_gb, 2),
        "time_model": {"run": "t итерации = C x узлы / np; часть — по самому малому np (7); расчёт = потолок итераций "
                              "(останов по NaN — раньше) + запуски шагов x (10 с + 1,7e-5 с x узлы)",
                       "C_expected_us": [C_EXPECTED_LO, C_EXPECTED_HI], "C_sizing_us": C_SIZING,
                       "v2_c7a_bl_at_cap": v2_timing(), "nodes": NODES, "mesh_min": MESH_MIN,
                       "machine": "загрузка 3 + контейнер и сборка SU2 12 + сетка (kv3 4, core130 3) + расчёты "
                                  "(параллельно) + агрегаты 6 + сбор 3 мин"},
        "step0_note": (f"шаг 0 — одна машина {et_min[0]:.0f}–{et_min[1]:.0f} мин x {usd_h:.3f} долл./ч ~ "
                       f"{et_usd[0]}–{et_usd[1]} долл. (в jobs_aws_su2_etalon0.json — допущение цены us-east-1: "
                       f"«{etalon_est.get('usd', '')}»; здесь — по журналу)"),
        "ledger": {"path": os.path.relpath(LEDGER, os.path.join(HERE, "..", "..", "..", "..")), "since": LEDGER_SINCE,
                   "until": LEDGER_UNTIL, "itype": ITYPE, "regions": ledger},
        "per_pack": [{"job": p["job"], "kind": p["kind"], "nodes": p["nodes"], "runs": len(p["runs"]),
                      "np_min": p.get("np_min"), "iter_cap": p["iter_cap"], "run_min_expected": p["run_min_expected"],
                      "time_limit_s": p["time_limit_s"], "machine_min_expected": p["machine_min_expected"],
                      "max_min": p["max_min"]} for p in packs],
    }


def plan_check(path: str, est: dict) -> dict:
    """runner.py plan по файлу (без AWS) с флагами запуска D30: --regions eu-north-1 --retries 3; цены и квота — из
    журнала (медиана региона, последние цены зон, квота спота); журнал проверок plan — во временную папку."""
    lg = est["ledger"]["regions"].get(LAUNCH_REGIONS[0]) or {}
    zones = ",".join(f"{z}={v}" for z, v in sorted((lg.get("last_by_zone") or {}).items()) if z)
    args = ["plan", os.path.relpath(path, M.REPO), "--assume-price", str(est["usd_expected"]["spot_price_usd_h"]),
            "--regions", ",".join(LAUNCH_REGIONS), "--retries", str(RETRIES), "--branch", M.BRANCH]
    if zones:
        args += ["--assume-zone-prices", zones]
    # без AWS квоты соседнего региона нет (runner.QUOTA_FALLBACK = 0) — допущение плана: квота спота из журнала
    # (событие quotas); в живом запуске раннер берёт её из service-quotas, флаг не нужен
    args += ["--vcpu-quota-per-region", f"{LAUNCH_REGIONS[0]}={lg.get('quota_spot_vcpu') or 448}"]
    out = tempfile.mkdtemp(prefix="gtu_plan_")
    r = subprocess.run([sys.executable, M.RUNNER] + args + ["--out", out], capture_output=True, text=True, cwd=M.REPO,
                       timeout=300)
    shutil.rmtree(out, ignore_errors=True)
    keep = [ln for ln in r.stdout.splitlines() if ln.startswith(("[задача]", "[бюджет]", "[зоны]", "[план]", "[очередь]",
                                                                  "[регион"))]
    ud = [ln.strip().rstrip(",") for ln in r.stdout.splitlines() if '"UserData"' in ln]
    return {"command": " ".join(["python3", os.path.relpath(M.RUNNER, M.REPO)] + args), "exit_code": r.returncode,
            "lines": keep, "userdata_sizes": ud, "stderr": r.stderr.strip()[-2000:]}


S3_AGGREGATES = [
    "fact_record.json прогона v2 20261203T190458Z-379b: mesh.md5 и NPOIN у r1 и r2 16 несовпавших пар kv3 blwf; "
    "field_before_nan.{bad, T_min_K, T_max_K, M_abs_max, rho_max_over_median} — 58 расхождений; field.* — c09 и c40, "
    "оба колеса",
    "sweep_summary.json: 34 stuck — steps[-1].gate.reasons и metrics.{sign_ok, imbalance_mean, m_in_change, "
    "rms_rho_slope_per_100, avg_cfl, max_cfl, linsol_iter}; 58 расхождений — divergence.{residual_growth_last10, "
    "avg_cfl_last, max_cfl_last, linsol_iter_last, m_in_last, m_out_last, p_out_at_stop, omega_at_stop_rad_s}; "
    "rho_first — c09 и c40",
    "итоговые рестарты c09 и c40: есть ли, имя, размер, путь S3 (от этого зависит шаг 1б)",
    "history_*.csv c09 и c40, r1, оба колеса: rms[Rho] — нулевая строка, максимум и его итерация, первая строка base, "
    "последняя строка; наклон rms[Rho] за последние 1000 итераций; min и max за последние 500 строк Avg_Massflow(inlet), "
    "Avg_Massflow(outlet), PRTT, TotTotEff, Avg CFL, LinSolRes, LinSolResTurb (у SA и SST — log10 невязки линейного "
    "решателя турбулентности, CFlowOutput.cpp:1224–1225, 1288–1289)",
    "su2_*.log RANS-шагов blwf: число строк и первая итерация «Warning: T_Wall < 0», «(y+) did not converge in N "
    "points», «y+ < 5 in N points»",
    "su2_*.log первого шага, по одному на сетку: «Matched N points… max distance», число «Bad match»; min и max "
    "Orthogonality Angle, CV Face Area Aspect Ratio, CV Sub-Volume Ratio",
    "все 24 задачи v2: env.txt и строки «cpu-arch» / «-march» в _su2_build.log",
    "TURBOMACHINERY в v2 не сохранялась (char_points.KEEP_PATTERNS — без неё): не запрашивать; в v3 — у шага base "
    "(sweep_ramp.keep_step_files, turbo): spanwise_division_inflow и _outflow (без «_0.dat» при одной зоне, "
    "CPhysicalGeometry.cpp:5750, 5752), {inflow,outflow}_spanwise_{kinematic,thermodynamic}_values.dat "
    "(CFlowCompOutput.cpp:655, 699, 744, 808) — узлов на сечение, радиусы, Normal и Tangential Mach",
]


def criteria_doc() -> dict:
    c = C3.CRIT
    return {
        "per_run_v3": [
            "нет NaN; нефизичных узлов <= 0,1 % (field_check итогового рестарта); π и η физичны (sweep_ramp.physical)",
            f"rms[Rho] упала >= {c['drop_min_orders']:g} порядков от опорной строки базы (первая строка шага base; у "
            f"базы со сменой нагрузки — первая строка после рампы давления, criteria_v3.base_ref_shift); наклон за "
            f"последние {c['slope_window']} итераций <= +{c['slope_max']:g} порядка на 100 итераций (допуск на шум "
            "полки, D34); в запись — падение от нулевой строки, от максимума и от первой строки base",
            f"дисбаланс расхода <= {c['imb_tol']:.1%} в среднем за {c['imb_window']} итераций, течение на выходе прямое",
            f"за последние {c['stab_window']} итераций размах η_tt <= 0,1 п. п., π_tt и расхода на входе <= 0,1 %",
            f">= {c['drop_skill_orders']:g} порядков — отдельно converged_skill"],
        "repeat": ("одинаковый np и тип машины — история побитно (без столбцов времени); разный np (возмущённый повтор, "
                   "D25) или тип — тот же вердикт, π и η в 0,1 % (оба без установившегося течения — по вердикту)"),
        "success": "все критерии у обоих повторов + повтор совпал (factorial_su2.merge, version 3)",
        "compare_levels": ("эффекты уровней — по откликам с худшим значением у разошедшихся (*_w, D29) и по абсолютному "
                           "log10 rms[Rho] на смещениях базы (rho_abs_*, D28), рядом n_none и base_iters"),
        "v2_annotation": "вердикты v2 — пометкой по правилам v3 (criteria_v3.py revise-v2), без перезаписи итога v2",
        "thresholds": c,
    }


def build(design_path: str = OUT_DESIGN, step3: str | None = None) -> dict:
    combos = build_combos()
    s1 = step1_combos()
    packs = build_packs(combos, s1)
    s3 = step3_combos(step3, combos) if step3 else {}
    s3p = step3_packs(s3, len(packs)) if s3 else []
    rep = check_repeats(packs)
    if not rep["ok"]:
        raise SystemExit(f"повторы в одной части: {rep}")
    run = {"iter_cap": ITER_CAP, "iter_cap_step1": ITER_CAP_STEP1, "np": NP, "light_load": FS.LIGHT_LOAD,
           "base_load": FS.BASE_LOAD, "final_hold_iter": 400, "final_hold_max": 40}
    design = {
        "_comment": ("План стратегии SU2 v3 (factorial_su2.py читает его на машине; version 3). Сгенерировано "
                     "make_jobs_su2_v3.py; правки — в нём и в factorial_su2.FACTORS_V3. c01–c18 — L18, pred — "
                     "предсказанное, v2c40 — контроль v2, s1_* — шаг 1 (постановка Jones)."),
        "version": 3,
        "fixed": FS.V3_FIXED,
        "factors": [{"key": f["key"], "title": f["title"],
                     "levels": [{k: v for k, v in lv.items() if k in ("id", "title", "set", "muscl", "turb")}
                                for lv in f["levels"]]} for f in FS.FACTORS_V3],
        "array": {"name": "L18 (2^1 x 3^7)", "rows": L18, "columns_0based": COLUMNS,
                  "free_columns_0based": FREE_COLUMNS},
        "design_quality": design_quality(L18),
        "combos": dict(combos, **s1, **s3), "oa_combos": [c for c in sorted(combos) if combos[c]["source"] == "oa"],
        "extra_combos": ["pred", "v2c40"], "step1_combos": sorted(s1), "step3_combos": sorted(s3),
        "run": run, "wheels": {k: v["about"] for k, v in FS.WHEELS.items()},
        "packs": [{k: p[k] for k in ("pack", "job", "kind", "wheel", "mesh", "part", "np", "nodes", "iter_cap",
                                     "time_limit_s", "max_min", "runs")} for p in packs + s3p],
        "repeat_layout": rep,
        "gated": {
            "step1b": {"condition": "на S3 есть итоговые рестарты c09 и c40 прогона v2 20261203T190458Z-379b",
                       "variants": ["контроль", "VENKATAKRISHNAN_WANG 0,05",
                                    "LIMITER_ITER= 50 (от начала рестарта: итерации рестарта считаются с нуля, "
                                    "SU2_CFD/src/iteration/CFluidIteration.cpp:436–437; ограничитель "
                                    "пересчитывается, пока InnerIter <= LIMITER_ITER, CEulerSolver.cpp:1702)",
                                    "равномерная релаксация 0,3"], "iter_cap": 15000, "machines": 2,
                       "status": "задач нет: рестарты, вероятно, удалены (D16)"},
            "step3": {"condition": "сочетание выполнило критерии v3 на обоих колёсах в обоих повторах",
                      "variants": {k: v["title"] for k, v in FS.STEP3_VARIANTS.items()},
                      "variants_first_order_winner": {k: v["title"] for k, v in FS.STEP3_MUSCL_ON.items()},
                      "unsupported": dict(FS.STEP3_UNSUPPORTED),
                      "blwf_patched": "blwf на исправленном SU2 (CNSSolver.cpp:867 — вычесть GridVel) — нужна отдельная "
                                      "сборка, здесь не делалась",
                      "how": "python make_jobs_su2_v3.py --step3 <сочетание>"}},
        "decisions": DECISIONS,
        "criteria": criteria_doc(),
    }
    with open(design_path, "w", encoding="utf-8") as f:
        json.dump(design, f, ensure_ascii=False, indent=1)
        f.write("\n")
    sha = FS.design_sha(design_path)
    design_rel = f"{REL}/{os.path.basename(design_path)}"
    all_packs = design["packs"]
    order = sorted(all_packs, key=lambda p: -p["max_min"])
    jobs = [etalon_job()] + [{"name": p["job"], "command": command(p, sha, design_rel), "max_min": p["max_min"],
                              "disk_gb": DISK_GB, "fallback_types": []} for p in order]
    et_src = json.load(open(ETALON_JOBS, encoding="utf-8"))
    est = estimate(packs + s3p, jobs[0], et_src.get("estimate", {}))
    tc_sha_lines()
    return {
        "_comment": ("Стратегия SU2 v3 (KV-3 ступень 1, core130): шаг 0 — эталоны, шаг 1 — постановка Jones на нашей "
                     "сетке, перебор v3 — L18 + 2 сочетания x 2 колеса x 2 повтора = 80 расчётов в 10 частях. Только "
                     "c7a.16xlarge. Шаг 0 входит в этот файл (задача su2-v3-etalon0) — jobs_aws_su2_etalon0.json "
                     "отдельно не запускать. Флаги запуска (D30): --regions eu-north-1 --retries 3. Раннер берёт "
                     "только defaults и jobs; остальное — для сессии. Код — ветка "
                     f"{M.BRANCH}; запуск — после того, как в ветке будут файлы requires_in_branch (sha256 плана — в "
                     "команде). Сгенерировано make_jobs_su2_v3.py; правки — в нём."),
        "defaults": {"instance_type": "c7a.16xlarge", "fallback_types": [], "image": "al2023",
                     "container": M.CONTAINER, "container_setup": M.CONTAINER_SETUP},
        "jobs": jobs,
        "requires_in_branch": [f"{REL}/{x}" for x in ("factorial_su2.py", os.path.basename(design_path),
                                                       "sweep_ramp.py", "run_case.py", "criteria_v3.py",
                                                       "impeller_passage.cfg.tpl", "etalon_step0.py",
                                                       os.path.basename(TC_SHA), "install_su2.sh",
                                                       "char_points.py")]
        + ["routes/gtu/platform/geom/bl_inflate.py", "routes/gtu/platform/geom/bl_build.py",
           "routes/gtu/platform/geom/impeller.py", "routes/gtu/frame3/frame3_geom.py",
           "routes/gtu/frame3/frame3_point_results.json", "routes/gtu/gtu_explore.py",
           "routes/gtu/gtu_explore_results.json", "routes/gtu/platform/docker/requirements.txt"],
        "design": {"file": design_rel, "sha256": sha, "quality": design["design_quality"],
                   "combos": [{"combo": c, "source": v["source"], "builder": v["builder"], **v["levels"]}
                              for c, v in design["combos"].items()]},
        "decisions": DECISIONS,
        "success_criteria": criteria_doc(),
        "outputs_per_job": ("$GTU_OUT: env.txt (+ md5 SU2_CFD, тип машины, процессор, ядро OpenBLAS), env_pack.json, "
                            "pack.out, pack_summary.json, mesh.log, mesh/ (mesh_info.json с md5), <расчёт>.out; "
                            "<расчёт>/: fact_record.json (критерии sweep и v3, поле, агрегаты поля, окружение, md5 "
                            "сетки, отпечатки истории), sweep_summary.json, strategy.json, final_restart.dat (ужатый), "
                            "<NN_шаг[_hK]>/ (history_*.csv, su2_*.log, case_*.cfg, run_summary.json, "
                            "restart_before_nan.dat при NaN — ужатый)"),
        "merge": {"commands": [f"python3 {REL}/factorial_su2.py merge --in routes/gtu/platform/aws/runs/<run_id> "
                               f"--design {design_rel} --out <scratchpad>/su2_factorial_v3_<run_id>.json --run-id <run_id>",
                               *[f"python3 {REL}/criteria_v3.py etalon --log routes/gtu/platform/aws/runs/<run_id>/"
                                 f"su2-v3-etalon0/logs/scratch_jones_native_r{k}.log.gz --hist "
                                 f"routes/gtu/platform/aws/runs/<run_id>/su2-v3-etalon0/logs/"
                                 f"scratch_jones_native_r{k}__<history>.csv.gz --case jones --base-iter 500"
                                 for k in (1, 2)]],
                  "then": "успех на обоих колёсах в обоих повторах -> make_jobs_su2_v3.py --step3 <сочетание>"},
        "s3_aggregates_v2_to_request": S3_AGGREGATES,
        "estimate": est,
    }


def step3_packs(s3: dict, start: int) -> list:
    mj = {"d1": {"C1": 150.0, "T1": 300.0, "PR": 4.0}}
    out = []
    stub = {"version": 3, "run": {"iter_cap": ITER_CAP}, "combos": s3}
    for wheel in ("kv3_stage1", "core130"):
        for mesh in ("bl", "bl_y1"):
            cs = [c for c in sorted(s3) if (s3[c]["variant"] == "mesh_y1") == (mesh == "bl_y1")]
            runs = [{"combo": c, "rep": r, "np": NP if r == 1 else NP_PERTURBED} for c in cs for r in (1, 2)]
            if not runs:
                continue
            strats = [FS.build_combo_strategy(stub, r["combo"], mj) for r in runs]
            nodes = NODES[wheel] * (2 if mesh == "bl_y1" else 1)     # оценка: 27 слоёв вместо 15
            p = {"pack": start + len(out), "kind": "step3", "wheel": wheel, "mesh": mesh, "part": 0, "np": NP,
                 "nodes": nodes, "iter_cap": ITER_CAP, "runs": runs,
                 "job": f"su2-v3-step3-{FS.WHEELS[wheel]['short']}-{mesh.replace('_', '')}"}
            p.update(pack_times(wheel, ITER_CAP, strats, [r["np"] for r in runs], nodes=nodes))
            check_procs(p)
            out.append(p)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-plan", action="store_true")
    ap.add_argument("--step3", default=None, metavar="COMBO")
    a = ap.parse_args(argv)
    doc = build(step3=a.step3)
    with open(OUT_JOBS, "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, indent=1)
        f.write("\n")
    if not a.no_plan:
        doc["plan_check"] = plan_check(OUT_JOBS, doc["estimate"])
        with open(OUT_JOBS, "w", encoding="utf-8") as f:
            json.dump(doc, f, ensure_ascii=False, indent=1)
            f.write("\n")
    e = doc["estimate"]
    print(f"{os.path.basename(OUT_JOBS)}: задач {e['jobs']}, расчётов {e['runs']}, машино-часов {e['machine_hours']}, "
          f"ожидается {e['usd_expected']['total']} долл. (v3 {e['usd_expected']['v3']}), верхняя граница "
          f"{e['upper_bound_usd']} долл. (все попытки {e['upper_bound_usd_all_retries']}), с потерями спота "
          f"{e['usd_expected']['total_with_spot_losses']} долл., стена {e['wall_clock_h']}"
          + (f"; plan: код {doc['plan_check']['exit_code']}" if "plan_check" in doc else ""))
    for p in e["per_pack"]:
        print(f"  {p['job']}: узлов {p['nodes']}, расчёт {p['run_min_expected']} мин, машина {p['machine_min_expected']} "
              f"мин, срок {p['time_limit_s']} с, сторож {p['max_min']} мин")
    return 0 if doc.get("plan_check", {}).get("exit_code", 0) == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
