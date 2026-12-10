#!/usr/bin/env python3
"""Разбор пробы 3 калибровки v3 Sandia D (README камеры, «Калибровка v3», «Проба 3»; пакет jobs_calib_v3_probe3.json,
make_jobs_l123.py --only calib_v3_probe3): вердикт «срыв» каждого варианта R0-R10 без R6 (записан до прогона, разбор A
пробы 2; R6 - в пробу 4), строгие ворота G1-G7 пробы 2 рядом, причина окончания счёта, счёт по воротам и правило
волны A пробы 3 (wave_a_rule3).

Разбор журнала - функции sandiaD_probe_digest.py (проба 2; её вывод не меняется - test_probe2_digest_output_unchanged
против замороженной копии calib_aws/20261207T032543Z-6ec0/sandiaD_probe_digest_8fd6da0.py).
Отличия пробы 3:
- начало счёта с химией - times.chemistry_from из _variant.json варианта (холодный старт: --cold, не 5000);
- переходный участок - от него: отображённый старт - 10 итераций (как 5001-5010 пробы 2); холодный старт - 300 итераций
  воспламенения (alphaTemp 0,05 позволяет около 90 K за итерацию - оценка) для строгих ворот;
- признаки срыва (числовые): K1 FOAM FATAL или printStack (в том числе в фазе без химии, log.reactingFoam.cold) - на любой
  итерации; K6 Tmax ≥ 2999 K или nan - после первых 10; K3 bounding k|epsilon, K4 невязка p первого корректора > 0,5,
  K5 Flow min < 1e-7 с - после первых 10, у холодного старта - после 300 итераций воспламенения (раньше - ignition_marks,
  не срыв). K2 - код выхода 30 или 31 в фазе счёта (cold, hot, reconstruct) при n_hot > 0 - признак окончания, а не
  расхождения: один K2 даёт TERMINATED (с причиной окончания), а не COLLAPSE;
- вердикт: SETUP - нет _status.json, код постановки (2, 10, 21-28) или код 30/31 вне фазы счёта (decompose, chemcheck -
  проверка словаря химии до счёта); COLLAPSE - есть числовой признак (K1, K3-K6); NO_HOT - код 33 или нет итераций с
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

  python3 sandiaD_probe3_digest.py --run-dir <каталог пробы> [--out <probe3_results.json>]
  python3 sandiaD_probe3_digest.py --probe-locations    # точки flameProbes для controlDict (calib_sandiaD.sh)
Коды: 0 - записано; 2 - ключи; 3 - нет кейсов пробы (SandiaD3_*_r<число>).
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import sys
from collections import Counter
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
]
NUMERIC = tuple(x["id"] for x in COLLAPSE if x["numeric"])
IGNITION_DEFER = ("K3", "K4", "K5")    # холодный старт: эти - после EXCL['cold'], раньше - ignition_marks (не срыв)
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
                           "пламени): PASS - без числового признака срыва ≥ 600 итераций с химией (300 воспламенения + "
                           "300); COLLAPSE - числовой признак; SHORT - меньше 600; скорость фронта - станции flameProbes, "
                           "с/итерацию - rate_profile (по 500 итераций) - для полного холодного старта пробы 4")
VERDICTS = dict(COLLAPSE="числовой признак срыва K1, K3-K6 (итерация, признак)",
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
                      "подтверждённом _variant.json; иначе варианты горячего старта (R2-R5, R8-R10) не ранжируются, "
                      "холодный (R1) и Pope (R7) читаются")

# Варианты: id, хвост --tag, машина, изменение против P1 c5d5 (одно), ключи цепочки сверх общих, np, итераций с химией,
# запись, хранить, итераций без химии (холодный старт), вид старта, что проверяет, заявленное (requested) сверх базы.
BASE_EXPECT = dict(turb="kEpsilon", C1=1.52, mesh="m3g", chem="tdac", edc="v2005", init="fdab", max_dt=3e-4,
                   isat_tau_width_s=None, hot_chemistry="on", diag=True, coflow="tnf", pilot="tud")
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
    dict(id="R2", tag="r2", machine="A", change="Q1 + Q2 + Q3 вместе: --max-dt 1e-4 --mesh m2p --isat-tau-width 6e-6 "
         "(правило 4 пробы 2; три изменения - итог не делится между ними)", args="--max-dt 1e-4 --isat-tau-width 6e-6",
         mesh="m2p", np=20, hot=450, write=50, keep=3, cold=None, start="mapped",
         why="записано правилом 4 пробы 2 до прогона; дожил - проба 4 делит m2p и --max-dt 1e-4 без окна ISAT (правило 5): "
             "волна A с окном ISAT не по карману (оценка)",
         exp=dict(mesh="m2p", max_dt=1e-4, isat_tau_width_s=6e-6)),
    dict(id="R3", tag="r3", machine="A", change="--mesh m3t (m3g без хвоста z > 0,4987 м: рядов 294, всё внутри fdab; "
         "выход на 498,694 мм вместо 650)", args="", mesh="m3t", np=12, hot=900, write=50, keep=3, cold=None,
         start="mapped",
         why="H2: шов дальнего поля - ряды 294-319 m3g после mapFields остаются со значениями 0.orig; m3t меняет и место "
             "выхода (inletOutlet на 498,694 мм, в горячем факеле), и снимает крупные ячейки дальнего поля - итог: «шов "
             "или выход/дальнее поле»", exp=dict(mesh="m3t")),
    dict(id="R4", tag="r4", machine="A", change="--pilot bulk (пилот 11,4 м/с, I 6,28 % - как v2; A11)",
         args="", pilot="bulk", np=12, hot=600, write=50, keep=3, cold=None, start="mapped",
         why="H1 (часть): профиль пилота TUD против отображённого канала пилота fdab (k в 4-20 раз меньше); np 12, как у "
             "P1 и R0 - одно изменение", exp=dict(pilot="bulk")),
    dict(id="R5", tag="r5", machine="B", change="--coflow v2 (I 4,71 %, L 19,7 мм; отказ от T2; A10)",
         args="", coflow="v2", np=12, hot=600, write=50, keep=3, cold=None, start="mapped",
         why="H6: турбулентность спутного потока T2 (νt спутного в ~19 раз меньше - оценка); np 12, как у P1; на машине B "
             "(на A рядом с R0, R2-R4 ещё 12 ядер нет); Q0 повторил P1 c5d5 другой машины до итерации - машины сравнимы",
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


def read_log(case: Path, base: str):
    for name in (base + ".gz", base):
        p = case / name
        if p.exists():
            op = gzip.open if name.endswith(".gz") else open
            with op(p, "rt", errors="replace") as fh:
                return [ln.rstrip("\n") for ln in fh], name
    return [], None


def collapse_marks(P: dict, t0: int, start: str = "mapped") -> tuple[list[dict], list[dict]]:
    """признаки срыва K1, K3-K6 -> (marks, ignition_marks). K1 - на любой итерации; K3-K6 - после t0 + EXCL['collapse'];
    холодный старт: K3-K5 - после t0 + EXCL['cold'] (воспламенение), до того - в ignition_marks (не срыв); K6 - как
    у всех"""
    k = {x["id"]: x for x in COLLAPSE}
    out, ign = [], []
    fat = P.get("fatal")
    if fat:
        out.append(dict(mark="K1", iter=fat["iter"], detail=f"{fat['kind']}"
                        f"{'' if fat['rank'] is None else ' на ранге %d' % fat['rank']}"))
    lo = t0 + EXCL["collapse"]
    lo_ign = t0 + EXCL["cold"] if start == "cold" else lo
    for n in sorted(P["iters"]):
        if n <= lo:
            continue
        r = P["iters"][n]
        cand = []
        if r["bounding"]:
            cand.append(dict(mark="K3", iter=n, detail="bounding " + ", ".join(r["bounding"])))
        p0 = r["p0"]
        if p0 is not None and (p0 != p0 or p0 > k["K4"]["max"]):
            cand.append(dict(mark="K4", iter=n, detail=f"p первого корректора {p0:g}"))
        fm = r["flow_min"]
        if fm is not None and (fm != fm or fm < k["K5"]["min"]):
            cand.append(dict(mark="K5", iter=n, detail=f"Flow min {fm:.3g} с"))
        t = r["Tmax"]
        if t is not None and (t != t or t >= k["K6"]["max"]):
            cand.append(dict(mark="K6", iter=n, detail=f"Tmax {t:g} K"))
        for m in cand:
            (ign if m["mark"] in IGNITION_DEFER and n <= lo_ign else out).append(m)
    order = {x["id"]: i for i, x in enumerate(COLLAPSE)}

    def key(v):
        return v["iter"] if v["iter"] is not None else -1, order[v["mark"]]
    return sorted(out, key=key), sorted(ign, key=key)


def termination(lines: list[str], st: dict | None, var: dict | None, P: dict, cold: dict | None = None) -> dict:
    """почему кончился счёт: end | deadline | fatal | signal | mpi_abort | setup | no_status | unknown; log_phase - журнал
    причины (hot - log.reactingFoam, cold - log.reactingFoam.cold)"""
    code = (st or {}).get("exit_code")
    run = (var or {}).get("run") or {}
    tail = lines[-200:]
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


def _declared(var: dict | None, vid: str):
    if not var:
        return None, ["нет _variant.json"]
    req = var.get("requested") or {}
    mm = []
    for k, want in EXPECT[vid].items():
        got = req.get(k)
        if isinstance(want, float) and isinstance(got, (int, float)) and not isinstance(got, bool):
            same = abs(float(got) - want) <= 1e-9 * abs(want)
        else:
            same = got == want
        if not same:
            mm.append(f"{k}: заявлено {got!r}, план {want!r}")
    return not mm, mm


def cold_summary(case: Path) -> dict | None:
    lines, name = read_log(case, "log.reactingFoam.cold")
    if not name:
        return None
    C = D.parse_log(lines, 0)
    its = C["iters"]
    p0 = [r["p0"] for r in its.values() if r["p0"] is not None]
    spi, _ = D.s_per_iter(its, t_hot0=0)
    spc, _ = D.s_per_iter(its, field="clock", t_hot0=0)
    tail = lines[-200:]
    sig = next((m for m in (RE_SIGNAL.search(ln) for ln in tail) if m), None)
    return dict(log=name, last_iter=C["last_iter"], fatal=C["fatal"],
                bounding_iters=sum(1 for r in its.values() if r["bounding"]), p0_max=max(p0) if p0 else None,
                s_per_iter_last=spi, s_per_iter_clock_last=spc,
                end=any(RE_END.match(ln) for ln in lines[-50:]),
                signal=int(next(g for g in sig.groups() if g)) if sig else None,
                mpi_abort=any(RE_MPI_ABORT.search(ln) for ln in tail))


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


def digest_case(case: Path, vid: str) -> dict:
    st = json.loads((case / "_status.json").read_text(encoding="utf-8")) if (case / "_status.json").exists() else None
    var = json.loads((case / "_variant.json").read_text(encoding="utf-8")) if (case / "_variant.json").exists() else None
    t0 = int(float(((var or {}).get("times") or {}).get("chemistry_from") or 0)) or None
    lines, logname = read_log(case, "log.reactingFoam")
    cold = cold_summary(case)
    cs = CASE[vid]["start"] == "cold"
    return evaluate(lines, logname, st, var, vid, case.name, t0, cold, read_probes(case) if cs else None,
                    final_sample(case) if cs else None)


def evaluate(lines, logname, st, var, vid, case="", t0=None, cold=None, probes=None, final=None) -> dict:
    c = CASE[vid]
    if t0 is None:                                     # нет _variant.json: начало - по плану варианта
        t0 = c["cold"] if c["start"] == "cold" else 5000
    P = D.parse_log(lines, t0)
    frozen = D.hot_chemistry(var, "Q4" if c["start"] == "frozen" else "Q0") == "off"
    ex_hi = t0 + excl(vid)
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
    marks, ign = collapse_marks(P, t0, c["start"])
    if cold and cold.get("fatal"):
        marks.insert(0, dict(mark="K1", iter=cold["fatal"]["iter"], detail="фаза без химии: " + cold["fatal"]["kind"]))
    code = (st or {}).get("exit_code")
    phase = (st or {}).get("phase")
    setup_phase = code in COLLAPSE[1]["codes"] and phase is not None and phase not in SOLVE_PHASES
    if st is not None and code in COLLAPSE[1]["codes"] and not setup_phase and n_hot > 0 \
            and not any(m["mark"] == "K1" for m in marks):
        marks.append(dict(mark="K2", iter=P["last_iter"], detail=f"_status.json: exit_code {code}, фаза {phase}"))
    numeric = [m for m in marks if m["mark"] in NUMERIC]   # K2 (numeric=False) - не срыв
    flame = flame_state(n_hot, t0, P["last_iter"], flame_arrival(probes, t0), final) if c["start"] == "cold" else None
    surv_from = flame["established_iter"] if flame else ex_hi
    surv_n = flame["after_established"] if flame else max(0, (P["last_iter"] or t0) - surv_from)
    if st is None or code in SETUP_CODES or setup_phase:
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
    term = termination(lines, st, var, P, cold)
    ok_decl, mism = _declared(var, vid)
    np_ = ((var or {}).get("requested") or {}).get("np") or c["np"]
    spi, span = D.s_per_iter(P["iters"], t_hot0=t0)
    spc, _ = D.s_per_iter(P["iters"], field="clock", t_hot0=t0)
    eq = spi * np_ / 12.0 if spi is not None else None
    run = (var or {}).get("run") or {}
    icheck = None
    if flame is not None:
        icheck = dict(verdict=("COLLAPSE" if verdict == "COLLAPSE" else verdict if verdict in ("SETUP", "NO_HOT", "TERMINATED")
                            else "PASS" if n_hot >= IGNITION_CHECK["min_iters"] else "SHORT"),
                   n_hot=n_hot, min_iters=IGNITION_CHECK["min_iters"],
                   first_numeric=numeric[0] if numeric else None, expected_verdict=c.get("expect"))
    pope = [RE_POPE3.match(ln) for ln in lines]
    pope = [m for m in pope if m]
    if verdict == "TERMINATED":
        summary = f"TERMINATED@{fm['iter']} ({term['kind']}, код {code})"
    elif fm and verdict == "COLLAPSE":
        summary = f"COLLAPSE@{fm['iter']} ({fm['mark']})"
    elif verdict == "IGNITION_ONLY":
        summary = (f"IGNITION_ONLY (n_hot {n_hot}; установление - оценка {FLAME['iters_est']['low']}-"
                   f"{FLAME['iters_est']['high']}; " + "; ".join(flame["not_established"]) + ")")
    else:
        summary = verdict + f" (n_hot {n_hot}, после участка {surv_n})"
    out = dict(case=case, log=logname, verdict=verdict, summary=summary,
               first_collapse=fm, collapse_marks=dict(Counter(m["mark"] for m in marks)),
               ignition_marks=dict(Counter(m["mark"] for m in ign)),
               first_ignition_mark=ign[0] if ign else None,
               strict=dict(verdict=strict, first_violation=first, n_violations=len(vio),
                           per_gate=dict(Counter(v["gate"] for v in vio)),
                           violations_at_first_iter=[v["gate"] for v in vio if first and v["iter"] == first["iter"]]),
               chemistry_from=t0, exclude_to=ex_hi, collapse_from=t0 + EXCL["collapse"],
               collapse_from_K3_K5=t0 + (EXCL["cold"] if c["start"] == "cold" else EXCL["collapse"]),
               survive_from=surv_from, survive_iters=surv_n, flame=flame, n_hot=n_hot,
               ignition_check=icheck,
               rate_profile=rate_profile(P["iters"], t0) if flame is not None else None,
               gated_iters=gated, last_iter=P["last_iter"], exit_code=code, np=np_,
               s_per_iter_last=spi, s_per_iter_span_iters=span, s_per_iter_clock_last=spc, s_per_iter_np12_equiv=eq,
               affordable=(eq <= D.AFFORD["max_s_per_iter_np12"]) if eq is not None else None,
               termination=term, cold_phase=cold,
               diag_at_first_collapse=D._diag_at(P["iters"], fm["iter"] if fm else None),
               diag_at_first_violation=D._diag_at(P["iters"], first["iter"] if first else None),
               hot_chemistry=("off" if frozen else "on"), declared_ok=ok_decl, declared_mismatches=mism,
               pope_lines_in_log=P["pope_lines"], pope_nan=P["pope_nan"] or any(RE_POPE_NAN.match(ln) for ln in lines),
               RASModel_in_log=P["RASModel"],
               pope_guard_lines=len(pope), pope_skipped_max=max((int(m.group(1)) for m in pope), default=None),
               pope_clipped_max=max((int(m.group(2)) for m in pope), default=None),
               pope_build_failed=any(RE_BUILD_FAIL.search(ln) for ln in lines) if c["start"] == "pope" else None,
               pope_build_error_lines=sum(1 for ln in lines if RE_BUILD_FAIL.search(ln)) if c["start"] == "pope" else None,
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
    q5 = D.q5_verdict(dict(r, fatal_iter=fc.get("iter") if fc.get("mark") == "K1" else None))
    why = list(q5["reasons"])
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
    """контроль R0 - правило Q0 пробы 2 по строгим воротам (первое нарушение 5136 ± 3, заявленное подтверждено)"""
    if r0 is None:
        return D.q0_control(None)
    s = r0["strict"]
    return D.q0_control(dict(verdict=s["verdict"], first_violation=s["first_violation"], last_iter=r0["last_iter"],
                             declared_ok=r0["declared_ok"], declared_mismatches=r0["declared_mismatches"]))


PROBE4 = ["m3g с осью конечного радиуса r0 0,02 мм (внутренний патч symmetryPlane, без вырожденных призм; H4)",
          "демпфирование LTS: PIMPLE.rDeltaTDampingCoeff 0,5 и nOuterCorrectors 2 (новые ключи с чтением обратно; H5)",
          "возврат T4 (радиация) и проба outlet lInf 0,1 м (H6)",
          "--inlet pipe: трубки топлива и пилота 100 мм учебника перед z = 0 на сетке v3 (T1)"]
PROBE4_COLD_LONGER = ("полный холодный старт: продолжение последней записи R1 (--init case:<кейс R1>, m3g, chemistry "
                      "on) до наблюдаемого установления пламени (flameProbes, FLAME) и ещё 300 итераций - длина по приходу "
                      "пламени на станции R1 (station_arrival) и ставке R1 (rate_profile), не по оценке FLAME; R1 "
                      "IGNITION_ONLY без срыва (ignition_check PASS) - первым в пробе 4")
PROBE4_R2_SPLIT = ["m2p + --max-dt 1e-4 без окна ISAT (np 12; по карману - ставка Q2 9,28 с/итерацию × Q1/Q0 1,127 - "
                   "оценка)", "m2p + --isat-tau-width 6e-6 и m3g + --max-dt 1e-4 + --isat-tau-width 6e-6 - какая пара "
                   "держит (окно ISAT не по карману для волны A: R2 - около 42 с/итерацию в пересчёте на np 12, оценка)"]
CONFIRM_NP = 12          # np P1/R0: дожившие на другом np (R1 - 44) подтверждаются на 12 до пересборки волны A


def wave_a_rule3(res: dict) -> dict:
    """правило волны A пробы 3 (первое совпадение; README, «Проба 3»). Волна A строится, только если вариант дожил
    (SURVIVED) при подтверждённом заявленном:
    1 - R1 (холодный старт, пламя установилось - наблюдаемо, flameProbes) - волна A не сразу: сначала повтор последней
        записи R1 на np 12 (≥ 300 итераций; np 44 меняет таблицы ISAT по рангам), дожил - волна A с холодного старта;
    2 - R4 (--pilot bulk) - np 12, как P1: волна A + --pilot bulk (вопрос владельцу 5); дожил на другом np (переназначение
        ядер) - сначала повтор на np 12;
    3 - R5 (--coflow v2) - так же;
    4 - R3 (m3t) - шов или место выхода/дальнее поле: волна A не строится, проба 4 - Q0 + заполнение шва на m3g (решает);
    5 - R2 (Q1 + Q2 + Q3) - волна A не строится (окно ISAT не по карману), проба 4 делит m2p и --max-dt 1e-4 без окна ISAT;
    6 - ничего: проба 4 (PROBE4; R1 IGNITION_ONLY - и R1 длиннее).
    Контроль R0 недействителен - правила 2-5 (горячий старт) не применяются; правила 1 и 6 - да."""
    ctl = r0_control(res.get("R0"))
    r1 = res.get("R1") or {}
    base = dict(r0_control_valid=ctl["valid"], r0_control_failure=ctl["failure"],
                r0_first_violation_iter=ctl["first_violation_iter"],
                survived=sorted(k for k in res if _surv(res, k)),
                r1_verdict=r1.get("verdict"), r1_flame_established=(r1.get("flame") or {}).get("established"),
                pope=(res.get("R7") or {}).get("pope", {}).get("wave_a"))
    if _surv(res, "R1"):
        c = CASE["R1"]
        est = (r1.get("flame") or {}).get("established_iter")
        return dict(base, rule=1, build_wave_a=False, variant="R1", fix_args=f"--init cold --cold {c['cold']}",
                    confirm=dict(variant="R1", np=CONFIRM_NP, args=f"--init case:<кейс R1> --hot {SURVIVE_MIN}",
                                 how="последняя запись R1 (пламя установилось) на np 12, ≥ 300 итераций без признаков "
                                     "срыва"),
                    next_probe=[f"R1 на np {CONFIRM_NP}: последняя запись R1 (--init case:), ≥ {SURVIVE_MIN} итераций - "
                                f"np {(r1.get('np') or c['np'])} меняет таблицы ISAT по рангам; дожил - волна A с "
                                "холодного старта"],
                    reason=f"R1 (холодный старт, m3g) дожил с наблюдаемо установившимся пламенем (flameProbes: {est}): "
                           "волна A - с холодного старта, без отображения fdab, после подтверждения на np 12; цена кейса - "
                           "с/итерацию фаз без химии и с химией R1 (rate_profile) и итерации до установления пламени R1",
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
                        reason="R3 (m3t) дожил: причинен шов дальнего поля или место выхода/крупные ячейки дальнего поля "
                               "(m3t меняет все три); m3t теряет станции z/D 75 - волна A не строится",
                        next_probe=["Q0 + заполнение рядов 294-319 m3g продолжением ряда 293 после mapFields (новый код) - "
                                    "решает: шов или выход/дальнее поле"])
        if _surv(res, "R2"):
            return dict(base, rule=5, build_wave_a=False, variant="R2", fix_args=None, next_probe=list(PROBE4_R2_SPLIT),
                        affordable=(res["R2"] or {}).get("affordable"),
                        reason="R2 (m2p + --max-dt 1e-4 + окно ISAT) дожил: волна A не строится - с окном ISAT не по "
                               "карману (оценка), три изменения не делятся; проба 4 делит их без окна ISAT")
    nxt = list(PROBE4)
    if r1.get("verdict") == "IGNITION_ONLY":
        nxt.insert(0, PROBE4_COLD_LONGER)
    return dict(base, rule=6, build_wave_a=False, fix_args=None, next_probe=nxt,
                reason="ни один вариант не дожил" + ("" if ctl["valid"] else
                                                     " (контроль R0 недействителен - горячий старт не ранжируется)")
                + (" (R1 - IGNITION_ONLY: холодный старт не дошёл до зоны срывов, вывода о нём нет)"
                   if r1.get("verdict") == "IGNITION_ONLY" else ""))


def _holds_past(res: dict, vid: str, ref: str) -> bool:
    """vid держится дольше срыва ref: SURVIVED или SHORT и последняя итерация дальше первого признака срыва ref"""
    r, b = res.get(vid) or {}, res.get(ref) or {}
    at = (b.get("first_collapse") or {}).get("iter")
    return r.get("verdict") in ("SURVIVED", "SHORT") and at is not None and (r.get("last_iter") or 0) > at


def mechanism(res: dict) -> dict:
    """толкование (только чтение; правило - wave_a_rule3); расхождение - только по числовым признакам (COLLAPSE)"""
    v = {k: (res.get(k) or {}).get("verdict") for k in CASE}
    m = {}
    if v["R1"] == "SURVIVED" and v["R0"] == "COLLAPSE":
        m["H1/H2"] = ("без отображения fdab шаблон v3 на m3g держится с пламенем в зоне срывов горячего старта: спусковой "
                      "механизм - горячий старт (вход или шов)")
    if v["R1"] == "COLLAPSE":
        at = ((res["R1"].get("first_collapse") or {}).get("iter"))
        est = (res["R1"].get("flame") or {}).get("established_iter")
        m["template"] = (f"холодный старт сорвался (итерация {at}, "
                         + ("после" if at is not None and est is not None and at >= est else "до")
                         + " установления пламени): шаблон v3 на m3g неустойчив и без отображения fdab; это не "
                           "отделяет ось клина (H4: все Tmax и точка срыва Q0 - в осевом ряду) от шаблона - H4 в пробе 4")
    elif v["R1"] == "IGNITION_ONLY":
        ic = (res["R1"].get("ignition_check") or {}).get("verdict")
        m["cold"] = ("пламя холодного старта не установилось (flameProbes; ожидалось - окно меньше оценки FLAME) - о "
                     "спусковом механизме вывода нет" + ("; воспламенение без срыва (ignition_check PASS): ближнее поле "
                                                         "m3g без отображения fdab держится - полный холодный старт в "
                                                         "пробе 4" if ic == "PASS" else ""))
    if v["R3"] == "SURVIVED":
        m["H2"] = "без хвоста m3g горячий старт держится: шов или место выхода/дальнее поле причинны (решает проба 4)"
    elif v["R3"] == "COLLAPSE":
        m["H2"] = "без шва и хвоста срыв остаётся: шов не единственная причина"
    if v["R4"] == "SURVIVED":
        m["H1_pilot"] = "однородный пилот снимает срыв: несогласие входа пилота причинно"
    if v["R5"] == "SURVIVED":
        m["H6"] = "спутный поток v2 снимает срыв: T2 причинно"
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
    if v["R8"] == "COLLAPSE" and _holds_past(res, "R9", "R8"):
        m["H2_frozen"] = "без химии шов причинен (R9 без шва держится дольше срыва R8)"
    if v["R8"] == "COLLAPSE" and _holds_past(res, "R10", "R8"):
        m["H1_frozen"] = "без химии вход пилота причинен (R10 держится дольше срыва R8)"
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
    res = {vid: digest_case(p, vid) for vid, p in sorted(cases.items(), key=lambda kv: int(kv[0][1:]))}
    return dict(schema=SCHEMA, run_dir=str(run_dir), collapse=COLLAPSE, strict_gates=D.GATES, exclude=EXCL,
                ignition_defer=list(IGNITION_DEFER), flame=FLAME, probes=PROBES, ignition_check=IGNITION_CHECK,
                survive_min=SURVIVE_MIN, verdicts=VERDICTS, affordable=D.AFFORD, pope_rule=POPE_RULE,
                r0_expect=R0_EXPECT, variants=res, missing=[k for k in CASE if k not in res],
                pope=(res.get("R7") or {}).get("pope"), wave_a_rule3=wave_a_rule3(res), mechanism=mechanism(res),
                code={f: dict(file=f"routes/gtu/combustor/{f}", sha256=hashlib.sha256((HERE / f).read_bytes()).hexdigest())
                      for f in ("sandiaD_probe3_digest.py", "sandiaD_probe_digest.py")},
                note="только агрегаты: числа, итерации, коды; строк журнала нет")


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
               "A + изменение (дожившему на другом np - сначала подтверждение на 12); 4 - R3 (m3t): шов или выход/дальнее "
               "поле, проба 4 (заполнение шва на m3g решает); 5 - R2: волна A не строится (окно ISAT не по карману - "
               "оценка), проба 4 делит m2p и --max-dt 1e-4 без окна ISAT; 6 - ничего: проба 4 (R1 IGNITION_ONLY - первым "
               "полный холодный старт продолжением R1); при недействительном R0 правила 2-5 не применяются",
               "толкование (mechanism): расхождение - только по числовым признакам; H3 - только при R8 SURVIVED или SHORT "
               f"дальше {Q4_LAST_ITER} (конец Q4); R9/R10 условные - читаются, только если R8 COLLAPSE, и «держатся», если "
               "дошли дальше первого признака срыва R8; срыв R1 не отделяет ось клина (H4) от шаблона - H4 в пробе 4",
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
