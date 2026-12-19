#!/usr/bin/env python3
"""Разбор пробы 4 калибровки v3 Sandia D (README камеры, «Проба 4»; правила записаны до прогона 19.12.2026).

Проба 4 - перечень правила 6 пробы 3 (прогон 2810: probe3_results.json, wave_a_rule3.rule 6 - ничего не дожило), по
порядку README: одно демпфирование (PROBE4_H5_DAMP_ONLY) первым пунктом горячего старта, пара H4 (грань - m3a, объём -
m3v), пункт H5 (R11 сорвался при declared_ok True - тесное демпфирование PROBE4_H5_TIGHT: --rdt-damping 0.1 и maxCo
0,075 отдельными вариантами), к каждому изменению - двойник без химии (--frozen, np 2) против контроля без химии.
Разбор каждого варианта - sandiaD_probe3_digest.evaluate (те же признаки срыва K1, K3-K7, строгие ворота, мода оси,
место начала срыва) с тремя замечаниями круга 8, внесёнными до разбора пробы 4:
  (a) «изменение действительно применено» - у каждого варианта, а не только у R11 (applied: сетка и число ячеек по
      checkMesh, патч axis в полях, PIMPLE по чтению обратно, химия по чтению словаря - после счёта, а без блока run
      (решатель вышел с ненулевым кодом, run_record не шёл) - после проверки chemcheck до счёта); declared_ok =
      заявленное (requested) и применённое (applied) вместе;
  (b) FOAM FATAL IO ERROR после первой законченной итерации - не K1 (числовой признак), а K1io: окончание (TERMINATED),
      если числовых признаков нет (evaluate(io_rule=True));
  (c) граница 10 мм места начала срыва - включительно с допуском AXIS_MODE['round_m'] (onset_site(dz_tol=...)); тест на
      границе - test_probe4.py.
Журналы - потоком (sandiaD_probe3_digest.LogLines, один проход scan_log; журнал R9 пробы 3 - 6,45 ГБ), в том же проходе
считаются предупреждения выхода T за таблицы (absorptionCoeffs, janafThermo) и строки сводки ограничителя журнала
cfd/log_bound.py («[log_bound] suppressed ...»): первая итерация с предупреждением против первого признака срыва.

  python3 routes/gtu/combustor/sandiaD_probe4_digest.py --run-dir <каталог прогона> [--out probe4_results.json]
  python3 routes/gtu/combustor/sandiaD_probe4_digest.py --plan     # перечень пробы 4 из итога пробы 3 (JSON)
Код выхода: 0 - разобрано; 2 - ключи; 3 - нет кейсов пробы 4 (SandiaD3_*_u<число> с _status.json).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sandiaD_probe3_digest as D3  # noqa: E402
import sandiaD_probe_digest as D  # noqa: E402

SCHEMA = "sandiaD_probe4/1"
OUT_NAME = "probe4_results.json"
RECORDED = "2026-12-19"                 # правила записаны до прогона (коммит - время записи)
PROBE3_REL = "calib_aws/20261210T051624Z-2810/probe3_results.json"
TEMPLATE = dict(maxCo=0.15, rDeltaTDampingCoeff=1.0, nOuterCorrectors=1, maxDeltaT=3e-4,
                source="calib_aws/20261203T221510Z-fdab/calib-sandiaD/SandiaD_C1_1.6/system/fvSolution (PIMPLE: maxCo "
                       "0.15, nOuterCorrectors 1, без rDeltaTDampingCoeff - 1); maxDeltaT 3e-4 - умолчание v3")
LOG_BOUND = 1                           # --log-bound всех вариантов: первый блок каждого вида на шаг - как есть
BASE_EXPECT = dict(D3.BASE_EXPECT, max_co=None, log_bound=LOG_BOUND)
CONTROL, FROZEN_CONTROL = "U0", "U6"
U0_EXPECT = dict(D.Q0_EXPECT, source="R0 пробы 3 (2810): строгое первое нарушение G3 на 5136, первый признак срыва K3 "
                                     "на 5136; Q0 пробы 2 и P1 c5d5 - 5136")
U6_EXPECT = dict(iter=5064, tol=3, collapse=5177,
                 source="R8 пробы 3 (2810, --frozen): строгое первое нарушение G6 на 5064 (как Q4 пробы 2), первый "
                        "признак срыва K4 на 5177")
FROZEN_WHY = ("двойник без химии (np 2, --frozen): R8 пробы 3 без химии сорвался (K4 на 5177; G6 на 5064, как Q4) - срыв "
              "есть и в потоке без химии; изменение, снявшее срыв и здесь, действует на поток, а не на химию")
CASES = (
    dict(id="U0", tag="u0", machine="A", item="CONTROL", change="нет (повтор R0 пробы 3 с ограничителем журнала)",
         args="", np=12, hot=160, write=10, keep=6, cold=None, start="mapped",
         why="контроль: строгое первое нарушение 5136 ± 3 (R0, Q0, P1) при подтверждённом заявленном и применённом; "
             "ограничитель журнала (--log-bound 1) чисел счёта не меняет - контроль это и проверяет", exp={}),
    dict(id="U1", tag="u1", machine="A", item="PROBE4_H5_DAMP_ONLY",
         change="--rdt-damping 0.2 --n-outer 1 (PIMPLE.rDeltaTDampingCoeff 0,2: рост локального шага ≤ ×1,25 за итерацию; "
                "nOuterCorrectors 1 - как шаблон)", args="--rdt-damping 0.2 --n-outer 1", np=12, hot=600, write=50,
         keep=3, cold=None, start="mapped",
         why="H5 одно демпфирование (R11_DOUBLE): R11 (0,5 и nOuterCorrectors 2) не делил демпфирование, второй корректор "
             "и повторную химию в шаге; здесь - только демпфирование, цена как P1 (первый пункт горячего старта, круг 6)",
         exp=dict(rdt_damping=0.2, n_outer=1)),
    dict(id="U2", tag="u2", machine="A", item="PROBE4_H4_FACE",
         change="--mesh m3a (ось r0 0,02 мм, патч axis symmetryPlane; ячеек 25 600, как m3g)", args="", mesh="m3a",
         np=12, hot=600, write=50, keep=3, cold=None, start="mapped",
         why="H4 (грань): снимает вырожденную грань оси, объём первого ряда - 0,996 m3g, отношение объёмов то же (7,24e5); "
             "дожил - причинна вырожденная грань; сорвался - грань одна не причинна (читается в паре с U3)",
         exp=dict(mesh="m3a")),
    dict(id="U3", tag="u3", machine="B", item="PROBE4_H4_VOLUME",
         change="--mesh m3v (две первые ячейки струи слиты: осевой ряд 0-0,608 мм, объём ×3,82; ячеек 25 280)", args="",
         mesh="m3v", np=12, hot=600, write=50, keep=3, cold=None, start="mapped",
         why="H4 (объём): грань оси та же (схлопнута), отношение объёмов /3,82 (1,89e5 против 7,21e5) - отделяет "
             "«отношение объёмов» от «вырожденной грани» в паре с U2", exp=dict(mesh="m3v")),
    dict(id="U4", tag="u4", machine="B", item="PROBE4_H5_TIGHT",
         change="--rdt-damping 0.1 --n-outer 1 (рост шага ≤ ×1,11 за итерацию)", args="--rdt-damping 0.1 --n-outer 1",
         np=12, hot=600, write=50, keep=3, cold=None, start="mapped",
         why="H5 тесное демпфирование (R11 сорвался при declared_ok True): нижний край диапазона README 0,1-0,2; "
             "сработал ли потолок в ячейках моды - не наблюдаемо (DAMP_NOTE), наблюдаемо - dt_growth глобально",
         exp=dict(rdt_damping=0.1, n_outer=1)),
    dict(id="U5", tag="u5", machine="B", item="PROBE4_H5_TIGHT",
         change="--max-co 0.075 (PIMPLE.maxCo вдвое ниже 0,15 шаблона)", args="--max-co 0.075", np=12, hot=600, write=50,
         keep=3, cold=None, start="mapped",
         why="H5 тесное: шаг осевых ячеек моды - порядка 1e-5-5e-5 с (DAMP_NOTE пробы 3: dz 3,1-4,9 мм, оценка), ниже "
             "maxDeltaT 3e-4 - ограничен числом Куранта; maxCo вдвое ниже - прямое ограничение шага ячеек моды (ключ "
             "--max-co - новый код пробы 4); 0,075 - суждение (половина шаблона), калибровки нет", exp=dict(max_co=0.075)),
    dict(id="U6", tag="u6", machine="A", item="FROZEN_CONTROL", change="--frozen (повтор R8 пробы 3)", args="--frozen",
         np=2, hot=1200, write=50, keep=3, cold=None, start="frozen",
         why="контроль без химии: строгое первое нарушение G6 на 5064 ± 3 (R8, Q4) при подтверждённом заявленном и "
             "применённом; первый признак срыва R8 - K4 на 5177 (точка отсчёта сдвига двойников)",
         exp=dict(hot_chemistry="off")),
    dict(id="U7", tag="u7", machine="A", item="PROBE4_H4_FACE", change="--frozen на --mesh m3a", args="--frozen",
         mesh="m3a", np=2, hot=1200, write=50, keep=3, cold=None, start="frozen", why=FROZEN_WHY,
         exp=dict(hot_chemistry="off", mesh="m3a")),
    dict(id="U8", tag="u8", machine="B", item="PROBE4_H4_VOLUME", change="--frozen на --mesh m3v", args="--frozen",
         mesh="m3v", np=2, hot=1200, write=50, keep=3, cold=None, start="frozen", why=FROZEN_WHY,
         exp=dict(hot_chemistry="off", mesh="m3v")),
    dict(id="U9", tag="u9", machine="B", item="PROBE4_H5_DAMP_ONLY", change="--frozen с --rdt-damping 0.2 --n-outer 1",
         args="--frozen --rdt-damping 0.2 --n-outer 1", np=2, hot=1200, write=50, keep=3, cold=None, start="frozen",
         why=FROZEN_WHY, exp=dict(hot_chemistry="off", rdt_damping=0.2, n_outer=1)),
)
CASE = {c["id"]: c for c in CASES}
EXPECT = {c["id"]: dict(BASE_EXPECT, **c["exp"]) for c in CASES}
HOT_IDS = ("U1", "U2", "U3", "U4", "U5")                # варианты с химией против U0
FROZEN_IDS = ("U7", "U8", "U9")                        # двойники без химии против U6
TWIN = dict(U7="U2", U8="U3", U9="U1")
# правило волны A пробы 4 (первое совпадение по ORDER): изменение пути решения (демпфирование, Куранта) - раньше
# изменения сетки: при сходимости LTS оно не меняет установившееся решение шаблона, сетка - меняет дискретизацию
ORDER = ("U1", "U4", "U5", "U2", "U3")
FIX = dict(U1="--rdt-damping 0.2 --n-outer 1", U4="--rdt-damping 0.1 --n-outer 1", U5="--max-co 0.075",
           U2="--mesh m3a", U3="--mesh m3v")
DEVIATION = dict(U1="PIMPLE.rDeltaTDampingCoeff 0,2 вместо 1 шаблона", U4="PIMPLE.rDeltaTDampingCoeff 0,1 вместо 1",
                 U5="PIMPLE.maxCo 0,075 вместо 0,15", U2="ось r0 0,02 мм (symmetryPlane) вместо схлопнутой оси клина",
                 U3="первый радиальный шаг струи 0,608 мм вместо 0,311 мм")
APPLIED = dict(
    tol=1e-9,
    text="замечание (a) круга 8: применено ли изменение - у каждого варианта (а не только у R11): сетка (mesh.spec.mesh "
         "= план), число ячеек checkMesh = ожидаемому генератора; m3a - запись boundaryField.axis.type symmetryPlane во "
         "всех полях 0.orig (чтение обратно, _v3_readback.tsv) и ось выборки x 3e-5 м; PIMPLE по чтению обратно - "
         "rDeltaTDampingCoeff (нет записи - 1), nOuterCorrectors (нет - 1), maxCo (нет записи чтения - не применено; "
         "план без ключа - 0,15 шаблона), maxDeltaT 3e-4; химия - по чтению словаря chemistryProperties (on, у --frozen "
         "off): run.hot_chemistry_dict (после счёта, run_record), если блок run его содержит, иначе "
         "readback.chemistry_chemcheck (после проверки chemcheck до счёта, foamDictionary и файл - оба равны плану; есть "
         "и при выходе решателя с ненулевым кодом, когда run_record не идёт), нет ни того, ни другого - не применено "
         "(заявленное не подставляется); источник - source строки проверки. "
         "declared_ok = заявленное (requested против плана) и применённое; None - нет _variant.json")
CHEM_SOURCES = ("run.hot_chemistry_dict", "readback.chemistry_chemcheck")
IO_RULE = dict(
    mark="K1io",
    text="замечание (b) круга 8: FOAM FATAL IO ERROR после первой законченной итерации - K1io, не числовой признак: "
         "вердикт TERMINATED (окончание счёта: словарь или поле, прочитанные позже старта - writeNow, функции записи), "
         "если числовых признаков (K1 по FOAM FATAL ERROR и printStack, K3-K7) нет; есть - COLLAPSE по ним. В пробе 3 "
         "такой FATAL давал K1 и COLLAPSE")
ONSET4 = dict(dz_tol=D3.AXIS_MODE["round_m"],
              text="замечание (c) круга 8: место начала срыва - как ONSET пробы 3, контроль - U0 (середина пары моды), "
                   "граница |dz| ≤ 10 мм включительно с допуском 1e-9 м (0,26 - 0,25 в двоичной записи - "
                   "0,010000000000000009); тесты на 9,9 / 10,0 / 10,1 мм - test_probe4.py")
WARN = dict(
    kinds=("absorption", "janaf"),
    text="предупреждения выхода T за таблицы (диагностика, не вердикт): absorption - строки absorptionCoeffs (P1, "
         "checkT), janaf - janafThermo ... out of temperature range; first_iter - первая итерация со строкой вида; "
         "suppressed - снято ограничителем журнала (строки «[log_bound] suppressed time=N absorption=a janaf=j»): всего "
         "и наибольшее за шаг; after_collapse - первая итерация с предупреждением не раньше первого признака срыва "
         "(предупреждения - следствие срыва, как в пробе 3); before_collapse_iters - на сколько итераций раньше")
RE_LB = re.compile(r"^\[log_bound\] suppressed time=(\S+) absorption=(\d+) janaf=(\d+) kept=(\d+)")
RE_ABS = re.compile(r"absorptionCoeffs")
RE_JANAF = re.compile(r"janafThermo.*out of temperature range")
DECISION = dict(
    delay=D3.DELAY["iters"], past=D3.PAST_R0["iters"],
    readings=dict(
        not_read="контроль недействителен - не читается",
        not_applied="изменение не подтверждено (declared_ok не True) - не читается",
        setup="SETUP или NO_HOT - постановка, вывода нет",
        survived="SURVIVED (≥ 300 итераций после участка без признаков срыва) и по карману - срыв снят",
        survived_costly="SURVIVED, но не по карману (с/итерацию × np/12 > 20) - срыв снят, цена не проходит",
        survived_unpriced="SURVIVED, цены нет (не замерено с/итерацию) - срыв снят, по карману ли - неизвестно",
        delayed="COLLAPSE позже контроля больше чем на 50 итераций - частичный эффект, не опровержение",
        same="COLLAPSE в пределах ±50 итераций контроля - срыв не снят",
        earlier="COLLAPSE раньше контроля больше чем на 50 итераций - изменение ускорило срыв",
        past="SHORT или TERMINATED дальше точки срыва контроля на ≥ 50 итераций - пережил, итога нет",
        no_reading="SHORT или TERMINATED не дальше точки срыва контроля + 50 - вывода нет"),
    text="правило волны A пробы 4 (первое совпадение, записано до прогона 19.12.2026): контроль U0 недействителен - "
         "волна A не строится, проба 5 - повтор пробы 4 (горячий старт не ранжируется); иначе по порядку U1, U4, U5, "
         "U2, U3: первый с чтением survived - волна A + его ключ (FIX; отступление - DEVIATION); ни одного survived, есть "
         "survived_costly или survived_unpriced - волна A не строится, проба 5 - цена этой правки (замер с/итерацию); иначе - волна A не строится, проба 5 - "
         "сочетание отложивших (delayed, past) и пункты H6 (T4 и lInf выхода 0,1 м), T1 (--inlet pipe), полный холодный "
         "старт (код продолжения). Двойники без химии U7-U9 против U6 правило не меняют - пишут механизм: снял срыв и "
         "без химии - действует на поток. Машина без кейсов (lost) - правило предварительно, первым пунктом пробы 5 - "
         "повтор потерянной половины тем же заданием")
PARTIAL4 = dict(
    command="python3 routes/gtu/combustor/sandiaD_probe4_digest.py --run-dir <каталог прогона с calib-sandiaD-v3-probe4-a "
            "и calib-sandiaD-v3-probe4-b> --out <каталог прогона>/probe4_results.json",
    text="разбор одной машины (как PARTIAL пробы 3, круг 7): в корне каталога разбора _part.json (задание пишет его перед "
         "разбором своей половины: probe4_results_A.json - U0, U1, U2, U6, U7; probe4_results_B.json - U3, U4, U5, U8, U9) - "
         "scope machine: кейсов другой машины нет не из-за потери, правило волны A не применяется (rule partial, "
         "build_wave_a false), чтения против контроля другой машины - not_read; сводный разбор (в корне _part.json нет) - "
         "машина без кейсов lost, правило предварительно, первым пунктом пробы 5 - повтор потерянной половины")
H4_PAIR = {
    ("survived", "survived"): "грань и объём - каждое по отдельности снимает срыв (H4 подтверждена, мера - любая)",
    ("survived", "collapse"): "причинна вырожденная грань оси (объём без грани срыв не снял)",
    ("collapse", "survived"): "причинно отношение объёмов осевого ряда (грань без объёма срыв не сняла)",
    ("collapse", "collapse"): "ни грань, ни объём по отдельности срыв не сняли - H4 в этом виде не подтверждена (не "
                              "опровергнута: обе вместе не проверены)"}


def plan_case(vid: str) -> dict:
    c = CASE[vid]
    return dict(c, mesh=c.get("mesh", "m3g"))


# ------------------------------------------------------------------------------------------- применено (замечание a)
def _num(x):
    return float(x) if isinstance(x, (int, float)) and not isinstance(x, bool) else None


def chemistry_applied(var: dict, want: str) -> dict:
    """строка проверки химии фазы с химией (APPLIED): run.hot_chemistry_dict - чтение словаря после счёта (run_record),
    если блок run его содержит (None - не прочитано, не применено); иначе readback.chemistry_chemcheck - чтение после
    проверки chemcheck до счёта (calib_sandiaD.sh, chem_readback): foamDictionary и файл, оба равны плану. Блок run
    пишет только run_record после счёта, а решатель после срыва выходит с ненулевым кодом (fail 30 в фазе hot) - до правки
    по внешнему ревью сорвавшийся контроль U0 читался «не применено». Нет ни того, ни другого - не применено: заявленное
    (requested.hot_chemistry) не подставляется. source - откуда прочитано (None - ниоткуда)"""
    run = var.get("run") or {}
    if "hot_chemistry_dict" in run:
        got = run["hot_chemistry_dict"]
        return dict(check=CHEM_SOURCES[0], want=want, got=got, ok=got == want, source=CHEM_SOURCES[0])
    cc = (var.get("readback") or {}).get("chemistry_chemcheck")
    if isinstance(cc, dict):
        ok = cc.get("foamDictionary") == want and cc.get("file") == want
        return dict(check=CHEM_SOURCES[1], want=want, got=cc, ok=ok, source=CHEM_SOURCES[1])
    return dict(check=CHEM_SOURCES[0], want=want, got=None, ok=False, source=None)


def applied(var: dict | None, vid: str) -> tuple[bool | None, list]:
    """(применено ли, проверки [dict(check, want, got, ok)]) - по _variant.json варианта (APPLIED); у строки химии -
    ещё source (chemistry_applied)"""
    if not var:
        return None, []
    exp = EXPECT[vid]
    rb = var.get("readback") or {}
    mesh = var.get("mesh") or {}
    sp = mesh.get("spec") or {}
    out = []

    def chk(name, want, got, ok=None):
        if ok is None:
            ok = want == got
        out.append(dict(check=name, want=want, got=got, ok=bool(ok)))
    chk("mesh.spec.mesh", exp["mesh"], sp.get("mesh"))
    chk("mesh.cells_checkMesh", mesh.get("cells_expected"), mesh.get("cells_checkMesh"),
        mesh.get("cells_expected") is not None and mesh.get("cells_expected") == mesh.get("cells_checkMesh"))
    if exp["mesh"] == "m3a":
        rows = [r for r in rb.get("foamDictionary") or [] if r.get("entry") == "boundaryField.axis.type"]
        chk("0.orig boundaryField.axis.type", "symmetryPlane во всех полях",
            f"{sum(r.get('value') == 'symmetryPlane' for r in rows)} из {len(rows)}",
            bool(rows) and all(r.get("value") == "symmetryPlane" for r in rows))
        chk("sample.centerline_x_m", 3e-5, (var.get("sample") or {}).get("centerline_x_m"))
    for key, rk, dflt in (("rdt_damping", "rDeltaTDampingCoeff", TEMPLATE["rDeltaTDampingCoeff"]),
                          ("n_outer", "nOuterCorrectors", TEMPLATE["nOuterCorrectors"]),
                          ("max_co", "maxCo", TEMPLATE["maxCo"]), ("max_dt", "maxDeltaT", None)):
        want = exp.get(key)
        want = dflt if want is None else want
        if rk not in rb:
            chk(f"readback.{rk}", want, "нет записи чтения", False)
            continue
        got = rb[rk]
        g = (TEMPLATE["rDeltaTDampingCoeff"] if rk == "rDeltaTDampingCoeff" else
             TEMPLATE["nOuterCorrectors"] if rk == "nOuterCorrectors" else None) if got is None else _num(got)
        chk(f"readback.{rk}", want, got, g is not None and abs(g - float(want)) <= APPLIED["tol"] * max(1.0, abs(want)))
    out.append(chemistry_applied(var, exp["hot_chemistry"]))
    return all(x["ok"] for x in out), out


# ------------------------------------------------------------------------------------------- журнал: один проход
class CountingLines:
    """обёртка LogLines (или списка) для scan_log: тот же один проход, попутно - предупреждения выхода T и строки
    сводки ограничителя журнала по итерациям (WARN); stats - LogLines.stats"""

    def __init__(self, lines):
        self.lines = lines
        self.warn = None

    @property
    def stats(self):
        return getattr(self.lines, "stats", None)

    def __iter__(self):
        first = {k: None for k in WARN["kinds"]}
        iters = {k: 0 for k in WARN["kinds"]}
        seen = {k: None for k in WARN["kinds"]}
        sup = {k: 0 for k in WARN["kinds"]}
        sup_max = sup_steps = 0
        lb_lines = 0
        cur = None
        for ln in self.lines:
            if ln.startswith("Time = "):
                m = D.RE_TIME.match(ln)
                if m:
                    cur = int(float(m.group(1)))
            elif ln.startswith("[log_bound]"):
                m = RE_LB.match(ln)
                if m:
                    lb_lines += 1
                    a, j = int(m.group(2)), int(m.group(3))
                    sup["absorption"] += a
                    sup["janaf"] += j
                    sup_max = max(sup_max, a + j)
                    sup_steps += 1
            elif "absorptionCoeffs" in ln or "janafThermo" in ln:
                for k, rx in (("absorption", RE_ABS), ("janaf", RE_JANAF)):
                    if rx.search(ln) and seen[k] != cur:
                        seen[k] = cur
                        iters[k] += 1
                        if first[k] is None:
                            first[k] = cur
            yield ln
        self.warn = dict(first_iter=first, iters_with_warning=iters, suppressed=sup, suppressed_max_per_step=sup_max,
                         suppressed_steps=sup_steps, log_bound_lines=lb_lines)


def warn_summary(w: dict | None, fc: int | None, bound_stats: dict | None, bound_rc: str | None) -> dict:
    w = dict(w or {})
    fi = [x for x in (w.get("first_iter") or {}).values() if x is not None]
    f0 = min(fi) if fi else None
    w.update(first_any=f0, first_collapse_iter=fc,
             after_collapse=None if f0 is None or fc is None else f0 >= fc,
             before_collapse_iters=None if f0 is None or fc is None or f0 >= fc else fc - f0,
             log_bound_stats=bound_stats, log_bound_rc=bound_rc)
    return w


def find_cases(run_dir: Path) -> dict:
    out = {}
    for st in sorted(Path(run_dir).rglob("_status.json")):
        mt = re.match(r"^SandiaD3_.*_u(\d+)$", st.parent.name)
        if mt and f"U{int(mt.group(1))}" in CASE:
            out.setdefault(f"U{int(mt.group(1))}", st.parent)
    return out


def _json(p: Path):
    try:
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None
    except (OSError, ValueError):
        return None


def digest_case(case: Path, vid: str) -> tuple[dict, dict]:
    """(разбор варианта, log_stats журнала) - журнал потоком, один проход"""
    st = _json(case / "_status.json")
    var = _json(case / "_variant.json")
    t0 = int(float(((var or {}).get("times") or {}).get("chemistry_from") or 0)) or None
    lines, logname = D3.read_log(case, "log.reactingFoam")
    cl = CountingLines(lines)
    c = CASE[vid]
    r = D3.evaluate(cl, logname, st, var, vid, case.name, t0, None, None, None, cdef=dict(c, cold=None),
                    expect=EXPECT[vid], io_rule=True)
    req_ok, req_mm = r["declared_ok"], r["declared_mismatches"]
    app_ok, checks = applied(var, vid)
    r.update(requested_ok=req_ok, applied_ok=app_ok, applied_checks=checks,
             declared_ok=None if req_ok is None or app_ok is None else bool(req_ok and app_ok),
             declared_mismatches=list(req_mm) + [f"не применено: {x['check']} - план {x['want']!r}, прочитано "
                                                 f"{x['got']!r}" for x in checks if not x["ok"]])
    rc = (case / "_log_bound_rc").read_text(encoding="utf-8").strip() if (case / "_log_bound_rc").exists() else None
    r["warnings"] = warn_summary(cl.warn, (r.get("first_collapse") or {}).get("iter") if r["verdict"] == "COLLAPSE"
                                 else None, _json(case / "_bound_log.reactingFoam.json"), rc)
    r["item"] = c["item"]
    st_ = cl.stats
    return r, ({"hot": st_} if st_ else {})


# ------------------------------------------------------------------------------------------- контроль и чтения
def control(res: dict, frozen: bool = False) -> dict:
    """контроль U0 (с химией: строгое первое нарушение 5136 ± 3) или U6 (без химии: 5064 ± 3) и declared_ok True"""
    vid = FROZEN_CONTROL if frozen else CONTROL
    r = res.get(vid)
    exp = U6_EXPECT if frozen else U0_EXPECT
    if r is None:
        return dict(id=vid, valid=False, failure=f"нет {vid}", first_violation_iter=None, collapse_iter=None)
    s = r["strict"]
    fv = (s.get("first_violation") or {}).get("iter")
    lo, hi = exp["iter"] - exp["tol"], exp["iter"] + exp["tol"]
    if r["verdict"] in ("SETUP", "NO_HOT"):
        failure = f"{vid} {r['verdict']}"
    elif s["verdict"] != "FAIL" or fv is None or not lo <= fv <= hi:
        failure = f"строгое первое нарушение {fv} ({s['verdict']}) - вне {exp['iter']} ± {exp['tol']}"
    elif r.get("declared_ok") is not True:
        failure = "заявленное или применённое не подтверждено (" + ("; ".join(r.get("declared_mismatches") or [])
                                                                     or f"declared_ok {r.get('declared_ok')!r}") + ")"
    else:
        failure = None
    fc = (r.get("first_collapse") or {}).get("iter") if r["verdict"] == "COLLAPSE" else None
    return dict(id=vid, valid=failure is None, failure=failure, first_violation_iter=fv, collapse_iter=fc,
                verdict=r["verdict"])


def reading(res: dict, vid: str) -> dict:
    """чтение варианта против своего контроля (DECISION.readings): kind, delta (сдвиг первого признака срыва), n_past"""
    frozen = CASE[vid]["start"] == "frozen"
    ctl = control(res, frozen)
    r = res.get(vid)
    out = dict(kind=None, control=ctl["id"], delta=None, n_past=None)
    if r is None:
        return dict(out, kind="missing")
    if not ctl["valid"]:
        return dict(out, kind="not_read")
    if r["verdict"] in ("SETUP", "NO_HOT"):
        return dict(out, kind="setup")
    if r.get("declared_ok") is not True:
        return dict(out, kind="not_applied")
    a0 = ctl["collapse_iter"]
    if r["verdict"] == "SURVIVED":
        aff = r.get("affordable")
        if frozen or aff is True:
            return dict(out, kind="survived")
        return dict(out, kind="survived_costly" if aff is False else "survived_unpriced")
    if r["verdict"] == "COLLAPSE":
        a = (r.get("first_collapse") or {}).get("iter")
        if a is None or a0 is None:
            return dict(out, kind="no_reading")
        d = a - a0
        k = "delayed" if d > DECISION["delay"] else "earlier" if d < -DECISION["delay"] else "same"
        return dict(out, kind=k, delta=d)
    last = r.get("last_done_iter") if r.get("last_done_iter") is not None else r.get("last_iter")
    if a0 is None or last is None:
        return dict(out, kind="no_reading")
    n = last - a0
    return dict(out, kind="past" if n >= DECISION["past"] else "no_reading", n_past=n)


def _pair_kind(k: str | None) -> str | None:
    return "survived" if k in ("survived", "survived_costly", "survived_unpriced") else "collapse" if k in ("same", "earlier", "delayed") \
        else None


def h4_pair(rd: dict) -> dict:
    a, b = _pair_kind((rd.get("U2") or {}).get("kind")), _pair_kind((rd.get("U3") or {}).get("kind"))
    txt = H4_PAIR.get((a, b)) if a and b else None
    return dict(face=a, volume=b, text=txt or "пара не читается (вариант без итога или контроль недействителен)")


def scope(run_dir: Path | None) -> str:
    """machine - в корне каталога разбора _part.json (задание пишет его перед разбором своей половины), иначе combined
    (каталог прогона с calib-sandiaD-v3-probe4-a и -b: их _part.json - в подкаталогах) - PARTIAL4"""
    return "machine" if run_dir is not None and (Path(run_dir) / "_part.json").is_file() else "combined"


def machines(res: dict, run_dir: Path | None, scope_: str = "combined") -> dict:
    """машины разбора: missing - нет кейсов; в сводном разборе это lost (машина не дала кейсов), в разборе машины -
    other_machine (половина на другой машине, не потеря)"""
    present = sorted({CASE[k]["machine"] for k in res})
    missing = [m for m in ("A", "B") if m not in present]
    return dict(present=present, missing=missing, scope=scope_, lost=missing if scope_ == "combined" else [],
                other_machine=missing if scope_ == "machine" else [], cases={k: CASE[k]["machine"] for k in res},
                part=D3._part_info(run_dir) if run_dir else {})


def wave_a_rule4(res: dict, lost: list | None = None, *, other: list | None = None) -> dict:
    """правило волны A пробы 4 (DECISION.text, первое совпадение); other - машины без кейсов в разборе одной машины
    (PARTIAL4: правило не применяется, rule partial), lost - в сводном разборе (правило предварительно)"""
    ctl, fctl = control(res), control(res, True)
    rd = {k: reading(res, k) for k in HOT_IDS + FROZEN_IDS}
    base = dict(control=ctl, frozen_control=fctl, readings=rd, h4_pair=h4_pair(rd), lost=lost or [],
                provisional=bool(lost), mechanism_frozen={k: dict(twin=TWIN[k], kind=rd[k]["kind"]) for k in FROZEN_IDS})
    if other:
        ids = ", ".join(c["id"] for c in CASES if c["machine"] in other)
        return dict(base, rule="partial", partial=list(other), build_wave_a=False, fix_args=None, winner=None,
                    next_probe=None, reason=f"разбор одной машины: нет кейсов машины {', '.join(other)} ({ids}) - на "
                                        f"другой машине, не потеря; правило волны A - только по сводному разбору: "
                                        f"{PARTIAL4['command']}")
    rest = ["H6: возврат T4 и lInf выхода 0,1 м (новый код ключей)", "T1: --inlet pipe (трубки 100 мм учебника перед z = 0)",
            "полный холодный старт (PROBE4_COLD_LONGER): код продолжения --init case: с flameProbes и родословной"]
    pre = ["повтор потерянной половины пробы 4 тем же заданием (машина " + ", ".join(lost) + ")"] if lost else []
    if not ctl["valid"]:
        return dict(base, rule="control", build_wave_a=False, fix_args=None, winner=None,
                    next_probe=pre + ["повтор пробы 4: контроль U0 недействителен (" + str(ctl["failure"]) + ")"],
                    reason="контроль недействителен - горячий старт не ранжируется")
    for vid in ORDER:
        if rd[vid]["kind"] == "survived":
            return dict(base, rule="survived", build_wave_a=not lost, fix_args=FIX[vid], winner=vid,
                        deviation=DEVIATION[vid], also_survived=[k for k in ORDER if k != vid and rd[k]["kind"] ==
                                                                  "survived"],
                        next_probe=pre, reason=f"{vid} SURVIVED - первый по порядку {', '.join(ORDER)}")
    costly = [k for k in ORDER if rd[k]["kind"] in ("survived_costly", "survived_unpriced")]
    if costly:
        return dict(base, rule="costly", build_wave_a=False, fix_args=None, winner=None,
                    next_probe=pre + [f"цена правки {k} ({FIX[k]}): " + ("с/итерацию × np/12 > 20 - понизить"
                                      if rd[k]["kind"] == "survived_costly" else "нет замера с/итерацию - замерить")
                                      for k in costly],
                    reason="дожил только не по карману или без замера цены")
    part = [k for k in ORDER if rd[k]["kind"] in ("delayed", "past")]
    return dict(base, rule="none", build_wave_a=False, fix_args=None, winner=None,
                next_probe=pre + ([f"сочетание отложивших срыв: {' + '.join(FIX[k] for k in part)}"] if part else [])
                + rest, reason="ничего не дожило")


# ------------------------------------------------------------------------------------------- перечень из пробы 3
PLAN_ITEMS = (
    ("PROBE4_REPEAT_HALF", "повтор потерянной половины пробы 3 (первым, круг 7)"),
    ("PROBE4_R1_FLAGS", "разбор флагов K3/K4 R1 до подтверждения (круг 7: ignition_check DOUBT)"),
    ("PROBE4_H5_DAMP_ONLY", "одно демпфирование: первый пункт горячего старта (круг 6)"),
    ("PROBE4_H4_FACE", "H4 грань: ось r0 0,02 мм"),
    ("PROBE4_H4_VOLUME", "H4 объём: первый радиальный шаг около ×2"),
    ("PROBE4_H5_TIGHT", "пункт H5: R11 COLLAPSE при declared_ok True - тесное демпфирование"),
    ("PROBE4_H5_REPEAT", "пункт H5: R11 без итога или declared_ok не True - повтор R11"),
    ("PROBE4_R1_REPEAT", "R1 без итога - повтор проверки воспламенения после пункта H5"),
    ("PROBE4_COLD_LONGER", "полный холодный старт продолжением R1"),
    ("PROBE4_SEAM_OUTLET", "разделение шва и выхода (правило 4: R3 SURVIVED)"),
    ("PROBE4_H6_T1", "H6 (T4 и lInf 0,1 м) и T1 (--inlet pipe) - после пункта H5"),
)
COLD_MISSING = ("calib_sandiaD.sh: functions.flameProbes ставится только при --init cold - продолжению --init case: "
                "нужен ключ; sandiaD_probe3_digest.py: логика пламени - только при start == 'cold', продолжению нужен "
                "свой вид старта с родословной (chemistry_from, станции); runner.py не загружает входы из S3 прогона "
                "(кейс R1 - там)")
RUNNER_MAX_MIN = 720                    # потолок задания runner.py (max_job_min по умолчанию)


def cold_longer_length(p3: dict) -> dict:
    """длина полного холодного старта продолжением R1 (оценка): установление FLAME['iters_est'] + SURVIVE_MIN минус уже
    посчитанные итерации с химией R1, по ставке R1 (s_per_iter_last, np 44)"""
    r1 = (p3.get("variants") or {}).get("R1") or {}
    n, spi = r1.get("n_hot") or 0, r1.get("s_per_iter_last")
    est = D3.FLAME["iters_est"]
    rest = {k: max(0, est[k] + D3.SURVIVE_MIN - n) for k in ("low", "high")}
    hours = {k: round(v * spi / 3600.0, 1) for k, v in rest.items()} if spi else None
    return dict(n_hot_r1=n, s_per_iter_r1=spi, np=r1.get("np"), iterations_left=rest, hours=hours,
                runner_max_h=RUNNER_MAX_MIN / 60, fits_one_job=bool(hours) and hours["high"] <= RUNNER_MAX_MIN / 60,
                note="оценка: установление - FLAME (fdab m1 × 2,31-4,96), ставка - последние 100 итераций R1")


def r1_flags_review(p3: dict) -> dict:
    """PROBE4_R1_FLAGS - по агрегатам итога пробы 3 (журнала R1 в репозитории нет): серии K4 после воспламенения"""
    r1 = (p3.get("variants") or {}).get("R1") or {}
    ic = r1.get("ignition_check") or {}
    fl = sorted({x["iter"] for x in r1.get("cold_flag_list") or [] if x.get("mark") == "K4"})
    runs, start = [], None
    for i, n in enumerate(fl):
        if start is None:
            start = n
        if i + 1 == len(fl) or fl[i + 1] != n + 1:
            runs.append([start, n])
            start = None
    gaps = [b[0] - a[0] for a, b in zip(runs, runs[1:])]
    pers = ic.get("persistence") or {}
    return dict(verdict=ic.get("verdict"), flags=ic.get("flags"), persistence=pers,
                listed_runs_first_50=runs, listed_run_starts_gap=gaps, cold_flag_list_cap=50,
                station_arrival=((r1.get("flame") or {}).get("arrival") or {}).get("station_arrival"),
                reading=("K4 (p первого корректора > 0,5) идёт сериями: в первых 50 флагах - " + ", ".join(
                    f"{a}-{b}" for a, b in runs) + f" (начала через {', '.join(map(str, gaps))} итераций); всего "
                    f"{pers.get('flag_iters')} флагов на {pers.get('post_ignition_iters')} итераций после "
                    f"воспламенения (доля {pers.get('fraction')}), самая длинная серия {pers.get('longest_run')} с "
                    f"{pers.get('longest_run_from')}. Серии повторяются, а не затухают - DOUBT остаётся; разобрать "
                    "поле p по ним нечем (журнал R1 - в сессии AWS, в репозитории только агрегаты) - полный холодный "
                    "старт (PROBE4_COLD_LONGER) не ставится, пока код продолжения не написан и флаги не объяснены"))


def plan_from_probe3(p3: dict) -> list[dict]:
    """перечень пробы 4 по итогу пробы 3 (правило 6, круги 6-8): пункт, статус (build | analysis | pending |
    not_applicable), варианты, почему"""
    w = p3.get("wave_a_rule3") or {}
    lost = (p3.get("machines") or {}).get("lost") or []
    ic = w.get("r1_ignition_check")
    r1v = w.get("r1_verdict")
    r11 = (p3.get("variants") or {}).get("R11") or {}
    r3v = ((p3.get("variants") or {}).get("R3") or {}).get("verdict")
    h5_tight = w.get("r11_verdict") == "COLLAPSE" and r11.get("declared_ok") is True
    built = {}
    for c in CASES:
        built.setdefault(c["item"], []).append(c["id"])
    st = {}
    st["PROBE4_REPEAT_HALF"] = ("build", "машина без кейсов: " + ", ".join(lost)) if lost else \
        ("not_applicable", "машин без кейсов нет (machines.lost пуст)")
    st["PROBE4_R1_FLAGS"] = ("analysis", "R1 IGNITION_ONLY при ignition_check DOUBT - разбор флагов (r1_flags)") \
        if r1v == "IGNITION_ONLY" and ic == "DOUBT" else ("not_applicable", f"R1 {r1v}, ignition_check {ic}")
    for k in ("PROBE4_H5_DAMP_ONLY", "PROBE4_H4_FACE", "PROBE4_H4_VOLUME"):
        st[k] = ("build", f"правило {w.get('rule')} пробы 3 - ничего не дожило")
    st["PROBE4_H5_TIGHT"] = ("build", "R11 COLLAPSE при declared_ok True") if h5_tight else \
        ("not_applicable", f"R11 {w.get('r11_verdict')}, declared_ok {r11.get('declared_ok')!r}")
    st["PROBE4_H5_REPEAT"] = ("not_applicable", "R11 COLLAPSE при declared_ok True - тесное демпфирование") if h5_tight \
        else ("build", "R11 без итога или declared_ok не True")
    r1_none = r1v in ("SETUP", "NO_HOT", "SHORT", "TERMINATED", None)
    st["PROBE4_R1_REPEAT"] = ("pending", "R1 без итога") if r1_none else ("not_applicable", f"R1 {r1v}")
    cl = cold_longer_length(p3)
    st["PROBE4_COLD_LONGER"] = ("pending", ("первым только при ignition_check PASS; " if ic != "PASS" else "")
                                + "не построено: " + COLD_MISSING + f"; длина (оценка): {cl['iterations_left']['low']}-"
                                f"{cl['iterations_left']['high']} итераций, {cl['hours']['low']}-{cl['hours']['high']} ч "
                                f"по ставке R1 - потолок задания {cl['runner_max_h']:g} ч" if cl["hours"] else "")
    st["PROBE4_SEAM_OUTLET"] = ("pending", "R3 SURVIVED") if r3v == "SURVIVED" else \
        ("not_applicable", f"правило 4 пробы 3 не сработало (R3 {r3v}): разделение шва и выхода - только после R3 "
                           "SURVIVED")
    st["PROBE4_H6_T1"] = ("pending", "после пункта H5 (правило 6); ключей T4, lInf, --inlet pipe в calib_sandiaD.sh нет "
                                     "- проба 5, если проба 4 срыв не снимет")
    out = []
    for k, txt in PLAN_ITEMS:
        s, why = st[k]
        out.append(dict(item=k, text=txt, status=s, why=why,
                        variants=built.get(k, []) if s == "build" else []))
    return out


# ------------------------------------------------------------------------------------------- приёмка и разбор
def acceptance() -> list[str]:
    """правила приёмки пробы 4 - записаны до прогона (RECORDED), в jobs_calib_v3_probe4.json и в итог"""
    return [
        f"записано до прогона {RECORDED}: README камеры, «Проба 4»; разбор - sandiaD_probe4_digest.py",
        "вердикт варианта - как в пробе 3 (sandiaD_probe3_digest.evaluate: COLLAPSE - числовой признак K1, K3-K7 после "
        "10 итераций; SURVIVED - ≥ 300 итераций после участка без признаков; SHORT, TERMINATED, SETUP, NO_HOT) с "
        "замечанием (b): " + IO_RULE["text"],
        "контроль U0 действителен: строгое первое нарушение 5136 ± 3 и declared_ok True; контроль без химии U6: 5064 ± 3 "
        "и declared_ok True; " + APPLIED["text"],
        "чтения против контроля (U1-U5 - U0, двойники U7-U9 - U6): " + "; ".join(f"{k} - {v}" for k, v in
                                                                            DECISION["readings"].items()),
        DECISION["text"],
        "пара H4 (U2 грань, U3 объём): " + "; ".join(f"{a}/{b} - {t}" for (a, b), t in H4_PAIR.items()),
        ONSET4["text"],
        "журнал: ограничитель cfd/log_bound.py (--log-bound 1) у всех вариантов, у контроля тоже - числа счёта не "
        "меняются, вердикт и ворота G4 (предупреждение термодинамики на итерации) видят первый блок каждого вида на "
        "шаге; " + WARN["text"],
        "дожить 300-600 итераций не значит устойчиво на 8000; цена - по карману, если с/итерацию × np/12 ≤ 20",
    ]


def digest(run_dir: Path) -> dict:
    cases = find_cases(run_dir)
    done = [(vid, digest_case(p, vid)) for vid, p in sorted(cases.items(), key=lambda kv: int(kv[0][1:]))]
    res = {vid: r for vid, (r, _) in done}
    mach = machines(res, run_dir, scope(run_dir))
    rule = wave_a_rule4(res, mach["lost"], other=mach["other_machine"])
    return dict(schema=SCHEMA, run_dir=str(run_dir), recorded=RECORDED, acceptance=acceptance(), template=TEMPLATE,
                u0_expect=U0_EXPECT, u6_expect=U6_EXPECT, applied_rule=APPLIED, io_rule=IO_RULE, onset_rule=ONSET4,
                warn_rule=WARN, decision=DECISION, partial_rule=PARTIAL4, variants=res,
                missing=[k for k in CASE if k not in res],
                machines=mach, onset_site_by_variant={k: D3.onset_site(res, k, ctl=CONTROL, dz_tol=ONSET4["dz_tol"])
                                                      for k, v in res.items() if v["verdict"] == "COLLAPSE"},
                warnings_by_variant={k: v["warnings"] for k, v in res.items()}, wave_a_rule4=rule,
                code={f: dict(file=f"routes/gtu/combustor/{f}", sha256=hashlib.sha256((HERE / f).read_bytes()).hexdigest())
                      for f in ("sandiaD_probe4_digest.py", "sandiaD_probe3_digest.py", "sandiaD_probe_digest.py",
                                "cfd/log_bound.py")},
                note="только агрегаты: числа, итерации, коды; строк журнала нет, кроме первой строки FATAL до первой "
                     "законченной итерации (config_fatal.message)",
                log_stats=dict(note=D3.LOG_STATS["text"], by_variant={vid: st for vid, (_, st) in done}))


def load_probe3(path: Path | None = None) -> dict:
    p = path or (HERE / PROBE3_REL)
    return json.loads(Path(p).read_text(encoding="utf-8"))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run-dir", type=Path)
    ap.add_argument("--out", type=Path, default=None, help=f"по умолчанию <run-dir>/{OUT_NAME}")
    ap.add_argument("--plan", action="store_true", help="перечень пробы 4 из итога пробы 3 (JSON) и выйти")
    ap.add_argument("--probe3", type=Path, default=None, help=f"итог пробы 3 (по умолчанию {PROBE3_REL})")
    a = ap.parse_args(argv)
    if a.plan:
        p3 = load_probe3(a.probe3)
        print(json.dumps(dict(plan=plan_from_probe3(p3), r1_flags=r1_flags_review(p3),
                              cold_longer=cold_longer_length(p3)), ensure_ascii=False, indent=1))
        return 0
    if a.run_dir is None or not a.run_dir.is_dir():
        print("[probe4_digest] нужен --run-dir <каталог прогона> (или --plan)", file=sys.stderr)
        return 2
    if not find_cases(a.run_dir):
        print(f"[probe4_digest] в {a.run_dir} нет кейсов пробы 4 (SandiaD3_*_u<число> с _status.json)", file=sys.stderr)
        return 3
    res = digest(a.run_dir)
    out = a.out or (a.run_dir / OUT_NAME)
    out.write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({k: v["summary"] for k, v in res["variants"].items()}
                     | dict(rule=res["wave_a_rule4"]["rule"], build_wave_a=res["wave_a_rule4"]["build_wave_a"]),
                     ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
