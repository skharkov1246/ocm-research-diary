#!/usr/bin/env python3
"""Факторный перебор постановки SU2 колеса, версии 2 и 3 (узел platform/su2 трека ГТУ): один заход вместо шести
вариантов разгона. Семь факторов (сетка у стенок, схема и ограничитель, турбулентность, условие на выходе, разгон,
стартовое поле, CFL) — по плану plan_factorial_v2.json (ортогональный массив 36 сочетаний + 12 сочетаний,
добранных D-оптимально под взаимодействия с сеткой), два колеса (KV-3 ступень 1 и core130, coarse), два повтора.

Зачем. Эталоны SU2 (сессия 03.12.2026, su2bench/benchmark.md) показали: SU2 v8.6.0 исправен, а наша постановка
ломается у стенок — на тетраэдрах без пограничного слоя узлы стенок на полной частоте нефизичны (T до 4 К,
ρ до 20 кг/м³), при любых опробованных рампах; узел geom получил призматический слой (bl_inflate.py, bl_build.py).
Перебор отвечает, какой фактор делает расчёт устойчивым: главные эффекты по уровням, в том числе внутри каждой сетки.

Версия 3 (план plan_factorial_v3.json, make_jobs_su2_v3.py; README, раздел «v3 (03.12.2026)»): сетка bl и общая
часть постановки зафиксированы, шесть факторов (турбулентность, MUSCL и ограничитель, разгон, релаксация Giles, CFL,
сечения по высоте) — массив L18, база — один запуск SU2 до потолка 15 000 итераций (адаптивный CFL не сбрасывается
перезапусками), останов только по NaN или потолку, вердикт — после факта (criteria_v3.py); итоговый рестарт полный —
на машине из него считаются агрегаты поля (field_aggregates), затем он ужимается (compact_restart) и сохраняется.

Подкоманды (на машине их вызывает pack; вручную — для миниатюр и разбора):
  mesh   — сетка одного уровня для колеса: tet (тетраэдры impeller.py без зазора), bl (слой 10 мкм x 1,2 x 15),
           blwf (слой 100 мкм x 1,2 x 5 под функции стенки); один поток Gmsh и BLAS — сетка побитно повторяется.
  one    — один расчёт: сочетание x колесо x повтор -> стратегия sweep_ramp.py (шаги, гейты, удержание), разгон с
           переходами по гейту, потолок итераций (останов детерминирован), проверка поля по итоговому рестарту,
           отпечатки истории для сверки повторов -> fact_record.json.
  pack   — пакет машины: сетка (один раз) и 4–8 расчётов параллельно по np процессов MPI -> pack_summary.json.
  merge  — все fact_record.json -> критерии по расчёту, сверка повторов, главные эффекты факторов.
  rc     — обёртка run_case.py с производным шаблоном (hist, massflow — как sweep_ramp.py; euler — шаг Эйлера).

  python factorial_su2.py pack --design plan_factorial_v2.json --pack 0 --work W --out OUT --su2-src /opt/SU2-src
  python factorial_su2.py one --design plan_factorial_v2.json --combo c07 --wheel core130 --rep 1 \\
         --mesh-dir W/geom/core130_bl --np 2 --mini-iter 3 --time-limit 3000 --work W/c07 --out OUT/c07
  python factorial_su2.py merge --in ../aws/runs/<run_id> --design plan_factorial_v2.json --out fact.json
"""
from __future__ import annotations

import os
import sys

if len(sys.argv) > 1 and sys.argv[1] == "mesh":
    # сетка побитно повторяется только в один поток (Gmsh и BLAS): проверено двумя сборками core130 (md5 совпал)
    for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[_k] = "1"

import argparse  # noqa: E402
import csv  # noqa: E402
import glob  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import shutil  # noqa: E402
import signal  # noqa: E402
import struct  # noqa: E402
import subprocess  # noqa: E402
import time  # noqa: E402
from datetime import datetime, timezone  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import criteria_v3 as C3  # noqa: E402
import run_case as RC  # noqa: E402
import sweep_ramp as SW  # noqa: E402

GEOM = os.path.normpath(os.path.join(HERE, "..", "geom"))
REL = "routes/gtu/platform/su2"
GAMMA, R_GAS = 1.4, 287.058

# ----------------------------------------------------------------------------------------------- факторы
# Уровень: id, title (что это), а для расчёта — set (поля шаблона run_case.py), extra (новые ключи SU2), прочее.
# Ключи сверены с Common/src/CConfig.cpp v8.6.0 (MARKER_WALL_FUNCTIONS, GILES_EXTRA_RELAXFACTOR, AVERAGE_MACH_LIMIT,
# MIXEDOUT_COEFF, CFL_REDUCTION_TURB); значения эталона — su2bench/benchmark.md, п. 2 (Jones, APU_turbocharger).
WF_LINE = "MARKER_WALL_FUNCTIONS= (hub, STANDARD_WALL_FUNCTION, blade, STANDARD_WALL_FUNCTION)"
FACTORS = [
    {"key": "mesh", "title": "сетка у стенок", "levels": [
        {"id": "tet", "title": "тетраэдры без слоя, как во всех прежних прогонах (первый узел 0,3–6 мм), без зазора",
         "build": {"kind": "tet"}},
        {"id": "bl", "title": "призматический слой на лопатке и втулке: первый шаг 10 мкм, рост 1,2, 15 слоёв "
                              "(0,72 мм), без зазора; y+ первого слоя — медиана 11,2 (априорная оценка аудита сетки "
                              "KV-3, лопатка и втулка; y при y+ = 1 — 0,89 мкм), bl_build.py, coarse",
         "build": {"kind": "bl", "h1": 10e-6, "growth": 1.2, "layers": 15}},
        {"id": "blwf", "title": "слой под функции стенки: первый шаг 100 мкм, рост 1,2, 5 слоёв (0,74 мм), без зазора, "
                                "MARKER_WALL_FUNCTIONS (STANDARD_WALL_FUNCTION) на лопатке и втулке",
         "build": {"kind": "bl", "h1": 100e-6, "growth": 1.2, "layers": 5}, "extra_rans": [WF_LINE]},
    ]},
    {"key": "scheme", "title": "схема и ограничитель", "levels": [
        {"id": "roe", "title": "Roe (энтропийная поправка 0,05) + Venkatakrishnan–Wang 0,05, ILU — как v2–v6 f8a0; "
                               "второй порядок MUSCL с плавной рампой",
         "set": {"FLOW_SCHEME": "ROE", "ENTROPY_FIX": "0.05", "LIMITER": "VENKATAKRISHNAN_WANG", "VENKAT": "0.05",
                 "LIN_PREC": "ILU", "LIN_ITER": "10"}, "muscl": True},
        {"id": "jst", "title": "JST (0,5; 0,02), LU_SGS, без MUSCL (центральная схема второго порядка сразу)",
         "set": {"FLOW_SCHEME": "JST", "LIN_PREC": "LU_SGS", "LIN_ITER": "10"}, "muscl": False},
        {"id": "ref", "title": "настройки эталона Jones (APU): Roe 0,001, Venkatakrishnan 0,01, LU_SGS, "
                               "CFL_REDUCTION_TURB 0,5, Tu 5 %, μt/μ 100; второй порядок MUSCL с плавной рампой",
         "set": {"FLOW_SCHEME": "ROE", "ENTROPY_FIX": "0.001", "LIMITER": "VENKATAKRISHNAN", "VENKAT": "0.01",
                 "LIN_PREC": "LU_SGS", "LIN_ITER": "10", "TU": "0.05", "MUT_RATIO": "100"},
         "extra": ["CFL_REDUCTION_TURB= 0.5"], "muscl": True},
    ]},
    {"key": "turb", "title": "турбулентность", "levels": [
        {"id": "sst", "title": "SST (V2003m) с первой итерации", "turb": "SST"},
        {"id": "sa", "title": "Спаларт — Аллмарас (SA_OPTIONS NONE) с первой итерации", "turb": "SA"},
        {"id": "euler_sst", "title": "разгон невязким (SOLVER EULER, все стенки без трения), затем SST с рестарта: "
                                     "в рестарт Эйлера вписываются k и ω набегающего потока (как их ставит SU2)",
         "turb": "SST", "euler_spinup": True},
    ]},
    {"key": "outlet", "title": "условие на выходе", "levels": [
        {"id": "p1d", "title": "Giles STATIC_PRESSURE_1D, релаксация 0,3 (шаблон)",
         "set": {"RELAX_IN": "0.3", "RELAX_OUT": "0.3"}},
        {"id": "p1d_ref", "title": "Giles STATIC_PRESSURE_1D как у Jones: релаксация 1,0, GILES_EXTRA_RELAXFACTOR "
                                   "(0,05; 0,05), AVERAGE_MACH_LIMIT 0,05, MIXEDOUT_COEFF (1; 1e-5; 15)",
         "set": {"RELAX_IN": "1.0", "RELAX_OUT": "1.0", "GILES_EXTRA": "0.05, 0.05"},
         "extra": ["AVERAGE_MACH_LIMIT= 0.05", "MIXEDOUT_COEFF= (1.0, 1.0E-05, 15)"]},
        {"id": "massflow", "title": "Giles MASS_FLOW_OUTLET (0,65 расхода канала x доля частоты) на разгоне и при "
                                    "включении второго порядка, затем давление по замеру и рампа к базе",
         "set": {"RELAX_IN": "0.3", "RELAX_OUT": "0.3"}, "massflow": True},
    ]},
    {"key": "ramp", "title": "разгон", "levels": [
        {"id": "ladder", "title": "лестница частоты 0,30–0,55–0,75–0,90–1,00 с гейтом и откатом (v3 f8a0)"},
        {"id": "ref", "title": "рампы опыта R (su2bench/benchmark.md, п. 4): частота 0 -> 1 за 250 итераций, давление "
                              "сразу к базе за 500; у эталона Jones частота за 500 шагом 39, рампы давления нет (турбина)"},
        {"id": "decouple", "title": "развязка: частота за 450 при лёгком выходе (0,60 оценки), затем нагружение (v2)"},
    ]},
    {"key": "init", "title": "стартовое поле", "levels": [
        {"id": "axial1d", "title": "по одномерному расчёту: M = C1/a1 входа вдоль оси +z (core130 0,56; KV-3 0,47), "
                                   "p и T — статические входа"},
        {"id": "rest", "title": "почти покой: M = 0,05 (как во всех эталонах SU2)", "set": {"INIT_MACH": "0.05"}},
    ]},
    {"key": "cfl", "title": "CFL", "levels": [
        {"id": "cons", "title": "консервативный: CFL 1, адаптация (0,5; 1,05; 0,5; 5)",
         "set": {"CFL": "1.0", "CFL_ADAPT": "YES", "CFL_ADAPT_PARAM": "0.5, 1.05, 0.5, 5.0, 0.1"}},
        {"id": "ref", "title": "адаптивный по эталону Jones: CFL 5, (0,1; 1,2; 5; 30)",
         "set": {"CFL": "5.0", "CFL_ADAPT": "YES", "CFL_ADAPT_PARAM": "0.1, 1.2, 5.0, 30.0"}},
    ]},
]
FACTOR_KEYS = [f["key"] for f in FACTORS]
LEVELS = {f["key"]: {lv["id"]: lv for lv in f["levels"]} for f in FACTORS}

WHEELS = {
    "kv3_stage1": {"case": "custom", "bl_case": "kv3_stage1", "short": "kv3",
                   "about": "KV-3 ступень 1: двусторонний вход, канал одной стороны на половину расхода, π 4,49"},
    "core130": {"case": "core130", "bl_case": "core130", "short": "c130",
                "about": "core130: схема 130 gtu_explore, π 4,25, 22 197 об/мин, D2 0,435 м"},
}

LIGHT_LOAD, BASE_LOAD, M_FRAC = 0.60, 0.75, 0.65   # как v2/v3/v6 перебора f8a0 (make_jobs_su2_kv3_sweep.py)
HIST_DROP = ("Time(sec)",)                          # столбцы времени: в отпечаток повтора не входят
FIELD_T_LO, FIELD_T_HI = 0.5, 3.0                  # узел нефизичен: T вне [0,5 T01; 3 T01] или нечисло
FIELD_BAD_MAX = 1e-3                               # поле физично: нефизичных узлов <= 0,1 %


def run_label(combo: str, wheel: str, rep: int) -> str:
    return f"{combo}_{WHEELS[wheel]['short']}_r{rep}"


def combo_title(levels: dict) -> str:
    return " | ".join(f"{k}={levels[k]}" for k in FACTOR_KEYS)


# ----------------------------------------------------------------------------------------------- стратегия
def _st(name: str, frac: float, iter_: int, **kw) -> dict:
    s = {"name": name, "frac": frac, "iter": int(iter_)}
    s.update(kw)
    return s


def spinup_steps(ramp: str, massflow: bool) -> list:
    """Шаги разгона до номинальной частоты (без перехода ко второму порядку)."""
    hold = {"iter": 200, "max": 3}

    def outlet(s, load, pramp):
        if massflow:
            s.update(outlet="massflow", m_frac=M_FRAC)
        else:
            s.update(load=load, pramp=pramp)
        return s
    if ramp == "ladder":
        return [outlet(_st(f"r{k}_w{int(round(w * 100)):03d}", w, 220, ramp=120, hold=dict(hold)), LIGHT_LOAD, 120)
                for k, w in enumerate((0.30, 0.55, 0.75, 0.90, 1.00), 1)]
    if ramp == "ref":
        return [outlet(_st("a_ref", 1.0, 700, ramp=250, hold=dict(hold)), BASE_LOAD, 500)]
    if ramp == "decouple":
        return [outlet(_st("a_spin", 1.0, 1000, ramp=450, hold=dict(hold)), LIGHT_LOAD, 900)]
    raise ValueError(ramp)


def build_strategy(levels: dict, mj: dict, final_hold: dict | None = None) -> dict:
    """Стратегия sweep_ramp.py для сочетания уровней; mj — JSON сетки (одномерный вход для axial1d)."""
    lv = {k: LEVELS[k][levels[k]] for k in FACTOR_KEYS}
    sch, tb, ou, ra = lv["scheme"], lv["turb"], lv["outlet"], levels["ramp"]
    muscl, mf, euler = bool(sch["muscl"]), bool(ou.get("massflow")), bool(tb.get("euler_spinup"))
    st_set = {}
    for k in ("scheme", "outlet", "cfl", "init"):
        st_set.update(lv[k].get("set", {}))
    if levels["init"] == "axial1d":
        d1 = mj["d1"]
        st_set["INIT_MACH"] = f"{d1['C1'] / math.sqrt(GAMMA * R_GAS * d1['T1']):.4f}"
    st_set.update({"OUTPUT_FILES": "RESTART", "WRT_FREQ": "100"})
    extra = list(sch.get("extra", [])) + list(ou.get("extra", []))
    steps = spinup_steps(ra, mf)
    euler_steps = [s["name"] for s in steps] if euler else []
    if euler:
        t = _st("t_rans", 1.0, 400, hold={"iter": 200, "max": 3})
        if mf:
            t.update(outlet="massflow", m_frac=M_FRAC)
        steps.append(t)
    if muscl:
        o2 = _st("o2", 1.0, 400, muscl=True, muscl_ramp=250, hold={"iter": 200, "max": 2})
        if mf:
            o2.update(outlet="massflow", m_frac=M_FRAC)
        steps.append(o2)
    if mf:
        steps.append(_st("to_p", 1.0, 200, load="measured", muscl=muscl, hold={"iter": 200, "max": 3}))
    steps.append(_st("base", 1.0, 500, load=BASE_LOAD, pramp=300, muscl=muscl, gate="final",
                     hold=dict(final_hold or {"iter": 400, "max": 40})))
    strat = {"id": levels.get("_id", "combo"), "title": combo_title(levels), "axis": "факторный перебор v2",
             "mechanism": "; ".join(f"{k}: {lv[k]['title']}" for k in FACTOR_KEYS),
             "hypothesis": "главные эффекты факторов на устойчивость базы (plan_factorial_v2.json)",
             "levels": {k: levels[k] for k in FACTOR_KEYS}, "steps": steps, "set": st_set, "extra": extra,
             "turb": tb["turb"],
             "transforms": ["hist"], "euler_steps": euler_steps,
             "extra_rans": list(lv["mesh"].get("extra_rans", []))}
    if ra == "ladder":
        strat["backoff"] = {"max_total": 4}
    SW.validate_strategy(strat)
    return strat


# ----------------------------------------------------------------------------------------------- перебор v3
# Общая часть постановки v3 (не фактор): сетка bl (10 мкм x 1,2 x 15, coarse, без зазора), Roe с энтропийной
# поправкой 0,001, FGMRES (шаблон) + LU_SGS 10, CFL_REDUCTION_TURB 0,5, Giles STATIC_PRESSURE_1D на выходе, старт из
# почти покоя M 0,05, турбулентность с первой итерации, адаптация CFL без флип-флопа (ниже). Ключи —
# Common/src/CConfig.cpp v8.6.0; значения — эталон Jones (TestCases/turbomachinery/APU_turbocharger/Jones_restart.cfg:
# ENTROPY_FIX_COEFF 0.001, LINEAR_SOLVER_PREC LU_SGS, CFL_REDUCTION_TURB 0.5, FREESTREAM_TURBULENCEINTENSITY 0.05,
# TURB2LAMVISCRATIO 100, MACH_NUMBER 0.05).
# Вход турбулентности зависит от модели (D24): Tu 5 % и μt/μ 100 читает только SST (CTurbSSTSolver.cpp:119–120 —
# набегающий поток, 764–765 — BC_Inlet_Turbo); у SA ν̃ на входе и в начальном поле = FREESTREAM_NU_FACTOR · ν∞
# (CTurbSASolver.cpp:113–114 и 867), умолчание 3 (CConfig.cpp:1554) — μt/μ = χ·fv1 ≈ 0,21 при χ = 3, cv1 = 7,1.
# Фактор F1 (SST против SA) поэтому — «модель вместе со своим стандартным входом»; уравнивать не стали: у SA χ = 100
# вне диапазона [3, 5] из комментария SU2 (CTurbSASolver.cpp:110), а контроль v2c40 (SA) должен остаться побитно как v2.
# OUTLIER_MITIGATION_PARAM= (999999, 5, 2, 5) — значение-умолчание из config_template.cfg:1598: само смягчение выбросов
# не включается (CEulerSolver.cpp:2585: iter < start -> return), но заданный ключ выключает флип-флоп адаптации CFL
# (CSolver.cpp:1977). У многозонного Jones флип-флоп не работает и так: INNER_ITER не задан -> nInnerIter = 1
# (CConfig.cpp:2829), Res_Count = min(100, nInnerIter − 1) = 0 (CSolver.cpp:1923); у однозонного канала nInnerIter =
# ITER (CConfig.cpp:4656–4657), Res_Count = 100, и на шумном плато флип-флоп прижимал CFL к нижнему пределу
# (CSolver.cpp:2029, 2089) независимо от 5-го параметра (D26).
V3_OUTLIER_LINE = "OUTLIER_MITIGATION_PARAM= (999999, 5, 2, 5)"
V3_FIXED = {
    "mesh": "bl",
    "set": {"FLOW_SCHEME": "ROE", "ENTROPY_FIX": "0.001", "LIN_PREC": "LU_SGS", "LIN_ITER": "10", "TU": "0.05",
            "MUT_RATIO": "100", "INIT_MACH": "0.05", "CFL_ADAPT": "YES", "SPANWISE_KIND": "EQUISPACED"},
    "extra": ["CFL_REDUCTION_TURB= 0.5", V3_OUTLIER_LINE],
    "title": ("сетка bl 10 мкм x 1,2 x 15 (coarse, без зазора); Roe ENTROPY_FIX 0,001; FGMRES + LU_SGS 10; "
              "CFL_REDUCTION_TURB 0,5; вход турбулентности: у SST Tu 5 % и μt/μ 100, у SA ν̃ = 3ν "
              "(FREESTREAM_NU_FACTOR по умолчанию, μt/μ ≈ 0,21) — Tu и μt/μ SA не читает; Giles STATIC_PRESSURE_1D на "
              "выходе; старт M 0,05; турбулентность с первой итерации; адаптация CFL без флип-флопа "
              "(OUTLIER_MITIGATION_PARAM= (999999, 5, 2, 5), как у многозонного Jones)"),
}
FACTORS_V3 = [
    {"key": "turb", "title": "турбулентность", "levels": [
        {"id": "sst", "title": "SST (V2003m); вход: Tu 5 %, μt/μ 100", "turb": "SST"},
        {"id": "sa", "title": "Спаларт — Аллмарас (SA_OPTIONS NONE); вход: ν̃ = 3ν (FREESTREAM_NU_FACTOR по "
                              "умолчанию), μt/μ ≈ 0,21 — F1 смешивает модель и уровень входной турбулентности (D24)",
         "turb": "SA"},
    ]},
    {"key": "limiter", "title": "второй порядок и ограничитель", "levels": [
        {"id": "venkat", "title": "MUSCL + VENKATAKRISHNAN 0,01 (как c09 v2 и эталон Jones по ограничителю)",
         "set": {"LIMITER": "VENKATAKRISHNAN", "VENKAT": "0.01"}, "muscl": True},
        {"id": "nomuscl", "title": "MUSCL_FLOW= NO — первый порядок, как эталон Jones (Jones_restart.cfg:118)",
         "set": {"LIMITER": "VENKATAKRISHNAN", "VENKAT": "0.01"}, "muscl": False},
        {"id": "wang", "title": "MUSCL + VENKATAKRISHNAN_WANG 0,05",
         "set": {"LIMITER": "VENKATAKRISHNAN_WANG", "VENKAT": "0.05"}, "muscl": True},
    ]},
    {"key": "ramp", "title": "разгон", "levels": [
        {"id": "ref", "title": "опыт R: частота 0 -> 1 за 250 итераций, давление к 0,75 оценки за 500 (как c09 v2)"},
        {"id": "ladder", "title": "лестница частоты 0,30–0,55–0,75–0,90–1,00 при лёгком выходе (0,60), затем база"},
        {"id": "slow_n2", "title": "медленно по линии дросселя: 5 подшагов по 200 итераций, частота 0 -> 1 за 1000, "
                                   "давление каждого подшага p ∝ n² (sweep_ramp.n2_ramp_steps), затем 300 итераций "
                                   "на номинале"},
    ]},
    {"key": "relax", "title": "релаксация Giles (среднее)", "levels": [
        {"id": "r03", "title": "заданная 0,3 с полосой по умолчанию GILES_EXTRA_RELAXFACTOR (0,1; 0,1): на выходе "
                               "полоса 0,1·z_max (CEulerSolver.cpp:6464) шире половины высоты сечений (core130: 0,0126 м "
                               "против 0,0117 м), все сечения в полосе — релаксация 0,10–0,26 (10 сечений), до 0,29 "
                               "(5 и 20), а не 0,3 (D20)",
         "set": {"RELAX_IN": "0.3", "RELAX_OUT": "0.3", "GILES_EXTRA": "0.1, 0.1"}},
        {"id": "u03", "title": "равномерная 0,3: GILES_EXTRA_RELAXFACTOR (0,3; 0,1) — в полосе тоже 0,3; Фурье-релаксация "
                               "в полосе 0 (CEulerSolver.cpp:6472, 6476), у нас она 0 и вне полосы (MARKER_GILES)",
         "set": {"RELAX_IN": "0.3", "RELAX_OUT": "0.3", "GILES_EXTRA": "0.3, 0.1"}},
        {"id": "u01", "title": "равномерная 0,1: RELAX_IN = RELAX_OUT = 0,1 при умолчании (0,1; 0,1)",
         "set": {"RELAX_IN": "0.1", "RELAX_OUT": "0.1", "GILES_EXTRA": "0.1, 0.1"}},
    ]},
    {"key": "cfl", "title": "CFL", "levels": [
        {"id": "ref", "title": "как эталон Jones: CFL 5, адаптация (0,1; 1,2; 5; 30) — CFL от 5 до 30: нижний предел "
                               "равен стартовому, ниже 5 не опускается (CSolver.cpp:2089); растёт только при невязке "
                               "линейного решателя < max(0,001; 1e-4) (5-й параметр — умолчание, CSolver.cpp:1956, 1972)",
         "set": {"CFL": "5.0", "CFL_ADAPT_PARAM": "0.1, 1.2, 5.0, 30.0"}},
        {"id": "ref5", "title": "как ref, 5-й параметр 0,1: CFL от 5 до 30, растёт при невязке линейного решателя < 0,1",
         "set": {"CFL": "5.0", "CFL_ADAPT_PARAM": "0.1, 1.2, 5.0, 30.0, 0.1"}},
        {"id": "cons", "title": "консервативный: CFL 1, адаптация (0,5; 1,05; 0,5; 5; 0,1) — CFL от 0,5 до 5",
         "set": {"CFL": "1.0", "CFL_ADAPT_PARAM": "0.5, 1.05, 0.5, 5.0, 0.1"}},
    ]},
    {"key": "nspan", "title": "сечения по высоте (Giles, TURBO_PERF; SPANWISE_KIND EQUISPACED)", "levels": [
        {"id": "n10", "title": "10 сечений (шаблон, как c09 v2)", "set": {"NSPAN": "10"}},
        {"id": "n20", "title": "20 сечений", "set": {"NSPAN": "20"}},
        {"id": "n05", "title": "5 сечений — запасной уровень стратегии вместо 1: при одном сечении EQUISPACED SU2 v8.6.0 "
                               "падает (шаг (max - min)/(n - 1), CPhysicalGeometry.cpp:5045; миниатюра 04.12.2026 — "
                               "Segmentation fault), AUTOMATIC (как Jones) на нашей сетке — отказ «nSpan inflow 43, "
                               "nSpan outflow 23»",
         "set": {"NSPAN": "5"}},
    ]},
]
FACTOR_KEYS_V3 = [f["key"] for f in FACTORS_V3]
LEVELS_V3 = {f["key"]: {lv["id"]: lv for lv in f["levels"]} for f in FACTORS_V3}
HOLD_V3 = {"iter": 200, "max": 10}          # промежуточные шаги: удержаний не больше 10 (D6)
BASE_HOLD_V3 = {"iter": 400, "max": 0}      # база — один запуск до потолка, удержаний нет
ITER_CAP_V3 = 15000
# Уровни сетки вне перебора v2: y+ ~ 1 для шага 3 лестницы (первый шаг 1 мкм: y при y+ = 1 — 0,89–1,2 мкм по аудиту
# сетки KV-3; рост 1,2, 27 слоёв — толщина 0,68 мм, как у bl 0,72 мм)
MESH_EXTRA = {
    "bl_y1": {"id": "bl_y1", "title": "слой y+ ~ 1: первый шаг 1 мкм, рост 1,2, 27 слоёв (0,68 мм), без зазора",
              "build": {"kind": "bl", "h1": 1e-6, "growth": 1.2, "layers": 27}},
}
MESH_LEVELS = dict(LEVELS["mesh"], **MESH_EXTRA)

# Шаг 1 лестницы доверия: численные ключи эталона Jones (Jones_restart.cfg, строки 25–130) на нашей сетке bl, 50 %
# частоты, давление на линии дросселя p ∝ n², 10 000 итераций одним запуском. Граничные условия и зонность — наши, не
# Jones: у Jones втулка и покрышка — стенки с прилипанием (Jones_restart.cfg:63 MARKER_HEATFLUX), у нас покрышка без
# трения (MARKER_EULER шаблона); у Jones две зоны (MULTIZONE, CONFIG_LIST stator + rotor, :12–13), вход — в зоне
# статора, смешивающая плоскость (:68–72), у нас один вращающийся канал. Флип-флоп адаптации CFL выключен
# OUTLIER_MITIGATION_PARAM — у многозонного Jones он не работает (Res_Count = 0, см. V3_FIXED). Сечения: у Jones SPANWISE_KIND не задан
# (умолчание AUTOMATIC, CConfig.cpp:1792) — на нашей сетке AUTOMATIC не запускается (число сечений входа 43 и выхода 23
# разное, CPhysicalGeometry::ComputeNSpan), одно сечение EQUISPACED падает; «Jones точно» — 10 сечений шаблона,
# варианты «NSPAN 1 и 20» — 5 (запасной уровень стратегии вместо 1) и 20.
JONES_SET = {"FLOW_SCHEME": "ROE", "ENTROPY_FIX": "0.001", "LIMITER": "VENKATAKRISHNAN", "VENKAT": "0.01",
             "LIN_PREC": "LU_SGS", "LIN_ITER": "10", "TU": "0.05", "MUT_RATIO": "100", "INIT_MACH": "0.05",
             "CFL": "5.0", "CFL_ADAPT": "YES", "CFL_ADAPT_PARAM": "0.1, 1.2, 5.0, 30.0",
             "RELAX_IN": "1.0", "RELAX_OUT": "1.0", "GILES_EXTRA": "0.05, 0.05",
             "SPANWISE_KIND": "EQUISPACED", "NSPAN": "10"}
JONES_EXTRA = ["CFL_REDUCTION_TURB= 0.5", "AVERAGE_MACH_LIMIT= 0.05", "MIXEDOUT_COEFF= (1.0, 1.0E-05, 15)",
               V3_OUTLIER_LINE]
JONES_VARIANTS = {
    "jones": {"title": "численные ключи Jones: MUSCL NO, Roe 0,001, CFL 5 (0,1; 1,2; 5; 30) без флип-флопа, Giles 1,0 / "
                       "(0,05; 0,05), AVERAGE_MACH_LIMIT 0,05, MIXEDOUT_COEFF (1; 1e-5; 15); 10 сечений шаблона; "
                       "отличия от эталона: покрышка без трения (у Jones — прилипание), один вращающийся канал (у Jones "
                       "две зоны и вход в неподвижной), 50 % частоты, наша сетка"},
    "u03": {"title": "равномерная релаксация Giles 0,3: GILES_EXTRA_RELAXFACTOR (0,3; 0,05)",
            "set": {"RELAX_IN": "0.3", "RELAX_OUT": "0.3", "GILES_EXTRA": "0.3, 0.05"}},
    "rmuscl": {"title": "RAMP_MUSCL: второй порядок (VENKATAKRISHNAN 0,01) с плавной рампой 1000 итераций на базе",
               "muscl": True, "muscl_ramp": 1000},
    "ns05": {"title": "5 сечений (вместо 1 — одно сечение SU2 не принимает)", "set": {"NSPAN": "5"}},
    "ns20": {"title": "20 сечений", "set": {"NSPAN": "20"}},
}
JONES_FRAC, JONES_ITER, JONES_RAMP = 0.5, 10000, 500     # частота 50 %; рампа частоты как у Jones (rotor.cfg: 500)

# Шаг 3: одиночные факторы на победителе v3 (после выполнения критериев v3 на обоих колёсах в обоих повторах)
STEP3_VARIANTS = {
    "shroud_rot": {"title": "покрышка — стенка с прилипанием, вращается с колесом (MARKER_HEATFLUX без MARKER_SHROUD: "
                            "модель закрытого колеса), а не без трения", "shroud": "rotating"},
    "mesh_y1": {"title": "сетка y+ ~ 1 (bl_y1: 1 мкм x 1,2 x 27)", "mesh": "bl_y1"},
}
# Вариант второго порядка для победителя первого порядка (F2 = nomuscl): шаг 4 требует второго порядка, поэтому такой
# победитель идёт дальше только через этот вариант (make_jobs_su2_v3.step3_combos добавляет его сам)
STEP3_MUSCL_ON = {"muscl_on": {"title": "второй порядок на базе: MUSCL + VENKATAKRISHNAN 0,01 с плавной рампой "
                                        "RAMP_MUSCL 1000 итераций (как s1_rmuscl)", "muscl_on": True,
                               "muscl_ramp": 1000}}
# Не строятся (причина — в коде SU2 v8.6.0, не в данных):
STEP3_UNSUPPORTED = {
    "riemann_in": ("вход MARKER_RIEMANN на маркере из MARKER_TURBOMACHINERY идёт в BC_TurboRiemann "
                   "(CIntegration.cpp:130–137), а там для маркера Riemann читается GetKind_Data_Giles "
                   "(CEulerSolver.cpp:5804), который для имени вне MARKER_GILES возвращает элемент за концом массива "
                   "(CConfig.cpp:9839–9844) — неопределённое поведение; ни один TestCase v8.6.0 не сочетает Riemann с "
                   "MARKER_TURBOMACHINERY; миниатюра в 3 итерации корректности не доказывает"),
    "shroud_wall": ("неподвижная покрышка (MARKER_SHROUD) — только на сетке с радиальным зазором: SetShroudVelocity "
                    "обнуляет скорость сетки во всех узлах маркера (CGeometry.cpp:3998–4013), в том числе общих с "
                    "лопаткой, входом и периодичностью (сетка core130 bl без зазора: 246, 30 и 115 + 115 узлов) — "
                    "кромка лопатки у покрышки перестаёт вращаться; у Aachen MARKER_SHROUD стоит на сетке с зазором"),
}


def factor_keys(levels: dict) -> list:
    """Ключи факторов записи: v3 — FACTOR_KEYS_V3, v2 — FACTOR_KEYS (по набору ключей уровней)."""
    if all(k in levels for k in FACTOR_KEYS_V3):
        return list(FACTOR_KEYS_V3)
    return [k for k in FACTOR_KEYS if k in levels]


def combo_title_v3(levels: dict) -> str:
    return " | ".join(f"{k}={levels[k]}" for k in FACTOR_KEYS_V3)


def spinup_steps_v3(ramp: str, base_load: float, light_load: float = LIGHT_LOAD) -> list:
    hold = dict(HOLD_V3)
    if ramp == "ladder":
        return [_st(f"r{k}_w{int(round(w * 100)):03d}", w, 220, ramp=120, load=light_load, pramp=120, hold=dict(hold))
                for k, w in enumerate((0.30, 0.55, 0.75, 0.90, 1.00), 1)]
    if ramp == "ref":
        return [_st("a_ref", 1.0, 700, ramp=250, load=base_load, pramp=500, hold=dict(hold))]
    if ramp == "slow_n2":
        return SW.n2_ramp_steps("n2_", 1.0, 1000, 5, base_load) + [_st("a_hold", 1.0, 300, load=base_load,
                                                                         hold=dict(hold))]
    raise ValueError(ramp)


def build_strategy_v3(levels: dict, mj: dict, run: dict | None = None, variant: str | None = None) -> dict:
    """Стратегия v3 для сочетания уровней FACTORS_V3: разгон по уровню ramp, при MUSCL — шаг o2 (рампа MUSCL 250),
    база — один запуск до потолка (to_cap), полный вывод в рестарт (full_output), гейт final3 только для записи;
    останов — NaN или потолок ("stop": "nan_or_cap"); промежуточные шаги — удержание до 10 порций по 200, затем
    принудительный переход (advance_forced). variant — одиночный фактор шага 3 (STEP3_VARIANTS)."""
    run = run or {}
    lv = {k: LEVELS_V3[k][levels[k]] for k in FACTOR_KEYS_V3}
    muscl = bool(lv["limiter"]["muscl"])
    base_load = float(run.get("base_load", BASE_LOAD))
    cap = int(run.get("iter_cap", ITER_CAP_V3))
    st_set = dict(V3_FIXED["set"])
    for k in ("limiter", "relax", "cfl", "nspan"):
        st_set.update(lv[k].get("set", {}))
    st_set.update({"OUTPUT_FILES": "RESTART", "WRT_FREQ": "100"})
    steps = spinup_steps_v3(levels["ramp"], base_load, float(run.get("light_load", LIGHT_LOAD)))
    if muscl:
        steps.append(_st("o2", 1.0, 400, muscl=True, muscl_ramp=250, hold=dict(HOLD_V3)))
    steps.append(_st("base", 1.0, cap, load=base_load, pramp=300, muscl=muscl, gate="final3", to_cap=True,
                     full_output=True, hold=dict(BASE_HOLD_V3)))
    if variant in STEP3_UNSUPPORTED:
        raise SystemExit(f"вариант шага 3 {variant!r} не строится: {STEP3_UNSUPPORTED[variant]}")
    v = dict(STEP3_VARIANTS, **STEP3_MUSCL_ON)[variant] if variant else {}
    if v.get("muscl_on"):
        if muscl:
            raise SystemExit(f"вариант {variant}: сочетание уже второго порядка")
        steps[-1]["muscl"] = True
        steps[-1]["muscl_ramp"] = int(v["muscl_ramp"])
    strat = {"id": levels.get("_id", "combo"), "title": combo_title_v3(levels) + (f" + {variant}" if variant else ""),
             "axis": "факторный перебор v3", "builder": "v3", "variant": variant,
             "mechanism": V3_FIXED["title"] + "; " + "; ".join(f"{k}: {lv[k]['title']}" for k in FACTOR_KEYS_V3)
             + (f"; шаг 3: {v['title']}" if v else ""),
             "hypothesis": "главные эффекты факторов v3 на сходимость базы (plan_factorial_v3.json)",
             "levels": {k: levels[k] for k in FACTOR_KEYS_V3}, "steps": steps, "set": st_set,
             "extra": list(V3_FIXED["extra"]), "turb": lv["turb"]["turb"],
             "transforms": ["hist"] + list(v.get("transforms", [])), "euler_steps": [], "extra_rans": [],
             "stop": "nan_or_cap"}
    if v.get("shroud"):
        strat["shroud"] = v["shroud"]
    SW.validate_strategy(strat)
    return strat


def build_strategy_jones(variant: str, mj: dict, run: dict | None = None) -> dict:
    """Шаг 1 лестницы: постановка Jones на нашей сетке, 50 % частоты, p ∝ n² (рампа частоты 500 итераций пятью
    подшагами по линии дросселя), база на 50 % одним запуском до потолка JONES_ITER."""
    run = run or {}
    v = JONES_VARIANTS[variant]
    base_load = float(run.get("base_load", BASE_LOAD))
    cap = int(run.get("iter_cap_step1", JONES_ITER))
    st_set = dict(JONES_SET, **v.get("set", {}))
    st_set.update({"OUTPUT_FILES": "RESTART", "WRT_FREQ": "100"})
    steps = SW.n2_ramp_steps("j", JONES_FRAC, JONES_RAMP, 5, base_load)
    base = _st("base", JONES_FRAC, cap, load=base_load, muscl=bool(v.get("muscl")), gate="final3", to_cap=True,
               full_output=True, hold=dict(BASE_HOLD_V3))
    if v.get("muscl_ramp"):
        base["muscl_ramp"] = int(v["muscl_ramp"])
    steps.append(base)
    strat = {"id": f"jones_{variant}", "title": f"шаг 1: {v['title']}", "axis": "лестница доверия, шаг 1",
             "builder": "jones", "variant": variant,
             "mechanism": "постановка эталона Jones (TestCases/turbomachinery/APU_turbocharger/Jones_restart.cfg) "
                          "на сетке bl колеса, 50 % частоты, p ∝ n²; " + v["title"],
             "hypothesis": "сходится ли наша сетка с настройками эталона, который у SU2 сходится",
             "levels": {"variant": variant}, "steps": steps, "set": st_set, "extra": list(JONES_EXTRA),
             "turb": "SST", "transforms": ["hist"], "euler_steps": [], "extra_rans": [], "stop": "nan_or_cap"}
    SW.validate_strategy(strat)
    return strat


def build_combo_strategy(design: dict, combo: str, mj: dict) -> dict:
    """Стратегия сочетания плана: builder v3 (FACTORS_V3, вариант шага 3), v2 (контроль — как в v2, с потолком
    плана) или jones (шаг 1). План без version — v2."""
    run = design.get("run", {})
    c = design["combos"][combo]
    builder = c.get("builder") or ("v3" if int(design.get("version", 2)) >= 3 else "v2")
    levels = dict(c.get("levels", {}), _id=combo)
    if builder == "v3":
        return build_strategy_v3(levels, mj, run, c.get("variant"))
    if builder == "jones":
        return build_strategy_jones(c["variant"], mj, run)
    if builder == "v2":
        hold = {"iter": int(c.get("final_hold_iter", run.get("final_hold_iter", 400))),
                "max": int(c.get("final_hold_max", run.get("final_hold_max", 40)))}
        strat = build_strategy(levels, mj, hold)
        if c.get("stop"):
            strat["stop"] = c["stop"]
            SW.validate_strategy(strat)
        strat["builder"] = "v2"
        return strat
    raise SystemExit(f"сочетание {combo}: неизвестный builder {builder!r}")


# ----------------------------------------------------------------------------------------------- шаблон (rc)
def euler_walls(shroud: str, vaneless: str) -> list:
    w = RC.wall_lines(shroud, vaneless)
    names = [x.strip() for x in w["WALLS"].split(",")[0::2] if x.strip()]
    if w["EULER_LINE"].startswith("MARKER_EULER"):
        names += [x.strip() for x in w["EULER_LINE"].split("(", 1)[1].rstrip(")").split(",")]
    return names


def derive_template(text: str, transforms: list, shroud: str = "slip", vaneless: str = "slip") -> tuple:
    """Как sweep_ramp.derive_template (hist, massflow) и ещё euler: SOLVER EULER, турбулентности нет, все стенки
    MARKER_EULER, из экранного вывода убран RMS_TKE. Каждая замена жёсткая: строки нет — шаблон изменился, отказ."""
    own = [t for t in transforms if t == "euler"]
    text, applied, skipped = SW.derive_template(text, [t for t in transforms if t != "euler"])
    for t in own:
        walls = euler_walls(shroud, vaneless)
        rep = [("SOLVER= RANS\n", "SOLVER= EULER\n"), ("KIND_TURB_MODEL= ${TURB}\n", "KIND_TURB_MODEL= NONE\n"),
               ("${SA_OPTIONS}\n", ""), ("MARKER_HEATFLUX= (${WALLS})\n", f"MARKER_EULER= ({', '.join(walls)})\n"),
               ("${SHROUD_LINE}\n", ""), ("${EULER_LINE}\n", ""), ("RMS_TKE, ", "")]
        for old, new in rep:
            if text.count(old) != 1:
                raise SystemExit(f"правка euler: строка {old.strip()!r} найдена {text.count(old)} раз — шаблон изменился")
            text = text.replace(old, new)
        applied.append(t)
    return text, applied, skipped


def cmd_rc(argv: list) -> int:
    """factorial_su2.py rc --transforms a,b --tpl-dir D -- <ключи run_case.py>"""
    if "--" not in argv:
        raise SystemExit("rc: после своих ключей нужен -- и ключи run_case.py")
    i = argv.index("--")
    ap = argparse.ArgumentParser(prog="factorial_su2.py rc")
    ap.add_argument("--transforms", default="")
    ap.add_argument("--tpl-dir", required=True)
    o = ap.parse_args(argv[:i])
    rest = argv[i + 1:]

    def opt(name, default):
        return rest[rest.index(name) + 1] if name in rest else default
    tr = [t for t in o.transforms.split(",") if t]
    txt, applied, skipped = derive_template(open(RC.TEMPLATE, encoding="utf-8").read(), tr,
                                            opt("--shroud", "stationary"), opt("--vaneless", "as-is"))
    os.makedirs(o.tpl_dir, exist_ok=True)
    path = os.path.join(o.tpl_dir, "impeller_passage_" + ("_".join(applied) or "base") + ".cfg.tpl")
    with open(path, "w", encoding="utf-8") as f:
        f.write(txt)
    print(f"[rc] шаблон {path}; правки {applied}; пропущены {skipped}", flush=True)
    RC.TEMPLATE = path
    return RC.main(rest)


# ----------------------------------------------------------------------------------------------- рестарт SU2
def read_restart(path: str) -> dict:
    """Двоичный рестарт SU2 (CSolver::Read_SU2_Restart_Binary): 5 int32 заголовка (метка 535532, число полей, точек,
    размер числа), имена по 33 байта, данные по точкам (точка — строка). Хвост после данных сохраняется как есть."""
    import numpy as np  # noqa: E402  (есть в venv машины: gmsh, bl_build)
    raw = open(path, "rb").read()
    head = list(struct.unpack("<5i", raw[:20]))
    if head[0] != 535532:
        raise ValueError(f"{path}: не двоичный рестарт SU2 (метка {head[0]})")
    nf, npt = head[1], head[2]
    size = head[3] if head[3] in (4, 8) else 8
    names = [raw[20 + 33 * i:20 + 33 * (i + 1)].split(b"\0")[0].decode() for i in range(nf)]
    off = 20 + 33 * nf
    a = np.frombuffer(raw, dtype="<f8" if size == 8 else "<f4", count=nf * npt, offset=off).reshape(npt, nf)
    return {"head": head, "names": names, "npt": npt, "size": size, "data": a, "tail": raw[off + size * nf * npt:]}


def write_restart(path: str, r: dict) -> None:
    import numpy as np  # noqa: E402
    head = list(r["head"])
    head[1], head[2] = len(r["names"]), r["npt"]
    with open(path, "wb") as f:
        f.write(struct.pack("<5i", *head))
        for nm in r["names"]:
            b = nm.encode()[:32]
            f.write(b + b"\0" * (33 - len(b)))
        f.write(np.ascontiguousarray(r["data"], dtype="<f8" if r["size"] == 8 else "<f4").tobytes())
        f.write(r["tail"])


def sst_freestream(d1: dict, fields: dict) -> dict:
    """k и ω набегающего потока так же, как CTurbSSTSolver (v8.6.0, строки 124–125): k = 1,5 (|V∞| Tu)², ω = ρ∞ k /
    (μ∞ μt/μ); V∞, ρ∞, μ∞ — по начальному полю run_case.py (M = INIT_MACH, статические p, T из p01, T01), μ — Сазерленд
    шаблона (1,716e-5; 273,15; 110,4)."""
    m = float(fields.get("INIT_MACH", RC.NUMERICS["INIT_MACH"]))
    tu = float(fields.get("TU", RC.NUMERICS["TU"]))
    ratio = float(fields.get("MUT_RATIO", RC.NUMERICS["MUT_RATIO"]))
    t = d1["T01"] / (1 + 0.5 * (GAMMA - 1) * m * m)
    p = d1["p01"] * (t / d1["T01"]) ** (GAMMA / (GAMMA - 1))
    rho = p / (R_GAS * t)
    v = m * math.sqrt(GAMMA * R_GAS * t)
    mu = 1.716e-5 * (t / 273.15) ** 1.5 * (273.15 + 110.4) / (t + 110.4)
    k = 1.5 * (v * tu) ** 2
    return {"k": k, "omega": rho * k / (mu * ratio), "rho": rho, "V": v, "T": t, "p": p, "mu": mu}


def add_turb_columns(src: str, dst: str, k: float, omega: float, ndim: int = 3) -> dict:
    """Рестарт Эйлера -> рестарт для SST: столбцы Turb_Kin_Energy и Omega сразу после консервативных
    (CTurbSolver::LoadRestart читает турбулентные переменные с позиции nDim + nVar потока)."""
    r = read_restart(src)
    cons = ["Density"] + [f"Momentum_{c}" for c in "xyz"[:ndim]] + ["Energy"]
    pos = ndim + len(cons)
    if r["names"][ndim:pos] != cons:
        raise SystemExit(f"рестарт {src}: после координат ожидались {cons}, а не {r['names'][ndim:pos]}")
    if "Turb_Kin_Energy" in r["names"] or "Nu_Tilde" in r["names"]:
        raise SystemExit(f"рестарт {src}: турбулентные столбцы уже есть")
    import numpy as np  # noqa: E402
    a = r["data"]
    turb = np.empty((r["npt"], 2), dtype=a.dtype)
    turb[:, 0], turb[:, 1] = k, omega
    r2 = dict(r, names=r["names"][:pos] + ["Turb_Kin_Energy", "Omega"] + r["names"][pos:],
              data=np.hstack([a[:, :pos], turb, a[:, pos:]]))
    write_restart(dst, r2)
    return {"src": os.path.basename(src), "dst": os.path.basename(dst), "points": r["npt"],
            "fields_in": len(r["names"]), "fields_out": len(r2["names"]), "k": k, "omega": omega}


def field_check(path: str, d1: dict) -> dict:
    """Доля нефизичных узлов рестарта: T = p/(ρR), p = (γ−1)(E − ρ|V|²/2) (скорость абсолютная, как хранит SU2) вне
    [0,5 T01; 3 T01] или нечисло; плотность — максимум к медиане. Проверка из su2bench/benchmark.md, п. 5.5: «нет NaN
    и расход сошёлся» проходит и на нефизичном поле."""
    import numpy as np  # noqa: E402
    r = read_restart(path)
    ix = {nm: i for i, nm in enumerate(r["names"])}
    need = ["Density", "Momentum_x", "Momentum_y", "Momentum_z", "Energy"]
    if any(x not in ix for x in need):
        return {"error": f"нет столбцов {need}"}
    a, n = r["data"], r["npt"]
    lo, hi = FIELD_T_LO * d1["T01"], FIELD_T_HI * d1["T01"]
    with np.errstate(all="ignore"):
        rho = a[:, ix["Density"]]
        mom = a[:, [ix["Momentum_x"], ix["Momentum_y"], ix["Momentum_z"]]]
        v2 = (mom ** 2).sum(1) / rho ** 2
        p = (GAMMA - 1) * (a[:, ix["Energy"]] - 0.5 * rho * v2)
        t = p / (rho * R_GAS)
        mach = np.sqrt(v2 / (GAMMA * p / rho))
    good = np.isfinite(t) & (t >= lo) & (t <= hi) & (rho > 0) & (p > 0)
    bad = int(n - good.sum())
    fin = np.isfinite(t)
    rf = rho[np.isfinite(rho) & (rho > 0)]
    med = float(np.median(rf)) if rf.size else float("nan")
    return {"file": os.path.basename(path), "points": n, "bad": bad, "bad_frac": bad / n if n else None,
            "T_bounds_K": [lo, hi], "T_min_K": float(t[fin].min()) if fin.any() else None,
            "T_max_K": float(t[fin].max()) if fin.any() else None,
            "M_abs_max": float(np.nanmax(np.where(np.isfinite(mach), mach, np.nan))) if np.isfinite(mach).any() else None,
            "rho_median": med, "rho_max_over_median": float(rf.max() / med) if rf.size and med > 0 else None,
            "ok": bool(n and bad / n <= FIELD_BAD_MAX)}


WALL_GROUPS = ("hub", "blade", "shroud")
RR2_BINS = (0.0, 0.25, 0.5, 0.75, 0.9, 1.0, 1.1, 1.2, 1.4)        # r/r2 (r2 — радиус выхода колеса, d1["r2"])
DIST_BINS = (0.0, 2e-5, 1e-4, 7.2e-4, 3e-3, float("inf"))         # м до ближайшей стенки: 2 слоя, 1-й мм, слой bl…


def mesh_marker_nodes(path: str) -> dict:
    """Узлы маркеров сетки .su2 (номера с 0, как точки рестарта): {маркер: массив}, NPOIN. Элементы объёма и
    координаты пропускаются (координаты — из рестарта)."""
    import itertools
    import numpy as np  # noqa: E402
    out, npoin = {}, None
    with open(path, encoding="utf-8", errors="replace") as f:
        for ln in f:
            s = ln.strip()
            if s.startswith("NELEM="):
                for _ in itertools.islice(f, int(s.split("=")[1].split()[0])):
                    pass
            elif s.startswith("NPOIN="):
                npoin = int(s.split("=")[1].split()[0])
                for _ in itertools.islice(f, npoin):
                    pass
            elif s.startswith("MARKER_TAG="):
                tag = s.split("=", 1)[1].strip()
                m = int(next(f).split("=")[1])
                ids = set()
                for el in itertools.islice(f, m):
                    ids.update(int(v) for v in el.split()[1:])
                out[tag] = np.array(sorted(ids), dtype=np.int64)
    return {"npoin": npoin, "markers": out}


def _quant(x, qs=(0, 1, 10, 50, 90, 99, 100)) -> dict | None:
    import numpy as np  # noqa: E402
    x = x[np.isfinite(x)]
    return {str(q): float(np.percentile(x, q)) for q in qs} if x.size else None


def field_aggregates(path: str, mesh_su2: str, d1: dict) -> dict:
    """Агрегаты полного рестарта (VOLUME_OUTPUT с PRIMITIVE и RESIDUAL, WRT_RESTART_COMPACT= NO) — в журнал и сводку
    только числа, не строки: (1) где нефизичные узлы (критерий field_check): гистограмма r/r2, квантили z, ближайшая
    стенка (втулка, лопатка, покрышка) и расстояние до неё; (2) Y_Plus на узлах лопатки и втулки — p1, p50, p99;
    (3) доля верхнего 1 % |Residual_Density| по группам узлов (маркеры, у стенки до 0,72 мм, ядро) рядом с долей
    группы во всех узлах. Расстояние до стенки — в пределах канала (периодические образы не учтены — верхняя оценка)."""
    import numpy as np  # noqa: E402
    from scipy.spatial import cKDTree  # noqa: E402
    r = read_restart(path)
    ix = {nm: i for i, nm in enumerate(r["names"])}
    a, n = r["data"], r["npt"]
    mk = mesh_marker_nodes(mesh_su2)
    if mk["npoin"] != n:
        return {"error": f"точек в рестарте {n}, в сетке {mk['npoin']}"}
    xyz = a[:, [ix["x"], ix["y"], ix["z"]]]
    lo, hi = FIELD_T_LO * d1["T01"], FIELD_T_HI * d1["T01"]
    with np.errstate(all="ignore"):
        rho = a[:, ix["Density"]]
        v2 = (a[:, [ix["Momentum_x"], ix["Momentum_y"], ix["Momentum_z"]]] ** 2).sum(1) / rho ** 2
        p = (GAMMA - 1) * (a[:, ix["Energy"]] - 0.5 * rho * v2)
        t = p / (rho * R_GAS)
    bad = ~(np.isfinite(t) & (t >= lo) & (t <= hi) & (rho > 0) & (p > 0))
    rr2 = np.hypot(xyz[:, 0], xyz[:, 1]) / float(d1["r2"])
    dist = {}
    for g in WALL_GROUPS:
        ids = mk["markers"].get(g)
        if ids is not None and ids.size:
            dist[g] = cKDTree(xyz[ids]).query(xyz, k=1)[0]
    groups = sorted(dist)
    dmat = np.vstack([dist[g] for g in groups]) if groups else np.full((1, n), np.inf)
    dmin, near = dmat.min(0), dmat.argmin(0)

    def hist(mask, vals, bins):
        h, _ = np.histogram(np.clip(vals[mask], bins[0], bins[-1] if np.isfinite(bins[-1]) else 1e30), bins=bins)
        return [int(x) for x in h]
    bins_d = list(DIST_BINS[:-1]) + [1e30]
    out = {"file": os.path.basename(path), "points": n, "fields": len(r["names"]),
           "bad": {"count": int(bad.sum()), "frac": float(bad.mean()) if n else None,
                   "r_over_r2_bins": list(RR2_BINS), "r_over_r2_hist_bad": hist(bad, rr2, RR2_BINS),
                   "r_over_r2_hist_all": hist(np.ones(n, bool), rr2, RR2_BINS),
                   "z_quantiles_bad": _quant(xyz[bad, 2]) if bad.any() else None,
                   "nearest_wall_bad": {g: int(((near == i) & bad).sum()) for i, g in enumerate(groups)},
                   "dist_bins_m": [0.0, 2e-5, 1e-4, 7.2e-4, 3e-3, "inf"],
                   "dist_hist_bad": {g: hist(bad & (near == i), dmin, bins_d) for i, g in enumerate(groups)},
                   "dist_hist_all": {g: hist(near == i, dmin, bins_d) for i, g in enumerate(groups)}}}
    if "Y_Plus" in ix:
        yp = a[:, ix["Y_Plus"]]
        out["y_plus"] = {g: (_quant(yp[mk["markers"][g]], (1, 50, 99)) if g in mk["markers"] else None)
                         for g in ("blade", "hub")}
    else:
        out["y_plus"] = None
    if "Residual_Density" in ix:
        res = np.abs(a[:, ix["Residual_Density"]])
        fin = np.isfinite(res)
        thr = float(np.percentile(res[fin], 99)) if fin.any() else float("nan")
        top = fin & (res >= thr)
        grp = np.full(n, "interior", dtype=object)
        grp[dmin <= 7.2e-4] = "near_wall"
        for tag in ("periodic_1", "periodic_2"):
            if tag in mk["markers"]:
                grp[mk["markers"][tag]] = "periodic"
        for tag in ("inlet", "outlet"):
            if tag in mk["markers"]:
                grp[mk["markers"][tag]] = tag
        for g in WALL_GROUPS:
            if g in mk["markers"]:
                grp[mk["markers"][g]] = "wall_" + g
        names = sorted(set(grp.tolist()))
        nt = int(top.sum())
        out["res_density_top1pct"] = {
            "threshold": thr, "n_top": nt,
            "share_of_top": {g: (float(((grp == g) & top).sum() / nt) if nt else None) for g in names},
            "share_of_all": {g: float((grp == g).mean()) for g in names},
            "r_over_r2_hist_top": hist(top, rr2, RR2_BINS)}
    else:
        out["res_density_top1pct"] = None
    return out


SOLUTION_FIELDS = ("Density", "Momentum_x", "Momentum_y", "Momentum_z", "Energy", "Turb_Kin_Energy", "Omega",
                   "Nu_Tilde")
GRID_VEL_FIELDS = ("Grid_Velocity_x", "Grid_Velocity_y", "Grid_Velocity_z")


def compact_restart(path: str) -> dict:
    """Полный рестарт -> координаты, решение и скорости сетки — тот же набор, что SU2 пишет при
    WRT_RESTART_COMPACT= YES во вращающейся системе (COORDINATES, SOLUTION и GRID_VELOCITY, которую SU2 добавляет к
    запрошенным полям при движении сетки: CFlowCompOutput.cpp:62–63; так писались рестарты v2); хвост (метаданные
    итерации) — как есть. Скорости сетки оставлены из осторожности: без них SU2 пишет WARNING и ставит их нулём
    (CFVMFlowSolverBase.inl:883–889), а для ROTATING_FRAME пересчитывает на каждой итерации (CIteration.cpp:77–92)."""
    r = read_restart(path)
    keep = [i for i, nm in enumerate(r["names"]) if nm in ("x", "y", "z") or nm in SOLUTION_FIELDS
            or nm in GRID_VEL_FIELDS]
    if len(keep) == len(r["names"]):
        return {"file": os.path.basename(path), "fields": len(keep), "compacted": False}
    b0 = os.path.getsize(path)
    write_restart(path, dict(r, names=[r["names"][i] for i in keep], data=r["data"][:, keep]))
    return {"file": os.path.basename(path), "fields_from": len(r["names"]), "fields": len(keep), "compacted": True,
            "bytes_from": b0, "bytes": os.path.getsize(path)}


def file_md5(path: str) -> str | None:
    if not path or not os.path.isfile(path):
        return None
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def env_info() -> dict:
    """Окружение расчёта для сверки повторов: md5 SU2_CFD, тип машины (GTU_ITYPE раннера), процессор, ядро OpenBLAS
    (numpy venv при OPENBLAS_VERBOSE=2 печатает «Core: …» — им строится сетка)."""
    import re as _re
    su2 = shutil.which("SU2_CFD")
    cpu = None
    try:
        for ln in open("/proc/cpuinfo", encoding="utf-8", errors="replace"):
            if ln.startswith("model name"):
                cpu = ln.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    core = None
    try:
        r = subprocess.run([sys.executable, "-c", "import numpy; numpy.ones(4) @ numpy.ones(4)"], capture_output=True,
                           text=True, timeout=120, env=dict(os.environ, OPENBLAS_VERBOSE="2"))
        m = _re.search(r"Core:\s*(\S+)", (r.stdout or "") + (r.stderr or ""))
        core = m.group(1) if m else None
    except (OSError, subprocess.SubprocessError):
        pass
    return {"su2_cfd": su2, "su2_cfd_md5": file_md5(su2), "itype": os.environ.get("GTU_ITYPE"), "cpu_model": cpu,
            "openblas_core": core, "nproc": os.cpu_count()}


# ----------------------------------------------------------------------------------------------- отпечатки истории
def history_digest(path: str) -> dict:
    """sha256 строк истории без столбцов времени (значения как их пишет SU2, побитно)."""
    with open(path, newline="", encoding="utf-8", errors="replace") as f:
        rows = list(csv.reader(f))
    if not rows:
        return {"rows": 0, "sha256": None}
    head = [h.strip().strip('"') for h in rows[0]]
    keep = [i for i, h in enumerate(head) if h not in HIST_DROP]
    h = hashlib.sha256()
    for r in rows:
        h.update(("|".join(r[i].strip() for i in keep if i < len(r)) + "\n").encode())
    return {"rows": len(rows) - 1, "sha256": h.hexdigest()}


def run_digest(out_dir: str) -> dict:
    steps = {}
    for p in sorted(glob.glob(os.path.join(out_dir, "*", "history_*.csv"))):
        steps[os.path.relpath(p, out_dir)] = history_digest(p)
    h = hashlib.sha256()
    for k, v in steps.items():
        h.update(f"{k}:{v['sha256']}\n".encode())
    return {"files": steps, "combined": h.hexdigest() if steps else None, "n_files": len(steps)}


def first_difference(a_dir: str, b_dir: str, rel: str) -> dict | None:
    """Первая строка, где истории двух повторов расходятся (без столбцов времени), и наибольшее относительное
    расхождение на ней."""
    pa, pb = os.path.join(a_dir, rel), os.path.join(b_dir, rel)
    if not (os.path.isfile(pa) and os.path.isfile(pb)):
        return None
    ra = list(csv.reader(open(pa, newline="", encoding="utf-8", errors="replace")))
    rb = list(csv.reader(open(pb, newline="", encoding="utf-8", errors="replace")))
    head = [h.strip().strip('"') for h in ra[0]]
    keep = [i for i, h in enumerate(head) if h not in HIST_DROP]
    for n, (x, y) in enumerate(zip(ra[1:], rb[1:]), 1):
        vx, vy = [x[i].strip() for i in keep if i < len(x)], [y[i].strip() for i in keep if i < len(y)]
        if vx != vy:
            rel_max, col = 0.0, None
            for i, a, b in zip(keep, vx, vy):
                try:
                    fa, fb = float(a), float(b)
                    d = abs(fa - fb) / max(abs(fa), abs(fb), 1e-300)
                except ValueError:
                    d = 1.0 if a != b else 0.0
                if d > rel_max:
                    rel_max, col = d, head[i]
            return {"file": rel, "row": n, "max_rel_diff": rel_max, "column": col}
    if len(ra) != len(rb):
        return {"file": rel, "row": min(len(ra), len(rb)), "max_rel_diff": None, "column": "число строк"}
    return None


# ----------------------------------------------------------------------------------------------- исполнитель шагов
def make_runner(strat: dict, ctx: dict, mj: dict, iter_cap: int | None, info: dict):
    """runner(st, state, chunk) для SW.run_strategy — как default_runner sweep_ramp.py, плюс: шаги Эйлера (правка
    шаблона euler), переход Эйлер -> SST (рестарт с k, ω), строки функций стенки только у шагов RANS, потолок итераций
    (порция сверх него не начинается: останов по числу итераций, а не по часам — повторы сравнимы побитно); шаг с
    to_cap (база v3) — один запуск SU2 на все итерации до потолка: локальный CFL сбрасывается к CFL_NUMBER при
    каждом построении решателя (CFVMFlowSolverBase.inl:271–275), порции по 400 итераций его обнуляли бы."""
    euler_names = set(strat.get("euler_steps", []))
    euler_restarts = set()
    me = os.path.abspath(__file__)
    info.setdefault("conversions", [])
    info["iters_run"] = 0

    def runner(st, state_, chunk):
        if iter_cap and info["iters_run"] >= iter_cap:
            info["iter_cap_hit"] = True
            return {"status": "timeout", "seconds": 0.0, "histories": [], "log": {},
                    "error": f"потолок итераций {iter_cap}"}
        nm = st["_dir"]
        out_dir = os.path.join(ctx["work"], nm)
        if st.get("kind") == "plan" and chunk == 0:
            plan_ref, iscale = st["plan"], st.get("iter_scale", 1.0)
        else:
            hold = st["hold"]
            it = int(st["iter"]) if chunk == 0 else int(hold["iter"])
            if st.get("to_cap") and chunk == 0 and iter_cap and not ctx.get("mini_iter"):
                longest = max(int(st.get("ramp", 0)), int(st.get("pramp", 0)), int(st.get("muscl_ramp", 0)))
                it = max(iter_cap - info["iters_run"], longest + 10)
                info["to_cap_iter"] = it
            stage = {"name": nm, "frac": st["frac"], "pfrac": 1.0,
                     "ramp": int(st.get("ramp", 0)) if chunk == 0 else 0,
                     "pramp": int(st.get("pramp", 0)) if chunk == 0 else 0,
                     "iter": it,
                     "muscl": bool(st.get("muscl")) if chunk == 0 else bool(hold.get("muscl", st.get("muscl")))}
            cfl = st.get("cfl") if chunk == 0 else hold.get("cfl", st.get("cfl"))
            if cfl:
                stage["cfl"] = cfl
            os.makedirs(os.path.join(ctx["work"], "_plans"), exist_ok=True)
            plan_ref, iscale = os.path.join(ctx["work"], "_plans", f"{nm}.json"), 1.0
            with open(plan_ref, "w", encoding="utf-8") as f:
                json.dump([stage], f)
        st_run = dict(st)
        if chunk > 0:
            st_run.pop("muscl_ramp", None)
        orig_name = st.get("_orig", st)["name"]
        is_euler = orig_name in euler_names
        s2 = dict(strat, transforms=list(strat.get("transforms", [])) + (["euler"] if is_euler else []),
                  extra=list(strat.get("extra", [])) + ([] if is_euler else list(strat.get("extra_rans", []))))
        state_run = dict(state_)
        if not is_euler and state_.get("restart") in euler_restarts:
            conv_dir = os.path.join(ctx["work"], "_conv")
            os.makedirs(conv_dir, exist_ok=True)
            fs = sst_freestream(mj["d1"], strat.get("set", {}))
            dst = os.path.join(conv_dir, f"{nm}_from_euler.dat")
            c = add_turb_columns(state_["restart"], dst, fs["k"], fs["omega"])
            c.update(step=nm, freestream=fs)
            info["conversions"].append(c)
            state_run["restart"] = dst
        left = ctx["deadline"] - time.monotonic() - SW.STEP_MARGIN_S
        argv = SW.step_argv(ctx, s2, st_run, plan_ref, st["_p_out"], left, out_dir, state_run, iscale)
        argv[2] = me
        res = SW.run_step_subprocess(ctx, argv, out_dir)
        res["argv"] = argv[argv.index("--") + 1:]
        for hp in res.get("histories", []):
            _, dd = RC.read_history(hp)
            info["iters_run"] += len(dd.get("Inner_Iter", []))
        if is_euler and res.get("restart"):
            euler_restarts.add(res["restart"])
        return res
    return runner


# ----------------------------------------------------------------------------------------------- сетка
def cmd_mesh(a) -> int:
    """Сетка уровня a.mesh для колеса a.wheel в a.out (passage_<case>_coarse.su2, impeller_<case>_coarse.json) и
    mesh_info.json (md5, узлы, время). Один поток — сетка повторяется побитно на любой машине той же сборки."""
    if GEOM not in sys.path:
        sys.path.insert(0, GEOM)
    import bl_build as B  # noqa: E402
    import impeller as I  # noqa: E402
    w, lv = WHEELS[a.wheel], MESH_LEVELS[a.mesh]
    b = lv["build"]
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()
    if b["kind"] == "tet":
        name, kw = B.case_build_args(w["bl_case"])
        kw["gap"] = 0.0
        I.build(name, "coarse", out_dir=a.out, step=False, mesh=True, threads=1, **kw)
    else:
        rc = B.main(["--case", w["bl_case"], "--level", "coarse", "--out", a.out, "--gap", "0", "--walls", "blade,hub",
                     "--h1", repr(b["h1"]), "--growth", repr(b["growth"]), "--layers", str(b["layers"]),
                     "--threads", "1"])
        if rc:
            return rc
    su2, js = RC.mesh_paths(w["case"], "coarse", a.out)
    if not (os.path.isfile(su2) and os.path.isfile(js)):
        print(f"нет сетки {su2} или {js}", file=sys.stderr)
        return 3
    h = hashlib.md5()
    with open(su2, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    hdr = RC.read_mesh_header(su2)
    info = {"wheel": a.wheel, "mesh": a.mesh, "build": b, "file": os.path.basename(su2), "md5": h.hexdigest(),
            "bytes": os.path.getsize(su2), "NPOIN": hdr.get("NPOIN"), "NELEM": hdr.get("NELEM"),
            "markers": hdr.get("markers"), "seconds": round(time.time() - t0, 1), "threads": 1}
    with open(os.path.join(a.out, "mesh_info.json"), "w", encoding="utf-8") as f:
        json.dump(info, f, ensure_ascii=False, indent=1)
    print(f"[mesh] {a.wheel} {a.mesh}: узлов {info['NPOIN']}, md5 {info['md5']}, {info['seconds']} с", flush=True)
    return 0


# ----------------------------------------------------------------------------------------------- один расчёт
def load_design(path: str) -> dict:
    return json.load(open(path, encoding="utf-8"))


def task_criteria(summ: dict, field: dict | None) -> dict:
    """Критерии успеха задачи по итогу sweep_ramp (последний итоговый гейт) и проверке поля; повтор — в merge."""
    c = summ.get("criteria") or {}
    last = next((r for r in reversed(summ.get("steps", [])) if r.get("gate", {}).get("established") is not None), None)
    met = (last or {}).get("metrics", {})
    imb, drop = c.get("imbalance_mean"), c.get("rho_drop_orders")
    slope = met.get("rms_rho_slope_per_100")
    out = {
        "imbalance_le_1pct": bool(c.get("sign_ok") and isinstance(imb, float) and imb <= 0.01),
        "residual_drop_ge_3": bool(isinstance(drop, float) and drop >= 3.0),
        "residual_drop_ge_4": bool(isinstance(drop, float) and drop >= 4.0),
        "residual_not_growing": bool(slope is not None and slope <= SW.GATES["final"]["slope_max"]),
        "inflow_steady": bool(isinstance(c.get("m_in_change"), float) and c["m_in_change"] <= SW.GATES["final"]["m_change_tol"]),
        "pr_eta_physical": bool((c.get("physical") or {}).get("ok")),
        "field_physical": bool(field and field.get("ok")),
        "no_nan": summ.get("verdict") not in ("diverged", "error"),
    }
    out["all_but_repeat"] = all(out[k] for k in ("imbalance_le_1pct", "residual_drop_ge_3", "residual_not_growing",
                                                 "inflow_steady", "pr_eta_physical", "field_physical", "no_nan"))
    out["values"] = {"imbalance_mean": imb, "rho_drop_orders": drop, "rms_rho_slope_per_100": slope,
                     "m_in_change": c.get("m_in_change"),
                     "PR_tt": c.get("PR_tt"), "eta_tt": c.get("eta_tt"), "TotTotEff_su2": c.get("TotTotEff_su2"),
                     "PRTT_su2": c.get("PRTT_su2"), "m_in_last": c.get("m_in_last"),
                     "field_bad_frac": (field or {}).get("bad_frac")}
    return out


def stopped_by_time(detail: str | None, iter_cap_hit: bool) -> bool:
    """Расчёт остановлен сроком (часами), а не потолком итераций, NaN, гейтом или успехом: такой повтор побитно не
    сравним (sweep_ramp пишет «срок на базе», «до срока …», «timeout/no_time на шаге …»; у потолка итераций те же
    слова, поэтому отличаем по iter_cap_hit)."""
    d = detail or ""
    return bool(not iter_cap_hit and ("срок" in d or d.startswith(("timeout на шаге", "no_time на шаге"))))


def cmd_one(a) -> int:
    t0 = time.monotonic()
    design = load_design(a.design)
    version = int(design.get("version", 2))
    levels = dict(design["combos"][a.combo].get("levels", {}))
    w = WHEELS[a.wheel]
    su2, js = RC.mesh_paths(w["case"], "coarse", a.mesh_dir)
    mj = json.load(open(js, encoding="utf-8"))
    strat = build_combo_strategy(design, a.combo, mj)
    os.makedirs(a.work, exist_ok=True)
    os.makedirs(a.out, exist_ok=True)
    spath = os.path.join(a.work, "strategy.json")
    with open(spath, "w", encoding="utf-8") as f:
        json.dump(strat, f, ensure_ascii=False, indent=1)
    shutil.copy2(spath, os.path.join(a.out, "strategy.json"))
    label = run_label(a.combo, a.wheel, a.rep)
    info = {}
    orig = SW.run_strategy

    def patched(strat_, ctx, runner=None, clock=time.monotonic):
        return orig(strat_, ctx, runner=make_runner(strat_, ctx, mj, a.iter_cap, info), clock=clock)
    SW.run_strategy = patched
    argv = ["run", "--strategy", spath, "--case", w["case"], "--level", "coarse", "--geom-out", a.mesh_dir,
            "--label", label, "--np", str(a.np), f"--mpi-args={a.mpi_args}", "--time-limit", f"{a.time_limit:.0f}",
            "--work", a.work, "--out", a.out]
    if a.job_max_min:
        argv += ["--job-max-min", str(a.job_max_min), "--reserve-s", str(a.reserve_s)]
    if a.mini_iter:
        argv += ["--mini-iter", str(a.mini_iter)]
    if a.su2_src:
        argv += ["--su2-src", a.su2_src]
    if strat.get("shroud"):
        argv += ["--shroud", strat["shroud"]]
    try:
        rc = SW.main(argv)
    finally:
        SW.run_strategy = orig
    sp = os.path.join(a.out, "sweep_summary.json")
    summ = json.load(open(sp, encoding="utf-8")) if os.path.isfile(sp) else {"verdict": "error", "steps": []}
    field, field_nan = None, None
    fr = os.path.join(a.out, "final_restart.dat")
    if os.path.isfile(fr):
        try:
            field = field_check(fr, mj["d1"])
        except (OSError, struct.error, ValueError) as e:
            field = {"error": f"{type(e).__name__}: {e}"}
    dv = summ.get("divergence") or {}
    if dv.get("restart_before_nan"):
        try:
            field_nan = field_check(os.path.join(a.out, dv["restart_before_nan"]), mj["d1"])
        except (OSError, struct.error, ValueError) as e:
            field_nan = {"error": f"{type(e).__name__}: {e}"}
    minfo_p = os.path.join(a.mesh_dir, "mesh_info.json")
    minfo = json.load(open(minfo_p, encoding="utf-8")) if os.path.isfile(minfo_p) else {}
    # агрегаты полного рестарта (v3: итоговый шаг пишет PRIMITIVE, RESIDUAL, LIMITER) — до ужатия
    aggr, aggr_nan = None, None
    full_out = any(s.get("full_output") for s in strat.get("steps", []))
    if full_out:
        for p_, key in ((fr, "final"), (os.path.join(a.out, dv["restart_before_nan"]) if dv.get("restart_before_nan")
                                        else None, "before_nan")):
            if not p_ or not os.path.isfile(p_):
                continue
            try:
                g = field_aggregates(p_, su2, mj["d1"])
            except (OSError, struct.error, ValueError, KeyError, ImportError) as e:
                g = {"error": f"{type(e).__name__}: {e}"}
            if key == "final":
                aggr = g
            else:
                aggr_nan = g
    env_p = os.environ.get("GTU_ENV_JSON")
    env = json.load(open(env_p, encoding="utf-8")) if env_p and os.path.isfile(env_p) else env_info()
    pr_1d = float(mj["d1"]["PR"]) if mj.get("d1", {}).get("PR") else None     # как ctx["pr_1d"] sweep_ramp.py
    try:
        crit3 = C3.evaluate_run(a.out, pr_1d, field, summ, strat)
    except (OSError, ValueError, KeyError) as e:
        crit3 = {"error": f"{type(e).__name__}: {e}"}
    rec = {
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), "label": label,
        "combo": a.combo, "levels": levels, "builder": strat.get("builder", "v2"), "variant": strat.get("variant"),
        "design_version": version, "wheel": a.wheel, "rep": a.rep,
        "np": a.np, "iter_cap": a.iter_cap, "mini_iter": a.mini_iter, "time_limit_s": a.time_limit,
        "job": os.environ.get("GTU_JOB"), "run_id": os.environ.get("GTU_RUN_ID"),
        "itype": os.environ.get("GTU_ITYPE"), "az": os.environ.get("GTU_AZ_MACHINE") or os.environ.get("GTU_AZ"),
        "mesh": {"dir": os.path.basename(os.path.normpath(a.mesh_dir)), "NPOIN": minfo.get("NPOIN"),
                 "md5": minfo.get("md5"), "build": minfo.get("build")},
        "env": env, "stop_policy": summ.get("stop_policy"), "forced_advances": summ.get("forced_advances"),
        "to_cap_iter": info.get("to_cap_iter"),
        "verdict": summ.get("verdict"), "verdict_step": summ.get("verdict_step"),
        "verdict_detail": summ.get("verdict_detail"), "iter_cap_hit": bool(info.get("iter_cap_hit")),
        "stopped_by_time": stopped_by_time(summ.get("verdict_detail"), bool(info.get("iter_cap_hit"))),
        "iters_total": summ.get("iters_total"), "seconds_total": summ.get("seconds_total"),
        "time_to_base_s": summ.get("time_to_base_s"), "iters_to_base": summ.get("iters_to_base"),
        "backoffs": summ.get("backoffs"), "su2_version": summ.get("su2_version"),
        "steps": [{k: r.get(k) for k in ("dir", "step", "chunk", "status", "rows", "decision", "frac", "p_out",
                                         "outlet", "muscl")} for r in summ.get("steps", [])],
        "criteria_sweep": summ.get("criteria"), "task_criteria": task_criteria(summ, field),
        "criteria_v3": crit3, "field": field, "field_before_nan": field_nan,
        "field_aggregates": aggr, "field_aggregates_before_nan": aggr_nan,
        "divergence": {k: dv.get(k) for k in ("step", "iter_of_stop", "frac_at_stop", "fastest_growing",
                                              "backflow_at_outlet", "su2_error")} if dv else None,
        "euler_to_rans": info.get("conversions"), "digest": run_digest(a.out),
        "sweep_exit": rc, "t_total_s": round(time.monotonic() - t0, 1),
    }
    # рестарты: v2 — только итоговый повтора 1, выполнившего критерии (остальные удалялись — шаг 1b по ним
    # невозможен); v3 (D10) — итоговый и перед NaN у всех расчётов, ужатые до координат, решения и скоростей сетки
    # (агрегаты уже посчитаны): 13 полей x 8 байт на узел — KV-3 ~52 МБ, core130 ~22 МБ
    kept, compact = [], []
    keep_all = version >= 3
    for p in ([fr] if os.path.isfile(fr) else []) + ([os.path.join(a.out, dv["restart_before_nan"])]
                                                    if dv.get("restart_before_nan") else []):
        if keep_all and os.path.isfile(p):
            try:
                compact.append(compact_restart(p))
            except (OSError, struct.error, ValueError) as e:
                compact.append({"file": os.path.basename(p), "error": f"{type(e).__name__}: {e}"})
            kept.append(os.path.relpath(p, a.out))
        elif p == fr and a.rep == 1 and rec["task_criteria"]["all_but_repeat"]:
            kept.append(os.path.relpath(p, a.out))
        elif os.path.isfile(p):
            os.remove(p)
    rec["restarts_kept"] = kept
    rec["restarts_compacted"] = compact
    with open(os.path.join(a.out, "fact_record.json"), "w", encoding="utf-8") as f:
        json.dump(rec, f, ensure_ascii=False, indent=1)
    tc = rec["task_criteria"]
    print(f"[fact] {label}: {rec['verdict']} @ {rec['verdict_step']}; итераций {rec['iters_total']}; дисбаланс "
          f"{tc['values']['imbalance_mean']}; порядков {tc['values']['rho_drop_orders']}; поле "
          f"{(field or {}).get('bad_frac')}; все критерии кроме повтора: {tc['all_but_repeat']}; v3: "
          f"{(crit3 or {}).get('verdict')}", flush=True)
    return 0 if rec["verdict"] not in ("error", "terminated") else 5


# ----------------------------------------------------------------------------------------------- пакет машины
_KIDS: list = []


def _forward_kids(signum, frame):  # noqa: ARG001
    for p in _KIDS:
        if p.poll() is None:
            try:
                p.send_signal(signal.SIGTERM)
            except ProcessLookupError:
                pass


def design_sha(path: str) -> str:
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def cmd_pack(a) -> int:
    t0 = time.monotonic()
    design = load_design(a.design)
    if a.design_sha and design_sha(a.design) != a.design_sha:
        print(f"план {a.design}: sha256 не совпал с заданным в задаче — ветка не та", file=sys.stderr)
        return 4
    pk = design["packs"][a.pack]
    run = design.get("run", {})
    np_ = int(a.np or pk["np"])
    nproc = int(os.environ.get("NPROC") or os.cpu_count() or 1)
    os.makedirs(a.work, exist_ok=True)
    os.makedirs(a.out, exist_ok=True)
    for sig in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
        signal.signal(sig, _forward_kids)
    summary = {"pack": a.pack, "job": pk["job"], "wheel": pk["wheel"], "mesh": pk["mesh"], "np": np_, "nproc": nproc,
               "runs_planned": len(pk["runs"]), "design_sha256": design_sha(a.design), "mini_iter": a.mini_iter,
               "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}
    # np расчёта: из плана (r["np"]: повтор 2 возмущённый — np 7, D25), иначе np пакета; --np задаёт всем
    run_np = {run_label(r["combo"], pk["wheel"], r["rep"]): int(a.np or r.get("np") or np_) for r in pk["runs"]}
    summary["np_runs"] = run_np
    if sum(run_np.values()) > nproc:
        summary["warning"] = f"процессов {sum(run_np.values())} больше ядер {nproc}"
    mesh_dir = os.path.join(a.work, "geom", f"{pk['wheel']}_{pk['mesh']}")
    einfo = env_info()
    summary["env"] = einfo
    env_json = os.path.join(a.out, "env_pack.json")
    with open(env_json, "w", encoding="utf-8") as f:
        json.dump(einfo, f, ensure_ascii=False, indent=1)
    with open(os.path.join(a.out, "env.txt"), "a", encoding="utf-8") as f:
        f.write(f"SU2_CFD md5 {einfo['su2_cfd_md5']} ({einfo['su2_cfd']})\nitype {einfo['itype']}\ncpu {einfo['cpu_model']}\n"
                f"OpenBLAS core {einfo['openblas_core']}\n")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    me = os.path.abspath(__file__)
    su2, js = RC.mesh_paths(WHEELS[pk["wheel"]]["case"], "coarse", mesh_dir)
    tm = time.monotonic()
    if not (os.path.isfile(su2) and os.path.isfile(os.path.join(mesh_dir, "mesh_info.json"))):
        with open(os.path.join(a.out, "mesh.log"), "w", encoding="utf-8") as lf:
            r = subprocess.run([sys.executable, "-u", me, "mesh", "--wheel", pk["wheel"], "--mesh", pk["mesh"],
                                "--out", mesh_dir], stdout=lf, stderr=subprocess.STDOUT, env=env)
        if r.returncode:
            summary.update(error=f"сетка не построена (код {r.returncode}, mesh.log)")
            json.dump(summary, open(os.path.join(a.out, "pack_summary.json"), "w", encoding="utf-8"),
                      ensure_ascii=False, indent=1)
            return 3
    summary["mesh_s"] = round(time.monotonic() - tm, 1)
    os.makedirs(os.path.join(a.out, "mesh"), exist_ok=True)
    for f in glob.glob(os.path.join(mesh_dir, "*.json")):
        shutil.copy2(f, os.path.join(a.out, "mesh", os.path.basename(f)))
    summary["mesh_info"] = json.load(open(os.path.join(mesh_dir, "mesh_info.json"), encoding="utf-8"))
    tl = float(a.time_limit or pk["time_limit_s"])
    procs = []
    for r in pk["runs"]:
        lab = run_label(r["combo"], pk["wheel"], r["rep"])
        cmd = [sys.executable, "-u", me, "one", "--design", a.design, "--combo", r["combo"], "--wheel", pk["wheel"],
               "--rep", str(r["rep"]), "--mesh-dir", mesh_dir, "--np", str(run_np[lab]), "--time-limit", f"{tl:.0f}",
               "--iter-cap", str(int(a.iter_cap or pk.get("iter_cap") or run.get("iter_cap", 0))),
               "--work", os.path.join(a.work, lab),
               "--out", os.path.join(a.out, lab)]
        if a.job_max_min:
            cmd += ["--job-max-min", str(a.job_max_min)]
        if a.mini_iter:
            cmd += ["--mini-iter", str(a.mini_iter)]
        if a.su2_src:
            cmd += ["--su2-src", a.su2_src]
        lf = open(os.path.join(a.out, f"{lab}.out"), "w", encoding="utf-8")
        p = subprocess.Popen(cmd, stdout=lf, stderr=subprocess.STDOUT, env=dict(os.environ, GTU_ENV_JSON=env_json))
        _KIDS.append(p)
        procs.append((lab, p, lf))
    exits = {}
    for lab, p, lf in procs:
        exits[lab] = p.wait()
        lf.close()
    recs = {}
    for lab, _, _ in procs:
        rp = os.path.join(a.out, lab, "fact_record.json")
        if os.path.isfile(rp):
            x = json.load(open(rp, encoding="utf-8"))
            recs[lab] = {k: x.get(k) for k in ("verdict", "verdict_step", "iters_total", "seconds_total",
                                               "iter_cap_hit")} | {"all_but_repeat": x["task_criteria"]["all_but_repeat"],
                                                                   "digest": x["digest"]["combined"],
                                                                   "verdict_v3": (x.get("criteria_v3") or {}).get("verdict")}
        else:
            recs[lab] = {"verdict": "error", "error": "нет fact_record.json"}
        # рабочая папка расчёта (рестарты шагов, копии сетки) больше не нужна: выход уже в OUT
        shutil.rmtree(os.path.join(a.work, lab), ignore_errors=True)
    summary.update(exits=exits, runs=recs, t_total_s=round(time.monotonic() - t0, 1))
    with open(os.path.join(a.out, "pack_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=1)
    print(f"[pack] {pk['job']}: {sum(1 for v in recs.values() if v.get('all_but_repeat'))} из {len(recs)} выполнили "
          f"критерии (без повтора); {summary['t_total_s']} с", flush=True)
    return 0 if all(os.path.isfile(os.path.join(a.out, lab, "fact_record.json")) for lab, _, _ in procs) else 2


# ----------------------------------------------------------------------------------------------- сводка и эффекты
SCORE_RANK = dict(SW.VERDICT_RANK)


def _mean(xs):
    xs = [x for x in xs if x is not None]
    return sum(xs) / len(xs) if xs else None


def main_effects(rows: list, keys: list, ys: dict) -> dict:
    """Главные эффекты: по уровню каждого фактора — число строк и среднее каждого отклика; размах средних; доля
    суммы квадратов фактора (одномерно, η²) — в ортогональном плане главные эффекты не смешаны друг с другом."""
    out = {}
    for k in keys:
        levels = sorted({r["levels"][k] for r in rows})
        eff = {"levels": {}}
        for y, fn in ys.items():
            vals = [(r["levels"][k], fn(r)) for r in rows]
            for lv in levels:   # «сумма прячет потерю»: сколько строк уровня без значения (NaN, короткая база)
                eff["levels"].setdefault(lv, {}).setdefault("n_none", {})[y] = sum(1 for l2, v in vals
                                                                                   if l2 == lv and v is None)
            vals = [(lv, v) for lv, v in vals if v is not None]
            if not vals:
                continue
            gm = sum(v for _, v in vals) / len(vals)
            sst = sum((v - gm) ** 2 for _, v in vals)
            means = {}
            ssb = 0.0
            for lv in levels:
                g = [v for l2, v in vals if l2 == lv]
                if g:
                    means[lv] = sum(g) / len(g)
                    ssb += len(g) * (means[lv] - gm) ** 2
                    # число строк — по каждому отклику: у отклика без значения (None) оно меньше
                    eff["levels"].setdefault(lv, {}).setdefault("n", {})[y] = len(g)
                    eff["levels"][lv][y] = round(means[lv], 4)
            rng = (max(means.values()) - min(means.values())) if means else None
            eff.setdefault("range", {})[y] = round(rng, 4) if rng is not None else None
            eff.setdefault("eta2", {})[y] = round(ssb / sst, 4) if sst > 0 else None
            # при нулевом размахе (например, ни одного успеха) лучшего уровня нет
            eff.setdefault("best_level", {})[y] = max(means, key=means.get) if means and rng and rng > 0 else None
        out[k] = eff
    order = sorted(keys, key=lambda k: -(out[k].get("eta2", {}).get("success") or 0.0))
    return {"factors": out, "order_by_eta2_success": order}


def itype_of(r: dict) -> str | None:
    return r.get("itype") or (r.get("env") or {}).get("itype")


def _pr_eta(r: dict) -> tuple:
    v = (r.get("criteria_v3") or {}).get("values") or {}
    pr, eta = v.get("pr_last"), v.get("eta_last")
    if pr is None or eta is None:
        tv = (r.get("task_criteria") or {}).get("values") or {}
        pr, eta = tv.get("PR_tt"), tv.get("eta_tt")
    return pr, eta


NO_PERF_VERDICTS = ("diverged", "not_base", "error", "stuck", "timeout", "terminated")


def cross_type_match(a: dict, b: dict, tol: float = C3.CRIT["repeat_cross_rel"]) -> dict:
    """Пара повторов, сверяемая с допуском (разные типы машин или возмущённый повтор — другой np, D25): тот же вердикт
    (v3, иначе sweep), π и η в пределах tol (относительно). Оба без базы или оба разошлись — совпадение по вердикту
    (π и η у них не установились и не сравниваются)."""
    va = (a.get("criteria_v3") or {}).get("verdict") or a.get("verdict")
    vb = (b.get("criteria_v3") or {}).get("verdict") or b.get("verdict")
    if va == vb and va in NO_PERF_VERDICTS:
        return {"match": True, "verdicts": [va, vb], "pr_rel_diff": None, "eta_rel_diff": None, "tol": tol,
                "note": "оба без установившегося течения — сверка по вердикту"}
    (pa, ea), (pb, eb) = _pr_eta(a), _pr_eta(b)

    def rel(x, y):
        try:
            x, y = float(x), float(y)
        except (TypeError, ValueError):
            return None
        return abs(x - y) / max(abs(x), abs(y), 1e-300) if math.isfinite(x) and math.isfinite(y) else None
    dp, de = rel(pa, pb), rel(ea, eb)
    ok = bool(va == vb and dp is not None and de is not None and dp <= tol and de <= tol)
    return {"match": ok, "verdicts": [va, vb], "pr_rel_diff": dp, "eta_rel_diff": de, "tol": tol}


def _between_ss(rows: list, key: str, fn, strata: str = "wheel") -> float | None:
    """Межуровневая сумма квадратов фактора внутри страт (колёс), сложенная по стратам."""
    tot, any_ = 0.0, False
    for s in sorted({x[strata] for x in rows}):
        vals = [(x["levels"][key], fn(x)) for x in rows if x[strata] == s]
        vals = [(lv, v) for lv, v in vals if v is not None]
        if len(vals) < 2:
            continue
        gm = sum(v for _, v in vals) / len(vals)
        for lv in {lv for lv, _ in vals}:
            g = [v for l2, v in vals if l2 == lv]
            tot += len(g) * (sum(g) / len(g) - gm) ** 2
        any_ = True
    return tot if any_ else None


def permutation_test(rows: list, keys: list, fn, n_perm: int = 2000, seed: int = 20261203) -> dict:
    """Перестановочный тест главного эффекта со стратами по колесу: отклики переставляются между сочетаниями внутри
    колеса, статистика — межуровневая сумма квадратов фактора (по стратам); p = (1 + число >= наблюдённой)/(1 + n)."""
    import random
    rnd = random.Random(seed)
    out = {}
    for k in keys:
        obs = _between_ss(rows, k, fn)
        if obs is None:
            out[k] = {"stat": None, "p": None}
            continue
        ge = 0
        by = {}
        for i, x in enumerate(rows):
            by.setdefault(x["wheel"], []).append(i)
        vals = [fn(x) for x in rows]
        for _ in range(n_perm):
            perm = list(vals)
            for idx in by.values():
                sub = [vals[i] for i in idx]
                rnd.shuffle(sub)
                for i, v in zip(idx, sub):
                    perm[i] = v
            pr = [dict(x, _y=v) for x, v in zip(rows, perm)]
            st = _between_ss(pr, k, lambda z: z["_y"])
            if st is not None and st >= obs - 1e-12:
                ge += 1
        out[k] = {"stat": round(obs, 6), "p": round((1 + ge) / (1 + n_perm), 4), "n_perm": n_perm}
    return out


def worse_than_level1(rows: list, keys: list, fn, level1: dict) -> dict:
    """«Сумма прячет потерю»: для каждого уровня, кроме первого, — у скольких сочетаний (по колесу) отклик хуже
    среднего уровня 1 того же колеса, и точные пары (сочетания, отличающиеся только этим фактором) — хуже, лучше,
    так же."""
    out = {}
    for k in keys:
        lv1 = level1[k]
        res = {}
        for lv in sorted({x["levels"][k] for x in rows} - {lv1}):
            worse = total = 0
            for w in sorted({x["wheel"] for x in rows}):
                base = [fn(x) for x in rows if x["wheel"] == w and x["levels"][k] == lv1 and fn(x) is not None]
                if not base:
                    continue
                m1 = sum(base) / len(base)
                for x in rows:
                    if x["wheel"] == w and x["levels"][k] == lv and fn(x) is not None:
                        total += 1
                        worse += fn(x) < m1
            pairs = {"worse": 0, "better": 0, "same": 0}
            for x in rows:
                if x["levels"][k] != lv or fn(x) is None:
                    continue
                for y in rows:
                    if (y["wheel"] == x["wheel"] and y["levels"][k] == lv1 and fn(y) is not None
                            and all(y["levels"][j] == x["levels"][j] for j in keys if j != k)):
                        d = fn(x) - fn(y)
                        pairs["worse" if d < 0 else "better" if d > 0 else "same"] += 1
            res[lv] = {"worse_than_level1_mean": worse, "of": total, "exact_pairs": pairs}
        out[k] = {"level1": lv1, "levels": res}
    return out


def merge(paths: list, design: dict | None, root: str) -> dict:
    recs = []
    for p in sorted(paths):
        r = json.load(open(p, encoding="utf-8"))
        r["_dir"] = os.path.dirname(p)
        recs.append(r)
    pairs, dup = {}, []
    for r in recs:   # одна запись на (сочетание, колесо, повтор); вторая (перезапуск задачи) — в duplicates, не в сводку
        g = pairs.setdefault((r["combo"], r["wheel"]), {})
        if r["rep"] in g:
            dup.append(os.path.relpath(os.path.join(r["_dir"], "fact_record.json"), root))
        else:
            g[r["rep"]] = r
    rows, mism = [], []
    v3 = int((design or {}).get("version", 2)) >= 3
    for (combo, wheel), reps in sorted(pairs.items()):
        rs = [reps[k] for k in sorted(reps)]
        match, diff, kind = None, None, None
        if len(rs) >= 2 and (rs[0].get("stopped_by_time") or rs[1].get("stopped_by_time")):
            diff = {"not_comparable": "остановлен сроком, а не потолком итераций: повтор побитно не сравним"}
        elif len(rs) >= 2:
            a, b = rs[0], rs[1]
            same_np = int(a.get("np") or 0) == int(b.get("np") or 0)
            kind = ("bitwise" if itype_of(a) == itype_of(b) and same_np else
                    "perturbed" if itype_of(a) == itype_of(b) else "cross_type")
            bitwise = bool(a["digest"]["combined"] and a["digest"]["combined"] == b["digest"]["combined"]
                           and a.get("verdict") == b.get("verdict"))
            if kind == "bitwise":
                match = bitwise      # один тип машины и тот же np: история побитно та же
            else:
                # разные типы машин (c7a и c7i: в v2 все 16 несовпавших пар — такие) или возмущённый повтор (другой np —
                # другое разбиение и порядок суммирования, D25): тот же вердикт, π и η в 0,1 %
                cr = cross_type_match(a, b)
                match = cr["match"]
                diff = {kind: cr}
            if not bitwise:
                for rel in sorted(set(a["digest"]["files"]) | set(b["digest"]["files"])):
                    if a["digest"]["files"].get(rel) != b["digest"]["files"].get(rel):
                        diff = dict(diff or {}, **(first_difference(a["_dir"], b["_dir"], rel) or {"file": rel}))
                        break
                if a.get("mesh", {}).get("md5") != b.get("mesh", {}).get("md5"):
                    diff = dict(diff or {}, mesh_md5_differs=True)
            if match is False:
                mism.append({"labels": [a["label"], b["label"]], "itypes": [itype_of(a), itype_of(b)], "kind": kind,
                             "np": [a.get("np"), b.get("np")]})
        for r in rs:
            tc = r["task_criteria"]
            c3 = r.get("criteria_v3") or {}
            ok3 = c3.get("verdict") == "success"
            ok = bool((ok3 if v3 else tc["all_but_repeat"]) and match)
            # одиночный расчёт (шаг 1: ns05, ns20 без повтора) успеха не получает; success_no_repeat — с оговоркой
            no_rep = bool(v3 and len(rs) == 1 and ok3)
            cs = r.get("criteria_sweep") or {}
            vv = c3.get("values") or {}
            rows.append({"label": r["label"], "combo": combo, "wheel": wheel, "rep": r["rep"], "levels": r["levels"],
                         "builder": r.get("builder", "v2"), "variant": r.get("variant"),
                         "verdict_v3": c3.get("verdict"), "converged_skill": c3.get("converged_skill"),
                         "criteria_v3": c3.get("criteria"), "values_v3": c3.get("values"), "drops": c3.get("drops"),
                         "avg_cfl_last": (c3.get("values") or {}).get("avg_cfl_last", cs.get("avg_cfl")),
                         "linsol": {"iter": cs.get("linsol_iter"), "res": cs.get("linsol_res"),
                                    "res_last": (c3.get("values") or {}).get("linsol_res_last")},
                         "forced_advances": len(r.get("forced_advances") or []),
                         "verdict": r.get("verdict"), "verdict_step": r.get("verdict_step"),
                         "iters_total": r.get("iters_total"), "seconds_total": r.get("seconds_total"),
                         "iter_cap_hit": r.get("iter_cap_hit"), "stopped_by_time": bool(r.get("stopped_by_time")),
                         "criteria": {k: v for k, v in tc.items() if k != "values"},
                         "values": tc["values"], "repeat_match": match, "repeat_kind": kind,
                         "repeat_first_diff": diff,
                         "success": ok, "success_no_repeat": no_rep, "np": r.get("np"),
                         "base_iters": vv.get("base_iters"), "rho_at_base_offset": vv.get("rho_at_base_offset"),
                         "itype": itype_of(r), "mesh_nodes": (r.get("mesh") or {}).get("NPOIN"),
                         "divergence": r.get("divergence"), "field_before_nan": (r.get("field_before_nan") or {}).get("bad_frac"),
                         "file": os.path.relpath(os.path.join(r["_dir"], "fact_record.json"), root)})
    # для эффектов — один повтор (первый) на сочетание и колесо: повтор — проверка, не новая точка
    first = [x for x in rows if x["rep"] == min(y["rep"] for y in rows if y["combo"] == x["combo"]
                                                and y["wheel"] == x["wheel"])]

    def drop(x):
        v = x["values"].get("rho_drop_orders")
        if v3:
            d = x.get("drops") or {}
            v = d.get("drop_from_base_ref", d.get("drop_from_base_start"))
        return max(-2.0, min(8.0, v)) if isinstance(v, (int, float)) and math.isfinite(v) else None

    def limb(x):
        v = (x.get("values_v3") or {}).get("imbalance_mean") if v3 else x["values"].get("imbalance_mean")
        return math.log10(max(v, 1e-5)) if isinstance(v, (int, float)) and math.isfinite(v) and v > 0 else None
    def neg(fn):
        return lambda x: (None if fn(x) is None else -fn(x))

    def slope(x):
        v = (x.get("values_v3") or {}).get("rms_rho_slope_per_100_iter")
        return max(-1.0, min(1.0, v)) if isinstance(v, (int, float)) and math.isfinite(v) else None

    def worst(fn, w):
        """Отклик с худшим значением w у расчёта без значения (NaN, база не начата или коротка): средние уровня
        с частыми NaN иначе завышаются (выжившие)."""
        return lambda x: (w if fn(x) is None else fn(x))

    def rho_abs(off):
        def f(x):
            v = (x.get("rho_at_base_offset") or {}).get(str(off))
            return v if isinstance(v, (int, float)) and math.isfinite(v) else None
        return f
    if v3:
        # отклики стратегии (раздел 3): вердикт, падение от начала base, наклон, итерация останова (NaN или потолок),
        # дисбаланс; neg_* — со знаком «больше — лучше» (для worse_than_level1)
        ys = {"success": lambda x: 1.0 if x["success"] else 0.0,
              "no_nan": lambda x: 1.0 if (x.get("criteria_v3") or {}).get("no_nan") else 0.0,
              "field_physical": lambda x: 1.0 if (x.get("criteria_v3") or {}).get("field_physical") else 0.0,
              "verdict_rank": lambda x: float(C3.VERDICT_RANK.get(x.get("verdict_v3"), 0)),
              "rho_drop_orders": drop, "log10_imbalance": limb, "neg_log10_imbalance": neg(limb),
              "slope_per_100": slope, "neg_slope_per_100": neg(slope),
              "iters_to_stop": lambda x: float(x["iters_total"]) if isinstance(x.get("iters_total"), (int, float)) else None,
              # с худшим значением у разошедшихся (D29): падение −2, дисбаланс 100 %, наклон +1 порядок на 100
              "rho_drop_orders_w": worst(drop, -2.0), "log10_imbalance_w": worst(limb, 0.0),
              "neg_log10_imbalance_w": neg(worst(limb, 0.0)), "slope_per_100_w": worst(slope, 1.0),
              "neg_slope_per_100_w": neg(worst(slope, 1.0)),
              # абсолютный log10 rms[Rho] на смещениях от начала base — сравнение уровней внутри колеса (D28);
              # длина базы зависит от разгона и удержаний — base_iters рядом
              "base_iters": lambda x: float(x["base_iters"]) if isinstance(x.get("base_iters"), (int, float)) else None}
        for off in C3.ABS_OFFSETS:
            ys[f"rho_abs_{off}"] = rho_abs(off)
            ys[f"neg_rho_abs_{off}"] = neg(rho_abs(off))
    else:
        ys = {"success": lambda x: 1.0 if x["success"] else 0.0,
              "all_but_repeat": lambda x: 1.0 if x["criteria"]["all_but_repeat"] else 0.0,
              "no_nan": lambda x: 1.0 if x["criteria"]["no_nan"] else 0.0,
              "field_physical": lambda x: 1.0 if x["criteria"]["field_physical"] else 0.0,
              "verdict_rank": lambda x: float(SCORE_RANK.get(x["verdict"], 0)),
              "rho_drop_orders": drop, "log10_imbalance": limb}
    oa = set((design or {}).get("oa_combos", []))
    res = {"about": ("Факторный перебор SU2 v2: критерии на расчёт — дисбаланс расхода <= 1 % при прямом течении, "
                     "невязка плотности упала >= 3 порядков и не растёт, расход на входе меняется <= 0,5 % за 200 "
                     "итераций, π и КПД физичны (sweep_ramp.physical), поле "
                     f"физично (нефизичных узлов <= {FIELD_BAD_MAX:.1%}), без NaN, повтор совпал побитно (история без "
                     "столбцов времени) — success. Главные эффекты — по первому повтору; oa — только ортогональный "
                     "массив (оценки не смешаны), all — с добранными сочетаниями."),
           "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
           "runs": len(rows), "pairs": len(pairs),
           "repeat": {"compared": sum(1 for v in pairs.values() if len(v) >= 2),
                      "matched": sum(1 for x in first if x["repeat_match"]),
                      "mismatched": mism,
                      "not_comparable": [x["label"] for x in first if (x["repeat_first_diff"] or {}).get("not_comparable")]},
           "stopped_by_time": [x["label"] for x in rows if x["stopped_by_time"]],
           "duplicates_ignored": dup,
           "success_runs": [x["label"] for x in rows if x["success"]],
           "verdicts": {v: sum(1 for x in rows if x["verdict"] == v) for v in sorted({x["verdict"] for x in rows})},
           "rows": rows}
    if v3:
        res["about"] = ("Факторный перебор SU2 v3: вердикт — criteria_v3.py после факта (без NaN; нефизичных узлов <= "
                        "0,1 %; π и η физичны; rms[Rho] упала >= 3 порядков от опорной строки базы (первая строка base, "
                        "у базы со сменой нагрузки — после рампы давления) и за последние 1000 итераций растёт не "
                        "быстрее +0,005 порядка на 100; дисбаланс <= 0,5 % в среднем за 500 при прямом течении; за "
                        "последние 1000 размах η <= 0,1 п. п., π и расхода на входе <= 0,1 %) — у обоих повторов; "
                        "повтор того же типа машины и np — побитно, возмущённый (np 7) и межтипный — тот же вердикт, π "
                        "и η в 0,1 %. Эффекты — по первому повтору: oa — только сочетания L18 (главная оценка, в ней же "
                        "перестановочный тест со стратами по колесу, worse_than_level1 и oa_extra: взаимодействие F1 x "
                        "F2 и «эффекты» свободных столбцов 7–8 как эталон шума), all — L18 + pred (несбалансированно, "
                        "для справки); v2c40 — вне эффектов. n_none — сколько строк уровня без значения; отклики *_w — "
                        "с худшим значением у разошедшихся; rho_abs_* — абсолютный log10 rms[Rho] на смещениях базы.")
        res["verdicts_v3"] = {v: sum(1 for x in rows if x["verdict_v3"] == v)
                              for v in sorted({str(x["verdict_v3"]) for x in rows})}
        res["converged_skill_runs"] = [x["label"] for x in rows if x.get("converged_skill")]
    eff = {}
    keys = FACTOR_KEYS_V3 if v3 else FACTOR_KEYS
    pool = [x for x in first if (x.get("builder") == "v3" and not x.get("variant"))] if v3 else first
    for wheel in sorted({x["wheel"] for x in pool}) + ["both"]:
        sel = [x for x in pool if wheel == "both" or x["wheel"] == wheel]
        eff[wheel] = {"all": main_effects(sel, keys, ys)}
        if oa:
            eff[wheel]["oa"] = main_effects([x for x in sel if x["combo"] in oa], keys, ys)
        if "mesh" in keys:
            eff[wheel]["within_mesh"] = {m: main_effects([x for x in sel if x["levels"]["mesh"] == m],
                                                         [k for k in keys if k != "mesh"], ys)
                                         for m in sorted({x["levels"]["mesh"] for x in sel})}
    res["effects"] = eff
    if v3:
        sel = [x for x in pool if not oa or x["combo"] in oa]
        res["permutation_test"] = {y: permutation_test(sel, keys, ys[y]) for y in (
            "success", "verdict_rank", "rho_drop_orders_w", "slope_per_100_w", "iters_to_stop", "log10_imbalance_w",
            "rho_abs_6000")}
        level1 = {k: FACTORS_V3[i]["levels"][0]["id"] for i, k in enumerate(FACTOR_KEYS_V3)}
        res["worse_than_level1"] = {y: worse_than_level1(sel, keys, ys[y], level1) for y in (
            "verdict_rank", "rho_drop_orders_w", "neg_slope_per_100_w", "iters_to_stop", "neg_log10_imbalance_w",
            "neg_rho_abs_6000")}
        if design:
            res["oa_extra"] = {w: oa_extras([x for x in sel if w == "both" or x["wheel"] == w], design, {
                y: ys[y] for y in ("verdict_rank", "rho_drop_orders_w", "log10_imbalance_w", "rho_abs_6000")})
                for w in sorted({x["wheel"] for x in sel}) + ["both"]}
    ranking = {}
    for x in first:
        g = ranking.setdefault(x["combo"], {"combo": x["combo"], "levels": x["levels"], "wheels": {}})
        g["wheels"][x["wheel"]] = {"success": x["success"], "verdict": x["verdict"], "drop": x["values"].get("rho_drop_orders"),
                                   "imbalance": x["values"].get("imbalance_mean")}
        if v3:
            g["wheels"][x["wheel"]].update(verdict_v3=x.get("verdict_v3"), drop_w=ys["rho_drop_orders_w"](x),
                                           log10_imbalance_w=ys["log10_imbalance_w"](x))

    def rank_key(g):
        ws = g["wheels"].values()
        k = [-sum(1 for w in ws if w["success"])]
        if v3:
            # ничья по вердикту не решается порядком сочетаний (в v2 c09 встал выше c40 только поэтому): дальше —
            # сумма падений (худшее у разошедшихся) и сумма log10 дисбаланса
            k += [-sum(C3.VERDICT_RANK.get(w.get("verdict_v3"), 0) for w in ws),
                  -sum(w.get("drop_w") or -2.0 for w in ws), sum(w.get("log10_imbalance_w", 0.0) for w in ws)]
        else:
            k += [-sum(SCORE_RANK.get(w["verdict"], 0) for w in ws)]
        return k
    res["combos_ranked"] = sorted(ranking.values(), key=rank_key)
    return res


def oa_extras(rows: list, design: dict, ys: dict) -> dict:
    """Сверх главных эффектов по строкам L18 (только сочетания массива): (1) взаимодействие F1 x F2 — средние
    6 ячеек (турбулентность x ограничитель, по 3 строки на колесо) и сумма квадратов взаимодействия (в L18 столбцы 1 и 2
    — пара, взаимодействие которой не смешано с остальными столбцами); (2) «эффекты» свободных столбцов 7–8 — та же
    статистика, что у фактора, по уровням столбца: эталон шума (по смыслу — смесь взаимодействий, а не чистая ошибка)."""
    combos = design.get("combos", {})
    free = (design.get("array") or {}).get("free_columns_0based") or []
    out = {}
    for y, fn in ys.items():
        pts = [(x, combos[x["combo"]]["row"], fn(x)) for x in rows
               if combos.get(x["combo"], {}).get("source") == "oa" and fn(x) is not None]
        if len(pts) < 6:
            out[y] = {"n": len(pts)}
            continue
        vals = [v for _, _, v in pts]
        gm = sum(vals) / len(vals)
        sst = sum((v - gm) ** 2 for v in vals)

        def means(key):
            g = {}
            for x, row, v in pts:
                g.setdefault(key(x, row), []).append(v)
            return {k: sum(v) / len(v) for k, v in g.items()}, {k: len(v) for k, v in g.items()}
        m1, _ = means(lambda x, row: x["levels"]["turb"])
        m2, _ = means(lambda x, row: x["levels"]["limiter"])
        mc, nc = means(lambda x, row: (x["levels"]["turb"], x["levels"]["limiter"]))
        ss_int = sum(nc[c] * (mc[c] - m1[c[0]] - m2[c[1]] + gm) ** 2 for c in mc)
        fc = {}
        for col in free:
            mm, nn = means(lambda x, row, col=col: row[col])
            ssc = sum(nn[k] * (mm[k] - gm) ** 2 for k in mm)
            fc[str(col + 1)] = {"ss": round(ssc, 6), "eta2": round(ssc / sst, 4) if sst > 0 else None,
                                "means": {str(k): round(v, 4) for k, v in sorted(mm.items())}}
        out[y] = {"n": len(pts), "f1_x_f2_cell_means": {f"{a}|{b}": round(v, 4) for (a, b), v in sorted(mc.items())},
                  "f1_x_f2_cell_n": {f"{a}|{b}": n for (a, b), n in sorted(nc.items())},
                  "f1_x_f2_ss": round(ss_int, 6), "f1_x_f2_eta2": round(ss_int / sst, 4) if sst > 0 else None,
                  "free_columns_1based": fc}
    return out


def cmd_merge(a) -> int:
    paths = [p for p in sorted(glob.glob(os.path.join(a.inp, "**", "fact_record.json"), recursive=True))
             if "/_lost/" not in p.replace(os.sep, "/")]
    if not paths:
        print(f"нет fact_record.json в {a.inp}", file=sys.stderr)
        return 2
    design = load_design(a.design) if a.design else None
    res = merge(paths, design, a.inp)
    res["run_id"] = a.run_id
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
        f.write("\n")
    print(f"расчётов {res['runs']}, пар повторов сверено {res['repeat']['compared']}, совпало "
          f"{res['repeat']['matched']}; успех: {len(res['success_runs'])}; вердикты {res['verdicts']}")
    both = res["effects"].get("both", {}).get("oa") or res["effects"].get("both", {}).get("all")
    if both:
        for k in both["order_by_eta2_success"]:
            e = both["factors"][k]
            print(f"  {k}: η² успеха {e.get('eta2', {}).get('success')}, лучший уровень {e.get('best_level', {}).get('success')}, "
                  + ", ".join(f"{lv} {v.get('success')}" for lv, v in e["levels"].items()))
    print(f"записано: {a.out}")
    if design:
        want = {(r["combo"], p["wheel"], r["rep"]) for p in design["packs"] for r in p["runs"]}
        got = {(x["combo"], x["wheel"], x["rep"]) for x in res["rows"]}
        miss = sorted(want - got)
        if miss:
            print(f"нет записей {len(miss)} расчётов, первые: {miss[:6]}", file=sys.stderr)
            return 3
    return 0


# ----------------------------------------------------------------------------------------------- разбор ключей
def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("mesh")
    m.add_argument("--wheel", required=True, choices=sorted(WHEELS))
    m.add_argument("--mesh", required=True, choices=sorted(MESH_LEVELS))
    m.add_argument("--out", required=True)
    o = sub.add_parser("one")
    o.add_argument("--design", required=True)
    o.add_argument("--combo", required=True)
    o.add_argument("--wheel", required=True, choices=sorted(WHEELS))
    o.add_argument("--rep", type=int, required=True)
    o.add_argument("--mesh-dir", required=True)
    o.add_argument("--np", type=int, required=True)
    o.add_argument("--mpi-args", default="--use-hwthread-cpus")
    o.add_argument("--time-limit", type=float, required=True)
    o.add_argument("--iter-cap", type=int, default=0, help="потолок итераций расчёта (0 — нет)")
    o.add_argument("--job-max-min", type=int, default=None)
    o.add_argument("--reserve-s", type=float, default=240.0)
    o.add_argument("--mini-iter", type=int, default=None)
    o.add_argument("--su2-src", default=None)
    o.add_argument("--work", required=True)
    o.add_argument("--out", required=True)
    p = sub.add_parser("pack")
    p.add_argument("--design", required=True)
    p.add_argument("--design-sha", default=None)
    p.add_argument("--pack", type=int, required=True)
    p.add_argument("--np", type=int, default=None)
    p.add_argument("--time-limit", type=float, default=None)
    p.add_argument("--iter-cap", type=int, default=None)
    p.add_argument("--job-max-min", type=int, default=None)
    p.add_argument("--mini-iter", type=int, default=None)
    p.add_argument("--su2-src", default=None)
    p.add_argument("--work", required=True)
    p.add_argument("--out", required=True)
    g = sub.add_parser("merge")
    g.add_argument("--in", dest="inp", required=True)
    g.add_argument("--design", default=None)
    g.add_argument("--out", required=True)
    g.add_argument("--run-id", default=None)
    return ap


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == "rc":
        return cmd_rc(argv[1:])
    a = build_parser().parse_args(argv)
    return {"mesh": cmd_mesh, "one": cmd_one, "pack": cmd_pack, "merge": cmd_merge}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
