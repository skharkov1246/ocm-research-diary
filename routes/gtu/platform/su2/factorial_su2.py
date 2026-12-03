#!/usr/bin/env python3
"""Факторный перебор постановки SU2 колеса, версия 2 (узел platform/su2 трека ГТУ): один заход вместо шести
вариантов разгона. Семь факторов (сетка у стенок, схема и ограничитель, турбулентность, условие на выходе, разгон,
стартовое поле, CFL) — по плану plan_factorial_v2.json (ортогональный массив 36 сочетаний + 12 сочетаний,
добранных D-оптимально под взаимодействия с сеткой), два колеса (KV-3 ступень 1 и core130, coarse), два повтора.

Зачем. Эталоны SU2 (сессия 03.12.2026, su2bench/benchmark.md) показали: SU2 v8.6.0 исправен, а наша постановка
ломается у стенок — на тетраэдрах без пограничного слоя узлы стенок на полной частоте нефизичны (T до 4 К,
ρ до 20 кг/м³), при любых опробованных рампах; узел geom получил призматический слой (bl_inflate.py, bl_build.py).
Перебор отвечает, какой фактор делает расчёт устойчивым: главные эффекты по уровням, в том числе внутри каждой сетки.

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
                              "(0,72 мм), без зазора; y+ первого слоя ~ 4–8 (bl_build.py, coarse)",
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
         "set": {"RELAX_IN": "1.0", "RELAX_OUT": "1.0"},
         "extra": ["GILES_EXTRA_RELAXFACTOR= (0.05, 0.05)", "AVERAGE_MACH_LIMIT= 0.05",
                   "MIXEDOUT_COEFF= (1.0, 1.0E-05, 15)"]},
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
    (порция сверх него не начинается: останов по числу итераций, а не по часам — повторы сравнимы побитно)."""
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
            stage = {"name": nm, "frac": st["frac"], "pfrac": 1.0,
                     "ramp": int(st.get("ramp", 0)) if chunk == 0 else 0,
                     "pramp": int(st.get("pramp", 0)) if chunk == 0 else 0,
                     "iter": int(st["iter"]) if chunk == 0 else int(hold["iter"]),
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
    w, lv = WHEELS[a.wheel], LEVELS["mesh"][a.mesh]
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
    levels = dict(design["combos"][a.combo]["levels"], _id=a.combo)
    w = WHEELS[a.wheel]
    su2, js = RC.mesh_paths(w["case"], "coarse", a.mesh_dir)
    mj = json.load(open(js, encoding="utf-8"))
    run = design.get("run", {})
    hold = {"iter": int(run.get("final_hold_iter", 400)), "max": int(run.get("final_hold_max", 40))}
    strat = build_strategy(levels, mj, hold)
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
    rec = {
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), "label": label,
        "combo": a.combo, "levels": {k: levels[k] for k in FACTOR_KEYS}, "wheel": a.wheel, "rep": a.rep,
        "np": a.np, "iter_cap": a.iter_cap, "mini_iter": a.mini_iter, "time_limit_s": a.time_limit,
        "job": os.environ.get("GTU_JOB"), "run_id": os.environ.get("GTU_RUN_ID"),
        "itype": os.environ.get("GTU_ITYPE"), "az": os.environ.get("GTU_AZ_MACHINE") or os.environ.get("GTU_AZ"),
        "mesh": {"dir": os.path.basename(os.path.normpath(a.mesh_dir)), "NPOIN": minfo.get("NPOIN"),
                 "md5": minfo.get("md5")},
        "verdict": summ.get("verdict"), "verdict_step": summ.get("verdict_step"),
        "verdict_detail": summ.get("verdict_detail"), "iter_cap_hit": bool(info.get("iter_cap_hit")),
        "stopped_by_time": stopped_by_time(summ.get("verdict_detail"), bool(info.get("iter_cap_hit"))),
        "iters_total": summ.get("iters_total"), "seconds_total": summ.get("seconds_total"),
        "time_to_base_s": summ.get("time_to_base_s"), "iters_to_base": summ.get("iters_to_base"),
        "backoffs": summ.get("backoffs"), "su2_version": summ.get("su2_version"),
        "steps": [{k: r.get(k) for k in ("dir", "step", "chunk", "status", "rows", "decision", "frac", "p_out",
                                         "outlet", "muscl")} for r in summ.get("steps", [])],
        "criteria_sweep": summ.get("criteria"), "task_criteria": task_criteria(summ, field),
        "field": field, "field_before_nan": field_nan,
        "divergence": {k: dv.get(k) for k in ("step", "iter_of_stop", "frac_at_stop", "fastest_growing",
                                              "backflow_at_outlet", "su2_error")} if dv else None,
        "euler_to_rans": info.get("conversions"), "digest": run_digest(a.out),
        "sweep_exit": rc, "t_total_s": round(time.monotonic() - t0, 1),
    }
    # рестарты тяжёлые (KV-3 со слоем — ~60 МБ): поле уже проверено выше; в выгрузку идёт только итоговый рестарт
    # повтора 1, выполнившего критерии (база этапа A), остальные удаляются до сбора
    kept = []
    for p in ([fr] if os.path.isfile(fr) else []) + ([os.path.join(a.out, dv["restart_before_nan"])]
                                                    if dv.get("restart_before_nan") else []):
        if p == fr and a.rep == 1 and rec["task_criteria"]["all_but_repeat"]:
            kept.append(os.path.relpath(p, a.out))
        elif os.path.isfile(p):
            os.remove(p)
    rec["restarts_kept"] = kept
    with open(os.path.join(a.out, "fact_record.json"), "w", encoding="utf-8") as f:
        json.dump(rec, f, ensure_ascii=False, indent=1)
    tc = rec["task_criteria"]
    print(f"[fact] {label}: {rec['verdict']} @ {rec['verdict_step']}; итераций {rec['iters_total']}; дисбаланс "
          f"{tc['values']['imbalance_mean']}; порядков {tc['values']['rho_drop_orders']}; поле "
          f"{(field or {}).get('bad_frac')}; все критерии кроме повтора: {tc['all_but_repeat']}", flush=True)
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
    if np_ * len(pk["runs"]) > nproc:
        summary["warning"] = f"процессов {np_ * len(pk['runs'])} больше ядер {nproc}"
    mesh_dir = os.path.join(a.work, "geom", f"{pk['wheel']}_{pk['mesh']}")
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
               "--rep", str(r["rep"]), "--mesh-dir", mesh_dir, "--np", str(np_), "--time-limit", f"{tl:.0f}",
               "--iter-cap", str(int(a.iter_cap or run.get("iter_cap", 0))), "--work", os.path.join(a.work, lab),
               "--out", os.path.join(a.out, lab)]
        if a.job_max_min:
            cmd += ["--job-max-min", str(a.job_max_min)]
        if a.mini_iter:
            cmd += ["--mini-iter", str(a.mini_iter)]
        if a.su2_src:
            cmd += ["--su2-src", a.su2_src]
        lf = open(os.path.join(a.out, f"{lab}.out"), "w", encoding="utf-8")
        p = subprocess.Popen(cmd, stdout=lf, stderr=subprocess.STDOUT)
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
                                                                   "digest": x["digest"]["combined"]}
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
                    eff["levels"].setdefault(lv, {})["n"] = len(g)
                    eff["levels"][lv][y] = round(means[lv], 4)
            eff.setdefault("range", {})[y] = round(max(means.values()) - min(means.values()), 4) if means else None
            eff.setdefault("eta2", {})[y] = round(ssb / sst, 4) if sst > 0 else None
            eff.setdefault("best_level", {})[y] = max(means, key=means.get) if means else None
        out[k] = eff
    order = sorted(keys, key=lambda k: -(out[k].get("eta2", {}).get("success") or 0.0))
    return {"factors": out, "order_by_eta2_success": order}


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
    rows = []
    for (combo, wheel), reps in sorted(pairs.items()):
        rs = [reps[k] for k in sorted(reps)]
        match, diff = None, None
        if len(rs) >= 2 and (rs[0].get("stopped_by_time") or rs[1].get("stopped_by_time")):
            diff = {"not_comparable": "остановлен сроком, а не потолком итераций: повтор побитно не сравним"}
        elif len(rs) >= 2:
            a, b = rs[0], rs[1]
            match = bool(a["digest"]["combined"] and a["digest"]["combined"] == b["digest"]["combined"]
                         and a.get("verdict") == b.get("verdict"))
            if not match:
                for rel in sorted(set(a["digest"]["files"]) | set(b["digest"]["files"])):
                    if a["digest"]["files"].get(rel) != b["digest"]["files"].get(rel):
                        diff = first_difference(a["_dir"], b["_dir"], rel) or {"file": rel}
                        break
                if a.get("mesh", {}).get("md5") != b.get("mesh", {}).get("md5"):
                    diff = dict(diff or {}, mesh_md5_differs=True)
        for r in rs:
            tc = r["task_criteria"]
            ok = bool(tc["all_but_repeat"] and match)
            rows.append({"label": r["label"], "combo": combo, "wheel": wheel, "rep": r["rep"], "levels": r["levels"],
                         "verdict": r.get("verdict"), "verdict_step": r.get("verdict_step"),
                         "iters_total": r.get("iters_total"), "seconds_total": r.get("seconds_total"),
                         "iter_cap_hit": r.get("iter_cap_hit"), "stopped_by_time": bool(r.get("stopped_by_time")),
                         "criteria": {k: v for k, v in tc.items() if k != "values"},
                         "values": tc["values"], "repeat_match": match, "repeat_first_diff": diff,
                         "success": ok, "itype": r.get("itype"), "mesh_nodes": (r.get("mesh") or {}).get("NPOIN"),
                         "divergence": r.get("divergence"), "field_before_nan": (r.get("field_before_nan") or {}).get("bad_frac"),
                         "file": os.path.relpath(os.path.join(r["_dir"], "fact_record.json"), root)})
    # для эффектов — один повтор (первый) на сочетание и колесо: повтор — проверка, не новая точка
    first = [x for x in rows if x["rep"] == min(y["rep"] for y in rows if y["combo"] == x["combo"]
                                                and y["wheel"] == x["wheel"])]

    def drop(x):
        v = x["values"].get("rho_drop_orders")
        return max(-2.0, min(8.0, v)) if isinstance(v, (int, float)) and math.isfinite(v) else None

    def limb(x):
        v = x["values"].get("imbalance_mean")
        return math.log10(max(v, 1e-5)) if isinstance(v, (int, float)) and math.isfinite(v) and v > 0 else None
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
                      "mismatched": [x["label"] for x in first if x["repeat_match"] is False],
                      "not_comparable": [x["label"] for x in first if (x["repeat_first_diff"] or {}).get("not_comparable")]},
           "stopped_by_time": [x["label"] for x in rows if x["stopped_by_time"]],
           "duplicates_ignored": dup,
           "success_runs": [x["label"] for x in rows if x["success"]],
           "verdicts": {v: sum(1 for x in rows if x["verdict"] == v) for v in sorted({x["verdict"] for x in rows})},
           "rows": rows}
    eff = {}
    for wheel in sorted({x["wheel"] for x in first}) + ["both"]:
        sel = [x for x in first if wheel == "both" or x["wheel"] == wheel]
        eff[wheel] = {"all": main_effects(sel, FACTOR_KEYS, ys)}
        if oa:
            eff[wheel]["oa"] = main_effects([x for x in sel if x["combo"] in oa], FACTOR_KEYS, ys)
        eff[wheel]["within_mesh"] = {m: main_effects([x for x in sel if x["levels"]["mesh"] == m],
                                                     [k for k in FACTOR_KEYS if k != "mesh"], ys)
                                     for m in sorted({x["levels"]["mesh"] for x in sel})}
    res["effects"] = eff
    ranking = {}
    for x in first:
        g = ranking.setdefault(x["combo"], {"combo": x["combo"], "levels": x["levels"], "wheels": {}})
        g["wheels"][x["wheel"]] = {"success": x["success"], "verdict": x["verdict"], "drop": x["values"].get("rho_drop_orders"),
                                   "imbalance": x["values"].get("imbalance_mean")}
    res["combos_ranked"] = sorted(ranking.values(), key=lambda g: (
        -sum(1 for w in g["wheels"].values() if w["success"]),
        -sum(SCORE_RANK.get(w["verdict"], 0) for w in g["wheels"].values())))
    return res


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
    m.add_argument("--mesh", required=True, choices=sorted(LEVELS["mesh"]))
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
