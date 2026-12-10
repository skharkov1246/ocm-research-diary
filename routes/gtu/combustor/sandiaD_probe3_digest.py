#!/usr/bin/env python3
"""Разбор пробы 3 калибровки v3 Sandia D (README камеры, «Калибровка v3», «Проба 3»; пакет jobs_calib_v3_probe3.json,
make_jobs_l123.py --only calib_v3_probe3): вердикт «срыв» каждого варианта R0-R10 (записан до прогона, разбор A пробы 2),
строгие ворота G1-G7 пробы 2 рядом, причина окончания счёта, счёт по воротам и правило волны A пробы 3 (wave_a_rule3).

Разбор журнала - функции sandiaD_probe_digest.py (проба 2; её вывод не меняется - test_probe2_digest_output_unchanged).
Отличия пробы 3:
- начало счёта с химией - times.chemistry_from из _variant.json варианта (холодный старт: --cold, не 5000);
- переходный участок - от него: отображённый старт - 10 итераций (как 5001-5010 пробы 2); холодный старт - 300 итераций
  воспламенения (alphaTemp 0,05 позволяет около 90 K за итерацию - оценка) для строгих ворот; признаки срыва смотрят всё
  после первых 10;
- вердикт «срыв» (COLLAPSE): FOAM FATAL или printStack (в том числе в фазе без химии, log.reactingFoam.cold); код выхода
  30 или 31; bounding k|epsilon; невязка p первого корректора > 0,5; Flow min < 1e-7 с; Tmax ≥ 2999 K или nan.
  SURVIVED - признаков срыва нет и итераций после переходного участка ≥ 300; SHORT - признаков нет, итераций меньше;
  NO_HOT - код 33 (срок до первой записи с химией) или нет итераций с химией без срыва; SETUP - код постановки (2, 10,
  21-28) или нет _status.json. Строгие ворота G1-G7 (PASS/FAIL/INCONCLUSIVE) - рядом (strict), правилу не нужны;
- причина окончания (termination): End в журнале, мягкий срок, FOAM FATAL, сигнал (printStack, «exited on signal»),
  MPI_ABORT, код постановки, неизвестно; фаза и wall_s из _status.json;
- поправка Pope (R7): правило Q5 пробы 2 и решатель не от root (run.solver_user), строки с skipped/clipped защиты оси.

  python3 sandiaD_probe3_digest.py --run-dir <каталог пробы> [--out <probe3_results.json>]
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
    dict(id="K1", key="fatal", text="FOAM FATAL или printStack (и в фазе без химии, log.reactingFoam.cold)"),
    dict(id="K2", key="exit", codes=[30, 31], text="код выхода 30 (решатель) или 31 (reconstructPar)"),
    dict(id="K3", key="bounding", text="bounding k|epsilon"),
    dict(id="K4", key="p0", max=0.5, text="невязка p первого корректора > 0,5 (срыв c5d5 - 0,98; G6 строгая - 0,1)"),
    dict(id="K5", key="flow_dt", min=1e-7, text="setRDeltaT Flow min < 1e-7 с (норма m3g около 7e-7, срыв 2,05e-8)"),
    dict(id="K6", key="Tmax", max=2999.0, text="Tmax ≥ 2999 K (предел термодинамики 3000 K) или nan"),
]
SETUP_CODES = [2, 10, 21, 22, 23, 24, 25, 26, 27, 28]
VERDICTS = dict(COLLAPSE="признак срыва K1-K6 (итерация, признак)",
                SURVIVED=f"признаков срыва нет, итераций после переходного участка ≥ {SURVIVE_MIN}",
                SHORT=f"признаков срыва нет, итераций после переходного участка < {SURVIVE_MIN}",
                NO_HOT="код 33 или нет итераций с химией (без срыва)",
                SETUP="код постановки 2, 10, 21-28 или нет _status.json")
POPE_RULE = dict(D.Q5_RULE, solver_user="не root (run.solver_user задан)", guard_lines="строки с skipped и clipped",
                 text="R7 (поправка Pope, решатель не от root, защита оси): 20 итераций без FATAL, строк popeCorrection "
                      "≥ 20, без nan, RASModel kEpsilon, run.solver_user задан, в строках есть skipped/clipped; прошёл - "
                      "A8 и A9 возвращаются в волну A, нет - остаются вне её")
R0_EXPECT = dict(D.Q0_EXPECT, source="probe2_results.json (6ec0): Q0 FAIL@5136; c5d5_summary.json: P1 collapse_iter 5136",
                 text="контроль R0 (повтор P1 и Q0) действителен, если первое строгое нарушение - 5136 ± 3 при "
                      "подтверждённом _variant.json; иначе варианты горячего старта (R2-R5, R8-R10) не ранжируются, "
                      "холодные (R1, R6) и Pope (R7) читаются")

# Варианты: id, хвост --tag, машина, изменение против P1 c5d5 (одно), ключи цепочки сверх общих, np, итераций с химией,
# запись, хранить, итераций без химии (холодный старт), вид старта, что проверяет, заявленное (requested) сверх базы.
BASE_EXPECT = dict(turb="kEpsilon", C1=1.52, mesh="m3g", chem="tdac", edc="v2005", init="fdab", max_dt=3e-4,
                   isat_tau_width_s=None, hot_chemistry="on", diag=True, coflow="tnf", pilot="tud")
CASES = (
    dict(id="R0", tag="r0", machine="A", change="нет (повтор P1 и Q0); запись каждые 10, хранятся 6 - поля 5080-5130 "
         "до срыва остаются в processor*", args="", np=12, hot=160, write=10, keep=6, cold=None, start="mapped",
         why="детерминизм (контроль); поля перед срывом для разбора Δ(5130 - 5000) по ближнему полю, входу и шву", exp={}),
    dict(id="R1", tag="r1", machine="B", change="--init cold --cold 5300 (холодный старт учебника, без отображения)",
         args="--init cold --cold 5300", np=32, hot=1500, write=100, keep=3, cold=5300, start="cold",
         why="H1/H2 вместе: устойчив ли шаблон v3 на m3g без отображения fdab; 5300 итераций без химии - 2,5 прохода по 320 "
             "ячейкам оси при 0,15 ячейки за итерацию (как 1500 на m1 учебника - оценка)",
         exp=dict(init="cold", cold_iters=5300)),
    dict(id="R2", tag="r2", machine="A", change="Q1 + Q2 + Q3 вместе: --max-dt 1e-4 --mesh m2p --isat-tau-width 6e-6 "
         "(правило 4 пробы 2; три изменения - итог не делится между ними)", args="--max-dt 1e-4 --isat-tau-width 6e-6",
         mesh="m2p", np=20, hot=420, write=50, keep=3, cold=None, start="mapped",
         why="записано правилом 4 пробы 2 до прогона (оба разбора считают вариант неинформативным - отступление)",
         exp=dict(mesh="m2p", max_dt=1e-4, isat_tau_width_s=6e-6)),
    dict(id="R3", tag="r3", machine="A", change="--mesh m3t (m3g без хвоста z > 0,4987 м: рядов 294, всё внутри fdab)",
         args="", mesh="m3t", np=12, hot=800, write=50, keep=3, cold=None, start="mapped",
         why="H2: шов дальнего поля - ряды 294-319 m3g после mapFields остаются со значениями 0.orig", exp=dict(mesh="m3t")),
    dict(id="R4", tag="r4", machine="A", change="--pilot bulk (пилот 11,4 м/с, I 6,28 % - как v2; A11)",
         args="", pilot="bulk", np=8, hot=500, write=50, keep=3, cold=None, start="mapped",
         why="H1 (часть): профиль пилота TUD против отображённого канала пилота fdab (k в 4-20 раз меньше)",
         exp=dict(pilot="bulk")),
    dict(id="R5", tag="r5", machine="A", change="--coflow v2 (I 4,71 %, L 19,7 мм; отказ от T2; A10)",
         args="", coflow="v2", np=8, hot=500, write=50, keep=3, cold=None, start="mapped",
         why="H6: турбулентность спутного потока T2 (νt спутного в ~19 раз меньше - оценка)", exp=dict(coflow="v2")),
    dict(id="R6", tag="r6", machine="B", change="--init cold --cold 1500 (холодный старт, длина без химии - как учебник)",
         args="--init cold --cold 1500", np=24, hot=1500, write=100, keep=3, cold=1500, start="cold",
         why="то же, что R1, при 1500 итерациях без химии (0,7 прохода по оси m3g): хватает ли длины учебника",
         exp=dict(init="cold", cold_iters=1500)),
    dict(id="R7", tag="r7", machine="A", change="--turb kEpsilonPope: решатель не от root (setpriv), защита оси в теле "
         "C++ (r < 3 r оси пропуск, |chi| ≤ 1, chi < 0 - неявный сток)", args="", turb="kEpsilonPope", np=2, hot=20,
         write=10, keep=3, cold=None, start="pope",
         why="поправка Pope собирается (dynamicCode не от root) и считает 20 итераций; Q5 пробы 2 - FATAL checkSecurity",
         exp=dict(turb="kEpsilonPope")),
    dict(id="R8", tag="r8", machine="B", change="--frozen (повтор Q4; причина окончания счёта пишется)", args="--frozen",
         np=2, hot=1000, write=50, keep=3, cold=None, start="frozen",
         why="H3: расходится ли поток без химии от отображённого старта (Q4: G6 0,100097 на 5064, код 30 на 5278 без FATAL)",
         exp=dict(hot_chemistry="off")),
    dict(id="R9", tag="r9", machine="B", change="--frozen на --mesh m3t (без химии, без шва)", args="--frozen", mesh="m3t",
         np=2, hot=1000, write=50, keep=3, cold=None, start="frozen",
         why="H2 без химии: против R8 - вклад шва в переходный процесс потока", exp=dict(hot_chemistry="off", mesh="m3t")),
    dict(id="R10", tag="r10", machine="B", change="--frozen с --pilot bulk (без химии)", args="--frozen", pilot="bulk",
         np=2, hot=1000, write=50, keep=3, cold=None, start="frozen",
         why="H1 без химии: против R8 - вклад несогласия входа пилота", exp=dict(hot_chemistry="off", pilot="bulk")),
)
CASE = {c["id"]: c for c in CASES}
EXPECT = {c["id"]: dict(BASE_EXPECT, **c["exp"]) for c in CASES}
RE_POPE3 = re.compile(r"^(?:\[\d+\]\s*)?popeCorrection: .* skipped (\d+) clipped (\d+)")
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


def collapse_marks(P: dict, t0: int) -> list[dict]:
    """признаки срыва K1, K3-K6 по итерациям после t0 + EXCL['collapse'] (K1 - на любой итерации)"""
    k = {x["id"]: x for x in COLLAPSE}
    out = []
    fat = P.get("fatal")
    if fat:
        out.append(dict(mark="K1", iter=fat["iter"], detail=f"{fat['kind']}"
                        f"{'' if fat['rank'] is None else ' на ранге %d' % fat['rank']}"))
    lo = t0 + EXCL["collapse"]
    for n in sorted(P["iters"]):
        if n <= lo:
            continue
        r = P["iters"][n]
        if r["bounding"]:
            out.append(dict(mark="K3", iter=n, detail="bounding " + ", ".join(r["bounding"])))
        p0 = r["p0"]
        if p0 is not None and (p0 != p0 or p0 > k["K4"]["max"]):
            out.append(dict(mark="K4", iter=n, detail=f"p первого корректора {p0:g}"))
        fm = r["flow_min"]
        if fm is not None and (fm != fm or fm < k["K5"]["min"]):
            out.append(dict(mark="K5", iter=n, detail=f"Flow min {fm:.3g} с"))
        t = r["Tmax"]
        if t is not None and (t != t or t >= k["K6"]["max"]):
            out.append(dict(mark="K6", iter=n, detail=f"Tmax {t:g} K"))
    order = {x["id"]: i for i, x in enumerate(COLLAPSE)}
    return sorted(out, key=lambda v: (v["iter"] if v["iter"] is not None else -1, order[v["mark"]]))


def termination(lines: list[str], st: dict | None, var: dict | None, P: dict) -> dict:
    """почему кончился счёт: end | deadline | fatal | signal | mpi_abort | setup | no_status | unknown"""
    code = (st or {}).get("exit_code")
    run = (var or {}).get("run") or {}
    tail = lines[-200:]
    sig = next((m for m in (RE_SIGNAL.search(ln) for ln in tail) if m), None)
    if st is None:
        kind = "no_status"
    elif code in SETUP_CODES:
        kind = "setup"
    elif P.get("fatal") and P["fatal"]["kind"] == "FOAM FATAL":
        kind = "fatal"
    elif P.get("fatal") or sig:
        kind = "signal"
    elif any(RE_MPI_ABORT.search(ln) for ln in tail):
        kind = "mpi_abort"
    elif run.get("stopped_early") or code == 33:
        kind = "deadline"
    elif any(RE_END.match(ln) for ln in tail) and code in (0, 32):
        kind = "end"
    else:
        kind = "unknown"
    return dict(kind=kind, exit_code=code, phase=(st or {}).get("phase"), wall_s=(st or {}).get("wall_s"),
                signal=int(next(g for g in sig.groups() if g)) if sig else None,
                stopped_early=run.get("stopped_early"), log_has_end=any(RE_END.match(ln) for ln in tail))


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
    return dict(log=name, last_iter=C["last_iter"], fatal=C["fatal"],
                bounding_iters=sum(1 for r in its.values() if r["bounding"]), p0_max=max(p0) if p0 else None,
                s_per_iter_last=spi, s_per_iter_clock_last=spc,
                end=any(RE_END.match(ln) for ln in lines[-50:]))


def digest_case(case: Path, vid: str) -> dict:
    st = json.loads((case / "_status.json").read_text(encoding="utf-8")) if (case / "_status.json").exists() else None
    var = json.loads((case / "_variant.json").read_text(encoding="utf-8")) if (case / "_variant.json").exists() else None
    t0 = int(float(((var or {}).get("times") or {}).get("chemistry_from") or 0)) or None
    lines, logname = read_log(case, "log.reactingFoam")
    cold = cold_summary(case)
    return evaluate(lines, logname, st, var, vid, case.name, t0, cold)


def evaluate(lines, logname, st, var, vid, case="", t0=None, cold=None) -> dict:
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
    marks = collapse_marks(P, t0)
    if cold and cold.get("fatal"):
        marks.insert(0, dict(mark="K1", iter=cold["fatal"]["iter"], detail="фаза без химии: " + cold["fatal"]["kind"]))
    code = (st or {}).get("exit_code")
    if st is not None and code in COLLAPSE[1]["codes"] and not any(m["mark"] == "K1" for m in marks):
        marks.append(dict(mark="K2", iter=P["last_iter"], detail=f"_status.json: exit_code {code}"))
    if st is None or code in SETUP_CODES:
        verdict = "SETUP"
    elif marks:
        verdict = "COLLAPSE"
    elif code == 33 or n_hot == 0:
        verdict = "NO_HOT"
    elif gated >= SURVIVE_MIN:
        verdict = "SURVIVED"
    else:
        verdict = "SHORT"
    fm = marks[0] if marks else None
    ok_decl, mism = _declared(var, vid)
    np_ = ((var or {}).get("requested") or {}).get("np") or c["np"]
    spi, span = D.s_per_iter(P["iters"], t_hot0=t0)
    spc, _ = D.s_per_iter(P["iters"], field="clock", t_hot0=t0)
    eq = spi * np_ / 12.0 if spi is not None else None
    run = (var or {}).get("run") or {}
    pope = [RE_POPE3.match(ln) for ln in lines]
    pope = [m for m in pope if m]
    out = dict(case=case, log=logname, verdict=verdict,
               summary=verdict + (f"@{fm['iter']} ({fm['mark']})" if fm else f" (n_hot {n_hot}, после участка {gated})"),
               first_collapse=fm, collapse_marks=dict(Counter(m["mark"] for m in marks)),
               strict=dict(verdict=strict, first_violation=first, n_violations=len(vio),
                           per_gate=dict(Counter(v["gate"] for v in vio)),
                           violations_at_first_iter=[v["gate"] for v in vio if first and v["iter"] == first["iter"]]),
               chemistry_from=t0, exclude_to=ex_hi, collapse_from=t0 + EXCL["collapse"], n_hot=n_hot,
               gated_iters=gated, last_iter=P["last_iter"], exit_code=code, np=np_,
               s_per_iter_last=spi, s_per_iter_span_iters=span, s_per_iter_clock_last=spc, s_per_iter_np12_equiv=eq,
               affordable=(eq <= D.AFFORD["max_s_per_iter_np12"]) if eq is not None else None,
               termination=termination(lines, st, var, P), cold_phase=cold,
               diag_at_first_collapse=D._diag_at(P["iters"], fm["iter"] if fm else None),
               diag_at_first_violation=D._diag_at(P["iters"], first["iter"] if first else None),
               hot_chemistry=("off" if frozen else "on"), declared_ok=ok_decl, declared_mismatches=mism,
               pope_lines_in_log=P["pope_lines"], pope_nan=P["pope_nan"], RASModel_in_log=P["RASModel"],
               pope_guard_lines=len(pope), pope_skipped_max=max((int(m.group(1)) for m in pope), default=None),
               pope_clipped_max=max((int(m.group(2)) for m in pope), default=None),
               solver_user=run.get("solver_user"))
    if c["start"] == "pope":
        out["pope"] = pope_verdict(out)
    return out


def pope_verdict(r: dict) -> dict:
    """правило R7: Q5 пробы 2 + решатель не от root + строки защиты оси"""
    q5 = D.q5_verdict(dict(r, fatal_iter=(r["first_collapse"] or {}).get("iter")
                           if (r["first_collapse"] or {}).get("mark") == "K1" else None))
    why = list(q5["reasons"])
    if not r.get("solver_user"):
        why.append("run.solver_user не задан - решатель шёл от root (или run не записан)")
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


def wave_a_rule3(res: dict) -> dict:
    """правило волны A пробы 3 (первое совпадение; README, «Проба 3»). Волна A строится, только если вариант на m3g
    дожил (SURVIVED: ≥ 300 итераций после переходного участка без признаков срыва) при подтверждённом заявленном:
    1 - R1 или R6 (холодный старт) - волна A с холодного старта; 2 - R4 (--pilot bulk); 3 - R5 (--coflow v2);
    4 - R3 (m3t) - шов: волна A не строится, проба 4 - Q0 + заполнение хвоста продолжением ряда 293;
    5 - R2 (m2p, три изменения) и по карману - волна A на m2p (11 кейсов, отступление); 6 - ничего: проба 4 (PROBE4).
    Контроль R0 недействителен - правила 2-5 (горячий старт) не применяются; правила 1 и 6 - да."""
    ctl = r0_control(res.get("R0"))
    base = dict(r0_control_valid=ctl["valid"], r0_control_failure=ctl["failure"],
                r0_first_violation_iter=ctl["first_violation_iter"],
                survived=sorted(k for k in res if _surv(res, k)),
                pope=(res.get("R7") or {}).get("pope", {}).get("wave_a"))
    cold = [k for k in ("R6", "R1") if _surv(res, k)]     # R6 первым: 1500 без химии дешевле 5300
    if cold:
        c = CASE[cold[0]]
        return dict(base, rule=1, build_wave_a=True, variant=cold[0], fix_args=f"--init cold --cold {c['cold']}",
                    reason=f"{cold[0]} (холодный старт, m3g) дожил: волна A - с холодного старта, без отображения fdab; "
                           "цена кейса - с/итерацию фаз без химии и с химией этого варианта",
                    readme_deviation="волна A - --init cold вместо --init fdab")
    if ctl["valid"]:
        for rule, vid, args, dev in ((2, "R4", "--pilot bulk", "A11: пилот однородный 11,4 м/с вместо профиля TUD"),
                                     (3, "R5", "--coflow v2", "T2: спутный поток как v2 (I 4,71 %, L 19,7 мм)")):
            if _surv(res, vid):
                return dict(base, rule=rule, build_wave_a=True, variant=vid, fix_args=args, readme_deviation=dev,
                            reason=f"{vid} дожил на m3g с горячего старта fdab: волна A + {args}")
        if _surv(res, "R3"):
            return dict(base, rule=4, build_wave_a=False, variant="R3", fix_args=None,
                        reason="R3 (m3t, без шва) дожил: шов дальнего поля причинен; m3t теряет станции z/D 75 - волна A "
                               "не строится",
                        next_probe=["Q0 + заполнение рядов 294-319 m3g продолжением ряда 293 после mapFields (новый код)"])
        r2 = res.get("R2") or {}
        if _surv(res, "R2") and r2.get("affordable"):
            return dict(base, rule=5, build_wave_a=True, variant="R2",
                        fix_args="--mesh m2p --max-dt 1e-4 --isat-tau-width 6e-6", cases=11,
                        readme_deviation="три изменения сразу (m2p, T6, окно ISAT) - вклад каждого не выделен",
                        reason="R2 дожил и по карману: волна A на m2p, A1 = A3 (11 кейсов)")
    out = dict(base, rule=6, build_wave_a=False, fix_args=None, next_probe=list(PROBE4),
               reason="ни один вариант на m3g не дожил" + ("" if ctl["valid"] else
                                                           " (контроль R0 недействителен - горячий старт не ранжируется)"))
    return out


def mechanism(res: dict) -> dict:
    """толкование (только чтение; правило - wave_a_rule3)"""
    v = {k: (res.get(k) or {}).get("verdict") for k in CASE}
    m = {}
    cold_ok = v["R1"] == "SURVIVED" or v["R6"] == "SURVIVED"
    if cold_ok and v["R0"] == "COLLAPSE":
        m["H1/H2"] = "без отображения fdab шаблон v3 на m3g держится: спусковой механизм - горячий старт (вход или шов)"
    if v["R1"] == "COLLAPSE" and v["R6"] == "COLLAPSE":
        m["template"] = "оба холодных старта сорвались: шаблон v3 на m3g неустойчив сам по себе - проба 4 (PROBE4)"
    if v["R3"] == "SURVIVED":
        m["H2"] = "без шва дальнего поля горячий старт держится: шов причинен"
    elif v["R3"] == "COLLAPSE":
        m["H2"] = "без шва срыв остаётся: шов не единственная причина"
    if v["R4"] == "SURVIVED":
        m["H1_pilot"] = "однородный пилот снимает срыв: несогласие входа пилота с отображённым полем причинно"
    if v["R5"] == "SURVIVED":
        m["H6"] = "спутный поток v2 снимает срыв: T2 причинно"
    if v["R8"] in ("SURVIVED", "SHORT"):
        m["H3"] = "без химии поток от отображённого старта не расходится (G6 пробы 2 у Q4 - строгая формальность)"
    elif v["R8"] == "COLLAPSE":
        m["H3"] = "без химии поток расходится: причина в потоке или постановке"
    if v["R8"] == "COLLAPSE" and v["R9"] in ("SURVIVED", "SHORT"):
        m["H2_frozen"] = "без химии шов причинен (R9 без шва держится)"
    if v["R8"] == "COLLAPSE" and v["R10"] in ("SURVIVED", "SHORT"):
        m["H1_frozen"] = "без химии вход пилота причинен (R10 держится)"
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
                survive_min=SURVIVE_MIN, verdicts=VERDICTS, affordable=D.AFFORD, pope_rule=POPE_RULE,
                r0_expect=R0_EXPECT, variants=res, missing=[k for k in CASE if k not in res],
                pope=(res.get("R7") or {}).get("pope"), wave_a_rule3=wave_a_rule3(res), mechanism=mechanism(res),
                code={f: dict(file=f"routes/gtu/combustor/{f}", sha256=hashlib.sha256((HERE / f).read_bytes()).hexdigest())
                      for f in ("sandiaD_probe3_digest.py", "sandiaD_probe_digest.py")},
                note="только агрегаты: числа, итерации, коды; строк журнала нет")


def acceptance() -> list[str]:
    """строки acceptance пакета пробы 3 (make_jobs_l123.pkg_calib_v3_probe3)"""
    return ([f"{k['id']}: {k['text']}" for k in COLLAPSE]
            + [f"переходный участок после chemistry_from: признаки срыва - {EXCL['collapse']} итераций; строгие ворота - "
               f"{EXCL['mapped']} (отображённый старт), {EXCL['cold']} (холодный старт, воспламенение)",
               "вердикт: " + "; ".join(f"{k} - {v}" for k, v in VERDICTS.items()),
               "строгие ворота G1-G7 пробы 2 - рядом (strict: PASS/FAIL/INCONCLUSIVE, счёт по воротам); правилу не нужны",
               D.AFFORD["text"], POPE_RULE["text"], R0_EXPECT["text"],
               "правило волны A пробы 3 (первое совпадение) - wave_a_rule3 в probe3_results.json: 1 - R1 или R6 дожил "
               "(холодный старт); 2 - R4 (--pilot bulk); 3 - R5 (--coflow v2); 4 - R3 (m3t): шов, проба 4; 5 - R2 и по "
               "карману (m2p, 11 кейсов); 6 - ничего: проба 4; при недействительном R0 правила 2-5 не применяются",
               "дожить 300-400 итераций не значит устойчиво на 8000",
               "разбор: python3 routes/gtu/combustor/sandiaD_probe3_digest.py --run-dir <каталог пробы>"])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run-dir", required=True, type=Path)
    ap.add_argument("--out", type=Path, default=None, help=f"по умолчанию <run-dir>/{OUT_NAME}")
    a = ap.parse_args(argv)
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
