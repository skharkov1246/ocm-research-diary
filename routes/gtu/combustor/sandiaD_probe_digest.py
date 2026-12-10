#!/usr/bin/env python3
"""Разбор пробы 2 калибровки v3 Sandia D (README камеры, «Калибровка v3», «Проба 2»; пакет jobs_calib_v3_probe2.json,
make_jobs_l123.py --only calib_v3_probe2): вердикт каждого варианта Q0-Q5 по воротам GATES, записанным до прогона, цена
итерации, место первого нарушения по fieldMinMax (calib_sandiaD.sh --diag) и правило волны A (wave_a_fix).

Вход - каталог выхода пробы (корень $GTU_OUT задачи или скачанный runs/<прогон>/calib-sandiaD-v3-probe2): кейсы
SandiaD3_*_q0 ... _q5 (имя - хвост --tag цепочки), в каждом _status.json, _variant.json, log.reactingFoam.gz (или
log.reactingFoam). Выход - probe2_results.json (схема sandiaD_probe2/1): только агрегаты - числа, номера итераций,
координаты, коды; строк журнала нет.

Привязка строк журнала к итерации (reactingFoam v2512, reactingFoam.C и Time::run): «Time scales min/max: / Flow = a, b»
печатается до «Time = N» и задаёт шаг итерации N; невязки, «min/max(T)», «bounding», «popeCorrection» - внутри
итерации N; «ExecutionTime = a s  ClockTime = b s» - её конец (a - процессорное время мастера, b - по часам); строки fieldMinMax (functionObjects::execute в Time::run) идут после
ExecutionTime итерации N и относятся к N; FOAM FATAL - к начатой итерации. n_hot - номер последней начатой итерации
минус начало счёта с химией (times.chemistry_from, 5000).

  python3 sandiaD_probe_digest.py --run-dir <каталог пробы> [--out <probe2_results.json>]
Коды: 0 - записано; 2 - ключи; 3 - нет кейсов пробы (SandiaD3_*_q<цифра>).
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCHEMA = "sandiaD_probe2/1"
OUT_NAME = "probe2_results.json"
T_HOT0 = 5000                         # запись 5000 fdab - начало счёта с химией (--init fdab)
EXCLUDE_ITERS = [5001, 5010]          # переходный участок после отображения полей: G3-G7 его не смотрят

# Ворота варианта (раздел 5 плана пробы 2; записаны до прогона). Порядок - порядок проверки при равной итерации.
GATES = [
    dict(id="G1", key="fatal", exit_codes=[0, 32],
         text="нет FOAM FATAL; _status.json: exit_code 0 или 32"),
    dict(id="G2", key="n_hot", min=300, target=400,
         text="n_hot ≥ 300 (цель 400); меньше без нарушений - INCONCLUSIVE, не FAIL"),
    dict(id="G3", key="bounding",
         text="нет «bounding k|epsilon» после итерации 5010"),
    dict(id="G4", key="thermo",
         text="нет предупреждений janafThermo о минусе и о пределе итераций по T"),
    dict(id="G5", key="Tmax", max=2300.0, max_step=10.0, step_frozen="rise",
         text="Tmax ≤ 2300 K и |ΔTmax| ≤ 10 K за итерацию (P1 c5d5 дрейфовал +0,06 K/итерацию, предвестник P2 - ΔTmax "
              "+16,3 K на 5108); без химии (hot_chemistry off: Q4, --frozen) - только рост ΔTmax ≤ +10 K: остывание "
              "пламени без источника тепла - не нарушение"),
    dict(id="G6", key="p0", max=0.1,
         text="начальная невязка p первого корректора ≤ 0,1 (гладкий участок 0,02-0,06, предвестники 0,18-0,34, "
              "срыв 0,98)"),
    dict(id="G7", key="flow_dt", min=1e-7,
         text="setRDeltaT Flow: минимум ≥ 1e-7 с (норма m3g около 7e-7, срыв 2,05e-8)"),
]
VERDICTS = dict(PASS="G1-G7 выполнены", FAIL="первое нарушенное (итерация, ворота)",
                INCONCLUSIVE="нарушений нет, но n_hot < 300")
AFFORD = dict(max_s_per_iter_np12=20.0, last_iters=100,
              text="по карману: с/итерацию × np/12 ≤ 20 по последним 100 итерациям (≤ 240 ядро-с/итерацию - потолок "
                   "12 кейсов × 8000 итераций)")
Q5_RULE = dict(iters=20, pope_lines_min=20, ras_model="kEpsilon",
               text="Q5 (поправка Pope): 20 итераций без FATAL, pope_lines_in_log ≥ 20, без nan, RASModel_in_log "
                    "kEpsilon; не прошёл - A8 и A9 выходят из волны A")
Q0_EXPECT = dict(iter=5136, tol=3, source="calib_aws/20261206T223201Z-c5d5/c5d5_summary.json: P1 collapse_iter",
                 text="контроль Q0 (повтор P1) действителен, только если FAIL с первым нарушением на 5136 ± 3 и заявленное "
                      "в _variant.json подтверждено; иначе (PASS, INCONCLUSIVE, срыв вне 5136 ± 3, заявленное не "
                      "подтверждено) проба недействительна для ранжирования - волна A не строится (правило 0)")
# что вариант обязан заявить в _variant.json (requested): P1 c5d5 и одно изменение (раздел 1 плана); сверка с
# make_jobs_l123.V3_PROBE2_CASES - тест test_probe2_plan
EXPECT_BASE = dict(turb="kEpsilon", C1=1.52, mesh="m3g", chem="tdac", edc="v2005", init="fdab", max_dt=3e-4,
                   isat_tau_width_s=None, hot_chemistry="on", diag=True)
EXPECT = {"Q0": dict(EXPECT_BASE), "Q1": dict(EXPECT_BASE, max_dt=1e-4), "Q2": dict(EXPECT_BASE, mesh="m2p"),
          "Q3": dict(EXPECT_BASE, isat_tau_width_s=6e-6), "Q4": dict(EXPECT_BASE, hot_chemistry="off"),
          "Q5": dict(EXPECT_BASE, turb="kEpsilonPope")}
FIX_ARGS = {"Q3": "--isat-tau-width 6e-6", "Q1": "--max-dt 1e-4", "Q2": "--mesh m2p"}

_NUM = r"[-+]?(?:\d+\.?\d*(?:[eE][-+]?\d+)?|\.\d+(?:[eE][-+]?\d+)?|nan|inf)"
RE_TIME = re.compile(r"^Time = (\d+(?:\.\d+)?)\s*$")
RE_EXEC = re.compile(r"^ExecutionTime = (" + _NUM + r") s(?:\s+ClockTime = (" + _NUM + r") s)?")
RE_FLOW = re.compile(r"^\s*Flow\s*=\s*(" + _NUM + r"),\s*(" + _NUM + ")")
RE_TMINMAX = re.compile(r"^\s*min/max\(T\) = (" + _NUM + r"), (" + _NUM + ")")
RE_P = re.compile(r"Solving for p, Initial residual = (" + _NUM + ")")
RE_BOUND = re.compile(r"^(?:\[\d+\]\s*)?bounding (k|epsilon)\b")
RE_THERMO = re.compile(r"janafThermo.*(?:out of temperature range|negative)|Negative initial temperature|"
                       r"Maximum number of iterations exceeded", re.I)
RE_FATAL = re.compile(r"^(?:\[(\d+)\]\s*)?--> FOAM FATAL (?:IO )?ERROR")
RE_CRASH = re.compile(r"^(?:\[(\d+)\]\s*)?#0\s+Foam::error::printStack")     # сигнал (FPE и т.п.) без FATAL
RE_POPE = re.compile(r"^(?:\[\d+\]\s*)?popeCorrection: Ceps3 \S+ max\|S\| (\S+)")
RE_RAS = re.compile(r"Selecting RAS turbulence model\s+(\w+)")
RE_FMM = re.compile(r"^\s*(min|max)\((mag\(\w+\)|\w+)\) = (" + _NUM + r") in cell (-?\d+) at location \(([^)]*)\)"
                    r"(?: on processor (\d+))?")
DIAG_KEYS = ("max(T)", "max(mag(U))", "min(p)")


def _f(x: str) -> float:
    return float(x)


def parse_log(lines, t_hot0: int = T_HOT0) -> dict:
    """строки журнала reactingFoam -> по итерациям: exec (с), p0, Tmax, flow_min, bounding, thermo, diag; FATAL, Pope"""
    it: dict[int, dict] = {}
    cur = done = None
    pending_flow = None
    fatal = None
    pope_n, pope_nan, ras = 0, False, None

    def rec(n):
        return it.setdefault(n, dict(exec=None, clock=None, p0=None, Tmax=None, flow_min=None, bounding=[], thermo=0,
                                     diag={}))

    for ln in lines:
        m = RE_TIME.match(ln)
        if m:
            cur = int(float(m.group(1)))
            r = rec(cur)
            if pending_flow is not None:
                r["flow_min"], pending_flow = pending_flow, None
            continue
        m = RE_FLOW.match(ln)
        if m:
            pending_flow = _f(m.group(1))
            continue
        m = RE_EXEC.match(ln)
        if m and cur is not None:
            r = rec(cur)
            r["exec"] = _f(m.group(1))
            r["clock"] = _f(m.group(2)) if m.group(2) is not None else None
            done = cur
            continue
        m = RE_FMM.match(ln)
        if m:
            n = done if done is not None else (cur if cur is not None else t_hot0)
            loc = [float(x) for x in m.group(5).split()]
            rec(n)["diag"][f"{m.group(1)}({m.group(2)})"] = dict(
                value=_f(m.group(3)), location=loc, processor=int(m.group(6)) if m.group(6) else None)
            continue
        m = RE_FATAL.match(ln) or RE_CRASH.match(ln)
        if m:
            if fatal is None:
                fatal = dict(iter=cur, rank=int(m.group(1)) if m.group(1) else None,
                             kind="FOAM FATAL" if "FATAL" in ln else "сигнал (printStack)")
            continue
        m = RE_POPE.match(ln)
        if m:
            pope_n += 1
            pope_nan = pope_nan or "nan" in m.group(1).lower()
            continue
        if ras is None:
            m = RE_RAS.search(ln)
            if m:
                ras = m.group(1)
                continue
        if cur is None:
            continue
        m = RE_TMINMAX.match(ln)
        if m:
            rec(cur)["Tmax"] = _f(m.group(2))
            continue
        m = RE_P.search(ln)
        if m:
            r = rec(cur)
            if r["p0"] is None:
                r["p0"] = _f(m.group(1))
            continue
        m = RE_BOUND.match(ln)
        if m:
            b = rec(cur)["bounding"]
            if m.group(1) not in b:
                b.append(m.group(1))
            continue
        if RE_THERMO.search(ln):
            rec(cur)["thermo"] += 1
    hot = [n for n in it if n > t_hot0]
    last = max(hot) if hot else None
    return dict(iters=it, last_iter=last, n_hot=(last - t_hot0) if last is not None else 0, fatal=fatal,
                pope_lines=pope_n, pope_nan=pope_nan, RASModel=ras)


def read_log(case: Path):
    for name in ("log.reactingFoam.gz", "log.reactingFoam"):
        p = case / name
        if p.exists():
            op = gzip.open if name.endswith(".gz") else open
            with op(p, "rt", errors="replace") as fh:
                return [ln.rstrip("\n") for ln in fh], name
    return [], None


def s_per_iter(iters: dict, last_n: int = AFFORD["last_iters"], field: str = "exec", t_hot0: int = T_HOT0):
    """с/итерацию по приращениям ExecutionTime (field="exec"; "clock" - ClockTime, по часам) последних last_n законченных
    итераций после t_hot0 (проба 2 - 5000; проба 3 - times.chemistry_from варианта, sandiaD_probe3_digest.py)"""
    ex = sorted((n, r[field]) for n, r in iters.items() if r.get(field) is not None)
    ex = [(n, e) for n, e in ex if n > t_hot0]
    if len(ex) < 2:
        return None, 0
    tail = ex[-(last_n + 1):]
    dn = tail[-1][0] - tail[0][0]
    return ((tail[-1][1] - tail[0][1]) / dn if dn > 0 else None), dn


def violations(parsed: dict, status: dict | None, frozen: bool = False, exclude_hi: int | None = None) -> list[dict]:
    """нарушения G1, G3-G7 по итерациям (G2 - не нарушение, а мера полноты); frozen - фаза с химией без химии (Q4):
    шаг G5 - только рост Tmax (step_frozen "rise"), остывание пламени без источника тепла нарушением не считается;
    exclude_hi - последняя итерация переходного участка (по умолчанию EXCLUDE_ITERS[1] = 5010; проба 3 - от
    times.chemistry_from варианта)"""
    g = {x["id"]: x for x in GATES}
    out = []
    hi = EXCLUDE_ITERS[1] if exclude_hi is None else exclude_hi
    fat = parsed.get("fatal")
    if fat:
        out.append(dict(gate="G1", key="fatal", iter=fat["iter"],
                        detail=f"{fat['kind']}{'' if fat['rank'] is None else ' на ранге %d' % fat['rank']}"))
    code = (status or {}).get("exit_code")
    if not fat and code not in g["G1"]["exit_codes"]:
        out.append(dict(gate="G1", key="fatal", iter=parsed.get("last_iter"),
                        detail="нет _status.json" if status is None else f"_status.json: exit_code {code}"))
    its = parsed["iters"]
    for n in sorted(its):
        if n <= hi:
            continue
        r = its[n]
        if r["bounding"]:
            out.append(dict(gate="G3", key="bounding", iter=n, detail="bounding " + ", ".join(r["bounding"])))
        if r["thermo"]:
            out.append(dict(gate="G4", key="thermo", iter=n, detail=f"предупреждений термодинамики: {r['thermo']}"))
        t = r["Tmax"]
        if t is not None:
            tp = (its.get(n - 1) or {}).get("Tmax")
            if t != t or t > g["G5"]["max"]:
                out.append(dict(gate="G5", key="Tmax", iter=n, detail=f"Tmax {t:g} K > {g['G5']['max']:g}"))
            elif tp is not None and ((t - tp) if frozen and g["G5"]["step_frozen"] == "rise" else abs(t - tp)) \
                    > g["G5"]["max_step"]:
                out.append(dict(gate="G5", key="Tmax", iter=n, detail=f"ΔTmax {t - tp:+.3g} K за итерацию"))
        p0 = r["p0"]
        if p0 is not None and (p0 != p0 or p0 > g["G6"]["max"]):
            out.append(dict(gate="G6", key="p0", iter=n, detail=f"p первого корректора {p0:g} > {g['G6']['max']:g}"))
        fm = r["flow_min"]
        if fm is not None and (fm != fm or fm < g["G7"]["min"]):
            out.append(dict(gate="G7", key="flow_dt", iter=n, detail=f"Flow min {fm:.3g} с < {g['G7']['min']:g}"))
    order = {x["id"]: i for i, x in enumerate(GATES)}
    return sorted(out, key=lambda v: (v["iter"] if v["iter"] is not None else -1, order[v["gate"]]))


def _diag_at(iters: dict, n: int | None):
    if n is None:
        return None
    cand = [k for k in iters if k <= n and iters[k]["diag"]]
    if not cand:
        return None
    k = max(cand)
    return dict(iter=k, **{key: iters[k]["diag"].get(key) for key in DIAG_KEYS})


def _declared(variant: dict | None, vid: str):
    if not variant:
        return None, ["нет _variant.json"]
    req = variant.get("requested") or {}
    mm = []
    for k, want in EXPECT.get(vid, {}).items():
        got = req.get(k)
        if isinstance(want, float) and isinstance(got, (int, float)) and not isinstance(got, bool):
            same = abs(float(got) - want) <= 1e-9 * abs(want)
        else:
            same = got == want
        if not same:
            mm.append(f"{k}: заявлено {got!r}, план {want!r}")
    return not mm, mm


def hot_chemistry(var: dict | None, vid: str):
    """химия фазы с химией: словарь после счёта (run.hot_chemistry_dict), иначе заявленное (requested.hot_chemistry),
    иначе план варианта (EXPECT) - нет _variant.json"""
    for v in (((var or {}).get("run") or {}).get("hot_chemistry_dict"),
              ((var or {}).get("requested") or {}).get("hot_chemistry")):
        if v in ("on", "off"):
            return v
    return EXPECT.get(vid, {}).get("hot_chemistry")


def digest_case(case: Path, vid: str) -> dict:
    """вариант пробы -> вердикт по GATES, цена, место первого нарушения"""
    st = json.loads((case / "_status.json").read_text(encoding="utf-8")) if (case / "_status.json").exists() else None
    var = json.loads((case / "_variant.json").read_text(encoding="utf-8")) if (case / "_variant.json").exists() else None
    t0 = int(float(((var or {}).get("times") or {}).get("chemistry_from") or T_HOT0))
    lines, logname = read_log(case)
    P = parse_log(lines, t0)
    return evaluate(P, st, var, vid, case.name, logname)


def evaluate(P: dict, st: dict | None, var: dict | None, vid: str, case: str = "", logname: str | None = None) -> dict:
    hc = hot_chemistry(var, vid)
    frozen = hc == "off"
    vio = violations(P, st, frozen=frozen)
    first = vio[0] if vio else None
    n_hot = P["n_hot"]
    g2 = next(x for x in GATES if x["id"] == "G2")
    if first:
        verdict = "FAIL"
        at = "" if first["iter"] is None else f"@{first['iter']}"
        summary = f"FAIL{at} ({first['key']})"
    elif n_hot >= g2["min"]:
        verdict, summary = "PASS", f"PASS (n_hot {n_hot})"
    else:
        verdict, summary = "INCONCLUSIVE", f"INCONCLUSIVE (n_hot {n_hot} < {g2['min']})"
    np_ = ((var or {}).get("requested") or {}).get("np")
    spi, span = s_per_iter(P["iters"])
    spc, _ = s_per_iter(P["iters"], field="clock")
    eq = spi * np_ / 12.0 if (spi is not None and np_) else None
    ok_decl, mism = _declared(var, vid)
    run = (var or {}).get("run") or {}
    v_at = first["iter"] if first else None
    trace = []
    if v_at is not None:
        for n in range(v_at - 10, v_at + 1):
            d = (P["iters"].get(n) or {}).get("diag") or {}
            if d:
                trace.append(dict(iter=n, **{k: (d.get(k) or {}).get("location") for k in DIAG_KEYS},
                                  **{k + "_value": (d.get(k) or {}).get("value") for k in DIAG_KEYS}))
    out = dict(case=case, log=logname, verdict=verdict, summary=summary, first_violation=first,
               violations_at_first_iter=[v["gate"] for v in vio if first and v["iter"] == first["iter"]],
               n_violations=len(vio), n_hot=n_hot, target_iters=g2["target"], last_iter=P["last_iter"],
               exit_code=(st or {}).get("exit_code"), np=np_, s_per_iter_last=spi, s_per_iter_span_iters=span,
               s_per_iter_np12_equiv=eq, s_per_iter_clock_last=spc,
               affordable=(eq <= AFFORD["max_s_per_iter_np12"]) if eq is not None else None,
               fatal_rank=(P["fatal"] or {}).get("rank"), fatal_iter=(P["fatal"] or {}).get("iter"),
               diag_at_first_violation=_diag_at(P["iters"], v_at), diag_trace_before=trace,
               pope_lines_in_log=P["pope_lines"], pope_nan=P["pope_nan"], RASModel_in_log=P["RASModel"],
               hot_chemistry_dict=run.get("hot_chemistry_dict"), hot_chemistry=hc,
               g5_step="рост ΔTmax ≤ +10 K (без химии)" if frozen else "|ΔTmax| ≤ 10 K",
               declared_ok=ok_decl, declared_mismatches=mism)
    if vid == "Q5":
        out["q5"] = q5_verdict(out)
    return out


def q5_verdict(r: dict) -> dict:
    """правило Q5 (раздел 5): поправка Pope собрана и работает на v2512"""
    why = []
    if r["fatal_iter"] is not None or r["exit_code"] not in GATES[0]["exit_codes"]:
        why.append(f"FATAL или код выхода {r['exit_code']} (итерация {r['fatal_iter']})")
    elif r["n_hot"] < Q5_RULE["iters"]:
        why.append(f"итераций {r['n_hot']} < {Q5_RULE['iters']}")
    if (r["pope_lines_in_log"] or 0) < Q5_RULE["pope_lines_min"]:
        why.append(f"строк popeCorrection {r['pope_lines_in_log']} < {Q5_RULE['pope_lines_min']}")
    if r["pope_nan"]:
        why.append("nan в max|S| поправки Pope")
    if r["RASModel_in_log"] != Q5_RULE["ras_model"]:
        why.append(f"RASModel в журнале {r['RASModel_in_log']!r}, нужна {Q5_RULE['ras_model']}")
    ok = not why
    return dict(verdict="PASS" if ok else "FAIL", reasons=why,
                wave_a="A8 и A9 остаются" if ok else "A8 и A9 выходят из волны A")


def _passed(res: dict, vid: str) -> bool:
    """PASS засчитывается правилу, только если заявленное изменение подтверждено _variant.json (None - не подтверждено)"""
    r = res.get(vid)
    return bool(r) and r["verdict"] == "PASS" and r.get("declared_ok") is True


def q0_control(q0: dict | None) -> dict:
    """контроль Q0 (повтор P1 c5d5): воспроизвёл ли он срыв - FAIL с первым нарушением на Q0_EXPECT ± tol и
    подтверждённое заявленное (declared_ok True). failure - почему нет (None - контроль действителен)"""
    if q0 is None:
        return dict(valid=False, reproduces=False, failure="нет Q0", first_violation_iter=None)
    fv = (q0.get("first_violation") or {}).get("iter")
    lo, hi = Q0_EXPECT["iter"] - Q0_EXPECT["tol"], Q0_EXPECT["iter"] + Q0_EXPECT["tol"]
    repro = q0.get("verdict") == "FAIL" and fv is not None and lo <= fv <= hi
    if q0.get("verdict") == "PASS":           # сырой вердикт: заявленное здесь не важно - срыва не было
        failure = "PASS"
    elif q0.get("verdict") == "INCONCLUSIVE":
        last = q0.get("last_iter")
        failure = ("INCONCLUSIVE: журнал кончился на %s, до %d" % (last, hi) if last is None or last < hi
                   else "INCONCLUSIVE: без нарушений до %s (после %d)" % (last, hi))
    elif not repro:
        failure = f"FAIL на {fv} - вне {Q0_EXPECT['iter']} ± {Q0_EXPECT['tol']}"
    elif q0.get("declared_ok") is not True:
        failure = "заявленное в _variant.json не подтверждено (%s)" % (
            "; ".join(q0.get("declared_mismatches") or []) or "declared_ok %r" % q0.get("declared_ok"))
    else:
        failure = None
    return dict(valid=failure is None, reproduces=repro, failure=failure, first_violation_iter=fv)


def wave_a_fix(res: dict) -> dict:
    """правило волны A (раздел 6 плана пробы 2, первое совпадение): 0 - контроль Q0 недействителен (PASS, INCONCLUSIVE,
    срыв вне 5136 ± 3, заявленное не подтверждено): проба недействительна для ранжирования, волна A не строится;
    1 - Q3 PASS и по карману; 2 - Q1 PASS; 3 - Q2 PASS; 4 - ничего: волна A не строится, следующая проба по Q4."""
    q0 = res.get("Q0")
    if q0 is None:
        return dict(rule=None, build_wave_a=False, fix_args=None, reason="нет Q0 - правило не применяется")
    ctl = q0_control(q0)
    base = dict(q0_verdict=q0["verdict"], q0_first_violation_iter=ctl["first_violation_iter"],
                q0_reproduces_c5d5=ctl["reproduces"], q0_control_valid=ctl["valid"], q0_control_failure=ctl["failure"])
    if not ctl["valid"]:
        if q0["verdict"] == "PASS":
            why = "Q0 (повтор P1) прошёл: срыв не детерминирован"
        elif ctl["failure"].startswith("INCONCLUSIVE: журнал"):
            why = f"Q0 не дошёл до {Q0_EXPECT['iter'] + Q0_EXPECT['tol']} - воспроизведение срыва не проверено"
        else:
            why = f"Q0 не воспроизвёл срыв c5d5 ({ctl['failure']})"
        nxt = (["повтор пробы с окном, где Q0 доходит до 5139 (цена итерации - по этой пробе)"]
               if ctl["failure"].startswith("INCONCLUSIVE: журнал") else ["повтор Q0 на np 12", "повтор Q0 на np 16"])
        return dict(base, rule=0, build_wave_a=False, fix_args=None,
                    reason=why + " - проба недействительна для ранжирования, волна A не строится", next_probe=nxt)
    q3 = res.get("Q3") or {}
    if _passed(res, "Q3") and q3.get("affordable"):
        return dict(base, rule=1, build_wave_a=True, variant="Q3", fix_args=FIX_ARGS["Q3"], cases=12,
                    readme_deviation=None,
                    reason="Q3 PASS и по карману: все 12 кейсов + окно ISAT 6e-6 с; m3g и maxDeltaT 3e-4 остаются"
                           + ("; Q1 тоже прошёл - всё равно Q3" if _passed(res, "Q1") else ""))
    if _passed(res, "Q1"):
        return dict(base, rule=2, build_wave_a=True, variant="Q1", fix_args=FIX_ARGS["Q1"], cases=12,
                    readme_deviation="T6: maxDeltaT 1e-4 вместо 3e-4 (проба 2, Q1)",
                    reason="Q1 PASS" + ("" if not _passed(res, "Q3") else " (Q3 PASS, но не по карману)")
                           + ": все 12 кейсов + --max-dt 1e-4 - отступление T6 в README")
    if _passed(res, "Q2"):
        return dict(base, rule=3, build_wave_a=True, variant="Q2", fix_args=FIX_ARGS["Q2"], cases=11,
                    merge="A1 сливается с A3", readme_deviation="сетка волны A - m2p; m3g - в ворота сетки волны B "
                                                                 "(поле от победителя A на m2p)",
                    reason="Q2 PASS: все кейсы на m2p, A1 = A3 - 11 кейсов")
    q4 = (res.get("Q4") or {}).get("verdict")
    out = dict(base, rule=4, build_wave_a=False, fix_args=None, q4_verdict=q4,
               reason="ни один из Q1-Q3 не прошёл: волна A не строится")
    if q4 == "FAIL":
        out["next_probe"] = ["--init cold на m3g (холодный старт учебника)",
                             "Q1 + Q2 + Q3 вместе: --max-dt 1e-4 --mesh m2p --isat-tau-width 6e-6"]
    elif q4 == "PASS":
        out["next_probe"] = ["Q1 + Q3 вместе: --max-dt 1e-4 --isat-tau-width 6e-6",
                             "лестница окна ISAT: --isat-tau-width 3e-5 и 6e-6 (цена)"]
    else:
        out["next_probe"] = None
        out["reason"] += f"; Q4 без вердикта ({q4}) - следующая проба не выбирается правилом"
    return out


def mechanism(res: dict) -> dict:
    """чтение механизма (раздел 6): только толкование, правило волны A - wave_a_fix. Контроль Q0 недействителен -
    толкование остальных вариантов против него недостоверно (пишется первым)"""
    v = {k: (res.get(k) or {}).get("verdict") for k in ("Q0", "Q1", "Q2", "Q3", "Q4")}
    m = {}
    ctl = q0_control(res.get("Q0")) if res.get("Q0") else None
    if ctl and not ctl["valid"]:
        m["Q0"] = f"контроль не воспроизвёл c5d5 ({ctl['failure']}): сравнение вариантов с ним недостоверно"
    if v["Q4"] == "FAIL":
        fv = (res.get("Q4") or {}).get("first_violation") or {}
        m["Q4"] = (f"срыв без химии ({fv.get('gate')}@{fv.get('iter')}, {fv.get('key')}): причина в потоке или "
                   "постановке; химия - самое большее усилитель (G5 без химии считает только рост Tmax)")
    elif v["Q4"] == "PASS":
        m["Q4"] = "без химии срыва нет: связь с химией необходима"
    if v["Q3"] == "PASS" and ctl and ctl["valid"]:
        m["Q3"] = "окно ISAT по tau* причинно (слепота ISAT к tau*)"
    elif v["Q3"] == "FAIL":
        m["Q3"] = "C1 (слепота ISAT к tau*) - не единственный спусковой механизм"
    if v["Q1"] == "PASS":
        m["Q1"] = "виноват потолок шага LTS (крупные ячейки: спутный поток, дальнее поле, хвост z > 0,5 м)"
    if v["Q2"] == "PASS":
        m["Q2"] = "виновато разрешение ближнего поля или отношение сеток при отображении"
    return m


def find_cases(run_dir: Path) -> dict:
    out = {}
    for st in sorted(Path(run_dir).rglob("_status.json")):
        m = re.match(r"^SandiaD3_.*_q(\d)$", st.parent.name)
        if m:
            out.setdefault(f"Q{m.group(1)}", st.parent)
    return out


def digest(run_dir: Path) -> dict:
    cases = find_cases(run_dir)
    res = {vid: digest_case(p, vid) for vid, p in sorted(cases.items())}
    code = Path(__file__).read_bytes()
    return dict(schema=SCHEMA, run_dir=str(run_dir), gates=GATES, exclude_iters=EXCLUDE_ITERS, verdicts=VERDICTS,
                affordable=AFFORD, q5_rule=Q5_RULE, q0_expect=Q0_EXPECT, variants=res,
                q5=(res.get("Q5") or {}).get("q5"), wave_a_fix=wave_a_fix(res), mechanism=mechanism(res),
                code=dict(file="routes/gtu/combustor/sandiaD_probe_digest.py", sha256=hashlib.sha256(code).hexdigest()),
                note="только агрегаты: числа, итерации, координаты; строк журнала нет")


def acceptance() -> list[str]:
    """строки acceptance пакета пробы 2 - те же ворота, что разбор (make_jobs_l123.pkg_calib_v3_probe2)"""
    lo, hi = EXCLUDE_ITERS
    return ([f"{g['id']}: {g['text']}" for g in GATES]
            + [f"итерации {lo}-{hi} - переходный участок после отображения полей, G3-G7 его не смотрят",
               "вердикт: " + "; ".join(f"{k} - {v}" for k, v in VERDICTS.items()), AFFORD["text"], Q5_RULE["text"],
               f"Q0 должен сорваться на {Q0_EXPECT['iter']} ± {Q0_EXPECT['tol']}: " + Q0_EXPECT["text"]
               + " (повтор Q0 на np 12 и 16)",
               "правило волны A (первое совпадение) - wave_a_fix в probe2_results.json: 0 - контроль Q0 недействителен; "
               "1 - Q3 PASS и по карману; "
               "2 - Q1 PASS (отступление T6); 3 - Q2 PASS (m2p, 11 кейсов); 4 - ни один: волна A не строится, "
               "следующая проба по Q4",
               "разбор: python3 routes/gtu/combustor/sandiaD_probe_digest.py --run-dir <каталог пробы>"])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run-dir", required=True, type=Path)
    ap.add_argument("--out", type=Path, default=None, help=f"по умолчанию <run-dir>/{OUT_NAME}")
    a = ap.parse_args(argv)
    if not a.run_dir.is_dir():
        print(f"[probe_digest] нет каталога {a.run_dir}", file=sys.stderr)
        return 2
    if not find_cases(a.run_dir):
        print(f"[probe_digest] в {a.run_dir} нет кейсов пробы (SandiaD3_*_q<цифра> с _status.json)", file=sys.stderr)
        return 3
    res = digest(a.run_dir)
    out = a.out or (a.run_dir / OUT_NAME)
    out.write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({k: v["summary"] for k, v in res["variants"].items()} | dict(wave_a_fix=res["wave_a_fix"]["rule"]),
                     ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
