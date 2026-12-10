#!/usr/bin/env python3
"""Пакет AWS: линия частоты SU2 на сетке medium у границы срыва — r01_j131_c1 (и справочно r14_j422_c2) пробы 6fe6.

Основание — su2_reline_KV-3.json (su2_reline.py): у r01 на сетке coarse π 1D 4,120 достигнута, перепривязанная точка —
pfrac ≈ 1,067, граница срыва — между p114 и p115. Её подтверждает только сетка medium (прогон 8bd7: на ней сходится
дисбаланс). Постановка — как у плотной сетки 2942 (jobs_su2_midgrid_6fe6.json: l3_setup вердикта v3 c06, потолок
15 000, критерии v3.2, рядом v3.3, тот же решатель 7048fd35 и сборка контейнера), отличие — только уровень сетки
(routes/gtu/platform/su2/l3_line_medium.py: тетраэдры impeller.py medium + слой grid_medium.refine_layer — как medium
8bd7). Точки r01 — pfrac 1,00 / 1,05 / 1,08 / 1,10 / 1,12 / 1,13 / 1,14 / 1,15, по 2 на c7a.16xlarge (np 30, 60 процессов
из 61 допустимых); r14 — 0,8 / 0,9 / 1,0 / 1,1 / 1,15 / 1,2, по 3 на машину (np 20), только если его ожидаемая цена
(с потерями спота, до потолка итераций) < R14_MAX_USD и весь пакет — одна волна в квоте 384 vCPU с верхней границей
одной попытки < TOTAL_MAX_USD. Почему не как make_jobs_su2_medium (одна точка medium на np 53 + повтор coarse на np 8
на машину): по точке на машину — 14 машин, а в одну волну квоты 384 vCPU входит 384 / 64 = 6; поэтому точки колеса
упакованы по 2–3 на машину (np 30 / 20), а время считается по C, замеренным при np 53 (medium 8bd7) и np 7 (coarse
6fe6). Точки по машинам — через одну (k, k + n, …): потеря машины не вырезает подряд кусок линии. Сетка
строится на каждой машине заново в один поток — у всех машин колеса md5 должен совпасть (проверка merge).
Правая граница линии r01 — p115 (первая сорванная на coarse): если на medium сорванных точек нет, граница срыва — не
левее p115, запас — оценка снизу, решение по перепривязке не меняется (su2_reline.MEDIUM_RULE).

Снимок кода: первая строка с git — fetch и checkout коммита, в котором последний раз менялись закреплённые файлы
(PIN_FILES), затем sha256sum --check по ним (как у основы su2_midpoints_jobs.json). Время — по замерам: C (мкс на
узел·итерацию·процесс) medium 8bd7 (np 53) и coarse 6fe6 (np 7), узлы medium — узлы coarse колеса x отношение medium/coarse
сеток 8bd7 (оценка: сетка medium колёс L3 локально не строилась — дольше минуты).

    python3 routes/gtu/funnel/make_jobs_su2_medium_stall.py            # файл задач + runner.py plan (без AWS)
    python3 routes/gtu/funnel/make_jobs_su2_medium_stall.py --no-plan  # без runner.py plan
    python3 routes/gtu/funnel/make_jobs_su2_medium_stall.py --check    # файл совпадает со сборкой, plan записан с кодом 0
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SU2 = os.path.join(ROOT, "routes", "gtu", "platform", "su2")
if SU2 not in sys.path:
    sys.path.insert(0, SU2)
sys.dont_write_bytecode = True
import l3_line as L3  # noqa: E402
import make_jobs_su2_kv3 as M  # noqa: E402
import make_jobs_su2_medium as MJM  # noqa: E402
import make_jobs_su2_v3 as MJ3  # noqa: E402

REL_OUT = "routes/gtu/funnel/aws/l3_v3/jobs_su2_medium_stall_6fe6.json"
OUT = os.path.join(ROOT, REL_OUT)
BASE = "routes/gtu/market/su2_midpoints_jobs.json"          # основа midgrid: defaults, сборка контейнера, решатель
MIDGRID = "routes/gtu/funnel/aws/l3_v3/jobs_su2_midgrid_6fe6.json"
MEDIUM_REF = "routes/gtu/platform/su2/aws/su2_grid_medium_20261204T184603Z-8bd7.json"
PROBE2 = "routes/gtu/funnel/aws/l3_v3/l3_v3_probe2_results.json"
RELINE = "routes/gtu/funnel/aws/l3_v3/su2_reline_KV-3.json"
CASES = "routes/gtu/funnel/aws/l3_v3/l3_cases_KV-3_m3900_choke.json"
SETUP = "routes/gtu/platform/su2/su2_v3_verdict.json"
RUNNER = "routes/gtu/platform/aws/runner.py"
SU2R = "routes/gtu/platform/su2"
# код, который исполняет задача: l3_line_medium.py и вся цепочка импорта и запуска (l3_line -> factorial_su2 -> sweep_ramp
# -> run_case, criteria_v3, char_points; grid_medium; impeller -> gtu_explore; bl_build -> bl_inflate, impeller, frame3_geom),
# шаблон и сборка SU2; данные — постановка, задания колёс, requirements окружения (тест: цепочка импорта — в пинах)
PIN_CODE = tuple(f"{SU2R}/{x}" for x in ("l3_line_medium.py", "l3_line.py", "grid_medium.py", "factorial_su2.py",
                                         "criteria_v3.py", "sweep_ramp.py", "run_case.py", "char_points.py",
                                         "impeller_passage.cfg.tpl", "install_su2.sh")) + tuple(
    f"routes/gtu/{x}" for x in ("platform/geom/impeller.py", "platform/geom/bl_build.py", "platform/geom/bl_inflate.py",
                                "gtu_explore.py", "frame3/frame3_geom.py"))
PIN_DATA = (SETUP, CASES, "routes/gtu/platform/docker/requirements.txt")
PIN_FILES = PIN_CODE + PIN_DATA
# физика точки = как у плотной сетки 2942: эти файлы побитно те же, что в пинах основы (снимок a6fd3585); l3_line.py и
# criteria_v3.py изменились только записью v3.3 рядом, а su2_v3_verdict.json — вне блока l3_setup (проверяется отдельно)
SAME_AS_MIDGRID = tuple(f"{SU2R}/{x}" for x in ("factorial_su2.py", "sweep_ramp.py", "run_case.py", "char_points.py",
                                                "impeller_passage.cfg.tpl")) + tuple(
    f"routes/gtu/{x}" for x in ("platform/geom/impeller.py", "platform/geom/bl_build.py", "platform/geom/bl_inflate.py",
                                "gtu_explore.py")) + (CASES,)
CHANGED_SINCE_MIDGRID = {f"{SU2R}/l3_line.py": "запись v3.3 рядом (point_record_v33), расчёт точки тот же",
                         f"{SU2R}/criteria_v3.py": "критерии v3.3 добавлены рядом; v3.2 те же (recorded_v32_match 2942)",
                         SETUP: "вне l3_setup (блок v33, code_sha256) — l3_setup побитно тот же (setup_check)"}

# линии: колесо -> (доли давления, точек на машину, обязательна ли); r14 — справочно, по цене
LINES = {
    "r01_j131_c1": {"pfracs": (1.00, 1.05, 1.08, 1.10, 1.12, 1.13, 1.14, 1.15), "per_machine": 2, "required": True,
                    "short": "r01"},
    "r14_j422_c2": {"pfracs": (0.80, 0.90, 1.00, 1.10, 1.15, 1.20), "per_machine": 3, "required": False, "short": "r14"},
}
R14_MAX_USD = 15.0          # r14 — только если его ожидаемая цена (с потерями спота, до потолка) меньше (задача 10.12;
#                             «стоит» — ожидаемый расход денег; верхняя граница одной попытки r14 выше и записана рядом)
TOTAL_MAX_USD = 60.0        # верхняя граница пакета на одну попытку каждой задачи — меньше (все повторы — записаны рядом);
#                             при запуске — потолок раннера --ceiling = min(итого журнала (runner.py status) + TOTAL_MAX_USD,
#                             CEILING_CAP_USD): повторы после потерь спота не выходят за 60 долл. сверх журнала на момент
#                             запуска плюс неиспользованную часть «в работе» машин других прогонов (см. ceiling_rule)
CEILING_CAP_USD = 2000.0    # бюджетный предохранитель владельца (14.11.2026) — --ceiling раннера по умолчанию: CEIL не выше
LIVE_UNCAPPED_COMMIT = "69787ebd64b17311f2e6d688c811803f34cf131a"   # снимок живого запуска 10.12.2026: файл задач собран
#                             до предела 2000 в CEIL и с цепочкой сведения через && — --check принимает его
#                             run_command / ceiling / merge в прежней форме (build(legacy=True))
QUOTA_VCPU = 384            # одна волна: машин <= 384 / 64 = 6
VCPU = 64
PROCS_MAX = MJ3.MAX_PROCS   # 61 процесс SU2 на c7a.16xlarge (3 ядра — система и агрегаты)
REGION = "eu-north-1"
RETRIES = MJ3.RETRIES       # 3 — флаги запуска SU2 (D30: --regions eu-north-1 --retries 3)
BRANCH = M.BRANCH
LEDGER_WINDOW = ("2026-12-04", "2026-12-10T00:00:00")   # журнал раннера с 04.12 по конец 09.12 UTC — смета воспроизводима
C_SIZING_K = 1.3            # срок: наибольший замер C x 1,3 (как C_SIZING make_jobs_su2_v3: верх замера x ~1,3)
MIN_NODES_K = 2.0           # проверка на машине: узлов сетки >= 2 x узлов coarse (иначе построен не medium)
JOB_PREFIX = "su2-medstall"
PLAN_DERIVED = (("r14_decision", "runner_plan_forecast_usd"),)   # дописывается после runner.py plan, --check не сравнивает
MIDGRID_COMMIT = "a6fd3585a08623c7da382735188e4970a5dd0873"


def _p(rel: str) -> str:
    return os.path.join(ROOT, rel)


def load(rel: str) -> dict:
    return json.load(open(_p(rel), encoding="utf-8"))


def sha_rel(rel: str) -> str:
    return hashlib.sha256(open(_p(rel), "rb").read()).hexdigest()


def git(*args: str) -> str:
    r = subprocess.run(["git", "-C", ROOT] + list(args), capture_output=True, text=True)
    if r.returncode:
        raise SystemExit(f"git {' '.join(args)}: {r.stderr.strip()}")
    return r.stdout


def pin_commit() -> str:
    """Коммит снимка: последний, в котором менялись PIN_FILES; закреплённые файлы на диске должны быть ровно такими, как в
    нём (иначе задача откажет на sha256 — сначала закоммитить)."""
    c = git("log", "-1", "--format=%H", "--", *PIN_FILES).strip()
    if not c:
        raise SystemExit("закреплённые файлы не в истории git — закоммитить")
    dirty = git("status", "--porcelain", "--", *PIN_FILES).strip()
    if dirty:
        raise SystemExit(f"закреплённые файлы не закоммичены:\n{dirty}")
    return c


def base_pins(base: dict) -> dict:
    """{файл: sha256} из строки sha256sum основы (снимок midgrid a6fd3585)."""
    line = next(x for x in base["defaults"]["container_setup"] if "sha256sum --check" in x)
    body = line.split("printf '%s  %s\\n' ", 1)[1].split(" | sha256sum", 1)[0].split()
    return dict(zip(body[1::2], body[0::2]))


def setup_check(base: dict) -> dict:
    """Физика = как у 2942: файлы SAME_AS_MIDGRID побитно равны пинам основы, l3_setup постановки — тот же, что в снимке
    a6fd3585 (git show), решатель — тот же коммит SU2."""
    pins = base_pins(base)
    bad = [f for f in SAME_AS_MIDGRID if pins.get(f) != sha_rel(f)]
    if bad:
        raise SystemExit(f"физика точки не как у 2942: sha256 другие у {bad}")
    old = json.loads(git("show", f"{base['input']['source_commit']}:{SETUP}"))["l3_setup"]
    cur = load(SETUP)["l3_setup"]
    if json.dumps(old, sort_keys=True) != json.dumps(cur, sort_keys=True):
        raise SystemExit("l3_setup постановки отличается от снимка 2942")
    if base["input"]["source_commit"] != MIDGRID_COMMIT:
        raise SystemExit("основа сменила снимок — пересмотреть SAME_AS_MIDGRID")
    return {"same_files_as_midgrid": list(SAME_AS_MIDGRID), "changed_since_midgrid": CHANGED_SINCE_MIDGRID,
            "l3_setup_equal_midgrid": True, "solver_commit": base["input"]["solver_commit"],
            "criteria_version": cur["criteria_version"], "criteria_alongside": L3.CRITERIA_ALONGSIDE,
            "iter_cap": int(cur["iter_cap"]), "combo": cur["combo"], "levels": cur["levels"],
            "mesh": "medium (l3_line_medium.py; coarse у 2942 — l3_line.py)"}


def code_check_cmd(files: dict) -> str:
    pairs = " ".join(f"{h} {f}" for f, h in files.items())
    return ("printf '%s  %s\\n' " + pairs + " | sha256sum --check --strict --quiet - || { echo 'отказ: код или данные снимка "
            "не те, что при сборке файла задач (input.code_sha256) - пересобрать make_jobs_su2_medium_stall.py'; exit 1; }")


def defaults(base: dict, commit: str, files: dict) -> dict:
    """defaults основы (тот же образ, контейнер, apt, venv, сборка SU2 и проверка его коммита), но снимок — commit, и
    sha256 — по PIN_FILES."""
    d = copy.deepcopy(base["defaults"])
    old = base["input"]["source_commit"]
    cs = []
    for x in d["container_setup"]:
        if "sha256sum --check" in x:
            cs.append(code_check_cmd(files))
        elif "fetch" in x and old in x:
            cs.append(x.replace(old, commit))
        else:
            cs.append(x)
    if sum(1 for x in cs if commit in x) != 1 or sum(1 for x in cs if "sha256sum --check" in x) != 1:
        raise SystemExit("строки снимка в container_setup основы не найдены")
    d["container_setup"] = cs
    if d.get("instance_type") != MJ3.ITYPE or d.get("fallback_types") != []:
        raise SystemExit("defaults: только c7a.16xlarge без запасного (D7)")
    return d


# ----------------------------------------------------------------------------------------------- время
def timing_refs() -> dict:
    """Замеры: C medium 8bd7 (секунды / итерации x np / узлы, оба колеса), отношение узлов medium/coarse 8bd7, C coarse 6fe6
    по колёсам (np 7, 8 точек на машине, потолок 15 000), узлы coarse колёс L3; время сетки medium — MJM.MESH_S (локально,
    один поток) на узел."""
    med = load(MEDIUM_REF)
    c_med, ratio = {}, {}
    for w, x in med["wheels"].items():
        pm, pc = x["points"]["medium"], x["points"]["coarse"]
        c_med[w] = pm["seconds_total"] / pm["iters_total"] * pm["np"] / pm["mesh"]["NPOIN"] * 1e6
        ratio[w] = pm["mesh"]["NPOIN"] / pc["mesh"]["NPOIN"]
    pr = load(PROBE2)
    c_coarse, nodes = {}, {}
    for w, x in pr["wheels"].items():
        nodes[w] = int(x["mesh_nodes"])
        c_coarse[w] = x["seconds_max"] / x["iters_max"] * 7 / x["mesh_nodes"] * 1e6
    mesh_rate = max(MJM.MESH_S[(w, "medium")] / MJM.MESH_LOCAL[(w, "medium")]["NPOIN"] for w in ("core130", "kv3_stage1"))
    return {"C_medium_8bd7_us": c_med, "medium_over_coarse_nodes_8bd7": ratio, "C_coarse_6fe6_us": c_coarse,
            "coarse_nodes": nodes, "mesh_s_per_node": mesh_rate,
            "C_hi_us": max(c_med.values()), "C_sizing_us": round(max(c_med.values()) * C_SIZING_K, 2),
            "ratio_lo": min(ratio.values()), "ratio_hi": max(ratio.values())}


def launches(setup: dict) -> tuple:
    """(запусков SU2 до потолка, шагов): стратегия точки l3_line.point_strategy (одна и та же у всех pfrac)."""
    st = L3.point_strategy(setup, 1.0, {"d1": {"C1": 150.0, "T1": 300.0, "PR": 4.0}})
    return MJ3.launches(st), len(st["steps"])


def pack(stage: str, k: int, pfracs: tuple, np_: int, refs: dict, setup: dict) -> dict:
    """Машина: сетка medium (один поток), точки параллельно по np_; ожидаемо — потолок итераций (точки r01 у границы срыва
    на coarse шли до потолка) при C coarse 6fe6 колеса и узлах — нижнем отношении (низ) и C medium 8bd7 и верхнем отношении
    (верх); срок SU2 — потолок x C_sizing x узлы (верх) / np + запуски x 3 (LAUNCH_K_MEDIUM) + 5 мин."""
    cap = int(setup["iter_cap"])
    nc = refs["coarse_nodes"][stage]
    n_lo, n_hi = nc * refs["ratio_lo"], nc * refs["ratio_hi"]
    l_max, l_typ = launches(setup)

    def ls(n):
        return MJ3.LAUNCH_S[0] + MJ3.LAUNCH_S[1] * n
    lo = cap * refs["C_coarse_6fe6_us"][stage] * 1e-6 * n_lo / np_ + l_typ * ls(n_lo)
    hi = cap * refs["C_hi_us"] * 1e-6 * n_hi / np_ + l_typ * ls(n_hi)
    lim = cap * refs["C_sizing_us"] * 1e-6 * n_hi / np_ + l_max * ls(n_hi) * MJM.LAUNCH_K_MEDIUM + 300
    tl = int(math.ceil(lim / 60.0) * 60)
    mesh_exp = refs["mesh_s_per_node"] * n_hi / 60
    mesh_siz = mesh_exp * MJM.MESH_K
    max_min = int(math.ceil(MJ3.BOOT_MIN + MJ3.SETUP_MIN + mesh_siz + tl / 60 + MJM.AGGR_MIN + MJ3.FINISH_MIN
                            + MJ3.RUNNER_RESERVE_MIN + 4))
    fixed, tail = MJ3.BOOT_MIN + MJ3.SETUP_MIN + mesh_exp, MJM.AGGR_MIN + MJ3.FINISH_MIN
    procs, mem = np_ * len(pfracs), len(pfracs) * n_hi * M.KB_PER_NODE / 1e6
    if procs > PROCS_MAX:
        raise SystemExit(f"{stage}: процессов {procs} > {PROCS_MAX}")
    if mem > 0.8 * M.MEM_GB:
        raise SystemExit(f"{stage}: память SU2 ~{mem:.0f} ГБ > 0,8 x {M.MEM_GB}")
    if max_min > 720:
        raise SystemExit(f"{stage}: сторож {max_min} мин > 720")
    short = LINES[stage]["short"]
    return {"stage": stage, "job": f"{JOB_PREFIX}-{short}-m{k + 1}", "out_dir": f"{stage}_m{k + 1}",
            "pfracs": [round(x, 2) for x in pfracs], "labels": [L3.point_label(x) for x in pfracs], "np": np_,
            "procs": procs, "nodes_coarse": nc, "nodes_medium_estimate": [round(n_lo), round(n_hi)],
            "min_nodes_check": int(MIN_NODES_K * nc), "mem_gb_su2": round(mem, 1), "iters_expected": cap,
            "run_min_expected": [round(lo / 60, 1), round(hi / 60, 1)], "time_limit_s": tl, "max_min": max_min,
            "mesh_min_expected": round(mesh_exp, 1), "mesh_min_sizing": round(mesh_siz, 1),
            "machine_min_expected": [round(fixed + lo / 60 + tail, 1), round(fixed + hi / 60 + tail, 1)],
            "machine_min_sizing": round(fixed - mesh_exp + mesh_siz + tl / 60 + tail, 1)}


def packs_for(stage: str, refs: dict, setup: dict) -> list:
    ln = LINES[stage]
    pf, per = ln["pfracs"], ln["per_machine"]
    n = math.ceil(len(pf) / per)
    np_ = (PROCS_MAX - 1) // per            # 60 / 2 = 30, 60 / 3 = 20 (как 63 из 64 у 2942 — здесь <= 60 из 61)
    return [pack(stage, k, tuple(pf[k::n]), np_, refs, setup) for k in range(n)]


# ----------------------------------------------------------------------------------------------- смета
def prices() -> dict:
    """Журнал раннера за LEDGER_WINDOW, регион REGION: медиана спота c7a.16xlarge, последние цены зон, частота потерь
    (верхняя оценка), MaxPrice раннера при запуске только в REGION — наибольшая цена окна x запас 1,2 (runner
    price_margin), и наибольший MaxPrice журнала (запуск с соседними регионами)."""
    lg_all = MJ3.ledger_stats(since=LEDGER_WINDOW[0], until=LEDGER_WINDOW[1])
    lg = lg_all.get(REGION) or {}
    sp = lg.get("spot_usd_h") or {}
    if not sp.get("median"):
        raise SystemExit(f"в журнале за {LEDGER_WINDOW} нет цен {REGION}")
    return {"region": REGION, "window": list(LEDGER_WINDOW), "spot_median": sp["median"], "spot_n": sp["n"],
            "spot_max": sp["max"], "zones": {z: v for z, v in sorted((lg.get("last_by_zone") or {}).items()) if z},
            "max_price_region": math.ceil(sp["max"] * 1.2 * 10000) / 10000.0,
            "max_price_ledger": max((v.get("max_usd_h") or [0, 0])[1] for v in lg_all.values()),
            "lost_per_machine_h": (lg.get("lost_per_machine_h") or [None, None])[1] or 0.0,
            "quota_spot_vcpu_ledger": lg.get("quota_spot_vcpu")}


def cost(packs: list, pr: dict) -> dict:
    usd_h = pr["spot_median"] + M.IPV4_USD_H + MJ3.DISK_GB * M.DISK_USD_GB_H
    lo = sum(p["machine_min_expected"][0] for p in packs) / 60
    hi = sum(p["machine_min_expected"][1] for p in packs) / 60
    losses = [MJ3.expected_with_losses(p["machine_min_expected"][1] / 60, pr["lost_per_machine_h"], RETRIES) for p in packs]
    gb = sum(len(p["pfracs"]) * (0.01 + p["nodes_medium_estimate"][1] * 13 * 8 / 1e9) for p in packs)
    storage = gb * (M.S3_USD_GB_MONTH + M.EGRESS_USD_GB)

    def upper(mp):
        return sum((mp + MJ3.DISK_GB * M.DISK_USD_GB_H + M.IPV4_USD_H) * (p["max_min"] + MJM.GRACE_MIN) / 60 for p in packs)
    return {"machines": len(packs), "machine_hours_expected": [round(lo, 2), round(hi, 2)],
            "machine_hours_with_spot_losses": round(sum(x["hours"] for x in losses), 2),
            "usd_expected": [round(lo * usd_h + storage, 2), round(hi * usd_h + storage, 2)],
            "usd_with_spot_losses": round(sum(x["hours"] for x in losses) * usd_h + storage, 2),
            "p_loss_per_job": [round(min(x["p_loss"] for x in losses), 3), round(max(x["p_loss"] for x in losses), 3)],
            "upper_bound_usd": round(upper(pr["max_price_region"]), 2),
            "upper_bound_usd_all_retries": round(upper(pr["max_price_region"]) * (RETRIES + 1), 2),
            "upper_bound_usd_ledger_max_price": round(upper(pr["max_price_ledger"]), 2),
            "rate_usd_h": round(usd_h, 4), "outputs_gb": round(gb, 2)}


# ----------------------------------------------------------------------------------------------- команда и проверка
def command(p: dict, files: dict) -> str:
    d = p["out_dir"]
    pf = ",".join(f"{x:.2f}" for x in p["pfracs"])
    spec = ", ".join(f"('{lb}',{x:.2f})" for lb, x in zip(p["labels"], p["pfracs"]))
    head = [
        "set -eu",
        'export PATH="/opt/venv/bin:/opt/su2/bin:$PATH" SU2_RUN=/opt/su2/bin PYTHONDONTWRITEBYTECODE=1',
        "export OMPI_MCA_btl_vader_single_copy_mechanism=none OMPI_MCA_osc=^ucx",
        "export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1",
        "W=/tmp/gtu_medstall",
        f'mkdir -p "$W" "$GTU_OUT/{d}"',
        "rc=0",
        f"python {SU2R}/l3_line_medium.py pack --cases {CASES} --cases-sha {files[CASES]} --setup {SETUP} "
        f"--setup-sha {files[SETUP]} --stage {p['stage']} --pfracs {pf} --np {p['np']} --time-limit {p['time_limit_s']} "
        f'--job-max-min {p["max_min"]} --su2-src /opt/SU2-src --work "$W/{d}" --out "$GTU_OUT/{d}" '
        f'> "$GTU_OUT/{d}/pack.out" 2>&1 || rc=$?',
    ]
    verify = [
        "python - \"$GTU_OUT\" <<'PYVERIFY'",
        "import json, math, sys",
        "from pathlib import Path",
        f"root = Path(sys.argv[1]) / '{d}'",
        "bad = []",
        "try:",
        "    pack = json.loads((root / 'l3_pack_summary.json').read_text())",
        "    mi = pack.get('mesh_info') or {}",
        f"    if mi.get('level') != 'medium' or (mi.get('NPOIN') or 0) < {p['min_nodes_check']}:",
        "        raise ValueError(f\"mesh not medium: {mi.get('level')} {mi.get('NPOIN')}\")",
        f"    if pack['pfracs'] != {[x for x in p['pfracs']]!r} or pack['stage'] != '{p['stage']}':",
        "        raise ValueError('unexpected stage or pressures')",
        f"    print('mesh', mi.get('NPOIN'), 'estimate', {p['nodes_medium_estimate']!r}, mi.get('md5'), mi.get('seconds'))",
        "except Exception as e:",
        "    bad.append(f'pack: {e}')",
        f"for label, load in [{spec}]:",
        "    try:",
        "        point = json.loads((root / label / 'l3_point.json').read_text())",
        f"        if point['stage'] != '{p['stage']}' or point['pfrac'] != load or point.get('mesh_level') != 'medium':",
        "            raise ValueError('unexpected point')",
        "        if point['criteria_version'] != 'v3.2' or point['verdict_v32'] == 'error':",
        "            raise ValueError('no usable v3.2 point record')",
        "        if point.get('criteria_alongside') != 'v3.3' or 'verdict_v33' not in point:",
        "            raise ValueError('no v3.3 alongside')",
        "        if not math.isclose(point['imb_tol'], 0.0166, rel_tol=0, abs_tol=1e-12):",
        "            raise ValueError('unexpected imbalance threshold')",
        "        print(label, point['p_out_Pa'], point['m_wheel'], point['pr_tt'], point['verdict_v32'], point['verdict_v33'],",
        "              point['iters_total'], point['seconds_total'], 'stopped_by_time', point.get('stopped_by_time'),",
        "              'iter_cap_hit', point.get('iter_cap_hit'))",
        "    except Exception as e:",
        "        bad.append(f'{label}: {e}')",
        "if bad:",
        "    raise SystemExit('; '.join(bad))",
        "PYVERIFY",
    ]
    # rc копит сбой пакета: проверка итога идёт и при сбое (печатает, что записано), итог — ненулевой код
    return "\n".join(head + verify + ['test "$rc" = 0'])


def ceiling_command(cap: float | None = CEILING_CAP_USD) -> str:
    """Строка оболочки: CEIL = min(«итого» runner.py status (журнал, без AWS) + TOTAL_MAX_USD, cap); cap None — прежняя
    форма без предела (так собран файл задач живого запуска LIVE_UNCAPPED_COMMIT)."""
    total = 'float(re.search(r\"^итого ([0-9.]+) из\", sys.stdin.read(), re.M).group(1))'
    expr = f"{total} + {TOTAL_MAX_USD:g}" if cap is None else f"min({total} + {TOTAL_MAX_USD:g}, {cap:g})"
    return f"CEIL=$(python3 {RUNNER} status | python3 -c 'import re, sys; print(round({expr}, 2))')"


def ceiling_rule(legacy: bool = False) -> str:
    """Правило потолка словами; legacy — прежняя редакция файла задач живого запуска (неверна: «потолок только строже»)."""
    if legacy:
        return (f"потолок раннера --ceiling = «итого» runner.py status (израсходовано + в работе по журналу, без "
                f"AWS) + {TOTAL_MAX_USD:g} долл.: раннер не запустит ни первую попытку, ни повтор после потери "
                f"спота, если израсходованное, в работе и новая машина (по MaxPrice x сторож) выйдут за "
                f"{TOTAL_MAX_USD:g} долл. сверх журнала на момент запуска; машины других прогонов, запущенные "
                "за это время, тоже входят в «в работе» — потолок от этого только строже (повтор откажет, "
                "а не перерасходует)")
    return (f"потолок раннера --ceiling = min(«итого» runner.py status + {TOTAL_MAX_USD:g}, {CEILING_CAP_USD:g}) долл.: "
            "«итого» — израсходовано + «в работе» по журналу (без AWS), "
            f"{CEILING_CAP_USD:g} — бюджетный предохранитель владельца (14.11.2026, --ceiling раннера по умолчанию). "
            "Раннер не запустит ни первую попытку, ни повтор после потери спота, если израсходованное, «в работе» и новая "
            "машина (по MaxPrice x сторож) выйдут за потолок. «В работе» — открытые машины по верхней границе (MaxPrice x "
            "max(срок, сейчас − запуск)), а потолок закреплён при запуске: если машины других прогонов, открытые при "
            "запуске, закроются дешевле своей границы, разница освобождается — этому прогону достаётся "
            f"{TOTAL_MAX_USD:g} долл. плюс неиспользованная часть границы тех машин (запас может вырасти); машины, "
            "запущенные другими прогонами позже, запас сокращают. Ровно "
            f"{TOTAL_MAX_USD:g} долл. сверх журнала — при запуске без открытых машин («открыто: 0» в runner.py status)")


def plan_args(pr: dict) -> list:
    zones = ",".join(f"{z}={v}" for z, v in pr["zones"].items())
    return ["plan", REL_OUT, "--regions", REGION, "--retries", str(RETRIES), "--max-parallel", str(QUOTA_VCPU // VCPU),
            "--vcpu-quota-per-region", f"{REGION}={QUOTA_VCPU}", "--max-job-min", "720", "--branch", BRANCH,
            "--assume-price", str(pr["spot_median"]), "--assume-zone-prices", zones]


def r14_decision(r01: list, r14: list, pr: dict) -> dict:
    """r14 — в пакете, если его ожидаемая цена с потерями спота (до потолка итераций) < R14_MAX_USD, весь пакет —
    одна волна (машин <= QUOTA_VCPU / 64) и верхняя граница пакета (одна попытка) < TOTAL_MAX_USD."""
    c14, both = cost(r14, pr), cost(r01 + r14, pr)
    chk = {"extra_expected_lt_max": c14["usd_with_spot_losses"] < R14_MAX_USD,
           "one_wave": len(r01 + r14) <= QUOTA_VCPU // VCPU,
           "total_upper_lt_max": both["upper_bound_usd"] < TOTAL_MAX_USD}
    return {"include": all(chk.values()), "checks": chk, "extra": c14, "max_usd": R14_MAX_USD,
            "cost_metric": "usd_with_spot_losses",
            "upper_bound_one_attempt_usd": c14["upper_bound_usd"],
            "upper_bound_one_attempt_lt_max": c14["upper_bound_usd"] < R14_MAX_USD,
            "runner_plan_forecast_note": ("runner_plan_forecast_usd — сумма «новая» строк [бюджет] runner.py plan по "
                                          "задачам r14 (одна попытка при MaxPrice раннера по допущению цен зон); "
                                          "дописывается после plan, в --check не сравнивается (как plan_check)"),
            "rule": (f"цена r14 — ожидаемая с потерями спота (верхняя оценка частоты потерь, {RETRIES} повтора, все точки до "
                     f"потолка) < {R14_MAX_USD:g} долл.: «стоит» в задаче — ожидаемый расход денег; по верхней границе "
                     f"одной попытки ({c14['upper_bound_usd']:g} долл.) r14 не прошёл бы; машин всего <= "
                     f"{QUOTA_VCPU // VCPU}; верхняя граница пакета — на одну попытку каждой задачи (MaxPrice при запуске "
                     f"в {REGION}) < {TOTAL_MAX_USD:g} долл.; все повторы — upper_bound_usd_all_retries")}


MERGE_NOTE_COMMON = (
    "collect не нужен: run --live кладёт последнюю попытку каждой задачи в runs/<run_id>/<задача>, "
    "прерванные — в _lost/a<N>/; collect без --attempt положил бы первую попытку поверх последней. "
    "Если папка задачи пропала — collect --run-id <run_id> --job <задача> --attempt N (N — "
    "results[<задача>].attempts в runs/<run_id>/summary.json) --out <новая папка>/<задача>, "
    "summary.json — туда же, и merge --in <новая папка>. merge --jobs: sha256 постановки и заданий — "
    "закреплённые в задании (input.code_sha256; содержимое — из снимка, если файл с тех пор "
    "менялся), ожидаемые пакеты и точки — из задания; проблема — пакет или точка не записаны, "
    "сетки разные, уровень не medium, ненулевой код точки, точка без записи v3.2 или расхода, "
    "_DONE.json задачи не код 0 / не последняя попытка прогона / статус не ok; _lost/ "
    "пропускается; недосчитанные точки — unfinished (не проблема); код 1 при проблемах. ")


def merge_block(merge_cmds: list, legacy: bool = False) -> dict:
    """Цепочка сведения. legacy — прежняя редакция файла задач живого запуска (через &&, прежняя заметка: неверна — при
    коде merge 1 su2_reline не запустится, а решение merge_invalid пишет именно он): только для --check этого файла.
    Пересборка — через «;»: su2_reline.py --medium идёт при любом коде merge, код цепочки — его код."""
    if legacy:
        return {"commands": merge_cmds, "chain": " && ".join(merge_cmds),
                "note": ("команды — по порядку, до первого ненулевого кода (chain — та же цепочка через &&). "
                         + MERGE_NOTE_COMMON + "su2_reline.py --medium — решение medium_decision по MEDIUM_RULE, при "
                         "merge с проблемами — merge_invalid и код 1")}
    return {"commands": merge_cmds, "chain": "; ".join(merge_cmds),
            "note": ("команды — по порядку, вторая — при любом коде первой (chain — та же цепочка через «;», не &&): "
                     "код 1 у merge не останавливает su2_reline.py --medium — именно он относит проблемы merge к колёсам "
                     "и пишет решение; код цепочки — код su2_reline. " + MERGE_NOTE_COMMON
                     + "su2_reline.py --medium — решение medium_decision по MEDIUM_RULE для каждого колеса: колесо с "
                     "проблемой merge (своей или общей) — merge_invalid, остальные решаются; код 1 — если обязательное "
                     "r01_j131_c1 merge_invalid или по нему нет решения, справочное r14_j422_c2 с merge_invalid код не "
                     "меняет. Точка с вердиктом error (сбой записи) — повтор задачи; если повтора не будет — ручной путь "
                     "su2_reline.py --medium … --exclude-point <колесо>:<метка> (точка не оценена, проблемы merge, "
                     "объяснённые только ею, сняты; MEDIUM_RULE exclude_point)")}


def build(legacy: bool = False) -> dict:
    """Файл задач; legacy — прежняя редакция файла задач живого запуска LIVE_UNCAPPED_COMMIT: потолок без предела 2000
    и прежний текст правила, цепочка сведения через && с прежней заметкой (merge_block) — только для --check этого файла."""
    base, mid, rel = load(BASE), load(MIDGRID), load(RELINE)
    setup = L3.load_setup(_p(SETUP))
    phys = setup_check(base)
    commit = pin_commit()
    files = {f: sha_rel(f) for f in PIN_FILES}
    refs = timing_refs()
    pr = prices()
    r01 = packs_for("r01_j131_c1", refs, setup)
    r14 = packs_for("r14_j422_c2", refs, setup)
    dec = r14_decision(r01, r14, pr)
    packs = r01 + (r14 if dec["include"] else [])
    est = cost(packs, pr)
    if len(packs) * VCPU > QUOTA_VCPU or est["upper_bound_usd"] >= TOTAL_MAX_USD:
        raise SystemExit(f"пакет: {len(packs)} машин, верхняя граница {est['upper_bound_usd']} — не в одну волну или дорого")
    # перепривязанная точка r01 и граница срыва — внутри линии (иначе пакет не отвечает на вопрос su2_reline)
    w01 = rel["wheels"]["r01_j131_c1"]
    pf01 = sorted(x for p in r01 for x in p["pfracs"])
    th01 = (w01.get("throttle_1d") or {}).get("point") or {}
    cover = {"relined_pfrac": round(w01["relined"]["pfrac"], 4), "stall_edge_pfrac": w01["stall_edge"]["pfrac"],
             "throttle_1d_pfrac": round(th01["pfrac"], 4) if th01 else None,
             "line_pfrac": [pf01[0], pf01[-1]],
             "relined_inside": pf01[0] < w01["relined"]["pfrac"] < pf01[-1],
             "throttle_1d_inside": bool(th01) and pf01[0] < th01["pfrac"] < pf01[-1],
             "stall_edge_inside": pf01[0] <= w01["stall_edge"]["pfrac"][0] and w01["stall_edge"]["pfrac"][1] <= pf01[-1],
             "edge_right_of_line": ("сорванных точек на medium нет — граница срыва не левее p115, запас — оценка снизу "
                                    "по последней здоровой; решение по перепривязке не меняется (MEDIUM_RULE)")}
    if not (cover["relined_inside"] and cover["stall_edge_inside"] and cover["throttle_1d_inside"]) \
            or w01["verdict"] != "reline":
        raise SystemExit(f"линия r01 не охватывает перепривязанную точку и границу срыва: {cover}")
    jobs = [{"name": p["job"], "max_min": p["max_min"], "command": command(p, files)}
            for p in sorted(packs, key=lambda x: -x["max_min"])]
    # без collect: run --live сам кладёт последнюю попытку каждой задачи в runs/<run_id>/<задача> (а прерванные — в
    # runs/<run_id>/_lost/a<N>/<задача>); collect без --attempt положил бы туда первую попытку поверх последней
    merge_cmds = [
        f"python3 {SU2R}/l3_line_medium.py merge --in routes/gtu/platform/aws/runs/<run_id> --jobs {REL_OUT} "
        f"--expect {','.join(sorted({p['stage'] for p in packs}))} "
        "--out routes/gtu/funnel/aws/l3_v3/su2_medium_stall_<run_id>.json",
        "python3 routes/gtu/funnel/su2_reline.py --medium routes/gtu/funnel/aws/l3_v3/su2_medium_stall_<run_id>.json "
        "--out routes/gtu/funnel/aws/l3_v3/su2_reline_KV-3_medium_<run_id>.json"]
    doc = {
        "_comment": ("Линия SU2 на сетке medium у границы срыва r01_j131_c1" + (" и справочно r14_j422_c2" if dec["include"] else "")
                     + " (решение su2_reline_KV-3.json: перепривязка r01 подтверждается сеткой medium). Постановка — как "
                     "у плотной сетки 2942 (jobs_su2_midgrid_6fe6.json), отличие — уровень сетки (l3_line_medium.py). "
                     "Точки упакованы по 2–3 на машину: по одной — 14 машин, в волну квоты 384 vCPU входит 6. "
                     "Раннер берёт только defaults и jobs. Автозапуска нет; AWS не вызывался; runner.py plan — без AWS. "
                     "Числа времени и сметы — оценка. Сгенерировано make_jobs_su2_medium_stall.py; правки — в нём."),
        "defaults": defaults(base, commit, files), "jobs": jobs,
        "input": {"source_commit": commit, "source_commit_rule": "git log -1 по PIN_FILES (последнее изменение закреплённых файлов)",
                  "base_jobs": BASE, "midgrid_jobs": MIDGRID, "solver_commit": base["input"]["solver_commit"],
                  "criteria_version": setup["criteria_version"], "criteria_alongside": L3.CRITERIA_ALONGSIDE,
                  "cases": CASES, "setup": SETUP, "code_sha256": files, "reline": RELINE,
                  "need": (f"коммит {commit[:12]} должен быть в origin (ветка {BRANCH}): задача делает git fetch этого "
                           "коммита; вливать в ветку merge-коммитом (снимок остаётся достижимым, пересборка не нужна; "
                           "смета воспроизводима — окно журнала LEDGER_WINDOW закрыто); после rebase — пересобрать "
                           "генератором в чистой копии нового HEAD"),
                  "points": [{"stage": p["stage"], "pfrac": x, "label": lb, "job": p["job"], "out_dir": p["out_dir"],
                              "np": p["np"], "iter_cap": int(setup["iter_cap"]), "time_limit_s": p["time_limit_s"],
                              "mesh_level": "medium", "mesh_nodes_coarse": p["nodes_coarse"],
                              "mesh_nodes_medium_estimate": p["nodes_medium_estimate"]}
                             for p in packs for x, lb in zip(p["pfracs"], p["labels"])],
                  "midgrid_points": [f"{x['stage']} {L3.point_label(x['pfrac'])}" for x in mid["input"]["points"]]},
        "physics": phys, "coverage_r01": cover, "r14_decision": dec, "packs": packs,
        "time_model": dict(refs, rule=("t = потолок 15 000 итераций x C x узлы / np + запуски; ожидаемо — низ: C coarse 6fe6 "
                                       "колеса (np 7) и узлы coarse x наименьшее отношение medium/coarse 8bd7, верх: "
                                       "наибольший C medium 8bd7 (np 53) и наибольшее отношение; срок SU2 — C x "
                                       f"{C_SIZING_K:g} (C_sizing_us), запуски x {MJM.LAUNCH_K_MEDIUM:g} + 5 мин; сетка — "
                                       "наибольшее время локальной сборки medium 8bd7 на узел (MJM.MESH_S), в сроке x "
                                       f"{MJM.MESH_K:g}; узлы medium колёс L3 — оценка (локально не строились: дольше минуты)"),
                           launches_max=launches(setup)[0], steps=launches(setup)[1]),
        "estimate": dict(est, prices=pr, retries=RETRIES,
                         rule=("ожидаемо — медиана спота окна журнала x ожидаемое время машин; с потерями — верхняя оценка "
                               f"частоты потерь {REGION} и {RETRIES} повтора с начала (MJ3.expected_with_losses); верхняя "
                               f"граница — (MaxPrice при запуске в {REGION} = наибольшая цена окна x 1,2 + диск + IPv4) x "
                               f"(сторож + {MJM.GRACE_MIN} мин) на машину, одна попытка; ledger_max_price — тот же расчёт "
                               "при наибольшем MaxPrice журнала (запуск с соседними регионами, прогон 2942: 2,3116) — "
                               f"поэтому запускать только с --regions {REGION}")),
        "plan_command": "python3 " + " ".join([RUNNER] + [shlex.quote(x) for x in plan_args(pr)]),
        "rights_check_command": (f"python3 {RUNNER} run {REL_OUT} --dryrun --regions {REGION} --retries {RETRIES} "
                                 f"--max-parallel {QUOTA_VCPU // VCPU} --max-job-min 720 --branch {BRANCH}"),
        "ceiling": dict({"envelope_usd": TOTAL_MAX_USD, "command": ceiling_command(None if legacy else CEILING_CAP_USD),
                         "rule": ceiling_rule(legacy)},
                        **({} if legacy else {"cap_usd": CEILING_CAP_USD})),
        "run_command": (f"{ceiling_command(None if legacy else CEILING_CAP_USD)} && python3 {RUNNER} run {REL_OUT} "
                        f"--live --regions {REGION} --retries "
                        f"{RETRIES} --max-parallel {QUOTA_VCPU // VCPU} --max-job-min 720 --branch {BRANCH} "
                        '--ceiling "$CEIL"  # только по решению владельца'),
        "merge": merge_block(merge_cmds, legacy),
    }
    return doc


def plan_check(pr: dict) -> dict:
    """runner.py plan по записанному файлу (без AWS): код, строки задач, волн и бюджета, прогноз пакета и MaxPrice."""
    out = tempfile.mkdtemp(prefix="gtu_plan_")
    r = subprocess.run([sys.executable, _p(RUNNER)] + plan_args(pr) + ["--out", out], capture_output=True, text=True,
                       cwd=ROOT, timeout=300)
    shutil.rmtree(out, ignore_errors=True)
    keep = [ln for ln in r.stdout.splitlines() if ln.startswith(("[задача]", "[бюджет]", "[план]", "[очередь]", "[регион"))]
    fc = [float(x) for ln in keep for x in re.findall(r"прогноз пакета ([0-9.]+)", ln)]
    mp = [float(x) for ln in keep for x in re.findall(r"MaxPrice ([0-9.]+)/ч", ln)]
    waves = [ln for ln in keep if ln.startswith("[план] волна")]
    new = {m.group(1): float(m.group(2)) for ln in keep
           for m in [re.match(r"\[бюджет\] (\S+) на .*?новая ([0-9.]+)", ln)] if m}
    by_stage = {short: round(sum(v for k, v in new.items() if k.startswith(f"{JOB_PREFIX}-{short}-")), 2)
                for short in (x["short"] for x in LINES.values())}
    return {"command": "python3 " + " ".join([RUNNER] + [shlex.quote(x) for x in plan_args(pr)]),
            "exit_code": r.returncode, "machines": sum(1 for ln in keep if ln.startswith("[задача]")),
            "waves": waves, "forecast_usd": fc[0] if fc else None, "max_price_usd_h": max(mp) if mp else None,
            "new_usd_by_job": new, "new_usd_by_wheel": by_stage,
            "lines": keep, "stderr": r.stderr.strip()[-2000:]}


def dumps(doc: dict) -> str:
    return json.dumps(doc, ensure_ascii=False, indent=1) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="файл совпадает со сборкой (кроме plan_check), plan записан с кодом 0")
    ap.add_argument("--no-plan", action="store_true")
    a = ap.parse_args(argv)
    doc = build()
    if a.check:
        ok = os.path.isfile(OUT)
        have = json.load(open(OUT, encoding="utf-8")) if ok else {}
        pc = have.pop("plan_check", None) or {}
        for blk, key in PLAN_DERIVED:
            (have.get(blk) or {}).pop(key, None)
        same = ok and dumps(have) == dumps(doc)
        live = (not same and ok and (have.get("input") or {}).get("source_commit") == LIVE_UNCAPPED_COMMIT
                and dumps(have) == dumps(build(legacy=True)))
        plan_ok = pc.get("exit_code") == 0 and pc.get("command") == doc["plan_command"]
        print(("✓ совпадает" if same else
               "✓ совпадает с прежней сборкой: файл задач живого запуска (CEIL без предела 2000, цепочка сведения через && — "
               "пересборка запишет предел и «;»)"
               if live else "✗ файл задач устарел") + ("; plan код 0" if plan_ok else "; ✗ plan не записан с кодом 0"))
        return 0 if (same or live) and plan_ok else 1
    with open(OUT, "w", encoding="utf-8") as f:
        f.write(dumps(doc))
    if not a.no_plan:
        doc["plan_check"] = plan_check(doc["estimate"]["prices"])
        if doc["r14_decision"]["include"]:
            doc["r14_decision"]["runner_plan_forecast_usd"] = doc["plan_check"]["new_usd_by_wheel"].get("r14")
        with open(OUT, "w", encoding="utf-8") as f:
            f.write(dumps(doc))
    e = doc["estimate"]
    print(f"{REL_OUT}: машин {e['machines']} ({', '.join(j['name'] for j in doc['jobs'])}); r14: "
          f"{'в пакете' if doc['r14_decision']['include'] else 'нет'} ({doc['r14_decision']['checks']}); машино-часов "
          f"{e['machine_hours_expected']} (с потерями {e['machine_hours_with_spot_losses']}); ожидается {e['usd_expected']} "
          f"долл. (с потерями {e['usd_with_spot_losses']}), верхняя граница {e['upper_bound_usd']} (все повторы "
          f"{e['upper_bound_usd_all_retries']}, при MaxPrice журнала {e['upper_bound_usd_ledger_max_price']})")
    for p in doc["packs"]:
        print(f"  {p['job']}: {p['labels']} np {p['np']}, узлов medium ~{p['nodes_medium_estimate']}, расчёт "
              f"{p['run_min_expected']} мин, срок SU2 {p['time_limit_s']} с, сторож {p['max_min']} мин")
    if "plan_check" in doc:
        pc = doc["plan_check"]
        print(f"plan: код {pc['exit_code']}, задач {pc['machines']}, {pc['waves']}, прогноз {pc['forecast_usd']} долл., "
              f"MaxPrice {pc['max_price_usd_h']}")
        return 0 if pc["exit_code"] == 0 else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
