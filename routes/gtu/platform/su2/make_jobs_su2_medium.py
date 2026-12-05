#!/usr/bin/env python3
"""Задание routes/gtu/platform/aws/runner.py «сеточная сходимость coarse -> medium» на победителе перебора SU2 v3 —
решение владельца 04.12.2026, второе окно (routes/gtu/README.md): порог дисбаланса 1,5 % для полного L3 и счёт на сетке
medium на колесе-победителе параллельно с полным L3 — единственная независимая проверка, что дисбаланс 0,52–1,08 %
(прогон 7edd) — погрешность расхода на грубой сетке первого порядка, а не ошибка постановки.

Постановка — l3_setup вердикта (su2_v3_verdict.json: c06, потолок 15 000, критерии v3.1), доля давления выхода 0,75 (как в
7edd), колёса 7edd (KV-3 ступень 1, core130). Задача — колесо на машину c7a.16xlarge (только он, D7): сетки coarse и
medium семейства bl строятся на машине (grid_medium.py mesh, один поток; слой medium — систематическое сгущение слоя coarse,
grid_medium.refine_layer), medium (np 53) и coarse-повтор (np 8, как повтор 1
7edd — побитная сверка, D25) идут параллельно — 61 процесс (make_jobs_su2_v3.MAX_PROCS). Регион eu-north-1, --retries 3
(D30). Первая строка container_setup сверяет sha256 кода цепочки импорта, данных и постановки (как в пробе L3).

Пишет jobs_su2_v3_medium.json: defaults и jobs (раннер берёт только их), вход и пины, сетки и узлы, время, сторож, смета по
журналу раннера, критерий (grid_medium.GRID_RULE), команды merge и отчёта, вывод runner.py plan.

  python3 make_jobs_su2_medium.py            # задания + runner.py plan (без AWS)
  python3 make_jobs_su2_medium.py --no-plan  # без runner.py plan
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import grid_medium as GM  # noqa: E402
import make_jobs_su2_v3 as MJ3  # noqa: E402

FS, M = MJ3.FS, MJ3.M
REPO = M.REPO
REL = FS.REL
OUT_JOBS = os.path.join(HERE, "jobs_su2_v3_medium.json")
SETUP_REL = f"{REL}/su2_v3_verdict.json"
PLAN_V3 = os.path.join(HERE, "plan_factorial_v3.json")
REF_REL = f"{REL}/aws/su2_factorial_v3_20261204T031346Z-7edd.json"
WHEEL_ORDER = ("kv3_stage1", "core130")
RUNS = (("medium", 53), ("coarse", MJ3.NP))     # 53 + 8 = 61 = MAX_PROCS; coarse np 8 — как повтор 1 перебора 7edd (D25)
PFRAC = FS.BASE_LOAD                            # 0,75 — нагрузка базы перебора v3 (plan_factorial_v3.json run.base_load)
# Код, который исполняет задача: grid_medium.py и всё, что он импортирует или запускает (factorial_su2 -> sweep_ramp ->
# run_case, criteria_v3, char_points; bl_build -> bl_inflate, impeller -> gtu_explore; kv3_stage1 — frame3_geom), шаблон
# SU2 и сборка SU2 (install_su2.sh); данные — постановка, входы колёс (core130 — gtu_explore_results.json, KV-3 —
# frame3_point_results.json) и requirements.txt окружения сетки. Тест test_grid_medium: каждый модуль цепочки — в пинах.
CODE = tuple(f"{REL}/{x}" for x in ("grid_medium.py", "factorial_su2.py", "criteria_v3.py", "sweep_ramp.py", "run_case.py",
                                    "char_points.py", "impeller_passage.cfg.tpl", "install_su2.sh")) + tuple(
    f"routes/gtu/{x}" for x in ("platform/geom/impeller.py", "platform/geom/bl_build.py", "platform/geom/bl_inflate.py",
                                "gtu_explore.py", "frame3/frame3_geom.py"))
DATA = (SETUP_REL, "routes/gtu/gtu_explore_results.json", "routes/gtu/frame3/frame3_point_results.json",
        "routes/gtu/platform/docker/requirements.txt")
# Сетки — локальные сборки 04.12.2026 в чистой копии HEAD 9930f59 + файлы узла (grid_medium.py mesh, один поток, 4 ядра под
# чужой нагрузкой): coarse — сетки bl перебора 7edd (md5 core130 f4ac7c84… и KV-3 1cf09224… — как у перебора), medium —
# тетраэдры impeller.py medium + слой refine_layer (6,03 мкм x 1,1207 x 24, та же толщина 0,72 мм). y+ — медиана первого
# слоя по априорной оценке bl_inflate.y_plus_estimate (1D-точка колеса), у всех четырёх сеток одна и та же оценка. seconds —
# сборка с записью и проверкой по файлу. На машине сетка строится заново; NPOIN и md5 — в mesh_info.json и итоге пакета.
MESH_LOCAL = {
    ("core130", "coarse"): {"NPOIN": 214575, "tet_nodes": 49965, "wall_nodes": 10974, "md5": "f4ac7c849c6c285be6cdd318b7c61dfa",
                            "seconds": 28.0, "yplus_median": 10.09},
    ("core130", "medium"): {"NPOIN": 796153, "tet_nodes": 192745, "wall_nodes": 25142, "md5": "549799a283902079ae8f32d2e9c235c3",
                            "seconds": 124.6, "yplus_median": 6.09},
    ("kv3_stage1", "coarse"): {"NPOIN": 503667, "tet_nodes": 135777, "wall_nodes": 24526,
                               "md5": "1cf0922460cb9d598ab297ad7916105c", "seconds": 80.1, "yplus_median": 11.23},
    ("kv3_stage1", "medium"): {"NPOIN": 2190229, "tet_nodes": 589813, "wall_nodes": 66684,
                               "md5": "b1407f1273f52c9db7a2039ffd14c15d", "seconds": 392.6, "yplus_median": 6.78},
}
NODES = {k: v["NPOIN"] for k, v in MESH_LOCAL.items()}
TET_NODES = {k: v["tet_nodes"] for k, v in MESH_LOCAL.items()}
# Время сборки сетки в один поток, с — наибольшее из замеров здесь под чужой нагрузкой: coarse — 28–51 (core130) и 80–235
# (KV-3, с make_jobs_su2_v3.MESH_MIN, сборки meshq); medium — 125 и 393 у слоя refine_layer, 133–157 и 412–551 у прежнего
# слоя 5 мкм x 1,2 x 20 (сборщик и ревью 04.12; узлов меньше — запас); MESH_K — запас на машине, как make_jobs_l23.L3V3_MESH_K.
MESH_S = {("kv3_stage1", "coarse"): 235.0, ("core130", "coarse"): 51.0, ("kv3_stage1", "medium"): 551.0,
          ("core130", "medium"): 157.0}
MESH_K = 3.0
EFF = M.EFF                    # доля идеального ускорения на 16–64 процессах (допущение make_jobs_su2_kv3) — у np > 8
ITER_K = (1.0, 2.0)            # итераций medium к итерациям c06 на coarse (оценка: мельче сетка — медленнее сходимость)
# Запуск шага SU2 (чтение сетки, разбиение, рестарт) — модель make_jobs_su2_v3.LAUNCH_S подогнана на coarse; на medium она
# занижена: миниатюра 04.12 (core130 medium со слоем refine_layer, np 2, машина под чужой нагрузкой) — шаг 47–58 с при двух
# итерациях по 4–8 с, то есть запуск 34–45 с против 23,5 с модели (x1,5–1,9); ревью 04.12 — ~57 с против 21,8 с у прежнего
# слоя при np 1. В сроке и «до потолка» у medium запуск x LAUNCH_K_MEDIUM; ожидаемое — по модели. После прогона уточнить
# LAUNCH_S по факту (seconds_total − итерации x t итерации); на 53 процессах запуск не замерялся.
LAUNCH_K_MEDIUM = 3.0
AGGR_MIN = 12.0                # агрегаты полного рестарта и ужатие: 2 x make_jobs_su2_v3.AGGR_MIN (оценка; поле и агрегаты
#                                coarse core130 в миниатюре pack — 4,8 с, KV-3 medium по узлам ~x9)
GRACE_MIN = 10                 # раннер: срок машины = max_min + 10 (make_jobs_l23.GRACE_MIN)
LEDGER_WINDOW = ("2026-12-03", "2026-12-04T14:00:00")   # журнал раннера по 13:53 UTC 04.12 — смета воспроизводима
JOB_PREFIX = "su2-med"


def _p(rel: str) -> str:
    return os.path.join(REPO, rel)


def sha_rel(rel: str) -> str:
    return hashlib.sha256(open(_p(rel), "rb").read()).hexdigest()


def code_check_cmd(files: dict) -> str:
    """первая строка container_setup — как make_jobs_l23.code_check_cmd (проба L3): sha256sum --check --strict до apt"""
    pairs = " ".join(f"{h} {f}" for f, h in files.items())
    return ("printf '%s  %s\\n' " + pairs + " | sha256sum --check --strict --quiet - || { echo 'отказ: код или данные в клоне "
            "ветки не те, что при сборке файла задач (input.code_sha256) - закоммитить, запушить, пересобрать "
            "make_jobs_su2_medium.py'; exit 1; }")


def verdict() -> dict:
    vd = json.load(open(_p(SETUP_REL), encoding="utf-8"))
    if not vd.get("l3_setup"):
        raise SystemExit("вердикт SU2 v3 без l3_setup: победителя нет")
    return vd


def coarse_iters(vd: dict) -> dict:
    """итерации c06 на coarse по 7edd (вердикт, time_model.winner_runs): наибольшее из двух повторов по колесу"""
    out = {}
    for r in vd["time_model"]["winner_runs"]:
        w = "core130" if "_c130_" in r["label"] else "kv3_stage1"
        out[w] = max(out.get(w, 0), int(r["iters"]))
    return out


def check_setup(vd: dict) -> dict:
    """Постановка вердикта = c06 перебора 7edd: те же уровни, что в plan_factorial_v3.json, та же стратегия при доле
    0,75 (стратегия плана 7edd и точки grid_medium.point_design побитно равны), сетка coarse — сетка bl перебора."""
    s = vd["l3_setup"]
    plan = json.load(open(PLAN_V3, encoding="utf-8"))
    if plan["combos"][s["combo"]]["levels"] != s["levels"]:
        raise SystemExit(f"уровни {s['combo']} в вердикте и в plan_factorial_v3.json разные")
    if abs(float(plan["run"]["base_load"]) - PFRAC) > 1e-12:
        raise SystemExit(f"доля давления 7edd {plan['run']['base_load']} != {PFRAC}")
    mj = {"d1": {"C1": 150.0, "T1": 300.0, "PR": 4.0}}
    a = FS.build_combo_strategy(plan, s["combo"], mj)
    b = FS.build_combo_strategy(GM.point_design(s, PFRAC), s["combo"], mj)
    if json.dumps(a, sort_keys=True) != json.dumps(b, sort_keys=True):
        raise SystemExit("стратегия точки grid_medium.point_design не равна стратегии c06 перебора 7edd")
    m, cp = s["mesh"], GM.mesh_params("coarse")
    if (abs(m["h1_m"] - cp["h1"]) > 1e-15 or abs(m["growth"] - cp["growth"]) > 1e-12 or int(m["layers"]) != cp["layers"]
            or float(m["gap_m"]) != 0.0):
        raise SystemExit(f"сетка coarse grid_medium {cp} не равна сетке постановки {m}")
    return {"combo": s["combo"], "levels": s["levels"], "iter_cap": s["iter_cap"], "stop": s["stop"],
            "criteria": s["criteria"], "pfrac": PFRAC, "steps": [x["name"] for x in a["steps"]],
            "launches_max": MJ3.launches(a), "strategy_equals_7edd": True}


def run_times(wheel: str, level: str, np_: int, vd: dict, launches: int, l_typ: int) -> dict:
    """Время одного уровня: t итерации = C x узлы / np; у np > 8 — C / EFF (допущение о масштабировании) — и в нижней, и
    в верхней оценке. Ожидаемое — C победителя 7edd и итерации c06 на coarse (у medium — x ITER_K), запуски — по модели;
    до потолка — 15 000 итераций при наибольшем C первого порядка 7edd; срок — потолок x C_sizing 18 мкс (/EFF у np > 8)
    + запуски + 5 мин; у medium запуски «до потолка» и в сроке — x LAUNCH_K_MEDIUM."""
    tm, s = vd["time_model"], vd["l3_setup"]
    n = NODES[(wheel, level)]
    eff = 1.0 if np_ <= MJ3.NP else EFF
    c_lo, c_hi = tm["C_us_winner"]
    c_cap, csz, cap = float(tm["C_us_first_order_success"][1]), float(tm["C_sizing_us"]), int(s["iter_cap"])
    it_c = coarse_iters(vd)[wheel]
    it_lo, it_hi = (it_c, it_c) if level == "coarse" else (int(it_c * ITER_K[0]), min(cap, int(it_c * ITER_K[1])))
    ls = MJ3.LAUNCH_S[0] + MJ3.LAUNCH_S[1] * n
    lk = 1.0 if level == "coarse" else LAUNCH_K_MEDIUM
    lo = it_lo * c_lo / eff * 1e-6 * n / np_ + l_typ * ls
    hi = it_hi * c_hi / eff * 1e-6 * n / np_ + l_typ * ls
    at_cap = cap * c_cap / eff * 1e-6 * n / np_ + launches * ls * lk
    lim = cap * csz / eff * 1e-6 * n / np_ + launches * ls * lk + 300
    return {"level": level, "np": np_, "nodes": n, "eff": eff, "iters_expected": [it_lo, it_hi],
            "launch_s_model": round(ls, 1), "launch_k_sizing": lk,
            "C_us_expected": [round(c_lo / eff, 2), round(c_hi / eff, 2)], "C_us_sizing": round(csz / eff, 2),
            "s_per_iter_sizing": round(csz / eff * 1e-6 * n / np_, 3),
            "run_min_expected": [round(lo / 60, 1), round(hi / 60, 1)], "run_min_at_cap": round(at_cap / 60, 1),
            "run_min_sizing": round(lim / 60, 1), "mem_gb": round(n * M.KB_PER_NODE / 1e6, 1)}


def pack_times(wheel: str, vd: dict, launches: int, l_typ: int) -> dict:
    """Пакет машины: сетки уровней параллельно (самая долгая), расчёты уровней параллельно (самый долгий); срок SU2
    (--time-limit, общий на оба уровня) — по наибольшему сроку уровня; сторож — загрузка + сборка SU2 + сетка x MESH_K +
    срок + агрегаты + сбор + резерв выгрузки + 4 мин."""
    runs = [run_times(wheel, lv, n, vd, launches, l_typ) for lv, n in RUNS]
    procs = sum(n for _, n in RUNS)
    if procs > MJ3.MAX_PROCS:
        raise SystemExit(f"{wheel}: процессов {procs} > {MJ3.MAX_PROCS}")
    mem = sum(r["mem_gb"] for r in runs)
    if mem > 0.8 * M.MEM_GB:
        raise SystemExit(f"{wheel}: память SU2 ~{mem} ГБ > 0,8 x {M.MEM_GB}")
    mesh_s = max(MESH_S[(wheel, lv)] for lv, _ in RUNS)
    mesh_exp, mesh_siz = mesh_s / 60, mesh_s * MESH_K / 60
    tl = int(math.ceil(max(r["run_min_sizing"] for r in runs) * 60 / 60.0) * 60)
    max_min = int(math.ceil(MJ3.BOOT_MIN + MJ3.SETUP_MIN + mesh_siz + tl / 60 + AGGR_MIN + MJ3.FINISH_MIN
                            + MJ3.RUNNER_RESERVE_MIN + 4))
    if max_min > 720:
        raise SystemExit(f"{wheel}: сторож {max_min} мин > 720")
    fixed, tail = MJ3.BOOT_MIN + MJ3.SETUP_MIN + mesh_exp, AGGR_MIN + MJ3.FINISH_MIN
    lo = max(r["run_min_expected"][0] for r in runs)
    hi = max(r["run_min_expected"][1] for r in runs)
    cap = max(r["run_min_at_cap"] for r in runs)
    return {"wheel": wheel, "job": f"{JOB_PREFIX}-{FS.WHEELS[wheel]['short']}", "runs": runs, "procs": procs,
            "mem_gb_su2": round(mem, 1), "mesh_min_expected": round(mesh_exp, 1), "mesh_min_sizing": math.ceil(mesh_siz * 10) / 10,
            "time_limit_s": tl, "max_min": max_min,
            "machine_min_expected": [round(fixed + lo + tail, 1), round(fixed + hi + tail, 1)],
            "machine_min_at_cap": round(fixed + cap + tail, 1),
            "machine_min_sizing": round(fixed - mesh_exp + mesh_siz + tl / 60 + tail, 1)}


def command(p: dict, setup_sha: str) -> str:
    """команда пакета: коды grid_medium.py pack 4 (sha256 постановки) и 3 (сетка) — задача падает; 2 и прочее — в
    pack_exit.txt, выгрузка остального идёт"""
    args = ["--wheel", p["wheel"], "--runs", ",".join(f"{lv}:{n}" for lv, n in RUNS), "--setup", SETUP_REL,
            "--setup-sha", setup_sha, "--pfrac", f"{PFRAC:g}", "--time-limit", str(p["time_limit_s"]),
            "--job-max-min", str(p["max_min"]), "--work", "\"$W\"", "--out", "\"$GTU_OUT\"", "--su2-src", "/opt/SU2-src"]
    return "\n".join(list(M.ENV_LINES) + [f"python {REL}/grid_medium.py pack " + " ".join(args)
                                          + " > \"$GTU_OUT/pack.out\" 2>&1 || { rc=$?; echo \"pack exit $rc\" >> "
                                            "\"$GTU_OUT/pack_exit.txt\"; if [ $rc -eq 3 ] || [ $rc -eq 4 ]; then exit $rc; fi; }"])


def estimate(packs: list) -> dict:
    """Смета по журналу раннера (eu-north-1, окно LEDGER_WINDOW): ожидаемо — медиана спота x ожидаемое время машины;
    с потерями спота — верхняя оценка частоты потерь региона и повторы с начала (make_jobs_su2_v3.expected_with_losses);
    до потолка — оба уровня до 15 000 итераций; верхняя граница — как у раннера: наибольший MaxPrice журнала x (сторож +
    10 мин), одна попытка и все 4."""
    lg_all = MJ3.ledger_stats(since=LEDGER_WINDOW[0], until=LEDGER_WINDOW[1])
    region = MJ3.LAUNCH_REGIONS[0]
    lg = lg_all.get(region) or {}
    price = (lg.get("spot_usd_h") or {}).get("median") or M.PRICE_EXPECTED
    p_upper = max((v.get("max_usd_h") or [0, 0])[1] for v in lg_all.values()) if lg_all else M.PRICE_UPPER
    lam = (lg.get("lost_per_machine_h") or [None, None])[1] or 0.0
    usd_h = price + M.IPV4_USD_H + MJ3.DISK_GB * M.DISK_USD_GB_H
    lo = sum(p["machine_min_expected"][0] for p in packs) / 60
    hi = sum(p["machine_min_expected"][1] for p in packs) / 60
    cap_h = sum(p["machine_min_at_cap"] for p in packs) / 60
    losses = [MJ3.expected_with_losses(p["machine_min_expected"][1] / 60, lam) for p in packs]
    tot_loss = sum(x["hours"] for x in losses)
    gb = sum(len(p["runs"]) * 0.01 + sum(r["nodes"] for r in p["runs"]) * 13 * 8 / 1e9 for p in packs)
    storage = gb * (M.S3_USD_GB_MONTH + M.EGRESS_USD_GB)
    one = sum((p_upper + MJ3.DISK_GB * M.DISK_USD_GB_H + M.IPV4_USD_H) * (p["max_min"] + GRACE_MIN) / 60 for p in packs)
    slots = max(1, (lg.get("quota_spot_vcpu") or 448) // 64)
    return {"jobs": len(packs), "runs": sum(len(p["runs"]) for p in packs), "instance_type": f"{MJ3.ITYPE}, без запасного (D7)",
            "launch": {"regions": [region], "retries": MJ3.RETRIES, "flags": f"--regions {region} --retries {MJ3.RETRIES}"},
            "machine_hours": {"expected": [round(lo, 2), round(hi, 2)], "with_spot_losses": round(tot_loss, 2),
                              "at_cap": round(cap_h, 2)},
            "usd_expected": {"total": [round(lo * usd_h + storage, 1), round(hi * usd_h + storage, 1)],
                             "with_spot_losses": round(tot_loss * usd_h + storage, 1), "at_cap": round(cap_h * usd_h + storage, 1),
                             "rate_usd_h": round(usd_h, 4), "spot_price_usd_h": price,
                             "spot_price_source": (f"медиана спота {MJ3.ITYPE} в {region} по журналу раннера {LEDGER_WINDOW[0]} – "
                                                   f"{LEDGER_WINDOW[1]} (n {(lg.get('spot_usd_h') or {}).get('n')})")},
            "spot_losses": {"region": region, "lost_per_machine_h": lam,
                            "p_loss_per_job": [round(min(x["p_loss"] for x in losses), 3), round(max(x["p_loss"] for x in losses), 3)],
                            "p_fail_all_attempts_max": round(max(x["p_fail_all"] for x in losses), 4),
                            "rule": "верхняя оценка частоты потерь eu-north-1 (ledger_stats, hi); expected_with_losses"},
            "upper_bound_usd": round(one, 1), "upper_bound_usd_all_retries": round(one * (MJ3.RETRIES + 1), 1),
            "upper_bound_rule": (f"раннер: (наибольший MaxPrice журнала за окно по всем регионам {p_upper} + диск {MJ3.DISK_GB} ГБ + "
                                 f"IPv4) x (max_min + {GRACE_MIN})/60 на машину; all_retries — все {MJ3.RETRIES + 1} попытки до "
                                 "сторожа; MaxPrice, который ставит plan для eu-north-1, — plan_max_price_usd_h"),
            "wall_clock_h": round(max(p["machine_min_expected"][1] for p in packs) / 60 * math.ceil(len(packs) / slots), 1),
            "wall_clock_rule": (f"машины параллельно (квота спота {lg.get('quota_spot_vcpu') or 448} vCPU / 64 = {slots}; "
                                "в очереди с полным L3 — позже), верх ожидаемого времени"),
            "outputs_gb": round(gb, 2),
            "ledger": {"path": "routes/gtu/platform/aws/ledger.jsonl", "since": LEDGER_WINDOW[0], "until": LEDGER_WINDOW[1],
                       "itype": MJ3.ITYPE, "regions": lg_all}}


def r_region(wheel: str, meshes: dict) -> dict:
    """Сгущение по областям ожидаемых сеток колеса (grid_medium.r_measures по MESH_LOCAL) и пороги вердикта на его краях."""
    g = GM.GRID_RULE
    mc, mm = ({**MESH_LOCAL[(wheel, lv)], "build": meshes[lv]} for lv in ("coarse", "medium"))
    rm = GM.r_measures(mc, mm)
    lo, hi = min(rm.values()), max(rm.values())
    return {"measures": {k: round(v, 4) for k, v in rm.items()}, "lo": round(lo, 4), "hi": round(hi, 4),
            "ratio_expected_p1": [round(1 / hi, 3), round(1 / lo, 3)],
            "ratio_confirm_max": round(hi ** -g["p_confirm"], 3), "ratio_refute_min": round(lo ** -g["p_refute"], 3),
            "p_needed_for_2x": [round(math.log(2) / math.log(hi), 2), round(math.log(2) / math.log(lo), 2)]}


def rule_why(r_exp: dict) -> str:
    """Обоснование правила словами — числа из r_region (ожидаемые сетки)."""
    def fw(w):
        x = r_exp[w]
        return (f"{w}: r {x['lo']:.2f}–{x['hi']:.2f}, при p = 1 отношение {x['ratio_expected_p1'][0]:.2f}–"
                f"{x['ratio_expected_p1'][1]:.2f}, grid_error — <= {x['ratio_confirm_max']:.3f}, not_grid_error — > "
                f"{x['ratio_refute_min']:.3f}, «≥ 2 раз» — p >= {x['p_needed_for_2x'][0]:.2f}–{x['p_needed_for_2x'][1]:.2f}")
    return ("c06 — первый порядок (p = 1); по двум сеткам порядок известен грубо — подтверждение: p >= 0,5 (половина "
            "формального), опровержение: p < 0,2 (дисбаланс от сетки почти не зависит или растёт); вывод — только если он один "
            "на всём диапазоне r по областям (узлы, тетраэдры, стенка, слой). " + "; ".join(fw(w) for w in WHEEL_ORDER)
            + ". «≤ 0,5 %» у KV-3 (coarse 0,52 %) выполняется почти без изменения, «≥ 2 раз» быстрее формального первого "
            "порядка — оба справочные. Колесо — not_checked, если хоть один уровень не сошёлся по v3.1 (кроме порога "
            "дисбаланса), граничные условия разные или сгущение какой-то области < 1,3; смена знака дисбаланса (оба > 0,1 %) "
            "— inconclusive")


def time_rule(packs: list, vd: dict) -> str:
    """Правило времени словами — числа из packs (одно определение «до потолка» и «срока» на всё задание)."""
    tm = vd["time_model"]
    its = sorted((r["label"], r["iters"]) for r in tm["winner_runs"] if "_kv3_" in r["label"])
    kv = next(p for p in packs if p["wheel"] == "kv3_stage1")
    rc = next(r for r in kv["runs"] if r["level"] == "coarse")
    lim_lv = max(kv["runs"], key=lambda r: r["run_min_sizing"])["level"]
    return (f"t итерации = C x узлы / np (у np > 8 — C / EFF {EFF:g}); ожидаемое — C победителя 7edd "
            f"{tm['C_us_winner'][0]:.1f}–{tm['C_us_winner'][1]:.1f} мкс и итерации c06 на coarse (medium — x{ITER_K[0]:g}…"
            f"x{ITER_K[1]:g}), запуски по модели; до потолка — {vd['l3_setup']['iter_cap']} итераций при C "
            f"{tm['C_us_first_order_success'][1]:.1f} мкс + запуски; срок — {vd['l3_setup']['iter_cap']} x C_sizing "
            f"{tm['C_sizing_us']:g} мкс (/EFF) + запуски + 5 мин; у medium запуски до потолка и в сроке x{LAUNCH_K_MEDIUM:g}. "
            f"У KV-3 срок задаёт {'coarse-повтор на 8 процессах' if lim_lv == 'coarse' else 'medium'}: coarse-повтор до "
            f"потолка — {rc['run_min_at_cap'] / 60:.1f} ч, по сроку — {rc['run_min_sizing'] / 60:.1f} ч; ожидаемо он "
            f"кончается на ~{its[0][1]} итерациях ({', '.join(f'{lb} {it}' for lb, it in its)}), "
            f"~{rc['run_min_expected'][1] / 60:.1f} ч")


def build() -> dict:
    vd = verdict()
    setup = check_setup(vd)
    files = {f: sha_rel(f) for f in CODE + DATA}
    src = json.load(open(os.path.join(HERE, "jobs_aws_su2_kv3_v3.json"), encoding="utf-8"))["defaults"]
    defaults = dict(src, container_setup=[code_check_cmd(files)] + list(src["container_setup"]), disk_gb=MJ3.DISK_GB)
    if defaults.get("fallback_types") != [] or defaults.get("instance_type") != MJ3.ITYPE:
        raise SystemExit("defaults: только c7a.16xlarge без запасного (D7)")
    packs = [pack_times(w, vd, setup["launches_max"], len(setup["steps"])) for w in WHEEL_ORDER]
    jobs = [{"name": p["job"], "max_min": p["max_min"], "command": command(p, files[SETUP_REL])}
            for p in sorted(packs, key=lambda x: -x["max_min"])]
    est = estimate(packs)
    ref = GM.ref_rows(_p(REF_REL), setup["combo"])
    dirs = " ".join(f"routes/gtu/platform/aws/runs/<run_id>/{p['job']}" for p in packs)
    out_rel = f"{REL}/aws/su2_grid_medium_<run_id>.json"
    meshes = {lv: GM.mesh_params(lv) for lv in GM.LEVELS}
    ratios = {w: round((NODES[(w, "medium")] / NODES[(w, "coarse")]) ** (1 / 3), 3) for w in WHEEL_ORDER}
    r_exp = {w: r_region(w, meshes) for w in WHEEL_ORDER}
    prior = GM.prior_evidence(_p(REF_REL), PLAN_V3)
    for w in prior.values():
        w["rows"] = [{k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()} for r in w["rows"]]
    rule = dict(GM.GRID_RULE)
    return {
        "_comment": ("Сеточная сходимость coarse -> medium на победителе SU2 v3 (c06, su2_v3_verdict.json l3_setup), доля давления "
                     f"выхода {PFRAC:g}, колёса 7edd: KV-3 ступень 1 и core130 — по машине на колесо, medium (np {RUNS[0][1]}) и "
                     f"coarse-повтор (np {RUNS[1][1]}) параллельно. Решение владельца 04.12.2026 (второе окно, routes/gtu/README.md): "
                     "medium — параллельно с полным L3. Раннер берёт только defaults и jobs; флаги запуска (D30): --regions "
                     "eu-north-1 --retries 3. AWS не вызывался; runner.py plan — без AWS. Числа сметы и времени — оценка. "
                     "Сгенерировано make_jobs_su2_medium.py; правки — в нём."),
        "defaults": defaults, "jobs": jobs,
        "input": {"setup": SETUP_REL, "setup_sha256": files[SETUP_REL], "code_sha256": files,
                  "code_check": ("первая строка container_setup: sha256sum --check --strict по code_sha256 (код цепочки импорта "
                                 "grid_medium.py, шаблон, сборка SU2, постановка, входы колёс, requirements.txt) — при "
                                 "расхождении отказ до apt"),
                  "need": (f"закоммитить и запушить в ветку {M.BRANCH} файлы code_sha256 в этом виде; проверка до run: git fetch "
                           f"origin && for f in {' '.join(files)}; do git show origin/{M.BRANCH}:$f | sha256sum; done"),
                  "decision": ("решение владельца 04.12.2026, второе окно (routes/gtu/README.md, «Решения 04.12.2026, второе "
                               "окно»): порог дисбаланса 1,5 % для полного L3; сетка medium на колесе-победителе — параллельно "
                               "с полным L3 (--decision-mesh-medium make_jobs_l23.py)")},
        "setup": setup,
        "mesh": {"family": "bl (bl_build.py: тетраэдры impeller.py уровня + призматический слой на лопатке и втулке, зазор 0)",
                 "levels": meshes, "local": {f"{w}/{lv}": v for (w, lv), v in MESH_LOCAL.items()},
                 "r_by_nodes": ratios, "r_by_region": r_exp,
                 "r_by_size": {"h0": meshes["coarse"]["h0_b2"] / meshes["medium"]["h0_b2"],
                               "hb": meshes["coarse"]["hb_b2"] / meshes["medium"]["hb_b2"],
                               "layer": meshes["medium"]["r_layer"]},
                 "layer_rule": ("слой medium — refine_layer слоя coarse: та же толщина, рост 1,2^(15/24), h1 = 10 мкм x (g_m − 1)/0,2 "
                                "— шаг по нормали мельче в 1,657 раза по всей толщине слоя (у слоя bl_inflate.LEVEL_BL medium "
                                "5 мкм x 1,2 x 20 — в 2 раза у стенки и в 1,03 раза на границе слоя: ревью 04.12, п. 1)"),
                 "local_source": ("сборки 04.12.2026 в чистой копии HEAD 9930f59 + файлы узла (grid_medium.py mesh, один поток); "
                                  "coarse совпали с 7edd по md5; y+ — априорная оценка bl_inflate.y_plus_estimate по 1D-точке"),
                 "mesh_s_local": {f"{w}/{lv}": s for (w, lv), s in MESH_S.items()}, "mesh_k": MESH_K},
        "rule": dict(rule, why=rule_why(r_exp), then=GM.THEN),
        "prior_evidence": {"second_order_7edd": prior,
                           "note": ("до счёта medium: второй порядок (c11, c12) на той же сетке coarse KV-3 и с той же постановкой "
                                    "выхода (Giles STATIC_PRESSURE_1D, осреднение расхода маркеров) дал дисбаланс в разы меньше c06 — "
                                    "довод за дискретизацию, но не доказательство: у c11 и c12 турбулентность SA, релаксация Giles "
                                    "0,3, невязка лишь до −4,8 (установилось, не сошлось по v3.1); у core130 второй порядок разошёлся. "
                                    "Итог not_grid_error противоречил бы этому — тогда сначала под подозрением сетка medium "
                                    "(THEN.not_grid_error)")},
        "reference_7edd": {"file": REF_REL, "rows": ref,
                           "expect": ("coarse-повтор (np 8, c7a, тот же код SU2-цепочки, что в 7edd: factorial_su2, sweep_ramp, run_case "
                                      "и шаблон не менялись с 9433e41) — история побитно как c06 r1 7edd (D25); иначе — π и η в 0,1 %")},
        "packs": packs, "estimate": est,
        "time_model": {"C_us_winner": vd["time_model"]["C_us_winner"], "C_us_at_cap": vd["time_model"]["C_us_first_order_success"][1],
                       "C_sizing_us": vd["time_model"]["C_sizing_us"], "eff_np_gt_8": EFF, "iter_k_medium": list(ITER_K),
                       "coarse_iters_7edd": coarse_iters(vd), "launch_s": f"{MJ3.LAUNCH_S[0]:g} с + {MJ3.LAUNCH_S[1]:g} с x узлы",
                       "aggr_min": AGGR_MIN, "launch_k_medium_sizing": LAUNCH_K_MEDIUM,
                       "rule": time_rule(packs, vd),
                       "check": ("согласованность, а не проверка: C победителя взят из тех же 4 прогонов c06 7edd, с временем "
                                 "которых сверяется ожидаемый интервал coarse-повтора (тест); независимая проверка модели — факт "
                                 "этого прогона (C и запуск medium на 53 процессах) и проба L3")},
        "merge": {"commands": [f"python3 {REL}/grid_medium.py merge --in {dirs} --setup {SETUP_REL} --ref {REF_REL} "
                               f"--expect {','.join(WHEEL_ORDER)} --out {out_rel}",
                               f"python3 {REL}/grid_medium.py report --in {out_rel}"],
                  "note": ("папки задач — после runner.py collect; merge пересчитывает вердикт v3.1 каждого уровня по его числам "
                           "(criteria_v3.v31_from_numbers) и сравнение колеса по grid_point.json, сверяет sha256 постановки пакета "
                           "и coarse-повтор со строкой 7edd; отчёт — таблица coarse/medium (дисбаланс, π, η, расход, GCI)")},
        "gates": {"code": {"ok": None, "check": f"закоммитить и запушить код и данные input.code_sha256 в ветку {M.BRANCH}"},
                  "plan": {"ok": None, "check": "runner.py plan — код 0 (plan_check)"},
                  "not_a_gate": ("полный L3 этим не ждёт (решение владельца — параллельно): итог medium подтверждает или снимает "
                                 "довод, что дисбаланс — погрешность сетки")},
    }


def write(doc: dict, path: str, plan: bool = True) -> dict:
    with open(path, "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, indent=1)
        f.write("\n")
    if plan:
        est = {"ledger": doc["estimate"]["ledger"], "usd_expected": doc["estimate"]["usd_expected"]}
        doc["plan_check"] = MJ3.plan_check(path, est)
        doc["gates"]["plan"]["ok"] = doc["plan_check"]["exit_code"] == 0
        mps = [float(x) for ln in doc["plan_check"].get("lines") or [] for x in re.findall(r"MaxPrice ([0-9.]+)/ч", ln)]
        if mps:
            e, mp = doc["estimate"], max(mps)
            e["plan_max_price_usd_h"] = mp
            e["upper_bound_usd_plan_maxprice"] = round(sum((mp + MJ3.DISK_GB * M.DISK_USD_GB_H + M.IPV4_USD_H)
                                                           * (p["max_min"] + GRACE_MIN) / 60 for p in doc["packs"]), 1)
        with open(path, "w", encoding="utf-8") as f:
            json.dump(doc, f, ensure_ascii=False, indent=1)
            f.write("\n")
    return doc


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-plan", action="store_true")
    ap.add_argument("--out", default=OUT_JOBS)
    a = ap.parse_args(argv)
    doc = write(build(), a.out, plan=not a.no_plan)
    e = doc["estimate"]
    print(f"{os.path.basename(a.out)}: задач {e['jobs']} ({', '.join(j['name'] for j in doc['jobs'])}), машино-часов "
          f"{e['machine_hours']['expected']} (с потерями спота {e['machine_hours']['with_spot_losses']}), ожидается "
          f"{e['usd_expected']['total']} долл. (с потерями {e['usd_expected']['with_spot_losses']}, до потолка "
          f"{e['usd_expected']['at_cap']}), верхняя граница {e['upper_bound_usd']} ({e['upper_bound_usd_all_retries']} со всеми "
          f"повторами); plan: код {(doc.get('plan_check') or {}).get('exit_code')}")
    for p in doc["packs"]:
        print(f"  {p['job']}: " + "; ".join(f"{r['level']} {r['nodes']} узлов np {r['np']} — {r['run_min_expected']} мин "
                                            f"(до потолка {r['run_min_at_cap']}, срок {r['run_min_sizing']})" for r in p["runs"])
              + f"; машина {p['machine_min_expected']} мин, срок SU2 {p['time_limit_s']} с, сторож {p['max_min']} мин")
    return 0 if a.no_plan or doc["plan_check"]["exit_code"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
