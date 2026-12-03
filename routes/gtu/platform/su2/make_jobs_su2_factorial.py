#!/usr/bin/env python3
"""Пакет routes/gtu/platform/aws/runner.py: факторный перебор постановки SU2 колеса, версия 2 — широкий перебор за
один заход вместо шести вариантов разгона (f8a0). Семь факторов, 48 сочетаний x 2 колеса x 2 повтора = 192 расчёта,
по 8 расчётов на машину c7a.16xlarge (по 8 процессов MPI), 24 машины через очередь раннера (квота — 6 одновременно).

План (plan_factorial_v2.json):
  * ортогональный массив OA(36; 3^5 2^2) — 36 сочетаний, каждая пара факторов сбалансирована: главные эффекты не
    смешаны друг с другом (поиск отжигом с фиксированным зерном, проверка баланса всех пар — в design_quality);
  * 12 сочетаний добраны D-оптимально (по 4 на уровень сетки) под модель «главные эффекты + сетка x схема, сетка x
    турбулентность, сетка x выход, сетка x разгон»: если сетка решает, видно, зависит ли от неё действие остальных;
  * пакет машины — одно колесо и один уровень сетки (сетка строится один раз), 8 расчётов; повтор сочетания всегда
    на другой машине (сверка детерминизма между машинами при том же числе процессов).

Пишет рядом:
  plan_factorial_v2.json            — факторы, сочетания, качество плана, пакеты, параметры расчёта (машина читает его);
  jobs_aws_su2_kv3_factorial.json   — 24 задачи раннера + факты, критерии, смета, сбор и вывод runner.py plan.

  python make_jobs_su2_factorial.py                 # план, пакет, plan_check
  python make_jobs_su2_factorial.py --no-plan       # без runner.py plan
  python make_jobs_su2_factorial.py --mini DIR      # команды миниатюр (контейнер gtu-platform:local)
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import factorial_su2 as FS  # noqa: E402
import make_jobs_su2_kv3 as M  # noqa: E402

OUT_JOBS = os.path.join(HERE, "jobs_aws_su2_kv3_factorial.json")
OUT_DESIGN = os.path.join(HERE, "plan_factorial_v2.json")
REL = FS.REL
OA_SEED = 20261203
AUG_PER_MESH = 4
RUNS_PER_MACHINE = 8
NP = 8                   # 8 расчётов x 8 процессов = 64 ядра c7a.16xlarge
ITER_CAP = 5000          # потолок итераций расчёта (разгон ~1600–2800 обязательных + удержание базы)
FINAL_HOLD = {"iter": 400, "max": 40}
DISK_GB = 80

# ----------------------------------------------------------------------------------------------- время
# Узлы сеток без зазора — командой factorial_su2.py mesh (один поток, как на машине), coarse, сборка 03.12.2026;
# core130 tet и bl собраны дважды — md5 совпал. На машине (другой процессор) узлов может быть на доли процента иначе.
NODES = {("core130", "tet"): 49965, ("core130", "bl"): 214575, ("core130", "blwf"): 104835,
         ("kv3_stage1", "tet"): 135777, ("kv3_stage1", "bl"): 503667, ("kv3_stage1", "blwf"): 258407}
C_EXPECTED = 16.5        # мкс на узел и итерацию на процесс: замер 50 итераций слоя (su2bench/bl, 4 процесса): core130
                         # 722 тыс. узлов 2,95 с, KV-3 1,196 млн 4,9 с на итерацию -> 16,4–16,6
C_SIZING = 30.0          # запас для срока: 8 расчётов на машине делят полосу памяти (на c7a не замерено)
EFF = 0.8                # доля идеального ускорения (допущение make_jobs_su2_kv3.py)
OVERHEAD_S0, OVERHEAD_PER_NODE = 10.0, 1.7e-5   # запуск шага: run_case (копия сетки, сверка ключей) + чтение и разбиение
                                                # сетки SU2; по прогонам su2bench/bl: 22 с (722 тыс.), 30 с (1,2 млн)
LAUNCHES_EXPECTED, LAUNCHES_MAX = 16, 30
BOOT_MIN, SETUP_MIN, FINISH_MIN, RUNNER_RESERVE_MIN = 3.0, 12.0, 3.0, 8.0
MESH_MIN = {"tet": 1.0, "bl": 3.0, "blwf": 3.0}   # один поток: core130 bl 25 с, KV-3 bl ~80–120 с (оценка по 2 потокам)


def s_per_iter(nodes: int, c_us: float, np_: int = NP) -> float:
    return c_us * 1e-6 * nodes / np_ / EFF


def launch_s(nodes: int) -> float:
    return OVERHEAD_S0 + OVERHEAD_PER_NODE * nodes


# ----------------------------------------------------------------------------------------------- план
def search_oa(n: int, sizes: list, seed: int, max_iter: int = 400000) -> list:
    """Ортогональный массив силы 2: n строк, столбцы с числом уровней sizes. Отжиг перестановками внутри столбца
    (баланс столбца сохраняется), цель — нулевое отклонение частот всех пар от n/(s_a s_b). Возвращает строки."""
    for a, b in itertools.combinations(sizes, 2):
        if n % (a * b):
            raise SystemExit(f"OA({n}): {a} x {b} не делит {n} — ортогонального массива нет")
    rng = random.Random(seed)
    cols = []
    for s in sizes:
        c = [i % s for i in range(n)]
        rng.shuffle(c)
        cols.append(c)
    m = len(sizes)

    def pair_cost(i, j):
        cnt = {}
        for x, y in zip(cols[i], cols[j]):
            cnt[(x, y)] = cnt.get((x, y), 0) + 1
        want = n / (sizes[i] * sizes[j])
        return sum((cnt.get((x, y), 0) - want) ** 2 for x in range(sizes[i]) for y in range(sizes[j]))
    cost = {(i, j): pair_cost(i, j) for i, j in itertools.combinations(range(m), 2)}
    total = sum(cost.values())
    temp = 2.0
    for it in range(max_iter):
        if total == 0 and len({tuple(c[r] for c in cols) for r in range(n)}) == n:
            break
        j = rng.randrange(m)
        r1, r2 = rng.randrange(n), rng.randrange(n)
        if cols[j][r1] == cols[j][r2]:
            continue
        cols[j][r1], cols[j][r2] = cols[j][r2], cols[j][r1]
        new = {k: pair_cost(*k) for k in cost if j in k}
        delta = sum(new.values()) - sum(cost[k] for k in new)
        if delta <= 0 or rng.random() < math.exp(-delta / temp):
            cost.update(new)
            total += delta
        else:
            cols[j][r1], cols[j][r2] = cols[j][r2], cols[j][r1]
        temp = max(0.05, temp * 0.99995)
    if total != 0:
        raise SystemExit(f"OA({n}) не найден за {max_iter} шагов (остаток {total})")
    return [[c[r] for c in cols] for r in range(n)]


def effect_cols(row: list, sizes: list, inter: list) -> list:
    """Строка модели: 1, эффектное кодирование каждого фактора (s − 1 столбцов: e_j или −1 у последнего уровня),
    произведения столбцов пар inter."""
    blocks = []
    for v, s in zip(row, sizes):
        blocks.append([(1.0 if v == j else 0.0) - (1.0 if v == s - 1 else 0.0) for j in range(s - 1)])
    out = [1.0] + [x for b in blocks for x in b]
    for a, b in inter:
        out += [x * y for x in blocks[a] for y in blocks[b]]
    return out


def d_augment(base: list, sizes: list, inter: list, per_level: int, strat_col: int, seed: int) -> list:
    """Добрать per_level строк на каждый уровень столбца strat_col, максимизируя det(X'X) модели с взаимодействиями
    inter: жадно, затем обмены (Фёдоров) внутри уровня. Кандидаты — полный факторный перебор без строк base."""
    import numpy as np
    cand = [list(r) for r in itertools.product(*[range(s) for s in sizes]) if list(r) not in base]
    Xc = np.array([effect_cols(r, sizes, inter) for r in cand])
    X0 = np.array([effect_cols(r, sizes, inter) for r in base])
    p = X0.shape[1]
    ridge = 1e-6 * np.eye(p)
    chosen = []

    def logdet(idx):
        X = np.vstack([X0] + ([Xc[idx]] if idx else []))
        return np.linalg.slogdet(X.T @ X + ridge)[1]
    rng = random.Random(seed)
    for lev in range(sizes[strat_col]):
        pool = [i for i, r in enumerate(cand) if r[strat_col] == lev]
        for _ in range(per_level):
            best = max((i for i in pool if i not in chosen),
                       key=lambda i: (logdet(chosen + [i]), -rng.random()))
            chosen.append(best)
    improved = True
    while improved:
        improved = False
        cur = logdet(chosen)
        for k in range(len(chosen)):
            lev = cand[chosen[k]][strat_col]
            for i in (i for i, r in enumerate(cand) if r[strat_col] == lev and i not in chosen):
                trial = chosen[:k] + [i] + chosen[k + 1:]
                v = logdet(trial)
                if v > cur + 1e-9:
                    chosen, cur, improved = trial, v, True
    return [cand[i] for i in chosen]


def design_quality(rows: list, sizes: list, names: list, inter: list) -> dict:
    import numpy as np
    bal = {names[j]: {str(v): sum(1 for r in rows if r[j] == v) for v in range(s)} for j, s in enumerate(sizes)}
    pair_ok = True
    worst = 0.0
    for a, b in itertools.combinations(range(len(sizes)), 2):
        want = len(rows) / (sizes[a] * sizes[b])
        for x in range(sizes[a]):
            for y in range(sizes[b]):
                c = sum(1 for r in rows if r[a] == x and r[b] == y)
                worst = max(worst, abs(c - want) / want)
                if c != want:
                    pair_ok = False
    Xm = np.array([effect_cols(r, sizes, []) for r in rows])[:, 1:]
    Xm = Xm - Xm.mean(0)
    cor = np.corrcoef(Xm.T)
    blocks, k = [], 0
    for s in sizes:
        blocks.append(list(range(k, k + s - 1)))
        k += s - 1
    cross = max((abs(cor[i, j]) for a, b in itertools.combinations(range(len(sizes)), 2)
                 for i in blocks[a] for j in blocks[b]), default=0.0)
    Xi = np.array([effect_cols(r, sizes, inter) for r in rows])
    Xe = np.array([effect_cols(r, sizes, []) for r in rows])
    pe = Xe.shape[1]
    d_eff = float(np.linalg.det(Xe.T @ Xe / len(rows)) ** (1.0 / pe))
    return {"rows": len(rows), "distinct_rows": len({tuple(r) for r in rows}), "balance": bal,
            "all_pairs_balanced": pair_ok, "max_pair_count_deviation_rel": round(worst, 4),
            "max_abs_corr_between_main_effect_columns": round(float(cross), 4),
            "main_effects_params": pe, "main_effects_D_efficiency": round(d_eff, 4),
            "interaction_model_params": int(Xi.shape[1]), "interaction_model_rank": int(np.linalg.matrix_rank(Xi))}


def build_design() -> dict:
    keys = FS.FACTOR_KEYS
    sizes = [len(FS.LEVELS[k]) for k in keys]
    ids = [list(FS.LEVELS[k]) for k in keys]
    oa = search_oa(36, sizes, OA_SEED)
    mesh = keys.index("mesh")
    inter = [(mesh, keys.index(k)) for k in ("scheme", "turb", "outlet", "ramp")]
    aug = d_augment(oa, sizes, inter, AUG_PER_MESH, mesh, OA_SEED)
    rows = oa + aug
    combos = {}
    for i, r in enumerate(rows):
        combos[f"c{i:02d}"] = {"levels": {k: ids[j][r[j]] for j, k in enumerate(keys)},
                               "source": "oa" if i < len(oa) else "aug"}
    q = {"oa": design_quality(oa, sizes, keys, inter), "all": design_quality(rows, sizes, keys, inter),
         "oa_seed": OA_SEED, "augmentation": {"per_mesh_level": AUG_PER_MESH, "model": "главные эффекты + сетка x "
                                              "(схема, турбулентность, выход, разгон)", "criterion": "D (det X'X)"}}
    return {"combos": combos, "quality": q, "oa": [f"c{i:02d}" for i in range(len(oa))],
            "aug": [f"c{i:02d}" for i in range(len(oa), len(rows))]}


def iteration_budget(combos: dict) -> dict:
    """Обязательные итерации стратегии (шаги без порций удержания) по сочетаниям и запас до потолка ITER_CAP на
    удержания и откаты; d1 условный — от него зависит только INIT_MACH."""
    mj = {"d1": {"C1": 150.0, "T1": 300.0}}
    need = {}
    for c, v in combos.items():
        st = FS.build_strategy(dict(v["levels"], _id=c), mj, FINAL_HOLD)
        need[c] = sum(int(s["iter"]) for s in st["steps"])
    worst = max(need, key=need.get)
    return {"iter_cap": ITER_CAP, "mandatory_min": min(need.values()), "mandatory_max": need[worst],
            "mandatory_max_combo": worst, "allowance_min": ITER_CAP - need[worst],
            "allowance_note": (f"на порции удержания (по 200 итераций на промежуточных шагах, по {FINAL_HOLD['iter']} "
                               "на базе) и откаты лестницы; расчёт без успеха к потолку — timeout")}


def build_packs(combos: dict) -> list:
    """Пакет — одно колесо и один уровень сетки: 16 сочетаний x 2 повтора = 32 расчёта на 4 машины. Повтор 1
    сочетаний первой половины — машина 0, второй — 1; повтор 2 — машины 2 и 3: пара повторов всегда на разных машинах."""
    packs = []
    for wheel in ("kv3_stage1", "core130"):
        for mesh in FS.LEVELS["mesh"]:
            cs = sorted(c for c, v in combos.items() if v["levels"]["mesh"] == mesh)
            half = (len(cs) + 1) // 2
            groups = [(1, cs[:half]), (1, cs[half:]), (2, cs[:half]), (2, cs[half:])]
            for k, (rep, part) in enumerate(groups):
                n = NODES[(wheel, mesh)]
                packs.append({"pack": len(packs), "wheel": wheel, "mesh": mesh, "part": k, "np": NP, "nodes": n,
                              "runs": [{"combo": c, "rep": rep} for c in part]})
    for p in packs:
        if len(p["runs"]) > RUNS_PER_MACHINE:
            raise SystemExit(f"пакет {p['pack']}: {len(p['runs'])} расчётов > {RUNS_PER_MACHINE}")
        n = p["nodes"]
        t_exp = ITER_CAP * s_per_iter(n, C_EXPECTED) + LAUNCHES_EXPECTED * launch_s(n)
        t_lim = ITER_CAP * s_per_iter(n, C_SIZING) + LAUNCHES_MAX * launch_s(n) + 120
        p["time_limit_s"] = int(math.ceil(t_lim / 60.0) * 60)
        p["run_min_expected"] = round(t_exp / 60, 1)
        p["max_min"] = int(math.ceil(BOOT_MIN + SETUP_MIN + MESH_MIN[p["mesh"]] + p["time_limit_s"] / 60 + FINISH_MIN
                                     + RUNNER_RESERVE_MIN + 4))
        p["machine_min_expected"] = round(BOOT_MIN + SETUP_MIN + MESH_MIN[p["mesh"]] + p["run_min_expected"]
                                          + FINISH_MIN, 1)
        p["job"] = f"su2-fact2-{FS.WHEELS[p['wheel']]['short']}-{p['mesh']}-p{p['part']}"
    return packs


# ----------------------------------------------------------------------------------------------- задачи
def command(pk: dict, sha: str, design_rel: str, mini: dict | None = None) -> str:
    env = list(M.ENV_LINES)
    if mini:
        env = [ln if not ln.startswith("W=") else "W=/gtu/work; mkdir -p \"$W\"" for ln in env]
    args = ["--design", design_rel, "--design-sha", sha, "--pack", str(pk["pack"]), "--work", "\"$W\"",
            "--out", "\"$GTU_OUT\"", "--su2-src", "/opt/SU2-src"]
    if mini:
        args += ["--mini-iter", str(mini["iter"]), "--np", str(mini["np"]), "--time-limit", str(mini["time_limit"])]
    else:
        args += ["--job-max-min", str(pk["max_min"])]
    return "\n".join(env + [f"python {REL}/factorial_su2.py pack " + " ".join(args)
                            + " > \"$GTU_OUT/pack.out\" 2>&1 || echo \"pack exit $?\" >> \"$GTU_OUT/pack_exit.txt\""])


def lpt_makespan(durations: list, slots: int) -> float:
    load = [0.0] * slots
    for d in sorted(durations, reverse=True):
        i = load.index(min(load))
        load[i] += d
    return max(load)


def estimate(packs: list) -> dict:
    usd_h = M.PRICE_EXPECTED + M.IPV4_USD_H + DISK_GB * M.DISK_USD_GB_H
    mach = [p["machine_min_expected"] for p in packs]
    mins = sum(mach)
    upper = sum((M.PRICE_UPPER + DISK_GB * M.DISK_USD_GB_H + M.IPV4_USD_H) * (p["max_min"] + 10) / 60 for p in packs)
    out_gb = 0.0
    for p in packs:   # на расчёт: история, журналы, cfg ~5 МБ; итоговый рестарт — у кандидатов в успех (повтор 1)
        out_gb += len(p["runs"]) * (0.005 + 0.5 * p["nodes"] * 15 * 8 / 1e9)
    return {
        "machines": len(packs), "instance_type": "c7a.16xlarge (запасной c7i.16xlarge)", "vcpu_per_machine": M.VCPU,
        "runs": sum(len(p["runs"]) for p in packs), "np_per_run": NP, "runs_per_machine": RUNS_PER_MACHINE,
        "iter_cap": ITER_CAP, "machine_hours_expected": round(mins / 60, 2),
        "usd": {"total_expected": round(mins / 60 * usd_h + out_gb * (M.S3_USD_GB_MONTH + M.EGRESS_USD_GB), 2),
                "spot_expected": round(mins / 60 * M.PRICE_EXPECTED, 2),
                "ipv4_disk": round(mins / 60 * (M.IPV4_USD_H + DISK_GB * M.DISK_USD_GB_H), 3),
                "s3_and_transfer": round(out_gb * (M.S3_USD_GB_MONTH + M.EGRESS_USD_GB), 3)},
        "upper_bound_usd": round(upper, 2),
        "upper_bound_rule": "раннер: (MaxPrice 1,4206 + диск + IPv4) x (max_min + 10)/60 на машину — если все дойдут до сторожа",
        "wall_clock_h_expected_quota6": round(lpt_makespan(mach, 6) / 60, 2),
        "wall_clock_note": ("очередь раннера, 6 машин одновременно (квота 384 vCPU спота us-east-1); задачи в файле — по "
                            "убыванию ожидаемого времени (самые долгие — в первую волну)"),
        "outputs_gb_estimate": round(out_gb, 2),
        "time_model": {
            "run": (f"итерация t = C x узлы / {NP} процессов / EFF; расчёт = {ITER_CAP} итераций (потолок; успех — раньше) + "
                    "запуски шагов x (10 с + 1,7e-5 с x узлы)"),
            "C_expected_us": C_EXPECTED, "C_sizing_us": C_SIZING, "EFF": EFF,
            "launches_expected": LAUNCHES_EXPECTED, "launches_max_for_limit": LAUNCHES_MAX,
            "machine": "загрузка 3 + контейнер и сборка SU2 12 + сетка 1–3 + расчёты (параллельно) + сбор 3 мин",
            "nodes": {f"{w}/{m}": n for (w, m), n in NODES.items()},
            "basis": ["C — замер 50 итераций SST на сетках со слоем (su2bench/bl, 4 процесса общей машины, 03.12.2026); "
                      "на c7a ядро быстрее, но 8 расчётов делят полосу памяти — не замерено",
                      "узлы — локальная сборка сеток без зазора 03.12.2026 командой mesh (один поток)",
                      "подготовка, цена, IPv4, диск, S3 — ставки make_jobs_su2_kv3.py (ledger.jsonl прошлых прогонов)"]},
        "price": {"expected_usd_h": M.PRICE_EXPECTED, "upper_usd_h": M.PRICE_UPPER},
        "per_pack": [{"job": p["job"], "nodes": p["nodes"], "runs": len(p["runs"]), "run_min_expected": p["run_min_expected"],
                      "time_limit_s": p["time_limit_s"], "machine_min_expected": p["machine_min_expected"],
                      "max_min": p["max_min"]} for p in packs],
    }


def facts() -> dict:
    return {
        "aws": [
            "c8f9 (проба): разошлись оба колеса — рампы сжаты в 10 раз (--base-iter-scale 0.1)",
            "371e (полный план базы smoke075: s1 170 + s2 200 + s3 150): core130 дошёл (дисбаланс 0,44 %, rms[Rho] −4,8, "
            "PR 3,22, η 0,66); kv3_stage1 — нет (дисбаланс 16,5 %, невязка растёт, η 1,12 — нефизично); точки по 200 "
            "итераций — ни одна не сошлась",
            "f8a0 (6 стратегий разгона: контроль, развязка, лестница с откатом, JST, SA, выход по расходу): ни одна не "
            "довела базу до установления; лучшая v3 срывается на 4–5-м шаге; контроль v1 у core130 — NaN после 520 "
            "итераций при той же схеме, что в 371e сошлась"],
        "benchmark_03_12": [
            "SU2 v8.6.0 исправен: transonic_stator_restart и axial_stage2D совпали с parallel_regression.py до знака; "
            "centrifugal_blade (ключи переведены на v8.6.0) сходится без рамп до rms[Rho] −11,2, η_tt 91,5 %, дисбаланс 0,11 %",
            "настройки эталона Jones на core130 coarse (тетраэдры): 600 итераций без NaN, но rms[Rho] стоит около −5,5, "
            "расход 4,0 кг/с вместо 9,95, η_tt 1,004; продолжение — NaN через ~200 (первый порядок) и ~50 (второй)",
            "на одном разбиении расчёт побитно повторяется (4 повтора core130, 3 — без зазора): разные исходы AWS — "
            "вероятно, от разного числа процессов",
            "на полной частоте узлы стенок нефизичны (T от 4 К, ρ до 20 кг/м³): 17 % всех узлов и 42 % узлов лопатки "
            "через 600 итераций; рампы, штатный шаблон, правка энергии узла стенки дефект не убирают; без зазора — "
            "втрое меньше, но продолжение всё равно расходится; medium (2 ячейки в зазоре) — 36,6 % узлов лопатки; "
            "невязкий доходит до расчётного расхода, но расходится у стыка лопатки и втулки у выходной кромки"],
        "mesh_03_12": [
            "встроенный пограничный слой Gmsh 4.15.2 в 3D для этой задачи не годится (BoundaryLayer — только 2D; "
            "extrudeBoundaryLayer не вырезает слой из тетраэдров)",
            "bl_inflate.py «раздувает» готовую тетраэдрическую сетку призмами вдоль сглаженных нормалей, периодика "
            "узел в узел сохраняется; bl_build.py собирает core130 и KV-3 stage1",
            "coarse: h1 10 мкм, рост 1,2, 15 слоёв (0,72 мм); y+ первого слоя по медиане 3,8 (core130), 7,5 (KV-3); "
            "50 итераций SST на полной частоте — нефизичных узлов 0 (с зазором)",
            "без зазора (этот перебор): core130 214 575 узлов, KV-3 503 552; под функции стенки (100 мкм x 5 слоёв) — "
            "104 637 и 258 449; тетраэдры без зазора — 49 965 и 135 647"],
        "risks": [
            ("функции стенки во вращающейся системе (SU2 v8.6.0) считаются по абсолютной скорости — уровень blwf, "
             "вероятно, провалится или даст нефизичный КПД (local_mini_check.found); сочетания Эйлер->SST x blwf в "
             "миниатюре — NaN на первой итерации RANS; c04 без сжатия — NaN на 30 % частоты после ~510 итераций; замена "
             "для следующей версии — тот же слой 100 мкм без функций стенки"),
            ("повтор побитно сравним только на том же типе машины: запасной c7i.16xlarge вместо c7a может дать другое "
             "округление (merge пишет тип машины и md5 сетки рядом с расхождением)"),
            ("C на c7a.16xlarge с 8 расчётами на машине не замерено: срок — по C_SIZING 30 мкс (1,8 x локального), "
             "смета — по 16,5"),
            "в ветке пока нет bl_inflate.py, bl_build.py, factorial_su2.py и плана — без них задачи упадут на сетке (requires_in_branch)"],
    }


def criteria_doc() -> dict:
    return {
        "per_run": [
            "дисбаланс расхода вход/выход <= 1 % (среднее за 50 строк) при прямом течении (вход > 0 > выход)",
            "невязка плотности упала >= 3 порядков от первой итерации цепочки (цель — 4) и не растёт (наклон за 200 "
            "итераций <= +0,05 порядка/100); расход на входе меняется <= 0,5 % за 200 итераций",
            "π и КПД физичны: 1 < PR_tt <= 1,3 x PR одномерной оценки, TR_tt > 1, 0,5 <= η_tt < 1, TotTotEff SU2 в "
            "[50; 100) %, PRTT SU2 и свой PR_tt расходятся <= 5 %; без NaN",
            f"поле физично: узлов с T вне [0,5 T01; 3 T01] (или нечисло, p <= 0) — не больше {FS.FIELD_BAD_MAX:.1%} "
            "(su2bench/benchmark.md, п. 5.5: прежняя дымовая проверка проходила и на нефизичном поле)",
            "повтор совпал: тот же вердикт и побитно та же история (без столбцов времени) на другой машине при том же "
            "числе процессов; расхождение — с первой строкой, столбцом и md5 сетки; пара, где хоть один повтор "
            "остановлен сроком (часами, не потолком итераций), — not_comparable, а не расхождение"],
        "success": "все пять пунктов; без повтора — all_but_repeat",
        "stop": (f"расчёт останавливается по успеху, по NaN или по потолку {ITER_CAP} итераций (порция сверх потолка не "
                 "начинается) — не по часам, поэтому повторы сравнимы целиком; срок по времени — только страховка"),
        "verdicts": ("success > established (всё, кроме 3 порядков) > reached_base > stuck > timeout (потолок или срок до "
                     "базы) > diverged > error — как sweep_ramp.py"),
        "effects": ("главные эффекты — по первому повтору: по каждому фактору и уровню доля успеха, средний ранг вердикта, "
                    "порядки падения невязки, log10 дисбаланса; η² — доля суммы квадратов фактора; отдельно по ортогональному "
                    "массиву (36), по всем 48 и внутри каждого уровня сетки; по каждому колесу и вместе"),
        "thresholds_source": "пороги гейтов — sweep_ramp.GATES и PHYS (приняты там, не из документации SU2)",
    }


# Миниатюры 03.12.2026 (локально): копия git archive HEAD + файлы перебора и bl_inflate.py, bl_build.py (их нет в HEAD)
# в /dev/shm (диск сессии заполнен чужими расчётами), SU2 v8.6.0 с MPI (сборка сессии), 4 ядра общей машины (загрузка
# до 13 от чужих задач), 2 процесса на расчёт, 4 итерации на шаг (рампы — 3), план — plan_factorial_v2.json с пакетом
# миниатюры; ключи cfg сверены с Common/src/CConfig.cpp v8.6.0 (run_case.py --su2-src).
MINI_CHECK = {
    "where": ("локально 03.12.2026, /dev/shm: git archive HEAD + factorial_su2.py, bl_inflate.py, bl_build.py; SU2 v8.6.0 "
              "MPI, 2 процесса, 4 итерации на шаг; числа миниатюр — проверка хода, не физика"),
    "pack_end_to_end": ("пакет core130 tet (c03 x 2 повтора + c08) командой pack: сетка командой mesh в один поток 9,1 с, "
                        "49 965 узлов; 3 расчёта параллельно, 86 с; pack_summary.json, код 0"),
    "repeat": ("c03 повторы 1 и 2 (одно разбиение на 2 процесса): отпечатки истории совпали побитно; merge: сверено 1, "
               "совпало 1"),
    "euler_to_sst": ("c03 (core130, тетраэдры, без функций стенки): шаг Эйлера — SOLVER EULER, все стенки MARKER_EULER, без "
                     "RMS_TKE; рестарт 11 полей -> 13 (k 46,3 м²/с², ω 2,86e5 1/с); SU2 принял, t_rans, to_p, база прошли"),
    "iter_cap": "c03 с потолком 8 итераций: после двух шагов (8 итераций) to_p не начат, вердикт timeout, iter_cap_hit",
    "keys": ("все cfg миниатюр (JST, ROE, SA, SST, Эйлер, функции стенки, Giles эталона, CFL_REDUCTION_TURB): неизвестных "
             "ключей 0 (770 — число ключей, зарегистрированных в CConfig.cpp v8.6.0, а не ключей в cfg)"),
    "keys_all_combos": ("независимая сверка 03.12.2026: cfg всех шагов всех 48 сочетаний (порция 0, порция удержания, "
                        "первый откат лестницы) тем же путём make_runner -> step_argv -> rc -> run_case.py, без SU2 — "
                        "554 cfg, 88 разных ключей, все зарегистрированы в Common/src/CConfig.cpp v8.6.0 (тег, md5 "
                        "657643d9…); SU2_CFD -d по всем 554 (RESTART_SOL= NO, сетка core130 tet) — Exit Success"),
    "coverage": {"c03": "core130 tet: JST, Эйлер->SST, выход по расходу, эталонные рампы, 1D-вход, CFL осторожный",
                 "c08": "core130 tet: схема эталона, SA, Giles эталона, лестница, покой, CFL осторожный",
                 "c01": "core130 bl: JST, SA, Giles 1D, развязка, 1D-вход, CFL эталона",
                 "c04": "core130 blwf: ROE+MUSCL, SST, расход, лестница, покой, CFL эталона; функции стенки",
                 "c46": "KV-3 blwf: JST, Эйлер->SST, Giles 1D, лестница, 1D-вход, CFL эталона; функции стенки"},
    "found": [
        ("функции стенки SU2 v8.6.0 во вращающейся системе берут абсолютную скорость: CNSSolver::SetTau_Wall_WF читает "
         "nodes->GetVelocity(Point_Normal) без вычитания скорости сетки, а на стенке с прилипанием та же сборка задаёт "
         "скорость узла = скорость сетки (абсолютная); у вращающихся втулки и лопатки касательная скорость в функции "
         "стенки — до ωr ~500 м/с вместо относительной -> трение и температура стенки по Крокко — Буземану завышены"),
        ("миниатюры с функциями стенки: c04 — NaN на 3-й итерации второго шага лестницы (Warning: T_Wall < 0), c46 — NaN на "
         "первой итерации RANS после Эйлера (скольжение на стенке + функция стенки; 434 предупреждения T_Wall < 0); без "
         "функций стенки (c03, c08, c01) все шаги прошли"),
        ("c04 без сжатия (настоящие длины шагов, потолок 700 итераций): на 30 % частоты 220 + 200 итераций без NaN "
         "(дисбаланс 15 % -> 1,1 %, y+ < 5 в 10 160 точках стенки — там функция отключается), затем NaN на 91-й итерации "
         "третьей порции (3 предупреждения T_Wall < 0, быстрее всего растёт max[k]); откат лестницы (CFL вдвое) — NaN на "
         "84-й итерации; итог diverged, 595 итераций, 913 с"),
        ("уровень blwf оставлен в плане (задание владельца): перебор измерит его на 32 сочетаниях-колёсах; ожидание — "
         "ранний NaN (машина пакета освобождается раньше срока) или нефизичный КПД"),
    ],
    "memory": ("RSS SU2 на 2 процессах: KV-3 blwf (258 тыс. узлов, шаг Эйлера) — 0,82 и 0,90 ГБ на процесс; core130 "
               "blwf (105 тыс., SST) — 0,55 ГБ; по 13 КБ/узел (make_jobs_su2_kv3.KB_PER_NODE) 8 расчётов KV-3 bl — ~52 ГБ "
               "из 128 ГБ c7a.16xlarge"),
    "launch": ("шаг миниатюры из 4 итераций целиком (запуск run_case, чтение и разбиение сетки, 4 итерации): ~12 с "
               "(50 тыс. узлов), 14–32 с (215 тыс.), 24–35 с (258 тыс.) при загрузке общей машины 11–13 — в модели срока "
               "запуск 10 с + 1,7e-5 с x узлы без итераций"),
}


def build(design_path: str = OUT_DESIGN) -> dict:
    d = build_design()
    packs = build_packs(d["combos"])
    run = {"iter_cap": ITER_CAP, "final_hold_iter": FINAL_HOLD["iter"], "final_hold_max": FINAL_HOLD["max"], "np": NP,
           "light_load": FS.LIGHT_LOAD, "base_load": FS.BASE_LOAD, "m_frac": FS.M_FRAC}
    design = {
        "_comment": ("План факторного перебора SU2 v2 (factorial_su2.py читает его на машине). Сгенерировано "
                     "make_jobs_su2_factorial.py; правки — в нём и в factorial_su2.FACTORS. Сочетания c00–c35 — "
                     "ортогональный массив, c36–c47 — D-оптимальное дополнение."),
        "factors": [{"key": f["key"], "title": f["title"],
                     "levels": [{k: v for k, v in lv.items() if k in ("id", "title")} for lv in f["levels"]]}
                    for f in FS.FACTORS],
        "combos": d["combos"], "oa_combos": d["oa"], "aug_combos": d["aug"], "design_quality": d["quality"],
        "run": run, "wheels": {k: v["about"] for k, v in FS.WHEELS.items()},
        "iterations": iteration_budget(d["combos"]),
        "packs": [{k: p[k] for k in ("pack", "job", "wheel", "mesh", "part", "np", "nodes", "time_limit_s", "max_min",
                                     "runs")} for p in packs]}
    with open(design_path, "w", encoding="utf-8") as f:
        json.dump(design, f, ensure_ascii=False, indent=1)
        f.write("\n")
    sha = FS.design_sha(design_path)
    design_rel = f"{REL}/{os.path.basename(design_path)}"
    order = sorted(packs, key=lambda p: -p["machine_min_expected"])
    jobs = [{"name": p["job"], "command": command(p, sha, design_rel), "max_min": p["max_min"], "disk_gb": DISK_GB}
            for p in order]
    est = estimate(packs)
    table = [{"combo": c, "source": v["source"], **v["levels"]} for c, v in d["combos"].items()]
    return {
        "_comment": ("Факторный перебор постановки SU2 колеса v2: 48 сочетаний 7 факторов x 2 колеса (KV-3 ступень 1, "
                     "core130; coarse, без зазора) x 2 повтора = 192 расчёта, 24 машины c7a.16xlarge по 8 расчётов x 8 "
                     "процессов. Раннер берёт только defaults и jobs; остальное — для сессии. Код — ветка "
                     f"{M.BRANCH}; запуск — после того, как в ветке будут factorial_su2.py, plan_factorial_v2.json "
                     "(sha256 в команде) и узел geom bl_inflate.py, bl_build.py (requires_in_branch). "
                     "Сгенерировано make_jobs_su2_factorial.py; правки — в нём."),
        "defaults": {"instance_type": "c7a.16xlarge", "fallback_types": ["c7i.16xlarge"], "image": "al2023",
                     "container": M.CONTAINER, "container_setup": M.CONTAINER_SETUP},
        "jobs": jobs,
        "requires_in_branch": [f"{REL}/factorial_su2.py", design_rel, f"{REL}/sweep_ramp.py", f"{REL}/run_case.py",
                               "routes/gtu/platform/geom/bl_inflate.py", "routes/gtu/platform/geom/bl_build.py",
                               "routes/gtu/platform/geom/impeller.py", "routes/gtu/frame3/frame3_point_results.json"],
        "design": {"file": design_rel, "sha256": sha, "factors": design["factors"], "quality": d["quality"],
                   "combos": table},
        "facts": facts(),
        "success_criteria": criteria_doc(),
        "local_mini_check": MINI_CHECK,
        "outputs_per_job": ("$GTU_OUT: env.txt, pack.out, pack_summary.json, mesh.log, mesh/ (mesh_info.json с md5, "
                            "bl_report, JSON сетки), <расчёт>.out; <расчёт>/: fact_record.json (критерии, поле, отпечатки "
                            "истории), sweep_summary.json, strategy.json, <NN_шаг[_hK]>/ (history_*.csv, su2_*.log, "
                            "case_*.cfg, run_summary.json); final_restart.dat — только у повтора 1 с выполненными "
                            "критериями (кроме повтора)"),
        "merge": {"where": "сессия с ключами после run: routes/gtu/platform/aws/runs/<run_id>/<задача>/",
                  "collect_note": "рестарты (*.dat) для сводки не нужны: поле проверено на машине (fact_record.json)",
                  "commands": [f"python3 {REL}/factorial_su2.py merge --in routes/gtu/platform/aws/runs/<run_id> "
                               f"--design {design_rel} --out <scratchpad>/su2_factorial_v2_<run_id>.json --run-id <run_id>"],
                  "to_branch": ["routes/gtu/platform/aws/ledger.jsonl"],
                  "then": ("лучшее сочетание по колесу (combos_ranked, success обоих повторов) -> база этапа A: линии "
                           "частоты на medium со слоем; главные эффекты — в README узла и навык su2-turbo"),
                  "note": "числа перебора — проверка устойчивости постановки на coarse, в публикацию не идут"},
        "estimate": est,
    }


def mini_files(d: str, design_path: str = OUT_DESIGN) -> None:
    """Команды миниатюр: пакет 0 каждого колеса в контейнере (как RUN_CONTAINER раннера), 3 итерации на шаг."""
    os.makedirs(d, exist_ok=True)
    design = json.load(open(design_path, encoding="utf-8"))
    sha = FS.design_sha(design_path)
    for p in design["packs"]:
        if p["part"]:
            continue
        mini = {"np": 2, "iter": 3, "time_limit": 3000}
        with open(os.path.join(d, f"cmd_pack{p['pack']}.sh"), "w", encoding="utf-8") as f:
            f.write(command(p, sha, f"{REL}/{os.path.basename(design_path)}", mini) + "\n")
    print("миниатюры:", d)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-plan", action="store_true")
    ap.add_argument("--mini", default=None, metavar="DIR")
    a = ap.parse_args(argv)
    if a.mini:
        mini_files(a.mini)
        return 0
    doc = build()
    with open(OUT_JOBS, "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, indent=1)
    if not a.no_plan:
        doc["plan_check"] = M.plan_check(OUT_JOBS)
        with open(OUT_JOBS, "w", encoding="utf-8") as f:
            json.dump(doc, f, ensure_ascii=False, indent=1)
    e = doc["estimate"]
    q = doc["design"]["quality"]
    print(f"{os.path.basename(OUT_JOBS)}: задач {len(doc['jobs'])}, расчётов {e['runs']}, машино-часов "
          f"{e['machine_hours_expected']}, ожидается {e['usd']['total_expected']} долл., верхняя граница "
          f"{e['upper_bound_usd']} долл., стена ~{e['wall_clock_h_expected_quota6']} ч при 6 машинах"
          + (f"; plan: код {doc['plan_check']['exit_code']}" if "plan_check" in doc else ""))
    print(f"  план: OA(36) пары сбалансированы {q['oa']['all_pairs_balanced']}, корр. главных эффектов "
          f"{q['oa']['max_abs_corr_between_main_effect_columns']}; все 48 — {q['all']['max_abs_corr_between_main_effect_columns']}, "
          f"D-эфф. {q['all']['main_effects_D_efficiency']}; модель с взаимодействиями: ранг "
          f"{q['all']['interaction_model_rank']} из {q['all']['interaction_model_params']}")
    for p in e["per_pack"]:
        print(f"  {p['job']}: узлов {p['nodes']}, расчёт ~{p['run_min_expected']} мин, машина ~{p['machine_min_expected']} "
              f"мин, сторож {p['max_min']} мин")
    return 0 if doc.get("plan_check", {}).get("exit_code", 0) == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
