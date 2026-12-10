#!/usr/bin/env python3
"""Задачи AWS перебора сквозных концепций «топливо -> вал» (MAP-Elites, process_elites.py) -> jobs_process.json:
острова по машинам, слияние с контролем полноты, смета, проверка командой раннера plan (код 0).

Профиль (решения владельца 14-15.11.2026: всё тяжёлое - на AWS, все CPU-мощности во всех регионах, потолок 2000 долл.;
KV-3 - не меньше 1-2 млн концепций, KV-1 и KV-6 - сотни тысяч):
  * машин M = 12 - одна волна под фактические квоты спота (us-east-1 384 vCPU и us-west-2 384 vCPU = 12 × c7a.16xlarge;
    us-east-2 - 5 vCPU, заявки до 1536 на рассмотрении - README раннера, проверка сессии с ключами 15.11.2026);
  * каждая машина - по одному острову каждой точки (часть j = остров j): KV-3, затем KV-1, затем KV-6; остров считает
    пакеты потомков пулом на все ядра ($NPROC); число островов и оценок острова - вход прогона (флаги ниже);
  * части - единственное деление: остров i -> часть i mod M (evo/core/islands.islands_of_part).
Слияние и сводка - блок "merge" файла (раннер его не читает) - в сессии с ключами после run: результаты раннер кладёт в
routes/gtu/platform/aws/runs/<run_id>/<задача>/.

Смета: время ЦП на концепцию - мини-прогон KV-3 и пробы KV-1, KV-6 (process_results.json -> runs.*.cpu_s_per_eval.all;
время ЦП процессов пула на общем контейнере под нагрузкой соседних задач) × запас SAFETY; КПД пула (барьер пакета) EFF_POOL;
подготовка машины SETUP_MIN; цены спота - замер сессии с ключами 15.11.2026 (README раннера). AWS не вызывается.

  python3 make_jobs_process.py                          # jobs_process.json + plan (код 0)
  python3 make_jobs_process.py --machines 12 --evals-kv3 400000 --evals-kv1 100000 --evals-kv6 100000

v2 (03-04.12.2026, README «v2 (03.12.2026)», раздел «Ревью 04.12.2026» и «Задания AWS v2»): все размеры KV-1 ... KV-7 × профили
full / simple / simple_plus -> jobs_process_v2_<профиль>.json. Число частей - вход (--parts, 10-50; часть j = остров j каждой
точки). Объём оценок на точку - как в прошлых прогонах (V2_EVALS); время ЦП на оценку - замер этой же командой (--probe-n
геномов Соболя на точку и профиль, среднее по оценкам, дошедшим до блоков: дешёвые отказы совместимости не учитываются - оценка
сверху). Смета - цены спота c7a.16xlarge 0,75-1,40 долл./ч (PRICE_V2); AWS не вызывается (runner.py plan - без AWS).

  python3 make_jobs_process.py --v2 --parts 24                                  # три файла + смета; plan раннера
  python3 make_jobs_process.py --v2 --parts 24 --profiles simple --no-runner-plan --plan

v2.1 (04.12.2026, README «v2.1», «v2.2», «Проверка 04.12.2026»): то же деление и объём оценок, что у v2, на коде с каталогом
материалов и продувкой (переключатели PE.v21_switches 27 и PE.v22_switches 7 - все включены; иначе отказ) ->
jobs_process_v21_<профиль>.json. Отличия от v2: имена задач process-v21-*, сводки process_aws_v21_*; первая строка задачи сверяет
отпечаток пространства (process_space.space_hash, профиль задания) с записанным в файле и выходит с кодом 3 при несовпадении -
раннер клонирует голову ветки, и без этой проверки задание v2.1 на ветке без кода v2.1 молча посчитало бы v2. В файл пишется блок
code (переключатели и отпечатки по профилям); plan_check хранит итоговые строки раннера (волны, прогноз пакета).

  python3 make_jobs_process.py --v21 --parts 24 --plan                          # три файла + смета; plan раннера

v2.3 (04.12.2026, README «v2.3»: кривая ресурса «минимальная ×2», ветка монокристалла - профиль «sc», отпечаток с переключателями):
то же деление и объём оценок, что у v2.1, на точках действующей раскладки линейки (lineup_kvs: в 0412 - KV-1, 2, 3, 5, 6, 7, номера
KV-4 нет); профиль «sc» - на точках ветки «с запасом» KVS-1…KVS-5 (blocks/_track.SC_POINTS) по 9,6 млн (--sc-kv - другие точки по
решению владельца). Отпечаток пространства (process_space.space_hash) теперь включает переключатели
модели (process_space.switch_state: реестры v2-правил, v2.1, v2.2, v2.3, флаги V2_* модулей оценки, названные постоянные, раскладку
линейки и точки) - задания v2.1 на коде v2.3 выходят с кодом 3 (пересобрать как v2.3). -> jobs_process_v23_<профиль>.json.

  python3 make_jobs_process.py --v23 --parts 24 --plan                          # четыре файла + смета; plan раннера

Лейн КПД KV-3 (06.12.2026, README «Лейн КПД KV-3»): только KV-3, профиль simple_k1 (класс K - одна охлаждаемая ступень), цель
«КПД на клеммах» и TRL не ниже 5 (переменные GTU_PROCESS_OBJECTIVE=eff, GTU_PROCESS_MIN_TRL=5 - экспорт до строки проверки
отпечатка) -> jobs_process_v23e_simple_k1.json; отпечаток задания сверяется двумя способами (атрибуты и новый процесс с переменными).

  python3 make_jobs_process.py --eff --parts 24 --plan                          # один файл + смета; plan раннера
"""
import argparse
import json
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
RUNNER = os.path.join(REPO, "routes", "gtu", "platform", "aws", "runner.py")
REL = "routes/gtu/process"
RESULTS = os.path.join(HERE, "process_results.json")
OUT = os.path.join(HERE, "jobs_process.json")
BRANCH = "claude/lucid-allen-yvps5d"        # ветка, куда потоки трека сводят черновики; код process/ должен быть в ней до run
PIP = ["cantera==3.2.0", "scipy==1.18.1", "numpy==2.5.3"]      # как задачи воронки: скремблирование Соболя зависит от версии scipy
VCPU = 64
SETUP_MIN = 6.0         # подготовка машины: smoke 14.11.2026 - 61 с без пакетов; + uv, Python 3.12, пакеты, клон (оценка, как у воронки 5) + импорт
UPLOAD_MIN = 1.0        # оценка
SAFETY = 1.5            # запас к времени ЦП мини-прогона (оно уже завышено: общий контейнер, нагрузка 6-10 на 4 ядрах) - оценка
EFF_POOL = 0.80         # доля полезной загрузки ядер пулом с барьером пакета (разброс времени концепции 0,2-100 мс) - оценка
BATCH = 1024            # потомков в пакете острова на машине (16 на ядро)
REGIONS = "us-east-1,us-east-2,us-west-2"
QUOTAS = "us-east-1=384,us-east-2=5,us-west-2=384"
ZONES = "us-east-1c=0.703,us-east-1b=0.747,us-east-1d=0.879,us-east-2b=0.601,us-east-2a=0.606,us-west-2a=0.866,us-west-2d=0.952"
PRICE = dict(expected=0.80, upper=0.952 * 1.2,
             basis="спот c7a.16xlarge (замер сессии с ключами 15.11.2026 10:45 UTC, README раннера): us-east-1c 0,703, 1b 0,747, 1d 0,879; "
                   "us-west-2a 0,866, 2d 0,952; us-east-2b 0,601 (квота 5 vCPU); ожидаемая - 0,80 (6 машин us-east-1 по 0,70-0,75 и 6 - "
                   "us-west-2 по 0,87-0,95); верхняя - MaxPrice раннера: максимум по зонам × 1,2")
EBS_GB, EBS_USD_GB_MONTH, IPV4_USD_H = 30, 0.08, 0.005           # ставки раннера (допущения кода)
S3_USD_GB_MONTH, XFER_USD_GB = 0.023, 0.02                        # допущения; межрегиональная передача - справочник раннера (предварительно)
PROFILE = dict(machines=12, evals={"KV-3": 400000, "KV-1": 100000, "KV-6": 100000}, init_frac=0.3)


def measured(path=RESULTS):
    """время ЦП на концепцию (с) по точкам и байт части на остров - из мини-прогона и проб"""
    d = json.load(open(path, encoding="utf-8"))
    t = {kv: r["cpu_s_per_eval"]["all"] for kv, r in d["runs"].items()}
    fs = {kv: r["feasible_share"] for kv, r in d["runs"].items()}
    b = {kv: r.get("part_bytes_per_island") for kv, r in d["runs"].items()}
    return t, fs, b, d


def build(machines, evals, init_frac, profile=""):
    for kv, n in evals.items():
        if n < 1000:
            raise ValueError(f"{kv}: оценок острова {n} - мало для MAP-Elites")
    if not 10 <= machines <= 50:
        raise ValueError(f"частей (машин) {machines}: нужно 10-50 (каждая точка делится на столько частей)")
    t, fs, bpi, _ = measured()
    comp_min = sum(evals[kv] * t[kv] * SAFETY / (VCPU * EFF_POOL) / 60 for kv in evals)
    max_min = max(30, int(math.ceil(SETUP_MIN + 2 * comp_min + 10)))
    jobs = []
    tag = f"-{profile.replace('_', '-')}" if profile else ""
    env = f"export GTU_PROCESS_PROFILE={profile}" if profile else None
    for j in range(machines):
        lines = ["rc=0"] + ([env] if env else [])
        for kv, n in evals.items():
            lines.append(f"python {REL}/process_elites.py part --kv {kv} --n-islands {machines} --n-parts {machines} --part {j} "
                         f"--evals {n} --init-frac {init_frac} --batch {BATCH} --workers \"$NPROC\" --out \"$GTU_OUT\" || rc=$?")
        lines += ["ls -l \"$GTU_OUT\" > \"$GTU_OUT/_parts_list.txt\"", "exit $rc"]
        jobs.append(dict(name=f"process{tag}-m{j:02d}", command="\n".join(lines), max_min=max_min))
    merge = []
    pre = f"GTU_PROCESS_PROFILE={profile} " if profile else ""
    sfx = f"_{profile}" if profile else ""
    for kv, n in evals.items():
        merge.append(f"{pre}python3 {REL}/process_elites.py merge --kv {kv} --n-islands {machines} --evals {n} --init-frac {init_frac} "
                     f"--batch {BATCH} --in routes/gtu/platform/aws/runs/<run_id> --out-json {REL}/process_aws{sfx}_{kv}.json "
                     f"--archive-out routes/gtu/platform/aws/runs/<run_id>/merged/process{sfx}_{kv}_archive.json.gz")
    return dict(jobs=jobs, merge=merge, max_min=max_min, comp_min=comp_min, t=t, fs=fs, bpi=bpi)


def estimate(machines, evals, B):
    n_tot = sum(evals.values()) * machines
    core_s = sum(evals[kv] * machines * B["t"][kv] * SAFETY for kv in evals)
    per_machine_min = B["comp_min"]
    machine_min = SETUP_MIN + per_machine_min + UPLOAD_MIN
    mh = machines * machine_min / 60
    ebs = EBS_GB * EBS_USD_GB_MONTH / 730
    part_mb = {kv: (B["bpi"].get(kv) or 5e6) / 1e6 for kv in evals}
    gb = machines * sum(part_mb.values()) / 1e3
    usd = dict(spot=round(mh * PRICE["expected"], 3), disk_ipv4=round(mh * (ebs + IPV4_USD_H), 4), s3_month=round(gb * S3_USD_GB_MONTH, 4),
               xfer=round(gb * XFER_USD_GB, 4))
    usd["total_expected"] = round(sum(usd.values()), 3)
    bound = machines * (PRICE["upper"] + ebs + IPV4_USD_H) * (B["max_min"] + 10) / 60
    return dict(concepts_total=n_tot, concepts_by_kv={kv: n * machines for kv, n in evals.items()},
                cpu_s_per_concept_measured=B["t"], feasible_share_measured=B["fs"], safety=SAFETY, pool_efficiency=EFF_POOL,
                core_hours=round(core_s / 3600, 2), machines=machines, vcpu_per_machine=VCPU, compute_min_per_machine=round(per_machine_min, 1),
                setup_min=SETUP_MIN, upload_min=UPLOAD_MIN, machine_min=round(machine_min, 1), machine_hours=round(mh, 2),
                watchdog_max_min=B["max_min"], parts_gb_gz=round(gb, 3), usd=usd, upper_bound_usd=round(bound, 2),
                upper_bound_rule="раннер: (MaxPrice + диск + IPv4) × (max_min + 10) / 60 на машину",
                price=PRICE, cap_2000_usd_ok=bound < 2000,
                note=("ожидаемо единицы долларов, а не десятки: концепция считается за десятки миллисекунд (быстрые модели уровня облика); "
                      "при той же цене N можно поднять в разы (флаги --evals-*), верхняя граница растёт линейно со сторожем"))


def plan_check(path, outdir, extra=(), summary=False):
    """runner.py plan (AWS не вызывается). summary=True (v2.1): кроме первых строк - все итоговые строки раннера ([план], [очередь])
    и прогноз пакета числом (forecast_usd); по умолчанию - первые 40 строк, как раньше"""
    cmd = [sys.executable, RUNNER, "plan", path, "--branch", BRANCH, "--assume-price", str(PRICE["expected"]), "--regions", REGIONS,
           "--assume-zone-prices", ZONES, "--vcpu-quota-per-region", QUOTAS, "--out", outdir, *extra]
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=REPO)
    out = r.stdout + r.stderr
    keep = [ln for ln in out.splitlines() if re.match(r"^\[(задача|план|зоны|очередь|бюджет|регион|квоты|квота)\]", ln.strip())]
    shown = " ".join(x if " " not in x else f"'{x}'" for x in cmd[2:]).replace(path, os.path.relpath(path, REPO)).replace(outdir, "<папка>")
    res = dict(command="python3 routes/gtu/platform/aws/runner.py " + shown, exit_code=r.returncode,
               lines=keep[:40] or out.splitlines()[-15:])
    if summary:
        head = keep[:9]
        tail = [ln for ln in keep[9:] if re.match(r"^\[(план|очередь)\]", ln.strip())]
        res["lines"] = (head + tail) or out.splitlines()[-15:]
        m = [re.search(r"прогноз пакета ([0-9.]+) долл", ln) for ln in keep]
        m = [x for x in m if x]
        res["forecast_usd"] = float(m[-1].group(1)) if m else None
        res["forecast_rule"] = ("прогноз раннера: каждая машина до сторожа (max_min) по MaxPrice - верхняя оценка, как у бюджетного "
                                "предохранителя; ожидаемая - estimate.usd")
    return res


# =========================================================================== v2: KV-1 ... KV-7 × профили
V2_KV = ("KV-3", "KV-1", "KV-6", "KV-2", "KV-4", "KV-5", "KV-7")      # порядок на машине: главные точки первыми
V2_PROFILES = {"full": "", "simple": "simple", "simple_plus": "simple_plus", "sc": "sc"}     # v2.3: «sc» - ветка монокристалла
_V2_SIDE_FULL, _V2_SIDE_SIMPLE = 14_400_000, 9_600_000
V2_EVALS = {
    "full": {kv: (48_000_000 if kv == "KV-3" else _V2_SIDE_FULL) for kv in V2_KV},
    "simple": {kv: (24_000_000 if kv == "KV-3" else _V2_SIDE_SIMPLE) for kv in V2_KV},
    "simple_plus": {kv: (24_000_000 if kv == "KV-3" else _V2_SIDE_SIMPLE) for kv in V2_KV},
}
V2_EVALS_BASIS = (
    "как в прошлых прогонах AWS (сводки process_aws*_KV-*.json, поле evals): всё пространство - KV-3 48 млн (jobs_process_x10), "
    "KV-1 и KV-6 - по 14,4 млн; simple и simple_plus - KV-3 24 млн, KV-1 и KV-6 - по 9,6 млн (jobs_process_simple*). KV-2, KV-4, "
    "KV-5, KV-7 - по аналогии с KV-1 и KV-6: то же пространство генов и та же сетка ниш (размер точки в геном не входит), "
    "поэтому насыщение архива ожидается за то же число оценок; KV-3 - вдвое-втрое больше по решению владельца 14-15.11.2026 "
    "(главная точка). Точки KV-2, 4, 5, 7 - blocks/_track.KV_EXTRA (генераторное исполнение с наибольшим расходом в линейке); "
    "у KV-7 (SGT-500) размеры пакета - предварительные (паспорт без них), итог KV-7 - «предварительно»")
PRICE_V2 = dict(low=0.75, expected=0.80, upper=1.40,
                basis="спот c7a.16xlarge: полоса задания 0,75-1,40 долл./ч; ожидаемая 0,80 - замер сессии с ключами 15.11.2026 "
                      "(README раннера; us-east-1 0,70-0,88, us-west-2 0,87-0,95); верхняя 1,40 - выше MaxPrice раннера (0,952 × 1,2)")


def probe_cpu_v2(profile, kvs=V2_KV, n=120, seed=None):
    """время ЦП на оценку (с) - замер на n геномах Соболя точки (process_space.genomes) этим кодом и профилем: среднее по
    оценкам, дошедшим до блоков (совместимость отсекает за доли мс - в островах MAP-Elites потомки ближе к допустимым, поэтому
    дешёвые отказы не учитываются: оценка сверху). Возврат {kv: dict(cpu_s, cpu_s_all, n_blocks, n, feasible)}"""
    import time
    import process_space as PS
    import process_eval as PE
    old = PS.PROFILE
    PS.PROFILE = profile
    out = {}
    try:
        for kv in kvs:
            X = PS.genomes(0, n, kv, seed=PS.SEED if seed is None else seed)
            tb, ta, nb, nf = 0.0, 0.0, 0, 0
            for i, x in enumerate(X):
                t0 = time.process_time()
                r = PE.evaluate(x, kv, uid=f"probe:{kv}:{i}")
                dt = time.process_time() - t0
                ta += dt
                if r.get("stage") != "совместимость":
                    tb += dt
                    nb += 1
                nf += bool(r.get("feasible"))
            out[kv] = dict(cpu_s=round(tb / max(nb, 1), 5), cpu_s_all=round(ta / n, 5), n_blocks=nb, n=n, feasible=nf)
    finally:
        PS.PROFILE = old
    return out


def guard_line(space_hash):
    """v2.1: первая строка задачи - отпечаток пространства кода ветки (с профилем задания) должен совпасть с записанным в файле,
    иначе выход с кодом 3 до счёта (раннер клонирует голову ветки: другой код - другие числа под тем же именем)"""
    return (f"python -c \"import sys; sys.path.insert(0, '{REL}'); import process_space as PS; h = PS.space_hash(); "
            f"print('[process] space_hash', h, 'ожидается {space_hash}'); sys.exit(0 if h == '{space_hash}' else 3)\" || "
            f"{{ echo '[process] отпечаток пространства ветки не совпал с заданием - пересобрать задания make_jobs_process.py'; exit 3; }}")


def build_v2(parts, prof_key, evals_total, tcpu, init_frac, gen="v2", space_hash=None, profile=None, env_extra=None):
    """задачи v2: машина j - остров j каждой точки (часть j из parts), точки - по очереди V2_KV. gen - метка поколения в именах
    задач и сводок ("v2", "v21"); space_hash - строка проверки отпечатка (guard_line) в начале задачи (v2.1); без него - как v2.
    profile - профиль process_space (по умолчанию V2_PROFILES[prof_key]); env_extra - дополнительные переменные окружения задачи и
    слияния ({имя: значение}, лейн КПД: GTU_PROCESS_OBJECTIVE, GTU_PROCESS_MIN_TRL) - экспорт до строки проверки отпечатка; без них
    задачи и команды слияния - прежние"""
    if not 10 <= parts <= 50:
        raise ValueError(f"частей {parts}: нужно 10-50 (решение владельца 22.09.2026 - не меньше 10, большой прогон до 50)")
    profile = V2_PROFILES[prof_key] if profile is None else profile
    env_extra = dict(env_extra or {})
    per_isl = {kv: int(math.ceil(evals_total[kv] / parts)) for kv in evals_total}
    for kv, n in per_isl.items():
        if n < 1000:
            raise ValueError(f"{kv}: оценок острова {n} - мало для MAP-Elites")
    comp_min = sum(per_isl[kv] * tcpu[kv] * SAFETY / (VCPU * EFF_POOL) / 60 for kv in per_isl)
    max_min = max(30, int(math.ceil(SETUP_MIN + 2 * comp_min + 10)))
    env = f"export GTU_PROCESS_PROFILE={profile}" if profile else "export GTU_PROCESS_PROFILE="
    env_x = [f"export {k}={v}" for k, v in env_extra.items()]
    jobs = []
    for j in range(parts):
        lines = ["rc=0", env] + env_x + ([guard_line(space_hash)] if space_hash else [])
        for kv in evals_total:
            lines.append(f"python {REL}/process_elites.py part --kv {kv} --n-islands {parts} --n-parts {parts} --part {j} "
                         f"--evals {per_isl[kv]} --init-frac {init_frac} --batch {BATCH} --workers \"$NPROC\" --out \"$GTU_OUT\" || rc=$?")
        lines += ["ls -l \"$GTU_OUT\" > \"$GTU_OUT/_parts_list.txt\"", "exit $rc"]
        jobs.append(dict(name=f"process-{gen}-{prof_key.replace('_', '-')}-m{j:02d}", command="\n".join(lines), max_min=max_min))
    pre = (f"GTU_PROCESS_PROFILE={profile} " if profile else "GTU_PROCESS_PROFILE= ") + "".join(f"{k}={v} " for k, v in env_extra.items())
    merge = [f"{pre}python3 {REL}/process_elites.py merge --kv {kv} --n-islands {parts} --evals {per_isl[kv]} --init-frac {init_frac} "
             f"--batch {BATCH} --in routes/gtu/platform/aws/runs/<run_id> --out-json {REL}/process_aws_{gen}_{prof_key}_{kv}.json "
             f"--archive-out routes/gtu/platform/aws/runs/<run_id>/merged/process_{gen}_{prof_key}_{kv}_archive.json.gz"
             for kv in evals_total]
    return dict(jobs=jobs, merge=merge, max_min=max_min, comp_min=comp_min, per_island=per_isl)


def estimate_v2(parts, evals_total, tcpu, B):
    core_s = sum(evals_total[kv] * tcpu[kv] * SAFETY for kv in evals_total)
    machine_min = SETUP_MIN + B["comp_min"] + UPLOAD_MIN
    mh = parts * machine_min / 60
    ebs = EBS_GB * EBS_USD_GB_MONTH / 730
    per_h = ebs + IPV4_USD_H
    usd = dict(low=round(mh * (PRICE_V2["low"] + per_h), 2), expected=round(mh * (PRICE_V2["expected"] + per_h), 2),
               upper=round(mh * (PRICE_V2["upper"] + per_h), 2))
    bound = parts * (PRICE_V2["upper"] + per_h) * (B["max_min"] + 10) / 60
    return dict(tasks=parts, concepts_total=sum(evals_total.values()), concepts_by_kv=dict(evals_total), evals_per_island=B["per_island"],
                cpu_s_per_concept=tcpu, safety=SAFETY, pool_efficiency=EFF_POOL, core_hours=round(core_s / 3600, 1),
                compute_min_per_machine=round(B["comp_min"], 1), setup_min=SETUP_MIN, upload_min=UPLOAD_MIN,
                machine_min=round(machine_min, 1), machine_hours=round(mh, 2), watchdog_max_min=B["max_min"], usd=usd,
                upper_bound_watchdog_usd=round(bound, 2),
                upper_bound_rule="все машины до сторожа: parts × (1,40 + диск + IPv4) × (max_min + 10) / 60", price=PRICE_V2,
                cap_2000_usd_ok=bound < 2000)


# =========================================================================== v2.1: каталог материалов, ротор и продувка
V21_EVALS = {pk: dict(ev) for pk, ev in V2_EVALS.items()}
V21_EVALS_BASIS = (
    "как у заданий v2 (jobs_process_v2_*.json, прогон simple и simple_plus 20261204T043457Z-0f12) - для прямого сравнения «v2 -> v2.1» "
    "по точкам и профилям на том же числе оценок. Сетка ниш v2.1 больше (ось «изготовление» - 6 вариантов вместо 5 из-за семьи "
    "«ТК-практика», ген tc; N_CELLS 27 648 вместо 23 040), гены cwlast и nmat добавлены: насыщение архива за то же число оценок не "
    "проверено - смотреть history сводок; при недосчёте - эпоха 2 с --parents. Основание v2: " + V2_EVALS_BASIS)


# v2.3: профиль sc (ветка «с запасом», решение владельца 04.12.2026) - на точках ветки KVS-1…KVS-5 (blocks/_track.SC_POINTS: Taurus 65,
# Taurus 70, SGT-400 13 и 15 МВт, Titan 130 - генераторное исполнение), не на точках простой линейки: те члены ветки не содержат
# (раскладка 14.11 - только Taurus 70, SGT-400 13 МВт, Titan 130 как KV-4/5/6; раскладка 04.12 - ни одного). Другие точки - --sc-kv
# (считать ли sc на точках простой линейки - решение владельца)
V23_SC_KV = ("KVS-1", "KVS-2", "KVS-3", "KVS-4", "KVS-5")
# таблица объёмов по точкам (до отбора по раскладке линейки); в задания v2.3 идут только точки действующей раскладки - v23_evals
V23_EVALS = dict(V21_EVALS, sc={kv: _V2_SIDE_SIMPLE for kv in V23_SC_KV})
V23_EVALS_BASIS = (
    "как у заданий v2.1 (для прямого сравнения «v2.1 -> v2.3» по точкам и профилям на том же числе оценок); точки простой линейки - "
    "V2_KV в действующей раскладке (funnel_space.LINEUP, lineup_kvs: в 0412 номера KV-4 нет - Taurus 70 в ветке «с запасом», точка "
    "KVS-2; в 1411 - все семь); профиль sc (ветка монокристалла, решение владельца 04.12.2026) - точки ветки KVS-1…KVS-5 по 9,6 млн, "
    "как боковые точки simple_plus: то же пространство генов, суженное до осевой турбины класса K с колесом K418 - насыщение архива "
    "не меньше, чем у simple_plus (оценка). Основание v2.1: " + V21_EVALS_BASIS)
GUARDED_GENS = ("v21", "v23")       # поколения со строкой проверки отпечатка и блоком code


def lineup_kvs(kvs=V2_KV):
    """точки kvs, которые есть в действующей раскладке линейки (funnel_space.LINEUP): точки воронки funnel_space.KV и точки процесса
    blocks/_track.KV_EXTRA_BY[раскладка], порядок kvs. Финальная проверка 04.12.2026: в раскладке 0412 номера KV-4 нет, а таблица
    объёмов v2.1 его содержит - сборка --v23 падала на замере времени ЦП (funnel_space.LineupError). Раскладка 1411 - все семь точек
    V2_KV (прежний набор)"""
    import process_space as PS
    fs = PS.T.FS()
    have = set(fs.KV) | set(PS.T.KV_EXTRA_BY[getattr(fs, "LINEUP", "1411")])
    return tuple(kv for kv in kvs if kv in have)


def v23_evals(pk, sc_kv=None):
    """точки и объёмы оценок профиля pk заданий v2.3: full / simple / simple_plus - точки V23_EVALS в действующей раскладке
    (lineup_kvs); sc - точки ветки KVS-1…KVS-5 или sc_kv («KV-n,KVS-m»: по решению владельца; KV-3 - 24 млн, прочие - 9,6 млн).
    Точка вне раскладки и вне ветки в sc_kv - отказ с понятной причиной до замера"""
    if pk == "sc" and sc_kv:
        import process_space as PS
        want = [kv.strip() for kv in sc_kv.split(",") if kv.strip()]
        ok = set(lineup_kvs()) | set(PS.T.SC_POINTS)
        bad = [kv for kv in want if kv not in ok]
        if bad:
            raise SystemExit(f"--sc-kv: точек {bad} нет в раскладке {getattr(PS.T.FS(), 'LINEUP', '1411')} и в ветке KVS "
                             f"(есть: {', '.join(sorted(ok))})")
        return {kv: (24_000_000 if kv == "KV-3" else _V2_SIDE_SIMPLE) for kv in want}
    ev = V23_EVALS[pk]
    if pk == "sc":
        return dict(ev)
    keep = lineup_kvs(tuple(ev))
    return {kv: ev[kv] for kv in keep}


def code_state_v21():
    """переключатели кода на момент сборки заданий (v2-правила, v2.1, v2.2, v2.3) и отпечатки пространства по профилям: в файл
    задания (блок code); задания v2.1 и v2.3 собираются только при всех включённых переключателях - так их считает раннер
    (значения по умолчанию)"""
    import process_eval as PE
    import process_space as PS

    def val(obj, key):
        return bool(obj[key] if isinstance(obj, dict) else getattr(obj, key))
    v21 = {k: val(d, key) for k, (d, key) in PE.v21_switches().items()}
    v22 = {k: val(d, key) for k, (d, key) in PE.v22_switches().items()}
    v23 = {k: val(d, key) for k, (d, key) in PE.v23_switches().items()}
    v2r = {k: val(d, key) for k, (d, key) in PE.v2_rule_switches().items()}
    mm2 = {k: bool(v) for k, v in PE.MM.V2_FIXES.items()}
    old, hashes = PS.PROFILE, {}
    try:
        for pk, prof in V2_PROFILES.items():
            PS.PROFILE = prof
            hashes[pk] = PS.space_hash()
    finally:
        PS.PROFILE = old
    off = sorted([k for k, v in {**v21, **v22, **v23, **v2r}.items() if not v] + [f"mm_v2_{k}" for k, v in mm2.items() if not v])
    return dict(space_hash=hashes, n_cells=PS.N_CELLS, desc_bins=list(PS.DESC_BINS), D=PS.D, v21=v21, v22=v22, v23=v23, v2_rules=v2r,
                mm_v2_fixes=mm2, switches_off=off,
                rule=("отпечаток - process_space.space_hash() с профилем задания: гены, окна, семьи, сетка, таблицы материалов и "
                      "пределов (make_model.model_hash), списки сплавов, V21_MAT процесса, ключ ротора v2.2 и (v2.3) все переключатели "
                      "модели - process_space.switch_state: v2-правила, v2.1 (с mass_model.V21_FIXES), v2.2, v2.3, mass_model.V2_FIXES, "
                      "декодирование, постоянные кривой ×2 и монокристалла; первая строка каждой задачи сверяет его с кодом ветки "
                      "(при сборке все переключатели включены)"))


def main_v2(a, gen="v2"):
    """задания v2 (gen="v2") или v2.1 (gen="v21": проверка переключателей, строка проверки отпечатка, блок code, итог раннера)"""
    import process_space as PS
    profs = [p.strip() for p in a.profiles.split(",") if p.strip()]
    bad = [p for p in profs if p not in V2_PROFILES]
    if bad:
        raise SystemExit(f"--profiles: нет {bad} (есть: {', '.join(V2_PROFILES)})")
    if not 10 <= a.parts <= 50:
        raise SystemExit(f"--parts {a.parts}: нужно 10-50")
    v21 = gen in GUARDED_GENS           # v2.1 и v2.3: проверка переключателей, строка проверки отпечатка, блок code
    code = code_state_v21() if v21 else None
    if v21 and code["switches_off"]:
        raise SystemExit(f"--{gen}: выключены переключатели {code['switches_off']} - раннер считает с включёнными (значения по умолчанию)")
    tot = dict(tasks=0, machine_hours=0.0, usd_low=0.0, usd_expected=0.0, usd_upper=0.0, upper_bound_watchdog_usd=0.0, concepts=0,
               runner_forecast_usd=0.0)
    rc = 0
    for pk in profs:
        if gen == "v23":            # точки действующей раскладки линейки; sc - ветка KVS или --sc-kv по решению владельца
            evals = v23_evals(pk, getattr(a, "sc_kv", None))
        else:
            evals = dict({"v21": V21_EVALS}.get(gen, V2_EVALS)[pk])
        tm = probe_cpu_v2(V2_PROFILES[pk], tuple(evals), n=a.probe_n)
        tcpu = {kv: tm[kv]["cpu_s"] for kv in evals}
        B = build_v2(a.parts, pk, evals, tcpu, a.init_frac, gen=gen, space_hash=(code["space_hash"][pk] if v21 else None))
        est = estimate_v2(a.parts, evals, tcpu, B)
        est["probe"] = dict(n_per_kv=a.probe_n, results=tm, rule=probe_cpu_v2.__doc__.split("\n")[0], code_space_D=PS.D)
        out = os.path.join(HERE, f"jobs_process_{gen}_{pk}.json")
        if gen == "v23":
            comment = ("Перебор процесса v2.3 (README процесса «v2.3 (04.12.2026)»: кривая ресурса «минимальная ×2» - решение владельца "
                       "04.12.2026, ветка монокристалла - профиль sc, отпечаток пространства со всеми переключателями; переключатели "
                       "PE.v21_switches, v22_switches, v23_switches и v2-правила - все включены): "
                       f"профиль {pk}, точки {', '.join(evals)}; машина j - остров j каждой точки (часть j из {a.parts}). Первая строка "
                       "задачи сверяет отпечаток пространства кода ветки с code.space_hash и выходит с кодом 3 при несовпадении. Код v2.3 "
                       f"должен быть в ветке {BRANCH} до run. Раннер берёт defaults и jobs; merge, estimate, plan_check, code - для сессии "
                       "с ключами. Сгенерировано make_jobs_process.py --v23; правки - в нём.")
        elif v21:
            comment = ("Перебор процесса v2.1 (README процесса «v2.1 (04.12.2026)», «v2.2 (04.12.2026)», «Проверка 04.12.2026»: каталог "
                       "материалов, стык ротора и продувка полостей - переключатели PE.v21_switches 27 и PE.v22_switches 7, все включены): "
                       f"профиль {pk}, точки {', '.join(evals)}; машина j - остров j каждой точки (часть j из {a.parts}). Первая строка "
                       "задачи сверяет отпечаток пространства кода ветки с code.space_hash и выходит с кодом 3 при несовпадении. Код v2.1 "
                       f"должен быть в ветке {BRANCH} до run. Раннер берёт defaults и jobs; merge, estimate, plan_check, code - для сессии "
                       "с ключами. Сгенерировано make_jobs_process.py --v21; правки - в нём.")
        else:
            comment = ("Перебор процесса v2 (README «v2 (03.12.2026)»: исправления модели, решения владельца 03.12.2026, ревью 04.12.2026): "
                       f"профиль {pk}, точки {', '.join(evals)}; машина j - остров j каждой точки (часть j из {a.parts}). Раннер берёт "
                       f"defaults и jobs; merge, estimate, plan_check - для сессии с ключами. Код - ветка {BRANCH}. Сгенерировано "
                       "make_jobs_process.py --v2; правки - в нём.")
        doc = dict(
            _comment=comment,
            defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=EBS_GB, python="3.12", pip=PIP),
            jobs=B["jobs"],
            merge=dict(where="сессия с ключами после run: routes/gtu/platform/aws/runs/<run_id>/<задача>/; Python с теми же версиями пакетов "
                             "(pip install " + " ".join(PIP) + ")", commands=B["merge"],
                       checks="слияние откажет (код 2) без острова, при повторе острова, другом отпечатке конфигурации или недосчёте",
                       into_branch=f"в ветку - сводки {REL}/process_aws_{gen}_{pk}_KV-*.json; архивы *.json.gz - в runs/ и S3"),
            evals_basis={"v21": V21_EVALS_BASIS, "v23": V23_EVALS_BASIS}.get(gen, V2_EVALS_BASIS), estimate=est, profile=pk,
            run=dict(dryrun=f"python3 routes/gtu/platform/aws/runner.py run {os.path.relpath(out, REPO)} --branch {BRANCH} --regions {REGIONS}",
                     live=f"python3 routes/gtu/platform/aws/runner.py run {os.path.relpath(out, REPO)} --branch {BRANCH} --regions {REGIONS} --live",
                     note="живой запуск - по решению владельца (траты); раннер ставит машины в очередь под квоты регионов"))
        if v21:
            doc["code"] = dict(code, space_hash_job=code["space_hash"][pk])
        with open(out, "w", encoding="utf-8") as f:
            json.dump(doc, f, ensure_ascii=False, indent=1)
        if a.runner_plan:
            os.makedirs(a.plan_out, exist_ok=True)
            doc["plan_check"] = plan_check(out, a.plan_out, summary=v21)
            with open(out, "w", encoding="utf-8") as f:
                json.dump(doc, f, ensure_ascii=False, indent=1)
            rc |= doc["plan_check"]["exit_code"] != 0
            tot["runner_forecast_usd"] += doc["plan_check"].get("forecast_usd") or 0.0
        tot["tasks"] += a.parts
        tot["machine_hours"] += est["machine_hours"]
        tot["usd_low"] += est["usd"]["low"]
        tot["usd_expected"] += est["usd"]["expected"]
        tot["usd_upper"] += est["usd"]["upper"]
        tot["upper_bound_watchdog_usd"] += est["upper_bound_watchdog_usd"]
        tot["concepts"] += est["concepts_total"]
        fc = doc.get("plan_check", {}).get("forecast_usd")
        print(f"{os.path.relpath(out, REPO)}: задач {a.parts}, концепций {est['concepts_total']:,}".replace(",", " ") +
              f", машино-часов {est['machine_hours']}, долл.: {est['usd']['low']} / {est['usd']['expected']} / {est['usd']['upper']} "
              f"(0,75 / 0,80 / 1,40 долл./ч), до сторожа {est['upper_bound_watchdog_usd']}; сторож {B['max_min']} мин"
              + (f"; plan: код {doc['plan_check']['exit_code']}" if a.runner_plan else "")
              + (f", прогноз раннера {fc} долл." if fc is not None else ""))
        if a.plan:
            print("   время ЦП на оценку, с:", {kv: tcpu[kv] for kv in evals})
    print("итого: задач {tasks}, концепций {concepts:,}, машино-часов {mh:.2f}, долл. {lo:.2f} / {ex:.2f} / {up:.2f}, до сторожа {wb:.2f}".format(
        tasks=tot["tasks"], concepts=tot["concepts"], mh=tot["machine_hours"], lo=tot["usd_low"], ex=tot["usd_expected"],
        up=tot["usd_upper"], wb=tot["upper_bound_watchdog_usd"]).replace(",", " ")
        + (f", прогноз раннера {tot['runner_forecast_usd']:.2f}" if v21 and a.runner_plan else ""))
    return 1 if rc else 0



# =========================================================================== лейн КПД KV-3 (06.12.2026)
# «Сколько КПД на клеммах допускает модель v2.3 для простой литой машины KV-3»: профиль simple_k1 (simple, класс K - не больше одной
# охлаждаемой ступени, сплавы КНР K418/K438), цель отбора - КПД на клеммах (GTU_PROCESS_OBJECTIVE=eff), концепции с наименьшим TRL
# ниже 5 недопустимы (GTU_PROCESS_MIN_TRL=5). Только KV-3, 24 части × 1 млн (как KV-3 профиля simple в v2.3 - прямое сравнение
# с process_aws_v23_simple_KV-3.json). Переменные окружения входят в отпечаток пространства: задание на коде без флагов цели выходит
# с кодом 3 (строка проверки - после экспорта переменных)
EFF_GEN = "v23e"
EFF_PROF_KEY = "simple_k1"
EFF_ENV = {"GTU_PROCESS_OBJECTIVE": "eff", "GTU_PROCESS_MIN_TRL": "5"}
EFF_EVALS = {"KV-3": 24_000_000}
EFF_EVALS_BASIS = (
    "как KV-3 профиля simple заданий v2.3 (jobs_process_v23_simple.json: 24 млн, 1 млн на остров) - для прямого сравнения «цель КПД/т "
    "-> цель КПД на клеммах» на том же числе оценок; пространство уже (класс K2 исключён, TRL ниже 5 - отказ), насыщение архива - не "
    "хуже simple (оценка); смотреть history сводки")
# Лейн КПД с рекуператором (06.12.2026, README «Лейн КПД KV-3 с рекуператором»): профиль recup_k1 (simple_k1, только топологии с
# рекуператором фольгой; промохлаждение, повторный подогрев, подогрев топлива - выбор поиска), те же цель и TRL, только KV-3, 24 × 1 млн
RECUP_PROF_KEY = "recup_k1"
RECUP_EVALS_BASIS = (
    "как лейн КПД simple_k1 (jobs_process_v23e_simple_k1.json: 24 млн, 1 млн на остров) - прямое сравнение «без рекуператора -> с "
    "рекуператором» при той же цели, том же TRL и том же числе оценок; пространство шире по топологии (ПО, ПП, подогрев топлива, ε), "
    "но уже по нишам (только «Р…»: Р, Р+ПО, Р+ПП, Р+ПО+ПП - 4 топологии из 32): насыщение архива - не хуже simple_k1 (оценка); смотреть history сводки")
EFF_LANES = {
    EFF_PROF_KEY: dict(
        evals=EFF_EVALS, basis=EFF_EVALS_BASIS, title="Лейн КПД KV-3 (06.12.2026, README процесса «Лейн КПД KV-3»)",
        what="simple: литьё КНР или традиционное, K418/K438, класс K - одна охлаждаемая ступень",
        compare_with=f"{REL}/process_aws_v23_simple_KV-3.json (та же точка и число оценок, цель КПД/т)"),
    RECUP_PROF_KEY: dict(
        evals={"KV-3": 24_000_000}, basis=RECUP_EVALS_BASIS,
        title="Лейн КПД KV-3 с рекуператором (06.12.2026, README процесса «Лейн КПД KV-3 с рекуператором»)",
        what="simple_k1 и только топологии с рекуператором фольгой: литьё КНР или традиционное, K418/K438, класс K - одна охлаждаемая "
             "ступень, без SC и K2; промохлаждение, повторный подогрев и подогрев топлива - выбор поиска; без IBC и риформинга",
        compare_with=f"{REL}/process_aws_v23e_simple_k1_KV-3.json (лейн КПД без рекуператора: та же цель, TRL и число оценок)"),
}


class _ps_state:
    """временно профиль, цель и нижний TRL process_space (как в задаче с переменными окружения) - для отпечатка и замера ЦП"""

    def __init__(self, profile, objective="", min_trl=0):
        self.new = dict(PROFILE=profile, OBJECTIVE=objective, MIN_TRL=int(min_trl))

    def __enter__(self):
        import process_space as PS
        self.old = {k: getattr(PS, k) for k in self.new}
        for k, v in self.new.items():
            setattr(PS, k, v)
        return PS

    def __exit__(self, *exc):
        import process_space as PS
        for k, v in self.old.items():
            setattr(PS, k, v)
        return False


def eff_space_hash(env=None, profile=None):
    """отпечаток пространства задания лейна КПД двумя способами: атрибуты process_space в этом процессе и новый процесс Python с
    переменными окружения задачи (как строка проверки на машине). Расхождение - отказ сборки. profile - профиль лейна (по умолчанию
    simple_k1; recup_k1 - лейн с рекуператором)"""
    env = dict(EFF_ENV if env is None else env)
    profile = EFF_PROF_KEY if profile is None else profile
    with _ps_state(profile, env.get("GTU_PROCESS_OBJECTIVE", ""), int(env.get("GTU_PROCESS_MIN_TRL") or 0)) as PS:
        h_attr = PS.space_hash()
    penv = dict(os.environ, GTU_PROCESS_PROFILE=profile, PYTHONDONTWRITEBYTECODE="1", **env)
    r = subprocess.run([sys.executable, "-c", f"import sys; sys.path.insert(0, {HERE!r}); import process_space as PS; print(PS.space_hash())"],
                       capture_output=True, text=True, env=penv, cwd=REPO)
    h_proc = (r.stdout.strip().splitlines() or [""])[-1]
    if r.returncode != 0 or h_proc != h_attr:
        raise SystemExit(f"--eff: отпечаток в процессе {h_attr} != в новом процессе с переменными {h_proc!r} (код {r.returncode}): "
                         + r.stderr[-400:])
    return h_attr


def main_eff(a):
    """задания лейна КПД KV-3 -> jobs_process_v23e_<профиль>.json (по умолчанию simple_k1; --eff-profile recup_k1 - с рекуператором):
    24 части (--parts), только KV-3, цель «КПД на клеммах», TRL не ниже 5; строка проверки отпечатка, блок code, смета, runner.py plan
    (AWS не вызывается)"""
    import process_space as PS
    pk = getattr(a, "eff_profile", None) or EFF_PROF_KEY
    if pk not in EFF_LANES:
        raise SystemExit(f"--eff-profile {pk}: нет такого лейна (есть: {', '.join(EFF_LANES)})")
    lane = EFF_LANES[pk]
    if pk not in PS.PROFILES:
        raise SystemExit(f"--eff: в process_space нет профиля {pk}")
    if not 10 <= a.parts <= 50:
        raise SystemExit(f"--parts {a.parts}: нужно 10-50")
    code = code_state_v21()
    if code["switches_off"]:
        raise SystemExit(f"--eff: выключены переключатели {code['switches_off']} - раннер считает с включёнными (значения по умолчанию)")
    h = eff_space_hash(profile=pk)
    evals = dict(lane["evals"])
    with _ps_state(pk, EFF_ENV["GTU_PROCESS_OBJECTIVE"], int(EFF_ENV["GTU_PROCESS_MIN_TRL"])):
        tm = probe_cpu_v2(pk, tuple(evals), n=a.probe_n)
    tcpu = {kv: tm[kv]["cpu_s"] for kv in evals}
    B = build_v2(a.parts, pk, evals, tcpu, a.init_frac, gen=EFF_GEN, space_hash=h, profile=pk, env_extra=EFF_ENV)
    est = estimate_v2(a.parts, evals, tcpu, B)
    est["probe"] = dict(n_per_kv=a.probe_n, results=tm, rule=probe_cpu_v2.__doc__.split("\n")[0], code_space_D=PS.D)
    out = a.out or os.path.join(HERE, f"jobs_process_{EFF_GEN}_{pk}.json")
    env_s = " ".join(f"{k}={v}" for k, v in EFF_ENV.items())
    doc = dict(
        _comment=(f"{lane['title']}: перебор v2.3 с целью «КПД на клеммах» вместо «КПД на "
                  f"тонну» - профиль {pk} ({lane['what']}), "
                  f"{env_s} (TRL ниже 5 - отказ trl_min); только KV-3, машина j - остров j (часть j из {a.parts}). Первая строка задачи "
                  "после экспорта переменных сверяет отпечаток пространства кода ветки с code.space_hash_job и выходит с кодом 3 при "
                  f"несовпадении. Код лейна должен быть в ветке {BRANCH} до run. Раннер берёт defaults и jobs; merge, estimate, "
                  "plan_check, code - для сессии с ключами. Сгенерировано make_jobs_process.py --eff"
                  + (f" --eff-profile {pk}" if pk != EFF_PROF_KEY else "") + "; правки - в нём."),
        defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=EBS_GB, python="3.12", pip=PIP),
        jobs=B["jobs"],
        merge=dict(where="сессия с ключами после run: routes/gtu/platform/aws/runs/<run_id>/<задача>/; Python с теми же версиями пакетов "
                         "(pip install " + " ".join(PIP) + "); переменные окружения - те же, что у задач (в начале команды)",
                   commands=B["merge"],
                   checks="слияние откажет (код 2) без острова, при повторе острова, другом отпечатке конфигурации или недосчёте",
                   into_branch=f"в ветку - сводка {REL}/process_aws_{EFF_GEN}_{pk}_KV-3.json; архив *.json.gz - в runs/ и S3"),
        evals_basis=lane["basis"], estimate=est, profile=pk,
        objective=dict(env=dict(EFF_ENV), profile_rules=PS.PROFILES[pk],
                       rule=("fit сводки - КПД на клеммах, %; КПД на тонну - поле kpt; концепция с наименьшим TRL ниже 5 - отказ trl_min "
                             "(нарушение 0,05 на единицу TRL)"),
                       compare_with=lane["compare_with"]),
        run=dict(dryrun=f"python3 routes/gtu/platform/aws/runner.py run {os.path.relpath(out, REPO)} --branch {BRANCH} --regions {REGIONS}",
                 live=f"python3 routes/gtu/platform/aws/runner.py run {os.path.relpath(out, REPO)} --branch {BRANCH} --regions {REGIONS} --live",
                 note="живой запуск - по решению владельца (траты); раннер ставит машины в очередь под квоты регионов"),
        code=dict(code, space_hash_job=h, env_job=dict(GTU_PROCESS_PROFILE=pk, **EFF_ENV)))
    with open(out, "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, indent=1)
    rc = 0
    if a.runner_plan:
        os.makedirs(a.plan_out, exist_ok=True)
        doc["plan_check"] = plan_check(out, a.plan_out, summary=True)
        with open(out, "w", encoding="utf-8") as f:
            json.dump(doc, f, ensure_ascii=False, indent=1)
        rc = int(doc["plan_check"]["exit_code"] != 0)
    fc = doc.get("plan_check", {}).get("forecast_usd")
    print(f"{os.path.relpath(out, REPO)}: задач {a.parts}, концепций {est['concepts_total']:,}".replace(",", " ") +
          f", машино-часов {est['machine_hours']}, долл.: {est['usd']['low']} / {est['usd']['expected']} / {est['usd']['upper']} "
          f"(0,75 / 0,80 / 1,40 долл./ч), до сторожа {est['upper_bound_watchdog_usd']}; сторож {B['max_min']} мин; отпечаток {h}"
          + (f"; plan: код {doc['plan_check']['exit_code']}" if a.runner_plan else "")
          + (f", прогноз раннера {fc} долл." if fc is not None else ""))
    if a.plan:
        print("   время ЦП на оценку, с:", tcpu)
    return rc


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--machines", type=int, default=PROFILE["machines"])
    ap.add_argument("--evals-kv3", type=int, default=PROFILE["evals"]["KV-3"])
    ap.add_argument("--evals-kv1", type=int, default=PROFILE["evals"]["KV-1"])
    ap.add_argument("--evals-kv6", type=int, default=PROFILE["evals"]["KV-6"])
    ap.add_argument("--init-frac", type=float, default=PROFILE["init_frac"])
    ap.add_argument("--plan-out", default=os.environ.get("GTU_SCRATCH", os.environ.get("TMPDIR", "/tmp")))
    ap.add_argument("--out", default=None, help="по умолчанию jobs_process.json, с профилем - jobs_process_<профиль>.json")
    ap.add_argument("--profile", default="", help="профиль ограничений process_space.PROFILES (simple, simple_plus); пусто - всё пространство")
    ap.add_argument("--v2", action="store_true", help="задания v2: KV-1 ... KV-7 × профили -> jobs_process_v2_<профиль>.json")
    ap.add_argument("--v21", action="store_true", help="задания v2.1 (каталог материалов, ротор и продувка; все переключатели "
                                                       "включены): KV-1 ... KV-7 × профили -> jobs_process_v21_<профиль>.json")
    ap.add_argument("--v23", action="store_true", help="задания v2.3 (кривая ×2, ветка монокристалла sc, отпечаток с переключателями; "
                                                       "все переключатели включены): точки действующей раскладки (0412 - без KV-4) "
                                                       "× профили, sc - KVS-1…KVS-5 -> jobs_process_v23_<профиль>.json")
    ap.add_argument("--eff", action="store_true", help="лейн КПД KV-3 (06.12.2026): только KV-3, профиль simple_k1, цель «КПД на "
                                                       "клеммах», TRL не ниже 5 -> jobs_process_v23e_simple_k1.json")
    ap.add_argument("--eff-profile", default=None, choices=sorted(EFF_LANES),
                    help="с --eff: профиль лейна КПД (по умолчанию simple_k1; recup_k1 - только топологии с рекуператором) -> "
                         "jobs_process_v23e_<профиль>.json")
    ap.add_argument("--parts", type=int, default=24, help="v2: число частей (машин) на профиль, 10-50")
    ap.add_argument("--profiles", default=None, help="v2: профили через запятую (по умолчанию full,simple,simple_plus; --v23 - и sc)")
    ap.add_argument("--sc-kv", default=None, help="v2.3: точки профиля sc через запятую (по умолчанию точки ветки KVS-1…KVS-5; "
                                                  "точки простой линейки - по решению владельца)")
    ap.add_argument("--probe-n", type=int, default=120, help="v2: геномов на точку для замера времени ЦП")
    ap.add_argument("--plan", action="store_true", help="v2: подробная смета в выводе (AWS не вызывается)")
    ap.add_argument("--no-runner-plan", dest="runner_plan", action="store_false", help="v2: без проверки runner.py plan")
    a = ap.parse_args(argv)
    if a.v2 + a.v21 + a.v23 + a.eff > 1:
        raise SystemExit("--v2, --v21, --v23 и --eff вместе нельзя: одно поколение заданий за вызов")
    if a.eff_profile and not a.eff:
        raise SystemExit("--eff-profile - только вместе с --eff")
    if a.eff:
        return main_eff(a)
    if a.profiles is None:
        a.profiles = "full,simple,simple_plus" + (",sc" if a.v23 else "")
    if a.v23:
        return main_v2(a, gen="v23")
    if a.v21:
        return main_v2(a, gen="v21")
    if a.v2:
        return main_v2(a)
    if a.profile:
        import process_space as PS
        if a.profile not in PS.PROFILES:
            raise SystemExit(f"--profile {a.profile}: нет такого (есть: {', '.join(PS.PROFILES)})")
    a.out = a.out or (os.path.join(HERE, f"jobs_process_{a.profile}.json") if a.profile else OUT)
    evals = {"KV-3": a.evals_kv3, "KV-1": a.evals_kv1, "KV-6": a.evals_kv6}
    B = build(a.machines, evals, a.init_frac, a.profile)
    est = estimate(a.machines, evals, B)
    doc = dict(
        _comment=("Перебор сквозных концепций «топливо -> вал» (routes/gtu/process, README): MAP-Elites, ниши «топология × камера × "
                  "архитектура × изготовление», цель - КПД на тонну, фронты КПД - масса в нишах. Острова по машинам: машина j считает "
                  f"остров j точек {', '.join(evals)} (часть j из {a.machines}). Раннер берёт только defaults и jobs; блоки merge, "
                  f"estimate, plan_check - для сессии с ключами. Код - ветка {BRANCH}. Сгенерировано make_jobs_process.py; правки - в нём."),
        defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=EBS_GB, python="3.12", pip=PIP),
        jobs=B["jobs"],
        merge=dict(where="сессия с ключами после run: результаты - routes/gtu/platform/aws/runs/<run_id>/<задача>/ (или collect по каждой); "
                         "Python с теми же версиями пакетов (pip install " + " ".join(PIP) + ") - иначе отпечаток конфигурации не совпадёт",
                   commands=B["merge"],
                   checks=("слияние откажет (код 2), если нет хоть одного острова, остров пришёл дважды, у части другая конфигурация "
                           "(отпечаток: версия, гены, окна, сетка, сиды, опорные родители) или остров недосчитан"),
                   into_branch=f"в ветку - только сводки {REL}/process_aws_KV-*.json; слитые архивы (*.json.gz) - в runs/ (вне ветки) и S3",
                   next=("эпоха 2 (по желанию): слитый архив эпохи 1 - начальные родители (--parents <архив>), тот же файл задач с "
                         "новым сидом (--seed); острова внутри эпохи не обмениваются (итог не зависит от деления на части)")),
        estimate=est,
        profile=(a.profile or None),
        run=dict(dryrun=f"python3 routes/gtu/platform/aws/runner.py run {os.path.relpath(a.out, REPO)} --branch {BRANCH} --regions {REGIONS}",
                 live=f"python3 routes/gtu/platform/aws/runner.py run {os.path.relpath(a.out, REPO)} --branch {BRANCH} --regions {REGIONS} --live",
                 on_demand=("+ --on-demand-fallback: если спот не даст машину ни в одном регионе - машины по требованию (us-east-1 384, "
                            "us-west-2 300 vCPU; цена справочника, дороже спота) - по решению владельца"),
                 note="раннер v3: квоты регионов - фактические (service-quotas или флаг --vcpu-quota-per-region); us-east-2 при квоте 5 vCPU "
                      "машину не получит, после одобрения заявки - получит без правки файла"),
    )
    os.makedirs(a.plan_out, exist_ok=True)
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, indent=1)
    doc["plan_check"] = plan_check(a.out, a.plan_out)
    doc["plan_check_on_demand"] = plan_check(a.out, a.plan_out, ("--on-demand-fallback", "--assume-no-spot",
                                                                 "--od-vcpu-quota-per-region", "us-east-1=384,us-east-2=5,us-west-2=300"))
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, indent=1)
    print(f"{os.path.relpath(a.out, REPO)}: {len(B['jobs'])} машин, концепций {est['concepts_total']:,} ".replace(",", " ") +
          f"({', '.join(f'{k} {v:,}'.replace(',', ' ') for k, v in est['concepts_by_kv'].items())}); ожидаемо {est['usd']['total_expected']} долл., "
          f"верхняя граница {est['upper_bound_usd']} долл.; сторож {B['max_min']} мин; plan: код {doc['plan_check']['exit_code']}, "
          f"по требованию: код {doc['plan_check_on_demand']['exit_code']}")
    for ln in doc["plan_check"]["lines"]:
        if ln.startswith("[план]") or ln.startswith("[бюджет]"):
            print("  ", ln)
    return 0 if doc["plan_check"]["exit_code"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
