"""Файлы задач AWS уровня 0 воронки (формат раннера ../platform/aws/runner.py v2) со сметой и проверкой командой plan.

  python make_jobs_l0.py                      # jobs_l0_debug.json (KV-3, N=2000, 10 частей) и jobs_l0.json (полный)
  python make_jobs_l0.py --shards 40 --machines 4
  python make_jobs_l0.py --v3                 # v3 (решения владельца 15.11.2026): jobs_l0_v3.json (KV-3 200 000, KV-1 200 000,
                                              # KV-6 100 000) и следующий шаг KV-1 jobs_l0_v3_kv1_n400000.json; v2-файлы не трогает
  python make_jobs_l0.py --v3-kv1 800000      # следующий шаг сходимости ниш KV-1 (удвоение N), если прирост ниш >= 3 %
  python make_jobs_l0.py --v3d                # v3d (07.12.2026, перезапуск L0 -> L1 v3.5, решение D1): только KV-3 200 000 на текущем коде
                                              # уровня 0 -> jobs_l0_v3d_kv3.json, итоги - l0_aws_v3d/; файлы и папки v3 (записи
                                              # прогонов 5b0d, 4f67) не трогает. ВНИМАНИЕ: --v3 перезаписывает jobs_l0_v3.json и
                                              # jobs_l0_v3_kv1_n400000.json (записи), а его команды слияния пишут в l0_aws_v3/
  python make_jobs_l0.py --v3e                # v3e (19.12.2026, вход L1 v3.6): как --v3d, но на коде уровня 0 v3.6 (потолок T41 по ободу
                                              # диска) -> jobs_l0_v3e_kv3.json, итоги - l0_aws_v3e/; пины sha256 кода уровня 0 в
                                              # команде каждой машины (отказ, если код ветки другой); --branch - ветка кода (main)

Части (--shards, вход прогона; 10 у отладки, 20-50 у полного) - единственное деление выборки, по индексу варианта
(i % S == k). Части группируются в задачи-машины (--machines): машина считает свои части одним пулом процессов на все
ядра ($NPROC), по файлу на часть. Счёт части - секунды (смета ниже), поэтому машина на часть потратила бы почти всё время
на подготовку; число машин <= 6 (квота спота 384 vCPU = 6 × c7a.16xlarge) - одна волна без очереди.
Слияние и отбор по нишам - блок "merge" файла (раннер его не читает: он берёт только defaults и jobs) - выполняются в
сессии с ключами после run (раннер сам скачивает результаты в routes/gtu/platform/aws/runs/<run_id>/<задача>/).
Смета: машино-часы × тариф спота + диск + IPv4 + хранение S3 + передача; время счёта - по замеру короткой пробы
(funnel_l0_results.json, timing) с запасом SAFETY; подготовка машины - оценка SETUP_MIN. AWS не вызывается.
"""
import argparse, json, math, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
RUNNER = os.path.join(REPO, "routes", "gtu", "platform", "aws", "runner.py")
REL = "routes/gtu/funnel"
BRANCH = "claude/lucid-allen-yvps5d"                            # код задач (PR #62); runner.py run/plan - с --branch BRANCH

PIP = ["cantera==3.2.0", "scipy==1.18.1", "numpy==2.5.3"]      # закреплены: скремблирование Соболя зависит от версии scipy
PROFILES = {
    "debug": dict(file="jobs_l0_debug.json", runs=[("KV-3", 2000), ("KV-1", 2000), ("KV-6", 2000)], shards=10, machines=2, max_min=30,
                  merge=dict(top=40, target=150, k_near=1, near_max=0.25),
                  why="отладочный прогон выборки v2 на всех трёх точках: доли допустимых, ниши, архетипы и время на концепцию при "
                      "64 процессах (кэш замыканий тёплый) - до полного; отбор около 150 на точку"),
    "full": dict(file="jobs_l0.json", runs=[("KV-3", 200000), ("KV-1", 50000), ("KV-6", 50000)], shards=30, machines=6, max_min=None,
                 merge=dict(top=1000, target=4000, k_near=1, near_max=0.25),
                 why="полный уровень 0 (приоритет владельца 14.11.2026: KV-3 200 000, KV-1 и KV-6 по 50 000; отбор 3000-5000); "
                     "6 машин - одна волна под квоту 384 vCPU"),
}
# v3 (решения владельца 15.11.2026: множитель TRL, ось «корпус», правки KV-6 A, B1, B2, C): объём - KV-3 200 000, KV-1 - до
# сходимости ниш (удвоение N, пока прирост допустимых ниш при удвоении >= 3 %; старт 200 000), KV-6 100 000
V3_DIR = "l0_aws_v3"
V3_PROBE = os.path.join(HERE, "l0_v3_probe", "funnel_v3_probe_compare.json")
V3_CONV = 0.03                   # сходимость ниш KV-1: прирост допустимых ниш при удвоении N меньше 3 % (задача владельца)
PROFILES.update({
    "v3": dict(file="jobs_l0_v3.json", runs=[("KV-3", 200000), ("KV-1", 200000), ("KV-6", 100000)], shards=30, machines=6, max_min=None,
               merge=dict(top=1000, target=4000, k_near=1, near_max=0.25), v3=True,
               why="уровень 0 v3 (решения владельца 15.11.2026): итоговая оценка × (0,5 + 0,5·TRL/9); ось «корпус» - картридж и оболочка "
                   "для каждой концепции, где оболочка входит в камеру LPBF; KV-6 - правки A, B1, B2 (сначала при исходном входе), C и ключ "
                   "кэша; KV-3 200 000, KV-1 200 000 (первый шаг сходимости ниш), KV-6 100 000; 6 машин - одна волна под квоту 384 vCPU"),
})


# v3d (07.12.2026): перезапуск L0 -> L1 v3.5 (правила прочности по итогам 3D L3 v3.3, решения D1/D2; README «L1 v3.5»). Отбор L0 v3
# (l0_aws_v3, прогон 5b0d) и L0 v3 на коде 080faca (l0_aws_v3c, прогон 4f67) уровень 1 не принимает - код уровня 0 с тех пор менялся
# (funnel_l1.load_select: отпечаток кода). Только KV-3 - N и части как у KV-3 в v3; своя папка итогов, свой файл задач
V3D_DIR = "l0_aws_v3d"
PROFILES["v3d"] = dict(file="jobs_l0_v3d_kv3.json", runs=[("KV-3", 200000)], shards=30, machines=6, max_min=None,
                       merge=dict(top=1000, target=4000, k_near=1, near_max=0.25), v3=True, out_dir=V3D_DIR,
                       why="уровень 0 v3d (07.12.2026): KV-3 200 000 на текущем коде уровня 0 - вход уровня 1 v3.5 (правила прочности по "
                           "итогам 3D L3 v3.3, n_cool = 1 - решение D1); выборка, части и отбор - как у KV-3 в v3 (30 частей, "
                           "merge_l0 --target 4000); KV-1 и KV-6 не считаются; 6 машин - одна волна под квоту 384 vCPU")


# v3e (19.12.2026): уровень 0 на коде v3.6 (отложенный патч 0002 применён: потолок T41 неохлаждаемой осевой SC по ободу диска -
# funnel_space.t41_disc_cap, перепад «лопатка − обод» T41_DISC_DROP 132 K - решение (b), T41_DISC_GAP - disc_cap_gap_drop132.json)
# - вход уровня 1 v3.6 (make_jobs_l1.py --v36). Отбор v3d уровень 1 v3.6 не принимает: отпечаток кода уровня 0 другой. Выборка,
# части, машины и отбор - как v3d (KV-3 200 000, 30 частей, 6 машин, merge_l0 --target 4000); своя папка итогов и файл задач.
# Код - из ветки --branch (по умолчанию main: туда вливается PR с этим кодом); команда машины сначала сверяет sha256 файлов,
# которые хэширует funnel_l0.code_sha (V3E_PIN), с файлами сборки - чужой код = отказ задачи до счёта
V3E_DIR = "l0_aws_v3e"
V3E_BRANCH = "main"
V3E_PIN = ("funnel_l0.py", "funnel_space.py", "parts_model.py", "service_model.py", "plugplay_model.py", "make_model.py")
V3E_ANALOG = dict(run_id="20261210T013311Z-9da4", what="уровень 0 v3d, KV-3 200 000, 30 частей, 6 машин", usd=1.093,
                  machine_h=[0.0515, 0.0511, 0.0613, 0.0508, 0.0561, 0.0455], xfer_usd=0.8,
                  basis="ledger.jsonl, runner.Ledger.machines по шести машинам прогона (19.12.2026, без AWS): стоимость и часы машин; "
                        "из 1,093 долл. передача 0,80 - 4 машины в eu-north-1 по 0,20 (xfer_usd записи launch), машины - 0,29")
PROFILES["v3e"] = dict(file="jobs_l0_v3e_kv3.json", runs=[("KV-3", 200000)], shards=30, machines=6, max_min=None,
                       merge=dict(top=1000, target=4000, k_near=1, near_max=0.25), v3=True, out_dir=V3E_DIR, pins=V3E_PIN,
                       why="уровень 0 v3e (19.12.2026): KV-3 200 000 на коде уровня 0 v3.6 (потолок T41 по ободу диска, перепад 132 K) - "
                           "вход уровня 1 v3.6; выборка, части и отбор - как v3d (30 частей, merge_l0 --target 4000); KV-1 и KV-6 не "
                           "считаются; 6 машин - одна волна под квоту 384 vCPU")


def pins_v3e(files=V3E_PIN):
    """sha256 файлов кода уровня 0 (пути от корня репозитория) и отпечаток funnel_l0.code_sha этого кода"""
    import hashlib
    sys.path.insert(0, HERE)
    import funnel_l0 as L0
    pins = {f"{REL}/{f}": hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest() for f in files}
    return pins, L0.code_sha()


def pin_check_line(pins, who="код уровня 0", remake="make_jobs_l0.py --v3e"):
    """первая строка команды машины: сверка sha256 кода (who) в клоне ветки с файлами сборки файла задач; remake - чем пересобрать
    файл задач (make_jobs_l1.py --v36 - тем же способом, код уровня 1)"""
    chk = " ".join(f"{h} {p}" for p, h in pins.items())
    return (f"printf '%s  %s\\n' {chk} | sha256sum --check --strict --quiet - || {{ echo 'отказ: {who} в клоне ветки не тот, "
            f"что при сборке файла задач (input.code_sha256) - влить код в ветку или пересобрать {remake}'; exit 1; }}")


def v3_kv1_profile(n):
    """следующий шаг сходимости ниш KV-1 (v3): та же выборка объёма n (концепции 0..n/2-1 - те же, что в предыдущем шаге:
    префикс последовательности Соболя), отдельный файл задач"""
    return dict(file=f"jobs_l0_v3_kv1_n{n}.json", runs=[("KV-1", n)], shards=30, machines=6, max_min=None,
                merge=dict(top=1000, target=4000, k_near=1, near_max=0.25), v3=True,
                why=f"сходимость ниш KV-1 (v3): N = {n} - запускать, только если при N = {n // 2} прирост допустимых ниш при удвоении "
                    f"(convergence: new_feasible_niches_vs_half / feasible_niches при N/2) не меньше {V3_CONV * 100:g} %")


PRICE = dict(expected=0.706, alt=0.748, upper=1.4206,
             basis="ожидаемая: спот c7a.16xlarge us-east-1c 0,706 долл./ч, us-east-1b 0,748 (замер сессии с ключами 22:08 14.11.2026, "
                   "задача владельца); верхняя граница: MaxPrice раннера 1,4206 долл./ч (максимум по зонам × 1,2, ledger.jsonl "
                   "живого прогона smoke 22:14 14.11.2026)")
SETUP_MIN = 5.0     # оценка: smoke 14.11.2026 - 61 с от запуска до конца без пакетов; плюс uv, Python 3.12, пакеты, клон
UPLOAD_MIN = 1.0    # оценка
SAFETY = 3.0        # запас на скорость и загрузку ядер машины против короткой пробы (4 общих ядра)
VCPU = 64
EBS_GB, EBS_USD_GB_MONTH, IPV4_USD_H = 30, 0.08, 0.005           # ставки раннера (допущения кода, не сверены)
S3_USD_GB_MONTH, EGRESS_USD_GB = 0.023, 0.09                      # допущения (сайты AWS из контейнера не открываются)


def measured(results=os.path.join(HERE, "funnel_l0_results.json")):
    """время на концепцию (с, одно ядро) и байт на концепцию в файле части - из короткой пробы"""
    d = json.load(open(results, encoding="utf-8"))
    t = d["probe"]["timing"]["s_per_concept_serial"]
    b = d.get("probe", {}).get("part_bytes_per_concept")
    return t, b, d["probe"]["params"]


SAFETY_V3 = 1.5    # v3: время проб v3 - настенное в пуле из 4 процессов при нагрузке контейнера чужими задачами 11-15 (замер uptime во время
#                    проб 15.11.2026) с холодным кэшем замыканий: оно уже завышено в разы, поэтому запас 1,5 вместо 3 (у v2 смета по
#                    пробе ×3 дала 1,16 долл., факт прогона - 0,24)


def measured_v3(runs=None, path=V3_PROBE):
    """время на концепцию v3 (с, ядро) и байт на концепцию по пробам KV-3 N = 300, KV-1 N = 300, KV-6 N = 1000 (пул из 4 процессов на
    общем контейнере, холодный кэш замыканий - время завышено против AWS). runs - [(kv, n)]: время - среднее по объёму выборок
    каждой точки (своё время у каждой точки); без runs - наибольшее"""
    d = json.load(open(path, encoding="utf-8"))
    pts = {kv: v for kv, v in d.items() if isinstance(v, dict) and "s_per_concept_core" in v}
    tk = {kv: v["s_per_concept_core"]["v3"] for kv, v in pts.items()}
    t = (sum(n * tk[kv] for kv, n in runs) / sum(n for _, n in runs)) if runs else max(tk.values())
    b = max(v.get("part_bytes_per_concept", {}).get("v3") or 0 for v in pts.values()) or None
    return t, b, {kv: v["s_per_concept_core"] for kv, v in pts.items()}


def build(profile, shards=None, machines=None, branch="claude/lucid-allen-yvps5d"):
    P = dict(PROFILES[profile]) if isinstance(profile, str) else dict(profile)
    S = shards or P["shards"]
    M = machines or P["machines"]
    name = profile if isinstance(profile, str) else P["file"].replace("jobs_l0_", "").replace(".json", "").replace("_", "-")
    lo, hi = (10, 50) if name == "debug" else (20, 50)
    if not lo <= S <= hi:
        raise ValueError(f"{name}: частей {S}, нужно {lo}-{hi}")
    if not 1 <= M <= min(6, S):
        raise ValueError(f"машин {M}: от 1 до min(6, частей)")
    jobs = []
    if P["max_min"] is None:                     # сторож: подготовка + счёт с запасом ×2 + 10 мин, не меньше 30
        t, _, _ = measured_v3(P["runs"]) if P.get("v3") else measured()
        comp = sum(n for _, n in P["runs"]) * t * (SAFETY_V3 if P.get("v3") else SAFETY) / M / VCPU / 60
        P["max_min"] = max(30, int(math.ceil(SETUP_MIN + 2 * comp + 10)))
    # v3: код выхода задачи - наихудший из шагов (раннер выполняет команду без -e; иначе упавший расчёт дал бы exit 0)
    for j in range(M):
        mine = [k for k in range(S) if k % M == j]
        lines = [f"python {REL}/funnel_l0.py --kv {kv} --n {n} --shards {S} --shard {','.join(map(str, mine))} "
                 f"--workers \"$NPROC\" --gzip --out \"$GTU_OUT\"" + (" || rc=$?" if P.get("v3") else "") for kv, n in P["runs"]]
        if P.get("v3"):
            lines.insert(0, "rc=0")
        lines.append("ls -l \"$GTU_OUT\" > \"$GTU_OUT/_parts_list.txt\"")
        if P.get("v3"):
            lines.append("exit $rc")
        if P.get("pins"):
            lines.insert(0, pin_check_line(pins_v3e(P["pins"])[0]))
        jobs.append(dict(name=f"l0-{name}-m{j}", command="\n".join(lines), max_min=P["max_min"]))
    merge = []
    out_dir = P.get("out_dir") or (V3_DIR if P.get("v3") else f"l0_aws_{name}")
    for kv, n in P["runs"]:
        m = P["merge"]
        merge.append(f"python3 {REL}/merge_l0.py --kv {kv} --n {n} --shards {S} --in routes/gtu/platform/aws/runs/<run_id> "
                     f"--out-dir {REL}/{out_dir} --suffix _{kv}_n{n} --top {m['top']} --target {m['target']} "
                     f"--k-near {m['k_near']} --near-max {m['near_max']}" +
                     (" --csv-gz --csv-dir routes/gtu/platform/aws/runs/<run_id>/merged" if n > 20000 else ""))
    return P, S, M, jobs, merge


def estimate(P, S, M, jobs, t_concept, bytes_per_concept, safety=SAFETY):
    n_tot = sum(n for _, n in P["runs"])
    core_s = n_tot * t_concept * safety
    per_machine_compute_min = core_s / M / VCPU / 60
    machine_min = SETUP_MIN + per_machine_compute_min + UPLOAD_MIN
    mh = M * machine_min / 60
    ebs = EBS_GB * EBS_USD_GB_MONTH / 730
    gb = n_tot * (bytes_per_concept or 1500) / 1e9
    gb_csv = n_tot * 700 / 1e9                                     # оценка: строка CSV слияния
    usd = dict(spot_expected=round(mh * PRICE["expected"], 3), spot_alt=round(mh * PRICE["alt"], 3),
               disk_ipv4=round(mh * (ebs + IPV4_USD_H), 4), s3_month=round((gb + gb_csv) * S3_USD_GB_MONTH, 4),
               transfer=round(gb * EGRESS_USD_GB, 4))
    usd["total_expected"] = round(usd["spot_alt"] + usd["disk_ipv4"] + usd["s3_month"] + usd["transfer"], 3)
    bound = M * (PRICE["upper"] + ebs + IPV4_USD_H) * (P["max_min"] + 10) / 60
    return dict(concepts=n_tot, s_per_concept_core_measured=round(t_concept, 5), safety=safety, core_hours=round(core_s / 3600, 3),
                machines=M, shards=S, vcpu_per_machine=VCPU, compute_min_per_machine=round(per_machine_compute_min, 2),
                setup_min=SETUP_MIN, upload_min=UPLOAD_MIN, machine_min=round(machine_min, 2), machine_hours=round(mh, 3),
                parts_gb_gz=round(gb, 4), usd=usd, upper_bound_usd=round(bound, 2),
                upper_bound_rule="раннер: (MaxPrice + диск + IPv4) × (max_min + 10) / 60 на машину",
                price=PRICE, assumptions=dict(setup="оценка: smoke 14.11.2026 - 61 с без пакетов; uv, Python 3.12, пакеты, клон - сверху",
                                              s3=f"{S3_USD_GB_MONTH} долл./ГБ-мес, передача {EGRESS_USD_GB} долл./ГБ - допущения",
                                              disk_ipv4="ставки раннера, допущения кода"),
                cap_300_usd_ok=usd["total_expected"] < 300 and bound < 300)


def plan_check(path, outdir, branch=BRANCH):
    # --branch: по умолчанию раннер клонирует main (или $GTU_BRANCH), где кода воронки нет (проверка 15.11.2026)
    cmd = [sys.executable, RUNNER, "plan", path, "--branch", branch, "--assume-price", str(PRICE["alt"]),
           "--assume-zone-prices", f"us-east-1a=0.955,us-east-1b={PRICE['alt']},us-east-1c={PRICE['expected']}", "--out", outdir]
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=REPO)
    out = r.stdout + r.stderr
    keep = [ln for ln in out.splitlines() if re.match(r"^\[(задача|план|зоны|очередь|бюджет)\]", ln.strip())]
    return dict(command="python3 routes/gtu/platform/aws/runner.py plan " + os.path.relpath(path, REPO) + f" --branch {branch}" +
                        f" --assume-price {PRICE['alt']} --assume-zone-prices us-east-1a=0.955,us-east-1b={PRICE['alt']},"
                        f"us-east-1c={PRICE['expected']}",
                exit_code=r.returncode, lines=keep[:40],
                runner_note=f"раннер v2 в ветке {branch} (поля python, pip, NPROC, самая дешёвая зона); run - с --branch {branch} "
                            "(без него раннер клонирует main); при правке раннера повторить plan")


def write_v3(plan_out, kv1_next=400000, only_kv1=None):
    """файлы задач v3: jobs_l0_v3.json (основная волна) и шаг сходимости ниш KV-1 jobs_l0_v3_kv1_n<N>.json; блоки merge, estimate,
    converge (правило остановки KV-1), plan_check"""
    out = []
    profs = ([] if only_kv1 else [PROFILES["v3"]]) + [v3_kv1_profile(only_kv1 or kv1_next)]
    for P0 in profs:
        P, S, M, jobs, merge = build(P0)
        t, b, per = measured_v3(P["runs"])
        est = estimate(P, S, M, jobs, t, b, SAFETY_V3)
        est["time_basis"] = ("s_per_concept_core проб v3 по точкам (l0_v3_probe/funnel_v3_probe_compare.json: " +
                             ", ".join(f"{kv} {v['v3']:.3f} с (v2 {v['v2']:.3f})" for kv, v in per.items()) +
                             f"), среднее по объёму выборок файла × запас {SAFETY_V3:g}; пробы - настенное время на общем контейнере "
                             "(нагрузка 11-15 на 4 ядрах) с холодным кэшем: на AWS быстрее (v2: смета 1,16 долл., факт 0,24)")
        n1 = next((n for kv, n in P["runs"] if kv == "KV-1"), None)
        conv = dict(rule=(f"KV-1: после слияния при N = {n1} взять в funnel_l0_results_KV-1_n{n1}.json convergence.rows последнюю строку: "
                          f"прирост = new_feasible_niches_vs_half / feasible_niches предыдущей строки (N/2); если прирост < {V3_CONV * 100:g} % - "
                          "сошлось, KV-1 готов; иначе запустить следующий шаг (удвоение N) и слить с тем же правилом"),
                    next_file=f"{REL}/jobs_l0_v3_kv1_n{2 * n1}.json",
                    next_make=f"python3 {REL}/make_jobs_l0.py --v3-kv1 {2 * n1}",
                    note="ниши - с осью «корпус» (feasible_niches) и без неё (feasible_niches_v2) - обе в convergence.rows; правило - по первым; "
                         "выборка следующего шага включает предыдущую (префикс Соболя), считается целиком заново: шаг стоит долей доллара")
        doc = dict(_comment=("Уровень 0 воронки, выборка v3 (README узла funnel, раздел «v3: решения владельца 15.11.2026»). Раннер берёт "
                             "только defaults и jobs; блоки merge, converge, estimate, plan_check - для сессии с ключами. Код - ветка "
                             f"{BRANCH}. Сгенерировано make_jobs_l0.py --v3; правки - в нём."),
                   defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=EBS_GB,
                                 python="3.12", pip=PIP),
                   jobs=jobs,
                   merge=dict(csv_rule="CSV крупнее 5 МБ - в --csv-dir внутри runs/ (в .gitignore) и в S3; в ветку - только "
                                       f"{REL}/{V3_DIR}/funnel_l0_results_*.json и funnel_l0_select_*.json",
                              where="сессия с ключами после run: результаты в routes/gtu/platform/aws/runs/<run_id>/<задача>/; Python с теми же "
                                    "версиями пакетов (pip install " + " ".join(PIP) + ")",
                              commands=merge, profile_why=P["why"],
                              checks="слияние откажет (код 2), если потеряна или задвоена часть, индекс или запись оси «корпус», или у частей "
                                     "разные отпечатки выборки и кода",
                              after="отбор KV-3 v3 (funnel_l0_select_KV-3_n200000.json) -> в ветку -> python3 routes/gtu/funnel/make_jobs_l1.py --v3 "
                                    "(M = число записей отбора) -> jobs_l1_v3.json"),
                   converge=conv if n1 else None, estimate=est)
        path = os.path.join(HERE, P["file"])
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
        doc["plan_check"] = plan_check(path, plan_out)
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
        print(f"{P['file']}: {len(jobs)} машин, {S} частей, {est['concepts']} концепций, ожидаемо {est['usd']['total_expected']} долл., "
              f"верхняя граница {est['upper_bound_usd']} долл.; plan: код {doc['plan_check']['exit_code']}")
        out.append(doc)
    return out


def write_v3d(plan_out):
    """файл задач v3d (KV-3 200 000 -> l0_aws_v3d/): блоки merge (команды под l0_aws_v3d, затем make_jobs_l1.py --v35), estimate,
    plan_check; файлы v3 не трогает"""
    P, S, M, jobs, merge = build("v3d")
    t, b, per = measured_v3(P["runs"])
    est = estimate(P, S, M, jobs, t, b, SAFETY_V3)
    est["time_basis"] = (f"s_per_concept_core пробы v3 KV-3 (l0_v3_probe/funnel_v3_probe_compare.json: {per['KV-3']['v3']:.3f} с, v2 "
                         f"{per['KV-3']['v2']:.3f}) × запас {SAFETY_V3:g}; проба - настенное время на общем контейнере с холодным кэшем: "
                         "на AWS быстрее (v2: смета 1,16 долл., факт 0,24)")
    doc = dict(_comment=("Уровень 0 воронки, v3d: KV-3 200 000 на текущем коде уровня 0 - вход уровня 1 v3.5 (README узла funnel, раздел "
                         "«L1 v3.5»). Раннер берёт только defaults и jobs; блоки merge, estimate, plan_check - для сессии с ключами. Код - "
                         f"ветка {BRANCH}. Сгенерировано make_jobs_l0.py --v3d; правки - в нём."),
               defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=EBS_GB,
                             python="3.12", pip=PIP),
               jobs=jobs,
               merge=dict(csv_rule="CSV крупнее 5 МБ - в --csv-dir внутри runs/ (в .gitignore) и в S3; в ветку - только "
                                   f"{REL}/{V3D_DIR}/funnel_l0_results_*.json и funnel_l0_select_*.json",
                          where="сессия с ключами после run: результаты в routes/gtu/platform/aws/runs/<run_id>/<задача>/; Python с теми же "
                                "версиями пакетов (pip install " + " ".join(PIP) + ")",
                          commands=merge, profile_why=P["why"],
                          checks="слияние откажет (код 2), если потеряна или задвоена часть, индекс или запись оси «корпус», или у частей "
                                 "разные отпечатки выборки и кода",
                          after=(f"отбор KV-3 v3d ({V3D_DIR}/funnel_l0_select_KV-3_n200000.json) -> в ветку -> python3 "
                                 "routes/gtu/funnel/make_jobs_l1.py --v35 (M = число записей отбора) -> jobs_l1_v35.json")),
               converge=None, estimate=est)
    path = os.path.join(HERE, P["file"])
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    doc["plan_check"] = plan_check(path, plan_out)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    print(f"{P['file']}: {len(jobs)} машин, {S} частей, {est['concepts']} концепций, ожидаемо {est['usd']['total_expected']} долл., "
          f"верхняя граница {est['upper_bound_usd']} долл.; plan: код {doc['plan_check']['exit_code']}")
    for ln in doc["plan_check"]["lines"]:
        if ln.startswith(("[план]", "[бюджет]")):
            print("  ", ln)
    return doc


def write_v3e(plan_out, branch=V3E_BRANCH):
    """файл задач v3e (KV-3 200 000 -> l0_aws_v3e/, вход L1 v3.6): как v3d, плюс пины sha256 кода уровня 0 (input.code_sha256,
    первая строка команды каждой машины) и отпечаток funnel_l0.code_sha; блоки merge (затем make_jobs_l1.py --v36), estimate (с
    фактом аналога v3d - прогон 9da4), plan_check (холостой runner.py plan, без AWS); файлы v3d не трогает"""
    import funnel_space as FS
    P, S, M, jobs, merge = build("v3e")
    pins, l0_sha = pins_v3e(P["pins"])
    t, b, per = measured_v3(P["runs"])
    est = estimate(P, S, M, jobs, t, b, SAFETY_V3)
    est["time_basis"] = (f"как v3d: s_per_concept_core пробы v3 KV-3 (l0_v3_probe/funnel_v3_probe_compare.json: {per['KV-3']['v3']:.3f} с) × "
                         f"запас {SAFETY_V3:g}; проба - настенное время на общем контейнере с холодным кэшем. Факт аналога v3d (прогон "
                         f"{V3E_ANALOG['run_id']}: {V3E_ANALOG['what']}) - {V3E_ANALOG['usd']} долл., машины по "
                         f"{min(V3E_ANALOG['machine_h']) * 60:.1f}-{max(V3E_ANALOG['machine_h']) * 60:.1f} мин ({V3E_ANALOG['basis']}); у v3e "
                         "потолок T41 сужает окно части концепций - время на концепцию того же порядка (оценка)")
    est["analog"] = V3E_ANALOG
    doc = dict(_comment=("Уровень 0 воронки, v3e: KV-3 200 000 на коде уровня 0 v3.6 (потолок T41 по ободу диска, перепад «лопатка - обод» "
                         "132 K) - вход уровня 1 v3.6 (README узла funnel). Раннер берёт только defaults и jobs; блоки input, merge, "
                         f"estimate, plan_check - для сессии с ключами. Код - ветка {branch}; первая строка команды каждой машины сверяет "
                         "sha256 кода уровня 0 с input.code_sha256 (иначе отказ до счёта). Сгенерировано make_jobs_l0.py --v3e; правки - "
                         "в нём. НЕ ЗАПУСКАЛОСЬ."),
               defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=EBS_GB,
                             python="3.12", pip=PIP),
               input=dict(branch=branch, code_sha256=pins, l0_code_sha=l0_sha, lineup=FS.LINEUP,
                          rules=dict(DISC_CAP_V36=FS.DISC_CAP_V36, T41_DISC_RIM_C=FS.T41_DISC_RIM_C, T41_DISC_DROP=FS.T41_DISC_DROP,
                                     T41_DISC_GAP={str(k): v for k, v in FS.T41_DISC_GAP.items()}),
                          command=f"python3 routes/gtu/funnel/make_jobs_l0.py --v3e --branch {branch}"),
               jobs=jobs,
               merge=dict(csv_rule="CSV крупнее 5 МБ - в --csv-dir внутри runs/ (в .gitignore) и в S3; в ветку - только "
                                   f"{REL}/{V3E_DIR}/funnel_l0_results_*.json и funnel_l0_select_*.json",
                          where="сессия с ключами после run: результаты в routes/gtu/platform/aws/runs/<run_id>/<задача>/; Python с теми же "
                                "версиями пакетов (pip install " + " ".join(PIP) + ")",
                          commands=merge, profile_why=P["why"],
                          checks="слияние откажет (код 2), если потеряна или задвоена часть, индекс или запись оси «корпус», или у частей "
                                 f"разные отпечатки выборки и кода; отпечаток кода частей должен быть {l0_sha} (input.l0_code_sha)",
                          after=(f"отбор KV-3 v3e ({V3E_DIR}/funnel_l0_select_KV-3_n200000.json) -> в ветку -> python3 "
                                 "routes/gtu/funnel/make_jobs_l1.py --v36 -> jobs_l1_v36.json, jobs_l1_v36_fea.json")),
               converge=None, estimate=est)
    path = os.path.join(HERE, P["file"])
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    doc["plan_check"] = plan_check(path, plan_out, branch)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    print(f"{P['file']}: {len(jobs)} машин, {S} частей, {est['concepts']} концепций, ожидаемо {est['usd']['total_expected']} долл., "
          f"верхняя граница {est['upper_bound_usd']} долл.; код уровня 0 {l0_sha}; plan: код {doc['plan_check']['exit_code']}")
    for ln in doc["plan_check"]["lines"]:
        if ln.startswith(("[план]", "[бюджет]")):
            print("  ", ln)
    return doc


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--shards", type=int, default=None, help="частей полного прогона (20-50)")
    ap.add_argument("--machines", type=int, default=None, help="машин полного прогона (<= 6)")
    ap.add_argument("--plan-out", default=os.environ.get("TMPDIR", "/tmp"))
    ap.add_argument("--v3", action="store_true", help="только файлы v3: jobs_l0_v3.json и jobs_l0_v3_kv1_n400000.json")
    ap.add_argument("--v3-kv1", type=int, default=None, help="только следующий шаг сходимости ниш KV-1 v3 с этим N")
    ap.add_argument("--v3d", action="store_true", help="только файл v3d: jobs_l0_v3d_kv3.json (KV-3 200 000 -> l0_aws_v3d/, вход L1 v3.5)")
    ap.add_argument("--v3e", action="store_true", help="только файл v3e: jobs_l0_v3e_kv3.json (KV-3 200 000 -> l0_aws_v3e/, вход L1 v3.6)")
    ap.add_argument("--branch", default=V3E_BRANCH, help="v3e: ветка кода для runner.py run/plan (по умолчанию main)")
    a = ap.parse_args(argv)
    if a.v3d:
        return 0 if write_v3d(a.plan_out)["plan_check"]["exit_code"] == 0 else 1
    if a.v3e:
        return 0 if write_v3e(a.plan_out, a.branch)["plan_check"]["exit_code"] == 0 else 1
    if a.v3 or a.v3_kv1:
        docs = write_v3(a.plan_out, only_kv1=a.v3_kv1)
        return 0 if all(d["plan_check"]["exit_code"] == 0 for d in docs) else 1
    t, b, probe = measured()
    docs = {}
    for prof in ("debug", "full"):
        P, S, M, jobs, merge = build(prof, a.shards if prof == "full" else None, a.machines if prof == "full" else None)
        est = estimate(P, S, M, jobs, t, b)
        doc = dict(_comment=("Уровень 0 воронки (README узла funnel, раздел «Уровень 0»). Раннер берёт только defaults и jobs; блоки "
                             "merge, estimate, plan_check - для сессии с ключами. Код - ветка claude/lucid-allen-yvps5d (PR #62). "
                             "Сгенерировано make_jobs_l0.py; правки - в нём."),
                   defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=EBS_GB,
                                 python="3.12", pip=PIP),
                   jobs=jobs,
                   merge=dict(csv_rule="CSV крупнее 5 МБ (полный прогон) - в --csv-dir внутри runs/ (в .gitignore) и в S3; в ветку - "
                                       "только funnel_l0_results_*.json и funnel_l0_select_*.json",
                              where="сессия с ключами после run: результаты уже в routes/gtu/platform/aws/runs/<run_id>/<задача>/ "
                                    "(или collect --run-id <run_id> --job <задача> по каждой); Python с теми же версиями пакетов "
                                    "(pip install " + " ".join(PIP) + ") - иначе отпечаток выборки не совпадёт",
                              commands=merge, profile_why=P["why"],
                              checks="слияние откажет (код 2), если потеряна или задвоена хоть одна часть или индекс, или у частей "
                                     "разные отпечатки выборки и кода"),
                   estimate=est)
        path = os.path.join(HERE, P["file"])
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
        doc["plan_check"] = plan_check(path, a.plan_out)
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
        print(f"{P['file']}: {len(jobs)} машин, {S} частей, {est['concepts']} концепций, ожидаемо {est['usd']['total_expected']} долл., "
              f"верхняя граница {est['upper_bound_usd']} долл.; plan: код {doc['plan_check']['exit_code']}")
        for ln in doc["plan_check"]["lines"]:
            if ln.startswith("[план]"):
                print("  ", ln)
        docs[prof] = (P, S, M, doc)
    write_ready(docs)
    return 0


READY = os.path.join(HERE, "READY_L0.json")


def write_ready(docs):
    """READY_L0.json - передача уровня 0 в AWS: готовность, файлы задач, команды plan и слияния, смета, известные ограничения"""
    res = json.load(open(os.path.join(HERE, "funnel_l0_results.json"), encoding="utf-8"))
    probes = {}
    for f in sorted(os.listdir(HERE)):
        if f.startswith("funnel_l0_results") and f.endswith(".json"):
            d = json.load(open(os.path.join(HERE, f), encoding="utf-8"))
            s_ = d["summary"]
            probes[f] = dict(kv=d["kv"], n=d["n"], feasible_share=s_["feasible_share"], feasible=s_["feasible"],
                             feasible_niches=d["niches"]["n_feasible"], archetypes_feasible=s_.get("archetypes_feasible"),
                             code_sha=d["merge_checks"]["code_sha"])
    plan_ok = all(v[3]["plan_check"]["exit_code"] == 0 for v in docs.values())
    tot = round(sum(v[3]["estimate"]["usd"]["total_expected"] for v in docs.values()), 2)
    bound = round(sum(v[3]["estimate"]["upper_bound_usd"] for v in docs.values()), 2)
    doc = dict(
        title="Уровень 0 воронки двигателя-заменителя: готовность к AWS (выборка v2)", date="2026-11-14",
        ready_for_aws=bool(plan_ok), ready_basis=("pytest test_models.py + test_funnel_l0.py, короткие пробы KV-3/KV-1/KV-6 (см. probes), "
                                                  "runner.py plan обоих файлов - код 0" if plan_ok else "plan вернул ошибку - см. файлы задач"),
        branch="claude/lucid-allen-yvps5d (PR #62) - код задач берётся из ветки: перед run изменения узла funnel должны быть в ней",
        order=["1. jobs_l0_debug.json (KV-3, KV-1, KV-6 по N = 2000; 2 машины): run -> слияние (команды merge.commands файла) -> "
               "проверить доли допустимых, ниши, архетипы и s_per_concept_core против проб",
               "2. jobs_l0.json (KV-3 200 000, KV-1 и KV-6 по 50 000; 6 машин - одна волна под квоту 384 vCPU) -> слияние с --csv-dir "
               "вне ветки -> в ветку только funnel_l0_results_*.json и funnel_l0_select_*.json"],
        files=dict(debug="routes/gtu/funnel/jobs_l0_debug.json", full="routes/gtu/funnel/jobs_l0.json"),
        plan_commands={k: v[3]["plan_check"]["command"] for k, v in docs.items()},
        plan_exit_codes={k: v[3]["plan_check"]["exit_code"] for k, v in docs.items()},
        plan_note=docs["full"][3]["plan_check"]["runner_note"],
        run_commands={k: dict(dryrun="python3 routes/gtu/platform/aws/runner.py run routes/gtu/funnel/" + docs[k][0]["file"],
                              live="python3 routes/gtu/platform/aws/runner.py run routes/gtu/funnel/" + docs[k][0]["file"] + " --live",
                              note="живой запуск (--live) - только сессия с ключами AWS; здесь AWS не вызывался") for k in docs},
        merge_commands={k: v[3]["merge"]["commands"] for k, v in docs.items()},
        merge_where=docs["full"][3]["merge"]["where"], csv_rule=docs["full"][3]["merge"]["csv_rule"],
        estimate={k: dict(concepts=v[3]["estimate"]["concepts"], machines=v[2], shards=v[1],
                          machine_hours=v[3]["estimate"]["machine_hours"], usd_expected=v[3]["estimate"]["usd"]["total_expected"],
                          usd_upper_bound=v[3]["estimate"]["upper_bound_usd"], max_min=v[3]["jobs"][0]["max_min"],
                          s_per_concept_core_measured=v[3]["estimate"]["s_per_concept_core_measured"], safety=v[3]["estimate"]["safety"])
                  for k, v in docs.items()},
        estimate_total_usd=dict(expected=tot, upper_bound=bound, cap_level0_usd=300, cap_ok=bound < 300),
        probes=probes,
        sampler=res.get("probe", {}).get("params") and "v2: окна допустимости по номинальному циклу, ремонт незамыкающих комбинаций "
                                                       "(funnel_space.SAMPLER)",
        known_limitations=[
            "все числа уровня 0 - оценка (КПД узлов по формулам трека, без характеристик и нерасчётных режимов); погрешность модели "
            "трека ±2 п. п.",
            "время на концепцию в пробах замерено на общем контейнере (4 ядра, нагрузка чужими задачами) с холодным кэшем замыканий; "
            "смета берёт его с запасом ×3 - фактическое время даст отладочный прогон",
            "KV-6: последняя ступень на 11 220 об/мин при проверенном frame3 AN² 6,03e7 пропускает около 146 м³/с выхлопа (СТ, 380 м/с, "
            "ca/U 0,8) - допустимы только концепции с высокой удельной работой и холодным выхлопом (охлаждаемая турбина, высокая π); "
            "доля допустимых KV-6 в пробе мала, это физика модели, а не дефект выборки (README, раздел «Выборка v2»)",
            "простой ротор (одно колесо + одна ступень турбины на валу пакета) не замыкает KV-3 и KV-6 - доказательство в closure_proof "
            "результатов и README",
            "предел AN² = 6,03e7 - единственная проверенная прочностью точка (frame3 turb3, 536 °C); для более горячей последней ступени "
            "он не снижается - проверка на уровне 2",
            "модель массы занижена против Taurus 60 MD (results: mass_reference); абсолютная масса входит в s_mass и подъём plugplay",
            "раннер v2 - в рабочей копии; если к запуску он изменится, повторить plan"],
        how_to_regenerate="python3 routes/gtu/funnel/make_jobs_l0.py (пишет jobs_l0_debug.json, jobs_l0.json, READY_L0.json; AWS не вызывает)")
    with open(READY, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    print(f"{os.path.basename(READY)}: ready_for_aws={doc['ready_for_aws']}, ожидаемо {tot} долл., верхняя граница {bound} долл.")


if __name__ == "__main__":
    sys.exit(main())
