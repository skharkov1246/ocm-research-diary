"""Файлы задач AWS уровня 1 воронки (формат раннера ../platform/aws/runner.py v2) со сметой и проверкой командой plan.

  python make_jobs_l1.py        # jobs_l1_debug.json, jobs_l1.json, jobs_l1_fea.json, READY_L1.json
  python make_jobs_l1.py --v3   # v3 (решения владельца 15.11.2026): jobs_l1_v3.json и jobs_l1_v3_fea.json по отбору уровня 0 v3
                                # (l0_aws_v3/funnel_l0_select_KV-3_n200000.json); v2-файлы не трогает. jobs_l1_v3.json - запись
                                # прогона 503a, который шёл по отбору l0_aws_v3c (прогон 4f67), а не по входу PROFILES["v3"]
  python make_jobs_l1.py --v35  # v3.5 (07.12.2026, правила прочности по итогам 3D L3 v3.3, решения D1/D2): jobs_l1_v35.json и
                                # jobs_l1_v35_fea.json по отбору уровня 0 v3d (l0_aws_v3d/funnel_l0_select_KV-3_n200000.json,
                                # make_jobs_l0.py --v3d); без входа или калибровки 3D - отказ с объяснением; файлы v3 не трогает
  python make_jobs_l1.py --v36  # v3.6 (10.12.2026, held 0002): jobs_l1_v36.json и jobs_l1_v36_fea.json по отбору уровня 0 v3e (код
                                # уровня 0 с потолком T41 по ободу диска); одновальные гибриды исключены по умолчанию
                                # (--no-skip-single-hybrids - включить); без входа - отказ с объяснением. Код - ветка --branch
                                # (по умолчанию main); первая строка команды каждой машины сверяет sha256 кода уровня 1 и
                                # входного отбора (pins_v36), машины CalculiX - кода strength_l1 и disk.py (pins_v36_fea)

Вход уровня 1 - отбор слитого уровня 0 (merge_l0): отладка - l0_aws_debug/funnel_l0_select_KV-3_n2000.json (выборка v2, уже в
ветке, 307 вариантов), полный - l0_aws_full/funnel_l0_select_KV-3_n200000.json (выборка v2, прогон 20261115T010625Z-8893, в
ветке, 3983 варианта; funnel_l1.py откажет, если отпечаток выборки или кода уровня 0 не тот). Число вариантов M частей -
min(--top, записей во входе): от него зависят имена частей и команда слияния. Части - единственное деление по номеру варианта j
(порядок ниш по кругу), группируются в машины (<= 6 - квота 384 vCPU). Смета: машино-часы × тариф спота + диск + IPv4 + хранение
+ передача; время на вариант - процессорное время короткой пробы (funnel_l1_results.json, timing.cpu_s_per_variant) в одном
процессе, пересчитанное на число стартов и вычислений, с запасом SAFETY.
Объём и старты выбраны по пользе (сходимость отбора - таблица convergence и задача l1-starts2x), бюджет уровней 0 + 1 - до 1500 долл.
AWS не вызывается.
"""
import argparse, json, math, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
RUNNER = os.path.join(REPO, "routes", "gtu", "platform", "aws", "runner.py")
REL = "routes/gtu/funnel"
sys.path.insert(0, HERE)
import make_jobs_l0 as J0        # noqa: E402

PIP = J0.PIP
PRICE = J0.PRICE
VCPU = J0.VCPU
SETUP_MIN, UPLOAD_MIN = J0.SETUP_MIN, J0.UPLOAD_MIN
SAFETY = 1.5                     # запас на процессорное время пробы (до 15.11.2026 - ×3 на настенное время общего контейнера, которое
#                                  само завышено чужой нагрузкой в 2,5 раза - замер скептика отбора; смета была завышена около 7 раз)
BUDGET_L01 = 1500.0
PROFILES = {
    "debug": dict(file="jobs_l1_debug.json", input=f"{REL}/l0_aws_debug/funnel_l0_select_KV-3_n2000.json", M=150, shards=10, machines=2,
                  starts=4, maxfev=200,
                  why="отладка уровня 1 на AWS: около 150 вариантов отбора N = 2000 (выборка v2) - время на вариант при 64 процессах, доли "
                      "допустимых, отбор 50 разных; вход уже в ветке"),
    "full": dict(file="jobs_l1.json", input=f"{REL}/l0_aws_full/funnel_l0_select_KV-3_n200000.json", M=4000, shards=40, machines=5,
                 starts=4, maxfev=200, conv=dict(M=640, starts=8, shards=10),
                 why="полный уровень 1: отбор слитого уровня 0 KV-3 N = 200 000 (прогон 20261115T010625Z-8893, merge_l0 --target 4000 -> "
                     "3983 записи); 4 старта (DE 25 поколений + доводка COBYLA 200); проверка сходимости - те же первые 640 вариантов с 8 "
                     "стартами (задача l1-starts2x)"),
}

PROFILES["v3"] = dict(file="jobs_l1_v3.json", input=f"{REL}/l0_aws_v3/funnel_l0_select_KV-3_n200000.json", M=4000, shards=40, machines=5,
                      starts=4, maxfev=200, conv=dict(M=640, starts=8, shards=10), fea_dir="l1_v3_fea", v3=True,
                      why="уровень 1 v3: отбор слитого уровня 0 v3 KV-3 N = 200 000 (jobs_l0_v3.json, merge_l0 --target 4000; ниша - с осью "
                          "«корпус», вариант корпуса - из записи отбора); итоговая оценка × (0,5 + 0,5·TRL/9) и в цели оптимизации; 4 старта "
                          "(DE 25 поколений + доводка COBYLA 200); проверка сходимости - первые 640 вариантов с 8 стартами (l1-starts2x)")
PROFILES["v35"] = dict(file="jobs_l1_v35.json", input=f"{REL}/l0_aws_v3d/funnel_l0_select_KV-3_n200000.json", M=4000, shards=40,
                       machines=5, starts=4, maxfev=200, conv=dict(M=640, starts=8, shards=10), fea_dir="l1_v35_fea", v3=True,
                       fea_file="jobs_l1_v35_fea.json",
                       why="уровень 1 v3.5 (07.12.2026): отбор уровня 0 v3d KV-3 N = 200 000 (jobs_l0_v3d_kv3.json, merge_l0 --target 4000) "
                           "с переоптимизацией по правилам прочности v3.5 (funnel_l1.STRENGTH_V35: strength_l1_3d, калибровка "
                           "l1_calib_3d.json - решения D2, D3; n_cool = 1 - решение D1, класс K2 - только если допустимых KV-3 не будет); "
                           "4 старта (DE 25 поколений + доводка COBYLA 200); сходимость - первые 640 вариантов с 8 стартами (l1-starts2x)")
PROFILES["v36"] = dict(file="jobs_l1_v36.json", input=f"{REL}/l0_aws_v3e/funnel_l0_select_KV-3_n200000.json", M=4000, shards=40,
                       machines=5, starts=4, maxfev=200, conv=dict(M=640, starts=8, shards=10), fea_dir="l1_v36_fea", v3=True,
                       fea_file="jobs_l1_v36_fea.json", skip_single_hybrids=True, pins=True,
                       why="уровень 1 v3.6 (10.12.2026, held 0002): правила v3.5 + диск сборного ротора из поковки IN718 и обод <= 650 °C, "
                           "текучесть корня пера ступеней 2+ (калибровка 3D v3.3/v3.4; мягкий флаг, BLADE2_HARD); вход - отбор "
                           "уровня 0 v3e (код уровня 0 с потолком T41 по ободу диска: отпечаток кода уровня 0 изменился, отбор v3d "
                           "не принимается); одновальные "
                           "гибриды исключены, пока не решены правила втулки при свободном вихре")
# v3.6: код - ветка main (туда вливается PR с DISC_V36, ENV_V36 и --skip-single-hybrids; в ветке claude/lucid-allen-yvps5d прежних
# файлов задач этого кода нет - запуск оттуда упал бы на каждой машине). Как make_jobs_l0 v3e: первая строка команды машины сверяет
# sha256 файлов кода уровня 1 (funnel_l1.CODE_FILES), калибровки 3D (её поля - в отпечатке funnel_l1.code_sha), кода уровня 0
# (make_jobs_l0.V3E_PIN), прочих файлов репозитория, которые читает машина (V36_DATA_PIN), и входного отбора уровня 0 v3e с файлами
# сборки - другой файл из этого списка в клоне ветки = отказ задачи до счёта. Пакеты pip (numpy, scipy, cantera с его механизмом
# GRI-Mech 3.0) и Python не сверяются.
# Вход сверяется по sha256 файла, а не только по отпечаткам выборки и кода уровня 0 (funnel_l1.load_select): другой отбор того же
# кода уровня 0 прошёл бы load_select, но с --top и делением на части сборки. Машина CalculiX (jobs_l1_v36_fea.json) запускается
# из той же ветки после слияния уровня 1 - её первая строка сверяет файлы репозитория, которые она читает (V36_FEA_PIN), с тем же
# sha256, что у уровня 1 (disk.py уровень 1 не читает); её вход (funnel_l1_fea_cases.json) пишет merge_l1 после прогона, при сборке
# его ещё нет - он не сверяется
V36_BRANCH = "main"
V36_CALIB = "l1_calib_3d.json"                  # = funnel_l1.CALIB_3D = strength_l1_3d.CALIB_FILE
CODE_REPO = REPO                                # корень репозитория кода (тесты подменяют REPO - корень входа, - но не его)
V36_FEA_PIN = (f"{REL}/strength_l1.py", f"{REL}/make_model.py",          # strength_l1.py --run-cases: импорт make_model,
               "routes/gtu/platform/fea/disk.py", "routes/gtu/platform/fea/materials.json")   # disk.py и его материалы
# файлы репозитория вне кода уровней 1 и 0 и калибровки 3D, которые читает машина L1 v3.6 (замер аудитом open 19.12.2026: funnel_l1.py
# на 12 вариантах холостого отбора v3e читает эти файлы и v36_pin_files(), других файлов репозитория - нет; тест
# test_l1_v36.py::test_v36_pins_cover_files_read_by_machines повторяет замер на 4 вариантах): свойства газа - gtu_explore.py
# (funnel_space._E), точка KV-3 - gtu_family_results.json и паспорт Taurus 60 (funnel_space.target), точка frame3 (funnel_l0),
# данные прочности (strength_l1._data)
V36_DATA_PIN = ("routes/gtu/gtu_explore.py", "routes/gtu/gtu_family_results.json", "routes/gtu/fleet/gtu_fleet_taurus60.json",
                "routes/gtu/frame3/frame3_point_results.json", "routes/gtu/frame3/frame3_fea_results.json",
                "routes/gtu/platform/fea/disk_results.json", "routes/gtu/platform/fea/materials.json")
L0_V3D_MAKE = "python3 routes/gtu/funnel/make_jobs_l0.py --v3d"
L0_V3E_MAKE = "python3 routes/gtu/funnel/make_jobs_l0.py --v3e"
RESCORE_V2 = (f"python3 {REL}/merge_l1.py --rescore --kv KV-3 --m 3983 --shards 40 --in routes/gtu/platform/aws/runs/<run_id_l1_full_v2> "
              f"--out-dir {REL}/aws/l1_full_rescore_v3 --suffix _KV-3_m3983_rescore_v3 --fea-results {REL}/aws/l1_fea/funnel_l1_fea_results.json")


def measured(results=os.path.join(HERE, "funnel_l1_results.json")):
    """время на вариант в одном процессе (с) при стартах и вычислениях пробы и доля оптимизации: процессорное время (меньше
    зависит от чужой нагрузки на общем контейнере), если записано; иначе настенное"""
    d = json.load(open(results, encoding="utf-8"))
    t = dict(d["timing"]["s_per_variant"])
    cpu = d["timing"].get("cpu_s_per_variant") or {}
    basis = "настенное время пробы"
    if cpu.get("mean"):
        k = cpu["mean"] / t["mean"]
        t = dict(mean=cpu["mean"], max=cpu["max"])
        basis = f"процессорное время пробы (настенное × {k:.2f})"
        dd = dict(d.get("timing_detail") or {})
        if dd.get("t_opt_mean") is not None:
            dd["t_opt_mean"] = dd["t_opt_mean"] * k
            dd["t_od_mean"] = dd["t_od_mean"] * k
        d["timing_detail"] = dd
    rows = dict(d.get("timing_detail") or {})
    if not rows.get("evals_per_start"):
        import csv
        recs = list(csv.DictReader(open(os.path.join(os.path.dirname(results), d["files"]["csv"]), encoding="utf-8")))
        ev = [float(r["evals"]) / float(r["starts"]) for r in recs if r.get("evals") and r.get("starts")]
        rows["evals_per_start"] = sum(ev) / len(ev) if ev else None
    return dict(t_mean=t["mean"], t_max=t["max"], starts=d["starts"], maxfev=d["maxfev"], opt_share=rows.get("opt_share", 0.6),
                t_opt_mean=rows.get("t_opt_mean"), t_od_mean=rows.get("t_od_mean"), evals_per_start=rows.get("evals_per_start"),
                de_gens=d.get("de_gens"), basis=basis, code_sha=d.get("code_sha"))


def entries_available(input_rel, skip_single_hybrids=False):
    """число вариантов во входе (если файл отбора уже в ветке): M частей = min(--top, число записей) - иначе имена частей
    (m<M>) и команда слияния разойдутся (до 15.11.2026: --m 4000 при 3983 записях - слияние не нашло бы частей). v3.6: без
    одновальных гибридов, если skip_single_hybrids (их число - n_skipped)"""
    path = os.path.join(REPO, input_rel)
    if not os.path.exists(path):
        return None
    import funnel_l1 as L1
    sel, problems = L1.load_select(path, strict=False)
    return dict(n=len(L1.order_entries(sel, None, skip_single_hybrids)), problems=problems,
                n_skipped=sum(L1.single_hybrid(e) for e in sel["selected"]) if skip_single_hybrids else 0)


def v36_pin_files():
    """файлы, sha256 которых сверяет первая строка команды машины L1 v3.6: код уровня 1 (funnel_l1.CODE_FILES), калибровка 3D и код
    уровня 0 (make_jobs_l0.V3E_PIN) - имена в папке funnel"""
    import funnel_l1 as L1
    out = []
    for f in tuple(L1.CODE_FILES) + (V36_CALIB,) + tuple(J0.V3E_PIN):
        if f not in out:
            out.append(f)
    return tuple(out)


def _sha256(path):
    import hashlib
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def pins_v36(input_rel=None):
    """sha256 файлов v36_pin_files(), V36_DATA_PIN и входного отбора уровня 0 v3e (input_rel, по умолчанию - вход профиля v36; файл -
    от REPO, код и данные - от CODE_REPO), пути от корня репозитория; и отпечаток funnel_l1.code_sha этого кода"""
    import funnel_l1 as L1
    pins = {f"{REL}/{f}": _sha256(os.path.join(HERE, f)) for f in v36_pin_files()}
    pins.update({p: _sha256(os.path.join(CODE_REPO, *p.split("/"))) for p in V36_DATA_PIN})
    input_rel = input_rel or PROFILES["v36"]["input"]
    path = os.path.join(REPO, input_rel)
    if not os.path.exists(path):
        raise SystemExit(f"make_jobs_l1.py --v36: нет входа {input_rel} - sha256 входного отбора для первой строки команды машины не "
                         "посчитать; задачи L1 v3.6 без сверки входа не собираются (сначала уровень 0 v3e и merge_l0 - отказ write_v36)")
    pins[input_rel] = _sha256(path)
    return pins, L1.code_sha()


def pins_v36_fea():
    """sha256 кода машины CalculiX L1 v3.6 (V36_FEA_PIN: strength_l1.py --run-cases, make_model.py, disk.py, materials.json), пути от
    корня репозитория"""
    return {p: _sha256(os.path.join(CODE_REPO, *p.split("/"))) for p in V36_FEA_PIN}


def pin_check_line(pins, who="код или данные уровня 1 или вход (отбор уровня 0 v3e)"):
    """первая строка команды машины L1 v3.6 - тот же способ, что у уровня 0 v3e (make_jobs_l0.pin_check_line)"""
    return J0.pin_check_line(pins, who=who, remake="make_jobs_l1.py --v36")


def t_variant(m, starts, maxfev):
    """пересчёт на другие старты: оптимизация ∝ starts (DE с теми же поколениями; доводка COBYLA - малая доля), нерасчётные режимы -
    постоянны; доводка пересчитывается по доле maxfev в вычислениях старта (оценка)"""
    t_opt = m["t_opt_mean"] if m.get("t_opt_mean") is not None else m["t_mean"] * m["opt_share"]
    t_od = m["t_od_mean"] if m.get("t_od_mean") is not None else m["t_mean"] - t_opt
    ev_start = m.get("evals_per_start") or 3000.0
    k_fev = (ev_start - m["maxfev"] + maxfev) / ev_start
    return t_opt * starts / m["starts"] * k_fev + t_od


def build(profile):
    """задачи профиля (ветка кода - в plan_check и input.branch файла задач, не в командах); профиль с pins (v36) - первая строка
    команды каждой машины сверяет sha256 кода уровня 1 (pin_check_line)"""
    P = dict(PROFILES[profile])
    skip = bool(P.get("skip_single_hybrids"))
    flag = " --skip-single-hybrids" if skip else ""
    av = entries_available(P["input"], True) if skip else entries_available(P["input"])     # без флага - вызов v3.5 (заглушки тестов)
    if av is not None:
        if av["problems"]:
            raise ValueError(f"{profile}: вход {P['input']} не принят уровнем 1: {av['problems']}")
        P["M_requested"], P["M"] = P["M"], min(P["M"], av["n"])
        P["input_entries"] = av["n"]
        P["n_skipped_single_hybrids"] = av.get("n_skipped", 0)
    S, Mm = P["shards"], P["machines"]
    lo, hi = (10, 50) if profile == "debug" else (20, 50)
    if not lo <= S <= hi:
        raise ValueError(f"{profile}: частей {S}, нужно {lo}-{hi}")
    jobs = []
    m = measured()
    tv = t_variant(m, P["starts"], P["maxfev"]) * SAFETY
    comp_min = P["M"] * tv / Mm / VCPU / 60
    P["max_min"] = max(30, int(math.ceil(SETUP_MIN + 2 * comp_min + 10)))
    # Раннер выполняет команду как `bash cmd.sh` без -e: код выхода задачи - код последней строки. Код funnel_l1.py сохраняется
    # и возвращается после списка частей - иначе упавший расчёт дал бы exit_code 0 и status ok в summary.json (проверка 15.11.2026).
    tail = "\nrc=$?\nls -l \"$GTU_OUT\" > \"$GTU_OUT/_parts_list.txt\"\nexit $rc"
    head = (pin_check_line(pins_v36()[0]) + "\n") if P.get("pins") else ""
    for j in range(Mm):
        mine = [k for k in range(S) if k % Mm == j]
        cmd = head + (f"python {REL}/funnel_l1.py --input {P['input']} --top {P['M']} --shards {S} --shard {','.join(map(str, mine))} "
                      f"--starts {P['starts']} --maxfev {P['maxfev']}{flag} --workers \"$NPROC\" --gzip --out \"$GTU_OUT\"" + tail)
        jobs.append(dict(name=f"l1-{profile}-m{j}", command=cmd, max_min=P["max_min"]))
    conv = P.get("conv")
    if conv:
        tvc = t_variant(m, conv["starts"], P["maxfev"]) * SAFETY
        mm = max(30, int(math.ceil(SETUP_MIN + 2 * conv["M"] * tvc / VCPU / 60 + 10)))
        jobs.append(dict(name="l1-starts2x", max_min=mm,
                         command=head + (f"python {REL}/funnel_l1.py --input {P['input']} --top {conv['M']} --shards {conv['shards']} "
                                         f"--shard all --starts {conv['starts']} --maxfev {P['maxfev']}{flag} --workers \"$NPROC\" --gzip "
                                         f"--tag _starts2x --out \"$GTU_OUT\"" + tail)))
        P["conv_max_min"] = mm
    base = (f"python3 {REL}/merge_l1.py --kv KV-3 --m {P['M']} --shards {S} --in routes/gtu/platform/aws/runs/<run_id> "
            f"--out-dir {REL}/aws/l1_{profile} --suffix _KV-3_m{P['M']} --fea-top 0" + (" --compare-in routes/gtu/platform/aws/runs/<run_id>" if conv else ""))
    fea_dir = P.get("fea_dir", "l1_fea")
    # отладка - без масштабирования на KV-1/KV-6: оно повторяет оптимизацию отобранных (до 50 × 2 точки × starts) в процессе слияния,
    # то есть на машине сессии, а не на AWS (решение владельца: локально - не больше 12 вариантов и 2 стартов)
    merge = dict(first=base + (f" --no-scale --fea-cases-out {REL}/aws/l1_{profile}/funnel_l1_fea_cases.json" if conv else " --no-scale"),
                 final=(base + f" --fea-results {REL}/aws/{fea_dir}/funnel_l1_fea_results.json") if conv else None)
    return P, jobs, merge, tv, m


def estimate(P, jobs, tv, m):
    core_s = P["M"] * tv
    if P.get("conv"):
        core_s += P["conv"]["M"] * t_variant(m, P["conv"]["starts"], P["maxfev"]) * SAFETY
    nmach = len(jobs)
    per_machine = core_s / nmach / VCPU / 60
    machine_min = SETUP_MIN + per_machine + UPLOAD_MIN
    mh = nmach * machine_min / 60
    ebs = J0.EBS_GB * J0.EBS_USD_GB_MONTH / 730
    gb = P["M"] * 25e3 / 1e9                                  # оценка: разбор варианта в части ~25 кБ сжатого JSON
    usd = dict(spot_expected=round(mh * PRICE["expected"], 3), spot_alt=round(mh * PRICE["alt"], 3), disk_ipv4=round(mh * (ebs + J0.IPV4_USD_H), 4),
               s3_month=round(gb * J0.S3_USD_GB_MONTH, 4), transfer=round(gb * J0.EGRESS_USD_GB, 4))
    usd["total_expected"] = round(usd["spot_alt"] + usd["disk_ipv4"] + usd["s3_month"] + usd["transfer"], 3)
    bound = sum((PRICE["upper"] + ebs + J0.IPV4_USD_H) * (jb["max_min"] + 10) / 60 for jb in jobs)
    return dict(variants=P["M"], starts=P["starts"], maxfev=P["maxfev"], s_per_variant_core_with_safety=round(tv, 2),
                measured=m, safety=SAFETY, time_basis=m.get("basis"), core_hours=round(core_s / 3600, 2), machines=nmach, shards=P["shards"],
                compute_min_per_machine=round(per_machine, 1), machine_hours=round(mh, 3), usd=usd, upper_bound_usd=round(bound, 2),
                upper_bound_rule="раннер: (MaxPrice + диск + IPv4) × (max_min + 10) / 60 на машину", price=PRICE)


FEA_PIN_WHO = "код CalculiX уровня 1 (strength_l1.py, make_model.py, disk.py, materials.json)"


def fea_jobs(l1_dir="l1_full", name="l1-fea300", branch=None, pins=None):
    """задание CalculiX лучших 300 вариантов уровня 1; branch и pins (v3.6) - ветка кода в _comment и input, первая строка команды
    сверяет sha256 файлов, которые читает машина (pin_check_line, V36_FEA_PIN: strength_l1.py, make_model.py, disk.py, materials.json),
    - другой из них в клоне ветки = отказ до счёта; calculix-ccx, numpy и scipy из apt не сверяются"""
    cmd = (f"python3 {REL}/strength_l1.py --run-cases {REL}/aws/{l1_dir}/funnel_l1_fea_cases.json --workers \"$NPROC\" "
           f"--out \"$GTU_OUT\"")
    if pins:
        cmd = pin_check_line(pins, who=FEA_PIN_WHO) + "\n" + cmd
    doc = dict(_comment=("CalculiX (disk.py) для лучших 300 вариантов уровня 1: вход - funnel_l1_fea_cases.json, который пишет merge_l1.py "
                         "--fea-cases-out (положить в ветку до запуска). Контейнер ubuntu:24.04 с calculix-ccx и numpy; ccx - в один поток, "
                         "случаи параллельно ($NPROC)."
                         + (f" Код - ветка {branch}." if branch else "")
                         + (" Первая строка команды сверяет sha256 файлов репозитория, которые читает машина (strength_l1.py, "
                            "make_model.py, disk.py, materials.json), с input.code_sha256 - тем же, что у файла задач уровня 1 (иначе "
                            "отказ до счёта); пакеты apt не сверяются; вход - после слияния уровня 1, не сверяется." if pins else "")),
               defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=30),
               jobs=[dict(name=name, container="ubuntu:24.04",
                          container_setup=["apt-get update -q",
                                           "apt-get install -y -q --no-install-recommends calculix-ccx python3 python3-numpy python3-scipy"],
                          command=cmd, max_min=40)],
               estimate=dict(cases="до 300 вариантов × 1-3 колеса", s_per_case="5-20 с (disk.py, сетка 40×6, один поток - оценка по примерам)",
                             usd_expected=round(0.5 * PRICE["alt"], 2),
                             usd_expected_basis="оценка: машина около 30 мин (как make_jobs_l23.py, строка jobs_l1_fea.json сметы)",
                             usd_upper_bound=round((PRICE["upper"] + J0.IPV4_USD_H) * 50 / 60, 2)))
    if branch or pins:
        doc["input"] = dict(branch=branch, code_sha256=pins, file=f"{REL}/aws/{l1_dir}/funnel_l1_fea_cases.json",
                            command=f"python3 routes/gtu/funnel/make_jobs_l1.py --v36 --branch {branch}" if branch else None)
    return doc


def write_v3(plan_out):
    """jobs_l1_v3.json (по отбору уровня 0 v3) и jobs_l1_v3_fea.json; блоки merge (с пересчётом прогона v2 без нового счёта) и estimate"""
    P, jobs, merge, tv, m = build("v3")
    est = estimate(P, jobs, tv, m)
    pending = P.get("input_entries") is None
    doc = dict(_comment=("Уровень 1 воронки, v3 (README узла funnel, раздел «v3: решения владельца 15.11.2026»). Раннер берёт только defaults "
                         "и jobs; блоки input, merge, estimate, plan_check - для сессии с ключами. Код - ветка claude/lucid-allen-yvps5d. "
                         "Сгенерировано make_jobs_l1.py --v3; правки - в нём."),
               defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=J0.EBS_GB,
                             python="3.12", pip=PIP),
               jobs=jobs,
               input=dict(file=P["input"], entries=P.get("input_entries"), M=P["M"], M_requested=P.get("M_requested"), pending=pending,
                          note=(("вход ещё не посчитан: отбор уровня 0 v3 даст jobs_l0_v3.json (merge_l0 --target 4000). После слияния - в "
                                 "ветку и ПЕРЕГЕНЕРИРОВАТЬ этот файл (python3 routes/gtu/funnel/make_jobs_l1.py --v3): M частей = min(4000, "
                                 "записей отбора) - иначе имена частей и команда слияния разойдутся; funnel_l1.py откажет, если отпечаток "
                                 "выборки или кода уровня 0 не тот") if pending else
                                "в ветке; отпечатки выборки и кода уровня 0 совпадают с текущими (funnel_l1.load_select)")),
               merge=dict(command=merge["first"], final=merge["final"],
                          where="сессия с ключами после run (раннер скачивает части в routes/gtu/platform/aws/runs/<run_id>/)",
                          then=("первое слияние - без масштабирования, пишет funnel_l1_fea_cases.json -> в ветку -> jobs_l1_v3_fea.json "
                                "(CalculiX лучших 300) -> итог в aws/l1_v3_fea/ -> окончательное слияние (final): отсев по CalculiX до отбора 50 "
                                "и масштабирование 50 на KV-1/KV-6"),
                          rescore_v2_l1_full=dict(command=RESCORE_V2,
                                                  what=("пересчёт отбора 50 по уже посчитанным записям уровня 1 v2 (прогон на коде f5a4bfe, "
                                                        "aws/l1_full/) с множителем TRL - без нового счёта и без AWS: оценка - funnel_l0.final_score "
                                                        "по частным баллам записей; ось «корпус» в записях v2 нет (картридж/разъём по оси "
                                                        "cartridge выборки v2); --m и --shards - как у слияния прогона v2")),
                          profile_why=P["why"]),
               estimate=est)
    path = os.path.join(HERE, P["file"])
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    doc["plan_check"] = J0.plan_check(path, plan_out)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    print(f"{P['file']}: {len(jobs)} машин, {P['M']} вариантов{' (вход ждёт уровня 0 v3)' if pending else ''}, {P['starts']} стартов × "
          f"{P['maxfev']}, ожидаемо {est['usd']['total_expected']} долл., верхняя граница {est['upper_bound_usd']} долл.; plan: код "
          f"{doc['plan_check']['exit_code']}")
    fj = fea_jobs("l1_v3", "l1-v3-fea300")
    pf = os.path.join(HERE, "jobs_l1_v3_fea.json")
    with open(pf, "w", encoding="utf-8") as fh:
        json.dump(fj, fh, ensure_ascii=False, indent=1)
    fj["plan_check"] = J0.plan_check(pf, plan_out)
    with open(pf, "w", encoding="utf-8") as fh:
        json.dump(fj, fh, ensure_ascii=False, indent=1)
    print(f"jobs_l1_v3_fea.json: plan код {fj['plan_check']['exit_code']}")
    return doc, fj


def v35_ready(P=None):
    """готовность сборки L1 v3.5: (ok, причины). Нужны вход - отбор уровня 0 v3d на текущем коде уровня 0 - и калибровка 3D правил
    v3.5 (l1_calib_3d.json, k_hub в базе запасов при σ0,2(T1), модель σ_L1 с тепловым членом - решения D2, D3) при
    funnel_l1.STRENGTH_V35, и решение по вердикту 3D L3 цельных колёс (l3_gate; calib_l1_from_3d.L3_GATE_DECISION - вариант a, b
    или c, None - не принято), согласованное с кодом (calib_l1_from_3d.l3_gate_problems): c - у цельных колёс k_hub_l3raw
    (strength_l1_3d.HUB_K_MODE = "l3raw_solid"); a - вердикт L3 цельных колёс с поправкой Ламе применён на стороне L3
    (reverdict_l3_solid.APPLIED_TO_L3 и ссылка файла отбора или задач L3 на вердикт - calib_l1_from_3d.l3_side_applied); b -
    записана задача 3D цельного колеса без ложного отверстия (L3_GATE_PENDING_3D - задача из файла задач fea_mass ветки); то же
    решение - в калибровке (l1_calib_3d.json l3_gate.decision_code) и есть k_hub_l3raw для варианта c. Неизвестный код решения -
    ValueError (не отказ, а ошибка кода). Решение 10.12.2026 - вариант c (принято как рекомендованное), так что при текущем коде
    сборка отказывает только без входа"""
    import funnel_l1 as L1
    import strength_l1_3d as S3
    import calib_l1_from_3d as CB
    P = P or PROFILES["v35"]
    why = []
    if not os.path.exists(os.path.join(REPO, P["input"])):
        why.append(f"нет входа {P['input']}: уровень 0 v3d ещё не посчитан и не слит - сначала jobs_l0_v3d_kv3.json ({L0_V3D_MAKE}; "
                   "runner.py run в сессии с ключами), затем merge_l0 (команда merge.commands файла задач) -> отбор в ветку -> "
                   "python3 routes/gtu/funnel/make_jobs_l1.py --v35")
    if not L1.STRENGTH_V35:
        why.append("funnel_l1.STRENGTH_V35 = False - уровень 1 считал бы по правилам v2, а не v3.5")
    cal = S3.load_calib()
    if not cal:
        why.append(f"нет калибровки 3D ({os.path.relpath(S3.CALIB_FILE, REPO)}): правила текучести ступицы и корня кромки были бы "
                   "выключены - python3 routes/gtu/funnel/calib_l1_from_3d.py")
    elif not S3.hub_basis_ok(cal):
        why.append(f"калибровка k_hub в базе {cal.get('k_hub_basis')!r} при σ0,2({cal.get('k_hub_ys_T')}), модель "
                   f"{cal.get('k_hub_model')!r}; правило - в базе {S3.HUB_BASIS!r} при σ0,2({S3.HUB_YS_T}), модель {S3.HUB_MODEL!r} "
                   "(решения D2, D3): пересобрать calib_l1_from_3d.py")
    code = CB.l3_gate_code()                  # None или вариант из L3_GATE_OPTIONS; иное - ValueError
    why += CB.l3_gate_problems(code)
    if cal:
        g = cal.get("l3_gate") or {}
        cc = g.get("decision_code")
        if cc is not None and cc not in CB.L3_GATE_OPTIONS:
            raise ValueError(f"l1_calib_3d.json l3_gate.decision_code {cc!r}: допустимо None или {CB.L3_GATE_OPTIONS}")
        if code is not None and cc != code:
            why.append(f"калибровка записана при решении l3_gate {cc!r}, код - {code!r} "
                       "(calib_l1_from_3d.L3_GATE_DECISION): пересобрать calib_l1_from_3d.py")
        if code == "c" and g.get("k_hub_l3raw") is None:
            why.append("l3_gate = 'c', а в калибровке нет l3_gate.k_hub_l3raw: цельные колёса получили бы общий k_hub - "
                       "пересобрать calib_l1_from_3d.py")
    return not why, why


def write_v35(plan_out):
    """jobs_l1_v35.json (по отбору уровня 0 v3d, правила v3.5) и jobs_l1_v35_fea.json; без входа, без калибровки или при решении
    l3_gate, не согласованном с кодом, - отказ (SystemExit) с объяснением, файлы не пишутся"""
    ok, why = v35_ready()
    if not ok:
        raise SystemExit("make_jobs_l1.py --v35: файл задач L1 v3.5 не собран:\n  - " + "\n  - ".join(why))
    import strength_l1_3d as S3
    P, jobs, merge, tv, m = build("v35")
    est = estimate(P, jobs, tv, m)
    cal = S3.calib_brief(S3.load_calib())
    doc = dict(_comment=("Уровень 1 воронки, v3.5 (README узла funnel, раздел «L1 v3.5»). Раннер берёт только defaults и jobs; блоки "
                         "input, calib, merge, estimate, plan_check - для сессии с ключами. Код - ветка claude/lucid-allen-yvps5d. "
                         "Сгенерировано make_jobs_l1.py --v35; правки - в нём."),
               defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=J0.EBS_GB,
                             python="3.12", pip=PIP),
               jobs=jobs,
               input=dict(file=P["input"], entries=P.get("input_entries"), M=P["M"], M_requested=P.get("M_requested"), pending=False,
                          note="в ветке; отпечатки выборки и кода уровня 0 совпадают с текущими (funnel_l1.load_select)"),
               calib=cal,
               merge=dict(command=merge["first"], final=merge["final"],
                          where="сессия с ключами после run (раннер скачивает части в routes/gtu/platform/aws/runs/<run_id>/)",
                          then=(f"первое слияние - без масштабирования, пишет funnel_l1_fea_cases.json -> в ветку -> {P['fea_file']} "
                                f"(CalculiX лучших 300) -> итог в aws/{P['fea_dir']}/ -> окончательное слияние (final) -> L2 -> L3 (3D); "
                                "нет допустимых KV-3 - решение D1: класс K2 (охлаждение 2-й ступени ГГ)"),
                          profile_why=P["why"]),
               estimate=est)
    path = os.path.join(HERE, P["file"])
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    doc["plan_check"] = J0.plan_check(path, plan_out)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    print(f"{P['file']}: {len(jobs)} машин, {P['M']} вариантов, {P['starts']} стартов × {P['maxfev']}, ожидаемо "
          f"{est['usd']['total_expected']} долл., верхняя граница {est['upper_bound_usd']} долл.; plan: код {doc['plan_check']['exit_code']}")
    fj = fea_jobs("l1_v35", "l1-v35-fea300")
    pf = os.path.join(HERE, P["fea_file"])
    with open(pf, "w", encoding="utf-8") as fh:
        json.dump(fj, fh, ensure_ascii=False, indent=1)
    fj["plan_check"] = J0.plan_check(pf, plan_out)
    with open(pf, "w", encoding="utf-8") as fh:
        json.dump(fj, fh, ensure_ascii=False, indent=1)
    print(f"{P['fea_file']}: plan код {fj['plan_check']['exit_code']}")
    return doc, fj


def write_v36(plan_out, skip_single_hybrids=True, branch=V36_BRANCH, out_dir=None):
    """jobs_l1_v36.json и jobs_l1_v36_fea.json (правила v3.6, held 0002) в out_dir (по умолчанию - папка funnel); одновальные
    гибриды исключены по умолчанию - флаг записан в input.skip_single_hybrids и в команды (--skip-single-hybrids). Код - ветка
    branch (по умолчанию main): plan и run - с --branch branch; первая строка команды каждой машины сверяет sha256 файлов репозитория,
    которые читает машина (код уровней 1 и 0, калибровка 3D, V36_DATA_PIN), и входного отбора (input.code_sha256, pins_v36) - другой
    файл из списка или другой отбор в клоне ветки = отказ до счёта; пакеты pip не сверяются; машина CalculiX - sha256 своих файлов
    (pins_v36_fea, те же значения). Без входа (отбор уровня 0 v3e) - отказ"""
    import funnel_l1 as L1
    PROFILES["v36"]["skip_single_hybrids"] = bool(skip_single_hybrids)
    P0 = PROFILES["v36"]
    ok, why = v35_ready(P0)
    if not (L1.DISC_V36 and L1.BLADE2_V36):
        ok, why = False, why + ["funnel_l1.DISC_V36 / BLADE2_V36 выключены - уровень 1 считал бы по правилам v3.5"]
    if not ok:
        why = [(f"нет входа {P0['input']}: уровень 0 v3e не посчитан. После 0002 отпечаток кода уровня 0 другой (потолок T41 по ободу "
                "диска, funnel_space.t41_lim), отбор v3d не принимается: файл задач уровня 0 KV-3 200 000 на текущем коде - "
                f"routes/gtu/funnel/{J0.PROFILES['v3e']['file']} ({L0_V3E_MAKE}, выход l0_aws_v3e/), runner.py run в сессии с "
                "ключами, merge_l0 (команда - в блоке merge файла) -> отбор в ветку -> python3 routes/gtu/funnel/make_jobs_l1.py --v36")
               if w.startswith("нет входа") else w for w in why]
        raise SystemExit("make_jobs_l1.py --v36: файл задач L1 v3.6 не собран:\n  - " + "\n  - ".join(why))
    import strength_l1_3d as S3
    P, jobs, merge, tv, m = build("v36")
    est = estimate(P, jobs, tv, m)
    pins, l1_sha = pins_v36()
    doc = dict(_comment=("Уровень 1 воронки, v3.6 (.agent/held/2026-12-10/README.md, патч 0002). Раннер берёт только defaults и jobs; "
                         "блоки input, calib, merge, estimate, plan_check - для сессии с ключами. Код - ветка " + branch + "; первая строка "
                         "команды каждой машины сверяет sha256 файлов репозитория, которые читает машина (код уровней 1 и 0, калибровка "
                         "3D, gtu_explore.py и данные - список в input.code_sha256), и входного отбора уровня 0 v3e с input.code_sha256 "
                         "(иначе отказ до счёта); пакеты pip не сверяются. Сгенерировано make_jobs_l1.py --v36; правки - в нём."),
               defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=J0.EBS_GB,
                             python="3.12", pip=PIP),
               jobs=jobs,
               input=dict(file=P["input"], entries=P.get("input_entries"), M=P["M"], M_requested=P.get("M_requested"), pending=False,
                          skip_single_hybrids=bool(P.get("skip_single_hybrids")),
                          n_skipped_single_hybrids=P.get("n_skipped_single_hybrids"), skip_basis=L1.SKIP_SINGLE_HYBRIDS_BASIS,
                          branch=branch, code_sha256=pins, l1_code_sha=l1_sha,
                          command=f"python3 routes/gtu/funnel/make_jobs_l1.py --v36 --branch {branch}"),
               rules_v36=dict(DISC_V36=L1.DISC_V36, DISC_T_RIM_MAX=L1.DISC_T_RIM_MAX, BLADE2_V36=L1.BLADE2_V36, BLADE2_K=S3.BLADE2_K,
                              BLADE2_HARD=L1.BLADE2_HARD, T41_DISC_DROP=L1.disc_drop(), ENV_V36=L1.ENV_V36,
                              env_limits_m={kv: L1.env_limits(L1.FS.target(kv)) for kv in ("KV-3",)}),
               calib=S3.calib_brief(S3.load_calib()),
               merge=dict(command=merge["first"], final=merge["final"],
                          where="сессия с ключами после run (раннер скачивает части в routes/gtu/platform/aws/runs/<run_id>/)",
                          profile_why=P["why"]),
               estimate=est)
    out_dir = out_dir or HERE
    path = os.path.join(out_dir, P["file"])
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    doc["plan_check"] = J0.plan_check(path, plan_out, branch)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    fj = fea_jobs("l1_v36", "l1-v36-fea300", branch=branch, pins=pins_v36_fea())
    pf = os.path.join(out_dir, P["fea_file"])
    with open(pf, "w", encoding="utf-8") as fh:
        json.dump(fj, fh, ensure_ascii=False, indent=1)
    fj["plan_check"] = J0.plan_check(pf, plan_out, branch)
    with open(pf, "w", encoding="utf-8") as fh:
        json.dump(fj, fh, ensure_ascii=False, indent=1)
    return doc, fj


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--plan-out", default=os.environ.get("TMPDIR", "/tmp"))
    ap.add_argument("--v3", action="store_true", help="только jobs_l1_v3.json и jobs_l1_v3_fea.json")
    ap.add_argument("--v35", action="store_true", help="только jobs_l1_v35.json и jobs_l1_v35_fea.json (вход - отбор уровня 0 v3d)")
    ap.add_argument("--v36", action="store_true", help="только jobs_l1_v36.json и jobs_l1_v36_fea.json (вход - отбор уровня 0 v3e)")
    ap.add_argument("--no-skip-single-hybrids", action="store_true",
                    help="v3.6: не исключать одновальные гибриды (по умолчанию исключены - funnel_l1.SKIP_SINGLE_HYBRIDS_BASIS)")
    ap.add_argument("--branch", default=V36_BRANCH, help="v3.6: ветка кода для runner.py plan/run (по умолчанию main)")
    ap.add_argument("--out-dir", default=None, help="v3.6: папка файлов задач (по умолчанию - папка funnel)")
    a = ap.parse_args(argv)
    if a.v36:
        doc, fj = write_v36(a.plan_out, skip_single_hybrids=not a.no_skip_single_hybrids, branch=a.branch, out_dir=a.out_dir)
        return 0 if doc["plan_check"]["exit_code"] == 0 and fj["plan_check"]["exit_code"] == 0 else 1
    if a.v35:
        doc, fj = write_v35(a.plan_out)
        return 0 if doc["plan_check"]["exit_code"] == 0 and fj["plan_check"]["exit_code"] == 0 else 1
    if a.v3:
        doc, fj = write_v3(a.plan_out)
        return 0 if doc["plan_check"]["exit_code"] == 0 and fj["plan_check"]["exit_code"] == 0 else 1
    docs = {}
    for prof in ("debug", "full"):
        P, jobs, merge, tv, m = build(prof)
        est = estimate(P, jobs, tv, m)
        doc = dict(_comment=("Уровень 1 воронки (README узла funnel, раздел «Уровень 1»). Раннер берёт только defaults и jobs; блоки merge, "
                             "estimate, plan_check - для сессии с ключами. Код - ветка claude/lucid-allen-yvps5d (PR #62). "
                             "Сгенерировано make_jobs_l1.py; правки - в нём."),
                   defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=J0.EBS_GB,
                                 python="3.12", pip=PIP),
                   jobs=jobs, input=dict(file=P["input"], entries=P.get("input_entries"), M=P["M"], M_requested=P.get("M_requested"),
                                         note=("уже в ветке (выборка v2); отпечатки выборки и кода уровня 0 совпадают с текущими "
                                               "(funnel_l1.load_select)")),
                   merge=dict(command=merge["first"], final=merge["final"],
                              where="сессия с ключами после run (раннер скачивает части в routes/gtu/platform/aws/runs/<run_id>/)",
                              then=("первое слияние - без масштабирования (быстро), пишет funnel_l1_fea_cases.json -> в ветку -> jobs_l1_fea.json "
                                    "(CalculiX лучших 300) -> итог в aws/l1_fea/ -> окончательное слияние (final): отсев по CalculiX до отбора 50 и "
                                    "масштабирование 50 на KV-1/KV-6 (RUNBOOK_L0_L1.md)") if prof == "full" else None,
                              profile_why=P["why"]),
                   estimate=est)
        path = os.path.join(HERE, P["file"])
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
        doc["plan_check"] = J0.plan_check(path, a.plan_out)
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
        print(f"{P['file']}: {len(jobs)} машин, {P['M']} вариантов, {P['starts']} стартов × {P['maxfev']}, ожидаемо {est['usd']['total_expected']} "
              f"долл., верхняя граница {est['upper_bound_usd']} долл.; plan: код {doc['plan_check']['exit_code']}")
        docs[prof] = doc
    fj = fea_jobs()
    pf = os.path.join(HERE, "jobs_l1_fea.json")
    with open(pf, "w", encoding="utf-8") as fh:
        json.dump(fj, fh, ensure_ascii=False, indent=1)
    fj["plan_check"] = J0.plan_check(pf, a.plan_out)
    with open(pf, "w", encoding="utf-8") as fh:
        json.dump(fj, fh, ensure_ascii=False, indent=1)
    print(f"jobs_l1_fea.json: plan код {fj['plan_check']['exit_code']}")
    write_ready(docs, fj)
    return 0


def write_ready(docs, fj):
    r0 = json.load(open(os.path.join(HERE, "READY_L0.json"), encoding="utf-8"))
    l0 = r0["estimate_total_usd"]
    l1_exp = round(sum(d["estimate"]["usd"]["total_expected"] for d in docs.values()) + fj["estimate"].get("usd_expected", 0.0), 2)
    l1_up = round(sum(d["estimate"]["upper_bound_usd"] for d in docs.values()) + fj["estimate"]["usd_upper_bound"], 2)
    plan_ok = all(d["plan_check"]["exit_code"] == 0 for d in docs.values()) and fj["plan_check"]["exit_code"] == 0
    doc = dict(title="Уровень 1 воронки двигателя-заменителя: готовность к AWS", date="2026-11-14", ready_for_aws=plan_ok,
               files=dict(debug=f"{REL}/jobs_l1_debug.json", full=f"{REL}/jobs_l1.json", fea=f"{REL}/jobs_l1_fea.json"),
               order=["1. уровень 0 прошёл: отладка 20261115T010201Z-1a6e (l0_aws_debug/), полный 20261115T010625Z-8893 (l0_aws_full/, "
                      f"отбор KV-3 - {docs['full']['input'].get('entries')} записей) - оба входа уровня 1 в ветке",
                      f"2. jobs_l1_debug.json ({docs['debug']['estimate']['variants']} вариантов, 2 машины) -> merge_l1 (команда merge.command) -> "
                      "проверить время на вариант при 64 процессах, доли допустимых, отбор 50; при большом расхождении с пробой - "
                      "перегенерировать make_jobs_l1.py",
                      f"3. jobs_l1.json ({docs['full']['estimate']['variants']} вариантов, 5 машин + l1-starts2x) -> merge_l1 --compare-in "
                      "(сходимость по стартам) -> funnel_l1_fea_cases.json в ветку -> jobs_l1_fea.json (CalculiX, лучшие 300) -> итог 50 разных"],
               plan_exit_codes={k: d["plan_check"]["exit_code"] for k, d in docs.items()} | {"fea": fj["plan_check"]["exit_code"]},
               plan_note=docs["full"]["plan_check"]["runner_note"],
               estimate=dict(level0=l0, level1=dict(expected=l1_exp, upper_bound=l1_up,
                                                     by_file={d_: dict(expected=v["estimate"]["usd"]["total_expected"],
                                                                       upper_bound=v["estimate"]["upper_bound_usd"],
                                                                       machine_hours=v["estimate"]["machine_hours"],
                                                                       core_hours=v["estimate"]["core_hours"]) for d_, v in docs.items()}),
                             total_expected=round(l0["expected"] + l1_exp, 2), total_upper_bound=round(l0["upper_bound"] + l1_up, 2),
                             budget_l01_usd=BUDGET_L01, budget_ok=(l0["upper_bound"] + l1_up) < BUDGET_L01,
                             note="уровни 0 + 1 по верхней границе раннера - доли процента бюджета 1500 долл.: объём ограничен пользой "
                                  "(сходимость отбора), а не деньгами; запас бюджета - уровням 2-3, камере и живой геометрии"),
               known_limitations=["время на вариант - процессорное время короткой пробы (12 вариантов, 2 старта) с запасом ×1,5; "
                                  "фактическое даст jobs_l1_debug.json; сторож max_min и предохранитель раннера ограничивают перерасход",
                                  "раннер v2 - в ветке claude/lucid-allen-yvps5d; если к запуску он изменится, повторить plan",
                                  "окончательное слияние (merge.final в jobs_l1.json) масштабирует 50 отобранных на KV-1 и KV-6 повтором "
                                  "оптимизации (100 вариантов × 4 старта) внутри merge_l1.py, то есть на машине сессии, а не на AWS; "
                                  "в смете уровня 1 его нет"],
               how_to_regenerate="python3 routes/gtu/funnel/make_jobs_l1.py")
    with open(os.path.join(HERE, "READY_L1.json"), "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    print(f"READY_L1.json: ready={plan_ok}, уровни 0+1 ожидаемо {doc['estimate']['total_expected']} долл., верхняя граница "
          f"{doc['estimate']['total_upper_bound']} долл.")


if __name__ == "__main__":
    sys.exit(main())
