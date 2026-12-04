"""Воронка камеры сгорания KV, уровни 1-3, каналы и калибровка: пакеты задач раннера AWS, смета, проверка plan,
сводная смета против общего потолка 2000 долл. вместе с воронкой двигателя и другими пакетами трека.

Пишет: jobs_calib.json (эталон Sandia D до L1), jobs_l1_probe.json (проба L1: головка входов - по варианту каждой
схемы, до сходимости на одной машине), jobs_l1.json (L1, все варианты входов, --l1-shards частей), jobs_l2.json (L2:
элемент 3D с запасами; ожидающие - теплообмен стенки, распыл, каналы, топология, PRECCINSTA), jobs_l3.json (L3: LES
элемента с возбуждением и без), comb_budget_results.json (сводная смета). --only - какие пакеты собрать заново;
остальные входят в сводную смету с диска (так пакет, уже поставленный на AWS, не переписывается). Раннер читает только
defaults и jobs; блоки estimate, pending_jobs, merge, criteria, plan_check - для людей и сессии с ключами.

Основа сметы (каждое число - с источником):
  * время ячейки·итерации reactingFoam (без химии / с химией, GRI-Mech 3.0 + TDAC) - местная обкатка уровня 1
    (comb_l1_smoke_results.json; apt-1912, 4 общих ядра под нагрузкой 20-34 - оценка сверху для c7a);
  * размеры сеток L1 и пробы - генератор comb_cfd по каждой позиции входов l1_inputs_KV-3.json (ячейки на каждой
    нагрузке, труба, ячейка 100 % на medium; какие позиции считают medium - comb_l1.is_medium: n/grid_every позиций,
    поровну по частям); L2-L3 - comb_cfd / comb_cfd3d на 12 вариантах отбора comb_l0_debug_results.json;
  * время части L1 - модель пула comb_l1 (simulate_shard: medium первыми, ячейки 100 -> 50 -> 30 %, труба после своей
    ячейки 100 %) на 64 процессах c7a.16xlarge и на 32 физических ядрах запасного c7i.16xlarge (--workers cores);
    сторож машины - у каждой части свой (max_min задачи), comb_l1 --machine-min не начинает кейс после срока;
  * объём выгрузки - упаковка кейса (сетка и 13 полей - замер местного прогона) и урезанные журналы решателя
    (comb_l1.trim_log); второй проход несошедшихся - новый пакет с нуля, его смета - estimate.second_pass_from_scratch
    (не в сумме пакета);
  * цены: ожидаемая 0,7064 долл./ч (спот c7a.16xlarge us-east-1c, ledger.jsonl прогона 20261114T231610Z-9b64),
    планируемая 0,75 (верх диапазона задачи владельца 14.11.2026), верхняя граница - формула раннера
    (MaxPrice × (сторож + 10 мин)), её считает runner.py plan;
  * S3 0,023 долл./ГБ·мес, передача 0,09 долл./ГБ, gp3 0,08 долл./ГБ·мес, IPv4 0,005 долл./ч - Price List AWS
    (routes/gtu/platform/batch/aws_rates.toml).
AWS не вызывается. Запуск: python make_jobs_l123.py [--smoke-dir <папка кейсов обкатки>] [--only l1_probe,l1]
[--inputs l1_inputs_KV-3.json] [--l1-shards 25]
"""
import argparse, glob, json, math, os, re, statistics, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
GTU = os.path.dirname(HERE)
RUNNER = os.path.join(GTU, "platform", "aws", "runner.py")
LEDGER = os.path.join(GTU, "platform", "aws", "ledger.jsonl")
SMOKE = os.path.join(HERE, "comb_l1_smoke_results.json")
BUDGET = os.path.join(HERE, "comb_budget_results.json")
DATE = "2026-12-03"
sys.path.insert(0, HERE)

IMG = "opencfd/openfoam-default:2512"      # Docker Hub: тег 2512 от 23.01.2026, 0,48 ГБ (запрос API 14.11.2026)
CSETUP = ["apt-get update -q", "apt-get install -y -q --no-install-recommends python3 python3-numpy curl ca-certificates"]
PRICE = dict(expected=0.7064, planning=0.75)
ZONES = "us-east-1a=0.9554,us-east-1b=0.7478,us-east-1c=0.7064,us-east-1d=0.8576,us-east-1f=1.1804"
RATES = dict(s3_gb_month=0.023, transfer_gb=0.09, ebs_gb_month=0.08, ipv4_h=0.005)
VCPU = 64
SETUP_MIN, UPLOAD_MIN = 15.0, 8.0          # образ 0,48 ГБ + apt + клон; выгрузка (оценка; smoke2 - 61 с без пакетов)
ROOT_ENV = "export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"


def ceil5(x):
    return int(5 * math.ceil(x / 5.0))


# =========================================================================== основа: время и сетки
def smoke_timing(smoke_dir=None):
    """время ячейки·итерации из журналов местной обкатки (или из сохранённого comb_l1_smoke_results.json)"""
    if smoke_dir is None:
        return json.load(open(SMOKE, encoding="utf-8"))["timing"]
    rows = []
    for case in sorted(glob.glob(os.path.join(smoke_dir, "**", "case.json"), recursive=True)):
        d = os.path.dirname(case)
        desc = json.load(open(case, encoding="utf-8"))
        for ph in ("cold", "hot"):
            f = os.path.join(d, f"log.reactingFoam.{ph}")
            if not os.path.exists(f):
                continue
            t = open(f, errors="replace").read()
            et = [float(x) for x in re.findall(r"ExecutionTime = ([0-9.]+) s", t)]
            ti = [float(x) for x in re.findall(r"\nTime = ([0-9.]+)", t)]
            if len(et) > 20 and len(ti) > 20:
                n_it = ti[-1] - ti[9]
                rows.append(dict(case=os.path.relpath(d, smoke_dir), phase=ph, cells=desc["n_cells"], iters=n_it,
                                 cpu_s=et[-1] - et[9], s_per_cell_iter=(et[-1] - et[9]) / n_it / desc["n_cells"],
                                 ended=t.rstrip().endswith("End")))
    tc = [r["s_per_cell_iter"] for r in rows if r["phase"] == "cold"]
    th = [r["s_per_cell_iter"] for r in rows if r["phase"] == "hot"]
    return dict(rows=rows, cold_s_per_cell_iter=max(tc), hot_s_per_cell_iter=max(th),
                cold_median=statistics.median(tc), hot_median=statistics.median(th),
                rule="в смету - наибольшее по кейсам обкатки (между 10-й и последней итерацией журнала)")


def mesh_stats():
    """сетки генератора на вариантах отбора уровня 0 (comb_l0_debug_results.json, 12 вариантов)"""
    import prepare_l1 as P
    import comb_cfd as CF
    import comb_cfd3d as C3
    import comb_crn as CR
    full, compact, meta = P._rows_from([os.path.join(HERE, "comb_l0_debug_results.json")])
    sel = P.select(full, compact, 12)
    bc, K = CR.boundary(), CR.kin()
    ents = [P.entry(i, meta["n"], meta["seed"], "KV-3", bc, K, w, s, l0) for i, w, s, l0 in sel]
    out = dict(cell=[], cell_medium=[], liner=[], element3d_L2=[], element3d_L3_les=[], liner3d_cht=[], idx=[])
    with tempfile.TemporaryDirectory() as t:
        for e in ents:
            h = e["loads"][0]["hot_init"]
            fake = dict(T=h["T_eq"], Y=h["Y"], m_dot_can=(e["concept"]["a_pz"] * e["loads"][0]["W_air"]) / e["n_can"])
            out["idx"].append(e["idx"])
            out["cell"].append(CF.build_cell_case(e, 0, t + "/a")["n_cells"])
            out["cell_medium"].append(CF.build_cell_case(e, 0, t + "/b", "medium")["n_cells"])
            out["liner"].append(CF.build_liner_case(e, fake, t + "/c")["n_cells"])
            out["element3d_L2"].append(C3.build_element3d_case(e, 0, t + "/d")["n_cells"])
            out["element3d_L3_les"].append(C3.build_element3d_case(e, 0, t + "/e", "L3", length_frac=0.35)["n_cells"])
            out["liner3d_cht"].append(C3.build_liner3d_cht_case(e, fake, t + "/f")["n_cells"])
    return {k: (v if k == "idx" else dict(values=v, mean=statistics.fmean(v), max=max(v))) for k, v in out.items()}


# =========================================================================== пакеты
def money(machine_hours, gb_out, disk_gb, months=3.0):
    sp = machine_hours * PRICE["expected"]
    pl = machine_hours * PRICE["planning"]
    disk = machine_hours * disk_gb * RATES["ebs_gb_month"] / 730.0
    ip = machine_hours * RATES["ipv4_h"]
    s3 = gb_out * RATES["s3_gb_month"] * months
    tr = gb_out * RATES["transfer_gb"]
    return dict(spot_expected=sp, spot_planning=pl, disk=disk, ipv4=ip, s3_3months=s3, transfer_to_session=tr,
                total_expected=sp + disk + ip + s3 + tr, total_planning=pl + disk + ip + s3 + tr)


L1_INPUTS = os.path.join(HERE, "l1_inputs_KV-3.json")
PROBE_ITERS = dict(cold=1500, hot=7000, write=500)   # проба «до сходимости»: 1500 без химии + 7000 с химией в одном кейсе
SECOND_ITERS = PROBE_ITERS                            # второй проход несошедшихся - новый пакет с нуля, итерации пробы
FALLBACK_CORES = 32         # c7i.16xlarge: 64 потока на 32 физических ядрах (SMT); comb_l1 --workers cores берёт 32
#   (c7a.16xlarge: 1 vCPU = 1 физическое ядро, 64) - документация типов AWS, в этой среде не проверялось
# Упаковка кейса (comb_l1._pack): сетка, 13 полей последней записи, система - PACK_BASE_KB + PACK_KB_PER_KCELL на 1000
# ячеек: замер местного прогона 04.12.2026 (1912, вариант позиции 0, 30 + 30 итераций, 5 кейсов от 3 990 до 11 028
# ячеек: без журналов решателя 97,8 + 85,1 КБ на 1000 ячеек, разброс до 7 %), округлено вверх. Журналы решателя урезаны
# (comb_l1.trim_log): итераций - первые 5, каждая 250-я, последние 10 в каждой фазе; байт на итерацию - большее из
# двух замеров: без химии 2 916 (местный прогон, 30 итераций; замер проверки - 2 674), с химией 7 056 (замер проверки
# на горящем пламени; местный прогон, 30 итераций - 5 275); сжатие gzip - 6,9 (с химией; без химии 8,6)
LOG_B_PER_ITER = dict(cold=2916.0, hot=7056.0)
LOG_GZIP = 6.9
PACK_BASE_KB, PACK_KB_PER_KCELL = 100.0, 90.0


def l1_mesh(inputs=L1_INPUTS, grid_every=10, n=None):
    """сетки генератора comb_cfd по входам L1: на позицию - ячейки на каждой нагрузке, труба и ячейка 100 % на сетке
    medium (у каждой позиции: какие из них считают medium, решает comb_l1.is_medium по числу частей пакета); только
    число ячеек (blockMesh не нужен)"""
    import comb_cfd as CF
    data = json.load(open(inputs, encoding="utf-8"))
    ents = data["entries"][:n] if n else data["entries"]
    rows = []
    for pos, e in enumerate(ents):
        with tempfile.TemporaryDirectory() as t:
            cells = [CF.build_cell_case(e, li, f"{t}/c{li}")["n_cells"] for li in range(len(e["loads"]))]
            h = e["loads"][0]["hot_init"]
            fake = dict(T=h["T_eq"], Y=h["Y"], m_dot_can=(e["concept"]["a_pz"] * e["loads"][0]["W_air"]) / e["n_can"])
            liner = CF.build_liner_case(e, fake, t + "/l")["n_cells"]
            med = CF.build_cell_case(e, 0, t + "/m", "medium")["n_cells"] if grid_every else None
        rows.append(dict(pos=pos, idx=e["idx"], series=e.get("series"), cells=cells, liner=liner, medium=med))
    return dict(file=os.path.relpath(inputs, REPO), fingerprint=data["fingerprint"], schema=data.get("schema"),
                grid_every=grid_every, rows=rows)


def _mesh_rows_from_stats(MS, n, grid_every):
    """без файла входов - средние сетки mesh_stats (12 вариантов отладки v1), как до входов v2"""
    return [dict(pos=i, idx=None, cells=[MS["cell"]["mean"]] * 3, liner=MS["liner"]["mean"],
                 medium=MS["cell_medium"]["mean"] if grid_every else None) for i in range(n)]


def simulate_shard(rs, shards, grid_every, case_s, workers):
    """пул части как comb_l1.run: задачи в порядке comb_l1.task_order (medium, ячейки 100 -> 50 -> 30 %), труба
    подаётся в конец очереди, когда готова ячейка 100 % её позиции; workers процессов, FIFO -> время части, с"""
    import heapq
    import comb_l1 as L1
    q = []
    for r in rs:
        for li, c in enumerate(r["cells"]):
            q.append(((1, li, r["pos"]), ("cell", li, r["pos"]), case_s(c)))
        if r.get("medium") and L1.is_medium(r["pos"], shards, grid_every):
            q.append(((0, 0, r["pos"]), ("medium", 0, r["pos"]), case_s(r["medium"])))
    q = [(k, d) for _, k, d in sorted(q)]
    liner = {r["pos"]: case_s(r["liner"]) for r in rs}
    run, t, qi, end = [], 0.0, 0, 0.0
    while qi < len(q) or run:
        while qi < len(q) and len(run) < workers:
            k, d = q[qi]
            heapq.heappush(run, (t + d, k))
            qi += 1
        t, k = heapq.heappop(run)
        end = max(end, t)
        if k[0] == "cell" and k[1] == 0:
            q.append((("liner", 0, k[2]), liner[k[2]]))
    return end


def pack_mb(cells, it):
    """оценка упаковки кейса, МБ: сетка и поля по числу ячеек + урезанные журналы (LOG_*)"""
    lg = 0.0
    for ph in ("cold", "hot"):
        nb = it[ph]
        kept = min(nb, 5 + nb // 250 + 10)
        lg += kept * LOG_B_PER_ITER[ph]
    return (PACK_BASE_KB + PACK_KB_PER_KCELL * cells / 1000.0 + lg / LOG_GZIP / 1024.0) / 1024.0


def pkg_l1(T, mesh, n=500, shards=25, grid_every=10, inputs_rel="routes/gtu/combustor/l1_inputs_KV-3.json",
           prefix="comb-l1-p", iters=None, probe=False):
    """пакет L1 по сеткам входов (mesh - l1_mesh): части по позициям (i % shards == k), medium - comb_l1.is_medium;
    время части - модель пула comb_l1 (simulate_shard) на 64 процессах (c7a) и на FALLBACK_CORES (запасной c7i);
    сторож машины - у каждой части свой"""
    import comb_cfd as CF
    import comb_l1 as L1
    tc, th = T["cold_s_per_cell_iter"], T["hot_s_per_cell_iter"]
    it = dict(dict(cold=CF.ITERS["cold"], hot=CF.ITERS["hot"], write=CF.ITERS["write"]), **(iters or {}))
    case_s = lambda cells, i=it: cells * (i["cold"] * tc + i["hot"] * th)
    rows = mesh["rows"][:n]
    if len(rows) < n:
        raise SystemExit(f"во входах {len(rows)} позиций, пакету нужно {n}")
    med = lambda r: r["medium"] if r.get("medium") and L1.is_medium(r["pos"], shards, grid_every) else None
    per_shard = []
    for k in range(shards):
        rs = [r for r in rows if r["pos"] % shards == k]
        cpu = sum(sum(case_s(c) for c in r["cells"]) + case_s(r["liner"]) + (case_s(med(r)) if med(r) else 0.0)
                  for r in rs)
        crit = max(max(case_s(r["cells"][0]) + case_s(r["liner"]), max(case_s(c) for c in r["cells"]),
                       case_s(med(r)) if med(r) else 0.0) for r in rs)       # ячейка -> труба; medium
        m64 = simulate_shard(rs, shards, grid_every, case_s, VCPU)
        m32 = simulate_shard(rs, shards, grid_every, case_s, FALLBACK_CORES)
        comp_plan = 1.5 * max(m64, m32) / 60.0
        mm = ceil5(SETUP_MIN + comp_plan + UPLOAD_MIN)
        n_cases = sum(len(r["cells"]) + 1 + bool(med(r)) for r in rs)
        per_shard.append(dict(shard=k, variants=len(rs), cases=n_cases, medium=sum(1 for r in rs if med(r)),
                              cpu_s=cpu, critical_path_s=crit, pool_s_64=m64, pool_s_fallback=m32,
                              compute_min_expected=m64 / 60.0, compute_min_planning=comp_plan, max_min=mm,
                              outputs_mb=sum(pack_mb(c, it) for r in rs for c in r["cells"] + [r["liner"]]
                                             + ([med(r)] if med(r) else []))))
    mm_all = max(x["max_min"] for x in per_shard)
    max_case = max(max(max(case_s(c) for c in r["cells"]), case_s(r["liner"]),
                       0.5 * case_s(med(r)) if med(r) else 0.0) for r in rows)   # сторож medium - вдвое
    case_min = ceil5(1.5 * max_case / 60.0)
    extra = f" --iters {it['cold']},{it['hot']},{it['write']}" if iters else ""
    jobs = [dict(name=f"{prefix}{x['shard']:02d}" if shards > 1 else prefix, max_min=x["max_min"],
                 command=f"{ROOT_ENV}\npython3 -u routes/gtu/combustor/comb_l1.py --inputs {inputs_rel} --n {n} "
                         f"--shard {x['shard']} --shards {shards} --out \"$GTU_OUT\" --workers cores --grid-every "
                         f"{grid_every} --timeout-min {case_min} --machine-min {x['max_min']}{extra}")
            for x in per_shard]
    mh = sum(SETUP_MIN + x["compute_min_expected"] + UPLOAD_MIN for x in per_shard) / 60.0
    mh_plan = sum(SETUP_MIN + x["compute_min_planning"] + UPLOAD_MIN for x in per_shard) / 60.0
    n_cases = sum(x["cases"] for x in per_shard)
    gb = sum(x["outputs_mb"] for x in per_shard) / 1024.0
    st = lambda v: dict(n=len(v), mean=statistics.fmean(v), min=min(v), max=max(v)) if v else None
    summary = dict(cell=st([c for r in rows for c in r["cells"]]), liner=st([r["liner"] for r in rows]),
                   cell_medium=st([med(r) for r in rows if med(r)]),
                   medium_positions=[r["pos"] for r in rows if med(r)])
    # второй проход несошедшихся: продолжения с последней записи нет (упаковка - 13 полей из 60+, рабочие папки
    # удаляются, машина не читает S3), поэтому - новый пакет с нуля на итерациях пробы; доля - оценка
    sec_share = 0.3
    sec_var = [r for r in rows]
    per_var = statistics.fmean(sum(case_s(c, SECOND_ITERS) for c in r["cells"]) + case_s(r["liner"], SECOND_ITERS)
                               for r in sec_var)
    path_mean = statistics.fmean(case_s(r["cells"][0], SECOND_ITERS) + case_s(r["liner"], SECOND_ITERS) for r in sec_var)
    n_sec = int(round(sec_share * n))
    sh_sec = max(1, math.ceil(n_sec / 20))
    comp_sec = max(n_sec / sh_sec * per_var / VCPU, path_mean) / 60.0
    mh_sec = sh_sec * (SETUP_MIN + comp_sec + UPLOAD_MIN) / 60.0
    second = dict(share=sec_share, variants=n_sec, shards=sh_sec, iterations=SECOND_ITERS,
                  machine_hours_expected=mh_sec, usd=money(mh_sec, n_sec * 4 * pack_mb(4400, SECOND_ITERS) / 1024, 50),
                  note=("не входит в этот пакет и в его смету: второй проход несошедшихся - новый пакет с нуля "
                        "(1500 + 7000 итераций, по 20 вариантов на часть); продолжить «с последней записи» нельзя - в "
                        "упаковке 13 полей из 60+ последней записи, рабочие папки удаляются, машина не читает S3; доля "
                        "0,3 и сетки - средние по входам, оценка"))
    sm_med = summary["cell_medium"]
    est = dict(level="L1 (проба)" if probe else "L1", variants=n, shards=shards,
               variants_per_shard=max(x["variants"] for x in per_shard), cases=n_cases,
               cases_per_shard=max(x["cases"] for x in per_shard),
               s_per_cell_iter=dict(cold=tc, hot=th), iterations=it,
               mesh=dict(source=mesh.get("file"), inputs_fingerprint=mesh.get("fingerprint"), **summary),
               cpu_s_per_shard=dict(max=max(x["cpu_s"] for x in per_shard),
                                    mean=statistics.fmean(x["cpu_s"] for x in per_shard)),
               critical_path_s=max(x["critical_path_s"] for x in per_shard),
               critical_path_case=("medium" if sm_med and case_s(sm_med["max"]) >= max(x["critical_path_s"] for x in
                                                                                       per_shard) - 1e-6
                                   else "ячейка 100 % -> труба"),
               pool_s=dict(max_64=max(x["pool_s_64"] for x in per_shard),
                           max_fallback=max(x["pool_s_fallback"] for x in per_shard), fallback_workers=FALLBACK_CORES),
               max_case_s=max_case,
               compute_min=dict(expected_mean=statistics.fmean(x["compute_min_expected"] for x in per_shard),
                                expected_max=max(x["compute_min_expected"] for x in per_shard),
                                planning_max=max(x["compute_min_planning"] for x in per_shard)),
               setup_min=SETUP_MIN, upload_min=UPLOAD_MIN, max_min=mm_all,
               max_min_by_shard=[x["max_min"] for x in per_shard],
               case_timeout_min=case_min, core_hours=sum(x["cpu_s"] for x in per_shard) / 3600,
               machine_hours=dict(expected=mh, planning=mh_plan), outputs_gb=gb,
               outputs_rule=("упаковка кейса: сетка, 13 полей, система - замер; журналы решателя урезаны comb_l1.trim_log "
                             "(первые 5 итераций фазы, каждая 250-я, последние 10); сбор раннера скачивает весь префикс"),
               usd=money(mh, gb, 50), usd_planning_hours=money(mh_plan, gb, 50)["total_planning"],
               second_pass_from_scratch=second,
               per_shard=[{k: (round(v, 1) if isinstance(v, float) else v) for k, v in x.items()} for x in per_shard],
               rule="кейс - одно ядро; часть - пул comb_l1 (medium первыми, затем ячейки 100 -> 50 -> 30 %, труба после "
                    "своей ячейки 100 %); время части - модель пула (simulate_shard) на 64 процессах (c7a.16xlarge); "
                    "запасной c7i.16xlarge - 32 физических ядра (--workers cores): срок сторожа части = подготовка + "
                    "1,5 × max(пул на 64, пул на 32) + выгрузка, у каждой части свой (max_min задачи); сторож кейса - "
                    "1,5 × самого долгого кейса (medium - вдвое), не дальше срока машины (--machine-min)")
    defaults = dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=50,
                    max_min=mm_all, container=IMG, container_setup=CSETUP)
    if probe:
        pk = dict(_comment="Проба уровня 1 (README, «Что сделать до пакета L1», п. 2): головка файла входов - по варианту "
                           "каждой схемы v2 и деление «каналы», до сходимости на v2512 на одной машине. Раннер берёт только "
                           "defaults и jobs. Перед запуском: эталон Sandia D пройден (jobs_calib.json), l1_inputs_KV-3.json "
                           "в ветке. Сгенерировано make_jobs_l123.py.",
                  defaults=defaults, jobs=jobs,
                  merge=dict(where="сессия с ключами после run (или collect), Python с cantera==3.2.0",
                             commands=[f"python3 routes/gtu/combustor/merge_l1.py routes/gtu/platform/aws/runs/<run_id> "
                                       f"--inputs {inputs_rel} --out routes/gtu/combustor/comb_l1_probe_KV-3_results.json"],
                             expect=f"полнота True, строк {n} из {n}; counts.cases: у каждой позиции труба liner_100_coarse "
                                    f"со статусом ok"),
                  criteria=dict(before_run=True, status="критерии проекта (оценка), записаны до прогона",
                                pass_if=["у каждого варианта сошлись ячейки 100/50/30 % и труба 100 % (comb_post: между "
                                         "двумя последними записями T < 0,2 %, NOx < 5 %, CO < 10 %, баланс массы < 1 %)",
                                         "нет решателя, упавшего с химией или без, нет сторожа кейса и срока машины, часть "
                                         "дошла до конца (finished = true)",
                                         "ячейка 100 % на сетке medium (позиция 0): разница NOx coarse/medium записана"],
                                then="все сошлись - jobs_l1.json; не сошёлся хоть один - правка шаблона (comb_cfd), "
                                     "не пакет (README, «Критерии прохода», п. 3)"),
                  estimate=est)
        return pk
    pk = dict(_comment="Уровень 1 воронки камеры KV-3 (README, «Уровень 1»). Раннер берёт только defaults и jobs (max_min - у "
                       "каждой части свой). Перед запуском: эталон Sandia D пройден (jobs_calib.json), проба сошлась "
                       "(jobs_l1_probe.json), l1_inputs_KV-3.json в ветке (prepare_l1.py по итогам слияния уровня 0 v2). "
                       "Сгенерировано make_jobs_l123.py.",
              defaults=defaults, jobs=jobs,
              merge=dict(where="сессия с ключами после run (или collect), Python с cantera==3.2.0",
                         commands=[f"python3 routes/gtu/combustor/merge_l1.py routes/gtu/platform/aws/runs/<run_id> --inputs "
                                   f"{inputs_rel} --out routes/gtu/combustor/comb_l1_KV-3_results.json"],
                         expect=f"полнота True, строк {n} из {n}; код 2 - потеря части, часть не дошла до конца "
                                f"(finished = false) или чужой отпечаток: разбор, не публикация",
                         download=f"сбор раннера скачивает весь префикс прогона: около {gb:.1f} ГБ (оценка outputs_gb) - "
                                  f"проверить место на диске сессии до run"),
              estimate=est)
    return pk


def pkg_l2(T, MS, n=30, shards=30, np_=16):
    per = math.ceil(n / shards)
    tc, th = T["cold_s_per_cell_iter"], T["hot_s_per_cell_iter"]
    base = lambda c: c * (800 * tc + 3500 * th)
    rst = lambda c: c * 1500 * th
    m, mx = MS["element3d_L2"]["mean"], MS["element3d_L2"]["max"]
    eff = 0.8                                                  # параллельная эффективность 16 ядер на кейс (оценка)
    lbo = lambda c: base(c) + 5 * rst(c)
    fb = lambda c: base(c) + 4 * rst(c)
    cpu_var = 2 * base(m) + lbo(m) + fb(m)
    cpu = per * cpu_var / eff
    crit = lbo(mx) / np_ / eff
    comp_exp = max(cpu / VCPU, lbo(m) / np_ / eff) / 60.0
    comp_plan = 1.5 * max(cpu / VCPU, crit) / 60.0
    mm = min(720, ceil5(SETUP_MIN + comp_plan + UPLOAD_MIN))
    jobs = [dict(name=f"comb-l2-p{k:02d}",
                 command=f"{ROOT_ENV}\npython3 -u routes/gtu/combustor/comb_l23.py --level L2 --inputs routes/gtu/combustor/"
                         f"l2_inputs_KV-3.json --n {n} --shard {k} --shards {shards} --out \"$GTU_OUT\" --np {np_} "
                         f"--workers \"$NPROC\" --timeout-min {int(0.9 * mm)}") for k in range(shards)]
    mh = shards * (SETUP_MIN + comp_exp + UPLOAD_MIN) / 60.0
    mh_plan = shards * (SETUP_MIN + comp_plan + UPLOAD_MIN) / 60.0
    gb = shards * per * 4 * 5e-3
    est = dict(level="L2 (элемент 3D: 100/50/30 %, цепочки запаса по срыву и проскоку)", variants=n, shards=shards,
               np_per_case=np_, parallel_eff=eff, mean_cells=m, max_cells=mx, cpu_s_per_variant=cpu_var / eff,
               compute_min=dict(expected=comp_exp, planning=comp_plan), max_min=mm, core_hours=shards * cpu / 3600,
               machine_hours=dict(expected=mh, planning=mh_plan), outputs_gb=gb, usd=money(mh, gb, 80),
               usd_planning_hours=money(mh_plan, gb, 80)["total_planning"])
    # ожидающие (не готовы к запуску) - со сметой
    cht_core_h = n * MS["liner3d_cht"]["mean"] * 4000 * th * 1.2 / 3600
    spray_core_h = n * 2 * m * 3000 * th * 3.0 / 3600
    act_core_h = 0.3 * shards * cpu / 3600 + 0.07 * 0.0
    pend = [dict(name="comb-l2-cht", what="сектор трубы с теплообменом стенки, chtMultiRegionFoam, 40 вариантов",
                 ready="сетка и области - готово и проверено на apt-1912 (comb_cfd3d.build_liner3d_cht_case, Allmesh: "
                       "газ 73 356 ячеек, стенка 6 504, входы разбавления и охлаждения); НЕ готово: словари областей "
                       "(constant/gas, constant/solid, 0/gas, 0/solid, regionProperties), свойства печатного сплава k(T), cp(T)",
                 core_hours=cht_core_h, basis="40 × средняя сетка × 4000 итераций × 1,2·t_хим (оценка)"),
            dict(name="comb-l2-spray", what="распыл дизеля sprayFoam, элемент 3D, 100 и 50 %",
                 ready="НЕ готово: механизм н-додекана Reitz в формате OpenFOAM (yaml2ck -> chemkinToFoam с правками навыка), "
                       "словари облака (comb_cfd3d.spray_dicts - шаблон)",
                 core_hours=spray_core_h, basis="40 × 2 × средняя сетка × 3000 итераций × 3·t_хим (механизм 100 веществ, оценка)"),
            dict(name="comb-l2-active", what="активный дорасчёт: 3 порции по 12 точек (l2_active.py) -> L1 + L2",
                 ready="связка проверена (l2_active.py --check-plumbing); запуск - после L1",
                 core_hours=act_core_h, basis="30 % счёта L2 (оценка)")]
    pk = dict(_comment="Уровень 2 воронки камеры KV-3 (README, «Уровень 2»). Раннер берёт только defaults и jobs; "
                       "pending_jobs - не готовы к запуску (что дописать - поле ready). Перед запуском: l2_inputs_KV-3.json "
                       "(merge_l1 -> select_l2) в ветке. Сгенерировано make_jobs_l123.py.",
              defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=80,
                            max_min=mm, container=IMG, container_setup=CSETUP),
              jobs=jobs, pending_jobs=pend, estimate=est)
    return pk


def pkg_l3(T, MS, n=5, np_=64):
    th = T["hot_s_per_cell_iter"]
    m, mx = MS["element3d_L3_les"]["mean"], MS["element3d_L3_les"]["max"]
    steps = 50000                                              # 14 времён протекания зоны пламени при Co 0,5 (оценка)
    s_step = 1.5 * th                                          # PIMPLE 3 коррекции против 2 в RANS (оценка)
    eff = 0.75
    run_s = lambda c: c * steps * s_step / eff
    comp_plan_min = min(700.0, 1.3 * run_s(m) / np_ / 60.0)
    mm = min(720, ceil5(SETUP_MIN + comp_plan_min + UPLOAD_MIN))
    shards = 2 * n                                             # задача = вариант × вид (собственный режим, возбуждение)
    jobs = [dict(name=f"comb-l3-p{k:02d}",
                 command=f"{ROOT_ENV}\npython3 -u routes/gtu/combustor/comb_l23.py --level L3 --inputs routes/gtu/combustor/"
                         f"l3_inputs_KV-3.json --n {n} --shard {k} --shards {shards} --out \"$GTU_OUT\" --np {np_} "
                         f"--workers {np_} --timeout-min {int(0.95 * mm)}") for k in range(shards)]
    core_h = n * 2 * run_s(m) / 3600
    mh = n * 2 * (run_s(m) / np_ / 3600 * (VCPU / np_) ** 0 + (SETUP_MIN + UPLOAD_MIN) / 60.0)
    gb = n * 2 * 0.2
    pre_core_h = 1.0e6 * 45000 * s_step / eff / 3600
    est = dict(level="L3 (LES элемента: собственный режим и с возбуждением)", variants=n, np_per_case=np_, steps=steps,
               s_per_cell_step=s_step, parallel_eff=eff, mean_cells=m, max_cells=mx, core_hours=core_h,
               max_min=mm, machine_hours=dict(expected=mh, planning=1.5 * mh), outputs_gb=gb, usd=money(mh, gb, 100),
               usd_planning_hours=money(1.5 * mh, gb, 100)["total_planning"],
               note="задача - один кейс (вариант × вид) на всех 64 ядрах машины; кейс должен уложиться в сторож 720 мин "
                    "(машина не читает S3 - продолжения с контрольной точки на другой машине нет); сторож 720 мин - если LES не уложится, раннер "
                    "получит код 124: продолжение с последней записи вторым пакетом (контрольные точки в $GTU_OUT)",
               session_side=["comb_acoustic.py: сеть элементов с F(ω) из LES (identify_ftf) - секунды",
                             "CalculiX: прочность и ползучесть картриджа (навык calculix-rotor) - минуты, AWS не нужен"])
    pend = [dict(name="calib-preccinsta-les", what="эталон PRECCINSTA (LES), устойчивый и неустойчивый режимы",
                 ready="НЕ готово: геометрия (по Meier et al., 2007 - не открыт) и данные DLR/TNF не загружены",
                 core_hours=2 * pre_core_h, basis="1 млн ячеек × 45 000 шагов × 1,5·t_хим / 0,75 на режим (оценка)")]
    pk = dict(_comment="Уровень 3 воронки камеры KV-3 (README, «Уровень 3»). Раннер берёт только defaults и jobs. Перед "
                       "запуском: PRECCINSTA пройден (pending), l3_inputs_KV-3.json (3-5 лучших L2) в ветке.",
              defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=100,
                            max_min=mm, container=IMG, container_setup=CSETUP),
              jobs=jobs, pending_jobs=pend, estimate=est)
    return pk


def pkg_calib(T):
    th, tc = T["hot_s_per_cell_iter"], T["cold_s_per_cell_iter"]
    cells = 5 * 20 + 5 * 20 + 5 * 70 + 1 * 70 + 5 * 70 + 60 * 70     # blockMeshDict SandiaD_LTS v2512 (подсчёт по блокам)
    cpu = cells * (1500 * tc + 3500 * th)
    mm = ceil5(SETUP_MIN + 3 * cpu / 60.0 + UPLOAD_MIN)
    jobs = [dict(name="calib-sandiaD", max_min=mm,
                 command="bash routes/gtu/combustor/cfd/calib_sandiaD.sh 1.44 &\nbash routes/gtu/combustor/cfd/calib_sandiaD.sh 1.6 &\nwait")]
    mh = (SETUP_MIN + cpu / 60.0 + UPLOAD_MIN) / 60.0
    est = dict(cells=cells, cpu_s_per_case=cpu, cases=2, max_min=mm, machine_hours=dict(expected=mh, planning=3 * mh),
               usd=money(mh, 0.05, 30))
    crit = dict(sandiaD=dict(
        before_run=True, status="критерии проекта (оценка), записаны до прогона; данные TNF - загрузить (tnfworkshop.org)",
        stations="ось и радиальные профили z/D = 7,5; 15; 30; 45; 60; 75 (sampleDict учебника)",
        pass_if=["T на оси: положение максимума в пределах ±10 % по z/D, величина максимума ±100 K",
                 "радиальные профили T и доли смешения на z/D = 15, 30, 45: СКО отклонения ≤ 10 % максимума профиля",
                 "CO: максимум профиля в пределах множителя 1,5",
                 "NO на z/D = 30-60: в пределах множителя 2 (RANS + EDC обычно завышает - по выдержке поиска)"],
        then="тот же отклонение - в results-JSON L1 рядом с числами камеры; не прошёл - L1 не запускается, разбор моделей "
             "(C1 1,6; PaSR вместо EDC)"),
        preccinsta=dict(
        status="критерии проекта (оценка); данные DLR (Meier et al., Combust. Flame 150, 2007 - по выдержке поиска)",
        pass_if=["средние скорости на высотах 1,5; 5; 10; 20; 30 мм над срезом: отклонение ≤ 15 % наибольшей скорости",
                 "длина внутренней зоны обратного тока ±15 %",
                 "неустойчивый режим (φ 0,70, 25,1 кВт): частота автоколебаний ±10 %, размах - тот же порядок"],
        then="не прошёл - LES уровня 3 и сеть элементов не публикуются, только тренды"))
    pk = dict(_comment="Калибровка до перебора (README, «Калибровка»): Sandia D (RANS) - ворота уровня 1. Та же версия "
                       "OpenFOAM и модели, что кейсы L1. Сгенерировано make_jobs_l123.py.",
              defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=30,
                            max_min=mm, container=IMG, container_setup=CSETUP),
              jobs=jobs, criteria=crit, estimate=est)
    return pk


# =========================================================================== plan и сводная смета
def plan(path):
    r = subprocess.run([sys.executable, RUNNER, "plan", path, "--assume-price", str(PRICE["planning"]),
                        "--assume-zone-prices", ZONES], capture_output=True, text=True, cwd=REPO, timeout=900)
    txt = r.stdout + r.stderr
    m = re.search(r"прогноз пакета ([0-9.]+) долл", txt)
    sp = re.search(r"израсходовано ([0-9.]+)", txt)
    return dict(command=f"python3 routes/gtu/platform/aws/runner.py plan {os.path.relpath(path, REPO)} --assume-price "
                        f"{PRICE['planning']} --assume-zone-prices {ZONES}",
                exit_code=r.returncode, forecast_usd=float(m.group(1)) if m else None,
                spent_in_ledger=float(sp.group(1)) if sp else None,
                lines=[ln for ln in txt.splitlines() if ln.startswith("[") and ("бюджет" in ln or "план" in ln
                                                                                or "внимание" in ln)][-6:])


def _get(d, path):
    for k in path:
        d = d[k]
    return d


def other_packages():
    """сметы других пакетов трека в репозитории (тот же потолок)"""
    out = []
    spec = [
        ("воронка двигателя L0, отладка (запущен 14.11.2026)", "funnel/jobs_l0_debug.json",
         ["estimate", "usd", "total_expected"], ["estimate", "upper_bound_usd"], "расход уже в ledger.jsonl"),
        ("воронка двигателя L0, полный (запущен 14.11.2026)", "funnel/jobs_l0.json",
         ["estimate", "usd", "total_expected"], ["estimate", "upper_bound_usd"], "расход уже в ledger.jsonl"),
        ("камера L0, N = 262 144 (jobs_aws_comb_l0.json)", "combustor/jobs_aws_comb_l0.json",
         ["estimate", "usd", "total_expected_spot_0_706"], ["plan_check", "forecast_usd"], "альтернатива jobs_l0.json"),
        ("камера L0, N = 30 000 (jobs_l0.json)", "combustor/jobs_l0.json", None, ["estimate", "plan", 0, "forecast_usd"],
         "альтернатива jobs_aws_comb_l0.json; в сводную - большее из двух"),
        ("SU2 KV-3, пробный", "platform/su2/jobs_aws_su2_kv3_smoke.json", ["estimate", "usd", "total_expected"],
         ["estimate", "upper_bound_usd"], ""),
        ("SU2 KV-3, medium", "platform/su2/jobs_aws_su2_kv3.json", ["estimate", "usd", "total_expected"],
         ["estimate", "upper_bound_usd"], ""),
        ("SU2 KV-3, fine", "platform/su2/jobs_aws_su2_kv3_fine.json", ["estimate", "usd", "total_expected"],
         ["estimate", "upper_bound_usd"], "")]
    for name, f, pe, pu, note in spec:
        p = os.path.join(GTU, f)
        if not os.path.exists(p):
            continue
        d = json.load(open(p, encoding="utf-8"))
        exp = up = None
        try:
            exp = _get(d, pe) if pe else None
        except (KeyError, IndexError, TypeError):
            pass
        try:
            up = _get(d, pu)
        except (KeyError, IndexError, TypeError):
            pass
        out.append(dict(name=name, file=f"routes/gtu/{f}", expected_usd=exp, upper_usd=up, note=note))
    return out


PKG_FILES = dict(calib="jobs_calib.json", l1_probe="jobs_l1_probe.json", l1="jobs_l1.json", l2="jobs_l2.json",
                 l3="jobs_l3.json")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--smoke-dir", help="папка кейсов местной обкатки L1 (журналы reactingFoam) - обновить время")
    ap.add_argument("--only", default=",".join(PKG_FILES),
                    help="какие пакеты собрать заново (calib,l1_probe,l1,l2,l3); остальные в сводную смету - с диска")
    ap.add_argument("--inputs", default=L1_INPUTS, help="входы L1 (prepare_l1.py) - сетки для смет L1 и пробы")
    ap.add_argument("--l1-n", type=int, default=None, help="вариантов L1 (по умолчанию - все во входах)")
    ap.add_argument("--l1-shards", type=int, default=25, help="частей L1 (README: 25)")
    ap.add_argument("--probe-n", type=int, default=None, help="вариантов пробы (по умолчанию - probe_head.n входов)")
    ap.add_argument("--grid-every", type=int, default=10)
    a = ap.parse_args(argv)
    only = [x.strip() for x in a.only.split(",") if x.strip()]
    bad = set(only) - set(PKG_FILES)
    if bad:
        ap.error(f"неизвестные пакеты: {sorted(bad)}")
    T = smoke_timing(a.smoke_dir)
    if a.smoke_dir:
        sm = json.load(open(SMOKE, encoding="utf-8")) if os.path.exists(SMOKE) else {}
        sm["timing"] = T
        json.dump(sm, open(SMOKE, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    MS = mesh_stats() if {"l2", "l3"} & set(only) or not os.path.exists(a.inputs) else None
    pk = {}
    if {"l1", "l1_probe"} & set(only):
        inp_rel = os.path.relpath(os.path.abspath(a.inputs), REPO)
        if os.path.exists(a.inputs):
            data = json.load(open(a.inputs, encoding="utf-8"))
            n1 = a.l1_n or len(data["entries"])
            mesh = l1_mesh(a.inputs, a.grid_every, n1)
            npb = a.probe_n or (data.get("probe_head") or {}).get("n")
        else:                                                   # нет входов - средние сетки отладки v1 (как раньше)
            n1, npb = a.l1_n or 500, a.probe_n
            mesh = dict(file=None, fingerprint=None, rows=_mesh_rows_from_stats(MS, n1, a.grid_every))
        if "l1" in only:
            pk["l1"] = pkg_l1(T, mesh, n1, a.l1_shards, a.grid_every, inp_rel)
        if "l1_probe" in only:
            if not npb:
                ap.error("нет головки пробы во входах (probe_head) - задать --probe-n")
            pmesh = dict(mesh, rows=mesh["rows"][:npb])
            pk["l1_probe"] = pkg_l1(T, pmesh, npb, 1, a.grid_every, inp_rel, prefix="comb-l1-probe", iters=PROBE_ITERS,
                                    probe=True)
    if "calib" in only:
        pk["calib"] = pkg_calib(T)
    if "l2" in only:
        pk["l2"] = pkg_l2(T, MS)
    if "l3" in only:
        pk["l3"] = pkg_l3(T, MS)
    files = PKG_FILES
    checks = {}
    for k, p in pk.items():
        path = os.path.join(HERE, files[k])
        json.dump(p, open(path, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        checks[k] = plan(path)
        p["plan_check"] = checks[k]
        json.dump(p, open(path, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    for k in files:                                             # не собранные заново - с диска (их plan_check)
        if k not in pk and os.path.exists(os.path.join(HERE, files[k])):
            pk[k] = json.load(open(os.path.join(HERE, files[k]), encoding="utf-8"))
            checks[k] = pk[k]["plan_check"]
    if MS is None:                                              # сетки L2-L3 - из прежней сводной сметы
        MS = (json.load(open(BUDGET, encoding="utf-8")) if os.path.exists(BUDGET) else {}).get("mesh_stats", {})
    MS = dict(MS, l1_inputs=(pk.get("l1") or {}).get("estimate", {}).get("mesh"))
    ch = json.load(open(os.path.join(HERE, "channels_plan_results.json"), encoding="utf-8"))
    rows = []
    for k in [x for x in files if x in pk]:
        e = pk[k]["estimate"]
        u = e["usd"]
        rows.append(dict(item=f"камера {k.upper()}", file=f"routes/gtu/combustor/{files[k]}", expected_usd=u["total_expected"],
                         planning_usd=e.get("usd_planning_hours", u["total_planning"]), upper_runner_usd=checks[k]["forecast_usd"],
                         plan_exit_code=checks[k]["exit_code"]))
        for pj in pk[k].get("pending_jobs", []):
            mh = pj["core_hours"] / VCPU
            rows.append(dict(item=f"камера {k.upper()} - {pj['name']} (не готово к запуску)", expected_usd=mh * PRICE["expected"],
                             planning_usd=1.5 * mh * PRICE["planning"], upper_runner_usd=None, basis=pj["basis"]))
    for x in ch["channels"] + ch["topology"]:
        rows.append(dict(item=f"каналы/печать - {x['id']} (постановка, сетки не готовы)", expected_usd=x["usd_expected"],
                         planning_usd=x["usd_planning"], upper_runner_usd=None, basis=x["basis"]))
    others = other_packages()
    comb_l0_upper = max([o["upper_usd"] or 0 for o in others if o["name"].startswith("камера L0")] or [0])
    other_upper = sum((o["upper_usd"] or 0) for o in others if not o["name"].startswith("камера L0")) + comb_l0_upper
    other_exp = sum((o["expected_usd"] or 0) for o in others if not o["name"].startswith("камера L0")) + \
        max([o["expected_usd"] or 0 for o in others if o["name"].startswith("камера L0")] or [0])
    spent = max([c["spent_in_ledger"] or 0.0 for c in checks.values()] or [0.0])
    comb_exp = sum(r["expected_usd"] for r in rows)
    comb_plan = sum(r["planning_usd"] for r in rows)
    comb_upper = sum((r["upper_runner_usd"] or r["planning_usd"]) for r in rows)
    total_upper = spent + comb_upper + other_upper
    stops = [
        "0. Перед всем: runner.py plan каждого файла (сделано - plan_check), ветка запушена, ledger.jsonl закоммичен",
        "1. jobs_calib.json (Sandia D): не прошёл критерии - стоп, разбор моделей; уровень 1 не запускается",
        "1а. jobs_l1_probe.json (головка входов: по варианту каждой схемы v2 и деление «каналы») до сходимости на v2512: "
        "не сошёлся хоть один - правка шаблона, не пакет",
        "2. jobs_l1.json: до запуска prepare_l1.py по итогам слияния уровня 0 v2 (l1_inputs_KV-3.json в ветке); после - "
        "merge_l1.py: полнота 500/500, флаги сверки Cantera < 10 % вариантов, сходимость > 70 % кейсов; иначе - стоп "
        "(разбор; второй проход несошедшихся - новый пакет с нуля, смета - estimate.second_pass_from_scratch)",
        "3. отчёт раннера после каждых 500 долл. общего расхода - решение владельца о продолжении",
        "4. jobs_l2.json: отбор select_l2 (40) + активный дорасчёт; проход L2 - запас по срыву ≥ 1,5 и H2 ≥ 0,3 по объёму "
        "без проскока при выполненных NOx/CO; меньше 3 вариантов прошли - стоп и пересмотр схем (уровень 0)",
        "5. PRECCINSTA (pending) пройден - только тогда jobs_l3.json (3-5 вариантов)",
        "6. L3: размах пульсаций ≤ 1 % p3 (targets.json) по LES и рост мод сети элементов ≤ 0 с F(ω) из LES; "
        "стенка ≤ 1173 K и ресурс 30 000 ч по CalculiX - кандидат в стенд"]
    res = dict(title="Сводная смета воронки камеры KV-3 (уровни 1-3, каналы, калибровка) против общего потолка AWS",
               method="машино-часы × цена спота c7a.16xlarge + диск + IPv4 + хранение S3 + передача; верхняя граница - "
                      "прогноз runner.py plan (MaxPrice × (сторож + 10 мин)); другие пакеты - их поля estimate",
               software=f"python {sys.version.split()[0]}; runner.py plan", date=DATE,
               status="смета - оценка; эталон Sandia D поставлен на AWS 03.12.2026 (итог не получен), пакеты уровней 1-3 "
                      "не запускались",
               inputs=[dict(file="routes/gtu/combustor/comb_l1_smoke_results.json", field="timing", used=dict(
                   cold=T["cold_s_per_cell_iter"], hot=T["hot_s_per_cell_iter"])),
                       dict(file="routes/gtu/platform/aws/ledger.jsonl", field="израсходовано (строка plan)", used=spent),
                       dict(file="routes/gtu/platform/batch/aws_rates.toml", field="s3, transfer, ebs, ipv4", used=RATES),
                       dict(file="routes/gtu/combustor/channels_plan_results.json", field="channels, topology")],
               prices=dict(PRICE, zones=ZONES, basis="0,7064 - us-east-1c (ledger 20261114T231610Z-9b64); 0,75 - верх "
                                                     "диапазона задачи владельца; зоны - ledger того же прогона"),
               mesh_stats=MS, timing=T, combustor_rows=rows, other_packages=others,
               totals=dict(spent_ledger=spent, combustor_expected=comb_exp, combustor_planning=comb_plan,
                           combustor_upper=comb_upper, other_expected=other_exp, other_upper=other_upper,
                           all_upper=total_upper, ceiling=2000.0, headroom_upper=2000.0 - total_upper,
                           share_upper=total_upper / 2000.0,
                           engine_funnel_L1plus="сметы уровней 1+ воронки двигателя в репозитории нет; должна уложиться "
                                                "в headroom_upper"),
               run_order=stops)
    json.dump(res, open(BUDGET, "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
    print(json.dumps({k: (round(v, 2) if isinstance(v, float) else v) for k, v in res["totals"].items()}, ensure_ascii=False))
    for k, c in checks.items():
        print(k, "plan код", c["exit_code"], "прогноз", c["forecast_usd"], "(заново)" if k in only else "(с диска)")
    return 0 if all(checks[k]["exit_code"] == 0 for k in only if k in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
