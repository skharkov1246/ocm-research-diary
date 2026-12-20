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
  * размеры сеток L1 и пробы - генератор comb_cfd по каждой позиции входов l1_inputs_KV-3_from_parts.json (решение
    владельца 04.12.2026: вход L1 - отбор по полным частям L0 v2; ячейки на каждой нагрузке, труба, ячейка 100 % на
    medium; какие позиции считают medium - comb_l1.is_medium: n/grid_every позиций, поровну по частям); L2-L3 -
    comb_cfd / comb_cfd3d на 12 вариантах отбора comb_l0_debug_results.json;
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
Ворота L1 (пакеты jobs_l1_probe.json и jobs_l1.json): вердикт пакета калибровки Sandia D v2 «L1 разрешён»
(sandiaD_check.py) - l1_gate.py, код 0; на машине - первая строка команды (не прошли ворота - задача кончается кодом
ворот до первого кейса), в сессии - до runner.py run. Код и вход закреплены суммами sha256: первая строка
container_setup сверяет их с клоном ветки (как у пакетов воронки двигателя) - после правки закреплённого файла пакет
пересобрать. Собирать в чистой копии HEAD (git worktree add --detach), чтобы суммы были суммами закоммиченного кода.
Вердикт v2 привязан к sha256 всего jobs_calib_v2.json (в нём и plan_check с расходом из ledger.jsonl): после прогона v2
этот файл не пересобирать - смету и пакеты L1 обновлять --only l1_probe,l1; пересборка calib_v2 (в том числе по
умолчанию, без --only) отказывает, пока в calib_aws/ лежит вердикт по нынешним байтам файла (--force-calib-v2 - снять
отказ, после этого вердикт пересчитать: иначе ворота L1 - код 63).
Калибровка v3 (README камеры, «Калибровка v3»): jobs_calib_v3_probe.json (волна 0), jobs_calib_v3a.json (волна A -
отбор, правило screen_rule), jobs_calib_v3b.json (волна B - только --only calib_v3b --screen <sandiaD_screen_results.json>
при решении отбора go и с решением владельца по вопросу 3 - --wedge-decision exclude|keep, иначе отказ); ставки -
вердикт v2 21fe (v3_timing: медиана - ожидание, максимум - планирование), сроки - планирование × 1,2; plan - по
регионам США (plan_us). План v3, по которому уже есть итог сверки, не пересобирается
(--force-calib-v3). Проба 2 (после срыва c5d5) - jobs_calib_v3_probe2.json (--only calib_v3_probe2): ставка - сводка
calib_aws/20261206T223201Z-c5d5/c5d5_summary.json (нет сводки - отказ «сводки c5d5 нет»), ворота и правило волны A -
sandiaD_probe_digest.py; jobs_calib_v3_probe.json - запись прогона c5d5, не пересобирается (--force-calib-v3). Пробы
v3 - только явным --only.
AWS не вызывается. Запуск: python make_jobs_l123.py [--smoke-dir <папка кейсов обкатки>] [--only l1_probe,l1]
[--inputs l1_inputs_KV-3_from_parts.json] [--l1-shards 25] [--gate-verdict <вердикт v2>] [--force-calib-v2]
[--only calib_v3b --screen <итог отбора> --wedge-decision exclude|keep] [--force-calib-v3]
"""
import argparse, glob, json, math, os, re, statistics, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
GTU = os.path.dirname(HERE)
RUNNER = os.path.join(GTU, "platform", "aws", "runner.py")
LEDGER = os.path.join(GTU, "platform", "aws", "ledger.jsonl")
SMOKE = os.path.join(HERE, "comb_l1_smoke_results.json")
BUDGET = os.path.join(HERE, "comb_budget_results.json")
DATE = "2026-12-04"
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


# вход L1 - решение владельца 04.12.2026 (README трека, «Решения 04.12.2026»): отбор по полным частям L0 v2 (prepare_l1.py
# «из частей», прогон ee95). Прежний вход по итогам слияния - L1_INPUTS_MERGED: в пакеты не идёт, для сравнения
L1_INPUTS = os.path.join(HERE, "l1_inputs_KV-3_from_parts.json")
L1_INPUTS_MERGED = os.path.join(HERE, "l1_inputs_KV-3.json")
GATE = "routes/gtu/combustor/l1_gate.py"
# файлы, чьи sha256 первая строка container_setup сверяет с клоном ветки: код кейса (то же, что comb_l1.code_hash), ворота
# и сверка Sandia D, которой ворота читают шаблон L1 (sandiaD_check.l1_template / l1_changes); вход - отдельно (pins)
L1_PINNED_CODE = ("routes/gtu/combustor/comb_l1.py", "routes/gtu/combustor/comb_cfd.py", "routes/gtu/combustor/comb_post.py",
                  "routes/gtu/combustor/cfd/foam/reactionsGRI", "routes/gtu/combustor/cfd/foam/thermo.compressibleGasGRI",
                  "routes/gtu/combustor/cfd/foam/radiationProperties", GATE, "routes/gtu/combustor/sandiaD_check.py",
                  "routes/gtu/combustor/sandiaD_check3.py", "routes/gtu/combustor/cfd/sandiaD_inlet.py",
                  "routes/gtu/combustor/cfd/sandiaD_mesh.py")
# sandiaD_check3.py (и его sandiaD_inlet.py, sandiaD_mesh.py) - ворота по вердикту v3 (l1_gate.py, план v3b)
# проверка сеток входа (blockMesh + checkMesh, OpenFOAM 1912, comb_l1.py --generate-only --grid-every 1; журналы - в
# scratchpad сессии, как у проверки прежнего входа)
MESH_CHECKED = {"routes/gtu/combustor/l1_inputs_KV-3_from_parts.json": (
    "420 позиций - те же геометрия и нагрузки, что у входа по итогам слияния (у общих записей отличаются только why, "
    "tier, l0_check); его 2 500 кейсов - «Mesh OK.» (04.12.2026); 80 новых позиций - 400 кейсов (ячейки 100/50/30 %, "
    "труба, medium у каждой) - «Mesh OK.», часть finished = true (04.12.2026)")}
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


def sha256_file(p):
    import hashlib
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def l1_pins(inputs_rel):
    """закреплённые файлы пакета L1 -> {путь от корня: sha256}: код кейса, ворота, сверка Sandia D и вход"""
    files = {p: sha256_file(os.path.join(REPO, p)) for p in L1_PINNED_CODE}
    files[inputs_rel] = sha256_file(os.path.join(REPO, inputs_rel))
    return files


def code_check_cmd(files):
    """первая строка container_setup: sha256 файлов клона ветки против записанных при сборке файла задач - иначе отказ до
    apt (как у пакетов воронки двигателя, funnel/make_jobs_l23.code_check_cmd)"""
    pairs = " ".join(f"{sha} {path}" for path, sha in files.items())
    return ("printf '%s  %s\\n' " + pairs + " | sha256sum --check --strict --quiet - || { echo 'отказ: код или вход L1 в "
            "клоне ветки не те, что при сборке файла задач (input.code_sha256) - закоммитить, запушить, пересобрать "
            "make_jobs_l123.py --only l1_probe,l1'; exit 1; }")


def gate_line(verdict=None):
    """первая строка команды задачи L1: ворота - вердикт пакета Sandia D v2 (l1_gate.py); не 0 - выход с кодом ворот"""
    return f"python3 {GATE}" + (f" --verdict {verdict}" if verdict else "") + " --out \"$GTU_OUT/_l1_gate.json\" || exit $?"


def build_info():
    """откуда собран файл задач: коммит HEAD копии и файлы, отличные от него (чистая копия HEAD - список пуст)"""
    try:
        head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True, timeout=60)
        st = subprocess.run(["git", "status", "--porcelain", "--untracked-files=all"], cwd=REPO, capture_output=True,
                            text=True, timeout=300)
    except (OSError, subprocess.SubprocessError):
        return None
    if head.returncode or st.returncode:
        return None
    return dict(head=head.stdout.strip(), differs_from_head=[ln[3:] for ln in st.stdout.splitlines()],
                note="файлы копии, отличные от HEAD при сборке (чистая копия HEAD - пусто); суммы закреплённых файлов - "
                     "input.code_sha256: после коммита совпадают с веткой, если эти файлы закоммичены в этом виде")


def gates_l1(inputs_rel, files, gate_verdict=None, probe=False):
    """блок ворот пакета L1 (для людей и сессии с ключами; раннер его не читает)"""
    import l1_gate as G
    pc = G.plan_case_changes()
    exp = G.expected()
    g = dict(
        rule="все пункты - до runner.py run --live; ворота Sandia D v2 и суммы кода проверяются ещё и на машине",
        code=dict(check="первая строка container_setup: sha256sum --check по input.code_sha256 (код кейса, ворота, сверка "
                        "Sandia D, вход) - при расхождении отказ до apt (код задачи 20, причина - _container_setup.log)",
                  need="закоммитить и запушить в ветку файлы input.code_sha256 в этом виде; правка любого из них "
                       "(comb_cfd.py по L1_changes_needed, sandiaD_check.py, l1_gate.py, вход) - пересобрать "
                       "make_jobs_l123.py --only l1_probe,l1 в чистой копии HEAD"),
        sandiaD_v2=dict(
            decision="решение владельца 04.12.2026 (README трека, «Решения 04.12.2026»): калибровка Sandia D v2 - весь "
                     "план (25 кейсов); не пройдёт - разбор моделей (сетка ×4, модели турбулентности), L1 не запускать",
            verdict_file=gate_verdict or (f"{os.path.relpath(G.VERDICT_GLOB, REPO)} с plan.file {G.PLAN_REL} "
                                          f"(sandiaD_check.py --run-dir <прогон v2> --plan {G.PLAN_REL}); закоммитить "
                                          f"в ветку до run - машина читает клон"),
            pass_if="план v2 посчитан весь (у каждого кейса плана результаты, у обязательных - вердикт «проходит» или "
                    "«не проходит»; иначе код 65) и package.L1_allowed (вердикт «L1 разрешён»): хоть один кейс проходит "
                    "критерии jobs_calib.json -> criteria.sandiaD и ворота здоровья, ни один пункт не в допуске ISAT "
                    "(sandiaD_check.package_verdict)",
            file_valid_if=["схема sandiaD_check/2, статус «сверено»",
                           f"plan.sha256 = sha256 {G.PLAN_REL} в клоне",
                           f"суть критериев = {exp['criteria_core_sha256'][:16]}... (jobs_calib.json, записаны до прогона)",
                           "code.sha256 = sha256 sandiaD_check.py в клоне (вердикт посчитан тем кодом, что в ветке)",
                           "вердикт пакета, пересчитанный по кейсам файла, совпал с записанным",
                           "полнота плана (package.plan), пересчитанная по кейсам файла, совпала с записанной"],
            plan_file_after_v2=(f"{G.PLAN_REL} после прогона v2 не пересобирать (вердикт привязан к sha256 всего файла, "
                                "в нём plan_check с расходом): смета и пакеты L1 - --only l1_probe,l1"),
            check_before_run=f"python3 {G.rel(G.__file__)}" + (f" --verdict {gate_verdict}" if gate_verdict else "")
                             + " - код 0",
            on_machine=f"первая строка команды каждой задачи: {gate_line(gate_verdict)}",
            exit_codes={str(k): v for k, v in G.CODES.items()},
            state_at_build=None),
        template=dict(
            rule="вариант допущенного кейса (C1, горение, химия) должен совпасть с шаблоном L1 comb_cfd.py "
                 "(sandiaD_check.l1_changes по comb_cfd.py клона); не совпал - код ворот 62: comb_cfd.py по "
                 "L1_changes_needed НЕ правится в этом выпуске (задача 04.12.2026), правка - отдельно, затем пересборка "
                 "пакетов L1 (сумма comb_cfd.py закреплена) и смета заново (химия tight - estimate.chem_tight_whatif)",
            current=pc["template"], plan_cases_ready_as_configured=pc["ready_as_configured"],
            plan_cases_need_changes=pc["need_changes"], plan_cases=len(pc["cases"]),
            by_case={r["case"]: r["L1_changes_needed"] for r in pc["cases"]},
            note=("допуск к L1 требует кейса без пунктов в допуске ISAT; у химии tdac (ISAT 0,003) итог fdab - 9 таких "
                  "пунктов, поэтому допущенный кейс вероятнее с химией tight - тогда правка шаблона нужна при любом C1 и "
                  "горении (оценка, не результат v2)")))
    try:
        st = G.evaluate(None if not gate_verdict else [os.path.join(REPO, gate_verdict)])
        g["sandiaD_v2"]["state_at_build"] = dict(code=st["code"], status=st["status"], reason=st.get("reason"),
                                                 ignored=[x["file"] for x in st.get("ignored", [])])
    except Exception as ex:                         # noqa: BLE001 - состояние при сборке - справка, не ворота
        g["sandiaD_v2"]["state_at_build"] = dict(error=f"{type(ex).__name__}: {str(ex)[:200]}")
    if not probe:
        g["probe"] = ("проба сошлась: jobs_l1_probe.json -> criteria (merge_l1.py -> comb_l1_probe_KV-3_results.json); не "
                      "сошёлся хоть один - правка шаблона, не пакет (README камеры, «Критерии прохода», п. 3); проверяет "
                      "сессия, не машина")
    return g


def chem_tight_whatif(T, rows, it, ratio, basis):
    """если L1 придётся считать с химией tight (кейс Sandia D, допущенный к L1, - tight): цена итерации с химией × ratio
    (оценка порядка - проба 1912, предварительно); кейс - одно ядро, как в этом пакете"""
    tc, th = T["cold_s_per_cell_iter"], T["hot_s_per_cell_iter"]
    now = lambda c: c * (it["cold"] * tc + it["hot"] * th)
    tight = lambda c: c * (it["cold"] * tc + it["hot"] * th * ratio)
    cells = [c for r in rows for c in r["cells"]] + [r["liner"] for r in rows]
    med = [r["medium"] for r in rows if r.get("medium")]
    core_now = sum(now(c) for c in cells) / 3600.0
    core_tight = sum(tight(c) for c in cells) / 3600.0
    longest = max(tight(c) for c in cells)
    mh_lower = core_tight / VCPU
    return dict(
        ratio_hot_iteration=ratio, basis=basis, iterations=it,
        core_hours_coarse=dict(as_built=core_now, tight=core_tight),
        longest_coarse_case_h_one_core=longest / 3600.0,
        longest_medium_case_h_one_core=(max(tight(c) for c in med) / 3600.0) if med else None,
        machine_hours_lower_bound=mh_lower, usd_lower_bound_expected=mh_lower * PRICE["expected"],
        fits_one_core_per_case=1.5 * longest / 60.0 + SETUP_MIN + UPLOAD_MIN <= 720,
        note=("не в сумме пакета; ядро-часы - кейсы coarse (без medium); машино-часы - ЦП/64 без пути и подготовки "
              "(нижняя граница). Самый долгий кейс на одном ядре дольше сторожа 720 мин - при химии tight схема «кейс = "
              "ядро» не годится: нужна правка comb_l1/comb_cfd (например, цепочка tdac -> tight с последней записи, как в "
              "калибровке v2, или разбиение кейса по процессам) и новая смета - решение после вердикта v2"))


def pkg_l1(T, mesh, n=500, shards=25, grid_every=10, inputs_rel="routes/gtu/combustor/l1_inputs_KV-3_from_parts.json",
           prefix="comb-l1-p", iters=None, probe=False, gate_verdict=None, chem_ratio=None):
    """пакет L1 по сеткам входов (mesh - l1_mesh): части по позициям (i % shards == k), medium - comb_l1.is_medium;
    время части - модель пула comb_l1 (simulate_shard) на 64 процессах (c7a) и на FALLBACK_CORES (запасной c7i);
    сторож машины - у каждой части свой. Ворота - вердикт Sandia D v2 (l1_gate.py, первая строка команды), суммы кода и
    входа - первая строка container_setup; chem_ratio - (отношение цены итерации tight/tdac, основание) для оценки
    estimate.chem_tight_whatif"""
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
                 command=f"{ROOT_ENV}\n{gate_line(gate_verdict)}\n"
                         f"python3 -u routes/gtu/combustor/comb_l1.py --inputs {inputs_rel} --n {n} "
                         f"--shard {x['shard']} --shards {shards} --out \"$GTU_OUT\" --workers cores --grid-every "
                         f"{grid_every} --timeout-min {case_min} --machine-min {x['max_min']}{extra}")
            for x in per_shard]
    files = l1_pins(inputs_rel)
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
               chem_tight_whatif=(chem_tight_whatif(T, rows, it, chem_ratio[0], chem_ratio[1]) if chem_ratio else None),
               per_shard=[{k: (round(v, 1) if isinstance(v, float) else v) for k, v in x.items()} for x in per_shard],
               rule="кейс - одно ядро; часть - пул comb_l1 (medium первыми, затем ячейки 100 -> 50 -> 30 %, труба после "
                    "своей ячейки 100 %); время части - модель пула (simulate_shard) на 64 процессах (c7a.16xlarge); "
                    "запасной c7i.16xlarge - 32 физических ядра (--workers cores): срок сторожа части = подготовка + "
                    "1,5 × max(пул на 64, пул на 32) + выгрузка, у каждой части свой (max_min задачи); сторож кейса - "
                    "1,5 × самого долгого кейса (medium - вдвое), не дальше срока машины (--machine-min)")
    defaults = dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=50,
                    max_min=mm_all, container=IMG, container_setup=[code_check_cmd(files)] + list(CSETUP))
    inp_doc = json.load(open(os.path.join(REPO, inputs_rel), encoding="utf-8"))
    inp = dict(file=inputs_rel, sha256=files[inputs_rel], fingerprint=inp_doc.get("fingerprint"),
               schema=inp_doc.get("schema"), k=inp_doc.get("k"), prepare_code_hash=inp_doc.get("prepare_code_hash"),
               probe_head=(inp_doc.get("probe_head") or {}).get("idx"),
               decision="решение владельца 04.12.2026 (README трека, «Решения 04.12.2026»): вход пакета L1 - "
                        "l1_inputs_KV-3_from_parts.json (отбор prepare_l1.py по полным частям L0 v2, прогон ee95)",
               mesh_checked=MESH_CHECKED.get(inputs_rel, "blockMesh + checkMesh по этому входу не записаны - проверить "
                                                         "comb_l1.py --generate-only --grid-every 1 до run"),
               comb_l1_code_hash=L1.code_hash(), code_sha256=files, built_from=build_info(),
               note="суммы input.code_sha256 сверяет первая строка container_setup; файл задач и эти файлы должны быть в "
                    "ветке до run (раннер клонирует ветку)")
    gates = gates_l1(inputs_rel, files, gate_verdict, probe)
    if probe:
        pk = dict(_comment="Проба уровня 1 (README, «Что сделать до пакета L1», п. 2): головка файла входов "
                           "l1_inputs_KV-3_from_parts.json (решение владельца 04.12.2026) - по варианту каждой схемы v2 и "
                           "деление «каналы», до сходимости на v2512 на одной машине. Раннер берёт только defaults и jobs. "
                           "Ворота (gates): вердикт пакета Sandia D v2 «L1 разрешён» - l1_gate.py код 0 (на машине - первая "
                           "строка команды), суммы кода и входа - первая строка container_setup. Сгенерировано "
                           "make_jobs_l123.py.",
                  defaults=defaults, jobs=jobs, input=inp, gates=gates,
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
                       "каждой части свой). Вход - l1_inputs_KV-3_from_parts.json (решение владельца 04.12.2026). Ворота "
                       "(gates): вердикт пакета Sandia D v2 «L1 разрешён» - l1_gate.py код 0 (на машине - первая строка "
                       "команды), суммы кода и входа - первая строка container_setup, проба сошлась (jobs_l1_probe.json). "
                       "Сгенерировано make_jobs_l123.py.",
              defaults=defaults, jobs=jobs, input=inp, gates=gates,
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


# =========================================================================== калибровка v2 (Sandia D, полный план)
FDAB_RESULTS = os.path.join(HERE, "calib_aws", "20261203T221510Z-fdab", "sandiaD_check_results.json")
FDAB_TEMPLATE = "routes/gtu/combustor/calib_aws/20261203T221510Z-fdab/calib-sandiaD/SandiaD_C1_1.6"
V2_C1 = (1.44, 1.52, 1.6)
V2_MESH_CELLS = dict(m1=5170, m2=4 * 5170)          # m2 - числа ячеек блоков ×2 по r и по z (calib_sandiaD.sh --mesh m2)
V2_COMB = ("EDC", "PaSR")
# ступень tight m2 - 1500, а не 2000 итераций: при 2000 цепочка m2 по доле 0,4 не укладывается в сторож 720 мин
V2_ITERS = dict(hot_a=15000, write_a=500, hot_b=dict(m1=1500, m2=1500), write_b=250, keep=3, cold_control=1500)
V2_MANDATORY = ("SandiaD_C1_1.6_m2_tight_EDC", "SandiaD_C1_1.6_m2_tight_PaSR")
# пробы цены итерации химии на apt-1912 (1 процесс, общая машина из 4 ядер под нагрузкой; кейс m1, EDC, C1 1,44, поля
# записи 5000 fdab): журналы и таблицы TDAC - в репозитории, числа читаются из них (v2_timing); как сняты и почему
# предварительно - SOURCE.md каталога и data/known_gaps.json (gtu-comb-calib-v2-probes-1912)
V2_PROBES = os.path.join(HERE, "calib_aws", "probes_1912_20261204")
V2_PROBE_CELLS = 5170
V2_MAXNLEAFS = 5000                                 # maxNLeafs учебника (tight_chemistryProperties пробы)
V2_EFF = dict(expected=0.7, planning=0.4)           # параллельная доля на химии (ISAT - своя таблица у процесса); допущение
V2_MIN_CELLS_PER_PROC = 250                         # не мельче: m1 - до 20 процессов на кейс, m2 - до 82
V2_POST_MIN = 20.0                                  # reconstructPar, выборка, сжатие журналов после мягкого срока (оценка)
# подготовка ступени (blockMesh, checkMesh, mapFields, decomposePar) и сборка ступени tdac (reconstructPar, выборка) - внутри
# срока цепочки, до DL: по 5 мин на каждую (оценка с запасом: сборка m2 --setup-only с mapFields на 1912 - 1,3 с)
V2_STAGE_OVH_MIN = 5.0
# только c7a.16xlarge (64 физических ядра): запасной c7i.16xlarge - 32 физических ядра (64 потока SMT), --np 64 и сроки
# ступеней по c7a там вдвое медленнее - ступени обрываются по сроку (ревью 04.12.2026); нет c7a - задача ждёт в очереди
V2_FALLBACK = []


def probe_log(name):
    """ExecutionTime (накопленное, с) и номера итераций по журналу пробы (calib_aws/probes_1912_20261204/<name>.gz)."""
    import gzip
    p = os.path.join(V2_PROBES, name + ".gz")
    with gzip.open(p, "rt", errors="replace") as fh:
        txt = fh.read()
    ex = [float(x) for x in re.findall(r"^ExecutionTime = ([0-9.]+) s", txt, re.M)]
    it = [int(x) for x in re.findall(r"^Time = (\d+)", txt, re.M)][:len(ex)]
    return dict(file=os.path.relpath(p, REPO), exec_time_cum_s=ex, iterations=it)


def probe_table(name):
    """Таблица TDAC пробы tight (итерация, значение) -> список пар."""
    p = os.path.join(V2_PROBES, "tight_TDAC", name)
    return [[int(float(a)), int(float(b))] for a, b in (ln.split()[:2] for ln in open(p) if ln.strip())]


def _iters_2_14(ex):
    """средняя цена итераций 2-14 (первая - построение моделей и пустая таблица): (ExecutionTime 14 - 1) / 13"""
    return (ex[13] - ex[0]) / 13.0


def v2_timing():
    """Секунды на ячейку·итерацию одного процесса: tdac - прогон fdab (c7a.16xlarge, 1 процесс), tight - проба на apt-1912
    (журнал в репозитории); на той же машине - отношение tight/tdac по пробам tdac0 и tight."""
    d = json.load(open(FDAB_RESULTS, encoding="utf-8"))
    c = d["cases"]["SandiaD_C1_1.44"]
    wall = c["health"]["log_clock"]["solver_wall_s_upper_bound"]
    hot = c["health"]["chemistry_iterations"]["count"]
    cells = c["mesh"]["cells"]
    lt, l0, ln = probe_log("log.tight"), probe_log("log.tdac0"), probe_log("log.notab")
    found, leaves = probe_table("found_isat.out"), probe_table("size_isat.out")
    tight_iter = _iters_2_14(lt["exec_time_cum_s"])
    tdac0_iter = _iters_2_14(l0["exec_time_cum_s"])
    e0 = l0["exec_time_cum_s"]
    tdac0_last10 = (e0[-1] - e0[-11]) / 10.0
    first_notab = ln["exec_time_cum_s"][0]
    tdac_s = wall / hot / cells
    tight_s = tight_iter / V2_PROBE_CELLS
    return dict(
        tdac_s_per_cell_iter=wall / hot / cells,
        tdac_basis=dict(file=os.path.relpath(FDAB_RESULTS, REPO),
                        fields=["cases.SandiaD_C1_1.44.health.log_clock.solver_wall_s_upper_bound",
                                "cases.SandiaD_C1_1.44.health.chemistry_iterations.count", "cases.SandiaD_C1_1.44.mesh.cells"],
                        values=dict(solver_wall_s_upper_bound=wall, chemistry_iterations=hot, cells=cells),
                        note="верхняя граница: в стенное время входят и 1500 итераций без химии; 1 процесс (Allrun "
                             "учебника последовательный) на c7a.16xlarge; табуляция ISAT 0,003"),
        tight_s_per_cell_iter=tight_s,
        tight_basis=dict(lt, cells=V2_PROBE_CELLS, s_per_iter_iters_2_14=tight_iter,
                         per_iter_s=[round(b - a, 2) for a, b in zip(lt["exec_time_cum_s"], lt["exec_time_cum_s"][1:])],
                         isat_found_cells=found, isat_leaves=leaves, maxNLeafs=V2_MAXNLEAFS,
                         tables="routes/gtu/combustor/calib_aws/probes_1912_20261204/tight_TDAC (found_isat.out, "
                                "size_isat.out)",
                         note=f"итерации 2-14 продолжения с записи 5000 fdab; таблица ISAT растёт ({leaves[0][1]} -> "
                              f"{leaves[-1][1]} листьев за {len(leaves)} итераций при maxNLeafs {V2_MAXNLEAFS}), найдено в "
                              f"таблице {found[-1][1]} из {V2_PROBE_CELLS} ячеек; таблица заполнится - чистка или сброс "
                              "(цена может и упасть, и подскочить); ядро общей машины под нагрузкой, не c7a - ошибка в "
                              "обе стороны, предварительно (SOURCE.md пробы)"),
        same_machine=dict(file=l0["file"], tdac_s_per_iter_iters_2_14=tdac0_iter, tight_s_per_iter_iters_2_14=tight_iter,
                          tight_over_tdac_iters_2_14=tight_iter / tdac0_iter,
                          tdac_s_per_iter_last10=tdac0_last10, tdac_iterations=len(e0),
                          note="одна машина, одна постановка (m1, C1 1,44, EDC, поля 5000 fdab), таблица ISAT в той же фазе "
                               "заполнения; у tdac к 40-й итерации цена падает (таблица заполнена), у tight за 14 "
                               "итераций - нет"),
        tight_over_tdac_basis=tight_s / tdac_s,
        tight_over_tdac_basis_note="отношение оснований сметы: tight - проба на apt-1912, tdac - среднее прогона fdab на "
                                   "c7a (верхняя граница, с 1500 итерациями без химии); машины разные - не замер "
                                   "«во сколько раз tight дороже»; на одной машине - same_machine",
        notab=dict(file=ln["file"], first_iter_s=first_notab, cells=V2_PROBE_CELLS,
                   s_per_cell_iter=first_notab / V2_PROBE_CELLS, iters_15000_m1_core_h=15000 * first_notab / 3600.0,
                   decision=f"без табуляции не планируется: 15 000 итераций m1 - около {15000 * first_notab / 3600.0:.0f} "
                            "ядро-часов на кейс (по первой итерации); уровень 2 химии - tight: ISAT 1e-4, NO/NO2/N2O с "
                            "масштабом 0,1 (допуск доли NO 1e-5 против 3e-3 у fdab), NO NO2 N2O HCN в initialSet DAC"))


def v2_chains():
    """Цепочки: (C1, сетка, горение) - ступень tdac с полей fdab и ступень tight с последней записи tdac; контроль -
    C1 1,44 m1 EDC tdac с холодного старта учебника (независимость от начальных полей)."""
    ch = []
    for c1 in V2_C1:
        for mesh in ("m1", "m2"):
            for comb in V2_COMB:
                a = f"SandiaD_C1_{c1}_{mesh}_tdac_{comb}"
                b = f"SandiaD_C1_{c1}_{mesh}_tight_{comb}"
                ch.append(dict(c1=c1, mesh=mesh, comb=comb, stages="tdac,tight", init="fdab", cases=[a, b],
                               iters_a=V2_ITERS["hot_a"], iters_b=V2_ITERS["hot_b"][mesh]))
    ch.append(dict(c1=1.44, mesh="m1", comb="EDC", stages="tdac", init="cold", cases=["SandiaD_C1_1.44_m1_tdac_EDC_cold"],
                   iters_a=5000 + V2_ITERS["hot_a"] - V2_ITERS["cold_control"], iters_b=0))
    return ch


def pkg_calib_v2(parts=8):
    tm = v2_timing()
    chains = v2_chains()
    parts = max(1, min(int(parts), len(chains)))
    for c in chains:
        n = V2_MESH_CELLS[c["mesh"]]
        cold = V2_ITERS["cold_control"] if c["init"] == "cold" else 0
        c["cost_a_core_s"] = n * (c["iters_a"] + cold) * tm["tdac_s_per_cell_iter"]   # без химии - по цене tdac (сверху)
        c["cost_b_core_s"] = n * c["iters_b"] * tm["tight_s_per_cell_iter"]
        c["cost_core_s"] = c["cost_a_core_s"] + c["cost_b_core_s"]
        c["np_max"] = max(2, n // V2_MIN_CELLS_PER_PROC)
    machines = [[] for _ in range(parts)]
    load = [0.0] * parts
    for c in sorted(chains, key=lambda x: -x["cost_core_s"]):                 # LPT: дорогие цепочки первыми
        k = min(range(parts), key=lambda i: load[i])
        machines[k].append(c)
        load[k] += c["cost_core_s"]
    jobs, per_job = [], []
    for k, mch in enumerate(machines):
        if not mch:
            continue
        tot = sum(c["cost_core_s"] for c in mch)
        for c in mch:                                                          # процессы - по доле цены цепочки
            c["np"] = max(2, min(c["np_max"], int(VCPU * c["cost_core_s"] / tot)))
        free = VCPU - sum(c["np"] for c in mch)
        for c in sorted(mch, key=lambda x: -x["cost_core_s"]):                 # остаток ядер - дорогим, в пределах np_max
            add = min(free, c["np_max"] - c["np"])
            c["np"] += max(0, add)
            free -= max(0, add)
        wall = {e: max(c["cost_core_s"] / (c["np"] * V2_EFF[e]) for c in mch) for e in V2_EFF}
        need_avail = 0.0
        for c in mch:          # окно цепочки до DL (минуты, доля 0,4): ступень tdac с подготовкой и сборкой, tight с подготовкой
            c["need_a_min"] = V2_STAGE_OVH_MIN + c["cost_a_core_s"] / (c["np"] * V2_EFF["planning"]) / 60.0 \
                + (V2_STAGE_OVH_MIN if c["iters_b"] else 0.0)
            c["need_b_min"] = (V2_STAGE_OVH_MIN + c["cost_b_core_s"] / (c["np"] * V2_EFF["planning"]) / 60.0
                               if c["iters_b"] else 0.0)
            c["share_a_pct"] = (max(5, min(95, math.ceil(100.0 * c["need_a_min"] / (c["need_a_min"] + c["need_b_min"]))))
                                if c["iters_b"] else 100)
            s_a = c["share_a_pct"] / 100.0
            need_avail = max(need_avail, c["need_a_min"] / s_a, c["need_b_min"] / (1.0 - s_a) if c["iters_b"] else 0.0)
        mm = min(720, ceil5(SETUP_MIN + need_avail + V2_POST_MIN + UPLOAD_MIN))
        avail_min = mm - SETUP_MIN - UPLOAD_MIN - V2_POST_MIN
        lines = [ROOT_ENV, f"DL=$(( $(date +%s) + {int(avail_min * 60)} ))   # мягкий срок цепочек: сторож {mm} мин - "
                           f"установка {SETUP_MIN:g} - выгрузка {UPLOAD_MIN:g} - сборка/выборка {V2_POST_MIN:g}",
                 "C=routes/gtu/combustor/cfd/calib_v2_chain.sh"]
        pids = []
        for i, c in enumerate(mch, 1):
            share = c["share_a_pct"]
            c["fits_planning"] = (avail_min * share / 100.0 >= c["need_a_min"] - 1e-9
                                  and avail_min * (1.0 - share / 100.0) >= c["need_b_min"] - 1e-9)
            args = (f"--c1 {c['c1']} --mesh {c['mesh']} --comb {c['comb']} --np {c['np']} --stages {c['stages']} "
                    f"--init {c['init']} --hot-a {c['iters_a']} --write-a {V2_ITERS['write_a']} --keep {V2_ITERS['keep']} "
                    f"--deadline $DL --share-a {share} --template {FDAB_TEMPLATE}")
            if c["iters_b"]:
                args += f" --hot-b {c['iters_b']} --write-b {V2_ITERS['write_b']}"
            if c["init"] == "cold":
                args += f" --cold {V2_ITERS['cold_control']}"
            lines.append(f"bash $C {args} > \"$GTU_OUT/_chain_{c['cases'][0]}.log\" 2>&1 & P{i}=$!")
            pids.append(i)
        lines.append("RC=0; " + "; ".join(f"wait $P{i}; R{i}=$?; [ $R{i} -eq 0 ] || RC=$R{i}" for i in pids))
        lines.append("printf '{\"part\": %d, \"codes\": [%s]}\\n' " + str(k)
                     + " \"" + ",".join(f"$R{i}" for i in pids) + "\" > \"$GTU_OUT/_part.json\"")
        lines.append("exit $RC")
        name = f"calib-sandiaD-v2-p{k:02d}"
        jobs.append(dict(name=name, max_min=mm, command="\n".join(lines)))
        per_job.append(dict(job=name, max_min=mm, chain_window_min=avail_min,
                            chains=[dict(cases=c["cases"], np=c["np"], share_a_pct=c["share_a_pct"],
                                         core_h=c["cost_core_s"] / 3600.0, need_a_min_planning=c["need_a_min"],
                                         need_b_min_planning=c["need_b_min"],
                                         avail_a_min=avail_min * c["share_a_pct"] / 100.0,
                                         avail_b_min=avail_min * (1.0 - c["share_a_pct"] / 100.0) if c["iters_b"] else 0.0,
                                         fits_planning=c["fits_planning"]) for c in mch],
                            compute_h=dict((e, w / 3600.0) for e, w in wall.items()),
                            may_stop_early=not all(c["fits_planning"] for c in mch)))
    ovh_h = lambda j: (SETUP_MIN + V2_POST_MIN + UPLOAD_MIN + 3 * V2_STAGE_OVH_MIN) / 60.0    # noqa: E731
    mh_exp = sum(j["compute_h"]["expected"] + ovh_h(j) for j in per_job)
    mh_plan = sum(j["compute_h"]["planning"] + ovh_h(j) for j in per_job)
    mh_cap = sum(j["max_min"] for j in per_job) / 60.0
    core_h = sum(c["cost_core_s"] for c in chains) / 3600.0
    ch_a = sum(c["cost_a_core_s"] for c in chains) / 3600.0
    ch_b = sum(c["cost_b_core_s"] for c in chains) / 3600.0
    sm = tm["same_machine"]
    gb = 0.0
    for c in chains:                                     # 3 записи + стартовая (двоичные поля: 3,1 МБ на запись m1 - fdab
        w_mb = 3.1 * V2_MESH_CELLS[c["mesh"]] / 5170.0  # каталог 5000), журналы gz, журналы TDAC всех процессов
        it = c["iters_a"] + c["iters_b"]
        gb += len(c["cases"]) * 4 * w_mb / 1024.0 + it * 7056.0 / LOG_GZIP / 1e9 + c["np"] * 6 * it * 20.0 / 1e9
    cases = []
    for c in chains:
        for j, name in enumerate(c["cases"]):
            cases.append(dict(case=name, C1=c["c1"], mesh=c["mesh"], chem="tdac" if j == 0 else "tight", comb=c["comb"],
                              init=("cold" if c["init"] == "cold" else "fdab") if j == 0 else f"case:{c['cases'][0]}",
                              control=c["init"] == "cold", mandatory=name in V2_MANDATORY,
                              iterations_with_chemistry=c["iters_a"] if j == 0 else c["iters_b"],
                              end_time=(5000 + V2_ITERS["hot_a"]) if j == 0 else 5000 + V2_ITERS["hot_a"] + c["iters_b"]))
    est = dict(
        cases=len(cases), chains=len(chains), parts=len(jobs), cores_per_machine=VCPU,
        instance_types=["c7a.16xlarge"] + V2_FALLBACK,
        core_hours=core_h, core_hours_by_stage=dict(tdac=ch_a, tight=ch_b), tight_share_of_core_hours=ch_b / core_h,
        parallel_eff=V2_EFF, min_cells_per_proc=V2_MIN_CELLS_PER_PROC,
        machine_hours=dict(expected=mh_exp, planning=mh_plan, watchdog_cap=mh_cap),
        outputs_gb=gb, usd=money(mh_exp, gb, 60), usd_planning_hours=money(mh_plan, gb, 60)["total_planning"],
        usd_watchdog_cap_hours=money(mh_cap, gb, 60)["total_planning"], per_job=per_job, timing=tm,
        method="ядро-секунды цепочки = ячейки × итерации × (с/ячейку·итерацию одного процесса: tdac - прогон fdab, tight - "
               "проба); стенное время машины = наибольшее по цепочкам ядро-секунды / (процессы × доля параллельности); "
               "окно цепочки до мягкого срока по доле 0,4: ступень tdac = подготовка + счёт + сборка (по "
               f"{V2_STAGE_OVH_MIN:g} мин), tight = подготовка + счёт; доля срока ступени tdac - вверх до целого процента, "
               "окно - так, чтобы и tdac, и tight уложились (per_job.chains.fits_planning); сторож = установка + окно + "
               "сборка/выборка после срока + выгрузка, не больше 720 мин; цепочки по машинам - LPT (дорогие первыми, на "
               "наименее загруженную), процессы на машине - по доле цены цепочки; только c7a.16xlarge (без запасного c7i)",
        risks=[f"цена итерации tight - по {len(tm['tight_basis']['per_iter_s'])} итерациям (2-14) пробы на общей машине "
               f"(apt-1912), таблица ISAT ещё росла - ошибка в обе стороны; на той же машине tight дороже tdac в "
               f"{sm['tight_over_tdac_iters_2_14']:.1f} раза (итерации 2-14), основания сметы - в "
               f"{tm['tight_over_tdac_basis']:.1f} раза (разные машины); ступень tight - "
               f"{100.0 * ch_b / core_h:.0f} % ядро-часов пакета",
               "сторож задачи рассчитан по доле параллельности 0,4 (per_job.chains.fits_planning); окажется счёт медленнее - "
               "мягкий срок останавливает ступень штатно (stopAt writeNow, затем reconstructPar, блок run, выборка), кейс "
               "получает run.stopped_early, «проходит» по нему не ставится (флаг run_complete sandiaD_check.py); у ступени "
               "tdac нет записей с химией - tight не запускается (код 40); машины не читают S3, продолжения на другой "
               "машине нет",
               "только c7a.16xlarge: нет спота c7a - задачи ждут в очереди раннера; запасной c7i.16xlarge (32 физических "
               "ядра) не ставится - при --np 64 и сроках по c7a ступени оборвались бы по сроку",
               "PaSR в LTS интегрирует химию на локальном шаге 1/rDeltaT (laminar.C) - итог PaSR зависит от maxDeltaT, у EDC "
               "- от tau*; сравнение EDC/PaSR при равном maxDeltaT учебника",
               "таблица ISAT 5000 листьев на процесс (maxNLeafs учебника): заполнилась - чистка или сброс таблицы, всплеск "
               "цены итерации; у m1 при 1 процессе проба доросла до 1865 листьев за 14 итераций",
               "postProcess sample на v2512 местно не проверен: на apt-1912 любой function object падает (sha1, навык "
               "openfoam-combustor, раздел 9); сбой выборки не обесценивает кейс - блок run пишется до неё, log.sample не "
               "входит в normal_end_all_logs, профили считаются по полям; до пакета - пробная задача jobs_calib_v2_probe.json "
               "(v2512: foamDictionary, mapFields, decomposePar, мягкий срок, выборка)"],
        run_length_basis=("ступень tdac 15 000 итераций с 5000 (конец 20 000): спутный поток 0,9 м/с проходит 0,5 м за "
                          "0,56 с = 5600 итераций при maxDeltaT 1e-4 (LTS учебника) - 2,7 прохода; запись каждые 500, "
                          "хранятся 3 последние (устойчивость вердикта по 3 записям, sandiaD_check.verdict_stability); "
                          "ступень tight 1500 итераций (m1 и m2) с последней записи tdac, запись каждые 250, "
                          "хранятся 3; ворота здоровья (HEALTH_LIMITS sandiaD_check.py) - баланс массы ≤ 1 %, скорость "
                          "max |dT| ≤ 5 K на 500 итераций (между двумя последними записями, приведено к 500 итерациям - "
                          "сравнимо для записи каждые 500 и 250 и для записи writeNow по сроку), вердикт тот же на 3 "
                          "записях счёта с химией (начальная запись кейса не в счёт), счёт дошёл до times.end без "
                          "остановки по сроку (run_complete)"))
    pk = dict(
        _comment=("Калибровка v2 Sandia D (README камеры, «Калибровка v2 (план)»): C1 × сетка × химия × горение, 24 кейса "
                  "полного плана + контроль с холодного старта. Задача - машина c7a.16xlarge с цепочками "
                  "cfd/calib_v2_chain.sh (ступень tdac, затем tight с её последней записи). Критерии - criteria.sandiaD "
                  "в jobs_calib.json (не копируются и не меняются). Сверка: sandiaD_check.py --run-dir <прогон> --plan "
                  "routes/gtu/combustor/jobs_calib_v2.json. Сгенерировано make_jobs_l123.py --only calib_v2."),
        defaults=dict(instance_type="c7a.16xlarge", fallback_types=list(V2_FALLBACK), image="al2023", disk_gb=60,
                      max_min=max(j["max_min"] for j in jobs), container=IMG, container_setup=CSETUP),
        jobs=jobs,
        criteria_ref=dict(file="routes/gtu/combustor/jobs_calib.json", key="criteria.sandiaD",
                          sha256_core_stations_pass_if_then="269a6d6cc1e3c094f97c46ec527127f7cab0d751ec97d45dc70b97ae8f30e7a6",
                          note="та же сумма, что у прогона fdab и в test_sandiaD_check.CRITERIA_CORE_SHA256"),
        plan=dict(factors=dict(C1=list(V2_C1), mesh=dict(m1="учебник, 5170 ячеек", m2="×2 по r и z, 20680 ячеек"),
                               chem=dict(tdac="как fdab: ISAT 0,003, initialSet CO CH4 HO2",
                                         tight="ISAT 1e-4, scaleFactor NO NO2 N2O 0,1, initialSet + NO NO2 N2O HCN"),
                               comb=dict(EDC="v2005", PaSR="Cmix 1,0")),
                  design="полный факторный 3 × 2 × 2 × 2 = 24 кейса (обязательные C1 1,6 × m2 × tight × EDC и × PaSR в нём) "
                         "+ контроль C1 1,44 m1 tdac EDC с холодного старта (конец 20 000, как у ступени tdac)",
                  mandatory=list(V2_MANDATORY), cases=cases),
        estimate=est)
    return pk


def pkg_calib_v2_probe():
    """Пробная задача до пакета v2 (ревью 04.12.2026): на v2512 и c7a проверить то, что на apt-1912 не проверено, -
    foamDictionary -add/-set, mapFields m1 -> m2, decomposePar/reconstructPar, мягкий срок (writeNow, reconstructPar, блок
    run, продолжение tight), выборку sets; заодно журналы цены итерации tdac и tight на c7a. Вердикта Sandia D нет -
    итераций мало."""
    tm = v2_timing()
    dl_min, stop_min = 25, 12
    lines = [ROOT_ENV, f"DL=$(( $(date +%s) + {dl_min * 60} ))   # срок цепочек 1-2",
             f"DS=$(( $(date +%s) + {stop_min * 60} ))   # срок цепочки 3: ступень tdac обязана остановиться по сроку",
             "C=routes/gtu/combustor/cfd/calib_v2_chain.sh",
             f"bash $C --c1 1.6 --mesh m2 --comb PaSR --np 16 --stages tdac,tight --init fdab --hot-a 20 --write-a 10 "
             f"--keep 3 --deadline $DL --share-a 60 --template {FDAB_TEMPLATE} --hot-b 4 --write-b 2 "
             "> \"$GTU_OUT/_chain_probe_m2.log\" 2>&1 & P1=$!",
             f"bash $C --c1 1.44 --mesh m1 --comb EDC --np 8 --stages tdac --init cold --hot-a 4 --write-a 2 --keep 3 "
             f"--deadline $DL --share-a 100 --template {FDAB_TEMPLATE} --cold 20 > \"$GTU_OUT/_chain_probe_cold.log\" 2>&1 & P2=$!",
             f"bash $C --c1 1.52 --mesh m1 --comb EDC --np 8 --stages tdac,tight --init fdab --hot-a 100000 --write-a 50 "
             f"--keep 3 --deadline $DS --share-a 50 --template {FDAB_TEMPLATE} --hot-b 4 --write-b 2 "
             "> \"$GTU_OUT/_chain_probe_stop.log\" 2>&1 & P3=$!",
             "RC=0; " + "; ".join(f"wait $P{i}; R{i}=$?; [ $R{i} -eq 0 ] || RC=$R{i}" for i in (1, 2, 3)),
             "printf '{\"probe\": true, \"codes\": [%s]}\\n' \"$R1,$R2,$R3\" > \"$GTU_OUT/_part.json\"",
             "exit $RC"]
    mm = ceil5(SETUP_MIN + dl_min + V2_POST_MIN + UPLOAD_MIN)
    job = dict(name="calib-sandiaD-v2-probe", max_min=mm, command="\n".join(lines))
    m2_tight_min = 4 * V2_MESH_CELLS["m2"] * tm["tight_s_per_cell_iter"] / (16 * V2_EFF["planning"]) / 60.0
    m1_tight_min = 4 * V2_MESH_CELLS["m1"] * tm["tight_s_per_cell_iter"] / (8 * V2_EFF["planning"]) / 60.0
    mh = mm / 60.0
    est = dict(machine_hours=dict(expected=mh, planning=mh, watchdog_cap=mh), outputs_gb=0.1,
               usd=money(mh, 0.1, 60), usd_planning_hours=money(mh, 0.1, 60)["total_planning"],
               tight_4_iters_min_planning=dict(m2_np16=m2_tight_min, m1_np8=m1_tight_min),
               note="машино-часы - весь сторож (задача короткая); 4 итерации tight по цене пробы apt-1912 при доле 0,4 - "
                    "оценка, укладываются в срок цепочек")
    acceptance = [
        "все три цепочки: _status.json ступеней - exit_code 0; в журналах решателя нет FOAM FATAL",
        "цепочка 1 (m2, PaSR): log.mapFields без ошибок; checkMesh 20680 ячеек; _variant.json readback C1 1.6, PaSR Cmix 1.0, "
        "tolerance 1e-4 у tight; run.C1_printed_in_log 1.6; tight стартует с последней записи tdac (times.start)",
        "цепочка 2 (холодный старт m1): фаза без химии и фаза с химией, run.hot_phase_run true",
        "цепочка 3 (срок): у ступени tdac run.stopped_early true, last_time между 5000 и 105000, записи в корне кейса "
        "(reconstructPar), ступень tight - exit_code 0 с times.start = last_time ступени tdac",
        "выборка sets на v2512: run.sample ok и *.xy в postProcessing/sample у всех кейсов; failed - разбор log.sample "
        "до пакета (кейс при этом не теряется: профили по полям)",
        "цена итерации tdac и tight на c7a по log.reactingFoam.gz (ExecutionTime) - пересчитать estimate.timing пакета v2",
    ]
    return dict(
        _comment=("Пробная задача калибровки v2 Sandia D (ревью 04.12.2026): ставится до jobs_calib_v2.json; проверяет на "
                  "v2512 сценарии cfd/calib_sandiaD.sh и cfd/calib_v2_chain.sh целиком, включая мягкий срок и выборку. "
                  "Сгенерировано make_jobs_l123.py --only calib_v2_probe."),
        defaults=dict(instance_type="c7a.16xlarge", fallback_types=list(V2_FALLBACK), image="al2023", disk_gb=30,
                      max_min=mm, container=IMG, container_setup=CSETUP),
        jobs=[job], acceptance=acceptance, estimate=est)


# =========================================================================== калибровка v3 (Sandia D, README «Калибровка v3»)
V2_VERDICT_21FE = os.path.join(HERE, "calib_aws", "20261204T110130Z-21fe", "sandiaD_check_results.json")
V3_SAFETY = 1.2                  # сроки ступеней - ставка v2 × 1,2 (проект v3: «чтобы tdac не обрывался, как на m2 в v2»)
V3_ITERS = dict(a_hot=8000, a_write=500, keep=5, b_tdac=4000, b_tight=1500, b_write_a=500, b_write_b=100, b5_tdac=6000,
                probe_tdac=400, probe_write=100, probe_tight=50, probe_keep=2)
V3_A = (  # роль, модель, C1, сетка, EDC, спутный поток, пилот, хвост имени, что проверяет
    ("A1", "kEpsilon", 1.52, "m2p", "v2005", "tnf", "tud", "", "влияние шаблона против v2 1.52_m2"),
    ("A2", "kEpsilon", 1.44, "m3g", "v2005", "tnf", "tud", "", "тренд C1, сетка"),
    ("A3", "kEpsilon", 1.52, "m3g", "v2005", "tnf", "tud", "", "тренд C1, сетка"),
    ("A4", "kEpsilon", 1.6, "m3g", "v2005", "tnf", "tud", "", "тренд C1, сетка"),
    ("A5", "LaunderSharmaKE", 1.44, "m3g", "v2005", "tnf", "tud", "", "гипотеза 1а, затухание при низком Re"),
    ("A6", "LaunderSharmaKE", 1.52, "m3g", "v2005", "tnf", "tud", "", "гипотеза 1а"),
    ("A7", "realizableKE", None, "m3g", "v2005", "tnf", "tud", "", "другая модель раскрытия"),
    ("A8", "kEpsilonPope", 1.44, "m3g", "v2005", "tnf", "tud", "", "поправка Pope (Cε3 0,79) вместо глобального C1"),
    ("A9", "kEpsilonPope", 1.52, "m3g", "v2005", "tnf", "tud", "", "поправка Pope"),
    ("A10", "kEpsilon", 1.52, "m3g", "v2005", "v2", "tud", "cfv2", "чувствительность к спутному потоку (T2)"),
    ("A11", "kEpsilon", 1.52, "m3g", "v2005", "tnf", "bulk", "pbulk", "чувствительность к пилоту (T1)"),
    ("A12", "kEpsilon", 1.52, "m3g", "v1981", "tnf", "tud", "", "рычаг EDC v1981 по NO и Tmax"))
# пары кейсов по машинам; A8 и A9 (поправка Pope) - на одной: не скомпилировалась в пробе - машина снимается (5 машин)
V3_A_MACHINES = (("A1", "A2"), ("A3", "A4"), ("A5", "A6"), ("A7", "A10"), ("A8", "A9"), ("A11", "A12"))
V3_A_NP = 32
V3_B_NP = 64
V3_TT = dict(kEpsilon="kE", kEpsilonPope="kEP", LaunderSharmaKE="LS", realizableKE="RKE")
# регионы США: спот c7a.16xlarge - замер сессии с ключами 15.11.2026 10:45 UTC (README раннера, process/make_jobs_process.py)
US = dict(regions="us-east-1,us-east-2,us-west-2", quotas="us-east-1=384,us-east-2=5,us-west-2=384",
          zones="us-east-1c=0.703,us-east-1b=0.747,us-east-1d=0.879,us-east-2b=0.601,us-east-2a=0.606,us-west-2a=0.866,"
                "us-west-2d=0.952", price=0.80)


def v3_name(turb, c1, mesh, chem, edc, tag=""):
    """имя кейса v3 - как calib_v3_chain.sh / calib_sandiaD.sh --calib v3"""
    return (f"SandiaD3_{V3_TT[turb]}_C1_{'na' if c1 is None else f'{c1:g}'}_{mesh}_{chem}_EDC{edc[-2:]}"
            + (f"_{tag}" if tag else ""))


def v3_cells():
    """числа ячеек сеток v3 - cfd/sandiaD_mesh.py (те же, что calib_sandiaD.sh пишет в _variant.json)"""
    if os.path.join(HERE, "cfd") not in sys.path:
        sys.path.insert(0, os.path.join(HERE, "cfd"))
    import sandiaD_mesh as SM
    return {m: SM.spec(m)["cells"] for m in SM.MESHES}


def v3_timing():
    """Ставки v2 (вердикт 21fe): ядро-секунды на ячейку·итерацию = solver_wall_s × np / (ячейки × итерации с химией) по
    кейсам EDC (без контроля с холодного старта); ожидание - медиана, планирование - максимум (проект v3, п. 5)."""
    d = json.load(open(V2_VERDICT_21FE, encoding="utf-8"))
    rows = dict(tdac=[], tight=[])
    for k, c in sorted(d["cases"].items()):
        v = c.get("variant") or {}
        if v.get("comb") != "EDC" or v.get("init") == "cold" or v.get("chem") not in rows:
            continue
        h = c.get("health") or {}
        w = (h.get("log_clock") or {}).get("solver_wall_s_upper_bound")
        n = (h.get("chemistry_iterations") or {}).get("count")
        np_ = (v.get("iterations") or {}).get("np")
        cells = (c.get("mesh") or {}).get("cells")
        if not (w and n and np_ and cells):
            continue
        rows[v["chem"]].append(dict(case=k, mesh=v.get("mesh"), np=np_, wall_s=w, chem_iters=n, cells=cells,
                                    core_s_per_cell_iter=w * np_ / (cells * n)))
    rates = {}
    for st, r in rows.items():
        xs = [x["core_s_per_cell_iter"] for x in r]
        rates[st] = dict(expected=statistics.median(xs), planning=max(xs), min=min(xs), n=len(xs), cases=r)
    return dict(rates=rates, file=os.path.relpath(V2_VERDICT_21FE, REPO),
                fields=["cases.*.health.log_clock.solver_wall_s_upper_bound", "cases.*.health.chemistry_iterations.count",
                        "cases.*.variant.iterations.np", "cases.*.mesh.cells"],
                note="верхняя граница стенного времени решателя (с подготовкой); ставка m2 при 64 процессах вдвое выше m1 "
                     "при 19-20 - сетка v3 (25 600 ячеек) ближе к m2; сроки ступеней - планирование × 1,2")


def _v3_case_cost(tm, cells, its, chem, np_):
    """стенное время ступени (с) на np_ процессах: ожидание и планирование"""
    r = tm["rates"][chem]
    return {e: cells * its * r[e] / np_ for e in ("expected", "planning")}


def _chain_args(turb, c1, mesh, edc, coflow, pilot, tag):
    a = f"--turb {turb}" + (f" --c1 {c1:g}" if c1 is not None else "") + f" --mesh {mesh} --edc {edc}"
    if coflow != "tnf":
        a += f" --coflow {coflow}"
    if pilot != "tud":
        a += f" --pilot {pilot}"
    return a + (f" --tag {tag}" if tag else "")


WEDGE_DECISIONS = dict(exclude=True, keep=False)     # --wedge-decision -> owner_decisions.wedge_normal_excluded


def v2_wedge_failures():
    """вердикт v2 21fe: у скольких кейсов начальная невязка нормали клина (Uy) последней итерации выше порога, её
    разброс и у скольких она - единственная выше порога"""
    d = json.load(open(V2_VERDICT_21FE, encoding="utf-8"))
    rows = []
    for c in d["cases"].values():
        r = ((c.get("health") or {}).get("residuals_last_iteration")) or {}
        ir = r.get("initial_residuals") or {}
        if ir:
            lim = r.get("limit") or 1e-3
            rows.append((sorted(k for k, x in ir.items() if x is not None and x > lim), ir.get("Uy"), lim))
    uy = [u for bad, u, _ in rows if "Uy" in bad]
    return dict(file=os.path.relpath(V2_VERDICT_21FE, REPO), cases=len(rows), Uy_over_limit=len(uy),
                only_Uy_over_limit=sum(1 for bad, _, _ in rows if bad == ["Uy"]),
                Uy_min=min(uy) if uy else None, Uy_max=max(uy) if uy else None,
                limit=max((lim for _, _, lim in rows), default=None),
                field="cases.*.health.residuals_last_iteration.initial_residuals (limit)")


def _wedge_line(w):
    return (f"в вердикте v2 21fe начальная невязка Uy (нормаль клина) выше порога {w['limit']:g} у {w['Uy_over_limit']} "
            f"из {w['cases']} кейсов ({w['Uy_min']:.2g}-{w['Uy_max']:.2g}), только она - у {w['only_Uy_over_limit']}")


def v3_owner_decisions(wedge=None):
    """wedge: None - вопрос владельцу 3 не решён (волна A его не использует; волна B без решения не строится),
    "exclude" / "keep" - решение владельца, записанное флагом --wedge-decision до прогона"""
    if wedge is None:
        return dict(wedge_normal_excluded=None,
                    note="вопрос владельцу 3 (README камеры, «Калибровка v3»): не решён. Отбор волны A residuals_ok не "
                         "использует (вердикты кейсов A - по правилу v2, для справки); волна B без решения не строится "
                         "(make_jobs_l123.py --only calib_v3b --wedge-decision exclude|keep)")
    if wedge not in WEDGE_DECISIONS:
        raise SystemExit(f"--wedge-decision {wedge!r}: только exclude или keep")
    out = dict(wedge_normal_excluded=WEDGE_DECISIONS[wedge], recorded_via=f"--wedge-decision {wedge}",
               note="решение владельца по вопросу 3 (README камеры, «Калибровка v3»), записано до прогона: "
                    + ("нормаль клина Uy исключена из max_initial, замена - max|U_n|/max|U| ≤ 1e-6" if wedge == "exclude"
                       else "правило v2 - Uy в max_initial"))
    w = v2_wedge_failures()
    out["expected_outcome"] = ("оценка: только повтор провала v2 по residuals_ok - " + _wedge_line(w)
                               + "; сетка m3g близка к m2" if wedge == "keep" else
                               "оценка: снят общий для всех кейсов v2 провал по Uy; без Uy невязки v2 в пределах у "
                               f"{w['only_Uy_over_limit']} из {w['cases']} (у остальных выше порога ещё p, Ux или виды) - "
                               "«проходит» не гарантировано")
    out["expected_outcome_basis"] = w
    return out


def _v3_criteria_ref():
    return dict(file="routes/gtu/combustor/jobs_calib.json", key="criteria.sandiaD",
                sha256_core_stations_pass_if_then="269a6d6cc1e3c094f97c46ec527127f7cab0d751ec97d45dc70b97ae8f30e7a6",
                note="та же сумма, что у v2 (критерии не меняются)")


def v3_wave_b_forecast(tm, cells, b6=True, b4=True):
    """волна B (проект v3): B1-B4/B6 - tdac 4000 + tight 1500 на 64 процессах (m3g), B5 - m4g tdac 6000; машино-часы"""
    a = _v3_case_cost(tm, cells["m3g"], V3_ITERS["b_tdac"], "tdac", V3_B_NP)
    b = _v3_case_cost(tm, cells["m3g"], V3_ITERS["b_tight"], "tight", V3_B_NP)
    b5 = _v3_case_cost(tm, cells["m4g"], V3_ITERS["b5_tdac"], "tdac", V3_B_NP)
    ovh = (SETUP_MIN + V2_POST_MIN + UPLOAD_MIN + 3 * V2_STAGE_OVH_MIN) / 60.0
    n = 2 + int(b4) + int(b6) + 1          # B1-B3, B4, B6
    out = {e: n * ((a[e] + b[e]) / 3600.0 + ovh) + b5[e] / 3600.0 + ovh for e in ("expected", "planning")}
    out["chain_h"] = {e: (a[e] + b[e]) / 3600.0 for e in ("expected", "planning")}
    out["b5_h"] = {e: b5[e] / 3600.0 for e in ("expected", "planning")}
    out["machines"] = n + 1
    return out


def _v3_setup_roles():
    """--setup-only волны 0: 12 вариантов A и 4 типа B (B5 - map: с записи 5000 fdab)"""
    fd = "routes/gtu/combustor/calib_aws/20261203T221510Z-fdab/calib-sandiaD/SandiaD_C1_1.44"
    setups = [(r, _chain_args(t, c, m, e, cf, pl, "") + " --init fdab") for r, t, c, m, e, cf, pl, _tag, _w in V3_A]
    setups += [("B5type", "--turb kEpsilon --c1 1.52 --mesh m4g --init map:" + fd + ":5000"),
               ("Btight", "--turb kEpsilon --c1 1.52 --mesh m3g --chem tight --init fdab"),
               ("B6LS", "--turb LaunderSharmaKE --c1 1.52 --mesh m3g --edc v1981 --init fdab"),
               ("B6kEP", "--turb kEpsilonPope --c1 1.52 --mesh m3g --edc v1981 --init fdab")]
    return setups


def _v3_setup_subshell(setups):
    """фоновая подоболочка: --setup-only по очереди (1 ядро), коды - setup/_codes.txt, итог - 51 при любом сбое"""
    sub = ["( RS=0"]
    for role, args in setups:
        sub.append(f"  bash $S --calib v3 {args} --setup-only --template $T --out \"$GTU_OUT/setup\" --name setup_{role} "
                   f"> \"$GTU_OUT/setup/{role}.log\" 2>&1; r=$?; echo \"{role} $r\" >> \"$GTU_OUT/setup/_codes.txt\"; "
                   "[ $r -eq 0 ] || RS=51")
    sub.append("  exit $RS ) & PS=$!")
    return sub


def pkg_calib_v3_probe():
    """Волна 0 (проект v3): одна машина, предел 1,5 ч - P1-P4 (m3g, tdac 400 итераций: kEpsilon 1,52, LaunderSharmaKE,
    realizableKE, kEpsilon + поправка Pope - компиляция coded fvOption), P5 (tight 50 итераций - цена на m3g) и --setup-only
    всех вариантов A и типов B со сверкой чтения обратно. Счёт до мягкого срока: проба меряет цену и проверяет постановку."""
    tm, cells = v3_timing(), v3_cells()
    mm = 90
    avail = mm - SETUP_MIN - UPLOAD_MIN - V2_POST_MIN
    lines = [ROOT_ENV, f"DL=$(( $(date +%s) + {int(avail * 60)} ))   # мягкий срок: сторож {mm} мин - установка "
                       f"{SETUP_MIN:g} - выгрузка {UPLOAD_MIN:g} - сборка/выборка {V2_POST_MIN:g}",
             "C=routes/gtu/combustor/cfd/calib_v3_chain.sh", "S=routes/gtu/combustor/cfd/calib_sandiaD.sh",
             f"T={FDAB_TEMPLATE}", "mkdir -p \"$GTU_OUT/setup\""]
    lines += _v3_setup_subshell(_v3_setup_roles())
    probes = [("P1", "kEpsilon", 1.52), ("P2", "LaunderSharmaKE", 1.52), ("P3", "realizableKE", None),
              ("P4", "kEpsilonPope", 1.52)]
    np_a, np_t = 12, 16
    for i, (p, turb, c1) in enumerate(probes, 1):
        lines.append(f"bash $C {_chain_args(turb, c1, 'm3g', 'v2005', 'tnf', 'tud', '')} --np {np_a} --stages tdac "
                     f"--init fdab --hot-a {V3_ITERS['probe_tdac']} --write-a {V3_ITERS['probe_write']} --keep "
                     f"{V3_ITERS['probe_keep']} --deadline $DL --share-a 100 --template $T "
                     f"> \"$GTU_OUT/_chain_{p}.log\" 2>&1 & P{i}=$!")
    lines.append(f"bash $S --calib v3 --turb kEpsilon --c1 1.52 --mesh m3g --chem tight --init fdab --hot "
                 f"{V3_ITERS['probe_tight']} --write 25 --keep {V3_ITERS['probe_keep']} --np {np_t} --stop-at $DL "
                 f"--template $T --out \"$GTU_OUT\" --name {v3_name('kEpsilon', 1.52, 'm3g', 'tight', 'v2005')} "
                 "> \"$GTU_OUT/_P5.log\" 2>&1 & P5=$!")
    lines.append("RC=0; " + "; ".join(f"wait $P{i}; R{i}=$?; [ $R{i} -eq 0 ] || RC=$R{i}" for i in range(1, 6))
                 + "; wait $PS; RS=$?; [ $RS -eq 0 ] || RC=$RS")
    lines.append("printf '{\"probe\": \"v3\", \"codes\": [%s], \"setup_code\": %s}\\n' \"$R1,$R2,$R3,$R4,$R5\" \"$RS\" "
                 "> \"$GTU_OUT/_part.json\"")
    lines.append("exit $RC")
    job = dict(name="calib-sandiaD-v3-probe", max_min=mm, command="\n".join(lines))
    c = cells["m3g"]
    tdac = _v3_case_cost(tm, c, V3_ITERS["probe_tdac"], "tdac", np_a)
    tight = _v3_case_cost(tm, c, V3_ITERS["probe_tight"], "tight", np_t)
    mh = mm / 60.0
    est = dict(machine_hours=dict(expected=mh, planning=mh, watchdog_cap=mh), outputs_gb=0.3,
               usd=money(mh, 0.3, 60), usd_planning_hours=money(mh, 0.3, 60)["total_planning"],
               solve_min=dict(P1_P4_tdac_400=dict((e, v / 60.0) for e, v in tdac.items()),
                              P5_tight_50=dict((e, v / 60.0) for e, v in tight.items()), window_min=avail),
               timing=dict((k, {e: tm["rates"][k][e] for e in ("expected", "planning", "min", "n")}) for k in tm["rates"]),
               note="машино-часы - весь сторож; по ставке планирования P1-P5 не доходят до конца в окне - мягкий срок "
                    "(stopAt writeNow): проба меряет цену итерации и проверяет постановку, вердикта нет")
    acceptance = [
        "setup/_codes.txt: все варианты A и типы B - код 0 (чтение обратно _v3_readback.tsv, код 21 - расхождение)",
        "P1-P4: _status.json - exit_code 0 или 32 (выборка; на v2512 - проверить) и записи с химией; run.RASModel_in_log - "
        "kEpsilon, LaunderSharmaKE, realizableKE, kEpsilon; у P4 run.pope_lines_in_log > 0 (coded fvOption собран и "
        "работает); не собран - A8 и A9 снимаются (волна A - 5 машин)",
        "P2 (LaunderSharmaKE): нет FPE в log.reactingFoam (стенки k = ε = 1e-10)",
        "P5: цена итерации tight на m3g по log.reactingFoam.gz (ExecutionTime) - пересчитать сроки волны B",
        "maxDeltaT 3e-4: нет расхождения (T в пределах 290-2300 K, без FOAM FATAL) у P1-P4",
        "sandiaD_check3.py --case <P1..P5> --out ...: variant_check.ok у всех; inlet_profiles - 51,64 и 13,59 м/с"]
    return dict(
        _comment=("Проба калибровки v3 Sandia D (README камеры, «Калибровка v3», волна 0): до jobs_calib_v3a.json. "
                  "Сгенерировано make_jobs_l123.py --only calib_v3_probe."),
        defaults=dict(instance_type="c7a.16xlarge", fallback_types=list(V2_FALLBACK), image="al2023", disk_gb=30,
                      max_min=mm, container=IMG, container_setup=CSETUP),
        jobs=[job], acceptance=acceptance, estimate=est)


# ---------------------------------------------------------------------------- проба 2 (README камеры, «Проба 2»)
C5D5_SUMMARY_REL = "routes/gtu/combustor/calib_aws/20261206T223201Z-c5d5/c5d5_summary.json"
C5D5_SUMMARY = os.path.join(REPO, C5D5_SUMMARY_REL)
NO_C5D5 = ("сводки c5d5 нет ({}): ставка пробы 2 и волны A - из неё (агрегаты по журналам AWS пишет сессия с "
           "журналами); пакет не собирается")
# write_pope: у Q5 20 итераций - запись 50 не наступила бы, код 32 «нет записей с химией» шёл бы всегда; запись каждые 10
# даёт записи 5010 и 5020, сборку reconstructPar и выборку с поправкой Pope (код 0 - G1 без допуска 32)
V3_PROBE2 = dict(max_min=120, post_min=8, hot=420, hot_frozen=1000, hot_pope=20, write=50, write_pope=10, keep=3,
                 case_setup_min=3)
V3_PROBE2_TAU_W = "6e-6"
# id, изменение против P1 c5d5 (одно), ключ цепочки, np, итераций (ключ V3_PROBE2), проверяемый механизм
V3_PROBE2_CASES = (
    ("Q0", "нет (повтор P1; fieldMinMax чисел не меняет)", "", 12, "hot", "детерминизм; где и что срывается первым"),
    ("Q1", "--max-dt 1e-4 (значение v2, отказ от T6)", "--max-dt 1e-4", 12, "hot",
     "потолок шага LTS в крупных ячейках: спутный поток, дальнее поле, хвост z > 0,5 м вне отображения"),
    ("Q2", "--mesh m2p", "--mesh m2p", 12, "hot", "разрешение ближнего поля и отношение сеток при отображении"),
    ("Q3", f"--isat-tau-width {V3_PROBE2_TAU_W} (tabulation.scaleFactor.deltaT 2e-3)",
     f"--isat-tau-width {V3_PROBE2_TAU_W}", 20, "hot", "слепота ISAT к tau* EDC (химия, ранг 1, C1)"),
    ("Q4", "--frozen: chemistry off в фазе с химией", "--frozen", 2, "hot_frozen",
     "нужна ли химия вообще - против чистого переходного процесса потока от отображённого старта"),
    ("Q5", "--turb kEpsilonPope с исправленной записью (codeCorrect, codeConstrain)", "--turb kEpsilonPope", 2,
     "hot_pope", "coded fvOption собирается и работает на v2512"))
V3_PROBE2_SETUP_NEW = (   # три новых ключа (и окно ISAT на tight - волна B держит то же окно 6e-6 с)
    ("N_tw", f"--turb kEpsilon --c1 1.52 --mesh m3g --init fdab --isat-tau-width {V3_PROBE2_TAU_W}"),
    ("N_tw_tight", f"--turb kEpsilon --c1 1.52 --mesh m3g --chem tight --init fdab --isat-tau-width {V3_PROBE2_TAU_W}"),
    ("N_frz", "--turb kEpsilon --c1 1.52 --mesh m3g --init fdab --frozen"),
    ("N_diag", "--turb kEpsilon --c1 1.52 --mesh m3g --init fdab --diag"))


def c5d5_rate(path=None):
    """ставка P1 c5d5 (kEpsilon 1,52, m3g, tdac, np 12) из сводки: ожидание - среднее по последним 100 итерациям,
    планирование - вся фаза с химией / n_hot (со стартом); нет файла - SystemExit «сводки c5d5 нет»"""
    path = path or C5D5_SUMMARY
    if not os.path.exists(path):
        raise SystemExit(NO_C5D5.format(os.path.relpath(path, REPO)))
    d = json.load(open(path, encoding="utf-8"))
    if d.get("schema") != "c5d5_summary/1":
        raise SystemExit(f"{os.path.relpath(path, REPO)}: схема {d.get('schema')!r}, нужна c5d5_summary/1")
    v = {x["id"]: x for x in d["variants"]}
    p1 = v["P1"]
    if (p1.get("np"), p1.get("chem"), p1.get("turb")) != (12, "tdac", "kEpsilon"):
        raise SystemExit("сводка c5d5: P1 не kEpsilon / tdac / np 12")
    hot_s = (p1.get("status") or {}).get("phases_s", {}).get("hot")
    return dict(file=os.path.relpath(path, REPO), sha256=sha256_file(path), case=p1["case"], np=p1["np"],
                s_per_iter=dict(expected=p1["s_per_iter_mean_last100"], planning=hot_s / p1["n_hot"]),
                n_hot=p1["n_hot"], hot_phase_s=hot_s, collapse_iter=p1["collapse_iter"], fatal_iter=p1["fatal_iter"],
                fatal_rank=p1["fatal_rank"], cores_busy_total=p1.get("cores_busy_total"),
                collapse={k: dict(collapse_iter=x.get("collapse_iter"), fatal_iter=x.get("fatal_iter"),
                                  fatal_rank=x.get("fatal_rank"), n_hot=x.get("n_hot"),
                                  exit_code=(x.get("status") or {}).get("exit_code"))
                          for k, x in sorted(v.items())},
                fields=["variants[P1].s_per_iter_mean_last100", "variants[P1].status.phases_s.hot",
                        "variants[P1].n_hot", "variants[*].collapse_iter, fatal_iter, fatal_rank"],
                note="замер с 64 занятыми ядрами по сводке (cores_busy_total); P4 упал на 3-й с, P3 - на 1244-й, P2 - "
                     "на 1460-й - фактическая загрузка на части окна ниже; планирование - вся фаза с химией / n_hot")


def pkg_calib_v3_probe2(summary=None):
    """Проба 2 камеры (README, «Калибровка v3», «Проба 2»): одна машина, сторож 120 мин - Q0-Q5 из одного горячего
    старта fdab, у всех --diag; ворота и правило волны A - sandiaD_probe_digest.py (записаны до прогона); фоновый
    --setup-only вариантов A, типов B и трёх новых ключей. Ставка - сводка c5d5 (P1)."""
    import sandiaD_probe_digest as D
    rate = c5d5_rate(summary)
    cells = v3_cells()
    P = V3_PROBE2
    mm = P["max_min"]
    avail_min = mm - SETUP_MIN - UPLOAD_MIN - P["post_min"]
    dl_s = int(avail_min * 60)
    lines = [ROOT_ENV, f"DL=$(( $(date +%s) + {dl_s} ))   # мягкий срок: сторож {mm} мин - установка {SETUP_MIN:g} - "
                       f"выгрузка {UPLOAD_MIN:g} - сборка/выборка {P['post_min']:g} (21fe: reconstructPar и sample <= 2 с)",
             "C=routes/gtu/combustor/cfd/calib_v3_chain.sh", "S=routes/gtu/combustor/cfd/calib_sandiaD.sh",
             f"T={FDAB_TEMPLATE}", "mkdir -p \"$GTU_OUT/setup\""]
    setups = _v3_setup_roles() + list(V3_PROBE2_SETUP_NEW)
    lines += _v3_setup_subshell(setups)
    cases, sp = [], rate["s_per_iter"]
    for i, (q, change, flag, np_, hot_key, why) in enumerate(V3_PROBE2_CASES, 1):
        turb = "kEpsilonPope" if flag == "--turb kEpsilonPope" else "kEpsilon"
        mesh = "m2p" if flag == "--mesh m2p" else "m3g"
        tag = q.lower()
        extra = "" if flag in ("", "--turb kEpsilonPope", "--mesh m2p") else " " + flag
        hot = P[hot_key]
        wr = P["write_pope"] if hot_key == "hot_pope" else P["write"]
        if wr > hot:
            raise SystemExit(f"проба 2, {q}: запись {wr} > итераций {hot} - записей с химией не будет (код 32)")
        lines.append(f"bash $C {_chain_args(turb, 1.52, mesh, 'v2005', 'tnf', 'tud', tag)}{extra} --np {np_} "
                     f"--stages tdac --init fdab --hot-a {hot} --write-a {wr} --keep {P['keep']} --diag "
                     f"--deadline $DL --share-a 100 --template $T > \"$GTU_OUT/_chain_{q}.log\" 2>&1 & P{i}=$!")
        if q in ("Q0", "Q1"):           # та же химия tdac: EDC интегрирует по tau*, а не по шагу LTS
            s_it, basis = dict(sp), "замер P1 c5d5 (np 12, m3g)"
        elif q == "Q2":
            s_it = {e: x * cells["m2p"] / cells["m3g"] for e, x in sp.items()}
            basis = "оценка: P1 c5d5 × ячейки m2p / m3g"
        elif q == "Q3":
            s_it = dict(expected=1.5 * sp["expected"] * 12 / np_, planning=4.0 * sp["planning"] * 12 / np_)
            basis = "оценка: P1 c5d5 × 12/20 × 1,5-4 (догадка плана: maxNLeafs заполняется быстрее); при ×3 и выше - " \
                    "INCONCLUSIVE"
        elif q == "Q4":
            s_it, basis = dict(expected=2.0, planning=4.0), "оценка: 2-4 с/итерацию на np 2 (догадка плана)"
        else:
            s_it = {e: x * 12 / np_ for e, x in sp.items()}
            basis = "оценка: P1 c5d5 × 12/2 (линейно; химия та же, плюс поправка Pope)"
        solve_s = dl_s - P["case_setup_min"] * 60
        win = {e: int(solve_s / x) for e, x in s_it.items()}        # итераций в окне до мягкого срока
        cases.append(dict(id=q, case=v3_name(turb, 1.52, mesh, "tdac", "v2005", tag), change=change, np=np_, hot_iters=hot,
                          write=wr, end_time=5000 + hot, mechanism=why, s_per_iter=s_it, s_per_iter_basis=basis,
                          iterations_window=win, iterations_fit={e: min(hot, w) for e, w in win.items()},
                          estimate=q not in ("Q0", "Q1")))
    n = len(V3_PROBE2_CASES)
    lines.append("RC=0; " + "; ".join(f"wait $P{i}; R{i}=$?; [ $R{i} -eq 0 ] || RC=$R{i}" for i in range(1, n + 1))
                 + "; wait $PS; RS=$?; [ $RS -eq 0 ] || RC=$RS")
    lines.append("printf '{\"probe\": \"v3-probe2\", \"codes\": [%s], \"setup_code\": %s}\\n' \""
                 + ",".join(f"$R{i}" for i in range(1, n + 1)) + "\" \"$RS\" > \"$GTU_OUT/_part.json\"")
    lines.append("python3 routes/gtu/combustor/sandiaD_probe_digest.py --run-dir \"$GTU_OUT\" --out "
                 "\"$GTU_OUT/probe2_results.json\" > \"$GTU_OUT/_digest.log\" 2>&1 || true   # разбор - только агрегаты")
    lines.append("exit $RC")
    job = dict(name="calib-sandiaD-v3-probe2", max_min=mm, command="\n".join(lines))
    cores = sum(c["np"] for c in cases) + 1
    np12 = [c for c in cases if c["np"] == 12 and c["id"] in ("Q0", "Q1")]
    mh = mm / 60.0
    gb = 0.5
    est = dict(machine_hours=dict(expected=mh, planning=mh, watchdog_cap=mh), outputs_gb=gb,
               usd=money(mh, gb, 30), usd_planning_hours=money(mh, gb, 30)["total_planning"],
               cores=dict(cases={c["id"]: c["np"] for c in cases}, setup=1, total=cores, vcpu=VCPU),
               deadline_offset_s=dl_s, case_setup_min=P["case_setup_min"],
               solve_window_s=dl_s - P["case_setup_min"] * 60,
               fits_400_np12={e: all(c["iterations_window"][e] >= 400 for c in np12) for e in ("expected", "planning")},
               cases=cases, rate=rate,
               note="машино-часы - весь сторож; ставка Q0 и Q1 - замер P1 c5d5, Q2-Q5 - оценка (s_per_iter_basis); "
                    "доживание до 300-400 итераций не доказывает устойчивость на 8000; доллары - оценка")
    return dict(
        _comment=("Проба 2 калибровки v3 Sandia D (README камеры, «Калибровка v3», «Проба 2»): Q0-Q5 из горячего старта "
                  "fdab после срыва c5d5. Разбор - sandiaD_probe_digest.py --run-dir <прогон> -> probe2_results.json "
                  "(ворота gates и правило волны A wave_a_fix). Сгенерировано make_jobs_l123.py --only calib_v3_probe2."),
        stage="v3-probe2",
        defaults=dict(instance_type="c7a.16xlarge", fallback_types=list(V2_FALLBACK), image="al2023", disk_gb=30,
                      max_min=mm, container=IMG, container_setup=CSETUP),
        jobs=[job], gates=D.GATES, acceptance=D.acceptance(),
        plan=dict(design="проба 2 (план пробы 2, разделы 0-1): по одному изменению против P1 c5d5 в каждом варианте",
                  common="--stages tdac --init fdab --c1 1.52 --edc v2005 --diag --write-a "
                         f"{P['write']} (Q5 - {P['write_pope']}: 20 итераций) --keep {P['keep']} --deadline $DL "
                         "--share-a 100 --template $T",
                  cases=[dict(id=c["id"], case=c["case"], change=c["change"], np=c["np"], hot_iters=c["hot_iters"],
                              write=c["write"], mechanism=c["mechanism"]) for c in cases],
                  setup_only=[r for r, _ in setups], c5d5_record="routes/gtu/combustor/jobs_calib_v3_probe.json "
                                                                   "(не пересобирается)"),
        estimate=est)


# ---------------------------------------------------------------------------- проба 3 (README камеры, «Проба 3»)
PROBE2_RESULTS_REL = "routes/gtu/combustor/calib_aws/20261207T032543Z-6ec0/probe2_results.json"
PROBE2_RESULTS = os.path.join(REPO, PROBE2_RESULTS_REL)
# сторож 210 мин на машину (проба 2 - 120): R11 (H5, nOuterCorrectors 2 - около ×2 к P1, оценка) с делёжкой машины A
# помещается впритык (оценка); R1 (холодный старт, проверка воспламенения) считает до мягкого срока -
# установление пламени на m3g (5 790-12 400 итераций с химией, sandiaD_probe3_digest.FLAME - оценка) в 210 мин не
# помещается ни по одной ставке: ожидается IGNITION_ONLY (записано до прогона), полный холодный старт - проба 4
V3_PROBE3 = dict(max_min=210, post_min=8, case_setup_min=3, par_eff=0.7, out_gb=1.0)
# делёжка машины (круг 4, оценка): ставка планирования × max(1, занятых ядер машины пробы 3 / средних занятых ядер в окне
# замера ставки); окно замера - последние 100 итераций (P1 c5d5: 100 × s_per_iter_mean_last100; Q4 пробы 2: 100 × clock),
# занятость - Σ np вариантов той же машины × доля окна, пока они считали (конец - phases_s.hot у c5d5, n_hot × clock у
# пробы 2: старт вместе - допущение); ожидание не меняется. c7a.16xlarge - 64 физических ядра без SMT
V3_PROBE3_SHARE = dict(window_iters=100, h5_cost=2.0)
# образ пробы 3 - по дайджесту: тег 2512 на Docker Hub (API 10.12.2026) последний раз выложен 23.01.2026 14:01:51 UTC -
# тот же, что у проб 1-2 (тег с тех пор не перевыкладывался); индекс (amd64 + arm64). Сборка dynamicCode R7 и
# вердикты пробы 3 привязаны к образу, а не к подвижному тегу (runner.py IMAGE_REF_RE принимает имя:тег@sha256:)
IMG_PROBE3 = IMG + "@sha256:33fb575aa9980d2bc42fd58c75ae698c489293ba30c991380fe3f899c622f319"
V3_PROBE3_MACHINES = dict(A="горячий старт fdab: контроль R0, шов R3, пилот R4, H5 (мода оси) R11, Pope R7; фоном "
                            "--setup-only",
                          B="холодный старт m3g R1 на np 44 (проверка воспламенения до мягкого срока, flameProbes), "
                            "спутный поток R5 на np 12 и поток без химии R8-R10")
V3_PROBE3_SETUP_NEW = (   # новые ключи пробы 3: сетка m3t, холодный старт v3, H5 (R11), Pope с защитой оси
    ("N_m3t", "--turb kEpsilon --c1 1.52 --mesh m3t --init fdab"),
    ("N_cold", "--turb kEpsilon --c1 1.52 --mesh m3g --init cold --cold 5300"),
    ("N_h5", "--turb kEpsilon --c1 1.52 --mesh m3g --init fdab --rdt-damping 0.5 --n-outer 2"),
    ("N_pope", "--turb kEpsilonPope --c1 1.52 --mesh m3g --init fdab"),
    ("N_frz_m3t", "--turb kEpsilon --c1 1.52 --mesh m3t --init fdab --frozen"))


def probe2_rates(path=None):
    """ставки вариантов пробы 2 (6ec0) из probe2_results.json: с/итерацию по последним 100 итерациям (exec, clock)"""
    path = path or PROBE2_RESULTS
    if not os.path.exists(path):
        raise SystemExit(f"итога пробы 2 нет ({os.path.relpath(path, REPO)}): ставки пробы 3 - из него; пакет не собирается")
    d = json.load(open(path, encoding="utf-8"))
    if d.get("schema") != "sandiaD_probe2/1":
        raise SystemExit(f"{os.path.relpath(path, REPO)}: схема {d.get('schema')!r}, нужна sandiaD_probe2/1")
    v = d["variants"]
    return dict(file=os.path.relpath(path, REPO), sha256=sha256_file(path),
                **{k: dict(np=v[k]["np"], exec=v[k]["s_per_iter_last"], clock=v[k]["s_per_iter_clock_last"],
                           n_hot=v[k]["n_hot"], last_iter=v[k]["last_iter"], exit_code=v[k]["exit_code"])
                   for k in ("Q0", "Q1", "Q2", "Q3", "Q4")},
                fields=["variants[Q0,Q1,Q2,Q3,Q4].s_per_iter_last (exec)", "variants[*].s_per_iter_clock_last (clock)"])


def _probe3_rate(c, sp, p2, cells, eff):
    """ставка варианта пробы 3 (с/итерацию; холодный старт - и фаза без химии) и её основание"""
    np_, ratio_p = c["np"], sp["planning"] / sp["expected"]
    hot = c.get("mesh", "m3g") if c["start"] != "frozen" else None
    if c["start"] == "frozen":
        r = dict(expected=p2["Q4"]["exec"] * 2 / np_, planning=p2["Q4"]["clock"] * 2 / np_)
        return r, None, "замер Q4 пробы 2 (np 2, m3g, без химии): exec - ожидание, clock - планирование"
    if c["start"] == "cold":
        cold = dict(expected=p2["Q4"]["exec"] * 2 / np_, planning=p2["Q4"]["clock"] * 2 / np_ / eff)
        r = dict(expected=sp["expected"] * 12 / np_, planning=sp["planning"] * 12 / np_ / eff)
        return r, cold, (f"оценка: без химии - Q4 пробы 2 × 2/{np_}, с химией - P1 c5d5 × 12/{np_}; планирование / "
                         f"{eff:g} (параллельная доля на np > 12 - допущение)")
    if c["id"] == "R11":
        k = V3_PROBE3_SHARE["h5_cost"]
        return ({e: x * k * 12 / np_ for e, x in sp.items()}, None,
                f"оценка: P1 c5d5 × {k:g} (nOuterCorrectors 2: p-U-h-Y и химия дважды за итерацию - верхняя оценка; "
                "rDeltaTDampingCoeff шаг не удлиняет)")
    if hot == "m3t":
        return ({e: x * cells["m3t"] / cells["m3g"] * 12 / np_ for e, x in sp.items()}, None,
                "оценка: P1 c5d5 × ячейки m3t / m3g")
    r = {e: x * 12 / np_ for e, x in sp.items()}
    if c["id"] == "R0":
        return r, None, "замер P1 c5d5 и Q0 пробы 2 (np 12, m3g)"
    return r, None, f"оценка: P1 c5d5 × 12/{np_}" + (" (химия та же, плюс поправка Pope и сборка кода)"
                                                     if c["start"] == "pope" else "")


def _busy(intervals, end_ref, width):
    """средних занятых ядер в окне [end_ref - width, end_ref]: intervals - (np, конец с) от общего старта"""
    lo = max(0.0, end_ref - width)
    return sum(n * max(0.0, min(e, end_ref) - lo) for n, e in intervals) / (end_ref - lo)


def c5d5_busy(path=None):
    """занятость машины c5d5 в окне ставки P1 (последние 100 итераций): Σ np × доля окна по phases_s.hot вариантов"""
    path = path or C5D5_SUMMARY
    d = json.load(open(path, encoding="utf-8"))
    v = {x["id"]: x for x in d["variants"]}
    p1 = v["P1"]
    end = p1["status"]["phases_s"]["hot"]
    w = V3_PROBE3_SHARE["window_iters"] * p1["s_per_iter_mean_last100"]
    iv = [(x["np"], (x.get("status") or {}).get("phases_s", {}).get("hot") or 0) for x in v.values()]
    return dict(busy=_busy(iv, end, w), window_s=[round(max(0.0, end - w), 1), end],
                intervals={k: [x["np"], (x.get("status") or {}).get("phases_s", {}).get("hot")] for k, x in sorted(v.items())},
                basis="c5d5_summary.json: variants[*].np, status.phases_s.hot; окно - 100 × P1 s_per_iter_mean_last100")


def probe2_busy(p2):
    """занятость машины пробы 2 в окне ставки Q4 (последние 100 итераций): концы - n_hot × clock (старт вместе -
    допущение; Q5 сорвался на старте, фон --setup-only не считается)"""
    ends = {k: p2[k]["n_hot"] * p2[k]["clock"] for k in ("Q0", "Q1", "Q2", "Q3", "Q4")}
    end = ends["Q4"]
    w = min(V3_PROBE3_SHARE["window_iters"], p2["Q4"]["n_hot"]) * p2["Q4"]["clock"]
    return dict(busy=_busy([(p2[k]["np"], e) for k, e in ends.items()], end, w),
                window_s=[round(max(0.0, end - w), 1), round(end, 1)], ends_s={k: round(e, 1) for k, e in ends.items()},
                basis="probe2_results.json: variants[Q0-Q4].np, n_hot × s_per_iter_clock_last (оценка концов)")


def _probe3_cold_outlook(c, win, s_it, cold_it, D3):
    """холодный старт пробы 3: установится ли пламя в окне (оценка FLAME['iters_est']) и сколько стоит полный холодный
    старт продолжением последней записи R1 (проба 4) - всё оценка"""
    lo, hi = (D3.FLAME["iters_est"][k] + D3.SURVIVE_MIN for k in ("low", "high"))
    exp = "SURVIVED возможен" if win["expected"] >= lo else "IGNITION_ONLY"
    if exp != c.get("expect"):
        raise SystemExit(f"проба 3, {c['id']}: записано до прогона «ожидается {c.get('expect')}», а по окну "
                         f"{win['expected']} и оценке установления {lo}-{hi} - {exp}: пересмотрите CASES")
    rest = {k: {e: max(0, n - win[e]) for e in win} for k, n in (("low", lo), ("high", hi))}
    hours = {k: {e: round(v[e] * s_it[e] / 3600.0, 2) for e in v} for k, v in rest.items()}
    return dict(flame_estimate=dict(established_iters=D3.FLAME["iters_est"], need_with_survive=dict(low=lo, high=hi),
                                    basis="FLAME (fdab m1 2500 × 2,31 по ячейке оси или × 4,96 по рядам до z/D 45) - "
                                          "оценка"),
                expected_verdict=exp,
                full_cold_start=dict(how="проба 4: продолжение последней записи R1 (--init case:) на m3g тем же np до "
                                         "наблюдаемого установления пламени и ещё 300 итераций",
                                     iterations_after_probe3=rest, hours_at_probe3_rate=hours,
                                     note="длину пробы 4 задаёт замер R1 (station_arrival, rate_profile), а не эта оценка"))


def pkg_calib_v3_probe3(summary=None, probe2=None):
    """Проба 3 камеры (README, «Калибровка v3», «Проба 3»): две машины, сторож 210 мин. A - горячий старт fdab: R0 контроль,
    R3 шов или выход (m3t), R4 пилот bulk, R11 H5 (мода оси: rDeltaTDampingCoeff 0,5, nOuterCorrectors 2; np 12), R7 Pope
    не от root; фоном --setup-only. B - холодный старт m3g R1 (5300 итераций без химии, с химией - до мягкого срока:
    проверка воспламенения, ожидается IGNITION_ONLY), R5 спутный v2 (np 12) и поток без химии R8-R10. R2 (Q1 + Q2 + Q3)
    снят в круге 4: диагноз моды оси заменил правило 4 пробы 2, в 13 свободных ядер A не помещается (dropped). Вердикт
    «срыв» и правило волны A - sandiaD_probe3_digest.py (записаны до прогона). Ставки - сводка c5d5 (P1) и итог пробы 2;
    планирование - с делёжкой машины (V3_PROBE3_SHARE, оценка)."""
    import sandiaD_probe3_digest as D3
    import sandiaD_probe_digest as D
    sys.path.insert(0, os.path.join(HERE, "cfd"))
    import sandiaD_mesh3 as SM3
    rate, p2 = c5d5_rate(summary), probe2_rates(probe2)
    busy = dict(P1=c5d5_busy(summary), Q4=probe2_busy(p2))
    cells = {m: SM3.spec(m)["cells"] for m in SM3.MESHES}
    P = V3_PROBE3
    cores = {m: sum(c["np"] for c in D3.CASES if c["machine"] == m) + (1 if m == "A" else 0) for m in ("A", "B")}
    for m, n in cores.items():
        if n > VCPU:
            raise SystemExit(f"проба 3, машина {m}: ядер {n} > {VCPU}")

    def share(mach, ref):
        return max(1.0, cores[mach] / busy[ref]["busy"])
    mm = P["max_min"]
    dl_s = int((mm - SETUP_MIN - UPLOAD_MIN - P["post_min"]) * 60)
    solve_s = dl_s - P["case_setup_min"] * 60
    head = [ROOT_ENV, f"DL=$(( $(date +%s) + {dl_s} ))   # мягкий срок: сторож {mm} мин - установка {SETUP_MIN:g} - "
                      f"выгрузка {UPLOAD_MIN:g} - сборка/выборка {P['post_min']:g}",
            "C=routes/gtu/combustor/cfd/calib_v3_chain.sh", "S=routes/gtu/combustor/cfd/calib_sandiaD.sh",
            f"T={FDAB_TEMPLATE}"]
    setups = _v3_setup_roles() + list(V3_PROBE2_SETUP_NEW) + list(V3_PROBE3_SETUP_NEW)
    jobs, cases, sp = [], [], rate["s_per_iter"]
    for mach in ("A", "B"):
        lines = list(head)
        if mach == "A":
            lines.append("mkdir -p \"$GTU_OUT/setup\"")
            lines += _v3_setup_subshell(setups)
        mc = [c for c in D3.CASES if c["machine"] == mach]
        for i, c in enumerate(mc, 1):
            turb, mesh = c.get("turb", "kEpsilon"), c.get("mesh", "m3g")
            if c["write"] > c["hot"]:
                raise SystemExit(f"проба 3, {c['id']}: запись {c['write']} > итераций {c['hot']} - записей с химией нет")
            init = "" if "--init" in c["args"] else " --init fdab"
            extra = (" " + c["args"]) if c["args"] else ""
            lines.append(f"bash $C {_chain_args(turb, 1.52, mesh, 'v2005', c.get('coflow', 'tnf'), c.get('pilot', 'tud'), c['tag'])}"
                         f"{extra} --np {c['np']} --stages tdac{init} --hot-a {c['hot']} --write-a {c['write']} "
                         f"--keep {c['keep']} --diag --deadline $DL --share-a 100 --template $T "
                         f"> \"$GTU_OUT/_chain_{c['id']}.log\" 2>&1 & P{i}=$!")
            s_it, cold_it, basis = _probe3_rate(c, sp, p2, cells, P["par_eff"])
            ref = "Q4" if c["start"] == "frozen" else "P1"
            f_hot, f_cold = share(mach, ref), share(mach, "Q4")
            s_it0, cold_it0 = dict(s_it), (dict(cold_it) if cold_it else None)
            s_it = dict(s_it, planning=s_it["planning"] * f_hot)
            if cold_it:
                cold_it = dict(cold_it, planning=cold_it["planning"] * f_cold)
            cont = dict(machine_cores=cores[mach], measured_busy=busy[ref]["busy"], measured_ref=ref, factor=round(f_hot, 4),
                        **(dict(cold_measured_busy=busy["Q4"]["busy"], cold_factor=round(f_cold, 4)) if cold_it else {}),
                        s_per_iter_planning_alone=s_it0["planning"],
                        **(dict(s_per_iter_cold_planning_alone=cold_it0["planning"]) if cold_it0 else {}),
                        note="оценка: планирование × max(1, ядер машины / занятых в окне замера); ожидание не меняется")
            need = D3.IGNITION_CHECK["min_iters"] if c["start"] == "cold" else D3.EXCL["mapped"] + D3.SURVIVE_MIN
            if c["start"] == "pope":
                need = D.Q5_RULE["iters"]
            if c["id"] == "R0":
                need = D.Q0_EXPECT["iter"] + D.Q0_EXPECT["tol"] - 5000
            win = {}
            for e in ("expected", "planning"):
                left = solve_s - (c["cold"] * cold_it[e] if cold_it else 0)
                win[e] = int(left / s_it[e]) if left > 0 else 0
            pe = {}
            if c["start"] == "cold":     # круг 5: доля np > 12, при которой окно планирования ровно равно нужному (оценка)
                a0, b0 = cold_it["planning"] * P["par_eff"], s_it["planning"] * P["par_eff"]
                pe = dict(par_eff_break_even=dict(
                    planning=round((need * b0 + c["cold"] * a0) / solve_s, 4), assumed=P["par_eff"], need=need,
                    formula="окно(e) = (solve_s e - cold a0) / b0, a0 и b0 - ставки планирования без доли; e* - окно = need",
                    note="оценка: доля на np 44 (582 ячейки на ранг, z-слои simple 1 1 44) не замерена - m3g считался до "
                         "np 20; ниже e* R1 не наберёт 600 итераций с химией (SHORT, вывода нет), ставку покажет "
                         "rate_profile фаз без химии и с химией"))
            cases.append(dict(id=c["id"], machine=mach, case=v3_name(turb, 1.52, mesh, "tdac", "v2005", c["tag"]),
                              change=c["change"], np=c["np"], cold_iters=c["cold"], hot_iters=c["hot"], write=c["write"],
                              keep=c["keep"], start=c["start"], mechanism=c["why"], s_per_iter=s_it,
                              s_per_iter_cold=cold_it, s_per_iter_basis=basis, contention=cont,
                              s_per_iter_np12_equiv={e: x * c["np"] / 12.0 for e, x in s_it.items()},
                              affordable_estimate={e: x * c["np"] / 12.0 <= D.AFFORD["max_s_per_iter_np12"]
                                                   for e, x in s_it.items()} if c["start"] != "frozen" else None,
                              iterations_window=win, iterations_needed=need,
                              fits={e: min(c["hot"], w) >= need for e, w in win.items()}, estimate=c["id"] != "R0", **pe,
                              **(_probe3_cold_outlook(c, win, s_it, cold_it, D3) if c["start"] == "cold" else {})))
        for x in cases:
            if x["machine"] == mach and not x["fits"]["planning"]:
                raise SystemExit(f"проба 3, {x['id']}: " + ("холодный старт" if x["start"] == "cold" else "вариант")
                                 + f" не помещается в окно {mm} мин по ставке планирования (нужно {x['iterations_needed']}"
                                 f" итераций с химией, окно {x['iterations_window']['planning']})")
        n = len(mc)
        tail = "; wait $PS; RS=$?; [ $RS -eq 0 ] || RC=$RS" if mach == "A" else "; RS=null"
        lines.append("RC=0; " + "; ".join(f"wait $P{i}; E{i}=$?; [ $E{i} -eq 0 ] || RC=$E{i}" for i in range(1, n + 1))
                     + tail)
        lines.append(f"printf '{{\"probe\": \"v3-probe3\", \"machine\": \"{mach}\", \"ids\": [%s], \"codes\": [%s], "
                     "\"setup_code\": %s}\\n' \"" + ",".join(f"\\\"{c['id']}\\\"" for c in mc) + "\" \""
                     + ",".join(f"$E{i}" for i in range(1, n + 1)) + "\" \"$RS\" > \"$GTU_OUT/_part.json\"")
        lines.append("python3 routes/gtu/combustor/sandiaD_probe3_digest.py --run-dir \"$GTU_OUT\" --out "
                     f"\"$GTU_OUT/probe3_results_{mach}.json\" > \"$GTU_OUT/_digest.log\" 2>&1 || true   # агрегаты")
        lines.append("exit $RC")
        jobs.append(dict(name=f"calib-sandiaD-v3-probe3-{mach.lower()}", max_min=mm, command="\n".join(lines)))
    if cores != {m: sum(c["np"] for c in cases if c["machine"] == m) + (1 if m == "A" else 0) for m in ("A", "B")}:
        raise SystemExit("проба 3: ядра по вариантам пакета не сходятся с CASES")
    # Q1 + Q2 + Q3 (правило 4 пробы 2) - отдельным вариантом низкого приоритета только в свободные ядра A, без отъёма у
    # других (круг 4): ожидание - Q3 × Q2/Q0 × Q1/Q0 × 20/np; помещается - пересмотреть CASES (снят как не помещающийся)
    free_a = VCPU - cores["A"]
    k2, k1 = p2["Q2"]["exec"] / p2["Q0"]["exec"], p2["Q1"]["exec"] / p2["Q0"]["exec"]
    ce = p2["Q3"]["exec"] * k2 * k1 * 20 / free_a if free_a > 0 else None
    cp = (ce * sp["planning"] / sp["expected"] * max(1.0, VCPU / busy["P1"]["busy"])) if ce else None
    need_c = D3.EXCL["mapped"] + D3.SURVIVE_MIN
    cwin = {e: (int(solve_s / x) if x else 0) for e, x in (("expected", ce), ("planning", cp))}
    dropped = dict(id="Q1+Q2+Q3", was="R2 (np 20, m2p + --max-dt 1e-4 + --isat-tau-width 6e-6)", np_free_A=free_a,
                   free_B=VCPU - cores["B"], s_per_iter=dict(expected=ce, planning=cp), iterations_window=cwin,
                   iterations_needed=need_c, fits={e: w >= need_c for e, w in cwin.items()},
                   basis="оценка: Q3 пробы 2 (np 20) × Q2/Q0 × Q1/Q0 × 20/свободных ядер A; планирование × планирование/"
                         "ожидание P1 × 64/занятых в окне P1 (машина A полна)",
                   why="снят (круг 4): диагноз моды оси (проба 2: max(T) и min(p) чередуются в осевом ряду у Q0, Q1, Q3 и "
                       "у Q4 без химии; у Q2 на m2p - нет) заменил правило 4 пробы 2 - смесь трёх изменений не "
                       "приписывается ни одному и моду не целит; в свободные ядра A не помещается даже по ожиданию, на B "
                       f"свободно {VCPU - cores['B']}")
    if dropped["fits"]["planning"]:
        raise SystemExit(f"проба 3: Q1 + Q2 + Q3 помещается в свободные ядра A ({free_a}; окно {cwin['planning']} ≥ "
                         f"{need_c}) - снят в круге 4 как не помещающийся: пересмотрите CASES")
    mh = len(jobs) * mm / 60.0
    gb = P["out_gb"]
    est = dict(machine_hours=dict(expected=mh, planning=mh, watchdog_cap=mh), outputs_gb=gb, usd=money(mh, gb, 30),
               usd_planning_hours=money(mh, gb, 30)["total_planning"],
               cores=dict(per_machine=cores, cases={c["id"]: c["np"] for c in cases}, setup=1, vcpu=VCPU),
               machines={m: dict(job=f"calib-sandiaD-v3-probe3-{m.lower()}", role=V3_PROBE3_MACHINES[m],
                                 cases=[c["id"] for c in cases if c["machine"] == m]) for m in ("A", "B")},
               deadline_offset_s=dl_s, case_setup_min=P["case_setup_min"], solve_window_s=solve_s,
               parallel_efficiency_np_gt_12=P["par_eff"], fits_all={e: all(c["fits"][e] for c in cases)
                                                                    for e in ("expected", "planning")},
               cases=cases, rate=rate, probe2_rates=p2, flame=D3.FLAME, ignition_check=D3.IGNITION_CHECK,
               contention=dict(busy=busy, cores=cores, vcpu=VCPU, rule=V3_PROBE3_SHARE,
                               note="оценка: планирование × max(1, ядер машины пробы 3 / занятых в окне замера ставки); "
                                    "ожидание - без поправки"),
               dropped=[dropped],
               rule5=("R11 (H5) по ставке файла (оценка ×" + f"{V3_PROBE3_SHARE['h5_cost']:g} к P1): "
                      + ", ".join(f"{e} {x:.1f}" for e, x in next(c for c in cases if c["id"] == "R11")
                                  ["s_per_iter_np12_equiv"].items())
                      + f" с/итерацию на np 12 против {D.AFFORD['max_s_per_iter_np12']:g} - по оценке не по карману: "
                        "дожил - правило 5 решает по замеру R11 (≤ порога - волна A + --rdt-damping 0.5 --n-outer 2, "
                        "иначе проба 4 делит демпфирование и второй корректор)"),
               note="машино-часы - весь сторож обеих машин; ставки, кроме R0 (замер P1 и Q0), - оценка (s_per_iter_basis); "
                    "доживание до 300-600 итераций не доказывает устойчивость на 8000; доллары - оценка")
    return dict(
        _comment=("Проба 3 калибровки v3 Sandia D (README камеры, «Калибровка v3», «Проба 3»): после пробы 2 (6ec0, все "
                  "шесть FAIL; круг 4 - мода оси, R11 вместо R2). Две машины: A - горячий старт fdab, B - холодный старт "
                  "m3g и поток без химии. "
                  "Разбор - sandiaD_probe3_digest.py --run-dir <прогон> -> probe3_results.json (признаки срыва, строгие "
                  "ворота, правило волны A wave_a_rule3). Сгенерировано make_jobs_l123.py --only calib_v3_probe3."),
        stage="v3-probe3",
        defaults=dict(instance_type="c7a.16xlarge", fallback_types=list(V2_FALLBACK), image="al2023", disk_gb=30,
                      max_min=mm, container=IMG_PROBE3, container_setup=CSETUP),
        jobs=jobs, gates=dict(collapse=D3.COLLAPSE, strict=D.GATES, exclude=D3.EXCL, survive_min=D3.SURVIVE_MIN),
        acceptance=D3.acceptance(),
        plan=dict(design="проба 3: холодный старт m3g - R1 (проверка воспламенения до мягкого срока, ожидается "
                         "IGNITION_ONLY, полный холодный старт - проба 4), контроль R0 (12 ядер), по одному изменению "
                         "против P1 c5d5 на np 12 в вариантах разбора, R11 - H5 против моды оси (демпфирование LTS и второй "
                         "внешний корректор, горячий старт, как Q0); R2 (Q1 + Q2 + Q3) снят в круге 4 (estimate.dropped); "
                         "R6 (холодный старт 1500) - в пробу 4",
                  common="--stages tdac --c1 1.52 --edc v2005 --diag --deadline $DL --share-a 100 --template $T; "
                         "горячий старт - --init fdab",
                  cases=[dict(id=c["id"], machine=c["machine"], case=c["case"], change=c["change"], np=c["np"],
                              cold_iters=c["cold_iters"], hot_iters=c["hot_iters"], write=c["write"], keep=c["keep"],
                              mechanism=c["mechanism"]) for c in cases],
                  setup_only=[r for r, _ in setups], probe2_results=PROBE2_RESULTS_REL),
        estimate=est)


PROBE3_RESULTS_REL = "routes/gtu/combustor/calib_aws/20261210T051624Z-2810/probe3_results.json"
PROBE3_RESULTS = os.path.join(REPO, PROBE3_RESULTS_REL)
# проба 4 (README камеры, «Проба 4», 19.12.2026): две машины по 210 мин, как проба 3; ядер на машине - около 40 (в пробе 3
# машина B с 62 занятыми ядрами давала R5 60,66 с/итерацию против 10,86 (R0) и 10,61 (R4) на A с 51 - делёжка, оценка)
V3_PROBE4 = dict(max_min=210, post_min=8, case_setup_min=3, out_gb=1.0, log_bound=1)
V3_PROBE4_PRICE = 0.748           # допущение цены спота plan (задание пробы 4; US['price'] у проб 2-3 - 0,80)
V3_PROBE4_MACHINES = dict(A="горячий старт fdab: контроль U0, одно демпфирование U1 (H5), H4 грань U2 (m3a); без химии - "
                            "контроль U6 и двойник U7 (m3a); фоном --setup-only",
                          B="H4 объём U3 (m3v), H5 тесное U4 (--rdt-damping 0.1) и U5 (--max-co 0.075); без химии - "
                            "двойники U8 (m3v) и U9 (--rdt-damping 0.2)")
V3_PROBE4_SETUP_NEW = (   # новые ключи пробы 4: сетки H4, потолок Куранта, ограничитель журнала
    ("N_m3a", "--turb kEpsilon --c1 1.52 --mesh m3a --init fdab --log-bound 1"),
    ("N_m3v", "--turb kEpsilon --c1 1.52 --mesh m3v --init fdab --log-bound 1"),
    ("N_maxco", "--turb kEpsilon --c1 1.52 --mesh m3g --init fdab --max-co 0.075 --log-bound 1"),
    ("N_damp", "--turb kEpsilon --c1 1.52 --mesh m3g --init fdab --rdt-damping 0.2 --n-outer 1 --log-bound 1"),
    ("N_frz_m3a", "--turb kEpsilon --c1 1.52 --mesh m3a --init fdab --frozen --log-bound 1"))
V3_PROBE4_PINNED = ("routes/gtu/combustor/cfd/calib_sandiaD.sh", "routes/gtu/combustor/cfd/calib_v3_chain.sh",
                    "routes/gtu/combustor/cfd/log_bound.py", "routes/gtu/combustor/cfd/sandiaD_mesh.py",
                    "routes/gtu/combustor/cfd/sandiaD_mesh3.py", "routes/gtu/combustor/cfd/sandiaD_inlet.py",
                    "routes/gtu/combustor/sandiaD_probe4_digest.py", "routes/gtu/combustor/sandiaD_probe3_digest.py",
                    "routes/gtu/combustor/sandiaD_probe_digest.py")


def probe3_rates(path=None):
    """ставки пробы 4 - замер пробы 3 (2810, probe3_results.json): с химией np 12 - ожидание R0 (exec, последние 100
    итераций), планирование - наибольшая clock среди R0, R3, R4, R11 (машина A пробы 3, 51 ядро); без химии np 2 -
    ожидание R8 exec, планирование - наибольшая clock R8-R10 (машина B, 62 ядра)"""
    path = path or PROBE3_RESULTS
    if not os.path.exists(path):
        raise SystemExit(f"итога пробы 3 нет ({os.path.relpath(path, REPO)}): ставки пробы 4 - из него")
    d = json.load(open(path, encoding="utf-8"))
    if d.get("schema") != "sandiaD_probe3/1":
        raise SystemExit(f"{os.path.relpath(path, REPO)}: схема {d.get('schema')!r}, нужна sandiaD_probe3/1")
    v = d["variants"]
    hot, frz = ("R0", "R3", "R4", "R11"), ("R8", "R9", "R10")
    for k in hot + frz:
        if v[k]["np"] != (12 if k in hot else 2):
            raise SystemExit(f"проба 3, {k}: np {v[k]['np']} - ставка пробы 4 считается по np 12 и 2")
    return dict(file=os.path.relpath(path, REPO), sha256=sha256_file(path),
                hot=dict(expected=v["R0"]["s_per_iter_last"], planning=max(v[k]["s_per_iter_clock_last"] for k in hot),
                         np=12, planning_from=max(hot, key=lambda k: v[k]["s_per_iter_clock_last"])),
                frozen=dict(expected=v["R8"]["s_per_iter_last"], planning=max(v[k]["s_per_iter_clock_last"] for k in frz),
                            np=2, planning_from=max(frz, key=lambda k: v[k]["s_per_iter_clock_last"])),
                measured={k: dict(np=v[k]["np"], exec=v[k]["s_per_iter_last"], clock=v[k]["s_per_iter_clock_last"],
                                  last_iter=v[k]["last_iter"], verdict=v[k]["verdict"]) for k in hot + frz},
                fields=["variants[*].s_per_iter_last (exec)", "variants[*].s_per_iter_clock_last (clock)"],
                note="R5 (60,66 с/итерацию на машине B рядом с R1 np 44) в ставку не идёт: машины пробы 4 - около 40 ядер")


def probe4_check_cmd(files):
    """первая строка container_setup пробы 4: sha256 кода в клоне ветки против записанных при сборке - иначе отказ"""
    pairs = " ".join(f"{sha} {path}" for path, sha in files.items())
    return ("printf '%s  %s\\n' " + pairs + " | sha256sum --check --strict --quiet - || { echo 'отказ: код пробы 4 в "
            "клоне ветки не тот, что при сборке файла задач (estimate.pinned_code) - закоммитить, запушить, пересобрать "
            "make_jobs_l123.py --only calib_v3_probe4'; exit 1; }")


def pkg_calib_v3_probe4(probe3=None):
    """Проба 4 камеры (README, «Калибровка v3», «Проба 4»; правила записаны до прогона 19.12.2026): перечень правила 6
    пробы 3 (прогон 2810 - ничего не дожило). Две машины, сторож 210 мин. A - контроль U0, одно демпфирование U1
    (PROBE4_H5_DAMP_ONLY), H4 грань U2 (m3a), контроль без химии U6 и двойник U7; фоном --setup-only. B - H4 объём U3
    (m3v), H5 тесное U4 и U5, двойники U8 и U9. У всех - ограничитель журнала (--log-bound 1). Вердикт и правило волны A
    - sandiaD_probe4_digest.py. Ставки - замер пробы 3 (probe3_rates)."""
    import sandiaD_probe4_digest as D4
    import sandiaD_probe3_digest as D3
    import sandiaD_probe_digest as D
    sys.path.insert(0, os.path.join(HERE, "cfd"))
    import sandiaD_mesh3 as SM3
    rt = probe3_rates(probe3)
    p3 = json.load(open(probe3 or PROBE3_RESULTS, encoding="utf-8"))
    plan4 = D4.plan_from_probe3(p3)
    built = sorted({v for x in plan4 if x["status"] == "build" for v in x["variants"]} | {D4.CONTROL, D4.FROZEN_CONTROL},
                   key=lambda k: int(k[1:]))
    if built != [c["id"] for c in D4.CASES]:
        raise SystemExit(f"проба 4: варианты по перечню {built} не совпадают с CASES {[c['id'] for c in D4.CASES]}")
    cells = {m: SM3.spec(m)["cells"] for m in SM3.MESHES}
    P = V3_PROBE4
    cores = {m: sum(c["np"] for c in D4.CASES if c["machine"] == m) + (1 if m == "A" else 0) for m in ("A", "B")}
    for m, n in cores.items():
        if n > VCPU:
            raise SystemExit(f"проба 4, машина {m}: ядер {n} > {VCPU}")
    mm = P["max_min"]
    dl_s = int((mm - SETUP_MIN - UPLOAD_MIN - P["post_min"]) * 60)
    solve_s = dl_s - P["case_setup_min"] * 60
    head = [ROOT_ENV, f"DL=$(( $(date +%s) + {dl_s} ))   # мягкий срок: сторож {mm} мин - установка {SETUP_MIN:g} - "
                      f"выгрузка {UPLOAD_MIN:g} - сборка/выборка {P['post_min']:g}",
            "C=routes/gtu/combustor/cfd/calib_v3_chain.sh", "S=routes/gtu/combustor/cfd/calib_sandiaD.sh",
            f"T={FDAB_TEMPLATE}"]
    # --setup-only: ключи проб 3 и 4 (роли волны A и пробы 2 прошли на машине A пробы 3 - setup_code 0 в _part.json
    # прогона 2810; их путь в calib_sandiaD.sh не менялся - тесты test_calib_v3.py); полный список не помещается в
    # user-data вместе со строкой сверки кода (16 384 байт, runner.py USERDATA_LIMIT)
    setups = list(V3_PROBE3_SETUP_NEW) + list(V3_PROBE4_SETUP_NEW)
    pins = {p: sha256_file(os.path.join(REPO, p)) for p in V3_PROBE4_PINNED}
    jobs, cases = [], []
    for mach in ("A", "B"):
        lines = list(head)
        if mach == "A":
            lines.append("mkdir -p \"$GTU_OUT/setup\"")
            lines += _v3_setup_subshell(setups)
        mc = [c for c in D4.CASES if c["machine"] == mach]
        for i, c in enumerate(mc, 1):
            mesh = c.get("mesh", "m3g")
            if c["write"] > c["hot"]:
                raise SystemExit(f"проба 4, {c['id']}: запись {c['write']} > итераций {c['hot']}")
            extra = (" " + c["args"]) if c["args"] else ""
            lines.append(f"bash $C {_chain_args('kEpsilon', 1.52, mesh, 'v2005', 'tnf', 'tud', c['tag'])}"
                         f"{extra} --np {c['np']} --stages tdac --init fdab --hot-a {c['hot']} --write-a {c['write']} "
                         f"--keep {c['keep']} --diag --log-bound {P['log_bound']} --deadline $DL --share-a 100 "
                         f"--template $T > \"$GTU_OUT/_chain_{c['id']}.log\" 2>&1 & P{i}=$!")
            fr = c["start"] == "frozen"
            r = rt["frozen" if fr else "hot"]
            k = cells[mesh] / cells["m3g"]
            s_it = {e: r[e] * k * r["np"] / c["np"] for e in ("expected", "planning")}
            need = (D.Q0_EXPECT["iter"] + D.Q0_EXPECT["tol"] - 5000 if c["id"] == D4.CONTROL else
                    D4.U6_EXPECT["collapse"] + D4.DECISION["past"] - 5000 if c["id"] == D4.FROZEN_CONTROL else
                    D3.EXCL["mapped"] + D3.SURVIVE_MIN)
            win = {e: int(solve_s / s_it[e]) for e in s_it}
            cases.append(dict(id=c["id"], machine=mach, item=c["item"],
                              case=v3_name("kEpsilon", 1.52, mesh, "tdac", "v2005", c["tag"]), mesh=mesh,
                              change=c["change"], np=c["np"], hot_iters=c["hot"], write=c["write"], keep=c["keep"],
                              start=c["start"], mechanism=c["why"], s_per_iter=s_it,
                              s_per_iter_basis=(f"замер пробы 3: {'R8' if fr else 'R0'} (ожидание), "
                                                f"{r['planning_from']} clock (планирование)"
                                                + (f" × ячейки {mesh}/m3g {k:.4f}" if mesh != "m3g" else "")
                                                + ("; maxCo 0,075 - цена итерации та же (оценка)" if c["id"] == "U5"
                                                   else "")),
                              s_per_iter_np12_equiv={e: x * c["np"] / 12.0 for e, x in s_it.items()},
                              affordable_estimate=None if fr else {e: x * c["np"] / 12.0 <= D.AFFORD["max_s_per_iter_np12"]
                                                                   for e, x in s_it.items()},
                              iterations_window=win, iterations_needed=need,
                              fits={e: min(c["hot"], w) >= need for e, w in win.items()}))
        for x in cases:
            if x["machine"] == mach and not x["fits"]["planning"]:
                raise SystemExit(f"проба 4, {x['id']}: не помещается в окно {mm} мин по ставке планирования (нужно "
                                 f"{x['iterations_needed']}, окно {x['iterations_window']['planning']})")
        n = len(mc)
        tail = "; wait $PS; RS=$?; [ $RS -eq 0 ] || RC=$RS" if mach == "A" else "; RS=null"
        lines.append("RC=0; " + "; ".join(f"wait $P{i}; E{i}=$?; [ $E{i} -eq 0 ] || RC=$E{i}" for i in range(1, n + 1))
                     + tail)
        lines.append(f"printf '{{\"probe\": \"v3-probe4\", \"machine\": \"{mach}\", \"ids\": [%s], \"codes\": [%s], "
                     "\"setup_code\": %s}\\n' \"" + ",".join(f"\\\"{c['id']}\\\"" for c in mc) + "\" \""
                     + ",".join(f"$E{i}" for i in range(1, n + 1)) + "\" \"$RS\" > \"$GTU_OUT/_part.json\"")
        lines.append("python3 routes/gtu/combustor/sandiaD_probe4_digest.py --run-dir \"$GTU_OUT\" --out "
                     f"\"$GTU_OUT/probe4_results_{mach}.json\" > \"$GTU_OUT/_digest.log\" 2>&1 || true   # агрегаты")
        lines.append("exit $RC")
        jobs.append(dict(name=f"calib-sandiaD-v3-probe4-{mach.lower()}", max_min=mm, command="\n".join(lines)))
    mh = len(jobs) * mm / 60.0
    gb = P["out_gb"]
    est = dict(machine_hours=dict(expected=mh, planning=mh, watchdog_cap=mh), outputs_gb=gb, usd=money(mh, gb, 30),
               usd_planning_hours=money(mh, gb, 30)["total_planning"],
               cores=dict(per_machine=cores, cases={c["id"]: c["np"] for c in cases}, setup=1, vcpu=VCPU),
               machines={m: dict(job=f"calib-sandiaD-v3-probe4-{m.lower()}", role=V3_PROBE4_MACHINES[m],
                                 cases=[c["id"] for c in cases if c["machine"] == m]) for m in ("A", "B")},
               deadline_offset_s=dl_s, case_setup_min=P["case_setup_min"], solve_window_s=solve_s,
               fits_all={e: all(c["fits"][e] for c in cases) for e in ("expected", "planning")},
               cases=cases, rates=rt, pinned_code=pins, log_bound=P["log_bound"], price_assumed=V3_PROBE4_PRICE,
               plan_items=plan4, r1_flags=D4.r1_flags_review(p3), cold_longer=D4.cold_longer_length(p3),
               note="машино-часы - весь сторож обеих машин (все варианты сорвутся около 5140-5200 - машины встанут "
                    "раньше; верхняя граница - сторож); ставки - замер пробы 3 (оценка для m3a, m3v, maxCo); доллары - "
                    "оценка; доживание до 300-600 итераций не доказывает устойчивость на 8000")
    return dict(
        _comment=("Проба 4 калибровки v3 Sandia D (README камеры, «Калибровка v3», «Проба 4»): после пробы 3 (2810, правило "
                  "6 - ничего не дожило). Две машины: A - контроль, одно демпфирование, H4 грань, контроль и двойник без "
                  "химии; B - H4 объём, H5 тесное, двойники без химии. Разбор - sandiaD_probe4_digest.py --run-dir "
                  "<прогон> -> probe4_results.json (правило волны A wave_a_rule4). Сгенерировано make_jobs_l123.py "
                  "--only calib_v3_probe4."),
        stage="v3-probe4",
        defaults=dict(instance_type="c7a.16xlarge", fallback_types=list(V2_FALLBACK), image="al2023", disk_gb=30,
                      max_min=mm, container=IMG_PROBE3, container_setup=[probe4_check_cmd(pins)] + list(CSETUP)),
        jobs=jobs, gates=dict(collapse=D3.COLLAPSE, strict=D.GATES, exclude=D3.EXCL, survive_min=D3.SURVIVE_MIN,
                              io_rule=D4.IO_RULE),
        acceptance=D4.acceptance(),
        plan=dict(design="проба 4 (правило 6 пробы 3): одно демпфирование U1 первым пунктом горячего старта, пара H4 (U2 "
                         "грань m3a, U3 объём m3v), пункт H5 - тесное (U4 --rdt-damping 0.1, U5 --max-co 0.075); к "
                         "каждому изменению - двойник без химии против контроля без химии U6; полный холодный старт, "
                         "разделение шва и выхода, H6, T1 - не в этой пробе (plan_items: статус и почему)",
                  common="--stages tdac --c1 1.52 --edc v2005 --init fdab --diag --log-bound 1 --deadline $DL --share-a "
                         "100 --template $T",
                  cases=[dict(id=c["id"], machine=c["machine"], item=c["item"], case=c["case"], change=c["change"],
                              np=c["np"], hot_iters=c["hot_iters"], write=c["write"], keep=c["keep"],
                              mechanism=c["mechanism"]) for c in cases],
                  setup_only=[r for r, _ in setups], probe3_results=PROBE3_RESULTS_REL, recorded=D4.RECORDED),
        estimate=est)


def pkg_calib_v3a(wedge=None):
    """Волна A (отбор): 12 кейсов, 6 машин по 2 кейса на 32 процесса, tdac 8000 итераций, запись каждые 500, хранятся 5;
    правило останова - screen_rule (sandiaD_check3.screen_decision)."""
    import sandiaD_check3 as C3
    sr = C3.SCREEN_RULE_DEFAULT
    if sr["writes_step"] != V3_ITERS["a_write"] or sr["writes_averaged"] > V3_ITERS["keep"]:
        raise SystemExit("screen_rule (writes_step, writes_averaged) не сходится с записью волны A (V3_ITERS)")
    tm, cells = v3_timing(), v3_cells()
    spec = {r[0]: r for r in V3_A}
    jobs, per_job, cases = [], [], []
    for k, pair in enumerate(V3_A_MACHINES):
        rows = []
        for role in pair:
            _, turb, c1, mesh, edc, cf, pl, tag, why = spec[role]
            w = _v3_case_cost(tm, cells[mesh], V3_ITERS["a_hot"], "tdac", V3_A_NP)
            need = V3_SAFETY * w["planning"] / 60.0 + 2 * V2_STAGE_OVH_MIN
            rows.append(dict(role=role, turb=turb, c1=c1, mesh=mesh, edc=edc, coflow=cf, pilot=pl, tag=tag, why=why,
                             wall_s=w, need_min=need, name=v3_name(turb, c1, mesh, "tdac", edc, tag)))
        window = max(r["need_min"] for r in rows)
        mm = min(720, ceil5(SETUP_MIN + window + V2_POST_MIN + UPLOAD_MIN))
        avail = mm - SETUP_MIN - UPLOAD_MIN - V2_POST_MIN
        lines = [ROOT_ENV, f"DL=$(( $(date +%s) + {int(avail * 60)} ))   # мягкий срок: сторож {mm} мин - установка "
                           f"{SETUP_MIN:g} - выгрузка {UPLOAD_MIN:g} - сборка/выборка {V2_POST_MIN:g}",
                 "C=routes/gtu/combustor/cfd/calib_v3_chain.sh"]
        for i, r in enumerate(rows, 1):
            lines.append(f"bash $C {_chain_args(r['turb'], r['c1'], r['mesh'], r['edc'], r['coflow'], r['pilot'], r['tag'])}"
                         f" --np {V3_A_NP} --stages tdac --init fdab --hot-a {V3_ITERS['a_hot']} --write-a "
                         f"{V3_ITERS['a_write']} --keep {V3_ITERS['keep']} --deadline $DL --share-a 100 --template "
                         f"{FDAB_TEMPLATE} > \"$GTU_OUT/_chain_{r['name']}.log\" 2>&1 & P{i}=$!")
        lines.append("RC=0; " + "; ".join(f"wait $P{i}; R{i}=$?; [ $R{i} -eq 0 ] || RC=$R{i}" for i in (1, 2)))
        lines.append("printf '{\"part\": %d, \"codes\": [%s]}\\n' " + str(k) + " \"$R1,$R2\" > \"$GTU_OUT/_part.json\"")
        lines.append("exit $RC")
        name = f"calib-sandiaD-v3a-p{k:02d}"
        jobs.append(dict(name=name, max_min=mm, command="\n".join(lines)))
        per_job.append(dict(job=name, max_min=mm, chain_window_min=avail, roles=list(pair),
                            compute_h={e: max(r["wall_s"][e] for r in rows) / 3600.0 for e in ("expected", "planning")},
                            fits_planning_x1_2=all(r["need_min"] <= avail + 1e-9 for r in rows)))
        for r in rows:
            cases.append(dict(case=r["name"], role=r["role"], turb=r["turb"], C1=r["c1"], mesh=r["mesh"], chem="tdac",
                              comb="EDC", edc=r["edc"], coflow=r["coflow"], pilot=r["pilot"], init="fdab", job=name,
                              cells=cells[r["mesh"]], iterations_with_chemistry=V3_ITERS["a_hot"],
                              end_time=5000 + V3_ITERS["a_hot"], why=r["why"]))
    ovh = (SETUP_MIN + V2_POST_MIN + UPLOAD_MIN + 2 * V2_STAGE_OVH_MIN) / 60.0
    mh = {e: sum(j["compute_h"][e] + ovh for j in per_job) for e in ("expected", "planning")}
    mh["watchdog_cap"] = sum(j["max_min"] for j in per_job) / 60.0
    no_pope = [j for j in per_job if "A8" not in j["roles"]]
    gb = sum(6 * 3.1 * c["cells"] / 5170.0 / 1024.0 + V3_ITERS["a_hot"] * 7056.0 / LOG_GZIP / 1e9 for c in cases)
    wb = v3_wave_b_forecast(tm, cells)
    probe_h = 1.5
    est = dict(
        cases=len(cases), parts=len(jobs), cores_per_machine=VCPU, np_per_case=V3_A_NP, instance_types=["c7a.16xlarge"],
        machine_hours=mh, machine_hours_without_pope=dict(
            machines=len(no_pope), watchdog_cap=sum(j["max_min"] for j in no_pope) / 60.0),
        outputs_gb=gb, usd=money(mh["expected"], gb, 60), usd_planning_hours=money(mh["planning"], gb, 60)["total_planning"],
        usd_watchdog_cap_hours=money(mh["watchdog_cap"], gb, 60)["total_planning"], per_job=per_job,
        timing=dict((k, {e: tm["rates"][k][e] for e in ("expected", "planning", "min", "n")}) for k in tm["rates"]),
        timing_basis=dict(file=tm["file"], fields=tm["fields"], note=tm["note"]),
        wave_B_forecast=dict(wb, note="план волны B строится после отбора и решения владельца по вопросу 3 "
                                      "(make_jobs_l123.py --only calib_v3b --screen <sandiaD_screen_results.json> "
                                      "--wedge-decision exclude|keep); здесь - оценка по ставкам v2"),
        program_machine_hours={e: probe_h + mh[e] + wb[e] for e in ("expected", "planning")},
        method="стенное время кейса = ячейки × итерации × ставка v2 (ядро-с на ячейку·итерацию, вердикт 21fe: ожидание - "
               "медиана, планирование - максимум) / процессы; окно до мягкого срока - планирование × 1,2 + подготовка и "
               "сборка (по 5 мин); сторож = установка + окно + сборка/выборка + выгрузка, не больше 720 мин")
    return dict(
        _comment=("Калибровка v3 Sandia D, волна A - отбор (README камеры, «Калибровка v3»): 12 кейсов, правило останова "
                  "screen_rule. Сверка: sandiaD_check3.py --run-dir <прогон> --plan routes/gtu/combustor/"
                  "jobs_calib_v3a.json -> sandiaD_screen_results.json. Сгенерировано make_jobs_l123.py --only calib_v3a."),
        stage="v3a",
        defaults=dict(instance_type="c7a.16xlarge", fallback_types=list(V2_FALLBACK), image="al2023", disk_gb=60,
                      max_min=max(j["max_min"] for j in jobs), container=IMG, container_setup=CSETUP),
        jobs=jobs, criteria_ref=_v3_criteria_ref(), owner_decisions=v3_owner_decisions(wedge),
        screen_rule=C3.SCREEN_RULE_DEFAULT,
        plan=dict(factors=dict(turb=sorted(V3_TT), mesh={m: f"{n} ячеек (cfd/sandiaD_mesh.py)" for m, n in cells.items()},
                               edc=["v2005", "v1981"], coflow=["tnf", "v2"], pilot=["tud", "bulk"], chem="tdac"),
                  design="волна A проекта v3: 12 кейсов (A1-A12), отбор по правилу screen_rule", mandatory=[],
                  cases=cases),
        estimate=est)


def pkg_calib_v3b(screen_path, wedge=None):
    """Волна B (вердикт) из итога отбора sandiaD_screen_results.json: только при decision go и с решением владельца по
    вопросу 3 (wedge - exclude или keep); кейсы A - начальные поля (каталог прогона A в репозитории)."""
    import sandiaD_check3 as C3
    if wedge not in WEDGE_DECISIONS:
        raise SystemExit("отказ: волна B без решения владельца по вопросу 3 (README камеры, «Калибровка v3»): исключать "
                         "ли нормальную к клину Uy из max_initial; " + _wedge_line(v2_wedge_failures())
                         + " - без решения пакет может лишь повторить провал. Решение - всплывающим окном владельцу, "
                         "затем --wedge-decision exclude|keep")
    scr = json.load(open(screen_path, encoding="utf-8"))
    if scr.get("schema") != C3.SCREEN_SCHEMA:
        raise SystemExit(f"{screen_path}: схема {scr.get('schema')!r}, нужна {C3.SCREEN_SCHEMA}")
    if scr.get("decision") != "go":
        raise SystemExit(f"отказ: решение отбора {scr.get('decision')!r} ({scr.get('reason')}) - волна B не строится")
    run_dir = os.path.dirname(os.path.abspath(screen_path))
    tm, cells = v3_timing(), v3_cells()
    jobs, per_job, cases = [], [], []
    mandatory = []
    for row in scr["wave_B"]:
        src = row["init_from"]
        p = os.path.join(run_dir, (src.get("job") or "").split("/", 1)[-1], src["case"])
        if not os.path.isdir(p):
            raise SystemExit(f"отказ: кейса волны A {os.path.relpath(p, REPO)} нет в копии - закоммитить итог волны A")
        prel = os.path.relpath(p, REPO)
        init = f"map:{prel}:{src['latest_time']:g}" if row["init"] == "map" else f"case:{prel}"
        tight = "tight" in row["stages"]
        a = _v3_case_cost(tm, cells[row["mesh"]], row["hot_a"], "tdac", V3_B_NP)
        b = _v3_case_cost(tm, cells[row["mesh"]], row["hot_b"], "tight", V3_B_NP) if tight else dict(expected=0, planning=0)
        need_a = V3_SAFETY * a["planning"] / 60.0 + 2 * V2_STAGE_OVH_MIN
        need_b = V3_SAFETY * b["planning"] / 60.0 + V2_STAGE_OVH_MIN if tight else 0.0
        share = max(5, min(95, math.ceil(100.0 * need_a / (need_a + need_b)))) if tight else 100
        window = max(need_a / (share / 100.0), need_b / (1 - share / 100.0) if tight else 0.0)
        mm = min(720, ceil5(SETUP_MIN + window + V2_POST_MIN + UPLOAD_MIN))
        avail = mm - SETUP_MIN - UPLOAD_MIN - V2_POST_MIN
        c1 = row["C1"]
        na = v3_name(row["turb"], c1, row["mesh"], "tdac", row["edc"])
        nb = v3_name(row["turb"], c1, row["mesh"], "tight", row["edc"]) if tight else None
        args = (f"{_chain_args(row['turb'], c1, row['mesh'], row['edc'], 'tnf', 'tud', '')} --np {V3_B_NP} --stages "
                f"{row['stages']} --init {init} --hot-a {row['hot_a']} --write-a {V3_ITERS['b_write_a']} --keep "
                f"{V3_ITERS['keep']} --deadline $DL --share-a {share} --template {FDAB_TEMPLATE}")
        if tight:
            args += f" --hot-b {row['hot_b']} --write-b {V3_ITERS['b_write_b']}"
        lines = [ROOT_ENV, f"DL=$(( $(date +%s) + {int(avail * 60)} ))   # мягкий срок: сторож {mm} мин",
                 "C=routes/gtu/combustor/cfd/calib_v3_chain.sh",
                 f"bash $C {args} > \"$GTU_OUT/_chain_{na}.log\" 2>&1; RC=$?",
                 "printf '{\"role\": \"%s\", \"code\": %d}\\n' " + row["role"] + " $RC > \"$GTU_OUT/_part.json\"",
                 "exit $RC"]
        name = f"calib-sandiaD-v3b-{row['role'].lower()}"
        jobs.append(dict(name=name, max_min=mm, command="\n".join(lines)))
        fits = avail * share / 100.0 >= V3_SAFETY * a["planning"] / 60.0 and (
            not tight or avail * (1 - share / 100.0) >= V3_SAFETY * b["planning"] / 60.0)
        fits1 = avail * share / 100.0 >= a["planning"] / 60.0 and (
            not tight or avail * (1 - share / 100.0) >= b["planning"] / 60.0)
        per_job.append(dict(job=name, role=row["role"], max_min=mm, chain_window_min=avail, share_a_pct=share,
                            compute_h={e: (a[e] + b[e]) / 3600.0 for e in ("expected", "planning")},
                            fits_planning=fits1, fits_planning_x1_2=fits))
        base = dict(turb=row["turb"], C1=c1, mesh=row["mesh"], comb="EDC", edc=row["edc"], coflow="tnf", pilot="tud",
                    job=name, family=row["family"])
        cases.append(dict(base, case=na, role=None if tight else row["role"], stage_of=row["role"], chem="tdac",
                          init=init, iterations_with_chemistry=row["hot_a"]))
        if tight:
            cases.append(dict(base, case=nb, role=row["role"], chem="tight", init=f"case:{na}",
                              iterations_with_chemistry=row["hot_b"]))
        if row["role"] == "B1":
            mandatory.append(nb or na)
    ovh = (SETUP_MIN + V2_POST_MIN + UPLOAD_MIN + 3 * V2_STAGE_OVH_MIN) / 60.0
    mh = {e: sum(j["compute_h"][e] + ovh for j in per_job) for e in ("expected", "planning")}
    mh["watchdog_cap"] = sum(j["max_min"] for j in per_job) / 60.0
    gb = len(cases) * 6 * 3.1 * cells["m3g"] / 5170.0 / 1024.0
    est = dict(cases=len(cases), parts=len(jobs), np_per_case=V3_B_NP, machine_hours=mh, outputs_gb=gb,
               usd=money(mh["expected"], gb, 60), usd_planning_hours=money(mh["planning"], gb, 60)["total_planning"],
               usd_watchdog_cap_hours=money(mh["watchdog_cap"], gb, 60)["total_planning"], per_job=per_job,
               timing=dict((k, {e: tm["rates"][k][e] for e in ("expected", "planning", "min", "n")}) for k in tm["rates"]))
    return dict(
        _comment=("Калибровка v3 Sandia D, волна B - вердикт (README камеры, «Калибровка v3»). Сверка: sandiaD_check3.py "
                  "--run-dir <прогон> --plan routes/gtu/combustor/jobs_calib_v3b.json -> sandiaD_check3_results.json; "
                  "ворота L1 - l1_gate.py. Сгенерировано make_jobs_l123.py --only calib_v3b --screen ..."),
        stage="v3b",
        defaults=dict(instance_type="c7a.16xlarge", fallback_types=list(V2_FALLBACK), image="al2023", disk_gb=60,
                      max_min=max(j["max_min"] for j in jobs), container=IMG, container_setup=CSETUP),
        jobs=jobs, criteria_ref=_v3_criteria_ref(), owner_decisions=v3_owner_decisions(wedge),
        mesh_gate=C3.MESH_GATE_DEFAULT,
        screen=dict(file=os.path.relpath(os.path.abspath(screen_path), REPO), sha256=sha256_file(screen_path),
                    decision=scr["decision"], M_star=scr.get("M_star"), B6=scr.get("B6")),
        plan=dict(design="волна B проекта v3 по итогу отбора", mandatory=mandatory, cases=cases),
        estimate=est)


def v3_bound(plan_rel):
    """итоги сверки v3 (sandiaD_check3_results.json, sandiaD_screen_results.json) по нынешним байтам plan_rel"""
    p = os.path.join(REPO, plan_rel)
    if not os.path.exists(p):
        return []
    sha = sha256_file(p)
    out = []
    for f in sorted(glob.glob(os.path.join(HERE, "calib_aws", "*", "sandiaD_check3_results.json"))
                    + glob.glob(os.path.join(HERE, "calib_aws", "*", "sandiaD_screen_results.json"))):
        try:
            pl = json.load(open(f, encoding="utf-8")).get("plan") or {}
        except (OSError, ValueError):
            continue
        if pl.get("file") == plan_rel and pl.get("sha256") == sha:
            out.append(os.path.relpath(f, REPO))
    return out


def plan_us(path, price=None):
    """runner.py plan по регионам США (us-east-1, us-east-2, us-west-2), офлайн: квоты и цены - флаги; price - допущение
    цены спота (по умолчанию US['price'])"""
    args = ["plan", path, "--regions", US["regions"], "--assume-zone-prices", US["zones"], "--vcpu-quota-per-region",
            US["quotas"], "--assume-price", str(US["price"] if price is None else price)]
    r = subprocess.run([sys.executable, RUNNER, *args], capture_output=True, text=True, cwd=REPO, timeout=900)
    txt = r.stdout + r.stderr
    m = re.search(r"прогноз пакета ([0-9.]+) долл", txt)
    sp = re.search(r"израсходовано ([0-9.]+)", txt)
    return dict(command="python3 routes/gtu/platform/aws/runner.py " + " ".join(
                    os.path.relpath(a, REPO) if a == path else a for a in args),
                exit_code=r.returncode, forecast_usd=float(m.group(1)) if m else None,
                spent_in_ledger=float(sp.group(1)) if sp else None,
                prices_basis="спот c7a.16xlarge - замер сессии с ключами 15.11.2026 10:45 UTC (README раннера)",
                lines=[ln for ln in txt.splitlines() if ln.startswith("[") and ("бюджет" in ln or "план" in ln
                                                                                or "внимание" in ln)][-8:])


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


def calib_v2_bound_verdicts():
    """вердикты v2 (calib_aws/*/sandiaD_check_results.json с plan.file jobs_calib_v2.json), посчитанные по нынешним байтам
    jobs_calib_v2.json: пересборка файла поменяет его sha256 (plan_check, estimate) - вердикт станет негоден (ворота L1,
    код 63)"""
    import l1_gate as G
    plan_p = os.path.join(REPO, G.PLAN_REL)
    if not os.path.exists(plan_p):
        return []
    sha = G.sha256_file(plan_p)
    cands, _ = G.load_candidates()
    return [c["file"] for c in cands if ((c.get("doc") or {}).get("plan") or {}).get("sha256") == sha]


PKG_FILES = dict(calib="jobs_calib.json", calib_v2="jobs_calib_v2.json", calib_v2_probe="jobs_calib_v2_probe.json",
                 calib_v3_probe="jobs_calib_v3_probe.json", calib_v3_probe2="jobs_calib_v3_probe2.json",
                 calib_v3_probe3="jobs_calib_v3_probe3.json", calib_v3_probe4="jobs_calib_v3_probe4.json",
                 calib_v3a="jobs_calib_v3a.json", calib_v3b="jobs_calib_v3b.json",
                 l1_probe="jobs_l1_probe.json",
                 l1="jobs_l1.json", l2="jobs_l2.json", l3="jobs_l3.json")
# пакеты v3 - plan по регионам США (plan_us); волна B - только явно (--only calib_v3b --screen ...); пробы - только явно:
# jobs_calib_v3_probe.json - запись прогона c5d5 (не пересобирается), jobs_calib_v3_probe2.json - --only calib_v3_probe2,
# jobs_calib_v3_probe3.json - --only calib_v3_probe3
V3_PKGS = ("calib_v3_probe", "calib_v3_probe2", "calib_v3_probe3", "calib_v3_probe4", "calib_v3a", "calib_v3b")
DEFAULT_ONLY = tuple(k for k in PKG_FILES if k not in ("calib_v3b", "calib_v3_probe", "calib_v3_probe2", "calib_v3_probe3",
                                                       "calib_v3_probe4"))
PLAN_PRICE = dict(calib_v3_probe4=V3_PROBE4_PRICE)      # допущение цены plan по пакету (иначе US['price'] / PRICE)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--smoke-dir", help="папка кейсов местной обкатки L1 (журналы reactingFoam) - обновить время")
    ap.add_argument("--only", default=",".join(DEFAULT_ONLY),
                    help="какие пакеты собрать заново (calib,calib_v2,calib_v2_probe,calib_v3_probe,calib_v3_probe2,"
                         "calib_v3_probe3,calib_v3_probe4,"
                         "calib_v3a,calib_v3b,l1_probe,l1,l2,l3; по умолчанию все, кроме calib_v3b и проб v3 - их "
                         "только явно); остальные в сводную смету - с диска")
    ap.add_argument("--inputs", default=L1_INPUTS, help="входы L1 (prepare_l1.py) - сетки для смет L1 и пробы")
    ap.add_argument("--l1-n", type=int, default=None, help="вариантов L1 (по умолчанию - все во входах)")
    ap.add_argument("--l1-shards", type=int, default=25, help="частей L1 (README: 25)")
    ap.add_argument("--probe-n", type=int, default=None, help="вариантов пробы (по умолчанию - probe_head.n входов)")
    ap.add_argument("--grid-every", type=int, default=10)
    ap.add_argument("--calib-v2-parts", type=int, default=8,
                    help="частей (машин) калибровки v2: цепочки (C1, сетка, горение) делятся по ним LPT; не больше 13")
    ap.add_argument("--gate-verdict", default=None,
                    help="файл вердикта Sandia D v2 (путь от корня репозитория) для ворот L1; по умолчанию ворота ищут "
                         "calib_aws/*/sandiaD_check_results.json с планом jobs_calib_v2.json")
    ap.add_argument("--force-calib-v2", action="store_true",
                    help="пересобрать jobs_calib_v2.json, хотя по нему уже посчитан вердикт v2 (потом вердикт пересчитать)")
    ap.add_argument("--screen", default=None,
                    help="итог отбора волны A (calib_aws/<прогон>/sandiaD_screen_results.json) - вход calib_v3b")
    ap.add_argument("--force-calib-v3", action="store_true",
                    help="пересобрать план v3, хотя по нему уже есть итог сверки (потом итог пересчитать)")
    ap.add_argument("--wedge-decision", choices=sorted(WEDGE_DECISIONS), default=None,
                    help="решение владельца по вопросу 3 (нормаль клина Uy в max_initial): exclude - исключить, keep - "
                         "правило v2; пишется в owner_decisions планов v3; без него calib_v3b не строится")
    a = ap.parse_args(argv)
    only = [x.strip() for x in a.only.split(",") if x.strip()]
    bad = set(only) - set(PKG_FILES)
    if bad:
        ap.error(f"неизвестные пакеты: {sorted(bad)}")
    if "calib_v2" in only and not a.force_calib_v2:
        bound = calib_v2_bound_verdicts()
        if bound:
            ap.error(f"jobs_calib_v2.json - план посчитанного v2 (вердикт {', '.join(bound)}): пересборка поменяет его "
                     "sha256 (plan_check, estimate), и ворота L1 сочтут вердикт негодным (код 63). Смета и пакеты L1 - "
                     "--only l1_probe,l1; пересобрать план всё же - --force-calib-v2, затем пересчитать вердикт")
    for k in ("calib_v3a", "calib_v3b"):
        if k in only and not a.force_calib_v3:
            bound = v3_bound(f"routes/gtu/combustor/{PKG_FILES[k]}")
            if bound:
                ap.error(f"{PKG_FILES[k]} - план, по которому уже есть итог сверки ({', '.join(bound)}): пересборка "
                         "поменяет его sha256 - итог станет негоден; пересобрать всё же - --force-calib-v3")
    if "calib_v3_probe" in only and not a.force_calib_v3 and os.path.exists(C5D5_SUMMARY):
        ap.error("jobs_calib_v3_probe.json - запись прогона c5d5 (сводка " + C5D5_SUMMARY_REL + "): не пересобирается; "
                 "проба 2 - --only calib_v3_probe2; пересобрать всё же - --force-calib-v3")
    if "calib_v3b" in only and not a.screen:
        ap.error("calib_v3b строится из итога отбора волны A: --screen calib_aws/<прогон>/sandiaD_screen_results.json")
    if "calib_v3b" in only and not a.wedge_decision:
        ap.error("calib_v3b - только с решением владельца по вопросу 3 (README камеры, «Калибровка v3»): "
                 "--wedge-decision exclude|keep; без него ни один клиновой кейс не получит «проходит»")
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
        else:          # без входов пакета нет: задачи читают файл входов, его сумма закреплена (средние сетки v1 - не пакет)
            ap.error(f"нет входов L1 {inp_rel} (prepare_l1.py); смета по средним сеткам - _mesh_rows_from_stats")
        tm = v2_timing()
        sm = tm["same_machine"]
        chem_ratio = (sm["tight_over_tdac_iters_2_14"],
                      dict(file=sm["file"], field="same_machine.tight_over_tdac_iters_2_14 (make_jobs_l123.v2_timing)",
                           tdac_s_per_iter=sm["tdac_s_per_iter_iters_2_14"], tight_s_per_iter=sm["tight_s_per_iter_iters_2_14"],
                           note="одна машина (apt-1912, общая, под нагрузкой), кейс Sandia D m1, итерации 2-14, таблица ISAT "
                                "ещё росла - предварительно, ошибка в обе стороны; отношение для пламени камеры KV не мерено"))
        if a.gate_verdict and not os.path.exists(os.path.join(REPO, a.gate_verdict)):
            ap.error(f"--gate-verdict {a.gate_verdict}: нет файла (путь от корня репозитория)")
        if "l1" in only:
            pk["l1"] = pkg_l1(T, mesh, n1, a.l1_shards, a.grid_every, inp_rel, gate_verdict=a.gate_verdict,
                              chem_ratio=chem_ratio)
        if "l1_probe" in only:
            if not npb:
                ap.error("нет головки пробы во входах (probe_head) - задать --probe-n")
            pmesh = dict(mesh, rows=mesh["rows"][:npb])
            pk["l1_probe"] = pkg_l1(T, pmesh, npb, 1, a.grid_every, inp_rel, prefix="comb-l1-probe", iters=PROBE_ITERS,
                                    probe=True, gate_verdict=a.gate_verdict, chem_ratio=chem_ratio)
    if "calib" in only:
        pk["calib"] = pkg_calib(T)
    if "calib_v2" in only:
        pk["calib_v2"] = pkg_calib_v2(a.calib_v2_parts)
    if "calib_v2_probe" in only:
        pk["calib_v2_probe"] = pkg_calib_v2_probe()
    if "calib_v3_probe" in only:
        pk["calib_v3_probe"] = pkg_calib_v3_probe()
    if "calib_v3_probe2" in only:
        pk["calib_v3_probe2"] = pkg_calib_v3_probe2()
    if "calib_v3_probe3" in only:
        pk["calib_v3_probe3"] = pkg_calib_v3_probe3()
    if "calib_v3_probe4" in only:
        pk["calib_v3_probe4"] = pkg_calib_v3_probe4()
    if "calib_v3a" in only:
        pk["calib_v3a"] = pkg_calib_v3a(a.wedge_decision)
    if "calib_v3b" in only:
        pk["calib_v3b"] = pkg_calib_v3b(a.screen, a.wedge_decision)
    if "l2" in only:
        pk["l2"] = pkg_l2(T, MS)
    if "l3" in only:
        pk["l3"] = pkg_l3(T, MS)
    files = PKG_FILES
    checks = {}
    for k, p in pk.items():
        path = os.path.join(HERE, files[k])
        json.dump(p, open(path, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        checks[k] = plan_us(path, PLAN_PRICE.get(k)) if k in V3_PKGS else plan(path)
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
        "1. jobs_calib.json (Sandia D v1, прогон fdab): не прошёл - L1 не разрешён. jobs_calib_v2_probe.json и "
        "jobs_calib_v2.json (Sandia D v2, весь план, решение владельца 04.12.2026): вердикт пакета sandiaD_check.py --plan "
        "jobs_calib_v2.json в calib_aws/<прогон>/ в ветке; ворота L1 - l1_gate.py код 0 («L1 разрешён», вариант совпадает с "
        "шаблоном comb_cfd.py); код 65 - v2 посчитан не весь (досчитать, L1 не запускать); код 61 - разбор моделей (сетка ×4, "
        "модели турбулентности), уровень 1 не запускается; код 62 - правка comb_cfd.py по L1_changes_needed, пересборка "
        "пакетов L1 и смета заново; jobs_calib_v2.json после прогона v2 не пересобирать (вердикт привязан к его sha256)",
        "1б. калибровка v3 (README камеры, «Калибровка v3»): jobs_calib_v3_probe.json -> jobs_calib_v3a.json -> "
        "sandiaD_check3.py --plan jobs_calib_v3a.json (sandiaD_screen_results.json: go - jobs_calib_v3b.json по "
        "make_jobs_l123.py --only calib_v3b --screen ... --wedge-decision exclude|keep, только после решения владельца по "
        "вопросу 3 о нормали клина; stop_v4 / stop_NO - вопрос владельцу, B не запускается) -> вердикт "
        "sandiaD_check3.py --plan jobs_calib_v3b.json; ворота L1 - l1_gate.py (решает самый новый план с действующим "
        "вердиктом)",
        "1а. jobs_l1_probe.json (головка входов l1_inputs_KV-3_from_parts.json: по варианту каждой схемы v2 и деление "
        "«каналы») до сходимости на v2512: не сошёлся хоть один - правка шаблона, не пакет",
        "2. jobs_l1.json: вход l1_inputs_KV-3_from_parts.json (решение владельца 04.12.2026) в ветке; после - "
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
               status="смета - оценка; эталон Sandia D v1 (прогон fdab) не прошёл, калибровка v2 (прогон 21fe) - «L1 не "
                      "разрешён»; калибровка v3 (jobs_calib_v3*.json) - план, не запускалась; пакеты уровней 1-3 не "
                      "запускались",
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
