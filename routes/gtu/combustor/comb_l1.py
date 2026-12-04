"""Воронка камеры сгорания KV, уровень 1: одна часть - осесимметричный реагирующий RANS (OpenFOAM) по вариантам.

Вход - l1_inputs_<kv>.json (prepare_l1.py). Часть shard из shards получает варианты с номером i (позиция во входном
файле, i < n) при i % shards == shard - разбиение одно, как у уровня 0. На вариант четыре кейса (comb_cfd.py):
ячейка на 100, 50, 30 % и труба на 100 % (вход трубы - выход ячейки 100 %); у каждой grid_every-й позиции своей части
(is_medium: со сдвигом на номер части, так medium поровну во всех частях) ещё ячейка 100 % на сетке medium (проверка
сетки). Кейс - одно ядро; кейсы части идут пулом на --workers процессов (--workers cores - по числу физических ядер:
c7a.16xlarge - 64, запасной c7i.16xlarge - 32 ядра на 64 потоках). Порядок подачи - самые долгие первыми: medium, затем
ячейки 100 % (за ними трубы), 50 и 30 %. Итоги кейса - comb_post.analyse; в папку части - JSON части (переписывается
после каждого кейса: finished = false, пока часть не дошла до конца) и сжатые итоги кейсов (урезанные журналы,
case.json, последняя запись основных полей), без полного набора полей.

Срок машины (--machine-min - сторож машины max_min раннера): кейс не начинается и решатель останавливается за
UPLOAD_RESERVE_MIN + DEADLINE_MARGIN_MIN минут до сторожа, считая от загрузки машины (/proc/uptime видит и контейнер),
так выгрузка раннера получает JSON части с тем, что успело посчитаться.

Запуск:
  python comb_l1.py --inputs l1_inputs_KV-3.json --n 500 --shard 3 --shards 25 --out "$GTU_OUT" --workers cores \
      --machine-min 400
  python comb_l1.py --inputs /tmp/l1.json --n 2 --shard 0 --shards 1 --out /tmp/l1 --of 1912 --iters 200,100,100
  python comb_l1.py ... --generate-only      # только кейсы и сетки (blockMesh, checkMesh), без решателя
AWS не вызывается; нужен OpenFOAM в окружении (reactingFoam, blockMesh, setFields, foamDictionary).
"""
import argparse, hashlib, io, json, os, platform, re, shutil, signal, subprocess, sys, tarfile, time
from concurrent.futures import ProcessPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import comb_cfd as CF   # noqa: E402
import comb_post as CP  # noqa: E402

SCHEMA = "kv.combustor.l1.shard/1"
KEEP_FIELDS = ("T", "U", "p", "CH4", "O2", "CO", "CO2", "H2O", "NO", "NO2", "OH", "k", "epsilon")
UPLOAD_RESERVE_MIN = 8       # runner.build_userdata: срок команды DEADLINE = начало + (max_min - 8) мин
DEADLINE_MARGIN_MIN = 4      # своё: упаковка последних кейсов и запись JSON части до срока раннера
MIN_CASE_LEFT_S = 600        # кейс не начинается, если до срока машины меньше 10 мин
LOG_KEEP = dict(head=5, every=250, tail=10)   # журнал решателя в упаковке: первые 5 итераций, каждая 250-я, последние 10
#   (журнал с химией растёт на ~7 КБ за итерацию - 53 вещества: 1500 + 4000 итераций - ~32 МБ на кейс, 2 050 кейсов -
#   ~10 ГБ; сбор раннера скачивает весь префикс в сессию)


def physical_cores():
    """число физических ядер доступных процессоров (наборы thread_siblings_list); без sysfs - os.cpu_count()"""
    try:
        cpus = sorted(os.sched_getaffinity(0))
    except AttributeError:
        cpus = list(range(os.cpu_count() or 1))
    sets = set()
    for c in cpus:
        try:
            with open(f"/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list") as f:
                sets.add(f.read().strip())
        except OSError:
            return len(cpus)
    return len(sets) or len(cpus)


def parse_workers(v):
    """--workers: число, «cores» (физические ядра) или «all» (все логические)"""
    if str(v) == "cores":
        return physical_cores()
    if str(v) in ("all", ""):
        return os.cpu_count() or 1
    n = int(v)
    if n < 1:
        raise ValueError(f"--workers {v}")
    return n


def is_medium(i, shards, grid_every):
    """у позиции i ещё ячейка 100 % на сетке medium: каждая grid_every-я позиция своей части со сдвигом на номер части
    (j = i // shards - номер внутри части): n/grid_every позиций, поровну по частям (при 25 частях по 20 вариантов -
    по 2 на часть; прежнее i % grid_every клало все 50 medium в 5 частей из 25)"""
    return bool(grid_every) and (i // shards + i % shards) % grid_every == 0


def machine_deadline(machine_min, now=None, uptime_s=None):
    """срок кейсов части (эпоха, с): загрузка машины + сторож раннера - выгрузка - свой запас; None - без срока"""
    if not machine_min:
        return None
    now = time.time() if now is None else now
    if uptime_s is None:
        try:
            uptime_s = float(open("/proc/uptime").read().split()[0])
        except (OSError, ValueError, IndexError):
            uptime_s = 0.0
    return now - uptime_s + (machine_min - UPLOAD_RESERVE_MIN - DEADLINE_MARGIN_MIN) * 60.0


_TIME_RE = re.compile(r"^Time = ", re.M)


def trim_log(text, head=LOG_KEEP["head"], every=LOG_KEEP["every"], tail=LOG_KEEP["tail"]):
    """журнал решателя без большинства итераций: шапка, первые head, каждая every-я, последние tail и хвост
    (End или сообщение об ошибке); короткий журнал - как есть"""
    starts = [m.start() for m in _TIME_RE.finditer(text)]
    nb = len(starts)
    if nb <= head + tail + max(1, nb // max(every, 1)):
        return text
    blocks = [text[a:b] for a, b in zip(starts, starts[1:] + [len(text)])]
    keep = sorted(set(range(head)) | set(range(0, nb, every)) | set(range(nb - tail, nb)))
    out, prev = [text[:starts[0]]], -1
    for k in keep:
        if k != prev + 1:
            out.append(f"// comb_l1: пропущено итераций {k - prev - 1}\n\n")
        out.append(blocks[k])
        prev = k
    out.insert(1, f"// comb_l1: журнал урезан ({len(keep)} из {nb} итераций: первые {head}, каждая {every}-я, "
                  f"последние {tail})\n\n")
    return "".join(out)


def shard_indices(n, shard, shards):
    if not (shards >= 1 and 0 <= shard < shards and n >= 1):
        raise ValueError(f"неверные n={n}, shard={shard}, shards={shards}")
    return list(range(shard, n, shards))


def code_hash():
    h = hashlib.sha256()
    for f in ("comb_cfd.py", "comb_post.py", "comb_l1.py"):
        h.update(open(os.path.join(HERE, f), "rb").read())
    for f in ("reactionsGRI", "thermo.compressibleGasGRI", "radiationProperties"):
        h.update(open(os.path.join(CF.FOAM_RES, f), "rb").read())
    return h.hexdigest()[:16]


def shard_name(kv, n, shard, shards):
    return f"comb_l1_{kv}_n{n}_s{shard:03d}of{shards:03d}.json"


def _run(cmd, cwd, log, timeout_s):
    t0 = time.time()
    with open(os.path.join(cwd, log), "w") as f:
        try:
            r = subprocess.run(cmd, cwd=cwd, stdout=f, stderr=subprocess.STDOUT, timeout=timeout_s)
            rc = r.returncode
        except subprocess.TimeoutExpired:
            rc = 124
    return rc, time.time() - t0


def run_case(case, hot_init, iters, timeout_s, generate_only=False, deadline=None):
    """тот же порядок, что Allrun кейса: сетка -> без химии -> горячее поле -> химия; коды и время шагов.
    deadline - срок машины (эпоха): шаг не дольше остатка до него"""
    steps = []

    def left_s():
        left = timeout_s - sum(s["s"] for s in steps)
        if deadline is None:
            return max(60.0, left)
        return min(max(60.0, left), deadline - time.time())

    def step(cmd, log, frac=1.0):
        left = left_s()
        if left <= 1.0:
            steps.append(dict(cmd=" ".join(cmd), rc=124, s=0.0, note="срок машины"))
            return 124
        rc, dt = _run(cmd, case, log, left * frac)
        steps.append(dict(cmd=" ".join(cmd), rc=rc, s=round(dt, 2)))
        return rc

    def timed_out():
        return "не хватило времени (срок машины)" if deadline is not None and time.time() >= deadline - 5 else \
            "не хватило времени (сторож кейса)"
    if step(["blockMesh"], "log.blockMesh") != 0:
        return steps, "сетка не построена"
    step(["checkMesh"], "log.checkMesh")
    mesh_ok = "Mesh OK." in open(os.path.join(case, "log.checkMesh"), errors="replace").read()
    if not mesh_ok:
        return steps, "checkMesh: сетка с ошибками"
    if generate_only:
        return steps, "только сетка"
    fd = lambda d, e, v: step(["foamDictionary", d, "-entry", e, "-set", str(v)], "log.foamDictionary")
    fd("system/controlDict", "writePrecision", CF.FIELD_WRITE_PRECISION)     # точки сетки - 15 знаков, поля - 9
    fd("constant/chemistryProperties", "chemistry", "off")
    fd("system/controlDict", "endTime", iters["cold"])
    rc = step(["reactingFoam"], "log.reactingFoam.cold", 0.4)
    if rc == 124:
        return steps, timed_out()
    if rc != 0:
        return steps, "решатель упал (без химии)"
    if hot_init:
        step(["setFields"], "log.setFields")
    fd("constant/chemistryProperties", "chemistry", "on")
    fd("system/controlDict", "endTime", iters["cold"] + iters["hot"])
    rc = step(["reactingFoam"], "log.reactingFoam.hot")
    if rc == 124:
        return steps, timed_out()
    if rc != 0:
        return steps, "решатель упал (с химией)"
    return steps, "ok"


def _pack(case, dest):
    """сжатые итоги кейса: логи (журналы решателя урезаны - trim_log), case.json, result.json, система, основная часть
    последней записи"""
    ts = CP.latest_times(case, 1)
    with tarfile.open(dest, "w:gz") as tz:
        for f in sorted(os.listdir(case)):
            p = os.path.join(case, f)
            if f.startswith("log.reactingFoam") or f.startswith("log.solver"):
                data = trim_log(open(p, errors="replace").read()).encode("utf-8")
                ti = tarfile.TarInfo(f)
                ti.size, ti.mtime = len(data), int(os.path.getmtime(p))
                tz.addfile(ti, io.BytesIO(data))
            elif f.startswith("log.") or f in ("case.json", "result.json", "Allrun"):
                tz.add(p, arcname=f)
        tz.add(os.path.join(case, "system"), arcname="system")
        pm = os.path.join(case, "constant", "polyMesh")
        if os.path.isdir(pm):
            tz.add(pm, arcname="constant/polyMesh")
        if ts:
            for fld in KEEP_FIELDS:
                p = os.path.join(case, ts[0], fld)
                if os.path.exists(p):
                    tz.add(p, arcname=f"{ts[0]}/{fld}")


def case_name(e, kind, li, level):
    return f"{kind}_{int(round(100 * e['loads'][li]['load']))}_{level}"


def task(args):
    """один кейс: (вариант, вид, нагрузка, сетка, ..., срок машины) -> итог"""
    e, kind, li, level, work, of, iters, timeout_s, gen_only, cell_out = args[:10]
    deadline = args[10] if len(args) > 10 else None
    t0 = time.time()
    name = case_name(e, kind, li, level)
    case = os.path.join(work, f"v{e['_pos']:04d}_i{e['idx']}", name)
    res = dict(name=name, kind=kind, load=e["loads"][li]["load"], level=level)
    if deadline is not None and not gen_only and deadline - time.time() < MIN_CASE_LEFT_S:
        res.update(run_status="не начат (срок машины)", wall_s=0.0)
        return e["_pos"], res, case
    try:
        if kind == "cell":
            desc = CF.build_cell_case(e, li, case, level, of, iters)
            hot = True
        else:
            desc = CF.build_liner_case(e, cell_out, case, level, of, iters)
            hot = False
        res["n_cells"] = desc["n_cells"]
        steps, st = run_case(case, hot, iters, timeout_s, gen_only, deadline)
        res.update(steps=steps, run_status=st)
        if st == "ok":
            a = CP.analyse(case, dict(T3=e["loads"][li]["T3_K"], lhv=e["lhv"]))
            json.dump(a, open(os.path.join(case, "result.json"), "w"), ensure_ascii=False, default=float)
            res["result"] = a
        elif st == "только сетка":
            res["result"] = dict(n_cells=desc["n_cells"], patches=desc["patches"])
    except Exception as ex:          # кейс не теряется: статус «ошибка» с причиной
        res.update(run_status="ошибка", error=f"{type(ex).__name__}: {str(ex)[:300]}")
    res["wall_s"] = round(time.time() - t0, 1)
    return e["_pos"], res, case


def cell_outlet_state(cell_res, e):
    """осреднённое состояние выхода ячейки 100 % для входа трубы (на одну трубу)"""
    a = cell_res["result"]
    ms = a["outlet_mixed_state"]
    c, L = e["concept"], e["loads"][0]
    n_el_can = c["n_el"] / e["n_can"]
    m_el = a["mass_out"] * (3.141592653589793 / CF.TAN_A)            # клин -> полный элемент
    _ = c, L
    return dict(T=ms["T"], Y=ms["Y"], m_dot_can=m_el * n_el_can)


def task_order(t):
    """порядок подачи в пул (самые долгие первыми): medium, затем ячейки по нагрузке 100 -> 50 -> 30 %, внутри - по
    позиции; трубы подаются по мере готовности ячейки 100 % (make_jobs_l123.simulate_shard повторяет этот порядок)"""
    e, kind, li, level = t[0], t[1], t[2], t[3]
    return (0 if level == "medium" else 1, li, e["_pos"])


def run(inputs, n, shard, shards, out, workers, level="coarse", of="2512", iters=None, grid_every=10,
        timeout_min=180, generate_only=False, keep_work=False, deadline=None):
    t0 = time.time()
    data = json.load(open(inputs, encoding="utf-8"))
    ents = data["entries"]
    if n > len(ents):
        raise SystemExit(f"во входном файле {len(ents)} вариантов, запрошено {n}")
    it = dict(CF.ITERS, **(iters or {}))
    idx = shard_indices(n, shard, shards)
    work = os.path.join(out, f"work_s{shard:03d}")
    os.makedirs(work, exist_ok=True)
    for i in idx:
        ents[i]["_pos"] = i
    tasks = []
    for i in idx:
        e = ents[i]
        for li in range(len(e["loads"])):
            tasks.append((e, "cell", li, level, work, of, it, timeout_min * 60, generate_only, None, deadline))
        if level == "coarse" and is_medium(i, shards, grid_every):
            tasks.append((e, "cell", 0, "medium", work, of, it, 2 * timeout_min * 60, generate_only, None, deadline))
    tasks.sort(key=task_order)
    expected = len(tasks) + len(idx)                       # + труба на вариант
    rows = {i: dict(pos=i, idx=ents[i]["idx"], series=ents[i].get("series"), why=ents[i]["why"], cases={}) for i in idx}
    packs = os.path.join(out, f"cases_s{shard:03d}")
    os.makedirs(packs, exist_ok=True)
    path = os.path.join(out, shard_name(data["kv"], n, shard, shards))
    of_ver = os.environ.get("WM_PROJECT_VERSION", "")
    host = dict(cpu=os.cpu_count(), physical_cores=physical_cores(), workers=workers, machine=platform.machine(),
                itype=os.environ.get("GTU_ITYPE") or None)

    def write(finished, note=None):
        """JSON части - после каждого кейса (finished = false) и в конце; атомарная замена"""
        for i in idx:
            st = [c.get("run_status") for c in rows[i]["cases"].values()]
            rows[i]["status"] = "ok" if st and all(s in ("ok", "только сетка") for s in st) else \
                ("частично" if any(s == "ok" for s in st) else "ошибка")
        done = sum(len(r["cases"]) for r in rows.values())
        res = dict(schema=SCHEMA, kv=data["kv"], n=n, shard=shard, shards=shards, n_rows=len(rows),
                   inputs_fingerprint=data["fingerprint"], inputs_file=os.path.basename(inputs), code_hash=code_hash(),
                   level=level, iters=it, generate_only=generate_only, grid_every=grid_every,
                   finished=finished, cases_expected=expected, cases_done=done, note=note,
                   deadline_epoch=deadline,
                   method=("уровень 1 воронки камеры: comb_cfd (осесимметричный клин, reactingFoam LTS, k-epsilon, EDC "
                           "v2005, GRI-Mech 3.0 + TDAC, P1) + comb_post (итоги без function objects)"),
                   software=f"OpenFOAM {of_ver or 'не определено'}, python {sys.version.split()[0]}, numpy {CP.np.__version__}",
                   date=CF.DATE, host=host, runtime_s=round(time.time() - t0, 1), rows=[rows[i] for i in idx])
        with open(path + ".tmp", "w", encoding="utf-8") as f:
            json.dump(res, f, ensure_ascii=False, separators=(",", ":"), default=float)
        os.replace(path + ".tmp", path)
        return res

    main_pid = os.getpid()

    def on_term(signum, _frame):                            # снятие машины: записать, что успело посчитаться
        if os.getpid() == main_pid:
            try:
                write(False, note=f"остановлено сигналом {signum}")
            finally:
                os._exit(128 + signum)
        os._exit(128 + signum)
    old = {sg: signal.signal(sg, on_term) for sg in (signal.SIGTERM, signal.SIGHUP)}
    write(False, note="начато")

    def collect(pos, res, case):
        rows[pos]["cases"][res["name"]] = res
        if os.path.isdir(case):
            _pack(case, os.path.join(packs, f"v{pos:04d}_i{rows[pos]['idx']}_{res['name']}.tar.gz"))
            if not keep_work:
                shutil.rmtree(case, ignore_errors=True)
        write(False)
        print(f"[{shard}/{shards}] вариант {pos} {res['name']}: {res.get('run_status')} за {res['wall_s']} с", flush=True)
    try:
        with ProcessPoolExecutor(max_workers=max(1, workers)) as ex:
            futs = {ex.submit(task, t): t for t in tasks}
            while futs:
                for f in as_completed(list(futs)):
                    t = futs.pop(f)
                    pos, res, case = f.result()
                    collect(pos, res, case)
                    if (t[1] == "cell" and t[2] == 0 and t[3] == level and res.get("run_status") == "ok"
                            and res["result"].get("outlet", {}).get("m", 0) > 0):
                        e = ents[pos]
                        lt = (e, "liner", 0, level, work, of, it, timeout_min * 60, generate_only,
                              cell_outlet_state(res, e), deadline)
                        futs[ex.submit(task, lt)] = lt
                    elif t[1] == "cell" and t[2] == 0 and t[3] == level and generate_only:
                        e = ents[pos]
                        fake = dict(T=e["loads"][0]["hot_init"]["T_eq"], Y=e["loads"][0]["hot_init"]["Y"],
                                    m_dot_can=(e["concept"]["a_pz"] * e["loads"][0]["W_air"] + e["loads"][0]["W_fuel"])
                                    / e["n_can"])
                        lt = (e, "liner", 0, level, work, of, it, timeout_min * 60, True, fake, deadline)
                        futs[ex.submit(task, lt)] = lt
                    elif t[1] == "cell" and t[2] == 0 and t[3] == level:      # трубы не будет: причина в строке
                        rows[pos]["cases"][case_name(ents[pos], "liner", 0, level)] = dict(
                            name=case_name(ents[pos], "liner", 0, level), kind="liner", load=1.0, level=level,
                            run_status="не начат (ячейка 100 % без итога)", wall_s=0.0)
                    break
    finally:
        for sg, h in old.items():
            signal.signal(sg, h)
    res = write(True)
    if not keep_work:
        shutil.rmtree(work, ignore_errors=True)
    print(f"записано {path}: {len(rows)} вариантов, кейсов {res['cases_done']} из {expected} за {res['runtime_s']} с",
          flush=True)
    return path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--n", type=int, required=True, help="сколько вариантов входного файла считать (первые n)")
    ap.add_argument("--shard", type=int, required=True)
    ap.add_argument("--shards", type=int, required=True, help="число частей (на AWS 10-50)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", default="all", help="процессов пула: число, cores (физические ядра) или all (все)")
    ap.add_argument("--level", default="coarse", choices=list(CF.MESH))
    ap.add_argument("--of", default="2512", help="версия словарей: 2512 (по умолчанию) или 1912 (местная обкатка)")
    ap.add_argument("--iters", default="", help="без химии, с химией, шаг записи: например 600,3000,500")
    ap.add_argument("--grid-every", type=int, default=10, help="каждая k-я позиция части - ещё сетка medium (0 - нет)")
    ap.add_argument("--timeout-min", type=int, default=180, help="сторож одного кейса, мин (medium - вдвое)")
    ap.add_argument("--machine-min", type=int, default=0,
                    help="сторож машины раннера (max_min задачи), мин: кейсы не выходят за срок выгрузки; 0 - без срока")
    ap.add_argument("--generate-only", action="store_true")
    ap.add_argument("--keep-work", action="store_true")
    a = ap.parse_args(argv)
    it = None
    if a.iters:
        c, h, w = (int(x) for x in a.iters.split(","))
        it = dict(cold=c, hot=h, write=w)
    if shutil.which("reactingFoam") is None or shutil.which("blockMesh") is None:
        sys.exit("нет OpenFOAM в окружении (reactingFoam, blockMesh)")
    run(a.inputs, a.n, a.shard, a.shards, a.out, parse_workers(a.workers), a.level, a.of, it, a.grid_every,
        a.timeout_min, a.generate_only, a.keep_work, machine_deadline(a.machine_min))


if __name__ == "__main__":
    main()
