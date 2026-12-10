#!/usr/bin/env python3
"""Задачи AWS массовой 3D-прочности (fea_mass.py run) по файлу случаев; запуск - routes/gtu/platform/aws/runner.py. AWS здесь не
вызывается; runner.py plan - без AWS, с --assume-price (цены спота - из журнала раннера, допущение плана).

  python3 make_jobs_fea_mass.py                                # L3 v3.3: fea3d_cases_l3_v33.json -> jobs_fea_mass_l3_v33.json
  python3 make_jobs_fea_mass.py --cases F [--shards S] [--no-plan]       # другой отбор (колёса с раскрытым входом и т. п.)
  python3 make_jobs_fea_mass.py --cases F --calib-from l3_v33_probe/fea3d_calib_l3_v33.json   # замер сеток другого отбора (без локального ccx)
  python3 make_jobs_fea_mass.py --cases F --reuse-from l3_v33/fea3d_results_l3_v33.json.gz   # кэш: детали с тем же входом не считаются
  python3 make_jobs_fea_mass.py calibrate --cases P --key K --parts comp2,pt2 --out C   # замер сеток base и fine (ccx, локально)
  python3 make_jobs_fea_mass.py threads --cases P --key K --part comp2 --out H          # потоки ccx 2 и 1 (локально)
  python3 ../platform/bench/speed_ccx.py run --case core130 --targets 50000,150000,450000 --threads 1 --pack 0 \
          --freq-max-nodes 0 --out L && python3 make_jobs_fea_mass.py cpu --local L/speed_ccx_core130.json --out U

Пересборка на новом отборе: fea_mass.py prepare --l3-select <ключ> [--l2-cases <файл заданий>] --out fea3d_cases_<имя>.json,
fea_mass.py census, локальная проба одного варианта (fea_mass.py run + merge), calibrate, threads, cpu, этот сборщик. Имена переписи, пробы,
замера, файла задач, метки частей и папки итога - от имени файла случаев (names): fea3d_cases_l3_v33.json -> _l3_v33.

Деление - одно, как в fea_mass.run_shards: вариант r -> часть r % S, все его детали - в той же части; задача = часть. По умолчанию
S = числу вариантов (вариант на машину: вердикт варианта - по всем его деталям в одной части; частей меньше 10 - деление по
вариантам, слияние fea_mass.merge это проверяет). Внутри задачи - пул процессов по деталям (--workers "$NPROC", ccx в один поток):
деталей (6 + 6 сходимости) меньше ядер, поэтому частоты детали идут отрезками (fea_mass --freq-split K, --conv-freq-split Kc:
отрезок - доля частоты вращения и часть узловых диаметров, преднагружение в каждом заново) и, если замер потоков (подкоманда
threads) дал ускорение, ccx в T потоков (FEA3D_CCX_THREADS). K, Kc, T - из тех, при которых пик памяти части (все отрезки всех
деталей разом, оценка сверху) не больше MEM_FRAC памяти машины и вызовов ccx в начале части × T не больше ядер, - с наименьшим
сроком самой долгой части (при равенстве - меньше вызовов ccx, затем меньше потоков).

Время детали (оценка; замер - локальная проба одного варианта на сетке base и замер сеток base и fine одного колеса и одной осевой
ступени, calibrate): статика 3 доли - S3 = s·n^p, частоты - отрезок = q·n^p + e·n^p·(ND в отрезке), q - преднагружение одной
доли (из замера), e - собственные формы одного ND одной доли (из пробы: частоты без преднагружения, деленные на ND и доли; не меньше
замера на ND 1 - комплексный случай циклической симметрии), сетка - m·n; p - из замера base -> fine (не меньше NODE_EXP_MIN);
узлы fine - узлы base × отношение замера. Коэффициенты - наибольшие по деталям вида (колесо, осевая ступень). Время локальной
машины делится на cpu_k (подкоманда cpu: тот же вход ccx speed_ccx.py локально и на c7a.16xlarge, BENCH; без замера - 1).
Сетка сходимости - статика 100 % и частоты 100 % только ND 0..CONV_ND_MAX (fea_mass --conv-nd-max). Деталь идёт на своих
ядрах, настенное время части - самая долгая деталь. Запас TIME_K - другой процессор и перенос. Тайм-аут вызова ccx (--timeout) -
из сторожа: сетка + статика + отрезок частот по тайм-ауту укладываются в срок команды; часть пишется всегда (деталь по тайм-ауту -
«ошибка» с причиной).

Первая строка container_setup - sha256sum --check по пинам: CODE_FILES fea_mass (их хэш code_sha пишет каждая часть, слияние его
сверяет), всё, что fea_mass импортирует или читает из репозитория при счёте (CHAIN, сверка - test_fea_mass_l3.py), файл
зависимостей и файл случаев; расхождение - отказ до apt. Перепись, замер и проба сверяются с текущим кодом по отпечатку кода сетки,
входа ccx и времени (fea_mass.mesh_code_sha), а не по code_sha: после правки только критериев и вердиктов (post3d.py, слияние) они годны.
Отпечаток - поле mesh_code_sha записи (новые записи пишут его сами; прежним, сделанным до отпечатка, оно дописано аттестацией с
основанием mesh_code_basis) - история git не нужна. Запасной путь для прежней записи без поля - тот же code_sha или пины версии файла
задач с тем же code_sha в истории git (legacy_mesh_code: файлы по пинам ищутся по sha256 на диске и во всех ссылках истории; коммит
без родителей - граничный мелкого клона или корневой - «истории нет», отказ), иначе отказ; основание - input.mesh_code_check.
Контейнер ubuntu:24.04 (системный Python 3.12 - проверка в
container_setup), calculix-ccx 2.21 из apt, numpy/scipy/gmsh/cantera - requirements.txt платформы, matplotlib (geom3d -
matplotlib.path). Регионы - eu-north-1 (D30 make_jobs_su2_v3: наименьшие потери спота) и us-east-1 (соседние мощности: квота
eu-north-1 - 7 машин, наименьшие потери из регионов США).
"""
import argparse
import ast
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
REL = "routes/gtu/fea_mass"
RUNNER = os.path.join(REPO, "routes", "gtu", "platform", "aws", "runner.py")
BRANCH = "claude/lucid-allen-yvps5d"
sys.path.insert(0, HERE)
import fea_mass as F          # noqa: E402

CASES = "fea3d_cases_l3_v33.json"
LEVEL = "base"
CONV_EVERY = 1                 # сходимость (сетка fine, статика и частоты при 100 %) - у каждого варианта (вариант на машину: r = 0)
# всё, что fea_mass импортирует или читает из репозитория при счёте (кроме CODE_FILES): parts3d -> funnel_space (правило блиска) ->
# make_model -> parts_model, plugplay_model, service_model; materials3d -> strength_l1, materials.json; geom3d -> impeller.py ->
# gtu_explore (comp_stage). Сверка с фактически загруженными модулями - test_fea_mass_l3.py
CHAIN = ("routes/gtu/platform/geom/impeller.py", "routes/gtu/gtu_explore.py", "routes/gtu/funnel/strength_l1.py",
         "routes/gtu/funnel/make_model.py", "routes/gtu/funnel/funnel_space.py", "routes/gtu/funnel/parts_model.py",
         "routes/gtu/funnel/plugplay_model.py", "routes/gtu/funnel/service_model.py", "routes/gtu/platform/fea/materials.json")
REQUIREMENTS = "routes/gtu/platform/docker/requirements.txt"
PIP_EXTRA = ["matplotlib==3.11.2"]
APT = ("python3 python3-venv calculix-ccx libgl1 libglu1-mesa libxrender1 libxcursor1 libxfixes3 libxft2 libfontconfig1 "
       "libxinerama1 libgomp1 ca-certificates")
DEFAULTS = dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=30)
NPROC, MEM_GIB = 64, 128       # c7a.16xlarge (runner.TYPE_SPECS); c7i - 32 ядра × 2 потока, m7a - 256 ГиБ
MEM_FRAC = 0.70                # пик памяти части (оценка сверху) - не больше этой доли памяти машины
REGIONS = ("eu-north-1", "us-east-1")
EXTRA_FALLBACK = ("m7a.16xlarge",)     # c6a.16xlarge раннер не допишет: в команде свой срок (--timeout) при wd_k 2
RETRIES = 3                    # как D30: повтор задачи после потери спота до 3 раз
LEDGER_WIN = ("2026-12-04", "2026-12-06T14:12:00")   # окно журнала для цен и потерь (смета воспроизводима; свежие цены - сдвинуть)
# время (минуты): загрузка машины, docker, клон - до команды и в срок не входят (runner: срок команды = max_min - выгрузка 8 мин);
# установка в контейнере (apt calculix + pip) - в сроке команды
SETUP_MIN = 12
UPLOAD_MIN = 8
TIME_K = 2.0                   # запас ко времени детали: перенос по узлам и ND, загрузка машины (оценка); скорость процессора -
                               # отдельно, замер cpu (локально против c7a.16xlarge на одном входе ccx), без замера - 1
BENCH = "routes/gtu/platform/bench/speed_aws_results.json"   # замер ccx на c7a.16xlarge (прогон 20261115T105741Z-763c)
CONV_ND_MAX = 2                # сетка сходимости: частоты ND 0..2 (fea_mass --conv-nd-max; сверка первых трёх частот - по ним)
NODE_EXP_MIN = 1.5             # прямой решатель ccx на трёхмерной сетке: время ~ узлы^p, p не меньше 1,5 (оценка; p - из замера)
MEM_EXP_MIN = 1.0              # память ccx ~ узлы^pm, pm не меньше 1 (pm - из замера)
INC_STATIC, INC_FREQ_PRE = 9, 11   # приращения NLGEOM: статика 3 доли (5 + 2 + 2), преднагружение частот без отрезков (5 + 3 × 2)
SPLITS_MAIN = (16, 12, 8, 4, 2, 1)
SPLITS_CONV = (8, 6, 4, 3, 2, 1)
MAX_MIN_CAP = 600              # сторож не больше 10 ч (runner --max-job-min 720)
# потоки ccx (FEA3D_CCX_THREADS, ccx3d._env): ускорение - из замера потоков (names()["threads"], подкоманда threads); без замера или
# с ускорением меньше THREAD_MIN_GAIN - один поток (память ccx с потоками растёт - замер). Не больше THREADS_MAX (больше не
# замерено); потоков × вызовов ccx в начале части - не больше ядер машины
THREADS_MAX = 2
THREAD_MIN_GAIN = 1.15
# без локальной пробы (тяжёлый счёт - только на AWS): статика 3 долей = STATIC3_K × статика одной доли замера (каждая доля - полный
# решатель с нуля; по приращениям 9/5 - меньше, берём сверху); вариант пробы идёт в пакете первым и уточняет модель для следующих
STATIC3_K = 3.0


def _sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def _rel(path):
    return os.path.relpath(os.path.abspath(path), REPO)


def names(cases_path):
    """имена от файла случаев: fea3d_cases<sfx>.json -> перепись, проба, замер, файл задач, метка частей, папка итога"""
    d = os.path.dirname(os.path.abspath(cases_path))
    stem = os.path.basename(cases_path).rsplit(".json", 1)[0]
    sfx = stem[len("fea3d_cases"):] if stem.startswith("fea3d_cases_") else "_" + stem
    pdir = os.path.join(d, f"{sfx[1:]}_probe")
    return dict(sfx=sfx, tag="_" + sfx.replace("_", ""), census=os.path.join(d, f"fea3d_census{sfx}_base.json"),
                probe_cases=os.path.join(pdir, f"fea3d_cases{sfx}_probe.json"),
                probe=os.path.join(pdir, f"fea3d_summary{sfx}_probe.json"), probe_full=os.path.join(pdir, f"fea3d_results{sfx}_probe.json.gz"),
                calib=os.path.join(pdir, f"fea3d_calib{sfx}.json"), threads=os.path.join(pdir, f"fea3d_threads{sfx}.json"),
                cpu=os.path.join(pdir, f"fea3d_cpu{sfx}.json"),
                out=os.path.join(d, f"jobs_fea_mass{sfx}.json"),
                results=f"{REL}/{sfx[1:]}")


def pins(cases_path):
    """файлы сверки задачи: CODE_FILES fea_mass, CHAIN, файл зависимостей, файл случаев (последним)"""
    files = {f"{REL}/{f}": _sha(os.path.join(HERE, f)) for f in F.CODE_FILES}
    for rel in CHAIN + (REQUIREMENTS,):
        files[rel] = _sha(os.path.join(REPO, rel))
    files[_rel(cases_path)] = _sha(cases_path)
    return files


def code_check_cmd(files):
    pairs = " ".join(f"{sha} {path}" for path, sha in files.items())
    return ("printf '%s  %s\\n' " + pairs + " | sha256sum --check --strict --quiet - || { echo 'отказ: код или случаи в клоне ветки не "
            "те, что при сборке файла задач (input.code_sha256) - закоммитить, запушить, пересобрать make_jobs_fea_mass.py'; exit 1; }")


def container_setup(files):
    return [code_check_cmd(files),
            "apt-get update -q",
            f"apt-get install -y -q --no-install-recommends {APT}",
            "python3 -m venv /opt/venv",
            f"/opt/venv/bin/pip install -q --no-cache-dir -r {REQUIREMENTS} " + " ".join(PIP_EXTRA),
            "/opt/venv/bin/python -c 'import sys, numpy, scipy, gmsh, cantera, matplotlib; assert sys.version_info[:2] == (3, 12), "
            "sys.version; print(\"py ok\", sys.version.split()[0], numpy.__version__, gmsh.__version__, matplotlib.__version__)'",
            "ccx -v 2>&1 | grep -q 'Version 2.21' || { echo 'отказ: нет ccx 2.21 (calculix-ccx из apt)'; exit 1; }"]


# --------------------------------------------------------------------------- код сетки переписи, замера и пробы
def _git(*args):
    """вывод git (bytes) в корне репозитория; None - нет git, истории или объекта"""
    try:
        r = subprocess.run(["git", *args], cwd=REPO, capture_output=True, timeout=120)
    except (OSError, subprocess.SubprocessError):
        return None
    return r.stdout if r.returncode == 0 else None


def _git_commits(rel, limit=100):
    """коммиты, менявшие файл rel, во всех ссылках (--all: после squash-слияния версии файла из ветки остаются в её ссылке)"""
    out = _git("log", "--all", f"-{limit}", "--format=%H", "--", rel)
    return out.decode().split() if out else []


def _no_history(c):
    """None - у коммита c есть родитель (его версия файла - из полной истории); иначе пояснение «истории нет»: граничный коммит мелкого
    клона (git rev-parse --is-shallow-repository) или корневой - без родителей, по нему не установить, когда и каким кодом файл менялся"""
    par = (_git("rev-list", "--parents", "-n", "1", c) or b"").decode().split()
    if len(par) > 1:
        return None
    shallow = (_git("rev-parse", "--is-shallow-repository") or b"").strip() == b"true"
    return (f"мелкий клон: коммит {c[:12]} граничный, без родителей - истории нет" if shallow else
            f"коммит {c[:12]} без родителей - истории нет")


_BLOBS = {}


def _blob(rel, sha):
    """содержимое файла rel (путь от корня репозитория) с данным sha256: файл на диске или его версия в истории git; None - нет"""
    if (rel, sha) not in _BLOBS:
        p = os.path.join(REPO, rel)
        b = open(p, "rb").read() if os.path.isfile(p) else None
        if b is None or hashlib.sha256(b).hexdigest() != sha:
            b = next((x for x in (_git("show", f"{c}:{rel}") for c in _git_commits(rel))
                      if x is not None and hashlib.sha256(x).hexdigest() == sha), None)
        _BLOBS[(rel, sha)] = b
    return _BLOBS[(rel, sha)]


def legacy_mesh_code(code_sha, jobs_path):
    """запасной путь (запись прежнего кода без поля mesh_code_sha, где есть только code_sha): версия файла задач jobs_path в
    истории git (все ссылки) с тем же code_sha_fea_mass -> её пины (sha256 файлов при сборке) -> файлы CODE_FILES того кода (диск
    или история git по sha256; список - из fea_mass.py по пину); их code_sha обязан быть равен записанному -> mesh_code_sha по ним.
    Коммит этой версии без родителей (граничный мелкого клона, корневой) - «истории нет», отказ.
    Возврат: dict(mesh_code_sha, parts, commit, jobs) или dict(error=...)"""
    rel_jobs = _rel(jobs_path)
    for c in _git_commits(rel_jobs, 50):
        try:
            inp = json.loads(_git("show", f"{c}:{rel_jobs}") or b"null")["input"]
        except (ValueError, KeyError, TypeError):
            continue
        if inp.get("code_sha_fea_mass") != code_sha:
            continue
        why = _no_history(c)
        if why:
            return dict(error=f"{rel_jobs}: {why}")
        pins_ = inp.get("code_sha256") or {}
        fm = _blob(f"{REL}/fea_mass.py", pins_.get(f"{REL}/fea_mass.py") or "")
        if fm is None:
            return dict(error=f"{rel_jobs} ({c[:12]}): fea_mass.py по пину нет ни на диске, ни в истории git")
        seg = F._top_defs(fm.decode("utf-8")).get("CODE_FILES")
        files = ast.literal_eval(ast.parse(seg).body[0].value) if seg else F.CODE_FILES
        blobs = {f: _blob(f"{REL}/{f}", pins_.get(f"{REL}/{f}") or "") for f in files}
        miss = [f for f in (*files, *F.MESH_CODE_FILES) if blobs.get(f) is None]
        if miss:
            return dict(error=f"{rel_jobs} ({c[:12]}): файлов по пинам нет ни на диске, ни в истории git: {miss}")
        sha = hashlib.sha256(b"".join(blobs[f] for f in files)).hexdigest()[:16]
        if sha != code_sha:
            return dict(error=f"{rel_jobs} ({c[:12]}): code_sha файлов по пинам {sha}, а не {code_sha}")
        return dict(mesh_code_sha=F.mesh_code_sha(blobs.__getitem__), parts=F.mesh_code_parts(blobs.__getitem__), commit=c, jobs=rel_jobs)
    return dict(error=f"в истории git {rel_jobs} нет версии с code_sha_fea_mass {code_sha} (или истории нет)")


def mesh_code_check(rec, path, jobs_path, redo):
    """перепись, замер или проба сделаны тем же кодом сетки, входа ccx и времени, что сейчас (F.mesh_code_sha): поле mesh_code_sha
    записи (новая запись пишет его сама, прежней оно дописано аттестацией - основание в mesh_code_basis; git не нужен); у записи
    прежнего кода без поля - тот же code_sha или legacy_mesh_code (пины версии файла задач в истории git).
    Иначе SystemExit (redo - что сделать). Возврат: основание сверки (input.mesh_code_check файла задач)"""
    now, name = F.mesh_code_sha(), _rel(path)
    if rec.get("mesh_code_sha"):
        if rec["mesh_code_sha"] != now:
            raise SystemExit(f"{name}: другой код сетки и входа ccx (mesh_code_sha {rec['mesh_code_sha']} против {now}) - {redo}")
        return dict(basis="mesh_code_sha записи", mesh_code_sha=now,
                    **({"record_basis": rec["mesh_code_basis"]} if rec.get("mesh_code_basis") else {}))
    cs = rec.get("code_sha")
    if cs and cs == F.code_sha():
        return dict(basis="code_sha записи (прежняя запись без mesh_code_sha)", code_sha=cs)
    leg = legacy_mesh_code(cs, jobs_path) if cs else dict(error="в записи нет ни mesh_code_sha, ни code_sha")
    if leg.get("mesh_code_sha") == now:
        return dict(basis="пины файла задач того же code_sha (прежняя запись без mesh_code_sha)", code_sha=cs, mesh_code_sha=now,
                    jobs=leg["jobs"], commit=leg["commit"])
    cur = F.mesh_code_parts()
    why = leg.get("error") or "по пинам другие: " + ", ".join(k for k, v in leg["parts"].items() if v != cur.get(k))
    raise SystemExit(f"{name}: другой код fea_mass ({cs} против {F.code_sha()}), код сетки и входа ccx не подтверждён ({why}) - {redo}")


# --------------------------------------------------------------------------- замер сеток base и fine (локально, ccx)
def calibrate(cases_path, key, part_ids, out, timeout=14400):
    """для деталей варианта key: сетка base и fine (fea_mass conv_level), статика одной доли (100 %) и частоты одной доли с ND 1
    (комплексный случай циклической симметрии; преднагружение - то же, что у статики); процессорное время и память ccx.
    Детали - по одной (память). Вход сметы: q (преднагружение доли), e (собственные формы одного ND), p и pm (рост с узлами)"""
    import ccx3d as C
    doc, cases = F.load_cases(cases_path)
    c = next(x for x in cases if x.get("key") == key)
    parts = {p["id"]: p for p in F.case_parts(c)[0]}
    rows = []
    for pid in part_ids:
        p = parts[pid]
        for level in (F.DEFAULTS["level"], F.DEFAULTS["conv_level"]):
            wd = tempfile.mkdtemp(prefix=f"calib_{pid}_{level}_", dir=os.environ.get("FEA3D_TMP") or None)
            t0 = time.time()
            try:
                mesh = F.build_mesh(p, level)
                t_mesh = time.time() - t0
                mats = F.part_materials(p)
                T = F.temperature_nodes(mesh, p)
                mesh.write_inp(os.path.join(wd, "mesh.inp"))
                cards = F._mat_cards(mats, mesh)
                N = mesh.meta["Z"]
                st = C.run_ccx(wd, "static", C.static_deck(N, cards, p["rpm"], [1.0], mesh.node_ids, T), timeout=timeout)
                fr = C.run_ccx(wd, "freq", C.freq_deck(N, cards, p["rpm"], [1.0], mesh.node_ids, T, F.DEFAULTS["nmodes"], 1, nd_min=1),
                               timeout=timeout)
                eig = C.read_eigen_steps(os.path.join(wd, "freq.dat")) if fr["ok"] else []
                rows.append(dict(id=pid, kind=p["kind"], level=level, nodes=mesh.meta["n_nodes"], Z=N, t_mesh_s=round(t_mesh, 1),
                                 static=dict((k, st[k]) for k in ("ok", "cpu_s", "seconds", "maxrss_mb")),
                                 freq_nd1=dict((k, fr[k]) for k in ("ok", "cpu_s", "seconds", "maxrss_mb")),
                                 nd_found=sorted(int(k) for k in (eig[0] if eig else {}))))
            finally:
                shutil.rmtree(wd, ignore_errors=True)
            print(json.dumps(rows[-1], ensure_ascii=False), flush=True)
    res = dict(title="массовая 3D-прочность: замер сеток base и fine (статика одной доли, частоты одной доли ND 1)",
               cases=os.path.basename(cases_path), cases_sha256=_sha(cases_path), code_sha=F.code_sha(), mesh_code_sha=F.mesh_code_sha(),
               key=key, ccx=C.ccx_version(), host=dict(nproc=os.cpu_count(), cpu=_cpu_name()),
               note="деталь за деталью, один процесс ccx в один поток; maxrss_mb - наибольший RSS дочерних процессов к концу вызова "
                    "(накопительно по вызовам этого процесса - у частот не меньше статики)",
               rows=rows)
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    return res


def _threads_one(args):
    """одно число потоков в отдельном процессе: maxrss дочерних процессов (ccx3d) копится по вызовам процесса - у каждого числа
    потоков свой счёт; статика раньше частот (у частот память больше)"""
    cases_path, key, part_id, nt, timeout = args
    import ccx3d as C
    os.environ["FEA3D_CCX_THREADS"] = str(nt)
    doc, cases = F.load_cases(cases_path)
    c = next(x for x in cases if x.get("key") == key)
    p = next(x for x in F.case_parts(c)[0] if x["id"] == part_id)
    mesh = F.build_mesh(p, F.DEFAULTS["level"])
    mats, T = F.part_materials(p), F.temperature_nodes(mesh, p)
    cards, N = F._mat_cards(mats, mesh), mesh.meta["Z"]
    wd = tempfile.mkdtemp(prefix=f"thr_{part_id}_{nt}_", dir=os.environ.get("FEA3D_TMP") or None)
    try:
        mesh.write_inp(os.path.join(wd, "mesh.inp"))
        st = C.run_ccx(wd, "static", C.static_deck(N, cards, p["rpm"], [1.0], mesh.node_ids, T), timeout=timeout)
        fr = C.run_ccx(wd, "freq", C.freq_deck(N, cards, p["rpm"], [1.0], mesh.node_ids, T, F.DEFAULTS["nmodes"], 1, nd_min=1),
                       timeout=timeout)
    finally:
        shutil.rmtree(wd, ignore_errors=True)
    return dict(threads=nt, nodes=mesh.meta["n_nodes"], ok=st["ok"] and fr["ok"], ccx=C.ccx_version(),
                static=dict((k, st[k]) for k in ("seconds", "cpu_s", "maxrss_mb")),
                freq_nd1=dict((k, fr[k]) for k in ("seconds", "cpu_s", "maxrss_mb")))


def threads_probe(cases_path, key, part_id, nts, out, timeout=3600):
    """потоки ccx (FEA3D_CCX_THREADS): одна деталь, сетка base, статика одной доли (100 %) и частоты одной доли ND 1 - при каждом
    числе потоков из nts, каждое в своём процессе (по очереди); настенное и процессорное время, память. Вход thread_model"""
    import multiprocessing as mp
    rows = []
    for nt in nts:
        with ProcessPoolExecutor(1, mp_context=mp.get_context("spawn")) as ex:
            rows.append(ex.submit(_threads_one, (cases_path, key, part_id, nt, timeout)).result())
        print(json.dumps(rows[-1], ensure_ascii=False), flush=True)
    one = next((r for r in rows if r["threads"] == 1), None)
    ratio = {str(r["threads"]): dict(wall_static=round(one["static"]["seconds"] / r["static"]["seconds"], 3),
                                     wall_freq=round(one["freq_nd1"]["seconds"] / r["freq_nd1"]["seconds"], 3),
                                     cpu_freq=round(r["freq_nd1"]["cpu_s"] / one["freq_nd1"]["cpu_s"], 3),
                                     mem_freq=round(r["freq_nd1"]["maxrss_mb"] / one["freq_nd1"]["maxrss_mb"], 3))
             for r in rows if one and r["threads"] != 1 and r["ok"] and one["ok"]}
    res = dict(title="массовая 3D-прочность: потоки ccx (FEA3D_CCX_THREADS) - статика одной доли и частоты одной доли ND 1",
               cases=os.path.basename(cases_path), cases_sha256=_sha(cases_path), code_sha=F.code_sha(), mesh_code_sha=F.mesh_code_sha(),
               key=key, part=part_id,
               nodes=rows[0]["nodes"] if rows else None, level=F.DEFAULTS["level"], ccx=rows[0]["ccx"] if rows else None,
               host=dict(nproc=os.cpu_count(), cpu=_cpu_name()),
               note="ускорение - время при 1 потоке / время при n; частоты - вызов целиком (преднагружение + ND 1); память - наибольший "
                    "RSS ccx (каждое число потоков - свой процесс); машина замера могла быть занята другими расчётами (оценка)",
               rows=rows, speedup_vs_1=ratio)
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    return res


def cpu_ratio(local_json, out, bench=None):
    """скорость процессора: статика ccx в один поток на одних и тех же сетках колеса (routes/gtu/platform/bench/speed_ccx.py) -
    локально (local_json) и на c7a.16xlarge (BENCH). На сетку - время c7a при тех же узлах (степень между соседними сетками
    замера c7a), отношение локальное/c7a; cpu_k - наименьшее (осторожно)"""
    bench = bench or os.path.join(REPO, BENCH)
    bd = json.load(open(bench, encoding="utf-8"))
    bc = next(x for x in bd["ccx"] if x["itype"] == DEFAULTS["instance_type"])
    pts = sorted((m["nodes"], m["static_by_threads"]["1"]["wall_s"]) for m in bc["meshes"] if (m.get("static_by_threads") or {}).get("1"))
    ld = json.load(open(local_json, encoding="utf-8"))
    rows = []
    for m in ld["meshes"]:
        st = next((r for r in m.get("static") or [] if r.get("threads") == 1 and r.get("status") == "finished"), None)  # статус speed_ccx.wait_ccx
        if not st or len(pts) < 2:
            continue
        n = m["nodes"]
        i = max(0, min(len(pts) - 2, sum(1 for x, _ in pts if x <= n) - 1))
        (n0, t0), (n1, t1) = pts[i], pts[i + 1]
        b = math.log(t1 / t0) / math.log(n1 / n0)
        tc = t0 * (n / n0) ** b
        rows.append(dict(nodes=n, local_s=st["wall_s"], c7a_s=round(tc, 2), ratio=round(st["wall_s"] / tc, 3),
                         c7a_from=[n0, n1], extrapolated=not (n0 <= n <= n1)))
    res = dict(title="массовая 3D-прочность: скорость процессора - статика ccx в один поток, локально против c7a.16xlarge",
               local=dict(file=os.path.basename(local_json), sha256=_sha(local_json), machine=dict(nproc=os.cpu_count(), cpu=_cpu_name()),
                          date=ld.get("date"), ccx=ld.get("ccx_version")),
               c7a=dict(file=BENCH, sha256=_sha(bench), run_id=bd.get("run_id"), job=bc.get("job"), points=pts, ccx=bc.get("ccx_version")),
               rows=rows, cpu_k=min([r["ratio"] for r in rows], default=None),
               note="cpu_k - во сколько раз c7a.16xlarge быстрее локальной машины на одном вызове ccx (наименьшее по сеткам); "
                    "тот же вход speed_ccx.py (колесо core130, C3D10, CENTRIF, SPOOLES); локальная машина без других расчётов")
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    return res


def cpu_model(path):
    """cpu_k из замера скорости процессора; без файла - 1 (время машины задачи = локальному)"""
    if path and os.path.isfile(path):
        k = json.load(open(path, encoding="utf-8")).get("cpu_k")
        if k and k > 0:
            return float(k)
    return 1.0


def _cpu_name():
    """процессор замера без марки изготовителя (открытый репозиторий): архитектура и частота из /proc/cpuinfo"""
    import platform
    try:
        for ln in open("/proc/cpuinfo"):
            if ln.startswith("model name"):
                m = re.search(r"@\s*([0-9.]+\s*GHz)", ln)
                return f"{platform.machine()} {m.group(1)}" if m else platform.machine()
    except OSError:
        pass
    return platform.machine()


# --------------------------------------------------------------------------- время и память детали: проба и замер -> перенос
def probe_parts(probe_full):
    """детали пробы (итог fea_mass merge, сетка base): узлы, ND, время сетки, процессорное время ccx статики и частот, отрезки"""
    d = json.load(gzip.open(probe_full, "rt", encoding="utf-8"))
    out = []
    for v in d["variants"]:
        for p in v["parts"]:
            if p.get("status") != "ok":
                continue
            m, fq = p["mesh"], p.get("ccx_freq") or {}
            out.append(dict(key=v.get("key"), id=p["id"], kind=p["kind"], nodes=m["n_nodes"], nd=m["Z"] // 2 + 1,
                            t_mesh_s=(m.get("t_geometry_s") or 0) + (m.get("t_mesh_s") or 0),
                            cpu_static_s=(p.get("ccx_static") or {}).get("cpu_s"), cpu_freq_s=fq.get("cpu_s"), units=fq.get("units") or 1,
                            n_static=len((p.get("static") or {}).get("fractions") or []),
                            n_freq=len(((p.get("campbell") or {}).get("table")) or []), t_total_s=p.get("t_total_s"),
                            rss_mb=max((p.get("ccx_static") or {}).get("maxrss_mb") or 0, fq.get("maxrss_mb") or 0)))
    return d, out


def _exp(a, b, na, nb):
    return math.log(b / a) / math.log(nb / na) if a and b and a > 0 and b > 0 and nb != na else None


def calib_model(calib):
    """из замера: по детали - узлы fine/base, рост времени статики, собственных форм и памяти с узлами; q/S1 и e на ND 1"""
    by = {}
    for r in calib["rows"]:
        by.setdefault(r["id"], {})[r["level"]] = r
    out = {}
    for pid, lv in by.items():
        b, f = lv.get(F.DEFAULTS["level"]), lv.get(F.DEFAULTS["conv_level"])
        if not (b and f and b["static"]["ok"] and f["static"]["ok"] and b["freq_nd1"]["ok"] and f["freq_nd1"]["ok"]):
            continue
        eb = b["freq_nd1"]["cpu_s"] - b["static"]["cpu_s"]      # частоты одной доли = преднагружение (как статика) + один ND
        ef = f["freq_nd1"]["cpu_s"] - f["static"]["cpu_s"]
        out[pid] = dict(kind=b["kind"], nodes_base=b["nodes"], nodes_fine=f["nodes"], fine_k=f["nodes"] / b["nodes"],
                        p_static=_exp(b["static"]["cpu_s"], f["static"]["cpu_s"], b["nodes"], f["nodes"]),
                        p_eig=_exp(eb, ef, b["nodes"], f["nodes"]),
                        p_mem=_exp(b["freq_nd1"]["maxrss_mb"], f["freq_nd1"]["maxrss_mb"], b["nodes"], f["nodes"]),
                        s1_base_s=b["static"]["cpu_s"], s1_fine_s=f["static"]["cpu_s"], e_nd1_base_s=eb, e_nd1_fine_s=ef,
                        rss_base_mb=b["freq_nd1"]["maxrss_mb"], rss_fine_mb=f["freq_nd1"]["maxrss_mb"],
                        t_mesh_base_s=b["t_mesh_s"], t_mesh_fine_s=f["t_mesh_s"])
    return out


def time_model(probe_rows, cal):
    """коэффициенты по виду детали (wheel, axial). p, pm - наибольшие по замеру колёс (они решают срок и память), не меньше
    NODE_EXP_MIN, MEM_EXP_MIN; s - статика 3 доли на n^p (проба), e - один ND одной доли на n^p (проба без преднагружения; не меньше
    замера на ND 1), q - преднагружение одной доли на n^p (замер: статика одной доли), mesh - с на узел (проба и замер), rss - МБ на
    n^pm (замер, наибольший по сеткам), fine_k - узлы fine/base (замер). Преднагружение в частотах пробы: без отрезков - статика
    3 доли × INC_FREQ_PRE/INC_STATIC, отрезками (--freq-split) - q·n^p на отрезок"""
    wheels = [c for c in cal.values() if c["kind"] == "wheel"]
    p = max([NODE_EXP_MIN] + [x for c in wheels for x in (c["p_static"], c["p_eig"]) if x is not None])
    pm = max([MEM_EXP_MIN] + [c["p_mem"] for c in wheels if c["p_mem"] is not None])
    k = {}

    def kind(kd):
        return k.setdefault(kd, dict(static=0.0, eig=0.0, pre=0.0, mesh=0.0, rss=0.0, fine_k=1.0, src=[], src_calib=[]))
    for pid, cc in cal.items():
        c = kind(cc["kind"])
        for lv in ("base", "fine"):
            n = cc[f"nodes_{lv}"]
            c["pre"] = max(c["pre"], cc[f"s1_{lv}_s"] / n ** p)
            c["eig"] = max(c["eig"], cc[f"e_nd1_{lv}_s"] / n ** p)
            c["mesh"] = max(c["mesh"], cc[f"t_mesh_{lv}_s"] / n)
            c["rss"] = max(c["rss"], cc[f"rss_{lv}_mb"] / n ** pm)
        c["fine_k"] = max(c["fine_k"], cc["fine_k"])
        c["src_calib"].append(pid)
    for r in probe_rows:
        c = kind(r["kind"])
        n = r["nodes"] ** p
        pre = c["pre"] * n * r["units"] if r["units"] > 1 and c["pre"] else r["cpu_static_s"] * INC_FREQ_PRE / INC_STATIC
        e = max(r["cpu_freq_s"] - pre, 0.5 * r["cpu_freq_s"]) / (r["nd"] * max(1, r["n_freq"]))
        c["static"] = max(c["static"], r["cpu_static_s"] / n)
        c["eig"] = max(c["eig"], e / n)
        c["mesh"] = max(c["mesh"], r["t_mesh_s"] / r["nodes"])
        c["src"].append(r["id"])
    for c in k.values():
        if not c["src"]:                       # пробы нет (проба - вариант пакета на AWS): статика 3 доли - по замеру одной доли
            c["static"] = STATIC3_K * c["pre"]
            c["src"] = [f"пробы нет: статика 3 доли = {STATIC3_K:g} × одна доля замера (оценка сверху), ND - замер ND 1"]
    return dict(p=p, pm=pm, kinds=k)


def _units(n_frac, nd, split):
    """отрезки частот как fea_mass.freq_units: (число отрезков, ND в самом длинном, одновременно вызовов ccx)"""
    if split <= 1:
        return 1, nd, 1
    m = max(1, min(nd, -(-int(split) // n_frac)))
    edges = [round(i * nd / m) for i in range(m + 1)]
    longest = max(b - a for a, b in zip(edges[:-1], edges[1:]))
    units = n_frac * sum(1 for a, b in zip(edges[:-1], edges[1:]) if b > a)
    return units, longest, min(int(split), units)


def thread_model(path):
    """замер потоков -> {n: (множитель настенного времени ccx, процессорного, памяти)}: настенное - по худшему из статики и
    частот, процессорное и память - частоты, не меньше 1. Без файла или при ускорении меньше THREAD_MIN_GAIN - только 1 поток"""
    out = {1: (1.0, 1.0, 1.0)}
    if path and os.path.isfile(path):
        d = json.load(open(path, encoding="utf-8"))
        for n, r in (d.get("speedup_vs_1") or {}).items():
            w = min(r["wall_static"], r["wall_freq"])
            if 1 < int(n) <= THREADS_MAX and w >= THREAD_MIN_GAIN:
                out[int(n)] = (1.0 / w, max(1.0, r["cpu_freq"]), max(1.0, r["mem_freq"]))
    return out


def part_pred(tm, kind, nodes, nd, n_static, n_freq, split, fine=False, threads=1, thr=None, nodes_fine=None):
    """прогноз детали без запаса: настенное время, мин (сетка + статика + самый долгий отрезок частот волнами по split; ccx в
    threads потоков - множители thr, thread_model), процессорное, мин, и пик памяти отрезков, ГиБ. nodes_fine - узлы сетки fine
    детали (строка переписи, поле nodes_fine; серия l3_lame), без него - узлы base × fine_k замера"""
    c, p = tm["kinds"][kind], tm["p"]
    n = (float(nodes_fine) if nodes_fine else nodes * c["fine_k"]) if fine else float(nodes)
    np_ = n ** p
    mesh = c["mesh"] * n
    static = c["static"] * np_ * n_static / 3.0 if not fine else c["pre"] * np_     # fine: статика одной доли
    units, longest, conc = _units(n_frac=n_freq, nd=nd, split=split)
    if not n_freq:                                       # только статика (fea_mass run --freq-fracs none): частот нет
        freq_wall = freq_cpu = 0.0
    elif units == 1:
        freq_wall = (c["static"] * np_ * INC_FREQ_PRE / INC_STATIC if not fine else c["pre"] * np_) + c["eig"] * np_ * nd * n_freq
        freq_cpu = freq_wall
    else:
        unit = c["pre"] * np_ + c["eig"] * np_ * longest
        waves = -(-units // conc)
        freq_wall = unit * waves
        freq_cpu = c["pre"] * np_ * units + c["eig"] * np_ * nd * n_freq
    wk, ck, mk = (thr or {1: (1.0, 1.0, 1.0)})[threads]
    mem = c["rss"] * n ** tm["pm"] * conc * mk / 1024.0
    sp = tm.get("cpu_k") or 1.0                        # процессор машины задачи быстрее локального в sp раз (замер cpu)
    return dict(wall_min=(mesh + (static + freq_wall) * wk) / 60.0 / sp, cpu_min=(mesh + (static + freq_cpu) * ck) / 60.0 / sp,
                mem_gib=mem, units=units, conc=conc, nodes=round(n))


def shard_times(census, cases, shards, tm, opts, conv_every, split, conv_split, threads=1, thr=None, skip=()):
    """прогноз частей; skip - детали (j, id) из кэша (fea_mass.reuse_plan): не считаются, в смету не входят"""
    by = {}
    for p in census["parts"]:
        by.setdefault(p["j"], []).append(p)
    out = []
    for k in range(shards):
        mine = [c for r, c in enumerate(cases) if r % shards == k]
        rows = []
        for r, c in enumerate(mine):
            for p in by.get(c["j"], []):
                if (c["j"], p["id"]) in skip:
                    continue
                x = part_pred(tm, p["kind"], p["nodes"], p["nd"], len(opts["static_fracs"]), len(opts["freq_fracs"]), split,
                              threads=threads, thr=thr)
                rows.append(dict(key=c.get("key"), id=p["id"], mode="main", nodes=p["nodes"], nd=p["nd"], min=round(x["wall_min"], 1),
                                 cpu_min=round(x["cpu_min"], 1), mem_gib=round(x["mem_gib"], 2), units=x["units"], conc=x["conc"]))
                if conv_every and r % conv_every == 0:
                    ndc = p["nd"] if opts.get("conv_nd_max") is None else min(p["nd"], int(opts["conv_nd_max"]) + 1)
                    y = part_pred(tm, p["kind"], p["nodes"], ndc, 1, 1 if opts["freq_fracs"] else 0, conv_split, fine=True,
                                  threads=threads, thr=thr, nodes_fine=p.get("nodes_fine"))
                    rows.append(dict(key=c.get("key"), id=p["id"], mode="conv", nodes=y["nodes"], nd=ndc, min=round(y["wall_min"], 1),
                                     cpu_min=round(y["cpu_min"], 1), mem_gib=round(y["mem_gib"], 2), units=y["units"], conc=y["conc"]))
        slow = max(rows, key=lambda x: x["min"]) if rows else None
        out.append(dict(shard=k, variants=[c.get("key") or c["j"] for c in mine], parts=len(rows), slowest=slow,
                        wall_min=slow["min"] if slow else 0.0, cpu_min=round(sum(x["cpu_min"] for x in rows), 1),
                        mem_peak_gib=round(sum(x["mem_gib"] for x in rows), 1), ccx_start=sum(x["conc"] for x in rows), rows=rows))
    return out


def choose_splits(census, cases, shards, tm, opts, conv_every, thr=None, skip=()):
    """K, Kc, T (потоки ccx): пик памяти каждой части <= MEM_FRAC·MEM_GIB и вызовов ccx в начале части × T <= NPROC; из допустимых -
    наименьший срок самой долгой части, при равенстве - меньше вызовов ccx (меньше повторов преднагружения), затем меньше потоков.
    Возврат: (K, Kc, T, части, перебор)"""
    tried, best = [], None
    stat = not opts["freq_fracs"]                         # только статика: отрезков частот нет - K = Kc = 1
    for K in ((1,) if stat else SPLITS_MAIN):
        for Kc in ((1,) if stat else SPLITS_CONV):
            for T in sorted(thr or {1: None}, reverse=True):
                st = shard_times(census, cases, shards, tm, opts, conv_every, K, Kc, T, thr, skip)
                mem = max(s["mem_peak_gib"] for s in st)
                wall = max(s["wall_min"] for s in st)
                start = max(s["ccx_start"] for s in st)
                ok = mem <= MEM_FRAC * MEM_GIB and start * T <= NPROC
                tried.append(dict(K=K, Kc=Kc, T=T, mem_peak_gib=mem, ccx_start=start, wall_min=wall, ok=ok))
                if ok and (best is None or (round(wall, 1), K + Kc, T) < (round(best[4], 1), best[0] + best[1], best[2])):
                    best = (K, Kc, T, st, wall)
    if best is None:
        raise SystemExit(f"нет K, Kc с пиком памяти части <= {MEM_FRAC * MEM_GIB:g} ГиБ (даже K = Kc = 1): {tried[-1]}")
    return best[0], best[1], best[2], best[3], tried


# --------------------------------------------------------------------------- журнал раннера: цены и потери спота
def _mj3():
    su2 = os.path.join(REPO, "routes", "gtu", "platform", "su2")
    if su2 not in sys.path:
        sys.path.insert(0, su2)
    import make_jobs_su2_v3 as MJ3       # noqa: E402 - ledger_stats (цены спота, MaxPrice, квоты, потери), expected_with_losses
    return MJ3


def ledger():
    return _mj3().ledger_stats(since=LEDGER_WIN[0], until=LEDGER_WIN[1], itype=DEFAULTS["instance_type"])


def estimate(shard_rows, max_min, lg, retries=RETRIES):
    regs = {r: lg.get(r) or {} for r in REGIONS}
    med = {r: (v.get("spot_usd_h") or {}).get("median") for r, v in regs.items()}
    mx = {r: (v.get("spot_usd_h") or {}).get("max") for r, v in regs.items()}
    loss = {r: (v.get("lost_per_machine_h") or [None, None])[1] for r, v in regs.items()}
    cheap = min((r for r in REGIONS if med.get(r)), key=lambda r: med[r])
    p_exp, p_max = med[cheap], max(x for x in mx.values() if x)
    lam_exp, lam_max = loss[cheap] or 0.0, max(x for x in loss.values() if x is not None)
    jobs, exp_usd = [], 0.0
    h_up = (max_min + 10) / 60.0                            # сторож + grace_min раннера
    ewl = _mj3().expected_with_losses        # пуассоновские потери, повтор с начала, попытка - до потери (как смета SU2 v3)
    for s in shard_rows:
        h = min(h_up, (SETUP_MIN + s["wall_min"] * TIME_K + UPLOAD_MIN) / 60.0)
        x = ewl(h, lam_exp, retries)
        e = x["hours"] * p_exp
        exp_usd += e
        jobs.append(dict(shard=s["shard"], h_job=round(h, 2), machine_h_expected=round(x["hours"], 2), p_lost_expected=round(x["p_loss"], 3),
                         p_fail_all=round(x["p_fail_all"], 3), usd_expected=round(e, 2)))
    up = len(shard_rows) * h_up * p_max * (1 + retries)
    return dict(
        machines=len(shard_rows), instance_type=DEFAULTS["instance_type"], regions=list(REGIONS), retries=retries,
        spot_price_usd_h=dict(expected=p_exp, expected_region=cheap, max_window=p_max, median_by_region=med, max_by_region=mx,
                              source=f"routes/gtu/platform/aws/ledger.jsonl, запуски {DEFAULTS['instance_type']} (спот) "
                                     f"{LEDGER_WIN[0]} - {LEDGER_WIN[1]} UTC (make_jobs_su2_v3.ledger_stats)"),
        lost_per_machine_h=dict(expected=lam_exp, max=lam_max, by_region=loss, note="верхняя оценка журнала (hi)"),
        per_job=jobs, usd_expected=round(exp_usd, 2), usd_upper_bound=round(up, 2),
        p_fail_all_max=max([j["p_fail_all"] for j in jobs], default=None),
        upper_rule=f"все задачи до сторожа ({max_min} + 10 мин) по наибольшей цене окна, каждая с {retries} повторами",
        note="оценка: время - перенос замера пробы по узлам × запас TIME_K; цены и потери - спот из журнала (допущение плана)")


# --------------------------------------------------------------------------- что уже посчитано
def missing_block(cases, src):
    """что уже посчитано по деталям вариантов: итог L2 v3.1 (прогон 67e2, funnel_l2.py --what geom,fea) и v3.3 (тепловое поле
    дисков) - осесимметричный disk.py; трёхмерных итогов fea3d в репозитории нет. Тождество колёс - sha256 файла заданий L2"""
    p = os.path.join(REPO, "routes/gtu/funnel/aws/l2_v31/funnel_l2_results.json")
    d = json.load(open(p, encoding="utf-8")) if os.path.isfile(p) else {}
    rows = {r["key"]: r for r in d.get("rows") or []}
    inp = (d.get("inputs") or [{}])[0]
    found3d = sorted(_rel(x) for x in __import__("glob").glob(os.path.join(REPO, "routes", "**", "fea3d_results*.json*"), recursive=True)
                     if "_probe" not in os.path.basename(x))
    out = []
    for c in cases:
        r = rows.get(c.get("key")) or {}
        fea = r.get("fea") or {}
        out.append(dict(key=c.get("key"), l2_v31_axisym=sorted(k for k in fea if not k.endswith(("_upper", "_bore", "_iso"))),
                        l2_v31_axisym_unchecked=sorted(x.split(":")[-1] for x in r.get("strength_unchecked") or []),
                        l2_v31_wheels_mesh_cfd=sorted((r.get("geom") or {}).keys()), parts_3d_done=0,
                        parts_3d_needed=None))
    same = inp.get("sha256") == src.get("cases_sha256")
    return dict(
        rule=("L2 v3.1 (прогон 20261204T010630Z-67e2): колёса - impeller.py по тем же аргументам (файл заданий "
              f"{inp.get('file')}, sha256 {'совпадает' if same else 'НЕ совпадает'} с файлом заданий случаев) - только сетка канала CFD "
              "(what geom); прочность (what fea) - осесимметричный disk.py: колесо компрессора - равнопрочный диск по D2 без лопаток "
              "(часть колёс не считалась - нет свойств материала: l2_v31_axisym_unchecked), один диск на турбину (turb_disc, pt_disc); v3.3 - тепловое поле этих же дисков "
              "(disc_thermal.py, осесимметрично). Трёхмерного счёта (сектор с лопатками и замком, частоты с преднагружением и "
              "диаграмма Кэмпбелла, МЦУ и ползучесть по узлам, корень пера) нет ни у одной детали отбора: строится всё - "
              f"{sum(len(F.case_parts(c)[0]) for c in cases)} деталей"),
        l2_cases_identity=dict(l2_v31_input_sha256=inp.get("sha256"), cases_l2_sha256=src.get("cases_sha256"), same=same),
        fea3d_results_in_repo=found3d, l2_results=_rel(p), by_variant=[dict(x, parts_3d_needed=len(F.case_parts(c)[0]))
                                                                        for x, c in zip(out, cases)])


# --------------------------------------------------------------------------- сборка
def reuse_block(cases, shards, opts, conv_every, archives):
    """кэш деталей с теми же входами (fea_mass.reuse_index / reuse_plan по частям, как run_shards): детали и источники.
    Возврат: (hits, источники)"""
    idx, src = F.reuse_index(archives)
    hits = {}
    for k in range(shards):
        mine = [c for r, c in enumerate(cases) if r % shards == k]
        hits.update(F.reuse_plan(mine, opts, idx, F.code_sha(), conv_every))
    return hits, src


def reuse_cpu_archived(hits):
    """процессорное время ccx готовых деталей по их архиву (основная сетка cpu_ccx_s и сетка сходимости fine), с"""
    main = sum(h["main"]["result"].get("cpu_ccx_s") or 0 for h in hits.values())
    conv = sum(((((h.get("conv") or {}).get("result") or {}).get("fine") or {}).get(x) or {}).get("cpu_s", 0)
               for h in hits.values() for x in ("ccx_static", "ccx_freq"))
    return round(main, 1), round(conv, 1)


def build(cases_path, shards, out, conv_every, level=LEVEL, paths=None, static_only=False, retries=RETRIES, reuse=None):
    """файл задач по файлу случаев, переписи и замеру. static_only - только статика (fea_mass run --freq-fracs none, и у сетки
    сходимости; серия l3_lame): частот в задачах и в смете нет. retries - повторы раннера (--retries) в команде, плане и смете;
    reuse - итоги прежних прогонов (кэш деталей, --reuse-from)"""
    nm = paths or names(cases_path)
    doc, cases = F.load_cases(cases_path)
    cen = json.load(open(nm["census"], encoding="utf-8"))
    if cen["cases_sha256"] != _sha(cases_path):
        raise SystemExit(f"{nm['census']}: перепись сеток не по этому файлу случаев (sha256)")
    jobs_rec = nm.get("out") or names(cases_path)["out"]       # файл задач этого отбора: его версии в истории git - пины прежнего кода
    mcheck = dict(census=mesh_code_check(cen, nm["census"], jobs_rec, "переписать (fea_mass.py census)"))
    if cen.get("n_errors"):
        raise SystemExit(f"{nm['census']}: у {cen['n_errors']} деталей сетка не построена")
    if cen.get("level") != level:
        raise SystemExit(f"{nm['census']}: перепись - сетка {cen.get('level')}, задачи - {level}")
    has_probe = os.path.isfile(nm["probe"]) and os.path.isfile(nm["probe_full"])
    if has_probe:
        psum = json.load(open(nm["probe"], encoding="utf-8"))
        pfull, prow = probe_parts(nm["probe_full"])
        mcheck["probe"] = mesh_code_check(pfull, nm["probe_full"], jobs_rec, "повторить пробу")
    else:                                      # проба не локально: время - по замеру сеток (calib) с запасом TIME_K
        psum, pfull, prow = {}, {"variants": []}, []
    cal = json.load(open(nm["calib"], encoding="utf-8"))
    mcheck["calib"] = mesh_code_check(cal, nm["calib"], jobs_rec, "повторить calibrate")
    cm = calib_model(cal)
    tm = time_model(prow, cm)
    tm["cpu_k"] = cpu_model(nm.get("cpu"))
    if set(tm["kinds"]) != {"wheel", "axial"} or any(not c["pre"] or not c["rss"] for c in tm["kinds"].values()):
        raise SystemExit(f"в пробе и замере нет деталей обоих видов с данными (есть {sorted(tm['kinds'])}, замер {sorted(cm)})")
    opts = dict(F.DEFAULTS, level=level, conv_every=conv_every, conv_nd_max=CONV_ND_MAX if conv_every and not static_only else None)
    if static_only:
        opts["freq_fracs"] = []
    thr = thread_model(nm.get("threads"))
    hits, rsrc = reuse_block(cases, shards, opts, conv_every, reuse) if reuse else ({}, None)
    K, Kc, T, st, tried = choose_splits(cen, cases, shards, tm, opts, conv_every, thr, set(hits))
    wall = max(s["wall_min"] for s in st)
    compute = wall * TIME_K
    max_min = int(min(MAX_MIN_CAP, math.ceil(SETUP_MIN + compute + UPLOAD_MIN + 10)))
    # тайм-аут вызова ccx: сетка (наибольшая по прогнозу, × запас) + статика + отрезок частот (2 тайм-аута) <= срок команды без
    # установки и запаса; отрезки частот детали идут волнами только при split < отрезков - у выбранных K, Kc волна одна (проверка ниже);
    # повтор ccx после «too many cutbacks» (ccx3d.run_ccx_retry) - в тот же тайм-аут
    mesh_max = (max((tm["kinds"][p["kind"]]["mesh"] * p["nodes_fine"] if p.get("nodes_fine") else     # узлы fine переписи (l3_lame)
                     tm["kinds"][p["kind"]]["mesh"] * p["nodes"] * tm["kinds"][p["kind"]]["fine_k"]) for p in cen["parts"])
                * TIME_K / 60.0 / tm["cpu_k"])
    # только статика (static_only): вызов ccx у детали один - тайм-аут на весь остаток срока
    timeout_s = int(60 * max(10.0, (max_min - UPLOAD_MIN - SETUP_MIN - 5 - mesh_max) / (1.0 if static_only else 2.0)))
    waves = [dict(shard=s["shard"], **r) for s in st for r in s["rows"] if r["units"] > r["conc"]]
    budget = max_min - SETUP_MIN - UPLOAD_MIN - 10
    at_risk = [dict(shard=s["shard"], **r) for s in st for r in s["rows"] if r["min"] * TIME_K > budget]
    files = pins(cases_path)
    if reuse:                                  # архивы кэша и их файлы случаев - в пинах (сверка до счёта)
        for a in reuse:
            files.setdefault(_rel(a), _sha(a))
            cp = F._reuse_cases_path(a, json.load(gzip.open(a, "rt", encoding="utf-8")))
            if cp:
                files.setdefault(_rel(cp), _sha(cp))
    rel_cases = _rel(cases_path)
    kv = doc["source"].get("kv") or "KV-3"
    tag, sfx = nm["tag"], nm["sfx"]
    jobs = []
    for s in st:
        k = s["shard"]
        name = f"fea3d{tag.replace('_', '-')}-s{k:03d}"
        cmd = ("set -e\nexport FEA3D_TMP=/tmp/fea3d_work MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1\nmkdir -p \"$FEA3D_TMP\"\n"
               + (f"export FEA3D_CCX_THREADS={T}\n" if T > 1 else "") +
               "{ python3 -V; ccx -v 2>&1 | head -n 2; echo \"nproc $(nproc) NPROC $NPROC\"; free -g; } > \"$GTU_OUT/env.txt\" 2>&1 || true\n"
               "set +e\n"
               f"/opt/venv/bin/python {REL}/fea_mass.py run --cases {rel_cases} --shards {shards} --shard {k} --workers \"$NPROC\" "
               f"--level {level} --conv-every {conv_every} "
               + (f"--conv-nd-max {CONV_ND_MAX} " if conv_every and not static_only else "")
               + ("--freq-fracs none " if static_only else "") +
               f"--freq-split {K} --conv-freq-split {Kc} --timeout {timeout_s} --tag {tag} "
               + (f"--reuse {' '.join(_rel(a) for a in reuse)} " if reuse else "") +
               "--out \"$GTU_OUT\" > \"$GTU_OUT/run.out\" 2>&1\n"
               "rc=$?\nls -l \"$GTU_OUT\" > \"$GTU_OUT/_parts_list.txt\"\nexit $rc")
        jobs.append(dict(name=name, container="ubuntu:24.04", container_setup=container_setup(files), max_min=max_min, command=cmd))
    dirs = " ".join(f"routes/gtu/platform/aws/runs/<run_id>/{j['name']}" for j in jobs)
    merge = dict(
        commands=[f"python3 {REL}/fea_mass.py merge --cases {rel_cases} --in {dirs} --out-dir {nm['results']} --suffix {sfx} --tag {tag}"],
        expect=dict(parts=shards, variants=len(cases), files=[f"{F.part_name(kv, len(cases), k, shards, tag)}" for k in range(shards)]),
        where="сессия с ключами после runner.py collect всех задач; --in - папки задач (runs/<run_id>/<задача>; попытка после потери "
              "спота - своя папка, повтор части с тем же содержанием принимается как duplicate_same)",
        check=(f"слияние: полнота частей, тот же файл случаев (sha256), код (code_sha; части не текущего кода - вердикты заново текущим, "
               f"reverdict и смены вердиктов - в итоге), параметры; итог - fea3d_results{sfx}.json.gz, "
               f"fea3d_verdicts{sfx}.json, fea3d_summary{sfx}.json; деталь со статусом «ошибка» - вердикт варианта «ошибка», "
               "причина в errors"))
    est = estimate(st, max_min, ledger(), retries)
    rblock = None
    if reuse:
        st_all = shard_times(cen, cases, shards, tm, opts, conv_every, K, Kc, T, thr)
        cpu_all, cpu_left = sum(s_["cpu_min"] for s_ in st_all), sum(s_["cpu_min"] for s_ in st)
        a_main, a_conv = reuse_cpu_archived(hits)
        rblock = dict(sources=rsrc, n_parts=len(hits), n_conv=sum(1 for h in hits.values() if h.get("conv")),
                      parts=[dict(j=j, id=pid, modes=["main"] + (["conv"] if h.get("conv") else []), src=h["main"]["src"])
                             for (j, pid), h in sorted(hits.items())],
                      cpu_min_predicted=dict(all=round(cpu_all, 1), left=round(cpu_left, 1), saved=round(cpu_all - cpu_left, 1),
                                             saved_share=round((cpu_all - cpu_left) / cpu_all, 4) if cpu_all else None),
                      cpu_s_archived=dict(main=a_main, conv=a_conv),
                      rule=("деталь не считается, если её вход (деталь case_parts целиком), режимы этого прогона (main и conv), opts "
                            "без timeout_s и conv_every и code_sha совпали с деталью итога-источника; итог детали - из источника с полем "
                            "reused; смета - без этих деталей (прогноз - оценка)"))
    srcs = doc["source"]
    probe_ok = (bool(psum.get("summary", {}).get("verdicts")) and not any(p.get("status") != "ok" for v in pfull["variants"] for p in v["parts"])
                if has_probe else None)
    the = dict(
        _comment=("Массовая 3D-прочность (CalculiX, секторы с циклической симметрией) колёс компрессора и дисков осевых ступеней турбин "
                  f"вариантов отбора уровня 3 {srcs.get('select')} ({len(cases)} вариантов, {srcs.get('n_wheels')} колёс - те же, что у SU2 "
                  "L3). Раннер берёт только defaults и jobs; остальное - для сессии с ключами. AWS не вызывался; runner.py plan - без AWS. "
                  "Числа сметы - оценка. Сгенерировано make_jobs_fea_mass.py; правки - в нём. НЕ ЗАПУСКАЛОСЬ."),
        defaults=dict(DEFAULTS),
        jobs=jobs,
        input=dict(cases=rel_cases, cases_sha256=_sha(cases_path), source=srcs, code_sha_fea_mass=F.code_sha(), code_sha256=files,
                   mesh_code_sha=F.mesh_code_sha(), mesh_code_check=mcheck,
                   level=level, opts=dict(static_fracs=opts["static_fracs"], freq_fracs=opts["freq_fracs"], nmodes=opts["nmodes"],
                                          conv_every=conv_every, conv_level=opts["conv_level"], conv_nd_max=opts["conv_nd_max"],
                                          timeout_s=timeout_s,
                                          freq_split=K, conv_freq_split=Kc, ccx_threads=T),
                   shard_rule="вариант r (порядок файла случаев) -> часть r % S; все детали варианта - в той же части",
                   census=_rel(nm["census"]), census_sha256=_sha(nm["census"]),
                   **({"probe": _rel(nm["probe"]), "probe_sha256": _sha(nm["probe"])} if has_probe else {"probe": None}),
                   calib=_rel(nm["calib"]), calib_sha256=_sha(nm["calib"]),
                   **({"cpu": _rel(nm["cpu"]), "cpu_sha256": _sha(nm["cpu"])} if os.path.isfile(nm.get("cpu") or "") else {}),
                   **({"threads": _rel(nm["threads"]), "threads_sha256": _sha(nm["threads"])} if os.path.isfile(nm.get("threads") or "")
                      else {})),
        missing=missing_block(cases, srcs),
        **({"reuse": rblock} if rblock else {}),
        time_model=dict(
            basis=((f"локальная проба {_rel(nm['probe_full'])} ({psum.get('cases')}: fea_mass.py run, сетка base) и " if has_probe else
                    "пробы нет (тяжёлый счёт - только на AWS; вариант пробы - в пакете): ") +
                   f"замер сеток base и fine {_rel(nm['calib'])} ({cal.get('host', {}).get('cpu')}, {cal.get('host', {}).get('nproc')} ядра): "
                   "процессорное время ccx и сетки, память ccx"
                   + ("" if _rel(nm["calib"]) == _rel(names(cases_path)["calib"]) else
                      f" (замер другого отбора: тот же код сетки и входа ccx - mesh_code_sha {F.mesh_code_sha()}, основание - "
                      f"input.mesh_code_check.calib; код fea_mass замера - {cal.get('code_sha')}; время деталей - по узлам переписи "
                      f"{_rel(nm['census'])} - оценка)")
                   + ("" if has_probe else
                   f"; статика 3 долей = {STATIC3_K:g} × одна доля, частоты - ND 1 замера × число ND и долей - оценка до счёта на AWS")
                   + ("; только статика (--freq-fracs none): частот нет ни у основной сетки, ни у сетки сходимости" if static_only else "")),
            node_exp=round(tm["p"], 3), mem_exp=round(tm["pm"], 3), calib=cm, cpu_k=tm["cpu_k"],
            cpu_basis=_rel(nm["cpu"]) if os.path.isfile(nm.get("cpu") or "") else "замера нет: время машины задачи = локальному",
            coef_by_kind={kd: dict(static3_s_per_nodep=c["static"], eig_s_per_nodep_nd_frac=c["eig"], pre_s_per_nodep=c["pre"],
                                   mesh_s_per_node=c["mesh"], rss_mb_per_nodepm=c["rss"], fine_nodes_k=round(c["fine_k"], 3),
                                   from_probe=c["src"], from_calib=c["src_calib"]) for kd, c in tm["kinds"].items()},
            freq_split=K, conv_freq_split=Kc, ccx_threads=T, thread_k={str(n): dict(wall=round(w, 3), cpu=round(c, 3), mem=round(m, 3))
                                                                        for n, (w, c, m) in thr.items()},
            threads_basis=_rel(nm["threads"]) if os.path.isfile(nm.get("threads") or "") else None,
            splits_tried=tried, mem_budget_gib=MEM_FRAC * MEM_GIB, waves=waves,
            time_k=TIME_K, setup_min=SETUP_MIN, upload_min=UPLOAD_MIN,
            shards=st, wall_min_predicted=round(wall, 1), compute_min_with_k=round(compute, 1), max_min=max_min, ccx_timeout_s=timeout_s,
            max_min_capped=bool(max_min >= MAX_MIN_CAP), at_risk=at_risk, probe_parts=prow,
            note=("сторож = установка + самая долгая деталь × TIME_K + выгрузка + 10 мин; деталь идёт на своих ядрах (вызовов ccx "
                  "в начале части - ccx_start, долгие - колёса), настенное время ≈ процессорному самого долгого отрезка; перенос по "
                  "узлам и ND - оценка; пик памяти - все отрезки всех деталей части разом (оценка сверху)")),
        merge=merge,
        launch=dict(command=(f"python3 routes/gtu/platform/aws/runner.py run {_rel(out)} --branch {BRANCH} --live "     # файл задач в подпапке (l3_lame) - его путь
                             f"--regions {','.join(REGIONS)} --extra-fallback {','.join(EXTRA_FALLBACK)} --retries {retries}"),
                    note=("eu-north-1 - D30 (наименьшие потери спота), us-east-1 - соседние мощности (квота eu-north-1 - 7 машин); "
                          "c6a.16xlarge не запасной: в команде свой срок (--timeout) при wd_k 2")),
        estimate=est,
        gates=dict(rule="все пункты - до runner.py run --live",
                   code=dict(check="первая строка container_setup: sha256sum --check по input.code_sha256",
                             need=f"закоммитить и запушить в ветку {BRANCH} файлы input.code_sha256 в этом виде"),
                   probe=dict(ok=probe_ok, check=("локальная проба: все детали со статусом ok, слияние прошло (merge_checks)" if has_probe else
                                                  "пробы нет: время - замер сеток × TIME_K; деталь сверх тайм-аута пишется «ошибкой» с "
                                                  "причиной, пакет не теряется; итог пакета - замер для следующих отборов")),
                   census=(dict(ok=None, n_parts=cen["n_parts"], check=cen["derived"]["note"]) if cen.get("derived") else
                           dict(ok=not cen.get("n_errors"), n_parts=cen["n_parts"], check="сетки всех деталей построены (перепись)")),
                   memory=dict(ok=max(s["mem_peak_gib"] for s in st) <= MEM_FRAC * MEM_GIB, check=f"пик памяти части <= {MEM_FRAC:g} × "
                                                                                                  f"{MEM_GIB} ГиБ (оценка сверху)"),
                   plan=dict(ok=None, check="runner.py plan - код 0 (plan_check)")))
    return the


def plan_check(path, est):
    """runner.py plan по файлу (без AWS): регионы, запасные типы, повторы; цены и квоты - допущение из журнала"""
    lg = ledger()
    zones = ",".join(f"{z}={v}" for r in REGIONS for z, v in sorted(((lg.get(r) or {}).get("last_by_zone") or {}).items()) if z)
    quotas = ",".join(f"{r}={(lg.get(r) or {}).get('quota_spot_vcpu') or 448}" for r in REGIONS)
    args = ["plan", _rel(path), "--assume-price", str(est["spot_price_usd_h"]["expected"]), "--regions", ",".join(REGIONS),
            "--extra-fallback", ",".join(EXTRA_FALLBACK), "--retries", str(est.get("retries", RETRIES)), "--branch", BRANCH,
            "--vcpu-quota-per-region", quotas]
    if zones:
        args += ["--assume-zone-prices", zones]
    out = tempfile.mkdtemp(prefix="gtu_plan_")
    r = subprocess.run([sys.executable, RUNNER] + args + ["--out", out], capture_output=True, text=True, cwd=REPO, timeout=300)
    shutil.rmtree(out, ignore_errors=True)
    keep = [ln for ln in r.stdout.splitlines() if ln.startswith(("[задача]", "[бюджет]", "[зоны]", "[план]", "[очередь]", "[регион",
                                                                  "[запасные", "[тип"))]
    fc = [float(x) for ln in r.stdout.splitlines() for x in re.findall(r"прогноз[^\d]*([0-9]+\.[0-9]+)", ln)]
    return dict(command=" ".join(["python3", _rel(RUNNER)] + args), exit_code=r.returncode, lines=keep[:60],
                forecast_usd=(fc[-1] if fc else None), stderr=r.stderr.strip()[-2000:])


def write(doc, path, plan=True):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    if plan:
        doc["plan_check"] = plan_check(path, doc["estimate"])
        doc["gates"]["plan"]["ok"] = doc["plan_check"]["exit_code"] == 0
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
    return doc


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["calibrate"]:
        ap = argparse.ArgumentParser(description="замер сеток base и fine (ccx, локально)")
        ap.add_argument("--cases", required=True, help="файл случаев пробы")
        ap.add_argument("--key", required=True)
        ap.add_argument("--parts", required=True, help="детали через запятую (колесо и осевая ступень)")
        ap.add_argument("--out", required=True)
        a = ap.parse_args(argv[1:])
        calibrate(a.cases, a.key, [x for x in a.parts.split(",") if x], a.out)
        return 0
    if argv[:1] == ["cpu"]:
        ap = argparse.ArgumentParser(description="скорость процессора: локальный speed_ccx.py против замера c7a (BENCH)")
        ap.add_argument("--local", required=True, help="speed_ccx_core130.json локального прогона speed_ccx.py run")
        ap.add_argument("--out", required=True)
        a = ap.parse_args(argv[1:])
        print(json.dumps(cpu_ratio(a.local, a.out)["rows"], ensure_ascii=False))
        return 0
    if argv[:1] == ["threads"]:
        ap = argparse.ArgumentParser(description="потоки ccx: одна деталь, 1 и n потоков (локально)")
        ap.add_argument("--cases", required=True, help="файл случаев пробы")
        ap.add_argument("--key", required=True)
        ap.add_argument("--part", required=True)
        ap.add_argument("--threads", default="2,1")
        ap.add_argument("--out", required=True)
        a = ap.parse_args(argv[1:])
        threads_probe(a.cases, a.key, a.part, [int(x) for x in a.threads.split(",") if x], a.out)
        return 0
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cases", default=os.path.join(HERE, CASES))
    ap.add_argument("--shards", type=int, default=None, help="по умолчанию - число вариантов (вариант на машину)")
    ap.add_argument("--conv-every", type=int, default=CONV_EVERY)
    ap.add_argument("--level", default=LEVEL)
    ap.add_argument("--out", default=None, help="по умолчанию - jobs_fea_mass<sfx>.json рядом с файлом случаев")
    ap.add_argument("--no-plan", action="store_true")
    ap.add_argument("--static-only", action="store_true", help="только статика (fea_mass run --freq-fracs none, и у сетки сходимости)")
    ap.add_argument("--calib-from", default=None,
                    help="замер сеток другого отбора (тот же код сетки и входа ccx - mesh_code_sha, те же виды деталей: колесо и осевая "
                         "ступень) вместо своего; время деталей - по узлам переписи этого отбора")
    ap.add_argument("--reuse-from", nargs="+", default=None,
                    help="итоги слияния прежних прогонов (fea3d_results*.json.gz): детали с тем же входом, кодом и opts не считаются "
                         "(кэш: run --reuse, пины архивов, смета без них)")
    a = ap.parse_args(argv)
    nm = names(a.cases)
    if a.calib_from:
        nm["calib"] = os.path.abspath(a.calib_from)
    out = a.out or nm["out"]
    _, cases = F.load_cases(a.cases)
    shards = a.shards or len(cases)
    doc = build(a.cases, shards, out, a.conv_every, a.level, nm, static_only=a.static_only,
                reuse=[os.path.abspath(x) for x in a.reuse_from or []] or None)
    write(doc, out, plan=not a.no_plan)
    e, t = doc["estimate"], doc["time_model"]
    if doc.get("reuse"):
        rb = doc["reuse"]
        print(f"кэш: деталей {rb['n_parts']} (сходимость {rb['n_conv']}), процессорное время прогноз {rb['cpu_min_predicted']['saved']} "
              f"из {rb['cpu_min_predicted']['all']} мин, по архиву {rb['cpu_s_archived']} с")
    print(f"{_rel(out)}: задач {len(doc['jobs'])}, K {t['freq_split']}, Kc {t['conv_freq_split']}, потоков ccx {t['ccx_threads']}, сторож {t['max_min']} мин (прогноз самой "
          f"долгой детали {t['wall_min_predicted']} мин × {TIME_K:g}), тайм-аут ccx {t['ccx_timeout_s']} с, деталей не в срок "
          f"{len(t['at_risk'])}, пик памяти части {max(s['mem_peak_gib'] for s in t['shards'])} ГиБ; смета: ожидаемо {e['usd_expected']} "
          f"долл., верхняя граница {e['usd_upper_bound']} долл.; plan: код {(doc.get('plan_check') or {}).get('exit_code')}, прогноз "
          f"раннера {(doc.get('plan_check') or {}).get('forecast_usd')} долл.")
    return 0 if a.no_plan or doc["plan_check"]["exit_code"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
