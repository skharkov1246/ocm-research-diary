#!/usr/bin/env python3
"""Задания AWS семейства «корпус-оболочка и рама» для раннера routes/gtu/platform/aws/runner.py.

По умолчанию — только план (--plan): пакеты проверки CalculiX v2, число случаев, разбиение на части, оценка машино-часов
и долларов. Без обращения к AWS и без записи файлов.

  python3 make_jobs_evo_shell.py [--plan] [--n-parts 12]       # план (по умолчанию)
  python3 make_jobs_evo_shell.py --write [--n-parts 12]        # записать verify_ccx_v2.json, verify_ccx_v2_mesh.json,
                                                               #   jobs_evo_shell_ccx_v2.json (старые файлы не трогаются)
  python3 make_jobs_evo_shell.py --live --branch B             # живой запуск: runner.py run … --live (расходы!) — только явно;
                                                               #   файлы должны быть записаны и закоммичены (машины клонируют git)
  python3 make_jobs_evo_shell.py --islands [--merged-o … --merged-k … --nsga-o … --nsga-k …] [--write]
        прежний режим: острова MAP-Elites (jobs_evo_shell.json) и список элит verify_elites.json; запись отказывает, пока
        частоты быстрой модели не откалиброваны по ccx (shell_model.freq_unc_info), кроме --allow-uncalibrated.

Пакеты проверки CalculiX v2 (план исправлений 03.12.2026, разд. 5; решения владельца 03.12.2026: полосы отстройки ±15 %,
крепление «цапфы + задняя шпонка» = схема rear_lat по умолчанию):
 1. 48 системных случаев verify_elites.json (c000–c047: 41 уникальная элита; c043 повторяет геном c042 — проверка
    воспроизводимости; 6 литых эталонов системы) × 3 схемы опор (rear_lat, determinate, both_x). У картриджа — прежняя
    конструкция (cartridge legacy, как в прошлом пакете). В каждом случае: шаг частот до верха покрытия полос, статика
    k_x, k_y, подписи мод по энергии, напряжения балок по наборам, массы как в быстрой модели. c048 (проверка элемента) не
    входит: опор у него нет.
 2. Ветка картриджа: 24 случая картриджа (c024–c047) × 3 схемы, cartridge sleeve (обечайка, посадка, стойки к обечайке).
 3. Сходимость сетки: c000, c021 (оболочка) и c028 (картридж, sleeve) на сетке 180 × 360, схема rear_lat. Пара на сетке
    fine — те же случаи пакетов 1–2. Сетку берёт shell_ccx.MESH (запись с nz = 180, nt = 360); если её там нет — пакет 3
    не пишется и план говорит, чего не хватает.

Постановка шага 1 (решение владельца 04.12.2026): у случаев без ключа hot_fit shell_ccx берёт рабочую — шпонка подогнана
по горячему (shell_model.HOT_FIT_DEFAULT). Пакет v2, записанный до решения (jobs_evo_shell_ccx_v2.json, verify_ccx_v2.json),
прогнан на AWS прежним умолчанием (у rear_lat и both_x — запертый рост): прогон 20261204T041537Z-941b завершён 06:54Z
04.12.2026 неполным (ledger.jsonl, run_end) — все 12 частей сняты сторожем (код 137, 82–85 мин после запуска машины при
max_min 88; план обещал счёт части 7,0–54,4 мин; p08 — после двух снятий спота, в перезапуске 20261204T065720Z-aa32; при
12 частях часть — одна схема опор). Собрано 125 из 216 случаев (коммит cacb001, aws/ccx2_20261204T041537Z-941b/: rear_lat
40, determinate 44, both_x 41 из 72); время случая до 63 мин (ccx.seconds, 6 потоков); годно только досчитанное (README,
«Решения владельца 04.12.2026»). Результаты помечены сами (hot_fit, thermal_lock_step1), сводка ставит
их в колонку «запертый рост». Досчёт 91 случая: время случая — по собранным результатам 941b (ccx.seconds, до 63 мин), оценка ниже им занижена;
поднять max_min (WATCHDOG_MARGIN, T_CASE_S; ≥ 200 мин при 18 случаях на часть) или --n-parts. Те же файлы, прогнанные кодом после решения, дадут рабочую
постановку у rear_lat и both_x — пакет станет смешанным (сводка разведёт его по полю growth); для повтора прежнего счёта
нужен ключ hot_fit: false у случая или shell_ccx --locked-growth. Как досчитывать — решение владельца (окно), не принято.

Пакета замера колодок цапф (решение владельца 04.12.2026, п. 2: защемление до замера на пакете проверки CalculiX — случаи
× pad_bc clamp / pin в рабочей постановке) здесь нет: открытый пункт README; сторож — по времени случаев 941b
(до 63 мин), запуск — по решению владельца.

Разбиение одно: N частей (вход --n-parts, не меньше 10, по умолчанию 12). Случай k пакетов 1–2 — в части k mod N;
случай j пакета 3 — в части j mod N (вторая команда той же задачи, своя папка $GTU_OUT/mesh180). Порядок случаев —
«случай × схема», поэтому при N, кратном 12, все части одинаковы по составу пакетов.

Оценка времени: медиана прошлого пакета (сетка fine, 10 потоков, 12 мод, без статики) — T_CASE_S на случай; нижняя оценка —
она же. Поправка на число мод: время ∝ числу мод первого запуска (допущение) — по ней задаётся сторож max_min. Сетка
180 × 360: время × (2,25)^1,5 (допущение: прямой решатель на оболочечной сетке). 6 процессов на машину c7a.16xlarge,
спот PRICE_H (допущение). Сверка медианы по файлам прошлого пакета — в выводе плана.
"""
import argparse
import contextlib
import glob
import io
import json
import math
import os
import statistics
import subprocess
import sys
import tempfile

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
RUNNER = os.path.join(REPO, "routes", "gtu", "platform", "aws", "runner.py")
S = "routes/gtu/evo/shell"                      # путь семейства в клоне репозитория на машине
OUT = os.path.join(HERE, "jobs_evo_shell.json")            # прежний режим (острова)
VER = os.path.join(HERE, "verify_elites.json")             # прежний список элит (вход пакетов v2, не перезаписывается)
JOBS_V2 = os.path.join(HERE, "jobs_evo_shell_ccx_v2.json")
CASES_V2 = os.path.join(HERE, "verify_ccx_v2.json")        # пакеты 1–2 (сетка fine)
CASES_V2_MESH = os.path.join(HERE, "verify_ccx_v2_mesh.json")   # пакет 3 (сетка 180 × 360)
PAST_RUN = os.path.join(HERE, "aws", "ccx_20261203T162922Z-ccd2")   # прошлый пакет: сверка медианы времени
PIP = ["numpy==2.5.3", "scipy==1.18.1"]
N_ISL, N_PARTS_ISL, EVALS = 640, 10, 30000
CONTAINER = "ubuntu:24.04"
CONTAINER_SETUP = ["apt-get update -q",
                   "apt-get install -y -q --no-install-recommends calculix-ccx python3 python3-numpy python3-scipy"]

# ---- пакеты v2
SCHEMES = ("rear_lat", "determinate", "both_x")   # первая — решение владельца 03.12.2026 (по умолчанию)
N_PARTS_DEFAULT, N_PARTS_MIN = 12, 10
N_MODES_P1 = 80        # первый запуск шага частот: оболочке и прежнему картриджу нужно 25–55 мод до верха (ccx-разбор
#                        04.12.2026, грубая сетка); недобор ccx добирает повтором (shell_ccx.run, cover_retry)
N_MODES_SLEEVE = 120   # картридж с обечайкой — ≈ 100 мод до верха (там же); = shell_ccx.N_MODES_DEFAULT
CONV_CASES = (("c000", "оболочка"), ("c021", "оболочка"), ("c028", "картридж"))
CONV_NZ, CONV_NT = 180, 360
FINE_NZ, FINE_NT = 120, 240

# ---- оценка времени и денег (допущения — в выводе плана)
T_CASE_S = 140.0       # с на случай: медиана прошлого пакета ccd2 (49 случаев, сетка fine, 10 потоков, 12 мод, без статики)
MODES_PAST = 12        # мод в прошлом пакете
WORKERS, THREADS = 6, 10          # процессов ccx на машину и потоков у каждого (как в прошлом пакете)
CONV_THREADS = 16                 # пакет 3 идёт один после пакетов 1–2: больше потоков (ускорение в оценке не учтено)
MESH_EXP = 1.5                    # время ∝ (число элементов)^1,5 (допущение)
SETUP_MIN = 6.0                   # мин на машину: загрузка, контейнер, клонирование, выгрузка (оценка по _DONE.json ccd2)
PRICE_H = 1.43                    # долл./ч, c7a.16xlarge спот (допущение; бюджетная цена журнала 1,425)
WATCHDOG_MARGIN = 1.5             # сторож = запас × оценка с поправкой на моды + установка
MAX_MIN_RUNNER = 720              # предел max_min у runner.py
# прогон этих пакетов на AWS (20261204T041537Z-941b, ledger.jsonl): сторож из оценки выше не хватил ни одной части
PAST_V2_RUN = ("прогон 941b (04.12.2026) неполный: все 12 частей сняты сторожем (код 137, 82–85 мин после запуска при "
               "стороже 88 мин), собрано 125 из 216 случаев (cacb001); время случая до 63 мин (ccx.seconds, 6 потоков) — "
               "оценка генератора занижена; до нового запуска поднять max_min (≥ 200 мин при 18 случаях на часть) или --n-parts")


class PlanError(RuntimeError):
    pass


# =========================================================================== пакеты v2
def load_source(path=VER):
    with open(path, encoding="utf-8") as f:
        return json.load(f)["cases"]


def _role(c):
    return c.get("role") or {"canonical": "element_check", "reference": "system_reference"}.get(c["kind"], "elite")


def _base(c):
    keys = ("kind", "uid", "variant", "genome", "reference", "note", "fitness", "cell")
    return {k: c[k] for k in keys if k in c}


def conv_mesh_name():
    """имя сетки 180 × 360 в shell_ccx.MESH или None"""
    import shell_ccx as SC
    for name, m in SC.MESH.items():
        if m.get("nz") == CONV_NZ and m.get("nt") == CONV_NT:
            return name
    return None


def build_packs(src=None, mesh_name="auto"):
    """случаи пакетов 1–3: (fine — пакеты 1–2, mesh — пакет 3, сетка пакета 3 или None)"""
    src = load_source() if src is None else src
    sysc = [c for c in src if c["kind"] != "canonical"]
    fine = []
    for c in sysc:                                         # пакет 1: случай × схема
        for s in SCHEMES:
            d = dict(_base(c), tag=f"{c['tag']}_{s}", src_tag=c["tag"], pack=1, role=_role(c), mounts=s, n_modes=N_MODES_P1)
            if c["variant"] == "картридж":
                d["cartridge"] = "legacy"
            fine.append(d)
    for c in sysc:                                         # пакет 2: картридж с обечайкой
        if c["variant"] != "картридж":
            continue
        for s in SCHEMES:
            fine.append(dict(_base(c), tag=f"{c['tag']}_{s}_sleeve", src_tag=c["tag"], pack=2, role=_role(c), mounts=s,
                             cartridge="sleeve", n_modes=N_MODES_SLEEVE))
    mesh = conv_mesh_name() if mesh_name == "auto" else mesh_name
    conv = []
    byt = {c["tag"]: c for c in sysc}
    for t, v in CONV_CASES:
        c = byt[t]
        if c["variant"] != v:
            raise PlanError(f"пакет 3: {t} — вариант {c['variant']}, ожидался {v}")
        d = dict(_base(c), tag=f"{t}_rear_lat_mesh{CONV_NZ}", src_tag=t, pack=3, role=_role(c), mounts="rear_lat",
                 n_modes=N_MODES_SLEEVE if v == "картридж" else N_MODES_P1,
                 pair=f"{t}_rear_lat_sleeve" if v == "картридж" else f"{t}_rear_lat")
        if v == "картридж":
            d["cartridge"] = "sleeve"
        conv.append(d)
    tags = [c["tag"] for c in fine + conv]
    if len(set(tags)) != len(tags):
        raise PlanError("повтор метки случая в пакетах v2")
    return fine, conv, mesh


def partition(n_cases, n_parts):
    """одно разбиение: случай k → часть k mod N"""
    return [[k for k in range(n_cases) if k % n_parts == p] for p in range(n_parts)]


def t_case(c, scaled, mesh_factor=1.0):
    """оценка времени случая, с: база прошлого пакета; scaled — × (мод первого запуска / мод прошлого пакета)"""
    f = max(1.0, c["n_modes"] / MODES_PAST) if scaled else 1.0
    return T_CASE_S * f * mesh_factor


def mesh_factor():
    return ((CONV_NZ * CONV_NT) / (FINE_NZ * FINE_NT)) ** MESH_EXP


def part_minutes(fine_cases, conv_cases, scaled):
    """счёт части, мин: случаи пакетов 1–2 — в WORKERS процессов (не меньше самого долгого), затем пакет 3 по одному"""
    t = [t_case(c, scaled) for c in fine_cases]
    wall = max(sum(t) / WORKERS, max(t)) if t else 0.0
    wall += sum(t_case(c, scaled, mesh_factor()) for c in conv_cases)
    return wall / 60.0


def plan(n_parts=N_PARTS_DEFAULT, src=None, mesh_name="auto"):
    if not isinstance(n_parts, int) or n_parts < N_PARTS_MIN:
        raise PlanError(f"число частей {n_parts!r}: нужно целое не меньше {N_PARTS_MIN} (правило дробления прогона)")
    fine, conv, mesh = build_packs(src, mesh_name)
    if n_parts > len(fine):
        raise PlanError(f"частей {n_parts} больше, чем случаев пакетов 1–2 ({len(fine)}): пустые части")
    conv_use = conv if mesh else []
    pf, pc = partition(len(fine), n_parts), partition(len(conv_use), n_parts)
    parts = []
    for p in range(n_parts):
        fc, cc = [fine[k] for k in pf[p]], [conv_use[k] for k in pc[p]]
        lo, hi = part_minutes(fc, cc, False), part_minutes(fc, cc, True)
        mm = int(min(MAX_MIN_RUNNER, max(20, math.ceil(WATCHDOG_MARGIN * hi + SETUP_MIN))))
        parts.append(dict(part=p, cases=len(fc), conv=[c["tag"] for c in cc], pack1=sum(c["pack"] == 1 for c in fc),
                          pack2=sum(c["pack"] == 2 for c in fc), compute_min_low=round(lo, 1), compute_min_scaled=round(hi, 1),
                          max_min=mm, watchdog_short=bool(WATCHDOG_MARGIN * hi + SETUP_MIN > MAX_MIN_RUNNER)))
    mh_lo = sum(p["compute_min_low"] + SETUP_MIN for p in parts) / 60.0
    mh_hi = sum(p["compute_min_scaled"] + SETUP_MIN for p in parts) / 60.0
    pure_lo = (sum(t_case(c, False) for c in fine) / WORKERS + sum(t_case(c, False, mesh_factor()) for c in conv_use)) / 3600.0
    counts = {1: sum(c["pack"] == 1 for c in fine), 2: sum(c["pack"] == 2 for c in fine), 3: len(conv)}
    return dict(n_parts=n_parts, fine=fine, conv=conv, conv_mesh=mesh, conv_blocked=(mesh is None), parts=parts, counts=counts,
                cases_total=counts[1] + counts[2] + (counts[3] if mesh else 0),
                estimate=dict(machine_h_low=round(mh_lo, 2), machine_h_scaled=round(mh_hi, 2), usd_low=round(mh_lo * PRICE_H, 2),
                              usd_scaled=round(mh_hi * PRICE_H, 2), compute_machine_h_low=round(pure_lo, 2),
                              t_case_s=T_CASE_S, modes_past=MODES_PAST, n_modes={"пакет 1": N_MODES_P1, "пакет 2": N_MODES_SLEEVE},
                              workers=WORKERS, threads=THREADS, conv_threads=CONV_THREADS, mesh_factor=round(mesh_factor(), 3),
                              setup_min=SETUP_MIN, price_usd_h=PRICE_H, watchdog_margin=WATCHDOG_MARGIN,
                              max_min_max=max(p["max_min"] for p in parts)))


def past_median_s(run_dir=PAST_RUN):
    """сверка базы: медиана ccx.seconds по результатам прошлого пакета (None — файлов нет)"""
    s = []
    for fn in glob.glob(os.path.join(run_dir, "*", "c*", "ccx_result.json")):
        with open(fn, encoding="utf-8") as f:
            v = (json.load(f).get("ccx") or {}).get("seconds")
        if v:
            s.append(float(v))
    return (statistics.median(s), len(s)) if s else (None, 0)


# ---- сухая проверка пакета: настоящий shell_ccx.run_batch читает файл случаев и делит его на части, ccx не вызывается
class _SerialPool:
    def __init__(self, *_a, **_k):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *_a):
        return False

    def map(self, f, it, chunksize=1):  # noqa: ARG002
        return [f(x) for x in it]


class _SerialCtx:
    Pool = _SerialPool


def _check_job(job):
    """то, что _one берёт из задачи, — без ccx: вид, схема опор, конструкция картриджа, параметры формы, сетка"""
    import shell_ccx as SC
    import shell_model as SM
    if job["kind"] not in ("elite", "reference"):
        raise PlanError(f"{job['tag']}: вид {job['kind']!r} в пакете с опорами")
    if job["mounts"] not in SC.MOUNT_SCHEMES:
        raise PlanError(f"{job['tag']}: схема опор {job['mounts']!r}")
    if job["mesh"] not in SC.MESH:
        raise PlanError(f"{job['tag']}: сетка {job['mesh']!r} не в shell_ccx.MESH")
    if job["variant"] == "картридж" and job.get("cartridge") not in ("sleeve", "legacy"):
        raise PlanError(f"{job['tag']}: конструкция картриджа {job.get('cartridge')!r}")
    if job["kind"] == "reference":
        SM.reference_params(job["variant"], job["reference"])
    else:
        SM.decode(job["genome"])
    return dict(tag=job["tag"], mounts=job["mounts"], cartridge=job.get("cartridge"), mesh=job["mesh"], n_modes=job.get("n_modes"))


def _no_ccx(*_a, **_k):
    raise PlanError("сухая проверка вызвала расчёт ccx — так быть не должно")


def preflight_batch(path, n_parts, mesh="fine"):
    """каждая часть — через shell_ccx.run_batch с подменой расчёта случая (_one) и пула процессов (по одному, без fork);
    итог: ok, сколько случаев прочитано, каждый ли ровно в одной части, или текст ошибки"""
    import multiprocessing
    import shell_ccx as SC
    with open(path, encoding="utf-8") as f:
        want = [c.get("tag") or f"c{k:03d}" for k, c in enumerate(json.load(f)["cases"])]
    got, err = [], None
    old_one, old_run, old_ctx = SC._one, SC.run, multiprocessing.get_context
    opts = dict(mounts=SC.MOUNTS_DEFAULT, n_modes=None, f_cover=None, statics=True, cartridge="sleeve", extra_masses=True,
                perturbation=False, keep_frd=False)          # как у командной строки shell_ccx.py по умолчанию
    with tempfile.TemporaryDirectory(prefix="ccx_preflight_") as td:
        try:
            SC._one = _check_job
            SC.run = _no_ccx                      # страховка: настоящий расчёт в сухой проверке — отказ, а не ccx
            multiprocessing.get_context = lambda *_a, **_k: _SerialCtx
            with contextlib.redirect_stdout(io.StringIO()):
                for part in range(n_parts):
                    got += [r["tag"] for r in SC.run_batch(path, part, n_parts, 1, mesh, 1, td, **opts)]
        except Exception as ex:  # noqa: BLE001 — любой отказ читателя пакета — в итог проверки
            err = f"{type(ex).__name__}: {ex}"[:400]
        finally:
            SC._one, SC.run = old_one, old_run
            multiprocessing.get_context = old_ctx
    once = sorted(got) == sorted(want)
    return dict(ok=bool(err is None and once), read=len(got), cases=len(want), each_once=once, error=err, mesh=mesh)


def preflight_plan(pl):
    """сухая проверка обоих файлов случаев плана (во временной папке)"""
    out = {}
    with tempfile.TemporaryDirectory(prefix="ccx_cases_") as td:
        for key, cases, mesh in (("fine", pl["fine"], "fine"), ("mesh", pl["conv"], pl["conv_mesh"])):
            if key == "mesh" and pl["conv_blocked"]:
                continue
            fn = os.path.join(td, f"{key}.json")
            with open(fn, "w", encoding="utf-8") as f:
                json.dump(cases_file(cases, "проверка"), f, ensure_ascii=False)
            out[key] = preflight_batch(fn, pl["n_parts"], mesh)
    return out


def jobs_v2(pl):
    """задания раннера: одна задача на часть; пакет 3 — второй командой в части со своими случаями"""
    n = pl["n_parts"]
    jobs = []
    for p in pl["parts"]:
        c1 = (f"mkdir -p \"$GTU_OUT/fine\"; python3 -u {S}/shell_ccx.py --batch {S}/{os.path.basename(CASES_V2)} --part {p['part']} "
              f"--n-parts {n} --workers {WORKERS} --threads {THREADS} --mesh fine --out \"$GTU_OUT/fine\"; r1=$?")
        cmd = c1
        if p["conv"]:
            cmd += (f"; mkdir -p \"$GTU_OUT/mesh{CONV_NZ}\"; python3 -u {S}/shell_ccx.py --batch {S}/{os.path.basename(CASES_V2_MESH)} "
                    f"--part {p['part']} --n-parts {n} --workers 1 --threads {CONV_THREADS} --mesh {pl['conv_mesh']} "
                    f"--out \"$GTU_OUT/mesh{CONV_NZ}\"; r2=$?; [ $r1 -ne 0 ] && exit $r1; exit $r2")
        else:
            cmd += "; exit $r1"
        jobs.append(dict(name=f"evo-shell-ccx2-p{p['part']:02d}", max_min=p["max_min"], container=CONTAINER,
                         container_setup=list(CONTAINER_SETUP), command=cmd))
    e = pl["estimate"]
    return {"_comment": "Пакеты проверки CalculiX v2 семейства routes/gtu/evo/shell (план исправлений 03.12.2026, разд. 5; решения "
                        "владельца 03.12.2026: полосы ±15 %, схема опор rear_lat по умолчанию). Раннер берёт только defaults и jobs. "
                        "Случаи — verify_ccx_v2.json (пакеты 1–2) и verify_ccx_v2_mesh.json (пакет 3). Перед прогоном закоммитить "
                        "routes/gtu/evo в ветку прогона. Сгенерировано make_jobs_evo_shell.py --write; правки — в нём.",
            "defaults": {"instance_type": "c7a.16xlarge", "fallback_types": ["c7i.16xlarge"], "image": "al2023", "disk_gb": 80},
            "jobs": jobs,
            "packs": {"1": f"{pl['counts'][1]} = 48 системных случаев verify_elites.json × 3 схемы опор {list(SCHEMES)}; картридж — "
                           f"прежняя конструкция (legacy); статика k_x, k_y; подписи мод по энергии; балки по наборам",
                      "2": f"{pl['counts'][2]} = 24 случая картриджа × 3 схемы, cartridge sleeve",
                      "3": (f"{pl['counts'][3]}: {[c['tag'] for c in pl['conv']]} на сетке {CONV_NZ} × {CONV_NT} ({pl['conv_mesh']}), "
                            f"пары на сетке fine — {[c['pair'] for c in pl['conv']]}") if pl["conv_mesh"] else
                           f"НЕ ЗАПИСАН: в shell_ccx.MESH нет сетки {CONV_NZ} × {CONV_NT}"},
            "partition": {"n_parts": n, "rule": "случай k пакетов 1–2 → часть k mod N; случай j пакета 3 → часть j mod N (одно разбиение)"},
            "estimate": dict(e, basis="нижняя — медиана прошлого пакета на случай (12 мод, без статики); с поправкой — время ∝ числу "
                                      "мод первого запуска (допущение); сетка 180 × 360 — × (2,25)^1,5 (допущение); 6 процессов на "
                                      "машину; сторож max_min — запас × оценка с поправкой + установка; цена — допущение",
                             cases_total=pl["cases_total"])}


def cases_file(cases, comment):
    return {"_comment": comment, "cases": cases}


def write_v2(pl):
    if pl["conv_blocked"] and os.path.exists(CASES_V2_MESH):
        raise PlanError(f"сетки {CONV_NZ} × {CONV_NT} в shell_ccx.MESH нет, а {os.path.basename(CASES_V2_MESH)} лежит — "
                        f"удалите его или добавьте сетку (иначе файлы разойдутся)")
    out = []
    with open(CASES_V2, "w", encoding="utf-8") as f:
        json.dump(cases_file(pl["fine"], "пакеты 1–2 проверки CalculiX v2 (shell_ccx.py --batch, сетка fine); сгенерировано "
                                         "make_jobs_evo_shell.py --write из verify_elites.json; правки — в генераторе"), f, ensure_ascii=False)
    out.append(CASES_V2)
    if not pl["conv_blocked"]:
        with open(CASES_V2_MESH, "w", encoding="utf-8") as f:
            json.dump(cases_file(pl["conv"], f"пакет 3 проверки CalculiX v2: сходимость сетки {CONV_NZ} × {CONV_NT}; сгенерировано "
                                             f"make_jobs_evo_shell.py --write"), f, ensure_ascii=False)
        out.append(CASES_V2_MESH)
    with open(JOBS_V2, "w", encoding="utf-8") as f:
        json.dump(jobs_v2(pl), f, ensure_ascii=False, indent=1)
    out.append(JOBS_V2)
    return out


def plan_lines(pl):
    e = pl["estimate"]
    med, nmed = past_median_s()
    L = [f"[план] пакеты проверки CalculiX v2 — без AWS, файлы не пишутся (запись: --write)",
         f"[пакет 1] {pl['counts'][1]} случаев = 48 системных случаев verify_elites.json × {len(SCHEMES)} схемы {list(SCHEMES)}; "
         f"картридж legacy; первый запуск {N_MODES_P1} мод",
         f"[пакет 2] {pl['counts'][2]} случаев = 24 картриджа × {len(SCHEMES)} схемы, cartridge sleeve; первый запуск {N_MODES_SLEEVE} мод",
         (f"[пакет 3] {pl['counts'][3]} случая на сетке {CONV_NZ} × {CONV_NT} ({pl['conv_mesh']}): {[c['tag'] for c in pl['conv']]}"
          if not pl["conv_blocked"] else
          f"[пакет 3] ЗАБЛОКИРОВАН: в shell_ccx.MESH нет сетки nz = {CONV_NZ}, nt = {CONV_NT} — нужна запись вида "
          f"MESH['xfine'] = dict(nz={CONV_NZ}, nt={CONV_NT}, sub=2) в shell_ccx.py; без неё пакет 3 не пишется"),
         f"[всего] {pl['cases_total']} случаев; частей {pl['n_parts']} (одно разбиение: случай k → часть k mod N); "
         f"{WORKERS} процессов × {THREADS} потоков на машину"]
    for p in pl["parts"]:
        L.append(f"  часть {p['part']:2d}: случаев {p['cases']} (пакет 1 — {p['pack1']}, пакет 2 — {p['pack2']})"
                 + (f", пакет 3 — {p['conv']}" if p["conv"] else "")
                 + f"; счёт {p['compute_min_low']}–{p['compute_min_scaled']} мин; сторож {p['max_min']} мин"
                 + (" (НЕ ХВАТАЕТ: предел раннера)" if p["watchdog_short"] else ""))
    L += [f"[оценка] база {e['t_case_s']:.0f} с на случай (медиана прошлого пакета, 12 мод, без статики)"
          + (f"; сверка по файлам {os.path.relpath(PAST_RUN, HERE)}: медиана {med:.1f} с по {nmed} случаям" if med else ""),
          f"[оценка] нижняя: {e['machine_h_low']} машино-ч ≈ {e['usd_low']} долл. (чистый счёт {e['compute_machine_h_low']} машино-ч, "
          f"установка {SETUP_MIN:.0f} мин на машину)",
          f"[оценка] с поправкой на число мод (время ∝ мод первого запуска / {MODES_PAST} — допущение): {e['machine_h_scaled']} машино-ч ≈ "
          f"{e['usd_scaled']} долл.; сетка 180 × 360 — × {e['mesh_factor']} (допущение)",
          f"[оценка] c7a.16xlarge спот {PRICE_H} долл./ч (допущение); сторож — до {e['max_min_max']} мин; предохранитель бюджета 2000 долл.",
          f"[внимание] {PAST_V2_RUN}",
          "[дальше] --write → закоммитить routes/gtu/evo → runner.py plan jobs_evo_shell_ccx_v2.json --assume-price 1.43 → "
          "живой запуск только с --live --branch <ветка>"]
    for key, r in (pl.get("preflight") or {}).items():
        L.append(f"[проверка {key}] shell_ccx.run_batch без ccx: " + (f"ок, прочитано {r['read']} из {r['cases']}, каждый случай в одной части"
                 if r["ok"] else f"ОТКАЗ — {r['error'] or 'случаи прочитаны не по одному разу'}; живой запуск запрещён"))
    return L


# =========================================================================== прежний режим: острова
def verify_cases(merged, nsga, top=12, novel=6):
    import numpy as np
    import shell_evo as SE
    import shell_model as SM
    cases = []
    for tag, variant in (("o", "оболочка"), ("k", "картридж")):
        if tag not in merged:
            continue
        m = json.load(open(merged[tag], encoding="utf-8"))
        ctx = SE.effect_ctx(m, variant)
        fe = [e for e in m["archive"]["elites"] if e["objs"].get("CV", 1) == 0]
        fe.sort(key=lambda e: (-e["fitness"], e["uid"]))
        chosen = {e["uid"]: e for e in fe[:top]}
        nov = sorted(fe, key=lambda e: -float(SE.novelty(np.array(e["meta"]["feats"]), ctx)[0][0]))
        for e in nov:
            if len(chosen) >= top + novel:
                break
            chosen.setdefault(e["uid"], e)
        for uid, e in chosen.items():
            cases.append(dict(kind="elite", uid=uid, variant=variant, genome=e["genome"], fitness=e["fitness"], cell=e["cell"]))
        if tag in nsga:
            fr = json.load(open(nsga[tag], encoding="utf-8"))["front"]
            for j, name in ((0, "наименьшая масса"), (1, "наименьший N_eff"), (4, "наибольшая новизна")):
                if fr:
                    r = min(fr, key=lambda r: r["F"][j])
                    cases.append(dict(kind="elite", uid=f"nsga-{tag}-{j}", variant=variant, genome=r["genome"], note=name))
        for k in SM.REF_KINDS:
            cases.append(dict(kind="reference", uid=f"ref-{tag}-{k}", variant=variant, reference=k))
    cases.append(dict(kind="canonical", uid="canonical", role="element_check"))
    for k, c in enumerate(cases):
        c["tag"] = f"c{k:03d}"
    return cases


def islands_jobs(allow_uncalibrated=False):
    """задания островов; allow_uncalibrated — run-part с --allow-uncalibrated (без него run-part на машине откажет, пока частоты
    не откалиброваны по ccx — ревью 04.12.2026)"""
    jobs = []
    extra = " --allow-uncalibrated" if allow_uncalibrated else ""
    for v in ("shell", "cartridge"):
        for part in range(N_PARTS_ISL):
            jobs.append(dict(name=f"evo-shell-{v}-p{part:02d}", max_min=45, python="3.13", pip=PIP,
                             command=f"python -u {S}/shell_evo.py run-part --variant {v} --n-islands {N_ISL} --n-parts {N_PARTS_ISL} "
                                     f"--part {part} --evals {EVALS} --workers \"$NPROC\" --out \"$GTU_OUT\"{extra}"))
    return {"_comment": "Острова MAP-Elites семейства routes/gtu/evo/shell (README семейства, раздел «AWS»). Раннер берёт только "
                        "defaults и jobs. Перед прогоном закоммитить routes/gtu/evo. Сгенерировано make_jobs_evo_shell.py --islands; "
                        "правки — в нём. Рабочие прогоны — только после калибровки частот по ccx (shell_model.freq_unc_info).",
            "defaults": {"instance_type": "c7a.16xlarge", "fallback_types": ["c7i.16xlarge"], "image": "al2023", "disk_gb": 40},
            "jobs": jobs,
            "estimate": {"islands": f"{2 * N_ISL} островов × {EVALS} оценок = {2 * N_ISL * EVALS / 1e6:.1f} млн оценок",
                         "islands_basis": "6–10 мс на оценку (мини-прогон, 4 занятых ядра); 64 острова на машину — ≈ 3–5 мин счёта + "
                                          "установка ≈ 5 мин (оценка)"}}


def freq_calibrated():
    import shell_model as SM
    return SM.freq_unc_info()


def cmd_islands(a):
    info = freq_calibrated()
    print(f"[острова] критерий частот: {info['status']}")
    if a.write and not info["calibrated"] and not a.allow_uncalibrated:
        raise PlanError("частоты быстрой модели не откалиброваны по ccx (shell_model.FREQ_UNC_SOURCE пуст): задания островов не "
                        "пишутся — сначала пакеты ccx v2 и калибровка (план 03.12.2026, разд. 4); сравнение — --allow-uncalibrated")
    if not a.write:
        print(f"[острова] план: {2 * N_PARTS_ISL} задач, {2 * N_ISL} островов × {EVALS} оценок; запись — --write")
        return []
    out = []
    if a.merged_o or a.merged_k:
        merged = {k: v for k, v in (("o", a.merged_o), ("k", a.merged_k)) if v}
        nsga = {k: v for k, v in (("o", a.nsga_o), ("k", a.nsga_k)) if v}
        cases = verify_cases(merged, nsga)
        with open(VER, "w", encoding="utf-8") as f:
            json.dump(dict(_comment="элиты для проверки в CalculiX (shell_ccx.py --batch); сгенерировано make_jobs_evo_shell.py",
                           cases=cases), f, ensure_ascii=False)
        print("->", VER, len(cases), "случаев")
        out.append(VER)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(islands_jobs(allow_uncalibrated=bool(a.allow_uncalibrated and not info["calibrated"])), f, ensure_ascii=False,
                  indent=1)
    print("->", OUT)
    out.append(OUT)
    return out


# =========================================================================== живой запуск
# код, который машины пакета берут из git: shell_ccx импортирует shell_model и shell_geom (routes/gtu/evo/shell), core
# (routes/gtu/evo/core), make_model, parts_model, service_model (routes/gtu/funnel) и читает materials.json и точку
# frame3 (ревью 04.12.2026: прежде проверялась только папка семейства)
LIVE_CODE = ["routes/gtu/evo", "routes/gtu/funnel", "routes/gtu/platform/fea/materials.json",
             "routes/gtu/frame3/frame3_point_results.json"]


def git_dirty(paths):
    """файлы с незакоммиченными правками (машины клонируют ветку из git, а не рабочую папку)"""
    r = subprocess.run(["git", "status", "--porcelain", "--", *paths], cwd=REPO, capture_output=True, text=True, check=True)
    return [ln[3:] for ln in r.stdout.splitlines() if ln.strip()]


def cmd_live(a, pl):
    if not a.branch:
        raise PlanError("--live: нужна --branch (ветка прогона, в которой закоммичены код и файлы заданий)")
    bad = {k: r["error"] or "случаи прочитаны не по одному разу" for k, r in (pl.get("preflight") or {}).items() if not r["ok"]}
    if bad or not pl.get("preflight"):
        raise PlanError(f"--live: сухая проверка пакета не пройдена {bad} — shell_ccx.run_batch не прочтёт случаи")
    need = [JOBS_V2, CASES_V2] + ([] if pl["conv_blocked"] else [CASES_V2_MESH])
    miss = [p for p in need if not os.path.exists(p)]
    if miss:
        raise PlanError(f"--live: нет файлов {miss} — сначала --write и коммит")
    with open(JOBS_V2, encoding="utf-8") as f:
        on_disk = json.load(f)
    if on_disk["jobs"] != jobs_v2(pl)["jobs"]:
        raise PlanError("--live: jobs_evo_shell_ccx_v2.json не совпадает с планом (другое --n-parts или код) — перезапишите --write")
    dirty = git_dirty([os.path.relpath(p, REPO) for p in need] + [S] + LIVE_CODE)
    if dirty:
        raise PlanError(f"--live: незакоммиченные правки {dirty[:6]} — машины возьмут код из git")
    cmd = [sys.executable, RUNNER, "run", JOBS_V2, "--live", "--branch", a.branch]
    print("[живой запуск]", " ".join(cmd), flush=True)
    return subprocess.run(cmd, cwd=REPO).returncode


# =========================================================================== вход
def main(argv=None):
    ap = argparse.ArgumentParser(description="задания AWS семейства evo/shell; по умолчанию — только план, без AWS и без записи")
    ap.add_argument("--plan", action="store_true", help="только план (по умолчанию)")
    ap.add_argument("--write", action="store_true", help="записать файлы случаев и заданий")
    ap.add_argument("--live", action="store_true", help="живой запуск через runner.py run --live (расходы!)")
    ap.add_argument("--branch", help="ветка прогона (для --live)")
    ap.add_argument("--n-parts", type=int, default=N_PARTS_DEFAULT, help=f"число частей (не меньше {N_PARTS_MIN})")
    ap.add_argument("--islands", action="store_true", help="прежний режим: острова MAP-Elites и verify_elites.json")
    ap.add_argument("--allow-uncalibrated", action="store_true", help="--islands: писать задания и без калибровки частот (сравнение)")
    ap.add_argument("--merged-o"); ap.add_argument("--merged-k"); ap.add_argument("--nsga-o"); ap.add_argument("--nsga-k")
    a = ap.parse_args(argv)
    try:
        given = [f"--{k.replace('_', '-')}" for k in ("merged_o", "merged_k", "nsga_o", "nsga_k") if getattr(a, k)]
        if given and not a.islands:
            # ревью 04.12.2026: прежде молча пропускались, и план v2 строился без элит, которые пользователь передал
            raise PlanError(f"{', '.join(given)} — только с --islands (список элит verify_elites.json)")
        if a.islands and (a.nsga_o and not a.merged_o or a.nsga_k and not a.merged_k):
            raise PlanError("--nsga-o/--nsga-k — только вместе с --merged-o/--merged-k своего варианта")
        if a.allow_uncalibrated and not a.islands:
            raise PlanError("--allow-uncalibrated — только с --islands (пакеты ccx v2 калибровки не требуют)")
        if a.islands:
            if a.live:
                raise PlanError("--islands --live не поддерживается: острова ставятся runner.py вручную после калибровки")
            cmd_islands(a)
            return 0
        pl = plan(a.n_parts)
        pl["preflight"] = preflight_plan(pl)
        for ln in plan_lines(pl):
            print(ln)
        if a.write or a.live:
            if a.write:
                for p in write_v2(pl):
                    print("->", os.path.relpath(p, REPO))
            if a.live:
                return cmd_live(a, pl)
        return 0
    except PlanError as ex:
        print(f"[отказ] {ex}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
