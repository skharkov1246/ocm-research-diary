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
  python3 make_jobs_evo_shell.py --complete-from aws/ccx2_20261204T041537Z-941b [DIR …] [--n-parts N] [--write]
        досчёт пакета v2 (решение владельца 04.12.2026): недосчитанные случаи verify_ccx_v2.json — в прежней постановке
        (hot_fit: false у каждого), план, сухая проверка чтения и слияния; --write → verify_ccx_v2_complete.json и
        jobs_evo_shell_ccx_v2_complete.json; --live --branch B [--regions R] — runner.py run по ним (расходы!; файлы на
        диске = план, git чист, HEAD запушен в origin/B; --regions — раннеру, как у 941b). Раздел «Досчёт» ниже.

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
их в колонку «запертый рост». Те же файлы, прогнанные кодом после решения, дали бы рабочую постановку у rear_lat и both_x —
пакет стал бы смешанным. Решение владельца 04.12.2026: оставшиеся случаи досчитать в прежней постановке (hot_fit: false у
каждого случая досчёта), пакет остаётся однородным — режим --complete-from (раздел «Досчёт»).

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

Досчёт (--complete-from, решение владельца 04.12.2026). Собранные — ccx_result.json под папками без ошибки (нет error,
ccx.rc = 0, частоты есть); метка — имя папки случая. Недосчитанные — случаи verify_ccx_v2.json без собранного результата,
в порядке файла, каждому hot_fit: false (прежняя постановка: у rear_lat и both_x — запертый рост, как у 125 собранных); у
папки 941b сверка — ровно 91 случай, по схемам rear_lat 32, determinate 28, both_x 31 (иначе отказ). Разбиение одно:
случай k файла досчёта → часть k mod N (так же делит shell_ccx.run_batch); N — вход --n-parts, не меньше 10, по умолчанию
наименьшее, при котором часть идёт одной волной (≤ WORKERS случаев). Время части: волны × наибольшее ccx.seconds собранных
той схемы (по схемам частей — наибольшее) + подготовка (SETUP_MIN) + запас раннера на выгрузку (UPLOAD_RESERVE_MIN: срок
команды runner.py — max_min − 8 мин). Сторож: наибольшее из запаса DONE_MARGIN × это время и предела случая —
волны × (CCX_ATTEMPTS × CCX_TIMEOUT_S + CASE_RESERVE_S), + подготовка и запас; не больше 720 мин. Предел случая — по коду,
а не по выборке: shell_ccx.run делает не больше двух попыток ccx (cover_retry=1), каждую обрывает на 7200 с
(subprocess.run timeout; _one пишет ошибку, случай кончается сам, а не зависает); вне ccx — сборка модели и входа (у
собранных до 2 с: ccx.seconds − сумма попыток) и разбор .dat/.frd после ccx (в ccx.seconds не входит; по хронологии 941b —
post_bound_941b — в среднем не больше минуты, иначе собранные не успели бы до срока команды) — запас CASE_RESERVE_S = 10 мин
(оценка). При волнах > 1 предел верен и для пула: случай k начинается не позже, чем через предел после случая k − WORKERS.
Прежний предел (наибольшая первая попытка собранных + 7200 с; ревью 04.12.2026) брал первую попытку из той же выборки
выживших и не считал повтор и разбор. Предел нужен из-за выживших в выборке: по хронологии частей 941b (пул по порядку,
6 процессов; timeline_941b, survivors, вывод плана) часть недосчитанных картриджей шла дольше медианы собранных своей группы
и до наибольшего собранного (около 63 мин) и не кончилась — время самых долгих выборкой не ограничено.
Смета: ожидаемо — волны × наибольшая медиана ccx.seconds по группам (схема, пакет, вариант) случаев части + подготовка
(медиана собранных занижена теми же выжившими — нижняя оценка); по наибольшему собранному — время части выше; верхняя
граница — сумма сторожей. Сухие проверки: shell_ccx.run_batch без ccx читает каждый случай досчёта ровно в одной части и
видит hot_fit false; слияние shell_report (собранные + фиктивные FIXTURE-результаты досчёта — копии собранного случая той
же схемы, пакета и варианта) даёт одну сводку на все случаи verify_ccx_v2.json без ошибок, по три схемы — одна постановка.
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
               "оценка генератора занижена; оставшиеся случаи досчитываются режимом --complete-from (решение владельца "
               "04.12.2026: прежняя постановка, hot_fit: false), сторож — по собранному времени и пределу ccx")

# ---- досчёт пакета v2 (решение владельца 04.12.2026: оставшиеся случаи 941b — в прежней постановке, пакет однородный)
RUN_941B = os.path.join(HERE, "aws", "ccx2_20261204T041537Z-941b")   # собранные 125 случаев (коммит cacb001)
JOBS_DONE = os.path.join(HERE, "jobs_evo_shell_ccx_v2_complete.json")
CASES_DONE = os.path.join(HERE, "verify_ccx_v2_complete.json")
DONE_EXPECT_941B = {"total": 91, "rear_lat": 32, "determinate": 28, "both_x": 31}   # 216 − 125 собранных (cacb001)
DONE_JOB_PREFIX = "evo-shell-ccx2-rest"
DONE_MARGIN = 1.5            # запас сторожа к времени части по наибольшему собранному
UPLOAD_RESERVE_MIN = 8       # runner.py build_userdata(upload_reserve_min=8): срок команды = max_min − 8 мин
CCX_TIMEOUT_S = 7200         # shell_ccx.run: subprocess.run([ccx, …], timeout=7200) — предел одной попытки ccx
CCX_ATTEMPTS = 2             # shell_ccx.run: cover_retry=1 — первая попытка и не больше одного повтора
CASE_RESERVE_S = 600         # случай вне ccx: сборка и вход (у собранных до 2 с), разбор после ccx (по хронологии 941b ≲ 1 мин)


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
    return dict(tag=job["tag"], mounts=job["mounts"], cartridge=job.get("cartridge"), mesh=job["mesh"], n_modes=job.get("n_modes"),
                hot_fit=job.get("hot_fit"))


def _no_ccx(*_a, **_k):
    raise PlanError("сухая проверка вызвала расчёт ccx — так быть не должно")


def preflight_batch(path, n_parts, mesh="fine"):
    """каждая часть — через shell_ccx.run_batch с подменой расчёта случая (_one) и пула процессов (по одному, без fork);
    итог: ok, сколько случаев прочитано, каждый ли ровно в одной части, или текст ошибки; hot_fit — какие значения ключа
    hot_fit дошли до _one (None — ключа нет: у shell_ccx это HOT_FIT_DEFAULT), parts — метки по частям"""
    import multiprocessing
    import shell_ccx as SC
    with open(path, encoding="utf-8") as f:
        want = [c.get("tag") or f"c{k:03d}" for k, c in enumerate(json.load(f)["cases"])]
    got, err, hot, by_part = [], None, {}, []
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
                    rs = SC.run_batch(path, part, n_parts, 1, mesh, 1, td, **opts)
                    by_part.append([r["tag"] for r in rs])
                    got += by_part[-1]
                    for r in rs:
                        hot[str(r.get("hot_fit"))] = hot.get(str(r.get("hot_fit")), 0) + 1
        except Exception as ex:  # noqa: BLE001 — любой отказ читателя пакета — в итог проверки
            err = f"{type(ex).__name__}: {ex}"[:400]
        finally:
            SC._one, SC.run = old_one, old_run
            multiprocessing.get_context = old_ctx
    once = sorted(got) == sorted(want)
    return dict(ok=bool(err is None and once), read=len(got), cases=len(want), each_once=once, error=err, mesh=mesh,
                hot_fit=hot, parts=by_part)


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


# =========================================================================== досчёт пакета v2 (--complete-from)
def _ccx_ok(res):
    """результат без ошибки: нет error у случая и у ccx, ccx.rc = 0, частоты есть"""
    c = res.get("ccx") or {}
    return not res.get("error") and not c.get("error") and c.get("rc") == 0 and bool(c.get("freq_Hz"))


def _grp(c):
    """группа времени случая: схема опор, пакет, вариант (у картриджа пакета 1 — прежняя конструкция, пакета 2 — обечайка)"""
    return (c["mounts"], c["pack"], c["variant"])


def load_results(dirs):
    """собранные: метка (имя папки случая) → (результат, файл) по ccx_result.json под папками; с ошибкой — {метка: файл}
    (если годного результата той же метки нет); годный результат одной метки в двух местах — отказ (сводка посчитала бы
    случай дважды)"""
    ok, bad = {}, {}
    for d in dirs:
        if not os.path.isdir(d):
            raise PlanError(f"--complete-from: нет папки {d}")
        for fn in sorted(glob.glob(os.path.join(d, "**", "ccx_result.json"), recursive=True)):
            tag = os.path.basename(os.path.dirname(fn))
            with open(fn, encoding="utf-8") as f:
                r = json.load(f)
            if not _ccx_ok(r):
                bad.setdefault(tag, fn)
            elif tag in ok:
                raise PlanError(f"случай {tag} собран дважды: {ok[tag][1]} и {fn} — сводка посчитала бы его два раза")
            else:
                ok[tag] = (r, fn)
    return ok, {t: f for t, f in bad.items() if t not in ok}


def expected_growth(mounts):
    """постановка шага 1 прежнего счёта (hot_fit false): связи THERMAL_LOCK схемы держат рост — locked; их нет — free"""
    import shell_ccx as SC
    return "locked" if any(SC.THERMAL_LOCK.get(mounts, {}).values()) else "free"


def undone(dirs, src=None):
    """(недосчитанные случаи verify_ccx_v2.json в порядке файла, у каждого hot_fit: false; собранные {метка: (результат,
    файл)}; с ошибкой {метка: файл}; все случаи v2). Отказ — если собранное не из файла случаев, uid или схема не те, или
    постановка собранного не прежняя (пакет стал бы смешанным)"""
    import shell_report as SR
    cases = load_source(CASES_V2) if src is None else src
    byt = {c["tag"]: c for c in cases}
    ok, bad = load_results(dirs)
    alien = sorted(t for t in ok if t not in byt)
    if alien:
        raise PlanError(f"собранные случаи не из {os.path.basename(CASES_V2)}: {alien[:6]} (всего {len(alien)})")
    wrong = sorted(t for t, (r, _) in ok.items()
                   if r.get("uid") != byt[t].get("uid") or (r.get("ccx") or {}).get("mounts") != byt[t]["mounts"])
    if wrong:
        raise PlanError(f"у собранных uid или схема опор не совпадают со списком случаев: {wrong[:6]} (всего {len(wrong)})")
    mixed = sorted(t for t, (r, _) in ok.items() if SR.growth(r["ccx"]) != expected_growth(byt[t]["mounts"]))
    if mixed:
        raise PlanError(f"постановка шага 1 собранных не прежняя (hot_fit false): {mixed[:6]} (всего {len(mixed)}) — пакет "
                        f"смешанный, досчёт в прежней постановке его не выровняет")
    left = [dict(c, hot_fit=False) for c in cases if c["tag"] not in ok]
    return left, ok, {t: f for t, f in bad.items() if t in byt}, cases


def done_seconds(ok, byt):
    """время собранных: ccx.seconds по схеме и по группе (схема, пакет, вариант); первая попытка ccx — по пакету; случай вне
    попыток ccx (сборка модели и входа: ccx.seconds − сумма попыток) — список"""
    sch, grp, first, prep = {}, {}, {}, []
    for t, (r, _) in ok.items():
        c, x = byt[t], r["ccx"]
        s = float(x["seconds"])
        sch.setdefault(c["mounts"], []).append(s)
        grp.setdefault(_grp(c), []).append(s)
        att = x.get("ccx_attempts") or []
        if att and att[0].get("seconds") is not None:
            first.setdefault(c["pack"], []).append(float(att[0]["seconds"]))
        if att and all(a.get("seconds") is not None for a in att):
            prep.append(s - sum(float(a["seconds"]) for a in att))
    return sch, grp, first, prep


def timeline_941b(ok_s, cases, n_parts_past, workers=WORKERS):
    """хронология частей прошлого прогона: пул из workers процессов берёт случаи части по порядку (shell_ccx.run_batch,
    chunksize 1); у собранного — его ccx.seconds; у несобранного, начатого до снятия, «шёл не меньше» = наибольший конец
    собранного в той же части − начало. Оценка: разбор после ccx в ccx.seconds не входит (минуты на цепочку случаев).
    → {метка: (начало, шёл не меньше), с}"""
    started, ends = _pool_order(ok_s, cases, n_parts_past, workers)
    return {t: (round(s, 1), round(max(0.0, ends[p] - s), 1)) for t, (s, p) in started.items()}


def _pool_order(ok_s, cases, n_parts_past, workers, extra=0.0):
    """пул из workers процессов берёт случаи части по порядку (chunksize 1): собранный занимает процесс на ccx.seconds +
    extra, несобранный — до снятия части → ({метка несобранного начатого: (начало, часть)}, [наибольший конец собранного по
    частям], с)"""
    started, ends = {}, []
    for p in range(n_parts_past):
        free, w = [0.0] * workers, 0.0
        for t in (c["tag"] for k, c in enumerate(cases) if k % n_parts_past == p):
            s = min(free)
            if s == math.inf:
                break
            i = free.index(s)
            free[i] = s + ok_s[t] + extra if t in ok_s else math.inf
            if t in ok_s:
                w = max(w, free[i])
            else:
                started[t] = (s, p)
        ends.append(w)
    return started, ends


def post_bound_941b(ok_s, cases, n_parts_past, deadline_s, workers=WORKERS):
    """оценка сверху средней длительности случая вне ccx.seconds (разбор .dat/.frd после ccx, запись результата): наибольшая
    добавка к каждому собранному, при которой собранные всех частей прошлого прогона кончаются до срока команды deadline_s
    (пул по порядку; срок — от начала скрипта машины, команда начинается позже, поэтому оценка с запасом), с; None — собранные
    не укладываются в срок и без добавки (хронология не та)"""
    def fits(x):
        return max(_pool_order(ok_s, cases, n_parts_past, workers, x)[1], default=0.0) <= deadline_s
    if not fits(0.0):
        return None
    lo, hi = 0.0, float(deadline_s)
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if fits(mid) else (lo, mid)
    return math.floor(lo * 10.0) / 10.0


def _past_n_parts():
    """число частей прогона 941b — из jobs_evo_shell_ccx_v2.json (partition.n_parts), иначе умолчание пакета v2"""
    try:
        with open(JOBS_V2, encoding="utf-8") as f:
            return int(json.load(f)["partition"]["n_parts"])
    except (OSError, KeyError, ValueError, TypeError):
        return N_PARTS_DEFAULT


def _past_max_min():
    """сторож частей прогона 941b — наибольший max_min задач jobs_evo_shell_ccx_v2.json (88 мин), иначе None"""
    try:
        with open(JOBS_V2, encoding="utf-8") as f:
            return max(int(j["max_min"]) for j in json.load(f)["jobs"])
    except (OSError, KeyError, ValueError, TypeError):
        return None


def plan_complete(dirs, n_parts=None, src=None):
    """план досчёта: недосчитанные случаи, разбиение, время частей, сторож, смета (без AWS и без записи)"""
    dirs = [os.path.abspath(d) for d in dirs]
    left, ok, bad, cases = undone(dirs, src)
    byt = {c["tag"]: c for c in cases}
    counts = dict(total=len(left), **{s: sum(c["mounts"] == s for c in left) for s in SCHEMES})
    is_941b = dirs == [os.path.abspath(RUN_941B)]
    if is_941b and counts != DONE_EXPECT_941B:
        raise PlanError(f"недосчитанных по 941b {counts}, ожидалось {DONE_EXPECT_941B} (216 − 125 собранных, cacb001)")
    sch, grp, first, prep = done_seconds(ok, byt)
    base = dict(dirs=dirs, left=left, ok=ok, bad=bad, cases=cases, counts=counts, is_941b=is_941b,
                packs={k: sum(c["pack"] == k for c in left) for k in (1, 2)},
                variants={v: sum(c["variant"] == v for c in left) for v in sorted({c["variant"] for c in left})},
                t_max_s={s: max(v) for s, v in sch.items()}, t_med_s={s: statistics.median(v) for s, v in sch.items()},
                grp_s={g: (statistics.median(v), max(v), len(v)) for g, v in grp.items()},
                first_max_s={k: max(v) for k, v in first.items()}, prep_max_s=(round(max(prep), 1) if prep else None),
                post_bound_s=None)
    if os.path.abspath(RUN_941B) in dirs:
        ok_s = {t: float(r["ccx"]["seconds"]) for t, (r, fn) in ok.items()
                if os.path.abspath(fn).startswith(os.path.abspath(RUN_941B) + os.sep)}
        base["timeline"] = timeline_941b(ok_s, cases, _past_n_parts())
        mm = _past_max_min()
        if mm:
            base["post_bound_s"] = post_bound_941b(ok_s, cases, _past_n_parts(), (mm - UPLOAD_RESERVE_MIN) * 60.0)
    outside = (base["prep_max_s"] or 0.0) + (base["post_bound_s"] or 0.0)
    if outside > CASE_RESERVE_S:
        raise PlanError(f"случай вне ccx у собранных до {outside:.0f} с (сборка + разбор по хронологии) > запаса предела случая "
                        f"CASE_RESERVE_S = {CASE_RESERVE_S} с — поднять запас")
    if not left:
        return dict(base, n_parts=0, parts=[], estimate={})
    n_parts = max(N_PARTS_MIN, math.ceil(len(left) / WORKERS)) if n_parts is None else n_parts
    if isinstance(n_parts, bool) or not isinstance(n_parts, int) or n_parts < N_PARTS_MIN:
        raise PlanError(f"число частей {n_parts!r}: нужно целое не меньше {N_PARTS_MIN} (правило дробления прогона)")
    if n_parts > len(left):
        raise PlanError(f"частей {n_parts} больше, чем случаев досчёта ({len(left)}): пустые части")
    miss = sorted({c["mounts"] for c in left} - set(base["t_max_s"]))
    if miss:
        raise PlanError(f"у схем {miss} нет ни одного собранного случая — время досчёта не из чего взять")
    t_max, t_med, f_max = base["t_max_s"], base["t_med_s"], base["first_max_s"]
    t_case = CCX_ATTEMPTS * CCX_TIMEOUT_S + CASE_RESERVE_S      # предел случая по коду shell_ccx.run, не по выборке
    over = SETUP_MIN + UPLOAD_RESERVE_MIN
    parts = []
    for p, idx in enumerate(partition(len(left), n_parts)):
        pc = [left[k] for k in idx]
        waves = math.ceil(len(pc) / WORKERS)
        t_need = waves * max(t_max[c["mounts"]] for c in pc)                       # волны × наибольшее собранное схемы
        t_hard = waves * t_case                                                     # каждый случай кончается сам
        t_exp = waves * max((base["grp_s"].get(_grp(c)) or (t_med[c["mounts"]],))[0] for c in pc)
        wd = math.ceil(max(DONE_MARGIN * t_need, t_hard) / 60.0 + over)
        if wd > MAX_MIN_RUNNER:
            raise PlanError(f"часть {p}: сторож {wd} мин > {MAX_MIN_RUNNER} (предел раннера) — больше частей (--n-parts)")
        parts.append(dict(part=p, cases=len(pc), tags=[c["tag"] for c in pc], waves=waves,
                          schemes={s: sum(c["mounts"] == s for c in pc) for s in SCHEMES},
                          pack1=sum(c["pack"] == 1 for c in pc), pack2=sum(c["pack"] == 2 for c in pc),
                          expected_min=round(t_exp / 60.0 + SETUP_MIN, 1), at_max_min=round(t_need / 60.0 + SETUP_MIN, 1),
                          need_min=round(t_need / 60.0 + over, 1), hard_min=round(t_hard / 60.0 + over, 1), max_min=wd))
    mh = {k: sum(p[f] for p in parts) / 60.0 for k, f in (("expected", "expected_min"), ("at_max", "at_max_min"),
                                                         ("upper", "max_min"))}
    est = dict(machine_h_expected=round(mh["expected"], 2), usd_expected=round(mh["expected"] * PRICE_H, 2),
               machine_h_at_max=round(mh["at_max"], 2), usd_at_max=round(mh["at_max"] * PRICE_H, 2),
               machine_h_upper=round(mh["upper"], 2), usd_upper=round(mh["upper"] * PRICE_H, 2),
               max_min_max=max(p["max_min"] for p in parts), waves_max=max(p["waves"] for p in parts),
               t_max_s_by_scheme={s: round(v, 1) for s, v in t_max.items()},
               t_median_s_by_scheme={s: round(v, 1) for s, v in t_med.items()},
               first_attempt_max_s_by_pack={str(k): round(v, 1) for k, v in f_max.items()},
               case_limit_s=t_case, case_reserve_s=CASE_RESERVE_S, prep_max_s=base["prep_max_s"],
               post_bound_s=base["post_bound_s"],
               setup_min=SETUP_MIN, upload_reserve_min=UPLOAD_RESERVE_MIN, ccx_timeout_s=CCX_TIMEOUT_S, ccx_attempts=CCX_ATTEMPTS,
               margin=DONE_MARGIN, workers=WORKERS, threads=THREADS, price_usd_h=PRICE_H)
    return dict(base, n_parts=n_parts, parts=parts, estimate=est)


def survivors(pl):
    """несобранные в 941b, начатые до снятия и не кончившиеся: шли дольше медианы своей группы (схема, пакет, вариант) и
    дольше наибольшего собранного своей схемы — {метка: шёл не меньше, с} для каждого; выжившие в выборке занижают
    медиану и наибольшее собранных"""
    byt = {c["tag"]: c for c in pl["cases"]}
    tl = pl.get("timeline") or {}
    over_med = {t: lb for t, (_s, lb) in sorted(tl.items()) if lb > (pl["grp_s"].get(_grp(byt[t])) or (math.inf,))[0]}
    over_max = {t: lb for t, lb in over_med.items() if lb > pl["t_max_s"].get(byt[t]["mounts"], math.inf)}
    return over_med, over_max


def _survivors_brief(pl):
    over_med, over_max = survivors(pl)
    rng = lambda d: [round(min(d.values()) / 60.0, 1), round(max(d.values()) / 60.0, 1)] if d else None  # noqa: E731
    return dict(started=len(pl.get("timeline") or {}), over_group_median=len(over_med), over_median_ran_min=rng(over_med),
                over_scheme_max=len(over_max), over_max_ran_min=rng(over_max), over_scheme_max_tags=list(over_max))


def preflight_complete(pl):
    """сухая проверка файла досчёта (во временной папке): shell_ccx.run_batch без ccx читает каждый случай ровно в одной
    части, части совпадают с планом, у каждого случая до _one доходит hot_fit false (ключ файла, без флага командной строки)"""
    with tempfile.TemporaryDirectory(prefix="ccx_done_") as td:
        fn = os.path.join(td, os.path.basename(CASES_DONE))
        with open(fn, "w", encoding="utf-8") as f:
            json.dump(cases_file(pl["left"], "проверка"), f, ensure_ascii=False)
        r = preflight_batch(fn, pl["n_parts"], "fine")
    r["hot_fit_false"] = r["hot_fit"] == {"False": len(pl["left"])}
    r["parts_match"] = r["parts"] == [p["tags"] for p in pl["parts"]]
    r["ok"] = bool(r["ok"] and r["hot_fit_false"] and r["parts_match"])
    return r


def fixture_result(case, templates):
    """фиктивный результат досчёта для сухой проверки слияния (FIXTURE, не расчёт): копия собранного случая той же схемы,
    пакета и варианта (нет такой — той же схемы) с uid, вариантом, ролью и схемой случая и прежней постановкой"""
    import copy
    import shell_ccx as SC
    tpl = templates.get(_grp(case)) or templates.get(case["mounts"])
    if tpl is None:
        raise PlanError(f"сухое слияние: нет собранного случая схемы {case['mounts']} для фиктивного результата {case['tag']}")
    r = copy.deepcopy(tpl)
    lock = {k: v for k, v in SC.THERMAL_LOCK.get(case["mounts"], {}).items() if v}
    r.update(uid=case["uid"], variant=case["variant"], role=case.get("role") or r.get("role"), mounts=case["mounts"],
             fixture="FIXTURE: фиктивный результат сухой проверки слияния — копия собранного случая, не расчёт")
    r["ccx"].update(mounts=case["mounts"], hot_fit=False, thermal_lock_step1=lock, growth="locked" if lock else "free")
    if "cartridge" in case:
        r["ccx"]["cartridge"] = case["cartridge"]
    return r


def merge_dry_run(pl, case_files=None):
    """сухой прогон слияния: собранные результаты + фиктивные (FIXTURE) результаты досчёта → shell_report.ccx_rows и
    ccx_block со списками случаев по умолчанию (verify_ccx_v2.json; файл досчёта не нужен: метки и формы те же). Итог:
    строк, каждый случай v2 ровно один раз, ошибок, по схемам, постановка по схемам (однородно — одна, прежняя), колонки
    прочности по случаю"""
    import shell_report as SR
    byt = {c["tag"]: c for c in pl["cases"]}
    templates = {}
    for t in sorted(pl["ok"]):
        r, c = pl["ok"][t][0], byt[t]
        templates.setdefault(_grp(c), r)
        templates.setdefault(c["mounts"], r)
    with tempfile.TemporaryDirectory(prefix="ccx_merge_dry_") as td:
        fx = os.path.join(td, "FIXTURE_complete")
        for c in pl["left"]:
            d = os.path.join(fx, "fine", c["tag"])
            os.makedirs(d)
            with open(os.path.join(d, "ccx_result.json"), "w", encoding="utf-8") as f:
                json.dump(fixture_result(c, templates), f, ensure_ascii=False)
        cf = SR.default_case_files() if case_files is None else case_files
        blk = SR.ccx_block(SR.ccx_rows(dirs=list(pl["dirs"]) + ([fx] if pl["left"] else []), case_files=cf))
    tags = [r["tag"] for r in blk["rows"]]
    by_m = {}
    for g in blk["groups"]:
        by_m.setdefault(g["mounts"], {}).setdefault(g["growth"], 0)
        by_m[g["mounts"]][g["growth"]] += g["cases"]
    homo = all(set(by_m.get(m, {})) == {expected_growth(m)} for m in SCHEMES)
    once = sorted(tags) == sorted(byt)
    cols = blk["strength_columns"]["rows"]
    full = sum(1 for t in cols if t.get("working") and t.get("rear_lat_locked") and t.get("both_x_locked"))
    return dict(ok=bool(once and not blk["errors"] and homo), rows=len(tags), cases=len(byt), collected=len(pl["ok"]),
                fixture=len(pl["left"]), each_once=once, errors=len(blk["errors"]), error_tags=[e["tag"] for e in blk["errors"]][:6],
                by_scheme={m: sum(by_m.get(m, {}).values()) for m in SCHEMES}, growth={m: sorted(by_m.get(m, {})) for m in SCHEMES},
                homogeneous=homo, groups=len(blk["groups"]), strength_rows=len(cols), strength_full=full,
                working_source=sorted({str(t.get("working_source")) for t in cols}))


def jobs_complete(pl):
    """задания раннера досчёта: одна задача на часть; команда — как у пакета v2 (сетка fine, 6 процессов × 10 потоков) по
    файлу досчёта; --locked-growth — то же, что ключ hot_fit: false у каждого случая (ключ случая главнее)"""
    n, cf = pl["n_parts"], os.path.basename(CASES_DONE)
    jobs = [dict(name=f"{DONE_JOB_PREFIX}-p{p['part']:02d}", max_min=p["max_min"], container=CONTAINER,
                 container_setup=list(CONTAINER_SETUP),
                 command=(f"mkdir -p \"$GTU_OUT/fine\"; python3 -u {S}/shell_ccx.py --batch {S}/{cf} --part {p['part']} "
                          f"--n-parts {n} --workers {WORKERS} --threads {THREADS} --mesh fine --locked-growth "
                          f"--out \"$GTU_OUT/fine\"; r1=$?; exit $r1"))
            for p in pl["parts"]]
    e, c = pl["estimate"], pl["counts"]
    src = [os.path.relpath(d, HERE) for d in pl["dirs"]]
    return {"_comment": "Досчёт пакета проверки CalculiX v2 семейства routes/gtu/evo/shell после прогона 20261204T041537Z-941b "
                        "(собрано 125 из 216, коммит cacb001). Решение владельца 04.12.2026: оставшиеся случаи — в прежней "
                        "постановке (hot_fit: false у каждого случая, у rear_lat и both_x запертый рост, как у собранных), пакет "
                        "однородный. Раннер берёт только defaults и jobs. Случаи — verify_ccx_v2_complete.json. Перед прогоном "
                        "закоммитить routes/gtu/evo в ветку прогона. Сгенерировано make_jobs_evo_shell.py --complete-from … "
                        "--write; правки — в нём.",
            "defaults": {"instance_type": "c7a.16xlarge", "fallback_types": ["c7i.16xlarge"], "image": "al2023", "disk_gb": 80},
            "jobs": jobs,
            "source": dict(results=src, collected=len(pl["ok"]), with_error=sorted(pl["bad"]), cases_v2=len(pl["cases"]),
                           undone=c, packs={str(k): v for k, v in pl["packs"].items()}, variants=pl["variants"],
                           decision="решение владельца 04.12.2026: досчёт в прежней постановке, hot_fit: false"),
            "partition": {"n_parts": n, "rule": "случай k файла досчёта → часть k mod N (одно разбиение; так делит shell_ccx.run_batch)"},
            "estimate": dict(e, cases_total=c["total"], survivors_941b=_survivors_brief(pl),
                             basis="время части — волны × наибольшее ccx.seconds собранных той схемы (наибольшее по схемам части) "
                                   "+ подготовка SETUP_MIN + запас раннера на выгрузку; сторож — наибольшее из запаса × это время и "
                                   f"предела случая по коду shell_ccx.run: волны × ({CCX_ATTEMPTS} попытки ccx × {CCX_TIMEOUT_S} с — "
                                   f"после предела попытки случай кончается ошибкой — + запас вне ccx {CASE_RESERVE_S} с: сборка и "
                                   "вход у собранных — prep_max_s, разбор после ccx по хронологии 941b — post_bound_s, оценка), + "
                                   "подготовка и запас; ожидаемо — волны × наибольшая медиана групп (схема, пакет, вариант) "
                                   "случаев части + подготовка (медиана собранных занижена: несобранные картриджи шли дольше — "
                                   "survivors_941b); верхняя граница — сумма сторожей; цена — допущение"),
            "merge": ("после сбора: shell_report.py --ccx-dir " + " ".join(src) + " <папка досчёта> --out <сводка> "
                      "(списки случаев по умолчанию — verify_ccx_v2.json; файл досчёта в --cases не добавлять: у его случаев "
                      "ключ hot_fit, load_cases сочтёт метки разными)")}


def write_complete(pl):
    with open(CASES_DONE, "w", encoding="utf-8") as f:
        json.dump(cases_file(pl["left"], "досчёт пакета проверки CalculiX v2 (shell_ccx.py --batch, сетка fine): случаи "
                                         "verify_ccx_v2.json, не собранные прогоном 20261204T041537Z-941b, с hot_fit: false "
                                         "(решение владельца 04.12.2026: прежняя постановка); сгенерировано "
                                         "make_jobs_evo_shell.py --complete-from … --write; правки — в генераторе"),
                  f, ensure_ascii=False)
    with open(JOBS_DONE, "w", encoding="utf-8") as f:
        json.dump(jobs_complete(pl), f, ensure_ascii=False, indent=1)
    return [CASES_DONE, JOBS_DONE]


def _m(s):
    return f"{s / 60.0:.1f} мин"


def complete_lines(pl):
    c, e = pl["counts"], pl["estimate"]
    src = ", ".join(os.path.relpath(d, HERE) for d in pl["dirs"])
    L = ["[досчёт] пакет v2, решение владельца 04.12.2026: прежняя постановка (hot_fit: false у каждого случая досчёта) — без "
         "AWS, файлы не пишутся (запись: --write)",
         f"[собрано] {len(pl['ok'])} из {len(pl['cases'])} случаев {os.path.basename(CASES_V2)} без ошибок ccx ({src}); "
         f"с ошибкой (идут в досчёт): {len(pl['bad'])}",
         f"[досчитать] {c['total']}: " + ", ".join(f"{s} {c[s]}" for s in SCHEMES)
         + (" — сверка с 941b: совпадает" if pl["is_941b"] else "")
         + f"; пакет 1 — {pl['packs'][1]}, пакет 2 — {pl['packs'][2]}; варианты: "
         + ", ".join(f"{v} {n}" for v, n in pl["variants"].items())]
    L.append("[время собранных] ccx.seconds по схеме: " + "; ".join(
        f"{s} — медиана {pl['t_med_s'][s]:.0f} с, наибольшее {pl['t_max_s'][s]:.0f} с ({_m(pl['t_max_s'][s])})"
        for s in SCHEMES if s in pl["t_max_s"]))
    groups = sorted({_grp(x) for x in pl["left"]}, key=str)
    if groups:
        L.append("[время собранных] группы досчёта (схема, пакет, вариант): медиана / наибольшее / собрано — " + "; ".join(
            f"{g[0]} п.{g[1]} {g[2]}: " + (f"{pl['grp_s'][g][0]:.0f} / {pl['grp_s'][g][1]:.0f} с / {pl['grp_s'][g][2]}"
                                           if g in pl["grp_s"] else "нет собранных") for g in groups))
    L.append(f"[предел случая] по коду shell_ccx.run: попыток ccx не больше {CCX_ATTEMPTS}, каждая обрывается на {CCX_TIMEOUT_S} с "
             f"(случай кончается ошибкой) + вне ccx запас {CASE_RESERVE_S} с = {(CCX_ATTEMPTS * CCX_TIMEOUT_S + CASE_RESERVE_S) / 60.0:.0f} "
             f"мин; у собранных: первая попытка до " + ", ".join(
                 f"{v:.0f} с (пакет {k})" for k, v in sorted(pl["first_max_s"].items()))
             + (f", сборка и вход до {pl['prep_max_s']:.1f} с" if pl["prep_max_s"] is not None else "")
             + (f", разбор после ccx по хронологии 941b в среднем не больше {pl['post_bound_s']:.0f} с (оценка)"
                if pl["post_bound_s"] is not None else ""))
    if "timeline" in pl:
        sv = _survivors_brief(pl)
        L.append(f"[хронология 941b] несобранных, начатых до снятия: {sv['started']}; не кончились, пройдя больше медианы своей "
                 f"группы: {sv['over_group_median']}" + (f" (шли не меньше {sv['over_median_ran_min'][0]} … "
                                                          f"{sv['over_median_ran_min'][1]} мин)" if sv["over_group_median"] else "")
                 + f", больше наибольшего собранного своей схемы: {sv['over_scheme_max']}"
                 + (f" ({', '.join(sv['over_scheme_max_tags'][:4])}{' …' if sv['over_scheme_max'] > 4 else ''})"
                    if sv["over_scheme_max"] else "")
                 + " — медиана и наибольшее собранных занижены выжившими, сторож — и по пределу ccx (оценка: пул по порядку, "
                   "разбор после ccx не учтён)")
    if not pl["left"]:
        L.append("[досчёт] досчитывать нечего: все случаи собраны")
    else:
        L.append(f"[части] {pl['n_parts']} (одно разбиение: случай k файла досчёта → часть k mod N); {WORKERS} процессов × "
                 f"{THREADS} потоков на машину; волн в части до {e['waves_max']}")
        for p in pl["parts"]:
            L.append(f"  часть {p['part']:2d}: случаев {p['cases']} (" + ", ".join(f"{s} {p['schemes'][s]}" for s in SCHEMES)
                     + f"; пакет 1 — {p['pack1']}, пакет 2 — {p['pack2']}); волн {p['waves']}; ожидаемо {p['expected_min']} мин; "
                     f"по наибольшему собранному {p['at_max_min']} мин (сторожу нужно {p['need_min']}); предел случая "
                     f"{p['hard_min']} мин; сторож {p['max_min']} мин")
        L += [f"[смета] ожидаемо (медиана групп; нижняя — выжившие в выборке): {e['machine_h_expected']} машино-ч ≈ "
              f"{e['usd_expected']} долл.; по наибольшему собранному: {e['machine_h_at_max']} машино-ч ≈ {e['usd_at_max']} долл.; "
              f"верхняя граница (сумма сторожей): {e['machine_h_upper']} машино-ч ≈ {e['usd_upper']} долл.",
              f"[смета] c7a.16xlarge спот {PRICE_H} долл./ч (допущение); подготовка {SETUP_MIN:.0f} мин, запас раннера на выгрузку "
              f"{UPLOAD_RESERVE_MIN} мин; сторож до {e['max_min_max']} мин (предел {MAX_MIN_RUNNER}); предохранитель бюджета 2000 долл."]
    r = pl.get("preflight")
    if r:
        L.append("[проверка чтения] shell_ccx.run_batch без ccx: " + (
            f"ок, прочитано {r['read']} из {r['cases']}, каждый случай в одной части, части как в плане, hot_fit у _one: "
            f"False × {r['hot_fit'].get('False', 0)}" if r["ok"] else
            f"ОТКАЗ — {r['error'] or ''} прочитано {r['read']} из {r['cases']}, по одному разу: {r['each_once']}, части как в "
            f"плане: {r['parts_match']}, hot_fit у _one: {r['hot_fit']}; запись и живой запуск запрещены"))
    m = pl.get("merge_dry")
    if m:
        L.append(f"[проверка слияния] shell_report: собранные {m['collected']} + фиктивные FIXTURE {m['fixture']} → сводка "
                 f"{m['rows']} строк из {m['cases']}, каждый случай один раз: {m['each_once']}, ошибок {m['errors']}, по схемам "
                 + "/".join(str(m["by_scheme"][s]) for s in SCHEMES) + ", постановка: "
                 + ", ".join(f"{s} {'/'.join(m['growth'][s]) or '—'}" for s in SCHEMES)
                 + (" — однородно" if m["homogeneous"] else " — СМЕШАНО")
                 + f"; колонки прочности полны у {m['strength_full']} из {m['strength_rows']}"
                 + ("" if m["ok"] else "; ОТКАЗ: запись и живой запуск запрещены"))
    if pl["left"]:
        L.append(f"[дальше] --write → закоммитить и запушить routes/gtu/evo → runner.py plan {os.path.basename(JOBS_DONE)} "
                 f"--assume-price 1.43 → живой запуск только --complete-from … --live --branch <ветка> [--regions …] (сверка "
                 f"файлов с планом, чистый git, HEAD = origin/<ветка>); после сбора — слияние: shell_report.py "
                 f"--ccx-dir {src} <папка досчёта> --out <сводка> (--cases по умолчанию; файл досчёта туда не добавлять)")
    return L


def git_pushed(branch):
    """(локальный HEAD, голова ветки branch в origin или None): машины клонируют ветку из origin, а не рабочую папку"""
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True, check=True).stdout.strip()
    r = subprocess.run(["git", "ls-remote", "--heads", "origin", branch], cwd=REPO, capture_output=True, text=True, timeout=60)
    pairs = (ln.split("\t", 1) for ln in (r.stdout.splitlines() if r.returncode == 0 else []) if "\t" in ln)
    refs = {ref.strip(): sha.strip() for sha, ref in pairs}
    return head, refs.get(f"refs/heads/{branch}")


def cmd_live_complete(a, pl):
    """живой запуск досчёта: только с веткой, после сухих проверок, записанными и совпадающими с планом файлами, чистым git и
    запушенным HEAD (машины клонируют origin/<ветка>; раннер читает файл заданий локально); --regions — раннеру как есть"""
    if not a.branch:
        raise PlanError("--live: нужна --branch (ветка прогона, в которой закоммичены код и файлы заданий)")
    if not (pl.get("preflight") or {}).get("ok") or not (pl.get("merge_dry") or {}).get("ok"):
        raise PlanError("--live: сухая проверка чтения или слияния досчёта не пройдена")
    need = [JOBS_DONE, CASES_DONE]
    miss = [p for p in need if not os.path.exists(p)]
    if miss:
        raise PlanError(f"--live: нет файлов {miss} — сначала --write и коммит")
    with open(JOBS_DONE, encoding="utf-8") as f:
        jobs_disk = json.load(f)["jobs"]
    with open(CASES_DONE, encoding="utf-8") as f:
        cases_disk = json.load(f)["cases"]
    if jobs_disk != jobs_complete(pl)["jobs"] or cases_disk != pl["left"]:
        raise PlanError(f"--live: {os.path.basename(JOBS_DONE)} или {os.path.basename(CASES_DONE)} не совпадает с планом "
                        f"(другое --n-parts, папки результатов или код) — перезапишите --write")
    dirty = git_dirty([os.path.relpath(p, REPO) for p in need] + [S] + LIVE_CODE)
    if dirty:
        raise PlanError(f"--live: незакоммиченные правки {dirty[:6]} — машины возьмут код из git")
    head, remote = git_pushed(a.branch)
    if remote != head:
        raise PlanError(f"--live: HEAD {head[:12]} не равен origin/{a.branch} ({(remote or 'нет ветки')[:12]}) — машины клонируют "
                        f"origin: запушить (или подтянуть) ветку и повторить")
    cmd = [sys.executable, RUNNER, "run", JOBS_DONE, "--live", "--branch", a.branch]
    if a.regions:
        cmd += ["--regions", a.regions]
    print("[живой запуск]", " ".join(cmd), flush=True)
    return subprocess.run(cmd, cwd=REPO).returncode


def cmd_complete(a):
    pl = plan_complete(a.complete_from, a.n_parts)
    if pl["left"]:
        pl["preflight"] = preflight_complete(pl)
    pl["merge_dry"] = merge_dry_run(pl)
    for ln in complete_lines(pl):
        print(ln)
    good = pl["merge_dry"]["ok"] and (not pl["left"] or pl["preflight"]["ok"])
    if not pl["left"]:
        if a.write or a.live:
            raise PlanError("досчитывать нечего — файлы досчёта не пишутся, запуска нет")
        return 0 if good else 2
    if not good:
        if a.write or a.live:
            raise PlanError("сухая проверка чтения или слияния не пройдена — файлы не пишутся, запуска нет")
        return 2
    if a.write:
        for p in write_complete(pl):
            print("->", os.path.relpath(p, REPO))
    if a.live:
        return cmd_live_complete(a, pl)
    return 0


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
    ap.add_argument("--regions", help="--complete-from --live: регионы машин раннеру (runner.py run --regions), как у 941b: "
                                      "us-east-1,us-west-2,us-east-2,eu-north-1")
    ap.add_argument("--n-parts", type=int, default=None,
                    help=f"число частей (не меньше {N_PARTS_MIN}; пакет v2 — по умолчанию {N_PARTS_DEFAULT}, досчёт — наименьшее "
                         f"при одной волне в части)")
    ap.add_argument("--complete-from", nargs="+", metavar="DIR",
                    help="досчёт пакета v2: папки собранных результатов (aws/ccx2_20261204T041537Z-941b); недосчитанные случаи "
                         "verify_ccx_v2.json — с hot_fit: false (решение владельца 04.12.2026)")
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
        if a.regions and not (a.complete_from and a.live):
            raise PlanError("--regions — только с --complete-from … --live (пакет v2 и острова ставятся без него)")
        if a.complete_from:
            if a.islands:
                raise PlanError("--complete-from и --islands несовместимы")
            return cmd_complete(a)
        if a.islands:
            if a.live:
                raise PlanError("--islands --live не поддерживается: острова ставятся runner.py вручную после калибровки")
            cmd_islands(a)
            return 0
        pl = plan(N_PARTS_DEFAULT if a.n_parts is None else a.n_parts)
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
