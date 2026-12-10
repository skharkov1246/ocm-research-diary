#!/usr/bin/env python3
"""Задачи AWS турбины v2 (раннер routes/gtu/platform/aws/runner.py; только файлы задач — запуск отдельно, после решения).

1) jobs_evo_turb_v2.json — острова MAP-Elites по частям (по образцу jobs_evo_blades_x4.json: 24 части × 64 острова на
   компонент, c7a.16xlarge, контейнер ubuntu:24.04 с CalculiX из apt): турбина v2 простой (литьё, турбина-«turb2») и полный
   профиль («turb2full»), колесо ступени 2 с загрузкой диска × 1,17 («comp2k»); в каждой части — острова всех компонентов и
   слияние, затем элиты по классам охлаждения: у турбины допустимость решает вердикт CalculiX дисков (part --ccx: отвергнутую
   заменяет следующая элита ниши, сетка 320×48, эталон 640×96 у первой допустимой класса — CCX), колесо — ccx_elites. Оценок на
   остров — по времени ЦП оценки из мини-прогона (turb_v2_mini_results.json → comps.*.ms_per_eval_cpu), чтобы расчёт части
   занял ≈ COMPUTE_MIN; срок вердикта — ccx_minutes по замеру T_DISK_S.
2) jobs_turb_v2_ccx_cal.json — полная калибровка k(h/r) дисков турбины в CalculiX: N_CAL профилей calibration_set (≥ 48)
   на эталонной сетке 320×48 (turb_v2_ccx.MESH_REF), четверть профилей части — на 640×96 (сходимость). Таблица (огибающая),
   проверка «оставь один» и полнота частей — локально: turb_v2_ccx.py table --in <скачанное> --n-parts N --write.
3) jobs_turb_v2_ccx_elites.json — вердикт CalculiX элит после слияния частей (решение владельца 04.12 (1)): evo_turb_v2.py
   merge-parts → elites --tries (кандидаты класса в порядке отбора; в режиме "select" — feasible None, candidate по отбору) → файл
   в репозитории (нет файла — задача завершается кодом 2); поле disc_thermal с продувкой, disk.py 320×48 (эталона 640×96 нет),
   по срезу кандидатов на часть; отбор — turb_v2_ccx.py verdict-merge (полнота частей, один код частей, sha256 файла кандидатов;
   по классу k первых прошедших, отвергнутую заменяет следующая элита ниши; --out-elites — файл элит с итогом вердикта) — простой
   профиль (turb2), файл кандидатов turb_v2_elites_merged.json, задачи verdict --profile simple.
4) jobs_turb_v2_ccx_elites_full.json — тот же путь для полного профиля (turb2full; решение 04.12 вечера по распоряжению владельца
   «все решения — рекомендованные»: путь добавить): файл кандидатов turb_v2_elites_full_merged.json (elites --comp turb2full),
   задачи verdict --profile full, отбор verdict-merge --profile full. Отдельный файл задач, а не задачи в файле turb2: у каждого
   файла задач — свой файл кандидатов, его sha256 и свой verdict-merge (задачи turb2 — те же 10, имена и смысл прежние), нет файла
   кандидатов одного профиля — завершаются только его задачи (код 2), сметы и запуск — порознь. k и tries — те же (16 и 48): вердикт
   тот же (диски, сетка 320×48), классов столько же (U отбор не проходит ни в одном профиле), кандидатов на часть не больше, чем у
   turb2 (≤ 48 на класс / 10 частей × ≤ 4 диска — одна-две волны на 64 процесса за ≤ 85 с), срок 45 мин тот же. Смешанные профили
   verdict и verdict-merge не принимают (turb_v2_ccx.candidates_profile).

Запущенный прогон — запись (ревью 04.12, поздний вечер: добавление файла 4 перезаписало _guard файлов островов и калибровки,
уже запущенных по сборке 2af14df). Файл задач с полем _guard.launched (коммит сборки, code_hash — тот, что несут части прогона)
сборка не перезаписывает (код 4; --replace-launched — явно, после слияния прогона); --only-elites пишет только файлы 3 и 4.
test_turb_v2.py сверяет такой файл не с текущим кодом, а с кодом коммита сборки (hash_at — по содержимому файлов в git).

Срок задачи островов (ревью 04.12): раннер вычитает из срока 8 мин на выгрузку (runner.py upload_reserve_min), загрузка
машины, docker и клон идут до команды — они прибавлены к сроку; время оценки возле элит выше среднего мини-прогона
(NEAR_ELITE ×1,15, замер рецензента 28,1 против 24,75 мс — оценка); на запасном c7i.16xlarge (32 физических ядра на 64
потока) часть сама уменьшает число оценок острова (evo_turb_v2.py part --smt-scale).

Острова и CalculiX элит не собираются, если ни один геном затравки (turb_v2_seeds.json) не допустим при текущей модели (отбор
быстрой оценки и записанный вердикт CalculiX дисков — ccx_verdict.passed; с калибровкой AWS 04.12 до решений владельца — 0 из
15: поиск начинался бы без единой допустимой точки): тогда не пишется ни один файл (калибровка уже выполнена — прогон из
turb_v2_disk_calibration.json → source_dirs; её повтор — около 11 долл. впустую) и код возврата 3; --force-islands — собрать
всё равно (явно).

В каждом собранном файле — поле _guard (раннер читает только defaults и jobs): хэш файла калибровки (turb_v2.cal_hash), её
прогон, хэш модели (turb_v2.model_hash) и кода прогона (evo_turb_v2.code_hash), допустимых в затравке и список файлов кода с
незакоммиченными правками (dirty: [] — чисто; None — сборка вне git, состояние неизвестно). AWS берёт код из git, а хэши и
проверка затравки считаются по файлам на диске: собирать только по закоммиченному коду — после коммита полосы в чистой копии
`git worktree add --detach <коммит>` (там dirty = [] и хэши — те, что увидит AWS); копия из git archive даёт dirty None и
тестом не принимается. test_turb_v2.py (в чистой копии; gate этих тестов не запускает) сверяет _guard файлов островов и элит с
калибровкой, таблицей отбора, конфигурацией и кодом (model_hash, code_hash, dirty == []), а задачи — со сборкой этим скриптом.

  python3 make_jobs_turb_v2.py [--parts 24] [--cal-parts 10] [--n-cal 1200] [--elite-parts 10] [--force-islands] [--out-dir DIR]
                               [--elites-file F] [--elites-file-full F] [--only-elites] [--replace-launched]
  python3 ../../platform/aws/runner.py plan jobs_evo_turb_v2.json --assume-price 1.0          # смета без AWS
"""
import argparse
import hashlib
import json
import os
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
REL = "routes/gtu/evo/blades"
NPROC = 64                     # c7a.16xlarge: по острову на ядро
PIP = ["numpy==2.5.3", "scipy==1.18.1", "cantera==3.2.0"]     # как jobs_evo_blades_x4.json
SETUP = ["apt-get update -q",
         "apt-get install -y -q --no-install-recommends calculix-ccx python3 python3-venv python3-pip",
         "python3 -m venv /opt/evo",
         "/opt/evo/bin/pip install -q " + " ".join(PIP)]
DEFAULTS = dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=30)
MINI = os.path.join(HERE, "turb_v2_mini_results.json")
COMPUTE_MIN = 106.0            # как x4: 80 000 оценок × (0,0214 + 0,0208 + 0,0374) с = 106 мин расчёта на часть
SHARE = {"turb2": 0.55, "turb2full": 0.25, "comp2k": 0.20}    # доли времени части (решение по умолчанию: главное — простой профиль)
SETUP_MIN = 15                 # установка в контейнере
# вердикт CalculiX элит части (evo_turb_v2.py part --ccx; решение владельца 04.12 (1)): k на класс, потолок кандидатов класса,
# пачка класса на круг (3 класса × 5 элит × до 4 дисков = 60 расчётов дисков ≤ 64 ядер — круг в одну волну), эталон 640×96 у
# первой допустимой класса, потолок эталонных проверок на класс. Острова всех компонентов идут до вердикта (cmd_part, с 04.12)
CCX = dict(tries=24, batch=5, ref_k=1, ref_tries=2, mesh="320 48", ref_mesh="640 96")
CCX_COMPS = 2                  # компоненты с вердиктом CalculiX дисков: turb2, turb2full (колесо comp2k — ccx_elites, как v1)
# время вердикта одного диска (тепловой 80×12 + прочность по трём полям огибающей d9), с ЦП одного потока: замер 03–04.12 —
# 320×48: 53,3–55,3 с на диск (затравка U/3, K/4, K2/4, 1 процесс), до 68,9 с в мини-части 04.12 (turb2-0094: 275,5 с на 4 диска,
# 4 процесса на 4 ядрах под своей нагрузкой 4–5); 640×96: 206–213 с (затравка), 195–209 с (мини-часть). Не «оценка сверху»
# (ревью 04.12: мини-часть превысила прежние 56 с на 23 %) — наибольший замер, округлённый вверх; на c7a не мерено. Мини-часть
# 04.12, поздний вечер (модель min2 + dt4, 2 процесса, средняя загрузка 5–8 от соседних потоков; turb_v2_part_mini.json): 320×48 —
# 53,8–85,0 с на диск (медиана 66,45, 32 диска), 640×96 — 246,4–452,4 с (медиана 294,25, 16 дисков): замер под чужой нагрузкой, срок
# задачи по нему — с запасом (сторож; расход — по фактическому времени)
T_DISK_S = {"320 48": 85.0, "640 96": 455.0}
UPLOAD_MIN, BOOT_MIN = 8, 5    # runner.py: upload_reserve_min = 8 вычитается из срока; загрузка, docker pull, клон — до команды (оценка)
NEAR_ELITE = 1.15              # оценка возле элит дольше средней по мини-прогону (замер рецензента 04.12: 28,1 / 24,75 мс)
MESH_REF = "320 48"            # turb_v2_ccx.MESH_REF
# вердикт CalculiX после слияния частей: компонент → (файл задач, файл кандидатов по умолчанию, приставка имени задачи); профиль —
# evo_turb_v2.CONFIG["profiles"] (turb2 — simple, turb2full — full; решение 04.12 вечера — путь и для turb2full)
ELITE_JOBS = {"turb2": ("jobs_turb_v2_ccx_elites.json", "turb_v2_elites_merged.json", "turbv2-ccxel"),
              "turb2full": ("jobs_turb_v2_ccx_elites_full.json", "turb_v2_elites_full_merged.json", "turbv2-ccxelf")}


def t_eval_s():
    """время ЦП одной оценки, с — из мини-прогона (общая нагруженная машина: на c7a — не медленнее, оценка сверху)"""
    if not os.path.exists(MINI):
        raise SystemExit(f"нет {os.path.basename(MINI)}: сначала мини-прогон (evo_turb_v2.py mini) — время оценки берётся из него")
    d = json.load(open(MINI, encoding="utf-8"))
    return {c: d["comps"][c]["ms_per_eval_cpu"] / 1e3 for c in SHARE if c in d["comps"]}


def _mods():
    import sys
    if HERE not in sys.path:
        sys.path.insert(0, HERE)
    import turb_v2 as T2
    import evo_turb_v2 as E
    return T2, E


def feasible_seeds():
    """(допустимых, всего) геномов затравки: отбор быстрой оценки при текущей модели пройден и диски прошли вердикт CalculiX
    (поле ccx_verdict.passed — решение владельца 04.12 (1); запись без вердикта не считается)"""
    import numpy as np
    T2, E = _mods()
    d = json.load(open(E.SEEDS_V2, encoding="utf-8"))
    ok = sum(1 for s in d["seeds"] if (s.get("ccx_verdict") or {}).get("passed") is True
             and T2.evaluate(np.asarray(T2.upgrade_genome(s["g"]), float), "simple")["feasible"])
    return ok, len(d["seeds"])


def _git_dirty(files):
    """файлы кода с незакоммиченными правками (относительно корня git); не git (копия HEAD из git archive) — None"""
    try:
        top = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True, timeout=30, check=True).stdout.strip()
        out = subprocess.run(["git", "-C", top, "status", "--porcelain", "--"] + [os.path.relpath(os.path.realpath(f), top) for f in files],
                             capture_output=True, text=True, timeout=60, check=True).stdout
    except (OSError, subprocess.SubprocessError):
        return None
    return sorted(line[3:].strip() for line in out.splitlines() if line.strip())


def hash_at(commit, files):
    """core_local.files_hash тех же файлов по их содержимому в коммите git (сверка записи запущенного прогона _guard.launched с
    кодом коммита сборки); нет git, коммита или файла в истории — None"""
    try:
        top = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True, timeout=30, check=True).stdout.strip()
        h = hashlib.sha256()
        for p in sorted(files):
            rel = os.path.relpath(os.path.realpath(p), top)
            b = subprocess.run(["git", "-C", top, "show", f"{commit}:{rel}"], capture_output=True, timeout=60, check=True).stdout
            h.update(os.path.basename(p).encode() + b"\0" + b)
    except (OSError, subprocess.SubprocessError):
        return None
    return h.hexdigest()


def launched_files(out_dir, names):
    """файлы задач в out_dir с записью запущенного прогона (_guard.launched): имя → запись"""
    out = {}
    for n in names:
        p = os.path.join(out_dir, n)
        if os.path.exists(p):
            rec = (json.load(open(p, encoding="utf-8")).get("_guard") or {}).get("launched")
            if rec:
                out[n] = rec
    return out


def cal_run():
    """прогон калибровки в репозитории (turb_v2_disk_calibration.json → source_dirs)"""
    T2, _ = _mods()
    d = json.load(open(T2.CAL_JSON, encoding="utf-8")) if os.path.exists(T2.CAL_JSON) else {}
    return [os.path.basename(os.path.normpath(s)) for s in d.get("source_dirs") or []]


def guard(seeds_ok):
    """поле _guard файлов задач: против чего собраны (раннер его не читает; test_turb_v2.py сверяет)"""
    T2, E = _mods()
    return dict(cal_hash=T2.cal_hash(), cal_run=cal_run(), disk_life_margin=T2.disk_life_margin(), model_hash=T2.model_hash(),
                select_hash=T2.select_hash(), disk_mode=T2.DISK_MODE, life_curve=T2.LIFE_CURVE, life_factor=T2.life_factor(),
                disk_rim=T2.DISK_RIM, config_hash=E.config_hash("aws"), code_hash=E.code_hash(), seeds_feasible=list(seeds_ok),
                dirty=_git_dirty(E.code_files() + [T2.CAL_JSON, T2.SELECT_JSON, E.SEEDS_V2]),
                note="хэши — по файлам на диске при сборке; AWS берёт код из git: dirty должен быть пуст (или сборка в копии HEAD)")


def candidates_guard(path):
    """файл кандидатов вердикта элит (evo_turb_v2.py elites): sha256 и модель, которой отобраны кандидаты (selection.model_hash —
    пишет elites --reeval), против текущей model_hash (ревью 10.12.2026, предложение 8 внешнего ревью: кандидаты 6ddd отобраны моделью до
    c19d2c7, а хэши задач — select_hash, model_hash, code_hash — этого не видели). same_model None — файл без записи модели"""
    T2, _ = _mods()
    if not os.path.exists(path):
        return dict(file=os.path.basename(path), sha256=None, same_model=None, basis="файла нет")
    d = json.load(open(path, encoding="utf-8"))
    sel = d.get("selection") or {}
    mh, now = sel.get("model_hash"), T2.model_hash()
    return dict(file=os.path.basename(path), sha256=hashlib.sha256(open(path, "rb").read()).hexdigest(), merged=sel.get("merged"),
                merged_sha256=sel.get("merged_sha256"), reeval=sel.get("reeval"), model_hash=mh, model_hash_now=now,
                same_model=(mh == now) if mh else None,
                basis=("selection.model_hash файла кандидатов против текущей модели" if mh else
                       "в файле кандидатов нет записи модели (до 10.12.2026): отобраны моделью слияния — пересобрать elites --reeval"))


def ccx_minutes():
    """срок вердикта CalculiX элит части, мин — оценка сверху: на компонент кругов не больше ceil(tries / batch) + ref_tries
    (класс, пока не набрал k и не исчерпан, в каждом круге просит основную пачку или эталон; круги классов общие), круг — до
    одной волны основной сетки (3 класса × batch × до 4 дисков ≤ 64 ядер) и одной волны эталона (3 класса × до 4 дисков по
    ≈ 3 ГБ); × CCX_COMPS (компоненты по очереди), запас 25 %. Без чередования (сначала все основные круги, потом эталоны) —
    ccx_minutes_typical(). Выход за срок теряет только элиты части (острова записаны раньше)"""
    import math
    n_main = math.ceil(CCX["tries"] / max(CCX["batch"], 1))
    n_ref = CCX["ref_tries"] if CCX["ref_k"] else 0
    t_ref = T_DISK_S["640 96"] if CCX["ref_k"] else 0.0
    per_comp = (n_main + n_ref) * (T_DISK_S["320 48"] + t_ref)
    return 1.25 * CCX_COMPS * per_comp / 60.0


def ccx_minutes_typical():
    """то же без чередования: основные круги, затем эталонные — для сравнения со сроком (не входит в max_min)"""
    import math
    n_main = math.ceil(CCX["tries"] / max(CCX["batch"], 1))
    per_comp = n_main * T_DISK_S["320 48"] + (CCX["ref_tries"] if CCX["ref_k"] else 0) * T_DISK_S["640 96"]
    return 1.25 * CCX_COMPS * per_comp / 60.0


def build_islands(parts, k_elites, t_eval):
    n_isl = parts * NPROC
    evals = {c: int(round(SHARE[c] * COMPUTE_MIN * 60.0 / (NEAR_ELITE * t_eval[c]), -2)) for c in SHARE}
    compute_min = sum(evals[c] * NEAR_ELITE * t_eval[c] for c in SHARE) / 60.0 * 1.25        # запас 25 % на разброс и слияние
    ccx_min = ccx_minutes()
    max_min = int(min(720, max(30, round(compute_min + SETUP_MIN + ccx_min + UPLOAD_MIN + BOOT_MIN))))
    eb = ",".join(f"{c}={evals[c]}" for c in SHARE)
    jobs = []
    for p in range(parts):
        cmd = (f"export EVO_OUT=/tmp/evo_turb_v2\n"
               f"/opt/evo/bin/python -u {REL}/evo_turb_v2.py part --part {p} --n-parts {parts} --n-islands {n_isl} "
               f"--comps {','.join(SHARE)} --evals-by {eb} --k {k_elites} --workers \"$NPROC\" --smt-scale --ccx --scale aws "
               f"--ccx-tries {CCX['tries']} --ccx-batch {CCX['batch']} --ccx-mesh {CCX['mesh']} --ccx-ref-mesh {CCX['ref_mesh']} "
               f"--ccx-ref-k {CCX['ref_k']} --ccx-ref-tries {CCX['ref_tries']} --out \"$GTU_OUT\"")
        jobs.append(dict(name=f"turbv2-p{p:03d}", container="ubuntu:24.04", container_setup=SETUP, command=cmd, max_min=max_min))
    total = {c: n_isl * evals[c] for c in SHARE}
    return dict(
        _comment=("Турбина v2 (routes/gtu/evo/blades, README «Турбина v2»): острова MAP-Elites по частям, элиты части по классам "
                  f"охлаждения → CalculiX дисков. Островов на компонент {n_isl} ({parts} частей × {NPROC}); оценок на остров {evals}; "
                  "всего оценок " + ", ".join(f"{c} {total[c]:,}".replace(",", " ") for c in SHARE) + ". Время оценки — мини-прогон "
                  "(turb_v2_mini_results.json): " + ", ".join(f"{c} {1e3 * t_eval[c]:.1f} мс" for c in SHARE) +
                  f" (×{NEAR_ELITE} возле элит). Срок задачи {max_min} мин (расчёт ≈ {compute_min:.0f} мин с запасом 25 % + установка "
                  f"{SETUP_MIN} + вердикт CalculiX {ccx_min:.0f} — сверху, круги основной сетки и эталона вперемешку; без чередования "
                  f"≈ {ccx_minutes_typical():.0f}; по замеру T_DISK_S на 4-ядерном контейнере под нагрузкой, на c7i с 32 физическими ядрами "
                  f"может быть дольше + выгрузка {UPLOAD_MIN} + загрузка {BOOT_MIN}); вердикт CalculiX "
                  f"элит части — допустимость решает он (k {k_elites} на класс, отвергнутую заменяет следующая элита ниши, до "
                  f"{CCX['tries']} кандидатов класса, сетка {CCX['mesh'].replace(' ', '×')}, эталон {CCX['ref_mesh'].replace(' ', '×')} у "
                  f"первой допустимой класса, до {CCX['ref_tries']} эталонных проверок), после островов всех компонентов; на c7i.16xlarge оценок меньше "
                  "(--smt-scale: 32 ядра × 1,25 / 64 — гипотеза). "
                  "Сгенерировано make_jobs_turb_v2.py; правки — в нём. После сбора: evo_turb_v2.py merge-parts (контроль полноты) → "
                  "elites → jobs_turb_v2_ccx_elites.json."),
        defaults=dict(DEFAULTS), jobs=jobs), dict(evals=evals, n_islands=n_isl, max_min=max_min, compute_min=compute_min, ccx_min=ccx_min, ccx_min_typical=ccx_minutes_typical())


def build_cal(cal_parts, n_cal):
    per = -(-n_cal // cal_parts)
    fine = max(1, per // 4)
    jobs = []
    for p in range(cal_parts):
        cmd = (f"export EVO_OUT=/tmp/evo_turb_v2\n"
               f"/opt/evo/bin/python -u {REL}/turb_v2_ccx.py rows --part {p} --n-parts {cal_parts} --n {n_cal} --fine {fine} "
               f"--mesh {MESH_REF} --workers \"$NPROC\" --out \"$GTU_OUT\"")
        jobs.append(dict(name=f"turbv2-cal-p{p:03d}", container="ubuntu:24.04", container_setup=SETUP, command=cmd, max_min=45))
    return dict(
        _comment=(f"Калибровка k(h/r) дисков турбины v2 в CalculiX: {n_cal} профилей turb_v2_ccx.calibration_set (по {per} на часть, "
                  f"{cal_parts} частей), сетка {MESH_REF.replace(' ', '×')}, по {fine} профилей части — на сетке ×2 (сходимость; 04.12: "
                  "160×24 → 320×48 ресурс до −44 %). Таблица (огибающая), проверка на опасные ошибки, «оставь один», полнота частей и "
                  f"число профилей около порога — локально: turb_v2_ccx.py table --in <скачанное> --n-parts {cal_parts} (--write — в "
                  "turb_v2_disk_calibration.json; меняет config_hash прогона турбины и запас ресурса дисков). Сгенерировано "
                  "make_jobs_turb_v2.py."),
        defaults=dict(DEFAULTS), jobs=jobs), dict(n_cal=n_cal, per_part=per, fine_per_part=fine)


def build_elites(elite_parts, elites_file, k=16, tries=48, comp="turb2"):
    """задачи вердикта CalculiX кандидатов после слияния частей одного компонента турбины (turb2 или turb2full): по задаче на
    срез кандидатов, команда — turb_v2_ccx.py verdict --profile <профиль компонента> (файл другого или смешанных профилей — отказ
    до расчёта); k и tries — только в описании: их применяют elites --k --tries и verdict-merge --k"""
    _, E = _mods()
    profile = E.CONFIG["profiles"][comp]
    prefix = ELITE_JOBS[comp][2]
    jobs = []
    for p in range(elite_parts):
        cmd = (f"export EVO_OUT=/tmp/evo_turb_v2\n"
               f"test -f {REL}/{elites_file} || exit 2\n"
               f"/opt/evo/bin/python -u {REL}/turb_v2_ccx.py verdict --elites {REL}/{elites_file} --part {p} --n-parts {elite_parts} "
               f"--mesh {MESH_REF} --profile {profile} --workers \"$NPROC\" --out \"$GTU_OUT\"")
        jobs.append(dict(name=f"{prefix}-p{p:03d}", container="ubuntu:24.04", container_setup=SETUP, command=cmd, max_min=45))
    other = ("Полный профиль (turb2full) — свой файл задач jobs_turb_v2_ccx_elites_full.json (решение 04.12 вечера)." if comp == "turb2"
             else "Простой профиль (turb2) — файл задач jobs_turb_v2_ccx_elites.json. Путь для turb2full — решение 04.12 вечера по "
                  "распоряжению владельца «все решения — рекомендованные»; k и tries — те же, что у turb2 (вердикт тот же, классов "
                  "столько же).")
    return dict(
        _comment=(f"Вердикт CalculiX дисков элит турбины v2 после слияния частей (решение владельца 04.12 (1): допустимость решает "
                  f"CalculiX, быстрая оценка — отбор), компонент {comp} (профиль {profile}): файл кандидатов {elites_file} "
                  f"(evo_turb_v2.py elites --comp {comp} --merged … --k {k} --tries {tries}: по классу {tries} кандидатов в порядке "
                  f"отбора, feasible None до вердикта; закоммитить до запуска; нет файла — задача завершается кодом 2; файл другого "
                  f"или смешанных профилей — отказ до расчёта, verdict --profile {profile}); поле disc_thermal с продувкой (d1/d10/d2, "
                  f"огибающая d9), disk.py {MESH_REF.replace(' ', '×')} (эталона 640×96 нет), ресурс по минимальной кривой ×2; "
                  f"{elite_parts} частей по срезу кандидатов; отбор — turb_v2_ccx.py verdict-merge --n-parts {elite_parts} --k {k} "
                  f"--profile {profile} --out-elites … (полнота частей и кандидатов, один code_hash частей, sha256 файла кандидатов, "
                  f"один профиль и компонент — смешанные не сливаются; по классу первые {k} прошедших — отвергнутую заменяет "
                  f"следующая элита ниши). {other} Колесо ступени 2 (comp2k) — ccx_elites.py, как v1. Сгенерировано "
                  "make_jobs_turb_v2.py."),
        defaults=dict(DEFAULTS), jobs=jobs)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", type=int, default=24)
    ap.add_argument("--k", type=int, default=4)
    ap.add_argument("--cal-parts", type=int, default=10)
    ap.add_argument("--n-cal", type=int, default=1200)
    ap.add_argument("--elite-parts", type=int, default=10)
    ap.add_argument("--elites-file", default=ELITE_JOBS["turb2"][1], help="файл кандидатов turb2 (простой профиль)")
    ap.add_argument("--elites-file-full", default=ELITE_JOBS["turb2full"][1], help="файл кандидатов turb2full (полный профиль)")
    ap.add_argument("--elite-k", type=int, default=16, help="элит на класс после вердикта (verdict-merge --k)")
    ap.add_argument("--elite-tries", type=int, default=48, help="кандидатов на класс в файле элит (elites --tries)")
    ap.add_argument("--force-islands", action="store_true", help="собрать острова и CalculiX элит без допустимой затравки")
    ap.add_argument("--out-dir", default=HERE, help="куда писать файлы задач (по умолчанию — рядом со скриптом)")
    ap.add_argument("--only-elites", action="store_true",
                    help="только файлы вердикта элит после слияния (turb2 и turb2full); острова и калибровка не трогаются")
    ap.add_argument("--replace-launched", action="store_true",
                    help="перезаписать файл с записью запущенного прогона (_guard.launched) — только после слияния его частей")
    a = ap.parse_args(argv)
    if a.parts < 10 or a.cal_parts < 10 or a.elite_parts < 10:
        raise SystemExit("частей не меньше 10 (дробление прогонов)")
    if a.n_cal < 48:
        raise SystemExit("калибровка — не меньше 48 профилей")
    if a.elites_file == a.elites_file_full:
        raise SystemExit("файлы кандидатов turb2 и turb2full должны различаться (один файл — один профиль)")
    ok, n_seeds = feasible_seeds()
    if ok == 0 and not a.force_islands:
        run = ", ".join(cal_run()) or "нет файла калибровки"
        print(f"ни один файл задач не записан: допустимых в затравке 0 из {n_seeds} при текущей калибровке (README «Калибровка AWS») — "
              f"острова и CalculiX элит не собраны; калибровка выполнена (прогон {run}, таблица — turb_v2_disk_calibration.json), "
              "повтор не нужен; --force-islands — собрать всё равно")
        raise SystemExit(3)
    g = guard((ok, n_seeds))
    if g["dirty"] is None:
        print("ВНИМАНИЕ: сборка вне git — dirty не проверить (None); test_turb_v2.py такие задания не примет: собирать в "
              "git worktree add --detach <коммит>")
    elif g["dirty"]:
        print("ВНИМАНИЕ: файлы кода с незакоммиченными правками — хэши _guard не совпадут с кодом на AWS; закоммитить их и "
              "пересобрать в git worktree add --detach <коммит> (test_turb_v2.py требует dirty == []):", ", ".join(g["dirty"]))
    out = [(ELITE_JOBS["turb2"][0], build_elites(a.elite_parts, a.elites_file, a.elite_k, a.elite_tries, comp="turb2")),
           (ELITE_JOBS["turb2full"][0], build_elites(a.elite_parts, a.elites_file_full, a.elite_k, a.elite_tries, comp="turb2full"))]
    info1 = info2 = None
    if not a.only_elites:
        te = t_eval_s()
        d1, info1 = build_islands(a.parts, a.k, te)
        d2, info2 = build_cal(a.cal_parts, a.n_cal)
        out = [("jobs_evo_turb_v2.json", d1), ("jobs_turb_v2_ccx_cal.json", d2)] + out
    busy = launched_files(a.out_dir, [n for n, _ in out])
    if busy and not a.replace_launched:
        print("ни один файл задач не записан: " + "; ".join(f"{n} — запись запущенного прогона (коммит {r.get('commit')}, "
                                                            f"code_hash {str(r.get('code_hash'))[:12]}…)" for n, r in busy.items())
              + " — --only-elites (только вердикт элит) или --replace-launched (после слияния частей прогона)")
        raise SystemExit(4)
    cand = {ELITE_JOBS[c][0]: candidates_guard(os.path.join(HERE, f)) for c, f in (("turb2", a.elites_file), ("turb2full", a.elites_file_full))}
    bad = {n: c for n, c in cand.items() if c["same_model"] is False}
    if bad:
        print("ни один файл задач не записан: кандидаты отобраны другой моделью — " + "; ".join(
            f"{c['file']}: model_hash {str(c['model_hash'])[:12]}…, текущая {str(c['model_hash_now'])[:12]}…" for c in bad.values())
              + " — evo_turb_v2.py elites --reeval по архиву слияния")
        raise SystemExit(5)
    for n, c in cand.items():
        if c["same_model"] is None:
            print(f"ВНИМАНИЕ: {n}: {c['basis']}")
    os.makedirs(a.out_dir, exist_ok=True)
    for name, d in out:
        d["_guard"] = dict(g, candidates=cand[name]) if name in cand else g
        with open(os.path.join(a.out_dir, name), "w", encoding="utf-8") as f:
            json.dump(d, f, ensure_ascii=False, indent=1)
        print(name, "—", len(d["jobs"]), "задач")
    print(json.dumps(dict(islands=info1, cal=info2, seeds_feasible=[ok, n_seeds]), ensure_ascii=False))


if __name__ == "__main__":
    main()
