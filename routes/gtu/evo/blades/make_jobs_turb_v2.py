#!/usr/bin/env python3
"""Задачи AWS турбины v2 (раннер routes/gtu/platform/aws/runner.py; только файлы задач — запуск отдельно, после решения).

1) jobs_evo_turb_v2.json — острова MAP-Elites по частям (по образцу jobs_evo_blades_x4.json: 24 части × 64 острова на
   компонент, c7a.16xlarge, контейнер ubuntu:24.04 с CalculiX из apt): турбина v2 простой (литьё, турбина-«turb2») и полный
   профиль («turb2full»), колесо ступени 2 с загрузкой диска × 1,17 («comp2k»); в каждой части — слияние её островов, элиты
   по классам охлаждения и CalculiX их дисков (turb_v2_ccx / ccx_elites). Оценок на остров — по времени ЦП оценки из
   мини-прогона (turb_v2_mini_results.json → comps.*.ms_per_eval_cpu), чтобы расчёт части занял ≈ COMPUTE_MIN.
2) jobs_turb_v2_ccx_cal.json — полная калибровка k(h/r) дисков турбины в CalculiX: N_CAL профилей calibration_set (≥ 48)
   на эталонной сетке 320×48 (turb_v2_ccx.MESH_REF), четверть профилей части — на 640×96 (сходимость). Таблица (огибающая),
   проверка «оставь один» и полнота частей — локально: turb_v2_ccx.py table --in <скачанное> --n-parts N --write.
3) jobs_turb_v2_ccx_elites.json — CalculiX элит после слияния частей (evo_turb_v2.py merge-parts → elites → файл элит в
   репозитории; нет файла — задача завершается кодом 2), сетка 320×48, по срезу элит на часть; сборка —
   turb_v2_ccx.py elites-merge (полнота частей и элит).

Срок задачи островов (ревью 04.12): раннер вычитает из срока 8 мин на выгрузку (runner.py upload_reserve_min), загрузка
машины, docker и клон идут до команды — они прибавлены к сроку; время оценки возле элит выше среднего мини-прогона
(NEAR_ELITE ×1,15, замер рецензента 28,1 против 24,75 мс — оценка); на запасном c7i.16xlarge (32 физических ядра на 64
потока) часть сама уменьшает число оценок острова (evo_turb_v2.py part --smt-scale).

  python3 make_jobs_turb_v2.py [--parts 24] [--cal-parts 10] [--n-cal 1200] [--elite-parts 10]
  python3 ../../platform/aws/runner.py plan jobs_evo_turb_v2.json --assume-price 1.0          # смета без AWS
"""
import argparse
import json
import os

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
SETUP_MIN, CCX_MIN = 15, 10    # установка в контейнере; CalculiX элит части (как x4)
UPLOAD_MIN, BOOT_MIN = 8, 5    # runner.py: upload_reserve_min = 8 вычитается из срока; загрузка, docker pull, клон — до команды (оценка)
NEAR_ELITE = 1.15              # оценка возле элит дольше средней по мини-прогону (замер рецензента 04.12: 28,1 / 24,75 мс)
MESH_REF = "320 48"            # turb_v2_ccx.MESH_REF


def t_eval_s():
    """время ЦП одной оценки, с — из мини-прогона (общая нагруженная машина: на c7a — не медленнее, оценка сверху)"""
    if not os.path.exists(MINI):
        raise SystemExit(f"нет {os.path.basename(MINI)}: сначала мини-прогон (evo_turb_v2.py mini) — время оценки берётся из него")
    d = json.load(open(MINI, encoding="utf-8"))
    return {c: d["comps"][c]["ms_per_eval_cpu"] / 1e3 for c in SHARE if c in d["comps"]}


def build_islands(parts, k_elites, t_eval):
    n_isl = parts * NPROC
    evals = {c: int(round(SHARE[c] * COMPUTE_MIN * 60.0 / (NEAR_ELITE * t_eval[c]), -2)) for c in SHARE}
    compute_min = sum(evals[c] * NEAR_ELITE * t_eval[c] for c in SHARE) / 60.0 * 1.25        # запас 25 % на разброс и слияние
    max_min = int(min(720, max(30, round(compute_min + SETUP_MIN + CCX_MIN + UPLOAD_MIN + BOOT_MIN))))
    eb = ",".join(f"{c}={evals[c]}" for c in SHARE)
    jobs = []
    for p in range(parts):
        cmd = (f"export EVO_OUT=/tmp/evo_turb_v2\n"
               f"/opt/evo/bin/python -u {REL}/evo_turb_v2.py part --part {p} --n-parts {parts} --n-islands {n_isl} "
               f"--comps {','.join(SHARE)} --evals-by {eb} --k {k_elites} --workers \"$NPROC\" --smt-scale --ccx --scale aws "
               f"--out \"$GTU_OUT\"")
        jobs.append(dict(name=f"turbv2-p{p:03d}", container="ubuntu:24.04", container_setup=SETUP, command=cmd, max_min=max_min))
    total = {c: n_isl * evals[c] for c in SHARE}
    return dict(
        _comment=("Турбина v2 (routes/gtu/evo/blades, README «Турбина v2»): острова MAP-Elites по частям, элиты части по классам "
                  f"охлаждения → CalculiX дисков. Островов на компонент {n_isl} ({parts} частей × {NPROC}); оценок на остров {evals}; "
                  "всего оценок " + ", ".join(f"{c} {total[c]:,}".replace(",", " ") for c in SHARE) + ". Время оценки — мини-прогон "
                  "(turb_v2_mini_results.json): " + ", ".join(f"{c} {1e3 * t_eval[c]:.1f} мс" for c in SHARE) +
                  f" (×{NEAR_ELITE} возле элит). Срок задачи {max_min} мин (расчёт ≈ {compute_min:.0f} мин с запасом 25 % + установка "
                  f"{SETUP_MIN} + CalculiX {CCX_MIN} + выгрузка {UPLOAD_MIN} + загрузка {BOOT_MIN}); на c7i.16xlarge оценок меньше "
                  "(--smt-scale: 32 ядра × 1,25 / 64 — гипотеза). "
                  "Сгенерировано make_jobs_turb_v2.py; правки — в нём. После сбора: evo_turb_v2.py merge-parts (контроль полноты) → "
                  "elites → jobs_turb_v2_ccx_elites.json."),
        defaults=dict(DEFAULTS), jobs=jobs), dict(evals=evals, n_islands=n_isl, max_min=max_min, compute_min=compute_min)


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


def build_elites(elite_parts, elites_file):
    jobs = []
    for p in range(elite_parts):
        cmd = (f"export EVO_OUT=/tmp/evo_turb_v2\n"
               f"test -f {REL}/{elites_file} || exit 2\n"
               f"/opt/evo/bin/python -u {REL}/turb_v2_ccx.py elites --elites {REL}/{elites_file} --part {p} --n-parts {elite_parts} "
               f"--mesh {MESH_REF} --workers \"$NPROC\" --out \"$GTU_OUT\"")
        jobs.append(dict(name=f"turbv2-ccxel-p{p:03d}", container="ubuntu:24.04", container_setup=SETUP, command=cmd, max_min=45))
    return dict(
        _comment=(f"CalculiX дисков элит турбины v2 после слияния частей: файл {elites_file} (evo_turb_v2.py elites --comp turb2 "
                  f"--merged … --k 16; закоммитить до запуска; нет файла — задача завершается кодом 2), сетка {MESH_REF.replace(' ', '×')}, "
                  f"{elite_parts} частей по срезу элит; сборка — turb_v2_ccx.py elites-merge --n-parts {elite_parts} (полнота частей и "
                  "элит). Колесо ступени 2 (comp2k) — ccx_elites.py, как v1 (даёт перекалибровку множителя 1,17). Сгенерировано "
                  "make_jobs_turb_v2.py."),
        defaults=dict(DEFAULTS), jobs=jobs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", type=int, default=24)
    ap.add_argument("--k", type=int, default=4)
    ap.add_argument("--cal-parts", type=int, default=10)
    ap.add_argument("--n-cal", type=int, default=1200)
    ap.add_argument("--elite-parts", type=int, default=10)
    ap.add_argument("--elites-file", default="turb_v2_elites_merged.json")
    a = ap.parse_args()
    if a.parts < 10 or a.cal_parts < 10 or a.elite_parts < 10:
        raise SystemExit("частей не меньше 10 (дробление прогонов)")
    if a.n_cal < 48:
        raise SystemExit("калибровка — не меньше 48 профилей")
    te = t_eval_s()
    d1, info1 = build_islands(a.parts, a.k, te)
    d2, info2 = build_cal(a.cal_parts, a.n_cal)
    d3 = build_elites(a.elite_parts, a.elites_file)
    for name, d in (("jobs_evo_turb_v2.json", d1), ("jobs_turb_v2_ccx_cal.json", d2), ("jobs_turb_v2_ccx_elites.json", d3)):
        with open(os.path.join(HERE, name), "w", encoding="utf-8") as f:
            json.dump(d, f, ensure_ascii=False, indent=1)
        print(name, "—", len(d["jobs"]), "задач")
    print(json.dumps(dict(islands=info1, cal=info2), ensure_ascii=False))


if __name__ == "__main__":
    main()
