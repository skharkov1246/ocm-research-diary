#!/usr/bin/env python3
"""Задача AWS: повтор вердикта CalculiX дисков ячеек 545 (простой профиль), 1008 и 1020 (полный) архивов 6ddd на сетках 640×96 и
320×48 с проверкой текучести (turb_v2_ccx.verdict_disk: σ/σ0,2(T) ≤ 1 по правилу turb_v2_ccx.YIELD_RULE, с 10.12.2026). AWS здесь
не вызывается; запуск - routes/gtu/platform/aws/runner.py, смета без AWS - runner.py plan.

  python3 make_jobs_meanline_ccx.py                       # -> jobs_meanline_ccx_640_yield.json
  python3 ../platform/aws/runner.py plan routes/gtu/market/jobs_meanline_ccx_640_yield.json --assume-price 0.748

Зачем: в архивах точки наименьшего ресурса дисков 1008 и 1020 лежат у вершины конической лунки грани на оси (толщина растёт от
оси) - узел там от сетки зависит (1008: +12…+18 % при 320×48 → 640×96, meanline_evidence_yield.json, mesh_sensitivity), а поле
напряжений в архивах не сохранено: по архиву текучесть не оценить ни у одной из трёх ячеек. Новый вердикт решает осреднённым пиком
(turb_v2_ccx.YIELD_RULE: σ_Мизес, осреднённое по шару 1,5 размера элемента эталонной сетки по толщине, наибольшее по всем узлам);
две сетки в одной задаче - проверка, что решающее значение от сетки не зависит (узел - колонкой). Одна задача: 3 ячейки × 3 диска на
каждой сетке, пул по дискам (turb_v2_ccx.verdict_elites), диск - тепловой расчёт и три поля огибающей (как у вердикта элит);
сначала 640×96, затем 320×48.

Повтор выполнен локально 10.12.2026 тем же кодом и с теми же входами (CalculiX 2.21, без AWS): итоги
meanline_evidence_ccx_640_yield.json.gz и meanline_evidence_ccx_320_yield.json.gz лежат рядом, разбор - meanline_evidence_yield.json
(блок replay). Эта задача - тот же повтор на машине AWS (другой процессор); запускать её не обязательно. Если запускать - итоги
забрать runner.py collect в отдельную папку и сверить с локальными, не затирая их.

Время диска в сроке - make_jobs_turb_v2.T_DISK_S: крайние значения мини-части 04.12 (turb_v2_part_mini.json) под нагрузкой - 640×96:
452,4 с, округлено до 455; 320×48: 85,0 с. Это не типичное время диска: в мини-части на 640×96 так долго шли только два диска одной
элиты (turb2full-0131: 452,1 и 452,4 с), остальные 14 из 16 - 246,4–349,2 с; на 320×48 - 53,8–85,0 с (32 диска); мини-часть шла
2 процессами на 4-ядерном контейнере при средней загрузке 5–8 от соседних потоков. Архивы 6ddd (локально): на 640×96 диск ячеек
545 и 1008 шёл 247,5–273,0 с, на 320×48 у трёх ячеек - 60,3–104,4 с (104,4 с у 1020 - больше 85 с, это покрывает запас ×2).
Локальный повтор новым кодом (с оценкой текучести; 4 процесса на 4 ядрах): 640×96 - 262,3–329,4 с на диск, 320×48 - 61,3–68,3 с.
Время диска везде - сумма трёх полей огибающей. Поверх - запас TIME_K = 2; числа сметы - оценка.

Первая строка container_setup - sha256sum --check по пинам: код модели и вердикта (evo_turb_v2.code_files: turb_v2.DEP_FILES,
turb_v2_ccx.py, disc_thermal.py и др.), скрипт повтора и архивы 6ddd; расхождение - отказ до apt. Среди пинов - файлы живых прогонов
L0 и L1 v3.5 (funnel_l1.py, funnel_l0.py, strength_l1.py, make_model.py, plugplay_model.py, funnel_space.py и др. через
turb_v2.DEP_FILES): когда отложенные правки этих файлов (.agent/held/2026-12-10) будут применены, этот файл задач (и
jobs_turb_v2_ccx_elites*.json) нужно пересобрать, иначе задача откажет на сверке, а model_hash сменится. Команда после счёта
проверяет итог: сетки [640, 96] и [320, 48], три вердикта с решающим и узловым полем текучести.
"""
import argparse
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
BLADES = os.path.join(os.path.dirname(HERE), "evo", "blades")
REL = "routes/gtu/market"
OUT = os.path.join(HERE, "jobs_meanline_ccx_640_yield.json")
SCRIPT = os.path.join(HERE, "meanline_evidence_ccx.py")
CELLS = (545, 1008, 1020)
RESULT = "meanline_evidence_ccx_640_yield.json.gz"
RESULT_REF = "meanline_evidence_ccx_320_yield.json.gz"
RUNS = (("fine", [640, 96], "640 96", RESULT), ("ref", [320, 48], "320 48", RESULT_REF))    # порядок счёта
SETUP_MIN, BOOT_MIN, UPLOAD_MIN = 15, 5, 8      # как make_jobs_turb_v2: установка, загрузка и клон, выгрузка (оценка)
TIME_K = 2.0                                   # запас ко времени диска (другой процессор, чужая нагрузка) - оценка


def _sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def _rel(path):
    return os.path.relpath(os.path.abspath(path), REPO)


def _mods():
    if BLADES not in sys.path:
        sys.path.insert(0, BLADES)
    import evo_turb_v2 as E
    import make_jobs_turb_v2 as MJ
    import turb_v2 as T2
    sys.path.insert(0, HERE)
    import meanline_evidence_ccx as MEC
    return E, MJ, T2, MEC


def pins():
    """файлы сверки задачи: код модели и вердикта, скрипт повтора, архивы 6ddd (путь от корня репозитория -> sha256)"""
    E, _, _, MEC = _mods()
    files = list(dict.fromkeys(E.code_files() + [SCRIPT] + [os.path.join(BLADES, "aws", f) for f in sorted({c[1] for c in MEC.CASES})]))
    return {_rel(p): _sha(p) for p in files}


def code_check_cmd(files):
    pairs = " ".join(f"{sha} {path}" for path, sha in files.items())
    return ("printf '%s  %s\\n' " + pairs + " | sha256sum --check --strict --quiet - || { echo 'отказ: код или архивы в клоне ветки "
            "не те, что при сборке файла задач (input.code_sha256) - закоммитить, запушить, пересобрать make_jobs_meanline_ccx.py'; "
            "exit 1; }")


def verify_cmd():
    lines = ["import gzip, json, sys"]
    for k, (_, mesh, _, res) in enumerate(RUNS, start=1):
        lines += [f"d = json.loads(gzip.decompress(open(sys.argv[{k}], 'rb').read()))",
                  f"assert d['mesh'] == {mesh}, d['mesh']",
                  f"assert sorted(i['cell'] for i in d['inputs']) == {sorted(CELLS)}, [i['cell'] for i in d['inputs']]",
                  f"assert len(d['verdicts']) == {len(CELLS)}",
                  "for v in d['verdicts']:",
                  "    assert 'ccx_yield_ratio_max' in v and 'ccx_yield_ratio_node_max' in v, v['tag']",
                  "    print(d['mesh'], v['tag'], v['passed'], v.get('why'), v.get('ccx_yield_ratio_max'), v.get('ccx_yield_ratio_node_max'),",
                  "          [k.get('yield_ratio') for k in v['disks']])"]
    args = " ".join(f'"$GTU_OUT/{r[3]}"' for r in RUNS)
    return "/opt/evo/bin/python - " + args + " <<'PY'\n" + "\n".join(lines) + "\nPY"


def build():
    E, MJ, T2, _ = _mods()
    files = pins()
    n_disks = 9                                # 3 ячейки × 3 ступени (все три - nst 3: meanline_evidence_yield.json)
    t_disk = {key: MJ.T_DISK_S[key] for _, _, key, _ in RUNS}
    compute_min = sum(t_disk.values()) * TIME_K / 60.0    # пул по дискам: дисков меньше ядер - одна волна на сетку, сетки подряд
    max_min = int(math.ceil(SETUP_MIN + BOOT_MIN + compute_min + UPLOAD_MIN + 10))
    cmd = "set -e\nexport EVO_OUT=/tmp/evo_turb_v2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1\n"
    for flag, _, key, res in RUNS:
        cmd += (f"/opt/evo/bin/python -u {REL}/meanline_evidence_ccx.py --mesh {flag} --cells {' '.join(str(c) for c in CELLS)} "
                f"--workers \"$NPROC\" --output \"$GTU_OUT/{res}\" > \"$GTU_OUT/run_{key.replace(' ', 'x')}.out\" 2>&1\n")
    cmd += verify_cmd()
    job = dict(name="meanline-ccx640-yield", container="ubuntu:24.04", container_setup=[code_check_cmd(files)] + list(MJ.SETUP),
               command=cmd, max_min=max_min)
    return dict(
        _comment=("Повтор вердикта CalculiX дисков ячеек 545, 1008, 1020 архивов 6ddd на сетках 640×96 и 320×48 с проверкой "
                  "текучести (turb_v2_ccx.verdict_disk, σ/σ0,2(T) ≤ 1 по YIELD_RULE: решает осреднённый пик - σ_Мизес по шару 1,5 "
                  "размера элемента эталонной сетки по толщине, наибольшее по всем узлам; σ0,2(T) - масштабирование по σв(T), "
                  "оценка). Тот же повтор выполнен локально 10.12.2026 (meanline_evidence_ccx_640_yield.json.gz и "
                  "_320_yield.json.gz, разбор - meanline_evidence_yield.json, блок replay): задача - повтор на машине AWS, запуск не "
                  "обязателен. Раннер берёт только defaults и jobs. Итог - $GTU_OUT/" + RESULT + " и $GTU_OUT/" + RESULT_REF +
                  " (формат meanline_evidence_ccx.py); забрать runner.py collect в отдельную папку и сверить с локальными, не затирая их. "
                  "Пины включают файлы живых прогонов L0 и L1 v3.5 (через turb_v2.DEP_FILES): после применения отложенных правок "
                  ".agent/held/2026-12-10 - пересобрать. Сгенерировано make_jobs_meanline_ccx.py; правки - в нём. НЕ ЗАПУСКАЛОСЬ."),
        defaults=dict(MJ.DEFAULTS),
        jobs=[job],
        input=dict(cells=list(CELLS), mesh=[640, 96], meshes=[r[1] for r in RUNS], code_sha256=files, model_hash=T2.model_hash(),
                   code_hash=E.code_hash(), yield_ratio_max=1.0, result=RESULT, result_ref=RESULT_REF,
                   rebuild_after=".agent/held/2026-12-10 (правки файлов живых прогонов L0 и L1 v3.5 среди пинов)"),
        time_model=dict(disks_per_mesh=n_disks, t_disk_s=t_disk, time_k=TIME_K, compute_min=round(compute_min, 1), max_min=max_min,
                        basis=("время диска в сроке - make_jobs_turb_v2.T_DISK_S: крайние значения мини-части 04.12 под нагрузкой (2 процесса на "
                               "4-ядерном контейнере, загрузка 5–8): 640×96 - 452,4 с, округлено до 455; 320×48 - 85,0 с; это не типичное "
                               "время: на 640×96 так шли два диска одной элиты (turb2full-0131), остальные 14 из 16 - 246,4–349,2 с; "
                               "320×48 - 53,8–85,0 с (32 диска); архив 6ddd на 320×48 доходил до 104,4 с (1020), это покрывает запас ×2; "
                               "локальный повтор новым кодом с оценкой текучести (10.12, 4 процесса на 4 ядрах): 640×96 - 262,3–329,4 с, "
                               "320×48 - 61,3–68,3 с; время диска - сумма трёх полей огибающей; диски идут пулом (дисков меньше ядер "
                               "c7a.16xlarge), сетки подряд, память ≈ 3 ГБ на процесс - оценка")),
        verify=("после счёта в той же задаче: сетки [640, 96] и [320, 48], по три вердикта с полями ccx_yield_ratio_max и "
                "ccx_yield_ratio_node_max (иначе код возврата не 0)"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args(argv)
    d = build()
    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(d, fh, ensure_ascii=False, indent=1)
        fh.write("\n")
    print(_rel(a.out), "задач", len(d["jobs"]), "сторож", d["jobs"][0]["max_min"], "мин, пинов", len(d["input"]["code_sha256"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
