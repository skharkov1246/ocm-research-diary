#!/usr/bin/env python3
"""Задача AWS: повтор вердикта CalculiX дисков ячеек 545 (простой профиль), 1008 и 1020 (полный) архивов 6ddd на сетке 640×96
с проверкой текучести (turb_v2_ccx.verdict_disk: σ/σ0,2(T) ≤ 1, с 10.12.2026). AWS здесь не вызывается; запуск -
routes/gtu/platform/aws/runner.py, смета без AWS - runner.py plan.

  python3 make_jobs_meanline_ccx.py                       # -> jobs_meanline_ccx_640_yield.json
  python3 ../platform/aws/runner.py plan routes/gtu/market/jobs_meanline_ccx_640_yield.json --assume-price 1.0

Зачем: на 640×96 ячейка 1008 даёт у оси диска 2 эквивалентное напряжение 1170 МПа при оценке σ0,2 ≈ 616 МПа (отношение 1,90 -
meanline_evidence_yield.json, нижняя граница по точке ресурса), а прежний вердикт (без текучести) пропускал её; 545 и 1020 -
тем же правилом. Одна задача: 3 ячейки × до 3 дисков, пул по дискам (turb_v2_ccx.verdict_elites), диск - тепловой расчёт и три
поля огибающей (как у вердикта элит). Время диска 640×96 - make_jobs_turb_v2.T_DISK_S (наибольший замер, с ЦП одного потока).

Первая строка container_setup - sha256sum --check по пинам: код модели и вердикта (evo_turb_v2.code_files: turb_v2.DEP_FILES,
turb_v2_ccx.py, disc_thermal.py и др.), скрипт повтора и архивы 6ddd; расхождение - отказ до apt. Команда после счёта
проверяет итог: сетка [640, 96], три вердикта с полем текучести (ccx_yield_ratio_max). Числа сметы - оценка.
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
    return ("/opt/evo/bin/python - \"$GTU_OUT/" + RESULT + "\" <<'PY'\n"
            "import gzip, json, sys\n"
            "d = json.loads(gzip.decompress(open(sys.argv[1], 'rb').read()))\n"
            "assert d['mesh'] == [640, 96], d['mesh']\n"
            f"assert sorted(i['cell'] for i in d['inputs']) == {sorted(CELLS)}, [i['cell'] for i in d['inputs']]\n"
            f"assert len(d['verdicts']) == {len(CELLS)}\n"
            "for v in d['verdicts']:\n"
            "    assert 'ccx_yield_ratio_max' in v, v['tag']\n"
            "    print(v['tag'], v['passed'], v.get('why'), v.get('ccx_yield_ratio_max'), [k.get('yield_ratio') for k in v['disks']])\n"
            "PY")


def build():
    E, MJ, T2, _ = _mods()
    files = pins()
    n_disks = 9                                # 3 ячейки × 3 ступени (все три - nst 3: meanline_evidence_yield.json)
    t_disk = MJ.T_DISK_S["640 96"]
    compute_min = t_disk * TIME_K / 60.0       # пул по дискам: дисков меньше ядер - одна волна
    max_min = int(math.ceil(SETUP_MIN + BOOT_MIN + compute_min + UPLOAD_MIN + 10))
    cmd = ("set -e\nexport EVO_OUT=/tmp/evo_turb_v2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1\n"
           f"/opt/evo/bin/python -u {REL}/meanline_evidence_ccx.py --mesh fine --cells {' '.join(str(c) for c in CELLS)} "
           f"--workers \"$NPROC\" --output \"$GTU_OUT/{RESULT}\" > \"$GTU_OUT/run.out\" 2>&1\n" + verify_cmd())
    job = dict(name="meanline-ccx640-yield", container="ubuntu:24.04", container_setup=[code_check_cmd(files)] + list(MJ.SETUP),
               command=cmd, max_min=max_min)
    return dict(
        _comment=("Повтор вердикта CalculiX дисков ячеек 545, 1008, 1020 архивов 6ddd на сетке 640×96 с проверкой текучести "
                  "(turb_v2_ccx.verdict_disk, σ/σ0,2(T) ≤ 1; σ0,2(T) - масштабирование по σв(T), оценка). Раннер берёт только "
                  "defaults и jobs. Итог - $GTU_OUT/" + RESULT + " (формат meanline_evidence_ccx.py); забрать runner.py collect и "
                  "положить рядом с meanline_evidence_ccx_640.json.gz. Сгенерировано make_jobs_meanline_ccx.py; правки - в нём. "
                  "НЕ ЗАПУСКАЛОСЬ."),
        defaults=dict(MJ.DEFAULTS),
        jobs=[job],
        input=dict(cells=list(CELLS), mesh=[640, 96], code_sha256=files, model_hash=T2.model_hash(), code_hash=E.code_hash(),
                   yield_ratio_max=1.0, result=RESULT),
        time_model=dict(disks=n_disks, t_disk_s=t_disk, time_k=TIME_K, compute_min=round(compute_min, 1), max_min=max_min,
                        basis=("make_jobs_turb_v2.T_DISK_S['640 96'] - наибольший замер диска 640×96 (тепловой + три поля), с ЦП "
                               "одного потока; диски идут пулом (дисков меньше ядер c7a.16xlarge), память ≈ 3 ГБ на процесс - оценка")),
        verify="после счёта в той же задаче: сетка [640, 96], три вердикта с полем ccx_yield_ratio_max (иначе код возврата не 0)")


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
