"""Пересмотр вердикта дисков ячеек 545, 1008, 1020 с проверкой текучести (meanline_evidence_yield.py) и задача AWS повтора на сетке
640×96 (make_jobs_meanline_ccx.py). CalculiX здесь не запускается: только сохранённые итоги и сборка файла задач.

  python3 -m pytest -q -p no:cacheprovider routes/gtu/market/test_meanline_yield.py
"""
import gzip
import hashlib
import json
import os
import re
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
import meanline_evidence_yield as MY      # noqa: E402
import make_jobs_meanline_ccx as MJM      # noqa: E402


def test_yield_reverdict_reproducible():
    """файл meanline_evidence_yield.json - ровно пересчёт по архивам (sha256 архивов - в файле)"""
    assert open(MY.OUT, encoding="utf-8").read() == MY.dumps(MY.build())


def test_yield_1008_axis_and_counts():
    """640×96: у оси диска 2 ячейки 1008 σ/σ0,2 (точка наименьшего ресурса, поле hx05) 1,90 - отказ по текучести; прежний вердикт
    пропускал обе ячейки сетки 640×96 и две из трёх на 320×48 - теперь отказ у всех"""
    d = json.load(open(MY.OUT, encoding="utf-8"))
    by = {a["mesh"][0]: a for a in d["archives"]}
    assert by[640]["counts_before"] == dict(passed=2, failed=0, no_verdict=0) and by[640]["counts_after"]["failed"] == 2
    assert by[320]["counts_before"] == dict(passed=2, failed=1, no_verdict=0) and by[320]["counts_after"]["failed"] == 3
    v = next(v for v in by[640]["verdicts"] if "1008" in v["tag"])
    d2 = next(x for x in v["disks"] if x["stage"] == 2)
    m = d2["members"]["hx05"]
    assert m["r_mm"] == 0 and round(m["vm_MPa"] / m["ys_MPa"], 2) == 1.90 and round(m["ys_MPa"]) == 616
    assert v["passed_before"] is True and v["passed_after"] is False and "диск 2: текучесть" in v["why_after"]
    assert round(d2["yield_lower_bound_ys20"], 2) == 1.70 and d["ys20_MPa"] == 689.0     # и без снижения σ0,2 с температурой > 1
    v45 = next(v for v in by[640]["verdicts"] if "545" in v["tag"])
    assert round(v45["yield_lower_bound_max"], 2) == 1.19 and round(v45["yield_lower_bound_ys20_max"], 3) == 1.056
    v20 = next(v for v in by[320]["verdicts"] if "1020" in v["tag"])     # прежняя причина отказа не теряется
    assert v20["why_after"].startswith("диск 1: ресурс;") and "диск 2: текучесть" in v20["why_after"]
    for a in d["archives"]:                        # архивы - те, что в репозитории
        assert a["sha256"] == hashlib.sha256(open(os.path.join(HERE, a["file"]), "rb").read()).hexdigest()


def _pins(line):
    m = re.match(r"printf '%s  %s\\n' (.+?) \| sha256sum --check --strict", line)
    assert m, line[:120]
    t = m.group(1).split()
    return dict(zip(t[1::2], t[0::2]))


def test_jobs_meanline_file():
    """файл задач повтора 640×96 (если собран): пины первой строки = input.code_sha256, команда - три ячейки на сетке fine и
    проверка итога; пины против файлов на диске - если код с тех пор не менялся (иначе файл - запись сборки, skip)"""
    if not os.path.exists(MJM.OUT):
        pytest.skip("jobs_meanline_ccx_640_yield.json ещё не собран (собирается вторым коммитом в чистой копии)")
    j = json.load(open(MJM.OUT, encoding="utf-8"))
    (job,) = j["jobs"]
    assert _pins(job["container_setup"][0]) == j["input"]["code_sha256"]
    assert "meanline_evidence_ccx.py --mesh fine --cells 545 1008 1020 " in job["command"]
    assert "assert d['mesh'] == [640, 96]" in job["command"] and job["container"] == "ubuntu:24.04"
    assert 20 <= job["max_min"] <= 720 and j["defaults"]["instance_type"] == "c7a.16xlarge"
    assert set(j["input"]["code_sha256"]) == set(MJM.pins())
    disk = MJM.pins()
    if disk != j["input"]["code_sha256"]:
        pytest.skip("файл задач - запись сборки: код или архивы с тех пор изменились (пересобрать перед запуском)")
    fresh = MJM.build()
    assert fresh["jobs"] == j["jobs"] and fresh["input"] == j["input"]
