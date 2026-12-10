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
    """точка ресурса у вершины лунки на оси (дисков полного профиля 1008 и 1020: толщина растёт от оси) — не граница: 1008 на обеих
    сетках без вердикта по текучести (σ/σ0,2 у оси 1,81 и 2,14 — колонкой), 1020 — прежний отказ по ресурсу диска 1 без добавки
    текучести; 545 (простой профиль, толще у оси, точки вне оси) — отказ по текучести, граница 1,14 и 1,19. Проверка 10.12.2026:
    прежняя версия ставила 1008 и 1020 «отказ по текучести» по узлу у особой точки"""
    d = json.load(open(MY.OUT, encoding="utf-8"))
    by = {a["mesh"][0]: a for a in d["archives"]}
    assert by[640]["counts_before"] == dict(passed=2, failed=0, no_verdict=0)
    assert by[640]["counts_after"] == dict(passed=0, failed=1, no_verdict=1)
    assert by[320]["counts_before"] == dict(passed=2, failed=1, no_verdict=0)
    assert by[320]["counts_after"] == dict(passed=0, failed=2, no_verdict=1)
    for mesh, ax in ((320, 1.81), (640, 2.14)):
        v = next(v for v in by[mesh]["verdicts"] if "1008" in v["tag"])
        assert v["passed_before"] is True and v["passed_after"] is None and "пересчёт CalculiX" in v["why_after"]
        assert v["yield_lower_bound_max"] is None and round(v["axis_point_ratio_max"], 2) == ax and v["why_after"].startswith("текучесть не оценена")
        for x in v["disks"]:
            assert x["axis_notch"]["slope_dt_dr"] > 0 and x["yield_lower_bound"] is None
            assert all(m["in_axis_zone"] and not m["lower_bound"] for m in x["members"].values())
    v = next(v for v in by[640]["verdicts"] if "1008" in v["tag"])
    m = next(x for x in v["disks"] if x["stage"] == 2)["members"]["hx05"]
    assert m["r_mm"] == 0 and round(m["vm_MPa"] / m["ys_MPa"], 2) == 1.90 and round(m["ys_MPa"]) == 616     # колонка, не граница
    v45 = next(v for v in by[640]["verdicts"] if "545" in v["tag"])
    assert v45["passed_after"] is False and "диск 3: текучесть" in v45["why_after"] and v45["axis_point_ratio_max"] is None
    assert round(v45["yield_lower_bound_max"], 2) == 1.19 and round(v45["yield_lower_bound_ys20_max"], 3) == 1.056
    assert all(x["axis_notch"] is None for x in v45["disks"]) and d["ys20_MPa"] == 689.0
    v20 = next(v for v in by[320]["verdicts"] if "1020" in v["tag"])     # прежняя причина отказа не теряется, текучесть не добавлена
    assert v20["passed_after"] is False and v20["why_after"] == "диск 1: ресурс" and v20["yield_note"].startswith("диск 2, диск 3:")
    assert round(v20["axis_point_ratio_max"], 2) == 1.57 and v20["yield_lower_bound_max"] < 1
    for a in d["archives"]:                        # архивы - те, что в репозитории
        assert a["sha256"] == hashlib.sha256(open(os.path.join(HERE, a["file"]), "rb").read()).hexdigest()


def test_yield_mesh_sensitivity():
    """узел у вершины лунки растёт с сеткой, точки вне оси почти нет (320×48 → 640×96, те же поля): 1008 — +12…+19 % по трём дискам,
    все в зоне особой точки; 545 — от −0,1 до +4,4 %, все вне зоны; наименьший ресурс 1008 по кривой — −83,6 %"""
    d = json.load(open(MY.OUT, encoding="utf-8"))
    ms = {m["cell"]: m for m in d["mesh_sensitivity"]}
    assert set(ms) == {"simple-cell-545", "full-cell-1008"}
    for x in ms["full-cell-1008"]["disks"]:
        assert x["in_axis_zone"] == [True, True] and 0.12 <= x["vm_change"] <= 0.19
    assert [round(x["vm_change"], 3) for x in ms["full-cell-1008"]["disks"]] == [0.183, 0.164, 0.122]
    for x in ms["simple-cell-545"]["disks"]:
        assert x["in_axis_zone"] == [False, False] and -0.001 <= x["vm_change"] <= 0.045
    assert round(ms["full-cell-1008"]["life_change"], 3) == -0.836


def _pins(line):
    m = re.match(r"printf '%s  %s\\n' (.+?) \| sha256sum --check --strict", line)
    assert m, line[:120]
    t = m.group(1).split()
    return dict(zip(t[1::2], t[0::2]))


def test_jobs_meanline_file():
    """файл задач повтора (если собран): пины первой строки = input.code_sha256, команда - три ячейки на сетке fine, затем ref, и
    проверка обоих итогов; в пинах - файлы живых прогонов (после отложенных правок 2026-12-10 - пересборка). Код или архивы с
    момента сборки изменились (пины не совпали с файлами на диске) - файл лишь запись сборки, skip до разбора команды"""
    if not os.path.exists(MJM.OUT):
        pytest.skip("jobs_meanline_ccx_640_yield.json ещё не собран (собирается вторым коммитом в чистой копии)")
    j = json.load(open(MJM.OUT, encoding="utf-8"))
    (job,) = j["jobs"]
    assert _pins(job["container_setup"][0]) == j["input"]["code_sha256"]
    assert set(j["input"]["code_sha256"]) == set(MJM.pins())
    if MJM.pins() != j["input"]["code_sha256"]:
        pytest.skip("файл задач - запись сборки: код или архивы с тех пор изменились (пересобрать перед запуском)")
    cmd = job["command"]
    assert cmd.index("meanline_evidence_ccx.py --mesh fine --cells 545 1008 1020 ") < cmd.index("meanline_evidence_ccx.py --mesh ref --cells 545 1008 1020 ")
    assert "assert d['mesh'] == [640, 96]" in cmd and "assert d['mesh'] == [320, 48]" in cmd and job["container"] == "ubuntu:24.04"
    assert "ccx_yield_ratio_node_max" in cmd and j["input"]["meshes"] == [[640, 96], [320, 48]]
    assert ".agent/held/2026-12-10" in j["_comment"] and "funnel_l1.py" in " ".join(j["input"]["code_sha256"])   # пересборка после правок
    assert 20 <= job["max_min"] <= 720 and j["defaults"]["instance_type"] == "c7a.16xlarge"
    fresh = MJM.build()
    assert fresh["jobs"] == j["jobs"] and fresh["input"] == j["input"]
