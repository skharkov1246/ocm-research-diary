"""Пересмотр вердикта дисков ячеек 545, 1008, 1020 с проверкой текучести (meanline_evidence_yield.py: архивы и повтор CalculiX новым
вердиктом) и задача AWS повтора на сетках 640×96 и 320×48 (make_jobs_meanline_ccx.py). CalculiX здесь не запускается: только
сохранённые итоги и сборка файла задач.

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


def test_yield_archive_review():
    """по архивам текучесть не оценить: решает осреднённый пик, а в архиве есть лишь узел в точке наименьшего ресурса (колонка, не
    граница). Прежний отказ остаётся отказом (1020 на 320×48 - ресурс диска 1), остальное - без вердикта; точка ресурса у вершины
    лунки грани на оси (1008 и 1020, толщина растёт от оси) - пометкой. Проверка 10.12.2026: вторая версия ставила 545 «отказ по
    текучести» по узлу в точке ресурса как нижней границе (1,14 и 1,19) - повтор CalculiX дал осреднённый пик 0,84 и 0,83"""
    d = json.load(open(MY.OUT, encoding="utf-8"))
    by = {a["mesh"][0]: a for a in d["archives"]}
    assert by[640]["counts_before"] == dict(passed=2, failed=0, no_verdict=0)
    assert by[640]["counts_after"] == dict(passed=0, failed=0, no_verdict=2)
    assert by[320]["counts_before"] == dict(passed=2, failed=1, no_verdict=0)
    assert by[320]["counts_after"] == dict(passed=0, failed=1, no_verdict=2)
    for mesh, node45, node08 in ((320, 1.142, 1.809), (640, 1.191, 2.139)):
        v45 = next(v for v in by[mesh]["verdicts"] if "545" in v["tag"])
        v08 = next(v for v in by[mesh]["verdicts"] if "1008" in v["tag"])
        for v in (v45, v08):
            assert v["passed_before"] is True and v["passed_after"] is None and "по архиву не оценить" in v["why_after"]
            assert "replay" in v["why_after"]
        assert round(v45["life_point_ratio_max"], 3) == node45 and v45["axis_note"] is None
        assert all(x["axis_notch"] is None and x["life_point_in_axis_zone"] == [False] for x in v45["disks"])
        assert round(v08["life_point_ratio_max"], 3) == node08 and "вершины лунки" in v08["axis_note"]
        for x in v08["disks"]:
            assert x["axis_notch"]["slope_dt_dr"] > 0 and x["life_point_in_axis_zone"] == [True]
    v20 = next(v for v in by[320]["verdicts"] if "1020" in v["tag"])     # прежняя причина отказа не теряется
    assert v20["passed_after"] is False and v20["why_after"] == "диск 1: ресурс" and round(v20["life_point_ratio_max"], 2) == 1.57
    assert d["ys20_MPa"] == 689.0 and d["replay"] is not None
    for a in d["archives"]:                        # архивы - те, что в репозитории
        assert a["sha256"] == hashlib.sha256(open(os.path.join(HERE, a["file"]), "rb").read()).hexdigest()


def _replay():
    d = json.load(open(MY.OUT, encoding="utf-8"))
    rp = d["replay"]
    if rp is None:
        pytest.skip("итогов повтора CalculiX (meanline_evidence_ccx_*_yield.json.gz) нет")
    return d, rp, {r["mesh"][0]: r for r in rp["runs"]}


def test_yield_replay_verdicts():
    """повтор CalculiX новым вердиктом (локально, 10.12.2026) - текущим кодом; на обеих сетках 545 и 1008 проходят, 1020 - прежний
    отказ по ресурсу диска 1; решающее (осреднённый пик) < 1 у всех дисков, узел выше 1 - пометка «условно», не отказ; осреднённый
    пик при R/2 или 2R выше 1 - тоже пометка (замечание проверки 10.12: так только диск 1 ячейки 1008 - 1,029 и 1,073 при R/2);
    узел и оба значения не выше 1 - пометки нет"""
    d, rp, by = _replay()
    assert set(by) == {640, 320}
    sens_notes = []
    for mesh, r in by.items():
        assert r["code_is_current"] and r["counts"] == dict(passed=2, failed=1, no_verdict=0)
        assert r["sha256"] == hashlib.sha256(open(os.path.join(HERE, r["file"]), "rb").read()).hexdigest()
        vv = {v["tag"].split("-")[2]: v for v in r["verdicts"]}
        assert vv["545"]["passed"] is True and vv["1008"]["passed"] is True
        assert vv["1020"]["passed"] is False and vv["1020"]["why"] == "диск 1: ресурс"
        for v in r["verdicts"]:
            assert v["yield_ratio_max"] < 1 < v["yield_ratio_node_max"]
            for x in v["disks"]:
                assert x["yield_at"]["by"] == "осреднённый пик" and x["yield_ratio"] < 1
                assert x["peak_avg_governing"] <= x["yield_ratio"] + 1e-12            # post3d (у узла наибольшего) - не больше
                if x["yield_ratio_node"] > 1:
                    assert "условно" in x["yield_note"]
                over = [q for q in x["yield_sens"] if q["ratio"] > 1]
                if over:
                    assert "условно" in x["yield_note"] and all(f"{q['ratio']:.3f}" in x["yield_note"] for q in over)
                    sens_notes.append((mesh, v["tag"].split("-")[2], x["stage"]))
                if x["yield_ratio_node"] <= 1 and not over:
                    assert x["yield_note"] is None
    assert sorted(sens_notes) == [(320, "1008", 1), (640, "1008", 1)]
    v = {m: next(v for v in by[m]["verdicts"] if "1008" in v["tag"]) for m in by}
    for m, q in ((320, "1.029"), (640, "1.073")):
        x1 = next(x for x in v[m]["disks"] if x["stage"] == 1)
        assert f"R/2 {q}" in x1["yield_note"] and "в узле" in x1["yield_note"]
    assert [round(v[m]["yield_ratio_max"], 3) for m in (320, 640)] == [0.898, 0.903]
    assert [round(v[m]["yield_ratio_node_max"], 3) for m in (320, 640)] == [1.81, 2.14]
    assert [round(v[m]["yield_sens_max"]["0.5"], 3) for m in (320, 640)] == [1.029, 1.073]      # при R/2 - выше 1 (колонка)
    assert [round(v[m]["yield_sens_max"]["2.0"], 3) for m in (320, 640)] == [0.754, 0.74]


def test_yield_replay_axis_1008():
    """диск 1 ячейки 1008 (полный профиль, лунка на оси): прежнее правило «узел вне зоны 0,1·t(0)» решалось узлом на границе зоны -
    1,086 на обеих сетках, при зоне 0,15·t(0) - 0,95…0,96; вдоль грани отношение выше 1 до 5,8…6,0 мм от вершины. Решающее -
    осреднённый пик рядом с вершиной (r 1,6…2,0 мм), не узел вне зоны"""
    d, rp, by = _replay()
    for mesh, sweep in ((320, [1.306, 1.086, 0.954, 0.877, 0.768]), (640, [1.305, 1.086, 0.96, 0.881, 0.768])):
        v = next(v for v in by[mesh]["verdicts"] if "1008" in v["tag"])
        x = next(x for x in v["disks"] if x["stage"] == 1)
        ax = x["axis"]
        assert [z for z, _ in ax["zone_sweep"]] == [0.05, 0.1, 0.15, 0.2, 0.3]
        assert [round(q, 3) for _, q in ax["zone_sweep"]] == sweep
        assert round(ax["t0_mm"], 2) == 45.25 and round(ax["R_zone_mm"], 3) == 4.525
        assert round(ax["node_outside_at"]["r_mm"], 2) == 3.75 and round(ax["node_outside_at"]["z_mm"], 2) == 25.18
        assert 5.8 <= ax["face_over_1_mm"] <= 6.0
        assert x["yield_governed_by"] == "hx05" and x["yield_at"]["r_mm"] < 2.1 and x["yield_ratio"] < 1 < ax["node_outside"]
        assert x["yield_ratio"] != pytest.approx(ax["node_outside"], rel=0.05)


def test_yield_replay_mesh_and_archive():
    """сверка сеток: решающее 640×96 против 320×48 меняется на −5,1…+2,4 %, узел - на +1,2…+19,2 %. Сверка с архивом (другой способ):
    у 545 и 1020 ресурс и запас по разрушению повтора - те же, что в архиве той же сетки, до последнего знака (вход и модель те же),
    узел 545 в точке ресурса - тот же. У 1008 ресурс на 0,13 % ниже архива: тот же расчёт кодом коммита архива (52a21e4) здесь даёт
    числа повтора - расхождение от окружения счёта архива, не от кода (meanline_evidence.md)"""
    d, rp, by = _replay()
    ch = [x for m in rp["mesh_check"] for x in m["disks"]]
    assert len(ch) == 9
    assert -0.052 <= min(x["yield_change"] for x in ch) and max(x["yield_change"] for x in ch) <= 0.025
    assert 0.011 <= min(x["node_change"] for x in ch) and max(x["node_change"] for x in ch) <= 0.193
    for m in rp["mesh_check"]:
        assert m["mesh"] == [[640, 96], [320, 48]] and m["passed"][0] == m["passed"][1]
    for a in d["archives"]:
        r = by[a["mesh"][0]]
        rv = {v["tag"]: v for v in r["verdicts"]}
        raw = {v["tag"]: v for v in json.loads(gzip.decompress(open(os.path.join(HERE, a["file"]), "rb").read()))["verdicts"]}
        for v in a["verdicts"]:
            w = rv[v["tag"]]
            exact = "1008" not in v["tag"]
            assert w["life_curve_min_h"] == pytest.approx(v["life_curve_min_h"], rel=1e-9 if exact else 2e-3)
            assert w["burst_min"] == pytest.approx(raw[v["tag"]]["ccx_burst_min"], rel=1e-9 if exact else 1e-5)
            if not exact:
                assert w["life_curve_min_h"] / v["life_curve_min_h"] - 1 == pytest.approx(-0.0013, abs=1e-4)
        v45 = next(v for v in a["verdicts"] if "545" in v["tag"])
        x3 = next(x for x in rv[v45["tag"]]["disks"] if x["stage"] == 3)
        assert x3["yield_ratio_node"] == pytest.approx(v45["life_point_ratio_max"], rel=1e-9)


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
