"""Задание продувки диска гибрида (disc_purge_hyb.py): поля итога и сводка run() по обеим границам вопроса 230-250 K, файл задач
(pytest).

python3 -m pytest -q routes/gtu/funnel/test_disc_purge_hyb.py
CalculiX здесь не запускается: disc_thermal подменён (FIXTURE - придуманные температуры, только для проверки полей итога).
Подменённый disc_thermal отдаёт типы numpy (numpy.bool_, numpy.float64), как настоящий disc_thermal.solve (quality.converged -
numpy.bool_): с прежним FIXTURE на типах Python тест не видел падения run() на json.dump.
"""
import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
import types

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import disc_purge_hyb as D  # noqa: E402


def _f(x):
    """FIXTURE: число как у настоящего disc_thermal - numpy.float64 (None остаётся None)"""
    return None if x is None else np.float64(x)


def _fake_dt(T_rim):
    """FIXTURE: disc_thermal с заданной температурой обода, без ccx; типы - numpy, как у disc_thermal.solve и bc_from_variant.
    h_list - FIXTURE-список (и кортеж) со скалярами numpy: _plain должен обойти их поэлементно (массив T_r_C идёт через .tolist()
    и списковую ветвь _plain не проверяет)"""
    m = types.ModuleType("disc_thermal")
    m.PURGE_DEFAULT = None
    m.bc_from_variant = lambda case, v, cid, purge=True: dict(x_rot=np.float64(0.0), cooled_rotor=np.bool_(False),
                                                             G_core=np.float64(24.0), bleed_ok=np.bool_(True), flags=[])
    m.solve = lambda case, bc: dict(summary=dict(T_rim_mid_C=_f(T_rim), T_hub_mid_C=_f(None if T_rim is None else T_rim - 50.0),
                                                 T_air_in_C=np.float64(276.0), m_face_F1_kg_s=np.float64(0.1),
                                                 m_face_F3_kg_s=np.float64(0.1), n_nodes=np.int64(1234),
                                                 T_r_C=np.array([600.0, 650.0]),
                                                 h_list=[np.float64(1.0), (np.int64(2), np.bool_(False))]),
                                    quality=dict(passed=np.bool_(True), converged=np.bool_(True), fe_balance=np.float64(0.001),
                                                 air_balance=np.float64(0.001)), flags=[])
    return m


def _only_python(o, path="r"):
    """FIXTURE-проверка: в итоге нет типов numpy (только dict, list, str, int, float, bool, None)"""
    if isinstance(o, dict):
        for k, x in o.items():
            _only_python(x, f"{path}.{k}")
    elif isinstance(o, list):
        for i, x in enumerate(o):
            _only_python(x, f"{path}[{i}]")
    else:
        assert o is None or type(o) in (str, int, float, bool), (path, type(o))


def _case(Tb):
    return dict(id="FIXTURE:turb_disc", t41_C=960.0, purge=0.005, Tb_C=Tb, case={},
                expect_make_model=dict(x_rot=0.0, cooled_rotor=False))


def test_drop_both_bounds(monkeypatch):
    """перепад Tb - обод сравнивается с обеими границами вопроса (230 и 250 K), а не только с нижней"""
    assert D.DROP_ASK == (230.0, 250.0)
    # FIXTURE: обод при Tb 900 °C; 670 и 650 - ровно на границах (перепад 230 и 250 K, обод 650 °C): >= и <= включают границу
    for T_rim, lo, hi, ok650 in ((660.0, True, False, False), (640.0, True, True, True), (680.0, False, False, False),
                                 (670.0, True, False, False), (650.0, True, True, True)):
        monkeypatch.setitem(sys.modules, "disc_thermal", _fake_dt(T_rim))
        r = D._one((_case(900.0), {}))                                     # FIXTURE: Tb 900 °C
        assert "error" not in r, r
        assert r["drop_K"] == round(900.0 - T_rim, 2) and r["drop_ask_K"] == [230.0, 250.0]
        assert (r["drop_ge_lo"], r["drop_ge_hi"], r["rim_ok_650"]) == (lo, hi, ok650)
        assert "drop_in_ask" not in r
        _only_python(r)                                                    # numpy из disc_thermal - в типы Python
        assert r["quality"]["converged"] is True and r["bleed_ok"] is True and r["summary"]["T_r_C"] == [600.0, 650.0]
        assert r["summary"]["h_list"] == [1.0, [2, False]]                # список и кортеж со скалярами numpy - поэлементно


def _fake_dt_by_case():
    """FIXTURE: disc_thermal, у которого температура обода берётся из case["T_rim_FIXTURE"], без ccx"""
    m = _fake_dt(None)
    m.solve = lambda case, bc: _fake_dt(case["T_rim_FIXTURE"]).solve(case, bc)
    return m


class _SerialPool:
    """FIXTURE: вместо ProcessPoolExecutor - в этом процессе (подменённый disc_thermal виден в _one)"""
    def __init__(self, max_workers=None):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def map(self, f, it):
        return list(map(f, it))


def test_run_summary_counts(monkeypatch, tmp_path):
    """run(): сводка считает обе границы раздельно (n_drop_ge_lo, n_drop_ge_hi), проход 650 °C, диапазон перепада; случай с
    отказом make_model - в results с error, в сводку не входит, код возврата 1"""
    monkeypatch.setitem(sys.modules, "disc_thermal", _fake_dt_by_case())
    monkeypatch.setattr(D, "ProcessPoolExecutor", _SerialPool)
    cases = []
    for i, T_rim in enumerate((640.0, 650.0, 660.0, 670.0, 680.0)):             # FIXTURE: Tb 900, перепад 260 ... 220 K
        cases.append(dict(_case(900.0), id=f"FIXTURE_{i}:turb_disc", v_key="v", case={"T_rim_FIXTURE": T_rim}))
    cases.append(dict(_case(880.0), id="FIXTURE_tb880:turb_disc", v_key="v", case={"T_rim_FIXTURE": 640.0}))  # перепад 240, обод 640
    cases.append(dict(_case(900.0), id="FIXTURE_bad:turb_disc", v_key="v", case={"T_rim_FIXTURE": 640.0},
                      expect_make_model=dict(x_rot=0.02, cooled_rotor=True)))
    inp = tmp_path / "in.json"
    inp.write_text(json.dumps(dict(j=1746, cases=cases, variants={"v": {}})), encoding="utf-8")
    out = tmp_path / "out"
    rc = D.run(argparse.Namespace(input=str(inp), out=str(out), workers="2"))
    doc = json.load(open(out / "disc_purge_hyb_result.json", encoding="utf-8"))   # падало на numpy.bool_ (TypeError в json.dump)
    sm = doc["summary"]
    assert rc == 1 and sm["n"] == 7 and sm["n_ok"] == 6 and sm["gates_passed"] == 6
    assert (sm["n_rim_ok_650"], sm["n_drop_ge_lo"], sm["n_drop_ge_hi"]) == (3, 5, 2)
    assert sm["drop_K_range"] == [220.0, 260.0] and doc["drop_ask_K"] == [230.0, 250.0]
    assert "make_model" in doc["results"][-1]["error"] and "n_drop_ge_230" not in sm


def test_run_writes_numpy_via_default(monkeypatch, tmp_path):
    """второй рубеж: json.dump в run() с default=_jd пишет итог, даже если в итог случая попал numpy мимо _plain"""
    assert json.loads(json.dumps(dict(b=np.bool_(True), f=np.float64(1.5), i=np.int64(3), a=np.array([1.0, 2.0])),
                                 default=D._jd)) == dict(b=True, f=1.5, i=3, a=[1.0, 2.0])
    monkeypatch.setitem(sys.modules, "disc_thermal", _fake_dt_by_case())
    monkeypatch.setattr(D, "ProcessPoolExecutor", _SerialPool)
    monkeypatch.setattr(D, "_plain", lambda o: o)                               # итог случая с numpy как есть
    inp = tmp_path / "in.json"
    inp.write_text(json.dumps(dict(j=1746, variants={"v": {}}, cases=[
        dict(_case(900.0), id="FIXTURE_np:turb_disc", v_key="v", case={"T_rim_FIXTURE": 660.0})])), encoding="utf-8")
    rc = D.run(argparse.Namespace(input=str(inp), out=str(tmp_path / "out"), workers="1"))
    doc = json.load(open(tmp_path / "out" / "disc_purge_hyb_result.json", encoding="utf-8"))
    assert rc == 0 and doc["results"][0]["quality"]["converged"] is True and doc["summary"]["gates_passed"] == 1


def test_make_model_mismatch_is_case_error(monkeypatch):
    """make_model на машине не тот, что при prepare, - отказ случая, а не итог"""
    monkeypatch.setitem(sys.modules, "disc_thermal", _fake_dt(640.0))
    x = dict(_case(900.0), expect_make_model=dict(x_rot=0.02, cooled_rotor=True))
    assert "make_model" in D._one((x, {}))["error"]


def test_jobs_file_pins_and_plan_check():
    """закоммиченный файл задач собран по текущим файлам (sha256 пинов); задание заменено локальным расчётом (решение (a)), поэтому
    список jobs пуст и случайный runner.py run или plan отказывает до обращения к AWS (load_jobs, код 2); прежняя задача и её холостой
    plan (код 0) сохранены в superseded_jobs и plan_check_superseded"""
    jobs = json.load(open(os.path.join(D.REPO, D.JOBS_REL), encoding="utf-8"))
    pins = jobs["input"]["code_sha256"]
    assert set(pins) == set(D.CODE) | {D.IN_REL}
    for rel, h in pins.items():
        assert hashlib.sha256(open(os.path.join(D.REPO, rel), "rb").read()).hexdigest() == h, rel
    assert jobs["jobs"] == []                                              # раннеру запускать нечего
    setup0 = jobs["superseded_jobs"][0]["container_setup"][0]
    assert all(h in setup0 for h in pins.values())
    sys.path.insert(0, os.path.join(os.path.dirname(HERE), "platform", "aws"))
    import runner                                                          # noqa: E402
    with pytest.raises(runner.RunnerError, match="нет непустого списка jobs"):
        runner.load_jobs(os.path.join(D.REPO, D.JOBS_REL))                 # тот же load_jobs у plan и run (до клиентов AWS)
    pc = jobs["plan_check"]
    assert pc["exit_code"] == 2 and " plan " in pc["command"] and D.JOBS_REL in pc["command"]
    assert pc["lines"] == ["ОТКАЗ: в файле задач нет непустого списка jobs"]
    old = jobs["plan_check_superseded"]
    assert old["exit_code"] == 0 and D.JOBS_REL in old["command"]
    assert any(x.startswith("[план] прогноз пакета") for x in old["lines"])


def test_jobs_file_plan_refuses_offline(tmp_path):
    """холостой plan раннера по закоммиченному файлу задач (без ключей AWS в окружении) - отказ с кодом 2, как записано в plan_check"""
    jobs = json.load(open(os.path.join(D.REPO, D.JOBS_REL), encoding="utf-8"))
    opts = jobs["plan_check"]["command"].split(D.JOBS_REL, 1)[1].split("--out")[0].split()
    env = {k: v for k, v in os.environ.items() if not k.startswith("AWS_")}
    pr = subprocess.run([sys.executable, os.path.join(D.REPO, "routes/gtu/platform/aws/runner.py"), "plan",
                         os.path.join(D.REPO, D.JOBS_REL)] + opts + ["--out", str(tmp_path)],
                        capture_output=True, text=True, cwd=str(tmp_path), env=env, timeout=300)
    assert pr.returncode == 2, pr.stdout + pr.stderr
    assert "ОТКАЗ: в файле задач нет непустого списка jobs" in pr.stderr
    assert not any(tmp_path.iterdir())                                     # план не записан


LOCAL_REL = "routes/gtu/funnel/disc_purge_hyb_results_local.json"


def test_local_result_replaces_job():
    """решение (a) 10.12.2026: задание заменено локальным расчётом тем же кодом и входом - итог локального run в ветке, его
    отпечатки кода и входа совпадают с пинами файла задач, файл задач помечен «заменено», сводка итога пересчитывается из строк"""
    loc = json.load(open(os.path.join(D.REPO, LOCAL_REL), encoding="utf-8"))
    jobs = json.load(open(os.path.join(D.REPO, D.JOBS_REL), encoding="utf-8"))
    pins = jobs["input"]["code_sha256"]
    assert loc["code_sha256"] == pins                                      # тот же код и вход, что у задания
    assert loc["input"] == D.IN_REL and loc["input_sha256"] == pins[D.IN_REL]
    assert "на AWS не запускалось" in loc["method"] and "jobs_disc_purge_hyb.json" in loc["method"]
    assert jobs["_comment"].startswith("ЗАМЕНЕНО") and "disc_purge_hyb_results_local.json" in jobs["_comment"]
    res = loc["results"]
    assert [r["id"] for r in res] == jobs["input"]["cases"]               # все пять случаев задания, в его порядке
    assert all("error" not in r and r["quality"]["passed"] for r in res)
    s = loc["summary"]
    assert s["n"] == s["n_ok"] == len(res) == 5
    assert s["n_rim_ok_650"] == sum(r["T_rim_mid_C"] <= D.T_RIM_CAP_C for r in res)
    assert s["n_drop_ge_lo"] == sum(r["drop_K"] >= D.DROP_ASK[0] for r in res)
    assert s["drop_K_range"] == [min(r["drop_K"] for r in res), max(r["drop_K"] for r in res)]
    for r in res:                                                          # перепад = Tb − обод (округление run - 0,01 K)
        assert abs(r["Tb_C"] - r["T_rim_mid_C"] - r["drop_K"]) <= 0.011


def test_readmes_cite_local_run_time():
    """время локального счёта в обоих README - из итога (seconds), время повтора в 1 процесс - из его записи в поле check итога"""
    loc = json.load(open(os.path.join(D.REPO, LOCAL_REL), encoding="utf-8"))
    rep = re.search(r"seconds повтора - (\d+\.\d)", loc["check"])
    assert rep, loc["check"]
    t4, t1 = (f"{x:.1f}".replace(".", ",") for x in (loc["seconds"], float(rep.group(1))))
    funnel = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()
    fea = open(os.path.join(D.REPO, "routes/gtu/platform/fea/README.md"), encoding="utf-8").read()
    assert f"{t4} с на 4 процессах; повтор на 1 процессе — {t1} с" in funnel
    assert f"за {t4} с на 4 процессах" in fea and f"повтор в 1 процесс — {t1} с" in fea
