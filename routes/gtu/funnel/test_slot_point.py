"""Точка в пакете SGT-A05 KB7HE (задача A14, slot_point.py).

Проверки:
  1. точка KB7HE-3 - поля слота gtu_family_results.json (как funnel_space.target) и производные пределы правил уровня 1;
     funnel_space.target её не строит; регистрация меняет только кэш точек _TGT (LINEUPS, KV, FLEET воронки - те же);
  2. ключ "KB7HE-3": funnel_l1._rng_seed берёт целую часть 3 - зёрна те же, что у KV-3 (потоки парные только по зёрнам:
     исходный вариант другой - п. 7);
  3. CSV слияния L1 v3.6 -> концепция: загрузчик = merge_l1.load_csv_recs (второй способ); на прежнем отборе 50 - те же поля, что
     concept JSON, и та же концепция funnel_l1.scale_concept на KB7HE-3;
  4. набор: отбор 50 после повторного слияния ∪ рекуперативные после правила ресурса (на FIXTURE-правиле отсеянный выпадает),
     12 для локального счёта - вторым способом по CSV; пределы владельца (12 вариантов, 2 старта; весь набор - только на AWS);
  5. страж пинов: файлы задач L1 v3.6 и CalculiX не изменены, их пины = файлы ветки (кроме известного изменения
     gtu_family_results.json в L07 - поля точек KV-3 и KB7HE не менялись), отпечаток кода уровня 1 = файлу задач L1 v3.6, уровня 0 -
     PLAN_CODE_SHA полосы K (kv1_v23_summary.py, текст - без импорта);
  6. файл задач slot-kb7he-s0: пины = файлы, первая строка - сверка (копия с файлами ветки - проходит, изменённый файл - отказ до
     счёта), набор, смета - вторым способом, plan; замер аудитом open: машина читает только сверяемые файлы;
  7. slot_kb7he_local.json: сравнение той же моделью с KB7HE (L04, только цепочка L1 - уровень 1 воронки берёт eta_p с привязкой,
     L1raw - справочно), топливо, посадка (в допусках и отсеке - только допустимые), конец отбора мощности (пакет - shafts0 слота,
     варианты - правило funnel_l1.layout), тот же вариант на KV-3, контроль числа стартов (исходные варианты пересчитаны) -
     пересчитаны независимо; правило «в пределах ошибки модели» и посадка - на FIXTURE-строках у границ (в обе стороны, расход
     ровно на допуске); отчёт по строкам JSON повторяет JSON; строки и отчёт - одной редакцией slot_point.py; метки
     «предварительно, 2 старта»; пределы владельца в отчёте (старты, maxfev, поколения DE);
  8. счёт по вариантам: исключение одного варианта - строка error, остальные посчитаны, строки - в файл по мере счёта (FIXTURE);
     merge выхода AWS на FIXTURE и отказы (код выхода, набор, старты, maxfev, поколения DE, код машины, нет файла строк); число в
     пределах ошибки, в допусках и отсеке и сдвиг от числа стартов - вторым способом;
  9. числа раздела README = JSON: каждая ячейка таблицы и каждое число абзацев.
Придуманные числа - FIXTURE (правило 18). Счёт оптимизатора - только в замере аудитом (1 вариант, 1 старт, DE 1 поколение).
Запуск: python3 -m pytest -q -p no:cacheprovider test_slot_point.py"""
import csv
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(GTU))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import funnel_space as FS   # noqa: E402
import funnel_l1 as L1      # noqa: E402
import slot_point as SP     # noqa: E402

LOCAL = os.path.join(HERE, "slot_kb7he_local.json")
JOBS = os.path.join(HERE, "jobs_slot_kb7he.json")
CSV_PATH = os.path.join(HERE, "aws", "l1_v36", "funnel_l1_KV-3_m3805.csv")
VAL = os.path.join(GTU, "validation", "l1_on_oem_passports.json")
FAM = os.path.join(GTU, "gtu_family_results.json")
# страж: файлы задач L1 v3.6 и CalculiX (вершина 4e160ee) и известное изменение gtu_family_results.json (L07, a6643d6) после сборки
# jobs_l1_v36.json: поля точек (P_shaft_kW, G_air, EGT0, eta0, rpm0, PR0, pkg, shafts0, eta_gen) у всех слотов не менялись (сверено
# при сборке A14 по git show df41972 / a6643d6)
JOBS_V36_SHA = "01fc810210305d66ad64ba0bd2b85fe41850be6a83a2872bf0abc79f6ed51282"
JOBS_V36_FEA_SHA = "9bde4be82524466a5299db8d01ea7cc1fa5b39e5b538ee6e3ecadbecda6e4bee"
FAMILY_PIN_V36 = "d8a12888a1e5d62e4ea876238a333fb532fe04b968a69750c037e1ca39244472"
FAMILY_NOW = "81b207ccaa210bff635cf5271d6ce331d00e80ad6aadd3d75b791fc49dcc2b71"


def _sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def _load(p):
    return json.load(open(p, encoding="utf-8"))


def _slot():
    return next(s for s in _load(FAM)["slots"] if s["model"] == "SGT-A05 KB7HE" and s["variant"] == "генератор")


def _csv_rows():
    return {int(r["j"]): r for r in csv.DictReader(open(CSV_PATH, encoding="utf-8"))}


def _fmt(x, k):
    return f"{x:.{k}f}".replace(".", ",").replace("-", "−")


# =========================================================================== 1-2. точка и зёрна
def test_target_fields_equal_family_slot():
    s = _slot()
    FS._TGT.pop(SP.KEY, None)
    t = SP.register()
    assert t is FS._TGT[SP.KEY] and SP.register() is t                    # повторная регистрация - та же точка
    assert (t["P_shaft_kW"], t["P_kW"], t["G0"], t["EGT0"], t["eta0"], t["n_pkg"], t["pi0"]) == (
        float(s["P_shaft_kW"]), float(s["P_kW"]), float(s["G_air"]), float(s["EGT0"]), float(s["eta0"]), float(s["rpm0"]), float(s["PR0"]))
    assert (t["P_shaft_kW"], t["P_kW"], t["G0"], t["EGT0"], t["eta0"], t["n_pkg"], t["pi0"]) == (6058, 5800, 21.04, 520, 33.2, 14600, 14.4)
    assert [t["pkg_L"], t["pkg_W"], t["pkg_H"]] == s["pkg"] == [9.0, 2.7, 3.1]
    assert t["rotors0"] == 1 and s["shafts0"].startswith("single") and s["shafts0"] != "single"
    assert t["model"] == "SGT-A05 KB7HE" and t["variant"] == "генератор" and t["engine_kg0"] is None   # масса не опубликована
    assert "eta_gen" not in t and not s["eta_gen_src"].startswith("паспорт")   # КПД генератора - допущение, как у KV-3
    p = SP.point(t)
    assert p["soft_G"] == pytest.approx(21.04 * 1.2) and p["soft_G"] == pytest.approx(25.248)
    assert p["soft_EGT"] == 620.0 and (p["env_W"], p["env_H"]) == (2.7, 3.1) and p["env_L"] == pytest.approx(3.0)
    assert p["w_need_kJkg"] == pytest.approx(6058 / (21.04 * 1.2))
    # конец отбора мощности пакета - shafts0 слота (и паспорт fleet: power_take_off - cold end)
    assert s["shafts0"] == "single (single-shaft, cold end drive)" and p["drive_end0"] == "холодный" and s["shafts0"] in p["drive_end0_src"]
    fl = _load(SP.FLEET_FILE)
    kb = next(r for r in fl["records"] if r.get("model") == "SGT-A05 KB7HE")
    assert "cold end" in kb["extra"]["power_take_off"] and kb["shafts"] == s["shafts0"]


def test_output_end_rule_matches_funnel_l1_layout():
    """конец отбора мощности варианта в отчёте - то же правило, что эскиз funnel_l1.layout (текст исходника)"""
    src = open(os.path.join(HERE, "funnel_l1.py"), encoding="utf-8").read()
    m = re.search(r'output_end="([^"]+)" if c\["rotors"\] == 1 else "([^"]+)"', src)
    assert m and m.group(1).startswith("холодный") and m.group(2).startswith("горячий")
    assert SP.OUTPUT_END == {1: m.group(1).split()[0], 2: m.group(2).split()[0]} == {1: "холодный", 2: "горячий"}


def test_funnel_space_target_cannot_serve_and_register_is_memory_only():
    lineups, kv, fleet = json.dumps(FS.LINEUPS, ensure_ascii=False), dict(FS.KV), dict(FS.FLEET)
    FS._TGT.pop(SP.KEY, None)
    with pytest.raises(FS.LineupError):
        FS.target(SP.KEY)
    assert not any(m.startswith("SGT-A05") for m in FS.FLEET)               # паспорта SGT-A05 у target нет
    fam_before = _sha(FAM)
    SP.register()
    assert FS.target(SP.KEY)["model"] == "SGT-A05 KB7HE"                    # после регистрации - из кэша
    assert json.dumps(FS.LINEUPS, ensure_ascii=False) == lineups and FS.KV == kv and FS.FLEET == fleet and SP.KEY not in FS.KV
    assert _sha(FAM) == fam_before == FAMILY_NOW
    assert "blocks" not in sys.modules and "blocks._track" not in sys.modules  # _track - отдельным файлом, без пакета blocks


def test_rng_key_parsed_paired_with_kv3():
    for idx in (0, 47994, 199999):
        assert L1._rng_seed(idx, SP.KEY) == L1._rng_seed(idx, "KV-3") == [FS.SEED, idx, 3]
    assert SP.point()["rng_key_int"] == 3
    import numpy as np
    a = np.random.default_rng(L1._rng_seed(47994, SP.KEY) + [1]).uniform(size=5)
    b = np.random.default_rng(L1._rng_seed(47994, "KV-3") + [1]).uniform(size=5)
    assert (a == b).all()


# =========================================================================== 3. CSV -> концепция
def test_csv_loader_matches_merge_l1():
    import merge_l1 as M
    ours = SP.load_csv()
    theirs = {r["j"]: r for r in M.load_csv_recs(CSV_PATH)}
    assert len(ours) == len(theirs) == 3805
    for j in (0, 72, 333, 655, 912, 1669, 987, 3805 - 1):
        a, b = ours[j], theirs[j]
        for k in SP.SCALE_KEYS + ["feasible", "recup", "eta_el", "score", "t_cpu_s"]:
            assert a[k] == b[k] and type(a[k]) is type(b[k]), (j, k)


def test_concept_from_csv_round_trip_top50():
    recs = SP.load_csv()
    top = _load(SP.TOP50)["selected"]
    assert len(top) == 50
    SP.register()
    for s in top:
        c = SP.concept_from_csv(recs[s["j"]])
        for k in SP.SCALE_KEYS:
            assert c[k] == s["concept"][k] and type(c[k]) is type(s["concept"][k]), (s["j"], k)
        a = L1.scale_concept(s["concept"], SP.KEY, SP.N0, FS.SEED)
        b = L1.scale_concept(c, SP.KEY, SP.N0, FS.SEED)
        assert a == b, s["j"]
    assert set(SP.SCALE_KEYS) == {"idx", "case_arch"} | set(FS.CAT)


# =========================================================================== 4. набор
def test_design_set_union_and_life_rule():
    ds = SP.design_set()
    rem = _load(SP.REMERGE)
    rows = _csv_rows()
    sel = [r["j"] for r in sorted(rem["selected_after"], key=lambda r: r["div_rank"])]
    rej = {r["j"] for r in rem["rejected"]}
    recup = sorted(j for j, r in rows.items() if r["feasible"] == "1" and r["recup"] != "нет" and j not in rej)
    order = [x["j"] for x in ds["items"]]
    assert order[:50] == sel and set(order) == set(sel) | set(recup) and len(order) == len(set(order)) == 60
    assert (ds["n_top50_after"], ds["n_recup_feasible_before_life"], ds["n_recup_after_life"], ds["n_recup_in_top50"]) == (50, 23, 23, 13)
    assert all(rows[j]["turb"] == "О" for j in recup)                     # отсеяны по ресурсу только радиальные - рекуперативные целы
    assert ds["recup_turb"] == {"О": 23} and ds["recup_kind"] == {"печатный": 23}        # для текста README
    assert ds["life_rejected_turb"] == {"Р": len(rej)} == {"Р": 22} and all(rows[j]["turb"] == "Р" for j in rej)
    old = {s["j"] for s in _load(SP.TOP50)["selected"]}
    assert {x["j"] for x in ds["items"] if x["source"] == "csv"} == set(order) - old and ds["n_from_csv"] == 15
    assert {912, 1669, 987, 333, 655} <= set(order) - old and not ({3576, 3338, 2988, 1071, 330} & set(order))
    rest = order[50:]
    assert rest == sorted(rest, key=lambda j: (-float(rows[j]["eta_el"]), -float(rows[j]["score"]), j))
    for x in ds["items"]:
        assert x["kv3_aws"]["eta_el"] == float(rows[x["j"]]["eta_el"]) and x["kv3_aws"]["starts"] == 4


def test_design_set_life_rule_fixture(tmp_path, monkeypatch):
    """FIXTURE: рекуперативный вне отбора (j 232) объявлен отсеянным по ресурсу - выпадает из набора и из локальных"""
    rem = _load(SP.REMERGE)
    rem["rejected"].append(dict(j=232, reject_detail="FIXTURE: ресурс диска"))
    p = tmp_path / "remerge_FIXTURE.json"
    p.write_text(json.dumps(rem, ensure_ascii=False), encoding="utf-8")
    monkeypatch.setattr(SP, "REMERGE", str(p))
    ds = SP.design_set()
    assert 232 not in [x["j"] for x in ds["items"]] and ds["n_recup_rejected_life"] == 1 and ds["n"] == 59
    rem["rejected"].append(dict(j=72, reject_detail="FIXTURE: ресурс диска"))     # в отборе - отказ
    p.write_text(json.dumps(rem, ensure_ascii=False), encoding="utf-8")
    with pytest.raises(ValueError, match="отсеянные по ресурсу"):
        SP.design_set()


def test_local_set_top12_recup_by_kv3_eta():
    rows = _csv_rows()
    rej = {r["j"] for r in _load(SP.REMERGE)["rejected"]}
    rec = [(float(r["eta_el"]), float(r["score"]), j) for j, r in rows.items() if r["feasible"] == "1" and r["recup"] != "нет" and j not in rej]
    want = [j for _, _, j in sorted(rec, key=lambda t: (-t[0], -t[1], t[2]))][:12]
    assert [x["j"] for x in SP.local_set()] == want == [72, 585, 319, 326, 80, 550, 557, 655, 473, 767, 445, 64]
    assert SP.LOCAL_N == L1.LOCAL_MAX_VARIANTS == 12 and SP.LOCAL_STARTS == L1.LOCAL_MAX_STARTS == 2


def test_local_limits_refused(tmp_path, monkeypatch):
    called = []
    monkeypatch.setattr(SP, "scale_rows", lambda *a, **k: called.append(a) or [])
    monkeypatch.delenv("GTU_RUN_ID", raising=False)
    with pytest.raises(SystemExit, match="не больше 12 вариантов и 2 стартов"):
        SP.run_scale("local", str(tmp_path), 3, 200, 1)
    with pytest.raises(SystemExit, match="на машине AWS"):
        SP.run_scale("aws", str(tmp_path), 4, 200, 1)
    with pytest.raises(SystemExit, match="--only"):
        SP.run_scale("aws", str(tmp_path), 4, 200, 1, only=[72])
    with pytest.raises(SystemExit, match="maxfev не больше 200"):
        SP.run_scale("local", str(tmp_path), 2, 201, 1)                      # maxfev - не больше, чем у задачи AWS
    with pytest.raises(SystemExit, match="--only"):
        SP.run_scale("aws", str(tmp_path), 2, 201, 1, only=[72])
    assert called == []


def _fake_scale(bad_j, slow_j=None):
    """FIXTURE вместо funnel_l1.scale_variant: строка без счёта; bad_j - исключение, slow_j - позже других (порядок завершения)"""
    import time

    def f(jb):
        j = jb[0]
        if j == slow_j:
            time.sleep(1.0)
        if j == bad_j:
            raise RuntimeError("FIXTURE: сбой варианта")
        return dict(j=j, kv=jb[2], rotors=2, feasible=1, reject="", eta_el=36.0, G=22.0, EGT=400.0, dEGT=-120.0, n_rpm=14600.0,   # FIXTURE
                    L_env=2.5, W_env=2.0, H_env=2.0, starts=jb[5], score=5.0), dict(j=j)                                       # FIXTURE
    return f


@pytest.mark.parametrize("workers", [1, 2])
def test_scale_rows_variant_error_isolated_and_partial_file(tmp_path, monkeypatch, workers):
    """исключение одного варианта - строка reject "error" (без разбора), остальные посчитаны, порядок - как набор; строка каждого
    варианта дописывается в файл по мере счёта (при двух процессах - в порядке завершения)"""
    items = SP.local_set()[:4]
    js = [x["j"] for x in items]
    monkeypatch.setattr(L1, "_prep", lambda *a: None)
    monkeypatch.setattr(L1, "scale_variant", _fake_scale(bad_j=js[1], slow_j=js[0]))
    part = tmp_path / "rows_FIXTURE.partial.jsonl"
    got = SP.scale_rows(items, 1, 5, workers=workers, partial=str(part))
    assert [r["j"] for r, _ in got] == js
    bad = got[1]
    assert bad[1] is None and bad[0]["reject"] == "error" and bad[0]["feasible"] == 0 and "RuntimeError: FIXTURE" in bad[0]["reject_detail"]
    assert all(r["reject"] == "" and d == {"j": r["j"]} for k, (r, d) in enumerate(got) if k != 1)
    lines = [json.loads(ln) for ln in part.read_text(encoding="utf-8").splitlines()]
    assert sorted(x["j"] for x in lines) == sorted(js) and len(lines) == 4
    if workers == 2:
        assert lines[-1]["j"] == js[0]                                          # медленный вариант дописан последним


def test_run_scale_writes_error_row_and_removes_partial(tmp_path, monkeypatch):
    """счёт закончен - файл строк с строкой error, частичный файл удалён; отчёт: ошибка - недопустим, без посадки и сравнения"""
    monkeypatch.delenv("GTU_RUN_ID", raising=False)
    monkeypatch.setattr(L1, "_prep", lambda *a: None)
    monkeypatch.setattr(L1, "scale_variant", _fake_scale(bad_j=585))
    p, doc = SP.run_scale("local", str(tmp_path), 2, 200, 1)
    assert os.path.basename(p) == "slot_kb7he_rows_KB7HE-3_s2.json" and sorted(os.listdir(tmp_path)) == [os.path.basename(p)]
    r = next(x for x in doc["rows"] if x["j"] == 585)
    assert r["reject"] == "error" and r["feasible"] == 0
    rep = SP.report(_load(p), "local")
    d = next(x for x in rep["designs"] if x["j"] == 585)
    assert d["compare"] is None and d["fit"] is None and rep["summary"]["n_error"] == 1
    assert rep["summary"]["feasible"] == 11 and rep["summary"]["fit_all"] == 11


# =========================================================================== 5. страж пинов
def test_pinned_files_unchanged_guard():
    import funnel_l0 as L0
    jv = os.path.join(HERE, "jobs_l1_v36.json")
    jf = os.path.join(HERE, "jobs_l1_v36_fea.json")
    assert (_sha(jv), _sha(jf)) == (JOBS_V36_SHA, JOBS_V36_FEA_SHA)
    d, f = _load(jv), _load(jf)
    fam = "routes/gtu/gtu_family_results.json"
    for pins in (d["input"]["code_sha256"], f["input"]["code_sha256"]):
        for p, h in pins.items():
            now = _sha(os.path.join(REPO, *p.split("/")))
            assert now == (FAMILY_NOW if p == fam else h), p
    assert d["input"]["code_sha256"][fam] == FAMILY_PIN_V36
    assert L1.code_sha() == d["input"]["l1_code_sha"]
    src = open(os.path.join(GTU, "process", "kv1_v23_summary.py"), encoding="utf-8").read()
    m = re.search(r'^PLAN_CODE_SHA = "([0-9a-f]{16})"$', src, re.M)
    assert m and L0.code_sha() == m.group(1)                              # полоса K: план воронки на этом коде уровня 0
    assert not SP.JOB_NAME.startswith("l1-v36-")                         # сводка полосы K считает задачи l1-v36-*
    jb = _load(JOBS)
    assert jb["input"]["code_sha256"][fam] == FAMILY_NOW                  # у A14 - текущий gtu_family_results.json


# =========================================================================== 6. файл задач
def _probe(root, first):
    return subprocess.run(["bash", "-c", first + "\necho FIXTURE-счёт-начат"], cwd=root, capture_output=True, text=True)


def test_job_file_pins_match_files_and_refuse_changed(tmp_path):
    import make_jobs_l0 as J0
    import make_jobs_l1 as MJ
    jb = _load(JOBS)
    pins = jb["input"]["code_sha256"]
    want = ([f"routes/gtu/funnel/{f}" for f in MJ.v36_pin_files()] + list(MJ.V36_DATA_PIN) +
            ["routes/gtu/process/blocks/_track.py", "routes/gtu/fleet/gtu_fleet_sgta05.json", "routes/gtu/funnel/slot_point.py",
             "routes/gtu/funnel/aws/l1_v36/funnel_l1_top50_KV-3_m3805.json", "routes/gtu/funnel/aws/l1_v36/funnel_l1_KV-3_m3805.csv",
             "routes/gtu/funnel/l1_v36_fea_life_remerge.json"])
    assert list(pins) == want and "routes/gtu/funnel/l0_aws_v3e/funnel_l0_select_KV-3_n200000.json" not in pins
    assert SP.pins() == pins and SP.estimate(SP.design_set()) == jb["estimate"]     # файл задач = текущая сборка
    for p, h in pins.items():
        assert h == _sha(os.path.join(REPO, *p.split("/"))), p
    assert jb["input"]["l1_code_sha"] == L1.code_sha() and jb["input"]["branch"] == SP.BRANCH
    assert [j["name"] for j in jb["jobs"]] == ["slot-kb7he-s0"] and jb["defaults"]["instance_type"] == "c7a.16xlarge"
    assert jb["defaults"]["pip"] == J0.PIP and jb["defaults"]["python"] == "3.12"
    first, second = jb["jobs"][0]["command"].split("\n")[:2]
    assert first == J0.pin_check_line(pins, who=SP.PIN_WHO, remake="slot_point.py jobs")
    assert second == ('python routes/gtu/funnel/slot_point.py scale --set aws --starts 4 --maxfev 200 --workers "$NPROC" '
                      '--out "$GTU_OUT"')
    assert jb["jobs"][0]["command"].endswith("exit $rc")
    ds = SP.design_set()
    assert jb["input"]["designs"]["j"] == [x["j"] for x in ds["items"]] and jb["input"]["designs"]["n"] == 60
    assert jb["plan_check"]["exit_code"] == 0 and any(ln.startswith("[задача] slot-kb7he-s0:") for ln in jb["plan_check"]["lines"])
    # смета вторым способом: самый долгий вариант набора на KV-3 (CSV) × 1,5, одна волна на 64 ядрах, подготовка 5 + выгрузка 1 мин
    rows = _csv_rows()
    tmax = max(float(rows[j]["t_cpu_s"]) for j in jb["input"]["designs"]["j"])
    e = jb["estimate"]
    mm = 5.0 + tmax * 1.5 / 60 + 1.0
    assert e["machine_min"] == round(mm, 1) and e["waves"] == 1 and e["max_min"] == max(30, math.ceil(5.0 + 2 * tmax * 1.5 / 60 + 10))
    assert e["usd"]["spot_alt"] == round(mm / 60 * 0.748, 3) and 0.15 <= e["usd"]["total_expected"] <= 0.30
    assert e["upper_bound_usd"] == round((1.4206 + 30 * 0.08 / 730 + 0.005) * (e["max_min"] + 10) / 60, 2)
    # копия с файлами ветки - сверка проходит; изменённый файл - отказ до счёта
    root = tmp_path / "repo"
    for p in pins:
        dst = root / p
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(os.path.join(REPO, *p.split("/")), dst)
    ok = _probe(root, first)
    assert ok.returncode == 0 and "FIXTURE-счёт-начат" in ok.stdout, ok.stdout + ok.stderr
    for rel in ("routes/gtu/funnel/slot_point.py", "routes/gtu/process/blocks/_track.py", "routes/gtu/fleet/gtu_fleet_sgta05.json",
                "routes/gtu/funnel/l1_v36_fea_life_remerge.json", "routes/gtu/gtu_family_results.json"):
        v = root / rel
        keep = v.read_bytes()
        v.write_bytes(keep + b"\n")                                    # FIXTURE: другой файл
        bad = _probe(root, first)
        assert bad.returncode == 1 and "FIXTURE-счёт-начат" not in bad.stdout and "slot_point.py jobs" in bad.stdout, rel
        v.write_bytes(keep)
    assert _probe(root, first).returncode == 0


AUDIT = r"""
import json, os, runpy, sys
repo, out, script = os.path.realpath(sys.argv[1]), sys.argv[2], sys.argv[3]
seen = set()
def hook(ev, args):
    if ev == "open" and args and isinstance(args[0], (str, bytes, os.PathLike)):
        p = os.path.realpath(os.fsdecode(args[0]))
        if p.startswith(repo + os.sep) and os.sep + "__pycache__" + os.sep not in p:
            seen.add(os.path.relpath(p, repo).replace(os.sep, "/"))
sys.addaudithook(hook)
sys.argv = [script] + sys.argv[4:]
sys.path.insert(0, os.path.dirname(script))
try:
    runpy.run_path(script, run_name="__main__")
finally:
    json.dump(sorted(seen), open(out, "w"))
"""


def test_machine_reads_only_pinned_files(tmp_path):
    """замер аудитом open (FIXTURE-прогон: 1 вариант, 1 старт, DE 1 поколение, COBYLA 5): команда машины читает из репозитория
    только сверяемые файлы; из набора L1 v3.6 не читается только паспорт Taurus 60 (точка KV-3 не строится)"""
    a = tmp_path / "audit.py"
    a.write_text(AUDIT, encoding="utf-8")
    out = tmp_path / "opened.json"
    env = {k: v for k, v in os.environ.items() if not k.startswith("AWS_") and k != "GTU_RUN_ID"}
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONPYCACHEPREFIX"] = str(tmp_path / "pycache_FIXTURE")
    r = subprocess.run([sys.executable, "-B", str(a), REPO, str(out), os.path.join(HERE, "slot_point.py"), "scale", "--set", "aws",
                        "--only", "72", "--starts", "1", "--maxfev", "5", "--de-gens", "1", "--out", str(tmp_path / "o")],
                       cwd=tmp_path, env=env, capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    got = set(json.loads(out.read_text()))
    pins = set(_load(JOBS)["input"]["code_sha256"])
    assert got <= pins, sorted(got - pins)
    assert pins - got == {"routes/gtu/fleet/gtu_fleet_taurus60.json"}
    rows = _load(tmp_path / "o" / "slot_kb7he_rows_KB7HE-3_s1.json")
    assert [x["j"] for x in rows["rows"]] == [72] and rows["de_gens"] == 1 and rows["kv"] == SP.KEY


# =========================================================================== 7. локальный итог
def _ref():
    d = _load(VAL)
    recs = {r["passport"]["id"]: r for r in d["records"]}
    out = {}
    for ch in ("L1", "L1raw"):
        ids = [i for i in d["summary"][ch]["independent"]["ids"] if i != "sgta05:KB7HE"]
        err = [recs[i]["chains"][ch]["d_eta_pp"] for i in ids]

        def sd(x):
            m = sum(x) / len(x)
            return math.sqrt(sum((v - m) ** 2 for v in x) / (len(x) - 1))
        drop = max(range(len(err)), key=lambda k: abs(err[k]))
        out[ch] = dict(eta=recs["sgta05:KB7HE"]["chains"][ch]["eta_iface_pct"], n=len(err),
                       thr=[2 * math.sqrt(2) * sd(err), 2 * math.sqrt(2) * sd([v for k, v in enumerate(err) if k != drop])])
    return out


def test_l04_reference_and_sd_convention():
    ref = _ref()
    assert ref["L1"]["eta"] == pytest.approx(35.902, abs=5e-4) and ref["L1raw"]["eta"] == pytest.approx(34.685, abs=5e-4)
    got = SP.l04_reference()
    assert got["compared_chain"] == "L1" and SP.CMP_CHAIN == "L1"
    c = got["chains"]["L1"]
    assert c["eta_iface_pct"] == ref["L1"]["eta"] and c["band"]["n"] == ref["L1"]["n"] == 6 and "sgta05:KB7HE" not in c["ids"]
    assert c["two_sqrt2_sd"] == pytest.approx(ref["L1"]["thr"], rel=1e-12)
    assert c["without_max_abs"]["dropped"] == "sgt100:MD5.7" and c["without_max_abs"]["n"] == 5 and c["field"] == "eta_p"
    # L1raw - только справочно: КПД варианта без привязки не считался, порогов этой цепочки в отчёте нет
    r = got["chains"]["L1raw"]
    assert r["eta_iface_pct"] == ref["L1raw"]["eta"] and r["field"] == "eta_p_model" and "two_sqrt2_sd" not in r and "справочно" in r["use"]
    assert got["chain_spread_pp"] == pytest.approx(ref["L1"]["eta"] - ref["L1raw"]["eta"], abs=1e-12)
    # пары цепочек L04 строгие: calibrated - L1 (eta_p), raw - L1raw (eta_p_model)
    src = open(os.path.join(GTU, "validation", "l1_on_oem_passports.py"), encoding="utf-8").read()
    assert ('CLAIM_CHAIN = (("calibrated", "eff_el_calibrated_pct", "L1"), ("raw", "eff_el_raw_pct", "L1raw"))') in src
    # уровень 1 воронки: осевые турбины без shift - привязка ax_shift() (как L1)
    l1src = open(os.path.join(HERE, "funnel_l1.py"), encoding="utf-8").read()
    calls = re.findall(r"ML\.ax_turbine\(([^\n]*)\)", l1src)
    assert len(calls) == 2 and not any("shift" in x for x in calls)
    # соглашение о ско (выборочное, n − 1) - то же, что в итоге L04 на полной выборке independent
    d = _load(VAL)
    recs = {r["passport"]["id"]: r for r in d["records"]}
    s = d["summary"]["L1"]["independent"]
    x = [recs[i]["chains"]["L1"]["d_eta_pp"] for i in s["ids"]]
    assert SP._band(x)["sd"] == pytest.approx(s["d_eta_pp"]["sd"], rel=1e-12)


def test_compare_row_within_rule_fixture():
    """правило «в пределах ошибки модели» на границах (цепочка L1): |разность| между 2 ско и 2·√2 ско первой выборки - в пределах
    (2·√2), выше 2·√2 ско обеих выборок - вне, в обе стороны; топливо и разность к KV-3 - по определению; расход ровно на мягком
    допуске - в допуске; два ротора - частота по построению и горячий конец отбора (у пакета холодный), один ротор - наоборот;
    конец отбора в all_ok не входит (строки - FIXTURE)"""
    ref, got = _ref(), SP.l04_reference()
    pt = SP.point()
    x = dict(j=0, idx=0, arch="FIXTURE", niche="FIXTURE", source="csv", in_top50_after=False, div_rank_after=None, recup=True,
             kv3_aws=dict(eta_el=36.0))                                                           # FIXTURE
    e0, (t1, t2) = ref["L1"]["eta"], ref["L1"]["thr"]
    assert t2 < t1 / math.sqrt(2) < t1                                                           # 2 ско первой < её 2·√2 ско
    for dl, want in ((0.5 * (t1 / math.sqrt(2) + t1), True), (-0.5 * (t1 / math.sqrt(2) + t1), True), (1.01 * t1, False),
                     (-1.01 * t1, False), (0.99 * t1, True), (-0.99 * t1, True)):
        row = dict(j=0, rotors=2, feasible=1, eta_el=e0 + dl, G=20.0, EGT=560.0, dEGT=40.0, n_rpm=15000.0,     # FIXTURE
                   L_env=2.5, W_env=2.0, H_env=2.0)                                                           # FIXTURE
        r = SP.compare_row(row, x, got, pt)
        assert r["fit"]["all_ok"] and r["fit"]["EGT_margin_K"] == 60.0 and r["kb7he"]["n_out_rpm"] == 14600.0   # выхлоп +40 K - в допуске
        c = r["compare"]
        assert set(c) == {"d_eta_vs_L1_pp", "fuel_vs_L1_pct", "within_model_error_L1", "d_eta_kb7he_minus_kv3_pp"}   # L1raw - нет
        assert c["within_model_error_L1"] is want, dl
        assert c["d_eta_vs_L1_pp"] == pytest.approx(dl, abs=6e-4)
        assert c["fuel_vs_L1_pct"] == pytest.approx((e0 / (e0 + dl) - 1) * 100, abs=6e-3)
        assert c["d_eta_kb7he_minus_kv3_pp"] == pytest.approx(e0 + dl - 36.0, abs=6e-4)
        assert r["kb7he"]["output_end"] == "горячий" and r["fit"]["drive_end_ok"] is False and r["fit"]["rpm_trivial"] is True
    row = dict(j=0, rotors=2, feasible=1, eta_el=36.0, G=pt["soft_G"], EGT=pt["soft_EGT"], dEGT=100.0, n_rpm=15000.0,        # FIXTURE
               L_env=pt["env_L"], W_env=pt["env_W"], H_env=pt["env_H"])                                               # FIXTURE
    f = SP.compare_row(row, x, got, pt)["fit"]
    assert f["G_ok"] and f["EGT_ok"] and f["L_ok"] and f["W_ok"] and f["H_ok"] and f["all_ok"]                # ровно на пределе - в допуске
    row = dict(row, G=pt["soft_G"] * (1 + 1e-9))                                                                   # FIXTURE
    assert not SP.compare_row(row, x, got, pt)["fit"]["G_ok"]
    row = dict(j=0, rotors=1, feasible=0, eta_el=30.0, G=30.0, EGT=650.0, dEGT=130.0, n_rpm=15000.0, L_env=3.5, W_env=2.0, H_env=2.0)  # FIXTURE
    r = SP.compare_row(row, x, got, pt)
    assert r["compare"] is None and r["kb7he"]["n_out_rpm"] == 15000.0                             # один ротор - частота газогенератора
    assert (r["fit"]["G_ok"], r["fit"]["EGT_ok"], r["fit"]["L_ok"], r["fit"]["rpm_ok"], r["fit"]["all_ok"]) == (False, False, False, False, False)
    assert r["kb7he"]["output_end"] == "холодный" and r["fit"]["drive_end_ok"] is True and r["fit"]["rpm_trivial"] is False
    row = dict(row, n_rpm=14600.0, G=20.0, EGT=560.0, L_env=2.5)                                                    # FIXTURE
    assert SP.compare_row(row, x, got, pt)["fit"]["all_ok"] is True
    err = dict(j=0, kv=SP.KEY, feasible=0, reject="error", reject_detail="FIXTURE: сбой", starts=2)                 # FIXTURE
    r = SP.compare_row(err, x, got, pt)
    assert r["fit"] is None and r["compare"] is None and r["kb7he"]["output_end"] is None


def _concepts_j(j, kv="KV-3"):
    """исходный вариант j на kv двумя путями вторым способом: AWS L1 v3.6 (evaluate_variant без c0) и scale_variant (scale_concept)"""
    top = {s["j"]: s for s in _load(SP.TOP50)["selected"]}
    s = top[j]
    L1._prep(SP.N0, FS.SEED, kv)
    a = FS.apply_case(FS.concept(int(s["idx"]), SP.N0, kv, FS.SEED), s["concept"]["case_arch"])
    b = L1.scale_concept(s["concept"], kv, SP.N0, FS.SEED)
    return a, b


def test_local_json_compare_recomputed_independently():
    doc = _load(LOCAL)
    assert doc["status"] == "предварительно, 2 старта" and "предварительно, 2 старта" in doc["title"] and doc["kind"] == "local"
    assert doc["rows_meta"]["starts"] == 2 and doc["rows_meta"]["maxfev"] == 200 and doc["rows_meta"]["de_gens"] is None
    assert doc["rows_meta"]["code"]["l1_code_sha"] == L1.code_sha()
    # строки посчитаны той же редакцией slot_point.py, что собрала отчёт (отпечаток снят до счёта)
    assert doc["rows_meta"]["code"]["slot_point_sha256"] == doc["inputs"]["routes/gtu/funnel/slot_point.py"]
    assert [d["j"] for d in doc["designs"]] == [72, 585, 319, 326, 80, 550, 557, 655, 473, 767, 445, 64]
    ref, s, rows = _ref(), _slot(), _csv_rows()
    soft_g, soft_t = s["G_air"] * 1.2, s["EGT0"] + 100.0
    W, H, L = s["pkg"][1], s["pkg"][2], s["pkg"][0] / 3
    pkg_end = "холодный" if "cold end" in s["shafts0"] else None
    n_ok, n_fit, n_mism, n_fit_mism = 0, 0, 0, 0
    for d in doc["designs"]:
        k = d["kb7he"]
        r = rows[d["j"]]
        assert d["kv3_aws"]["eta_el"] == float(r["eta_el"]) and d["kv3_aws"]["G"] == float(r["G"])
        assert k["n_out_rpm"] == (s["rpm0"] if k["rotors"] == 2 else k["n_rpm"])
        assert k["output_end"] == {1: "холодный", 2: "горячий"}[k["rotors"]]
        f = d["fit"]
        assert f["G_ok"] == (k["G"] <= soft_g) and f["EGT_ok"] == (k["EGT"] <= soft_t)
        assert (f["W_ok"], f["H_ok"], f["L_ok"]) == (k["W_env"] <= W, k["H_env"] <= H, k["L_env"] <= L + 1e-12)
        assert f["all_ok"] == (f["G_ok"] and f["EGT_ok"] and f["W_ok"] and f["H_ok"] and f["L_ok"] and f["rpm_ok"])
        assert f["G_margin_pct"] == pytest.approx((soft_g - k["G"]) / soft_g * 100, abs=0.006)
        assert f["drive_end_ok"] == (k["output_end"] == pkg_end) and f["rpm_trivial"] == (k["rotors"] == 2)
        n_mism += f["drive_end_ok"] is False
        if not k["feasible"]:
            assert d["compare"] is None
            continue
        n_ok += 1
        n_fit += f["all_ok"]
        n_fit_mism += f["all_ok"] and f["drive_end_ok"] is False
        c, e = d["compare"], k["eta_el"]
        dl = e - ref["L1"]["eta"]
        assert set(c) == {"d_eta_vs_L1_pp", "fuel_vs_L1_pct", "within_model_error_L1", "d_eta_kb7he_minus_kv3_pp"}
        assert c["d_eta_vs_L1_pp"] == pytest.approx(dl, abs=6e-4)
        assert c["fuel_vs_L1_pct"] == pytest.approx((ref["L1"]["eta"] / e - 1) * 100, abs=6e-3)
        assert c["within_model_error_L1"] == (abs(dl) <= ref["L1"]["thr"][0] or abs(dl) <= ref["L1"]["thr"][1])
        assert c["d_eta_kb7he_minus_kv3_pp"] == pytest.approx(e - float(r["eta_el"]), abs=6e-4)
    sm = doc["summary"]
    ok = [d for d in doc["designs"] if d["compare"]]
    assert sm["feasible"] == n_ok == len(ok) and sm["n"] == 12 and sm["n_error"] == 0 and sm["compared_chain"] == "L1"
    assert sm["eta_el_pct"] == [min(d["kb7he"]["eta_el"] for d in ok), max(d["kb7he"]["eta_el"] for d in ok)]
    assert sm["within_model_error_L1"] == sum(1 for d in ok if abs(d["kb7he"]["eta_el"] - ref["L1"]["eta"]) <= ref["L1"]["thr"][0])
    assert sm["fit_all"] == n_fit and sm["drive_end_mismatch"] == n_mism and sm["drive_end_mismatch_fit_all"] == n_fit_mism
    assert sm["output_end"] == {"горячий": 12} and sm["rpm_trivial"] == 12 and sm["drive_end0"] == pkg_end
    assert not any(k.endswith("L1raw_pp") or k.endswith("L1raw_pct") or k.endswith("L1raw") for k in sm)
    # контроль числа стартов: числа - из контроля и строки CSV AWS, исходные варианты пересчитаны вторым способом
    u = doc["starts_control"]
    assert "understates" not in doc
    cl, ca = u["control_local"], u["control_aws"]
    assert (ca["eta_el"], ca["score"], ca["starts"]) == (float(rows[72]["eta_el"]), float(rows[72]["score"]), 4) == (37.264, 5.0307, 4)
    assert (cl["eta_el"], cl["score"], cl["starts"], cl["maxfev"]) == (36.374, 5.0701, 2, 200)
    assert cl["score"] > ca["score"] and cl["eta_el"] < ca["eta_el"]                           # оценка выше, КПД ниже
    for w in (_fmt(cl["score"], 3), _fmt(ca["score"], 3), _fmt(cl["eta_el"], 2), _fmt(ca["eta_el"], 2), "направление сдвига КПД",
              "не известно", "scale_concept", "evaluate_variant"):
        assert w in u["note"], w
    a, b = _concepts_j(72)
    diff = {}
    for k in sorted(set(a) | set(b)):
        if k == "repair" or a.get(k) == b.get(k):
            continue
        if isinstance(a.get(k), float) and abs(a[k] - b[k]) < 1e-6 * max(1, abs(a[k])):
            continue
        diff[k] = [a.get(k), b.get(k)]
    assert set(diff) == set(u["start_concept_diff"]) == {"nt", "lt", "phit"}
    for k, (x0, x1) in diff.items():
        assert u["start_concept_diff"][k] == pytest.approx([x0, x1], abs=1e-6)
    assert "nt 1 и 2" in u["note"] and "lt 1,575 и 1,476" in u["note"] and "phit 0,526 и 0,553" in u["note"]
    assert any("нет данных" in x for x in doc["caveats"]) and any("вердикта" in x for x in doc["caveats"])
    assert any("холодный" in x and "горячий - 12" in x and "12 из 12" in x for x in doc["caveats"])
    blob = json.dumps(doc, ensure_ascii=False)
    assert "занижа" not in blob and "L1raw_pp" not in blob and "fuel_vs_L1raw" not in blob


def test_local_json_reproduced_by_report():
    """отчёт slot_point.report по строкам, восстановленным из JSON (поля kb7he - столбцы строки уровня 1), повторяет JSON: проверенное
    выше независимым пересчётом и есть то, что пишет код; отказы - другой код, другая точка, вне предела владельца, отладочный счёт"""
    doc = _load(LOCAL)
    rows = [{k: v for k, v in d["kb7he"].items() if k not in ("n_out_rpm", "output_end")} for d in doc["designs"]]
    got = SP.report(dict(doc["rows_meta"], kv=SP.KEY, rows=rows), "local")
    for k in ("summary", "designs", "point", "reference", "design_set", "starts_control", "status", "title", "caveats", "method", "scope",
              "rule_within", "set_rule"):
        assert json.loads(json.dumps(got[k], ensure_ascii=False)) == doc[k], k
    bad = dict(doc["rows_meta"], kv=SP.KEY, rows=rows)
    bad["code"] = dict(bad["code"], l1_code_sha="0" * 16)                    # FIXTURE: другой код уровня 1
    with pytest.raises(ValueError, match="другим кодом уровня 1"):
        SP.report(bad, "local")
    with pytest.raises(ValueError, match="не той точки"):
        SP.report(dict(doc["rows_meta"], kv="KV-3", rows=rows), "local")
    for over in (dict(starts=3), dict(maxfev=201), dict(de_gens=1)):           # FIXTURE: вне предела владельца / отладочный счёт
        with pytest.raises(ValueError, match="вне предела владельца или отладочный"):
            SP.report(dict(doc["rows_meta"], kv=SP.KEY, rows=rows, **over), "local")


# =========================================================================== 8. merge выхода AWS (FIXTURE)
def _fixture_aws(tmp_path, rows_over=None, **over):
    jb = _load(JOBS)
    js = jb["input"]["designs"]["j"]
    rows = [dict(j=j, rotors=2, feasible=1, reject="", eta_el=30.0 + 0.01 * k, score=5.0, G=20.0, EGT=500.0, dEGT=-20.0,   # FIXTURE
                 n_rpm=15000.0, L_env=2.5, W_env=2.0, H_env=2.0) for k, j in enumerate(js)]                                # FIXTURE
    for k, ro in (rows_over or {}).items():
        rows[k] = ro if ro.get("reject") == "error" else dict(rows[k], **ro)
    doc = dict(title="FIXTURE: выход машины slot-kb7he-s0", kind="aws", kv=SP.KEY, starts=4, maxfev=200, de_gens=None,
               code=dict(slot_point_sha256=jb["input"]["code_sha256"]["routes/gtu/funnel/slot_point.py"],
                         l1_code_sha=jb["input"]["l1_code_sha"]), rows=rows)
    done = dict(run_id="FIXTURE-run", job="slot-kb7he-s0", exit_code=0, phase="done")
    for k, v in over.items():
        (done if k in done else doc)[k] = v
    d = tmp_path / "in"
    d.mkdir(exist_ok=True)
    (d / "_DONE.json").write_text(json.dumps(done), encoding="utf-8")
    (d / "slot_kb7he_rows_KB7HE-3_s4.json").write_text(json.dumps(doc, ensure_ascii=False), encoding="utf-8")
    return d


def test_merge_aws_fixture(tmp_path):
    """FIXTURE-выход машины: два варианта выше KB7HE и один ниже больше чем на 2·√2 ско, один недопустимый, но в допусках и отсеке,
    одна ошибка счёта; число в пределах ошибки, в допусках и отсеке и сдвиг от числа стартов (против slot_kb7he_local.json) -
    вторым способом"""
    js = _load(JOBS)["input"]["designs"]["j"]
    over = {1: dict(eta_el=50.0), 2: dict(eta_el=50.0), 3: dict(eta_el=20.0),                                       # FIXTURE
            4: dict(feasible=0, reject="U_comp1"),                                                                    # FIXTURE
            5: dict(j=js[5], kv=SP.KEY, feasible=0, reject="error", reject_detail="FIXTURE: сбой", starts=4)}      # FIXTURE
    d = _fixture_aws(tmp_path, rows_over=over)
    out = tmp_path / "out"
    doc = SP.merge(str(d), str(out))
    assert sorted(os.listdir(out)) == ["_DONE.json", "slot_kb7he_results.json", "slot_kb7he_rows_KB7HE-3_s4.json"]
    assert doc["kind"] == "aws" and doc["status"] == "оценка уровня 1, 4 старта (AWS)" and doc["summary"]["n"] == 60
    assert [x["j"] for x in doc["designs"]] == js
    ref, s = _ref(), _slot()
    rows = _load(d / "slot_kb7he_rows_KB7HE-3_s4.json")["rows"]
    feas = [r for r in rows if r["feasible"]]
    sm = doc["summary"]
    assert sm["feasible"] == len(feas) == 58 and sm["n_error"] == 1
    assert sm["within_model_error_L1"] == sum(1 for r in feas if abs(r["eta_el"] - ref["L1"]["eta"]) <= ref["L1"]["thr"][0]) == 55
    fit = [r for r in feas if r["G"] <= s["G_air"] * 1.2 and r["EGT"] <= s["EGT0"] + 100 and r["L_env"] <= s["pkg"][0] / 3]
    assert sm["fit_all"] == len(fit) == 58                                    # недопустимый в допусках и отсеке не считается
    x4 = doc["designs"][4]
    assert x4["fit"]["all_ok"] and not x4["kb7he"]["feasible"] and x4["compare"] is None
    assert doc["designs"][5]["fit"] is None and doc["designs"][5]["kb7he"]["reject"] == "error"
    x0 = doc["designs"][0]
    assert x0["compare"]["d_eta_vs_L1_pp"] == pytest.approx(30.0 - ref["L1"]["eta"], abs=6e-4)
    assert x0["fit"]["all_ok"] and x0["kb7he"]["n_out_rpm"] == 14600.0
    assert "understates" not in doc and "starts_control" not in doc and _load(out / "slot_kb7he_results.json")["summary"] == sm
    # сдвиг от числа стартов: AWS минус локально на тех же 12 вариантах
    loc = {x["j"]: x["kb7he"] for x in _load(LOCAL)["designs"]}
    by = {r["j"]: r for r in rows}
    e = doc["starts_effect"]
    assert e["starts"] == [2, 4] and e["n"] == len(loc) == 12 and [p["j"] for p in e["pairs"]] == [j for j in js if j in loc]
    want = {j: by[j]["eta_el"] - loc[j]["eta_el"] for j in loc if by[j]["feasible"] and loc[j]["feasible"]}
    got = {p["j"]: p["d_eta_el_pp"] for p in e["pairs"] if p["d_eta_el_pp"] is not None}
    assert set(got) == set(want) and all(got[j] == pytest.approx(want[j], abs=6e-4) for j in want)
    assert e["n_eta_up"] == sum(1 for v in want.values() if v > 0) and e["n_eta_down"] == sum(1 for v in want.values() if v < 0)
    assert all(p["d_score"] == pytest.approx(5.0 - loc[p["j"]]["score"], abs=6e-5) for p in e["pairs"] if p["j"] != js[5])


def test_merge_starts_effect_needs_same_level1_code(tmp_path):
    loc = _load(LOCAL)
    loc["rows_meta"]["code"]["l1_code_sha"] = "0" * 16                                # FIXTURE: другой код уровня 1
    p = tmp_path / "local_FIXTURE.json"
    p.write_text(json.dumps(loc, ensure_ascii=False), encoding="utf-8")
    rows = _load(_fixture_aws(tmp_path) / "slot_kb7he_rows_KB7HE-3_s4.json")
    designs = _load(LOCAL)["designs"]                                                 # те же 12 вариантов: без проверки кода n было бы 12
    assert SP.starts_effect(designs, rows, LOCAL)["n"] == len(designs) == SP.LOCAL_N  # тот же код - пары есть
    got = SP.starts_effect(designs, rows, str(p))
    assert got["n"] == 0 and "другим кодом уровня 1" in got["note"] and "pairs" not in got
    got = SP.starts_effect(designs, rows, str(tmp_path / "нет_FIXTURE.json"))
    assert got["n"] == 0 and got["note"] == "нет нет_FIXTURE.json"


@pytest.mark.parametrize("over,msg", [(dict(exit_code=1), "код выхода"), (dict(job="l1-v36-m0"), "задача"),
                                      (dict(starts=2), "стартов"), (dict(kind="local"), "aws"),
                                      (dict(maxfev=5), "maxfev 5, нужно 200"), (dict(de_gens=1), "поколений DE"),
                                      (dict(code=dict(slot_point_sha256="0" * 64, l1_code_sha="0" * 16)), "код машины")])
def test_merge_aws_fixture_refusals(tmp_path, over, msg):
    d = _fixture_aws(tmp_path, **over)
    with pytest.raises(ValueError, match=msg):
        SP.merge(str(d), str(tmp_path / "out"))
    assert not (tmp_path / "out" / "slot_kb7he_results.json").exists()


def test_merge_aws_fixture_missing_design(tmp_path):
    d = _fixture_aws(tmp_path)
    p = d / "slot_kb7he_rows_KB7HE-3_s4.json"
    doc = _load(p)
    doc["rows"] = doc["rows"][:-1]
    p.write_text(json.dumps(doc, ensure_ascii=False), encoding="utf-8")
    with pytest.raises(ValueError, match="набор строк не тот"):
        SP.merge(str(d), str(tmp_path / "out"))


def test_merge_aws_fixture_unfinished_machine(tmp_path):
    """машина остановлена до конца счёта: файла строк нет, есть частичный - отказ с его именем"""
    d = _fixture_aws(tmp_path, exit_code=124)
    (d / "slot_kb7he_rows_KB7HE-3_s4.json").rename(d / "slot_kb7he_rows_KB7HE-3_s4.partial.jsonl")     # FIXTURE
    with pytest.raises(ValueError, match="partial.jsonl"):
        SP.merge(str(d), str(tmp_path / "out"))
    (d / "_DONE.json").write_text(json.dumps(dict(job="slot-kb7he-s0", exit_code=0)), encoding="utf-8")   # FIXTURE
    with pytest.raises(ValueError, match="нет файла строк .* счёт не закончен"):
        SP.merge(str(d), str(tmp_path / "out"))


# =========================================================================== 9. README
README = os.path.join(HERE, "README.md")
NUM = re.compile(r"(?<![\w.:/−+-])[−+]?\d+(?:,\d+)?(?![\w.])")      # число текста (не часть имени: KB7HE-3, L04, v3.6, c7a.16xlarge)


def _section(path=None):
    t = open(path or README, encoding="utf-8").read()
    a = t.index("## Точка в пакете SGT-A05 KB7HE (A14)")
    b = t.index("\n## Файлы", a)
    assert t[b + 1:].startswith("## Файлы") and "\n## " not in t[a + 3:b]  # раздел - сразу перед «Файлы»
    return t, t[a:b]


def _sg(x, k):
    s = _fmt(x, k)
    return s if s.startswith("−") else "+" + s


def _readme_expected(doc, jb):
    """ожидаемые строки таблицы и фрагменты абзацев раздела - из JSON, своим форматированием (второй способ, не код README)"""
    import make_jobs_l0 as J0
    sm, pt, ds = doc["summary"], doc["point"], doc["design_set"]
    l1, l1r = doc["reference"]["chains"]["L1"], doc["reference"]["chains"]["L1raw"]
    table = []
    for x in doc["designs"]:
        k, c = x["kb7he"], x["compare"]
        p = x["niche"].split("|")
        cells = [str(x["j"]), str(x["idx"]), f"{p[1]}, {p[6]}, {p[7]}", _fmt(x["kv3_aws"]["eta_el"], 2)]
        if c:
            cells += [_fmt(k["eta_el"], 2), _sg(c["d_eta_vs_L1_pp"], 2), _sg(c["fuel_vs_L1_pct"], 2)]
        else:
            cells += ["недопустим: " + ", ".join(k["reject"].split("|")), "—", "—"]
        cells += [_fmt(k["G"], 2), _fmt(k["EGT"], 0), " × ".join(_fmt(k[a], 2) for a in ("L_env", "W_env", "H_env")),
                  "да" if k["feasible"] and x["fit"]["all_ok"] else "нет"]
        table.append("| " + " | ".join(cells) + " |")
    bad = [x for x in doc["designs"] if not x["compare"]]
    codes = []
    for x in bad:
        codes += [c for c in x["kb7he"]["reject"].split("|") if c not in codes]
    sc = doc["starts_control"]
    cl, ca = sc["control_local"], sc["control_aws"]
    diff = ", ".join(f"{k} {v[0]} и {v[1]}" if isinstance(v[0], int) else f"{k} {_fmt(v[0], 3)} и {_fmt(v[1], 3)}"
                     for k, v in sc["start_concept_diff"].items())
    e = jb["estimate"]
    n_csv = ds["n_from_csv"]
    frag = [
        f"вал {pt['P_shaft_kW']:.0f} кВт, {pt['P_kW']:.0f} кВт на клеммах, воздух {_fmt(pt['G0'], 2)} кг/с, выхлоп {pt['EGT0']:.0f} °C, "
        f"КПД {_fmt(pt['eta0'], 1)} %, вал пакета {pt['n_pkg']:.0f} об/мин, π {_fmt(pt['pi0'], 1)}, пакет {_fmt(pt['pkg_L'], 1)} × "
        f"{_fmt(pt['pkg_W'], 1)} × {_fmt(pt['pkg_H'], 1)} м, одновальный, отбор мощности — {pt['drive_end0']} конец",
        "Целая часть ключа — 3, поэтому зёрна",
        f"расход до {_fmt(pt['soft_G'], 2)} кг/с (+{round((pt['soft_G'] / pt['G0'] - 1) * 100)} %), выхлоп до {pt['soft_EGT']:.0f} °C "
        f"(+{pt['soft_EGT'] - pt['EGT0']:.0f} K), отсек {_fmt(pt['env_W'], 1)} × {_fmt(pt['env_H'], 1)} × {_fmt(pt['env_L'], 1)} м",
        f"Отбор {ds['n_top50_after']} после повторного слияния L1 v3.6",
        f"их {ds['n_recup_feasible_before_life']} до правила ресурса и {ds['n_recup_after_life']} после",
        f"правило отсеяло {len(ds['life_rejected'])} варианта, у всех турбина радиальная), {ds['n_recup_in_top50']} из них уже в отборе "
        f"{ds['n_top50_after']} — всего {ds['n']} вариантов. Концепции {n_csv} вариантов ({len(ds['added_after'])} вошедших в отбор после "
        f"повторного слияния и {n_csv - len(ds['added_after'])} рекуперативных вне отбора)",
        f"на прежних {ds['n_top50_after']} сборка из CSV",
        f"{L1.LOCAL_MAX_VARIANTS} вариантов, {L1.LOCAL_MAX_STARTS} старта; maxfev {doc['rows_meta']['maxfev']} — как у задачи AWS",
        f"Взяты {sm['n']} лучших рекуперативных по КПД на клеммах KV-3 (AWS, {ca['starts']} старта). KV-3 — тот же вариант на Taurus "
        f"60 GS из CSV слияния L1 v3.6 (AWS, {ca['starts']} старта)",
        f"Допустимы по всем правилам уровня 1 на точке KB7HE — {sm['feasible']} из {sm['n']}; из них в допусках и отсеке",
        f"столбец «в допусках и отсеке») — {sm['fit_all']} (оценка по правилам воронки",
        f"Недопустимых {len(bad)}: расход выше мягкого допуска (`soft_G`) — у "
        f"{sum(1 for x in bad if 'soft_G' in x['kb7he']['reject'].split('|'))}; у части ещё "
        + ", ".join(f"`{c}`" for c in codes if c != "soft_G") + " (коды правил уровня 1, столбец reject). Это итог "
        f"{doc['rows_meta']['starts']} стартов и исходного варианта `scale_concept`; окончательно — задача AWS ({ca['starts']} старта).",
        f"КПД на клеммах {_fmt(sm['eta_el_pct'][0], 2)}–{_fmt(sm['eta_el_pct'][1], 2)} %. KB7HE той же моделью, цепочка L1 — "
        f"{_fmt(l1['eta_iface_pct'], 2)} % (ошибка цепочки на паспорте самого KB7HE {_sg(l1['d_eta_pp_self'], 2)} п. п.); L1raw — "
        f"{_fmt(l1r['eta_iface_pct'], 2)} % ({_sg(l1r['d_eta_pp_self'], 2)} п. п.) — справочно: разброс цепочек на KB7HE "
        f"{_fmt(l1['eta_iface_pct'] - l1r['eta_iface_pct'], 2)} п. п.",
        f"Разность «вариант минус KB7HE» по L1: {_fmt(sm['d_eta_vs_L1_pp'][0], 2)}…{_fmt(sm['d_eta_vs_L1_pp'][1], 2)} п. п.; топливо при "
        f"той же мощности на клеммах (eta_KB7HE / eta − 1, минус — меньше топлива): {_fmt(sm['fuel_vs_L1_pct'][0], 2)}…"
        f"{_fmt(sm['fuel_vs_L1_pct'][1], 2)} %.",
        f"выборка independent без KB7HE — {l1['band']['n']} точек; без точки с наибольшей ошибкой, {l1['without_max_abs']['dropped']}, — "
        f"{l1['without_max_abs']['n']}): 2·√2 ско — {_fmt(l1['two_sqrt2_sd'][0], 2)} и {_fmt(l1['two_sqrt2_sd'][1], 2)} п. п.",
        f"Разность в пределах ошибки модели — {sm['within_model_error_L1']} из {sm['feasible']}"
        + (" (у всех допустимых): преимущество по топливу этой оценкой не доказано."
           if sm["within_model_error_L1"] == sm["feasible"] else "."),
        f"Тот же вариант на KB7HE-3 против KV-3 (допустимые): {_fmt(sm['d_eta_kb7he_minus_kv3_pp'][0], 2)}…"
        f"{_fmt(sm['d_eta_kb7he_minus_kv3_pp'][1], 2)} п. п. — это не только разница точек: у KB7HE-3 — {doc['rows_meta']['starts']} "
        f"старта и исходный вариант `scale_concept`, у KV-3 — {ca['starts']} старта и концепция уровня 0.",
        f"Контроль — j {cl['j']} на KV-3 (`scale_variant`, {cl['starts']} старта): оценка {_fmt(cl['score'], 3)}, КПД на клеммах "
        f"{_fmt(cl['eta_el'], 2)} % против {_fmt(ca['score'], 3)} и {_fmt(ca['eta_el'], 2)} % у AWS — оценка "
        f"{'выше' if cl['score'] > ca['score'] else 'ниже'}, КПД {'ниже' if cl['eta_el'] < ca['eta_el'] else 'выше'}: оптимизатор "
        f"максимизирует оценку, а исходные варианты разные (AWS и `scale_concept`: {diff}); число стартов контроль не выделяет, "
        "направление сдвига КПД не известно",
        "(тот же исходный вариант, старты 0 и 1 с теми же зёрнами)",
        f"расход {_fmt(sm['G_pct_of_G0'][0], 1)}–{_fmt(sm['G_pct_of_G0'][1], 1)} % паспортного, выхлоп {_fmt(sm['EGT_C'][0], 0)}–"
        f"{_fmt(sm['EGT_C'][1], 0)} °C ({_fmt(sm['dEGT_K'][0], 0)}…{_fmt(sm['dEGT_K'][1], 0)} K к паспорту)",
        f"Габарит с обвязкой: длина {_fmt(sm['env_L_m'][0], 2)}–{_fmt(sm['env_L_m'][1], 2)} м, ширина {_fmt(sm['env_W_m'][0], 2)}–"
        f"{_fmt(sm['env_W_m'][1], 2)} м, высота {_fmt(sm['env_H_m'][0], 2)}–{_fmt(sm['env_H_m'][1], 2)} м.",
        f"у пакета KB7HE — {pt['drive_end0']} (shafts0 слота: «{_slot()['shafts0']}»)",
        ", ".join(f"{k} — {v}" for k, v in sm["output_end"].items()) + f". С другого конца, чем у пакета, — {sm['drive_end_mismatch']} из "
        f"{sm['n']}, в том числе {sm['drive_end_mismatch_fit_all']} из {sm['fit_all']} в допусках и отсеке",
        f"Частота вала отбора у двухроторных ({sm['rpm_trivial']}) равна частоте вала пакета",
        f"`slot-kb7he-s0` (c7a.16xlarge спот, запасной c7i.16xlarge), {jb['input']['designs']['n']} вариантов × {jb['input']['starts']} "
        f"старта на KB7HE-3, одна волна на {J0.VCPU} ядрах",
        f"сверяет sha256 {len(jb['input']['code_sha256'])} файлов",
        "Taurus 60 из набора v3.6 не читает). "
        f" Смета (оценка): самый долгий вариант набора на KV-3 {e['t_cpu_s_kv3']['max']:.0f} с × "
        f"{_fmt(e['safety'], 1)}, машина {_fmt(e['machine_min'], 1)} мин, ожидаемо {_fmt(e['usd']['total_expected'], 2)} долл., верхняя "
        f"граница раннера {_fmt(e['upper_bound_usd'], 2)} долл.; `runner.py plan` без ключей — код {jb['plan_check']['exit_code']}.",
        f"`slot_kb7he_rows_{SP.KEY}_s{jb['input']['starts']}.partial.jsonl`",
        f"`merge` проверяет набор, код машины, {jb['input']['starts']} старта, maxfev {jb['input']['maxfev']} и число поколений DE",
        "уровня 1", "у KV-3 в L1 v3.6 — концепция уровня 0)", "уровень 1 воронки", f"предварительно, {doc['rows_meta']['starts']} старта",       # названия уровней воронки, метка счёта
        f"отбор {ds['n_top50_after']}, CSV слияния",
        f"python3 slot_point.py local --workers 2 # {sm['n']} рекуперативных, {doc['rows_meta']['starts']} старта -> slot_kb7he_local.json "
        f"({doc['rows_meta']['timing']['elapsed_s'] / 60:.0f} мин на {doc['rows_meta']['workers']} процессах)",
    ]
    return table, frag


def test_readme_numbers_equal_json():
    """каждая строка таблицы и каждое число абзацев раздела = JSON (фрагменты - своим форматированием); каждое число раздела лежит
    внутри строки таблицы или проверенного фрагмента - непроверенных чисел нет"""
    t, s = _section()
    doc, jb = _load(LOCAL), _load(JOBS)
    table, frag = _readme_expected(doc, jb)
    rows = [ln for ln in s.split("\n") if re.match(r"^\| \d+ \| \d+ \|", ln)]
    assert rows == table, [(a, b) for a, b in zip(rows, table) if a != b] or (len(rows), len(table))
    assert all(ln.count("|") == 12 for ln in rows)                            # «|» кодов отказа не рвут таблицу
    flat = " ".join(s.split())
    cover = [False] * len(flat)
    for ln in table:
        k = flat.find(ln)
        assert k >= 0, ln
        cover[k:k + len(ln)] = [True] * len(ln)
    for f in frag:
        f = " ".join(f.split())
        k = flat.find(f)
        assert k >= 0, f
        while k >= 0:
            cover[k:k + len(f)] = [True] * len(f)
            k = flat.find(f, k + 1)
    loose = [(m.group(), flat[max(0, m.start() - 40):m.end() + 20]) for m in NUM.finditer(flat) if not all(cover[m.start():m.end()])]
    assert loose == [], loose
    assert "оценка" in s and "предварительно, 2 старта" in s and "нет данных" in s and "той же моделью" in s
    assert "занижа" not in s and "к L1raw" not in s and "обеим цепочкам" not in s       # L1raw - не сравнение; число стартов - без направления
    files = t[t.index("\n## Файлы"):t.index("\n## Запуск")]
    frows = [ln for ln in files.split("\n") if ln.startswith("| `")]
    assert frows[-2].startswith("| `slot_point.py`, `test_slot_point.py`") and frows[-1].startswith("| `slot_kb7he_local.json`, `jobs_slot_kb7he.json`")
    assert (f"A14: локальный итог ({doc['summary']['n']} рекуперативных на KB7HE-3, предварительно, {doc['rows_meta']['starts']} старта) "
            f"и задача AWS `slot-kb7he-s0` ({jb['input']['designs']['n']} вариантов × {jb['input']['starts']} старта;") in frows[-1]
    assert NUM.findall(frows[-2]) == [str(doc["design_set"]["n_top50_after"])] and "(отбор 50 после повторного слияния" in frows[-2]
