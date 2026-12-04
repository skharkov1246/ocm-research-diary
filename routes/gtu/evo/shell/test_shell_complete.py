#!/usr/bin/env python3
"""Проверки досчёта пакета CalculiX v2 (make_jobs_evo_shell.py --complete-from) — pytest, без ccx и без AWS.

Решение владельца 04.12.2026: оставшиеся случаи пакета 941b досчитать в прежней постановке (hot_fit: false у каждого
случая досчёта), пакет остаётся однородным. Данные — собранные результаты aws/ccx2_20261204T041537Z-941b (125 случаев,
коммит cacb001) и verify_ccx_v2.json (216 случаев).

 1. Недосчитанные определяются верно: 91 (rear_lat 32, determinate 28, both_x 31 — FIXTURE: числа решения владельца),
    сверено вторым способом — обходом папок os.walk, а не glob; собранные + недосчитанные = все 216, без пересечения.
 2. У всех случаев досчёта hot_fit false (ключ случая; в остальном случай тот же, что в verify_ccx_v2.json); в файле —
    тоже; вход ccx случая досчёта держит в шаге 1 всю схему опор (прежняя постановка), без ключа — подгонку.
 3. Сторож части ≥ волны × наибольшее ccx.seconds собранных схем части + подготовка и запас раннера (пересчёт по файлам
    независимо от генератора), ≥ предела случая по коду (2 попытки ccx × 7200 с + запас вне ccx), ≤ 720 мин; запас вне ccx
    перекрывает сборку собранных и разбор по хронологии 941b (пересчёт своим пулом) с пятикратным запасом.
 4. Разбиение одно: каждый случай ровно в одной части, часть k mod N, N ≥ 10 (по умолчанию 16 = ⌈91 / 6⌉ — одна волна).
 5. shell_ccx.run_batch без ccx читает все 91 случай файла досчёта, каждый в одной части, части как в плане, до _one
    доходит hot_fit false.
 6. Сухое слияние: собранные 125 + фиктивные FIXTURE 91 → shell_report — 216 строк, каждый случай один раз, ошибок нет,
    по схемам 72, постановка по схеме одна (rear_lat и both_x — запертый рост, determinate — свободный), колонки прочности
    полны; повтор случая слияние ловит.
 7. Задания принимает runner.load_jobs; команда — как у пакета v2 (сетка fine, 6 × 10) по файлу досчёта с --locked-growth.
 8. Командная строка: план без записи и без процессов (код 0); --write пишет оба файла; --live — только с веткой, чистым
    git, совпадающими файлами и HEAD = origin/<ветка>; --regions — раннеру, и только с --complete-from --live; N < 10 — отказ.
 9. Отказы: смешанная постановка собранных, случай собран дважды, чужая метка.
10. Хронология частей прошлого прогона (пул по порядку) на придуманном примере; константы предела ccx и запаса раннера
    сверены с исходниками shell_ccx.py и runner.py.
11. Файлы досчёта в папке — ровно вывод генератора (--complete-from 941b --write), побайтно: порча max_min, команды или ключа
    hot_fit ловится и при запуске runner.py напрямую, мимо сверки --live (ревью 04.12.2026).
"""
import json
import math
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import pytest  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import make_jobs_evo_shell as MJ  # noqa: E402
import shell_ccx as SC  # noqa: E402
import shell_model as SM  # noqa: E402

RUN = MJ.RUN_941B
HAS_RUN = os.path.isdir(RUN) and any("ccx_result.json" in fs for _r, _d, fs in os.walk(RUN))
needs_run = pytest.mark.skipif(not HAS_RUN, reason="нет собранных результатов 941b в aws/")
EXPECT = {"total": 91, "rear_lat": 32, "determinate": 28, "both_x": 31}     # FIXTURE: решение владельца 04.12.2026

_PL = {}


def _plan():
    if "pl" not in _PL:
        _PL["pl"] = MJ.plan_complete([RUN])
    return _PL["pl"]


def _v2():
    with open(MJ.CASES_V2, encoding="utf-8") as f:
        return json.load(f)["cases"]


def _walk_results(d):
    """второй способ: os.walk по папкам случаев → {метка: результат}"""
    out = {}
    for root, _dirs, files in os.walk(d):
        if "ccx_result.json" in files:
            with open(os.path.join(root, "ccx_result.json"), encoding="utf-8") as f:
                out[os.path.basename(root)] = json.load(f)
    return out


# =========================================================================== 1. недосчитанные
@needs_run
def test_undone_cases_941b():
    pl = _plan()
    v2 = _v2()
    res = _walk_results(RUN)
    good = {t for t, r in res.items() if not r.get("error") and (r.get("ccx") or {}).get("rc") == 0
            and (r.get("ccx") or {}).get("freq_Hz")}
    assert len(v2) == 216 and len(good) == 125                                     # FIXTURE: 216 случаев, 125 собрано
    want = [c["tag"] for c in v2 if c["tag"] not in good]                          # порядок файла
    assert [c["tag"] for c in pl["left"]] == want
    assert pl["counts"] == EXPECT
    assert {s: sum(c["mounts"] == s for c in pl["left"]) for s in MJ.SCHEMES} == {k: v for k, v in EXPECT.items() if k != "total"}
    assert set(pl["ok"]) == good and not (set(pl["ok"]) & set(want)) and len(pl["ok"]) + len(want) == 216
    assert pl["bad"] == {} and pl["is_941b"]


# =========================================================================== 2. hot_fit false
@needs_run
def test_all_complete_cases_hot_fit_false(tmp_path, monkeypatch):
    pl = _plan()
    byt = {c["tag"]: c for c in _v2()}
    assert pl["left"] and all(c["hot_fit"] is False for c in pl["left"])
    for c in pl["left"]:
        assert {k: v for k, v in c.items() if k != "hot_fit"} == byt[c["tag"]]       # в остальном — тот же случай
    monkeypatch.setattr(MJ, "CASES_DONE", str(tmp_path / "cases.json"))
    monkeypatch.setattr(MJ, "JOBS_DONE", str(tmp_path / "jobs.json"))
    MJ.write_complete(pl)
    with open(tmp_path / "cases.json", encoding="utf-8") as f:
        disk = json.load(f)["cases"]
    assert len(disk) == 91 and all(c["hot_fit"] is False for c in disk)            # FIXTURE: 91 случай


@needs_run
def test_complete_case_inp_is_previous_posture(tmp_path):
    """вход ccx (грубая сетка — то же сборочное правило): у случая досчёта шаг 1 держит всю схему опор (запертый рост у
    rear_lat и both_x), как прогон 941b; без ключа hot_fit (умолчание после решения) — связи THERMAL_LOCK сняты"""
    pl = _plan()
    seen = set()
    for c in pl["left"]:
        if c["mounts"] in seen:
            continue
        seen.add(c["mounts"])
        p = SM.decode(c["genome"]) if c["kind"] == "elite" else SM.reference_params(c["variant"], c["reference"])
        model = SC.build_model(p, c["variant"], "coarse", None, cartridge=c.get("cartridge", "sleeve"))
        asm = SC.assemble(model, mounts=c["mounts"])
        prev = SC.write_inp(model, str(tmp_path / "a.inp"), asm, n_modes=3, statics=False, hot_fit=c["hot_fit"])
        dflt = SC.write_inp(model, str(tmp_path / "b.inp"), asm, n_modes=3, statics=False, hot_fit=None)
        assert prev["hot_fit"] is False and prev["step1_hold"] == asm["mount_hold"]
        lock = {k: v for k, v in SC.THERMAL_LOCK.get(c["mounts"], {}).items() if v}
        assert (dflt["step1_hold"] != prev["step1_hold"]) == bool(lock)              # determinate — одно и то же
    assert seen == set(MJ.SCHEMES)


# =========================================================================== 3. сторож
def _chain_end(ok_s, cases, n_parts, workers, extra):
    """свой пул (не генератора): части k mod n_parts, процессы берут случаи по порядку; собранный — ccx.seconds + extra,
    несобранный держит процесс до снятия → наибольший конец собранного, с"""
    worst = 0.0
    for p in range(n_parts):
        busy = [0.0] * workers
        for c in cases[p::n_parts]:
            i = min(range(workers), key=lambda j: busy[j])
            if busy[i] == math.inf:
                break
            busy[i] = busy[i] + ok_s[c["tag"]] + extra if c["tag"] in ok_s else math.inf
            worst = max(worst, busy[i]) if c["tag"] in ok_s else worst
    return worst


@needs_run
def test_watchdog_covers_worst_case():
    pl = _plan()
    byt = {c["tag"]: c for c in _v2()}
    res = _walk_results(RUN)                                                       # пересчёт по файлам, не по генератору
    tmax, first, prep = {}, {}, []
    for t, r in res.items():
        c, x = byt[t], r["ccx"]
        tmax[c["mounts"]] = max(tmax.get(c["mounts"], 0.0), float(x["seconds"]))
        first[c["pack"]] = max(first.get(c["pack"], 0.0), float(x["ccx_attempts"][0]["seconds"]))
        prep.append(float(x["seconds"]) - sum(float(a["seconds"]) for a in x["ccx_attempts"]))
    assert max(tmax.values()) == pytest.approx(3787.4)                             # FIXTURE: до 63 мин (README)
    over = MJ.SETUP_MIN + MJ.UPLOAD_RESERVE_MIN
    case_limit = MJ.CCX_ATTEMPTS * MJ.CCX_TIMEOUT_S + MJ.CASE_RESERVE_S            # предел случая по коду shell_ccx.run
    for p in pl["parts"]:
        cs = [byt[t] for t in p["tags"]]
        waves = math.ceil(len(cs) / MJ.WORKERS)
        need = waves * max(tmax[c["mounts"]] for c in cs) / 60.0 + over
        hard = waves * case_limit / 60.0 + over
        old = waves * max(first[c["pack"]] + MJ.CCX_TIMEOUT_S for c in cs) / 60.0 + over   # прежний предел (до ревью)
        assert p["waves"] == waves == 1
        assert p["max_min"] >= need and p["max_min"] >= MJ.DONE_MARGIN * (need - over) + over
        assert p["max_min"] >= hard > old and p["max_min"] <= MJ.MAX_MIN_RUNNER
    assert {p["max_min"] for p in pl["parts"]} == {264}                            # FIXTURE: 2 × 120 + 10 + 6 + 8 мин
    # запас вне ccx: сборка и вход (ccx.seconds − попытки) и разбор после ccx — по хронологии 941b своим пулом
    v2 = _v2()
    ok_s = {t: float(r["ccx"]["seconds"]) for t, r in res.items()}
    with open(MJ.JOBS_V2, encoding="utf-8") as f:
        jv2 = json.load(f)
    deadline = (max(j["max_min"] for j in jv2["jobs"]) - MJ.UPLOAD_RESERVE_MIN) * 60.0   # срок команды раннера в 941b
    n_past = jv2["partition"]["n_parts"]
    pb = pl["post_bound_s"]
    assert _chain_end(ok_s, v2, n_past, MJ.WORKERS, 0.0) <= deadline               # хронология согласна со сроком
    assert _chain_end(ok_s, v2, n_past, MJ.WORKERS, pb) <= deadline < _chain_end(ok_s, v2, n_past, MJ.WORKERS, 2 * pb)
    assert pl["prep_max_s"] == pytest.approx(max(prep), abs=0.05) and 0 < pb < 120  # FIXTURE: разбор ≲ 1 мин в среднем
    assert MJ.CASE_RESERVE_S >= 5 * (max(prep) + pb)
    e = pl["estimate"]
    assert e["case_limit_s"] == case_limit and e["post_bound_s"] == pb
    assert e["machine_h_upper"] == pytest.approx(sum(p["max_min"] for p in pl["parts"]) / 60.0, abs=0.01)
    assert e["machine_h_expected"] <= e["machine_h_at_max"] <= e["machine_h_upper"]


@needs_run
def test_case_reserve_guard(monkeypatch):
    """запас вне ccx меньше замеренного (сборка + разбор по хронологии) — план отказывает, а не пишет сторож без запаса"""
    monkeypatch.setattr(MJ, "CASE_RESERVE_S", 30)
    with pytest.raises(MJ.PlanError, match="CASE_RESERVE_S"):
        MJ.plan_complete([RUN])


# =========================================================================== 4. разбиение
@needs_run
def test_each_case_in_exactly_one_part():
    pl = _plan()
    n = pl["n_parts"]
    assert n == max(MJ.N_PARTS_MIN, math.ceil(91 / MJ.WORKERS)) == 16              # FIXTURE: ⌈91 / 6⌉
    tags = [t for p in pl["parts"] for t in p["tags"]]
    assert sorted(tags) == sorted(c["tag"] for c in pl["left"]) and len(set(tags)) == len(tags)
    for p in pl["parts"]:
        assert p["tags"] == [c["tag"] for k, c in enumerate(pl["left"]) if k % n == p["part"]]
        assert 1 <= p["cases"] <= MJ.WORKERS
    for bad in (9, 0, True, 92):
        with pytest.raises(MJ.PlanError):
            MJ.plan_complete([RUN], bad)
    pl12 = MJ.plan_complete([RUN], 12)
    assert sorted(t for p in pl12["parts"] for t in p["tags"]) == sorted(c["tag"] for c in pl["left"])
    assert pl12["estimate"]["waves_max"] == 2                                      # 8 случаев на часть → две волны


# =========================================================================== 5. run_batch без ccx
@needs_run
def test_run_batch_reads_all_complete_cases(monkeypatch, tmp_path):
    monkeypatch.setattr(SC, "run", lambda *a, **k: (_ for _ in ()).throw(AssertionError("ccx не вызывается")))
    pl = _plan()
    r = MJ.preflight_complete(pl)
    assert r["ok"] and r["read"] == 91 and r["each_once"] and r["parts_match"], r  # FIXTURE: 91 случай
    assert r["hot_fit"] == {"False": 91} and r["error"] is None
    monkeypatch.setattr(MJ, "CASES_DONE", str(tmp_path / "verify_ccx_v2_complete.json"))
    monkeypatch.setattr(MJ, "JOBS_DONE", str(tmp_path / "jobs.json"))
    MJ.write_complete(pl)                                                          # записанный файл — тем же читателем
    r2 = MJ.preflight_batch(MJ.CASES_DONE, pl["n_parts"])
    assert r2["ok"] and r2["read"] == 91 and r2["hot_fit"] == {"False": 91}


# =========================================================================== 6. сухое слияние
@needs_run
def test_merge_dry_run_gives_216():
    pl = _plan()
    m = MJ.merge_dry_run(pl)
    assert m["ok"] and m["rows"] == m["cases"] == 216 and m["each_once"], m       # FIXTURE: 125 + 91
    assert (m["collected"], m["fixture"], m["errors"]) == (125, 91, 0)
    assert m["by_scheme"] == {"rear_lat": 72, "determinate": 72, "both_x": 72}
    assert m["growth"] == {"rear_lat": ["locked"], "determinate": ["free"], "both_x": ["locked"]} and m["homogeneous"]
    assert m["groups"] == 3 and m["strength_full"] == m["strength_rows"] == 72


@needs_run
def test_fixture_result_marked_and_merge_catches_duplicate():
    pl = _plan()
    byt = {c["tag"]: c for c in pl["cases"]}
    t0 = sorted(pl["ok"])[0]
    tpl = {MJ._grp(byt[t0]): pl["ok"][t0][0], byt[t0]["mounts"]: pl["ok"][t0][0]}
    c = next(x for x in pl["left"] if x["mounts"] == byt[t0]["mounts"])
    r = MJ.fixture_result(c, tpl)
    assert r["fixture"].startswith("FIXTURE") and r["uid"] == c["uid"] and r["ccx"]["hot_fit"] is False
    assert r["ccx"]["growth"] == MJ.expected_growth(c["mounts"]) and pl["ok"][t0][0].get("fixture") is None   # шаблон цел
    dup = dict(pl, left=pl["left"] + [dict(byt[t0], hot_fit=False)])              # случай и собран, и «досчитан»
    m = MJ.merge_dry_run(dup)
    assert not m["ok"] and not m["each_once"] and m["rows"] == 217


# =========================================================================== 7. задания для раннера
@needs_run
def test_jobs_complete_valid_for_runner(tmp_path):
    sys.path.insert(0, os.path.dirname(MJ.RUNNER))
    import runner
    pl = _plan()
    fn = tmp_path / "jobs.json"
    fn.write_text(json.dumps(MJ.jobs_complete(pl), ensure_ascii=False), encoding="utf-8")
    jobs = runner.load_jobs(str(fn))
    assert len(jobs) == 16 and len({j.name for j in jobs}) == 16
    v2 = json.load(open(MJ.JOBS_V2, encoding="utf-8"))["jobs"][0]
    for k, j in enumerate(jobs):
        assert j.name == f"evo-shell-ccx2-rest-p{k:02d}" and j.max_min == pl["parts"][k]["max_min"]
        assert j.container == v2["container"] and list(j.container_setup) == v2["container_setup"]
        assert "--batch routes/gtu/evo/shell/verify_ccx_v2_complete.json" in j.command and "--locked-growth" in j.command
        assert f"--part {k} --n-parts 16 " in j.command and "--workers 6 --threads 10 --mesh fine" in j.command
        assert "--workers 6 --threads 10 --mesh fine" in v2["command"]              # те же процессы, потоки, сетка
    assert '"--locked-growth"' in open(SC.__file__, encoding="utf-8").read()       # флаг командной строки shell_ccx


# =========================================================================== 8. командная строка
def _cli_env(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(MJ, "CASES_DONE", str(tmp_path / "verify_ccx_v2_complete.json"))
    monkeypatch.setattr(MJ, "JOBS_DONE", str(tmp_path / "jobs_evo_shell_ccx_v2_complete.json"))
    monkeypatch.setattr(MJ.subprocess, "run", lambda cmd, **k: calls.append(cmd) or type("R", (), {"returncode": 0})())
    return calls


@needs_run
def test_complete_cli(tmp_path, monkeypatch, capsys):
    calls = _cli_env(tmp_path, monkeypatch)
    assert MJ.main(["--complete-from", RUN]) == 0 and list(tmp_path.iterdir()) == [] and calls == []
    out = capsys.readouterr().out
    assert "[досчитать] 91" in out and "сверка с 941b: совпадает" in out and "216 строк из 216" in out   # FIXTURE
    assert MJ.main(["--complete-from", RUN, "--n-parts", "9"]) == 2
    assert MJ.main(["--complete-from", RUN, "--islands"]) == 2
    assert MJ.main(["--complete-from", RUN, "--live"]) == 2 and calls == []        # без ветки
    assert MJ.main(["--complete-from", RUN, "--write"]) == 0
    assert sorted(p.name for p in tmp_path.iterdir()) == ["jobs_evo_shell_ccx_v2_complete.json", "verify_ccx_v2_complete.json"]
    monkeypatch.setattr(MJ, "git_dirty", lambda paths: ["routes/gtu/evo/shell/shell_ccx.py"])
    assert MJ.main(["--complete-from", RUN, "--live", "--branch", "b"]) == 2 and calls == []   # грязный git
    monkeypatch.setattr(MJ, "git_dirty", lambda paths: [])
    assert MJ.main(["--complete-from", RUN, "--n-parts", "12", "--live", "--branch", "b"]) == 2 and calls == []  # не тот план
    for remote in (None, "e3ac2b9"):                                               # FIXTURE: ветки нет / origin впереди
        monkeypatch.setattr(MJ, "git_pushed", lambda b, r=remote: ("3622c81", r))
        assert MJ.main(["--complete-from", RUN, "--live", "--branch", "b"]) == 2 and calls == []   # HEAD не запушен
    monkeypatch.setattr(MJ, "git_pushed", lambda b: ("3622c81", "3622c81"))         # FIXTURE: HEAD = origin/b
    assert MJ.main(["--complete-from", RUN, "--live", "--branch", "b"]) == 0
    assert len(calls) == 1 and calls[0][2:] == ["run", MJ.JOBS_DONE, "--live", "--branch", "b"]
    reg = "us-east-1,us-west-2,us-east-2,eu-north-1"                               # как у 941b (ledger.jsonl)
    assert MJ.main(["--complete-from", RUN, "--live", "--branch", "b", "--regions", reg]) == 0
    assert len(calls) == 2 and calls[1][2:] == ["run", MJ.JOBS_DONE, "--live", "--branch", "b", "--regions", reg]
    assert MJ.main(["--complete-from", RUN, "--regions", reg]) == 2                 # --regions без --live
    assert MJ.main(["--regions", reg, "--live", "--branch", "b"]) == 2 and len(calls) == 2   # не досчёт


# =========================================================================== 9. отказы
def _one_result(tmp_path, name, tag, mutate=None):
    """копия собранного результата случая tag в папку tmp_path/name/fine/tag (папку можно пополнять)"""
    src = next(os.path.join(r, "ccx_result.json") for r, _d, fs in os.walk(RUN)
               if os.path.basename(r) == tag and "ccx_result.json" in fs)
    with open(src, encoding="utf-8") as f:
        r = json.load(f)
    if mutate:
        mutate(r)
    d = tmp_path / name / "fine" / tag
    d.mkdir(parents=True)
    (d / "ccx_result.json").write_text(json.dumps(r, ensure_ascii=False), encoding="utf-8")
    return str(tmp_path / name)


@needs_run
def test_refusals(tmp_path):
    v2 = _v2()
    a = _one_result(tmp_path, "a", "c000_rear_lat")
    left, ok, bad, _ = MJ.undone([a], v2)
    assert list(ok) == ["c000_rear_lat"] and len(left) == 215 and bad == {}
    b = _one_result(tmp_path, "b", "c000_rear_lat")
    with pytest.raises(MJ.PlanError, match="дважды"):
        MJ.undone([a, b], v2)

    def fit(r):                                       # тот же случай в рабочей постановке — пакет стал бы смешанным
        r["ccx"].update(hot_fit=True, thermal_lock_step1={}, growth="hot_fit")
    with pytest.raises(MJ.PlanError, match="не прежняя"):
        MJ.undone([_one_result(tmp_path, "c", "c000_rear_lat", fit)], v2)
    with pytest.raises(MJ.PlanError, match="не из"):
        MJ.undone([a], [c for c in v2 if c["tag"] != "c000_rear_lat"])

    def err(r):
        r["ccx"]["rc"] = 1
    left, ok, bad, _ = MJ.undone([_one_result(tmp_path, "e", "c000_rear_lat", err)], v2)
    assert ok == {} and list(bad) == ["c000_rear_lat"] and len(left) == 216      # с ошибкой — в досчёт


@needs_run
def test_expect_guard_only_for_941b(tmp_path, monkeypatch):
    """сверка 91 / 32 / 28 / 31 — у папки 941b: подменённая папка с одним результатом под её именем — отказ; другая папка
    той же сверки не требует"""
    for t in ("c000_rear_lat", "c000_determinate", "c000_both_x"):                # время — по одному случаю каждой схемы
        fake = _one_result(tmp_path, "fake941b", t)
    pl = MJ.plan_complete([fake], 20)
    assert pl["counts"]["total"] == 213 and not pl["is_941b"] and "timeline" not in pl   # не 941b — без сверки
    monkeypatch.setattr(MJ, "RUN_941B", fake)
    with pytest.raises(MJ.PlanError, match="ожидалось"):
        MJ.plan_complete([fake], 20)


# =========================================================================== 10. хронология и константы
def test_timeline_synthetic():
    cases = [{"tag": t} for t in ("a", "b", "c", "d", "e")]                       # FIXTURE: придуманный пример
    tl = MJ.timeline_941b({"a": 10.0, "c": 5.0}, cases, n_parts_past=1, workers=2)
    # a: 0–10 (процесс 1); b: с 0, не кончился (процесс 2); c: 10–15 (процесс 1); d: с 15, не кончился; e не начат
    assert tl == {"b": (0.0, 15.0), "d": (15.0, 0.0)}


def test_constants_match_sources():
    src = open(SC.__file__, encoding="utf-8").read()
    assert f"timeout={MJ.CCX_TIMEOUT_S})" in src                                  # предел попытки ccx в shell_ccx.run
    assert "cover_retry=1" in src and MJ.CCX_ATTEMPTS == 2
    sys.path.insert(0, os.path.dirname(MJ.RUNNER))
    import inspect
    import runner
    assert inspect.signature(runner.build_userdata).parameters["upload_reserve_min"].default == MJ.UPLOAD_RESERVE_MIN
    assert inspect.signature(runner.load_jobs).parameters["max_job_min"].default == MJ.MAX_MIN_RUNNER


def test_default_plan_unchanged_by_complete_flag():
    """без --complete-from режим пакета v2 прежний: по умолчанию 12 частей"""
    assert MJ.N_PARTS_DEFAULT == 12 and MJ.plan(12, mesh_name=None)["n_parts"] == 12


# =========================================================================== 11. файлы на диске = генератор
@needs_run
def test_files_on_disk_match_generator(tmp_path, monkeypatch):
    """verify_ccx_v2_complete.json и jobs_evo_shell_ccx_v2_complete.json в папке — побайтно вывод --complete-from 941b
    --write (сверка --live генератора — та же; тест — и для запуска runner.py напрямую); смысловая сверка — для понятного отказа"""
    pl = _plan()
    for p in (MJ.CASES_DONE, MJ.JOBS_DONE):
        assert os.path.exists(p), f"нет {os.path.basename(p)} — make_jobs_evo_shell.py --complete-from … --write"
    with open(MJ.JOBS_DONE, encoding="utf-8") as f:
        jobs_disk = json.load(f)
    with open(MJ.CASES_DONE, encoding="utf-8") as f:
        cases_disk = json.load(f)["cases"]
    want = MJ.jobs_complete(pl)
    for k, (jd, jw) in enumerate(zip(jobs_disk["jobs"], want["jobs"])):
        assert jd == jw, f"задача {k}: файл не равен плану (max_min {jd.get('max_min')} против {jw['max_min']})"
    assert len(jobs_disk["jobs"]) == len(want["jobs"]) == 16                       # FIXTURE: 16 частей
    for k, (cd, cw) in enumerate(zip(cases_disk, pl["left"])):
        assert cd == cw, f"случай {k} ({cw['tag']}): файл не равен плану"
    assert len(cases_disk) == len(pl["left"]) == 91 and all(c.get("hot_fit") is False for c in cases_disk)  # FIXTURE
    disk = {os.path.basename(p): open(p, "rb").read() for p in (MJ.CASES_DONE, MJ.JOBS_DONE)}
    monkeypatch.setattr(MJ, "CASES_DONE", str(tmp_path / os.path.basename(MJ.CASES_DONE)))
    monkeypatch.setattr(MJ, "JOBS_DONE", str(tmp_path / os.path.basename(MJ.JOBS_DONE)))
    MJ.write_complete(pl)
    assert {n: (tmp_path / n).read_bytes() for n in disk} == disk                  # побайтно
