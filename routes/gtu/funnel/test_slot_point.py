"""Точка в пакете SGT-A05 KB7HE (задача A14, slot_point.py).

Проверки:
  1. точка KB7HE-3 - поля слота gtu_family_results.json (как funnel_space.target) и производные пределы правил уровня 1;
     funnel_space.target её не строит; регистрация меняет только кэш точек _TGT (LINEUPS, KV, FLEET воронки - те же);
  2. ключ "KB7HE-3": funnel_l1._rng_seed берёт целую часть 3 - зёрна те же, что у KV-3 (парные потоки);
  3. CSV слияния L1 v3.6 -> концепция: загрузчик = merge_l1.load_csv_recs (второй способ); на прежнем отборе 50 - те же поля, что
     concept JSON, и та же концепция funnel_l1.scale_concept на KB7HE-3;
  4. набор: отбор 50 после повторного слияния ∪ рекуперативные после правила ресурса (на FIXTURE-правиле отсеянный выпадает),
     12 для локального счёта - вторым способом по CSV; пределы владельца (12 вариантов, 2 старта; весь набор - только на AWS);
  5. страж пинов: файлы задач L1 v3.6 и CalculiX не изменены, их пины = файлы ветки (кроме известного изменения
     gtu_family_results.json в L07 - поля точек KV-3 и KB7HE не менялись), отпечаток кода уровня 1 = файлу задач L1 v3.6, уровня 0 -
     PLAN_CODE_SHA полосы K (kv1_v23_summary.py, текст - без импорта);
  6. файл задач slot-kb7he-s0: пины = файлы, первая строка - сверка (копия с файлами ветки - проходит, изменённый файл - отказ до
     счёта), набор, смета - вторым способом, plan; замер аудитом open: машина читает только сверяемые файлы;
  7. slot_kb7he_local.json: сравнение той же моделью с KB7HE (L04), топливо, посадка, тот же вариант на KV-3 - пересчитаны
     независимо; правило «в пределах ошибки модели» и посадка - на FIXTURE-строках у границ; отчёт по строкам JSON повторяет JSON;
     строки и отчёт - одной редакцией slot_point.py; метки «предварительно, 2 старта»;
  8. merge выхода AWS на FIXTURE и отказы (код выхода, набор, старты, код машины);
  9. числа раздела README = JSON.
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
    assert called == []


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
    for ch in ("L1", "L1raw"):
        c = got["chains"][ch]
        assert c["eta_iface_pct"] == ref[ch]["eta"] and c["band"]["n"] == ref[ch]["n"] == 6 and "sgta05:KB7HE" not in c["ids"]
        assert c["two_sqrt2_sd"] == pytest.approx(ref[ch]["thr"], rel=1e-12)
        assert c["without_max_abs"]["dropped"] == "sgt100:MD5.7" and c["without_max_abs"]["n"] == 5
    # соглашение о ско (выборочное, n − 1) - то же, что в итоге L04 на полной выборке independent
    d = _load(VAL)
    recs = {r["passport"]["id"]: r for r in d["records"]}
    for ch in ("L1", "L1raw"):
        s = d["summary"][ch]["independent"]
        x = [recs[i]["chains"][ch]["d_eta_pp"] for i in s["ids"]]
        assert SP._band(x)["sd"] == pytest.approx(s["d_eta_pp"]["sd"], rel=1e-12)


def test_compare_row_within_rule_fixture():
    """правило «в пределах ошибки модели» на границах: |разность| между 2 ско и 2·√2 ско первой выборки - в пределах (2·√2), выше
    2·√2 ско обеих выборок - вне; топливо и разность к KV-3 - по определению (строки - FIXTURE)"""
    ref, got = _ref(), SP.l04_reference()
    pt = SP.point()
    x = dict(j=0, idx=0, arch="FIXTURE", niche="FIXTURE", source="csv", in_top50_after=False, div_rank_after=None, recup=True,
             kv3_aws=dict(eta_el=36.0))                                                           # FIXTURE
    for ch in ("L1", "L1raw"):
        e0, (t1, t2) = ref[ch]["eta"], ref[ch]["thr"]
        assert t2 < t1 / math.sqrt(2) < t1                                                       # 2 ско первой < её 2·√2 ско
        for dl, want in ((0.5 * (t1 / math.sqrt(2) + t1), True), (-0.5 * (t1 / math.sqrt(2) + t1), True), (1.01 * t1, False),
                         (0.99 * t1, True)):
            row = dict(j=0, rotors=2, feasible=1, eta_el=e0 + dl, G=20.0, EGT=560.0, dEGT=40.0, n_rpm=15000.0,     # FIXTURE
                       L_env=2.5, W_env=2.0, H_env=2.0)                                                           # FIXTURE
            r = SP.compare_row(row, x, got, pt)
            assert r["fit"]["all_ok"] and r["fit"]["EGT_margin_K"] == 60.0 and r["kb7he"]["n_out_rpm"] == 14600.0   # выхлоп +40 K - в допуске
            c = r["compare"]
            assert c[f"within_model_error_{ch}"] is want, (ch, dl)
            assert c[f"d_eta_vs_{ch}_pp"] == pytest.approx(dl, abs=6e-4)
            assert c[f"fuel_vs_{ch}_pct"] == pytest.approx((e0 / (e0 + dl) - 1) * 100, abs=6e-3)
            assert c["d_eta_kb7he_minus_kv3_pp"] == pytest.approx(e0 + dl - 36.0, abs=6e-4)
    row = dict(j=0, rotors=1, feasible=0, eta_el=30.0, G=30.0, EGT=650.0, dEGT=130.0, n_rpm=15000.0, L_env=3.5, W_env=2.0, H_env=2.0)  # FIXTURE
    r = SP.compare_row(row, x, got, pt)
    assert r["compare"] is None and r["kb7he"]["n_out_rpm"] == 15000.0                             # один ротор - частота газогенератора
    assert (r["fit"]["G_ok"], r["fit"]["EGT_ok"], r["fit"]["L_ok"], r["fit"]["rpm_ok"], r["fit"]["all_ok"]) == (False, False, False, False, False)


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
    n_ok = 0
    for d in doc["designs"]:
        k = d["kb7he"]
        r = rows[d["j"]]
        assert d["kv3_aws"]["eta_el"] == float(r["eta_el"]) and d["kv3_aws"]["G"] == float(r["G"])
        assert k["n_out_rpm"] == (s["rpm0"] if k["rotors"] == 2 else k["n_rpm"])
        f = d["fit"]
        assert f["G_ok"] == (k["G"] <= soft_g) and f["EGT_ok"] == (k["EGT"] <= soft_t)
        assert (f["W_ok"], f["H_ok"], f["L_ok"]) == (k["W_env"] <= W, k["H_env"] <= H, k["L_env"] <= L + 1e-12)
        assert f["all_ok"] == (f["G_ok"] and f["EGT_ok"] and f["W_ok"] and f["H_ok"] and f["L_ok"] and f["rpm_ok"])
        assert f["G_margin_pct"] == pytest.approx((soft_g - k["G"]) / soft_g * 100, abs=0.006)
        if not k["feasible"]:
            assert d["compare"] is None
            continue
        n_ok += 1
        c, e = d["compare"], k["eta_el"]
        for ch in ("L1", "L1raw"):
            dl = e - ref[ch]["eta"]
            assert c[f"d_eta_vs_{ch}_pp"] == pytest.approx(dl, abs=6e-4)
            assert c[f"fuel_vs_{ch}_pct"] == pytest.approx((ref[ch]["eta"] / e - 1) * 100, abs=6e-3)
            assert c[f"within_model_error_{ch}"] == (abs(dl) <= ref[ch]["thr"][0] or abs(dl) <= ref[ch]["thr"][1])
        assert c["d_eta_kb7he_minus_kv3_pp"] == pytest.approx(e - float(r["eta_el"]), abs=6e-4)
    sm = doc["summary"]
    ok = [d for d in doc["designs"] if d["compare"]]
    assert sm["feasible"] == n_ok == len(ok) and sm["n"] == 12
    assert sm["eta_el_pct"] == [min(d["kb7he"]["eta_el"] for d in ok), max(d["kb7he"]["eta_el"] for d in ok)]
    assert sm["within_model_error_L1"] == sum(1 for d in ok if d["compare"]["within_model_error_L1"])
    assert sm["fit_all"] == sum(1 for d in doc["designs"] if d["fit"] and d["fit"]["all_ok"])
    u = doc["understates"]
    assert "36,37" in u["note"] and "37,26" in u["note"] and u["control_aws"]["eta_el"] == float(rows[72]["eta_el"]) == 37.264
    assert round(u["control_local"]["eta_el"], 2) == 36.37 and u["control_local"]["starts"] == 2
    assert any("нет данных" in x for x in doc["caveats"]) and any("вердикта" in x for x in doc["caveats"])


def test_local_json_reproduced_by_report():
    """отчёт slot_point.report по строкам, восстановленным из JSON (поля kb7he - столбцы строки уровня 1), повторяет JSON: проверенное
    выше независимым пересчётом и есть то, что пишет код"""
    doc = _load(LOCAL)
    rows = [{k: v for k, v in d["kb7he"].items() if k != "n_out_rpm"} for d in doc["designs"]]
    got = SP.report(dict(doc["rows_meta"], kv=SP.KEY, rows=rows), "local")
    for k in ("summary", "designs", "point", "reference", "design_set", "understates", "status", "title", "caveats"):
        assert json.loads(json.dumps(got[k], ensure_ascii=False)) == doc[k], k
    bad = dict(doc["rows_meta"], kv=SP.KEY, rows=rows)
    bad["code"] = dict(bad["code"], l1_code_sha="0" * 16)                    # FIXTURE: другой код уровня 1
    with pytest.raises(ValueError, match="другим кодом уровня 1"):
        SP.report(bad, "local")
    with pytest.raises(ValueError, match="не той точки"):
        SP.report(dict(doc["rows_meta"], kv="KV-3", rows=rows), "local")


# =========================================================================== 8. merge выхода AWS (FIXTURE)
def _fixture_aws(tmp_path, **over):
    jb = _load(JOBS)
    js = jb["input"]["designs"]["j"]
    rows = [dict(j=j, rotors=2, feasible=1, eta_el=30.0 + 0.01 * k, G=20.0, EGT=500.0, dEGT=-20.0, n_rpm=15000.0,   # FIXTURE
                 L_env=2.5, W_env=2.0, H_env=2.0) for k, j in enumerate(js)]                                          # FIXTURE
    doc = dict(title="FIXTURE: выход машины slot-kb7he-s0", kind="aws", kv=SP.KEY, starts=4, maxfev=200,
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
    d = _fixture_aws(tmp_path)
    out = tmp_path / "out"
    doc = SP.merge(str(d), str(out))
    assert sorted(os.listdir(out)) == ["_DONE.json", "slot_kb7he_results.json", "slot_kb7he_rows_KB7HE-3_s4.json"]
    assert doc["kind"] == "aws" and doc["status"] == "оценка уровня 1, 4 старта (AWS)" and doc["summary"]["n"] == 60
    assert [x["j"] for x in doc["designs"]] == _load(JOBS)["input"]["designs"]["j"]
    ref = _ref()
    x0 = doc["designs"][0]
    assert x0["compare"]["d_eta_vs_L1_pp"] == pytest.approx(30.0 - ref["L1"]["eta"], abs=6e-4)
    assert x0["fit"]["all_ok"] and x0["kb7he"]["n_out_rpm"] == 14600.0
    assert "understates" not in doc and _load(out / "slot_kb7he_results.json")["summary"] == doc["summary"]


@pytest.mark.parametrize("over,msg", [(dict(exit_code=1), "код выхода"), (dict(job="l1-v36-m0"), "задача"),
                                      (dict(starts=2), "стартов"), (dict(kind="local"), "aws"),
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


# =========================================================================== 9. README
def _section():
    t = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()
    a = t.index("## Точка в пакете SGT-A05 KB7HE (A14)")
    b = t.index("\n## Файлы", a)
    assert t[b + 1:].startswith("## Файлы") and "\n## " not in t[a + 3:b]  # раздел - сразу перед «Файлы»
    return t, t[a:b]


def test_readme_numbers_equal_json():
    t, s = _section()
    doc, jb = _load(LOCAL), _load(JOBS)
    sm, pt = doc["summary"], doc["point"]
    ref = doc["reference"]["chains"]
    want = [f"Допустимы по всем правилам уровня 1 на точке KB7HE — {sm['feasible']} из {sm['n']};",
            f"воронки — {sm['fit_all']} из {sm['n']} (оценка по правилам воронки",
            f"{_fmt(sm['eta_el_pct'][0], 2)}–{_fmt(sm['eta_el_pct'][1], 2)} %",
            f"{_fmt(ref['L1']['eta_iface_pct'], 2)} %", f"{_fmt(ref['L1raw']['eta_iface_pct'], 2)} %",
            f"{_fmt(sm['d_eta_vs_L1_pp'][0], 2)}…{_fmt(sm['d_eta_vs_L1_pp'][1], 2)} п. п.",
            f"{_fmt(sm['d_eta_vs_L1raw_pp'][0], 2)}…{_fmt(sm['d_eta_vs_L1raw_pp'][1], 2)} п. п.",
            f"{_fmt(sm['fuel_vs_L1_pct'][0], 2)}…{_fmt(sm['fuel_vs_L1_pct'][1], 2)} % к L1",
            f"{_fmt(sm['fuel_vs_L1raw_pct'][0], 2)}…{_fmt(sm['fuel_vs_L1raw_pct'][1], 2)} % к L1raw",
            f"их {doc['design_set']['n_recup_feasible_before_life']} до правила ресурса и {doc['design_set']['n_recup_after_life']} после",
            f"всего {doc['design_set']['n']} вариантов",
            f"{_fmt(sm['d_eta_kb7he_minus_kv3_pp'][0], 2)}…{_fmt(sm['d_eta_kb7he_minus_kv3_pp'][1], 2)} п. п.",
            f"{_fmt(pt['soft_G'], 2)} кг/с", f"{_fmt(pt['env_L'], 1)} м",
            f"{_fmt(ref['L1']['two_sqrt2_sd'][0], 2)} и {_fmt(ref['L1']['two_sqrt2_sd'][1], 2)} п. п.",
            f"в пределах ошибки модели — {sm['within_model_error_L1']} из {sm['feasible']}",
            f"{jb['estimate']['usd']['total_expected']:.2f}".replace(".", ","), f"{jb['estimate']['upper_bound_usd']:.2f}".replace(".", ","),
            f"{jb['input']['designs']['n']} вариантов", f"{len(jb['input']['code_sha256'])} файлов"]
    for w in want:
        assert w in s, w
    table = [ln for ln in s.split("\n") if re.match(r"^\| \d+ \| \d+ \|", ln)]
    assert len(table) == len(doc["designs"]) == 12
    for x, ln in zip(doc["designs"], table):
        cells = ln.split(" | ")
        assert ln.count("|") == 12 and cells[0] == f"| {x['j']}" and cells[1] == str(x["idx"]), ln    # «|» кодов отказа не рвут таблицу
        if x["compare"]:
            assert cells[4] == _fmt(x["kb7he"]["eta_el"], 2) and cells[3] == _fmt(x["kv3_aws"]["eta_el"], 2)
            assert cells[6].lstrip("+") == _fmt(x["compare"]["fuel_vs_L1_pct"], 2) and cells[-1] == ("да |" if x["fit"]["all_ok"] else "нет |")
        else:
            assert cells[4].startswith("недопустим: ") and cells[-1] == "нет |"
    bad = [x for x in doc["designs"] if not x["compare"]]
    n_soft = sum(1 for x in bad if "soft_G" in x["kb7he"]["reject"].split("|"))
    assert f"Недопустимых {len(bad)}: расход выше мягкого допуска (`soft_G`) — у {n_soft}" in s
    all_within = sm["within_model_error_L1"] == sm["within_model_error_L1raw"] == sm["feasible"]
    assert ("преимущество по топливу этой оценкой не доказано" in s) == all_within
    assert "оценка" in s and "предварительно, 2 старта" in s and "нет данных" in s and "той же моделью" in s
    files = t[t.index("\n## Файлы"):t.index("\n## Запуск")]
    rows = [ln for ln in files.split("\n") if ln.startswith("| `")]
    assert rows[-2].startswith("| `slot_point.py`, `test_slot_point.py`") and rows[-1].startswith("| `slot_kb7he_local.json`, `jobs_slot_kb7he.json`")
