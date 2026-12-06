"""Тесты лейна КПД KV-3 (06.12.2026, README процесса «Лейн КПД KV-3»): цель отбора «КПД на клеммах» (GTU_PROCESS_OBJECTIVE=eff),
нижний TRL (GTU_PROCESS_MIN_TRL), профиль simple_k1 (simple, класс K - одна охлаждаемая ступень) и задания AWS make_jobs_process.py
--eff. По умолчанию (флаги пусты) - всё как прежде: цель - КПД на тонну, отпечатки пространства прежних профилей совпадают с
заданиями v2.3 (code.space_hash_job), записи архива и конфигурация без новых полей.

Конфигурация по умолчанию - как на машине AWS (все переключатели включены); флаги тест ставит сам, через monkeypatch.
Запуск: python3 -m pytest routes/gtu/process/test_process_eff.py -q -p no:cacheprovider"""
import json
import os
import subprocess
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import process_space as PS  # noqa: E402
import process_eval as PE  # noqa: E402
import process_elites as PEL  # noqa: E402
import make_jobs_process as MJ  # noqa: E402

# концепция-эталон: элита KV-3:000:00007122 мини-прогона лейна (simple_k1, цель eff, TRL >= 5, 30 000 оценок от общих родителей) -
# ОЦ3 π9, осевая×2 K K418, T41 1090, LPP, прямой привод, ковка + литьё КНР; КПД на клеммах 27,138 %, 2,9056 т, TRL 6. Гены - по id
REF_EFF = {
    "recup": 0.090716, "ic": 0.970497, "rh": 0.731158, "ibc": 0.287013, "fuel": 0.166415, "scheme": 0.100823, "chamber": 0.641694,
    "comp": 1.0, "n_ax": 0.71079, "inlet": 0.406224, "turb": 0.293249, "nt": 0.741055, "cool": 0.912545, "drive": 0.0,
    "make": 0.240675, "tmat": 0.086761, "hmat": 0.631988, "cmat": 0.76345, "join": 0.847542, "bear": 0.311835, "case": 0.392819,
    "rmake": 0.453381, "icpos": 0.949733, "pi": 0.311921, "split": 1.0, "t41": 0.948102, "eps": 0.997022, "xrh": 0.462398,
    "trh": 0.247174, "reform": 0.656068, "mu1": 0.658315, "mu2": 0.136923, "kcm": 0.034298, "lt": 0.114713, "phit": 0.187207,
    "kUpt": 0.518699, "phipt": 0.307237, "kD": 0.001114, "exh": 0.048676, "ncool": 0.396571, "conn": 0.478613, "oil": 0.827178,
    "support": 0.714799, "mount": 0.923755, "hotcase": 0.375274, "fuelman": 0.278404, "npt": 0.588848, "foil": 0.300944,
    "forge": 0.974443, "tc": 0.078644, "cwlast": 0.771447, "nmat": 1.0, "rjoint": 0.337358}
FLAGS = ("GTU_PROCESS_OBJECTIVE", "GTU_PROCESS_MIN_TRL")


@pytest.fixture(autouse=True)
def _defaults(monkeypatch):
    """флаги лейна по умолчанию (как на машине без переменных): пустая цель, TRL 0, профиль - всё пространство"""
    if any(os.environ.get(k) for k in FLAGS + ("GTU_PROCESS_PROFILE",)):
        pytest.skip("переменные GTU_PROCESS_* заданы в окружении теста - тесты меряют значения по умолчанию")
    monkeypatch.setattr(PS, "OBJECTIVE", "")
    monkeypatch.setattr(PS, "MIN_TRL", 0)
    monkeypatch.setattr(PS, "PROFILE", "")


def _ref_x():
    assert set(REF_EFF) == set(PS.GENE_IDS), "гены эталона и пространства разошлись - обновить REF_EFF"
    return np.array([REF_EFF[g] for g in PS.GENE_IDS], float)


def _strip(rec):
    return {k: v for k, v in rec.items() if k not in ("fitness", "cpu_s")}


# =========================================================================== по умолчанию - как прежде
def test_eff_defaults_keep_v23_hashes():
    """флаги пусты: отпечаток пространства каждого профиля v2.3 = отпечаток заданий jobs_process_v23_<профиль>.json (задания на
    ветке не выходят с кодом 3); конфигурация острова и запись архива - без полей objective, min_trl, kpt"""
    paths = {pk: os.path.join(HERE, f"jobs_process_v23_{pk}.json") for pk in MJ.V2_PROFILES}
    if not all(os.path.exists(p) for p in paths.values()):
        pytest.skip("jobs_process_v23_*.json не собраны")
    for pk, path in paths.items():
        d = json.load(open(path, encoding="utf-8"))
        PS.PROFILE = MJ.V2_PROFILES[pk]
        assert PS.space_hash() == d["code"]["space_hash_job"], pk
    PS.PROFILE = ""
    assert "simple_k1" not in MJ.V2_PROFILES                     # задания v2.3 и их тест - без нового профиля
    cfg = PEL.run_config("KV-3", 2, 1000, 0.3, 64, PS.SEED)
    assert "objective" not in cfg and "min_trl" not in cfg
    assert "kpt" not in PEL.compact(dict(uid="u", feasible=True, kpd_per_t=9.0, eff_el=27.0, fitness=9.0), [0.5] * 3)


def test_eff_objective_fitness(monkeypatch):
    """цель eff: fitness = КПД на клеммах; КПД на тонну, КПД, масса и вся остальная запись - те же, что при цели по умолчанию
    (fitness = КПД на тонну). Эталон воспроизводит числа мини-прогона"""
    monkeypatch.setattr(PS, "PROFILE", "simple_k1")
    x = _ref_x()
    r0 = PE.evaluate(x, "KV-3", uid="ref")
    assert r0["feasible"] and r0["fitness"] == r0["kpd_per_t"]
    assert (r0["eff_el"], r0["mass_t"], r0["trl"], r0["kpd_per_t"]) == (27.138, 2.9056, 6, 9.34)
    monkeypatch.setattr(PS, "OBJECTIVE", "eff")
    r1 = PE.evaluate(x, "KV-3", uid="ref")
    assert r1["feasible"] and r1["fitness"] == r1["eff_el"] == r0["eff_el"]
    assert _strip(r1) == _strip(r0)
    c = PEL.compact(r1, x)
    assert c["fit"] == 27.138 and c["kpt"] == 9.34 and c["eff"] == 27.138
    assert PE.objective(9.34, 27.138) == 27.138
    monkeypatch.setattr(PS, "OBJECTIVE", "")
    assert PE.objective(9.34, 27.138) == 9.34


def test_eff_min_trl_reject(monkeypatch):
    """нижний TRL: концепция с наименьшим TRL ниже порога - отказ trl_min (стадия TRL, нарушение 0,05 на единицу TRL, без массы);
    на пороге и ниже порога TRL концепции - допустима, запись как без флага"""
    monkeypatch.setattr(PS, "PROFILE", "simple_k1")
    x = _ref_x()
    r0 = PE.evaluate(x, "KV-3", uid="ref")
    trl = r0["trl"]
    for m in (1, trl):
        monkeypatch.setattr(PS, "MIN_TRL", m)
        r = PE.evaluate(x, "KV-3", uid="ref")
        assert r["feasible"] and _strip(r) == _strip(r0)
    for m, viol in ((trl + 1, 0.05), (trl + 3, 0.15)):
        monkeypatch.setattr(PS, "MIN_TRL", m)
        r = PE.evaluate(x, "KV-3", uid="ref")
        assert not r["feasible"] and r["stage"] == "TRL" and r["reject"] == ["trl_min"]
        assert r["violation"] == pytest.approx(viol) and r["trl"] == trl and r.get("mass_t") is None
        assert r["reasons"][0]["code"] == "trl_min"


def test_eff_simple_k1_profile(monkeypatch):
    """simple_k1 = simple с геном ncool = [1]: класс K2 (две охлаждаемые ступени) не декодируется; simple (ген ncool не сужен,
    варианты 1 и 2) - декодируется; прочие правила те же; свой отпечаток пространства"""
    assert {k: v for k, v in PS.PROFILES["simple_k1"].items() if k != "ncool"} == \
        {k: v for k, v in PS.PROFILES["simple"].items() if k != "ncool"}
    assert PS.PROFILES["simple_k1"]["ncool"] == [1] and "ncool" not in PS.PROFILES["simple"]
    assert next(g for g in PS.GENES if g["id"] == "ncool")["opts"] == [1, 2]
    rng = np.random.default_rng(7)
    X = rng.random((400, PS.D))
    X[:, PS.GI["cool"]] = 0.999                                  # класс K (последний вариант профиля simple)
    counts = {}
    for prof in ("simple", "simple_k1"):
        monkeypatch.setattr(PS, "PROFILE", prof)
        n2 = 0
        for x in X:
            t = PS.decode(x, "KV-3")["turbine"]
            n2 += t["cool"] == "K" and int(t.get("n_cool") or 1) >= 2
        counts[prof] = n2
    assert counts["simple"] > 0 and counts["simple_k1"] == 0
    monkeypatch.setattr(PS, "PROFILE", "simple")
    h_s = PS.space_hash()
    monkeypatch.setattr(PS, "PROFILE", "simple_k1")
    assert PS.space_hash() != h_s


def test_eff_space_hash_tracks_flags(monkeypatch):
    """цель и нижний TRL входят в отпечаток (части разных целей не сливаются; задание на коде без флагов - код 3); возврат флагов -
    прежний отпечаток"""
    monkeypatch.setattr(PS, "PROFILE", "simple_k1")
    h0 = PS.space_hash()
    monkeypatch.setattr(PS, "OBJECTIVE", "eff")
    h1 = PS.space_hash()
    monkeypatch.setattr(PS, "MIN_TRL", 5)
    h2 = PS.space_hash()
    monkeypatch.setattr(PS, "OBJECTIVE", "")
    h3 = PS.space_hash()
    assert len({h0, h1, h2, h3}) == 4
    monkeypatch.setattr(PS, "MIN_TRL", 0)
    assert PS.space_hash() == h0


def test_eff_env_parsing():
    """переменные окружения: неизвестная цель и TRL не 0-9 - отказ при импорте; верные - отпечаток нового процесса = отпечаток по
    атрибутам (make_jobs_process.eff_space_hash сверяет то же при сборке)"""
    code = f"import sys; sys.path.insert(0, {HERE!r}); import process_space as PS; print(PS.space_hash())"

    def run(**env):
        e = {k: v for k, v in os.environ.items() if not k.startswith("GTU_PROCESS_")}
        e.update(env, PYTHONDONTWRITEBYTECODE="1")
        return subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=e, cwd=REPO)
    assert run(GTU_PROCESS_OBJECTIVE="kpd").returncode != 0
    assert run(GTU_PROCESS_MIN_TRL="x").returncode != 0 and run(GTU_PROCESS_MIN_TRL="12").returncode != 0
    r = run(GTU_PROCESS_PROFILE="simple_k1", GTU_PROCESS_OBJECTIVE="eff", GTU_PROCESS_MIN_TRL="5")
    assert r.returncode == 0, r.stderr[-300:]
    assert r.stdout.strip().splitlines()[-1] == MJ.eff_space_hash()


# =========================================================================== MAP-Elites
def test_eff_archive_best_by_objective(monkeypatch):
    """лучшая точка ниши - по fit: при цели eff - по КПД (лёгкая точка с большим КПД на тонну уступает тяжёлой с большим КПД); фронт
    КПД - масса держит обе"""
    def mk(uid, eff, kpt, mass):
        return dict(uid=uid, fit=eff, kpt=kpt, eff=eff, mass=mass, parts=600.0, pnp=6.0, trl=6, fit_trl=kpt, viol=0.0, feas=True,
                    label=uid)
    arch = PEL.NicheArchive()
    arch.add(mk("light", 26.6, 12.2, 2.18), (0, 0, 0, 0))
    arch.add(mk("heavy", 27.1, 9.3, 2.91), (0, 0, 0, 0))
    e = arch.cells[(0, 0, 0, 0)]
    assert e["best"]["uid"] == "heavy" and [p["uid"] for p in e["front"]] == ["light", "heavy"]


def test_eff_mini_run_summary(monkeypatch, tmp_path):
    """мини-прогон с целью eff и TRL >= 5 (родитель - эталон): конфигурация с objective и min_trl, сводка с блоком objective, лучшая
    точка и строки top - fit = КПД на клеммах, КПД на тонну - поле kpt; эталон воспроизведён (reproduced)"""
    monkeypatch.setattr(PS, "PROFILE", "simple_k1")
    monkeypatch.setattr(PS, "OBJECTIVE", "eff")
    monkeypatch.setattr(PS, "MIN_TRL", 5)
    par = tmp_path / "parents.json"
    par.write_text(json.dumps(dict(genomes=[[REF_EFF[g] for g in PS.GENE_IDS]])), encoding="utf-8")
    out = tmp_path / "s.json"
    rc = PEL.main(["mini", "--kv", "KV-3", "--n", "400", "--islands", "2", "--workers", "1", "--batch", "64", "--parents", str(par),
                   "--out", str(tmp_path / "parts"), "--out-json", str(out)])
    assert rc == 0
    s = json.loads(out.read_text(encoding="utf-8"))
    assert s["config"]["objective"] == "eff" and s["config"]["min_trl"] == 5 and s["config"]["profile"] == "simple_k1"
    assert s["objective"]["objective"] == "eff" and s["objective"]["min_trl"] == 5
    b = s["best"]
    assert b["fit"] == b["eff"] >= 27.138 and "kpt" in b and b["trl"] >= 5
    assert s["top"] and all(r["fit"] == r["eff"] and r["trl"] >= 5 and "kpt" in r for r in s["top"])
    assert s["detail_top"] and all(str(d["reproduced"]) == "True" for d in s["detail_top"])


# =========================================================================== задания AWS
def test_eff_build_v2_default_unchanged():
    """build_v2 без новых аргументов - те же команды задач и слияния, что в jobs_process_v23_simple.json (сборка от коммита)"""
    path = os.path.join(HERE, "jobs_process_v23_simple.json")
    if not os.path.exists(path):
        pytest.skip("jobs_process_v23_simple.json не собран")
    d = json.load(open(path, encoding="utf-8"))
    evals = d["estimate"]["concepts_by_kv"]
    tcpu = d["estimate"]["cpu_s_per_concept"]
    B = MJ.build_v2(len(d["jobs"]), "simple", evals, tcpu, 0.3, gen="v23", space_hash=d["code"]["space_hash_job"])
    assert [j["command"] for j in B["jobs"]] == [j["command"] for j in d["jobs"]]
    assert [j["name"] for j in B["jobs"]] == [j["name"] for j in d["jobs"]]
    assert B["merge"] == d["merge"]["commands"]


def test_eff_build_v2_env_extra():
    """build_v2 лейна КПД: экспорт профиля и флагов - до строки проверки отпечатка; слияние - с теми же переменными; только KV-3"""
    B = MJ.build_v2(24, MJ.EFF_PROF_KEY, MJ.EFF_EVALS, {"KV-3": 0.01}, 0.3, gen=MJ.EFF_GEN, space_hash="0123456789abcdef",
                    profile=MJ.EFF_PROF_KEY, env_extra=MJ.EFF_ENV)
    assert len(B["jobs"]) == 24 and B["per_island"] == {"KV-3": 1_000_000}
    lines = B["jobs"][0]["command"].split("\n")
    assert lines[:4] == ["rc=0", "export GTU_PROCESS_PROFILE=simple_k1", "export GTU_PROCESS_OBJECTIVE=eff", "export GTU_PROCESS_MIN_TRL=5"]
    assert "h == '0123456789abcdef'" in lines[4] and "--kv KV-3" in lines[5]
    assert B["jobs"][0]["name"] == "process-v23e-simple-k1-m00"
    assert B["merge"][0].startswith("GTU_PROCESS_PROFILE=simple_k1 GTU_PROCESS_OBJECTIVE=eff GTU_PROCESS_MIN_TRL=5 python3 ")
    assert "process_aws_v23e_simple_k1_KV-3.json" in B["merge"][0]


def test_eff_jobs_file_valid_for_runner():
    """задания лейна КПД (make_jobs_process.py --eff, сборка от коммита): 24 части, только KV-3, экспорт флагов и строка проверки
    отпечатка; отпечаток = код рабочей копии с флагами (иначе пересобрать); строка проверки на этом коде - код 0, без экспорта
    флагов - код 3; plan раннера - код 0; все машины до сторожа - меньше 2000 долл."""
    path = os.path.join(HERE, f"jobs_process_{MJ.EFF_GEN}_{MJ.EFF_PROF_KEY}.json")
    if not os.path.exists(path):
        pytest.skip("jobs_process_v23e_simple_k1.json ещё не собран (собирается от коммита)")
    sys.path.insert(0, os.path.join(HERE, "..", "platform", "aws"))
    import runner
    d = json.load(open(path, encoding="utf-8"))
    jobs = runner.load_jobs(path)
    h = MJ.eff_space_hash()
    assert len(jobs) == 24 and d["profile"] == MJ.EFF_PROF_KEY
    assert d["code"]["space_hash_job"] == h, f"отпечаток кода {h} != задания {d['code']['space_hash_job']} - пересобрать"
    assert d["code"]["env_job"] == dict(GTU_PROCESS_PROFILE="simple_k1", GTU_PROCESS_OBJECTIVE="eff", GTU_PROCESS_MIN_TRL="5")
    for j in jobs:
        lines = j.command.split("\n")
        assert lines[1:4] == ["export GTU_PROCESS_PROFILE=simple_k1", "export GTU_PROCESS_OBJECTIVE=eff", "export GTU_PROCESS_MIN_TRL=5"]
        assert f"h == '{h}'" in lines[4]
        assert "--kv KV-3 " in j.command and not any(f"--kv {kv} " in j.command for kv in ("KV-1", "KV-2", "KV-5", "KV-6", "KV-7"))
    assert not d["code"]["switches_off"] and d["plan_check"]["exit_code"] == 0
    assert d["estimate"]["upper_bound_watchdog_usd"] < 2000
    assert all("process_aws_v23e_simple_k1_KV-3.json" in m and m.startswith("GTU_PROCESS_PROFILE=simple_k1 GTU_PROCESS_OBJECTIVE=eff ")
               for m in d["merge"]["commands"])
    lines = jobs[0].command.split("\n")
    e = {k: v for k, v in os.environ.items() if not k.startswith("GTU_PROCESS_")}
    e["PYTHONDONTWRITEBYTECODE"] = "1"
    guard = lines[4].replace("python -c", f"{sys.executable} -c", 1)
    ok = subprocess.run(["bash", "-c", "\n".join(lines[1:4] + [guard])], capture_output=True, text=True, env=e, cwd=REPO)
    assert ok.returncode == 0, ok.stdout[-300:] + ok.stderr[-300:]
    bad = subprocess.run(["bash", "-c", "\n".join([lines[1], guard])], capture_output=True, text=True, env=e, cwd=REPO)
    assert bad.returncode == 3
