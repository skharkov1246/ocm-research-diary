"""Тесты лейна КПД KV-3 с рекуператором (06.12.2026, README процесса «Лейн КПД KV-3 с рекуператором»): профиль recup_k1
(simple_k1 + только топологии с рекуператором фольгой), задания make_jobs_process.py --eff --eff-profile recup_k1, разбор
recup_lane.py и файл recup_k1_results.json. Отпечатки прежних профилей и лейна simple_k1 не меняются.

Запуск: python3 -m pytest routes/gtu/process/test_process_recup.py -q -p no:cacheprovider"""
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
import make_jobs_process as MJ  # noqa: E402
import recup_lane as RL  # noqa: E402

# концепция-эталон: элита KV-3:001:00014929 мини-прогона лейна (recup_k1, цель eff, TRL >= 5, 30 000 оценок, 2 острова) - ОЦ2 π8.01,
# осевая×2 K K418, T41 1082, TVC, прямой привод, ковка + литьё КНР, ПО, Р 0.91 фольга, подогрев топлива; 38,607 %, 8,4897 т, TRL 5.
# Гены - по id (округление 6 знаков, как в recup_k1_results.json)
REF_RECUP = {
    "recup": 0.474571, "ic": 0.879107, "rh": 0.373207, "ibc": 0.080963, "fuel": 0.616062, "scheme": 0.666975, "chamber": 0.499802,
    "comp": 0.808651, "n_ax": 0.429556, "inlet": 0.0, "turb": 0.259819, "nt": 0.70724, "cool": 0.75768, "drive": 0.0,
    "make": 0.133559, "tmat": 0.154596, "hmat": 0.494529, "cmat": 0.136207, "join": 0.866497, "bear": 0.358426, "case": 0.180867,
    "rmake": 0.836718, "icpos": 0.531913, "pi": 0.368286, "split": 0.727344, "t41": 0.910614, "eps": 0.949443, "xrh": 0.19598,
    "trh": 0.315894, "reform": 0.030653, "mu1": 0.243286, "mu2": 1.0, "kcm": 0.784605, "lt": 0.148514, "phit": 0.489242,
    "kUpt": 0.534596, "phipt": 0.847295, "kD": 0.716821, "exh": 0.023849, "ncool": 0.278615, "conn": 0.224455, "oil": 0.905374,
    "support": 0.621287, "mount": 0.397136, "hotcase": 0.753025, "fuelman": 0.860782, "npt": 0.344761, "foil": 0.0,
    "forge": 0.726627, "tc": 0.476411, "cwlast": 0.107442, "nmat": 0.0, "rjoint": 0.072272}
SIMPLE_K1_EFF_HASH = "4a83b83890f8987e"     # отпечаток задания лейна simple_k1 (jobs_process_v23e_simple_k1.json, сборка 19.12.2026)
# сборка 06.12.2026 - 93c75c3f88ccba8a; сменился только make_model.model_hash (патч 0002, MAT IN718_forged: 31d2f09b82ef24f8 ->
# 06cb158582791326) - с прежним model_hash код 19.12 даёт 93c75c3f88ccba8a
FLAGS = ("GTU_PROCESS_OBJECTIVE", "GTU_PROCESS_MIN_TRL", "GTU_PROCESS_PROFILE")


@pytest.fixture(autouse=True)
def _defaults(monkeypatch):
    if any(os.environ.get(k) for k in FLAGS):
        pytest.skip("переменные GTU_PROCESS_* заданы в окружении теста - тесты меряют значения по умолчанию")
    monkeypatch.setattr(PS, "OBJECTIVE", "")
    monkeypatch.setattr(PS, "MIN_TRL", 0)
    monkeypatch.setattr(PS, "PROFILE", "")


def _lane(monkeypatch):
    monkeypatch.setattr(PS, "PROFILE", "recup_k1")
    monkeypatch.setattr(PS, "OBJECTIVE", "eff")
    monkeypatch.setattr(PS, "MIN_TRL", 5)


def _ref_x():
    assert set(REF_RECUP) == set(PS.GENE_IDS), "гены эталона и пространства разошлись - обновить REF_RECUP"
    return np.array([REF_RECUP[g] for g in PS.GENE_IDS], float)


# =========================================================================== профиль
def test_recup_profile_rules():
    """recup_k1 = simple_k1 + рекуператор (только «есть»), фольга; ПО, ПП, подогрев топлива - выбор поиска. Литьё, K418/K438, класс
    U/N/K с одной охлаждаемой ступенью, без SC (гена st1 нет), без IBC и риформинга, подшипники - масло"""
    P, K = PS.PROFILES["recup_k1"], PS.PROFILES["simple_k1"]
    new = dict(recup=[1], ic=["нет", "воздух"], rh=[0, 1], fuel=["нет", "подогрев"], rmake=["фольга"])
    assert {k: v for k, v in P.items() if k not in new} == {k: v for k, v in K.items() if k not in new}
    assert {k: P[k] for k in new} == new and set(P) == set(K) | set(new)
    assert P["tmat"] == ["K418"] and P["hmat"] == ["K438"] and P["cool"] == ["U", "N", "K"] and P["ncool"] == [1]
    assert set(P["make"]) <= set(RL.CAST_FAMILIES) and "st1" not in P and P["ibc"] == [0] and P["bear"] == ["масло"]
    assert "RDC" not in P["scheme"] and P["foil"] == ["нет"]


def test_recup_decode_constraints(monkeypatch):
    """400 случайных геномов профиля recup_k1: рекуператор фольгой у всех, ε 0,70-0,92; класс U/N/K, охлаждаемых ступеней не
    больше одной, колесо K418, горячая часть K438 или K418 (починки decode), без SC; литьё; без IBC и риформинга; подшипники - масло"""
    monkeypatch.setattr(PS, "PROFILE", "recup_k1")
    X = np.random.default_rng(11).random((400, PS.D))
    seen_ic, seen_rh = set(), set()
    for x in X:
        C = PS.decode(x, "KV-3")
        t, hx = C["turbine"], C["hx"]
        assert 0.70 - 1e-9 <= hx["recup"] <= 0.92 + 1e-9 and hx["recup_make"] == "фольга" and not hx["ibc"]
        assert t["cool"] in ("U", "N", "K") and int(t.get("n_cool") or 0) <= 1 and "mat_st1" not in t
        assert t["mat"] == "K418" and t["hot_mat"] in RL.CAST_TMAT and C["_make"] in RL.CAST_FAMILIES
        assert C["fuel"]["prep"] in ("нет", "подогрев") and C["build"]["bear"] == "масло"
        seen_ic.add(C["compressor"]["intercool"])
        seen_rh.add(bool(hx["reheat"]))
    assert seen_ic == {"нет", "воздух"} and seen_rh == {False, True}


def test_recup_hashes_keep_simple_k1(monkeypatch):
    """профиль recup_k1 не меняет отпечаток лейна simple_k1 (= задание jobs_process_v23e_simple_k1.json) и прежних профилей
    (их сверяет test_process_eff); у recup_k1 - свой отпечаток, сверка двумя способами (атрибуты и новый процесс) сходится"""
    assert MJ.eff_space_hash() == SIMPLE_K1_EFF_HASH
    path = os.path.join(HERE, "jobs_process_v23e_simple_k1.json")
    if os.path.exists(path):
        assert json.load(open(path, encoding="utf-8"))["code"]["space_hash_job"] == SIMPLE_K1_EFF_HASH
    h_r = MJ.eff_space_hash(profile="recup_k1")
    assert h_r != SIMPLE_K1_EFF_HASH
    for prof in ("simple", "simple_k1"):
        monkeypatch.setattr(PS, "PROFILE", prof)
        h = PS.space_hash()
        monkeypatch.setattr(PS, "PROFILE", "recup_k1")
        assert PS.space_hash() != h


def test_recup_ref_reproduces(monkeypatch):
    """эталон мини-прогона воспроизводится оценкой: 38,607 %, 8,4897 т, TRL 5 (наименьший - камера TVC), fitness = КПД; при
    нижнем TRL 6 - отказ trl_min"""
    _lane(monkeypatch)
    x = _ref_x()
    r = PE.evaluate(x, "KV-3", uid="ref")
    assert r["feasible"] and (r["eff_el"], r["mass_t"], r["trl"], r["kpd_per_t"]) == (38.607, 8.4897, 5, 4.547)
    assert r["fitness"] == r["eff_el"]
    C = PS.decode(x, "KV-3")
    assert C["combustor"]["scheme"] == "TVC" and C["compressor"]["intercool"] == "воздух" and C["hx"]["recup"] == pytest.approx(0.9089)
    monkeypatch.setattr(PS, "MIN_TRL", 6)
    r6 = PE.evaluate(x, "KV-3", uid="ref")
    assert not r6["feasible"] and r6["reject"] == ["trl_min"]


def test_recup_ablation_carriers(monkeypatch):
    """вклад признаков эталона (recup_lane.ablation, остальные гены те же): без рекуператора - больше 10 п. п. вниз; без
    промохлаждения - расход воздуха больше +20 % (отказы soft_G и pkg_Wexh); подшипники в КПД не входят (Δ 0)"""
    _lane(monkeypatch)
    V = {v["variant"]: v for v in RL.ablation(list(_ref_x()))}
    assert V["как есть"]["eff_el"] == 38.607
    assert V["без рекуператора (те же π и T41)"]["d_eff_pp"] < -10.0
    ic = V["промохлаждение: убрать"]
    assert not ic["feasible"] and {"soft_G", "pkg_Wexh"} <= set(ic["reject"]) and ic["dG_pct"] > 20.0
    assert V["подшипники: магнит"]["d_eff_pp"] == 0.0 and V["подшипники: лепестковые"]["reject"] == ["trl_min"]


# =========================================================================== задания AWS
def test_recup_build_v2_names():
    """build_v2 лейна recup_k1: 24 × 1 млн, только KV-3; экспорт профиля и флагов до строки проверки отпечатка; имена задач и сводки -
    свои (process-v23e-recup-k1-mNN, process_aws_v23e_recup_k1_KV-3.json). Отпечаток - заглушка FIXTURE"""
    lane = MJ.EFF_LANES[MJ.RECUP_PROF_KEY]
    fake_hash = "FIXTURE0hash0000"
    B = MJ.build_v2(24, "recup_k1", lane["evals"], {"KV-3": 0.02}, 0.3, gen=MJ.EFF_GEN, space_hash=fake_hash, profile="recup_k1",
                    env_extra=MJ.EFF_ENV)
    assert len(B["jobs"]) == 24 and B["per_island"] == {"KV-3": 1_000_000}
    lines = B["jobs"][0]["command"].split("\n")
    assert lines[:4] == ["rc=0", "export GTU_PROCESS_PROFILE=recup_k1", "export GTU_PROCESS_OBJECTIVE=eff", "export GTU_PROCESS_MIN_TRL=5"]
    assert f"h == '{fake_hash}'" in lines[4] and "--kv KV-3" in lines[5]
    assert B["jobs"][0]["name"] == "process-v23e-recup-k1-m00" and B["jobs"][-1]["name"] == "process-v23e-recup-k1-m23"
    assert B["merge"][0].startswith("GTU_PROCESS_PROFILE=recup_k1 GTU_PROCESS_OBJECTIVE=eff GTU_PROCESS_MIN_TRL=5 python3 ")
    assert "process_aws_v23e_recup_k1_KV-3.json" in B["merge"][0]


def test_recup_cli_guard():
    """--eff-profile без --eff - отказ; неизвестный профиль - отказ argparse"""
    with pytest.raises(SystemExit):
        MJ.main(["--eff-profile", "recup_k1"])
    with pytest.raises(SystemExit):
        MJ.main(["--eff", "--eff-profile", "simple"])
    assert sorted(MJ.EFF_LANES) == ["recup_k1", "simple_k1"]


def test_recup_jobs_file_valid_for_runner():
    """задания лейна (make_jobs_process.py --eff --eff-profile recup_k1, сборка от коммита): 24 части, только KV-3; отпечаток = код
    рабочей копии; строка проверки на этом коде - код 0, без экспорта профиля - код 3; plan раннера - код 0; до сторожа < 2000 долл."""
    path = os.path.join(HERE, "jobs_process_v23e_recup_k1.json")
    if not os.path.exists(path):
        pytest.skip("jobs_process_v23e_recup_k1.json ещё не собран (собирается от коммита)")
    sys.path.insert(0, os.path.join(HERE, "..", "platform", "aws"))
    import runner
    d = json.load(open(path, encoding="utf-8"))
    jobs = runner.load_jobs(path)
    h = MJ.eff_space_hash(profile="recup_k1")
    assert len(jobs) == 24 and d["profile"] == "recup_k1"
    assert d["code"]["space_hash_job"] == h, f"отпечаток кода {h} != задания {d['code']['space_hash_job']} - пересобрать"
    assert d["code"]["env_job"] == dict(GTU_PROCESS_PROFILE="recup_k1", GTU_PROCESS_OBJECTIVE="eff", GTU_PROCESS_MIN_TRL="5")
    assert d["objective"]["profile_rules"] == json.loads(json.dumps(PS.PROFILES["recup_k1"], ensure_ascii=False))
    for j in jobs:
        lines = j.command.split("\n")
        assert lines[1:4] == ["export GTU_PROCESS_PROFILE=recup_k1", "export GTU_PROCESS_OBJECTIVE=eff", "export GTU_PROCESS_MIN_TRL=5"]
        assert f"h == '{h}'" in lines[4] and "--kv KV-3 " in j.command
    assert not d["code"]["switches_off"] and d["plan_check"]["exit_code"] == 0
    assert d["estimate"]["upper_bound_watchdog_usd"] < 2000
    assert all("process_aws_v23e_recup_k1_KV-3.json" in m for m in d["merge"]["commands"])
    lines = jobs[0].command.split("\n")
    e = {k: v for k, v in os.environ.items() if not k.startswith("GTU_PROCESS_")}
    e["PYTHONDONTWRITEBYTECODE"] = "1"
    guard = lines[4].replace("python -c", f"{sys.executable} -c", 1)
    ok = subprocess.run(["bash", "-c", "\n".join(lines[1:4] + [guard])], capture_output=True, text=True, env=e, cwd=REPO)
    assert ok.returncode == 0, ok.stdout[-300:] + ok.stderr[-300:]
    bad = subprocess.run(["bash", "-c", "\n".join(lines[2:4] + [guard])], capture_output=True, text=True, env=e, cwd=REPO)
    assert bad.returncode == 3


# =========================================================================== разбор и файл итогов
def test_recup_parse_label_and_reasons():
    """подпись строки -> признаки; причины отсева лейна. Подпись - выдуманная (SYNTHETIC: печать, SC, класс K2)"""
    f = RL.parse_label("ОЦ2 π8.01 s0.47, осевая×2 K K418, T41 1082, TVC кольцевая, прямой, ковка + литьё КНР, ПО, Р 0.91 фольга, "
                       "подогрев, литые каналы, моноблок")
    assert (f["comp"], f["turb"], f["nt"], f["cls"], f["tmat"], f["scheme"], f["family"]) == \
        ("ОЦ2", "осевая", "2", "K", "K418", "TVC", "ковка + литьё КНР")
    assert f["recup"] == 0.91 and f["recup_make"] == "фольга" and f["ic"] and not f["rh"] and f["fuel"] == "подогрев"
    assert RL.lane_reasons(dict(f, trl=5)) == [] and RL.lane_reasons(dict(f, trl=4)) == ["TRL 4 < 5"]
    syn = dict(f, family="печать", tmat="SC", cls="K2", trl=3)          # SYNTHETIC
    assert len(RL.lane_reasons(syn)) == 4
    items = dict(RL.trl_items_label(f))
    assert items["камера TVC"] == 5 and items["рекуператор: фольга"] == 9 and items["промохлаждение"] == 6


def test_recup_results_file_consistent():
    """recup_k1_results.json - из расчёта: разбор сводок v2.3 повторяется (scan), строки архива воспроизведены оценкой, все
    допустимы, TRL >= 5, литьё, K418, класс U/N/K; стык пакета - расход выхлопа в допуске +20 %, выхлоп холоднее исходного"""
    path = os.path.join(HERE, "recup_k1_results.json")
    if not os.path.exists(path):
        pytest.skip("recup_k1_results.json не собран")
    d = json.load(open(path, encoding="utf-8"))
    if all(os.path.exists(os.path.join(HERE, f)) for f in d["scan_v23"]["files"]):
        assert json.loads(json.dumps(RL.scan(), ensure_ascii=False)) == d["scan_v23"]
    assert d["rows"] and all(r["reproduced"] and r["feasible"] and r["trl"] >= 5 for r in d["rows"])
    for r in d["rows"]:
        f = RL.parse_label(r["label"])
        assert RL.lane_reasons(dict(f, trl=r["trl"])) == [] and f["recup"] > 0
        di = r["dropin"]
        assert di["dWexh_pct"] <= 20.0 and di["dG_pct"] <= 20.0 and di["dEGT"] < 0
    best = max(d["rows"], key=lambda r: r["eff_el"])
    assert best["uid"] == d["mini"]["best"]["uid"] and best["eff_el"] == d["mini"]["best"]["eff"]
