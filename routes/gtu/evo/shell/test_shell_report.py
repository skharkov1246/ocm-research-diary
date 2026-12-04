#!/usr/bin/env python3
"""Проверки сводки CalculiX (shell_report.py) и генератора заданий AWS (make_jobs_evo_shell.py) — pytest.

Быстрые (без ccx, < 1 с каждая; данные — прошлый пакет aws/ccx_20261203T162922Z-ccd2, 49 случаев на сетке fine):
 1. Проверка элемента c048 (гладкий цилиндр) — отдельным блоком; ни одна элита и ни один эталон с ней не сравниваются;
    база системы — эталоны c021–c023 и c045–c047.
 2. Прочность: u = p99 ccx / допускаемое по зонам; число уникальных элит с u > 1 совпадает с независимым пересчётом в
    тесте и с планом 03.12.2026 (21 из 41 — FIXTURE).
 3. Тип моды — по энергии и направлению (подпись нового генератора); у прежнего — только место максимума, тип не ставится.
 4. Балки — по наборам STRUT_F, STRUT_R, FINGER; жёсткие связи и прежний общий максимум — в поле «нефизично».
 5. Полосы владельца и схема опор: band_check результата или пересчёт по freq_Hz; прежние результаты — схема determinate.
 6. Пары сеток (пакет 3): отношения частот и жёсткостей к паре на сетке fine.
 7. Сводка целиком (main): критерий частот — полосы ±15 %, схема по умолчанию rear_lat; прежний критерий — только «old».
 7а. Постановка шага 1 (решение владельца 04.12.2026): рабочая — шпонка по горячему; запертый рост — колонка
    чувствительности с подписью (пометки «не публиковать» нет), группы сводки разделены по постановке; колонки прочности
    strength_columns: рабочая (rear_lat hot_fit, без него — determinate того же генератора), rear_lat и both_x запертые,
    «хуже / лучше» против рабочей; итог — по конфигурации (сетка, колодки цапф, …): pin и вторая сетка — не дубли.
 8–14. Генератор заданий: пакеты 144 + 72 + 3, одно разбиение (каждый случай ровно в одной части), N ≥ 10 (по умолчанию 12),
    оценка машино-часов по формуле (140 с на случай, 6 процессов, 1,43 долл./ч — числа задания, FIXTURE), по умолчанию
    только план — без AWS и без записи файлов, формат заданий принимает runner.load_jobs, живой запуск — только --live
    с веткой и пройденной сухой проверкой, острова не пишутся без калибровки частот.
 15. Сухая проверка пакета: настоящий shell_ccx.run_batch читает файл случаев v2 (без ccx). Пока shell_ccx.run_batch
    передаёт ключ tag дважды, тест помечен xfail(strict): после исправления shell_ccx.py он станет XPASS — снять пометку.

С ccx (группа test_ccx_*: пропуск без ccx; грубая сетка, 1 поток, 3 моды без статики и без повтора «до верха покрытия»;
c021 — 36 с на машине, занятой соседними прогонами, 4.12.2026): результат нового генератора проходит
сводку — тип по энергии, балки по наборам, полосы из band_check, прочность по зонам.
"""
import glob
import json
import os
import shutil
import statistics
import sys
import tempfile

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import pytest  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import make_jobs_evo_shell as MJ  # noqa: E402
import shell_ccx as SC  # noqa: E402
import shell_model as SM  # noqa: E402
import shell_report as R  # noqa: E402

PAST = os.path.join(HERE, "aws", "ccx_20261203T162922Z-ccd2")
VER = os.path.join(HERE, "verify_elites.json")
HAS_PAST = bool(glob.glob(os.path.join(PAST, "*", "c*", "ccx_result.json")))
needs_past = pytest.mark.skipif(not HAS_PAST, reason="нет результатов прошлого пакета ccx в aws/")
needs_ccx = pytest.mark.skipif(shutil.which("ccx") is None, reason="нет ccx (CalculiX) в PATH")


_BLOCK = {}


def _past_block():
    if "b" not in _BLOCK:
        _BLOCK["b"] = R.ccx_from_dirs([PAST], [VER])
    return _BLOCK["b"]


def _group(b):
    assert len(b["groups"]) == 1        # прошлый пакет — одна конфигурация (сетка fine, схема determinate)
    return b["groups"][0]


# =========================================================================== 1. проверка элемента — не база сравнения
@needs_past
def test_no_canonical_comparison():
    b = _past_block()
    assert [e["tag"] for e in b["element_check"]] == ["c048"]
    e = b["element_check"][0]
    assert e["uid"] == "canonical" and "не эталон двигателя" in e["note"]
    assert 0.9 < e["ratio_to_donnell"] < 1.0           # цилиндр против Доннелла — свойство элемента, не двигателя
    rows = {r["tag"]: r for r in b["rows"]}
    assert rows["c048"]["role"] == R.ROLE_ELEM
    for r in b["rows"]:
        if r["tag"] != "c048":
            assert r["role"] != R.ROLE_ELEM and "donnell_Hz" not in r and "ratio_to_donnell" not in r
    gtxt = json.dumps(b["groups"], ensure_ascii=False)
    assert "c048" not in gtxt and "canonical" not in gtxt and "element_check" not in gtxt
    g = _group(b)
    assert g["cases"] == 48
    sh, ca = g["variants"]["оболочка"], g["variants"]["картридж (legacy)"]
    assert sh["references"] == ["c021", "c022", "c023"] and ca["references"] == ["c045", "c046", "c047"]
    f_ref = statistics.median(rows[t]["f1_Hz"] for t in ("c021", "c022", "c023"))
    assert sh["vs_references"]["f1_ref_median_Hz"] == pytest.approx(f_ref, abs=1e-3)
    assert "схема опор у них та же" in sh["vs_references"]["note"]
    lo, hi = sh["vs_references"]["ratio_f1_elite_to_ref"]
    f1 = [rows[t]["f1_Hz"] for t in rows if rows[t]["role"] == R.ROLE_ELITE and rows[t]["variant"] == "оболочка"]
    assert lo == pytest.approx(min(f1) / f_ref, abs=1e-3) and hi == pytest.approx(max(f1) / f_ref, abs=1e-3)


@needs_past
def test_roles_and_duplicates():
    b = _past_block()
    g = _group(b)
    ca = g["variants"]["картридж (legacy)"]
    assert ca["duplicates"] == {"c043": "c042"}          # c043 повторяет геном c042 — считается один раз
    assert g["variants"]["оболочка"]["elites_unique"] + ca["elites_unique"] == 41   # FIXTURE: состав verify_elites.json
    assert R.case_role({"uid": "canonical"}) == R.ROLE_ELEM
    assert R.case_role({"uid": "ref-o-гладкая оболочка"}) == R.ROLE_REF
    assert R.case_role({}, {"kind": "canonical"}) == R.ROLE_ELEM
    assert R.case_role({"role": "elite"}, {"kind": "canonical"}) == "elite"       # роль результата — главнее
    c48 = next(c for c in json.load(open(VER, encoding="utf-8"))["cases"] if c["tag"] == "c048")
    assert c48["role"] == "element_check"


# =========================================================================== 2. прочность
def _recount_u():
    """независимый пересчёт: уникальные элиты прошлого пакета, u = p99 / [K_ROUTE·σ0,2(T зоны INP)/SF_YIELD]"""
    cases = {c["tag"]: c for c in json.load(open(VER, encoding="utf-8"))["cases"]}
    T = {z["name"]: z["T"] for z in SM.INP["zones"]}
    seen, us = set(), {}
    for fn in sorted(glob.glob(os.path.join(PAST, "*", "c*", "ccx_result.json"))):
        tag = os.path.basename(os.path.dirname(fn))
        c = cases[tag]
        if c["kind"] != "elite" or tuple(c["genome"]) in seen:
            continue
        seen.add(tuple(c["genome"]))
        p = SM.decode(c["genome"])
        mat = "ti64" if p["route"] == "печать" else p["cast_mat"]
        k = SM.K_ROUTE["печать"] if p["route"] == "печать" else (SM.K_ROUTE["литьё_ti"] if mat == "ti64" else SM.K_ROUTE["литьё_сталь"])
        zs = json.load(open(fn, encoding="utf-8"))["ccx"]["zones"]
        us[tag] = max(v["vm_p99_MPa"] * 1e6 / (k * SM.mat_props(mat, T[z])["sy"] / SM.SF_YIELD) for z, v in zs.items())
    return us


@needs_past
def test_strength_count_matches_recount():
    us = _recount_u()
    s = _group(_past_block())["strength_all"]
    assert s["elites_unique"] == len(us)
    assert s["n_u_gt_1"] == sum(u > 1.0 for u in us.values())
    assert s["u_gt_1"] == sorted(t for t, u in us.items() if u > 1.0)
    assert s["n_u_near_1"] == sum(abs(u - 1.0) <= R.U_NEAR for u in us.values())
    # план 03.12.2026, разд. 2: «ccx p99 по зоне выше допускаемого у 21 из 41 уникальной элиты» — FIXTURE (числа плана)
    assert (s["n_u_gt_1"], s["elites_unique"]) == (21, 41)   # FIXTURE
    rows = {r["tag"]: r for r in _past_block()["rows"]}
    st = rows["c034"]["strength"]
    assert st["zone_max"] == "передняя рама и вход" and st["u_max"] == pytest.approx(us["c034"], rel=1e-3)
    one = next(z for z in st["rows"] if z["zone"] == st["zone_max"])
    assert one["u"] == pytest.approx(one["p99_MPa"] / one["allow_MPa"], rel=1e-3)


# =========================================================================== 3–4. тип моды и балки (синтетика — FIXTURE)
def _new_result():
    """синтетический результат нового генератора (FIXTURE: числа придуманы, только форма полей)"""
    modes = [dict(f_Hz=40.0, energy={"стенка": 0.15, "обечайка": 0.0, "ротор": 0.6, "горячая часть": 0.2, "балки": 0.05,
                                     "внутренние детали": 0.0, "бобышки опор": 0.0},                       # FIXTURE
                  dir={"x": 0.97, "y": 0.02, "z": 0.01}, rotor_dir={"x": 0.98, "y": 0.01, "z": 0.01}, rigid=0.95,       # FIXTURE
                  rigid_dir={"вбок (x)": 0.97, "вертикально (y)": 0.02, "вдоль оси (z)": 0.01, "крен (вокруг оси)": 0.0},
                  ring={"on": "стенка", "z": 0.4, "n0": 0.0, "n1": 1.0, "n2": 0.0, "n3p": 0.0}, kind="старый текст"),
             dict(f_Hz=150.0, energy={"стенка": 0.01, "обечайка": 0.0, "ротор": 0.9, "горячая часть": 0.04, "балки": 0.05,
                                      "внутренние детали": 0.0, "бобышки опор": 0.0},                      # FIXTURE
                  dir={"x": 0.0, "y": 0.0, "z": 1.0}, rotor_dir={"x": 0.0, "y": 0.0, "z": 1.0}, rigid=0.3,
                  rigid_dir={"вбок (x)": 0.0, "вертикально (y)": 0.0, "вдоль оси (z)": 1.0, "крен (вокруг оси)": 0.0},
                  ring={"on": "стенка", "z": 0.4, "n0": 1.0, "n1": 0.0, "n2": 0.0, "n3p": 0.0})]
    fr = [m["f_Hz"] for m in modes]
    return dict(uid="x1", variant="оболочка", role="elite", mounts="rear_lat",
                ccx=dict(mesh="coarse", mounts="rear_lat", cartridge=None, extra_masses=True, perturbation=False, freq_Hz=fr,
                         modes=modes, bands=SC.band_check(fr, cover_Hz=650.0), k_x_N_m=2.0e8, k_y_N_m=4.0e8,      # FIXTURE
                         beam_vm_max_MPa={"STRUT_F": 300.0, "STRUT_R": 500.0, "FINGER": 900.0},                    # FIXTURE
                         stiff_vm_max_MPa_nonphysical={"ROTOR": 20000.0, "PATCH": 3000.0}, stiff_note="нефизично",  # FIXTURE
                         zones={"корпус ступени 2": dict(vm_max_MPa=200.0, vm_p99_MPa=150.0, vm_median_MPa=80.0)}))  # FIXTURE


def test_mode_kind_by_energy():
    r = R.ccx_row("c900", _new_result(), {"tag": "c900", "uid": "x1", "kind": "elite", "variant": "оболочка",
                                          "genome": SM.encode(SM.reference_params("оболочка", "гладкая оболочка")).tolist()})
    k = [m["kind"] for m in r["modes"]]
    assert k == ["двигатель вбок (x)", "ротор осевая"]          # по энергии и направлению, а не сохранённый текст
    assert all("энергия" in m["kind_source"] for m in r["modes"])
    assert r["mounts"] == "rear_lat" and r["mounts_source"] == "поле результата" and r["generator"] == "с 04.12.2026"


@needs_past
def test_mode_kind_old_generator_not_mechanism():
    rows = {r["tag"]: r for r in _past_block()["rows"]}
    m = rows["c000"]["modes"][0]
    assert m["kind"] is None and m["kind_max_place"] == "корпус" and "по месту наибольшего смещения" in m["kind_source"]
    g = _group(_past_block())
    assert g["variants"]["оболочка"]["first_mode_kind_elites"] == {"нет подписи по энергии (прежний генератор)": 21}


def test_beams_by_sets_new():
    r = R.ccx_row("c900", _new_result(), None)
    b = r["beams"]
    assert b["physical_MPa"] == {"STRUT_F": 300.0, "STRUT_R": 500.0, "FINGER": 900.0}
    assert set(b["nonphysical_MPa"]) == {"ROTOR", "PATCH"}
    assert not set(b["physical_MPa"]) & set(b["nonphysical_MPa"])


@needs_past
def test_beams_old_generator_nonphysical():
    rows = {r["tag"]: r for r in _past_block()["rows"]}
    raw = json.load(open(os.path.join(PAST, "evo-shell-ccx-p0", "c000", "ccx_result.json"), encoding="utf-8"))
    b = rows["c000"]["beams"]
    assert b["physical_MPa"] == {"STRUT_F": None, "STRUT_R": None, "FINGER": None}
    (v,) = b["nonphysical_MPa"].values()
    assert v == pytest.approx(raw["ccx"]["beam_expanded_vm_max_MPa"], abs=0.1) and "нефизично" in b["note"]


# =========================================================================== 5. полосы и схема опор
@needs_past
def test_bands_and_mounts_old_generator():
    rows = {r["tag"]: r for r in _past_block()["rows"]}
    r = rows["c000"]
    assert r["mounts"] == "determinate" and "NMR 2" in r["mounts_source"] and r["generator"] == "до 04.12.2026"
    fr = r["freq_Hz"]
    inside = [x for x in SM.band_margin(fr, unc=1.0) if not x["ok"]]
    assert r["bands"]["n_violations"] == len(inside) > 0
    assert r["bands"]["status"] == "нарушение" and "пересчёт" in r["bands"]["source"]
    assert r["bands"]["cover_Hz"] == pytest.approx(max(fr))       # прежний пакет: 12 мод, полосы выше — не проверены


def test_bands_new_generator_from_result():
    r = R.ccx_row("c900", _new_result(), None)
    assert r["bands"]["source"].startswith("band_check ccx")
    assert r["bands"]["status"] == "ok" and r["bands"]["n_violations"] == 0       # 40 и 150 Гц — вне полос (FIXTURE)


# =========================================================================== 6. пары сеток
def test_mesh_pairs():
    a, b = _new_result(), _new_result()
    b["ccx"]["mesh"] = "xfine"
    b["ccx"]["freq_Hz"] = [36.0, 140.0]                                    # FIXTURE
    b["ccx"]["k_x_N_m"] = 1.8e8                                            # FIXTURE
    ra = R.ccx_row("c000_rear_lat", a, {"tag": "c000_rear_lat", "uid": "x1", "kind": "elite", "variant": "оболочка"})
    rb = R.ccx_row("c000_rear_lat_mesh180", b, {"tag": "c000_rear_lat_mesh180", "uid": "x1", "kind": "elite", "variant": "оболочка",
                                                "pair": "c000_rear_lat", "pack": 3})
    (p,) = R.mesh_pairs([ra, rb])
    assert p["pair"] == "c000_rear_lat" and p["f_ratio_first"] == [0.9, pytest.approx(140 / 150, abs=1e-4)]
    assert p["k_ratio"]["k_x_N_m"] == pytest.approx(0.9) and p["k_ratio"]["k_y_N_m"] == pytest.approx(1.0)


# =========================================================================== 7. сводка целиком
@needs_past
def test_report_main_ccx_only(tmp_path):
    out = tmp_path / "r.json"
    R.main(["--ccx-dir", PAST, "--cases", VER, "--out", str(out), "--date", "2026-12-04"])
    d = json.load(open(out, encoding="utf-8"))
    fq = d["criteria"]["freq"]
    assert fq["half_width"] == 0.15 and fq["mounts_default"] == "rear_lat"
    assert {b["name"] for b in fq["bands"]} == {"1× ротор", "2× ротор", "50 Гц", "100 Гц"}
    assert "f_margin" not in d["criteria"] and fq["old"]["f_margin"] == SM.F_MARGIN
    assert "не откалибрована" in d["status"] or "откалибрована" in d["status"]
    assert d["ccx"]["groups"][0]["strength_all"]["n_u_gt_1"] == 21      # FIXTURE (план 03.12.2026)
    assert d["variants"] == {}


# =========================================================================== 8–14. генератор заданий
def test_plan_counts_and_partition():
    pl = MJ.plan(12, mesh_name="xfine")          # как будто сетка 180 × 360 в shell_ccx есть
    assert pl["counts"] == {1: 144, 2: 72, 3: 3} and pl["cases_total"] == 219   # FIXTURE: 48 × 3, 24 × 3, 3 (план пакетов)
    assert MJ.N_PARTS_DEFAULT == 12
    idx = sorted(k for p in MJ.partition(len(pl["fine"]), 12) for k in p)
    assert idx == list(range(len(pl["fine"])))                           # одно разбиение: каждый случай ровно один раз
    p1 = [c for c in pl["fine"] if c["pack"] == 1]
    assert {c["mounts"] for c in p1} == set(MJ.SCHEMES) and MJ.SCHEMES[0] == "rear_lat"
    assert {c["src_tag"] for c in p1} == {f"c{k:03d}" for k in range(48)}            # c048 (проверка элемента) — нет
    assert all(c.get("cartridge") == "legacy" for c in p1 if c["variant"] == "картридж")
    assert all("cartridge" not in c for c in p1 if c["variant"] == "оболочка")
    p2 = [c for c in pl["fine"] if c["pack"] == 2]
    assert {c["src_tag"] for c in p2} == {f"c{k:03d}" for k in range(24, 48)} and all(c["cartridge"] == "sleeve" for c in p2)
    conv = {c["src_tag"]: c for c in pl["conv"]}
    assert set(conv) == {"c000", "c021", "c028"} and all(c["mounts"] == "rear_lat" for c in conv.values())
    assert conv["c028"]["cartridge"] == "sleeve" and conv["c028"]["pair"] == "c028_rear_lat_sleeve"
    tags = {c["tag"] for c in pl["fine"]}
    assert all(c["pair"] in tags for c in conv.values())                 # пара пакета 3 — случай пакетов 1–2
    assert [p["conv"] for p in pl["parts"][:3]] == [[c["tag"]] for c in pl["conv"]]
    assert all(p["pack1"] == 12 and p["pack2"] == 6 for p in pl["parts"])   # N кратно 12 — части одинаковы
    for bad in (9, 0, 5):
        with pytest.raises(MJ.PlanError):
            MJ.plan(bad)
    with pytest.raises(MJ.PlanError):
        MJ.plan(1000)


def test_plan_blocked_without_conv_mesh():
    pl = MJ.plan(12, mesh_name=None)
    assert pl["conv_blocked"] and pl["cases_total"] == 216 and all(not p["conv"] for p in pl["parts"])   # FIXTURE: 144 + 72
    jb = MJ.jobs_v2(pl)
    assert all("mesh180" not in j["command"] for j in jb["jobs"]) and "НЕ ЗАПИСАН" in jb["packs"]["3"]
    has = any(m.get("nz") == 180 and m.get("nt") == 360 for m in SC.MESH.values())
    assert (MJ.conv_mesh_name() is not None) == has
    assert MJ.plan(12)["conv_blocked"] == (not has)                     # без сетки 180 × 360 пакет 3 не пишется


def test_plan_estimate_formula():
    # числа задания (FIXTURE): медиана 140 с на случай при 10 потоках, 6 процессов на машину, c7a.16xlarge спот 1,43 долл./ч
    assert (MJ.T_CASE_S, MJ.WORKERS, MJ.THREADS, MJ.PRICE_H) == (140.0, 6, 10, 1.43)   # FIXTURE
    pl = MJ.plan(12, mesh_name=None)
    e = pl["estimate"]
    per_part = 18 * 140.0 / 6 / 60.0                                       # 18 случаев на часть
    assert e["machine_h_low"] == pytest.approx(12 * (per_part + MJ.SETUP_MIN) / 60.0, abs=0.01)
    assert e["usd_low"] == pytest.approx(e["machine_h_low"] * 1.43, abs=0.02)
    assert e["compute_machine_h_low"] == pytest.approx(216 * 140.0 / 6 / 3600.0, abs=0.01)
    scaled = (12 * 140.0 * MJ.N_MODES_P1 / 12 + 6 * 140.0 * MJ.N_MODES_SLEEVE / 12) / 6 / 60.0
    assert e["machine_h_scaled"] == pytest.approx(12 * (scaled + MJ.SETUP_MIN) / 60.0, abs=0.01)
    assert e["machine_h_scaled"] > e["machine_h_low"]
    for p in pl["parts"]:
        assert 20 <= p["max_min"] <= 720 and p["max_min"] >= p["compute_min_scaled"] + MJ.SETUP_MIN
    plc = MJ.plan(12, mesh_name="xfine")
    assert plc["estimate"]["mesh_factor"] == pytest.approx(2.25 ** 1.5, abs=1e-3)
    assert plc["parts"][2]["compute_min_low"] > pl["parts"][2]["compute_min_low"]   # пакет 3 удлиняет свои части


def test_plan_default_no_aws_no_write(tmp_path, monkeypatch, capsys):
    for k in ("JOBS_V2", "CASES_V2", "CASES_V2_MESH", "OUT"):
        monkeypatch.setattr(MJ, k, str(tmp_path / f"{k}.json"))

    def boom(*_a, **_k):
        raise AssertionError("план не должен запускать процессы")
    monkeypatch.setattr(MJ.subprocess, "run", boom)
    monkeypatch.setattr(MJ, "preflight_plan", lambda pl: {})          # сухая проверка — отдельный тест (15)
    had_boto = "boto3" in sys.modules
    assert MJ.main([]) == 0
    assert MJ.main(["--plan", "--n-parts", "16"]) == 0
    assert list(tmp_path.iterdir()) == []                              # ничего не записано
    assert ("boto3" in sys.modules) == had_boto                        # AWS-клиент не загружался
    txt = capsys.readouterr().out
    assert "без AWS" in txt and "машино-ч" in txt and "144 случаев" in txt and "72 случаев" in txt   # FIXTURE: план пакетов
    assert MJ.main(["--n-parts", "9"]) == 2                            # меньше 10 частей — отказ


def test_jobs_v2_valid_for_runner(tmp_path):
    sys.path.insert(0, os.path.dirname(MJ.RUNNER))
    import runner
    for mesh in (None, "xfine"):
        pl = MJ.plan(12, mesh_name=mesh)
        fn = tmp_path / f"jobs_{mesh}.json"
        fn.write_text(json.dumps(MJ.jobs_v2(pl), ensure_ascii=False), encoding="utf-8")
        jobs = runner.load_jobs(str(fn))
        assert len(jobs) == 12 and len({j.name for j in jobs}) == 12
        assert all(j.container == "ubuntu:24.04" and j.image == "al2023" and 20 <= j.max_min <= 720 for j in jobs)
        assert all("--batch routes/gtu/evo/shell/verify_ccx_v2.json" in j.command and "--mesh fine" in j.command for j in jobs)
        assert all(f"--n-parts 12" in j.command and f"--part {k}" in j.command for k, j in enumerate(jobs))
        n_conv = sum("verify_ccx_v2_mesh.json" in j.command for j in jobs)
        assert n_conv == (3 if mesh else 0)


def _live_env(tmp_path, monkeypatch, ok=True):
    calls = []
    monkeypatch.setattr(MJ.subprocess, "run", lambda *a, **k: calls.append(a) or (_ for _ in ()).throw(AssertionError("запуск")))
    for k in ("JOBS_V2", "CASES_V2", "CASES_V2_MESH"):
        monkeypatch.setattr(MJ, k, str(tmp_path / f"{k}.json"))
    pf = dict(ok=True, error=None, read=1, cases=1) if ok else dict(ok=False, error="FIXTURE: отказ читателя", read=0, cases=1)
    monkeypatch.setattr(MJ, "preflight_plan", lambda pl: {"fine": pf})
    return calls


def test_live_refuses_without_branch(tmp_path, monkeypatch):
    calls = _live_env(tmp_path, monkeypatch)
    assert MJ.main(["--live"]) == 2 and calls == []


def test_live_refuses_failed_preflight(tmp_path, monkeypatch):
    calls = _live_env(tmp_path, monkeypatch, ok=False)
    assert MJ.main(["--live", "--branch", "b"]) == 2 and calls == []


def test_live_refuses_missing_files(tmp_path, monkeypatch):
    calls = _live_env(tmp_path, monkeypatch)
    assert MJ.main(["--live", "--branch", "b"]) == 2 and calls == []          # файлы не записаны


def test_live_refuses_jobs_mismatch(tmp_path, monkeypatch):
    calls = _live_env(tmp_path, monkeypatch)
    pl = MJ.plan(12, mesh_name=None)
    for k in ("JOBS_V2", "CASES_V2", "CASES_V2_MESH"):
        (tmp_path / f"{k}.json").write_text(json.dumps({"jobs": []}), encoding="utf-8")
    assert MJ.jobs_v2(pl)["jobs"] != []
    assert MJ.main(["--live", "--branch", "b"]) == 2 and calls == []          # файл заданий не совпадает с планом


def test_live_refuses_dirty_tree_and_checks_imported_code(tmp_path, monkeypatch):
    """ревью 04.12.2026: незакоммиченные правки модулей, которые импортирует shell_ccx (evo, funnel, materials.json), — отказ"""
    calls = _live_env(tmp_path, monkeypatch)
    seen = {}

    def write_all(pl):
        (tmp_path / "JOBS_V2.json").write_text(json.dumps(MJ.jobs_v2(pl)), encoding="utf-8")
        for k in ("CASES_V2", "CASES_V2_MESH"):
            (tmp_path / f"{k}.json").write_text("{}", encoding="utf-8")
    monkeypatch.setattr(MJ, "plan", (lambda f: (lambda n, **k: (lambda pl: (write_all(pl), pl)[1])(f(n, **k))))(MJ.plan))
    monkeypatch.setattr(MJ, "git_dirty", lambda paths: seen.setdefault("paths", list(paths)) and ["routes/gtu/funnel/parts_model.py"])
    assert MJ.main(["--live", "--branch", "b"]) == 2 and calls == []
    for p in ("routes/gtu/evo", "routes/gtu/funnel", "routes/gtu/platform/fea/materials.json"):
        assert p in seen["paths"], p


def test_live_positive_path_calls_runner(tmp_path, monkeypatch):
    calls = _live_env(tmp_path, monkeypatch)

    def write_all(pl):
        (tmp_path / "JOBS_V2.json").write_text(json.dumps(MJ.jobs_v2(pl)), encoding="utf-8")
        for k in ("CASES_V2", "CASES_V2_MESH"):
            (tmp_path / f"{k}.json").write_text("{}", encoding="utf-8")
    monkeypatch.setattr(MJ, "plan", (lambda f: (lambda n, **k: (lambda pl: (write_all(pl), pl)[1])(f(n, **k))))(MJ.plan))
    monkeypatch.setattr(MJ, "git_dirty", lambda paths: [])
    monkeypatch.setattr(MJ.subprocess, "run", lambda cmd, **k: calls.append(cmd) or type("R", (), {"returncode": 0})())
    assert MJ.main(["--live", "--branch", "b"]) == 0
    assert len(calls) == 1 and "--live" in calls[0] and calls[0][calls[0].index("--branch") + 1] == "b"


def test_merged_and_nsga_need_islands(capsys):
    """ревью 04.12.2026: --merged-*/--nsga-* без --islands прежде молча пропускались"""
    assert MJ.main(["--merged-o", "m.json"]) == 2
    assert "--islands" in capsys.readouterr().err
    assert MJ.main(["--nsga-k", "n.json"]) == 2
    assert MJ.main(["--islands", "--nsga-o", "n.json"]) == 2                  # nsga без merged своего варианта
    assert MJ.main(["--allow-uncalibrated"]) == 2


def test_islands_guard(tmp_path, monkeypatch):
    monkeypatch.setattr(MJ, "OUT", str(tmp_path / "jobs_isl.json"))
    monkeypatch.setattr(MJ, "VER", str(tmp_path / "ver.json"))
    assert not SM.freq_unc_info()["calibrated"]
    assert MJ.main(["--islands", "--write"]) == 2                       # без калибровки частот — отказ
    assert not os.path.exists(MJ.OUT)
    assert MJ.main(["--islands"]) == 0 and not os.path.exists(MJ.OUT)   # план островов — без записи
    assert MJ.main(["--islands", "--write", "--allow-uncalibrated"]) == 0 and os.path.exists(MJ.OUT)
    jobs = json.load(open(MJ.OUT, encoding="utf-8"))["jobs"]
    assert jobs and all(j["command"].endswith(" --allow-uncalibrated") for j in jobs)   # иначе run-part на машине откажет
    assert MJ.main(["--islands", "--live"]) == 2


# =========================================================================== 15. сухая проверка пакета
def test_preflight_cases_valid(monkeypatch):
    monkeypatch.setattr(SC, "run", lambda *a, **k: (_ for _ in ()).throw(AssertionError("ccx не вызывается")))
    for n in (10, 12):
        pf = MJ.preflight_plan(MJ.plan(n, mesh_name=None))
        assert pf["fine"]["ok"] and pf["fine"]["read"] == 216 and pf["fine"]["each_once"], pf   # FIXTURE: 144 + 72 случаев


def test_batch_reader_reads_v2_cases():
    """настоящий shell_ccx.run_batch должен читать файл случаев с полем tag (verify_elites.json и verify_ccx_v2.json);
    отказ здесь — дефект shell_ccx.py: живой запуск пакета упадёт на первой строке каждой части"""
    pf = MJ.preflight_plan(MJ.plan(12, mesh_name=None))
    assert pf["fine"]["ok"], (f"shell_ccx.run_batch не читает случаи: {pf['fine']['error']} — в shell_ccx.py строку "
                              f"mine = [dict(dflt, **c, …, tag=…)] заменить на dict(dflt, **dict(c, …, tag=…))")


# =========================================================================== с ccx: результат нового генератора → сводка
@needs_ccx
def test_ccx_report_end_to_end():
    cases = {c["tag"]: c for c in json.load(open(VER, encoding="utf-8"))["cases"]}
    c = cases["c021"]
    p = SM.reference_params(c["variant"], c["reference"])
    td = tempfile.mkdtemp(prefix="shell_report_ccx_")
    try:
        # cover_retry=0: без повтора «до верха покрытия» (повтор поднимает 3 моды до ~48 и время ccx в разы — тест о сводке)
        res = SC.run(p, c["variant"], td, mesh="coarse", tag="case", threads=1, mounts="determinate", n_modes=3, statics=False,
                     cover_retry=0, keep_frd=False)
        assert len(res["ccx_attempts"]) == 1
        assert res.get("rc") == 0, res.get("error")
        wrap = dict(uid=c["uid"], variant=c["variant"], role=R.case_role({}, c), mounts=res["mounts"], ccx=res)
        r = R.ccx_row("c021", wrap, c)
        assert r["role"] == R.ROLE_REF and r["mounts"] == "determinate" and r["generator"] == "с 04.12.2026"
        assert all(m["kind"] and "энергия" in m["kind_source"] for m in r["modes"])
        assert r["modes"][0]["kind"] != "горячая часть на клетке"            # план, п. 1: c021 мода 1 — не «горячая часть»
        assert set(r["beams"]["physical_MPa"]) == {"STRUT_F", "STRUT_R", "FINGER"}
        assert r["bands"]["source"].startswith("band_check ccx")
        assert r["strength"] and r["strength"]["u_max"] > 0
    finally:
        shutil.rmtree(td, ignore_errors=True)


def test_strength_marks_thermal_lock():
    """решение владельца 04.12.2026: рабочая постановка — шпонка по горячему (hot_fit); запертый рост — колонка
    чувствительности с подписью (прежняя пометка «не публиковать до решения» снята), в отбор не идёт; основа E и k_z — в строке"""
    case = dict(kind="elite", uid="u", variant="оболочка", genome=list(SM.encode(SM.reference_params("оболочка"))), tag="c000")
    zones = {z["name"]: dict(vm_p99_MPa=100.0, vm_median_MPa=50.0) for z in SM.INP["zones"]}   # FIXTURE: условные напряжения
    ccx = dict(mounts="rear_lat", zones=zones, freq_Hz=[70.0], thermal_lock_step1={"MR": "x"}, hot_fit=False,  # FIXTURE
               strength_step1_note="шаг 1 включает тепловую реакцию опор", E_basis=dict(static="E(20 °C)"), k_z_N_m=1.8e8,
               support_reaction_step1=dict(pads_N={"MA": [-3.6e5, 1.0, 2.0], "MR": [3.5e5, None, None]}, sum_N=[0, 1, 2]))
    r = R.ccx_row("c000", dict(uid="u", variant="оболочка", ccx=ccx), case)
    st = r["strength"]
    assert st["growth"] == "locked" and st["working_step1"] is False and st["thermal_lock_step1"] == {"MR": "x"}
    assert "publishable" not in st and "запертый рост" in st["posture"] and st["note"]
    assert r["growth"] == "locked" and R.group_key(r)[3] == "locked"
    assert r["k_z_N_m"] == 1.8e8 and r["E_basis"]["static"] == "E(20 °C)"
    assert r["support_reaction_step1"]["max_pad"] == dict(pad="MA", dir="x", N=-3.6e5)
    fit = R.ccx_row("c000", dict(uid="u", variant="оболочка", ccx=dict(ccx, thermal_lock_step1={}, hot_fit=True)), case)
    assert fit["strength"]["growth"] == "hot_fit" and fit["strength"]["working_step1"] is True and "note" not in fit["strength"]
    det = R.ccx_row("c000", dict(uid="u", variant="оболочка", ccx=dict(ccx, mounts="determinate", thermal_lock_step1={},
                                                                        hot_fit=False)), case)
    assert det["strength"]["growth"] == "free" and det["strength"]["working_step1"] is True
    old = R.ccx_row("c000", dict(uid="u", variant="оболочка", ccx=dict(zones=zones, freq_Hz=[70.0])), case)   # прежний генератор
    assert old["growth"] == "free" and old["mounts"] == "determinate" and old["generator"] == "до 04.12.2026"


def test_strength_columns_working_and_locked():
    """колонки прочности (решение владельца 04.12.2026): рабочая — rear_lat с подгонкой по горячему, без неё — determinate
    того же генератора (тот же шаг 1); запертый рост rear_lat и both_x — отдельно, с числом «хуже / лучше» против рабочей.
    Итог — по конфигурации (ревью 04.12.2026): колодки pin и вторая сетка — свои блоки, не дубли и не двойной счёт; determinate
    прежнего генератора в колонки не идёт; при прогоне rear_lat с подгонкой значение рабочей колонки — из него"""
    zones_of = lambda k: {z["name"]: dict(vm_p99_MPa=k * 100.0, vm_median_MPa=50.0) for z in SM.INP["zones"]}   # FIXTURE
    genomes = (list(SM.encode(SM.reference_params("оболочка"))), [0.5] * SM.DIM)
    allow = [min(R.zone_allow_Pa(SM.decode(g), z["name"])[0] for z in SM.INP["zones"]) / 1e8 for g in genomes]  # u = 1 при k = allow

    def row(j, tag, src, k, mounts=None, hot_fit=False, lock=None, mesh="fine", pad_bc="clamp", old=False):
        case = dict(kind="elite", uid=f"u{j}", variant="оболочка", genome=genomes[j], tag=tag, src_tag=src)
        ccx = dict(zones=zones_of(k * allow[j]), freq_Hz=[70.0], mesh=mesh)
        if not old:                       # прежний генератор (до 04.12.2026): нет полей mounts, pad_bc, hot_fit
            ccx.update(mounts=mounts, thermal_lock_step1=lock or {}, hot_fit=hot_fit, pad_bc=pad_bc)
            case["mounts"] = mounts
        return R.ccx_row(tag, dict(uid=f"u{j}", variant="оболочка", ccx=ccx), case)

    rows = []
    for j in range(2):
        for mounts, lock, k in (("determinate", None, 0.9), ("rear_lat", {"MR": "x"}, 1.2), ("both_x", {"MB": "x"}, 0.8)):
            rows.append(row(j, f"c00{j}_{mounts}", f"c00{j}", k, mounts=mounts, lock=lock))
    cols = R.strength_columns(rows)
    assert len(cols["rows"]) == 2 and all(t["working_source"] == "determinate (тот же шаг 1)" for t in cols["rows"])
    assert len(cols["summary"]) == 1
    sm = cols["summary"][0]
    assert (sm["generator"], sm["mesh"], sm["pad_bc"], sm["variant"]) == ("с 04.12.2026", "fine", "clamp", "оболочка")
    assert sm["working"]["elites_unique"] == 2 and sm["working"]["n_u_gt_1"] == 0
    assert sm["rear_lat_locked"]["n_u_gt_1"] == 2 and sm["rear_lat_locked"]["worse"] == 2
    assert sm["both_x_locked"]["better"] == 2 and sm["both_x_locked"]["worse"] == 0
    # прогон rear_lat с подгонкой главнее determinate — и подпись, и число из него (u 1,1 против 0,9 у determinate)
    fit = row(0, "c000_fit", "c000", 1.1, mounts="rear_lat", hot_fit=True)
    assert fit["growth"] == "hot_fit"
    cols2 = R.strength_columns(rows + [fit])
    t0 = next(t for t in cols2["rows"] if t["case"] == "c000")
    assert t0["working_source"] == "rear_lat hot_fit" and t0["working"]["tag"] == "c000_fit"
    assert abs(t0["working"]["u_max"] - 1.1) < 1e-6 and cols2["summary"][0]["working"]["n_u_gt_1"] == 1
    assert cols2["summary"][0]["rear_lat_locked"]["worse"] == 2           # 1,2 против 1,1 и против 0,9
    # determinate прежнего генератора (без поля mounts в результате) — не рабочая колонка: шаг 1 у него другой
    old = row(0, "c000_old", "c000", 1.3, old=True)
    assert (old["generator"], old["mounts"], old["growth"]) == ("до 04.12.2026", "determinate", "free")
    cols3 = R.strength_columns(rows + [old])
    assert cols3["summary"] == cols["summary"] and all(t["generator"] == "с 04.12.2026" for t in cols3["rows"])
    # тот же геном с шарнирными цапфами и на второй сетке — свои конфигурации: не дубль, не двойной счёт
    pin = row(0, "c000_rear_lat_pin", "c000", 1.2, mounts="rear_lat", hot_fit=True, pad_bc="pin")
    xf = row(0, "c000_rear_lat_xfine", "c000", 1.05, mounts="rear_lat", hot_fit=True, mesh="xfine")
    cols4 = R.strength_columns(rows + [pin, xf])
    blk = {(b["mesh"], b["pad_bc"]): b for b in cols4["summary"]}
    assert set(blk) == {("fine", "clamp"), ("fine", "pin"), ("xfine", "clamp")}
    assert not any(t["duplicate"] for t in cols4["rows"])
    assert blk[("fine", "clamp")]["working"]["elites_unique"] == 2 and blk[("fine", "clamp")]["working"]["n_u_gt_1"] == 0
    assert blk[("fine", "pin")]["working"]["elites_unique"] == 1 and blk[("fine", "pin")]["working"]["n_u_gt_1"] == 1
    assert blk[("xfine", "clamp")]["working"]["elites_unique"] == 1 and blk[("xfine", "clamp")]["working"]["n_u_gt_1"] == 1
    # повтор генома в той же конфигурации (как c043 — c042) — дубль, в итог не входит
    rep = row(0, "c009_determinate", "c009", 1.4, mounts="determinate")
    cols5 = R.strength_columns(rows + [rep])
    assert [t["case"] for t in cols5["rows"] if t["duplicate"]] == ["c009"]
    assert cols5["summary"][0]["working"]["elites_unique"] == 2 and cols5["summary"][0]["working"]["n_u_gt_1"] == 0
    # группы сводки — и по колодкам цапф
    b = R.ccx_block(rows + [pin])
    assert {(g["growth"], g["pad_bc"]) for g in b["groups"]} == {("free", "clamp"), ("locked", "clamp"), ("hot_fit", "pin")}
    assert R.ccx_block(rows)["strength_columns"]["summary"][0]["working"]["n_u_gt_1"] == 0
