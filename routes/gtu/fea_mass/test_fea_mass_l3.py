#!/usr/bin/env python3
"""Режим L3 массовой 3D-прочности (fea_mass.py prepare --l3-select) и сборщик задач AWS make_jobs_fea_mass.py.

Проверки:
1. колесо случая = аргументы impeller.py ступени файла заданий L2 (отпечаток как funnel_l2._stage_fp), чужой отпечаток - отказ;
2. без полей режима L3 (wheel_args, disc_bore) case_parts = parts3d.variant_parts - прежние режимы не меняются;
3. файл случаев fea3d_cases_l3_v33.json воспроизводится prepare_from_l3 из отбора L3 v3.3 и записанного в нём файла заданий
   (8 вариантов, 16 колёс, те же, что у SU2 L3); fea3d_cases_l3_v34_choke.json - из отбора v3.4 choke и его заданий уровня 3:
   колёса - те же, что у SU2 L3 v3.4 (с углом атаки), каждое проходит правило запаса по запиранию; перепись сеток - по нему;
4. CHAIN сборщика покрывает все модули и файлы репозитория, которые fea_mass загружает при счёте (иначе пин sha256 не ловит
   правку, которая меняет итог);
5. сетка: корень пера блиска, пересекающий срез сектора, центрируется поворотом (раньше - отказ Gmsh «Different number of
   points»), вставная лопатка строится (раньше - UnboundLocalError r_ft);
6. смета, модель времени и памяти, потоки ccx, скорость процессора (локально против c7a), частоты сетки сходимости ND 0..N,
   выбор K, Kc и T сборщика - на придуманных числах (FIXTURE, правило 18); файл задач, если
   собран, - пины (по файлам в коммите, последним менявшем файл задач: что считалось), команды, отрезки частот; файл задач,
   собранный текущим кодом во временную папку (без ccx), - пины по текущим файлам;
7. пересборка на новом отборе: аргумент impeller.py сверх записи уровня 1 (incidence - раскрытие входа) доходит до колеса,
   неизвестный - отказ; файл заданий со ссылкой source на прежний находит записи уровня 1; имена файлов - от файла случаев;
8. FEA3D_CCX_THREADS: без неё - один поток, как прежде; повтор ccx после «too many cutbacks» - только после отказа, вход тот же
   плюс *CONTROLS в каждом шаге *STATIC.
9. запас по разрушающей частоте при 120 % - по решённому шагу 120 % (post3d.burst_margin_120), пересчёт от 100 % - только без
   шага, основание - в причине отказа, сводке варианта и выгрузке уровня 1; reverdict - вердикты заново по сохранённым частям
   (без ccx) со сменой вердикта и code_sha расчёта (FIXTURE); слияние частей другого кода - вердикты заново текущим кодом,
   вердикты деталей, вариантов, выгрузка уровня 1 и сводка согласованы, сводка варианта прежнего формата (пересчёт от 100 %, без
   основания) пересчитана; части текущего кода - итог байт в байт как у прежнего write_merge (версия fea_mass.py из истории git);
10. отпечаток кода сетки, входа ccx и времени (mesh_code_sha): правка вердиктов его не меняет, правка сетки - меняет; сетка и
   входы ccx строятся без post3d; перепись, замер и части пишут его; сборщик принимает прежние записи (без поля) по тому же
   code_sha или по пинам версии файла задач в истории git, чужой код - отказ;
10а. записи до отпечатка (перепись v3.3 и v3.4, замер v3.3) несут аттестацию mesh_code_sha и mesh_code_basis - сборщик принимает их
   без git, аттестация = запасной путь по истории; запасной путь: коммит без родителей (граничный мелкого клона) - «истории нет»,
   файлы по пинам с другим code_sha - отказ, с тем же code_sha, но другим кодом сетки - отказ (история-заглушка, FIXTURE); сборщик
   (build, main --calib-from) на записи чужого mesh_code_sha - отказ; слияние частей разного mesh_code_sha - отказ; входы файлов
   задач (перепись, замер) - те же записи: sha256 файла без двух строк аттестации = записанному в файле задач.
Файлы задач и случаев - записи: проверки не зависят от истории git (squash-слияние PR, мелкий клон) - внутренняя согласованность
всегда, сверка с файлами - по диску или коммиту записи, если история надёжна, иначе skip с пояснением.
Запуск: python3 -m pytest -q -p no:cacheprovider test_fea_mass_l3.py
"""
import ast
import copy
import gzip
import hashlib
import importlib.util
import json
import math
import os
import re
import shutil
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
FUNNEL = os.path.join(os.path.dirname(HERE), "funnel")
sys.path.insert(0, HERE)
import fea_mass as F                 # noqa: E402
import parts3d as P                  # noqa: E402
import geom3d as G                   # noqa: E402
import post3d as Q                   # noqa: E402
import make_jobs_fea_mass as MJ      # noqa: E402

CASES = os.path.join(HERE, MJ.CASES)
JOBS = MJ.names(os.path.join(HERE, MJ.CASES))["out"]
CASES34 = os.path.join(HERE, "fea3d_cases_l3_v34_choke.json")
JOBS34 = MJ.names(CASES34)["out"]
ARGS = dict(m=4.1, pr=3.2, rpm=31000.0, d2=0.31, z=13, b2=0.021, beta2b=-38.0, d1s=0.19, nu=0.42, gap=0.0004, t01=300.0,
            p01=101325.0, no_splitters=True)     # FIXTURE: аргументы impeller.py, числа придуманные


@pytest.fixture(scope="module")
def doc():
    return json.load(open(CASES, encoding="utf-8"))


def _git(*args):
    """вывод git (bytes) в корне репозитория; None - нет git, истории или объекта (мелкий клон)"""
    try:
        r = subprocess.run(["git", *args], cwd=REPO, capture_output=True, timeout=120)
    except (OSError, subprocess.SubprocessError):
        return None
    return r.stdout if r.returncode == 0 else None


def _no_history(c):
    """None - у коммита c есть родитель; иначе пояснение: граничный коммит мелкого клона (git rev-parse --is-shallow-repository) или
    корневой - без родителей: git log -1 по файлу в мелком клоне возвращает граничный коммит, будто файл менялся в нём"""
    par = (_git("rev-list", "--parents", "-n", "1", c) or b"").decode().split()
    if len(par) > 1:
        return None
    shallow = (_git("rev-parse", "--is-shallow-repository") or b"").strip() == b"true"
    return f"мелкий клон: коммит {c[:12]} граничный, без родителей" if shallow else f"коммит {c[:12]} без родителей"


def _as_of(path):
    """коммит, последним менявший файл (что в нём записано - посчитано файлами этого коммита), и чтение файла репозитория в этом
    коммите (путь от корня -> bytes). (None, причина) - истории нет: нет git или коммитов файла, мелкий клон (граничный коммит без
    родителей)"""
    c = (_git("log", "-1", "--format=%H", "--", os.path.relpath(path, REPO)) or b"").decode().strip()
    if not c:
        return None, "нет истории git файла"
    why = _no_history(c)
    if why:
        return None, why

    def read(rel):
        b = _git("show", f"{c}:{rel}")
        if b is None:
            raise FileNotFoundError(f"{c[:12]}:{rel}")
        return b
    return c, read


def _read_disk(rel):
    return open(os.path.join(REPO, rel), "rb").read()


def _code_sha_by(read):
    """code_sha fea_mass по файлам источника read (путь от корня -> bytes); список CODE_FILES - из fea_mass.py того же источника"""
    seg = F._top_defs(read(f"{MJ.REL}/fea_mass.py").decode("utf-8"))["CODE_FILES"]
    files = ast.literal_eval(ast.parse(seg).body[0].value)
    return hashlib.sha256(b"".join(read(f"{MJ.REL}/{f}") for f in files)).hexdigest()[:16]


def _touched(c, rels):
    """пути rels, изменённые коммитом c: запись влита одним коммитом с правкой кода (squash-слияние PR) - файлов, которыми она
    посчитана, в этом коммите нет"""
    out = _git("diff-tree", "--no-commit-id", "--name-only", "-r", c) or b""
    return sorted(set(out.decode().split()) & set(rels))


def _code_label(path, label):
    """метка code_sha записи (файл случаев) - код, которым она собрана: текущий code_sha или code_sha файлов коммита, последним
    менявшего запись. None - сверено; строка - сверить не с чем (истории нет, мелкий клон, запись влита одним коммитом с правкой кода -
    squash), пояснение для skip; другой код при надёжной истории - AssertionError"""
    if label == F.code_sha():
        return None
    c, read = _as_of(path)
    if c is None:
        return f"метка code_sha {label} не текущая, истории для сверки нет ({read})"
    at = _code_sha_by(read)
    if at == label:
        return None
    code = [f"{MJ.REL}/{f}" for f in F.CODE_FILES]
    if _touched(c, code):
        return f"коммит {c[:12]} меняет и запись, и код fea_mass (squash-слияние): метку code_sha {label} не с чем сверить"
    raise AssertionError(f"{os.path.relpath(path, REPO)}: code_sha {label}, а у файлов коммита {c[:12]} - {at}: собран не тем кодом")


# --------------------------------------------------------------------------- 1. колесо по аргументам L2
def test_wheel_geom_from_args_fixture():
    g = F.wheel_geom_from_args(ARGS)
    assert g["D2"] == 0.31 and g["Z"] == 13 and g["PR"] == 3.2 and g["T01"] == 300.0 and g["p01"] == 101325.0
    assert g["splitters"] is False and g["double_sided"] is False and g["gap"] == 0.0004
    assert F.wheel_geom_from_args(dict(ARGS, no_splitters=False, double_sided=True))["splitters"] is True


def test_args_fp_same_as_funnel_l2():
    if FUNNEL not in sys.path:
        sys.path.insert(0, FUNNEL)
    import hashlib
    import funnel_l2 as FL2
    d = dict(variants=[dict(key="FIXTURE_k", stages=[dict(id="FIXTURE_w", args=ARGS)])])
    s = FL2._stage_fp(d)["FIXTURE_k"][0][1]
    assert F.args_fp(ARGS) == hashlib.sha256(s.encode()).hexdigest()[:16]


def test_case_parts_fp_mismatch(doc):
    c = copy.deepcopy(doc["cases"][0])
    st = next(iter(c["wheel_args"]))
    c["wheel_args"][st]["fp"] = "0" * 16        # FIXTURE: чужой отпечаток
    with pytest.raises(ValueError):
        F.case_parts(c)


# --------------------------------------------------------------------------- 2. прежние режимы
def test_case_parts_without_l3_fields_is_variant_parts(doc):
    for c in doc["cases"]:
        c0 = {k: v for k, v in c.items() if k not in ("wheel_args", "disc_bore")}
        a, pa = F.case_parts(c0)
        b, pb = P.variant_parts(c0)
        assert json.dumps(a, sort_keys=True, default=str) == json.dumps(b, sort_keys=True, default=str)
        assert pa == pb


def test_case_parts_l3_overrides(doc):
    n_w = 0
    for c in doc["cases"]:
        parts, _ = F.case_parts(c)
        base, _ = P.variant_parts(c)
        for p, p0 in zip(parts, base):
            assert p["id"] == p0["id"]
            if p["kind"] == "wheel" and p["role"] == "comp":
                a = c["wheel_args"][str(p["stage"])]
                assert p["l2_stage"] == a["id"] and p["args_fp"] == a["fp"] == F.args_fp(a["args"])
                for k, v in F.wheel_geom_from_args(a["args"]).items():
                    assert p["geom"][k] == v
                n_w += 1
            elif p["kind"] == "axial":
                assert p["geom"]["bore"] == "core" and p["geom"]["bore_R"] == G.A["solid_disc_bore_R"]
                assert p["T_spec"]["r_bore"] == 0.0
                assert {k: v for k, v in p["geom"].items() if k not in ("bore", "bore_R")} == \
                    {k: v for k, v in p0["geom"].items() if k not in ("bore", "bore_R")}
            else:
                assert p == p0
    assert n_w == doc["source"]["n_wheels"] == 16


# --------------------------------------------------------------------------- 3. файл случаев = отбор L3 v3.3
def test_cases_file_reproduced(doc, tmp_path):
    sel, src = F.prepare_from_l3("v33", None, os.path.join(REPO, doc["source"]["cases"]))   # файл заданий, по которому собран
    out = F.write_cases(sel, src, str(tmp_path / "c.json"))
    new = json.load(open(out, encoding="utf-8"))
    assert new["cases"] == doc["cases"]
    assert new["source"] == doc["source"]
    why = _code_label(CASES, doc["code_sha"])          # метка - код сборки файла случаев (текущий или коммита файла)
    if why:
        pytest.skip(f"содержимое воспроизведено текущим кодом; {why}")


def test_cases_file_selection(doc):
    if FUNNEL not in sys.path:
        sys.path.insert(0, FUNNEL)
    import make_jobs_l23 as L23
    sel = L23.l3v3_selection("v33")
    assert [c["key"] for c in doc["cases"]] == sel["variants"] and len(sel["variants"]) == 8
    assert doc["source"]["select_sha256"] == sel["sha256"]
    su2 = sorted((w["variant"], w["stage"]) for w in L23.l3v3_wheels("v33"))         # колёса SU2 L3
    ours = sorted((c["key"], a["id"]) for c in doc["cases"] for a in c["wheel_args"].values())
    assert ours == su2 and len(ours) == 16
    assert doc["source"]["identity"]["max_rel_dev"] < F.WHEEL_ARGS_TOL
    for c in doc["cases"]:
        dev, bad = F.wheel_identity(c)
        assert not bad and dev < F.WHEEL_ARGS_TOL


# --------------------------------------------------------------------------- 4. CHAIN покрывает загруженное
_PROBE_CHAIN = r"""
import builtins, json, os, sys
REPO, HERE, CASES = sys.argv[1:4]
opened = set()
_open = builtins.open
def rec(f, *a, **k):
    if isinstance(f, (str, bytes, os.PathLike)):
        p = os.path.realpath(os.fsdecode(f))
        if p.startswith(REPO + os.sep):
            opened.add(os.path.relpath(p, REPO))
    return _open(f, *a, **k)
builtins.open = rec
sys.path.insert(0, HERE)
import fea_mass as F, geom3d as G, ccx3d as C, post3d as Q
doc, cases = F.load_cases(CASES)
seen = set()
for c in cases:
    for p in F.case_parts(c)[0]:
        F.part_materials(p)
        if p["kind"] not in seen:            # сетка одной детали каждого вида (coarse)
            seen.add(p["kind"])
            m = F.build_mesh(p, "coarse")
            F.temperature_nodes(m, p)
G.impeller_module()
mods = sorted(os.path.relpath(os.path.realpath(m.__file__), REPO) for m in list(sys.modules.values())
              if getattr(m, "__file__", None) and os.path.realpath(m.__file__).startswith(REPO + os.sep))
print(json.dumps(dict(mods=mods, opened=sorted(opened))))
"""


def test_chain_covers_loaded_files():
    r = subprocess.run([sys.executable, "-B", "-c", _PROBE_CHAIN, os.path.realpath(REPO), HERE, CASES], capture_output=True,
                       text=True, timeout=900, env=dict(os.environ, MPLBACKEND="Agg"))
    assert r.returncode == 0, r.stderr[-3000:]
    got = json.loads(r.stdout.strip().splitlines()[-1])
    pinned = {f"{MJ.REL}/{f}" for f in F.CODE_FILES} | set(MJ.CHAIN) | {MJ.REQUIREMENTS, os.path.relpath(CASES, REPO)}
    loaded = set(got["mods"]) | set(got["opened"])
    assert loaded - pinned == set(), f"не в пинах сборщика: {sorted(loaded - pinned)}"
    assert set(MJ.CHAIN) - loaded == set(), f"в CHAIN лишнее (не загружается): {sorted(set(MJ.CHAIN) - loaded)}"


# --------------------------------------------------------------------------- 5. сетки осевых ступеней
def _part(doc, key, pid):
    c = next(c for c in doc["cases"] if c["key"] == key)
    return next(p for p in F.case_parts(c)[0] if p["id"] == pid)


def test_blisk_root_crossing_centered(doc):
    """r14_j422 turb1: корень пера (θ от -0,0154/r до +0,0124/r) шире полушага с одной стороны - поворот пера; turb2 - без поворота"""
    m1 = G.axial_sector(_part(doc, "r14_j422", "turb1")["geom"], level="coarse")
    m2 = G.axial_sector(_part(doc, "r14_j422", "turb2")["geom"], level="coarse")
    assert m1.meta["blisk"] and m1.meta["foil_rot_rad"] != 0.0 and abs(m1.meta["foil_rot_rad"]) < 0.5 * m1.meta["pitch_rad"]
    assert m2.meta["foil_rot_rad"] == 0.0
    for m in (m1, m2):
        assert m.meta["periodic"]["ok"] and m.meta["bore"] == "core" and len(m.sets["NBORE"]) > 0


def test_inserted_blade_meshes(doc):
    """вставная лопатка (r01_j131 pt1): r_ft задаётся до ширины ножки"""
    m = G.axial_sector(_part(doc, "r01_j131", "pt1")["geom"], level="coarse")
    assert not m.meta["blisk"] and m.meta["r_foot_top"] > m.meta["R_live"] and m.meta["periodic"]["ok"]


# --------------------------------------------------------------------------- 5а. частоты отрезками (--freq-split)
def test_freq_units():
    assert F.freq_units([0.0, 1.0], 7, 1) is None
    for ff, nd_max, k in (([0.0, 0.5, 1.0, 1.2], 7, 8), ([0.0, 0.5, 1.0, 1.2], 7, 3), ([1.0], 2, 10), ([1.0], 18, 5)):
        u = F.freq_units(ff, nd_max, k)
        for f in ff:
            nds = [nd for g, a, b in u if g == f for nd in range(a, b + 1)]
            assert nds == list(range(nd_max + 1))                   # каждый ND ровно один раз, по порядку
    assert len(F.freq_units([0.0, 0.5, 1.0, 1.2], 7, 8)) == 8 and len(F.freq_units([1.0], 2, 10)) == 3


def test_freq_split_same_frequencies(doc, tmp_path):
    """отрезки частот дают те же частоты, что один вход (сетка coarse, доли 0 и 1)"""
    if not shutil.which("ccx"):
        pytest.skip("нет ccx")
    part = _part(doc, "r25_j1018", "turb2")
    opts = dict(F.DEFAULTS, timeout_s=1800)
    a = F.run_part(part, str(tmp_path / "one"), opts, level="coarse", static_fracs=[1.0], freq_fracs=[0.0, 1.0])
    b = F.run_part(part, str(tmp_path / "split"), opts, level="coarse", static_fracs=[1.0], freq_fracs=[0.0, 1.0], freq_split=4)
    assert a["status"] == b["status"] == "ok", (a.get("error"), b.get("error"))
    assert b["ccx_freq"]["split"] == 4 and b["ccx_freq"]["units"] == 4 and "split" not in a["ccx_freq"]
    ta, tb = a["campbell"]["table"], b["campbell"]["table"]
    assert [t["rpm_frac"] for t in ta] == [t["rpm_frac"] for t in tb]
    for x, y in zip(ta, tb):
        assert sorted(x["nd"]) == sorted(y["nd"])
        for nd, v in x["nd"].items():
            w = y["nd"][nd]
            assert len(v) == len(w) and all(abs(p - q) <= 1e-4 * max(abs(p), 1.0) + 0.011 for p, q in zip(v, w)), (nd, v, w)
    assert a["static"] == b["static"] and a["verdict"] == b["verdict"]


# --------------------------------------------------------------------------- 6. сборщик
PROBE_ROWS = [dict(key="FIXTURE", id="comp1", kind="wheel", nodes=40000, nd=6, t_mesh_s=40.0, cpu_static_s=300.0, cpu_freq_s=1200.0,
                   units=1, n_static=3, n_freq=4, t_total_s=1600.0),
              dict(key="FIXTURE", id="turb1", kind="axial", nodes=5000, nd=20, t_mesh_s=2.0, cpu_static_s=10.0, cpu_freq_s=80.0,
                   units=1, n_static=3, n_freq=4, t_total_s=100.0)]       # FIXTURE: придуманные времена
CALIB = dict(rows=[
    dict(id="comp1", kind="wheel", level="base", nodes=40000, t_mesh_s=40.0, static=dict(ok=True, cpu_s=100.0, maxrss_mb=1000.0),
         freq_nd1=dict(ok=True, cpu_s=180.0, maxrss_mb=1600.0)),
    dict(id="comp1", kind="wheel", level="fine", nodes=160000, t_mesh_s=200.0, static=dict(ok=True, cpu_s=1600.0, maxrss_mb=5000.0),
         freq_nd1=dict(ok=True, cpu_s=2880.0, maxrss_mb=6400.0)),
    dict(id="turb1", kind="axial", level="base", nodes=5000, t_mesh_s=2.0, static=dict(ok=True, cpu_s=4.0, maxrss_mb=100.0),
         freq_nd1=dict(ok=True, cpu_s=6.0, maxrss_mb=120.0)),
    dict(id="turb1", kind="axial", level="fine", nodes=12500, t_mesh_s=5.0, static=dict(ok=True, cpu_s=16.0, maxrss_mb=250.0),
         freq_nd1=dict(ok=True, cpu_s=24.0, maxrss_mb=300.0))])            # FIXTURE: придуманный замер


def test_calib_model_fixture():
    cm = MJ.calib_model(CALIB)
    w = cm["comp1"]
    assert w["fine_k"] == 4.0 and abs(w["p_static"] - 2.0) < 1e-12           # 1600/100 = 16 = 4^2
    assert abs(w["e_nd1_base_s"] - 80.0) < 1e-12 and abs(w["p_eig"] - 2.0) < 1e-12   # (2880-1600)/(180-100) = 16
    assert abs(w["p_mem"] - 1.0) < 1e-12                                      # 6400/1600 = 4
    bad = dict(rows=[dict(r, static=dict(r["static"], ok=False)) if r["level"] == "fine" else r for r in CALIB["rows"]])
    assert MJ.calib_model(bad) == {}


def test_time_model_fixture():
    tm = MJ.time_model(PROBE_ROWS, MJ.calib_model(CALIB))
    assert set(tm["kinds"]) == {"wheel", "axial"} and abs(tm["p"] - 2.0) < 1e-12 and abs(tm["pm"] - 1.0) < 1e-12
    c = tm["kinds"]["wheel"]
    n = 40000 ** 2.0
    assert abs(c["static"] - 300.0 / n) < 1e-18
    e_probe = max(1200.0 - 300.0 * MJ.INC_FREQ_PRE / MJ.INC_STATIC, 600.0) / (6 * 4) / n
    assert abs(c["eig"] - max(e_probe, 80.0 / n)) < 1e-18                    # не меньше замера на ND 1
    assert abs(c["pre"] - 100.0 / n) < 1e-18 and c["fine_k"] == 4.0 and abs(c["rss"] - 1600.0 / 40000) < 1e-12
    assert abs(c["mesh"] - 200.0 / 160000) < 1e-15                          # наибольшее с на узел: сетка fine замера
    mesh = c["mesh"] * 40000
    # та же деталь без отрезков: сетка + статика + частоты пробы (e - по пробе, если не меньше замера)
    x = MJ.part_pred(tm, "wheel", 40000, 6, 3, 4, 1)
    pre = 300.0 * MJ.INC_FREQ_PRE / MJ.INC_STATIC
    assert abs(x["wall_min"] * 60 - (mesh + 300.0 + pre + c["eig"] * n * 6 * 4)) < 1e-6 and x["units"] == 1 and x["conc"] == 1
    # отрезки: 8 на 4 доли -> 2 отрезка ND по 3, одна волна; настенное - самый долгий отрезок; память - 8 отрезков разом
    y = MJ.part_pred(tm, "wheel", 40000, 6, 3, 4, 8)
    assert y["units"] == 8 and y["conc"] == 8
    assert abs(y["wall_min"] * 60 - (mesh + 300.0 + 100.0 + c["eig"] * n * 3)) < 1e-6
    assert abs(y["mem_gib"] - 8 * 1600.0 / 1024) < 1e-9 and y["wall_min"] < x["wall_min"] and y["cpu_min"] > x["cpu_min"] - 1e-9
    # проба отрезками (--freq-split): преднагружение - q·n^p на каждый отрезок (замер), а не статика 3 доли
    rows4 = [dict(r, units=4, cpu_freq_s=r["cpu_freq_s"] + (4 * 100.0 - 300.0 * MJ.INC_FREQ_PRE / MJ.INC_STATIC if r["kind"] == "wheel"
                                                           else 0.0)) for r in PROBE_ROWS]      # FIXTURE: те же формы, 4 отрезка
    small_e = dict(rows=[dict(r, freq_nd1=dict(r["freq_nd1"], cpu_s=r["static"]["cpu_s"] + 1.0)) for r in CALIB["rows"]])  # FIXTURE
    cm = MJ.calib_model(small_e)                                            # e на ND 1 мало - решает проба
    e1, e4 = MJ.time_model(PROBE_ROWS, cm)["kinds"]["wheel"]["eig"], MJ.time_model(rows4, cm)["kinds"]["wheel"]["eig"]
    assert abs(e1 * n - e_probe * n) < 1e-9 and abs(e4 - e1) < 1e-18
    # сетка fine: узлы × fine_k, статика одной доли
    z = MJ.part_pred(tm, "wheel", 40000, 6, 1, 1, 2, fine=True)
    assert z["nodes"] == 160000 and z["units"] == 2


def test_units_same_as_freq_units():
    for n_frac, nd, k in ((4, 8, 8), (4, 5, 8), (1, 8, 3), (4, 19, 16), (1, 5, 6), (4, 7, 1)):
        u = F.freq_units([0.1 * i for i in range(n_frac)], nd - 1, k)
        units, longest, conc = MJ._units(n_frac, nd, k)
        if u is None:
            assert (units, longest, conc) == (1, nd, 1)
        else:
            assert units == len(u) and longest == max(b - a + 1 for _, a, b in u) and conc == min(k, len(u))


def test_choose_splits_memory_fixture():
    tm = MJ.time_model(PROBE_ROWS, MJ.calib_model(CALIB))
    cen = dict(parts=[dict(j=1, id="comp1", kind="wheel", nodes=80000, nd=6),
                     dict(j=1, id="turb1", kind="axial", nodes=6000, nd=20)])   # FIXTURE
    cases = [dict(j=1, key="FIXTURE")]
    opts = dict(F.DEFAULTS)
    K, Kc, T, st, tried = MJ.choose_splits(cen, cases, 1, tm, opts, 1)
    assert T == 1 and st[0]["mem_peak_gib"] <= MJ.MEM_FRAC * MJ.MEM_GIB and st[0]["ccx_start"] <= MJ.NPROC
    ok = [t for t in tried if t["ok"]]
    assert min(t["wall_min"] for t in ok) == pytest.approx(st[0]["wall_min"], abs=0.051)
    assert all(t["mem_peak_gib"] > MJ.MEM_FRAC * MJ.MEM_GIB or t["ccx_start"] * t["T"] > MJ.NPROC for t in tried if not t["ok"])
    assert len(ok) < len(tried)
    # потоки: ускорение из замера (FIXTURE) - выбраны 2 потока, срок меньше, вызовов × потоков не больше ядер
    thr = {1: (1.0, 1.0, 1.0), 2: (1 / 1.3, 1.2, 1.0)}                       # FIXTURE
    K2, Kc2, T2, st2, tried2 = MJ.choose_splits(cen, cases, 1, tm, opts, 1, thr)
    assert T2 == 2 and st2[0]["wall_min"] < st[0]["wall_min"] and st2[0]["ccx_start"] * 2 <= MJ.NPROC
    assert len(tried2) == 2 * len(tried)
    big = dict(parts=[dict(j=1, id="comp1", kind="wheel", nodes=8_000_000, nd=6)])        # FIXTURE: память не влезает даже без отрезков
    with pytest.raises(SystemExit):
        MJ.choose_splits(big, cases, 1, tm, opts, 1)


def test_estimate_fixture():
    lg = {r: dict(spot_usd_h=dict(median=m, max=x), lost_per_machine_h=[0.0, lam]) for r, m, x, lam in
          (("eu-north-1", 0.8, 1.2, 0.3), ("us-east-1", 1.0, 2.0, 0.5))}   # FIXTURE: цены и потери
    rows = [dict(shard=0, wall_min=30.0), dict(shard=1, wall_min=60.0)]
    e = MJ.estimate(rows, 200, lg)
    assert e["spot_price_usd_h"]["expected_region"] == "eu-north-1" and e["spot_price_usd_h"]["max_window"] == 2.0
    h = [(MJ.SETUP_MIN + w * MJ.TIME_K + MJ.UPLOAD_MIN) / 60.0 for w in (30.0, 60.0)]
    q = [1 - math.exp(-0.3 * x) for x in h]
    att = [(1 - math.exp(-0.3 * x)) / 0.3 for x in h]                   # средняя длина попытки до потери
    exp = sum(a * 0.8 * sum(p ** k for k in range(MJ.RETRIES + 1)) for a, p in zip(att, q))
    assert abs(e["usd_expected"] - round(exp, 2)) < 1e-9
    assert e["usd_expected"] <= e["usd_upper_bound"]
    assert abs(e["per_job"][1]["p_fail_all"] - round(q[1] ** (MJ.RETRIES + 1), 3)) < 1e-9
    e2 = MJ.estimate([dict(shard=0, wall_min=1000.0)], 100, lg)        # прогноз дольше сторожа - время по сторожу
    assert e2["per_job"][0]["h_job"] == round((100 + 10) / 60.0, 2) and e2["usd_expected"] <= e2["usd_upper_bound"]
    assert abs(e["usd_upper_bound"] - round(2 * (200 + 10) / 60.0 * 2.0 * (1 + MJ.RETRIES), 2)) < 1e-9


def test_thread_model_fixture(tmp_path):
    one = {1: (1.0, 1.0, 1.0)}
    assert MJ.thread_model(None) == one and MJ.thread_model(str(tmp_path / "нет.json")) == one
    p = tmp_path / "thr.json"
    p.write_text(json.dumps(dict(speedup_vs_1={"2": dict(wall_static=1.4, wall_freq=1.25, cpu_freq=1.2, mem_freq=1.6),
                                               "4": dict(wall_static=1.7, wall_freq=1.5, cpu_freq=1.5, mem_freq=2.0)})))  # FIXTURE
    m = MJ.thread_model(str(p))
    assert set(m) == {1, 2} and abs(m[2][0] - 1 / 1.25) < 1e-12 and m[2][1:] == (1.2, 1.6)   # 4 потока - сверх THREADS_MAX
    p.write_text(json.dumps(dict(speedup_vs_1={"2": dict(wall_static=0.9, wall_freq=1.1, cpu_freq=1.3, mem_freq=1.0)})))  # FIXTURE
    assert MJ.thread_model(str(p)) == one                                   # замедление статики - один поток
    p.write_text(json.dumps(dict(speedup_vs_1={"2": dict(wall_static=1.004, wall_freq=1.078, cpu_freq=1.3, mem_freq=1.6)})))  # FIXTURE
    assert MJ.thread_model(str(p)) == one                                   # ускорение меньше THREAD_MIN_GAIN - один поток
    tm = MJ.time_model(PROBE_ROWS, MJ.calib_model(CALIB))
    a = MJ.part_pred(tm, "wheel", 40000, 6, 3, 4, 1)
    b = MJ.part_pred(tm, "wheel", 40000, 6, 3, 4, 1, threads=2, thr={1: (1.0, 1.0, 1.0), 2: (0.5, 1.5, 1.6)})   # FIXTURE
    mesh = tm["kinds"]["wheel"]["mesh"] * 40000 / 60.0
    assert abs((b["wall_min"] - mesh) - 0.5 * (a["wall_min"] - mesh)) < 1e-9 and abs((b["cpu_min"] - mesh) - 1.5 * (a["cpu_min"] - mesh)) < 1e-9
    assert abs(b["mem_gib"] - 1.6 * a["mem_gib"]) < 1e-12


def test_cpu_ratio_fixture(tmp_path):
    bench = tmp_path / "bench.json"
    bench.write_text(json.dumps(dict(run_id="FIXTURE", ccx=[dict(itype=MJ.DEFAULTS["instance_type"], job="FIXTURE", meshes=[
        dict(nodes=10000, static_by_threads={"1": dict(wall_s=10.0)}), dict(nodes=20000, static_by_threads={"1": dict(wall_s=40.0)}),
        dict(nodes=40000, static_by_threads={"1": dict(wall_s=120.0)})])])))                  # FIXTURE: время c7a
    loc = tmp_path / "speed_ccx_core130.json"
    loc.write_text(json.dumps(dict(date="FIXTURE", meshes=[
        dict(nodes=15000, static=[dict(threads=1, status="finished", wall_s=45.0), dict(threads=4, status="finished", wall_s=20.0)]),
        dict(nodes=40000, static=[dict(threads=1, status="finished", wall_s=300.0)]),
        dict(nodes=60000, static=[dict(threads=1, status="skipped_time")])])))           # FIXTURE: локальное время
    r = MJ.cpu_ratio(str(loc), str(tmp_path / "cpu.json"), bench=str(bench))
    t15 = 10.0 * 1.5 ** 2.0                                                  # между 10 и 20 тыс.: степень 2
    assert len(r["rows"]) == 2 and abs(r["rows"][0]["c7a_s"] - round(t15, 2)) < 1e-9
    assert abs(r["rows"][1]["ratio"] - 2.5) < 1e-9 and abs(r["cpu_k"] - min(2.5, round(45.0 / t15, 3))) < 1e-9
    assert MJ.cpu_model(str(tmp_path / "cpu.json")) == r["cpu_k"] and MJ.cpu_model(None) == 1.0
    tm = MJ.time_model(PROBE_ROWS, MJ.calib_model(CALIB))
    a = MJ.part_pred(tm, "wheel", 40000, 6, 3, 4, 1)
    b = MJ.part_pred(dict(tm, cpu_k=2.0), "wheel", 40000, 6, 3, 4, 1)
    assert abs(b["wall_min"] - a["wall_min"] / 2) < 1e-9 and abs(b["cpu_min"] - a["cpu_min"] / 2) < 1e-9 and b["mem_gib"] == a["mem_gib"]


def test_conv_nd_max_fixture():
    tm = MJ.time_model(PROBE_ROWS, MJ.calib_model(CALIB))
    cen = dict(parts=[dict(j=1, id="comp1", kind="wheel", nodes=40000, nd=8)])               # FIXTURE
    opts = dict(F.DEFAULTS)
    full = MJ.shard_times(cen, [dict(j=1, key="FIXTURE")], 1, tm, dict(opts, conv_nd_max=None), 1, 1, 1)[0]["rows"]
    cap = MJ.shard_times(cen, [dict(j=1, key="FIXTURE")], 1, tm, dict(opts, conv_nd_max=2), 1, 1, 1)[0]["rows"]
    cf, cc = [r for r in full if r["mode"] == "conv"][0], [r for r in cap if r["mode"] == "conv"][0]
    assert cf["nd"] == 8 and cc["nd"] == 3 and cc["min"] < cf["min"]
    assert [r for r in full if r["mode"] == "main"] == [r for r in cap if r["mode"] == "main"]


def test_run_part_nd_max_coarse(doc, tmp_path):
    """сетка сходимости с --conv-nd-max: частоты только ND 0..nd_max (настоящий ccx, грубая сетка осевой ступени)"""
    if not shutil.which("ccx"):
        pytest.skip("нет ccx")
    parts, _ = F.case_parts(doc["cases"][0])
    p = next(x for x in parts if x["kind"] == "axial")
    opts = dict(F.DEFAULTS, level="coarse")
    r = F.run_part(p, str(tmp_path / "w"), opts, freq_fracs=[1.0], static_fracs=[1.0], nd_max=1)
    assert r["status"] == "ok", r.get("error")
    nds = {str(k) for k in r["campbell"]["table"][-1]["nd"]}
    assert nds == {"0", "1"}


def test_names_from_cases():
    nm = MJ.names(os.path.join(HERE, "fea3d_cases_l3_v33.json"))
    assert nm["sfx"] == "_l3_v33" and nm["tag"] == "_l3v33" and nm["results"] == f"{MJ.REL}/l3_v33"
    assert nm["out"] == os.path.join(HERE, "jobs_fea_mass_l3_v33.json")
    assert nm["probe_full"] == os.path.join(HERE, "l3_v33_probe", "fea3d_results_l3_v33_probe.json.gz")
    assert nm["threads"] == os.path.join(HERE, "l3_v33_probe", "fea3d_threads_l3_v33.json")
    assert nm["cpu"] == os.path.join(HERE, "l3_v33_probe", "fea3d_cpu_l3_v33.json")
    nm2 = MJ.names(os.path.join(HERE, "fea3d_cases_l3_v34_choke.json"))     # FIXTURE: имя нового отбора
    assert nm2["tag"] == "_l3v34choke" and nm2["census"].endswith("fea3d_census_l3_v34_choke_base.json")


def _setup_pins(line):
    """пины из первой строки container_setup (printf '%s  %s\\n' <sha> <путь> ... | sha256sum --check): путь -> sha256"""
    m = re.match(r"printf '%s  %s\\n' (.+?) \| sha256sum --check --strict", line)
    assert m, line[:120]
    t = m.group(1).split()
    assert len(t) % 2 == 0
    return dict(zip(t[1::2], t[0::2]))


def _defs_by(read, rel, *names):
    """значения констант верхнего уровня (CHAIN, REQUIREMENTS, CODE_FILES) модуля rel из источника read"""
    d = F._top_defs(read(rel).decode("utf-8"))
    return [ast.literal_eval(ast.parse(d[n]).body[0].value) for n in names]


@pytest.mark.parametrize("cases_path,calib_cases", [(CASES, CASES), (CASES34, CASES)], ids=["l3_v33", "l3_v34_choke"])
def test_jobs_file_consistent(cases_path, calib_cases):
    """файл задач - запись запущенного прогона (после правки кода не пересобирается). Без истории git, всегда: пины первой строки
    container_setup = input.code_sha256 у каждой задачи, sha256 файла случаев в пинах = input.cases_sha256, число задач = частей =
    вариантов файла случаев, команды; замер сеток - свой или другого отбора (v3.4: замер v3.3). Пины против файлов: файлы на диске,
    если совпадают с пинами; иначе (код изменился после запуска) - файлы коммита, последним менявшего файл задач, если история есть и
    не мелкая; набор пинов - CODE_FILES, CHAIN, REQUIREMENTS и файл случаев той версии; code_sha_fea_mass - по тем же файлам.
    Сверить не с чем (мелкий клон, squash-слияние с правкой кода) - skip с пояснением"""
    jobs = MJ.names(cases_path)["out"]
    if not os.path.isfile(jobs):
        pytest.skip(f"{os.path.basename(jobs)} ещё не собран (собирается вторым коммитом в чистой копии)")
    j = json.load(open(jobs, encoding="utf-8"))
    inp, rel_cases = j["input"], os.path.relpath(cases_path, REPO)
    pins = inp["code_sha256"]
    # 1. внутренняя согласованность - без истории git
    assert inp["cases"] == rel_cases and pins[rel_cases] == inp["cases_sha256"]
    assert inp["calib"] == os.path.relpath(MJ.names(calib_cases)["calib"], REPO)
    assert ("замер другого отбора" in j["time_model"]["basis"]) == (calib_cases != cases_path)
    S = len(j["jobs"])
    assert S == j["merge"]["expect"]["parts"] == len(j["merge"]["expect"]["files"]) == j["merge"]["expect"]["variants"]
    if MJ._sha(cases_path) == inp["cases_sha256"]:                     # файл случаев на диске - тот, что в пинах
        assert S == len(json.load(open(cases_path, encoding="utf-8"))["cases"])
    assert j["defaults"]["instance_type"] == "c7a.16xlarge" and j["defaults"]["image"] == "al2023"
    o = inp["opts"]
    tag = MJ.names(cases_path)["tag"]
    for k, jb in enumerate(j["jobs"]):
        assert _setup_pins(jb["container_setup"][0]) == pins, jb["name"]
        assert f"--cases {rel_cases} --shards {S} --shard {k} " in jb["command"] and f"--tag {tag} " in jb["command"]
        assert f"--freq-split {o['freq_split']} --conv-freq-split {o['conv_freq_split']} " in jb["command"]
        assert (f"--conv-nd-max {MJ.CONV_ND_MAX} " in jb["command"]) == bool(o["conv_every"])
        assert (f"export FEA3D_CCX_THREADS={o['ccx_threads']}\n" in jb["command"]) == (o["ccx_threads"] > 1)
        assert 20 <= jb["max_min"] <= 720 and jb["container"] == "ubuntu:24.04"
    assert j["gates"]["census"]["ok"] and j["gates"]["memory"]["ok"] and j["gates"]["plan"]["ok"]
    # проба: локальная (итог слияния) - ok обязан быть True; без неё (тяжёлый счёт только на AWS) - None и вход probe = None
    assert j["gates"]["probe"]["ok"] is True if inp.get("probe") else (j["gates"]["probe"]["ok"] is None and
                                                                        "пробы нет" in j["time_model"]["basis"])
    if cases_path == CASES:                                              # v3.3 - колёса L2 v3.1 (у v3.4 - задания уровня 3)
        assert j["missing"]["l2_cases_identity"]["same"]
    # 2. пины против файлов: диск или коммит файла задач
    disk = {rel: (hashlib.sha256(_read_disk(rel)).hexdigest() if os.path.isfile(os.path.join(REPO, rel)) else None) for rel in pins}
    if disk == pins:
        src, read = "диск", _read_disk
    else:
        c, read = _as_of(jobs)
        if c is None:
            pytest.skip(f"файл задач - запись запущенного прогона, код с тех пор изменился; истории git нет ({read})")
        at = {}
        for rel in pins:
            try:
                at[rel] = hashlib.sha256(read(rel)).hexdigest()
            except FileNotFoundError:
                at[rel] = None
        if at != pins and _touched(c, pins):
            pytest.skip(f"файл задач - запись запущенного прогона, код с тех пор изменился; коммит {c[:12]} меняет и файл задач, и "
                        "файлы пинов (squash-слияние) - коммита с файлами, которыми он собран, в истории HEAD нет (ветка PR - в своей "
                        "ссылке, здесь не ищется; внутренняя согласованность проверена выше)")
        assert at == pins, f"пины файла задач - не файлы коммита {c[:12]}, последним менявшего файл задач"
        src = f"коммит {c[:12]}"
    code_files, = _defs_by(read, f"{MJ.REL}/fea_mass.py", "CODE_FILES")
    chain, req = _defs_by(read, f"{MJ.REL}/make_jobs_fea_mass.py", "CHAIN", "REQUIREMENTS")
    assert set(pins) == {f"{MJ.REL}/{f}" for f in code_files} | set(chain) | {req, rel_cases}, src
    assert inp["code_sha_fea_mass"] == _code_sha_by(read), src


def test_jobs_fresh_build_pins_current(doc, tmp_path):
    """файл задач, собранный текущим кодом (во временную папку; сборка без ccx и AWS, plan не вызывается): пины - текущие файлы,
    code_sha и отпечаток сетки - текущие; перепись и замер приняты по отпечатку сетки (прежние записи - по пинам истории git)"""
    nm = MJ.names(CASES)
    try:
        d = MJ.build(CASES, len(doc["cases"]), str(tmp_path / "jobs.json"), MJ.CONV_EVERY, MJ.LEVEL, nm)
    except (SystemExit, FileNotFoundError) as e:
        pytest.skip(f"файл задач текущим кодом не собрать без ccx (перепись или замер - другим кодом сетки, нет файла): {e}")
    inp = d["input"]
    cur = {f"{MJ.REL}/{f}": hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest() for f in F.CODE_FILES}
    cur.update({rel: hashlib.sha256(open(os.path.join(REPO, rel), "rb").read()).hexdigest() for rel in MJ.CHAIN + (MJ.REQUIREMENTS,)})
    cur[os.path.relpath(CASES, REPO)] = hashlib.sha256(open(CASES, "rb").read()).hexdigest()
    assert inp["code_sha256"] == cur == MJ.pins(CASES)
    assert inp["code_sha_fea_mass"] == F.code_sha() and inp["mesh_code_sha"] == F.mesh_code_sha()
    assert set(inp["mesh_code_check"]) >= {"census", "calib"}
    for x in inp["mesh_code_check"].values():
        assert x.get("mesh_code_sha", F.mesh_code_sha()) == F.mesh_code_sha() or x.get("code_sha") == F.code_sha()
    for jb in d["jobs"]:
        assert all(f"{sha} {p}" in jb["container_setup"][0] for p, sha in cur.items())


# --------------------------------------------------------------------------- 7. пересборка на новом отборе
def test_wheel_extra_args_passed_to_impeller(doc):
    args = next(iter(doc["cases"][0]["wheel_args"].values()))["args"]      # колесо отбора (аргументы файла заданий L2)
    g = F.wheel_geom_from_args(dict(args, incidence=-1.17))                 # FIXTURE: раскрытие входа
    assert g["impeller_extra"] == {"incidence": -1.17} and "impeller_extra" not in F.wheel_geom_from_args(args)
    imp = G.make_impeller(dict(g, name="FIXTURE"))
    assert imp.p["incidence"] == -1.17
    assert G.make_impeller(dict(F.wheel_geom_from_args(args), name="FIXTURE")).p["incidence"] == 0.0
    with pytest.raises(ValueError):
        F.wheel_geom_from_args(dict(args, r_bore=0.1))                      # FIXTURE: аргумент, которого geom3d не переносит


def test_wheel_identity_ignores_extra_args(doc):
    c = copy.deepcopy(doc["cases"][0])
    for w in c["wheel_args"].values():
        w["args"]["incidence"] = -2.0                                       # FIXTURE
        w["fp"] = F.args_fp(w["args"])
    dev, bad = F.wheel_identity(c)
    assert not bad and dev < F.WHEEL_ARGS_TOL
    parts, _ = F.case_parts(c)
    assert all(p["geom"]["impeller_extra"] == {"incidence": -2.0} for p in parts if p["kind"] == "wheel")


def test_l2_top50_via_source_chain(tmp_path):
    if FUNNEL not in sys.path:
        sys.path.insert(0, FUNNEL)
    import make_jobs_l23 as L23
    base = L23._p(L23.L3V3["cases"])
    l2 = json.load(open(base, encoding="utf-8"))
    a = F._l2_top50(L23, l2)
    chained = dict(title="FIXTURE", source=dict(path=L23.L3V3["cases"], sha256=MJ._sha(base)), variants=l2["variants"])
    b = F._l2_top50(L23, chained)
    assert a[0] == b[0] and a[1] == b[1] and a[2]["selected"] == b[2]["selected"]
    with pytest.raises(SystemExit):
        F._l2_top50(L23, dict(source=dict(path=L23.L3V3["cases"], sha256="0" * 64)))    # FIXTURE: чужой sha256
    p = tmp_path / "l2_fixture.json"
    p.write_text(json.dumps(chained), encoding="utf-8")
    sel, src = F.prepare_from_l3("v33", ["r25_j1018"], str(p))
    sel0, src0 = F.prepare_from_l3("v33", ["r25_j1018"])
    assert sel == sel0 and src["cases"] != src0["cases"] and src["top50_sha256"] == src0["top50_sha256"]


# --------------------------------------------------------------------------- 8. потоки ccx, повтор после «too many cutbacks»
def test_slow_controls_in_every_static_step():
    import ccx3d as C
    cards = ["*MATERIAL, NAME=FIXTURE"]                                      # FIXTURE
    st = C.static_deck(3, cards, 1000.0, [1.0, 1.15, 1.2], [1], [20.0])
    fq = C.freq_deck(3, cards, 1000.0, [0.0, 0.5, 1.0], [1], [20.0], 4, 1, cold_zero=True)
    for deck, n in ((st, 3), (fq, 3)):
        s = C.slow_controls(deck)
        assert s.count(C.CONTROLS_SLOW[0]) == deck.count("*STATIC\n") == n
        assert s.replace("\n".join(C.CONTROLS_SLOW) + "\n", "") == deck            # больше ничего не меняется


def test_run_ccx_retry_only_after_cutbacks(monkeypatch, tmp_path):
    import ccx3d as C
    calls = []

    def fake(workdir, job, text, timeout=3600):                              # FIXTURE: вызов ccx без ccx
        calls.append(text)
        cut = len(calls) == 1 and "cutbacks" in job
        return dict(ok=not cut, rc=201 if cut else 0, errors=["*ERROR: too many cutbacks"] if cut else [], seconds=10.0, cpu_s=9.0,
                    warnings=0, maxrss_mb=1.0)
    monkeypatch.setattr(C, "run_ccx", fake)
    deck = C.static_deck(3, ["*MATERIAL, NAME=FIXTURE"], 1000.0, [1.0], [1], [20.0])
    r = C.run_ccx_retry(str(tmp_path), "ok", deck)
    assert r["ok"] and "retry" not in r and len(calls) == 1 and calls[0] == deck
    calls.clear()
    r = C.run_ccx_retry(str(tmp_path), "cutbacks", deck)
    assert r["ok"] and r["retry"]["first_cpu_s"] == 9.0 and r["cpu_s"] == 18.0 and r["seconds"] == 20.0
    assert len(calls) == 2 and C.CONTROLS_SLOW[0] in calls[1] and C.CONTROLS_SLOW[0] not in calls[0]
    calls.clear()
    r = C.run_ccx_retry(str(tmp_path), "cutbacks", deck, timeout=65)       # остаток тайм-аута < 60 с - без повтора
    assert not r["ok"] and len(calls) == 1


# --------------------------------------------------------------------------- 8. потоки ccx
def test_ccx_threads_env(monkeypatch):
    import ccx3d as C
    monkeypatch.delenv("FEA3D_CCX_THREADS", raising=False)
    env, nt = C._env()
    assert nt == 1 and all(env[k] == "1" for k in C.ENV1)
    monkeypatch.setenv("FEA3D_CCX_THREADS", "4")
    env, nt = C._env()
    assert nt == 4 and all(env[k] == "4" for k in C.ENV1)
    monkeypatch.setenv("FEA3D_CCX_THREADS", "x")
    assert C._env()[1] == 1


# --------------------------------------------------------------------------- отбор L3 v3.4 choke
def _l23():
    if FUNNEL not in sys.path:
        sys.path.insert(0, FUNNEL)
    import make_jobs_l23 as L23
    return L23


def test_cases_file_v34_choke(tmp_path):
    """fea3d_cases_l3_v34_choke.json = prepare_from_l3("v34", задания уровня 3 отбора v3.4); варианты - отбор v3.4 (sha256 файла
    отбора), колёса - аргументы ступеней заданий v3.4 (те же, что у SU2 L3 v3.4, с углом атаки) и каждое проходит правило запаса
    по запиранию (колесо как у l3_line.py, зазор 0); запись уровня 1 - та же, что у заданий L2"""
    L23 = _l23()
    I, CC = L23._geom_mods()
    doc34 = json.load(open(CASES34, encoding="utf-8"))
    cases_rel = L23.L3V34["cases"]
    sel, src = F.prepare_from_l3("v34", None, os.path.join(REPO, cases_rel))
    new = json.load(open(F.write_cases(sel, src, str(tmp_path / "c34.json")), encoding="utf-8"))
    assert new["cases"] == doc34["cases"] and new["source"] == doc34["source"]
    why = _code_label(CASES34, doc34["code_sha"])
    s34 = L23.l3v3_selection("v34")
    assert [c["key"] for c in doc34["cases"]] == s34["variants"] and len(s34["variants"]) == 8
    assert doc34["source"]["select"] == "v34" and doc34["source"]["select_sha256"] == s34["sha256"]
    assert doc34["source"]["cases"] == cases_rel and doc34["source"]["cases_sha256"] == MJ._sha(os.path.join(REPO, cases_rel))
    v33 = json.load(open(CASES, encoding="utf-8"))["source"]
    assert doc34["source"]["top50_sha256"] == v33["top50_sha256"] and doc34["source"]["n_wheels"] == 16
    l3 = {s["id"]: s for v in json.load(open(os.path.join(REPO, cases_rel), encoding="utf-8"))["variants"] for s in v["stages"]}
    ids = sorted(a["id"] for c in doc34["cases"] for a in c["wheel_args"].values())
    assert ids == sorted(w["stage"] for w in L23.l3v3_wheels("v34")) == sorted(l3)
    for c in doc34["cases"]:
        dev, bad = F.wheel_identity(c)
        assert not bad and dev < F.WHEEL_ARGS_TOL
        for a in c["wheel_args"].values():
            assert a["args"] == l3[a["id"]]["args"] and a["fp"] == F.args_fp(a["args"])
            assert CC.l3_impeller(dict(args=a["args"])).choke()["margin"] >= I.CHOKE_K, a["id"]
    assert sum(1 for c in doc34["cases"] for a in c["wheel_args"].values() if a["args"]["incidence"] < 0.0) == 11
    if why:
        pytest.skip(f"содержимое воспроизведено текущим кодом; {why}")


def test_census_v34_choke():
    """перепись сеток отбора v3.4 (если собрана): по этому файлу случаев и текущим кодом сетки (mesh_code_sha записи), все детали
    построены, уровень base"""
    nm = MJ.names(CASES34)
    if not os.path.isfile(nm["census"]):
        pytest.skip("перепись v3.4 не собрана (fea_mass.py census)")
    cen = json.load(open(nm["census"], encoding="utf-8"))
    doc34 = json.load(open(CASES34, encoding="utf-8"))
    assert cen["cases_sha256"] == MJ._sha(CASES34) and cen["level"] == "base"
    assert MJ.mesh_code_check(cen, nm["census"], JOBS34, "FIXTURE")["mesh_code_sha"] == F.mesh_code_sha() or cen["code_sha"] == F.code_sha()
    assert cen["n_errors"] == 0 and cen["n_parts"] == sum(len(F.case_parts(c)[0]) for c in doc34["cases"])
    assert sorted(p["l2_stage"] for p in cen["parts"] if p.get("l2_stage")) == \
        sorted(a["id"] for c in doc34["cases"] for a in c["wheel_args"].values())


def _calib_basis_ok(basis, cal):
    """основание времени с замером другого отбора: замер принят по отпечатку кода сетки (текущий mesh_code_sha), код fea_mass
    замера назван отдельно и не выдаётся за текущий"""
    code = json.load(open(cal, encoding="utf-8"))["code_sha"]
    assert f"тот же код сетки и входа ccx - mesh_code_sha {F.mesh_code_sha()}" in basis and "input.mesh_code_check.calib" in basis
    assert f"код fea_mass замера - {code}" in basis and "тот же код fea_mass" not in basis


def test_calib_from_other_selection(tmp_path):
    """--calib-from: замер сеток другого отбора (тот же код сетки и входа ccx - mesh_code_sha, те же виды деталей) вместо своего -
    вход calib и его sha256 в файле задач, в основании времени пометка «замер другого отбора» с отпечатком сетки и кодом fea_mass
    замера; у своего замера пометки нет; без ключа и без своего замера - отказ"""
    nm34 = MJ.names(CASES34)
    if not os.path.isfile(nm34["census"]):
        pytest.skip("перепись v3.4 не собрана (fea_mass.py census)")
    cal33 = MJ.names(CASES)["calib"]
    out = tmp_path / "jobs34.json"
    assert MJ.main(["--cases", CASES34, "--calib-from", cal33, "--no-plan", "--out", str(out)]) == 0
    j = json.load(open(out, encoding="utf-8"))
    assert j["input"]["calib"] == MJ._rel(cal33) and j["input"]["calib_sha256"] == MJ._sha(cal33)
    assert "замер другого отбора" in j["time_model"]["basis"] and MJ._rel(nm34["census"]) in j["time_model"]["basis"]
    _calib_basis_ok(j["time_model"]["basis"], cal33)
    assert len(j["jobs"]) == 8 and j["input"]["cases"] == MJ._rel(CASES34) and j["input"]["code_sha256"] == MJ.pins(CASES34)
    own = MJ.build(CASES, 8, str(tmp_path / "jobs33.json"), MJ.CONV_EVERY)
    assert "замер другого отбора" not in own["time_model"]["basis"] and own["input"]["calib"] == MJ._rel(cal33)
    if not os.path.isfile(nm34["calib"]):
        with pytest.raises(FileNotFoundError):
            MJ.main(["--cases", CASES34, "--no-plan", "--out", str(tmp_path / "no_calib.json")])


# --------------------------------------------------------------------------- 9. запас при 120 %: шаг 120 % против пересчёта от 100 %

def _burst_part(m120, m120d, verdict="годен", pid="turb1"):
    """FIXTURE: деталь с сохранёнными результатами (числа придуманные, правило 18); остальные критерии проходят"""
    return dict(id=pid, kind="axial", role="turb", stage=1, status="ok", verdict=verdict, reasons_hard=[], reasons_soft=[],
                burst=dict(margin=round(m120 * 1.2, 6), margin_120=m120, margin_120_direct=m120d),
                static=dict(fractions=[1.0, 1.15, 1.2], steps=[dict(yield_ratio_avg_max=0.8, yield_ratio_node_max=0.9)]),
                creep={}, lcf={}, campbell=dict(crossings=[], margin_min=None, free_stator=None))


def test_burst_120_direct_governs():
    """пересчёт 1,05 проходит, решённый шаг 120 % - 0,97: отказ, в причине - основание «шаг 120 %»"""
    p = _burst_part(1.05, 0.97)
    assert Q.burst_margin_120(p["burst"]) == (0.97, Q.BURST_120_DIRECT)
    v, hard, soft = Q.verdict(p)
    assert v == "отказ" and len(hard) == 1 and not soft
    assert "0.970" in hard[0] and Q.BURST_120_DIRECT in hard[0] and Q.BURST_120_SCALED not in hard[0]
    assert F._reason_kind(hard[0]) == "burst"
    assert Q.verdict(_burst_part(0.98, 1.02))[0] == "годен"             # шаг 120 % выше пересчёта - решает шаг
    s = F.summarize_variant(dict(j=1, idx=101), [p], [])["summary"]       # FIXTURE: случай
    assert s["burst_min_120"] == 0.97 and s["burst_min_120_basis"] == Q.BURST_120_DIRECT
    _, res = F._verdict_blocks([dict(j=1, idx=101, verdict="отказ", reasons_hard=[], reasons_soft=[], errors=[], summary=s,
                                     parts=[p])])
    assert res[0]["result"]["burst_margin_120"] == 0.97 and res[0]["result"]["burst_margin_120_basis"] == Q.BURST_120_DIRECT


def test_burst_120_fallback_scaled():
    """шага 120 % нет (margin_120_direct None) - пересчёт от 100 % с основанием «шаг 120 % не считался»"""
    p = _burst_part(0.95, None)
    assert Q.burst_margin_120(p["burst"]) == (0.95, Q.BURST_120_SCALED)
    v, hard, _ = Q.verdict(p)
    assert v == "отказ" and Q.BURST_120_SCALED in hard[0] and "0.950" in hard[0]
    assert Q.verdict(_burst_part(1.05, None))[0] == "годен"
    assert Q.burst_margin_120(None) == (None, None) and Q.burst_margin_120(dict(margin=None)) == (None, None)
    s = F.summarize_variant(dict(j=1, idx=101), [p, _burst_part(1.3, 1.25, pid="comp1")], [])["summary"]
    assert s["burst_min_120"] == 0.95 and s["burst_min_120_basis"] == Q.BURST_120_SCALED


def _old_summary(s, parts):
    """FIXTURE: сводка варианта в формате прежнего кода (до основания запаса при 120 %, как у частей bfd5 кода 2494e81895b0f329):
    burst_min_120 - наименьший пересчёт от 100 % (margin_120), ключа burst_min_120_basis нет"""
    out = {k: v for k, v in s.items() if k != "burst_min_120_basis"}
    m = [p["burst"]["margin_120"] for p in parts if isinstance((p.get("burst") or {}).get("margin_120"), (int, float))]
    out["burst_min_120"] = min(m) if m else None
    return out


def _shard_fixture(d, code_sha="FIXTURE_old_code"):
    """FIXTURE: файл случаев (2 варианта) и одна часть (S = 1) с вердиктами прежнего кода (по пересчёту от 100 %); у части не
    текущего кода сводка варианта - прежнего формата (_old_summary: пересчёт, без основания), у части текущего - текущего"""
    cases = [dict(j=7, idx=107, kv="KV-T", key="FIXTURE_a"), dict(j=8, idx=108, kv="KV-T", key="FIXTURE_b")]
    cp = d / "cases.json"
    cp.write_text(json.dumps(dict(source=dict(kv="KV-T"), cases=cases)), encoding="utf-8")
    parts = {7: [_burst_part(1.05, 0.97), _burst_part(1.3, 1.28, pid="comp1")], 8: [_burst_part(1.10, 1.08)]}
    rows = []
    for c in cases:
        r = F.summarize_variant(dict(c, score=1.0, feasible=1), parts[c["j"]], [])
        assert r["verdict"] == "годен"                                    # прежний вердикт: причин у деталей нет
        if code_sha != F.code_sha():
            r["summary"] = _old_summary(r["summary"], parts[c["j"]])
        rows.append(r)
    sh = d / "shards"
    sh.mkdir()
    meta = dict(level=F.LEVEL_TAG, kv="KV-T", n=2, shards=1, shard=0, cases_sha256=F._sha(str(cp)), code_sha=code_sha, opts={},
                j=[c["j"] for c in cases])
    with gzip.open(sh / F.part_name("KV-T", 2, 0, 1), "wt", encoding="utf-8") as fh:
        json.dump(dict(meta, results=rows), fh, ensure_ascii=False)
    return cp, sh


def _shard_summaries(sh):
    """сводки вариантов в части приспособления (по j)"""
    with gzip.open(next(sh.iterdir()), "rt", encoding="utf-8") as fh:
        return {r["j"]: r["summary"] for r in json.load(fh)["results"]}


def test_reverdict_reports_change(tmp_path):
    cp, sh = _shard_fixture(tmp_path)
    was = _shard_summaries(sh)                                            # сводки прежнего кода: пересчёт 1,05 и 1,10, без основания
    assert (was[7]["burst_min_120"], was[8]["burst_min_120"]) == (1.05, 1.10) and not any("burst_min_120_basis" in s for s in was.values())
    for cases in (str(cp), None):                                         # слияние с контролем полноты и части как есть
        out = tmp_path / f"rv_{'m' if cases else 'f'}.json"
        doc = F.write_reverdict([str(sh)], str(out), cases)
        assert json.load(open(out, encoding="utf-8"))["code_sha_now"] == F.code_sha() == doc["code_sha_now"]
        assert doc["code_sha_results"] == ["FIXTURE_old_code"] and doc["input"]["mode"] == ("merge" if cases else "files")
        ch = doc["changed"]
        assert [(p["j"], p["part"], p["verdict_was"], p["verdict_now"]) for p in ch["parts"]] == [(7, "turb1", "годен", "отказ")]
        p = ch["parts"][0]
        assert p["code_sha_results"] == "FIXTURE_old_code" and p["burst_basis"] == Q.BURST_120_DIRECT
        assert p["margin_120"] == 1.05 and p["margin_120_direct"] == 0.97 and Q.BURST_120_DIRECT in p["reasons_hard_now"][0]
        assert [(v["j"], v["verdict_was"], v["verdict_now"]) for v in ch["variants"]] == [(7, "годен", "отказ")]
        assert doc["verdicts_was"] == {"годен": 2} and doc["verdicts_now"] == {"отказ": 1, "годен": 1}
        v7 = next(v for v in doc["variants"] if v["j"] == 7)
        assert v7["verdict"] == "отказ" and v7["reasons_hard"][0].startswith("turb1: запас по разрушающей частоте при 120 %")
        sv = {v["j"]: v["summary"] for v in doc["variants"]}             # сводка пересчитана: шаг 120 %, основание рядом
        assert [(sv[j]["burst_min_120"], sv[j]["burst_min_120_basis"]) for j in (7, 8)] == [(0.97, Q.BURST_120_DIRECT),
                                                                                           (1.08, Q.BURST_120_DIRECT)]
        r7 = next(x["result"] for x in doc["results"] if x["key"] == "j7:turb1")
        assert r7["burst_margin_120"] == 0.97 and r7["burst_margin_120_basis"] == Q.BURST_120_DIRECT and r7["verdict"] == "отказ"
    p1, _, _, _ = F.write_merge(str(cp), [str(sh)], str(tmp_path / "merged"))   # слияние частей прежнего кода - вердикты уже заново
    dm = F.write_reverdict([p1], str(tmp_path / "rv_merged.json"))
    assert dm["code_sha_results"] == ["FIXTURE_old_code"] and dm["changed"]["parts"] == [] and dm["changed"]["variants"] == []
    assert dm["verdicts_was"] == dm["verdicts_now"] == {"отказ": 1, "годен": 1}
    rows, _, _ = F._load_results([str(sh)])
    again, ch2 = F.reverdict(F.reverdict(rows)[0])                        # повтор на новых вердиктах - изменений нет
    assert ch2["parts"] == [] and ch2["variants"] == [] and ch2["parts_reasons_only"] == 0
    with pytest.raises(ValueError):
        F._load_results([str(tmp_path / "rv_m.json")])                     # файл вердиктов без деталей - отказ
    assert F.main(["reverdict", "--in", str(sh), "--cases", str(cp), "--out", str(tmp_path / "cli.json")]) == 0


# --------------------------------------------------------------------------- 9а. слияние частей другого кода: вердикты заново
def _merged(out_dir, sfx=""):
    with gzip.open(os.path.join(out_dir, f"fea3d_results{sfx}.json.gz"), "rt", encoding="utf-8") as fh:
        full = json.load(fh)
    return (full, json.load(open(os.path.join(out_dir, f"fea3d_verdicts{sfx}.json"), encoding="utf-8")),
            json.load(open(os.path.join(out_dir, f"fea3d_summary{sfx}.json"), encoding="utf-8")))


def test_merge_old_code_reverdicts(tmp_path):
    """части прежнего кода (вердикт «годен» по пересчёту 1,05; шаг 120 % - 0,97; code_sha FIXTURE_old_code): слияние текущим кодом -
    «отказ» в деталях, вариантах, выгрузке уровня 1 и сводке; в итоге - code_sha расчёта и текущий, reverdict, смены вердиктов"""
    cp, sh = _shard_fixture(tmp_path)
    was = _shard_summaries(sh)                                            # сводки частей - прежнего формата (пересчёт, без основания)
    assert was[7]["burst_min_120"] == 1.05 and "burst_min_120_basis" not in was[7]
    out = tmp_path / "merged"
    p1, p2, p3, s = F.write_merge(str(cp), [str(sh)], str(out))
    full, ver, summ = _merged(str(out))
    for d in (full, ver, summ):
        assert d["reverdict"] is True and d["code_sha_results"] == "FIXTURE_old_code" and d["code_sha_now"] == F.code_sha()
        assert d["verdicts_was"] == {"годен": 2}
        ch = d["changed"]
        assert [(p["j"], p["part"], p["verdict_was"], p["verdict_now"]) for p in ch["parts"]] == [(7, "turb1", "годен", "отказ")]
        assert [(v["j"], v["verdict_was"], v["verdict_now"]) for v in ch["variants"]] == [(7, "годен", "отказ")]
        assert ch["parts"][0]["burst_basis"] == Q.BURST_120_DIRECT and ch["parts_reasons_only"] == 0
    assert full["code_sha"] == ver["code_sha"] == "FIXTURE_old_code" and "mesh_code_sha" not in full     # код расчёта чисел ccx
    # согласованность: вердикт детали, варианта, выгрузки уровня 1 и запас сводки - одним (текущим) кодом
    v7 = next(v for v in full["variants"] if v["j"] == 7)
    t7 = next(p for p in v7["parts"] if p["id"] == "turb1")
    assert t7["verdict"] == "отказ" and Q.BURST_120_DIRECT in t7["reasons_hard"][0] and t7["burst"]["margin_120"] == 1.05
    assert v7["verdict"] == "отказ" and v7["summary"]["burst_min_120"] == 0.97
    assert v7["summary"]["burst_min_120_basis"] == Q.BURST_120_DIRECT
    v8 = next(v for v in full["variants"] if v["j"] == 8)
    assert (v8["verdict"], v8["summary"]["burst_min_120"], v8["summary"]["burst_min_120_basis"]) == ("годен", 1.08, Q.BURST_120_DIRECT)
    for r in full["variants"]:
        vv = next(v for v in ver["variants"] if v["j"] == r["j"])
        assert vv["verdict"] == r["verdict"] == ("отказ" if r["j"] == 7 else "годен") and vv["summary"] == r["summary"]
        assert vv["reasons_hard"] == r["reasons_hard"]
        for p in r["parts"]:
            x = next(i["result"] for i in ver["results"] if i["key"] == f"j{r['j']}:{p['id']}")
            assert x["verdict"] == p["verdict"] and (x["burst_margin_120"], x["burst_margin_120_basis"]) == Q.burst_margin_120(p["burst"])
            assert (x["burst_margin_120"] < Q.CRIT["burst_120_min"]) == (p["verdict"] == "отказ")
    assert s["verdicts"] == summ["summary"]["verdicts"] == full["summary"]["verdicts"] == {"отказ": 1, "годен": 1}
    # отсев до отбора 50: apply_verdicts (select --verdicts) и merge_l1.apply_fea_results - одни и те же варианты
    if FUNNEL not in sys.path:
        sys.path.insert(0, FUNNEL)
    import merge_l1 as ML1
    recs_a = [dict(j=7, idx=107, feasible=1), dict(j=8, idx=108, feasible=1)]           # FIXTURE: записи уровня 1
    recs_b = copy.deepcopy(recs_a)
    _, n_a = F.apply_verdicts(recs_a, p2)
    _, n_b = ML1.apply_fea_results(recs_b, p2)
    assert n_a == n_b == 1 and [bool(r["feasible"]) for r in recs_a] == [bool(r["feasible"]) for r in recs_b] == [False, True]
    # тот же итог - повторное слияние даёт те же файлы (вердикты заново детерминированы)
    F.write_merge(str(cp), [str(sh)], str(tmp_path / "merged2"))
    assert _merged(str(tmp_path / "merged2"))[1:] == (ver, summ)


def _ref_fea_mass(tmp_path):
    """fea_mass.py до вердиктов заново при слиянии: самая новая версия в истории git с _verdict_blocks (запас при 120 % - помощник
    post3d, как сейчас) и без _merge_reverdict - модулем fea_mass_ref (модули сетки и post3d - те же, уже загруженные)"""
    rel = f"{MJ.REL}/fea_mass.py"
    for c in (_git("log", "--format=%H", "--", rel) or b"").decode().split():
        src = _git("show", f"{c}:{rel}")
        if src and b"def _verdict_blocks" in src and b"def _merge_reverdict" not in src:
            p = tmp_path / "ref" / "fea_mass_ref.py"
            p.parent.mkdir()
            p.write_bytes(src)
            spec = importlib.util.spec_from_file_location("fea_mass_ref", str(p))
            m = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(m)
            return c, m
    pytest.skip("в истории HEAD нет версии fea_mass.py до вердиктов заново при слиянии (мелкий клон или squash-слияние PR: прежние "
                "версии - только в ветке PR)")


def test_merge_same_code_unchanged_vs_previous(tmp_path, monkeypatch):
    """части текущего кода (code_sha = текущий): итог слияния, вердикты и сводка - байт в байт как у прежнего write_merge; вердикт
    части не пересчитывается (тот же код), блока reverdict нет"""
    monkeypatch.setattr(sys, "path", list(sys.path))                    # модуль из истории дописывает свою папку в sys.path
    c, ref = _ref_fea_mass(tmp_path)
    cp, sh = _shard_fixture(tmp_path, code_sha=F.code_sha())
    a, b = tmp_path / "new", tmp_path / "old"
    F.write_merge(str(cp), [str(sh)], str(a), "_x", "")
    ref.write_merge(str(cp), [str(sh)], str(b), "_x", "")
    for f in ("fea3d_verdicts_x.json", "fea3d_summary_x.json"):
        assert (a / f).read_bytes() == (b / f).read_bytes(), (f, c[:12])
    with gzip.open(a / "fea3d_results_x.json.gz", "rb") as fa, gzip.open(b / "fea3d_results_x.json.gz", "rb") as fb:
        assert fa.read() == fb.read(), c[:12]                           # заголовок gzip (время записи) не сравнивается
    full, ver, summ = _merged(str(a), "_x")
    assert not {"reverdict", "code_sha_results", "code_sha_now", "changed"} & (set(full) | set(ver) | set(summ))
    assert next(v for v in ver["variants"] if v["j"] == 7)["verdict"] == "годен"      # вердикт тем же кодом - как записан


# --------------------------------------------------------------------------- 10. отпечаток кода сетки, входа ccx и времени
def test_mesh_code_scope():
    src = open(os.path.join(HERE, "fea_mass.py"), encoding="utf-8").read()
    defs = F._top_defs(src)
    assert [n for n in F.MESH_CODE_DEFS if n not in defs] == []
    assert set(F.MESH_CODE_FILES) < set(F.CODE_FILES) and "post3d.py" not in F.MESH_CODE_FILES
    assert not {"summarize_variant", "variant_verdict", "write_merge", "reverdict", "census", "run_shards"} & set(F.MESH_CODE_DEFS)
    for f in F.MESH_CODE_FILES:                                         # модули сетки и входа ccx не импортируют post3d и fea_mass
        tree = ast.parse(open(os.path.join(HERE, f), encoding="utf-8").read())
        names = {a.name.split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names}
        names |= {(n.module or "").split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.ImportFrom)}
        assert not {"post3d", "fea_mass"} & names, f


def test_mesh_code_sha_ignores_verdict_code():
    files = {f: open(os.path.join(HERE, f), "rb").read() for f in F.CODE_FILES}
    now = F.mesh_code_sha()
    assert F.mesh_code_sha(files.__getitem__) == now and len(now) == 16
    src = files["fea_mass.py"].decode("utf-8")
    defs = F._top_defs(src)

    def patched(name, extra="\n    # FIXTURE: правка"):
        seg = defs[name]
        head, rest = seg.split("\n", 1)
        return dict(files, **{"fea_mass.py": src.replace(seg, head + extra + "\n" + rest, 1).encode("utf-8")}).__getitem__
    for name in ("summarize_variant", "variant_verdict", "_verdict_blocks", "write_merge", "census", "run_shards"):   # вердикты, вывод
        assert F.mesh_code_sha(patched(name)) == now, name
    for name in ("build_mesh", "run_part", "_mat_cards", "case_parts", "_census_job"):           # сетка, вход ccx, перепись
        assert F.mesh_code_sha(patched(name)) != now, name
    d0 = defs["DEFAULTS"]
    assert F.mesh_code_sha(dict(files, **{"fea_mass.py": src.replace(d0, d0.replace("nmodes=12", "nmodes=13"), 1).encode()})
                           .__getitem__) != now                                               # FIXTURE: другое число форм
    assert F.mesh_code_sha(dict(files, **{"post3d.py": b"# FIXTURE"}).__getitem__) == now         # post3d не читается
    assert F.mesh_code_sha(dict(files, **{"geom3d.py": files["geom3d.py"] + b"\n# FIXTURE"}).__getitem__) != now
    gone = src.replace(defs["_census_job"], "", 1).encode("utf-8")                               # определение пропало - другой
    assert F.mesh_code_sha(dict(files, **{"fea_mass.py": gone}).__getitem__) != now


def test_mesh_and_decks_without_post3d(doc, monkeypatch):
    """сетка, температуры, карты материалов и входы статики и частот строятся, когда любой вызов post3d - отказ (сетка coarse)"""
    import ccx3d as C

    def boom(*a, **k):
        raise AssertionError("post3d при построении сетки и входа ccx")
    for n in dir(Q):
        if callable(getattr(Q, n)) and not n.startswith("__") and getattr(getattr(Q, n), "__module__", "") == "post3d":
            monkeypatch.setattr(Q, n, boom)
    p = _part(doc, "r01_j131", "pt1")
    row = F._census_job((131, "r01_j131", p, "coarse"))
    assert "error" not in row and row["nodes"] > 0
    mesh = F.build_mesh(p, "coarse")
    T = F.temperature_nodes(mesh, p)
    cards = F._mat_cards(F.part_materials(p), mesh)
    st = C.static_deck(mesh.meta["Z"], cards, p["rpm"], F.DEFAULTS["static_fracs"], mesh.node_ids, T)
    fq = C.freq_deck(mesh.meta["Z"], cards, p["rpm"], [1.0], mesh.node_ids, T, F.DEFAULTS["nmodes"], 1, nd_min=1)
    assert st.count("*STATIC\n") == 3 and "*FREQUENCY" in fq


def test_census_and_shards_record_mesh_code_sha(tmp_path, monkeypatch):
    """перепись и части пишут mesh_code_sha (сетки и ccx здесь нет: заглушки FIXTURE); итог слияния переносит его из частей"""
    import ccx3d as C
    cp, _ = _shard_fixture(tmp_path)
    monkeypatch.setattr(F, "case_parts", lambda c: ([_burst_part(1.3, 1.25)], []))
    monkeypatch.setattr(F, "_census_job", lambda jb: dict(j=jb[0], key=jb[1], id=jb[2]["id"], kind=jb[2]["kind"], nodes=1, nd=1))
    cen = F.census(str(cp), "coarse")
    assert cen["mesh_code_sha"] == F.mesh_code_sha() and cen["code_sha"] == F.code_sha() and cen["n_parts"] == 2
    monkeypatch.setattr(C, "ccx_version", lambda: "FIXTURE")           # ccx не вызывается
    monkeypatch.setattr(F, "run_variants", lambda cases, *a, **k: ([F.summarize_variant(dict(c, score=1.0, feasible=1),
                                                                                         [_burst_part(1.3, 1.25)], []) for c in cases], 1.0))
    parts = F.run_shards(str(cp), 2, [0, 1], str(tmp_path / "sh2"), dict(F.DEFAULTS), 1)
    for p in parts:
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            m = json.load(fh)
        assert m["mesh_code_sha"] == F.mesh_code_sha() and m["code_sha"] == F.code_sha()
    F.write_merge(str(cp), [str(tmp_path / "sh2")], str(tmp_path / "m2"))
    full, ver, _ = _merged(str(tmp_path / "m2"))
    assert full["mesh_code_sha"] == F.mesh_code_sha() and "reverdict" not in full
    assert MJ.mesh_code_check(full, str(tmp_path / "m2" / "fea3d_results.json.gz"), JOBS, "FIXTURE")["basis"].startswith("mesh_code_sha")


def test_mesh_code_check_records(tmp_path):
    rec = tmp_path / "rec.json"                                          # FIXTURE: путь записи для текста отказа
    now = F.mesh_code_sha()
    assert MJ.mesh_code_check(dict(mesh_code_sha=now, code_sha="FIXTURE_other"), str(rec), JOBS, "FIXTURE")["mesh_code_sha"] == now
    with pytest.raises(SystemExit):
        MJ.mesh_code_check(dict(mesh_code_sha="0" * 16, code_sha=F.code_sha()), str(rec), JOBS, "FIXTURE")   # FIXTURE: чужая сетка
    assert MJ.mesh_code_check(dict(code_sha=F.code_sha()), str(rec), JOBS, "FIXTURE")["code_sha"] == F.code_sha()
    with pytest.raises(SystemExit):
        MJ.mesh_code_check(dict(code_sha="FIXTURE_unknown"), str(rec), JOBS, "FIXTURE")       # прежний код, пинов этого кода нет
    with pytest.raises(SystemExit):
        MJ.mesh_code_check(dict(), str(rec), JOBS, "FIXTURE")
    # прежняя запись (перепись этого отбора без полей аттестации - только code_sha): запасной путь по пинам версии файла задач
    # с тем же code_sha; его итог - тот же, что записан аттестацией (второй способ)
    cen_path = MJ.names(CASES)["census"]
    cen = json.load(open(cen_path, encoding="utf-8"))
    old = {k: v for k, v in cen.items() if k not in ("mesh_code_sha", "mesh_code_basis")}
    if old["code_sha"] == F.code_sha():
        pytest.skip("перепись - текущего кода: путь прежней записи не проверить на ней")
    leg = MJ.legacy_mesh_code(old["code_sha"], JOBS)
    if leg.get("error"):
        with pytest.raises(SystemExit):
            MJ.mesh_code_check(old, cen_path, JOBS, "FIXTURE")
        pytest.skip(f"запасной путь по истории git не проверить ({leg['error']}): отказ проверен, приём - нет")
    if leg["mesh_code_sha"] != now:
        # код сетки менялся после переписи (10.12.2026: n_cool parts3d, масштаб отверстия geom3d): запасной путь даёт код переписи,
        # он записан в основании; запись переаттестована текущим отпечатком (lame_series.py attest, тождество - l3_lame/
        # fea3d_identity_l3_lame.json), а без аттестации - отказ
        assert cen.get("mesh_code_sha") == now and leg["mesh_code_sha"] in cen["mesh_code_basis"], cen_path
        with pytest.raises(SystemExit):
            MJ.mesh_code_check(old, cen_path, JOBS, "FIXTURE")
        return
    assert cen.get("mesh_code_sha") in (None, now)                                       # аттестация = запасной путь
    r = MJ.mesh_code_check(old, cen_path, JOBS, "FIXTURE")
    j_commit = json.loads(_git("show", f"{leg['commit']}:{os.path.relpath(JOBS, REPO)}"))
    assert r["mesh_code_sha"] == now and r["code_sha"] == old["code_sha"] == j_commit["input"]["code_sha_fea_mass"]
    assert r["jobs"] == os.path.relpath(JOBS, REPO)
    with pytest.raises(SystemExit):                                      # тот же code_sha, но истории файла задач нет - отказ
        MJ.mesh_code_check(old, cen_path, str(tmp_path / "jobs_FIXTURE.json"), "FIXTURE")


# --------------------------------------------------------------------------- 10а. аттестация записей и запасной путь без истории
RECORDS = (("census", CASES, JOBS), ("census", CASES34, JOBS34), ("calib", CASES, JOBS))


def test_records_attested_without_git(monkeypatch, tmp_path):
    """перепись v3.3, перепись v3.4 и замер v3.3 (сделаны до поля mesh_code_sha) несут аттестацию mesh_code_sha и основание
    mesh_code_basis: сборщик принимает их по полю, когда git нет совсем (squash-слияние, мелкий клон, архив); та же запись без
    аттестации без git - отказ; файл задач v3.4 (замер v3.3, --calib-from) и v3.3 собираются без git"""
    now = F.mesh_code_sha()
    monkeypatch.setattr(MJ, "_git", lambda *a: None)                     # git нет
    monkeypatch.setattr(MJ, "_BLOBS", {})
    for kind, cases, jobs in RECORDS:
        path = MJ.names(cases)[kind]
        rec = json.load(open(path, encoding="utf-8"))
        assert rec["mesh_code_sha"] == now, path
        b = rec["mesh_code_basis"]
        assert rec["code_sha"] in b and "e750dc4" in b and now in b, path
        assert "PR #62" in b and "refs/pull/62/head" in b, path           # коммиты основания после squash-слияния - в ссылке PR
        r = MJ.mesh_code_check(rec, path, jobs, "FIXTURE")
        assert r == dict(basis="mesh_code_sha записи", mesh_code_sha=now, record_basis=b)
        old = {k: v for k, v in rec.items() if k not in ("mesh_code_sha", "mesh_code_basis")}
        if old["code_sha"] != F.code_sha():
            with pytest.raises(SystemExit, match="истории нет"):
                MJ.mesh_code_check(old, path, jobs, "FIXTURE")
    cal33 = MJ.names(CASES)["calib"]
    out = tmp_path / "jobs34.json"
    assert MJ.main(["--cases", CASES34, "--calib-from", cal33, "--no-plan", "--out", str(out)]) == 0
    j34 = json.load(open(out, encoding="utf-8"))
    chk = j34["input"]["mesh_code_check"]
    assert set(chk) == {"census", "calib"} and all(x["basis"] == "mesh_code_sha записи" and x["mesh_code_sha"] == now
                                                   for x in chk.values())
    assert j34["input"]["calib"] == MJ._rel(cal33) and j34["input"]["calib_sha256"] == MJ._sha(cal33)     # замер v3.3, не свой
    assert "замер другого отбора" in j34["time_model"]["basis"]
    _calib_basis_ok(j34["time_model"]["basis"], cal33)
    d33 = MJ.build(CASES, 8, str(tmp_path / "jobs33.json"), MJ.CONV_EVERY)
    assert d33["input"]["mesh_code_sha"] == now and d33["input"]["code_sha256"] == MJ.pins(CASES)


def _fake_history(jobs_rel, inp, parents=True, shallow=False, files=None):
    """FIXTURE: история git из одной версии файла задач jobs_rel (коммит FIXTURE_c1, вход inp) и версий файлов files (путь от
    корня -> bytes) в том же коммите; остальные файлы - только на диске"""
    files = files or {}

    def git(*a):
        if a[:2] == ("rev-parse", "--is-shallow-repository"):
            return b"true\n" if shallow else b"false\n"
        if a[:2] == ("rev-list", "--parents"):
            return b"FIXTURE_c1 FIXTURE_c0\n" if parents else b"FIXTURE_c1\n"
        if a[0] == "log":                                               # версии - в другой ссылке (ветка после squash): только --all
            return b"FIXTURE_c1\n" if (a[-1] == jobs_rel or a[-1] in files) and "--all" in a else b""
        if a == ("show", f"FIXTURE_c1:{jobs_rel}"):
            return json.dumps(dict(input=inp)).encode("utf-8")
        if a[0] == "show" and a[1].startswith("FIXTURE_c1:") and a[1].split(":", 1)[1] in files:
            return files[a[1].split(":", 1)[1]]
        return None
    return git


def test_legacy_refused_without_history(monkeypatch):
    """запасной путь: версия файла задач с тем же code_sha в граничном коммите мелкого клона (или корневом) - без родителей -
    «истории нет», отказ, хотя файлы по пинам на диске дали бы тот же отпечаток; с родителем - приём (контроль приспособления)"""
    jobs = os.path.join(HERE, "jobs_FIXTURE_legacy.json")               # FIXTURE: файла нет, версия - только в истории-заглушке
    inp = dict(code_sha_fea_mass=F.code_sha(), code_sha256=MJ.pins(CASES))
    for shallow in (True, False):
        monkeypatch.setattr(MJ, "_BLOBS", {})
        monkeypatch.setattr(MJ, "_git", _fake_history(MJ._rel(jobs), inp, parents=False, shallow=shallow))
        leg = MJ.legacy_mesh_code(F.code_sha(), jobs)
        assert "истории нет" in leg["error"] and ("мелкий клон" in leg["error"]) == shallow and "mesh_code_sha" not in leg
    monkeypatch.setattr(MJ, "_BLOBS", {})
    monkeypatch.setattr(MJ, "_git", _fake_history(MJ._rel(jobs), inp, parents=True))
    leg = MJ.legacy_mesh_code(F.code_sha(), jobs)
    assert leg["mesh_code_sha"] == F.mesh_code_sha() and leg["commit"] == "FIXTURE_c1"


def test_legacy_pins_must_give_code_sha(monkeypatch):
    """запасной путь: версия файла задач с code_sha_fea_mass записи, но файлы по её пинам дают другой code_sha - отказ (иначе
    запись чужого кода прошла бы по отпечатку файлов пинов); файлов по пинам нет - отказ"""
    jobs = os.path.join(HERE, "jobs_FIXTURE_legacy.json")
    pins = MJ.pins(CASES)                                                # файлы на диске - текущий код
    monkeypatch.setattr(MJ, "_BLOBS", {})
    monkeypatch.setattr(MJ, "_git", _fake_history(MJ._rel(jobs), dict(code_sha_fea_mass="FIXTURE_code_sha", code_sha256=pins)))
    leg = MJ.legacy_mesh_code("FIXTURE_code_sha", jobs)
    assert "code_sha файлов по пинам" in leg.get("error", "") and F.code_sha() in leg["error"]
    with pytest.raises(SystemExit):
        MJ.mesh_code_check(dict(code_sha="FIXTURE_code_sha"), os.path.join(HERE, "rec_FIXTURE.json"), jobs, "FIXTURE")
    bad = dict(pins, **{f"{MJ.REL}/geom3d.py": "0" * 64})               # FIXTURE: пин без файла
    monkeypatch.setattr(MJ, "_BLOBS", {})
    monkeypatch.setattr(MJ, "_git", _fake_history(MJ._rel(jobs), dict(code_sha_fea_mass="FIXTURE_code_sha", code_sha256=bad)))
    assert "файлов по пинам нет" in MJ.legacy_mesh_code("FIXTURE_code_sha", jobs)["error"]


def test_legacy_other_mesh_code_refused(monkeypatch):
    """запасной путь: файлы по пинам версии файла задач дают code_sha записи, но код сетки у них другой (geom3d.py той версии -
    FIXTURE) - legacy_mesh_code возвращает отпечаток, mesh_code_check отказывает «по пинам другие: geom3d.py» (иначе запись чужой
    сетки прошла бы с текущим mesh_code_sha в input.mesh_code_check); та же история с правкой только post3d.py (вердикты, не сетка) -
    приём по пинам (контроль приспособления)"""
    jobs = os.path.join(HERE, "jobs_FIXTURE_legacy.json")               # FIXTURE: файла нет, версия - только в истории-заглушке
    rec = os.path.join(HERE, "rec_FIXTURE.json")
    disk = {f: open(os.path.join(HERE, f), "rb").read() for f in F.CODE_FILES}

    def history(name, tail):
        """версия кода в FIXTURE_c1: файл name с припиской tail, остальные - как на диске; возврат - её code_sha"""
        files = dict(disk, **{name: disk[name] + tail})
        cs = hashlib.sha256(b"".join(files[f] for f in F.CODE_FILES)).hexdigest()[:16]
        rel = f"{MJ.REL}/{name}"
        pins = dict(MJ.pins(CASES), **{rel: hashlib.sha256(files[name]).hexdigest()})
        monkeypatch.setattr(MJ, "_BLOBS", {})
        monkeypatch.setattr(MJ, "_git", _fake_history(MJ._rel(jobs), dict(code_sha_fea_mass=cs, code_sha256=pins),
                                                      files={rel: files[name]}))
        return cs
    cs = history("geom3d.py", "\n# FIXTURE: geom3d.py другого кода сетки\n".encode("utf-8"))
    assert cs != F.code_sha()
    leg = MJ.legacy_mesh_code(cs, jobs)
    assert "error" not in leg and leg["commit"] == "FIXTURE_c1" and leg["mesh_code_sha"] != F.mesh_code_sha()
    cur = F.mesh_code_parts()
    assert [k for k, v in leg["parts"].items() if v != cur.get(k)] == ["geom3d.py"]
    with pytest.raises(SystemExit, match="по пинам другие: geom3d.py"):
        MJ.mesh_code_check(dict(code_sha=cs), rec, jobs, "FIXTURE")
    cs2 = history("post3d.py", "\n# FIXTURE: post3d.py другого кода вердиктов\n".encode("utf-8"))
    assert cs2 not in (cs, F.code_sha())
    r = MJ.mesh_code_check(dict(code_sha=cs2), rec, jobs, "FIXTURE")
    assert r == dict(basis="пины файла задач того же code_sha (прежняя запись без mesh_code_sha)", code_sha=cs2,
                     mesh_code_sha=F.mesh_code_sha(), jobs=MJ._rel(jobs), commit="FIXTURE_c1")


def _foreign_record(path, out):
    """FIXTURE: копия записи (перепись, замер) с чужим отпечатком кода сетки"""
    rec = json.load(open(path, encoding="utf-8"))
    rec["mesh_code_sha"] = "FIXTURE_mesh_other"
    out.write_text(json.dumps(rec, ensure_ascii=False), encoding="utf-8")
    return str(out)


def test_build_refuses_foreign_mesh_code(tmp_path):
    """сквозной путь сборщика: перепись (build) или замер (build, main --calib-from) чужого кода сетки - отказ «другой код сетки»
    до задач, файл задач не пишется (приём тех же записей с текущим отпечатком - test_records_attested_without_git)"""
    nm = MJ.names(CASES)
    with pytest.raises(SystemExit, match="другой код сетки"):
        MJ.build(CASES, 8, str(tmp_path / "j1.json"), MJ.CONV_EVERY, MJ.LEVEL,
                 dict(nm, census=_foreign_record(nm["census"], tmp_path / "census.json")))
    with pytest.raises(SystemExit, match="другой код сетки"):
        MJ.build(CASES, 8, str(tmp_path / "j2.json"), MJ.CONV_EVERY, MJ.LEVEL,
                 dict(nm, calib=_foreign_record(nm["calib"], tmp_path / "calib.json")))
    with pytest.raises(SystemExit, match="другой код сетки"):
        MJ.main(["--cases", CASES34, "--calib-from", _foreign_record(nm["calib"], tmp_path / "calib34.json"), "--no-plan",
                 "--out", str(tmp_path / "j3.json")])
    assert not [f for f in ("j1.json", "j2.json", "j3.json") if (tmp_path / f).exists()]


_ATTEST = re.compile(rb'^ "mesh_code_(?:sha|basis)": [^\n]*\n', re.M)


@pytest.mark.parametrize("cases_path", [CASES, CASES34], ids=["l3_v33", "l3_v34_choke"])
def test_jobs_inputs_match_records(cases_path):
    """файл задач - запись прогона, записи его входов (перепись, замер, проба, cpu, потоки) - на диске: sha256 входа = sha256 файла
    как есть или без двух строк аттестации (mesh_code_sha, mesh_code_basis; дописаны после сборки задач) - числа записей не
    менялись, связь файла задач с записями держится без истории git (squash-слияние, мелкий клон)"""
    jobs = MJ.names(cases_path)["out"]
    if not os.path.isfile(jobs):
        pytest.skip(f"{os.path.basename(jobs)} ещё не собран")
    inp = json.load(open(jobs, encoding="utf-8"))["input"]
    seen = []
    for k in ("census", "probe", "calib", "cpu", "threads"):
        if not inp.get(k):
            continue
        b = _read_disk(inp[k])
        seen.append(k)
        if hashlib.sha256(b).hexdigest() == inp[f"{k}_sha256"]:
            continue
        old, n = _ATTEST.subn(b"", b)
        assert n == 2 and hashlib.sha256(old).hexdigest() == inp[f"{k}_sha256"], f"{inp[k]}: не та запись, по которой собран файл задач"
        rec, was = json.loads(b), json.loads(old)
        assert {x: v for x, v in rec.items() if x not in ("mesh_code_sha", "mesh_code_basis")} == was and "mesh_code_sha" not in was
        assert list(rec).index("mesh_code_sha") == list(rec).index("code_sha") + 1 and rec["mesh_code_basis"]
    assert {"census", "calib"} <= set(seen)


def test_as_of_shallow_boundary(monkeypatch):
    """помощник тестов: граничный коммит мелкого клона (без родителей) - «истории нет», а не коммит, где будто менялся файл"""
    real = _git

    def git(*a):
        if a[:2] == ("rev-list", "--parents"):
            return a[-1].encode() + b"\n"
        if a[:2] == ("rev-parse", "--is-shallow-repository"):
            return b"true\n"
        return real(*a)
    monkeypatch.setitem(globals(), "_git", git)
    c, why = _as_of(JOBS)
    assert c is None and ("мелкий клон" in why or "нет истории" in why)
    if F.code_sha() != json.load(open(CASES, encoding="utf-8"))["code_sha"]:
        assert "истории для сверки нет" in _code_label(CASES, json.load(open(CASES, encoding="utf-8"))["code_sha"])


# --------------------------------------------------------------------------- 10б. слияние: отпечаток сетки частей
def test_merge_refuses_mixed_mesh_code(tmp_path):
    """части одного code_sha, но разного mesh_code_sha (сетка и вход ccx - разным кодом) - MergeError, meta_mismatch по
    mesh_code_sha; тот же mesh_code_sha - слияние проходит (контроль приспособления)"""
    cp, _ = _shard_fixture(tmp_path)
    cases = json.load(open(cp, encoding="utf-8"))["cases"]
    parts = {7: [_burst_part(1.3, 1.25)], 8: [_burst_part(1.3, 1.26)]}

    def shards(d, meshes):
        d.mkdir()
        for k, (c, m) in enumerate(zip(cases, meshes)):
            r = F.summarize_variant(dict(c, score=1.0, feasible=1), parts[c["j"]], [])
            meta = dict(level=F.LEVEL_TAG, kv="KV-T", n=2, shards=2, shard=k, cases_sha256=F._sha(str(cp)), code_sha=F.code_sha(),
                        mesh_code_sha=m, opts={}, j=[c["j"]])
            with gzip.open(d / F.part_name("KV-T", 2, k, 2), "wt", encoding="utf-8") as fh:
                json.dump(dict(meta, results=[r]), fh, ensure_ascii=False)
        return str(d)
    with pytest.raises(F.MergeError) as e:
        F.merge(str(cp), [shards(tmp_path / "mixed", ("FIXTURE_mesh_a", "FIXTURE_mesh_b"))])
    errs = json.loads(str(e.value))                                     # часть другого отпечатка отброшена - её номер и в missing
    assert set(errs) == {"meta_mismatch", "missing"} and errs["missing"] == [1] and len(errs["meta_mismatch"]) == 1
    assert set(errs["meta_mismatch"][0]["diff"]) == {"mesh_code_sha"}
    assert sorted(errs["meta_mismatch"][0]["diff"]["mesh_code_sha"]) == ["FIXTURE_mesh_a", "FIXTURE_mesh_b"]
    rows, ref, checks, _ = F.merge(str(cp), [shards(tmp_path / "same", ("FIXTURE_mesh_a", "FIXTURE_mesh_a"))])
    assert ref["mesh_code_sha"] == "FIXTURE_mesh_a" and checks["indices_ok"] and [r["j"] for r in rows] == [7, 8]


# --------------------------------------------------------------------------- 11. сверка сеток при 100 % и кэш деталей с теми же входами
def _camp(rows):
    """FIXTURE: итог детали с таблицей Кэмпбелла {доля: {nd: [частоты]}} (числа придуманные, правило 18)"""
    return dict(status="ok", campbell=dict(table=[dict(rpm_frac=f, nd=nd) for f, nd in rows]))


def test_conv_freq_same_speed_FIXTURE():
    """частоты двух сеток - при доле 1,0 на обеих (не последняя строка основной: 1,2); таблица fine - в conv; без строки 1,0 у
    основной - метрики частот нет; сводка: прежние записи (без freq_rpm_frac) - отдельным ключом _legacy"""
    base = _camp([(0.0, {"0": [90.0, 190.0, 290.0]}), (0.5, {"0": [95.0, 195.0, 295.0]}),
                  (1.0, {"0": [100.0, 200.0, 300.0], "1": [150.0, 250.0, 350.0]}),
                  (1.2, {"0": [110.0, 215.0, 320.0], "1": [160.0, 262.0, 371.0]})])
    fine = _camp([(1.0, {"0": [101.0, 204.0, 297.0], "1": [150.0, 250.0, 350.0]})])
    c = F._conv(base, fine)
    assert c["freq_rpm_frac"] == 1.0 and abs(c["freq_first3_max_abs"] - 0.02) < 1e-12
    assert c["freq_first3_at"] == dict(nd="0", mode=2, rel=c["freq_first3_at"]["rel"]) and c["freq_first3_at"]["rel"] > 0
    assert c["fine"]["campbell_table"] == [fine["campbell"]["table"][0]]
    old = max(abs(y / x - 1) for x, y in zip([110.0, 215.0, 320.0], [101.0, 204.0, 297.0]))     # прежнее правило: 1,2 против 1,0
    assert old > 0.07 > c["freq_first3_max_abs"]
    no10 = F._conv(_camp([(0.0, {"0": [90.0]}), (1.2, {"0": [110.0]})]), fine)
    assert "freq_first3_max_abs" not in no10 and no10["fine"]["campbell_table"] == [fine["campbell"]["table"][0]]
    rows = [dict(verdict="годен", reasons_hard=[], parts=[], conv={"turb1": c, "pt1": dict(freq_first3_max_abs=0.13)})]  # FIXTURE
    mc = F.summary(rows)["mesh_convergence"]
    assert mc["freq_first3_max_abs"]["n"] == 1 and abs(mc["freq_first3_max_abs"]["max"] - 0.02) < 1e-12
    assert mc["freq_first3_max_abs_legacy"]["n"] == 1 and mc["freq_first3_max_abs_legacy"]["max"] == 0.13


def test_part_input_fp_FIXTURE():
    """отпечаток входа детали: срок вызова ccx, шаг сходимости и пустые параметры не входят; деталь, режим, opts, код - входят"""
    p = dict(id="turb1", kind="axial", geom=dict(r_hub=0.2), rpm=10000.0)                     # FIXTURE
    o = dict(F.DEFAULTS, conv_nd_max=2)
    a = F.part_input_fp(p, "main", o, "FIXTURE_code")
    assert a == F.part_input_fp(dict(p), "main", dict(o, timeout_s=1, conv_every=7), "FIXTURE_code") and len(a) == 16
    assert F.part_input_fp(p, "main", dict(F.DEFAULTS, conv_nd_max=None), "FIXTURE_code") == \
        F.part_input_fp(p, "main", dict(F.DEFAULTS), "FIXTURE_code")
    for x in (F.part_input_fp(dict(p, rpm=10001.0), "main", o, "FIXTURE_code"), F.part_input_fp(p, "conv", o, "FIXTURE_code"),
              F.part_input_fp(p, "main", dict(o, level="fine"), "FIXTURE_code"), F.part_input_fp(p, "main", o, "FIXTURE_other")):
        assert x != a


V33 = os.path.join(HERE, "l3_v33", "fea3d_results_l3_v33.json.gz")
V34 = os.path.join(HERE, "l3_v34_choke", "fea3d_results_l3_v34_choke.json.gz")


def test_reuse_v34_from_v33():
    """кэш на записанных прогонах: v3.4 choke (ef60) против итога v3.3 (bfd5) при коде, которым посчитаны оба (code_sha итогов) -
    20 из 48 деталей (турбины и силовые турбины пяти вариантов) с теми же входами, с обеими сетками; их процессорное время ccx в
    ef60 - 9,2 % основной сетки и 5,5 % всего (с сеткой сходимости). Текущим кодом (code_sha другой) - ни одной: кэш строгий"""
    with gzip.open(V34, "rt", encoding="utf-8") as fh:
        r34 = json.load(fh)
    idx, src = F.reuse_index([V33])
    assert src[0]["parts"] == 48 and src[0]["conv"] == 48 and src[0]["code_sha"] == r34["code_sha"]
    _, cases = F.load_cases(CASES34)
    hits = F.reuse_plan(cases, r34["opts"], idx, r34["code_sha"])
    assert len(hits) == 20 and all(h["conv"] for h in hits.values())
    assert {pid for _, pid in hits} == {"turb1", "turb2", "pt1", "pt2"} and len({j for j, _ in hits}) == 5
    assert all(h["main"]["src"]["j"] == j and h["main"]["src"]["id"] == pid for (j, pid), h in hits.items())
    own = {(v["j"], p["id"]): p for v in r34["variants"] for p in v["parts"]}
    conv = {(v["j"], pid): c for v in r34["variants"] for pid, c in (v.get("conv") or {}).items()}
    fine = {k: sum(((c.get("fine") or {}).get(x) or {}).get("cpu_s", 0) for x in ("ccx_static", "ccx_freq")) for k, c in conv.items()}
    main_all, main_hit = sum(p["cpu_ccx_s"] for p in own.values()), sum(own[k]["cpu_ccx_s"] for k in hits)
    all_all, all_hit = main_all + sum(fine.values()), main_hit + sum(fine[k] for k in hits)
    assert round(main_hit / main_all, 3) == 0.092 and round(all_hit / all_all, 3) == 0.055
    if F.code_sha() != r34["code_sha"]:
        assert F.reuse_plan(cases, r34["opts"], idx) == {}


def test_run_shards_reuse_FIXTURE(tmp_path, monkeypatch):
    """run_shards --reuse: деталь с тем же входом из итога-источника не считается (ни main, ни conv), её итог - из источника с
    полем reused, вариант сводится со всеми деталями; часть пишет reuse (источники, детали); слияние переносит источники, сводка -
    reused_parts и время без готовых (ccx и сетки нет: заглушки FIXTURE)"""
    import ccx3d as C
    cases = [dict(j=7, idx=107, kv="KV-T", key="FIXTURE_a"), dict(j=8, idx=108, kv="KV-T", key="FIXTURE_b")]
    cp = tmp_path / "cases.json"
    cp.write_text(json.dumps(dict(source=dict(kv="KV-T"), cases=cases)), encoding="utf-8")

    def parts(c):                                       # FIXTURE: turb1 у обоих вариантов одна и та же, comp1 - своя
        return [dict(id="turb1", kind="axial", role="turb", stage=1, rpm=10000.0),
                dict(id="comp1", kind="wheel", role="comp", stage=1, rpm=10000.0 + c["j"])], []
    monkeypatch.setattr(F, "case_parts", parts)
    monkeypatch.setattr(C, "ccx_version", lambda: "FIXTURE")
    ran = []

    def job(jb):
        j, p, root, opts, mode, split = jb
        ran.append((j, p["id"], mode))
        r = dict(_burst_part(1.3, 1.25, pid=p["id"]), cpu_ccx_s=10.0, t_total_s=11.0)
        r["campbell"] = dict(r["campbell"], table=[dict(rpm_frac=1.0, nd={"0": [100.0, 200.0, 300.0]})])
        return j, p["id"], mode, r
    monkeypatch.setattr(F, "_part_job", job)
    opts = dict(F.DEFAULTS, conv_every=1)
    src_turb = dict(_burst_part(1.3, 1.25), cpu_ccx_s=99.0, t_total_s=99.0)
    src_conv = dict(freq_first3_max_abs=0.01, freq_rpm_frac=1.0, fine=dict(n_nodes=1))
    arch = tmp_path / "fea3d_results_FIXTURE.json.gz"
    with gzip.open(arch, "wt", encoding="utf-8") as fh:
        json.dump(dict(cases="cases.json", cases_sha256=F._sha(str(cp)), code_sha=F.code_sha(), opts=dict(opts, timeout_s=1),
                       variants=[dict(j=7, parts=[src_turb], conv={"turb1": src_conv})]), fh)
    out = F.run_shards(str(cp), 1, [0], str(tmp_path / "sh"), opts, 1, reuse=[str(arch)])
    assert sorted(ran) == [(7, "comp1", "conv"), (7, "comp1", "main"), (8, "comp1", "conv"), (8, "comp1", "main")]
    with gzip.open(out[0], "rt", encoding="utf-8") as fh:
        m = json.load(fh)
    assert m["reuse"]["parts"] == ["j7:turb1", "j8:turb1"] and m["reuse"]["sources"][0]["sha256"] == F._sha(str(arch))
    for r in m["results"]:
        assert [p["id"] for p in r["parts"]] == ["turb1", "comp1"] and r["summary"]["parts"] == 2
        t = r["parts"][0]
        assert t["reused"]["j"] == 7 and t["cpu_ccx_s"] == 99.0 and r["conv"]["turb1"]["reused"]["id"] == "turb1"
        assert "reused" not in r["parts"][1] and "comp1" in r["conv"] and r["t_s"] == 11.0
    F.write_merge(str(cp), [str(tmp_path / "sh")], str(tmp_path / "m"))
    full, _, summ = _merged(str(tmp_path / "m"))
    assert full["reuse_sources"] == m["reuse"]["sources"]
    assert summ["summary"]["reused_parts"] == 2 and summ["summary"]["ccx_cpu_s"]["total"] == 20.0
    ran.clear()                                          # без --reuse - всё считается, как прежде
    F.run_shards(str(cp), 1, [0], str(tmp_path / "sh2"), opts, 1)
    assert len(ran) == 8


def test_make_jobs_reuse_block_v34(tmp_path, monkeypatch):
    """сборщик с --reuse-from: при коде записанных прогонов (code_sha итогов - FIXTURE подмена code_sha()) кэш берёт 20 деталей
    v3.4 из итога v3.3; в задачах - --reuse и пины архива и его файла случаев; смета без этих деталей меньше полной"""
    with gzip.open(V34, "rt", encoding="utf-8") as fh:
        code = json.load(fh)["code_sha"]
    monkeypatch.setattr(F, "code_sha", lambda: code)                     # FIXTURE: код, которым посчитаны v3.3 и v3.4
    out = tmp_path / "jobs34.json"
    cal33 = MJ.names(CASES)["calib"]
    assert MJ.main(["--cases", CASES34, "--calib-from", cal33, "--no-plan", "--out", str(out), "--reuse-from", V33]) == 0
    j = json.load(open(out, encoding="utf-8"))
    rb = j["reuse"]
    assert rb["n_parts"] == 20 and rb["n_conv"] == 20 and rb["sources"][0]["parts"] == 48
    assert 0 < rb["cpu_min_predicted"]["saved"] < rb["cpu_min_predicted"]["all"]
    rel = os.path.relpath(V33, REPO)
    for jb in j["jobs"]:
        assert f"--reuse {rel} " in jb["command"]
        pins = _setup_pins(jb["container_setup"][0])
        assert pins[rel] == F._sha(V33) and pins[os.path.relpath(CASES, REPO)] == F._sha(CASES)
    left = {(r["key"], r["id"]) for s in j["time_model"]["shards"] for r in s["rows"]}
    keys = {c["j"]: c.get("key") for c in json.load(open(CASES34, encoding="utf-8"))["cases"]}
    assert not left & {(keys[p["j"]], p["id"]) for p in rb["parts"]}
