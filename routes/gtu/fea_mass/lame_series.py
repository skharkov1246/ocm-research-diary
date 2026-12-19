#!/usr/bin/env python3
"""Серия l3_lame: 3D-проверка поправки Ламе ложного отверстия цельных колёс компрессора (вариант (b) l3_gate калибровки L1 v3.5).

Цельное колесо (rotor_join «заодно», «сварка») сетка 3D строит с технологическим отверстием r_отв = geom3d core_bore_r1h·r1h (ось
внутри сектора ccx не держит). Калибровка L1 v3.5 (routes/gtu/funnel/calib_l1_from_3d.py, ARTIFACTS bore_edge) делит сырой yr
ступицы на множитель Ламе тонкого диска √(1 + 3·(r_отв/r_пика)⁴) = 1,058-1,089. Серия считает те же колёса (те же случаи и
детали, что у 3D L3 v3.3 и v3.4) с отверстием s·r_отв: s = 1 (контроль воспроизведения), 0,5, 0,25 - и проверяет, как yr ступицы
зависит от r_отв (правило - lame_check.py).

Колёса (решение задания серии): l3_v33 r04_j3/comp2, r21_j428/comp2, l3_v34_choke r45_j93/comp2 (Ni, колёса калибровки с поправкой
Ламе) и l3_v34_choke r26_j53/comp2 (цельное; колесо k_hub_l3raw, пометка hub_unconverged).

Подкоманды (локально, без ccx и AWS; объёмная сетка - только на AWS):
  prepare      файл случаев l3_lame/fea3d_cases_l3_lame.json (порядок: масштаб, затем колесо - часть r % 4 = одно колесо, три s)
  feasibility  геометрия и поверхностная сетка (2D) каждого случая (geom3d.wheel_sector upto="surface") и s = 0,25 на сетке fine
  census       производная перепись: узлы s = 1 - из переписи источника, s < 1 - оценка по 2D (объёмная сетка локально не строится)
  identity     код до правки (коммит OLD_CODE) против текущего: детали всех случаев v3.3, v3.4 и пробы, входы сетки колёс (_mesh_volume
               перехвачен до генерации), вызовы Gmsh в _mesh_volume, определения верхнего уровня, отпечаток кода сетки
  attest       переаттестация записей переписи v3.3, v3.4 и замера v3.3 текущим mesh_code_sha по итогу identity
  expect       предсказание до счёта (lame_check.expect)
  jobs         файл задач (make_jobs_fea_mass.build, только статика, сетка сходимости fine у каждого случая) и runner.py plan
  all          всё по порядку
Все числа, кроме взятых из итогов 3D и записей уровня 1, - оценка.
"""
import argparse
import copy
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import fea_mass as F                 # noqa: E402
import geom3d as G                   # noqa: E402
import lame_check as LC              # noqa: E402
import make_jobs_fea_mass as MJ      # noqa: E402

REPO = MJ.REPO
DATE = "2026-12-10"
NAME = "l3_lame"
DIR = os.path.join(HERE, NAME)
CASES = os.path.join(DIR, f"fea3d_cases_{NAME}.json")
FEAS = os.path.join(DIR, f"fea3d_feasibility_{NAME}.json")
IDENT = os.path.join(DIR, f"fea3d_identity_{NAME}.json")
EXPECT = os.path.join(DIR, f"lame_expect_{NAME}.json")
CALIB_FROM = os.path.join(HERE, "l3_v33_probe", "fea3d_calib_l3_v33.json")
L1_CALIB = os.path.join(REPO, "routes", "gtu", "funnel", "l1_calib_3d.json")
SOURCES = {"l3_v33": dict(cases="fea3d_cases_l3_v33.json", results="l3_v33/fea3d_results_l3_v33.json.gz",
                          census="fea3d_census_l3_v33_base.json"),
           "l3_v34_choke": dict(cases="fea3d_cases_l3_v34_choke.json", results="l3_v34_choke/fea3d_results_l3_v34_choke.json.gz",
                                census="fea3d_census_l3_v34_choke_base.json")}
SERIES = (("l3_v33", "r04_j3"), ("l3_v33", "r21_j428"), ("l3_v34_choke", "r45_j93"), ("l3_v34_choke", "r26_j53"))
PART = "comp2"
SCALES = (1.0, 0.5, 0.25)
SHARDS = 4                 # часть r % 4: одно колесо, три масштаба (одна машина); волна одна
CONV_EVERY = 1             # сетка сходимости fine у каждого случая (как L3 v3.3 и v3.4) - только статика
NODES_EXP_2D = 1.5         # узлы объёмной сетки s < 1 = узлы s = 1 × (узлы 2D s / узлы 2D s = 1)^1,5 (оценка для сметы)
FINE_SCALES = (0.25,)      # поверхностная сетка fine (сетка сходимости) - у наименьшего s
MACHINES_MAX = 6           # задание серии: одна волна, не больше 6 машин
BUDGET_MAX_USD = 40.0      # и верхняя граница сметы меньше 40 долл.
RETRIES = 2                # повторы раннера после потери спота (--retries); верхняя граница по-раннерному - задач × (1 + RETRIES) × цена
                           # новой попытки plan (runner_upper): при 3 повторах была бы не меньше BUDGET_MAX_USD (запись - файл задач,
                           # estimate.usd_upper_bound_runner; решение 10.12.2026)
OLD_CODE = "c2ab68a"       # код до правки (L1 v3.5, отпечаток сетки записей 939e599a918c3cd4); правка - n_cool parts3d и масштаб отверстия.
                           # Код fea_mass в c2ab68a и в 24348a8 (основа круга 4) один и тот же; папки routes/gtu/funnel и platform после
                           # c2ab68a менялись (файлы CHAIN - нет), поэтому повтор identity от c2ab68a даст chain_changed не пустым - запись
                           # тождества (fea3d_identity_l3_lame.json) сделана на c2ab68a и не пересчитывалась
RECORDS = (("census", os.path.join(HERE, "fea3d_census_l3_v33_base.json")),
           ("census", os.path.join(HERE, "fea3d_census_l3_v34_choke_base.json")),
           ("calib", CALIB_FROM))
DECIDED = "принято как рекомендованное (10.12.2026)"


def _rel(p):
    return os.path.relpath(os.path.abspath(p), REPO)


def _sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def _load(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt", encoding="utf-8") as fh:
        return json.load(fh)


def _dump(doc, path, compact=False):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        if compact:
            json.dump(doc, fh, ensure_ascii=False, separators=(",", ":"))
        else:
            fh.write(json.dumps(doc, ensure_ascii=False, indent=1) + "\n")
    return path


def part_fp(part):
    """отпечаток входа детали (case_parts): геометрия, сплавы, поле температур, частота, источники возбуждения - всё, что идёт в
    сетку и вход ccx"""
    return hashlib.sha256(json.dumps(part, sort_keys=True, ensure_ascii=False).encode()).hexdigest()[:16]


def scale_tag(s):
    return f"s{round(100 * s):03d}"


# --------------------------------------------------------------------------- prepare
def source_wheel(run, key):
    """случай и итог 3D источника колеса: (случай, деталь PART текущим кодом, точка пика ступицы итога, сведения итога)"""
    sp = SOURCES[run]
    cpath = os.path.join(HERE, sp["cases"])
    _, cases = F.load_cases(cpath)
    c = next(x for x in cases if x["key"] == key)
    part = next(p for p in F.case_parts(c)[0] if p["id"] == PART)
    if not (part["kind"] == "wheel" and part["role"] == "comp" and part["geom"].get("bore") == "core"):
        raise SystemExit(f"{run}:{key}/{PART}: не цельное колесо компрессора (bore {part['geom'].get('bore')})")
    rpath = os.path.join(HERE, sp["results"])
    res = _load(rpath)
    v = next(x for x in res["variants"] if x.get("key") == key)
    pt = LC.point(v, PART)
    if pt is None:
        raise SystemExit(f"{run}:{key}/{PART}: в итоге 3D нет пика ступицы шага 100 %")
    return c, part, pt, dict(cases=_rel(cpath), cases_sha256=_sha(cpath), results=_rel(rpath), results_sha256=_sha(rpath),
                             code_sha_results=res.get("code_sha"))


def lame_calib():
    """множители Ламе калибровки L1 v3.5 (l1_calib_3d.json l3_gate.solid_wheels) по колесу «отбор:вариант/деталь»"""
    d = json.load(open(L1_CALIB, encoding="utf-8"))
    return {x["wheel"]: x for x in (d.get("l3_gate") or {}).get("solid_wheels") or []}


def prepare(out=CASES):
    """случаи серии: случай источника целиком (та же запись уровня 1 и колёса L2) + only_parts [PART], core_bore_scale s,
    lame_src (источник и его пик ступицы); j = j·1000 + 100·s, key = key_sNNN. Деталь s = 1 - тот же вход, что у источника
    (part_fp сверяется)"""
    cal = lame_calib()
    srcs, sel, ident = {}, [], []
    for run, key in SERIES:
        c0, p0, pt, meta = source_wheel(run, key)
        w = f"{run}:{key}/{PART}"
        cw = cal.get(w) or {}
        srcs[(run, key)] = (c0, p0, dict(run=run, key=key, part=PART, j=c0["j"], **meta, part_fp=part_fp(p0),
                                         yr=pt["yr"], r_peak=pt["r_peak"], r_vm=pt["r_vm"], same_point=pt["same_point"],
                                         z_peak=pt["z_peak"], z_back=pt["z_back"], back_face=pt["back_face"],
                                         double_sided=pt["double_sided"], r_bore=pt["r_bore"], r2=pt["r2"], n_nodes=pt["n_nodes"],
                                         n_nodes_fine=pt["n_nodes_fine"], conv_hub=pt["conv_hub"], R_av_m=pt["R_av_m"],
                                         n_avg_elems=pt["n_avg_elems"], pitch_rad=pt["pitch_rad"],
                                         lame=LC._r(LC.lame(1.0, pt["r_bore"], pt["r_peak"])), lame_calib=cw.get("factor"),
                                         calib_used=cw.get("used"), calib_flags=cw.get("flags")))
    for s in SCALES:
        for run, key in SERIES:
            c0, p0, src = srcs[(run, key)]
            c = copy.deepcopy(c0)
            c.update(j=int(c0["j"]) * 1000 + round(100 * s), key=f"{key}_{scale_tag(s)}", only_parts=[PART], core_bore_scale=float(s),
                     lame_src=src)
            parts, _ = F.case_parts(c)
            if [p["id"] for p in parts] != [PART]:
                raise SystemExit(f"{c['key']}: детали {[p['id'] for p in parts]}, а не [{PART}]")
            p = parts[0]
            same = {k: p[k] == p0[k] for k in set(p) | set(p0)}
            if s == 1.0 and not all(same.values()):
                raise SystemExit(f"{c['key']}: деталь s = 1 не та, что у источника: {[k for k, v in same.items() if not v]}")
            if s != 1.0 and [k for k, v in same.items() if not v] != ["geom"]:
                raise SystemExit(f"{c['key']}: при s < 1 изменилось не только geom: {[k for k, v in same.items() if not v]}")
            g_diff = sorted(k for k in set(p["geom"]) | set(p0["geom"]) if p["geom"].get(k) != p0["geom"].get(k))
            if s != 1.0 and g_diff != ["core_bore_scale"]:
                raise SystemExit(f"{c['key']}: при s < 1 в geom изменилось {g_diff}")
            ident.append(dict(key=c["key"], j=c["j"], scale=s, wheel=f"{run}:{key}/{PART}", part_fp=part_fp(p),
                              same_as_source=(s == 1.0), geom_diff=g_diff))
            sel.append(c)
    src = dict(kind="l3_lame", select=NAME, what="3D-проверка поправки Ламе ложного отверстия цельных колёс компрессора (l3_gate (b))",
               kv=sel[0].get("kv"), n_variants=len(sel), n_wheels=len(SERIES), part=PART, scales=list(SCALES),
               wheels=[f"{r}:{k}/{PART}" for r, k in SERIES], sources=sorted({json.dumps(dict(cases=v[2]["cases"], sha256=v[2]["cases_sha256"],
                                                                                              results=v[2]["results"],
                                                                                              results_sha256=v[2]["results_sha256"]),
                                                                                         sort_keys=True) for v in srcs.values()}),
               identity=dict(rule="деталь s = 1 - тот же вход, что у источника (part_fp: geom, сплавы, поле температур, частота); s < 1 - "
                                  "отличается только geom.core_bore_scale", variants=ident),
               rule=("правило проверки - lame_check.RULE (текст - в l3_lame/lame_expect_l3_lame.json и в поле lame_check файла задач; "
                     "в файле случаев не повторяется, чтобы правка правила не меняла случаи)"), decided=DECIDED)
    src["sources"] = [json.loads(x) for x in src["sources"]]
    doc = dict(title="массовая 3D-прочность: случаи серии l3_lame (поправка Ламе, цельные колёса компрессора)", date=DATE, source=src,
               n=len(sel), code_sha=F.code_sha(),
               order="масштаб s (1; 0,5; 0,25), затем колесо (SERIES); часть варианта r = r % 4 - одно колесо, три масштаба", cases=sel)
    _dump(F._r(doc, 8), out, compact=True)
    return out


# --------------------------------------------------------------------------- feasibility
def _feas_job(args):
    c, level = args
    t0 = time.time()
    [p] = F.case_parts(c)[0]
    try:
        r = G.wheel_sector(p["geom"], level=level, upto="surface")
        r.update(ok=True)
    except Exception as e:                                   # noqa: BLE001
        r = dict(ok=False, error=f"{type(e).__name__}: {e}"[:400])
    return dict(key=c["key"], j=c["j"], wheel=f"{c['lame_src']['run']}:{c['lame_src']['key']}/{PART}", scale=float(c["core_bore_scale"]),
                level=level, t_s=round(time.time() - t0, 1), **{k: v for k, v in r.items() if k not in ("volume", "level")})


SICN_BORE_MIN = 0.3        # поверхностная сетка у отверстия: наименьший minSICN треугольников граней отверстия (оценка)


def feasibility(cases=CASES, out=FEAS, workers=4):
    """строится ли сетка у малого отверстия: геометрия и поверхностная сетка (2D, без объёмной) каждого случая на сетке base и случаев
    s в FINE_SCALES на сетке fine. Годно: без ошибки, у граней отверстия треугольники есть, их minSICN >= SICN_BORE_MIN"""
    _, cs = F.load_cases(cases)
    jobs = [(c, "base") for c in cs] + [(c, "fine") for c in cs if float(c["core_bore_scale"]) in FINE_SCALES]
    t0 = time.time()
    with ProcessPoolExecutor(workers) as ex:
        rows = list(ex.map(_feas_job, jobs))
    for r in rows:
        sc = r.get("surface") or {}
        r["meshable"] = bool(r["ok"] and sc.get("n_tri_bore") and (sc.get("minSICN_tri_bore") or 0.0) >= SICN_BORE_MIN)
    base1 = {r["wheel"]: r for r in rows if r["level"] == "base" and r["scale"] == 1.0}
    for r in rows:
        b = base1.get(r["wheel"])
        if r["level"] == "base" and b and r["ok"] and b["ok"]:
            r["nodes_2d_ratio"] = round(r["surface"]["n_nodes_2d"] / b["surface"]["n_nodes_2d"], 4)
    doc = dict(title="серия l3_lame: строится ли сетка у малого отверстия (геометрия и поверхностная сетка 2D, без объёмной)", date=DATE,
               cases=_rel(cases), cases_sha256=_sha(cases), code_sha=F.code_sha(), mesh_code_sha=F.mesh_code_sha(),
               rule=(f"годно: геометрия и поверхностная сетка без ошибки, у граней отверстия треугольники есть, их minSICN >= {SICN_BORE_MIN:g}"
                     f" (оценка); s = 0,25 - ещё и на сетке fine (сетка сходимости). Объёмная сетка локально не строилась (минуты на "
                     f"колесо): что она строится при s < 1 - не проверено до счёта на AWS. У граней нового отверстия (r < r_отв(1)) размер "
                     f"- min(h_лопатки уровня, core_bore_arc_k·r·шаг): где дуга меньше h_лопатки fine (r < h_fine/(core_bore_arc_k·шаг)), "
                     f"он от уровня не зависит, поэтому строки fine повторяют base на гранях отверстия и проверяют сетку fine только на "
                     f"остальной поверхности"),
               all_meshable=all(r["meshable"] for r in rows), wall_s=round(time.time() - t0, 1), workers=workers, rows=rows)
    _dump(doc, out)
    return doc


# --------------------------------------------------------------------------- census (производная)
def census(cases=CASES, feas=FEAS):
    """перепись серии без объёмной сетки: s = 1 - строка переписи источника (тот же вход - part_fp, та же сетка - identity), s < 1 -
    узлы s = 1 × (узлы 2D s / узлы 2D s = 1)^NODES_EXP_2D (оценка); вход сметы make_jobs_fea_mass.py"""
    _, cs = F.load_cases(cases)
    fd = json.load(open(feas, encoding="utf-8"))
    if fd["cases_sha256"] != _sha(cases):
        raise SystemExit(f"{_rel(feas)}: не по этому файлу случаев")
    if not fd["all_meshable"]:
        raise SystemExit(f"{_rel(feas)}: не у всех случаев строится поверхностная сетка - серия не собирается")
    n2d = {(r["wheel"], r["scale"]): r["surface"]["n_nodes_2d"] for r in fd["rows"] if r["level"] == "base"}
    cen_src = {}
    rows = []
    for c in cs:
        src = c["lame_src"]
        sp = SOURCES[src["run"]]
        if src["run"] not in cen_src:
            p = os.path.join(HERE, sp["census"])
            cen_src[src["run"]] = (p, json.load(open(p, encoding="utf-8")))
        p, cd = cen_src[src["run"]]
        r0 = next(x for x in cd["parts"] if x["j"] == src["j"] and x["id"] == PART)
        if r0["nodes"] != src["n_nodes"]:
            raise SystemExit(f"{src['run']}:{src['key']}/{PART}: узлы переписи {r0['nodes']} против итога 3D {src['n_nodes']}")
        s = float(c["core_bore_scale"])
        w = f"{src['run']}:{src['key']}/{PART}"
        k = 1.0 if s == 1.0 else (n2d[(w, s)] / n2d[(w, 1.0)]) ** NODES_EXP_2D
        row = dict(r0, j=c["j"], key=c["key"])
        if s != 1.0:
            row.update(nodes=int(round(r0["nodes"] * k)), elems=int(round(r0["elems"] * k)), n_bore=None, minSICN2=None,
                       t_mesh_s=round(r0["t_mesh_s"] * k, 1))
        nf = src.get("n_nodes_fine")
        if not nf:
            raise SystemExit(f"{w}: в lame_src нет узлов сетки fine источника (conv.fine.n_nodes)")
        row["nodes_fine"] = int(round(nf * k))
        row["derived"] = (f"строка переписи {_rel(p)} (j {src['j']}, {PART}); узлы fine - замер итога 3D источника (conv.fine.n_nodes)"
                          if s == 1.0 else
                          f"оценка: узлы s = 1 ({r0['nodes']}; fine {nf}) × (узлы 2D {n2d[(w, s)]} / {n2d[(w, 1.0)]})^{NODES_EXP_2D:g}")
        rows.append(row)
    now = F.mesh_code_sha()
    idn = json.load(open(IDENT, encoding="utf-8"))
    if not idn["ok"] or idn["new"]["mesh_code_sha"] != now:
        raise SystemExit(f"{_rel(IDENT)}: тождество кода сетки не подтверждено - строки s = 1 из переписи источника не перенести")
    old = idn["old"]["mesh_code_sha"]
    note = (f"перепись производная (объёмная сетка локально не строилась): s = 1 - строки переписи источника, s < 1 - узлы оценкой по "
            f"поверхностной сетке ({_rel(feas)}); сетки s < 1 не проверены до счёта на AWS; узлы сетки fine (nodes_fine, сетка "
            f"сходимости) - замер итога 3D источника при s = 1 (на 4,5-5,7 % больше, чем узлы base × fine_k замера), при s < 1 - тем же "
            f"отношением 2D")
    doc = dict(title="массовая 3D-прочность: перепись сеток серии l3_lame (производная, без объёмной сетки)", date=DATE,
               cases=os.path.basename(cases), cases_sha256=_sha(cases), code_sha=F.code_sha(), mesh_code_sha=now,
               mesh_code_basis=(f"строки s = 1 - переписи v3.3 и v3.4 (код сетки {old}, переаттестованы {now} по {_rel(IDENT)}: входы "
                                f"сетки колёс при s = 1 те же); s < 1 - текущий код {now}, узлы - оценка по 2D"),
               level="base", n_parts=len(rows), n_errors=0, parts=F._r(rows),
               derived=dict(note=note, feasibility=_rel(feas), feasibility_sha256=_sha(feas), nodes_exp_2d=NODES_EXP_2D,
                            sources=[dict(file=_rel(p), sha256=_sha(p)) for p, _ in cen_src.values()]))
    out = MJ.names(cases)["census"]
    _dump(doc, out)
    return doc


# --------------------------------------------------------------------------- identity: код до правки против текущего
DUMP_SRC = r'''
import json, os, sys, hashlib
code_dir, req_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
sys.path.insert(0, code_dir)
import numpy as np
import fea_mass as F, geom3d as G
req = json.load(open(req_path, encoding="utf-8"))


class Stop(Exception):
    pass


def h(x):
    return hashlib.sha256(json.dumps(x, sort_keys=True, ensure_ascii=False).encode()).hexdigest()


def capture(gmsh, vol, pairs, pitch, size_cb, h_min, h_max, threads=1, opt_netgen=True, curv=0):
    ents = []
    for dim in range(4):
        for _, t in gmsh.model.getEntities(dim):
            bb = gmsh.model.getBoundingBox(dim, t)
            ents.append([dim, t] + [repr(float(x)) for x in bb] + [repr(float(gmsh.model.occ.getMass(dim, t))) if dim else "0"])
    bb = gmsh.model.getBoundingBox(-1, -1)
    g = [np.linspace(bb[i], bb[i + 3], n) for i, n in zip(range(3), (23, 23, 13))]
    pts = [(x, y, z) for x in g[0] for y in g[1] for z in g[2]]
    sz = [repr(float(max(h_min, min(h_max, size_cb(x, y, z))))) for x, y, z in pts]
    raise Stop(json.dumps(dict(vol=vol, pairs=[list(p) for p in pairs], pitch=repr(float(pitch)), h_min=repr(float(h_min)),
                               h_max=repr(float(h_max)), threads=threads, opt_netgen=opt_netgen, curv=curv, n_entities=len(ents),
                               entities_sha=h(ents), n_size_points=len(sz), size_sha=h(sz), size_min=min(sz, key=float),
                               size_max=max(sz, key=float))))


ORIG = G._mesh_volume
G._mesh_volume = capture


class Rec:
    def __init__(self, path=""):
        self.path, self.calls = path, []

    def __getattr__(self, k):
        if k.startswith("__"):
            raise AttributeError(k)
        r = Rec(self.path + "." + k if self.path else k)
        r.calls = self.calls
        return r

    def __call__(self, *a, **kw):
        if self.path.endswith("setSizeCallback"):
            cb = a[0]
            a = ("cb", [repr(cb(3, 1, x, 0.01, 0.0, 0.5)) for x in (0.0, 0.003, 0.01, 0.05)])
        self.calls.append([self.path, repr(a), repr(sorted(kw.items()))])
        if self.path.endswith("mesh.generate"):
            raise Stop("generate")
        return None


out = dict(mesh_code_sha=F.mesh_code_sha(), code_sha=F.code_sha(), mesh_code_parts=F.mesh_code_parts(), parts={}, wheels={})
for cf in req["cases_files"]:
    d = json.load(open(cf, encoding="utf-8"))
    for c in d["cases"]:
        parts, pending = F.case_parts(c)
        out["parts"][f"{os.path.basename(cf)}:{c['key']}"] = dict(parts={p["id"]: p for p in parts}, pending=pending)
for cf, key, pid in req["wheels"]:
    d = json.load(open(cf, encoding="utf-8"))
    c = next(x for x in d["cases"] if x["key"] == key)
    p = next(x for x in F.case_parts(c)[0] if x["id"] == pid)
    try:
        F.build_mesh(p, "base")
        got = dict(error="сетка построена - перехват не сработал")
    except Stop as e:
        got = json.loads(str(e))
    except Exception as e:
        got = dict(error=f"{type(e).__name__}: {e}"[:300])
    out["wheels"][f"{os.path.basename(cf)}:{key}/{pid}"] = got
rec = Rec()
try:
    ORIG(rec, 7, [(11, 12), (13, 14)], 0.4488, lambda x, y, z: 0.002 + x, 0.001, 0.02, 2, True, 0)
except Stop:
    pass
out["mesh_volume_calls"] = rec.calls
json.dump(out, open(out_path, "w", encoding="utf-8"), ensure_ascii=False)
'''


def _old_tree(commit, root):
    """дерево кода commit: файлы CODE_FILES fea_mass - из git (git archive), всё остальное - ссылки на текущие файлы (цепочка
    impeller, funnel, materials.json - та же: проверка CHAIN ниже)"""
    rel = MJ.REL
    tar = subprocess.run(["git", "archive", commit] + [f"{rel}/{f}" for f in F.CODE_FILES], cwd=REPO, capture_output=True, check=True)
    subprocess.run(["tar", "-x", "-C", root], input=tar.stdout, check=True)

    def link(src_dir, dst_dir, skip):
        for n in os.listdir(src_dir):
            if n in skip or n == "__pycache__":
                continue
            d = os.path.join(dst_dir, n)
            if not os.path.exists(d):
                os.symlink(os.path.join(src_dir, n), d)
    link(REPO, root, {"routes"})
    link(os.path.join(REPO, "routes"), os.path.join(root, "routes"), {"gtu"})
    link(os.path.join(REPO, "routes", "gtu"), os.path.join(root, "routes", "gtu"), {"fea_mass"})
    link(HERE, os.path.join(root, rel), set(F.CODE_FILES))
    return os.path.join(root, rel)


def _git_diff_names(commit, paths):
    r = subprocess.run(["git", "diff", "--name-only", commit, "--"] + list(paths), cwd=REPO, capture_output=True, text=True, check=True)
    return [x for x in r.stdout.split("\n") if x]


def _defs_diff(old_dir):
    out = {}
    for f in F.CODE_FILES:
        a = F._top_defs(open(os.path.join(old_dir, f), encoding="utf-8").read())
        b = F._top_defs(open(os.path.join(HERE, f), encoding="utf-8").read())
        ch = sorted(n for n in set(a) & set(b) if a[n] != b[n])
        out[f] = dict(changed=ch, added=sorted(set(b) - set(a)), removed=sorted(set(a) - set(b)))
    return out


def identity(out=IDENT, commit=OLD_CODE, chunks=4, budget_s=270):
    """код до правки (commit) против текущего - те же детали и те же входы сетки у всего, что считалось или замерялось прежним кодом.
    Выгрузки частей (процессы параллельно) сохраняются в рабочей папке (LAME_TMP, ключ - коммит, код и файлы случаев): не уложилось
    в budget_s - процессы снимаются, готовые части остаются, повторный вызов досчитывает остальные; после итога папка удаляется"""
    t0 = time.time()
    files = [os.path.join(HERE, SOURCES["l3_v33"]["cases"]), os.path.join(HERE, SOURCES["l3_v34_choke"]["cases"]),
             os.path.join(HERE, "l3_v33_probe", "fea3d_cases_l3_v33_probe.json")]
    wheels, seen = [], set()
    for cf in files:
        for c in F.load_cases(cf)[1]:
            for p in F.case_parts(c)[0]:
                if p["kind"] == "wheel" and part_fp(p) not in seen:
                    seen.add(part_fp(p))
                    wheels.append([cf, c["key"], p["id"]])
    wheels.append([files[2], "r25_j1018", "pt2"])                 # осевая деталь замера v3.3
    chain = _git_diff_names(commit, list(MJ.CHAIN) + [MJ.REQUIREMENTS, "routes/gtu/funnel", "routes/gtu/platform", "routes/gtu/gtu_explore.py"])
    data = _git_diff_names(commit, [_rel(f) for f in files])         # файлы случаев - те же, что у прежнего кода
    series_w = [[CASES, f"{k}_{scale_tag(1.0)}", PART] for _, k in SERIES] if os.path.isfile(CASES) else []
    inputs = files + ([CASES] if series_w else [])
    key = hashlib.sha256(json.dumps([commit, F.code_sha(), F.mesh_code_sha(), DUMP_SRC] + [_sha(f) for f in inputs]).encode()).hexdigest()[:12]
    tmp = os.path.join(os.environ.get("LAME_TMP") or tempfile.gettempdir(), f"lame_ident_{key}")
    os.makedirs(tmp, exist_ok=True)
    old_dir = os.path.join(tmp, MJ.REL)
    if not os.path.isfile(os.path.join(old_dir, "fea_mass.py")):
        _old_tree(commit, tmp)
    script = os.path.join(tmp, "dump.py")
    open(script, "w", encoding="utf-8").write(DUMP_SRC)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg")
    procs, outs = [], {}
    for tag, cdir, ws in (("old", old_dir, wheels), ("new", HERE, wheels + series_w)):
        for k in range(chunks):                              # входы сетки - частями (процессы параллельно), детали - в части 0
            rq = os.path.join(tmp, f"req_{tag}{k}.json")
            json.dump(dict(cases_files=files if k == 0 else [], wheels=ws[k::chunks]), open(rq, "w", encoding="utf-8"))
            outs[(tag, k)] = os.path.join(tmp, f"out_{tag}{k}.json")
            if not os.path.isfile(outs[(tag, k)]):
                procs.append(((tag, k), subprocess.Popen([sys.executable, script, cdir, rq, outs[(tag, k)] + ".part"], env=env, cwd=tmp,
                                                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)))
    try:
        for tk, pr in procs:
            so, se = pr.communicate(timeout=max(1.0, budget_s - (time.time() - t0)))
            if pr.returncode:
                raise SystemExit(f"identity {tk}: код {pr.returncode}\n{se[-3000:]}")
            os.replace(outs[tk] + ".part", outs[tk])
    except subprocess.TimeoutExpired:
        for _, pr in procs:
            if pr.poll() is None:
                pr.kill()
        done = sum(1 for p in outs.values() if os.path.isfile(p))
        raise SystemExit(f"identity: не уложилось в {budget_s} с - готово частей {done} из {len(outs)} (сохранены в {tmp}); "
                         "повторить ту же команду - досчитает остальные")
    got = {}
    for (tag, k), path in sorted(outs.items()):
        d = json.load(open(path, encoding="utf-8"))
        if k == 0:
            got[tag] = d
        else:
            got[tag]["wheels"].update(d["wheels"])
    old, new = got["old"], got["new"]
    defs = _defs_diff(old_dir)
    shutil.rmtree(tmp, ignore_errors=True)
    # детали: geom - у всех тот же; остальное - перечень отличий
    n_parts, geom_bad, diffs = 0, [], []
    for k, o in old["parts"].items():
        nw = new["parts"][k]
        if sorted(o["parts"]) != sorted(nw["parts"]) or o["pending"] != nw["pending"]:
            geom_bad.append(dict(case=k, what="состав деталей или pending"))
            continue
        for pid, po in o["parts"].items():
            pn = nw["parts"][pid]
            n_parts += 1
            if po["geom"] != pn["geom"]:
                geom_bad.append(dict(case=k, part=pid, what="geom"))
            dk = sorted(x for x in set(po) | set(pn) if po.get(x) != pn.get(x))
            if dk:
                d = dict(case=k, part=pid, kind=po["kind"], role=po["role"], keys=dk)
                if "T_spec" in dk:
                    d["T_spec"] = dict(old=po["T_spec"], new=pn["T_spec"])
                diffs.append(d)
    wbad = [k for k in old["wheels"] if old["wheels"][k] != new["wheels"].get(k) or "error" in old["wheels"][k]]
    ser = {}
    for cf, key, pid in series_w:
        base_key = key.rsplit("_", 1)[0]
        run = next(r for r, k in SERIES if k == base_key)
        src_name = f"{SOURCES[run]['cases']}:{base_key}/{pid}"
        got, ref = new["wheels"].get(f"{os.path.basename(cf)}:{key}/{pid}"), new["wheels"].get(src_name)
        ser[key] = dict(source=src_name, same=bool(got and ref and got == ref and "error" not in got))
    mv_same = old["mesh_volume_calls"] == new["mesh_volume_calls"] and len(new["mesh_volume_calls"]) > 0
    cooled_only = all(set(d["keys"]) == {"T_spec"} and d["kind"] == "axial" and d["role"] == "turb" for d in diffs)
    ok = (not geom_bad and not wbad and mv_same and cooled_only and not chain and not data and all(x["same"] for x in ser.values())
          and defs["post3d.py"] == dict(changed=[], added=[], removed=[]))
    doc = dict(
        title="серия l3_lame: тождество кода сетки до правки и после (детали, входы сетки, вызовы Gmsh)", date=DATE, ok=ok,
        old_commit=commit, old=dict(mesh_code_sha=old["mesh_code_sha"], code_sha=old["code_sha"], mesh_code_parts=old["mesh_code_parts"]),
        new=dict(mesh_code_sha=new["mesh_code_sha"], code_sha=new["code_sha"], mesh_code_parts=new["mesh_code_parts"]),
        mesh_code_parts_changed=sorted(k for k in new["mesh_code_parts"] if new["mesh_code_parts"][k] != old["mesh_code_parts"].get(k)),
        defs_changed=defs,
        chain_changed=chain, data_changed=data,
        cases_files=[_rel(f) for f in files], cases_sha256={_rel(f): _sha(f) for f in files},
        parts=dict(n=n_parts, geom_differs=geom_bad, differ=diffs,
                   rule="geom (сетка) - тот же у всех деталей; отличия только T_spec осевых ступеней турбины - правка n_cool (parts3d, "
                        "коммит n_cool): охлаждаются только первые n_cool ступеней ГГ; сетка от T_spec не зависит"),
        wheels=dict(n=len(old["wheels"]), differ=wbad, rows={k: dict(same=k not in wbad, n_size_points=v.get("n_size_points"),
                                                                     size_min=v.get("size_min"), size_max=v.get("size_max"),
                                                                     n_entities=v.get("n_entities"))
                                                             for k, v in old["wheels"].items()},
                    rule="колёса всех случаев v3.3, v3.4 и пробы (без повторов по part_fp) и осевая pt2 замера: геометрия OCC (рамки и "
                         "меры всех тел), размер элемента в точках сетки по рамке модели, h_min, h_max, пары периодических граней - "
                         "перехват geom3d._mesh_volume до генерации; старый код против текущего"),
        series_s1=dict(rows=ser, rule="колесо серии s = 1 - те же входы сетки, что у колеса источника (текущий код)"),
        mesh_volume_calls=dict(same=mv_same, n=len(new["mesh_volume_calls"]),
                               rule="вызовы Gmsh в geom3d._mesh_volume (подставной gmsh-регистратор до generate(3)): после выноса "
                                    "_mesh_options - те же вызовы в том же порядке"),
        note=("основание переаттестации записей переписи v3.3 и v3.4 и замера v3.3 (lame_series.py attest): их узлы и время - от сетки "
              "и входа ccx, а они у этих деталей те же; поле температур осевых ступеней ГГ после правки n_cool другое - в переписи его "
              "нет, у деталей замера (r25_j1018 comp2, pt2) оно то же"),
        wall_s=round(time.time() - t0, 1))
    _dump(doc, out)
    return doc


# --------------------------------------------------------------------------- attest
def attest(ident=IDENT):
    """записи переписи v3.3, v3.4 и замера v3.3: mesh_code_sha - текущий, основание (mesh_code_basis) дописано - по итогу identity"""
    d = json.load(open(ident, encoding="utf-8"))
    now = F.mesh_code_sha()
    if not d["ok"] or d["new"]["mesh_code_sha"] != now:
        raise SystemExit(f"{_rel(ident)}: тождество не подтверждено (ok {d['ok']}) или по другому коду ({d['new']['mesh_code_sha']} против {now})")
    done = []
    for kind, path in RECORDS:
        rec = json.load(open(path, encoding="utf-8"))
        prev = rec.get("mesh_code_sha")
        if prev == now:
            done.append(dict(file=_rel(path), changed=False))
            continue
        if prev != d["old"]["mesh_code_sha"]:
            raise SystemExit(f"{_rel(path)}: mesh_code_sha {prev} не тот, что у кода {d['old_commit']} ({d['old']['mesh_code_sha']})")
        rec["mesh_code_basis"] = (rec.get("mesh_code_basis", "") + f"; переаттестация 10.12.2026 (lame_series.py attest): код сетки "
                                  f"{prev} -> {now} (коммит n_cool parts3d - поле температур осевых ступеней ГГ, масштаб отверстия "
                                  f"geom3d core_bore_scale - только при s < 1); {_rel(ident)} (sha256 {_sha(ident)[:16]}): у всех "
                                  f"{d['parts']['n']} деталей случаев v3.3, v3.4 и пробы geom тот же, входы сетки {d['wheels']['n']} "
                                  f"деталей (колёса и pt2 замера) те же, вызовы Gmsh _mesh_volume те же; отличие - только T_spec "
                                  f"{len(d['parts']['differ'])} осевых ступеней турбины (в {kind} его нет или у деталей замера оно то же)")
        rec["mesh_code_sha"] = now
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(rec, fh, ensure_ascii=False, indent=1)
        done.append(dict(file=_rel(path), changed=True, old=prev, new=now))
    return done


# --------------------------------------------------------------------------- expect, jobs
def remesh_evidence():
    """оценка шума перестроения сетки по итогам v3.3 и v3.4 (пары детали PART с той же точкой пика и другой сеткой;
    lame_check.remesh_evidence) с файлами и sha256 итогов"""
    paths = [os.path.join(HERE, SOURCES[r]["results"]) for r in ("l3_v33", "l3_v34_choke")]
    ev = LC.remesh_evidence(*(_load(p) for p in paths), part=PART, names=("l3_v33", "l3_v34_choke"))
    ev.update(results=[_rel(p) for p in paths], results_sha256=[_sha(p) for p in paths])
    return ev


def expect(cases=CASES, out=EXPECT, noise_n=LC.NOISE_N):
    doc = LC.expect(_load(cases), calib=json.load(open(L1_CALIB, encoding="utf-8")), noise_n=noise_n, evidence=remesh_evidence())
    doc.update(cases=_rel(cases), cases_sha256=_sha(cases), calib=_rel(L1_CALIB), calib_sha256=_sha(L1_CALIB), date=DATE)
    _dump(doc, out)
    return doc


AFTER = dict(
    physics=("вердикт физики (сетка fine, допуск колеса): подтверждена - в полосе: доля Ламе сетки fine у каждого колеса в 1 ± 0,5 и "
             "|dev_fine| в допуске, а не «Ламе точно»; у односторонних цельных колёс с пиком на задней грани l3_gate (b) закрыт серией; "
             "для колёс вне серии формула Ламе ошибается до 0,5·(L − 1) = 2,9-4,4 % (L 1,058-1,089) - больше TOL; поправка base - "
             "factor_measured base, не формула; смягчение c -> a (общий k_hub у цельных колёс) - только если доля fine каждого колеса "
             "в 1 ± TOL/(L_max − 1) (physics.soften_c_to_a ok; ошибка формулы <= TOL), иначе вариант c остаётся; отвергнута - формулу "
             "Ламе заменить замеренным множителем base, вариант c остаётся; сводный - с решаемостью колёс, записанной до счёта "
             "(decidable; круг 7): отказ решаемого колеса - сильное; отказывают только нерешаемые колёса у края своей полосы "
             "Ричардсона (не дальше MT_NOISE), а решаемые подтверждены - не решено (так бывает при верной Ламе с k у K_MAX и шумом "
             "перестроения сетки, noise_expected rich_own_nodes_p1 «не решено: отказ нерешаемых у края»); только нерешаемые у края, а "
             "решаемые не подтверждены - отвергнута слабое (physics.rejection weak: вывод о физике после третьей сетки при s = 1, "
             "калибровка - по factor_measured base); не решено - разбор (why колеса; excluded - справочно), "
             "вариант c остаётся; у колёс a_priori_undecided «не решено» ожидаемо при сценариях a_priori_undecided_scenarios (Ламе верна, "
             "но остаточная ошибка fine при s = 1 велика, или «не влияет» в полосе Ричардсона - сила проверки, не ложное подтверждение); "
             "с шумом перестроения сетки - доли noise_expected. Двусторонние цельные колёса (l3_v33:r04_j3/comp1) серией не проверены - "
             "их поправка остаётся оценкой"),
    calibration=("калибровка (всегда сетка base, при любом вердикте физики): k_hub_check с factor_measured base - k_yr = k_yr_raw / "
                 "factor_measured; колесо серии выше общего k_hub - калибровку пересобрать с factor_measured base, при «отвергнута» - "
                 "пересобрать и при неизменном k_hub (c_th, классы); вариант c (в силе): множитель base < 1 или k_yr выше k_hub_l3raw "
                 "у цельного колеса - «вариант c не консервативен — пересобрать l3raw_solid» (calibration.k_hub_check.l3raw_check). "
                 "«Ламе верна, а |dev_base| > TOL» - «Ламе верна; base недооценивает (переоценивает) отверстие — в калибровку "
                 "factor_measured base»"),
    note="поле action итога проверки - то же по сводному вердикту физики и k_hub_check (physics.action, calibration.action); check "
         "--expect --strict отказывает, если правило не то, что записано до счёта (sha256 lame_check.py, константы, пределы колёс)")
NOT_CALIB = ("итоги серии (fea3d_results_l3_lame.json.gz) - не вход калибровки L1: calib_l1_from_3d запускать без glob "
             "routes/gtu/fea_mass/**/fea3d_results_*.json.gz (по умолчанию или явными файлами l3_v3*/) - иначе случаи s < 1 с меньшим "
             "отверстием попадут в калибровку, а копии s = 1 не отсеются как повторы (input_fp включает code_sha)")


def runner_upper(plan, n_jobs, retries):
    """верхняя граница сметы по-раннерному: цена новой попытки из строк [бюджет] runner.py plan × (1 + retries) × задач. Новая
    попытка у раннера (runner.py budget_check, _worst, allot_min) - по самому дорогому допустимому типу: (MaxPrice типа + диск + IPv4)
    × (сторож типа + grace_min)/60 + передача"""
    per = [float(x) for ln in (plan or {}).get("lines") or [] if ln.startswith("[бюджет]")
           for x in re.findall(r"новая ([0-9]+(?:\.[0-9]+)?)", ln)]
    if not per:
        return None
    return dict(usd=round(n_jobs * (1 + retries) * max(per), 2), per_attempt_usd=max(per), attempts=n_jobs * (1 + retries),
                rule="задач × (1 + повторов) × цена новой попытки runner.py plan (по самому дорогому допустимому типу: (MaxPrice типа + "
                     "диск + IPv4) × (сторож типа + grace_min)/60 + передача) - как бюджет раннера")


def jobs_doc(cases=CASES):
    """файл задач серии без записи и без runner.py plan (сверка с записанным - test_lame_series)"""
    nm = MJ.names(cases)
    nm["calib"] = CALIB_FROM
    out = nm["out"]
    doc = MJ.build(cases, SHARDS, out, CONV_EVERY, MJ.LEVEL, nm, static_only=True, retries=RETRIES)
    e = doc["estimate"]
    if e["machines"] > MACHINES_MAX or e["usd_upper_bound"] >= BUDGET_MAX_USD:
        raise SystemExit(f"смета вне рамки серии: машин {e['machines']} (<= {MACHINES_MAX}), верхняя граница {e['usd_upper_bound']} долл. "
                         f"(< {BUDGET_MAX_USD:g})")
    idn = json.load(open(IDENT, encoding="utf-8"))
    fz = json.load(open(FEAS, encoding="utf-8"))
    ex = json.load(open(EXPECT, encoding="utf-8"))
    res = f"{nm['results']}/fea3d_results{nm['sfx']}.json.gz"
    chk = f"{nm['results']}/lame_check{nm['sfx']}.json"
    doc["_comment"] = ("Серия l3_lame: 3D-проверка поправки Ламе ложного отверстия цельных колёс компрессора (вариант (b) l3_gate калибровки "
                       f"L1 v3.5): {len(SERIES)} колеса × s {', '.join(f'{s:g}' for s in SCALES)} (отверстие × s), только статика, сетка "
                       "сходимости fine у каждого случая; часть r % 4 - одно колесо. Раннер берёт только defaults и jobs. AWS не вызывался; "
                       "runner.py plan - без AWS. Числа сметы - оценка. Сгенерировано lame_series.py jobs (make_jobs_fea_mass.build); "
                       "правки - в них. НЕ ЗАПУСКАЛОСЬ.")
    doc["merge"]["commands"].append(f"python3 {MJ.REL}/lame_check.py check --results {res} --cases {_rel(cases)} "
                                    f"--calib {_rel(L1_CALIB)} --expect {_rel(EXPECT)} --strict --out {chk}")
    nz = ex["noise"]
    doc["lame_check"] = dict(rule=LC.RULE, rule_physics=LC.RULE_PHYSICS, rule_calibration=LC.RULE_CALIB, scope=LC.SCOPE,
                             questions=dict(physics=LC.Q_PHYS, calibration=LC.Q_CAL), tol=LC.TOL,
                             tol_wheel=("TOL + |mesh_term| + |ball_fine|, |mesh_term| <= |conv(1) источника| + MT_NOISE (больше - не "
                                        "решено); за допуском на стороне conv(1) - полоса Ричардсона (K_MAX − 1)·|conv(1)| (не решено); "
                                        "ball_fine, mesh_term_cap, rich_guard, range, reject_beyond, confirm_share колёс - lame_expect "
                                        "wheels[].tol_wheel; отвергнута не дальше MT_NOISE за полосой на стороне conv(1) - у края "
                                        "(reject_near_guard): у нерешаемого колеса при подтверждении решаемых - сводный не решено, "
                                        "иначе слабое; у решаемого - сильное (aggregate_rule, круг 7)"),
                             mesh_term_cap_rule=LC.MT_CAP_RULE, rich_guard_rule=LC.RICH_GUARD_RULE, share_band=LC.SHARE_BAND,
                             conv_phys=LC.CONV_PHYS, fine_rav_k=LC.FINE_RAV_K,
                             conv_lim=LC.CONV_LIM, repro_tol=LC.REPRO_TOL, conv_repro_tol=LC.CONV_REPRO_TOL,
                             noise_sigma=LC.NOISE_SIGMA, mt_noise=LC._r(LC.MT_NOISE), k_max=LC._r(LC.K_MAX),
                             richardson_k=ex["richardson_k"], scenarios=list(ex["scenarios"]),
                             aggregate_wheels=ex["aggregate_wheels"], aggregate_expected=ex["aggregate_expected"],
                             noise_expected=dict(sigma=nz["sigma"], sigmas=nz["sigmas"], n=nz["n"], seed=nz["seed"], aggregate=nz["aggregate"],
                                                 evidence=dict(sigma_base=nz["evidence"]["sigma_base"], sigma_fine=nz["evidence"]["sigma_fine"],
                                                               sigma_all=nz["evidence"]["sigma_all"]) if nz.get("evidence") else None),
                             soften_expected=ex["soften_expected"], calibration_expected=ex["calibration_expected"],
                             a_priori_undecided=ex["a_priori_undecided"], aggregate_rule=LC.AGG_RULE,
                             decidable={w["wheel"]: w["decidable"] for w in ex["wheels"] if not w["excluded_expected"]},
                             a_priori_undecided_scenarios={w["wheel"]: w["undecided_lame_true"] + w["no_effect_not_rejected"]
                                                           for w in ex["wheels"] if w["a_priori"] and not w["excluded_expected"]},
                             lame_check_sha256=LC.code_sha(), expect=_rel(EXPECT), expect_sha256=_sha(EXPECT),
                             pinned=ex["pinned"], command=doc["merge"]["commands"][-1], decided=DECIDED, after=AFTER,
                             not_calib_input=NOT_CALIB)
    doc["gates"]["identity"] = dict(ok=bool(idn["ok"]), file=_rel(IDENT), sha256=_sha(IDENT),
                                    check="код сетки до правки и после: детали, входы сетки, вызовы Gmsh те же (lame_series.py identity)")
    doc["gates"]["feasibility"] = dict(ok=bool(fz["all_meshable"]), file=_rel(FEAS), sha256=_sha(FEAS), check=fz["rule"])
    return doc


def jobs(cases=CASES, plan=True):
    doc = jobs_doc(cases)
    out = MJ.names(cases)["out"]
    MJ.write(doc, out, plan=plan)
    if plan:
        up = runner_upper(doc.get("plan_check"), len(doc["jobs"]), RETRIES)
        if up is None or up["usd"] >= BUDGET_MAX_USD:
            raise SystemExit(f"верхняя граница по-раннерному {up} - не меньше {BUDGET_MAX_USD:g} долл. или не найдена в выводе plan")
        doc["estimate"]["usd_upper_bound_runner"] = up
        doc["gates"]["budget"] = dict(ok=True, check=f"верхняя граница по-раннерному {up['usd']} долл. < {BUDGET_MAX_USD:g} (задание серии); "
                                                     f"usd_upper_bound make_jobs ({doc['estimate']['usd_upper_bound']}) - по цене окна "
                                                     "c7a без запасного m7a, MaxPrice и передачи - ниже раннерной")
        with open(out, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
    return doc


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=("prepare", "feasibility", "census", "identity", "attest", "expect", "jobs", "all"))
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--no-plan", action="store_true")
    a = ap.parse_args(argv)
    steps = ("prepare", "feasibility", "identity", "attest", "census", "expect", "jobs") if a.cmd == "all" else (a.cmd,)
    for st in steps:
        t0 = time.time()
        if st == "prepare":
            r = _rel(prepare())
        elif st == "feasibility":
            d = feasibility(workers=a.workers)
            r = f"все строятся: {d['all_meshable']}, {len(d['rows'])} строк, {d['wall_s']} с"
        elif st == "census":
            d = census()
            r = f"{d['n_parts']} деталей, узлы " + ", ".join(f"{p['key']} {p['nodes']}" for p in d["parts"])
        elif st == "identity":
            d = identity()
            r = (f"ok {d['ok']}: деталей {d['parts']['n']} (geom иной {len(d['parts']['geom_differs'])}, отличий {len(d['parts']['differ'])}), "
                 f"входов сетки {d['wheels']['n']} (иных {len(d['wheels']['differ'])}), _mesh_volume {d['mesh_volume_calls']['same']}, "
                 f"сетка {d['old']['mesh_code_sha']} -> {d['new']['mesh_code_sha']}")
        elif st == "attest":
            r = json.dumps(attest(), ensure_ascii=False)
        elif st == "expect":
            d = expect()
            r = "; ".join(f"{w['wheel']} L(1) {w['lame_s1']}" for w in d["wheels"])
        else:
            d = jobs(plan=not a.no_plan)
            e, pc = d["estimate"], d.get("plan_check") or {}
            r = (f"задач {len(d['jobs'])}, сторож {d['time_model']['max_min']} мин, смета {e['usd_expected']} / {e['usd_upper_bound']} долл. "
                 f"(по-раннерному {(e.get('usd_upper_bound_runner') or {}).get('usd')}), повторов {e['retries']}, plan код {pc.get('exit_code')}")
        print(f"[{st}] {r} ({time.time() - t0:.0f} с)", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
