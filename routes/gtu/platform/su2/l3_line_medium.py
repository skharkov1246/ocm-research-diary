#!/usr/bin/env python3
"""Линия частоты колеса уровня 3 на сетке medium: та же постановка, что у l3_line.py (блок l3_setup вердикта SU2 v3:
c06, потолок 15 000, разгон slow_n2 с нуля у каждой точки), та же запись точки (l3_point.json: критерии v3.2, рядом
v3.3), меняется только уровень сетки — тетраэдры impeller.py medium + призматический слой grid_medium.refine_layer
слоя постановки (6,03 мкм x 1,1207 x 24, та же толщина 0,72 мм; ровно слой сетки medium прогона 8bd7,
grid_medium.mesh_params). l3_line.py не меняется (его sha256 закреплены в заданиях пробы и полного L3): сетка строится
здесь, точка — l3_line.cmd_point под grid_medium.level_patch (уровень уходит в run_case.mesh_paths и в sweep_ramp ->
шаги SU2), пакет — l3_line.cmd_pack, подпроцессы которого — этот файл.

  python3 l3_line_medium.py mesh  --cases C --stage S --setup V --out DIR [--work W]
  python3 l3_line_medium.py point --cases C --stage S --setup V --pfrac 1.1 --mesh-dir DIR --np 30 --time-limit T --work W --out O
  python3 l3_line_medium.py pack  --cases C --cases-sha H --setup V --setup-sha H --stage S --pfracs 1.00,1.12 --np 30 \\
                                  --time-limit T --job-max-min M --work W --out O [--su2-src /opt/SU2-src]
  python3 l3_line_medium.py merge --in DIR [DIR ...] --cases C --setup V [--expect S1,S2] --out FILE
  python3 l3_line_medium.py merge --in runs/<run_id> --jobs JOBS.json --out FILE   # постановка и задания — из снимка задания

Коды pack — как у l3_line.py: 4 — sha256 заданий или постановки не тот, 3 — сетка не построена, 2 — нет l3_point.json у
части точек, 0 — все точки записаны. merge сводит пакеты одного колеса с разных машин: одна сетка (md5 и NPOIN — сетка
строится в один поток и должна совпасть побитно), уровень medium, sha256 постановки и заданий, точки не повторяются,
у пакета записаны все его точки и коды точек нулевые, у точек есть запись v3.2 и расход; итог задачи (_DONE.json папки
задачи) — код 0 и фаза done, а если рядом итог прогона раннера (summary.json) — попытка в _DONE.json та же, что последняя
попытка прогона, и статус ok (collect без --attempt кладёт в папку задачи первую попытку поверх последней);
папки _lost (неполные попытки, которые раннер отложил после прерывания спота) пропускаются. С --jobs (файл задач):
sha256 постановки и заданий сверяются с закреплёнными в задании (input.code_sha256), а не с файлами на момент merge, и
читаются из снимка (git show <source_commit>), если файл с тех пор менялся; ожидаемые колёса, пакеты и точки — из задания
(нет точки или пакета — проблема), _DONE.json обязателен;
линия — l3_line.line_summary по v3.2 и рядом по v3.3; недосчитанные точки (остановлены сроком или established раньше
потолка) помечаются в unfinished. Дальше — su2_reline.py --medium (решение только при passed). Числа — оценка модели
(RANS одного канала, первый порядок, без зазора).
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import grid_medium as GM  # noqa: E402  (до l3_line: при «mesh» он ставит потоки BLAS = 1 — сетка в один поток)
import l3_line as L3  # noqa: E402

if L3.GEOM not in sys.path:
    sys.path.insert(0, L3.GEOM)
LEVEL = "medium"
LEVELS = ("coarse", "medium")


# ----------------------------------------------------------------------------------------------- сетка
def layer(setup_mesh: dict, level: str = LEVEL) -> dict:
    """Призматический слой уровня: coarse — слой постановки (h1_m, growth, layers); medium — grid_medium.refine_layer слоя
    постановки с r = среднему геометрическому сгущения тетраэдров impeller.py (grid_medium.tet_size_ratio)."""
    if level not in LEVELS:
        raise SystemExit(f"уровень {level!r}: есть {LEVELS}")
    base = {"h1": float(setup_mesh["h1_m"]), "growth": float(setup_mesh["growth"]), "layers": int(setup_mesh["layers"])}
    if level == "coarse":
        return base
    rt = GM.tet_size_ratio(level)
    ref = GM.refine_layer(base["h1"], base["growth"], base["layers"], rt["mean"])
    return {"h1": ref["h1"], "growth": ref["growth"], "layers": ref["layers"], "r_layer": ref["r_layer"], "r_tet_size": rt}


def mesh_build(setup_mesh: dict, level: str = LEVEL) -> dict:
    lay = layer(setup_mesh, level)
    thick = lay["h1"] * (lay["growth"] ** lay["layers"] - 1) / (lay["growth"] - 1)
    return dict(L3.mesh_build({"kind": setup_mesh.get("kind", "bl"), "h1_m": lay["h1"], "growth": lay["growth"],
                               "layers": lay["layers"], "walls": setup_mesh.get("walls", "blade,hub")}),
                level=level, impeller_level=level, thickness_m=thick,
                **({k: lay[k] for k in ("r_layer", "r_tet_size")} if level != "coarse" else {}))


def impeller_argv(st: dict, out_dir: str, level: str = LEVEL) -> list:
    """l3_line.impeller_argv (зазор 0, один поток, без STEP, угол атаки из заданий) с уровнем level."""
    return GM.relevel_argv(L3.impeller_argv(st, out_dir), level)


def bl_argv(tet_dir: str, out_dir: str, setup_mesh: dict, level: str = LEVEL) -> list:
    """l3_line.bl_argv с уровнем level: основа — тетраэдры уровня (passage_custom_<level>.su2), слой — layer(level)."""
    lay = layer(setup_mesh, level)
    m = dict(setup_mesh, h1_m=lay["h1"], growth=lay["growth"], layers=lay["layers"])
    argv = GM.relevel_argv(L3.bl_argv(tet_dir, out_dir, m), level)
    for key, name in (("--base", f"passage_custom_{level}.su2"), ("--base-json", f"impeller_custom_{level}.json")):
        argv[argv.index(key) + 1] = os.path.join(tet_dir, name)
    return argv


def cmd_mesh(a) -> int:
    """Сетка колеса уровня a.level: тетраэдры impeller.py -> слой bl_build.py; mesh_info.json как у l3_line.cmd_mesh плюс
    уровень, узлы стенки и y+ первого слоя (bl_report)."""
    import run_case as RC  # noqa: E402
    st = L3.load_stage(a.cases, a.stage)
    setup = L3.load_setup(a.setup)
    lv = a.level
    work = a.work or os.path.join(a.out, "_tet")
    tet = os.path.join(work, "tet")
    os.makedirs(tet, exist_ok=True)
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()
    r = subprocess.run(impeller_argv(st, tet, lv), capture_output=True, text=True)
    open(os.path.join(a.out, "impeller.log"), "w", encoding="utf-8").write(r.stdout + r.stderr)
    tet_su2, tet_js = RC.mesh_paths("custom", lv, tet)
    if r.returncode or not os.path.isfile(tet_su2):
        print(f"impeller.py: код {r.returncode}, сетки нет (impeller.log)", file=sys.stderr)
        return 3
    t_tet = time.time() - t0
    tet_nodes = RC.read_mesh_header(tet_su2).get("NPOIN")
    t1 = time.time()
    r = subprocess.run(bl_argv(tet, a.out, setup["mesh"], lv), capture_output=True, text=True)
    open(os.path.join(a.out, "bl_build.log"), "w", encoding="utf-8").write(r.stdout + r.stderr)
    su2, js = RC.mesh_paths("custom", lv, a.out)
    if r.returncode or not (os.path.isfile(su2) and os.path.isfile(js)):
        print(f"bl_build.py: код {r.returncode}, нет {su2} или {js} (bl_build.log)", file=sys.stderr)
        return 3
    h = hashlib.md5()
    with open(su2, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    hdr = RC.read_mesh_header(su2)
    rp = os.path.join(a.out, f"bl_report_custom_{lv}.json")
    blr = (json.load(open(rp, encoding="utf-8")) if os.path.isfile(rp) else {}).get("bl") or {}
    d1 = (json.load(open(tet_js, encoding="utf-8")) or {}).get("d1") or {}
    info = {"stage": a.stage, "variant": st["variant"], "mesh": f"bl_{lv}", "level": lv,
            "build": mesh_build(setup["mesh"], lv), "file": os.path.basename(su2), "md5": h.hexdigest(),
            "bytes": os.path.getsize(su2), "NPOIN": hdr.get("NPOIN"), "NELEM": hdr.get("NELEM"),
            "markers": hdr.get("markers"), "tet_nodes": tet_nodes, "wall_nodes": blr.get("wall_nodes"),
            "first_layer_median_yplus": (blr.get("y_plus") or {}).get("first_layer_median_yplus"),
            "bl_over_tet": (hdr.get("NPOIN") / tet_nodes) if tet_nodes else None,
            "seconds": round(time.time() - t0, 1), "seconds_tet": round(t_tet, 1),
            "seconds_bl": round(time.time() - t1, 1), "threads": 1,
            "d1": {k: d1.get(k) for k in ("m", "m_side", "PR", "rpm", "D2", "U2", "b2", "Z", "double_sided", "gap")},
            "impeller_argv": impeller_argv(st, "<tet>", lv)[2:]}
    with open(os.path.join(a.out, "mesh_info.json"), "w", encoding="utf-8") as f:
        json.dump(info, f, ensure_ascii=False, indent=1)
    if not a.keep_tet:
        shutil.rmtree(work, ignore_errors=True)
    print(f"[mesh] {a.stage} {lv}: тетраэдров {tet_nodes} узлов -> bl {info['NPOIN']}; md5 {info['md5']}; "
          f"{info['seconds']} с", flush=True)
    return 0


# ----------------------------------------------------------------------------------------------- точка и пакет
def cmd_point(a) -> int:
    """l3_line.cmd_point под grid_medium.level_patch(a.level): та же стратегия, шаблон, останов и запись точки; в запись
    добавлены уровень сетки, её узлы и md5 (из mesh_info.json папки сетки)."""
    with GM.level_patch(a.level):
        rc = L3.cmd_point(a)
    p = os.path.join(a.out, "l3_point.json")
    if os.path.isfile(p):
        rec = json.load(open(p, encoding="utf-8"))
        mi_p = os.path.join(a.mesh_dir, "mesh_info.json")
        mi = json.load(open(mi_p, encoding="utf-8")) if os.path.isfile(mi_p) else {}
        rec.update(mesh_level=a.level, mesh_nodes=mi.get("NPOIN"), mesh_md5=mi.get("md5"))
        with open(p, "w", encoding="utf-8") as f:
            json.dump(rec, f, ensure_ascii=False, indent=1)
    return rc


def cmd_pack(a) -> int:
    """l3_line.cmd_pack без изменений (sha256 заданий и постановки, сетка, точки параллельно, сводка, проба), но его
    подпроцессы mesh и point — этого файла (уровень medium): cmd_pack берёт путь подпроцессов из l3_line.__file__ — на
    время вызова он указывает сюда."""
    orig = L3.__file__
    L3.__file__ = os.path.abspath(__file__)
    try:
        return L3.cmd_pack(a)
    finally:
        L3.__file__ = orig


# ----------------------------------------------------------------------------------------------- сводка
def unfinished_points(points: list, iter_cap: int | None) -> dict:
    """{метка: почему} недосчитанных точек: остановлена сроком (stopped_by_time) или established при итерациях меньше
    потолка без останова по потолку (раньше потолка останавливает только успех). Это не проблема merge — точка честно
    записана, но su2_reline.py --medium её не оценивает (состояние unfinished)."""
    out = {}
    for x in points:
        it = x.get("iters_total")
        if x.get("stopped_by_time") is True:
            out[x.get("label")] = "stopped_by_time"
        elif (iter_cap and isinstance(it, (int, float)) and it < iter_cap and x.get("verdict_v32") == "established"
              and not x.get("iter_cap_hit")):
            out[x.get("label")] = f"established при {int(it)} итерациях < потолка {iter_cap}"
    return out


def _fin(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def pack_problems(stage: str, p: dict) -> list:
    """Проблемы одного пакета: ошибка пакета, записано меньше точек, чем задано, ненулевой код точки; итог задачи
    (_DONE.json) — не код 0 / не фаза done, нет его (если обязателен), попытка не последняя попытка прогона, статус задачи
    в итоге прогона не ok."""
    out, d = [], p.get("dir")
    if p.get("error"):
        out.append(f"{stage}: пакет {d}: {p['error']}")
    pf = p.get("pfracs") or []
    if p.get("points_written") is not None and pf and p["points_written"] < len(pf):
        out.append(f"{stage}: пакет {d}: записано точек {p['points_written']} из {len(pf)}")
    bad = {k: v for k, v in (p.get("exits") or {}).items() if v != 0}
    if bad:
        out.append(f"{stage}: пакет {d}: ненулевые коды точек {bad}")
    dn = p.get("done")
    if dn is None:
        if p.get("require_done"):
            out.append(f"{stage}: пакет {d}: нет _DONE.json задачи {p.get('job')}")
    else:
        if dn.get("exit_code") != 0 or dn.get("phase") != "done":
            out.append(f"{stage}: задача {p.get('job')}: код {dn.get('exit_code')}, фаза {dn.get('phase')} (_DONE.json)")
        if p.get("run_attempts") is not None and dn.get("attempt") != p["run_attempts"]:
            out.append(f"{stage}: задача {p.get('job')}: в папке итог попытки {dn.get('attempt')}, а последняя попытка "
                       f"прогона — {p['run_attempts']} (collect без --attempt положил первую попытку поверх последней?)")
    if p.get("run_status") is not None and p["run_status"] != "ok":
        out.append(f"{stage}: задача {p.get('job')}: статус в итоге прогона {p['run_status']!r}")
    return out


def merge_stage(stage: str, packs: list, points: list, st: dict | None, bias, setup_sha: str | None,
                cases_sha: str | None, level: str = LEVEL, iter_cap: int | None = None,
                expected_labels: list | None = None) -> tuple:
    """Колесо по всем его пакетам: проблемы (сетки разные, не тот уровень у пакета или у точки, sha256 не те, точка
    дважды, пакет — pack_problems, точка без записи v3.2 или расхода, нет ожидаемой точки или лишняя), недосчитанные точки
    (unfinished_points — пометка, не проблема) и линия v3.2 / v3.3 (l3_line.line_summary по всем точкам)."""
    problems = []
    md5 = sorted({str(p.get("mesh_md5")) for p in packs})
    nodes = sorted({p.get("mesh_nodes") for p in packs}, key=str)
    if len(md5) != 1 or len(nodes) != 1:
        problems.append(f"{stage}: сетки пакетов разные (md5 {md5}, узлов {nodes})")
    if any(p.get("mesh_level") != level for p in packs) or any(x.get("mesh_level") != level for x in points):
        problems.append(f"{stage}: уровень сетки не {level}")
    for p in packs:
        problems += pack_problems(stage, p)
        for what, have, want in (("постановки", p.get("setup_sha256"), setup_sha), ("заданий", p.get("cases_sha256"), cases_sha)):
            if want and have != want:
                problems.append(f"{stage}: sha256 {what} пакета {p['dir']} {str(have)[:12]} != {want[:12]}")
    labels = [x.get("label") for x in points]
    dup = sorted({x for x in labels if labels.count(x) > 1})
    if dup:
        problems.append(f"{stage}: точки повторяются {dup}")
    bad = [x.get("label") for x in points if x.get("verdict_v32") in (None, "error") or not _fin(x.get("m_wheel"))]
    if bad:
        problems.append(f"{stage}: точки без записи v3.2 или расхода {bad}")
    if expected_labels is not None:
        miss, extra = sorted(set(expected_labels) - set(labels)), sorted(set(labels) - set(expected_labels))
        if miss:
            problems.append(f"{stage}: нет точек {miss}")
        if extra:
            problems.append(f"{stage}: точки вне задания {extra}")
    line = L3.line_summary(points, st, bias)
    line33 = L3.line_summary(points, st, bias, version=L3.CRITERIA_ALONGSIDE)
    keys = ("label", "pfrac", "p_out_Pa", "m_in_passage", "m_wheel", "m_frac_1d", "pr_tt", "eta_tt", "imbalance_mean",
            "iters_total", "seconds_total", "stopped_by_time", "iter_cap_hit", "criteria_version", "verdict_v32",
            "verdict_v33", "residual_branch_v33", "mesh_level", "mesh_nodes")
    return problems, {"packs": packs, "mesh_md5": md5[0] if len(md5) == 1 else None,
                      "mesh_nodes": nodes[0] if len(nodes) == 1 else None, "line": line, "line_v33": line33,
                      "unfinished": unfinished_points(points, iter_cap),
                      "points": [{k: x.get(k) for k in keys} for x in sorted(points, key=lambda r: r["pfrac"])]}


def pinned_file(rel: str, sha: str, commit: str, tmp: str) -> tuple:
    """(путь к файлу с содержимым снимка, проблема): файл ветки, если его sha256 — закреплённый, иначе git show
    <commit>:<rel> во временную папку (sha256 сверяется)."""
    cur = os.path.join(REPO, rel)
    if os.path.isfile(cur) and L3.sha256(cur) == sha:
        return cur, None
    r = subprocess.run(["git", "-C", REPO, "show", f"{commit}:{rel}"], capture_output=True)
    if r.returncode:
        return None, f"{rel}: файла снимка {commit[:12]} нет ({r.stderr.decode(errors='replace').strip()[:200]})"
    if hashlib.sha256(r.stdout).hexdigest() != sha:
        return None, f"{rel}: sha256 файла в снимке {commit[:12]} не закреплённый"
    path = os.path.join(tmp, os.path.basename(rel))
    with open(path, "wb") as f:
        f.write(r.stdout)
    return path, None


def _done(job_dir: str) -> dict | None:
    p = os.path.join(job_dir, "_DONE.json")
    if not os.path.isfile(p):
        return None
    try:
        d = json.load(open(p, encoding="utf-8"))
    except ValueError:
        return {"phase": "unparseable", "exit_code": -1, "attempt": None}
    return {k: d.get(k) for k in ("attempt", "phase", "exit_code")}


def _run_results(d: str) -> dict:
    p = os.path.join(d, "summary.json")
    try:
        return (json.load(open(p, encoding="utf-8")).get("results") or {}) if os.path.isfile(p) else {}
    except ValueError:
        return {}


def cmd_merge(a) -> int:
    stages, problems, lost = {}, [], []
    jobs = json.load(open(a.jobs, encoding="utf-8")) if a.jobs else None
    tmp = tempfile.mkdtemp(prefix="l3_medium_merge_")
    setup_p, cases_p, src = a.setup, a.cases, {}
    exp_labels, exp_packs = None, None
    if jobs:
        inp = jobs["input"]
        pins, commit = inp["code_sha256"], inp["source_commit"]
        setup_sha, cases_sha = pins[inp["setup"]], pins[inp["cases"]]
        setup_p, pr1 = pinned_file(inp["setup"], setup_sha, commit, tmp)
        cases_p, pr2 = pinned_file(inp["cases"], cases_sha, commit, tmp)
        problems += [x for x in (pr1, pr2) if x]
        src = {"jobs": os.path.relpath(a.jobs, os.getcwd()), "source_commit": commit,
               "setup_from": None if setup_p is None else ("ветка" if setup_p.startswith(REPO) else f"git show {commit[:12]}"),
               "cases_from": None if cases_p is None else ("ветка" if cases_p.startswith(REPO) else f"git show {commit[:12]}")}
        exp_labels, exp_packs = {}, set()
        for x in inp["points"]:
            exp_labels.setdefault(x["stage"], []).append(x["label"])
            exp_packs.add((x["job"], x["out_dir"]))
    else:
        setup_sha = L3.sha256(a.setup) if a.setup else None
        cases_sha = L3.sha256(a.cases) if a.cases else None
    bias = L3._bias_pp(setup_p) if setup_p else None
    cap = int(L3.load_setup(setup_p)["iter_cap"]) if setup_p else None
    seen_packs = set()
    for d in a.inputs:
        results = _run_results(d)
        for ps in sorted(glob.glob(os.path.join(d, "**", "l3_pack_summary.json"), recursive=True)):
            if "_lost" in os.path.normpath(ps).split(os.sep):      # runner.py: runs/<run_id>/_lost/a<N>/<задача>
                lost.append(os.path.relpath(os.path.dirname(ps), os.getcwd()))
                continue
            pk = json.load(open(ps, encoding="utf-8"))
            mi = pk.get("mesh_info") or {}
            pack_dir = os.path.dirname(ps)
            job_dir = os.path.dirname(pack_dir)
            job, out_dir = os.path.basename(job_dir), os.path.basename(pack_dir)
            pts = [json.load(open(p, encoding="utf-8"))
                   for p in sorted(glob.glob(os.path.join(pack_dir, "p*", "l3_point.json")))]
            s = stages.setdefault(pk.get("stage"), {"packs": [], "points": []})
            res = results.get(job) or {}
            s["packs"].append({"dir": os.path.relpath(pack_dir, os.getcwd()), "job": job, "pfracs": pk.get("pfracs"),
                               "np": pk.get("np"), "mesh_md5": mi.get("md5"), "mesh_nodes": mi.get("NPOIN"),
                               "mesh_level": mi.get("level"), "mesh_seconds": mi.get("seconds"),
                               "setup_sha256": pk.get("setup_sha256"), "cases_sha256": pk.get("cases_sha256"),
                               "exits": pk.get("exits"), "error": pk.get("error"), "t_total_s": pk.get("t_total_s"),
                               "points_written": len(pts), "done": _done(job_dir), "require_done": jobs is not None,
                               "run_attempts": res.get("attempts"), "run_status": res.get("status")})
            s["points"] += pts
            seen_packs.add((job, out_dir))
            if exp_packs is not None and (job, out_dir) not in exp_packs:
                problems.append(f"{pk.get('stage')}: пакет {job}/{out_dir} вне задания")
    if exp_packs is not None:
        problems += [f"нет пакета {j}/{o} (задача не собрана или папка не там)" for j, o in sorted(exp_packs - seen_packs)]
    wheels = {}
    for stage, s in sorted(stages.items(), key=lambda kv: str(kv[0])):
        st = L3.load_stage(cases_p, stage) if cases_p and stage else None
        pr, wheels[stage] = merge_stage(stage, s["packs"], s["points"], st, bias, setup_sha, cases_sha, iter_cap=cap,
                                        expected_labels=(exp_labels or {}).get(stage) if exp_labels is not None else None)
        problems += pr
    shutil.rmtree(tmp, ignore_errors=True)

    def rel_of(path, key):              # с --jobs — путь из задания (содержимое — снимка, см. pinned), иначе — аргумент
        if jobs:
            return jobs["input"][key]
        return os.path.relpath(path, os.getcwd()) if path else None
    expected = [x for x in (a.expect or "").split(",") if x] or sorted(exp_labels or {})
    missing = [x for x in expected if x not in wheels]
    doc = {"about": ("Линии частоты L3 на сетке medium (l3_line_medium.py merge): пакеты колеса с разных машин сведены, "
                     "линия — l3_line.line_summary по v3.2 и рядом по v3.3; дальше — su2_reline.py --medium"),
           "level": LEVEL, "setup": rel_of(a.setup, "setup"), "setup_sha256": setup_sha,
           "cases": rel_of(a.cases, "cases"), "cases_sha256": cases_sha, "pinned": src or None,
           "expected": expected, "missing": missing, "problems": problems, "skipped_lost": lost, "wheels": wheels,
           "passed": bool(wheels) and not missing and not problems,
           "note": "числа — оценка модели (RANS одного канала, первый порядок, без зазора, сетка medium)"}
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, indent=1)
    print(f"[merge] колёс {len(wheels)}, нет {missing}, проблем {len(problems)}: {problems[:5]}")
    for stage, w in wheels.items():
        print(f"[merge] {stage}: узлов сетки {w['mesh_nodes']}, недосчитаны {w['unfinished'] or 'нет'}")
    return 0 if doc["passed"] else 1


# ----------------------------------------------------------------------------------------------- команды
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("mesh")
    for k in ("--cases", "--stage", "--out"):
        m.add_argument(k, required=True)
    m.add_argument("--setup", default=L3.VERDICT)
    m.add_argument("--work", default=None)
    m.add_argument("--keep-tet", action="store_true")
    m.add_argument("--level", default=LEVEL, choices=LEVELS)
    p = sub.add_parser("point")
    for k in ("--cases", "--stage", "--mesh-dir", "--work", "--out"):
        p.add_argument(k, required=True)
    p.add_argument("--setup", default=L3.VERDICT)
    p.add_argument("--pfrac", type=float, required=True)
    p.add_argument("--np", type=int, required=True)
    p.add_argument("--mpi-args", default="--use-hwthread-cpus")
    p.add_argument("--time-limit", type=float, required=True)
    p.add_argument("--job-max-min", type=int, default=None)
    p.add_argument("--reserve-s", type=float, default=240.0)
    p.add_argument("--mini-iter", type=int, default=None)
    p.add_argument("--su2-src", default=None)
    p.add_argument("--level", default=LEVEL, choices=LEVELS)
    k = sub.add_parser("pack")
    for x in ("--cases", "--stage", "--pfracs", "--work", "--out"):
        k.add_argument(x, required=True)
    k.add_argument("--cases-sha", default=None)
    k.add_argument("--setup", default=L3.VERDICT)
    k.add_argument("--setup-sha", default=None)
    k.add_argument("--np", type=int, default=7)
    k.add_argument("--time-limit", type=float, required=True)
    k.add_argument("--job-max-min", type=int, default=None)
    k.add_argument("--mini-iter", type=int, default=None)
    k.add_argument("--su2-src", default=None)
    g = sub.add_parser("merge")
    g.add_argument("--in", dest="inputs", nargs="+", required=True)
    g.add_argument("--cases", default=None)
    g.add_argument("--setup", default=L3.VERDICT)
    g.add_argument("--expect", default=None)
    g.add_argument("--jobs", default=None, help="файл задач: sha256 и постановка — из снимка, ожидаемые пакеты и точки")
    g.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    return {"mesh": cmd_mesh, "point": cmd_point, "pack": cmd_pack, "merge": cmd_merge}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
