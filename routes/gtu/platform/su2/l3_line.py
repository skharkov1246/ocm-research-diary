"""Линия частоты колеса уровня 3 воронки на постановке SU2 из вердикта v3 (su2_v3_verdict.json, блок l3_setup):
сетка bl нового колеса (impeller.py custom без зазора -> bl_build.py --base), точки линии на номинальной частоте —
каждая со своим разгоном с нуля (уровень ramp постановки, у c06 — slow_n2: p ∝ n² до доли pfrac оценки давления
выхода), критерии v3.2 (criteria_v3.evaluate_run_v32: v3.1 с порогом дисбаланса от сошедшегося эталона), сводка линии
и сверка с одномерной моделью.

  python3 l3_line.py mesh  --cases C --stage S --out DIR [--work W]
  python3 l3_line.py point --cases C --stage S --setup V --pfrac 0.8 --mesh-dir DIR --np 7 --time-limit T --work W --out O
  python3 l3_line.py pack  --cases C --cases-sha H --setup V --setup-sha H --stage S --pfracs 0.5,0.6,...,1.2 \\
                           --np 7 --time-limit T --job-max-min M --work W --out O [--su2-src /opt/SU2-src]
  python3 l3_line.py merge --in DIR [DIR ...] --cases C --setup V --out FILE

Коды pack: 4 — sha256 файла заданий или постановки не совпал с заданным в задаче (не та ветка), 3 — сетка не
построена, 2 — нет l3_point.json у части точек, 0 — все точки записаны (сошлись они или нет — в записи).
Точка — один расчёт factorial_su2.cmd_one (стратегия build_strategy_v3 с run.base_load = pfrac и потолком из
постановки): та же стратегия, шаблон, сетка и останов, что у победителя перебора v3; NaN и останов — в записи.
Вердикт точки — v3.2 (ключи verdict_v32, failed_v32, criteria_v32, criteria_version, imb_tol); записи с verdict_v31
(история) читаются, но проба колеса требует, чтобы все точки были оценены текущими критериями (CRITERIA_VERSION). Рядом
пишется v3.3 (CRITERIA_ALONGSIDE: verdict_v33, failed_v33, residual_branch_v32/_v33, plateau_v33 и числа полки) — она ворота
не решает; применить её к пробе и полному L3 — решение владельца (смена CRITERIA_VERSION и l3_setup вердикта).
Числа — оценка модели: RANS одного канала, стационарно, первый порядок (смещение η — в вердикте), без зазора.
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import json
import math
import os
import shutil
import signal
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

GEOM = os.path.normpath(os.path.join(HERE, "..", "geom"))
IMPELLER = os.path.join(GEOM, "impeller.py")
BL_BUILD = os.path.join(GEOM, "bl_build.py")
REL = "routes/gtu/platform/su2"
VERDICT = os.path.join(HERE, "su2_v3_verdict.json")
# как funnel_l2._impeller_cmd + incidence: угол атаки ступени из заданий уровня 3 с правилом запаса по запиранию (impeller.CHOKE_K)
IMPELLER_KEYS = ("m", "pr", "rpm", "d2", "z", "b2", "beta2b", "d1s", "nu", "t01", "p01", "incidence")
BL_CASE = "kv3_stage1"   # bl_build.py --base: имя файлов custom (только core130 пишет core130)
CRITERIA_VERSION = "v3.2"   # критерии точки: criteria_v3.evaluate_run_v32 (порог дисбаланса CRIT_V32 — от эталона)
CRITERIA_ALONGSIDE = "v3.3"  # пишется рядом (criteria_v3.evaluate_run_v33: ветвь полки), ворота пробы не решает
# проба (jobs_l3_v3_probe.json): колесо проходит, если сошлось (v3.2 success) не меньше PASS_MIN_SUCCESS точек из
# заданных, из них подряд по давлению — не меньше PASS_MIN_RUN, и расход одномерной модели лежит внутри расходов
# сошедшихся точек (расчётная точка колеса интерполируется по линии); пороги приняты здесь (оценка)
PASS_MIN_SUCCESS = 4
PASS_MIN_RUN = 3


def sha256(path: str) -> str:
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def _fin(x) -> bool:
    return isinstance(x, (int, float)) and math.isfinite(x)


def load_stage(cases: str, stage: str) -> dict:
    """Ступень (центробежное колесо) из файла заданий уровня 2 (funnel_l2.py prepare): args impeller.py, meanline
    одномерной модели; key — вариант."""
    doc = json.load(open(cases, encoding="utf-8"))
    for v in doc.get("variants", []):
        for st in v.get("stages", []):
            if st.get("id") == stage:
                return dict(st, variant=v["key"])
    raise SystemExit(f"{cases}: нет ступени {stage}")


def load_setup(path: str) -> dict:
    s = (json.load(open(path, encoding="utf-8")) or {}).get("l3_setup")
    if not s or not s.get("levels"):
        raise SystemExit(f"{path}: нет блока l3_setup (постановка уровня 3 не выбрана)")
    return s


def point_label(pfrac: float) -> str:
    return f"p{int(round(pfrac * 100)):03d}"


def parse_fracs(s: str) -> list:
    out = sorted({round(float(x), 4) for x in s.split(",") if x.strip()})
    if not out or any(not 0.2 <= x <= 1.6 for x in out):
        raise SystemExit(f"доли давления {s!r}: нужны числа 0,2…1,6")
    return out


# ----------------------------------------------------------------------------------------------- сетка
def impeller_argv(st: dict, out_dir: str, threads: int = 1) -> list:
    """impeller.py custom по аргументам ступени (как funnel_l2._impeller_cmd; incidence — если задан в заданиях уровня 3),
    но зазор 0 (сетка bl перебора v3 — без зазора), без STEP, coarse."""
    a = st["args"]
    cmd = [sys.executable, IMPELLER, "--case", "custom", "--level", "coarse", "--out", out_dir, "--threads",
           str(threads), "--no-step", "--gap", "0"]
    for k in IMPELLER_KEYS:
        if a.get(k) is not None:
            cmd += [f"--{k}", repr(float(a[k])) if k != "z" else str(int(a[k]))]
    if a.get("no_splitters"):
        cmd.append("--no-splitters")
    if a.get("double_sided"):
        cmd.append("--double-sided")
    return cmd


def bl_argv(tet_dir: str, out_dir: str, mesh: dict, threads: int = 1) -> list:
    """bl_build.py по готовой тетраэдрической сетке: слой на лопатке и втулке, параметры сетки постановки."""
    return [sys.executable, BL_BUILD, "--case", BL_CASE, "--level", "coarse", "--out", out_dir,
            "--base", os.path.join(tet_dir, "passage_custom_coarse.su2"),
            "--base-json", os.path.join(tet_dir, "impeller_custom_coarse.json"),
            "--gap", "0", "--walls", str(mesh.get("walls", "blade,hub")), "--h1", repr(float(mesh["h1_m"])),
            "--growth", repr(float(mesh["growth"])), "--layers", str(int(mesh["layers"])), "--threads", str(threads)]


def mesh_build(mesh: dict) -> dict:
    return {"kind": mesh.get("kind", "bl"), "h1": mesh["h1_m"], "growth": mesh["growth"], "layers": mesh["layers"],
            "gap": 0.0, "walls": mesh.get("walls", "blade,hub")}


def cmd_mesh(a) -> int:
    """Сетка колеса: тетраэдры impeller.py (зазор 0, один поток) -> слой bl_build.py; mesh_info.json как у
    factorial_su2.cmd_mesh (md5, NPOIN, построение) плюс узлы тетраэдрической основы и время."""
    import run_case as RC
    st = load_stage(a.cases, a.stage)
    setup = load_setup(a.setup) if a.setup else {"mesh": {"kind": "bl", "h1_m": 1e-5, "growth": 1.2, "layers": 15}}
    mesh = setup["mesh"]
    work = a.work or os.path.join(a.out, "_tet")
    tet = os.path.join(work, "tet")
    os.makedirs(tet, exist_ok=True)
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()
    r = subprocess.run(impeller_argv(st, tet), capture_output=True, text=True)
    open(os.path.join(a.out, "impeller.log"), "w", encoding="utf-8").write(r.stdout + r.stderr)
    tj = os.path.join(tet, "impeller_custom_coarse.json")
    if r.returncode or not os.path.isfile(os.path.join(tet, "passage_custom_coarse.su2")):
        print(f"impeller.py: код {r.returncode}, сетки нет (impeller.log)", file=sys.stderr)
        return 3
    t_tet = time.time() - t0
    tet_nodes = RC.read_mesh_header(os.path.join(tet, "passage_custom_coarse.su2")).get("NPOIN")
    t1 = time.time()
    r = subprocess.run(bl_argv(tet, a.out, mesh), capture_output=True, text=True)
    open(os.path.join(a.out, "bl_build.log"), "w", encoding="utf-8").write(r.stdout + r.stderr)
    su2, js = RC.mesh_paths("custom", "coarse", a.out)
    if r.returncode or not (os.path.isfile(su2) and os.path.isfile(js)):
        print(f"bl_build.py: код {r.returncode}, нет {su2} или {js} (bl_build.log)", file=sys.stderr)
        return 3
    h = hashlib.md5()
    with open(su2, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    hdr = RC.read_mesh_header(su2)
    d1 = (json.load(open(tj, encoding="utf-8")) or {}).get("d1") or {}
    info = {"stage": a.stage, "variant": st["variant"], "mesh": "bl", "build": mesh_build(mesh),
            "file": os.path.basename(su2), "md5": h.hexdigest(), "bytes": os.path.getsize(su2),
            "NPOIN": hdr.get("NPOIN"), "NELEM": hdr.get("NELEM"), "markers": hdr.get("markers"),
            "tet_nodes": tet_nodes, "bl_over_tet": (hdr.get("NPOIN") / tet_nodes) if tet_nodes else None,
            "seconds": round(time.time() - t0, 1), "seconds_tet": round(t_tet, 1),
            "seconds_bl": round(time.time() - t1, 1), "threads": 1,
            "d1": {k: d1.get(k) for k in ("m", "m_side", "PR", "rpm", "D2", "U2", "b2", "Z", "double_sided", "gap")},
            "impeller_argv": impeller_argv(st, "<tet>")[2:]}
    with open(os.path.join(a.out, "mesh_info.json"), "w", encoding="utf-8") as f:
        json.dump(info, f, ensure_ascii=False, indent=1)
    if not a.keep_tet:
        shutil.rmtree(work, ignore_errors=True)
    print(f"[mesh] {a.stage}: тетраэдров {tet_nodes} узлов -> bl {info['NPOIN']} (x{info['bl_over_tet'] or 0:.2f}); "
          f"md5 {info['md5']}; {info['seconds']} с", flush=True)
    return 0


# ----------------------------------------------------------------------------------------------- точка
def point_design(setup: dict, pfrac: float) -> dict:
    """План одной точки для factorial_su2.cmd_one: version 3, сочетание постановки (builder v3), нагрузка базы —
    pfrac, потолок итераций постановки."""
    return {"version": 3, "about": f"точка линии частоты уровня 3: постановка {setup['combo']}, pfrac {pfrac:g}",
            "run": {"base_load": float(pfrac), "iter_cap": int(setup["iter_cap"])},
            "combos": {point_label(pfrac): {"levels": dict(setup["levels"]), "builder": "v3"}}}


def register_wheel(stage: str) -> None:
    import factorial_su2 as FS
    FS.WHEELS[stage] = {"case": "custom", "bl_case": BL_CASE, "short": stage,
                        "about": f"колесо уровня 3 воронки {stage} (сетка — l3_line.py mesh)"}


def point_strategy(setup: dict, pfrac: float, mj: dict) -> dict:
    import factorial_su2 as FS
    d = point_design(setup, pfrac)
    return FS.build_combo_strategy(d, point_label(pfrac), mj)


def point_record(out_dir: str, stage: str, pfrac: float, mj: dict, fact: dict | None, v32: dict | None,
                 summ: dict | None, v33: dict | None = None) -> dict:
    """Итог точки: вердикт v3.2 (с порогом дисбаланса), рядом — v3.3 (ветвь полки: условия P1–P5, по какой ветви
    засчитана невязка, падение от холодного старта, наклон и размахи за окно полки), π и η, расход канала и колеса (у
    двустороннего — две стороны), доля расхода одномерной модели канала, итерации и время."""
    import criteria_v3 as C3
    d1 = mj.get("d1") or {}
    n_pass = int(round(360.0 / float(mj["su2"]["periodic"]["angle_deg"])))
    sides = 2 if d1.get("double_sided") else 1
    vals = (v32 or {}).get("values") or {}
    m_in = vals.get("m_in_last")
    m_pass_1d = (summ or {}).get("m_passage_1d")
    rec = {"stage": stage, "pfrac": pfrac, "label": point_label(pfrac), "dir": os.path.basename(out_dir),
           "p_out_Pa": (summ or {}).get("p_base_target"),
           "criteria_version": (v32 or {}).get("version", CRITERIA_VERSION),
           "imb_tol": (v32 or {}).get("imb_tol", C3.CRIT_V32["imb_tol"]),
           "verdict_v32": (v32 or {}).get("verdict", "error"), "failed_v32": (v32 or {}).get("failed"),
           "criteria_v32": (v32 or {}).get("criteria"), "verdict_v3": (v32 or {}).get("v3_verdict"),
           "verdict_sweep": (fact or {}).get("verdict"), "verdict_step": (fact or {}).get("verdict_step"),
           "pr_tt": vals.get("pr_last"), "eta_tt": vals.get("eta_last"),
           "imbalance_mean": vals.get("imbalance_mean"), "rho_last": vals.get("rho_last"),
           "drop_from_base_ref": vals.get("drop_from_base_ref"), "su2_floor": (v32 or {}).get("su2_floor"),
           "m_in_passage": m_in, "m_out_passage": vals.get("m_out_last"), "n_passages": n_pass, "sides": sides,
           "m_wheel": (m_in * n_pass * sides) if _fin(m_in) else None,
           "m_passage_1d": m_pass_1d, "m_frac_1d": (m_in / m_pass_1d) if _fin(m_in) and _fin(m_pass_1d) else None,
           "iters_total": (fact or {}).get("iters_total"), "seconds_total": (fact or {}).get("seconds_total"),
           "iter_cap_hit": (fact or {}).get("iter_cap_hit"), "stopped_by_time": (fact or {}).get("stopped_by_time"),
           "field_bad_frac": ((fact or {}).get("field") or {}).get("bad_frac"),
           "d1": {k: d1.get(k) for k in ("m", "PR", "rpm", "double_sided")}}
    rec.update(point_record_v33(v32, v33))
    return rec


def point_record_v33(v32: dict | None, v33: dict | None) -> dict:
    """Ключи v3.3 записи точки (рядом с v3.2): вердикт, проваленные флаги, ветвь невязки обеих версий, условия полки и
    числа, по которым они решены (числа — из записи v3.3, а если её нет — из v3.2: run_numbers общий); P1 — падение от
    строки 0 до худшей строки окна полки (drop_from_zero_plateau, rho_max_plateau и её строка), drop_from_zero — до
    последней строки (справочно)."""
    pl = (v33 or {}).get("plateau") or {}
    vals = (v33 or {}).get("values") or (v32 or {}).get("values") or {}
    keys = ("rho_zero", "rho_zero_row", "drop_from_zero", "drop_from_zero_plateau", "rho_max_plateau",
            "rho_max_plateau_row", "rho_range_plateau", "base_ref_row", "rho_base_ref", "base_iters",
            "plateau_window_iter", "plateau_window_rows", "slope_per_100_iter_plateau", "eta_range_plateau",
            "pr_range_rel_plateau", "m_in_range_rel_plateau", "m_out_range_rel_plateau")
    out = {"criteria_alongside": CRITERIA_ALONGSIDE, "verdict_v33": (v33 or {}).get("verdict", "error"),
           "failed_v33": (v33 or {}).get("failed"), "criteria_v33": (v33 or {}).get("criteria"),
           "residual_branch_v32": (v32 or {}).get("residual_branch"),
           "residual_branch_v33": (v33 or {}).get("residual_branch"),
           "plateau_v33": {k: pl.get(k) for k in ("ok", "conditions", "failed", "unchecked")} if pl else None}
    out.update({k: vals.get(k) for k in keys})
    if (v33 or {}).get("error"):
        out["error_v33"] = v33["error"]
    return out


def point_verdict(out_dir: str, pr_1d: float | None, field: dict | None, summ: dict, strat: dict) -> dict:
    """Вердикт точки текущими критериями (CRITERIA_VERSION): criteria_v3.evaluate_run_v32."""
    import criteria_v3 as C3
    return C3.evaluate_run_v32(out_dir, pr_1d, field, summ, strat)


def point_verdict_v33(out_dir: str, pr_1d: float | None, field: dict | None, summ: dict, strat: dict) -> dict:
    """Вердикт точки критериями, которые пишутся рядом (CRITERIA_ALONGSIDE): criteria_v3.evaluate_run_v33."""
    import criteria_v3 as C3
    return C3.evaluate_run_v33(out_dir, pr_1d, field, summ, strat)


def point_verdict_of(r: dict, version: str | None = None) -> tuple:
    """(версия критериев, вердикт) записи точки: v3.2 — verdict_v32; запись истории — verdict_v31 (v3.1); нет — (None,
    None). version "v3.3" — вердикт v3.3, записанный рядом (verdict_v33; нет — (None, None))."""
    if version == "v3.3":
        return ("v3.3", r.get("verdict_v33")) if "verdict_v33" in r else (None, None)
    if "verdict_v32" in r:
        return r.get("criteria_version") or "v3.2", r.get("verdict_v32")
    if "verdict_v31" in r:
        return "v3.1", r.get("verdict_v31")
    return None, None


def cmd_point(a) -> int:
    import factorial_su2 as FS
    import run_case as RC
    register_wheel(a.stage)
    setup = load_setup(a.setup)
    os.makedirs(a.work, exist_ok=True)
    os.makedirs(a.out, exist_ok=True)
    dpath = os.path.join(a.out, "point_design.json")
    with open(dpath, "w", encoding="utf-8") as f:
        json.dump(point_design(setup, a.pfrac), f, ensure_ascii=False, indent=1)
    ns = argparse.Namespace(design=dpath, combo=point_label(a.pfrac), wheel=a.stage, rep=1, mesh_dir=a.mesh_dir,
                            np=a.np, mpi_args=a.mpi_args, time_limit=a.time_limit, iter_cap=int(setup["iter_cap"]),
                            job_max_min=a.job_max_min, reserve_s=a.reserve_s, mini_iter=a.mini_iter,
                            su2_src=a.su2_src, work=a.work, out=a.out)
    rc = FS.cmd_one(ns)
    _, js = RC.mesh_paths("custom", "coarse", a.mesh_dir)
    mj = json.load(open(js, encoding="utf-8"))
    fp, sp = os.path.join(a.out, "fact_record.json"), os.path.join(a.out, "sweep_summary.json")
    fact = json.load(open(fp, encoding="utf-8")) if os.path.isfile(fp) else None
    summ = json.load(open(sp, encoding="utf-8")) if os.path.isfile(sp) else None
    v32 = v33 = None
    if summ is not None:
        strat = pr_1d = None
        try:
            strat = json.load(open(os.path.join(a.out, "strategy.json"), encoding="utf-8"))
            pr_1d = float(mj["d1"]["PR"]) if (mj.get("d1") or {}).get("PR") else None
            v32 = point_verdict(a.out, pr_1d, (fact or {}).get("field"), summ, strat)
        except (OSError, ValueError, KeyError) as e:
            v32 = {"verdict": "error", "error": f"{type(e).__name__}: {e}"}
        try:                        # v3.3 рядом: её сбой не трогает вердикт v3.2
            if strat is None:
                raise ValueError("нет strategy.json (см. вердикт v3.2)")
            v33 = point_verdict_v33(a.out, pr_1d, (fact or {}).get("field"), summ, strat)
        except Exception as e:      # noqa: BLE001 — любой сбой v3.3 не теряет запись точки и вердикт v3.2
            v33 = {"verdict": "error", "error": f"{type(e).__name__}: {e}"}
    rec = point_record(a.out, a.stage, a.pfrac, mj, fact, v32, summ, v33)
    rec["cmd_one_exit"] = rc
    with open(os.path.join(a.out, "l3_point.json"), "w", encoding="utf-8") as f:
        json.dump(rec, f, ensure_ascii=False, indent=1)
    print(f"[point] {a.stage} {point_label(a.pfrac)}: {rec['criteria_version']} {rec['verdict_v32']} "
          f"(v3.3 {rec['verdict_v33']}, ветвь {rec['residual_branch_v33']}), π {rec['pr_tt']}, "
          f"η {rec['eta_tt']}, m {rec['m_wheel']}", flush=True)
    return 0 if fact is not None else 5


# ----------------------------------------------------------------------------------------------- линия
def _interp(x0, pts):
    """Линейная интерполяция (x, y) по отсортированным по x точкам; вне диапазона — None."""
    for (xa, ya), (xb, yb) in zip(pts, pts[1:]):
        if min(xa, xb) <= x0 <= max(xa, xb) and xa != xb:
            return ya + (yb - ya) * (x0 - xa) / (xb - xa)
    return None


def line_summary(points: list, stage: dict | None = None, bias_pp: list | None = None, version: str | None = None) -> dict:
    """Линия частоты по точкам (l3_point.json): сошедшиеся (success критериев точки — point_verdict_of: v3.2, у
    записей истории v3.1; version "v3.3" — по вердикту v3.3, записанному рядом) по возрастанию давления, последняя
    сошедшаяся (сторона помпажа), расчётная точка — интерполяция π и η по расходу колеса на расход одномерной модели,
    запас по помпажу (π/ṁ последней сошедшейся к π/ṁ расчётной − 1, оценка снизу) и сверка π с одномерной моделью;
    criteria_versions — версии критериев точек."""
    def pv(r):
        return point_verdict_of(r, version)
    pts = sorted(points, key=lambda r: r["pfrac"])
    ok = [r for r in pts if pv(r)[1] == "success" and _fin(r.get("m_wheel")) and _fin(r.get("pr_tt"))]
    run, best = [], []
    for r in pts:
        if r in ok:
            run.append(r)
            best = run if len(run) > len(best) else best
        else:
            run = []
    out = {"points": len(pts), "success": len(ok), "longest_success_run": len(best),
           "criteria_versions": sorted({str(pv(r)[0]) for r in pts}),
           "verdicts": {r["label"]: pv(r)[1] for r in pts},
           "line": [dict({k: r.get(k) for k in ("pfrac", "p_out_Pa", "m_wheel", "m_frac_1d", "pr_tt", "eta_tt",
                                                "imbalance_mean", "iters_total")},
                         verdict=pv(r)[1], criteria_version=pv(r)[0]) for r in pts]}
    if not ok:
        out["note"] = "нет сошедшихся точек"
        return out
    ls = max(ok, key=lambda r: r["pfrac"])
    above = [r for r in pts if r["pfrac"] > ls["pfrac"]]
    out["last_stable"] = {"pfrac": ls["pfrac"], "m_wheel": ls["m_wheel"], "pr_tt": ls["pr_tt"], "eta_tt": ls["eta_tt"]}
    out["first_failed_above"] = ({"pfrac": above[0]["pfrac"], "verdict": pv(above[0])[1]}
                                 if above else None)
    by_m = sorted(((r["m_wheel"], r) for r in ok), key=lambda t: t[0])
    mono = sum(1 for (ma, ra), (mb, rb) in zip(by_m, by_m[1:]) if rb["pfrac"] > ra["pfrac"])
    out["monotonic_m_vs_p_violations"] = mono      # расход должен падать с давлением на выходе
    out["m_range_wheel"] = [by_m[0][0], by_m[-1][0]]
    m1d = (stage or {}).get("args", {}).get("m") if stage else None
    if m1d is None and ok[0].get("d1"):
        m1d = ok[0]["d1"].get("m")
    out["m_1d"] = m1d
    if _fin(m1d):
        pr_d = _interp(m1d, [(m, r["pr_tt"]) for m, r in by_m])
        eta_d = _interp(m1d, [(m, r["eta_tt"]) for m, r in by_m if _fin(r.get("eta_tt"))])
        out["design"] = {"m": m1d, "pr_tt": pr_d, "eta_tt": eta_d, "inside_line": pr_d is not None}
        if pr_d is not None:
            out["surge_margin_lower_bound"] = (ls["pr_tt"] / ls["m_wheel"]) / (pr_d / m1d) - 1.0
        ml = (stage or {}).get("meanline") or {}
        if ml.get("PRs") and pr_d is not None:
            out["vs_1d"] = {"pr_1d": ml["PRs"], "pr_cfd_over_1d": pr_d / ml["PRs"] - 1.0,
                            "eta_p_1d": ml.get("eta_p"), "eta_tt_cfd": eta_d,
                            "note": ("η_p одномерной модели — политропный, η_tt CFD — изоэнтропический по полным "
                                     "параметрам: прямого равенства нет; η CFD первого порядка занижен"
                                     + (f" на {abs(bias_pp[1]):.1f}–{abs(bias_pp[0]):.1f} п. п. (вердикт v3, KV-3)"
                                        if bias_pp else "") + ", зазор 0 — завышен")}
    return out


def probe_pass(summary: dict, mesh_ok: bool, version: str | None = None) -> dict:
    """Проба колеса: сетка построена; все точки оценены текущими критериями (CRITERIA_VERSION; version — другая версия,
    для справки: v3.3 рядом); сошлось >= PASS_MIN_SUCCESS точек, подряд >= PASS_MIN_RUN; расход одномерной модели внутри
    линии (расчётная точка интерполируется)."""
    want = version or CRITERIA_VERSION
    chk = {"mesh_built": bool(mesh_ok),
           "criteria_current": summary.get("criteria_versions") == [want],
           "success_ge_min": summary.get("success", 0) >= PASS_MIN_SUCCESS,
           "run_ge_min": summary.get("longest_success_run", 0) >= PASS_MIN_RUN,
           "design_inside_line": bool((summary.get("design") or {}).get("inside_line"))}
    return {"pass": all(chk.values()), "checks": chk,
            "rule": (f"сетка; все точки оценены {want}; {want} success >= {PASS_MIN_SUCCESS} "
                     f"точек, подряд по давлению >= {PASS_MIN_RUN}; расход одномерной модели внутри расходов "
                     "сошедшихся точек")}


# ----------------------------------------------------------------------------------------------- пакет машины
_KIDS: list = []


def _forward(signum, frame):  # noqa: ARG001
    for p in _KIDS:
        if p.poll() is None:
            try:
                p.send_signal(signal.SIGTERM)
            except ProcessLookupError:
                pass


def cmd_pack(a) -> int:
    t0 = time.monotonic()
    for path, want, what in ((a.cases, a.cases_sha, "файл заданий"), (a.setup, a.setup_sha, "постановка")):
        if want and sha256(path) != want:
            print(f"{what} {path}: sha256 не совпал с заданным в задаче — ветка не та", file=sys.stderr)
            return 4
    setup = load_setup(a.setup)
    st = load_stage(a.cases, a.stage)
    pfracs = parse_fracs(a.pfracs)
    nproc = int(os.environ.get("NPROC") or os.cpu_count() or 1)
    os.makedirs(a.work, exist_ok=True)
    os.makedirs(a.out, exist_ok=True)
    for sig in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
        signal.signal(sig, _forward)
    summary = {"stage": a.stage, "variant": st["variant"], "setup_combo": setup["combo"], "pfracs": pfracs,
               "np": a.np, "nproc": nproc, "cases_sha256": sha256(a.cases), "setup_sha256": sha256(a.setup),
               "time_limit_s": a.time_limit, "job_max_min": a.job_max_min, "mini_iter": a.mini_iter}
    if a.np * len(pfracs) > nproc:
        summary["warning"] = f"процессов {a.np * len(pfracs)} больше ядер {nproc}"
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    me = os.path.abspath(__file__)
    mesh_dir = os.path.join(a.work, "geom", a.stage)
    tm = time.monotonic()
    with open(os.path.join(a.out, "mesh.log"), "w", encoding="utf-8") as lf:
        r = subprocess.run([sys.executable, "-u", me, "mesh", "--cases", a.cases, "--stage", a.stage, "--setup",
                            a.setup, "--out", mesh_dir, "--work", os.path.join(a.work, "tet_" + a.stage)],
                           stdout=lf, stderr=subprocess.STDOUT, env=env)
    summary["mesh_s"] = round(time.monotonic() - tm, 1)
    if r.returncode or not os.path.isfile(os.path.join(mesh_dir, "mesh_info.json")):
        summary.update(error=f"сетка не построена (код {r.returncode}, mesh.log)")
        json.dump(summary, open(os.path.join(a.out, "l3_pack_summary.json"), "w", encoding="utf-8"),
                  ensure_ascii=False, indent=1)
        return 3
    os.makedirs(os.path.join(a.out, "mesh"), exist_ok=True)
    for f in glob.glob(os.path.join(mesh_dir, "*.json")) + glob.glob(os.path.join(mesh_dir, "*.log")):
        shutil.copy2(f, os.path.join(a.out, "mesh", os.path.basename(f)))
    summary["mesh_info"] = json.load(open(os.path.join(mesh_dir, "mesh_info.json"), encoding="utf-8"))
    procs = []
    for pf in pfracs:
        lab = point_label(pf)
        cmd = [sys.executable, "-u", me, "point", "--cases", a.cases, "--stage", a.stage, "--setup", a.setup,
               "--pfrac", repr(pf), "--mesh-dir", mesh_dir, "--np", str(a.np), "--time-limit", f"{a.time_limit:.0f}",
               "--work", os.path.join(a.work, lab), "--out", os.path.join(a.out, lab)]
        if a.job_max_min:
            cmd += ["--job-max-min", str(a.job_max_min)]
        if a.mini_iter:
            cmd += ["--mini-iter", str(a.mini_iter)]
        if a.su2_src:
            cmd += ["--su2-src", a.su2_src]
        lf = open(os.path.join(a.out, f"{lab}.out"), "w", encoding="utf-8")
        p = subprocess.Popen(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)
        _KIDS.append(p)
        procs.append((lab, p, lf))
    exits = {}
    for lab, p, lf in procs:
        exits[lab] = p.wait()
        lf.close()
        shutil.rmtree(os.path.join(a.work, lab), ignore_errors=True)
    points = []
    for lab, _, _ in procs:
        rp = os.path.join(a.out, lab, "l3_point.json")
        if os.path.isfile(rp):
            points.append(json.load(open(rp, encoding="utf-8")))
    bias = _bias_pp(a.setup)
    line = line_summary(points, st, bias)
    summary.update(exits=exits, points_written=len(points), line=line,
                   probe=probe_pass(line, True), t_total_s=round(time.monotonic() - t0, 1))
    with open(os.path.join(a.out, "l3_pack_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=1)
    print(f"[pack] {a.stage}: сошлось {line.get('success')} из {len(pfracs)}; проба: {summary['probe']['pass']}; "
          f"{summary['t_total_s']} с", flush=True)
    return 0 if len(points) == len(pfracs) else 2


def _bias_pp(setup_path: str) -> list | None:
    try:
        d = json.load(open(setup_path, encoding="utf-8"))
        return (d.get("eta_bias_first_order") or {}).get("kv3_stage1", {}).get("d_eta_pp_range")
    except (OSError, ValueError):
        return None


# ----------------------------------------------------------------------------------------------- сводка прогона
def cmd_merge(a) -> int:
    """Сводка прогона: по каждой папке задачи — l3_point.json точек (линия пересчитывается по ним, а не берётся из
    l3_pack_summary.json — второй способ) и сверка с записанной в пакете; sha256 постановки и заданий, на которых считал
    пакет (записаны на машине), сверяются с файлами --setup и --cases — иначе проблема (итог относится к другой
    постановке); итог пробы по колёсам и ворота полного L3."""
    wheels, problems = {}, []
    bias = _bias_pp(a.setup) if a.setup else None
    setup_sha = sha256(a.setup) if a.setup else None
    cases_sha = sha256(a.cases) if a.cases else None
    for d in a.inputs:
        for ps in sorted(glob.glob(os.path.join(d, "**", "l3_pack_summary.json"), recursive=True)):
            pk = json.load(open(ps, encoding="utf-8"))
            stage = pk.get("stage")
            st = load_stage(a.cases, stage) if a.cases and stage else None
            pts = [json.load(open(p, encoding="utf-8"))
                   for p in sorted(glob.glob(os.path.join(os.path.dirname(ps), "p*", "l3_point.json")))]
            line = line_summary(pts, st, bias)
            line33 = line_summary(pts, st, bias, version=CRITERIA_ALONGSIDE)     # справочно: ворота — по v3.2
            rec_line = pk.get("line") or {}
            same = (rec_line.get("success") == line.get("success")
                    and rec_line.get("verdicts") == line.get("verdicts"))
            if not same:
                problems.append(f"{stage}: линия пакета и пересчёт по точкам расходятся")
            if stage in wheels:
                problems.append(f"{stage}: два пакета ({wheels[stage]['dir']} и {os.path.dirname(ps)})")
            for what, have, want in (("постановки", pk.get("setup_sha256"), setup_sha),
                                     ("заданий", pk.get("cases_sha256"), cases_sha)):
                if want and have != want:
                    problems.append(f"{stage}: sha256 {what} пакета {str(have)[:12]} != {want[:12]} (--setup/--cases)")
            wheels[stage] = {"dir": os.path.relpath(os.path.dirname(ps), os.getcwd()), "variant": pk.get("variant"),
                             "setup_sha256": pk.get("setup_sha256"), "cases_sha256": pk.get("cases_sha256"),
                             "mesh_nodes": (pk.get("mesh_info") or {}).get("NPOIN"),
                             "mesh_tet_nodes": (pk.get("mesh_info") or {}).get("tet_nodes"),
                             "error": pk.get("error"), "line": line, "line_matches_pack": same,
                             "probe": probe_pass(line, not pk.get("error")),
                             "line_v33": line33, "probe_v33": probe_pass(line33, not pk.get("error"), CRITERIA_ALONGSIDE),
                             "seconds_max": max((p.get("seconds_total") or 0 for p in pts), default=None),
                             "iters_max": max((p.get("iters_total") or 0 for p in pts), default=None)}
    expected = [s for s in (a.expect or "").split(",") if s]
    missing = [s for s in expected if s not in wheels]
    ok = bool(wheels) and not missing and not problems and all(w["probe"]["pass"] for w in wheels.values())
    doc = {"about": ("Итог пробы уровня 3 SU2 (l3_line.py merge): линия частоты каждого колеса по l3_point.json, "
                     "проба колеса — probe_pass; ворота полного L3 (make_jobs_l23.py --l3-v3) — passed (по "
                     f"{CRITERIA_VERSION}); line_v33 и probe_v33 — справочно по {CRITERIA_ALONGSIDE}, записанной рядом"),
           "setup": os.path.relpath(a.setup, os.getcwd()) if a.setup else None,
           "setup_sha256": setup_sha, "cases": os.path.relpath(a.cases, os.getcwd()) if a.cases else None,
           "cases_sha256": cases_sha, "expected": expected, "missing": missing,
           "problems": problems, "wheels": wheels, "passed": ok,
           "note": "числа — оценка модели (RANS одного канала, первый порядок, без зазора)"}
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, indent=1)
    print(f"[merge] колёс {len(wheels)}, нет {missing}, проблем {len(problems)}; ворота полного L3: {ok}")
    return 0 if wheels else 1


# ----------------------------------------------------------------------------------------------- команды
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("mesh")
    m.add_argument("--cases", required=True)
    m.add_argument("--stage", required=True)
    m.add_argument("--setup", default=VERDICT)
    m.add_argument("--out", required=True)
    m.add_argument("--work", default=None)
    m.add_argument("--keep-tet", action="store_true")
    p = sub.add_parser("point")
    for k in ("--cases", "--stage", "--mesh-dir", "--work", "--out"):
        p.add_argument(k, required=True)
    p.add_argument("--setup", default=VERDICT)
    p.add_argument("--pfrac", type=float, required=True)
    p.add_argument("--np", type=int, required=True)
    p.add_argument("--mpi-args", default="--use-hwthread-cpus")
    p.add_argument("--time-limit", type=float, required=True)
    p.add_argument("--job-max-min", type=int, default=None)
    p.add_argument("--reserve-s", type=float, default=240.0)
    p.add_argument("--mini-iter", type=int, default=None)
    p.add_argument("--su2-src", default=None)
    k = sub.add_parser("pack")
    for x in ("--cases", "--stage", "--pfracs", "--work", "--out"):
        k.add_argument(x, required=True)
    k.add_argument("--cases-sha", default=None)
    k.add_argument("--setup", default=VERDICT)
    k.add_argument("--setup-sha", default=None)
    k.add_argument("--np", type=int, default=7)
    k.add_argument("--time-limit", type=float, required=True)
    k.add_argument("--job-max-min", type=int, default=None)
    k.add_argument("--mini-iter", type=int, default=None)
    k.add_argument("--su2-src", default=None)
    g = sub.add_parser("merge")
    g.add_argument("--in", dest="inputs", nargs="+", required=True)
    g.add_argument("--cases", default=None)
    g.add_argument("--setup", default=VERDICT)
    g.add_argument("--expect", default=None, help="ступени через запятую, которые должны быть в итоге")
    g.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    return {"mesh": cmd_mesh, "point": cmd_point, "pack": cmd_pack, "merge": cmd_merge}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
