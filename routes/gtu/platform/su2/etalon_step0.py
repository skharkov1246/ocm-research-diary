#!/usr/bin/env python3
"""Шаг 0 «лестницы доверия» SU2: официальные эталоны SU2 v8.6.0 по турбомашинам на той же машине,
в том же контейнере и той же сборке, что расчёты колёс KV-3. Если эталон здесь не воспроизводится или не
сходится с нуля, дело в окружении (сборка, MPI, контейнер), а не в нашей постановке колеса.

Что делает (на машине AWS по jobs_aws_su2_etalon0.json или локально с --mini):
 1) повтор регрессии: турбомашинные случаи serial_regression.py / parallel_regression.py тега v8.6.0 по тем же
    правилам, что TestCases/TestCase.py (ITER или OUTER_ITER = test_iter + 1, строка экрана с номером test_iter,
    последние N столбцов, допуск 1e-5), для каждой указанной сборки SU2_CFD; np = 1 против serial-значений,
    np = 2 против parallel-значений;
 2) расчёт с нуля до сходимости (регрессия SU2 этого не проверяет: турбомашинные тесты идут 5–20 итераций с
    готового решения): Jones (APU_turbocharger, 3D радиальная турбина, сопловой аппарат + колесо), Aachen
    (3D, 1,5 ступени), transonic_stator_2D, axial_stage_2D, centrifugal_blade (cfg переведён на ключи v8.6.0 —
    исходный в v8.6.0 не разбирается);
 3) сводка etalon_step0_summary.json: совпадение с регрессией, падение невязок и итерации достижения 3/4/5
    порядков, установление величин истории (расход, КПД, полные параметры), для Jones — отклонение от
    сошедшегося решения тестового рестарта (столбцы регрессии на 5-й итерации: p0 вых 73286 Па, расход
    0,020056 кг/с, КПД t-s 82,286 %).

Источники: cfg — репозиторий SU2, тег v8.6.0 (TestCases/turbomachinery/*); сетки и рестарты — su2code/TestCases,
тег v8.6.0 (4d2b3728); эталонные значения — TestCases/serial_regression.py и parallel_regression.py тега v8.6.0
(переписаны в REPLAY ниже). Ключи, которые скрипт меняет или добавляет (RESTART_SOL, CONFIG_LIST, ITER,
OUTER_ITER, SCREEN_WRT_FREQ_INNER/OUTER, OUTPUT_WRT_FREQ, OUTPUT_FILES, CONV_FIELD, а для centrifugal_blade —
MARKER_GILES, AVERAGE_PROCESS_KIND, PERFORMANCE_AVERAGE_PROCESS_KIND, MARKER_TURBOMACHINERY, TURBOMACHINERY_KIND,
TURBO_PERF_KIND, MARKER_ANALYZE, MARKER_ANALYZE_AVERAGE, GRID_MOVEMENT, ROTATION_RATE), зарегистрированы в
Common/src/CConfig.cpp v8.6.0. Скрипт только считает: облако не вызывает, денег не тратит.
"""
import argparse
import gzip
import json
import math
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

TC_TAG = "v8.6.0"
TC_COMMIT = "4d2b3728e93f657199c9eec1919c4a752e1159cb"

# ------------------------------------------------------------------------------------- повтор регрессии
# test_iter и значения — TestCases/serial_regression.py (serial) и parallel_regression.py (parallel), тег v8.6.0.
REPLAY = {
    "transonic_stator_restart": dict(
        d="transonic_stator_2D", cfg="transonic_stator_restart.cfg", sub=[],
        files=["mesh_stator_turb.su2", "solution_flow.dat"], mz=False, it=20,
        serial=[-4.367784, -2.492912, -2.082414, 1.727491, -1.466974, 3.224730, -471620.000000, 94.839000, -0.052082],
        parallel=[-4.365636, -2.482248, -2.081252, 1.729763, -1.467305, 3.231073, -471620.000000, 94.837000, -0.046834],
        n_phys=3),
    "axial_stage2D": dict(
        d="axial_stage_2D", cfg="Axial_stage2D.cfg", sub=["zone_1.cfg", "zone_2.cfg"],
        files=["mesh_axial_stage_2d_turb.su2"], mz=True, it=20,
        serial=[1.167521, 1.598536, -2.928575, 2.573646, -2.527330, 3.016253, 106370.000000, 106370.000000, 5.726800, 64.383000],
        parallel=[1.167500, 1.598546, -2.928573, 2.573647, -2.527331, 3.016254, 106370.000000, 106370.000000, 5.726800, 64.383000],
        n_phys=4),
    "jones_turbocharger_restart": dict(
        d="APU_turbocharger", cfg="Jones_restart.cfg", sub=["stator.cfg", "rotor_restart.cfg"],
        files=["mesh_jones_turbine.su2", "solution_flow_0.dat", "solution_flow_1.dat"], mz=True, it=5,
        serial=[-11.905621, -12.212078, -19.212558, -13.508063, -19.069990, -13.439493, 73286.000000, 73286.000000, 0.020056, 82.286000],
        parallel=[-11.905370, -12.212031, -19.212143, -13.508267, -19.079216, -13.445953, 73286.000000, 73286.000000, 0.020056, 82.286000],
        n_phys=4),
    "aachen_turbine_restart": dict(
        d="Aachen_turbine", cfg="aachen_3D_MP_restart.cfg", sub=["stator1.cfg", "rotor.cfg", "stator2.cfg"],
        files=["Aachen_3D_41_blade_coarse.su2", "solution_flow_0.dat", "solution_flow_1.dat", "solution_flow_2.dat"],
        mz=True, it=5,
        serial=[-7.689117, -8.476204, -6.036107, -6.427402, -5.831576, -4.599024, -5.530512, -5.305687, -3.821789,
                -5.243255, -5.754831, -3.631603, -2.213934, -2.895728, -0.578545],
        parallel=[-7.688483, -8.466346, -6.035067, -6.425967, -5.820125, -4.597817, -5.528297, -5.301466, -3.819862,
                  -5.242356, -5.738805, -3.630202, -2.213240, -2.857919, -0.576864],
        n_phys=0),
    "multi_interface": dict(
        d="multi_interface", cfg="multi_interface_rst.cfg", sub=["zone_1.cfg", "zone_2.cfg", "zone_3.cfg"],
        files=["three_zone_quarter_cyl.su2", "solution_flow_0.dat", "solution_flow_1.dat", "solution_flow_2.dat"],
        mz=True, it=5,
        serial=[-8.634558, -8.895554, -9.348754], parallel=[-8.634558, -8.895554, -9.348754], n_phys=0),
}

# ------------------------------------------------------------------------------------- расчёты с нуля
# res — номера столбцов невязок в строке экрана (после номера итерации), target — сошедшееся решение.
CB_SET = {  # centrifugal_blade: только перевод имён на ключи v8.6.0, физика и схема — как в исходном cfg
    "KIND_TURB_MODEL": "NONE",  # SOLVER= NAVIER_STOKES (ламинарный) в исходнике; SST при нём не действует
    "MARKER_GILES": "(outflow, STATIC_PRESSURE, 165500.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0)",
    "AVERAGE_PROCESS_KIND": "MIXEDOUT", "PERFORMANCE_AVERAGE_PROCESS_KIND": "MIXEDOUT",
    "MARKER_TURBOMACHINERY": "(inflow, outflow)", "TURBOMACHINERY_KIND": "CENTRIFUGAL", "TURBO_PERF_KIND": "TURBINE",
    "MARKER_ANALYZE": "(inflow, outflow)", "MARKER_ANALYZE_AVERAGE": "MASSFLUX",
    "GRID_MOVEMENT": "ROTATING_FRAME", "ROTATION_RATE": "0.0 0.0 1990.00",
    "MESH_FILENAME": "su2mesh_v86.su2", "CONV_FIELD": "RMS_DENSITY",
    "SCREEN_OUTPUT": "(INNER_ITER, RMS_DENSITY, RMS_ENERGY)",
    "HISTORY_OUTPUT": "(ITER, RMS_RES, FLOW_COEFF_SURF, TURBO_PERF)",
}
CB_DROP = ["MARKER_NRBC", "MIXING_PROCESS_TYPE", "MARKER_TURBO_PERFORMANCE", "GRID_MOVEMENT_KIND",
           "ROTATION_RATE_X", "ROTATION_RATE_Y", "ROTATION_RATE_Z", "FREESTREAM_TURBULENCEINTENSITY",
           "FREESTREAM_TURB2LAMVISCRATIO"]
SCRATCH = {
    "jones": dict(src="jones_turbocharger_restart", sub=["stator.cfg", "rotor.cfg"],
                  files=["mesh_jones_turbine.su2"], mz=True, np=8, cap=30000,
                  set={"RESTART_SOL": "NO", "CONFIG_LIST": "(stator.cfg, rotor.cfg)",
                       "HISTORY_OUTPUT": "(ITER, TURBO_PERF)"},  # невязки — с экрана; в истории — расход, КПД, p0
                  res=[2, 4], target={6: ("p0_out_Pa", 73286.0), 8: ("m_out_kg_s", 0.020056), 9: ("eta_ts_pct", 82.286)},
                  about="Jones APU: с нуля, рампа частоты rotor.cfg (0 -> 7508,3 рад/с за 500 итераций, шаг 39)"),
    "aachen": dict(src="aachen_turbine_restart", sub=["stator1.cfg", "rotor.cfg", "stator2.cfg"],
                   files=["Aachen_3D_41_blade_coarse.su2"], mz=True, np=16, cap=20000,
                   set={"RESTART_SOL": "NO"}, res=[0, 1, 2], target={},
                   about="Aachen 1,5 ступени: с нуля, как в cfg теста (JST, MGLEVEL 1, SA + функции стенки)"),
    "transonic_stator": dict(src="transonic_stator_restart", sub=[], files=["mesh_stator_turb.su2"], mz=False,
                             np=2, cap=12000, set={"RESTART_SOL": "NO", "HISTORY_OUTPUT": "(ITER, RMS_RES, TURBO_PERF)"},
                             res=[0, 3], target={},
                             about="2D трансзвуковой статор ORC: с нуля"),
    "axial_stage2D": dict(src="axial_stage2D", sub=["zone_1.cfg", "zone_2.cfg"],
                          files=["mesh_axial_stage_2d_turb.su2"], mz=True, np=2, cap=12000,
                          set={"HISTORY_OUTPUT": "(ITER, TURBO_PERF)"},
                          res=[2, 4], target={}, about="2D осевая ступень (mixing plane): с нуля, как регрессия, но до сходимости"),
    "centrifugal_blade_v86": dict(src=None, d="centrifugal_blade", cfg="centrifugal_blade.cfg", sub=[],
                                  files=[], mz=False, np=2, cap=12000, set=CB_SET, drop=CB_DROP, res=[0, 1],
                                  target={}, about="2D радиальная решётка (MDM, Пенг — Робинсон): исходный cfg с ключами v8.6.0"),
}

ROW_RE = re.compile(r"^\|\s*-?\d+\|")
HIST_KEEP = re.compile(r"MassFlow|Massflow|Efficiency|TotPressure|TotTemperature|PressureOut|Pressure_Drop|"
                       r"EntropyGen|Avg_Mach|Total", re.I)


# ------------------------------------------------------------------------------------- утилиты
def rewrite_cfg(src: Path, dst: Path, set_keys: dict, drop=()) -> None:
    """Скопировать cfg: ключи из set_keys заменить (или дописать в конец), ключи drop убрать."""
    done, out = set(), []
    for line in src.read_text(encoding="utf-8", errors="replace").splitlines():
        key = line.split("=")[0].strip() if "=" in line and not line.lstrip().startswith("%") else None
        if key in drop:
            continue
        if key in set_keys:
            if key not in done:
                out.append(f"{key}= {set_keys[key]}")
                done.add(key)
            continue
        out.append(line)
    out += [f"{k}= {v}" for k, v in set_keys.items() if k not in done]
    dst.write_text("\n".join(out) + "\n", encoding="utf-8")


def screen_rows(log_text: str) -> list:
    """Строки экрана SU2 после «Begin Solver»: [номер итерации, значения...] (как TestCase.py)."""
    rows, started = [], False
    for line in log_text.splitlines():
        if not started:
            started = "Begin Solver" in line
            continue
        s = line.strip()
        if not ROW_RE.match(s):
            continue
        parts = s[1:-1].split("|")
        try:
            rows.append([int(parts[0])] + [float(x) for x in parts[1:]])
        except ValueError:
            continue
    return rows


def replay_check(rows: list, test_iter: int, ref: list, tol: float, n_phys: int) -> dict:
    got = None
    for r in rows:
        if r[0] == test_iter:
            got = r[len(r) - len(ref):]
    out = {"iter": test_iter, "ref": ref, "got": got}
    if got is None or len(got) != len(ref):
        out.update(found=False, pass_tol=False)
        return out
    d = [abs(a - b) for a, b in zip(got, ref)]
    out.update(found=True, max_abs_delta=max(d), pass_tol=max(d) <= tol, tol=tol)
    if n_phys:
        dp = d[-n_phys:]
        out["phys_cols_max_rel_delta"] = max(x / max(abs(b), 1e-30) for x, b in zip(dp, ref[-n_phys:]))
        out["resid_cols_max_abs_delta"] = max(d[:-n_phys]) if len(d) > n_phys else 0.0
    return out


def residual_metrics(rows: list, res_idx: list) -> dict:
    """Падение невязок (лог10) по строкам экрана: от максимума за первые 50 итераций до последней строки."""
    out = {"rows": len(rows), "last_iter": rows[-1][0] if rows else None, "cols": {}}
    for j in res_idx:
        series = [(r[0], r[j + 1]) for r in rows if len(r) > j + 1 and math.isfinite(r[j + 1])]
        if not series:
            continue
        start = max(v for it, v in series if it <= max(50, series[0][0])) if series else None
        reach = {}
        for k in (3, 4, 5, 6):
            hit = next((it for it, v in series if v <= start - k), None)
            reach[f"iter_drop_{k}"] = hit
        out["cols"][str(j)] = {"start_max50": start, "last": series[-1][1], "min": min(v for _, v in series),
                               "drop_orders": round(start - series[-1][1], 4), **reach}
    return out


def history_metrics(csv_path: Path, window: int = 1000) -> dict:
    """Последние значения и относительное изменение за последние window строк — для столбцов расхода, КПД, давления."""
    try:
        lines = csv_path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return {}
    if len(lines) < 3:
        return {"rows": max(len(lines) - 1, 0)}
    hdr = [h.strip().strip('"') for h in lines[0].split(",")]
    data = []
    for ln in lines[1:]:
        try:
            data.append([float(x) for x in ln.split(",")])
        except ValueError:
            continue
    out = {"rows": len(data), "cols": {}}
    for j, name in enumerate(hdr):
        if not HIST_KEEP.search(name) or not data or j >= len(data[-1]):
            continue
        last = data[-1][j]
        prev = data[-1 - window][j] if len(data) > window else data[0][j]
        rel = abs(last - prev) / abs(last) if last else None
        out["cols"][name] = {"last": last, f"rel_change_last_{window}": rel}
    return out


def strip_zone_lines(src: Path, dst: Path) -> None:
    """centrifugal_blade/su2mesh.su2 начинается с NZONE/IZONE для одной зоны; читатель v8.6.0 без них находит NDIME."""
    with open(src, "r", encoding="latin-1") as fi, open(dst, "w", encoding="latin-1") as fo:
        for i, line in enumerate(fi):
            if i < 5 and line.split("=")[0].strip() in ("NZONE", "IZONE"):
                continue
            fo.write(line)


# ------------------------------------------------------------------------------------- задачи
class Task:
    def __init__(self, name, kind, wd, cfg, np_, su2, timeout_s, meta):
        self.name, self.kind, self.wd, self.cfg, self.np, self.su2 = name, kind, wd, cfg, np_, su2
        self.timeout_s, self.meta, self.proc, self.t0, self.status = timeout_s, meta, None, None, "queued"

    def start(self):
        env = os.environ.copy()
        if self.np <= 1:
            env.setdefault("OMPI_MCA_osc", "pt2pt")  # сборка с OpenMPI 4.1 без mpirun (run_case.su2_env)
            cmd = [self.su2, self.cfg]
        else:
            cmd = [shutil.which("mpirun") or "mpirun", "-np", str(self.np), "--bind-to", "none"]
            if hasattr(os, "geteuid") and os.geteuid() == 0:
                cmd.append("--allow-run-as-root")
            cmd += [self.su2, self.cfg]
        self.log = open(self.wd / "su2.log", "w", encoding="utf-8")
        self.proc = subprocess.Popen(cmd, cwd=self.wd, stdout=self.log, stderr=subprocess.STDOUT,
                                     start_new_session=True, env=env)
        self.t0, self.status = time.monotonic(), "running"

    def poll(self) -> bool:
        if self.proc.poll() is not None:
            self.status = "finished"
            self.log.close()
            return True
        if time.monotonic() - self.t0 > self.timeout_s:
            try:
                os.killpg(self.proc.pid, signal.SIGTERM)
                self.proc.wait(timeout=60)
            except (subprocess.TimeoutExpired, ProcessLookupError):
                try:
                    os.killpg(self.proc.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                self.proc.wait()
            self.status = "timeout"
            self.log.close()
            return True
        return False


def link(src: Path, dst: Path):
    if dst.exists() or dst.is_symlink():
        dst.unlink()
    try:
        os.symlink(src, dst)
    except OSError:
        shutil.copy(src, dst)


def build_tasks(a) -> list:
    tc, scfg, work = Path(a.tc_dir), Path(a.su2_tc_dir), Path(a.work)
    builds = dict(b.split("=", 1) for b in a.su2)
    only = set(a.only.split(",")) if a.only else None
    tasks = []
    for bl, exe in builds.items():
        for name, t in REPLAY.items():
            for np_, which in ((1, "serial"), (2, "parallel")):
                tag = f"replay_{name}_np{np_}_{bl}"
                if only and name not in only and tag not in only:
                    continue
                wd = work / tag
                wd.mkdir(parents=True, exist_ok=True)
                for f in [t["cfg"]] + t["sub"]:
                    shutil.copy(scfg / t["d"] / f, wd / f)
                for f in t["files"]:
                    link(tc / t["d"] / f, wd / f)
                key = "OUTER_ITER" if t["mz"] else "ITER"
                rewrite_cfg(wd / t["cfg"], wd / (t["cfg"] + ".autotest"), {key: t["it"] + 1})
                tasks.append(Task(tag, "replay", wd, t["cfg"] + ".autotest", np_, exe, a.replay_timeout_s,
                                  dict(case=name, build=bl, ref=t[which], it=t["it"], n_phys=t["n_phys"], which=which)))
    scratch_builds = list(builds)[: (len(builds) if a.scratch_all_builds else 1)]
    for name, s in SCRATCH.items():
        if only and name not in only:
            continue
        reps = [(bl, 1) for bl in scratch_builds] + ([(scratch_builds[0], 2)] if name == "jones" and a.jones_rep2 else [])
        for bl, rep in reps:
            tag = f"scratch_{name}_{bl}_r{rep}"
            wd = work / tag
            wd.mkdir(parents=True, exist_ok=True)
            if s["src"]:
                r = REPLAY[s["src"]]
                d, cfg = r["d"], r["cfg"]
            else:
                d, cfg = s["d"], s["cfg"]
            for f in [cfg] + s["sub"]:
                shutil.copy(scfg / d / f, wd / f)
            for f in s["files"]:
                link(tc / d / f, wd / f)
            if name == "centrifugal_blade_v86":
                strip_zone_lines(tc / d / "su2mesh.su2", wd / "su2mesh_v86.su2")
            cap = a.mini_iter if a.mini else s["cap"]
            key = "OUTER_ITER" if s["mz"] else "ITER"
            freq = "SCREEN_WRT_FREQ_OUTER" if s["mz"] else "SCREEN_WRT_FREQ_INNER"
            keys = {**s["set"], key: cap, freq: 1 if a.mini else 10,
                    "OUTPUT_WRT_FREQ": max(cap, 1), "OUTPUT_FILES": "(RESTART)"}
            if s["mz"]:
                keys["HISTORY_WRT_FREQ_OUTER"] = 1
            rewrite_cfg(wd / cfg, wd / ("run_" + cfg), keys, s.get("drop", ()))
            np_ = min(s["np"], 2) if a.mini else s["np"]
            tasks.append(Task(tag, "scratch", wd, "run_" + cfg, np_, builds[bl], a.scratch_timeout_s,
                              dict(case=name, build=bl, rep=rep, cap=cap, res=s["res"], target=s["target"],
                                   about=s["about"])))
    return tasks


def evaluate(t: Task, out_dir: Path) -> dict:
    log = (t.wd / "su2.log").read_text(encoding="utf-8", errors="replace")
    rows = screen_rows(log)
    res = {"task": t.name, "kind": t.kind, "status": t.status, "rc": t.proc.returncode if t.proc else None,
           "np": t.np, "wall_s": round(time.monotonic() - t.t0, 1) if t.t0 else None,
           "exit_success": "Exit Success" in log, "nan": ("nan" in log.lower() and "diverged" in log.lower()),
           **{k: v for k, v in t.meta.items() if k not in ("ref", "res", "target")}}
    if t.kind == "replay":
        res["check"] = replay_check(rows, t.meta["it"], t.meta["ref"], 1e-5, t.meta["n_phys"])
    else:
        res["residuals"] = residual_metrics(rows, t.meta["res"])
        if rows and res["wall_s"]:
            res["s_per_iter"] = round(res["wall_s"] / max(rows[-1][0] + 1, 1), 4)
        tgt = {}
        for j, (nm, ref) in t.meta["target"].items():
            if rows and len(rows[-1]) > j + 1:
                v = rows[-1][j + 1]
                tgt[nm] = {"last": v, "ref_converged": ref, "rel_dev": abs(v - ref) / abs(ref)}
        if tgt:
            res["vs_converged_restart"] = tgt
        hist = {}
        for csvp in sorted(t.wd.glob("*.csv")):
            hist[csvp.name] = history_metrics(csvp)
        res["history"] = hist
        r = res["residuals"]["cols"]
        drops = [c["drop_orders"] for c in r.values()] if r else []
        res["converged_4_orders"] = bool(drops) and min(drops) >= 4 and not res["nan"]
    dst = out_dir / "logs"
    dst.mkdir(parents=True, exist_ok=True)
    with open(t.wd / "su2.log", "rb") as fi, gzip.open(dst / f"{t.name}.log.gz", "wb") as fo:
        shutil.copyfileobj(fi, fo)
    for csvp in t.wd.glob("*.csv"):
        with open(csvp, "rb") as fi, gzip.open(dst / f"{t.name}__{csvp.name}.gz", "wb") as fo:
            shutil.copyfileobj(fi, fo)
    for c in t.wd.glob("run_*.cfg"):
        shutil.copy(c, dst / f"{t.name}__{c.name}")
    return res


def run_all(tasks: list, cores: int, out_dir: Path, deadline_s: float) -> list:
    queue, running, results = list(tasks), [], []
    t_end = time.monotonic() + deadline_s
    summary_path = out_dir / "etalon_step0_summary.json"
    while queue or running:
        while queue and sum(t.np for t in running) + queue[0].np <= cores and time.monotonic() < t_end:
            t = queue.pop(0)
            t.start()
            running.append(t)
            print(f"[старт] {t.name} np={t.np}", flush=True)
        if queue and time.monotonic() >= t_end:
            for t in queue:
                results.append({"task": t.name, "kind": t.kind, "status": "not_started_deadline", **{
                    k: v for k, v in t.meta.items() if k not in ("ref", "res", "target")}})
            queue = []
        for t in list(running):
            if t.poll():
                running.remove(t)
                results.append(evaluate(t, out_dir))
                print(f"[конец] {t.name} {t.status} rc={t.proc.returncode}", flush=True)
                summary_path.write_text(json.dumps({"partial": True, "results": results}, ensure_ascii=False,
                                                   indent=1), encoding="utf-8")
        time.sleep(2)
    return results


def verdict(results: list) -> dict:
    rep = [r for r in results if r.get("kind") == "replay" and "check" in r]
    scr = [r for r in results if r.get("kind") == "scratch"]
    v = {"replay_total": len(rep), "replay_pass_tol_1e-5": sum(1 for r in rep if r["check"].get("pass_tol")),
         "replay_found": sum(1 for r in rep if r["check"].get("found")),
         "replay_phys_cols_ok_rel_1e-5": sum(1 for r in rep if r["check"].get("phys_cols_max_rel_delta", 1) <= 1e-5),
         "scratch_converged_4_orders": {r["task"]: r.get("converged_4_orders") for r in scr}}
    jones = [r for r in scr if r.get("case") == "jones" and r.get("vs_converged_restart")]
    v["jones_vs_restart_rel_dev_max"] = {r["task"]: max(x["rel_dev"] for x in r["vs_converged_restart"].values())
                                         for r in jones}
    return v


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tc-dir", required=True, help="su2code/TestCases (тег v8.6.0): папка turbomachinery")
    ap.add_argument("--su2-tc-dir", required=True, help="SU2 (тег v8.6.0): TestCases/turbomachinery (cfg)")
    ap.add_argument("--su2", action="append", required=True, help="метка=путь SU2_CFD, можно несколько (native=…, sky=…)")
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--cores", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--only", default="", help="через запятую: имена случаев или задач")
    ap.add_argument("--replay-timeout-s", type=float, default=1600.0, help="как timeout регрессии SU2")
    ap.add_argument("--scratch-timeout-s", type=float, default=7200.0)
    ap.add_argument("--deadline-s", type=float, default=8400.0, help="после него новые задачи не запускаются")
    ap.add_argument("--scratch-all-builds", action="store_true", help="расчёты с нуля на каждой сборке, а не только на первой")
    ap.add_argument("--jones-rep2", action="store_true", help="второй расчёт Jones с нуля на первой сборке (повторяемость)")
    ap.add_argument("--mini", action="store_true", help="проверка цепочки: mini-iter итераций, np <= 2")
    ap.add_argument("--mini-iter", type=int, default=20)
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    tasks = build_tasks(a)
    tasks.sort(key=lambda t: (t.kind != "scratch", -t.np))  # долгие расчёты с нуля — первыми
    t0 = time.time()
    results = run_all(tasks, a.cores, out, a.deadline_s)
    summ = {"about": "Шаг 0 лестницы доверия SU2: эталоны TestCases/turbomachinery v8.6.0 на этой машине",
            "testcases_tag": TC_TAG, "testcases_commit": TC_COMMIT, "builds": dict(b.split("=", 1) for b in a.su2),
            "cores": a.cores, "mini": a.mini, "wall_s": round(time.time() - t0, 1),
            "verdict": verdict(results), "results": results}
    (out / "etalon_step0_summary.json").write_text(json.dumps(summ, ensure_ascii=False, indent=1), encoding="utf-8")
    print(json.dumps(summ["verdict"], ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
