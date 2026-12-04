#!/usr/bin/env python3
"""Сеточная сходимость coarse -> medium на победителе перебора SU2 v3 (решение владельца 04.12.2026, второе окно:
счёт на сетке medium — параллельно с полным L3; routes/gtu/README.md). Единственная независимая проверка, что
дисбаланс расхода 0,52–1,08 % у сошедшихся расчётов первого порядка (прогон 7edd) — погрешность расхода на грубой сетке,
а не ошибка постановки (su2_v3_verdict.json, fitness.fixes п. 5).

Постановка — блок l3_setup вердикта (c06: SST, первый порядок, разгон slow_n2, релаксация Giles 0,1, CFL 5 -> 30,
10 сечений, потолок 15 000 итераций, останов SU2 по −10, критерии v3.1), доля давления выхода 0,75 (как в 7edd), колёса
перебора 7edd — KV-3 ступень 1 и core130. Сетка — семейство bl (bl_build.py): coarse — тетраэдры impeller.py coarse +
слой 10 мкм x 1,2 x 15 (как 7edd, md5 core130 f4ac7c84…, KV-3 1cf09224…), medium — тетраэдры impeller.py medium + слой
refine_layer (6,03 мкм x 1,1207 x 24: та же толщина 0,72 мм, шаг по нормали мельче в 1,657 раза по всей толщине — как
тетраэдры, 5/3 и 12/7); зазор 0, слой на лопатке и втулке, один поток. На машину — одно колесо: medium и coarse-повтор
параллельно (coarse — np 8, как повтор 1 перебора 7edd: тот же тип машины и np — история побитно, D25).

  python3 grid_medium.py mesh  --wheel core130 --level medium --out DIR
  python3 grid_medium.py one   --wheel core130 --level medium --mesh-dir DIR --np 53 --time-limit T --work W --out O
  python3 grid_medium.py pack  --wheel core130 --runs medium:53,coarse:8 --setup V --setup-sha H --pfrac 0.75 \\
                               --time-limit T --job-max-min M --work W --out O [--su2-src /opt/SU2-src]
  python3 grid_medium.py merge --in DIR [DIR ...] --setup V --ref aws/su2_factorial_v3_<…>-7edd.json \\
                               --expect kv3_stage1,core130 --out FILE
  python3 grid_medium.py report --in FILE          # таблица сравнения по готовому итогу merge

Коды pack: 4 — sha256 постановки не совпал с заданным в задаче (не та ветка), 3 — сетка не построена, 2 — нет
grid_point.json у части уровней, 0 — оба уровня записаны (сошлись они или нет — в записи).

Уровень сетки. factorial_su2.cmd_one и cmd_mesh знают только coarse (имена файлов passage_<case>_coarse.su2): код
перебора 7edd и пробы L3 не меняется (его sha256 закреплены в задачах пробы), поэтому уровень подставляется здесь —
level_patch на время вызова cmd_one меняет уровень в run_case.mesh_paths и в аргументах sweep_ramp.main; шаги SU2
(подпроцессы factorial_su2.py rc) получают уровень из ctx sweep_ramp и ищут сетку medium сами.

Критерий «дисбаланс — погрешность сетки» (GRID_RULE, принят до счёта, а не по итогу): наблюдаемый порядок
p = ln(I_coarse/I_medium)/ln r; r — по узлам сеток (Celik и др., 2008: h = (V/N)^(1/3)) и по областям (r_measures: узлы,
тетраэдры, стенка, шаг слоя у стенки и на его границе; у сеток узла 1,51–1,66 core130 и 1,63–1,66 KV-3). Вывод — только
если он один на всём диапазоне r. Колесо: not_checked — нет уровня, разные граничные условия, сгущение какой-то области
< 1,3 или хоть один уровень не сошёлся по v3.1 (всё, кроме порога дисбаланса); inconclusive — знак дисбаланса сменился
(оба > 0,1 %); grid_error — p >= 0,5 при наибольшем r (половина формального первого порядка: отношение <= 0,777);
not_grid_error — p < 0,2 при наименьшем r (отношение > 0,92 core130 и 0,907 KV-3: дисбаланс от сетки почти не зависит
или растёт); между — inconclusive. Прогон: grid_error — у всех колёс; not_grid_error — хоть у одного. «≤ 0,5 %» и
«уменьшение ≥ 2 раз» — справочные флаги: первый у KV-3 (coarse 0,52 %) выполняется почти без изменения дисбаланса,
второй требует p >= 1,37–1,67, быстрее формального первого порядка. Довод до счёта — prior_evidence (второй порядок
KV-3 на той же сетке coarse — дисбаланс 0,037–0,060 %). Числа — оценка модели.
"""
from __future__ import annotations

import os
import sys

if len(sys.argv) > 1 and sys.argv[1] == "mesh":
    # сетка побитно повторяется только в один поток (Gmsh и BLAS) — как factorial_su2 mesh
    for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[_k] = "1"

import argparse  # noqa: E402
import contextlib  # noqa: E402
import glob  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import shutil  # noqa: E402
import signal  # noqa: E402
import subprocess  # noqa: E402
import time  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
GEOM = os.path.normpath(os.path.join(HERE, "..", "geom"))
REL = "routes/gtu/platform/su2"
VERDICT = os.path.join(HERE, "su2_v3_verdict.json")
REF_7EDD = os.path.join(HERE, "aws", "su2_factorial_v3_20261204T031346Z-7edd.json")
LEVELS = ("coarse", "medium")
REP = 1                      # метка расчёта как у повтора 1 перебора 7edd (run_label: c06_<колесо>_r1)
WALLS = "blade,hub"

# Критерий принят до счёта (README, раздел «Сетка medium на победителе»): пороги — здесь, не из документации SU2.
GRID_RULE = {
    "r": ("r = (N_medium / N_coarse)^(1/3), N — узлы сеток (Celik и др., 2008, J. Fluids Eng. 130: h = (V/N)^(1/3)); "
          "вердикт — на всём диапазоне r по областям (r_measures: узлы, тетраэдры, стенка ^(1/2), шаг слоя у стенки и "
          "на его границе): grid_error — p >= p_confirm при наибольшем r, not_grid_error — p < p_refute при наименьшем"),
    "r_min": 1.3,             # Celik и др.: r > 1,3 — иначе погрешность сетки не отделить от прочего (у каждой области)
    "p_formal": 1.0,          # первый порядок (MUSCL_FLOW= NO у c06)
    "p_confirm": 0.5,         # grid_error: дисбаланс убывает не медленнее половины формального порядка
    "p_refute": 0.2,          # not_grid_error: убывает медленнее пятой части формального порядка (или растёт)
    "gci_fs": 3.0,            # GCI Роуча по двум сеткам — коэффициент запаса 3 (оценка, справочно)
    "bc_rel_tol": 1e-6,       # давление выхода и частота у уровней одни и те же (иначе сравнение не о сетке)
    "repeat_rel_tol": 1e-3,   # coarse-повтор против 7edd: π и η в 0,1 % (criteria_v3.CRIT['repeat_cross_rel'])
    "info_abs_imb": 0.005,    # справочно: дисбаланс medium <= 0,5 % (порог v3)
    "info_ratio": 0.5,        # справочно: medium / coarse <= 1/2
    "sign_floor": 1e-3,       # смена знака дисбаланса — если оба |значения| >= 0,1 % (criteria_v3 m_in_range_rel_max):
                              # ниже — в пределах разброса расхода, который v3.1 признаёт сошедшимся
}
CONV_KEYS = ("no_nan", "base_reached", "pr_eta_physical", "residual_converged", "residual_not_growing", "eta_stable",
             "pr_stable", "inflow_stable")          # обязательно True; field_physical и outflow_stable — если проверены


def _fin(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def sha256(path: str) -> str:
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def load_setup(path: str) -> dict:
    s = (json.load(open(path, encoding="utf-8")) or {}).get("l3_setup")
    if not s or not s.get("levels") or not s.get("combo"):
        raise SystemExit(f"{path}: нет блока l3_setup (постановка победителя не выбрана)")
    return s


def _mods():
    if GEOM not in sys.path:
        sys.path.insert(0, GEOM)
    import factorial_su2 as FS  # noqa: E402
    return FS


# ----------------------------------------------------------------------------------------------- сетка
def refine_layer(h1: float, growth: float, layers: int, r_target: float) -> dict:
    """Систематическое сгущение призматического слоя (Celik и др., 2008; ASME V&V 20 — все области в одно число раз): та же
    толщина T, рост g_m = g^(n/n_m), первый шаг h1_m = h1 (g_m − 1)/(g − 1). Тогда шаг по нормали на расстоянии y от
    стенки (h1 + (g − 1) y у coarse, h1_m + (g_m − 1) y у medium) меньше в одно и то же число раз r_layer = (g − 1)/(g_m − 1)
    по всей толщине — и у стенки, и у тетраэдров. n_m — целое, при котором r_layer ближе всего к r_target (по логарифму).
    Слой bl_inflate.LEVEL_BL['medium'] (5 мкм x 1,2 x 20) этому не отвечает: у стенки он мельче в 2 раза, на внешней
    границе слоя coarse — в 1,03 раза (ревью 04.12), поэтому medium здесь — свой."""
    if not (h1 > 0 and growth > 1 and layers >= 1 and r_target > 1):
        raise SystemExit(f"слой {h1}, {growth}, {layers}, r {r_target}: нужно h1 > 0, рост > 1, r > 1")
    best = None
    for n in range(layers + 1, 4 * layers + 1):
        gm = growth ** (layers / n)
        r = (growth - 1.0) / (gm - 1.0)
        d = abs(math.log(r / r_target))
        if best is None or d < best[0]:
            best = (d, n, gm, r)
    _, n, gm, r = best
    return {"h1": h1 * (gm - 1.0) / (growth - 1.0), "growth": gm, "layers": n, "r_layer": r}


def tet_size_ratio(level: str) -> dict:
    """Сгущение тетраэдров impeller.py coarse -> level по заданным размерам (доли b2): h0, hb и их среднее геометрическое."""
    import impeller as IMP  # noqa: E402
    c, m = IMP.LEVELS["coarse"], IMP.LEVELS[level]
    h0, hb = c["h0"] / m["h0"], c["hb"] / m["hb"]
    return {"h0": h0, "hb": hb, "mean": math.sqrt(h0 * hb)}


def mesh_params(level: str) -> dict:
    """Параметры сетки семейства bl уровня level: тетраэдры impeller.LEVELS[level]; слой у coarse — как сетка bl перебора
    v3 (factorial_su2.MESH_LEVELS['bl'], 10 мкм x 1,2 x 15), у medium — refine_layer слоя coarse с r_target = среднему
    геометрическому сгущения тетраэдров (h0 5/3, hb 12/7): 6,03 мкм x 1,1207 x 24, та же толщина 0,72 мм, шаг по нормали
    мельче в 1,657 раза по всей толщине; зазор 0, стенки лопатка и втулка."""
    FS = _mods()
    import impeller as IMP  # noqa: E402
    if level not in LEVELS:
        raise SystemExit(f"уровень {level!r}: есть {LEVELS}")
    b = FS.MESH_LEVELS["bl"]["build"]
    lay = {"h1": float(b["h1"]), "growth": float(b["growth"]), "layers": int(b["layers"])}
    extra = {}
    if level != "coarse":
        rt = tet_size_ratio(level)
        ref = refine_layer(lay["h1"], lay["growth"], lay["layers"], rt["mean"])
        lay = {k: ref[k] for k in ("h1", "growth", "layers")}
        extra = {"r_layer": ref["r_layer"], "r_tet_size": rt, "layer_rule": "refine_layer(слой coarse, r_tet_size.mean)"}
    tet = IMP.LEVELS[level]
    thick = lay["h1"] * (lay["growth"] ** lay["layers"] - 1) / (lay["growth"] - 1)
    return {"kind": "bl", "level": level, "impeller_level": level, "h0_b2": tet["h0"], "hb_b2": tet["hb"],
            **lay, "thickness_m": thick, "gap": 0.0, "walls": WALLS, **extra}


def bl_argv(wheel: str, level: str, out: str) -> list:
    """Аргументы bl_build.main; у coarse — ровно как factorial_su2.cmd_mesh для сетки bl (та же сетка, что в 7edd)."""
    FS = _mods()
    p = mesh_params(level)
    return ["--case", FS.WHEELS[wheel]["bl_case"], "--level", level, "--out", out, "--gap", "0", "--walls", WALLS,
            "--h1", repr(p["h1"]), "--growth", repr(p["growth"]), "--layers", str(p["layers"]), "--threads", "1"]


def cmd_mesh(a) -> int:
    """Сетка bl уровня a.level в a.out (passage_<case>_<level>.su2, impeller_<case>_<level>.json) и mesh_info.json
    (как factorial_su2.cmd_mesh: md5, узлы, построение; плюс уровень и узлы тетраэдрической основы)."""
    FS = _mods()
    import bl_build as B  # noqa: E402
    import run_case as RC  # noqa: E402
    w = FS.WHEELS[a.wheel]
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()
    rc = B.main(bl_argv(a.wheel, a.level, a.out))
    if rc:
        return rc
    su2, js = RC.mesh_paths(w["case"], a.level, a.out)
    if not (os.path.isfile(su2) and os.path.isfile(js)):
        print(f"нет сетки {su2} или {js}", file=sys.stderr)
        return 3
    h = hashlib.md5()
    with open(su2, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    hdr = RC.read_mesh_header(su2)
    rep_p = os.path.join(a.out, f"bl_report_{w['case']}_{a.level}.json")
    rep = json.load(open(rep_p, encoding="utf-8")) if os.path.isfile(rep_p) else {}
    blr = rep.get("bl") or {}
    info = {"wheel": a.wheel, "mesh": f"bl_{a.level}", "level": a.level, "build": mesh_params(a.level),
            "file": os.path.basename(su2), "md5": h.hexdigest(), "bytes": os.path.getsize(su2),
            "NPOIN": hdr.get("NPOIN"), "NELEM": hdr.get("NELEM"), "markers": hdr.get("markers"),
            "tet_nodes": (rep.get("base") or {}).get("nodes"), "wall_nodes": blr.get("wall_nodes"),
            "prisms": blr.get("prisms"), "tets": blr.get("tets"),
            "first_layer_median_yplus": (blr.get("y_plus") or {}).get("first_layer_median_yplus"),
            "seconds": round(time.time() - t0, 1), "threads": 1}
    with open(os.path.join(a.out, "mesh_info.json"), "w", encoding="utf-8") as f:
        json.dump(info, f, ensure_ascii=False, indent=1)
    print(f"[mesh] {a.wheel} {a.level}: узлов {info['NPOIN']} (тетраэдры {info['tet_nodes']}), md5 {info['md5']}, "
          f"{info['seconds']} с", flush=True)
    return 0


# ----------------------------------------------------------------------------------------------- один расчёт
def relevel_argv(argv: list, level: str) -> list:
    argv = list(argv)
    i = argv.index("--level")
    argv[i + 1] = level
    return argv


@contextlib.contextmanager
def level_patch(level: str):
    """На время вызова factorial_su2.cmd_one: run_case.mesh_paths берёт сетку уровня level (cmd_one зовёт его с
    "coarse"), sweep_ramp.main получает --level level (оттуда уровень уходит в ctx и в аргументы шагов SU2 —
    подпроцессов factorial_su2.py rc -> run_case, которые ищут сетку сами). У coarse подмена ничего не меняет."""
    import run_case as RC  # noqa: E402
    import sweep_ramp as SW  # noqa: E402
    orig_paths, orig_main = RC.mesh_paths, SW.main

    def paths(case, _level, geom_out=None):
        return orig_paths(case, level, geom_out)

    def main(argv=None):
        return orig_main(relevel_argv(argv, level))
    RC.mesh_paths, SW.main = paths, main
    try:
        yield
    finally:
        RC.mesh_paths, SW.main = orig_paths, orig_main


def point_design(setup: dict, pfrac: float) -> dict:
    """План одной точки для factorial_su2.cmd_one: сочетание постановки (имя — как в переборе 7edd: стратегия та же),
    нагрузка базы pfrac, потолок итераций постановки, лёгкая нагрузка лестницы — умолчание перебора."""
    FS = _mods()
    return {"version": 3, "about": f"сеточная сходимость: постановка {setup['combo']}, pfrac {pfrac:g}",
            "run": {"base_load": float(pfrac), "iter_cap": int(setup["iter_cap"]), "light_load": FS.LIGHT_LOAD},
            "combos": {setup["combo"]: {"levels": dict(setup["levels"]), "builder": "v3"}}}


def point_label(wheel: str, level: str) -> str:
    FS = _mods()
    return f"{FS.WHEELS[wheel]['short']}_{level}"


def point_record(wheel: str, level: str, np_: int, pfrac: float, mj: dict, minfo: dict, fact: dict | None,
                 v31: dict | None, summ: dict | None) -> dict:
    """Итог уровня: вердикт v3.1 и его флаги, числа для v31_from_numbers (второй способ в merge), π и η (свои и SU2),
    расходы, дисбаланс (средний за окно и со знаком по последней строке), сетка, время и C (мкс на узел·итерацию·процесс)."""
    vals = dict((v31 or {}).get("values") or {})
    tc = ((fact or {}).get("task_criteria") or {}).get("values") or {}
    m_in, m_out = vals.get("m_in_last"), vals.get("m_out_last")
    it, sec, npoin = (fact or {}).get("iters_total"), (fact or {}).get("seconds_total"), minfo.get("NPOIN")
    c_us = (sec / it * np_ / npoin * 1e6) if all(_fin(x) and x > 0 for x in (it, sec, npoin)) else None
    return {"wheel": wheel, "level": level, "np": np_, "pfrac": pfrac, "label": point_label(wheel, level),
            "mesh": {k: minfo.get(k) for k in ("mesh", "level", "NPOIN", "NELEM", "md5", "tet_nodes", "wall_nodes",
                                                 "prisms", "tets", "build", "first_layer_median_yplus")},
            "p_out_Pa": (summ or {}).get("p_base_target"),
            "omega_rad_s": ((mj.get("su2") or {}).get("rotation_rate_rad_s") or [None, None, None])[2],
            "m_passage_1d": (mj.get("su2") or {}).get("mass_flow_passage_kg_s"),
            "verdict_v31": (v31 or {}).get("verdict", "error"), "failed_v31": (v31 or {}).get("failed"),
            "criteria_v31": (v31 or {}).get("criteria"), "verdict_v3": (v31 or {}).get("v3_verdict"),
            "v31_numbers": {k: v for k, v in vals.items() if k not in ("m_in_last", "m_out_last")},
            "verdict_sweep": (fact or {}).get("verdict"), "verdict_step": (fact or {}).get("verdict_step"),
            "pr_tt": vals.get("pr_last"), "eta_tt": vals.get("eta_last"),
            "PRTT_su2": tc.get("PRTT_su2"), "TotTotEff_su2": tc.get("TotTotEff_su2"),
            "imbalance_mean": vals.get("imbalance_mean"),
            "imbalance_signed_last": ((m_in + m_out) / m_in) if _fin(m_in) and _fin(m_out) and m_in else None,
            "m_in_passage": m_in, "m_out_passage": m_out, "rho_last": vals.get("rho_last"),
            "drop_from_base_ref": vals.get("drop_from_base_ref"), "su2_floor": (v31 or {}).get("su2_floor"),
            "iters_total": it, "seconds_total": sec, "C_us": c_us, "base_iters": vals.get("base_iters"),
            "iter_cap_hit": (fact or {}).get("iter_cap_hit"), "stopped_by_time": (fact or {}).get("stopped_by_time"),
            "field_bad_frac": ((fact or {}).get("field") or {}).get("bad_frac"),
            "digest": ((fact or {}).get("digest") or {}).get("combined"),
            "su2_cfd_md5": ((fact or {}).get("env") or {}).get("su2_cfd_md5"),
            "itype": (fact or {}).get("itype")}


def cmd_one(a) -> int:
    import criteria_v3 as C3  # noqa: E402
    import run_case as RC  # noqa: E402
    FS = _mods()
    setup = load_setup(a.setup)
    os.makedirs(a.work, exist_ok=True)
    os.makedirs(a.out, exist_ok=True)
    dpath = os.path.join(a.out, "point_design.json")
    with open(dpath, "w", encoding="utf-8") as f:
        json.dump(point_design(setup, a.pfrac), f, ensure_ascii=False, indent=1)
    ns = argparse.Namespace(design=dpath, combo=setup["combo"], wheel=a.wheel, rep=REP, mesh_dir=a.mesh_dir, np=a.np,
                            mpi_args=a.mpi_args, time_limit=a.time_limit, iter_cap=int(setup["iter_cap"]),
                            job_max_min=a.job_max_min, reserve_s=a.reserve_s, mini_iter=a.mini_iter,
                            su2_src=a.su2_src, work=a.work, out=a.out)
    with level_patch(a.level):
        rc = FS.cmd_one(ns)
    _, js = RC.mesh_paths(FS.WHEELS[a.wheel]["case"], a.level, a.mesh_dir)
    mj = json.load(open(js, encoding="utf-8"))
    mi_p = os.path.join(a.mesh_dir, "mesh_info.json")
    minfo = json.load(open(mi_p, encoding="utf-8")) if os.path.isfile(mi_p) else {}
    fp, sp = os.path.join(a.out, "fact_record.json"), os.path.join(a.out, "sweep_summary.json")
    fact = json.load(open(fp, encoding="utf-8")) if os.path.isfile(fp) else None
    summ = json.load(open(sp, encoding="utf-8")) if os.path.isfile(sp) else None
    v31 = None
    if summ is not None:
        try:
            strat = json.load(open(os.path.join(a.out, "strategy.json"), encoding="utf-8"))
            pr_1d = float(mj["d1"]["PR"]) if (mj.get("d1") or {}).get("PR") else None
            v31 = C3.evaluate_run_v31(a.out, pr_1d, (fact or {}).get("field"), summ, strat)
        except (OSError, ValueError, KeyError) as e:
            v31 = {"verdict": "error", "error": f"{type(e).__name__}: {e}"}
    rec = point_record(a.wheel, a.level, a.np, a.pfrac, mj, minfo, fact, v31, summ)
    rec["cmd_one_exit"] = rc
    with open(os.path.join(a.out, "grid_point.json"), "w", encoding="utf-8") as f:
        json.dump(rec, f, ensure_ascii=False, indent=1)
    print(f"[point] {a.wheel} {a.level}: v3.1 {rec['verdict_v31']}, дисбаланс {rec['imbalance_mean']}, π {rec['pr_tt']}, "
          f"η {rec['eta_tt']}, m {rec['m_in_passage']}, итераций {rec['iters_total']}", flush=True)
    return 0 if fact is not None else 5


# ----------------------------------------------------------------------------------------------- сравнение
def converged_wo_imbalance(pt: dict) -> tuple:
    """Уровень сошёлся по v3.1 без порога дисбаланса: CONV_KEYS — True; field_physical и outflow_stable — не False."""
    c = pt.get("criteria_v31") or {}
    bad = [k for k in CONV_KEYS if c.get(k) is not True]
    bad += [k for k in ("field_physical", "outflow_stable") if c.get(k) is False]
    return (not bad, bad)


def _rel(a, b):
    return (a - b) / b if _fin(a) and _fin(b) and b else None


def r_measures(mc: dict, mm: dict) -> dict:
    """Сгущение coarse -> medium по областям сетки (ревью 04.12: r зависит от области — вердикт не должен зависеть от
    выбора): узлы всей сетки и тетраэдрической основы — (N_m/N_c)^(1/3), узлы стенки — ^(1/2), шаг слоя по нормали
    у стенки (h1_c/h1_m) и на внешней границе более тонкого слоя (h1 + (g − 1) T); None — нет данных."""
    out = {}
    for key, k, e in (("nodes", "NPOIN", 3), ("tet_nodes", "tet_nodes", 3), ("wall_nodes", "wall_nodes", 2)):
        a, b = mc.get(k), mm.get(k)
        out[key] = (b / a) ** (1.0 / e) if _fin(a) and _fin(b) and a > 0 and b > 0 else None
    bc, bm = mc.get("build") or {}, mm.get("build") or {}
    if all(_fin(x.get(k)) and x[k] > 0 for x in (bc, bm) for k in ("h1", "growth", "thickness_m")):
        t = min(bc["thickness_m"], bm["thickness_m"])
        out["layer_wall"] = bc["h1"] / bm["h1"]
        out["layer_top"] = (bc["h1"] + (bc["growth"] - 1.0) * t) / (bm["h1"] + (bm["growth"] - 1.0) * t)
    else:
        out["layer_wall"] = out["layer_top"] = None
    return out


def compare_wheel(pts: dict, rule: dict | None = None) -> dict:
    """Сравнение уровней одного колеса (pts: {'coarse': grid_point, 'medium': grid_point}) и вердикт колеса по
    GRID_RULE: r по областям (r_measures; вывод — на всём диапазоне r), наблюдаемый порядок дисбаланса, смена знака,
    изменения π, η и расхода medium против coarse, GCI (оценка)."""
    g = dict(GRID_RULE, **(rule or {}))
    c, m = pts.get("coarse"), pts.get("medium")
    out = {"levels": sorted(pts), "rule": {k: g[k] for k in ("r_min", "p_formal", "p_confirm", "p_refute", "sign_floor")}}
    if not c or not m:
        out.update(verdict="not_checked", reasons=["нет точки " + " и ".join(x for x in LEVELS if not pts.get(x))])
        return out
    reasons, notes = [], []
    mc, mm = c.get("mesh") or {}, m.get("mesh") or {}
    nc, nm = mc.get("NPOIN"), mm.get("NPOIN")
    rm = r_measures(mc, mm)
    r = rm["nodes"]
    known = [x for x in rm.values() if x is not None]
    r_lo, r_hi = (min(known), max(known)) if known else (None, None)
    out["nodes"] = {"coarse": nc, "medium": nm, "ratio": (nm / nc) if r else None, "r": r, "r_tet": rm["tet_nodes"]}
    out["r"] = {"measures": rm, "lo": r_lo, "hi": r_hi, "headline": "nodes"}
    if r is None:
        reasons.append("узлы сеток неизвестны — r не посчитать")
    elif r_lo < g["r_min"]:
        reasons.append(f"r по областям {r_lo:.3g}–{r_hi:.3g}: где-то меньше {g['r_min']} — сгущение мало или "
                       "неоднородно, погрешность сетки не отделить")
    dp, dw = _rel(m.get("p_out_Pa"), c.get("p_out_Pa")), _rel(m.get("omega_rad_s"), c.get("omega_rad_s"))
    same_bc = dp is not None and dw is not None and abs(dp) <= g["bc_rel_tol"] and abs(dw) <= g["bc_rel_tol"]
    out["same_bc"] = {"ok": same_bc, "p_out_rel": dp, "omega_rel": dw}
    if not same_bc:
        reasons.append("давление выхода или частота у уровней разные — сравнение не о сетке")
    conv = {}
    for lv, pt in (("coarse", c), ("medium", m)):
        ok, bad = converged_wo_imbalance(pt)
        conv[lv] = {"ok": ok, "not_met": bad, "verdict_v31": pt.get("verdict_v31")}
        if not ok:
            reasons.append(f"{lv}: не сошёлся по v3.1 ({', '.join(bad)}) — итерационную погрешность не отделить")
    out["converged"] = conv
    ic, im = c.get("imbalance_mean"), m.get("imbalance_mean")
    imb = {"coarse": ic, "medium": im, "signed_last": {"coarse": c.get("imbalance_signed_last"),
                                                       "medium": m.get("imbalance_signed_last")}}
    p_obs = ratio = p_lo = p_hi = None
    if not (_fin(ic) and ic > 0 and _fin(im) and im >= 0):
        reasons.append("дисбаланс не посчитан (окно базы неполно или течение на выходе обратное)")
    else:
        ratio = im / ic

        def p_at(rr):
            return (math.log(ic / im) / math.log(rr)) if im > 0 else math.inf
        p_obs = p_at(r) if r and r > 1 else None
        ps = [p_at(x) for x in (r_lo, r_hi) if x and x > 1]
        p_lo, p_hi = (min(ps), max(ps)) if ps else (None, None)
    sc, sm = imb["signed_last"]["coarse"], imb["signed_last"]["medium"]
    same_sign = None if not (_fin(sc) and _fin(sm)) else (sc > 0) == (sm > 0)
    # смена знака считается, только если оба значения выше разброса расхода, который v3.1 ещё признаёт сошедшимся
    sign_flip = bool(same_sign is False and min(abs(sc), abs(sm)) >= g["sign_floor"])
    if sign_flip:
        notes.append(f"знак дисбаланса сменился ({sc:+.4g} -> {sm:+.4g}): сходимость по сетке немонотонна, порядок по двум "
                     "сеткам не определён")
    imb.update(ratio=ratio, p_observed=p_obs, p_range=[p_lo, p_hi], same_sign=same_sign, sign_flip=sign_flip,
               ratio_expected_p1=(1.0 / r) if r else None,
               ratio_expected_p1_range=[1.0 / r_hi, 1.0 / r_lo] if r_lo else None,
               ratio_confirm_max=(r_hi ** -g["p_confirm"]) if r_hi else None,
               ratio_refute_min=(r_lo ** -g["p_refute"]) if r_lo else None,
               info_medium_le_0p5pct=(None if not _fin(im) else im <= g["info_abs_imb"]),
               info_reduction_ge_2x=(None if ratio is None else ratio <= g["info_ratio"]))
    out["imbalance"] = imb
    fs, pf = g["gci_fs"], g["p_formal"]
    den = (r_lo ** pf - 1.0) if r_lo and r_lo > 1 else None          # GCI — по наименьшему r (консервативно)
    qty = {}
    for key, kind in (("pr_tt", "rel"), ("eta_tt", "abs"), ("m_in_passage", "rel"), ("PRTT_su2", "rel"),
                      ("TotTotEff_su2", "abs_pct")):
        vc, vm = c.get(key), m.get(key)
        if not (_fin(vc) and _fin(vm)):
            qty[key] = {"coarse": vc, "medium": vm}
            continue
        eps = (vc - vm) / vm if vm else None
        q = {"coarse": vc, "medium": vm, "rel_change_medium_vs_coarse": (vm - vc) / vc if vc else None,
             "gci_medium_rel": (fs * abs(eps) / den) if (eps is not None and den) else None}
        if kind == "abs":
            q["delta_pp"] = (vm - vc) * 100.0
        elif kind == "abs_pct":
            q["delta_pp"] = vm - vc
        qty[key] = q
    out["quantities"] = qty
    # вывод — только если он один и тот же на всём диапазоне r по областям (p_lo — при r_hi, p_hi — при r_lo)
    if reasons:
        verdict = "not_checked"
    elif sign_flip:
        verdict = "inconclusive"
    elif p_lo is not None and p_lo >= g["p_confirm"]:
        verdict = "grid_error"
    elif p_hi is not None and p_hi < g["p_refute"]:
        verdict = "not_grid_error"
    else:
        verdict = "inconclusive"
    out.update(verdict=verdict, reasons=reasons, notes=notes)
    return out


THEN = {
    "grid_error": ("дисбаланс убывает со сгущением как погрешность сетки первого порядка: порог v3.1 1,5 % на coarse "
                   "обоснован как погрешность расхода точки; числа L3 на coarse несут её (дисбаланс coarse и GCI — "
                   "в итоге); постановка не под подозрением"),
    "not_grid_error": ("дисбаланс от сетки почти не зависит при любом r областей. Это противоречит прогонам второго порядка "
                       "KV-3 c11 и c12 в 7edd (та же сетка coarse и та же постановка выхода Giles: дисбаланс 0,037–0,060 % "
                       "против 0,52 % у c06, prior_evidence): сначала проверить сетку medium (слой, качество, y+) и "
                       "итерационную сходимость medium, затем постановку (Giles на выходе, осреднение расхода маркеров, "
                       "периодичность) — до того, как брать расходы и вердикты v3.1 полного L3"),
    "inconclusive": ("убывание есть, но вывод зависит от выбора r по областям, или знак дисбаланса сменился: двух сеток "
                     "мало — нужна третья (fine); порог 1,5 % остаётся решением владельца без подтверждения сеткой"),
    "not_checked": ("проверка не состоялась (нет уровня, не сошёлся medium или coarse по v3.1, разные граничные "
                    "условия, сгущение какой-то области меньше 1,3): разбор причины, повтор задачи"),
}


def prior_evidence(ref_path: str | None, plan_path: str | None) -> dict:
    """Довод до счёта medium (ревью 04.12, п. 5): строки 7edd второго порядка (limiter не nomuscl) с установившимся
    итогом — дисбаланс, π, η, итог v3 по колёсам. Второй порядок на той же сетке coarse и с той же постановкой выхода даёт
    дисбаланс в разы меньше c06 — это указывает на дискретизацию, но не доказывает: у c11 и c12 турбулентность SA, а не
    SST, релаксация Giles 0,3, а не 0,1, невязка упала лишь до −4,8 (не сошлись по v3.1)."""
    if not (ref_path and plan_path and os.path.isfile(ref_path) and os.path.isfile(plan_path)):
        return {}
    plan = json.load(open(plan_path, encoding="utf-8"))
    rows = json.load(open(ref_path, encoding="utf-8")).get("rows", [])
    out = {}
    for r in rows:
        lv = (plan.get("combos", {}).get(r.get("combo")) or {}).get("levels") or {}
        v = r.get("values_v3") or {}
        if lv.get("limiter") in (None, "nomuscl") or r.get("verdict_v3") not in ("established", "reached_base", "success"):
            continue
        if not _fin(v.get("imbalance_mean")):
            continue
        w = out.setdefault(r["wheel"], {"rows": [], "combos": set(), "levels": {}})
        w["rows"].append({"label": r.get("label"), "verdict_v3": r.get("verdict_v3"), "imbalance_mean": v["imbalance_mean"],
                          "pr_tt": v.get("pr_last"), "eta_tt": v.get("eta_last"), "iters_total": r.get("iters_total")})
        w["combos"].add(r["combo"])
        w["levels"][r["combo"]] = lv
    for w in out.values():
        im = [x["imbalance_mean"] for x in w["rows"]]
        w["imbalance_range"] = [min(im), max(im)]
        w["combos"] = sorted(w["combos"])
    return out


def grid_verdict(wheels: dict, expected: list) -> dict:
    """Вердикт прогона по колёсам: grid_error — у всех ожидаемых; not_grid_error — хоть у одного; иначе not_checked
    (нет колеса или не проверено) или inconclusive."""
    per = {w: (wheels.get(w) or {}).get("compare", {}).get("verdict", "not_checked") for w in expected}
    vs = set(per.values())
    if not per:
        v = "not_checked"
    elif "not_grid_error" in vs:
        v = "not_grid_error"
    elif "not_checked" in vs:
        v = "not_checked"
    elif vs == {"grid_error"}:
        v = "grid_error"
    else:
        v = "inconclusive"
    return {"verdict": v, "per_wheel": per, "then": THEN[v]}


def ref_rows(ref_path: str | None, combo: str) -> dict:
    """Строки перебора 7edd для сочетания combo, повтор 1: π, η, дисбаланс, расход, итерации, np."""
    if not ref_path or not os.path.isfile(ref_path):
        return {}
    d = json.load(open(ref_path, encoding="utf-8"))
    out = {}
    for r in d.get("rows", []):
        if r.get("combo") != combo or int(r.get("rep") or 0) != REP:
            continue
        v = r.get("values_v3") or {}
        out[r["wheel"]] = {"label": r.get("label"), "np": r.get("np"), "itype": r.get("itype"),
                           "mesh_nodes": r.get("mesh_nodes"), "iters_total": r.get("iters_total"),
                           "seconds_total": r.get("seconds_total"), "pr_tt": v.get("pr_last"), "eta_tt": v.get("eta_last"),
                           "m_in_passage": v.get("m_in_last"), "imbalance_mean": v.get("imbalance_mean")}
    return out


def repeat_vs_ref(pt: dict | None, ref: dict | None, tol: float = GRID_RULE["repeat_rel_tol"]) -> dict:
    """coarse-повтор против строки 7edd: identical — итерации и числа совпали (ожидается при том же np и типе, D25);
    within_tol — π и η в 0,1 % (связь medium с вердиктом 7edd); иначе — код, сборка или сетка изменились."""
    if not pt or not ref:
        return {"checked": False}
    keys = ("pr_tt", "eta_tt", "m_in_passage", "imbalance_mean")
    rel = {k: _rel(pt.get(k), ref.get(k)) for k in keys}
    same_iters = pt.get("iters_total") == ref.get("iters_total")
    ident = same_iters and all(x is not None and abs(x) <= 1e-12 for x in rel.values())
    within = all(rel[k] is not None and abs(rel[k]) <= tol for k in ("pr_tt", "eta_tt"))
    return {"checked": True, "ref_label": ref.get("label"), "np_same": pt.get("np") == ref.get("np"),
            "nodes_same": (pt.get("mesh") or {}).get("NPOIN") == ref.get("mesh_nodes"),
            "iters": [pt.get("iters_total"), ref.get("iters_total")], "rel_diff": rel, "identical": ident,
            "within_tol": within}


# ----------------------------------------------------------------------------------------------- пакет машины
_KIDS: list = []


def _forward(signum, frame):  # noqa: ARG001
    for p in _KIDS:
        if p.poll() is None:
            try:
                p.send_signal(signal.SIGTERM)
            except ProcessLookupError:
                pass


def parse_runs(s: str) -> list:
    """'medium:53,coarse:8' -> [('medium', 53), ('coarse', 8)]: уровни без повторов, np >= 1."""
    out = []
    for part in (x.strip() for x in s.split(",") if x.strip()):
        lv, _, n = part.partition(":")
        if lv not in LEVELS or not n.isdigit() or int(n) < 1 or lv in [x for x, _ in out]:
            raise SystemExit(f"--runs {s!r}: нужно УРОВЕНЬ:NP через запятую, уровни {LEVELS} без повторов")
        out.append((lv, int(n)))
    return out


def cmd_pack(a) -> int:
    t0 = time.monotonic()
    if a.setup_sha and sha256(a.setup) != a.setup_sha:
        print(f"постановка {a.setup}: sha256 не совпал с заданным в задаче — ветка не та", file=sys.stderr)
        return 4
    FS = _mods()
    setup = load_setup(a.setup)
    runs = parse_runs(a.runs)
    nproc = int(os.environ.get("NPROC") or os.cpu_count() or 1)
    os.makedirs(a.work, exist_ok=True)
    os.makedirs(a.out, exist_ok=True)
    for sig in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
        signal.signal(sig, _forward)
    summary = {"wheel": a.wheel, "setup_combo": setup["combo"], "setup_sha256": sha256(a.setup), "pfrac": a.pfrac,
               "runs": [{"level": lv, "np": n} for lv, n in runs], "nproc": nproc, "time_limit_s": a.time_limit,
               "job_max_min": a.job_max_min, "mini_iter": a.mini_iter}
    if sum(n for _, n in runs) > nproc:
        summary["warning"] = f"процессов {sum(n for _, n in runs)} больше ядер {nproc}"
    einfo = FS.env_info()
    summary["env"] = einfo
    env_json = os.path.join(a.out, "env_pack.json")
    with open(env_json, "w", encoding="utf-8") as f:
        json.dump(einfo, f, ensure_ascii=False, indent=1)
    with open(os.path.join(a.out, "env.txt"), "a", encoding="utf-8") as f:
        f.write(f"SU2_CFD md5 {einfo['su2_cfd_md5']} ({einfo['su2_cfd']})\nitype {einfo['itype']}\ncpu {einfo['cpu_model']}\n"
                f"OpenBLAS core {einfo['openblas_core']}\n")
    env1 = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    me = os.path.abspath(__file__)
    mesh_dirs = {lv: os.path.join(a.work, "geom", f"{a.wheel}_{lv}") for lv, _ in runs}
    tm = time.monotonic()
    mprocs = []
    for lv, _ in runs:                                   # сетки уровней параллельно, каждая в один поток
        lf = open(os.path.join(a.out, f"mesh_{lv}.log"), "w", encoding="utf-8")
        p = subprocess.Popen([sys.executable, "-u", me, "mesh", "--wheel", a.wheel, "--level", lv, "--out", mesh_dirs[lv]],
                             stdout=lf, stderr=subprocess.STDOUT, env=env1)
        _KIDS.append(p)
        mprocs.append((lv, p, lf))
    mesh_rc = {}
    for lv, p, lf in mprocs:
        mesh_rc[lv] = p.wait()
        lf.close()
    summary["mesh_s"] = round(time.monotonic() - tm, 1)
    summary["mesh_exit"] = mesh_rc
    bad = [lv for lv, rc in mesh_rc.items() if rc or not os.path.isfile(os.path.join(mesh_dirs[lv], "mesh_info.json"))]
    if bad:
        summary.update(error=f"сетка не построена: {bad} (mesh_<уровень>.log)")
        json.dump(summary, open(os.path.join(a.out, "grid_pack_summary.json"), "w", encoding="utf-8"),
                  ensure_ascii=False, indent=1)
        return 3
    summary["mesh_info"] = {}
    for lv, _ in runs:
        os.makedirs(os.path.join(a.out, f"mesh_{lv}"), exist_ok=True)
        for f in glob.glob(os.path.join(mesh_dirs[lv], "*.json")):
            shutil.copy2(f, os.path.join(a.out, f"mesh_{lv}", os.path.basename(f)))
        summary["mesh_info"][lv] = json.load(open(os.path.join(mesh_dirs[lv], "mesh_info.json"), encoding="utf-8"))
    procs = []
    for lv, n in runs:
        lab = point_label(a.wheel, lv)
        cmd = [sys.executable, "-u", me, "one", "--wheel", a.wheel, "--level", lv, "--setup", a.setup,
               "--pfrac", repr(a.pfrac), "--mesh-dir", mesh_dirs[lv], "--np", str(n), "--time-limit", f"{a.time_limit:.0f}",
               "--work", os.path.join(a.work, lab), "--out", os.path.join(a.out, lab)]
        if a.job_max_min:
            cmd += ["--job-max-min", str(a.job_max_min)]
        if a.mini_iter:
            cmd += ["--mini-iter", str(a.mini_iter)]
        if a.su2_src:
            cmd += ["--su2-src", a.su2_src]
        lf = open(os.path.join(a.out, f"{lab}.out"), "w", encoding="utf-8")
        p = subprocess.Popen(cmd, stdout=lf, stderr=subprocess.STDOUT, env=dict(os.environ, GTU_ENV_JSON=env_json))
        _KIDS.append(p)
        procs.append((lv, lab, p, lf))
    exits, pts = {}, {}
    for lv, lab, p, lf in procs:
        exits[lv] = p.wait()
        lf.close()
        shutil.rmtree(os.path.join(a.work, lab), ignore_errors=True)
        rp = os.path.join(a.out, lab, "grid_point.json")
        if os.path.isfile(rp):
            pts[lv] = json.load(open(rp, encoding="utf-8"))
    summary.update(exits=exits, points_written=sorted(pts), compare=compare_wheel(pts),
                   t_total_s=round(time.monotonic() - t0, 1))
    with open(os.path.join(a.out, "grid_pack_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=1)
    cmp_ = summary["compare"]
    print(f"[pack] {a.wheel}: уровни {sorted(pts)}; дисбаланс {cmp_.get('imbalance', {}).get('coarse')} -> "
          f"{cmp_.get('imbalance', {}).get('medium')}; вердикт {cmp_['verdict']}; {summary['t_total_s']} с", flush=True)
    return 0 if len(pts) == len(runs) else 2


# ----------------------------------------------------------------------------------------------- сводка прогона
def _points_of(pack_dir: str) -> dict:
    pts = {}
    for p in sorted(glob.glob(os.path.join(pack_dir, "*", "grid_point.json"))):
        d = json.load(open(p, encoding="utf-8"))
        pts[d.get("level")] = d
    return pts


def merge(inputs: list, setup: str | None, ref: str | None, expected: list) -> dict:
    """Итог прогона: по каждой папке задачи — grid_point.json уровней; вердикт v3.1 уровня пересчитывается по его числам
    (criteria_v3.v31_from_numbers — второй способ) и сравнение колеса — по точкам, а не берётся из сводки пакета; sha256
    постановки, на которой считал пакет, сверяется с --setup; coarse-повтор — со строкой 7edd (--ref)."""
    import criteria_v3 as C3  # noqa: E402
    combo = load_setup(setup)["combo"] if setup else None
    setup_sha = sha256(setup) if setup else None
    refs = ref_rows(ref, combo) if combo else {}
    wheels, problems = {}, []
    for d in inputs:
        for ps in sorted(glob.glob(os.path.join(d, "**", "grid_pack_summary.json"), recursive=True)):
            pk = json.load(open(ps, encoding="utf-8"))
            w = pk.get("wheel")
            pts = _points_of(os.path.dirname(ps))
            for lv, pt in pts.items():
                n = pt.get("v31_numbers") or {}
                v2 = C3.v31_from_numbers(n)["verdict"] if n else None
                if v2 != pt.get("verdict_v31"):
                    problems.append(f"{w} {lv}: вердикт v3.1 точки {pt.get('verdict_v31')} != пересчёт по числам {v2}")
            cmp_ = compare_wheel(pts)
            rec = pk.get("compare") or {}
            same = (rec.get("verdict") == cmp_.get("verdict")
                    and (rec.get("imbalance") or {}).get("p_observed") == (cmp_.get("imbalance") or {}).get("p_observed"))
            if not same:
                problems.append(f"{w}: сравнение пакета и пересчёт по точкам расходятся")
            if setup_sha and pk.get("setup_sha256") != setup_sha:
                problems.append(f"{w}: sha256 постановки пакета {str(pk.get('setup_sha256'))[:12]} != {setup_sha[:12]} "
                                "(--setup): итог относится к другой постановке")
            if w in wheels:
                problems.append(f"{w}: два пакета ({wheels[w]['dir']} и {os.path.dirname(ps)})")
            wheels[w] = {"dir": os.path.relpath(os.path.dirname(ps), os.getcwd()), "error": pk.get("error"),
                         "setup_sha256": pk.get("setup_sha256"), "env_su2_md5": (pk.get("env") or {}).get("su2_cfd_md5"),
                         "points": {lv: {k: pt.get(k) for k in ("np", "mesh", "verdict_v31", "failed_v31", "pr_tt",
                                                                 "eta_tt", "PRTT_su2", "TotTotEff_su2", "imbalance_mean",
                                                                 "imbalance_signed_last", "m_in_passage", "m_out_passage",
                                                                 "rho_last", "iters_total", "seconds_total", "C_us",
                                                                 "p_out_Pa", "digest", "su2_cfd_md5")}
                                    for lv, pt in pts.items()},
                         "compare": cmp_, "compare_matches_pack": same,
                         "coarse_vs_7edd": repeat_vs_ref(pts.get("coarse"), refs.get(w))}
    if setup and wheels:
        for w, x in wheels.items():
            if x["coarse_vs_7edd"].get("checked") and not x["coarse_vs_7edd"]["within_tol"]:
                problems.append(f"{w}: coarse-повтор расходится с 7edd больше 0,1 % по π или η — код, сборка или сетка "
                                "изменились: сравнение medium/coarse внутри задачи верно, связь с вердиктом 7edd — нет")
    missing = [w for w in expected if w not in wheels]
    gv = grid_verdict(wheels, expected or sorted(wheels))
    return {"about": ("Сеточная сходимость coarse -> medium на победителе SU2 v3 (grid_medium.py merge): дисбаланс "
                      "расхода, π, η и расход по уровням, наблюдаемый порядок дисбаланса, вердикт по GRID_RULE"),
            "setup": os.path.relpath(setup, os.getcwd()) if setup else None, "setup_sha256": setup_sha, "combo": combo,
            "ref_7edd": os.path.relpath(ref, os.getcwd()) if ref else None, "rule": GRID_RULE,
            "expected": expected, "missing": missing, "problems": problems, "wheels": wheels,
            "verdict": gv["verdict"], "per_wheel": gv["per_wheel"], "then": gv["then"],
            "passed": bool(wheels) and not missing and not problems and gv["verdict"] == "grid_error",
            "note": "числа — оценка модели (RANS одного канала, первый порядок, без зазора, одна точка 0,75)"}


def _f(x, fmt="{:.4g}"):
    return fmt.format(x) if _fin(x) else "—"


def _pct(x, fmt="{:.4g}"):
    return _f(x * 100.0, fmt) if _fin(x) else "—"


def report_lines(doc: dict) -> list:
    """Таблица сравнения coarse/medium по итогу merge (текст для журнала и описания PR)."""
    out = [f"вердикт: {doc.get('verdict')} ({', '.join(f'{w} {v}' for w, v in (doc.get('per_wheel') or {}).items())})",
           f"дальше: {doc.get('then')}"]
    for w, x in sorted((doc.get("wheels") or {}).items()):
        c = x.get("compare") or {}
        nd, imb, q = c.get("nodes") or {}, c.get("imbalance") or {}, c.get("quantities") or {}
        why = "; ".join((c.get("reasons") or []) + (c.get("notes") or []))
        rr = c.get("r") or {}
        pr = imb.get("p_range") or [None, None]
        out.append(f"{w}: узлов {nd.get('coarse')} -> {nd.get('medium')} (r по узлам {_f(nd.get('r'), '{:.3f}')}, по "
                   f"областям {_f(rr.get('lo'), '{:.3f}')}–{_f(rr.get('hi'), '{:.3f}')}); вердикт {c.get('verdict')}"
                   + (f" — {why}" if why else ""))
        out.append(f"  дисбаланс, %: {_pct(imb.get('coarse'))} -> {_pct(imb.get('medium'))}; отношение "
                   f"{_f(imb.get('ratio'), '{:.3f}')} (p {_f(imb.get('p_observed'), '{:.2f}')}, по областям "
                   f"{_f(pr[0], '{:.2f}')}–{_f(pr[1], '{:.2f}')}; при p = 1 ожидалось "
                   f"{_f(imb.get('ratio_expected_p1'), '{:.3f}')}; grid_error — отношение <= "
                   f"{_f(imb.get('ratio_confirm_max'), '{:.3f}')}, not_grid_error — > {_f(imb.get('ratio_refute_min'), '{:.3f}')})")
        for k, nm in (("pr_tt", "π_tt"), ("eta_tt", "η_tt"), ("m_in_passage", "расход канала, кг/с")):
            v = q.get(k) or {}
            ch = (f"{_f(v.get('delta_pp'), '{:+.3f}')} п. п." if "delta_pp" in v
                  else f"{_pct(v.get('rel_change_medium_vs_coarse'), '{:+.3f}')} %")
            out.append(f"  {nm}: {_f(v.get('coarse'), '{:.5g}')} -> {_f(v.get('medium'), '{:.5g}')} ({ch}; GCI medium "
                       f"{_pct(v.get('gci_medium_rel'), '{:.2f}')} %)")
        rv = x.get("coarse_vs_7edd") or {}
        if rv.get("checked"):
            out.append(f"  coarse-повтор против 7edd {rv.get('ref_label')}: итерации {rv.get('iters')}, побитно "
                       f"{rv.get('identical')}, π и η в 0,1 % {rv.get('within_tol')}")
    for p in doc.get("problems") or []:
        out.append(f"проблема: {p}")
    if doc.get("missing"):
        out.append(f"нет колёс: {doc['missing']}")
    return out


def cmd_merge(a) -> int:
    expected = [s for s in (a.expect or "").split(",") if s]
    doc = merge(a.inputs, a.setup, a.ref, expected)
    doc["report"] = report_lines(doc)
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, indent=1)
    print("\n".join(doc["report"]))
    print(f"[merge] колёс {len(doc['wheels'])}, нет {doc['missing']}, проблем {len(doc['problems'])}; вердикт "
          f"{doc['verdict']}; passed {doc['passed']}")
    return 0 if doc["wheels"] else 1


def cmd_report(a) -> int:
    doc = json.load(open(a.inp, encoding="utf-8"))
    print("\n".join(report_lines(doc)))
    return 0


# ----------------------------------------------------------------------------------------------- команды
def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    FS = _mods()
    m = sub.add_parser("mesh")
    m.add_argument("--wheel", required=True, choices=sorted(FS.WHEELS))
    m.add_argument("--level", required=True, choices=LEVELS)
    m.add_argument("--out", required=True)
    o = sub.add_parser("one")
    o.add_argument("--wheel", required=True, choices=sorted(FS.WHEELS))
    o.add_argument("--level", required=True, choices=LEVELS)
    for k in ("--mesh-dir", "--work", "--out"):
        o.add_argument(k, required=True)
    o.add_argument("--setup", default=VERDICT)
    o.add_argument("--pfrac", type=float, default=FS.BASE_LOAD)
    o.add_argument("--np", type=int, required=True)
    o.add_argument("--mpi-args", default="--use-hwthread-cpus")      # как factorial_su2 one в переборе 7edd
    o.add_argument("--time-limit", type=float, required=True)
    o.add_argument("--job-max-min", type=int, default=None)
    o.add_argument("--reserve-s", type=float, default=240.0)
    o.add_argument("--mini-iter", type=int, default=None)
    o.add_argument("--su2-src", default=None)
    k = sub.add_parser("pack")
    k.add_argument("--wheel", required=True, choices=sorted(FS.WHEELS))
    k.add_argument("--runs", default="medium:53,coarse:8")
    k.add_argument("--setup", default=VERDICT)
    k.add_argument("--setup-sha", default=None)
    k.add_argument("--pfrac", type=float, default=FS.BASE_LOAD)
    k.add_argument("--time-limit", type=float, required=True)
    k.add_argument("--job-max-min", type=int, default=None)
    k.add_argument("--mini-iter", type=int, default=None)
    k.add_argument("--su2-src", default=None)
    k.add_argument("--work", required=True)
    k.add_argument("--out", required=True)
    g = sub.add_parser("merge")
    g.add_argument("--in", dest="inputs", nargs="+", required=True)
    g.add_argument("--setup", default=VERDICT)
    g.add_argument("--ref", default=REF_7EDD)
    g.add_argument("--expect", default="kv3_stage1,core130")
    g.add_argument("--out", required=True)
    r = sub.add_parser("report")
    r.add_argument("--in", dest="inp", required=True)
    return ap


def main(argv=None) -> int:
    a = build_parser().parse_args(argv)
    return {"mesh": cmd_mesh, "one": cmd_one, "pack": cmd_pack, "merge": cmd_merge, "report": cmd_report}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
