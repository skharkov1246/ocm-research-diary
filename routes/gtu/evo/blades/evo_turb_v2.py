#!/usr/bin/env python3
"""Поиск турбины v2 (класс охлаждения U / K / K2 × число ступеней 2–4) и колеса ступени 2 с поправкой ×1,17: острова
MAP-Elites → слияние с контролем полноты → CMA-ES (доводка в ячейке) → элиты по классам → вердикт CalculiX дисков элит
(решение владельца 04.12 (1): допустимость решает CalculiX диска каждой элиты — turb_v2_ccx.verdict_elites, быстрая оценка —
только отбор; отвергнутую заменяет следующая элита ниши, пока не наберётся k или не кончатся допустимые по отбору; сетка 320×48 —
ccx_select (part --ccx), verify_seeds (затравка), turb_v2_ccx.verdict-merge (после слияния частей); эталонная проверка 640×96 —
только в part --ccx (у первой допустимой класса) и в turb_v2_ccx.py seeds-check (затравка: по одной на слой с наименьшим
ресурсом); verify_seeds и verdict-merge эталона не делают (ревью 04.12: замер 640×96 / 320×48 = 1,0002–1,035).
Кривая ресурса — минимальная ×2 (turb_v2.LIFE_CURVE, окружение TURB_V2_LIFE_CURVE; срок по типовой — колонкой).

Архив турбины — «слоёный» CVT: 9 слоёв (класс × число ступеней), в каждом свой CVT по четырём признакам (β3, U, lg число
деталей, закрутка последней ступени) — допустимые ячейки считаются по классам без смешения слоёв. Острова независимы
(зерно — seed_of(run_key, «turb_v2», comp, остров)), итог слияния не зависит от разбиения на части (тест).
Колесо ступени 2 (comp2k) — тот же CVT, что v1 (дескрипторы blade_eval.DESC), со своим ключом прогона.

Команды:
  python3 evo_turb_v2.py mini --out DIR [--workers 2]                       # мини-прогон на этой машине
  python3 evo_turb_v2.py part --part P --n-parts N --n-islands M --evals E --out DIR [--ccx]   # часть на машине AWS
        [--ccx-tries N] [--ccx-mesh 320 48] [--ccx-ref-mesh 640 96] [--ccx-ref-k 1] [--ccx-ref-tries N] [--ccx-batch N]
        [--ccx-order selection|f]
  python3 evo_turb_v2.py merge-parts --comp turb2 --n-islands M --in DIR... --out merged.json
  python3 evo_turb_v2.py elites --comp turb2 --merged merged.json --k 4 --out elites.json
  python3 evo_turb_v2.py seeds --workers 2                                    # затравка turb_v2_seeds.json (поиск + вердикт CalculiX)
  python3 evo_turb_v2.py switches                                             # решения 04.12 по одному: прежние затравки и элиты
  python3 evo_turb_v2.py ccx-local --mini DIR --workers 2                     # CalculiX дисков лучших элит мини-прогона
  python3 evo_turb_v2.py sensitivity --mini DIR                               # чувствительность элит к допущениям
  python3 evo_turb_v2.py digest-part --src DIR [--command "…"]                 # мини-часть part --ccx → turb_v2_part_mini.json
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import json
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import core_local as C   # noqa: E402

SCRATCH = os.environ.get("EVO_OUT", os.path.join(os.environ.get("TMPDIR", "/tmp"), "evo_turb_v2"))
OWN_FILES = [os.path.join(HERE, f) for f in ("evo_turb_v2.py", "turb_v2_ccx.py", "ccx_elites.py")]


def code_files():
    """модель со всеми зависимостями (turb_v2.DEP_FILES: funnel/*, materials.json, точка frame3, disk.py) и этот модуль с
    CalculiX-частями; до 04.12 хэш покрывал только 6 файлов (ревью 04.12)"""
    import turb_v2 as T2
    return T2.DEP_FILES + OWN_FILES + [DT_FILE()]


def DT_FILE():
    """тепловое поле диска для вердикта CalculiX (turb_v2_ccx.verdict_disk; решения владельца 04.12) — входит в хэш кода"""
    import turb_v2 as T2
    return os.path.join(T2.GTU, "platform", "fea", "disc_thermal.py")


COMPS = ("turb2", "turb2full", "comp2k")

CONFIG = dict(
    family="blades", run_key="kv3-turb-v2",
    archive=dict(k_sub={"mini": 16, "aws": 128}, k_comp={"mini": 128, "aws": 1024}, slabs=9),
    me=dict(batch=32, s_iso=(0.01, 0.06), s_line=(0.1, 0.4), p_gauss=0.3, s_gauss=0.08, init_frac=0.1, p_local=0.3,
            s_local=(0.003, 0.02), k_local=3),
    fitness=dict(turb2="100·η_cyc(+приёмы) − 5·(J/J_ref − 1) − 5·(m/m_ref − 1); недопустимые: −1000 − нарушение",
                 comp2k="как v1 (blade_eval.eval_comp), загрузка диска × 1,17"),
    life_h=25000.0, point="routes/gtu/frame3/frame3_point_results.json", profiles={"turb2": "simple", "turb2full": "full"},
    model=dict(er_mode="point", pump=True, life="min ×2 (AMS 5391), P ≤ Pmax", disk_select="q 0,99, запас 1 (только отбор)",
               disk_verdict="CalculiX: disc_thermal d1/d9/d10 + disk.py 320×48, эталон 640×96 у первой допустимой класса",
               disk_rim="dt4: по креплению × охлаждению ротора (turb_v2_rim_rule.json), вне опоры в горячую сторону — недопустимо",
               ngv_limit="min2: металл СА ≤ t_allow(90 МПа, 25 000·2 ч), подбор на 1,25·25 000·2 ч; привязка K — металл 1000 °C",
               novelty="lm_cool в признаках новизны — только при охлаждаемых ступенях (ревью 04.12)"),
    # вердикт CalculiX элит части (решение владельца 04.12 (1)): кандидатов на класс — None: до k допустимых или пока не кончатся
    # допустимые по отбору (число — потолок задания AWS по времени); сетка 320×48 (turb_v2_ccx.MESH_REF); эталонная проверка
    # 640×96 у ref_k первых допустимых класса (не прошла — отвергнута, берётся следующая); batch_min — пачка на круг не меньше
    # (упреждение: выбор от неё не зависит, только время и число проверенных); order — "selection" (class_order: первые k — прежний
    # отбор, далее max-min по новизне в верхней половине, затем по f) | "f" (по f)
    # ref_tries — потолок эталонных проверок на класс (None — без потолка; задание AWS — число, чтобы срок был ограничен: не
    # прошедшие эталон подряд не тянут очередь кругами по 640×96)
    ccx=dict(tries_per_class=None, mesh=[320, 48], ref_mesh=[640, 96], ref_k=1, ref_tries=None, batch_min=0, order="selection"),
)


def config_hash(scale):
    import turb_v2 as T2
    c = dict(CONFIG)
    c["scale"] = scale
    c["disk_cal"] = T2.cal_hash()
    c["disk_select"] = T2.select_hash()
    c["disk_mode"] = T2.DISK_MODE
    c["disk_rim"] = T2.DISK_RIM
    c["dt_rim"] = T2.DT_RIM
    c["rim_rule"] = {k: dict(v) for k, v in sorted(T2.RIM_RULE.items())} if T2.DISK_RIM == "dt4" else None
    c["ngv_limit"] = T2.NGV_LIMIT
    c["life_curve"] = T2.LIFE_CURVE
    c["life_factor"] = T2.life_factor()
    c["disk_field"] = T2.DISK_FIELD
    c["er_mode"] = T2.ER_MODE
    c["pump"] = T2.PUMP
    cal1 = os.path.join(HERE, "disk1d_calibration.json")
    c["calibration_v1"] = C.files_hash([cal1]) if os.path.exists(cal1) else None
    c["seeds_v1"] = C.files_hash([V1_RESULTS]) if os.path.exists(V1_RESULTS) else None
    c["seeds_v2"] = C.files_hash([SEEDS_V2]) if os.path.exists(SEEDS_V2) else None
    return C.stable_hash(c)


def code_hash():
    return C.files_hash(code_files())


# =========================================================================== слоёный CVT
class SlabCVTArchive(C.Archive):
    """слой — целая часть первого дескриптора (0…n_slabs − 1), в слое — CVT по остальным (нормированы lo/hi)"""
    kind = "cvt_slab"

    def __init__(self, n_slabs, k_sub, lo, hi, n_genes, seed_key="slab", centroids=None):
        self.n_slabs, self.k_sub = int(n_slabs), int(k_sub)
        self.lo, self.hi = np.asarray(lo, float), np.asarray(hi, float)
        self.C = C.cvt_centroids(k_sub, len(self.lo), seed_key=seed_key) if centroids is None else np.asarray(centroids, float)
        self.seed_key = seed_key
        super().__init__(self.n_slabs * self.k_sub, n_genes, 1 + len(self.lo))

    def spec(self):
        return dict(n_slabs=self.n_slabs, k_sub=self.k_sub, lo=self.lo.tolist(), hi=self.hi.tolist(), seed_key=self.seed_key,
                    centroids_hash=C.stable_hash(self.C))

    def slab_of(self, d):
        return int(min(self.n_slabs - 1, max(0, round(float(d[0])))))

    def index(self, d) -> int:
        d = np.asarray(d, float)
        x = np.clip((d[1:] - self.lo) / (self.hi - self.lo), 0.0, 1.0)
        return self.slab_of(d) * self.k_sub + int(C._nearest(x[None, :], self.C)[0])


def archive_from_dict(dd, centroids=None):
    if dd["kind"] != "cvt_slab":
        return C.archive_from_dict(dd, centroids)
    sp = dd["spec"]
    a = SlabCVTArchive(sp["n_slabs"], sp["k_sub"], sp["lo"], sp["hi"], dd["n_genes"], sp["seed_key"], centroids)
    if C.stable_hash(a.C) != sp["centroids_hash"]:
        raise ValueError("центроиды CVT не совпадают с записанными в архиве")
    return a.load_cells(dd["cells"])


def _centroids(key, k, dim):
    os.makedirs(SCRATCH, exist_ok=True)
    p = os.path.join(SCRATCH, f"cvt_{C.seed_of(key, k, dim):x}.npy")
    if os.path.exists(p):
        Cc = np.load(p)
        if Cc.shape == (k, dim):
            return Cc
    Cc = C.cvt_centroids(k, dim, seed_key=key)
    tmp = p + f".{os.getpid()}.tmp.npy"
    np.save(tmp, Cc)
    os.replace(tmp, p)
    return Cc


def make_archive(comp, scale):
    import turb_v2 as T2
    if comp in ("turb2", "turb2full"):
        D = T2.DESC_T2
        k = CONFIG["archive"]["k_sub"][scale]
        key = f"{CONFIG['run_key']}:slab:{comp}:{k}"
        return SlabCVTArchive(CONFIG["archive"]["slabs"], k, D["lo"][1:], D["hi"][1:], len(T2.GENES_T2), seed_key=key,
                              centroids=_centroids(key, k, len(D["lo"]) - 1))
    import blade_eval as BE
    import blade_geom as BG
    D = BE.DESC["comp2"]
    k = CONFIG["archive"]["k_comp"][scale]
    key = f"{CONFIG['run_key']}:cvt:{comp}:{k}"
    return C.CVTArchive(k, D["lo"], D["hi"], len(BG.genes_for("comp2")), seed_key=key, centroids=_centroids(key, k, len(D["lo"])))


def n_genes(comp):
    import turb_v2 as T2
    import blade_geom as BG
    return len(T2.GENES_T2) if comp.startswith("turb2") else len(BG.genes_for("comp2"))


def evaluate(comp, g, want_geom=False):
    import turb_v2 as T2
    if comp in ("turb2", "turb2full"):
        return T2.evaluate(np.asarray(g, float), CONFIG["profiles"][comp], want_geom=want_geom)
    return T2.eval_comp2k(np.asarray(g, float), want_geom=want_geom)


V1_RESULTS = os.path.join(HERE, "blades_mini_results.json")
SEEDS_V2 = os.path.join(HERE, "turb_v2_seeds.json")


def seeds_v2(comp):
    """затравка турбины v2 (turb_v2_seeds.json: допустимые геномы U/3, U/4, K/4, K2/4 с происхождением) — в каждый остров:
    без неё мини-прогон (2 × 3000 оценок) допустимых не находил — область узкая, у пределов Mw3t и σ120 последней ступени"""
    if not comp.startswith("turb2") or not os.path.exists(SEEDS_V2):
        return []
    import turb_v2 as T2
    return [T2.upgrade_genome(s["g"]) for s in json.load(open(SEEDS_V2, encoding="utf-8"))["seeds"]]


def v1_elites(comp):
    """элиты мини-прогона семейства v1 (15.11): comp = «turb» | «comp2» → [(id, геном v1)]"""
    import blade_geom as BG
    if not os.path.exists(V1_RESULTS):
        return []
    d = json.load(open(V1_RESULTS, encoding="utf-8"))
    out = []
    for e in d["comps"][comp]["elites"]:
        out.append((e["id"], BG.encode(comp, e["genes"])))
    return out


def island_init(comp, island):
    """начальные геномы острова: остров 0 — опорные и элиты v1 + затравка, остальные — затравка (тест)"""
    return baseline(comp) if island == 0 else seeds_v2(comp)


def baseline(comp):
    """начальные геномы острова 0: опорные (класс × 3/4 ступени) и элиты v1 (15.11), перенесённые в каждый класс"""
    import turb_v2 as T2
    import blade_eval as BE
    if comp.startswith("turb2"):
        out = [T2.baseline_genes(c, n) for c in ("U", "K", "K2") for n in (3, 4)]
        for _, g1 in v1_elites("turb"):
            out += [T2.from_v1_genes(g1, c, n) for c, n in (("U", 3), ("K", 3), ("K2", 3), ("K2", 4))]
        return out + seeds_v2(comp)
    return [BE.baseline_genes("comp2")] + [g for _, g in v1_elites("comp2")]


def slim_meta(m):
    keep = ("comp", "cool", "nst", "n_cooled", "profile", "route", "eta", "eta_cyc", "eta_eq", "x_cool_total", "mass_kg", "J_kgm2",
            "parts", "parts_unique", "Dm", "Dtip", "why", "viol", "novelty_vec", "SM", "u_disk", "u_disk_raw", "burst", "eta_level1",
            "D2", "beta2b", "Zeff", "corrections", "ER_need", "P_scale", "P_pump_kW", "leaving_loss", "ca_exit", "ngv_vanes",
            "disk_life_margin", "life_extrap", "life_ratio_min", "life_ok_min_curve", "sig120_max", "Mw3_tip_last", "x_ngv", "x_rot")
    out = {k: m.get(k) for k in keep if k in m}
    if "stages" in m and m.get("comp") == "turb2":
        # срок по кривой ресурса (life_curve_h, disk_life_curve_h: минимальная ×2 — решение владельца 04.12 (2), ограничение) и по
        # типовой кривой (life_h, disk_life_h — прежняя, колонкой)
        out["stages"] = [dict(stage=s["stage"], cooled=s["cooled"], blisk=s["blisk"], life_h=s["life_h"], life_h_raw=s.get("life_h_raw"),
                              life_curve_h=s.get("life_curve_h"), disk_life_curve_h=s.get("disk_life_curve_h"),
                              life_extrap=s.get("life_extrap"), disk_life_h=s["disk_life_h"], disk_burst=s["disk_burst"],
                              T_metal_C=s["T_metal_C"], x_rot=s["x_rot"], sig_MPa=s["sig_MPa"], sig120_ratio=s.get("sig120_ratio"),
                              Mw3_tip=s["Mw3_tip"], M2_hub=s["M2_hub"]) for s in m["stages"]]
    return C._canon(out)


ERRORS = []     # геномы, на которых оценка упала: в архив не попадают, пишутся в errors_<comp>.json острова (разбор)


def make_evaluator(comp):
    def ev(G):
        out = []
        for g in G:
            try:
                r = evaluate(comp, g)
            except (ValueError, ZeroDivisionError, OverflowError, FloatingPointError) as e:
                ERRORS.append(dict(comp=comp, g=np.asarray(g, float).tolist(), error=f"{type(e).__name__}: {e}"[:200]))
                out.append(dict(f=-np.inf, d=None, feasible=False, meta=None, ok=False))
                continue
            out.append(dict(f=r["f"], d=r["d"], feasible=True, meta=slim_meta(r["meta"]), ok=r["feasible"]))
        return out
    return ev


# =========================================================================== острова и слияние


def map_elites_v2(evaluate, archive, n_genes, rng, n_evals, batch=32, n_init=None, s_iso=0.03, s_line=0.25, p_gauss=0.3,
                  s_gauss=0.08, p_local=0.0, s_local=0.01, k_local=3, init=None, log_every=None):
    """core_local.map_elites (iso+line и гауссова мутация) с оператором малого шага: с вероятностью p_local потомок — родитель
    со сдвигом N(0, s_local) по 1…k_local случайным генам (допустимая область турбины v2 — узкая полоса у пределов Mw3t, σ120 и
    ресурса: шаги iso+line 0,01–0,06 по всем генам из неё почти всегда выходят — ревью 04.12). В журнале — доля допустимых
    потомков (ok). p_local = 0 — тот же поток случайных чисел и тот же итог, что core_local.map_elites (тест)"""
    n_init = max(batch, n_evals // 10) if n_init is None else n_init
    done, n_ok, log = 0, 0, []
    queue = np.asarray(init, float) if init is not None and len(init) else np.zeros((0, n_genes))
    n_feas = 0
    while done < n_evals:
        b = min(batch, n_evals - done)
        if len(queue):
            G, queue = queue[:b], queue[b:]
            if len(G) < b:
                G = np.vstack([G, rng.random((b - len(G), n_genes))])
        elif done < n_init or archive.filled.sum() < 2:
            G = rng.random((b, n_genes))
        else:
            el = archive.elites()
            ia = el[rng.integers(0, len(el), b)]
            ib = el[rng.integers(0, len(el), b)]
            X, Y = archive.G[ia], archive.G[ib]
            G = C.iso_line(rng, X, Y, s_iso, s_line)
            m = rng.random(b) < p_gauss
            if m.any():
                G[m] = C.mut_gauss(rng, X[m], s_gauss)
            if p_local > 0:
                ml = rng.random(b) < p_local
                for j in np.nonzero(ml)[0]:
                    k = int(rng.integers(1, k_local + 1))
                    idx = rng.choice(n_genes, size=k, replace=False)
                    g = X[j].copy()
                    g[idx] = g[idx] + s_local * rng.standard_normal(k)
                    G[j] = C.clip01(g)
        res = evaluate(G)
        for g, r in zip(G, res):
            if r.get("feasible", True):
                n_feas += 1
                n_ok += bool(r.get("ok", True))
                archive.try_add(g, r["f"], r["d"], r.get("meta"))
        done += b
        if log_every is None or (done // batch) % max(1, log_every) == 0 or done >= n_evals:
            f = archive.F[archive.filled]
            log.append(dict(evals=done, feasible=n_feas, ok=n_ok, coverage=archive.coverage(), filled=int(archive.filled.sum()),
                            best=float(f.max()) if len(f) else None, mean=float(f.mean()) if len(f) else None))
    return log


def run_island(args):
    comp, island, n_evals, scale, out_dir, parents = args
    t0, c0 = time.time(), time.process_time()
    rng = C.rng_of(CONFIG["run_key"], "turb_v2", comp, island)
    me = CONFIG["me"]
    q = (island * 0.618033988749895) % 1.0
    s_iso = me["s_iso"][0] + q * (me["s_iso"][1] - me["s_iso"][0])
    s_line = me["s_line"][0] + ((island * 0.414213562) % 1.0) * (me["s_line"][1] - me["s_line"][0])
    arch = make_archive(comp, scale)
    init = island_init(comp, island)
    if parents is not None and len(parents):
        init = [np.asarray(g, float) for g in parents] + list(init)
    s_loc = me["s_local"][0] + ((island * 0.302775637731995) % 1.0) * (me["s_local"][1] - me["s_local"][0])
    p_loc = me["p_local"] if comp.startswith("turb2") else 0.0
    log = map_elites_v2(make_evaluator(comp), arch, arch.n_genes, rng, n_evals, batch=me["batch"],
                        n_init=max(me["batch"], int(me["init_frac"] * n_evals)), s_iso=s_iso, s_line=s_line, p_gauss=me["p_gauss"],
                        s_gauss=me["s_gauss"], p_local=p_loc, s_local=s_loc, k_local=me["k_local"],
                        init=np.array(init) if len(init) else None, log_every=max(1, n_evals // me["batch"] // 20))
    feas = int(np.sum([m is not None and m.get("why") is None for m in arch.meta]))
    errs = [e for e in ERRORS if e["comp"] == comp]
    del ERRORS[:]
    res = dict(family=CONFIG["family"], comp=comp, island=island, seed=C.seed_of(CONFIG["run_key"], "turb_v2", comp, island),
               n_errors=len(errs), errors=errs[:20], n_init=len(init), s_local=s_loc, p_local=p_loc,
               ok_share=(log[-1]["ok"] / max(1, log[-1]["feasible"])) if log else None,
               config_hash=config_hash(scale), code_hash=code_hash(), scale=scale, n_evals=n_evals, archive=arch.to_dict(), log=log,
               feasible_cells=feas, seconds=round(time.time() - t0, 2), cpu_seconds=round(time.process_time() - c0, 2))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, f"island_{comp}_{island:04d}.json"), "w", encoding="utf-8") as f:
            json.dump(res, f, ensure_ascii=False)
    return res


def run_islands(comp, islands, n_evals, scale, out_dir, workers=None, parents=None):
    jobs = [(comp, i, n_evals, scale, out_dir, parents) for i in islands]
    workers = workers or os.cpu_count() or 1
    if workers <= 1 or len(jobs) == 1:
        return [run_island(j) for j in jobs]
    with Pool(min(workers, len(jobs))) as pool:
        return list(pool.imap(run_island, jobs))


def merge_dicts(island_dicts, expected, cfg, code=None, allow_partial=False, centroids=None):
    """слияние архивов островов с контролем полноты (как core_local.merge_island_archives, но со слоёным архивом)"""
    seen, dup, bad_cfg, bad_code = {}, [], [], []
    for d in island_dicts:
        i = int(d["island"])
        if i in seen:
            dup.append(i)
            continue
        if d.get("config_hash") != cfg:
            bad_cfg.append(i)
        if code is not None and d.get("code_hash") != code:
            bad_code.append(i)
        seen[i] = d
    exp = sorted(int(i) for i in expected)
    missing = [i for i in exp if i not in seen]
    extra = sorted(i for i in seen if i not in set(exp))
    rep = dict(expected=len(exp), received=len(seen), missing=missing, extra=extra, duplicates=sorted(set(dup)),
               config_mismatch=sorted(bad_cfg), code_mismatch=sorted(bad_code))
    rep["complete"] = not (missing or extra or dup or bad_cfg or bad_code)
    if not rep["complete"] and not allow_partial:
        raise ValueError(f"набор архивов неполон или несогласован: {rep}")
    arch, n_ev = None, 0
    for i in sorted(seen):
        if i in bad_cfg or i in bad_code or i in extra:
            continue
        a = archive_from_dict(seen[i]["archive"], centroids)
        n_ev += int(seen[i].get("n_evals", 0))
        arch = a if arch is None else arch.merge(a)
    rep["n_evals_total"] = n_ev
    rep["filled"] = int(arch.filled.sum()) if arch is not None else 0
    rep["digest"] = arch.digest() if arch is not None else None
    return arch, rep


def merge(comp, dirs, n_islands, scale, allow_partial=False, check_code=True):
    isl = []
    for d in dirs:
        for p in sorted(glob.glob(os.path.join(d, "**", f"island_{comp}_*.json"), recursive=True)):
            isl.append(json.load(open(p, encoding="utf-8")))
    a, rep = merge_dicts(isl, range(n_islands), config_hash(scale), code_hash() if check_code else None, allow_partial,
                         make_archive(comp, scale).C)
    rep.update(class_report(comp, a))
    rep["comp"] = comp
    return a, rep


def is_feasible(m):
    return bool(m) and m.get("why") is None


def class_report(comp, arch):
    """допустимые ячейки по классу и числу ступеней (турбина) или всего (колесо)"""
    if arch is None:
        return dict(feasible_cells=0)
    feas = [c for c in arch.elites() if is_feasible(arch.meta[c])]
    rep = dict(feasible_cells=len(feas))
    if comp.startswith("turb2"):
        import turb_v2 as T2
        by = {}
        for c in arch.elites():
            m = arch.meta[c]
            key = f"{m.get('cool')}-{m.get('nst')}"
            e = by.setdefault(key, dict(filled=0, feasible=0, best_viol=None, f_best=None, eta_best=None))
            e["filled"] += 1
            if is_feasible(m):
                e["feasible"] += 1
                if e["f_best"] is None or arch.F[c] > e["f_best"]:
                    e["f_best"], e["eta_best"] = float(arch.F[c]), m.get("eta")
            else:
                v = float(m.get("viol") or 0.0)
                e["best_viol"] = v if e["best_viol"] is None else min(e["best_viol"], v)
        rep["by_class"] = dict(sorted(by.items()))
        rep["feasible_by_cool"] = {cl: sum(v["feasible"] for k, v in by.items() if k.split("-")[0] == cl) for cl in T2.COOL_NAMES}
    return rep


# =========================================================================== доводка и элиты


def cma_polish(comp, arch, cell, max_evals, seed_tag="cma"):
    x0 = arch.G[cell].copy()
    src_feasible = is_feasible(arch.meta[cell])

    def fun(X):
        out = []
        for x in X:
            try:
                r = evaluate(comp, x)
            except (ValueError, ZeroDivisionError, OverflowError, FloatingPointError) as e:
                ERRORS.append(dict(comp=comp, g=np.asarray(x, float).tolist(), error=f"{type(e).__name__}: {e}"[:200], where="cma"))
                out.append(1e6)
                continue
            pen = 0.0 if (arch.index(np.asarray(r["d"], float)) == cell or not src_feasible) else 50.0
            out.append(-r["f"] + pen)
        return np.array(out)
    xb, fb, n, log = C.cmaes_minimize(fun, x0, 0.05, C.rng_of(CONFIG["run_key"], seed_tag, comp, cell), max_evals=max_evals, lam=8)
    r = evaluate(comp, xb)
    return dict(cell=int(cell), f0=float(arch.F[cell]), f1=float(r["f"]), feasible=r["feasible"], g=xb.tolist(), n_evals=n,
                meta=slim_meta(r["meta"]), d=np.asarray(r["d"]).tolist())


def class_order(arch, cells, k=4, top_frac=0.5):
    """порядок отбора элит ниши: верхняя доля по f (не меньше k) — жадный max-min по признакам новизны (первые k — те же, что
    прежний отбор select_elites), затем остальные допустимые по f. По этому порядку CalculiX берёт «следующую элиту ниши»
    (решение владельца 04.12 (1))"""
    cells = sorted(cells, key=lambda c: -arch.F[c])
    top = cells[:max(k, int(math.ceil(top_frac * len(cells))))]
    if not top:
        return []
    V = np.array([arch.meta[c].get("novelty_vec") or [0.0] for c in top], float)
    chosen = [0]
    dmin = np.linalg.norm(V - V[0], axis=1)
    dmin[0] = -1.0
    while len(chosen) < len(top):
        j = int(np.argmax(dmin))
        chosen.append(j)
        dmin = np.minimum(dmin, np.linalg.norm(V - V[j], axis=1))
        dmin[chosen] = -1.0
    return [top[j] for j in chosen] + cells[len(top):]


def select_elites(comp, arch, k=4, top_frac=0.5, tries=None):
    """турбина: по каждому классу охлаждения (нише) k элит — допустимые (верхняя доля по пригодности, из неё самые непохожие),
    нет допустимых — наименее нарушающие (с пометкой); tries — кандидатов на класс в порядке class_order (для вердикта CalculiX
    со «следующей элитой ниши»); колесо: k самых непохожих среди допустимых верхней доли"""
    n = k if tries is None else max(k, tries)
    out = []
    if comp.startswith("turb2"):
        import turb_v2 as T2
        for cl in T2.COOL_NAMES:
            cells = [c for c in arch.elites() if arch.meta[c] and arch.meta[c].get("cool") == cl]
            feas = [c for c in cells if is_feasible(arch.meta[c])]
            if feas:
                out += [(c, False) for c in class_order(arch, feas, k, top_frac)[:n]]
            elif cells:
                out += [(c, True) for c in sorted(cells, key=lambda c: -arch.F[c])[:max(1, k // 2)]]
        return out
    feas = [c for c in arch.elites() if is_feasible(arch.meta[c])]
    if feas:
        return [(c, False) for c in class_order(arch, feas, k, top_frac)[:k]]
    return [(c, True) for c in sorted(arch.elites(), key=lambda c: -arch.F[c])[:k]]


def _ccx_advance(s, k, ref_k, ref_tries=None):
    """продвинуть очередь класса по уже полученным вердиктам: отвергнутый (CalculiX 320×48 — нет или без вердикта; эталон 640×96
    у первых ref_k допустимых — нет) — пропуск, следующая элита ниши; прошедший — в выбор. Останавливается на кандидате без
    нужного вердикта (его запросит следующий круг), на k выбранных или в конце очереди; нужен эталон, а ref_tries эталонных
    проверок класса уже сделано — класс остановлен (halt "ref_tries": выбор — только уже прошедшие, статус не повышается)"""
    while s["pos"] < len(s["order"]) and len(s["passed"]) < k and not s.get("halt"):
        c = s["order"][s["pos"]]
        v = s["main"].get(c)
        if v is None:
            return
        if v.get("passed") is not True:
            s["rejected"].append(c)
            s["pos"] += 1
            continue
        if s["n_ref_ok"] < ref_k:
            r = s["ref"].get(c)
            if r is None:
                if ref_tries is not None and len(s["ref"]) >= ref_tries:
                    s["halt"] = "ref_tries"
                return
            if r.get("passed") is not True:
                s["rejected"].append(c)
                s["pos"] += 1
                continue
            s["n_ref_ok"] += 1
        s["passed"].append(c)
        s["pos"] += 1


CCX_GB_640 = 3.0     # память одного расчёта ccx на сетке 640×96, ГБ: замер 04.12 — 2,1–2,7 ГБ RSS, один такой процесс убит по памяти
                     # (лимит контейнера 16 ГБ при чужой нагрузке); на других сетках — пропорционально числу ячеек (не меньше 0,5)


def mem_available_gb():
    """доступная память, ГБ: меньшее из MemAvailable (/proc/meminfo) и остатка лимита cgroup v2 (memory.max − memory.current);
    не удалось узнать — None"""
    vals = []
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    vals.append(int(line.split()[1]) / 2 ** 20)
    except (OSError, ValueError):
        pass
    try:
        mx = open("/sys/fs/cgroup/memory.max").read().strip()
        if mx != "max":
            vals.append((int(mx) - int(open("/sys/fs/cgroup/memory.current").read())) / 2 ** 30)
    except (OSError, ValueError):
        pass
    return min(vals) if vals else None


def ccx_workers(workers, mesh, avail_gb=None):
    """процессов вердикта на сетке mesh не больше, чем помещается в доступную память (CCX_GB_640 на 640×96, пропорционально
    ячейкам): иначе расчёты убиваются по памяти, а отказ расчёта — «без вердикта», то есть отказ элиты"""
    gb = max(0.5, CCX_GB_640 * mesh[0] * mesh[1] / (640 * 96))
    avail = mem_available_gb() if avail_gb is None else avail_gb
    return int(workers) if avail is None else max(1, min(int(workers), int(avail / gb)))


def _disk_seconds(v):
    """сумма времени расчётов дисков вердикта (тепловой + прочность по трём полям огибающей), с — время ЦП элиты в одном потоке
    (ccx — один поток на расчёт, disk.py)"""
    return float(sum(float(m.get("seconds") or 0.0) for d in (v.get("disks") or []) for m in (d.get("members") or {}).values()))


def _ccx_crashed(v):
    """строка вердикта без итога (passed None), потому что процесс ccx снят сигналом (код возврата < 0: нехватка памяти, снятие) —
    сбой машины, а не ворота расчёта и не отказ CalculiX (замер 04.12: два ccx 640×96 сняты ядром по памяти — элита без эталона)"""
    if v.get("passed") is not None:
        return False
    return any("(код -" in str(m.get("error") or "") for d in (v.get("disks") or []) for m in (d.get("members") or {}).values())


def ccx_select(comp, arch, k=4, workers=1, tries=None, top_frac=0.5, verdict=None, mesh=None, ref_mesh=None, ref_k=None,
               batch_min=None, order=None, ref_tries=None):
    """решение владельца 04.12 (1): допустимость элиты турбины решает CalculiX её дисков (turb_v2_ccx.verdict_elites), быстрая
    оценка — только отбор. По классу (нише) кандидаты — допустимые по отбору в порядке order (CONFIG ccx; "selection" —
    class_order, первые k — прежний отбор select_elites); вердикт на сетке mesh (320×48) у каждого, пока не наберётся k прошедших
    или не кончатся кандидаты (tries — потолок на класс, None — все); отвергнутую заменяет следующая. У первых ref_k прошедших
    класса — эталонная проверка на сетке ref_mesh (640×96): не прошла — отвергнута, берётся следующая (не больше ref_tries
    эталонных проверок на класс). Пачка круга — сколько не
    хватает до k (не меньше batch_min), классы — одним вызовом. Класс без допустимых по отбору — наименее нарушающие без вердикта
    (near); класс, где CalculiX отверг всех, — первая отвергнутая с пометкой near (статус «недопустима»). Выбор не зависит от
    batch_min и от workers (только время). Вердикт, сорванный снятым процессом ccx (_ccx_crashed), повторяется один раз в
    следующем круге (строка остаётся с retried = True и в счёт проверенных не идёт); повтор тоже сорван — без вердикта, то есть
    отказ. Возврат: [(ячейка, near)], строки вердиктов (check main/ref), сводка verdict_summary"""
    import turb_v2 as T2
    if verdict is None:
        import turb_v2_ccx as TC
        verdict = TC.verdict_elites
    cc = CONFIG["ccx"]
    tries = cc["tries_per_class"] if tries is None else int(tries)
    mesh = tuple(int(x) for x in (mesh or cc["mesh"]))
    ref_mesh = tuple(int(x) for x in (ref_mesh or cc["ref_mesh"]))
    ref_k = cc["ref_k"] if ref_k is None else int(ref_k)
    ref_tries = cc["ref_tries"] if ref_tries is None else int(ref_tries)
    batch_min = cc["batch_min"] if batch_min is None else int(batch_min)
    order = order or cc["order"]
    if order not in ("selection", "f"):
        raise ValueError(f"order: {order}")
    prof = CONFIG["profiles"].get(comp, "simple")
    st, rows, rounds, retried = {}, [], [], set()
    t_all = time.time()
    for cl in T2.COOL_NAMES:
        cells = [c for c in arch.elites() if arch.meta[c] and arch.meta[c].get("cool") == cl]
        feas = [c for c in cells if is_feasible(arch.meta[c])]
        full = (class_order(arch, feas, k, top_frac) if order == "selection" else sorted(feas, key=lambda c: -arch.F[c])) if feas else []
        st[cl] = dict(order=full if tries is None else full[:tries], n_fast=len(full), n_cells=len(cells), pos=0, main={}, ref={},
                      passed=[], rejected=[], n_ref_ok=0, near=[] if feas else sorted(cells, key=lambda c: -arch.F[c])[:max(1, k // 2)])
    while True:
        want = {"main": [], "ref": []}
        for cl, s in st.items():
            _ccx_advance(s, k, ref_k, ref_tries)
            if s.get("halt") or len(s["passed"]) >= k or s["pos"] >= len(s["order"]):
                continue
            c = s["order"][s["pos"]]
            if c in s["main"]:
                want["ref"].append((cl, s["pos"], c))
                continue
            need = max(k - len(s["passed"]), batch_min, 1)
            want["main"] += [(cl, j, s["order"][j]) for j in range(s["pos"], min(len(s["order"]), s["pos"] + need))
                             if s["order"][j] not in s["main"]]
        if not want["main"] and not want["ref"]:
            break
        for kind, ms in (("main", mesh), ("ref", ref_mesh)):
            w = want[kind]
            if not w:
                continue
            t0 = time.time()
            wk = ccx_workers(workers, ms)
            res = verdict([(arch.G[c], f"{comp}-{int(c):04d}", prof) for _, _, c in w], wk, mesh=ms)
            rounds.append(dict(check=kind, mesh=list(ms), n=len(w), workers=wk, seconds=round(time.time() - t0, 2)))
            if len(res) != len(w):
                raise RuntimeError(f"вердикт CalculiX: {len(res)} строк на {len(w)} элит")
            for (cl, j, c), v in zip(w, res):
                v = dict(v, cell=int(c), cls=cl, rank_in_class=j, check=kind, mesh=list(ms), round=len(rounds) - 1,
                         disk_seconds=round(_disk_seconds(v), 2))
                if _ccx_crashed(v) and (kind, c) not in retried:
                    retried.add((kind, c))
                    rows.append(dict(v, retried=True))
                    continue
                rows.append(v)
                st[cl][kind][c] = v
    sel = []
    for cl, s in st.items():
        if s["near"]:
            sel += [(c, True) for c in s["near"]]
        elif s["passed"]:
            sel += [(c, False) for c in s["passed"]]
        elif s["rejected"]:
            sel.append((s["rejected"][0], True))
    summ = verdict_summary(rows, st, k=k, ref_k=ref_k, rounds=rounds, seconds=time.time() - t_all,
                           params=dict(k=k, tries=tries, mesh=list(mesh), ref_mesh=list(ref_mesh), ref_k=ref_k, ref_tries=ref_tries,
                                       batch_min=batch_min, order=order, workers=workers, profile=prof))
    return sel, rows, summ


def _why_keys(v):
    """причины отказа вердикта по частям: «диск 1: ресурс», «диск 2: разрушение», «отбор: …», ворота расчёта; эталон — с пометкой
    сетки"""
    pre = "" if v.get("check", "main") == "main" else f"{v['mesh'][0]}×{v['mesh'][1]} "
    if v.get("passed") is True:
        return []
    if _ccx_crashed(v):
        return [pre + "сбой: процесс ccx снят (код < 0)" + (", повтор" if v.get("retried") else "")]
    w = [x.strip() for x in str(v.get("why") or "").split(";") if x.strip()]
    if not w:
        w = ["без вердикта" if v.get("passed") is None else "отказ без причины"]
    return [pre + (x if not x.startswith("отбор:") else "отбор (быстрая оценка)") for x in w]


def verdict_summary(rows, classes=None, k=None, ref_k=None, rounds=None, seconds=None, params=None):
    """итог вердиктов CalculiX по классам: проверено и прошло на основной сетке (checked, passed), отказало (failed: CalculiX — нет;
    no_verdict: ворота расчёта не пройдены), отвергнуто CalculiX при пройденном отборе (rejected_by_ccx), эталон 640×96 (ref_*),
    повторено после сбоя ccx (retried, ref_retried: процесс снят — строка не в счёт проверенных), выбрано (selected), сверх
    нужного (surplus: прошли, но не понадобились), причины (why: причина → число), чем кончилось
    (stop: k — набрано k, exhausted — кончились допустимые по отбору, tries — упёрлись в потолок кандидатов, ref_tries — в потолок
    эталонных проверок, no_fast_feasible — допустимых по отбору нет), время: круги вызовов (стена), сумма времени расчётов дисков на элиту (ЦП одного потока); classes — состояние
    очередей ccx_select (без него — только счёт по строкам)"""
    out = {}
    for v in rows or []:
        cl = v.get("cls") or v.get("cool")
        c = out.setdefault(cl, dict(checked=0, passed=0, failed=0, no_verdict=0, rejected_by_ccx=0, ref_checked=0, ref_passed=0,
                                    ref_failed=0, ref_no_verdict=0, retried=0, ref_retried=0, why={}, why_examples=[],
                                    disk_seconds_main=0.0, disk_seconds_ref=0.0))
        ref = v.get("check", "main") == "ref"
        pre = "ref_" if ref else ""
        if v.get("retried"):
            c[pre + "retried"] = c.get(pre + "retried", 0) + 1
            for w in _why_keys(v):
                c["why"][w] = c["why"].get(w, 0) + 1
            continue
        c[pre + "checked"] += 1
        c[pre + "passed"] += v.get("passed") is True
        c[pre + "failed"] += v.get("passed") is False
        c[pre + "no_verdict"] += v.get("passed") is None
        c["rejected_by_ccx"] += bool(v.get("feasible_fast") and v.get("passed_disks") is False)
        c["disk_seconds_ref" if ref else "disk_seconds_main"] += float(v.get("disk_seconds") or 0.0)
        for w in _why_keys(v):
            c["why"][w] = c["why"].get(w, 0) + 1
        if v.get("passed") is not True and len(c["why_examples"]) < 5:
            c["why_examples"].append(dict(tag=v.get("tag"), rank_in_class=v.get("rank_in_class"), check=v.get("check", "main"),
                                          why=(str(v.get("why"))[:200] if v.get("why") else None),
                                          life_curve_min_h=v.get("ccx_life_curve_min_h"), burst_min=v.get("ccx_burst_min")))
    for cl, s in (classes or {}).items():
        c = out.setdefault(cl, dict(checked=0, passed=0, failed=0, no_verdict=0, rejected_by_ccx=0, ref_checked=0, ref_passed=0,
                                    ref_failed=0, ref_no_verdict=0, retried=0, ref_retried=0, why={}, why_examples=[],
                                    disk_seconds_main=0.0, disk_seconds_ref=0.0))
        sel = set(s["passed"])
        c.update(cells=s["n_cells"], candidates=s["n_fast"], queue=len(s["order"]), selected=len(s["passed"]),
                 selected_tags=[int(x) for x in s["passed"]], rejected=len(s["rejected"]),
                 surplus=sum(1 for x, v in s["main"].items() if v.get("passed") is True and x not in sel and x not in s["rejected"]),
                 near=len(s["near"]) if s["near"] else (1 if (not s["passed"] and s["rejected"]) else 0),
                 stop=("no_fast_feasible" if not s["n_fast"] else "k" if len(s["passed"]) >= (k or 0) else s.get("halt")
                       or ("tries" if len(s["order"]) < s["n_fast"] else "exhausted")))
    for c in out.values():
        c["disk_seconds_main"] = round(c["disk_seconds_main"], 1)
        c["disk_seconds_ref"] = round(c["disk_seconds_ref"], 1)
        c["disk_seconds_per_elite_main"] = round(c["disk_seconds_main"] / c["checked"], 1) if c["checked"] else None
        c["disk_seconds_per_elite_ref"] = round(c["disk_seconds_ref"] / c["ref_checked"], 1) if c["ref_checked"] else None
    if classes is None:
        return out
    tot = {key: sum(c.get(key, 0) for c in out.values()) for key in ("checked", "passed", "failed", "no_verdict", "rejected_by_ccx",
                                                                      "ref_checked", "ref_passed", "ref_failed", "ref_no_verdict",
                                                                      "retried", "ref_retried", "selected", "rejected", "surplus",
                                                                      "candidates")}
    why = {}
    for c in out.values():
        for w, n in c["why"].items():
            why[w] = why.get(w, 0) + n
    rr = rounds or []
    wall_main = sum(r["seconds"] for r in rr if r["check"] == "main")
    wall_ref = sum(r["seconds"] for r in rr if r["check"] == "ref")
    dm = sum(c["disk_seconds_main"] for c in out.values())
    dr = sum(c["disk_seconds_ref"] for c in out.values())
    tot.update(why=dict(sorted(why.items(), key=lambda t: -t[1])), rounds=len(rr), seconds=round(seconds or 0.0, 1),
               wall_seconds_main=round(wall_main, 1), wall_seconds_ref=round(wall_ref, 1),
               wall_seconds_per_elite_main=round(wall_main / tot["checked"], 1) if tot["checked"] else None,
               wall_seconds_per_elite_ref=round(wall_ref / tot["ref_checked"], 1) if tot["ref_checked"] else None,
               disk_seconds_per_elite_main=round(dm / tot["checked"], 1) if tot["checked"] else None,
               disk_seconds_per_elite_ref=round(dr / tot["ref_checked"], 1) if tot["ref_checked"] else None)
    return dict(by_class=dict(sorted(out.items(), key=lambda t: str(t[0]))), total=tot, params=params, rounds_detail=rr,
                k=k, ref_k=ref_k)


def verdict_brief(v):
    """сжатый вердикт CalculiX для записи элиты или затравки: срок по кривой ресурса (минимальная ×2 — ограничение) и по типовой
    кривой (life_typical_*, passed_disks_typical — прежняя, колонкой; не решает). Текучесть (turb_v2_ccx.verdict_disk, с 10.12):
    решающее (yield_ratio_max), колонки узла (yield_ratio_node_max) и осреднённого пика при R/2 и 2R (yield_sens_max) и пометка
    «условно» — у диска yield_note, у записи yield_note — пометки дисков с номером ступени (замечание проверки 10.12: без них проход,
    который держится на узле или радиусе шара, в элитах слияния выглядел обычным проходом); пометка не решает — passed тот же"""
    if v is None:
        return None
    lf = float(v.get("life_factor") or 1.0)
    ds = v.get("disks") or []
    lt = [d["life_curve_h"] * lf for d in ds if d.get("life_curve_h") is not None]
    pt = [d.get("passed_typical") for d in ds]
    notes = [f"диск {d.get('stage')}: {d['yield_note']}" for d in ds if d.get("yield_note")]
    return C._canon(dict(passed=v.get("passed"), passed_disks=v.get("passed_disks"), why=v.get("why"), mesh=v.get("mesh"),
                         check=v.get("check"), th_mesh=v.get("th_mesh"), life_curve=v.get("life_curve"), life_factor=v.get("life_factor"),
                         life_curve_min_h=v.get("ccx_life_curve_min_h"), burst_min=v.get("ccx_burst_min"),
                         yield_ratio_max=v.get("ccx_yield_ratio_max"),
                         yield_ratio_node_max=v.get("ccx_yield_ratio_node_max"), yield_sens_max=v.get("ccx_yield_sens_max"),
                         yield_note="; ".join(notes) or None, life_typical_min_h=min(lt) if lt else None,
                         passed_disks_typical=(None if (not pt or any(p is None for p in pt)) else all(pt)),
                         disk_seconds=v.get("disk_seconds"),
                         disks=[dict(stage=d.get("stage"), cooled=d.get("cooled"), inserted=d.get("inserted"), flow=d.get("flow"),
                                     T_blade_C=d.get("T_blade_C"), T_rim_fast_C=d.get("T_rim_fast_C"), T_rim_max_C=d.get("T_rim_max_C"),
                                     fast_life_h=d.get("fast_life_h"), life_curve_h=d.get("life_curve_h"),
                                     life_typical_h=(d["life_curve_h"] * lf if d.get("life_curve_h") is not None else None),
                                     burst=d.get("burst"), yield_ratio=d.get("yield_ratio"), yield_ratio_node=d.get("yield_ratio_node"),
                                     yield_sens=d.get("yield_sens"), yield_note=d.get("yield_note"),
                                     governed_by=d.get("life_governed_by"), passed=d.get("passed"),
                                     passed_typical=d.get("passed_typical"), why=d.get("why"))
                                for d in ds]))


def elite_records(comp, arch, sel, verdicts=None):
    """записи элит. verdicts — строки ccx_select (вердикт CalculiX): тогда feasible = отбор пройден И вердикт CalculiX основной
    сетки прошёл И (если была) эталонная проверка прошла — допустимость решает CalculiX (решение владельца 04.12 (1)); без вердикта
    — недопустима (статус не повышается); feasible_fast — итог отбора колонкой. Без verdicts: турбина при DISK_MODE "select" —
    feasible None (допустимость не решена: вердикта CalculiX нет), candidate = отбор пройден, admissible_by "none" (ревью 04.12: файл
    кандидатов elites --tries с feasible True по одному отбору коммитился до вердикта); иначе (колесо, режим "fast") — как раньше
    (feasible = отбор, admissible_by "fast_select"). Потребители, которым нужен итог отбора, читают feasible_fast"""
    import turb_v2 as T2
    import blade_geom as BG
    out = []
    ccx = verdicts is not None
    vv = [v for v in (verdicts or []) if v.get("cell") is not None and not v.get("retried")]      # сорванный и повторённый — не итог
    vmain = {int(v["cell"]): v for v in vv if v.get("check", "main") == "main"}
    vref = {int(v["cell"]): v for v in vv if v.get("check") == "ref"}
    for rank, (c, near) in enumerate(sel):
        r = evaluate(comp, arch.G[c])
        m = r["meta"]
        genes = T2.decode(arch.G[c]) if comp.startswith("turb2") else BG.decode("comp2", arch.G[c])
        vm, vr = vmain.get(int(c)), vref.get(int(c))
        undecided = (not ccx) and comp.startswith("turb2") and T2.DISK_MODE == "select"
        if ccx:
            feas = bool(r["feasible"] and vm is not None and vm.get("passed") is True and (vr is None or vr.get("passed") is True))
        elif undecided:
            feas = None
        else:
            feas = bool(r["feasible"])
        out.append(dict(id=f"{comp}-{int(c):04d}", cell=int(c), rank=rank, f=r["f"], feasible=feas, feasible_fast=bool(r["feasible"]),
                        candidate=bool(r["feasible"]) if undecided else None,
                        admissible_by=("ccx" if ccx else ("none" if undecided else "fast_select")), near_feasible=bool(near),
                        genes=genes, g=arch.G[c].tolist(), d=np.asarray(r["d"]).tolist(),
                        profile=CONFIG["profiles"].get(comp), meta=C._canon({k: v for k, v in m.items() if k != "novelty_vec"}),
                        cls=(m.get("cool") if comp.startswith("turb2") else None), ccx_verdict=verdict_brief(vm),
                        ccx_ref=verdict_brief(vr)))
    return out


def write_elites(comp, recs, path, part=None, selection=None):
    d = dict(comp="comp2" if comp == "comp2k" else comp, comp_v2=comp, part=part, profile=CONFIG["profiles"].get(comp), elites=recs,
             note="comp2k: загрузка диска × 1,17 (turb_v2.K_COMP2); CalculiX — ccx_elites.py (колесо), turb_v2_ccx.py (диски турбины)",
             **({"selection": selection} if selection else {}))
    with open(path, "w", encoding="utf-8") as f:
        json.dump(C._canon(d), f, ensure_ascii=False)
    return path


# =========================================================================== команды


SMT_GAIN = 1.25       # гипотеза (не мерено): пропускная способность ядра с двумя потоками ×1,25 против одного


def physical_cores():
    """число физических ядер по sysfs (наборы thread_siblings_list); не удалось — None"""
    try:
        sets = {open(p).read().strip() for p in glob.glob("/sys/devices/system/cpu/cpu[0-9]*/topology/thread_siblings_list")}
        return len(sets) or None
    except OSError:
        return None


def smt_scale(workers):
    """множитель числа оценок острова, если процессов больше физических ядер (запасной c7i.16xlarge: 64 потока на 32 ядрах):
    при равном числе оценок расчёт ушёл бы за срок задачи и пропали бы все острова компонента"""
    phys = physical_cores()
    if not phys or phys >= workers:
        return 1.0, phys
    return min(1.0, phys * SMT_GAIN / workers), phys


def _write_summary(a, summary, t0):
    summary["seconds"] = round(time.time() - t0, 1)
    with open(os.path.join(a.out, f"part_{a.part:03d}_summary.json"), "w", encoding="utf-8") as f:
        json.dump(C._canon(summary), f, ensure_ascii=False, indent=1)


def cmd_part(a):
    """часть прогона AWS: (1) острова всех компонентов → слияние → part_<comp>_<P>.json; (2) элиты части: без --ccx — отбор
    select_elites, с --ccx у турбины — допустимость решает вердикт CalculiX (ccx_select), колесо — ccx_elites. Шаги разнесены
    (с 04.12): долгий вердикт CalculiX одного компонента не отнимает срок у островов следующего — при выходе за срок теряются
    только элиты части, архивы островов уже записаны"""
    t0 = time.time()
    summary = dict(part=a.part, n_parts=a.n_parts, comps={})
    evals_by = {k: int(v) for k, v in (kv.split("=") for kv in a.evals_by.split(",") if kv)} if a.evals_by else {}
    workers = a.workers or os.cpu_count() or 1
    sc, phys = smt_scale(workers) if a.smt_scale else (1.0, None)
    summary.update(workers=workers, physical_cores=phys, evals_scale=sc)
    if sc < 1.0:
        evals_by = {k: max(100, int(round(v * sc, -2))) for k, v in evals_by.items()}
        a.evals = max(100, int(round(a.evals * sc, -2)))
    done = {}
    for comp in a.comps.split(","):
        tc = time.time()
        isl = C.islands_of_part(a.part, a.n_parts, a.n_islands)
        d_isl = os.path.join(a.out, "islands")
        res = run_islands(comp, isl, evals_by.get(comp, a.evals), a.scale, d_isl, a.workers)
        manifest = [dict(island=r["island"], seed=r["seed"], n_evals=r["n_evals"], config_hash=r["config_hash"], code_hash=r["code_hash"],
                         digest=archive_from_dict(r["archive"], make_archive(comp, a.scale).C).digest(), feasible_cells=r["feasible_cells"],
                         n_errors=r.get("n_errors", 0), seconds=r["seconds"]) for r in res]
        arch, rep = merge(comp, [d_isl], a.n_islands, a.scale, allow_partial=True)
        with open(os.path.join(a.out, f"part_{comp}_{a.part:03d}.json"), "w", encoding="utf-8") as f:
            json.dump(dict(comp=comp, part=a.part, n_parts=a.n_parts, n_islands=a.n_islands, islands=manifest, config_hash=config_hash(a.scale),
                           code_hash=code_hash(), archive=arch.to_dict()), f, ensure_ascii=False)
        for r in res:
            try:
                os.remove(os.path.join(d_isl, f"island_{comp}_{r['island']:04d}.json"))
            except OSError:
                pass
        done[comp] = (arch, rep)
        summary["comps"][comp] = dict(islands=len(isl), evals=sum(m["n_evals"] for m in manifest), filled=rep["filled"],
                                      feasible_cells=rep["feasible_cells"], by_class=rep.get("by_class"), elites=None, ccx=None,
                                      seconds_islands=round(time.time() - tc, 1))
        _write_summary(a, summary, t0)
    for comp, (arch, rep) in done.items():
        tc = time.time()
        cc, vrows = None, None
        if a.ccx and comp.startswith("turb2"):
            # решение владельца 04.12 (1): допустимость элит части решает вердикт CalculiX дисков (отвергнутую заменяет следующая
            # элита ниши, пока не наберётся k или не кончатся кандидаты); k, потолки, сетки 320×48 / 640×96 — параметры --ccx-*;
            # строки вердиктов — ccx_verdict_<comp>_part<P>.json
            sel, vrows, cc = ccx_select(comp, arch, a.k, workers, a.ccx_tries, mesh=a.ccx_mesh, ref_mesh=a.ccx_ref_mesh,
                                        ref_k=a.ccx_ref_k, batch_min=a.ccx_batch, order=a.ccx_order, ref_tries=a.ccx_ref_tries)
            with open(os.path.join(a.out, f"ccx_verdict_{comp}_part{a.part:03d}.json"), "w", encoding="utf-8") as f:
                json.dump(C._canon(dict(comp=comp, part=a.part, n_parts=a.n_parts, code_hash=code_hash(), config_hash=config_hash(a.scale),
                                        summary=cc, rows=vrows)), f, ensure_ascii=False)
            t = cc["total"]
            print(f"{comp}: CalculiX — проверено {t['checked']} (+{t['ref_checked']} эталон), отказало {t['failed']} "
                  f"(+{t['ref_failed']} эталон), без вердикта {t['no_verdict']} (+{t['ref_no_verdict']} эталон), повтор после сбоя ccx "
                  f"{t['retried']} (+{t['ref_retried']} эталон), выбрано {t['selected']}; "
                  f"{t['wall_seconds_per_elite_main']} с на элиту (стена), причины {t['why']}", flush=True)
        else:
            sel = select_elites(comp, arch, a.k)
        recs = elite_records(comp, arch, sel, vrows)
        p = write_elites(comp, recs, os.path.join(a.out, f"elites_{comp}_part{a.part:03d}.json"), a.part)
        if a.ccx and recs and not comp.startswith("turb2"):
            import ccx_elites as CE
            cc = CE.check_file(p, os.path.join(a.out, "ccx"), workers=a.workers).get("summary")
        summary["comps"][comp].update(elites=len(recs), elites_feasible=sum(1 for r in recs if r["feasible"] is True),
                                      elites_select=sum(1 for r in recs if r["feasible_fast"]), ccx=cc,
                                      seconds_elites=round(time.time() - tc, 1))
        _write_summary(a, summary, t0)
    print(json.dumps(C._canon(summary), ensure_ascii=False)[:2000])


def merge_parts(comp, dirs, n_islands, scale, allow_partial=False):
    files = []
    for d in dirs:
        files += sorted(glob.glob(os.path.join(d, "**", f"part_{comp}_*.json"), recursive=True))
    cfg = config_hash(scale)
    seen, dup, bad = {}, [], []
    arch, n_ev = None, 0
    cen = make_archive(comp, scale).C
    extra, bad_n = [], []
    for fp in files:
        d = json.load(open(fp, encoding="utf-8"))
        ok = True
        if int(d.get("n_islands", n_islands)) != n_islands:
            bad_n.append(int(d.get("part", -1)))
            ok = False
        for m in d["islands"]:
            i = int(m["island"])
            if i in seen:
                dup.append(i)
                ok = False
            if m["config_hash"] != cfg:
                bad.append(i)
                ok = False
            if not 0 <= i < n_islands:
                extra.append(i)
                ok = False
            seen[i] = m
        if ok or allow_partial:
            a = archive_from_dict(d["archive"], cen)
            arch = a if arch is None else arch.merge(a)
            n_ev += sum(int(m["n_evals"]) for m in d["islands"])
    codes = sorted({m["code_hash"] for m in seen.values()})
    missing = [i for i in range(n_islands) if i not in seen]
    rep = dict(comp=comp, parts=len(files), expected=n_islands, received=len(seen), missing=missing, duplicates=sorted(set(dup)),
               config_mismatch=sorted(set(bad)), code_hashes=codes, n_evals_total=n_ev, extra=sorted(set(extra)),
               n_islands_mismatch_parts=sorted(set(bad_n)))
    rep["complete"] = not (missing or dup or bad or len(codes) > 1 or extra or bad_n)
    if not rep["complete"] and not allow_partial:
        raise ValueError(f"части неполны или несогласованы: нет островов {len(missing)}, повторы {len(set(dup))}, "
                         f"чужая конфигурация {len(set(bad))}, версий кода {len(codes)}, лишних островов {len(set(extra))}, "
                         f"частей с другим числом островов {len(set(bad_n))}")
    rep["filled"] = int(arch.filled.sum()) if arch is not None else 0
    rep.update(class_report(comp, arch))
    rep["digest"] = arch.digest() if arch is not None else None
    return arch, rep


def cmd_merge_parts(a):
    arch, rep = merge_parts(a.comp, a.inp, a.n_islands, a.scale, a.allow_partial)
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(dict(report=rep, archive=arch.to_dict()), f, ensure_ascii=False)
    print(json.dumps(C._canon(rep), ensure_ascii=False)[:2000])


def reeval_archive(comp, arch, scale, workers=1):
    """переоценка слитого архива текущей моделью (ревью 10.12.2026, предложение 8 внешнего ревью: кандидаты 6ddd отобраны моделью до
    c19d2c7 — M₂ у втулки): геном каждой занятой ячейки — оценка заново тем же путём, что в островах (make_evaluator: slim_meta,
    упавшая оценка — не в архив), вставка в новый пустой архив того же устройства (try_add: ячейка — по новому дескриптору, в
    ячейке — лучшая пригодность). Геномы, вытесненные при слиянии островов, не восстанавливаются: их в архиве нет.
    Возврат: (архив, отчёт: сколько оценено, ошибок, сменили ячейку, допустимых до и после, ставшие допустимыми и недопустимыми)"""
    new = make_archive(comp, scale)
    cells = [int(c) for c in arch.elites()]
    G = np.asarray([arch.G[c] for c in cells], float)
    ev = make_evaluator(comp)
    if workers > 1 and len(cells) > 1:
        from concurrent.futures import ProcessPoolExecutor
        chunks = [G[i::workers] for i in range(workers)]
        with ProcessPoolExecutor(workers) as ex:
            parts = list(ex.map(_eval_chunk, [comp] * workers, chunks))
        res = [None] * len(cells)
        for i, part in enumerate(parts):
            res[i::workers] = part
    else:
        res = ev(G)
    rep = dict(n=len(cells), errors=0, moved=[], became_feasible=[], became_infeasible=[], why_before={})
    for c, g, r in zip(cells, G, res):
        if not r.get("feasible", True) or r.get("d") is None:
            rep["errors"] += 1
            continue
        was = is_feasible(arch.meta[c])
        now = r.get("ok", True) and is_feasible(r.get("meta"))
        if now and not was:
            rep["became_feasible"].append(c)
            rep["why_before"][str(c)] = (arch.meta[c] or {}).get("why")
        elif was and not now:
            rep["became_infeasible"].append(c)
        nc = int(new.index(np.asarray(r["d"], float)))
        if nc != c:
            rep["moved"].append([c, nc])
        new.try_add(g, r["f"], r["d"], r.get("meta"))
    rep["feasible_after_cells"] = int(sum(1 for c in new.elites() if is_feasible(new.meta[c])))
    rep["feasible_before_cells"] = int(sum(1 for c in arch.elites() if is_feasible(arch.meta[c])))
    rep["filled_before"], rep["filled_after"] = len(cells), int(new.filled.sum())
    return new, rep


def _eval_chunk(comp, G):
    return make_evaluator(comp)(G)


def cmd_elites(a):
    """элиты слитого архива. --tries N: по классу N кандидатов в порядке class_order (сверх k — запас для «следующей элиты
    ниши»): их вердикт CalculiX — задачи jobs_turb_v2_ccx_elites.json (turb2) и jobs_turb_v2_ccx_elites_full.json (turb2full;
    turb_v2_ccx.py verdict --profile), отбор k прошедших — turb_v2_ccx.py verdict-merge --profile (файл — один компонент).
    --reeval: ячейки архива — переоценка текущей моделью (reeval_archive), иначе мета ячеек — модели прогона слияния. В файле —
    блок selection: архив (имя, sha256, code_hash его частей), k, tries, model_hash (только при --reeval: модель, которой отобраны
    кандидаты; turb_v2_ccx.py verdict и make_jobs_turb_v2.py сверяют его с текущей), отчёт переоценки"""
    import turb_v2 as T2
    d = json.load(open(a.merged, encoding="utf-8"))
    arch = archive_from_dict(d["archive"], make_archive(a.comp, a.scale).C)
    rep = None
    if getattr(a, "reeval", False):
        arch, rep = reeval_archive(a.comp, arch, a.scale, getattr(a, "workers", 1) or 1)
    sel = select_elites(a.comp, arch, a.k, tries=a.tries)
    recs = elite_records(a.comp, arch, sel)
    rank = {}
    for r in recs:
        if r.get("cls"):
            r["rank_in_class"] = rank[r["cls"]] = rank.get(r["cls"], -1) + 1
    sha = hashlib.sha256(open(a.merged, "rb").read()).hexdigest()
    selection = dict(merged=os.path.basename(a.merged), merged_sha256=sha, merged_code_hashes=(d.get("report") or {}).get("code_hashes"),
                     k=a.k, tries=a.tries, reeval=rep is not None, model_hash=T2.model_hash() if rep is not None else None,
                     code_hash=code_hash() if rep is not None else None, reeval_report=rep,
                     note=("ячейки переоценены текущей моделью (reeval_archive), отбор и записи — ею" if rep is not None else
                           "ячейки и мета — архива слияния (модель частей прогона); записи элит — оценка текущей моделью"))
    write_elites(a.comp, recs, a.out, selection=selection)
    print(f"{len(recs)} элит (k {a.k}, кандидатов на класс до {a.tries or a.k}) → {a.out}"
          + (f"; переоценка: {json.dumps({k: (len(v) if isinstance(v, (list, dict)) else v) for k, v in rep.items()}, ensure_ascii=False)}"
             if rep else ""))


def summarize_class(arch, comp):
    """лучшие по классам: КПД, масса, детали, воздух, ресурс (наименьший по лопаткам и дискам)"""
    out = {}
    if not comp.startswith("turb2"):
        return out
    import turb_v2 as T2
    for cl in T2.COOL_NAMES:
        cells = [c for c in arch.elites() if arch.meta[c] and arch.meta[c].get("cool") == cl and is_feasible(arch.meta[c])]
        if not cells:
            near = [c for c in arch.elites() if arch.meta[c] and arch.meta[c].get("cool") == cl]
            out[cl] = dict(feasible=0, filled=len(near), best_viol=min((float(arch.meta[c].get("viol") or 0) for c in near), default=None),
                           why_nearest=(arch.meta[min(near, key=lambda c: float(arch.meta[c].get("viol") or 0))].get("why") if near else None))
            continue
        best = max(cells, key=lambda c: arch.F[c])
        light = min(cells, key=lambda c: arch.meta[c].get("mass_kg") or 1e9)
        few = min(cells, key=lambda c: (arch.meta[c].get("parts") or 1e9, -arch.F[c]))

        def row(c):
            m = arch.meta[c]
            st = m.get("stages") or []
            return dict(cell=int(c), f=float(arch.F[c]), eta=m.get("eta"), eta_eq=m.get("eta_eq"), nst=m.get("nst"), mass_kg=m.get("mass_kg"),
                        J_kgm2=m.get("J_kgm2"), parts=m.get("parts"), parts_unique=m.get("parts_unique"), x_cool=m.get("x_cool_total"),
                        Dtip=m.get("Dtip"), life_curve=m.get("life_curve"),
                        # срок по кривой ресурса (минимальная ×2 — ограничение); по типовой (прежняя) — колонкой *_typical_h
                        life_blade_min_h=min((s.get("life_curve_h", s["life_h"]) for s in st), default=None),
                        life_disk_min_h=min((s.get("disk_life_curve_h", s["disk_life_h"]) for s in st), default=None),
                        life_blade_min_typical_h=min((s["life_h"] for s in st), default=None),
                        life_disk_min_typical_h=min((s["disk_life_h"] for s in st), default=None),
                        blisks=sum(1 for s in st if s.get("blisk")))
        etas = [arch.meta[c].get("eta") for c in cells]
        out[cl] = dict(feasible=len(cells), by_nst={str(n): len([c for c in cells if arch.meta[c].get("nst") == n]) for n in (2, 3, 4)},
                       eta_range=[min(etas), max(etas)], best=row(best), lightest=row(light), fewest_parts=row(few))
    return out


def _first_why(m):
    w = (m or {}).get("why")
    return None if w is None else str(w).split(";")[0].strip()


def compare_v1(feasible_recs=()):
    """«сумма прячет потерю»: элиты v1 (15.11) — в модели v1 и в v2 (класс U, 3 ступени, профиль «full» — тот же маршрут
    изготовления, что у гена v1; и классы K/3, K2/4); колесо ступени 2 — v1 против ×1,17; допустимые элиты v2 — с горячим
    полем диска (без обдува обода)"""
    import turb_v2 as T2
    import blade_eval as BE
    out = dict(turb=[], comp2=[], hot_disk=[])
    for eid, g1 in v1_elites("turb"):
        r1 = BE.evaluate("turb", g1)
        row = dict(id=eid, f_v1=r1["f"], feasible_v1=r1["feasible"], viol_v1=r1["meta"].get("viol"), why_v1=_first_why(r1["meta"]))
        for tag, cl, n, prof in (("U3_full", "U", 3, "full"), ("U3_simple", "U", 3, "simple"), ("K3_simple", "K", 3, "simple"),
                                 ("K2_4_simple", "K2", 4, "simple")):
            r2 = T2.evaluate(np.asarray(T2.from_v1_genes(g1, cl, n)), prof)
            row[tag] = dict(f=r2["f"], feasible=r2["feasible"], viol=r2["meta"].get("viol"), why=_first_why(r2["meta"]),
                            eta=r2["meta"].get("eta"))
        out["turb"].append(row)
    t = out["turb"]
    out["turb_summary"] = dict(
        n=len(t), worse_U3_full=sum(1 for r in t if r["U3_full"]["f"] < r["f_v1"] - 1e-9),
        better_U3_full=sum(1 for r in t if r["U3_full"]["f"] > r["f_v1"] + 1e-9),
        feasible_v1=sum(1 for r in t if r["feasible_v1"]), feasible_U3_full=sum(1 for r in t if r["U3_full"]["feasible"]),
        feasible_K3=sum(1 for r in t if r["K3_simple"]["feasible"]), feasible_K2_4=sum(1 for r in t if r["K2_4_simple"]["feasible"]),
        note="f у недопустимых = −1000 − нарушение: «хуже» = нарушение выросло")
    for eid, g in v1_elites("comp2"):
        r1 = BE.evaluate("comp2", g)
        r2 = T2.eval_comp2k(np.asarray(g))
        out["comp2"].append(dict(id=eid, f_v1=r1["f"], feasible_v1=r1["feasible"], u_disk_v1=r1["meta"].get("u_disk"),
                                 f_k=r2["f"], feasible_k=r2["feasible"], u_disk_k=r2["meta"].get("u_disk"), why_k=_first_why(r2["meta"])))
    c = out["comp2"]
    out["comp2_summary"] = dict(n=len(c), feasible_v1=sum(1 for r in c if r["feasible_v1"]), feasible_k=sum(1 for r in c if r["feasible_k"]),
                                became_infeasible=sum(1 for r in c if r["feasible_v1"] and not r["feasible_k"]))
    for rec in feasible_recs:
        r = T2.evaluate(np.asarray(rec["g"]), rec.get("profile") or "simple", disk_field="hot")
        st = r["meta"].get("stages") or []
        out["hot_disk"].append(dict(id=rec["id"], cool=rec["meta"].get("cool"), feasible_hot=r["feasible"], why_hot=_first_why(r["meta"]),
                                    disk_life_min_h=min((s["disk_life_h"] for s in st), default=None),
                                    disk_life_curve_min_h=min((s["disk_life_curve_h"] for s in st), default=None),
                                    disk_burst_min=min((s["disk_burst"] for s in st), default=None)))
    h = out["hot_disk"]
    out["hot_disk_summary"] = dict(n=len(h), feasible_hot=sum(1 for r in h if r["feasible_hot"]))
    return out


def compare_prev(path):
    """«сумма прячет потерю» при правке модели: элиты прошлого итога (turb_v2_mini_results.json) пересчитываются текущей
    моделью в своём профиле — сколько стало хуже, лучше, сколько потеряли или получили допустимость"""
    import turb_v2 as T2
    d = json.load(open(path, encoding="utf-8"))
    rows = []
    for comp in ("turb2", "turb2full"):
        for e in (d.get("comps", {}).get(comp) or {}).get("elites", []):
            r = T2.evaluate(T2.upgrade_genome(e["g"]), e.get("profile") or CONFIG["profiles"][comp])
            rows.append(dict(id=e["id"], cool=e["meta"].get("cool"), nst=e["meta"].get("nst"), f_old=e["f"], f_new=r["f"],
                             feasible_old=bool(e["feasible"]), feasible_new=bool(r["feasible"]), eta_old=e["meta"].get("eta"),
                             eta_new=r["meta"].get("eta"), why_new=_first_why(r["meta"])))
    summ = dict(source=os.path.basename(path), code_hash_old=d.get("code_hash"), n=len(rows),
                worse=sum(1 for r in rows if r["f_new"] < r["f_old"] - 1e-9), better=sum(1 for r in rows if r["f_new"] > r["f_old"] + 1e-9),
                lost_feasible=sum(1 for r in rows if r["feasible_old"] and not r["feasible_new"]),
                gained_feasible=sum(1 for r in rows if r["feasible_new"] and not r["feasible_old"]),
                feasible_old=sum(1 for r in rows if r["feasible_old"]), feasible_new=sum(1 for r in rows if r["feasible_new"]),
                why_lost=sorted({r["why_new"] for r in rows if r["feasible_old"] and not r["feasible_new"]}, key=str))
    return dict(summary=summ, rows=rows)


SEED_PLAN = {3: (4, 160), 4: (4, 160), 2: (2, 80)}      # ступеней → (стартов на слой, оценок на старт)


def _seed_job(args):
    """(1+λ)-ES от старта в своём слое (класс и число ступеней не мутируют): λ 8, σ0 0,02, правило 1/5 (σ ∈ 0,002…0,1);
    цель — f (недопустимые: −1000 − нарушение); возврат — все найденные допустимые"""
    cool, nst, j, g0, budget, profile = args
    import turb_v2 as T2
    rng = C.rng_of(CONFIG["run_key"], "seeds", cool, nst, j)
    mask = np.ones(len(g0))
    mask[[T2.GENE_NAMES.index("cool"), T2.GENE_NAMES.index("nst")]] = 0.0

    def ev(g):
        try:
            r = T2.evaluate(g, profile)
        except (ValueError, ZeroDivisionError, OverflowError, FloatingPointError):
            return -1e9, None
        return float(r["f"]), r
    x = np.asarray(g0, float)
    fx, rx = ev(x)
    n, lam, sigma, found = 1, 8, 0.02, []

    def keep(g, r):
        m = r["meta"]
        found.append(dict(g=np.asarray(g, float).tolist(), f=float(r["f"]), eta=m["eta"], mass_kg=m["mass_kg"], parts=m["parts"],
                          x_cool=m["x_cool_total"], sig120_max=m["sig120_max"], Mw3_tip_last=m["Mw3_tip_last"],
                          life_ratio_min=m["life_ratio_min"], life_ok_min_curve=m["life_ok_min_curve"], life_extrap=m["life_extrap"],
                          blade_life_min_h=min(s["life_h"] for s in m["stages"]), disk_life_min_h=min(s["disk_life_h"] for s in m["stages"]),
                          # по кривой ресурса (ограничение; blade_/disk_life_min_h выше — по типовой кривой, прежняя колонкой)
                          blade_life_curve_min_h=min(s["life_curve_h"] for s in m["stages"]),
                          disk_life_curve_min_h=min(s["disk_life_curve_h"] for s in m["stages"]),
                          novelty_vec=m["novelty_vec"]))
    if rx is not None and rx["feasible"]:
        keep(x, rx)
    while n + lam <= budget:
        X = C.clip01(x + sigma * rng.standard_normal((lam, len(x))) * mask)
        res = [ev(g) for g in X]
        n += lam
        F = np.array([fr[0] for fr in res])
        for g, (f, r) in zip(X, res):
            if r is not None and r["feasible"]:
                keep(g, r)
        ps = float(np.mean(F > fx))
        jb = int(np.argmax(F))
        if F[jb] > fx:
            x, fx, rx = X[jb], float(F[jb]), res[jb][1]
        sigma = float(np.clip(sigma * (1.5 if ps > 0.2 else 0.85), 0.002, 0.1))
    return dict(cool=cool, nst=nst, start=j, evals=n, best_f=fx, why=_first_why((rx or {}).get("meta")), found=found,
                best_brief=_shortfall((rx or {}).get("meta")))


def _shortfall(m):
    """чего не хватает лучшему геному старта: ступень с наименьшим запасом ресурса (лопатка или диск по кривой ресурса) —
    T металла и допустимая по кривой, σ, сроки лопатки и диска, обод"""
    st = (m or {}).get("stages") or []
    if not st:
        return None
    s = min(st, key=lambda x: min(x["life_curve_h"], x["disk_life_curve_h"]))
    return dict(stage=s["stage"], T_metal_C=s["T_metal_C"], T_allow_C=s["T_allow_C"], dT_metal_K=s["T_metal_C"] - s["T_allow_C"],
                sig_MPa=s["sig_MPa"], blade_life_curve_h=s["life_curve_h"], disk_T_rim_C=s["disk_T_rim_C"], disk_life_curve_h=s["disk_life_curve_h"],
                why=m.get("why"))


def seed_search(starts, workers=2, profile="simple", k=5, plan=None, slabs=None):
    """затравка: для каждого слоя (класс × 2–4 ступени) старты — данные геномы с классом и числом ступеней слоя, из них лучшие
    по f → (1+λ)-ES. Из допустимых по быстрой оценке — порядок слоя: верхняя половина по f (не меньше k) жадным max-min по
    признакам новизны, затем остальные (ranked; первые k — прежний выбор). Возврат: затравки (первые k слоя), счётчики, слои без
    допустимых, ranked"""
    import turb_v2 as T2
    plan = plan or SEED_PLAN
    slabs = slabs or [(c, n) for n in (3, 4, 2) for c in T2.COOL_NAMES]
    jobs, pre = [], {}
    for cool, nst in slabs:
        cand = []
        for g in starts:
            p = T2.decode(T2.upgrade_genome(g))
            p.update(cool=T2.COOL_NAMES.index(cool), nst=nst)
            x = T2.encode(p)
            cand.append((T2.evaluate(x, profile)["f"], x))
        cand.sort(key=lambda t: -t[0])
        n_start, budget = plan[nst]
        pre[(cool, nst)] = len(cand)
        jobs += [(cool, nst, j, x.tolist(), budget, profile) for j, (_, x) in enumerate(cand[:n_start])]
    if workers > 1:
        with Pool(min(workers, len(jobs))) as pool:
            res = list(pool.imap(_seed_job, jobs))
    else:
        res = [_seed_job(j) for j in jobs]
    seeds, counts, not_found, ranked = [], {}, [], {}
    for cool, nst in slabs:
        rr = [r for r in res if (r["cool"], r["nst"]) == (cool, nst)]
        found = [f for r in rr for f in r["found"]]
        uniq = {}
        for f in found:
            uniq.setdefault(tuple(np.round(f["g"], 12)), f)
        found = sorted(uniq.values(), key=lambda f: -f["f"])
        counts[f"{cool}-{nst}"] = dict(evals=pre[(cool, nst)] + sum(r["evals"] for r in rr), starts=len(rr), feasible_found=len(found),
                                       best_f_by_start=[r["best_f"] for r in rr], why_best_infeasible=[r["why"] for r in rr if r["best_f"] < -999],
                                       shortfall_best=(_canon_brief(max(rr, key=lambda r: r["best_f"]).get("best_brief"))
                                                       if rr and max(r["best_f"] for r in rr) < -999 else None))
        if not found:
            not_found.append(f"{cool}-{nst}")
            continue
        top = found[:max(k, len(found) // 2)]
        V = np.array([f["novelty_vec"] for f in top], float)
        chosen, dmin = [0], np.linalg.norm(V - V[0], axis=1)
        dmin[0] = -1.0
        while len(chosen) < len(top):
            j = int(np.argmax(dmin))
            chosen.append(j)
            dmin = np.minimum(dmin, np.linalg.norm(V - V[j], axis=1))
            dmin[chosen] = -1.0
        order = [top[j] for j in chosen] + found[len(top):]
        ranked[f"{cool}-{nst}"] = []
        for i, f in enumerate(order):
            f = dict(f)
            f.pop("novelty_vec")
            rec = dict(id=f"seed-{cool}-{nst}-{i}", cool=cool, nst=nst, rank_in_slab=i, **f)
            ranked[f"{cool}-{nst}"].append(rec)
            if i < k:
                seeds.append(rec)
    return seeds, counts, not_found, ranked


def _canon_brief(b):
    return None if b is None else {k: (float(v) if isinstance(v, (np.floating, np.integer)) else v) for k, v in b.items()}


def cached_verdict(rows, verdict=None, mesh=None, th_mesh=None):
    """вердикт с повторным использованием строк прошлого прогона (--verdict-cache): тот же геном (побитно), тот же хэш кода
    прогона (code_hash: модель, turb_v2_ccx.py, disc_thermal.py, этот модуль), та же кривая ресурса, правило обода, сетка прочности
    и тепловая сетка — строка берётся из кэша, иначе считается (до ревью 04.12 сверялись только хэш модели, кривая и правило обода:
    правка turb_v2_ccx.py или disc_thermal.py кэш не сбрасывала). Для пересборки файла затравки тем же кодом без повтора CalculiX"""
    import turb_v2 as T2
    import turb_v2_ccx as TC
    if verdict is None:
        verdict = TC.verdict_elites
    mesh = list(mesh or TC.MESH_REF)
    th_mesh = list(th_mesh or TC.TH_MESH)
    code = code_hash()
    key = lambda g: tuple(float(x) for x in g)                                   # noqa: E731
    cache = {}
    for r in rows or []:
        if r.get("g") is not None and r.get("code_hash") == code and r.get("model_hash") == T2.model_hash() \
                and r.get("life_curve") == T2.LIFE_CURVE and r.get("disk_rim") == T2.DISK_RIM and list(r.get("mesh") or []) == mesh \
                and list(r.get("th_mesh") or []) == th_mesh:
            cache[key(r["g"])] = r
    stats = dict(hit=0, miss=0, n_rows=len(rows or []), usable=len(cache), code_hash=code)

    def run(items, workers=1):
        out, todo = [None] * len(items), []
        for i, (g, tag, prof) in enumerate(items):
            c = cache.get(key(g))
            if c is not None:
                out[i] = dict(c, tag=tag)
                stats["hit"] += 1
            else:
                todo.append(i)
        if todo:
            res = verdict([items[i] for i in todo], workers)
            for i, r in zip(todo, res):
                out[i] = dict(r, g=[float(x) for x in items[i][0]], model_hash=T2.model_hash(), code_hash=code)
                stats["miss"] += 1
        return out
    run.stats = stats
    return run


def verify_seeds(ranked, k=5, workers=2, tries=None, verdict=None):
    """решение владельца 04.12 (1): в затравку — только геномы, чьи диски прошли вердикт CalculiX (turb_v2_ccx.verdict_elites,
    сетка 320×48; эталона 640×96 здесь нет — вторая проверка затравки отдельно: turb_v2_ccx.py seeds-check); по слою кандидаты в
    порядке ranked, отвергнутого заменяет следующий, пока не наберётся k или не кончатся tries. Возврат: затравки (с вердиктом),
    строки всех вердиктов"""
    if verdict is None:
        import turb_v2_ccx as TC
        verdict = TC.verdict_elites
    tries = tries or 3 * k
    seeds, rows = [], []
    for slab, cand in ranked.items():
        cand = cand[:tries]
        ok, i = [], 0
        while len(ok) < k and i < len(cand):
            batch = cand[i:i + k - len(ok)]
            i += len(batch)
            for c, v in zip(batch, verdict([(c["g"], c["id"], "simple") for c in batch], workers)):
                rows.append(dict(v, slab=slab, rank_in_slab=c["rank_in_slab"]))
                if v.get("passed") is True:
                    ok.append(dict(c, ccx_verdict=verdict_brief(v)))
        for j, c in enumerate(ok):
            c["id_search"] = c["id"]
            c["id"] = f"seed-{slab}-{j}"
        seeds += ok
    return seeds, rows


def cmd_seeds(a):
    import turb_v2 as T2
    src = json.load(open(a.starts, encoding="utf-8"))
    starts = list(src.get("starts") or [])
    ids = list(src.get("starts_ids") or [f"start-{i:02d}" for i in range(len(starts))])
    if a.add_prev_seeds or not starts:           # прежние затравки — тоже старты (с их id: по ним считается «стало хуже»)
        for i in {s["id"] for s in src["seeds"]}:     # старты прошлых поколений с тем же id сдвигаются: «old-…» → «old-old-…»
            depth = 0                                    # (чем старше, тем больше «old-»; id без повторов)
            while "old-" * (depth + 1) + i in ids:
                depth += 1
            for dd in range(depth, -1, -1):
                if "old-" * dd + i in ids:
                    ids[ids.index("old-" * dd + i)] = "old-" * (dd + 1) + i
        starts += [s["g"] for s in src["seeds"]]
        ids += [s["id"] for s in src["seeds"]]
    starts = [T2.upgrade_genome(g) for g in starts]
    t0, c0 = time.time(), time.process_time()
    plan = {3: (a.n_starts, a.budget), 4: (a.n_starts, a.budget), 2: (max(1, a.n_starts * 2 // 3), max(80, a.budget // 2))}
    seeds, counts, not_found, ranked = seed_search(starts, a.workers, k=a.k, plan=plan)
    t1 = time.time()
    vrows, cache_stats = [], None
    if a.ccx:
        prev = json.load(open(a.verdict_cache, encoding="utf-8"))["rows"] if a.verdict_cache else []
        vf = cached_verdict(prev)                 # без --verdict-cache — всё считается (stats: hit 0)
        seeds, vrows = verify_seeds(ranked, a.k, a.workers, a.tries, verdict=vf)
        cache_stats = vf.stats
    by_slab = {}
    for v in vrows:
        b = by_slab.setdefault(v["slab"], dict(checked=0, passed=0, rejected=[]))
        b["checked"] += 1
        b["passed"] += v.get("passed") is True
        if v.get("passed") is not True:
            b["rejected"].append(dict(rank_in_slab=v["rank_in_slab"], why=v.get("why"), life_curve_min_h=v.get("ccx_life_curve_min_h")))
    out = dict(title="Затравка поиска турбины v2: допустимые геномы по слоям (класс × ступени), диски — вердикт CalculiX",
               date=time.strftime("%Y-%m-%d"),
               how=("evo_turb_v2.py seeds: старты — геномы поля starts с классом и числом ступеней каждого слоя; в слое — лучшие по f "
                    f"старты (3 и 4 ступени — {plan[3][0]}, 2 ступени — {plan[2][0]}) → (1+λ)-ES (λ 8, σ0 0,02, правило 1/5; {plan[3][1]} "
                    f"и {plan[2][1]} оценок на старт), класс и число ступеней не мутируют; допустимые по быстрой оценке — в порядке "
                    "слоя (верхняя половина по f, самые непохожие первыми); затем вердикт CalculiX дисков (turb_v2_ccx.verdict_elites: "
                    "поле disc_thermal с продувкой d1/d10/d2, огибающая d9, disk.py 320×48, ресурс по минимальной кривой ×2) — "
                    f"до {a.k} прошедших на слой, отвергнутого заменяет следующий (до {a.tries or 3 * a.k} кандидатов). "
                    "Зерно — ключ прогона, слой, старт"),
               why=("подаётся в каждый остров MAP-Elites: без затравки 2 острова × 3000 оценок допустимых не нашли (03.12) — допустимая "
                    "область узкая, у пределов Mw3t, σ120 и ресурса"),
               model=dict(life_curve=T2.LIFE_CURVE, life_factor=T2.life_factor(), disk_mode=T2.DISK_MODE, disk_rim=T2.DISK_RIM,
                          select_hash=T2.select_hash(), ccx=bool(a.ccx), ngv_limit=T2.NGV_LIMIT),
               code_hash_turb_v2=T2.model_hash(), code_hash=code_hash(), counts=counts, not_found=not_found,
               verdict_cache=(dict(source=os.path.basename(a.verdict_cache), **cache_stats) if a.verdict_cache else None),
               ngv_limit=T2.NGV_LIMIT,
               not_verified=sorted(set(ranked) - {s["id"].rsplit("-", 1)[0][5:] for s in seeds}) if a.ccx else None,
               ccx_by_slab=by_slab or None, seeds=seeds, starts=[list(map(float, g)) for g in starts], starts_ids=ids,
               seconds=round(time.time() - t0, 1), seconds_search=round(t1 - t0, 1), cpu_seconds_main=round(time.process_time() - c0, 1),
               workers=a.workers)
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(C._canon(out), f, ensure_ascii=False, indent=1)
    if a.verdict_out:
        with open(a.verdict_out, "w", encoding="utf-8") as f:
            json.dump(C._canon(dict(code_hash=code_hash(), rows=vrows)), f, ensure_ascii=False)
    print(json.dumps(dict(n=len(seeds), not_found=not_found, counts={k: (v["feasible_found"], v["evals"]) for k, v in counts.items()},
                          ccx={k: (v["passed"], v["checked"]) for k, v in by_slab.items()}, seconds=out["seconds"]), ensure_ascii=False))


SWITCHES = (   # решения владельца 04.12 по одному (сумма прячет потерю): название, режим таблицы диска, кривая ресурса, обод, lm_cool,
    # предел металла СА. Считается только отбор (быстрая оценка) — вердикта CalculiX у этих точек нет (ревью 04.12: строка (1) была
    # подписана «допустимость решает CalculiX»)
    ("до 04.12: огибающая q 1, запас 1989, типовая кривая, обод ≤ 750 °C, СА ≤ 1000 °C", "fast", "typical", "cap750", None, "t1000"),
    ("(1) отбор q 0,99, запас 1 (вердикта CalculiX нет)", "select", "typical", "cap750", None, "t1000"),
    ("(1)+(2) кривая минимальная ×2: рабочие лопатки и диски", "select", "min2", "cap750", None, "t1000"),
    ("(1)+(2)+(4) обод T лопатки − 105 / 117 K (dt)", "select", "min2", "dt", None, "t1000"),
    ("+ (2) на СА: металл СА ≤ t_allow(90 МПа, 25 000·2 ч)", "select", "min2", "dt", None, "min2"),
    ("+ обод по креплению × охлаждению ротора (dt4) — модель сейчас", "select", "min2", "dt4", None, "min2"),
    ("сейчас + lm_cool 0,5 (рычаг запаса воздуха)", "select", "min2", "dt4", 0.5, "min2"),
)


def switch_review(rows_in, switches=SWITCHES):
    """«сумма прячет потерю» по решениям владельца 04.12: каждый геном (прежние затравки, прежние элиты) — в каждой ступени
    переключателей; по соседним ступеням — сколько стало хуже (f ниже), лучше, сколько перестали и стали проходить отбор (быстрая
    оценка; вердикта CalculiX здесь нет); первое нарушение"""
    import turb_v2 as T2
    mode0 = T2.DISK_MODE
    res = []
    try:
        for name, mode, curve, rim, lm, ngv in switches:
            T2.set_disk_mode(mode)
            col = []
            for rid, g, prof in rows_in:
                x = np.asarray(T2.upgrade_genome(g), float)
                if lm is not None:
                    p = T2.decode(x)
                    if T2.N_COOLED[T2.COOL_NAMES[int(p["cool"])]] > 0:
                        p["lm_cool"] = lm
                        x = T2.encode(p)
                r = T2.evaluate(x, prof, life_curve=curve, disk_rim=rim, ngv_limit=ngv)
                m = r["meta"]
                st = m.get("stages") or []
                col.append(dict(id=rid, f=float(r["f"]), pass_select=bool(r["feasible"]), why=_first_why(m), eta=m.get("eta"),
                                x_ngv1=(m.get("x_ngv") or [None])[0],
                                blade_life_curve_min_h=min((x["life_curve_h"] for x in st), default=None),
                                disk_life_curve_min_h=min((x["disk_life_curve_h"] for x in st), default=None)))
            res.append(dict(name=name, disk_mode=mode, life_curve=curve, disk_rim=rim, lm_cool=lm, ngv_limit=ngv, rows=col,
                            pass_select=sum(r["pass_select"] for r in col)))
    finally:
        T2.set_disk_mode(mode0)
    for prev, cur in zip(res, res[1:]):
        pr = {r["id"]: r for r in prev["rows"]}
        cur["vs_prev"] = dict(worse=sum(1 for r in cur["rows"] if r["f"] < pr[r["id"]]["f"] - 1e-9),
                              better=sum(1 for r in cur["rows"] if r["f"] > pr[r["id"]]["f"] + 1e-9),
                              lost_select=sum(1 for r in cur["rows"] if pr[r["id"]]["pass_select"] and not r["pass_select"]),
                              gained_select=sum(1 for r in cur["rows"] if r["pass_select"] and not pr[r["id"]]["pass_select"]))
    for c in res:
        w = {}
        for r in c["rows"]:
            if not r["pass_select"]:
                k = (r["why"] or "?").split(" ")[0] + " " + " ".join((r["why"] or "?").split(" ")[1:2])
                w[k] = w.get(k, 0) + 1
        c["why_first"] = w
    return res


def cmd_switches(a):
    """прежние затравки (starts с id «seed-…» в turb_v2_seeds.json) и элиты прошлого мини-прогона (turb_v2_mini_results.json) —
    по ступеням переключателей SWITCHES → turb_v2_switches.json"""
    import turb_v2 as T2
    d = json.load(open(a.seeds, encoding="utf-8"))
    rows_in = [(i, g, "simple") for i, g in zip(d.get("starts_ids") or [], d.get("starts") or []) if i.startswith("seed-")]
    m = json.load(open(a.prev, encoding="utf-8"))
    for comp in ("turb2", "turb2full"):
        for e in (m.get("comps", {}).get(comp) or {}).get("elites", []):
            rows_in.append((e["id"] + ("" if comp == "turb2" else "-full"), e["g"], e.get("profile") or CONFIG["profiles"][comp]))
    res = switch_review(rows_in)
    out = dict(title="Турбина v2: решения владельца 04.12 по одному — прежние затравки и элиты (сумма прячет потерю)",
               date=time.strftime("%Y-%m-%d"), command="evo_turb_v2.py switches", code_hash_turb_v2=T2.model_hash(),
               cal_hash=T2.cal_hash(), select_hash=C.files_hash([T2.SELECT_JSON]) if os.path.exists(T2.SELECT_JSON) else None,
               inputs=dict(seeds=sum(1 for r in rows_in if r[0].startswith("seed-")), elites=sum(1 for r in rows_in if not r[0].startswith("seed-")),
                           source_seeds=os.path.basename(a.seeds), source_elites=os.path.basename(a.prev)),
               counted="проходят отбор (быстрая оценка): pass_select; вердикта CalculiX у этих точек нет",
               note=("только быстрая оценка (отбор): «проходят отбор» — не «допустимы»; вердикт допустимости — CalculiX дисков "
                     "(turb_v2_ccx.verdict_elites), он есть только у затравки (turb_v2_seeds.json → ccx_verdict). f не прошедших отбор = "
                     "−1000 − нарушение: «хуже» у них — нарушение выросло"),
               steps=res)
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(C._canon(out), f, ensure_ascii=False, indent=1)
    print(json.dumps([dict(name=c["name"], pass_select=c["pass_select"], n=len(c["rows"]), vs_prev=c.get("vs_prev"), why=c["why_first"])
                      for c in res], ensure_ascii=False, indent=1))


def _best_feasible_by_class(path):
    """лучшая по f элита класса среди прошедших отбор (feasible_fast: в режиме "select" допустимость без вердикта не решена)"""
    d = json.load(open(path, encoding="utf-8"))
    best = {}
    for e in d["elites"]:
        if e.get("feasible_fast", e["feasible"]):
            c = e["meta"]["cool"]
            if c not in best or e["f"] > best[c]["f"]:
                best[c] = e
    return d, best


def cmd_ccx_local(a):
    """CalculiX дисков лучшей допустимой элиты каждого класса мини-прогона (малая проверка, эталонная сетка) → в итог
    turb_v2_mini_results.json (поле ccx_elites_local; до 04.12 его дописывал скрипт из рабочей папки)"""
    import turb_v2_ccx as TC
    src = os.path.join(a.mini, "elites_turb2.json")
    d, best = _best_feasible_by_class(src)
    d["elites"] = list(best.values())
    tmp = os.path.join(a.mini, "elites_turb2_best_by_class.json")
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False)
    res = TC.check_elites(tmp, os.path.join(a.mini, "ccx"), workers=a.workers, mesh=tuple(a.mesh))
    m = json.load(open(os.path.join(a.mini, "mini_results.json"), encoding="utf-8"))
    block = dict(source="elites_turb2.json (лучшая допустимая по классу)", elites=[e["id"] for e in d["elites"]], mesh=list(a.mesh),
                 code_hash=m["code_hash"], summary=res["summary"],
                 rows=[dict(tag=r["tag"], stages=r.get("stages")) for r in res["rows"]], command="evo_turb_v2.py ccx-local")
    R = json.load(open(a.out, encoding="utf-8"))
    R["ccx_elites_local"] = block
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(C._canon(R), f, ensure_ascii=False, indent=1)
    print(json.dumps(res["summary"], ensure_ascii=False, default=float))


def sensitivity(elites):
    """чувствительность допустимых элит к допущениям модели: нижняя граница воздуха ряда X_ROW_MIN 0,5 / 1 / 1,5 / 2 %, доля не
    восстановленной диффузором выходной энергии LEAVE_K 0,5 → 1, насосная работа (без неё), степень расширения по мощности
    (как до 04.12), горячее поле диска (без продувки), минимальная кривая длительной прочности (срок ÷ min_curve_factor)"""
    import turb_v2 as T2
    import funnel_space as FS
    rows = []
    for e in elites:
        g, prof = np.asarray(e["g"], float), e.get("profile") or "simple"
        base = T2.evaluate(g, prof)
        row = dict(id=e["id"], cool=base["meta"]["cool"], nst=base["meta"]["nst"], eta=base["meta"]["eta"], feasible=base["feasible"],
                   life_ok_min_curve=base["meta"].get("life_ok_min_curve"), life_ratio_min=base["meta"].get("life_ratio_min"),
                   leaving_loss=base["meta"].get("leaving_loss"), ca_exit=base["meta"].get("ca_exit"), x=base["meta"].get("x_cool_total"))
        x0 = T2.X_ROW_MIN
        for xm in (0.005, 0.010, 0.015, 0.020):
            T2.X_ROW_MIN = xm
            try:
                r = T2.evaluate(g, prof)
            finally:
                T2.X_ROW_MIN = x0
            row[f"xmin_{xm:.3f}"] = dict(eta=r["meta"].get("eta"), feasible=r["feasible"], x=r["meta"].get("x_cool_total"))
        lk = FS.LEAVE_K
        FS.LEAVE_K = 1.0
        try:
            r = T2.evaluate(g, prof)
        finally:
            FS.LEAVE_K = lk
        row["leave_k_1"] = dict(eta=r["meta"].get("eta"), feasible=r["feasible"])
        T2.PUMP = False
        try:
            r = T2.evaluate(g, prof)
        finally:
            T2.PUMP = True
        row["no_pump"] = dict(eta=r["meta"].get("eta"), feasible=r["feasible"])
        r = T2.evaluate(g, prof, er_mode="power")
        row["er_power"] = dict(eta=r["meta"].get("eta"), feasible=r["feasible"], why=_first_why(r["meta"]))
        r = T2.evaluate(g, prof, disk_field="hot")
        row["disk_hot"] = dict(feasible=r["feasible"], why=_first_why(r["meta"]))
        rows.append(row)
    f = [r for r in rows if r["feasible"]]
    summ = dict(n=len(rows), n_feasible=len(f), feasible_min_curve=sum(1 for r in f if r["life_ok_min_curve"]),
                feasible_disk_hot=sum(1 for r in f if r["disk_hot"]["feasible"]), feasible_er_power=sum(1 for r in f if r["er_power"]["feasible"]),
                d_eta_leave_k_1=[min(r["leave_k_1"]["eta"] - r["eta"] for r in f), max(r["leave_k_1"]["eta"] - r["eta"] for r in f)] if f else None,
                d_eta_no_pump=[min(r["no_pump"]["eta"] - r["eta"] for r in f), max(r["no_pump"]["eta"] - r["eta"] for r in f)] if f else None,
                min_curve_factor=T2.min_curve_factor())
    for xm in ("0.005", "0.010", "0.015", "0.020"):
        summ[f"xmin_{xm}"] = {cl: dict(n=len([r for r in f if r["cool"] == cl]),
                                       feasible=sum(1 for r in f if r["cool"] == cl and r[f"xmin_{xm}"]["feasible"]),
                                       eta=[r[f"xmin_{xm}"]["eta"] for r in f if r["cool"] == cl]) for cl in T2.COOL_NAMES}
    return dict(summary=summ, rows=rows)


def cmd_sensitivity(a):
    els = []
    for comp in ("turb2", "turb2full"):
        p = os.path.join(a.mini, f"elites_{comp}.json")
        if os.path.exists(p):
            els += [e for e in json.load(open(p, encoding="utf-8"))["elites"] if e.get("feasible_fast", e["feasible"])]
    res = sensitivity(els)
    m = json.load(open(os.path.join(a.mini, "mini_results.json"), encoding="utf-8"))
    res["code_hash"] = m["code_hash"]
    R = json.load(open(a.out, encoding="utf-8"))
    R["sensitivity"] = res
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(C._canon(R), f, ensure_ascii=False, indent=1)
    print(json.dumps(res["summary"], ensure_ascii=False, default=float)[:3000])


def cmd_mini(a):
    import turb_v2 as T2
    if a.p_local is not None:                 # A/B оператора малого шага (меняет config_hash — записывается)
        CONFIG["me"]["p_local"] = float(a.p_local)
    t0 = time.time()
    out = dict(title="Турбина v2 и колесо ступени 2 (×1,17): мини-прогон (локально)", date=time.strftime("%Y-%m-%d"), comps={},
               disk_cal=T2.cal_hash(), disk_field=T2.DISK_FIELD, workers=a.workers, p_local=CONFIG["me"]["p_local"],
               command="evo_turb_v2.py mini " + " ".join(sys.argv[2:]))
    os.makedirs(a.out, exist_ok=True)
    plan = [(c, int(n), int(e)) for c, n, e in (s.split(":") for s in a.plan.split(","))]
    for comp, n_isl, evals in plan:
        tc, cc0 = time.time(), time.process_time()
        d_isl = os.path.join(a.out, "islands")
        res = run_islands(comp, range(n_isl), evals, "mini", d_isl, a.workers)
        cpu = sum(r["cpu_seconds"] for r in res)
        n_err = sum(r.get("n_errors", 0) for r in res)
        err_sample = [e for r in res for e in r.get("errors", [])][:10]
        arch, rep = merge(comp, [d_isl], n_isl, "mini")
        cm = []
        if a.cma_evals > 0:
            sel = select_elites(comp, arch, 1)
            for c, near in sel:
                pr = cma_polish(comp, arch, c, a.cma_evals)
                cm.append(dict(cell=pr["cell"], f0=pr["f0"], f1=pr["f1"], feasible=pr["feasible"], n_evals=pr["n_evals"],
                               cool=pr["meta"].get("cool"), why=pr["meta"].get("why")))
                if pr["f1"] > arch.F[c] or (pr["feasible"] and not is_feasible(arch.meta[c])):
                    arch.try_add(np.asarray(pr["g"]), pr["f1"], np.asarray(pr["d"]), pr["meta"])
        rep2 = class_report(comp, arch)
        sel = select_elites(comp, arch, a.k)
        recs = elite_records(comp, arch, sel)
        write_elites(comp, recs, os.path.join(a.out, f"elites_{comp}.json"))
        with open(os.path.join(a.out, f"merged_{comp}.json"), "w", encoding="utf-8") as f:
            json.dump(dict(report=rep, archive=arch.to_dict()), f, ensure_ascii=False)
        ok_share = [r.get("ok_share") for r in res]
        out["comps"][comp] = dict(merge_report=rep, after_cma=rep2, cma=cm, eval_errors=n_err, ok_share_islands=ok_share, eval_error_sample=err_sample, n_evals_me=rep["n_evals_total"],
                                  n_evals_cma=sum(p["n_evals"] for p in cm), cells_total=arch.n_cells, cells_filled=int(arch.filled.sum()),
                                  classes=summarize_class(arch, comp), elites=recs, cpu_seconds_islands=round(cpu, 1),
                                  cpu_seconds_total=round(cpu + time.process_time() - cc0, 1), ms_per_eval_cpu=1e3 * cpu / max(1, rep["n_evals_total"]),
                                  seconds=round(time.time() - tc, 1))
        print(comp, json.dumps(dict(feasible=rep2.get("feasible_cells"), by_cool=rep2.get("feasible_by_cool"), cpu=round(cpu, 1),
                                    wall=round(time.time() - tc, 1)), ensure_ascii=False), flush=True)
    if a.prev and os.path.exists(a.prev):
        out["compare_prev"] = compare_prev(a.prev)
        print("compare_prev", json.dumps(out["compare_prev"]["summary"], ensure_ascii=False), flush=True)
    if a.compare:
        tc = time.process_time()
        feas = [e for c in out["comps"].values() for e in c["elites"] if e.get("feasible_fast", e["feasible"])
                and str(e["id"]).startswith("turb2")]
        out["compare"] = compare_v1(feas)
        out["compare"]["cpu_seconds"] = round(time.process_time() - tc, 1)
        print("compare", json.dumps({k: v for k, v in out["compare"].items() if k.endswith("summary")}, ensure_ascii=False), flush=True)
    out["seconds"] = round(time.time() - t0, 1)
    out["config_hash"] = config_hash("mini")
    out["code_hash"] = code_hash()
    with open(os.path.join(a.out, "mini_results.json"), "w", encoding="utf-8") as f:
        json.dump(C._canon(out), f, ensure_ascii=False, indent=1)
    print(f"готово за {out['seconds']} с → {os.path.join(a.out, 'mini_results.json')}")


def cmd_digest(a):
    """итог мини-прогона → turb_v2_mini_results.json в репозитории: числа из mini_results.json, калибровка дисков, сравнение с
    15.11 (blades_mini_results.json), источники допущений (turb_v2.SRC); элиты — без признаков новизны"""
    import platform
    import scipy
    import turb_v2 as T2
    m = json.load(open(os.path.join(a.mini, "mini_results.json"), encoding="utf-8"))
    cal = json.load(open(T2.CAL_JSON, encoding="utf-8"))
    v1 = json.load(open(V1_RESULTS, encoding="utf-8"))["comps"]
    comps = {}
    for c, d in m["comps"].items():
        comps[c] = dict(n_evals_me=d["n_evals_me"], n_evals_cma=d["n_evals_cma"], cells_total=d["cells_total"], cells_filled=d["cells_filled"],
                        feasible_cells=d["after_cma"].get("feasible_cells"), feasible_by_cool=d["after_cma"].get("feasible_by_cool"),
                        by_class=d["after_cma"].get("by_class"), classes=d.get("classes"), cma=d["cma"], merge_complete=d["merge_report"]["complete"],
                        eval_errors=d.get("eval_errors", 0), ok_share_islands=d.get("ok_share_islands"), ms_per_eval_cpu=d["ms_per_eval_cpu"],
                        cpu_seconds_total=d["cpu_seconds_total"],
                        seconds_wall=d["seconds"], elites=d["elites"])
    out = dict(
        title="Турбина v2 (класс охлаждения U/K/K2 × 2–4 ступени, ресурс 25 000 ч) и колесо ступени 2 × 1,17: мини-прогон",
        date=m["date"], status=("черновик, оценка уровня облика: КПД — модель уровня 1 воронки (meanline_l1) с охлаждением по "
                                "Holland & Thake, откалиброванным по классу K трека, при степени расширения точки цикла; ресурс лопаток — "
                                "время до разрушения по типовой кривой IN713C без экстраполяции в выгодную сторону; диски — быстрая "
                                f"оценка с поправкой k(h/r) по CalculiX ({cal['n_profiles']} профилей, локально, огибающая) и запасом "
                                f"ресурса ×{T2.disk_life_margin():.2f}; AWS не вызывался (только runner.py plan)"),
        workers=m["workers"], seconds_wall=m["seconds"], config_hash=m["config_hash"], code_hash=m["code_hash"], p_local=m.get("p_local"),
        command=m.get("command"),
        disk_field=m["disk_field"], disk_cal=m["disk_cal"], comps=comps, compare=m.get("compare"),
        reference_15_11=dict(source="blades_mini_results.json", turb=dict(cells_feasible=v1["turb"]["cells_feasible"], cells_filled=v1["turb"]["cells_filled"],
                                                                          cells_total=v1["turb"]["cells_total"], cma=v1["turb"]["cma"],
                                                                          ms_per_eval_cpu=v1["turb"]["timing"]["ms_per_eval_cpu"]),
                             comp2=dict(cells_feasible=v1["comp2"]["cells_feasible"], ccx_ratio_max=v1["comp2"]["ccx_summary"].get("ratio_max"))),
        calibration=dict(file=os.path.basename(T2.CAL_JSON), n_profiles=cal["n_profiles"], n_errors=cal["n_errors"], table=cal["table"]["all"],
                         quantile=cal.get("quantile"), n_near_threshold=cal.get("n_near_threshold"), disk_life_margin=T2.disk_life_margin(),
                         command=cal.get("command"),
                         check={k: cal["check"][k] for k in ("n", "n_unsafe", "n_conservative_rejects", "verdict_agree_share", "yr_ratio_range",
                                                             "life_ratio_fast_to_ccx_range")},
                         loo={k: cal["loo"][k] for k in ("n", "n_unsafe", "verdict_agree_share", "life_ratio_fast_to_ccx_range")},
                         k_peak={k: cal["check_k_peak"][k] for k in ("n", "n_unsafe", "verdict_agree_share")},
                         mesh_convergence=cal.get("mesh_convergence")),
        sources=T2.SRC, life_h=T2.LIFE_H, life_sizing_h=T2.LIFE_SIZING,
        software=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__))
    out["compare_prev"] = m.get("compare_prev")
    out["life_summary"] = {c: life_summary(d["elites"]) for c, d in m["comps"].items() if c.startswith("turb2")}
    if os.path.exists(a.out):
        # история поиска и блоки, дописанные командами ccx-local и sensitivity, переносятся: история — всегда (итог прошлого
        # прогона — свёрткой), блоки — если их code_hash совпадает с этим прогоном (до 04.12 digest их стирал)
        old = json.load(open(a.out, encoding="utf-8"))
        hist = dict(old.get("history") or {})
        if old.get("code_hash") and old.get("code_hash") != m["code_hash"]:
            hist[f"run_{old['code_hash'][:8]}"] = dict(
                date=old.get("date"), code_hash=old.get("code_hash"), config_hash=old.get("config_hash"),
                feasible_cells={c: v.get("feasible_cells") for c, v in (old.get("comps") or {}).items()},
                feasible_by_cool={c: v.get("feasible_by_cool") for c, v in (old.get("comps") or {}).items()},
                best={c: {cl: (v.get("best") or {}).get("f") for cl, v in (d.get("classes") or {}).items()}
                      for c, d in (old.get("comps") or {}).items() if c.startswith("turb2")},
                note="свёртка итога прошлого мини-прогона (digest, при смене кода)")
        if hist:
            out["history"] = hist
        for key in ("ccx_elites_local", "sensitivity"):
            if (old.get(key) or {}).get("code_hash") == m["code_hash"]:
                out[key] = old[key]
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(C._canon(out), f, ensure_ascii=False, indent=1)
    print(f"→ {a.out}")


def _seed_distance(g, seeds):
    """расстояние генома до ближайшей затравки в долях диапазона гена: наибольшее |Δg| (Чебышёв) и среднеквадратичное; класс и
    число ступеней — как у затравки (иначе не сравниваются)"""
    import turb_v2 as T2
    x = np.asarray(T2.upgrade_genome(g), float)
    p = T2.decode(x)
    best = None
    for sd in seeds:
        y = np.asarray(T2.upgrade_genome(sd["g"]), float)
        q = T2.decode(y)
        if int(q["cool"]) != int(p["cool"]) or int(q["nst"]) != int(p["nst"]):
            continue
        d = np.abs(x - y)
        cand = (float(d.max()), float(np.sqrt(np.mean(d * d))), sd["id"], float(sd["f"]))
        if best is None or cand[0] < best[0]:
            best = cand
    return None if best is None else dict(cheb=best[0], rms=best[1], seed=best[2], f_seed=best[3])


def digest_part(src, out, command=None, host=None):
    """итог мини-части (evo_turb_v2.py part --scale mini --ccx) → один JSON в репозитории (turb_v2_part_mini.json): поля переносятся
    без пересчёта; по каждой элите турбины — диски вердикта (T лопатки, обод быстрой оценки и её ресурс, по каждому полю огибающей
    T обода и ресурс по кривой), расстояние до ближайшей затравки того же слоя и Δf к лучшей затравке класса (ревью 04.12: числа README
    по полям огибающей, ободу и удалению от затравки не были записаны в репозитории; сжатие делал скрипт из рабочей папки)"""
    import platform
    import scipy
    import turb_v2 as T2
    summ = json.load(open(os.path.join(src, "part_000_summary.json"), encoding="utf-8"))
    seeds = json.load(open(SEEDS_V2, encoding="utf-8"))["seeds"]
    best_seed = {}
    for sd in seeds:
        best_seed[sd["cool"]] = max(best_seed.get(sd["cool"], -1e9), float(sd["f"]))
    comps = {}
    p0 = None
    for comp, sm in summ["comps"].items():
        p = json.load(open(os.path.join(src, f"part_{comp}_000.json"), encoding="utf-8"))
        p0 = p0 or p
        sec = sum(m["seconds"] for m in p["islands"])
        n = sum(m["n_evals"] for m in p["islands"])
        arch = archive_from_dict(p["archive"], make_archive(comp, "mini").C)
        el = json.load(open(os.path.join(src, f"elites_{comp}_part000.json"), encoding="utf-8"))["elites"]
        vfile = os.path.join(src, f"ccx_verdict_{comp}_part000.json")
        vrows = json.load(open(vfile, encoding="utf-8"))["rows"] if os.path.exists(vfile) else []
        vby = {(v.get("tag"), v.get("check", "main")): v for v in vrows if not v.get("retried")}
        elites = []
        for e in el:
            m = e["meta"]
            v, r = e.get("ccx_verdict") or {}, e.get("ccx_ref") or {}
            disks = []
            for chk, brief in (("main", v), ("ref", r)):
                full = vby.get((e["id"], chk)) or {}
                fd = {int(d.get("stage")): d for d in full.get("disks") or []}
                for d in brief.get("disks") or []:
                    mem = (fd.get(int(d["stage"])) or {}).get("members") or {}
                    disks.append(dict(check=chk, stage=d.get("stage"), inserted=d.get("inserted"), cooled=d.get("cooled"),
                                      T_blade_C=d.get("T_blade_C"), T_rim_fast_C=d.get("T_rim_fast_C"), fast_life_h=d.get("fast_life_h"),
                                      fast_life_curve_h=(d["fast_life_h"] / float(brief.get("life_factor") or 1.0)
                                                         if d.get("fast_life_h") is not None else None),
                                      T_rim_max_C=d.get("T_rim_max_C"), life_curve_h=d.get("life_curve_h"), governed_by=d.get("governed_by"),
                                      fields={t: dict(T_rim_C=mm.get("T_rim_C"), life_curve_h=mm.get("life_curve_h"), burst=mm.get("burst"),
                                                      seconds=mm.get("seconds")) for t, mm in mem.items()}))
            dist = _seed_distance(e["g"], seeds) if comp.startswith("turb2") else None
            elites.append(dict(id=e["id"], cls=e.get("cls"), nst=m.get("nst"), route=m.get("route"), f=e["f"], eta=m.get("eta"),
                               mass_kg=m.get("mass_kg"), x_cool_total=m.get("x_cool_total"), parts=m.get("parts"), feasible=e["feasible"],
                               feasible_fast=e["feasible_fast"], near_feasible=e["near_feasible"], admissible_by=e["admissible_by"],
                               why_fast=m.get("why"),
                               ccx=(dict(passed=v.get("passed"), why=v.get("why"), life_curve_min_h=v.get("life_curve_min_h"),
                                         life_typical_min_h=v.get("life_typical_min_h"), burst_min=v.get("burst_min"),
                                         disk_seconds=v.get("disk_seconds")) if v else None),
                               ccx_ref=(dict(passed=r.get("passed"), why=r.get("why"), life_curve_min_h=r.get("life_curve_min_h"),
                                             burst_min=r.get("burst_min"), disk_seconds=r.get("disk_seconds")) if r else None),
                               disks=disks, seed_distance=dist,
                               df_best_seed_class=(e["f"] - best_seed[e["cls"]]) if (e.get("cls") in best_seed and e["feasible_fast"]) else None))
        rows = [dict(tag=v.get("tag"), cls=v.get("cls"), rank_in_class=v.get("rank_in_class"), check=v.get("check"), mesh=v.get("mesh"),
                     round=v.get("round"), passed=v.get("passed"), feasible_fast=v.get("feasible_fast"), retried=v.get("retried", False),
                     why=v.get("why"), life_curve_min_h=v.get("ccx_life_curve_min_h"), burst_min=v.get("ccx_burst_min"),
                     disk_seconds=v.get("disk_seconds")) for v in vrows]
        comps[comp] = dict(islands=sm["islands"], evals=sm["evals"], cells_total=int(arch.n_cells), filled=sm["filled"],
                           feasible_cells_fast=sm["feasible_cells"], by_class=sm.get("by_class"),
                           ms_per_eval_wall=round(1e3 * sec / max(1, n), 2), seconds_islands=sm.get("seconds_islands"),
                           seconds_elites=sm.get("seconds_elites"), elites_n=sm.get("elites"), elites_feasible=sm.get("elites_feasible"),
                           elites_select=sm.get("elites_select"), ccx_summary=sm.get("ccx"), ccx_rows=rows, elites=elites)
    cfg_now = config_hash("mini")
    out_d = dict(
        title="Турбина v2: мини-часть с вердиктом CalculiX (part --ccx, локально)",
        status=("черновик, оценка уровня облика; проверка пути задания AWS на малом архиве (mini: 16 ячеек на слой), не поиск; "
                "AWS не вызывался"),
        date=time.strftime("%Y-%m-%d"), command=command, code_hash=p0["code_hash"], code_hash_now=code_hash(),
        config_hash_mini=p0["config_hash"], config_hash_mini_now=cfg_now, config_hash_aws=config_hash("aws"),
        seeds_match=bool(p0["config_hash"] == cfg_now),
        workers=summ.get("workers"), seconds_part=summ.get("seconds"), host=host,
        software=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__), comps=comps,
        model=dict(ngv_limit=T2.NGV_LIMIT, disk_rim=T2.DISK_RIM, life_curve=T2.LIFE_CURVE, disk_mode=T2.DISK_MODE),
        source=("evo_turb_v2.py digest-part: part_000_summary.json, part_<comp>_000.json, elites_<comp>_part000.json, "
                "ccx_verdict_<comp>_part000.json (поля без пересчёта; ms_per_eval_wall — сумма seconds островов / оценок, стена "
                "процесса острова; seed_distance — до ближайшей затравки turb_v2_seeds.json того же слоя, доли диапазона гена)"))
    with open(out, "w", encoding="utf-8") as f:
        json.dump(C._canon(out_d), f, ensure_ascii=False, indent=1)
    return out_d


def life_summary(elites):
    """ресурс у прошедших отбор элит (feasible_fast; вердикта CalculiX в мини-прогоне нет): сколько с экстраполяцией кривой (до
    04.12 — без пометки), сколько проходят по минимальной кривой (срок ÷ min_curve_factor), наименьший запас по ресурсу"""
    f = [e for e in elites if e.get("feasible_fast", e["feasible"])]
    return dict(n_feasible=len(f), n_life_extrap=sum(1 for e in f if e["meta"].get("life_extrap")),
                n_ok_min_curve=sum(1 for e in f if e["meta"].get("life_ok_min_curve")),
                life_ratio_min=[e["meta"].get("life_ratio_min") for e in f])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("part")
    s.add_argument("--part", type=int, required=True)
    s.add_argument("--n-parts", type=int, required=True)
    s.add_argument("--n-islands", type=int, required=True)
    s.add_argument("--comps", default="turb2,turb2full,comp2k")
    s.add_argument("--evals", type=int, default=4000)
    s.add_argument("--evals-by", default="", help="оценок на остров по компонентам: turb2=40000,comp2k=20000 (иначе --evals)")
    s.add_argument("--scale", default="aws", choices=["mini", "aws"])
    s.add_argument("--k", type=int, default=4)
    s.add_argument("--workers", type=int, default=None)
    s.add_argument("--ccx", action="store_true",
                   help="турбина: допустимость элит решает вердикт CalculiX дисков, отвергнутую заменяет следующая элита ниши")
    s.add_argument("--ccx-tries", type=int, default=None,
                   help="потолок кандидатов на класс для вердикта (иначе CONFIG ccx.tries_per_class: None — пока не кончатся)")
    s.add_argument("--ccx-mesh", type=int, nargs=2, default=None, help="сетка CalculiX вердикта (иначе CONFIG ccx.mesh = 320 48)")
    s.add_argument("--ccx-ref-mesh", type=int, nargs=2, default=None, help="сетка эталонной проверки (иначе CONFIG ccx.ref_mesh = 640 96)")
    s.add_argument("--ccx-ref-k", type=int, default=None, help="эталонная проверка у первых N допустимых класса (иначе CONFIG ccx.ref_k = 1; 0 — без неё)")
    s.add_argument("--ccx-ref-tries", type=int, default=None, help="потолок эталонных проверок на класс (иначе CONFIG ccx.ref_tries: None — без потолка)")
    s.add_argument("--ccx-batch", type=int, default=None, help="элит класса на круг не меньше N (упреждение; иначе CONFIG ccx.batch_min)")
    s.add_argument("--ccx-order", choices=["selection", "f"], default=None, help="порядок кандидатов класса (иначе CONFIG ccx.order)")
    s.add_argument("--smt-scale", action="store_true", help="меньше оценок, если процессов больше физических ядер")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_part)
    s = sub.add_parser("merge-parts")
    s.add_argument("--comp", required=True, choices=COMPS)
    s.add_argument("--n-islands", type=int, required=True)
    s.add_argument("--in", dest="inp", nargs="+", required=True)
    s.add_argument("--scale", default="aws", choices=["mini", "aws"])
    s.add_argument("--allow-partial", action="store_true")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_merge_parts)
    s = sub.add_parser("elites")
    s.add_argument("--comp", required=True, choices=COMPS)
    s.add_argument("--merged", required=True)
    s.add_argument("--scale", default="aws", choices=["mini", "aws"])
    s.add_argument("--k", type=int, default=4)
    s.add_argument("--tries", type=int, default=None, help="кандидатов на класс (запас для вердикта CalculiX)")
    s.add_argument("--reeval", action="store_true", help="ячейки архива — переоценка текущей моделью (reeval_archive)")
    s.add_argument("--workers", type=int, default=1)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_elites)
    s = sub.add_parser("mini")
    s.add_argument("--plan", default="turb2:4:1500,turb2full:2:600,comp2k:2:500",
                   help="компонент:островов:оценок через запятую")
    s.add_argument("--cma-evals", type=int, default=64)
    s.add_argument("--k", type=int, default=3)
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--no-compare", dest="compare", action="store_false")
    s.add_argument("--p-local", type=float, default=None, help="доля оператора малого шага (A/B; иначе CONFIG)")
    s.add_argument("--prev", default=os.path.join(HERE, "turb_v2_mini_results.json"),
                   help="итог прошлого мини-прогона: его элиты пересчитываются текущей моделью («сумма прячет потерю»)")
    s.add_argument("--out", default=os.path.join(SCRATCH, "mini"))
    s.set_defaults(fn=cmd_mini)
    s = sub.add_parser("seeds")
    s.add_argument("--starts", default=os.path.join(HERE, "turb_v2_seeds.json"), help="поле starts (или seeds[*].g) — старты")
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--k", type=int, default=5, help="затравок на слой")
    s.add_argument("--n-starts", type=int, default=4, help="стартов ES на слой 3 и 4 ступеней (2 ступени — ⅔)")
    s.add_argument("--budget", type=int, default=160, help="оценок на старт (2 ступени — половина, не меньше 80)")
    s.add_argument("--no-ccx", dest="ccx", action="store_false", help="без вердикта CalculiX (затравка — только по быстрой оценке)")
    s.add_argument("--tries", type=int, default=None, help="кандидатов на слой для вердикта (иначе 3·k)")
    s.add_argument("--verdict-out", default=None, help="строки всех вердиктов CalculiX (разбор)")
    s.add_argument("--add-prev-seeds", action="store_true", help="затравки файла --starts — тоже старты (с их id)")
    s.add_argument("--verdict-cache", default=None, help="строки вердиктов прошлого прогона (--verdict-out): тот же геном и модель — без повтора CalculiX")
    s.add_argument("--out", default=os.path.join(HERE, "turb_v2_seeds.json"))
    s.set_defaults(fn=cmd_seeds)
    s = sub.add_parser("switches")
    s.add_argument("--seeds", default=os.path.join(HERE, "turb_v2_seeds.json"))
    s.add_argument("--prev", default=os.path.join(HERE, "turb_v2_mini_results.json"))
    s.add_argument("--out", default=os.path.join(HERE, "turb_v2_switches.json"))
    s.set_defaults(fn=cmd_switches)
    s = sub.add_parser("ccx-local")
    s.add_argument("--mini", default=os.path.join(SCRATCH, "mini"))
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--mesh", type=int, nargs=2, default=[320, 48])
    s.add_argument("--out", default=os.path.join(HERE, "turb_v2_mini_results.json"))
    s.set_defaults(fn=cmd_ccx_local)
    s = sub.add_parser("sensitivity")
    s.add_argument("--mini", default=os.path.join(SCRATCH, "mini"))
    s.add_argument("--out", default=os.path.join(HERE, "turb_v2_mini_results.json"))
    s.set_defaults(fn=cmd_sensitivity)
    s = sub.add_parser("digest-part")
    s.add_argument("--src", required=True, help="папка вывода part --scale mini --ccx")
    s.add_argument("--command", default=None, help="команда части (для записи)")
    s.add_argument("--host", default=None, help="машина и нагрузка (для записи)")
    s.add_argument("--out", default=os.path.join(HERE, "turb_v2_part_mini.json"))
    s.set_defaults(fn=lambda a: print("→", a.out, len(digest_part(a.src, a.out, a.command, a.host)["comps"])))
    s = sub.add_parser("digest")
    s.add_argument("--mini", default=os.path.join(SCRATCH, "mini"))
    s.add_argument("--out", default=os.path.join(HERE, "turb_v2_mini_results.json"))
    s.set_defaults(fn=cmd_digest)
    a = ap.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
