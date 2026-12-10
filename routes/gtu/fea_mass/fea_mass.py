#!/usr/bin/env python3
"""Массовая 3D-прочность вариантов уровня 1 воронки (уровень 2 по прочности): сектор каждой роторной детали в CalculiX -
статика 100/115/120 %, запас по разрушающей частоте, частоты с преднагружением и диаграмма Кэмпбелла, ползучесть по
Ларсону - Миллеру на 25 000 ч, МЦУ пуск - останов; вердикт варианта с причинами; слияние частей с контролем полноты;
возврат вердиктов к записям уровня 1 для отбора 50.

  python3 fea_mass.py prepare --l1-in <папка частей уровня 1> --kv KV-3 --m 3983 --shards 40 --out cases/fea3d_cases_KV-3_m3983.json
  python3 fea_mass.py prepare --top50 ../funnel/funnel_l1_top50.json --out cases/fea3d_cases_probe.json
  python3 fea_mass.py prepare --l3-select v33 --out fea3d_cases_l3_v33.json   # отбор уровня 3 (колёса SU2 L3), диски сплошные
  python3 fea_mass.py run --cases <файл случаев> --shards S --shard 0,7 --workers "$NPROC" --out "$GTU_OUT"
  python3 fea_mass.py merge --cases <файл случаев> --in <папки частей> --out-dir <папка>   # части другим кодом - вердикты заново
  python3 fea_mass.py reverdict --in <fea3d_results*.json.gz или папки частей> [--cases <файл случаев>] --out <файл>   # без ccx
  python3 fea_mass.py select --l1-in <части уровня 1> --kv KV-3 --m 3983 --shards 40 --verdicts <fea3d_verdicts.json> --out-dir <папка>
  python3 fea_mass.py probe            # миниатюра: 2 варианта funnel_l1_top50.json локально

Деление на части - одно, по месту варианта в файле случаев: вариант r -> часть r % S; все его детали - в той же части.
Внутри части - пул процессов по деталям (--workers; ccx в один поток): 8-16 вариантов на машине идут одновременно.
--freq-split K: частоты детали - до K вызовов ccx одновременно (свой вход на долю частоты вращения и отрезок ND, преднагружение
считается в каждом заново); итог - тот же набор частот, настенное время детали ~ в K раз меньше. Для части с малым числом
деталей на многоядерной машине (режим L3: вариант на машину). K - не параметр счёта (в opts не входит): части с разным K
сливаются. По умолчанию 1 - вход частот прежний, один на деталь. --conv-nd-max N: у сетки сходимости частоты только ND 0..N
(сверка первых трёх частот - по общим ND; на fine самые дорогие - комплексные ND), в opts. Сверка частот двух сеток - при
доле частоты вращения 1,0 на обеих (CONV_FREQ_FRAC; с 10.12.2026, прежде - 1,2 основной против 1,0 fine), таблица fine - в conv.
run --reuse <итоги слияния>: детали с тем же входом, кодом (code_sha) и opts из прежних прогонов не считаются (кэш, reuse_index).
Слияние частей, посчитанных другим кодом (code_sha частей не равен текущему code_sha()): вердикты деталей и вариантов и сводка -
заново текущим кодом по сохранённым числам ccx (reverdict), в итоге слияния, вердиктах и сводке - code_sha_results, code_sha_now,
reverdict и смены вердиктов changed; части текущим кодом - итог как прежде. Части, перепись и замер пишут ещё mesh_code_sha -
отпечаток кода сетки, входа ccx и времени (сборщик задач сверяет его, а не code_sha: правка вердиктов сетки не меняет).
AWS этот скрипт не вызывает: задачи - jobs_fea_mass.json (make_jobs_fea_mass.py), запуск - routes/gtu/platform/aws/runner.py.
Режим L3 (prepare --l3-select): варианты отбора уровня 3 итога L2 (make_jobs_l23.l3v3_selection), записи уровня 1 - вход
файла заданий L2; колесо компрессора строится по аргументам impeller.py ступени из файла заданий L2 (wheel_args - то же колесо,
что у SU2 L3, только зазор - из аргументов, у SU2 - 0), диски осевых ступеней - сплошные (disc_bore: решение 04.12.2026).
Файлы случаев без wheel_args и disc_bore считаются как прежде.
Серия l3_lame (lame_series.py, 3D-проверка поправки Ламе калибровки L1 v3.5): поля случая core_bore_scale (отверстие цельного колеса
компрессора × s, geom3d.core_bore_scale) и only_parts (только эти детали); при s < 1 исключение пика и поле температур - от отверстия
s = 1 (пик - в той же области, что у колеса s = 1), пик у своего отверстия - bore_scale.hub_own (справочно); run --freq-fracs none -
только статика (и у сетки сходимости). Без этих полей и флага - как прежде.
Все величины, кроме взятых из записей уровня 1 и расчёта ccx, - оценка (geom3d.A, parts3d, post3d.CRIT).
"""
import argparse
import ast
import glob
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import sys
import tempfile
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
FUNNEL = os.path.join(GTU, "funnel")
for p in (HERE,):
    if p not in sys.path:
        sys.path.insert(0, p)
import geom3d as G           # noqa: E402
import ccx3d as C            # noqa: E402
import materials3d as M      # noqa: E402
import parts3d as P          # noqa: E402
import post3d as Q           # noqa: E402

DATE = "2026-11-15"
PART_PREFIX = "fea3d"
LEVEL_TAG = "FEA3D"
CODE_FILES = ("geom3d.py", "ccx3d.py", "materials3d.py", "parts3d.py", "post3d.py", "fea_mass.py")
DEFAULTS = dict(level="base", static_fracs=[1.0, 1.15, 1.2], freq_fracs=[0.0, 0.5, 1.0, 1.2], nmodes=12, cold_zero=False,
                conv_every=0, conv_level="fine", timeout_s=7200)


def code_sha():
    h = hashlib.sha256()
    for f in CODE_FILES:
        h.update(open(os.path.join(HERE, f), "rb").read())
    return h.hexdigest()[:16]


# отпечаток кода сетки, входа ccx и времени счёта (mesh_code_sha): перепись сеток, замер сеток и проба - вход сметы
# make_jobs_fea_mass.py - зависят только от него и входа (файл случаев), а не от критериев и вердиктов. Сетка - geom3d (Gmsh),
# свойства - materials3d, детали и их поле температур - parts3d, карты ccx и вызов ccx - ccx3d; в fea_mass.py - определения
# MESH_CODE_DEFS: детали режима L3 (колесо по аргументам L2, сплошной диск), сетка детали, температуры узлов, карты материалов,
# сборка входов статики и частот (доли, ND, отрезки, сетка сходимости), строки переписи, округление. post3d.py сюда не входит:
# он читает итоги ccx (.frd, .dat) после счёта, модули сетки его не импортируют. run_part входит целиком (в нём и разбор итогов:
# правка разбора тоже меняет отпечаток - с запасом). Цепочка вне папки (CHAIN сборщика: impeller.py, materials.json и др.) в
# отпечаток, как и в code_sha, не входит - её сверяют пины задачи (sha256sum --check в начале задачи)
MESH_CODE_FILES = ("geom3d.py", "ccx3d.py", "materials3d.py", "parts3d.py")
MESH_CODE_DEFS = ("DEFAULTS", "WHEEL_BASE_ARGS", "WHEEL_EXTRA_ARGS", "wheel_geom_from_args", "args_fp", "case_parts", "load_cases",
                  "build_mesh", "temperature_nodes", "part_materials", "_mat_cards", "freq_units", "_freq_split", "run_part",
                  "_part_job", "run_variants", "_census_job", "_r")
NO_DEF = "<нет определения>"


def _top_defs(src):
    """текст определений верхнего уровня модуля: функции, классы, присваивания одному имени"""
    out = {}
    for node in ast.parse(src).body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            out[node.name] = ast.get_source_segment(src, node)
        elif isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            out[node.targets[0].id] = ast.get_source_segment(src, node)
    return out


def mesh_defs_sha(src):
    """sha256 текста определений MESH_CODE_DEFS исходника fea_mass.py (нет определения - метка NO_DEF: отпечаток другой)"""
    d = _top_defs(src)
    h = hashlib.sha256()
    for n in MESH_CODE_DEFS:
        h.update(f"{n}\0{d.get(n, NO_DEF)}\0".encode("utf-8"))
    return h.hexdigest()


def mesh_code_parts(read=None):
    """составляющие отпечатка: sha256 файлов MESH_CODE_FILES и определений MESH_CODE_DEFS (ключ fea_mass.py#mesh). read(имя) ->
    bytes - исходник файла этой папки (по умолчанию - с диска; для записи прежнего кода - из истории git)"""
    read = read or (lambda f: open(os.path.join(HERE, f), "rb").read())
    out = {f: hashlib.sha256(read(f)).hexdigest() for f in MESH_CODE_FILES}
    out["fea_mass.py#mesh"] = mesh_defs_sha(read("fea_mass.py").decode("utf-8"))
    return out


def mesh_code_sha(read=None):
    """отпечаток кода сетки, входа ccx и времени (sha256[:16] составляющих mesh_code_parts); правка критериев и вердиктов
    (post3d.py, summarize_variant, слияние) его не меняет"""
    h = hashlib.sha256()
    for k, v in sorted(mesh_code_parts(read).items()):
        h.update(f"{k}\0{v}\0".encode("utf-8"))
    return h.hexdigest()[:16]


def _sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def _r(x, k=5):
    if isinstance(x, float):
        if not math.isfinite(x):
            return None if math.isnan(x) else (1e30 if x > 0 else -1e30)
        return float(f"{x:.{k}g}")
    if isinstance(x, (np.floating,)):
        return _r(float(x), k)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, dict):
        return {str(a): _r(b, k) for a, b in x.items()}
    if isinstance(x, (list, tuple)):
        return [_r(b, k) for b in x]
    return x


# =========================================================================== поле температур по узлам
def temperature_nodes(mesh, part):
    r = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1])
    ts = part["T_spec"]
    if ts["type"] == "quad":
        r_in = mesh.meta.get("r_bore_ref", mesh.meta.get("r_bore", 0.0))     # уменьшенное отверстие (l3_lame): поле - как при s = 1
        r_out = ts["r_out"]
        x = np.clip((r - r_in) / max(r_out - r_in, 1e-9), 0.0, 1.0)
        return ts["T_in"] + (ts["T_out"] - ts["T_in"]) * x ** 2
    rb, R, rr = ts["r_bore"], ts["R"], ts["r_root"]
    T = np.empty(len(r))
    d = r < R
    T[d] = ts["T_hub"] + (ts["T_rim"] - ts["T_hub"]) * ((r[d] - rb) / max(R - rb, 1e-9)) ** 2
    a = (~d) & (r < rr)
    T[a] = ts["T_rim"] + (ts["T_blade"] - ts["T_rim"]) * (r[a] - R) / max(rr - R, 1e-9)
    T[r >= rr] = ts["T_blade"]
    return T


# =========================================================================== одна деталь
def build_mesh(part, level):
    if part["kind"] == "wheel":
        return G.wheel_sector(part["geom"], level=level)
    return G.axial_sector(part["geom"], level=level)


def part_materials(part):
    """материалы по классам элементов: ступица/диск, лопатка, замок (ножка, полка); мёртвый обод - ортотропный (ccx3d.ring_cards)"""
    blade = M.for_part(part["alloy"])
    disc = M.for_part(part.get("disc_alloy") or part["alloy"])
    return {G.CLASS_HUB: disc, G.CLASS_BLADE: blade, G.CLASS_ATT: blade}


def _mat_cards(mats, mesh):
    present = sorted(set(int(c) for c in mesh.ecls))
    iso = [c for c in present if c != G.CLASS_RING]
    out = []
    if all(mats[c].alloy == mats[iso[0]].alloy and mats[c].rho == mats[iso[0]].rho for c in iso):
        if len(iso) == len(present):
            return C.material_cards(mats[iso[0]], "MAT", "EALL")
        out += C.material_cards(mats[iso[0]], "MAT", "EISO")
        out.insert(0, "*ELSET, ELSET=EISO\n" + ", ".join(f"E{G.CLASS_NAMES[c]}" for c in iso))
    else:
        for c in iso:
            out += C.material_cards(mats[c], f"M{G.CLASS_NAMES[c]}", f"E{G.CLASS_NAMES[c]}")
    if G.CLASS_RING in present:
        rho = 0.5 * (mats[G.CLASS_HUB].rho + mats[G.CLASS_BLADE].rho)
        out += C.ring_cards(mats[G.CLASS_HUB], rho, G.A["dead_fill"], G.A["ring_E_theta"])
    return out


def freq_units(ff, nd_max, split):
    """отрезки частот при --freq-split: (доля, ND от, ND до); на долю - m = ⌈split / число долей⌉ отрезков ND поровну
    (не больше числа ND). split <= 1 - None (один вход на все доли, как прежде)"""
    if split <= 1:
        return None
    n_nd = int(nd_max) + 1
    m = max(1, min(n_nd, -(-int(split) // len(ff))))
    edges = [round(i * n_nd / m) for i in range(m + 1)]
    return [(f, a, b - 1) for f in ff for a, b in zip(edges[:-1], edges[1:]) if b > a]


def _freq_split(workdir, N, cards, rpm, ff, node_ids, T, nmodes, nd_max, timeout, split):
    """частоты отрезками freq_units: до split вызовов ccx одновременно (потоки - только ожидание процессов ccx), каждый в своей
    папке со ссылкой на mesh.inp. Возврат: (сводка вызовов как run_ccx, таблицы частот по долям ff - [{ND: [f...]}])"""
    units = freq_units(ff, nd_max, split)
    mesh = os.path.abspath(os.path.join(workdir, "mesh.inp"))

    def one(iu):
        i, (f, a, b) = iu
        wd = os.path.join(workdir, f"fq{i:03d}")
        os.makedirs(wd, exist_ok=True)
        os.symlink(mesh, os.path.join(wd, "mesh.inp"))
        r = C.run_ccx_retry(wd, "freq", C.freq_deck(N, cards, rpm, [f], node_ids, T, nmodes, b, nd_min=a), timeout=timeout)
        eig = C.read_eigen_steps(os.path.join(wd, "freq.dat")) if r["ok"] else []
        shutil.rmtree(wd, ignore_errors=True)
        return r, eig
    t0, tc0 = time.time(), C._children_cpu()
    with ThreadPoolExecutor(min(int(split), len(units))) as ex:
        outs = list(ex.map(one, enumerate(units)))
    errs = [f"доля {u[0]:g}, ND {u[1]}-{u[2]}: {r['errors'] or r['rc']}" for u, (r, _) in zip(units, outs) if not r["ok"]]
    bad = [f"доля {u[0]:g}, ND {u[1]}-{u[2]}: таблиц {len(e)}" for u, (r, e) in zip(units, outs) if r["ok"] and len(e) != 1]
    tables = {f: {} for f in ff}
    for (f, a, b), (r, e) in zip(units, outs):
        if r["ok"] and len(e) == 1:
            tables[f].update({nd: v for nd, v in e[0].items() if a <= nd <= b})
    run = dict(ok=not errs and not bad, rc=0 if not errs else "units", errors=(errs + bad)[:5], seconds=round(time.time() - t0, 2),
               cpu_s=round(C._children_cpu() - tc0, 2), warnings=sum(r["warnings"] for r, _ in outs),
               maxrss_mb=max(r.get("maxrss_mb") or 0 for r, _ in outs), split=int(split), units=len(units),
               unit_seconds=[r["seconds"] for r, _ in outs])
    return run, [tables[f] for f in ff]


def run_part(part, workdir, opts, level=None, freq_fracs=None, static_fracs=None, keep=False, freq_split=1, nd_max=None):
    """деталь: сетка -> статика -> частоты -> критерии -> вердикт. Ошибка не роняет вариант: статус «ошибка» с причиной.
    freq_split > 1 - частоты отрезками (_freq_split), кроме cold_zero; nd_max - частоты только ND 0..nd_max (сетка сходимости;
    None - все ND 0..N/2)"""
    level = level or opts["level"]
    t0 = time.time()
    res = dict(id=part["id"], kind=part["kind"], role=part["role"], stage=part["stage"], rpm=part["rpm"], alloy=part["alloy"],
               disc_alloy=part.get("disc_alloy"), level=level, status="ok")
    if part.get("l2_stage"):                                 # режим L3: колесо - ступень файла заданий L2 (отпечаток аргументов)
        res.update(l2_stage=part["l2_stage"], args_fp=part["args_fp"])
    os.makedirs(workdir, exist_ok=True)
    try:
        mesh = build_mesh(part, level)
    except Exception as e:                                   # noqa: BLE001
        res.update(status="ошибка", stage_failed="geometry", error=f"{type(e).__name__}: {e}"[:600], t_total_s=round(time.time() - t0, 1))
        return res
    meta = {k: v for k, v in mesh.meta.items() if k != "hub_polygon"}
    res["mesh"] = meta
    try:
        mats = part_materials(part)
        res["materials"] = {G.CLASS_NAMES[c]: m.describe() for c, m in mats.items() if c in set(int(x) for x in mesh.ecls)}
        T = temperature_nodes(mesh, part)
        mesh.write_inp(os.path.join(workdir, "mesh.inp"))
        cards = _mat_cards(mats, mesh)
        N = mesh.meta["Z"]
        # колесо заодно, сплошной диск; уменьшенное отверстие (l3_lame) - исключение то же, что при s = 1 (2·r_отв(s = 1)): пик ищется в той
        # же области ступицы, что у колеса s = 1 (проверка Ламе, lame_check.py); пик у своего отверстия (2·r_отв) - bore_scale, справочно
        excl = 2.0 * mesh.meta.get("r_bore_ref", mesh.meta["r_bore"]) if part["geom"].get("bore") == "core" else None
        res["T_field"] = dict(spec=part["T_spec"], T_min_C=float(T.min()), T_max_C=float(T.max()))
        # ------------------------------------------------ статика
        sf = static_fracs or opts["static_fracs"]
        st_run = C.run_ccx_retry(workdir, "static", C.static_deck(N, cards, part["rpm"], sf, mesh.node_ids, T),
                                 timeout=opts["timeout_s"])
        res["ccx_static"] = st_run
        if not st_run["ok"]:
            raise RuntimeError(f"ccx статика: {st_run['errors'] or st_run['rc']}")
        steps = C.read_frd_steps(os.path.join(workdir, "static.frd"))
        if len(steps) < len(sf):
            raise RuntimeError(f"в static.frd {len(steps)} шагов из {len(sf)}")
        sres, ev100, S100 = [], None, None
        for k, f in enumerate(sf):
            ids, S = steps[k]["STRESS"]
            Sn = Q.align(mesh, ids, S[:, :6])
            ev_k, ev = Q.static_eval(mesh, mats, T, Sn, f, excl)
            ids_u, U = steps[k]["DISP"]
            Un = Q.align(mesh, ids_u, U[:, :3])
            ev_k["u_max_mm"] = float(np.nanmax(np.linalg.norm(Un, axis=1)) * 1e3)
            sres.append(ev_k)
            if k == 0:
                ev100, S100 = ev, Sn
            if abs(f - 1.2) < 1e-9:
                rob120 = Q.robinson(mesh, mats[G.CLASS_HUB], Sn, T)
        res["static"] = dict(fractions=sf, steps=sres)
        if mesh.meta.get("core_bore_scale") is not None:   # l3_lame: та же статика, исключение у своего отверстия (правило post3d) - справочно
            ev_own, _ = Q.static_eval(mesh, mats, T, S100, sf[0], 2.0 * mesh.meta["r_bore"])
            res["bore_scale"] = dict(scale=mesh.meta["core_bore_scale"], r_bore=mesh.meta["r_bore"], r_bore_ref=mesh.meta["r_bore_ref"],
                                     excl_r=excl, excl_own_r=2.0 * mesh.meta["r_bore"], rpm_frac=sf[0],
                                     hub_own=ev_own["regions"].get("hub"),
                                     note="static.steps - исключение 2·r_отв(s = 1), как у колеса s = 1; hub_own - то же решение ccx, "
                                          "исключение 2·r_отв своего отверстия (правило post3d), справочно")
        rob = Q.robinson(mesh, mats[G.CLASS_HUB], S100, T)
        if rob and rob.get("margin") is not None:
            rob = dict(rob, margin_120=rob["margin"] / 1.2,
                       margin_120_direct=(rob120 or {}).get("margin") if 1.2 in sf else None)
            dm = mats[G.CLASS_HUB]
            if dm.creep:
                lm, _ = dm.rupture_h(rob["hoop_mean_MPa"], rob["T_mean_C"])
                lh, _ = dm.rupture_h(rob["hoop_mean_MPa"], rob["T_hot_C"])
                rob.update(section_life_mean_h=lm, section_life_h=lh)
        res["burst"] = rob
        res["creep"] = Q.creep_eval(mesh, mats, ev100, T, mesh.meta)
        res["lcf"] = Q.lcf_eval(mats, sres[0])
        if part["alloy"] == "Si3N4":
            res["weibull"] = Q.weibull_eval(mesh, S100, N)
        if not keep:
            for f in ("static.frd",):
                try:
                    os.remove(os.path.join(workdir, f))
                except OSError:
                    pass
        # ------------------------------------------------ частоты
        ff = freq_fracs if freq_fracs is not None else opts["freq_fracs"]
        ndm = N // 2 if nd_max is None else max(0, min(N // 2, int(nd_max)))
        if ff and freq_split > 1 and not opts.get("cold_zero"):
            fr, eig = _freq_split(workdir, N, cards, part["rpm"], ff, mesh.node_ids, T, opts["nmodes"], ndm, opts["timeout_s"],
                                  freq_split)
            res["ccx_freq"] = fr
            if not fr["ok"]:
                raise RuntimeError(f"ccx частоты: {fr['errors'] or fr['rc']}")
        elif ff:
            fr = C.run_ccx_retry(workdir, "freq", C.freq_deck(N, cards, part["rpm"], ff, mesh.node_ids, T, opts["nmodes"], ndm,
                                                             opts.get("cold_zero")), timeout=opts["timeout_s"])
            res["ccx_freq"] = fr
            if not fr["ok"]:
                raise RuntimeError(f"ccx частоты: {fr['errors'] or fr['rc']}")
            eig = C.read_eigen_steps(os.path.join(workdir, "freq.dat"))
            if opts.get("cold_zero"):
                res["freq_cold"] = {str(k): v for k, v in eig[0].items()}
                eig = eig[1:]
        if ff:
            if len(eig) != len(ff):
                raise RuntimeError(f"в freq.dat {len(eig)} таблиц частот из {len(ff)}")
            table = list(zip(ff, eig))
            res["campbell"] = Q.campbell(table, part["rpm"], N, part["eo_sources"], part["op"], part.get("free_stator"))
        v, hard, soft = Q.verdict(res)
        res.update(verdict=v, reasons_hard=hard, reasons_soft=soft)
    except Exception as e:                                   # noqa: BLE001
        res.update(status="ошибка", error=f"{type(e).__name__}: {e}"[:600], trace=traceback.format_exc()[-1500:])
    finally:
        if not keep:
            for f in glob.glob(os.path.join(workdir, "*")):
                if not f.endswith((".log", ".sta")):
                    try:
                        os.remove(f)
                    except OSError:
                        pass
    res["t_total_s"] = round(time.time() - t0, 1)
    res["cpu_ccx_s"] = round(sum((res.get(k) or {}).get("cpu_s", 0.0) for k in ("ccx_static", "ccx_freq")), 1)
    return _r(res)


def _conv(base, fine):
    """сходимость по двум сеткам: изменение ключевых величин (fine/base - 1)"""
    def g(r, path):
        x = r
        for k in path:
            if x is None:
                return None
            x = x[k] if isinstance(k, int) and isinstance(x, list) and k < len(x) else (x.get(k) if isinstance(x, dict) else None)
        return x
    out = {}
    for name, path in (("burst_margin", ("burst", "margin")), ("hoop_mean", ("burst", "hoop_mean_MPa")),
                       ("vm_hub_avg", ("static", "steps", 0, "regions", "hub", "vm_peak_avg_MPa")),
                       ("vm_blade_avg", ("static", "steps", 0, "regions", "blade", "vm_peak_avg_MPa")),
                       ("vm_blade_node", ("static", "steps", 0, "regions", "blade", "vm_peak_node_MPa"))):
        a, b = g(base, path), g(fine, path)
        if isinstance(a, (int, float)) and isinstance(b, (int, float)) and a:
            out[name] = b / a - 1
    # частоты - при одной и той же частоте вращения CONV_FREQ_FRAC на обеих сетках: у сетки fine таблица только из этой доли
    # (_part_job, freq_fracs=[1.0]), у основной - строка той же доли. До 10.12.2026 бралась последняя строка основной таблицы
    # (доля 1,2 при freq_fracs по умолчанию): к отличию сеток примешивалось ужесточение от скорости
    fa, fb = _campbell_row(base, CONV_FREQ_FRAC), _campbell_row(fine, CONV_FREQ_FRAC)
    if fa and fb:
        devs = []
        for nd, v in fa["nd"].items():
            w = fb["nd"].get(nd) or []
            for k, (x, y) in enumerate(zip(v[:3], w[:3])):
                if x:
                    devs.append((abs(y / x - 1), y / x - 1, nd, k + 1))
        if devs:
            top = max(devs)
            out["freq_first3_max_abs"] = top[0]
            out["freq_first3_at"] = dict(nd=top[2], mode=top[3], rel=top[1])
            out["freq_rpm_frac"] = CONV_FREQ_FRAC
    # сетка fine: узлы и время (вход сметы make_jobs_fea_mass.py; ccx_*, t_* при слиянии в сверку повтора не входят) и её таблица
    # частот (строка CONV_FREQ_FRAC) - для сверки и пересчёта метрики без повтора ccx
    m = fine.get("mesh") or {}
    out["fine"] = dict(n_nodes=m.get("n_nodes"), t_geometry_s=m.get("t_geometry_s"), t_mesh_s=m.get("t_mesh_s"),
                       t_total_s=fine.get("t_total_s"), ccx_static=fine.get("ccx_static"), ccx_freq=fine.get("ccx_freq"),
                       campbell_table=[fb] if fb else None)
    return out


CONV_FREQ_FRAC = 1.0           # доля частоты вращения сверки частот двух сеток (сетка fine считается только при ней)


def _campbell_row(r, frac):
    """строка таблицы Кэмпбелла итога детали при доле частоты вращения frac (нет строки или таблицы - None)"""
    for t in ((r or {}).get("campbell") or {}).get("table") or []:
        if t.get("nd") and isinstance(t.get("rpm_frac"), (int, float)) and abs(t["rpm_frac"] - frac) < 1e-9:
            return t
    return None


# =========================================================================== вариант
def _part_job(args):
    j, part, root, opts, mode, split = args
    wd = os.path.join(root, f"j{j}_{part['id']}_{mode}")
    try:
        if mode == "conv":                       # без частот основной сетки (--freq-fracs none) - и у сетки сходимости только статика
            r = run_part(part, wd, opts, level=opts["conv_level"], freq_fracs=[1.0] if opts["freq_fracs"] else [], static_fracs=[1.0],
                         freq_split=split, nd_max=opts.get("conv_nd_max"))
        else:
            r = run_part(part, wd, opts, freq_split=split)
    finally:
        shutil.rmtree(wd, ignore_errors=True)
    return j, part["id"], mode, r


def variant_verdict(parts_res, pending):
    hard = [f"{p['id']}: {x}" for p in parts_res for x in p.get("reasons_hard") or []]
    soft = [f"{p['id']}: {x}" for p in parts_res for x in p.get("reasons_soft") or []]
    errs = [f"{p['id']}: {p.get('error')}" for p in parts_res if p.get("status") != "ok"]
    if hard:
        v = "отказ"
    elif errs:
        v = "ошибка"
    elif soft:
        v = "условно"
    elif not parts_res:
        v = "нет деталей"
    else:
        v = "годен"
    return v, hard, soft, errs


def summarize_variant(c, parts_res, pending, conv=None, t_s=None):
    v, hard, soft, errs = variant_verdict(parts_res, pending)

    def mins(fn):
        vals = [x for x in (fn(p) for p in parts_res) if isinstance(x, (int, float))]
        return min(vals) if vals else None
    b120s = [x for x in (Q.burst_margin_120(p.get("burst")) for p in parts_res) if isinstance(x[0], (int, float))]
    b120, b120_basis = min(b120s, key=lambda x: x[0]) if b120s else (None, None)     # шаг 120 %, пересчёт - если шага нет
    yr = max([x for x in ((((p.get("static") or {}).get("steps") or [{}])[0]).get("yield_ratio_avg_max") for p in parts_res)
              if isinstance(x, (int, float))], default=None)
    life = mins(lambda p: min([x for x in [v_.get("life_avg_h") if k != "blade_root" else v_.get("life_h")
                                           for k, v_ in (p.get("creep") or {}).items()] if isinstance(x, (int, float))], default=None))
    lcf = mins(lambda p: min([x.get("cycles") for x in (p.get("lcf") or {}).values() if isinstance(x.get("cycles"), (int, float))],
                             default=None))
    nres = sum(1 for p in parts_res for x in ((p.get("campbell") or {}).get("crossings") or []) if x["in_range"])
    return _r(dict(j=c["j"], idx=c["idx"], kv=c.get("kv"), arch=c.get("arch"), niche=c.get("niche"), score_l1=c.get("score"),
                   feasible_l1=c.get("feasible"), verdict=v, reasons_hard=hard, reasons_soft=soft, errors=errs, pending=pending,
                   summary=dict(burst_min_120=b120, burst_min_120_basis=b120_basis, yield_ratio_max=yr, life_min_h=life,
                                lcf_min_cycles=lcf, resonances_in_range=nres, parts=len(parts_res), parts_ok=sum(1 for p in parts_res if p.get("status") == "ok")),
                   parts=parts_res, conv=conv, t_s=t_s, **({"key": c["key"]} if c.get("key") else {})))


def run_variants(cases, root, opts, workers=1, conv_every=0, freq_split=1, conv_freq_split=1):
    """все детали всех вариантов - один пул процессов; итог - по вариантам в порядке cases. freq_split / conv_freq_split -
    отрезков частот одновременно у детали основной сетки / сетки сходимости (память ccx на сетке fine больше)"""
    jobs, meta = [], {}
    for r, c in enumerate(cases):
        parts, pending = case_parts(c)
        meta[c["j"]] = dict(c=c, n=len(parts), pending=pending, order=[p["id"] for p in parts], t0=None)
        for p in parts:
            jobs.append((c["j"], p, root, opts, "main", freq_split))
            if conv_every and r % conv_every == 0:
                jobs.append((c["j"], p, root, opts, "conv", conv_freq_split))
                meta[c["j"]]["conv"] = True
    got = {}
    t0 = time.time()
    if workers > 1 and len(jobs) > 1:
        with ProcessPoolExecutor(workers) as ex:
            futs = [ex.submit(_part_job, jb) for jb in jobs]
            for f in as_completed(futs):
                j, pid, mode, r = f.result()
                got[(j, pid, mode)] = r
    else:
        for jb in jobs:
            j, pid, mode, r = _part_job(jb)
            got[(j, pid, mode)] = r
    out = []
    for c in cases:
        m = meta[c["j"]]
        pr = [got[(c["j"], pid, "main")] for pid in m["order"]]
        conv = None
        if m.get("conv"):
            conv = {pid: _conv(got[(c["j"], pid, "main")], got[(c["j"], pid, "conv")]) for pid in m["order"]
                    if got.get((c["j"], pid, "conv"), {}).get("status") == "ok" and got[(c["j"], pid, "main")].get("status") == "ok"}
        out.append(summarize_variant(c, pr, m["pending"], conv, round(sum(p.get("t_total_s") or 0 for p in pr), 1)))
    return out, round(time.time() - t0, 1)


# =========================================================================== случаи (вход задач)
def load_cases(path):
    d = json.load(open(path, encoding="utf-8"))
    return d, d["cases"]


def prepare_from_l1(l1_dirs, kv, M_, shards, tag="", feasible_only=True, score_min=None):
    if FUNNEL not in sys.path:
        sys.path.insert(0, FUNNEL)
    import merge_l1 as ML1                       # noqa: E402
    found = ML1.find_parts(l1_dirs, kv, M_, shards, tag)
    cols, rows, det, ref, checks, calls = ML1.merge_parts(found, kv, M_, shards)
    recs = [dict(zip(cols, r)) for r in rows]
    sel = []
    for r in recs:
        d = det.get(r["j"])
        if not d or (feasible_only and not r.get("feasible")):
            continue
        if score_min is not None and (r.get("score") is None or r["score"] < score_min):
            continue
        v = dict(d, j=r["j"], idx=r["idx"], kv=kv, arch=r["arch"], niche=r.get("niche"), score=r.get("score"), feasible=r.get("feasible"),
                 n_rpm=r["n_rpm"], G=r["G"])
        sel.append(P.compact(v))
    sel.sort(key=lambda v: (-(v.get("score") or 0.0), v["j"]))
    src = dict(kind="l1_parts", dirs=l1_dirs, kv=kv, M=M_, shards=shards, input_sha256=ref.get("input_sha256"), code_sha_l1=ref.get("code_sha"),
               merge_checks={k: v for k, v in checks.items() if k in ("files", "missing", "duplicate_conflict", "indices_ok", "n_rows")},
               n_records=len(recs), n_feasible=sum(1 for r in recs if r.get("feasible")), n_with_details=len(det))
    return sel, src


def prepare_from_top50(path):
    d = json.load(open(path, encoding="utf-8"))
    sel = [P.compact(dict(v, kv=v.get("kv") or d.get("kv"), feasible=1, score=v.get("score"), G=v["G"], n_rpm=v["n_rpm"]))
           for v in d["selected"]]
    return sel, dict(kind="top50", file=os.path.relpath(path, GTU), sha256=_sha(path), kv=d.get("kv"), M=d.get("M"))


# --------------------------------------------------------------------------- режим L3: отбор уровня 3 итога L2
WHEEL_ARGS_TOL = 2e-3      # колесо записи уровня 1 против аргументов файла заданий L2: те же числа до округления funnel_l2 (4-5 знаков)
L3_DISC_RULE = ("диски осевых ступеней - сплошные (решение 04.12.2026: вердикт - сплошной диск, как уровень 1; v3.3 - СТ сплошной): "
                "технологическое отверстие geom3d.A solid_disc_bore_R·R, пик у него из оценок исключается, опора для частот - "
                "отверстие и торцы ступицы до disc_shaft_R·R (оценка); поле температур - уровня 1 «a» (обод Tb - 150 K, ступица "
                "-200 K по квадрату радиуса от оси), а не расчётное поле disc_thermal v3.3")


WHEEL_BASE_ARGS = ("m", "pr", "rpm", "d2", "z", "no_splitters", "b2", "beta2b", "d1s", "nu", "gap", "t01", "p01", "double_sided")
# прочие аргументы impeller.py --case custom (имя в файле заданий -> параметр impeller.Impeller): в записи уровня 1 их нет, колесо
# строится с ними (impeller_extra -> geom3d.make_impeller); например incidence - раскрытие входа под запирание (L3 v3.3+)
WHEEL_EXTRA_ARGS = dict(incidence="incidence", m_split="m_split", lz="Lz", beta1h="beta1h", beta1s="beta1s")


def wheel_geom_from_args(a):
    """аргументы impeller.py ступени файла заданий L2 (funnel_l2.variant_case) -> поля geom колеса (geom3d.make_impeller).
    Аргумент вне WHEEL_BASE_ARGS и WHEEL_EXTRA_ARGS - отказ (колесо не то, что у SU2 L3, молча строить нельзя)"""
    unknown = sorted(set(a) - set(WHEEL_BASE_ARGS) - set(WHEEL_EXTRA_ARGS))
    if unknown:
        raise ValueError(f"аргументы impeller.py {unknown} не переносятся в geom3d (дописать WHEEL_EXTRA_ARGS)")
    g = dict(m=float(a["m"]), PR=float(a["pr"]), rpm=float(a["rpm"]), D2=float(a["d2"]), Z=int(a["z"]),
             splitters=not a.get("no_splitters"), b2=float(a["b2"]), beta2b=float(a["beta2b"]), D1s=float(a["d1s"]),
             nu=float(a["nu"]), gap=float(a["gap"]), double_sided=bool(a.get("double_sided")), T01=float(a["t01"]),
             p01=float(a["p01"]))
    extra = {WHEEL_EXTRA_ARGS[k]: float(v) for k, v in sorted(a.items()) if k in WHEEL_EXTRA_ARGS and v is not None}
    if extra:
        g["impeller_extra"] = extra
    return g


def args_fp(a):
    """отпечаток аргументов колеса - как funnel_l2._stage_fp (json с сортировкой ключей), sha256[:16]"""
    return hashlib.sha256(json.dumps(a, sort_keys=True).encode()).hexdigest()[:16]


def case_parts(c):
    """детали варианта (parts3d.variant_parts) и правки режима L3: колесо - по аргументам ступени файла заданий L2 (wheel_args),
    диски осевых ступеней - сплошные (disc_bore). Без этих полей - как parts3d.
    Серия l3_lame (lame_series.py): core_bore_scale s - технологическое отверстие цельных колёс компрессора (bore = core) × s
    (geom3d.core_bore_scale; колёса под стяжку и турбины не меняются; s = 1 - как без поля; нет цельного колеса компрессора -
    отказ), only_parts - только эти детали варианта (нет такой детали - отказ)"""
    parts, pending = P.variant_parts(c)
    wa = c.get("wheel_args") or {}
    for p in parts:
        if p["kind"] == "wheel" and p["role"] == "comp" and str(p["stage"]) in wa:
            a = wa[str(p["stage"])]
            if args_fp(a["args"]) != a["fp"]:
                raise ValueError(f"{a['id']}: отпечаток аргументов колеса не совпадает с файлом случаев")
            p["geom"] = dict(p["geom"], **wheel_geom_from_args(a["args"]))
            p["l2_stage"], p["args_fp"] = a["id"], a["fp"]
        elif p["kind"] == "axial" and c.get("disc_bore") == "solid":
            p["geom"] = dict(p["geom"], bore="core", bore_R=G.A["solid_disc_bore_R"])
            p["T_spec"] = dict(p["T_spec"], r_bore=0.0)
    only = c.get("only_parts")
    if only:
        miss = sorted(set(only) - {p["id"] for p in parts})
        if miss:
            raise ValueError(f"only_parts {miss}: таких деталей у варианта нет ({[p['id'] for p in parts]})")
        parts = [p for p in parts if p["id"] in set(only)]
        pending = [x for x in pending if x.get("id") in set(only)]
    s = c.get("core_bore_scale")
    if s is not None and float(s) != 1.0:
        G.core_bore_scale(dict(bore="core", core_bore_scale=s))            # s вне допустимого - отказ здесь, до сетки
        scaled = 0
        for p in parts:
            if p["kind"] == "wheel" and p["role"] == "comp" and p["geom"].get("bore") == "core":
                p["geom"] = dict(p["geom"], core_bore_scale=float(s))
                scaled += 1
        if not scaled:
            raise ValueError(f"core_bore_scale {float(s):g}: у деталей случая нет цельного колеса компрессора (bore = core)")
    return parts, pending


def wheel_identity(c):
    """колёса варианта из записи уровня 1 (parts3d) против аргументов файла заданий L2: наибольшее относительное отличие чисел,
    целые и флаги - точно; ступени без пары. Возврат: (наибольшее отличие, [расхождения])"""
    parts, _ = P.variant_parts(c)
    wa = c.get("wheel_args") or {}
    wheels = {str(p["stage"]): p for p in parts if p["kind"] == "wheel" and p["role"] == "comp"}
    bad, dev = [], 0.0
    for st in sorted(set(wheels) | set(wa)):
        if st not in wheels or st not in wa:
            bad.append(f"ступень {st}: " + ("нет колеса в записи уровня 1" if st not in wheels else "нет аргументов в файле заданий L2"))
            continue
        g0, g1 = wheels[st]["geom"], wheel_geom_from_args(wa[st]["args"])
        for k, v in g1.items():
            if k == "impeller_extra":                    # аргументов сверх записи уровня 1 там нет - сверять не с чем
                continue
            u = g0.get(k)
            if isinstance(v, bool) or isinstance(v, int):
                if bool(u) != v if isinstance(v, bool) else int(u) != v:
                    bad.append(f"ступень {st}: {k} {u} != {v}")
            else:
                d = abs(float(u) - v) / max(abs(v), 1e-12)
                dev = max(dev, d)
                if d > WHEEL_ARGS_TOL:
                    bad.append(f"ступень {st}: {k} {u:.6g} != {v:.6g} ({d:.2e})")
    return dev, bad


def _l2_top50(MJ, l2, depth=0):
    """записи уровня 1 файла заданий: input (файл заданий funnel_l2.prepare) или source - файл заданий, из которого собран этот
    (например, колёса L3 с раскрытым входом), по цепочке; sha256 каждого звена сверяется. Возврат: (путь от корня, sha256, документ)"""
    if l2.get("input", {}).get("path"):
        rel, sha = l2["input"]["path"], l2["input"]["sha256"]
        if _sha(MJ._p(rel)) != sha:
            raise SystemExit(f"{rel}: sha256 не тот, что записан в файле заданий - записи уровня 1 не те")
        return rel, sha, json.load(open(MJ._p(rel), encoding="utf-8"))
    src = l2.get("source") or {}
    if depth < 3 and src.get("path") and src.get("sha256"):
        if _sha(MJ._p(src["path"])) != src["sha256"]:
            raise SystemExit(f"{src['path']}: sha256 не тот, что записан в файле заданий (source)")
        return _l2_top50(MJ, json.load(open(MJ._p(src["path"]), encoding="utf-8")), depth + 1)
    raise SystemExit("в файле заданий нет ссылки на записи уровня 1 (input или source с sha256)")


def prepare_from_l3(select=None, keys=None, l2_cases=None):
    """варианты отбора уровня 3 итога L2 -> случаи 3D: запись уровня 1 (вход файла заданий L2, sha256 сверен) + аргументы колёс
    (wheel_args) + сплошные диски (disc_bore). Ворота: вариант L2 - та же запись уровня 1 (j, idx, место), колёса совпадают до
    округления (WHEEL_ARGS_TOL), колёса всех ступеней с парой. Порядок - как в отборе (убывание оценки уровня 1).
    l2_cases - файл заданий с колёсами (путь от корня репозитория; по умолчанию make_jobs_l23.L3V3["cases"] - тот же, что у SU2 L3):
    на новый отбор или колёса с раскрытым входом пересборка - тем же вызовом с другим файлом"""
    if FUNNEL not in sys.path:
        sys.path.insert(0, FUNNEL)
    import make_jobs_l23 as MJ                   # noqa: E402 - единственный источник отбора L3 и файла заданий
    sel = MJ.l3v3_selection(select)
    cases_rel = os.path.relpath(os.path.abspath(l2_cases), os.path.dirname(os.path.dirname(GTU))) if l2_cases else MJ.L3V3["cases"]
    l2 = json.load(open(MJ._p(cases_rel), encoding="utf-8"))
    top_rel, top_sha, top = _l2_top50(MJ, l2)
    by_key = {v["key"]: v for v in l2["variants"]}
    by_j = {int(v["j"]): v for v in top["selected"]}
    out, ident = [], []
    if keys:
        miss = [k for k in keys if k not in sel["variants"]]
        if miss:
            raise SystemExit(f"--keys {miss}: нет в отборе {sel['key']} ({sel['variants']})")
    for rank, key in enumerate(sel["variants"], 1):
        if keys and key not in keys:
            continue
        v2 = by_key.get(key)
        if v2 is None:
            raise SystemExit(f"{cases_rel}: нет варианта отбора {key}")
        rec = by_j.get(int(v2["j"]))
        if rec is None or int(rec["idx"]) != int(v2["idx"]) or int(rec["div_rank"]) != int(v2["div_rank"]):
            raise SystemExit(f"{key}: запись уровня 1 (j {v2['j']}) не совпадает с файлом заданий L2 по idx или месту")
        c = P.compact(dict(rec, kv=rec.get("kv") or top.get("kv"), feasible=1, score=rec.get("score"), G=rec["G"], n_rpm=rec["n_rpm"]))
        c.update(key=key, div_rank=int(v2["div_rank"]), l3_rank=rank, disc_bore="solid",
                 wheel_args={str(st["stage"]): dict(id=st["id"], args=st["args"], fp=args_fp(st["args"])) for st in v2["stages"]})
        dev, bad = wheel_identity(c)
        if bad:
            raise SystemExit(f"{key}: колёса записи уровня 1 и файла заданий L2 разные: {bad[:4]}")
        extra = sorted({k for w in c["wheel_args"].values() for k in w["args"] if k in WHEEL_EXTRA_ARGS})
        ident.append(dict(key=key, wheels=[w["id"] for w in c["wheel_args"].values()], max_rel_dev=dev,
                          **({"args_beyond_l1": extra} if extra else {})))
        out.append(c)
    n_wheels = sum(len(c["wheel_args"]) for c in out)
    src = dict(kind="l3_select", select=sel["key"], select_file=sel["path"], select_sha256=sel["sha256"], l3_key=sel["l3_key"],
               what=sel["what"], cases=cases_rel, cases_sha256=_sha(MJ._p(cases_rel)), top50=top_rel, top50_sha256=top_sha,
               kv=l2.get("kv") or top.get("kv"), M=top.get("M"), n_variants=len(out), n_wheels=n_wheels,
               subset=(list(keys) if keys else None),
               identity=dict(rule=f"колесо = аргументы impeller.py ступени файла заданий L2 (отпечаток args_fp, как funnel_l2._stage_fp); "
                                  f"запись уровня 1 даёт те же числа до округления (допуск {WHEEL_ARGS_TOL:g})",
                             max_rel_dev=max([x["max_rel_dev"] for x in ident], default=None), variants=ident,
                             su2_l3="SU2 L3 (platform/su2/l3_line.py) строит колесо тем же impeller.py custom по тем же аргументам, но с "
                                    "зазором 0 (сетка CFD); здесь - зазор из аргументов (лопатка короче на зазор)"),
               disc_rule=L3_DISC_RULE)
    return out, src


def write_cases(sel, src, out):
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    doc = dict(title="массовая 3D-прочность: случаи (варианты уровня 1)", date=DATE, source=src, n=len(sel), code_sha=code_sha(),
               order="по оценке уровня 1 (убывание), затем j; часть варианта r = r % S", cases=sel)
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(_r(doc, 8), fh, ensure_ascii=False, separators=(",", ":"))
    return out


# =========================================================================== перепись сеток (для сметы)
def _census_job(args):
    j, key, part, level = args
    t0 = time.time()
    try:
        mesh = build_mesh(part, level)
        m = mesh.meta
        return dict(j=j, key=key, id=part["id"], kind=part["kind"], role=part["role"], Z=m["Z"], nd=m["Z"] // 2 + 1, nodes=m["n_nodes"],
                    elems=m["n_elems"], n_bore=len(mesh.sets["NBORE"]), minSICN2=m["quality"].get("minSICN_order2"),
                    t_mesh_s=round(time.time() - t0, 1), l2_stage=part.get("l2_stage"))
    except Exception as e:                                   # noqa: BLE001
        return dict(j=j, key=key, id=part["id"], kind=part["kind"], error=f"{type(e).__name__}: {e}"[:300], t_mesh_s=round(time.time() - t0, 1))


def census(cases_path, level="base", workers=1):
    """сетки всех деталей файла случаев без ccx: узлы, элементы, Z, число узловых диаметров - вход сметы make_jobs_fea_mass.py"""
    doc, cases = load_cases(cases_path)
    jobs = [(c["j"], c.get("key"), p, level) for c in cases for p in case_parts(c)[0]]
    if workers > 1:
        with ProcessPoolExecutor(workers) as ex:
            rows = list(ex.map(_census_job, jobs))
    else:
        rows = [_census_job(jb) for jb in jobs]
    return dict(title="массовая 3D-прочность: перепись сеток (без ccx)", date=DATE, cases=os.path.basename(cases_path),
                cases_sha256=_sha(cases_path), code_sha=code_sha(), mesh_code_sha=mesh_code_sha(), level=level, n_parts=len(rows),
                n_errors=sum(1 for r in rows if r.get("error")), parts=_r(rows))


# =========================================================================== части и слияние
def part_name(kv, n, k, S, tag=""):
    return f"{PART_PREFIX}{tag}_{kv}_n{n}_s{k:03d}of{S:03d}.json.gz"


# =========================================================================== кэш: детали с теми же входами
# Деталь, посчитанная прежним прогоном с тем же входом, тем же кодом и теми же параметрами счёта, не считается заново: итог
# берётся из итога слияния того прогона (fea3d_results*.json.gz). Вход - деталь case_parts целиком (геометрия, частота вращения,
# материалы, поле температур, источники возбуждения), режим (main, conv), opts без REUSE_OPTS_SKIP и code_sha() (весь код папки:
# сетка, вход ccx, разбор итогов, сверка сеток _conv). Пример - L3 v3.4 choke (ef60): 20 из 48 деталей - те же входы, что в
# v3.3 (bfd5), при том же code_sha (test_fea_mass_l3.py). Отбор - в make_jobs_fea_mass.py (--reuse-from: пины архивов,
# команда run --reuse, смета без этих деталей). run_variants и case_parts не меняются (их текст - в отпечатке mesh_code_sha)
REUSE_OPTS_SKIP = ("timeout_s", "conv_every")    # срок вызова ccx и шаг сходимости чисел детали не меняют


def part_input_fp(part, mode, opts, code):
    """отпечаток входа детали для кэша: деталь, режим, параметры счёта (без REUSE_OPTS_SKIP), код; sha256[:16]"""
    o = {k: v for k, v in (opts or {}).items() if k not in REUSE_OPTS_SKIP and v is not None}     # None = параметра нет
    s = json.dumps(dict(part=part, mode=mode, opts=o, code=code), sort_keys=True, ensure_ascii=False, default=repr)
    return hashlib.sha256(s.encode("utf-8")).hexdigest()[:16]


def _reuse_cases_path(path, d):
    """файл случаев итога слияния: рядом с этим скриптом или рядом с итогом, sha256 - как в итоге (иначе None)"""
    for cand in (os.path.join(HERE, d.get("cases") or ""), os.path.join(os.path.dirname(os.path.abspath(path)), d.get("cases") or "")):
        if d.get("cases") and os.path.isfile(cand) and _sha(cand) == d.get("cases_sha256"):
            return cand
    return None


def reuse_index(paths):
    """готовые детали итогов слияния paths: {отпечаток: dict(result, src)}; деталь - только со статусом ok, сходимость (conv) -
    только если у варианта она есть. Код записи - code_sha итога (код чисел ccx; при слиянии с вердиктами заново - тоже он).
    Возврат: (индекс, источники: файл, sha256, code_sha, файл случаев, деталей)"""
    idx, src = {}, []
    for path in paths:
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            d = json.load(fh)
        cp = _reuse_cases_path(path, d)
        rec = dict(file=os.path.relpath(os.path.abspath(path), os.path.dirname(os.path.dirname(GTU))), sha256=_sha(path),
                   code_sha=d.get("code_sha"), cases=d.get("cases"), cases_sha256=d.get("cases_sha256"), parts=0, conv=0)
        if cp is None:
            src.append(dict(rec, skipped="нет файла случаев итога с тем же sha256"))
            continue
        _, cases = load_cases(cp)
        byj = {v["j"]: v for v in d.get("variants") or []}
        for c in cases:
            v = byj.get(c["j"])
            if not v:
                continue
            got = {p["id"]: p for p in v.get("parts") or []}
            for p in case_parts(c)[0]:
                r = got.get(p["id"])
                if not r or r.get("status") != "ok":
                    continue
                tag = dict(file=rec["file"], sha256=rec["sha256"], j=c["j"], id=p["id"], code_sha=rec["code_sha"])
                fp = part_input_fp(p, "main", d.get("opts"), rec["code_sha"])
                if fp not in idx:
                    idx[fp] = dict(result=r, src=tag)
                    rec["parts"] += 1
                cv = (v.get("conv") or {}).get(p["id"])
                fc = part_input_fp(p, "conv", d.get("opts"), rec["code_sha"])
                if cv and fc not in idx:
                    idx[fc] = dict(result=cv, src=tag)
                    rec["conv"] += 1
        src.append(rec)
    return idx, src


def reuse_plan(cases, opts, idx, code=None, conv_every=None):
    """детали cases (порядок - как у run_variants: сходимость у r % conv_every == 0), готовые в индексе: деталь берётся, только
    если готовы все её режимы этого прогона. code - по умолчанию code_sha(). Возврат: {(j, id): dict(main, conv)}"""
    code = code_sha() if code is None else code
    ce = (opts.get("conv_every") or 0) if conv_every is None else conv_every
    hits = {}
    for r, c in enumerate(cases):
        need_conv = bool(ce and r % ce == 0)
        for p in case_parts(c)[0]:
            m = idx.get(part_input_fp(p, "main", opts, code))
            cv = idx.get(part_input_fp(p, "conv", opts, code)) if need_conv else None
            if m and (cv or not need_conv):
                hits[(c["j"], p["id"])] = dict(main=m, conv=cv)
    return hits


def _run_with_reuse(cases, root, opts, workers, conv_every, freq_split, conv_freq_split, hits):
    """run_variants без готовых деталей hits: на время вызова case_parts отдаёт детали без них (run_variants вызывает case_parts в
    главном процессе до пула; сам run_variants не меняется - его текст в отпечатке mesh_code_sha). Затем готовые детали - на свои
    места с полем reused (источник), сходимость - из кэша, вариант сводится заново summarize_variant. Возврат как у run_variants"""
    g = globals()
    orig, full = g["case_parts"], {}

    def without(c):
        parts, pending = orig(c)
        full[c["j"]] = (parts, pending)
        return [p for p in parts if (c["j"], p["id"]) not in hits], pending
    g["case_parts"] = without
    try:
        res, wall = run_variants(cases, root, opts, workers, conv_every, freq_split, conv_freq_split)
    finally:
        g["case_parts"] = orig
    out = []
    for c, r in zip(cases, res):
        parts, pending = full[c["j"]]
        got = {p["id"]: p for p in r["parts"]}
        conv0 = r.get("conv") or {}
        pr, conv = [], {}
        for p in parts:
            h = hits.get((c["j"], p["id"]))
            pr.append(dict(h["main"]["result"], reused=h["main"]["src"]) if h else got[p["id"]])
            if h and h.get("conv"):
                conv[p["id"]] = dict(h["conv"]["result"], reused=h["conv"]["src"])
            elif p["id"] in conv0:
                conv[p["id"]] = conv0[p["id"]]
        has_conv = r.get("conv") is not None or any(h.get("conv") for k, h in hits.items() if k[0] == c["j"])
        out.append(summarize_variant(c, pr, pending, conv if has_conv else None, r.get("t_s")))
    return out, wall


def run_shards(cases_path, shards, shard_list, out, opts, workers, tag="", freq_split=1, conv_freq_split=1, reuse=None):
    """части shard_list; reuse - итоги слияния прежних прогонов (кэш деталей с теми же входами, reuse_index): готовые детали не
    считаются, в части - поле reuse (источники и детали)"""
    doc, cases = load_cases(cases_path)
    kv = doc["source"].get("kv") or (cases[0]["kv"] if cases else "KV")
    os.makedirs(out, exist_ok=True)
    root = tempfile.mkdtemp(prefix="fea3d_", dir=os.environ.get("FEA3D_TMP") or None)
    written = []
    try:
        mine = [(k, [c for r, c in enumerate(cases) if r % shards == k]) for k in shard_list]
        flat = [c for _, cs in mine for c in cs]
        hits, rsrc = {}, None
        if reuse:
            idx, rsrc = reuse_index(reuse)
            hits = reuse_plan(flat, opts, idx)
        if hits:
            res, wall = _run_with_reuse(flat, root, opts, workers, opts.get("conv_every") or 0, freq_split, conv_freq_split, hits)
        else:
            res, wall = run_variants(flat, root, opts, workers, opts.get("conv_every") or 0, freq_split, conv_freq_split)
        by_j = {r["j"]: r for r in res}
        for k, cs in mine:
            rows = [by_j[c["j"]] for c in cs]
            mj = {c["j"] for c in cs}
            meta = dict(level=LEVEL_TAG, kv=kv, n=len(cases), shards=shards, shard=k, cases_sha256=_sha(cases_path),
                        cases_file=os.path.basename(cases_path), code_sha=code_sha(), mesh_code_sha=mesh_code_sha(), opts=opts,
                        ccx=C.ccx_version(),
                        j=[c["j"] for c in cs], workers=workers, wall_s=wall, host_nproc=os.cpu_count(),
                        **({"freq_split": freq_split, "conv_freq_split": conv_freq_split} if freq_split > 1 or conv_freq_split > 1 else {}),
                        **({"reuse": dict(sources=[{x: s[x] for x in ("file", "sha256")} for s in rsrc],
                                          parts=[f"j{j}:{pid}" for (j, pid) in sorted(hits) if j in mj])} if reuse else {}))
            p = os.path.join(out, part_name(kv, len(cases), k, shards, tag))
            with gzip.open(p, "wt", encoding="utf-8") as fh:
                json.dump(dict(meta, results=rows), fh, ensure_ascii=False)
            written.append(p)
    finally:
        shutil.rmtree(root, ignore_errors=True)
    return written


class MergeError(Exception):
    pass


def _content_hash(rows):
    def strip(o):
        if isinstance(o, dict):
            return {k: strip(v) for k, v in o.items() if k not in ("t_s", "t_total_s", "t_geometry_s", "t_mesh_s", "seconds", "cpu_s",
                                                                   "cpu_ccx_s", "ccx_static", "ccx_freq", "trace")}
        if isinstance(o, list):
            return [strip(v) for v in o]
        return o
    return hashlib.sha256(json.dumps(strip(rows), ensure_ascii=False, sort_keys=True).encode()).hexdigest()


def merge(cases_path, dirs, tag=""):
    """слияние частей: у всех частей тот же файл случаев (sha256), код, параметры; у части k ровно варианты r % S == k;
    ни один вариант не потерян и не задвоен (повтор части - то же содержание без времени счёта). Нарушение - MergeError"""
    doc, cases = load_cases(cases_path)
    n = len(cases)
    sha = _sha(cases_path)
    files = sorted({p for d in dirs for p in glob.glob(os.path.join(d, "**", f"{PART_PREFIX}{tag}_*_n{n}_s*of*.json.gz"), recursive=True)})
    checks = dict(files=len(files), missing=[], duplicate_same=[], duplicate_conflict=[], meta_mismatch=[], index_errors=[], unreadable=[])
    by, ref = {}, None
    for p in files:
        try:
            with gzip.open(p, "rt", encoding="utf-8") as fh:
                d = json.load(fh)
        except (OSError, EOFError, ValueError) as e:
            checks["unreadable"].append(dict(file=os.path.basename(p), error=type(e).__name__))
            continue
        meta = {k: d.get(k) for k in ("level", "n", "shards", "cases_sha256", "code_sha", "opts", "mesh_code_sha")}
        if d.get("reuse"):                  # кэш деталей (run --reuse): у всех частей прогона - те же источники
            meta["reuse_sources"] = d["reuse"].get("sources")
        if ref is None:
            ref = meta
        bad = {k: [meta[k], ref[k]] for k in meta if meta[k] != ref[k]}
        if meta["cases_sha256"] != sha:
            bad["cases_sha256"] = [meta["cases_sha256"], sha]
        if bad:
            checks["meta_mismatch"].append(dict(file=os.path.basename(p), diff=bad))
            continue
        k, S = d["shard"], d["shards"]
        exp = [c["j"] for r, c in enumerate(cases) if r % S == k]
        got = [x["j"] for x in d["results"]]
        if got != exp or d.get("j") != exp:
            checks["index_errors"].append(dict(file=os.path.basename(p), shard=k, lost=sorted(set(exp) - set(got))[:20],
                                               foreign=sorted(set(got) - set(exp))[:20]))
            continue
        h = _content_hash(d["results"])
        if k in by:
            (checks["duplicate_same"] if by[k]["hash"] == h else checks["duplicate_conflict"]).append(dict(shard=k, file=os.path.basename(p)))
            continue
        by[k] = dict(rows=d["results"], hash=h, wall_s=d.get("wall_s"), workers=d.get("workers"), ccx=d.get("ccx"))
    S = ref["shards"] if ref else None
    if S is not None:
        checks["missing"] = [k for k in range(S) if k not in by]
    errs = {x: checks[x] for x in ("missing", "duplicate_conflict", "meta_mismatch", "index_errors", "unreadable") if checks[x]}
    if errs or ref is None:
        raise MergeError(json.dumps(errs or {"files": "частей не найдено"}, ensure_ascii=False))
    rows = {x["j"]: x for v in by.values() for x in v["rows"]}
    if sorted(rows) != sorted(c["j"] for c in cases) or len(rows) != n:
        raise MergeError("после слияния набор вариантов не равен файлу случаев")
    ordered = [rows[c["j"]] for c in cases]
    for c, rr in zip(cases, ordered):
        if rr["idx"] != c["idx"]:
            raise MergeError(f"j {c['j']}: idx {rr['idx']} не совпадает со случаем {c['idx']}")
    checks.update(indices_ok=True, n=n, shards=S)
    return ordered, ref, checks, by


def summary(rows):
    from collections import Counter
    vc = Counter(r["verdict"] for r in rows)
    reasons = Counter()
    for r in rows:
        for x in r["reasons_hard"]:
            reasons[re.sub(r"[\d.,]+", "#", x.split(": ", 1)[1] if ": " in x else x)[:80]] += 1
    by_arch = {}
    for r in rows:
        a = by_arch.setdefault(r.get("arch") or "?", Counter())
        a[r["verdict"]] += 1
    own = [p for r in rows for p in r["parts"] if not p.get("reused")]     # готовые из кэша (reused) этим прогоном не считались
    parts_t = [p.get("t_total_s") or 0 for p in own]
    cpu = [p.get("cpu_ccx_s") or 0 for p in own]
    n_reused = sum(1 for r in rows for p in r["parts"] if p.get("reused"))
    conv = [v for r in rows if r.get("conv") for v in r["conv"].values()]
    conv_s = {}
    for key in ("burst_margin", "hoop_mean", "vm_hub_avg", "vm_blade_avg", "vm_blade_node", "freq_first3_max_abs"):
        # частоты - только сверка при одной доле частоты вращения (freq_rpm_frac); прежние записи сравнивали 120 % и 100 %
        vals = [abs(c[key]) for c in conv if key in c and (key != "freq_first3_max_abs" or "freq_rpm_frac" in c)]
        if vals:
            conv_s[key] = dict(n=len(vals), p50=float(np.median(vals)), max=float(max(vals)))
    old = [abs(c["freq_first3_max_abs"]) for c in conv if "freq_first3_max_abs" in c and "freq_rpm_frac" not in c]
    if old:
        conv_s["freq_first3_max_abs_legacy"] = dict(n=len(old), p50=float(np.median(old)), max=float(max(old)),
                                                    note="прежнее правило: последняя строка основной сетки (120 %) против 100 % сетки fine")
    return dict(n=len(rows), verdicts=dict(vc), hard_reasons=dict(reasons.most_common(30)), by_arch={a: dict(v) for a, v in by_arch.items()},
                part_time_s=dict(n=len(parts_t), mean=float(np.mean(parts_t)) if parts_t else None, max=float(max(parts_t)) if parts_t else None),
                ccx_cpu_s=dict(mean=float(np.mean(cpu)) if cpu else None, total=float(sum(cpu))), mesh_convergence=conv_s,
                **({"reused_parts": n_reused} if n_reused else {}))


def _verdict_blocks(rows):
    """блоки variants (по j, idx - для сверки) и results (формат funnel_l1_fea_results.json: ключ «j<номер>:<деталь>»,
    burst_margin_120 - его читает merge_l1.apply_fea_results; запас при 120 % - post3d.burst_margin_120, основание - рядом)"""
    res = []
    for r in rows:
        for p in r["parts"]:
            m120, basis = Q.burst_margin_120(p.get("burst"))
            res.append(dict(key=f"j{r['j']}:{p['id']}", result=dict(burst_margin_120=m120, burst_margin_120_basis=basis,
                                                                  verdict=p.get("verdict"), status=p.get("status"))))
    variants = [dict(j=r["j"], idx=r["idx"], verdict=r["verdict"], reasons_hard=r["reasons_hard"], reasons_soft=r["reasons_soft"],
                     errors=r["errors"], summary=r["summary"]) for r in rows]
    return variants, res


def verdicts_doc(rows, cases_path, ref, rv=None):
    """вердикты для возврата к записям уровня 1 (_verdict_blocks); rv - блок вердиктов заново (_merge_reverdict)"""
    variants, res = _verdict_blocks(rows)
    return dict(title="массовая 3D-прочность: вердикты вариантов уровня 1", date=DATE, cases=os.path.basename(cases_path),
                cases_sha256=_sha(cases_path), code_sha=ref.get("code_sha"), **(rv or {}), criteria=Q.CRIT, criteria_basis=Q.CRIT_BASIS,
                variants=variants, results=res)


def _merge_reverdict(rows, ref):
    """части посчитаны другим кодом (code_sha частей не равен текущему code_sha()): вердикты деталей и вариантов и сводки - заново
    текущим кодом (reverdict по сохранённым числам ccx), иначе выгрузка уровня 1 (запас при 120 % - текущим post3d) и вердикты
    частей разошлись бы. Возврат: (строки, блок итога: code_sha_results, code_sha_now, reverdict, вердикты до, смены changed - как
    у write_reverdict). Части текущим кодом - (строки как есть, None): итог слияния как прежде"""
    now = code_sha()
    if ref.get("code_sha") == now:
        return rows, None
    from collections import Counter
    new, ch = reverdict(rows, {r["j"]: ref.get("code_sha") for r in rows})
    return new, dict(code_sha_results=ref.get("code_sha"), code_sha_now=now, reverdict=True,
                     verdicts_was=dict(Counter(r.get("verdict") for r in rows)), changed=ch,
                     reverdict_note="части посчитаны другим кодом: вердикты деталей и вариантов, сводки и выгрузка уровня 1 - текущим "
                                    "post3d.verdict и summarize_variant по сохранённым числам ccx; code_sha - код расчёта этих чисел")


def write_merge(cases_path, dirs, out_dir, sfx="", tag=""):
    rows, ref, checks, by = merge(cases_path, dirs, tag)
    rows, rv = _merge_reverdict(rows, ref)
    rv = rv or {}
    os.makedirs(out_dir, exist_ok=True)
    doc, cases = load_cases(cases_path)
    s = summary(rows)
    full = dict(title="массовая 3D-прочность вариантов уровня 1 (CalculiX, секторы с циклической симметрией)", date=DATE,
                method=__doc__.split("\n")[0], software=dict(ccx=next((v["ccx"] for v in by.values() if v.get("ccx")), None),
                                                            python=sys.version.split()[0], numpy=np.__version__),
                cases=os.path.basename(cases_path), cases_sha256=_sha(cases_path), source=doc.get("source"), code_sha=ref["code_sha"],
                **({"mesh_code_sha": ref["mesh_code_sha"]} if ref.get("mesh_code_sha") else {}), **rv,
                **({"reuse_sources": ref["reuse_sources"]} if ref.get("reuse_sources") else {}),
                opts=ref["opts"], merge_checks=checks, criteria=Q.CRIT, criteria_basis=Q.CRIT_BASIS, geometry_assumptions=G.A,
                parts_rules=dict(low_eo=P.LOW_EO, op_range=P.OP_RANGE, op_basis=P.OP_BASIS, diffuser_z=P.DIFF_Z_RANGE),
                summary=s, variants=rows,
                note="всё - оценка: геометрия колёс и дисков по записям уровня 1 (одномерные модели), поле температур по радиусу, "
                     "свойства материалов - materials.json и оценки materials3d.py; запас по разрушению k = 1 - верхняя оценка")
    p1 = os.path.join(out_dir, f"fea3d_results{sfx}.json.gz")
    with gzip.open(p1, "wt", encoding="utf-8") as fh:
        json.dump(full, fh, ensure_ascii=False)
    p2 = os.path.join(out_dir, f"fea3d_verdicts{sfx}.json")
    with open(p2, "w", encoding="utf-8") as fh:
        json.dump(verdicts_doc(rows, cases_path, ref, rv), fh, ensure_ascii=False, indent=1)
    p3 = os.path.join(out_dir, f"fea3d_summary{sfx}.json")
    with open(p3, "w", encoding="utf-8") as fh:
        json.dump(dict(cases=os.path.basename(cases_path), merge_checks=checks, **rv, summary=s, criteria=Q.CRIT), fh, ensure_ascii=False,
                  indent=1)
    return p1, p2, p3, s


# =========================================================================== вердикты заново по сохранённым результатам (без ccx)
def _load_results(inp, cases_path=None, tag=""):
    """строки вариантов с результатами деталей и code_sha расчёта по j. С cases_path папки частей сливаются merge (полнота, тот же
    файл случаев, код и параметры); без него - итог слияния fea3d_results*.json.gz, файлы и папки частей как есть: полнота не
    проверяется, у j - первое вхождение, повтор с другим содержанием - в duplicate_conflict"""
    if cases_path:
        rows, ref, checks, _ = merge(cases_path, inp, tag)
        return rows, {r["j"]: ref.get("code_sha") for r in rows}, dict(mode="merge", cases=os.path.basename(cases_path),
                                                                      cases_sha256=_sha(cases_path), merge_checks=checks)
    files = []
    for p in inp:
        files += (sorted(glob.glob(os.path.join(p, "**", f"{PART_PREFIX}{tag}_*_s*of*.json.gz"), recursive=True))
                  if os.path.isdir(p) else [p])
    if not files:
        raise ValueError(f"{inp}: файлов частей и итогов слияния не найдено")
    rows, sha_by_j, hashes, conflicts = [], {}, {}, []
    for f in files:
        with (gzip.open(f, "rt", encoding="utf-8") if f.endswith(".gz") else open(f, encoding="utf-8")) as fh:
            d = json.load(fh)
        for r in (d["variants"] if "variants" in d else d.get("results") or []):
            if "parts" not in r:
                raise ValueError(f"{os.path.basename(f)}: j {r.get('j')} без результатов деталей (вход - итог слияния или части)")
            h = _content_hash([r])
            if r["j"] in hashes:
                if hashes[r["j"]] != h:
                    conflicts.append(dict(j=r["j"], file=os.path.basename(f)))
                continue
            hashes[r["j"]], sha_by_j[r["j"]] = h, d.get("code_sha")
            rows.append(r)
    return rows, sha_by_j, dict(mode="files", files=[os.path.basename(f) for f in files], completeness="не проверялась (без --cases)",
                                duplicate_conflict=conflicts)


def reverdict(rows, sha_by_j=None):
    """вердикты деталей заново текущим post3d.verdict по сохранённым результатам (числа ccx те же, ccx не нужен), вариант -
    summarize_variant; деталь с ошибкой - как была. Возврат: (новые строки, изменения: детали и варианты со сменой вердикта,
    число деталей с новыми причинами при том же вердикте)"""
    sha_by_j = sha_by_j or {}
    out, parts_ch, var_ch, n_reasons = [], [], [], 0
    for r in rows:
        parts = []
        for p in r["parts"]:
            q = dict(p)
            if p.get("status") == "ok":
                v, hard, soft = Q.verdict(p)
                q.update(verdict=v, reasons_hard=hard, reasons_soft=soft)
                if v != p.get("verdict"):
                    b = p.get("burst") or {}
                    parts_ch.append(dict(j=r["j"], key=r.get("key"), part=p["id"], code_sha_results=sha_by_j.get(r["j"]),
                                         verdict_was=p.get("verdict"), verdict_now=v, margin_120=b.get("margin_120"),
                                         margin_120_direct=b.get("margin_120_direct"), burst_basis=Q.burst_margin_120(b)[1],
                                         reasons_hard_was=p.get("reasons_hard"), reasons_hard_now=hard))
                elif (hard, soft) != (p.get("reasons_hard"), p.get("reasons_soft")):
                    n_reasons += 1
            parts.append(q)
        c = dict(j=r["j"], idx=r["idx"], kv=r.get("kv"), arch=r.get("arch"), niche=r.get("niche"), score=r.get("score_l1"),
                 feasible=r.get("feasible_l1"), **({"key": r["key"]} if r.get("key") else {}))
        nr = summarize_variant(c, parts, r.get("pending"), r.get("conv"), r.get("t_s"))
        if nr["verdict"] != r.get("verdict"):
            var_ch.append(dict(j=r["j"], key=r.get("key"), code_sha_results=sha_by_j.get(r["j"]), verdict_was=r.get("verdict"),
                               verdict_now=nr["verdict"]))
        out.append(nr)
    return out, dict(parts=parts_ch, variants=var_ch, parts_reasons_only=n_reasons)


def write_reverdict(inp, out, cases_path=None, tag=""):
    """reverdict по итогу слияния или частям -> файл: code_sha расчёта и текущий, изменения, вердикты в формате fea3d_verdicts"""
    from collections import Counter
    rows, sha_by_j, src = _load_results(inp, cases_path, tag)
    new, ch = reverdict(rows, sha_by_j)
    variants, res = _verdict_blocks(new)
    doc = dict(title="массовая 3D-прочность: вердикты заново по сохранённым результатам (без ccx)", date=DATE, input=src,
               code_sha_results=sorted({s for s in sha_by_j.values() if s}), code_sha_now=code_sha(), criteria=Q.CRIT,
               criteria_basis=Q.CRIT_BASIS, n_variants=len(new), n_parts=sum(len(r["parts"]) for r in new),
               verdicts_was=dict(Counter(r.get("verdict") for r in rows)), verdicts_now=dict(Counter(r["verdict"] for r in new)),
               changed=ch, variants=variants, results=res,
               note="вердикты деталей - текущий post3d.verdict по сохранённым результатам (числа ccx - расчёта code_sha_results); "
                    "variants и results - в формате fea3d_verdicts (select --verdicts, merge_l1.apply_fea_results)")
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    return doc


# =========================================================================== возврат к уровню 1 и отбор 50
def apply_verdicts(recs, path, reject=("отказ",)):
    """вердикты 3D до отбора 50: вариант с вердиктом из reject становится недопустимым на уровне 1 с причиной fea3d_<вид> и
    расшифровкой; «ошибка» и «условно» - не отсеиваются (пометка в reject_detail). Возврат: результаты по j и число отсеянных"""
    doc = json.load(open(path, encoding="utf-8"))
    by = {int(v["j"]): v for v in doc["variants"]}
    n_bad = 0
    for r in recs:
        v = by.get(int(r["j"]))
        if not v:
            continue
        if v.get("idx") is not None and int(v["idx"]) != int(r["idx"]):
            raise MergeError(f"j {r['j']}: idx уровня 1 {r['idx']} не совпадает с вердиктом 3D {v['idx']}")
        if v["verdict"] in reject and r.get("feasible"):
            r["feasible"] = 0
            kinds = sorted({_reason_kind(x) for x in v["reasons_hard"]})
            r["reject"] = "|".join(x for x in ((r.get("reject") or ""), *[f"fea3d_{k}" for k in kinds]) if x)
            r["reject_detail"] = "; ".join(x for x in ((r.get("reject_detail") or ""), "CalculiX 3D: " + "; ".join(v["reasons_hard"][:4])) if x)
            n_bad += 1
        elif v["verdict"] in ("условно", "ошибка"):
            r["reject_detail"] = "; ".join(x for x in ((r.get("reject_detail") or ""), f"CalculiX 3D {v['verdict']}: " +
                                                       "; ".join((v["reasons_soft"] or v["errors"])[:3])) if x)
    return {int(v["j"]): dict(verdict=v["verdict"], summary=v["summary"]) for v in doc["variants"]}, n_bad


def _reason_kind(x):
    for key, k in (("разрушающей", "burst"), ("σ/σ0,2", "yield"), ("ползуч", "creep"), ("резонанс", "resonance"), ("керамик", "weibull"),
                   ("корень пера при 120", "blade")):
        if key in x:
            return k
    return "other"


def select(l1_dirs, kv, M_, shards, verdicts, out_dir, sfx="", workers=1, no_scale=True):
    """отбор 50 разных уровня 1 с вердиктами 3D: merge_l1.run_merge, в котором отсев по CalculiX (apply_fea_results) заменён
    на apply_verdicts (код воронки не меняется - подмена функции на время вызова)"""
    if FUNNEL not in sys.path:
        sys.path.insert(0, FUNNEL)
    import merge_l1 as ML1                       # noqa: E402
    found = ML1.find_parts(l1_dirs, kv, M_, shards)
    orig = ML1.apply_fea_results
    ML1.apply_fea_results = lambda recs, path, burst_min=None: apply_verdicts(recs, path)
    try:
        r = ML1.run_merge(found, kv, M_, shards, out_dir, sfx, () if no_scale else ("KV-1", "KV-6"), None, None, workers, 0,
                          fea_results=verdicts)
    finally:
        ML1.apply_fea_results = orig
    return r


# =========================================================================== миниатюра
def probe(out_dir=None, workers=None, level="coarse", n=2):
    """локальная миниатюра: n вариантов funnel_l1_top50.json, части 2, слияние, вердикты"""
    out_dir = out_dir or os.path.join(HERE, "probe")
    os.makedirs(out_dir, exist_ok=True)
    sel, src = prepare_from_top50(os.path.join(FUNNEL, "funnel_l1_top50.json"))
    sel = sel[:n]
    cases = write_cases(sel, src, os.path.join(out_dir, "fea3d_cases_probe.json"))
    opts = dict(DEFAULTS, level=level)
    work = tempfile.mkdtemp(prefix="fea3d_probe_")
    t0 = time.time()
    try:
        run_shards(cases, 2, [0, 1], work, opts, workers or min(4, os.cpu_count() or 1))
        p1, p2, p3, s = write_merge(cases, [work], out_dir, "_probe")
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return dict(files=[p1, p2, p3], summary=s, wall_s=round(time.time() - t0, 1))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("prepare")
    a.add_argument("--l1-in", nargs="*")
    a.add_argument("--top50")
    a.add_argument("--l3-select", default=None, help="отбор уровня 3 итога L2 (make_jobs_l23.L3V3_SELECT: v33, v32)")
    a.add_argument("--keys", default=None, help="с --l3-select: только эти варианты через запятую (проба)")
    a.add_argument("--l2-cases", default=None, help="с --l3-select: файл заданий с колёсами (по умолчанию make_jobs_l23.L3V3 cases)")
    a.add_argument("--kv", default="KV-3")
    a.add_argument("--m", type=int)
    a.add_argument("--shards", type=int)
    a.add_argument("--tag", default="")
    a.add_argument("--all-with-details", action="store_true", help="не только допустимые уровня 1")
    a.add_argument("--score-min", type=float, default=None)
    a.add_argument("--out", required=True)
    b = sub.add_parser("run")
    b.add_argument("--cases", required=True)
    b.add_argument("--shards", type=int, required=True)
    b.add_argument("--shard", required=True, help="номера частей через запятую или all")
    b.add_argument("--workers", type=int, default=int(os.environ.get("NPROC", "1") or 1))
    b.add_argument("--level", default=DEFAULTS["level"], choices=list(G.A["levels"]))
    b.add_argument("--conv-every", type=int, default=0, help="каждый K-й вариант - ещё сетка conv-level (сходимость)")
    b.add_argument("--freq-fracs", default=None, help="доли частоты вращения для частот, через запятую; none - без частот "
                                                       "(только статика, и у сетки сходимости)")
    b.add_argument("--timeout", type=int, default=DEFAULTS["timeout_s"])
    b.add_argument("--freq-split", type=int, default=1, help="отрезков частот детали одновременно (ccx на отрезок); 1 - как прежде")
    b.add_argument("--conv-freq-split", type=int, default=1, help="то же для сетки сходимости (память ccx на fine больше)")
    b.add_argument("--conv-nd-max", type=int, default=None, help="сетка сходимости: частоты только ND 0..N (по умолчанию все)")
    b.add_argument("--tag", default="")
    b.add_argument("--reuse", nargs="+", default=None,
                   help="итоги слияния прежних прогонов (fea3d_results*.json.gz): детали с тем же входом, кодом и opts не считаются")
    b.add_argument("--out", default=os.environ.get("GTU_OUT", "."))
    c = sub.add_parser("merge")
    c.add_argument("--cases", required=True)
    c.add_argument("--in", dest="inp", nargs="+", required=True)
    c.add_argument("--out-dir", required=True)
    c.add_argument("--suffix", default="")
    c.add_argument("--tag", default="")
    rv = sub.add_parser("reverdict", help="вердикты заново текущим post3d по сохранённым результатам (без ccx)")
    rv.add_argument("--in", dest="inp", nargs="+", required=True, help="итог слияния fea3d_results*.json.gz, файлы или папки частей")
    rv.add_argument("--cases", default=None, help="файл случаев: части сливаются merge с контролем полноты")
    rv.add_argument("--tag", default="")
    rv.add_argument("--out", required=True)
    d = sub.add_parser("select")
    d.add_argument("--l1-in", nargs="+", required=True)
    d.add_argument("--kv", default="KV-3")
    d.add_argument("--m", type=int, required=True)
    d.add_argument("--shards", type=int, required=True)
    d.add_argument("--verdicts", required=True)
    d.add_argument("--out-dir", required=True)
    d.add_argument("--suffix", default="")
    d.add_argument("--scale", action="store_true")
    f = sub.add_parser("census")
    f.add_argument("--cases", required=True)
    f.add_argument("--level", default=DEFAULTS["level"], choices=list(G.A["levels"]))
    f.add_argument("--workers", type=int, default=1)
    f.add_argument("--out", required=True)
    e = sub.add_parser("probe")
    e.add_argument("--out-dir", default=None)
    e.add_argument("--workers", type=int, default=None)
    e.add_argument("--level", default="coarse")
    e.add_argument("--n", type=int, default=2)
    x = ap.parse_args(argv)
    if x.cmd == "prepare":
        if x.l3_select:
            sel, src = prepare_from_l3(x.l3_select, [k for k in (x.keys or "").split(",") if k] or None, x.l2_cases)
        elif x.top50:
            sel, src = prepare_from_top50(x.top50)
        else:
            sel, src = prepare_from_l1(x.l1_in, x.kv, x.m, x.shards, x.tag, not x.all_with_details, x.score_min)
        print(write_cases(sel, src, x.out), len(sel))
    elif x.cmd == "run":
        doc, cases = load_cases(x.cases)
        shard_list = list(range(x.shards)) if x.shard == "all" else [int(s) for s in x.shard.split(",") if s != ""]
        opts = dict(DEFAULTS, level=x.level, conv_every=x.conv_every, timeout_s=x.timeout)
        if x.conv_nd_max is not None:          # параметр счёта (в opts, сверяется слиянием); без флага opts - прежние
            opts["conv_nd_max"] = int(x.conv_nd_max)
        if x.freq_fracs:
            opts["freq_fracs"] = ([] if x.freq_fracs.strip().lower() == "none" else [float(s) for s in x.freq_fracs.split(",")])
        for p in run_shards(x.cases, x.shards, shard_list, x.out, opts, x.workers, x.tag, max(1, x.freq_split),
                            max(1, x.conv_freq_split), x.reuse):
            print(p)
    elif x.cmd == "merge":
        try:
            p1, p2, p3, s = write_merge(x.cases, x.inp, x.out_dir, x.suffix, x.tag)
        except MergeError as e:
            print("слияние отклонено:", e, file=sys.stderr)
            return 2
        print(p1, p2, p3)
        print(json.dumps(s["verdicts"], ensure_ascii=False))
        v = json.load(open(p2, encoding="utf-8"))
        if v.get("reverdict"):
            ch = v["changed"]
            print(f"части - код {v['code_sha_results']}, текущий {v['code_sha_now']}: вердикты заново текущим кодом; было "
                  f"{json.dumps(v['verdicts_was'], ensure_ascii=False)}, деталей со сменой {len(ch['parts'])}, вариантов {len(ch['variants'])}")
            for x in ch["parts"]:
                print(f"  j{x['j']} {x['part']}: {x['verdict_was']} -> {x['verdict_now']} (запас 120 %: пересчёт {x['margin_120']}, "
                      f"шаг {x['margin_120_direct']})")
    elif x.cmd == "reverdict":
        try:
            r = write_reverdict(x.inp, x.out, x.cases, x.tag)
        except (MergeError, ValueError) as e:
            print("вердикты заново - отказ:", e, file=sys.stderr)
            return 2
        print(x.out, "код расчёта", r["code_sha_results"], "текущий", r["code_sha_now"])
        print(json.dumps(dict(was=r["verdicts_was"], now=r["verdicts_now"], parts_changed=len(r["changed"]["parts"]),
                              variants_changed=r["changed"]["variants"]), ensure_ascii=False))
        for p in r["changed"]["parts"]:
            print(f"  j{p['j']} {p['part']}: {p['verdict_was']} -> {p['verdict_now']} (запас 120 %: пересчёт {p['margin_120']}, "
                  f"шаг {p['margin_120_direct']})")
    elif x.cmd == "select":
        r = select(x.l1_in, x.kv, x.m, x.shards, x.verdicts, x.out_dir, x.suffix, no_scale=not x.scale)
        print(json.dumps(r["res"]["selection"]["n"] if isinstance(r, dict) and "res" in r else "готово", ensure_ascii=False))
    elif x.cmd == "census":
        r = census(x.cases, x.level, x.workers)
        with open(x.out, "w", encoding="utf-8") as fh:
            json.dump(r, fh, ensure_ascii=False, indent=1)
        print(x.out, r["n_parts"], "ошибок", r["n_errors"])
        return 1 if r["n_errors"] else 0
    elif x.cmd == "probe":
        r = probe(x.out_dir, x.workers, x.level, x.n)
        print(json.dumps(r, ensure_ascii=False, indent=1)[:4000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
