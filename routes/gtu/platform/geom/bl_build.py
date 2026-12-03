#!/usr/bin/env python3
"""Сетка канала с пристенным призматическим слоем: тетраэдры impeller.py (в памяти, без промежуточного файла)
+ bl_inflate.inflate + проверка + запись SU2 и JSON для run_case.py.

Случаи: core130 (impeller.case_inputs) и kv3_stage1 (frame3_point_results.json → stage1, двусторонний вход:
канал одной стороны на половину расхода — как frame3_geom.py). Можно взять готовую тетраэдрическую сетку (--base).

  python bl_build.py --case kv3_stage1 --level coarse --out <папка> [--walls blade,hub[,shroud]] [--gap 0]
  python bl_build.py --case core130 --level medium --base <passage.su2> --base-json <impeller.json> --write none

--write su2 (по умолчанию) | gz | none: большие сетки (medium) можно проверить, не записывая (диск).
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bl_inflate as BL  # noqa: E402
import impeller as I  # noqa: E402

FRAME3 = os.path.abspath(os.path.join(HERE, "..", "..", "frame3"))


def case_build_args(case):
    if case == "core130":
        return "core130", {}
    if case == "kv3_stage1":
        sys.path.insert(0, FRAME3)
        import frame3_geom as F  # noqa: E402
        pt = json.load(open(os.path.join(FRAME3, "frame3_point_results.json"), encoding="utf-8"))
        kw = F.stage_kwargs(pt["stage1"])
        kw["source"] = "frame3_point_results.json → stage1"
        return "custom", kw
    raise ValueError(case)


def build_base_in_memory(case, level, out_dir, threads=4, **over):
    """impeller.build без записи .su2: сетка забирается из Gmsh перед записью (после выравнивания периодичности)"""
    import gmsh
    name, kw = case_build_args(case)
    kw.update({k: v for k, v in over.items() if v is not None})
    cap = {}
    real_write = gmsh.write

    def write(path):
        if path.endswith(".su2"):
            tags, xyz, _ = gmsh.model.mesh.getNodes()
            X = np.asarray(xyz).reshape(-1, 3)
            types, _, enodes = gmsh.model.mesh.getElements(3)
            if list(types) != [4]:
                raise RuntimeError(f"ожидались только тетраэдры, типы {list(types)}")
            T = np.asarray(enodes[0], np.int64).reshape(-1, 4)
            used = np.unique(T)
            pos = np.full(int(max(tags.max(), used.max())) + 1, -1, np.int64)
            pos[np.asarray(tags, np.int64)] = np.arange(len(tags))
            keep = pos[used]
            new = np.full(len(tags), -1, np.int64)
            new[keep] = np.arange(len(keep))
            mk = {}
            for dim, pg in gmsh.model.getPhysicalGroups(2):
                nm = gmsh.model.getPhysicalName(dim, pg)
                tris = []
                for ent in gmsh.model.getEntitiesForPhysicalGroup(dim, pg):
                    et, _, en = gmsh.model.mesh.getElements(2, ent)
                    for t, nn in zip(et, en):
                        if t != 2:
                            raise RuntimeError(f"на грани {ent} элементы типа {t}")
                        tris.append(np.asarray(nn, np.int64).reshape(-1, 3))
                mk[nm] = new[pos[np.vstack(tris)]]
            cap.update(X=X[keep], T=new[pos[T]], markers=mk, order=[gmsh.model.getPhysicalName(2, pg)
                                                                    for _, pg in gmsh.model.getPhysicalGroups(2)])
            return None
        return real_write(path)

    gmsh.write = write
    try:
        res = I.build(name, level, out_dir=out_dir, step=False, mesh=True, threads=threads, **kw)
    finally:
        gmsh.write = real_write
    return res, cap


def zone_stats(X, tris, r, d1, walls):
    """толщина слоя лопатки по удалённости от покрышки (зона зазора и её сгущения - отдельно) и доля зазора,
    занятая стопкой у вершины лопатки"""
    from scipy.spatial import cKDTree
    H = r["info"]["thickness_nominal_m"]
    c = r["c"]
    bn = np.unique(tris["blade"])
    sh = np.unique(tris["shroud"])
    dist, _ = cKDTree(X[sh]).query(X[bn])
    gap = d1["gap"]
    out = dict(gap_m=gap, bands={})
    for name, lo, hi in (("<=1.5 зазора", 0.0, 1.5 * gap), ("1.5 зазора-5 мм", 1.5 * gap, 5e-3),
                         ("5-15 мм", 5e-3, 15e-3), (">15 мм", 15e-3, np.inf)):
        sel = (dist > lo) & (dist <= hi) if lo > 0 else dist <= hi
        if sel.any():
            cc = c[bn[sel]] * H
            out["bands"][name] = dict(nodes=int(sel.sum()), thickness_m={q: float(np.percentile(cc, q)) for q in (5, 50, 95)})
    tip = bn[(dist > 0.5 * gap) & (dist <= 1.2 * gap)] if gap > 0 else np.zeros(0, np.int64)
    if len(tip):
        top = len(X) + (r["info"]["layers"] - 1) * r["info"]["wall_nodes"] + np.searchsorted(r["wall_nodes"], tip)
        D = r["X"][top] - X[tip]  # верх стопки узла вершины лопатки
        st = np.linalg.norm(D, axis=1)
        out["tip_stack_share_of_gap"] = {q: float(np.percentile(st / gap, q)) for q in (5, 50, 95)}
        out["cells_across_gap"] = (f"{r['info']['layers']} призм у вершины лопатки + тетраэдры исходной сетки"
                                   + (" + слой покрышки" if "shroud" in walls else ""))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--case", required=True, choices=["core130", "kv3_stage1"])
    ap.add_argument("--level", default="coarse", choices=["coarse", "medium", "fine"])
    ap.add_argument("--out", required=True, help="папка: passage_<имя>_<уровень>.su2 и impeller_<имя>_<уровень>.json")
    ap.add_argument("--base", default=None, help="готовая тетраэдрическая сетка .su2 (вместо построения)")
    ap.add_argument("--base-json", default=None, help="её JSON (impeller_<case>_<level>.json)")
    ap.add_argument("--gap", type=float, default=None, help="радиальный зазор, м (0 - лопатка касается покрышки)")
    ap.add_argument("--walls", default="blade,hub")
    ap.add_argument("--h1", type=float, default=None)
    ap.add_argument("--growth", type=float, default=None)
    ap.add_argument("--layers", type=int, default=None)
    ap.add_argument("--hops", type=int, default=4)
    ap.add_argument("--cap-mult", type=float, default=1.0, help="ослабление мягкого предела толщины (1 - как было)")
    ap.add_argument("--write", default="su2", choices=["su2", "gz", "none"])
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()
    name = "core130" if a.case == "core130" else "custom"
    rep = dict(case=a.case, level=a.level, walls=a.walls.split(","), gap_override=a.gap, cap_mult=a.cap_mult)
    if a.base:
        m = BL.read_su2(a.base)
        mj = json.load(open(a.base_json, encoding="utf-8"))
        X, T = m["X"], m["elems"][10]
        tris = {k: v[5] for k, v in m["markers"].items()}
        order = m["marker_order"]
        rep["base"] = dict(source="file", su2=a.base, json=a.base_json)
    else:
        res, cap = build_base_in_memory(a.case, a.level, a.out, a.threads, gap=a.gap)
        mj = json.load(open(res["files"]["json"], encoding="utf-8"))
        X, T, tris, order = cap["X"], cap["T"], cap["markers"], cap["order"]
        rep["base"] = dict(source="impeller.build в памяти", json=res["files"]["json"], quality=res["mesh"]["quality"],
                           periodic_snap=res["mesh"]["periodic_snap"], t_s=res["t_total_s"])
    jout = os.path.join(a.out, f"impeller_{name}_{a.level}.json")
    if not os.path.exists(jout):
        json.dump(mj, open(jout, "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
    rep["base"].update(nodes=int(len(X)), tets=int(len(T)), markers={k: int(len(v)) for k, v in tris.items()})
    print(f"[{a.case} {a.level}] основа: узлов {len(X)}, тетраэдров {len(T)}, {time.time() - t0:.0f} с", flush=True)
    p = dict(BL.LEVEL_BL[a.level])
    for k in ("h1", "growth", "layers"):
        if getattr(a, k) is not None:
            p[k] = getattr(a, k)
    angle = mj["su2"]["periodic"]["angle_deg"]
    walls = a.walls.split(",")
    r = BL.inflate(X, T, tris, walls, p["h1"], p["growth"], p["layers"], angle, hops=a.hops, cap_mult=a.cap_mult)
    info = r["info"]
    yp = BL.y_plus_estimate(mj["d1"])
    info["y_plus"] = dict(estimate=yp, first_layer_nominal_yplus=p["h1"] / yp["y_at_yplus1_min_m"],
                          first_layer_median_yplus=info["first_layer_normal_m"]["median"] / yp["y_at_yplus1_min_m"])
    info["zones"] = zone_stats(X, tris, r, mj["d1"], walls)
    elems = [(10, r["tets"]), (13, r["prisms"])]
    path = os.path.join(a.out, f"passage_{name}_{a.level}.su2" + (".gz" if a.write == "gz" else ""))
    if a.write != "none":
        t1 = time.time()
        BL.write_su2(path, r["X"], elems, r["markers"], order)
        info["file"] = dict(path=path, bytes=os.path.getsize(path), t_write_s=round(time.time() - t1, 1))
        print(f"  записано {path}: {info['file']['bytes'] / 1e6:.0f} МБ", flush=True)
    t2 = time.time()
    if a.write == "su2":
        mm = BL.read_su2(path)  # проверка по записанному файлу
        info["check_source"] = "файл"
    else:
        mm = dict(X=r["X"], elems={10: r["tets"], 13: r["prisms"]},
                  markers={k: {t: c for t, c in parts} for k, parts in r["markers"].items()})
        info["check_source"] = "массивы в памяти (файл не перечитывался)"
    info["check"] = BL.check_mesh(mm, angle, walls)
    info["check"]["t_s"] = round(time.time() - t2, 1)
    rep["bl"] = info
    rep["t_total_s"] = round(time.time() - t0, 1)
    rp = os.path.join(a.out, f"bl_report_{name}_{a.level}.json")
    json.dump(rep, open(rp, "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
    print(f"отчёт: {rp}; всего {rep['t_total_s']} с", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
