#!/usr/bin/env python3
"""Пересмотр вердикта дисков трёх возвращённых турбин v2 с проверкой текучести: архивы прежнего вердикта и повтор CalculiX новым.

Предложение 7 внешнего ревью (10.12.2026): вердикт диска turb_v2_ccx.verdict_disk требует σ/σ0,2(T) ≤ 1 по правилу
turb_v2_ccx.YIELD_RULE — решает осреднённый пик (σ_Мизес, осреднённое по шару 1,5 размера элемента эталонной сетки по толщине,
наибольшее по всем узлам; множитель 1,5 — по образцу 3D L3, но радиус закреплён по 320×48, у L3 — от элемента своей сетки, на
640×96 это R/2: колонка и пометка yield_note). Две части:
  * archives — архивы meanline_evidence_ccx_320.json.gz и _640.json.gz прежнего вердикта: поле напряжений в них не сохранено, есть
    только точка наименьшего ресурса каждого поля (life_at: r, z, T, σ_Мизес в узле) и профиль диска (inputs). Узловое отношение в
    точке ресурса — колонка: решающее осреднённое по нему не ограничить ни снизу, ни сверху (одиночный узел осреднением гасится),
    поэтому по архиву прежний отказ (ресурс, разрушение) остаётся отказом, остальное — без вердикта (None). Точка у вершины
    конической лунки грани на оси (turb_v2_ccx.axis_notch по профилю архива) помечается: узел там от сетки зависит;
  * replay — повтор CalculiX трёх ячеек новым вердиктом на 640×96 и 320×48 (meanline_evidence_ccx.py, итоги
    meanline_evidence_ccx_640_yield.json.gz и _320_yield.json.gz; локально, без AWS): вердикт, решающее отношение и место по
    дискам, колонки (узел, точки интегрирования, осреднённый у узла наибольшего отношения, при R/2 и 2R, прежнее правило — узел
    вне зоны у оси при радиусах зоны 0,05–0,3·t(0), грань у вершины выше 1 до …), сверка сеток (решающее и узел 640 против 320) и
    код повтора против текущего (sha256 turb_v2_ccx.py и turb_v2.py).
mesh_sensitivity — точки ресурса архивов на двух сетках (ячейки, посчитанные на обеих): σ_Мизес в узле и наименьший ресурс.
σ0,2(T) — turb_v2_ccx.ys_MPa (in713c, materials.json): σ0,2(20 °C)·σв(T)/σв(20 °C) — оценка, данных σ0,2 при нагреве нет.

  python3 routes/gtu/market/meanline_evidence_yield.py            # → routes/gtu/market/meanline_evidence_yield.json
  python3 routes/gtu/market/meanline_evidence_yield.py --check    # сверка файла с пересчётом (код возврата 1 — расхождение)
"""
import argparse
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BLADES = HERE.parents[0] / "evo" / "blades"
sys.path.insert(0, str(BLADES))
import turb_v2_ccx as TC   # noqa: E402

ARCHIVES = ("meanline_evidence_ccx_320.json.gz", "meanline_evidence_ccx_640.json.gz")
REPLAYS = ("meanline_evidence_ccx_640_yield.json.gz", "meanline_evidence_ccx_320_yield.json.gz")   # повтор новым вердиктом
OUT = HERE / "meanline_evidence_yield.json"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def notch_of(case):
    """особая точка у оси по профилю диска из архива (turb_v2_ccx.axis_notch) — None, если её нет"""
    return TC.axis_notch(TC.DK.Profile(case["profile"], case.get("profile_interp", "linear")))


def in_zone(notch, r_mm, z_mm):
    """точка (мм) в зоне особой точки: не дальше R от вершины"""
    return bool(notch) and any(math.hypot(r_mm - a[0] * 1e3, z_mm - a[1] * 1e3) <= notch["R_mm"] + 1e-9 for a in notch["apex"])


def disk_rows(verdict, inp, mat):
    """по дискам элиты архива: узловое σ_Мизес/σ0,2(T) в точке наименьшего ресурса каждого поля — колонка (решающее осреднённое по
    ней не ограничить); у оси (в зоне особой точки) — пометка; колонкой (_ys20) — то же отношение к σ0,2 при 20 °C без снижения с
    температурой: чувствительность к оценке σ0,2(T), не критерий"""
    ys20 = float(TC.ys_MPa(mat, 20.0))
    out = []
    for j, d in enumerate(verdict["disks"]):
        di = inp["disks"][j]
        assert int(di["stage"]["stage"]) == int(d["stage"]), (verdict["tag"], j)
        notch = notch_of(di["case"])
        mem = {}
        for tg, m in (d.get("members") or {}).items():
            at = m.get("life_at") or {}
            if at.get("vm_MPa") is None or at.get("T_C") is None:
                mem[tg] = None
                continue
            ys = float(TC.ys_MPa(mat, float(at["T_C"])))
            mem[tg] = dict(r_mm=at.get("r_mm"), z_mm=at.get("z_mm"), T_C=at["T_C"], vm_MPa=at["vm_MPa"], ys_MPa=ys,
                           ratio_at_life_point=at["vm_MPa"] / ys, ratio_at_life_point_ys20=at["vm_MPa"] / ys20,
                           in_axis_zone=in_zone(notch, float(at["r_mm"]), float(at["z_mm"])))
        ms = [v for v in mem.values() if v]
        out.append(dict(stage=d["stage"], passed_before=d.get("passed"), why_before=d.get("why"),
                        axis_notch=None if not notch else dict(slope_dt_dr=notch["slope_dt_dr"], t0_mm=notch["t0_mm"], R_mm=notch["R_mm"],
                                                               faces=[a[2] for a in notch["apex"]],
                                                               t_max_mm=1e3 * max(di["case"]["profile"]["t"]),
                                                               r_at_t_max_mm=1e3 * di["case"]["profile"]["r"][
                                                                   max(range(len(di["case"]["profile"]["t"])),
                                                                       key=lambda i: di["case"]["profile"]["t"][i])]),
                        life_point_ratio_max=max((v["ratio_at_life_point"] for v in ms), default=None),
                        life_point_ratio_ys20_max=max((v["ratio_at_life_point_ys20"] for v in ms), default=None),
                        life_point_in_axis_zone=sorted({v["in_axis_zone"] for v in ms}), members=mem))
    return out


def reverdict(verdict, inp, mat):
    """вердикт по архиву: прежний отказ (ресурс, разрушение) — отказ; иначе без вердикта — решающее осреднённое в архиве не сохранено"""
    rows = disk_rows(verdict, inp, mat)
    before = verdict.get("passed")
    axis = [r["stage"] for r in rows if True in r["life_point_in_axis_zone"]]
    note = (None if not axis else ", ".join(f"диск {s}" for s in axis) + ": точка наименьшего ресурса хотя бы одного поля — у вершины "
            "лунки грани на оси (узел там от сетки зависит)")
    if before is False:
        after, why = False, verdict.get("why")
    else:
        after, why = None, ("текучесть по архиву не оценить: решает осреднённый пик (YIELD_RULE), поле напряжений в архиве не "
                            "сохранено, узел в точке ресурса его не ограничивает — повтор CalculiX новым вердиктом (replay)")
    return dict(tag=verdict["tag"], passed_before=before, why_before=verdict.get("why"), passed_after=after, why_after=why,
                axis_note=note,
                life_point_ratio_max=max((r["life_point_ratio_max"] for r in rows if r["life_point_ratio_max"] is not None), default=None),
                life_point_ratio_ys20_max=max((r["life_point_ratio_ys20_max"] for r in rows if r["life_point_ratio_ys20_max"] is not None),
                                              default=None),
                life_curve_min_h=verdict.get("ccx_life_curve_min_h"), disks=rows)


def mesh_sensitivity(archs):
    """те же диски на двух сетках архивов (ячейки в обоих): σ_Мизес в точке наименьшего ресурса поля с наибольшим отношением, место
    (у вершины лунки грани на оси или нет) и его изменение; наименьший ресурс элиты по кривой — тоже. Узел у вершины лунки растёт с
    сеткой, точки вне оси почти нет — признак особой точки"""
    (a, ra), (b, rb) = archs
    cell = lambda t: t.rsplit("-", 1)[0]                                       # noqa: E731
    vb = {cell(v["tag"]): v for v in rb}
    out = []
    for v in ra:
        w = vb.get(cell(v["tag"]))
        if not w:
            continue
        disks = []
        for d1, d2 in zip(v["disks"], w["disks"]):
            def gov(d):
                ms = {t: m for t, m in d["members"].items() if m}
                t = max(ms, key=lambda t: ms[t]["ratio_at_life_point"])
                return t, ms[t]
            t1, m1 = gov(d1)
            t2, m2 = gov(d2)
            disks.append(dict(stage=d1["stage"], member=[t1, t2], at_mm=[[m1["r_mm"], m1["z_mm"]], [m2["r_mm"], m2["z_mm"]]],
                              in_axis_zone=[m1["in_axis_zone"], m2["in_axis_zone"]], vm_MPa=[m1["vm_MPa"], m2["vm_MPa"]],
                              vm_change=m2["vm_MPa"] / m1["vm_MPa"] - 1.0,
                              ratio=[m1["ratio_at_life_point"], m2["ratio_at_life_point"]]))
        lc = [v["life_curve_min_h"], w["life_curve_min_h"]]
        out.append(dict(cell=cell(v["tag"]), mesh=[a, b], disks=disks, life_curve_min_h=lc,
                        life_change=(lc[1] / lc[0] - 1.0) if all(x for x in lc) else None))
    return out


def _at(a):
    return None if not a else {k: a.get(k) for k in ("r_mm", "z_mm", "T_C", "vm_MPa", "ys_MPa", "R_mm", "n_elems", "node_ratio", "by")
                                if k in a}


def replay_disk(d):
    """диск повтора: вердикт, решающее отношение (наибольшее по полям) и колонки по полю, где оно наибольшее"""
    ms = {t: m for t, m in (d.get("members") or {}).items() if m.get("yield_ratio") is not None}
    g = d.get("yield_governed_by")
    m = ms.get(g) or {}
    ax = m.get("yield_axis") or {}
    faces = ax.get("faces") or []
    return dict(stage=d["stage"], passed=d.get("passed"), why=d.get("why"), life_curve_h=d.get("life_curve_h"), burst=d.get("burst"),
                yield_ratio=d.get("yield_ratio"), yield_governed_by=g, yield_at=_at(d.get("yield_at")),
                yield_ratio_node=d.get("yield_ratio_node"), yield_ratio_ip=d.get("yield_ratio_ip"), yield_note=d.get("yield_note"),
                yield_sens=d.get("yield_sens"),
                by_member={t: dict(ratio=x["yield_ratio"], node=x.get("yield_ratio_node"), ip=x.get("yield_ratio_ip"),
                                   peak_avg=x.get("yield_ratio_peak_avg"), sens=[s["ratio"] for s in x.get("yield_sens") or []],
                                   node_outside=(x.get("yield_axis") or {}).get("node_outside"), seconds=x.get("seconds"))
                           for t, x in sorted(ms.items())},
                node_at=_at(m.get("yield_node_at")), peak_avg_governing=m.get("yield_ratio_peak_avg"),
                axis=None if not ax else dict(t0_mm=ax.get("t0_mm"), R_zone_mm=ax.get("R_mm"), node_outside=ax.get("node_outside"),
                                              node_outside_at=_at(ax.get("node_outside_at")),
                                              zone_sweep=[[z["zone_t"], z["node_outside"]] for z in ax.get("zone_sweep") or []],
                                              face_over_1_mm=max((f["face_over_1_mm"] for f in faces if f.get("face_over_1_mm") is not None),
                                                                 default=None),
                                              face_ratio=faces[0].get("face_ratio") if faces else None,
                                              avg_apex=max((f["avg_apex"] for f in faces), default=None)),
                seconds=round(sum(x.get("seconds") or 0.0 for x in ms.values()), 1))


def replay(code_now):
    """повтор CalculiX новым вердиктом (если итоги есть): по сеткам и ячейкам; сверка сеток по дискам; код повтора против текущего"""
    runs = []
    for name in REPLAYS:
        p = HERE / name
        if not p.exists():
            continue
        d = json.loads(gzip.decompress(p.read_bytes()))
        code = dict(turb_v2_ccx=d["ccx_driver_sha256"], turb_v2=d["model_sha256"], materials=d["materials_sha256"])
        vv = []
        for v in d["verdicts"]:
            disks = [replay_disk(x) for x in v["disks"]]
            vv.append(dict(tag=v["tag"], passed=v["passed"], why=v.get("why"), life_curve_min_h=v.get("ccx_life_curve_min_h"),
                           burst_min=v.get("ccx_burst_min"), yield_ratio_max=v.get("ccx_yield_ratio_max"),
                           yield_ratio_node_max=v.get("ccx_yield_ratio_node_max"), yield_sens_max=v.get("ccx_yield_sens_max"),
                           seconds_per_disk=[x["seconds"] for x in disks], disks=disks))
        cnt = lambda val: sum(1 for v in vv if v["passed"] is val)   # noqa: E731
        runs.append(dict(file=name, sha256=sha(p), solver=d["solver"], mesh=d["mesh"], thermal_mesh=d["thermal_mesh"], code=code,
                         code_is_current=code == code_now, counts=dict(passed=cnt(True), failed=cnt(False), no_verdict=cnt(None)),
                         verdicts=vv))
    if not runs:
        return None
    mesh = []
    if len(runs) == 2:
        (a, b) = runs
        vb = {v["tag"].rsplit("-", 1)[0]: v for v in b["verdicts"]}
        for v in a["verdicts"]:
            w = vb.get(v["tag"].rsplit("-", 1)[0])
            if not w:
                continue
            mesh.append(dict(cell=v["tag"].rsplit("-", 1)[0], mesh=[a["mesh"], b["mesh"]], passed=[v["passed"], w["passed"]],
                             disks=[dict(stage=x["stage"], yield_ratio=[x["yield_ratio"], y["yield_ratio"]],
                                         yield_change=x["yield_ratio"] / y["yield_ratio"] - 1.0,
                                         node=[x["yield_ratio_node"], y["yield_ratio_node"]],
                                         node_change=x["yield_ratio_node"] / y["yield_ratio_node"] - 1.0)
                                    for x, y in zip(v["disks"], w["disks"])]))
    return dict(how=("meanline_evidence_ccx.py --mesh fine|ref --cells 545 1008 1020 (те же входы, что у задачи "
                     "jobs_meanline_ccx_640_yield.json), CalculiX локально, без AWS"), runs=runs, mesh_check=mesh)


def build():
    mat = TC.DK.load_material("in713c")
    code_now = dict(turb_v2_ccx=sha(TC.__file__), turb_v2=sha(TC.T2.__file__),
                    materials=sha(BLADES.parents[1] / "platform" / "fea" / "materials.json"))
    out = dict(title="Пересмотр вердикта дисков трёх возвращённых турбин v2 с проверкой текучести: архивы и повтор CalculiX",
               method=__doc__.split("\n\n")[1].strip() if "\n\n" in __doc__ else "",
               yield_ratio_max=TC.YIELD_RATIO_MAX, ys_basis=TC.YIELD_BASIS, ys20_MPa=float(TC.ys_MPa(mat, 20.0)),
               ys20_note="колонки *_ys20 — отношение к σ0,2 при 20 °C (без снижения с температурой): чувствительность, не критерий",
               yield_rule=TC.YIELD_RULE, yield_avg_h=TC.YIELD_AVG_H, yield_avg_sens=list(TC.YIELD_AVG_SENS), axis_zone_t=TC.AXIS_ZONE_T,
               status=("оценка: σ0,2 при нагреве — пересчёт по σв (данных нет); радиус шара осреднения — оценка (колонки при R/2 и 2R); "
                       "по архивам текучесть не оценить, вывод — по повтору"),
               materials_sha256=code_now["materials"], archives=[])
    for name in ARCHIVES:
        p = HERE / name
        d = json.loads(gzip.decompress(p.read_bytes()))
        inp = {i["tag"]: i for i in d["inputs"]}
        vv = [reverdict(v, inp[v["tag"]], mat) for v in d["verdicts"]]
        cnt = lambda key, val: sum(1 for v in vv if v[key] is val)   # noqa: E731
        out["archives"].append(dict(file=name, sha256=sha(p), mesh=d["mesh"], thermal_mesh=d["thermal_mesh"],
                                    counts_before=dict(passed=cnt("passed_before", True), failed=cnt("passed_before", False),
                                                       no_verdict=cnt("passed_before", None)),
                                    counts_after=dict(passed=cnt("passed_after", True), failed=cnt("passed_after", False),
                                                      no_verdict=cnt("passed_after", None)),
                                    verdicts=vv))
    out["mesh_sensitivity"] = mesh_sensitivity([(a["mesh"], a["verdicts"]) for a in out["archives"]])
    out["replay"] = replay(code_now)
    return out


def dumps(d):
    return json.dumps(TC.T2.C._canon(d), ensure_ascii=False, indent=1, allow_nan=False) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", action="store_true", help="сверить файл с пересчётом, не записывая")
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args()
    txt = dumps(build())
    if a.check:
        same = a.out.exists() and a.out.read_text(encoding="utf-8") == txt
        print("совпадает" if same else "РАСХОЖДЕНИЕ с пересчётом")
        raise SystemExit(0 if same else 1)
    a.out.write_text(txt, encoding="utf-8")
    d = json.loads(txt)
    for ar in d["archives"]:
        print(ar["file"], "до", ar["counts_before"], "после (по архиву)", ar["counts_after"])
        for v in ar["verdicts"]:
            print("  ", v["tag"], v["passed_before"], "->", v["passed_after"], "| узел в точке ресурса", v["life_point_ratio_max"], "|",
                  v["why_after"], "|", v["axis_note"])
    for m in d["mesh_sensitivity"]:
        print(m["cell"], "ресурс", m["life_change"], [(x["stage"], x["in_axis_zone"], round(x["vm_change"], 4)) for x in m["disks"]])
    for r in (d["replay"] or {}).get("runs", []):
        print("повтор", r["mesh"], r["counts"], "код текущий" if r["code_is_current"] else "КОД НЕ ТЕКУЩИЙ")
        for v in r["verdicts"]:
            print("  ", v["tag"], v["passed"], v["why"], "| решающее", v["yield_ratio_max"], "| узел", v["yield_ratio_node_max"],
                  "| R/2, 2R", v["yield_sens_max"], [round(x["yield_ratio"], 3) for x in v["disks"]])


if __name__ == "__main__":
    main()
