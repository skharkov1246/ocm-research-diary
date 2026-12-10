#!/usr/bin/env python3
"""Пересмотр вердикта дисков трёх возвращённых турбин v2 с проверкой текучести — только по сохранённым итогам CalculiX, без расчёта.

Предложение 7 ревью Codex (10.12.2026): вердикт диска turb_v2_ccx.verdict_disk требует σ_Мизес/σ0,2(T) ≤ 1 (правило
turb_v2_ccx.YIELD_RULE: узлы вне зоны особой точки у оси, в зоне — осреднённое по шару радиусом 0,1·t(0), как осреднённый пик 3D L3).
Архивы meanline_evidence_ccx_320.json.gz и _640.json.gz посчитаны прежним вердиктом: поле напряжений в них не сохранено, есть только
точка наименьшего ресурса каждого поля (life_at: r, z, T, σ_Мизес) и профиль диска (inputs). Поэтому:
  * точка вне зоны особой точки (turb_v2_ccx.axis_notch по профилю архива) — отношение в ней нижняя граница решающего узлового
    максимума; граница больше 1 хотя бы у одного поля одного диска — отказ по текучести;
  * точка в зоне (вершина конической лунки грани на оси у дисков, толщина которых растёт от оси) — упругий узел там от сетки зависит
    и решающее осреднённое значение не ограничивает: отношение пишется колонкой, вывода о текучести нет;
  * прежний отказ (ресурс, разрушение) остаётся отказом;
  * иначе — без вердикта (None): нужен пересчёт CalculiX новым вердиктом (задача — jobs_meanline_ccx_640_yield.json).
mesh_sensitivity — те же точки на двух сетках (ячейки, посчитанные на обеих): σ_Мизес решающего поля и наименьший ресурс по кривой.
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
    """по дискам элиты: отношение σ_Мизес/σ0,2(T) в точке наименьшего ресурса каждого поля; вне зоны особой точки у оси — нижняя
    граница решающего максимума, в зоне — колонка (axis_point_ratio_max), не граница; колонкой (_ys20) — то же отношение к σ0,2 при
    20 °C без снижения с температурой: чувствительность вывода к оценке σ0,2(T), не критерий"""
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
            z = in_zone(notch, float(at["r_mm"]), float(at["z_mm"]))
            mem[tg] = dict(r_mm=at.get("r_mm"), z_mm=at.get("z_mm"), T_C=at["T_C"], vm_MPa=at["vm_MPa"], ys_MPa=ys,
                           ratio_at_life_point=at["vm_MPa"] / ys, ratio_at_life_point_ys20=at["vm_MPa"] / ys20, in_axis_zone=z,
                           lower_bound=not z)
        lb = {t: v for t, v in mem.items() if v and v["lower_bound"]}
        zn = [v["ratio_at_life_point"] for v in mem.values() if v and v["in_axis_zone"]]
        gov = max(lb, key=lambda t: lb[t]["ratio_at_life_point"], default=None)
        out.append(dict(stage=d["stage"], passed_before=d.get("passed"), why_before=d.get("why"),
                        axis_notch=None if not notch else dict(slope_dt_dr=notch["slope_dt_dr"], t0_mm=notch["t0_mm"], R_mm=notch["R_mm"],
                                                               faces=[a[2] for a in notch["apex"]],
                                                               t_max_mm=1e3 * max(di["case"]["profile"]["t"]),
                                                               r_at_t_max_mm=1e3 * di["case"]["profile"]["r"][
                                                                   max(range(len(di["case"]["profile"]["t"])),
                                                                       key=lambda i: di["case"]["profile"]["t"][i])]),
                        yield_lower_bound=lb[gov]["ratio_at_life_point"] if gov else None, yield_lower_bound_member=gov,
                        yield_lower_bound_ys20=max((v["ratio_at_life_point_ys20"] for v in lb.values()), default=None),
                        axis_point_ratio_max=max(zn) if zn else None, members=mem))
    return out


def reverdict(verdict, inp, mat):
    rows = disk_rows(verdict, inp, mat)
    before = verdict.get("passed")
    fail_y = [r["stage"] for r in rows if r["yield_lower_bound"] is not None and r["yield_lower_bound"] > TC.YIELD_RATIO_MAX]
    axis = [r["stage"] for r in rows if r["axis_point_ratio_max"] is not None]
    note = (None if not axis else
            ", ".join(f"диск {s}" for s in axis) + ": точка наименьшего ресурса хотя бы одного поля — у вершины лунки грани на оси "
            "(зона особой точки), по ней текучесть не оценить: там решает осреднённое по шару, в архиве его нет")
    if fail_y:
        # прежняя причина отказа (ресурс, разрушение) сохраняется впереди: «сумма прячет потерю» — новая не заменяет старую
        old = [verdict["why"]] if before is False and verdict.get("why") else []
        after, why = False, "; ".join(old + [f"диск {s}: текучесть (нижняя граница по точке наименьшего ресурса)" for s in fail_y])
    elif before is False:
        after, why = False, verdict.get("why")
    else:
        after, why = None, ("текучесть не оценена: решающее σ/σ0,2 в архиве не сохранено, " +
                            ("точки наименьшего ресурса — у оси, в зоне особой точки" if note else "граница по точке ресурса не выше 1") +
                            " — нужен пересчёт CalculiX новым вердиктом")
    return dict(tag=verdict["tag"], passed_before=before, why_before=verdict.get("why"), passed_after=after, why_after=why,
                yield_note=note,
                yield_lower_bound_max=max((r["yield_lower_bound"] for r in rows if r["yield_lower_bound"] is not None), default=None),
                yield_lower_bound_ys20_max=max((r["yield_lower_bound_ys20"] for r in rows if r["yield_lower_bound_ys20"] is not None),
                                               default=None),
                axis_point_ratio_max=max((r["axis_point_ratio_max"] for r in rows if r["axis_point_ratio_max"] is not None), default=None),
                life_curve_min_h=verdict.get("ccx_life_curve_min_h"), disks=rows)


def mesh_sensitivity(archs):
    """те же диски на двух сетках (ячейки в обоих архивах): σ_Мизес в точке наименьшего ресурса поля с наибольшим отношением, место
    (в зоне особой точки у оси или нет) и его изменение; наименьший ресурс элиты по кривой — тоже. Узел у вершины лунки растёт с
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


def build():
    mat = TC.DK.load_material("in713c")
    out = dict(title="Пересмотр вердикта дисков трёх возвращённых турбин v2 с проверкой текучести (по сохранённым итогам, без CalculiX)",
               method=__doc__.split("\n\n")[1].strip() if "\n\n" in __doc__ else "",
               yield_ratio_max=TC.YIELD_RATIO_MAX, ys_basis=TC.YIELD_BASIS, ys20_MPa=float(TC.ys_MPa(mat, 20.0)),
               ys20_note="колонки *_ys20 — отношение к σ0,2 при 20 °C (без снижения с температурой): чувствительность, не критерий",
               yield_rule=TC.YIELD_RULE, axis_zone_t=TC.AXIS_ZONE_T,
               status=("оценка: σ0,2 при нагреве — пересчёт по σв (данных нет); отношение вне зоны особой точки у оси — нижняя граница "
                       "решающего максимума по сечению, в зоне — не граница"),
               materials_sha256=sha(BLADES.parents[1] / "platform" / "fea" / "materials.json"), archives=[])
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
        print(ar["file"], "до", ar["counts_before"], "после", ar["counts_after"])
        for v in ar["verdicts"]:
            print("  ", v["tag"], v["passed_before"], "->", v["passed_after"], "| граница", v["yield_lower_bound_max"], "| у оси",
                  v["axis_point_ratio_max"], "|", v["why_after"], "|", v["yield_note"])
    for m in d["mesh_sensitivity"]:
        print(m["cell"], "ресурс", m["life_change"], [(x["stage"], x["in_axis_zone"], round(x["vm_change"], 4)) for x in m["disks"]])


if __name__ == "__main__":
    main()
