#!/usr/bin/env python3
"""Пересмотр вердикта дисков трёх возвращённых турбин v2 с проверкой текучести — только по сохранённым итогам CalculiX, без расчёта.

Предложение 7 ревью Codex (10.12.2026): вердикт диска turb_v2_ccx.verdict_disk теперь требует σ_Мизес/σ0,2(T) ≤ 1 (узлы, как предел 3D
L3). Архивы meanline_evidence_ccx_320.json.gz и _640.json.gz посчитаны прежним вердиктом: максимум отношения по сечению в них не
сохранён, есть только точка наименьшего ресурса каждого поля (life_at: r, z, T, σ_Мизес). Отношение в этой точке — нижняя граница
максимума по сечению. Поэтому:
  * граница больше 1 хотя бы у одного поля одного диска — отказ по текучести (вывод не зависит от остального сечения);
  * прежний отказ (ресурс, разрушение) остаётся отказом;
  * иначе — без вердикта (None): «проходит» без максимума по сечению не утверждается, нужен пересчёт CalculiX новым вердиктом
    (задачи — jobs_meanline_ccx_640_yield.json).
σ0,2(T) — turb_v2_ccx.ys_MPa (in713c, materials.json): σ0,2(20 °C)·σв(T)/σв(20 °C) — оценка, данных σ0,2 при нагреве нет.

  python3 routes/gtu/market/meanline_evidence_yield.py            # → routes/gtu/market/meanline_evidence_yield.json
  python3 routes/gtu/market/meanline_evidence_yield.py --check    # сверка файла с пересчётом (код возврата 1 — расхождение)
"""
import argparse
import gzip
import hashlib
import json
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


def disk_rows(verdict, mat):
    """по дискам элиты: отношение σ_Мизес/σ0,2(T) в точке наименьшего ресурса каждого поля (нижняя граница максимума по сечению);
    колонкой (_ys20) — то же отношение к σ0,2 при 20 °C без снижения с температурой: чувствительность вывода к оценке σ0,2(T),
    не критерий"""
    ys20 = float(TC.ys_MPa(mat, 20.0))
    out = []
    for d in verdict["disks"]:
        mem = {}
        for tg, m in (d.get("members") or {}).items():
            at = m.get("life_at") or {}
            if at.get("vm_MPa") is None or at.get("T_C") is None:
                mem[tg] = None
                continue
            ys = float(TC.ys_MPa(mat, float(at["T_C"])))
            mem[tg] = dict(r_mm=at.get("r_mm"), z_mm=at.get("z_mm"), T_C=at["T_C"], vm_MPa=at["vm_MPa"], ys_MPa=ys,
                           ratio_at_life_point=at["vm_MPa"] / ys, ratio_at_life_point_ys20=at["vm_MPa"] / ys20)
        lb = [v["ratio_at_life_point"] for v in mem.values() if v]
        lb20 = [v["ratio_at_life_point_ys20"] for v in mem.values() if v]
        gov = max((t for t, v in mem.items() if v), key=lambda t: mem[t]["ratio_at_life_point"], default=None)
        out.append(dict(stage=d["stage"], passed_before=d.get("passed"), why_before=d.get("why"),
                        yield_lower_bound=max(lb) if lb else None, yield_lower_bound_member=gov,
                        yield_lower_bound_ys20=max(lb20) if lb20 else None, members=mem))
    return out


def reverdict(verdict, mat):
    rows = disk_rows(verdict, mat)
    before = verdict.get("passed")
    fail_y = [r["stage"] for r in rows if r["yield_lower_bound"] is not None and r["yield_lower_bound"] > TC.YIELD_RATIO_MAX]
    if fail_y:
        # прежняя причина отказа (ресурс, разрушение) сохраняется впереди: «сумма прячет потерю» — новая не заменяет старую
        old = [verdict["why"]] if before is False and verdict.get("why") else []
        after, why = False, "; ".join(old + [f"диск {s}: текучесть (нижняя граница по точке наименьшего ресурса)" for s in fail_y])
    elif before is False:
        after, why = False, verdict.get("why")
    else:
        after, why = None, "текучесть не оценена: максимум σ/σ0,2 по сечению в архиве не сохранён — нужен пересчёт CalculiX"
    return dict(tag=verdict["tag"], passed_before=before, why_before=verdict.get("why"), passed_after=after, why_after=why,
                yield_lower_bound_max=max((r["yield_lower_bound"] for r in rows if r["yield_lower_bound"] is not None), default=None),
                yield_lower_bound_ys20_max=max((r["yield_lower_bound_ys20"] for r in rows if r["yield_lower_bound_ys20"] is not None),
                                               default=None),
                disks=rows)


def build():
    mat = TC.DK.load_material("in713c")
    out = dict(title="Пересмотр вердикта дисков трёх возвращённых турбин v2 с проверкой текучести (по сохранённым итогам, без CalculiX)",
               method=__doc__.split("\n\n")[1].strip() if "\n\n" in __doc__ else "",
               yield_ratio_max=TC.YIELD_RATIO_MAX, ys_basis=TC.YIELD_BASIS, ys20_MPa=float(TC.ys_MPa(mat, 20.0)),
               ys20_note="колонки *_ys20 — отношение к σ0,2 при 20 °C (без снижения с температурой): чувствительность, не критерий",
               status="оценка: σ0,2 при нагреве — пересчёт по σв (данных нет); отношение — нижняя граница максимума по сечению",
               materials_sha256=sha(BLADES.parents[1] / "platform" / "fea" / "materials.json"), archives=[])
    for name in ARCHIVES:
        p = HERE / name
        d = json.loads(gzip.decompress(p.read_bytes()))
        vv = [reverdict(v, mat) for v in d["verdicts"]]
        cnt = lambda key, val: sum(1 for v in vv if v[key] is val)   # noqa: E731
        out["archives"].append(dict(file=name, sha256=sha(p), mesh=d["mesh"], thermal_mesh=d["thermal_mesh"],
                                    counts_before=dict(passed=cnt("passed_before", True), failed=cnt("passed_before", False),
                                                       no_verdict=cnt("passed_before", None)),
                                    counts_after=dict(passed=cnt("passed_after", True), failed=cnt("passed_after", False),
                                                      no_verdict=cnt("passed_after", None)),
                                    verdicts=vv))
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
            print("  ", v["tag"], v["passed_before"], "->", v["passed_after"], "| граница", v["yield_lower_bound_max"], "|", v["why_after"])


if __name__ == "__main__":
    main()
