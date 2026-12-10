#!/usr/bin/env python3
"""Проверка поправки Ламе калибровки L1 v3.5 по 3D-серии l3_lame (lame_series.py, вариант (b) l3_gate).

Поправка (routes/gtu/funnel/calib_l1_from_3d.py: ARTIFACTS bore_edge, lame_mises): сырой yr ступицы цельного колеса компрессора
(сетка base, ложное технологическое отверстие r_отв = geom3d core_bore_r1h·r1h) делится на множитель Ламе по Мизесу тонкого диска
L = √(1 + 3·(r_отв/r_пика)⁴) (1,058-1,089 у колёс калибровки). В 3D эту оценку не проверял никто. Серия l3_lame считает те же
колёса с отверстием s·r_отв (s = 1 - контроль воспроизведения, 0,5, 0,25); исключение пика и поле температур - как при s = 1
(fea_mass.run_part, bore_scale), поэтому пик ищется в той же области ступицы.

Правило (записано до счёта, lame_expect_l3_lame.json и README серии). Ламе предсказывает yr(s) = yr_0·L(s), L(s) =
√(1 + 3·(s·r_отв/r_пика(s))⁴), yr_0 - ступица без отверстия. По колёсам s < 1 - yr_0 наименьшими квадратами через начало:
yr_0 = Σ yr(s)·L(s) / Σ L(s)²; против yr(1)/L(1): |yr_0 / (yr(1)/L(1)) − 1| <= TOL (2 %) у каждого колеса - поправка подтверждена;
больше хоть у одного решаемого колеса - отвергнута (замеренный множитель отверстия yr(1)/yr_0 - поле factor_measured); колесо без
данных, с пиком на ободе, без воспроизведения s = 1 или с несошедшейся сеткой без пересчёта на fine - «не решено».
База сетки: base, как калибровка; если у колеса хоть одна |conv| > CONV_LIM (conv = σ_fine/σ_base − 1 пика Мизеса ступицы, как
calib_l1_from_3d.MESH_CONV_LIM) - пик сетки fine yr·(1 + conv) у всех s (только если пик Мизеса и пик запаса - одна точка).

Без AWS и ccx: читает слитый итог fea_mass merge и файл случаев серии. Все пороги - оценка.
  python3 lame_check.py expect --cases l3_lame/fea3d_cases_l3_lame.json --out l3_lame/lame_expect_l3_lame.json
  python3 lame_check.py check --results l3_lame/fea3d_results_l3_lame.json.gz --cases l3_lame/fea3d_cases_l3_lame.json \
      --out l3_lame/lame_check_l3_lame.json
"""
import argparse
import gzip
import hashlib
import json
import math
import os
import sys

TOL = 0.02                 # допуск проверки (задание серии): yr_0 по s < 1 против yr(1)/L(1)
REPRO_TOL = 2e-3           # контроль s = 1: yr серии против исходного итога, отн. (десятая часть TOL; ccx и gmsh те же - оценка)
CONV_LIM = 0.15            # = calib_l1_from_3d.MESH_CONV_LIM: |conv| больше - база fine
RIM_LIM = 0.95             # = ARTIFACTS hub_rim: пик «ступицы» на ободе (r/r2 >= 0,95) правило ступицы не описывает
VERDICTS = ("подтверждена", "отвергнута", "не решено")


def lame(s, r_bore, r_peak):
    """множитель Ламе по Мизесу отверстия s·r_bore для пика на радиусе r_peak (как calib_l1_from_3d.lame_mises: пик не ближе
    к оси, чем край отверстия)"""
    a = float(s) * float(r_bore)
    x = (a / max(float(r_peak), a)) ** 2
    return math.sqrt(1.0 + 3.0 * x * x)


def _r(x, k=6):
    return float(f"{x:.{k}g}") if isinstance(x, float) and math.isfinite(x) else x


def _load(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", encoding="utf-8") as fh:
        return json.load(fh)


def _sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def _step100(part):
    for st in (part.get("static") or {}).get("steps") or []:
        if abs(float(st.get("rpm_frac", 0.0)) - 1.0) < 1e-9:
            return st
    return None


def _same_point(p, q, tol=1e-9):
    return all(abs(float(p.get(k) or 0.0) - float(q.get(k) or 0.0)) <= tol for k in ("r", "z"))


def series(cases):
    """колёса серии по файлу случаев: {колесо: dict(src=lame_src, scales={s: j})}; колесо - «отбор:вариант/деталь» источника"""
    out = {}
    for c in cases:
        src = c.get("lame_src")
        if not src:
            continue
        w = f"{src['run']}:{src['key']}/{src['part']}"
        g = out.setdefault(w, dict(src=src, scales={}))
        if g["src"] != src:
            raise ValueError(f"{w}: у случаев серии разные lame_src")
        s = float(c.get("core_bore_scale") or 1.0)
        if s in g["scales"]:
            raise ValueError(f"{w}: масштаб {s:g} дважды")
        g["scales"][s] = c["j"]
    return out


def point(variant, part_id):
    """пик ступицы детали варианта итога 3D (шаг 100 %): yr, точки yield_at и at, r_отв, сходимость. None - детали нет или ошибка"""
    part = next((p for p in variant.get("parts") or [] if p.get("id") == part_id), None)
    if part is None or part.get("status") != "ok":
        return None
    st = _step100(part)
    hub = ((st or {}).get("regions") or {}).get("hub")
    if not hub or not isinstance(hub.get("yield_ratio_avg"), (int, float)):
        return None
    m = part.get("mesh") or {}
    ya = hub.get("yield_at") or hub["at"]
    conv = ((variant.get("conv") or {}).get(part_id) or {}).get("vm_hub_avg")
    bs = part.get("bore_scale") or {}
    own = bs.get("hub_own") or {}
    return dict(yr=float(hub["yield_ratio_avg"]), r_peak=float(ya["r"]), z_peak=ya.get("z"), r_vm=float(hub["at"]["r"]),
                same_point=_same_point(ya, hub["at"]), vm_avg_MPa=hub.get("vm_peak_avg_MPa"),
                r_bore=float(m["r_bore"]), r_bore_ref=float(m.get("r_bore_ref") or m["r_bore"]),
                scale=float(m.get("core_bore_scale") or 1.0), r2=float(m["r2"]), n_nodes=m.get("n_nodes"),
                conv_hub=float(conv) if isinstance(conv, (int, float)) else None,
                excl_r=bs.get("excl_r"), own_yr=own.get("yield_ratio_avg"), own_r_peak=(own.get("yield_at") or own.get("at") or {}).get("r"))


def wheel_verdict(w, src, pts, tol=TOL):
    """вердикт одного колеса по точкам {s: point или None}"""
    row = dict(wheel=w, scales=sorted(pts, reverse=True), tol=tol, points={f"{s:g}": p for s, p in sorted(pts.items(), reverse=True)})
    why = []
    p1 = pts.get(1.0)
    lows = {s: p for s, p in pts.items() if s < 1.0 and p is not None}
    if p1 is None:
        why.append("нет итога s = 1 (контроль)")
    if not lows:
        why.append("нет итогов s < 1")
    if why:
        return dict(row, verdict="не решено", why=why)
    r_b0 = p1["r_bore"]
    rel = 1e-4                     # радиусы итога округлены до 5 значащих цифр (fea_mass._r)
    bad_ref = [f"{s:g}" for s, p in lows.items() if abs(p["r_bore_ref"] - r_b0) > rel * r_b0 or abs(p["r_bore"] - s * r_b0) > rel * r_b0
               or abs(p["scale"] - s) > 1e-9]
    if bad_ref:
        why.append(f"r_отв s < 1 не равен s·r_отв(1) или r_отв(s = 1) другой: s {bad_ref}")
    rim = [f"{s:g}" for s, p in {1.0: p1, **lows}.items() if p["r_peak"] / p["r2"] >= RIM_LIM]
    if rim:
        why.append(f"пик «ступицы» на ободе (r/r2 >= {RIM_LIM:g}) у s {rim}")
    y_src = src.get("yr")
    repro = None
    if isinstance(y_src, (int, float)):
        repro = p1["yr"] / float(y_src) - 1.0
        row["repro"] = dict(yr_series=p1["yr"], yr_source=y_src, rel=_r(repro), tol=REPRO_TOL, ok=abs(repro) <= REPRO_TOL)
        if abs(repro) > REPRO_TOL:
            why.append(f"контроль s = 1 не воспроизвёл исходный итог: yr {p1['yr']:.5g} против {y_src:.5g} ({repro:+.2e})")
    else:
        why.append("в lame_src нет yr источника - контроль s = 1 не проверить")
    allp = {1.0: p1, **lows}
    convs = {s: p["conv_hub"] for s, p in allp.items()}
    unconv = [f"{s:g}" for s, c in convs.items() if c is not None and abs(c) > CONV_LIM]
    basis = "base"
    if unconv:
        far = [f"{s:g}" for s, p in allp.items() if not p["same_point"]]
        nocv = [f"{s:g}" for s, c in convs.items() if c is None]
        if far or nocv:
            why.append(f"сетка не сошлась (|conv| > {CONV_LIM:g} у s {unconv}), а пересчёт на fine невозможен: "
                       + (f"пик запаса и пик Мизеса - разные точки у s {far}" if far else f"нет conv у s {nocv}"))
        basis = "fine"
    row.update(basis=basis, conv_hub={f"{s:g}": c for s, c in sorted(convs.items(), reverse=True)}, unconverged=unconv)
    if why:
        return dict(row, verdict="не решено", why=why)

    def yr(p):
        return p["yr"] * (1.0 + p["conv_hub"]) if basis == "fine" else p["yr"]
    L = {s: lame(s, r_b0, p["r_peak"]) for s, p in allp.items()}
    y1 = yr(p1) / L[1.0]
    yfit = sum(yr(p) * L[s] for s, p in lows.items()) / sum(L[s] ** 2 for s in lows)
    dev = yfit / y1 - 1.0
    f_meas = yr(p1) / yfit
    per_s = {f"{s:g}": dict(yr=_r(yr(p)), lame=_r(L[s]), yr0=_r(yr(p) / L[s]), dev=_r(yr(p) / L[s] / y1 - 1.0),
                            r_peak_over_r_bore1=_r(p["r_peak"] / r_b0), drop_vs_s1=_r(yr(p) / yr(p1) - 1.0))
             for s, p in sorted(allp.items(), reverse=True)}
    ok = abs(dev) <= tol
    return dict(row, verdict="подтверждена" if ok else "отвергнута", why=[] if ok else [f"|отклонение| {abs(dev):.4f} > {tol:g}"],
                yr0_from_s1=_r(y1), yr0_fit=_r(yfit), dev=_r(dev), lame_s1=_r(L[1.0]), factor_measured=_r(f_meas),
                bore_effect_ratio=_r((f_meas - 1.0) / (L[1.0] - 1.0)) if L[1.0] > 1.0 else None, per_s=per_s,
                note="factor_measured = yr(1)/yr_0 - замеренный 3D множитель ложного отверстия (против lame_s1); bore_effect_ratio = "
                     "(factor_measured − 1)/(lame_s1 − 1): 1 - Ламе точно, 0 - отверстие не влияет")


def check(results, cases_doc, cases_sha=None, tol=TOL):
    """вердикт серии по слитому итогу fea_mass merge (variants) и файлу случаев серии"""
    if cases_sha and results.get("cases_sha256") and results["cases_sha256"] != cases_sha:
        raise SystemExit(f"итог 3D не по этому файлу случаев: cases_sha256 {results['cases_sha256']} против {cases_sha}")
    variants = results.get("variants") if results.get("variants") is not None else results.get("results") or []
    by_j = {v["j"]: v for v in variants}
    rows = []
    for w, g in series(cases_doc["cases"]).items():
        pts = {s: (point(by_j[j], g["src"]["part"]) if j in by_j else None) for s, j in g["scales"].items()}
        rows.append(wheel_verdict(w, g["src"], pts, tol))
    n = {v: sum(1 for r in rows if r["verdict"] == v) for v in VERDICTS}
    if n["отвергнута"]:
        verdict = "отвергнута"
    elif rows and n["подтверждена"] == len(rows):
        verdict = "подтверждена"
    else:
        verdict = "не решено"
    return dict(title="Проверка поправки Ламе (L1 v3.5, ARTIFACTS bore_edge) по 3D-серии l3_lame", verdict=verdict, counts=n,
                rule=RULE, tol=tol, repro_tol=REPRO_TOL, conv_lim=CONV_LIM, rim_lim=RIM_LIM, wheels=rows,
                code_sha_results=results.get("code_sha"), cases_sha256=cases_sha)


RULE = ("Ламе: yr(s) = yr_0·√(1 + 3·(s·r_отв/r_пика(s))⁴); yr_0 по s < 1 (наименьшие квадраты через начало) против yr(1)/L(1): "
        f"|отклонение| <= {TOL:g} у каждого колеса - поправка подтверждена; больше хоть у одного решаемого колеса - отвергнута; иначе "
        f"не решено. База - сетка base; |conv| > {CONV_LIM:g} у колеса - сетка fine (yr·(1 + conv)). Контроль: yr(1) серии = yr "
        f"исходного итога с допуском {REPRO_TOL:g}")


def expect(cases_doc, tol=TOL):
    """предсказание до счёта по числам исходного итога (lame_src): r_пика не меняется с s (исключение пика - как при s = 1) -
    yr(s) = yr(1)·L(s)/L(1); какое отклонение решает"""
    rows = []
    for w, g in series(cases_doc["cases"]).items():
        src = g["src"]
        r_b0, rp, y = float(src["r_bore"]), float(src["r_peak"]), float(src["yr"])
        L1 = lame(1.0, r_b0, rp)
        conv = src.get("conv_hub")
        rows.append(dict(wheel=w, yr_s1=y, r_bore_mm=_r(r_b0 * 1e3, 4), r_peak_mm=_r(rp * 1e3, 4), r_peak_over_r_bore=_r(rp / r_b0, 4),
                         lame_s1=_r(L1), lame_calib=src.get("lame_calib"), yr0_lame=_r(y / L1), conv_hub_s1=conv,
                         basis=("fine" if isinstance(conv, (int, float)) and abs(conv) > CONV_LIM else "base"),
                         pred={f"{s:g}": dict(lame=_r(lame(s, r_b0, rp)), yr=_r(y / L1 * lame(s, r_b0, rp)),
                                              drop_vs_s1=_r(lame(s, r_b0, rp) / L1 - 1.0))
                               for s in sorted(g["scales"], reverse=True)},
                         no_effect=dict(yr_all_s=y, dev=_r(L1 - 1.0), verdict="отвергнута" if L1 - 1.0 > tol else "подтверждена"),
                         note="если отверстие не влияет (yr(s) = yr(1)), отклонение = L(1) − 1 - больше допуска: проверка различает"))
    return dict(title="Ожидание серии l3_lame до счёта (предсказание Ламе по числам исходного итога 3D)", rule=RULE, tol=tol,
                wheels=rows, note="предсказание - оценка тонкого диска; пик ступицы при s < 1 - в той же области, что при s = 1 "
                                  "(исключение 2·r_отв(s = 1)); r_пика при s < 1 может сместиться - check берёт свой r_пика")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("check")
    a.add_argument("--results", required=True, help="слитый итог fea_mass merge (fea3d_results_l3_lame.json.gz)")
    a.add_argument("--cases", required=True)
    a.add_argument("--out", default=None)
    a.add_argument("--tol", type=float, default=TOL)
    b = sub.add_parser("expect")
    b.add_argument("--cases", required=True)
    b.add_argument("--out", default=None)
    x = ap.parse_args(argv)
    cases_doc = _load(x.cases)
    if x.cmd == "check":
        out = check(_load(x.results), cases_doc, _sha(x.cases), x.tol)
        out.update(results=os.path.basename(x.results), results_sha256=_sha(x.results), cases=os.path.basename(x.cases))
    else:
        out = expect(cases_doc)
        out.update(cases=os.path.basename(x.cases), cases_sha256=_sha(x.cases))
    txt = json.dumps(out, ensure_ascii=False, indent=1)
    if x.out:
        with open(x.out, "w", encoding="utf-8") as fh:
            fh.write(txt + "\n")
    if x.cmd == "check":
        print(f"поправка Ламе: {out['verdict']} ({out['counts']})")
        for r in out["wheels"]:
            print(f"  {r['wheel']}: {r['verdict']}" + (f", отклонение {r['dev']:+.4f}, множитель 3D {r['factor_measured']} против Ламе "
                                                      f"{r['lame_s1']} (база {r['basis']})" if "dev" in r else f" - {'; '.join(r['why'])}"))
    else:
        for r in out["wheels"]:
            print(f"  {r['wheel']}: L(1) {r['lame_s1']}, yr(1) {r['yr_s1']} -> " +
                  ", ".join(f"s {s}: {p['yr']}" for s, p in r["pred"].items()))
    return 0 if x.cmd == "expect" or out["verdict"] != "не решено" else 2


if __name__ == "__main__":
    sys.exit(main())
