#!/usr/bin/env python3
"""Проверка поправки Ламе калибровки L1 v3.5 по 3D-серии l3_lame (lame_series.py, вариант (b) l3_gate).

Поправка (routes/gtu/funnel/calib_l1_from_3d.py: ARTIFACTS bore_edge, lame_mises): сырой yr ступицы цельного колеса компрессора
(сетка base, ложное технологическое отверстие r_отв = geom3d core_bore_r1h·r1h) делится на множитель Ламе по Мизесу тонкого диска
L = √(1 + 3·(r_отв/r_пика)⁴) (1,058-1,089 у колёс калибровки). В 3D эту оценку не проверял никто. Серия l3_lame считает те же
колёса с отверстием s·r_отв (s = 1 - контроль воспроизведения, 0,5, 0,25); исключение пика и поле температур - как при s = 1
(fea_mass.run_part, bore_scale), поэтому пик ищется в той же области ступицы.

Правило (записано до счёта, lame_expect_l3_lame.json, поле lame_check файла задач и README серии; правка 10.12.2026 после проверки
круга 3 - сетка fine больше не база, только сверка). Ламе предсказывает yr(s) = yr_0·L(s), L(s) = √(1 + 3·(s·r_отв/r_пика(s))⁴),
yr_0 - ступица без отверстия, r_пика - точка yield_at. По точкам s < 1 - yr_0 наименьшими квадратами через начало:
Y_fit = Σ yr(s)·L(s) / Σ L(s)²; против yr(1)/L(1): |Y_fit / (yr(1)/L(1)) − 1| <= TOL (2 %) - колесо подтверждает поправку, больше -
отвергает (замеренный множитель отверстия yr(1)/Y_fit - поле factor_measured).
База - всегда сетка base (её yr правит калибровка и вердикт L3). Сетка fine - только сверка: то же отклонение по yr·(1 + conv)
(conv = σ_fine/σ_base − 1 пика Мизеса ступицы, fea_mass._conv) - справочно; исходы base и fine разные или |dev_base − dev_fine| >
CONSIST_TOL - «не решено» (исход решает сетка). Колесо «не решено» и при: нет итога s = 1 или s < 1; r_отв серии не s·r_отв(1);
пик «ступицы» на ободе; s = 1 не воспроизвёл исходный итог (yr base - REPRO_TOL, conv - CONV_REPRO_TOL); нет conv хоть у одного s;
|conv| > CONV_LIM хоть у одного s (сетка не сошлась - пики base и fine могут быть разными точками, а точки пика fine в итоге нет).
Колесо с несошедшейся сеткой, не вошедшее в калибровку (lame_src.calib_used false - как hub_unconverged калибровки), в сводный
вердикт не входит (excluded, справочно). Сводный вердикт - по остальным: хоть одно «отвергнута» - отвергнута; все «подтверждена» -
подтверждена; иначе не решено.
Область: колёса серии - односторонние цельные колёса компрессора с пиком ступицы на задней (свободной) грани; на двусторонние
цельные колёса (пик внутри металла у плоскости симметрии, l3_v33:r04_j3/comp1) исход серии не переносится.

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
CONV_REPRO_TOL = 5e-3      # контроль s = 1 сетки fine: |conv серии − conv источника| (два допуска REPRO_TOL с запасом - оценка)
CONV_LIM = 0.15            # = calib_l1_from_3d.MESH_CONV_LIM: |conv| больше - сетка не сошлась
CONSIST_TOL = TOL / 2      # сверка base с fine: |dev_base − dev_fine| больше - исход решает сетка, «не решено» (оценка)
RIM_LIM = 0.95             # = ARTIFACTS hub_rim: пик «ступицы» на ободе (r/r2 >= 0,95) правило ступицы не описывает
FACE_TOL = 1e-4            # пик на задней грани: |z_пика − z_back| <= 0,1 мм (итог округлён до 5 значащих цифр; справочно)
VERDICTS = ("подтверждена", "отвергнута", "не решено")
SCOPE = ("исход серии относится к односторонним цельным колёсам компрессора с пиком ступицы на задней (свободной) грани (плоское "
         "напряжённое состояние у грани); двусторонние цельные колёса (пик внутри металла у плоскости симметрии, l3_v33:r04_j3/comp1) "
         "серией не проверены - для них поправка Ламе остаётся непроверенной оценкой")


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


def _num(x):
    return float(x) if isinstance(x, (int, float)) and not isinstance(x, bool) else None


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
    """пик ступицы детали варианта итога 3D (шаг 100 %): yr, точки yield_at и at, r_отв, сходимость, грань пика. None - детали нет
    или ошибка"""
    part = next((p for p in variant.get("parts") or [] if p.get("id") == part_id), None)
    if part is None or part.get("status") != "ok":
        return None
    st = _step100(part)
    hub = ((st or {}).get("regions") or {}).get("hub")
    if not hub or not isinstance(hub.get("yield_ratio_avg"), (int, float)):
        return None
    m = part.get("mesh") or {}
    ya = hub.get("yield_at") or hub["at"]
    cv = (variant.get("conv") or {}).get(part_id) or {}
    bs = part.get("bore_scale") or {}
    own = bs.get("hub_own") or {}
    z_back = _num(m.get("z_back"))
    z_peak = _num(ya.get("z"))
    return dict(yr=float(hub["yield_ratio_avg"]), r_peak=float(ya["r"]), z_peak=z_peak, r_vm=float(hub["at"]["r"]),
                same_point=_same_point(ya, hub["at"]), vm_avg_MPa=hub.get("vm_peak_avg_MPa"), n_avg_elems=hub.get("n_avg_elems"),
                r_bore=float(m["r_bore"]), r_bore_ref=float(m.get("r_bore_ref") or m["r_bore"]),
                scale=float(m.get("core_bore_scale") or 1.0), r2=float(m["r2"]), n_nodes=m.get("n_nodes"),
                double_sided=m.get("double_sided"), z_back=z_back,
                back_face=(abs(z_peak - z_back) <= FACE_TOL) if z_peak is not None and z_back is not None else None,
                conv_hub=_num(cv.get("vm_hub_avg")), n_nodes_fine=(cv.get("fine") or {}).get("n_nodes"),
                excl_r=bs.get("excl_r"), own_yr=own.get("yield_ratio_avg"), own_r_peak=(own.get("yield_at") or own.get("at") or {}).get("r"))


def _fit(yr, L, lows, one=1.0):
    """отклонение правила: yr_0 по s < 1 (наименьшие квадраты через начало) против yr(1)/L(1)"""
    y1 = yr[one] / L[one]
    yfit = sum(yr[s] * L[s] for s in lows) / sum(L[s] ** 2 for s in lows)
    return y1, yfit, yfit / y1 - 1.0


def wheel_verdict(w, src, pts, tol=TOL):
    """вердикт одного колеса по точкам {s: point или None}; база - сетка base, сетка fine - сверка"""
    row = dict(wheel=w, scales=sorted(pts, reverse=True), tol=tol, calib_used=src.get("calib_used"), excluded=False,
               points={f"{s:g}": p for s, p in sorted(pts.items(), reverse=True)})
    why = []
    p1 = pts.get(1.0)
    lows = {s: p for s, p in pts.items() if s < 1.0 and p is not None}
    if p1 is None:
        why.append("нет итога s = 1 (контроль)")
    if not lows:
        why.append("нет итогов s < 1")
    if why:
        return dict(row, verdict="не решено", why=why)
    allp = {1.0: p1, **lows}
    r_b0 = p1["r_bore"]
    rel = 1e-4                     # радиусы итога округлены до 5 значащих цифр (fea_mass._r)
    bad_ref = [f"{s:g}" for s, p in lows.items() if abs(p["r_bore_ref"] - r_b0) > rel * r_b0 or abs(p["r_bore"] - s * r_b0) > rel * r_b0
               or abs(p["scale"] - s) > 1e-9]
    if bad_ref:
        why.append(f"r_отв s < 1 не равен s·r_отв(1) или r_отв(s = 1) другой: s {bad_ref}")
    rim = [f"{s:g}" for s, p in allp.items() if p["r_peak"] / p["r2"] >= RIM_LIM]
    if rim:
        why.append(f"пик «ступицы» на ободе (r/r2 >= {RIM_LIM:g}) у s {rim}")
    y_src, c_src, c1 = _num(src.get("yr")), _num(src.get("conv_hub")), p1["conv_hub"]
    rp = dict(tol=REPRO_TOL)
    if y_src is not None:
        repro = p1["yr"] / y_src - 1.0
        rp.update(yr_series=p1["yr"], yr_source=y_src, rel=_r(repro), ok=abs(repro) <= REPRO_TOL)
        if abs(repro) > REPRO_TOL:
            why.append(f"контроль s = 1 не воспроизвёл исходный итог: yr {p1['yr']:.5g} против {y_src:.5g} ({repro:+.2e})")
    else:
        rp.update(ok=False)
        why.append("в lame_src нет yr источника - контроль s = 1 не проверить")
    if c_src is not None and c1 is not None:
        rp["conv"] = dict(series=c1, source=c_src, diff=_r(c1 - c_src), tol=CONV_REPRO_TOL, ok=abs(c1 - c_src) <= CONV_REPRO_TOL)
        if abs(c1 - c_src) > CONV_REPRO_TOL:
            why.append(f"контроль s = 1 сетки fine не воспроизвёл исходный conv: {c1:+.4f} против {c_src:+.4f}")
    row["repro"] = rp
    convs = {s: p["conv_hub"] for s, p in allp.items()}
    unconv = [f"{s:g}" for s, c in sorted(convs.items(), reverse=True) if c is not None and abs(c) > CONV_LIM]
    nocv = [f"{s:g}" for s, c in sorted(convs.items(), reverse=True) if c is None]
    if nocv:
        why.append(f"нет conv (сетка fine) у s {nocv} - сверка base с fine невозможна")
    if unconv:
        row["excluded"] = src.get("calib_used") is False
        why.append(f"сетка не сошлась: |conv| > {CONV_LIM:g} у s {unconv} (пики base и fine могут быть разными точками - точки пика fine "
                   "в итоге нет)" + ("; колесо не в калибровке (hub_unconverged) - справочно, в сводный вердикт не входит"
                                      if row["excluded"] else ""))
    row.update(basis="base", conv_hub={f"{s:g}": c for s, c in sorted(convs.items(), reverse=True)}, unconverged=unconv,
               scope=dict(double_sided=p1.get("double_sided"),
                          back_face={f"{s:g}": p.get("back_face") for s, p in sorted(allp.items(), reverse=True)}))
    if bad_ref:
        return dict(row, verdict="не решено", why=why)
    L = {s: lame(s, r_b0, p["r_peak"]) for s, p in allp.items()}
    yb = {s: p["yr"] for s, p in allp.items()}
    y1, yfit, dev = _fit(yb, L, lows)
    f_meas = yb[1.0] / yfit
    fine = None
    if not nocv:
        yf = {s: p["yr"] * (1.0 + p["conv_hub"]) for s, p in allp.items()}
        f1, ffit, fdev = _fit(yf, L, lows)
        fine = dict(dev=_r(fdev), yr0_from_s1=_r(f1), yr0_fit=_r(ffit), factor_measured=_r(yf[1.0] / ffit),
                    note="справочно: yr·(1 + conv) - пересчёт пика base на сетку fine (верен, только если пики base и fine - одна точка)")
    per_s = {f"{s:g}": dict(yr=_r(p["yr"]), lame=_r(L[s]), yr0=_r(p["yr"] / L[s]), dev=_r(p["yr"] / L[s] / y1 - 1.0),
                            r_peak_over_r_bore1=_r(p["r_peak"] / r_b0), n_avg_elems=p.get("n_avg_elems"), conv_hub=p["conv_hub"],
                            same_point=p["same_point"], back_face=p.get("back_face"), drop_vs_s1=_r(p["yr"] / yb[1.0] - 1.0))
             for s, p in sorted(allp.items(), reverse=True)}
    row.update(yr0_from_s1=_r(y1), yr0_fit=_r(yfit), dev=_r(dev), lame_s1=_r(L[1.0]), factor_measured=_r(f_meas),
               bore_effect_ratio=_r((f_meas - 1.0) / (L[1.0] - 1.0)) if L[1.0] > 1.0 else None, per_s=per_s, fine=fine,
               note="factor_measured = yr(1)/yr_0 - замеренный 3D множитель ложного отверстия (против lame_s1); bore_effect_ratio = "
                    "(factor_measured − 1)/(lame_s1 − 1): 1 - Ламе точно, 0 - отверстие не влияет; всё - сетка base")
    ok = abs(dev) <= tol
    if why:
        return dict(row, verdict="не решено", why=why, ref_verdict_base="подтверждена" if ok else "отвергнута")
    if fine is not None:
        fok = abs(fdev) <= tol
        gap = abs(dev - fdev)
        row["consistency"] = dict(dev_base=_r(dev), dev_fine=_r(fdev), gap=_r(gap), tol=CONSIST_TOL, ok=(fok == ok and gap <= CONSIST_TOL))
        if fok != ok or gap > CONSIST_TOL:
            return dict(row, verdict="не решено", ref_verdict_base="подтверждена" if ok else "отвергнута",
                        why=[f"исход решает сетка: base {dev:+.4f} ({'в допуске' if ok else 'вне допуска'}), fine {fdev:+.4f} "
                             f"({'в допуске' if fok else 'вне допуска'}), |разница| {gap:.4f} (предел {CONSIST_TOL:g})"])
    return dict(row, verdict="подтверждена" if ok else "отвергнута", why=[] if ok else [f"|отклонение| {abs(dev):.4f} > {tol:g}"])


def aggregate(rows):
    """сводный вердикт: колёса excluded не входят; хоть одно «отвергнута» - отвергнута, все «подтверждена» - подтверждена"""
    inc = [r for r in rows if not r.get("excluded")]
    if any(r["verdict"] == "отвергнута" for r in inc):
        return "отвергнута"
    if inc and all(r["verdict"] == "подтверждена" for r in inc):
        return "подтверждена"
    return "не решено"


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
    return dict(title="Проверка поправки Ламе (L1 v3.5, ARTIFACTS bore_edge) по 3D-серии l3_lame", verdict=aggregate(rows), counts=n,
                excluded=[r["wheel"] for r in rows if r.get("excluded")], rule=RULE, scope=SCOPE, tol=tol, repro_tol=REPRO_TOL,
                conv_repro_tol=CONV_REPRO_TOL, conv_lim=CONV_LIM, consist_tol=CONSIST_TOL, rim_lim=RIM_LIM, wheels=rows,
                code_sha_results=results.get("code_sha"), cases_sha256=cases_sha)


RULE = ("Ламе: yr(s) = yr_0·√(1 + 3·(s·r_отв/r_пика(s))⁴), r_пика - точка yield_at; yr_0 по s < 1 (наименьшие квадраты через начало) "
        f"против yr(1)/L(1): |отклонение| <= {TOL:g} - колесо подтверждает, больше - отвергает. База - всегда сетка base; сетка fine "
        f"(yr·(1 + conv)) - только сверка: исходы base и fine разные или |dev_base − dev_fine| > {CONSIST_TOL:g} - не решено. Не решено "
        f"и при: |conv| > {CONV_LIM:g} хоть у одного s (колесо не из калибровки - справочно, в сводный вердикт не входит), нет conv, "
        f"пик на ободе, нет данных, r_отв не тот, s = 1 не воспроизвёл источник (yr {REPRO_TOL:g} отн., conv {CONV_REPRO_TOL:g} абс.). "
        "Сводный: хоть одно входящее колесо отвергает - отвергнута; все входящие подтверждают - подтверждена; иначе не решено. "
        "Область - односторонние цельные колёса с пиком на задней грани")


def expect(cases_doc, tol=TOL):
    """предсказание до счёта по числам исходного итога (lame_src, сетка base): r_пика не меняется с s (исключение пика - как при
    s = 1) - yr(s) = yr(1)·L(s)/L(1); какое отклонение решает; ожидаемый исход колеса и серии"""
    rows = []
    for w, g in series(cases_doc["cases"]).items():
        src = g["src"]
        r_b0, rp, y = float(src["r_bore"]), float(src["r_peak"]), float(src["yr"])
        L1 = lame(1.0, r_b0, rp)
        conv = _num(src.get("conv_hub"))
        unconv = conv is not None and abs(conv) > CONV_LIM
        excl = unconv and src.get("calib_used") is False
        rows.append(dict(wheel=w, yr_s1=y, r_bore_mm=_r(r_b0 * 1e3, 4), r_peak_mm=_r(rp * 1e3, 4), r_peak_over_r_bore=_r(rp / r_b0, 4),
                         lame_s1=_r(L1), lame_calib=src.get("lame_calib"), calib_used=src.get("calib_used"), yr0_lame=_r(y / L1),
                         conv_hub_s1=conv, basis="base", units="сетка base (сырой yr ступицы, как калибровка и вердикт L3)",
                         double_sided=src.get("double_sided"), back_face=src.get("back_face"),
                         expected=("не решено: в источнике |conv| > %g (hub_unconverged) - сетка не сошлась%s" %
                                   (CONV_LIM, "; колесо не в калибровке - справочно, в сводный вердикт не входит" if excl else "")
                                   if unconv else "решаемо: подтверждена, если 3D следует Ламе; отвергнута, если отверстие не влияет"),
                         excluded_expected=excl,
                         pred={f"{s:g}": dict(lame=_r(lame(s, r_b0, rp)), yr=_r(y / L1 * lame(s, r_b0, rp)),
                                              drop_vs_s1=_r(lame(s, r_b0, rp) / L1 - 1.0))
                               for s in sorted(g["scales"], reverse=True)},
                         no_effect=dict(yr_all_s=y, dev=_r(L1 - 1.0), verdict="отвергнута" if L1 - 1.0 > tol else "подтверждена"),
                         note="если отверстие не влияет (yr(s) = yr(1)), отклонение = L(1) − 1 - больше допуска: проверка различает; "
                              "pred - сетка base"))
    inc = [r["wheel"] for r in rows if not r["excluded_expected"]]
    return dict(title="Ожидание серии l3_lame до счёта (предсказание Ламе по числам исходного итога 3D, сетка base)", rule=RULE,
                scope=SCOPE, tol=tol, wheels=rows, aggregate_wheels=inc,
                note="предсказание - оценка тонкого диска; пик ступицы при s < 1 - в той же области, что при s = 1 "
                     "(исключение 2·r_отв(s = 1)); r_пика при s < 1 может сместиться - check берёт свой r_пика; все yr - сетка base")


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
        print(f"поправка Ламе: {out['verdict']} ({out['counts']}; вне сводного: {out['excluded']})")
        for r in out["wheels"]:
            print(f"  {r['wheel']}: {r['verdict']}" + (f", отклонение {r['dev']:+.4f}, множитель 3D {r['factor_measured']} против Ламе "
                                                      f"{r['lame_s1']} (сетка base)" if "dev" in r else "")
                  + (f" - {'; '.join(r['why'])}" if r.get("why") else ""))
    else:
        for r in out["wheels"]:
            print(f"  {r['wheel']}: L(1) {r['lame_s1']}, yr(1) {r['yr_s1']} -> " +
                  ", ".join(f"s {s}: {p['yr']}" for s, p in r["pred"].items()) + f" ({r['expected']})")
    return 0 if x.cmd == "expect" or out["verdict"] != "не решено" else 2


if __name__ == "__main__":
    sys.exit(main())
