#!/usr/bin/env python3
"""Проверка поправки Ламе калибровки L1 v3.5 по 3D-серии l3_lame (lame_series.py, вариант (b) l3_gate).

Поправка (routes/gtu/funnel/calib_l1_from_3d.py: ARTIFACTS bore_edge, lame_mises): сырой yr ступицы цельного колеса компрессора
(сетка base, ложное технологическое отверстие r_отв = geom3d core_bore_r1h·r1h) делится на множитель Ламе по Мизесу тонкого диска
L = √(1 + 3·(r_отв/r_пика)⁴) (1,058-1,089 у колёс калибровки). В 3D эту оценку не проверял никто. Серия l3_lame считает те же
колёса с отверстием s·r_отв (s = 1 - контроль воспроизведения, 0,5, 0,25); исключение пика и поле температур - как при s = 1
(fea_mass.run_part, bore_scale), поэтому пик ищется в той же области ступицы.

Правило (записано до счёта, lame_expect_l3_lame.json, поле lame_check файла задач и README серии; правки 10.12.2026 после проверки
круга 3 и проверки правки круга 1 - сетка fine не база и не порог по величине, только качественная сверка). Ламе предсказывает
yr(s) = yr_0·L(s), L(s) = √(1 + 3·(s·r_отв/r_пика(s))⁴), yr_0 - ступица без отверстия, r_пика - точка yield_at. По точкам s < 1 -
yr_0 наименьшими квадратами через начало: Y_fit = Σ yr(s)·L(s) / Σ L(s)²; против yr(1)/L(1): |Y_fit / (yr(1)/L(1)) − 1| <= TOL (2 %) - колесо
подтверждает поправку, больше - отвергает (замеренный множитель отверстия yr(1)/Y_fit - поле factor_measured).
База - всегда сетка base (её yr правит калибровка и вердикт L3). Сетка fine - справочно: то же отклонение по yr·(1 + conv)
(conv = σ_fine/σ_base − 1 пика Мизеса ступицы, fea_mass._conv). Ошибка сетки у отверстия от s зависит (dev_fine ≈ dev_base +
conv(s < 1) − conv(1)), поэтому разница dev base и fine - не порог; «не решено» - только если base и fine расходятся в исходе
качественно: влияние отверстия есть (доля Ламе (factor_measured − 1)/(L(1) − 1) >= BORE_MID) по одной сетке и нет по другой.
Колесо «не решено» и при: нет итога s = 1 или s < 1; r_отв серии не s·r_отв(1); пик «ступицы» на ободе; пик сместился
(|r_пика(s) − r_пика(1)| > R_av или пик не на задней грани хоть у одного s - это другая точка, а не та, что правит калибровка);
s = 1 не воспроизвёл исходный итог (yr base - REPRO_TOL, conv - CONV_REPRO_TOL); нет conv хоть у одного s; |conv| > CONV_LIM
хоть у одного s (сетка не сошлась). Колесо с несошедшейся сеткой, не вошедшее в калибровку (lame_src.calib_used false - как
hub_unconverged калибровки), в сводный вердикт не входит (excluded, справочно). Сводный вердикт - по остальным: хоть одно
«отвергнута» - отвергнута; все «подтверждена» - подтверждена; иначе (и если входящих колёс нет) не решено.
Осреднение: yr итога - среднее по шару R_av = 1,5·h_лопатки вокруг узла пика (post3d), а L(s) - в точке; у точного поля Ламе это
даёт dev > 0 (оценка lame_avg: +0,7…+2,7 % у колёс серии) - это настоящее перетолкование калибровки (точечный множитель к
осреднённому yr), а не шум сетки; поле avg колеса, справочно. Поэтому при любом решённом исходе k_hub пересчитывается с
замеренным множителем (k_hub_check, оценка по l1_calib_3d.json): меняется - калибровку пересобрать и при «подтверждена».
Область: колёса серии - односторонние цельные колёса компрессора с пиком ступицы на задней (свободной) грани; на двусторонние
цельные колёса (пик внутри металла у плоскости симметрии, l3_v33:r04_j3/comp1) исход серии не переносится.

Без AWS и ccx: читает слитый итог fea_mass merge и файл случаев серии. Все пороги - оценка.
  python3 lame_check.py expect --cases l3_lame/fea3d_cases_l3_lame.json --out l3_lame/lame_expect_l3_lame.json
  python3 lame_check.py check --results l3_lame/fea3d_results_l3_lame.json.gz --cases l3_lame/fea3d_cases_l3_lame.json \
      --calib ../funnel/l1_calib_3d.json --out l3_lame/lame_check_l3_lame.json
"""
import argparse
import gzip
import hashlib
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
CALIB = os.path.join(REPO, "routes", "gtu", "funnel", "l1_calib_3d.json")   # калибровка L1 v3.5: k_hub, l3_gate.solid_wheels

TOL = 0.02                 # допуск проверки (задание серии): yr_0 по s < 1 против yr(1)/L(1)
REPRO_TOL = 2e-3           # контроль s = 1: yr серии против исходного итога, отн. (десятая часть TOL; ccx и gmsh те же - оценка)
CONV_REPRO_TOL = 5e-3      # контроль s = 1 сетки fine: |conv серии − conv источника| (два допуска REPRO_TOL с запасом - оценка)
CONV_LIM = 0.15            # = calib_l1_from_3d.MESH_CONV_LIM: |conv| больше - сетка не сошлась
BORE_MID = 0.5             # доля Ламе (factor_measured − 1)/(L(1) − 1) не меньше - влияние отверстия «есть» (ближе к Ламе, чем к нулю);
                           # base и fine по этому признаку разные - «не решено» (сверка качественная, оценка; правка круга 2)
RIM_LIM = 0.95             # = ARTIFACTS hub_rim: пик «ступицы» на ободе (r/r2 >= 0,95) правило ступицы не описывает
FACE_TOL = 1e-4            # пик на задней грани: |z_пика − z_back| <= 0,1 мм (итог округлён до 5 значащих цифр)
EXCL_K = 2.0               # исключение пика у отверстия = 2·r_отв(s = 1) (fea_mass.run_part) - нижняя граница шара осреднения
AVG_NR, AVG_NT = 3000, 600  # сетка квадратуры lame_avg по r и по углу (сходимость - тест)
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


def ball_weights(r_peak, R, excl, half_width=None, nr=AVG_NR, nt=AVG_NT):
    """распределение объёма шара радиуса R вокруг точки на радиусе r_peak по радиусу r (центроиды r > excl): (r, вес). Объём на r -
    r·∫ 2·√(R² − d²(r, θ)) dθ (высота шара по z; поле тонкого диска от z не зависит, поэтому полушарие у грани даёт то же
    распределение; вес - объём на единицу r). half_width - угол среза сектором (пик в середине сектора), None - без среза"""
    lo, hi = max(float(excl), r_peak - R), r_peak + R
    if hi <= lo:
        return np.array([r_peak]), np.array([1.0])
    r = lo + (np.arange(nr) + 0.5) * (hi - lo) / nr
    tm = np.arccos(np.clip((r * r + r_peak * r_peak - R * R) / (2.0 * r * r_peak), -1.0, 1.0))
    if half_width is not None:
        tm = np.minimum(tm, half_width)
    u = -1.0 + (np.arange(nt) + 0.5) * 2.0 / nt
    h2 = R * R - (r[:, None] ** 2 + r_peak * r_peak - 2.0 * r[:, None] * r_peak * np.cos(tm[:, None] * u[None, :]))
    return r, r * tm * (2.0 / nt) * np.sum(2.0 * np.sqrt(np.maximum(h2, 0.0)), axis=1)


def lame_avg(s, r_bore, r_peak, R, excl, half_width=None):
    """множитель Ламе, осреднённый по объёму шара осреднения пика (post3d: R_av вокруг узла пика, центроиды r > excl) - оценка
    смещения: yr итога - среднее по шару, а калибровка делит его на множитель в точке. Плоское поле тонкого диска, базовое поле и
    σ0,2 в шаре постоянны (оценка; в шаре base 3-9 элементов - сплошной шар грубо)"""
    a = float(s) * float(r_bore)
    r, w = ball_weights(float(r_peak), float(R), float(excl), half_width)
    f = np.sqrt(1.0 + 3.0 * (a / np.maximum(r, a)) ** 4)
    return float(np.sum(w * f) / np.sum(w))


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
    """пик ступицы детали варианта итога 3D (шаг 100 %): yr, точки yield_at и at, r_отв, сходимость, грань пика, радиус
    осреднения. None - детали нет или ошибка"""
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
                R_av_m=_num(st.get("R_av_m")), pitch_rad=_num(m.get("pitch_rad")),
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


def _sorted(d):
    return sorted(d.items(), reverse=True)


def wheel_verdict(w, src, pts, tol=TOL):
    """вердикт одного колеса по точкам {s: point или None}; база - сетка base, сетка fine - справочно и качественная сверка"""
    row = dict(wheel=w, scales=sorted(pts, reverse=True), tol=tol, calib_used=src.get("calib_used"), excluded=False,
               points={f"{s:g}": p for s, p in _sorted(pts)})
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
    rim = [f"{s:g}" for s, p in _sorted(allp) if p["r_peak"] / p["r2"] >= RIM_LIM]
    if rim:
        why.append(f"пик «ступицы» на ободе (r/r2 >= {RIM_LIM:g}) у s {rim}")
    R_av = p1.get("R_av_m")
    moved = [] if R_av is None else [f"{s:g}" for s, p in _sorted(lows) if abs(p["r_peak"] - p1["r_peak"]) > R_av]
    off = [f"{s:g}" for s, p in _sorted(allp) if p.get("back_face") is False]
    unk = [f"{s:g}" for s, p in _sorted(allp) if p.get("back_face") is None]
    if R_av is None:
        why.append("нет R_av_m (радиус осреднения пика) у s = 1 - смещение пика не проверить")
    if moved:
        why.append(f"пик сместился: |r_пика(s) − r_пика(1)| > R_av {R_av * 1e3:.2f} мм у s {moved} - другая точка, не та, что правит "
                   "калибровка; замеренный множитель не применять")
    if off:
        why.append(f"пик сместился с задней грани у s {off} - вне области серии; замеренный множитель не применять")
    if unk:
        why.append(f"нет z_back или z пика у s {unk} - грань пика не проверить")
    row["peak_moved"] = dict(r=moved, off_back_face=off, unknown_face=unk, R_av_m=R_av)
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
    unconv = [f"{s:g}" for s, c in _sorted(convs) if c is not None and abs(c) > CONV_LIM]
    nocv = [f"{s:g}" for s, c in _sorted(convs) if c is None]
    if nocv:
        why.append(f"нет conv (сетка fine) у s {nocv} - сходимость и сверка base с fine невозможны")
    if unconv:
        row["excluded"] = src.get("calib_used") is False
        why.append(f"сетка не сошлась: |conv| > {CONV_LIM:g} у s {unconv} (пики base и fine могут быть разными точками - точки пика fine "
                   "в итоге нет)" + ("; колесо не в калибровке (hub_unconverged) - справочно, в сводный вердикт не входит"
                                      if row["excluded"] else ""))
    row.update(basis="base", conv_hub={f"{s:g}": c for s, c in _sorted(convs)}, unconverged=unconv,
               scope=dict(double_sided=p1.get("double_sided"), back_face={f"{s:g}": p.get("back_face") for s, p in _sorted(allp)}))
    if bad_ref:
        return dict(row, verdict="не решено", why=why)
    L = {s: lame(s, r_b0, p["r_peak"]) for s, p in allp.items()}
    yb = {s: p["yr"] for s, p in allp.items()}
    y1, yfit, dev = _fit(yb, L, lows)
    f_meas = yb[1.0] / yfit
    ber = (f_meas - 1.0) / (L[1.0] - 1.0)
    fine = None
    if not nocv:
        yf = {s: p["yr"] * (1.0 + p["conv_hub"]) for s, p in allp.items()}
        f1, ffit, fdev = _fit(yf, L, lows)
        ff = yf[1.0] / ffit
        fine = dict(dev=_r(fdev), yr0_from_s1=_r(f1), yr0_fit=_r(ffit), factor_measured=_r(ff),
                    bore_effect_ratio=_r((ff - 1.0) / (L[1.0] - 1.0)),
                    note="справочно: yr·(1 + conv) - пересчёт пика base на сетку fine (верен, только если пики base и fine - одна точка); "
                         "factor_measured fine - множитель отверстия сошедшейся сетки (оценка)")
    avg = None
    if R_av is not None:
        La = {s: lame_avg(s, r_b0, p["r_peak"], R_av, EXCL_K * r_b0) for s, p in allp.items()}
        avg = dict(lame_avg={f"{s:g}": _r(v) for s, v in _sorted(La)}, dev_if_lame=_r(_fit(La, L, lows)[2]), R_av_m=R_av,
                   excl_m=_r(EXCL_K * r_b0),
                   note="оценка: dev, который дало бы точное поле Ламе тонкого диска при осреднении yr по шару post3d (lame_avg; плоское "
                        "базовое поле, срез сектором не учтён); dev > 0 - калибровка (точечный множитель к осреднённому yr) "
                        "перетолковывает отверстие, это не шум сетки")
    per_s = {f"{s:g}": dict(yr=_r(p["yr"]), lame=_r(L[s]), yr0=_r(p["yr"] / L[s]), dev=_r(p["yr"] / L[s] / y1 - 1.0),
                            r_peak_over_r_bore1=_r(p["r_peak"] / r_b0), n_avg_elems=p.get("n_avg_elems"), conv_hub=p["conv_hub"],
                            same_point=p["same_point"], back_face=p.get("back_face"), drop_vs_s1=_r(p["yr"] / yb[1.0] - 1.0))
             for s, p in _sorted(allp)}
    row.update(yr0_from_s1=_r(y1), yr0_fit=_r(yfit), dev=_r(dev), lame_s1=_r(L[1.0]), factor_measured=_r(f_meas),
               bore_effect_ratio=_r(ber), per_s=per_s, fine=fine, avg=avg,
               note="factor_measured = yr(1)/yr_0 - замеренный 3D множитель ложного отверстия (против lame_s1); bore_effect_ratio = "
                    "(factor_measured − 1)/(lame_s1 − 1): 1 - Ламе точно, 0 - отверстие не влияет; всё - сетка base")
    ok = abs(dev) <= tol
    ref = "подтверждена" if ok else "отвергнута"
    if fine is not None:
        eff_b, eff_f = ber >= BORE_MID, fine["bore_effect_ratio"] >= BORE_MID
        c_low = sum(convs[s] for s in lows) / len(lows)
        row["consistency"] = dict(dev_base=_r(dev), dev_fine=fine["dev"], gap=_r(abs(dev - fine["dev"])),
                                  mesh_term=_r(c_low - convs[1.0]), effect_base=eff_b, effect_fine=eff_f, bore_mid=BORE_MID,
                                  ok=eff_b == eff_f,
                                  rule="качественная: влияние отверстия по base и по fine (доля Ламе >= bore_mid) одно и то же; разница "
                                       "dev - не порог: dev_fine ≈ dev_base + mesh_term, mesh_term = средний conv(s < 1) − conv(1) - "
                                       "ошибка сетки у отверстия, от s зависит")
    if why:
        return dict(row, verdict="не решено", why=why, ref_verdict_base=ref)
    if not row["consistency"]["ok"]:
        return dict(row, verdict="не решено", ref_verdict_base=ref,
                    why=[f"исход решает сетка: влияние отверстия по base {'есть' if eff_b else 'нет'} (доля Ламе {ber:.2f}), по fine "
                         f"{'есть' if eff_f else 'нет'} ({fine['bore_effect_ratio']:.2f}); порог доли {BORE_MID:g}"])
    return dict(row, verdict=ref, why=[] if ok else [f"|отклонение| {abs(dev):.4f} > {tol:g}"])


def aggregate(rows):
    """сводный вердикт: колёса excluded не входят; хоть одно «отвергнута» - отвергнута, все «подтверждена» - подтверждена; входящих
    колёс нет - не решено"""
    inc = [r for r in rows if not r.get("excluded")]
    if any(r["verdict"] == "отвергнута" for r in inc):
        return "отвергнута"
    if inc and all(r["verdict"] == "подтверждена" for r in inc):
        return "подтверждена"
    return "не решено"


def k_hub_check(rows, calib):
    """пересчёт k_hub калибровки L1 v3.5 с замеренным множителем отверстия (оценка первого порядка): k_yr колеса калибровки =
    k_yr_raw/factor_measured вместо k_yr_raw/L(1); новый k_hub - наибольшее из общего k_hub и этих k_yr. Только колёса с решённым
    исходом, вошедшие в калибровку (l3_gate.solid_wheels used). Тепловой член c_th и классы не пересчитываются - changed = True:
    калибровку пересобрать (calib_l1_from_3d) с замеренным множителем"""
    if not calib:
        return None
    sw = {x["wheel"]: x for x in (calib.get("l3_gate") or {}).get("solid_wheels") or []}
    k0, frm = float(calib["k_hub"]), calib.get("k_hub_from")
    best, best_from, out = k0, frm, []
    for r in rows:
        x = sw.get(r["wheel"])
        if not x or not x.get("used") or r.get("factor_measured") is None or r["verdict"] == "не решено":
            continue
        km = float(x["k_yr_raw"]) / float(r["factor_measured"])
        out.append(dict(wheel=r["wheel"], verdict=r["verdict"], factor_calib=x["factor"], k_yr_calib=x["k_yr"],
                        factor_measured=r["factor_measured"], k_yr_measured=_r(km, 5), dev_sets_k_hub=_r(k0 / float(x["k_yr"]) - 1.0)))
        if km > best:
            best, best_from = km, r["wheel"]
    from_series = frm in sw and any(o["wheel"] == frm for o in out)
    return dict(k_hub=k0, k_hub_from=frm, k_hub_measured=_r(best, 5), k_hub_measured_from=best_from,
                changed=bool(best_from != frm or from_series), from_series=from_series, wheels=out,
                rule="k_yr = k_yr_raw / factor_measured (колёса калибровки с решённым исходом); k_hub = наибольшее из общего k_hub и их "
                     "k_yr; колесо серии выше общего k_hub (или k_hub задаёт колесо серии) - changed: калибровку пересобрать с "
                     "замеренным множителем, в том числе при «подтверждена»",
                note="оценка первого порядка: c_th, классы и прочие колёса не пересчитаны; dev_sets_k_hub - отклонение, выше которого "
                     "колесо задало бы k_hub")


def action(verdict, kh):
    """что делать после проверки (lame_check.after): по сводному вердикту и пересчёту k_hub"""
    ch = bool(kh and kh.get("changed"))
    if verdict == "подтверждена":
        return ("подтверждена: поправка Ламе у односторонних цельных колёс с пиком на задней грани стоит, l3_gate (b) для них закрыт; "
                + ("но с замеренным множителем k_hub меняется (k_hub_check) - калибровку пересобрать с factor_measured"
                   if ch else "k_hub с замеренным множителем не меняется (k_hub_check)" if kh else
                   "k_hub_check не выполнен (нет --calib) - выполнить до закрытия l3_gate"))
    if verdict == "отвергнута":
        return "отвергнута: у односторонних колёс вместо формулы - замеренный множитель (factor_measured, сетка base); калибровку пересобрать"
    return "не решено: разбор по причинам (why колеса; excluded - справочно); калибровку не менять"


def check(results, cases_doc, cases_sha=None, tol=TOL, calib=None):
    """вердикт серии по слитому итогу fea_mass merge (variants) и файлу случаев серии; calib - l1_calib_3d.json (пересчёт k_hub)"""
    if cases_sha and results.get("cases_sha256") and results["cases_sha256"] != cases_sha:
        raise SystemExit(f"итог 3D не по этому файлу случаев: cases_sha256 {results['cases_sha256']} против {cases_sha}")
    variants = results.get("variants") if results.get("variants") is not None else results.get("results") or []
    by_j = {v["j"]: v for v in variants}
    rows = []
    for w, g in series(cases_doc["cases"]).items():
        pts = {s: (point(by_j[j], g["src"]["part"]) if j in by_j else None) for s, j in g["scales"].items()}
        rows.append(wheel_verdict(w, g["src"], pts, tol))
    n = {v: sum(1 for r in rows if r["verdict"] == v) for v in VERDICTS}
    verdict = aggregate(rows)
    kh = k_hub_check(rows, calib)
    return dict(title="Проверка поправки Ламе (L1 v3.5, ARTIFACTS bore_edge) по 3D-серии l3_lame", verdict=verdict, counts=n,
                excluded=[r["wheel"] for r in rows if r.get("excluded")], rule=RULE, scope=SCOPE, tol=tol, repro_tol=REPRO_TOL,
                conv_repro_tol=CONV_REPRO_TOL, conv_lim=CONV_LIM, bore_mid=BORE_MID, rim_lim=RIM_LIM, wheels=rows,
                k_hub_check=kh, action=action(verdict, kh), code_sha_results=results.get("code_sha"), cases_sha256=cases_sha)


RULE = ("Ламе: yr(s) = yr_0·√(1 + 3·(s·r_отв/r_пика(s))⁴), r_пика - точка yield_at; yr_0 по s < 1 (наименьшие квадраты через начало) "
        f"против yr(1)/L(1): |отклонение| <= {TOL:g} - колесо подтверждает, больше - отвергает. База - всегда сетка base; сетка fine "
        f"(yr·(1 + conv)) - справочно, разница dev base и fine не порог; не решено, если влияние отверстия (доля Ламе >= {BORE_MID:g}) "
        f"по base и fine разное. Не решено и при: |conv| > {CONV_LIM:g} хоть у одного s (колесо не из калибровки - справочно, в сводный "
        "вердикт не входит), нет conv, пик на ободе, пик сместился (|Δr_пика| > R_av или не на задней грани), нет данных, r_отв не тот, "
        f"s = 1 не воспроизвёл источник (yr {REPRO_TOL:g} отн., conv {CONV_REPRO_TOL:g} абс.). Сводный: хоть одно входящее колесо "
        "отвергает - отвергнута; все входящие подтверждают - подтверждена; иначе не решено. При решённом исходе k_hub пересчитывается с "
        "замеренным множителем (k_hub_check): меняется - калибровку пересобрать и при «подтверждена». Область - односторонние цельные "
        "колёса с пиком на задней грани")


def _synth(src, s, yr, conv):
    """точка итога по числам источника (для ожидания до счёта): пик в той же точке, отверстие s·r_отв"""
    r_b0 = float(src["r_bore"])
    return dict(yr=yr, r_peak=float(src["r_peak"]), z_peak=src.get("z_peak"), r_vm=src.get("r_vm"), same_point=src.get("same_point"),
                n_avg_elems=src.get("n_avg_elems"), R_av_m=_num(src.get("R_av_m")), pitch_rad=_num(src.get("pitch_rad")),
                r_bore=s * r_b0, r_bore_ref=r_b0, scale=s, r2=float(src["r2"]), n_nodes=None, double_sided=src.get("double_sided"),
                z_back=src.get("z_back"), back_face=src.get("back_face"), conv_hub=conv, n_nodes_fine=None, excl_r=None, own_yr=None,
                own_r_peak=None)


def scenarios(src, scales, calib_wheel=None, tol=TOL):
    """ожидаемый исход колеса по правилу (wheel_verdict) на числах источника при четырёх допущениях (оценка):
    lame_point - yr(s) = yr_0·L(s) в точке, conv(1) источника, conv(s < 1) = 0 (ошибка сетки от отверстия уходит вместе с ним);
    lame_point_conv_const - то же, conv(s) = conv(1) у всех s; lame_ball - yr(s) = yr_0·lame_avg(s) (осреднение по шару post3d),
    conv как у lame_point; no_effect - yr(s) = yr(1), conv(s) = conv(1)"""
    r_b0, rp, y = float(src["r_bore"]), float(src["r_peak"]), float(src["yr"])
    c1 = _num(src.get("conv_hub"))
    c1 = 0.0 if c1 is None else c1
    R = _num(src.get("R_av_m"))
    L = {s: lame(s, r_b0, rp) for s in scales}
    La = {s: lame_avg(s, r_b0, rp, R, EXCL_K * r_b0) for s in scales} if R else None
    hyp = dict(lame_point=({s: y / L[1.0] * L[s] for s in scales}, {s: (c1 if s == 1.0 else 0.0) for s in scales}),
               lame_point_conv_const=({s: y / L[1.0] * L[s] for s in scales}, {s: c1 for s in scales}),
               no_effect=({s: y for s in scales}, {s: c1 for s in scales}))
    if La:
        hyp["lame_ball"] = ({s: y / La[1.0] * La[s] for s in scales}, {s: (c1 if s == 1.0 else 0.0) for s in scales})
    out = {}
    for k, (ys, cs) in hyp.items():
        r = wheel_verdict("expect", src, {s: _synth(src, s, ys[s], cs[s]) for s in scales}, tol)
        dev = None if r.get("dev") is None else _r(round(r["dev"], 9) + 0.0)
        out[k] = dict(verdict=r["verdict"], dev=dev, factor_measured=r.get("factor_measured"), excluded=r["excluded"],
                      why=r.get("why") or [], yr={f"{s:g}": _r(ys[s]) for s in sorted(scales, reverse=True)},
                      conv={f"{s:g}": cs[s] for s in sorted(scales, reverse=True)})
        if calib_wheel and calib_wheel.get("used") and r.get("factor_measured"):
            out[k]["k_yr_measured"] = _r(float(calib_wheel["k_yr_raw"]) / r["factor_measured"], 5)
    return out, La


def expect(cases_doc, tol=TOL, calib=None):
    """предсказание до счёта по числам исходного итога (lame_src, сетка base): r_пика не меняется с s (исключение пика - как при
    s = 1); исход колеса и серии по правилу при допущениях scenarios; порог k_hub (calib - l1_calib_3d.json)"""
    sw = {x["wheel"]: x for x in ((calib or {}).get("l3_gate") or {}).get("solid_wheels") or []}
    k_hub = float(calib["k_hub"]) if calib else None
    rows = []
    for w, g in series(cases_doc["cases"]).items():
        src = g["src"]
        r_b0, rp, y = float(src["r_bore"]), float(src["r_peak"]), float(src["yr"])
        L1 = lame(1.0, r_b0, rp)
        conv = _num(src.get("conv_hub"))
        unconv = conv is not None and abs(conv) > CONV_LIM
        excl = unconv and src.get("calib_used") is False
        cw = sw.get(w)
        sc, La = scenarios(src, sorted(g["scales"], reverse=True), cw, tol)
        R, pw = _num(src.get("R_av_m")), _num(src.get("pitch_rad"))
        ball = None
        if La:
            Lp = {s: lame(s, r_b0, rp) for s in La}
            lows = [s for s in La if s < 1.0]
            Ls = {s: lame_avg(s, r_b0, rp, R, EXCL_K * r_b0, pw / 2.0) for s in La} if pw else None
            ball = dict(R_av_mm=_r(R * 1e3, 4), excl_mm=_r(EXCL_K * r_b0 * 1e3, 4), n_avg_elems=src.get("n_avg_elems"),
                        R_av_over_r_peak=_r(R / rp, 3), lame_avg={f"{s:g}": _r(v) for s, v in _sorted(La)},
                        dev_if_lame=_r(_fit(La, Lp, lows)[2]),
                        dev_if_lame_sector=_r(_fit(Ls, Lp, lows)[2]) if Ls else None,
                        note="оценка: точное поле Ламе тонкого диска, осреднённое по шару post3d (R_av вокруг пика, центроиды r > "
                             "2·r_отв), против множителя в точке; dev_if_lame_sector - шар срезан сектором (пик в середине сектора); "
                             "базовое поле и σ0,2 в шаре постоянны, в шаре base мало элементов - грубо")
        kh = None
        if cw and k_hub:
            kh = dict(k_yr_calib=cw.get("k_yr"), k_yr_raw=cw.get("k_yr_raw"), used=cw.get("used"), k_hub=k_hub,
                      dev_sets_k_hub=_r(k_hub / float(cw["k_yr"]) - 1.0) if cw.get("used") else None,
                      note="dev больше dev_sets_k_hub - замеренный k_yr колеса выше общего k_hub (k_hub_check changed; оценка)")
        exp_lame = sorted({sc[k]["verdict"] for k in sc if k.startswith("lame_")})
        expected = (("не решено: в источнике |conv| > %g (hub_unconverged) - сетка не сошлась%s" %
                     (CONV_LIM, "; колесо не в калибровке - справочно, в сводный вердикт не входит" if excl else ""))
                    if unconv else
                    f"при Ламе (точка, шар; conv(s < 1) = 0 или conv(1)) - {' / '.join(exp_lame)}; если отверстие не влияет - "
                    f"{sc['no_effect']['verdict']}")
        rows.append(dict(wheel=w, yr_s1=y, r_bore_mm=_r(r_b0 * 1e3, 4), r_peak_mm=_r(rp * 1e3, 4), r_peak_over_r_bore=_r(rp / r_b0, 4),
                         lame_s1=_r(L1), lame_calib=src.get("lame_calib"), calib_used=src.get("calib_used"), yr0_lame=_r(y / L1),
                         conv_hub_s1=conv, basis="base", units="сетка base (сырой yr ступицы, как калибровка и вердикт L3)",
                         double_sided=src.get("double_sided"), back_face=src.get("back_face"), expected=expected,
                         excluded_expected=excl, scenarios=sc, ball=ball, k_hub=kh,
                         pred={f"{s:g}": dict(lame=_r(lame(s, r_b0, rp)), yr=_r(y / L1 * lame(s, r_b0, rp)),
                                              drop_vs_s1=_r(lame(s, r_b0, rp) / L1 - 1.0),
                                              yr_ball=_r(y / La[1.0] * La[s]) if La else None)
                               for s in sorted(g["scales"], reverse=True)},
                         no_effect=dict(yr_all_s=y, dev=sc["no_effect"]["dev"], verdict=sc["no_effect"]["verdict"]),
                         note="если отверстие не влияет (yr(s) = yr(1)), отклонение ≈ L(1) − 1 - больше допуска: проверка различает; "
                              "pred - сетка base (yr - Ламе в точке, yr_ball - осреднение по шару, оценка)"))
    inc = [r["wheel"] for r in rows if not r["excluded_expected"]]
    keys = sorted(set.intersection(*[set(r["scenarios"]) for r in rows])) if rows else []
    agg = {k: aggregate([dict(verdict=r["scenarios"][k]["verdict"], excluded=r["scenarios"][k]["excluded"]) for r in rows]) for k in keys}
    return dict(title="Ожидание серии l3_lame до счёта (предсказание Ламе по числам исходного итога 3D, сетка base)", rule=RULE,
                scope=SCOPE, tol=tol, wheels=rows, aggregate_wheels=inc, aggregate_expected=agg,
                note="предсказание - оценка тонкого диска; пик ступицы при s < 1 - в той же области, что при s = 1 "
                     "(исключение 2·r_отв(s = 1)); r_пика при s < 1 может сместиться - check берёт свой r_пика, а смещение больше R_av "
                     "- «не решено»; все yr - сетка base; scenarios - исход по тому же правилу (wheel_verdict) при допущениях")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("check")
    a.add_argument("--results", required=True, help="слитый итог fea_mass merge (fea3d_results_l3_lame.json.gz)")
    a.add_argument("--cases", required=True)
    a.add_argument("--calib", default=CALIB, help="калибровка L1 v3.5 (пересчёт k_hub); 'none' - без пересчёта")
    a.add_argument("--out", default=None)
    a.add_argument("--tol", type=float, default=TOL)
    b = sub.add_parser("expect")
    b.add_argument("--cases", required=True)
    b.add_argument("--calib", default=CALIB)
    b.add_argument("--out", default=None)
    x = ap.parse_args(argv)
    cases_doc = _load(x.cases)
    cal = None if x.calib in (None, "", "none") else _load(x.calib)
    if x.cmd == "check":
        out = check(_load(x.results), cases_doc, _sha(x.cases), x.tol, cal)
        out.update(results=os.path.basename(x.results), results_sha256=_sha(x.results), cases=os.path.basename(x.cases))
    else:
        out = expect(cases_doc, calib=cal)
        out.update(cases=os.path.basename(x.cases), cases_sha256=_sha(x.cases))
    if cal is not None:
        out.update(calib=os.path.basename(x.calib), calib_sha256=_sha(x.calib))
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
        print(f"  дальше: {out['action']}")
    else:
        for r in out["wheels"]:
            print(f"  {r['wheel']}: L(1) {r['lame_s1']}, yr(1) {r['yr_s1']} -> " +
                  ", ".join(f"s {s}: {p['yr']}" for s, p in r["pred"].items()) + f" ({r['expected']})")
    return 0 if x.cmd == "expect" or out["verdict"] != "не решено" else 2


if __name__ == "__main__":
    sys.exit(main())
