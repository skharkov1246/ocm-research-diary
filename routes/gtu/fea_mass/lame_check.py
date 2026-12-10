#!/usr/bin/env python3
"""Проверка поправки Ламе калибровки L1 v3.5 по 3D-серии l3_lame (lame_series.py, вариант (b) l3_gate).

Поправка (routes/gtu/funnel/calib_l1_from_3d.py: ARTIFACTS bore_edge, lame_mises): сырой yr ступицы цельного колеса компрессора
(сетка base, ложное технологическое отверстие r_отв = geom3d core_bore_r1h·r1h) делится на множитель Ламе по Мизесу тонкого диска
L = √(1 + 3·(r_отв/r_пика)⁴) (1,058-1,089 у колёс калибровки). В 3D эту оценку не проверял никто. Серия l3_lame считает те же
колёса с отверстием s·r_отв (s = 1 - контроль воспроизведения, 0,5, 0,25); исключение пика и поле температур - как при s = 1
(fea_mass.run_part, bore_scale), поэтому пик ищется в той же области ступицы.

Два вопроса - раздельно (правило записано до счёта: lame_expect_l3_lame.json, поле lame_check файла задач, README серии; правка
10.12.2026 после проверки круга 3: сетка base недоразрешает градиент у отверстия, её ошибка в проверяемой точке - того же порядка,
что допуск 0,02, поэтому физику судит сетка fine, а калибровку - сетка base).
Ламе предсказывает yr(s) = yr_0·L(s), L(s) = √(1 + 3·(s·r_отв/r_пика(s))⁴), r_пика - точка yield_at. yr_0 по точкам s < 1 -
наименьшими квадратами через начало: Y_fit = Σ yr(s)·L(s) / Σ L(s)²; отклонение dev = Y_fit / (yr(1)/L(1)) − 1; замеренный множитель
отверстия factor_measured = yr(1)/Y_fit.
1. ФИЗИКА - верна ли зависимость Ламе? Опорная сетка - fine: yr_fine(s) = yr(s)·(1 + conv(s)) (conv = σ_fine/σ_base − 1 пика Мизеса
   ступицы, fea_mass._conv), dev_fine ≈ dev_base + mesh_term, mesh_term = средний conv(s < 1) − conv(1). Допуск колеса:
   TOL + |mesh_term| + |ball_fine| - |mesh_term| - замеренное расхождение сеток (ошибка поправки первого порядка того же порядка), а
   yr - среднее по шару post3d (R_av = 1,5·h_лопатки своего уровня; у fine шар FINE_RAV_K = 0,65 от base), и точное поле Ламе,
   осреднённое по шару fine, даёт dev = ball_fine (lame_avg, оценка). Предел |mesh_term| записан до счёта у каждого колеса:
   mesh_term_cap = |conv(1) источника| + CONV_REPRO_TOL; больше - не решено, допуск не расширяется (допуск колеса не больше
   TOL + mesh_term_cap + |ball_fine|). Подтверждена: |dev_fine| <= допуска И доля Ламе сетки fine (factor_fine − 1)/(L(1) − 1) в
   1 ± SHARE_BAND (fine показывает не меньше половины и не больше полутора влияний Ламе; доля - монотонная функция dev_fine).
   |dev_fine| > допуска - отвергнута. Не решено: в допуске, но доля fine вне 1 ± SHARE_BAND (допуск не отличает Ламе от частичного
   влияния); нет conv хоть при одном s; |conv| > CONV_PHYS хоть при одном s (поправка первого порядка на сетку не держит); conv(1) не
   воспроизвёл источник; |mesh_term| > mesh_term_cap; точка yield_at - не точка пика Мизеса хоть при одном s (conv относится к другой
   точке); допуск колеса не меньше отклонения при «отверстие не влияет» D_no = L(1)·ΣL(s)/ΣL(s)² − 1 (сетка не различает Ламе и
   «не влияет»); и все причины п. 2. Прежняя качественная сверка долей base и fine (BORE_MID / BORE_LO) снята: доля fine - функция
   доли base и conv (разность ≈ −mesh_term·L(1)/(L(1) − 1)), сверка была скрытым пределом |mesh_term| и немонотонной. Ламе верна, а
   |dev_base| > TOL - «Ламе верна; base недооценивает отверстие — в калибровку factor_measured base» (dev_base > 0; < 0 -
   переоценивает), а не «отвергнута».
2. КАЛИБРОВКА - что менять в калибровке L1? Всегда сетка base: калибровка L1 и вердикт L3 берут сырой yr 3D сетки base, поэтому
   множитель отверстия для них - factor_measured base. k_hub_check: k_yr колеса = k_yr_raw / factor_measured base; k_hub_l3raw
   (вариант c l3_gate) - сырое k_yr без множителя, серия его не меняет. Множитель base неприменим (и физика не решена): нет итога
   s = 1 или s < 1; r_отв серии не s·r_отв(1); пик «ступицы» на ободе; пик сместился (|r_пика(s) − r_пика(1)| > R_av или пик не на
   задней грани хоть у одного s - другая точка, не та, что правит калибровка); нет R_av; s = 1 не воспроизвёл исходный yr
   (REPRO_TOL); |conv| > CONV_LIM хоть у одного s (как hub_unconverged калибровки).
Колесо с |conv| > CONV_LIM, не вошедшее в калибровку (lame_src.calib_used false), в сводный вердикт не входит (excluded, справочно).
Сводный вердикт (физика) - по остальным: хоть одно «отвергнута» - отвергнута; все «подтверждена» - подтверждена; иначе не решено.
Область: односторонние цельные колёса компрессора с пиком ступицы на задней (свободной) грани; на двусторонние цельные колёса
(пик внутри металла у плоскости симметрии, l3_v33:r04_j3/comp1) исход серии не переносится.

Без AWS и ccx: читает слитый итог fea_mass merge и файл случаев серии. Все пороги - оценка.
  python3 lame_check.py expect --cases l3_lame/fea3d_cases_l3_lame.json --out l3_lame/lame_expect_l3_lame.json
  python3 lame_check.py check --results l3_lame/fea3d_results_l3_lame.json.gz --cases l3_lame/fea3d_cases_l3_lame.json \
      --calib ../funnel/l1_calib_3d.json --out l3_lame/lame_check_l3_lame.json
"""
import argparse
import functools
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

TOL = 0.02                 # основа допуска (задание серии); допуск колеса по физике - TOL + |mesh_term| + |ball_fine|
REPRO_TOL = 2e-3           # контроль s = 1: yr серии против исходного итога, отн. (десятая часть TOL; ccx и gmsh те же - оценка)
CONV_REPRO_TOL = 5e-3      # контроль s = 1 сетки fine: |conv серии − conv источника| (два допуска REPRO_TOL с запасом - оценка)
CONV_LIM = 0.15            # = calib_l1_from_3d.MESH_CONV_LIM: |conv| больше - сетка не сошлась (множитель base неприменим)
CONV_PHYS = 0.05           # физика: |conv| <= при каждом s - поправка первого порядка на сетку fine держит (оценка; задание круга 4)
FINE_RAV_K = 0.65          # R_av сетки fine / R_av base = k_blade fine / k_blade base (geom3d A levels; post3d R_av = 1,5·h_лопатки)
SHARE_BAND = 0.5           # подтверждение: доля Ламе сетки fine (factor_fine − 1)/(L(1) − 1) в 1 ± SHARE_BAND (задание: доля fine
                           # >= 0,5; верх 1,5 - симметрично). Доля fine - монотонная функция dev_fine (L(1)/(1 + dev_fine) = factor_fine),
                           # поэтому это предел на dev_fine, а не сверка сеток; доли base и fine вместе не сравниваются (замечание
                           # проверки: прежние BORE_MID/BORE_LO по двум сеткам - скрытый предел |mesh_term|, немонотонный)
RICH_K = (0.5, 1.0, 1.5)   # сценарии Ричардсона: при s = 1 ошиблись обе сетки, остаточная ошибка fine = k·conv(1) источника
RICH_SCAN = (0.0, 4.0, 0.05)  # перебор k в ожидании (от, до, шаг): k, до которого колесо подтверждает, и k первого «отвергнута»
RIM_LIM = 0.95            # = ARTIFACTS hub_rim: пик «ступицы» на ободе (r/r2 >= 0,95) правило ступицы не описывает
FACE_TOL = 1e-4            # пик на задней грани: |z_пика − z_back| <= 0,1 мм (итог округлён до 5 значащих цифр)
EXCL_K = 2.0               # исключение пика у отверстия = 2·r_отв(s = 1) (fea_mass.run_part) - нижняя граница шара осреднения
AVG_NR, AVG_NT = 3000, 600  # сетка квадратуры lame_avg по r и по углу (сходимость - тест)
VERDICTS = ("подтверждена", "отвергнута", "не решено")
READ_OK = "Ламе верна; base в допуске TOL — в калибровку factor_measured base (следствие для k_hub - calibration.k_hub_check)"
READ_UNDER = "Ламе верна; base недооценивает отверстие — в калибровку factor_measured base"
READ_OVER = "Ламе верна; base переоценивает отверстие — в калибровку factor_measured base"
READ_REJ = "Ламе неверна (сетка fine) — в калибровку factor_measured base вместо формулы"
READ_UND = "физика не решена (why) — множитель base в калибровку, только если calibration.applicable"
Q_PHYS = "физика: верна ли зависимость yr ступицы от радиуса отверстия по Ламе тонкого диска (опорная сетка - fine)"
Q_CAL = "калибровка: что менять в калибровке L1 v3.5 (множитель отверстия сетки base, k_hub_check)"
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
    return _lame_avg(float(s), float(r_bore), float(r_peak), float(R), float(excl), None if half_width is None else float(half_width))


@functools.lru_cache(maxsize=4096)
def _lame_avg(s, r_bore, r_peak, R, excl, half_width):
    """lame_avg с запоминанием (чистая функция чисел; перебор сценариев ожидания зовёт её с теми же числами)"""
    a = s * r_bore
    r, w = ball_weights(r_peak, R, excl, half_width)
    f = np.sqrt(1.0 + 3.0 * (a / np.maximum(r, a)) ** 4)
    return float(np.sum(w * f) / np.sum(w))


def _r(x, k=6):
    return float(f"{x:.{k}g}") if isinstance(x, float) and math.isfinite(x) else x


def _c(x):
    """число ожидания без шума округления (−2e-16 -> 0.0)"""
    return _r(round(x, 9) + 0.0) if isinstance(x, float) else x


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


def no_effect_dev(L, lows):
    """D_no: отклонение правила, если отверстие не влияет (yr от s не зависит) - L(1)·ΣL(s)/ΣL(s)² − 1"""
    return _fit({s: 1.0 for s in L}, L, lows)[2]


def share_of_dev(dev, L1):
    """доля Ламе (factor − 1)/(L(1) − 1) по отклонению правила: factor = yr(1)/Y_fit = L(1)/(1 + dev) - убывает с dev"""
    return (L1 / (1.0 + dev) - 1.0) / (L1 - 1.0)


def mesh_term_cap(src):
    """предел |mesh_term|, записанный до счёта: |conv(1) источника| + CONV_REPRO_TOL (None - conv источника нет)"""
    c = _num((src or {}).get("conv_hub"))
    return None if c is None else abs(c) + CONV_REPRO_TOL


def _sorted(d):
    return sorted(d.items(), reverse=True)


def _close(row, base_why, phys_why, ph=None):
    """вердикт физики и применимость множителя base: base_why - причины, при которых множитель base неприменим (и физика не
    решена), phys_why - только для физики; ph - итог подгонки по сетке fine (ref_verdict, допуск колеса) или None"""
    ph = dict(ph or {})
    why = list(base_why) + list(phys_why)
    ref = ph.get("ref_verdict")
    verdict = ref if (ref and not why) else "не решено"
    if verdict == "отвергнута":
        why = [f"|dev_fine| {abs(ph['dev']):.4f} > допуска колеса {ph['tol']:.4f}"]
    db, tol = row.get("dev_base"), row["tol"]
    if verdict == "подтверждена":
        reading = READ_UNDER if db > tol else READ_OVER if db < -tol else READ_OK
    else:
        reading = READ_REJ if verdict == "отвергнута" else READ_UND
    f = row.get("factor_measured")
    row["physics"] = dict(verdict=verdict, question=Q_PHYS, basis="fine (yr·(1 + conv))", **ph, why=why, reading=reading)
    row["calibration"] = dict(applicable=bool(not base_why and f is not None), basis="base", factor_measured=f, dev_base=db,
                              lame_s1=row.get("lame_s1"), bore_effect_ratio=row.get("bore_effect_ratio"),
                              base_within_tol=(abs(db) <= tol) if db is not None else None, why=list(base_why),
                              note="множитель отверстия сетки base: калибровка L1 и вердикт L3 берут сырой yr 3D сетки base")
    return dict(row, verdict=verdict, why=why, reading=reading)


def wheel_verdict(w, src, pts, tol=TOL):
    """вердикт одного колеса по точкам {s: point или None}: физика - сетка fine (yr·(1 + conv)) с допуском колеса TOL + |mesh_term| +
    |ball_fine|; калибровка - замеренный множитель сетки base"""
    row = dict(wheel=w, scales=sorted(pts, reverse=True), tol=tol, calib_used=src.get("calib_used"), excluded=False,
               points={f"{s:g}": p for s, p in _sorted(pts)}, basis=dict(physics="fine", calibration="base"))
    base_why, phys_why = [], []
    p1 = pts.get(1.0)
    lows = {s: p for s, p in pts.items() if s < 1.0 and p is not None}
    if p1 is None:
        base_why.append("нет итога s = 1 (контроль)")
    if not lows:
        base_why.append("нет итогов s < 1")
    if base_why:
        return _close(row, base_why, phys_why)
    allp = {1.0: p1, **lows}
    r_b0 = p1["r_bore"]
    rel = 1e-4                     # радиусы итога округлены до 5 значащих цифр (fea_mass._r)
    bad_ref = [f"{s:g}" for s, p in lows.items() if abs(p["r_bore_ref"] - r_b0) > rel * r_b0 or abs(p["r_bore"] - s * r_b0) > rel * r_b0
               or abs(p["scale"] - s) > 1e-9]
    if bad_ref:
        base_why.append(f"r_отв s < 1 не равен s·r_отв(1), r_отв(s = 1) другой или масштаб в meta сетки не s: s {bad_ref}")
    rim = [f"{s:g}" for s, p in _sorted(allp) if p["r_peak"] / p["r2"] >= RIM_LIM]
    if rim:
        base_why.append(f"пик «ступицы» на ободе (r/r2 >= {RIM_LIM:g}) у s {rim}")
    R_av = p1.get("R_av_m")
    moved = [] if R_av is None else [f"{s:g}" for s, p in _sorted(lows) if abs(p["r_peak"] - p1["r_peak"]) > R_av]
    off = [f"{s:g}" for s, p in _sorted(allp) if p.get("back_face") is False]
    unk = [f"{s:g}" for s, p in _sorted(allp) if p.get("back_face") is None]
    if R_av is None:
        base_why.append("нет R_av_m (радиус осреднения пика) у s = 1 - смещение пика и шар осреднения не проверить")
    if moved:
        base_why.append(f"пик сместился: |r_пика(s) − r_пика(1)| > R_av {R_av * 1e3:.2f} мм у s {moved} - другая точка, не та, что правит "
                        "калибровка; замеренный множитель не применять")
    if off:
        base_why.append(f"пик сместился с задней грани у s {off} - вне области серии; замеренный множитель не применять")
    if unk:
        base_why.append(f"нет z_back или z пика у s {unk} - грань пика не проверить")
    row["peak_moved"] = dict(r=moved, off_back_face=off, unknown_face=unk, R_av_m=R_av)
    y_src, c_src, c1 = _num(src.get("yr")), _num(src.get("conv_hub")), p1["conv_hub"]
    rp = dict(tol=REPRO_TOL)
    if y_src is not None:
        repro = p1["yr"] / y_src - 1.0
        rp.update(yr_series=p1["yr"], yr_source=y_src, rel=_r(repro), ok=abs(repro) <= REPRO_TOL)
        if abs(repro) > REPRO_TOL:
            base_why.append(f"контроль s = 1 не воспроизвёл исходный итог: yr {p1['yr']:.5g} против {y_src:.5g} ({repro:+.2e})")
    else:
        rp.update(ok=False)
        base_why.append("в lame_src нет yr источника - контроль s = 1 не проверить")
    if c_src is not None and c1 is not None:
        rp["conv"] = dict(series=c1, source=c_src, diff=_r(c1 - c_src), tol=CONV_REPRO_TOL, ok=abs(c1 - c_src) <= CONV_REPRO_TOL)
        if abs(c1 - c_src) > CONV_REPRO_TOL:
            phys_why.append(f"контроль s = 1 сетки fine не воспроизвёл исходный conv: {c1:+.4f} против {c_src:+.4f}")
    row["repro"] = rp
    convs = {s: p["conv_hub"] for s, p in allp.items()}
    unconv = [f"{s:g}" for s, c in _sorted(convs) if c is not None and abs(c) > CONV_LIM]
    wide = [f"{s:g}" for s, c in _sorted(convs) if c is not None and CONV_PHYS < abs(c) <= CONV_LIM]
    nocv = [f"{s:g}" for s, c in _sorted(convs) if c is None]
    if nocv:
        phys_why.append(f"нет conv (сетка fine) у s {nocv} - опорной сетки физики нет")
    if unconv:
        row["excluded"] = src.get("calib_used") is False
        base_why.append(f"сетка не сошлась: |conv| > {CONV_LIM:g} у s {unconv} (пики base и fine могут быть разными точками - точки пика fine "
                        "в итоге нет)" + ("; колесо не в калибровке (hub_unconverged) - справочно, в сводный вердикт не входит"
                                          if row["excluded"] else ""))
    if wide:
        phys_why.append(f"|conv| > {CONV_PHYS:g} у s {wide} - поправка первого порядка на сетку fine не держит, физику не судить")
    other_pt = [f"{s:g}" for s, p in _sorted(allp) if p.get("same_point") is False]
    if other_pt:
        phys_why.append(f"yield_at ≠ точка пика Мизеса (same_point false) у s {other_pt} - conv (пик Мизеса) к yr точки yield_at не "
                        "применим, физику не судить")
    row.update(conv_hub={f"{s:g}": c for s, c in _sorted(convs)}, unconverged=unconv, conv_wide=wide, other_point=other_pt,
               scope=dict(double_sided=p1.get("double_sided"), back_face={f"{s:g}": p.get("back_face") for s, p in _sorted(allp)}))
    if bad_ref:
        return _close(row, base_why, phys_why)
    L = {s: lame(s, r_b0, p["r_peak"]) for s, p in allp.items()}
    yb = {s: p["yr"] for s, p in allp.items()}
    y1, yfit, dev_b = _fit(yb, L, lows)
    f_b = yb[1.0] / yfit
    ber_b = (f_b - 1.0) / (L[1.0] - 1.0)
    d_no = no_effect_dev(L, lows)
    fine, mt = None, None
    if not nocv:
        yf = {s: p["yr"] * (1.0 + p["conv_hub"]) for s, p in allp.items()}
        f1, ffit, dev_f = _fit(yf, L, lows)
        f_f = yf[1.0] / ffit
        mt = sum(convs[s] for s in lows) / len(lows) - convs[1.0]
        ber_f = (f_f - 1.0) / (L[1.0] - 1.0)
        fine = dict(dev=_r(dev_f), yr0_from_s1=_r(f1), yr0_fit=_r(ffit), factor_measured=_r(f_f),
                    bore_effect_ratio=_r(ber_f), mesh_term=_r(mt),
                    note="yr·(1 + conv) - пик base, пересчитанный на сетку fine (верно, только если пики base и fine - одна точка и "
                         "yield_at - точка пика Мизеса); fine - опорная сетка физики, но не сошедшаяся (conv - разность двух сеток) и с "
                         "меньшим шаром осреднения (R_av ∝ h_лопатки уровня, FINE_RAV_K); dev_fine ≈ dev_base + mesh_term")
    avg, bb_f = None, None
    if R_av is not None:
        Rf = FINE_RAV_K * R_av
        La = {s: lame_avg(s, r_b0, p["r_peak"], R_av, EXCL_K * r_b0) for s, p in allp.items()}
        Lf = {s: lame_avg(s, r_b0, p["r_peak"], Rf, EXCL_K * r_b0) for s, p in allp.items()}
        bb_f = _fit(Lf, L, lows)[2]
        avg = dict(lame_avg_base={f"{s:g}": _r(v) for s, v in _sorted(La)}, lame_avg_fine={f"{s:g}": _r(v) for s, v in _sorted(Lf)},
                   dev_if_lame_base=_r(_fit(La, L, lows)[2]), dev_if_lame_fine=_r(bb_f), R_av_m=R_av, R_fine_m=_r(Rf),
                   fine_rav_k=FINE_RAV_K, excl_m=_r(EXCL_K * r_b0),
                   note="оценка: dev, который дало бы точное поле Ламе тонкого диска при осреднении yr по шару post3d сетки base (R_av) и "
                        "сетки fine (FINE_RAV_K·R_av) (lame_avg; плоское базовое поле, срез сектором не учтён); dev_if_lame_fine входит в "
                        "допуск физики, dev_if_lame_base - перетолкование калибровки (точечный множитель к осреднённому yr base)")
    per_s = {f"{s:g}": dict(yr=_r(p["yr"]), lame=_r(L[s]), yr0=_r(p["yr"] / L[s]), dev=_r(p["yr"] / L[s] / y1 - 1.0),
                            yr_fine=_r(p["yr"] * (1.0 + p["conv_hub"])) if p["conv_hub"] is not None else None,
                            r_peak_over_r_bore1=_r(p["r_peak"] / r_b0), n_avg_elems=p.get("n_avg_elems"), conv_hub=p["conv_hub"],
                            same_point=p["same_point"], back_face=p.get("back_face"), drop_vs_s1=_r(p["yr"] / yb[1.0] - 1.0))
             for s, p in _sorted(allp)}
    row.update(yr0_from_s1=_r(y1), yr0_fit=_r(yfit), dev_base=_r(dev_b), dev_fine=fine["dev"] if fine else None, lame_s1=_r(L[1.0]),
               factor_measured=_r(f_b), bore_effect_ratio=_r(ber_b), no_effect_dev=_r(d_no), per_s=per_s, fine=fine, avg=avg,
               note="factor_measured = yr(1)/yr_0 сетки base - замеренный 3D множитель ложного отверстия (против lame_s1), вход калибровки; "
                    "bore_effect_ratio = (factor_measured − 1)/(lame_s1 − 1): 1 - Ламе точно, 0 - отверстие не влияет; dev_base - сетка "
                    "base, dev_fine - сетка fine (физика)")
    ph = None
    if fine is not None and bb_f is not None:
        tol_w = tol + abs(mt) + abs(bb_f)
        cap = mesh_term_cap(src)
        in_band = abs(ber_f - 1.0) <= SHARE_BAND
        ref = "подтверждена" if abs(dev_f) <= tol_w else "отвергнута"
        ph = dict(dev=_r(dev_f), tol=_r(tol_w), tol_parts=dict(tol=tol, mesh_term_abs=_r(abs(mt)), ball_fine=_r(abs(bb_f))),
                  mesh_term_cap=_r(cap) if cap is not None else None,
                  tol_max=_r(tol + cap + abs(bb_f)) if cap is not None else None,
                  no_effect_dev=_r(d_no), margin=_r(d_no - tol_w), resolvable=tol_w < d_no,
                  share_fine=_r(ber_f), share_band=[1.0 - SHARE_BAND, 1.0 + SHARE_BAND], share_ok=in_band, ref_verdict=ref,
                  tol_rule="TOL + |mesh_term| + |ball_fine|, |mesh_term| <= mesh_term_cap (|conv(1) источника| + CONV_REPRO_TOL, до счёта) - "
                           "больше: не решено, допуск не расширяется; yr - среднее по шару fine (ball_fine - dev точного Ламе при "
                           "осреднении, оценка); подтверждение - ещё и доля Ламе fine в share_band; ref_verdict - по одному допуску")
        row["consistency"] = dict(bore_effect_base=_r(ber_b), bore_effect_fine=_r(ber_f), share_gap=_r(ber_f - ber_b),
                                  share_gap_from_mesh_term=_r(-mt * L[1.0] / (L[1.0] - 1.0)), mesh_term=_r(mt),
                                  mesh_term_cap=_r(cap) if cap is not None else None,
                                  ok=bool(cap is not None and abs(mt) <= cap),
                                  rule="расхождение сеток - через |mesh_term| <= mesh_term_cap (предел записан до счёта: |conv(1) "
                                       "источника| + CONV_REPRO_TOL). Доли base и fine справочно: разность ≈ −mesh_term·L(1)/(L(1) − 1), "
                                       "отдельной сверки долей нет (она не независима от mesh_term и немонотонна)")
        if cap is None:
            phys_why.append("в lame_src нет conv источника - предел |mesh_term| (|conv(1) источника| + CONV_REPRO_TOL) не задан")
        elif abs(mt) > cap:
            phys_why.append(f"|mesh_term| {abs(mt):.4f} больше предела, записанного до счёта, {cap:.4f} (|conv(1) источника| + "
                            f"{CONV_REPRO_TOL:g}) - сетки расходятся сильнее записанных сценариев; допуск колеса не расширяется")
        if tol_w >= d_no:
            phys_why.append(f"допуск колеса {tol_w:.4f} (TOL {tol:g} + |mesh_term| {abs(mt):.4f} + шар fine {abs(bb_f):.4f}) не меньше "
                            f"отклонения при «отверстие не влияет» {d_no:.4f} - сетка не различает Ламе и «не влияет»")
        if ref == "подтверждена" and not in_band:
            phys_why.append(f"доля Ламе сетки fine {ber_f:.2f} вне 1 ± {SHARE_BAND:g} - допуск колеса не отличает Ламе от частичного "
                            "влияния отверстия")
    return _close(row, base_why, phys_why, ph)


def aggregate(rows):
    """сводный вердикт физики: колёса excluded не входят; хоть одно «отвергнута» - отвергнута, все «подтверждена» - подтверждена;
    входящих колёс нет - не решено"""
    inc = [r for r in rows if not r.get("excluded")]
    if any(r["verdict"] == "отвергнута" for r in inc):
        return "отвергнута"
    if inc and all(r["verdict"] == "подтверждена" for r in inc):
        return "подтверждена"
    return "не решено"


def k_hub_check(rows, calib):
    """калибровка: пересчёт k_hub калибровки L1 v3.5 с замеренным множителем отверстия сетки base (оценка первого порядка): k_yr
    колеса калибровки = k_yr_raw/factor_measured base вместо k_yr_raw/L(1); новый k_hub - наибольшее из общего k_hub и этих k_yr.
    Колёса - вошедшие в калибровку (l3_gate.solid_wheels used) с применимым множителем base (calibration.applicable), при любом
    вердикте физики. k_hub_l3raw (вариант c) - сырое k_yr без множителя, серия его не меняет. c_th и классы не пересчитываются -
    changed = True: калибровку пересобрать (calib_l1_from_3d) с factor_measured base"""
    if not calib:
        return None
    g = calib.get("l3_gate") or {}
    sw = {x["wheel"]: x for x in g.get("solid_wheels") or []}
    k0, frm = float(calib["k_hub"]), calib.get("k_hub_from")
    best, best_from, out = k0, frm, []
    for r in rows:
        x, c = sw.get(r["wheel"]), r.get("calibration") or {}
        if not x or not x.get("used") or not c.get("applicable"):
            continue
        km = float(x["k_yr_raw"]) / float(c["factor_measured"])
        out.append(dict(wheel=r["wheel"], physics=r["verdict"], factor_calib=x["factor"], k_yr_calib=x["k_yr"],
                        factor_measured=c["factor_measured"], dev_base=c.get("dev_base"), k_yr_measured=_r(km, 5),
                        dev_sets_k_hub=_r(k0 / float(x["k_yr"]) - 1.0)))
        if km > best:
            best, best_from = km, r["wheel"]
    from_series = frm in sw and any(o["wheel"] == frm for o in out)
    l3raw = g.get("k_hub_l3raw")
    return dict(k_hub=k0, k_hub_from=frm, k_hub_measured=_r(best, 5), k_hub_measured_from=best_from,
                changed=bool(best_from != frm or from_series), from_series=from_series, wheels=out, basis="base",
                k_hub_l3raw=l3raw, k_hub_l3raw_changed=(False if l3raw is not None else None), l3_gate_decision=g.get("decision_code"),
                rule="k_yr = k_yr_raw / factor_measured сетки base (колёса калибровки с применимым множителем base, при любом вердикте "
                     "физики); k_hub = наибольшее из общего k_hub и их k_yr; колесо серии выше общего k_hub (или k_hub задаёт колесо "
                     "серии) - changed: калибровку пересобрать с factor_measured base; k_hub_l3raw - сырое k_yr, не меняется",
                note="оценка первого порядка: c_th, классы и прочие колёса не пересчитаны; dev_sets_k_hub - dev_base, выше которого "
                     "колесо задало бы k_hub (k_yr_measured ≈ k_yr_calib·(1 + dev_base))")


def action_physics(verdict):
    """что делать по вердикту физики"""
    if verdict == "подтверждена":
        return ("физика: поправка Ламе (тонкий диск) верна у односторонних цельных колёс с пиком на задней грани (сетка fine, допуск "
                "колеса); вариант a l3_gate (общий k_hub у цельных колёс) обоснован физикой - смягчение c -> a возможно, поправка base - "
                "factor_measured base, не формула; двусторонние цельные колёса не проверены")
    if verdict == "отвергнута":
        return ("физика: yr ступицы зависит от отверстия не по Ламе (сетка fine) - формулу Ламе в калибровке и в reverdict_l3_solid "
                "заменить замеренным множителем base; вариант c l3_gate остаётся")
    return "физика: не решено - разбор по why колеса (excluded - справочно); вариант c l3_gate остаётся"


def action_calib(verdict, kh):
    """что делать с калибровкой: всегда по factor_measured сетки base (k_hub_check)"""
    if kh is None:
        return "калибровка: k_hub_check не выполнен (нет --calib) - выполнить"
    if not kh["wheels"]:
        return "калибровка: применимого множителя base нет ни у одного колеса калибровки - калибровку не менять"
    keep = f"k_hub_l3raw {kh['k_hub_l3raw']} (вариант c) не меняется - сырое k_yr без множителя"
    if kh["changed"]:
        return (f"калибровка: с factor_measured base k_hub {kh['k_hub']} -> {kh['k_hub_measured']} ({kh['k_hub_measured_from']}) - "
                f"пересобрать калибровку (calib_l1_from_3d) с factor_measured base вместо формулы у колёс серии; {keep}")
    if verdict == "отвергнута":
        return (f"калибровка: с factor_measured base k_hub не меняется ({kh['k_hub']}), но формула Ламе неверна - пересобрать калибровку "
                f"(c_th, классы) с factor_measured base; {keep}")
    return f"калибровка: с factor_measured base k_hub не меняется ({kh['k_hub']}) - не пересобирать; {keep}"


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
    ap, ac = action_physics(verdict), action_calib(verdict, kh)
    exc = [r["wheel"] for r in rows if r.get("excluded")]
    return dict(title="Проверка поправки Ламе (L1 v3.5, ARTIFACTS bore_edge) по 3D-серии l3_lame", verdict=verdict, counts=n, excluded=exc,
                physics=dict(question=Q_PHYS, verdict=verdict, counts=n, excluded=exc, rule=RULE_PHYSICS, action=ap),
                calibration=dict(question=Q_CAL, basis="base", k_hub_check=kh, rule=RULE_CALIB, action=ac),
                action=f"{ap} || {ac}", rule=RULE, scope=SCOPE, tol=tol, conv_phys=CONV_PHYS, fine_rav_k=FINE_RAV_K,
                repro_tol=REPRO_TOL, conv_repro_tol=CONV_REPRO_TOL, conv_lim=CONV_LIM, share_band=SHARE_BAND,
                mesh_term_cap_rule=MT_CAP_RULE, rim_lim=RIM_LIM, wheels=rows, code_sha_results=results.get("code_sha"), cases_sha256=cases_sha)


MT_CAP_RULE = (f"|mesh_term| <= |conv(1) источника| + {CONV_REPRO_TOL:g} (предел записан до счёта у каждого колеса, lame_expect "
               "wheels[].tol_wheel.mesh_term_cap); больше - физика не решена, допуск колеса не расширяется")
RULE_PHYSICS = (
    "Физика (опорная сетка fine): Ламе yr(s) = yr_0·√(1 + 3·(s·r_отв/r_пика(s))⁴), r_пика - точка yield_at; yr_0 по s < 1 (наименьшие "
    "квадраты через начало) против yr(1)/L(1); yr fine = yr base·(1 + conv), dev_fine ≈ dev_base + mesh_term (mesh_term = средний "
    f"conv(s < 1) − conv(1)). Допуск колеса = {TOL:g} + |mesh_term| + |ball_fine| (ball_fine - dev точного Ламе при осреднении по шару "
    f"fine R = {FINE_RAV_K:g}·R_av, lame_avg, оценка); {MT_CAP_RULE}. Подтверждена: |dev_fine| <= допуска и доля Ламе сетки fine "
    f"(factor_fine − 1)/(L(1) − 1) в 1 ± {SHARE_BAND:g}; |dev_fine| > допуска - отвергнута. Не решено: в допуске, но доля fine вне "
    f"1 ± {SHARE_BAND:g}; |conv| > {CONV_PHYS:g} хоть у одного s; нет conv; conv(1) не воспроизвёл источник ({CONV_REPRO_TOL:g} абс.); "
    "|mesh_term| больше предела; yield_at - не точка пика Мизеса хоть у одного s (same_point false); допуск колеса не меньше "
    "отклонения при «отверстие не влияет» D_no = L(1)·ΣL/ΣL² − 1; и любая причина калибровки. Доли base и fine вместе не сравниваются "
    f"(их разность ≈ −mesh_term·L(1)/(L(1) − 1) - уже в пределе mesh_term). Ламе верна, а |dev_base| > {TOL:g} - «Ламе верна; base "
    "недооценивает (переоценивает) отверстие — в калибровку factor_measured base», не «отвергнута». Сводный: колёса excluded (|conv| > "
    f"{CONV_LIM:g} и не в калибровке) не входят; хоть одно отвергает - отвергнута; все подтверждают - подтверждена; иначе не решено. "
    "Область - односторонние цельные колёса с пиком на задней грани")
RULE_CALIB = (
    "Калибровка (сетка base, всегда): factor_measured = yr(1)/yr_0 сетки base; k_hub_check: k_yr = k_yr_raw / factor_measured base у "
    "колёс калибровки с применимым множителем при любом вердикте физики; колесо выше общего k_hub - калибровку пересобрать с "
    "factor_measured base (и при «отвергнута» - тоже); k_hub_l3raw (вариант c) - сырое k_yr, не меняется. Множитель неприменим: нет "
    f"итога s = 1 или s < 1, r_отв не тот, пик на ободе (r/r2 >= {RIM_LIM:g}), пик сместился (|Δr_пика| > R_av или не на задней грани), "
    f"нет R_av, s = 1 не воспроизвёл источник (yr {REPRO_TOL:g} отн.), |conv| > {CONV_LIM:g} хоть у одного s")
RULE = RULE_PHYSICS + ". " + RULE_CALIB

# сценарии ожидания (до счёта): Ламе верна - ожидается «подтверждена»; отверстие не влияет - «отвергнута». Семейство Ричардсона
# (rich_*): при s = 1 ошиблись обе сетки, остаточная ошибка fine = k·conv(1) источника (k из RICH_K), при s < 1 ошибки нет
RICH = tuple(f"rich_{fam}_k{round(10 * k):02d}" for fam in ("point", "ball") for k in RICH_K)
LAME_TRUE = ("base_lame_point", "base_lame_point_conv_const", "base_lame_ball", "fine_lame_point", "fine_lame_ball", "own_ball") + RICH
NO_EFFECT = ("no_effect", "no_effect_base_under")
SCENARIOS = dict(
    base_lame_point="сетка base следует Ламе в точке; conv(1) источника, conv(s < 1) = 0 (ошибка base у отверстия уходит вместе с ним; "
                    "сетка fine выше Ламе на conv(1))",
    base_lame_point_conv_const="сетка base следует Ламе в точке; conv(s) = conv(1) у всех s (ошибка сетки от отверстия не зависит)",
    base_lame_ball="сетка base следует Ламе, осреднённому по шару base (R_av); conv как у base_lame_point",
    fine_lame_point="сетка fine (сошедшаяся) следует Ламе в точке; base(1) = fine(1)/(1 + conv(1) источника) - base недоразрешает "
                    "отверстие при s = 1; conv(s < 1) = 0",
    fine_lame_ball="сетка fine следует Ламе, осреднённому по шару fine (R = 0,65·R_av); base(1) = fine(1)/(1 + conv(1)); conv(s < 1) = 0",
    own_ball="пиковое поле - точно Ламе; каждая сетка осредняет по своему шару (fine R = 0,65·R_av, base R_av); base при s = 1 "
             "недоразрешает отверстие на conv(1) источника; conv(s < 1) = lame_avg fine / lame_avg base − 1",
    **{f"rich_{fam}_k{round(10 * k):02d}": (
        f"Ричардсон: поле - Ламе {'в точке' if fam == 'point' else 'по шару fine (0,65·R_av)'}; при s = 1 ошиблись обе сетки - fine "
        f"ниже точного на {k:g}·conv(1) источника, base ниже fine на conv(1) (base(1) = fine(1)/(1 + conv(1))); при s < 1 ошибки нет, "
        "conv(s < 1) = 0") for fam in ("point", "ball") for k in RICH_K},
    no_effect="отверстие не влияет: yr base от s не зависит, conv(s) = conv(1)",
    no_effect_base_under="отверстие не влияет: yr fine от s не зависит; base при s = 1 недоразрешает на conv(1), conv(s < 1) = 0")


def _synth(src, s, yr, conv):
    """точка итога по числам источника (для ожидания до счёта): пик в той же точке, отверстие s·r_отв"""
    r_b0 = float(src["r_bore"])
    return dict(yr=yr, r_peak=float(src["r_peak"]), z_peak=src.get("z_peak"), r_vm=src.get("r_vm"), same_point=src.get("same_point") is not False,
                n_avg_elems=src.get("n_avg_elems"), R_av_m=_num(src.get("R_av_m")), pitch_rad=_num(src.get("pitch_rad")),
                r_bore=s * r_b0, r_bore_ref=r_b0, scale=s, r2=float(src["r2"]), n_nodes=None, double_sided=src.get("double_sided"),
                z_back=src.get("z_back"), back_face=src.get("back_face"), conv_hub=conv, n_nodes_fine=None, excl_r=None, own_yr=None,
                own_r_peak=None)


def rich_points(src, scales, k, fam="point"):
    """сценарий Ричардсона: поле - Ламе (fam point - в точке, ball - по шару fine); при s = 1 fine ниже точного на k·conv(1), base ниже
    fine на conv(1) (base(1) = yr источника, контроль s = 1 проходит); при s < 1 ошибки нет, conv = 0. None - нет шара для ball"""
    r_b0, rp, y = float(src["r_bore"]), float(src["r_peak"]), float(src["yr"])
    c1 = _num(src.get("conv_hub"))
    c1 = 0.0 if c1 is None else c1
    R = _num(src.get("R_av_m"))
    if fam == "point":
        F = {s: lame(s, r_b0, rp) for s in scales}
    elif R:
        F = {s: lame_avg(s, r_b0, rp, FINE_RAV_K * R, EXCL_K * r_b0) for s in scales}
    else:
        return None
    y_true1 = y * (1.0 + c1) / (1.0 - k * c1)
    return ({s: (y if s == 1.0 else y_true1 / F[1.0] * F[s]) for s in scales}, {s: (c1 if s == 1.0 else 0.0) for s in scales})


def scenario_points(src, scales):
    """числа сценариев ожидания: {сценарий: ({s: yr base}, {s: conv})}; yr base(1) = yr источника у всех (контроль s = 1 проходит),
    conv(1) = conv источника"""
    r_b0, rp, y = float(src["r_bore"]), float(src["r_peak"]), float(src["yr"])
    c1 = _num(src.get("conv_hub"))
    c1 = 0.0 if c1 is None else c1
    R = _num(src.get("R_av_m"))
    L = {s: lame(s, r_b0, rp) for s in scales}
    c0 = {s: (c1 if s == 1.0 else 0.0) for s in scales}
    hyp = dict(base_lame_point=({s: y / L[1.0] * L[s] for s in scales}, c0),
               base_lame_point_conv_const=({s: y / L[1.0] * L[s] for s in scales}, {s: c1 for s in scales}))
    yf1 = y * (1.0 + c1)
    hyp["fine_lame_point"] = ({s: (y if s == 1.0 else yf1 / L[1.0] * L[s]) for s in scales}, c0)
    if R:
        La = {s: lame_avg(s, r_b0, rp, R, EXCL_K * r_b0) for s in scales}
        Lf = {s: lame_avg(s, r_b0, rp, FINE_RAV_K * R, EXCL_K * r_b0) for s in scales}
        hyp["base_lame_ball"] = ({s: y / La[1.0] * La[s] for s in scales}, c0)
        hyp["fine_lame_ball"] = ({s: (y if s == 1.0 else yf1 / Lf[1.0] * Lf[s]) for s in scales}, c0)
        fo = {s: yf1 / Lf[1.0] * Lf[s] for s in scales}
        bo = {s: (y if s == 1.0 else fo[s] * La[s] / Lf[s]) for s in scales}
        hyp["own_ball"] = (bo, {s: (c1 if s == 1.0 else fo[s] / bo[s] - 1.0) for s in scales})
    for fam in ("point", "ball"):
        for k in RICH_K:
            pts = rich_points(src, scales, k, fam)
            if pts is not None:
                hyp[f"rich_{fam}_k{round(10 * k):02d}"] = pts
    hyp["no_effect"] = ({s: y for s in scales}, {s: c1 for s in scales})
    hyp["no_effect_base_under"] = ({s: (y if s == 1.0 else yf1) for s in scales}, c0)
    return {k: hyp[k] for k in LAME_TRUE + NO_EFFECT if k in hyp}


_ORDER = {"подтверждена": 0, "не решено": 1, "отвергнута": 2}


def rich_scan(w, src, scales, tol=TOL, fam="point", grid=RICH_SCAN):
    """перебор семейства Ричардсона по k (остаточная ошибка fine при s = 1 = k·conv(1)): вердикты физики по сетке k, наибольший k,
    до которого колесо подтверждает (все k' <= k), первый k «не решено» и первый «отвергнута»; монотонность последовательности
    подтверждена -> не решено -> отвергнута"""
    lo, hi, st = grid
    ks = [round(lo + i * st, 6) for i in range(int(round((hi - lo) / st)) + 1)]
    seq = []
    for k in ks:
        pts = rich_points(src, scales, k, fam)
        if pts is None:
            return None
        ys, cs = pts
        seq.append(wheel_verdict(w, src, {s: _synth(src, s, ys[s], cs[s]) for s in scales}, tol)["verdict"])
    conf = None
    for k, v in zip(ks, seq):
        if v != "подтверждена":
            break
        conf = k
    first = lambda v: next((k for k, x in zip(ks, seq) if x == v), None)   # noqa: E731
    return dict(family=fam, grid=list(grid), k_confirm_max=conf, k_first_undecided=first("не решено"), k_first_rejected=first("отвергнута"),
                monotone=all(_ORDER[a] <= _ORDER[b] for a, b in zip(seq, seq[1:])),
                note="k - остаточная ошибка сетки fine при s = 1 в долях conv(1) источника (base ниже fine на conv(1), при s < 1 ошибки "
                     "нет); при Ламе колесо подтверждает до k_confirm_max, «отвергнута» при Ламе - с k_first_rejected (оценка)")


def expect(cases_doc, tol=TOL, calib=None):
    """предсказание до счёта по числам исходного итога (lame_src, сетка base): r_пика не меняется с s (исключение пика - как при
    s = 1); исход колеса и серии по правилу (wheel_verdict, k_hub_check) при сценариях SCENARIOS; допуск колеса и различимость"""
    sw = {x["wheel"]: x for x in ((calib or {}).get("l3_gate") or {}).get("solid_wheels") or []}
    k_hub = float(calib["k_hub"]) if calib else None
    rows, per_sc = [], {}
    for w, g in series(cases_doc["cases"]).items():
        src = g["src"]
        scales = sorted(g["scales"], reverse=True)
        lows = [s for s in scales if s < 1.0]
        r_b0, rp, y = float(src["r_bore"]), float(src["r_peak"]), float(src["yr"])
        L = {s: lame(s, r_b0, rp) for s in scales}
        conv = _num(src.get("conv_hub"))
        unconv = conv is not None and abs(conv) > CONV_LIM
        excl = unconv and src.get("calib_used") is False
        cw = sw.get(w)
        sc = {}
        for k, (ys, cs) in scenario_points(src, scales).items():
            r = wheel_verdict(w, src, {s: _synth(src, s, ys[s], cs[s]) for s in scales}, tol)
            per_sc.setdefault(k, []).append(r)
            ph, cal = r["physics"], r["calibration"]
            sc[k] = dict(verdict=r["verdict"], dev_fine=_c(ph.get("dev")), dev_base=_c(r.get("dev_base")),
                         mesh_term=_c((r.get("fine") or {}).get("mesh_term")), tol_wheel=_c(ph.get("tol")), resolvable=ph.get("resolvable"),
                         reading=r["reading"], excluded=r["excluded"], why=r.get("why") or [], factor_measured_base=cal.get("factor_measured"),
                         bore_effect_base=_c(r.get("bore_effect_ratio")), bore_effect_fine=_c((r.get("fine") or {}).get("bore_effect_ratio")),
                         mesh_term_cap=_c(ph.get("mesh_term_cap")),
                         yr={f"{s:g}": _r(ys[s]) for s in scales}, conv={f"{s:g}": _c(cs[s]) for s in scales})
            if cw and cw.get("used") and cal.get("applicable"):
                km = float(cw["k_yr_raw"]) / float(cal["factor_measured"])
                sc[k].update(k_yr_measured=_r(km, 5), k_hub_changes=(km > k_hub) if k_hub else None)
        R, pw = _num(src.get("R_av_m")), _num(src.get("pitch_rad"))
        ball = None
        bb_f = None
        if R:
            La = {s: lame_avg(s, r_b0, rp, R, EXCL_K * r_b0) for s in scales}
            Lf = {s: lame_avg(s, r_b0, rp, FINE_RAV_K * R, EXCL_K * r_b0) for s in scales}
            Ls = {s: lame_avg(s, r_b0, rp, R, EXCL_K * r_b0, pw / 2.0) for s in scales} if pw else None
            bb_f = _fit(Lf, L, lows)[2]
            ball = dict(R_av_mm=_r(R * 1e3, 4), R_fine_mm=_r(FINE_RAV_K * R * 1e3, 4), excl_mm=_r(EXCL_K * r_b0 * 1e3, 4),
                        n_avg_elems=src.get("n_avg_elems"), R_av_over_r_peak=_r(R / rp, 3), lame_avg={f"{s:g}": _r(v) for s, v in _sorted(La)},
                        lame_avg_fine={f"{s:g}": _r(v) for s, v in _sorted(Lf)}, dev_if_lame=_r(_fit(La, L, lows)[2]),
                        dev_if_lame_fine=_r(bb_f), dev_if_lame_sector=_r(_fit(Ls, L, lows)[2]) if Ls else None,
                        note="оценка: точное поле Ламе тонкого диска, осреднённое по шару post3d (R_av вокруг пика base; fine - "
                             f"{FINE_RAV_K:g}·R_av; центроиды r > 2·r_отв), против множителя в точке; dev_if_lame_fine входит в допуск "
                             "физики; dev_if_lame_sector - шар base срезан сектором; базовое поле и σ0,2 в шаре постоянны, в шаре base "
                             "мало элементов - грубо")
        d_no = no_effect_dev(L, lows)
        tol_pre = None
        cap = mesh_term_cap(src)
        if bb_f is not None and cap is not None:
            lo, hi = tol + abs(bb_f), tol + cap + abs(bb_f)
            sh = [max(1.0 - SHARE_BAND, share_of_dev(hi, L[1.0])), min(1.0 + SHARE_BAND, share_of_dev(-hi, L[1.0]))]
            sh0 = [max(1.0 - SHARE_BAND, share_of_dev(lo, L[1.0])), min(1.0 + SHARE_BAND, share_of_dev(-lo, L[1.0]))]
            tol_pre = dict(rule=f"{tol:g} + |mesh_term| + |ball_fine|, |mesh_term| <= mesh_term_cap = |conv(1) источника| + "
                                f"{CONV_REPRO_TOL:g} = {cap:.4f} (больше - не решено; mesh_term 0, если ошибка сетки от отверстия не зависит; "
                                f"≈ −conv(1) = {-conv:+.4f}, если base при s < 1 разрешает отверстие, а при s = 1 - нет)",
                           ball_fine=_r(abs(bb_f)), mesh_term_cap=_r(cap), range=[_r(lo), _r(hi)], no_effect_dev=_r(d_no),
                           margin_min=_r(d_no - hi), share_band=[1.0 - SHARE_BAND, 1.0 + SHARE_BAND],
                           confirm_share=[_r(sh[0], 3), _r(sh[1], 3)], confirm_share_mesh_term0=[_r(sh0[0], 3), _r(sh0[1], 3)],
                           share_no_effect=_r(share_of_dev(d_no, L[1.0]), 3),
                           note="различимость (правило, а не оценка): подтверждённое колесо показывает на сетке fine долю Ламе в "
                                "confirm_share (при наибольшем допуске; при mesh_term 0 - confirm_share_mesh_term0) - не меньше половины и не "
                                "больше полутора влияний Ламе; «отверстие не влияет» (доля share_no_effect) отвергается, пока допуск < D_no; "
                                "«половина Ламе» лежит на краю - от Ламе не отличается")
        exp_true = sorted({sc[k]["verdict"] for k in LAME_TRUE if k in sc}, key=_ORDER.get)
        exp_no = sorted({sc[k]["verdict"] for k in NO_EFFECT if k in sc}, key=_ORDER.get)
        und = [k for k in LAME_TRUE if k in sc and sc[k]["verdict"] != "подтверждена"]
        false_rej = [k for k in LAME_TRUE if k in sc and sc[k]["verdict"] == "отвергнута"]
        decidable = exp_true == ["подтверждена"] and exp_no == ["отвергнута"]
        rich = None if unconv else {fam: rich_scan(w, src, scales, tol, fam) for fam in ("point", "ball")}
        if unconv:
            expected = ("не решено: в источнике |conv| > %g (hub_unconverged) - сетка не сошлась%s" %
                        (CONV_LIM, "; колесо не в калибровке - справочно, в сводный вердикт не входит" if excl else ""))
        elif decidable:
            expected = f"физика: при Ламе ({len([k for k in LAME_TRUE if k in sc])} сценариев) - подтверждена; если отверстие не влияет - отвергнута"
        else:
            expected = (f"не решено априори: при Ламе в сценариях {', '.join(und)} - {' / '.join(sorted({sc[k]['verdict'] for k in und}, key=_ORDER.get))}"
                        f" (в остальных - подтверждена), без влияния отверстия - {' / '.join(exp_no)}"
                        + (f"; ЛОЖНОЕ «отвергнута» при Ламе: {', '.join(false_rej)}" if false_rej else "")
                        + " - при этих сценариях колесо не подтверждает, хотя Ламе верна (сила проверки, а не ложное подтверждение)")
        kh = None
        if cw and k_hub:
            kh = dict(k_yr_calib=cw.get("k_yr"), k_yr_raw=cw.get("k_yr_raw"), used=cw.get("used"), k_hub=k_hub,
                      dev_sets_k_hub=_r(k_hub / float(cw["k_yr"]) - 1.0) if cw.get("used") else None,
                      note="dev_base больше dev_sets_k_hub - замеренный k_yr колеса (множитель base) выше общего k_hub (k_hub_check "
                           "changed; оценка)")
        rows.append(dict(wheel=w, yr_s1=y, r_bore_mm=_r(r_b0 * 1e3, 4), r_peak_mm=_r(rp * 1e3, 4), r_peak_over_r_bore=_r(rp / r_b0, 4),
                         lame_s1=_r(L[1.0]), lame_calib=src.get("lame_calib"), calib_used=src.get("calib_used"), yr0_lame=_r(y / L[1.0]),
                         conv_hub_s1=conv, basis=dict(physics="fine", calibration="base"),
                         units="yr - сетка base (сырой yr ступицы, как калибровка и вердикт L3); физика - yr·(1 + conv)",
                         double_sided=src.get("double_sided"), back_face=src.get("back_face"), expected=expected,
                         decidable=decidable and not unconv, a_priori=None if (decidable and not unconv) else "не решено",
                         undecided_lame_true=und, false_reject_lame_true=false_rej, richardson=rich,
                         excluded_expected=excl, scenarios=sc, ball=ball, tol_wheel=tol_pre, k_hub=kh,
                         pred={f"{s:g}": dict(lame=_r(L[s]), yr=_r(y / L[1.0] * L[s]), drop_vs_s1=_r(L[s] / L[1.0] - 1.0),
                                              yr_ball=_r(sc["base_lame_ball"]["yr"][f"{s:g}"]) if "base_lame_ball" in sc else None)
                               for s in scales},
                         no_effect=dict(yr_all_s=y, dev=sc["no_effect"]["dev_fine"], verdict=sc["no_effect"]["verdict"]),
                         note="pred - сетка base, если она следует Ламе (yr - в точке, yr_ball - осреднение по шару base, оценка); "
                              "сценарии - исход того же правила на числах источника"))
    inc = [r["wheel"] for r in rows if not r["excluded_expected"]]
    agg = {k: aggregate([dict(verdict=r["verdict"], excluded=r["excluded"]) for r in v]) for k, v in per_sc.items()
           if len(v) == len(rows)}
    cal = {}
    if calib:
        for k, v in per_sc.items():
            kh = k_hub_check(v, calib)
            cal[k] = dict(k_hub_changed=kh["changed"], k_hub_measured=kh["k_hub_measured"], k_hub_measured_from=kh["k_hub_measured_from"],
                          k_hub_l3raw_changed=kh["k_hub_l3raw_changed"])
    return dict(title="Ожидание серии l3_lame до счёта (предсказание Ламе по числам исходного итога 3D)", rule=RULE,
                rule_physics=RULE_PHYSICS, rule_calibration=RULE_CALIB, scope=SCOPE, tol=tol, conv_phys=CONV_PHYS, fine_rav_k=FINE_RAV_K,
                share_band=SHARE_BAND, mesh_term_cap_rule=MT_CAP_RULE, rich_k=list(RICH_K), scenarios=SCENARIOS,
                lame_true=list(LAME_TRUE), no_effect=list(NO_EFFECT), richardson=list(RICH),
                wheels=rows, aggregate_wheels=inc, aggregate_expected=dict(sorted(agg.items())),
                a_priori_undecided=[r["wheel"] for r in rows if r["a_priori"] and not r["excluded_expected"]],
                calibration_expected=dict(sorted(cal.items())) if calib else None,
                note="предсказание - оценка тонкого диска; пик ступицы при s < 1 - в той же области, что при s = 1 (исключение "
                     "2·r_отв(s = 1)); r_пика при s < 1 может сместиться - check берёт свой r_пика, а смещение больше R_av - «не решено»; "
                     "aggregate_expected - вердикт физики по сценарию; calibration_expected - k_hub_check по множителю base в сценарии")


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
        print(f"физика (Ламе): {out['verdict']} ({out['counts']}; вне сводного: {out['excluded']})")
        for r in out["wheels"]:
            ph = r["physics"]
            print(f"  {r['wheel']}: {r['verdict']}" + (f", dev_fine {ph['dev']:+.4f} при допуске {ph['tol']:.4f}" if "tol" in ph else "")
                  + (f"; base: dev {r['dev_base']:+.4f}, множитель {r['factor_measured']} против Ламе {r['lame_s1']}" if r.get("dev_base") is not None else "")
                  + f" - {r['reading']}" + (f" - {'; '.join(r['why'])}" if r.get("why") else ""))
        print(f"  дальше: {out['action']}")
    else:
        for r in out["wheels"]:
            print(f"  {r['wheel']}: L(1) {r['lame_s1']}, yr(1) {r['yr_s1']} -> " +
                  ", ".join(f"s {s}: {p['yr']}" for s, p in r["pred"].items()) + f" ({r['expected']})")
    return 0 if x.cmd == "expect" or out["verdict"] != "не решено" else 2


if __name__ == "__main__":
    sys.exit(main())
