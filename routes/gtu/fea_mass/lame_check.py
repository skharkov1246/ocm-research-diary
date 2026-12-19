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
   mesh_term_cap = |conv(1) источника| + MT_NOISE (две σ шума перестроения сетки mesh_term, NOISE_SIGMA - оценка по парам v33/v34,
   remesh_evidence); больше - не решено, допуск не расширяется. Подтверждена: |dev_fine| <= допуска И доля Ламе сетки fine
   (factor_fine − 1)/(L(1) − 1) в 1 ± SHARE_BAND (подтверждение в полосе, а не «Ламе точно»). |dev_fine| > допуска - отвергнута,
   кроме полосы Ричардсона: на стороне conv(1) источника (недоразрешение fine при s = 1 сдвигает dev_fine туда же) до допуск +
   (K_MAX − 1)·|conv(1)| - не решено (K_MAX = r^p/(1 − r^p) при r = h_fine/h_base 0,73, p 1). Не решено: в допуске, но доля fine вне
   1 ± SHARE_BAND; в полосе Ричардсона; нет итога хоть одного s < 1 серии; нет conv хоть при одном s; |conv| > CONV_PHYS хоть при одном
   s; conv(1) не воспроизвёл источник; |mesh_term| > mesh_term_cap; точка yield_at - не точка пика Мизеса хоть при одном s; допуск
   колеса не меньше отклонения при «отверстие не влияет» D_no = L(1)·ΣL(s)/ΣL(s)² − 1; и все причины п. 2. Ламе верна, а
   |dev_base| > TOL - «Ламе верна; base недооценивает отверстие — в калибровку factor_measured base» (dev_base > 0; < 0 -
   переоценивает), а не «отвергнута». Смягчение c -> a l3_gate - только если доля fine каждого колеса в 1 ± TOL/(L_max − 1)
   (soften_check): полоса 1 ± SHARE_BAND допускает ошибку формулы у колёс вне серии до SHARE_BAND·(L − 1) = 2,9-4,4 %.
2. КАЛИБРОВКА - что менять в калибровке L1? Всегда сетка base: калибровка L1 и вердикт L3 берут сырой yr 3D сетки base, поэтому
   множитель отверстия для них - factor_measured base. k_hub_check: k_yr колеса = k_yr_raw / factor_measured base; вариант c l3_gate
   (в силе): k_hub_l3raw - сырое k_yr, верхняя граница только при множителе base >= 1 - колесо с factor_measured base < 1 или
   k_yr > k_hub_l3raw - «вариант c не консервативен — пересобрать l3raw_solid». Множитель base неприменим (и физика не решена): нет
   итога s = 1 или ни одного s < 1; r_отв серии не s·r_отв(1); пик «ступицы» на ободе; пик сместился (|r_пика(s) − r_пика(1)| > R_av
   или пик не на задней грани хоть у одного s - другая точка, не та, что правит калибровка); нет z_back или z пика; нет R_av; s = 1 не
   воспроизвёл исходный yr (REPRO_TOL); |conv| > CONV_LIM хоть у одного s (как hub_unconverged калибровки).
Ожидание до счёта (expect): сценарии без шума (Ламе верна - базовые и Ричардсон с k из r и p; «не влияет») и миры с шумом
перестроения сетки (NOISE_SIGMAS, доли вердиктов). Правило закреплено: lame_expect хранит sha256 этого файла и константы (pinned),
check --expect сверяет их (pin_check; --strict - отказ при расхождении).
Колесо с |conv| > CONV_LIM, не вошедшее в калибровку (lame_src.calib_used false), в сводный вердикт не входит (excluded, справочно).
Сводный вердикт (физика) - по остальным, с решаемостью колёс, записанной до счёта (круг 7: lame_expect wheels[].decidable - при всех
сценариях без шума Ламе подтверждена, «не влияет» отвергнута; без записи - тем же счётом по lame_src, a_priori_decidable): отказ
решаемого колеса - отвергнута, всегда сильное (под верной Ламе решаемое колесо у края полосы при σ шума NOISE_SIGMA не отказывает);
отказывают только нерешаемые колёса, каждое на стороне conv(1) не дальше MT_NOISE за своей полосой Ричардсона (reject_near_guard), а
решаемые колёса есть и все подтверждены - не решено (так бывает при верной Ламе с остаточной ошибкой fine у K_MAX и шумом перестроения
сетки, ожидание noise rich_own_nodes_p1, оценка); отказ нерешаемого колеса дальше MT_NOISE за полосой - отвергнута, сильное; только
нерешаемые у края, а решаемые не все подтверждены или их нет - отвергнута слабое (rejection: weak); все «подтверждена» -
подтверждена; иначе не решено.
Область: односторонние цельные колёса компрессора с пиком ступицы на задней (свободной) грани; на двусторонние цельные колёса
(пик внутри металла у плоскости симметрии, l3_v33:r04_j3/comp1) исход серии не переносится.

Без AWS и ccx: читает слитый итог fea_mass merge и файл случаев серии. Все пороги - оценка.
  python3 lame_series.py expect      (ожидание с оценкой шума по итогам v33/v34; lame_check.py expect - без неё)
  python3 lame_check.py check --results l3_lame/fea3d_results_l3_lame.json.gz --cases l3_lame/fea3d_cases_l3_lame.json \
      --calib ../funnel/l1_calib_3d.json --expect l3_lame/lame_expect_l3_lame.json --strict --out l3_lame/lame_check_l3_lame.json
"""
import argparse
import functools
import gzip
import hashlib
import json
import math
import os
import random
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
CALIB = os.path.join(REPO, "routes", "gtu", "funnel", "l1_calib_3d.json")   # калибровка L1 v3.5: k_hub, l3_gate.solid_wheels

TOL = 0.02                 # основа допуска (задание серии); допуск колеса по физике - TOL + |mesh_term| + |ball_fine|
REPRO_TOL = 2e-3           # контроль s = 1: yr серии против исходного итога, отн. (десятая часть TOL; ccx и gmsh те же - оценка)
CONV_REPRO_TOL = 5e-3      # контроль s = 1 сетки fine: |conv серии − conv источника| (s = 1 - та же сетка, счёт детерминирован:
                           # r21_j428 в v33 и v34 побитно тот же; только для контроля s = 1, не для предела mesh_term)
NOISE_SIGMA = 0.006        # шум перестроения сетки на значение yr (base и fine), отн., оценка: пары v33/v34 comp2 с той же точкой пика
                           # и другой сеткой (remesh_evidence: σ base 0,0063, fine 0,0028, вместе 0,0052; в парах менялся и угол
                           # лопатки - оценка сверху, выборка мала). Каждый s < 1 перестраивает ступицу обеих сеток
NOISE_SIGMAS = (0.003, 0.006, 0.009)   # σ ожидания с шумом (чувствительность; 0,006 - основное)
NOISE_N = 1000             # розыгрышей ожидания с шумом на колесо, мир и σ
NOISE_SEED = "l3_lame-2026-12-10"     # зерно розыгрышей (random.Random(str) - воспроизводимо между запусками и версиями Python)
CAP_NOISE_K = 2.0          # предел mesh_term: |conv(1) источника| + CAP_NOISE_K·√3·NOISE_SIGMA (две σ шума mesh_term: средний conv двух
                           # s < 1 - σ, conv(1) - √2·σ); прежний запас CONV_REPRO_TOL 0,005 - детерминированный контроль s = 1, не шум
MT_NOISE = CAP_NOISE_K * math.sqrt(3.0) * NOISE_SIGMA   # запас предела mesh_term на шум перестроения (0,0208)
CONV_LIM = 0.15            # = calib_l1_from_3d.MESH_CONV_LIM: |conv| больше - сетка не сошлась (множитель base неприменим)
CONV_PHYS = 0.05           # физика: |conv| <= при каждом s - поправка первого порядка на сетку fine держит (оценка; задание круга 4)
FINE_RAV_K = 0.65          # R_av сетки fine / R_av base = k_blade fine / k_blade base (geom3d A levels; post3d R_av = 1,5·h_лопатки)
SHARE_BAND = 0.5           # подтверждение: доля Ламе сетки fine (factor_fine − 1)/(L(1) − 1) в 1 ± SHARE_BAND (задание: доля fine
                           # >= 0,5; верх 1,5 - симметрично). Доля fine - монотонная функция dev_fine (L(1)/(1 + dev_fine) = factor_fine),
                           # поэтому это предел на dev_fine, а не сверка сеток; доли base и fine вместе не сравниваются (замечание
                           # проверки: прежние BORE_MID/BORE_LO по двум сеткам - скрытый предел |mesh_term|, немонотонный)
RICH_R_NODES = 0.73        # r = h_fine/h_base по числу узлов: (n_base/n_fine)^(1/3) колёс серии 0,7293-0,7325 (lame_src n_nodes,
                           # n_nodes_fine); у пика на задней грани размер - h_лопатки, r = FINE_RAV_K = 0,65 (k_blade fine/base)
RICH_R = (("peak", FINE_RAV_K), ("nodes", RICH_R_NODES))
RICH_P = (1.0, 2.0)        # порядок сходимости σ пика C3D10: 1 (до асимптотики: 3-9 элементов в шаре, пик на свободной грани) … 2


def rich_k(r, p):
    """остаточная ошибка fine в долях conv(1) по Ричардсону: (σ_точн − σ_fine)/(σ_fine − σ_base) = r^p/(1 − r^p), r = h_fine/h_base"""
    return r ** p / (1.0 - r ** p)


RICH_KS = tuple((tag, r, p, rich_k(r, p)) for tag, r in RICH_R for p in RICH_P)   # k 1,857 / 0,732 / 2,704 / 1,141
K_MAX = max(x[3] for x in RICH_KS)   # 2,704 (r 0,73, p 1): полоса Ричардсона - dev_fine на стороне conv(1) от допуска до допуск +
                                     # (K_MAX − 1)·|conv(1) источника| - «не решено», а не «отвергнута»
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
    """предел |mesh_term|, записанный до счёта: |conv(1) источника| + MT_NOISE (две σ шума перестроения сетки mesh_term; None - conv
    источника нет)"""
    c = _num((src or {}).get("conv_hub"))
    return None if c is None else abs(c) + MT_NOISE


def rich_guard(src):
    """ширина полосы Ричардсона за допуском, записанная до счёта: (K_MAX − 1)·|conv(1) источника| и знак conv(1) (сторона, куда
    недоразрешение сетки fine при s = 1 сдвигает dev_fine: conv(1) > 0 - fine выше base, точное ещё выше, yr_fine(1) занижен -
    dev_fine > 0). None - conv источника нет"""
    c = _num((src or {}).get("conv_hub"))
    return None if c is None else ((K_MAX - 1.0) * abs(c), 1.0 if c >= 0.0 else -1.0)


def code_sha():
    """sha256 этого файла (lame_check.py): правило записано до счёта вместе с кодом, который судит (lame_expect, поле lame_check
    файла задач)"""
    return _sha(os.path.abspath(__file__))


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
    missing = [f"{s:g}" for s, p in _sorted(pts) if p is None and s < 1.0]
    row["missing"] = missing
    if missing:
        phys_why.append(f"нет итога s {missing} - физика решалась бы по {len(lows)} точке s < 1, а ожидание до счёта (допуск, D_no, "
                        "сценарии) записано для всех s серии; множитель base - по имеющимся точкам")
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
        rg = rich_guard(src)
        guard, side = rg if rg is not None else (0.0, 1.0)
        in_band = abs(ber_f - 1.0) <= SHARE_BAND
        ref = "подтверждена" if abs(dev_f) <= tol_w else "отвергнута"
        in_rich = ref == "отвергнута" and dev_f * side > 0.0 and abs(dev_f) <= tol_w + guard
        near = ref == "отвергнута" and not in_rich and dev_f * side > 0.0 and abs(dev_f) <= tol_w + guard + MT_NOISE
        rej_no = tol_w + (guard if side > 0.0 else 0.0) < d_no          # D_no > 0: «не влияет» за полосой - отвергается
        ph = dict(dev=_r(dev_f), tol=_r(tol_w), tol_parts=dict(tol=tol, mesh_term_abs=_r(abs(mt)), ball_fine=_r(abs(bb_f))),
                  mesh_term_cap=_r(cap) if cap is not None else None,
                  tol_max=_r(tol + cap + abs(bb_f)) if cap is not None else None,
                  no_effect_dev=_r(d_no), margin=_r(d_no - tol_w), resolvable=tol_w < d_no,
                  rich_guard=_r(guard) if rg is not None else None, rich_side=side, reject_beyond=_r(tol_w + guard),
                  in_rich_band=in_rich, no_effect_rejectable=rej_no, reject_near_guard=near, near_guard_to=_r(tol_w + guard + MT_NOISE),
                  share_fine=_r(ber_f), share_band=[1.0 - SHARE_BAND, 1.0 + SHARE_BAND], share_ok=in_band, ref_verdict=ref,
                  tol_rule="TOL + |mesh_term| + |ball_fine|, |mesh_term| <= mesh_term_cap (|conv(1) источника| + MT_NOISE, до счёта) - "
                           "больше: не решено, допуск не расширяется; yr - среднее по шару fine (ball_fine - dev точного Ламе при "
                           "осреднении, оценка); подтверждение - ещё и доля Ламе fine в share_band; ref_verdict - по одному допуску; "
                           "dev_fine на стороне conv(1) от допуска до допуск + rich_guard ((K_MAX − 1)·|conv(1) источника|) - не "
                           "решено (полоса Ричардсона: недоразрешение fine при s = 1 даёт тот же сдвиг), дальше - отвергнута; "
                           "reject_near_guard - отвергнута не дальше MT_NOISE за полосой на той же стороне (слабое: при верной Ламе с k "
                           "у K_MAX и шумом перестроения сетки так бывает, вердикт не меняется - чтение rejection)")
        row["consistency"] = dict(bore_effect_base=_r(ber_b), bore_effect_fine=_r(ber_f), share_gap=_r(ber_f - ber_b),
                                  share_gap_from_mesh_term=_r(-mt * L[1.0] / (L[1.0] - 1.0)), mesh_term=_r(mt),
                                  mesh_term_cap=_r(cap) if cap is not None else None,
                                  ok=bool(cap is not None and abs(mt) <= cap),
                                  rule="расхождение сеток - через |mesh_term| <= mesh_term_cap (предел записан до счёта: |conv(1) "
                                       "источника| + MT_NOISE). Доли base и fine справочно: разность ≈ −mesh_term·L(1)/(L(1) − 1), "
                                       "отдельной сверки долей нет (она не независима от mesh_term и немонотонна)")
        if cap is None:
            phys_why.append("в lame_src нет conv источника - предел |mesh_term| (|conv(1) источника| + MT_NOISE) не задан")
        elif abs(mt) > cap:
            phys_why.append(f"|mesh_term| {abs(mt):.4f} больше предела, записанного до счёта, {cap:.4f} (|conv(1) источника| + "
                            f"MT_NOISE {MT_NOISE:.4f}) - сетки расходятся сильнее записанных сценариев и шума перестроения; допуск "
                            "колеса не расширяется")
        if tol_w >= d_no:
            phys_why.append(f"допуск колеса {tol_w:.4f} (TOL {tol:g} + |mesh_term| {abs(mt):.4f} + шар fine {abs(bb_f):.4f}) не меньше "
                            f"отклонения при «отверстие не влияет» {d_no:.4f} - сетка не различает Ламе и «не влияет»")
        if ref == "подтверждена" and not in_band:
            phys_why.append(f"доля Ламе сетки fine {ber_f:.2f} вне 1 ± {SHARE_BAND:g} - допуск колеса не отличает Ламе от частичного "
                            "влияния отверстия")
        if in_rich:
            phys_why.append(f"dev_fine {dev_f:+.4f} за допуском {tol_w:.4f}, но в полосе Ричардсона до {tol_w + guard:.4f} "
                            f"((K_MAX {K_MAX:.2f} − 1)·|conv(1) источника|): остаточная ошибка fine при s = 1 до K_MAX·conv(1) (r "
                            f"{RICH_R_NODES:g}, p 1) даёт тот же сдвиг при верной Ламе - не отличить от частичного влияния или «не влияет»")
    return _close(row, base_why, phys_why, ph)


AGG_RULE = ("сводный (круг 7): колёса excluded не входят; решаемость колеса - записанная до счёта (lame_expect wheels[].decidable; без "
            "записи - a_priori_decidable по lame_src; неизвестна - как нерешаемое); отказ решаемого колеса - отвергнута, всегда "
            "сильное; отказывают только нерешаемые колёса, каждое на стороне conv(1) не дальше MT_NOISE за своей полосой Ричардсона "
            "(reject_near_guard), а решаемые колёса есть и все подтверждены - не решено; отказ нерешаемого колеса дальше MT_NOISE за "
            "полосой (или на другой стороне) - отвергнута, сильное; только нерешаемые у края, а решаемые не все подтверждены или их "
            "нет - отвергнута слабое (weak); все подтверждены - подтверждена; иначе (и если входящих колёс нет) - не решено")


def aggregate(rows):
    """сводный вердикт физики (AGG_RULE): колёса excluded не входят; отказ решаемого колеса (decidable True) - отвергнута; отказывают
    только нерешаемые колёса у края своей полосы Ричардсона (не дальше MT_NOISE), а решаемые есть и все подтверждены - не решено;
    иначе хоть одно «отвергнута» - отвергнута; все «подтверждена» - подтверждена; входящих колёс нет - не решено"""
    inc = [r for r in rows if not r.get("excluded")]
    if any(r["verdict"] == "отвергнута" for r in inc):
        return "не решено" if rejection(rows)["undecided_near_only"] else "отвергнута"
    if inc and all(r["verdict"] == "подтверждена" for r in inc):
        return "подтверждена"
    return "не решено"


def rejection(rows):
    """чтение отказов (входящие колёса; решаемость - поле decidable строки: True - решаемое до счёта, False или None - нет):
    decidable_rejected_by - отказ решаемого колеса (сильное всегда: под верной Ламе решаемое колесо у края не отказывает - lame_expect
    wheels[].noise, оценка); near_guard / beyond_guard - нерешаемые отвергнувшие колёса с dev_fine на стороне conv(1) не дальше
    MT_NOISE за полосой Ричардсона (reject_near_guard) и остальные; undecided_near_only - отказывают только нерешаемые у края, а решаемые
    колёса есть и все подтверждены: сводный - не решено (при верной Ламе с k у K_MAX и шумом перестроения сетки так бывает,
    lame_expect noise.aggregate rich_own_nodes_p1, оценка); weak - только нерешаемые у края, а решаемые не все подтверждены или их нет:
    отвергнута слабое; strong - отвергнута сильное (отказ решаемого колеса или нерешаемого дальше края)"""
    inc = [r for r in rows if not r.get("excluded")]
    rej = [r for r in inc if r["verdict"] == "отвергнута"]
    dec_rej = [r["wheel"] for r in rej if r.get("decidable") is True]
    und = [r for r in rej if r.get("decidable") is not True]
    near = [r["wheel"] for r in und if (r.get("physics") or {}).get("reject_near_guard")]
    beyond = [r["wheel"] for r in und if not (r.get("physics") or {}).get("reject_near_guard")]
    dec = [r for r in inc if r.get("decidable") is True]
    dec_ok = bool(dec) and all(r["verdict"] == "подтверждена" for r in dec)
    near_only = bool(rej) and not dec_rej and not beyond
    return dict(rejected_by=[r["wheel"] for r in rej], decidable_rejected_by=dec_rej, near_guard=near, beyond_guard=beyond,
                decidable=[r["wheel"] for r in dec], decidable_confirmed=dec_ok, undecided_near_only=near_only and dec_ok,
                weak=near_only and not dec_ok, strong=bool(rej) and not near_only, rule=AGG_RULE)


def k_hub_check(rows, calib):
    """калибровка: пересчёт k_hub калибровки L1 v3.5 с замеренным множителем отверстия сетки base (оценка первого порядка): k_yr
    колеса калибровки = k_yr_raw/factor_measured base вместо k_yr_raw/L(1); новый k_hub - наибольшее из общего k_hub и этих k_yr.
    Колёса - вошедшие в калибровку (l3_gate.solid_wheels used) с применимым множителем base (calibration.applicable), при любом
    вердикте физики. changed = True: калибровку пересобрать (calib_l1_from_3d) с factor_measured base.
    Правило в силе (l3_gate.decision_code c): у цельных колёс k_hub_l3raw - наибольшее сырое k_yr; оно верхняя граница, только если
    ложное отверстие не снижает yr (множитель >= 1). Цельное колесо с применимым множителем base < 1 или k_yr = k_yr_raw/factor_measured
    > k_hub_l3raw - «вариант c не консервативен — пересобрать l3raw_solid»; k_hub_l3raw_changed - k_yr выше k_hub_l3raw"""
    if not calib:
        return None
    g = calib.get("l3_gate") or {}
    sw = {x["wheel"]: x for x in g.get("solid_wheels") or []}
    k0, frm = float(calib["k_hub"]), calib.get("k_hub_from")
    l3raw, dec = _num(g.get("k_hub_l3raw")), g.get("decision_code")
    best, best_from, out, raw = k0, frm, [], []
    for r in rows:
        x, c = sw.get(r["wheel"]), r.get("calibration") or {}
        if not x or not c.get("applicable"):
            continue
        km = float(x["k_yr_raw"]) / float(c["factor_measured"])
        below1, over = float(c["factor_measured"]) < 1.0, (l3raw is not None and km > l3raw)
        raw.append(dict(wheel=r["wheel"], used=x.get("used"), factor_measured=c["factor_measured"], k_yr_raw=x["k_yr_raw"],
                        k_yr_measured=_r(km, 5), factor_below_1=below1, exceeds_l3raw=over))
        if not x.get("used"):
            continue
        out.append(dict(wheel=r["wheel"], physics=r["verdict"], factor_calib=x["factor"], k_yr_calib=x["k_yr"],
                        factor_measured=c["factor_measured"], dev_base=c.get("dev_base"), k_yr_measured=_r(km, 5),
                        dev_sets_k_hub=_r(k0 / float(x["k_yr"]) - 1.0)))
        if km > best:
            best, best_from = km, r["wheel"]
    from_series = frm in sw and any(o["wheel"] == frm for o in out)
    bad = [x["wheel"] for x in raw if x["factor_below_1"] or x["exceeds_l3raw"]]
    over = [x for x in raw if x["exceeds_l3raw"]]
    k3 = max([l3raw] + [x["k_yr_measured"] for x in over]) if l3raw is not None else None
    k3_from = max(over, key=lambda x: x["k_yr_measured"])["wheel"] if over else g.get("k_hub_l3raw_from")
    l3 = dict(in_force=dec == "c", k_hub_l3raw=l3raw, k_hub_l3raw_from=g.get("k_hub_l3raw_from"), wheels=raw,
              k_hub_l3raw_measured=_r(k3, 5) if k3 is not None else None, k_hub_l3raw_measured_from=k3_from,
              not_conservative=bad, conservative=(not bad) if l3raw is not None else None,
              rule="вариант c (k_hub_l3raw - сырое k_yr цельных колёс) - верхняя граница, только если множитель отверстия base >= 1; "
                   "колесо с factor_measured base < 1 или k_yr_raw/factor_measured > k_hub_l3raw - «вариант c не консервативен — "
                   "пересобрать l3raw_solid» (k_hub_l3raw с factor_measured base); колёса - цельные с применимым множителем base "
                   "(и вне общей калибровки)")
    return dict(k_hub=k0, k_hub_from=frm, k_hub_measured=_r(best, 5), k_hub_measured_from=best_from,
                changed=bool(best_from != frm or from_series), from_series=from_series, wheels=out, basis="base",
                k_hub_l3raw=l3raw, k_hub_l3raw_changed=bool(over) if l3raw is not None else None,
                l3raw_conservative=l3["conservative"], l3raw_check=l3, l3_gate_decision=dec,
                rule="k_yr = k_yr_raw / factor_measured сетки base (колёса калибровки с применимым множителем base, при любом вердикте "
                     "физики); k_hub = наибольшее из общего k_hub и их k_yr; колесо серии выше общего k_hub (или k_hub задаёт колесо "
                     "серии) - changed: калибровку пересобрать с factor_measured base; k_hub_l3raw (вариант c, в силе) - сверка "
                     "l3raw_check: множитель base < 1 или k_yr > k_hub_l3raw - вариант c не консервативен, пересобрать l3raw_solid",
                note="оценка первого порядка: c_th, классы и прочие колёса не пересчитаны; dev_sets_k_hub - dev_base, выше которого "
                     "колесо задало бы k_hub (k_yr_measured ≈ k_yr_calib·(1 + dev_base))")


def soften_check(rows, calib=None, tol=TOL):
    """условие смягчения c -> a (общий k_hub у цельных колёс с формулой Ламе): подтверждение физики допускает долю Ламе fine в
    1 ± SHARE_BAND, и формула у колёс вне серии ошибается до SHARE_BAND·(L − 1); смягчать - только если у каждого входящего колеса
    доля fine в 1 ± tol/(L_max − 1) (ошибка формулы не больше tol при L до L_max колёс калибровки) и все подтверждены"""
    Ls = [float(x["factor"]) for x in ((calib or {}).get("l3_gate") or {}).get("solid_wheels") or [] if x.get("factor")]
    Ls = Ls or [float(r["lame_s1"]) for r in rows if r.get("lame_s1")]
    if not Ls or max(Ls) <= 1.0:
        return None
    lo, hi = min(Ls), max(Ls)
    band = tol / (hi - 1.0)
    inc = [r for r in rows if not r.get("excluded")]
    sh = {r["wheel"]: (r.get("physics") or {}).get("share_fine") for r in inc}
    ok = bool(inc) and all(r["verdict"] == "подтверждена" for r in inc) and all(v is not None and abs(v - 1.0) <= band for v in sh.values())
    return dict(ok=ok, band=_r(band, 4), share_band=SHARE_BAND, L_range=[_r(lo), _r(hi)],
                formula_error_at_share_band=[_r(SHARE_BAND * (lo - 1.0), 4), _r(SHARE_BAND * (hi - 1.0), 4)], shares_fine=sh,
                rule=f"смягчение c -> a - только если все входящие колёса подтверждены и доля Ламе fine каждого в 1 ± tol/(L_max − 1) "
                     f"(tol {tol:g}, L_max {hi:.5g}: ошибка формулы у колёс вне серии не больше tol); подтверждение само по себе "
                     f"допускает долю 1 ± {SHARE_BAND:g} - ошибку формулы до {SHARE_BAND:g}·(L − 1)")


def action_physics(verdict, soften=None, rej=None):
    """что делать по вердикту физики; rej - rejection(rows) (слабое «отвергнута» - с оговоркой)"""
    if verdict == "подтверждена":
        sf = soften or {}
        err = sf.get("formula_error_at_share_band") or [None, None]
        txt = (f"физика: подтверждена в полосе - доля Ламе сетки fine у каждого колеса в 1 ± {SHARE_BAND:g} (и |dev_fine| в допуске "
               "колеса), а не «Ламе точно»; у односторонних цельных колёс с пиком на задней грани l3_gate (b) закрыт серией; для колёс "
               "вне серии формула Ламе ошибается до " + (f"{err[0]:.3f}-{err[1]:.3f}" if err[0] is not None else "0,5·(L − 1)") +
               f" ({SHARE_BAND:g}·(L − 1)); поправка base - factor_measured base, не формула; ")
        if sf.get("ok"):
            return txt + (f"смягчение c -> a возможно: доля fine каждого колеса в 1 ± {sf['band']} (ошибка формулы <= TOL); "
                          "двусторонние цельные колёса не проверены")
        return txt + (f"смягчение c -> a НЕ обосновано: доля fine не у всех колёс в 1 ± {sf.get('band')} (ошибка формулы может быть "
                      "больше TOL) - вариант c остаётся; двусторонние цельные колёса не проверены")
    if verdict == "отвергнута":
        txt = ("физика: yr ступицы зависит от отверстия не по Ламе (сетка fine) - формулу Ламе в калибровке и в reverdict_l3_solid "
               "заменить замеренным множителем base; вариант c l3_gate остаётся")
        if rej and rej.get("decidable_rejected_by"):
            txt += (f"; сильное: отвергает решаемое до счёта колесо ({', '.join(rej['decidable_rejected_by'])}) - под верной Ламе "
                    "оно у края полосы не отказывает (оценка: lame_expect wheels[].noise)")
        if rej and rej.get("weak"):
            txt += (f"; СЛАБО: отвергают только нерешаемые до счёта колёса ({', '.join(rej['near_guard'])}), все у края полосы "
                    f"Ричардсона (не дальше MT_NOISE {MT_NOISE:.4f}), а решаемые колёса не все подтверждены или их нет - при верной "
                    "Ламе с остаточной ошибкой fine у K_MAX и шумом перестроения сетки так бывает (оценка: lame_expect "
                    "noise.aggregate rich_own_nodes_p1); вывод о физике - после третьей сетки при s = 1; калибровка - по "
                    "factor_measured base в любом случае")
        return txt
    if rej and rej.get("undecided_near_only"):
        return (f"физика: не решено - отвергают только нерешаемые до счёта колёса ({', '.join(rej['near_guard'])}), каждое не дальше "
                f"MT_NOISE {MT_NOISE:.4f} за своей полосой Ричардсона, а решаемые ({', '.join(rej['decidable'])}) подтверждены: так "
                "бывает при верной Ламе с остаточной ошибкой fine у K_MAX и шумом перестроения сетки (оценка: lame_expect "
                "noise.aggregate rich_own_nodes_p1) - разбор по why колеса; вариант c l3_gate остаётся")
    return "физика: не решено - разбор по why колеса (excluded - справочно); вариант c l3_gate остаётся"


def action_calib(verdict, kh):
    """что делать с калибровкой: всегда по factor_measured сетки base (k_hub_check)"""
    if kh is None:
        return "калибровка: k_hub_check не выполнен (нет --calib) - выполнить"
    l3 = kh.get("l3raw_check") or {}
    if l3.get("not_conservative"):
        keep = (f"вариант c {'(в силе) ' if l3.get('in_force') else ''}не консервативен — пересобрать l3raw_solid: множитель base < 1 "
                f"или k_yr выше k_hub_l3raw {kh['k_hub_l3raw']} у {l3['not_conservative']}"
                + (f"; k_hub_l3raw -> {l3['k_hub_l3raw_measured']} ({l3['k_hub_l3raw_measured_from']})" if kh.get("k_hub_l3raw_changed") else ""))
    else:
        keep = (f"k_hub_l3raw {kh['k_hub_l3raw']} (вариант c) не меняется - множители base >= 1, k_yr не выше k_hub_l3raw"
                if kh.get("k_hub_l3raw") is not None else "k_hub_l3raw в калибровке нет")
    if not kh["wheels"]:
        return "калибровка: применимого множителя base нет ни у одного колеса калибровки - калибровку не менять; " + keep
    if kh["changed"]:
        return (f"калибровка: с factor_measured base k_hub {kh['k_hub']} -> {kh['k_hub_measured']} ({kh['k_hub_measured_from']}) - "
                f"пересобрать калибровку (calib_l1_from_3d) с factor_measured base вместо формулы у колёс серии; {keep}")
    if verdict == "отвергнута":
        return (f"калибровка: с factor_measured base k_hub не меняется ({kh['k_hub']}), но формула Ламе неверна - пересобрать калибровку "
                f"(c_th, классы) с factor_measured base; {keep}")
    return f"калибровка: с factor_measured base k_hub не меняется ({kh['k_hub']}) - не пересобирать; {keep}"


def pinned_constants(tol=TOL):
    """пороги и константы правила, записанные до счёта (lame_expect pinned; check сверяет)"""
    return json.loads(json.dumps(dict(
        tol=tol, repro_tol=REPRO_TOL, conv_repro_tol=CONV_REPRO_TOL, conv_lim=CONV_LIM, conv_phys=CONV_PHYS, fine_rav_k=FINE_RAV_K,
        share_band=SHARE_BAND, noise_sigma=NOISE_SIGMA, cap_noise_k=CAP_NOISE_K, mt_noise=_r(MT_NOISE), rich_r=[list(x) for x in RICH_R],
        rich_p=list(RICH_P), k_max=_r(K_MAX), rim_lim=RIM_LIM, face_tol=FACE_TOL, excl_k=EXCL_K)))


def pin_check(expect_doc, srcs, tol=TOL, cases_sha=None, expect_sha=None, decidable=None):
    """сверка правила с записанным до счёта (lame_expect): sha256 lame_check.py, константы pinned_constants, файл случаев, предел
    mesh_term и полоса Ричардсона каждого колеса (srcs {колесо: lame_src}), решаемость колёс (decidable {колесо: a_priori_decidable}
    против wheels[].decidable). ok false - правило не то, что записано"""
    cur = code_sha()
    diffs = []
    if expect_doc.get("lame_check_sha256") != cur:
        diffs.append(f"lame_check.py sha256 {cur} против записанного {expect_doc.get('lame_check_sha256')}")
    pin, now = expect_doc.get("pinned") or {}, pinned_constants(tol)
    diffs += [f"{k}: {now.get(k)} против записанного {pin.get(k)}" for k in sorted(set(pin) | set(now)) if pin.get(k) != now.get(k)]
    if cases_sha and expect_doc.get("cases_sha256") and expect_doc["cases_sha256"] != cases_sha:
        diffs.append(f"файл случаев {cases_sha} против записанного {expect_doc['cases_sha256']}")
    ew = {w["wheel"]: w for w in expect_doc.get("wheels") or []}
    for w, src in srcs.items():
        e = ew.get(w)
        if e is None:
            diffs.append(f"{w}: колеса нет в ожидании до счёта")
            continue
        tw = e.get("tol_wheel") or {}
        cap, rg = mesh_term_cap(src), rich_guard(src)
        for k, v in (("mesh_term_cap", _r(cap) if cap is not None else None), ("rich_guard", _r(rg[0]) if rg is not None else None)):
            if tw and tw.get(k) != v:
                diffs.append(f"{w}: {k} {v} против записанного {tw.get(k)}")
        if decidable is not None and w in decidable and e.get("decidable") != decidable[w]:
            diffs.append(f"{w}: decidable {decidable[w]} против записанного {e.get('decidable')}")
    return dict(ok=not diffs, lame_check_sha256=cur, expect_lame_check_sha256=expect_doc.get("lame_check_sha256"), expect_sha256=expect_sha,
                diffs=diffs, rule="правило проверки - то, что записано до счёта: sha256 lame_check.py, константы, предел mesh_term, "
                                  "полоса Ричардсона и решаемость колёс - как в lame_expect; иначе check --strict отказывает, без "
                                  "--strict - ok false")


def check(results, cases_doc, cases_sha=None, tol=TOL, calib=None, expect_doc=None, expect_sha=None, strict=False):
    """вердикт серии по слитому итогу fea_mass merge (variants) и файлу случаев серии; calib - l1_calib_3d.json (пересчёт k_hub);
    expect_doc - ожидание до счёта (сверка правила pin_check; strict - отказ при расхождении)"""
    if cases_sha and results.get("cases_sha256") and results["cases_sha256"] != cases_sha:
        raise SystemExit(f"итог 3D не по этому файлу случаев: cases_sha256 {results['cases_sha256']} против {cases_sha}")
    ser = series(cases_doc["cases"])
    dec_now = {w: a_priori_decidable(w, g["src"], sorted(g["scales"], reverse=True), tol) for w, g in ser.items()}
    pin = (pin_check(expect_doc, {w: g["src"] for w, g in ser.items()}, tol, cases_sha, expect_sha, decidable=dec_now)
           if expect_doc is not None else None)
    if strict and (pin is None or not pin["ok"]):
        raise SystemExit("правило проверки не то, что записано до счёта: " + ("; ".join(pin["diffs"]) if pin else "нет --expect"))
    dec_rec = {w["wheel"]: w.get("decidable") for w in (expect_doc or {}).get("wheels") or []}
    variants = results.get("variants") if results.get("variants") is not None else results.get("results") or []
    by_j = {v["j"]: v for v in variants}
    rows = []
    for w, g in ser.items():
        pts = {s: (point(by_j[j], g["src"]["part"]) if j in by_j else None) for s, j in g["scales"].items()}
        r = wheel_verdict(w, g["src"], pts, tol)
        rec = w in dec_rec
        r.update(decidable=dec_rec[w] if rec else dec_now[w], decidable_source="lame_expect" if rec else "a_priori_decidable")
        rows.append(r)
    n = {v: sum(1 for r in rows if r["verdict"] == v) for v in VERDICTS}
    verdict = aggregate(rows)
    kh = k_hub_check(rows, calib)
    sf = soften_check(rows, calib, tol)
    rj = rejection(rows)
    ap, ac = action_physics(verdict, sf, rj), action_calib(verdict, kh)
    if pin is not None and not pin["ok"]:
        ap = "ВНИМАНИЕ: правило проверки не то, что записано до счёта (pin.diffs) - вердикт не опора; " + ap
    exc = [r["wheel"] for r in rows if r.get("excluded")]
    return dict(title="Проверка поправки Ламе (L1 v3.5, ARTIFACTS bore_edge) по 3D-серии l3_lame", verdict=verdict, counts=n, excluded=exc,
                physics=dict(question=Q_PHYS, verdict=verdict, counts=n, excluded=exc, rule=RULE_PHYSICS, action=ap, soften_c_to_a=sf,
                             rejection=rj, aggregate_rule=AGG_RULE,
                             decidable={r["wheel"]: r["decidable"] for r in rows if not r.get("excluded")}),
                calibration=dict(question=Q_CAL, basis="base", k_hub_check=kh, rule=RULE_CALIB, action=ac),
                action=f"{ap} || {ac}", rule=RULE, scope=SCOPE, tol=tol, conv_phys=CONV_PHYS, fine_rav_k=FINE_RAV_K,
                repro_tol=REPRO_TOL, conv_repro_tol=CONV_REPRO_TOL, conv_lim=CONV_LIM, share_band=SHARE_BAND,
                mesh_term_cap_rule=MT_CAP_RULE, rich_guard_rule=RICH_GUARD_RULE, noise_sigma=NOISE_SIGMA, k_max=_r(K_MAX), rim_lim=RIM_LIM,
                pin=pin, lame_check_sha256=code_sha(), expect_sha256=expect_sha, wheels=rows, code_sha_results=results.get("code_sha"),
                cases_sha256=cases_sha)


MT_CAP_RULE = (f"|mesh_term| <= |conv(1) источника| + MT_NOISE {MT_NOISE:.4f} (= {CAP_NOISE_K:g}·√3·NOISE_SIGMA {NOISE_SIGMA:g}: две σ "
               "шума перестроения сетки mesh_term, оценка по парам v33/v34; предел записан до счёта у каждого колеса, lame_expect "
               "wheels[].tol_wheel.mesh_term_cap); больше - физика не решена, допуск колеса не расширяется")
RICH_GUARD_RULE = (f"полоса Ричардсона: dev_fine на стороне conv(1) источника за допуском колеса, но не дальше допуск + (K_MAX − 1)·|conv(1) "
                   f"источника| (K_MAX = r^p/(1 − r^p) = {K_MAX:.3f} при r = h_fine/h_base {RICH_R_NODES:g} по узлам, p 1; r 0,65 у пика по "
                   "h_лопатки; p 1-2) - не решено: недоразрешение сетки fine при s = 1 сдвигает dev_fine туда же; дальше - отвергнута; "
                   "на другой стороне - отвергнута сразу за допуском")
RULE_PHYSICS = (
    "Физика (опорная сетка fine): Ламе yr(s) = yr_0·√(1 + 3·(s·r_отв/r_пика(s))⁴), r_пика - точка yield_at; yr_0 по s < 1 (наименьшие "
    "квадраты через начало) против yr(1)/L(1); yr fine = yr base·(1 + conv), dev_fine ≈ dev_base + mesh_term (mesh_term = средний "
    f"conv(s < 1) − conv(1)). Допуск колеса = {TOL:g} + |mesh_term| + |ball_fine| (ball_fine - dev точного Ламе при осреднении по шару "
    f"fine R = {FINE_RAV_K:g}·R_av, lame_avg, оценка); {MT_CAP_RULE}. Подтверждена: |dev_fine| <= допуска и доля Ламе сетки fine "
    f"(factor_fine − 1)/(L(1) − 1) в 1 ± {SHARE_BAND:g} (подтверждение в полосе, не «Ламе точно»); |dev_fine| > допуска - отвергнута, "
    f"кроме полосы Ричардсона ({RICH_GUARD_RULE}). Не решено: в допуске, но доля fine вне 1 ± {SHARE_BAND:g}; dev_fine в полосе "
    f"Ричардсона; нет итога хоть одного s < 1 серии (ожидание до счёта - для всех s); |conv| > {CONV_PHYS:g} хоть у одного s; нет conv; "
    f"conv(1) не воспроизвёл источник ({CONV_REPRO_TOL:g} абс.); |mesh_term| больше предела; yield_at - не точка пика Мизеса хоть у "
    "одного s (same_point false); допуск колеса не меньше отклонения при «отверстие не влияет» D_no = L(1)·ΣL/ΣL² − 1; и любая "
    "причина калибровки. Доли base и fine вместе не сравниваются (их разность ≈ −mesh_term·L(1)/(L(1) − 1) - уже в пределе "
    f"mesh_term). Ламе верна, а |dev_base| > {TOL:g} - «Ламе верна; base недооценивает (переоценивает) отверстие — в калибровку "
    f"factor_measured base», не «отвергнута». Excluded - |conv| > {CONV_LIM:g} и не в калибровке. С" + AGG_RULE[1:] + "; отвергнута "
    "слабое - вывод о физике после третьей сетки. Смягчение c -> a - только если доля fine каждого колеса в 1 ± TOL/(L_max − 1) "
    "(soften_c_to_a). Область - односторонние цельные колёса с пиком на задней грани")
RULE_CALIB = (
    "Калибровка (сетка base, всегда): factor_measured = yr(1)/yr_0 сетки base; k_hub_check: k_yr = k_yr_raw / factor_measured base у "
    "колёс калибровки с применимым множителем при любом вердикте физики; колесо выше общего k_hub - калибровку пересобрать с "
    "factor_measured base (и при «отвергнута» - тоже). Вариант c (в силе): k_hub_l3raw - сырое k_yr цельных колёс, верхняя граница "
    "только при множителе base >= 1; цельное колесо с factor_measured base < 1 или k_yr_raw/factor_measured > k_hub_l3raw - «вариант c "
    "не консервативен — пересобрать l3raw_solid» (k_hub_l3raw_changed - k_yr выше k_hub_l3raw). Множитель неприменим: нет итога s = 1 "
    f"или ни одного s < 1, r_отв не тот, пик на ободе (r/r2 >= {RIM_LIM:g}), пик сместился (|Δr_пика| > R_av или не на задней грани), "
    f"нет z_back или z пика, нет R_av, s = 1 не воспроизвёл источник (yr {REPRO_TOL:g} отн.), |conv| > {CONV_LIM:g} хоть у одного s")
RULE = RULE_PHYSICS + ". " + RULE_CALIB

# сценарии ожидания (до счёта): Ламе верна - ожидается «подтверждена»; отверстие не влияет - «отвергнута». Семейство Ричардсона
# (rich_*): при s = 1 ошиблись обе сетки, остаточная ошибка fine = k·conv(1) источника, k = r^p/(1 − r^p) (RICH_KS: r = h_fine/h_base
# 0,65 у пика и 0,73 по узлам, p 1 и 2), при s < 1 ошибки нет; поле - Ламе в точке (point), по шару fine (ball) или каждая сетка по
# своему шару (own)
RICH_FAMS = ("point", "ball", "own")
RICH = tuple(f"rich_{fam}_{tag}_p{p:g}" for fam in RICH_FAMS for tag, r, p, k in RICH_KS)
RICH_K_OF = {f"rich_{fam}_{tag}_p{p:g}": (fam, r, p, k) for fam in RICH_FAMS for tag, r, p, k in RICH_KS}
LAME_TRUE = ("base_lame_point", "base_lame_point_conv_const", "base_lame_ball", "fine_lame_point", "fine_lame_ball", "own_ball") + RICH
NO_EFFECT = ("no_effect", "no_effect_base_under")
NOISE_WORLDS = ("base_lame_point", "fine_lame_point", "own_ball", "rich_own_peak_p2", "rich_own_nodes_p1", "no_effect", "no_effect_base_under")
_FAM_TXT = dict(point="в точке", ball="по шару fine (0,65·R_av)", own="каждая сетка по своему шару (fine 0,65·R_av, base R_av)")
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
    **{n: (f"Ричардсон: поле - Ламе {_FAM_TXT[fam]}; при s = 1 ошиблись обе сетки - fine ниже точного на k·conv(1) источника, k = "
           f"r^p/(1 − r^p) = {k:.3f} (r = h_fine/h_base {r:g}, p {p:g}), base ниже fine на conv(1) (base(1) = fine(1)/(1 + conv(1))); при "
           "s < 1 ошибки нет" + (", conv(s < 1) = 0" if fam != "own" else ", conv(s < 1) = lame_avg fine / lame_avg base − 1"))
       for n, (fam, r, p, k) in RICH_K_OF.items()},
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
    """сценарий Ричардсона: поле - Ламе (fam point - в точке, ball - по шару fine, own - каждая сетка по своему шару); при s = 1 fine
    ниже точного на k·conv(1), base ниже fine на conv(1) (base(1) = yr источника, контроль s = 1 проходит); при s < 1 ошибки нет,
    conv = 0 (own - отношение шаров fine и base). None - нет шара для ball/own"""
    r_b0, rp, y = float(src["r_bore"]), float(src["r_peak"]), float(src["yr"])
    c1 = _num(src.get("conv_hub"))
    c1 = 0.0 if c1 is None else c1
    R = _num(src.get("R_av_m"))
    if fam == "point":
        F = B = {s: lame(s, r_b0, rp) for s in scales}
    elif R:
        F = {s: lame_avg(s, r_b0, rp, FINE_RAV_K * R, EXCL_K * r_b0) for s in scales}
        B = F if fam == "ball" else {s: lame_avg(s, r_b0, rp, R, EXCL_K * r_b0) for s in scales}
    else:
        return None
    t = y * (1.0 + c1) / (1.0 - k * c1) / F[1.0]               # yr fine без ошибки сетки = t·F(s)
    yb = {s: (y if s == 1.0 else t * B[s]) for s in scales}
    return yb, {s: (c1 if s == 1.0 else t * F[s] / yb[s] - 1.0) for s in scales}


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
        hyp["own_ball"] = rich_points(src, scales, 0.0, "own")
    for n, (fam, r, p, k) in RICH_K_OF.items():
        pts = rich_points(src, scales, k, fam)
        if pts is not None:
            hyp[n] = pts
    hyp["no_effect"] = ({s: y for s in scales}, {s: c1 for s in scales})
    hyp["no_effect_base_under"] = ({s: (y if s == 1.0 else yf1) for s in scales}, c0)
    return {k: hyp[k] for k in LAME_TRUE + NO_EFFECT if k in hyp}


_ORDER = {"подтверждена": 0, "не решено": 1, "отвергнута": 2}


def decidable_from(verdicts, unconv=False):
    """решаемость колеса до счёта по вердиктам сценариев без шума {сценарий: вердикт}: при всех сценариях «Ламе верна» - подтверждена,
    при всех «не влияет» - отвергнута, и сетка источника сошлась (|conv(1)| <= CONV_LIM)"""
    true = {v for k, v in verdicts.items() if k in LAME_TRUE}
    no = {v for k, v in verdicts.items() if k in NO_EFFECT}
    return true == {"подтверждена"} and no == {"отвергнута"} and not unconv


def a_priori_decidable(w, src, scales, tol=TOL):
    """решаемость колеса, записываемая в ожидание до счёта (expect: wheels[].decidable), тем же счётом по lame_src: сценарии без шума
    (scenario_points) -> wheel_verdict -> decidable_from. None - в lame_src нет чисел для сценариев (решаемость неизвестна: в сводном -
    как нерешаемое)"""
    try:
        spts = scenario_points(src, scales)
        verdicts = {k: wheel_verdict(w, src, {s: _synth(src, s, ys[s], cs[s]) for s in scales}, tol)["verdict"] for k, (ys, cs) in spts.items()}
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        return None
    c = _num(src.get("conv_hub"))
    return decidable_from(verdicts, c is not None and abs(c) > CONV_LIM)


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
                monotone=all(_ORDER[a] <= _ORDER[b] for a, b in zip(seq, seq[1:])), k_max=_r(K_MAX),
                rejected_within_k_max=any(x == "отвергнута" and k <= K_MAX for k, x in zip(ks, seq)),
                note="k - остаточная ошибка сетки fine при s = 1 в долях conv(1) источника (base ниже fine на conv(1), при s < 1 ошибки "
                     "нет); при Ламе колесо подтверждает до k_confirm_max, «отвергнута» при Ламе - с k_first_rejected; k_max - верх "
                     "правдоподобного (r 0,73, p 1) (оценка)")


def _gauss(rng):
    """N(0, 1) по Боксу - Мюллеру из rng.random() (последовательность random() при том же зерне не меняется между версиями Python)"""
    u1, u2 = 1.0 - rng.random(), rng.random()
    return math.sqrt(-2.0 * math.log(u1)) * math.cos(2.0 * math.pi * u2)


def noise_draw(ys, cs, scales, sigma, rng):
    """один розыгрыш шума перестроения сетки: у каждого значения yr (base и fine) при каждом s своя ошибка σ·N(0, 1); s = 1 - итог
    источника (yr base(1) и conv(1) - как в мире), поэтому мир s < 1 делится на ошибку s = 1 (её значение неизвестно)"""
    e = {s: (sigma * _gauss(rng), sigma * _gauss(rng)) for s in scales}
    eb1, ef1 = e[1.0]
    yb, cv = {}, {}
    for s in scales:
        if s == 1.0:
            yb[s], cv[s] = ys[s], cs[s]
            continue
        yb[s] = ys[s] * (1.0 + e[s][0]) / (1.0 + eb1)
        cv[s] = ys[s] * (1.0 + cs[s]) * (1.0 + e[s][1]) / (1.0 + ef1) / yb[s] - 1.0
    return yb, cv


def noise_runs(w, src, scales, pts, tol=TOL, sigmas=NOISE_SIGMAS, n=NOISE_N, seed=NOISE_SEED, near_out=None):
    """вердикты физики колеса в мирах NOISE_WORLDS с шумом перестроения сетки: {мир: {σ: [вердикт розыгрыша]}}; зерно - строка
    seed:колесо:мир:σ (розыгрыши колёс независимы, сводный - по номеру розыгрыша); near_out - {мир: {σ: [отвергнута у края полосы]}}"""
    out = {}
    for world in NOISE_WORLDS:
        if world not in pts:
            continue
        ys, cs = pts[world]
        for sig in sigmas:
            rng = random.Random(f"{seed}:{w}:{world}:{sig:g}")
            seq, nr = [], []
            for _ in range(n):
                yb, cv = noise_draw(ys, cs, scales, sig, rng)
                v = wheel_verdict(w, src, {s: _synth(src, s, yb[s], cv[s]) for s in scales}, tol)
                seq.append(v["verdict"])
                nr.append(v["verdict"] == "отвергнута" and bool((v.get("physics") or {}).get("reject_near_guard")))
            out.setdefault(world, {})[f"{sig:g}"] = seq
            if near_out is not None:
                near_out.setdefault(world, {})[f"{sig:g}"] = nr
    return out


NEAR_KEY = "отвергнута у края"   # колесо: доля розыгрышей «отвергнута» у края полосы Ричардсона (reject_near_guard; у решаемого колеса
                                 # отказ всё равно сильный); сводный: доля «отвергнута» слабое (rejection weak, круг 7)
DOWN_KEY = "не решено: отказ нерешаемых у края"   # сводный: доля «не решено», где отвергли только нерешаемые колёса у края своей
                                                  # полосы, а решаемые подтвердили (rejection undecided_near_only, круг 7)


def _freq(seq, near=None, down=None):
    if not seq:
        return None
    d = {v: round(sum(1 for x in seq if x == v) / len(seq), 4) for v in VERDICTS}
    if near is not None:
        d[NEAR_KEY] = round(sum(1 for x in near if x) / len(seq), 4)
    if down is not None:
        d[DOWN_KEY] = round(sum(1 for x in down if x) / len(seq), 4)
    return d


def remesh_evidence(res_a, res_b, part="comp2", names=("a", "b")):
    """оценка шума перестроения сетки по двум итогам 3D с общими вариантами: пары детали part с той же точкой пика (r, z) и другим
    числом узлов (сетка перестроена); base - yr, fine - yr·(1 + conv) при |conv| <= CONV_LIM в обоих; σ = rms(отн. разности)/√2.
    Пары без перестроения (узлы те же) - тождество счёта (детерминированность), отдельно"""
    va, vb = ({v["key"]: v for v in r.get("variants") or []} for r in (res_a, res_b))
    pairs, same = [], []
    for k in sorted(set(va) & set(vb)):
        pa, pb = point(va[k], part), point(vb[k], part)
        if pa is None or pb is None:
            continue
        if pa["n_nodes"] == pb["n_nodes"]:
            same.append(dict(key=k, identical=pa["yr"] == pb["yr"] and pa["conv_hub"] == pb["conv_hub"]))
            continue
        if not (pa["r_peak"] == pb["r_peak"] and pa["z_peak"] == pb["z_peak"]):
            continue
        fa = pa["yr"] * (1.0 + pa["conv_hub"]) if pa["conv_hub"] is not None and abs(pa["conv_hub"]) <= CONV_LIM else None
        fb = pb["yr"] * (1.0 + pb["conv_hub"]) if pb["conv_hub"] is not None and abs(pb["conv_hub"]) <= CONV_LIM else None
        pairs.append(dict(key=k, n_nodes=[pa["n_nodes"], pb["n_nodes"]], yr=[pa["yr"], pb["yr"]], d_base=_r(pb["yr"] / pa["yr"] - 1.0, 4),
                          conv=[pa["conv_hub"], pb["conv_hub"]], d_fine=_r(fb / fa - 1.0, 4) if fa and fb else None,
                          n_avg_elems=[pa["n_avg_elems"], pb["n_avg_elems"]]))
    db = [p["d_base"] for p in pairs]
    df = [p["d_fine"] for p in pairs if p["d_fine"] is not None]
    sg = lambda d: _r(math.sqrt(sum(x * x for x in d) / len(d) / 2.0), 3) if d else None   # noqa: E731
    return dict(runs=list(names), part=part, pairs=pairs, same_mesh=same, sigma_base=sg(db), sigma_fine=sg(df), sigma_all=sg(db + df),
                n_base=len(db), n_fine=len(df), noise_sigma=NOISE_SIGMA,
                rule="пары детали с той же точкой пика (r, z) и другим числом узлов; base - yr, fine - yr·(1 + conv) при |conv| <= "
                     "CONV_LIM в обоих; σ = rms(отн. разности пары)/√2 (разность двух независимых ошибок)",
                note="оценка: в парах менялся и угол лопатки (не только сетка) - σ скорее сверху; выборка мала (одна пара +1,5 % "
                     "задаёт σ base); same_mesh - пары с тем же числом узлов: счёт побитно тот же (детерминирован)")


def expect(cases_doc, tol=TOL, calib=None, noise_n=NOISE_N, evidence=None):
    """предсказание до счёта по числам исходного итога (lame_src, сетка base): r_пика не меняется с s (исключение пика - как при
    s = 1); исход колеса и серии по правилу (wheel_verdict, k_hub_check) при сценариях SCENARIOS (без шума) и в мирах NOISE_WORLDS с
    шумом перестроения сетки (σ NOISE_SIGMAS, noise_n розыгрышей); допуск колеса, полоса Ричардсона и различимость; evidence -
    оценка шума по итогам 3D (remesh_evidence)"""
    sw = {x["wheel"]: x for x in ((calib or {}).get("l3_gate") or {}).get("solid_wheels") or []}
    k_hub = float(calib["k_hub"]) if calib else None
    rows, per_sc, noise_seq, noise_near = [], {}, {}, {}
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
        spts = scenario_points(src, scales)
        for k, (ys, cs) in spts.items():
            r = wheel_verdict(w, src, {s: _synth(src, s, ys[s], cs[s]) for s in scales}, tol)
            per_sc.setdefault(k, []).append(r)
            ph, cal = r["physics"], r["calibration"]
            sc[k] = dict(verdict=r["verdict"], dev_fine=_c(ph.get("dev")), dev_base=_c(r.get("dev_base")),
                         mesh_term=_c((r.get("fine") or {}).get("mesh_term")), tol_wheel=_c(ph.get("tol")), resolvable=ph.get("resolvable"),
                         in_rich_band=ph.get("in_rich_band"), reading=r["reading"], excluded=r["excluded"], why=r.get("why") or [],
                         factor_measured_base=cal.get("factor_measured"), share_fine=_c(ph.get("share_fine")),
                         bore_effect_base=_c(r.get("bore_effect_ratio")), bore_effect_fine=_c((r.get("fine") or {}).get("bore_effect_ratio")),
                         mesh_term_cap=_c(ph.get("mesh_term_cap")),
                         yr={f"{s:g}": _r(ys[s]) for s in scales}, conv={f"{s:g}": _c(cs[s]) for s in scales})
            if k in RICH_K_OF:
                sc[k]["k"] = _r(RICH_K_OF[k][3], 4)
            if cw and cal.get("applicable"):
                km = float(cw["k_yr_raw"]) / float(cal["factor_measured"])
                sc[k].update(k_yr_measured=_r(km, 5), k_hub_changes=(km > k_hub) if (k_hub and cw.get("used")) else None)
        nnear = {}
        nz = noise_runs(w, src, scales, spts, tol, n=noise_n, near_out=nnear)
        noise_seq[w], noise_near[w] = nz, nnear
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
        cap, rg = mesh_term_cap(src), rich_guard(src)
        if bb_f is not None and cap is not None:
            lo, hi = tol + abs(bb_f), tol + cap + abs(bb_f)
            guard, side = rg
            g_no = guard if side > 0.0 else 0.0
            sh = [max(1.0 - SHARE_BAND, share_of_dev(hi, L[1.0])), min(1.0 + SHARE_BAND, share_of_dev(-hi, L[1.0]))]
            sh0 = [max(1.0 - SHARE_BAND, share_of_dev(lo, L[1.0])), min(1.0 + SHARE_BAND, share_of_dev(-lo, L[1.0]))]
            tol_pre = dict(rule=f"{tol:g} + |mesh_term| + |ball_fine|, |mesh_term| <= mesh_term_cap = |conv(1) источника| + MT_NOISE "
                                f"{MT_NOISE:.4f} = {cap:.4f} (больше - не решено; mesh_term 0, если ошибка сетки от отверстия не "
                                f"зависит; ≈ −conv(1) = {-conv:+.4f}, если base при s < 1 разрешает отверстие, а при s = 1 - нет); за "
                                f"допуском на стороне conv(1) - полоса Ричардсона rich_guard = (K_MAX − 1)·|conv(1)| = {guard:.4f} (не "
                                "решено)",
                           ball_fine=_r(abs(bb_f)), mesh_term_cap=_r(cap), rich_guard=_r(guard), rich_side=side, range=[_r(lo), _r(hi)],
                           reject_beyond=[_r(lo + guard), _r(hi + guard)], no_effect_dev=_r(d_no),
                           margin_min=_r(d_no - hi), margin_mesh_term0=_r(d_no - lo),
                           no_effect_rejectable=[bool(lo + g_no < d_no), bool(hi + g_no < d_no)],
                           mesh_term_no_effect_rejectable_max=_r(max(0.0, d_no - lo - g_no)),
                           share_band=[1.0 - SHARE_BAND, 1.0 + SHARE_BAND],
                           confirm_share=[_r(sh[0], 3), _r(sh[1], 3)], confirm_share_mesh_term0=[_r(sh0[0], 3), _r(sh0[1], 3)],
                           share_no_effect=_r(share_of_dev(d_no, L[1.0]), 3),
                           note="различимость (правило, а не оценка): подтверждённое колесо показывает на сетке fine долю Ламе в "
                                "confirm_share (при наибольшем допуске; при mesh_term 0 - confirm_share_mesh_term0) - не меньше половины и не "
                                "больше полутора влияний Ламе; «отверстие не влияет» (доля share_no_effect) не подтверждается, пока допуск < "
                                "D_no, а отвергается, только если D_no за полосой Ричардсона (no_effect_rejectable: при mesh_term 0 и на "
                                "пределе; mesh_term_no_effect_rejectable_max - наибольший |mesh_term|, при котором ещё отвергается); "
                                "«половина Ламе» лежит на краю - от Ламе не отличается")
        und = [k for k in LAME_TRUE if k in sc and sc[k]["verdict"] != "подтверждена"]
        false_rej = [k for k in LAME_TRUE if k in sc and sc[k]["verdict"] == "отвергнута"]
        no_und = [k for k in NO_EFFECT if k in sc and sc[k]["verdict"] != "отвергнута"]
        decidable = decidable_from({k: v["verdict"] for k, v in sc.items()})
        rich = None if unconv else {fam: rich_scan(w, src, scales, tol, fam) for fam in RICH_FAMS}
        if unconv:
            expected = ("не решено: в источнике |conv| > %g (hub_unconverged) - сетка не сошлась%s" %
                        (CONV_LIM, "; колесо не в калибровке - справочно, в сводный вердикт не входит" if excl else ""))
        elif decidable:
            expected = f"физика: при Ламе ({len([k for k in LAME_TRUE if k in sc])} сценариев) - подтверждена; если отверстие не влияет - отвергнута"
        else:
            expected = ("не решено априори: " + (f"при Ламе в сценариях {', '.join(und)} - "
                                                   f"{' / '.join(sorted({sc[k]['verdict'] for k in und}, key=_ORDER.get))} (в остальных - "
                                                   "подтверждена)" if und else "при Ламе - подтверждена во всех сценариях")
                        + (f"; без влияния отверстия в {', '.join(no_und)} - не решено (D_no в полосе Ричардсона: «не влияет» не "
                           "отвергается)" if no_und else "; без влияния отверстия - отвергнута")
                        + (f"; ЛОЖНОЕ «отвергнута» при Ламе: {', '.join(false_rej)}" if false_rej else "")
                        + " - сила проверки, а не ложное подтверждение")
        kh = None
        if cw and k_hub:
            kh = dict(k_yr_calib=cw.get("k_yr"), k_yr_raw=cw.get("k_yr_raw"), used=cw.get("used"), k_hub=k_hub,
                      dev_sets_k_hub=_r(k_hub / float(cw["k_yr"]) - 1.0) if cw.get("used") else None,
                      k_hub_l3raw=_num(((calib or {}).get("l3_gate") or {}).get("k_hub_l3raw")),
                      note="dev_base больше dev_sets_k_hub - замеренный k_yr колеса (множитель base) выше общего k_hub (k_hub_check "
                           "changed; оценка); k_yr_measured сценария выше k_hub_l3raw или множитель base < 1 - вариант c не "
                           "консервативен (l3raw_check)")
        rows.append(dict(wheel=w, yr_s1=y, r_bore_mm=_r(r_b0 * 1e3, 4), r_peak_mm=_r(rp * 1e3, 4), r_peak_over_r_bore=_r(rp / r_b0, 4),
                         lame_s1=_r(L[1.0]), lame_calib=src.get("lame_calib"), calib_used=src.get("calib_used"), yr0_lame=_r(y / L[1.0]),
                         conv_hub_s1=conv, basis=dict(physics="fine", calibration="base"),
                         units="yr - сетка base (сырой yr ступицы, как калибровка и вердикт L3); физика - yr·(1 + conv)",
                         double_sided=src.get("double_sided"), back_face=src.get("back_face"), expected=expected,
                         decidable=decidable and not unconv, a_priori=None if (decidable and not unconv) else "не решено",
                         undecided_lame_true=und, false_reject_lame_true=false_rej, no_effect_not_rejected=no_und, richardson=rich,
                         excluded_expected=excl, scenarios=sc, ball=ball, tol_wheel=tol_pre, k_hub=kh,
                         noise={wd: {sg: _freq(q, nnear[wd][sg]) for sg, q in v.items()} for wd, v in nz.items()},
                         pred={f"{s:g}": dict(lame=_r(L[s]), yr=_r(y / L[1.0] * L[s]), drop_vs_s1=_r(L[s] / L[1.0] - 1.0),
                                              yr_ball=_r(sc["base_lame_ball"]["yr"][f"{s:g}"]) if "base_lame_ball" in sc else None)
                               for s in scales},
                         no_effect=dict(yr_all_s=y, dev=sc["no_effect"]["dev_fine"], verdict=sc["no_effect"]["verdict"]),
                         note="pred - сетка base, если она следует Ламе (yr - в точке, yr_ball - осреднение по шару base, оценка); "
                              "сценарии - исход того же правила на числах источника; noise - доли вердиктов с шумом перестроения сетки"))
    inc = [r["wheel"] for r in rows if not r["excluded_expected"]]
    dmap = {r["wheel"]: r["decidable"] for r in rows}
    agg = {k: aggregate([dict(wheel=r["wheel"], verdict=r["verdict"], excluded=r["excluded"], decidable=dmap[r["wheel"]],
                              physics=r["physics"]) for r in v]) for k, v in per_sc.items() if len(v) == len(rows)}
    soft = {k: soften_check(v, calib, tol)["ok"] for k, v in per_sc.items() if len(v) == len(rows) and soften_check(v, calib, tol)}
    nagg = {}
    for world in NOISE_WORLDS:
        for sg in (f"{x:g}" for x in NOISE_SIGMAS):
            seqs = [(r["wheel"], noise_seq[r["wheel"]].get(world, {}).get(sg)) for r in rows]
            if any(q is None for _, q in seqs):
                continue
            ex = {r["wheel"]: r["excluded_expected"] for r in rows}
            dc = {r["wheel"]: r["decidable"] for r in rows}
            draws, weak, down = [], [], []
            for i in range(noise_n):
                rr = [dict(wheel=wh, verdict=q[i], excluded=ex[wh], decidable=dc[wh],
                           physics=dict(reject_near_guard=noise_near[wh][world][sg][i])) for wh, q in seqs]
                d, rj = aggregate(rr), rejection(rr)
                draws.append(d)
                weak.append(d == "отвергнута" and rj["weak"])
                down.append(d == "не решено" and rj["undecided_near_only"])
            nagg.setdefault(world, {})[sg] = _freq(draws, weak, down)
    cal = {}
    if calib:
        for k, v in per_sc.items():
            kh = k_hub_check(v, calib)
            cal[k] = dict(k_hub_changed=kh["changed"], k_hub_measured=kh["k_hub_measured"], k_hub_measured_from=kh["k_hub_measured_from"],
                          k_hub_l3raw_changed=kh["k_hub_l3raw_changed"], l3raw_conservative=kh["l3raw_conservative"],
                          k_hub_l3raw_measured=kh["l3raw_check"]["k_hub_l3raw_measured"],
                          l3raw_not_conservative=kh["l3raw_check"]["not_conservative"])
    rich_note = dict(
        k_rule="k = r^p/(1 − r^p): остаточная ошибка сетки fine при s = 1 в долях conv(1) = σ_fine/σ_base − 1 (Ричардсон: σ_точн − σ_fine "
               "= (σ_fine − σ_base)·r^p/(1 − r^p), r = h_fine/h_base)",
        r=dict(peak=FINE_RAV_K, nodes=RICH_R_NODES, note="peak - размер у пика на задней грани = h_лопатки (geom3d: min(h_hub, h_b·(1 + "
                                                         "grow·dmin/h_b))), r = k_blade fine/base 0,65; nodes - (n_base/n_fine)^(1/3) "
                                                         "колёс серии 0,729-0,733"),
        p=list(RICH_P), p_note="порядок сходимости σ пика C3D10: 2 - асимптотика, 1 - до асимптотики (3-9 элементов в шаре осреднения, "
                               "пик на свободной грани); p < 1 не записан",
        ks={f"{tag}_p{p:g}": _r(k, 4) for tag, r, p, k in RICH_KS}, k_max=_r(K_MAX, 4),
        k_range=[_r(min(x[3] for x in RICH_KS), 4), _r(K_MAX, 4)],
        guard=RICH_GUARD_RULE,
        note="правдоподобный k - 0,73-2,70; полоса Ричардсона (K_MAX − 1)·|conv(1)| за допуском - «не решено», поэтому при k <= K_MAX "
             "ложного «отвергнута» при Ламе нет без шума; с шумом перестроения сетки у k = K_MAX нерешаемые колёса отказывают у края "
             "полосы - при подтверждении решаемых это «не решено» (круг 7, noise.aggregate rich_own_nodes_p1, ключ «не решено: отказ "
             "нерешаемых у края»), остаток - «отвергнута» (ключ «отвергнута у края» - слабое); при p < 1 (k > 2,70) - возможно и без "
             "шума (rich_scan k_first_rejected)")
    return dict(title="Ожидание серии l3_lame до счёта (предсказание Ламе по числам исходного итога 3D)", rule=RULE,
                rule_physics=RULE_PHYSICS, rule_calibration=RULE_CALIB, scope=SCOPE, tol=tol, conv_phys=CONV_PHYS, fine_rav_k=FINE_RAV_K,
                share_band=SHARE_BAND, mesh_term_cap_rule=MT_CAP_RULE, rich_guard_rule=RICH_GUARD_RULE, scenarios=SCENARIOS,
                lame_true=list(LAME_TRUE), no_effect=list(NO_EFFECT), richardson=list(RICH), richardson_k=rich_note,
                lame_check_sha256=code_sha(), pinned=pinned_constants(tol),
                wheels=rows, aggregate_wheels=inc, aggregate_expected=dict(sorted(agg.items())),
                soften_expected=dict(sorted(soft.items())) if soft else None,
                noise=dict(worlds=list(NOISE_WORLDS), sigma=NOISE_SIGMA, sigmas=list(NOISE_SIGMAS), n=noise_n, seed=NOISE_SEED,
                           mt_noise=_r(MT_NOISE), aggregate=nagg, evidence=evidence,
                           model="у каждого значения yr (base и fine) при каждом s - своя ошибка σ·N(0, 1), независимо; s = 1 - итог "
                                 "источника (мир s < 1 делится на неизвестную ошибку s = 1); розыгрыши колёс независимы, сводный - по "
                                 "номеру розыгрыша по правилу сводного (AGG_RULE, решаемость - wheels[].decidable); доли вердиктов - "
                                 "оценка (σ - оценка по парам v33/v34); сводный: «отвергнута у края» - доля «отвергнута» слабое "
                                 "(rejection weak), «не решено: отказ нерешаемых у края» - доля «не решено», где отвергли только "
                                 "нерешаемые колёса у края своей полосы, а решаемые подтвердили; колесо: «отвергнута у края» - доля "
                                 "«отвергнута» с reject_near_guard (у решаемого колеса отказ всё равно сильный)"),
                a_priori_undecided=[r["wheel"] for r in rows if r["a_priori"] and not r["excluded_expected"]],
                calibration_expected=dict(sorted(cal.items())) if calib else None,
                note="предсказание - оценка тонкого диска; пик ступицы при s < 1 - в той же области, что при s = 1 (исключение "
                     "2·r_отв(s = 1)); r_пика при s < 1 может сместиться - check берёт свой r_пика, а смещение больше R_av - «не решено»; "
                     "aggregate_expected - вердикт физики по сценарию без шума; noise.aggregate - доли сводного вердикта с шумом; "
                     "calibration_expected - k_hub_check по множителю base в сценарии; soften_expected - условие смягчения c -> a")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("check")
    a.add_argument("--results", required=True, help="слитый итог fea_mass merge (fea3d_results_l3_lame.json.gz)")
    a.add_argument("--cases", required=True)
    a.add_argument("--calib", default=CALIB, help="калибровка L1 v3.5 (пересчёт k_hub); 'none' - без пересчёта")
    a.add_argument("--out", default=None)
    a.add_argument("--tol", type=float, default=TOL)
    a.add_argument("--expect", default=None, help="ожидание до счёта (lame_expect_l3_lame.json): сверка правила pin_check")
    a.add_argument("--strict", action="store_true", help="отказ, если правило не то, что записано в --expect (или --expect нет)")
    b = sub.add_parser("expect")
    b.add_argument("--cases", required=True)
    b.add_argument("--calib", default=CALIB)
    b.add_argument("--out", default=None)
    b.add_argument("--noise-n", type=int, default=NOISE_N, help="розыгрышей шума перестроения сетки на колесо, мир и σ")
    x = ap.parse_args(argv)
    cases_doc = _load(x.cases)
    cal = None if x.calib in (None, "", "none") else _load(x.calib)
    if x.cmd == "check":
        ed = None if x.expect in (None, "", "none") else _load(x.expect)
        out = check(_load(x.results), cases_doc, _sha(x.cases), x.tol, cal, expect_doc=ed, expect_sha=_sha(x.expect) if ed else None,
                    strict=x.strict)
        out.update(results=os.path.basename(x.results), results_sha256=_sha(x.results), cases=os.path.basename(x.cases))
        if ed is not None:
            out.update(expect=os.path.basename(x.expect))
    else:
        out = expect(cases_doc, calib=cal, noise_n=x.noise_n)
        out.update(cases=os.path.basename(x.cases), cases_sha256=_sha(x.cases))
    if cal is not None:
        out.update(calib=os.path.basename(x.calib), calib_sha256=_sha(x.calib))
    txt = json.dumps(out, ensure_ascii=False, indent=1)
    if x.out:
        with open(x.out, "w", encoding="utf-8") as fh:
            fh.write(txt + "\n")
    if x.cmd == "check":
        if out.get("pin") and not out["pin"]["ok"]:
            print("ВНИМАНИЕ: правило проверки не то, что записано до счёта: " + "; ".join(out["pin"]["diffs"]))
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
