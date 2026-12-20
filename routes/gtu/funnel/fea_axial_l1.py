#!/usr/bin/env python3
"""Воронка, уровень 1 v3.6 KV-3: осевые диски турбины газогенератора и силовой турбины в CalculiX. Всё - оценка.

Быстрая модель уровня 1 (strength_l1.disc_axial) проектирует диск осевой ступени равнопрочным по Стодоле в плоском
напряжённом состоянии: σr = σθ = σ_d по всему диску, σ_d = min(σв(T обода)/1,2², длительная прочность за RUPTURE_H при
T обода - dT_cap), толщина обода t_об = F/(2πRσ_d) под тягу лопаток F, профиль t(r) = t_ст·exp(-ρω²r²/(2σ_d)) от оси (диск
сплошной) до R, весь диск - при температуре обода, термических напряжений нет. CalculiX до этого модуля осевые диски не
считал (merge_l1.fea_cases: только колёса компрессора и радиальные колёса турбины, прогон d0ff).

Здесь тот же диск считается осесимметричной моделью ../platform/fea/disk.py (CAX8, ccx 2.21, локально, один поток на
расчёт):
  * профиль - равнопрочный уровня 1 из записи strength.<turb|pt>.disc: t(r) = t_ст·exp(-a·(r/R)²), a = ln(t_ст/t_об) =
    ρω²R²/(2σ_d), N_PROF точек, pchip; ω = U_обода/R, ρ = 2σ_d·a/U² (из самой записи; сверка с make_model.MAT);
  * нагрузка на ободе - тяга лопаток F = 2πR·t_об·σ_d, растягивающее давление p = F/(2πR·t_об) = σ_d на торце обода;
  * материал - как уровень 1: свойства IN-713C из materials.json (E, ν, α, σв без сдвига, как strength_l1._uts), плотность
    диска уровня 1; длительная прочность - кривая уровня 1 strength_l1.rupture_hours при T - dT_cap в узлах решения
    (node_lives; все узлы - то же, что funnel_l2.creep_l1_nodes, сверка в каждом расчёте). disk.py сдвиг кривой не умеет (его
    LMP подгоняет точки, а сдвиг T точками не выражается - funnel_l2.alloy_material), поэтому его собственный ресурс по
    IN-713C без сдвига записан рядом (life_in713c_h) как справка;
  * правило ресурса - по Мизесу во всех узлах, кроме зоны угла торца обода: равномерное давление на торце несовместимо с
    наклонной свободной гранью (в углу σr = p и σ·n = 0 на грани одновременно не выполняются), значение в углу не сходится по
    сетке. Зона - узлы ближе CORNER_FRAC·t_об к углу (R, ±t_об/2): ввод нагрузки по Сен-Венану. CORNER_FRAC = 1/4 - принятое
    условие, не подобранное: по трём сеткам сходятся и 1/8, и 1/4, и 1/2 (mesh_convergence.corner_frac), не сходится только
    значение по всем узлам; от размера зоны вердикт зависит - чувствительность CORNER_SENS. Ресурс по всем узлам (life_all_h),
    по зонам CORNER_SENS и по телу диска r ≤ R - t_об (life_body_h, вне ввода нагрузки по Сен-Венану) - рядом; отказ только у
    обода (r > R - t_об) - оценка, нужен расчёт обода с замком;
  * поле температур - обод при T_rim_C уровня 1, центр холоднее на перепад Δ. Температуры центра в записи уровня 1 нет: поле
    взято у теплового расчёта disc_thermal.py v1.1 (прогон AWS a5a5) по 97 дискам L2 v3.1 того же вида (турбина газогенератора
    / силовая турбина, колонка solid_purge) - нормированный профиль средней плоскости θ(r/R) = (T_об - T(r))/Δ диска-источника
    со своим перепадом: T(r) = T_об - Δ·θ(r/R). Члены полосы (BAND): диски-источники с наименьшим, срединным и наибольшим
    перепадом (lo, med, hi) и с самым крутым и самым пологим профилем у обода (steep, flat - наибольшая и наименьшая доля
    перепада θ(1/2), набранная к R/2). Вердикт (MAIN) - огибающая полосы: наименьшие запас и ресурс из пяти членов (как вердикт
    дисков L2 v3.2 - огибающая членов, решение d9). Чувствительность: iso - Δ = 0 (поле быстрой модели); l2 - Δ =
    funnel_l2.T_HUB_DROP по квадрату радиуса (вердикт L2 v3.1, оценка frame3); qlo, qmed, qhi - прежняя форма этого модуля:
    перепад lo, med, hi по квадрату радиуса, T = T_об - Δ·(1 - (r/R)²) (θ(1/2) = 0,75 против 0,92-0,96 у источника).

Правила (как merge_l1.apply_fea_results для колёс): запас по разрушающей частоте при 120 % >= FEA_BURST_MIN и местный ресурс
life_local_h >= FEA_LIFE_MIN_H (25 000 ч). Итог диска - в формате funnel_l1_fea_results.json с частями «aturb» и «apt»;
повторное слияние - merge_l1.remerge_csv по итогу d0ff + осевым дискам.

Запуск (денег не тратит: AWS не нужен и не вызывается, ccx - локально):
  python3 fea_axial_l1.py                       план: что будет посчитано, без счёта
  python3 fea_axial_l1.py method-check          проверка способа (тонкие диски: равнопрочный и постоянной толщины)
  python3 fea_axial_l1.py run --workers 3       полный счёт -> l1_v36_fea_axial.json, l1_v36_fea_axial_results.json,
                                                l1_v36_fea_axial_remerge.json (время по шагам - timings итога)
  python3 fea_axial_l1.py verify --n 2          повтор ccx для n случаев итога и сверка с записанным
"""
import argparse, csv, hashlib, json, math, os, shutil, sys, tempfile, time
from collections import Counter, defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(GTU))
FEA = os.path.join(GTU, "platform", "fea")
for _p in (HERE, FEA):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import strength_l1 as ST          # noqa: E402
import funnel_l2 as F2            # noqa: E402
import merge_l1 as MG             # noqa: E402
import disk as DK                 # noqa: E402

VER = "L1 v3.6"
CSV36 = os.path.join(HERE, "aws", "l1_v36", "funnel_l1_KV-3_m3805.csv")
TOP50 = os.path.join(HERE, "aws", "l1_v36", "funnel_l1_top50_KV-3_m3805.json")
FEA36 = os.path.join(HERE, "aws", "l1_v36", "fea_20261219T211455Z-d0ff", "funnel_l1_fea_results.json")
REMERGE36 = os.path.join(HERE, "l1_v36_fea_life_remerge.json")
SELECT_L0 = os.path.join(HERE, "l0_aws_v3e", "funnel_l0_select_KV-3_n200000.json")
JOBS_L1 = os.path.join(HERE, "jobs_l1_v36.json")
THERMAL = os.path.join(FEA, "disc_thermal_l2v31_results.json")
MATERIALS = os.path.join(FEA, "materials.json")
OUT = os.path.join(HERE, "l1_v36_fea_axial.json")
OUT_RESULTS = os.path.join(HERE, "l1_v36_fea_axial_results.json")
OUT_REMERGE = os.path.join(HERE, "l1_v36_fea_axial_remerge.json")

PARTS = (("turb", "aturb"), ("pt", "apt"))      # strength.<вид> уровня 1 -> часть ключа итога (не пересекается с comp*, turb d0ff)
MESH = dict(F2.MESH_L2)                          # 80 × 12, как уровень 2 (уровень 1 для колёс - 40 × 6)
MESH_FINE = dict(nr=160, nz=24)                  # вторая сетка: сходимость
MESH_FINE2 = dict(nr=320, nz=48)                 # третья сетка: сходимость значения правила у обода (угол торца не сходится)
N_PROF = 41                                      # точек равнопрочного профиля (pchip между ними)
THIN_SCALE = 0.02                                # проверка способа: тот же профиль, толщина × 0,02 - тонкий диск (плоское напряжённое)
WEB_FRAC = 0.9                                   # «полотно» тонкого равнопрочного диска: r <= 0,9 R средней плоскости (у торца обода
#                                                  тонкого диска - пограничный слой толщиной ~t, мельче элемента)
METHOD_TOL = 5e-3                                # допуск проверки способа: отклонение напряжений средней плоскости <= 0,5 % σ_d
HOOP_TOL = 1e-3                                  # σθ,ср / σ_d - 1 (равновесие полудиска; ворота disk.py - 1e-3)
BURST_ISO_TOL = 1e-3                             # запас при 120 % CalculiX против быстрой модели при равномерной температуре
CORNER_FRAC = 0.25                               # зона угла торца обода (ввод нагрузки): узлы ближе CORNER_FRAC·t_об к углу (R, ±t_об/2)
CORNER_SENS = (0.125, 0.5)                       # другие размеры зоны угла (доли t_об) - чувствительность; 0 - все узлы (life_all_h)
RIM_T = 1.0                                      # обод по Сен-Венану: r > R - RIM_T·t_об (ввод нагрузки сказывается на длине ~ t_об);
#                                                  тело диска - r <= R - t_об
CONV_TOL = 0.01                                  # сходимость: |значение 320×48 / 160×24 - 1| <= 1 %
CONV_RELEVANT = 10.0                             # сходимость по ресурсу - у значений, где наименьшее из трёх сеток <= 10 × LIFE_MIN_H:
                                                 # выше вердикт не меняется (тело диска с ресурсом ~1e10 ч - вне сводки, в rows)
FIELDS = ("iso", "lo", "med", "hi", "steep", "flat", "l2", "qlo", "qmed", "qhi")
BAND = ("lo", "med", "hi", "steep", "flat")      # члены вердикта: поля теплового расчёта (диски-источники со своими Δ и θ)
QBAND = ("qlo", "qmed", "qhi")                   # прежняя форма (квадрат радиуса) - чувствительность
MAIN = "envelope"                                # вердикт - огибающая полосы BAND
QMAIN = "qenvelope"                              # огибающая QBAND - прежний вердикт (с правилом этой версии и по всем узлам)
ENVS = {MAIN: BAND, QMAIN: QBAND}
UNIFORM_MEMBER = "steep"                         # проверка способа у обода: поле члена с самым крутым профилем у обода
ISO_BURST_TOL = F2.SENS_BURST_TOL                # допуск запаса только в поле iso: там запас = быстрой модели по построению (равновесие
#                                                  полудиска), у дисков, выбранных по разрушению, - ровно 1,0; шум ccx (1e-7) - не отказ
THERMAL_COL = "solid_purge"
LIFE_MIN_H = MG.FEA_LIFE_MIN_H
BURST_MIN = MG.FEA_BURST_MIN
FINE_BAND = (0.5, 2.0)                           # вторая и третья сетки - у дисков с ресурсом вердикта в [0,5; 2] × LIFE_MIN_H и у дисков,
#                                                  где отказ - только в зоне угла (ресурс по всем узлам < LIFE_MIN_H <= правила)
MIN_CURVE_X2 = 2.0                               # справка: «минимальная ×2» вердикта дисков L2 v3.3 (ресурс / 2 >= LIFE_MIN_H)
ROUND_HALF = 5e-7                                # оси оптимизации в CSV - round(x, 6) (funnel_l1, CONT_AXES): половина шага округления
ROUND_SIGNS = ((1,), (-1,), (1, -1), (-1, 1))    # сдвиги осей на ±ROUND_HALF при проверке пересчёта точек с другими правилами


def _ckey(f):
    return "life_c" + f"{f:g}".replace(".", "") + "_h"


LIFE_SENS_KEYS = tuple(_ckey(f) for f in CORNER_SENS)          # life_c0125_h, life_c05_h
LIFE_KEYS = ("life_local_h", "life_all_h", "life_body_h") + LIFE_SENS_KEYS + ("life_rim_mid_h", "life_s1_h", "life_s1_all_h")
CASE_KEEP = ("burst_margin_120", "life_local_h", "life_at", "life_zone", "life_extrapolated", "life_all_h", "life_all_at",
             "life_body_h") + LIFE_SENS_KEYS + ("life_rim_mid_h", "life_s1_h", "life_s1_all_h", "life_s1_at", "vm_max_MPa",
                                                "hoop_mean_MPa", "uts_mean_MPa", "life_in713c_h", "equilibrium_ok", "gate_equilibrium",
                                                "mid_dev_web")
#                                                  поля случая в итоговом JSON (сетка - в method.mesh, пометки disk.py - сводкой flags)
SENS = (("iso", "life_local_h"), ("med", "life_local_h"), ("l2", "life_local_h"), (QMAIN, "life_local_h"), (QMAIN, "life_all_h"),
        (MAIN, "life_all_h"), (MAIN, LIFE_SENS_KEYS[0]), (MAIN, LIFE_SENS_KEYS[1]), (MAIN, "life_body_h"))
#                                                  повторное слияние - чувствительность (во временной папке): (вид, ресурс)
FIELD_TEXT = {
    "iso": "равномерная температура обода (поле быстрой модели уровня 1)",
    "lo": "диск-источник теплового расчёта disc_thermal v1.1 (L2 v3.1, тот же вид) с наименьшим перепадом «обод - ступица»: свои Δ и θ",
    "med": "диск-источник теплового расчёта disc_thermal v1.1 (L2 v3.1, тот же вид) со срединным перепадом (нижняя медиана): свои Δ и θ",
    "hi": "диск-источник теплового расчёта disc_thermal v1.1 (L2 v3.1, тот же вид) с наибольшим перепадом: свои Δ и θ",
    "steep": "диск-источник теплового расчёта disc_thermal v1.1 (L2 v3.1, тот же вид) с самым крутым у обода профилем (наибольшее θ(1/2)): "
             "свои Δ и θ",
    "flat": "диск-источник теплового расчёта disc_thermal v1.1 (L2 v3.1, тот же вид) с самым пологим у обода профилем (наименьшее θ(1/2)): "
            "свои Δ и θ",
    "l2": "центр холоднее обода на funnel_l2.T_HUB_DROP по квадрату радиуса (вердикт L2 v3.1, оценка frame3)",
    "qlo": "прежняя форма: наименьший перепад теплового расчёта по квадрату радиуса",
    "qmed": "прежняя форма: срединный перепад теплового расчёта (медиана) по квадрату радиуса",
    "qhi": "прежняя форма: наибольший перепад теплового расчёта по квадрату радиуса",
    "envelope": "огибающая lo, med, hi, steep, flat: наименьшие запас и ресурс (вердикт)",
    "qenvelope": "огибающая qlo, qmed, qhi: прежняя форма поля (чувствительность)",
}


def burst_min_of(view):
    """порог запаса при 120 % вида: в iso - с допуском ISO_BURST_TOL, в остальных - BURST_MIN без допуска"""
    return BURST_MIN - ISO_BURST_TOL if view == "iso" else BURST_MIN


LIFE_SHORT = dict({"life_all_h": "all", "life_body_h": "body"}, **{k: f"c{f:g}" for f, k in zip(CORNER_SENS, LIFE_SENS_KEYS)})


def sel_name(view, life_key):
    """имя вида повторного слияния: поле или огибающая; ресурс не по правилу - через «/» (all, body, c0.125, c0.5)"""
    return view if life_key == "life_local_h" else f"{view}/{LIFE_SHORT[life_key]}"


# =========================================================================== вход
def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def rel(p):
    a = os.path.abspath(p)
    return os.path.relpath(a, REPO) if a.startswith(REPO + os.sep) else os.path.basename(p)


def hub_drops(path=THERMAL, col=THERMAL_COL):
    """перепад «обод - ступица» (средняя плоскость), K, теплового расчёта disc_thermal.py по дискам осевых ступеней L2 v3.1:
    наименьший, срединный (медиана), наибольший - по виду диска (turb - турбина газогенератора, pt - силовая); поля qlo, qmed, qhi"""
    d = json.load(open(path, encoding="utf-8"))
    out = {}
    for kind in ("turb", "pt"):
        xs = sorted(float(x["thermal"][col]["summary"]["dT_rim_hub_K"]) for x in d["discs"] if x["kind"] == kind)
        if not xs:
            raise ValueError(f"{path}: нет дисков вида {kind} в колонке {col}")
        out[kind] = dict(n=len(xs), lo=xs[0], med=float(np.median(xs)), hi=xs[-1])
    return out


def thermal_members(path=THERMAL, col=THERMAL_COL):
    """члены полосы по виду диска - диски-источники теплового расчёта disc_thermal.py (L2 v3.1) со своими перепадом Δ (dT_rim_hub_K
    средней плоскости) и нормированным профилем средней плоскости θ(ρ) = (T(R) - T(ρR)) / (T(R) - T(0)), ρ = r/R (θ = 0 на ободе, 1 в
    центре): lo, med, hi - наименьший, срединный (нижняя медиана: сам диск, не среднее двух) и наибольший Δ; steep, flat - наибольшая и
    наименьшая доля перепада θ(1/2), набранная к R/2 (профиль круче или положе всего у обода). Сводка - θ(1/2) по всем дискам вида"""
    d = json.load(open(path, encoding="utf-8"))
    out = {}
    for kind in ("turb", "pt"):
        xs = []
        for x in d["discs"]:
            if x["kind"] != kind:
                continue
            th = x["thermal"][col]
            r = np.asarray(th["midplane"]["r_mm"], float)
            T = np.asarray(th["midplane"]["T_C"], float)
            theta = (T[-1] - T) / (T[-1] - T[0])
            rho = r / r[-1]
            xs.append(dict(id=x["id"], dT_K=float(th["summary"]["dT_rim_hub_K"]), theta_half=_sig(float(np.interp(0.5, rho, theta)), 6),
                           rho=[_sig(v, 6) for v in rho], theta=[_sig(v, 6) for v in theta]))
        if not xs:
            raise ValueError(f"{path}: нет дисков вида {kind} в колонке {col}")
        n = len(xs)
        by_dT = sorted(xs, key=lambda q: (q["dT_K"], q["id"]))
        by_sh = sorted(xs, key=lambda q: (q["theta_half"], q["id"]))
        th_half = sorted(q["theta_half"] for q in xs)
        out[kind] = dict(n=n, lo=by_dT[0], med=by_dT[(n - 1) // 2], hi=by_dT[-1], steep=by_sh[-1], flat=by_sh[0],
                         theta_half=dict(min=th_half[0], median=_sig(float(np.median(th_half)), 6), max=th_half[-1]),
                         theta_half_quadratic=0.75)
    return out


def field_spec(field, kind, members, drops):
    """(перепад Δ, K; член теплового расчёта или None - форма по квадрату радиуса) поля field у диска вида kind"""
    if field == "iso":
        return 0.0, None
    if field == "l2":
        return float(F2.T_HUB_DROP), None
    if field in QBAND:
        return float(drops[kind][field[1:]]), None
    if field in BAND:
        m = members[kind][field]
        return float(m["dT_K"]), m
    raise ValueError(f"поле температур {field!r}: {FIELDS}")


# =========================================================================== случай disk.py
def geometry(disc):
    """равнопрочный диск уровня 1 из записи strength.<turb|pt>.disc: показатель a = ln(t_ст/t_об) = ρω²R²/(2σ_d), ω = U/R,
    ρ = 2σ_d·a/U², тяга лопаток F = 2πR·t_об·σ_d (так уровень 1 выбрал t_об = F/(2πRσ_d)), давление на торце обода p = σ_d"""
    R, sd, U = float(disc["R"]), float(disc["sigma_d_MPa"]) * 1e6, float(disc["U_rim"])
    ratio, t_rim = float(disc["ratio"]), float(disc["t_rim"])
    a = math.log(ratio)
    om = U / R
    F = 2 * math.pi * R * t_rim * sd
    return dict(R=R, sigma_d_Pa=sd, U=U, omega=om, rpm=om * 60 / (2 * math.pi), rho=2 * sd * a / U ** 2, a=a, ratio=ratio,
                t_rim=t_rim, t_hub=t_rim * ratio, F_blades_N=F, p_rim_MPa=F / (2 * math.pi * R * t_rim) / 1e6)


def profile(disc, n=N_PROF, scale_t=1.0):
    g = geometry(disc)
    rs = [g["R"] * k / (n - 1) for k in range(n)]
    return rs, [scale_t * g["t_hub"] * math.exp(-g["a"] * (r / g["R"]) ** 2) for r in rs]


def temperatures(disc, drop, rs, member=None):
    """T(r) = T_об - Δ·θ(r/R): θ - профиль члена теплового расчёта (линейно между его точками) или, без члена, 1 - (r/R)²"""
    R, Tr = float(disc["R"]), float(disc["T_rim_C"])
    if member is None:
        return [Tr - float(drop) * (1 - (r / R) ** 2) for r in rs]
    th = np.interp([r / R for r in rs], member["rho"], member["theta"])
    return [Tr - float(drop) * float(x) for x in th]


def material(disc, rho):
    """материал как уровень 1: свойства IN-713C (materials.json), плотность диска уровня 1, ползучесть - кривая уровня 1 со
    сдвигом dT_cap (creep_l1, считает node_lives); блок lmp IN-713C оставлен - disk.py пишет по нему свой ресурс без сдвига
    (справка, life_in713c_h)"""
    base = json.load(open(MATERIALS, encoding="utf-8"))["in713c"]
    dT = float(disc["dT_cap"])
    alloy = disc.get("material") or "in713c"
    return dict(key=f"in713c_as_{alloy}", alloy=alloy, density=rho, nu=base["nu"], E_GPa=base["E_GPa"],
                alpha_mean_1e6=base["alpha_mean_1e6"], uts_MPa=base["uts_MPa"], ys_MPa=base["ys_MPa"], lmp=base["lmp"],
                name=f"{alloy} как на уровне 1: свойства IN-713C, плотность {rho:.1f}, ползучесть - кривая уровня 1 при T {-dT:+g} K",
                creep_l1=dict(dT_cap=dT, curve="strength_l1.rupture_hours: кривая IN-713C при T - dT_cap"))


def make_case(disc, drop, name, mesh=None, scale_t=1.0, member=None):
    """случай disk.py по записи диска; member - член теплового расчёта (форма θ), без него - квадрат радиуса"""
    g = geometry(disc)
    rs, t = profile(disc, scale_t=scale_t)
    Tr = float(disc["T_rim_C"])
    T = temperatures(disc, drop, rs, member)
    return dict(name=name, material=material(disc, g["rho"]), rpm=g["rpm"], profile=dict(r=rs, t=t), profile_interp="pchip",
                blade_fill=0.0, T_C=dict(r=rs, T=T), burst_k=ST.K_BURST, rim=dict(p_MPa=g["p_rim_MPa"]), mesh=dict(mesh or MESH),
                design=dict(sigma_d_MPa=g["sigma_d_Pa"] / 1e6, F_blades_N=g["F_blades_N"], hub_drop_K=float(drop), T_rim_C=Tr,
                            T_hub_C=T[0], scale_t=scale_t, shape="квадрат радиуса" if member is None else member["id"]))


def uniform_case(disc, member, name, mesh=None):
    """проверка способа у обода: тонкий диск постоянной толщины THIN_SCALE·t_об (углы торца прямые - давление на торце
    совместимо со свободными гранями, особенности нет), те же R, ω, ρ, давление σ_d на торце; поле температур члена (Δ и θ);
    E и α постоянные (значения IN-713C при T обода): решение - плоское напряжённое Ламе с термическими напряжениями (lame_thermal)"""
    c = make_case(disc, member["dT_K"], name, mesh, THIN_SCALE, member)
    c["profile"]["t"] = [THIN_SCALE * float(disc["t_rim"])] * len(c["profile"]["r"])
    c["profile_interp"] = "linear"
    m, Tr = c["material"], float(disc["T_rim_C"])
    E, a = DK.tab_interp(m["E_GPa"], Tr)[0], DK.tab_interp(m["alpha_mean_1e6"], Tr)[0]
    m.update(E_GPa=[[0.0, E], [2000.0, E]], alpha_mean_1e6=[[0.0, a], [2000.0, a]], key=m["key"] + "_constE")
    c["design"]["uniform"] = dict(t=THIN_SCALE * float(disc["t_rim"]), E_GPa=E, alpha_1e6=a)
    return c


def lame_thermal(case, r):
    """σr, σθ (МПа) тонкого сплошного диска постоянной толщины (плоское напряжённое): давление p на ободе, вращение ω, поле T(r)
    (линейно между точками случая) при постоянных E, α (Тимошенко): σr = p + (3+ν)ρω²(R²-r²)/8 + αE(I(R)/R² - I(r)/r²),
    σθ = p + ρω²((3+ν)R² - (1+3ν)r²)/8 + αE(I(R)/R² + I(r)/r² - ΔT(r)), I(r) = ∫ΔT·r dr от 0 до r, ΔT = T - T_ref"""
    rs = np.asarray(case["profile"]["r"], float)
    dT = np.asarray(case["T_C"]["T"], float) - float(case.get("T_ref_C", 20.0))
    m = case["material"]
    E, a, nu, rho = m["E_GPa"][0][1] * 1e9, m["alpha_mean_1e6"][0][1] * 1e-6, float(m["nu"]), float(m["density"])
    om = 2 * math.pi * float(case["rpm"]) / 60
    p, R = float(case["rim"]["p_MPa"]) * 1e6, rs[-1]

    def I(x):                                    # ∫ΔT·r dr от 0 до x: на отрезке подынтегральное - квадратичное, Симпсон точен
        tot = 0.0
        for k in range(len(rs) - 1):
            lo, hi = rs[k], min(rs[k + 1], x)
            if hi <= lo:
                break
            f = lambda q: float(np.interp(q, rs, dT)) * q        # noqa: E731
            tot += (hi - lo) / 6 * (f(lo) + 4 * f(0.5 * (lo + hi)) + f(hi))
        return tot
    IR = I(R)
    out = []
    for x in r:
        q = I(x) / x ** 2 if x > 0 else 0.5 * dT[0]
        sr = p + (3 + nu) / 8 * rho * om ** 2 * (R ** 2 - x ** 2) + a * E * (IR / R ** 2 - q)
        st = p + rho * om ** 2 / 8 * ((3 + nu) * R ** 2 - (1 + 3 * nu) * x ** 2) + a * E * (IR / R ** 2 + q - float(np.interp(x, rs, dT)))
        out.append((sr / 1e6, st / 1e6))
    return out


def fast(disc):
    """быстрая модель уровня 1 в точке проекта (σ_d, T обода): запас при 120 % записи и пересчёт; ресурс кривой уровня 1 -
    не меньше RUPTURE_H по построению (ровно RUPTURE_H, если диск выбран по длительной прочности)"""
    sd, T, dT = float(disc["sigma_d_MPa"]), float(disc["T_rim_C"]), float(disc["dT_cap"])
    life, ex = ST.rupture_hours(sd, T, dT)
    uts, _ = ST._uts("in713c", T)
    return dict(burst_margin_120=float(disc["burst_margin_120"]), burst_recalc=math.sqrt(ST.K_BURST * uts / sd) / ST.OVERSPEED,
                life_h=life, life_extrapolated=ex, governed_by=disc.get("governed_by"))


def life_band(s_MPa, T_C, dT, tol=METHOD_TOL):
    """допуск ресурса, равный допуску напряжений tol: (ресурс при σ(1+tol), при σ(1-tol)) / ресурс при σ - по кривой уровня 1"""
    L = ST.rupture_hours(s_MPa, T_C, dT)[0]
    return ST.rupture_hours(s_MPa * (1 + tol), T_C, dT)[0] / L, ST.rupture_hours(s_MPa * (1 - tol), T_C, dT)[0] / L


def _sig(x, k=7):
    if x is None or isinstance(x, (bool, str)):
        return x
    x = float(x)
    if not math.isfinite(x):
        return None
    return float(f"{x:.{k}g}")


def midplane_dev(mp, sd_MPa, R_mm, web=WEB_FRAC):
    """наибольшее отклонение σr и σθ средней плоскости от σ_d (доля σ_d): на полотне r <= web·R и по всему радиусу"""
    rows = [(x, max(abs(h - sd_MPa), abs(r - sd_MPa)) / sd_MPa) for x, h, r in zip(mp["r_mm"], mp["hoop_MPa"], mp["radial_MPa"])]
    w = max((q for q in rows if q[0] <= web * R_mm + 1e-9), key=lambda q: q[1])
    a = max(rows, key=lambda q: q[1])
    return dict(web=w[1], web_at_r_mm=w[0], all=a[1], all_at_r_mm=a[0])


def node_lives(case, workdir, dT):
    """ресурс кривой уровня 1 (strength_l1.rupture_hours при T - dT) в узлах решения ccx (напряжения и температура - disk.frd,
    координаты - disk.inp) по Мизесу и по наибольшему главному (только растяжение), наименьший - по зонам:
      all - все узлы (то же, что funnel_l2.creep_l1_nodes);
      правило (life_local_h) - кроме зоны угла торца обода: узлы ближе CORNER_FRAC·t_об к углу (R, z_верх) или (R, z_низ);
      c<доля> - то же с долей из CORNER_SENS; body - тело диска r <= R - RIM_T·t_об; rim_mid - торец обода в средней плоскости.
    t_об и углы - по узлам торца (r = R). Место наименьшего - координаты, температура, расстояние до угла и напряжения узла
    (σr, σz, σθ, τrz). Бесконечный ресурс - None, σ выше вершины кривой - 0 (разрушение сразу)"""
    xy, on = {}, False
    with open(os.path.join(workdir, "disk.inp"), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("*"):
                on = line.strip().upper() == "*NODE"
                continue
            if on and line.strip():
                s = line.split(",")
                xy[int(s[0])] = (float(s[1]), float(s[2]))
    frd = DK.parse_frd(os.path.join(workdir, "disk.frd"))
    S, TN = frd["STRESS"], frd.get("NDTEMP", {})
    R = max(v[0] for v in xy.values())
    eps = 1e-9 * R
    face = [v for v in xy.values() if abs(v[0] - R) <= eps]
    zt, zb = max(v[1] for v in face), min(v[1] for v in face)
    tf, zc = zt - zb, 0.5 * (zt + zb)
    k_mid = min((k for k, v in xy.items() if abs(v[0] - R) <= eps), key=lambda k: abs(xy[k][1] - zc))
    masks = dict(all=lambda d, r: True, rule=lambda d, r: d >= CORNER_FRAC * tf - eps, body=lambda d, r: r <= R - RIM_T * tf + eps)
    for f in CORNER_SENS:
        masks[f"c{f:g}"] = (lambda q: (lambda d, r: d >= q * tf - eps))(f)
    best = {}
    for k, (r, z) in xy.items():
        sr, sz, st, trz = S[k][:4]
        T = TN[k][0] if k in TN else DK.temperature_field(case, r)
        c, dd = 0.5 * (sr + sz), math.hypot(0.5 * (sr - sz), trz)
        dist = min(math.hypot(r - R, z - zt), math.hypot(r - R, z - zb))
        at = dict(r_mm=r * 1e3, z_mm=z * 1e3, T_C=T, d_corner_mm=dist * 1e3, sr_MPa=sr / 1e6, sz_MPa=sz / 1e6, st_MPa=st / 1e6,
                  trz_MPa=trz / 1e6)
        for kind, s in (("vm", float(DK.von_mises(sr, sz, st, trz)) / 1e6), ("s1", max(st, c + dd) / 1e6)):
            t, ex = ST.rupture_hours(s, T, dT)
            t = 0.0 if t is None else t
            for mk, fn in masks.items():
                if fn(dist, r) and ((kind, mk) not in best or t < best[(kind, mk)][0]):
                    best[(kind, mk)] = (t, bool(ex), dict(at, **{f"{kind}_MPa": s}))
            if k == k_mid:
                best[(kind, "rim_mid")] = (t, bool(ex), dict(at, **{f"{kind}_MPa": s}))
    fin = lambda x: x if math.isfinite(x) else None      # noqa: E731
    out = dict(nodes=len(xy), R_mm=R * 1e3, t_face_mm=tf * 1e3, corner_zone_mm=CORNER_FRAC * tf * 1e3,
               life_local_h=fin(best[("vm", "rule")][0]), life_extrapolated=best[("vm", "rule")][1], life_at=best[("vm", "rule")][2],
               life_all_h=fin(best[("vm", "all")][0]), life_all_at=best[("vm", "all")][2],
               life_body_h=fin(best[("vm", "body")][0]) if ("vm", "body") in best else None,
               life_rim_mid_h=fin(best[("vm", "rim_mid")][0]),
               life_s1_h=fin(best[("s1", "rule")][0]), life_s1_at=best[("s1", "rule")][2], life_s1_all_h=fin(best[("s1", "all")][0]))
    for f in CORNER_SENS:
        out[_ckey(f)] = fin(best[("vm", f"c{f:g}")][0])
    gr = out["life_at"]["r_mm"] / 1e3
    out["life_zone"] = "body" if gr <= R - RIM_T * tf + eps else "rim"
    return out


def run_one(case, root=None, midplane=False):
    """один случай: disk.py (ccx) + ресурс кривой уровня 1 в узлах (node_lives; по всем узлам сверен с funnel_l2.creep_l1_nodes);
    рабочая папка удаляется"""
    wd = tempfile.mkdtemp(prefix=case["name"] + "_", dir=root)
    t0 = time.time()
    try:
        r = DK.run_case(case, workdir=wd, keep=True)
        dT = float(case["material"]["creep_l1"]["dT_cap"])
        cr = F2.creep_l1_nodes(case, wd, dT)
        nl = node_lives(case, wd, dT)
    finally:
        shutil.rmtree(wd, ignore_errors=True)
    for a, b in ((nl["life_all_h"], cr["local_min_h"]), (nl["life_s1_all_h"], cr["local_s1_min_h"])):
        if (a is None) != (b is None) or (a is not None and abs(a - b) > 1e-12 * max(abs(b), 1.0)):
            raise RuntimeError(f"{case['name']}: ресурс по всем узлам node_lives {a} != funnel_l2.creep_l1_nodes {b}")
    sd = float(case["rim"]["p_MPa"])
    b = r["burst"]["margin"]
    dev = midplane_dev(r["midplane"], sd, float(case["profile"]["r"][-1]) * 1e3)
    out = dict(burst_margin_120=None if b is None else b / ST.OVERSPEED, **{k: nl[k] for k in nl if k.startswith("life_")},
               vm_max_MPa=r["vm_max_node_MPa"], vm_max_at=r["vm_max_at"], hoop_mean_MPa=r["section"]["hoop_mean_ip_MPa"],
               uts_mean_MPa=r["section"]["uts_mean_MPa"], life_in713c_h=(r.get("creep") or {}).get("local_min_h"),
               equilibrium_ok=r["quality"]["passed"], gate_equilibrium=r["quality"]["gate_equilibrium"],
               mid_dev_web=dev["web"], mid_dev_all=dev["all"], mid_dev_all_at_r_mm=dev["all_at_r_mm"], t_face_mm=nl["t_face_mm"],
               mesh=r["mesh"], flags=r["flags"], seconds=round(time.time() - t0, 2))
    if midplane:
        out["midplane"] = {k: r["midplane"][k] for k in ("r_mm", "hoop_MPa", "radial_MPa")}
    return _round(out)


def _round(o):
    if isinstance(o, dict):
        return {k: _round(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_round(v) for v in o]
    if isinstance(o, float):
        return _sig(o)
    return o


def _job(args):
    key, case, root, mid = args
    try:
        return key, run_one(case, root, mid), None
    except Exception as e:                       # noqa: BLE001 - отказ ccx записывается и считается (не молча)
        return key, None, f"{type(e).__name__}: {e}"


def run_jobs(jobs, workers=1, root=None, midplane=False):
    """[(ключ, случай)] -> {ключ: итог}, {ключ: ошибка}; процессы (разбор disk.py - чистый Python), ccx - один поток на расчёт"""
    items = [(k, c, root, midplane) for k, c in jobs]
    if workers > 1 and len(items) > 1:
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor
        ctx = mp.get_context("fork") if "fork" in mp.get_all_start_methods() else None
        with ProcessPoolExecutor(workers, mp_context=ctx) as ex:
            got = list(ex.map(_job, items, chunksize=1))
    else:
        got = [_job(it) for it in items]
    return {k: r for k, r, e in got if r is not None}, {k: e for k, r, e in got if e is not None}


# =========================================================================== варианты и записи уровня 1
def flags_v36():
    """флаги уровня 1 (funnel_l1) против rules_v36 файла задач L1 v3.6 - пересчёт точки идёт тем же кодом и с теми же правилами"""
    import funnel_l1 as L1
    import funnel_space as FS
    rv = json.load(open(JOBS_L1, encoding="utf-8"))["rules_v36"]
    now = dict(DISC_V36=L1.DISC_V36, DISC_T_RIM_MAX=L1.DISC_T_RIM_MAX, BLADE2_V36=L1.BLADE2_V36, BLADE2_HARD=L1.BLADE2_HARD,
               T41_DISC_DROP=FS.T41_DISC_DROP, ENV_V36=L1.ENV_V36)
    bad = {k: (v, rv.get(k)) for k, v in now.items() if v != rv.get(k)}
    return dict(now=now, ok=not bad, mismatch=bad)


def feasible_after_d0ff():
    """допустимые после повторного слияния с правилом ресурса по итогу d0ff (l1_v36_fea_life_remerge.json): записи CSV"""
    recs = MG.load_csv_recs(CSV36)
    MG.apply_fea_results(recs, FEA36)
    return [r for r in recs if r["feasible"]]


def stored_strength():
    """j -> strength из funnel_l1_top50 (подробности есть только у 50 отобранных до повторного слияния)"""
    return {int(v["j"]): v["strength"] for v in json.load(open(TOP50, encoding="utf-8"))["selected"]}


_REPLAY = {}


def _replay_init():
    import funnel_l1 as L1
    import funnel_space as FS
    sel = json.load(open(SELECT_L0, encoding="utf-8"))
    L1._prep(int(sel["n"]), int(sel["seed"]), sel["kv"])
    _REPLAY.update(L1=L1, FS=FS, sel=sel, tgt=FS.target(sel["kv"]))


def _replay_one(row, signs=None):
    """точка уровня 1 по строке CSV: концепция уровня 0 (idx, вариант корпуса) + оси оптимизации из CSV -> evaluate_point.
    signs - сдвиг непрерывных осей на ±ROUND_HALF по кругу знаков (проверка округления CSV). Возврат: strength турбин (в
    округлении записи funnel_l1._clean), правила точки, частоты"""
    if not _REPLAY:
        _replay_init()
    L1, FS, sel, tgt = _REPLAY["L1"], _REPLAY["FS"], _REPLAY["sel"], _REPLAY["tgt"]
    t0 = time.time()
    c0 = FS.apply_case(FS.concept(int(row["idx"]), int(sel["n"]), sel["kv"], int(sel["seed"])), row["case_arch"])
    c = dict(c0)
    for i, (name, lo, hi, kind) in enumerate(L1.var_spec(c0)):
        if kind == "int":
            c[name] = int(round(float(row[name])))
        else:
            c[name] = float(row[name]) + (0.0 if signs is None else signs[i % len(signs)] * ROUND_HALF)
    ev = L1.evaluate_point(c, tgt)
    if not ev["ok"]:
        return int(row["j"]), dict(ok=False, bad=[b["code"] for b in ev["bad"]], seconds=round(time.time() - t0, 2))
    stg = {k: L1._clean(ev["strength"].get(k)) if ev["strength"].get(k) else None for k in ("turb", "pt")}
    return int(row["j"]), dict(ok=True, strength=stg, bad=[b["code"] for b in ev["bad"]], n_rpm=float(ev["sol"]["n"]),
                               n_pkg=float(tgt["n_pkg"]), turb=c["turb"], rotors=int(c["rotors"]), seconds=round(time.time() - t0, 2))


def _replay_job(args):
    row, signs = args
    return (int(row["j"]), signs), _replay_one(row, signs)[1]


def replay(rows, workers=1, signs=None):
    """пересчёт точек; signs - список сдвигов (ROUND_SIGNS): тогда ключ итога - (j, сдвиг)"""
    items = [(r, s) for r in rows for s in (signs or [None])]
    if workers > 1 and len(items) > 1:
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor
        _replay_init()                                    # кэши до fork
        ctx = mp.get_context("fork") if "fork" in mp.get_all_start_methods() else None
        with ProcessPoolExecutor(workers, mp_context=ctx) as ex:
            got = dict(ex.map(_replay_job, items, chunksize=1))
    else:
        got = dict(_replay_job(it) for it in items)
    return {k[0]: v for k, v in got.items()} if signs is None else got


def disc_diff(a, b):
    """наибольшее относительное расхождение числовых полей двух записей диска (и поле, где оно)"""
    best = (0.0, None)
    for k, v in a.items():
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            if v != b.get(k):
                return (math.inf, k)
            continue
        w = b.get(k)
        d = abs(float(w) - float(v)) / max(abs(float(v)), 1e-12)
        if d > best[0]:
            best = (d, k)
    return best


def rounding_check(rows, rp, csv_bad, in_top50, workers=1):
    """точки, у которых пересчёт дал правила, отличные от CSV: пересчёт со сдвигом осей на ±ROUND_HALF (половина шага округления
    CSV, ROUND_SIGNS) - насколько меняется запись диска (против пересчёта без сдвига) и достигаются ли правила CSV"""
    got = replay(rows, workers, list(ROUND_SIGNS))
    out = []
    for row in rows:
        j = int(row["j"])
        base = rp[j]
        pert, worst = [], (0.0, None, None)
        for s in ROUND_SIGNS:
            x = got[(j, s)]
            if not x["ok"]:
                pert.append(dict(signs=list(s), ok=False, bad=x["bad"]))
                worst = (math.inf, None, None)
                continue
            dd = {}
            for kind, _ in PARTS:
                a = (base["strength"].get(kind) or {}).get("disc")
                b = (x["strength"].get(kind) or {}).get("disc")
                if (a is None) != (b is None):
                    dd[kind] = (math.inf, None)
                elif a is not None:
                    dd[kind] = disc_diff(a, b)
            for kind, (v, k) in dd.items():
                if v > worst[0]:
                    worst = (v, kind, k)
            pert.append(dict(signs=list(s), ok=True, bad=sorted(x["bad"]), max_rel={k: _sig(v[0], 4) for k, v in dd.items()}))
        out.append(dict(j=j, in_top50=j in in_top50, replay=sorted(base["bad"]), csv=sorted(csv_bad[j]), perturbed=pert,
                        max_rel=_sig(worst[0], 4), worst_kind=worst[1], worst_field=worst[2],
                        csv_rules_reached=any(p.get("ok") and set(p["bad"]) == set(csv_bad[j]) for p in pert)))
    return out


# =========================================================================== проверка способа
def method_check(disc_by, members, workers=1, root=None):
    """1) тонкий равнопрочный диск (толщина × THIN_SCALE - плоское напряжённое состояние, где равнопрочность точна), равномерная
    температура: σr = σθ = σ_d на полотне в пределах METHOD_TOL на обеих сетках, σθ,ср = σ_d (равновесие полудиска), запас при 120 %
    = быстрой модели, ресурс правила / ресурс быстрой модели - в допуске life_band (допуск напряжений METHOD_TOL, пересчитанный по
    кривой). 2) тонкий диск постоянной толщины (uniform_case) с полем члена UNIFORM_MEMBER - проверка у обода и под термической
    нагрузкой: σr, σθ средней плоскости по всему радиусу (с торцом обода) против решения Ламе в пределах METHOD_TOL σ_d, ресурс
    правила против ресурса решения Ламе - в допуске life_band. Тот же равнопрочный диск настоящей толщины - справка: отклонение от
    σ_d - эффект толщины, которого быстрая модель не видит. disc_by: {подпись: запись диска}"""
    jobs = []
    for lab, disc in disc_by.items():
        kind = "turb" if lab.endswith(":aturb") else "pt"
        for mname, mesh in (("main", MESH), ("fine", MESH_FINE)):
            for scale in (THIN_SCALE, 1.0):
                jobs.append(((lab, "stodola", scale, mname),
                             make_case(disc, 0.0, f"mc_{lab}_{'thin' if scale < 1 else 'real'}_{mname}", mesh, scale)))
            jobs.append(((lab, "uniform", THIN_SCALE, mname), uniform_case(disc, members[kind][UNIFORM_MEMBER], f"mc_{lab}_uni_{mname}", mesh)))
    cases = dict(jobs)
    res, err = run_jobs(jobs, workers, root, midplane=True)
    if err:
        raise RuntimeError(f"проверка способа: ccx без результата {err}")
    rows, urows = [], []
    for lab, disc in disc_by.items():
        sd, Tr, dT = float(disc["sigma_d_MPa"]), float(disc["T_rim_C"]), float(disc["dT_cap"])
        f = fast(disc)
        lb = life_band(sd, Tr, dT)
        for scale in (THIN_SCALE, 1.0):
            for mname in ("main", "fine"):
                r = res[(lab, "stodola", scale, mname)]
                rows.append(dict(disc=lab, thickness_scale=scale, mesh=r["mesh"], sigma_d_MPa=sd,
                                 t_hub_over_R=_sig(float(disc["t_hub"]) * scale / float(disc["R"]), 5),
                                 mid_dev_web=r["mid_dev_web"], mid_dev_all=r["mid_dev_all"], mid_dev_all_at_r_mm=r["mid_dev_all_at_r_mm"],
                                 hoop_mean_over_sigma_d=_sig(r["hoop_mean_MPa"] / sd), vm_max_over_sigma_d=_sig(r["vm_max_MPa"] / sd),
                                 vm_max_at=r["vm_max_at"], burst_margin_120=r["burst_margin_120"], burst_fast=f["burst_margin_120"],
                                 life_local_h=r["life_local_h"], life_all_h=r["life_all_h"], life_at=r["life_at"], life_fast_h=_sig(f["life_h"]),
                                 life_over_fast=_sig(r["life_local_h"] / f["life_h"]) if r["life_local_h"] else None,
                                 life_all_over_fast=_sig(r["life_all_h"] / f["life_h"]) if r["life_all_h"] else None,
                                 life_band=[_sig(x, 5) for x in lb], equilibrium_ok=r["equilibrium_ok"]))
        for mname in ("main", "fine"):
            r, c = res[(lab, "uniform", THIN_SCALE, mname)], cases[(lab, "uniform", THIN_SCALE, mname)]
            mp = r["midplane"]
            an = lame_thermal(c, [x / 1e3 for x in mp["r_mm"]])
            dev = [(max(abs(h - a_t), abs(ra - a_r)) / sd, x) for x, h, ra, (a_r, a_t) in zip(mp["r_mm"], mp["hoop_MPa"], mp["radial_MPa"], an)]
            w = max(dev)
            # ресурс решения Ламе: наименьший по радиусу (точки средней плоскости и 2001 точка между ними), Мизес плоского состояния
            xs = sorted(set([x / 1e3 for x in mp["r_mm"]] + list(np.linspace(0.0, c["profile"]["r"][-1], 2001))))
            Tx = np.interp(xs, c["T_C"]["r"], c["T_C"]["T"])
            lives = []
            for x, (a_r, a_t), T in zip(xs, lame_thermal(c, xs), Tx):
                vm = math.sqrt(a_r ** 2 - a_r * a_t + a_t ** 2)
                t, _ = ST.rupture_hours(vm, float(T), dT)
                lives.append((0.0 if t is None else t, x, vm, float(T)))
            la = min(lives)
            lbu = life_band(la[2], la[3], dT)
            urows.append(dict(disc=lab, member=members["turb" if lab.endswith(":aturb") else "pt"][UNIFORM_MEMBER]["id"], mesh=r["mesh"],
                              t_mm=_sig(c["design"]["uniform"]["t"] * 1e3, 5), E_GPa=_sig(c["design"]["uniform"]["E_GPa"]),
                              alpha_1e6=_sig(c["design"]["uniform"]["alpha_1e6"]), hub_drop_K=_sig(c["design"]["hub_drop_K"]),
                              dev_all=_sig(w[0], 4), dev_at_r_mm=w[1], dev_rim=_sig(dev[-1][0], 4),
                              sigma_max_over_sigma_d=_sig(max(max(abs(a), abs(b)) for a, b in an) / sd, 4),
                              life_local_h=r["life_local_h"], life_lame_h=_sig(la[0]), life_lame_at_r_mm=_sig(la[1] * 1e3, 6),
                              life_over_lame=_sig(r["life_local_h"] / la[0]) if r["life_local_h"] and la[0] else None,
                              life_band=[_sig(x, 5) for x in lbu], life_zone=r["life_zone"], equilibrium_ok=r["equilibrium_ok"]))
    thin = [x for x in rows if x["thickness_scale"] < 1]

    def inband(v, b):
        return v is not None and b[0] <= v <= b[1]
    checks = dict(
        thin_web=all(x["mid_dev_web"] <= METHOD_TOL for x in thin),
        thin_life=all(inband(x["life_over_fast"], x["life_band"]) for x in thin),
        hoop_mean=all(abs(x["hoop_mean_over_sigma_d"] - 1) <= HOOP_TOL for x in rows),
        burst=all(abs(x["burst_margin_120"] / x["burst_fast"] - 1) <= BURST_ISO_TOL for x in rows),
        equilibrium=all(x["equilibrium_ok"] for x in rows + urows),
        uniform_all=all(x["dev_all"] <= METHOD_TOL for x in urows),
        uniform_life=all(inband(x["life_over_lame"], x["life_band"]) for x in urows))
    return dict(passed=all(checks.values()), checks=checks,
                tol=dict(mid_dev_web=METHOD_TOL, hoop_mean=HOOP_TOL, burst_vs_fast=BURST_ISO_TOL, uniform_dev_all=METHOD_TOL,
                         life="life_band: допуск напряжений METHOD_TOL по кривой уровня 1"),
                web=f"средняя плоскость, r <= {WEB_FRAC:g} R", thin_scale=THIN_SCALE, uniform_member=UNIFORM_MEMBER,
                max_thin_dev_web=max(x["mid_dev_web"] for x in thin), max_thin_dev_all=max(x["mid_dev_all"] for x in thin),
                thin_life_over_fast=dict(min=min(x["life_over_fast"] for x in thin), max=max(x["life_over_fast"] for x in thin)),
                thin_life_all_over_fast=dict(min=min(x["life_all_over_fast"] for x in thin), max=max(x["life_all_over_fast"] for x in thin)),
                max_uniform_dev_all=max(x["dev_all"] for x in urows), max_uniform_dev_rim=max(x["dev_rim"] for x in urows),
                uniform_life_over_lame=dict(min=min(x["life_over_lame"] for x in urows), max=max(x["life_over_lame"] for x in urows)),
                rows=rows, uniform=urows,
                note=("тонкий равнопрочный диск - профиль уровня 1 с толщиной × THIN_SCALE: в нём равнопрочность Стодолы точна, и CalculiX её "
                      "повторил на полотне - построитель случая (профиль, ρ, ω, давление на ободе) верен; у торца обода тонкого диска - "
                      "пограничный слой толщиной ~t (мельче элемента), там ресурс правила на доли процента ниже быстрой модели. Тонкий диск "
                      "постоянной толщины с полем температур теплового расчёта: напряжения средней плоскости по всему радиусу, с торцом "
                      "обода, и ресурс правила совпали с решением Ламе - нагрузка на ободе, поле температур и ресурс в узлах у обода верны. "
                      "Диск настоящей толщины отклоняется от σ_d тем сильнее, чем толще ступица относительно радиуса: это не ошибка "
                      "построителя, а неучтённый быстрой моделью эффект толщины (плоское напряжённое состояние не выполняется)"))


# =========================================================================== сводки
def flag_summary(discs):
    """пометки disk.py по всем случаям основного счёта: текст (числа заменены на N) -> число случаев; ключи - если пометка
    была не у всех случаев"""
    import re
    c, where, n = Counter(), defaultdict(list), 0
    for d in discs:
        for f in FIELDS:
            n += 1
            for fl in d["fields"][f].get("flags") or []:
                t = re.sub(r"\d+(?:[.,]\d+)?", "N", fl)
                c[t] += 1
                where[t].append(f"{d['key']}:{f}")
    return dict(n_cases=n, items=[dict(text=t, n=k, cases=None if k == n else where[t][:50]) for t, k in c.most_common()])


def slim_disc(d):
    """диск в итоговый JSON: поля случаев - только CASE_KEEP (+ перепад и форма), запись уровня 1 - последней"""
    out = {k: v for k, v in d.items() if k not in ("disc", "fields")}
    out["fields"] = {f: {k: r[k] for k in CASE_KEEP if k in r} | dict(hub_drop_K=r["hub_drop_K"], shape=r["shape"])
                     for f, r in d["fields"].items()}
    out["disc"] = d["disc"]
    return out


def _stats(xs):
    xs = sorted(x for x in xs if x is not None)
    if not xs:
        return None
    return dict(n=len(xs), min=_sig(xs[0], 5), median=_sig(float(np.median(xs)), 5), max=_sig(xs[-1], 5))


def disc_pass(res, life_min=LIFE_MIN_H, burst_min=BURST_MIN, life_key="life_local_h"):
    """(запас проходит, ресурс проходит) - как merge_l1.apply_fea_results: None (бесконечный ресурс) проходит"""
    b = res.get("burst_margin_120")
    life = res.get(life_key)
    return (b is None or b >= burst_min), (life is None or life >= life_min)


def _inf(x):
    return math.inf if x is None else x


def envelope(fields_res, members=BAND):
    """огибающая членов: наименьший запас и наименьший ресурс каждого вида (LIFE_KEYS) из members; у правила - член, зона и
    экстраполяция наименьшего, у ресурса по всем узлам - член"""
    out = {}
    v, _, f = min((_inf(fields_res[m].get("burst_margin_120")), i, m) for i, m in enumerate(members))
    out.update(burst_margin_120=None if v == math.inf else v, burst_by=f)
    for k in LIFE_KEYS:
        v, _, f = min((_inf(fields_res[m].get(k)), i, m) for i, m in enumerate(members))   # равные - первый по порядку членов
        out[k] = None if v == math.inf else v
        if k == "life_local_h":
            out.update(life_by=f, life_zone=fields_res[f].get("life_zone"), life_extrapolated=fields_res[f].get("life_extrapolated"))
        if k == "life_all_h":
            out["life_all_by"] = f
    return out


def view_of(d, view):
    return d[view] if view in ENVS else d["fields"][view]


def disc_class(r, burst_min=BURST_MIN):
    """класс диска по виду r: fail_body - отказ ресурса в теле диска (r <= R - t_об); fail_rim - отказ правила только у обода
    (оценка, нужен расчёт обода с замком); corner_only - отказ только в зоне угла торца (по всем узлам, не по правилу); pass"""
    okb, okl = disc_pass(r, burst_min=burst_min)
    if not okl:
        return "fail_body" if not disc_pass(r, life_key="life_body_h")[1] else "fail_rim"
    if not disc_pass(r, life_key="life_all_h")[1]:
        return "corner_only"
    return "pass" if okb else "fail_burst"


def summarize(discs, recs_by, views):
    """по каждому виду (поле или огибающая): диски, не прошедшие ресурс и запас (по видам), классы отказа по зонам, варианты с
    отказом (по архетипам), CalculiX против быстрой модели (ресурс по Мизесу и по наибольшему главному, запас, пик Мизеса / σ_d)"""
    out = {}
    for f in views:
        rows = [(d, view_of(d, f)) for d in discs]
        fails = defaultdict(set)
        by_part = {p: Counter() for _, p in PARTS}
        bmin = burst_min_of(f)
        for d, r in rows:
            okb, okl = disc_pass(r, burst_min=bmin)
            by_part[d["part"]]["n"] += 1
            if r.get("life_local_h") is not None and r["life_local_h"] < MIN_CURVE_X2 * LIFE_MIN_H:
                by_part[d["part"]]["fail_life_x2"] += 1
                fails["life_x2"].add(d["j"])
            if not okl:
                by_part[d["part"]]["fail_life"] += 1
                fails["life"].add(d["j"])
            if not okb:
                by_part[d["part"]]["fail_burst"] += 1
                fails["burst"].add(d["j"])
            cl = disc_class(r, bmin)
            if cl in ("fail_body", "fail_rim", "corner_only"):
                by_part[d["part"]][cl] += 1
                fails[cl].add(d["j"])
            for lk, nm in (("life_all_h", "all"), ("life_s1_h", "s1"), ("life_s1_all_h", "s1_all")):
                if not disc_pass(r, life_key=lk)[1]:
                    by_part[d["part"]][f"fail_{nm}"] += 1
                    fails[nm].add(d["j"])
        bad = fails["life"] | fails["burst"]
        lr = [r["life_local_h"] / d["fast"]["life_h"] if (r.get("life_local_h") is not None and d["fast"]["life_h"]) else None
              for d, r in rows]
        s1r = [r["life_s1_h"] / d["fast"]["life_h"] if (r.get("life_s1_h") is not None and d["fast"]["life_h"]) else None
               for d, r in rows]
        br = [r["burst_margin_120"] / d["fast"]["burst_margin_120"] for d, r in rows]
        s = dict(discs={p: dict(c) for p, c in by_part.items()},
                 variants_fail=len(bad), variants_fail_life=len(fails["life"]), variants_fail_burst=len(fails["burst"]),
                 burst_min=bmin, variants_fail_life_x2=len(fails["life_x2"]),
                 variants_fail_body=len(fails["fail_body"]), variants_fail_rim_only=len(bad - fails["fail_body"] - fails["burst"]),
                 variants_corner_only=len(fails["all"] - bad), variants_fail_all=len(fails["all"] | fails["burst"]),
                 variants_fail_s1=len(fails["s1"] | fails["burst"]), variants_fail_s1_all=len(fails["s1_all"] | fails["burst"]),
                 fail_by_arch=dict(Counter(recs_by[j]["arch"] for j in bad).most_common()),
                 fail_j=sorted(bad), corner_only_j=sorted(fails["all"] - bad), fail_body_j=sorted(fails["fail_body"]),
                 life_h=_stats([r.get("life_local_h") for _, r in rows]),
                 life_over_fast=_stats(lr),
                 life_over_fast_by_part={p: _stats([x for (d, _), x in zip(rows, lr) if d["part"] == p]) for _, p in PARTS},
                 discs_life_below_fast=sum(1 for x in lr if x is not None and x < 1),
                 s1_over_fast=_stats(s1r), discs_s1_below_fast=sum(1 for x in s1r if x is not None and x < 1),
                 discs_burst_below_fast=sum(1 for x in br if x < 1 - ISO_BURST_TOL),
                 discs_life_extrapolated=sum(1 for _, r in rows if r.get("life_extrapolated")),
                 burst_over_fast=_stats(br))
        if f not in ENVS:
            s.update(vm_max_over_sigma_d=_stats([r["vm_max_MPa"] / d["sigma_d_MPa"] for d, r in rows]))
        out[f] = s
    return out


def thickness_table(discs, field="iso", edges=(0.0, 0.25, 0.5, 1.0, math.inf)):
    """пик Мизеса / σ_d и отказы по ресурсу при равномерной температуре по отношению толщины ступицы к радиусу t_ст/R"""
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        ds = [d for d in discs if lo <= d["t_hub_over_R"] < hi]
        rows.append(dict(t_hub_over_R=[lo, None if hi == math.inf else hi], n=len(ds),
                         vm_max_over_sigma_d=_stats([d["fields"][field]["vm_max_MPa"] / d["sigma_d_MPa"] for d in ds]),
                         fail_life=sum(1 for d in ds if not disc_pass(d["fields"][field])[1])))
    return rows


def results_doc(discs, view, d0ff, life_key="life_local_h"):
    """итог в формате funnel_l1_fea_results.json: d0ff как есть + осевые диски (части aturb, apt) вида view; ресурс - life_key"""
    items = list(d0ff["results"])
    for d in discs:
        r = view_of(d, view)
        items.append(dict(key=d["key"], result=dict(burst_margin_120=r["burst_margin_120"], life_local_h=r[life_key],
                                                    field=view, life_rule=life_key, source="fea_axial_l1.py")))
    return dict(method=("d0ff (merge_l1.fea_cases: колёса компрессора и радиальные колёса турбины, disk.py) + осевые диски турбины "
                        f"fea_axial_l1.py (части aturb, apt; поле температур {view}, ресурс {life_key})"), date=time.strftime("%Y-%m-%d"),
                input=dict(d0ff=rel(FEA36), d0ff_sha256=sha(FEA36)), n=len(items), results=items)


def remerge_counts(doc):
    c = doc["counts"]
    keep = ("feasible_before", "feasible_after", "rejected_now", "rejected_life", "rejected_burst", "prior_top50_rejected",
            "selected_after", "overlap", "archetypes_before", "archetypes_after", "niches_before", "niches_after", "mean_score_before",
            "mean_score_after", "positions_worse", "positions_better")
    return dict({k: c[k] for k in keep}, dropped=[r["j"] for r in doc["dropped"]], added=[r["j"] for r in doc["added"]],
                selected_j=[r["j"] for r in doc["selected_after"]])


def vs_life_remerge(counts, prev):
    """отбор после осевых дисков против отбора повторного слияния d0ff (l1_v36_fea_life_remerge.json selected_after)"""
    a, b = [int(x) for x in prev], counts["selected_j"]
    return dict(prev_file=rel(REMERGE36), prev_selected=len(a), overlap=len(set(a) & set(b)),
                dropped=[j for j in a if j not in set(b)], added=[j for j in b if j not in set(a)])


def remerge_tmp(discs, view, d0ff, tmp, life_key="life_local_h"):
    """повторное слияние во временной папке; порог запаса - burst_min_of(вид) (у d0ff отказов по запасу нет ни при 1,0, ни при
    допуске: наименьший запас колёс d0ff записан в итоге - remerge.d0ff_burst_min)"""
    nm = sel_name(view, life_key).replace("/", "_")
    p = os.path.join(tmp, f"res_{nm}.json")
    json.dump(results_doc(discs, view, d0ff, life_key), open(p, "w", encoding="utf-8"), ensure_ascii=False)
    return remerge_counts(MG.remerge_csv(CSV36, p, os.path.join(tmp, f"remerge_{nm}.json"), burst_min=burst_min_of(view), ver=VER))


# =========================================================================== полный счёт
def build_discs(workers=1, log=print, limit=None):
    """варианты (183 допустимых после d0ff), записи дисков (из top50 или пересчётом точки), сверка пересчёта с записанными и
    проверка округления у точек с другими правилами. limit - только первые limit вариантов (проба; итог с limit не пишется)"""
    t0 = time.time()
    recs = feasible_after_d0ff()[:limit]
    raw = {int(r["j"]): r for r in csv.DictReader(open(CSV36, encoding="utf-8"))}
    stored = stored_strength()
    rows = [raw[r["j"]] for r in recs]
    log(f"вариантов {len(recs)}; записи прочности в top50 - у {sum(1 for r in recs if r['j'] in stored)}; пересчёт точек всех {len(rows)}")
    rp = replay(rows, workers)
    cmp_rows, bad_rules, csv_bad = [], [], {}
    for r in recs:
        j = r["j"]
        x = rp[j]
        if not x["ok"]:
            raise RuntimeError(f"j{j}: точка уровня 1 по CSV не строится ({x['bad']})")
        csv_bad[j] = set(filter(None, str(r.get("reject") or "").split("|"))) - {"fea_life", "fea_burst"}
        if set(x["bad"]) != csv_bad[j]:
            bad_rules.append(dict(j=j, replay=sorted(x["bad"]), csv=r.get("reject") or "", in_top50=j in stored))
        if j in stored:
            for kind, _ in PARTS:
                a = (stored[j].get(kind) or {}).get("disc")
                b = (x["strength"].get(kind) or {}).get("disc")
                if (a is None) != (b is None):
                    raise RuntimeError(f"j{j}: диск {kind} есть только в одной из записей (top50 / пересчёт)")
                if a is not None:
                    d, k = disc_diff(a, b)
                    cmp_rows.append(dict(j=j, kind=kind, max_rel=_sig(d, 4), field=k))
    rc = rounding_check([raw[x["j"]] for x in bad_rules], rp, csv_bad, set(stored), workers)
    t_replay = time.time() - t0
    discs = []
    for r in recs:
        j = r["j"]
        src = "top50" if j in stored else "replay"
        stg = stored[j] if j in stored else rp[j]["strength"]
        for kind, part in PARTS:
            disc = (stg.get(kind) or {}).get("disc")
            if not disc:
                continue
            g = geometry(disc)
            n_exp = rp[j]["n_rpm"] if kind == "turb" else rp[j]["n_pkg"]
            mk = ST.MK.MAT.get(disc.get("material"), {}).get("rho")
            discs.append(dict(key=f"j{j}:{part}", j=j, part=part, kind=kind, arch=r["arch"], source=src, disc=disc,
                              sigma_d_MPa=float(disc["sigma_d_MPa"]), t_hub_over_R=_sig(g["t_hub"] / g["R"], 5),
                              t_rim_over_R=_sig(g["t_rim"] / g["R"], 5),
                              rho=_sig(g["rho"], 6), rho_make_model=mk, rpm=_sig(g["rpm"], 7), rpm_level1=_sig(n_exp, 7),
                              F_blades_N=_sig(g["F_blades_N"], 6), T_blade_C=(stg.get(kind) or {}).get("T_blade_C"),
                              fast={k: _sig(v) for k, v in fast(disc).items()}))
    return dict(recs=recs, discs=discs, replay_cmp=cmp_rows, replay_rule_diff=bad_rules, rounding=rc, t_replay=t_replay,
                replay_seconds=_stats([x["seconds"] for x in rp.values()]))


def convergence(discs, members, drops, workers=1, root=None):
    """вторая и третья сетки: диски с ресурсом вердикта в FINE_BAND × LIFE_MIN_H (член правила) и диски с отказом только в зоне
    угла (член наименьшего ресурса по всем узлам). На каждой сетке - ресурс правила, по всем узлам, тела диска, зон CORNER_SENS,
    торца в средней плоскости, пик Мизеса"""
    keys = ("life_local_h", "life_all_h", "life_body_h") + LIFE_SENS_KEYS + ("life_rim_mid_h", "vm_max_MPa")
    sel = []
    for d in discs:
        e = d[MAIN]
        lv, la = e["life_local_h"], e["life_all_h"]
        if lv is not None and FINE_BAND[0] * LIFE_MIN_H <= lv <= FINE_BAND[1] * LIFE_MIN_H:
            sel.append((d, "near", e["life_by"]))
        elif la is not None and la < LIFE_MIN_H and (lv is None or lv >= LIFE_MIN_H):
            sel.append((d, "corner_only", e["life_all_by"]))
    jobs = []
    for d, why, f in sel:
        drop, mem = field_spec(f, d["kind"], members, drops)
        for mname, mesh in (("fine", MESH_FINE), ("fine2", MESH_FINE2)):
            jobs.append(((d["key"], mname), make_case(d["disc"], drop, f"{d['key'].replace(':', '_')}_{mname}", mesh, 1.0, mem)))
    res, err = run_jobs(jobs, workers, root)
    if err:
        raise SystemExit(f"сходимость: ccx без результата {err}")
    rows = []
    for d, why, f in sel:
        m = {"main": d["fields"][f], "fine": res[(d["key"], "fine")], "fine2": res[(d["key"], "fine2")]}
        vals = {k: [m[x].get(k) for x in ("main", "fine", "fine2")] for k in keys}
        rel1 = {k: (_sig(v[1] / v[0] - 1, 4) if v[0] and v[1] else None) for k, v in vals.items()}
        rel2 = {k: (_sig(v[2] / v[1] - 1, 4) if v[1] and v[2] else None) for k, v in vals.items()}
        verdict = [disc_pass(m[x])[1] for x in ("main", "fine", "fine2")]
        rows.append(dict(key=d["key"], reason=why, field=f, values=vals, rel_main_fine=rel1, rel_fine_fine2=rel2,
                         verdict_rule=verdict, verdict_all=[disc_pass(m[x], life_key="life_all_h")[1] for x in ("main", "fine", "fine2")],
                         all_falling=bool(vals["life_all_h"][0] and vals["life_all_h"][0] > vals["life_all_h"][1] > vals["life_all_h"][2])))

    def relevant(r, key):
        v = [x for x in r["values"][key] if x is not None]
        return key == "vm_max_MPa" or (bool(v) and min(v) <= CONV_RELEVANT * LIFE_MIN_H)

    def mx(key, which, only_relevant=False):
        xs = [abs(r[which][key]) for r in rows if r[which][key] is not None and (not only_relevant or relevant(r, key))]
        return _sig(max(xs), 4) if xs else None
    cf = {f"{q:g}": dict(key=k, max_abs_rel_fine_fine2=mx(k, "rel_fine_fine2"), max_abs_rel_main_fine=mx(k, "rel_main_fine"),
                         converged=(mx(k, "rel_fine_fine2", True) or 0.0) <= CONV_TOL)
          for q, k in ((0.0, "life_all_h"), (CORNER_SENS[0], LIFE_SENS_KEYS[0]), (CORNER_FRAC, "life_local_h"),
                       (CORNER_SENS[1], LIFE_SENS_KEYS[1]))}
    return dict(rule=(f"сетки {MESH_FINE} и {MESH_FINE2} (член, давший наименьший ресурс огибающей) у дисков с ресурсом вердикта в "
                      f"{FINE_BAND} × {LIFE_MIN_H:.0f} ч и у дисков с отказом только в зоне угла; сходимость - |изменение 160×24 → 320×48| "
                      f"<= {CONV_TOL:g}"),
                n=len(rows), n_near=sum(1 for r in rows if r["reason"] == "near"), n_corner_only=sum(1 for r in rows if r["reason"] == "corner_only"),
                max_abs_rel_main_fine={k: mx(k, "rel_main_fine") for k in keys},
                max_abs_rel_fine_fine2={k: mx(k, "rel_fine_fine2") for k in keys},
                relevant=(f"*_relevant - только значения, у которых наименьшее из трёх сеток <= {CONV_RELEVANT:g} × {LIFE_MIN_H:.0f} ч "
                          "(выше вердикт не меняется); пик Мизеса - всегда"),
                max_abs_rel_main_fine_relevant={k: mx(k, "rel_main_fine", True) for k in keys},
                max_abs_rel_fine_fine2_relevant={k: mx(k, "rel_fine_fine2", True) for k in keys},
                converged={k: (mx(k, "rel_fine_fine2", True) or 0.0) <= CONV_TOL for k in keys},
                corner_frac=cf, rule_converged=(mx("life_local_h", "rel_fine_fine2") or 0.0) <= CONV_TOL,
                verdict_flips=sum(1 for r in rows if len(set(r["verdict_rule"])) > 1),
                verdict_flips_all=sum(1 for r in rows if len(set(r["verdict_all"])) > 1),
                all_falling=sum(1 for r in rows if r["all_falling"]), rows=rows)


def run_all(workers=3, log=print, write=True, root=None, limit=None):
    """полный счёт; limit - проба на первых вариантах (только без записи: write=False)"""
    if limit is not None and write:
        raise ValueError("проба (limit) не пишет итоги")
    t_all = time.time()
    fl = flags_v36()
    if not fl["ok"]:
        raise SystemExit(f"флаги уровня 1 не те, что у прогона L1 v3.6: {fl['mismatch']}")
    drops = hub_drops()
    members = thermal_members()
    B = build_discs(workers, log, limit)
    recs_by = {r["j"]: r for r in B["recs"]}
    discs = B["discs"]
    # --- проверка способа: первый вариант отбора после повторного слияния d0ff (диски турбины и СТ)
    rm36 = json.load(open(REMERGE36, encoding="utf-8"))
    j1 = rm36["selected_after"][0]["j"]
    st1 = stored_strength()[j1]
    mc_discs = {f"j{j1}:{p}": st1[k]["disc"] for k, p in PARTS if (st1.get(k) or {}).get("disc")}
    t0 = time.time()
    mc = method_check(mc_discs, members, workers, root)
    mc["seconds"] = round(time.time() - t0, 1)
    log(f"проверка способа: {'пройдена' if mc['passed'] else 'НЕ ПРОЙДЕНА'} {mc['checks']}")
    if not mc["passed"]:
        raise SystemExit("проверка способа не пройдена - счёт вариантов не начинается (разбор: method_check)")
    # --- основной счёт
    jobs = []
    for d in discs:
        for f in FIELDS:
            drop, mem = field_spec(f, d["kind"], members, drops)
            jobs.append(((d["key"], f), make_case(d["disc"], drop, f"{d['key'].replace(':', '_')}_{f}", None, 1.0, mem)))
    log(f"дисков {len(discs)}, полей {len(FIELDS)}: случаев ccx {len(jobs)} на {workers} процессах")
    t0 = time.time()
    res, err = run_jobs(jobs, workers, root)
    t_ccx = time.time() - t0
    if err:
        raise SystemExit(f"ccx без результата у {len(err)} случаев: {list(err.items())[:3]}")
    case_s = _stats([r["seconds"] for r in res.values()])
    for d in discs:
        d["fields"] = {f: res[(d["key"], f)] for f in FIELDS}
        for f in FIELDS:
            drop, mem = field_spec(f, d["kind"], members, drops)
            d["fields"][f].update(hub_drop_K=_sig(drop, 7), shape="квадрат радиуса" if mem is None else mem["id"])
        for v, mem in ENVS.items():
            d[v] = envelope(d["fields"], mem)
    # --- вторая и третья сетки
    t0 = time.time()
    conv = convergence(discs, members, drops, workers, root)
    t_conv = time.time() - t0
    log(f"сетки: {conv['n']} дисков, изменение правила 160×24 → 320×48 до {conv['max_abs_rel_fine_fine2']['life_local_h']}")
    # --- сводки
    views = list(FIELDS) + [MAIN, QMAIN]
    summ = summarize(discs, recs_by, views)
    d0ff = json.load(open(FEA36, encoding="utf-8"))
    tmp = tempfile.mkdtemp(prefix="fea_axial_remerge_")
    try:
        sens = {sel_name(v, k): remerge_tmp(discs, v, d0ff, tmp, k) for v, k in SENS + ((MAIN, "life_local_h"),)}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    timings = dict(workers=workers, replay_s=round(B["t_replay"], 1), replay_per_variant_s=B["replay_seconds"],
                   method_check_s=mc["seconds"], ccx_s=round(t_ccx, 1), ccx_cases=len(jobs), ccx_case_s=case_s,
                   conv_s=round(t_conv, 1), conv_cases=2 * conv["n"], total_s=None)
    tz = defaultdict(list)
    for d in discs:
        tz[d["part"]].append(d["t_rim_over_R"])
    doc = dict(
        title=f"Уровень 1 {VER} KV-3: осевые диски турбины газогенератора и силовой турбины в CalculiX (disk.py, локально)",
        date=time.strftime("%Y-%m-%d"), status="оценка",
        method=dict(
            text=("равнопрочный диск уровня 1 (strength_l1.disc_axial, запись strength.<turb|pt>.disc) - осесимметричная модель "
                  "disk.py (CAX8, ccx): профиль t(r) = t_ст·exp(-a·(r/R)²), a = ln(t_ст/t_об) = ρω²R²/(2σ_d), от оси (сплошной, как "
                  f"уровень 1) до R, {N_PROF} точек, pchip; ω = U_обода/R; ρ = 2σ_d·a/U²; на торце обода - растягивающее давление p = "
                  "F/(2πR·t_об) = σ_d от тяги лопаток F = 2πR·t_об·σ_d; материал - свойства IN-713C (E, ν, α, σв без сдвига, как "
                  "strength_l1._uts), плотность диска уровня 1, ресурс - кривая уровня 1 strength_l1.rupture_hours при T - dT_cap в "
                  "узлах (node_lives), по Мизесу (life_local_h, правило) и по наибольшему главному (life_s1_h, справка); поле температур "
                  "T(r) = T_обода - Δ·θ(r/R) диска-источника теплового расчёта"),
            mesh=MESH, mesh_fine=MESH_FINE, mesh_fine2=MESH_FINE2, n_profile=N_PROF, fields={f: FIELD_TEXT[f] for f in FIELDS + (MAIN, QMAIN)},
            main=MAIN, band=list(BAND), qband=list(QBAND), iso_burst_tol=ISO_BURST_TOL, min_curve_x2=MIN_CURVE_X2,
            zones=dict(corner_frac=CORNER_FRAC, corner_sens=list(CORNER_SENS), rim_t=RIM_T,
                       t_rim_over_R={p: _stats(v) for p, v in tz.items()},
                       text=("правило (life_local_h) - наименьший ресурс по Мизесу в узлах вне зоны угла торца обода: узлы ближе "
                             f"{CORNER_FRAC:g}·t_об к углу (R, ±t_об/2). Равномерное давление на торце несовместимо с наклонной свободной "
                             "гранью - в углу особенность, значение не сходится по сетке (mesh_convergence); реальная нагрузка входит через "
                             f"пазы замков. Размер зоны {CORNER_FRAC:g}·t_об - принятое условие: по трём сеткам сходятся и {CORNER_SENS[0]:g}, "
                             f"и {CORNER_FRAC:g}, и {CORNER_SENS[1]:g} t_об, не сходится только значение по всем узлам (mesh_convergence.corner_frac); "
                             "от размера зоны вердикт зависит (повторное слияние sensitivity). life_all_h - все узлы (справка, «оценка, нужен "
                             "расчёт обода с замком»); "
                             f"life_c*_h - зоны {list(CORNER_SENS)} t_об; life_body_h - тело диска r <= R - {RIM_T:g}·t_об (вне ввода нагрузки "
                             "по Сен-Венану); life_rim_mid_h - торец обода в средней плоскости. Отказ правила только у обода (тело проходит) - "
                             "оценка: сплошной обод несёт окружные напряжения, которых обод с пазами не несёт, нагрузка - равномерное давление; "
                             "нужен расчёт обода с замком")),
            hub_drop_K=dict(band=drops, l2=float(F2.T_HUB_DROP), source=rel(THERMAL), column=THERMAL_COL,
                            note=("перепад «обод - ступица» средней плоскости теплового расчёта disc_thermal.py v1.1 (прогон AWS "
                                  "20261204T023938Z-a5a5) по дискам L2 v3.1 (отбор L1 v3) - не по дискам L1 v3.6: оценка; поля qlo, qmed, "
                                  "qhi (медиана - среднее двух при чётном числе дисков)")),
            thermal_members=members,
            rule=dict(life_min_h=LIFE_MIN_H, burst_min_120=BURST_MIN, life_basis="merge_l1.FEA_LIFE_MIN_H = strength_l1.RUPTURE_H",
                      verdict=("огибающая членов lo, med, hi, steep, flat (как вердикт дисков L2 v3.2, решение d9); ресурс - типовая кривая "
                               "уровня 1 без «минимальной ×2» (её отказы - справка variants_fail_life_x2)"),
                      parts={k: p for k, p in PARTS}),
            ccx=DK.ccx_version(),
            in713c_reference=("life_in713c_h - ресурс disk.py по блоку lmp IN-713C без сдвига dT_cap (кривая disk.py: касательное "
                              "продолжение вне данных), по всем узлам: справка, сколько даёт сдвиг уровня 1; правило - по life_local_h")),
        method_check=mc,
        variants=dict(n=len(B["recs"]), source=("допустимые после повторного слияния d0ff (merge_l1.apply_fea_results с правилом "
                                                  "ресурса; l1_v36_fea_life_remerge.json counts.feasible_after)"),
                      expected=rm36["counts"]["feasible_after"], turb=dict(Counter(r["turb"] for r in B["recs"])),
                      with_pt=len({d["j"] for d in discs if d["part"] == "apt"}), discs=len(discs),
                      from_top50=len({d["j"] for d in discs if d["source"] == "top50"}),
                      replayed=len({d["j"] for d in discs if d["source"] == "replay"}),
                      dropped=[], dropped_note="ничего не отброшено: посчитаны все допустимые варианты и все их осевые диски"),
        replay=dict(method=("funnel_l1.evaluate_point по строке CSV: концепция уровня 0 (funnel_space.concept(idx), вариант корпуса) + "
                            "оси оптимизации из CSV (round(x, 6)) - флаги уровня 1 сверены с jobs_l1_v36.json rules_v36"),
                    flags=fl["now"], compared_with_top50=len(B["replay_cmp"]),
                    max_rel_diff=max((x["max_rel"] for x in B["replay_cmp"]), default=None),
                    worst=max(B["replay_cmp"], key=lambda x: x["max_rel"]) if B["replay_cmp"] else None,
                    rule_diff=B["replay_rule_diff"], rounding=B["rounding"],
                    rounding_max_rel=max((x["max_rel"] for x in B["rounding"]), default=None),
                    rule_diff_note=("правила пересчитанной точки, отличные от CSV: точка оптимизатора лежит на границе правила, а оси в CSV "
                                    "округлены до 6 знаков после запятой. Сверка записи диска с top50 (выше) есть только у точек top50 "
                                    "(in_top50); у остальных диск - только из пересчёта. Проверка rounding: пересчёт каждой такой точки со "
                                    "сдвигом осей на ±половину шага округления - насколько меняется запись диска (max_rel) и достигаются ли "
                                    "правила CSV; допустимость - по CSV")),
        summary=summ,
        thickness_iso=thickness_table(discs, "iso"),
        mesh_convergence=conv,
        remerge=dict(main=sens[MAIN], sensitivity={k: v for k, v in sens.items() if k != MAIN}, field_main=MAIN,
                     vs_life_remerge={k: vs_life_remerge(v, [x["j"] for x in rm36["selected_after"]]) for k, v in sens.items()},
                     baseline_note=("feasible_before, dropped, added, overlap, positions_* - относительно исходного отбора CSV (div_rank, "
                                    "как у merge_l1.remerge_csv); vs_life_remerge - относительно отбора после повторного слияния d0ff"),
                     burst_min={k: burst_min_of(k.split("/")[0]) for k in sens},
                     d0ff_burst_min=_sig(min(it["result"]["burst_margin_120"] for it in d0ff["results"]
                                             if (it.get("result") or {}).get("burst_margin_120") is not None)),
                     note=("повторное слияние merge_l1.remerge_csv по CSV L1 v3.6 и итогу d0ff + осевые диски: main - вердикт "
                           f"({MAIN}, правило life_local_h, файл l1_v36_fea_axial_remerge.json), остальные - чувствительность (во временных "
                           "файлах): поле или огибающая и ресурс (без «/» - правило; /all - все узлы; /c0.125, /c0.5 - другие зоны угла; "
                           "/body - только тело диска)")),
        caveats=[
            "профиль - условный равнопрочный диск уровня 1 (сплошной, без отверстия, бобышек, пазов замков и ступицы под вал); "
            "лопатки и замки учтены только тягой - равномерным давлением на торце обода",
            "у обода (r > R - t_об) сплошной обод несёт окружные напряжения, которых обод с пазами не несёт; угол торца с давлением - "
            "особенность (не сходится по сетке, вне правила). Отказы только у обода - оценка, нужен расчёт обода с замком",
            "температура центра диска в записи уровня 1 отсутствует - перепад и форма профиля взяты у теплового расчёта дисков L2 v3.1 "
            "(другие варианты, пять членов полосы): допущение, нужен тепловой расчёт этих дисков. Прежняя форма по квадрату радиуса "
            f"(θ(1/2) = {members['turb']['theta_half_quadratic']:g}) положе источника "
            f"({members['turb']['theta_half']['min']:.3f}-{members['turb']['theta_half']['max']:.3f} у ГТ, "
            f"{members['pt']['theta_half']['min']:.3f}-{members['pt']['theta_half']['max']:.3f} у СТ) - она только чувствительность "
            "(qlo, qmed, qhi)",
            "один диск на турбину - самый горячий (1-я ступень), как уровень 1",
            "свойства IN-713C вместо IN718 (E, α, σв); кривая длительной прочности - уровня 1 (IN-713C со сдвигом dT_cap) - оценка",
            "ресурс - по упругому пику без перераспределения ползучестью (консервативно); термические напряжения под ползучестью "
            "релаксируют",
            "вердикт - по Мизесу; по наибольшему главному (life_s1_h, только растяжение) отказывает много больше дисков - справка",
            "критерий запаса по разрушающей частоте - средние окружные напряжения (k = 1, верхняя оценка)"],
        flags=flag_summary(discs),
        discs=[slim_disc(d) for d in discs],
        inputs=[dict(file=rel(p), sha256=sha(p)) for p in (
            CSV36, TOP50, FEA36, REMERGE36, SELECT_L0, JOBS_L1, THERMAL, MATERIALS, os.path.join(FEA, "disk.py"),
            os.path.join(HERE, "strength_l1.py"), os.path.join(HERE, "funnel_l2.py"), os.path.join(HERE, "merge_l1.py"),
            os.path.join(HERE, "funnel_l1.py"), os.path.join(HERE, "funnel_space.py"), os.path.join(HERE, "make_model.py"),
            os.path.abspath(__file__))],
        timings=timings,
        note="все числа - оценка уровня 1 и CalculiX disk.py (осесимметричный диск, условный профиль); AWS не вызывался")
    if write:
        json.dump(results_doc(discs, MAIN, d0ff), open(OUT_RESULTS, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        rmd = MG.remerge_csv(CSV36, OUT_RESULTS, OUT_REMERGE, ver=VER)
        if remerge_counts(rmd) != sens[MAIN]:
            raise SystemExit("повторное слияние по записанному итогу не совпало со счётом во временной папке")
        doc["outputs"] = dict(results=dict(file=rel(OUT_RESULTS), sha256=sha(OUT_RESULTS)),
                              remerge=dict(file=rel(OUT_REMERGE), sha256=sha(OUT_REMERGE)))
    timings["total_s"] = round(time.time() - t_all, 1)
    if write:
        with open(OUT, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
            fh.write("\n")
    return doc


# =========================================================================== повтор
def verify(n=2, path=OUT, fields=("iso", "steep"), keys=None, rel_tol=1e-5):
    """повтор ccx для n дисков итога (по умолчанию - первые n по ключу) и сверка запаса, ресурсов и пика с записанными"""
    doc = json.load(open(path, encoding="utf-8"))
    drops, members = doc["method"]["hub_drop_K"]["band"], doc["method"]["thermal_members"]
    discs = [d for d in doc["discs"] if keys is None or d["key"] in keys][: (None if keys else n)]
    out = []
    for d in discs:
        for f in fields:
            drop, mem = field_spec(f, d["kind"], members, drops)
            r = run_one(make_case(d["disc"], drop, f"verify_{d['key'].replace(':', '_')}_{f}", None, 1.0, mem))
            w = d["fields"][f]
            diffs = {}
            for k in ("burst_margin_120", "life_local_h", "life_all_h", "life_body_h", "life_s1_h", "vm_max_MPa"):
                a, b = w.get(k), r.get(k)
                diffs[k] = 0.0 if (a is None and b is None) else (math.inf if (a is None or b is None) else abs(b - a) / max(abs(a), 1e-12))
            out.append(dict(key=d["key"], field=f, max_rel=max(diffs.values()), diffs=diffs, ok=max(diffs.values()) <= rel_tol))
    return out


def plan():
    recs = feasible_after_d0ff()
    stored = stored_strength()
    n_pt = sum(1 for r in recs if int(r["rotors"]) == 2)
    print(f"вариантов (допустимые после d0ff): {len(recs)}; осевая турбина у {sum(1 for r in recs if r['turb'] == 'О')}; "
          f"двухвальных (диск СТ) {n_pt}; записи прочности в top50 - у {sum(1 for r in recs if r['j'] in stored)}, остальные - "
          "пересчёт точки уровня 1 по CSV")
    print(f"поля температур {FIELDS} (вердикт {MAIN} = огибающая {BAND}); сетка {MESH}, вторая {MESH_FINE} и третья {MESH_FINE2} у "
          f"дисков с ресурсом в {FINE_BAND} × {LIFE_MIN_H:.0f} ч и с отказом только в углу; случаев ccx около {(len(recs) + n_pt) * len(FIELDS)}")
    print("счёт - локально (ccx), AWS не нужен; запуск: python3 fea_axial_l1.py run --workers 3")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd")
    sub.add_parser("plan", help="что будет посчитано (по умолчанию)")
    m = sub.add_parser("method-check", help="проверка способа на дисках первого варианта отбора")
    m.add_argument("--workers", type=int, default=1)
    r = sub.add_parser("run", help="полный счёт и запись итогов")
    r.add_argument("--workers", type=int, default=3)
    v = sub.add_parser("verify", help="повтор ccx для n дисков итога")
    v.add_argument("--n", type=int, default=2)
    a = ap.parse_args(argv)
    if a.cmd in (None, "plan"):
        return plan()
    if a.cmd == "method-check":
        st = stored_strength()
        j1 = json.load(open(REMERGE36, encoding="utf-8"))["selected_after"][0]["j"]
        mc = method_check({f"j{j1}:{p}": st[j1][k]["disc"] for k, p in PARTS if (st[j1].get(k) or {}).get("disc")}, thermal_members(),
                          a.workers)
        print(json.dumps({k: v for k, v in mc.items() if k not in ("rows", "uniform")}, ensure_ascii=False, indent=1))
        for x in mc["rows"]:
            print(x["disc"], x["thickness_scale"], x["mesh"], f"полотно {x['mid_dev_web']:.2e}", f"пик/σ_d {x['vm_max_over_sigma_d']:.4f}",
                  f"ресурс/быстрой {x['life_over_fast']}")
        for x in mc["uniform"]:
            print(x["disc"], "постоянная толщина", x["mesh"], f"против Ламе {x['dev_all']:.2e}", f"ресурс/Ламе {x['life_over_lame']}")
        return 0 if mc["passed"] else 2
    if a.cmd == "run":
        if a.workers > 3:
            print("предупреждение: на общей машине - не больше 3 процессов ccx", file=sys.stderr)
        doc = run_all(a.workers)
        s = doc["summary"][MAIN]
        print(f"готово за {doc['timings']['total_s']} с: дисков {len(doc['discs'])}, вариантов с отказом (вид {MAIN}) {s['variants_fail']}; "
              f"повторное слияние: отсеяно {doc['remerge']['main']['rejected_now']}, отобрано {doc['remerge']['main']['selected_after']}")
        return 0
    if a.cmd == "verify":
        out = verify(a.n)
        for x in out:
            print(x["key"], x["field"], f"{x['max_rel']:.2e}", "ok" if x["ok"] else "РАСХОЖДЕНИЕ")
        return 0 if all(x["ok"] for x in out) else 2
    return 1


if __name__ == "__main__":
    sys.exit(main())
