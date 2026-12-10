"""Блок 4. Турбина газогенератора и силовая турбина: архитектуры воронки (осевая О / радиальная Р, число ступеней),
классы охлаждения U / N / K / P / C и материалы.

Модели воронки: КПД - funnel_space.quick_perf (осевая - eta_axial по нагрузке ψ и потеря с выходной скоростью; радиальная -
по U/C0 и быстроходности, funnel_l0.corrections), пределы - make_model (t41_limit, u_limit_turb, COOL_AIR, NGV_T41),
размеры и правила - funnel_space.derive / check. Число ступеней «auto» - наименьшее, при котором нагрузка в хорошем окне
(concept.PSI_AUTO, NU_AUTO; оценка по frame3). Охлаждение повторной ступени (подогрев) - тем же классом (оценка).
"""
import math

from . import _track as T
from .concept import NU_AUTO, PSI_AUTO

COOL = {
    "U": "без охлаждения (литые неохлаждаемые лопатки; точка KV-3)",
    "N": "охлаждаемый сопловой аппарат, рабочие лопатки без охлаждения",
    "K": "охлаждаемые сопловой аппарат и рабочие лопатки (монокристалл - до 1200 °C); 1-я ступень (gtu_family), K2 - две ступени",
    "P": "печатные каналы охлаждения у стенки (сопловой аппарат; колесо - если напечатано)",
    "C": "керамика (Si3N4 колесо, CMC статор) без охлаждения",
}


# =========================================================================== v2 (03.12.2026): ресурс горячей части и класс K2
# Решение владельца 03.12.2026 (README трека, «Решения 03.12.2026», п. 4): ресурс горячей части не ниже 25 000 ч - ограничение
# включено. План рычагов упрощения, model_fixes п. 5: ресурс - по каждой ступени, с явным числом охлаждаемых ступеней (класс K -
# сопловой аппарат и рабочая лопатка только 1-й ступени, gtu_family.py; K2 - двух, evo/blades/turb_v2 N_COOLED); раньше
# funnel_l1.creep_bl брал напряжение ступени с наибольшим AN², а температуру - 1-й (охлаждаемой) ступени, а в переборе процесса
# ресурса не было вовсе.
LIFE_MIN = 25000.0       # ч - решение владельца 03.12.2026 «ресурс горячей части не ниже 25 000 ч» (= strength_l1.RUPTURE_H)
V2_LIFE = True           # правила life_hot и ngv_T (False - как до v2: ресурс не проверяется)
K2_AIR = 0.11            # доля воздуха на вторую охлаждаемую ступень (СА + лопатка) класса K2, в обход работы (как воздух ротора):
#                          как первая ступень класса K (gtu_family 5,5 % + 5,5 %) = наибольший расход ряда трека
#                          evo/blades/turb_v2.X_ROW_MAX 0,055 на ряд × 2 ряда - верхняя граница (вторая ступень холоднее, её
#                          воздух частично работает в ступени 2 - здесь не учтено, оценка)


# v2, ревью 04.12.2026 (README process, раздел v2, «Ревью: ступени турбины по цепочке»): ресурс, M2 и AN² по ступеням считались
# от T41 на всю работу турбины быстрого цикла воронки - межтурбинная камера одновального подогрева не видна (металл ступеней за
# подогревом холоднее на 79-188 K), воздух охлаждения ротора 1-й ступени подмешивался только за всей турбиной (газ перед 2-й
# ступенью класса K горячее на 11-41 K), вход ступеней ГГ - быстрого цикла, а не цепочки (работа до +3 %, у свободной СТ до +17 %).
V2_STAGES_CHAIN = True   # ступени ГГ и СТ - по сечениям цепочки (chain.run sections): свой вход, работа и число ступеней до и после подогрева
V2_DILUTE = True         # воздух охлаждения ротора k (и соплового аппарата k+1 у K2) выходит в проточную часть перед ступенью k+1
X_MIX_FRAC = 1.0         # доля этого воздуха, смешиваемая перед следующей ступенью (оценка: воздух лопаток выходит через кромку и
#                          торец пера, воздух полости диска - у втулки за сопловым аппаратом; радиальная неравномерность
#                          температуры газа RTDF - обратный по знаку член - не моделируется)
V2_RADIAL_WHEELS = True  # ресурс каждого колеса радиальной турбины ГГ (прежде - только 1-го)
V2_LIFE_NODATA = True    # колесо без кривой длительной прочности (Si3N4): ресурс не проверен - жёсткий отказ life_hot_nodata


# =========================================================================== v2.3 (04.12.2026): кривая «минимальная ×2», ветка «с запасом»
# (e) Решение владельца 04.12.2026 (журнал решений routes/gtu/README.md: «Кривая ресурса 25 000 ч - минимальная ×2 по AMS 5391, одна
# для турбины и каналов охлаждения»; для дисков - второе окно): ресурс горячей части - по минимальной кривой длительной прочности,
# оценённой как типовая со сроком ×2 (AMS 5391, литой 713C: не менее 30 ч при 982,2 °C и 151,7 МПа, типовая кривая даёт 60,2 ч - одна
# точка, platform/fea/materials.json in713c.lmp.spec_min; множитель по точке 2,007, в расчёте 2,0). То же определение и тот же
# множитель, что platform/fea/disc_thermal.py (LIFE_FACTOR_MIN, life_min_x2_h = life_local_h / LIFE_FACTOR_MIN, VERDICT_CURVE
# «min_x2»): h_min_x2 = h / LIFE_FACTOR_MIN по каждой ступени, правило life_hot - h_min_x2 >= LIFE_MIN (то же, что типовой ресурс
# >= 50 000 ч); типовая кривая - справочная колонка h (как было). Та же кривая - у пределов «на 25 000 ч» каталога: металл
# неохлаждаемого соплового аппарата (make_model.NGV_BASIS: 25 000 ч -> 25 000 × 2 по той же LMP; переключатель ngv_x2) и T41
# неохлаждаемого радиального литого колеса (900 °C -> 885,7 °C, LMP C = 20; переключатель radial_x2). Предел осевой неохлаждаемой
# лопатки K418 (make_model.AX_BLADE_K418_GAS) уже на 50 000 ч; пределы охлаждаемых колёс - без срока (оценка класса).
LIFE_FACTOR_MIN = 2.0
CURVE_KEY = dict(min_x2="h_min_x2", typical="h")       # ключ ресурса вердикта в life_hot по кривой
# (d) Решение владельца 04.12.2026 (второе окно): члены линейки с нужной удельной работой выше предела простой машины - Titan 130,
# Taurus 65, Taurus 70, SGT-400 13/15 МВт - в ветку «с запасом»: охлаждаемая монокристаллическая 1-я ступень турбины газогенератора,
# T41 +25…+50 K, «сначала процесс с кривой ×2 и пределом AN² по CalculiX». Профиль процесса «sc» (process_space.PROFILES: поверх
# simple_plus, осевая турбина, класс K, колесо K418 - CM247LC только в simple_plus) на точках ветки KVS-1…KVS-5 (_track.SC_POINTS):
# рабочая лопатка 1-й ступени - монокристалл (turbine.mat_st1; позиция blade-sc-cooled-st1 каталога routes/gtu/materials; ρ -
# make_model.MAT['SC'] 8700; кривая - strength_l1.creep_material('SC'): IN-713C со сдвигом +75 K, оценка), остальные ступени -
# сплав колеса.
SC_T41_DT = 50.0         # K: предел T41 при монокристаллической 1-й ступени = предел класса K с равноосной литой лопаткой
#                          (make_model.t41_limit: осевая 1100 °C, оценка) + SC_T41_DT, не выше предела СА класса K (NGV_T41['K'] 1200 °C).
#                          Решение владельца - +25…+50 K, принят верх диапазона: окно гена t41 идёт от предела минус 200 K, поиск
#                          видит и +25; чувствительность +25 - README процесса, раздел v2.3. Выигрыш монокристалла над направленной
#                          кристаллизацией по металлу 25-50 K (Gell, Duhl, Giamei 1980 - по выдержке поиска; каталог)
SC_AN2_LIFE_H = 25000.0  # ресурс, на который строится таблица предела AN² 1-й ступени (sc_an2_table; кривая вердикта)
# Предел AN² по CalculiX (решение владельца 04.12.2026, ветка «с запасом»): напряжение в корне модели blade_root - K_T·ρ·AN²·π/1800 с
# K_T одной лопатки frame3 (turb3, последняя ступень: втулка/периферия 0,60, площадь профиля на периферии / в корне 0,40; AN² - по
# выходному сечению). Стержень лопатки в CalculiX (make_jobs_sc_an2.py, sc_an2_ccx_results.json: 60 стержней, две сетки) совпал с
# формулой стержня frame3_fea.blade_root_stress до 1e-6; по ней же у 1-й ступени frame3 (turb1: втулка/периферия 0,885, сужение 0,7)
# K_T в определении модели 0,744 против 0,563 у turb3 - лопатка 1-й ступени при том же AN² нагружена в 1,32 раза сильнее. Поправка
# формы монокристаллической лопатки 1-й ступени (sc_shape_factor): K_T turb1 / K_T turb3, пересчитанная на втулку/периферию 1-й
# ступени цепочки стержнем kt_bar; сужение - SC_ST1_TAPER = сужение turb1 frame3 (frame3_fea A['turb_taper'][0], оценка frame3).
SC_ST1_TAPER = 0.7
V23 = dict(
    life_x2=True,        # (e) правило life_hot - по кривой «минимальная ×2» (выключено - типовая, как до 04.12)
    sc_st1=True,         # (d) монокристаллическая 1-я ступень профиля «sc»: свой предел T41, ресурс ступени 1 по монокристаллу,
                         #     пункт TRL (выключено - профиль «sc» = simple_plus с K418, осевой, классом K)
    ngv_x2=True,         # (e) предел металла неохлаждаемого СА (make_model.NGV_BASIS) - на 25 000 ч по кривой вердикта (× life_factor);
                         #     выключено - 25 000 ч по типовой, как до 04.12 (правила T41_class класса U, ngv_T*, pt_ngv_T*)
    sc_an2_ccx=True,     # (d) напряжение в корне монокристаллической лопатки 1-й ступени - с поправкой формы по CalculiX
                         #     (sc_shape_factor; предел AN² ступени = таблица / поправка); выключено - K_T frame3 без поправки
    radial_x2=True,      # (e) предел T41 неохлаждаемого радиального литого колеса (make_model.t41_limit: 900 °C + dT_cap на 25 000 ч,
                         #     оценка каталога) - на 25 000 ч по кривой вердикта (make_model.life_shift_T, LMP C = 20: 885,7 °C);
                         #     выключено - 900 °C, как до 04.12. Ресурс обода каждого колеса - life_hot (кривая вердикта и так)
)


def verdict_curve():
    """кривая вердикта ресурса горячей части (v2.3): «min_x2» - минимальная ×2 (решение владельца 04.12.2026), «typical» - типовая"""
    return "min_x2" if V23["life_x2"] else "typical"


def life_factor(curve=None):
    """во сколько раз срок по кривой вердикта меньше срока по типовой кривой: «min_x2» - LIFE_FACTOR_MIN, «typical» - 1"""
    return LIFE_FACTOR_MIN if (curve or verdict_curve()) == "min_x2" else 1.0


def ngv_life_factor():
    """множитель срока предела металла неохлаждаемого СА (make_model.ngv_limit): кривая вердикта при V23['ngv_x2'], иначе 1"""
    return life_factor() if V23["ngv_x2"] else 1.0


def wheel_life_factor():
    """множитель срока предела T41 неохлаждаемого радиального литого колеса (make_model.t41_limit, 900 °C на 25 000 ч): кривая
    вердикта при V23['radial_x2'], иначе 1"""
    return life_factor() if V23["radial_x2"] else 1.0


def mat_st1_t(t):
    """сплав рабочей лопатки 1-й ступени ГГ, отличный от сплава колеса (v2.3, профиль «sc»: монокристалл), по описанию турбины t;
    None - как колесо (переключатель sc_st1 выключен, турбина не осевая или класс не K)"""
    m = t.get("mat_st1")
    if not (m and V23["sc_st1"]) or t.get("type") != "О" or t.get("cool") != "K":
        return None
    return m


def mat_st1(C):
    return mat_st1_t(C["turbine"])


def t41_limit_t(t):
    """предел T41 по описанию турбины t (dict type, cool, mat, make, hot_mat, mat_st1): make_model.t41_limit (предел металла
    неохлаждаемого СА - по кривой вердикта при V23['ngv_x2'], неохлаждаемого радиального колеса - при V23['radial_x2']); при
    монокристаллической 1-й ступени (v2.3) - предел класса K с равноосной лопаткой + SC_T41_DT, не выше предела СА класса K. Один
    источник для process_space.decode / encode (окно гена t41), правила T41_class и опорных концепций process_eval"""
    MK = T.MK()
    f, fw = ngv_life_factor(), wheel_life_factor()
    kw = {}                                                     # множитель 1 - прежний вызов (make_model до v2.3)
    if f != 1.0:
        kw["ngv_life_factor"] = f
    if fw != 1.0:
        kw["wheel_life_factor"] = fw
    tl, tb = MK.t41_limit(t["type"], t["cool"], t["mat"], t["make"], t.get("hot_mat"), **kw)
    m1 = mat_st1_t(t)
    if not m1:
        return tl, tb
    ngv = MK.NGV_T41["K"][0]
    tl2 = min(tl + SC_T41_DT, ngv)
    return tl2, (f"монокристаллическая охлаждаемая 1-я ступень ({m1}): предел класса K с равноосной лопаткой {tl:.0f} °C + "
                 f"{SC_T41_DT:.0f} K (решение владельца 04.12.2026: +25…+50 K), не выше СА класса K {ngv:.0f} °C")


def kt_bar(hub_tip, taper):
    """K_T стержня лопатки с площадью, линейно сужающейся от корня до taper·A_корня: σ_корня / σ нерасширенного кольца
    ρω²(r_п² - r_вт²)/2 (frame3_fea.blade_root_stress; CalculiX стержня совпал с ней до 1e-6 - sc_an2_ccx_results.json)"""
    rh, h = float(hub_tip), 1.0 - float(hub_tip)
    return (rh * h * (1.0 + taper) / 2.0 + h * h * (0.5 - (1.0 - taper) / 3.0)) / ((1.0 - rh * rh) / 2.0)


def _kt_f3(part):
    """(втулка/периферия, сужение, K_T в определении модели) лопатки frame3 part: K_T = σ_корня / (ρ·AN²·π/1800), AN² - по выходному
    сечению ступени (как strength_l1.k_taper для turb3)"""
    ST = T.ST()
    g = ST._data()["f3"]["parts"][part]["geometry"]
    rho = float(ST._data()["mats"]["in713c"]["density"])
    k = float(g["sigma_root_MPa"]) * 1e6 / (rho * float(g["AN2_point_m2rpm2"]) * math.pi / 1800)
    return g["r_hub_m"] / g["r_tip_m"], float(g["taper"]), k


def sc_shape_factor(hub_tip=None):
    """поправка формы напряжения в корне лопатки 1-й ступени (v2.3, предел AN² по CalculiX), при одном определении AN² (выходное
    сечение): K_T 1-й ступени frame3 (turb1, сужение SC_ST1_TAPER) / K_T модели (turb3, strength_l1.k_taper), пересчитанный на
    втулку/периферию ступени по стержню kt_bar (CalculiX - до 1e-6). hub_tip None - как у turb1 frame3. Оценка формы: полое перо,
    анизотропия, замок не учтены; отношение выходного кольца к среднему - как у turb1 frame3"""
    h1, _t1, k1 = _kt_f3("turb1")
    _, _, k3 = _kt_f3("turb3")
    tau = SC_ST1_TAPER
    f = k1 / k3
    if hub_tip is not None:
        f *= kt_bar(hub_tip, tau) / kt_bar(h1, tau)
    return f


def sc_an2_limit(T_metal_C, shape=1.0, life_h=None, curve=None, rho=None):
    """предел AN² монокристаллической лопатки при температуре металла T_metal_C: AN², при котором напряжение в корне
    blade_root(ρ SC, AN²) × shape равно длительной прочности за life_h × life_factor(curve) по кривой IN-713C со сдвигом
    монокристалла. Возврат (AN², σ_доп МПа, экстраполяция). Одна функция для sc_an2_table и life_hot"""
    ST, MK = T.ST(), T.MK()
    dT, _ = ST.creep_material("SC")
    rho = rho or MK.rho("SC", 8700.0)
    sig, extr = ST.sigma_allow(T_metal_C, (life_h or SC_AN2_LIFE_H) * life_factor(curve), dT)
    return sig / (ST.blade_root(rho, 1.0) * shape), sig, bool(extr)          # blade_root линеен по AN²


def sc_an2_table(T_metal_C=(800.0, 850.0, 900.0, 950.0, 1000.0, 1050.0), life_h=None, curve=None):
    """предел AN² рабочей лопатки 1-й ступени из монокристалла (v2.3) по температуре металла - sc_an2_limit без поправки формы
    (форма опорной лопатки frame3). ОЦЕНКА: обращение той же модели, что правило life_hot, - не независимый предел; проверка CalculiX
    (стержень лопатки с плотностью монокристалла, тот же метод, что frame3_fea.blade_bar_ccx) - make_jobs_sc_an2.py: поправка формы
    по геометрии - sc_shape_factor. Возврат: dict(rows=[dict(T_metal_C, AN2 м²·(об/мин)², sigma_MPa, extrapolated)], basis, ...)"""
    ST, MK = T.ST(), T.MK()
    life_h = life_h or SC_AN2_LIFE_H
    dT, dT_basis = ST.creep_material("SC")
    rho = MK.rho("SC", 8700.0)
    rows = []
    for Tm in T_metal_C:
        a, sig, extr = sc_an2_limit(Tm, 1.0, life_h, curve, rho)
        rows.append(dict(T_metal_C=Tm, AN2=round(a, -4), sigma_MPa=round(sig, 1), extrapolated=extr))
    return dict(rows=rows, life_h=life_h, life_factor=life_factor(curve), curve=curve or verdict_curve(), rho=rho, dT_K=dT,
                dT_basis=dT_basis, status="оценка",
                basis=("обращение strength_l1.blade_root (K_T frame3) и sigma_allow (Ларсон - Миллер IN-713C со сдвигом монокристалла); "
                       "поправка формы по CalculiX - sc_shape_factor (make_jobs_sc_an2.py); полое перо, анизотропия и концентрация у "
                       "отверстий не учтены"))


def n_cooled(C, nt=None):
    """охлаждаемых ступеней турбины газогенератора (сопловой аппарат + рабочая лопатка): 0, если ротор не охлаждается;
    класс K - ген ncool (1 или 2, не больше числа ступеней); P с печатным колесом - 1"""
    MK = T.MK()
    t = C["turbine"]
    if not MK.rotor_cooled(t["cool"], t["make"]):
        return 0
    n = int(t.get("n_cool") or 1) if t["cool"] == "K" else 1
    nt = nt or t.get("nt_used") or (t["nt"] if t["nt"] != "auto" else None)
    return min(n, int(nt)) if nt else n


def n_ngv_cooled(C, nt=None):
    """охлаждаемых сопловых аппаратов: U, C - 0; N, P - 1-й ступени; K - как рабочих лопаток (1 или 2)"""
    cool = C["turbine"]["cool"]
    if cool in ("U", "C"):
        return 0
    return max(1, n_cooled(C, nt)) if cool == "K" else 1


def cool_fracs(C):
    """доли воздуха охлаждения (сопловой аппарат, ротор) основной и повторной ступени - make_model.COOL_AIR; класс K2 -
    плюс K2_AIR к воздуху ротора (v2)"""
    MK = T.MK()
    t = C["turbine"]
    xn, xr = MK.COOL_AIR[t["cool"]]
    if not MK.rotor_cooled(t["cool"], t["make"]):
        xr = 0.0
    elif t["cool"] == "K" and n_cooled(C) >= 2:
        xr += K2_AIR
    xn2 = xr2 = 0.0
    if C["hx"]["reheat"] and t["cool"] != "U":
        xn2, xr2 = xn, xr
    return xn, xr, xn2, xr2


def t41_limit(C):
    """v2.1: класс U - предел сплава СА; v2.3: монокристаллическая 1-я ступень профиля «sc» - t41_limit_t"""
    return t41_limit_t(C["turbine"])


def static_rules(C):
    t = C["turbine"]
    FS = T.FS()
    R = []
    if t["mat"] not in FS.MAT_TW.get(t["make"], []):
        R.append(dict(code="turb_mat_make", hard=True, ok=False,
                      text=f"сплав {t['mat']} не изготавливается способом «{t['make']}» (funnel_space.MAT_TW)"))
    if t["cool"] == "C" and not (t["type"] == "Р" and t["mat"] == "Si3N4" and t["make"] == "керамика"):
        R.append(dict(code="cool_C", hard=True, ok=False,
                      text="класс C - керамическое радиальное колесо Si3N4 (CGT302; осевых керамических колёс в треке нет, "
                           "make_model.CERAMIC: только turb_radial)"))
    if t["cool"] != "C" and t["make"] == "керамика":
        R.append(dict(code="ceramic_class", hard=True, ok=False, text="керамическое колесо - только класс C"))
    if t["cool"] == "P" and t["hot_make"] != "печать":
        R.append(dict(code="cool_P_print", hard=True, ok=False,
                      text="класс P - печатные каналы в сопловом аппарате: горячая часть печатная (make_model.COOL_AIR_BASIS)"))
    if t["mat"] == "SC" and t["type"] != "О":
        R.append(dict(code="sc_axial", hard=True, ok=False, text="монокристаллические лопатки - осевая турбина (make_model.MAT['SC'])"))
    if t["hot_mat"] not in FS.MAT_HOT.get(t["hot_make"], []) + T.MK().MAT_NGV_V21.get(t["hot_make"], []):     # v2.1: ген nmat
        R.append(dict(code="hot_mat_make", hard=True, ok=False,
                      text=f"сплав горячей части {t['hot_mat']} не изготавливается способом «{t['hot_make']}» (funnel_space.MAT_HOT)"))
    tl, tb = t41_limit(C)
    R.append(dict(code="T41_class", hard=True, ok=t["t41"] <= tl + 1e-6, val=t["t41"], lim=tl,
                  text=f"T41 по классу охлаждения {t['cool']} и сплаву {t['mat']}: {tb}"))
    if C["hx"]["reheat"]:
        R.append(dict(code="T41_reheat", hard=True, ok=C["hx"]["t_rh"] <= tl + 1e-6, val=C["hx"]["t_rh"], lim=tl,
                      text="газ после межтурбинной камеры - тот же предел класса охлаждения (оценка)"))
        if C["rotors"] == 1 and t["nt"] != "auto" and int(t["nt"]) < 2:
            R.append(dict(code="reheat_stages", hard=True, ok=False,
                          text="подогрев на одном валу делит расширение: нужны не меньше двух ступеней турбины"))
    return R


def nt_auto(C, w_turb, U_max, dhs_fn=None):
    """число ступеней турбины газогенератора «auto»: осевая - наименьшее с ψ = w/(nt·U²) <= PSI_AUTO при пределе U;
    радиальная - наименьшее с U/C0 >= NU_AUTO (C0 по перепаду ступени)"""
    t = C["turbine"]
    if t["nt"] != "auto":
        return int(t["nt"])
    lo = 2 if (C["hx"]["reheat"] and C["rotors"] == 1) else 1
    if t["type"] == "О":
        return max(lo, min(3, math.ceil(w_turb / (PSI_AUTO * U_max ** 2) - 1e-9)))
    for nt in range(lo, 3):
        dhs = dhs_fn(nt) if dhs_fn else w_turb / nt / 0.86
        if U_max / math.sqrt(2 * max(dhs, 1.0)) >= NU_AUTO:
            return nt
    return 2


def npt_auto(C, w_pt, U_pt):
    t = C["turbine"]
    if C["rotors"] != 2:
        return 0
    if t["npt"] != "auto":
        return int(t["npt"])
    return max(1, min(3, math.ceil(w_pt / (PSI_AUTO * U_pt ** 2) - 1e-9)))


def _row_air(C, nc):
    """воздух охлаждения, выходящий в проточную часть за ротором ступени k = 1..nc (доли от 1 кг/с воздуха): ротор 1-й
    ступени - make_model.COOL_AIR[класс][1]; у K2 - ещё K2_AIR пополам: сопловой аппарат 2-й ступени (перед её ротором -
    т. е. за ротором 1-й) и ротор 2-й ступени. Сумма = воздух ротора цепочки (cool_fracs)"""
    MK = T.MK()
    t = C["turbine"]
    if nc <= 0:
        return []
    x1 = MK.COOL_AIR[t["cool"]][1]
    if nc >= 2:
        return [x1 + K2_AIR / 2, K2_AIR / 2]
    return [x1]


def _add_purge(E, mix, purge, T_p, m_sec, nst):
    """v2.2: к воздуху за ротором ступени k (mix: пары (доля от газа входа сечения, T)) - продувка полости диска k (purge: доли от
    1 кг/с воздуха, T_p): одна пара на ступень, температура смеси - по энтальпии воздуха"""
    out = []
    for k in range(nst):
        x_c, T_c = mix[k] if (mix and k < len(mix)) else (0.0, None)
        x_p = purge[k] / m_sec if k < len(purge) else 0.0
        if x_p <= 0.0:
            out.append((x_c, T_c))
        elif x_c <= 0.0:
            out.append((x_p, T_p))
        else:
            out.append((x_c + x_p, E.T_h((x_c * E.h(T_c, 0.0) + x_p * E.h(T_p, 0.0)) / (x_c + x_p), 0.0)))
    return out


def _section_axial(FS, sec, nst, U, phi, eta_p, p_exit, air, T2c, G_core, n, purge=None, T_p=None):
    mix = None
    if V2_DILUTE and air:
        mix = [(X_MIX_FRAC * x / sec["m"], T2c) for x in air]
    if purge:                                     # v2.2: продувка полостей дисков (chain.run purge) - за ротором своей ступени
        mix = _add_purge(FS._E(), mix, purge, T_p, sec["m"], nst)
    return FS.axial_stages(sec["T_in"], sec["p_in"], sec["b"], sec["w"], nst, U, phi, eta_p, p_exit,
                           m=sec["m"] * G_core if n else None, n=n, mix=mix)


def chain_stages(C, fc, perf, g, ch, G):
    """ступени осевой турбины ГГ и СТ по сечениям цепочки блоков (v2, ревью 04.12.2026) - для M2, AN² и ресурса.
    Одновальная без подогрева - сечение «турбина» (T41, p4, работа и расход цепочки); одновальная с подогревом - «до подогрева»
    и «после подогрева» со своими входом и работой, ступени делятся по доле работы (не меньше одной на сечение); свободная СТ -
    «турбина газогенератора» и «силовая турбина» (вход СТ - после смешения воздуха ротора и межтурбинной камеры). Воздух
    охлаждения ротора охлаждаемых ступеней - к газу перед следующей ступенью (V2_DILUTE). У каждой ступени: section, cooled
    (охлаждаемая рабочая лопатка), ngv_cooled, first (первая ступень сечения - её газ ограничен T41_class / T41_reheat).
    Возврат dict(gg, pt, sections) в формате funnel_space.turb_stages; радиальная ГГ - gg None, колёса - в gg_radial"""
    FS = T.FS()
    secs = ch["sections"]
    T2c, p_exit = ch["T2"], ch["p_exit"]
    nt = int(fc["nt"])
    nc, nn = n_cooled(C, nt), n_ngv_cooled(C, nt)
    xn, xr, xn2, xr2 = cool_fracs(C)
    n = g["n"] if g else None
    G_core = G / fc["cores"]
    out = dict(gg=None, pt=None, gg_radial=None, sections=[], chain=True)
    pg = ch.get("purge")                          # v2.2: продувка дисков - только если её считала цепочка (blocks/rotor.py)
    if pg and pg.get("lost"):                     # ревью 04.12.2026: воздух потерян - за последней турбиной, по ступеням не подмешивается
        pg = None
    p_gg = list(pg["gg"]) if pg else []
    p_pt = list(pg["pt"]) if pg else []
    single = C["rotors"] == 1
    gg_secs = secs if single else secs[:1]
    if single and len(gg_secs) == 2:
        W = [s["m"] * s["w"] for s in gg_secs]
        n1 = max(1, min(nt - 1, int(round(nt * W[0] / sum(W))))) if nt >= 2 else 1
        split = [n1, max(1, nt - n1)]
    else:
        split = [nt]
    cool_sec = [(nc, nn)] + [((nc if xr2 > 0 else 0), (nn if xn2 > 0 else 0))]
    if fc["turb"] == "О":
        st = []
        k0 = 0
        for j, (sec, ns) in enumerate(zip(gg_secs, split)):
            ncj, nnj = cool_sec[min(j, 1)]
            rows = _section_axial(FS, sec, ns, perf["Ut"], fc["phit"], perf["eta_gg"], sec["p_out"], _row_air(C, ncj), T2c, G_core, n,
                                  purge=p_gg[k0:k0 + ns], T_p=pg["T_gg"] if pg else None)
            k0 += ns
            for q in rows:
                q.update(section=sec["name"], stage_in_section=q["stage"], cooled=q["stage"] <= ncj, ngv_cooled=q["stage"] <= max(nnj, 0),
                         first=q["stage"] == 1)
            st += rows
        for k, q in enumerate(st):
            q["stage"] = k + 1
        out["gg"] = st
    else:
        wh = []
        k0 = 0
        for j, (sec, ns) in enumerate(zip(gg_secs, split)):
            ncj, _ = cool_sec[min(j, 1)]
            air = _row_air(C, ncj) if V2_DILUTE else []
            E = FS._E()
            T01, bk, mu = sec["T_in"], sec["b"], 1.0
            for k in range(ns):
                wh.append(dict(section=sec["name"], stage_in_section=k + 1, T01=T01, b=bk, cooled=k + 1 <= ncj, first=k == 0))
                T03 = E.T_h(E.h(T01, bk) - sec["w"] / ns / mu, bk)
                if k < len(air) and air[k] > 0:
                    x = X_MIX_FRAC * air[k] / sec["m"]
                    H = mu * E.h(T03, bk) + x * E.h(T2c, 0.0)
                    bk = mu * bk / (mu + x)
                    mu += x
                    T03 = E.T_h(H / mu, bk)
                if pg and k0 + k < len(p_gg) and p_gg[k0 + k] > 0:      # v2.2: продувка задней полости колеса
                    x = p_gg[k0 + k] / sec["m"]
                    H = mu * E.h(T03, bk) + x * E.h(pg["T_gg"], 0.0)
                    bk = mu * bk / (mu + x)
                    mu += x
                    T03 = E.T_h(H / mu, bk)
                T01 = T03
            k0 += ns
        for k, q in enumerate(wh):
            q["stage"] = k + 1
        out["gg_radial"] = wh
    if not single and C["rotors"] == 2 and len(secs) >= 2:
        sec = secs[-1]
        npt = int(fc["npt"])
        ncp = nc if (C["hx"]["reheat"] and xr2 > 0) else 0
        nnp = nn if (C["hx"]["reheat"] and xn2 > 0) else 0
        n_pt = 60 * g["pt"]["U"] / (math.pi * g["pt"]["D"]) if g and g.get("pt") else None
        rows = _section_axial(FS, sec, npt, perf["Upt"], fc["phipt"], perf["eta_pt"], p_exit, _row_air(C, ncp), T2c, G, n_pt,
                              purge=p_pt, T_p=pg["T_pt"] if pg else None)
        for q in rows:
            q.update(section=sec["name"], stage_in_section=q["stage"], cooled=q["stage"] <= ncp, ngv_cooled=q["stage"] <= nnp,
                     first=q["stage"] == 1)
        out["pt"] = rows
    out["sections"] = [dict(name=s["name"], n_stages=ns) for s, ns in zip(gg_secs, split)]
    if out["pt"]:
        out["sections"].append(dict(name=secs[-1]["name"], n_stages=int(fc["npt"])))
    return out


def life_hot(C, fc, perf, g, ch=None, G=None):
    """ресурс горячей части по длительной прочности лопаток (strength_l1: Ларсон - Миллер IN-713C со сдвигом сплава), по
    каждой ступени. Осевая турбина газогенератора: напряжение в корне лопатки ступени k - blade_root(ρ, AN²_k) (K_T по frame3),
    металл - T_rel на входе в ротор ступени k минус DT_COOL 175 K у охлаждаемых ступеней; ступени и AN² - по сечениям цепочки
    (chain_stages: подогрев, воздух охлаждения перед следующей ступенью; v2, ревью 04.12.2026), без цепочки - funnel_space.
    turb_stages по быстрому циклу. Радиальная - обод каждого колеса (T_rel обода = T01 колеса - U²/2cp, напряжение - как
    funnel_l1.strength по U колеса; прежде - только 1-го колеса). Силовая турбина - K418 (печатное колесо - сплав колеса
    турбины), ρ 8000; охлаждается только за межтурбинной камерой, если цикл даёт ей воздух ротора (xr2). Керамика Si3N4 - кривой
    длительной прочности нет: ступени ГГ в unchecked (правило life_hot_nodata - жёсткий отказ, V2_LIFE_NODATA).
    Сопловые аппараты за охлаждаемыми - газ на входе не выше make_model.NGV_T41['U'] (1000 °C, неохлаждаемый СА); первая
    ступень каждого сечения - правила T41_class и T41_reheat.
    Возврат: dict(h - наименьший ресурс посчитанных ступеней, ч (None - не считался), stages, ngv, unchecked, note)"""
    FS, MK, ST = T.FS(), T.MK(), T.ST()
    nt = int(fc["nt"])
    nc, nn = n_cooled(C, nt), n_ngv_cooled(C, nt)
    out = dict(h=None, n_cooled=nc, n_ngv_cooled=nn, stages=[], ngv=[], unchecked=[], limit_h=LIFE_MIN,
               basis="strength_l1.rupture_hours (Ларсон - Миллер IN-713C, сдвиг сплава creep_material), blade_root (K_T frame3), "
                     f"DT_COOL {ST.DT_COOL:.0f} K у охлаждаемых ступеней; LIFE_MIN - решение владельца 03.12.2026")
    if g is None or perf is None:
        return out
    use_chain = V2_STAGES_CHAIN and ch is not None and ch.get("ok") and G
    if use_chain:
        pre = perf.get("turb_stages")
        ts = pre if (pre and pre.get("chain")) else chain_stages(C, fc, perf, g, ch, G)
    else:
        ts = FS.turb_stages(fc, perf, g)
        ts = dict(ts, gg_radial=None)
        for q in ts["gg"] or []:
            q.setdefault("cooled", q["stage"] <= nc)
            q.setdefault("ngv_cooled", q["stage"] <= nn)
            q.setdefault("first", q["stage"] == 1)
        for q in ts["pt"] or []:
            q.setdefault("cooled", False)
            q.setdefault("ngv_cooled", False)
            q.setdefault("first", q["stage"] == 1)
    out["chain"] = bool(use_chain)
    fn = ngv_life_factor()                        # v2.3 (ngv_x2): срок предела металла СА - по кривой вердикта
    ngv_lim, ngv_basis = (MK.ngv_limit(fc.get("mat_hot"), fn) if fn != 1.0 else   # v2.1: металл неохлаждаемого СА по сплаву
                          MK.ngv_limit(fc.get("mat_hot")))                           # (было класс U, 1000 °C)
    ngv_b = {} if ngv_lim == MK.NGV_T41["U"][0] else dict(basis=ngv_basis)
    mat = fc["mat_tw"]
    dT, basis = ST.creep_material(mat)
    m1 = mat_st1(C)                               # v2.3: монокристаллическая 1-я ступень (профиль «sc»)
    lives = []
    if fc["turb"] == "О" and ts["gg"]:
        rho = MK.rho(mat, 8000.0)
        if m1:
            rho1, (dT1, basis1) = MK.rho(m1, 8000.0), ST.creep_material(m1)
        for s in ts["gg"]:
            k = s["stage"]
            if s["T_rel_in"] is None:
                out["stages"].append(dict(turbine="ГГ", stage=k, life_h=0.0, note="скорость за соплом больше перепада",
                                          section=s.get("section")))
                lives.append(0.0)
                continue
            sc = bool(m1) and k == 1
            rho_k, dT_k, mat_k = (rho1, dT1, m1) if sc else (rho, dT, mat)
            Tb = s["T_rel_in"] - 273.15 - (ST.DT_COOL if s["cooled"] else 0.0)
            shape, ht = 1.0, None
            if sc and V23["sc_an2_ccx"]:            # v2.3: напряжение монокристаллической лопатки - с поправкой формы по CalculiX
                n_gg = (g or {}).get("n")
                if s.get("h3") and n_gg and s["AN2"] > 0:
                    Dm = s["AN2"] / (math.pi * s["h3"] * n_gg * n_gg)
                    ht = max(0.0, (Dm - s["h3"]) / (Dm + s["h3"]))
                shape = sc_shape_factor(ht)
            sig = ST.blade_root(rho_k, s["AN2"]) * shape
            life, extr = ST.rupture_hours(sig, Tb, dT_k)
            life = 0.0 if life is None else life
            out["stages"].append(dict(turbine="ГГ", stage=k, cooled=bool(s["cooled"]), T_metal_C=round(Tb, 1), sigma_MPa=round(sig, 1),
                                      AN2=round(s["AN2"], 0), life_h=_r(life), extrapolated=extr, mat=mat_k, section=s.get("section"),
                                      T_gas_C=round(s["T01"] - 273.15, 1)))
            if sc:                                # v2.3: предел AN² ступени 1 - sc_an2_limit (оценка; обращение той же модели)
                lim, _, _ = sc_an2_limit(Tb, shape, LIFE_MIN, rho=rho1)
                out["stages"][-1]["shape_factor"] = round(shape, 4)
                out["sc_st1"] = dict(mat=m1, rho=rho1, dT_K=dT1, basis=basis1, T_metal_C=round(Tb, 1), AN2=round(s["AN2"], 0),
                                     AN2_lim=round(lim, -4), AN2_margin=round(lim / s["AN2"] - 1.0, 4) if s["AN2"] > 0 else None,
                                     shape_factor=round(shape, 4), hub_tip=None if ht is None else round(ht, 4),
                                     curve=verdict_curve(), status="оценка")
            lives.append(life)
        for s in ts["gg"]:
            if s["first"] or s["ngv_cooled"]:            # 1-я ступень сечения - правила T41_class / T41_reheat (предел класса)
                continue
            out["ngv"].append(dict(stage=s["stage"], T_gas_C=round(s["T01"] - 273.15, 1), limit_C=ngv_lim, turbine="ГГ", **ngv_b))
    elif fc["turb"] == "Р" and mat == "Si3N4":
        out["unchecked"].append("ГГ (радиальная, Si3N4): кривой длительной прочности керамики нет - ресурс не проверен")
    elif fc["turb"] == "Р":
        E = FS._E()
        U = g["tg"]["U"]
        rho = MK.rho(mat, 8000.0)
        ex = ST._data()["cases"]["turb130_in713c"]["result"]
        if ts.get("gg_radial") and V2_RADIAL_WHEELS:
            wheels = ts["gg_radial"]
        else:
            wheels = [dict(stage=1, T01=fc["t41"] + 273.15, b=perf["r"]["t"]["b"], cooled=nc >= 1, section=None)]
            if not use_chain:
                wheels[0]["T01"] = fc["t41"] + 273.15
        for wv in wheels:
            Tg = wv["T01"]
            bq = wv.get("b", perf["r"]["t"]["b"])
            cpg = (E.h(Tg + 1, bq) - E.h(Tg - 1, bq)) / 2
            T_rim = Tg - 273.15 - U ** 2 / (2 * cpg) - (ST.DT_COOL if wv["cooled"] else 0.0)
            w = ST.wheel("rturb", mat, rho, U, T_rim - 200.0, solid=True)
            s_rim = ex["creep"]["local_at"]["vm_MPa"] * w["scale_stress"]
            life, extr = ST.rupture_hours(s_rim, T_rim, dT)
            life = 0.0 if life is None else life
            out["stages"].append(dict(turbine="ГГ (радиальная)", stage=wv["stage"], cooled=bool(wv["cooled"]), T_metal_C=round(T_rim, 1),
                                      sigma_MPa=round(s_rim, 1), life_h=_r(life), extrapolated=extr, mat=mat, section=wv.get("section"),
                                      T_gas_C=round(Tg - 273.15, 1)))
            lives.append(life)
    if ts["pt"]:
        mpt = fc["m_tw"] if fc["m_tw"] != "керамика" else "литьё"
        matpt = fc["mat_tw"] if mpt == "печать" else "K418"
        dTp, _ = ST.creep_material(matpt)
        for s in ts["pt"]:
            if s["T_rel_in"] is None:
                out["stages"].append(dict(turbine="СТ", stage=s["stage"], life_h=0.0, note="скорость за соплом больше перепада"))
                lives.append(0.0)
                continue
            Tb = s["T_rel_in"] - 273.15 - (ST.DT_COOL if s.get("cooled") else 0.0)
            sig = ST.blade_root(8000.0, s["AN2"])
            life, extr = ST.rupture_hours(sig, Tb, dTp)
            life = 0.0 if life is None else life
            out["stages"].append(dict(turbine="СТ", stage=s["stage"], cooled=bool(s.get("cooled")), T_metal_C=round(Tb, 1),
                                      sigma_MPa=round(sig, 1), AN2=round(s["AN2"], 0), life_h=_r(life), extrapolated=extr, mat=matpt,
                                      T_gas_C=round(s["T01"] - 273.15, 1)))
            lives.append(life)
        if use_chain:
            for s in ts["pt"]:
                if s["first"] or s.get("ngv_cooled"):
                    continue
                out["ngv"].append(dict(stage=s["stage"], T_gas_C=round(s["T01"] - 273.15, 1), limit_C=ngv_lim, turbine="СТ", **ngv_b))
    if lives:
        out["h"] = _r(min(lives))
    out["note"] = f"охлаждаемых ступеней ГГ {nc}, сопловых аппаратов {nn}; {basis}" + \
        ("; ступени по сечениям цепочки" + (", воздух охлаждения перед следующей ступенью" if V2_DILUTE else "") if use_chain else "")
    if m1:
        out["note"] += f"; 1-я ступень - {m1} ({basis1})"
    if V23["life_x2"]:                            # v2.3: кривая вердикта «минимальная ×2»; типовая - справочная колонка h
        out["curve"] = "min_x2"
        out["life_factor"] = LIFE_FACTOR_MIN
        out["h_min_x2"] = None if out["h"] is None else _r(out["h"] / LIFE_FACTOR_MIN)
        for st in out["stages"]:
            if st.get("life_h") is not None:
                st["life_min_x2_h"] = _r(st["life_h"] / LIFE_FACTOR_MIN)
    return out


def life_verdict_h(lf):
    """ресурс горячей части по кривой вердикта (v2.3): h_min_x2 при «минимальной ×2», иначе h (типовая)"""
    return lf.get(CURVE_KEY[lf.get("curve", "typical")])


def _r(x):
    return None if x is None else (1e12 if x == float("inf") or x > 1e12 else round(float(x), 1))


def life_rules(C, lf):
    """правила ресурса горячей части (жёсткие, группа «ресурс»)"""
    if not V2_LIFE:
        return []
    R = []
    if lf["h"] is not None:
        worst = min(lf["stages"], key=lambda s: s["life_h"])
        if lf.get("curve") == "min_x2":           # v2.3: кривая «минимальная ×2» (решение владельца 04.12.2026)
            h = life_verdict_h(lf)
            R.append(dict(code="life_hot", hard=True, ok=h >= LIFE_MIN, val=h, lim=LIFE_MIN, group="ресурс", val_typical=lf["h"],
                          text=f"ресурс горячей части по длительной прочности лопаток, наименьший по ступеням ({worst['turbine']} "
                               f"ступень {worst['stage']}), по минимальной кривой (типовая / {LIFE_FACTOR_MIN:g}), ч - не ниже 25 000 ч "
                               "(решения владельца 03.12.2026 и 04.12.2026)"))
        else:
            R.append(dict(code="life_hot", hard=True, ok=lf["h"] >= LIFE_MIN, val=lf["h"], lim=LIFE_MIN, group="ресурс",
                          text=f"ресурс горячей части по длительной прочности лопаток, наименьший по ступеням ({worst['turbine']} "
                               f"ступень {worst['stage']}), ч - не ниже 25 000 ч (решение владельца 03.12.2026)"))
    if lf.get("unchecked") and V2_LIFE_NODATA:
        R.append(dict(code="life_hot_nodata", hard=True, ok=False, group="ресурс",
                      text="ресурс горячей части не проверен: " + "; ".join(lf["unchecked"]) + " (решение владельца 03.12.2026 - "
                           "ресурс не ниже 25 000 ч; до данных о ползучести колесо не засчитывается)"))
    for s in lf["ngv"]:
        pre = "pt_ngv_T" if s.get("turbine") == "СТ" else "ngv_T"
        txt = (f"газ перед неохлаждаемым сопловым аппаратом ступени {s['stage']} не выше 1000 °C (make_model.NGV_T41['U']: класс U "
               "gtu_family)") if not s.get("basis") else \
              f"газ перед неохлаждаемым сопловым аппаратом ступени {s['stage']} не выше {s['limit_C']:.0f} °C - {s['basis']}"
        R.append(dict(code=f"{pre}{s['stage']}", hard=True, ok=s["T_gas_C"] <= s["limit_C"] + 1e-6, val=s["T_gas_C"], lim=s["limit_C"],
                      group="ресурс", text=txt))
    return R


def trl_items(C):
    """v2.3: монокристаллическая 1-я ступень - пункт TRL make_model.TRL['лопатки_SC'] (серийные лопатки; поставка в КНР не изучена)"""
    m1 = mat_st1(C)
    if not m1:
        return []
    r = T.MK().TRL["лопатки_SC"]
    return [(f"лопатки 1-й ступени: монокристалл ({m1})", r["trl"], r["basis"])]


def report(C, ch, g, etas, nt, npt):
    t = C["turbine"]
    tl, tb = t41_limit(C)
    xn, xr, xn2, xr2 = cool_fracs(C)
    out = dict(variant=f"{t['type']}×{nt}" + (f" + СТ×{npt}" if C["rotors"] == 2 else ""), cool=t["cool"], cool_name=COOL[t["cool"]],
               mat=t["mat"], make=t["make"], hot=f"{t['hot_make']} {t['hot_mat']}", t41_C=t["t41"], t41_limit_C=tl, t41_basis=tb,
               x_cool=dict(ngv=xn, rotor=xr, ngv_rh=xn2, rotor_rh=xr2), n_cooled=n_cooled(C, nt), eta_gg_p=round(etas["gg"], 4),
               eta_pt_p=round(etas["pt"], 4) if etas.get("pt") else None, nt=nt, npt=npt)
    if mat_st1(C):                                # v2.3: монокристаллическая 1-я ступень профиля «sc»
        out["mat_st1"] = mat_st1(C)
    if ch.get("ok"):
        out["sections"] = [dict(name=s["name"], T_in_C=round(s["T_in"] - 273.15, 1), T_out_C=round(s["T_out"] - 273.15, 1),
                                p_in_bar=round(s["p_in"] / 1e5, 3), p_out_bar=round(s["p_out"] / 1e5, 3), ER=round(s["p_in"] / s["p_out"], 4),
                                w_kJkg=round(s["w"] / 1e3, 2)) for s in ch["sections"]]
    if g:
        tg = g["tg"]
        out["geometry"] = dict(D_m=round(tg["D"], 4), Dtip_m=round(tg["Dtip"], 4), U_ms=round(tg["U"], 1),
                               h_last_m=round(tg["h"], 4) if tg.get("h") else None, psi=round(tg["psi"], 3) if tg.get("psi") else None,
                               nu=round(tg["nu"], 3) if tg.get("nu") else None, AN2=round(tg["AN2"], 0) if tg.get("AN2") else None)
        if g["pt"]:
            p = g["pt"]
            out["pt_geometry"] = dict(D_m=round(p["D"], 4), Dtip_m=round(p["Dtip"], 4), U_ms=round(p["U"], 1), h_last_m=round(p["h"], 4),
                                      psi=round(p["psi"], 3), AN2=round(p["AN2"], 0))
    return out
