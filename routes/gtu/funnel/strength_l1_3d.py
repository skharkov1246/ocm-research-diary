"""Воронка двигателя-заменителя, уровень 1, v3.5: правила прочности ротора, сведённые с 3D L3 v3.3 (разбор отказов 07.12.2026:
«почему 3D-прочность L3 v3.3 отказывает там, где L1/L2 пропускали»). Всё - оценка.

Почему отдельный модуль: strength_l1.py и make_model.py закреплены sha256 в файлах задач живых прогонов 3D (fea_mass CHAIN) и
используются перебором процесса (blocks/turbine.py) и disc_thermal - их числа менять нельзя. Здесь - только новые функции; уровень 1
включает их флагом funnel_l1.STRENGTH_V35, пересчёт по готовым записям - recheck_l1_rules.py.

  * Колёса компрессора (правка C): плотность и свойства - реального сплава колеса, как 3D (parts3d.comp_parts + materials3d.for_part):
    «Ni» -> сплав турбины mat_tw, плотность make_model.MAT (CM247LC 8500 вместо 8000 «Ni»); Ti64 и Al - как прежде.
    σ0,2(T): Ti64 - таблица materials.json; никелевые - σ0,2(20)·σв(T)/σв(20) по таблицам IN-713C, как materials3d.Material.ys
    (оценка: при нагреве данных σ0,2 нет); Al - таблица AL_YS = materials3d.AL["ys_MPa"] (2618-T61 по памяти справочника, НЕ
    ПРОВЕРЕНО, оценка; тест сверяет числа с materials3d), за краем таблицы - крайнее значение, как 3D. До 09.12.2026 у Al σ0,2 не
    было, и правила текучести ступицы и корня кромки к Al-колёсам не применялись - это была дыра (оба Al-колеса L3 v3.3 в 3D -
    отказ).
    Правило текучести ступицы (жёсткое, решение D2 07.12.2026): yr_L1 = σ_L1/σ0,2(T1) <= 1/k_hub (σ_L1 - Мизес примера
    disk_results.json в масштабе ρU², как strength_l1.wheel; T1 - температура входа колеса). Правило и калибровка - в ОДНОЙ базе,
    базе отношения запасов (HUB_BASIS = "yr"), и при одной температуре σ0,2 (HUB_YS_T = "T1"): k_hub = наибольшее k_yr =
    yr_3D/yr_L1 по колёсам 3D без исключающих пометок (calib_l1_from_3d.ARTIFACTS), где yr_3D = σ_3D/σ0,2(T у пика) (post3d
    yield_ratio_avg, у цельных колёс - с поправкой Ламе на ложное отверстие), а yr_L1 считает hub_yield_L1 - та же функция, что у
    правила. Тогда yr_L1·k_hub - предсказание yr_3D, и на колесе оценки правило даёт ровно yr_3D <= 1.
    Почему T1, а не T_ср (решение D3 09.12.2026, принято как рекомендованное): пик 3D ступицы у расточки у всех колёс 3D v3.3 и
    v3.4 (кроме пиков на ободе, их калибровка исключает) лежит при T входа (расхождение до 0,4 °C). При σ0,2(T_ср)
    k_yr = k_L1·σ0,2(T_ср)/σ0,2(T1) несёт температурный множитель сплава: у Ti64 σ0,2 круто падает с температурой (множитель
    0,86-0,88), у никеля почти нет (около 0,98) - k_hub по Ti64 переносился на никель мягче 3D на 12-13 % (проверка 09.12).
    При σ0,2(T1) k_yr ≈ k_L1 (отношение напряжений; l1_calib_3d.json by_group.*.k_L1_over_k_yr) и переносится между сплавами. Калибровка в другой базе или при другой
    температуре (k_hub_basis не "yr", k_hub_ys_T не "T1" или нет поля) правило текучести ступицы выключает с пометкой в записи.
    Правило изгиба корня выходной кромки: σ_te = C_te·ρU2²·(b2/D2)²·sin β2л <= σ0,2(T2) (пик 3D у корня кромки - при T выхода).
    k_hub и C_te НЕ зашиты: l1_calib_3d.json (calib_l1_from_3d.py по итогам 3D); файла нет - эти два правила выключены, в записи
    колеса пометка «калибровки 3D нет».
  * Корень пера осевых ступеней (правка D): σ = ρω²·[r_h·h·(1+τ)/2 + h²·(1/2 − (1−τ)/3)] (frame3_fea.blade_root_stress, :209-212),
    h = (H2 + H3)/2, r_h = Dm/2 − h/2 (как frame3_fea.turbine_stage_geometry), ω из AN² = π·Dm·H3·n² записи; сужение τ - по
    положению ступени в своей турбине, как frame3 (turb_taper 0,7/0,6/0,4 - первая/вторая/последняя, frame3_fea.py:72, числа -
    frame3_fea_results.json parts.turbK.geometry.taper); для числа ступеней ≠ 3 - кусочно-линейно по относительному положению
    k/(n−1) через эти три точки (0; 0,5; 1); одна ступень - τ первой (0,7: меньше сужение - больше σ, оценка в запас). Прежняя
    постоянная K_T = 0,563 (strength_l1.k_taper) калибрована по 3-й ступени frame3 и занижала σ корня других ступеней на 4,7-10,4 %
    при развале и на 15-19 % без него; на 3-й ступени frame3 новая формула даёт те же 468,79 МПа.
    Сплав лопаток СТ - как parts3d.py:252-253: печать -> сплав турбины mat_tw (CM247LC 8500), иначе K418 (8000); кривая
    длительной прочности и σв - со сдвигом сплава (strength_l1.creep_material), как у ГГ.
  * Худшая ступень (правка B): разгон 120 % - по ступени, худшей по σ·1,2²/σв (у ГГ так было - wb), длительная прочность - по
    худшей по σ/σ_доп (wc). Прежде у СТ разгон считался для ступени, худшей по ползучести.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import make_model as MK          # noqa: E402
import strength_l1 as ST         # noqa: E402

CALIB_FILE = os.path.join(HERE, "l1_calib_3d.json")
NO_CALIB = "калибровки 3D нет (l1_calib_3d.json) - правила текучести ступицы и изгиба корня выходной кромки выключены"
TAPER_POS = (0.0, 0.5, 1.0)       # относительное положение ступеней frame3 (первая, вторая, последняя из трёх)
WHEEL_RHO_FALLBACK = 8000.0       # «Ni» без плотности сплава турбины в make_model.MAT (gtu_explore.finalize) - как прежний уровень 1
HUB_BASIS = "yr"                  # база k_hub: отношение запасов yr_3D/yr_L1 (калибровка) против yr_L1 <= 1/k_hub (правило yield_cN)
HUB_YS_T = "T1"                   # σ0,2 ступицы - при T входа колеса (решение D3 09.12.2026): там пик 3D у всех колёс; поле k_hub_ys_T
# σ0,2(T) алюминиевого колеса, °C -> МПа: те же числа, что fea_mass/materials3d.AL["ys_MPa"] (3D; test_l1_v35 сверяет) - НЕ ПРОВЕРЕНО
AL_YS = ((20.0, 340.0), (150.0, 310.0), (200.0, 250.0))
GROUPS = {"ti64": "Ti64", "in713c": "Ni", "al": "Al"}    # группа сплава колеса (ключ данных -> группа калибровки)
AL_YS_BASIS = ("σ0,2(T) - таблица fea_mass/materials3d.AL (2618-T61 по памяти справочника; не проверено, оценка; литой сплав "
               "слабее)")


# =========================================================================== калибровка по 3D
_CALIB_CACHE = {}


def load_calib(path=None):
    """l1_calib_3d.json -> dict(C_te, k_hub, ...) или None (файла нет, нет чисел). Чтение - один раз на версию файла (оптимизатор
    уровня 1 зовёт strength тысячи раз); возвращается копия верхнего уровня"""
    p = path or CALIB_FILE
    if not os.path.isfile(p):
        return None
    st = os.stat(p)
    key = (os.path.abspath(p), st.st_mtime_ns, st.st_size)
    if key not in _CALIB_CACHE:
        d = json.load(open(p, encoding="utf-8"))
        ok = isinstance(d.get("C_te"), (int, float)) and isinstance(d.get("k_hub"), (int, float))
        _CALIB_CACHE[key] = d if ok else None
    d = _CALIB_CACHE[key]
    return dict(d) if d is not None else None


def hub_basis_ok(calib):
    """калибровка k_hub - в базе правила yield_cN: отношение запасов (HUB_BASIS) и σ0,2 при той же температуре (HUB_YS_T)"""
    return bool(calib) and calib.get("k_hub_basis") == HUB_BASIS and calib.get("k_hub_ys_T") == HUB_YS_T


def calib_brief(calib):
    if not calib:
        return dict(on=False, note=NO_CALIB)
    return dict(on=True, C_te=calib["C_te"], k_hub=calib["k_hub"], k_hub_basis=calib.get("k_hub_basis"),
                k_hub_ys_T=calib.get("k_hub_ys_T"), hub_rule_on=hub_basis_ok(calib), n_wheels=calib.get("n_wheels"),
                status=calib.get("status"),
                file=os.path.relpath(CALIB_FILE, os.path.dirname(os.path.dirname(os.path.dirname(HERE)))))


# =========================================================================== сужение и корень пера
def tapers():
    """τ ступеней frame3 (площадь на периферии / в корне): parts.turb1..3.geometry.taper (frame3_fea.py:72 turb_taper)"""
    f3 = ST._data()["f3"]["parts"]
    return tuple(float(f3[f"turb{k}"]["geometry"]["taper"]) for k in (1, 2, 3))


def taper_at(k, n):
    """τ ступени k (0..n−1) в турбине из n ступеней: как frame3 при n = 3, иначе кусочно-линейно по k/(n−1); n = 1 - τ первой"""
    t = tapers()
    if n <= 1:
        return t[0]
    x = min(1.0, max(0.0, k / (n - 1)))
    for i in range(len(TAPER_POS) - 1):
        a, b = TAPER_POS[i], TAPER_POS[i + 1]
        if a <= x <= b:
            return t[i] + (t[i + 1] - t[i]) * (x - a) / (b - a)
    return t[-1]


def blade_root_sigma(rho, AN2, Dm, H2, H3, tau):
    """σ корня пера, МПа: frame3_fea.blade_root_stress при h = (H2 + H3)/2, r_h = Dm/2 − h/2; ω² - из AN² = π·Dm·H3·n²"""
    n2 = AN2 / (math.pi * Dm * H3)
    om2 = n2 * (math.pi / 30.0) ** 2
    h = 0.5 * (H2 + H3)
    r_h = 0.5 * Dm - 0.5 * h
    return rho * om2 * (r_h * h * (1 + tau) / 2 + h * h * (0.5 - (1 - tau) / 3)) / 1e6


def pt_blade_alloy(m_tw, mat_tw):
    """сплав и плотность лопаток СТ - как parts3d.axial_parts (role pt): печать -> mat_tw, иначе K418 (керамика -> литьё)"""
    m = m_tw if m_tw != "керамика" else "литьё"
    alloy = mat_tw if m == "печать" else "K418"
    rho = MK.MAT.get(alloy, {}).get("rho")
    return alloy, float(rho if rho is not None else WHEEL_RHO_FALLBACK)


def axial_stages(stages, rho, alloy, n_cool=0):
    """по каждой ступени: τ, σ корня (frame3 с явным сужением), металл (T_rel_in − DT_COOL у первых n_cool), σ_доп за RUPTURE_H,
    σв со сдвигом сплава, ресурс, отношения к пределам"""
    dT, basis = ST.creep_material(alloy)
    n = len(stages)
    per = []
    for k, sk in enumerate(stages):
        tau = taper_at(k, n)
        sg = blade_root_sigma(rho, float(sk["AN2"]), float(sk["Dm"]), float(sk["H2"]), float(sk["H3"]), tau)
        Tk = float(sk["T_rel_in"]) - 273.15 - (ST.DT_COOL if k < n_cool else 0.0)
        sa, sa_ex = ST.sigma_allow(Tk, dT_cap=dT)
        ut, _ = ST._uts("in713c", Tk - dT)
        lf, ex_ = ST.rupture_hours(sg, Tk, dT)
        per.append(dict(stage=k + 1, cooled=k < n_cool, tau=tau, T_blade_C=Tk, AN2=float(sk["AN2"]), sigma_root_MPa=sg,
                        sigma_root_KT_MPa=ST.blade_root(rho, float(sk["AN2"])), sigma_allow_MPa=sa, uts_MPa=ut,
                        creep_ratio=sg / sa, overspeed_ratio=sg * ST.OVERSPEED ** 2 / ut,
                        life_h=lf if lf is not None else 0.0, life_extrapolated=bool(ex_ or sa_ex)))
    return per, dict(alloy=alloy, rho=rho, dT_cap=dT, creep_basis=basis)


def worst(per):
    """(худшая по длительной прочности, худшая по разгону 120 %)"""
    return max(per, key=lambda q: q["creep_ratio"]), max(per, key=lambda q: q["overspeed_ratio"])


def axial_rules(per, mat, role, n_cool=0, rule=None):
    """правила blade_t/creep_bl (role turb) или blade_pt/creep_pt (role pt); rule - конструктор правила (funnel_l1._rule)"""
    rule = rule or _rule
    wc, wb = worst(per)
    sfx = "t" if role == "turb" else "pt"
    who = "турбины" if role == "turb" else "СТ"
    R = [rule(f"blade_{sfx}", wb["sigma_root_MPa"] * ST.OVERSPEED ** 2 <= wb["uts_MPa"], wb["sigma_root_MPa"] * ST.OVERSPEED ** 2,
              wb["uts_MPa"], f"корень лопатки {who} при 120 % против σв, худшая по разгону ступень {wb['stage']} из {len(per)} "
                             f"(σ - frame3 с сужением τ {wb['tau']:.2f}, (H2+H3)/2; {mat['alloy']} ρ {mat['rho']:.0f}; v3.5)"),
         rule(f"creep_{'bl' if role == 'turb' else 'pt'}", wc["sigma_root_MPa"] <= wc["sigma_allow_MPa"], wc["sigma_root_MPa"],
              wc["sigma_allow_MPa"], f"корень лопатки {who} против длительной прочности за {ST.RUPTURE_H:.0f} ч, МПа, худшая по "
                                     f"ползучести ступень {wc['stage']} из {len(per)}" +
                                     (f" (охлаждаемых {n_cool})" if role == "turb" else "") + f"; {mat['creep_basis']}; v3.5")]
    return R, wc, wb


# =========================================================================== колёса компрессора
def wheel_alloy(mat, mat_tw):
    """сплав, плотность и ключ данных колеса компрессора - как 3D: parts3d.comp_parts (alloy = mat_tw у «Ni») и
    materials3d.for_part (плотность make_model.MAT, свойства Ti64 - materials.json, никелевые - таблицы IN-713C, Al - таблица
    materials3d.AL)"""
    if mat in ("Ti64", "ti64"):
        return "Ti64", float(ST._data()["mats"]["ti64"]["density"]), "ti64"
    if mat in ("Al", "al"):
        return "Al", float(MK.MAT["Al"]["rho"]), "al"
    alloy = mat_tw if mat == "Ni" else mat
    m = MK.MAT.get(alloy) or {}
    if m.get("ceramic") or alloy in ("Si3N4", "CMC") or m.get("rho") is None:
        return alloy, WHEEL_RHO_FALLBACK, "in713c"
    return alloy, float(m["rho"]), "in713c"


def ys_wheel(key, T_C):
    """σ0,2(T), МПа, и основание: Ti64 - таблица materials.json; никелевые - σ0,2(20)·σв(T)/σв(20) IN-713C (как materials3d,
    оценка); Al - таблица AL_YS (= materials3d.AL, не проверено, оценка; за краем таблицы - крайнее значение, как 3D); иначе None"""
    if key == "ti64":
        return ST._ys("ti64", T_C)[0], "таблица materials.json[ti64]"
    if key == "in713c":
        m = ST._data()["mats"]["in713c"]
        ys20, uts20 = float(m["ys_MPa"][0][1]), float(m["uts_MPa"][0][1])
        return ys20 * ST._uts("in713c", T_C)[0] / uts20, "σ0,2(20 °C)·σв(T)/σв(20 °C) по таблицам IN-713C (оценка, как materials3d)"
    if key == "al":
        ys, _ = ST._interp(AL_YS, T_C)
        hot = T_C > AL_YS[-1][0]
        return ys, AL_YS_BASIS + (f"; {T_C:.0f} °C выше края таблицы {AL_YS[-1][0]:.0f} °C - крайнее значение" if hot else "")
    return None, "нет σ0,2 сплава"


def hub_yield_L1(mat, mat_tw, U2, T1_C, T2_C, solid):
    """запас по текучести ступицы уровня 1 - ОДНА функция для правила yield_cN (wheel_rules) и калибровки k_hub (calib_l1_from_3d):
    сплав и плотность как 3D (wheel_alloy), σ_L1 - strength_l1.wheel (запас разрушения - при T_ср, как прежде), σ0,2 - при T1,
    температуре входа колеса (HUB_YS_T, решение D3: там пик 3D ступицы); yr_L1 = σ_L1/σ0,2(T1) или None (нет σ0,2 сплава).
    Возврат: dict(w - запись strength_l1.wheel, alloy, rho, key, group, T_mean_C, T_hub_C, sigma_L1_MPa, ys_hub_MPa, ys_basis,
    yr_L1)"""
    alloy, rho, key = wheel_alloy(mat, mat_tw)
    Tm = 0.5 * (T1_C + T2_C)
    w = ST.wheel("comp", mat if mat != "Ni" else alloy, rho, U2, Tm, solid=solid)
    ys_h, ysb = ys_wheel(key, T1_C)
    return dict(w=w, alloy=alloy, rho=rho, key=key, group=GROUPS.get(key), T_mean_C=Tm, T_hub_C=T1_C, sigma_L1_MPa=w["vm_MPa"],
                ys_hub_MPa=ys_h, ys_basis=ysb, yr_L1=w["vm_MPa"] / ys_h if ys_h else None)


def sigma_te(C_te, rho, U2, b2, D2, beta2b_deg):
    """изгиб у корня выходной кромки, МПа: C_te·ρU2²·(b2/D2)²·sin β2л (β2л - загнутость назад от радиального)"""
    return C_te * rho * U2 ** 2 * (b2 / D2) ** 2 * math.sin(math.radians(abs(beta2b_deg))) / 1e6


def wheel_rules(k, mat, mat_tw, U2, D2, b2, beta2b_deg, T1_C, T2_C, solid, calib, rule=None, t_ti_max=None):
    """колесо компрессора ступени k (0..): запись и правила burst_c, T_ti (Ti64), yield_c (текучесть ступицы), te_c (корень
    выходной кромки). Пределы и коэффициенты - оценка"""
    rule = rule or _rule
    hy = hub_yield_L1(mat, mat_tw, U2, T1_C, T2_C, solid)
    w, alloy, rho, key = hy["w"], hy["alloy"], hy["rho"], hy["key"]
    w.update(stage=k + 1, mat=mat, alloy=alloy, T_out_C=T2_C, T_in_C=T1_C, rho_basis=(
        "make_model.MAT, как parts3d/materials3d (3D)" if key != "ti64" else "materials.json[ti64]"), v35=True)
    R = []
    if w.get("burst_margin_120") is not None:
        R.append(rule(f"burst_c{k + 1}", w["burst_margin_120"] >= 1.0, w["burst_margin_120"], 1.0,
                      f"запас по разрушающей частоте колеса компрессора при 120 % (подобие disk.py, k = 1; {alloy} ρ {rho:.0f})"))
    if mat == "Ti64" and t_ti_max is not None:
        R.append(rule(f"T_ti{k + 1}", T2_C <= t_ti_max, T2_C, t_ti_max, "Ti-6Al-4V за колесом: предел данных materials.json"))
    ys_h, ysb = hy["ys_hub_MPa"], hy["ys_basis"]
    ys_2, _ = ys_wheel(key, T2_C)
    w.update(ys_hub_MPa=ys_h, T_hub_C=T1_C, ys_T2_MPa=ys_2, ys_basis=ysb, group=hy["group"])
    if ys_h is not None:
        w["yield_ratio"] = hy["yr_L1"]
    if not calib:
        w["calib"] = NO_CALIB
        return w, R
    basis, ys_T = calib.get("k_hub_basis"), calib.get("k_hub_ys_T")
    w["calib"] = dict(C_te=calib["C_te"], k_hub=calib["k_hub"], k_hub_basis=basis, k_hub_ys_T=ys_T, status=calib.get("status"))
    if ys_h is None:
        w["rules_note"] = f"{alloy}: {ysb} - правила текучести ступицы и корня выходной кромки не применяются"
        return w, R
    kh, C = float(calib["k_hub"]), float(calib["C_te"])
    s_te = sigma_te(C, rho, U2, b2, D2, beta2b_deg)
    w.update(sigma_te_MPa=s_te, te_ratio=s_te / ys_2)
    if hub_basis_ok(calib):
        w["hub_ratio_3d"] = w["yield_ratio"] * kh                # предсказание yr_3D = σ_3D/σ0,2(T у пика)
        R.append(rule(f"yield_c{k + 1}", w["yield_ratio"] <= 1.0 / kh, w["yield_ratio"], 1.0 / kh,
                      f"текучесть ступицы колеса компрессора: yr_L1 = σ_L1/σ0,2(T1) <= 1/k_hub, k_hub {kh:.4f} - отношение "
                      f"запасов yr_3D/yr_L1 при σ0,2(T1) (l1_calib_3d.json, {calib.get('status', '')}); {ysb}"))
    else:
        w["rules_note"] = (f"k_hub в базе {basis!r} при σ0,2({ys_T}), а правило текучести ступицы сравнивает запасы (база "
                           f"{HUB_BASIS!r}) при σ0,2({HUB_YS_T}) - правило выключено до калибровки в этой базе (calib_l1_from_3d.py)")
    R.append(rule(f"te_c{k + 1}", s_te <= ys_2, s_te, ys_2,
                  f"изгиб корня выходной кромки: C_te·ρU2²·(b2/D2)²·sin β2л <= σ0,2(T2), МПа; C_te {C:.1f} (l1_calib_3d.json, "
                  f"{calib.get('status', '')}); b2/D2 {b2 / D2:.4f}, β2л {abs(beta2b_deg):.1f}°"))
    return w, R


def _rule(code, ok, val=None, lim=None, text=""):
    """правило в формате funnel_space._rule (без импорта funnel_space - модуль нужен и пересчёту записей)"""
    def _f(x):
        return float(f"{x:.6g}") if isinstance(x, float) else x
    return dict(code=code, ok=bool(ok), val=_f(val), lim=_f(lim), text=text)


def facts(calib=None):
    t = tapers()
    return dict(version="L1 v3.5", taper_frame3=t, taper_pos=TAPER_POS, taper_basis="frame3_fea.py:72 turb_taper; "
                "frame3_fea_results.json parts.turbK.geometry.taper", root_formula="frame3_fea.blade_root_stress (:209-212), "
                "h = (H2 + H3)/2, r_h = Dm/2 − h/2, ω из AN²", calib=calib_brief(calib if calib is not None else load_calib()))
