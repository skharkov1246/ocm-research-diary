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
    Правило текучести ступицы (жёсткое, решение D2 07.12.2026): yr_L1 = σ_L1/σ0,2(T1) <= 1/k_hub, σ_L1 = σ_мех + c_th·σ_th
    (hub_sigma_L1; тепловой член - с 10.12.2026, проверка круга 3). σ_мех - Мизес примера disk_results.json в масштабе ρU², как
    strength_l1.wheel; пример - Ti64 с полем 50->275 °C, его тепловая часть масштабируется по ρU², сплав колеса в ней не виден.
    σ_th - тепловое окружное напряжение у расточки по сплаву колеса (sigma_th): тонкий диск с полем 3D (T1 у оси, квадратично до T2
    на r2, как parts3d.py:149) - σθ у отверстия E·Δε/2, у сплошного центра E·Δε/4 (тот же множитель отверстия, что у σ_мех: пример
    цельного колеса - сплошной диск, калибровка цельного колеса - после поправки Ламе); Δε = α(T2)·(T2 − 20) − α(T1)·(T1 − 20),
    α - средний КТР от 20 °C, как *EXPANSION, ZERO=20 у 3D (ccx3d.py:54), E - при T_ср; таблицы E и КТР - те же, что у 3D
    (materials.json ti64 и in713c, AL_E_GPA и AL_ALPHA_1E6 = materials3d.AL). T1 - температура входа колеса.
    Правило и калибровка - в ОДНОЙ базе: отношение запасов (HUB_BASIS = "yr"), σ0,2 при одной температуре (HUB_YS_T = "T1"), одна
    модель σ_L1 (HUB_MODEL): k_hub = наибольшее k_yr = yr_3D/yr_L1 по колёсам 3D без исключающих пометок
    (calib_l1_from_3d.ARTIFACTS), где yr_3D = σ_3D/σ0,2(T у пика) (post3d yield_ratio_avg на сетке base, у цельных колёс - с
    поправкой Ламе на ложное отверстие), а yr_L1 считает hub_yield_L1 - та же функция, что у правила; c_th подбирается той же
    калибровкой (наименьший разброс ln k_yr внутри класса колеса по разным колёсам оценки). Тогда yr_L1·k_hub - предсказание yr_3D,
    и на колесе оценки правило даёт ровно yr_3D <= 1. Это наибольшее по колёсам оценки на сетке base - как вердикт 3D L3 (post3d),
    а не верхняя оценка против сошедшегося по сетке 3D (l1_calib_3d.json mesh_basis).
    Почему тепловой член (проверка 10.12): доля σ_th в σ_мех у Al-колёс около 0,35 (E·α около 1,58 МПа/К), у Ti64 0,13-0,15, у
    цельных никелевых 0,16-0,19. Без него k_yr Al-колеса на 14-19 % выше k_yr Ti64 того же класса при той же T пика, и общий k_hub,
    заданный Ti64 и никелем, переносился бы на Al-колёса мягче 3D. С тепловым членом разброс k_yr внутри класса - несколько процентов
    (l1_calib_3d.json thermal.by_class_alloy). Влияние сплава данными отделяется ТОЛЬКО в двустороннем классе (Al и Ti64 - оба на
    стяжке, без поправки Ламе) и стоит там на одной геометрии Al-колеса (r01_j131/comp1 двух отборов). В одностороннем классе сплав
    смешан с соединением ротора: все никелевые колёса оценки цельные (g = 1/4, поправка Ламе), все Ti64 - на стяжке (g = 1/2) -
    сдвиг сплава там не отделяется от g и от поправки Ламе (проверка 10.12, круг 3; thermal.by_class_alloy.*.confounded, разбор -
    thermal.lame_sensitivity). Одностороннего Al-колеса с пиком у расточки в 3D нет: для него k_hub переносится по тепловому члену
    (оценка; в записи колеса - пометка k_hub_transfer с полосой переноса по показателю Ламе, как у любого сочетания класса и сплава
    без колёс оценки).
    Почему T1, а не T_ср (решение D3 09.12.2026, принято как рекомендованное): пик 3D ступицы у расточки у всех колёс 3D v3.3 и
    v3.4 (кроме пиков на ободе, их калибровка исключает) лежит при T входа (расхождение до 0,4 °C). Это следствие допущения 3D, а не
    расчёт: поле температур 3D задано - T входа у оси, квадратично по радиусу до T выхода на r2 (parts3d.py:19, :149, как disk.py),
    так что у расточки T = T1 по построению; теплообмен полости за диском не считался (не проверено). Если расточка горячее,
    σ0,2(T1) завышает запас против σ0,2(T_ср) в σ0,2(T1)/σ0,2(T_ср) раз - по колёсам записей top50 и L3 v3.3/v3.4: Ti64 до 1,175
    (горячая 2-я ступень, T1 152 °C, T2 351 °C), Al 1,058 (1-я ступень, T1 15 °C), никель около 1,02;
    проверка T расточки - L2 тепловой или SU2/CHT (не сделана). При σ0,2(T_ср) k_yr нёс бы температурный множитель σ0,2 сплава (у
    Ti64 0,86-0,88, у никеля около 0,98); при σ0,2(T1) k_yr = σ_3D/σ_L1 - отношение напряжений (l1_calib_3d.json
    by_group.*.k_L1_over_k_yr).
    Класс колеса (проверка 09.12): двустороннее колесо 1-й ступени (вход «двух», общий диск, t_back вдвое тоньше -
    geom3d.py:419-423) и одностороннее различаются по k_yr и после теплового члена (l1_calib_3d.json by_class). Общий k_hub
    задан односторонними колёсами и к двусторонним строже 3D (k_hub_by_class.double.over_common); k_hub по классу (HUB_K_MODE =
    "by_class") - справочно (recheck_l1_rules.py, набор v35_class), не принято. Класс колеса -
    wheel_rules(double_sided=...) (funnel_l1: cc_stage dbl).
    Вердикт 3D L3 (post3d.verdict) судит цельные колёса по сырому yr - с ложным отверстием, без поправки Ламе: цельное колесо на
    пределе правила с общим k_hub (yr_L1·k_hub = 1) в 3D даст yr = множитель Ламе, 1,058-1,089 > 1 - отказ L3 (l1_calib_3d.json
    l3_gate). Решение l3_gate (10.12.2026, вариант c, принято как рекомендованное): у цельных колёс правило в базе вердикта L3 -
    k_hub_l3raw по сырому yr (HUB_K_MODE = "l3raw_solid"), у колёс на стяжке - общий k_hub. Это единственный вариант, при котором
    непроверенная оценка Ламе (тонкий диск) не несёт правило цельных колёс на L1, и он судит цельные колёса так же, как вердикт 3D
    L3. Варианты a (общий k_hub + вердикт L3 с поправкой Ламе, reverdict_l3_solid.py) и b (общий k_hub + 3D цельного колеса без
    ложного отверстия) - в l3_gate.options; если 3D без ложного отверстия подтвердит поправку Ламе, правило цельных колёс
    смягчается до общего k_hub (вариант a). Согласованность решения и HUB_K_MODE проверяет make_jobs_l1.v35_ready
    (calib_l1_from_3d.l3_gate_problems).
    Калибровка в другой базе, при другой температуре или по другой модели σ_L1 (k_hub_basis не "yr", k_hub_ys_T не "T1",
    k_hub_model не HUB_MODEL или нет c_th) правило текучести ступицы выключает с пометкой в записи.
    Правило изгиба корня выходной кромки: σ_te = C_te·ρU2²·(b2/D2)²·sin β2л <= σ0,2(T2) (пик 3D у корня кромки - при T выхода).
    Пик лопатки в середине пера это правило не описывает: на колёсах 3D с таким пиком yr лопатки выше предсказания te_c (отношение -
    l1_calib_3d.json blade_mid_check), и te_c, пройденное на L1, от этого вида отказа не защищает. Своего правила нет - в записи
    колеса оценка blade_mid_est (te_ratio, умноженное на это отношение) с пометкой «не проверено», а при оценке выше 1 - мягкий флаг
    blade_mid_cN (soft: в отказ не идёт, в отбор уровня 1 попадает столбцом soft; merge_l1 перечисляет такие варианты отбора для
    ранней проверки L2/3D).
    k_hub, c_th и C_te НЕ зашиты: l1_calib_3d.json (calib_l1_from_3d.py по итогам 3D); файла нет - эти два правила выключены, в
    записи колеса пометка «калибровки 3D нет».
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
import hashlib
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
HUB_MODEL = "mech+th"             # σ_L1 = σ_мех(ρU²) + c_th·σ_th - тепловой член по сплаву (проверка 10.12); поле k_hub_model
# k_hub правила: "common" - общий по всем колёсам (l1_calib_3d.json k_hub; до 10.12.2026 - у всех колёс); "by_class" - по классу колеса (k_hub_by_class:
# двустороннее 1-й ступени / одностороннее; справочно - набор v35_class пересчёта; во сколько раз общий строже 3D у двусторонних -
# k_hub_by_class.double.over_common); "l3raw_solid" - у цельных колёс k_hub в базе вердикта 3D L3 (сырой yr с ложным отверстием,
# l3_gate.k_hub_l3raw), у остальных - общий. Действует "l3raw_solid": решение l3_gate, вариант c (10.12.2026, принято как
# рекомендованное; calib_l1_from_3d.L3_GATE_DECISION) - согласованность проверяет calib_l1_from_3d.l3_gate_problems
HUB_K_MODE = "l3raw_solid"
HUB_K_MODES = ("common", "by_class", "l3raw_solid")
# поля l1_calib_3d.json, которые читают правила v3.5 (отпечаток калибровки в funnel_l1.code_sha - только они: дата и sha256 кода в
# файле калибровки отпечаток уровня 1 не меняют)
CALIB_RULE_FIELDS = ("C_te", "k_hub", "k_hub_basis", "k_hub_ys_T", "k_hub_model", "c_th", "thermal", "k_hub_by_class", "l3_gate",
                     "blade_mid_check", "artifacts", "corrections")
# σ0,2(T), E(T) и средний КТР от 20 °C алюминиевого колеса (°C -> МПа, ГПа, 1e-6/К): те же числа, что fea_mass/materials3d.AL
# (ys_MPa, E_GPa, alpha_mean_1e6 - 3D; test_l1_v35 сверяет) - НЕ ПРОВЕРЕНО, оценка
AL_YS = ((20.0, 340.0), (150.0, 310.0), (200.0, 250.0))
AL_E_GPA = ((20.0, 72.0), (200.0, 66.0))
AL_ALPHA_1E6 = ((20.0, 21.5), (200.0, 23.0))
ALPHA_T_REF = 20.0                # КТР - средний от 20 °C: как *EXPANSION, ZERO=20 у 3D (ccx3d.py:54, materials3d.Material.T_ref)
TH_GEOM = {False: 0.5, True: 0.25}    # σθ теплового поля тонкого диска, доля E·Δε: у отверстия (сборный) / у сплошного центра (цельный)
GROUPS = {"ti64": "Ti64", "in713c": "Ni", "al": "Al"}    # группа сплава колеса (ключ данных -> группа калибровки)
BLADE_MID_SOFT = "blade_mid_c"     # мягкий флаг: оценка пика лопатки в середине пера выше 1 (blade_mid_est; не отказ)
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


def calib_fingerprint(calib):
    """отпечаток содержания калибровки, которое читают правила (CALIB_RULE_FIELDS), sha256[:16]; None - калибровки нет"""
    if not calib:
        return None
    d = {k: calib.get(k) for k in CALIB_RULE_FIELDS}
    return hashlib.sha256(json.dumps(d, sort_keys=True, ensure_ascii=False).encode()).hexdigest()[:16]


def wheel_class(double_sided):
    """класс колеса для k_hub: "double" - двустороннее (вход «двух», 1-я ступень: общий диск, t_back вдвое тоньше - geom3d),
    "single" - одностороннее; None - класс не задан"""
    if double_sided is None:
        return None
    return "double" if double_sided else "single"


# основание k цельного колеса при "l3raw_solid" (l3_gate.k_hub_l3raw): по нему же пометка k_hub_transfer называет базу k (круг 5)
KH_L3RAW_BASIS = "в базе вердикта 3D L3 (цельное колесо, сырой yr)"


def hub_k(calib, double_sided=None, k_mode=None, solid=None):
    """k_hub правила колеса и его основание: k_mode (по умолчанию HUB_K_MODE) "common" - общий k_hub калибровки; "by_class" - k_hub
    класса колеса (k_hub_by_class[класс].k_hub), если класс задан и в калибровке есть, иначе общий (с пометкой); "l3raw_solid" - у
    цельного колеса (solid) k_hub в базе вердикта 3D L3 (l3_gate.k_hub_l3raw), если он есть, у остальных - общий"""
    mode = k_mode or HUB_K_MODE
    if mode not in HUB_K_MODES:
        raise ValueError(f"k_mode {mode!r}: допустимо {HUB_K_MODES}")
    kh = float(calib["k_hub"])
    if mode == "common":
        return kh, "общий"
    if mode == "l3raw_solid":
        kr = (calib.get("l3_gate") or {}).get("k_hub_l3raw")
        if not solid:
            return kh, "общий (колесо не цельное)" if solid is not None else "общий (цельность колеса не задана)"
        if kr is None:
            return kh, "общий (k_hub_l3raw в калибровке нет)"
        return float(kr), KH_L3RAW_BASIS
    cls = wheel_class(double_sided)
    kc = ((calib.get("k_hub_by_class") or {}).get(cls) or {}).get("k_hub") if cls else None
    if kc is None:
        return kh, f"общий (класса {cls!r} в калибровке нет)" if cls else "общий (класс колеса не задан)"
    return float(kc), f"класса {cls}"


def hub_basis_ok(calib):
    """калибровка k_hub - в базе правила yield_cN: отношение запасов (HUB_BASIS), σ0,2 при той же температуре (HUB_YS_T) и та же
    модель σ_L1 (HUB_MODEL, число c_th)"""
    return (bool(calib) and calib.get("k_hub_basis") == HUB_BASIS and calib.get("k_hub_ys_T") == HUB_YS_T
            and calib.get("k_hub_model") == HUB_MODEL and isinstance(calib.get("c_th"), (int, float)))


def calib_c_th(calib):
    """c_th калибровки, если правило текучести ступицы её принимает (hub_basis_ok), иначе 0 (запись - по σ_мех)"""
    return float(calib["c_th"]) if hub_basis_ok(calib) else 0.0


def calib_brief(calib):
    if not calib:
        return dict(on=False, note=NO_CALIB)
    return dict(on=True, C_te=calib["C_te"], k_hub=calib["k_hub"], k_hub_basis=calib.get("k_hub_basis"),
                k_hub_ys_T=calib.get("k_hub_ys_T"), k_hub_model=calib.get("k_hub_model"), c_th=calib.get("c_th"),
                hub_rule_on=hub_basis_ok(calib), k_hub_mode=HUB_K_MODE,
                k_hub_by_class={c: v.get("k_hub") for c, v in (calib.get("k_hub_by_class") or {}).items()} or None,
                l3_gate_decided=bool((calib.get("l3_gate") or {}).get("decided")),
                l3_gate_decision=(calib.get("l3_gate") or {}).get("decision_code"),
                n_wheels=calib.get("n_wheels"), status=calib.get("status"), fingerprint=calib_fingerprint(calib),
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


# v3.6 (10.12.2026, предложение 11 ревью): у ступени 2 турбины и СТ 3D L3 v3.3 / v3.4 показал σ/σ0,2 > 1 при 100 % у всех 11 + 11
# различных колёс (turb2 1,21-2,00, pt2 2,06-3,13; пять концепций посчитаны в обоих прогонах той же деталью - взяты один раз),
# а v3.5 их пропускал (правила были только по разгону и ползучести). Предсказание yr_3D - K_роль · σ_L1/σ0,2(T): σ_L1 -
# blade_root_sigma (τ ступени), σ0,2 - ys_wheel("in713c", T металла ступени), K - наибольшее yr_3D/(σ_L1/σ0,2) по 11 колёсам роли
# (calib_l1_v36_blade2.py -> l1_v36_blade2_calib.json; оценка сверху: калибровочная выборка - только отказы). Ступень 1 - без
# этого правила: тот же K у ступени 1 ложно отказал бы 7 из 11 turb1 и 8 из 11 pt1. При 3+ ступенях K ступени 2 переносится на
# ступени 3+ (у 3D-вариантов ступеней по 2; оценка). Сплав: σ0,2 - IN-713C для всех никелевых, K - по колёсам из CM247LC и K418;
# у ступеней 2 из SC, Haynes 282, IN718 правило вне калибровки (допустимо, пока это мягкий флаг; до отказа - калибровать).
# Отказ или мягкий флаг - funnel_l1.BLADE2_HARD.
BLADE2_K = dict(turb=3.504, pt=4.2921)
BLADE2_CALIB = "l1_v36_blade2_calib.json"


def blade2_rules(per, role, rule=None):
    """v3.6: текучесть корня пера ступеней 2+ (role turb -> yield_bl2, pt -> yield_pt2); per - axial_stages. Возврат (правила,
    худшая ступень или None). Пишет в записи ступеней ys_MPa, yield_L1 = σ/σ0,2 и yield_pred = K·σ/σ0,2"""
    rule = rule or _rule
    rest = per[1:]
    if not rest:
        return [], None
    K = BLADE2_K[role]
    for q in rest:
        ys, _ = ys_wheel("in713c", q["T_blade_C"])
        q.update(ys_MPa=ys, yield_L1=q["sigma_root_MPa"] / ys, yield_pred=K * q["sigma_root_MPa"] / ys)
    w = max(rest, key=lambda q: q["yield_pred"])
    who = "турбины" if role == "turb" else "СТ"
    return [rule("yield_bl2" if role == "turb" else "yield_pt2", w["yield_pred"] <= 1.0, w["yield_pred"], 1.0,
                 f"текучесть корня пера {who} ступени {w['stage']} из {len(per)} при 100 %: {K:g}·σ/σ0,2 (σ - frame3 с сужением τ "
                 f"{w['tau']:.2f}, σ0,2 - IN-713C при {w['T_blade_C']:.0f} °C; K - калибровка 3D v3.3/v3.4, оценка сверху; v3.6)")], w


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


def thermal_props(key, T_C):
    """E (МПа) и средний КТР от ALPHA_T_REF (1/К) сплава колеса при T - таблицы, как у 3D: Ti64 и никелевые - materials.json
    (ti64, in713c; у никелевых сплавов - таблицы IN-713C, как materials3d), Al - AL_E_GPA и AL_ALPHA_1E6 (= materials3d.AL, не
    проверено); за краем таблицы - крайнее значение, как 3D. Нет данных - (None, None)"""
    if key in ("ti64", "in713c"):
        m = ST._data()["mats"][key]
        e_tab, a_tab = m["E_GPa"], m["alpha_mean_1e6"]
    elif key == "al":
        e_tab, a_tab = AL_E_GPA, AL_ALPHA_1E6
    else:
        return None, None
    return ST._interp(e_tab, T_C)[0] * 1e3, ST._interp(a_tab, T_C)[0] * 1e-6


def sigma_th(key, T1_C, T2_C, solid):
    """тепловое окружное напряжение у расточки, МПа - оценка тонкого диска с полем 3D (T1 у оси, квадратично до T2 на r2): у
    отверстия σθ = E·Δε/2, у сплошного центра (цельное колесо) E·Δε/4 (TH_GEOM); Δε = α(T2)·(T2 − 20) − α(T1)·(T1 − 20) (средний
    КТР от 20 °C, как 3D), E - при T_ср. Сжатие у расточки (Δε < 0) в запас не берётся - 0. Нет данных сплава - None.
    Возврат: dict(sigma_th_MPa, d_eps, E_MPa, alpha_T1, alpha_T2, geom, basis)"""
    a1, a2 = thermal_props(key, T1_C)[1], thermal_props(key, T2_C)[1]
    E, _ = thermal_props(key, 0.5 * (T1_C + T2_C))
    if E is None:
        return dict(sigma_th_MPa=None, basis="нет E и КТР сплава")
    de = a2 * (T2_C - ALPHA_T_REF) - a1 * (T1_C - ALPHA_T_REF)
    g = TH_GEOM[bool(solid)]
    return dict(sigma_th_MPa=E * max(de, 0.0) * g, d_eps=de, E_MPa=E, alpha_T1=a1, alpha_T2=a2, geom=g,
                basis=(f"тонкий диск, поле T1 у оси -> T2 на r2 по квадрату радиуса (как 3D): σθ = {g:g}·E(T_ср)·Δε "
                       f"({'сплошной центр' if solid else 'у отверстия'}), Δε = α(T2)(T2 − 20) − α(T1)(T1 − 20); оценка"))


def hub_sigma_L1(sigma_mech, sigma_th_MPa, c_th):
    """σ_L1 правила текучести ступицы, МПа: σ_мех + c_th·σ_th - одна формула у правила и у калибровки (подбор c_th)"""
    return float(sigma_mech) + float(c_th) * float(sigma_th_MPa or 0.0)


def hub_yield_L1(mat, mat_tw, U2, T1_C, T2_C, solid, c_th=0.0):
    """запас по текучести ступицы уровня 1 - ОДНА функция для правила yield_cN (wheel_rules) и калибровки k_hub (calib_l1_from_3d):
    сплав и плотность как 3D (wheel_alloy); σ_мех - strength_l1.wheel (запас разрушения - при T_ср, как прежде); σ_th - тепловое
    напряжение у расточки по сплаву (sigma_th); σ_L1 = σ_мех + c_th·σ_th (hub_sigma_L1); σ0,2 - при T1, температуре входа колеса
    (HUB_YS_T, решение D3: там пик 3D ступицы); yr_L1 = σ_L1/σ0,2(T1) или None (нет σ0,2 сплава).
    Возврат: dict(w - запись strength_l1.wheel, alloy, rho, key, group, T_mean_C, T_hub_C, sigma_mech_MPa, sigma_th_MPa, th, c_th,
    sigma_L1_MPa, ys_hub_MPa, ys_basis, yr_L1)"""
    alloy, rho, key = wheel_alloy(mat, mat_tw)
    Tm = 0.5 * (T1_C + T2_C)
    w = ST.wheel("comp", mat if mat != "Ni" else alloy, rho, U2, Tm, solid=solid)
    ys_h, ysb = ys_wheel(key, T1_C)
    th = sigma_th(key, T1_C, T2_C, solid)
    s_th = th["sigma_th_MPa"]
    s_l1 = hub_sigma_L1(w["vm_MPa"], s_th, c_th)
    return dict(w=w, alloy=alloy, rho=rho, key=key, group=GROUPS.get(key), T_mean_C=Tm, T_hub_C=T1_C, sigma_mech_MPa=w["vm_MPa"],
                sigma_th_MPa=s_th, th=th, c_th=float(c_th), sigma_L1_MPa=s_l1, ys_hub_MPa=ys_h, ys_basis=ysb,
                yr_L1=s_l1 / ys_h if ys_h else None)


def sigma_te(C_te, rho, U2, b2, D2, beta2b_deg):
    """изгиб у корня выходной кромки, МПа: C_te·ρU2²·(b2/D2)²·sin β2л (β2л - загнутость назад от радиального)"""
    return C_te * rho * U2 ** 2 * (b2 / D2) ** 2 * math.sin(math.radians(abs(beta2b_deg))) / 1e6


def wheel_rules(k, mat, mat_tw, U2, D2, b2, beta2b_deg, T1_C, T2_C, solid, calib, rule=None, t_ti_max=None, double_sided=None,
                k_mode=None):
    """колесо компрессора ступени k (0..): запись и правила burst_c, T_ti (Ti64), yield_c (текучесть ступицы), te_c (корень
    выходной кромки). double_sided - двустороннее колесо (класс для k_hub при k_mode "by_class"; None - не задан); k_mode - как
    hub_k (по умолчанию HUB_K_MODE). Пределы и коэффициенты - оценка.
    В записи vm_MPa - σ_мех (strength_l1.wheel), sigma_th_MPa - тепловое напряжение у расточки, sigma_L1_MPa = σ_мех + c_th·σ_th
    (c_th калибровки; без калибровки в базе правила - 0), yield_ratio = sigma_L1_MPa/ys_hub_MPa (σ0,2 при T1, как правило); σ0,2
    при T_ср, которым strength_l1.wheel считает запас разрушения, - поля ys_mean_MPa и ys_mean_in_data (у Ti64; к правилу текучести
    не относятся)"""
    rule = rule or _rule
    c_th = calib_c_th(calib)
    hy = hub_yield_L1(mat, mat_tw, U2, T1_C, T2_C, solid, c_th)
    w, alloy, rho, key = hy["w"], hy["alloy"], hy["rho"], hy["key"]
    for a, b in (("ys_MPa", "ys_mean_MPa"), ("ys_in_data", "ys_mean_in_data")):     # σ0,2(T_ср) strength_l1.wheel - не база правила
        if a in w:
            w[b] = w.pop(a)
    w.update(stage=k + 1, mat=mat, alloy=alloy, T_out_C=T2_C, T_in_C=T1_C, rho_basis=(
        "make_model.MAT, как parts3d/materials3d (3D)" if key != "ti64" else "materials.json[ti64]"), v35=True,
        double_sided=double_sided, wheel_class=wheel_class(double_sided), solid=bool(solid))
    R = []
    if w.get("burst_margin_120") is not None:
        R.append(rule(f"burst_c{k + 1}", w["burst_margin_120"] >= 1.0, w["burst_margin_120"], 1.0,
                      f"запас по разрушающей частоте колеса компрессора при 120 % (подобие disk.py, k = 1; {alloy} ρ {rho:.0f})"))
    if mat == "Ti64" and t_ti_max is not None:
        R.append(rule(f"T_ti{k + 1}", T2_C <= t_ti_max, T2_C, t_ti_max, "Ti-6Al-4V за колесом: предел данных materials.json"))
    ys_h, ysb = hy["ys_hub_MPa"], hy["ys_basis"]
    ys_2, _ = ys_wheel(key, T2_C)
    w.update(ys_hub_MPa=ys_h, T_hub_C=T1_C, ys_T2_MPa=ys_2, ys_basis=ysb, group=hy["group"], sigma_mech_MPa=hy["sigma_mech_MPa"],
             sigma_th_MPa=hy["sigma_th_MPa"], c_th=c_th, sigma_L1_MPa=hy["sigma_L1_MPa"], yield_ratio=hy["yr_L1"])
    if not calib:
        w["calib"] = NO_CALIB
        return w, R
    basis, ys_T = calib.get("k_hub_basis"), calib.get("k_hub_ys_T")
    w["calib"] = dict(C_te=calib["C_te"], k_hub=calib["k_hub"], k_hub_basis=basis, k_hub_ys_T=ys_T,
                      k_hub_model=calib.get("k_hub_model"), c_th=calib.get("c_th"), status=calib.get("status"))
    if ys_h is None:
        w["rules_note"] = f"{alloy}: {ysb} - правила текучести ступицы и корня выходной кромки не применяются"
        return w, R
    kh, kh_basis = hub_k(calib, double_sided, k_mode, solid)
    C = float(calib["C_te"])
    s_te = sigma_te(C, rho, U2, b2, D2, beta2b_deg)
    w.update(sigma_te_MPa=s_te, te_ratio=s_te / ys_2)
    if hub_basis_ok(calib):
        w.update(k_hub_used=kh, k_hub_used_basis=kh_basis)
        w["hub_ratio_3d"] = w["yield_ratio"] * kh                # предсказание yr_3D = σ_3D/σ0,2(T у пика)
        cov = set((calib.get("thermal") or {}).get("covered") or [])
        cg = f"{wheel_class(double_sided)}/{hy['group']}" if double_sided is not None else None
        if cov and cg and cg not in cov:
            band = transfer_band(calib, wheel_class(double_sided), hy["sigma_mech_MPa"], hy["sigma_th_MPa"], kh)
            if kh_basis == KH_L3RAW_BASIS:
                g3 = calib.get("l3_gate") or {}
                head = (f"{cg}: колёс этого класса и сплава в оценке k_hub нет - k = k_hub_l3raw {kh:.4f} (решение l3_gate c): "
                        f"наибольшее сырое k_yr (сетка base, без поправки Ламе) по {len(g3.get('solid_wheels') or [])} цельным колёсам "
                        f"3D (l3_gate.solid_wheels), задаёт {g3.get('k_hub_l3raw_from')} - перенос с этих колёс на {cg}, не по "
                        "тепловому члену (оценка, не проверено 3D)")
            else:
                head = (f"{cg}: колёс этого класса и сплава в оценке k_hub нет - k_hub перенесён по тепловому члену "
                        f"(c_th {c_th:.3f}; оценка, не проверено 3D)")
            w["k_hub_transfer"] = head + (
                f"; полоса переноса {band['lo'] - 1:+.0%}…{band['hi'] - 1:+.0%} (предсказание подбора по одному классу / "
                f"правило при показателе Ламе {band['exp'][0]:g}-{band['exp'][1]:g}, l1_calib_3d.json thermal.lame_sensitivity; "
                "оценка)" if band else "")
            if band:
                w["k_hub_transfer_band"] = [band["lo"], band["hi"]]
        R.append(rule(f"yield_c{k + 1}", w["yield_ratio"] <= 1.0 / kh, w["yield_ratio"], 1.0 / kh,
                      f"текучесть ступицы колеса компрессора: yr_L1 = (σ_мех + c_th·σ_th)/σ0,2(T1) <= 1/k_hub, c_th {c_th:.3f}, "
                      f"σ_th {hy['sigma_th_MPa'] or 0.0:.1f} МПа, k_hub {kh:.4f} ({kh_basis}) - отношение запасов yr_3D/yr_L1 при "
                      f"σ0,2(T1) (l1_calib_3d.json, {calib.get('status', '')}); {ysb}"))
    else:
        w["rules_note"] = (f"k_hub в базе {basis!r} при σ0,2({ys_T}), модель σ_L1 {calib.get('k_hub_model')!r}, а правило текучести "
                           f"ступицы сравнивает запасы (база {HUB_BASIS!r}) при σ0,2({HUB_YS_T}) по модели {HUB_MODEL!r} (c_th "
                           f"калибровки) - правило выключено до калибровки в этой базе (calib_l1_from_3d.py)")
    R.append(rule(f"te_c{k + 1}", s_te <= ys_2, s_te, ys_2,
                  f"изгиб корня выходной кромки: C_te·ρU2²·(b2/D2)²·sin β2л <= σ0,2(T2), МПа; C_te {C:.1f} (l1_calib_3d.json, "
                  f"{calib.get('status', '')}); b2/D2 {b2 / D2:.4f}, β2л {abs(beta2b_deg):.1f}°"))
    bm = (calib.get("blade_mid_check") or {}).get("ratio_max")
    if isinstance(bm, (int, float)):
        est = w["te_ratio"] * bm
        w["blade_mid_est"] = dict(ratio=est, factor=bm, over_1=est > 1.0,
                                  status=("не проверено, оценка: правила пика лопатки в середине пера нет; на колёсах 3D с таким пиком "
                                          f"yr лопатки до {bm:.3f} предсказания te_c (l1_calib_3d.json blade_mid_check); te_c, "
                                          "пройденное на L1, от этого вида отказа не защищает - в отказ не идёт, выше 1 - мягкий флаг "
                                          f"{BLADE_MID_SOFT}{k + 1} (ранняя проверка L2/3D)"))
        R.append(dict(rule(f"{BLADE_MID_SOFT}{k + 1}", est <= 1.0, est, 1.0,
                           f"оценка пика лопатки в середине пера: te_ratio·{bm:.3f} (blade_mid_check) <= 1 - мягкий флаг (не отказ; "
                           "не проверено): вариант - на раннюю проверку L2/3D"), soft=True))
    return w, R


def transfer_band(calib, cls, sigma_mech, sigma_th, k_used):
    """полоса переноса k_hub на колесо класса cls без колёс оценки этого сплава (пометка k_hub_transfer): отношение предсказания
    yr_3D подбором по одному классу при показателе p множителя Ламе (l1_calib_3d.json thermal.lame_sensitivity.by_exp[*][cls]:
    c_th и k_hub класса) к правилу (k_used, c_th калибровки) - k_p·(σ_мех + c_p·σ_th) / (k_used·(σ_мех + c_th·σ_th)), по p в
    полосе band_exp. Только для класса transfer_class (одностороннего: там c_th не отделяется от поправки Ламе). None - нет данных.
    Оценка"""
    ls = (calib.get("thermal") or {}).get("lame_sensitivity") or {}
    be = ls.get("band_exp")
    if cls != ls.get("transfer_class") or not be or sigma_th is None or not k_used:
        return None
    c = calib_c_th(calib)
    base = float(k_used) * (float(sigma_mech) + c * float(sigma_th))
    rr = [float(x[cls]["k_hub"]) * (float(sigma_mech) + float(x[cls]["c_th"]) * float(sigma_th)) / base
          for x in ls.get("by_exp") or [] if be[0] <= x["lame_exp"] <= be[1] and (x.get(cls) or {}).get("k_hub")]
    return dict(lo=min(rr), hi=max(rr), exp=list(be)) if rr else None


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
