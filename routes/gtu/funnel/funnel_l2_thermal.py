"""Уровень 2 v3.2 / v3.3 воронки двигателя-заменителя: свод итога уровня 2 v3.1 с расчётным полем температур дисков осевых ступеней.

  python3 funnel_l2_thermal.py                      # v3.2, входы по умолчанию (ниже) -> aws/l2_v31/funnel_l2_v32_thermal_results.json
  python3 funnel_l2_thermal.py --l2 <funnel_l2_results.json> --cases <l2_cases> --thermal <disc_thermal_*_results.json> \
      --top50 <отбор L1> --out <итог> [--no-cycle]
  python3 funnel_l2_thermal.py --pt-thermal [<disc_thermal_pt_bleed1_results.json>] [--disc-verdict <disc_thermal_verdict_0412.json>]
                                                    # v3.3 -> aws/l2_v31/funnel_l2_v33_thermal_results.json

v3.3 (решение владельца 04.12.2026, второе окно; disc_thermal.py v1.3, DECISIONS d13, d14): диск силовой турбины - сплошной, воздух
за компрессором (колонки *_exit прогона 080b; ворота - совпадают с v1.1 того же диска), огибающая d9; диск турбины газогенератора -
огибающая v1.1; вердикт обоих - кривая «минимальная ×2»: ресурс колонки / LIFE_FACTOR_MIN (2,0) >= 25 000 ч, запас при 120 % как
есть (d13 закрыт). Колёса без теплового расчёта - как v3.1 (×2 к ним - чувствительность all_x2). Строки v31 (как записан), v32 (правило
v3.2, пересчёт), v33, v33_central, v33_typical (та же колонка по типовой кривой), nopurge, isothermal, bore - с ×2; ворота
disc_verdict_matches - проход, ресурс ×2 и запас каждого диска против вердикта дисков disc_thermal.py verdict (второй способ).

Что делает (всё - оценка; CalculiX и AWS не вызываются, только чтение итогов):
  * вердикт дисков осевых ступеней (turb_disc, pt_disc) - из итога теплового расчёта ../platform/fea/disc_thermal.py v1.1 (прогон AWS
    20261204T023938Z-a5a5, код c8ff601): колонка robust_solid_purge - огибающая с продувкой (решения d9 и d1), у диска с отверстием в
    заданиях L2 (design.r_bore_over_R > 0) - robust_bore_purge; допущение 200 K (assume200_*) - колонка сравнения (вердикт v3.1);
  * прочие диски (колёса компрессора, колесо радиальной турбины) и отказы не по прочности (геометрия колеса) - как в итоге v3.1;
  * прочность варианта - по тем же правилам и порогам, что funnel_l2.merge (funnel_l2.PASS, без допуска; равновесие disk.py в
    вердикт не входит, как у funnel_l2); отказ «стало хуже / стало лучше / без изменений» - по каждому варианту, с причиной;
  * отбор на уровень 3 - то же правило, что funnel_l2.merge (l3_select; ворота: правило повторяет l3_select итога v3.1 по его строкам);
  * колонки рядом с вердиктом: центральная оценка (computed_*_purge), малая утечка без продувки (computed_*_nopurge), изотермический
    (iso_*), отверстие 0,2 R (robust/computed_bore_purge) - стяжка сквозь диск;
  * следствия для конструкции: ротор без сквозной стяжки (числа отверстия - из итога теплового расчёта; правила числа деталей и гены
    процесса - строки исходников, найденные поиском, с sha256 файла) и продувка полостей (доля воздуха - из граничных условий прогона;
    учёт в цикле - строки исходников; потеря КПД - оценка по формуле, сверка с gtu_cycle.cycle в представительных точках).
  * ресурс по кривой уровня 1 за данными кривой (strength_l1.rupture_hours, полоса ×0,97…×1,03): признак пересчитывается по узлу
    life_local_at каждой колонки (в итоге теплового расчёта его нет); проход или отказ, который решает такой ресурс, - «не решено»,
    у варианта - вердикт при обоих исходах (не решено - изменение и выбытие из отбора условные);
  * причина отказа - температура и Мизес решающего узла члена огибающей и узла допущения 200 K, ресурс «только от температуры» и
    «только от напряжения».
Ворота (gates; провал - статус «неполно», код 2): задания и отбор L1 - те же, что у теплового расчёта; тепловой расчёт полон;
допущение 200 K теплового прогона совпадает с дисками итога v3.1 (до округления итога); колонки чувствительности (iso_solid,
assume200_bore) - с дисками *_iso, *_bore итога v3.1 (округление или 1e-4 относительно); ресурс узла life_local_at повторяет ресурс
колонки (признак экстраполяции - по той же точке); вердикт v3.1, пересчитанный этим кодом, совпадает с записанным; правило отбора
повторяет l3_select v3.1; округление дисков без теплового расчёта не решает вердикт.
Строки исходников в следствиях - из зафиксированной версии (git HEAD), с отметкой, отличается ли рабочая копия.
Решения d1, d9, d10 приняты за владельца (недоступен) 04.12.2026 - на подтверждение окном; итог - оценка до подтверждения.
"""
import argparse, datetime, hashlib, json, math, os, re, subprocess, sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(GTU))
sys.path.insert(0, HERE)
import funnel_l2 as L2          # noqa: E402
ST = L2.ST                      # strength_l1: кривая уровня 1 (rupture_hours, creep_material)

VERSION = "3.3"                            # версия кода; версия итога - rule_spec (3.2 без --pt-thermal, 3.3 с ним)
RUN_ID = "20261204T023938Z-a5a5"           # прогон AWS теплового расчёта (сверяется с путями частей в inputs итога)
RUN_COMMIT = "c8ff601"                     # коммит disc_thermal.py v1.1 (sha256 кода прогона - в inputs итога, сверяется)
PT_RUN_ID = "20261204T084025Z-080b"        # v3.3: прогон AWS дисков силовой турбины (disc_thermal v1.2, колонки «за компрессором»)
RUNS_RIM_DROP = 150.0                      # K, обод «a» = Tb - 150 в заданиях L2 v3.1 и прогонах a5a5, 080b (rim_vs_assumed_K - к нему);
#                                            funnel_l2.T_DISC_RIM_DROP с 19.12.2026 - 132 K (решение (b)), к этим прогонам не относится
DEF_L2 = os.path.join(HERE, "aws", "l2_v31", "funnel_l2_results.json")
DEF_CASES = os.path.join(HERE, "aws", "l2_v31", "l2_cases_KV-3_m3900_v31.json")
DEF_THERMAL = os.path.join(GTU, "platform", "fea", "disc_thermal_l2v31_results.json")
DEF_TOP50 = os.path.join(HERE, "aws", "l1_v3", "funnel_l1_top50_KV-3_m3900.json")
DEF_OUT = os.path.join(HERE, "aws", "l2_v31", "funnel_l2_v32_thermal_results.json")
FEA = os.path.join(GTU, "platform", "fea")
DEF_PT_THERMAL = os.path.join(FEA, "disc_thermal_pt_bleed1_results.json")
DEF_DISC_VERDICT = os.path.join(FEA, "disc_thermal_verdict_0412.json")
DEF_OUT_33 = os.path.join(HERE, "aws", "l2_v31", "funnel_l2_v33_thermal_results.json")
CODE_FILES = (os.path.abspath(__file__), os.path.join(HERE, "funnel_l2.py"))
CODE_FILES_33 = CODE_FILES + (os.path.join(FEA, "disc_thermal.py"),)

AXIAL = ("turb_disc", "pt_disc")           # диски осевых ступеней вердикта (тепловой расчёт - только они, решение d6)
# колонка по конструкции диска в заданиях L2: вердикт (d9 + d1), центральная оценка, допущение v3.1, без продувки, изотермический
COLS = {"solid": dict(verdict="robust_solid_purge", central="computed_solid_purge", assumed="assume200_solid",
                      nopurge="computed_solid_nopurge", iso="iso_solid"),
        "bore": dict(verdict="robust_bore_purge", central="computed_bore_purge", assumed="assume200_bore",
                     nopurge="computed_bore_nopurge", iso="iso_bore")}
# член огибающей d9 -> поле температур теплового расчёта (rim_vs_assumed_K)
MEMBER_FIELD = {"computed_solid_purge": "solid_purge", "computed_solid_purge_rimhi": "solid_purge_rimhi",
                "computed_solid_purge_hx05": "solid_purge_hx05", "computed_bore_purge": "bore_purge",
                "computed_bore_purge_rimhi": "bore_purge_rimhi", "computed_bore_purge_hx05": "bore_purge_hx05"}
MEMBER_WHAT = {"computed_solid_purge": "центральная оценка", "computed_solid_purge_hx05": "h всех граней × 0,5",
               "computed_bore_purge": "центральная оценка", "computed_bore_purge_hx05": "h всех граней × 0,5"}
STRENGTH_FAIL = ("запас", "ресурс", "CalculiX")   # отказы по прочности - как funnel_l2.merge (strength_failed)
L3_MIN = 5                                  # меньше 5 на уровень 3 - точка остановки (funnel_l2: l3_rule)
ROUND_TOL = 5e-4 + 1e-12                    # rows[].fea итога v3.1 округлены до 3 знаков (funnel_l2.merge)
DX_CYCLE = 0.01                             # приращение доли воздуха в сверке с gtu_cycle.cycle: 1 % G
LM_BAND = (0.97, 1.03)                      # полоса «у данных» кривой уровня 1 - как strength_l1.rupture_hours (extrap)
RIM_NODE_FRAC = 0.98                        # решающий узел «на ободе»: r >= 0,98 R
SENS_REL_TOL = 1e-4                         # колонки чувствительности против v3.1: допуск сверх округления 3 знаков
LIFE_REL_TOL = 1e-6                         # ресурс узла life_local_at против ресурса колонки (одна и та же точка кривой)
PT_V11_REL_TOL = 1e-6                       # v3.3: колонки СТ «за компрессором» прогона 080b против v1.1 того же диска
VERDICT_REL_TOL = 1e-9                      # v3.3: ресурс ×2 и запас диска против вердикта дисков (те же числа)


def _sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def _rel(p):
    a = os.path.abspath(p)
    return os.path.relpath(a, REPO) if a.startswith(REPO + os.sep) else os.path.basename(p)


def _load(p):
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def _inf(x):
    """ресурс None - бесконечный (как funnel_l2: в минимум не входит)"""
    return math.inf if x is None else float(x)


def _dt():
    """disc_thermal.py (v1.3): LIFE_FACTOR_MIN, DISC_TYPE_DEFAULT, BLEED_DEFAULT, source_columns, DECISIONS - только для v3.3"""
    if FEA not in sys.path:
        sys.path.insert(0, FEA)
    import disc_thermal as DT                     # noqa: E402
    return DT


def rule_spec(version="3.2"):
    """правило вердикта дисков осевых ступеней: v3.2 - колонка по конструкции заданий L2, типовая кривая уровня 1; v3.3 (решение
    04.12.2026, второе окно) - диск СТ сплошной, воздух за компрессором (d14), кривая «минимальная ×2» (d13, LIFE_FACTOR_MIN)"""
    if version == "3.2":
        return dict(version="3.2", vk="v32", factor=1.0, pt_type=None, pt_air=None, curve="typical",
                    life_text="ресурс по ползучести")
    if version != "3.3":
        raise ValueError(f"правило {version!r}: есть 3.2 и 3.3")
    DT = _dt()
    return dict(version="3.3", vk="v33", factor=float(DT.LIFE_FACTOR_MIN), pt_type=DT.DISC_TYPE_DEFAULT["pt"],
                pt_air=DT.BLEED_DEFAULT["pt"], curve=DT.VERDICT_CURVE, life_text="ресурс по ползучести («минимальная ×2»)")


def _file_flags(m):
    """проход колонки по прочности, как записан в итоге теплового расчёта: (типовая, «минимальная ×2»); v1.3 - pass по кривой
    вердикта (поле curve), v1.1-v1.2 - pass по типовой (как disc_thermal.file_flags)"""
    if m.get("curve"):
        return m.get("pass_typical_strength", m.get("pass_typical")), m.get("pass_min_x2_strength", m.get("pass_min_x2"))
    return m.get("pass_strength", m.get("pass")), m.get("pass_min_x2_strength", m.get("pass_min_x2"))


# =========================================================================== диск и вариант
def disc_ok(burst, life, crit=None, burst_tol=0.0):
    """диск проходит по правилам funnel_l2.PASS: запас при 120 % >= burst_120_min - burst_tol, ресурс >= life_h_min или бесконечный;
    допуск запаса - только у изотермического (funnel_l2.SENS_BURST_TOL, как колонка isothermal), в вердикте - без допуска"""
    c = crit or L2.PASS
    return burst is not None and burst >= c["burst_120_min"] - burst_tol and (life is None or life >= c["life_h_min"])


def construction(disc_item):
    """конструкция диска в заданиях L2: «bore» - отверстие (design.r_bore_over_R > 0), иначе «solid» (вердикт v3.1 - сплошной)"""
    rb = float(((disc_item.get("case") or {}).get("design") or {}).get("r_bore_over_R") or 0.0)
    return "bore" if rb > 0 else "solid"


def variant_strength(discs, crit=None, burst_tol=0.0, life_text="ресурс по ползучести"):
    """прочность варианта по дискам {tag: {burst_margin_120, life_local_h[, error]}} - те же отказы и тексты, что funnel_l2.merge;
    burst_by, life_by - диск, который решает (наименьший запас, наименьший ресурс); life_text - начало текста отказа по ресурсу
    (v3.3 - с кривой; начинается с «ресурс», как отказы прочности STRENGTH_FAIL)"""
    c = crit or L2.PASS
    bm = {t: d["burst_margin_120"] for t, d in discs.items() if d.get("burst_margin_120") is not None}
    lf = {t: d["life_local_h"] for t, d in discs.items() if d.get("life_local_h") is not None}
    b_by = min(bm, key=bm.get) if bm else None
    l_by = min(lf, key=lf.get) if lf else None
    fails = []
    if any("error" in d for d in discs.values()) or len(bm) < len(discs):
        fails.append("CalculiX не посчитал часть дисков")
    if bm and bm[b_by] < c["burst_120_min"] - burst_tol:
        fails.append(f"запас по разрушению при 120 % {bm[b_by]:.2f} < {c['burst_120_min']}")
    if lf and lf[l_by] < c["life_h_min"]:
        fails.append(f"{life_text} {lf[l_by]:.0f} ч < {c['life_h_min']:.0f}")
    return dict(burst_120_min=bm[b_by] if bm else None, burst_by=b_by, life_h_min=lf[l_by] if lf else None, life_by=l_by,
                pass_strength=not fails, fails=fails)


def l3_select(rows, pass_key="pass"):
    """отбор на уровень 3 - правило funnel_l2.merge: прошедшие по убыванию оценки уровня 1, не больше 2 на архетип, до 10
    (порядок равных - порядок строк, как sorted в merge)"""
    ok = sorted([r for r in rows if r[pass_key]], key=lambda r: -r["score_l1"])
    l3, per_arch = [], Counter()
    for r in ok:
        if per_arch[r["arch"]] < 2 and len(l3) < 10:
            l3.append(r["key"])
            per_arch[r["arch"]] += 1
    return l3


def _vs(passed, s, **extra):
    """блок вердикта варианта: pass (None - только прочность), меньшие запас и ресурс и диски, которые их решают"""
    out = {} if passed is None else {"pass": passed}
    out.update({k: s[k] for k in ("burst_120_min", "burst_by", "life_h_min", "life_by")})
    out.update(extra)
    return out


def change(v31_pass, v32_pass):
    return "хуже" if v31_pass and not v32_pass else "лучше" if v32_pass and not v31_pass else "без изменений"


def _cmp(a, b, rel=1e-9, digits=None):
    """a -> b: «ниже», «выше», «равно» (None - бесконечно); digits - сравнение на одинаковой точности (значение из rows[].fea итога
    v3.1 записано с 3 знаками после запятой: тогда обе стороны округляются до digits)"""
    a, b = _inf(a), _inf(b)
    if digits is not None:
        a, b = (round(x, digits) if math.isfinite(x) else x for x in (a, b))
    if a == b or (math.isfinite(a) and math.isfinite(b) and abs(a - b) <= rel * max(abs(a), abs(b))):
        return "равно"
    return "ниже" if b < a else "выше"


def lm_data():
    """данные кривой уровня 1 (strength_l1._data()["lmp"]): C, диапазон P точек данных и полоса «у данных» (LM_BAND)"""
    L = ST._data()["lmp"]
    lo, hi = L["P_range"]
    return dict(C=L["C"], P_min=lo, P_max=hi, n=L.get("n"), P_lo=lo * LM_BAND[0], P_hi=hi * LM_BAND[1],
                curve="strength_l1.rupture_hours: кривая IN-713C (materials.json, МНК по P) при T - dT_cap сплава")


def life_point(at, dT, life_thr=None):
    """ресурс в узле {vm_MPa, T_C} по кривой уровня 1 (strength_l1.rupture_hours при T - dT) и признак экстраполяции за данные
    кривой (флаг rupture_hours: P вне полосы ×0,97…×1,03 диапазона данных); P - параметр Ларсона - Миллера точки, P_thr - при
    ресурсе life_thr (порог PASS) и той же T; in_data - P внутри диапазона точек данных (без полосы); σ выше вершины кривой -
    ресурс 0, экстраполяция"""
    L = lm_data()
    t, ex = ST.rupture_hours(float(at["vm_MPa"]), float(at["T_C"]), dT)
    t = 0.0 if t is None else t
    Teff = float(at["T_C"]) - dT + 273.15
    P = Teff * (L["C"] + math.log10(t)) if 0.0 < t < math.inf else None
    side = (("ниже данных" if P is None or P < L["P_lo"] else "выше данных") if ex else None)
    return dict(life_h=t if math.isfinite(t) else None, extrapolated=bool(ex), side=side, P=P,
                in_data=P is not None and L["P_min"] <= P <= L["P_max"],
                P_thr=Teff * (L["C"] + math.log10(life_thr)) if life_thr else None)


def _mech(x, col, dT=None, crit=None, factor=1.0):
    """колонка диска итога теплового расчёта + точка, где решается ресурс (life_local_at колонки; у огибающей - члена, который решает
    ресурс), и признак экстраполяции кривой уровня 1, пересчитанный по этой точке (в итоге теплового расчёта признака нет). factor -
    множитель кривой (v3.3: «минимальная ×2», LIFE_FACTOR_MIN): life_local_h = ресурс колонки / factor, life_typical_h - как в итоге;
    признак экстраполяции - точка кривой уровня 1 (от множителя не зависит), P порога - при ресурсе life_h_min × factor"""
    crit = crit or L2.PASS
    mech = x.get("mech") or {}
    m = mech.get(col) or {}
    life = m.get("life_local_h")
    f_typ, f_x2 = _file_flags(m)
    out = dict(burst_margin_120=m.get("burst_margin_120"), life_local_h=life if (factor == 1.0 or life is None) else life / factor,
               **({"life_governed_by": m["life_governed_by"], "burst_governed_by": m["burst_governed_by"]} if "life_governed_by" in m else {}),
               **({"error": m["error"]} if "error" in m else {}),
               pass_file=f_typ if factor != 1.0 else m.get("pass"), equilibrium_ok=m.get("equilibrium_ok"))
    if factor != 1.0:
        out.update(life_typical_h=life, life_factor=factor, pass_file_min_x2=f_x2)
    g = m.get("life_governed_by")
    at = m.get("life_local_at") or ((mech.get(g) or {}).get("life_local_at") if g else None)
    if at and dT is not None:
        lp = life_point(at, dT, crit["life_h_min"] * factor)
        out["life_at"] = {k: at.get(k) for k in ("r_mm", "z_mm", "T_C", "vm_MPa")}
        if x.get("R_mm"):
            out["life_at"]["r_over_R"] = float(at["r_mm"]) / float(x["R_mm"])
        out.update(life_extrapolated=lp["extrapolated"], life_extrap_side=lp["side"], life_P=lp["P"], life_in_data=lp["in_data"],
                   life_P_threshold=lp["P_thr"], life_recomputed_h=lp["life_h"])
    if m.get("members") and dT is not None:
        out["members_life_extrapolated"] = [k for k in m["members"] if (mech.get(k) or {}).get("life_local_at")
                                            and life_point(mech[k]["life_local_at"], dT)["extrapolated"]]
    return out


def unresolved(d, crit=None, burst_tol=0.0):
    """проход или отказ диска решает ресурс за данными кривой: запас проходит, ресурс конечен и экстраполирован - «не решено»"""
    crit = crit or L2.PASS
    return bool(d.get("life_extrapolated") and d.get("life_local_h") is not None and d.get("burst_margin_120") is not None
                and d["burst_margin_120"] >= crit["burst_120_min"] - burst_tol and "error" not in d)


def life_split(q, a, dT):
    """ресурс в решающем узле вердикта q против узла допущения 200 K a: «только температура» - σ узла допущения при T узла вердикта,
    «только напряжение» - σ узла вердикта при T узла допущения (кривая уровня 1); какой множитель снижает ресурс сильнее"""
    qa, aa = q.get("life_at"), a.get("life_at")
    ql, al = q.get("life_typical_h", q.get("life_local_h")), a.get("life_typical_h", a.get("life_local_h"))   # обе - типовая кривая
    if not qa or not aa or dT is None or ql is None or al is None:
        return None
    tT = life_point(dict(vm_MPa=aa["vm_MPa"], T_C=qa["T_C"]), dT)["life_h"]
    tS = life_point(dict(vm_MPa=qa["vm_MPa"], T_C=aa["T_C"]), dT)["life_h"]
    lower = ql < al
    return dict(T_only_h=tT, S_only_h=tS, both_h=ql, assumed_h=al,
                dT_node_K=qa["T_C"] - aa["T_C"], dvm_MPa=qa["vm_MPa"] - aa["vm_MPa"],
                larger_factor=(("напряжение" if _inf(tS) < _inf(tT) else "температура") if lower else None))


def member_what(m, disc):
    """что меняет член огибающей d9: «обод горячее» у блиска (φ = 1) - h боковых граней ребра × 0,5 (RIM_SIDE_H_HI), у вставных
    лопаток (ёлочный замок) - φ 0,5 вместо φ замка (PHI_FIRTREE_HI disc_thermal.py)"""
    if m and m.endswith("_rimhi"):
        return ("обод горячее: h боковых граней ребра × 0,5 (блиск, φ = 1)" if disc.get("blisk")
                else f"обод горячее: замок φ 0,5 вместо φ {disc.get('phi_att')}")
    if m in MEMBER_WHAT:
        return MEMBER_WHAT[m]
    if m and m.startswith("computed_") and "_purge" in m:          # v3.3: члены колонок источника воздуха (*_purge_exit*)
        return "h всех граней × 0,5" if m.endswith("_hx05") else "центральная оценка"
    return "-"


def member_field(m):
    """поле температур члена огибающей (ключ rim_vs_assumed_K): computed_<поле>"""
    return MEMBER_FIELD.get(m) or (m[len("computed_"):] if m and m.startswith("computed_") else "")


def role_columns(tag, d_case, x, xp=None, rule=None):
    """колонки ролей диска осевой ступени: {роль: (итог диска, колонка, множитель кривой)} и тип диска вердикта.
    v3.2 - по конструкции в заданиях L2 (COLS), типовая кривая. v3.3: диск СТ - тип rule.pt_type (сплошной), воздух rule.pt_air (за
    компрессором): вердикт, центральная оценка и отверстие - колонки этого источника итога СТ xp (disc_thermal.source_columns), без
    продувки и изотермический - итог v1.1 x (тот же воздух); диск ГГ - итог v1.1 по конструкции; множитель rule.factor у всех ролей,
    кроме assumed (допущение 200 K - вердикт v3.1 как есть); v32 - колонка вердикта v3.2 (x, конструкция заданий, ×1); verdict_typical -
    колонка вердикта v3.3 по типовой кривой"""
    rule = rule or rule_spec("3.2")
    cons = construction(d_case)
    if rule["version"] == "3.2":
        out = {role: (x, col, 1.0) for role, col in COLS[cons].items()}
        out.update(bore_verdict=(x, COLS["bore"]["verdict"], 1.0), bore_central=(x, COLS["bore"]["central"], 1.0))
        return cons, out
    f = rule["factor"]
    if tag == "pt_disc":
        if xp is None:
            raise ValueError(f"{d_case.get('id')}: диска нет в итоге дисков СТ (--pt-thermal)")
        DT = _dt()
        t = rule["pt_type"]
        cs, cb = DT.source_columns(xp, rule["pt_air"], t), DT.source_columns(xp, rule["pt_air"], "bore")
        out = dict(verdict=(xp, cs["verdict"], f), central=(xp, cs["central"], f), assumed=(x, COLS[cons]["assumed"], 1.0),
                   nopurge=(x, COLS[t]["nopurge"], f), iso=(x, COLS[t]["iso"], f),
                   bore_verdict=(xp, cb["verdict"], f), bore_central=(xp, cb["central"], f),
                   verdict_typical=(xp, cs["verdict"], 1.0), v32=(x, COLS[cons]["verdict"], 1.0))
        return t, out
    out = {role: (x, col, 1.0 if role == "assumed" else f) for role, col in COLS[cons].items()}
    out.update(bore_verdict=(x, COLS["bore"]["verdict"], f), bore_central=(x, COLS["bore"]["central"], f),
               verdict_typical=(x, COLS[cons]["verdict"], 1.0), v32=(x, COLS[cons]["verdict"], 1.0))
    return cons, out


def axial_disc_row(x, cons, crit=None, dT=None, roles=None, rim_extra=None):
    """диск осевой ступени: колонки теплового расчёта по ролям (по умолчанию - по конструкции COLS[cons], v3.2) + проход по
    funnel_l2.PASS (ресурс колонки / множитель кривой роли); rim_vs_assumed_K - обод относительно допущения Tb - 150 по полям (v3.3:
    + поля источника воздуха итога СТ, rim_extra); у вердикта (огибающая) - член, который решает ресурс и запас; точка, где решается
    ресурс, и признак экстраполяции кривой; dT - сдвиг кривой сплава (задания: material.creep_l1.dT_cap; нет - creep_material)"""
    crit = crit or L2.PASS
    b = (x.get("bc") or {}).get("purge") or {}
    if dT is None and b.get("alloy"):
        dT = ST.creep_material(b["alloy"])[0]
    if roles is None:
        roles = {role: (x, col, 1.0) for role, col in COLS[cons].items()}
        roles.update(bore_verdict=(x, COLS["bore"]["verdict"], 1.0), bore_central=(x, COLS["bore"]["central"], 1.0))
    rim = x.get("rim_vs_assumed_K")
    if rim_extra:
        rim = dict(rim or {}, **rim_extra)
    out = dict(construction=cons, column=roles["verdict"][1], kind=x.get("kind"), governed_by_l1=x.get("governed_by_l1"),
               T_blade_C=x.get("T_blade_C"), T_rim_assumed_C=x.get("T_rim_assumed_C"), R_mm=x.get("R_mm"),
               alloy=b.get("alloy"), dT_cap=dT, cooled_rotor=b.get("cooled_rotor"), blisk=b.get("blisk"), phi_att=b.get("phi_att"),
               rim_model=(b.get("basis") or {}).get("rim"), rim_vs_assumed_K=rim)
    for role, (xr, col, f) in roles.items():
        tol = L2.SENS_BURST_TOL if role == "iso" else 0.0
        d = _mech(xr, col, dT, crit, factor=f)
        d["pass"] = disc_ok(d["burst_margin_120"], d["life_local_h"], crit, tol) and "error" not in d
        if f != 1.0:
            d["pass_typical"] = disc_ok(d["burst_margin_120"], d["life_typical_h"], crit, tol) and "error" not in d
        d["unresolved"] = unresolved(d, crit, tol)
        d["column"] = col
        if xr is not x:
            d["source"] = "итог дисков СТ (--pt-thermal)"
        out[role] = d
    out["life_split"] = life_split(out["verdict"], out["assumed"], dT)
    return out


def resolve(discs, nonstr, crit=None, burst_tol=0.0):
    """вердикт варианта при обоих исходах дисков «не решено» (ресурс за данными кривой): все такие проходят / все не проходят;
    совпали - «решено», иначе «не решено» (вердикт по правилу - как посчитано, но изменение и отбор - условные)"""
    crit = crit or L2.PASS
    unres = sorted(t for t, d in discs.items() if d.get("unresolved"))
    if not unres:
        return dict(status="решено", unresolved_discs=[])
    hi = {t: (dict(d, life_local_h=None) if t in unres else d) for t, d in discs.items()}
    lo = {t: (dict(d, life_local_h=0.0) if t in unres else d) for t, d in discs.items()}
    p_hi = not (nonstr or variant_strength(hi, crit, burst_tol)["fails"])
    p_lo = not (nonstr or variant_strength(lo, crit, burst_tol)["fails"])
    return dict(status="решено" if p_hi == p_lo else "не решено: ресурс за данными кривой", unresolved_discs=unres,
                pass_if_unresolved_pass=p_hi, pass_if_unresolved_fail=p_lo)


def full_precision(ax, other, r1):
    """колесо без теплового расчёта, которое решает меньшее по варианту в v3.1: в rows[].fea итога v3.1 оно с 3 знаками, а в
    rows[].burst_120_min / life_h_min - полной точности; переносится, если решает не диск осевой ступени и кандидат один"""
    for k_var, k_disc in (("burst_120_min", "burst_margin_120"), ("life_h_min", "life_local_h")):
        v = r1.get(k_var)
        if v is None:
            continue
        axv = [ax[t]["assumed"][k_disc] for t in ax if ax[t]["assumed"][k_disc] is not None]
        if axv and min(axv) <= float(v) + 1e-12 * abs(float(v)):
            continue                                  # решает диск осевой ступени (в тепловом прогоне - полная точность)
        cand = [t for t, o in other.items() if o.get(k_disc) is not None and abs(o[k_disc] - float(v)) <= ROUND_TOL]
        if len(cand) == 1:
            other[cand[0]][k_disc] = float(v)
            other[cand[0]]["precision"][k_disc] = f"полная (итог v3.1, rows[].{k_var})"
            other[cand[0]]["source"] = "итог v3.1 (rows[].fea, 3 знака; полная точность - см. precision)"


def _fea_value(y, k):
    v = y.get(k)
    return float(v) if isinstance(v, (int, float)) else None


def _round_like_merge(v):
    """как funnel_l2.merge пишет rows[].fea: float < 1e9 - round(v, 3)"""
    return round(v, 3) if isinstance(v, float) and v < 1e9 else v


def _case_dT(d):
    """сдвиг кривой уровня 1 у диска в заданиях L2 (material.creep_l1.dT_cap); нет - None"""
    m = (d.get("case") or {}).get("material")
    l1 = m.get("creep_l1") if isinstance(m, dict) else None
    return float(l1["dT_cap"]) if l1 and l1.get("dT_cap") is not None else None


def _sens_ok(a, y):
    """колонка чувствительности теплового прогона a против диска итога v3.1 y (3 знака): в пределах округления или SENS_REL_TOL"""
    if a is None or y is None:
        return a is None and y is None
    return abs(a - y) <= max(ROUND_TOL, SENS_REL_TOL * abs(y))


# =========================================================================== свод
def build(l2, cases, thermal, crit=None, rule=None, pt=None, disc_verdict=None):
    """строки v3.2 (v3.3) и ворота сверки. l2 - итог v3.1, cases - его задания, thermal - итог теплового расчёта v1.1; v3.3 (rule
    3.3): pt - итог дисков СТ с колонками «за компрессором» (прогон 080b), disc_verdict - вердикт дисков disc_thermal.py verdict
    (ворота disc_verdict_matches; None - без них)"""
    crit = crit or L2.PASS
    rule = rule or rule_spec("3.2")
    vk, f33 = rule["vk"], rule["version"] == "3.3"
    if f33 and pt is None:
        raise ValueError("v3.3: нужен итог дисков СТ (--pt-thermal)")
    th = {x["id"]: x for x in thermal["discs"]}
    thp = {x["id"]: x for x in (pt or {}).get("discs", [])}
    dv = {}
    for r in (disc_verdict or {}).get("variants", []):
        for k in ("turb", "pt"):
            if (r.get(k) or {}).get("present"):
                dv[r[k]["id"]] = r[k]
    v31 = {r["key"]: r for r in l2["rows"]}
    gates, rows = {}, []
    bad_assumed, bad_v31, round_hazard, file_pass_mismatch = [], [], [], []
    sens_bad, sens_differ, sens_missing, life_bad, dT_bad = [], [], [], [], []
    pt_v11, dv_bad, dv_n = [], [], 0
    n_life_points = 0
    for v in cases["variants"]:
        key = v["key"]
        r1 = v31[key]
        main = [d for d in v["disks"] if not d.get("sens")]
        tags = {d["id"]: d["id"].split(":", 1)[1] for d in main}
        ax, other = {}, {}
        for d in main:
            tag = tags[d["id"]]
            if tag in AXIAL:
                x = th.get(d["id"])
                if x is None:
                    raise ValueError(f"{d['id']}: диска нет в итоге теплового расчёта")
                dT = _case_dT(d)
                alloy = ((x.get("bc") or {}).get("purge") or {}).get("alloy")
                if dT is not None and alloy and ST.creep_material(alloy)[0] != dT:
                    dT_bad.append(dict(disc=d["id"], case_dT=dT, alloy=alloy, creep_material=ST.creep_material(alloy)[0]))
                xp = thp.get(d["id"]) if tag == "pt_disc" else None
                cons, roles = role_columns(tag, d, x, xp, rule)
                rim_extra = ({k: v for k, v in (xp.get("rim_vs_assumed_K") or {}).items() if f"_{rule['pt_air']}" in k}
                             if xp is not None else None)
                ax[tag] = axial_disc_row(x, cons, crit, dT, roles, rim_extra)
                if xp is not None:                     # v3.3: колонки СТ «за компрессором» прогона 080b = v1.1 того же диска
                    for role, c11 in (("verdict", "robust_solid_purge"), ("central", "computed_solid_purge"),
                                      ("bore_verdict", "robust_bore_purge"), ("bore_central", "computed_bore_purge")):
                        a80, b11 = (xp.get("mech") or {}).get(roles[role][1]) or {}, (x.get("mech") or {}).get(c11) or {}
                        rel = max(_reld(a80.get(k), b11.get(k)) for k in ("life_local_h", "burst_margin_120"))
                        pt_v11.append(dict(disc=d["id"], column=roles[role][1], v11=c11, rel=rel))
                if d["id"] in dv:                      # v3.3: тот же диск во вердикте дисков (второй способ)
                    dv_n += 1
                    q, w = ax[tag]["verdict"], dv[d["id"]]
                    bad = [k for k, a_, b_ in (("pass", q["pass"], w["pass"]), ("column", q["column"], w["column"]))
                           if a_ != b_]
                    bad += [k for k, a_, b_ in (("life_min_x2_h", q["life_local_h"], w["life_min_x2_h"]),
                                                ("burst_margin_120", q["burst_margin_120"], w["burst_margin_120"]))
                            if _reld(a_, b_) > VERDICT_REL_TOL]
                    if bad:
                        dv_bad.append(dict(disc=d["id"], what=bad))
                # сверка: допущение 200 K теплового прогона = диск вердикта итога v3.1 (до округления merge)
                y = (r1.get("fea") or {}).get(tag) or {}
                a = ax[tag]["assumed"]
                for k in ("burst_margin_120", "life_local_h"):
                    if _round_like_merge(a[k]) != y.get(k):
                        bad_assumed.append(dict(disc=d["id"], what=k, thermal=a[k], v31=y.get(k)))
                # колонки чувствительности: iso_solid = *_iso, assume200_bore = *_bore итога v3.1 (без ворот - не ловится)
                for col, sfx in (("iso_solid", "_iso"), ("assume200_bore", "_bore")):
                    ys = (r1.get("fea") or {}).get(tag + sfx)
                    ms = ((x.get("mech") or {}).get(col)) or {}
                    if ys is None:
                        sens_missing.append(dict(disc=d["id"], column=col))
                        continue
                    for k in ("burst_margin_120", "life_local_h"):
                        if not _sens_ok(ms.get(k), ys.get(k)):
                            sens_bad.append(dict(disc=d["id"], column=col, what=k, thermal=ms.get(k), v31=ys.get(k)))
                        elif _round_like_merge(ms.get(k)) != ys.get(k):
                            sens_differ.append(dict(disc=d["id"], column=col, what=k, thermal=ms.get(k), v31=ys.get(k),
                                                    rel=abs(ms[k] - ys[k]) / abs(ys[k])))
                # ресурс в точке life_local_at = ресурс колонки (признак экстраполяции считается по той же точке)
                for col, m in ((x.get("mech") or {}).items()):
                    at = m.get("life_local_at")
                    if not at or ax[tag]["dT_cap"] is None:
                        continue
                    n_life_points += 1
                    lr, lf = life_point(at, ax[tag]["dT_cap"])["life_h"], m.get("life_local_h")
                    if (lr is None) != (lf is None) or (lr is not None and abs(lr - lf) > LIFE_REL_TOL * max(abs(lf), 1.0)):
                        life_bad.append(dict(disc=d["id"], column=col, file=lf, recomputed=lr))
                for role in ("verdict", "central", "assumed", "nopurge", "iso"):
                    q = ax[tag][role]
                    p_typ = q.get("pass_typical", q["pass"])                  # v3.3: pass_file - типовая кривая файла
                    if q.get("pass_file") is not None and bool(q["pass_file"]) != p_typ:
                        file_pass_mismatch.append(dict(disc=d["id"], column=q["column"], file=q["pass_file"], recomputed=p_typ))
                    if q.get("pass_file_min_x2") is not None and bool(q["pass_file_min_x2"]) != q["pass"]:
                        file_pass_mismatch.append(dict(disc=d["id"], column=q["column"], curve="min_x2", file=q["pass_file_min_x2"],
                                                       recomputed=q["pass"]))
            else:
                y = (r1.get("fea") or {}).get(tag) or {}
                other[tag] = dict(burst_margin_120=_fea_value(y, "burst_margin_120"), life_local_h=_fea_value(y, "life_local_h"),
                                  **({"error": y["error"]} if "error" in y else {}), source="итог v3.1 (rows[].fea, 3 знака)",
                                  precision=dict(burst_margin_120="3 знака", life_local_h="3 знака"))
                b, lf = other[tag]["burst_margin_120"], other[tag]["life_local_h"]
                if (b is not None and abs(b - crit["burst_120_min"]) <= ROUND_TOL) or \
                        (lf is not None and abs(lf - crit["life_h_min"]) <= ROUND_TOL):
                    round_hazard.append(dict(disc=d["id"], burst_120=b, life_h=lf))
        full_precision(ax, other, r1)
        pick = lambda role: {**{t: ax[t][role] for t in ax}, **other}       # noqa: E731
        lt = rule["life_text"]
        s31 = variant_strength(pick("assumed"), crit)
        s32 = variant_strength(pick("verdict"), crit, life_text=lt)          # вердикт этой версии (v3.2 или v3.3)
        sc = variant_strength(pick("central"), crit, life_text=lt)
        sn = variant_strength(pick("nopurge"), crit, life_text=lt)
        si = variant_strength(pick("iso"), crit, L2.SENS_BURST_TOL, life_text=lt)
        sb = variant_strength({**{t: ax[t]["bore_verdict"] for t in ax}, **other}, crit, life_text=lt)
        sbc = variant_strength({**{t: ax[t]["bore_central"] for t in ax}, **other}, crit, life_text=lt)
        nonstr = [f for f in r1.get("fails", []) if not f.startswith(STRENGTH_FAIL)]
        pass31 = not (nonstr or s31["fails"])
        def _off(a, b):
            return (a is None) != (b is None) or (a is not None and abs(a - b) > ROUND_TOL)
        if pass31 != bool(r1["pass"]) or _off(s31["burst_120_min"], r1.get("burst_120_min")) or _off(s31["life_h_min"], r1.get("life_h_min")):
            bad_v31.append(dict(key=key, stored=r1["pass"], recomputed=pass31, burst_stored=r1.get("burst_120_min"),
                                burst_recomputed=s31["burst_120_min"], life_stored=r1.get("life_h_min"), life_recomputed=s31["life_h_min"]))
        fails32 = nonstr + s32["fails"]
        pass32 = not fails32

        def prec(s, k_by, k_disc):
            t = s[k_by]
            return "тепловой расчёт (полная)" if t in ax else (other[t]["precision"][k_disc] if t in other else None)

        def num_change(k_var, k_by, k_disc):
            p = prec(s32, k_by, k_disc)
            return _cmp(r1.get(k_var), s32[k_var], digits=3 if p == "3 знака" else None)

        res31 = resolve(pick("assumed"), nonstr, crit)
        res32 = resolve(pick("verdict"), nonstr, crit)
        tie = v.get("rotor_join") == "сборный" and "turb_disc" in ax
        # v3.1 - как записано в итоге v3.1 (rows[].burst_120_min, life_h_min - полная точность); диски, которые решают, - пересчёт
        v31_block = _vs(bool(r1["pass"]), dict(s31, burst_120_min=r1.get("burst_120_min"), life_h_min=r1.get("life_h_min")),
                        fails=r1.get("fails", []), source="итог v3.1 как записан (rows[].pass, burst_120_min, life_h_min); burst_by, "
                        "life_by - пересчёт по дискам", **res31)
        row = dict(key=key, div_rank=v.get("div_rank"), arch=v["arch"], niche=v.get("niche"), score_l1=v["score_l1"],
                   rotor_join=v.get("rotor_join"), tie_bolt=tie,
                   construction={t: ax[t]["construction"] for t in ax},
                   modeled_v31=dict(verdict={t: f"{construction(next(d for d in main if tags[d['id']] == t))}, обод Tb - "
                                                f"{RUNS_RIM_DROP:.0f} K, ступица -{L2.T_HUB_DROP:.0f} K" for t in ax},
                                    sens=sorted(d["id"].split(":", 1)[1] for d in v["disks"] if d.get("sens"))),
                   discs=ax, other_discs=other,
                   v31=v31_block)
        row[vk] = _vs(pass32, s32, fails=fails32, burst_precision=prec(s32, "burst_by", "burst_margin_120"),
                      life_precision=prec(s32, "life_by", "life_local_h"), **res32)
        row.update({f"{vk}_central": _vs(not (nonstr or sc["fails"]), sc, pass_strength=sc["pass_strength"],
                                         **resolve(pick("central"), nonstr, crit))})
        row.update(nopurge=_vs(not (nonstr or sn["fails"]), sn, pass_strength=sn["pass_strength"], **resolve(pick("nopurge"), nonstr, crit)),
                   isothermal=_vs(None, si, pass_strength=si["pass_strength"], source="пересчёт теплового прогона (iso_solid), не итог v3.1",
                                  **resolve(pick("iso"), [], crit, L2.SENS_BURST_TOL)),
                   bore=_vs(None, sb, pass_strength=sb["pass_strength"], central_pass_strength=sbc["pass_strength"],
                            **resolve({**{t: ax[t]["bore_verdict"] for t in ax}, **other}, [], crit)),
                   change=change(bool(r1["pass"]), pass32),
                   life_change=num_change("life_h_min", "life_by", "life_local_h"),
                   burst_change=num_change("burst_120_min", "burst_by", "burst_margin_120"))
        row["v31"]["pass_strength"] = s31["pass_strength"]
        row[vk]["pass_strength"] = s32["pass_strength"]
        cond = row["change"] != "без изменений" and (res31["status"] != "решено" or res32["status"] != "решено")
        row["change_status"] = "условно: вердикт решает ресурс за данными кривой" if cond else "решено"
        if f33:
            # правило v3.2 (пересчёт: колонка по конструкции заданий, итог v1.1, типовая кривая) и та же колонка v3.3 по типовой
            sv = variant_strength(pick("v32"), crit)
            st = variant_strength(pick("verdict_typical"), crit)
            fx = rule["factor"]
            other_x2 = {t: dict(o, life_local_h=None if o.get("life_local_h") is None else o["life_local_h"] / fx) for t, o in other.items()}
            sa = variant_strength({**{t: ax[t]["verdict"] for t in ax}, **other_x2}, crit, life_text=lt)
            pv = not (nonstr or sv["fails"])
            row["v32"] = _vs(pv, sv, fails=nonstr + sv["fails"], pass_strength=sv["pass_strength"],
                             source="правило v3.2, пересчёт этим кодом (колонка по конструкции заданий, итог v1.1, типовая кривая)",
                             **resolve(pick("v32"), nonstr, crit))
            row["v33_typical"] = _vs(not (nonstr or st["fails"]), st, pass_strength=st["pass_strength"],
                                     source="колонки вердикта v3.3 по типовой кривой уровня 1 (без ×2; вердикт до решения d13)",
                                     **resolve(pick("verdict_typical"), nonstr, crit))
            row["all_x2"] = _vs(not (nonstr or sa["fails"]), sa, pass_strength=sa["pass_strength"],
                                source="чувствительность: «минимальная ×2» и у колёс без теплового расчёта (ресурс итога v3.1 / 2)")
            row["change_vs_v32"] = change(pv, pass32)
        if tie:
            tb = ax["turb_disc"]
            row[f"tie_bolt_{vk}"] = dict(stub_end_required=not tb["bore_verdict"]["pass"], stub_end_required_central=not tb["bore_central"]["pass"],
                                       turb_disc_bore=dict(burst_120=tb["bore_verdict"]["burst_margin_120"], life_h=tb["bore_verdict"]["life_local_h"]),
                                       unresolved=tb["bore_verdict"]["unresolved"], unresolved_central=tb["bore_central"]["unresolved"],
                                       v31_stub_end_required=(r1.get("tie_bolt") or {}).get("stub_end_required"))
        if r1.get("strength_unchecked"):
            row["strength_unchecked"] = r1["strength_unchecked"]
        if row["change"] != "без изменений" or not pass32 or res32["status"] != "решено" or row.get("change_vs_v32", "без изменений") != "без изменений":
            row["reason"] = reason(row, crit, vk)
        rows.append(row)
    gates["assumed_equals_v31"] = dict(ok=not bad_assumed, n_discs=sum(len(r["discs"]) for r in rows), mismatches=bad_assumed[:20],
                                       what="допущение 200 K теплового прогона (assume200_*) = диск вердикта итога v3.1 (rows[].fea, округление merge)")
    gates["sens_columns_match_v31"] = dict(
        ok=not sens_bad and not sens_missing, mismatches=sens_bad[:20], missing=sens_missing[:20],
        n_differ_beyond_rounding=len(sens_differ), differ_beyond_rounding=sens_differ,
        max_rel=max((x["rel"] for x in sens_differ), default=0.0),
        what=(f"колонки чувствительности теплового прогона (iso_solid, assume200_bore) = диски *_iso, *_bore итога v3.1: разница в "
              f"пределах округления 3 знаков или {SENS_REL_TOL:g} относительно; differ_beyond_rounding - пересчёт отличается от v3.1 "
              "сверх округления, но в допуске (rows[].isothermal - из теплового прогона)"))
    gates["life_point_reproduces"] = dict(
        ok=not life_bad and not dT_bad, n_points=n_life_points, mismatches=life_bad[:20], dT_mismatches=dT_bad[:20],
        what=(f"ресурс кривой уровня 1 в узле life_local_at каждой колонки (strength_l1.rupture_hours при T - dT_cap заданий) = "
              f"life_local_h колонки (до {LIFE_REL_TOL:g} относительно); dT_cap заданий = creep_material сплава - признак экстраполяции "
              "пересчитан по той же точке"))
    gates["v31_verdict_recomputed"] = dict(ok=not bad_v31, n=len(rows), mismatches=bad_v31,
                                           what="вердикт v3.1, пересчитанный этим кодом (variant_strength по дискам), = записанный в итоге v3.1")
    gates["rounding_not_deciding"] = dict(ok=not round_hazard, hazards=round_hazard,
                                          what=f"диски без теплового расчёта (3 знака итога v3.1) не ближе {ROUND_TOL:.4g} к порогам PASS")
    gates["file_pass_matches"] = dict(ok=not file_pass_mismatch, mismatches=file_pass_mismatch[:20],
                                      what="pass колонки в итоге теплового расчёта = пересчёт по funnel_l2.PASS (равновесие disk.py - не в вердикте)")
    l3_31 = l3_select(l2["rows"])
    gates["l3_rule_reproduces_v31"] = dict(ok=l3_31 == l2.get("l3_select"), recomputed=l3_31, stored=l2.get("l3_select"))
    if f33:
        gates["pt_exit_matches_v11"] = dict(
            ok=bool(pt_v11) and all(x["rel"] <= PT_V11_REL_TOL for x in pt_v11), n=len(pt_v11),
            max_rel=max((x["rel"] for x in pt_v11), default=None), mismatches=[x for x in pt_v11 if x["rel"] > PT_V11_REL_TOL][:20],
            what=(f"колонки дисков СТ «за компрессором» итога --pt-thermal (вердикт, центральная оценка, отверстие) = колонки v1.1 того же "
                  f"диска (тот же воздух, другой прогон; до {PT_V11_REL_TOL:g} относительно)"))
        if disc_verdict is not None:
            n_ax = sum(len(r["discs"]) for r in rows)
            gates["disc_verdict_matches"] = dict(
                ok=not dv_bad and dv_n == n_ax, n=dv_n, n_axial=n_ax, mismatches=dv_bad[:20],
                what=("второй способ: проход, ресурс ×2 и запас при 120 % вердикта каждого диска осевой ступени = вердикт дисков "
                      "disc_thermal.py verdict (там же - равновесие disk.py и давление отбора; здесь, как funnel_l2.merge, - не в вердикте)"))
    return rows, gates


def _reld(a, b):
    if a is None or b is None:
        return 0.0 if a is None and b is None else math.inf
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def reason(row, crit=None, vk="v32"):
    """причина отказа v3.2 / v3.3 (или изменения вердикта): какой диск, какой член огибающей, чем отличается от допущения v3.1; точка,
    где решается ресурс (T и Мизес узла члена огибающей и узла допущения 200 K, ресурс «только от температуры» и «только от
    напряжения»); ресурс за данными кривой - «экстраполяция, не расчёт»; v3.3 - ресурс по «минимальной ×2» и типовой"""
    crit = crit or L2.PASS
    L = lm_data()
    out = []
    for f in row[vk]["fails"]:
        if not f.startswith(STRENGTH_FAIL):
            out.append(f"{f} (как в v3.1)")
        elif f.startswith("запас") and row[vk]["burst_by"] not in AXIAL:
            out.append(f"{f}: {row[vk]['burst_by']} (без теплового расчёта, как в v3.1)")
        elif f.startswith("ресурс") and row[vk]["life_by"] not in AXIAL:
            out.append(f"{f}: {row[vk]['life_by']} (без теплового расчёта, как в v3.1)")
    for t, d in row["discs"].items():
        q = d["verdict"]
        if q["pass"] and not q.get("unresolved"):
            continue
        a, c = d["assumed"], d["central"]
        lim = []
        if q["burst_margin_120"] is not None and q["burst_margin_120"] < crit["burst_120_min"]:
            lim.append(f"запас при 120 % {q['burst_margin_120']:.3f} < {crit['burst_120_min']} (решает {q.get('burst_governed_by')})")
        if q["life_local_h"] is not None and (q["life_local_h"] < crit["life_h_min"] or q.get("unresolved")):
            m = q.get("life_governed_by")
            dT = (d.get("rim_vs_assumed_K") or {}).get(member_field(m))
            sign = "<" if q["life_local_h"] < crit["life_h_min"] else ">="
            x2 = (f" по «минимальной ×{q['life_factor']:g}» (типовая {q['life_typical_h']:.0f} ч / {q['life_factor']:g})"
                  if q.get("life_factor") else "")
            lim.append(f"ресурс{x2} {q['life_local_h']:.0f} ч {sign} {crit['life_h_min']:.0f} (решает {m}: {member_what(m, d)}"
                       + (f", обод в среднем сечении {dT:+.1f} K к допущению Tb - {RUNS_RIM_DROP:.0f}" if dT is not None else "") + ")")
            at, aa, sp = q.get("life_at"), a.get("life_at"), d.get("life_split")
            if at:
                lim.append(f"решающий узел r {at['r_mm']:.1f} мм (r/R {at.get('r_over_R', float('nan')):.3f}), z {at['z_mm']:.1f} мм: "
                           f"T {at['T_C']:.1f} °C, Мизес {at['vm_MPa']:.1f} МПа"
                           + (f"; узел допущения 200 K: T {aa['T_C']:.1f} °C, Мизес {aa['vm_MPa']:.1f} МПа" if aa else ""))
            if sp:
                lim.append(f"ресурс от одной температуры {_h(sp['T_only_h'])}, от одного напряжения {_h(sp['S_only_h'])}, от обоих "
                           f"{_h(sp['both_h'])} (допущение 200 K - {_h(sp['assumed_h'])}; сильнее снижает - {sp['larger_factor']})")
            if q.get("life_extrapolated"):
                lim.append(f"ресурс за данными кривой ({q.get('life_extrap_side')}): P {q['life_P']:.0f} при данных {L['P_min']:.1f}-"
                           f"{L['P_max']:.0f} (n = {L['n']}, полоса ×{LM_BAND[0]} от {L['P_lo']:.0f}); порог {crit['life_h_min']:.0f} ч "
                           f"при T узла - P {q['life_P_threshold']:.0f}; экстраполяция, не расчёт - проход диска не решён")
        out.append(f"{t} ({d['kind']}, {d.get('alloy')}, {'охлаждаемый ротор' if d.get('cooled_rotor') else 'ротор без охлаждения'}"
                   + (", блиск" if d.get("blisk") else "") + "): "
                   + "; ".join(lim) + f"; центральная оценка - запас {c['burst_margin_120']:.3f}, ресурс {_h(c['life_local_h'])}"
                   + (f" по «минимальной ×{c['life_factor']:g}»" if c.get("life_factor") else "")
                   + (" (проходит" if c["pass"] else " (не проходит") + (", ресурс за данными кривой)" if c.get("life_extrapolated") else ")")
                   + f"; v3.1 (допущение 200 K) - запас {a['burst_margin_120']:.3f}, ресурс {_h(a['life_local_h'])}"
                   + (" (проходит" if a["pass"] else " (не проходит") + (", ресурс за данными кривой)" if a.get("life_extrapolated") else ")"))
    return out


def _h(x):
    return "бесконечен" if x is None else f"{x:.0f} ч"


# =========================================================================== счётчики, отбор, отверстие
def summarize(rows, l2, rule=None):
    rule = rule or rule_spec("3.2")
    vk, f33 = rule["vk"], rule["version"] == "3.3"
    vc = f"{vk}_central"
    n = len(rows)
    ch = Counter(r["change"] for r in rows)
    disc_lists = {t: [r["discs"][t] for r in rows if t in r["discs"]] for t in AXIAL}
    ids = {t: [f"{r['key']}:{t}" for r in rows if t in r["discs"]] for t in AXIAL}

    def dcount(role):
        return {t: dict(n=len(ds), n_pass=sum(1 for d in ds if d[role]["pass"]),
                        life_h_min=min((d[role]["life_local_h"] for d in ds if d[role]["life_local_h"] is not None), default=None),
                        burst_120_min=min((d[role]["burst_margin_120"] for d in ds if d[role]["burst_margin_120"] is not None), default=None),
                        burst_120_max=max((d[role]["burst_margin_120"] for d in ds if d[role]["burst_margin_120"] is not None), default=None),
                        n_life_extrapolated=sum(1 for d in ds if d[role].get("life_extrapolated")),
                        n_life_band_only=sum(1 for d in ds if d[role].get("life_extrapolated") is False and d[role].get("life_in_data") is False
                                             and d[role]["life_local_h"] is not None),
                        life_h_min_extrapolated=bool(min(((d[role]["life_local_h"], bool(d[role].get("life_extrapolated"))) for d in ds
                                                          if d[role]["life_local_h"] is not None), default=(None, False))[1]),
                        unresolved=[i for i, d in zip(ids[t], ds) if d[role].get("unresolved")])
                for t, ds in disc_lists.items()}

    def dchange(a, b, k):
        c = Counter(_cmp(d[a][k], d[b][k]) for ds in disc_lists.values() for d in ds)
        return dict(ниже=c["ниже"], выше=c["выше"], равно=c["равно"])

    all_d = [(i, d) for t in AXIAL for i, d in zip(ids[t], disc_lists[t])]
    split = [d["life_split"] for _, d in all_d if d.get("life_split") and d["life_split"]["larger_factor"]]
    node = [(d["kind"], (d["verdict"].get("life_at") or {}).get("r_over_R")) for _, d in all_d]
    discs = dict(verdict=dcount("verdict"), central=dcount("central"), assumed=dcount("assumed"), nopurge=dcount("nopurge"),
                 iso=dcount("iso"), bore_verdict=dcount("bore_verdict"), bore_central=dcount("bore_central"),
                 verdict_vs_assumed=dict(life=dchange("assumed", "verdict", "life_local_h"),
                                         burst=dchange("assumed", "verdict", "burst_margin_120"),
                                         what=f"диски осевых ступеней: огибающая v{rule['version']} против допущения 200 K v3.1 (ниже - хуже)"
                                              + (" (v3.3: ресурс огибающей по «минимальной ×2»)" if f33 else "")),
                 members=dict(life=dict(Counter(d["verdict"].get("life_governed_by") for ds in disc_lists.values() for d in ds)),
                              burst=dict(Counter(d["verdict"].get("burst_governed_by") for ds in disc_lists.values() for d in ds))),
                 life_extrapolated_verdict=[i for i, d in all_d if d["verdict"].get("life_extrapolated")],
                 life_band_only_verdict=[i for i, d in all_d if d["verdict"].get("life_extrapolated") is False
                                         and d["verdict"].get("life_in_data") is False and d["verdict"]["life_local_h"] is not None],
                 life_band_what=("life_band_only - точка ресурса вне диапазона точек данных кривой, но в полосе ×0,97…×1,03: флаг "
                                 "strength_l1 экстраполяцией её не считает (как у вердикта v3.1)"),
                 life_split=dict(n=len(split), larger_factor=dict(Counter(x["larger_factor"] for x in split)),
                                 what=("диски, у которых ресурс огибающей ниже допущения 200 K: что сильнее снижает ресурс в решающем узле - "
                                       "температура узла (σ узла допущения) или напряжение узла (T узла допущения); функция life_split")),
                 governing_node=dict(at_rim={k: sum(1 for kk, rr in node if kk == k and rr is not None and rr >= RIM_NODE_FRAC)
                                             for k in sorted({kk for kk, _ in node})},
                                     n={k: sum(1 for kk, _ in node if kk == k) for k in sorted({kk for kk, _ in node})},
                                     r_over_R_min=min((rr for _, rr in node if rr is not None), default=None),
                                     what=f"узел, где решается ресурс огибающей (life_local_at члена, который решает), на ободе - r >= {RIM_NODE_FRAC} R"))
    passed = lambda blk: [r for r in rows if r[blk]["pass"]]                                   # noqa: E731
    l3_32 = l3_select([dict(r, pass_v32=r[vk]["pass"]) for r in rows], "pass_v32")
    l3_31 = l2.get("l3_select") or []
    unchecked = {r["key"] for r in rows if r.get("strength_unchecked")}
    unres = {blk: [r["key"] for r in rows if r[blk].get("status", "решено") != "решено"]
             for blk in ("v31", vk, vc, "nopurge", "isothermal", "bore")}
    l3_c = l3_select([dict(r, p=r[vc]["pass"]) for r in rows], "p")
    l3_n = l3_select([dict(r, p=r["nopurge"]["pass"]) for r in rows], "p")
    l3_u = l3_select([dict(r, p=r[vk]["pass"] or r[vk].get("pass_if_unresolved_pass", False)) for r in rows], "p")
    by = {r["key"]: r for r in rows}
    out = dict(
        n=n, n_pass_v31=sum(1 for r in rows if r["v31"]["pass"]), **{f"n_pass_{vk}": sum(1 for r in rows if r[vk]["pass"])},
        **{f"n_pass_{vc}": len(passed(vc))}, n_pass_nopurge=len(passed("nopurge")),
        n_pass_strength_v31=sum(1 for r in rows if r["v31"]["pass_strength"]),
        **{f"n_pass_strength_{vk}": sum(1 for r in rows if r[vk]["pass_strength"])},
        **{f"n_pass_strength_{vc}": sum(1 for r in rows if r[vc]["pass_strength"])},
        n_pass_strength_nopurge=sum(1 for r in rows if r["nopurge"]["pass_strength"]),
        n_pass_strength_iso=sum(1 for r in rows if r["isothermal"]["pass_strength"]),
        n_pass_strength_bore=sum(1 for r in rows if r["bore"]["pass_strength"]),
        n_pass_what=("n_pass_* - вердикт уровня 2 (прочность и отказы не по прочности - геометрия колеса), как funnel_l2.merge; "
                     "n_pass_strength_* - только прочность; изотермический - с допуском запаса SENS_BURST_TOL"),
        unresolved=dict(unres, what=("варианты, вердикт которых решает ресурс за данными кривой уровня 1 (при обоих исходах таких дисков "
                                     "вердикт разный): вердикт по правилу посчитан, изменение и отбор - условные")),
        changes=dict(хуже=ch["хуже"], лучше=ch["лучше"], без_изменений=ch["без изменений"],
                     worse=[r["key"] for r in rows if r["change"] == "хуже"], better=[r["key"] for r in rows if r["change"] == "лучше"],
                     conditional=[r["key"] for r in rows if r["change_status"] != "решено"],
                     fail_both=[r["key"] for r in rows if not r["v31"]["pass"] and not r[vk]["pass"]],
                     life_min=dict(Counter(r["life_change"] for r in rows)), burst_min=dict(Counter(r["burst_change"] for r in rows)),
                     unchanged_but_life_lower=[r["key"] for r in rows if r["change"] == "без изменений" and r["life_change"] == "ниже"],
                     rule=(f"сумма прячет потерю: хуже/лучше - по вердикту варианта; life_min/burst_min - меньшее по варианту v{rule['version']} "
                           "против v3.1 как записан, на одинаковой точности (колесо с 3 знаками - обе стороны до 3 знаков)"
                           + ("; v3.3: ресурс дисков осевых ступеней - по «минимальной ×2»" if f33 else ""))),
        discs=discs,
        l3={"v31": l3_31, vk: l3_32, "dropped": [k for k in l3_31 if k not in l3_32], "added": [k for k in l3_32 if k not in l3_31],
            "dropped_conditional": [k for k in l3_31 if k not in l3_32 and by[k]["change_status"] != "решено"],
            f"n_{vk}": len(l3_32), "stop_point": len(l3_32) < L3_MIN, "rule": l2.get("l3_rule"),
            f"strength_unchecked_{vk}": [k for k in l3_32 if k in unchecked],
            f"arch_{vk}": dict(Counter(by[k]["arch"] for k in l3_32)),
            f"members_{vk}": [dict(key=k, life_h_min=by[k][vk]["life_h_min"], life_by=by[k][vk]["life_by"],
                                   burst_120_min=by[k][vk]["burst_120_min"], burst_by=by[k][vk]["burst_by"],
                                   nopurge_pass=by[k]["nopurge"]["pass"], nopurge_life_h_min=by[k]["nopurge"]["life_h_min"]) for k in l3_32],
            "sensitivity": dict(central=l3_c, nopurge=l3_n, fail_nopurge=[k for k in l3_32 if not by[k]["nopurge"]["pass"]],
                                unresolved_as_pass=l3_u,
                                what=("отбор тем же правилом, если решение d9 заменить центральной оценкой (central), если d1 - полем без "
                                      f"продувки (nopurge; fail_nopurge - кто из отбора v{rule['version']} без продувки не проходит), если "
                                      "диски «не решено» (ресурс за данными кривой) пройдут (unresolved_as_pass)")),
            "function": "funnel_l2_thermal.l3_select - правило funnel_l2.merge (ворота l3_rule_reproduces_v31)"},
        tie_bolt=dict(n=sum(1 for r in rows if r["tie_bolt"]),
                      stub_end_required=[r["key"] for r in rows if (r.get(f"tie_bolt_{vk}") or {}).get("stub_end_required")],
                      stub_end_required_central=[r["key"] for r in rows if (r.get(f"tie_bolt_{vk}") or {}).get("stub_end_required_central")],
                      unresolved=[r["key"] for r in rows if (r.get(f"tie_bolt_{vk}") or {}).get("unresolved")],
                      v31_stub_end_required=l2.get("tie_bolt", {}).get("stub_end_required"),
                      rule="сборный ротор с осевой турбиной газогенератора: стяжка сквозь диск турбины - колонка robust_bore_purge "
                           "(огибающая с продувкой); не проходит - стяжка должна заканчиваться в цапфе диска (решение 04.12.2026)"),
        construction=dict(verdict_discs=dict(Counter(c for r in rows for c in r["construction"].values())),
                          rotor_join=dict(Counter(r["rotor_join"] for r in rows)),
                          no_axial_gg=[r["key"] for r in rows if "turb_disc" not in r["discs"]],
                          rim_model=[dict(kind=k[0], blisk=k[1], phi_att=k[2], rim=k[3], n=nn) for k, nn in sorted(
                              Counter((d["kind"], d.get("blisk"), d.get("phi_att"), d.get("rim_model")) for _, d in all_d).items(), key=str)]))
    if f33:
        l3_v32 = l3_select([dict(r, p=r["v32"]["pass"]) for r in rows], "p")
        l3_t = l3_select([dict(r, p=r["v33_typical"]["pass"]) for r in rows], "p")
        l3_a = l3_select([dict(r, p=r["all_x2"]["pass"]) for r in rows], "p")
        cv = Counter(r["change_vs_v32"] for r in rows)
        out.update(
            n_pass_v32=sum(1 for r in rows if r["v32"]["pass"]), n_pass_v33_typical=sum(1 for r in rows if r["v33_typical"]["pass"]),
            n_pass_all_x2=sum(1 for r in rows if r["all_x2"]["pass"]),
            n_pass_strength_all_x2=sum(1 for r in rows if r["all_x2"]["pass_strength"]),
            changes_vs_v32=dict(хуже=cv["хуже"], лучше=cv["лучше"], без_изменений=cv["без изменений"],
                                worse=[r["key"] for r in rows if r["change_vs_v32"] == "хуже"],
                                better=[r["key"] for r in rows if r["change_vs_v32"] == "лучше"],
                                rule="v3.2 (пересчёт этим кодом, строки rows[].v32) -> v3.3 по вердикту варианта"),
            pt_construction_v31=dict(Counter(r["modeled_v31"]["verdict"].get("pt_disc", "-").split(",")[0] for r in rows)))
        out["l3"].update(v32=l3_v32, dropped_vs_v32=[k for k in l3_v32 if k not in l3_32], added_vs_v32=[k for k in l3_32 if k not in l3_v32])
        out["l3"]["sensitivity"].update(
            typical=l3_t, all_x2=l3_a,
            what_v33=("typical - отбор, если вердикт дисков v3.3 считать по типовой кривой (без ×2, до решения d13); all_x2 - если ×2 "
                      "применить и к колёсам без теплового расчёта (ресурс итога v3.1 / 2)"))
    return out


def bore_columns(thermal):
    """запас при 120 % дисков с отверстием по всем колонкам *bore* итога теплового расчёта: наименьший и наибольший по виду диска"""
    out = {}
    for x in thermal["discs"]:
        for col, m in (x.get("mech") or {}).items():
            if "bore" in col and m.get("burst_margin_120") is not None:
                out.setdefault(x["kind"], {}).setdefault(col, []).append(m["burst_margin_120"])
    return {k: {c: dict(n=len(v), burst_120_min=min(v), burst_120_max=max(v)) for c, v in sorted(cs.items())} for k, cs in sorted(out.items())}


# =========================================================================== следствия: ротор без сквозной стяжки, продувка
def _git_head(path, repo=None):
    """зафиксированная версия файла: (коммит HEAD, байты) или (None, None) - нет git, файла нет в HEAD"""
    repo = repo or REPO
    rel = os.path.relpath(os.path.abspath(path), repo).replace(os.sep, "/")
    try:
        commit = subprocess.run(["git", "-C", repo, "rev-parse", "--short", "HEAD"], capture_output=True, text=True, check=True,
                                timeout=30).stdout.strip()
        blob = subprocess.run(["git", "-C", repo, "show", f"HEAD:{rel}"], capture_output=True, check=True, timeout=30).stdout
        return commit, blob
    except (OSError, subprocess.SubprocessError):
        return None, None


def _hits(text, pattern, max_hits):
    hits = []
    for i, line in enumerate(text.splitlines(), 1):
        if re.search(pattern, line):
            hits.append(dict(line=i, text=line.strip()[:240]))
            if len(hits) >= max_hits:
                break
    return hits


def grep_src(path, pattern, max_hits=3, repo=None):
    """строки исходника по регулярному выражению: номер, текст, sha256. Читается зафиксированная версия (git HEAD) - рабочую копию
    может править другой поток; отличается ли рабочая копия и совпадают ли в ней найденные строки - working_copy_*. Файла нет в
    HEAD (или нет git) - рабочая копия с пометкой; working_copy_same_text - те же строки (номера могут сдвинуться - working_copy_lines)"""
    repo = repo or REPO
    a = os.path.abspath(path)
    rel = os.path.relpath(a, repo).replace(os.sep, "/") if a.startswith(os.path.abspath(repo) + os.sep) else os.path.basename(path)
    commit, blob = _git_head(a, repo)
    wc = open(a, "rb").read() if os.path.exists(a) else None
    if blob is None and wc is None:
        return dict(file=rel, found=False, version="нет файла")
    src = blob if blob is not None else wc
    hits = _hits(src.decode("utf-8"), pattern, max_hits)
    out = dict(file=rel, version=f"git HEAD {commit}" if blob is not None else "рабочая копия (в HEAD файла нет)",
               sha256=hashlib.sha256(src).hexdigest(), pattern=pattern, found=bool(hits), hits=hits)
    if blob is not None:
        out["working_copy_differs"] = wc is not None and wc != blob
        if out["working_copy_differs"]:
            out["working_copy_sha256"] = hashlib.sha256(wc).hexdigest()
            wh = _hits(wc.decode("utf-8"), pattern, max_hits)
            out["working_copy_same_text"] = [h["text"] for h in wh] == [h["text"] for h in hits]
            out["working_copy_lines"] = [h["line"] for h in wh]
    return out


def purge_fraction(discs_th, cores):
    """доля воздуха продувки сверх охлаждения ротора по граничным условиям прогона (bc.purge): у охлаждаемого ротора расход на грань
    F1 - охлаждение лопаток (в цикле - x_rot), сверх него - грань F3; у неохлаждаемого и у силовой турбины - весь расход. Доля
    от G двигателя: диски газогенератора - на ядро (у каждого ядра свои), силовая турбина - одна на двигатель (G_core / cores)"""
    gg, pt = 0.0, 0.0
    for x in discs_th:
        b = (x.get("bc") or {}).get("purge") or {}
        G = float(b["G_core"])
        extra = float(b["m_face_F3_kg_s"]) if b.get("cooled_rotor") else float(b["m_total_kg_s"])
        if x["kind"] == "turb":
            gg += extra / G
        else:
            pt += extra / G / max(int(cores), 1)
    return dict(x_gg=gg, x_pt=pt, x_purge=gg + pt)


def purge_loss_formula(eta, w_c, w_net, m_c, x_p):
    """оценка потери КПД (абсолютная, в долях) от воздуха x_p (доля G), отобранного за компрессором и не дающего работы в турбинах
    («потерянный» воздух, как утечка x_leak цикла): при T41 = const расход через турбины и топливо уменьшаются на x_p, работа
    сжатия - нет, поэтому Δw_net ≈ -x_p·(w_net + w_c), ΔQ/Q ≈ -x_p/m_c и Δη/η = Δw/w - ΔQ/Q ≈ -x_p·(w_c/w_net)/m_c (первый
    порядок, m_t ≈ m_c). Δη ≈ -η·x_p·(w_c/w_net)/m_c. Возврат воздуха перед силовой турбиной (как охлаждение ротора x_rot) теряет
    меньше - нижняя граница по gtu_cycle.cycle (cycle_check)"""
    return -eta * x_p * (w_c / w_net) / m_c


def cycle_check(points, dx=DX_CYCLE):
    """сверка формулы с gtu_cycle.cycle (Cantera): база, +dx потерянного воздуха (x_leak), +dx с возвратом перед силовой турбиной
    (x_rot); точки - (π, T41, x_ngv, x_rot, x_leak, КПД). Время - около 1 с на вызов"""
    if GTU not in sys.path:
        sys.path.insert(0, GTU)
    from gtu_cycle import cycle                       # noqa: E402
    out = []
    for p in points:
        kw = dict(eta_pc=p["eta_pc"], eta_pt_gg=p["eta_pt_gg"], eta_pt_pt=p["eta_pt_pt"], x_ngv=p["x_ngv"])
        b = cycle(p["pi"], p["T41_C"], x_rot=p["x_rot"], x_leak=p["x_leak"], **kw)
        lo = cycle(p["pi"], p["T41_C"], x_rot=p["x_rot"], x_leak=p["x_leak"] + dx, **kw)
        rg = cycle(p["pi"], p["T41_C"], x_rot=p["x_rot"] + dx, x_leak=p["x_leak"], **kw)
        m_c = 1.0 - p["x_ngv"] - p["x_rot"] - p["x_leak"]
        f = purge_loss_formula(b["eff"], b["wc_kJkg"], b["sp_work_kJkg"], m_c, dx)
        out.append(dict(point=p, eta_pct=round(b["eff"] * 100, 3), w_c_kJkg=round(b["wc_kJkg"], 2), w_net_kJkg=round(b["sp_work_kJkg"], 2),
                        m_c=round(m_c, 4), d_eta_pp_per_pct_lost=round((lo["eff"] - b["eff"]) * 100 / (dx * 100), 4),
                        d_eta_pp_per_pct_before_pt=round((rg["eff"] - b["eff"]) * 100 / (dx * 100), 4),
                        d_eta_pp_per_pct_formula=round(f * 100 / (dx * 100), 4),
                        formula_vs_cycle_rel=round(f / (lo["eff"] - b["eff"]) - 1.0, 4)))
    return out


def _interp(x, xs, ys):
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    for (x0, y0), (x1, y1) in zip(zip(xs, ys), zip(xs[1:], ys[1:])):
        if x0 <= x <= x1:
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    return ys[-1]


PURGE_NOT_IN_CYCLE = ("продувка дисков отдельной статьёй в цикле воронки и процесса не учтена: в цикле - утечка xl = 0,015 (+0,01 у "
                      "кластера), охлаждение соплового аппарата и ротора по классу (make_model.COOL_AIR); входит ли продувка в xl, "
                      "основанием xl не сказано - оценка ниже - для продувки сверх xl")


def purge_cycle_verdict(terms):
    """вывод по строкам исходников (purge_terms_in_cycle, git HEAD): слово продувки в цикле воронки (funnel_space.py) или в gtu_cycle.py -
    «проверить вручную»; только в блоках процесса (process/blocks) - в процессе продувка есть, в цикле воронки нет (оценка ниже - для
    цикла воронки); нигде - не учтена"""
    in_funnel = bool(terms["funnel_space"]["found"] or terms["gtu_cycle"]["found"])
    in_process = any(x["found"] for x in terms["process_blocks"])
    if in_funnel:
        v = ("в исходниках цикла воронки (funnel_space.py) или gtu_cycle.py найдено слово продувки - проверить вручную "
             "(purge_terms_in_cycle)")
    elif in_process:
        v = ("продувка дисков отдельной статьёй в цикле воронки (funnel_space.py) и в gtu_cycle.py не учтена (слова продувки в них нет): "
             "в цикле - утечка xl = 0,015 (+0,01 у кластера), охлаждение соплового аппарата и ротора по классу (make_model.COOL_AIR); "
             "входит ли продувка в xl, основанием xl не сказано - оценка ниже - для продувки сверх xl в цикле воронки. В блоках "
             "процесса (process/blocks) продувка есть отдельной статьёй - строки purge_terms_in_cycle.process_blocks")
    else:
        v = PURGE_NOT_IN_CYCLE
    return dict(in_funnel_cycle=in_funnel, in_process=in_process, verdict=v)


def purge_block(rows, thermal, top50, cycle=True):
    """продувка полостей: доля воздуха по граничным условиям прогона, учёт в цикле (строки исходников), потеря КПД - оценка"""
    th = {}
    for x in thermal["discs"]:
        th.setdefault(x["variant"], []).append(x)
    sel = {f"r{int(v['div_rank']):02d}_j{v['j']}": v for v in (top50 or {}).get("selected", [])}
    per = []
    for r in rows:
        v = sel.get(r["key"])
        cores = int(v["concept"].get("cores") or 1) if v else 1
        pf = purge_fraction(th.get(r["key"], []), cores)
        per.append(dict(key=r["key"], cores=cores, cool=(v or {}).get("concept", {}).get("cool"), pi=(v or {}).get("pi"),
                        t41_C=(v or {}).get("t41_C"), eta_th_shaft_pct=(v or {}).get("eta_th_shaft_pct"),
                        x_gg=round(pf["x_gg"], 5), x_pt=round(pf["x_pt"], 5), x_purge=round(pf["x_purge"], 5),
                        nopurge_life_h_min=r["nopurge"]["life_h_min"], nopurge_pass=r["nopurge"]["pass"]))
    flows = Counter()
    for x in thermal["discs"]:
        b = (x.get("bc") or {}).get("purge") or {}
        G = float(b["G_core"])
        if b.get("cooled_rotor"):
            flows[("F3 (сверх охлаждения ротора)", round(float(b["m_face_F3_kg_s"]) / G, 5))] += 1
        else:
            flows[(f"{x['kind']}: две грани", round(float(b["m_total_kg_s"]) / G, 5))] += 1
    src = dict(
        purge_default=grep_src(os.path.join(GTU, "platform", "fea", "disc_thermal.py"), r"^PURGE_DEFAULT\s*="),
        leak_nopurge=grep_src(os.path.join(GTU, "platform", "fea", "disc_thermal.py"), r"^LEAK_NOPURGE\s*="),
        funnel_cycle_leak=grep_src(os.path.join(HERE, "funnel_space.py"), r"xl = 0\.015"),
        funnel_cycle_doc=grep_src(os.path.join(HERE, "funnel_space.py"), r"охлаждение ротора - после турбины"),
        process_cycle_leak=grep_src(os.path.join(GTU, "process", "blocks", "evaluator.py"), r"xl=0\.015"),
        gtu_cycle_leak=grep_src(os.path.join(GTU, "gtu_cycle.py"), r"x_leak=0\.015"),
        cool_air=grep_src(os.path.join(HERE, "make_model.py"), r"^COOL_AIR = "),
        purge_terms_in_cycle=dict(funnel_space=grep_src(os.path.join(HERE, "funnel_space.py"), r"(?i)purge|продув"),
                                  process_blocks=[grep_src(os.path.join(GTU, "process", "blocks", f), r"(?i)purge|продув")
                                                  for f in ("evaluator.py", "chain.py", "turbine.py")],
                                  gtu_cycle=grep_src(os.path.join(GTU, "gtu_cycle.py"), r"(?i)purge|продув")))
    pv = purge_cycle_verdict(src["purge_terms_in_cycle"])
    found_purge = pv["in_funnel_cycle"] or pv["in_process"]
    xs = [p["x_purge"] for p in per if p["x_purge"] > 0]
    out = dict(
        flows_by_bc=[dict(where=k[0], fraction_of_G_core=k[1], n_discs=n) for k, n in sorted(flows.items())],
        x_purge_range=[min(xs), max(xs)] if xs else None, by_variant=per,
        cycle_accounting=dict(
            purge_term_found=found_purge, purge_in_funnel_cycle=pv["in_funnel_cycle"], purge_in_process=pv["in_process"],
            verdict=pv["verdict"], sources=src),
        formula=dict(text="Δη ≈ -η·x_p·(w_c/w_net)/m_c (воздух x_p не работает в турбинах; первый порядок; T41 = const)",
                     doc="funnel_l2_thermal.purge_loss_formula", status="оценка"))
    if cycle and per:
        pis = sorted(p["pi"] for p in per if p["pi"])
        t41 = sorted(p["t41_C"] for p in per if p["t41_C"])
        mid = lambda s: s[len(s) // 2]                     # noqa: E731
        xn, xr = L2.ST.MK.COOL_AIR["K"]
        base = dict(T41_C=round(mid(t41), 1), x_ngv=xn, x_rot=xr, x_leak=0.015, eta_pc=0.86, eta_pt_gg=0.865, eta_pt_pt=0.885)
        pts = [dict(base, pi=round(x, 3)) for x in (pis[0], mid(pis), pis[-1])]
        cc = cycle_check(pts)
        out["cycle_check"] = dict(points=cc, basis=("gtu_cycle.cycle: π - наименьшая, срединная, наибольшая у 50 вариантов; T41 - "
                                                    "срединная; класс K (make_model.COOL_AIR), x_leak 0,015; КПД узлов - как "
                                                    "funnel_space.cross_check (0,86 / 0,865 / 0,885); без рекуператора"))
        xp_pi = [c["point"]["pi"] for c in cc]
        for p in per:
            if p["pi"] is None or p["eta_th_shaft_pct"] is None:
                continue
            k_lost = _interp(p["pi"], xp_pi, [c["d_eta_pp_per_pct_lost"] / c["eta_pct"] for c in cc])
            k_pt = _interp(p["pi"], xp_pi, [c["d_eta_pp_per_pct_before_pt"] / c["eta_pct"] for c in cc])
            p["d_eta_pp_lost"] = round(p["eta_th_shaft_pct"] * k_lost * p["x_purge"] * 100, 3)
            p["d_eta_pp_before_pt"] = round(p["eta_th_shaft_pct"] * k_pt * p["x_purge"] * 100, 3)
        dl = [p["d_eta_pp_lost"] for p in per if "d_eta_pp_lost" in p]
        dp = [p["d_eta_pp_before_pt"] for p in per if "d_eta_pp_before_pt" in p]
        out["d_eta_pp"] = dict(lost=[min(dl), max(dl)], before_pt=[min(dp), max(dp)],
                               what=("оценка потери КПД двигателя (п. п.) от продувки сверх xl: «lost» - воздух потерян (верхняя "
                                     "оценка: продувка силовой турбины входит в тракт за её 1-й ступенью), «before_pt» - возврат перед "
                                     "силовой турбиной (нижняя); относительная чувствительность Δη/η на 1 % G - из cycle_check, "
                                     "интерполяция по π; рекуператор не учтён"))
    return out


def rotor_block(rows, summ, top50, thermal=None):
    """ротор без сквозной стяжки: что не проходит с отверстием, сколько сборных роторов это задевает, что считает модель деталей,
    какие гены процесса есть, варианты стыка"""
    sel = {f"r{int(v['div_rank']):02d}_j{v['j']}": v for v in (top50 or {}).get("selected", [])}
    nt = Counter()
    npt = Counter()
    for r in rows:
        c = (sel.get(r["key"]) or {}).get("concept") or {}
        if r["tie_bolt"]:
            nt[int(c.get("nt") or 0)] += 1
        if c:
            npt[int(c.get("npt") or 0)] += 1
    d = summ["discs"]
    pm = os.path.join(HERE, "parts_model.py")
    ps = os.path.join(GTU, "process", "process_space.py")
    genes = {g: grep_src(ps, rf'dict\(id="{g}"', 1) for g in ("join", "conn", "support", "mount")}
    tie_gene = grep_src(ps, r"(?i)стяж|hirth|curvic|шлиц|tie_bolt")
    concept_keys = sorted({k for v in (top50 or {}).get("selected", []) for k in (v.get("concept") or {})})
    concept_tie = [k for k in concept_keys if re.search(r"(?i)tie|bolt|стяж|hirth|curvic", k)]
    pm_rules = dict(gg=grep_src(pm, r"стяжной болт", 2), pt=grep_src(pm, r"стяжка при 2 ступенях", 1))
    incompat = []
    if d["bore_verdict"]["turb_disc"]["n_pass"] == 0 and nt.get(2):
        incompat.append(dict(
            where="parts_model.count, ротор газогенератора «сборный»",
            what=(f"модель деталей считает одну центральную стяжку (стяжной болт + гайка) и ни одного стыка между дисками турбины; у "
                  f"{nt[2]} сборных роторов с осевой турбиной газогенератора две ступени (nt = 2): стяжка, заканчивающаяся в цапфе "
                  "диска турбины (решение 04.12.2026), не держит второй диск, а стяжка сквозь первый диск - отверстие, которое не "
                  f"проходит ни в одной колонке (огибающая {d['bore_verdict']['turb_disc']['n_pass']}/{d['bore_verdict']['turb_disc']['n']}, "
                  f"центральная {d['bore_central']['turb_disc']['n_pass']}/{d['bore_central']['turb_disc']['n']}): нужен свой стык диск - диск "
                  "(в модели деталей его нет) или неразъёмный барабан"),
            n_variants=nt[2]))
    if npt.get(2) and d["bore_verdict"]["pt_disc"]["n_pass"] < d["bore_verdict"]["pt_disc"]["n"]:
        incompat.append(dict(
            where="parts_model.count, силовая турбина",
            what=(f"«стяжка при 2 ступенях» - у всех {npt[2]} вариантов с двумя ступенями силовой турбины; стяжка сквозь диск силовой "
                  f"турбины (отверстие 0,2 R) проходит у {d['bore_verdict']['pt_disc']['n_pass']} из {d['bore_verdict']['pt_disc']['n']} по "
                  f"огибающей и у {d['bore_central']['pt_disc']['n_pass']} из {d['bore_central']['pt_disc']['n']} по центральной оценке; "
                  f"проход или отказ решает ресурс за данными кривой (не решено) у {len(d['bore_verdict']['pt_disc']['unresolved'])} и "
                  f"{len(d['bore_central']['pt_disc']['unresolved'])} дисков соответственно, ресурс за данными у "
                  f"{d['bore_verdict']['pt_disc']['n_life_extrapolated']} и {d['bore_central']['pt_disc']['n_life_extrapolated']}"),
            unresolved_verdict=d["bore_verdict"]["pt_disc"]["unresolved"], unresolved_central=d["bore_central"]["pt_disc"]["unresolved"],
            n_variants=npt[2]))
    if not tie_gene["found"] and not concept_tie:
        wc_only = [g for g in ("conn", "support", "mount") if not genes[g]["found"] and genes[g].get("working_copy_lines")]
        in_head = [g for g in ("conn", "support", "mount") if genes[g]["found"]]
        wc_tie = "пуст и в рабочей копии" if tie_gene.get("working_copy_same_text", True) else "в рабочей копии не пуст - проверить"
        incompat.append(dict(where="process_space.GENES, funnel concept",
                             what=(f"ген join ({genes['join'].get('version')}) различает только «сборный / сварка / заодно»; вида стыка "
                                   "сборного ротора (центральная стяжка или торцевые шлицы с периферийными болтами) нет ни в процессе, ни "
                                   "в воронке - сборный ротор декодируется в центральную стяжку модели деталей; поиск "
                                   f"«{tie_gene.get('pattern')}» по process_space.py пуст ({tie_gene.get('version')}), {wc_tie}"
                                   + (f"; гены {', '.join(in_head)} есть в зафиксированной версии - проверить, не вид ли это стыка ротора"
                                      if in_head else "")
                                   + (f"; гены {', '.join(wc_only)} есть только в рабочей копии другого потока (не зафиксированы): по их "
                                      "описаниям это фланцы корпусов, расположение опор турбины и крепление модуля, вида стыка ротора "
                                      "среди них нет" if wc_only else "")),
                             genes_working_copy_only=wc_only))
    options = [
        dict(id="hirth_curvic_peripheral", what="торцевые шлицы Hirth или curvic + кольцо периферийных болтов на фланцах дисков (вне ступицы)",
             parts=("Δдеталей ≈ 2·n_b·n_стыков - 2 (болт и гайка на отверстие; минус центральная стяжка и её гайка); n_b - число болтов "
                    "стыка, в модели не задано; у ГГ при nt = 2 - стыки вал - диск 1 и диск 1 - диск 2, у СТ при npt = 2 - так же"),
             simplicity="разборный (замена диска, ремонт), центрирование шлицами; больше крепежа и операций сборки; отверстия болтов во "
                        "фланце - свои концентраторы (на уровне 2 не считались)",
             model_effect="parts_model: + крепёж, + отдельные фланцы не нужны при фланцах заодно с диском"),
        dict(id="friction_weld", what="сварка трением (инерционная) дисков в барабан, стяжка - только через холодную часть",
             parts="Δдеталей = -1 на стык (два диска - одна деталь), + 1 шов, крепежа нет",
             simplicity="меньше деталей и крепежа; неразборный (замена диска - замена барабана); свариваемость литых сплавов с высокой "
                        "долей γ' (CM247LC, K418) и пар разных сплавов - не проверена (по памяти - ограничена), нужен контроль шва",
             model_effect="уже есть как rotor_join «сварка» (две заготовки: компрессор и турбина) - 9 вариантов"),
        dict(id="monoblock", what="моноблок: двухступенчатая турбина (блиски) или весь ротор одной отливкой",
             parts="Δдеталей = -(число дисков - 1), крепежа нет",
             simplicity="наименьшее число деталей; только блиск (сплав диска = сплав колеса), с вставными лопатками (диски СТ IN718) - нет; "
                        "брак отливки - брак ротора",
             model_effect="уже есть как rotor_join «заодно» - 8 вариантов"),
        dict(id="bore_with_boss", what="отверстие с бобышкой (утолщение ступицы) под центральную стяжку",
             parts="Δдеталей = 0", simplicity="прибавка массы диска; на уровне 2 не считалась (диски *_bore - профиль уровня 1 без бобышки)",
             model_effect="нужен перерасчёт профиля диска с бобышкой (уровень 3)")]
    return dict(
        bore_numbers=dict(turb=dict(verdict=d["bore_verdict"]["turb_disc"], central=d["bore_central"]["turb_disc"]),
                          pt=dict(verdict=d["bore_verdict"]["pt_disc"], central=d["bore_central"]["pt_disc"]),
                          variants_all_bored_pass=summ["n_pass_strength_bore"],
                          all_bore_columns=bore_columns(thermal) if thermal else None),
        tie_bolt_variants=dict(n=summ["tie_bolt"]["n"], nt=dict(nt), stub_end_required=len(summ["tie_bolt"]["stub_end_required"])),
        npt=dict(npt), parts_model_rules=pm_rules, process_genes=genes, process_tie_gene=tie_gene,
        funnel_concept=dict(keys=concept_keys, tie_keys=concept_tie, rotor_join=dict(summ["construction"]["rotor_join"])),
        modeled_discs=("уровни 1-2 считают один диск на турбину (strength_l1.disc_axial: T лопатки 1-й ступени - самой горячей, масса "
                       "лопаток / nt): второй диск турбины газогенератора и силовой турбины отдельно не проверялся"),
        incompatibilities=incompat, options=options,
        status="оценка; варианты стыка - без расчёта (числа деталей - формулы, n_b не задано)")


# =========================================================================== итог
KIND_RU = {"turb": "турбина газогенератора", "pt": "силовая турбина"}


def _fmt(x, nd=3):
    return f"{x:.{nd}f}".replace(".", ",")


def limitations(summ, gates, thermal=None, rule=None):
    """ограничения итога - тексты с числами из этого же итога"""
    rule = rule or rule_spec("3.2")
    d = summ["discs"]
    L = lm_data()
    rim = "; ".join(f"{KIND_RU.get(m['kind'], m['kind'])} ({m['n']}): {m['rim']}" for m in summ["construction"]["rim_model"])
    gn = d["governing_node"]
    sp = d["life_split"]
    ext = d["life_extrapolated_verdict"]
    sens = gates.get("sens_columns_match_v31", {})
    out = [
        "поле температур - оценка disc_thermal v1.1: теплоотдача граней - корреляции свободного диска и закрутки ядра по памяти "
        "(источники - sources итога теплового расчёта, статусы «по памяти» и «по выдержке поиска»), статора и зазора в модели нет",
        f"модель обода - без источника: {rim}; член огибающей rimhi - у ёлочного замка φ 0,5, у блиска (φ = 1) - h боковых граней ребра "
        f"× 0,5. Ресурс огибающей решается в узле на ободе (r >= {RIM_NODE_FRAC} R) у {sum(gn['at_rim'].values())} из "
        f"{sum(gn['n'].values())} дисков - на стыке с ребром модели обода; поэтому вердикт - огибающая d9",
        f"ресурс в решающем узле падает и от температуры узла, и от напряжения в нём (поле обод - ступица круче допущения 200 K: "
        f"Мизес при той же нагрузке другой): из {sp['n']} дисков, где ресурс огибающей ниже допущения, сильнее снижает температура у "
        f"{sp['larger_factor'].get('температура', 0)}, напряжение у {sp['larger_factor'].get('напряжение', 0)} (rows[].discs[].life_split)",
        f"ресурс - кривая уровня 1 ({L['curve']}; n = {L['n']}, P данных {L['P_min']:.1f}-{L['P_max']:.1f}, признак экстраполяции - вне "
        f"полосы ×{LM_BAND[0]}…×{LM_BAND[1]}). Дисков, у которых решающий ресурс огибающей за данными кривой, - {len(ext)}"
        + (f": {', '.join(ext)}" if ext else "") + "; такой проход или отказ - «не решено» (unresolved), вердикт варианта - при обоих "
        f"исходах (status), изменение и выбытие из отбора - условные. Ещё у {len(d['life_band_only_verdict'])} дисков точка ресурса огибающей "
        f"вне диапазона точек данных, но в полосе ×{LM_BAND[0]}…×{LM_BAND[1]} (summary.discs.life_band_only_verdict; у допущения 200 K таких "
        f"{sum(x['n_life_band_only'] for x in d['assumed'].values())}). Признак пересчитан по life_local_at: в итоге теплового расчёта и "
        "в итоге v3.1 его нет; у колёс без теплового расчёта он не записан - не проверен",
        f"rows[].isothermal - пересчёт теплового прогона (iso_solid), не итог v3.1: у {sens.get('n_differ_beyond_rounding', 0)} "
        f"значений пересчёт отличается от v3.1 сверх округления 3 знаков, не больше {sens.get('max_rel', 0.0):.1e} относительно "
        "(ворота sens_columns_match_v31); на пороги не влияет",
        "решения d1 (вердикт по полю с продувкой), d9 (огибающая) и d10 (весь воздух охлаждения ротора по грани F1) приняты за владельца "
        "04.12.2026 - на подтверждение окном; как они меняют отбор - summary.l3.sensitivity",
        "колёса компрессора и радиальной турбины - поле уровня 1, тепловой расчёт не делался (d6); их запас и ресурс - итог v3.1 (3 знака; "
        "у колеса, которое решает меньшее по варианту в v3.1, - полная точность rows[].burst_120_min / life_h_min)",
        "продувка: доля - нижняя граница 0,5 % G (d2); подсоса газа в модели нет; потеря КПД - оценка первого порядка без рекуператора"]
    bc = bore_columns(thermal).get("turb") if thermal else None
    if bc:
        mins = sorted((v["burst_120_min"], c) for c, v in bc.items())
        rb = bc.get(COLS["bore"]["verdict"])
        out.append(f"диск турбины газогенератора с отверстием 0,2 R: запас при 120 % по колонке вердикта {COLS['bore']['verdict']} - "
                   f"{_fmt(rb['burst_120_min'])}-{_fmt(rb['burst_120_max'])}; наименьший по каждой из {len(bc)} колонок с отверстием - от "
                   f"{_fmt(mins[0][0])} ({mins[0][1]}) до {_fmt(mins[-1][0])} ({mins[-1][1]}) - разброс минимумов колонок, а не диапазон "
                   "вердикта")
    if rule["version"] == "3.3":
        g = gates.get("pt_exit_matches_v11", {})
        out += [
            f"v3.3: вердикт дисков осевых ступеней - кривая «минимальная ×{rule['factor']:g}» (решение 04.12.2026, второе окно, d13 закрыт): "
            "множитель по одной точке AMS 5391 литого IN-713C (2,007, округлён до 2,0; чувствительность вердикта дисков к множителю - "
            "summary.factor_sens файла вердикта дисков); кривой IN718 в сессии нет; колёса без "
            f"теплового расчёта - как v3.1 (×2 к ним - чувствительность rows[].all_x2: проходят {summ.get('n_pass_all_x2')} из {summ['n']})",
            "v3.3: диск силовой турбины - сплошной, воздух за компрессором (d14; d12 «отбор за 1-й ступенью» для дисков СТ отменено): "
            f"колонки *_exit прогона {PT_RUN_ID} совпадают с v1.1 того же диска (ворота pt_exit_matches_v11: {g.get('n')} колонок, "
            f"наибольшая разница {g.get('max_rel')}); тип диска СТ в заданиях L2 (v3.1) - {summ.get('pt_construction_v31')}; без "
            "продувки и изотермический - итог v1.1 (тот же воздух)",
            "v3.3: признак экстраполяции кривой - точка кривой уровня 1 в узле (от множителя ×2 не зависит); проход по ×2 решается "
            "ресурсом по типовой кривой >= 50 000 ч - P порога в итоге (life_P_threshold) - при 50 000 ч"]
    return out


def provenance(l2_p, cases_p, th_p, top_p, thermal, l2, cases, run_id=RUN_ID):
    sha_cases = _sha(cases_p)
    run_dirs = sorted({i["file"].split("/")[0] for i in thermal.get("inputs", [])})
    code_run = [i.get("code_sha256") for i in thermal.get("inputs", [])]
    gates = dict(
        cases_same=dict(ok=thermal.get("cases_sha256") == sha_cases == (l2.get("inputs") or [{}])[0].get("sha256"),
                        thermal=thermal.get("cases_sha256"), cases=sha_cases, l2_v31=(l2.get("inputs") or [{}])[0].get("sha256")),
        top50_same=dict(ok=all(i.get("top50_sha256") == (cases.get("input") or {}).get("sha256") for i in thermal.get("inputs", []))
                        and (top_p is None or _sha(top_p) == (cases.get("input") or {}).get("sha256")),
                        cases_input=(cases.get("input") or {}).get("sha256"), top50=_sha(top_p) if top_p else None),
        thermal_complete=dict(ok=bool((thermal.get("completeness") or {}).get("ok")) and
                              (thermal.get("completeness") or {}).get("got") == (thermal.get("completeness") or {}).get("expected"),
                              completeness=thermal.get("completeness")),
        run_id=dict(ok=run_dirs == [run_id], dirs=run_dirs, expected=run_id),
        run_code_one=dict(ok=len({json.dumps(c, sort_keys=True) for c in code_run}) == 1, n_variants=len({json.dumps(c, sort_keys=True) for c in code_run})))
    src = dict(
        thermal=dict(file=_rel(th_p), sha256=_sha(th_p), run_id=run_id, commit=RUN_COMMIT, module=thermal.get("module"),
                     version=thermal.get("version"), code_sha256_run=code_run[0] if code_run else None, date=thermal.get("date")),
        l2_v31=dict(file=_rel(l2_p), sha256=_sha(l2_p), code_sha256=l2.get("code_sha256"), date=l2.get("date"), dirs=(l2.get("inputs") or [{}])[0].get("dirs")),
        cases=dict(file=_rel(cases_p), sha256=sha_cases),
        top50=dict(file=_rel(top_p), sha256=_sha(top_p)) if top_p else None)
    return src, gates


def provenance_pt(pt_p, pt, cases_p, cases, dv_p=None, dv=None, run_id=PT_RUN_ID):
    """v3.3: ворота и источник итога дисков СТ (--pt-thermal) и вердикта дисков (--disc-verdict)"""
    sha_cases = _sha(cases_p)
    run_dirs = sorted({i["file"].split("/")[0] for i in pt.get("inputs", [])})
    code_run = [i.get("code_sha256") for i in pt.get("inputs", [])]
    comp = pt.get("completeness") or {}
    n_pt = sum(1 for v in cases["variants"] for d in v["disks"] if d["id"].endswith(":pt_disc"))
    gates = dict(
        pt_cases_same=dict(ok=pt.get("cases_sha256") == sha_cases, pt=pt.get("cases_sha256"), cases=sha_cases),
        pt_top50_same=dict(ok=bool(pt.get("inputs")) and all(i.get("top50_sha256") == (cases.get("input") or {}).get("sha256")
                                                             for i in pt.get("inputs", [])),
                           cases_input=(cases.get("input") or {}).get("sha256")),
        pt_complete=dict(ok=bool(comp.get("ok")) and comp.get("got") == comp.get("expected") == n_pt, completeness=comp, n_pt_cases=n_pt),
        pt_run_id=dict(ok=run_dirs == [run_id], dirs=run_dirs, expected=run_id),
        pt_run_code_one=dict(ok=len({json.dumps(c, sort_keys=True) for c in code_run}) == 1,
                             n_variants=len({json.dumps(c, sort_keys=True) for c in code_run})),
        pt_air_column=dict(ok=all(((x.get("bleed_alt") or {}).get("exit") or {}).get("computed") or
                                  (x.get("bleed") or {}).get("source") == "exit" for x in pt.get("discs", [])),
                           what="у каждого диска СТ есть колонки воздуха «за компрессором» (основные или чувствительности)"))
    src = dict(pt_thermal=dict(file=_rel(pt_p), sha256=_sha(pt_p), run_id=run_id, module=pt.get("module"), version=pt.get("version"),
                               config=pt.get("config"), code_sha256_run=code_run[0] if code_run else None, date=pt.get("date")))
    if dv is not None:
        ins = dv.get("inputs") or {}
        gates["disc_verdict_inputs"] = dict(
            ok=(ins.get("pt") or {}).get("sha256") == _sha(pt_p) and (ins.get("cases") or {}).get("sha256") == sha_cases
            and bool((dv.get("completeness") or {}).get("ok")),
            what="вердикт дисков посчитан по тем же итогу СТ и заданиям, его ворота пройдены")
        src["disc_verdict"] = dict(file=_rel(dv_p), sha256=_sha(dv_p), date=dv.get("date"), version=dv.get("version"),
                                   code_sha256=dv.get("code_sha256"), summary={k: (dv.get("summary") or {}).get(k) for k in
                                                                               ("n_pass_gg", "n_pass_pt", "n_pass_both")})
    return src, gates


def run(l2_p=DEF_L2, cases_p=DEF_CASES, th_p=DEF_THERMAL, top_p=DEF_TOP50, out_p=DEF_OUT, cycle=True, date=None, run_id=RUN_ID,
        pt_p=None, dv_p=None, pt_run_id=PT_RUN_ID, command=None):
    """свод: без pt_p - v3.2 (как прежде), с pt_p (итог дисков СТ «за компрессором») - v3.3 по решению 04.12.2026 (второе окно);
    dv_p - вердикт дисков disc_thermal.py verdict (ворота disc_verdict_matches)"""
    # пути - абсолютные до сверки с циклом: импорт gtu_cycle делает os.chdir в routes/gtu, и относительный --out (команда слияния
    # jobs_l2_v31_rerun.json из корня репозитория) после него указывал в несуществующую папку - FileNotFoundError, код 1
    l2_p, cases_p, th_p, top_p, out_p, pt_p, dv_p = (os.path.abspath(p) if p else p for p in (l2_p, cases_p, th_p, top_p, out_p, pt_p, dv_p))
    l2, cases, thermal = _load(l2_p), _load(cases_p), _load(th_p)
    top50 = _load(top_p) if top_p else None
    rule = rule_spec("3.3" if pt_p else "3.2")
    vk, f33 = rule["vk"], rule["version"] == "3.3"
    pt = _load(pt_p) if pt_p else None
    dv = _load(dv_p) if dv_p else None
    src, gates = provenance(l2_p, cases_p, th_p, top_p, thermal, l2, cases, run_id)
    if f33:
        s2, g2p = provenance_pt(pt_p, pt, cases_p, cases, dv_p, dv, pt_run_id)
        src.update(s2)
        gates.update(g2p)
    rows, g2 = build(l2, cases, thermal, rule=rule, pt=pt, disc_verdict=dv)
    gates.update(g2)
    summ = summarize(rows, l2, rule)
    ok = all(g["ok"] for g in gates.values())
    dec = {d["id"]: dict(d, **{f"status_{vk}": f"на подтверждение владельцем окном (правило 8); итог v{rule['version']} - оценка до "
                                                "подтверждения"})
           for d in thermal.get("decisions", []) if d["id"] in ("d1", "d9", "d10")}
    if f33:
        DT = _dt()
        st33 = dict(d12="ОТМЕНЕНО решением владельца 04.12.2026 (второе окно) для дисков СТ: сплошной + воздух за компрессором (d14); "
                        "колонки отбора за 1-й ступенью (прогон 080b) - чувствительность",
                    d13="ЗАКРЫТ решением владельца 04.12.2026 (второе окно): вердикт дисков - «минимальная ×2» (pass_min_x2), множитель 2,0",
                    d14="решение владельца 04.12.2026 (второе окно): действует")
        dec.update({d["id"]: dict(d, status_v33=st33[d["id"]]) for d in DT.DECISIONS if d["id"] in st33})
    worse = [dict(key=r["key"], arch=r["arch"], score_l1=r["score_l1"], change_status=r["change_status"], v31=r["v31"], **{vk: r[vk]},
                  reason=r.get("reason"), in_l3_v31=r["key"] in (l2.get("l3_select") or [])) for r in rows if r["change"] == "хуже"]
    fail_both = [dict(key=r["key"], change_status=r["change_status"], v31=r["v31"], **{vk: r[vk]}, reason=r.get("reason")) for r in rows
                 if not r["v31"]["pass"] and not r[vk]["pass"]]
    if f33:
        title = ("уровень 2 v3.3: вердикт дисков осевых ступеней по решению владельца 04.12.2026 (второе окно) - СТ сплошной, воздух за "
                 "компрессором, огибающая d9; кривая «минимальная ×2»")
        method = ("свод итога уровня 2 v3.1 (funnel_l2.merge), итога теплового расчёта disc_thermal.py v1.1 (диски ГГ; без продувки и "
                  f"изотермический - и СТ) и итога дисков СТ v1.2 (прогон {pt_run_id}, колонки «за компрессором» robust_solid_purge_exit): "
                  "диск СТ - сплошной (d14), диск ГГ - по конструкции заданий; ресурс колонки / "
                  f"{rule['factor']:g} (d13) >= {L2.PASS['life_h_min']:.0f} ч, запас при 120 % как есть; прочие диски и отказы геометрии - "
                  "как в v3.1; прочность варианта - funnel_l2.PASS без допуска; отбор - правило funnel_l2.merge. Всё - оценка")
        vr = dict(pt=dict(type=rule["pt_type"], air=rule["pt_air"], column="robust_solid_purge_exit", central="computed_solid_purge_exit",
                          column_bore="robust_bore_purge_exit", source="--pt-thermal"),
                  gg=dict(column=COLS["solid"]["verdict"], column_bore=COLS["bore"]["verdict"], source="--thermal (v1.1)",
                          type="по конструкции заданий L2"),
                  curve=rule["curve"], factor=rule["factor"], compare=COLS["solid"]["assumed"], pass_rule=L2.PASS,
                  note=("равновесие disk.py (equilibrium_ok) в вердикт не входит - как funnel_l2.merge; pass_file / pass_file_min_x2 итога "
                        "теплового расчёта - ворота file_pass_matches; вердикт дисков disc_thermal.py verdict - ворота disc_verdict_matches"))
    else:
        title = "уровень 2 v3.2: вердикт дисков осевых ступеней по расчётному полю температур (огибающая с продувкой)"
        method = ("свод итога уровня 2 v3.1 (funnel_l2.merge) и итога теплового расчёта disc_thermal.py v1.1: диски осевых ступеней - "
                  "колонка robust_solid_purge (огибающая d9 с продувкой d1; диск с отверстием в заданиях - robust_bore_purge), прочие диски и "
                  "отказы геометрии - как в v3.1; прочность варианта - funnel_l2.PASS без допуска; отбор - правило funnel_l2.merge. Всё - оценка")
        vr = dict(column=COLS["solid"]["verdict"], column_bore=COLS["bore"]["verdict"], compare=COLS["solid"]["assumed"],
                  central=COLS["solid"]["central"], pass_rule=L2.PASS,
                  note="равновесие disk.py (equilibrium_ok) в вердикт не входит - как funnel_l2.merge; совпадение pass - ворота file_pass_matches")
    doc = dict(
        title=title, date=date or datetime.date.today().isoformat(), version=rule["version"], status="оценка" if ok else "неполно",
        method=method, verdict_rule=vr,
        decisions=dec, code_sha256={_rel(p): _sha(p) for p in (CODE_FILES_33 if f33 else CODE_FILES)}, sources=src, gates=gates,
        completeness=dict(ok=ok, failed=[k for k, g in gates.items() if not g["ok"]]),
        summary=summ, worse_off=worse, fail_both=fail_both)
    if f33:
        doc["worse_vs_v32"] = [dict(key=r["key"], arch=r["arch"], score_l1=r["score_l1"], v32=r["v32"], v33=r["v33"], reason=r.get("reason"),
                                    in_l3_v32=r["key"] in summ["l3"]["v32"]) for r in rows if r["change_vs_v32"] == "хуже"]
        doc["command"] = command
        doc["rebuild"] = ("python3 routes/gtu/funnel/funnel_l2_thermal.py --pt-thermal --disc-verdict "
                          "routes/gtu/platform/fea/disc_thermal_verdict_0412.json (из корня репозитория; входы по умолчанию - итог v3.1 "
                          "после повтора колёс, задания L2 v3.1, итог v1.1 и прогон 080b) - пересобрать после любого изменения итога v3.1, "
                          "итогов теплового расчёта или вердикта дисков (сначала disc_thermal.py verdict)")
    doc.update(design_consequences=dict(rotor_without_through_bolt=rotor_block(rows, summ, top50, thermal),
                                        purge=purge_block(rows, thermal, top50, cycle=cycle)),
               limitations=limitations(summ, gates, thermal, rule),
               rows=rows)
    if out_p:
        with open(out_p, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
    return doc


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--l2", default=DEF_L2)
    ap.add_argument("--cases", default=DEF_CASES)
    ap.add_argument("--thermal", default=DEF_THERMAL)
    ap.add_argument("--top50", default=DEF_TOP50)
    ap.add_argument("--out", default=None, help="итог (по умолчанию: v3.2 - funnel_l2_v32_thermal_results.json, v3.3 - funnel_l2_v33_*)")
    ap.add_argument("--date", default=None)
    ap.add_argument("--no-cycle", action="store_true", help="без сверки формулы продувки с gtu_cycle.cycle (Cantera)")
    ap.add_argument("--pt-thermal", nargs="?", const=DEF_PT_THERMAL, default=None,
                    help="v3.3: итог дисков СТ с колонками «за компрессором» (по умолчанию - прогон 080b, disc_thermal_pt_bleed1_results.json)")
    ap.add_argument("--disc-verdict", default=None,
                    help="v3.3: вердикт дисков disc_thermal.py verdict - ворота disc_verdict_matches (по умолчанию - "
                         "disc_thermal_verdict_0412.json, если есть; none - без ворот)")
    a = ap.parse_args(argv)
    dv = None
    if a.pt_thermal:
        dv = a.disc_verdict if a.disc_verdict not in (None, "none") else (DEF_DISC_VERDICT if a.disc_verdict is None
                                                                           and os.path.exists(DEF_DISC_VERDICT) else None)
    elif a.disc_verdict:
        raise SystemExit("--disc-verdict - только с --pt-thermal (v3.3)")
    out = a.out or (DEF_OUT_33 if a.pt_thermal else DEF_OUT)
    cmd = "python3 routes/gtu/funnel/funnel_l2_thermal.py " + " ".join(argv if argv is not None else sys.argv[1:])
    doc = run(a.l2, a.cases, a.thermal, a.top50, out, cycle=not a.no_cycle, date=a.date, pt_p=a.pt_thermal, dv_p=dv, command=cmd.strip())
    s = doc["summary"]
    vk = "v33" if a.pt_thermal else "v32"
    extra = (f"; v3.2 (пересчёт) {s['n_pass_v32']}/{s['n']}, хуже к v3.2 {s['changes_vs_v32']['хуже']} {s['changes_vs_v32']['worse']}; "
             f"на уровень 3 к v3.2: выбыли {s['l3']['dropped_vs_v32']}, вошли {s['l3']['added_vs_v32']}" if a.pt_thermal else "")
    print(out, "полнота:", "да" if doc["completeness"]["ok"] else doc["completeness"]["failed"],
          f"прошли v3.1 {s['n_pass_v31']}/{s['n']}, {vk} {s[f'n_pass_{vk}']}/{s['n']}; хуже {s['changes']['хуже']}, лучше {s['changes']['лучше']}, "
          f"без изменений {s['changes']['без_изменений']}; на уровень 3: {len(s['l3'][vk])} {s['l3'][vk]} (выбыли {s['l3']['dropped']}, "
          f"вошли {s['l3']['added']}){extra}")
    return 0 if doc["completeness"]["ok"] else 2


if __name__ == "__main__":
    sys.exit(main())
