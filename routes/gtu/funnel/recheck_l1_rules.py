"""Пересчёт правил прочности уровня 1 по готовым записям - БЕЗ оптимизации: какие варианты отбора прошли бы правила v3.5.

Вход: записи 50 вариантов итога L1 v3 (aws/l1_v3/funnel_l1_top50_KV-3_m3900.json, прогон 503a - посчитан до CREEP_PER_STAGE и
каталога v2.1) и 8 + 8 вариантов отборов L3 v3.3 и v3.4 (файлы случаев 3D fea_mass/fea3d_cases_l3_v33.json, *_v34_choke.json: те же
записи уровня 1, колёса компрессора - аргументы impeller.py заданий L2/L3, их и строит 3D). Точка варианта не меняется: правила
считаются по его геометрии, частотам и температурам; найдёт ли оптимизатор допустимую точку по новым правилам - не проверяется.

Три набора правил прочности (коды - как в funnel_l1.strength):
  * record - как записано в итоге L1 v3 (strength записи: запасы, отношения, ресурс);
  * v2 - действующий код до v3.5 (CREEP_PER_STAGE: K_T, по ступеням, охлаждение n_cool; колесо «Ni» 8000; СТ - K418 8000,
    разгон по худшей по ползучести ступени);
  * v35 - правила v3.5 (strength_l1_3d: правки B, C, D; калибровка C - l1_calib_3d.json: наибольшее по колёсам 3D без исключающих
    пометок артефакта 3D на сетке base, как вердикт 3D, в базе запасов при σ0,2(T1) - решения D2, D3; k_hub - по решению l3_gate
    10.12.2026, вариант c (принято как рекомендованное): у цельных колёс (rotor_join «заодно», «сварка») k_hub в базе вердикта 3D L3 -
    без поправки Ламе (l3_gate.k_hub_l3raw), у колёс на стяжке - общий (strength_l1_3d.HUB_K_MODE "l3raw_solid"); σ_L1 ступицы -
    механическое плюс тепловое по сплаву c_th·σ_th (модель "mech+th"); Al - σ0,2, E, α materials3d.AL; без файла - правила C
    выключены; мягкие флаги (blade_mid_cN) в отказ не идут - поле soft);
    v35_no_calib - то же без правил калибровки (вклад B + D + плотности колёс);
    v35_all - справочно: v3.5 с калибровкой по всем колёсам, с пометками, без поправки Ламе (l1_calib_3d.json reference.all_wheels) -
    чувствительность к исключению артефактов;
    v35_class - справочно (не принято): k_hub по классу колеса (k_hub_by_class: двустороннее 1-й ступени / одностороннее; класс -
    wheel_args double_sided или dbl одномерной ступени записи);
    v35_common - справочно (варианты a и b решения l3_gate): общий k_hub у всех колёс, у цельных - с поправкой Ламе (k_mode "common";
    набор v35 до 10.12.2026);
и пределы колёс компрессора каталога v2.1 (funnel_space.check: U_comp, T_cw - действующие make_model), добавленные к v2 и v35.
Диски (disc_t, disc_pt) и радиальная турбина (burst_t, creep_t) v3.5 не меняет - берутся из записи.

Сравнение с прежним пересчётом (--prev <файл прежнего recheck_l1_rules_KV-3.json>): какие правила у каких вариантов стали строже
или мягче (по коэффициенту использования u = значение/предел колёс компрессора yield_c, te_c), сколько отказов прибавилось и ушло
по каждому семейству правил -> recheck_l1_rules_KV-3_delta.json.

  python3 routes/gtu/funnel/recheck_l1_rules.py          # -> routes/gtu/funnel/recheck_l1_rules_KV-3.json
  git show <коммит>:routes/gtu/funnel/recheck_l1_rules_KV-3.json > /tmp/prev.json
  python3 routes/gtu/funnel/recheck_l1_rules.py --prev /tmp/prev.json --prev-label <коммит>   # + ..._delta.json
  # только сравнение двух готовых пересчётов (без пересчёта; например, прежних кругов между собой):
  python3 routes/gtu/funnel/recheck_l1_rules.py --delta-only --prev /tmp/a.json --prev-label A --new /tmp/b.json --new-label B \
      --delta-out routes/gtu/funnel/recheck_l1_rules_KV-3_delta_A_B.json
"""
import argparse
import collections
import datetime
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(GTU))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import make_model as MK          # noqa: E402
import strength_l1 as ST         # noqa: E402
import strength_l1_3d as S3      # noqa: E402

TOP50 = "routes/gtu/funnel/aws/l1_v3/funnel_l1_top50_KV-3_m3900.json"
CASES = (("l3_v33", "routes/gtu/fea_mass/fea3d_cases_l3_v33.json"), ("l3_v34", "routes/gtu/fea_mass/fea3d_cases_l3_v34_choke.json"))
OUT = "routes/gtu/funnel/recheck_l1_rules_KV-3.json"
DELTA_OUT = "routes/gtu/funnel/recheck_l1_rules_KV-3_delta.json"
T_TI_MAX = 427.0                 # как funnel_l1.T_TI_MAX (без импорта funnel_l1 - он тянет оптимизатор)
RHO_V2 = {"Ti64": 4430.0, "Al": 2800.0, "Ni": 8000.0}     # funnel_l1.strength v2: плотность колеса компрессора по «материалу ступени»
SETS = ("record", "v2", "v35_no_calib", "v35", "v35_all", "v35_class", "v35_common")


def _rel(p):
    return os.path.relpath(os.path.realpath(p), REPO)


def _sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


R = S3._rule


# =========================================================================== колёса компрессора
def wheels(v):
    """(номер геометрии k, материал, U2, D2, b2, β2л, T1, T2, основание, двустороннее) неосевых ступеней; колёса L3 - по
    wheel_args (двустороннее - args double_sided), иначе одномерная ступень записи (dbl)"""
    geo, ml, sc = v["geometry"]["compressor"], v["meanline"]["compressor"], v["strength"]["comp"]
    nonax = [i for i, g in enumerate(geo) if g.get("type") != "осевая"]
    wa = v.get("wheel_args") or {}
    out = []
    for n, (i, st) in enumerate(zip(nonax, ml)):
        s = next((w for w in sc if int(w.get("stage") or 0) == i + 1), None) or sc[n]
        a = (wa.get(str(i + 1)) or {}).get("args")
        if a:
            U2, D2, b2, beta, basis = math.pi * a["d2"] * a["rpm"] / 60.0, a["d2"], a["b2"], a["beta2b"], "wheel_args (колесо 3D/SU2)"
            dbl = bool(a.get("double_sided"))
        else:
            U2, D2, b2, beta, basis = st["U2"], st["D2"], st["b2"], st["beta2b_deg"], "meanline записи уровня 1"
            dbl = bool(st["dbl"]) if st.get("dbl") is not None else None
        out.append((i, s.get("mat"), float(U2), float(D2), float(b2), float(beta), float(s["T_in_C"]), float(s["T_out_C"]), basis, dbl))
    return out, [i for i, g in enumerate(geo) if g.get("type") == "осевая"]


def comp_check_v21(v, wl):
    """пределы колёс каталога v2.1 (funnel_space.check): U_comp и жёсткие T_cw - по действующему make_model"""
    out = []
    m_cw = v["concept"]["m_cw"]
    for i, mat, U2, D2, b2, beta, T1, T2, *_ in wl:
        Ul, ub = MK.u_limit_comp_T(mat, m_cw, T2)
        out.append(R(f"U_comp{i + 1}", U2 <= Ul, U2, Ul, f"окружная скорость ступени {i + 1} ({mat}, {m_cw}): {ub}"))
        for code, hard, ok, lim, txt in MK.comp_mat_rules(mat, m_cw, T2, "Ц"):
            if hard:
                out.append(R(f"{code}{i + 1}", ok, T2, lim, txt))
    return out


def comp_v2(v, wl):
    out, rec = [], []
    solid = v["concept"].get("rotor_join") in ("заодно", "сварка")
    for i, mat, U2, D2, b2, beta, T1, T2, *_ in wl:
        w = ST.wheel("comp", mat, RHO_V2[mat], U2, 0.5 * (T1 + T2), solid=solid)
        rec.append(dict(stage=i + 1, mat=mat, rho=RHO_V2[mat], vm_MPa=w["vm_MPa"], burst_margin_120=w.get("burst_margin_120")))
        if w.get("burst_margin_120") is not None:
            out.append(R(f"burst_c{i + 1}", w["burst_margin_120"] >= 1.0, w["burst_margin_120"], 1.0, "запас при 120 % (v2)"))
        if mat == "Ti64":
            out.append(R(f"T_ti{i + 1}", T2 <= T_TI_MAX, T2, T_TI_MAX, "Ti-6Al-4V за колесом"))
    return out, rec


def comp_v35(v, wl, calib, k_mode=None):
    out, rec = [], []
    c = v["concept"]
    solid = c.get("rotor_join") in ("заодно", "сварка")
    for i, mat, U2, D2, b2, beta, T1, T2, basis, dbl in wl:
        w, Rw = S3.wheel_rules(i, mat, c["mat_tw"], U2, D2, b2, beta, T1, T2, solid, calib, t_ti_max=T_TI_MAX, double_sided=dbl,
                               k_mode=k_mode)
        rec.append(dict(stage=i + 1, mat=mat, alloy=w["alloy"], group=w.get("group"), wheel_class=w.get("wheel_class"), rho=w["rho"],
                        U2=U2, b2_D2=b2 / D2, beta2b=beta,
                        geometry=basis, vm_MPa=w["vm_MPa"], burst_margin_120=w.get("burst_margin_120"), T_hub_C=w.get("T_hub_C"),
                        ys_hub_MPa=w.get("ys_hub_MPa"), ys_T2_MPa=w.get("ys_T2_MPa"), yield_ratio=w.get("yield_ratio"),
                        sigma_mech_MPa=w.get("sigma_mech_MPa"), sigma_th_MPa=w.get("sigma_th_MPa"), c_th=w.get("c_th"),
                        sigma_L1_MPa=w.get("sigma_L1_MPa"), solid=solid, k_hub_used=w.get("k_hub_used"),
                        k_hub_used_basis=w.get("k_hub_used_basis"), k_hub_transfer=w.get("k_hub_transfer"),
                        k_hub_transfer_band=w.get("k_hub_transfer_band"), sigma_te_MPa=w.get("sigma_te_MPa"),
                        te_ratio=w.get("te_ratio"), blade_mid_est=w.get("blade_mid_est"), note=w.get("rules_note") or (w["calib"] if isinstance(w["calib"], str) else None)))
        out += Rw
    return out, rec


# =========================================================================== осевые турбины
def _pt_rpm(v):
    return float((v["geometry"].get("power_turbine") or {}).get("n_rpm") or v["n_rpm"])


def gg_v2(v):
    """funnel_l1.strength, ветка CREEP_PER_STAGE (K_T)"""
    c, tm = v["concept"], v["meanline"]["turbine"]["stages"]
    mat = c["mat_tw"]
    rho = MK.MAT.get(mat, {}).get("rho", 8000.0)
    cooled = MK.rotor_cooled(c["cool"], c["m_tw"])
    n_cool = min(int(c.get("n_cool") or (1 if cooled else 0)) if cooled else 0, len(tm))
    dT, _ = ST.creep_material(mat)
    per = []
    for k, sk in enumerate(tm):
        Tk = sk["T_rel_in"] - 273.15 - (ST.DT_COOL if k < n_cool else 0.0)
        sg = ST.blade_root(rho, sk["AN2"])
        sa, _ = ST.sigma_allow(Tk, dT_cap=dT)
        ut, _ = ST._uts("in713c", Tk - dT)
        lf, _ = ST.rupture_hours(sg, Tk, dT)
        per.append(dict(stage=k + 1, T_blade_C=Tk, sigma_root_MPa=sg, sigma_allow_MPa=sa, uts_MPa=ut, life_h=lf or 0.0))
    wc = max(per, key=lambda q: q["sigma_root_MPa"] / q["sigma_allow_MPa"])
    wb = max(per, key=lambda q: q["sigma_root_MPa"] * ST.OVERSPEED ** 2 / q["uts_MPa"])
    return [R("blade_t", wb["sigma_root_MPa"] * ST.OVERSPEED ** 2 <= wb["uts_MPa"], wb["sigma_root_MPa"] * ST.OVERSPEED ** 2, wb["uts_MPa"],
              f"v2: K_T, худшая по разгону ступень {wb['stage']}"),
            R("creep_bl", wc["sigma_root_MPa"] <= wc["sigma_allow_MPa"], wc["sigma_root_MPa"], wc["sigma_allow_MPa"],
              f"v2: K_T, худшая по ползучести ступень {wc['stage']} (охлаждаемых {n_cool})")], dict(n_cool=n_cool, stages=per)


def pt_v2(v):
    """funnel_l1.strength, СТ при CREEP_PER_STAGE: K418 8000, худшая по ползучести; разгон - для неё же"""
    per = []
    for sk in v["meanline"]["power_turbine"]["stages"]:
        Tk = sk["T_rel_in"] - 273.15
        sg = ST.blade_root(8000.0, sk["AN2"])
        per.append((sg / ST.sigma_allow(Tk)[0], Tk, sk["AN2"], sg, sk.get("stage")))
    _, Tb, AN2, sig, st = max(per)
    uts, _ = ST._uts("in713c", Tb)
    s_al, _ = ST.sigma_allow(Tb)
    return [R("blade_pt", sig * ST.OVERSPEED ** 2 <= uts, sig * ST.OVERSPEED ** 2, uts, f"v2: K_T, ступень {st} (худшая по ползучести)"),
            R("creep_pt", sig <= s_al, sig, s_al, f"v2: K_T, ступень {st}")], dict(stage=st, T_blade_C=Tb, sigma_root_MPa=sig)


def gg_v35(v):
    c, tm = v["concept"], v["meanline"]["turbine"]["stages"]
    mat = c["mat_tw"]
    rho = MK.MAT.get(mat, {}).get("rho", 8000.0)
    cooled = MK.rotor_cooled(c["cool"], c["m_tw"])
    n_cool = min(int(c.get("n_cool") or (1 if cooled else 0)) if cooled else 0, len(tm))
    per, mi = S3.axial_stages(tm, rho, mat, n_cool)
    Ra, wc, wb = S3.axial_rules(per, mi, "turb", n_cool)
    return Ra, dict(n_cool=n_cool, alloy=mat, rho=rho, worst_creep=wc["stage"], worst_overspeed=wb["stage"], stages=per)


def pt_v35(v):
    c = v["concept"]
    alloy, rho = S3.pt_blade_alloy(c["m_tw"], c["mat_tw"])
    per, mi = S3.axial_stages(v["meanline"]["power_turbine"]["stages"], rho, alloy, 0)
    Ra, wc, wb = S3.axial_rules(per, mi, "pt")
    return Ra, dict(alloy=alloy, rho=rho, worst_creep=wc["stage"], worst_overspeed=wb["stage"], stages=per)


# =========================================================================== из записи
def record_rules(v):
    """правила прочности по полям strength записи (как их посчитал код прогона)"""
    s, c = v["strength"], v["concept"]
    out = []
    for w in s.get("comp") or []:
        k = int(w.get("stage") or 0)
        if w.get("burst_margin_120") is not None:
            out.append(R(f"burst_c{k}", w["burst_margin_120"] >= 1.0, w["burst_margin_120"], 1.0, "запись"))
        if w.get("mat") == "Ti64" and w.get("T_out_C") is not None:
            out.append(R(f"T_ti{k}", w["T_out_C"] <= T_TI_MAX, w["T_out_C"], T_TI_MAX, "запись"))
    t = s.get("turb") or {}
    if c.get("turb") == "Р":
        out += radial_from_record(v)
    elif t:
        out.append(R("blade_t", t["overspeed_ratio"] <= 1.0, t["overspeed_ratio"], 1.0, "запись: σ·1,44/σв"))
        out.append(R("creep_bl", t["sigma_root_MPa"] <= t["sigma_allow_MPa"], t["sigma_root_MPa"], t["sigma_allow_MPa"], "запись"))
    p = s.get("pt") or {}
    if p:
        out.append(R("blade_pt", p["overspeed_ratio"] <= 1.0, p["overspeed_ratio"], 1.0, "запись: σ·1,44/σв"))
        out.append(R("creep_pt", (p.get("life_h") or 0.0) >= ST.RUPTURE_H, p.get("life_h"), ST.RUPTURE_H, "запись: ресурс, ч"))
    return out + discs_from_record(v)


def radial_from_record(v):
    t = v["strength"].get("turb") or {}
    out = []
    if t.get("weibull"):
        out.append(R("weibull_t", t["weibull"]["pf"] <= ST.PF_MAX, t["weibull"]["pf"], ST.PF_MAX, "из записи"))
    else:
        if t.get("burst_margin_120") is not None:
            out.append(R("burst_t", t["burst_margin_120"] >= 1.0, t["burst_margin_120"], 1.0, "из записи"))
        if t.get("sigma_rim_MPa") is not None:
            out.append(R("creep_t", t["sigma_rim_MPa"] <= t["sigma_allow_MPa"], t["sigma_rim_MPa"], t["sigma_allow_MPa"], "из записи"))
    return out


def discs_from_record(v):
    out = []
    for key, code in (("turb", "disc_t"), ("pt", "disc_pt")):
        d = ((v["strength"].get(key) or {}).get("disc") or {})
        if d.get("ratio") is not None:
            out.append(R(code, d["ratio"] <= ST.DISC_RATIO_MAX, d["ratio"], ST.DISC_RATIO_MAX, "из записи (v3.5 диски не меняет)"))
    return out


# =========================================================================== вариант
def all_wheels_calib(calib):
    """калибровка набора v35_all: C_te и k_hub - наибольшие по всем колёсам 3D (l1_calib_3d.json reference.all_wheels), база - та же"""
    al = ((calib or {}).get("reference") or {}).get("all_wheels") or {}
    if not calib or al.get("C_te") is None or al.get("k_hub") is None:
        return None
    return dict(calib, C_te=al["C_te"], k_hub=al["k_hub"], status=f"{calib.get('status')}; справочно - по всем колёсам, с пометками")


def l3raw_k(calib):
    """k_hub цельных колёс набора v35 (решение l3_gate 10.12.2026, вариант c): в базе вердикта 3D L3 - без поправки Ламе
    (l1_calib_3d.json l3_gate.k_hub_l3raw); колёса на стяжке набор судит общим k_hub (strength_l1_3d.hub_k, k_mode "l3raw_solid")"""
    return ((calib or {}).get("l3_gate") or {}).get("k_hub_l3raw")


def variant(v, calib, calib_all=None):
    wl, axial = wheels(v)
    v21 = comp_check_v21(v, wl)
    radial = v["concept"].get("turb") == "Р"
    sets, detail = {}, {}
    sets["record"] = record_rules(v)
    c2, dc2 = comp_v2(v, wl)
    gg2, dg2 = ([], None) if radial else gg_v2(v)
    pt2, dp2 = pt_v2(v) if v["meanline"].get("power_turbine") else ([], None)
    rad = radial_from_record(v) if radial else []
    sets["v2"] = c2 + gg2 + pt2 + rad + discs_from_record(v) + v21
    c3, dc3 = comp_v35(v, wl, calib)
    c3n, _ = comp_v35(v, wl, None)
    gg3, dg3 = ([], None) if radial else gg_v35(v)
    pt3, dp3 = pt_v35(v) if v["meanline"].get("power_turbine") else ([], None)
    sets["v35"] = c3 + gg3 + pt3 + rad + discs_from_record(v) + v21
    sets["v35_no_calib"] = c3n + gg3 + pt3 + rad + discs_from_record(v) + v21
    c3a, _ = comp_v35(v, wl, calib_all) if calib_all else (c3n, None)
    sets["v35_all"] = c3a + gg3 + pt3 + rad + discs_from_record(v) + v21
    c3c, _ = comp_v35(v, wl, calib, k_mode="by_class")
    sets["v35_class"] = c3c + gg3 + pt3 + rad + discs_from_record(v) + v21
    c3m, _ = comp_v35(v, wl, calib, k_mode="common")
    sets["v35_common"] = c3m + gg3 + pt3 + rad + discs_from_record(v) + v21
    detail = dict(comp_v2=dc2, comp_v35=dc3, gg_v2=dg2, gg_v35=dg3, pt_v2=dp2, pt_v35=dp3,
                  axial_comp_stages_unchecked=[i + 1 for i in axial] or None)
    res = {}
    for k, rr in sets.items():
        bad = [r for r in rr if not r["ok"] and not r.get("soft")]          # мягкие флаги - не отказ (как funnel_l1.evaluate_point)
        res[k] = dict(passed=not bad, failed=[dict(code=r["code"], val=r["val"], lim=r["lim"], text=r["text"]) for r in bad],
                      soft=[r["code"] for r in rr if not r["ok"] and r.get("soft")])
    return res, detail


def _num(x, k=5):
    if isinstance(x, float):
        return float(f"{x:.{k}g}") if math.isfinite(x) else None
    if isinstance(x, dict):
        return {a: _num(b, k) for a, b in x.items()}
    if isinstance(x, (list, tuple)):
        return [_num(b, k) for b in x]
    return x


def _family(code):
    return code.rstrip("0123456789").rstrip("_")


def _excess(f):
    """во сколько раз превышен предел (для правил «>= предела» - обратное отношение)"""
    v, l = f.get("val"), f.get("lim")
    if not isinstance(v, (int, float)) or not isinstance(l, (int, float)) or v <= 0 or l <= 0:
        return None
    ge = f["code"].startswith("burst") or (f["code"] == "creep_pt" and "ресурс" in f["text"])     # правила «не меньше предела»
    return l / v if ge else v / l


def summarize(rows):
    """по набору правил: сколько проходит; по семействам правил - сколько вариантов не проходят, у скольких это единственная
    причина, наибольшее и срединное превышение (худшая ступень варианта)"""
    out = {}
    for s in SETS:
        fam, only, exc = collections.Counter(), collections.Counter(), collections.defaultdict(list)
        for r in rows:
            fs = {}
            for f in r["rules"][s]["failed"]:
                e = _excess(f)
                k = _family(f["code"])
                fs[k] = max(fs.get(k) or 0.0, e or 0.0)
            for k, e in fs.items():
                fam[k] += 1
                if e:
                    exc[k].append(e)
            if len(fs) == 1:
                only[next(iter(fs))] += 1
        reasons = {k: dict(variants=n, only_reason=only.get(k, 0),
                           excess_max=float(f"{max(exc[k]):.4g}") if exc[k] else None,
                           excess_median=float(f"{sorted(exc[k])[len(exc[k]) // 2]:.4g}") if exc[k] else None)
                   for k, n in fam.most_common()}
        for k in reasons:                       # прошли бы, если не считать это семейство правил
            reasons[k]["pass_without"] = sum(1 for r in rows if all(_family(f["code"]) == k for f in r["rules"][s]["failed"]))
        out[s] = dict(n=len(rows), passed=sum(1 for r in rows if r["rules"][s]["passed"]),
                      passed_keys=[r["key"] for r in rows if r["rules"][s]["passed"]], reasons=reasons)
    return out


ALT_SETS = ("v35", "v35_class", "v35_common")     # действующий набор (l3_gate вариант c) и справочные варианты k_hub


def alternatives(rows):
    """по наборам ALT_SETS: прошли и отказы yield_cN (вариант × ступень) по классу колеса (double / single) и по группе сплава -
    разбивка по детали comp_v35 записи (класс и сплав колеса от набора не зависят)"""
    out = {}
    for s in ALT_SETS:
        by_cls, by_grp, by_solid = collections.Counter(), collections.Counter(), collections.Counter()
        checked_cls, checked_solid = collections.Counter(), collections.Counter()
        for r in rows:
            failed = {f["code"] for f in r["rules"][s]["failed"]}
            for w in (r.get("detail") or {}).get("comp_v35") or []:
                cls, grp = w.get("wheel_class") or "?", w.get("group") or "?"
                sol = "solid" if w.get("solid") else "tie"
                if w.get("yield_ratio") is not None and w.get("note") is None:
                    checked_cls[cls] += 1
                    checked_solid[sol] += 1
                if f"yield_c{w['stage']}" in failed:
                    by_cls[cls] += 1
                    by_grp[grp] += 1
                    by_solid[sol] += 1
        out[s] = dict(passed=sum(1 for r in rows if r["rules"][s]["passed"]),
                      yield_c_fail_by_class=dict(sorted(by_cls.items())), yield_c_checked_by_class=dict(sorted(checked_cls.items())),
                      yield_c_fail_by_alloy=dict(sorted(by_grp.items())),
                      yield_c_fail_by_join=dict(sorted(by_solid.items())), yield_c_checked_by_join=dict(sorted(checked_solid.items())),
                      yield_c_variants=sum(1 for r in rows if any(_family(f["code"]) == "yield_c" for f in r["rules"][s]["failed"])),
                      only_yield_c=sum(1 for r in rows if r["rules"][s]["failed"] and
                                       all(_family(f["code"]) == "yield_c" for f in r["rules"][s]["failed"])))
    return out


# =========================================================================== сравнение с прежним пересчётом
COMP_RULES = ("yield_c", "te_c")       # правила колёс компрессора, у которых в детали записи есть значение и у прошедших


def _util(rec, family, k_hub):
    """коэффициент использования правила колеса u = значение/предел (u <= 1 - проходит): yield_c - yr_L1·k, k - k_hub колеса
    (k_hub_used детали; в пересчётах до него - общий k_hub документа), te_c - σ_te/σ0,2(T2); None - правило к колесу не применялось
    (нет σ0,2 сплава или калибровки)"""
    if family == "yield_c":
        k = rec.get("k_hub_used") or k_hub
        return rec["yield_ratio"] * k if rec.get("yield_ratio") is not None and k_hub and k and rec.get("note") is None else None
    return rec.get("te_ratio")


def delta(old, new, tol=1e-6):
    """прежний и новый пересчёт (документы recheck_l1_rules_KV-3.json) -> что изменилось в наборе v35: прошли (было/стало),
    семейства причин (вариантов было/стало), по каждому правилу колеса (yield_c, te_c; вариант × ступень) - строже / мягче / так же /
    впервые проверено / больше не проверяется и переходы «прошло -> отказ», «отказ -> прошло»; по остальным правилам - отказы
    прибавились / ушли (их значения у прошедших в записи нет)"""
    kh = {d: (doc.get("calib") or {}).get("k_hub") if (doc.get("calib") or {}).get("hub_rule_on") else None for d, doc in
          (("old", old), ("new", new))}
    out = dict(k_hub=kh, C_te={d: (doc.get("calib") or {}).get("C_te") for d, doc in (("old", old), ("new", new))},
               groups={})
    for g, rows in new["groups"].items():
        prev = {r["key"]: r for r in (old.get("groups") or {}).get(g) or []}
        st = {f: collections.Counter() for f in COMP_RULES}
        by_alloy = {f: collections.defaultdict(collections.Counter) for f in COMP_RULES}    # то же по группе сплава колеса
        ratio = {f: collections.defaultdict(list) for f in COMP_RULES}                       # u_new/u_old по группе сплава
        by_wheel = {f: collections.defaultdict(collections.Counter) for f in COMP_RULES}    # по классу / соединению / сплаву
        ratio_w = {f: collections.defaultdict(list) for f in COMP_RULES}
        fam_old, fam_new, gained, lost = collections.Counter(), collections.Counter(), collections.Counter(), collections.Counter()
        p_old = p_new = 0
        for r in rows:
            o = prev.get(r["key"])
            if o is None:
                continue
            p_old += bool(o["rules"]["v35"]["passed"])
            p_new += bool(r["rules"]["v35"]["passed"])
            fo = {f["code"] for f in o["rules"]["v35"]["failed"]}
            fn = {f["code"] for f in r["rules"]["v35"]["failed"]}
            for c in fo | fn:
                fam = _family(c)
                if fam in COMP_RULES:
                    continue
                fam_old[fam] += c in fo
                fam_new[fam] += c in fn
                gained[fam] += c in fn and c not in fo
                lost[fam] += c in fo and c not in fn
            wo = {w["stage"]: w for w in (o.get("detail") or {}).get("comp_v35") or []}
            for w in (r.get("detail") or {}).get("comp_v35") or []:
                v = wo.get(w["stage"])
                for fam in COMP_RULES:
                    code = f"{fam}{w['stage']}"
                    uo = _util(v, fam, kh["old"]) if v else None
                    un = _util(w, fam, kh["new"])
                    c = st[fam]
                    if uo is None and un is None:
                        continue
                    if uo is None:
                        kind = "first_checked"
                    elif un is None:
                        kind = "no_longer_checked"
                    elif un > uo * (1 + tol):
                        kind = "stricter"
                    elif un < uo * (1 - tol):
                        kind = "softer"
                    else:
                        kind = "same"
                    c[kind] += 1
                    alloy = w.get("group") or "?"
                    wk = f"{w.get('wheel_class') or '?'}/{'solid' if w.get('solid') else 'tie'}/{alloy}"
                    by_alloy[fam][alloy][kind] += 1
                    by_wheel[fam][wk][kind] += 1
                    if uo is not None and un is not None and uo > 0:
                        ratio[fam][alloy].append(un / uo)
                        ratio_w[fam][wk].append(un / uo)
                    was_fail, now_fail = code in fo, code in fn
                    c["fail_old"] += was_fail
                    c["fail_new"] += now_fail
                    c["pass_to_fail"] += now_fail and not was_fail
                    c["fail_to_pass"] += was_fail and not now_fail
                    by_alloy[fam][alloy]["fail_new"] += now_fail
                    by_wheel[fam][wk]["fail_new"] += now_fail
                    by_wheel[fam][wk]["fail_old"] += was_fail
        so = (old.get("summary") or {}).get(g, {}).get("v35", {}).get("reasons", {})
        sn = (new.get("summary") or {}).get(g, {}).get("v35", {}).get("reasons", {})
        out["groups"][g] = dict(
            n=len(rows), passed=dict(old=p_old, new=p_new),
            reasons_variants={f: dict(old=(so.get(f) or {}).get("variants", 0), new=(sn.get(f) or {}).get("variants", 0),
                                      only_old=(so.get(f) or {}).get("only_reason", 0), only_new=(sn.get(f) or {}).get("only_reason", 0))
                              for f in sorted(set(so) | set(sn))},
            comp_rules={f: {k: int(st[f].get(k, 0)) for k in ("stricter", "softer", "same", "first_checked", "no_longer_checked",
                                                                "fail_old", "fail_new", "pass_to_fail", "fail_to_pass")} for f in COMP_RULES},
            comp_rules_by_alloy={f: {al: dict({k: int(v) for k, v in sorted(cnt.items())},
                                              **({"u_ratio_min": round(min(ratio[f][al]), 4), "u_ratio_max": round(max(ratio[f][al]), 4)}
                                                 if ratio[f][al] else {}))
                                     for al, cnt in sorted(by_alloy[f].items())} for f in COMP_RULES},
            comp_rules_by_wheel={f: {wk: dict({k: int(v) for k, v in sorted(cnt.items())},
                                              **({"u_ratio_min": round(min(ratio_w[f][wk]), 4), "u_ratio_max": round(max(ratio_w[f][wk]), 4)}
                                                 if ratio_w[f][wk] else {}))
                                     for wk, cnt in sorted(by_wheel[f].items())} for f in COMP_RULES},
            other_rules={f: dict(fail_old=fam_old[f], fail_new=fam_new[f], gained=gained[f], lost=lost[f]) for f in sorted(fam_old | fam_new)})
    return out


DELTA_HOW = ("u = значение/предел правила колеса (yield_c: yr_L1·k, k - k_hub колеса: k_hub_used детали, в пересчётах до него - общий "
             "k_hub; te_c: σ_te/σ0,2(T2)) по детали comp_v35 записей, вариант × ступень; строже - u выросло, мягче - упало (допуск "
             "1e-6); first_checked - прежде правило к колесу не применялось (Al); comp_rules_by_alloy - то же по группе сплава колеса "
             "(Ti64 / Ni / Al) с fail_new и диапазоном u_new/u_old (u_ratio_min, u_ratio_max); comp_rules_by_wheel - то же по классу "
             "колеса / соединению ротора (solid - цельный, tie - на стяжке) / сплаву; мягкие флаги (soft) - не отказ; остальные "
             "правила - только отказы (у прошедших значения в записи нет)")


def write_delta(old, prev_path, prev_label, new, new_path, new_label, delta_out):
    """сравнение двух пересчётов -> файл delta_out (recheck_l1_rules_KV-3_delta*.json)"""
    dd = dict(title="Пересчёт правил прочности уровня 1 v3.5: что изменилось против прежнего пересчёта (набор v35)",
              date=new.get("date"), new=dict(file=_rel(new_path) if not _rel(new_path).startswith("..") else None, label=new_label,
                                             sha256=_sha(new_path), calib=new.get("calib")),
              prev=dict(label=prev_label, sha256=_sha(prev_path), calib=old.get("calib")), how=DELTA_HOW, **delta(old, new))
    dpath = os.path.join(REPO, delta_out) if not os.path.isabs(delta_out) else delta_out
    with open(dpath, "w", encoding="utf-8") as fh:
        json.dump(dd, fh, ensure_ascii=False, indent=1)
        fh.write("\n")
    for g, x in dd["groups"].items():
        print(g, "v35 прошли", x["passed"], {f: {k: v for k, v in c.items() if v} for f, c in x["comp_rules"].items()})
    print("->", _rel(dpath))
    return dd


def _wheels_v35(rows):
    for r in rows:
        for w in (r.get("detail") or {}).get("comp_v35") or []:
            yield r, w


def blade_mid_summary(rows):
    """оценка пика лопатки в середине пера (blade_mid_est): сколько колёс проверено, у скольких > 1 и у скольких из них te_c проходит;
    список колёс с оценкой > 1 (вариант, ступень, сплав, оценка, te_ratio) - на раннюю проверку L2/3D (мягкий флаг blade_mid_cN)"""
    lst = [dict(key=r["key"], stage=w["stage"], alloy=w.get("group"), wheel_class=w.get("wheel_class"),
                est=(w.get("blade_mid_est") or {}).get("ratio"), te_ratio=w.get("te_ratio"),
                te_ok=(w.get("te_ratio") or 0) <= 1.0, variant_passed_v35=bool(r["rules"]["v35"]["passed"]))
           for r, w in _wheels_v35(rows) if (w.get("blade_mid_est") or {}).get("over_1")]
    return dict(checked=sum(1 for _, w in _wheels_v35(rows) if w.get("blade_mid_est")), over_1=len(lst),
                over_1_te_ok=sum(1 for x in lst if x["te_ok"]),
                over_1_in_passed_v35=sum(1 for x in lst if x["variant_passed_v35"]),
                soft_flags_v35=sum(len(r["rules"]["v35"].get("soft") or []) for r in rows),
                over_1_list=sorted(lst, key=lambda x: -(x["est"] or 0)))


# показатель Ламе вне полосы переноса (calib thermal.lame_sensitivity.band_exp): p = 0 - ложное отверстие цельного колеса 3D не
# повышает напряжение у расточки вовсе. Физически не ожидается (отверстие во вращающемся диске пик у расточки повышает), поэтому в
# полосу не входит; отношение переноса при нём - справочно (band_p0_lo, band_p0_hi), чтобы был виден край без отбора p
TRANSFER_P_OUT = 0.0


def transfer_at_exp(calib, w, p):
    """отношение переноса k_hub на колесо записи w при одном показателе Ламе p - strength_l1_3d.transfer_band с полосой [p, p]
    (by_exp калибровки; None - нет данных или класс без полосы). Справочно, оценка"""
    ls = ((calib or {}).get("thermal") or {}).get("lame_sensitivity")
    if not ls or w.get("sigma_th_MPa") is None or w.get("sigma_mech_MPa") is None or not w.get("k_hub_used"):
        return None
    cp = dict(calib, thermal=dict(calib["thermal"], lame_sensitivity=dict(ls, band_exp=[p, p])))
    return S3.transfer_band(cp, w.get("wheel_class"), w["sigma_mech_MPa"], w["sigma_th_MPa"], w["k_hub_used"])


def transfer_summary(rows, calib=None):
    """колёса с пометкой k_hub_transfer (класса и сплава в оценке k_hub нет): сколько, по классу и сплаву, полоса переноса
    (k_hub_transfer_band - отношение k_hub по одному классу при показателе Ламе из полосы к k_hub колеса, оценка), то же при
    показателе вне полосы TRANSFER_P_OUT (band_p0_*, справочно) и u yield_c"""
    out = collections.defaultdict(lambda: dict(n=0, band_lo=None, band_hi=None, band_p0_lo=None, band_p0_hi=None, u_min=None,
                                               u_max=None))
    for r, w in _wheels_v35(rows):
        if not w.get("k_hub_transfer"):
            continue
        x = out[f"{w.get('wheel_class') or '?'}/{'solid' if w.get('solid') else 'tie'}/{w.get('group') or '?'}"]
        x["n"] += 1
        b = w.get("k_hub_transfer_band")
        if b:
            x["band_lo"] = b[0] if x["band_lo"] is None else min(x["band_lo"], b[0])
            x["band_hi"] = b[1] if x["band_hi"] is None else max(x["band_hi"], b[1])
            b0 = transfer_at_exp(calib, w, TRANSFER_P_OUT)
            if b0:
                x["band_p0_lo"] = b0["lo"] if x["band_p0_lo"] is None else min(x["band_p0_lo"], b0["lo"])
                x["band_p0_hi"] = b0["hi"] if x["band_p0_hi"] is None else max(x["band_p0_hi"], b0["hi"])
        u = _util(w, "yield_c", w.get("k_hub_used"))
        if u is not None:
            x["u_min"] = u if x["u_min"] is None else min(x["u_min"], u)
            x["u_max"] = u if x["u_max"] is None else max(x["u_max"], u)
    return {k: _num(v) for k, v in sorted(out.items())}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--no-calib", action="store_true", help="без l1_calib_3d.json (правила C выключены и в наборе v35)")
    ap.add_argument("--prev", default=None, help="прежний recheck_l1_rules_KV-3.json - сравнение (строже / мягче) в --delta-out")
    ap.add_argument("--prev-label", default=None, help="метка прежнего пересчёта (коммит)")
    ap.add_argument("--delta-out", default=DELTA_OUT)
    ap.add_argument("--delta-only", action="store_true", help="без пересчёта: сравнить --prev с готовым --new")
    ap.add_argument("--new", default=None, help="с --delta-only: новый пересчёт (файл recheck_l1_rules_KV-3.json)")
    ap.add_argument("--new-label", default=None, help="с --delta-only: метка нового пересчёта (коммит)")
    a = ap.parse_args(argv)
    if a.delta_only:
        if not (a.prev and a.new):
            ap.error("--delta-only: нужны --prev и --new")
        npath = os.path.join(REPO, a.new) if not os.path.isabs(a.new) else a.new
        write_delta(json.load(open(a.prev, encoding="utf-8")), a.prev, a.prev_label,
                    json.load(open(npath, encoding="utf-8")), npath, a.new_label, a.delta_out)
        return 0
    calib = None if a.no_calib else S3.load_calib()
    calib_all = all_wheels_calib(calib)
    groups, sources = {}, []
    p50 = os.path.join(REPO, TOP50)
    d50 = json.load(open(p50, encoding="utf-8"))
    sources.append(dict(file=TOP50, sha256=_sha(p50), code_sha_l1=d50.get("code_sha"), what="итог L1 v3 (прогон 503a), 50 вариантов"))
    groups["top50"] = [dict(v, key=f"r{v['div_rank']:02d}_j{v['j']}") for v in d50["selected"]]
    for name, rel in CASES:
        p = os.path.join(REPO, rel)
        d = json.load(open(p, encoding="utf-8"))
        sources.append(dict(file=rel, sha256=_sha(p), what=f"файл случаев 3D {name} (записи уровня 1 + колёса L2/L3)"))
        groups[name] = d["cases"]
    out_rows, summary = {}, {}
    for g, vs in groups.items():
        rows = []
        for v in vs:
            res, det = variant(v, calib, calib_all)
            rows.append(dict(key=v["key"], j=v["j"], concept={k: v["concept"].get(k) for k in (
                "turb", "comp", "cool", "n_cool", "m_tw", "mat_tw", "m_cw", "mat_cw", "rotor_join", "nt", "npt")},
                rules=res, detail=_num(det)))
        out_rows[g] = rows
        summary[g] = summarize(rows)
    code = ["routes/gtu/funnel/recheck_l1_rules.py", "routes/gtu/funnel/strength_l1_3d.py", "routes/gtu/funnel/strength_l1.py",
            "routes/gtu/funnel/make_model.py", "routes/gtu/frame3/frame3_fea_results.json", "routes/gtu/platform/fea/materials.json",
            "routes/gtu/platform/fea/disk_results.json"]
    cf = S3.CALIB_FILE
    doc = dict(title="Правила прочности уровня 1 v3.5 по готовым записям KV-3 (без оптимизации)", date=datetime.date.today().isoformat(),
               method=__doc__.split("\n\n")[0] + " " + __doc__.split("\n\n")[2].replace("\n", " "),
               sets=dict(record="как записано в итоге L1 v3 (код прогона 503a)",
                         v2="действующий код до v3.5 (CREEP_PER_STAGE, K_T, «Ni» 8000, СТ K418) + пределы колёс v2.1 (U_comp, T_cw)",
                         v35_no_calib="v3.5 без правил калибровки 3D (B + D + плотность и сплав колёс как 3D) + пределы v2.1",
                         v35=("v3.5 полностью (B + C + D, калибровка l1_calib_3d.json; k_hub по решению l3_gate 10.12.2026 - "
                              "вариант c, принято как рекомендованное: у цельных колёс k_hub_l3raw, на стяжке - общий) + пределы v2.1"),
                         v35_all=("справочно: v3.5 с калибровкой по всем колёсам 3D, с пометками артефакта, без поправки Ламе "
                                  "(l1_calib_3d.json reference.all_wheels) - чувствительность к исключению артефактов"),
                         v35_class=("справочно, не принято: v3.5 с k_hub по классу колеса (l1_calib_3d.json "
                                    "k_hub_by_class: двустороннее 1-й ступени / одностороннее)"),
                         v35_common=("справочно (варианты a и b решения l3_gate; набор v35 до 10.12.2026): v3.5 с общим k_hub у "
                                     "всех колёс, у цельных - с поправкой Ламе на ложное отверстие, мягче v35 на цельных колёсах")),
               calib=dict(S3.calib_brief(calib), sha256=_sha(cf) if os.path.isfile(cf) and calib else None,
                          all_wheels=dict(C_te=calib_all["C_te"], k_hub=calib_all["k_hub"]) if calib_all else None,
                          l3raw=dict(k_hub=l3raw_k(calib), applies_to="цельные колёса (rotor_join «заодно», «сварка»); на стяжке - общий k_hub",
                                     in_sets=["v35"] if S3.HUB_K_MODE == "l3raw_solid" else [])
                          if l3raw_k(calib) is not None else None),
               summary=summary,
               alternatives=dict(how=("v35 - действующий набор (l3_gate вариант c: у цельных колёс k_hub_l3raw); справочно: "
                                      "v35_class - k_hub по классу колеса (k_hub_by_class), v35_common - общий k_hub у всех колёс (у "
                                      "цельных - с поправкой Ламе; варианты a и b); отказы yield_cN - вариант × ступень, по классу колеса "
                                      "(double - двустороннее 1-й ступени), по сплаву и по соединению (solid - цельный ротор, tie - на "
                                      "стяжке)"),
                                 blade_mid_est={g: blade_mid_summary(rows) for g, rows in out_rows.items()},
                                 k_hub_transfer={g: transfer_summary(rows, calib) for g, rows in out_rows.items()},
                                 **{g: alternatives(rows) for g, rows in out_rows.items()}),
               groups=out_rows, sources=sources,
               code=[dict(file=f, sha256=_sha(os.path.join(REPO, f))) for f in code],
               caveats=["точка варианта не переоптимизирована: допустимую точку по правилам v3.5 оптимизатор мог бы найти (или нет)",
                        "диски и радиальная турбина - из записи (v3.5 их не меняет; диск СТ считан при прежней худшей ступени)",
                        "ступени осевого компрессора (ОЦ) - U_comp не проверяется: в записи нет одномерной модели осевой ступени",
                        "калибровка C - предварительная (статус - calib.status); k_hub, c_th и C_te - по колёсам 3D без исключающих "
                        "пометок артефакта на сетке base, как вердикт 3D (k_hub - в базе запасов yr_3D/yr_L1 при σ0,2(T1), σ_L1 = "
                        "σ_мех + c_th·σ_th, у цельных колёс - с поправкой Ламе на ложное отверстие); против сетки fine k_hub и C_te "
                        "ниже (l1_calib_3d.json mesh_basis); v35_all - по всем колёсам без поправок, справочно",
                        "тепловой член c_th·σ_th переносит k_hub между сплавами: колёс Al одностороннего и Ni двустороннего класса в "
                        "оценке нет (l1_calib_3d.json thermal.not_covered, пометка k_hub_transfer в детали колеса); у одностороннего "
                        "класса c_th не отделяется от оценки Ламе (сплав смешан с соединением: Ni - цельные, Ti64 - на стяжке), полоса "
                        "переноса - k_hub_transfer_band детали и alternatives.k_hub_transfer (l1_calib_3d.json thermal.lame_sensitivity) "
                        "- оценка; при показателе Ламе 0 (ложное отверстие не повышает напряжение - вне полосы, физически не "
                        "ожидается) - alternatives.k_hub_transfer band_p0_lo/band_p0_hi, справочно",
                        "k_hub на стяжке общий: к двусторонним колёсам 1-й ступени строже 3D (l1_calib_3d.json "
                        "k_hub_by_class.double.over_common); по классу - набор v35_class, справочно (не принято)",
                        "вердикт 3D L3 судит цельные колёса по сырому yr (с ложным отверстием): решение l3_gate 10.12.2026 - вариант c "
                        "(принято как рекомендованное), у цельных колёс набор v35 берёт k_hub_l3raw (база вердикта L3, без поправки "
                        "Ламе); набор v35_common - общий k_hub с поправкой Ламе (варианты a и b), справочно; если 3D цельного колеса без "
                        "ложного отверстия подтвердит поправку Ламе, правило смягчается до общего k_hub (вариант a)",
                        "пик лопатки в середине пера te_c не описывает: прохождение te_c от этой формы не защищает; blade_mid_est = "
                        "te_ratio·blade_mid_check.ratio_max - оценка, не проверено; в наборе v35 - мягкий флаг blade_mid_cN (поле soft, "
                        "не отказ), колёса с оценкой > 1 - alternatives.blade_mid_est.over_1_list (ранняя проверка L2/3D)",
                        "σ0,2 никелевых колёс - оценка σ0,2(20)·σв(T)/σв(20) по IN-713C; Ti64 - деформируемый (литого в данных нет); Al - "
                        "таблица materials3d.AL (2618-T61 по памяти справочника, не проверено, оценка)"])
    path = os.path.join(REPO, a.out) if not os.path.isabs(a.out) else a.out
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
        fh.write("\n")
    if a.prev:
        write_delta(json.load(open(a.prev, encoding="utf-8")), a.prev, a.prev_label, doc, path, a.new_label, a.delta_out)
    for g, s in summary.items():
        print(g, " ".join(f"{k}: {v['passed']}/{v['n']}" for k, v in s.items()))
        print("   альтернативы k_hub:", {k: (x["passed"], x["yield_c_fail_by_class"]) for k, x in doc["alternatives"][g].items()})
        for k in ("v2", "v35"):
            print(f"   {k}:", {f: (x["variants"], x["only_reason"], x["excess_median"]) for f, x in s[k]["reasons"].items()})
    print("->", _rel(path))
    return 0


if __name__ == "__main__":
    sys.exit(main())
