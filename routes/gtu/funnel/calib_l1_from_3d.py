"""Калибровка правил прочности колёс компрессора уровня 1 (v3.5, strength_l1_3d) по итогам 3D (fea_mass): l1_calib_3d.json.

По каждому колесу компрессора, посчитанному 3D (статика при 100 % частоты, «осреднённый пик» post3d):
  * корень выходной кромки: C = σ_лопатки,3D / (ρU2²·(b2/D2)²·sin β2л) - ρ, D2, b2, β2л и частота - из сетки 3D (mesh, materials);
  * ступица (решение D2 07.12.2026): k_yr = yr_3D / yr_L1 - отношение ЗАПАСОВ, в той же базе, что правило yield_cN:
    yr_3D = σ_ступицы,3D/σ0,2(T у пика) (post3d yield_ratio_avg; у цельного колеса - с поправкой Ламе, см. ниже), yr_L1 =
    σ_L1/σ0,2(T1) - strength_l1_3d.hub_yield_L1, та же функция, что у правила (σ_L1 - Мизес примера disk_results.json в масштабе
    ρU², плотность и сплав колеса как 3D; σ0,2 при T входа колеса - решение D3 09.12.2026: пик 3D у расточки лежит при T входа,
    и k_yr ≈ k_L1 переносится между сплавами). Правило yr_L1 <= 1/k_hub при k_hub = k_yr колеса даёт ровно yr_3D <= 1.
    Отношения напряжений k_L1 = σ_3D/σ_L1 и (если есть итог L2, disk.py) k_L2 = σ_3D/σ_L2 (σ_L2 приведено к плотности 3D: в L2
    никелевое колесо - IN-713C, 7916) - справочно.
Пометки артефактов 3D - таблица ARTIFACTS (правило 4 - порог и формула таблицей). Пометка действует на ту величину, которую
калибрует область пика (пик ступицы -> k_hub, пик лопатки -> C_te): action "exclude" - колесо исключается из верхней оценки
этой величины, action "correct" - величина колеса делится на множитель формулы (поправка Ламе на ложное отверстие цельного
колеса). Колесо с пометкой пишется в файл со своими числами (yr_3D до и после поправки). Верхняя оценка - наибольшее по колёсам
без исключающих пометок, общее для всех сплавов (правило одно); по группам сплава (Ti64 / Ni / Al) - справочно (by_group);
по всем колёсам без поправок и исключений - справочно (reference.all_wheels). Это оценка: 3D-пик зависит от сетки (радиус
осреднения 1,5 элемента, галтелей нет; изменение пика на сетке fine - conv_fine у каждого колеса).

Вход: слитые итоги 3D (fea3d_results_*.json.gz: поля cases и variants) или части (*.json.gz: cases_file и results) - любые файлы
с этими полями; файлы случаев (fea3d_cases_l3_v33.json, *_v34_choke.json) - по имени из итога. Одна и та же деталь берётся один
раз: повтор определяется по отпечатку входа 3D (input_fp: сетка без времени, материалы, поле температур, частота, код fea_mass) -
так и часть со слитым итогом одного прогона, и колесо, посчитанное в двух отборах с одинаковой геометрией (args_fp отборов
различаются полем incidence None / 0,0, сетка та же); повтор - в поле duplicates (берётся первый по порядку файлов).

  python3 routes/gtu/funnel/calib_l1_from_3d.py                       # итоги bfd5 (v3.3) и ef60 (v3.4) -> routes/gtu/funnel/l1_calib_3d.json
  python3 routes/gtu/funnel/calib_l1_from_3d.py --results 'routes/gtu/fea_mass/**/fea3d_results_*.json.gz' --dry-run
"""
import argparse
import datetime
import glob
import gzip
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(GTU))
FEA_MASS = os.path.join(GTU, "fea_mass")
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import strength_l1 as ST         # noqa: E402
import strength_l1_3d as S3      # noqa: E402

DEFAULT_RESULTS = ("routes/gtu/fea_mass/l3_v33/fea3d_results_l3_v33.json.gz",                 # 3D L3 v3.3, прогон 20261206T225216Z-bfd5
                   "routes/gtu/fea_mass/l3_v34_choke/fea3d_results_l3_v34_choke.json.gz")     # 3D L3 v3.4 choke, прогон 20261207T004104Z-ef60
DEFAULT_L2 = "routes/gtu/funnel/aws/l2_v31/funnel_l2_results.json"
L2_RHO = {"ti64": "ti64", "in713c": "in713c"}       # плотность L2 (disk.py) - materials.json по ключу данных


def lame_mises(r_peak, r_bore):
    """множитель Ламе по Мизесу у отверстия радиуса a во вращающемся тонком диске при a << r << r2 (плоское напряжение):
    σθ = S·(1 + a²/r²), σr = S·(1 − a²/r²) против σθ = σr = S у сплошного диска -> σ_Мизес/S = √(1 + 3·(a/r)⁴). Оценка: колесо - не
    тонкий диск, член r²/r2² отброшен (у пиков 3D r/r2 <= 0,1, поправка ≤ 1 %)"""
    x = (float(r_bore) / max(float(r_peak), float(r_bore))) ** 2
    return math.sqrt(1.0 + 3.0 * x * x)


CORRECTIONS = {"lame_mises": (lame_mises, "yr_3D / √(1 + 3·(r_отв/r_пика)⁴) - множитель Ламе по Мизесу у отверстия (тонкий диск, "
                                          "r_отв << r_пика << r2; оценка)")}

# Пометки артефактов 3D (правило 4 - порог и формула таблицей). region - область пика post3d, measure - величина пика, op/lim -
# условие пометки (op None - всегда, если выполнено when), when - условие применимости по сетке, affects - калибруемая величина,
# action - exclude (колесо исключается из верхней оценки affects) или correct (величина колеса делится на множитель formula).
# Пороги - оценка по 32 колёсам bfd5 и ef60: пик ступицы у расточки - r/r2 <= 0,1, на ободе - 1,000; у ложного отверстия -
# 2,0-2,24 r_отв при исключении fea_mass 2·r_отв (fea_mass.py:270), там его объясняет Ламе (+6-9 % по Мизесу), а не ложная
# концентрация целиком; сходимость пика ступицы на сетке fine - у колёс оценки до 10 %, у несошедшихся пиков 25-65 %; пик лопатки
# у корня кромки - r/r2 0,96-1,0, в середине пера - 0,37-0,57.
ARTIFACTS = (
    dict(code="bore_edge", region="hub", action="correct", affects="k_hub", measure="r_peak/r_bore", op=None, lim=None,
         when="bore == core", formula="lame_mises",
         text="цельное колесо (bore = core): у 3D-сетки ложное технологическое отверстие r_отв (geom3d core_bore_r1h; fea_mass "
              "исключает 2·r_отв) - пик ступицы у его границы завышен на множитель Ламе по Мизесу; yr_3D делится на него (до 09.12 - "
              "исключение пика целиком, хотя отверстие объясняет 6-9 %)"),
    dict(code="hub_unconverged", region="hub", action="exclude", affects="k_hub", measure="|conv vm_hub_avg|", op=">", lim=0.15,
         when=None, formula=None,
         text="пик ступицы не сошёлся по сетке: |σ_fine/σ_base − 1| > 15 % (conv vm_hub_avg итога 3D)"),
    dict(code="hub_rim", region="hub", action="exclude", affects="k_hub", measure="r_peak/r2", op=">=", lim=0.95, when=None,
         formula=None, text="пик «ступицы» на ободе r = r2 (у выходной кромки, а не у расточки: правило текучести ступицы его не "
                            "описывает)"),
    dict(code="blade_mid", region="blade", action="exclude", affects="C_te", measure="r_peak/r2", op="<", lim=0.9, when=None,
         formula=None, text="пик лопатки в середине пера, а не у корня выходной кромки (правило te_cN его не описывает)"),
)
_OPS = {"<=": lambda x, y: x <= y, ">=": lambda x, y: x >= y, "<": lambda x, y: x < y, ">": lambda x, y: x > y}


def _rel(p):
    return os.path.relpath(os.path.realpath(p), REPO)


def _sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def _load(p):
    with (gzip.open(p, "rt", encoding="utf-8") if p.endswith(".gz") else open(p, encoding="utf-8")) as fh:
        return json.load(fh)


def _r(x, k=5):
    return float(f"{x:.{k}g}") if isinstance(x, float) and math.isfinite(x) else x


def _step100(part):
    for st in (part.get("static") or {}).get("steps") or []:
        if abs(float(st.get("rpm_frac", 0.0)) - 1.0) < 1e-9:
            return st
    return None


def _measure(name, mesh, reg, conv=None):
    """величина пика для таблицы ARTIFACTS (None - не определена у этой сетки или нет данных сходимости)"""
    if name == "|conv vm_hub_avg|":
        c = (conv or {}).get("vm_hub_avg")
        return abs(float(c)) if isinstance(c, (int, float)) else None
    r = float(reg["at"]["r"])
    if name == "r_peak/r2":
        return r / float(mesh["r2"])
    if name == "r_peak/r_bore":
        return r / float(mesh["r_bore"]) if mesh.get("r_bore") else None
    raise KeyError(name)


def artifact_flags(mesh, regions, table=ARTIFACTS, conv=None):
    """пометки артефактов 3D колеса по таблице: [dict(code, region, action, affects, measure, value, op, lim, formula, factor, text)].
    conv - сходимость детали по сетке итога 3D (fine/base − 1; conv[part_id])"""
    out = []
    for a in table:
        if a["when"] == "bore == core" and mesh.get("bore") != "core":
            continue
        reg = regions.get(a["region"])
        if not reg:
            continue
        x = _measure(a["measure"], mesh, reg, conv)
        if x is None or (a["op"] is not None and not _OPS[a["op"]](x, a["lim"])):
            continue
        f = dict(code=a["code"], region=a["region"], action=a["action"], affects=a["affects"], measure=a["measure"], value=_r(x, 4),
                 op=a["op"], lim=a["lim"], formula=a.get("formula"), text=a["text"])
        if a.get("formula"):
            f["factor"] = _r(CORRECTIONS[a["formula"]][0](float(reg["at"]["r"]), float(mesh["r_bore"])), 6)
        out.append(f)
    return out


def correction(flags, what):
    """произведение множителей поправок (action correct) колеса для калибруемой величины what"""
    k = 1.0
    for f in flags:
        if f.get("action") == "correct" and f["affects"] == what:
            k *= float(f["factor"])
    return k


def input_fp(part, code_sha=None):
    """отпечаток входа 3D детали: сетка (без времени построения), материалы, поле температур, частота, ступень и код fea_mass.
    Одинаковый отпечаток - та же деталь, посчитанная дважды (часть и слитый итог; два отбора с той же геометрией колеса)"""
    mesh = {k: v for k, v in (part.get("mesh") or {}).items() if not k.startswith("t_")}
    d = dict(mesh=mesh, materials=part.get("materials"), T_field=(part.get("T_field") or {}).get("spec"), rpm=part.get("rpm"),
             stage=part.get("stage"), role=part.get("role"), kind=part.get("kind"), alloy=part.get("alloy"), code_sha=code_sha)
    return hashlib.sha256(json.dumps(d, sort_keys=True, ensure_ascii=False).encode()).hexdigest()[:16]


def _run_label(cases_file):
    """короткая метка отбора по имени файла случаев: fea3d_cases_l3_v33.json -> l3_v33"""
    b = os.path.basename(cases_file)
    return b[len("fea3d_cases_"):-len(".json")] if b.startswith("fea3d_cases_") and b.endswith(".json") else b


def _doc_parts(doc):
    """(файл случаев, итоги вариантов) части (cases_file, results) или слитого итога (cases, variants)"""
    cf = doc.get("cases_file") or (doc.get("cases") if isinstance(doc.get("cases"), str) else None)
    return cf, (doc.get("results") if doc.get("results") is not None else doc.get("variants")) or []


def wheel_rows(results_paths, l2_path=None, cases_dir=None, duplicates=None):
    """колёса компрессора 3D -> строки калибровки; источники (файлы и sha256). Файл случаев - по имени из итога в cases_dir
    (по умолчанию routes/gtu/fea_mass). duplicates (список) - куда записать повторы (тот же input_fp)"""
    cases_cache, rows, seen, sources = {}, [], {}, []
    dup = duplicates if duplicates is not None else []
    l2 = {}
    if l2_path and os.path.isfile(l2_path):
        l2 = {r["key"]: r for r in _load(l2_path).get("rows") or []}
        sources.append(dict(file=_rel(l2_path), sha256=_sha(l2_path), what="итог L2 (disk.py): rows[key].fea[compN].vm_max_MPa - справочно"))
    mats = ST._data()["mats"]
    for p in results_paths:
        doc = _load(p)
        cf, results = _doc_parts(doc)
        if not cf:
            continue
        cpath = os.path.join(cases_dir or FEA_MASS, os.path.basename(cf))
        if cpath not in cases_cache:
            cd = _load(cpath)
            cases_cache[cpath] = {c["key"]: c for c in cd["cases"]}
            sources.append(dict(file=_rel(cpath), sha256=_sha(cpath), what="файл случаев 3D (концепция, прочность уровня 1, колёса)"))
        cases = cases_cache[cpath]
        run = _run_label(cf)
        used = False
        for res in results:
            c = cases.get(res.get("key"))
            if c is None:
                continue
            solid = c["concept"].get("rotor_join") in ("заодно", "сварка")
            conv = res.get("conv") or {}
            for part in res.get("parts") or []:
                if part.get("role") != "comp" or part.get("kind") != "wheel":
                    continue
                st = _step100(part)
                if not st or "blade" not in st.get("regions", {}) or "hub" not in st.get("regions", {}):
                    continue
                fp = input_fp(part, doc.get("code_sha"))
                here = dict(source=_rel(p), run=run, key=res["key"], part=part["id"], args_fp=part.get("args_fp"))
                if fp in seen:
                    first = seen[fp]
                    same = first["static"] == st["regions"]
                    dup.append(dict(input_fp=fp, kept={k: first[k] for k in ("source", "run", "key", "part", "args_fp")}, dropped=here,
                                    same_static_100=same,
                                    note=("та же деталь (тот же отпечаток входа 3D): числа статики 100 % совпадают" if same else
                                          "тот же отпечаток входа 3D, но числа статики различаются - взята первая")))
                    continue
                seen[fp] = dict(here, static=st["regions"])
                used = True
                m, reg = part["mesh"], st["regions"]
                pconv = conv.get(part["id"]) or {}
                k = int(part["stage"]) - 1
                sc = next((w for w in c["strength"]["comp"] if int(w.get("stage") or 0) == k + 1), None) or c["strength"]["comp"][k]
                T1, T2 = float(sc["T_in_C"]), float(sc["T_out_C"])
                rho_b = float(part["materials"]["BLADE"]["rho"])
                rho_h = float(part["materials"]["HUB"]["rho"])
                D2, b2, beta = float(m["D2"]), float(m["b2"]), float(m["beta2b"])
                U2 = math.pi * D2 * float(part["rpm"]) / 60.0
                f_te = rho_b * U2 ** 2 * (b2 / D2) ** 2 * math.sin(math.radians(abs(beta))) / 1e6
                sb, sh = float(reg["blade"]["vm_peak_avg_MPa"]), float(reg["hub"]["vm_peak_avg_MPa"])
                hy = S3.hub_yield_L1(sc.get("mat") or c["concept"].get("mat_cw"), c["concept"].get("mat_tw"), U2, T1, T2, solid)
                flags = artifact_flags(m, reg, conv=pconv)
                f_hub = correction(flags, "k_hub")
                yr3 = reg["hub"].get("yield_ratio_avg")
                yr3c = float(yr3) / f_hub if yr3 is not None else None
                k_yr = yr3c / hy["yr_L1"] if hy["yr_L1"] and yr3c is not None else None
                k_yr_raw = float(yr3) / hy["yr_L1"] if hy["yr_L1"] and yr3 is not None else None
                row = dict(source=_rel(p), run=run, cases_file=os.path.basename(cf), key=res["key"], part=part["id"],
                           alloy=part.get("alloy"), group=hy["group"], input_fp=fp, args_fp=part.get("args_fp"),
                           rho_3d=rho_b, solid=solid, bore=m.get("bore"), r_bore=m.get("r_bore"), r2=m.get("r2"), rpm=float(part["rpm"]),
                           D2=D2, b2_D2=_r(b2 / D2), beta2b=beta, U2=_r(U2), T_in_C=_r(T1), T_out_C=_r(T2),
                           blade=dict(sigma_3d_MPa=sb, at_r_r2=_r(float(reg["blade"]["at"]["r"]) / float(m["r2"])),
                                      yr_3d=reg["blade"].get("yield_ratio_avg"), formula_MPa=_r(f_te), C=_r(sb / f_te),
                                      conv_fine=pconv.get("vm_blade_avg")),
                           hub=dict(sigma_3d_MPa=sh, at_r_m=float(reg["hub"]["at"]["r"]), at_r_r2=_r(float(reg["hub"]["at"]["r"]) / float(m["r2"])),
                                    yr_3d=yr3, T_at_C=reg["hub"]["at"].get("T_C"), correction=_r(f_hub, 6), yr_3d_corr=_r(yr3c),
                                    sigma_L1_MPa=_r(hy["sigma_L1_MPa"]), rho_L1=hy["rho"], T_ys_C=_r(hy["T_hub_C"]),
                                    ys_L1_MPa=_r(hy["ys_hub_MPa"]), ys_basis=hy["ys_basis"], yr_L1=_r(hy["yr_L1"]), k_yr=_r(k_yr),
                                    k_yr_raw=_r(k_yr_raw), k_L1=_r(sh / hy["sigma_L1_MPa"]), k_L1_corr=_r(sh / f_hub / hy["sigma_L1_MPa"]),
                                    no_k_yr=None if k_yr is not None else
                                    (f"{hy['alloy']}: {hy['ys_basis']}" if not hy["yr_L1"] else "нет yield_ratio_avg ступицы в итоге 3D"),
                                    conv_fine=pconv.get("vm_hub_avg")),
                           flags=flags)
                l2v = ((l2.get(res["key"]) or {}).get("fea") or {}).get(part["id"]) or {}
                if l2v.get("vm_max_MPa") and hy["key"] in L2_RHO and run == "l3_v33":
                    rho_l2 = float(mats[L2_RHO[hy["key"]]]["density"])
                    s2 = float(l2v["vm_max_MPa"]) * rho_h / rho_l2
                    row["hub"].update(sigma_L2_MPa=float(l2v["vm_max_MPa"]), rho_L2=rho_l2, sigma_L2_at_rho3d_MPa=_r(s2), k_L2=_r(sh / s2))
                rows.append(row)
        if used:
            sources.append(dict(file=_rel(p), sha256=_sha(p), code_sha_fea_mass=doc.get("code_sha"), run=doc.get("opts", {}).get("level"),
                                what="итог 3D (fea_mass): колёса компрессора, статика 100 %"))
    return rows, sources


def _plural(n, forms):
    """1 колесо, 2 колеса, 5 колёс"""
    n10, n100 = n % 10, n % 100
    return forms[0] if n10 == 1 and n100 != 11 else (forms[1] if 2 <= n10 <= 4 and not 12 <= n100 <= 14 else forms[2])


def _spread(xs):
    xs = [x for x in xs if isinstance(x, (int, float))]
    if not xs:
        return None
    return dict(min=_r(min(xs)), max=_r(max(xs)), mean=_r(sum(xs) / len(xs)), n=len(xs))


def _name(r):
    return f"{r.get('run') or _run_label(r.get('cases_file') or '')}:{r['key']}/{r['part']}"


def _excluded(r, what):
    """коды пометок колеса, исключающих его из верхней оценки what (C_te | k_hub)"""
    return [f["code"] for f in r["flags"] if f["affects"] == what and f.get("action", "exclude") == "exclude"]


def upper(rows, what, value):
    """верхняя оценка what по колёсам без исключающих пометок: (наибольшее, колесо, использованные, исключённые, без значения).
    value(row) -> число или None"""
    used, excl, none = [], [], []
    for r in rows:
        v = value(r)
        if v is None:
            none.append(_name(r))
        elif _excluded(r, what):
            excl.append(dict(wheel=_name(r), value=v, flags=_excluded(r, what)))
        else:
            used.append((v, _name(r)))
    if not used:
        return None, None, [], excl, none
    v, who = max(used)
    return v, who, [n for _, n in used], excl, none


def by_group(rows):
    """справочно: верхние оценки C_te и k_hub по группам сплава (Ti64 / Ni / Al) - тем же правилом исключений"""
    out = {}
    for g in sorted({r.get("group") for r in rows if r.get("group")}):
        rg = [r for r in rows if r.get("group") == g]
        C, Cf, Cu, _, _ = upper(rg, "C_te", lambda r: r["blade"]["C"])
        K, Kf, Ku, _, _ = upper(rg, "k_hub", lambda r: r["hub"].get("k_yr"))
        out[g] = dict(n_wheels=len(rg), C_te=C, C_te_from=Cf, n_used_C_te=len(Cu), k_hub=K, k_hub_from=Kf, n_used_k_hub=len(Ku),
                      k_yr_used=_spread([r["hub"]["k_yr"] for r in rg if _name(r) in set(Ku)]),
                      k_L1_over_k_yr=_spread([r["hub"]["k_L1_corr"] / r["hub"]["k_yr"] for r in rg if _name(r) in set(Ku)]))
    return out


def calibrate(rows, sources, duplicates=None):
    if not rows:
        raise SystemExit("нет колёс компрессора в итогах 3D - калибровать нечем")
    C_te, C_from, C_used, C_excl, _ = upper(rows, "C_te", lambda r: r["blade"]["C"])
    k_hub, k_from, k_used, k_excl, k_none = upper(rows, "k_hub", lambda r: r["hub"].get("k_yr"))
    all_C = max(rows, key=lambda r: r["blade"]["C"])
    with_k = [r for r in rows if r["hub"].get("k_yr_raw") is not None]
    all_k = max(with_k, key=lambda r: r["hub"]["k_yr_raw"]) if with_k else None
    used_set = set(k_used)
    k_s_used = [r["hub"]["k_L1_corr"] for r in rows if _name(r) in used_set]
    corrected = [dict(wheel=_name(r), factor=r["hub"]["correction"], yr_3d=r["hub"]["yr_3d"], yr_3d_corr=r["hub"]["yr_3d_corr"],
                      k_yr_raw=r["hub"]["k_yr_raw"], k_yr=r["hub"]["k_yr"], used=_name(r) in used_set)
                 for r in rows if r["hub"].get("correction") not in (None, 1.0)]
    n = len(rows)
    nvar = len({(r["cases_file"], r["key"]) for r in rows})
    runs = sorted({r.get("run") for r in rows if r.get("run")})
    grp = by_group(rows)
    code = ["routes/gtu/funnel/calib_l1_from_3d.py", "routes/gtu/funnel/strength_l1_3d.py", "routes/gtu/funnel/strength_l1.py",
            "routes/gtu/platform/fea/disk_results.json", "routes/gtu/platform/fea/materials.json"]
    kf = next((r for r in rows if _name(r) == k_from), None)
    return dict(
        title="Калибровка правил прочности колёс компрессора уровня 1 (v3.5) по 3D",
        date=datetime.date.today().isoformat(),
        status=(f"предварительно, {n} {_plural(n, ('колесо', 'колеса', 'колёс'))} "
                f"({nvar} {_plural(nvar, ('вариант', 'варианта', 'вариантов'))}; {', '.join(runs)})"),
        n_wheels=n, n_variants=nvar, runs=runs,
        C_te=C_te, C_te_from=C_from, k_hub=k_hub, k_hub_from=k_from, k_hub_from_group=kf.get("group") if kf else None,
        k_hub_basis=S3.HUB_BASIS, k_hub_ys_T=S3.HUB_YS_T,
        n_used=dict(C_te=len(C_used), k_hub=len(k_used)),
        excluded=dict(C_te=C_excl, k_hub=k_excl, k_hub_no_value=k_none,
                      rule="пометка с action exclude исключает колесо из оценки величины, которую калибрует область пика (ARTIFACTS: "
                           "пик ступицы -> k_hub, пик лопатки -> C_te); k_hub_no_value - нет σ0,2 сплава или yr_3D"),
        corrected=dict(k_hub=corrected, rule="пометка с action correct: yr_3D колеса делится на множитель формулы (ARTIFACTS, "
                                             "CORRECTIONS); k_yr - после поправки, k_yr_raw - до"),
        duplicates=list(duplicates or []),
        artifacts=[{k: a[k] for k in ("code", "region", "action", "affects", "measure", "op", "lim", "when", "formula", "text")}
                   for a in ARTIFACTS],
        corrections={k: v[1] for k, v in CORRECTIONS.items()},
        rule=dict(te="σ_te = C_te·ρU2²·(b2/D2)²·sin β2л <= σ0,2(T2) (strength_l1_3d.wheel_rules, te_cN)",
                  hub=("yr_L1 = σ_L1/σ0,2(T1) <= 1/k_hub (yield_cN; strength_l1_3d.hub_yield_L1 - та же функция, что у калибровки); "
                       "k_hub в базе запасов при σ0,2(T1): k_yr = yr_3D/yr_L1, yr_3D = σ_3D/σ0,2(T у пика) (у цельных колёс - "
                       "с поправкой Ламе) - yr_L1·k_hub = yr_3D колеса оценки"),
                  decisions="D2 (07.12.2026): текучесть ступицы - жёсткое правило в базе запасов, артефакты 3D - не в оценке; D3 "
                            "(09.12.2026, принято как рекомендованное): σ0,2 правила и калибровки - при T1 (там пик 3D), поправка "
                            "Ламе вместо исключения пика у ложного отверстия, исключение - только несошедшийся пик; Al - таблица "
                            "σ0,2 materials3d.AL (не проверено, оценка)"),
        how=("верхняя оценка - наибольшее по колёсам без исключающих пометок артефакта 3D, общее для всех сплавов; C = σ_лопатки,3D/"
             "(ρU2²(b2/D2)² sin β2л), k_yr = yr_3D/yr_L1; σ_3D - «осреднённый пик» post3d при 100 % частоты (радиус 1,5 элемента, "
             "галтелей нет - зависит от сетки; изменение на fine - conv_fine у каждого колеса). Оценка"),
        by_group=grp,
        spread=dict(C=_spread([r["blade"]["C"] for r in rows]), k_yr=_spread([r["hub"].get("k_yr") for r in rows]),
                    k_L1=_spread([r["hub"].get("k_L1") for r in rows]), k_L2=_spread([r["hub"].get("k_L2") for r in rows]),
                    k_L1_over_k_yr=_spread([r["hub"]["k_L1_corr"] / r["hub"]["k_yr"] for r in rows if r["hub"].get("k_yr")]),
                    C_used=_spread([r["blade"]["C"] for r in rows if _name(r) in set(C_used)]),
                    k_yr_used=_spread([r["hub"]["k_yr"] for r in rows if _name(r) in used_set])),
        reference=dict(
            all_wheels=dict(C_te=all_C["blade"]["C"], C_te_from=_name(all_C), k_hub=all_k["hub"]["k_yr_raw"] if all_k else None,
                            k_hub_from=_name(all_k) if all_k else None,
                            note="справочно: наибольшее по всем колёсам, с пометками, без поправок и исключений (recheck_l1_rules.py, "
                                 "набор v35_all)"),
            stress_basis=dict(k_L1_max_used=_r(max(k_s_used)) if k_s_used else None,
                              note="справочно: отношение напряжений σ_3D/σ_L1 (после поправки Ламе) по тем же колёсам - при σ0,2(T1) "
                                   "k_yr ≈ k_L1 (пик 3D при T1); правилом не используется")),
        wheels=rows, sources=sources,
        code=[dict(file=f, sha256=_sha(os.path.join(REPO, f))) for f in code],
        note=("перезаписывается по слитым итогам 3D: python3 routes/gtu/funnel/calib_l1_from_3d.py [--results <fea3d_results_*.json.gz> "
              "...]; правила v3.5 читают C_te, k_hub, k_hub_basis и k_hub_ys_T из этого файла (нет файла - правила выключены; k_hub в "
              "другой базе или при другой температуре σ0,2 - правило текучести ступицы выключено)"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--results", nargs="*", default=list(DEFAULT_RESULTS), help="итоги 3D (glob, относительно корня репозитория)")
    ap.add_argument("--l2", default=DEFAULT_L2, help="итог L2 с fea.compN.vm_max_MPa ('' - без L2)")
    ap.add_argument("--out", default=S3.CALIB_FILE)
    ap.add_argument("--dry-run", action="store_true", help="только напечатать, файл не писать")
    a = ap.parse_args(argv)
    paths = []
    for g in a.results:
        for p in sorted(glob.glob(os.path.join(REPO, g) if not os.path.isabs(g) else g, recursive=True)):
            if os.path.realpath(p) not in paths:
                paths.append(os.path.realpath(p))
    dups = []
    rows, sources = wheel_rows(paths, os.path.join(REPO, a.l2) if a.l2 else None, duplicates=dups)
    doc = calibrate(rows, sources, dups)
    for r in rows:
        print(f"{_name(r)} {r['alloy']}: C {r['blade']['C']:.1f}, k_yr {r['hub'].get('k_yr')} (без поправки {r['hub'].get('k_yr_raw')}), "
              f"k_L1 {r['hub']['k_L1']:.3f}, пометки {','.join(f['code'] for f in r['flags']) or '-'}")
    for d in dups:
        print(f"повтор: {d['dropped']['run']}:{d['dropped']['key']}/{d['dropped']['part']} = {d['kept']['run']}:{d['kept']['key']}/"
              f"{d['kept']['part']} (input_fp {d['input_fp']}, статика совпадает: {d['same_static_100']})")
    print(f"C_te {doc['C_te']} ({doc['C_te_from']}, колёс {doc['n_used']['C_te']}), k_hub {doc['k_hub']} ({doc['k_hub_from']}, "
          f"колёс {doc['n_used']['k_hub']}, база {doc['k_hub_basis']} при σ0,2({doc['k_hub_ys_T']})); по группам: "
          + "; ".join(f"{g} C_te {v['C_te']} k_hub {v['k_hub']}" for g, v in doc["by_group"].items())
          + f"; по всем: C_te {doc['reference']['all_wheels']['C_te']}, k_hub {doc['reference']['all_wheels']['k_hub']}; {doc['status']}")
    if not a.dry_run:
        with open(a.out, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
            fh.write("\n")
        print("->", _rel(a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
