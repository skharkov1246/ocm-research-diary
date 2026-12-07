"""Калибровка правил прочности колёс компрессора уровня 1 (v3.5, strength_l1_3d) по итогам 3D (fea_mass): l1_calib_3d.json.

По каждому колесу компрессора, посчитанному 3D (статика при 100 % частоты, «осреднённый пик» post3d):
  * корень выходной кромки: C = σ_лопатки,3D / (ρU2²·(b2/D2)²·sin β2л) - ρ, D2, b2, β2л и частота - из сетки 3D (mesh, materials);
  * ступица (решение D2 07.12.2026): k_yr = yr_3D / yr_L1 - отношение ЗАПАСОВ, в той же базе, что правило yield_cN:
    yr_3D = σ_ступицы,3D/σ0,2(T у пика) (post3d yield_ratio_avg), yr_L1 = σ_L1/σ0,2(T_ср) - strength_l1_3d.hub_yield_L1, та же
    функция, что у правила (σ_L1 - Мизес примера disk_results.json в масштабе ρU², плотность и сплав колеса как 3D). Правило
    yr_L1 <= 1/k_hub при k_hub = k_yr колеса даёт ровно yr_3D <= 1. Отношения напряжений k_L1 = σ_3D/σ_L1 и (если есть итог L2,
    disk.py) k_L2 = σ_3D/σ_L2 (σ_L2 приведено к плотности 3D: в L2 никелевое колесо - IN-713C, 7916) - справочно: правило
    сравнивает запасы при T_ср, а пик 3D лежит у расточки при другой температуре (k_L1/k_yr колёс - spread.k_L1_over_k_yr).
Верхняя оценка - наибольшее по колёсам БЕЗ пометок артефакта 3D (таблица ARTIFACTS, порог - в таблице): пометка области пика
исключает колесо из оценки той величины, которую эта область калибрует (пик ступицы -> k_hub, пик лопатки -> C_te); колесо с
пометкой пишется в файл со своими числами; справочно - наибольшее по всем колёсам (reference.all_wheels) и k по напряжениям.
Колёса без σ0,2 (Al - в materials.json нет) k_yr не дают. Это оценка: 3D-пик зависит от сетки (радиус осреднения 1,5 элемента,
галтелей нет; изменение пика на сетке fine - conv_fine у каждого колеса). Статус - «предварительно» до итогов v3.4 (ef60).

Вход: слитые итоги 3D (fea3d_results_*.json.gz: поля cases и variants) или части (*.json.gz: cases_file и results) - любые файлы
с этими полями; файлы случаев (fea3d_cases_l3_v33.json, *_v34_choke.json) - по имени из итога. Повтор одной детали (часть и слитый
итог одного кода fea_mass) берётся один раз.

  python3 routes/gtu/funnel/calib_l1_from_3d.py                       # итог bfd5 (L3 v3.3) -> routes/gtu/funnel/l1_calib_3d.json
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

DEFAULT_RESULTS = ("routes/gtu/fea_mass/l3_v33/fea3d_results_l3_v33.json.gz",)   # 3D L3 v3.3, прогон 20261206T225216Z-bfd5
DEFAULT_L2 = "routes/gtu/funnel/aws/l2_v31/funnel_l2_results.json"
PENDING = "до итогов v3.4 ef60"  # статус калибровки: ждёт слитых итогов 3D L3 v3.4 (прогон ef60, ещё 16 колёс)
L2_RHO = {"ti64": "ti64", "in713c": "in713c"}       # плотность L2 (disk.py) - materials.json по ключу данных

# Пометки артефактов 3D (правило 4 - порог таблицей). region - область пика post3d, measure - величина пика, op/lim - условие
# пометки, when - условие применимости по сетке, excludes - калибровка, из верхней оценки которой колесо исключается. Пороги - оценка
# по 16 колёсам bfd5: пик ступицы у расточки - r/r2 <= 0,1, на ободе - 1,000; у ложного отверстия - 2,0-2,24 r_отв при исключении
# fea_mass 2·r_отв (fea_mass.py:211); пик лопатки у корня кромки - r/r2 0,96-1,0, в середине пера - 0,37-0,53.
ARTIFACTS = (
    dict(code="bore_edge", region="hub", excludes="k_hub", measure="r_peak/r_bore", op="<=", lim=2.5, when="bore == core",
         text="пик ступицы у границы исключения ложного технологического отверстия (fea_mass исключает 2·r_отв; концентрация там "
              "ложная - geom3d core_bore_r1h, у цельного колеса отверстия нет)"),
    dict(code="hub_rim", region="hub", excludes="k_hub", measure="r_peak/r2", op=">=", lim=0.95, when=None,
         text="пик «ступицы» на ободе r = r2 (у выходной кромки, а не у расточки: правило текучести ступицы его не описывает)"),
    dict(code="blade_mid", region="blade", excludes="C_te", measure="r_peak/r2", op="<", lim=0.9, when=None,
         text="пик лопатки в середине пера, а не у корня выходной кромки (правило te_cN его не описывает)"),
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


def _measure(name, mesh, reg):
    """величина пика для таблицы ARTIFACTS (None - не определена у этой сетки)"""
    r = float(reg["at"]["r"])
    if name == "r_peak/r2":
        return r / float(mesh["r2"])
    if name == "r_peak/r_bore":
        return r / float(mesh["r_bore"]) if mesh.get("r_bore") else None
    raise KeyError(name)


def artifact_flags(mesh, regions, table=ARTIFACTS):
    """пометки артефактов 3D колеса по таблице порогов: [dict(code, region, excludes, measure, value, op, lim, text)]"""
    out = []
    for a in table:
        if a["when"] == "bore == core" and mesh.get("bore") != "core":
            continue
        reg = regions.get(a["region"])
        if not reg:
            continue
        x = _measure(a["measure"], mesh, reg)
        if x is not None and _OPS[a["op"]](x, a["lim"]):
            out.append(dict(code=a["code"], region=a["region"], excludes=a["excludes"], measure=a["measure"], value=_r(x, 4),
                            op=a["op"], lim=a["lim"], text=a["text"]))
    return out


def _doc_parts(doc):
    """(файл случаев, итоги вариантов) части (cases_file, results) или слитого итога (cases, variants)"""
    cf = doc.get("cases_file") or (doc.get("cases") if isinstance(doc.get("cases"), str) else None)
    return cf, (doc.get("results") if doc.get("results") is not None else doc.get("variants")) or []


def wheel_rows(results_paths, l2_path=None, cases_dir=None):
    """колёса компрессора 3D -> строки калибровки; источники (файлы и sha256). Файл случаев - по имени из итога в cases_dir
    (по умолчанию routes/gtu/fea_mass)"""
    cases_cache, rows, seen, sources = {}, [], set(), []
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
                ident = (os.path.basename(cf), res["key"], part["id"], doc.get("code_sha"))
                if ident in seen:
                    continue
                st = _step100(part)
                if not st or "blade" not in st.get("regions", {}) or "hub" not in st.get("regions", {}):
                    continue
                seen.add(ident)
                used = True
                m, reg = part["mesh"], st["regions"]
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
                yr3 = reg["hub"].get("yield_ratio_avg")
                k_yr = float(yr3) / hy["yr_L1"] if hy["yr_L1"] and yr3 is not None else None
                row = dict(source=_rel(p), cases_file=os.path.basename(cf), key=res["key"], part=part["id"], alloy=part.get("alloy"),
                           rho_3d=rho_b, solid=solid, bore=m.get("bore"), r_bore=m.get("r_bore"), r2=m.get("r2"), rpm=float(part["rpm"]),
                           D2=D2, b2_D2=_r(b2 / D2), beta2b=beta, U2=_r(U2), T_in_C=_r(T1), T_out_C=_r(T2),
                           blade=dict(sigma_3d_MPa=sb, at_r_r2=_r(float(reg["blade"]["at"]["r"]) / float(m["r2"])),
                                      yr_3d=reg["blade"].get("yield_ratio_avg"), formula_MPa=_r(f_te), C=_r(sb / f_te),
                                      conv_fine=(conv.get(part["id"]) or {}).get("vm_blade_avg")),
                           hub=dict(sigma_3d_MPa=sh, at_r_m=float(reg["hub"]["at"]["r"]), yr_3d=yr3, T_at_C=reg["hub"]["at"].get("T_C"),
                                    sigma_L1_MPa=_r(hy["sigma_L1_MPa"]), rho_L1=hy["rho"], T_mean_C=_r(hy["T_mean_C"]),
                                    ys_L1_MPa=_r(hy["ys_mean_MPa"]), yr_L1=_r(hy["yr_L1"]), k_yr=_r(k_yr),
                                    k_L1=_r(sh / hy["sigma_L1_MPa"]), no_k_yr=None if k_yr is not None else
                                    (f"{hy['alloy']}: {hy['ys_basis']}" if not hy["yr_L1"] else "нет yield_ratio_avg ступицы в итоге 3D"),
                                    conv_fine=(conv.get(part["id"]) or {}).get("vm_hub_avg")),
                           flags=artifact_flags(m, reg))
                l2v = ((l2.get(res["key"]) or {}).get("fea") or {}).get(part["id"]) or {}
                if l2v.get("vm_max_MPa") and hy["key"] in L2_RHO:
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
    return f"{r['key']}/{r['part']}"


def _excluded(r, what):
    """коды пометок колеса, исключающих его из верхней оценки what (C_te | k_hub)"""
    return [f["code"] for f in r["flags"] if f["excludes"] == what]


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


def calibrate(rows, sources):
    if not rows:
        raise SystemExit("нет колёс компрессора в итогах 3D - калибровать нечем")
    C_te, C_from, C_used, C_excl, _ = upper(rows, "C_te", lambda r: r["blade"]["C"])
    k_hub, k_from, k_used, k_excl, k_none = upper(rows, "k_hub", lambda r: r["hub"].get("k_yr"))
    all_C = max(rows, key=lambda r: r["blade"]["C"])
    with_k = [r for r in rows if r["hub"].get("k_yr") is not None]
    all_k = max(with_k, key=lambda r: r["hub"]["k_yr"]) if with_k else None
    k_s_used = [r["hub"]["k_L1"] for r in rows if _name(r) in set(k_used)]
    n = len(rows)
    nvar = len({(r["cases_file"], r["key"]) for r in rows})
    code = ["routes/gtu/funnel/calib_l1_from_3d.py", "routes/gtu/funnel/strength_l1_3d.py", "routes/gtu/funnel/strength_l1.py",
            "routes/gtu/platform/fea/disk_results.json", "routes/gtu/platform/fea/materials.json"]
    return dict(
        title="Калибровка правил прочности колёс компрессора уровня 1 (v3.5) по 3D",
        date=datetime.date.today().isoformat(),
        status=(f"предварительно, {n} {_plural(n, ('колесо', 'колеса', 'колёс'))} "
                f"({nvar} {_plural(nvar, ('вариант', 'варианта', 'вариантов'))}), {PENDING}"),
        n_wheels=n, n_variants=nvar,
        C_te=C_te, C_te_from=C_from, k_hub=k_hub, k_hub_from=k_from, k_hub_basis=S3.HUB_BASIS,
        n_used=dict(C_te=len(C_used), k_hub=len(k_used)),
        excluded=dict(C_te=C_excl, k_hub=k_excl, k_hub_no_value=k_none,
                      rule="пометка области пика исключает колесо из оценки величины, которую калибрует эта область (ARTIFACTS: "
                           "пик ступицы -> k_hub, пик лопатки -> C_te); k_hub_no_value - нет σ0,2 сплава (Al) или yr_3D"),
        artifacts=[{k: a[k] for k in ("code", "region", "excludes", "measure", "op", "lim", "when", "text")} for a in ARTIFACTS],
        rule=dict(te="σ_te = C_te·ρU2²·(b2/D2)²·sin β2л <= σ0,2(T2) (strength_l1_3d.wheel_rules, te_cN)",
                  hub=("yr_L1 = σ_L1/σ0,2(T_ср) <= 1/k_hub (yield_cN; strength_l1_3d.hub_yield_L1 - та же функция, что у калибровки); "
                       "k_hub в базе запасов: k_yr = yr_3D/yr_L1, yr_3D = σ_3D/σ0,2(T у пика) - yr_L1·k_hub = yr_3D колеса оценки")),
        how=("верхняя оценка - наибольшее по колёсам без пометок артефакта 3D (решение D2 07.12.2026); C = σ_лопатки,3D/(ρU2²(b2/D2)² "
             "sin β2л), k_yr = yr_3D/yr_L1; σ_3D - «осреднённый пик» post3d при 100 % частоты (радиус 1,5 элемента, галтелей нет - "
             "зависит от сетки; изменение на fine - conv_fine у каждого колеса). Оценка"),
        spread=dict(C=_spread([r["blade"]["C"] for r in rows]), k_yr=_spread([r["hub"].get("k_yr") for r in rows]),
                    k_L1=_spread([r["hub"].get("k_L1") for r in rows]), k_L2=_spread([r["hub"].get("k_L2") for r in rows]),
                    k_L1_over_k_yr=_spread([r["hub"]["k_L1"] / r["hub"]["k_yr"] for r in rows if r["hub"].get("k_yr")]),
                    C_used=_spread([r["blade"]["C"] for r in rows if _name(r) in set(C_used)]),
                    k_yr_used=_spread([r["hub"]["k_yr"] for r in rows if _name(r) in set(k_used)])),
        reference=dict(
            all_wheels=dict(C_te=all_C["blade"]["C"], C_te_from=_name(all_C), k_hub=all_k["hub"]["k_yr"] if all_k else None,
                            k_hub_from=_name(all_k) if all_k else None,
                            note="справочно: наибольшее по всем колёсам, с пометками (recheck_l1_rules.py, набор v35_all)"),
            stress_basis=dict(k_L1_max_used=_r(max(k_s_used)) if k_s_used else None,
                              note="справочно: отношение напряжений σ_3D/σ_L1 по тем же колёсам - правило сравнивает запасы, в "
                                   "правилах не используется (до D2 калибровалось оно)")),
        wheels=rows, sources=sources,
        code=[dict(file=f, sha256=_sha(os.path.join(REPO, f))) for f in code],
        note=("перезаписывается по слитым итогам 3D v3.3 и v3.4 (16 вариантов): python3 routes/gtu/funnel/calib_l1_from_3d.py --results "
              "<fea3d_results_*.json.gz> ...; правила v3.5 читают C_te, k_hub и k_hub_basis из этого файла (нет файла - правила "
              "выключены; k_hub в другой базе - правило текучести ступицы выключено)"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--results", nargs="*", default=list(DEFAULT_RESULTS), help="итоги 3D (glob, относительно корня репозитория)")
    ap.add_argument("--l2", default=DEFAULT_L2, help="итог L2 с fea.compN.vm_max_MPa ('' - без L2)")
    ap.add_argument("--out", default=S3.CALIB_FILE)
    ap.add_argument("--dry-run", action="store_true", help="только напечатать, файл не писать")
    a = ap.parse_args(argv)
    paths = sorted({os.path.realpath(p) for g in a.results for p in glob.glob(os.path.join(REPO, g) if not os.path.isabs(g) else g,
                                                                               recursive=True)})
    rows, sources = wheel_rows(paths, os.path.join(REPO, a.l2) if a.l2 else None)
    doc = calibrate(rows, sources)
    for r in rows:
        print(f"{_name(r)} {r['alloy']}: C {r['blade']['C']:.1f}, k_yr {r['hub'].get('k_yr')}, k_L1 {r['hub']['k_L1']:.3f}, пометки "
              f"{','.join(f['code'] for f in r['flags']) or '-'}")
    print(f"C_te {doc['C_te']} ({doc['C_te_from']}, колёс {doc['n_used']['C_te']}), k_hub {doc['k_hub']} ({doc['k_hub_from']}, "
          f"колёс {doc['n_used']['k_hub']}, база {doc['k_hub_basis']}); по всем: C_te {doc['reference']['all_wheels']['C_te']}, "
          f"k_hub {doc['reference']['all_wheels']['k_hub']}; {doc['status']}")
    if not a.dry_run:
        with open(a.out, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
            fh.write("\n")
        print("->", _rel(a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
