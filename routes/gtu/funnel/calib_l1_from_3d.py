"""Калибровка правил прочности колёс компрессора уровня 1 (v3.5, strength_l1_3d) по итогам 3D (fea_mass): l1_calib_3d.json.

По каждому колесу компрессора, посчитанному 3D (статика при 100 % частоты, «осреднённый пик» post3d):
  * корень выходной кромки: C = σ_лопатки,3D / (ρU2²·(b2/D2)²·sin β2л) - ρ, D2, b2, β2л и частота - из сетки 3D (mesh, materials);
  * ступица: k = σ_ступицы,3D / σ_L1, σ_L1 - Мизес примера disk_results.json в масштабе ρU² (strength_l1.wheel с плотностью и сплавом
    колеса, как 3D: strength_l1_3d.wheel_alloy); если есть итог L2 (disk.py, funnel_l2_results.json rows[key].fea[compN].vm_max_MPa) -
    и σ_ступицы,3D / σ_L2 (σ_L2 приведено к плотности 3D: в L2 никелевое колесо - IN-713C, 7916);
верхняя оценка - наибольшее по колёсам: C_te = max C, k_hub = max(k по L1 и L2). Каждое колесо - с пометками, если пик лежит не там,
где стоит правило (пик лопатки не у корня выходной кромки; пик ступицы у границы исключения технологического отверстия - концентрация
там ложная, geom3d core_bore_r1h), и с изменением пика на сетке fine (conv). Пометки на итог не влияют (верхняя оценка), рядом пишутся
C_te и k_hub без помеченных - справочно. Это оценка: 3D-пик зависит от сетки (радиус осреднения 1,5 элемента, галтелей нет).

Вход: части 3D (сейчас - routes/gtu/fea_mass/l3_v33_aws_partial/*/*.json.gz, 2 варианта из 8 прогона bfd5) или слитые итоги
(fea3d_results_*.json.gz v3.3 и v3.4) - любые файлы с полем results; файлы случаев (fea3d_cases_l3_v33.json, *_v34_choke.json) - по
полю cases_file итога. Повтор одной детали (часть и слитый итог) берётся один раз.

  python3 routes/gtu/funnel/calib_l1_from_3d.py                       # части bfd5 -> routes/gtu/funnel/l1_calib_3d.json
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

DEFAULT_RESULTS = ("routes/gtu/fea_mass/l3_v33_aws_partial/*/*.json.gz",)
DEFAULT_L2 = "routes/gtu/funnel/aws/l2_v31/funnel_l2_results.json"
TE_ROOT_R_MIN = 0.9              # пик лопатки у корня выходной кромки: r/r2 >= 0,9 (оценка)
BORE_EDGE_K = 2.5                # пик ступицы при r <= 2,5·r_отв у технологического отверстия: исключение fea_mass - 2·r_отв (fea_mass.py:211)
L2_RHO = {"ti64": "ti64", "in713c": "in713c"}       # плотность L2 (disk.py) - materials.json по ключу данных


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


def wheel_rows(results_paths, l2_path=None, cases_dir=None):
    """колёса компрессора 3D -> строки калибровки; источники (файлы и sha256). Файл случаев - по полю cases_file итога в cases_dir
    (по умолчанию routes/gtu/fea_mass)"""
    cases_cache, rows, seen, sources = {}, [], set(), []
    l2 = {}
    if l2_path and os.path.isfile(l2_path):
        l2 = {r["key"]: r for r in _load(l2_path).get("rows") or []}
        sources.append(dict(file=_rel(l2_path), sha256=_sha(l2_path), what="итог L2 (disk.py): rows[key].fea[compN].vm_max_MPa"))
    mats = ST._data()["mats"]
    for p in results_paths:
        doc = _load(p)
        cf = doc.get("cases_file")
        if not cf:
            continue
        cpath = os.path.join(cases_dir or FEA_MASS, os.path.basename(cf))
        if cpath not in cases_cache:
            cd = _load(cpath)
            cases_cache[cpath] = {c["key"]: c for c in cd["cases"]}
            sources.append(dict(file=_rel(cpath), sha256=_sha(cpath), what="файл случаев 3D (концепция, прочность уровня 1, колёса)"))
        cases = cases_cache[cpath]
        used = False
        for res in doc.get("results") or []:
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
                alloy, rho1, key = S3.wheel_alloy(sc.get("mat") or c["concept"].get("mat_cw"), c["concept"].get("mat_tw"))
                Tm = 0.5 * (T1 + T2)
                w = ST.wheel("comp", (sc.get("mat") if sc.get("mat") != "Ni" else alloy), rho1, U2, Tm, solid=solid)
                ys_m, _ = S3.ys_wheel(key, Tm)
                flags = []
                rb = float(reg["blade"]["at"]["r"]) / float(m["r2"])
                if rb < TE_ROOT_R_MIN:
                    flags.append(f"пик лопатки не у корня выходной кромки (r/r2 {rb:.3f}) - C по нему - верхняя оценка")
                rh = float(reg["hub"]["at"]["r"])
                if m.get("bore") == "core" and m.get("r_bore") and rh <= BORE_EDGE_K * float(m["r_bore"]):
                    flags.append(f"пик ступицы у границы исключения технологического отверстия (r {rh * 1e3:.2f} мм, r_отв "
                                 f"{float(m['r_bore']) * 1e3:.2f} мм; концентрация ложная - geom3d core_bore_r1h, не доказано)")
                row = dict(source=_rel(p), cases_file=os.path.basename(cf), key=res["key"], part=part["id"], alloy=part.get("alloy"),
                           rho_3d=rho_b, solid=solid, bore=m.get("bore"), rpm=float(part["rpm"]), D2=D2, b2_D2=_r(b2 / D2), beta2b=beta,
                           U2=_r(U2), T_in_C=_r(T1), T_out_C=_r(T2),
                           blade=dict(sigma_3d_MPa=sb, at_r_r2=_r(rb), yr_3d=reg["blade"].get("yield_ratio_avg"),
                                      formula_MPa=_r(f_te), C=_r(sb / f_te),
                                      conv_fine=(conv.get(part["id"]) or {}).get("vm_blade_avg")),
                           hub=dict(sigma_3d_MPa=sh, at_r_m=rh, yr_3d=reg["hub"].get("yield_ratio_avg"), T_at_C=reg["hub"]["at"].get("T_C"),
                                    sigma_L1_MPa=_r(w["vm_MPa"]), rho_L1=rho1, yr_L1=_r(w["vm_MPa"] / ys_m) if ys_m else None,
                                    k_L1=_r(sh / w["vm_MPa"]), k_yr=_r(float(reg["hub"]["yield_ratio_avg"]) / (w["vm_MPa"] / ys_m))
                                    if ys_m and reg["hub"].get("yield_ratio_avg") else None,
                                    conv_fine=(conv.get(part["id"]) or {}).get("vm_hub_avg")),
                           flags=flags)
                l2v = ((l2.get(res["key"]) or {}).get("fea") or {}).get(part["id"]) or {}
                if l2v.get("vm_max_MPa") and key in L2_RHO:
                    rho_l2 = float(mats[L2_RHO[key]]["density"])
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


def calibrate(rows, sources):
    if not rows:
        raise SystemExit("нет колёс компрессора в итогах 3D - калибровать нечем")
    Cs = [r["blade"]["C"] for r in rows]
    ks = [max(x for x in (r["hub"].get("k_L1"), r["hub"].get("k_L2")) if x is not None) for r in rows]
    for r, k in zip(rows, ks):
        r["hub"]["k"] = k
    ib = max(range(len(rows)), key=lambda i: Cs[i])
    ih = max(range(len(rows)), key=lambda i: ks[i])
    unfl_b = [c for r, c in zip(rows, Cs) if not any("лопатки" in f for f in r["flags"])]
    unfl_h = [k for r, k in zip(rows, ks) if not any("ступицы" in f for f in r["flags"])]
    n = len(rows)
    nvar = len({(r["cases_file"], r["key"]) for r in rows})
    code = ["routes/gtu/funnel/calib_l1_from_3d.py", "routes/gtu/funnel/strength_l1_3d.py", "routes/gtu/funnel/strength_l1.py",
            "routes/gtu/platform/fea/disk_results.json", "routes/gtu/platform/fea/materials.json"]
    return dict(
        title="Калибровка правил прочности колёс компрессора уровня 1 (v3.5) по 3D",
        date=datetime.date.today().isoformat(),
        status=(f"предварительно, {n} {_plural(n, ('колесо', 'колеса', 'колёс'))} "
                f"({nvar} {_plural(nvar, ('вариант', 'варианта', 'вариантов'))})"),
        n_wheels=n, n_variants=nvar,
        C_te=Cs[ib], C_te_from=f"{rows[ib]['key']}/{rows[ib]['part']}",
        k_hub=ks[ih], k_hub_from=f"{rows[ih]['key']}/{rows[ih]['part']}",
        rule=dict(te="σ_te = C_te·ρU2²·(b2/D2)²·sin β2л <= σ0,2(T2) (strength_l1_3d.wheel_rules, te_cN)",
                  hub="σ_L1/σ0,2(T_ср) <= 1/k_hub (yield_cN); σ_L1 - strength_l1.wheel с плотностью сплава колеса"),
        how=("верхняя оценка - наибольшее по колёсам; C = σ_лопатки,3D/(ρU2²(b2/D2)² sin β2л), k = max(σ_ступицы,3D/σ_L1, "
             "σ_ступицы,3D/σ_L2·ρ_L2/ρ_3D); σ_3D - «осреднённый пик» post3d при 100 % частоты (радиус 1,5 элемента, галтелей нет - "
             "зависит от сетки; рост на fine - conv_fine у каждого колеса). Оценка"),
        spread=dict(C=_spread(Cs), k_hub=_spread(ks), k_L1=_spread([r["hub"].get("k_L1") for r in rows]),
                    k_L2=_spread([r["hub"].get("k_L2") for r in rows]), k_yr=_spread([r["hub"].get("k_yr") for r in rows])),
        reference=dict(C_te_without_flagged=_r(max(unfl_b)) if unfl_b else None, k_hub_without_flagged=_r(max(unfl_h)) if unfl_h else None,
                       note="справочно: без колёс с пометками (пик не там, где стоит правило) - в правилах не используется"),
        wheels=rows, sources=sources,
        code=[dict(file=f, sha256=_sha(os.path.join(REPO, f))) for f in code],
        note=("перезаписывается по слитым итогам 3D v3.3 и v3.4 (16 вариантов): python3 routes/gtu/funnel/calib_l1_from_3d.py --results "
              "<fea3d_results_*.json.gz> ...; правила v3.5 читают C_te и k_hub из этого файла (нет файла - правила выключены)"))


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
        print(f"{r['key']}/{r['part']} {r['alloy']}: C {r['blade']['C']:.1f}, k_L1 {r['hub']['k_L1']:.3f}, k_L2 "
              f"{r['hub'].get('k_L2')}, пометки {len(r['flags'])}")
    print(f"C_te {doc['C_te']:.2f} ({doc['C_te_from']}), k_hub {doc['k_hub']:.4f} ({doc['k_hub_from']}); {doc['status']}")
    if not a.dry_run:
        with open(a.out, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
            fh.write("\n")
        print("->", _rel(a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
