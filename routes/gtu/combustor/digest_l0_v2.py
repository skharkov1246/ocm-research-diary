"""Камера сгорания KV-3, уровень 0 v2 на AWS: сводка итогов слияния по видам схем (агрегаты) -> results-JSON.

Читает итоги merge_l0_v2 (основная серия β = 1 и серии чувствительности β = 0 и 2) и складывает по схеме (LPP, MM, FLOX,
TVC, RQL):
  * точно, по всем строкам серии (by_scheme_passive, counts): вариантов, допустимых, устойчиво 30-100 % (в области
    облика, 0-100 %), с поджиганием группы B (верхняя оценка каналов), load_range (база), ошибок, коды отсева (число
    срабатываний кода; у строки может быть несколько кодов), наименьшее значение новой цели и его ячейка;
  * по строкам, попавшим в итог слияния (рейтинг, фронт Парето, ближайшие к новой цели и с поджиганием, лучшие по
    тройкам «схема × пассивный элемент × камера»), а не по всем допустимым: наименьшие NOx на 100 % (среди горящих
    полно на 100 %), CO на 30 % (среди горящих полно на 30 %), потери полного давления, температура металла стенки -
    поэтому это «лучшее среди сохранённых строк».
Числа уровня 0 - облик (0D + корреляции), оценка для отбора на уровень 1. AWS не вызывается.

Запуск: python digest_l0_v2.py l0_aws_v2/comb_l0v2_KV-3_n524288_results.json l0_aws_v2/comb_l0v2_KV-3_n131072_b0_results.json \\
            l0_aws_v2/comb_l0v2_KV-3_n131072_b2_results.json --out l0_aws_v2/comb_l0v2_KV-3_digest_results.json
"""
import argparse, hashlib, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCHEMES = ("LPP", "MM", "FLOX", "TVC", "RQL")
DATE = "2026-12-03"
ETA_MIN = 0.99          # полнота сгорания «горит» (comb_crn.ETA_MIN)
COUNT_KEYS = ("total", "ok", "stable_30_100", "stable_in_domain", "stable_0_100", "stable_cross", "lowem", "lowem_cross",
              "load_range", "hard_ok", "err")


def _sha16(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()[:16]


def stored_rows(m):
    """строки итога слияния с числами (компактные строки и лучшие по тройкам) -> {idx: dict(scheme, NOx100, CO30, dp, Tw)}"""
    out = {}
    for lst in ("top", "pareto", "nearest_to_new_target", "nearest_cross_ignition", "holders"):
        for r in m.get(lst, []):
            out.setdefault(r["idx"], dict(idx=r["idx"], scheme=r["scheme"], passive=r["passive"], NOx100=r["NOx"][0],
                                          CO30=r["CO"][3], dp=r["dp_total"], Tw=r["T_wall_K"], src=lst,
                                          burnt100=r["eta"][0] >= ETA_MIN, burnt30=r["eta"][3] >= ETA_MIN))
    for key, r in (m.get("feed_to_engine_funnel") or {}).get("best", {}).items():
        out.setdefault(r["idx"], dict(idx=r["idx"], scheme=key.split("|")[0], passive=key.split("|")[1],
                                      NOx100=r["NOx_100"], CO30=r["CO_30"], dp=r["dp_comb"], Tw=r["T_metal_max_K"],
                                      src="feed", burnt100=bool(r["burnt"][0]), burnt30=bool(r["burnt"][3])))
    return out


def digest(m):
    by, rows = m["by_scheme_passive"], stored_rows(m)
    out = {}
    for s in SCHEMES:
        cells = {k: b for k, b in by.items() if k.split("|")[0] == s}
        d = {q: sum(b.get(q, 0) for b in cells.values()) for q in COUNT_KEYS}
        rej = {}
        for b in cells.values():
            for code, v in b["reject"].items():
                rej[code] = rej.get(code, 0) + v
        d["feasible_share"] = d["ok"] / d["total"] if d["total"] else None
        d["stable_share_of_feasible"] = d["stable_30_100"] / d["ok"] if d["ok"] else None
        d["reject_codes"] = dict(sorted(rej.items(), key=lambda x: -x[1]))
        d["cells"] = len(cells)
        best = min(((b["new_value_min"], k, b["best_new_idx"]) for k, b in cells.items() if "new_value_min" in b),
                   default=None)
        d["new_target_min"] = dict(value=best[0], cell=best[1], idx=best[2]) if best else None
        d["share_anchor_30_over_100_max"] = max((b["share_anchor_30_over_100_max"] for b in cells.values()
                                                 if b.get("share_anchor_30_over_100_max") is not None), default=None)
        d["NOx_100_median_by_cell"] = [min(b["NOx_100_median"] for b in cells.values() if "NOx_100_median" in b),
                                       max(b["NOx_100_median"] for b in cells.values() if "NOx_100_median" in b)]
        d["eta_30_median_by_cell"] = [min(b["eta_30_median"] for b in cells.values() if "eta_30_median" in b),
                                      max(b["eta_30_median"] for b in cells.values() if "eta_30_median" in b)]
        rs = [r for r in rows.values() if r["scheme"] == s]

        def best_of(f, need=None):
            pool = [r for r in rs if need is None or r[need]]
            if not pool:
                return None
            r = min(pool, key=lambda r: r[f])
            return dict(value=r[f], idx=r["idx"], passive=r["passive"], among=len(pool))
        d["stored_rows"] = len(rs)
        d["best_stored"] = dict(NOx_100_ppm15=best_of("NOx100", "burnt100"), CO_30_ppm15=best_of("CO30", "burnt30"),
                                dp_total=best_of("dp"), T_metal_K=best_of("Tw"),
                                note="NOx 100 % - среди горящих полно на 100 % (полнота не ниже 0,99), CO 30 % - среди "
                                     "горящих полно на 30 %: у негорящих CO близок к нулю, потому что топливо не "
                                     "окисляется") if rs else None
        out[s] = d
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("paths", nargs="+")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    series = []
    for p in a.paths:
        m = json.load(open(p, encoding="utf-8"))
        ref = m["completeness"]["ref"]
        c = m["counts"]
        series.append(dict(
            file=os.path.relpath(os.path.abspath(p), HERE), sha256_16=_sha16(p), beta=ref["beta"], n=ref["n"],
            complete=m["complete"], code_hash=ref["code_hash"], data_hash=ref["data_hash"], bc_key=ref["bc_key"],
            fingerprint=ref["fingerprint"],
            totals=dict(rows=c["rows"], feasible=c["feasible"], errors=c["status"].get("ошибка", 0),
                        stable_30_100=c["stable_30_100"], stable_30_100_in_domain=c["stable_30_100_in_domain"],
                        stable_0_100=c["stable_0_100"], lowem_30_100_1valve=c["lowem_30_100_1valve"],
                        load_range_base=c["load_range_base"], hard_ok=c["hard_ok"], in_domain=c["in_domain"],
                        cross_ignition_upper=c["cross_ignition_upper"], binding_term_among_feasible=c["binding_term_among_feasible"],
                        reject_codes=c["reject_codes"]),
            upper95_share_if_zero=(m["convergence"][-1] or {}).get("upper95_if_zero"),
            timing=dict(cpu_variant_mean_s=m["timing"]["cpu_variant_mean_s"], cpu_variant_max_s=m["timing"]["cpu_variant_max_s"],
                        shard_runtime_s_max=max(m["timing"]["shard_runtime_s"])),
            stored=dict(top=len(m["top"]), pareto=len(m["pareto"]), nearest=len(m["nearest_to_new_target"]),
                        nearest_cross=len(m["nearest_cross_ignition"]),
                        feed=len((m.get("feed_to_engine_funnel") or {}).get("best", {}))),
            by_scheme=digest(m)))
    res = dict(title="Камера сгорания KV-3, уровень 0 v2 на AWS (прогон 20261203T173302Z-ee95): сводка по видам схем",
               method=("агрегаты итогов merge_l0_v2 по схеме: счётчики и коды отсева - по всем строкам серии "
                       "(by_scheme_passive, counts); наименьшие NOx 100 %, CO 30 %, потери, стенка - среди строк, "
                       "сохранённых в итоге слияния (рейтинг, Парето, ближайшие, лучшие по тройкам), не по всем допустимым"),
               software=f"python {sys.version.split()[0]}", date=DATE,
               status="уровень облика (0D + корреляции): числа - оценка для отбора на L1 (RANS)",
               run_id="20261203T173302Z-ee95", series=series)
    json.dump(res, open(a.out, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(f"записано {a.out}")


if __name__ == "__main__":
    main()
