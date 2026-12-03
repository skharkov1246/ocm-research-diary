"""«Простой профиль» владельца (03.12.2026) для отбора концепций KV по итогам AWS.

Слова владельца: «простые материалы, надёжная конструкция, минимальное количество деталей,
максимальная простота изготовления; plug-and-play в любом месте, с любым уровнем работы персонала».

Фильтр (жёсткий) и оценка (мягкая) по записям уровня 1 воронки (CSV/JSON слияния AWS):
- материалы: колесо турбины — литые K418 или IN718 (без CM247LC, монокристаллов, Si3N4);
  горячая часть — K438, IN625, Hastelloy X (без CMC); колесо компрессора — Ti64, Al, Ni;
- изготовление: колесо турбины и горячая часть — литьё; колесо компрессора — литьё или поковка;
  корпус — литьё или обработка (без печати крупных деталей);
- надёжность: подшипники на масле; при SIMPLE_ALLOW_MAGNETIC=1 — ещё и магнитные (решение
  обсуждения 03.12.2026: считать обе ветки — масло против магнитных, ротор и контроллер настраиваются
  на заводе картриджем), камера кольцевая или
  выносная (без детонационной и волнового ротора), охлаждение U или N (без охлаждаемых рабочих
  лопаток; при SIMPLE_ALLOW_COOLED_CAST=1 — ещё K: литая охлаждаемая лопатка, каналы стержнями при литье,
  без отдельных деталей — для KV-3 и KV-6, где без охлаждения допустимых 0), без рекуператора, TRL ≥ 6;
- затем — каскад: сколько концепций остаётся после каждого условия, и чем заблокированы
  лучшие простые (причины отсева уровня 1).
Оценка внутри профиля: детали 0,40, монтаж/ремонт 0,25, Plug&Play 0,25, КПД 0,10
(веса — прочтение слов владельца, не решение; показываются вместе с исходной оценкой).

Запуск: python3 simple_profile.py <csv.gz или csv уровня 1> [--out simple_profile_results.json]
"""
import argparse, csv, gzip, io, json, collections, datetime, os

RULES = [
    ("материал колеса турбины K418/IN718", lambda r: r["mat_tw"] in ("K418", "IN718")),
    ("колесо турбины литое", lambda r: r["m_tw"] == "литьё"),
    ("горячая часть литая, без CMC", lambda r: r["m_hot"] == "литьё" and r["mat_hot"] in ("K438", "IN625", "HastX")),
    ("колесо компрессора литьё/поковка", lambda r: r["m_cw"] in ("литьё", "поковка")),
    ("корпус литьё/обработка", lambda r: r["m_case"] in ("литьё", "обработка")),
    ("подшипники на масле" + (" или магнитные" if __import__("os").environ.get("SIMPLE_ALLOW_MAGNETIC") == "1" else ""),
     lambda r: r["bear"] == "масло" or (__import__("os").environ.get("SIMPLE_ALLOW_MAGNETIC") == "1" and r["bear"] == "магнит")),
    ("камера кольцевая/выносная", lambda r: r["comb"] in ("кольцевая", "выносная")),
    ("охлаждение U/N" + ("/K (литая охлаждаемая лопатка)" if __import__("os").environ.get("SIMPLE_ALLOW_COOLED_CAST") == "1" else ""),
     lambda r: r["cool"] in ("U", "N") or (__import__("os").environ.get("SIMPLE_ALLOW_COOLED_CAST") == "1" and r["cool"] == "K"
                                          and r["m_tw"] == "литьё")),
    ("без рекуператора", lambda r: r["recup"] == "нет"),
    ("TRL ≥ 6", lambda r: _f(r.get("trl_min")) >= 6),
]
W = dict(s_parts=0.40, s_service=0.25, s_plugplay=0.25, s_eta=0.10)


def _f(x, d=0.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d


def load(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("src")
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "simple_profile_results.json"))
    a = ap.parse_args()
    rows = load(a.src)
    cascade, cur = [], rows
    for name, f in RULES:
        cur = [r for r in cur if f(r)]
        cascade.append(dict(rule=name, left=len(cur), feasible=sum(r["feasible"] in ("1", "True", "true") for r in cur)))
    simple = cur
    for r in simple:
        r["_simple_score"] = round(sum(_f(r.get(k)) * w for k, w in W.items()), 3)
    feas = [r for r in simple if r["feasible"] in ("1", "True", "true")]
    blockers = collections.Counter()
    for r in simple:
        if r not in feas:
            for x in str(r.get("reject", "")).split("|"):
                if x:
                    blockers[x] += 1
    keep = ["idx", "arch", "niche", "rotors", "comp", "turb", "nt", "npt", "cool", "comb", "t41", "pi", "eta_el",
            "n_parts", "n_assemblies", "n_modules", "steps", "n_tools", "mass_kg", "G", "dG_pct", "EGT", "dEGT",
            "trl_min", "score", "feasible", "reject", "reject_detail"]
    top = sorted(simple, key=lambda r: (r["feasible"] not in ("1", "True", "true"), -r["_simple_score"]))[:30]
    res = dict(
        title="«Простой профиль» владельца 03.12.2026 по итогам уровня 1 воронки",
        method="Жёсткий фильтр (материалы, изготовление, надёжность — см. docstring) и оценка внутри профиля "
               "детали 0,40 / монтаж 0,25 / Plug&Play 0,25 / КПД 0,10 (прочтение слов владельца)",
        software="python3", date=datetime.date.today().isoformat(), inputs=[a.src],
        n_input=len(rows), cascade=cascade, n_simple=len(simple), n_simple_feasible=len(feas),
        blockers_simple=dict(blockers.most_common(15)),
        top=[{k: r.get(k) for k in keep} | {"simple_score": r["_simple_score"]} for r in top],
    )
    json.dump(res, open(a.out, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(f"вход {len(rows)}")
    for c in cascade:
        print(f"  {c['rule']:<38s} осталось {c['left']:>5d}  из них допустимых {c['feasible']}")
    print("главные причины отсева простых:", dict(blockers.most_common(8)))
    for r in top[:10]:
        print(f"  idx {r['idx']:>7s} {r['arch']:<14s} {r['rotors']}р {r['comp']:<5s} {r['turb']:<4s} охл {r['cool']} "
              f"T41 {_f(r['t41']):.0f} π {_f(r['pi']):.1f} КПД {_f(r['eta_el']):.1f} дет {r['n_parts']} G {_f(r['dG_pct']):+.0f}% "
              f"допуст {r['feasible']} {r['reject'][:40]}")


if __name__ == "__main__":
    main()
