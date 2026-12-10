"""Отбор «простого профиля» владельца (03.12.2026) из ПОЛНОГО результата уровня 0 — вход уровня 1.

Зачем: обычный отбор на уровень 1 (merge_l0: ниши по оценке) почти не пропускает простые литые
концепции — на уровне 1 v2 из 3983 вариантов строгому простому профилю не отвечал ни один.
Здесь берутся все допустимые (и почти допустимые) концепции уровня 0, отвечающие профилю
(simple_profile.RULES — те же условия), с разнообразием по нишам, и пишутся в формате
funnel_l0_select*.json (заголовок — из обычного отбора того же прогона, поле selected — новое).

Запуск (у сессии с ключами, где лежит полный CSV уровня 0):
  python3 select_simple_l0.py --csv <funnel_l0_KV-3_n200000.csv.gz> --select <funnel_l0_select_KV-3_n200000.json> \
      --target 4000 --out funnel_l0_select_simple_KV-3_n200000.json
Условие профиля, которое в CSV уровня 0 отсутствует как столбец, пропускается и пишется в skipped_rules.
"""
import argparse, csv, gzip, json, os, sys, collections

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simple_profile as SP  # noqa: E402


def truthy(x):
    return str(x).strip() in ("1", "True", "true")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--select", required=True, help="обычный отбор того же прогона (для заголовка)")
    ap.add_argument("--target", type=int, default=4000)
    ap.add_argument("--near-max", type=float, default=0.25, help="почти допустимые: violation не больше")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    op = gzip.open if a.csv.endswith(".gz") else open
    with op(a.csv, "rt", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    cols = set(rows[0].keys()) if rows else set()
    need = {"mat_tw": 0, "m_tw": 0, "m_hot": 0, "mat_hot": 0, "m_cw": 0, "m_case": 0, "bear": 0, "comb": 0, "cool": 0, "recup": 0, "trl_min": 0}
    rules, skipped = [], []
    for name, f in SP.RULES:
        try:
            f({k: (rows[0].get(k) if k in cols else None) for k in need} | {"trl_min": rows[0].get("trl_min", "9")})
            used = [k for k in need if k in name or True]
        except Exception:
            pass
        # условие применимо, только если все его поля есть в CSV
        fields = {"материал колеса турбины K418/IN718": ["mat_tw"], "колесо турбины литое": ["m_tw"],
                  "горячая часть литая, без CMC": ["m_hot", "mat_hot"], "колесо компрессора литьё/поковка": ["m_cw"],
                  "корпус литьё/обработка": ["m_case"], "подшипники на масле": ["bear"], "подшипники на масле или магнитные": ["bear"],
                  "камера кольцевая/выносная": ["comb"], "охлаждение U/N": ["cool"], "охлаждение U/N/K (литая охлаждаемая лопатка)": ["cool", "m_tw"], "без рекуператора": ["recup"],
                  "TRL ≥ 6": ["trl_min"]}[name]
        (rules if all(c in cols for c in fields) else skipped).append((name, f) if all(c in cols for c in fields) else name)
    cascade, cur = [], rows
    for name, f in rules:
        cur = [r for r in cur if f(r)]
        cascade.append(dict(rule=name, left=len(cur), feasible=sum(truthy(r.get("feasible")) for r in cur)))
    ok = [r for r in cur if truthy(r.get("feasible")) or SP._f(r.get("violation"), 9) <= a.near_max]
    for r in ok:
        r["_s"] = SP._f(r.get("score"))
    by = collections.defaultdict(list)
    for r in ok:
        by[r.get("niche", "")].append(r)
    for v in by.values():
        v.sort(key=lambda r: (not truthy(r.get("feasible")), -r["_s"], int(r["idx"])))
    order, i = [], 0
    while len(order) < a.target and any(i < len(v) for v in by.values()):
        for k in sorted(by, key=lambda k: (-(by[k][0]["_s"]), k)):
            if i < len(by[k]) and len(order) < a.target:
                order.append(by[k][i])
        i += 1
    sel = json.load(open(a.select, encoding="utf-8"))
    out = {k: v for k, v in sel.items() if k != "selected"}
    out["title"] = "Отбор «простого профиля» владельца (03.12.2026) — вход уровня 1"
    out["simple_profile"] = dict(rules=[n for n, _ in rules], skipped_rules=skipped, cascade=cascade,
                                 n_ok=len(ok), niches=len(by), target=a.target, source_csv=os.path.basename(a.csv))
    out["selected"] = [dict(idx=int(r["idx"]), case_arch=r.get("case_arch"), niche=r.get("niche"), arch=r.get("arch"),
                            score=SP._f(r.get("score")), feasible=truthy(r.get("feasible")),
                            violation=SP._f(r.get("violation")), eta_el=SP._f(r.get("eta_el")),
                            reasons=["простой профиль владельца 03.12.2026"]) for r in order]
    out["summary"] = dict(out.get("summary", {}), n_selected=len(order), simple_profile=True)
    json.dump(out, open(a.out, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(f"вход {len(rows)}; условия {len(rules)}, пропущены (нет столбца): {skipped}")
    for c in cascade:
        print(f"  {c['rule']:<38s} осталось {c['left']:>7d}  допустимых {c['feasible']}")
    print(f"годных (допустимые + почти) {len(ok)} в {len(by)} нишах; отобрано {len(order)} → {a.out}")


if __name__ == "__main__":
    main()
