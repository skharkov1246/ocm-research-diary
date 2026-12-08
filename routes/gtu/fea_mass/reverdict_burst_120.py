#!/usr/bin/env python3
"""Пересчитать только критерий Робинсона по сохранённой статике на 120 %.

Вход — полный слитый fea3d_results*.json.gz. Выход — отдельная выгрузка
в формате verdicts_doc для apply_verdicts и merge_l1.apply_fea_results.
Поля исходного архива и закреплённый пакет решателя сохраняются.
"""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path


BURST_REASON = "запас по разрушающей частоте при 120 % "


def classification(hard, soft):
    if hard:
        return "отказ"
    return "условно" if soft else "годен"


def margin(value, label):
    if type(value) not in (int, float) or not math.isfinite(value) or value <= 0:
        raise ValueError(f"{label}: нет конечного положительного значения")
    return value


def recalculate(doc):
    checks = doc["merge_checks"]
    variants = doc["variants"]
    if (checks["indices_ok"] is not True or not variants or checks["n"] != len(variants)
            or checks["files"] < checks["shards"] or checks["shards"] < 1
            or any(checks[k] for k in ("missing", "duplicate_conflict", "meta_mismatch", "index_errors", "unreadable"))):
        raise ValueError("Архив содержит неполное или противоречивое слияние")
    if len({v["j"] for v in variants}) != len(variants):
        raise ValueError("Повтор идентификатора варианта")
    threshold = margin(doc["criteria"]["burst_120_min"], "порог критерия")
    output = {k: doc[k] for k in ("cases", "cases_sha256", "code_sha", "criteria", "criteria_basis")}
    output.update(title="3D-прочность: вердикты по прямой статике на 120 % частоты вращения",
                  method="Для критерия Робинсона используется burst.margin_120_direct из напряжений шага 1.2. "
                         "Другие критерии взяты из записанных причин. Исходные числа округлены решателем при записи.",
                  variants=[], results=[])
    crossings = changed_parts = changed_variants = 0
    for row in variants:
        parts = row["parts"]
        counts = row["summary"]
        if (row["pending"] or row["errors"] or not parts or counts["parts"] != len(parts)
                or counts["parts_ok"] != len(parts) or len({p["id"] for p in parts}) != len(parts)):
            raise ValueError(f"j{row['j']}: набор деталей неполон или неоднозначен")
        # Эти списки созданы на неокруглённых числах при прогоне. Сохраняем
        # в том числе отметки текучести, ползучести и резонанса у границы.
        original_hard = [f"{p['id']}: {s}" for p in parts for s in p["reasons_hard"]]
        original_soft = [f"{p['id']}: {s}" for p in parts for s in p["reasons_soft"]]
        if (row["reasons_hard"] != original_hard or row["reasons_soft"] != original_soft
                or row["verdict"] != classification(original_hard, original_soft)):
            raise ValueError(f"j{row['j']}: вердикт варианта расходится с причинами деталей")
        new_hard, direct_values = [], []
        for part in parts:
            key = f"j{row['j']}:{part['id']}"
            if part["status"] != "ok" or part["verdict"] != classification(part["reasons_hard"], part["reasons_soft"]):
                raise ValueError(f"{key}: нет согласованного вердикта детали")
            steps = [s["rpm_frac"] for s in part["static"]["steps"]]
            if steps != part["static"]["fractions"] or steps.count(1.2) != 1:
                raise ValueError(f"{key}: шаг статики 120 % не подтверждён")
            b = part.get("burst") or {}
            direct = margin(b.get("margin_120_direct"), f"{key} margin_120_direct")
            old = margin(b.get("margin_120"), f"{key} margin_120")
            if direct == threshold:
                raise ValueError(f"{key}: округлённый прямой запас совпал с порогом, нужны исходные данные")
            hard = [s for s in part["reasons_hard"] if not s.startswith(BURST_REASON)]
            had_burst_failure = len(hard) < len(part["reasons_hard"])
            fails = direct < threshold
            if fails:
                hard.insert(0, f"{BURST_REASON}{direct:g} < {threshold:g} (прямой расчёт)")
            verdict = classification(hard, part["reasons_soft"])
            new_hard.extend(f"{part['id']}: {s}" for s in hard)
            direct_values.append(direct)
            output["results"].append(dict(key=key, result=dict(
                status=part["status"], verdict=verdict, burst_margin_120=direct,
                burst_margin_120_extrapolated=old, archived_verdict=part["verdict"])))
            crossings += fails != had_burst_failure
            changed_parts += verdict != part["verdict"]
        variant_verdict = classification(new_hard, original_soft)
        changed_variants += variant_verdict != row["verdict"]
        output["variants"].append(dict(j=row["j"], idx=row["idx"], verdict=variant_verdict,
                                       archived_verdict=row["verdict"], reasons_hard=new_hard,
                                       reasons_soft=original_soft, errors=row["errors"],
                                       summary=dict(counts, burst_min_120=min(direct_values),
                                                    burst_min_120_extrapolated=counts["burst_min_120"])))
    output["comparison"] = dict(parts=len(output["results"]), variants=len(variants),
                                changed_burst_decisions=crossings, changed_part_verdicts=changed_parts,
                                changed_variant_verdicts=changed_variants)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.resolve() == args.archive.resolve():
        parser.error("Нужен отдельный выходной файл")
    archive = args.archive.read_bytes()
    try:
        result = recalculate(json.loads(gzip.decompress(archive)))
    except (ValueError, KeyError, TypeError) as exc:
        parser.exit(1, f"Нельзя сформировать вердикты: {exc}\n")
    result["archive"] = dict(file=args.archive.name, sha256=hashlib.sha256(archive).hexdigest())
    args.out.write_text(json.dumps(result, indent=1, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(result["comparison"], ensure_ascii=False))


if __name__ == "__main__":
    main()
