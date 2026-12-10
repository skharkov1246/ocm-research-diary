"""Сопоставить статические результаты bfd5 с входами отбора v3.4 choke.

Запуск без решателя: python screen_static_v34.py > fea3d_static_screen_v34.json
"""
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

import fea_mass as F
import make_jobs_fea_mass as jobs


HERE = Path(__file__).resolve().parent


def read_package(selection):
    manifest_path = HERE / f"jobs_fea_mass_l3_{selection}.json"
    inputs = json.loads(manifest_path.read_bytes())["input"]
    cases_path = Path(jobs.REPO) / inputs["cases"]
    cases = json.loads(cases_path.read_bytes())
    if (jobs.pins(str(cases_path)) != inputs["code_sha256"]
            or jobs._sha(cases_path) != inputs["cases_sha256"]
            or F.code_sha() != inputs["code_sha_fea_mass"] or cases["code_sha"] != F.code_sha()):
        raise ValueError(f"{selection}: не совпали хеши постановки или кода")
    return inputs, cases["cases"], jobs._sha(manifest_path)


def nominal_yield(part):
    steps = [s for s in part["static"]["steps"] if s["rpm_frac"] == 1.0]
    if part["status"] != "ok" or part["ccx_static"]["ok"] is not True or len(steps) != 1:
        raise ValueError(f"{part['id']}: нет успешно рассчитанного номинального режима")
    ratio = steps[0]["yield_ratio_avg_max"]
    regions = {k: v["yield_ratio_avg"] for k, v in steps[0]["regions"].items()
               if v.get("yield_ratio_avg") is not None}
    if not math.isfinite(ratio) or not regions or max(regions.values()) != ratio:
        raise ValueError(f"{part['id']}: пик текучести расходится с данными по зонам")
    peaks = {}
    for region, value in regions.items():
        if value == ratio:
            src = steps[0]["regions"][region]
            peaks[region] = {k: src[k] for k in ("material", "yield_at", "vm_avg_at_yield_MPa", "ys_MPa_at", "ys_basis")}
    return {"yield_ratio_avg_max": ratio, "peak_regions": peaks}


def screen():
    # parts3d допускает упрощённые правила при недоступном модуле материалов.
    # Для сравнения с архивом требуем штатные правила геометрии и материалов.
    if F.FUNNEL not in sys.path:
        sys.path.insert(0, F.FUNNEL)
    import funnel_space  # noqa: F401
    import make_model  # noqa: F401

    old, source, old_hash = read_package("v33")
    new, target, new_hash = read_package("v34_choke")
    archive_path = HERE / "l3_v33" / "fea3d_results_l3_v33.json.gz"
    raw = archive_path.read_bytes()
    data = json.loads(gzip.decompress(raw))
    checks = data["merge_checks"]
    if (not checks["indices_ok"] or checks["n"] != len(source) or len(data["variants"]) != len(source)
            or any(checks[k] for k in ("missing", "duplicate_conflict", "meta_mismatch", "index_errors", "unreadable"))):
        raise ValueError("Исходный архив не прошёл проверки слияния")
    if (old["level"] != new["level"] or data["opts"]["level"] != old["level"]
            or data["code_sha"] != F.code_sha() or data["cases_sha256"] != old["cases_sha256"]
            or data["opts"]["static_fracs"] != old["opts"]["static_fracs"]
            or old["opts"]["static_fracs"] != new["opts"]["static_fracs"]):
        raise ValueError("Не совпали постановки статического расчёта")

    lookup = {}
    for case, row in zip(source, data["variants"], strict=True):
        if (row["j"], row["idx"]) != (case["j"], case["idx"]):
            raise ValueError("Нарушена идентичность вариантов исходного архива")
        for definition, result in zip(F.case_parts(case)[0], row["parts"], strict=True):
            identity = (case["j"], case["idx"], definition["id"])
            if identity in lookup or result["id"] != definition["id"] or result["level"] != old["level"]:
                raise ValueError(f"Деталь неоднозначна или не соответствует входу: {identity}")
            lookup[identity] = (definition, result)

    threshold = data["criteria"]["yield_ratio_max"]
    rows = []
    for case in target:
        matched, unmatched = {}, []
        for definition in F.case_parts(case)[0]:
            part_id = definition["id"]
            pair = lookup.get((case["j"], case["idx"], part_id))
            if pair is None or pair[0] != definition:
                unmatched.append(part_id)
                continue
            matched[part_id] = nominal_yield(pair[1])
        exceed = [p for p, values in matched.items() if values["yield_ratio_avg_max"] > threshold]
        rows.append(dict(target=case["key"], j=case["j"], idx=case["idx"], matched_static=matched,
                         unmatched=unmatched, matched_above_yield_limit=exceed))
    return dict(source_run="20261206T225216Z-bfd5", archive_sha256=hashlib.sha256(raw).hexdigest(),
                source_manifest_sha256=old_hash, target_manifest_sha256=new_hash, code_sha=F.code_sha(),
                method="Сравнение полных входов case_parts при совпадении j, idx и id детали. "
                       "По совпавшим входам приведён осреднённый пик σ/σ0,2 при 100 % на основной сетке "
                       "из архива v3.3. Частоты, сходимость и полный вердикт v3.4 здесь не оценивались.",
                yield_ratio_max=threshold, n_target_parts=sum(len(v["matched_static"]) + len(v["unmatched"]) for v in rows),
                n_matched_parts=sum(len(v["matched_static"]) for v in rows),
                n_variants_with_matched_exceedance=sum(bool(v["matched_above_yield_limit"]) for v in rows),
                variants=rows)


if __name__ == "__main__":
    print(json.dumps(screen(), indent=2, ensure_ascii=False, allow_nan=False))
