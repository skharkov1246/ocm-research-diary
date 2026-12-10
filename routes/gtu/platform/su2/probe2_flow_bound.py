#!/usr/bin/env python3
"""Верхняя граница допуска пробы 6fe6 по опубликованным точкам, без истории и решателя.

Из корня репозитория: python3 routes/gtu/platform/su2/probe2_flow_bound.py
Вывод JSON — routes/gtu/funnel/aws/l3_v3/l3_v3_probe2_flow_bound.json.
"""
import hashlib
import json
import math
from itertools import groupby
from pathlib import Path

import criteria_v3
import l3_line

ROOT = Path(__file__).resolve().parents[4]
FUNNEL = ROOT / "routes/gtu/funnel"
DATA = FUNNEL / "aws/l3_v3"


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def wheel_bound(wheel, target, pressures, tol):
    line = wheel["line"]
    rows = sorted(line["line"], key=lambda row: row["pfrac"])
    if (wheel["error"] or not wheel["line_matches_pack"] or line["criteria_versions"] != ["v3.2"]
            or [row["pfrac"] for row in rows] != pressures or len(rows) != line["points"]):
        raise ValueError(f"{wheel['dir']}: неполная или несогласованная линия")
    balanced, possible = [], []
    for row in rows:
        if line["verdicts"][l3_line.point_label(row["pfrac"])] != row["verdict"]:
            raise ValueError(f"{wheel['dir']}: вердикт точки расходится со сводкой")
        if not all(math.isfinite(row[key]) for key in ("m_wheel", "imbalance_mean", "pr_tt")):
            raise ValueError(f"{wheel['dir']}: нет чисел в точке {row['pfrac']}")
        allowed = row["imbalance_mean"] <= tol
        if allowed:
            balanced.append(row["m_wheel"])
        # У established выполнены все общие флаги, кроме residual_converged.
        # Смена только ветви невязки не может повысить reached_base до success.
        candidate = row["verdict"] in ("established", "success")
        if candidate and not allowed:
            raise ValueError(f"{wheel['dir']}: вердикт расходится с дисбалансом")
        possible.append(candidate)

    longest = max((sum(1 for _ in group) for candidate, group in groupby(possible) if candidate), default=0)
    low, high = (min(balanced), max(balanced)) if balanced else (None, None)
    inside = low is not None and low < high and low <= target <= high
    fail = []
    if not inside:
        fail.append("design_inside_line")
    if sum(possible) < l3_line.PASS_MIN_SUCCESS:
        fail.append("success_ge_min")
    if longest < l3_line.PASS_MIN_RUN:
        fail.append("run_ge_min")
    return dict(observed_v32_pass=wheel["probe"]["pass"], observed_v32_success=line["success"],
                target_kg_s=target, flow_range_imbalance_only_kg_s=[low, high],
                min_minus_target_pct=((low / target - 1) * 100 if low is not None else None),
                v33_success_at_most=sum(possible), v33_consecutive_at_most=longest,
                necessarily_failed_checks=fail)


def report():
    merged_path = DATA / "l3_v3_probe2_results.json"
    flags_path = DATA / "l3_v3_probe2_flags.json"
    jobs_path = FUNNEL / "jobs_l3_v3_probe.json"
    merged, flags, jobs = (load(p) for p in (merged_path, flags_path, jobs_path))
    cases_path = ROOT / merged["cases"]
    if hashlib.sha256(cases_path.read_bytes()).hexdigest() != merged["cases_sha256"]:
        raise ValueError("задания не совпадают с закрепом пробы")
    wheels = merged["wheels"]
    picked = {p["stage"] for p in jobs["probe"]["picked"]}
    if merged["missing"] or merged["problems"] or set(wheels) != set(merged["expected"]) or set(wheels) != picked:
        raise ValueError("набор колёс не совпадает с полной пробой")
    tol = flags["thresholds"]["imb_tol"]
    if tol != criteria_v3.CRIT_V32["imb_tol"] or tol != criteria_v3.CRIT_V33["imb_tol"]:
        raise ValueError("изменился порог дисбаланса")
    targets = {s["id"]: s["args"]["m"] for v in load(cases_path)["variants"] for s in v["stages"]}
    result = {}
    for name, wheel in sorted(wheels.items()):
        if flags["run_id"] != Path(wheel["dir"]).parent.name:
            raise ValueError(f"{name}: сводки разных прогонов")
        result[name] = wheel_bound(wheel, targets[name], jobs["input"]["pfracs"], tol)
    return dict(run_id=flags["run_id"],
                method="Для v3.2 и v3.3 дисбаланс обязателен. Диапазон включает все точки, прошедшие только его численный порог. "
                       "В v3.3 меняется только критерий невязки: число возможных success ограничено суммой success и established v3.2. "
                       "Границы оптимистичны; вердикт v3.3 отдельных точек определяется по историям.",
                inputs=[str(p.relative_to(ROOT)) for p in (merged_path, flags_path, cases_path, jobs_path)],
                imb_tol=tol, imb_tol_source="criteria_v3.tol_from_etalon: максимум дисбаланса венцов эталона 7edd × 1,1 с округлением до 4 знаков",
                min_success=l3_line.PASS_MIN_SUCCESS, min_consecutive=l3_line.PASS_MIN_RUN,
                wheels=result, full_l3_excluded_on_recorded_points=any(w["necessarily_failed_checks"] for w in result.values()))


if __name__ == "__main__":
    print(json.dumps(report(), ensure_ascii=False, indent=2, allow_nan=False))
