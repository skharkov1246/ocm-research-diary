"""План демонстрации для KV-3. Печатает сценарии в CSV; расчёты не являются данными испытаний."""
import csv
import json
import math
import sys
from pathlib import Path

from scipy.stats import binom, chi2


FEA_SUMMARY = Path(__file__).resolve().parents[1] / "fea_mass/l3_v33/fea3d_summary_l3_v33.json"
HOT_SECTION_HORIZON_H = json.loads(FEA_SUMMARY.read_bytes())["criteria"]["life_h_min"]
SURVIVAL_TARGET = 0.9
MTBF_TARGET_H = 5000
AVAILABILITY_TARGET = 0.995
RESTORATION_H = 24


def completing_units(failures, confidence):
    """Минимум независимых изделий для заданного предельного числа отказов до горизонта."""
    n = failures + 1
    while binom.cdf(failures, n, 1 - SURVIVAL_TARGET) > 1 - confidence:
        n += 1
    return n


def scenarios():
    # При заранее зафиксированной работающей экспозиции 2 λ_U T = χ²_(2r+2, C).
    availability_mtbf_h = RESTORATION_H * AVAILABILITY_TARGET / (1 - AVAILABILITY_TARGET)
    for confidence in (0.90, 0.95):
        for failures in (0, 1, 2):
            factor = chi2.ppf(confidence, 2 * (failures + 1)) / 2
            yield dict(confidence=confidence, max_failures=failures,
                       mtbf_target_h=MTBF_TARGET_H, mtbf_exposure_h=math.ceil(MTBF_TARGET_H * factor),
                       availability_target=AVAILABILITY_TARGET, assumed_mean_restoration_h=RESTORATION_H,
                       availability_implied_mtbf_h=round(availability_mtbf_h, 6),
                       availability_conditional_exposure_h=math.ceil(availability_mtbf_h * factor),
                       life_horizon_h=HOT_SECTION_HORIZON_H, target_surviving_fraction=SURVIVAL_TARGET,
                       units_enrolled_for_life_horizon=completing_units(failures, confidence))


if __name__ == "__main__":
    rows = list(scenarios())
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
