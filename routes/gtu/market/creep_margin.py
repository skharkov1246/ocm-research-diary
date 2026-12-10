"""Steady centrifugal load and hot-metal temperature at the project life criterion."""
import csv
import json
import math
import sys

import numpy as np
from numpy.polynomial import Polynomial

from scipy.optimize import brentq

import geometry_link as model
from blocks import turbine
from fit_screen import DETAILS, screen


def bounds(stress_mpa, metal_c, target_h, life_factor, material):
    """Hold geometry and stress fixed for the temperature boundary and vice versa."""
    shift, _ = model.strength.creep_material(material)
    test_h = target_h * life_factor
    allowable, extrapolated = model.strength.sigma_allow(metal_c, test_h, shift)
    limit_c = brentq(lambda temp: model.strength.sigma_allow(temp, test_h, shift)[0] - stress_mpa,
                     metal_c - 40, metal_c + 40)
    nominal, nominal_extra = model.strength.rupture_hours(stress_mpa, metal_c, shift)
    higher, higher_extra = model.strength.rupture_hours(stress_mpa, metal_c + 10, shift)
    crossing, cross_extra = model.strength.rupture_hours(stress_mpa, limit_c, shift)
    if not math.isclose(crossing, test_h, rel_tol=1e-6):
        raise ValueError("Forward and inverse life calculations disagree")
    return dict(rebuilt_h=nominal / life_factor, allow_MPa=allowable,
                stress_margin_pct=100 * (allowable / stress_mpa - 1), limit_C=limit_c,
                temperature_margin_K=limit_c - metal_c, plus10K_h=higher / life_factor,
                outside_LMP_range_check=any((extrapolated, nominal_extra, higher_extra, cross_extra)))


def fit_sensitivity(lmp, temperature_c, target_h, base_allowable):
    """Repeat the same quadratic fit, leaving out one published material datum at a time."""
    data = lmp["data"]
    c = lmp["C"]
    abscissa = np.array([(temp + 273.15) * (c + math.log10(h)) for temp, h, _, _ in data])
    log_stress = np.log10([stress for _, _, stress, _ in data])
    target = (temperature_c + 273.15) * (c + math.log10(target_h))
    # Scaling the abscissa avoids the poorly conditioned raw quadratic normal equations.
    full = 10 ** Polynomial.fit(abscissa, log_stress, 2)(target)
    if not math.isclose(full, base_allowable, rel_tol=1e-5):
        raise ValueError("Independent quadratic fit disagrees with project strength curve")
    reduced = [10 ** Polynomial.fit(np.delete(abscissa, i), np.delete(log_stress, i), 2)(target)
               for i in range(len(data))]
    return dict(target_P=target, P_below_data_pct=max(0, 100*(1-target/min(abscissa))),
                omit_one_min_MPa=min(reduced), omit_one_max_MPa=max(reduced))


def calculate():
    selected = {r["uid"] for r in screen() if r["fuel_WH_heat90_pass"]}
    source = json.loads(DETAILS.read_bytes())
    rows = []
    lmp = json.loads((model.GTU / "platform/fea/materials.json").read_bytes())["in713c"]["lmp"]
    with model.recup_lane._state():
        for candidate in source["rows"]:
            uid = candidate["uid"]
            if uid not in selected:
                continue
            record = model.PE.evaluate(candidate["g"], model.recup_lane.KV, detail=True, uid=uid)
            life = record["blocks"]["life_hot"]
            hot, = [s for s in life["stages"] if s["turbine"] == "ГГ" and s["stage"] == 2]
            if (not record["feasible"] or hot["cooled"] or life["curve"] != "min_x2"
                    or hot["mat"] != "K418" or hot["life_min_x2_h"] != candidate["life_x2_h"]):
                raise ValueError(f"{uid}: recheck the archived life, limiting stage and material")
            sensitivity = bounds(hot["sigma_MPa"], hot["T_metal_C"], turbine.LIFE_MIN, life["life_factor"], hot["mat"])
            sensitivity.update(fit_sensitivity(lmp, hot["T_metal_C"], turbine.LIFE_MIN*life["life_factor"],
                                               sensitivity["allow_MPa"]))
            # Stage temperatures and stresses in the public report are rounded to 0.1.
            if not math.isclose(sensitivity["rebuilt_h"], hot["life_min_x2_h"], rel_tol=.005):
                raise ValueError(f"{uid}: cannot recover archived limiting life from reported values")
            rows.append(dict(uid=uid, rpm=record["blocks"]["blocks"]["shaft"]["n_engine_rpm"],
                             stress_MPa=hot["sigma_MPa"], metal_C=hot["T_metal_C"],
                             archive_h=hot["life_min_x2_h"],
                             **{k: v if isinstance(v, bool) else round(float(v), 4) for k, v in sensitivity.items()}))
    if {r["uid"] for r in rows} != selected or not rows:
        raise ValueError("Incomplete commercial shortlist")
    return rows


if __name__ == "__main__":
    data = calculate()
    writer = csv.DictWriter(sys.stdout, fieldnames=data[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
