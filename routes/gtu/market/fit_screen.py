"""Совместный расчёт габарита, топлива и тепла по опубликованным строкам a63a.

python routes/gtu/market/fit_screen.py > /tmp/fit_screen.csv
"""
import csv
import json
import math
import sys
from pathlib import Path


GTU = Path(__file__).resolve().parents[1]
DETAILS = GTU / "process/recup_dropin_KV-3_a63a.json"
FLEET = GTU / "fleet/gtu_fleet_taurus60.json"


def screen():
    details = json.loads(DETAILS.read_bytes())
    fleet = json.loads(FLEET.read_bytes())
    ref, = (r for r in fleet["records"] if r["variant"] == "GS")
    width, height = ref["pkg_W_m"], ref["pkg_H_m"]
    ref_heat_rate = ref["heat_rate_kJ_kWh"] / 1000  # ГДж на МВт·ч
    rows = []
    uids = set()
    for concept in details["rows"]:
        uid = concept["uid"]
        if uid in uids:
            raise ValueError(f"{uid}: повтор UID в исходном отборе")
        uids.add(uid)
        if not concept["reproduced"] or not concept["feasible"]:
            raise ValueError(f"{uid}: нужна воспроизведённая допустимая строка")
        d = concept["dropin"]
        package = d["pkg_fit"]
        if package["pkg_LWH_m"] != [ref["pkg_L_m"], width, height]:
            raise ValueError(f"{uid}: габарит референса отличается от паспорта GS")
        heat_rate = 360 / concept["eff_el"]  # электрический КПД в процентах
        # То же приближение постоянной теплоёмкости, что и в recup_lane.dropin_fields.
        heat = (d["W_exh"] / ref["exh_flow_kg_s"] * (d["EGT_C"] - 120)
                / (ref["exh_temp_C"] - 120))
        # Поля архива опубликованы с округлением; количество по сценариям
        # считаем по сохранённому показателю, после независимой сверки.
        if not math.isclose(heat, d["exh_heat_above_120C_x"], rel_tol=0, abs_tol=0.001):
            raise ValueError(f"{uid}: расход и температура не воспроизводят тепловой индекс")
        heat = d["exh_heat_above_120C_x"]
        side_margin_mm = round(1000 * (width - package["side_W_m"]))
        height_ok = package["H_m"] <= height
        size_ok = side_margin_mm >= 0 and height_ok
        if size_ok != (package["side_fits"] and package["H_fits"]):
            raise ValueError(f"{uid}: не воспроизводится признак габарита")
        fuel_better = heat_rate < ref_heat_rate
        states = d["pnp_states"]
        rows.append(dict(uid=uid, pareto_eff_mass=int(concept["on_front"]),
                         eta_el_model_pct=concept["eff_el"], heat_rate_model_GJ_MWh=round(heat_rate, 4),
                         better_heat_rate=int(fuel_better), side_width_m=package["side_W_m"],
                         height_m=package["H_m"], total_width_margin_mm=side_margin_mm,
                         exhaust_heat_above_120C_vs_GS=heat,
                         side_WH_pass=int(size_ok), fuel_WH_heat90_pass=int(fuel_better and size_ok and heat >= 0.9),
                         fuel_WH30mm_heat90_pass=int(fuel_better and height_ok and side_margin_mm >= 60 and heat >= 0.9),
                         supports_frame=states["опоры и рама"], enclosure=states["укрытие"], start=states["пуск"]))
    if not rows:
        raise ValueError("Нет опубликованных вариантов")
    return rows


if __name__ == "__main__":
    result = screen()
    writer = csv.DictWriter(sys.stdout, fieldnames=list(result[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
