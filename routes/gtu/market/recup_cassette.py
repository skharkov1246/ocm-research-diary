"""Размеры и масса съёмных секций верхнего рекуператора. Запуск из окружения трека, CSV в stdout."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

PROCESS = Path(__file__).resolve().parents[1] / "process"
sys.path.insert(0, str(PROCESS))
import process_eval as model
import recup_lane


def calculate(options):
    data = json.loads((PROCESS / "recup_dropin_KV-3_a63a.json").read_bytes())
    ref = recup_lane._t60gs()
    for concept in data["rows"]:
        d = concept["dropin"]
        if not (360 / concept["eff_el"] < ref["heat_rate_kJ_kWh"] / 1000 and d["exh_heat_above_120C_x"] >= 0.9):
            continue
        uid = concept["uid"]
        rec = model.evaluate(concept["g"], "KV-3", detail=True, uid=uid)
        hx = rec["blocks"]["sizing"]["hx"]["рекуператор"]
        archived = d["recup_core"]
        if (not rec["feasible"] or not hx["ok"] or hx["tech"] != "foil"
                or any(abs(hx[k] - archived[k]) > 1e-4 for k in ("V_core_m3", "A_m2", "mass_kg"))
                or abs(rec["eff_el"] - concept["eff_el"]) > 0.001):
            raise ValueError(f"{uid}: повтор расходится с архивом")
        face = hx["A_front_m2"]
        if not math.isclose(hx["L_m"] * face, hx["V_core_m3"], abs_tol=0.00005):
            raise ValueError(f"{uid}: объём и длина каналов расходятся")
        part, = (r for r in rec["mass"]["rows"] if r["name"] == "рекуператор")
        spec = dict(name="рекуператор", type=part["detail"]["type"], A_m2=hx["A_m2"])
        nominal = model.MM.block_hx(spec, level=1)["mass_kg"]
        upper = model.MM.block_hx(spec, level=2)["mass_kg"]
        if abs(nominal - part["mass_kg"]) > 0.02 or spec["type"] != "psr":
            raise ValueError(f"{uid}: тип или масса расходятся с ведомостью")
        thickness = archived["V_with_headers_m3"] / face
        base = d["pkg_fit"]["H_m"]
        roof = ref["pkg_H_m"]
        for nx, ny in ((1, 1), (2, 2), (2, 3), (3, 3)):
            n = nx * ny
            side = math.sqrt(face / n)
            opening = side + 2 * options.edge_m
            axial = nx * side + (nx - 1) * options.gap_m
            width = ny * side + (ny - 1) * options.gap_m
            payload = upper / n + options.extra_kg
            box_ok = (axial <= d["L_engine_m"] and width <= ref["pkg_W_m"] - 0.06 and base + thickness <= roof - 0.5)
            yield dict(uid=uid, nx=nx, ny=ny, N=n, foil_flow_length_m=round(hx["L_m"], 5),
                       total_core_face_m2=round(face, 5), model_core_kg=part["detail"]["core_kg"],
                       whole_recup_nominal_kg=nominal, whole_recup_upper_kg=upper,
                       extra_per_section_kg=options.extra_kg, section_nominal_kg=round(nominal / n + options.extra_kg, 3),
                       section_upper_kg=round(payload, 3), section_side_m=round(side, 4), depth_m=round(thickness, 4),
                       hatch_required_m=round(opening, 4), setdown_rectangle_m2=round(opening**2, 4),
                       installed_length_m=round(axial, 4), installed_width_m=round(width, 4),
                       installed_height_m=round(base + thickness, 4), vertical_travel_m=round(roof + options.edge_m - base, 4),
                       hook_elevation_excluding_rig_m=round(roof + options.edge_m + thickness, 4),
                       net_payload_limit_kg=options.net_kg, square_hatch_available_m=options.hatch_m,
                       simplified_bounding_box_pass=int(box_ok), payload_pass=int(payload <= options.net_kg),
                       hatch_pass=int(opening <= options.hatch_m),
                       conditional_match=int(box_ok and payload <= options.net_kg and opening <= options.hatch_m))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--net-kg", type=float, default=150., help="чистый лимит массы самой кассеты, кг")
    parser.add_argument("--hatch-m", type=float, default=.85, help="меньшая сторона чистого прямоугольного проёма")
    parser.add_argument("--extra-kg", type=float, default=10., help="добавочная масса нового крепления на кассету")
    parser.add_argument("--edge-m", type=float, default=.05, help="запас у кромки при извлечении")
    parser.add_argument("--gap-m", type=float, default=.05, help="промежуток между соседними кассетами")
    args = parser.parse_args()
    if any(not math.isfinite(v) or v < 0 for v in vars(args).values()) or min(args.net_kg, args.hatch_m) <= 0:
        parser.error("Требуются положительные размеры проёма и грузоподъёмность, неотрицательные массы и зазоры")
    with recup_lane._state():
        rows = list(calculate(args))
    if not rows or len(rows) != len({(r["uid"], r["N"]) for r in rows}):
        raise ValueError("Отсутствуют строки или повторяются UID и число секций")
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
