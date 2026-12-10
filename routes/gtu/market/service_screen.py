"""Screen KV-3 v3.4 concepts against a site's available module payload (kg).

Run from any directory. The CSV uses published level-1 module estimates and
interface classifications linked by hash to the level-3 selection.
"""
import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
SELECTION = ROOT / "routes/gtu/funnel/aws/l3_v3/l3_select_v34_choke.json"


def load_reference(ref):
    data = (ROOT / ref["path"]).read_bytes()
    if hashlib.sha256(data).hexdigest() != ref["sha256"]:
        raise ValueError(f"Контрольная сумма изменилась: {ref['path']}")
    return json.loads(data)


def screen(payloads, mass_factor):
    selection = json.loads(SELECTION.read_bytes())
    l2 = load_reference(selection["source"])
    l1 = load_reference(l2["input"])
    shortlist = selection["summary"]["l3"]
    keys = shortlist["v34"]
    if (len(set(keys)) != shortlist["n_v34"] or len(keys) != len(set(keys))
            or set(keys) != {v["key"] for v in selection["variants"] if v["in_v34"]}):
        raise ValueError("Список вариантов L3 v3.4 не согласуется с отбором")
    geometry = {v["key"]: v for v in l2["variants"]}
    modules = {(v["j"], v["idx"]): v for v in l1["selected"]}
    rows = []
    for key in keys:
        geom = geometry[key]
        variant = modules[(geom["j"], geom["idx"])]
        if variant["div_rank"] != geom["div_rank"] or variant["arch"] != geom["arch"]:
            raise ValueError(f"{key}: расходятся идентификаторы L1 и L2")
        blocks = variant["modules"]
        if not blocks or any(not math.isfinite(m["mass_kg"]) or m["mass_kg"] <= 0 for m in blocks):
            raise ValueError(f"{key}: не заданы массы модулей")
        largest = max(blocks, key=lambda m: m["mass_kg"])
        needed = largest["mass_kg"] * mass_factor
        states = {name: v["state"] for name, v in variant["plugplay"].items()}
        row = dict(key=key, architecture=variant["arch"], listed_module_types=len(blocks),
                   heaviest_module=largest["name"], module_estimate_kg=largest["mass_kg"],
                   mass_factor=mass_factor, screened_module_kg=round(needed, 3),
                   retained=sum(v == "сохраняется" for v in states.values()),
                   adapter=sum(v == "переходник" for v in states.values()),
                   rework=sum(v == "переделка" for v in states.values()),
                   reworked_interfaces=" | ".join(name for name, v in states.items() if v == "переделка"))
        if row["retained"] + row["adapter"] + row["rework"] != len(states) or len(states) != 10:
            raise ValueError(f"{key}: неполная оценка интерфейсов")
        for kg in payloads:
            row[f"fits_net_{kg:g}_kg"] = int(needed <= kg)
        rows.append(row)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--net-kg", nargs="+", type=float, default=[250, 500, 1000, 1250],
                        help="usable capacity available to the module at the actual pick position")
    parser.add_argument("--mass-factor", type=float, default=1.0, help="multiplier applied to modeled module masses")
    args = parser.parse_args()
    if any(not math.isfinite(v) or v <= 0 for v in [*args.net_kg, args.mass_factor]):
        parser.error("Нужны положительные конечные массы и коэффициент")
    if len(set(args.net_kg)) != len(args.net_kg):
        parser.error("Повтор порога грузоподъёмности")
    rows = screen(args.net_kg, args.mass_factor)
    writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
