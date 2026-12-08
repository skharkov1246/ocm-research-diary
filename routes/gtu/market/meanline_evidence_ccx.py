"""Replay the three archived turb_v2 cells on the project's reference or fine disk mesh."""
import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

BLADES = Path(__file__).resolve().parents[1] / "evo" / "blades"
sys.path.insert(0, str(BLADES))
import turb_v2 as model
import turb_v2_ccx as solver

CASES = (
    ("simple", "merged_turb2_20261204T184604Z-6ddd.json", 293, 545),
    ("full", "merged_turb2full_20261204T184604Z-6ddd.json", 803, 1008),
    ("full", "merged_turb2full_20261204T184604Z-6ddd.json", 814, 1020),
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh", choices=("ref", "fine"), default="ref")
    parser.add_argument("--cells", type=int, nargs="+", choices=[row[3] for row in CASES])
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    mesh = solver.MESH_REF if args.mesh == "ref" else solver.MESH_FINE
    point = model.point()
    dt = solver._dt()
    items, inputs = [], []
    for profile, filename, index, cell in CASES:
        if args.cells and cell not in args.cells:
            continue
        path = BLADES / "aws" / filename
        saved = json.loads(path.read_text())["archive"]["cells"][index]
        assert saved["c"] == cell and saved["meta"]["profile"] == profile and saved["meta"]["why"] == "M2h3"
        tag = f"{profile}-cell-{cell}-{args.mesh}"
        genes = saved["g"]
        result = model.evaluate(genes, profile, want_geom=True)
        assert result["feasible"], f"Cell {cell} no longer passes the upstream evaluation"
        disks = []
        for number, (geometry, stage) in enumerate(zip(result["geom"]["disks"], result["meta"]["stages"]), 1):
            case = solver.disk_case(geometry, float(point["n"]), f"{tag}_d{number}", mesh)
            boundary = solver.disc_bc(geometry, stage, point)
            disks.append(dict(stage=stage, case=case, thermal_boundary=boundary,
                              thermal_overrides=dt.envelope_members(boundary)))
        inputs.append(dict(tag=tag, source=filename, sha256=sha(path), index=index, cell=cell,
                           profile=profile, genes=genes, disks=disks))
        items.append((genes, tag, profile))
    verdicts = solver.verdict_elites(items, workers=args.workers, mesh=mesh, th_mesh=solver.TH_MESH)
    report = dict(solver=solver.DK.ccx_version(), mesh=list(mesh), thermal_mesh=list(solver.TH_MESH),
                  required_life_h=model.LIFE_H, rupture_life_divisor=model.life_factor(), min_burst=model.BURST_MIN,
                  model_sha256=sha(Path(model.__file__)), ccx_driver_sha256=sha(Path(solver.__file__)),
                  materials_sha256=sha(BLADES.parents[1] / "platform" / "fea" / "materials.json"),
                  inputs=inputs, verdicts=verdicts)
    data = (json.dumps(model.C._canon(report), ensure_ascii=False, indent=1, allow_nan=False) + "\n").encode()
    args.output.write_bytes(gzip.compress(data, mtime=0) if args.output.suffix == ".gz" else data)
    for result in verdicts:
        print(result["tag"], result["passed"], result.get("why"))


if __name__ == "__main__":
    main()
