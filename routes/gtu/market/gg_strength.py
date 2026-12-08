"""Rebuild the matched PT1 airfoil and its centrifugal section loads for the published GG winner."""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import gmsh
import numpy as np
from scipy.optimize import brentq

import gg_match as match
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fea_mass"))
import geom3d as geom
import parts3d
from materials3d import for_part

HERE = Path(__file__).resolve().parent
WINNER = HERE / "gg_match_margin.json"


def export_airfoil(stage, rpm, brep):
    """Apply the inserted-airfoil loft from geom3d.axial_sector, excluding the platform and mount."""
    hub, tip = (stage["Dm"] - stage["H3"]) / 2, (stage["Dm"] + stage["H3"]) / 2
    sections = parts3d._free_vortex_sections(stage, rpm, hub, tip)
    platform = geom.A["plat_t_c"] * stage["chord_R"]
    root = hub + platform
    geom._init(gmsh, threads=1)
    try:
        gmsh.model.add("matched_PT1_bare_airfoil")
        occ = gmsh.model.occ
        wires = []
        for i, section in enumerate(sections):
            r = root - 0.3 * platform if i == 0 else section["r"]
            points, _ = geom._airfoil(section["c_ax"], section["beta_in"], section["beta_out"],
                                      section["t_max_c"], geom.A["t_te_c"])
            points -= points.mean(axis=0)
            tags = [occ.addPoint(r, y, x) for x, y in points]
            wires.append(occ.addWire([occ.addSpline(tags + [tags[0]])]))
        solid, = occ.addThruSections(wires, makeSolid=True, makeRuled=False)
        occ.synchronize()
        box = occ.addBox(root, -tip, -tip, 2 * tip, 2 * tip, 2 * tip)
        exposed, _ = occ.intersect([solid], [(3, box)])
        occ.synchronize()
        assert len(exposed) == 1 and exposed[0][0] == 3
        gmsh.write(str(brep))
    finally:
        gmsh.finalize()
    return dict(hub_m=hub, tip_m=tip, exposed_root_m=root, platform_thickness_m=platform,
                sections=sections, airfoil_te_c=geom.A["t_te_c"])


def gauss(lo, hi, panels):
    x, w = np.polynomial.legendre.leggauss(6)
    width = (hi - lo) / panels
    starts = np.linspace(lo, hi, panels+1)[:-1, None]
    return (starts + (x+1)*width/2).ravel(), np.tile(w*width/2, panels)


def green_area(face, panels):
    """Signed area of a planar cap from its rim, in the tangential–axial plane."""
    edge, = gmsh.model.getBoundary([face], oriented=False)
    (lo,), (hi,) = gmsh.model.getParametrizationBounds(*edge)
    u, w = gauss(lo, hi, panels)
    pos = gmsh.model.getValue(*edge, u).reshape(-1, 3)
    tan = gmsh.model.getDerivative(*edge, u).reshape(-1, 3)
    return abs(np.sum(w*(pos[:, 1]*tan[:, 2] - pos[:, 2]*tan[:, 1]))/2)


def cad_integrals(side, caps, root, tip, panels):
    """Divergence theorem on the actual trimmed B-spline, with root and tip planar caps."""
    area, top = [green_area(f, panels) for f in caps]
    lo, hi = gmsh.model.getParametrizationBounds(*side)
    u, wu = gauss(lo[0], hi[0], panels)
    v, wv = gauss(lo[1], hi[1], 6)
    params = np.stack(np.meshgrid(u, v, indexing="ij"), axis=-1).ravel()
    x = gmsh.model.getValue(*side, params).reshape(-1, 3)[:, 0]
    tangent = gmsh.model.getDerivative(*side, params).reshape(-1, 2, 3)
    flux = np.outer(wu, wv).ravel()*np.cross(tangent[:, 0], tangent[:, 1])[:, 0]
    # The kernel can reverse the patch. The constant-field flux must close with the two caps.
    orientation = min((-1, 1), key=lambda sign: abs(sign*np.sum(flux) + top-area))
    flux *= orientation
    closure = (np.sum(flux) + top-area) / area
    assert abs(closure) < 1e-4
    volume = top*(tip-root) + np.sum(flux*(x-root))
    first = (top*(tip**2-root**2) + np.sum(flux*(x**2-root**2)))/2
    return dict(panels_u=panels, cap_flux_closure_fraction=closure, area_m2=area, volume_m3=volume,
                first_moment_m4=first)


def tetra_integrals(solid, root_face, size):
    """Independent first-order volume and root-face mesh on the same BRep."""
    mesh = gmsh.model.mesh
    mesh.clear()
    for key, value in (("MeshSizeMin", size), ("MeshSizeMax", size), ("ElementOrder", 1),
                       ("MeshSizeFromCurvature", 0), ("Algorithm3D", 1)):
        gmsh.option.setNumber("Mesh."+key, value)
    mesh.generate(3)
    tags, coords, _ = mesh.getNodes()
    xyz = np.empty((int(max(tags))+1, 3))
    xyz[tags] = coords.reshape(-1, 3)
    types, _, nodes = mesh.getElements(*solid)
    assert list(types) == [4]
    tet = xyz[nodes[0].reshape(-1, 4)]
    volume = np.linalg.det(tet[:, 1:] - tet[:, :1])/6
    assert min(volume) > 0
    types, _, nodes = mesh.getElements(*root_face)
    assert list(types) == [2]
    tri = xyz[nodes[0].reshape(-1, 3)]
    area = np.linalg.norm(np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0]), axis=1).sum()/2
    return dict(target_mesh_m=size, tets=len(volume), area_m2=area, volume_m3=volume.sum(),
                first_moment_m4=np.sum(tet[:, :, 0].mean(axis=1)*volume))


def measure(brep, root, tip, rpm, density):
    geom._init(gmsh, threads=1)
    try:
        occ = gmsh.model.occ
        solid, = occ.importShapes(str(brep))
        occ.synchronize()
        faces = gmsh.model.getBoundary([solid], oriented=False)
        caps = sorted((f for f in faces if gmsh.model.getType(*f) == "Plane"),
                      key=lambda f: occ.getCenterOfMass(*f)[0])
        side, = (f for f in faces if f not in caps)
        assert len(caps) == 2 and gmsh.model.getType(*side) == "BSpline surface"
        for face, position in zip(caps, (root, tip)):
            assert abs(occ.getCenterOfMass(*face)[0]-position) < 1e-7
        cad = [cad_integrals(side, caps, root, tip, n) for n in (128, 256, 512)]
        meshes = [tetra_integrals(solid, caps[0], h) for h in (.002, .001, .0007)]
        # Default kernel mass properties provide a useful negative control on this long spline.
        default_occ = dict(area_m2=occ.getMass(*caps[0]), volume_m3=occ.getMass(*solid),
                           first_moment_m4=occ.getMass(*solid)*occ.getCenterOfMass(*solid)[0])
        for item in [*cad, *meshes, default_occ]:
            force = density * (math.tau*rpm/60)**2 * item["first_moment_m4"]
            item.update(outer_mass_kg=density*item["volume_m3"], centrifugal_N=force,
                        normal_MPa=force/item["area_m2"]/1e6,
                        overspeed_120_normal_MPa=1.2**2*force/item["area_m2"]/1e6)
        for key in ("area_m2", "volume_m3", "first_moment_m4", "normal_MPa"):
            assert math.isclose(cad[-1][key], cad[-2][key], rel_tol=.0001)
            assert math.isclose(cad[-1][key], meshes[-1][key], rel_tol=.003)
        return dict(cad=cad, tetra=meshes, rejected_default_occ=default_occ)
    finally:
        gmsh.finalize()


def run(brep):
    winner = json.loads(WINNER.read_bytes())["winner"]
    with match.alt.model.recup_lane._state():
        bound = match.capture(winner)
        state = match.solve(bound, "calibrated", resize=True)
        row = match.result(bound, state, "calibrated", resize=True, detail=True)
    source = winner["models"]["calibrated"]
    assert row["id"] == winner["id"] and source["hottest_life_constraint"]["station"] == "PT1"
    assert row["native_l1"] == row["continuity_l1"] == row["hard_process"] == "pass"
    stage = row["continuity_stages"][1]  # ordered GG1, PT1, PT2
    thermal = row["continuity_thermal_stages"][1]
    process = row["process_thermal_stages"][1]
    assert thermal["turbine"] == "СТ" and thermal["stage"] == stage["stage"] == 1
    assert thermal["life_min_x2_h"] == source["continuity_life_h"]
    assert process["sigma_MPa"] == source["hottest_life_constraint"]["stress_MPa"]
    assert bound["geom"]["pt_blisk"] == [False, False] and not thermal["cooled"] and thermal["mat"] == "K418"
    rpm = state["n"][1]
    assert math.isclose(stage["H3"]*1000, source["stages"]["PT1"]["H3_mm"]) and math.isclose(rpm, source["pt_rpm"])
    material = for_part(thermal["mat"])
    density = parts3d._rho(thermal["mat"])
    model = match.alt.model.track.ST()
    T = stage["T_rel_in"] - 273.15
    stress = model.blade_root(density, stage["AN2"])
    assert math.isclose(stress, thermal["sigma_MPa"], abs_tol=0.051)
    shape = export_airfoil(stage, rpm, brep)
    load = measure(brep, shape["exposed_root_m"], shape["tip_m"], rpm, density)
    pt = state["ch"]["sections"][1]
    flow = pt["m"]*state["air"]
    rotor_count = len(state["pt"]["stages"])
    power = flow * pt["w"] / rotor_count
    blades, vanes = bound["fc"]["zt"], bound["fc"]["zn"]
    torque = power / (math.tau * rpm / 60)
    omega = math.tau * rpm / 60
    rm = stage["Dm"] / 2
    delta_cu = stage["psi"] * omega * rm  # native axial exit has zero absolute swirl
    euler_torque = flow * rm * delta_cu
    assert math.isclose(euler_torque, torque, rel_tol=1e-9)
    assert math.isclose(rotor_count*power*state["spec"].get("eta_m", 0.99), state["shaft"][1], rel_tol=1e-9)
    assessed = dict(rpm=rpm, vanes=vanes, blades=blades, gas_kg_s=flow, gas_fraction=pt["b"],
                    inlet_K=pt["T_in"], inlet_total_Pa=state["pg"]*(1-state["spec"]["dp_duct"]),
                    shaft_interface=bound["C"]["build"]["rjoint"], stage=stage, material=thermal["mat"],
                    rpm_overspeed=1.2*rpm, density_kg_m3=density, temperature_C=T, geometry=shape,
                    gas_power_W=power, gas_torque_Nm=torque, gas_torque_per_blade_Nm=torque/blades,
                    pt_stage_count=rotor_count, euler_delta_Cu_m_s=delta_cu, euler_torque_Nm=euler_torque,
                    centrifugal=load)
    limits = dict(temperature_C=T, UTS_proxy_MPa=material.uts(T), yield_proxy_MPa=material.ys(T),
                  rupture_50000h_MPa=model.sigma_allow(T,hours=50000)[0],
                  process=process, continuity=thermal)
    sigma = load["cad"][-1]["normal_MPa"]
    typical_h, extrap_P = model.rupture_hours(sigma, T)
    boundary_T = brentq(lambda temp: model.sigma_allow(temp, hours=50000)[0] - sigma, 550.0, 850.0)
    limits.update(estimated_typical_h=typical_h, estimated_min_x2_h=typical_h / 2,
                  fit_flags_extrapolated_P=extrap_P, for_25000h_max_metal_C=boundary_T,
                  for_25000h_temperature_margin_K=boundary_T-T, LMP_C=model._data()["lmp"]["C"])
    tree = HERE.parent
    inputs = [WINNER, Path(__file__), Path(match.__file__), Path(geom.__file__), Path(parts3d.__file__),
              Path(model.__file__), tree/"funnel/meanline_l1.py", tree/"platform/fea/materials.json"]
    return dict(id=winner["id"], genome_sha256=winner["sha256"],
                inputs_sha256={str(p.relative_to(tree)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
                form="calibrated", geometry_source="continuity", station="PT1", gmsh=gmsh.__version__,
                brep_sha256=hashlib.sha256(brep.read_bytes()).hexdigest(), assessed=assessed, limits=limits)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="directory for BRep and JSON")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    result = run(args.out / "gg_strength_pt1.brep")
    (args.out / "gg_strength_pt1.json").write_text(json.dumps(result, indent=1, ensure_ascii=False, allow_nan=False)+"\n")
