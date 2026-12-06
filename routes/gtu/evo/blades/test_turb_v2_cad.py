#!/usr/bin/env python3
"""Проверки turb_v2_cad.py (pytest): сечения — копия blade_geom, масса тела вращения по правилу модели, ступень с уменьшенным
числом лопаток через gmsh (одно тело, баланс объёма, счёт лопаток, радиус, повтор md5 и чтение STEP), записанные метаданные лидера.

  python3 -m pytest -q test_turb_v2_cad.py          # ≈ 30 с; без gmsh — пропуск частей с OCC
  TURB_V2_CAD_FULL=1 python3 -m pytest -q test_turb_v2_cad.py   # + ступень 4 лидера целиком (≈ 2 мин) против метаданных
"""
import json
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import turb_v2_cad as C   # noqa: E402
import turb_v2 as T2      # noqa: E402


@pytest.fixture(scope="module")
def lead():
    eid = C.leader_id()
    e = C.load_elite(eid)
    return eid, e, C.model_geometry(e)


@pytest.fixture(scope="module")
def meta(lead):
    path = os.path.join(HERE, f"turb_v2_cad_{lead[0]}.json")
    return json.load(open(path, encoding="utf-8"))


def test_sections_copy_blade_geom(lead):
    """сечения CAD (s = 0…1) совпадают с сечениями модели blade_geom.turbine_rotor_blade — копия закона, не своя геометрия"""
    eid, e, r = lead
    p = T2.decode(np.asarray(e["g"], float))
    nst = int(r["meta"]["nst"])
    for k in range(1, nst + 1):
        st, bl = r["geom"]["stages"][k - 1], r["geom"]["blades"][k - 1]
        taper = p["taper_L"] if k == nst else p["taper"]
        secs = C.sections(st, p, taper, list(np.linspace(0.0, 1.0, len(bl["secs"]))))
        for (rr, poly), ref, r_ref in zip(secs, bl["secs"], bl["r"]):
            assert abs(rr - r_ref) < 1e-12
            assert np.allclose(poly, ref, atol=1e-12, rtol=0)


def test_axisym_body_mass_rule(lead):
    """тело вращения (полотно, замок — ρ диска; шейка, полка — ρ лопатки) повторяет массу диска модели (прореживание полотна —
    меньше 3e-4); корпус проходит через Dtip/2 меты на выходе ротора"""
    eid, e, r = lead
    for k in range(1, int(r["meta"]["nst"]) + 1):
        lay = C.stage_layout(e, r, k)
        prof, dz = C.axisym_profile(lay)
        v_body, v_dz = C.pappus_volume(prof), C.pappus_volume(dz)
        m = lay["rho_disk"] * v_dz * 1e-9 + lay["rho_blade"] * (v_body - v_dz) * 1e-9
        assert abs(m / lay["m_disk_model"] - 1) < 3e-4, k
        assert abs((lay["rm"] + lay["H3"] / 2) - lay["r_tip"]) < 1e-12
        assert lay["s_list"][0] < 0.0 and lay["s_list"][-1] > (lay["r_tip"] - lay["rh"]) / lay["Hr"]
        if lay["inserted"]:
            assert lay["w_neck"] > 0 and lay["rh"] - lay["t_plat"] > lay["r_ft"]


@pytest.fixture(scope="module")
def small(lead, tmp_path_factory):
    """ступень 4 лидера с 6 лопатками (перо на угле π — случай, на котором слияние без нечёткости давало два тела), STEP дважды"""
    pytest.importorskip("gmsh")
    eid, e, r = lead
    lay = C.stage_layout(e, r, int(r["meta"]["nst"]))
    lay["zt"] = 6
    da, db = tmp_path_factory.mktemp("cad_a"), tmp_path_factory.mktemp("cad_b")
    a = C.build_stage(lay, step_path=str(da / "s.step"))
    b = C.build_stage(lay, step_path=str(db / "s.step"))
    rr = C.read_step_checks(str(da / "s.step"), lay)
    return lay, a, b, rr


def test_small_stage_checks(small):
    lay, a, b, rr = small
    assert a["n_volumes"] == 1 and a["checks"]["one_body"]
    assert a["checks"]["volume_balance"] and a["volume_root_overlap_mm3"] > 0 and a["checks"]["blades_disjoint"]
    assert a["step_products"] == 1 and a["n_purged"] > 0          # исходные контуры вращения убраны — в STEP одно изделие
    assert a["blades_by_faces"] == 6 and a["blades_by_tip_face"] == 6
    assert a["checks"]["tip"] and a["r_max_mm"] <= lay["r_tip"] * 1e3 * (1 + 1e-6)
    # перо в одиночку — против сплошного пера модели (ρ·∫A dr): линейчатый лофт навёрнутых сечений, обрезка конусом
    assert abs(a["parts"]["d_blade1_solid_rel"]) < 0.03


def test_small_stage_step_repeatable_and_reread(small):
    lay, a, b, rr = small
    assert a["step_md5"] == b["step_md5"] and a["step_bytes"] == b["step_bytes"]     # вторая запись в процессе — тот же файл
    assert rr["n_volumes"] == 1 and abs(rr["volume_mm3"] / a["volume_mm3"] - 1) <= C.TOL_VOL
    assert rr["blades_by_faces"] == 6 and rr["blades_by_tip_face"] == 6
    assert abs(rr["r_max_mm"] / (lay["r_tip"] * 1e3) - 1) <= C.TOL_TIP


def test_meta_leader(lead, meta):
    """метаданные лидера: литой лидер базиса frame3, модель и вердикт те же, все проверки ступеней, правило STEP ≤ 10 МБ"""
    eid, e, r = lead
    assert meta["id"] == eid and meta["route"] == "cast" and meta["basis_leader"]["cast_leader"] == eid
    assert meta["model_hash"] == T2.model_hash()
    assert meta["verdict_sha256"] == C.hashlib.sha256(open(C.verdict_of(eid), "rb").read()).hexdigest()
    nst = int(r["meta"]["nst"])
    assert [s["stage"] for s in meta["stages"]] == list(range(1, nst + 1)) and meta["passed"]
    for s, sm in zip(meta["stages"], r["meta"]["stages"]):
        assert all(s["checks"].values()), s["stage"]
        assert s["zt"] == sm["zt"] and s["blades_by_faces"] == sm["zt"] and s["blades_by_tip_face"] == sm["zt"]
        assert abs(s["d_tip_rel"]) <= C.TOL_TIP and abs(s["d_mass_rel"]) <= C.TOL_MASS
        assert abs(s["m_model_kg"] - (sm["m_disk_kg"] + sm["zt"] * sm["m_blade_kg"])) < 1e-6
    assert abs(meta["mass_model_kg"] - r["meta"]["mass_kg"]) < 1e-6
    tot = sum(s["step_bytes"] for s in meta["stages"])
    assert tot == meta["step_total_bytes"]
    assert meta["step_in_repo"] == (tot <= C.STEP_LIMIT_MB * 1e6)
    if meta["step_in_repo"]:
        for s in meta["stages"]:
            assert C.md5(os.path.join(C.CAD_DIR, eid, s["step"])) == s["step_md5"]
    else:
        assert "regenerate" in meta and all(len(s["step_md5"]) == 32 for s in meta["stages"])


@pytest.mark.skipif(not os.environ.get("TURB_V2_CAD_FULL"), reason="полная ступень — TURB_V2_CAD_FULL=1")
def test_full_last_stage_matches_meta(lead, meta, tmp_path):
    """ступень 4 лидера целиком: те же объём и проверки; при тех же gmsh и OCC — тот же md5 STEP"""
    gmsh = pytest.importorskip("gmsh")
    eid, e, r = lead
    k = int(r["meta"]["nst"])
    res = C.build_stage(C.stage_layout(e, r, k), step_path=str(tmp_path / f"{eid}_stage{k}.step"))
    rec = meta["stages"][k - 1]
    assert res["passed"]
    assert abs(res["volume_mm3"] / rec["volume_mm3"] - 1) < 1e-9
    if gmsh.__version__ == meta["tools"]["gmsh"] and C.occ_version() == meta["tools"]["occ"]:
        assert res["step_md5"] == rec["step_md5"]
