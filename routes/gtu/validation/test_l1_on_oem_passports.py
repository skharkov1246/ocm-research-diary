"""L04: цепочка оценки концепций KV на серийных машинах (l1_on_oem_passports.py).

Запуск из корня репозитория: python3 -m pytest -q routes/gtu/validation/test_l1_on_oem_passports.py
"""
import glob
import json
import math
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import l1_on_oem_passports as L  # noqa: E402
import gtu_cycle as GC  # noqa: E402
import gtu_family as F  # noqa: E402
import funnel_space as FS  # noqa: E402

RES = os.path.join(HERE, "l1_on_oem_passports.json")


def _pairs():
    return F.eta_gen_pairs(sorted(glob.glob(os.path.join(L.FLEET, "*.json"))))


def _pp(i):
    return L.passport(next(m for m in L.MACHINES if m["id"] == i), _pairs())


def test_turb_split_parses_passport_strings():
    assert L.turb_split("GP 2 (reaction) + PT 2 (reaction)", "two") == (2, 2)
    assert L.turb_split("1 CT + 2 PT (single-stage compressor turbine, 2-stage free power turbine)", "two") == (1, 2)
    assert L.turb_split("GP 2 (reaction) + PT 1 (reaction)", "two") == (2, 1)
    assert L.turb_split("3 (reaction, single shaft)", "single") == (3, 0)
    with pytest.raises(ValueError):
        L.turb_split("4", "two")


def test_passport_point_taurus60_gs():
    pp = _pp("taurus60:GS")
    assert pp["eff_pct"] == pytest.approx(360000 / 11430) and pp["eff_printed_pct"] == 31.5
    assert (pp["n_comp"], pp["n_gg"], pp["n_pt"], pp["shafts"]) == (12, 3, 0, "single")
    assert pp["eta_gen"] == F.ETA_GEN and pp["P_shaft_kW"] == pytest.approx(5670 / F.ETA_GEN)
    assert pp["air_kg_s"] == pytest.approx(21.77 / 1.017)


def test_core_wrapper_reproduces_gtu_cycle():
    """вторая проверка ядра: funnel_space._core с подменёнными долями охлаждения против gtu_cycle.cycle в точке калибровки
    Taurus 60 (двухвальная схема): расхождение - не больше 0,1 п. п. КПД, 3 K выхлопа, 1 % удельной работы"""
    import json as _j
    st = _j.load(open(os.path.join(L.GTU, "gtu_study_results.json"), encoding="utf-8"))["T60"]
    pp = dict(PR=st["PR"], n_comp=12)
    r = L.core(pp, st["T41_C"], st["eta_pc"], st["eta_pt_gg"], st["eta_pt_pt"], st["x_ngv"], st["x_rot"], 2)
    c = GC.cycle(st["PR"], st["T41_C"], eta_pc=st["eta_pc"], eta_pt_gg=st["eta_pt_gg"], eta_pt_pt=st["eta_pt_pt"],
                 x_ngv=st["x_ngv"], x_rot=st["x_rot"], x_leak=st["x_leak"], W1=1.0)
    assert abs(r["eta"] - c["eff"]) * 100 <= 0.1
    assert abs(r["Tstack"] - 273.15 - c["EGT_C"]) <= 3.0
    assert r["wnet"] / 1e3 == pytest.approx(c["sp_work_kJkg"], rel=0.01)
    assert FS.cool_air is L.FS.cool_air and FS.cool_air.__name__ == "cool_air"      # подмена снята


def test_solve_matches_power_and_fuel_basis():
    """T41 подобрана под паспортную мощность на валу; КПД на клеммах = мощность клемм / теплота топлива - тот же перевод
    вал -> клеммы, что у мощности (вторая проверка: через расход топлива, а не через КПД на валу)"""
    pp = _pp("taurus60:GS")
    for key in ("cal", "family", "L0"):
        o = L.Chain(key).solve(pp)
        assert o["status"] == "ok"
        r, _ = L.Chain(key).point(pp, o["T41_C"], o["cool"])
        assert r["wnet"] * pp["air_kg_s"] / 1e3 == pytest.approx(pp["P_shaft_kW"], rel=1e-4)
        assert o["eta_iface_pct"] == pytest.approx(pp["P_kW"] / (o["Wf_kg_s"] * GC.LHV / 1e3) * 100, rel=1e-4)


def test_cooling_class_follows_t41():
    pp = _pp("taurus60:GS")
    o = L.Chain("L0").solve(pp)
    lim = dict(L.CLASSES)
    prev = {"U": 700.0, "N": 1000.0, "K": 1050.0}[o["cool"]]
    assert prev <= o["T41_C"] <= lim[o["cool"]] or o["above_class"]
    k = L.Chain("L0", cool="K").solve(pp)
    assert k["cool"] == "K" and k["eta_iface_pct"] < o["eta_iface_pct"]      # больше охлаждения - ниже КПД


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_results_file_arithmetic():
    d = json.load(open(RES, encoding="utf-8"))
    n = 0
    for rec in d["records"]:
        pp = rec["passport"]
        for key, c in rec["chains"].items():
            for o in ([c] if "status" in c else [c["eps_kv3"], *c["sweep"]]):
                if o.get("status") != "ok":
                    continue
                assert o["eta_iface_pct"] == pytest.approx(o["eta_shaft_pct"] * pp["eta_gen"], rel=1e-9)
                assert o["d_eta_pp"] == pytest.approx(o["eta_iface_pct"] - pp["eff_pct"], abs=1e-9)
                assert o["eta_iface_pct"] == pytest.approx(pp["P_kW"] / (o["Wf_kg_s"] * GC.LHV / 1e3) * 100, rel=1e-3)
                n += 1
    assert n >= 40
    v = d["verdict"]["L1"]
    gs = next(r for r in d["records"] if r["passport"]["id"] == "taurus60:GS")
    assert v["taurus60_gs_err_pp"] == gs["chains"]["L1"]["d_eta_pp"]
    assert v["claimed_adv_vs_passport_pp"][0] == pytest.approx(d["claim"]["gg1"]["eff_el_calibrated_pct"] - 360000 / 11430)
    assert math.isclose(v["like_for_like_adv_pp"][0], d["claim"]["gg1"]["eff_el_calibrated_pct"] - gs["chains"]["L1"]["eta_iface_pct"])
    assert all(isinstance(d["verdict"][k][f], bool) for k in ("cal", "L0", "L1")
               for f in ("claimed_above_worst_optimism", "like_for_like_above_2sd"))
    lo, hi = d["verdict"]["publish"]["like_for_like_range_pp"]
    assert lo == min(min(d["verdict"][k]["like_for_like_adv_pp"]) for k in ("cal", "L0", "L1")) and lo < hi
