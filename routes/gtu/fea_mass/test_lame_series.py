#!/usr/bin/env python3
"""Серия l3_lame (3D-проверка поправки Ламе): масштаб технологического отверстия цельных колёс компрессора и режим «только статика».

Проверки:
1. без поля core_bore_scale или с s = 1 детали всех случаев v3.3 и v3.4 - те же, что без поля (тот же путь кода, в geom поля нет);
   поле температур и исключение пика у сетки без r_bore_ref - как прежде;
2. s < 1 уменьшает только отверстие цельного колеса компрессора (bore = core): колёса под стяжку, радиальная турбина, сплошные
   диски осевых ступеней (тоже bore = core) не меняются; s вне [core_bore_scale_min, 1) и колесо под стяжку - отказ; only_parts;
3. геометрия (до объёмной сетки - перехват geom3d._mesh_volume): s = 1 - те же входы сетки, что без поля; s = 0,5 и 0,25 -
   край отверстия тела сектора на s·r_отв, правило размеров вне r < r_отв(s = 1) то же, внутри - не больше дуги сектора;
4. поле температур и исключение пика при s < 1 - от отверстия s = 1 (r_bore_ref);
5. fea_mass run --freq-fracs none - без частот у основной сетки и у сетки сходимости; смета make_jobs без частот (K = Kc = 1);
   узлы сетки fine из переписи (nodes_fine), повторы раннера в смете и в runner.py plan, верхняя граница по-раннерному из строк plan;
6. серия: файл случаев воспроизводится lame_series.prepare (s = 1 - тот же вход, что у источника, часть r % 4 - одно колесо);
   перепись, файл задач и проверка тождества кода (если собраны) - согласованы, одна волна, смета в рамке; файл задач
   пересобирается тем же кодом (lame_series.jobs_doc) - команды, тайм-аут ccx, opts, смета - как записано; ожидание до счёта
   воспроизводится (lame_check.expect); на числах lame_src колёс серии правило подтверждает Ламе с ошибкой сетки от отверстия
   (conv(1) источника, conv(s < 1) = 0) и с осреднением по шару, отвергает без влияния отверстия (итоги - FIXTURE); в мире
   no_effect_base_under вариант c не консервативен (k_hub_l3raw_changed); файл задач закрепляет sha256 lame_check.py, константы и
   команду check --expect --strict.
Числа FIXTURE - придуманные (правило 18). ccx не вызывается; объёмная сетка не строится. Запуск: python3 -m pytest -q test_lame_series.py
"""
import copy
import json
import os
import sys
from types import SimpleNamespace

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fea_mass as F                 # noqa: E402
import geom3d as G                   # noqa: E402
import parts3d as P                  # noqa: E402
import make_jobs_fea_mass as MJ      # noqa: E402
import lame_series as LS             # noqa: E402

CASES33 = os.path.join(HERE, "fea3d_cases_l3_v33.json")
CASES34 = os.path.join(HERE, "fea3d_cases_l3_v34_choke.json")


def _cases(path):
    return json.load(open(path, encoding="utf-8"))["cases"]


def _case(path, key):
    return copy.deepcopy(next(c for c in _cases(path) if c["key"] == key))


# --------------------------------------------------------------------------- 1. путь по умолчанию
@pytest.mark.parametrize("path", [CASES33, CASES34])
def test_default_path_same_parts(path):
    for c in _cases(path):
        p0, q0 = F.case_parts(c)
        p1, q1 = F.case_parts(dict(c, core_bore_scale=1.0))
        assert p0 == p1 and q0 == q1, c["key"]
        assert all("core_bore_scale" not in p["geom"] for p in p0)


def test_core_bore_scale_rule():
    assert G.core_bore_scale({}) == 1.0 and G.core_bore_scale(dict(bore="core", core_bore_scale=1.0)) == 1.0
    assert G.core_bore_scale(dict(bore="core", core_bore_scale=0.5)) == 0.5
    assert G.core_bore_scale(dict(bore="core", core_bore_scale=G.A["core_bore_scale_min"])) == G.A["core_bore_scale_min"]
    for bad in (0.1, 1.5, G.A["core_bore_scale_min"] * 0.99):                        # FIXTURE: вне допустимого
        with pytest.raises(ValueError):
            G.core_bore_scale(dict(bore="core", core_bore_scale=bad))
    with pytest.raises(ValueError):                                                  # колесо под стяжку: отверстие конструктивное
        G.core_bore_scale(dict(bore="tie", core_bore_scale=0.5))
    assert G.core_bore_scale(dict(bore="tie")) == 1.0


# --------------------------------------------------------------------------- 2. что масштабируется
def test_scale_only_solid_compressor_wheels():
    c = _case(CASES33, "r04_j3")                                                     # rotor_join «сварка»: колёса цельные
    p0, q0 = F.case_parts(c)
    p1, q1 = F.case_parts(dict(c, core_bore_scale=0.5))
    assert q0 == q1 and [p["id"] for p in p0] == [p["id"] for p in p1]
    n = 0
    for a, b in zip(p0, p1):
        if a["kind"] == "wheel" and a["role"] == "comp" and a["geom"].get("bore") == "core":
            assert b["geom"] == dict(a["geom"], core_bore_scale=0.5) and {k: v for k, v in b.items() if k != "geom"} == \
                {k: v for k, v in a.items() if k != "geom"}
            n += 1
        else:
            assert a == b, a["id"]                                                   # осевые ступени (сплошной диск bore = core)
    assert n == 2 and any(p["kind"] == "axial" and p["geom"].get("bore") == "core" for p in p0)


def test_tie_wheels_untouched():
    c = _case(CASES33, "r01_j131")                                                   # «сборный»: колёса под стяжку
    assert all(p["geom"].get("bore") != "core" for p in F.case_parts(c)[0] if p["kind"] == "wheel")
    with pytest.raises(ValueError, match="нет цельного колеса компрессора"):
        F.case_parts(dict(c, core_bore_scale=0.5))
    assert F.case_parts(dict(c, core_bore_scale=1.0)) == F.case_parts(c)


def test_scale_skips_other_core_wheels(monkeypatch):
    """FIXTURE: радиальная турбина (bore = core), колесо компрессора под стяжку и цельное - масштаб только у цельного компрессора"""
    def parts(v):
        return ([dict(id="comp1", kind="wheel", role="comp", stage=1, geom=dict(bore="tie")),
                 dict(id="comp2", kind="wheel", role="comp", stage=2, geom=dict(bore="core")),
                 dict(id="turb1", kind="wheel", role="turb", stage=1, geom=dict(bore="core")),
                 dict(id="pt1", kind="axial", role="pt", stage=1, geom=dict(bore="core"))], [dict(id="pt1", what="FIXTURE")])
    monkeypatch.setattr(P, "variant_parts", parts)
    got = {p["id"]: p["geom"] for p in F.case_parts(dict(core_bore_scale=0.25))[0]}
    assert got == dict(comp1=dict(bore="tie"), comp2=dict(bore="core", core_bore_scale=0.25), turb1=dict(bore="core"),
                       pt1=dict(bore="core"))
    ps, pend = F.case_parts(dict(core_bore_scale=0.25, only_parts=["turb1", "comp2"]))
    assert [p["id"] for p in ps] == ["comp2", "turb1"] and pend == []
    with pytest.raises(ValueError, match="only_parts"):
        F.case_parts(dict(only_parts=["comp9"]))
    with pytest.raises(ValueError):
        F.case_parts(dict(core_bore_scale=0.1))                                      # FIXTURE: вне допустимого - отказ до сетки


# --------------------------------------------------------------------------- 3. геометрия: входы сетки (без объёмной сетки)
class _Stop(Exception):
    pass


def _mesh_inputs(spec, monkeypatch, pts):
    """входы объёмной сетки колеса: перехват geom3d._mesh_volume до генерации (геометрия OCC строится, сетки нет)"""
    got = {}

    def cap(gmsh, vol, pairs, pitch, size_cb, h_min, h_max, threads=1, opt_netgen=True, curv=0):
        got.update(pairs=list(pairs), pitch=pitch, h_min=h_min, h_max=h_max, threads=threads, curv=curv,
                   size=[size_cb(*p) for p in pts], n_ent=len(gmsh.model.getEntities()),
                   bb=gmsh.model.getBoundingBox(-1, -1),          # радиус ближайшей к оси вершины тела сектора - край отверстия
                   r_min=min(float(np.hypot(*gmsh.model.getValue(0, t, [])[:2]))   # (секущие листы заходят в отверстие на 0,5·r_отв)
                             for d, t in gmsh.model.getBoundary([(3, vol)], combined=False, oriented=False, recursive=True) if d == 0))
        raise _Stop
    monkeypatch.setattr(G, "_mesh_volume", cap)
    with pytest.raises(_Stop):
        G.wheel_sector(spec, level="base")
    return got


def test_wheel_mesh_inputs_default_and_scaled(monkeypatch):
    c = _case(CASES33, "r04_j3")
    p = next(x for x in F.case_parts(c)[0] if x["id"] == "comp2")
    rng = np.random.default_rng(7)                                                   # FIXTURE: точки проверки правила размеров
    rb0 = 0.0085425                                                                  # r_отв итога 3D v3.3 (r04_j3/comp2)
    pts = [(r * np.cos(t), r * np.sin(t), z) for r, t, z in zip(rng.uniform(0.0005, 0.06, 400), rng.uniform(-0.2, 0.2, 400),
                                                                  rng.uniform(0.0, 0.14, 400))]
    a = _mesh_inputs(p["geom"], monkeypatch, pts)
    b = _mesh_inputs(dict(p["geom"], core_bore_scale=1.0), monkeypatch, pts)
    assert a == b                                                                    # s = 1 - те же входы, что без поля
    s = _mesh_inputs(dict(p["geom"], core_bore_scale=0.5), monkeypatch, pts)
    assert s["h_min"] == a["h_min"] and s["h_max"] == a["h_max"] and s["pitch"] == a["pitch"]
    assert a["r_min"] == pytest.approx(rb0, rel=1e-4) and s["r_min"] == pytest.approx(0.5 * rb0, rel=1e-4)   # отверстие × s в геометрии
    q = _mesh_inputs(dict(p["geom"], core_bore_scale=0.25), monkeypatch, pts[:1])
    assert q["r_min"] == pytest.approx(0.25 * rb0, rel=1e-4)
    rr = np.hypot([q[0] for q in pts], [q[1] for q in pts])
    out = rr > rb0 * 1.001
    assert np.allclose(np.asarray(s["size"])[out], np.asarray(a["size"])[out], rtol=0, atol=0)   # вне отверстия s = 1 - то же правило
    inn = rr < rb0 * 0.999
    assert inn.sum() > 10 and np.all(np.asarray(s["size"])[inn] <= rr[inn] * a["pitch"] * G.A["core_bore_arc_k"] + 1e-15)


# --------------------------------------------------------------------------- 4. поле температур и исключение пика
def _quad_part():
    return dict(T_spec=dict(type="quad", T_in=100.0, T_out=400.0, r_out=0.1))       # FIXTURE


def test_temperature_default_and_ref():
    nodes = np.array([[0.0, 0.0, 0.0], [0.002, 0.0, 0.0], [0.01, 0.0, 0.0], [0.05, 0.0, 0.0], [0.1, 0.0, 0.0]])  # FIXTURE
    m0 = SimpleNamespace(nodes=nodes, meta=dict(r_bore=0.01))
    T0 = F.temperature_nodes(m0, _quad_part())
    x = np.clip((np.hypot(nodes[:, 0], nodes[:, 1]) - 0.01) / (0.1 - 0.01), 0, 1)
    assert np.array_equal(T0, 100.0 + 300.0 * x ** 2)                              # как до правки (r_in = r_bore)
    m1 = SimpleNamespace(nodes=nodes, meta=dict(r_bore=0.005, r_bore_ref=0.01, core_bore_scale=0.5))
    assert np.array_equal(F.temperature_nodes(m1, _quad_part()), T0)                # s < 1: поле - как при s = 1
    m2 = SimpleNamespace(nodes=nodes, meta=dict(r_bore=0.005))
    assert not np.array_equal(F.temperature_nodes(m2, _quad_part()), T0)


def test_run_part_exclusion_pinned(monkeypatch, tmp_path):
    """FIXTURE-сетка и заглушки ccx и post3d: исключение пика - 2·r_отв(s = 1) при s < 1, 2·r_отв без r_bore_ref; при s < 1 -
    ещё пик у своего отверстия (bore_scale.hub_own)"""
    import ccx3d as C
    import post3d as Q
    excl = []

    class M(SimpleNamespace):
        def write_inp(self, path):
            open(path, "w").close()
    for meta in (dict(r_bore=0.01, Z=8), dict(r_bore=0.005, r_bore_ref=0.01, core_bore_scale=0.5, Z=8)):
        excl.clear()
        mesh = M(nodes=np.zeros((3, 3)), meta=dict(meta), ecls=np.array([1]), node_ids=np.arange(3), sets={})
        monkeypatch.setattr(F, "build_mesh", lambda part, level, m=mesh: m)
        monkeypatch.setattr(F, "part_materials", lambda part: {G.CLASS_HUB: SimpleNamespace(describe=lambda: {}, creep=None)})
        monkeypatch.setattr(F, "temperature_nodes", lambda mesh, part: np.zeros(3))
        monkeypatch.setattr(F, "_mat_cards", lambda mats, mesh: "")
        monkeypatch.setattr(C, "static_deck", lambda *a, **k: "")
        monkeypatch.setattr(C, "run_ccx_retry", lambda *a, **k: dict(ok=True, cpu_s=0.0))
        monkeypatch.setattr(C, "read_frd_steps", lambda p: [dict(STRESS=(None, np.zeros((3, 6))), DISP=(None, np.zeros((3, 3))))] * 3)
        monkeypatch.setattr(Q, "align", lambda mesh, ids, S: S)

        def ev(mesh, mats, T, S, f, ex):
            excl.append(ex)
            return dict(rpm_frac=f, regions=dict(hub=dict(yield_ratio_avg=ex))), None
        monkeypatch.setattr(Q, "static_eval", ev)
        monkeypatch.setattr(Q, "robinson", lambda *a: None)
        monkeypatch.setattr(Q, "creep_eval", lambda *a: {})
        monkeypatch.setattr(Q, "lcf_eval", lambda *a: {})
        monkeypatch.setattr(Q, "verdict", lambda res: ("годен", [], []))
        part = dict(id="comp2", kind="wheel", role="comp", stage=2, rpm=1000.0, alloy="FIXTURE", geom=dict(bore="core"),
                    T_spec=_quad_part()["T_spec"])
        r = F.run_part(part, str(tmp_path / "w"), dict(F.DEFAULTS, freq_fracs=[]))
        assert r["status"] == "ok", r.get("error")
        assert "campbell" not in r and "ccx_freq" not in r                         # без частот
        if "r_bore_ref" in meta:
            assert excl == [0.02, 0.02, 0.02, 0.01] and r["bore_scale"]["excl_r"] == 0.02
            assert r["bore_scale"]["hub_own"]["yield_ratio_avg"] == 0.01 and r["bore_scale"]["scale"] == 0.5
        else:
            assert excl == [0.02, 0.02, 0.02] and "bore_scale" not in r


# --------------------------------------------------------------------------- 5. только статика
def test_cli_freq_fracs_none(monkeypatch, tmp_path):
    got = {}

    def rs(cases, shards, shard_list, out, opts, *a):
        got.update(opts)
        return []
    monkeypatch.setattr(F, "run_shards", rs)
    F.main(["run", "--cases", CASES33, "--shards", "8", "--shard", "0", "--out", str(tmp_path), "--freq-fracs", "none"])
    assert got["freq_fracs"] == [] and got["static_fracs"] == F.DEFAULTS["static_fracs"]
    F.main(["run", "--cases", CASES33, "--shards", "8", "--shard", "0", "--out", str(tmp_path), "--freq-fracs", "0,1"])
    assert got["freq_fracs"] == [0.0, 1.0]


def test_conv_job_static_only(monkeypatch, tmp_path):
    calls = []
    monkeypatch.setattr(F, "run_part", lambda part, wd, opts, **k: calls.append(k) or {})
    part = dict(id="comp2")
    for ff in ([], [0.0, 1.0]):
        F._part_job((1, part, str(tmp_path), dict(F.DEFAULTS, freq_fracs=ff, conv_level="fine"), "conv", 1))
    assert calls[0]["freq_fracs"] == [] and calls[1]["freq_fracs"] == [1.0]


def _tm():
    """FIXTURE: модель времени колеса (коэффициенты придуманные)"""
    c = dict(static=1e-6, eig=2e-7, pre=4e-7, mesh=1e-4, rss=1e-3, fine_k=2.4)
    return dict(p=1.6, pm=1.0, kinds=dict(wheel=c, axial=c))


def test_part_pred_static_only():
    tm = _tm()
    a = MJ.part_pred(tm, "wheel", 40000, 8, 3, 0, 1)
    b = MJ.part_pred(tm, "wheel", 40000, 8, 3, 4, 1)
    c = tm["kinds"]["wheel"]
    assert a["wall_min"] == pytest.approx((c["mesh"] * 40000 + c["static"] * 40000 ** 1.6) / 60.0)
    assert b["wall_min"] > a["wall_min"]
    f = MJ.part_pred(tm, "wheel", 40000, 8, 1, 0, 1, fine=True)
    assert f["wall_min"] == pytest.approx((c["mesh"] * 96000 + c["pre"] * 96000 ** 1.6) / 60.0)
    g = MJ.part_pred(tm, "wheel", 40000, 8, 1, 0, 1, fine=True, nodes_fine=101000)            # узлы fine переписи (FIXTURE)
    assert g["nodes"] == 101000 and g["wall_min"] == pytest.approx((c["mesh"] * 101000 + c["pre"] * 101000 ** 1.6) / 60.0)
    assert MJ.part_pred(tm, "wheel", 40000, 8, 3, 0, 1, nodes_fine=101000) == a                # base - поле не трогает


def test_shard_times_nodes_fine():
    """строка переписи с nodes_fine (FIXTURE): сетка сходимости считается по ним, основная - по nodes"""
    opts = dict(F.DEFAULTS, freq_fracs=[], conv_nd_max=None)
    cen = dict(parts=[dict(j=1, id="comp2", kind="wheel", nodes=40000, nd=8, nodes_fine=101000)])
    [st] = MJ.shard_times(cen, [dict(j=1, key="FIXTURE")], 1, _tm(), opts, 1, 1, 1)
    assert [(r["mode"], r["nodes"]) for r in st["rows"]] == [("main", 40000), ("conv", 101000)]
    cen["parts"][0].pop("nodes_fine")
    [st] = MJ.shard_times(cen, [dict(j=1, key="FIXTURE")], 1, _tm(), opts, 1, 1, 1)
    assert [(r["mode"], r["nodes"]) for r in st["rows"]] == [("main", 40000), ("conv", 96000)]


def test_estimate_retries():
    """повторы раннера - параметр сметы (FIXTURE-журнал): верхняя граница × (1 + повторов)"""
    lg = {r: dict(spot_usd_h=dict(median=0.75, max=1.0), lost_per_machine_h=[0.0, 0.1]) for r in MJ.REGIONS}
    rows = [dict(shard=0, wall_min=20.0), dict(shard=1, wall_min=25.0)]
    e3, e2 = MJ.estimate(rows, 90, lg), MJ.estimate(rows, 90, lg, retries=2)
    assert e3["retries"] == MJ.RETRIES == 3 and e2["retries"] == 2
    assert e2["usd_upper_bound"] == pytest.approx(2 * (100 / 60.0) * 1.0 * 3, abs=0.01)
    assert e3["usd_upper_bound"] == pytest.approx(2 * (100 / 60.0) * 1.0 * 4, abs=0.01)


def test_runner_upper():
    plan = dict(lines=["[задача] x", "[бюджет] x на c7a: израсходовано 1.00 + в работе 0.00 + пакет 0.00 + новая 2.49 (в т. ч. передача "
                       "0.20) = 3.49 из 2000.00 долл.", "[бюджет] y: ... + новая 2.61 (в т. ч. передача 0.20) = 9 из 2000"])   # FIXTURE
    up = LS.runner_upper(plan, 4, 2)
    assert up["usd"] == pytest.approx(4 * 3 * 2.61) and up["per_attempt_usd"] == 2.61 and up["attempts"] == 12
    assert LS.runner_upper(dict(lines=[]), 4, 2) is None


def test_plan_check_retries(monkeypatch, tmp_path):
    """повторы раннера в runner.py plan - из сметы (est["retries"]), без поля - RETRIES (3); subprocess подменён (FIXTURE)"""
    got = []

    def run(cmd, **k):
        got.append(cmd)
        return SimpleNamespace(returncode=0, stdout="[план] прогноз пакета 1.00 долл.\n", stderr="")      # FIXTURE
    monkeypatch.setattr(MJ.subprocess, "run", run)
    path = tmp_path / "jobs.json"
    path.write_text("{}", encoding="utf-8")
    for est, want in ((dict(spot_price_usd_h=dict(expected=0.75), retries=2), "2"), (dict(spot_price_usd_h=dict(expected=0.75)), "3")):
        pc = MJ.plan_check(str(path), est)
        cmd = got[-1]
        assert cmd[cmd.index("--retries") + 1] == want and f"--retries {want}" in pc["command"] and pc["exit_code"] == 0
    assert MJ.RETRIES == 3


def test_choose_splits_static_only():
    cen = dict(parts=[dict(j=1, id="comp2", kind="wheel", nodes=40000, nd=8)])     # FIXTURE
    cases = [dict(j=1, key="FIXTURE")]
    opts = dict(F.DEFAULTS, freq_fracs=[], conv_nd_max=None)
    K, Kc, T, st, tried = MJ.choose_splits(cen, cases, 1, _tm(), opts, 1)
    assert (K, Kc) == (1, 1) and {(x["K"], x["Kc"]) for x in tried} == {(1, 1)}
    assert [r["mode"] for r in st[0]["rows"]] == ["main", "conv"] and all(r["units"] == 1 for r in st[0]["rows"])


# --------------------------------------------------------------------------- 6. серия
def test_series_prepare_reproduces(tmp_path):
    out = LS.prepare(str(tmp_path / "fea3d_cases_l3_lame.json"))
    d = json.load(open(out, encoding="utf-8"))
    cs = d["cases"]
    assert len(cs) == len(LS.SERIES) * len(LS.SCALES) and len({c["j"] for c in cs}) == len(cs)
    for r, c in enumerate(cs):
        run, key = LS.SERIES[r % LS.SHARDS]
        assert c["lame_src"]["run"] == run and c["lame_src"]["key"] == key                   # часть r % 4 - одно колесо
        assert c["core_bore_scale"] == LS.SCALES[r // LS.SHARDS] and c["only_parts"] == [LS.PART]
        [p] = F.case_parts(c)[0]
        src = next(x for x in F.case_parts(_case(os.path.join(HERE, LS.SOURCES[run]["cases"]), key))[0] if x["id"] == LS.PART)
        if c["core_bore_scale"] == 1.0:
            assert p == src and LS.part_fp(p) == c["lame_src"]["part_fp"]
        else:
            assert p["geom"] == dict(src["geom"], core_bore_scale=c["core_bore_scale"])
        assert c["lame_src"]["lame"] == pytest.approx(c["lame_src"]["lame_calib"], abs=2e-5)    # формула та же, что у калибровки
        res = LS._load(os.path.join(HERE, LS.SOURCES[run]["results"]))                         # радиус осреднения - из итога источника
        v = next(x for x in res["variants"] if x["key"] == key)
        st = next(x for x in next(q for q in v["parts"] if q["id"] == LS.PART)["static"]["steps"] if x["rpm_frac"] == 1.0)
        assert c["lame_src"]["R_av_m"] == st["R_av_m"] > 0 and c["lame_src"]["n_avg_elems"] == st["regions"]["hub"]["n_avg_elems"]
    assert d["source"]["n_wheels"] == len(LS.SERIES) and d["source"]["n_variants"] == len(cs)
    if os.path.isfile(LS.CASES):
        assert open(out, "rb").read() == open(LS.CASES, "rb").read()                           # файл серии воспроизводится


def _need(path):
    if not os.path.isfile(path):
        pytest.skip(f"{os.path.relpath(path, HERE)} не собран (lame_series.py all)")
    return json.load(open(path, encoding="utf-8"))


def test_series_census_and_feasibility():
    nm = MJ.names(LS.CASES)
    cen, fz = _need(nm["census"]), _need(LS.FEAS)
    sha = MJ._sha(LS.CASES)
    assert cen["cases_sha256"] == fz["cases_sha256"] == sha and fz["all_meshable"] and cen["n_errors"] == 0
    cs = F.load_cases(LS.CASES)[1]
    assert [(p["j"], p["id"]) for p in cen["parts"]] == [(c["j"], LS.PART) for c in cs]
    for c, p in zip(cs, cen["parts"]):
        if c["core_bore_scale"] == 1.0:
            assert p["nodes"] == c["lame_src"]["n_nodes"]                               # строка переписи источника = итог 3D
            assert p["nodes_fine"] == c["lame_src"]["n_nodes_fine"] > p["nodes"]        # узлы fine - замер источника (conv.fine)
        else:
            assert p["nodes"] > c["lame_src"]["n_nodes"] and "оценка" in p["derived"]
            assert p["nodes_fine"] > c["lame_src"]["n_nodes_fine"]
    assert {(r["level"], r["scale"]) for r in fz["rows"]} >= {("base", s) for s in LS.SCALES} | {("fine", s) for s in LS.FINE_SCALES}
    for r in fz["rows"]:                                                            # отверстие строки = s·r_отв(s = 1)
        assert r["r_bore"] == pytest.approx(r["scale"] * r["r_bore_ref"], rel=1e-12) and r["core_bore_scale"] == r["scale"]
    src = {c["lame_src"]["key"]: c["lame_src"] for c in cs}
    for k, x in src.items():                                                        # узлы fine источника - из его итога 3D
        res = LS._load(os.path.join(HERE, LS.SOURCES[x["run"]]["results"]))
        v = next(v for v in res["variants"] if v["key"] == k)
        assert x["n_nodes_fine"] == v["conv"][LS.PART]["fine"]["n_nodes"]


def test_series_jobs():
    nm = MJ.names(LS.CASES)
    j = _need(nm["out"])
    e, inp = j["estimate"], j["input"]
    assert inp["cases_sha256"] == MJ._sha(LS.CASES) and inp["code_sha256"] == MJ.pins(LS.CASES)
    assert inp["census_sha256"] == MJ._sha(nm["census"]) and inp["calib"] == MJ._rel(LS.CALIB_FROM)
    assert inp["opts"]["freq_fracs"] == [] and inp["opts"]["conv_every"] == 1 and inp["opts"]["conv_nd_max"] is None
    assert len(j["jobs"]) == LS.SHARDS == e["machines"] <= LS.MACHINES_MAX and e["usd_upper_bound"] < LS.BUDGET_MAX_USD
    assert j["plan_check"]["exit_code"] == 0 and j["gates"]["plan"]["ok"] and j["gates"]["identity"]["ok"]
    slow = max(r["min"] for s in j["time_model"]["shards"] for r in s["rows"])     # один вызов ccx у детали: тайм-аут - не меньше
    assert inp["opts"]["timeout_s"] == j["time_model"]["ccx_timeout_s"] >= 60 * MJ.TIME_K * slow       # запаса TIME_K к прогнозу
    assert j["gates"]["identity"]["sha256"] == MJ._sha(LS.IDENT) and j["gates"]["feasibility"]["sha256"] == MJ._sha(LS.FEAS)
    for jb in j["jobs"]:
        assert "--freq-fracs none" in jb["command"] and "--conv-nd-max" not in jb["command"] and "--conv-every 1" in jb["command"]
    assert MJ._rel(nm["out"]) in j["launch"]["command"] and "lame_check.py check" in j["merge"]["commands"][-1]
    assert f"--calib {MJ._rel(LS.L1_CALIB)}" in j["merge"]["commands"][-1] and "не вход калибровки" in j["lame_check"]["not_calib_input"]
    assert j["lame_check"]["expect_sha256"] == MJ._sha(LS.EXPECT) and j["lame_check"]["rule"] == LS.LC.RULE
    ex = _need(LS.EXPECT)                                                           # правило закреплено вместе с кодом, который судит
    assert j["lame_check"]["lame_check_sha256"] == LS.LC.code_sha() == ex["lame_check_sha256"]
    assert j["lame_check"]["pinned"] == LS.LC.pinned_constants() == ex["pinned"] and j["lame_check"]["noise_expected"]["aggregate"] == ex["noise"]["aggregate"]
    assert j["lame_check"]["aggregate_rule"] == LS.LC.AGG_RULE and j["lame_check"]["decidable"] == {   # решаемость - до счёта (круг 7)
        "l3_v33:r04_j3/comp2": False, "l3_v33:r21_j428/comp2": False, "l3_v34_choke:r45_j93/comp2": True}
    assert f"--expect {MJ._rel(LS.EXPECT)} --strict" in j["merge"]["commands"][-1] == j["lame_check"]["command"]
    assert f"--retries {LS.RETRIES}" in j["launch"]["command"] and f"--retries {LS.RETRIES}" in j["plan_check"]["command"]
    up = j["estimate"]["usd_upper_bound_runner"]                                    # бюджет по-раннерному (цена попытки из plan)
    assert up == LS.runner_upper(j["plan_check"], len(j["jobs"]), LS.RETRIES) and up["usd"] < LS.BUDGET_MAX_USD
    assert j["estimate"]["retries"] == LS.RETRIES and j["gates"]["budget"]["ok"]


def test_series_jobs_rebuild():
    """файл задач пересобирается тем же кодом (без записи и plan): команды (только статика, без --conv-nd-max), тайм-аут ccx, opts,
    сторож, смета, правило проверки - как записано"""
    j = _need(MJ.names(LS.CASES)["out"])
    d = json.loads(json.dumps(LS.jobs_doc(), ensure_ascii=False))
    for k in ("jobs", "input", "time_model", "merge", "launch", "lame_check", "defaults", "_comment"):
        assert d[k] == j[k], k
    assert {k: v for k, v in j["estimate"].items() if k != "usd_upper_bound_runner"} == d["estimate"]
    assert {k: v for k, v in j["gates"].items() if k not in ("plan", "budget")} == {k: v for k, v in d["gates"].items() if k != "plan"}


def test_series_identity_record():
    d = _need(LS.IDENT)
    assert d["ok"] and d["new"]["mesh_code_sha"] == F.mesh_code_sha() and d["mesh_volume_calls"]["same"]
    assert not d["parts"]["geom_differs"] and not d["wheels"]["differ"] and all(x["same"] for x in d["series_s1"]["rows"].values())
    assert all(x["keys"] == ["T_spec"] and x["kind"] == "axial" and x["role"] == "turb" for x in d["parts"]["differ"])
    for _, path in LS.RECORDS:                                                      # записи переаттестованы этим кодом
        rec = json.load(open(path, encoding="utf-8"))
        assert rec["mesh_code_sha"] == F.mesh_code_sha() and os.path.basename(LS.IDENT) in rec["mesh_code_basis"]


# --------------------------------------------------------------------------- 7. ожидание и правило на числах колёс серии
def test_series_expect_reproduces(tmp_path):
    """lame_expect_l3_lame.json = lame_series.expect тем же кодом (в том числе розыгрыши шума перестроения сетки и sha256
    lame_check.py); калибровка L1 сменилась (sha) - сверка без полей калибровки (k_hub колеса, k_yr_measured и k_hub_changes
    сценариев, calibration_expected, soften_expected). Сценарии записаны до счёта: без шума при любом базовом сценарии «Ламе верна» -
    подтверждена, при «отверстие не влияет» - отвергнута (r45); Ричардсон с k = r^p/(1 − r^p) (r 0,65 / 0,73, p 1 / 2): при Ламе
    «отвергнута» - нигде (полоса Ричардсона), r04 и r21 при p 1 (и r21 при k 1,14 по шару) - «не решено» априори; «не влияет» у
    r21 (и у r04 с base_under) - в полосе, «не решено»; r45 решает при всех; r26 (не сошлось, вне калибровки) - «не решено» априори.
    С шумом σ 0,006 (оценка по парам v33/v34): ложное «отвергнута» при Ламе - редко; у k = K_MAX нерешаемые колёса (r04, r21) отказывают
    у края полосы Ричардсона - при подтверждении r45 это «не решено» (круг 7: ложное «отвергнута» 0,323 -> 0,037 по прежнему
    правилу на тех же розыгрышах); под верной Ламе r45 не отказывает (0 из 1000 во всех мирах Ламе); «не влияет» - отвергнута почти
    всегда, сильное - 0,965 (было 0,621: отказ r45 у края считался слабым)"""
    ex = _need(LS.EXPECT)
    d = json.loads(json.dumps(LS.expect(out=str(tmp_path / "expect.json")), ensure_ascii=False))
    if ex["calib_sha256"] != d["calib_sha256"]:
        for doc in (ex, d):
            for k in ("calib_sha256", "calibration_expected", "soften_expected"):
                doc.pop(k)
            for w in doc["wheels"]:
                w.pop("k_hub")
                for sc in w["scenarios"].values():
                    sc.pop("k_yr_measured", None)
                    sc.pop("k_hub_changes", None)
    assert d == ex
    LC = LS.LC
    assert ex["lame_check_sha256"] == LC.code_sha() and ex["pinned"] == LC.pinned_constants()
    core = [k for k in LC.LAME_TRUE if k not in LC.RICH]
    agg = ex["aggregate_expected"]
    assert all(agg[k] == "подтверждена" for k in core) and all(agg[k] == "отвергнута" for k in LC.NO_EFFECT)
    assert all(agg[k] in ("подтверждена", "не решено") for k in LC.RICH)                 # Ричардсон: при Ламе не «отвергнута»
    assert {k for k in LC.RICH if agg[k] == "подтверждена"} == {"rich_point_peak_p2", "rich_ball_peak_p2", "rich_own_peak_p2", "rich_point_nodes_p2"}
    assert ex["aggregate_wheels"] == [w["wheel"] for w in ex["wheels"] if w["calib_used"]]
    assert [w["wheel"] for w in ex["wheels"] if w["a_priori"]] == ["l3_v33:r04_j3/comp2", "l3_v33:r21_j428/comp2", "l3_v34_choke:r26_j53/comp2"]
    assert ex["a_priori_undecided"] == ["l3_v33:r04_j3/comp2", "l3_v33:r21_j428/comp2"]
    nr = {w["wheel"]: w["no_effect_not_rejected"] for w in ex["wheels"] if w["calib_used"]}
    assert nr == {"l3_v33:r04_j3/comp2": ["no_effect_base_under"], "l3_v33:r21_j428/comp2": ["no_effect", "no_effect_base_under"],
                  "l3_v34_choke:r45_j93/comp2": []}
    for w in ex["wheels"]:
        if w["calib_used"]:
            assert w["tol_wheel"]["margin_mesh_term0"] > 0 and w["false_reject_lame_true"] == [] and set(w["undecided_lame_true"]) <= set(LC.RICH)
            assert all(w["scenarios"][k]["verdict"] == "подтверждена" for k in core)
            assert all(w["scenarios"][k]["verdict"] == ("не решено" if k in nr[w["wheel"]] else "отвергнута") for k in LC.NO_EFFECT)
            assert all(w["scenarios"][k]["in_rich_band"] for k in nr[w["wheel"]])
            assert all(w["scenarios"][k]["verdict"] == "не решено" for k in LC.RICH if k.endswith("_p1")) is (w["wheel"] != "l3_v34_choke:r45_j93/comp2")
            for fam in LC.RICH_FAMS:
                assert w["richardson"][fam]["monotone"] and not w["richardson"][fam]["rejected_within_k_max"], (w["wheel"], fam)
            assert w["scenarios"]["fine_lame_point"]["dev_base"] == pytest.approx(w["conv_hub_s1"], rel=1e-5)    # зеркальный случай
            assert w["decidable"] is (w["wheel"] == "l3_v34_choke:r45_j93/comp2") and (w["a_priori"] is None) is w["decidable"]
            assert w["tol_wheel"]["mesh_term_cap"] == pytest.approx(abs(w["conv_hub_s1"]) + LC.MT_NOISE, rel=1e-5)
    nz = ex["noise"]
    ev = nz["evidence"]
    assert nz["sigma"] == LC.NOISE_SIGMA and abs(ev["sigma_base"] - LC.NOISE_SIGMA) < 1e-3 and ev["sigma_fine"] < ev["sigma_base"]
    assert [p["key"] for p in ev["pairs"]] == ["r14_j422", "r25_j1018", "r26_j53"] and all(x["identical"] for x in ev["same_mesh"])
    na = nz["aggregate"]
    for wd in ("base_lame_point", "fine_lame_point", "own_ball", "rich_own_peak_p2"):
        assert na[wd]["0.006"]["отвергнута"] <= 0.02, wd                               # ложное «отвергнута» при Ламе - редко
    rn = na["rich_own_nodes_p1"]["0.006"]                                               # k = K_MAX и шум: отказы r04/r21 у края при
    assert rn["подтверждена"] == 0.0 and rn["отвергнута"] == 0.037 and rn[LC.NEAR_KEY] == 0.015   # подтверждении r45 - не решено
    assert rn[LC.DOWN_KEY] == 0.286 and rn["отвергнута"] + rn[LC.DOWN_KEY] == pytest.approx(0.323)      # прежнее правило - 0,323
    assert na["fine_lame_point"]["0.006"]["подтверждена"] >= 0.7
    assert all(na[wd]["0.006"]["отвергнута"] >= 0.9 and na[wd]["0.006"]["подтверждена"] == 0.0 for wd in LC.NO_EFFECT)
    ne = na["no_effect"]["0.006"]
    assert ne["отвергнута"] - ne[LC.NEAR_KEY] == pytest.approx(0.965) and ne[LC.DOWN_KEY] == 0.0          # сильное (было 0,621)
    r45 = next(w for w in ex["wheels"] if w["decidable"])                               # решаемое: под верной Ламе при σ 0,006 не отказывает
    assert r45["wheel"] == "l3_v34_choke:r45_j93/comp2" and all(r45["noise"][wd]["0.006"]["отвергнута"] == 0.0
                                                                   for wd in LC.NOISE_WORLDS if wd not in LC.NO_EFFECT)
    assert r45["noise"]["no_effect"]["0.006"]["отвергнута"] == 0.965
    ce = ex["calibration_expected"]
    assert ce["no_effect_base_under"]["k_hub_l3raw_changed"] and not ce["no_effect_base_under"]["l3raw_conservative"]
    assert all(ce[k]["l3raw_conservative"] and not ce[k]["k_hub_l3raw_changed"] for k in core)


def _series_results(fn_yr, fn_conv):
    """FIXTURE: слитый итог серии по lame_src файла случаев - пик в точке источника, отверстие s·r_отв; yr и conv - функции"""
    doc = F.load_cases(LS.CASES)[1]
    out = []
    for c in doc:
        src, s = c["lame_src"], c["core_bore_scale"]
        at = dict(r=src["r_peak"], z=src["z_peak"], T_C=100.0)
        hub = dict(yield_ratio_avg=fn_yr(src, s), yield_at=at, at=at, n_avg_elems=src["n_avg_elems"], vm_peak_avg_MPa=700.0)
        mesh = dict(r_bore=s * src["r_bore"], r2=src["r2"], z_back=src["z_back"], double_sided=src["double_sided"],
                    pitch_rad=src["pitch_rad"], n_nodes=src["n_nodes"])
        if s != 1.0:
            mesh.update(r_bore_ref=src["r_bore"], core_bore_scale=s)
        part = dict(id=LS.PART, status="ok", mesh=mesh, static=dict(steps=[dict(rpm_frac=1.0, R_av_m=src["R_av_m"], regions=dict(hub=hub))]))
        out.append(dict(j=c["j"], key=c["key"], parts=[part], conv={LS.PART: dict(vm_hub_avg=fn_conv(src, s))}))
    return dict(variants=out, code_sha="FIXTURE")


def test_rule_on_series_wheels():
    """проверка правки круга 1: base следует Ламе в точке, conv(1) источника, conv(s < 1) = 0 - подтверждена (r26 вне сводного); то же
    с осреднением по шару (lame_avg) - подтверждена, dev_base - как в ожидании; без влияния отверстия - отвергнута. Правка круга 4 -
    зеркальный случай: сетка fine следует Ламе, base при s = 1 недоразрешает отверстие на conv(1) источника - физика подтверждена, у
    r21 (dev_base +0,026 > TOL) - «Ламе верна; base недооценивает отверстие», калибровка - множитель base: k_hub растёт (итоги - FIXTURE)"""
    cases_doc = LS._load(LS.CASES)
    cal = json.load(open(LS.L1_CALIB, encoding="utf-8"))
    L = lambda src, s: LS.LC.lame(s, src["r_bore"], src["r_peak"])                       # noqa: E731
    conv0 = lambda src, s: src["conv_hub"] if s == 1.0 else 0.0                           # noqa: E731
    d = LS.LC.check(_series_results(lambda src, s: src["yr"] / L(src, 1.0) * L(src, s), conv0), cases_doc, calib=cal)
    assert d["verdict"] == "подтверждена" and d["excluded"] == ["l3_v34_choke:r26_j53/comp2"]
    assert all(r["verdict"] == "подтверждена" and r["consistency"]["ok"] for r in d["wheels"] if not r["excluded"])
    kh = d["calibration"]["k_hub_check"]
    assert not kh["changed"] and len(kh["wheels"]) == 3 and kh["basis"] == "base" and kh["k_hub_l3raw_changed"] is False
    assert kh["l3raw_conservative"] and len(kh["l3raw_check"]["wheels"]) == 3                     # r26 - множитель неприменим
    La = lambda src, s: LS.LC.lame_avg(s, src["r_bore"], src["r_peak"], src["R_av_m"], LS.LC.EXCL_K * src["r_bore"])   # noqa: E731
    d = LS.LC.check(_series_results(lambda src, s: src["yr"] / La(src, 1.0) * La(src, s), conv0), cases_doc, calib=cal)
    ex_doc = _need(LS.EXPECT)
    ex = {w["wheel"]: w for w in ex_doc["wheels"]}
    assert d["verdict"] == "подтверждена"
    for r in d["wheels"]:
        assert r["dev_base"] == pytest.approx(ex[r["wheel"]]["ball"]["dev_if_lame"], rel=1e-4) and r["dev_base"] > 0.0
        assert r["dev_base"] < LS.LC.TOL or r["excluded"]                               # r26 (вне сводного): +2,7 %
    d = LS.LC.check(_series_results(lambda src, s: src["yr"], lambda src, s: src["conv_hub"]), cases_doc, calib=cal)
    assert d["verdict"] == "отвергнута" and d["calibration"]["k_hub_check"]["changed"]
    yf = lambda src, s: src["yr"] * (1.0 + src["conv_hub"]) / L(src, 1.0) * L(src, s)    # noqa: E731
    d = LS.LC.check(_series_results(lambda src, s: src["yr"] if s == 1.0 else yf(src, s), conv0), cases_doc, calib=cal)
    assert d["verdict"] == "подтверждена" and d["excluded"] == ["l3_v34_choke:r26_j53/comp2"]
    rows = {r["wheel"]: r for r in d["wheels"] if not r["excluded"]}
    for w, r in rows.items():
        assert r["verdict"] == "подтверждена" and abs(r["dev_fine"]) < 1e-6 and r["dev_base"] == pytest.approx(ex[w]["conv_hub_s1"], rel=1e-5)
        assert r["reading"] == (LS.LC.READ_UNDER if r["dev_base"] > LS.LC.TOL else LS.LC.READ_OK)
    assert rows["l3_v33:r21_j428/comp2"]["reading"] == LS.LC.READ_UNDER
    kh = d["calibration"]["k_hub_check"]
    assert kh["changed"] and kh["k_hub_measured_from"] == "l3_v33:r21_j428/comp2" and kh["k_hub_l3raw_changed"] is False
    assert "пересобрать калибровку" in d["calibration"]["action"] and "factor_measured base" in d["calibration"]["action"]
    if ex_doc["calib_sha256"] == LS.LC._sha(LS.L1_CALIB):
        assert kh["k_hub_measured"] == ex_doc["calibration_expected"]["fine_lame_point"]["k_hub_measured"]
    d = LS.LC.check(_series_results(lambda src, s: src["yr"] if s == 1.0 else yf(src, s), conv0), cases_doc, LS.LC._sha(LS.CASES),
                    calib=cal, expect_doc=ex_doc, strict=True)                          # правило - то, что записано до счёта
    assert d["pin"]["ok"] and d["verdict"] == "подтверждена"
    yb_under = lambda src, s: src["yr"] if s == 1.0 else src["yr"] * (1.0 + src["conv_hub"])   # noqa: E731  no_effect_base_under
    d = LS.LC.check(_series_results(yb_under, conv0), cases_doc, calib=cal)
    kh = d["calibration"]["k_hub_check"]
    assert d["verdict"] == "отвергнута" and kh["k_hub_l3raw_changed"] and not kh["l3raw_conservative"]
    assert "вариант c (в силе) не консервативен — пересобрать l3raw_solid" in d["calibration"]["action"]
    if ex_doc["calib_sha256"] == LS.LC._sha(LS.L1_CALIB):
        assert kh["l3raw_check"]["k_hub_l3raw_measured"] == ex_doc["calibration_expected"]["no_effect_base_under"]["k_hub_l3raw_measured"]


def test_aggregate_decidability_on_series_wheels():
    """круг 7 на числах колёс серии (итоги - FIXTURE): conv при всех s = conv(1) источника (mesh_term 0); r04 и r21 (нерешаемые до
    счёта) отказывают у края своей полосы Ричардсона, r45 (решаемое) подтверждает - сводный «не решено» (прежнее правило -
    «отвергнута» слабое); r45 отказывает у края, остальные подтверждают - «отвергнута» сильное (прежнее - слабое); r21 дальше
    MT_NOISE за полосой - «отвергнута» сильное. Решаемость - из ожидания до счёта (--strict: pin ok)"""
    cases_doc = LS._load(LS.CASES)
    ex_doc = _need(LS.EXPECT)
    tw = {w["wheel"]: w["tol_wheel"] for w in ex_doc["wheels"] if w["tol_wheel"]}
    L = lambda src, s: LS.LC.lame(s, src["r_bore"], src["r_peak"])                       # noqa: E731
    key = lambda src: f"{src['run']}:{src['key']}/{src['part']}"                          # noqa: E731

    def run(dev):
        yr = lambda src, s: src["yr"] if s == 1.0 else src["yr"] / L(src, 1.0) * L(src, s) * (1.0 + dev.get(key(src), 0.0))   # noqa: E731
        return LS.LC.check(_series_results(yr, lambda src, s: src["conv_hub"]), cases_doc, LS.LC._sha(LS.CASES),
                           expect_doc=ex_doc, strict=True)

    r04, r21, r45 = "l3_v33:r04_j3/comp2", "l3_v33:r21_j428/comp2", "l3_v34_choke:r45_j93/comp2"
    d = run({r04: tw[r04]["reject_beyond"][0] + 1e-3, r21: tw[r21]["reject_beyond"][0] + 1e-3})
    v = {r["wheel"]: r for r in d["wheels"]}
    assert d["pin"]["ok"] and v[r04]["verdict"] == v[r21]["verdict"] == "отвергнута" and v[r45]["verdict"] == "подтверждена"
    assert v[r04]["physics"]["reject_near_guard"] and v[r21]["physics"]["reject_near_guard"] and v[r45]["decidable_source"] == "lame_expect"
    rj = d["physics"]["rejection"]
    assert d["verdict"] == "не решено" and rj["undecided_near_only"] and rj["near_guard"] == [r04, r21] and rj["decidable"] == [r45]
    d = run({r45: tw[r45]["reject_beyond"][0] + 1e-3})
    rj = d["physics"]["rejection"]
    assert d["verdict"] == "отвергнута" and rj["decidable_rejected_by"] == [r45] and rj["strong"] and not rj["weak"]
    assert d["wheels"][2]["physics"]["reject_near_guard"] and "СЛАБО" not in d["physics"]["action"]
    d = run({r21: tw[r21]["reject_beyond"][0] + LS.LC.MT_NOISE + 1e-3})
    rj = d["physics"]["rejection"]
    assert d["verdict"] == "отвергнута" and rj["beyond_guard"] == [r21] and rj["strong"] and rj["decidable_confirmed"]
