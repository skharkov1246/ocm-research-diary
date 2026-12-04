"""Проверки узла воронки (уровень 0, часть 1): генератор, разбиение на части, правила допустимости, четыре модели.
Корпуса проверок - придуманные ведомости и модули (не данные установок). Запуск: python3 -m pytest -q test_models.py"""
import copy, json, os, sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import funnel_space as F       # noqa: E402
import make_model as MK        # noqa: E402
import parts_model as PM       # noqa: E402
import math                    # noqa: E402
import plugplay_model as PP    # noqa: E402
import service_model as SM     # noqa: E402


@pytest.fixture(autouse=True)
def _v21_off_for_v2_tests(request, monkeypatch):
    """v2.1 (каталог материалов, make_model.V21_MAT): эталоны тестов v2 записаны при выключенных правках - для них все ключи
    выключены; тесты test_v21_* включают правки сами (по одной - «было -> стало»)"""
    if not request.node.name.startswith("test_v21"):
        for k in MK.V21_MAT:
            monkeypatch.setitem(MK.V21_MAT, k, False)


# =========================================================================== генератор и части
def test_concept_repeatable_and_matrix_deterministic():
    a = F.concept(17, 300, "KV-3")
    fp = F.fingerprint(300)
    F._DM.clear()
    assert F.concept(17, 300, "KV-3") == a
    assert F.fingerprint(300) == fp
    assert F.fingerprint(300, seed=F.SEED + 1) != fp


def test_shards_partition_without_gaps_or_overlaps():
    n, S = 1001, 7
    parts = [F.shard_indices(n, k, S) for k in range(S)]
    flat = [i for p in parts for i in p]
    assert sorted(flat) == list(range(n)) and len(flat) == len(set(flat))
    for bad in ((n, S, S), (n, -1, S), (n, 0, 0), (0, 0, 1)):
        with pytest.raises(ValueError):
            F.shard_indices(*bad)


def test_record_independent_of_order():
    n = 64
    fwd = [F.evaluate(i, n, "KV-1") for i in range(8)]
    rev = [F.evaluate(i, n, "KV-1") for i in reversed(range(8))][::-1]
    assert json.dumps(fwd, sort_keys=True, default=float) == json.dumps(rev, sort_keys=True, default=float)


def test_all_archetypes_present_and_templates_respected():
    n = 128
    seen = set()
    for i in range(n):
        c = F.concept(i, n)
        seen.add(c["arch"])
        T = F.ARCH[c["arch"]]["allowed"]
        for ax, vals in T.items():
            if ax in ("mat_cw",) and c["rotor_join"] in ("заодно", "сварка"):
                continue                       # колесо заодно с турбиной - никелевый сплав
            if ax == "rotors" and c["cores"] > 1:
                continue
            if ax == "m_hot" and c["cool"] == "P":
                continue
            if ax in ("npt", "n_ax", "recup_integral"):
                continue
            assert c[ax] in vals, (c["arch"], ax, c[ax], vals)
        if c["cores"] > 1:
            assert c["rotors"] == 2
        if c["rotor_join"] in ("заодно", "сварка"):
            assert c["mat_cw"] == "Ni" and c["m_cw"] == c["m_tw"]
        if c["mat_tw"] == "SC":
            assert c["turb"] == "О" and c["rotor_join"] == "сборный"       # монокристалл - лопатки в замках, не цельное колесо
        if c["mat_tw"] == "Si3N4":
            assert c["turb"] == "Р"
    assert seen == set(F.ARCH_KEYS)


def test_continuous_ranges():
    """выборка v2: непрерывные оси внутри своих окон; у концепции без пустого окна T41/π - внутри окон T41 и π"""
    n = 96
    for i in range(n):
        c = F.concept(i, n)
        lo, hi = F.pi_range(c)
        assert lo - 1e-9 <= c["pi"] <= hi + 1e-9
        assert c["pi"] <= max(c["pi_max_U"], lo) + 1e-6
        tl = MK.t41_limit(c["turb"], c["cool"], c["mat_tw"], c["m_tw"])[0]
        assert min(F.T41_MIN, tl) - 1e-9 <= c["t41"] <= max(tl, F.T41_MIN) + 1e-6
        if "T41/π" not in c["dflags"]:
            assert c["pi_lo"] - 1e-6 <= c["pi"] <= c["pi_hi"] + 1e-6 and c["t41_lo"] - 1e-6 <= c["t41"] <= c["t41_hi"] + 1e-6
        if c["comp"] in F.SPLIT_RANGE:
            a, b = F.SPLIT_RANGE[c["comp"]]
            assert a - 1e-9 <= c["split"] <= b + 1e-9
        if c["turb"] == "О":
            assert 0 < c["lt"] <= F.PSI_MAX + 1e-9
        else:
            assert F.NU_RANGE[0] - 1e-6 <= c["lt"] <= F.NU_RANGE[1] + 1e-6 or "U/C0" in c["dflags"]
        assert 0.45 - 1e-9 <= c["phit"] <= 0.80 + 1e-9
        assert (0.85 - 1e-9 <= c["kUpt"] <= 1.0 + 1e-9 and 0.45 - 1e-9 <= c["phipt"] <= 0.8 + 1e-9) if c["rotors"] == 2 else c["kUpt"] == 0.0
        assert (0.75 - 1e-9 <= c["eps_rec"] <= 0.92 + 1e-9) if c["recup"] == "печатный" else c["eps_rec"] == 0.0
        assert 1.7 - 1e-9 <= c["kD_case"] <= 2.1 + 1e-9


def test_run_shard_file(tmp_path):
    path, doc = F.run_shard("KV-1", 20, 1, 3, str(tmp_path))
    d = json.load(open(path, encoding="utf-8"))
    assert d["indices"] == list(range(1, 20, 3)) == [r["idx"] for r in d["records"]]
    assert d["fingerprint"] == F.fingerprint(20) and d["date"] == "2026-11-14"
    for k in ("method", "software", "inputs", "target"):
        assert d[k]


# =========================================================================== быстрый цикл: сверка двумя способами
def test_core_matches_gtu_cycle():
    for r in F.cross_check():
        assert abs(r["d_eta_pp"]) <= 0.2, r
        assert abs(r["w_core"] - r["w_cycle"]) <= 2.0, r
        assert abs(r["EGT_core"] - r["EGT_cycle"]) <= 2.0, r


# =========================================================================== правила допустимости
@pytest.fixture(scope="module")
def feasible_case():
    n = 64
    for i in range(n):
        r = F.evaluate(i, n, "KV-1")
        if r["feasible"]:
            c = F.concept(i, n, "KV-1"); t = F.target("KV-1")
            p1 = F.quick_perf(c, t); g1 = F.derive(c, t, p1)
            p = F.quick_perf(c, t, g1["d_eta"]); g = F.derive(c, t, p)
            assert all(x["ok"] for x in F.check(c, t, p, g))
            return c, t, p, g
    pytest.skip("в отладочной выборке нет допустимой концепции KV-1")


def _codes(rules):
    return {r["code"].rstrip("0123456789") if not r["code"].startswith("size:") else "size" for r in rules if not r["ok"]}


def test_rule_tip_speed_by_material(feasible_case):
    c, t, p, g = copy.deepcopy(feasible_case)
    lim = MK.u_limit_comp(g["stages"][0]["mat"], c["m_cw"])[0]
    g["stages"][0]["U"] = lim * 1.05
    assert "U_comp" in _codes(F.check(c, t, p, g))


def test_rule_t41_by_cooling_class(feasible_case):
    c, t, p, g = copy.deepcopy(feasible_case)
    c["t41"] = MK.t41_limit(c["turb"], c["cool"], c["mat_tw"], c["m_tw"])[0] + 10.0
    assert "T41_class" in _codes(F.check(c, t, p, g))


def test_rule_soft_tolerance(feasible_case):
    c, t, p, g = copy.deepcopy(feasible_case)
    p["G"] = t["G0"] * 1.21
    p["EGT"] = t["EGT0"] + 101.0
    codes = _codes(F.check(c, t, p, g))
    assert {"soft_G", "soft_EGT"} <= codes


def test_rule_part_size_printer_and_casting(feasible_case):
    c, t, p, g = copy.deepcopy(feasible_case)
    g["parts_mk"] = g["parts_mk"] + [dict(name="ротор целиком", kind="rotor_mono", method="печать", material="IN718",
                                          D=2.5, L=1.0, mass_kg=100.0, rotating=True),
                                     dict(name="колесо турбины", kind="turb_radial", method="литьё", material="K418",
                                          D=0.75, L=0.2, mass_kg=50.0, rotating=True)]
    bad = [r for r in F.check(c, t, p, g) if not r["ok"]]
    assert {r["code"] for r in bad} >= {"size:ротор целиком", "size:колесо турбины"}
    assert F.violation(bad) > 0 and F.violation([]) == 0.0


def test_fixed_speed_shaft_flow_coefficient(feasible_case):
    c, t, p, g = copy.deepcopy(feasible_case)
    k = next(k for k, s in enumerate(g["stages"]) if "phi" in s)
    g["stages"][k]["phi"] = 0.30
    assert "phi" in _codes(F.check(c, t, p, g))


# =========================================================================== parts_model
def _bom(**kw):
    b = copy.deepcopy(PM.REF_BOM)
    b.update(kw)
    return b


def test_parts_reference_scores_five():
    assert abs(PM.count(PM.REF_BOM)["score"] - 5.0) < 1e-9


def test_parts_score_strictly_decreasing_in_neff():
    xs = [PM.score_from_neff(n) for n in range(0, 2000, 7)]
    assert all(a > b for a, b in zip(xs, xs[1:]))
    assert 0.0 < xs[-1] < xs[0] <= 10.0


def test_parts_more_stages_worse():
    one = PM.count(_bom(comp=["Ц"]))
    two = PM.count(_bom(comp=["Ц", "Ц"]))
    assert two["parts"] > one["parts"] and two["score"] < one["score"]


def test_parts_bladed_disc_worse_than_blisk():
    bl = PM.count(_bom(turb=dict(type="О", stages=[dict(blisk=True, zt=55, zn=40, ngv_ring=True)] * 2)))
    bd = PM.count(_bom(turb=dict(type="О", stages=[dict(blisk=False, zt=55, zn=40, ngv_ring=True)] * 2)))
    assert bd["parts"] - bl["parts"] == 2 * 55 and bd["moving"] > bl["moving"] and bd["score"] < bl["score"]


def test_parts_bolts_vs_clamps_and_monolith():
    bolts = PM.count(_bom(conn="болты", case=dict(method="литьё", D=1.0)))
    clamps = PM.count(_bom(conn="быстроразъём", case=dict(method="литьё", D=1.0)))
    assert bolts["fasteners"] > clamps["fasteners"] and bolts["score"] < clamps["score"]
    mono = PM.count(_bom(rotor_join="заодно", turb=dict(type="Р", stages=[dict(blisk=True, zt=13, zn=18, ngv_ring=True)])))
    built = PM.count(_bom(rotor_join="сборный", turb=dict(type="Р", stages=[dict(blisk=True, zt=13, zn=18, ngv_ring=True)])))
    assert mono["by_unit"]["ротор"]["parts"] < built["by_unit"]["ротор"]["parts"] and mono["score"] > built["score"]


def test_parts_cooling_cores_and_bearings():
    u = PM.count(_bom())
    k = PM.count(_bom(ngv_cooled=True, rotor_cooled=True))
    assert k["cooled"] > u["cooled"] and k["score"] < u["score"]
    c1 = PM.count(_bom(rotors=2, pt=dict(stages=[dict(blisk=True, zt=40, zn=30, ngv_ring=True)]), cores=1))
    c4 = PM.count(_bom(rotors=2, pt=dict(stages=[dict(blisk=True, zt=40, zn=30, ngv_ring=True)]), cores=4))
    assert c4["parts"] > c1["parts"] and c4["unique"] < c4["parts"]
    mag = PM.count(_bom(bear="магнит"))
    assert "маслосистема" not in mag["by_unit"] and "маслосистема" in u["by_unit"]


def test_parts_hot_integral_fewer():
    a = PM.count(_bom(hot_integral=False, comb=dict(kind="кольцевая", method="печать", n_inj=14)))
    b = PM.count(_bom(hot_integral=True, comb=dict(kind="кольцевая", method="печать", n_inj=14)))
    assert b["parts"] < a["parts"] and b["score"] > a["score"]


# =========================================================================== service_model
def _mods(mass=20.0, bolts=0, align=False, tools=(), keyed=True, pipes=0):
    j = [dict(type="болты", n_bolts=bolts)] if bolts else [dict(type="хомут")]
    return dict(modules=[dict(name="горячая часть", mass_kg=mass, joints=j, pipes=pipes, pipes_keyed=keyed, cables=8, cables_keyed=keyed,
                              align=align, tools=list(tools), frequent=True, access=[])], amb=False, single_connector=keyed)


def test_service_bounds_and_mass_monotone():
    s = [SM.score(_mods(mass=m))["score"] for m in (10, 25, 100, 500, 1500, 2000, 5000)]
    assert all(a >= b for a, b in zip(s, s[1:])) and s[0] > s[-1]
    assert SM.score(_mods(mass=25))["s_mass"] == 1.0 and SM.score(_mods(mass=2000))["s_mass"] == 0.0
    for v in s:
        assert 0.0 <= v <= 10.0


def test_service_steps_tools_errors():
    base = SM.score(_mods())["score"]
    assert SM.score(_mods(bolts=40))["score"] < base
    assert SM.score(_mods(align=True))["score"] < base
    assert SM.score(_mods(tools=("гидравлический натяжитель",)))["score"] < base
    assert SM.score(_mods(keyed=False, pipes=3))["score"] < SM.score(_mods(keyed=True, pipes=3))["score"]


def test_service_access_adds_steps():
    a = dict(modules=[dict(name="камера", mass_kg=20, joints=[dict(type="хомут")], frequent=True, access=[]),
                      dict(name="горячая часть", mass_kg=20, joints=[dict(type="болты", n_bolts=30)], frequent=False, access=[])])
    b = copy.deepcopy(a); b["modules"][0]["access"] = ["горячая часть"]
    assert SM.score(b)["steps"] > SM.score(a)["steps"] and SM.score(b)["score"] < SM.score(a)["score"]


# =========================================================================== plugplay_model
def _pp(**kw):
    p = dict(n_out=14950.0, n_pkg=14950.0, G=21.4, G0=21.4, EGT=510.0, EGT0=510.0, D_env=1.8, pkg_W=2.6, pkg_H=3.2, rotors=1, rotors0=1,
             cores=1, inlet="одно", bear="масло", recup=False, recup_integral=False, comb="кольцевая", pi=12.0, pi0=12.2, eta=31.5,
             eta0=31.5, module_kg_max=800.0, engine_kg0=None)
    p.update(kw)
    return p


def test_plugplay_soft_tolerance_blocks():
    assert PP.score(_pp(G=21.4 * 1.25))["blocked"] and PP.score(_pp(G=21.4 * 1.25))["score"] == 0.0
    assert PP.score(_pp(EGT=630.0))["blocked"]
    assert PP.score(_pp(n_out=14000.0))["blocked"] == ["вал и муфта"]
    assert PP.score(_pp(D_env=3.0))["blocked"] == ["опоры и рама"]


def test_plugplay_monotone_inside_tolerance():
    s = [PP.score(_pp(G=21.4 * k))["score"] for k in (1.0, 1.05, 1.10, 1.15, 1.20)]
    assert all(a > b for a, b in zip(s, s[1:]))
    e = [PP.score(_pp(EGT=510.0 + d))["score"] for d in (0, 25, 50, 100)]
    assert all(a > b for a, b in zip(e, e[1:]))


def test_plugplay_interfaces():
    base = PP.score(_pp())
    assert base["items"]["САУ"]["state"] == "переходник" and "пуск" in base["no_data"]
    mag = PP.score(_pp(bear="магнит"))
    assert mag["items"]["САУ"]["state"] == "переделка" and mag["items"]["масло"]["state"] == "сохраняется"
    two = PP.score(_pp(rotors=2))
    assert two["items"]["пуск"]["state"] == "переделка" and two["score"] < base["score"]
    clu = PP.score(_pp(cores=4, rotors=2))
    assert clu["score"] < two["score"]
    assert PP.score(_pp(pi=12.2 * 1.3))["items"]["топливо"]["state"] == "переделка"
    assert abs(sum(PP.WEIGHTS.values()) - 1.0) < 1e-12


# =========================================================================== make_model
def _part(**kw):
    p = dict(name="колесо", kind="turb_radial", method="печать", material="IN718", D=0.3, L=0.1, mass_kg=20.0, rotating=True)
    p.update(kw)
    return p


def test_make_printer_fit_smallest_and_none():
    a = MK.assess_part(_part(D=0.3, L=0.1))
    assert a["fit"] and a["route"] == "EOS M 400"
    b = MK.assess_part(_part(D=1.2, L=0.4))
    assert b["fit"] and b["route"] in ("BLT-S1500", "Farsoon FS1521M-U", "Eplus3D EP-M2050")
    c = MK.assess_part(_part(D=2.5, L=0.4))
    assert not c["fit"] and c["pieces"] >= 2
    s_fit = MK.score(dict(parts=[_part(D=0.3)], techs=["традиция"]))["score"]
    s_no = MK.score(dict(parts=[_part(D=2.5)], techs=["традиция"]))["score"]
    assert s_no < s_fit


def test_make_casting_limits_and_quality():
    assert MK.assess_part(_part(method="литьё", material="K418", D=0.65))["fit"]
    assert not MK.assess_part(_part(method="литьё", material="K418", D=0.75))["fit"]
    assert MK.assess_part(_part(method="литьё", material="K418", D=0.65))["proc_q"] < MK.assess_part(_part(method="литьё", material="K418", D=0.45))["proc_q"]
    good = MK.score(dict(parts=[_part(material="IN718")], techs=["традиция"]))["score"]
    poor = MK.score(dict(parts=[_part(material="CM247LC")], techs=["традиция"]))["score"]
    assert poor < good


def test_make_trl_penalty():
    s9 = MK.score(dict(parts=[_part()], techs=["традиция"]))["score"]
    s3 = MK.score(dict(parts=[_part()], techs=["традиция", "rdc"]))
    assert s3["trl_min"] == 3 and s3["score"] < s9


def test_make_limits_match_track():
    assert MK.u_limit_comp("Ti64", "поковка")[0] == 620.0
    assert MK.u_limit_comp("Al", "поковка")[0] == 520.0
    assert MK.u_limit_comp("Ni", "литьё")[0] == 480.0
    assert MK.t41_limit("Р", "U", "K418", "литьё")[0] == 950.0
    assert MK.t41_limit("О", "N", "SC", "литьё")[0] == 1050.0
    assert MK.t41_limit("О", "K", "SC", "литьё")[0] == 1200.0
    assert MK.t41_limit("О", "U", "SC", "литьё")[0] == 1000.0
    assert MK.u_limit_turb("Р", "K418", 950.0)[0] == pytest.approx(465.0)
    for p in MK.PRINTERS:
        assert p["src"].startswith("https://") and p["status"]


def test_cartridge_pays_for_mounting_joints():
    """картридж выходит из корпуса целиком: 2 стыка крепления Ø0,5·D (как модуль замены в funnel_space.model_inputs) - крепёж в счёте
    деталей; разъём и оболочка их не получают"""
    import copy
    b = copy.deepcopy(PM.REF_BOM)
    r0 = PM.count(b)
    b["case_arch"] = "картридж"
    r1 = PM.count(b)
    per = math.ceil(math.pi * 0.5 * b["case"]["D"] / PM.BOLT_PITCH)
    assert r1["parts"] == r0["parts"] and r1["fasteners"] == r0["fasteners"] + 2 * per and r1["score"] < r0["score"]
    b["conn"] = "быстроразъём"; b["case"] = dict(b["case"], D=1.0)
    r2 = PM.count(b); b["case_arch"] = "разъём"; r3 = PM.count(b)
    assert r2["fasteners"] == r3["fasteners"] + 4


def test_trap_one_piece_rotor_hot_halves():
    """ротор одной деталью: между колесом компрессора и колесом турбины стоит стенка с отверстием меньше обоих колёс - у цельной
    горячей части она из половин и у одноступенчатой радиальной турбины (освобождение «как корпус турбокомпрессора» отклонено:
    там колесо компрессора снимается); осевой разъём половин - крепёж; у сборного ротора одна радиальная ступень половин не требует"""
    import copy
    base = dict(cores=1, rotors=1, comp=["Ц", "Ц"], rotor_join="заодно", bear="масло", conn="болты", inlet="одно",
                case=dict(method="печать", D=1.2, pieces=1), case_arch="оболочка", comb=dict(kind="кольцевая", method="печать", n_inj=12),
                hot_integral=True, ngv_cooled=False, rotor_cooled=False, recup=dict(present=False), new_starters=0, hot=dict(D=0.8, L=0.48))
    rad = dict(copy.deepcopy(base), turb=dict(type="Р", stages=[dict(blisk=True, zt=0, zn=20, ngv_ring=True)]))
    ax = dict(copy.deepcopy(base), turb=dict(type="О", stages=[dict(blisk=True, zt=60, zn=40, ngv_ring=True)] * 2))
    hf = 2 * math.ceil(0.48 / PM.BOLT_PITCH)
    tr = PM.trap_rule(rad, 1)
    assert tr["add_hot"] == 1 and tr["one_piece"]
    assert PM.count(rad)["by_unit"]["горячая часть"]["fasteners"] == hf
    t = PM.trap_rule(ax, 1)
    assert t["add_hot"] == 3 and t["one_piece"]
    r = PM.count(ax)
    assert r["by_unit"]["горячая часть"]["fasteners"] == hf
    nohot = copy.deepcopy(ax); nohot.pop("hot")
    assert PM.count(nohot)["by_unit"]["горячая часть"]["fasteners"] == 0      # ведомость без размеров горячей части (прежний вид)
    built = dict(copy.deepcopy(rad), rotor_join="сборный")
    assert PM.trap_rule(built, 1)["add_hot"] == 0 and PM.count(built)["by_unit"]["горячая часть"]["fasteners"] == 0


def test_split_case_longitudinal_flanges_not_doubled_rings():
    """горизонтальный разъём (D > SPLIT_D): половины не удваивают стыки по окружности, разъём - 2 продольных фланца по длине корпуса;
    у REF_BOM (D 1,84 м, L 0,649 м) крепёж 688 + 14 = 702 (прежде 978 - стыки по окружности считались дважды)"""
    import copy
    ref = PM.count(PM.REF_BOM)
    per = math.ceil(math.pi * PM.REF_BOM["case"]["D"] / PM.BOLT_PITCH)
    nl = 2 * math.ceil(PM.REF_BOM["case"]["L"] / PM.BOLT_PITCH)
    assert PM.REF_L_CASE == pytest.approx(0.649, abs=1e-3)
    nol = copy.deepcopy(PM.REF_BOM); nol["case"].pop("L")
    assert ref["fasteners"] == PM.count(nol)["fasteners"] + nl
    small = copy.deepcopy(PM.REF_BOM); small["case"] = dict(small["case"], D=0.95)       # без разъёма: столько же стыков по окружности
    per_s = math.ceil(math.pi * 0.95 / PM.BOLT_PITCH)
    fl = lambda r: r["by_unit"]["крепёж фланцев"]["fasteners"]
    assert fl(ref) - nl == (fl(PM.count(small)) // per_s) * per
    assert PM.count(small)["parts"] == ref["parts"] - 5       # частей корпуса по длине 5: вход, камера двустороннего входа, 2 корпуса с
    #                                                          диффузором, обратный канал - у разъёма они же половинами (x2)


def test_hip_vessel_checked_for_printed_hot_part():
    """камера ГИП проверяется у любой печатной детали с ГИП (цельная горячая часть Haynes 282), не только у холодной оболочки"""
    base = dict(name="горячая часть целиком", kind="static_hot", method="печать", material="Haynes282", mass_kg=200.0, rotating=False)
    a = MK.assess_part(dict(base, D=0.7, L=0.5))
    b = MK.assess_part(dict(base, D=1.0, L=0.6))
    assert a["hip"] and a["hip_vessel"] == 0.88 and a["proc_q"] == MK.MAT["Haynes282"]["print"]
    assert b["hip"] and b["hip_vessel"] == 1.6 and b["proc_q"] <= 0.6
    assert b["weeks"] - a["weeks"] >= MK.WEEKS["hip_unique"] - 1e-9
    assert MK.hip_route(2.1)["vessel"] is None and MK.hip_route(2.1)["proc_q"] == 0.2
    ti = MK.assess_part(dict(base, material="Ti64", D=1.0, L=0.6))                    # без ГИП - камера не нужна
    assert not ti["hip"] and "hip_vessel" not in ti


# =========================================================================== v2.1 (04.12.2026): каталог материалов - правило за правилом
# Каждое правило - своим ключом make_model.V21_MAT: «было» - ключ выключен (числа v2), «стало» - включён. Числа правил - из
# routes/gtu/materials/materials_catalog.json (статусы там же); здесь проверяется, что модель берёт их, а не прежние.
def _v21(monkeypatch, on=False, **only):
    for k in MK.V21_MAT:
        monkeypatch.setitem(MK.V21_MAT, k, only.get(k, on))


def test_v21_u_comp_by_method(monkeypatch):
    """U колеса компрессора: Ti64 поковка 620 -> 560 (выдержка US8696316), литьё и печать 558 -> 504 (оценка 0,9 × 560), литой Al
    468 -> 420 (оценка); кованый Al 520 и печатный 468 - без изменений; Ti6242 560 (н/п), PH 436 (оценка) - при любом ключе"""
    meths = ("поковка", "литьё", "печать")
    _v21(monkeypatch)
    assert [MK.u_limit_comp(m, x)[0] for m in ("Ti64", "Al") for x in meths] == [620.0, 558.0, 558.0, 520.0, 468.0, 468.0]
    _v21(monkeypatch, u_comp=True)
    assert [MK.u_limit_comp(m, x)[0] for m in ("Ti64", "Al") for x in meths] == [560.0, 504.0, 504.0, 520.0, 420.0, 468.0]
    assert MK.u_limit_comp("Ti6242", "поковка")[0] == 560.0 and MK.u_limit_comp("PH", "поковка")[0] == 436.0
    assert "по выдержке поиска" in MK.u_limit_comp("Ti64", "поковка")[1] and "оценка" in MK.u_limit_comp("Al", "литьё")[1]


def test_v21_u_ti_by_t2(monkeypatch):
    """Ti64: U(T2) = 560·√(σ0,2(T2)/σ0,2(250 °C)) - 535 м/с при 300 °C, 518 при 400 (оценка каталога); до 250 °C - 560; литое колесо -
    та же доля (0,9); выключено - предел от температуры не зависит"""
    _v21(monkeypatch, u_comp=True)
    assert MK.u_limit_comp_T("Ti64", "поковка", 400.0)[0] == 560.0
    _v21(monkeypatch, u_comp=True, u_ti_t2=True)
    assert MK.u_limit_comp_T("Ti64", "поковка", 200.0)[0] == 560.0
    assert MK.u_limit_comp_T("Ti64", "поковка", 300.0)[0] == pytest.approx(535.0)
    assert MK.u_limit_comp_T("Ti64", "поковка", 400.0)[0] == pytest.approx(518.0)
    assert MK.u_limit_comp_T("Ti64", "литьё", 300.0)[0] == pytest.approx(535.0 * 0.9)
    assert MK.u_limit_comp_T("Al", "поковка", 300.0)[0] == 520.0


def test_v21_comp_wheel_metal_by_alloy(monkeypatch):
    """металл колеса компрессора: Ti64 - T2 290 °C проходит; 350 °C - флаг creep_check (мягкий); 410 °C - запрет (жёсткий); Ti6242 при
    410 °C допустим; лопатки осевой ступени Ti64 - 350 °C; литой Al - 150 °C; PH - 315 °C; выключено - правил нет"""
    _v21(monkeypatch)
    assert MK.comp_mat_rules("Ti64", "поковка", 410.0, "Ц") == []
    _v21(monkeypatch, t_cw=True)

    def hard(*a):
        return [r for r in MK.comp_mat_rules(*a) if r[1]]

    def soft(*a):
        return [r for r in MK.comp_mat_rules(*a) if not r[1]]
    assert all(r[2] for r in MK.comp_mat_rules("Ti64", "поковка", 290.0, "Ц"))
    assert all(r[2] for r in hard("Ti64", "поковка", 350.0, "Ц")) and not soft("Ti64", "поковка", 350.0, "Ц")[0][2]
    assert soft("Ti64", "поковка", 350.0, "Ц")[0][0] == "creep_cw"
    assert not hard("Ti64", "поковка", 410.0, "Ц")[0][2]
    assert all(r[2] for r in hard("Ti6242", "поковка", 410.0, "Ц")) and not hard("Ti6242", "поковка", 460.0, "Ц")[0][2]
    assert not hard("Ti64", "поковка", 360.0, "О")[0][2] and hard("Ti64", "поковка", 340.0, "О")[0][2]
    assert not hard("Al", "литьё", 160.0, "Ц")[0][2] and MK.comp_mat_rules("Al", "поковка", 160.0, "Ц") == []
    assert not hard("PH", "поковка", 320.0, "Ц")[0][2]


def test_v21_t41_radial_25kh(monkeypatch):
    """неохлаждаемое радиальное колесо K418: T41 950 -> 900 °C на 25 000 ч (оценка каталога); 950 - только при fea_inlet_ok
    (CalculiX: σ на входе <= 60-110 МПа); CM247LC +25 (dT_cap) - 925"""
    _v21(monkeypatch)
    assert MK.t41_limit("Р", "U", "K418", "литьё")[0] == 950.0
    _v21(monkeypatch, t41_radial=True)
    assert MK.t41_limit("Р", "U", "K418", "литьё")[0] == 900.0
    assert MK.t41_limit("Р", "U", "K418", "литьё", fea_inlet_ok=True)[0] == 950.0
    assert MK.t41_limit("Р", "U", "CM247LC", "литьё")[0] == 925.0
    assert MK.t41_limit("О", "U", "K418", "литьё")[0] == 950.0          # осевая не-MAR-M247 - без правки (поправка -30 K не проверена)


def test_v21_axial_marm247_blade(monkeypatch):
    """неохлаждаемая вставная осевая лопатка MAR-M247: 975 -> 945 °C (оценка, 150 МПа в корне, 50 000 ч)"""
    _v21(monkeypatch)
    assert MK.t41_limit("О", "U", "CM247LC", "литьё")[0] == 975.0
    _v21(monkeypatch, ax_blade=True)
    assert MK.t41_limit("О", "U", "CM247LC", "литьё")[0] == 945.0


def test_v21_ngv_class_u_by_alloy(monkeypatch):
    """класс U «1000 °C» опровергнут: неохлаждаемый СА - не выше металла сплава T_ngv (K438 850, K418 870, FSX-414 816, ...); ни один
    сплав MAT_NGV_V21 не даёт T41 выше своего предела; без сплава (mat_hot=None) и с выключенным ключом - прежние 1000"""
    _v21(monkeypatch)
    assert MK.t41_limit("О", "U", "SC", "литьё", "K438")[0] == 1000.0
    _v21(monkeypatch, ngv_alloy=True)
    assert MK.t41_limit("О", "U", "SC", "литьё")[0] == 1000.0
    for m in MK.MAT_NGV_V21["литьё"]:
        tl = MK.t41_limit("О", "U", "SC", "литьё", m)[0]
        assert tl == MK.t_role(m, "ngv")["T"] and tl < 1000.0, m
    assert MK.t41_limit("О", "U", "SC", "литьё", "K438")[0] == 850.0
    assert MK.t41_limit("О", "U", "SC", "литьё", "K418")[0] == 870.0
    assert MK.t41_limit("О", "K", "SC", "литьё", "K438")[0] == 1200.0      # охлаждаемый СА - класс, не сплав
    assert MK.ngv_limit("HastX")[0] == 850.0 and "pattern factor" in MK.ngv_limit("K438")[1]


def test_v21_ngv_common_basis(monkeypatch):
    """ревью 04.12.2026 (ngv_basis): предел металла неохлаждаемого СА - один базис для всех сплавов гена nmat (LMP C = 20, 25 000 ч,
    разрушение 135 МПа). Было (T_role v2.1, разные ресурс / напряжение / запас): K438 850, K418 870, IN939 860, FSX-414 816, X-40 841,
    MAR-M509 777, K417G 880, ЖС6У 880; стало (оценка): 864,4 / 857,5 / 836,9 / 749,8 / 756,5 / 809,8 / 871,3 / 896,8. Все сплавы гена
    nmat - в NGV_RUPTURE; экстраполяция и аналоги помечены"""
    want = dict(K438=864.4, K418=857.5, IN939=836.9, FSX414=749.8, X40=756.5, MARM509=809.8, K417G=871.3, ZhS6U=896.8)
    assert set(MK.NGV_RUPTURE) == set(MK.MAT_NGV_V21["литьё"]) == set(want)
    assert MK.NGV_BASIS["C"] == 20.0 and MK.NGV_BASIS["life_h"] == 25000.0 and MK.NGV_BASIS["sigma_MPa"] == 135.0
    _v21(monkeypatch, ngv_alloy=True)
    old = {m: MK.ngv_limit(m)[0] for m in want}
    assert old == {m: MK.t_role(m, "ngv")["T"] for m in want}
    _v21(monkeypatch, ngv_alloy=True, ngv_basis=True)
    for m, t in want.items():
        assert MK.ngv_limit(m)[0] == t and MK.ngv_basis_T(m) == t and "оценка" in MK.ngv_limit(m)[1], m
        assert MK.t41_limit("О", "U", "SC", "литьё", m)[0] == t
    for m in ("FSX414", "K417G", "ZhS6U", "K438"):
        assert MK.NGV_RUPTURE[m].get("note")
    assert MK.ngv_limit("HastX")[0] == 850.0                    # сплав вне базиса - прежняя запись


def test_v21_ax_blade_k418(monkeypatch):
    """ревью 04.12.2026 (ax_blade_k418): неохлаждаемая вставная осевая лопатка K418 - 907 °C (было 950 - предел радиального колеса);
    прочие сплавы, кроме MAR-M247 и SC, - 907 + dT_cap; предел растёт с dT_cap (IN718 < Haynes 282 < K418 < MAR-M247 945)"""
    _v21(monkeypatch)
    assert MK.t41_limit("О", "U", "K418", "литьё")[0] == 950.0
    _v21(monkeypatch, ax_blade=True, ax_blade_k418=True)
    lims = {m: MK.t41_limit("О", "U", m, x)[0] for m, x in (("IN718", "печать"), ("Haynes282", "печать"), ("K418", "литьё"),
                                                             ("CM247LC", "литьё"))}
    assert lims == {"IN718": 682.0, "Haynes282": 807.0, "K418": 907.0, "CM247LC": 945.0}
    assert list(lims.values()) == sorted(lims.values())
    assert MK.t41_limit("О", "U", "SC", "литьё")[0] == 1000.0 and MK.t41_limit("Р", "U", "K418", "литьё")[0] == 950.0


def test_v21_al_split(monkeypatch):
    """ревью 04.12.2026 (al_split): кованое Al колесо - U 520 м/с из каталога (Al 2618-T61, только при σ0,2 >= 350 МПа; 2A70 - 465),
    число то же; литое - плотность литого Al (AlCast 2710) в паспорте массы"""
    _v21(monkeypatch, u_comp=True)
    assert MK.u_limit_comp("Al", "поковка") == (520.0, "LIM U_al")
    _v21(monkeypatch, u_comp=True, al_split=True)
    U, b = MK.u_limit_comp("Al", "поковка")
    assert U == 520.0 and "2618" in b and "350" in b and "оценка" in b
    assert MK.rho("AlCast") == 2710.0


def test_v21_cast_radial_wheel_d(monkeypatch):
    """литое радиальное колесо: ok 0,50 -> 0,40 м, max 0,70 -> 0,50 м (серийное - до 0,40 м, PBS); 0,40-0,50 - ключ TRL
    литое_колесо_турбины_D>0,40 = 6"""
    def part(D):
        return dict(name="колесо турбины", kind="turb_radial", method="литьё", material="K418", D=D, L=0.3 * D, mass_kg=30.0,
                    rotating=True)
    _v21(monkeypatch)
    a, b = MK.assess_part(part(0.45)), MK.assess_part(part(0.65))
    assert a["fit"] and a["proc_q"] == 0.8 and b["fit"]
    _v21(monkeypatch, d_radial=True)
    a, b = MK.assess_part(part(0.45)), MK.assess_part(part(0.55))
    assert a["fit"] and a["proc_q"] == 0.6 and not b["fit"] and b["limit"] == 0.50
    c = dict(rotor_join="сборный", m_cw="поковка", m_tw="литьё", turb="Р", mat_tw="K418", m_hot="литьё", m_comb="обработка",
             comb="кольцевая", mat_hot="K438")
    g = dict(stages=[], tg=dict(Dtip=0.45))
    assert "литое_колесо_турбины_D>0,40" in MK.techs_v21(c, g) and MK.TRL["литое_колесо_турбины_D>0,40"]["trl"] == 6
    assert "литое_колесо_турбины_D>0,40" not in MK.techs_v21(c, dict(g, tg=dict(Dtip=0.40)))


def test_v21_axial_cast_blisk_and_forged_disc(monkeypatch):
    """цельнолитое осевое колесо: ok 0,50 -> 0,30 м (TRL 6 до 0,30, 5 - 0,30-0,50); диск из поковки: max 1,2 -> 0,9 м"""
    _v21(monkeypatch)
    assert MK.cast_lim("turb_axial_blisk")["ok"] == 0.50 and MK.forge_lim("disc")["max"] == 1.2
    _v21(monkeypatch, d_axcast=True, forge_disc=True)
    assert MK.cast_lim("turb_axial_blisk")["ok"] == 0.30 and MK.cast_lim("turb_axial_blisk")["max"] == 0.50
    assert MK.forge_lim("disc")["max"] == 0.9
    disc = dict(name="диск", kind="disc", method="поковка", material="IN718", D=1.0, L=0.1, mass_kg=200.0, rotating=True)
    assert not MK.assess_part(disc)["fit"]
    c = dict(rotor_join="сварка", m_cw="литьё", m_tw="литьё", turb="О", mat_tw="K418", m_hot="литьё", m_comb="обработка",
             comb="кольцевая", mat_hot="K438")
    t = MK.techs_v21(c, dict(stages=[], tg=dict(Dtip=0.42), blisk=[True]))
    assert "литой_блиск_осевой_D>0,30" in t and MK.TRL["литой_блиск_осевой_D>0,30"]["trl"] == 5


def test_v21_trl_catalog(monkeypatch):
    """TRL каталога: литьё_ротор_монолит 6 -> 4 (оценка скептика); литое колесо компрессора Ti D > 0,15 м - 4; литая жаровая труба -
    6 (н/п); кольцо СА - 8; позиция B (кованое колесо Al 2618) - TRL класса - 1 = 8; сплав СА K417G - 6"""
    _v21(monkeypatch)
    assert MK.score(dict(parts=[_part()], techs=["традиция", "литьё_ротор_монолит"]))["trl_min"] == 6
    _v21(monkeypatch, trl=True)
    assert MK.score(dict(parts=[_part()], techs=["традиция", "литьё_ротор_монолит"]))["trl_min"] == 4
    c = dict(rotor_join="сборный", m_cw="литьё", m_tw="литьё", turb="Р", mat_tw="K418", m_hot="литьё", m_comb="литьё",
             comb="кольцевая", mat_hot="K417G")
    g = dict(stages=[dict(mat="Ti64", D=0.30, T2=250.0), dict(mat="Al", D=0.12, T2=120.0)], tg=dict(Dtip=0.3), ngv_ring=[True])
    assert MK.techs_v21(c, g) == ["литьё_колесо_компрессора_Ti"]
    _v21(monkeypatch, on=True)
    t = MK.techs_v21(c, g)
    assert {"литьё_колесо_компрессора_Ti", "литая_жаровая_труба", "сопловой_аппарат_кольцо", "СА_K417G"} <= set(t)
    assert min(MK.trl_rec(x)["trl"] for x in t) == 4
    cf = dict(c, m_cw="поковка", m_comb="обработка", mat_hot="K438")
    assert "B_Al2618_колесо_компрессора" in MK.techs_v21(cf, g) and MK.TRL["B_Al2618_колесо_компрессора"]["trl"] == 8


def test_v21_densities_single_source(monkeypatch):
    """плотности каталога: Al 2618 2760 (было 2800), MAR-M247 8530 (8500), K438 8160 (8200); IN713C 7916, K418 8000; модель массы
    берёт плотность из make_model (одна точка правды) - для общих ключей числа совпадают"""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "process", "mass"))
    import mass_model as MM
    _v21(monkeypatch)
    assert (MK.rho("Al"), MK.rho("CM247LC"), MK.rho("K438")) == (2800.0, 8500.0, 8200.0)
    _v21(monkeypatch, rho=True)
    assert (MK.rho("Al"), MK.rho("CM247LC"), MK.rho("K438")) == (2760.0, 8530.0, 8160.0)
    assert MK.rho("IN713C") == 7916.0 and MK.rho("K418") == 8000.0 and MK.rho("Ti64") == 4430.0
    for k in set(MM.RHO) & (set(MK.MAT) | set(MK.MAT_V21)):
        assert MM.rho_mat(k) == MK.rho(k), k


def test_v21_switches_off_reproduce_v2(monkeypatch):
    """все ключи V21_MAT выключены - пределы v2 (как test_make_limits_match_track)"""
    _v21(monkeypatch)
    assert MK.u_limit_comp("Ti64", "поковка")[0] == 620.0 and MK.t41_limit("Р", "U", "K418", "литьё")[0] == 950.0
    assert MK.t41_limit("О", "U", "SC", "литьё", "K438")[0] == 1000.0 and MK.cast_lim("turb_radial")["max"] == 0.70
    assert MK.rho("Al") == 2800.0 and MK.trl_rec("литьё_ротор_монолит")["trl"] == 6


# отпечатки (sha256, 24 знака, нижний регистр) номеров документов, которые в репозиторий не выносятся: закрытая спецификация пакета
# OEM и две копии спецификаций с непроверенной пометкой конфиденциальности - сами номера в тесте не пишутся
CLOSED_DOC_SHA = {"17ed7dcaf4c0359bb45a8e80", "f9db89993d5a65a8f9462fe6", "0abd9e7d2923a923c587d1ad"}
# пометка конфиденциальности и сайт копий спецификаций - тоже отпечатками (поиск по слову не находит тест)
MARK_SHA = {"3151084286f59511ce11d4fd", "296af95c5c9555ed6f0b00cb"}


def test_v21_no_closed_oem_sources():
    """закрытый документ OEM не попадает ни в каталог, ни в таблицы модели - ни ссылкой, ни номером (сверка по отпечаткам слов);
    пометки конфиденциальности и ссылки на копии спецификаций пакетов нет; в каталоге только уровни A и B"""
    import hashlib
    import re
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "materials", "materials_catalog.json")
    texts = [open(path, encoding="utf-8").read(),
             json.dumps(dict(m=MK.MAT_V21, t=MK.TRL, o=MK.TRL_V21_OVERRIDE, c=MK.CAST_V21, f=MK.FORGE_V21), ensure_ascii=False)]
    for s in texts:
        words = {w.lower() for w in re.findall(r"[A-Za-z0-9]+", s)}
        assert not {hashlib.sha256(w.encode()).hexdigest()[:24] for w in words} & (CLOSED_DOC_SHA | MARK_SHA)
        assert not re.search(r"(?:^|[\s(«\"'])/home/", s) and "/tmp/" not in s   # пути - от корня репозитория (URL с /home/ - можно)
        assert "КВАНТ" not in s and "ultra2" not in s                 # вторичный справочник и заметки сессий не цитируются
    d = json.loads(texts[0])
    assert {p["tier"] for p in d["positions"]} == {"A", "B"}
    assert set(d["statuses"]) == {"открыт", "по выдержке поиска", "не проверено", "оценка"}
    assert any(s.get("url", "").startswith("https://siemens-energy.com/us/en/home/")
               for p in d["positions"] if p["id"] == "blade-in738lc-eq" for s in p.get("sources", []))


# файлы потока v2.1 / v2.2 (каталог, воронка, процесс): отпечатки закрытого документа и копий спецификаций не добавляются.
# Упоминания, которые были в HEAD до v2.1 (масса Taurus 60 / 70 в mass_model и README процесса): после чистки 04.12.2026 (решение
# владельца) в них остались только редакции /309 спецификаций Taurus 60 и 70 - копии в открытом доступе без пометки, но с запретом
# распространения на стр. 2; открыты ли они, решает владелец - тест держит их число, новых не пускает
SENTINEL_PREEXISTING = {"process/README.md": 2, "process/mass/mass_model.py": 2, "process/mass/test_mass_model.py": 1}


def test_v21_stream_files_no_closed_oem_marks():
    import glob
    import hashlib
    import re
    root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    pats = ["materials/*", "funnel/*.py", "process/*.py", "process/**/*.py", "process/README.md"]
    files = sorted({os.path.relpath(f, root).replace(os.sep, "/") for p in pats for f in glob.glob(os.path.join(root, p), recursive=True)
                    if os.path.isfile(f)})
    assert "process/blocks/rotor.py" in files and "materials/materials_catalog.json" in files
    for f in files:
        words = [w.lower() for w in re.findall(r"[A-Za-z0-9]+", open(os.path.join(root, f), encoding="utf-8").read())]
        n = sum(hashlib.sha256(w.encode()).hexdigest()[:24] in (CLOSED_DOC_SHA | MARK_SHA) for w in words)
        assert n <= SENTINEL_PREEXISTING.get(f, 0), f


# решение владельца 04.12.2026 «Вычистить номер и числа» закрытой спецификации пакета OEM: ни один файл рабочей копии
# (отслеживаемый или новый, ещё не добавленный в git; игнорируемые - нет) не содержит её идентификаторов. Искомое хранится
# отпечатками (sha256, 24 знака, нижний регистр), поиск - общими масками, поэтому тест не находит сам себя:
# - идентификатор файла на CDN (буква и 8 цифр, допускается пробел или дефис после буквы) - с CLOSED_DOC_SHA;
# - номер документа вида «TPSnn<буквы>/nnn» в любом написании (пробелы внутри, «-» или пробел вместо «/») приводится к
#   виду «tpsnn<буквы>/nnn» и сверяется с CLOSED_DOC_NO_SHA;
# - краткая ссылка на редакцию («… и /nnn», «-nnn») рядом (±200 знаков) с кодом TPS, словом CSMD или названием машины -
#   приводится к «/nnn» и сверяется с CLOSED_DOC_REV_SHA;
# - пометка конфиденциальности рядом с именем владельца документа или с её цветом не допускается совсем
CLOSED_DOC_NO_SHA = {"dc6c2103a904b11f24a2ff16"}
CLOSED_DOC_REV_SHA = {"4d72ac0ced69c5ac96444238"}


def _git_grep(root, pattern, only=True):
    """git grep -E без учёта регистра по отслеживаемым и неотслеживаемым (не игнорируемым) текстовым файлам рабочей копии:
    [(файл, совпадение)] при only, иначе [(файл, строка)]"""
    import subprocess
    cmd = ["git", "-C", root, "grep", "--untracked", "-I", "-i", "-E", pattern]
    if only:
        cmd.insert(5, "-o")
    env = dict(os.environ, LC_ALL="C")     # маски - ASCII; в локали UTF-8 git grep -i в разы медленнее
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=600, env=env)
    except (OSError, subprocess.TimeoutExpired) as e:
        pytest.skip(f"git grep недоступен: {e}")
    if r.returncode not in (0, 1):
        pytest.skip(f"не рабочая копия git: {r.stderr[:200]}")
    out = []
    for line in r.stdout.splitlines():
        f, _, tok = line.partition(":")
        out.append((f, tok))
    return out


def closed_oem_doc_hits(root):
    """находки идентификаторов закрытого документа в рабочей копии root: dict(cdn=[...], doc=[...], rev=[...], mark=[...])"""
    import hashlib
    import re

    def sha(t):
        return hashlib.sha256(t.lower().encode()).hexdigest()[:24]
    cdn = [(f, t) for f, t in _git_grep(root, "[c][ -]?[0-9]{8}") if sha(re.sub(r"[ -]", "", t)) in CLOSED_DOC_SHA]
    doc_re = re.compile(r"tps ?([0-9]{2}) ?([a-z]+) ?[-/ ]? ?([0-9]{3,4})", re.I)
    doc = []
    for f, t in _git_grep(root, "tps ?[0-9]{2} ?[a-z]+ ?[-/ ]? ?[0-9]{3,4}"):
        m = doc_re.fullmatch(t)
        if m and sha(f"tps{m[1]}{m[2]}/{m[3]}") in CLOSED_DOC_NO_SHA:
            doc.append((f, t))
    anchor = re.compile(r"(?:^|[^a-z])tps ?[0-9]{2}|csmd|taurus ?70", re.I)
    rev_re = re.compile(r"[-/] ?([0-9]{3,4})(?![0-9])")
    rev = []
    for f, line in _git_grep(root, "tps ?[0-9]{2}|csmd|taurus ?70", only=False):     # граница слова - в anchor: так быстрее
        for a in anchor.finditer(line):
            w = line[max(0, a.start() - 200):a.end() + 200]
            rev += [(f, m[0]) for m in rev_re.finditer(w) if sha("/" + m[1]) in CLOSED_DOC_REV_SHA]
    # [d] - чтобы слово пометки не стояло в тесте целиком
    mark = _git_grep(root, "caterpillar[^a-z0-9]{1,3}confi[d]ential|confi[d]ential[^a-z0-9]{1,3}green")
    return dict(cdn=cdn, doc=doc, rev=sorted(set(rev)), mark=mark)


def test_no_closed_oem_document_ids_in_tracked_files():
    import subprocess
    here = os.path.dirname(os.path.abspath(__file__))
    try:
        root = subprocess.run(["git", "-C", here, "rev-parse", "--show-toplevel"], capture_output=True, text=True,
                              timeout=60).stdout.strip()
    except (OSError, subprocess.TimeoutExpired) as e:
        pytest.skip(f"git недоступен: {e}")
    if not root:
        pytest.skip("не рабочая копия git")
    hits = closed_oem_doc_hits(root)
    assert not any(hits.values()), {k: v[:20] for k, v in hits.items() if v}


CANON_STATUS = ("открыт", "по выдержке поиска", "не проверено", "оценка")


def _catalog():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "materials", "materials_catalog.json")
    return json.load(open(path, encoding="utf-8"))


def _numbers(p):
    out = [p[k] for k in ("rho", "U", "trl") if isinstance(p.get(k), dict)] + [t for t in p.get("T") or [] if isinstance(t, dict)]
    for v in (p.get("extra") or {}).values():
        out += [x for x in (v if isinstance(v, list) else [v]) if isinstance(x, dict) and "status" in x]
    return out


def test_v21_catalog_statuses_canonical():
    """каждый статус каталога (числа, источники, прецеденты, исключённые позиции) начинается стандартным словом статуса"""
    d = _catalog()
    bad = []

    def walk(v, where):
        if isinstance(v, dict):
            st = v.get("status")
            if isinstance(st, str) and not any(st == c or st.startswith(c + sep) for c in CANON_STATUS for sep in (" ", ";", ",", ":")):
                bad.append((where, st))
            for x in v.values():
                walk(x, where)
        elif isinstance(v, list):
            for x in v:
                walk(x, where)
    for p in d["positions"] + d["excluded_referenced"]:
        walk(p, p["id"])
    assert not bad, bad[:5]


def test_v21_catalog_open_numbers_have_source():
    """число «открыт» / «по выдержке поиска» - с непустым источником, и в позиции есть источник или прецедент того же уровня;
    позиции, уровень которых держался на нецитируемом источнике, помечены и с TRL «не проверено»"""
    d = _catalog()
    for p in d["positions"]:
        has = any((s.get("status") or "").startswith(("открыт", "по выдержке поиска"))
                  for s in (p.get("sources") or []) + (p.get("serial_precedents") or []))
        for e in _numbers(p):
            if (e.get("status") or "").startswith(("открыт", "по выдержке поиска")):
                assert has and (e.get("source") or "").strip(), (p["id"], e)
    P = {p["id"]: p for p in d["positions"]}
    for i in ("fab-S355-welded", "brg-GJL250-sand", "case-WC6-cast", "case-WCB-cast", "case-410ss-combustor-case"):
        assert P[i]["trl"]["status"] == "не проверено" and P[i]["trl"]["source"] is None and "tier_note" in P[i]
    assert "case-CA15-410-cast" not in P
    ex = {e["id"]: e for e in d["excluded_referenced"]}
    assert ex["case-CA15-410-cast"]["tier"] == "C" and "comb-liner-cast-whole" in ex and "compimp-ti64-cast-hip" in ex
    assert all(e.get("referenced_by") for e in d["excluded_referenced"])


def test_v21_liner_hastx(monkeypatch):
    """liner_hastx: жаровая труба «обработка» (вальцовка и сварка листа) - материал Hastelloy X (было steel); печать - HastX при любом
    ключе (концепция воронки с камерой «обработка», уровень 0)"""
    import funnel_l0 as L0
    import funnel_space as FS
    t = FS.target("KV-3")
    i = next(i for i in range(256) if FS.concept(i, 256, "KV-3")["m_comb"] == "обработка" and FS.concept(i, 256, "KV-3")["comb"] != "RDC")
    c = FS.concept(i, 256, "KV-3")
    sol = L0.solve(c, t)
    out = {}
    for on in (False, True):
        _v21(monkeypatch, liner_hastx=on)
        g = FS.derive(c, t, sol["perf"])
        bom = FS.model_inputs(c, t, sol["perf"], g)[3]
        out[on] = [p["material"] for p in bom["parts"] if p["name"] == "жаровая труба"]
    assert out == {False: ["steel"], True: [MK.LINER_MAT_V21]} and MK.LINER_MAT_V21 == "HastX"


def test_v21_trl_small_ti_and_pt_blisk(monkeypatch):
    """ключи TRL: литое колесо Ti D <= 0,15 м при T2 <= 230 °C - «малое» (6), иначе 4; литой блиск СТ (pt_blisk) - литой блиск
    осевой (6 до 0,30 м, 5 - 0,30-0,50 м); creep_cw - мягкое правило Ti64 300-400 °C, выше 400 - жёсткий запрет T_cw"""
    _v21(monkeypatch, on=True)
    c = dict(rotor_join="сборный", m_cw="литьё", m_tw="литьё", turb="О", mat_tw="K418", m_hot="литьё", m_comb="обработка",
             comb="кольцевая", mat_hot="K438")
    g = dict(stages=[dict(mat="Ti64", D=0.14, T2=220.0)], tg=dict(Dtip=0.25), blisk=[False])
    assert "литьё_колесо_компрессора_Ti_малое" in MK.techs_v21(c, g)
    g2 = dict(g, stages=[dict(mat="Ti64", D=0.14, T2=240.0)])
    assert "литьё_колесо_компрессора_Ti" in MK.techs_v21(c, g2)
    gp = dict(g, pt=dict(Dtip=0.35), pt_blisk=[True])
    assert "литой_блиск_осевой_D>0,30" in MK.techs_v21(c, gp)
    assert "литой_блиск_осевой" in MK.techs_v21(c, dict(gp, pt=dict(Dtip=0.28)))
    r = {code: (hard, ok) for code, hard, ok, _lim, _t in MK.comp_mat_rules("Ti64", "поковка", 350.0, "Ц")}
    assert r["creep_cw"] == (False, False) and r["T_cw"] == (True, True)
    r = {code: (hard, ok) for code, hard, ok, _lim, _t in MK.comp_mat_rules("Ti64", "поковка", 410.0, "Ц")}
    assert r["T_cw"] == (True, False)
