"""Проверки библиотеки блоков «от топлива до вала» (pytest).

python3 -m pytest -q routes/gtu/process/blocks/test_blocks.py
Пороги сверки: та же модель (воронка) - до округления; другая реализация свойств газа (Cantera в gtu_cycle и переборе
циклов против таблиц gtu_explore) - 0,15 п. п. КПД, 0,6 % расхода, 2 K; frame3 - калибровка трека ±2 п. п.
"""
import os
import sys

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import pytest  # noqa: E402

import blocks  # noqa: E402
from blocks import _track as T  # noqa: E402
from blocks import chain, combustor, reference  # noqa: E402
from blocks import evaluator as EV  # noqa: E402
from blocks import rotor  # noqa: E402
from blocks.concept import normalize  # noqa: E402

TOL_EFF_PP, TOL_G_PCT, TOL_T_K = 0.15, 0.6, 2.0


@pytest.fixture(autouse=True)
def _v22_off(request, monkeypatch):
    """ротор и продувка v2.2 (rotor.V22) выключены во всех тестах, кроме test_v22*: сверки с воронкой и циклами считаны без
    продувки полостей дисков (все выключены - прежние числа на 2466 элитах без отличий, routes/gtu/process/README.md, v2.2)"""
    if request.node.name.startswith("test_v22"):
        return
    for k in rotor.V22:
        monkeypatch.setitem(rotor.V22, k, False)


@pytest.fixture(scope="module")
def frame3():
    old = dict(rotor.V22)                    # фикстура модуля строится раньше _v22_off - выключаем v2.2 на время расчёта
    rotor.V22.update({k: False for k in old})
    try:
        return reference.check_frame3()
    finally:
        rotor.V22.update(old)


def test_kv3_reproduces_funnel_exactly(frame3):
    """точка KV-3: evaluate = funnel_l0.solve той же концепции воронки (та же модель цикла, КПД и геометрия)"""
    ev, fu = frame3["evaluate"], frame3["funnel"]
    assert abs(ev["eff_shaft"] - fu["eff_shaft"]) < 0.005
    assert abs(ev["G_air"] / fu["G_air"] - 1) < 1e-4
    assert abs(ev["EGT_C"] - fu["EGT_C"]) < 0.05


def test_kv3_within_track_calibration(frame3):
    """точка KV-3 против frame3: КПД на валу в пределах калибровки трека ±2 п. п., удельная работа ±3 %, выхлоп ±10 K"""
    assert abs(frame3["d_eff_vs_frame3_pp"]) <= frame3["calibration_pp"]
    assert abs(frame3["d_w_vs_frame3_pct"]) <= 3.0
    assert abs(frame3["d_EGT_vs_frame3_K"]) <= 10.0


def test_kv3_eta_frame3_vs_gtu_cycle(frame3):
    """с КПД узлов frame3 цепочка повторяет gtu_cycle.cycle (Cantera) - второй способ"""
    assert abs(frame3["d_eff_given_vs_gtu_cycle_pp"]) <= TOL_EFF_PP
    assert abs(frame3["d_w_given_vs_gtu_cycle_pct"]) <= TOL_G_PCT
    assert abs(frame3["eta_given"]["EGT_C"] - frame3["gtu_cycle"]["EGT_C"]) <= TOL_T_K


@pytest.mark.parametrize("key", reference.CYCLES_KEYS)
def test_five_topologies_vs_cycles(key):
    """5 топологий перебора циклов (простой, рекуператор, рекуператор + подогрев, рекуператор + промохлаждение, подогрев
    топлива): КПД, расход воздуха, выхлоп и газ на входе рекуператора - как cycles_results.json"""
    row = reference.check_cycles([key])[0]
    assert abs(row["d_eff_pp"]) <= TOL_EFF_PP, row
    assert abs(row["d_W_air_pct"]) <= TOL_G_PCT, row
    assert abs(row["d_EGT_K"]) <= TOL_T_K, row
    if row["cycles"]["T_rec_in_C"] is not None:
        assert abs(row["blocks"]["T_rec_in_C"] - row["cycles"]["T_rec_in_C"]) <= TOL_T_K


@pytest.mark.parametrize("key", reference.EXTRA_KEYS)
def test_extra_topologies_vs_cycles(key):
    """IBC и рост давления - в цепочке; паровой риформинг - приращение из перебора (проверка подключения)"""
    row = reference.check_cycles([key])[0]
    assert abs(row["d_eff_pp"]) <= TOL_EFF_PP, row
    assert abs(row["d_W_air_pct"]) <= TOL_G_PCT, row


def test_recup_vs_gtu_cycle_recup():
    r = reference.check_recup_gtu_cycle()
    assert abs(r["d_eff_pp"]) <= TOL_EFF_PP
    assert abs(r["d_T3r_K"]) <= TOL_T_K


def test_two_shaft_recup_equals_funnel():
    """двухвальный с рекуператором (температурная запись, как воронка): цепочка = funnel_space quick_perf"""
    C = normalize(dict(compressor=dict(arch="1Ц", pi=5.0), turbine=dict(type="Р", cool="U", mat="K418", make="литьё", t41=950),
                       shaft=dict(drive="свободная СТ"), hx=dict(recup=0.85), combustor=dict(dp_source="track"),
                       options=dict(rec_model="temperature")))
    tgt = T.package_target("KV-3")
    fc, sol, etas, nt, npt, _ = EV.funnel_pass(C, tgt)
    p = sol["perf"]
    ch = chain.run(EV.chain_spec(C, etas, combustor.PRb(C, 950.0)))
    assert abs(ch["eff"] - p["eta_th"]) * 100 < 0.02
    assert abs(ch["T_stack"] - 273.15 - p["EGT"]) < 0.5


def test_energy_balance_closes():
    """первый закон по цепочке (промохлаждение + рекуператор + подогрев + подогрев топлива): вход = выход до 0,05 %"""
    E = T.E()
    C = normalize(dict(compressor=dict(arch="2Ц", pi=8.0, intercool="воздух"), hx=dict(recup=0.85, reheat=True, x_rh=0.4),
                       fuel=dict(prep="подогрев"), combustor=dict(dp_source="track"), turbine=dict(nt=3)))
    spec = EV.chain_spec(C, dict(comp=[0.85, 0.84], gg=0.88, pt=0.88), combustor.PRb(C, 1000.0))
    ch = chain.run(spec)
    assert ch["ok"]
    fuel_burned = ch["fuel"] * spec.get("eta_b", 0.995)
    e_in = E.h(E.T0) + fuel_burned * E.HF
    e_out = (ch["wnet"] + ch["W_fan"]) + (1 - 0.99) * ch["W_t"] + ch["Q_ic"] + ch["xl"] * E.h(ch["T2"]) + \
        ch["m_exh"] * E.h(ch["T_stack"], ch["b_exh"])
    assert abs(e_in - e_out) / (fuel_burned * E.LHV) < 5e-4


def test_compat_hard_rules():
    cases = {
        "ic_stages": dict(compressor=dict(arch="1Ц", pi=6, intercool="воздух")),
        "reheat_radial": dict(compressor=dict(arch="1Ц", pi=6), turbine=dict(type="Р", mat="K418", t41=950, nt=2), hx=dict(reheat=True)),
        "cool_C": dict(turbine=dict(type="О", cool="C", mat="SC")),
        "cool_P_print": dict(turbine=dict(cool="P", mat="SC", make="литьё", hot_make="литьё", t41=1050)),
        "comb_cat_preburner": dict(combustor=dict(scheme="CAT")),
    }
    for code, c in cases.items():
        r = blocks.evaluate(c)
        assert code in r["reject"], (code, r["reject"])
        assert not r["feasible"]


def test_soft_rules_are_warnings():
    r = blocks.evaluate(dict(fuel=dict(prep="паровой риформинг")))
    assert "pnp_water" in r["warnings"] and "pnp_water" not in r["reject"]
    assert r["plugplay"]["water"] and r["plugplay"]["pnp_cycles"] == "нет"
    assert r["water_t_h"] > 0


def test_highspeed_shaft_through_package_gearbox():
    r = blocks.evaluate(dict(shaft=dict(drive="быстроходный")))
    sh = r["blocks"]["shaft"]
    assert len(sh["n_scan"]) >= 10                       # частота выбрана перебором в окне отношения частот
    from blocks.shaft import HS_RATIO
    lo, hi = HS_RATIO
    assert lo - 1e-6 <= sh["n_engine_rpm"] / sh["n_package_rpm"] <= hi + 1e-6
    assert r["plugplay"]["states"]["вал и муфта"] == "переходник"
    assert any(it["trl"] == 7 for it in r["trl"]["items"])


def test_output_contract():
    """единый вызов: КПД, мощность, расход и выхлоп против допуска, детали, готовность, размеры для модели массы"""
    r = blocks.evaluate(dict(compressor=dict(pi=8.2), hx=dict(recup=0.90, reheat=True, x_rh=0.35)))
    for k in ("eff_shaft", "eff_el", "P_shaft_kW", "G_air", "W_exh", "EGT_C", "interface", "parts", "trl", "sizing", "blocks",
              "feasible", "rules"):
        assert k in r, k
    for b in ("fuel", "compressor", "combustor", "turbine", "hx", "shaft"):
        assert b in r["blocks"]
    assert r["sizing"]["hx"]["рекуператор"]["mass_kg"] > 0
    assert r["interface"]["G_cap"] == pytest.approx(1.2 * 21.41, rel=1e-6)
    assert r["trl"]["min"] == 5          # подогрев на одном валу (cycles.TRL rh)


def test_catalog_numbers_from_sources():
    from blocks.catalog import catalog
    cat = catalog()
    l0 = T.load_json(T.F_COMB_L0)
    assert cat["blocks"]["combustor"]["options"]["LPP"]["dp_best_annular"] == l0["feed_to_engine_funnel"]["best"]["LPP|кольцевая"]["dp_comb"]
    assert cat["blocks"]["hx"]["recup"]["dp_air"] == 0.025 and cat["blocks"]["hx"]["recup"]["dp_gas"] == 0.035
    assert len(cat["compatibility"]) >= 15


# =========================================================================== v2.2: стык ротора и продувка дисков (blocks/rotor.py)
from blocks import turbine  # noqa: E402


def _v22(monkeypatch, **kw):
    for k in rotor.V22:
        monkeypatch.setitem(rotor.V22, k, kw.get(k, True))


def _engine(c):
    r = blocks.evaluate(c)
    return r["parts"]["engine"], r.get("rotor_joint"), r


def test_v22_off_no_purge_no_joint(monkeypatch):
    """все v2.2 выключены: в спецификации цепочки нет продувки, в итоге - ни стыка, ни продувки, ни их правил"""
    _v22(monkeypatch, rjoint=False, rjoint_hot=False, purge=False)
    C = normalize(dict(turbine=dict(nt=2)))
    assert "purge" not in EV.chain_spec(C, dict(comp=[0.85], gg=0.88, pt=0.88), combustor.PRb(C, 950.0))
    r = blocks.evaluate(dict(turbine=dict(nt=2)))
    assert "purge" not in r and "rotor_joint" not in r
    assert not any(x["code"].startswith(("rjoint", "purge")) for x in r["rules"])


def test_v22_default_gene_parts_as_v21(monkeypatch):
    """ген по умолчанию («стяжка до цапфы»): один горячий диск - ведомость v2.1; два диска при выключенном rjoint_hot - тоже"""
    _v22(monkeypatch, rjoint=False, rjoint_hot=False, purge=False)
    off1, off2 = _engine(dict(turbine=dict(nt=1)))[0], _engine(dict(turbine=dict(nt=2)))[0]
    _v22(monkeypatch, purge=False)
    e1, rj1, _ = _engine(dict(turbine=dict(nt=1)))
    assert e1 == off1 and rj1["used"] == rotor.RJ_TIE and rj1["joints"] == []
    _v22(monkeypatch, purge=False, rjoint_hot=False)
    assert _engine(dict(turbine=dict(nt=2)))[0] == off2


@pytest.mark.parametrize("nt", [2, 3])
def test_v22_parts_by_joint_kind(monkeypatch, nt):
    """поправка ведомости по виду стыка (parts_model.count, ветка rotor_joint) против v2.1 (одна центральная стяжка):
    стяжка до цапфы - +2·болтов на каждый стык между горячими дисками (болт и гайка), деталей столько же;
    Hirth + болты - без стяжки (-1 деталь, -1 гайка), стык у каждого колеса и диска;
    сварка трением и блиск - диски турбины одной деталью (-(n-1) подвижных), а кольца СА между ними - из половин (+(n-1))"""
    _v22(monkeypatch, rjoint=False, rjoint_hot=False, purge=False)
    off = _engine(dict(turbine=dict(nt=nt)))[0]
    _v22(monkeypatch, purge=False)
    got = {g: _engine(dict(turbine=dict(nt=nt), build=dict(rjoint=g))) for g in rotor.RJOINTS}
    e, rj, _ = got[rotor.RJ_TIE]
    nb = sum(j["n_bolts"] for j in rj["joints"])
    assert len(rj["joints"]) == nt - 1 and e["fasteners"] - off["fasteners"] == 2 * nb
    assert (e["parts"], e["moving"]) == (off["parts"], off["moving"])
    assert e["n_eff"] == pytest.approx(off["n_eff"] + 0.1 * 2 * nb, abs=0.06)
    e, rj, _ = got[rotor.RJ_HIRTH]
    assert not rj["tie"] and e["parts"] == off["parts"] - 1 and e["moving"] == off["moving"] - 1
    assert e["fasteners"] - off["fasteners"] == 2 * sum(j["n_bolts"] for j in rj["joints"]) - 1
    assert sum(not j["hot"] for j in rj["joints"]) >= 1 and sum(j["hot"] for j in rj["joints"]) == nt
    for g in (rotor.RJ_WELD, rotor.RJ_BLISK):
        e, rj, _ = got[g]
        assert rj["used"] == g and rj["merged"] == nt - 1 and rj["joints"] == []
        assert e["moving"] == off["moving"] - (nt - 1) and e["parts"] == off["parts"] and e["fasteners"] == off["fasteners"]
        assert rj["welds"] == (nt - 1 if g == rotor.RJ_WELD else 0)


def test_v22_tie_hot_joint_trl_and_warning(monkeypatch):
    """стяжка до цапфы и два горячих диска: запись TRL 8 стыка Hirth + болты (оценка) рядом с TRL 9 стяжки, мягкий флаг отверстий
    болтов (в предупреждениях, не в отказах)"""
    _v22(monkeypatch, purge=False)
    r = blocks.evaluate(dict(turbine=dict(nt=2)))
    items = {it["tech"]: it["trl"] for it in r["trl"]["items"]}
    assert items["ротор: Hirth + болты по окружности (1 стык.)"] == 8 and items["ротор: стяжка до цапфы диска турбины"] == 9
    assert "rjoint_bolt_holes" in r["warnings"] and "rjoint_bolt_holes" not in r["reject"]
    assert r["rotor_joint"]["flange_kg"] > 0 and r["rotor_joint"]["status"].startswith("оценка")


def test_v22_weld_pair_from_catalog(monkeypatch):
    """сварка трением - только пары сплавов каталога: кованые диски IN718 осевой ступени - да (TRL 8, оценка); литые колёса K418
    радиальной турбины - пары в каталоге нет: жёсткий отказ rjoint_weld_pair и запись TRL 6"""
    _v22(monkeypatch, purge=False)
    _, rj, r = _engine(dict(turbine=dict(nt=2), build=dict(rjoint=rotor.RJ_WELD)))
    assert rj["disc_mats"] == ["IN718", "IN718"] and "rjoint_weld_pair" not in r["reject"]
    assert {"ротор: барабан дисков турбины сваркой трением": 8}.items() <= {it["tech"]: it["trl"] for it in r["trl"]["items"]}.items()
    _, rj, r = _engine(dict(turbine=dict(type="Р", nt=2, mat="K418", t41=950), build=dict(rjoint=rotor.RJ_WELD)))
    assert rj["disc_mats"] == ["K418", "K418"] and "rjoint_weld_pair" in r["reject"] and not r["feasible"]
    assert {"ротор: сварка трением дисков вне каталога": 6}.items() <= {it["tech"]: it["trl"] for it in r["trl"]["items"]}.items()


def test_v22_blisk_rule():
    """блиск (ступени турбины заодно): только осевые цельные колёса, литьё - не больше предела литого блиска (make_model.cast_lim),
    один горячий диск - соединять нечего (стяжка до цапфы)"""
    lim = T.MK().cast_lim("turb_axial_blisk")["max"]
    C = dict(build=dict(rotor_join="сборный", rjoint=rotor.RJ_BLISK))

    def ok(turb="О", blisk=(True, True), Dtip=0.9 * lim, nt=2, make="литьё"):
        fc = dict(turb=turb, mat_tw="K418", m_tw=make, cores=1)
        g = dict(blisk=list(blisk), tg=dict(D=0.85 * Dtip, h=0.1 * Dtip, Dtip=Dtip))
        rj = rotor.joint(C, fc, g, nt)
        return rj["used"], {x["code"]: x["ok"] for x in rj["rules"]}.get("rjoint_blisk")

    assert ok() == (rotor.RJ_BLISK, True)
    assert ok(Dtip=1.1 * lim) == (rotor.RJ_BLISK, False)
    assert ok(blisk=(True, False)) == (rotor.RJ_BLISK, False)
    assert ok(turb="Р") == (rotor.RJ_BLISK, False)
    assert ok(make="обработка") == (rotor.RJ_BLISK, False)
    assert ok(nt=1, blisk=(True,)) == (rotor.RJ_TIE, None)
    assert rotor.joint(dict(build=dict(rotor_join="сварка", rjoint=rotor.RJ_BLISK)), {}, {}, 2) is None


def test_v22_purge_lowers_efficiency(monkeypatch):
    """продувка полостей: ГГ - 0,5 % G на неохлаждаемый диск (PURGE_DEFAULT, решение d2), СТ - тоже; КПД падает на 0,2-0,6 п. п.
    на 1 % G (проверка README теплового расчёта); одновальная - без продувки СТ. Схема v2.2 до ревью (правки ревью выключены)"""
    _v22(monkeypatch, purge_cavity=False, purge_lost=False, purge_pt_d12=False, rj_notes=False)
    for c, n_pt in ((dict(turbine=dict(nt=2)), 0), (dict(turbine=dict(nt=2), shaft=dict(drive="свободная СТ")), None)):
        r = blocks.evaluate(c)
        pu = r["purge"]
        assert pu["discs_gg"] == r["nt"] == 2 and pu["x_gg"] == pytest.approx(2 * rotor.PURGE_DEFAULT)
        assert pu["discs_pt"] == (r["npt"] if n_pt is None else 0)
        assert pu["x_pt"] == pytest.approx(pu["discs_pt"] * rotor.PURGE_DEFAULT)
        assert -0.6 <= pu["d_eff_el_pp"] / (100 * pu["x_total"]) <= -0.2, pu
        assert pu["status"] == "оценка" and pu["source"] == rotor.PURGE_SRC


def test_v22_chain_without_purge_key_unchanged(monkeypatch):
    """chain.run без ключа purge - прежняя цепочка (тот же КПД и работа, что при выключенной продувке); с продувкой - КПД ниже"""
    C = normalize(dict(compressor=dict(arch="2Ц", pi=8.0, intercool="воздух"), hx=dict(recup=0.85, reheat=True, x_rh=0.4),
                       fuel=dict(prep="подогрев"), combustor=dict(dp_source="track"), turbine=dict(nt=3)))
    etas = dict(comp=[0.85, 0.84], gg=0.88, pt=0.88)
    _v22(monkeypatch, purge_cavity=False, purge_lost=False, purge_pt_d12=False)
    spec = EV.chain_spec(C, etas, combustor.PRb(C, 1000.0))
    assert spec["purge"]["gg"] == [rotor.PURGE_DEFAULT] * 3 and spec["purge"]["pt"] == []
    ch = chain.run(spec)
    ch0 = chain.run({k: v for k, v in spec.items() if k != "purge"})
    _v22(monkeypatch, purge=False)
    choff = chain.run(EV.chain_spec(C, etas, combustor.PRb(C, 1000.0)))
    assert (ch0["eff"], ch0["wnet"], ch0["T_stack"]) == (choff["eff"], choff["wnet"], choff["T_stack"]) and "purge" not in ch0
    assert ch["eff"] < ch0["eff"] and ch["purge"]["x_gg"] == pytest.approx(3 * rotor.PURGE_DEFAULT)


def test_v22_energy_balance_closes_with_purge(monkeypatch):
    """первый закон по цепочке с продувкой дисков (воздух продувки возвращается в газ): вход = выход до 0,05 %"""
    _v22(monkeypatch)
    E = T.E()
    C = normalize(dict(compressor=dict(arch="2Ц", pi=8.0, intercool="воздух"), hx=dict(recup=0.85, reheat=True, x_rh=0.4),
                       fuel=dict(prep="подогрев"), combustor=dict(dp_source="track"), turbine=dict(nt=3),
                       shaft=dict(drive="свободная СТ")))
    spec = EV.chain_spec(C, dict(comp=[0.85, 0.84], gg=0.88, pt=0.88), combustor.PRb(C, 1000.0), npt=2)
    assert sum(spec["purge"]["gg"]) > 0 and sum(spec["purge"]["pt"]) > 0
    ch = chain.run(spec)
    assert ch["ok"]
    fuel_burned = ch["fuel"] * spec.get("eta_b", 0.995)
    e_in = E.h(E.T0) + fuel_burned * E.HF
    e_out = (ch["wnet"] + ch["W_fan"]) + (1 - 0.99) * ch["W_t"] + ch["Q_ic"] + ch["xl"] * E.h(ch["T2"]) + \
        ch["m_exh"] * E.h(ch["T_stack"], ch["b_exh"])
    assert abs(e_in - e_out) / (fuel_burned * E.LHV) < 5e-4


def test_v22_purge_stage_mix():
    """подмес продувки за ротором ступени (turbine._add_purge): доля - от газа входа сечения, с воздухом охлаждения ротора той же
    ступени - одной парой, температура смеси - по энтальпии"""
    E = T.E()
    T_c, T_p, m = 700.0, 650.0, 0.95
    out = turbine._add_purge(E, [(0.02, T_c), (0.0, None)], [0.005, 0.004, 0.003], T_p, m, 3)
    assert len(out) == 3
    x0, T0 = out[0]
    assert x0 == pytest.approx(0.02 + 0.005 / m)
    assert E.h(T0, 0.0) == pytest.approx((0.02 * E.h(T_c, 0.0) + 0.005 / m * E.h(T_p, 0.0)) / x0, rel=1e-6)
    assert T_p < T0 < T_c
    assert out[1][0] == pytest.approx(0.004 / m) and out[1][1] == T_p
    assert out[2][0] == pytest.approx(0.003 / m) and out[2][1] == T_p
    assert turbine._add_purge(E, None, [], T_p, m, 2) == [(0.0, None), (0.0, None)]


# ---------------------------------------------------------------------------- ревью 04.12.2026: продувка по решениям владельца
def test_v22rv_purge_cavity_owner_range(monkeypatch):
    """purge_cavity: по полостям - n дисков, n + 1 полостей по PURGE_DEFAULT/2 (передняя полость охлаждаемого 1-го диска - воздух
    лопаток); 1-3 диска - 0,5-1 % G (решение владельца «0,5-1 % расхода»). Было (по диску PURGE_DEFAULT): 2 диска - 1 %, 3 - 1,5 %"""
    _v22(monkeypatch)
    C = normalize(dict(turbine=dict(nt=3)))
    assert rotor._cavity(1, 0) == [rotor.PURGE_DEFAULT] and sum(rotor._cavity(3, 0)) == pytest.approx(2 * rotor.PURGE_DEFAULT)
    assert sum(rotor._cavity(3, 1)) == pytest.approx(1.5 * rotor.PURGE_DEFAULT)
    for n in (1, 2, 3):
        assert 0.005 - 1e-12 <= sum(rotor._cavity(n, 0)) <= 0.01 + 1e-12
    r = blocks.evaluate(dict(turbine=dict(nt=2), shaft=dict(drive="свободная СТ")))
    assert r["purge"]["x_gg"] == pytest.approx(0.0075) and r["purge"]["x_pt"] == pytest.approx(0.0075)
    assert blocks.evaluate(dict(turbine=dict(type="Р")))["purge"]["x_gg"] == pytest.approx(r["nt"] * rotor.PURGE_F3)
    _v22(monkeypatch, purge_cavity=False)
    assert rotor.purge_fracs(C, 3, 0)[0] == [rotor.PURGE_DEFAULT] * 3


def test_v22rv_purge_lost_after_last_turbine(monkeypatch):
    """purge_lost («воздух считается потерянным»): продувка ГГ свободной СТ не работает в СТ - подмешивается за СТ; КПД ниже, чем
    при возврате до СТ; по ступеням не подмешивается; текст возврата - по схеме; энергобаланс сходится"""
    E = T.E()
    c = dict(turbine=dict(nt=2), shaft=dict(drive="свободная СТ"))
    _v22(monkeypatch, purge_pt_d12=False)
    r1 = blocks.evaluate(c)
    _v22(monkeypatch, purge_pt_d12=False, purge_lost=False)
    r0 = blocks.evaluate(c)
    assert r1["purge"]["d_eff_el_pp"] < r0["purge"]["d_eff_el_pp"] < 0
    assert "потерян" in r1["purge"]["mix"] and "работает в СТ" in r0["purge"]["mix"]
    # тексты записи продувки (rj_notes): основание доли - с xl / xr (F15), место возврата - по схеме (F23); выключено - тексты v2.2
    assert r1["purge"]["source"] == rotor.PURGE_SRC_RV and "двойной счёт" in rotor.PURGE_SRC_RV
    assert blocks.evaluate(dict(turbine=dict(nt=2)))["purge"]["mix"].startswith("одновальная")
    _v22(monkeypatch, purge_pt_d12=False, purge_lost=False, rj_notes=False)
    r_old = blocks.evaluate(dict(turbine=dict(nt=2)))
    assert r_old["purge"]["mix"] == rotor.MIX_V22 and r_old["purge"]["source"] == rotor.PURGE_SRC
    assert r_old["purge"]["d_eff_el_pp"] == blocks.evaluate(dict(turbine=dict(nt=2)))["purge"]["d_eff_el_pp"]
    _v22(monkeypatch)
    C = normalize(dict(compressor=dict(arch="2Ц", pi=8.0, intercool="воздух"), hx=dict(recup=0.85, reheat=True, x_rh=0.4),
                       fuel=dict(prep="подогрев"), combustor=dict(dp_source="track"), turbine=dict(nt=3),
                       shaft=dict(drive="свободная СТ")))
    spec = EV.chain_spec(C, dict(comp=[0.85, 0.84], gg=0.88, pt=0.88), combustor.PRb(C, 1000.0), npt=2)
    assert spec["purge"].get("lost") is True
    ch = chain.run(spec)
    fuel_burned = ch["fuel"] * spec.get("eta_b", 0.995)
    e_in = E.h(E.T0) + fuel_burned * E.HF
    e_out = (ch["wnet"] + ch["W_fan"]) + (1 - 0.99) * ch["W_t"] + ch["Q_ic"] + ch["xl"] * E.h(ch["T2"]) + \
        ch["m_exh"] * E.h(ch["T_stack"], ch["b_exh"])
    assert abs(e_in - e_out) / (fuel_burned * E.LHV) < 5e-4
    one = blocks.evaluate(dict(turbine=dict(nt=2)))
    assert "потерян" in one["purge"]["mix"]
    _v22(monkeypatch, purge_lost=False)
    assert "одновальная" in blocks.evaluate(dict(turbine=dict(nt=2)))["purge"]["mix"]


def test_v22rv_purge_pt_d12_pressure_check(monkeypatch):
    """purge_pt_d12 (решение d12): отбор продувки СТ за 1-й ступенью компрессора, если давление за ней с потерей тракта 15 %
    не меньше входа СТ + 5 % (disc_thermal.bleed_check); π 16 - 1-я ступень проходит (3,45 >= 2,82 бар), работа сжатия на валу
    меньше на x_pt·w 2-й ступени; π 6 - не проходит (2,11 < 2,71): отбор - за 2-й (последней) ступенью, мягкий флаг purge_pt_stage1"""
    _v22(monkeypatch)
    r = blocks.evaluate(dict(compressor=dict(pi=16.0), turbine=dict(nt=2), shaft=dict(drive="свободная СТ")))
    chk = r["purge"]["pt_check"]
    assert chk["stage1_ok"] and chk["stage"] == 0 and chk["supply1_bar"] >= chk["need_bar"]
    assert r["purge"]["extract_pt"] == "за ступенью компрессора 1"
    assert not [x for x in r["rules"] if x["code"] == "purge_pt_stage1" and not x["ok"]]
    r6 = blocks.evaluate(dict(compressor=dict(pi=6.0), turbine=dict(nt=2), shaft=dict(drive="свободная СТ")))
    c6 = r6["purge"]["pt_check"]
    assert not c6["stage1_ok"] and c6["supply1_bar"] < c6["need_bar"]
    rule = [x for x in r6["rules"] if x["code"] == "purge_pt_stage1"][0]
    assert not rule["ok"] and not rule["hard"] and rule["soft"]
    C = normalize(dict(compressor=dict(pi=16.0), turbine=dict(nt=2), shaft=dict(drive="свободная СТ")))
    spec = EV.chain_spec(C, dict(comp=[0.85, 0.84], gg=0.88, pt=0.88), combustor.PRb(C, 1000.0), npt=2)
    ch = chain.run(spec)
    if ch["purge"]["pt_stage"] is not None and ch["purge"]["pt_stage"] < len(ch["stages"]) - 1:
        k = ch["purge"]["pt_stage"]
        assert ch["purge"]["wc_saved"] == pytest.approx(ch["purge"]["x_pt"] * sum(s["w"] for s in ch["stages"][k + 1:]))
        assert ch["wc"] == pytest.approx(sum(s["w"] for s in ch["stages"]) - ch["purge"]["wc_saved"])
    _v22(monkeypatch, purge_pt_d12=False)
    assert "pt_check" not in blocks.evaluate(dict(compressor=dict(pi=16.0), turbine=dict(nt=2),
                                                  shaft=dict(drive="свободная СТ")))["purge"]


def test_v22rv_default_model_deviation_pinned(monkeypatch):
    """F14: модель по умолчанию (продувка - отдельная статья, воздух потерян) против frame3 и gtu_cycle - отклонения закреплены:
    КПД -1,10 п. п. к frame3, работа -5,27 % (критерий сверки ±3 % - только без продувки: вопрос владельцу), к воронке -0,60 п. п.
    (воронка ранжирует без продувки). Без v2.2 - прежние -0,50 п. п. и -2,42 %"""
    _v22(monkeypatch)
    r = reference.check_frame3()
    got = [round(float(r[k]), 2) for k in ("d_eff_vs_frame3_pp", "d_w_vs_frame3_pct", "d_eff_vs_funnel_pp", "d_eff_given_vs_gtu_cycle_pp")]
    assert got == [-1.10, -5.27, -0.60, -0.66]
    _v22(monkeypatch, purge=False, rjoint=False, rjoint_hot=False, purge_lost=False, purge_cavity=False, purge_pt_d12=False)
    r0 = reference.check_frame3()
    assert [round(float(r0[k]), 2) for k in ("d_eff_vs_frame3_pp", "d_w_vs_frame3_pct")] == [-0.50, -2.42]
