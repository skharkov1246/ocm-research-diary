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


def test_err_against_heat_rate_not_printed_eff():
    """ошибка КПД - против 360 000 / удельный расход тепла (eff_pct), а не против напечатанного КПД (eff_printed_pct);
    числа придуманные (FIXTURE), разнесены, чтобы подмена поля была видна"""
    pp = dict(eff_pct=30.0, eff_printed_pct=31.0, EGT_C=500.0, W_exh=20.0)
    e = L.err(pp, dict(eta_iface_pct=31.5, EGT_C=510.0, W_exh_kg_s=20.4))
    assert e["d_eta_pp"] == pytest.approx(1.5) and e["d_eta_rel_pct"] == pytest.approx(5.0)
    assert e["d_fuel_pct"] == pytest.approx((30.0 / 31.5 - 1) * 100)
    assert e["d_EGT_K"] == pytest.approx(10.0) and e["d_W_exh_pct"] == pytest.approx(2.0)


def test_stats_sample_sd():
    import statistics
    v = [1.0, 2.0, 3.0, 4.0]
    s = L.stats(v + [None])
    assert s["n"] == 4 and s["bias"] == pytest.approx(2.5) and s["sd"] == pytest.approx(statistics.stdev(v))
    assert (s["min"], s["max"], s["max_abs"]) == (1.0, 4.0, 4.0) and s["mean_abs"] == pytest.approx(2.5)
    assert L.stats([None]) is None and L.stats([-2.0])["sd"] == 0.0


def _fake_recs():
    """записи для summarize/verdict: числа придуманные (FIXTURE); у каждой цепочки КПД Taurus 60 GS свой"""
    t60_eta = dict(cal=29.0, family=28.0, L0=31.0, L1=34.0, L1raw=33.0)
    recs = []
    for i, d in (("taurus60:GS", 5.0), ("taurus60:MD", 7.0), ("fixture:a", 1.0), ("fixture:b", 2.0), ("fixture:c", 3.0),
                 ("fixture:recup", 9.0)):
        ch = {}
        for k in L.CHAINS:
            eta = t60_eta[k] if i == "taurus60:GS" else 30.0 + d
            ch[k] = dict(status="ok", d_eta_pp=d, d_EGT_K=10 * d, d_W_exh_pct=-d / 10, eta_iface_pct=eta,
                         aux=dict(eta_c=0.885, eta_gg=0.864, eta_pt=0.884))
        recs.append(dict(passport=dict(id=i, model="FIXTURE", variant=i.split(":")[1], eff_pct=30.0, n_comp=12,
                                       recup=i.endswith("recup")), chains=ch, sens={}))
    return recs


def _fake_claim(cal=40.0, raw=41.0, **kw):
    """числа KV-3 - придуманные (FIXTURE)"""
    return dict(gg1=dict(eff_el_calibrated_pct=cal, eff_el_raw_pct=raw, eta_turb_calibrated=[0.875, 0.896], comp_axial_stages=3,
                         comp_centrifugal_eta=0.854, comp_centrifugal_eta_internal=0.816, **kw))


def test_summarize_independent_excludes_taurus60_and_recup():
    s = L.summarize(_fake_recs())
    for k in L.CHAINS:
        ind, al = s[k]["independent"], s[k]["all_simple"]
        assert ind["ids"] == ["fixture:a", "fixture:b", "fixture:c"] and al["ids"][:2] == ["taurus60:GS", "taurus60:MD"]
        assert len(al["ids"]) == 5                                  # рекуперативная точка в простой цикл не входит
        assert ind["d_eta_pp"]["bias"] == pytest.approx(2.0) and ind["d_eta_pp"]["sd"] == pytest.approx(1.0)
        assert al["d_eta_pp"]["bias"] == pytest.approx(3.6) and ind["d_EGT_K"]["bias"] == pytest.approx(20.0)


def test_verdict_like_for_like_only_same_model():
    """KV-3 'calibrated' - против Taurus 60 GS цепочки L1, 'raw' - L1raw (как market/gg_match.section); разность считается от КПД
    модели Taurus 60 GS, а не от паспорта; cal и L0 - только cross_model, в диапазон публикации не входят"""
    recs = _fake_recs()
    cl = _fake_claim()
    v = L.verdict(recs, L.summarize(recs), cl)
    c, r = v["claim"]["calibrated"], v["claim"]["raw"]
    assert (c["chain"], r["chain"]) == ("L1", "L1raw")
    assert c["like_for_like_adv_pp"] == pytest.approx(40.0 - 34.0) and r["like_for_like_adv_pp"] == pytest.approx(41.0 - 33.0)
    assert c["adv_vs_passport_pp"] == pytest.approx(10.0) and c["taurus60_gs_err_pp"] == 5.0
    assert c["tool_err_band_pp"] == [1.0, 3.0] and c["tool_err_sd_pp"] == pytest.approx(1.0)   # выборка independent
    assert c["adv_minus_worst_optimism_pp"] == pytest.approx(7.0) and c["adv_minus_worst_optimism_all_simple_pp"] == pytest.approx(3.0)
    assert c["adv_minus_bias_pp"] == pytest.approx(8.0) and c["like_for_like_above_2sd"] is True
    assert c["without_max_abs"]["dropped"] == "fixture:c" and c["without_max_abs"]["sd_pp"] == pytest.approx(0.5 ** 0.5)
    assert v["publish"]["like_for_like_range_pp"] == [pytest.approx(6.0), pytest.approx(8.0)]
    assert v["cross_model"]["cal"]["kv3_minus_taurus60_model_pp"] == [pytest.approx(11.0), pytest.approx(12.0)]
    assert v["cross_model"]["cal"]["like_for_like"] is False and set(v["cross_model"]) == {"cal", "L0"}
    assert all(v["bands"][k]["sample"] == "independent" and v["bands"][k]["n"] == 3 for k in L.CHAINS)


def test_l1_chain_uses_shifted_eta_and_converges():
    """цепочка L1 - КПД турбины eta_p (с привязкой AX_SHIFT), L1raw - eta_p_model; при φ 0,5 потери с выходной скоростью нет,
    поэтому eta_p - eta_p_model = AX_SHIFT. Вторая проверка: турбина уровня 1, посчитанная заново в найденной точке ядра,
    даёт тот же КПД (неподвижная точка итераций)"""
    import meanline_l1 as ML
    pp = _pp("taurus60:GS")
    o, raw = L.Chain("L1").solve(pp), L.Chain("L1raw").solve(pp)
    assert o["status"] == raw["status"] == "ok"
    a, ar = o["aux"], raw["aux"]
    assert a["l1_field"] == "eta_p" and ar["l1_field"] == "eta_p_model"
    assert a["eta_gg"] == pytest.approx(a["l1_gg"]["eta_p"], abs=2e-5)
    assert ar["eta_gg"] == pytest.approx(ar["l1_gg"]["eta_p_model"], abs=2e-5)
    assert a["l1_gg"]["eta_p"] - a["l1_gg"]["eta_p_model"] == pytest.approx(ML.ax_shift(), abs=1e-9)
    assert raw["eta_iface_pct"] < o["eta_iface_pct"]
    r, _ = L.Chain("L1").point(pp, o["T41_C"], o["cool"])
    assert r["wnet"] * pp["air_kg_s"] / 1e3 == pytest.approx(pp["P_shaft_kW"], rel=1e-4)
    xn, xr = L.MK.COOL_AIR[o["cool"]]
    c = L.core(pp, o["T41_C"], L.comp_etas(pp), a["eta_gg"], 0.885, xn, xr, 1)
    lt = L.l1_turbine(c["t"], pp["air_kg_s"], L.U_GG, pp["rpm"][0], pp["n_gg"])
    assert lt["eta_p"] == pytest.approx(a["eta_gg"], abs=2e-5)


def test_structure_vs_gtu_cycle_rotor_air():
    """одновальное ядро: воздух охлаждения ротора работы не даёт; gtu_cycle в той же T41 и при тех же КПД - даёт. Без воздуха
    ротора (класс N) записи совпадают (до 0,1 п. п.), с классом K - gtu_cycle выше больше чем на 0,5 п. п."""
    pp = _pp("taurus60:GS")
    n = L.Chain("L0", cool="N").solve(pp)
    k = L.Chain("L0", cool="K").solve(pp)
    sn, sk = L.structure_vs_gtu_cycle(pp, n), L.structure_vs_gtu_cycle(pp, k)
    assert sn["xr"] == 0.0 and abs(sn["d_vs_core_pp"]) < 0.1 and sn["dp_duct"] == 0.0
    assert sk["xr"] > 0 and sk["d_vs_core_pp"] > 0.5
    assert L.structure_vs_gtu_cycle(pp, dict(status="нет решения")) is None


def test_recuperator_eps_search_mercury50():
    """рекуперативная машина: степень регенерации под паспортный КПД - корень (КПД цепочки равен паспорту), КПД растёт с ε;
    недостижимая цель - «нет решения»; блок рекуператора - ε KV-3, перебор EPS_SWEEP и оба поиска"""
    pp = _pp("mercury50:GS")
    assert pp["recup"] and pp["shafts"] == "single"
    o = L.recup_eps("cal", pp, pp["eff_pct"], "eta")
    assert o["status"] == "ok" and 0.5 < o["eps"] < 0.98
    assert o["eta_iface_pct"] == pytest.approx(pp["eff_pct"], abs=0.01)
    e = [L.Chain("cal", eps=x).solve(pp) for x in (0.80, 0.90)]
    assert e[0]["eta_iface_pct"] < e[1]["eta_iface_pct"] and e[0]["EGT_C"] > e[1]["EGT_C"]
    assert L.recup_eps("cal", pp, 99.0, "eta")["status"] == "нет решения"
    b = L.recup_block("cal", pp, 0.71)
    assert b["eps_kv3"]["eps"] == 0.71 and [x["eps"] for x in b["sweep"]] == list(L.EPS_SWEEP)
    assert b["eps_for_passport_eta"]["eps"] == pytest.approx(o["eps"], abs=1e-6)
    assert "eps_for_passport_EGT" in b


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
                assert o["d_eta_pp"] == pytest.approx(o["eta_iface_pct"] - 360000.0 / pp["HR_kJ_kWh"], abs=1e-9)
                assert o["eta_iface_pct"] == pytest.approx(pp["P_kW"] / (o["Wf_kg_s"] * GC.LHV / 1e3) * 100, rel=1e-3)
                n += 1
    assert n >= 50
    v = d["verdict"]
    gs = next(r for r in d["records"] if r["passport"]["id"] == "taurus60:GS")
    for form, fld, key in L.CLAIM_CHAIN:
        c = v["claim"][form]
        assert c["chain"] == key and c["taurus60_gs_err_pp"] == gs["chains"][key]["d_eta_pp"]
        assert c["adv_vs_passport_pp"] == pytest.approx(d["claim"]["gg1"][fld] - 360000 / 11430)
        assert math.isclose(c["like_for_like_adv_pp"], d["claim"]["gg1"][fld] - gs["chains"][key]["eta_iface_pct"])
        assert isinstance(c["like_for_like_above_2sd"], bool) and isinstance(c["claimed_above_worst_optimism"], bool)
    lo, hi = v["publish"]["like_for_like_range_pp"]
    assert lo == min(c["like_for_like_adv_pp"] for c in v["claim"].values()) and lo < hi
    assert hi == max(c["like_for_like_adv_pp"] for c in v["claim"].values())
    assert all(not c["like_for_like"] for c in v["cross_model"].values())


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_results_file_summary_and_verdict_reproduce_from_records():
    """сводка и вердикт файла итога пересчитываются кодом из его же записей (без нового счёта цепочек) - совпадают"""
    d = json.load(open(RES, encoding="utf-8"))

    def same(a, b, path=""):
        """равенство вложенных словарей; числа - до 1e-12 (в файле часть сумм посчитана в numpy.float64)"""
        if isinstance(a, dict):
            assert set(a) == set(b), path
            for k in a:
                same(a[k], b[k], f"{path}/{k}")
        elif isinstance(a, (list, tuple)):
            assert len(a) == len(b), path
            for i, (x, y) in enumerate(zip(a, b)):
                same(x, y, f"{path}[{i}]")
        elif isinstance(a, float) and not isinstance(a, bool):
            assert b == pytest.approx(a, rel=1e-12, abs=1e-12), path
        else:
            assert a == b, path
    same(json.loads(json.dumps(L.summarize(d["records"]), default=float)), d["summary"])
    same(json.loads(json.dumps(L.verdict(d["records"], d["summary"], d["claim"]), default=float)), d["verdict"])


def test_conclusion_words_follow_numbers():
    """каждое «больше/меньше» вывода - из сравнения чисел; придуманные числа (FIXTURE) разведены так, что ответы разные:
    calibrated +1 - ниже всех порогов; raw +2,6 - выше 2 ско (2 и 1,41), ниже 2·√2 ско по выборке (2,83), выше без точки (2);
    остаток после наибольшего оптимизма: +2 / +2,6 по выборке (выше ско 1), −2 / −1,4 по всем точкам (ниже)"""
    recs = _fake_recs()
    cl = _fake_claim(35.0, 35.6, eff_el_gg_match_calibrated_pct=35.0, eff_el_gg_match_raw_pct=36.0)
    v = L.verdict(recs, L.summarize(recs), cl)
    c, r = v["claim"]["calibrated"], v["claim"]["raw"]
    assert (c["like_for_like_above_2sd"], c["without_max_abs"]["like_for_like_above_2sd"]) == (False, False)
    assert (r["like_for_like_above_2sd"], r["without_max_abs"]["like_for_like_above_2sd"]) == (True, True)
    assert (r["like_for_like_above_2sqrt2sd"], r["without_max_abs"]["like_for_like_above_2sqrt2sd"]) == (False, True)
    assert r["two_sqrt2_sd_pp"] == pytest.approx(2 * 2 ** 0.5) and r["without_max_abs"]["two_sqrt2_sd_pp"] == pytest.approx(2.0)
    assert c["worst_optimism_residual_above_sd"] == [True, False] and r["worst_optimism_residual_above_sd_without_max_abs"] == [True, False]
    assert c["gg_match_same_tests"] is True and r["gg_match_same_tests"] is False     # raw по gg_match 36 - выше 2·√2 ско
    t = v["conclusion"]
    assert "calibrated +1,00 — меньше 2,00 (ско 1,00, 3 точек); raw +2,60 — больше 2,00" in t[1]
    assert "raw +2,60 — меньше 2,83 (3 точек) и больше 2,00 (без FIXTURE c)" in t[3]
    assert t[4].startswith("Итог: больше двух ско") and "надёжно от нуля не отличается" in t[4]
    assert "зависит от записи модели потерь" in t[4] and "от одной точки" not in t[4]
    assert "calibrated +2,00 / −2,00 (3 / 5 точек) — больше / меньше ско по выборке (1,00)" in t[6]
    assert "дают другой ответ" in t[7]
    assert "надёжно от ошибки модели" in v["publish"]["text"] and "на 1,0…2,6 п. п. выше" in v["publish"]["text"]
    v2 = L.verdict(recs, L.summarize(recs), _fake_claim(40.0, 41.0))                  # +6 и +8 - выше всех порогов
    assert v2["conclusion"][4].startswith("Итог: это больше 2·√2 ско") and "это больше ошибки модели" in v2["publish"]["text"]
    v3 = L.verdict(recs, L.summarize(recs), _fake_claim(33.0, 32.0))                  # −1 и −1: ниже нуля
    assert "меньше двух ско" in v3["conclusion"][4] and "разность КПД KV-3 на клеммах и Taurus 60 GS" in v3["publish"]["text"]
    v4 = L.verdict(recs, L.summarize(recs), _fake_claim(36.5, 35.6))                  # +2,5 и +2,6: выше 2 ско, ниже 2·√2 ско
    assert all(v4["publish"]["like_for_like_above_2sd_without_max_abs"]) and not any(v4["publish"]["like_for_like_above_2sqrt2sd"])
    assert "надёжно от нуля не отличается" in v4["conclusion"][4] and "надёжно от ошибки модели" in v4["publish"]["text"]


# свежий счёт цепочек против записей итога: Taurus 60 GS (сравниваемая машина, одновальная, класс N) - все цепочки и все
# чувствительности; SGT-100 MD 5,7 (двухвальная, у L1 - продолжение класса K выше 1200 °C, частота СТ); Saturn 20 MD - L0
# (нагрузка ступени СТ ψ 1,3 - на наклонном участке eta_axial, у SGT-100 MD и Taurus 60 MD ψ СТ до 1,04 - на полке 0,885) и
# частоты по подписям паспорта. Числа не пересчитываются из итога, а получаются заново кодом цепочки
FRESH = ([("taurus60:GS", k) for k in L.CHAINS]
         + [("taurus60:GS", "sens:" + k) for k in ("L0_comp_minus_0.012", "L0_U_x0.9", "L1_U_x0.9", "L0_cool_K", "cal_kv3_turb",
                                                  "L1_cool_K", "L0_air_printed")]
         + [("sgt100:MD5.7", k) for k in L.CHAINS] + [("saturn20:MD", "L0"), ("saturn20:MD", "sens:L1_rpm_alt")])


# допуски свежего счёта при другой версии ПО: T41 подбирается brentq с xtol 0,01 K, и при другом пути итераций точка сдвигается
# на тысячные доли кельвина - температура и разности температур до 0,05 K, КПД до 5e-4 п. п. (замер: сдвиг скобки brentq даёт
# 0,004 K по T41 и 3e-5 п. п. по КПД), прочие числа - до 1e-4 относительно
LOOSE_ABS = {"T41_C": 0.05, "EGT_C": 0.05, "d_EGT_K": 0.05, "eta_shaft_pct": 5e-4, "eta_iface_pct": 5e-4, "d_eta_pp": 5e-4,
             "d_eta_rel_pct": 2e-3, "d_fuel_pct": 2e-3}


def _loose(d):
    """True - ПО не то, что записано в итоге (d['software']): сравнение с допусками LOOSE_ABS; иначе счёт повторяется до
    округления и сравнивается до 1e-7 (мутации цепочки сдвигают КПД на 1e-5 п. п. и больше)"""
    import cantera
    return d["software"] != "python " + sys.version.split()[0] + ", cantera " + cantera.__version__


def _close(fresh, stored, path="", loose=False):
    """равенство вложенных записей; числа - до 1e-7 (относительно и абсолютно) или, при loose, с допусками LOOSE_ABS"""
    if isinstance(stored, dict):
        assert set(fresh) == set(stored), path
        for k in stored:
            _close(fresh[k], stored[k], f"{path}/{k}", loose)
    elif isinstance(stored, list):
        assert len(fresh) == len(stored), path
        for i, (x, y) in enumerate(zip(fresh, stored)):
            _close(x, y, f"{path}[{i}]", loose)
    elif isinstance(stored, float):
        if loose:
            k = path.rsplit("/", 1)[-1]
            assert fresh == (pytest.approx(stored, abs=LOOSE_ABS[k]) if k in LOOSE_ABS else
                             pytest.approx(stored, rel=1e-4, abs=1e-9)), path
        else:
            assert fresh == pytest.approx(stored, rel=1e-7, abs=1e-7), path
    else:
        assert fresh == stored, path


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
@pytest.mark.parametrize("pid, key", FRESH)
def test_fresh_solve_matches_results_file(pid, key):
    d = json.load(open(RES, encoding="utf-8"))
    rec = next(r for r in d["records"] if r["passport"]["id"] == pid)
    pp = _pp(pid)
    _close(json.loads(json.dumps(pp, default=float)), rec["passport"], "passport")
    if key.startswith("sens:"):
        ch, p = L.sens_runs(pp)[key[5:]]
        stored = rec["sens"][key[5:]]
    else:
        ch, p = L.Chain(key), pp
        stored = rec["chains"][key]
    o = json.loads(json.dumps(ch.solve(p), default=float))
    assert o["status"] == stored["status"] == "ok"
    _close(o, stored, f"{pid}/{key}", _loose(d))


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_claim_fresh_matches_results_file():
    """числа KV-3 читаются заново из файлов рынка и совпадают с итогом; вторая запись - прямое чтение тех же полей"""
    d = json.load(open(RES, encoding="utf-8"))
    _close(json.loads(json.dumps(L.claim(), default=float)), d["claim"], "claim")
    g = d["claim"]["gg1"]
    m = os.path.join(L.GTU, "market")
    ls = json.load(open(os.path.join(m, "gg_fixed_geometry.json"), encoding="utf-8"))["local_section_match"]
    win = json.load(open(os.path.join(m, "gg_match_margin.json"), encoding="utf-8"))["winner"]["models"]
    w = json.load(open(os.path.join(m, "gg_warnings.json"), encoding="utf-8"))["models"]["calibrated"]
    assert (g["eff_el_calibrated_pct"], g["eff_el_raw_pct"]) == (ls["calibrated_design"]["eff_el_pct"], ls["raw_fixed_power"]["eff_el_pct"])
    assert (g["eff_el_gg_match_calibrated_pct"], g["eff_el_gg_match_raw_pct"]) == (win["calibrated"]["eff_el"], win["raw"]["eff_el"])
    assert g["comp_centrifugal_eta"] == w["centrifugal_eta_used"] > g["comp_centrifugal_eta_internal"] == w["centrifugal_eta_internal"]
    assert g["comp_axial_stages"] == w["axial_compressor_stages_fixed_in_matching"]


MD = os.path.join(HERE, "l1_on_oem_passports.md")


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_md_conclusion_section_is_generated_from_results():
    """раздел «Вывод для заявки KV-3» в md - ровно md_conclusion(итог): каждое предложение вывода и фраза для публикации - из
    verdict.conclusion / verdict.publish.text файла итога"""
    d = json.load(open(RES, encoding="utf-8"))
    s = open(MD, encoding="utf-8").read()
    assert s.count(L.MD_BEGIN) == 1 and s.count(L.MD_END) == 1
    sec = s[s.index(L.MD_BEGIN):s.index(L.MD_END) + len(L.MD_END)]
    assert sec == L.md_conclusion(d)
    for x in d["verdict"]["conclusion"]:
        assert f"- {x}" in sec
    assert f"«{d['verdict']['publish']['text']}»" in sec
    assert s.count("## Вывод для заявки KV-3") == 1


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_md_hand_numbers_match_results():
    """числа md вне генерируемого раздела, которые меняла эта правка: «было → стало» чувствительностей на тех же точках,
    поправка на устройство ядра, частоты Saturn 20 MD по подписям паспорта"""
    d = json.load(open(RES, encoding="utf-8"))
    s = open(MD, encoding="utf-8").read()
    P = d["summary"]["sensitivity_paired_d_eta_pp"]
    for k in ("L0_cool_K", "L0_comp_minus_0.012", "L0_U_x0.9", "L0_air_printed", "cal_kv3_turb"):
        assert f"{L._n(P[k]['base']['bias'])} → {L._n(P[k]['sens']['bias'])}" in s, k
        assert P[k]["base"]["n"] == P[k]["sens"]["n"] == len(P[k]["ids"])
    assert f"те же {len(P['L0_air_printed']['ids'])} точек" in s
    assert all(f"`{k}`) | L0, {len(P[k]['ids'])} точек" in s for k in ("L0_comp_minus_0.012", "L0_U_x0.9"))
    sh = P["cal_kv3_turb"]["shift"]
    assert f"к каждой точке {L._n(sh['min'])}…{L._n(sh['max'])}" in s
    st = d["summary"]["structure_vs_gtu_cycle"]
    assert (f"{L._n(st['L0_gtu_cycle_estimate_d_eta_pp']['bias'])} → "
            f"{L._n(st['L0_cool_K_gtu_cycle_estimate_d_eta_pp']['bias'])}") in s
    sat = next(r for r in d["records"] if r["passport"]["id"] == "saturn20:MD")
    assert sat["passport"]["rpm_src"].startswith("конфликт") and sat["passport"]["rpm_alt"] == [15000, 22300]
    a, b = (sat["sens"][f"{k}_rpm_alt"]["d_eta_pp"] for k in ("L1", "L1raw"))
    assert f"по L1 {L._n(a)} п. п. вместо {L._n(sat['chains']['L1']['d_eta_pp'])}" in s
    assert f"по L1raw {L._n(b)} вместо {L._n(sat['chains']['L1raw']['d_eta_pp'])}" in s
