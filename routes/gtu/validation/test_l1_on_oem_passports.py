"""L04: цепочка оценки концепций KV на серийных машинах (l1_on_oem_passports.py).

Запуск из корня репозитория: python3 -m pytest -q routes/gtu/validation/test_l1_on_oem_passports.py
"""
import glob
import json
import math
import os
import re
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


def test_classes_are_gtu_family_cool():
    """верх класса охлаждения цепочек - последняя T41 сетки gtu_family.COOL (копия CLASSES сверяется), доли воздуха
    make_model.COOL_AIR - те же, что в gtu_family.COOL; в итоге записаны те же классы (assumptions.classes)"""
    assert L.CLASSES == tuple((k, float(max(F.COOL[k]["T"]))) for k in ("U", "N", "K"))
    assert all(L.MK.COOL_AIR[k] == (F.COOL[k]["xn"], F.COOL[k]["xr"]) for k, _ in L.CLASSES)
    if os.path.exists(RES):
        d = json.load(open(RES, encoding="utf-8"))
        assert [tuple(x) for x in d["assumptions"]["classes"]] == list(L.CLASSES)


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


FIXTURE_POINTS = (("taurus60:GS", 5.0), ("taurus60:MD", 7.0), ("fixture:a", 1.0), ("fixture:b", 2.0), ("fixture:c", 3.0),
                  ("fixture:recup", 9.0))


def _fake_recs(points=FIXTURE_POINTS):
    """записи для summarize/verdict: числа придуманные (FIXTURE); у каждой цепочки КПД Taurus 60 GS свой; паспортный КПД всех
    точек 30 % (удельный расход тепла 12 000)"""
    t60_eta = dict(cal=29.0, family=28.0, L0=31.0, L1=34.0, L1raw=33.0)
    recs = []
    for i, d in points:
        ch = {}
        for k in L.CHAINS:
            eta = t60_eta[k] if i == "taurus60:GS" else 30.0 + d
            ch[k] = dict(status="ok", d_eta_pp=d, d_EGT_K=10 * d, d_W_exh_pct=-d / 10, eta_iface_pct=eta,
                         aux=dict(eta_c=0.885, eta_gg=0.864, eta_pt=0.884))
        recs.append(dict(passport=dict(id=i, model="FIXTURE", variant=i.split(":")[1], eff_pct=30.0, HR_kJ_kWh=12000.0, n_comp=12,
                                       recup=i.endswith("recup")), chains=ch, sens={}))
    return recs


FIXTURE_IC = dict(kind="воздух", after_axial_stage=2, n_axial=3, eps=0.75, fan_kW=12.5, dp=0.03)   # промохладитель - FIXTURE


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


# свежий счёт итога целиком: каждая машина задания (паспорт, все цепочки, все чувствительности, устройство ядра, блок
# рекуператора Mercury 50) считается заново кодом скрипта (L.run по одной машине, процессы параллельно) и сверяется с записью
# итога поле в поле. Числа не пересчитываются из итога, а получаются заново
LOOSE_ABS = {"T41_C": 0.05, "EGT_C": 0.05, "d_EGT_K": 0.05, "eta_shaft_pct": 5e-4, "eta_iface_pct": 5e-4, "d_eta_pp": 5e-4,
             "d_eta_rel_pct": 2e-3, "d_fuel_pct": 2e-3, "d_vs_core_pp": 5e-4, "eps": 2e-4, "d_at_eps_lo": 0.05,
             "d_at_eps_hi": 0.05}
# допуски свежего счёта при другой версии ПО: T41 подбирается brentq с xtol 0,01 K, степень регенерации - с xtol 1e-4, и при
# другом пути итераций точка сдвигается на тысячные доли кельвина - температура и разности температур до 0,05 K, КПД до 5e-4 п. п.
# (замер: сдвиг скобки brentq даёт 0,004 K по T41 и 3e-5 п. п. по КПД), прочие числа - до 1e-4 относительно


def _loose(d):
    """True - ПО не то, что записано в итоге (d['software']): сравнение с допусками LOOSE_ABS; иначе счёт повторяется до
    округления и сравнивается до 1e-7 (мутации цепочки сдвигают КПД на 1e-5 п. п. и больше)"""
    import cantera
    return d["software"] != "python " + sys.version.split()[0] + ", cantera " + cantera.__version__


def _close(fresh, stored, path="", loose=False):
    """равенство вложенных записей; числа - до 1e-7 (относительно и абсолютно) или, при loose, с допусками LOOSE_ABS"""
    if isinstance(stored, dict):
        assert isinstance(fresh, dict) and set(fresh) == set(stored), path
        for k in stored:
            _close(fresh[k], stored[k], f"{path}/{k}", loose)
    elif isinstance(stored, list):
        assert isinstance(fresh, list) and len(fresh) == len(stored), path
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


_FRESH = {}
MACHINE_IDS = [m["id"] for m in L.MACHINES]


def _fresh_records():
    """записи итога, посчитанные заново: L.run([id]) по каждой машине задания, до 4 процессов (около 40 с на 4 ядрах)"""
    if not _FRESH:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=min(4, os.cpu_count() or 1)) as ex:
            out = list(ex.map(L.run, [[i] for i in MACHINE_IDS]))
        for i, (pps, recs) in zip(MACHINE_IDS, out):
            assert len(recs) == 1 and recs[0]["passport"]["id"] == i
            _FRESH[i] = json.loads(json.dumps(recs[0], default=float))
    return _FRESH


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_results_file_has_every_machine_in_order():
    d = json.load(open(RES, encoding="utf-8"))
    assert [r["passport"]["id"] for r in d["records"]] == MACHINE_IDS and len(MACHINE_IDS) == 12


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
@pytest.mark.parametrize("mid", MACHINE_IDS)
def test_fresh_record_matches_results_file(mid):
    """запись машины целиком (passport, chains, sens, structure_vs_gtu_cycle; у Mercury 50 - eps_kv3, sweep, поиски ε) -
    свежий счёт совпадает с итогом; вторая запись паспорта - прямое чтение полей файла fleet/*.json"""
    d = json.load(open(RES, encoding="utf-8"))
    rec = next(r for r in d["records"] if r["passport"]["id"] == mid)
    _close(_fresh_records()[mid], rec, mid, _loose(d))
    m = next(x for x in L.MACHINES if x["id"] == mid)
    src = json.load(open(os.path.join(L.FLEET, m["file"]), encoding="utf-8"))
    r = [x for x in src["records"] if x["variant"] == m["variant"] and (m["model"] is None or x.get("model") == m["model"])]
    assert len(r) == 1
    pp = rec["passport"]
    assert (pp["P_kW"], pp["HR_kJ_kWh"], pp["PR"], pp["W_exh"], pp["EGT_C"]) == (
        r[0]["power_kW"], r[0]["heat_rate_kJ_kWh"], r[0]["PR"], r[0]["exh_flow_kg_s"], r[0]["exh_temp_C"])
    # генераторное исполнение - GS и PG (у SGT-A05 и SGT-100 генератор - PG), приводное - MD; КПД на стыке - клеммы / вал
    gen = r[0]["variant"].split()[0] in ("GS", "PG")
    assert pp["generator"] is gen and (pp["eta_gen"] < 1.0) is gen and pp["P_shaft_kW"] == pytest.approx(pp["P_kW"] / pp["eta_gen"])
    assert pp["intercooler"] is False and pp["recup"] is (mid == "mercury50:GS")


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_l1_anchor_fresh_matches_results_file():
    d = json.load(open(RES, encoding="utf-8"))
    _close(json.loads(json.dumps(L.l1_anchor(), default=float)), d["l1_anchor"], "l1_anchor", _loose(d))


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
    # промохладитель KV-3 - второе чтение из своих файлов (не через L.kv3_intercooler): номинал победителя (+0 кПа, fixed),
    # каталог блоков, геном родителя победителя
    import csv
    ic, wid = g["intercooler"], json.load(open(os.path.join(m, "gg_match_margin.json"), encoding="utf-8"))["winner"]
    rows = [r for r in csv.DictReader(open(os.path.join(m, "gg_offdesign_backpressure.csv"), encoding="utf-8"))
            if r["id"] == wid["id"] and r["added_kPa"].strip() in ("0", "0.0", "0.00") and r["control"] == "fixed"]
    assert len(rows) == 1 and (ic["eps"], ic["fan_kW"]) == (float(rows[0]["ic_eps"]), float(rows[0]["fan_kW"]))
    bl = json.load(open(os.path.join(L.GTU, "process", "blocks", "blocks_results.json"), encoding="utf-8"))
    assert ic["dp"] == bl["catalog"]["blocks"]["compressor"]["intercooler"]["dp"]
    dec = json.load(open(os.path.join(m, "k1_trade_evidence.json"), encoding="utf-8"))["source"][wid["parent"]]["decoded"]["compressor"]
    assert (ic["kind"], ic["after_axial_stage"], ic["n_axial"]) == (dec["intercool"], dec["ic_after"] + 1, dec["n_ax"])
    # архив 82 вариантов - медиана по определению (среднее двух средних при чётном n), прямое чтение fit_screen.csv
    a82 = d["claim"]["archive82"]
    v = sorted(float(r["eta_el_model_pct"]) for r in csv.DictReader(open(os.path.join(m, "fit_screen.csv"), encoding="utf-8"))
               if r.get("eta_el_model_pct", "").strip())
    k = len(v) // 2
    assert a82["n"] == len(v) and (a82["min"], a82["max"]) == (v[0], v[-1])
    assert a82["median"] == pytest.approx(v[k] if len(v) % 2 else (v[k - 1] + v[k]) / 2, abs=1e-12)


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


def _th(x):
    """целое с пробелом между тысячами, как в md («14 950»)"""
    return f"{int(round(x)):,}".replace(",", " ")


# что в md вне генерируемого раздела - не число итога: дата и номер issue, имена машин и концепций, ключи и файлы в `…`, номера
# пунктов, шифр паспорта и цитата проверяемой заявки рынка («+2…+5 п. п.» заголовка)
MD_NOT_NUMBERS = re.compile(r"`[^`]*`|\]\([^)]*\)|\bL04\b|\b\d\d\.\d\d\.\d{4}\b|#\d+|\+2…\+5 п\. п\.|(?:KV|SGT|GG1)-[\w.]+|"
                            r"Taurus 6[05]|Saturn 20|Mercury 50|\b(?:KB5S|KB7S|KB7HE)\b|\bL[01](?:raw)?\b|\bT(?:41|60)\b|"
                            r"DS20MD/1109|п\. \d\b|\b\d\. (?=\*\*)|[Уу]ров\w* [01]\b|\b(?:PG 5,1/5,4|MD 5,7)\b|\bGG1\b")


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_md_every_hand_number_from_results():
    """каждое число md вне генерируемого раздела - из итога: фразы ниже собраны из JSON и вырезаются из текста (каждая должна
    найтись); после этого в тексте не остаётся ни одного числа, кроме MD_NOT_NUMBERS"""
    d = json.load(open(RES, encoding="utf-8"))
    s = open(MD, encoding="utf-8").read()
    t = [re.sub(r"\s+", " ", s[:s.index(L.MD_BEGIN)] + "\n" + s[s.index(L.MD_END) + len(L.MD_END):])]

    def cut(x):
        assert x in t[0], x
        t[0] = t[0].replace(x, "§")
    n, R = L._n, {r["passport"]["id"]: r for r in d["records"]}
    simple = [r for r in d["records"] if not r["passport"]["recup"]]
    S, g, v, a = d["summary"], d["claim"]["gg1"], d["verdict"], d["assumptions"]
    t60, mer = R["taurus60:GS"], R["mercury50:GS"]
    pp, ch = t60["passport"], t60["chains"]
    # вопрос и метод
    adv = [v["claim"][f]["adv_vs_passport_pp"] for f in ("calibrated", "raw")]
    a82 = d["claim"]["archive82"]
    assert pp["eff_pct"] * pp["HR_kJ_kWh"] == pytest.approx(360000.0)
    cut(f"даёт {n(g['eff_el_calibrated_pct'], 2, False)} % и {n(g['eff_el_raw_pct'], 2, False)} % на клеммах")
    cut(f"паспортных {n(pp['eff_pct'], 2, False)} % Taurus 60 GS ({_th(pp['eff_pct'] * pp['HR_kJ_kWh'])} / {_th(pp['HR_kJ_kWh'])})")
    cut(f"Это {n(min(adv))}…{n(max(adv))} п. п.")
    cut(f"Архив {a82['n']} рекуперативных вариантов — {n(a82['min'], 1, False)}…{n(a82['max'], 1, False)} %, медиана "
        f"{n(a82['median'], 1, False)}")
    cut(f"прогнаны на {len(d['records'])} паспортных точках")
    k = {round(r["passport"]["W_exh"] / r["passport"]["air_kg_s"], 3) for r in d["records"]}
    assert len(k) == 1
    cut(f"выхлоп / {n(k.pop(), 3, False)}")
    ic = [r for r in d["records"] if r["passport"]["intercooler"]]
    assert not ic and g["intercooler"]["after_axial_stage"] == 2
    cut(f"Промохладителя нет ни у одной из {len(d['records'])} паспортных машин")
    xc = ch["cal"]["aux"]
    cut(f"КПД узлов и охлаждение {n(xc['xn'] * 100, 1, False)} % + {n(xc['xr'] * 100, 1, False)} %")
    cut(f"(компрессор {n(ch['family']['aux']['eta_c'], 3, False)} —")
    cut(f"{n(a['U_gg_m_s'], 0, False)} / {n(a['U_pt_m_s'], 0, False)} м/с")
    # результат по машинам и сводка
    for r in simple:
        c = [n(r["chains"][k]["d_eta_pp"]) if r["chains"][k].get("status") == "ok" else "нет решения" for k in L.CHAINS]
        nm = _oname(r["passport"])                   # у SGT-A05 в задании одно исполнение (PG) - в таблице без него
        nm = nm.removesuffix(" PG") if r["passport"]["model"].startswith("SGT-A05") else nm
        cut(f"| {nm} | {n(r['passport']['eff_pct'], 2, False)} | " + " | ".join(c) + " |")
    for k in L.CHAINS:
        i, al, e = S[k]["independent"]["d_eta_pp"], S[k]["all_simple"]["d_eta_pp"], S[k]["all_simple"]["d_EGT_K"]
        cut(f"| {k} | {i['n']} | {n(i['bias'])} | {n(i['sd'], 2, False)} | {n(i['min'])} … {n(i['max'])} | {al['n']}; {n(al['bias'])}; "
            f"{n(al['sd'], 2, False)}; {n(al['min'])} … {n(al['max'])} | {n(e['min'], 1)} … {n(e['max'], 1)} |")
    b, b2 = v["bands"]["L1"]["without_max_abs"], v["bands"]["L1raw"]["without_max_abs"]
    psi = {i: R[i]["chains"]["L0"]["aux"]["psi_gg"] for i in ("sgt100:PG5.1", "sgt100:PG5.4", "sgt100:MD5.7")}
    assert b["dropped"] == b2["dropped"] == "sgt100:MD5.7"
    cut(f"одна точка — {b['dropped_name']} (одноступенчатая турбина компрессора, ψ {n(psi['sgt100:MD5.7'], 2, False)} —")
    cut(f"L1 — {b['n']} точек, смещение {n(b['bias_pp'])}, ско {n(b['sd_pp'], 2, False)}, {n(b['band_pp'][0])} … {n(b['band_pp'][1])}; "
        f"L1raw — {n(b2['bias_pp'])}, ско {n(b2['sd_pp'], 2, False)}, {n(b2['band_pp'][0])} … {n(b2['band_pp'][1])}.")
    w = [r["chains"][k]["d_W_exh_pct"] for r in simple for k in L.CHAINS if r["chains"][k].get("status") == "ok"]
    assert max(w) < 0
    cut(f"ниже паспорта на {n(-max(w), 1, False)}…{n(-min(w), 1, False)} % у всех цепочек")
    # допущения
    P = S["sensitivity_paired_d_eta_pp"]
    xk = t60["sens"]["L0_cool_K"]["aux"]
    cut(f"всем класс K, {n(xk['xn'] * 100, 1, False)} % + {n(xk['xr'] * 100, 1, False)} % (`L0_cool_K`) | L0, "
        f"{len(P['L0_cool_K']['ids'])} точек: {n(P['L0_cool_K']['base']['bias'])} → {n(P['L0_cool_K']['sens']['bias'])}")
    st = S["structure_vs_gtu_cycle"]
    est = [st[f"{k}_gtu_cycle_estimate_d_eta_pp"]["bias"] for k in ("L0", "L0_cool_K")]
    cut(f"с поправкой на устройство ядра (ниже) {n(est[0])} → {n(est[1])} (оценка)")
    cut(f"(у Taurus 60 GS — {n(ch['L0']['aux']['eta_c'], 3, False)}, `chains.L0.aux.eta_c`) | {n(a['sens']['comp'], 3)}, поправка")
    for k, x in (("L0_comp_minus_0.012", ""), ("L0_U_x0.9", f"| ×{n(a['sens']['U'], 1, False)} ")):
        cut(f"{x}(`{k}`) | L0, {len(P[k]['ids'])} точек: {n(P[k]['base']['bias'])} → {n(P[k]['sens']['bias'])}")
    p = P["L0_air_printed"]
    cut(f"L0, те же {len(p['ids'])} точек с напечатанным расходом: {n(p['base']['bias'])} → {n(p['sens']['bias'])}")
    tk, p = g["eta_turb_calibrated"], P["cal_kv3_turb"]
    cut(f"калибровка T60: {n(xc['eta_gg'], 4, False)} / {n(xc['eta_pt'], 4, False)}")
    cut(f"КПД турбин GG1: {n(tk[0], 4, False)} / {n(tk[1], 4, False)}")
    cut(f"cal, {len(p['ids'])} точек: {n(p['base']['bias'])} → {n(p['sens']['bias'])}, к каждой точке {n(p['shift']['min'])}…"
        f"{n(p['shift']['max'])}")
    # устройство ядра
    sk = st["L0"]["single_K"]
    assert sk["ids"] == ["taurus65:GS", "sgta05:KB7HE", "sgt100:PG5.1", "sgt100:PG5.4"]
    xr = {R[i]["chains"]["L0"]["aux"]["xr"] for i in sk["ids"]}
    assert len(xr) == 1
    cut(f"одновальные класса K (воздух ротора {n(xr.pop() * 100, 1, False)} %): L0 — Taurus 65 GS, SGT-A05 KB7HE, SGT-100 PG 5,1 / 5,4 | "
        f"{n(sk['d_vs_core_pp']['min'])} … {n(sk['d_vs_core_pp']['max'])} |")
    kk = st["L0_cool_K"]["single_K"]
    cut(f"при «всем класс K» ({len(kk['ids'])} точек) | {n(kk['d_vs_core_pp']['min'])} … {n(kk['d_vs_core_pp']['max'])} |")

    def union(grp):
        x = [st[k][grp]["d_vs_core_pp"] for k in ("L0", "L1", "L1raw", "L0_cool_K") if st[k][grp]["d_vs_core_pp"]]
        return min(y["min"] for y in x), max(y["max"] for y in x)
    lo, hi = union("single_no_rotor_air")
    cut(f"без воздуха ротора (U, N) | {n(lo)} … {n(hi)} |")
    lo, hi = union("two")
    cut(f"| двухвальные | {n(lo)} … {n(hi)} |")
    lo, hi = union("single_K")
    cut(f"ниже на {n(lo, 1, False)}…{n(hi, 1, False)} п. п.")
    cut(f"— {n(est[0])} вместо {n(S['L0']['all_simple']['d_eta_pp']['bias'])}")
    eg = {round(r["passport"]["eta_gen"], 3) for r in d["records"] if r["passport"]["generator"]}
    assert len(eg) == 1
    cut(f"с редуктором {n(eg.pop(), 3, False)} у всех генераторных исполнений (паспортной пары нет ни у одной из {len(d['records'])} машин")
    cut(f"частота {_th(pp['rpm'][0])} об/мин")
    cut(f"φ {n(a['phi_t'], 1, False)} и число лопаток по Цвейфелю при удлинении {n(a['l1_zweifel_ar'], 1, False)}")
    # Saturn 20 MD
    sat = R["saturn20:MD"]["passport"]
    cut(f"печатает ГГ {_th(sat['rpm_alt'][0])} и СТ {_th(sat['rpm_alt'][1])} об/мин")
    cut(f"вращается на {_th(R['saturn20:GS']['passport']['rpm'][0])}")
    cut(f"берёт ГГ {_th(sat['rpm'][0])} / СТ {_th(sat['rpm'][1])}")
    sc = R["saturn20:MD"]
    cut(f"по L1 {n(sc['sens']['L1_rpm_alt']['d_eta_pp'])} п. п. вместо {n(sc['chains']['L1']['d_eta_pp'])}, по L1raw "
        f"{n(sc['sens']['L1raw_rpm_alt']['d_eta_pp'])} вместо {n(sc['chains']['L1raw']['d_eta_pp'])}")
    # где цепочка ломается: 1
    an, l1 = d["l1_anchor"], ch["L1"]["aux"]
    cut(f"({n(an['shift'], 4)})")
    cut(f"лопатками {n(an['H2_m'] * 1000, 0, False)}–{n(an['H3_m'] * 1000, 0, False)} мм")
    cut(f"радиальный зазор — {n(an['d_eta_tc'], 4, False)}")
    cut(f"последняя ступень {n(l1['l1_gg']['H_last'] * 1000, 0, False)} мм")
    cut(f"окружной скорости {n(a['U_gg_m_s'], 0, False)} м/с")
    cut(f"по L1 — {n(l1['eta_gg'], 3, False)}")
    cut(f"по L1raw — {n(ch['L1raw']['aux']['eta_gg'], 3, False)}, против {n(xc['eta_gg'], 3, False)} калибровки")
    fam = [[r["chains"][k]["d_eta_pp"] for r in simple if r["passport"]["id"].split(":")[0] in ("taurus60", "sgta05", "saturn20")]
           for k in ("L1", "L1raw")]
    cut(f"Отсюда {n(min(fam[0]), 1)}…{n(max(fam[0]), 1)} п. п. у Taurus 60, SGT-A05, Saturn 20 по L1 и {n(min(fam[1]), 1)}…"
        f"{n(max(fam[1]), 1)} по L1raw")
    pm = mer["chains"]["L0"]["eps_kv3"]["aux"]["psi_gg"]
    allpsi = list(psi.values()) + [pm]
    cut(f"ψ {n(min(allpsi), 1, False)}…{n(max(allpsi), 1, False)}")
    cut(f"две ступени SGT-100 PG — {n(psi['sgt100:PG5.1'], 2, False)} и {n(psi['sgt100:PG5.4'], 2, False)}, одноступенчатая турбина "
        f"компрессора SGT-100 MD — {n(psi['sgt100:MD5.7'], 2, False)}, Mercury 50 — {n(pm, 2, False)}; при {n(a['U_gg_m_s'], 0, False)} м/с")
    md = R["sgt100:MD5.7"]["chains"]
    cut(f"или {n(md['L1']['d_eta_pp'])} / {n(md['L1raw']['d_eta_pp'])} п. п.")
    # 2: рекуператор
    m = mer["chains"]
    e = [m[k]["eps_kv3"] for k in ("cal", "L0")]
    q = [m[k]["eps_for_passport_eta"] for k in ("cal", "L0")]
    assert all(m[k]["eps_kv3"]["status"] != "ok" for k in ("L1", "L1raw"))
    assert e[0]["eps"] == e[1]["eps"] == d["claim"]["kv3_eps"]["max"]
    cut(f"При ε KV-3 {n(d['claim']['kv3_eps']['max'], 4, False)}")
    cut(f"цепочка даёт {n(e[0]['eta_iface_pct'], 2, False)} % (cal) и {n(e[1]['eta_iface_pct'], 2, False)} % (L0) против "
        f"{n(mer['passport']['eff_pct'], 2, False)} % и выхлоп {n(e[0]['EGT_C'], 0, False)} / {n(e[1]['EGT_C'], 0, False)} °C против "
        f"{n(mer['passport']['EGT_C'], 0, False)} °C")
    cut(f"при ε {n(q[0]['eps'], 3, False)} (cal) и {n(q[1]['eps'], 3, False)} (L0)")
    assert {n(x["EGT_C"], 0, False) for x in q} == {n(q[0]["EGT_C"], 0, False)}
    assert {n(x["d_EGT_K"], 0, False) for x in q} == {n(q[0]["d_EGT_K"], 0, False)}
    cut(f"выхлоп тогда {n(q[0]['EGT_C'], 0, False)} °C — на {n(q[0]['d_EGT_K'], 0, False)} K выше паспорта")
    # 3: охлаждение
    l0, sK = ch["L0"], t60["sens"]["L0_cool_K"]["d_eta_pp"]
    sv = t60["structure_vs_gtu_cycle"]["L0_cool_K"]["d_vs_core_pp"]
    cut(f"в класс {l0['cool']} ({n(l0['aux']['xn'] * 100, 0, False)} % на сопловой аппарат) при T41 {n(l0['T41_C'], 0, False)} °C")
    cut(f"ошибка L0 {n(sK)} п. п. вместо {n(l0['d_eta_pp'])}")
    cut(f"сдвиг {n(sK - l0['d_eta_pp'])}. Из него {n(sv)} п. п.")
    cut(f"сдвиг около {n(sK - l0['d_eta_pp'] + sv, 1)}")
    for i in ("taurus60:MD", "saturn20:MD"):
        assert R[i]["passport"]["shafts"] == "two"
        cut(f"{_oname(R[i]['passport'])} ({n(R[i]['sens']['L0_cool_K']['d_eta_pp'] - R[i]['chains']['L0']['d_eta_pp'])})")
    p = P["L0_cool_K"]
    cut(f"смещение L0 {n(p['base']['bias'])} → {n(p['sens']['bias'])} в ядре, {n(est[0])} → {n(est[1])} при")
    sh = [P[k]["sens"]["bias"] - P[k]["base"]["bias"] for k in ("L0_comp_minus_0.012", "L0_U_x0.9")]
    cut(f"поправка КПД компрессора ({n(sh[0])}) и окружной скорости ({n(sh[1])})")
    rest = MD_NOT_NUMBERS.sub("¤", t[0])
    left = re.findall(r"[^\s§¤]*\d[^\s§¤]*", rest)
    assert not left, (left, rest)

# ------------------------------------------------------------------------------------------------------------------------------
# Независимая проверка сводки, вердикта и текста вывода. Оракул ниже пересчитывает сводку и все числа вердикта из записей итога
# своим простым кодом (statistics, свои правила выборки и порогов), не вызывая функций модуля; проверка предложений разбирает
# каждое «X больше/меньше Y», «выше», «в пределах», «(не) отличается» раздела md и фразы для публикации и сверяет их с числами
# оракула. Правило вывода (запись задания L04): разность «KV-3 минус Taurus 60 GS» той же моделью (calibrated - L1, raw - L1raw)
# против двух ско ошибки модели на паспортах выборки без Taurus 60 GS и MD и той же выборки без точки с наибольшей по модулю
# ошибкой; против 2·√2 ско - разность двух независимых ошибок модели.
O_CHAINS = ("cal", "family", "L0", "L1", "L1raw")
O_FORMS = (("calibrated", "eff_el_calibrated_pct", "eff_el_gg_match_calibrated_pct", "L1"),
           ("raw", "eff_el_raw_pct", "eff_el_gg_match_raw_pct", "L1raw"))
O_ORD = {1: "первой", 2: "второй", 3: "третьей", 4: "четвёртой"}
O_SENS = ("L0_comp_minus_0.012", "L0_U_x0.9", "L1_U_x0.9", "L0_cool_K", "L1_cool_K", "L0_air_printed", "cal_kv3_turb")   # задание L04
SQ2 = math.sqrt(2.0)


def _ost(v):
    import statistics
    v = [x for x in v if x is not None]
    if not v:
        return None
    return dict(n=len(v), bias=statistics.fmean(v), mean_abs=statistics.fmean(abs(x) for x in v), max_abs=max(abs(x) for x in v),
                min=min(v), max=max(v), sd=statistics.stdev(v) if len(v) > 1 else 0.0)


def _oname(pp):
    """короткое имя машины: модель без пояснения в скобках и исполнение без «MW», с десятичной запятой («SGT-100 MD 5,7»)"""
    return pp["model"].split(" (")[0] + " " + pp["variant"].replace(" MW", "").replace(".", ",")


def _oracle(recs, cl):
    byid = {r["passport"]["id"]: r for r in recs}
    simple = [r for r in recs if not r["passport"]["recup"]]

    def ok(r, k):
        return r["chains"][k].get("status") == "ok"
    S = {}
    for k in O_CHAINS:
        al = [r for r in simple if ok(r, k)]
        ind = [r for r in al if r["passport"]["id"] not in ("taurus60:GS", "taurus60:MD")]
        S[k] = {name: dict(ids=[r["passport"]["id"] for r in rs],
                           **{f: _ost([r["chains"][k][f] for r in rs]) for f in ("d_eta_pp", "d_EGT_K", "d_W_exh_pct")})
                for name, rs in (("all_simple", al), ("independent", ind))}
    # чувствительности задания (O_SENS); основная цепочка - начало ключа
    sens, paired = {}, {}
    for k in O_SENS:
        base = k.split("_")[0]
        sens[k] = _ost([r["sens"][k]["d_eta_pp"] for r in simple if r["sens"].get(k, {}).get("status") == "ok"])
        both = [r for r in simple if r["sens"].get(k, {}).get("status") == "ok" and ok(r, base)]
        a = [r["chains"][base]["d_eta_pp"] for r in both]
        b = [r["sens"][k]["d_eta_pp"] for r in both]
        paired[k] = dict(base_chain=base, ids=[r["passport"]["id"] for r in both], base=_ost(a), sens=_ost(b),
                         shift=_ost([y - x for x, y in zip(a, b)]))
    S["sensitivity_L0_L1_d_eta_pp"], S["sensitivity_paired_d_eta_pp"] = sens, paired
    st = {}
    for k in ("L0", "L1", "L1raw", "L0_cool_K"):
        vals = [(r["passport"]["id"], r["structure_vs_gtu_cycle"][k]) for r in simple if (r.get("structure_vs_gtu_cycle") or {}).get(k)]
        grp = dict(single_K=[(i, v) for i, v in vals if v["shafts"] == "single" and v["xr"] > 0],
                   single_no_rotor_air=[(i, v) for i, v in vals if v["shafts"] == "single" and v["xr"] == 0],
                   two=[(i, v) for i, v in vals if v["shafts"] == "two"])
        st[k] = {g: dict(d_vs_core_pp=_ost([v["d_vs_core_pp"] for _, v in x]), ids=[i for i, _ in x]) for g, x in grp.items()}
    st["L0_cool_K_gtu_cycle_estimate_d_eta_pp"] = _ost(
        [r["sens"]["L0_cool_K"]["d_eta_pp"] + r["structure_vs_gtu_cycle"]["L0_cool_K"]["d_vs_core_pp"] for r in simple
         if r["sens"].get("L0_cool_K", {}).get("status") == "ok" and (r.get("structure_vs_gtu_cycle") or {}).get("L0_cool_K")])
    for k in ("L0", "L1", "L1raw"):
        st[f"{k}_gtu_cycle_estimate_d_eta_pp"] = _ost(
            [r["chains"][k]["d_eta_pp"] + r["structure_vs_gtu_cycle"][k]["d_vs_core_pp"] for r in simple
             if (r.get("structure_vs_gtu_cycle") or {}).get(k)])
    S["structure_vs_gtu_cycle"] = st
    # вердикт
    t60 = byid["taurus60:GS"]
    gs_pass = 360000.0 / t60["passport"]["HR_kJ_kWh"]
    bands = {}
    for k in O_CHAINS:
        ind, al = S[k]["independent"], S[k]["all_simple"]
        d = {i: byid[i]["chains"][k]["d_eta_pp"] for i in ind["ids"]}
        worst = None
        for i in ind["ids"]:                      # наибольшая по модулю ошибка (первая из равных)
            if worst is None or abs(d[i]) > abs(d[worst]):
                worst = i
        s1 = _ost([d[i] for i in ind["ids"] if i != worst])
        s, a = ind["d_eta_pp"], al["d_eta_pp"]
        c = t60["chains"][k]
        bands[k] = dict(sample="independent", n=s["n"], band_pp=[s["min"], s["max"]], bias_pp=s["bias"], sd_pp=s["sd"],
                        max_abs_pp=s["max_abs"], ids=ind["ids"],
                        all_simple=dict(n=a["n"], band_pp=[a["min"], a["max"]], bias_pp=a["bias"], sd_pp=a["sd"]),
                        without_max_abs=dict(dropped=worst, dropped_name=_oname(byid[worst]["passport"]), n=s1["n"],
                                             band_pp=[s1["min"], s1["max"]], bias_pp=s1["bias"], sd_pp=s1["sd"]),
                        taurus60_gs_model_pct=c.get("eta_iface_pct"), taurus60_gs_err_pp=c.get("d_eta_pp"))
    claim = {}
    for form, f, fm, k in O_FORMS:
        kv, c, b = cl["gg1"][f], t60["chains"][k], bands[k]
        w = b["without_max_abs"]
        sd, sd1 = b["sd_pp"], w["sd_pp"]
        adv, like = kv - gs_pass, kv - c["eta_iface_pct"]
        res7, res_all = adv - b["band_pp"][1], adv - b["all_simple"]["band_pp"][1]

        def flags(x):
            return [x > 2 * sd, x > 2 * sd1, x > 2 * SQ2 * sd, x > 2 * SQ2 * sd1]
        kvm = cl["gg1"].get(fm)
        likem = None if kvm is None else kvm - c["eta_iface_pct"]
        fl = flags(like)
        claim[form] = dict(
            kv3_pct=kv, kv3_src=f"claim.gg1.{f}", chain=k, taurus60_gs_passport_pct=gs_pass,
            taurus60_gs_model_pct=c["eta_iface_pct"], taurus60_gs_err_pp=c["d_eta_pp"], adv_vs_passport_pp=adv,
            like_for_like_adv_pp=like, tool_err_band_pp=b["band_pp"], tool_err_bias_pp=b["bias_pp"], tool_err_sd_pp=sd,
            tool_err_n=b["n"], tool_err_n_all_simple=b["all_simple"]["n"], adv_minus_worst_optimism_pp=res7,
            adv_minus_worst_optimism_all_simple_pp=res_all, claimed_above_worst_optimism=res7 > 0,
            worst_optimism_residual_above_sd=[res7 > sd, res_all > sd],
            worst_optimism_residual_above_sd_without_max_abs=[res7 > sd1, res_all > sd1],
            adv_minus_bias_pp=adv - b["bias_pp"], two_sd_pp=2 * sd, two_sqrt2_sd_pp=2 * SQ2 * sd,
            like_for_like_above_2sd=fl[0], like_for_like_above_2sqrt2sd=fl[2],
            without_max_abs=dict(dropped=w["dropped"], dropped_name=w["dropped_name"], n=w["n"], sd_pp=sd1,
                                 adv_minus_bias_pp=adv - w["bias_pp"], two_sd_pp=2 * sd1, two_sqrt2_sd_pp=2 * SQ2 * sd1,
                                 like_for_like_above_2sd=fl[1], like_for_like_above_2sqrt2sd=fl[3]),
            kv3_gg_match_pct=kvm, like_for_like_gg_match_pp=likem,
            gg_match_same_tests=None if likem is None else flags(likem) == fl)
    cross = {k: dict(taurus60_gs_model_pct=t60["chains"][k]["eta_iface_pct"], taurus60_gs_err_pp=t60["chains"][k]["d_eta_pp"],
                     kv3_minus_taurus60_model_pp=[cl["gg1"][f] - t60["chains"][k]["eta_iface_pct"] for _, f, _, _ in O_FORMS],
                     like_for_like=False) for k in ("cal", "L0")}
    likes = [claim[f]["like_for_like_adv_pp"] for f, _, _, _ in O_FORMS]
    ic_pass = [_oname(r["passport"]) for r in recs if r["passport"].get("intercooler")]
    publish = dict(like_for_like_range_pp=[min(likes), max(likes)],
                   like_for_like_above_2sd_any=any(claim[f]["like_for_like_above_2sd"] for f in claim),
                   like_for_like_above_2sd_without_max_abs=[claim[f]["without_max_abs"]["like_for_like_above_2sd"] for f in claim],
                   like_for_like_above_2sqrt2sd=[claim[f]["like_for_like_above_2sqrt2sd"] for f in claim],
                   like_for_like_above_2sqrt2sd_without_max_abs=[claim[f]["without_max_abs"]["like_for_like_above_2sqrt2sd"]
                                                                  for f in claim],
                   intercooler_unchecked=bool(cl["gg1"].get("intercooler")) and not ic_pass, passports_with_intercooler=ic_pass,
                   n_passports=len(recs))
    return dict(summary=S, bands=bands, claim=claim, cross=cross, publish=publish, t60=t60, cl=cl)


def _eq(a, b, path=""):
    """a - оракул, b - итог: те же ключи, числа до 1e-9, остальное - равенство"""
    if isinstance(a, dict):
        assert isinstance(b, dict) and set(a) == set(b), (path, sorted(set(a) ^ set(b or {})))
        for k in a:
            _eq(a[k], b[k], f"{path}/{k}")
    elif isinstance(a, (list, tuple)):
        assert isinstance(b, (list, tuple)) and len(a) == len(b), path
        for i, (x, y) in enumerate(zip(a, b)):
            _eq(x, y, f"{path}[{i}]")
    elif isinstance(a, float):
        assert b == pytest.approx(a, rel=1e-9, abs=1e-9), path
    else:
        assert a == b, path


def _check_verdict_fields(O, v, summ):
    """числа и флаги вердикта и сводки - против оракула"""
    for k in O_CHAINS:
        _eq(O["summary"][k], summ[k], f"summary/{k}")
    for k in ("sensitivity_L0_L1_d_eta_pp", "sensitivity_paired_d_eta_pp", "structure_vs_gtu_cycle"):
        _eq(O["summary"][k], summ[k], f"summary/{k}")
    _eq(O["bands"], v["bands"], "verdict/bands")
    _eq(O["claim"], v["claim"], "verdict/claim")
    _eq(O["cross"], v["cross_model"], "verdict/cross_model")
    for k, x in O["publish"].items():
        _eq(x, v["publish"][k], f"verdict/publish/{k}")


NUM = r"[+−]?\d+(?:,\d+)?"
WORDS = re.compile(r"\b(?:больше|меньше|выше|ниже|в пределах|отличается)\b")


def _x(s):
    return float(s.replace("−", "-").replace(",", "."))


def _near(s, x, what=""):
    """число текста s - округление x до стольких знаков, сколько напечатано"""
    d = len(s.split(",")[1]) if "," in s else 0
    assert abs(_x(s) - x) <= 0.5 * 10 ** -d + 1e-9, (what, s, x)


def _cmp(word, x, y, what=""):
    """«больше»/«меньше» (и «выше»/«ниже») - верно для чисел x, y"""
    assert x != y, what
    assert (word in ("больше", "выше")) == (x > y), (what, word, x, y)


class _Text:
    """строка текста; take() - найти выражение, вернуть совпадение и вырезать его (проверенная часть); rest() - что осталось"""

    def __init__(self, s):
        self.s = s

    def take(self, rx, what=""):
        m = re.search(rx, self.s)
        assert m, (what, rx, self.s)
        self.s = self.s[:m.start()] + "§" + self.s[m.end():]
        return m

    def done(self, what=""):
        w = WORDS.findall(self.s)
        assert not w, (what, w, self.s)


def _check_comp(t, O):
    """компрессор KV-3 и Taurus 60 GS во фразе (scope и публикация): числа - из claim.gg1 и записи Taurus 60 GS"""
    g, t60 = O["cl"]["gg1"], O["t60"]
    assert int(t.take(r"у KV-3 — осевые ступени \((\d+)\)").group(1)) == g["comp_axial_stages"]
    ic = g.get("intercooler")
    if ic:
        m = t.take(r"§, промохладитель воздух-воздух после (\w+) из них и центробежная")
        assert ic["kind"] == "воздух" and m.group(1) == O_ORD[ic["after_axial_stage"]]
    else:
        assert "промохладитель" not in t.s.split("уровня 1 с политропным")[0]
    m = t.take(rf"ступень уровня 1 с политропным КПД ({NUM}) \(по внутренней модели ({NUM})\)")
    _near(m.group(1), g["comp_centrifugal_eta"]), _near(m.group(2), g["comp_centrifugal_eta_internal"])
    m = t.take(rf"у Taurus 60 GS — осевые ступени \((\d+)\) по формуле уровня 0 с КПД ({NUM})")
    assert int(m.group(1)) == t60["passport"]["n_comp"]
    _near(m.group(2), t60["chains"]["L1"]["aux"]["eta_c"])


def _category(O):
    """какое утверждение вывода верно: «отличается» (выше 2·√2 ско во всех проверках), «в пределах» (ниже двух ско во всех
    проверках) или «надёжно не отличается» (остальное)"""
    c = O["claim"]
    a22 = all(c[f]["like_for_like_above_2sqrt2sd"] and c[f]["without_max_abs"]["like_for_like_above_2sqrt2sd"] for f in c)
    any2 = any(c[f]["like_for_like_above_2sd"] or c[f]["without_max_abs"]["like_for_like_above_2sd"] for f in c)
    return "differs" if a22 else ("mixed" if any2 else "within")


def _check_publish(text, O):
    t = _Text(text)
    lo, hi = O["publish"]["like_for_like_range_pp"]
    if t.s.startswith("По нашей модели уровня 1 КПД KV-3 на клеммах на "):
        m = t.take(rf"^По нашей модели уровня 1 КПД KV-3 на клеммах на ({NUM})…({NUM}) п\. п\. выше, чем у Taurus 60 GS, посчитанного "
                   r"той же моделью турбин и тем же ядром цикла \(оценка\); ")
        assert lo > 0
        _near(m.group(1), lo), _near(m.group(2), hi)
    else:
        m = t.take(rf"^По нашей модели уровня 1 разность КПД KV-3 на клеммах и Taurus 60 GS, посчитанного той же моделью турбин и тем "
                   rf"же ядром цикла, — ({NUM})…({NUM}) п\. п\. \(оценка\); ")
        assert lo <= 0
        _near(m.group(1), lo), _near(m.group(2), hi)
    _check_comp(t, O)
    cat = _category(O)
    phr = {"differs": "; это больше ошибки модели на паспортах серийных машин;",
           "mixed": "; надёжно от ошибки модели на паспортах серийных машин это не отличается;",
           "within": "; это в пределах ошибки модели на паспортах серийных машин;"}
    assert [k for k, p in phr.items() if p in t.s] == [cat], (cat, text)
    t.take(re.escape(phr[cat]))
    if O["publish"]["intercooler_unchecked"]:
        m = t.take(r"§ рекуперативная часть и промохладитель на серийной машине не проверены: промохладителя нет ни у одной из "
                   r"(\d+) паспортных машин$")
        assert int(m.group(1)) == O["publish"]["n_passports"] and not O["publish"]["passports_with_intercooler"]
    else:
        t.take(r"§ рекуперативная часть на серийной машине не проверена$")
    t.done("publish")


def _check_section(sec, O):
    """раздел md «Вывод для заявки KV-3»: таблица, пункты, фраза для публикации, «не публиковать» - против оракула"""
    c, forms = O["claim"], [f for f, _, _, _ in O_FORMS]
    lines = sec.split("\n")
    # таблица
    rows = [l for l in lines if l.startswith("| calibrated ") or l.startswith("| raw ")]
    assert len(rows) == len(forms)
    for f, l in zip(forms, rows):
        r, w = c[f], c[f]["without_max_abs"]
        m = re.fullmatch(rf"\| {f} ({NUM}) \| (\w+) \| ({NUM}) / ({NUM}) \| ({NUM}) \| ({NUM}) \| ({NUM}) \((\d+); без (.+?) — ({NUM}), "
                         rf"(\d+)\) \| ({NUM}) / ({NUM}) \(({NUM}) / ({NUM})\) \| ({NUM}) / ({NUM}) \|", l)
        assert m, l
        g = m.groups()
        assert g[1] == r["chain"] and int(g[7]) == r["tool_err_n"] and g[8] == w["dropped_name"] and int(g[10]) == w["n"]
        for s, x in zip(g[:1] + g[2:7] + (g[9],) + g[11:], (r["kv3_pct"], r["taurus60_gs_model_pct"], r["taurus60_gs_passport_pct"],
                                                             r["taurus60_gs_err_pp"], r["like_for_like_adv_pp"], r["tool_err_sd_pp"],
                                                             w["sd_pp"], r["two_sd_pp"], r["two_sqrt2_sd_pp"], w["two_sd_pp"],
                                                             w["two_sqrt2_sd_pp"], r["adv_minus_worst_optimism_pp"],
                                                             r["adv_minus_worst_optimism_all_simple_pp"])):
            _near(s, x, l)
    bullets = [l[2:] for l in lines if l.startswith("- ")]
    seen = []
    for b in bullets:
        t = _Text(b)
        if b.startswith("Разность КПД KV-3 и Taurus 60 GS той же моделью"):
            for f in forms:
                m = t.take(rf"\b{f} \((\w+)\) ({NUM})")
                assert m.group(1) == c[f]["chain"]
                _near(m.group(2), c[f]["like_for_like_adv_pp"])
            seen.append("like")
        elif b.startswith("Порог «две ско ошибки модели» на паспортах выборки independent"):
            for f in forms:
                m = t.take(rf"\b{f} ({NUM}) — (больше|меньше) ({NUM}) \(ско ({NUM}), (\d+) точек\)")
                _near(m.group(1), c[f]["like_for_like_adv_pp"]), _near(m.group(3), c[f]["two_sd_pp"])
                _near(m.group(4), c[f]["tool_err_sd_pp"])
                assert int(m.group(5)) == c[f]["tool_err_n"]
                _cmp(m.group(2), c[f]["like_for_like_adv_pp"], c[f]["two_sd_pp"], b)
            seen.append("2sd")
        elif b.startswith("Без точки с наибольшей ошибкой"):
            for f in forms:
                w = c[f]["without_max_abs"]
                m = t.take(rf"\b{f} ({NUM}) — (больше|меньше) ({NUM}) \(без (.+?): ско ({NUM}), (\d+) точек\)")
                _near(m.group(1), c[f]["like_for_like_adv_pp"]), _near(m.group(3), w["two_sd_pp"]), _near(m.group(5), w["sd_pp"])
                assert m.group(4) == w["dropped_name"] and int(m.group(6)) == w["n"]
                _cmp(m.group(2), c[f]["like_for_like_adv_pp"], w["two_sd_pp"], b)
            seen.append("2sd1")
        elif b.startswith("В разности «KV-3 минус Taurus 60 GS» две ошибки модели"):
            t.take(r"ско разности в √2 раз больше")                       # √2·σ - ско разности двух независимых ошибок
            for f in forms:
                w = c[f]["without_max_abs"]
                m = t.take(rf"\b{f} ({NUM}) — (больше|меньше) ({NUM}) \((\d+) точек\) и (больше|меньше) ({NUM}) \(без (.+?)\)")
                _near(m.group(1), c[f]["like_for_like_adv_pp"]), _near(m.group(3), c[f]["two_sqrt2_sd_pp"])
                _near(m.group(6), w["two_sqrt2_sd_pp"])
                assert int(m.group(4)) == c[f]["tool_err_n"] and m.group(7) == w["dropped_name"]
                _cmp(m.group(2), c[f]["like_for_like_adv_pp"], c[f]["two_sqrt2_sd_pp"], b)
                _cmp(m.group(5), c[f]["like_for_like_adv_pp"], w["two_sqrt2_sd_pp"], b)
            seen.append("2sq2")
        elif b.startswith("Итог: "):
            above = [c[f]["like_for_like_above_2sd"] for f in forms]
            above1 = [c[f]["without_max_abs"]["like_for_like_above_2sd"] for f in forms]
            a22 = [c[f]["like_for_like_above_2sqrt2sd"] for f in forms]
            a22_1 = [c[f]["without_max_abs"]["like_for_like_above_2sqrt2sd"] for f in forms]
            cat = _category(O)
            yn = {"да": True, "нет": False}
            if b.startswith("Итог: это больше 2·√2 ско"):
                assert cat == "differs"
                t.take(r"^Итог: это больше 2·√2 ско ошибки модели на паспортах серийных машин во всех проверках — преимущество от "
                       r"нуля отличается")
            elif b.startswith("Итог: больше двух ско"):
                assert cat == "mixed"
                m = t.take(r"^Итог: больше двух ско ошибки модели на паспортах \(выборка independent / без точки с наибольшей "
                           r"ошибкой\): (.+?); больше 2·√2 ско \(разность двух ошибок модели\): (.+?) — надёжно от нуля не отличается")
                for lst, x, y in ((m.group(1), above, above1), (m.group(2), a22, a22_1)):
                    got = re.findall(r"(\w+) — (да|нет) / (да|нет)", lst)
                    assert [(f, yn[p], yn[q]) for f, p, q in got] == list(zip(forms, x, y)), (lst, x, y)
            elif b.startswith("Итог: это меньше двух ско"):
                assert cat == "within"
                t.take(r"^Итог: это меньше двух ско ошибки модели на паспортах серийных машин — преимущество расчётом не "
                       r"подтверждено и не опровергнуто")
            else:
                raise AssertionError(b)
            dep_point = any(p != q for p, q in zip(above, above1))
            dep_rec = len(set(above)) > 1 or len(set(above1)) > 1
            m = re.search(r"; ответ по двум ско зависит (.+)\.$", t.s)
            if dep_point or dep_rec:
                assert m, (b, dep_point, dep_rec)
                names = ", ".join(sorted({c[f]["without_max_abs"]["dropped_name"] for f in forms}))
                assert (f"от одной точки ({names})" in m.group(1)) == dep_point, (b, dep_point)
                assert ("от записи модели потерь (calibrated или raw)" in m.group(1)) == dep_rec, (b, dep_rec)
                t.take(r"; ответ по двум ско зависит .+\.$")
            else:
                assert m is None and t.s.endswith("§."), b
            seen.append("itog")
        elif b.startswith("Заявка против паспорта"):
            for f in forms:
                _near(t.take(rf"\b{f} ({NUM})").group(1), c[f]["adv_vs_passport_pp"])
                _near(t.take(rf"({NUM}) \({c[f]['chain']}\)").group(1), c[f]["taurus60_gs_err_pp"])
            seen.append("adv")
        elif b.startswith("За вычетом наибольшего оптимизма модели"):
            pair = r"(обе (?:больше|меньше)|(?:больше|меньше) / (?:больше|меньше))"
            for f in forms:
                r, w = c[f], c[f]["without_max_abs"]
                m = t.take(rf"\b{f} ({NUM}) / ({NUM}) \((\d+) / (\d+) точек\) — {pair} ско по выборке \(({NUM})\) и {pair} ско без "
                           rf"(.+?) \(({NUM})\)")
                g = m.groups()        # остаток по выборке, по всем точкам, n, n всех, слова, ско, слова, без какой точки, ско без неё
                res = (r["adv_minus_worst_optimism_pp"], r["adv_minus_worst_optimism_all_simple_pp"])
                _near(g[0], res[0]), _near(g[1], res[1]), _near(g[5], r["tool_err_sd_pp"]), _near(g[8], w["sd_pp"])
                assert (int(g[2]), int(g[3]), g[7]) == (r["tool_err_n"], r["tool_err_n_all_simple"], w["dropped_name"])
                for words, thr in ((g[4], r["tool_err_sd_pp"]), (g[6], w["sd_pp"])):
                    ws = [words[4:]] * 2 if words.startswith("обе ") else words.split(" / ")
                    for word, x in zip(ws, res):
                        _cmp(word, x, thr, b)
            seen.append("resid")
        elif b.startswith("Сверка записи чисел KV-3"):
            gm = [f for f in forms if c[f]["kv3_gg_match_pct"] is not None]
            for f in gm:
                m = t.take(rf"\b{f} ({NUM}) \(gg_fixed_geometry\.json\) и ({NUM}) \(gg_match_margin\.json\), разность той же моделью "
                           rf"({NUM}) и ({NUM})")
                for s, x in zip(m.groups(), (c[f]["kv3_pct"], c[f]["kv3_gg_match_pct"], c[f]["like_for_like_adv_pp"],
                                             c[f]["like_for_like_gg_match_pp"])):
                    _near(s, x, b)
            same = all(c[f]["gg_match_same_tests"] for f in gm)
            t.take(" — проверки двух и 2·√2 ско дают " + ("тот же" if same else "другой") + r" ответ\.$")
            seen.append("ggm")
        elif b.startswith("Разности KV-3 с Taurus 60 GS по"):
            for k, x in O["cross"].items():
                m = t.take(rf"\b{k} \(({NUM})…({NUM})\)")
                _near(m.group(1), min(x["kv3_minus_taurus60_model_pp"])), _near(m.group(2), max(x["kv3_minus_taurus60_model_pp"]))
            for k in O["cross"]:
                m = t.take(rf"\b{k} ({NUM})…({NUM})")
                _near(m.group(1), O["bands"][k]["band_pp"][0]), _near(m.group(2), O["bands"][k]["band_pp"][1])
            seen.append("cross")
        elif b.startswith("Часть преимущества — допущения KV-3"):
            sh = O["summary"]["sensitivity_paired_d_eta_pp"]["cal_kv3_turb"]["shift"]
            tk, ca = O["cl"]["gg1"]["eta_turb_calibrated"], O["t60"]["chains"]["cal"]["aux"]
            m = t.take(rf"GG1 ({NUM}) / ({NUM}) против калибровки T60 ({NUM}) / ({NUM}) \(ГГ / СТ\); у цепочки cal на серийных точках "
                       rf"это ({NUM})…({NUM}) п\. п\.")
            for s, x in zip(m.groups(), (tk[0], tk[1], ca["eta_gg"], ca["eta_pt"], sh["min"], sh["max"])):
                _near(s, x, b)
            seen.append("part")
        elif b.startswith("Одна модель турбин"):
            _check_comp(t, O)
            ic = O["cl"]["gg1"].get("intercooler")
            if ic:
                m = t.take(rf"промохладитель KV-3: эффективность ({NUM}), потеря полного давления ({NUM}) %, вентилятор ({NUM}) кВт "
                           r"\(claim\.gg1\.intercooler\), промохладителя нет ни у одной из (\d+) паспортных машин — этот блок "
                           r"паспортами не проверен")
                _near(m.group(1), ic["eps"]), _near(m.group(2), ic["dp"] * 100), _near(m.group(3), ic["fan_kW"])
                assert int(m.group(4)) == O["publish"]["n_passports"] and not O["publish"]["passports_with_intercooler"]
            seen.append("scope")
        else:
            raise AssertionError(f"непроверяемое предложение вывода: {b}")
        t.done(b)
    need = ["like", "2sd", "2sd1", "2sq2", "itog", "adv", "resid", "cross", "scope"]
    assert [x for x in seen if x in need] == need, seen
    # фраза для публикации и «не публиковать»
    pub = [l for l in lines if l.startswith("**Публиковать:** «")]
    assert len(pub) == 1 and pub[0].endswith("».")
    _check_publish(pub[0][len("**Публиковать:** «"):-2], O)
    nop = [l for l in lines if l.startswith("Не публиковать")]
    assert len(nop) == 1
    t = _Text(nop[0])
    adv = [c[f]["adv_vs_passport_pp"] for f in forms]
    m = t.take(rf"«\+(\d+) п\. п\.» \(заявка против паспорта, ({NUM})…({NUM})\)")
    _near(m.group(1), sum(adv) / len(adv)), _near(m.group(2), min(adv)), _near(m.group(3), max(adv))
    _near(t.take(rf"верхняя граница прежней формулировки \(({NUM})\)").group(1), max(O["cross"]["cal"]["kv3_minus_taurus60_model_pp"]))
    t.done(nop[0])
    assert " - " not in sec                          # тире - «—», не дефис


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_oracle_summary_and_verdict_match_results_file():
    """сводка и вердикт итога - против оракула, посчитанного из записей итога своим кодом"""
    d = json.load(open(RES, encoding="utf-8"))
    O = _oracle(d["records"], d["claim"])
    _check_verdict_fields(O, d["verdict"], d["summary"])
    simple = [r for r in d["records"] if not r["passport"]["recup"]]
    assert {k for r in simple for k in r["sens"] if not k.endswith("_rpm_alt")} == set(O_SENS)


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_md_conclusion_sentences_hold_for_numbers():
    """каждое предложение раздела вывода md и фраза для публикации верны для чисел оракула"""
    d = json.load(open(RES, encoding="utf-8"))
    s = open(MD, encoding="utf-8").read()
    sec = s[s.index(L.MD_BEGIN):s.index(L.MD_END)]
    O = _oracle(d["records"], d["claim"])
    _check_section(sec, O)
    _check_publish(d["verdict"]["publish"]["text"], O)
    assert f"«{d['verdict']['publish']['text']}»" in sec


def _fixture_md(recs, cl):
    summ = L.summarize(recs)
    v = json.loads(json.dumps(L.verdict(recs, summ, cl), default=float))
    return summ, v, L.md_conclusion(dict(verdict=v))


# FIXTURE: независимая выборка a +1, b +2, c +3, d −6 - точка с наибольшей по модулю ошибкой (d, −6) не та, что с наибольшей со
# знаком (c, +3); ско 4,08 (2 ско 8,16), без d - 1,00 (2 ско 2,00); raw +2,6 - между ними (как +2,65 итога между 2,10 и 6,25)
FIXTURE_OUTLIER = FIXTURE_POINTS + (("fixture:d", -6.0),)


@pytest.mark.parametrize("cal, raw, ic", [(35.0, 35.6, True), (35.0, 35.6, False), (40.0, 41.0, True), (33.0, 32.0, True),
                                          (36.5, 35.6, True), (34.5, 34.4, True)])
@pytest.mark.parametrize("points", [FIXTURE_POINTS, FIXTURE_OUTLIER], ids=["fixture", "fixture_outlier"])
def test_fixture_verdict_and_text_against_oracle(points, cal, raw, ic):
    """модуль на придуманных записях (FIXTURE): числа и флаги вердикта - как у оракула; каждое предложение md - верно"""
    recs = _fake_recs(points)
    kw = dict(eff_el_gg_match_calibrated_pct=cal, eff_el_gg_match_raw_pct=raw + 0.4)
    if ic:
        kw["intercooler"] = FIXTURE_IC
    cl = _fake_claim(cal, raw, **kw)
    summ, v, sec = _fixture_md(recs, cl)
    O = _oracle(recs, cl)
    _check_verdict_fields(O, v, json.loads(json.dumps(summ, default=float)))
    _check_section(sec, O)


def test_fixture_outlier_signed_and_abs_worst_differ():
    """точка с наибольшей по модулю ошибкой - fixture:d (−6), а не fixture:c (+3, наибольшая со знаком); raw +2,6 между 2 ско без
    точки (2,00) и 2 ско (8,16): пункт «Без точки…» говорит «больше 2,00», ответ зависит от одной точки и от записи модели потерь"""
    recs = _fake_recs(FIXTURE_OUTLIER)
    cl = _fake_claim(35.0, 35.6, intercooler=FIXTURE_IC)
    summ, v, sec = _fixture_md(recs, cl)
    r, c = v["claim"]["raw"], v["claim"]["calibrated"]
    assert v["bands"]["L1"]["without_max_abs"]["dropped"] == "fixture:d" and r["without_max_abs"]["sd_pp"] == pytest.approx(1.0)
    assert r["two_sd_pp"] == pytest.approx(2 * (50 / 3) ** 0.5) and r["without_max_abs"]["two_sd_pp"] == pytest.approx(2.0)
    assert r["without_max_abs"]["two_sd_pp"] < r["like_for_like_adv_pp"] < r["two_sd_pp"]
    t = v["conclusion"]
    assert t[2] == ("Без точки с наибольшей ошибкой: calibrated +1,00 — меньше 2,00 (без FIXTURE d: ско 1,00, 3 точек); "
                    "raw +2,60 — больше 2,00 (без FIXTURE d: ско 1,00, 3 точек).")
    assert t[4].endswith("; ответ по двум ско зависит от одной точки (FIXTURE d) и от записи модели потерь (calibrated или raw).")
    assert "надёжно от ошибки модели" in v["publish"]["text"] and "промохладителя нет ни у одной из 7 паспортных машин" in v["publish"]["text"]
    assert c["worst_optimism_residual_above_sd"] == [False, False] and c["worst_optimism_residual_above_sd_without_max_abs"] == [True, False]
    assert "- " + t[2] in sec
