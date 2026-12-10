"""Тесты сечений входа и запирания колеса (impeller.Impeller.throat/choke: горло входа и сечение у кромки полулопатки, правило
choke_margin) и калибровки choke_calibration.py по SU2 v3.2: сечение у полулопатки пропускает лишь на 5–11 % больше горла (не в
1,4–1,5 раза) - сверка вторым способом; гипотезы о запирающем сечении сравниваются на колёсах с плато и скользящим контролем,
выбрана min; подгонка воспроизводит запирание трёх колёс пробы L3 0199 в пределах CHOKE_TOL, колёса вне подгонки - тоже;
закоммиченный choke_calibration.json актуален; правило раскрывает горло углом атаки <= 0, пока запирающее сечение не даст запас
K, и отказывает дальше CHOKE_INC_MIN; без choke_margin колесо прежнее. Значения с пометкой FIXTURE придуманы."""
import json
import math
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

import choke_calibration as CC  # noqa: E402
import impeller as I  # noqa: E402

PROBE_WHEELS = ["r01_j131_c1", "r14_j422_c2", "r25_j1018_c1"]


@pytest.fixture(scope="module")
def cal():
    return json.loads(json.dumps(CC.calibrate(), ensure_ascii=False))


@pytest.fixture(scope="module")
def core():
    return dict(I.case_inputs("core130"), gap=0.0)


def test_probe_choke_plateau_from_results():
    """запирание пробы - плато линии частоты в итоге 0199: все 3 колеса заперты, расход плато совпадает до 1e-3"""
    pr = json.load(open(CC._p(CC.PROBE), encoding="utf-8"))
    assert sorted(pr["wheels"]) == PROBE_WHEELS
    for sid, w in pr["wheels"].items():
        pl = CC.plateau(w["line"]["line"])
        assert len(pl) >= CC.PLATEAU_MIN, sid
        ms = [r["m_wheel"] for r in pl]
        assert (max(ms) - min(ms)) / max(ms) < CC.PLATEAU_REL
    assert CC.plateau([dict(pfrac=0.5, m_wheel=10.0), dict(pfrac=0.6, m_wheel=10.0),          # FIXTURE: расход падает -
                       dict(pfrac=0.7, m_wheel=9.0)]) == [dict(pfrac=0.5, m_wheel=10.0), dict(pfrac=0.6, m_wheel=10.0)]


def _pred(w):
    """запирание модели impeller (наименьшее по сечениям (1 - CHOKE_B) m_geo) по записи колеса калибровки"""
    v = {"main": (1 - I.CHOKE_B["main"]) * w["throat"]["m_geo"], "split": (1 - I.CHOKE_B["split"]) * w["split"]["m_geo"]}
    return min(v.values()), min(v, key=v.get)


def test_calibration_reproduces_three_probe_ratios(cal):
    """подгонка по трём колёсам пробы воспроизводит их запирание (SU2 / расход 1D) в пределах CHOKE_TOL"""
    assert cal["fit"]["wheels"] == PROBE_WHEELS and cal["fit"]["B"] == I.CHOKE_B and cal["fit"]["hypothesis"] == I.CHOKE_MODEL
    obs = {k: cal["wheels"][k]["m_su2_over_1d"] for k in PROBE_WHEELS}
    assert obs["r14_j422_c2"] == pytest.approx(0.978, abs=5e-4)                 # проба 0199: запирание 0,925–0,985 расчётного
    assert obs["r01_j131_c1"] == pytest.approx(0.985, abs=5e-4)
    assert obs["r25_j1018_c1"] == pytest.approx(0.9245, abs=5e-4)
    for k in PROBE_WHEELS:
        w = cal["wheels"][k]
        m, lim = _pred(w)
        assert abs(m / w["m_1d"] / obs[k] - 1) <= I.CHOKE_TOL, k
        assert m / w["m_1d"] == pytest.approx(w["pred_margin_1d"], rel=1e-12) and lim == w["limit"]
        assert w["l1"]["margin"] == pytest.approx(1.038, abs=1e-3)              # уровень 1: условное горло M 0,8 - запас 1,038
    assert max(abs(cal["wheels"][k]["residual"]) for k in PROBE_WHEELS) == cal["fit"]["max_abs_residual"] <= I.CHOKE_TOL


def test_hypotheses_compared_and_choice(cal):
    """гипотезы о запирающем сечении: на колёсах с плато запирание SU2 / m_geo у сечения полулопатки разнится меньше 0,5 %, у
    горла входа - больше 4 %; скользящий контроль на колёсах с плато у split и min втрое лучше, чем у main; выбрана min (не выше
    split); B горла - граница: горло пропускает запирание SU2 каждого колеса пробы"""
    h = cal["hypotheses"]
    assert set(h) == set(CC.HYPOTHESES) and cal["choice"]["hypothesis"] == I.CHOKE_MODEL == "min"
    assert h["split"]["ratio_spread_fit"] < 0.005 < 0.04 < h["main"]["ratio_spread_fit"]
    assert 3 * h["min"]["max_abs_residual_loo_fit"] < h["main"]["max_abs_residual_loo_fit"]
    assert h["min"]["max_abs_residual_loo_fit"] <= min(x["max_abs_residual_loo_fit"] for x in h.values()) + CC.CHOICE_TIE
    assert h["min"]["mean_residual"] <= h["split"]["mean_residual"]
    assert all(h["min"]["residual"][k] <= h["split"]["residual"][k] + 1e-12 for k in h["min"]["residual"])
    for k in PROBE_WHEELS:
        w = cal["wheels"][k]
        assert (1 - h["min"]["B_raw"]["main"]) * w["throat"]["m_geo"] >= w["m_su2"] * (1 - 1e-12)
        assert w["split_over_main_geo"] > 1.0                    # геометрически шире горла, но запирает при большем B
    assert cal["check"]["max_abs_residual_loo"] == h["min"]["max_abs_residual_loo"]


def test_splitter_section_vs_inducer_throat():
    """сечение у кромки полулопатки (два подканала) пропускает на 5–11 % больше горла входа при угле 0 (не в 1,4–1,5 раза), площадь
    0,98–1,06 горла; ближайшая точка - у кромки полулопатки; второй способ (только кромка: 0,04 длины полулопатки, основная - до
    0,9 длины, другой шаг поиска) совпадает до 0,5 %"""
    import numpy as np
    pr = json.load(open(CC._p(CC.PROBE), encoding="utf-8"))
    cases = json.load(open(CC._p(pr["cases"]), encoding="utf-8"))
    st = {s["id"]: s for v in cases["variants"] for s in v["stages"]}
    for sid, lo, hi in (("r01_j131_c1", 1.05, 1.06), ("r14_j422_c2", 1.07, 1.085), ("r25_j1018_c1", 1.105, 1.12)):
        imp = CC.l3_impeller(st[sid])
        th = imp.throat()
        sp = th["split"]
        assert lo < sp["m_geo_side"] / th["m_geo_side"] < hi, sid
        assert 0.97 < sp["A_side_m2"] / th["A_side_m2"] < 1.06, sid
        ms = imp.p["m_split"]
        assert ms <= sp["m_split_end"][0] <= sp["m_split_end"][1] < ms + 0.02          # у кромки полулопатки
        assert 0.0 < sp["m_main_end"][0] and sp["m_main_end"][1] < sp["m_main_max"] - 0.05  # не на краю поиска
        Z, pitch, n = int(imp.p["Z"]), 2 * math.pi / int(imp.p["Z"]), I.CHOKE_GRID[0]
        segs = ([], [])
        for s in np.linspace(0.0, 1.0, n):
            mF, mS = np.linspace(0.0, 0.9, 700), np.linspace(ms, ms + 0.04, 60)
            Fp, Fs = imp.blade_side(mF, s, 0.0, +1, 0.0), imp.blade_side(mF, s, 0.0, -1, pitch)
            Sp, Ss = imp.blade_side(mS, s, ms, +1, pitch / 2), imp.blade_side(mS, s, ms, -1, pitch / 2)
            i, j = imp._nearest(Fp, Ss)
            segs[0].append((Fp[i], Ss[j]))
            i, j = imp._nearest(Sp, Fs)
            segs[1].append((Sp[i], Fs[j]))
        m2 = Z * sum(imp._strips(x)[1] for x in segs)
        assert m2 == pytest.approx(sp["m_geo_side"], rel=5e-3), sid
        assert sum(sp["m_geo_side_sub"]) == pytest.approx(sp["m_geo_side"], rel=1e-12)
    nos = I.Impeller(**I.case_inputs("core130"), gap=0.0, splitters=False)     # без полулопаток - только горло
    assert nos.throat()["split"] is None and set(nos.choke()["sections"]) == {"main"} and nos.choke()["limit"] == "main"


def test_calibration_held_out_and_loo(cal):
    c = cal["check"]
    assert c["held_out"] == ["core130", "kv3_stage1"]
    for k in c["held_out"]:
        assert cal["wheels"][k]["role"] == "held_out" and abs(cal["wheels"][k]["residual"]) <= I.CHOKE_TOL
        assert cal["wheels"][k]["evidence"]["m_spread_rel"] < CC.SPREAD_M_MAX < CC.SPREAD_PR_MIN < cal["wheels"][k]["evidence"]["pr_spread_rel"]
    assert c["max_abs_residual_loo"] <= c["tol"] == I.CHOKE_TOL and c["constants_match"] is True
    assert I.CHOKE_K >= 1 + I.CHOKE_TOL
    m = cal["methods"]                                           # второй способ для горла входа (гипотеза main)
    assert m["throat_3d"]["max_abs_residual_loo"] == pytest.approx(cal["hypotheses"]["main"]["max_abs_residual_loo"], rel=1e-12)
    assert m["throat_3d"]["max_abs_residual_loo"] < m["throat_simple"]["max_abs_residual_loo"]   # второй способ хуже - выбран 3D


def test_committed_calibration_is_current():
    assert os.path.isfile(CC.OUT), "нет choke_calibration.json - python3 choke_calibration.py"
    assert CC.main(["--check"]) == 0


def test_default_wheel_unchanged(core):
    """без choke_margin: угол атаки 0, углы входа - углы потока (как до правила); оценка запирания - только в отчёте"""
    imp = I.Impeller(**core)
    d = imp.d1
    assert imp.p["incidence"] == 0.0 and imp.p["choke_margin"] is None
    assert d["beta1h"] == d["beta1h_flow"] and d["beta1s"] == d["beta1s_flow"]
    ch = imp.choke()
    assert ch["incidence_deg"] == 0.0 and ch["inc_to_l1_stall_deg"] == -I.CHOKE_INC_MIN
    sec = ch["sections"]
    assert set(sec) == {"main", "split"} and ch["limit"] == min(sec, key=lambda k: sec[k]["m_choke"])
    for k, x in sec.items():
        assert x["m_choke"] == pytest.approx((1 - I.CHOKE_B[k]) * x["m_geo"]) and x["margin"] == pytest.approx(x["m_choke"] / d["m"])
    assert ch["m_choke"] == min(x["m_choke"] for x in sec.values()) and ch["margin"] == pytest.approx(ch["m_choke"] / d["m"])
    assert ch["margin"] < I.CHOKE_K                                              # core130 без раскрытия запаса не держит
    assert "choke" in imp.summary()


def test_rule_opens_throat_to_K(core):
    imp = I.Impeller(**core, choke_margin=I.CHOKE_K)
    d, ch = imp.d1, imp.choke()
    inc = imp.p["incidence"]
    assert I.CHOKE_INC_MIN <= inc < 0.0 and round(inc, 2) == inc
    assert d["beta1h"] == pytest.approx(d["beta1h_flow"] + inc) and d["beta1s"] == pytest.approx(d["beta1s_flow"] + inc)
    assert I.CHOKE_K <= ch["margin"] < I.CHOKE_K + 0.005                        # раскрыто не больше нужного
    assert all(x["margin"] >= I.CHOKE_K for x in ch["sections"].values())       # запас держат оба сечения
    assert ch["meets_K"] is True and ch["inc_to_l1_stall_deg"] == pytest.approx(-I.CHOKE_INC_MIN + inc)
    assert any("горло раскрыто" in w for w in imp.warnings)
    again = I.Impeller(**core, incidence=inc)                                    # второй способ: угол задан явно (как l3_line.py)
    assert again.choke()["margin"] == pytest.approx(ch["margin"], rel=1e-12)
    less = I.Impeller(**core, incidence=round(inc + 0.05, 2))                   # закрыть на 0,05 град - запаса уже нет
    assert less.choke()["margin"] < I.CHOKE_K


def test_rule_zero_when_already_met(core):
    small = dict(core, Z=7)                                                      # FIXTURE: 7 лопаток вместо 9 - горло шире
    base = I.Impeller(**small)
    assert base.choke()["margin"] >= I.CHOKE_K
    imp = I.Impeller(**small, choke_margin=I.CHOKE_K)
    assert imp.p["incidence"] == 0.0 and imp.choke()["margin"] == pytest.approx(base.choke()["margin"], rel=1e-12)
    assert not any("горло раскрыто" in w for w in imp.warnings)


def test_rule_refusals(core):
    with pytest.raises(I.InputsRefused) as e:                                   # FIXTURE: запас 1,45 раскрытием до -8 град не набрать
        I.Impeller(**core, choke_margin=1.45)
    assert e.value.code == "throat_choke" and "-8" in str(e.value)
    for bad in (dict(choke_margin=0.9), dict(choke_margin=1.5), dict(choke_margin=1.04, beta1h=20.0),     # FIXTURE
                dict(choke_margin=1.04, incidence=-1.0)):
        with pytest.raises(I.InputsRefused):
            I.Impeller(**core, **bad)


def test_throat_grid_and_monotone(core):
    """сечения: сгущение сетки поиска вдвое меняет m_geo меньше 0,3 %; раскрытие углом атаки увеличивает m_geo обоих сечений"""
    imp = I.Impeller(**core)
    a, b = imp.throat(), imp.throat(2 * I.CHOKE_GRID[0] - 1, 2 * I.CHOKE_GRID[1] - 1)
    assert abs(b["m_geo_side"] / a["m_geo_side"] - 1) < 3e-3
    assert abs(b["split"]["m_geo_side"] / a["split"]["m_geo_side"] - 1) < 3e-3
    for sec in ("main", "split"):
        ms = [I.Impeller(**core, incidence=x).choke()["sections"][sec]["m_geo"] for x in (0.0, -2.0, -4.0, -6.0)]
        assert all(u < v for u, v in zip(ms, ms[1:])), sec
    th = imp.throat()
    assert 0.0 <= th["m_ps_hub"] <= imp.p["m_split"] and th["A_side_m2"] > 0
    assert math.isclose(imp.choke()["sections"]["main"]["m_geo"], th["m_geo_side"], rel_tol=1e-12)  # одностороннее колесо


def test_cli_choke_margin(tmp_path, core):
    """impeller.py --choke-margin: тот же угол, что у Impeller(choke_margin=...), в JSON итога"""
    res = I.main(["--case", "core130", "--gap", "0", "--choke-margin", str(I.CHOKE_K), "--no-step", "--no-mesh",
                  "--out", str(tmp_path)])
    imp = I.Impeller(**core, choke_margin=I.CHOKE_K)
    assert res["choke"]["incidence_deg"] == imp.p["incidence"] and res["choke"]["margin"] >= I.CHOKE_K


def test_rule_steps_past_search_steps(core, monkeypatch):
    """ступеньки поиска сечений: корень brentq, округлённый вниз до 0,01 град, ещё не даёт запаса - угол раскрывается ещё на
    0,01 град; запас и корень - FIXTURE (подмена choke и brentq)"""
    def fake_choke(self):                                                       # FIXTURE: запас линеен, K - при -3,005 град
        m = I.CHOKE_K + 0.01 * (-float(self.p["incidence"]) - 3.005)
        return dict(margin=m, m_choke=m * self.d1["m"], limit="split")
    monkeypatch.setattr(I.Impeller, "choke", fake_choke)
    real = I.brentq

    def fake_brentq(f, a, b, **kw):                                             # FIXTURE: корень правила со ступенькой
        return -2.999 if (a, b) == (I.CHOKE_INC_MIN, 0.0) else real(f, a, b, **kw)
    monkeypatch.setattr(I, "brentq", fake_brentq)
    imp = I.Impeller(**core, choke_margin=I.CHOKE_K)
    assert imp.p["incidence"] == -3.01                                          # floor(-2,999) = -3,00 мало -> -3,01
