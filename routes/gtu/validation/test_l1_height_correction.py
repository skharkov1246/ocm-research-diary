"""Тест l1_height_correction.py: md - из JSON побайтно; таблица - из l1_on_oem_passports.json; подбор пересчитывается
независимым кодом (numpy, матрица влияния для LOO, таблица квантилей t); FIXTURE-случаи LOO, бутстрепа, правила исключения и
решения; применение к KV-3 и ранжирование - своим кодом теста.

Запуск из корня репозитория: python3 -m pytest -q routes/gtu/validation/test_l1_height_correction.py
"""
import copy
import csv
import json
import math
import os
import random
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import l1_height_correction as H  # noqa: E402

RES = H.load(H.OUT)
PJ = H.load(H.PASS_JSON)
BY = {r["id"]: r for r in RES["table"]["rows"]}

# квантили t(0,975) по таблице (df 1…10) - независимо от scipy
T975 = {1: 12.706205, 2: 4.302653, 3: 3.182446, 4: 2.776445, 5: 2.570582, 6: 2.446912, 7: 2.364624, 8: 2.306004,
        9: 2.262157, 10: 2.228139}


def close(a, b, rel=1e-9, abs_=1e-12, path=""):
    """рекурсивное сравнение: числа - с допуском, остальное - точно"""
    if isinstance(a, dict):
        assert isinstance(b, dict) and set(a) == set(b), f"{path}: ключи {sorted(set(a) ^ set(b))}"
        for k in a:
            close(a[k], b[k], rel, abs_, f"{path}.{k}")
    elif isinstance(a, (list, tuple)):
        assert isinstance(b, (list, tuple)) and len(a) == len(b), f"{path}: длина"
        for i, (x, y) in enumerate(zip(a, b)):
            close(x, y, rel, abs_, f"{path}[{i}]")
    elif isinstance(a, bool) or a is None or isinstance(a, str):
        assert a == b, f"{path}: {a!r} != {b!r}"
    elif isinstance(a, (int, float)):
        assert b == pytest.approx(a, rel=rel, abs=abs_), f"{path}: {a} != {b}"
    else:
        assert a == b, path


# =========================================================================== md и вывод - из JSON
def test_md_is_generated_from_json_byte_equal():
    assert open(H.MD, encoding="utf-8").read() == H.md(RES)


def test_conclusion_recomputed_from_json_numbers():
    assert H.conclusion(RES) == RES["conclusion"]
    assert 2 <= len(RES["conclusion"]) <= 4


def test_conclusion_wording_follows_data():
    """формулировки вывода выбираются по числам: с поддержанной поправкой - другой заголовок и глагол (FIXTURE)"""
    r = copy.deepcopy(RES)
    r["decision"]["L1"]["selected"] = "lnH"          # FIXTURE: подменённое решение
    s = H.conclusion(r)
    assert s[0].startswith("Высота лопаток объясняет часть") and " становится " in s[1]
    assert RES["conclusion"][0].startswith("Высота лопаток ошибку уровня 1 на паспортах не объясняет")


# =========================================================================== таблица - из итога L04
def test_table_recomputed_from_l04_json():
    rows, exc = H.table(PJ)
    close(H.clean(rows), RES["table"]["rows"])
    assert exc == RES["table"]["excluded"]


def test_table_fields_read_independently():
    """поля таблицы - прямым чтением итога L04 кодом теста (не функциями модуля)"""
    n = 0
    for r in PJ["records"]:
        ch = r["chains"]
        if not all((ch.get(c) or {}).get("status") == "ok" for c in ("L1", "L1raw")):
            assert r["passport"]["id"] not in BY
            continue
        n += 1
        row = BY[r["passport"]["id"]]
        pp = r["passport"]
        for c in ("L1", "L1raw"):
            a = ch[c]["aux"]
            assert row[c]["d_eta_pp"] == ch[c]["d_eta_pp"]
            g, p = a["l1_gg"], a["l1_pt"]
            Ug = math.pi * g["Dm"] * pp["rpm"][0] / 60
            wg = pp["n_gg"] * g["psi"] * Ug ** 2
            if p:
                Up = math.pi * p["Dm"] * pp["rpm"][1] / 60
                wp = pp["n_pt"] * p["psi"] * Up ** 2
                hw = (wg * g["H_last"] + wp * p["H_last"]) / (wg + wp) * 1000
                ex = p
            else:
                hw, ex = g["H_last"] * 1000, g
            f = row[c]["feat"]
            assert f["work"]["H_mm"] == pytest.approx(hw, rel=1e-12)
            assert f["gg"]["H_Dm"] == pytest.approx(g["H_last"] / g["Dm"], rel=1e-12)
            assert f["exit"]["lnH"] == pytest.approx(math.log(ex["H_last"] * 1000), rel=1e-12)
            assert row[c]["d_vs_core_pp"] == r["structure_vs_gtu_cycle"][c]["d_vs_core_pp"]
    assert n == RES["table"]["n"] == 9
    t60 = BY["taurus60:GS"]["L1"]
    assert t60["turbines"][0]["H_m"] * 1000 == pytest.approx(143.03, abs=0.01)      # число задачи: 143 мм
    assert t60["eta_gg"] == pytest.approx(0.917, abs=5e-4)                          # политропный КПД L1 0,917


def test_exclusion_rule_and_samples_match_l04():
    ex = {e["id"] for e in RES["table"]["excluded"]}
    assert ex == {"sgt100:PG5.1", "sgt100:PG5.4", "mercury50:GS"}
    assert all("нет решения" in e["why"] for e in RES["table"]["excluded"])
    for c in ("L1", "L1raw"):
        assert sorted(BY) == sorted(PJ["summary"][c]["all_simple"]["ids"])
        f = RES["fits"][c]["d_eta"]["work"]["H_mm"]
        assert f["independent"]["ids"] == [i for i in f["all"]["ids"] if i in PJ["summary"][c]["independent"]["ids"]]
        assert len(f["independent"]["ids"]) == 7
        for s, base in (("no_max_abs", "all"), ("independent_no_max_abs", "independent")):
            ids = f[base]["ids"]
            k = max(ids, key=lambda i: abs(BY[i][c]["d_eta_pp"]))
            assert f[s]["dropped"] == k == "sgt100:MD5.7"
            assert f[s]["ids"] == [i for i in ids if i != k]


def test_exclusion_rule_fixture_one_chain_ok():
    """FIXTURE: запись, у которой решена только L1, в таблицу не идёт; у рекуперативной - причина из eps_kv3"""
    pj = copy.deepcopy(PJ)
    r = copy.deepcopy(pj["records"][0])
    r["passport"]["id"] = "fixture:FIXTURE"
    r["chains"]["L1raw"] = dict(status="нет решения", reason="FIXTURE")
    pj["records"].append(r)
    rows, exc = H.table(pj)
    assert "fixture:FIXTURE" not in {x["id"] for x in rows} and len(rows) == 9
    e = next(x for x in exc if x["id"] == "fixture:FIXTURE")
    assert "L1raw: нет решения (FIXTURE)" in e["why"] and "L1: ok" in e["why"]
    m = next(x for x in exc if x["id"] == "mercury50:GS")
    assert m["recup"] and "рекуперативная" in m["why"]


def test_sample_drop_uses_abs_fixture():
    """FIXTURE: выбрасывается точка с наибольшей |ошибкой| (отрицательная), а не с наибольшей ошибкой"""
    rows = [dict(id=f"f{i}", L1=dict(d_eta_pp=v, d_vs_core_pp=0.0)) for i, v in enumerate([1.0, 2.0, -3.0, 2.5])]
    pj = dict(summary=dict(L1=dict(independent=dict(ids=["f0", "f1", "f3"]))))
    s = H.sample_ids(rows, "L1", "d_eta", pj)
    assert s["no_max_abs"] == (["f0", "f1", "f3"], "f2")
    assert s["independent"] == (["f0", "f1", "f3"], None)
    assert s["independent_no_max_abs"] == (["f0", "f1"], "f3")


# =========================================================================== подбор: независимый оракул
def oracle(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    b, a = np.polyfit(x, y, 1)
    X = np.column_stack([np.ones(n), x])
    Hm = X @ np.linalg.inv(X.T @ X) @ X.T
    e = y - (a + b * x)
    e_loo = e / (1 - np.diag(Hm))
    e_null = (y - y.mean()) * n / (n - 1)
    s2 = (e @ e) / (n - 2)
    se = math.sqrt(s2 / ((x - x.mean()) @ (x - x.mean())))
    tq = T975[n - 2]
    return dict(a=a, b=b, ci_t=[b - tq * se, b + tq * se], r2=1 - (e @ e) / ((y - y.mean()) @ (y - y.mean())),
                loo_rmse=math.sqrt(np.mean(e_loo ** 2)), loo_rmse_null=math.sqrt(np.mean(e_null ** 2)),
                loo_n_worse=int(np.sum(np.abs(e_loo) > np.abs(e_null))), e_loo=e_loo, e_null=e_null)


def oracle_boot(x, y, B, seed, ci):
    rng = random.Random(seed)
    n = len(x)
    x, y = np.asarray(x, float), np.asarray(y, float)
    bs, deg = [], 0
    for _ in range(B):
        idx = np.array([rng.randrange(n) for _ in range(n)])
        xs, ys = x[idx], y[idx]
        if np.ptp(xs) == 0:
            deg += 1
            continue
        bs.append(np.polyfit(xs, ys, 1)[0])
    q = np.percentile(bs, [100 * (1 - ci) / 2, 100 * (1 + ci) / 2], method="linear")
    return list(q), deg


def _xy(c, yv, how, f, ids):
    y = [BY[i][c]["d_eta_pp"] + (BY[i][c]["d_vs_core_pp"] if yv == "d_eta_struct" else 0.0) for i in ids]
    return [BY[i][c]["feat"][how][f] for i in ids], y


def test_oracle_recomputes_all_fits():
    """все 144 варианта: МНК, интервал t (таблица квантилей), R², LOO через матрицу влияния - независимо от модуля"""
    n = 0
    for c in H.CHAINS:
        for yv in H.YVARS:
            for how in H.DEFS:
                for f in H.FEATS:
                    for s in H.SAMPLES:
                        r = RES["fits"][c][yv][how][f][s]
                        x, y = _xy(c, yv, how, f, r["ids"])
                        o = oracle(x, y)
                        for k in ("a", "b", "r2", "loo_rmse", "loo_rmse_null"):
                            assert r[k] == pytest.approx(o[k], rel=1e-7, abs=1e-10), (c, yv, how, f, s, k)
                        assert r["ci_t"] == pytest.approx(o["ci_t"], rel=1e-5, abs=1e-8)
                        assert r["loo_n_worse"] == o["loo_n_worse"]
                        assert [r["loo_resid"][i] for i in r["ids"]] == pytest.approx(list(o["e_loo"]), rel=1e-7, abs=1e-10)
                        assert r["loo_better"] == (o["loo_rmse"] < o["loo_rmse_null"])
                        assert r["ci_t_excludes_0"] == (o["ci_t"][0] > 0 or o["ci_t"][1] < 0)
                        assert r["loo_skill"] == pytest.approx(1 - (o["loo_rmse"] / o["loo_rmse_null"]) ** 2, rel=1e-7, abs=1e-10)
                        n += 1
    assert n == RES["variant_counts"]["n"] == 144


def test_oracle_bootstrap_primary():
    """бутстреп основных вариантов - своим кодом теста (numpy, та же последовательность random.Random(seed))"""
    p = RES["params"]
    for c in H.CHAINS:
        for f in H.FEATS:
            for s in H.DECISION_SAMPLES:
                r = RES["fits"][c]["d_eta"]["work"][f][s]
                x, y = _xy(c, "d_eta", "work", f, r["ids"])
                q, deg = oracle_boot(x, y, p["boot_B"], p["boot_seed"], p["ci"])
                assert r["ci_boot"] == pytest.approx(q, rel=1e-7, abs=1e-10)
                assert r["boot_n_degenerate"] == deg and r["boot_n_used"] + deg == p["boot_B"]
                assert r["ci_boot_excludes_0"] == (q[0] > 0 or q[1] < 0)


def test_module_fits_recomputed():
    """функции модуля на таблице итога дают сохранённые подборы, решение и счёт вариантов"""
    rows = RES["table"]["rows"]
    fits = H.clean(H.all_fits(rows, PJ))
    close(fits, RES["fits"], rel=1e-9, abs_=1e-12)
    assert H.decision(RES["fits"]) == RES["decision"]
    assert H.variant_counts(RES["fits"]) == RES["variant_counts"]


def test_decision_rule_independent():
    """правило поправки - кодом теста: обе выборки, LOO лучше, интервалы t и бутстрепа без нуля, один знак"""
    for c in H.CHAINS:
        sup = []
        for f in H.FEATS:
            rs = [RES["fits"][c]["d_eta"]["work"][f][s] for s in ("all", "no_max_abs")]
            ok = all(r["loo_rmse"] < r["loo_rmse_null"] and (r["ci_t"][0] > 0 or r["ci_t"][1] < 0)
                     and (r["ci_boot"][0] > 0 or r["ci_boot"][1] < 0) for r in rs) and (rs[0]["b"] > 0) == (rs[1]["b"] > 0)
            assert RES["decision"][c]["per_feature"][f]["supported"] == ok
            if ok:
                sup.append(f)
        exp = min(sup, key=lambda f: RES["fits"][c]["d_eta"]["work"][f]["all"]["loo_rmse"]) if sup else None
        assert RES["decision"][c]["selected"] == exp
    assert RES["decision"]["L1"]["selected"] is None and RES["decision"]["L1raw"]["selected"] is None


def _fake_fit(b, lo, hi, blo, bhi, loo, null):
    return dict(b=b, ci_t=[lo, hi], ci_boot=[blo, bhi], ci_t_excludes_0=lo > 0 or hi < 0, ci_boot_excludes_0=blo > 0 or bhi < 0,
                loo_rmse=loo, loo_rmse_null=null, loo_better=loo < null)


def test_decision_fixture():
    """FIXTURE: H_mm и H_Dm проходят, у H_Dm ско LOO меньше - выбрана H_Dm; lnH - разный знак у выборок - не поддержана"""
    good = _fake_fit(0.02, 0.01, 0.03, 0.012, 0.028, 0.9, 1.0)
    fits = {c: {"d_eta": {"work": {
        "H_mm": {"all": good, "no_max_abs": good},
        "H_Dm": {"all": dict(good, loo_rmse=0.5), "no_max_abs": good},
        "lnH": {"all": good, "no_max_abs": _fake_fit(-0.02, -0.03, -0.01, -0.028, -0.012, 0.9, 1.0)}}}} for c in H.CHAINS}
    d = H.decision(fits)
    assert d["L1"]["selected"] == "H_Dm" and d["L1"]["per_feature"]["H_mm"]["supported"]
    assert not d["L1"]["per_feature"]["lnH"]["supported"] and not d["L1"]["per_feature"]["lnH"]["same_sign"]
    fits["L1"]["d_eta"]["work"]["H_Dm"]["no_max_abs"] = dict(good, ci_t=[-0.01, 0.03], ci_t_excludes_0=False)
    assert H.decision(fits)["L1"]["selected"] == "H_mm"


# =========================================================================== FIXTURE: LOO, бутстреп, перцентиль, t
def test_loo_fixture_hand_computed():
    """FIXTURE x = 0, 1, 2, 3; y = 0, 1, 2, 10. Без точки 4 - прямая y = x, предсказание 3, остаток 7; без точки 1 - по (1,1),
    (2,2), (3,10): x̄ = 2, ȳ = 13/3, Sxy = 9, Sxx = 2, b = 4,5, a = 13/3 − 9 = −14/3, остаток в 0 - 14/3; нулевая: 10 − 1 = 9 и
    0 − 13/3"""
    FIXTURE_X, FIXTURE_Y = [0.0, 1.0, 2.0, 3.0], [0.0, 1.0, 2.0, 10.0]
    lo = H.loo(FIXTURE_X, FIXTURE_Y)
    assert lo["resid"][3] == pytest.approx(7.0)
    assert lo["resid"][0] == pytest.approx(14.0 / 3.0)
    assert lo["resid_null"][3] == pytest.approx(9.0) and lo["resid_null"][0] == pytest.approx(-13.0 / 3.0)
    o = oracle(FIXTURE_X, FIXTURE_Y)
    assert lo["resid"] == pytest.approx(list(o["e_loo"]))
    assert lo["rmse"] == pytest.approx(o["loo_rmse"]) and lo["n_worse"] == o["loo_n_worse"]


def test_ols_fixture_exact_line():
    FIXTURE_X = [1.0, 2.0, 4.0, 7.0]
    FIXTURE_Y = [2 * v + 1 for v in FIXTURE_X]
    o = H.ols(FIXTURE_X, FIXTURE_Y)
    assert o["b"] == pytest.approx(2.0) and o["a"] == pytest.approx(1.0) and o["r2"] == pytest.approx(1.0)
    assert o["sse"] == pytest.approx(0.0, abs=1e-20)


def test_fit_flags_fixture():
    """FIXTURE: сильный наклон при малом шуме (оба знака) - интервалы t и бутстрепа без нуля, LOO лучше константы;
    чередование ±1 - ноль внутри обоих интервалов, LOO хуже константы (на паспортах все интервалы содержат ноль, флаги
    проверяются здесь)"""
    rng = random.Random(9)
    FIXTURE_X = [float(i) for i in range(10)]
    FIXTURE_Y = [v + rng.gauss(0, 0.2) for v in FIXTURE_X]
    for sgn in (1, -1):
        f = H.fit(FIXTURE_X, [sgn * v for v in FIXTURE_Y], list(range(10)))
        assert f["ci_t_excludes_0"] and f["ci_boot_excludes_0"] and f["loo_better"] and f["loo_skill"] > 0.9
        assert (f["b"] > 0) == (sgn > 0) and f["boot_frac_positive"] == (1.0 if sgn > 0 else 0.0)
    FIXTURE_ALT = [(-1.0) ** i for i in range(10)]
    g = H.fit(FIXTURE_X, FIXTURE_ALT, list(range(10)))
    assert not g["ci_t_excludes_0"] and not g["ci_boot_excludes_0"] and not g["loo_better"] and g["loo_skill"] < 0


def test_boot_fixture_exact_line_and_determinism():
    """FIXTURE: точки на прямой - любой невырожденный бутстреп даёт наклон 2; то же зерно - тот же итог"""
    FIXTURE_X = [0.0, 1.0, 2.0, 3.0, 5.0]
    FIXTURE_Y = [2 * v - 1 for v in FIXTURE_X]
    b = H.boot(FIXTURE_X, FIXTURE_Y, B=500, seed=7)
    assert b["lo"] == pytest.approx(2.0) and b["hi"] == pytest.approx(2.0) and b["n_used"] + b["n_degenerate"] == 500
    assert H.boot(FIXTURE_X, FIXTURE_Y, B=500, seed=7) == b


def test_boot_fixture_degenerate_counted():
    """FIXTURE x = 1, 1, 1, 2: выборка без точки x = 2 вырождена (вероятность (3/4)^4 ≈ 0,316); счёт совпадает с оракулом"""
    FIXTURE_X, FIXTURE_Y = [1.0, 1.0, 1.0, 2.0], [0.0, 1.0, 2.0, 5.0]
    b = H.boot(FIXTURE_X, FIXTURE_Y, B=2000, seed=11)
    q, deg = oracle_boot(FIXTURE_X, FIXTURE_Y, 2000, 11, H.CI)
    assert b["n_degenerate"] == deg and 0.25 < deg / 2000 < 0.38
    assert [b["lo"], b["hi"]] == pytest.approx(q)


def test_boot_fixture_noise_interval_near_t():
    """FIXTURE: y = 0,5·x + шум (зерно 3), 30 точек - интервал бутстрепа содержит оценку МНК и по ширине близок к интервалу t
    (при многих точках с одинаковым шумом бутстреп пар и t сходятся)"""
    rng = random.Random(3)
    FIXTURE_X = [i / 3 for i in range(30)]
    FIXTURE_Y = [0.5 * v + rng.gauss(0, 0.3) for v in FIXTURE_X]
    b = H.boot(FIXTURE_X, FIXTURE_Y, B=2000, seed=5)
    f = H.fit(FIXTURE_X, FIXTURE_Y, list(range(30)))
    assert b["lo"] < f["b"] < b["hi"] and b["lo"] < b["median"] < b["hi"]
    assert abs((b["hi"] - b["lo"]) / (f["ci_t"][1] - f["ci_t"][0]) - 1) < 0.25


def test_percentile_and_t_quantile():
    FIXTURE_V = sorted([3.0, 1.0, 4.0, 1.5, 9.0, 2.6])
    for q in (0.0, 0.025, 0.5, 0.975, 1.0):
        assert H.percentile(FIXTURE_V, q) == pytest.approx(np.percentile(FIXTURE_V, 100 * q, method="linear"))
    for df in (4, 5, 6, 7):
        assert H.t975(df) == pytest.approx(T975[df], abs=2e-6)


# =========================================================================== применение к KV-3
def test_kv3_geometry_from_authoritative_json():
    """KV-3 GG1: H3 ГГ 0,0622 м и Dm 0,4704 м (market/HANDOFF.md) - из gg_fixed_geometry.json fixed_state; работа СТ - PT1 + PT2"""
    st = H.load(H.KV3_GEOM)["fixed_state"]["stages"]
    t = RES["kv3"]["calibrated"]["turbines"]
    assert t[0]["H_m"] == pytest.approx(0.0622, abs=5e-5) and t[0]["Dm"] == pytest.approx(0.4704, abs=5e-5)
    assert t[0]["w"] == pytest.approx(st["GG1"]["work_kJ_kg"] * 1e3)
    assert t[1]["H_m"] == pytest.approx(st["PT2"]["H3_mm"] / 1e3) and t[1]["Dm"] == pytest.approx(st["PT2"]["Dm_mm"] / 1e3)
    assert t[1]["w"] == pytest.approx((st["PT1"]["work_kJ_kg"] + st["PT2"]["work_kJ_kg"]) * 1e3)
    ms = H.load(H.KV3_MATCH)["winner"]["models"]["raw"]["stages"]
    g = RES["kv3"]["gg_match_raw"]["turbines"]
    assert g[0]["H_m"] * 1e3 == pytest.approx(ms["GG1"]["H3_mm"]) and g[1]["H_m"] * 1e3 == pytest.approx(ms["PT2"]["H3_mm"])
    close(H.clean(H.kv3_turbines(H.load(H.KV3_GEOM), H.load(H.KV3_MATCH))), RES["kv3"])


def test_apply_claim_independent():
    """разность L04 и её изменение −b·Δf - кодом теста; поправка не поддержана - итог равен разности L04"""
    vc = PJ["verdict"]["claim"]
    pub = dict(calibrated=vc["calibrated"]["like_for_like_adv_pp"], raw=vc["raw"]["like_for_like_adv_pp"],
               gg_match_raw=vc["raw"]["like_for_like_gg_match_pp"])
    assert pub["calibrated"] == pytest.approx(1.16, abs=0.005) and pub["raw"] == pytest.approx(2.65, abs=0.005)
    assert pub["gg_match_raw"] == pytest.approx(2.73, abs=0.005)
    for rec, c in (("calibrated", "L1"), ("raw", "L1raw"), ("gg_match_raw", "L1raw")):
        A = RES["apply_claim"][rec]
        tb = RES["kv3"][rec]["turbines"]
        W = tb[0]["w"] + tb[1]["w"]
        fk = dict(H_mm=(tb[0]["w"] * tb[0]["H_m"] + tb[1]["w"] * tb[1]["H_m"]) / W * 1e3,
                  lnH=(tb[0]["w"] * math.log(tb[0]["H_m"] * 1e3) + tb[1]["w"] * math.log(tb[1]["H_m"] * 1e3)) / W,
                  H_Dm=(tb[0]["w"] * tb[0]["H_m"] / tb[0]["Dm"] + tb[1]["w"] * tb[1]["H_m"] / tb[1]["Dm"]) / W)
        t60 = BY["taurus60:GS"][c]["turbines"][0]
        ft = dict(H_mm=t60["H_m"] * 1e3, lnH=math.log(t60["H_m"] * 1e3), H_Dm=t60["H_m"] / t60["Dm"])
        assert A["published_pp"] == pub[rec] and A["chain"] == c
        for f in H.FEATS:
            x = A["by_def"]["work"][f]
            F = RES["fits"][c]["d_eta"]["work"][f]["all"]
            df = fk[f] - ft[f]
            assert x["d_feat"] == pytest.approx(df, rel=1e-10)
            assert x["change_point_pp"] == pytest.approx(-F["b"] * df, rel=1e-10)
            assert x["change_ci_t_pp"] == pytest.approx(sorted([-F["ci_t"][0] * df, -F["ci_t"][1] * df]), rel=1e-10)
            S = RES["physical"]["chains"][c]["modes"]["zweifel"]["secant"]["kv3_gg_H"]["slope"][f]
            assert x["change_if_height_credit_spurious_pp"] == pytest.approx(-S * df, rel=1e-10)
            assert x["change_if_height_credit_spurious_pp"] > 0       # у Taurus 60 GS лопатки длиннее средней по работе KV-3
        assert not A["applied"] and A["corrected_pp"] == pub[rec]
    T60 = next(r for r in RES["table"]["rows"] if r["id"] == "taurus60:GS")
    close(H.clean(H.apply_claim(PJ, RES["fits"], RES["decision"], RES["kv3"], T60, RES["physical"])), RES["apply_claim"])
    close(H.clean(H.whatif_sd(PJ, RES["table"]["rows"], RES["fits"])), RES["whatif_sd"])


def test_apply_claim_fixture_selected_changes_number():
    """FIXTURE: если бы поправка была выбрана, итог = разность L04 + изменение по точечному b"""
    dec = copy.deepcopy(RES["decision"])
    dec["L1"]["selected"] = "lnH"                   # FIXTURE
    T60 = next(r for r in RES["table"]["rows"] if r["id"] == "taurus60:GS")
    a = H.apply_claim(PJ, RES["fits"], dec, RES["kv3"], T60, RES["physical"])
    c = a["calibrated"]
    assert c["applied"] and c["corrected_pp"] == pytest.approx(c["published_pp"] + c["by_def"]["work"]["lnH"]["change_point_pp"])
    assert not a["raw"]["applied"]


def test_whatif_sd_independent():
    for rec, c in (("calibrated", "L1"), ("raw", "L1raw")):
        ind = PJ["verdict"]["bands"][c]["ids"]
        for f in H.FEATS:
            F = RES["fits"][c]["d_eta"]["work"][f]["all"]
            v = [BY[i][c]["d_eta_pp"] - F["b"] * (BY[i][c]["feat"]["work"][f] - F["x_mean"]) for i in ind]
            assert RES["whatif_sd"][rec][f]["sd_independent_pp"] == pytest.approx(float(np.std(v, ddof=1)), rel=1e-10)
            assert RES["whatif_sd"][rec][f]["published_sd_pp"] == PJ["verdict"]["claim"][rec]["tool_err_sd_pp"]


# =========================================================================== физическая проверка
def test_physical_recomputed_and_reproduces_l04():
    T60 = next(r for r in RES["table"]["rows"] if r["id"] == "taurus60:GS")
    ph = H.clean(H.physical(PJ, T60, RES["kv3"]))
    close(ph, RES["physical"], rel=1e-9, abs_=1e-10)
    for c in H.CHAINS:
        P = RES["physical"]["chains"][c]
        assert P["reproduces_stored"] and P["base_d_eta_pp"] == pytest.approx(P["stored_d_eta_pp"], abs=1e-9)
    close(H.clean(H.physical_vs_fit(RES["physical"], RES["fits"])), RES["physical_vs_fit"])


def test_physical_vs_fit_independent():
    """собственный наклон модели S - секущая от k = 1 до k = H3 ГГ KV-3 (gg_fixed_geometry) / H Taurus 60 GS по достигнутым
    признакам точек, посчитанная здесь; сравнение с подобранным b по интервалу t и интервал настоящей чувствительности S − b"""
    h_gg = H.load(H.KV3_GEOM)["fixed_state"]["stages"]["GG1"]["H3_mm"]
    fv = {"H_mm": lambda p: p["H_last_mm"], "lnH": lambda p: math.log(p["H_last_mm"]), "H_Dm": lambda p: p["H_Dm"]}
    for c in H.CHAINS:
        P = RES["physical"]["chains"][c]
        k = h_gg / (BY["taurus60:GS"][c]["turbines"][0]["H_m"] * 1e3)
        assert P["k_kv3"]["kv3_gg_H"] == pytest.approx(k, rel=1e-9)
        pts = [p for p in P["modes"]["zweifel"]["points"] if p["status"] == "ok"]
        p1 = next(p for p in pts if p["k"] == 1.0)
        pg = min(pts, key=lambda p: abs(p["k"] - k))
        assert abs(pg["k"] - k) < 1e-6
        assert h_gg < pg["H_last_mm"] < 1.1 * h_gg          # T41 под мощность пересчитан: высота ≈ k·H, не точно
        for f in H.FEATS:
            S = (pg["d_eta_pp"] - p1["d_eta_pp"]) / (fv[f](pg) - fv[f](p1))
            R = RES["physical_vs_fit"][c][f]
            assert R["S_model"] == pytest.approx(S, rel=1e-9)
            assert S > 0                                              # модель: короче лопатка - ниже КПД и ниже ошибка
            for s in H.DECISION_SAMPLES:
                F = RES["fits"][c]["d_eta"]["work"][f][s]
                lo, hi = F["ci_t"]
                assert R[s]["b"] == F["b"] and R[s]["S_inside_ci_t"] == (lo <= S <= hi)
                assert R[s]["zero_inside_ci_t"] == (lo <= 0 <= hi)
                assert R[s]["true_sensitivity_ci"] == pytest.approx([S - hi, S - lo], rel=1e-12)


def test_physical_monotonic_in_height():
    """выше лопатка - меньше потеря на зазор, выше КПД турбины и ошибка (оптимизм) модели; k = 1 - основное решение"""
    for c in H.CHAINS:
        for mode in ("zweifel", "fixed_z"):
            pts = [p for p in RES["physical"]["chains"][c]["modes"][mode]["points"] if p["status"] == "ok"]
            assert [p["k"] for p in pts] == sorted(p["k"] for p in pts) and len(pts) >= 6
            for a, b in zip(pts, pts[1:]):
                assert b["H_last_mm"] > a["H_last_mm"] and b["d_eta_tc_mean"] < a["d_eta_tc_mean"]
                assert b["eta_turb"] > a["eta_turb"] and b["d_eta_pp"] > a["d_eta_pp"]
            k1 = next(p for p in pts if p["k"] == 1.0)
            assert k1["d_eta_pp"] == pytest.approx(BY["taurus60:GS"][c]["d_eta_pp"], abs=1e-4)   # brentq по T41, xtol 0,01 K
        zw = RES["physical"]["chains"][c]["modes"]["zweifel"]["points"]
        fz = RES["physical"]["chains"][c]["modes"]["fixed_z"]["points"]
        assert all(0.95 < p["AR_R_min"] < 1.2 for p in zw)              # путь цепочки держит удлинение (Цвейфель при H/b 1,3)
        assert all(b["AR_R_min"] > a["AR_R_min"] for a, b in zip(fz, fz[1:]))       # прежние лопатки: удлинение растёт с высотой
        assert fz[0]["AR_R_min"] < 0.5 and fz[-1]["AR_R_min"] > 1.3


# =========================================================================== кандидаты и ранжирование
def test_candidate_population_matches_csv_and_remerge():
    rows = [r for r in csv.DictReader(open(H.L1_CSV, encoding="utf-8")) if r["feasible"] == "1"]
    C = RES["candidates"]["list"]
    assert [c["j"] for c in C] == [int(r["j"]) for r in rows] and len(C) == 207
    assert [c["eta_el"] for c in C] == [float(r["eta_el"]) for r in rows]
    rem = H.load(H.L1_REMERGE)
    assert sum(c["eligible_life"] for c in C) == rem["counts"]["feasible_after"] == 151
    assert {c["j"] for c in C if not c["eligible_life"]} == {r["j"] for r in rem["rejected"]}
    assert max(abs(c["eta_el"] - c["eta_el_solved"]) for c in C) < 1e-3          # CSV округлён до 0,001
    for c in C:
        assert c["turbines"][-1]["kind"] == "pt" and c["turbines"][-1]["axial"]
        assert c["turbines"][0]["axial"] == (c["turb"] == "О")


def test_candidates_resolved_sample():
    """четыре варианта (лучший по КПД, осевой и радиальный ГГ, снятый правилом ресурса) пересчитываются solve_l1 заново и
    совпадают с итогом; признак ресурса читается из файла слияния заново"""
    C = {c["j"]: c for c in RES["candidates"]["list"]}
    rej = {r["j"] for r in H.load(H.L1_REMERGE)["rejected"]}
    best = max(C.values(), key=lambda c: c["eta_el"])["j"]
    rad = next(c["j"] for c in C.values() if c["turb"] != "О")
    ax = next(c["j"] for c in C.values() if c["turb"] == "О" and c["j"] != best)
    dead = max((c for c in C.values() if c["j"] in rej), key=lambda c: c["eta_el"])["j"]
    js = [best, rad, ax, dead]
    assert len(set(js)) == 4 and dead not in (best, rad, ax)
    got = H.candidates(js=js)
    assert sorted(g["j"] for g in got) == sorted(js)
    for g in got:
        assert g["eligible_life"] == (g["j"] not in rej)
        close(H.clean(g), C[g["j"]], rel=1e-9, abs_=1e-12)
    assert not next(g for g in got if g["j"] == dead)["eligible_life"]


def _rank(cands, delta, top, shift):
    order0 = sorted(cands, key=lambda c: (-c["eta_el"], c["j"]))
    order1 = sorted(cands, key=lambda c: (-(c["eta_el"] + delta[c["j"]]), c["j"]))
    p0 = {c["j"]: i for i, c in enumerate(order0)}
    p1 = {c["j"]: i for i, c in enumerate(order1)}
    top0 = [c["j"] for c in order0[:top]]
    sh = np.array([p1[j] - p0[j] for j in top0])
    return dict(moved_gt=int(np.sum(np.abs(sh) > shift)), left_top=len(set(top0) - {c["j"] for c in order1[:top]}),
                worse=int(np.sum(sh > 0)), better=int(np.sum(sh < 0)), max_abs_shift=int(np.max(np.abs(sh))))


def _corr(c, f, b, xref):
    ax = [t for t in c["turbines"] if t["axial"]]
    W = sum(t["w"] for t in c["turbines"])
    fv = {"H_mm": lambda t: t["H_m"] * 1e3, "lnH": lambda t: math.log(t["H_m"] * 1e3), "H_Dm": lambda t: t["H_m"] / t["Dm"]}[f]
    wa = sum(t["w"] for t in ax)
    return -b * (wa / W) * (sum(t["w"] * fv(t) for t in ax) / wa - xref)


def test_ranking_independent():
    p = RES["params"]
    C = RES["candidates"]["list"]
    for pn, pop in (("eligible_after_life", [c for c in C if c["eligible_life"]]), ("feasible_before_life", C)):
        R = RES["ranking"]["populations"][pn]
        assert R["n"] == len(pop) and R["n_radial_gg"] == sum(1 for c in pop if c["turb"] != "О")
        a = R["applied"]
        assert (a["moved_gt"], a["left_top"], a["worse"], a["better"], a["max_abs_shift"]) == (0, 0, 0, 0, 0)
        for f in H.FEATS:
            F = RES["fits"]["L1"]["d_eta"]["work"][f]["all"]
            for lab, b in (("point", F["b"]), ("ci_t_lo", F["ci_t"][0]), ("ci_t_hi", F["ci_t"][1])):
                d = {c["j"]: _corr(c, f, b, F["x_mean"]) for c in pop}
                exp = _rank(pop, d, p["top_n"], p["rank_shift"])
                got = R["whatif"][f][lab]
                assert {k: got[k] for k in exp} == exp, (pn, f, lab)
                assert got["worse"] + got["better"] + got["same"] == p["top_n"]
                assert got["corr_range_pp"] == pytest.approx([min(d.values()), max(d.values())], rel=1e-10)
    close(H.clean(H.ranking(C, RES["fits"], RES["decision"])), RES["ranking"])


def test_rank_changes_fixture():
    """FIXTURE: 6 вариантов, лучшие 3; поправка поднимает шестой на первое место - выбывает третий"""
    FIXTURE_C = [dict(j=j, eta_el=v) for j, v in enumerate([40.0, 39.0, 38.0, 37.0, 36.0, 35.0])]
    d = {c["j"]: 0.0 for c in FIXTURE_C}
    d[5] = 6.0
    r = H.rank_changes(FIXTURE_C, d, top=3, shift=0)
    assert (r["left_top"], r["moved_gt"], r["worse"], r["better"], r["max_abs_shift"]) == (1, 3, 3, 0, 1)
    assert r["corr_range_pp"] == [0.0, 6.0]


def test_inputs_hashes_current():
    """итог посчитан на текущих входах (иначе - перезапустить скрипт)"""
    for x in RES["inputs"]:
        p = os.path.join(H.REPO, x["file"])
        if x["file"].endswith("l1_height_correction.py"):
            continue                                   # сам скрипт: правка без пересчёта ловят тесты пересчёта выше
        assert H._sha(p) == x["sha256"], x["file"]
