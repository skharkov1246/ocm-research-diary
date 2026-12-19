"""Тест l1_height_correction.py: md - из JSON побайтно; таблица - из l1_on_oem_passports.json; подбор пересчитывается
независимым кодом (numpy, матрица влияния для LOO, таблица квантилей t); FIXTURE-случаи LOO, бутстрепа, правила исключения и
решения; применение к KV-3 и ранжирование - своим кодом теста; вывод для владельца и сводки md сверяются с числами, которые
тест считает сам (свой формат чисел, свои подборы), а не с кодом модуля.

Запуск из корня репозитория: python3 -m pytest -q routes/gtu/validation/test_l1_height_correction.py
"""
import copy
import csv
import functools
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
    for s in RES["conclusion"]:          # каждый пункт - одно предложение: точка только в конце (кроме «п. п.»; десятичные - запятая)
        assert s.endswith(".") and ". " not in s[:-1].replace("п. п.", "пп"), s[:80]


def test_conclusion_wording_follows_data():
    """формулировки вывода выбираются по числам (FIXTURE): поддержанная поправка - другой глагол; интервал без нуля - другой
    заголовок; интервал, содержащий S и не 0, - другая фраза «что исключено»"""
    r = copy.deepcopy(RES)
    r["decision"]["L1"]["selected"] = "lnH"          # FIXTURE: подменённое решение
    s = H.conclusion(r)
    assert "правило поправки прошли не все записи" in s[0] and " становится " in s[2] and " остаётся " not in s[2]
    assert RES["conclusion"][0].startswith("Наклон ошибки уровня 1 по высоте лопаток от нуля не отличим:")
    assert " остаётся " in RES["conclusion"][2]
    r = copy.deepcopy(RES)
    r["fits"]["L1"]["d_eta"]["work"]["lnH"]["all"]["ci_t"] = [0.5, 4.0]        # FIXTURE: 9 точек - ноль вне интервала
    assert H.conclusion(r)[0].startswith("Наклон ошибки уровня 1 по высоте лопаток отличим от нуля не на всех выборках:")
    r["fits"]["L1"]["d_eta"]["work"]["lnH"]["no_max_abs"]["ci_t"] = [0.5, 4.0]  # FIXTURE: и без точки
    assert H.conclusion(r)[0].startswith("Наклон ошибки уровня 1 по высоте лопаток отличим от нуля:")
    r = copy.deepcopy(RES)
    p = r["physical_vs_fit"]["L1"]["lnH"]["all"]
    p["zero_inside_ci_t"], p["S_inside_ci_t"] = False, True                      # FIXTURE
    assert "содержит S, но не 0 — верная надбавка исключена" in H.conclusion(r)[1]
    p["zero_inside_ci_t"], p["S_inside_ci_t"] = False, False                     # FIXTURE
    assert "не содержит ни 0, ни S" in H.conclusion(r)[1]
    r = copy.deepcopy(RES)
    r["anchor_check"]["chains"]["L1"]["lnH"]["all"]["ci_t"] = [0.4, 5.0]          # FIXTURE: и на всех точках больше нуля
    r["anchor_check"]["chains"]["L1"]["lnH"]["all"]["excludes_0"] = True
    assert "оптимизм есть и у коротких лопаток, и высотой он не объясняется" in H.conclusion(r)[1]
    r = copy.deepcopy(RES)
    r["sign_check"]["L1"]["by_feat"]["lnH"]["sign_set_by_class_K"] = False      # FIXTURE
    assert "его задают" not in H.conclusion(r)[0] and "без машин класса охлаждения K (" in H.conclusion(r)[0]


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
            assert row[c]["cool"] == ch[c]["cool"]
        assert row["generator"] == pp["generator"] and row["model"] == pp["model"].split(" (")[0]
    assert n == RES["table"]["n"] == 9
    for e in RES["table"]["excluded"]:
        r = next(x for x in PJ["records"] if x["passport"]["id"] == e["id"])
        for c in ("L1", "L1raw"):
            ch = r["chains"][c]
            src = ch if "status" in ch else ch["eps_kv3"]
            assert e["status"][c] == src["status"] != "ok" and e["reason"][c] == src["reason"]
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


def test_module_checks_recomputed():
    """функции модуля на таблице и подборах итога дают сохранённые sign_check, anchor_check и boot_seed_check (правка кода без
    пересчёта итога видна и без проверки хешей)"""
    rows = RES["table"]["rows"]
    sc = H.clean(H.sign_check(rows, RES["fits"]))
    close(sc, RES["sign_check"], rel=1e-9, abs_=1e-12)
    close(H.clean(H.anchor_check(PJ, rows, RES["fits"], RES["sign_check"])), RES["anchor_check"], rel=1e-9, abs_=1e-12)
    close(H.clean(H.boot_seed_check(rows, RES["fits"])), RES["boot_seed_check"])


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
    # FIXTURE: интервал t без нуля и LOO лучше, но интервал бутстрепа содержит нуль - не поддержана
    fits["L1"]["d_eta"]["work"]["H_mm"]["no_max_abs"] = dict(good, ci_boot=[-0.001, 0.028], ci_boot_excludes_0=False)
    d = H.decision(fits)
    assert not d["L1"]["per_feature"]["H_mm"]["supported"] and d["L1"]["selected"] is None
    assert d["L1"]["per_feature"]["H_mm"]["ci_t_excludes_0"] == [True, True]
    # FIXTURE: оба интервала без нуля, но LOO хуже константы - не поддержана
    fits["L1"]["d_eta"]["work"]["H_mm"]["no_max_abs"] = dict(good, loo_rmse=1.1, loo_better=False)
    assert H.decision(fits)["L1"]["selected"] is None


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


def test_loo_fixture_exact_tie_not_worse():
    """FIXTURE x = 0, 1, 2, 1; y = 0, 3, 0, 5: без точки 2 и без точки 4 наклон остальных ровно 0 (Sxy = 0), прогноз модели равен
    среднему остальных - остатки модели и нулевой совпадают точно (4/3 и 4) и «хуже» не считаются; без точек 1 и 3 наклон −4 и +4,
    остаток −8 против −8/3 - хуже. Итого хуже 2 из 4"""
    FIXTURE_X, FIXTURE_Y = [0.0, 1.0, 2.0, 1.0], [0.0, 3.0, 0.0, 5.0]
    lo = H.loo(FIXTURE_X, FIXTURE_Y)
    assert lo["resid"] == pytest.approx([-8.0, 4.0 / 3.0, -8.0, 4.0]) and lo["resid"][3] == lo["resid_null"][3] == 4.0
    assert lo["resid"][1] == lo["resid_null"][1]
    assert lo["n_worse"] == 2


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
        sec = P["modes"]["zweifel"]["secant"]["kv3_gg_H"]
        S_ln = (pg["d_eta_pp"] - p1["d_eta_pp"]) / (math.log(pg["H_last_mm"]) - math.log(p1["H_last_mm"]))
        assert sec["H_reached_mm"] == pg["H_last_mm"] and sec["H_target_mm"] == pytest.approx(h_gg, rel=1e-12)
        assert sec["delta_at_target_pp"] == pytest.approx(S_ln * (math.log(h_gg) - math.log(p1["H_last_mm"])), rel=1e-9)
        assert abs(sec["delta_at_target_pp"]) > abs(sec["delta_pp"])          # KV-3 ниже достигнутой высоты - изменение больше
        for mode in ("zweifel", "fixed_z"):
            q = [p for p in P["modes"][mode]["points"] if p["status"] == "ok"]
            q1 = next(p for p in q if p["k"] == 1.0)
            dv = [p["H_last_mm"] / (p["k"] * q1["H_last_mm"]) - 1 for p in q if p["k"] != 1.0]
            assert P["modes"][mode]["H_dev_vs_kH"] == pytest.approx([min(dv), max(dv)], rel=1e-12)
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
    names = [x["file"] for x in RES["inputs"]]
    assert any(f.endswith("validation/l1_height_correction.py") for f in names)      # и сам скрипт: правка без пересчёта видна
    for x in RES["inputs"]:
        assert H._sha(os.path.join(H.REPO, x["file"])) == x["sha256"], x["file"]


# =========================================================================== независимые сверки: свои таблица, формат, подборы
def fmt(x, d=2, sign=True):
    """свой формат чисел теста: знак, десятичная запятая, минус U+2212"""
    t = ("%+.*f" if sign else "%.*f") % (d, x)
    return t.replace("-", "\u2212").replace(".", ",")


def fiv(lo, hi, d=2):
    return f"{fmt(lo, d)}\u2026{fmt(hi, d)}"


def own_name(pp):
    return pp["model"].split(" (")[0] + " " + str(pp["variant"]).replace(" MW", "").replace(".", ",")


def own_rows():
    """таблица теста прямо из итога L04: ошибка, класс охлаждения, признаки по работе турбин"""
    out = {}
    for r in PJ["records"]:
        ch, pp = r["chains"], r["passport"]
        if not all((ch.get(c) or {}).get("status") == "ok" for c in ("L1", "L1raw")):
            continue
        d = dict(pp=pp, name=own_name(pp))
        for c in ("L1", "L1raw"):
            ts = []
            for key, ri, ns in (("l1_gg", 0, pp["n_gg"]), ("l1_pt", 1, pp["n_pt"])):
                t = ch[c]["aux"].get(key)
                if t:
                    U = math.pi * t["Dm"] * pp["rpm"][ri] / 60
                    ts.append((ns * t["psi"] * U * U, t["H_last"], t["Dm"]))
            W = sum(w for w, _, _ in ts)
            d[c] = dict(y=ch[c]["d_eta_pp"], cool=ch[c]["cool"], H_mm=sum(w * h * 1e3 for w, h, _ in ts) / W,
                        lnH=sum(w * math.log(h * 1e3) for w, h, _ in ts) / W, H_Dm=sum(w * h / m for w, h, m in ts) / W)
        out[pp["id"]] = d
    return out


OWN = own_rows()


def own_xy(c, f, ids):
    return [OWN[i][c][f] for i in ids], [OWN[i][c]["y"] for i in ids]


def own_drop(c):
    ids = list(OWN)
    k = max(ids, key=lambda i: abs(OWN[i][c]["y"]))
    return [i for i in ids if i != k], k


def own_line_at(x, y, x0):
    """значение прямой МНК в x0 и интервал среднего по t: дисперсия v·(XᵀX)⁻¹·v·s²"""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    X = np.column_stack([np.ones(n), x])
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    e = y - X @ beta
    v = np.array([1.0, x0])
    se = math.sqrt((e @ e) / (n - 2) * (v @ np.linalg.inv(X.T @ X) @ v))
    p = float(v @ beta)
    return p, p - T975[n - 2] * se, p + T975[n - 2] * se


@functools.lru_cache(maxsize=None)
def _idx(seed, n, B):
    rng = random.Random(seed)
    return np.array([[rng.randrange(n) for _ in range(n)] for _ in range(B)])


def boot_vec(x, y, seed, B, ci):
    """бутстреп пар векторно (та же последовательность random.Random(seed), наклон - формулой numpy)"""
    x, y = np.asarray(x, float), np.asarray(y, float)
    I = _idx(seed, len(x), B)
    X, Y = x[I], y[I]
    ok = np.ptp(X, axis=1) > 0
    xc = X[ok] - X[ok].mean(1, keepdims=True)
    yc = Y[ok] - Y[ok].mean(1, keepdims=True)
    b = (xc * yc).sum(1) / (xc * xc).sum(1)
    return list(np.percentile(b, [100 * (1 - ci) / 2, 100 * (1 + ci) / 2], method="linear")), int((~ok).sum())


@functools.lru_cache(maxsize=None)
def own_boot_flags():
    """флаг «интервал бутстрепа не содержит нуля» всех 144 вариантов при каждом зерне проверки - кодом теста"""
    p = RES["params"]
    out = {}
    for c in H.CHAINS:
        for yv in H.YVARS:
            for how in H.DEFS:
                for f in H.FEATS:
                    for s in H.SAMPLES:
                        x, y = _xy(c, yv, how, f, RES["fits"][c][yv][how][f][s]["ids"])
                        fl = []
                        for sd in p["boot_seeds_check"]:
                            q, _ = boot_vec(x, y, sd, p["boot_B"], p["ci"])
                            fl.append(bool(q[0] > 0 or q[1] < 0))
                        out["|".join((c, yv, how, f, s))] = tuple(fl)
    return out


def own_S(c):
    """собственный наклон модели в ln H (секущая k = 1 → точка высоты ГГ KV-3) и точки - из точек physical"""
    P = RES["physical"]["chains"][c]
    h_gg = H.load(H.KV3_GEOM)["fixed_state"]["stages"]["GG1"]["H3_mm"]
    k = h_gg / (OWN["taurus60:GS"][c]["H_mm"])
    pts = [p for p in P["modes"]["zweifel"]["points"] if p["status"] == "ok"]
    p1 = next(p for p in pts if p["k"] == 1.0)
    pg = min(pts, key=lambda p: abs(p["k"] - k))
    return (pg["d_eta_pp"] - p1["d_eta_pp"]) / (math.log(pg["H_last_mm"]) - math.log(p1["H_last_mm"])), p1, pg, h_gg


def own_kv3_lnH():
    st = H.load(H.KV3_GEOM)["fixed_state"]["stages"]
    wg, wp = st["GG1"]["work_kJ_kg"], st["PT1"]["work_kJ_kg"] + st["PT2"]["work_kJ_kg"]
    return ((wg * math.log(st["GG1"]["H3_mm"]) + wp * math.log(st["PT2"]["H3_mm"])) / (wg + wp),
            (wg * st["GG1"]["H3_mm"] + wp * st["PT2"]["H3_mm"]) / (wg + wp), st["GG1"]["H3_mm"], st["PT2"]["H3_mm"])


def test_own_table_matches_module_rows():
    assert list(OWN) == [r["id"] for r in RES["table"]["rows"]]
    for i, d in OWN.items():
        for c in ("L1", "L1raw"):
            for f in H.FEATS:
                assert BY[i][c]["feat"]["work"][f] == pytest.approx(d[c][f], rel=1e-12)


def test_conclusion_independent_numbers():
    """каждое число и каждая выбранная формулировка вывода - из подборов и чтения файлов кодом теста"""
    s1, s2, s3, s4 = RES["conclusion"]
    p = RES["params"]
    c = "L1"
    ids = list(OWN)
    ids8, dk = own_drop(c)
    dn = OWN[dk]["name"]
    o9, o8 = oracle(*own_xy(c, "lnH", ids)), oracle(*own_xy(c, "lnH", ids8))
    q9, _ = boot_vec(*own_xy(c, "lnH", ids), p["boot_seed"], p["boot_B"], p["ci"])
    q8, _ = boot_vec(*own_xy(c, "lnH", ids8), p["boot_seed"], p["boot_B"], p["ci"])
    z9, z8 = o9["ci_t"][0] <= 0 <= o9["ci_t"][1], o8["ci_t"][0] <= 0 <= o8["ci_t"][1]
    assert z9 and z8
    assert s1.startswith("Наклон ошибки уровня 1 по высоте лопаток от нуля не отличим: ")
    assert (f"{fmt(o9['b'])} п. п. на единицу ln H, 95 % интервал {fiv(*o9['ci_t'])} (бутстреп {fiv(*q9)}) на {len(ids)} точках "
            f"и {fmt(o8['b'])}, интервал {fiv(*o8['ci_t'])} (бутстреп {fiv(*q8)}) без {dn};") in s1
    assert ("; знак минус — только точечная оценка" if o9["b"] < 0 else "; знак плюс — только точечная оценка") in s1
    kids = [i for i in ids if OWN[i][c]["cool"] == "K"]
    nk = [i for i in ids if i not in kids]
    ok_ = oracle(*own_xy(c, "lnH", nk))
    drives = ok_["ci_t"][0] <= 0 <= ok_["ci_t"][1] and abs(ok_["b"]) < abs(o9["b"]) / 2
    assert drives and len(kids) == 2
    assert (f"его задают две машины класса охлаждения K ({' и '.join(OWN[i]['name'] for i in kids)}): без них {fmt(ok_['b'])} "
            f"({fiv(*ok_['ci_t'])}) на {len(nk)} точках;") in s1
    assert (f"ско LOO {fmt(o9['loo_rmse'], 2, False)} против {fmt(o9['loo_rmse_null'], 2, False)} у константы на {len(ids)} точках и "
            f"{fmt(o8['loo_rmse'], 2, False)} против {fmt(o8['loo_rmse_null'], 2, False)} без {dn}.") in s1
    assert "не уменьшает" in s1 and o9["loo_rmse"] >= o9["loo_rmse_null"] and o8["loo_rmse"] >= o8["loo_rmse_null"]
    # что исключено: b = 0 (надбавка верна) и b = S (надбавка целиком ложна)
    S, p1, pg, h_gg = own_S(c)
    key = {(True, True): "содержит и 0, и S", (True, False): "содержит 0, но не S", (False, True): "содержит S, но не 0",
           (False, False): "не содержит ни 0, ни S"}
    assert f"S = {fmt(S)} п. п. на единицу ln H" in s2
    for o in (o9, o8):
        lo, hi = o["ci_t"]
        assert f"({fiv(lo, hi)}) {key[(lo <= 0 <= hi, lo <= S <= hi)]}" in s2
    assert (f"S − b — {fiv(S - o9['ci_t'][1], S - o9['ci_t'][0])} на {len(ids)} точках и "
            f"{fiv(S - o8['ci_t'][1], S - o8['ci_t'][0])} без {dn}") in s2
    # средний оптимизм у высоты опорной ступени
    h0 = PJ["l1_anchor"]["H3_m"] * 1e3
    a9, a8 = own_line_at(*own_xy(c, "lnH", ids), math.log(h0)), own_line_at(*own_xy(c, "lnH", ids8), math.log(h0))

    def vs0(lo, hi):
        return "больше нуля" if lo > 0 else ("меньше нуля" if hi < 0 else "от нуля не отличима")
    assert (f"({fmt(np.mean(own_xy(c, 'lnH', ids)[1]))} п. п. на {len(ids)} точках, {fmt(np.mean(own_xy(c, 'lnH', ids8)[1]))} "
            f"без {dn})") in s2
    assert (f"({fmt(h0, 1, False)} мм, надбавка модели за высоту там нулевая) — {fmt(a9[0])} ({fiv(a9[1], a9[2])}) на {len(ids)} "
            f"точках, {vs0(a9[1], a9[2])}, и {fmt(a8[0])} ({fiv(a8[1], a8[2])}) без {dn}, {vs0(a8[1], a8[2])}:") in s2
    assert (a8[1] > 0) == (f"без {dn} оптимизм есть и у коротких лопаток" in s2)
    # KV-3 против Taurus 60 GS: числа L04 прямо из файла
    vc = PJ["verdict"]["claim"]
    assert (f"остаётся {fmt(vc['calibrated']['like_for_like_adv_pp'])} (L1) / {fmt(vc['raw']['like_for_like_adv_pp'])} (L1raw) / "
            f"{fmt(vc['raw']['like_for_like_gg_match_pp'])} (gg_match) п. п.;") in s3
    fk, Hw, hg, hp = own_kv3_lnH()
    dfc, dfr = fk - OWN["taurus60:GS"]["L1"]["lnH"], fk - OWN["taurus60:GS"]["L1raw"]["lnH"]
    r9 = oracle(*own_xy("L1raw", "lnH", ids))
    Sr = own_S("L1raw")[0]
    assert (f"сдвинула бы её на {fmt(-o9['b'] * dfc)} / {fmt(-r9['b'] * dfr)}, по 95 % интервалу — на "
            f"{fiv(*sorted([-o9['ci_t'][0] * dfc, -o9['ci_t'][1] * dfc]))} / {fiv(*sorted([-r9['ci_t'][0] * dfr, -r9['ci_t'][1] * dfr]))}"
            f" п. п., а если бы вся надбавка модели за длинные лопатки была ложной — на {fmt(-S * dfc)} / {fmt(-Sr * dfr)} "
            "(оценка)") in s3
    H60 = OWN["taurus60:GS"]["L1"]["H_mm"]
    assert (f"средняя по работе лопатка {fmt(Hw, 0, False)} мм (ГГ {fmt(hg, 0, False)} мм, последняя СТ {fmt(hp, 0, False)} мм) "
            f"{'короче' if Hw < H60 else 'длиннее'}, чем у Taurus 60 GS ({fmt(H60, 0, False)} мм)") in s3
    assert (f"({fmt(h_gg, 1, False)} мм) ошибка L1 по собственной секущей модели меняется на "
            f"{fmt(S * (math.log(h_gg) - math.log(p1['H_last_mm'])))} п. п. (в расчёте достигнуто {fmt(pg['H_last_mm'], 1, False)} мм: "
            f"{fmt(pg['d_eta_pp'] - p1['d_eta_pp'])})") in s3
    # SGT-100: почему нет разности той же моделью
    pp = OWN[dk]["pp"]
    fam = pp["model"].split(" (")[0]
    uns = [r for r in PJ["records"] if r["passport"]["model"].split(" (")[0] == fam and r["chains"]["L1"].get("status") != "ok"]
    assert len(uns) == 2
    assert (f"с {fam} разности той же моделью нет: {' и '.join(own_name(r['passport']) for r in uns)} уровнем 1 не решены "
            f"({uns[0]['chains']['L1']['reason']})") in s3
    assert ("механический привод (мощность на валу, не на клеммах)" in s3) == (not pp["generator"]) and not pp["generator"]
    assert (f"(ско {fmt(vc['calibrated']['tool_err_sd_pp'], 2, False)} / {fmt(vc['raw']['tool_err_sd_pp'], 2, False)}, без неё "
            f"{fmt(vc['calibrated']['without_max_abs']['sd_pp'], 2, False)} / {fmt(vc['raw']['without_max_abs']['sd_pp'], 2, False)})"
            ) in s3
    j = ids.index(dk)
    assert (f"остаток перекрёстной проверки {fmt(o9['e_loo'][j])} п. п. с поправкой на высоту и {fmt(o9['e_null'][j])} без неё."
            ) in s3
    # ранжирование - своим кодом
    pop = [x for x in RES["candidates"]["list"] if x["eligible_life"]]
    xm = float(np.mean(own_xy(c, "lnH", ids)[0]))
    rr = {lab: _rank(pop, {x["j"]: _corr(x, "lnH", b, xm) for x in pop}, p["top_n"], p["rank_shift"])
          for lab, b in (("point", o9["b"]), ("lo", o9["ci_t"][0]), ("hi", o9["ci_t"][1]))}
    pt = rr["point"]
    assert (f"Ранжирование допустимых вариантов уровня 1 KV-3 ({len(pop)}) не меняется — поправка не поддержана; справочно, при "
            f"точечном наклоне из {p['top_n']} лучших больше чем на {p['rank_shift']} мест сдвинулись бы {pt['moved_gt']} (место хуже "
            f"у {pt['worse']}) и выбыли бы {pt['left_top']}, на краях интервала — до {max(rr['lo']['moved_gt'], rr['hi']['moved_gt'])} "
            f"(место хуже — до {max(rr['lo']['worse'], rr['hi']['worse'])}) и до {max(rr['lo']['left_top'], rr['hi']['left_top'])}"
            ) in s4


def test_boot_seed_check_independent():
    """флаги бутстрепа всех вариантов при десяти зёрнах, счёт по зёрнам и неустойчивые основные строки - кодом теста"""
    B = RES["boot_seed_check"]
    p = RES["params"]
    assert B["seeds"] == p["boot_seeds_check"] and p["boot_seed"] in B["seeds"] and len(set(B["seeds"])) == 10
    own = own_boot_flags()
    assert set(own) == set(B["flags"]) and len(own) == 144
    for k, v in own.items():
        assert tuple(B["flags"][k]) == v, k
    cnt = [sum(1 for v in own.values() if v[i]) for i in range(len(B["seeds"]))]
    assert B["counts"] == cnt and (B["count_min"], B["count_max"]) == (min(cnt), max(cnt))
    i0 = B["seeds"].index(p["boot_seed"])
    assert cnt[i0] == RES["variant_counts"]["ci_boot_excludes_0"]
    prim = {f"{c}|d_eta|work|{f}|{s}" for c in H.CHAINS for f in H.FEATS for s in ("all", "no_max_abs")}
    assert set(B["primary"]) == prim
    assert sorted(B["primary_unstable"]) == sorted(k for k in prim if len(set(own[k])) > 1)
    assert min(cnt) < max(cnt)          # край у нуля зависит от зерна (замечание сверки: 15 при основном, 14 при другом)


def test_oracle_bootstrap_all_variants():
    """интервал бутстрепа всех 144 вариантов при основном зерне - векторным кодом теста"""
    p = RES["params"]
    for c in H.CHAINS:
        for yv in H.YVARS:
            for how in H.DEFS:
                for f in H.FEATS:
                    for s in H.SAMPLES:
                        r = RES["fits"][c][yv][how][f][s]
                        q, deg = boot_vec(*_xy(c, yv, how, f, r["ids"]), p["boot_seed"], p["boot_B"], p["ci"])
                        assert r["ci_boot"] == pytest.approx(q, rel=1e-7, abs=1e-10) and r["boot_n_degenerate"] == deg


def test_variant_counts_and_md_summaries_independent():
    """счёт вариантов (свой цикл по флагам, пересчитанным оракулом), сводки md о бутстрепе и высоте точек физической проверки"""
    own = own_boot_flags()
    i0 = RES["params"]["boot_seeds_check"].index(RES["params"]["boot_seed"])
    n = n_t = n_b = n_loo = n_all = n_pos = 0
    for c in H.CHAINS:
        for yv in H.YVARS:
            for how in H.DEFS:
                for f in H.FEATS:
                    for s in H.SAMPLES:
                        o = oracle(*_xy(c, yv, how, f, RES["fits"][c][yv][how][f][s]["ids"]))
                        te = o["ci_t"][0] > 0 or o["ci_t"][1] < 0
                        be = own["|".join((c, yv, how, f, s))][i0]
                        lb = o["loo_rmse"] < o["loo_rmse_null"]
                        n, n_t, n_b, n_loo = n + 1, n_t + te, n_b + be, n_loo + lb
                        n_all += te and be and lb
                        n_pos += o["b"] > 0
    assert RES["variant_counts"] == dict(n=n, ci_t_excludes_0=n_t, ci_boot_excludes_0=n_b, loo_better=n_loo, all_three=n_all,
                                         slope_positive=n_pos)
    md = open(H.MD, encoding="utf-8").read()
    assert (f"интервал t не содержит нуля у {n_t}, бутстрепа — у {n_b}, ско LOO меньше нулевой у {n_loo}, всё сразу — у {n_all}; "
            f"наклон положительный (длинные лопатки — больше оптимизм) у {n_pos} из {n}, но все варианты считаны на тех же "
            f"{len(OWN)} машинах") in md
    cnt = [sum(1 for v in own.values() if v[i]) for i in range(len(next(iter(own.values()))))]
    prim = [f"{c}|d_eta|work|{f}|{s}" for c in H.CHAINS for f in H.FEATS for s in ("all", "no_max_abs")]
    nu = sum(1 for k in prim if len(set(own[k])) > 1)
    assert (f"интервал бутстрепа не содержит нуля у {min(cnt)}–{max(cnt)} вариантов (у основного зерна — {cnt[i0]}); у основных "
            f"строк таблицы флаг меняется с зерном у {nu} из {len(prim)}") in md
    dn = OWN[own_drop("L1")[1]]["name"]
    p = RES["params"]
    nar = {}
    for s in ("all", "no_max_abs"):
        nar[s] = 0
        for c in H.CHAINS:
            for f in H.FEATS:
                x, y = _xy(c, "d_eta", "work", f, RES["fits"][c]["d_eta"]["work"][f][s]["ids"])
                q, _ = boot_vec(x, y, p["boot_seed"], p["boot_B"], p["ci"])
                o = oracle(x, y)
                nar[s] += (q[1] - q[0]) < (o["ci_t"][1] - o["ci_t"][0])
    assert (f"интервал бутстрепа уже интервала t у {nar['all']} из 6 строк «все» и у {nar['no_max_abs']} из 6 строк «без {dn}» "
            "(у остальных шире)") in md
    assert nar["no_max_abs"] < 6          # замечание сверки: «уже» было неверно для строк без точки
    dv = []
    for c in H.CHAINS:
        q = [x for x in RES["physical"]["chains"][c]["modes"]["zweifel"]["points"] if x["status"] == "ok"]
        q1 = next(x for x in q if x["k"] == 1.0)
        dv += [x["H_last_mm"] / (x["k"] * q1["H_last_mm"]) - 1 for x in q if x["k"] != 1.0]
    assert f"отличается от k·H(k = 1) на {fmt(min(dv) * 100, 1)}…{fmt(max(dv) * 100, 1)} %" in md


def test_md_seed_sentence_fixture():
    """FIXTURE: подменённые счёты по зёрнам (все разные) - md берёт счёт основного зерна, а не первого или последнего"""
    r = copy.deepcopy(RES)
    B = r["boot_seed_check"]
    FIXTURE_COUNTS = [101 + 7 * i for i in range(len(B["seeds"]))]
    B["counts"], B["count_min"], B["count_max"] = FIXTURE_COUNTS, min(FIXTURE_COUNTS), max(FIXTURE_COUNTS)
    B["seeds"] = B["seeds"][3:] + B["seeds"][:3]          # FIXTURE: основное зерно - не первое и не последнее
    i0 = B["seeds"].index(r["params"]["boot_seed"])
    assert 0 < i0 < len(B["seeds"]) - 1
    m = H.md(r)
    assert (f"интервал бутстрепа не содержит нуля у {min(FIXTURE_COUNTS)}–{max(FIXTURE_COUNTS)} вариантов (у основного зерна — "
            f"{FIXTURE_COUNTS[i0]})") in m


def test_sign_check_independent():
    """подбор без машин класса K, наклон без каждой одной точки и признак «знак задают машины класса K» - кодом теста"""
    p = RES["params"]
    for c in H.CHAINS:
        ids = list(OWN)
        kids = [i for i in ids if OWN[i][c]["cool"] == "K"]
        nk = [i for i in ids if i not in kids]
        S = RES["sign_check"][c]
        assert S["class_K_ids"] == kids and S["class_K_names"] == [OWN[i]["name"] for i in kids]
        assert sorted(kids) == ["sgt100:MD5.7", "taurus65:GS"]
        for f in H.FEATS:
            R = S["by_feat"][f]
            x, y = own_xy(c, f, nk)
            o = oracle(x, y)
            k = R["no_class_K"]
            assert k["ids"] == nk and k["n"] == len(nk)
            for q in ("a", "b", "loo_rmse", "loo_rmse_null"):
                assert k[q] == pytest.approx(o[q], rel=1e-7, abs=1e-10)
            assert k["ci_t"] == pytest.approx(o["ci_t"], rel=1e-5, abs=1e-8)
            assert k["ci_boot"] == pytest.approx(boot_vec(x, y, p["boot_seed"], p["boot_B"], p["ci"])[0], rel=1e-7, abs=1e-10)
            xa, ya = own_xy(c, f, ids)
            jk = {}
            for j, i in enumerate(ids):
                jk[i] = float(np.polyfit(np.delete(xa, j), np.delete(ya, j), 1)[0])
            assert R["jackknife_b"] == pytest.approx(jk, rel=1e-8)
            assert R["jackknife_range"] == pytest.approx([min(jk.values()), max(jk.values())], rel=1e-8)
            b9 = oracle(xa, ya)["b"]
            assert R["b_all"] == pytest.approx(b9, rel=1e-9)
            assert R["sign_set_by_class_K"] == (o["ci_t"][0] <= 0 <= o["ci_t"][1] and abs(o["b"]) < abs(b9) / 2)
            assert R["sign_set_by_class_K"]              # на этих данных: без двух машин класса K наклон около нуля


def test_anchor_check_independent():
    """ошибка по прямой у высоты опорной ступени привязки и её интервал - кодом теста (матрица XᵀX), выборки - свои"""
    A = RES["anchor_check"]
    h0 = PJ["l1_anchor"]["H3_m"] * 1e3
    assert A["H_anchor_mm"] == pytest.approx(h0, rel=1e-12) and 42 < h0 < 44
    for c in H.CHAINS:
        ids = list(OWN)
        samples = dict(all=ids, no_max_abs=own_drop(c)[0], no_class_K=[i for i in ids if OWN[i][c]["cool"] != "K"])
        for f, x0 in (("H_mm", h0), ("lnH", math.log(h0))):
            for s, sid in samples.items():
                x, y = own_xy(c, f, sid)
                pr, lo, hi = own_line_at(x, y, x0)
                R = A["chains"][c][f][s]
                assert R["n"] == len(sid) and R["x0"] == pytest.approx(x0, rel=1e-12)
                assert R["pred"] == pytest.approx(pr, rel=1e-9) and R["ci_t"] == pytest.approx([lo, hi], rel=1e-5, abs=1e-8)
                assert R["excludes_0"] == (lo > 0 or hi < 0) and R["y_mean"] == pytest.approx(np.mean(y), rel=1e-12)
                assert (R["x_min"], R["x_max"]) == pytest.approx((min(x), max(x)), rel=1e-12)
        assert not A["chains"][c]["lnH"]["all"]["excludes_0"] and A["chains"][c]["lnH"]["no_max_abs"]["excludes_0"]


def test_line_at_fixture_hand_computed():
    """FIXTURE x = 0, 1, 2, 3; y = 1, 3, 2, 4: b = 0,8, a = 1,3, SSE = 1,8, s² = 0,9; в x̄ = 1,5 - 2,5 ± t(2)·√(0,9/4); в x = 4 -
    4,5 ± t(2)·√(0,9·(1/4 + 6,25/5))"""
    FIXTURE_X, FIXTURE_Y = [0.0, 1.0, 2.0, 3.0], [1.0, 3.0, 2.0, 4.0]
    r = H.line_at(FIXTURE_X, FIXTURE_Y, 1.5)
    assert r["pred"] == pytest.approx(2.5) and r["y_mean"] == pytest.approx(2.5)
    assert r["ci_t"] == pytest.approx([2.5 - 4.302653 * math.sqrt(0.225), 2.5 + 4.302653 * math.sqrt(0.225)], rel=1e-6)
    r = H.line_at(FIXTURE_X, FIXTURE_Y, 4.0)
    assert r["pred"] == pytest.approx(4.5)
    assert r["ci_t"] == pytest.approx([4.5 - 4.302653 * math.sqrt(1.35), 4.5 + 4.302653 * math.sqrt(1.35)], rel=1e-6)
    assert not r["excludes_0"] and (r["x_min"], r["x_max"], r["n"]) == (0.0, 3.0, 4)
    FIXTURE_Y2 = [v + 10.0 for v in FIXTURE_Y]
    assert H.line_at(FIXTURE_X, FIXTURE_Y2, 1.5)["excludes_0"]


def test_sign_check_fixture():
    """FIXTURE: две точки класса K дают отрицательный наклон, остальные - около горизонтали (±0,1) - без K наклон около нуля и
    «знак задают K»"""
    rows = []
    for i, (h, y, cool) in enumerate([(40, 3.1, "U"), (60, 2.9, "N"), (90, 3.0, "U"), (120, 2.9, "N"), (150, 3.1, "N"),
                                      (100, -5.0, "K"), (140, 0.0, "K")]):
        f = {"H_mm": float(h), "lnH": math.log(h), "H_Dm": h / 500.0}
        rows.append({"id": f"fx{i}", "name": f"FIXTURE {i}", **{c: dict(cool=cool, d_eta_pp=y, feat={"work": f}) for c in H.CHAINS}})
    ids = [r["id"] for r in rows]
    fits = {c: {"d_eta": {"work": {f: {"all": dict(ids=ids, b=H.ols([r[c]["feat"]["work"][f] for r in rows],
                                                                     [r[c]["d_eta_pp"] for r in rows])["b"])} for f in H.FEATS}}}
            for c in H.CHAINS}
    sc = H.sign_check(rows, fits)
    for c in H.CHAINS:
        assert sc[c]["class_K_ids"] == ["fx5", "fx6"]
        for f in H.FEATS:
            x = sc[c]["by_feat"][f]
            assert x["no_class_K"]["n"] == 5 and abs(x["no_class_K"]["b"]) < abs(x["b_all"]) / 10
            assert x["b_all"] < 0 and x["sign_set_by_class_K"] and not x["no_class_K"]["ci_t_excludes_0"]
            xs, ys = [r[c]["feat"]["work"][f] for r in rows[1:]], [r[c]["d_eta_pp"] for r in rows[1:]]
            assert x["jackknife_b"]["fx0"] == pytest.approx(float(np.polyfit(xs, ys, 1)[0]), rel=1e-9)
    # FIXTURE 2: без K наклон того же знака, от половины до двух наклонов всех точек, ноль внутри интервала - знак K не задают
    rows = []
    for i, (h, y, cool) in enumerate([(40, 3.6, "U"), (60, 2.4, "N"), (90, 3.4, "U"), (120, 2.2, "N"), (150, 2.9, "N"),
                                      (100, 2.0, "K"), (140, 1.6, "K")]):
        f = {"H_mm": float(h), "lnH": math.log(h), "H_Dm": h / 500.0}
        rows.append({"id": f"fy{i}", "name": f"FIXTURE {i}", **{c: dict(cool=cool, d_eta_pp=y, feat={"work": f}) for c in H.CHAINS}})
    ids = [r["id"] for r in rows]
    fits = {c: {"d_eta": {"work": {f: {"all": dict(ids=ids, b=H.ols([r[c]["feat"]["work"][f] for r in rows],
                                                                     [r[c]["d_eta_pp"] for r in rows])["b"])} for f in H.FEATS}}}
            for c in H.CHAINS}
    sc = H.sign_check(rows, fits)
    for c in H.CHAINS:
        for f in H.FEATS:
            x = sc[c]["by_feat"][f]
            k = x["no_class_K"]
            assert k["ci_t"][0] < 0 < k["ci_t"][1] and abs(x["b_all"]) / 2 < abs(k["b"]) < 2 * abs(x["b_all"])
            assert not x["sign_set_by_class_K"]
