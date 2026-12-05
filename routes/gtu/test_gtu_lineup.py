"""Линейка KV: порядок по мощности на валу, каждое исполнение в одном типоразмере (14.11.2026); линейка по нужной работе и
КПД генератора по паспортам (решение 04.12.2026)."""
import json
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gtu_lineup as L  # noqa: E402


def _fam():
    return json.load(open(os.path.join(HERE, "gtu_family_results.json"), encoding="utf-8"))


def test_номера_по_росту_мощности_на_валу():
    lu = L.lineup(_fam())
    assert [x["name"] for x in lu] == [f"KV-{i}" for i in range(1, len(lu) + 1)]
    p = [x["P_shaft_MW_max"] for x in lu]
    assert p == sorted(p)


def test_все_исполнения_разложены_и_по_одному_разу():
    fam = _fam()
    lu = L.lineup(fam)
    закрыто = [s for s in fam["slots"] if s.get(L.SCENARIO)]
    разложено = [(m["model"], m["variant"]) for x in lu for m in x["members"]]
    assert len(разложено) == len(set(разложено)) == len(закрыто)


def test_типоразмер_3_это_группа_taurus_60():
    lu = L.lineup(_fam())
    kv3 = next(x for x in lu if x["name"] == "KV-3")
    assert "Taurus 60" in kv3["models"] and "Centaur 50" in kv3["models"]


def test_несовпадение_числа_исполнений_ловится():
    fam = _fam()
    fam["frames"][L.SCENARIO][0] = dict(fam["frames"][L.SCENARIO][0], n=99)
    try:
        L.lineup(fam)
    except ValueError:
        return
    raise AssertionError("расхождение с результатом не поймано")


# =========================================================================== решение 04.12.2026: линейка по нужной работе
def _w():
    fam = _fam()
    lu = json.load(open(os.path.join(HERE, L.F_1411), encoding="utf-8"))["lineup"]
    return fam, lu, L.lineup_w(fam, lu)


def _k(m):
    return (m["model"], m["variant"])


def test_w_ветка_с_запасом_по_решению():
    """решение 04.12.2026: в ветку «с запасом» - Titan 130 ×2, Taurus 65, Taurus 70 ×2, SGT-400 13/15 МВт ×4. По расчёту (нужная
    w > 254) - те из них, у кого в паспорте есть расход выхлопа; без открытого расхода (поле пустое) - «вне линейки» с пометкой
    решения; ни одного исполнения ветки вне решения и ни одного из решения без места"""
    fam, lu, (sizes, branch, outside) = _w()
    assert {_k(m) for m in branch["members"]} <= set(L.BRANCH_DECISION)
    assert min(m["w_need_kJkg"] for m in branch["members"]) > L.W_SIMPLE_MAX >= max(x["w_need_max_kJkg"] for x in sizes)
    bd = L.branch_decision_check(branch, outside)
    assert bd["ok"] and bd["decision"] == 9 and not bd["decision_not_placed"] and not bd["calc_not_in_decision"]
    for m in outside:
        if m.get("decision_0412"):
            assert m["why"].startswith("нет данных паспорта") and "расход выхлопа" in m["why"]
    assert L.coverage_check(fam, sizes, branch, outside)["ok"]


def test_w_каждая_запись_паспортов_в_одном_месте():
    """каждая запись fleet (модель + исполнение) - ровно в одном месте: размер, ветка или «вне линейки» с причиной; записи без
    слота семейства (пустые поля паспорта) не пропадают молча"""
    fam, lu, (sizes, branch, outside) = _w()
    fleet = [_k(r) for r in L.fleet_records(fam)]
    placed = [_k(m) for x in sizes for m in x["members"]] + [_k(m) for m in branch["members"]] + [_k(m) for m in outside]
    assert len(fleet) == len(set(fleet)) and sorted(fleet) == sorted(placed)
    slot = {(s["model"], s["variant"]) for s in fam["slots"]}
    for m in outside:
        assert m["why"]
        if _k(m) not in slot:
            assert m["why"].startswith("нет данных паспорта")
    cov = L.coverage_check(fam, sizes, branch, outside)
    assert cov["fleet_ok"] and cov["fleet_records"] == len(fleet) and cov["outside"] == len(outside)
    no_slot = [m for m in outside if _k(m) not in slot]           # записи паспортов без данных (SGT-200 и др.)
    assert no_slot
    assert not L.coverage_check(fam, sizes, branch, [m for m in outside if m is not no_slot[0]])["ok"]   # выпавшая ловится


def test_w_kv6_это_mars_100_вместе_с_mars_90():
    fam, lu, (sizes, branch, outside) = _w()
    kv6 = next(x for x in sizes if x["name"] == "KV-6")
    assert {_k(m) for m in kv6["members"]} == {("Mars 90", "генератор"), ("Mars 90", "привод"), ("Mars 100", "генератор"),
                                               ("Mars 100", "привод")}
    assert _k(kv6["representative"]) == _k(kv6["point"]) == ("Mars 100", "генератор") and not kv6["point"]["pinned"]
    assert kv6["representative"]["w_need_kJkg"] == pytest.approx(236.1, abs=0.05)


def test_w_представитель_наибольшая_нужная_w_и_закрепление_kv3():
    """представитель - наибольшая нужная w; точка KV-3 закреплена за Taurus 60 (POINT_PIN), без закрепления - представитель"""
    fam, lu, (sizes, branch, outside) = _w()
    for x in sizes:
        assert x["representative"]["w_need_kJkg"] == x["w_need_max_kJkg"]
    kv3 = next(x for x in sizes if x["name"] == "KV-3")
    assert _k(kv3["representative"]) == ("SGT-100 (5.7 MW)", "привод")
    assert _k(kv3["point"]) == ("Taurus 60", "генератор") and kv3["point"]["pinned"] and kv3["point"]["members_above_point"] > 0
    free, _, _ = L.lineup_w(fam, lu, pin={})
    assert all(_k(x["point"]) == _k(x["representative"]) and not x["point"]["pinned"] for x in free)


def test_w_номера_прежние_kv4_свободен():
    """номер размера - номер 14.11.2026, где был представитель; KV-4 (Taurus 70) ушёл в ветку целиком"""
    fam, lu, (sizes, branch, outside) = _w()
    names = [x["name"] for x in sizes]
    assert names == ["KV-1", "KV-2", "KV-3", "KV-5", "KV-6", "KV-7"]
    for x in sizes:
        assert x["representative"]["model"] in [m["model"] for f in lu if f["name"] == x["name"] for m in f["members"]]
    kv5 = next(x for x in sizes if x["name"] == "KV-5")
    assert kv5["models"] == ["SGT-300"] and _k(kv5["representative"]) == ("SGT-300 (9.1 MW)", "привод")


def test_w_раскладка_совпадает_с_gtu_family_frames():
    """вторая проверка: рамки frames_members (с составом) = gtu_family.frames (без состава) на тех же расходах"""
    import gtu_family as F
    fam, lu, (sizes, branch, outside) = _w()
    Gs = [dict(G=m["G_kg_s"]) for x in sizes for m in x["members"]]
    ref = F.frames(Gs, span=L.SPAN)
    got = sorted(sizes, key=lambda x: x["G_frame_kg_s"])
    assert [(f["G_frame"], f["n"], f["G_min"]) for f in ref] == [(round(x["G_frame_kg_s"], 1), x["n"], round(x["G_min_kg_s"], 1)) for x in got]
    assert all(x["span"] >= L.SPAN for x in sizes)


def test_w_нужная_работа_прямо_из_паспортов():
    """вторая проверка w: свой разбор паспортов fleet (мощность, выхлоп / 1,017, КПД генератора по паре GS/MD) против слотов"""
    import glob
    import gtu_family as F
    paths = sorted(glob.glob(os.path.join(HERE, "fleet", "*.json")))
    pairs = F.eta_gen_pairs(paths)
    fam, lu, (sizes, branch, outside) = _w()
    allm = {_k(m): m for x in sizes for m in x["members"]} | {_k(m): m for m in branch["members"]}
    n = 0
    for p in paths:
        d = json.load(open(p, encoding="utf-8"))
        for r in d["records"]:
            model = r.get("model") or d.get("model")
            gen = str(r.get("variant", "")).upper().startswith(("GS", "PG"))
            k = (model, "генератор" if gen else "привод")
            if k not in allm:
                continue
            eg = (pairs[model]["eta"] if model in pairs and pairs[model]["ok"] else F.ETA_GEN) if gen else 1.0
            w = r["power_kW"] / eg / (1.2 * r["exh_flow_kg_s"] / 1.017)
            assert allm[k]["w_need_kJkg"] == pytest.approx(w, abs=0.15), k
            n += 1
    assert n == len(allm) == sum(1 for s in fam["slots"] if s.get(L.SCENARIO))


def test_w_файл_итога_актуален():
    fam, lu, _ = _w()
    got = json.load(open(os.path.join(HERE, L.F_W), encoding="utf-8"))
    ref = json.loads(json.dumps(L.build_w(fam, lu), ensure_ascii=False))
    got.pop("date"), ref.pop("date")
    assert got == ref


def test_кпд_генератора_по_паспортам():
    """пары GS/MD при одних условиях ISO: Mars 100, Mars 90, SGT-400 15 МВт; у SGT-400 13 МВт выхлоп разный - не пара;
    у пар с разной схемой валов (Titan 130, Taurus 60 и др.) - не пара; без пары - допущение 0,972·0,985"""
    import glob
    import gtu_family as F
    pr = F.eta_gen_pairs(sorted(glob.glob(os.path.join(HERE, "fleet", "*.json"))))
    ok = {k: v["eta"] for k, v in pr.items() if v["ok"]}
    assert ok == {"Mars 100": pytest.approx(11350 / 11860, abs=5e-6), "Mars 90": pytest.approx(9450 / 9860, abs=5e-6),
                  "SGT-400 (15 MW version)": pytest.approx(14300 / 14900, abs=5e-6)}   # в итоге - 5 знаков
    for k in ok:
        assert pr[k]["eta_hr"] == pytest.approx(pr[k]["eta"], abs=0.001)          # вторая проверка: отношение удельных расходов тепла
    assert not pr["SGT-400 (13 MW version)"]["ok"] and not pr["Titan 130"]["ok"]
    for v in pr.values():          # пара без данных: только причина (какие поля пусты), чисел записей в итоге нет
        if v["why"] and v["why"].startswith("нет данных"):
            assert not v["ok"] and set(v) == {"model", "src", "ok", "why"}
    assert F.eta_gen_of("Taurus 60", pr)[0] == F.ETA_GEN and F.eta_gen_of("Mars 100", pr)[0] == pytest.approx(0.957, abs=1e-5)
    slot = {(s["model"], s["variant"]): s for s in _fam()["slots"]}
    assert slot[("Mars 100", "генератор")]["P_shaft_kW"] == 11860 and slot[("Taurus 60", "генератор")]["P_shaft_kW"] == 5922


def test_кпд_генератора_выключатель_даёт_прежние_слоты(monkeypatch):
    """переключатель ETA_GEN_PASSPORT = False: мощность на валу всех исполнений - как в линейке 14.11.2026 (допущение)"""
    import glob
    import gtu_family as F
    monkeypatch.setattr(F, "ETA_GEN_PASSPORT", False)
    S = F.slots(sorted(glob.glob(os.path.join(HERE, "fleet", "*.json"))))
    old = {(m["model"], m["variant"]): m["P_shaft_kW"] for f in json.load(open(os.path.join(HERE, L.F_1411), encoding="utf-8"))["lineup"]
           for m in f["members"]}
    assert all("eta_gen" not in s for s in S)
    got = {(s["model"], s["variant"]): s["P_shaft_kW"] for s in S}
    assert all(got[k] == v for k, v in old.items()) and len(old) == sum(1 for s in _fam()["slots"] if s.get(L.SCENARIO))


def test_rule_1411_от_паспортного_семейства_не_пишет_файл_14_11(tmp_path, monkeypatch):
    """--rule 1411 по семейству с паспортным КПД генератора - отказ (файл 14.11 - вход правила w и точек раскладки 1411);
    по семейству с допущением - пишет"""
    monkeypatch.chdir(HERE)        # gtu_lineup читает файлы от рабочей папки, другие модули сессии pytest её меняют
    fam = _fam()
    assert fam.get("eta_gen_passport")
    monkeypatch.setattr(L, "F_1411", str(tmp_path / "lu1411.json"))
    with pytest.raises(SystemExit):
        L.main(["--rule", "1411"])
    assert not (tmp_path / "lu1411.json").exists()
    off = {k: v for k, v in fam.items() if k != "eta_gen_passport"}
    json.dump(off, open(tmp_path / "fam.json", "w", encoding="utf-8"), ensure_ascii=False)
    monkeypatch.setattr(L, "F_FAMILY", str(tmp_path / "fam.json"))
    L.main(["--rule", "1411"])
    assert (tmp_path / "lu1411.json").exists()


def test_w_у_скольких_стало_хуже():
    """правка «в среднем лучше»: по покрытию нужной w хуже - 0; по доле расхода в рамке размера - Mars 90 ген и привод,
    SGT-300 8,4 МВт привод хуже (рамка Mars 100 больше), SGT-300 ген, SGT-300 9,1 МВт, Mars 100 ген и привод - лучше"""
    fam, lu, (sizes, branch, outside) = _w()
    mc = L.member_changes(fam, lu, sizes, L.alpha_of(fam))
    assert mc["n"] == sum(x["n"] for x in sizes) and mc["covered_worse"] == 0
    worse = {r["member"] for r in mc["changed"] if r["flow"] == "хуже"}
    better = {r["member"] for r in mc["changed"] if r["flow"] == "лучше"}
    assert worse == {"Mars 90 генератор", "Mars 90 привод", "SGT-300 (8.4 MW) привод"}
    assert better == {"SGT-300 генератор", "SGT-300 (9.1 MW) привод", "Mars 100 генератор", "Mars 100 привод"}
    assert mc["flow_worse"] + mc["flow_better"] + mc["flow_same"] == mc["n"]
