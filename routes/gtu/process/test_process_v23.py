"""Тесты перебора процесса v2.3 (04.12.2026, README процесса, раздел v2.3): кривая ресурса «минимальная ×2» (правило life_hot и
предел металла неохлаждаемого СА), ветка «с запасом» - профиль sc с монокристаллической 1-й ступенью на точках KVS-1…KVS-5,
предел AN² по CalculiX (поправка формы), флаг ползучести в записи и сводке, отпечаток пространства со всеми переключателями.

Конфигурация по умолчанию - как на машине AWS: все переключатели кода включены (v2-правила, v2.1, v2.2, v2.3 - значения по
умолчанию; автоматических фикстур test_process.py здесь нет - они действуют только в своём файле). Тест меняет переключатель сам,
через monkeypatch. Запуск: python3 -m pytest routes/gtu/process/test_process_v23.py -q"""
import json
import math
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import process_space as PS  # noqa: E402
import process_eval as PE  # noqa: E402
import process_elites as PEL  # noqa: E402
import heat_recovery as HR  # noqa: E402
from blocks import _track as T  # noqa: E402
from blocks import evaluator as EV  # noqa: E402
from blocks import turbine as TURB  # noqa: E402
from test_process import REF_G, _ref  # noqa: E402  (помощники; фикстуры test_process.py здесь не действуют)

SC_MODELS = {"Taurus 65", "Taurus 70", "SGT-400 (13 MW version)", "SGT-400 (15 MW version)", "Titan 130"}
NEW_REC = {"life_curve", "life_hot_min_x2_h", "mat_st1", "sc_an2_margin", "creep"}
NEW_LIFE = {"curve", "h_min_x2", "life_factor", "sc_st1"}

# концепция с флагом «нужен расчёт ползучести» (колесо компрессора Ti64 при T2 300-400 °C), допустимая на кривой ×2: элита
# KV-1:001:00004448 архива v2 (simple_plus, KV-1) - гены по id; гены, добавленные позже, - середина окна / первый вариант профиля
CREEP_REF = ("simple_plus", "KV-1", {
    "recup": 0.108993, "ic": 0.167066, "rh": 0.202924, "ibc": 0.562738, "fuel": 0.315998, "scheme": 0.418904, "chamber": 0.641381,
    "comp": 0.973116, "n_ax": 0.669789, "inlet": 0.944816, "turb": 0.303012, "nt": 0.199242, "cool": 0.767053, "drive": 0.307777,
    "make": 0.145886, "tmat": 0.824234, "hmat": 0.596695, "cmat": 0.438527, "join": 0.580944, "bear": 0.217094, "case": 0.774375,
    "rmake": 0.915685, "icpos": 0.895574, "pi": 0.417687, "split": 0.992613, "t41": 0.637187, "eps": 0.825817, "xrh": 0.12142,
    "trh": 0.846192, "reform": 0.566458, "mu1": 0.962067, "mu2": 0.954657, "kcm": 0.482855, "lt": 0.32049, "phit": 0.990421,
    "kUpt": 0.450938, "phipt": 0.082641, "kD": 0.183474, "exh": 0.25, "ncool": 0.25, "conn": 0.25, "oil": 0.25, "support": 0.25,
    "mount": 0.25, "hotcase": 0.25, "fuelman": 0.25, "npt": 0.25, "foil": 0.25, "forge": 0.25, "tc": 0.25, "cwlast": 0.5,
    "nmat": 0.125, "rjoint": 0.166667})


def _val(obj, key):
    return bool(obj[key] if isinstance(obj, dict) else getattr(obj, key))


def _all_regs():
    return dict(PE.v2_rule_switches(), **PE.v21_switches(), **PE.v22_switches(), **PE.v23_switches())


def _v23_off(monkeypatch, **keep):
    for name, (d, key) in PE.v23_switches().items():
        monkeypatch.setitem(d, key, keep.get(name, False))


def _ref_aws(monkeypatch, uid, detail=True):
    """эталон test_process.REF_G при профилях кода (как на машине: без прежнего корпуса simple и профиля simple до TRL 8)"""
    return _ref(monkeypatch, uid, detail=detail, v1_case=False, pre_trl8=False)


def _genome(prof, ids):
    x = np.empty(PS.D)
    pr = PS.PROFILES.get(prof, {})
    for i, g in enumerate(PS.GENES):
        if g["id"] in ids:
            x[i] = ids[g["id"]]
        elif g["kind"] == "cat":
            x[i] = 0.5 / len(list(pr[g["id"]]) if g["id"] in pr else list(g["opts"]))
        else:
            x[i] = 0.5
    return x


def _sc_concept(monkeypatch, kv="KVS-5", min_stages=2, n=200, t41_max=None):
    """первая концепция профиля sc точки kv, у которой посчитано не меньше min_stages ступеней ГГ (ресурс по ступеням); t41_max -
    T41 не выше (для сравнения с K418 при том же T41: без монокристалла предел 1100 °C)"""
    monkeypatch.setattr(PS, "PROFILE", "sc")
    for x in PS.genomes(0, n, kv):
        C = PS.decode(x, kv)
        if t41_max is not None:
            C["turbine"]["t41"] = min(C["turbine"]["t41"], t41_max)
        r = PE.evaluate(concept=C, kv=kv, detail=True)
        lf = (r.get("blocks") or {}).get("life_hot") or {}
        gg = [s for s in lf.get("stages", []) if s["turbine"] == "ГГ" and s.get("T_metal_C") is not None]
        if len(gg) >= min_stages:
            return C, r, lf, gg
    pytest.fail(f"нет концепции sc на {kv} с {min_stages}+ посчитанными ступенями ГГ в первых {n} геномах")


# =========================================================================== конфигурация и переключатели
def test_v23_defaults_all_on():
    """как на машине AWS: все переключатели всех реестров включены; v2.3 - шесть (life_x2, sc_st1, ngv_x2, sc_an2_ccx, radial_x2,
    creep_rec)"""
    regs = _all_regs()
    assert all(_val(d, k) for d, k in regs.values()), [n for n, (d, k) in regs.items() if not _val(d, k)]
    assert set(PE.v23_switches()) == {"v23_life_x2", "v23_sc_st1", "v23_ngv_x2", "v23_sc_an2_ccx", "v23_radial_x2", "v23_creep_rec"}
    assert TURB.LIFE_FACTOR_MIN == 2.0 and TURB.LIFE_MIN == 25000.0 and TURB.verdict_curve() == "min_x2"
    assert TURB.ngv_life_factor() == TURB.wheel_life_factor() == 2.0 and TURB.SC_T41_DT == 50.0


def test_v23_off_record_identity(monkeypatch):
    """все v2.3 выключены - в записи и блоке ресурса нет новых полей, текст правила СА прежний (на 2466 элитах - 0 отличий от
    кода до v2.3, README процесса, раздел v2.3); профиль sc без монокристалла"""
    _v23_off(monkeypatch)
    for u in REF_G:
        r = _ref_aws(monkeypatch, u)
        lf = r["blocks"]["life_hot"]
        assert not NEW_REC & set(r) and not NEW_LIFE & set(lf), u
        assert all("life_min_x2_h" not in s and "shape_factor" not in s for s in lf["stages"])
        assert not any("минимальной кривой" in x["text"] for x in r["blocks"]["rules"])
    monkeypatch.setattr(PS, "PROFILE", "sc")
    C = PS.decode(PS.genome_at(0, "KVS-5"), "KVS-5")
    assert "mat_st1" not in C["turbine"] and C["_t41_limit"] == 1100.0


# =========================================================================== кривая «минимальная ×2»
def test_v23_life_x2_verdict(monkeypatch):
    """эталон 5973 (KV-3 simple, класс K): типовой ресурс 33 284 ч - по кривой «минимальная ×2» вердикт 16 642 ч < 25 000 - отказ
    life_hot; типовая - справочная колонка (life_hot_h, val_typical). Кривая типовая - отказа life_hot нет"""
    r = _ref_aws(monkeypatch, "KV-3:000:00005973")
    lf = r["blocks"]["life_hot"]
    assert r["life_hot_h"] == pytest.approx(33284.5, abs=1.0) and lf["curve"] == "min_x2" and r["life_curve"] == "min_x2"
    assert r["life_hot_min_x2_h"] == pytest.approx(r["life_hot_h"] / 2.0, abs=0.1)
    assert not r["feasible"] and "life_hot" in r["reject"]
    rule = next(x for x in r["blocks"]["rules"] if x["code"] == "life_hot")
    assert rule["val"] == pytest.approx(lf["h_min_x2"]) and rule["val_typical"] == lf["h"] and "минимальной кривой" in rule["text"]
    assert all(st["life_min_x2_h"] == pytest.approx(st["life_h"] / 2.0, abs=0.1) for st in lf["stages"])
    monkeypatch.setitem(TURB.V23, "life_x2", False)
    r0 = _ref_aws(monkeypatch, "KV-3:000:00005973")
    assert "life_hot" not in r0["reject"] and r0["life_hot_h"] == r["life_hot_h"]


def test_v23_x2_equals_typical_50000(monkeypatch):
    """кривая «минимальная ×2» при 25 000 ч - то же, что типовая при 50 000 ч, и для правила life_hot, и для предела металла
    неохлаждаемого СА (make_model.NGV_BASIS): на 12 эталонах допустимость, отказы и КПД на тонну совпадают; эталоны с типовым
    ресурсом 25-50 тыс. ч - отказ life_hot. Ловит и забытый множитель СА (ngv_x2), и правило по типовой кривой"""
    on = {u: _ref_aws(monkeypatch, u, detail=False) for u in REF_G}
    monkeypatch.setitem(TURB.V23, "life_x2", False)
    monkeypatch.setattr(TURB, "LIFE_MIN", 50000.0)
    monkeypatch.setitem(T.MK().NGV_BASIS, "life_h", 50000.0)
    off = {u: _ref_aws(monkeypatch, u, detail=False) for u in REF_G}
    for u in REF_G:
        assert (on[u]["feasible"], on[u].get("reject"), on[u].get("fitness")) == (off[u]["feasible"], off[u].get("reject"),
                                                                                 off[u].get("fitness")), u
    mid = [u for u in REF_G if 25000.0 <= (on[u].get("life_hot_h") or 0) < 50000.0]
    assert mid and all("life_hot" in on[u]["reject"] for u in mid)


def test_v23_ngv_x2_limit(monkeypatch):
    """предел металла неохлаждаемого СА (решение «одна кривая для турбины и каналов охлаждения»): срок 25 000 ч по минимальной =
    50 000 ч по типовой той же LMP (C = 20) - у каждого сплава; множитель 1 - прежний предел и текст; правила ngv_T* и предел T41
    класса U - по новому пределу, ngv_x2 выключен - по прежнему"""
    MK = T.MK()
    C20 = MK.NGV_BASIS["C"]
    for m in MK.NGV_RUPTURE:
        t1, b1 = MK.ngv_limit(m)
        t2, b2 = MK.ngv_limit(m, 2.0)
        assert (t1, b1) == MK.ngv_limit(m, 1.0) and t2 < t1
        assert (t2 + 273.15) * (C20 + math.log10(50000.0)) == pytest.approx((t1 + 273.15) * (C20 + math.log10(25000.0)), rel=2e-4)
        assert "минимальной кривой" in b2 and "минимальной" not in b1
        tu = dict(type="О", cool="U", mat="K418", make="литьё", hot_mat=m)
        assert TURB.t41_limit_t(tu)[0] == min(t2, MK.t41_limit("О", "U", "K418", "литьё", m)[0])
    r = _ref_aws(monkeypatch, "KV-3:000:00005973")
    hot = r["blocks"]["life_hot"]["ngv"]
    lim2 = hot[0]["limit_C"]
    assert hot and all(n["limit_C"] == lim2 for n in hot) and lim2 in [MK.ngv_limit(m, 2.0)[0] for m in MK.NGV_RUPTURE]
    m_hot = next(m for m in MK.NGV_RUPTURE if MK.ngv_limit(m, 2.0)[0] == lim2)
    monkeypatch.setitem(TURB.V23, "ngv_x2", False)
    r0 = _ref_aws(monkeypatch, "KV-3:000:00005973")
    assert all(n["limit_C"] == MK.ngv_limit(m_hot)[0] for n in r0["blocks"]["life_hot"]["ngv"])
    assert TURB.t41_limit_t(dict(type="О", cool="U", mat="K418", make="литьё", hot_mat=m_hot))[0] == \
        MK.t41_limit("О", "U", "K418", "литьё", m_hot)[0]


def test_v23_radial_wheel_x2(monkeypatch):
    """предел T41 неохлаждаемого радиального литого колеса (900 °C + dT_cap на 25 000 ч, оценка каталога) - на 25 000 ч по
    минимальной кривой: 885,7 °C (та же LMP C = 20 при 50 000 ч) для K418, со сдвигом dT_cap сплава; охлаждаемое колесо и
    радиальная класса U (предел СА ниже) - без изменений; radial_x2 выключен - 900 °C, как было"""
    MK = T.MK()
    t = dict(type="Р", cool="N", mat="K418", make="литьё", hot_mat="K438")
    assert TURB.t41_limit_t(t)[0] == MK.life_shift_T(900.0, 2.0) == 885.7
    assert (885.7 + 273.15) * (20.0 + math.log10(50000.0)) == pytest.approx((900.0 + 273.15) * (20.0 + math.log10(25000.0)), rel=1e-4)
    assert TURB.t41_limit_t(dict(t, mat="CM247LC"))[0] == pytest.approx(885.7 + MK.dT_cap("CM247LC"))
    assert TURB.t41_limit_t(dict(t, cool="K"))[0] == MK.t41_limit("Р", "K", "K418", "литьё", "K438")[0]
    assert "885.7" in TURB.t41_limit_t(t)[1]
    monkeypatch.setitem(TURB.V23, "radial_x2", False)
    assert TURB.t41_limit_t(t) == MK.t41_limit("Р", "N", "K418", "литьё", "K438") and TURB.t41_limit_t(t)[0] == 900.0


# =========================================================================== ветка «с запасом»: точки, профиль sc
def test_v23_kvs_targets():
    """точки ветки KVS-1…KVS-5 - все члены решения владельца (Titan 130, Taurus 65, Taurus 70, SGT-400 13 и 15 МВт), генераторное
    исполнение, свои ключи (не зависят от раскладки линейки), зёрна генератора 8-12; частота пакета Taurus 65 - оценка"""
    assert set(T.SC_POINTS) == set(PS.SC_INDEX) == {f"KVS-{k}" for k in range(1, 6)}
    assert {m for m, _ in T.SC_POINTS.values()} == SC_MODELS and {v for _, v in T.SC_POINTS.values()} == {"генератор"}
    assert sorted(PS.SC_INDEX.values()) == list(range(8, 13)) and not set(PS.SC_INDEX.values()) & set(PS.KV_INDEX.values())
    want = {"KVS-1": (6500.0, 21.0, 14950.0), "KVS-2": (8180.0, 26.45, 15200.0), "KVS-3": (12900.0, 39.33, 9500.0),
            "KVS-4": (14300.0, 43.76, 9500.0), "KVS-5": (16530.0, 55.31, 11220.0)}
    for kv, (P, G, n) in want.items():
        t = T.package_target(kv)
        assert t["branch"] == "sc" and t["model"] == T.SC_POINTS[kv][0] and t["kv"] == kv
        assert (t["P_kW"], t["G0"], t["n_pkg"]) == pytest.approx((P, G, n)) and t["W_exh0"] > t["G0"]
        assert ("оценка" in t["n_pkg_note"]) == (kv == "KVS-1")
        # сведение с линейкой: паспортный КПД генератора (поле только при паспортной паре GS/MD) - у KVS-4 (SGT-400 15 МВт)
        assert ("eta_gen" in t) == (kv == "KVS-4")
    fs = T.FS()
    t4 = T.package_target("KVS-4")
    assert t4["eta_gen"] == pytest.approx(0.95973) and t4["eta_gen_src"].startswith("паспорт")
    eta_by_point = fs.ETA_EL_BY_POINT
    try:
        fs.ETA_EL_BY_POINT = False                                    # выключено - прежний множитель 0,985·0,972
        assert fs.eta_el_pct(0.35, t4) == pytest.approx(35.0 * 0.985 * 0.972, rel=1e-12)
        fs.ETA_EL_BY_POINT = True
        assert fs.eta_el_pct(0.35, t4) == pytest.approx(35.0 * 0.95973, rel=1e-12)
    finally:
        fs.ETA_EL_BY_POINT = eta_by_point


def test_v23_sc_jobs_points():
    """задания v2.3: профиль sc - на точках ветки KVS-1…KVS-5 по 9,6 млн оценок; остальные профили - объёмы v2.1 на точках
    действующей раскладки линейки (финальная проверка 04.12.2026: в 0412 номера KV-4 нет - сборка --v23 падала на LineupError)"""
    import make_jobs_process as MJ
    assert MJ.V23_SC_KV == tuple(T.SC_POINTS) and MJ.V2_PROFILES["sc"] == "sc"
    assert MJ.V23_EVALS["sc"] == {kv: 9_600_000 for kv in T.SC_POINTS} == MJ.v23_evals("sc")
    assert {k: v for k, v in MJ.V23_EVALS.items() if k != "sc"} == MJ.V21_EVALS        # таблица объёмов до отбора по раскладке
    fs = T.FS()
    lineup = set(fs.KV) | set(T.KV_EXTRA_BY[fs.LINEUP])
    for pk in ("full", "simple", "simple_plus"):
        ev = MJ.v23_evals(pk)
        assert set(ev) <= lineup and ev == {kv: MJ.V21_EVALS[pk][kv] for kv in MJ.V2_KV if kv in lineup}
    assert MJ.lineup_kvs() == (("KV-3", "KV-1", "KV-6", "KV-2", "KV-5", "KV-7") if fs.LINEUP == "0412" else MJ.V2_KV)
    assert MJ.v23_evals("sc", "KVS-2, KV-3") == {"KVS-2": 9_600_000, "KV-3": 24_000_000}
    with pytest.raises(SystemExit):
        MJ.v23_evals("sc", "KV-4" if fs.LINEUP == "0412" else "KV-9")
    assert "v23" in MJ.GUARDED_GENS


def test_v23_jobs_points_probe_all_lineups():
    """сборка --v23 доходит до замера на каждой точке каждого профиля (дешёвая проба n=1 - та, что падала на KV-4) в обеих
    раскладках; в 1411 - прежние семь точек"""
    import make_jobs_process as MJ
    fs = T.FS()
    old = fs.LINEUP
    try:
        for lu in ("0412", "1411"):
            fs.set_lineup(lu)
            T.FS()
            for pk in MJ.V2_PROFILES:
                ev = MJ.v23_evals(pk)
                tm = MJ.probe_cpu_v2(MJ.V2_PROFILES[pk], tuple(ev), n=1)
                assert set(tm) == set(ev), (lu, pk)
            assert ("KV-4" in MJ.lineup_kvs()) == (lu == "1411") and len(MJ.lineup_kvs()) == (7 if lu == "1411" else 6)
    finally:
        fs.set_lineup(old)
        T.FS()


def test_v23_cm247lc_only_in_simple_plus():
    """CM247LC (колесо турбины ГГ, ген tmat): из простых профилей - только simple_plus (решение владельца 04.12.2026); в sc - K418
    (монокристалл - только рабочая лопатка 1-й ступени, ген st1); всё пространство - без ограничения"""
    assert {p for p, r in PS.PROFILES.items() if "CM247LC" in r.get("tmat", [])} == {"simple_plus"}
    assert PS.PROFILES["sc"]["tmat"] == ["K418"] == PS.PROFILES["simple"]["tmat"]


def test_v23_sc_profile_decode_encode(monkeypatch):
    """профиль sc - поверх simple_plus: осевая турбина, класс K, колесо K418, 1-я ступень - монокристалл; предел T41 - класс K с
    равноосной лопаткой (1100 °C) + 50 K; encode - с тем же пределом (decode(encode(C)) воспроизводит T41 выше 1100 °C);
    sc_st1 выключен - профиль без монокристалла, предел 1100 °C"""
    monkeypatch.setattr(PS, "PROFILE", "sc")
    assert {k: PS.PROFILES["sc"][k] for k in ("turb", "cool", "tmat", "st1")} == dict(turb=["О"], cool=["K"], tmat=["K418"], st1=["SC"])
    other = ("turb", "cool", "tmat", "st1")
    assert {k: v for k, v in PS.PROFILES["sc"].items() if k not in other} == \
        {k: v for k, v in PS.PROFILES["simple_plus"].items() if k not in other}
    hi = 0
    for x in PS.genomes(0, 30, "KVS-5"):
        C = PS.decode(x, "KVS-5")
        t = C["turbine"]
        assert (t["type"], t["cool"], t["mat"], t["mat_st1"]) == ("О", "K", "K418", "SC")
        assert C["_t41_limit"] == 1150.0 and t["t41"] <= 1150.0 and "1-я ступень SC" in PS.summary(C)
        C2 = PS.decode(PS.encode(C, profile="sc"), "KVS-5")
        assert C2["turbine"]["t41"] == pytest.approx(t["t41"], abs=0.11) and C2["turbine"]["mat_st1"] == "SC"
        hi += t["t41"] > 1100.0
    assert hi
    t = dict(type="О", cool="K", mat="K418", make="литьё", hot_mat="K438", mat_st1="SC")
    monkeypatch.setattr(TURB, "SC_T41_DT", 150.0)           # не выше предела СА класса K (1200 °C)
    assert TURB.t41_limit_t(t)[0] == T.MK().NGV_T41["K"][0] == 1200.0
    monkeypatch.setattr(TURB, "SC_T41_DT", 50.0)
    monkeypatch.setitem(TURB.V23, "sc_st1", False)
    C = PS.decode(PS.genome_at(0, "KVS-5"), "KVS-5")
    assert "mat_st1" not in C["turbine"] and C["_t41_limit"] == 1100.0


def test_v23_sc_stage1_only(monkeypatch):
    """монокристалл - только 1-я ступень ГГ (ρ 8700, кривая IN-713C +75 K, поправка формы по CalculiX); 2-я и далее - сплав колеса
    K418 без поправки; пункт TRL «лопатки 1-й ступени: монокристалл». sc_an2_ccx выключен - поправки нет; sc_st1 выключен - 1-я
    ступень K418 при том же металле, ресурс ниже"""
    C, r, lf, gg = _sc_concept(monkeypatch, t41_max=1100.0)
    ST, MK = T.ST(), T.MK()
    s1 = gg[0]
    assert s1["stage"] == 1 and s1["mat"] == "SC" and 1.2 < s1["shape_factor"] < 1.4
    assert s1["sigma_MPa"] == pytest.approx(ST.blade_root(8700.0, s1["AN2"]) * s1["shape_factor"], rel=2e-3)
    for s in gg[1:]:
        assert s["mat"] == "K418" and "shape_factor" not in s
        assert s["sigma_MPa"] == pytest.approx(ST.blade_root(MK.rho("K418", 8000.0), s["AN2"]), rel=2e-3)
    sc = lf["sc_st1"]
    assert (sc["mat"], sc["rho"], sc["dT_K"], sc["status"], sc["curve"]) == ("SC", 8700.0, 75.0, "оценка", "min_x2")
    assert r["mat_st1"] == "SC" and r["sc_an2_margin"] == sc["AN2_margin"] and sc["shape_factor"] == s1["shape_factor"]
    assert any("монокристалл" in it["tech"] for it in r["blocks"]["trl"]["items"])
    monkeypatch.setitem(TURB.V23, "sc_an2_ccx", False)
    r1 = PE.evaluate(concept=C, kv="KVS-5", detail=True)
    s11 = r1["blocks"]["life_hot"]["stages"][0]
    assert "shape_factor" not in r1["blocks"]["life_hot"]["sc_st1"] or r1["blocks"]["life_hot"]["sc_st1"]["shape_factor"] == 1.0
    assert s11["sigma_MPa"] == pytest.approx(ST.blade_root(8700.0, s1["AN2"]), rel=2e-3) and s11["life_h"] >= s1["life_h"]
    monkeypatch.setitem(TURB.V23, "sc_an2_ccx", True)
    monkeypatch.setitem(TURB.V23, "sc_st1", False)
    r0 = PE.evaluate(concept=C, kv="KVS-5", detail=True)
    s01 = r0["blocks"]["life_hot"]["stages"][0]
    assert s01["mat"] == "K418" and s01["T_metal_C"] == s1["T_metal_C"] and "sc_st1" not in r0["blocks"]["life_hot"]
    assert s01["sigma_MPa"] == pytest.approx(ST.blade_root(MK.rho("K418", 8000.0), s1["AN2"]), rel=2e-3)


def test_v23_sc_an2_limit_inverts_life_rule(monkeypatch):
    """предел AN² монокристаллической лопатки - обращение правила ресурса: при AN²_lim (с поправкой формы) ресурс по типовой кривой
    = 25 000 × 2; в записи ступени 1 - тот же предел (sc_an2_limit), знак запаса = вердикт ресурса ступени 1; таблица - та же
    функция без поправки, предел падает с температурой металла"""
    ST = T.ST()
    for Tm in (800.0, 900.0, 1000.0):
        for shape in (1.0, 1.3):
            a, sig, extr = TURB.sc_an2_limit(Tm, shape, TURB.LIFE_MIN)
            if extr:
                continue
            life, _ = ST.rupture_hours(ST.blade_root(8700.0, a) * shape, Tm, 75.0)
            assert life == pytest.approx(TURB.LIFE_MIN * TURB.LIFE_FACTOR_MIN, rel=1e-6)
    tb = TURB.sc_an2_table()
    assert tb["status"] == "оценка" and tb["life_factor"] == 2.0 and tb["rho"] == 8700.0 and tb["curve"] == "min_x2"
    a = [row["AN2"] for row in tb["rows"]]
    assert all(x > y for x, y in zip(a, a[1:]))
    for row in tb["rows"]:
        assert row["AN2"] == round(TURB.sc_an2_limit(row["T_metal_C"])[0], -4)
    C, r, lf, gg = _sc_concept(monkeypatch, min_stages=1, n=400)
    sc, s1 = lf["sc_st1"], gg[0]
    lim, _, extr = TURB.sc_an2_limit(s1["T_metal_C"], s1["shape_factor"], TURB.LIFE_MIN, rho=8700.0)
    assert sc["AN2_lim"] == pytest.approx(lim, rel=2e-3)
    if not extr:
        life, _ = ST.rupture_hours(ST.blade_root(8700.0, sc["AN2_lim"]) * sc["shape_factor"], sc["T_metal_C"], 75.0)
        assert life == pytest.approx(2.0 * TURB.LIFE_MIN, rel=0.02)
        if abs(sc["AN2_margin"]) > 0.01:
            assert (sc["AN2_margin"] > 0) == (s1["life_min_x2_h"] >= TURB.LIFE_MIN)


def test_v23_shape_factor_vs_calculix():
    """поправка формы по CalculiX: стержень kt_bar совпадает с K_T CalculiX всех 60 случаев (до 1e-3) и с отношением случаев
    (shape_factor); K_T модели (frame3 turb3, выходное сечение) = K_T стержня turb3 / 1,199 - разница определений AN² (выходное
    кольцо ступени против кольца лопатки), поэтому предел CalculiX в определении стержня (AN2_lim_fe) × 1,199 = предел модели с
    поправкой (AN2_lim_shape); сужение 1-й ступени - как у turb1 frame3; поправка 1-й ступени frame3 - 1,32"""
    import make_jobs_sc_an2 as SA
    if not os.path.exists(SA.OUT_RES):
        pytest.skip("sc_an2_ccx_results.json ещё не посчитан")
    d = json.load(open(SA.OUT_RES, encoding="utf-8"))
    h3, t3, k3 = TURB._kt_f3("turb3")
    h1, t1, k1 = TURB._kt_f3("turb1")
    assert k3 == pytest.approx(d["K_T_model"], rel=1e-4) and TURB.kt_bar(h3, t3) == pytest.approx(d["K_T_fe_ref"], rel=1e-4)
    defn = d["K_T_fe_ref"] / d["K_T_model"]
    assert defn == pytest.approx(1.1994, abs=2e-4)
    for row in d["rows"]:
        kb = TURB.kt_bar(row["hub_tip"], row["taper"])
        assert kb == pytest.approx(row["K_T_fe"], rel=1e-3) and abs(row["dev_fe_formula"]) < 1e-3
        assert row["shape_factor"] == pytest.approx(kb / TURB.kt_bar(h3, t3), rel=1e-3)
        assert row["AN2_lim_fe"] * defn == pytest.approx(row["AN2_lim_shape"], rel=5e-3)
    assert TURB.SC_ST1_TAPER == pytest.approx(t1) and TURB.sc_shape_factor() == pytest.approx(k1 / k3) == pytest.approx(1.3215, abs=1e-3)
    assert TURB.sc_shape_factor(h1) == pytest.approx(TURB.sc_shape_factor())
    assert TURB.sc_shape_factor(0.75) < TURB.sc_shape_factor(0.9)


def test_v23_sc_an2_ccx_results_current():
    """проверка CalculiX предела AN² (make_jobs_sc_an2.py): файл результата - от текущей таблицы (отпечаток), все 60 случаев; опорная
    геометрия frame3 - поправка формы 1"""
    import make_jobs_sc_an2 as SA
    if not os.path.exists(SA.OUT_RES):
        pytest.skip("sc_an2_ccx_results.json ещё не посчитан")
    d = json.load(open(SA.OUT_RES, encoding="utf-8"))
    assert d["table_hash"] == SA.table()[1] and len(d["rows"]) == len(SA.cases()) == 60
    assert all(r["shape_factor"] == pytest.approx(1.0) for r in d["rows"] if r.get("ref"))


# =========================================================================== ползучесть колеса компрессора: запись и сводка
def test_v23_creep_field(monkeypatch):
    """запись допустимой концепции несёт creep (bool): эталон CREEP_REF - True (флаг «нужен расчёт ползучести»), эталон 5473 -
    False; недопустимая - без поля; creep_rec выключен - поля нет"""
    prof, kv, ids = CREEP_REF
    monkeypatch.setattr(PS, "PROFILE", prof)
    r = PE.evaluate(_genome(prof, ids), kv)
    assert r["feasible"] and r["creep"] is True and any("ползучест" in f for f in r["flags"])
    assert r["life_hot_min_x2_h"] >= TURB.LIFE_MIN
    assert PEL.compact(r, [0.5] * 3)["creep"] is True
    r2 = _ref_aws(monkeypatch, "KV-1:001:00005473", detail=False)
    assert r2["feasible"] and r2["creep"] is False and not any("ползучест" in f for f in r2.get("flags", []))
    r3 = _ref_aws(monkeypatch, "KV-3:000:00005973", detail=False)
    assert not r3["feasible"] and "creep" not in r3
    monkeypatch.setitem(PE.V23_REC, "creep", False)
    monkeypatch.setattr(PS, "PROFILE", prof)
    r4 = PE.evaluate(_genome(prof, ids), kv)
    assert r4["feasible"] and "creep" not in r4 and PEL.compact(r4, [0.5] * 3)["creep"] is None


def test_v23_summary_no_creep():
    """сводка: best_no_creep / top_no_creep - лучшая точка каждой ниши без флага ползучести (creep is False) среди сохранённых;
    точки без поля creep (архивы до v2.3) не входят"""
    arch = PEL.NicheArchive()

    def mk(uid, fit, creep):
        return dict(uid=uid, fit=fit, creep=creep, eff=0.3, mass=10.0, parts=50.0, pnp=8.0, trl=8, fit_trl=fit, viol=0.0, feas=True,
                    label=uid)
    arch.cells[(0, 0, 0, 0)] = dict(best=mk("a", 12.0, True), front=[mk("b", 11.0, False), mk("c", 11.5, None)], infeas=None, front_p=[])
    arch.cells[(1, 0, 0, 0)] = dict(best=mk("d", 10.0, False), front=[], infeas=None, front_p=[])
    arch.cells[(2, 0, 0, 0)] = dict(best=mk("e", 13.0, None), front=[], infeas=None, front_p=[])
    nc = PEL.no_creep(arch, sorted(arch.cells))
    assert [b["uid"] for _, b in nc] == ["b", "d"]
    assert "creep" in PEL.REC_KEYS and "life_x2_h" in PEL.REC_KEYS
    c = PEL.compact(dict(uid="u", feasible=True, creep=True, life_hot_min_x2_h=30000.0), [0.5] * 3)
    assert c["creep"] is True and c["life_x2_h"] == 30000.0


# =========================================================================== отпечаток пространства
def test_v23_space_hash_tracks_switches(monkeypatch):
    """отпечаток пространства (v2.3): все переключатели модели (реестры v2-правил, v2.1, v2.2, v2.3; флаги V2_* модулей оценки -
    в том числе V2_GEOM_FROM_BLOCKS, V2_SEEDS_PROFILE, V2_ORC_CARNOT, V2_WATER, V2_IBC_SOURCE, mass_model.V2_FIXES / V21_FIXES),
    названные постоянные (X_MIX_FRAC, K2_AIR, EXH_PKG_LOSS_F, DT_COOL, постоянные кривой ×2 и монокристалла) и точки KVS - другое
    значение даёт другой отпечаток, возврат - прежний; профиль sc - свой отпечаток"""
    ST, FS = T.ST(), T.FS()
    h = PS.space_hash()
    toggles = [reg for reg in PE.v23_switches().values()]
    toggles += [PE.v21_switches()["v21_mm_" + next(iter(PE.MM.V21_FIXES))], (PE.MM.V2_FIXES, next(iter(PE.MM.V2_FIXES))),
                (PS.V2_DECODE, "ncool"), next(iter(PE.v2_rule_switches().values())), next(iter(PE.v22_switches().values()))]
    for d, key in toggles:
        old = d[key] if isinstance(d, dict) else getattr(d, key)
        (monkeypatch.setitem if isinstance(d, dict) else monkeypatch.setattr)(d, key, not old)
        assert PS.space_hash() != h, key
        (monkeypatch.setitem if isinstance(d, dict) else monkeypatch.setattr)(d, key, old)
        assert PS.space_hash() == h
    attrs = [(PE, "V2_GEOM_FROM_BLOCKS", None), (PS, "V2_SEEDS_PROFILE", None), (HR, "V2_ORC_CARNOT", None), (HR, "V2_WATER", None),
             (HR, "V2_IBC_SOURCE", None), (TURB, "V2_LIFE", None), (TURB, "X_MIX_FRAC", 0.9), (TURB, "K2_AIR", 0.12),
             (EV, "EXH_PKG_LOSS_F", 0.7), (ST, "DT_COOL", 150.0), (TURB, "SC_T41_DT", 25.0), (TURB, "SC_ST1_TAPER", 0.6),
             (TURB, "SC_AN2_LIFE_H", 50000.0), (TURB, "LIFE_FACTOR_MIN", 1.5), (TURB, "LIFE_MIN", 30000.0)]
    for mod, name, new in attrs:
        old = getattr(mod, name)
        monkeypatch.setattr(mod, name, (not old) if new is None else new)
        assert PS.space_hash() != h, name
        monkeypatch.setattr(mod, name, old)
        assert PS.space_hash() == h
    cm = ST.creep_material                         # сдвиг кривой монокристалла (+75 K, оценка) - постоянная в коде функции
    monkeypatch.setattr(ST, "creep_material", lambda mat: (50.0, "мутация") if mat == "SC" else cm(mat))
    assert PS.space_hash() != h
    monkeypatch.setattr(ST, "creep_material", cm)
    assert PS.space_hash() == h
    eta0 = FS.ETA_EL_BY_POINT                     # КПД на стыке по исполнению точки - в отпечатке при любой раскладке (KVS-4)
    monkeypatch.setattr(FS, "ETA_EL_BY_POINT", not eta0)
    assert PS.space_hash() != h
    monkeypatch.setattr(FS, "ETA_EL_BY_POINT", eta0)
    assert PS.space_hash() == h
    tgt = FS._TGT["KVS-1"]
    monkeypatch.setitem(tgt, "n_pkg", tgt["n_pkg"] + 100.0)
    assert PS.space_hash() != h
    monkeypatch.setitem(tgt, "n_pkg", tgt["n_pkg"] - 100.0)
    assert PS.space_hash() == h
    monkeypatch.setattr(PS, "PROFILE", "sc")
    hs = PS.space_hash()
    monkeypatch.setattr(PS, "PROFILE", "simple_plus")
    assert PS.space_hash() not in (h, hs)


def test_v23_jobs_files_valid_for_runner(monkeypatch):
    """задания AWS v2.3 (make_jobs_process.py --v23, собираются от коммита): 24 части, точки профиля (sc - KVS-1…KVS-5), первая
    строка задачи - проверка отпечатка пространства, и он совпадает с кодом рабочей копии (иначе пересобрать), переключатели при
    сборке включены, plan раннера - код 0, все машины до сторожа - меньше 2000 долл."""
    import make_jobs_process as MJ
    paths = {pk: os.path.join(HERE, f"jobs_process_v23_{pk}.json") for pk in MJ.V2_PROFILES}
    if not all(os.path.exists(p) for p in paths.values()):
        pytest.skip("jobs_process_v23_*.json ещё не собраны (собираются от коммита)")
    sys.path.insert(0, os.path.join(HERE, "..", "platform", "aws"))
    import runner
    for pk, path in paths.items():
        d = json.load(open(path, encoding="utf-8"))
        jobs = runner.load_jobs(path)
        assert len(jobs) == 24 and d["profile"] == pk
        monkeypatch.setattr(PS, "PROFILE", MJ.V2_PROFILES[pk])
        h = PS.space_hash()
        assert d["code"]["space_hash_job"] == h, f"{pk}: отпечаток кода {h} != задания {d['code']['space_hash_job']} - пересобрать"
        kvs = set(MJ.v23_evals(pk))
        for j in jobs:
            lines = j.command.split("\n")
            assert lines[1] == f"export GTU_PROCESS_PROFILE={MJ.V2_PROFILES[pk]}" and f"h == '{h}'" in lines[2]
            assert all(kv in j.command for kv in kvs)
        assert not d["code"]["switches_off"] and d["plan_check"]["exit_code"] == 0
        assert d["estimate"]["upper_bound_watchdog_usd"] < 2000
        assert all(f"process_aws_v23_{pk}_" in m for m in d["merge"]["commands"])
