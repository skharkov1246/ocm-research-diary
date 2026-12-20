"""Температура выхлопа одновальных решений gtu_family после штрафа частоты (family_rpm_egt.py).

Запуск из корня репозитория: python3 -m pytest -q routes/gtu/validation/test_family_rpm_egt.py
"""
import json
import math
import os
import re
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import family_rpm_egt as R  # noqa: E402

F = R.F
RES = os.path.join(HERE, "family_rpm_egt.json")
PR, G = 6.0, 20.0           # точка сетки и расход - придуманные (FIXTURE), как в test_gtu_family.py


def _slot(rpm0):
    return dict(model="FIXTURE", variant="генератор", P_kW=5000.0 * 0.957, P_shaft_kW=5000.0, G_air=G, EGT0=520.0, eta0=27.0,
                rpm0=rpm0, pkg=(10.0, 3.0, 3.0), eta_gen=0.957)


def _p():
    return dict(arch="1В-1Ц", cool="U", PR=PR, T41=950, w=250.0, eta=28.0, EGT=500.0)


@pytest.mark.parametrize("k, branch", [(1.10, "прямо"), (1.414 * 1.10, "двусторонний вход колеса"), (0.90, "прямо")])
def test_penalty_matches_best_for(k, branch):
    """штраф, записанный здесь заново, совпадает с gtu_family.best_for (ветка, k, КПД после штрафа)"""
    n = F.E.comp_stage(F.E.T0, F.E.P0, PR, G, "ti")["rpm"]
    s, p = _slot(n * k), _p()
    b, kk, eta1 = R.penalty(s, p, "1В-1Ц")
    r = F.best_for(s, [p], "1В-1Ц", "U", 0.0)
    assert b == branch == r["rpm_fit"] and kk == pytest.approx(k, rel=1e-12) and round(kk, 2) == r["rpm_k"]
    assert round(eta1, 1) == r["eta"] < 28.0


@pytest.mark.parametrize("k", [1.17, 0.80, 1.65])
def test_penalty_gap_outside_branches(k):
    """между ветками (1,14 < k < 0,84·1,414) и вне их решения нет - как у best_for"""
    n = F.E.comp_stage(F.E.T0, F.E.P0, PR, G, "ti")["rpm"]
    s, p = _slot(n * k), _p()
    assert R.penalty(s, p, "1В-1Ц")[0] is None and R.penalty(s, p, "1В-1Ц")[2] is None
    assert F.best_for(s, [p], "1В-1Ц", "U", 0.0) is None


def test_balance_zero_without_penalty_and_matches_cp():
    """без штрафа выхлоп не меняется; со штрафом прирост температуры = добавочная теплота / (выхлоп · cp), cp - разностью
    энтальпий FastGas около средней температуры (вторая запись)"""
    T, dq = R.egt_balance(5000.0, 28.0, 28.0, 500.0, 20.0, 1.0, 0.015)
    assert T == pytest.approx(500.0, abs=1e-6) and dq == 0.0
    T1, dq1 = R.egt_balance(5000.0, 28.0, 27.0, 500.0, 20.0, 1.0, 0.015)
    assert dq1 == pytest.approx(5000.0 * (100 / 27 - 100 / 28))
    E = R.FS._E()
    b = E.bfrac(0.015 / 0.985)
    Tm = (500.0 + T1) / 2 + 273.15
    cp = (E.h(Tm + 1, b) - E.h(Tm - 1, b)) / 2
    assert T1 - 500.0 == pytest.approx(dq1 * 1e3 / (20.0 * cp), rel=0.01)


_JOBS = {}


def _jobs():
    """задания и строки итога: настоящие слоты пакетов (gtu_family.slots по fleet/*.json) и решения gtu_family_results.json"""
    if not _JOBS:
        import glob
        fam = json.load(open(R.FAM, encoding="utf-8"))
        slots = F.slots(sorted(glob.glob(os.path.join(R.GTU, "fleet", "*.json"))))
        _JOBS["jobs"] = R.jobs(fam, slots)
        _JOBS["rows"] = json.load(open(RES, encoding="utf-8"))["rows"]
    return _JOBS["jobs"], _JOBS["rows"]


# допуски свежего счёта при другой версии ПО (python, cantera не те, что в поле software итога): T41 и КПД компрессора способа
# cycle подбираются brentq (xtol 0,02 K и 2e-5) - при другом пути итераций точка сдвигается в пределах этих допусков;
# остальные числа - до 1e-4 относительно. При том же ПО счёт повторяется до 1e-9
LOOSE_ABS = {"T41_C": 0.1, "EGT_C": 0.1, "dEGT_K": 0.1, "d_vs_balance_K": 0.1, "eta_pc": 2e-4, "d_eta_pc": 2e-4, "eff_pct": 2e-3,
             "sp_work_kJkg": 0.1}


def _loose(d):
    import cantera
    return d["software"] != "python " + sys.version.split()[0] + ", cantera " + cantera.__version__


def _same(fresh, stored, path="", loose=False):
    """свежий счёт против строки файла: числа - до 1e-9 (относительно) или, при loose, с допусками LOOSE_ABS; остальное -
    равенство"""
    if isinstance(stored, dict):
        assert isinstance(fresh, dict) and set(fresh) == set(stored), path
        for k in stored:
            _same(fresh[k], stored[k], f"{path}/{k}", loose)
    elif isinstance(stored, float):
        k = path.rsplit("/", 1)[-1]
        if loose:
            assert fresh == (pytest.approx(stored, abs=LOOSE_ABS[k]) if k in LOOSE_ABS else
                             pytest.approx(stored, rel=1e-4, abs=1e-6)), path
        else:
            assert fresh == pytest.approx(stored, rel=1e-9, abs=1e-9), path
    else:
        assert fresh == stored, path


_FRESH = []


def _fresh_rows():
    """все строки итога, посчитанные заново: one() по каждому заданию jobs(), до 4 процессов (время - как у скрипта); строки
    Taurus 60 проходят ветку способа cycle (egt_cycle)"""
    if not _FRESH:
        from concurrent.futures import ProcessPoolExecutor
        js, _ = _jobs()
        with ProcessPoolExecutor(max_workers=min(4, os.cpu_count() or 1)) as ex:
            _FRESH.extend(json.loads(json.dumps(r, default=float)) for r in ex.map(R.one, js))
    return _FRESH


ROW_IDS = ([f"{i}:{r['model']}:{r['scenario']}" for i, r in enumerate(json.load(open(RES, encoding="utf-8"))["rows"])]
           if os.path.exists(RES) else [])


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_jobs_match_rows():
    """задания jobs() из gtu_family_results.json - те же 55 одновальных решений и в том же порядке, что строки итога"""
    js, rows = _jobs()
    assert len(js) == len(rows) >= 50
    assert [(j[1]["model"], j[1]["variant"], j[2]) for j in js] == [(r["model"], r["variant"], r["scenario"]) for r in rows]
    assert all(j[3]["arch"].startswith("1В") for j in js)


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
@pytest.mark.parametrize("rid", ROW_IDS)
def test_fresh_row_matches_results_file(rid):
    """каждая строка итога (оба способа; у Taurus 60 - и cycle: КПД компрессора, T41, выхлоп, dEGT_K, d_vs_balance_K, класс)
    пересчитана one() заново и совпадает с файлом поле в поле"""
    i = int(rid.split(":")[0])
    d = json.load(open(RES, encoding="utf-8"))
    row = d["rows"][i]
    out = _fresh_rows()[i]
    _same(out, row, rid, _loose(d))
    assert ("cycle" in out) is (row["model"] in R.CYCLE_MODELS)


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
@pytest.mark.parametrize("model, scen", [("Mars 100", "базовый"),            # прямой вход, паспортный КПД генератора 0,957
                                         ("SGT-100 (5.4 MW)", "строгий")])   # двусторонний вход колеса
def test_one_fresh_on_shaft_basis(model, scen):
    """баланс энергии свежего one() - на мощности НА ВАЛУ: ΔQ = (P_клеммы / КПД генератора)·(1/η_после - 1/η_до) - вторая
    запись через паспортную мощность на клеммах и КПД генератора слота (подстановка мощности на клеммах вместо мощности на валу
    даёт ΔQ на 4 % ниже)"""
    js, rows = _jobs()
    i = [k for k, j in enumerate(js) if j[1]["model"] == model and j[2] == scen]
    assert len(i) == 1
    job, out = js[i[0]], _fresh_rows()[i[0]]
    slot = job[0]
    assert slot["eta_gen"] < 0.97 and slot["P_shaft_kW"] == pytest.approx(slot["P_kW"] / slot["eta_gen"], rel=1e-4)
    dq = slot["P_kW"] / slot["eta_gen"] * (100.0 / out["eta_after_pct"] - 100.0 / out["eta_grid_pct"])
    assert out["dQ_kW"] == pytest.approx(dq, rel=2e-4)
    r0 = R.cyc(job[3])
    T, _ = R.egt_balance(slot["P_kW"] / slot["eta_gen"], out["eta_grid_pct"], out["eta_after_pct"], out["EGT_grid_C"],
                         out["G_air_kg_s"], r0["W_exh"], r0["Wf"])
    assert out["EGT_after_C"] == pytest.approx(T, abs=0.02)
    assert out["G_air_kg_s"] == pytest.approx(job[3]["G"], abs=0.05)          # расход воздуха - как у gtu_family (поле G)


def test_class_t41_is_gtu_family_cool_top():
    """верх класса охлаждения у способа cycle - последняя T41 сетки gtu_family.COOL (копия в CLASS_T41 сверяется)"""
    assert R.CLASS_T41 == {k: float(max(v["T"])) for k, v in F.COOL.items()}


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_cycle_rows_second_record():
    """строки способа cycle - вторая запись из полей файла и gtu_family, без вызова функций скрипта: точка цикла (gtu_cycle.cycle
    при найденных КПД компрессора и T41) даёт ту же удельную работу и КПД после штрафа; разность с балансом - выхлоп cycle минус
    выхлоп баланса; dEGT_K - от выхлопа пакета (EGT0 = выхлоп сетки минус dEGT сетки), а не от выхлопа сетки; верх класса -
    gtu_family.COOL; в допуске - по dEGT_K; сводка - диапазон разностей"""
    d = json.load(open(RES, encoding="utf-8"))
    js, rows = _jobs()
    cyc = [(j, r) for j, r in zip(js, rows) if "cycle" in r]
    assert [r["model"] for _, r in cyc] == [r["model"] for r in rows if r["model"] in R.CYCLE_MODELS] and len(cyc) >= 3
    dv = []
    for j, r in cyc:
        c, a, cl = r["cycle"], F.ARCH[r["arch"]], F.COOL[r["cool"]]
        p = R.GC.cycle(r["PR"], c["T41_C"], eta_pc=c["eta_pc"], eta_pt_gg=0.865, eta_pt_pt=0.885, x_ngv=cl["xn"], x_rot=cl["xr"],
                       x_leak=0.015, W1=1.0)
        p0 = R.GC.cycle(r["PR"], r["T41_C"], eta_pc=a["eta_pc"], eta_pt_gg=0.865, eta_pt_pt=0.885, x_ngv=cl["xn"], x_rot=cl["xr"],
                        x_leak=0.015, W1=1.0)
        assert p["sp_work_kJkg"] == pytest.approx(p0["sp_work_kJkg"], abs=0.05) and p["eff"] * 100 == pytest.approx(r["eta_after_pct"], abs=1e-3)
        assert c["EGT_C"] == pytest.approx(p["EGT_C"], abs=1e-6) and c["d_eta_pc"] == pytest.approx(c["eta_pc"] - a["eta_pc"], abs=1e-12)
        egt0 = r["EGT_grid_C"] - r["dEGT_grid_K"]
        assert egt0 == pytest.approx(j[0]["EGT0"], abs=1e-9)
        assert c["d_vs_balance_K"] == pytest.approx(c["EGT_C"] - r["EGT_after_C"], abs=1e-9)
        assert c["dEGT_K"] == pytest.approx(c["EGT_C"] - egt0, abs=1e-9)
        top = float(max(cl["T"]))
        assert c["T41_class_top_C"] == top and c["T41_above_class"] is (c["T41_C"] > top)
        lim = r["dT_limit_K"]
        assert c["ok_after"] is (None if lim is None else c["dEGT_K"] <= lim)
        assert c["d_eta_pc"] < 0 and c["T41_C"] > r["T41_C"]
        dv.append(c["EGT_C"] - r["EGT_after_C"])
    assert d["summary"]["cycle_vs_balance_K"] == [pytest.approx(min(dv), abs=1e-9), pytest.approx(max(dv), abs=1e-9)]


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_results_file_dq_on_shaft_power():
    """все строки файла: добавочная теплота посчитана от мощности на валу слота, а не на клеммах (вторая запись - P_клеммы /
    КПД генератора слота)"""
    js, rows = _jobs()
    for j, r in zip(js, rows):
        s = j[0]
        dq = s["P_kW"] / s["eta_gen"] * (100.0 / r["eta_after_pct"] - 100.0 / r["eta_grid_pct"])
        assert r["dQ_kW"] == pytest.approx(dq, rel=2e-4, abs=1e-6), (r["model"], r["scenario"])


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_results_file():
    d = json.load(open(RES, encoding="utf-8"))
    rows, s = d["rows"], d["summary"]
    assert s["file_check_all"] and s["penalty_check_all"] and len(rows) >= 50
    for r in rows:
        assert all(r["file_check"].values()) and r["penalty_check"]
        assert r["dT_after_K"] == pytest.approx(r["EGT_after_C"] - r["EGT_grid_C"])
        assert r["fuel_extra_pct"] == pytest.approx((r["eta_grid_pct"] / r["eta_after_pct"] - 1) * 100)
        assert r["dT_after_K"] >= 0 and (r["dT_after_K"] > 0) == (r["penalty_pp"] > 0)
        if r["dT_limit_K"] is not None:
            assert r["ok_after"] == (r["dEGT_after_K"] <= r["dT_limit_K"] + 1e-9)
            assert r["ok_before"] == (r["dEGT_grid_K"] <= r["dT_limit_K"] + 1e-9)
            assert r["ok_before"]                      # отбор gtu_family шёл по точке до штрафа - до штрафа допуск выполнен
        if "cycle" in r:                               # вторая запись: штраф как потеря КПД компрессора в цикле
            assert abs(r["cycle"]["d_vs_balance_K"]) < 5.0
            assert r["cycle"]["eff_pct"] == pytest.approx(r["eta_after_pct"], abs=1e-3)
    n1 = {k: sum(1 for r in rows if r["scenario"] == k) for k in R.SCEN}
    again = json.loads(json.dumps(R.summarize(rows, n1), default=float))
    assert again == s
    assert s["all_scenarios_with_limit"]["n_exceed_after"] == sum(len(s[k]["exceed"]) for k in R.SCEN)


MD = os.path.join(HERE, "family_rpm_egt.md")


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_md_section_is_generated_from_results():
    """раздел итога в md - ровно md_result(итог) между метками; тире - «—», а не дефис"""
    d = json.load(open(RES, encoding="utf-8"))
    s = open(MD, encoding="utf-8").read()
    assert s.count(R.MD_BEGIN) == 1 and s.count(R.MD_END) == 1
    sec = s[s.index(R.MD_BEGIN):s.index(R.MD_END) + len(R.MD_END)]
    assert sec == R.md_result(d) and " - " not in sec


NUM = r"[+−]?\d+(?:,\d+)?"
# слова сравнения и согласия, которые раздел может сказать о числах: после разбора их в тексте не остаётся
WORDS = re.compile(r"\b(?:выше|ниже|холоднее|горячее|совпали|не совпали|в допуске|сверх допуска|более высокой|вниз)\b")


def _near(s, x, what=""):
    """число текста s - округление x до стольких знаков, сколько напечатано"""
    dd = len(s.split(",")[1]) if "," in s else 0
    assert abs(float(s.replace("−", "-").replace(",", ".")) - x) <= 0.5 * 10 ** -dd + 1e-9, (what, s, x)


class _Text:
    def __init__(self, s):
        self.s = s

    def take(self, rx, what=""):
        m = re.search(rx, self.s)
        assert m, (what, rx, self.s[:400])
        self.s = self.s[:m.start()] + "§" + self.s[m.end():]
        return m


@pytest.mark.skipif(not os.path.exists(RES), reason="итог не посчитан")
def test_md_section_words_and_numbers_hold():
    """независимая сверка раздела итога md: числа и слова («совпали», «холоднее/горячее», «выше/не выше верха класса», «ниже на»,
    «в допуске/сверх допуска», счёт выходящих за допуск) - из строк итога и gtu_family.COOL/ARCH своим кодом, без md_result и
    summarize; после разбора в разделе не остаётся ни чисел, ни слов сравнения"""
    d = json.load(open(RES, encoding="utf-8"))
    rows = d["rows"]
    s = open(MD, encoding="utf-8").read()
    t = _Text(re.sub(r"[ \t]+", " ", s[s.index(R.MD_BEGIN) + len(R.MD_BEGIN):s.index(R.MD_END)]))
    yes = {True: "совпали", False: "не совпали"}
    m = t.take(r"Вход сверен: каждое из (\d+) одновальных решений \(`rows`\) пересчитано `best_for` из той же точки сетки — поля "
               r"(совпали|не совпали) с `gtu_family_results\.json` \(`summary\.file_check_all`\); штраф, записанный заново, и поле "
               r"`eta` (совпали|не совпали) \(`summary\.penalty_check_all`\)\.")
    assert int(m.group(1)) == len(rows)
    assert m.group(2) == yes[all(all(r["file_check"].values()) for r in rows)]
    assert m.group(3) == yes[all(r["penalty_check"] for r in rows)]
    cyc = [r for r in rows if "cycle" in r]
    dv = [r["cycle"]["EGT_C"] - r["EGT_after_C"] for r in cyc]
    m = t.take(rf"Два способа \(выхлоп `cycle` минус выхлоп баланса по (\d+) строкам, `summary\.cycle_vs_balance_K`\): ({NUM})…({NUM}) K "
               r"— по способу `cycle` выхлоп (холоднее|горячее|то холоднее, то горячее), чем по балансу(, во всех строках)?\.")
    assert int(m.group(1)) == len(cyc)
    _near(m.group(2), min(dv)), _near(m.group(3), max(dv))
    side = "холоднее" if max(dv) < 0 else ("горячее" if min(dv) > 0 else "то холоднее, то горячее")
    assert m.group(4) == side and bool(m.group(5)) is (side != "то холоднее, то горячее")
    # таблица по сценариям: счёт своим кодом
    lims = {k: v["dT"] for k, v in R.SCEN.items()}
    exc_all, n_lim = 0, 0
    for scen, lim in lims.items():
        rs = [r for r in rows if r["scenario"] == scen]
        pen = [r for r in rs if r["eta_after_pct"] < r["eta_grid_pct"]]
        dT = [r["EGT_after_C"] - r["EGT_grid_C"] for r in pen]
        fu = [(r["eta_grid_pct"] / r["eta_after_pct"] - 1) * 100 for r in pen]
        egt0 = [r["EGT_grid_C"] - r["dEGT_grid_K"] for r in rs]
        exc = [] if lim is None else [r for r, e in zip(rs, egt0) if r["EGT_grid_C"] - e <= lim < r["EGT_after_C"] - e]
        lab = "без ограничения" if lim is None else f"{scen} \\({lim} K\\)"
        m = t.take(rf"\| {lab} \| (\d+) \| ({NUM}) … ({NUM}) \| ({NUM}) … ({NUM}) \| (—|\d+)(?:: ([^|]+))? \|")
        assert int(m.group(1)) == len(rs) and pen
        for g, x in zip(m.groups()[1:5], (min(dT), max(dT), min(fu), max(fu))):
            _near(g, x, scen)
        if lim is None:
            assert m.group(6) == "—" and m.group(7) is None
            continue
        n_lim += len(rs)
        exc_all += len(exc)
        assert int(m.group(6)) == len(exc) and (m.group(7) is None) is (not exc)
        if exc:
            items = m.group(7).split("; ")
            assert len(items) == len(exc)
            for it, r in zip(items, exc):
                e = r["EGT_grid_C"] - r["dEGT_grid_K"]
                mm = re.fullmatch(rf"(.+) ({NUM}) → ({NUM}) K", it.strip())
                assert mm and mm.group(1) == r["model"].replace(" MW", " МВт").replace(".", ","), it
                _near(mm.group(2), r["EGT_grid_C"] - e, it), _near(mm.group(3), r["EGT_after_C"] - e, it)
    m = t.take(r"Всего за допуск по выхлопу после штрафа выходят (\d+) из (\d+) решений с допуском")
    assert (int(m.group(1)), int(m.group(2))) == (exc_all, n_lim)
    # способ cycle: каждая строка Taurus 60
    up = all(r["cycle"]["T41_C"] > r["T41_C"] for r in cyc)
    t.take(r"штраф как потеря КПД компрессора при той же мощности " +
           ("требует более высокой T41 во всех строках\\." if up else "меняет T41 \\(в части строк — вниз\\)\\."))
    above = set()
    for r in cyc:
        c, lim = r["cycle"], r["dT_limit_K"]
        top = max(F.COOL[r["cool"]]["T"])
        lab = "без ограничения" if lim is None else f"{r['scenario']} \\({lim} K\\)"
        m = t.take(rf"- {r['model']}, {lab}: решение {r['arch']} класса {r['cool']} \(π ({NUM}), T41 ({NUM}) °C\) — после штрафа T41 около "
                   rf"({NUM}) °C, (выше|не выше) верха класса {r['cool']} ({NUM}) °C; политропный КПД компрессора (ниже|выше) на ({NUM}); "
                   rf"выхлоп ({NUM}) °C против ({NUM}) °C по балансу(?:; dEGT ({NUM}) K — (в допуске|сверх допуска) (\d+) K)?\.")
        g = m.groups()
        d_pc = c["eta_pc"] - F.ARCH[r["arch"]]["eta_pc"]
        dEGT = c["EGT_C"] - (r["EGT_grid_C"] - r["dEGT_grid_K"])
        for x, y in zip((g[0], g[1], g[2], g[4], g[6], g[7], g[8]),
                        (r["PR"], r["T41_C"], c["T41_C"], top, abs(d_pc), c["EGT_C"], r["EGT_after_C"])):
            _near(x, y, r["scenario"])
        assert g[3] == ("выше" if c["T41_C"] > top else "не выше") and g[5] == ("ниже" if d_pc < 0 else "выше")
        if lim is None:
            assert g[9] is None
        else:
            _near(g[9], dEGT)
            assert g[10] == ("в допуске" if dEGT <= lim else "сверх допуска") and int(g[11]) == lim
        if c["T41_C"] > top:
            above.add((r["model"], r["arch"], r["cool"], r["PR"], r["T41_C"]))
    n_dist = len({(r["model"], r["arch"], r["cool"], r["PR"], r["T41_C"]) for r in cyc})
    m = t.take(r"выходят за верх своего класса охлаждения: (\d+) из (\d+)")
    assert (int(m.group(1)), int(m.group(2))) == (len(above), n_dist)
    m = t.take(r"выходящих за допуск по выхлопу \((\d+)\), и, по крайней мере, у решений Taurus 60, выходящих за свой класс "
               r"охлаждения \((\d+)\)")
    assert (int(m.group(1)), int(m.group(2))) == (exc_all, len(above))
    rest = re.sub(r"`[^`]*`|Taurus 60|\bT41\b|1В-[12]Ц|## Результат|1/η_после − 1/η_до", "¤", t.s)   # формула - не число
    assert not re.findall(r"\d", rest), rest
    assert not WORDS.findall(rest), (WORDS.findall(rest), rest)

