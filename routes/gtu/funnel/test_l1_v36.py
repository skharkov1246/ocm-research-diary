"""Правила уровня 1 v3.6 (отложенный патч .agent/held/2026-12-10/0002, разбор гибридов L1 v3.5 и предложения 5, 11 ревью).

Проверки:
  a. диск сборного ротора - поковка IN718 (make_model.MAT['IN718_forged'], сдвиг -161,4 K = fit_in718_forged.json, сдвиг по точке
     650 °C каталога: на 600-650 °C допускаемое не выше каталога; прежний сдвиг -135 K по 620 °C давал при 650 °C +21,5 %), обод
     не горячее 650 °C (disc_Trim_t / disc_Trim_pt у дисков IN718, у цельных колёс - нет); печатный IN718 остаётся -225 K; флаг
     DISC_V36 = False - материал и правила v3.5; strength_l1.disc_axial пишет T_rim_C; диск СТ: при цельных колёсах СТ (pt_blisk)
     - печатный IN718 без предела обода, иначе поковка и предел обода;
  b. merge_l1: dominant_reject (наибольшее относительное превышение, не первое по порядку; температурные правила - в долях
     100 K), разбор предела-диапазона из reject_detail, summary с разбором частей (det), disc_at_limit (>= 5,94), число концепций;
     на CSV L1 v3.5: 3644 строки, 2530 концепций, гибриды 336 строк и 236 концепций, 333 упёрлись в диск;
  c. потолок класса T41 на уровне 0 (funnel_space.t41_disc_cap / t41_lim): только неохлаждаемая осевая SC, 650 + 150 +
     перепад по наименьшему nt архетипа (T41_DISC_GAP = disc_cap_gap.json, замер по свободным осям уровня 1); потолок доходит до
     design, closure и ключа _sig уровня 0; окно T41 уровня 1 (var_spec) потолком не режется; кэш «нет замыкающей» зависит от
     потолка; DISC_CAP_V36 = False - как v3.5;
  d. одновальные гибриды: single_hybrid по нише, order_entries(skip_single_hybrids) на отборе v3d убирает 178 записей (столько же
     их строк в CSV L1 v3.5), run_parts и main передают флаг дальше (метаданные частей), make_jobs_l1 профиль v36 - флаг в
     командах и в метаданных, без входа v3e - отказ с объяснением;
  e. текучесть корня пера ступеней 2+ (strength_l1_3d.blade2_rules): K = калибровка l1_v36_blade2_calib.json (наибольший k по
     11 различным колёсам роли, повторы двух прогонов 3D - один раз; 11 из 11 отказов 3D отклонены, ложных 0), ступень 1
     правилом не проверяется; худшая ступень - наибольшее K·σ/σ0,2, граница 1,0 проходит; по умолчанию - мягкий флаг
     (funnel_l1.BLADE2_HARD = False), с BLADE2_HARD - отказ; у турбины и у СТ;
  f. камера: цели L1 (targets_l1.json) - Δp <= 4,85 % p3, NOx <= 9 ppmvd; ворота выбросов - тест test_combustor_gate.py;
  пересчёт: точка CSV с флагами v3.5 повторяет вердикт CSV, с флагами v3.6 - новые правила по данным пересчёта 10.12.2026.
Придуманные числа - FIXTURE (правило 18). ccx и оптимизатор не нужны. Запуск: python3 -m pytest -q test_l1_v36.py"""
import csv
import json
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import funnel_space as FS        # noqa: E402
import funnel_l1 as L1           # noqa: E402
import make_model as MK          # noqa: E402
import merge_l1 as MG            # noqa: E402
import strength_l1 as ST         # noqa: E402
import strength_l1_3d as S3      # noqa: E402

CSV35 = os.path.join(HERE, "aws", "l1_v35", "funnel_l1_KV-3_m3644.csv")
SEL_V3D = os.path.join(HERE, "l0_aws_v3d", "funnel_l0_select_KV-3_n200000.json")
FIT = os.path.join(HERE, "fit_in718_forged.json")
CAL = os.path.join(HERE, S3.BLADE2_CALIB)


@pytest.fixture
def flags():
    """флаги v3.6 после теста - как были"""
    old = (L1.DISC_V36, L1.BLADE2_V36, L1.BLADE2_HARD, FS.DISC_CAP_V36)
    yield
    L1.DISC_V36, L1.BLADE2_V36, L1.BLADE2_HARD, FS.DISC_CAP_V36 = old


def _conv(v):
    if v == "":
        return None
    try:
        f = float(v)
    except ValueError:
        return v
    return int(f) if f.is_integer() and "." not in v and "e" not in v.lower() else f


def _csv_recs():
    recs = [{k: _conv(v) for k, v in r.items()} for r in csv.DictReader(open(CSV35, encoding="utf-8"))]
    for r in recs:
        for k in ("reject", "reject_detail", "niche", "arch"):
            r[k] = r.get(k) or ""
    return recs


# =========================================================================== a. диск сборного ротора
def test_forged_in718_entry_matches_fit():
    m = MK.MAT["IN718_forged"]
    fit = json.load(open(FIT, encoding="utf-8"))
    assert m["dT_cap"] == fit["used_dT"] == fit["per_point_allow_dT"]["650"] == -161.4
    assert m["T_rim_max"] == 650.0 and m["rho"] == MK.MAT["IN718"]["rho"] == 8190.0
    assert MK.MAT["IN718"]["dT_cap"] == -225.0                       # печатный - как был
    assert fit["per_point_allow_dT"]["620"] == pytest.approx(-135.3, abs=0.05)
    assert fit["per_point_allow_dT"]["600"] == pytest.approx(-132.8, abs=0.05)
    assert fit["lsq_dT"] == pytest.approx(-143.9, abs=0.05)
    # допускаемые при принятом сдвиге против каталога: 650 °C - в пределах 0,1 %, 600 и 620 °C - ниже (в запас)
    assert ST.sigma_allow(650.0, dT_cap=-161.4)[0] == pytest.approx(200.0, rel=0.001)
    for T, cat in fit["allow_MPa"].items():
        rel = ST.sigma_allow(float(T), dT_cap=-161.4)[0] / cat - 1.0
        assert rel <= 0.001 and rel == pytest.approx(fit["used_vs_catalog"][T], abs=2e-4)
    # прежний сдвиг -135 K (по точке 620 °C): выше каталога на 620-650 °C, при 650 °C - на 21,5 % (ревью 10.12.2026)
    assert [round(ST.sigma_allow(T, dT_cap=-135.0)[0] / cat - 1.0, 3) for T, cat in ((620.0, 300.0), (650.0, 200.0))] == [0.002, 0.215]
    assert fit["prev_dT"] == -135.0 and fit["prev_vs_catalog"]["650"] == pytest.approx(0.2145, abs=1e-4)


def test_disc_material_assembled_vs_blisk(flags):
    L1.DISC_V36 = True
    assert L1.disc_material(False, "SC", None, 8700.0) == (8190.0, "IN718_forged", -161.4)
    assert L1.disc_material(True, "CM247LC", -50.0, 8500.0) == (8500.0, "CM247LC", -50.0)    # FIXTURE: сдвиг блиска
    L1.DISC_V36 = False
    assert L1.disc_material(False, "SC", None, 8700.0) == (8190.0, "IN718", -225.0)


def test_disc_axial_forged_thinner_and_reports_rim():
    args = (8190.0, 15000.0, 0.40, 0.06, 4.0, 700.0)               # FIXTURE: ρ, об/мин, Dm, H, масса лопаток, T обода
    dp = ST.disc_axial(*args, "IN718", -225.0)
    df = ST.disc_axial(*args, "IN718_forged", -161.4)
    assert df["ratio"] < dp["ratio"] and df["T_rim_C"] == dp["T_rim_C"] == 700.0 and df["dT_cap"] == -161.4


def test_disc_rules_rim_cap(flags):
    L1.DISC_V36 = True
    dk = dict(ratio=5.0, material="IN718_forged", T_rim_C=651.0)    # FIXTURE
    R = L1.disc_rules(dk, "t", "турбины")
    assert [(r["code"], r["ok"]) for r in R] == [("disc_t", True), ("disc_Trim_t", False)]
    assert all(r["ok"] for r in L1.disc_rules(dict(dk, T_rim_C=650.0), "t", "турбины"))
    assert [r["code"] for r in L1.disc_rules(dk, "pt", "СТ", cap=False)] == ["disc_pt"]           # цельное колесо СТ
    assert [r["code"] for r in L1.disc_rules(dict(dk, material="CM247LC"), "t", "турбины")] == ["disc_t"]   # блиск
    L1.DISC_V36 = False
    assert [r["code"] for r in L1.disc_rules(dk, "t", "турбины")] == ["disc_t"]


# =========================================================================== b. итог слияния
def test_dominant_reject_largest_excess():
    r = dict(reject="soft_G|disc_t", reject_detail="")
    d = dict(rules_failed=[dict(code="soft_G", val=1.05, lim=1.0), dict(code="disc_t", val=9.0, lim=6.0),   # FIXTURE
                           dict(code="tRh_2", ok=False)])
    code, e, src = MG.dominant_reject(r, d)
    assert code == "disc_t" and e == pytest.approx(0.5) and src == "rules_failed"
    r2 = dict(reject="soft_G|tRh_2", reject_detail="soft_G: 1.2 при пределе 1 (FIXTURE); tRh_2: 0.25 при пределе 0.3 (FIXTURE)")
    code, e, src = MG.dominant_reject(r2)
    assert code == "soft_G" and src == "reject_detail"


def test_dominant_reject_temperature_in_100K():
    """предел-температура (°C): превышение в долях 100 K, а не к пределу в °C (40 K над 650 °C - 0,4, а не 6 %)"""
    d = dict(rules_failed=[dict(code="soft_G", val=1.2, lim=1.0), dict(code="disc_Trim_t", val=690.0, lim=650.0)])   # FIXTURE
    code, e, _ = MG.dominant_reject(dict(reject="soft_G|disc_Trim_t", reject_detail=""), d)
    assert code == "disc_Trim_t" and e == pytest.approx(0.4)
    assert MG.rel_excess(dict(code="disc_Trim_pt", val=661.7, lim=650.0)) == pytest.approx(0.117)              # FIXTURE
    assert MG.rel_excess(dict(code="soft_G", val=1.2, lim=1.0)) == pytest.approx(0.2)
    assert set(MG.REL_SCALE_K) >= {"disc_Trim_t", "disc_Trim_pt", "T41_class"}


def test_failed_rules_range_limit_from_detail():
    r = dict(reject_detail="tM2h_1: 1.25 при пределе 0.5–1.2 (FIXTURE); soft_G: 26.3 при пределе 25.7 (FIXTURE); x: без чисел")
    rules, src = MG.failed_rules(r)
    assert src == "reject_detail" and rules == [dict(code="tM2h_1", val=1.25, lim=[0.5, 1.2]),
                                                dict(code="soft_G", val=26.3, lim=25.7)]
    assert MG.rel_excess(rules[0]) == pytest.approx(L1.viol_raw([rules[0]]) - 1e-3) and MG.rel_excess(rules[0]) > 0


def test_summary_uses_part_details():
    """summary(recs, det): главное правило - по разбору части (все правила), а не по reject_detail (первые 4)"""
    base = dict(arch="гибрид", feasible=0, reject_detail="", disc_ratio_max=6.0, l0_feasible=1, score=None)   # FIXTURE
    recs = [dict(base, j=1, idx=11, reject="soft_G|disc_Trim_t"), dict(base, j=2, idx=11, reject="soft_G")]
    det = {1: dict(rules_failed=[dict(code="soft_G", val=1.05, lim=1.0), dict(code="disc_Trim_t", val=690.0, lim=650.0)])}
    h = MG.summary(recs, det)["by_arch"]["гибрид"]
    assert h["dominant_reject"] == {"disc_Trim_t": 1, "soft_G": 1}
    assert h["dominant_reject_source"] == {"rules_failed": 1, "reject_detail": 1}
    assert (h["n"], h["n_concepts"], h["disc_at_limit"]) == (2, 1, 2)
    assert MG.summary(recs)["by_arch"]["гибрид"]["dominant_reject"] == {"soft_G": 2}


def test_summary_on_l1_v35_csv():
    s = MG.summary(_csv_recs())
    assert (s["n"], s["n_concepts"], s["feasible"]) == (3644, 2530, 207)
    assert s["disc_at_limit"] == dict(threshold=5.94, n=1119)
    h = s["by_arch"]["гибрид"]
    assert (h["n"], h["n_concepts"], h["feasible"], h["disc_at_limit"]) == (336, 236, 0, 333)
    assert h["first_reject"]["soft_G"] == 320 and h["dominant_reject"] == {"soft_G": 336}


# =========================================================================== c. потолок T41
def _c(**kw):
    c = dict(turb="О", cool="N", mat_tw="SC", m_tw="литьё", nt=2, mat_hot=None)
    c.update(kw)
    return c


GAP = os.path.join(HERE, "disc_cap_gap.json")


def test_t41_disc_cap(flags):
    FS.DISC_CAP_V36 = True
    gap = json.load(open(GAP, encoding="utf-8"))
    assert {int(k): v for k, v in gap["gap_cap_K"].items()} == FS.T41_DISC_GAP
    g1 = FS.T41_DISC_GAP[1]
    for arch in ("гибрид", "кластер", "RDC", "безмасляный"):                  # nt 1-2: перепад по nt = 1
        assert FS.ARCH[arch]["allowed"].get("nt", FS._DEF["nt"])[0] == 1
        assert FS.t41_disc_cap(_c(arch=arch, nt=2)) == 650.0 + 150.0 + g1 == gap["cap_C"]["1"]
    assert FS.t41_lim(_c(arch="гибрид"))[0] == 800.0 + g1 and "v3.6" in FS.t41_lim(_c(arch="гибрид"))[1]
    assert FS.t41_disc_cap(_c(nt=3)) == 800.0 + FS.T41_DISC_GAP.get(3, max(FS.T41_DISC_GAP.values()))     # без архетипа - nt концепции
    # потолок выше всех T41, при которых у концепций замера обод ещё проходит (неподвижная точка T* = 800 + перепад(T*))
    assert 800.0 + g1 >= gap["T_star_max"] + gap["grid_margin_K"] - 1.0
    assert FS.t41_disc_cap(_c(mat_tw="CM247LC")) is None             # цельное литое колесо
    assert FS.t41_disc_cap(_c(turb="Р")) is None
    assert FS.t41_disc_cap(_c(cool="K")) is None                     # охлаждаемый ротор
    FS.DISC_CAP_V36 = False
    assert FS.t41_disc_cap(_c()) is None
    assert FS.t41_lim(_c())[0] == MK.t41_limit("О", "N", "SC", "литьё")[0]


def _v3d_two_shaft_hybrid():
    """двухвальный гибрид отбора v3d, собранный без потолка (как в L0 v3d): SC, ротор не охлаждается, окно T41 выше потолка"""
    sel = json.load(open(SEL_V3D, encoding="utf-8"))
    e = next(x for x in sel["selected"] if x["arch"] == "гибрид" and "|2р|" in x["niche"])
    FS.DISC_CAP_V36 = False
    c = FS.apply_case(FS.concept(e["idx"], sel["n"], sel["kv"], sel["seed"]), e["case_arch"])
    assert c["mat_tw"] == "SC" and c["turb"] == "О" and not MK.rotor_cooled(c["cool"], c["m_tw"])
    return sel, e, c


def test_var_spec_window_not_capped(flags):
    """уровень 1 проверяет обод сам (disc_rules) - окно T41 var_spec потолком уровня 0 не режется"""
    _, _, c = _v3d_two_shaft_hybrid()
    hi0 = dict((v[0], v[2]) for v in L1.var_spec(c))["t41"]
    FS.DISC_CAP_V36 = True
    hi1 = dict((v[0], v[2]) for v in L1.var_spec(c))["t41"]
    assert hi1 == hi0 == MK.t41_limit("О", c["cool"], "SC", c["m_tw"])[0] > FS.t41_disc_cap(c)


def test_l0_cap_reaches_sig_closure_design(flags):
    """потолок - в ключе _sig, в пределе замыкания (closure) и в окне T41 design (иначе уровень 0 считает окно без потолка)"""
    import copy
    sel, e, c = _v3d_two_shaft_hybrid()
    assert c["t41"] > 1000.0                                          # без потолка: T41 выше 1000 °C
    s0 = FS._sig(c)
    FS.DISC_CAP_V36 = True
    cap = FS.t41_disc_cap(c)
    s1 = FS._sig(c)
    assert s1 != s0 and round(cap, 3) in s1 and round(cap, 3) not in s0
    assert FS.closure(c)["t41_lim"] == round(cap, 1)
    u = dict(zip(FS.AXES, FS.design_matrix(sel["n"], sel["seed"])[e["idx"]]))
    cd = copy.deepcopy(c)
    FS.design(cd, u, FS.target(sel["kv"]))
    assert cd["t41"] <= cap + 1e-6 and cd["t41_hi"] <= cap + 1e-6


def test_noclose_cache_keyed_by_cap(flags, monkeypatch):
    """исход «нет замыкающей» (кэш _NOCLOSE) при потолке не переносится на счёт без потолка в том же процессе"""
    sel, e, c_off = _v3d_two_shaft_hybrid()
    monkeypatch.setattr(FS, "T41_DISC_GAP", {1: 100.0, 2: 100.0, 3: 100.0})        # FIXTURE: потолок 900 °C
    FS.DISC_CAP_V36 = True
    FS.concept(e["idx"], sel["n"], sel["kv"], sel["seed"])
    FS.DISC_CAP_V36 = False
    c2 = FS.apply_case(FS.concept(e["idx"], sel["n"], sel["kv"], sel["seed"]), e["case_arch"])
    assert (c2["mat_tw"], c2["turb"], c2["t41"]) == (c_off["mat_tw"], c_off["turb"], c_off["t41"])


# =========================================================================== d. одновальные гибриды
def test_single_hybrid_skip_on_v3d_select():
    sel = json.load(open(SEL_V3D, encoding="utf-8"))
    n_single = sum(L1.single_hybrid(e) for e in sel["selected"])
    rows = list(csv.DictReader(open(CSV35, encoding="utf-8")))
    assert n_single == sum(1 for r in rows if r["arch"] == "гибрид" and r["rotors"] == "1") == 178
    a = L1.order_entries(sel)
    b = L1.order_entries(sel, skip_single_hybrids=True)
    assert len(a) - len(b) == 178 and not any(L1.single_hybrid(e) for e in b)
    assert L1.single_hybrid(dict(arch="гибрид", niche="гибрид|1р|ОЦ|О|N")) and not L1.single_hybrid(dict(arch="гибрид", niche="гибрид|2р|ОЦ"))
    assert "178" in L1.SKIP_SINGLE_HYBRIDS_BASIS


def test_single_hybrids_fail_hub_rules_in_l1_v35():
    """основание флага: все 178 одновальных гибридов L1 v3.5 не проходят tM2h_2, tMw3t_2 и blade_t (не только soft_G и диск)"""
    rows = [r for r in csv.DictReader(open(CSV35, encoding="utf-8")) if r["arch"] == "гибрид" and r["rotors"] == "1"]
    assert len(rows) == 178
    assert all({"tM2h_2", "tMw3t_2", "blade_t"} <= set(r["reject"].split("|")) for r in rows)


def test_run_parts_skips_single_hybrids(monkeypatch, tmp_path):
    """run_parts: флаг убирает одновальные гибриды до счёта и пишет в метаданные частей, сколько убрано"""
    sel = json.load(open(SEL_V3D, encoding="utf-8"))
    seen = []

    def fake_eval(items, *a, **k):                                 # FIXTURE: без оптимизатора
        seen.extend(e for _, e in items)
        return [(dict({c: None for c in L1.COLUMNS}, j=j, t_s=0.0), {}) for j, _ in items]
    monkeypatch.setattr(L1, "evaluate_many", fake_eval)
    M_all = len(L1.order_entries(sel))
    for skip, n_skip in ((False, 0), (True, 178)):
        seen.clear()
        _, meta = L1.run_parts(SEL_V3D, None, [0], 200, str(tmp_path / str(skip)), 1, 1, strict=False, skip_single_hybrids=skip)
        assert (meta["M"], meta["skip_single_hybrids"], meta["n_skipped_single_hybrids"]) == (M_all - n_skip, skip, n_skip)
        assert seen and (not skip or not any(L1.single_hybrid(e) for e in seen))


def test_main_passes_skip_flag(monkeypatch):
    got = []
    monkeypatch.setattr(L1, "run_parts", lambda *a, **k: (got.append(k.get("skip_single_hybrids")) or
                                                          ([], dict(kv="KV-3", M=0, call=dict(variants=0, elapsed_s=0, s_per_variant_core=0)))))
    args = ["--input", SEL_V3D, "--shards", "200", "--shard", "0", "--workers", "1", "--out", "/nonexistent-FIXTURE"]
    assert L1.main(args + ["--skip-single-hybrids"]) == 0 and L1.main(args) == 0
    assert got == [True, False]


def test_make_jobs_v36_flag(monkeypatch):
    import make_jobs_l1 as MJ
    monkeypatch.setattr(MJ, "entries_available", lambda inp, skip=False: dict(n=3466, problems=[], n_skipped=178 if skip else 0))
    P, jobs, merge, tv, m = MJ.build("v36")
    assert P["skip_single_hybrids"] is True and P["n_skipped_single_hybrids"] == 178
    assert all("--skip-single-hybrids" in j["command"] for j in jobs)
    if not os.path.exists(os.path.join(MJ.REPO, MJ.PROFILES["v36"]["input"])):
        with pytest.raises(SystemExit, match="v3e"):
            MJ.write_v36("/nonexistent-FIXTURE")


# =========================================================================== e. текучесть ступеней 2+
def test_blade2_k_from_calibration():
    if not os.path.exists(CAL):
        pytest.skip("нет l1_v36_blade2_calib.json")
    cal = json.load(open(CAL, encoding="utf-8"))
    for role in ("turb", "pt"):
        x = cal["roles"][role]
        assert S3.BLADE2_K[role] == x["K"] == x["k_range"][1]
        assert x["stage2_rule_K"] == dict(n=11, fail_3d=11, rejected=11, rejected_failing=11, false_rejects=0, missed=0)
        assert x["n_wheels"] == dict(stage2=11, stage1=11)
    assert cal["roles"]["turb"]["stage1_if_rule_K_applied"] == dict(n=11, fail_3d=4, rejected=11, rejected_failing=4, false_rejects=7,
                                                                     missed=0)
    assert cal["roles"]["pt"]["stage1_if_rule_K_applied"] == dict(n=11, fail_3d=3, rejected=11, rejected_failing=3, false_rejects=8,
                                                                   missed=0)
    # одна деталь - один раз: повторы (тот же отпечаток входа 3D) - пять концепций в обоих прогонах, по 4 колеса
    keys = [(w["j"], w["idx"], w["part"]) for w in cal["wheels"]]
    assert len(keys) == len(set(keys)) == 44
    assert len(cal["duplicates"]) == 20 and all(d["same_static_100"] for d in cal["duplicates"])
    assert sorted({d["dropped"]["j"] for d in cal["duplicates"]}) == [53, 131, 422, 428, 1018]
    assert cal["comp2"]["false_rejects"] == 0 and cal["comp2"]["rejected_L1"] == cal["comp2"]["failing_3d"] == 14


def test_blade2_rules_stage1_exempt():
    per = [dict(stage=1, T_blade_C=800.0, sigma_root_MPa=400.0, tau=0.7),          # FIXTURE
           dict(stage=2, T_blade_C=700.0, sigma_root_MPa=150.0, tau=0.6)]
    ys = S3.ys_wheel("in713c", 700.0)[0]
    R, w = S3.blade2_rules(per, "turb")
    assert [r["code"] for r in R] == ["yield_bl2"] and w["stage"] == 2
    assert w["yield_pred"] == pytest.approx(S3.BLADE2_K["turb"] * 150.0 / ys)
    assert R[0]["ok"] == (S3.BLADE2_K["turb"] * 150.0 / ys <= 1.0)
    assert "yield_pred" not in per[0]
    assert S3.blade2_rules(per[:1], "pt") == ([], None)
    lo = [per[0], dict(per[1], sigma_root_MPa=0.5 * ys / S3.BLADE2_K["pt"])]
    assert S3.blade2_rules(lo, "pt")[0][0]["ok"]


def test_blade2_worst_stage_and_boundary(monkeypatch):
    """худшая ступень - наибольшее K·σ/σ0,2 из ступеней 2+; ровно 1,0 - проходит"""
    monkeypatch.setitem(S3.BLADE2_K, "pt", 1.0)                                       # FIXTURE
    monkeypatch.setattr(S3, "ys_wheel", lambda alloy, T: (200.0, "FIXTURE"))
    per = [dict(stage=1, T_blade_C=800.0, sigma_root_MPa=900.0, tau=0.7),             # FIXTURE: ступень 1 - вне правила
           dict(stage=2, T_blade_C=700.0, sigma_root_MPa=100.0, tau=0.6),
           dict(stage=3, T_blade_C=650.0, sigma_root_MPa=200.0, tau=0.5)]
    R, w = S3.blade2_rules(per, "pt")
    assert w["stage"] == 3 and R[0]["code"] == "yield_pt2" and R[0]["val"] == 1.0 and R[0]["ok"]
    per[2]["sigma_root_MPa"] = 201.0
    R, w = S3.blade2_rules(per, "pt")
    assert w["stage"] == 3 and not R[0]["ok"]
    per[1]["sigma_root_MPa"], per[2]["sigma_root_MPa"] = 260.0, 50.0
    assert S3.blade2_rules(per, "pt")[1]["stage"] == 2


# =========================================================================== f. цели камеры L1
def test_combustor_l1_targets():
    t = json.load(open(os.path.join(GTU, "combustor", "targets_l1.json"), encoding="utf-8"))
    dp = next(x for x in t["targets"] if x["id"] == "dp_frac")
    assert dp["max"] * dp["at_GG1"]["p3_Pa"] == pytest.approx(dp["at_GG1"]["dp_Pa"], abs=0.5) and round(dp["max"] * 100, 2) == 4.85
    assert dp["at_GG1"]["dp_Pa"] == pytest.approx(37334.93) and next(x for x in t["targets"] if x["id"] == "nox_gas")["max"] == 9
    assert all(x["kind"] == "hard" for x in t["targets"])


# =========================================================================== пересчёт точки CSV
def _point(j):
    r = next(x for x in csv.DictReader(open(CSV35, encoding="utf-8")) if int(x["j"]) == j)
    sel = json.load(open(SEL_V3D, encoding="utf-8"))
    FS.DISC_CAP_V36 = False
    c0 = FS.apply_case(FS.concept(int(r["idx"]), sel["n"], sel["kv"], sel["seed"]), r["case_arch"])
    c = dict(c0)
    for name, lo, hi, kind in L1.var_spec(c0):
        c[name] = int(round(float(r[name]))) if kind == "int" else float(r[name])
    return r, c, FS.target(sel["kv"])


@pytest.mark.parametrize("j", [1746])
def test_two_shaft_hybrid_point_v35_vs_v36(flags, j):
    r, c, tgt = _point(j)
    L1.DISC_V36, L1.BLADE2_V36 = False, False
    ev = L1.evaluate_point(c, tgt)
    assert {b["code"] for b in ev["bad"]} == set(r["reject"].split("|"))
    assert ev["strength"]["turb"]["disc"]["material"] == "IN718"
    L1.DISC_V36, L1.BLADE2_V36, L1.BLADE2_HARD, FS.DISC_CAP_V36 = True, True, False, True
    ev = L1.evaluate_point(c, tgt)
    dk = ev["strength"]["turb"]["disc"]
    assert dk["material"] == "IN718_forged" and dk["T_rim_C"] == pytest.approx(ev["strength"]["turb"]["T_blade_C"] - 150.0)
    codes = {b["code"] for b in ev["bad"]}
    # пересчёт 10.12.2026: металл лопатки 801,16 °C, обод 651,16 °C > 650; disc_t (5,9997 у печатного) снят поковкой
    assert dk["T_rim_C"] == pytest.approx(651.156, abs=0.01) and "disc_Trim_t" in codes and "disc_t" not in codes
    assert codes == {"soft_G", "tRh_2", "blade_pt", "disc_Trim_t"} and "T41_class" not in codes
    # мягкие флаги по умолчанию (BLADE2_HARD = False): ступени 2+ турбины и СТ
    assert {"yield_bl2", "yield_pt2"} <= set(ev["soft"]) and not {"yield_bl2", "yield_pt2"} & codes
    # диск СТ сборный (колёса СТ не цельные): поковка и предел обода
    assert not any(ev["g"]["pt_blisk"]) and ev["strength"]["pt"]["disc"]["material"] == "IN718_forged"
    assert "disc_Trim_pt" in {r["code"] for r in ev["rules"]}
    L1.BLADE2_HARD = True
    assert {"yield_bl2", "yield_pt2"} <= {b["code"] for b in L1.evaluate_point(c, tgt)["bad"]}


@pytest.mark.parametrize("v35", [True, False])
def test_pt_blisk_disc_printed_without_rim_rule(flags, monkeypatch, v35):
    """цельные колёса СТ (pt_blisk): диск СТ - по кривой печатного IN718 (как v3.5), без предела обода; обе ветви прочности СТ
    (STRENGTH_V35 и прежняя по ступеням)"""
    r, c, tgt = _point(1746)
    L1.DISC_V36, L1.BLADE2_V36, FS.DISC_CAP_V36 = True, True, True
    monkeypatch.setattr(L1, "STRENGTH_V35", v35)
    real = FS._parts_for_make

    def blisk_pt(cc, g):
        out = list(real(cc, g))
        out[2] = [True] * len(out[2] or [True])
        return tuple(out)
    monkeypatch.setattr(FS, "_parts_for_make", blisk_pt)
    ev = L1.evaluate_point(c, tgt)
    dk = ev["strength"]["pt"]["disc"]
    assert all(ev["g"]["pt_blisk"]) and dk["material"] == "IN718" and dk["dT_cap"] == MK.MAT["IN718"]["dT_cap"] == -225.0
    codes = {r_["code"] for r_ in ev["rules"]}
    assert "disc_pt" in codes and "disc_Trim_pt" not in codes
    assert ev["strength"]["turb"]["disc"]["material"] == "IN718_forged" and "disc_Trim_t" in codes       # диск турбины - как был


@pytest.mark.parametrize("v35", [True, False])
def test_pt_disc_forged_both_strength_paths(flags, monkeypatch, v35):
    """сборный ротор СТ: диск СТ - поковка IN718 с пределом обода в обеих ветвях прочности СТ"""
    r, c, tgt = _point(1746)
    L1.DISC_V36, L1.BLADE2_V36, FS.DISC_CAP_V36 = True, True, True
    monkeypatch.setattr(L1, "STRENGTH_V35", v35)
    ev = L1.evaluate_point(c, tgt)
    dk = ev["strength"]["pt"]["disc"]
    assert not any(ev["g"]["pt_blisk"]) and dk["material"] == "IN718_forged" and dk["dT_cap"] == -161.4
    assert {"disc_pt", "disc_Trim_pt"} <= {r_["code"] for r_ in ev["rules"]}
