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
  c. потолок класса T41 на уровне 0 (funnel_space.t41_disc_cap / t41_lim): только неохлаждаемая осевая SC, 650 + T41_DISC_DROP +
     перепад по наименьшему nt архетипа (T41_DISC_GAP = disc_cap_gap_drop132.json, замер по свободным осям уровня 1, merge при
     перепаде 132 K повторяется из сырых строк; при 150 K - disc_cap_gap.json); потолок доходит до
     design, closure и ключа _sig уровня 0; окно T41 уровня 1 (var_spec) потолком не режется; кэш «нет замыкающей» зависит от
     потолка; DISC_CAP_V36 = False - как v3.5;
  d. одновальные гибриды: single_hybrid по нише, order_entries(skip_single_hybrids) на отборе v3d убирает 178 записей (столько же
     их строк в CSV L1 v3.5), run_parts и main передают флаг дальше (метаданные частей), make_jobs_l1 профиль v36 - флаг в
     командах и в метаданных, без входа v3e - отказ с объяснением; по холостому отбору v3e во временной копии - ветка main и
     первая строка команды машины - сверка sha256 кода уровня 1 и файлов, которые читает машина (код HEAD - проходит, чужой код
     или данные - отказ, код 1); замер аудитом open: funnel_l1.py (4 варианта, короткая оптимизация) и strength_l1.py --run-cases
     (2 случая, если есть ccx) читают из репозитория только файлы из своей сверки;
  e. текучесть корня пера ступеней 2+ (strength_l1_3d.blade2_rules): K = калибровка l1_v36_blade2_calib.json (наибольший k по
     11 различным колёсам роли, повторы двух прогонов 3D - один раз; 11 из 11 отказов 3D отклонены, ложных 0), ступень 1
     правилом не проверяется; худшая ступень - наибольшее K·σ/σ0,2, граница 1,0 проходит; по умолчанию - мягкий флаг
     (funnel_l1.BLADE2_HARD = False), с BLADE2_HARD - отказ; у турбины и у СТ;
  f. камера: цели L1 (targets_l1.json) - Δp <= 4,85 % p3, NOx <= 9 ppmvd; ворота выбросов - тест test_combustor_gate.py;
  g. перепад «лопатка − обод» (19.12.2026, решение (b)): один источник funnel_space.T41_DISC_DROP = 132 K - худшая точка
     локального расчёта продувки (disc_purge_hyb_results_local.json); funnel_l1.disc_drop() (v3.5 - 150 K), funnel_l2; обод
     диска турбины и СТ = металл лопатки − disc_drop() в каждой ветви прочности уровня 1 (STRENGTH_V35, CREEP_PER_STAGE, v1);
  h. габарит с обвязкой в отсеке пакета (ENV_V36, замечание L03): KV-3 - 2,6 × 3,2 × 3,27 м (ширина и высота пакета каждая своя,
     не квадрат min), правила env_W, env_H, env_L; счёт выходов за отсек в итоге повторного слияния - второй способ по CSV;
  i. ресурс диска по CalculiX (merge_l1.apply_fea_results, fea_life, замечание L12) и повторное слияние L1 v3.5 из CSV;
  j. уровень 0 v3e (вход L1 v3.6): профиль make_jobs_l0 как v3d (KV-3 200 000, 30 частей, 6 машин), папка l0_aws_v3e, первая
     строка команды машины сверяет sha256 кода уровня 0 (чужой код - отказ), файл задач jobs_l0_v3e_kv3.json - на коде HEAD;
  пересчёт: точка CSV с флагами v3.5 повторяет вердикт CSV, с флагами v3.6 - новые правила по данным пересчёта 10.12.2026.
Придуманные числа - FIXTURE (правило 18). ccx нужен только замеру машины CalculiX (без ccx - пропуск); оптимизатор - только замеру
машины уровня 1 (4 варианта, 1 старт). Запуск: python3 -m pytest -q test_l1_v36.py"""
import csv
import json
import os
import re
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
    old = (L1.DISC_V36, L1.BLADE2_V36, L1.BLADE2_HARD, FS.DISC_CAP_V36, L1.ENV_V36)
    yield
    L1.DISC_V36, L1.BLADE2_V36, L1.BLADE2_HARD, FS.DISC_CAP_V36, L1.ENV_V36 = old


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


GAP = os.path.join(HERE, "disc_cap_gap_drop132.json")       # потолок при перепаде 132 K (19.12.2026)
GAP150 = os.path.join(HERE, "disc_cap_gap.json")           # замер 10.12.2026 при 150 K


def test_t41_disc_cap(flags):
    FS.DISC_CAP_V36 = True
    gap = json.load(open(GAP, encoding="utf-8"))
    assert {int(k): v for k, v in gap["gap_cap_K"].items()} == FS.T41_DISC_GAP and gap["drop_K"] == FS.T41_DISC_DROP
    g1 = FS.T41_DISC_GAP[1]
    top = 650.0 + FS.T41_DISC_DROP                                  # обод 650 °C + перепад «лопатка − обод»
    for arch in ("гибрид", "кластер", "RDC", "безмасляный"):                  # nt 1-2: перепад по nt = 1
        assert FS.ARCH[arch]["allowed"].get("nt", FS._DEF["nt"])[0] == 1
        assert FS.t41_disc_cap(_c(arch=arch, nt=2)) == top + g1 == gap["cap_C"]["1"]
    assert FS.t41_lim(_c(arch="гибрид"))[0] == top + g1 and "v3.6" in FS.t41_lim(_c(arch="гибрид"))[1]
    assert FS.t41_disc_cap(_c(nt=3)) == top + FS.T41_DISC_GAP.get(3, max(FS.T41_DISC_GAP.values()))     # без архетипа - nt концепции
    # потолок выше всех T41, при которых у концепций замера обод ещё проходит (неподвижная точка T* = 650 + перепад «лопатка − обод»
    # + перепад(T*))
    assert top + g1 >= gap["T_star_max"] + gap["grid_margin_K"] - 1.0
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
    if not os.path.exists(os.path.join(MJ.REPO, MJ.PROFILES["v36"]["input"])):
        with pytest.raises(SystemExit, match="нет входа routes/gtu/funnel/l0_aws_v3e/"):
            MJ.build("v36")                                                  # без входа нет sha256 входа - задачи не собираются
    monkeypatch.setattr(MJ, "pins_v36", lambda: ({"routes/gtu/funnel/FIXTURE.py": "0" * 64}, "FIXTURE"))
    P, jobs, merge, tv, m = MJ.build("v36")
    assert P["skip_single_hybrids"] is True and P["n_skipped_single_hybrids"] == 178
    assert all("--skip-single-hybrids" in j["command"] for j in jobs)
    if not os.path.exists(os.path.join(MJ.REPO, MJ.PROFILES["v36"]["input"])):
        with pytest.raises(SystemExit, match="v3e") as e:
            MJ.write_v36("/nonexistent-FIXTURE")
        msg = str(e.value)                                                   # отказ называет файл задач и команду профиля v3e
        assert "make_jobs_l0.py --v3e" in msg and "jobs_l0_v3e_kv3.json" in msg and "ещё не заведён" not in msg


def _v36_dry_select(root):
    """FIXTURE: холостой отбор уровня 0 v3e - отбор v3d с отпечатком кода уровня 0 текущего кода (code_sha подменён) по пути входа
    профиля v36 во временной копии root (в ветку не кладётся)"""
    import funnel_l0 as L0
    import make_jobs_l1 as MJ
    sel = json.load(open(SEL_V3D, encoding="utf-8"))
    sel["code_sha"] = L0.code_sha()
    sel["title"] = "FIXTURE: холостой отбор v3e (отбор v3d, code_sha текущего кода уровня 0)"
    p = root / MJ.PROFILES["v36"]["input"]
    p.parent.mkdir(parents=True)
    p.write_text(json.dumps(sel, ensure_ascii=False), encoding="utf-8")
    return p


def test_make_jobs_v36_branch_main_and_code_pins(tmp_path, monkeypatch, flags):
    """make_jobs_l1 --v36 по холостому отбору v3e во временной копии: ветка main (input, plan, _comment; не claude/lucid-allen-yvps5d,
    где кода v3.6 нет); первая строка команды каждой машины и l1-starts2x - сверка sha256 кода уровня 1 (funnel_l1.CODE_FILES,
    калибровка 3D, код уровня 0), прочих файлов, которые читает машина (V36_DATA_PIN: gtu_explore.py и данные), = HEAD и входного
    отбора = файл сборки; в копии с файлами HEAD - код 0, с изменённым файлом кода или данных или с другим отбором того же кода
    уровня 0 (load_select его принимает) - отказ (код 1) до счёта. Машина CalculiX (jobs_l1_v36_fea.json) - та же ветка и сверка
    своих четырёх файлов (V36_FEA_PIN, те же sha256, что у уровня 1). --branch передаётся сборке"""
    import hashlib
    import shutil
    import subprocess
    import funnel_l0 as L0
    import make_jobs_l0 as J0
    import make_jobs_l1 as MJ
    repo0 = MJ.REPO
    root = tmp_path / "repo"
    _v36_dry_select(root)
    monkeypatch.setattr(MJ, "REPO", str(root))
    for d in ("plan", "out"):
        (tmp_path / d).mkdir()
    assert MJ.main(["--v36", "--plan-out", str(tmp_path / "plan"), "--out-dir", str(tmp_path / "out")]) == 0
    doc = json.load(open(tmp_path / "out" / MJ.PROFILES["v36"]["file"], encoding="utf-8"))
    fj = json.load(open(tmp_path / "out" / MJ.PROFILES["v36"]["fea_file"], encoding="utf-8"))
    assert doc["input"]["branch"] == MJ.V36_BRANCH == "main" and doc["plan_check"]["exit_code"] == fj["plan_check"]["exit_code"] == 0
    assert "--branch main " in doc["plan_check"]["command"] and "--branch main " in fj["plan_check"]["command"]
    assert "ветка main" in doc["_comment"] and "lucid-allen" not in json.dumps([doc, fj], ensure_ascii=False)
    assert doc["input"]["entries"] == doc["input"]["M"] == 3644 - 178 and doc["input"]["skip_single_hybrids"] is True
    # пины - файлы кода уровня 1, калибровка 3D и код уровня 0; sha256 = рабочая копия = HEAD (если файл не менялся после коммита)
    pins = dict(doc["input"]["code_sha256"])
    inp = MJ.PROFILES["v36"]["input"]
    assert set(MJ.v36_pin_files()) == set(L1.CODE_FILES) | {"l1_calib_3d.json"} | set(J0.V3E_PIN)
    assert set(MJ.V36_DATA_PIN) == {"routes/gtu/gtu_explore.py", "routes/gtu/gtu_family_results.json",
                                    "routes/gtu/fleet/gtu_fleet_taurus60.json", "routes/gtu/frame3/frame3_point_results.json",
                                    "routes/gtu/frame3/frame3_fea_results.json", "routes/gtu/platform/fea/disk_results.json",
                                    "routes/gtu/platform/fea/materials.json"}
    assert f"routes/gtu/fleet/{L1.FS.FLEET[L1.FS.KV['KV-3'][0]]}" in MJ.V36_DATA_PIN             # паспорт точки KV-3
    assert list(pins) == ([f"routes/gtu/funnel/{f}" for f in MJ.v36_pin_files()] + list(MJ.V36_DATA_PIN) + [inp]
                          ) and doc["input"]["l1_code_sha"] == L1.code_sha()
    assert doc["input"]["file"] == inp and inp == "routes/gtu/funnel/l0_aws_v3e/funnel_l0_select_KV-3_n200000.json"
    assert doc["input"]["l1_code_sha"] != L0.code_sha()
    assert pins.pop(inp) == hashlib.sha256((root / inp).read_bytes()).hexdigest()       # вход - холостой отбор копии, не ветки
    for p, h in pins.items():
        assert h == hashlib.sha256(open(os.path.join(repo0, p), "rb").read()).hexdigest(), p
        if subprocess.run(["git", "-C", repo0, "diff", "--quiet", "HEAD", "--", p]).returncode == 0:
            head = subprocess.run(["git", "-C", repo0, "show", f"HEAD:{p}"], capture_output=True, check=True, timeout=30).stdout
            assert h == hashlib.sha256(head).hexdigest(), p
    pins = doc["input"]["code_sha256"]
    line = MJ.pin_check_line(pins)
    assert len(doc["jobs"]) == 6 and doc["jobs"][-1]["name"] == "l1-starts2x"
    for j in doc["jobs"]:
        first, second = j["command"].split("\n")[:2]
        assert first == line and second.startswith("python routes/gtu/funnel/funnel_l1.py ") and " --skip-single-hybrids " in second
    # машина CalculiX: ветка main, первая строка - сверка кода strength_l1.py --run-cases (те же sha256, что у уровня 1)
    fpins = fj["input"]["code_sha256"]
    assert list(fpins) == list(MJ.V36_FEA_PIN) and fj["input"]["branch"] == "main" and "Код - ветка main." in fj["_comment"]
    assert set(fpins) == {"routes/gtu/funnel/strength_l1.py", "routes/gtu/funnel/make_model.py", "routes/gtu/platform/fea/disk.py",
                          "routes/gtu/platform/fea/materials.json"}
    assert fj["input"]["file"] == "routes/gtu/funnel/aws/l1_v36/funnel_l1_fea_cases.json"
    for p, h in fpins.items():
        assert h == hashlib.sha256(open(os.path.join(repo0, p), "rb").read()).hexdigest(), p
        assert pins.get(p, h) == h, p                                    # общие с уровнем 1 файлы - те же sha256
    assert set(fpins) - set(pins) == {"routes/gtu/platform/fea/disk.py"}  # прочие три сверяет и уровень 1; disk.py он не читает
    fline = MJ.pin_check_line(fpins, who=MJ.FEA_PIN_WHO)
    assert len(fj["jobs"]) == 1
    ffirst, fsecond = fj["jobs"][0]["command"].split("\n")
    assert ffirst == fline and fsecond.startswith("python3 routes/gtu/funnel/strength_l1.py --run-cases " + fj["input"]["file"] + " ")
    # временная копия с кодом HEAD: сверка проходит; изменённый файл кода уровня 1 или другой отбор - отказ до счёта
    for p in list(pins) + list(fpins):
        if p == inp:
            continue                                                    # вход - холостой отбор, уже в копии
        dst = root / p
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(os.path.join(repo0, p), dst)

    def probe(first):
        return subprocess.run(["bash", "-c", first + "\necho FIXTURE-счёт-начат"], cwd=root, capture_output=True, text=True)
    for first in (line, fline):
        ok = probe(first)
        assert ok.returncode == 0 and "FIXTURE-счёт-начат" in ok.stdout, ok.stdout + ok.stderr
    victim = root / "routes" / "gtu" / "funnel" / "strength_l1_3d.py"
    orig = victim.read_bytes()
    victim.write_text(victim.read_text(encoding="utf-8") + "\n# FIXTURE: чужой код\n", encoding="utf-8")
    bad = probe(line)
    assert bad.returncode == 1 and "отказ: код или данные уровня 1 или вход (отбор уровня 0 v3e)" in bad.stdout
    assert "make_jobs_l1.py --v36" in bad.stdout and "FIXTURE-счёт-начат" not in bad.stdout
    victim.write_bytes(orig)
    assert probe(line).returncode == 0
    # изменённые данные или gtu_explore.py - отказ уровня 1; машине CalculiX из них нужен только materials.json
    for rel in MJ.V36_DATA_PIN:
        v = root / rel
        keep = v.read_bytes()
        v.write_bytes(keep + b"\n")                                    # FIXTURE: другой файл
        bad = probe(line)
        assert bad.returncode == 1 and "отказ: код или данные уровня 1" in bad.stdout, rel
        assert (probe(fline).returncode == 1) == (rel in MJ.V36_FEA_PIN), rel
        v.write_bytes(keep)
    assert probe(line).returncode == 0 and probe(fline).returncode == 0
    # другой отбор того же кода уровня 0: load_select принимает (отпечатки выборки и кода те же), сверка sha256 - отказ
    sel = json.loads((root / inp).read_text(encoding="utf-8"))
    sel["selected"] = sel["selected"][:-1]
    (root / inp).write_text(json.dumps(sel, ensure_ascii=False), encoding="utf-8")
    assert L1.load_select(str(root / inp), strict=False)[1] == []
    bad = probe(line)
    assert bad.returncode == 1 and "отказ: код или данные уровня 1 или вход (отбор уровня 0 v3e)" in bad.stdout
    assert "FIXTURE-счёт-начат" not in bad.stdout
    assert probe(fline).returncode == 0                                 # вход машины CalculiX - после слияния, не сверяется
    # другой любой из четырёх файлов машины CalculiX - её отказ
    for rel in fpins:
        v = root / rel
        keep = v.read_bytes()
        v.write_bytes(keep + "\n# FIXTURE: чужой код\n".encode("utf-8"))
        bad = probe(fline)
        assert bad.returncode == 1, rel
        assert "отказ: код CalculiX уровня 1 (strength_l1.py, make_model.py, disk.py, materials.json)" in bad.stdout, rel
        assert "FIXTURE-счёт-начат" not in bad.stdout and "make_jobs_l1.py --v36" in bad.stdout
        v.write_bytes(keep)
    assert probe(fline).returncode == 0
    # --branch - в сборку
    got = {}

    def fake(plan_out, skip_single_hybrids=True, branch=None, out_dir=None):
        got.update(branch=branch, out_dir=out_dir)
        return dict(plan_check=dict(exit_code=0)), dict(plan_check=dict(exit_code=0))
    monkeypatch.setattr(MJ, "write_v36", fake)
    assert MJ.main(["--v36", "--branch", "FIXTURE-ветка"]) == 0 and got == dict(branch="FIXTURE-ветка", out_dir=None)


AUDIT = r"""
import json, os, runpy, sys
repo, out, script = os.path.realpath(sys.argv[1]), sys.argv[2], sys.argv[3]
seen = set()
def hook(ev, args):
    if ev == "open" and args and isinstance(args[0], (str, bytes, os.PathLike)):
        p = os.path.realpath(os.fsdecode(args[0]))
        if p.startswith(repo + os.sep) and os.sep + "__pycache__" + os.sep not in p:
            seen.add(os.path.relpath(p, repo).replace(os.sep, "/"))
sys.addaudithook(hook)
sys.argv = [script] + sys.argv[4:]
sys.path.insert(0, os.path.dirname(script))
try:
    runpy.run_path(script, run_name="__main__")
finally:
    json.dump(sorted(seen), open(out, "w"))
"""


def _audit(tmp_path, tag, script, *args):
    """FIXTURE-замер: файлы репозитория, которые открывает script (событие аудита open, в одном процессе; без __pycache__;
    кэш байткода - в пустом каталоге tmp_path: модуль, взятый из готового .pyc, иначе выпал бы из замера)"""
    import subprocess
    import make_jobs_l1 as MJ
    a = tmp_path / "audit.py"
    a.write_text(AUDIT, encoding="utf-8")
    out = tmp_path / f"opened_{tag}.json"
    env = {k: v for k, v in os.environ.items() if not k.startswith("AWS_")}
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONPYCACHEPREFIX"] = str(tmp_path / "pycache_FIXTURE")    # -B только не пишет .pyc; без префикса читались бы готовые
    r = subprocess.run([sys.executable, "-B", str(a), MJ.CODE_REPO, str(out), os.path.join(MJ.CODE_REPO, *script.split("/"))] +
                       [str(x) for x in args], cwd=tmp_path, env=env, capture_output=True, text=True, timeout=900)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    return set(json.loads(out.read_text()))


def test_v36_pins_cover_files_read_by_machines(tmp_path, monkeypatch):
    """сверка sha256 машин L1 v3.6 покрывает всё, что они читают из репозитория (замер аудитом open, FIXTURE-прогоны): funnel_l1.py на
    4 вариантах холостого отбора v3e (отбор v3d с code_sha текущего кода уровня 0, 1 старт, DE 1 поколение, COBYLA 5) открывает
    ровно файлы input.code_sha256 без входа (pins_v36: код уровней 1 и 0, калибровка 3D, V36_DATA_PIN; 19 - как в README, замер на
    12 вариантах дал те же); strength_l1.py --run-cases на 2 случаях CalculiX (диск компрессора ti64 и турбины in713c из
    закоммиченных случаев L1 v3.5) открывает ровно V36_FEA_PIN"""
    import shutil
    import make_jobs_l1 as MJ
    sp = _v36_dry_select(tmp_path / "repo")
    monkeypatch.setattr(MJ, "REPO", str(tmp_path / "repo"))
    pins = MJ.pins_v36()[0]
    assert pins.pop(MJ.PROFILES["v36"]["input"])                        # вход - холостой отбор копии; остальное - файлы машины
    pins = set(pins)
    (tmp_path / "out").mkdir()
    got = _audit(tmp_path, "l1", "routes/gtu/funnel/funnel_l1.py", "--input", sp, "--top", 4, "--shards", 1, "--shard", "all",
                 "--starts", 1, "--maxfev", 5, "--de-gens", 1, "--workers", 1, "--skip-single-hybrids", "--out", tmp_path / "out")
    assert len(list((tmp_path / "out").iterdir())) == 1                  # часть записана - счёт прошёл
    assert got == pins, (sorted(got - pins), sorted(pins - got))        # не читает ничего сверх сверки, лишнего в сверке нет
    readme = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()
    assert f"открыл из репозитория {len(pins)} файлов — ровно эти, без входа" in readme and len(pins) == 19
    if shutil.which("ccx") is None:
        pytest.skip("нет ccx - замер машины CalculiX пропущен")
    d = json.load(open(os.path.join(HERE, "aws", "l1_v35", "funnel_l1_fea_cases.json"), encoding="utf-8"))
    d["cases"] = ([c for c in d["cases"] if c["key"].endswith(":comp1")][:1] + [c for c in d["cases"] if c["key"].endswith(":turb")][:1])
    d["title"] = "FIXTURE: 2 случая CalculiX из закоммиченных случаев L1 v3.5"
    assert len(d["cases"]) == 2 and {c["case"]["material"] for c in d["cases"]} == {"ti64", "in713c"}
    cp = tmp_path / "fea_cases_FIXTURE.json"
    cp.write_text(json.dumps(d, ensure_ascii=False), encoding="utf-8")
    (tmp_path / "fea").mkdir()
    got = _audit(tmp_path, "fea", "routes/gtu/funnel/strength_l1.py", "--run-cases", cp, "--workers", 2, "--out", tmp_path / "fea")
    res = json.load(open(tmp_path / "fea" / "funnel_l1_fea_results.json", encoding="utf-8"))["results"]
    assert len(res) == 2 and all("result" in r for r in res), res
    assert got == set(MJ.V36_FEA_PIN), sorted(got ^ set(MJ.V36_FEA_PIN))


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
    L1.DISC_V36, L1.BLADE2_V36, L1.ENV_V36 = False, False, False
    ev = L1.evaluate_point(c, tgt)
    assert {b["code"] for b in ev["bad"]} == set(r["reject"].split("|"))
    assert ev["strength"]["turb"]["disc"]["T_rim_C"] == pytest.approx(ev["strength"]["turb"]["T_blade_C"] - 150.0)   # v3.5: 150 K
    assert ev["strength"]["turb"]["disc"]["material"] == "IN718"
    L1.DISC_V36, L1.BLADE2_V36, L1.BLADE2_HARD, FS.DISC_CAP_V36, L1.ENV_V36 = True, True, False, True, True
    ev = L1.evaluate_point(c, tgt)
    dk = ev["strength"]["turb"]["disc"]
    assert dk["material"] == "IN718_forged" and dk["T_rim_C"] == pytest.approx(ev["strength"]["turb"]["T_blade_C"] - FS.T41_DISC_DROP)
    codes = {b["code"] for b in ev["bad"]}
    # пересчёт 10.12.2026: металл лопатки 801,16 °C (от перепада «лопатка − обод» не зависит); обод при 150 K был 651,16 °C, при
    # 132 K (19.12.2026) - 669,16 °C > 650; disc_t (5,9997 у печатного) снят поковкой; габарит v3.6 (env_*) проходит
    assert ev["strength"]["turb"]["T_blade_C"] == pytest.approx(801.156, abs=0.01)
    assert dk["T_rim_C"] > L1.DISC_T_RIM_MAX and "disc_Trim_t" in codes and "disc_t" not in codes
    assert {r["code"] for r in ev["rules"] if r["code"].startswith("env_")} == {"env_W", "env_H", "env_L"}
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


@pytest.mark.parametrize("branch", ["v35", "per_stage", "v1"])
@pytest.mark.parametrize("v36", [True, False])
def test_disc_rim_drop_every_strength_branch(flags, monkeypatch, branch, v36):
    """обод диска = металл лопатки 1-й ступени − disc_drop() во всех ветвях прочности уровня 1: турбина (STRENGTH_V35 - действующая;
    CREEP_PER_STAGE и прежняя v1 - выключены флагами) и СТ (STRENGTH_V35 - действующая; прежняя по ступеням); при DISC_V36 - 132 K
    (funnel_space.T41_DISC_DROP), без него - 150 K (v3.5). Возврат любого вызова к «Tb - 150.0» рвёт проверку при DISC_V36"""
    r, c, tgt = _point(1746)
    L1.DISC_V36, L1.BLADE2_V36, FS.DISC_CAP_V36 = v36, v36, v36
    monkeypatch.setattr(L1, "STRENGTH_V35", branch == "v35")
    monkeypatch.setattr(L1, "CREEP_PER_STAGE", branch != "v1")
    drop = 132.0 if v36 else 150.0
    assert L1.disc_drop() == drop
    ev = L1.evaluate_point(c, tgt)
    for part in ("turb", "pt"):                                  # j = 1746 - двухвальный гибрид: осевая турбина ГГ и осевая СТ
        st = ev["strength"][part]
        assert st["disc"]["T_rim_C"] == pytest.approx(st["T_blade_C"] - drop, abs=1e-9), part
    assert ev["strength"]["turb"].get("v35", False) == (branch == "v35") == ev["strength"]["pt"].get("v35", False)
    assert ("stages" in ev["strength"]["turb"]) == (branch != "v1")             # ветвь турбины - та, что задана флагами


# =========================================================================== g. перепад «лопатка − обод» (решение (b))
PURGE_LOCAL = os.path.join(HERE, "disc_purge_hyb_results_local.json")


def test_disc_drop_single_source(flags):
    """132 K - худшая точка локального расчёта продувки (перепад вниз до целого K, в сторону горячего обода); один источник:
    уровень 1 v3.6 (disc_drop), уровень 2 (T_DISC_RIM_DROP), потолок уровня 0 (disc_cap_gap: drop_default); v3.5 - 150 K"""
    import math
    import disc_cap_gap as DCG
    import funnel_l2 as L2
    loc = json.load(open(PURGE_LOCAL, encoding="utf-8"))
    worst = min(r["drop_K"] for r in loc["results"])
    assert FS.T41_DISC_DROP == math.floor(worst) == 132.0
    assert worst == loc["summary"]["drop_K_range"][0]
    assert L2.T_DISC_RIM_DROP == FS.T41_DISC_DROP == DCG.drop_default()
    L1.DISC_V36 = True
    assert L1.disc_drop() == FS.T41_DISC_DROP
    L1.DISC_V36 = False
    assert L1.disc_drop() == L1.DISC_DROP_V35 == 150.0


def _dcg_merge(tmp_path, doc, *extra):
    """disc_cap_gap.py merge по сырым строкам из inputs итога (пути - от папки funnel)"""
    import disc_cap_gap as DCG
    inp = doc["inputs"]
    out = tmp_path / "gap.json"
    DCG.main(["merge", "--in", os.path.join(HERE, inp["scan"]), "--refine", os.path.join(HERE, inp["refine"]),
              "--search", ",".join(os.path.join(HERE, x) for x in inp["search"]), "--out", str(out)] + list(extra))
    return json.load(open(out, encoding="utf-8"))


def test_disc_cap_gap_merge_reproduces(tmp_path, flags):              # disc_cap_gap._models выключает DISC_CAP_V36
    """итог потолка при 132 K повторяется из сырых строк (кроме даты); тем же кодом с --drop 150 - замер 10.12.2026 (кроме drop_K)"""
    new = json.load(open(GAP, encoding="utf-8"))
    got = _dcg_merge(tmp_path, new)
    assert {k for k in set(new) | set(got) if new.get(k) != got.get(k)} <= {"date"}
    old = json.load(open(GAP150, encoding="utf-8"))
    got = _dcg_merge(tmp_path, old, "--drop", "150", "--date", "2026-12-10")
    assert {k for k in set(old) | set(got) if old.get(k) != got.get(k)} == {"drop_K"} and got["drop_K"] == 150.0
    # тот же замер при меньшем перепаде - потолок ниже ровно на разницу перепадов с точностью до округления и запаса
    assert new["cap_C"]["1"] < old["cap_C"]["1"]
    assert new["T_star_max"] < old["T_star_max"]
    # при 132 K поиск всех концепций повторён при одной T41 не ниже неподвижной точки (T* - малой экстраполяцией вниз, не от 970 °C)
    t_s = new["search"]["t41"]
    assert len(t_s) == 1 and 0.0 <= t_s[0] - new["T_star_max"] < new["grid_margin_K"] and new["search"]["n"] == old["search"]["n"]
    assert new["convergence"]["dG_max"] < new["grid_margin_K"] and all(c["n_points"] > 1 for c in new["convergence"]["concepts"])


# =========================================================================== h. габарит с обвязкой в отсеке пакета
def test_env_limits_kv3_taurus60_gs():
    """KV-3 - Taurus 60 GS (пакет 9,8 × 2,6 × 3,2 м): отсек 2,6 × 3,2 × 3,27 м - ширина и высота пакета (не квадрат min(W, H): тот -
    сечение под круглый корпус уровня 0), длина - треть длины пакета (BAY_L_FRAC уровня 0)"""
    import funnel_l0 as L0
    tgt = FS.target("KV-3")
    fl = json.load(open(os.path.join(GTU, "fleet", "gtu_fleet_taurus60.json"), encoding="utf-8"))
    gs = next(r for r in fl["records"] if r["variant"] == "GS")
    assert (tgt["model"], tgt["pkg_W"], tgt["pkg_H"], tgt["pkg_L"]) == ("Taurus 60", gs["pkg_W_m"], gs["pkg_H_m"], gs["pkg_L_m"])
    W, H, L = L1.env_limits(tgt)
    assert (W, H) == (gs["pkg_W_m"], gs["pkg_H_m"]) == (2.6, 3.2) and L == pytest.approx(9.8 / 3) and round(L, 2) == 3.27
    W2, H2, _ = L1.env_limits(dict(tgt, pkg_W=3.4, pkg_H=2.9))          # FIXTURE: пакет шире, чем высок - тоже каждая своя
    assert (W2, H2) == (3.4, 2.9)
    assert L1.ENV_BAY_L_FRAC == L0.BAY_L_FRAC


def test_env_rules_boundary():
    """на пределе - проходит (<=), сверх предела - отказ своего правила; FIXTURE-габариты"""
    tgt = FS.target("KV-3")
    W, H, L = L1.env_limits(tgt)
    ok = {r["code"]: r["ok"] for r in L1.env_rules(dict(W=W, H=H, L=L), tgt)}
    assert ok == {"env_W": True, "env_H": True, "env_L": True}
    for k, code in (("W", "env_W"), ("H", "env_H"), ("L", "env_L")):
        env = dict(W=W, H=H, L=L)
        env[k] += 1e-6                                                  # FIXTURE: на микрометр больше отсека
        bad = [r["code"] for r in L1.env_rules(env, tgt) if not r["ok"]]
        assert bad == [code]


def test_remerge_envelope_counts_from_csv():
    """справочный счёт правила габарита v3.6 в итоге повторного слияния L1 v3.5 (counts.envelope_v36) - второй способ: размеры
    пакета KV-3 из паспорта (fleet), прежний отбор 50 - по div_rank CSV, новый - строки selected_after; высота - высота пакета"""
    doc = json.load(open(REMERGE, encoding="utf-8"))
    fl = json.load(open(os.path.join(GTU, "fleet", "gtu_fleet_taurus60.json"), encoding="utf-8"))
    gs = next(r for r in fl["records"] if r["variant"] == "GS")
    W, H, L = gs["pkg_W_m"], gs["pkg_H_m"], gs["pkg_L_m"] / 3
    ev = doc["counts"]["envelope_v36"]
    assert ev["limits_m"] == [W, H, round(L, 4)]
    rows = [r for r in csv.DictReader(open(CSV35, encoding="utf-8")) if r["div_rank"] not in ("", "None")]
    prior = [{k: float(r[k]) for k in ("W_env", "H_env", "L_env")} for r in rows if 1 <= int(float(r["div_rank"])) <= 50]
    assert len(prior) == 50

    def count(rs):
        return dict(W_over=sum(r["W_env"] > W for r in rs), H_over=sum(r["H_env"] > H for r in rs), L_over=sum(r["L_env"] > L for r in rs),
                    all_fit=sum(r["W_env"] <= W and r["H_env"] <= H and r["L_env"] <= L for r in rs))
    assert ev["before"] == count(prior) == dict(W_over=19, H_over=0, L_over=12, all_fit=23)
    assert ev["after"] == count(doc["selected_after"]) == dict(W_over=17, H_over=0, L_over=7, all_fit=27)


def test_env_rules_wired_and_flag(flags, monkeypatch):
    """правила габарита входят в evaluate_point только при ENV_V36 и считаются жёсткими (отказ точки)"""
    r, c, tgt = _point(1746)
    L1.ENV_V36 = False
    assert not [x for x in L1.evaluate_point(c, tgt)["rules"] if x["code"].startswith("env_")]
    L1.ENV_V36 = True
    monkeypatch.setattr(L1, "env_limits", lambda t: (1.0, 1.0, 1.0))      # FIXTURE: отсек 1 × 1 × 1 м
    ev = L1.evaluate_point(c, tgt)
    assert {"env_W", "env_H", "env_L"} <= {b["code"] for b in ev["bad"]} and ev["viol"] > 0


# =========================================================================== i. ресурс диска по CalculiX и повторное слияние
REMERGE = os.path.join(HERE, "l1_v35_fea_life_remerge.json")
TOP35 = os.path.join(HERE, "aws", "l1_v35", "funnel_l1_top50_KV-3_m3644.json")
FEA35 = os.path.join(HERE, "aws", "l1_v35_fea", "funnel_l1_fea_results.json")


def _fea_file(tmp_path, items):
    p = tmp_path / "fea.json"
    p.write_text(json.dumps(dict(results=[dict(key=k, result=v) for k, v in items])), encoding="utf-8")
    return str(p)


def test_fea_life_rule(tmp_path):
    """местный ресурс ниже 25 000 ч (strength_l1.RUPTURE_H) - отказ fea_life; ровно 25 000 - проходит; None (Ti) - не проверяется;
    life_min=None - как до 19.12.2026; запас при 120 % и ресурс - обе причины. FIXTURE-итог CalculiX"""
    assert MG.FEA_LIFE_MIN_H == ST.RUPTURE_H == 25000.0
    p = _fea_file(tmp_path, [("j1:turb", dict(burst_margin_120=1.3, life_local_h=24999.0)),       # FIXTURE
                             ("j2:turb", dict(burst_margin_120=1.3, life_local_h=25000.0)),       # FIXTURE
                             ("j3:comp1", dict(burst_margin_120=1.5, life_local_h=None)),         # FIXTURE
                             ("j4:turb", dict(burst_margin_120=0.9, life_local_h=100.0))])        # FIXTURE
    recs = [dict(j=j, feasible=True, reject="", reject_detail="") for j in (1, 2, 3, 4)]
    _, n = MG.apply_fea_results(recs, p)
    assert n == 2 and [r["feasible"] for r in recs] == [False, True, True, False]
    assert recs[0]["reject"] == "fea_life" and "24999 ч" in recs[0]["reject_detail"]
    assert recs[3]["reject"] == "fea_burst|fea_life"
    recs = [dict(j=j, feasible=True, reject="", reject_detail="") for j in (1, 2, 3, 4)]
    _, n = MG.apply_fea_results(recs, p, life_min=None)
    assert n == 1 and recs[3]["reject"] == "fea_burst"


def test_remerge_l1_v35_fea_life(tmp_path):
    """повторное слияние L1 v3.5 из CSV повторяет закоммиченный итог (кроме даты); выбывшие из отбора 50 - ровно варианты с CalculiX
    колеса турбины ниже 25 000 ч по прежнему top50 (второй способ: по полям calculix файла отбора); вошло столько же"""
    MG.remerge_csv(CSV35, FEA35, str(tmp_path / "r.json"))
    doc = json.load(open(REMERGE, encoding="utf-8"))
    got = json.load(open(tmp_path / "r.json", encoding="utf-8"))
    for d in (doc, got):                                    # отпечаток merge_l1.py - справочно (меняется с любой правкой модуля)
        d["inputs"]["code"].pop("sha256")
    assert {k for k in set(doc) | set(got) if doc.get(k) != got.get(k)} <= {"date"}
    top = json.load(open(TOP35, encoding="utf-8"))["selected"]
    low = {e["j"]: e["calculix"]["turb"]["life_local_h"] for e in top
           if (e.get("calculix") or {}).get("turb", {}).get("life_local_h") is not None
           and e["calculix"]["turb"]["life_local_h"] < MG.FEA_LIFE_MIN_H}
    assert len(low) == 10 and {x["j"] for x in doc["dropped"]} == set(low)
    assert {x["j"]: x["fea_life_h"]["turb"] for x in doc["dropped"]} == {j: round(v, 1) for j, v in low.items()}
    c = doc["counts"]
    assert len(doc["added"]) == len(doc["dropped"]) == c["prior_top50_rejected"] == 10 and c["overlap"] == 40
    assert c["rejected_now"] == c["rejected_life"] and c["rejected_burst"] == 0
    fea = json.load(open(FEA35, encoding="utf-8"))["results"]
    n_low = sum(1 for it in fea if (it["result"].get("life_local_h") or 1e99) < MG.FEA_LIFE_MIN_H)
    assert c["rejected_life"] == n_low                                      # все отсеянные - по своему ресурсу
    assert all(x["fea_life_h"] is None or all(v >= MG.FEA_LIFE_MIN_H for v in x["fea_life_h"].values())
               for x in doc["selected_after"])


def test_radial_wheel_life_signal_counts():
    """README «Сигнал о радиальных колёсах турбины»: из 65 радиальных колёс («Р»), допустимых в CSV L1 v3.5 и посчитанных в CalculiX,
    быстрая модель даёт всем не меньше 25 000 ч, CalculiX - только 9; после повторного слияния у 48 из 50 отобранных (все осевые)
    диска турбины в CalculiX нет; бюджет CalculiX уровня 1 - FEA_AWS_TOP = 300"""
    rows = {int(r["j"]): r for r in csv.DictReader(open(CSV35, encoding="utf-8"))}
    fea = json.load(open(FEA35, encoding="utf-8"))["results"]
    turb = {int(it["key"].split(":")[0][1:]): it["result"] for it in fea if it["key"].endswith(":turb")}
    feas = [j for j, r in rows.items() if r["feasible"] == "1"]
    assert len(feas) == 207 and sum(rows[j]["turb"] == "Р" for j in feas) == len(turb) == 65
    assert {rows[j]["turb"] for j in turb} == {"Р"} and all(rows[j]["feasible"] == "1" for j in turb)
    assert all(float(rows[j]["life_min_h"]) >= MG.FEA_LIFE_MIN_H for j in turb)                     # быстрая модель - все
    assert sum(t["life_local_h"] >= MG.FEA_LIFE_MIN_H for t in turb.values()) == 9                 # CalculiX - девять
    sel = json.load(open(REMERGE, encoding="utf-8"))["selected_after"]
    unchecked = [x["j"] for x in sel if x["j"] not in turb]
    assert len(sel) == 50 and len(unchecked) == 48 and {rows[j]["turb"] for j in unchecked} == {"О"}
    assert sorted(x["j"] for x in sel if x["j"] in turb) == [478, 884]
    assert MG.FEA_AWS_TOP == 300
    readme = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()
    assert "Таких 65 из 207 допустимых" in readme and "CalculiX\n  (`life_local_h`) — только 9" in readme
    assert "у 48 из 50 отобранных" in readme and "`merge_l1.FEA_AWS_TOP` = 300" in readme
    # остальные допустимые - осевые; проверенные радиальные отбора - номера и ресурс CalculiX из файлов, а не из текста
    axial = [j for j in feas if rows[j]["turb"] == "О"]
    assert len(axial) + len(turb) == len(feas)
    m = re.search(r"\(остальные (\d+) — осевые «О»\)", readme)
    assert m and int(m.group(1)) == len(axial) == 142
    checked = {x["j"] for x in sel if x["j"] in turb}
    m = re.search(r"Проверены (\d+) радиальных — (\d+) и (\d+)\.", readme)
    assert m and int(m.group(1)) == len(checked) and {int(m.group(2)), int(m.group(3))} == checked
    for j in checked:
        m = re.search(rf"\b{j} \((\d+ \d{{3}}) ч\)", readme)
        assert m and int(m.group(1).replace(" ", "")) == round(turb[j]["life_local_h"]), j


def _num(x):
    """число текста README («3,056», «0,14») -> float"""
    return float(x.replace(",", "."))


def test_envelope_readme_and_comment_numbers():
    """числа габарита v3.6 в README (таблица, наибольшая высота, запас, порог) и в комментарии ENV_V36 funnel_l1.py - пересчёт из
    CSV L1 v3.5 (прежний отбор 50 по div_rank), selected_after итога повторного слияния и паспорта Taurus 60 (fleet): при высоте
    пакета 3,2 м и при прежнем квадрате 2,6 м"""
    doc = json.load(open(REMERGE, encoding="utf-8"))
    fl = json.load(open(os.path.join(GTU, "fleet", "gtu_fleet_taurus60.json"), encoding="utf-8"))
    gs = next(r for r in fl["records"] if r["variant"] == "GS")
    md = next(r for r in fl["records"] if r["variant"] == "MD")
    W, H, L = gs["pkg_W_m"], gs["pkg_H_m"], gs["pkg_L_m"] / 3
    rows = [r for r in csv.DictReader(open(CSV35, encoding="utf-8")) if r["div_rank"] not in ("", "None")]
    prior = [dict(j=int(r["j"]), **{k: float(r[k]) for k in ("W_env", "H_env", "L_env")}) for r in rows
             if 1 <= int(float(r["div_rank"])) <= 50]
    after = [dict(j=x["j"], W_env=x["W_env"], H_env=x["H_env"], L_env=x["L_env"]) for x in doc["selected_after"]]
    assert len(prior) == len(after) == 50

    def cnt(rs, h):
        return (sum(r["W_env"] > W for r in rs), sum(r["H_env"] > h for r in rs), sum(r["L_env"] > L for r in rs),
                sum(r["W_env"] <= W and r["H_env"] <= h and r["L_env"] <= L for r in rs))
    readme = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()
    for label, rs in (("прежний отбор 50", prior), ("после повторного слияния", after)):
        w, h, ln, ok = cnt(rs, H)
        _, h26, _, ok26 = cnt(rs, W)
        line = f"| {label} | {w} | {h} (при 2,6 м — {h26}) | {ln} | {ok} (при 2,6 м — {ok26}) |"
        assert line in readme, line
    # наибольшая высота - одна точка в обоих отборах
    top_p, top_a = max(prior, key=lambda r: r["H_env"]), max(after, key=lambda r: r["H_env"])
    assert top_p == top_a
    hmax, jmax = top_p["H_env"], top_p["j"]
    m = re.search(r"Наибольшая высота в обоих отборах — (\d,\d{3}) м \(j = (\d+)\): запас до (\d,\d) м — (\d,\d{2}) м", readme)
    assert m and _num(m.group(1)) == round(hmax, 3) and int(m.group(2)) == jmax == 459
    assert _num(m.group(3)) == H and _num(m.group(4)) == round(H - hmax, 2)
    enc = float(re.search(r"Height, Enclosed (\d\.\d\d) m", md["extra"]["pkg_basis"]).group(1))
    m = re.search(r"механического\s+привода \((\d,\d{2}) м\)\. Если отсек внутри окажется ниже (\d,\d+) м", readme)
    assert m and _num(m.group(1)) == round(enc - md["pkg_H_m"], 2) and _num(m.group(2)) == hmax == round(hmax, 3)   # порог - сама
    # наибольшая высота (H_env записана с 3 знаками): отсек ниже неё отсеивает j = 459, не ниже - нет; округление вверх (3,06) - нет
    assert H - hmax < enc - md["pkg_H_m"]                                # «запас меньше разницы высот»
    # комментарий ENV_V36 в funnel_l1.py - те же числа прежнего отбора 50
    src = open(os.path.join(HERE, "funnel_l1.py"), encoding="utf-8").read()
    a = src.index("ENV_V36 = True")
    text = " ".join(x.strip().lstrip("#").strip() for x in src[a:src.index("ENV_BAY_L_FRAC =", a)].splitlines())
    w, h, ln, ok = cnt(prior, H)
    _, h26, _, ok26 = cnt(prior, W)
    want = (f"ширина больше 2,6 м у {w}, высота больше 3,2 м - ни у одной (наибольшая {hmax:.3f} м; при 2,6 м было {h26}), "
            f"длина больше 3,27 м - у {ln} (все три проходят {ok}, при 2,6 м - {ok26};").replace("3.", "3,", 1)
    assert h == 0 and want in text, want


def test_remerge_refuses_if_prior_not_reproduced(tmp_path):
    """способ годен, только если отбор по CSV без изменений повторяет прежний: подмена div_rank - отказ"""
    rows = list(csv.DictReader(open(CSV35, encoding="utf-8")))
    a = next(r for r in rows if r["div_rank"] == "1")
    b = next(r for r in rows if r["div_rank"] == "2")
    a["div_rank"], b["div_rank"] = "2", "1"                              # FIXTURE: переставлены первые два места
    p = tmp_path / "c.csv"
    with open(p, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with pytest.raises(MG.MergeError):
        MG.remerge_csv(str(p), FEA35, str(tmp_path / "r.json"))


# =========================================================================== i2. CalculiX L1 v3.6 (AWS d0ff) и повторное слияние
REMERGE36 = os.path.join(HERE, "l1_v36_fea_life_remerge.json")
CSV36 = os.path.join(HERE, "aws", "l1_v36", "funnel_l1_KV-3_m3805.csv")
FEA36 = os.path.join(HERE, "aws", "l1_v36", "fea_20261219T211455Z-d0ff", "funnel_l1_fea_results.json")
CASES36 = os.path.join(HERE, "aws", "l1_v36", "funnel_l1_fea_cases.json")


def test_remerge_l1_v36_fea_life(tmp_path):
    """повторное слияние L1 v3.6 с итогом CalculiX d0ff повторяет закоммиченный итог (кроме даты и отпечатка кода)"""
    MG.remerge_csv(CSV36, FEA36, str(tmp_path / "r.json"), ver="L1 v3.6")
    doc = json.load(open(REMERGE36, encoding="utf-8"))
    got = json.load(open(tmp_path / "r.json", encoding="utf-8"))
    for d in (doc, got):
        d["inputs"]["code"].pop("sha256")
    assert {k for k in set(doc) | set(got) if doc.get(k) != got.get(k)} <= {"date"}
    assert doc["title"].startswith("Уровень 1 L1 v3.6:") and "L1 v3.5" not in doc["title"] + doc["method"]
    assert doc["counts"]["envelope_v36"]["note"] == MG.REMERGE_VERS["L1 v3.6"]


def test_remerge_l1_v36_second_read():
    """второе чтение без merge_l1: из CSV (feasible, turb, div_rank) и итога CalculiX (life_local_h по ключу j:часть) - отсеяны ровно
    допустимые варианты, у которых хоть одна часть ниже 25 000 ч; это все 22 допустимых с радиальным колесом турбины («Р»); выбывшие
    из отбора 50 - прежние места с такими j; лидеры по КПД (idx 47994) и по оценке (idx 148280) остаются; все 50 - в габарите v3.6"""
    rows = list(csv.DictReader(open(CSV36, encoding="utf-8")))
    feas = {int(r["j"]): r for r in rows if r["feasible"] == "1"}
    fea = json.load(open(FEA36, encoding="utf-8"))
    assert fea["n"] == len(fea["results"]) == len(json.load(open(CASES36, encoding="utf-8"))["cases"]) == 376
    assert all(it["result"]["equilibrium_ok"] for it in fea["results"])
    low = {int(it["key"].split(":")[0][1:]) for it in fea["results"]
           if it["result"].get("life_local_h") is not None and it["result"]["life_local_h"] < 25000.0}
    burst = {int(it["key"].split(":")[0][1:]) for it in fea["results"] if it["result"]["burst_margin_120"] < MG.FEA_BURST_MIN}
    checked = {int(it["key"].split(":")[0][1:]) for it in fea["results"]}
    radial = {j for j, r in feas.items() if r["turb"] == "Р"}
    assert len(feas) == 205 and checked == set(feas) and not burst
    assert low == radial and len(low) == 22                          # все радиальные колёса турбины - ниже 25 000 ч
    assert {it["key"].split(":")[1] for it in fea["results"] if int(it["key"].split(":")[0][1:]) in low
            and (it["result"].get("life_local_h") or 1e99) < 25000.0} == {"turb"}
    doc = json.load(open(REMERGE36, encoding="utf-8"))
    c = doc["counts"]
    assert (c["feasible_before"], c["feasible_after"], c["rejected_now"], c["rejected_life"]) == (205, 183, 22, 22)
    assert {x["j"] for x in doc["rejected"]} == low
    prior = {int(r["j"]) for r in rows if r["div_rank"]}
    assert len(prior) == 50 and {x["j"] for x in doc["dropped"]} == prior & low and len(prior & low) == 5
    assert c["overlap"] == 45 and len(doc["added"]) == 5 and c["selected_after"] == 50
    sel = {x["idx"] for x in doc["selected_after"]}
    after = [r for j, r in feas.items() if j not in low]
    assert max(after, key=lambda r: float(r["eta_el"]))["idx"] == "47994" and 47994 in sel
    assert max(after, key=lambda r: float(r["score"]))["idx"] == "148280" and 148280 in sel
    W, H, L = L1.env_limits(FS.target("KV-3"))
    assert all(float(feas[x["j"]]["W_env"]) <= W and float(feas[x["j"]]["H_env"]) <= H and float(feas[x["j"]]["L_env"]) <= L
               for x in doc["selected_after"]) and c["envelope_v36"]["after"]["all_fit"] == 50


def test_readme_calculix_v36_numbers():
    """README «CalculiX L1 v3.6 и повторное слияние»: числа - из l1_v36_fea_life_remerge.json и итога CalculiX (флаги)"""
    text = open(os.path.join(HERE, "README.md"), encoding="utf-8").read()
    i = text.index("### CalculiX L1 v3.6 и повторное слияние")
    sec = text[i:text.index("\n### ", i + 5)]
    doc = json.load(open(REMERGE36, encoding="utf-8"))
    c = doc["counts"]
    fea = json.load(open(FEA36, encoding="utf-8"))["results"]

    def th(x):
        return f"{x:,.0f}".replace(",", " ")
    lv = sorted(min(x["fea_life_h"].values()) for x in doc["rejected"])
    flags = [(it["key"].split(":")[1], f) for it in fea for f in (it["result"].get("flags") or [])]
    hot_t = sum(1 for p_, f in flags if p_ == "turb" and f.startswith("σ0,2:"))
    sb_c1 = sum(1 for p_, f in flags if p_ == "comp1" and f.startswith("σв:"))
    want = [f"{len(fea)} случаев", f"все\n{c['feasible_before']} допустимых",
            f"отсеяно {c['rejected_life']}, по запасу при 120 % — {c['rejected_burst']}; допустимых {c['feasible_after']} вместо {c['feasible_before']}",
            f"ресурс диска {th(lv[0])}–{th(lv[-1])} ч", f"выбыло {c['prior_top50_rejected']}, совпадение {c['overlap']}",
            f"хуже {c['positions_worse']}, лучше {c['positions_better']}", f"Ниш {c['niches_before']} → {c['niches_after']}",
            f"у всех {hot_t} дисков турбины", f"у {sb_c1} первых колёс компрессора"]
    want += [f"| {x['j']} | {x['idx']} | {x['arch']} | {x['prior_div_rank']} | {th(x['fea_life_h']['turb'])} |" for x in doc["dropped"]]
    want += [f"{x['j']} ({x['arch']})" for x in doc["added"]]
    assert hot_t == c["rejected_life"] == 22 and sb_c1 == 149
    miss = [w for w in want if w not in sec]
    assert not miss, miss


def test_remerge_unknown_version_refused(tmp_path):
    """метка версии - только из REMERGE_VERS: иначе отказ до записи итога"""
    with pytest.raises(MG.MergeError):
        MG.remerge_csv(CSV36, FEA36, str(tmp_path / "r.json"), ver="L1 v3.7")    # FIXTURE: версии нет
    assert not (tmp_path / "r.json").exists()


# =========================================================================== j. уровень 0 v3e (вход L1 v3.6)
def test_l0_v3e_profile_like_v3d():
    """v3e - выборка, части, машины и отбор v3d (KV-3 200 000, 30 частей), своя папка итогов l0_aws_v3e и свой файл задач; первая
    строка команды каждой машины - сверка sha256 кода уровня 0"""
    import make_jobs_l0 as J0
    Pd, Pe = J0.PROFILES["v3d"], J0.PROFILES["v3e"]
    for k in ("runs", "shards", "machines", "merge", "v3"):
        assert Pe[k] == Pd[k], k
    assert Pe["out_dir"] == "l0_aws_v3e" != Pd["out_dir"] and Pe["file"] != Pd["file"] and Pe["shards"] >= 10
    P, S, M, jobs, merge = J0.build("v3e")
    assert len(merge) == 1 and "--out-dir routes/gtu/funnel/l0_aws_v3e " in merge[0] and "--kv KV-3 --n 200000 --shards 30" in merge[0]
    assert len(jobs) == M <= 6 and all(j["name"].startswith("l0-v3e-m") for j in jobs)
    for j in jobs:
        first = j["command"].split("\n")[0]
        assert "sha256sum --check" in first and first.count("routes/gtu/funnel/") == len(J0.V3E_PIN)
    shard_sets = [j["command"].split("--shard ")[1].split(" ")[0].split(",") for j in jobs]
    assert sorted(int(x) for s in shard_sets for x in s) == list(range(S))          # каждая часть - ровно на одной машине


def test_l0_v3e_pin_check_line_runs():
    """строка сверки: на коде HEAD - код 0, при чужом sha256 - отказ (код 1) с текстом"""
    import subprocess
    import make_jobs_l0 as J0
    pins, _ = J0.pins_v3e()
    ok = subprocess.run(["bash", "-c", J0.pin_check_line(pins)], cwd=J0.REPO, capture_output=True, text=True)
    assert ok.returncode == 0, ok.stdout + ok.stderr
    bad = dict(pins)
    k = sorted(bad)[0]
    bad[k] = "0" * 64                                                        # FIXTURE: чужой код
    r = subprocess.run(["bash", "-c", J0.pin_check_line(bad)], cwd=J0.REPO, capture_output=True, text=True)
    assert r.returncode == 1 and "отказ: код уровня 0" in r.stdout


def test_l0_v3e_jobs_file_pins_match_head(flags):
    """собранный jobs_l0_v3e_kv3.json - на коде HEAD: sha256 файлов кода уровня 0 и funnel_l0.code_sha совпадают с текущими, команды и
    слияние - как сборка сейчас, правила потолка - текущие funnel_space, plan без AWS - код 0"""
    import funnel_l0 as L0
    import make_jobs_l0 as J0
    p = os.path.join(HERE, J0.PROFILES["v3e"]["file"])
    d = json.load(open(p, encoding="utf-8"))
    pins, sha = J0.pins_v3e()
    assert d["input"]["code_sha256"] == pins and d["input"]["l0_code_sha"] == sha == L0.code_sha()
    assert set(pins) == {f"routes/gtu/funnel/{f}" for f in J0.V3E_PIN}
    P, S, M, jobs, merge = J0.build("v3e")
    assert [j["command"] for j in d["jobs"]] == [j["command"] for j in jobs] and d["merge"]["commands"] == merge
    r = d["input"]["rules"]
    assert r["DISC_CAP_V36"] is True and r["T41_DISC_DROP"] == FS.T41_DISC_DROP
    assert r["T41_DISC_GAP"] == {str(k): v for k, v in FS.T41_DISC_GAP.items()} and r["T41_DISC_RIM_C"] == FS.T41_DISC_RIM_C
    assert d["plan_check"]["exit_code"] == 0 and "--branch " + d["input"]["branch"] in d["plan_check"]["command"]
    assert d["estimate"]["shards"] == S >= 10 and d["estimate"]["cap_300_usd_ok"] and "make_jobs_l1.py --v36" in d["merge"]["after"]
    assert "НЕ ЗАПУСКАЛОСЬ" in d["_comment"]
