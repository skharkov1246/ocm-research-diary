"""Тесты сверки v3 Sandia D (sandiaD_check3.py), ворот L1 по плану v3 (l1_gate.py) и пакетов v3 (make_jobs_l123.py).
Все кейсы и тренды придуманы (FIXTURE): отклонения - линейные функции C1 с известным C1*, L_st - линейная по C1.
Главное: sandiaD_check.py не изменён (сумма вердикта v2), вердикт v2 прогона 21fe воспроизводится (ворота - код 61).
"""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE / "cfd")]
import sandiaD_check as S  # noqa: E402
import sandiaD_check3 as C3  # noqa: E402

V2_VERDICT = HERE / "calib_aws" / "20261204T110130Z-21fe" / "sandiaD_check_results.json"
THR = {"axis_T: положение максимума T на оси, x/d": 0.1, "axis_T: максимум T на оси, K": 100.0,
       "radial_TF: z/D 15: T — СКО отклонения": 156.0, "radial_TF: z/D 15: F — СКО отклонения": 0.09199,
       "radial_TF: z/D 30: T — СКО отклонения": 166.1, "radial_TF: z/D 30: F — СКО отклонения": 0.06817,
       "radial_TF: z/D 45: T — СКО отклонения": 192.2, "radial_TF: z/D 45: F — СКО отклонения": 0.03806,
       "CO_max: CO max, ось": 1.5, "NO: NO max, z/D 30": 2.0, "NO: NO max, z/D 45": 2.0}
TF = [k for k in THR if k.startswith("radial_TF")]
L_EXP = 47.574


# ----------------------------------------------------------------------------------------------- закрепление v2
def test_v2_checker_bytes_pinned():
    """sandiaD_check.py не правится: вердикт v2 (21fe) и ворота L1 держатся за сумму d6e041bd…"""
    assert S.code_hash() == C3.CHECKER_V2_SHA256
    assert hashlib.sha256(Path(S.__file__).read_bytes()).hexdigest() == C3.CHECKER_V2_SHA256


def test_v3_globals_restored():
    before = {k: getattr(S, k) for k in C3._V2}
    with C3.v3_globals():
        assert S.CASE_PREFIX == "SandiaD3_" and S.FACTORS == C3.FACTORS3 and S.health is C3.health3
        assert S.CASE_NAME_RE.match("SandiaD3_kE_C1_1.52_m3g_tdac_EDC05")
        assert not S.CASE_NAME_RE.match("SandiaD3_RKE_C1_na_m3g_tdac_EDC05")      # float(C1) в analyse_case
    assert {k: getattr(S, k) for k in C3._V2} == before
    with pytest.raises(RuntimeError):
        with C3.v3_globals():
            raise RuntimeError("FIXTURE")
    assert {k: getattr(S, k) for k in C3._V2} == before


def test_l1_gate_v2_replay_61():
    """вердикт v2 прогона 21fe в копии - ворота L1 те же: код 61 (план v3 не мешает)"""
    if not V2_VERDICT.exists():
        pytest.skip("нет вердикта 21fe")
    import l1_gate as G
    r = G.evaluate()
    assert r["code"] == G.NOT_ALLOWED and r["plan"] == "v2" and "20261204T110130Z-21fe" in r["reason"]
    r = G.evaluate([str(V2_VERDICT)])
    assert r["code"] == G.NOT_ALLOWED and not r["verdicts"][0]["problems"]


# ----------------------------------------------------------------------------------------------- имена и вариант
def test_parse_names():
    assert C3.parse_name("SandiaD3_kE_C1_1.52_m3g_tdac_EDC05") == dict(
        turb="kEpsilon", C1=1.52, mesh="m3g", chem="tdac", comb="EDC", edc="v2005", coflow="tnf", pilot="tud", tag=None)
    r = C3.parse_name("SandiaD3_RKE_C1_na_m4g_tight_EDC81")
    assert r["turb"] == "realizableKE" and r["C1"] is None and r["edc"] == "v1981" and r["mesh"] == "m4g"
    assert C3.parse_name("SandiaD3_kE_C1_1.52_m3g_tdac_EDC05_cfv2")["coflow"] == "v2"
    assert C3.parse_name("SandiaD3_kE_C1_1.52_m3g_tdac_EDC05_pbulk")["pilot"] == "bulk"
    for bad in ("SandiaD_C1_1.52_m2_tdac_EDC", "SandiaD3_kO_C1_1.52_m3g_tdac_EDC05",                 # FIXTURE
                "SandiaD3_kE_C1_1.52_m2_tdac_EDC05", "SandiaD3_kE_C1_1.52_m3g_tdac_PaSR"):
        assert C3.parse_name(bad) is None


def test_variant_check3_mismatches_FIXTURE():
    v = dict(source="_variant.json", turb="kEpsilonPope", C1=1.52, edc="v2005", mesh="m3g", chem="tdac",
             mesh_cells=dict(cells_expected=25600), coflow="tnf", pilot="tud", max_dt=3e-4,
             inlet=dict(source=dict(sha256=C3.INL.EXIT_SHA256)))                                    # FIXTURE
    s0 = dict(U=dict(inletCH4=dict(type="fixedProfile"), inletPilot=dict(type="fixedProfile")),
              k=dict(inletAir=dict(intensity=0.01)), epsilon=dict(inletAir=dict(mixingLength=0.005)),
              NO=dict(inletPilot=dict(value=4.8e-6)), radiation_hiTcoeffs=dict(O2=[0.0] * 6, N2=[0.0] * 6),
              G={p: dict(type="MarshakRadiationFixedTemperature", Trad=291.0) for p in C3.INL.TRAD_PATCHES},
              walls=dict(nut={}))
    eff = dict(RASModel="kEpsilon", RASModel_log="kEpsilon", C1=1.52, C1_log=1.52, comb="EDC", comb_log="EDC",
               EDC_version="v2005", pope=dict(present=True, type_scalarCodedSource=True, Ceps3=0.79),
               pope_lines_in_log=10, maxDeltaT=3e-4, setup_0orig=s0)
    chem = dict(file=True, tabulation=dict(tolerance=0.003), reduction=dict(initialSet=["CO", "CH4", "HO2"]))
    assert C3.variant_check3(v, eff, chem, 25600)["ok"] is True
    bad = [dict(eff, RASModel_log="LaunderSharmaKE"), dict(eff, pope_lines_in_log=0), dict(eff, EDC_version="v1981"),
           dict(eff, C1_log=1.6), dict(eff, maxDeltaT=1e-4), dict(eff, pope=dict(present=False)),
           dict(eff, setup_0orig=dict(s0, NO=dict(inletPilot=dict(value=0.0)))),
           dict(eff, setup_0orig=dict(s0, radiation_hiTcoeffs=dict(O2=[1.0] + [0.0] * 5, N2=[0.0] * 6))),  # FIXTURE
           dict(eff, setup_0orig=dict(s0, G=dict(s0["G"], **{C3.INL.TRAD_PATCHES[0]: dict(
               type="MarshakRadiationFixedTemperature", Trad=300.0)}))),                              # FIXTURE: Trad
           dict(eff, setup_0orig=dict(s0, G=dict(s0["G"], **{C3.INL.TRAD_PATCHES[-1]: dict(
               type="MarshakRadiation", Trad=291.0)})))]                                              # FIXTURE: тип G
    for e in bad:
        assert C3.variant_check3(v, e, chem, 25600)["ok"] is False
    assert C3.variant_check3(v, eff, chem, 25000)["ok"] is False                                      # число ячеек
    rke = dict(v, turb="realizableKE", C1=None)
    assert C3.variant_check3(rke, dict(eff, RASModel="realizableKE", RASModel_log="realizableKE", C1=None, C1_log=None,
                                       pope=dict(present=False)), chem, 25600)["ok"] is True
    assert C3.variant_check3(rke, dict(eff, RASModel="realizableKE", RASModel_log="realizableKE", C1=1.5,
                                       pope=dict(present=False)), chem, 25600)["ok"] is False


# ----------------------------------------------------------------------------------------------- невязки: нормаль клина
def test_log_residuals3_wedge_normal_FIXTURE(tmp_path, monkeypatch):
    """нормаль клина - по патчу wedge (здесь ось y), а не по имени; без решения владельца - правило v2"""
    pts = np.array([[0, 0, 0], [1, -0.04, 0], [1, -0.04, 1], [0, 0, 1], [1, 0.04, 0]], float)    # FIXTURE
    mesh = dict(points=pts, offsets=np.array([0, 4]), labels=np.array([0, 1, 2, 3]), nCells=2,
                patches={"axis": dict(type="empty", nFaces=0, startFace=0),
                         "frontAndBack_neg": dict(type="wedge", nFaces=1, startFace=0)})
    res = {"time": "13000", "initial_residuals": {"Ux": 1e-4, "Uy": 2e-3, "Uz": 1e-4, "p": 4e-4}, "max_initial": 2e-3,
           "limit": 1e-3, "ok": False}                                                            # FIXTURE
    U = np.array([[1.0, 1e-9, 5.0], [2.0, 0.0, 10.0]])                                           # FIXTURE
    (tmp_path / "13000").mkdir()
    (tmp_path / "13000" / "U").write_text("FIXTURE")
    monkeypatch.setitem(C3._V2, "log_residuals", lambda case: dict(res))
    monkeypatch.setattr(S, "read_mesh", lambda p: mesh)
    monkeypatch.setattr(S, "latest_time_dir", lambda case: tmp_path / "13000")
    monkeypatch.setattr(S, "read_field", lambda p, n, psz=None: {"internal": U})
    C3._WEDGE_CACHE.clear()
    r = C3.log_residuals3(tmp_path)
    wn = r["wedge_normal"]
    assert wn["component"] == "Uy" and wn["initial_residual"] == 2e-3 and wn["max_initial_without"] == 4e-4
    assert wn["max_abs_Un_over_max_abs_U"] == pytest.approx(1e-9 / math.hypot(2, 10), rel=1e-5)
    assert wn["wedge_normal_ok"] is True and r["max_initial"] == 2e-3 and r["ok"] is False      # правило v2
    monkeypatch.setattr(C3, "WEDGE_EXCLUDE", True)                                               # решение в плане
    C3._WEDGE_CACHE.clear()
    r = C3.log_residuals3(tmp_path)
    assert r["max_initial"] == 4e-4 and r["max_initial_v2_rule"] == 2e-3 and r["ok"] is True
    U[0, 1] = 1e-3                                                                                # FIXTURE: закрутка
    C3._WEDGE_CACHE.clear()
    r = C3.log_residuals3(tmp_path)
    assert r["wedge_normal"]["wedge_normal_ok"] is False and r["ok"] is False


# ----------------------------------------------------------------------------------------------- отбор волны A
def _case_FIXTURE(f_tf, L, axis_T=50.0, no=1.5, co=1.2, drift=0.0, job="FIXTURE_run/calib-sandiaD-v3a-p00",
                  latest=13000.0, turb="kEpsilon", c1=1.52, times=None, vc_ok=True, run_complete=True, end=13000.0):
    """кейс с тремя записями (12000, 12500, 13000 - записи правила при end_time 13000): пункты T и F по радиусу -
    f_tf × порог (± drift по записям); постановка как заявлена, счёт до конца"""
    times = times or [12000.0, 12500.0, 13000.0]
    by = {"times": times}
    for k in TF:
        by[k] = [[THR[k] * (f_tf + drift * (i - 1)), True] for i in range(3)]
    by["axis_T: максимум T на оси, K"] = [[axis_T, True]] * 3
    by["axis_T: положение максимума T на оси, x/d"] = [[0.0, True]] * 3
    by["CO_max: CO max, ось"] = [[co, True]] * 3
    for k in ("NO: NO max, z/D 30", "NO: NO max, z/D 45"):
        by[k] = [[no, True]] * 3
    crit = {}
    for k, t in THR.items():
        cid, what = k.split(": ", 1)
        crit.setdefault(cid, []).append(dict(what=what, threshold=t))
    Ls = L if isinstance(L, list) else [L] * 3
    dev = {k: (abs(rows[-1][0]) / THR[k] if not k.startswith(("CO", "NO")) else abs(math.log(rows[-1][0])) /
               math.log(THR[k])) for k, rows in by.items() if k != "times"}
    variant = dict(source="_variant.json", turb=turb, C1=c1, mesh="m3g", chem="tdac", edc="v2005", coflow="tnf",
                   pilot="tud", times=dict(start=5000.0, chemistry_from=5000.0, end=end))
    vc = dict(source="_variant.json", ok=vc_ok, mismatches=[] if vc_ok else ["FIXTURE: RASModel не тот"])
    return dict(status="есть результаты", verdict="не проходит", job=job, latest_time=latest, variant=variant,
                variant_check=vc, solver_health=dict(flags=dict(run_complete=run_complete)),
                verdict_stability=dict(items_deviation_pass_by_time=by),
                criteria=[dict(id=c, items=its, **{"pass": True}) for c, its in crit.items()], deviation_of_threshold=dev,
                v3=dict(L_st_by_write=[dict(time=t, L_st_over_D=x, L_st_over_D_exp=L_EXP) for t, x in zip(times, Ls)]))


def _wave_a_FIXTURE(scale=1.0, no=1.5, no_a12=None, pilot_shift=0.0, a3_L=None, edc_tf=0.0, over=None):
    """волна A: kE - L = 40 + 50 (C1 - 1,44), f = 1,6 - 4,5 (C1 - 1,44) -> C1* = 1,59148, f* = 0,91834; kEP - L 45/48,
    f 1,0; LS - вне диапазона (C1* дальше 0,04); RKE - L 46, f 1,3"""
    rows = {"A1": ("kEpsilon", 1.52, 44.5, 1.2), "A2": ("kEpsilon", 1.44, 40.0, 1.6), "A3": ("kEpsilon", 1.52, 44.0, 1.24),
            "A4": ("kEpsilon", 1.6, 48.0, 0.88), "A5": ("LaunderSharmaKE", 1.44, 38.0, 1.1),
            "A6": ("LaunderSharmaKE", 1.52, 42.0, 1.0), "A7": ("realizableKE", None, 46.0, 1.3),
            "A8": ("kEpsilonPope", 1.44, 45.0, 1.0), "A9": ("kEpsilonPope", 1.52, 48.0, 1.0),
            "A10": ("kEpsilon", 1.52, 44.0, 1.25), "A11": ("kEpsilon", 1.52, 44.0, 1.24 + pilot_shift),
            "A12": ("kEpsilon", 1.52, 44.0, 1.24 + edc_tf)}
    cases, plan = {}, []
    for role, (turb, c1, L, f) in rows.items():
        name = f"SandiaD3_{role}_FIXTURE"
        LL = a3_L if (role == "A3" and a3_L) else L
        n = no_a12 if (role == "A12" and no_a12 is not None) else no
        kw = {**dict(no=n, turb=turb, c1=c1), **((over or {}).get(role) or {})}
        cases[f"FIXTURE_run/calib-sandiaD-v3a-p00/{name}"] = _case_FIXTURE(f * scale, LL, **kw)
        plan.append(dict(case=name, role=role, turb=turb, C1=c1, end_time=13000))
    return cases, dict(stage="v3a", plan=dict(cases=plan), screen_rule=C3.SCREEN_RULE_DEFAULT)


def test_screen_go_interpolation_FIXTURE():
    cases, plan = _wave_a_FIXTURE()
    d = C3.screen_decision(cases, plan)
    assert d["schema"] == C3.SCREEN_SCHEMA and d["decision"] == "go" and d["M_star"] == "kE"
    kE = d["families"]["kE"]
    assert kE["C1_star"] == pytest.approx(1.44 + (L_EXP - 40) / 50, abs=1e-5)
    assert kE["prediction_max_of_threshold"] == pytest.approx(1.6 - 4.5 * (L_EXP - 40) / 50, abs=1e-5)
    assert kE["NO_predicted_ratio"]["NO: NO max, z/D 30"] == pytest.approx(1.5) and kE["NO_ok"] is True
    assert kE["CO_predicted_ratio_report_only"]["CO_max: CO max, ось"] == pytest.approx(1.2)     # только отчёт
    assert d["second_family"] == "kEP" and d["families"]["kEP"]["prediction_max_of_threshold"] == pytest.approx(1.0)
    assert d["families"]["LS"]["ok"] is False and "дальше" in d["families"]["LS"]["reason"]
    assert d["families"]["RKE"]["prediction_max_of_threshold"] == pytest.approx(1.3)
    wb = {r["role"]: r for r in d["wave_B"]}
    assert sorted(wb) == ["B1", "B2", "B3", "B4", "B5"]                                     # B6 - только по правилу д)
    assert wb["B1"]["C1"] == 1.591 and wb["B2"]["C1"] == 1.576 and wb["B3"]["C1"] == 1.606
    assert wb["B4"]["turb"] == "kEpsilonPope" and wb["B4"]["C1"] == 1.509
    assert wb["B5"]["mesh"] == "m4g" and wb["B5"]["stages"] == "tdac" and wb["B5"]["hot_a"] == 6000
    assert wb["B5"]["init"] == "map" and wb["B5"]["init_from"]["role"] == "A4"            # ближайший C1 семейства
    assert wb["B1"]["init"] == "case" and wb["B1"]["init_from"]["latest_time"] == 13000.0
    assert d["report_only"]["mesh"]["compare"] == ["A3", "A1"] and not d["owner_questions_triggered"]


def test_screen_unsettled_case_excluded_FIXTURE():
    cases, plan = _wave_a_FIXTURE(a3_L=[40.0, 44.0, 46.0])                                  # FIXTURE: L_st +6 D
    d = C3.screen_decision(cases, plan)
    assert d["cases"]["A3"]["usable"] is False and d["cases"]["A3"]["drift_L_st_D"] == pytest.approx(6.0)
    assert d["decision"] == "go" and d["families"]["kE"]["C1_star"] == pytest.approx(1.59148, abs=1e-5)


def test_screen_stopped_early_not_usable_FIXTURE():
    """остановленный по сроку кейс (записи 4000/4500/5000 или 9000/9500/10000 при end_time 13000) - не точка отбора"""
    cases, plan = _wave_a_FIXTURE(over=dict(A3=dict(times=[4000.0, 4500.0, 5000.0], latest=5000.0, run_complete=False),
                                            A9=dict(times=[9000.0, 9500.0, 10000.0], latest=10000.0,
                                                    run_complete=False)))                     # FIXTURE
    d = C3.screen_decision(cases, plan)
    a3, a9 = d["cases"]["A3"], d["cases"]["A9"]
    assert a3["usable"] is False and "не дошёл до конца" in a3["reason"] and a3["writes_required"] == [
        12000.0, 12500.0, 13000.0] and a3["run_complete"] is False
    assert a9["usable"] is False and a9["times"] == [9000.0, 9500.0, 10000.0]
    assert d["families"]["kEP"]["ok"] is False                                              # A8 один - C1* нет
    assert d["families"]["kE"]["C1_star"] == pytest.approx(1.59148, abs=1e-5)               # A2 и A4
    assert d["M_star"] == "kE" and d["second_family"] == "RKE"
    ok = C3.case_metrics(_case_FIXTURE(1.0, 47.0), C3.SCREEN_RULE_DEFAULT, dict(end_time=13000, C1=1.52))
    assert ok["usable"] is True and ok["writes_required"] == [12000.0, 12500.0, 13000.0] and ok["run_complete"] is True
    # конец счёта в _variant.json не плановый - отказ; без плана - конец из _variant.json
    m = C3.case_metrics(_case_FIXTURE(1.0, 47.0, end=14000.0), C3.SCREEN_RULE_DEFAULT, dict(end_time=13000))
    assert m["usable"] is False and "конец счёта" in m["reason"]
    m = C3.case_metrics(_case_FIXTURE(1.0, 47.0, times=[13000.0, 13500.0, 14000.0], end=14000.0),
                        C3.SCREEN_RULE_DEFAULT)
    assert m["usable"] is True


def test_screen_setup_not_as_declared_not_usable_FIXTURE():
    """variant_check.ok не true или заявленное не равно плану - кейс не годен для отбора"""
    cases, plan = _wave_a_FIXTURE(over=dict(A4=dict(vc_ok=False), A2=dict(c1=1.5)))         # FIXTURE
    d = C3.screen_decision(cases, plan)
    assert d["cases"]["A4"]["usable"] is False and "variant_check" in d["cases"]["A4"]["reason"]
    assert "FIXTURE: RASModel" in d["cases"]["A4"]["reason"]
    assert d["cases"]["A2"]["usable"] is False and "не равно плану" in d["cases"]["A2"]["reason"]
    assert d["families"]["kE"]["ok"] is False and d["M_star"] == "kEP"                      # у kE один A3
    c = _case_FIXTURE(1.0, 47.0)
    c.pop("variant_check")
    m = C3.case_metrics(c, C3.SCREEN_RULE_DEFAULT, dict(end_time=13000))
    assert m["usable"] is False and "variant_check" in m["reason"]


def test_wedge_decision_FIXTURE():
    """план v3b без решения владельца по вопросу 3 не сверяется; v3a и без плана - правило v2"""
    assert C3.wedge_decision(None) is False
    assert C3.wedge_decision(dict(stage="v3a", owner_decisions=dict(wedge_normal_excluded=None))) is False
    assert C3.wedge_decision(dict(stage="v3b", owner_decisions=dict(wedge_normal_excluded=True))) is True
    assert C3.wedge_decision(dict(stage="v3b", owner_decisions=dict(wedge_normal_excluded=False))) is False
    for od in (dict(wedge_normal_excluded=None), {}, dict(wedge_normal_excluded="FIXTURE")):
        with pytest.raises(SystemExit, match="вопрос"):
            C3.wedge_decision(dict(stage="v3b", owner_decisions=od))


def test_screen_stop_rules_FIXTURE():
    cases, plan = _wave_a_FIXTURE(scale=1.5)                                                # все > 1,10 порога
    d = C3.screen_decision(cases, plan)
    assert d["decision"] == "stop_v4" and "wave_B" not in d and d["owner_questions_triggered"]
    cases, plan = _wave_a_FIXTURE(no=2.5)                                                   # NO > 2, рычага нет
    d = C3.screen_decision(cases, plan)
    assert d["decision"] == "stop_NO" and d["B6_lever"]["ok"] is False and "wave_B" not in d
    cases, plan = _wave_a_FIXTURE(no=2.5, no_a12=2.0)                                       # A12: NO -20 %
    d = C3.screen_decision(cases, plan)
    assert d["decision"] == "go" and d["B6"] is True and d["B6_lever"]["NO_drop"] == pytest.approx(0.2)
    assert {r["role"]: r["edc"] for r in d["wave_B"]}["B6"] == "v1981"
    cases, plan = _wave_a_FIXTURE(no=2.5, no_a12=2.0, edc_tf=0.2)                           # но T и F хуже на 0,2
    assert C3.screen_decision(cases, plan)["decision"] == "stop_NO"
    cases, plan = _wave_a_FIXTURE(pilot_shift=0.4)                                          # пилот сдвигает > 0,3
    d = C3.screen_decision(cases, plan)
    assert any("пилота" in q for q in d["owner_questions_triggered"])


# ----------------------------------------------------------------------------------------------- волна B: сетка и вердикт
def _wave_b_FIXTURE(dL=0.5, dd=0.1, b1_verdict="проходит"):
    cs = dict(applies=True, items={"NO": dict(decided="FIXTURE: различим")})
    names = dict(B1="SandiaD3_kE_C1_1.591_m3g_tight_EDC05", B1a="SandiaD3_kE_C1_1.591_m3g_tdac_EDC05",
                 B5="SandiaD3_kE_C1_1.591_m4g_tdac_EDC05", B4="SandiaD3_kEP_C1_1.509_m3g_tight_EDC05")
    cases = {}
    for k, n in names.items():
        c = _case_FIXTURE(0.8, 47.0 + (dL if k == "B5" else 0.0))
        if k == "B5":
            c["deviation_of_threshold"] = {kk: v + (dd if kk.startswith("radial_TF") else 0.0)
                                           for kk, v in c["deviation_of_threshold"].items()}
        c.update(verdict=b1_verdict if k == "B1" else "не проходит", worst_exceedance=0.8, chemistry_sensitivity=cs)
        cases[f"FIXTURE_run/calib-sandiaD-v3b-x/{n}"] = c
    plan = dict(stage="v3b", mesh_gate=C3.MESH_GATE_DEFAULT, plan=dict(mandatory=[names["B1"]], cases=[
        dict(case=names["B1a"], role=None), dict(case=names["B1"], role="B1"), dict(case=names["B5"], role="B5"),
        dict(case=names["B4"], role="B4")]))
    return cases, plan, names


def test_mesh_gate_and_package_verdict3_FIXTURE():
    cases, plan, names = _wave_b_FIXTURE()
    mg = C3.mesh_gate(cases, plan)
    assert mg["ok"] is True and mg["cases"] == [names["B5"], names["B1a"]] and mg["dL_st_D"] == pytest.approx(0.5)
    assert mg["max_abs_d_dev"] == pytest.approx(0.1) and len(mg["d_dev_of_threshold"]) == 6
    pv = C3.package_verdict3(cases, plan, mg)
    assert pv["L1_allowed"] is True and pv["case_for_L1"].endswith(names["B1"]) and pv["mesh_gate_ok"] is True
    assert sorted(pv["candidates"]) == sorted([names["B1"], names["B4"]])
    for kw in (dict(dL=2.0), dict(dd=0.3)):                                                  # FIXTURE: сетка не та
        cases, plan, _ = _wave_b_FIXTURE(**kw)
        mg = C3.mesh_gate(cases, plan)
        pv = C3.package_verdict3(cases, plan, mg)
        assert mg["ok"] is False and pv["L1_allowed"] is False and "mesh_gate" in pv["reason"]
    cases, plan, _ = _wave_b_FIXTURE(b1_verdict="не проходит")
    assert C3.package_verdict3(cases, plan, C3.mesh_gate(cases, plan))["L1_allowed"] is False


def test_l1_gate_v3_FIXTURE(tmp_path, monkeypatch):
    """вердикт v3 (волна B) решает, если годен и полон: 0 при проходе, 61 при провале ворот сетки; негодный v3 - решает v2"""
    import l1_gate as G
    cases, plan, names = _wave_b_FIXTURE()
    plan.update(criteria_ref=dict(sha256_core_stations_pass_if_then=C3.CRITERIA_CORE_SHA256))
    pp = tmp_path / "jobs_calib_v3b_FIXTURE.json"
    pp.write_text(json.dumps(plan, ensure_ascii=False), encoding="utf-8")
    monkeypatch.setattr(G, "PLAN_V3_REL", str(pp))
    monkeypatch.setattr(G, "VERDICT_GLOB3", str(tmp_path / "*" / "sandiaD_check3_results.json"))
    monkeypatch.setattr(G, "VERDICT_GLOB", str(tmp_path / "*" / "sandiaD_check_results.json"))
    exp = G.expected3()

    def verdict(cs, tag, **over):
        mg = C3.mesh_gate(cs, plan)
        pk = C3.package_verdict3(cs, plan, mg)
        pk["mesh_gate"] = mg
        if pk["L1_allowed"]:
            pk["variant_for_L1"] = dict(turb="kEpsilon", C1=1.44, mesh="m3g", chem="tdac", comb="EDC", edc="v2005")
        pk["plan"] = S.package_summary(cs, plan["plan"]["cases"])["plan"]
        doc = dict(schema="sandiaD_check/3", status="сверено", stage="v3b", cases=cs, package=pk,
                   plan=dict(file=exp["plan_file"], sha256=exp["plan_sha256"]),
                   criteria=dict(sha256_core_stations_pass_if_then=exp["criteria_core_sha256"], before_run=True),
                   code=dict(sha256=S.code_hash()), checker_v2=dict(sha256=S.code_hash()),
                   code3=dict(sha256=exp["checker3_sha256"]))
        doc.update(over)
        d = tmp_path / tag
        d.mkdir()
        (d / "sandiaD_check3_results.json").write_text(json.dumps(doc, ensure_ascii=False), encoding="utf-8")
        return str(d / "sandiaD_check3_results.json")
    ok = verdict(cases, "ok")
    r = G.evaluate()
    assert r["code"] == G.OK and r["plan"] == "v3" and r["L1_changes_needed"] == []
    assert G.evaluate([ok])["code"] == G.OK
    bad_cases, _, _ = _wave_b_FIXTURE(dL=2.0)
    no = verdict(bad_cases, "mesh")
    r = G.evaluate([no])
    assert r["code"] == G.NOT_ALLOWED and "mesh_gate" in r["reason"]
    forged = verdict(cases, "forged", code3=dict(sha256="0" * 64))                               # FIXTURE: чужой код
    r = G.evaluate([forged])
    assert r["code"] == G.NO_VERDICT and r["plan"] == "v2" and "код 63" in r["warnings"][0]       # v2 здесь нет


# ----------------------------------------------------------------------------------------------- пакеты v3
def test_make_jobs_v3_packages_FIXTURE(tmp_path, capsys):
    import make_jobs_l123 as MJ
    if not V2_VERDICT.exists():
        pytest.skip("нет вердикта 21fe (ставки v3_timing)")
    tm = MJ.v3_timing()
    assert tm["rates"]["tdac"]["n"] == 6 and tm["rates"]["tight"]["n"] == 6
    assert tm["rates"]["tdac"]["planning"] == pytest.approx(3.949e-3, rel=1e-3)
    assert tm["rates"]["tight"]["planning"] == pytest.approx(4.654e-2, rel=1e-3)
    a = MJ.pkg_calib_v3a()
    assert len(a["jobs"]) == 6 and all(j["name"].startswith("calib-sandiaD-v3a-p") for j in a["jobs"])
    assert all(j["max_min"] <= 720 for j in a["jobs"]) and a["stage"] == "v3a"
    names = [c["case"] for c in a["plan"]["cases"]]
    assert len(names) == len(set(names)) == 12 and sorted(c["role"] for c in a["plan"]["cases"]) == sorted(
        f"A{i}" for i in range(1, 13))
    for c in a["plan"]["cases"]:                                       # имя кейса - то, что даст цепочка
        assert c["case"] in "\n".join(j["command"] for j in a["jobs"]), c["case"]
        assert C3.parse_name(c["case"]) is not None
    assert a["criteria_ref"]["sha256_core_stations_pass_if_then"] == C3.CRITERIA_CORE_SHA256
    assert a["owner_decisions"]["wedge_normal_excluded"] is None and a["screen_rule"] == C3.SCREEN_RULE_DEFAULT
    assert a["screen_rule"]["writes_step"] == MJ.V3_ITERS["a_write"]
    pope = [j for j in a["jobs"] if "kEpsilonPope" in j["command"]]
    assert len(pope) == 1                                              # A8 и A9 - на одной машине
    p = MJ.pkg_calib_v3_probe()
    cmd = p["jobs"][0]["command"]
    assert p["jobs"][0]["max_min"] == 90 and cmd.count("--setup-only") == 16 and cmd.count("bash $C ") == 4
    # волна B из итога отбора: отказ без go; с go - кейсы B1-B5, начальные поля - каталог кейса A
    cases, plan = _wave_a_FIXTURE()
    run = tmp_path / "FIXTURE_run"
    scr = C3.screen_decision(cases, plan)
    for r in scr["wave_B"]:
        src = r["init_from"]
        (run / src["job"].split("/", 1)[1] / src["case"]).mkdir(parents=True, exist_ok=True)
    f = run / C3.SCREEN_NAME
    f.write_text(json.dumps(scr, ensure_ascii=False), encoding="utf-8")
    with pytest.raises(SystemExit, match="вопросу 3"):                     # без решения владельца по клину - отказ
        MJ.pkg_calib_v3b(str(f))
    with pytest.raises(SystemExit):
        MJ.main(["--only", "calib_v3b", "--screen", str(f)])
    assert "вопросу 3" in capsys.readouterr().err
    keep = MJ.pkg_calib_v3b(str(f), "keep")
    assert keep["owner_decisions"]["wedge_normal_excluded"] is False and "повтор провала" in keep["owner_decisions"][
        "expected_outcome"]
    w = keep["owner_decisions"]["expected_outcome_basis"]
    assert w["Uy_over_limit"] == w["cases"] == 25 and w["only_Uy_over_limit"] == 7                # вердикт 21fe
    b = MJ.pkg_calib_v3b(str(f), "exclude")
    assert b["owner_decisions"]["wedge_normal_excluded"] is True
    assert sorted(j["name"] for j in b["jobs"]) == [f"calib-sandiaD-v3b-b{i}" for i in range(1, 6)]
    roles = {c["role"]: c for c in b["plan"]["cases"] if c["role"]}
    assert roles["B1"]["chem"] == "tight" and roles["B5"]["mesh"] == "m4g" and roles["B5"]["chem"] == "tdac"
    assert b["plan"]["mandatory"] == [roles["B1"]["case"]] and b["stage"] == "v3b"
    b5 = next(j for j in b["jobs"] if j["name"].endswith("b5"))["command"]
    assert "--init map:" in b5 and ":13000 " in b5 and "--mesh m4g" in b5
    b1 = next(j for j in b["jobs"] if j["name"].endswith("b1"))["command"]
    assert "--init case:" in b1 and "--stages tdac,tight" in b1 and "--hot-b 1500 --write-b 100" in b1
    assert all(j["max_min"] <= 720 for j in b["jobs"])
    stop = dict(scr, decision="stop_v4")
    f.write_text(json.dumps(stop, ensure_ascii=False), encoding="utf-8")
    with pytest.raises(SystemExit, match="волна B не строится"):
        MJ.pkg_calib_v3b(str(f), "exclude")


def test_make_jobs_v3_bound_guard_FIXTURE(tmp_path, monkeypatch):
    """план v3, по которому уже есть итог сверки, не пересобирается без --force-calib-v3"""
    import make_jobs_l123 as MJ
    here = tmp_path / "routes" / "gtu" / "combustor"
    run = here / "calib_aws" / "FIXTURE_run"
    run.mkdir(parents=True)
    plan = here / "jobs_calib_v3a.json"
    plan.write_text('{"FIXTURE": 1}', encoding="utf-8")
    sha = hashlib.sha256(plan.read_bytes()).hexdigest()
    (run / C3.SCREEN_NAME).write_text(json.dumps(dict(plan=dict(file="routes/gtu/combustor/jobs_calib_v3a.json",
                                                                sha256=sha))), encoding="utf-8")
    monkeypatch.setattr(MJ, "REPO", str(tmp_path))
    monkeypatch.setattr(MJ, "HERE", str(here))
    assert MJ.v3_bound("routes/gtu/combustor/jobs_calib_v3a.json") == [
        "routes/gtu/combustor/calib_aws/FIXTURE_run/" + C3.SCREEN_NAME]
    with pytest.raises(SystemExit):
        MJ.main(["--only", "calib_v3a"])
    plan.write_text('{"FIXTURE": 2}', encoding="utf-8")                   # другие байты - итог не привязан
    assert MJ.v3_bound("routes/gtu/combustor/jobs_calib_v3a.json") == []
