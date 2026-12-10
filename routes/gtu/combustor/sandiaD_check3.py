#!/usr/bin/env python3
"""Сверка калибровки v3 Sandia D (README камеры, «Калибровка v3»): sandiaD_check.py как модуль, без правки его байтов.

sandiaD_check.py закреплён суммой (вердикт v2 прогона 21fe ссылается на неё, l1_gate.py проверяет): любая правка сделала
бы вердикт v2 негодным (код 63). Здесь на время счёта (контекст v3_globals, после - всё возвращается) подменяются:
  CASE_PREFIX, CASE_NAME_RE, FACTORS - имена SandiaD3_<kE|kEP|LS|RKE>_C1_<C1|na>_<сетка>_<химия>_<EDC05|EDC81>[_<хвост>]
    и факторы (turb, C1, mesh, chem, comb, edc, coflow, pilot); comb оставлен - его читает package_summary;
  case_variant, effective_setup, variant_check - модель турбулентности (RASModel, <модель>Coeffs.C1, поправка Pope в
    fvOptions), версия EDC, входы (sha256 файла LDV, типы патчей, I и L спутного потока, NO пилота), излучение, maxDeltaT,
    число ячеек из _variant.json (жёстких чисел нет);
  health - расход через входы с профилем (fixedProfile): средняя Uz по граням polyMesh вместо uniform 0.orig (иначе
    флаг inlet_flow_matches_setup не ставится никогда);
  log_residuals - нормальная к клину компонента скорости (по нормали патча wedge, не по имени) пишется отдельно; из
    max_initial она исключается только по решению владельца, записанному в план до прогона (owner_decisions.
    wedge_normal_excluded), с заменой на max|U_n|/max|U| ≤ 1e-6 (флаг wedge_normal_ok); порог 1e-3 не меняется; без
    решения (null) - правило v2, а план v3b без решения не сверяется (вопрос владельцу 3);
  l1_template, l1_changes - дополнительно RASModel, поправка Pope и версия EDC.
Критерии - jobs_calib.json -> criteria.sandiaD, суть (stations, pass_if, then) сверяется с суммой 269a6d6c… (не менялась).
После счёта - только для отчёта (в вердикт не входит): L_st по записям, вершина параболы пика T на оси рядом с argmax по
сетке, U и k по радиусу против LDV TUD (x/d 3, 7,5, 15, 30), Frad (оценка), разложение ошибки T на смешение и связь T|F.
План v3a (волна A) - screen_decision(): правило останова из jobs_calib_v3a.json (screen_rule), итог
sandiaD_screen_results.json (схема sandiaD_screen/1); точка отбора годна, только если три последние записи - записи
правила (end_time плана - 1000, - 500, end_time), variant_check.ok и заявленное в _variant.json равно плану. План v3b
(волна B) - вердикт: L1 разрешён, если хотя бы один из B1-B4/B6 «проходит» (ворота здоровья v2, допуск ISAT) и ворота
сетки mesh_gate() в норме (B5 m4g против B1 m3g в конце tdac: |ΔL_st| ≤ 1,5 D, |Δотклонение| ≤ 0,25 порога по каждому
пункту T и F по радиусу); план v3b без решения владельца по клину (вопрос 3) не сверяется.

  python3 routes/gtu/combustor/sandiaD_check3.py --run-dir <прогон> --plan routes/gtu/combustor/jobs_calib_v3a.json
Итог - <прогон>/sandiaD_check3_results.json (схема sandiaD_check/3) и при плане v3a - <прогон>/sandiaD_screen_results.json.
"""
from __future__ import annotations

import argparse
import contextlib
import datetime as _dt
import glob
import hashlib
import json
import math
import re
import sys
import zipfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
for _p in (HERE, HERE / "cfd"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
import sandiaD_check as S  # noqa: E402
import sandiaD_inlet as INL  # noqa: E402

REPO = HERE.parents[2]
SCHEMA3 = "sandiaD_check/3"
SCREEN_SCHEMA = "sandiaD_screen/1"
RESULTS_NAME = "sandiaD_check3_results.json"
SCREEN_NAME = "sandiaD_screen_results.json"
CHECKER_V2_SHA256 = "d6e041bdfcd4a6ddfde7f68b35fa912c2f03a633ac59f5811a52056272228d67"   # вердикт v2 прогона 21fe
CRITERIA_CORE_SHA256 = "269a6d6cc1e3c094f97c46ec527127f7cab0d751ec97d45dc70b97ae8f30e7a6"
PLAN_V3A_REL = "routes/gtu/combustor/jobs_calib_v3a.json"
PLAN_V3B_REL = "routes/gtu/combustor/jobs_calib_v3b.json"
V2_PLAN_REL = "routes/gtu/combustor/jobs_calib_v2.json"
CASE_PREFIX3 = "SandiaD3_"
CASE_NAME_RE3 = re.compile(r"^SandiaD3_(?P<turb>kE|kEP|LS|RKE)_C1_(?P<C1>\d+(?:\.\d+)?|na)_(?P<mesh>m2p|m3g|m4g)_"
                           r"(?P<chem>tdac|tight)_(?P<edc>EDC05|EDC81)(?:_(?P<tag>[a-z0-9]+))?$")
# analyse_case берёт float(C1) из совпадения CASE_NAME_RE: на время счёта - тот же шаблон без «na» (у RKE C1 по имени нет)
_CASE_NAME_RE3_NUM = re.compile(CASE_NAME_RE3.pattern.replace(r"(?P<C1>\d+(?:\.\d+)?|na)", r"(?P<C1>\d+(?:\.\d+)?)"))
FACTORS3 = ("turb", "C1", "mesh", "chem", "comb", "edc", "coflow", "pilot")
TURB = {"kE": "kEpsilon", "kEP": "kEpsilonPope", "LS": "LaunderSharmaKE", "RKE": "realizableKE"}
TURB_CODE = {v: k for k, v in TURB.items()}
RAS_OF = {"kEpsilon": "kEpsilon", "kEpsilonPope": "kEpsilon", "LaunderSharmaKE": "LaunderSharmaKE",
          "realizableKE": "realizableKE"}
EDC = {"EDC05": "v2005", "EDC81": "v1981"}
TAGS = {"cfv2": dict(coflow="v2"), "pbulk": dict(pilot="bulk")}
TF_PREFIX = "radial_TF: "                       # шесть пунктов T и F по радиусу на z/D 15/30/45
AXIS_T_KEY = "axis_T: максимум T на оси, K"
NO_PREFIX = "NO: "
SCREEN_RULE_DEFAULT = dict(
    writes_averaged=3, writes_step=500,
    settle_compare="первая и последняя из трёх записей (волна A: 7000 и 8000 итераций с химией - времена 12000 и 13000)",
    writes_required="три последние записи - end_time плана - 1000, - 500 и end_time (волна A: 12000, 12500, 13000); "
                    "другие (счёт остановлен по сроку или сбой) - кейс не годен для отбора",
    settle_tf_of_threshold=0.10, settle_L_st_D=1.0,
    families={"kE": ["A2", "A3", "A4"], "kEP": ["A8", "A9"], "LS": ["A5", "A6"]}, single={"RKE": ["A7"]},
    single_L_st_window_D=2.0, extrapolation_C1=0.04, go_max_of_threshold=1.10, NO_max_ratio=2.0,
    B6_NO_drop=0.15, B6_TF_worsen=0.10, B6_compare=["A12", "A3"], pilot_shift_question=0.30, B_C1_fork=0.015,
    report_only={"template": ["A1", "v2:SandiaD_C1_1.52_m2_tdac_EDC"], "mesh": ["A3", "A1"], "coflow": ["A10", "A3"],
                 "pilot": ["A11", "A3"], "edc": ["A12", "A3"]})
MESH_GATE_DEFAULT = dict(compare=["B5", "B1"], stage="tdac", dL_st_D=1.5, d_dev_of_threshold=0.25)
WEDGE_RATIO_LIMIT = 1e-6
LHV_CH4 = 50.0e6                                # Дж/кг, оценка (низшая теплота сгорания метана, справочно)
FRAD_EXP = 0.051                                # TNF, пламя D (SandiaPilotDoc21.pdf) - сравнение без ворот
SIGMA = 5.670374419e-8
LDV_STATIONS = {"d03": 3.0, "d075": 7.5, "d15": 15.0, "d30": 30.0}
WEDGE_EXCLUDE = False                           # решение владельца из плана (run3); без него - правило v2
PLAN_MATCH_KEYS = ("turb", "C1", "mesh", "chem", "edc", "coflow", "pilot")   # план против _variant.json (отбор волны A)

_V2 = {k: getattr(S, k) for k in ("CASE_PREFIX", "CASE_NAME_RE", "FACTORS", "case_variant", "effective_setup",
                                   "variant_check", "log_residuals", "health", "l1_template", "l1_changes",
                                   "_patch_uniforms")}


def _r6(x):
    return S._r6(x)


def _sha(p) -> str:
    return S._sha256_file(Path(p))


def rel(p) -> str:
    try:
        return str(Path(p).resolve().relative_to(REPO))
    except ValueError:
        return str(p)


# ============================================================================== вариант и действующие настройки
def parse_name(name: str) -> dict | None:
    m = CASE_NAME_RE3.match(name)
    if not m:
        return None
    d = m.groupdict()
    out = dict(turb=TURB[d["turb"]], C1=None if d["C1"] == "na" else float(d["C1"]), mesh=d["mesh"], chem=d["chem"],
               comb="EDC", edc=EDC[d["edc"]], coflow="tnf", pilot="tud", tag=d["tag"])
    out.update(TAGS.get(d["tag"] or "", {}))
    return out


def case_variant3(case: Path) -> dict:
    p = case / "_variant.json"
    if p.exists():
        v = json.loads(p.read_text(encoding="utf-8"))
        rq = v.get("requested") or {}
        out = {"source": "_variant.json", **{k: rq.get(k) for k in ("C1", "mesh", "chem", "comb", "init", "init_case",
                                                                      "turb", "edc", "coflow", "pilot", "max_dt",
                                                                      "RASModel", "map_time")}}
        out.update({k: v.get(k) for k in ("schema", "mode", "times", "readback", "init_fields", "run", "openfoam",
                                          "inlet")})
        out["mesh_cells"] = v.get("mesh")
        out["iterations"] = {k: rq.get(k) for k in ("cold_iters", "hot_iters", "write_interval", "keep_writes", "np")}
        return out
    d = parse_name(case.name)
    if d is None:
        return {"source": None}
    return {"source": "имя кейса", **{k: v for k, v in d.items() if k != "tag"}, "init": None}


def _text(p: Path) -> str:
    return p.read_text(encoding="utf-8", errors="replace") if p.exists() else ""


def effective_setup3(case: Path) -> dict:
    """словари и журнал решателя: модель, C1, поправка Pope, EDC, maxDeltaT; 0.orig - второй способ (sandiaD_inlet)"""
    tp = S._Foam((case / "constant" / "turbulenceProperties").read_bytes()).entries()
    ras = tp.get("RAS") or {}
    model = ras.get("RASModel") or ras.get("model")
    co = ras.get(f"{model}Coeffs") or {}
    out = {"RASModel": model, "C1": float(co["C1"]) if "C1" in co else None,
           "C1_source": f"turbulenceProperties RAS.{model}Coeffs.C1" if "C1" in co else f"нет {model}Coeffs.C1",
           "C1_log": None, "comb": None, "comb_log": None, "EDC_version": None, "RASModel_log": None,
           "pope_lines_in_log": None}
    cp = case / "constant" / "combustionProperties"
    if cp.exists():
        e = S._Foam(cp.read_bytes()).entries()
        out["comb"] = e.get("combustionModel")
        out["EDC_version"] = (e.get("EDCCoeffs") or {}).get("version")
    fo = _text(case / "constant" / "fvOptions")         # coded fvOption (#{ #}) - регуляркой, не разбором словаря
    mc = re.search(r"const scalar Ceps3 = ([-\d.eE+]+);", fo)
    out["pope"] = {"present": bool(re.search(r"(?m)^popeCorrection\s*$", fo)),
                   "type_scalarCodedSource": bool(re.search(r"popeCorrection\s*\{[^}]*?type\s+scalarCodedSource", fo, re.S)),
                   "Ceps3": float(mc.group(1)) if mc else None}
    fv = S._strip_comments(_text(case / "system" / "fvSolution"))
    mp = re.search(r"\bPIMPLE\s*\{[^}]*?\bmaxDeltaT\s+([-\d.eE+]+)\s*;", fv, re.S)
    out["maxDeltaT"] = float(mp.group(1)) if mp else None
    lp = S.log_files(case).get("log.reactingFoam")
    if lp is not None:
        head = S.read_log(lp, limit=400_000)
        m = re.search(re.escape(str(model)) + r"Coeffs\s*\{[^}]*?\bC1\s+([-\d.eE+]+)\s*;", head)
        out["C1_log"] = float(m.group(1)) if m else None
        mc = re.search(r"Selecting combustion model\s+([A-Za-z]+)", head)
        out["comb_log"] = mc.group(1) if mc else None
        mr = re.search(r"Selecting RAS turbulence model\s+(\w+)", head)
        out["RASModel_log"] = mr.group(1) if mr else None
        out["pope_lines_in_log"] = len(re.findall(r"(?m)^popeCorrection: ", S.read_log(lp)))
    try:
        out["setup_0orig"] = INL.readback(case, None)["readback_0orig"]
    except (OSError, ValueError) as ex:
        out["setup_0orig"] = {"error": f"{type(ex).__name__}: {ex}"}
    return out


def variant_check3(variant: dict, eff: dict, chem: dict, n_cells: int) -> dict:
    """заявленное против действующего; расхождение - флаг setup_as_declared False (при _variant.json)"""
    if not variant.get("source"):
        return {"source": None, "ok": None, "mismatches": [], "note": "вариант не определён"}
    mm = []
    turb = variant.get("turb")
    exp_model = RAS_OF.get(turb)
    if exp_model is None:
        mm.append(f"модель турбулентности: заявлено {turb!r} - не v3")
    for key, what in (("RASModel", "turbulenceProperties"), ("RASModel_log", "журнал решателя")):
        if exp_model and eff.get(key) is not None and eff[key] != exp_model:
            mm.append(f"RASModel: заявлено {turb} ({exp_model}), {what} - {eff[key]}")
    pope = eff.get("pope") or {}
    if (turb == "kEpsilonPope") != bool(pope.get("present")):
        mm.append(f"поправка Pope: заявлено {turb}, в fvOptions {'есть' if pope.get('present') else 'нет'}")
    if turb == "kEpsilonPope":
        if not pope.get("type_scalarCodedSource") or pope.get("Ceps3") != INL.POPE_CEPS3:
            mm.append(f"поправка Pope: тип или Cε3 не те ({pope})")
        if eff.get("pope_lines_in_log") == 0:
            mm.append("поправка Pope: в журнале решателя нет строк popeCorrection (источник не работал)")
    c1 = variant.get("C1")
    if turb == "realizableKE":
        if c1 is not None or eff.get("C1") is not None:
            mm.append(f"realizableKE: C1 задан (заявлено {c1}, словарь {eff.get('C1')})")
    else:
        for key, what in (("C1", "turbulenceProperties"), ("C1_log", "printCoeffs в журнале")):
            if c1 is not None and eff.get(key) is not None and abs(float(c1) - eff[key]) > 1e-9:
                mm.append(f"C1: заявлено {float(c1):g}, {what} - {eff[key]:g}")
        if c1 is not None and eff.get("C1") is None:
            mm.append("C1: в turbulenceProperties нет")
    for key, what in (("comb", "combustionProperties"), ("comb_log", "журнал решателя")):
        if eff.get(key) and eff[key] != "EDC":
            mm.append(f"модель горения: v3 - только EDC, {what} - {eff[key]}")
    if variant.get("edc") and eff.get("EDC_version") != variant["edc"]:
        mm.append(f"версия EDC: заявлено {variant['edc']}, combustionProperties - {eff.get('EDC_version')}")
    exp_cells = (variant.get("mesh_cells") or {}).get("cells_expected")
    if exp_cells and n_cells != exp_cells:
        mm.append(f"сетка {variant.get('mesh')}: ожидалось {exp_cells} ячеек, в polyMesh {n_cells}")
    lvl = S.CHEM_LEVELS.get(variant.get("chem"))
    if lvl and chem.get("file"):
        tol = (chem.get("tabulation") or {}).get("tolerance")
        if tol is None or abs(tol - lvl["tolerance"]) > 1e-9 * lvl["tolerance"]:
            mm.append(f"химия {variant.get('chem')}: допуск ISAT {tol}, ожидалось {lvl['tolerance']:g}")
        miss = [sp for sp in lvl["initialSet_has"] if sp not in (chem.get("reduction") or {}).get("initialSet", [])]
        if miss:
            mm.append(f"химия {variant.get('chem')}: нет в initialSet DAC {', '.join(miss)}")
    inl = variant.get("inlet") or {}
    if variant.get("source") == "_variant.json" and ((inl.get("source") or {}).get("sha256") != INL.EXIT_SHA256):
        mm.append("вход: sha256 файла LDV в _variant.json не та, что закреплена в sandiaD_inlet.py")
    s0 = eff.get("setup_0orig") or {}
    if "error" in s0:
        mm.append(f"0.orig не прочитан: {s0['error']}")
    else:
        U, k, ep, no = (s0.get(f) or {} for f in ("U", "k", "epsilon", "NO"))
        if (U.get("inletCH4") or {}).get("type") != "fixedProfile":
            mm.append(f"вход струи: тип U {(U.get('inletCH4') or {}).get('type')}, ожидался fixedProfile")
        want_p = "fixedProfile" if variant.get("pilot", "tud") == "tud" else "fixedValue"
        if (U.get("inletPilot") or {}).get("type") != want_p:
            mm.append(f"пилот {variant.get('pilot')}: тип U {(U.get('inletPilot') or {}).get('type')}, ожидался {want_p}")
        cf = INL.COFLOW.get(variant.get("coflow") or "tnf", {})
        if (k.get("inletAir") or {}).get("intensity") != cf.get("intensity"):
            mm.append(f"спутный поток {variant.get('coflow')}: I {(k.get('inletAir') or {}).get('intensity')}, "
                      f"ожидалось {cf.get('intensity')}")
        if (ep.get("inletAir") or {}).get("mixingLength") != cf.get("mixingLength"):
            mm.append(f"спутный поток {variant.get('coflow')}: L {(ep.get('inletAir') or {}).get('mixingLength')}, "
                      f"ожидалось {cf.get('mixingLength')}")
        if (no.get("inletPilot") or {}).get("value") != INL.PILOT_NO:
            mm.append(f"NO пилота {(no.get('inletPilot') or {}).get('value')}, ожидалось {INL.PILOT_NO:g}")
        rad = s0.get("radiation_hiTcoeffs") or {}
        for sp in INL.ZERO_ABS_SPECIES:
            if rad.get(sp) is None or any(x != 0.0 for x in rad[sp]):
                mm.append(f"излучение: у {sp} коэффициенты {rad.get(sp)}, ожидались нули")
        for p, g in (s0.get("G") or {}).items():
            if g.get("type") != "MarshakRadiationFixedTemperature" or g.get("Trad") != INL.TRAD_K:
                mm.append(f"излучение: G на {p} - {g}, ожидался MarshakRadiationFixedTemperature Trad {INL.TRAD_K:g}")
        if turb == "LaunderSharmaKE":
            for p, t in ((s0.get("walls") or {}).get("nut") or {}).items():
                if t != "nutLowReWallFunction":
                    mm.append(f"LaunderSharmaKE: nut на {p} - {t}")
    if variant.get("max_dt") is not None and (eff.get("maxDeltaT") is None
                                              or abs(eff["maxDeltaT"] - float(variant["max_dt"])) > 1e-12):
        mm.append(f"maxDeltaT: заявлено {variant['max_dt']}, fvSolution - {eff.get('maxDeltaT')}")
    return {"source": variant["source"], "ok": not mm, "mismatches": mm,
            "checked": ["модель турбулентности (словарь, журнал)", "поправка Pope (fvOptions, журнал)",
                        "C1 (словарь, журнал)", "EDC и версия", "число ячеек", "допуск ISAT", "initialSet",
                        "вход (sha256 LDV, типы патчей)", "спутный поток I, L", "NO пилота", "излучение O2/N2 и Trad",
                        "maxDeltaT", "стенки LaunderSharmaKE"]}


# ============================================================================== здоровье: входы с профилем
def _profile_table(block: str):
    """(x, Uz) таблицы fixedProfile из записи патча 0.orig/U"""
    m = re.search(r"\bprofile\s+table\s*\((.*)\)\s*;\s*direction", block, flags=re.S)
    if not m:
        return None
    pts = re.findall(r"\(\s*([-\d.eE+]+)\s+\(\s*[-\d.eE+]+\s+[-\d.eE+]+\s+([-\d.eE+]+)\s*\)\s*\)", m.group(1))
    return [(float(a), float(b)) for a, b in pts] or None


def profile_means(case: Path, mesh: dict, geo: dict) -> dict:
    """средняя по площади Uz входов с fixedProfile: таблица 0.orig/U в центрах граней polyMesh (x - радиус клина)"""
    txt = _text(case / "0.orig" / "U")
    out = {}
    for patch in ("inletCH4", "inletPilot", "inletAir"):
        blk = INL.get_patch(txt, patch) or ""
        if "fixedProfile" not in blk:
            continue
        tab = _profile_table(blk)
        pd = mesh["patches"].get(patch)
        if not tab or not pd:
            out[patch] = {"error": "таблица профиля или патч не прочитаны"}
            continue
        sl = slice(pd["startFace"], pd["startFace"] + pd["nFaces"])
        x = np.abs(geo["face_centres"][sl, 0])
        A = np.abs(geo["face_areas"][sl, 2])
        xs, us = np.array([t[0] for t in tab]), np.array([t[1] for t in tab])
        Uz = np.interp(x, xs, us)                       # Function1 table: линейно, за краями - крайнее значение
        out[patch] = {"U_mean_area_m_s": _r6(float(np.sum(Uz * A) / np.sum(A))), "faces": int(pd["nFaces"]),
                      "source": "fixedProfile 0.orig/U в центрах граней polyMesh"}
    return out


def health3(case, mesh, geo, last, streams, spdb, fields_last, sampler_factory, D, t_start=None) -> dict:
    prof = profile_means(case, mesh, geo)
    orig = _V2["_patch_uniforms"]

    def patched(path):
        out = orig(path)
        if Path(path).name == "U" and Path(path).parent.name == "0.orig":
            for p, rec in prof.items():
                if "U_mean_area_m_s" in rec:
                    out[p] = [0.0, 0.0, rec["U_mean_area_m_s"]]
        return out
    S._patch_uniforms = patched
    try:
        h = _V2["health"](case, mesh, geo, last, streams, spdb, fields_last, sampler_factory, D, t_start=t_start)
    finally:
        S._patch_uniforms = orig
    h["inlet_profiles"] = prof
    return h


# ============================================================================== невязки: нормаль клина
_WEDGE_CACHE: dict = {}


def wedge_normal(case: Path) -> dict:
    key = str(case.resolve())
    if key in _WEDGE_CACHE:
        return _WEDGE_CACHE[key]
    m = S.read_mesh(case / "constant" / "polyMesh")
    out = {"component": None}
    for name, pd in m["patches"].items():
        if pd.get("type") == "wedge" and pd["nFaces"]:
            f = pd["startFace"]
            p = m["points"][m["labels"][m["offsets"][f]:m["offsets"][f + 1]]]
            n = np.cross(p[1] - p[0], p[2] - p[0])
            n = n / np.linalg.norm(n)
            i = int(np.argmax(np.abs(n)))
            out = {"component": "U" + "xyz"[i], "axis": i, "patch": name, "normal": [_r6(v) for v in n]}
            break
    _WEDGE_CACHE[key] = out
    return out


def log_residuals3(case: Path):
    res = _V2["log_residuals"](case)
    if res is None:
        return None
    wn = wedge_normal(case)
    comp = wn.get("component")
    ir = res.get("initial_residuals") or {}
    others = {k: v for k, v in ir.items() if k != comp}
    mx_o = max(others.values()) if others else None
    ratio = None
    last = S.latest_time_dir(case)
    if last is not None and (last / "U").exists() and wn.get("axis") is not None:
        try:
            nc = S.read_mesh(case / "constant" / "polyMesh")["nCells"]
            U = S.read_field(last / "U", nc)["internal"]
            mag = np.linalg.norm(U, axis=1)
            ratio = float(np.max(np.abs(U[:, wn["axis"]])) / np.max(mag)) if np.max(mag) > 0 else None
        except (OSError, ValueError, S.FoamParseError):
            ratio = None
    lim = S.HEALTH_LIMITS["max_initial_residual_last_iter"]
    res["wedge_normal"] = {**wn, "initial_residual": ir.get(comp), "max_initial_without": _r6(mx_o),
                           "max_abs_Un_over_max_abs_U": _r6(ratio), "ratio_limit": WEDGE_RATIO_LIMIT,
                           "wedge_normal_ok": bool(ratio is not None and ratio <= WEDGE_RATIO_LIMIT),
                           "excluded": WEDGE_EXCLUDE,
                           "rule": ("решение владельца в плане (owner_decisions.wedge_normal_excluded): компонента "
                                    "нормали клина вне max_initial, вместо неё max|U_n|/max|U| ≤ 1e-6"
                                    if WEDGE_EXCLUDE else "правило v2: максимум по всем полям, включая нормаль клина")}
    if WEDGE_EXCLUDE and mx_o is not None:
        res["max_initial_v2_rule"] = res["max_initial"]
        res["max_initial"] = _r6(mx_o)
        res["ok"] = bool(mx_o <= lim and res["wedge_normal"]["wedge_normal_ok"])
    return res


# ============================================================================== шаблон L1
def l1_template3(path: Path = S.COMB_CFD) -> dict:
    t = _V2["l1_template"](path)
    if t.get("source") and not t.get("note"):
        t["EDC_version"] = (t.get("comb_coeffs") or {}).get("version") if isinstance(t.get("comb_coeffs"), dict) else None
        t["pope"] = "popeCorrection" in _text(Path(path))
    return t


def l1_changes3(variant: dict, tpl: dict) -> list:
    out = list(_V2["l1_changes"](variant, tpl))
    if not tpl.get("source") or tpl.get("note"):
        return out
    want = RAS_OF.get(variant.get("turb"))
    if want and tpl.get("RASModel") != want:
        out.append(f"модель турбулентности: калибровка {variant.get('turb')} ({want}), L1 - {tpl.get('RASModel')}")
    if variant.get("turb") == "kEpsilonPope" and not tpl.get("pope"):
        out.append("поправка Pope: в шаблоне L1 нет coded fvOption popeCorrection")
    if variant.get("edc") and tpl.get("EDC_version") != variant["edc"]:
        out.append(f"версия EDC: калибровка {variant['edc']}, L1 - {tpl.get('EDC_version')}")
    return out


@contextlib.contextmanager
def v3_globals():
    """подмена глобалов sandiaD_check на время счёта v3; после - прежние (вердикт v2 считается тем же кодом)"""
    S.CASE_PREFIX, S.CASE_NAME_RE, S.FACTORS = CASE_PREFIX3, _CASE_NAME_RE3_NUM, FACTORS3
    S.case_variant, S.effective_setup, S.variant_check = case_variant3, effective_setup3, variant_check3
    S.log_residuals, S.health, S.l1_template, S.l1_changes = log_residuals3, health3, l1_template3, l1_changes3
    try:
        yield
    finally:
        for k, v in _V2.items():
            setattr(S, k, v)


# ============================================================================== диагностика v3 (не вердикт)
def _case_context(case: Path) -> dict:
    mesh = S.read_mesh(case / "constant" / "polyMesh")
    geo = S.mesh_geometry(mesh)
    th = S.read_thermo_species(case)
    spdb = th["species"]
    streams = S.read_streams(case, list(spdb))
    cc = geo["cell_centres"]
    gd = S.blockmesh_D(case)
    return dict(mesh=mesh, geo=geo, spdb=spdb, streams=streams, rz=np.column_stack([np.abs(cc[:, 0]), cc[:, 2]]),
                boxes=S.cell_boxes_rz(mesh), zlim=(gd["z_min_m"], gd["z_max_m"]), D=gd["D_m"],
                bil=S.Bilger(streams["fuel"], streams["air"], spdb, with_O=True))


def _fields(ctx, td: Path, names=()) -> dict:
    nc = ctx["mesh"]["nCells"]
    Y = {sp: S.read_field(td / sp, nc)["internal"] for sp in ctx["spdb"] if (td / sp).exists()}
    out = {"F": ctx["bil"](Y), "Y": Y}
    for n in names:
        if (td / n).exists():
            out[n] = S.read_field(td / n, nc)["internal"]
    return out


def L_st_by_write(case: Path, ctx, exp, times) -> list:
    rows = []
    for t in times:
        td = case / (f"{t:g}")
        if not td.is_dir():
            continue
        f = _fields(ctx, td)
        fs = S.FieldSampler(ctx["rz"], ctx["boxes"], {"F": f["F"]}, ctx["zlim"])
        md = S.mixing_diagnostics(fs.linear, exp, ctx["D"], ctx["zlim"], ctx["bil"])
        rows.append({"time": t, "L_st_over_D": md["L_st_over_D_model"], "L_st_over_D_exp": md["L_st_over_D_exp"]})
    return rows


def _vertex(x, y):
    i = int(np.nanargmax(y))
    if 0 < i < len(x) - 1 and np.all(np.isfinite(y[i - 1:i + 2])):
        c = np.polyfit(x[i - 1:i + 2], y[i - 1:i + 2], 2)
        if c[0] < 0:
            return float(x[i]), float(-c[1] / (2 * c[0]))
    return float(x[i]), None


def axis_peak(fs, exp, D) -> dict:
    ax = exp["axis"]
    xe, Te = np.asarray(ax["x/d"], float), np.asarray(ax[S.EXP_COL["T"]], float)
    Tm = fs.linear("T", np.zeros_like(xe), xe * D)
    gm, vm = _vertex(xe, Tm)
    ge, ve = _vertex(xe, Te)
    return {"model_argmax_grid_x_d": _r6(gm), "model_parabola_vertex_x_d": _r6(vm), "exp_argmax_grid_x_d": _r6(ge),
            "exp_parabola_vertex_x_d": _r6(ve),
            "note": "вершина параболы по трём точкам сетки эксперимента у максимума - для отчёта; критерий - по сетке"}


def _ldv_member(tnf_dir: Path, member: str):
    raw = zipfile.ZipFile(Path(tnf_dir) / INL.LDV_ZIP).read(member)
    rows = [tuple(float(x) for x in ln.split()) for ln in raw.decode("latin-1").splitlines()
            if len(ln.split()) == 6 and re.match(r"^[-\d.]+$", ln.split()[0])]
    return hashlib.sha256(raw).hexdigest(), np.array(rows)


def ldv_radial(ctx, f, tnf_dir: Path) -> dict:
    """U и k по радиусу против LDV TUD пламени D (x/d 3, 7,5, 15, 30); k = (u'u' + 2 v'v')/2 - допущение w'w' = v'v'"""
    if "U" not in f or "k" not in f:
        return {"status": "нет U или k в записи"}
    vals = {"Uz": f["U"][:, 2], "k": f["k"]}
    fs = S.FieldSampler(ctx["rz"], ctx["boxes"], vals, ctx["zlim"])
    out = {"k_assumption": "k = (u'u' + 2 v'v')/2 (w'w' = v'v')", "stations": {}}
    for suf, xd in LDV_STATIONS.items():
        member = f"TUD_LDV_D.{suf}"
        try:
            sha, a = _ldv_member(tnf_dir, member)
        except (OSError, KeyError) as ex:
            out["stations"][f"{xd:g}"] = {"error": f"{type(ex).__name__}: {ex}"}
            continue
        a = a[(a[:, 1] != 0) | (a[:, 2] != 0)]
        r = np.abs(a[:, 0]) * ctx["D"]
        z = np.full_like(r, xd * ctx["D"])
        Um, km = fs.linear("Uz", r, z), fs.linear("k", r, z)
        ke = 0.5 * (a[:, 2] + 2.0 * a[:, 4])
        ok = np.isfinite(Um) & np.isfinite(km)
        out["stations"][f"{xd:g}"] = {
            "member": member, "sha256": sha, "points": int(ok.sum()),
            "U_rms_m_s": _r6(np.sqrt(np.mean((Um[ok] - a[ok, 1]) ** 2))) if ok.any() else None,
            "U_bias_m_s": _r6(np.mean(Um[ok] - a[ok, 1])) if ok.any() else None,
            "k_rms_m2_s2": _r6(np.sqrt(np.mean((km[ok] - ke[ok]) ** 2))) if ok.any() else None,
            "k_bias_m2_s2": _r6(np.mean(km[ok] - ke[ok])) if ok.any() else None}
    return out


def _grey_coeffs(case: Path) -> dict:
    t = S._strip_comments(_text(case / "constant" / "radiationProperties"))
    out = {}
    for sp in ("CO2", "H2O", "CH4", "CO", "O2", "N2"):
        m = re.search(r"(?m)^\s*" + re.escape(sp) + r"\s*\{(.*?)\}", t, flags=re.S)
        if not m:
            continue
        b = m.group(1)
        mh = re.search(r"\bhiTcoeffs\s*\(([^()]*)\)", b)
        mi = re.search(r"\binvTemp\s+(\w+)\s*;", b)
        if mh:
            out[sp] = {"c": [float(x) for x in mh.group(1).split()], "inv": bool(mi and mi.group(1) == "true")}
    return out


def frad_estimate(case: Path, ctx, f, c: dict) -> dict:
    """Frad = ∫ a (4σT⁴ - G) dV / (расход топлива × Y_CH4 × LHV) - оценка: коэффициенты greyMeanAbsorptionEmission
    кейса (hiTcoeffs, на 1 атм), a = Σ X_i (p/атм) poly_i(T); вся горелка - по углу клина; LHV 50 МДж/кг (справочно)"""
    need = ("T", "G", "p")
    if any(n not in f for n in need):
        return {"status": "нет T, G или p в записи"}
    co = _grey_coeffs(case)
    T, G, p = f["T"], f["G"], f["p"]
    Wm = sum(f["Y"][sp] / ctx["spdb"][sp]["W"] for sp in f["Y"])
    a = np.zeros_like(T)
    for sp, cc in co.items():
        if sp not in f["Y"]:
            continue
        X = (f["Y"][sp] / ctx["spdb"][sp]["W"]) / Wm
        x = 1.0 / T if cc["inv"] else T
        poly = sum(cj * x ** j for j, cj in enumerate(cc["c"]))
        a += X * (p / 101325.0) * poly
    V = ctx["geo"]["cell_volumes"]
    loss_wedge = float(np.sum(a * (4.0 * SIGMA * T ** 4 - G) * V))
    w = S.wedge_angle(ctx["mesh"]["points"])
    per = w.get("full_burner_per_wedge")
    mdot = ((c.get("health") or {}).get("inlet_mass_flow_full_burner_kg_s") or {}).get("inletCH4")
    ych4 = ctx["streams"]["fuel"].get("CH4")
    if not per or not mdot or not ych4:
        return {"status": "нет расхода топлива или угла клина", "loss_W_wedge": _r6(loss_wedge)}
    loss = loss_wedge * per
    fr = loss / (mdot * ych4 * LHV_CH4)
    return {"Frad_estimate": _r6(fr), "Frad_exp_TNF": FRAD_EXP, "radiated_W_full_burner": _r6(loss),
            "fuel_kg_s": _r6(mdot), "Y_CH4_fuel": _r6(ych4), "LHV_J_kg": LHV_CH4, "species_with_absorption": sorted(co),
            "note": "оценка (без ворот): P1, серые средние коэффициенты кейса; LHV справочно"}


def _ycnd(tnf_dir: Path, station: int):
    zp = Path(tnf_dir) / S.TNF_ZIP_NAME
    name = f"{S.TNF_MEMBER_DIR}D{station}.Ycnd"
    lines = zipfile.ZipFile(zp).read(name).decode("latin-1").splitlines()
    hdr = next(i for i, ln in enumerate(lines) if "Fmass" in ln.split())
    cols = lines[hdr].split()
    rows = []
    for ln in lines[hdr + 1:]:
        p = ln.split()
        if len(p) >= len(cols):
            try:
                rows.append([float(x) for x in p[:len(cols)]])
            except ValueError:
                pass
    a = np.array(rows)
    return {cn: a[:, i] for i, cn in enumerate(cols)}


def tf_decomposition(ctx, f, exp, tnf_dir: Path) -> dict:
    """ошибка T по радиусу (z/D 15/30/45): от поля F (условная T|F эксперимента при F расчёта и при F эксперимента) и
    от связи T|F (T расчёта минус T|F эксперимента при F расчёта); нижняя граница замыкания «T при среднем F»"""
    fs = S.FieldSampler(ctx["rz"], ctx["boxes"], {"T": f["T"], "F": f["F"]}, ctx["zlim"])
    out = {}
    for st in (15, 30, 45):
        try:
            cnd = _ycnd(tnf_dir, st)
        except (OSError, KeyError, StopIteration) as ex:
            out[str(st)] = {"error": f"{type(ex).__name__}: {ex}"}
            continue
        Fe = np.r_[0.0, cnd["Fmass"], 1.0]
        Te = np.r_[291.0, cnd["Tray"], 294.0]
        o = np.argsort(Fe)
        Fe, Te = Fe[o], Te[o]
        t = exp[st]
        r = np.abs(t["r/d"]) * ctx["D"]
        z = np.full_like(r, st * ctx["D"])
        Tm, Fm = fs.linear("T", r, z), fs.linear("F", r, z)
        Tx, Fx = t[S.EXP_COL["T"]], t[S.EXP_COL["F"]]
        ok = np.isfinite(Tm) & np.isfinite(Fm)
        TlM, TlX = np.interp(Fm[ok], Fe, Te), np.interp(Fx[ok], Fe, Te)
        rms = lambda v: _r6(float(np.sqrt(np.mean(v ** 2))))  # noqa: E731
        out[str(st)] = {"rms_total_K": rms(Tm[ok] - Tx[ok]), "rms_from_F_field_K": rms(TlM - TlX),
                        "rms_from_T_given_F_K": rms(Tm[ok] - TlM), "floor_T_at_mean_F_K": rms(TlX - Tx[ok]),
                        "points": int(ok.sum())}
    return out


def diagnostics3(case: Path, c: dict, exp: dict, tnf_dir: Path) -> dict:
    out = {}
    try:
        ctx = _case_context(case)
    except (OSError, ValueError, KeyError, S.FoamParseError) as ex:
        return {"error": f"{type(ex).__name__}: {ex}"}
    vs = c.get("verdict_stability") or {}
    times = (vs.get("items_deviation_pass_by_time") or {}).get("times") or []
    for name, fn in (("L_st_by_write", lambda: L_st_by_write(case, ctx, exp, times)),):
        try:
            out[name] = fn()
        except (OSError, ValueError, KeyError, S.FoamParseError) as ex:
            out[name] = {"error": f"{type(ex).__name__}: {ex}"}
    last = S.latest_time_dir(case)
    try:
        f = _fields(ctx, last, ("T", "U", "k", "G", "p"))
    except (OSError, ValueError, KeyError, S.FoamParseError) as ex:
        out["fields_error"] = f"{type(ex).__name__}: {ex}"
        return out
    jobs = (("axis_peak", lambda: axis_peak(S.FieldSampler(ctx["rz"], ctx["boxes"], {"T": f["T"]}, ctx["zlim"]), exp,
                                           ctx["D"])),
            ("ldv_radial", lambda: ldv_radial(ctx, f, tnf_dir)),
            ("Frad", lambda: frad_estimate(case, ctx, f, c)),
            ("T_given_F_decomposition", lambda: tf_decomposition(ctx, f, exp, tnf_dir)))
    for name, fn in jobs:
        try:
            out[name] = fn()
        except (OSError, ValueError, KeyError, IndexError, S.FoamParseError) as ex:
            out[name] = {"error": f"{type(ex).__name__}: {ex}"}
    return out


# ============================================================================== отбор (волна A)
def _short(key: str) -> str:
    return str(key).split("/")[-1]


def _by_role(cases: dict, plan_doc: dict) -> dict:
    names = {_short(k): c for k, c in cases.items()}
    out = {}
    for p in ((plan_doc or {}).get("plan") or {}).get("cases") or []:
        if p.get("role"):
            out[p["role"]] = dict(plan=p, case=names.get(p["case"]), name=p["case"])
    return out


def _no(reason: str, **kw) -> dict:
    return {"usable": False, "reason": reason, **kw}


def case_metrics(c: dict | None, rule: dict, plan_case: dict | None = None) -> dict:
    """средние по трём последним записям и установившийся ли кейс (правило screen_rule а-б). Годен только кейс, у
    которого постановка как заявлена (variant_check.ok), заявленное равно плану, а три последние записи - записи правила
    (end_time плана - 1000, - 500, end_time): остановленный по сроку кейс не становится точкой отбора"""
    if not c or c.get("status") != "есть результаты":
        return _no("нет результатов")
    pc = plan_case or {}
    v = c.get("variant") or {}
    vc = c.get("variant_check") or {}
    rc = ((c.get("solver_health") or {}).get("flags") or {}).get("run_complete")
    if vc.get("ok") is not True:
        why = "; ".join(vc.get("mismatches") or []) or vc.get("note") or f"ok = {vc.get('ok')!r}"
        return _no(f"постановка не как заявлена (variant_check): {why}", run_complete=rc)
    diff = [f"{k}: план {pc[k]!r}, _variant.json {v.get(k)!r}" for k in PLAN_MATCH_KEYS if k in pc and pc[k] != v.get(k)]
    if diff:
        return _no("заявленное не равно плану: " + "; ".join(diff), run_complete=rc)
    vs = c.get("verdict_stability") or {}
    by = vs.get("items_deviation_pass_by_time") or {}
    times = by.get("times") or []
    n = int(rule["writes_averaged"])
    if len(times) < n:
        return _no(f"записей с химией {len(times)} < {n}", run_complete=rc)
    end_p, end_v = pc.get("end_time"), (v.get("times") or {}).get("end")
    if end_p is not None and end_v is not None and float(end_p) != float(end_v):
        return _no(f"конец счёта: план {float(end_p):g}, _variant.json {float(end_v):g}", run_complete=rc)
    end = end_p if end_p is not None else end_v
    step = rule.get("writes_step")
    if end is None or not step:
        return _no("конец счёта (end_time плана, times.end) или шаг записей правила не определён", run_complete=rc)
    want = [float(end) - (n - 1 - i) * float(step) for i in range(n)]
    got = [float(t) for t in times[-n:]]
    if any(abs(a - b) > 1e-6 for a, b in zip(got, want)):
        return _no(f"последние записи {', '.join(f'{t:g}' for t in got)} - не записи правила "
                   f"{', '.join(f'{t:g}' for t in want)}: счёт не дошёл до конца (срок, сбой)", times=got,
                   writes_required=want, run_complete=rc)
    thr = {f"{r['id']}: {it['what']}": it.get("threshold") for r in c.get("criteria", []) for it in r["items"]}
    raw, frac = {}, {}
    for key, rows in by.items():
        if key == "times":
            continue
        d = [r[0] for r in rows[-n:]]
        t = thr.get(key)
        if any(x is None for x in d) or not t:
            continue
        if key.startswith(("CO_max: ", NO_PREFIX)):
            if any(x <= 0 for x in d):
                continue
            lg = [math.log(x) for x in d]
            raw[key] = sum(lg) / n
            frac[key] = [abs(x) / math.log(t) for x in lg]
        else:
            raw[key] = sum(d) / n
            frac[key] = [abs(x) / t for x in d]
    lst = ((c.get("v3") or {}).get("L_st_by_write")) or []
    L = [r.get("L_st_over_D") for r in lst][-n:] if isinstance(lst, list) else []
    if len(L) < n or any(x is None for x in L):
        return _no("L_st по записям не определена", run_complete=rc)
    tf = [k for k in frac if k.startswith(TF_PREFIX)]
    drift_tf = max((abs(frac[k][-1] - frac[k][0]) for k in tf), default=None)
    drift_L = abs(L[-1] - L[0])
    settled = (drift_tf is not None and drift_tf <= rule["settle_tf_of_threshold"]
               and drift_L <= rule["settle_L_st_D"])
    L_exp = lst[-1].get("L_st_over_D_exp")
    return {"usable": bool(settled), "settled": bool(settled), "reason": None if settled else "не установилось",
            "job": c.get("job"), "latest_time": c.get("latest_time"), "times": got, "writes_required": want,
            "run_complete": rc, "drift_tf_of_threshold": _r6(drift_tf), "drift_L_st_D": _r6(drift_L),
            "L_st": _r6(sum(L) / n), "L_st_exp": L_exp, "raw_mean": {k: _r6(v) for k, v in raw.items()},
            "frac_mean": {k: _r6(sum(v) / n) for k, v in frac.items()}, "thresholds": {k: thr[k] for k in raw}}


def _frac_from_raw(key: str, raw: float, thr: float) -> float:
    if key.startswith(("CO_max: ", NO_PREFIX)):
        return abs(raw) / math.log(thr)
    return abs(raw) / thr


def _interp_at(xs, ys, x):
    """кусочно-линейно по точкам (xs по возрастанию), за краями - по крайнему отрезку"""
    if len(xs) == 1:
        return ys[0]
    i = 0
    while i < len(xs) - 2 and x > xs[i + 1]:
        i += 1
    t = (x - xs[i]) / (xs[i + 1] - xs[i])
    return ys[i] + t * (ys[i + 1] - ys[i])


def family_prediction(ms: list, L_exp: float, rule: dict) -> dict:
    """C1* по L_st(C1) = L_exp; пункты в C1* (T, F - линейно, CO, NO - по логарифму: raw_mean уже логарифм)"""
    pts = sorted((m["C1"], m) for m in ms)
    c1s = [p[0] for p in pts]
    Ls = [p[1]["L_st"] for p in pts]
    c1_star = None
    for i in range(len(pts) - 1):
        a, b = Ls[i] - L_exp, Ls[i + 1] - L_exp
        if a == 0:
            c1_star = c1s[i]
            break
        if a * b <= 0 and Ls[i + 1] != Ls[i]:
            c1_star = c1s[i] + (L_exp - Ls[i]) * (c1s[i + 1] - c1s[i]) / (Ls[i + 1] - Ls[i])
            break
    extrap = None
    if c1_star is None and Ls[-1] == L_exp:
        c1_star = c1s[-1]
    if c1_star is None:
        j = 0 if abs(Ls[0] - L_exp) < abs(Ls[-1] - L_exp) else len(pts) - 2
        if Ls[j + 1] == Ls[j]:
            return {"ok": False, "reason": "L_st не меняется с C1 - C1* не определён"}
        c1_star = c1s[j] + (L_exp - Ls[j]) * (c1s[j + 1] - c1s[j]) / (Ls[j + 1] - Ls[j])
        edge = min(c1s, key=lambda x: abs(x - c1_star))
        extrap = c1_star - edge
        if abs(extrap) > rule["extrapolation_C1"] + 1e-12:
            return {"ok": False, "C1_star": _r6(c1_star), "extrapolation": _r6(extrap),
                    "reason": f"C1* {c1_star:.4f} дальше ±{rule['extrapolation_C1']} от крайней точки {edge:g}"}
    keys = set.intersection(*[set(m["raw_mean"]) for _, m in pts])
    pred_raw = {k: _interp_at(c1s, [m["raw_mean"][k] for _, m in pts], c1_star) for k in keys}
    thr = pts[0][1]["thresholds"]
    pred = {k: _frac_from_raw(k, v, thr[k]) for k, v in pred_raw.items()}
    return _summarise(pred, pred_raw, c1_star, extrap, rule)


def _summarise(pred: dict, pred_raw: dict, c1_star, extrap, rule) -> dict:
    tf = {k: v for k, v in pred.items() if k.startswith(TF_PREFIX)}
    sel = dict(tf)
    if AXIS_T_KEY in pred:
        sel[AXIS_T_KEY] = pred[AXIS_T_KEY]
    worst = max(sel.values()) if sel else None
    no = {k: math.exp(v) for k, v in pred_raw.items() if k.startswith(NO_PREFIX)}
    co = {k: math.exp(v) for k, v in pred_raw.items() if k.startswith("CO_max: ")}
    return {"ok": worst is not None, "C1_star": _r6(c1_star), "extrapolation": _r6(extrap),
            "prediction_max_of_threshold": _r6(worst), "items_in_prediction": sorted(sel),
            "predicted_of_threshold": {k: _r6(v) for k, v in sorted(pred.items())},
            "CO_predicted_ratio_report_only": {k: _r6(v) for k, v in co.items()},
            "NO_predicted_ratio": {k: _r6(v) for k, v in no.items()},
            "NO_ok": bool(no) and all(v <= rule["NO_max_ratio"] + 1e-12 for v in no.values())}


def _item_deltas(a: dict, b: dict) -> dict:
    fa, fb = a.get("frac_mean") or a.get("deviation_of_threshold") or {}, b.get("frac_mean") or b.get(
        "deviation_of_threshold") or {}
    d = {k: _r6(fa[k] - fb[k]) for k in sorted(set(fa) & set(fb)) if fa[k] is not None and fb[k] is not None}
    big = max(d.items(), key=lambda kv: abs(kv[1])) if d else None
    return {"delta_of_threshold": d, "largest": {"item": big[0], "delta": big[1]} if big else None}


def _v2_case(name: str) -> dict | None:
    for p in sorted(glob.glob(str(HERE / "calib_aws" / "*" / "sandiaD_check_results.json"))):
        try:
            d = json.load(open(p, encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if (d.get("plan") or {}).get("file") == V2_PLAN_REL and name in (d.get("cases") or {}):
            return {"file": rel(p), **d["cases"][name]}
    return None


def screen_decision(cases: dict, plan_doc: dict) -> dict:
    """правило останова после волны A (jobs_calib_v3a.json -> screen_rule) -> sandiaD_screen/1"""
    rule = dict(SCREEN_RULE_DEFAULT, **((plan_doc or {}).get("screen_rule") or {}))
    roles = _by_role(cases, plan_doc)
    met = {}
    for role, r in sorted(roles.items()):
        m = case_metrics(r["case"], rule, r["plan"])
        m.update(case=r["name"], turb=r["plan"].get("turb"), C1=r["plan"].get("C1"), mesh=r["plan"].get("mesh"))
        met[role] = m
    L_exp = next((m["L_st_exp"] for m in met.values() if m.get("L_st_exp") is not None), None)
    fam = {}
    for f, rl in rule["families"].items():
        ms = [met[x] for x in rl if x in met and met[x].get("usable")]
        if len(ms) < 2:
            fam[f] = {"ok": False, "roles": rl, "usable": [x for x in rl if met.get(x, {}).get("usable")],
                      "reason": "меньше двух установившихся кейсов - C1* не интерполируется"}
            continue
        fam[f] = {"roles": rl, **family_prediction(ms, L_exp, rule)}
    for f, rl in rule["single"].items():
        m = met.get(rl[0]) or {}
        if not m.get("usable"):
            fam[f] = {"ok": False, "roles": rl, "reason": m.get("reason") or "нет кейса"}
        elif L_exp is None or abs(m["L_st"] - L_exp) > rule["single_L_st_window_D"] + 1e-12:
            fam[f] = {"ok": False, "roles": rl, "L_st": m["L_st"],
                      "reason": f"|L_st - {L_exp}| > {rule['single_L_st_window_D']} D"}
        else:
            raw = m["raw_mean"]
            pred = {k: _frac_from_raw(k, v, m["thresholds"][k]) for k, v in raw.items()}
            fam[f] = {"roles": rl, **_summarise(pred, raw, None, None, rule)}
    ok = sorted(((v["prediction_max_of_threshold"], f) for f, v in fam.items() if v.get("ok")))
    out = {"schema": SCREEN_SCHEMA, "rule": rule, "L_st_exp": L_exp, "cases": met, "families": fam,
           "M_star": ok[0][1] if ok else None, "second_family": ok[1][1] if len(ok) > 1 else None,
           "generated_utc": _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}
    owner = []
    if not ok:
        out.update(decision="stop_v4", B6=False, reason="ни одно семейство не дало предсказания (нет установившихся "
                                                        "кейсов или C1* вне диапазона)")
        owner.append("v4 (presumed-PDF/flamelet)")
    else:
        best = fam[out["M_star"]]
        out["prediction_M_star"] = best["prediction_max_of_threshold"]
        if best["prediction_max_of_threshold"] > rule["go_max_of_threshold"] + 1e-12:
            out.update(decision="stop_v4", B6=False,
                       reason=f"максимум(M*) {best['prediction_max_of_threshold']:.3g} > {rule['go_max_of_threshold']}")
            owner.append("v4 (presumed-PDF/flamelet)")
        elif best["NO_ok"]:
            out.update(decision="go", B6=False, reason="максимум(M*) в пределах, NO ≤ 2 на всех станциях")
        else:
            a, b = (met.get(x) or {} for x in rule["B6_compare"])
            lever = None
            if a.get("usable") and b.get("usable"):
                no_a = max((math.exp(v) for k, v in a["raw_mean"].items() if k.startswith(NO_PREFIX)), default=None)
                no_b = max((math.exp(v) for k, v in b["raw_mean"].items() if k.startswith(NO_PREFIX)), default=None)
                tfw = max((a["frac_mean"][k] - b["frac_mean"][k] for k in a["frac_mean"]
                           if k.startswith(TF_PREFIX) and k in b["frac_mean"]), default=None)
                drop = (no_b - no_a) / no_b if no_a and no_b else None
                lever = {"NO_max_" + rule["B6_compare"][0]: _r6(no_a), "NO_max_" + rule["B6_compare"][1]: _r6(no_b),
                         "NO_drop": _r6(drop), "TF_worsen_max": _r6(tfw),
                         "ok": bool(drop is not None and tfw is not None and drop >= rule["B6_NO_drop"] - 1e-12
                                    and tfw <= rule["B6_TF_worsen"] + 1e-12)}
            out["B6_lever"] = lever
            if lever and lever["ok"]:
                out.update(decision="go", B6=True, reason="NO > 2, но EDC v1981 снижает NO на ≥ 15 % без ухудшения "
                                                          "T и F больше 0,1: B6 = M* с EDC v1981")
            else:
                out.update(decision="stop_NO", B6=False,
                           reason="предсказанное NO > 2 и рычага EDC v1981 нет: B не запускается до ответа владельца")
                owner.append("NO ×2 (вопрос владельцу о NO)")
    rep = {}
    for what, (x, y) in rule["report_only"].items():
        a = met.get(x) if not x.startswith("v2:") else None
        if y.startswith("v2:"):
            v2 = _v2_case(y[3:])
            if a and a.get("usable") and v2:
                rep[what] = {"compare": [x, y], "v2_file": v2["file"], **_item_deltas(a, v2)}
            else:
                rep[what] = {"compare": [x, y], "status": "нет данных"}
            continue
        b = met.get(y)
        rep[what] = ({"compare": [x, y], **_item_deltas(a, b)} if a and b and a.get("usable") and b.get("usable")
                     else {"compare": [x, y], "status": "нет данных"})
    pil = rep.get("pilot") or {}
    if pil.get("largest") and abs(pil["largest"]["delta"]) > rule["pilot_shift_question"]:
        owner.append("спецификация пилота: сдвиг пункта больше 0,3 порога")
    out["report_only"] = rep
    out["owner_questions_triggered"] = owner
    if out.get("decision") == "go":
        out["wave_B"] = wave_b_cases(out, met, roles, rule)
    return out


def _c1s(x) -> str:
    return f"{round(float(x), 3):g}"


def wave_b_cases(dec: dict, met: dict, roles: dict, rule: dict) -> list:
    """кейсы волны B из решения: B1 (M*, C1*), B2/B3 (C1* ∓ 0,015), B4 (второе семейство), B5 (m4g, tdac 6000 от поля
    m3g), B6 (EDC v1981, только по правилу д); начальные поля - кейс A того же семейства с ближайшим C1"""
    fam = dec["families"]
    rows = []

    def nearest_a(f, c1):
        rl = rule["families"].get(f) or rule["single"].get(f) or []
        cands = [(abs((met[x]["C1"] or 0) - (c1 or 0)), x) for x in rl if met.get(x, {}).get("usable")]
        if not cands:
            return None
        r = min(cands)[1]
        return {"role": r, "case": met[r]["case"], "job": met[r].get("job"), "latest_time": met[r].get("latest_time")}

    def add(role, f, c1, mesh="m3g", edc="v2005", stages="tdac,tight", hot_a=4000, init="case"):
        rows.append(dict(role=role, family=f, turb=TURB[f], C1=None if c1 is None else float(_c1s(c1)), mesh=mesh,
                         edc=edc, stages=stages, hot_a=hot_a, hot_b=1500 if "tight" in stages else 0, init=init,
                         init_from=nearest_a(f, c1)))
    m = dec["M_star"]
    c1 = fam[m].get("C1_star")
    add("B1", m, c1)
    if c1 is not None:
        add("B2", m, c1 - rule["B_C1_fork"])
        add("B3", m, c1 + rule["B_C1_fork"])
    if dec.get("second_family"):
        add("B4", dec["second_family"], fam[dec["second_family"]].get("C1_star"))
    add("B5", m, c1, mesh="m4g", stages="tdac", hot_a=6000, init="map")
    if dec.get("B6"):
        add("B6", m, c1, edc="v1981")
    return rows


# ============================================================================== вердикт v3 (волна B)
def _tdac_name(n: str) -> str:
    return n.replace("_tight_", "_tdac_")


def mesh_gate(cases: dict, plan_doc: dict) -> dict:
    """B5 (m4g) против B1 (m3g) в конце стадии tdac: |ΔL_st| ≤ 1,5 D, |Δотклонение| ≤ 0,25 порога по пунктам T и F"""
    g = dict(MESH_GATE_DEFAULT, **((plan_doc or {}).get("mesh_gate") or {}))
    roles = _by_role(cases, plan_doc)
    names = {_short(k): c for k, c in cases.items()}
    a_role, b_role = g["compare"]
    if a_role not in roles or b_role not in roles:
        return {"ok": False, "rule": g, "reason": f"в плане нет {a_role} или {b_role}"}
    na, nb = _tdac_name(roles[a_role]["name"]), _tdac_name(roles[b_role]["name"])
    ca, cb = names.get(na), names.get(nb)
    if not ca or not cb or ca.get("status") != "есть результаты" or cb.get("status") != "есть результаты":
        return {"ok": False, "rule": g, "cases": [na, nb], "reason": "нет результатов стадии tdac B5 или B1"}

    def lst(c):
        r = ((c.get("v3") or {}).get("L_st_by_write")) or []
        return r[-1].get("L_st_over_D") if isinstance(r, list) and r else None
    La, Lb = lst(ca), lst(cb)
    da, db = ca.get("deviation_of_threshold") or {}, cb.get("deviation_of_threshold") or {}
    tf = sorted(k for k in set(da) & set(db) if k.startswith(TF_PREFIX))
    dd = {k: _r6(da[k] - db[k]) for k in tf}
    worst = max((abs(v) for v in dd.values()), default=None)
    dL = None if La is None or Lb is None else La - Lb
    ok = (dL is not None and abs(dL) <= g["dL_st_D"] + 1e-12 and worst is not None and len(tf) == 6
          and worst <= g["d_dev_of_threshold"] + 1e-12)
    return {"ok": bool(ok), "rule": g, "cases": [na, nb], "L_st_over_D": [_r6(La), _r6(Lb)], "dL_st_D": _r6(dL),
            "d_dev_of_threshold": dd, "max_abs_d_dev": _r6(worst),
            "reason": None if ok else "ворота сетки не пройдены (или не определены)"}


def package_verdict3(cases: dict, plan_doc: dict, mg: dict) -> dict:
    """L1 разрешён: хотя бы один из B1-B4/B6 «проходит» (sandiaD_check.package_verdict по ним) и ворота сетки в норме"""
    roles = _by_role(cases, plan_doc)
    cand = {roles[r]["name"] for r in ("B1", "B2", "B3", "B4", "B6") if r in roles}
    sub = {k: c for k, c in cases.items() if _short(k) in cand}
    pv = S.package_verdict(sub) if sub else {"verdict": S.VERDICT_UNDEF, "L1_allowed": False, "case_for_L1": None,
                                             "C1_for_L1": None, "passing_cases": []}
    out = dict(pv, candidates=sorted(cand), mesh_gate_ok=bool(mg.get("ok")))
    if pv.get("L1_allowed") and not mg.get("ok"):
        out.update(verdict="L1 не разрешён", L1_allowed=False, case_for_L1=None, C1_for_L1=None,
                   reason="mesh_gate: " + str(mg.get("reason")))
    return out


# ============================================================================== счёт
def wedge_decision(plan_doc: dict | None) -> bool:
    """owner_decisions.wedge_normal_excluded плана: true - исключать нормаль клина, false или нет плана - правило v2;
    план v3b (вердикт) без решения (null) - отказ: вопрос владельцу 3, без ответа волна B только повторит провал v2"""
    w = ((plan_doc or {}).get("owner_decisions") or {}).get("wedge_normal_excluded")
    if (plan_doc or {}).get("stage") == "v3b" and w not in (True, False):
        raise SystemExit("план v3b без решения владельца по вопросу 3 (README камеры, «Калибровка v3»): "
                         "owner_decisions.wedge_normal_excluded должно быть true или false "
                         "(make_jobs_l123.py --only calib_v3b --wedge-decision exclude|keep)")
    return w is True


def run3(run_dirs, jobs: Path, tnf_dir: Path, out: Path, cases=None, plan: Path | None = None) -> dict:
    global WEDGE_EXCLUDE
    run_dirs = [Path(r) for r in ([run_dirs] if isinstance(run_dirs, (str, Path)) else run_dirs)]
    plan_doc = json.loads(plan.read_text(encoding="utf-8")) if plan else None
    stage = (plan_doc or {}).get("stage")
    jd = json.loads(Path(jobs).read_text(encoding="utf-8"))
    core = S.criteria_core_sha256(jd["criteria"]["sandiaD"])
    if core != CRITERIA_CORE_SHA256:
        raise SystemExit(f"суть критериев {jobs} ({core[:12]}…) не равна закреплённой {CRITERIA_CORE_SHA256[:12]}…")
    if plan_doc and ((plan_doc.get("criteria_ref") or {}).get("sha256_core_stations_pass_if_then") != core):
        raise SystemExit("criteria_ref плана не та суть критериев")
    WEDGE_EXCLUDE = wedge_decision(plan_doc)
    tmp = out.with_name(out.name + ".v2tmp")
    try:
        with v3_globals():
            res = S.run(run_dirs, Path(jobs), Path(tnf_dir), tmp, cases=cases, plan=plan)
            found, _, _ = S.discover_cases(run_dirs, cases)
    finally:
        WEDGE_EXCLUDE = False
        if tmp.exists():
            tmp.unlink()
    paths = {k: p for k, p, _ in found}
    crit = S.parse_criteria(jd["criteria"]["sandiaD"])
    tnf = S.load_tnf(Path(tnf_dir), crit["stations"])
    res["schema"] = SCHEMA3
    res["stage"] = stage
    res["code3"] = {"path": rel(__file__), "sha256": _sha(__file__)}
    res["checker_v2"] = {"path": rel(S.__file__), "sha256": S.code_hash(), "pinned": CHECKER_V2_SHA256,
                         "same_as_v2_verdict": S.code_hash() == CHECKER_V2_SHA256}
    res["owner_decisions"] = (plan_doc or {}).get("owner_decisions") or {}
    if tnf.get("ok"):
        for k, c in res["cases"].items():
            if c.get("status") == "есть результаты" and k in paths:
                c["v3"] = diagnostics3(paths[k], c, tnf["tables"], Path(tnf_dir))
    pk = res["package"]
    if stage == "v3a":
        scr = screen_decision(res["cases"], plan_doc)
        scr["plan"] = {"file": rel(plan), "sha256": _sha(plan)}
        scr["run_dirs"] = res.get("run_dirs")
        (run_dirs[0] / SCREEN_NAME).write_text(json.dumps(scr, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
        res["screen"] = {"file": rel(run_dirs[0] / SCREEN_NAME), "decision": scr.get("decision"),
                         "M_star": scr.get("M_star"), "reason": scr.get("reason")}
        pk["package_v2_rule"] = {k: pk.get(k) for k in ("verdict", "L1_allowed", "case_for_L1")}
        pk.update(verdict="L1 не разрешён", L1_allowed=False, case_for_L1=None, C1_for_L1=None,
                  reason="волна A - отбор: L1 решает вердикт плана v3b")
    elif stage == "v3b":
        mg = mesh_gate(res["cases"], plan_doc)
        pv = package_verdict3(res["cases"], plan_doc, mg)
        for k in ("variant_for_L1", "L1_template", "L1_changes_needed", "L1_ready_as_configured", "then", "reason",
                  "passing_not_eligible_isat", "cases_without_data"):
            pk.pop(k, None)
        pk.update(pv)
        pk["mesh_gate"] = mg
        pk["rule"] = ("v3: L1 разрешён, если хотя бы один из B1-B4/B6 проходит все критерии и ворота здоровья v2, ни "
                      "один его пункт не в допуске ISAT, и ворота сетки (B5 m4g против B1 m3g) в норме")
        kk = pk.get("case_for_L1")
        if kk:
            v = res["cases"][kk].get("variant") or {}
            pk["variant_for_L1"] = {f: v.get(f) for f in (*FACTORS3, "init")}
            tpl = l1_template3()
            pk["L1_template"] = tpl
            pk["L1_changes_needed"] = l1_changes3(pk["variant_for_L1"], tpl)
            pk["L1_ready_as_configured"] = not pk["L1_changes_needed"]
        else:
            pk["then"] = jd["criteria"]["sandiaD"].get("then")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    return res


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run-dir", type=Path, action="append", default=None, help="каталог прогона; можно несколько")
    ap.add_argument("--case", type=Path, action="append", default=None, help="каталог кейса поштучно")
    ap.add_argument("--plan", type=Path, default=None, help="jobs_calib_v3a.json (отбор) или jobs_calib_v3b.json")
    ap.add_argument("--jobs", type=Path, default=S.JOBS_DEFAULT, help="criteria.sandiaD (jobs_calib.json)")
    ap.add_argument("--tnf-dir", type=Path, default=S.TNF_DIR_DEFAULT)
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args(argv)
    run_dirs = a.run_dir or []
    if not run_dirs and not a.case:
        ap.error("нужен --run-dir или --case")
    if not run_dirs and a.out is None:
        ap.error("--case без --run-dir: задать --out")
    out = a.out or (run_dirs[0] / RESULTS_NAME)
    res = run3(run_dirs, a.jobs, a.tnf_dir, out, cases=a.case, plan=a.plan)
    pk = res.get("package") or {}
    print(f"Sandia D v3 ({res.get('stage') or 'без плана'}): кейсов {len(res.get('cases') or {})}; пакет - "
          f"{pk.get('verdict')}" + (f"; отбор - {res['screen']['decision']} (M* {res['screen']['M_star']})"
                                     if res.get("screen") else ""))
    print(f"-> {rel(out)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
