"""Тесты калибровки v3 Sandia D (README камеры, «Калибровка v3»): сетки cfd/sandiaD_mesh.py, вход cfd/sandiaD_inlet.py,
шаблон v3 cfd/calib_sandiaD.sh --calib v3 и цепочка cfd/calib_v3_chain.sh - без OpenFOAM: утилиты заменены заглушками
test_calib_sandiaD_sh.py (FIXTURE), шаблон - копия учебника из репозитория (каталог fdab).
Главное: настройки v3 доходят до словарей кейса (второй способ - чтение файлов, а не только readback сценария), а при
ключах v2 вывод тот же, что у сценария коммита 5a048ee (золотой тест --setup-only).
Проба 2 («Проба 2»): запись поправки Pope по CodedFvSource.C v2512 (cfd/sandiaD_pope.py; sandiaD_inlet.py закреплён
sha256 в файлах задач L1 и не меняется), ключи --isat-tau-width / --frozen / --diag, план
make_jobs_l123.pkg_calib_v3_probe2 (ставка - сводка c5d5; нет сводки - skip «сводки c5d5 нет») и разбор
sandiaD_probe_digest.py на придуманных журналах (FIXTURE).
"""
import gzip
import json
import os
import re
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
CFD = HERE / "cfd"
SH = CFD / "calib_sandiaD.sh"
CHAIN3 = CFD / "calib_v3_chain.sh"
TUTORIAL = HERE / "calib_aws" / "20261203T221510Z-fdab" / "calib-sandiaD" / "SandiaD_C1_1.6"
GOLDEN_COMMIT = "5a048ee"
sys.path[:0] = [str(HERE), str(CFD)]
import sandiaD_inlet as INL  # noqa: E402
import sandiaD_mesh as M  # noqa: E402
import sandiaD_pope as POPE  # noqa: E402
import sandiaD_probe_digest as DG  # noqa: E402
import test_calib_sandiaD_sh as T  # noqa: E402

pytestmark = pytest.mark.skipif(shutil.which("bash") is None, reason="нет bash")


# ----------------------------------------------------------------------------------------------- сетки и вход
def test_mesh_cells_and_grading():
    s = {m: M.spec(m) for m in M.MESHES}
    assert s["m3g"]["cells"] == (16 + 2 + 14 + 48) * 320 == 25600
    assert s["m2p"]["n_r"] == dict(jet=10, lip=2, pilot=10, coflow=120) and s["m2p"]["cells"] == 142 * 169
    assert 142 * 140 == 19880                                   # m2 v2 при z > 0 - проект v3
    assert s["m4g"]["cells"] == (23 + 3 + 20 + 68) * 453 == 51642
    assert s["m3g"]["dz_first_last_mm"][0] == pytest.approx(0.3, abs=1e-9)
    for m in M.MESHES:                                          # длины по радиусу и по оси сходятся с радиусами
        assert s[m]["length_mm"] == 650.0
        fc = M.face_centres_r(m)
        assert fc["inletCH4"][-1][1] == pytest.approx(M.R_JET, abs=1e-9)
        assert fc["inletPilot"][0][0] == M.R_LIP and fc["inletPilot"][-1][1] == pytest.approx(M.R_PILOT, abs=1e-9)
    d = M.block_mesh_dict("m3g")
    assert "(16 1 320)" in d and "(48 1 320)" in d and "mergeType points" in d and "scale   0.001" in d


def test_inlet_profile_means_and_sha():
    if not (INL.TNF_DIR / INL.LDV_ZIP).exists():
        pytest.skip("нет TUD_LDV_DEF.zip")
    ex = INL.load_exit()
    assert ex["sha256"] == INL.EXIT_SHA256
    pr = INL.profiles(ex)
    jet = INL.means(pr["inletCH4"], 0.0, M.R_JET / 1000.0, M.face_centres_r("m3g")["inletCH4"])
    pil = INL.means(pr["inletPilot"], M.R_LIP / 1000.0, M.R_PILOT / 1000.0, M.face_centres_r("m3g")["inletPilot"])
    # проект v3: средние 51,2 и 13,6 м/с (оценка) - интеграл профиля LDV рядом, но не ворота
    assert abs(jet["U_mean_continuous"] - INL.DESIGN_MEANS["jet"]) < 1.0
    assert abs(pil["U_mean_continuous"] - INL.DESIGN_MEANS["pilot"]) < 0.5
    assert round(jet["U_mean_faces"], 2) == 51.64 and round(pil["U_mean_faces"], 2) == 13.59


def test_inlet_k_formula_FIXTURE():
    """k = (u'u' + 2 v'v')/2 (w'w' = v'v'); строка-разделитель у стенки пропускается, кромки патчей - ноль"""
    rj, rl, rp = M.R_JET / 1000.0, M.R_LIP / 1000.0, M.R_PILOT / 1000.0
    d = INL.D_MM / 1000.0
    rows = [(0.0, 50.0, 4.0, 0.3, 1.0, 0.1), (0.5 * rj / d, 40.0, 9.0, 0.0, 3.0, 0.0), (0.4, 0.0, 0.0, 0.0, 0.0, 0.0),
            (0.5 * (rl + rp) / d, 12.0, 2.0, 0.0, 0.5, 0.0)]                                         # FIXTURE
    pr = INL.profiles(dict(rows=rows))
    assert pr["inletCH4"] == [(0.0, 50.0, 3.0), (pytest.approx(0.5 * rj), 40.0, 7.5), (rj, 0.0, 0.0)]
    assert pr["inletPilot"] == [(rl, 0.0, 0.0), (pytest.approx(0.5 * (rl + rp)), 12.0, 1.5), (rp, 0.0, 0.0)]


# ----------------------------------------------------------------------------------------------- шаблон v3 на заглушках
@pytest.fixture
def stub(tmp_path):
    if not TUTORIAL.is_dir():
        pytest.skip("нет копии учебника fdab")
    b = tmp_path / "FIXTURE_bin"
    b.mkdir()
    for name, src in [("foamDictionary", T.FOAMDICT), ("reactingFoam", T.REACTING), *T.SIMPLE.items()]:
        p = b / name
        p.write_text(src.replace("#!/usr/bin/env python3", "#!" + sys.executable, 1))
        p.chmod(p.stat().st_mode | stat.S_IEXEC)
    env = dict(os.environ, PATH=f"{b}{os.pathsep}{os.environ['PATH']}", CALIB_STOP_POLL_S="1", FIXTURE_STEP_S="0.01",
               FOAM_TUTORIALS="/nonexistent-FIXTURE")
    env.pop("GTU_OUT", None)
    return env, tmp_path / "FIXTURE_out"


def _sh(env, out, *args, script=SH):
    return subprocess.run(["bash", str(script), *map(str, args), "--template", str(TUTORIAL), "--out", str(out)],
                          env=env, capture_output=True, text=True, timeout=300)


def _variant(out, name):
    d = out / name
    return d, json.loads((d / "_variant.json").read_text(encoding="utf-8"))


def _txt(p):
    return re.sub(r"//[^\n]*", "", Path(p).read_text(encoding="utf-8"))


def test_v3_default_kepsilon_lands_in_dicts(stub):
    env, out = stub
    r = _sh(env, out, "--calib", "v3", "--c1", "1.52", "--init", "fdab", "--setup-only")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = _variant(out, "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05")
    assert v["schema"] == "sandiaD_variant/2" and v["mode"] == "v3"
    rb = v["readback"]
    assert (rb["RASModel"], rb["C1"], rb["EDC_version"], rb["maxDeltaT"]) == ("kEpsilon", 1.52, "v2005", 3e-4)
    assert v["mesh"]["cells_expected"] == 25600 and v["mesh"]["spec"]["mesh"] == "m3g"
    assert v["inlet"]["source"]["sha256"] == INL.EXIT_SHA256
    assert v["sample"] == {"centerline_end_m": 0.648, "centerline_points": 650}
    assert "mapFields" in v["init_fields"]["how"] and v["times"]["start"] == 5000
    # второй способ: файлы кейса
    tp = _txt(d / "constant" / "turbulenceProperties")
    assert re.search(r"RASModel\s+kEpsilon\s*;", tp) and re.search(r"kEpsilonCoeffs\s*\{[^}]*C1\s+1\.52\s*;", tp)
    assert re.search(r"maxDeltaT\s+(0\.0003|3e-0?4)\s*;", _txt(d / "system" / "fvSolution"))
    assert "(0.00001 0 0.648); nPoints 650;" in _txt(d / "system" / "sampleDict")
    assert "inletCH4" in _txt(d / "system" / "blockMeshDict") and "650" in _txt(d / "system" / "blockMeshDict")
    s0 = INL.readback(d, "m3g")["readback_0orig"]
    assert s0["U"]["inletCH4"]["type"] == "fixedProfile" and s0["U"]["inletPilot"]["type"] == "fixedProfile"
    assert s0["k"]["inletCH4"]["type"] == "fixedProfile" and s0["U"]["inletCH4"]["profile_points"] >= 5
    assert s0["k"]["inletAir"]["intensity"] == 0.01 and s0["epsilon"]["inletAir"]["mixingLength"] == 0.005
    assert s0["NO"]["inletPilot"]["value"] == INL.PILOT_NO
    assert all(g == dict(type="MarshakRadiationFixedTemperature", Trad=291.0) for g in s0["G"].values())
    assert s0["radiation_hiTcoeffs"]["O2"] == [0.0] * 6 and s0["radiation_hiTcoeffs"]["N2"] == [0.0] * 6
    assert s0["radiation_hiTcoeffs"]["CO2"] != [0.0] * 6
    assert s0["fvOptions"]["popeCorrection"] is False
    assert s0["walls"]["nut"]["wallTube"] != "nutLowReWallFunction"
    rows = (d / "_v3_readback.tsv").read_text(encoding="utf-8").splitlines()
    assert rows and all(len(r.split("\t")) >= 3 for r in rows)


def test_v3_launder_sharma_walls_and_realizable_no_c1(stub):
    env, out = stub
    assert _sh(env, out, "--calib", "v3", "--turb", "LaunderSharmaKE", "--c1", "1.44", "--setup-only").returncode == 0
    d, v = _variant(out, "SandiaD3_LS_C1_1.44_m3g_tdac_EDC05")
    assert v["readback"]["RASModel"] == "LaunderSharmaKE" and v["readback"]["C1"] == 1.44
    assert re.search(r"LaunderSharmaKECoeffs\s*\{[^}]*C1\s+1\.44\s*;", _txt(d / "constant" / "turbulenceProperties"))
    s0 = INL.readback(d, "m3g")["readback_0orig"]
    assert s0["walls"]["nut"] == {"wallTube": "nutLowReWallFunction", "wallOutside": "nutLowReWallFunction"}
    assert s0["walls"]["k"] == s0["walls"]["epsilon"] == {"wallTube": "fixedValue", "wallOutside": "fixedValue"}
    assert re.search(r"wallTube\s*\{[^}]*value\s+uniform\s+1e-10", _txt(d / "0.orig" / "epsilon"))
    assert _sh(env, out, "--calib", "v3", "--turb", "realizableKE", "--setup-only").returncode == 0
    d, v = _variant(out, "SandiaD3_RKE_C1_na_m3g_tdac_EDC05")
    assert v["readback"]["RASModel"] == "realizableKE" and v["readback"]["C1"] is None
    m = re.search(r"realizableKECoeffs\s*\{([^}]*)\}", _txt(d / "constant" / "turbulenceProperties"))
    assert m is None or "C1" not in m.group(1)
    r = _sh(env, out, "--calib", "v3", "--turb", "realizableKE", "--c1", "1.5", "--setup-only")   # FIXTURE: C1 у RKE
    assert r.returncode == 21


def test_v3_pope_v1981_coflow_pilot_m2p(stub):
    env, out = stub
    r = _sh(env, out, "--calib", "v3", "--turb", "kEpsilonPope", "--c1", "1.52", "--edc", "v1981", "--coflow", "v2",
            "--pilot", "bulk", "--mesh", "m2p", "--max-dt", "2e-4", "--setup-only")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = _variant(out, "SandiaD3_kEP_C1_1.52_m2p_tdac_EDC81")
    assert v["readback"]["RASModel"] == "kEpsilon" and v["requested"]["turb"] == "kEpsilonPope"
    assert v["readback"]["EDC_version"] == "v1981" and v["mesh"]["cells_expected"] == 23998
    assert v["readback"]["maxDeltaT"] == 2e-4
    fo = _txt(d / "constant" / "fvOptions")
    assert "popeCorrection" in fo and "scalarCodedSource" in fo and "const scalar Ceps3 = 0.79;" in fo
    assert re.search(r"codeCorrect\s*#\{\s*#\}", fo) and re.search(r"codeConstrain\s*#\{\s*#\}", fo)  # v2512
    rows = (d / "_v3_readback.tsv").read_text(encoding="utf-8").splitlines()
    for k in ("name", "fields", "codeCorrect", "codeConstrain", "codeAddSupRho"):
        assert f"constant/fvOptions\tpopeCorrection.{k}\tpresent" in rows, k
    assert v["inlet"]["pope"]["contract"] == POPE.POPE_CONTRACT
    rb = POPE.readback(d, "m2p")["readback_0orig"]["fvOptions"]
    assert rb["codeCorrect"] is True and rb["codeConstrain"] is True and rb["missing"] == []
    assert re.search(r"version\s+v1981\s*;", _txt(d / "constant" / "combustionProperties"))
    s0 = INL.readback(d, "m2p")["readback_0orig"]
    assert s0["k"]["inletAir"]["intensity"] == INL.COFLOW["v2"]["intensity"]
    assert s0["epsilon"]["inletAir"]["mixingLength"] == INL.COFLOW["v2"]["mixingLength"]
    assert s0["U"]["inletPilot"]["type"] == "fixedValue" and s0["U"]["inletCH4"]["type"] == "fixedProfile"
    assert re.search(r"inletPilot\s*\{[^}]*uniform \(0 0 11\.4\)", _txt(d / "0.orig" / "U"))
    assert v["inlet"]["means_m_s"]["pilot"]["U_mean_faces"] == 11.4


def test_v3_keys_refused_in_v2_and_bad_values(stub):
    env, out = stub
    for args in (["--c1", "1.5", "--turb", "kEpsilon"], ["--c1", "1.5", "--edc", "v1981"],            # FIXTURE
                 ["--c1", "1.5", "--mesh", "m3g"], ["--calib", "v3", "--mesh", "m2"],
                 ["--calib", "v3", "--comb", "PaSR", "--c1", "1.5"], ["--calib", "v3", "--turb", "kOmega"],
                 ["--c1", "1.5", "--isat-tau-width", "6e-6"], ["--c1", "1.5", "--frozen"], ["--c1", "1.5", "--diag"]):
        r = _sh(env, out, *args, "--setup-only")
        assert r.returncode == 2, (args, r.returncode, r.stderr[-500:])


def test_v3_init_case_and_map(stub, tmp_path):
    """case:DIR - копия последней записи той же сетки; map:DIR:TIME - mapFields записи TIME (сетки разные)"""
    env, out = stub
    assert _sh(env, out, "--calib", "v3", "--c1", "1.52", "--init", "fdab", "--hot", "4", "--write", "2",
               "--keep", "2").returncode == 0
    src = out / "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05"
    last = max(float(p.name) for p in src.iterdir() if re.fullmatch(r"\d+(\.\d+)?", p.name))
    r = _sh(env, out, "--calib", "v3", "--c1", "1.52", "--chem", "tight", "--init", f"case:{src}", "--setup-only")
    assert r.returncode == 0, r.stderr[-1500:]
    _, v = _variant(out, "SandiaD3_kE_C1_1.52_m3g_tight_EDC05")
    assert v["times"]["start"] == last and "копия последней записи" in v["init_fields"]["how"]
    r = _sh(env, out, "--calib", "v3", "--c1", "1.52", "--mesh", "m4g", "--init", f"map:{src}:{last:g}", "--setup-only")
    assert r.returncode == 0, r.stderr[-1500:]
    _, v = _variant(out, "SandiaD3_kE_C1_1.52_m4g_tdac_EDC05")
    assert v["times"]["start"] == last and "mapFields" in v["init_fields"]["how"] and v["mesh"]["cells_expected"] == 51642


def test_chain_v3_dry_run_names(tmp_path):
    out = tmp_path / "FIXTURE_out"
    r = subprocess.run(["bash", str(CHAIN3), "--turb", "kEpsilonPope", "--c1", "1.44", "--stages", "tdac,tight",
                        "--init", "case:/FIXTURE/a", "--tag", "x1", "--dry-run", "--out", str(out)],
                       capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, r.stderr
    lines = r.stdout.strip().splitlines()
    assert len(lines) == 2 and "--calib v3 --turb kEpsilonPope" in lines[0] and "--name SandiaD3_kEP_C1_1.44_m3g_tdac_EDC05_x1" \
        in lines[0] and "--init case:/FIXTURE/a" in lines[0]
    assert f"--init case:{out}/SandiaD3_kEP_C1_1.44_m3g_tdac_EDC05_x1" in lines[1] and "--chem tight" in lines[1]
    ch = json.loads((out / "_chain_SandiaD3_kEP_C1_1.44_m3g_tdac_EDC05_x1.json").read_text())
    assert ch["calib"] == "v3" and ch["dry_run"] is True
    for bad in (["--turb", "realizableKE", "--c1", "1.5"], ["--turb", "kEpsilon"], ["--turb", "kEpsilon", "--c1", "1.5",
                                                                                   "--mesh", "m2"]):     # FIXTURE
        assert subprocess.run(["bash", str(CHAIN3), *bad, "--dry-run", "--out", str(out)], capture_output=True,
                              timeout=60).returncode == 2


# ----------------------------------------------------------------------------------------------- v2 байт в байт
def _git_show(path):
    try:
        r = subprocess.run(["git", "show", f"{GOLDEN_COMMIT}:{path}"], cwd=HERE, capture_output=True, text=True, timeout=60)
    except OSError:
        return None
    return r.stdout if r.returncode == 0 else None


@pytest.mark.parametrize("args", [
    ["--c1", "1.6", "--mesh", "m2", "--chem", "tight", "--comb", "PaSR", "--init", "cold", "--setup-only"],
    ["1.44", "--setup-only"],
    ["--c1", "1.52", "--init", "fdab", "--np", "4", "--setup-only"],
    ["--c1", "1.44", "--mesh", "m1", "--chem", "tdac", "--comb", "EDC", "--init", "fdab", "--hot", "4", "--write", "2",
     "--keep", "2"]])
def test_v2_output_same_as_before(tmp_path, args):
    """ключи v2: файлы кейса те же, что у calib_sandiaD.sh коммита 5a048ee (кроме времён фаз и отметок времени)"""
    old = _git_show("routes/gtu/combustor/cfd/calib_sandiaD.sh")
    if old is None:
        pytest.skip(f"нет git или коммита {GOLDEN_COMMIT}")
    b = tmp_path / "FIXTURE_bin"
    b.mkdir()
    for name, src in [("foamDictionary", T.FOAMDICT), ("reactingFoam", T.REACTING), *T.SIMPLE.items()]:
        p = b / name
        p.write_text(src.replace("#!/usr/bin/env python3", "#!" + sys.executable, 1))
        p.chmod(p.stat().st_mode | stat.S_IEXEC)
    tpl = tmp_path / "FIXTURE_template"
    for rel, txt in T.TEMPLATE.items():
        (tpl / rel).parent.mkdir(parents=True, exist_ok=True)
        (tpl / rel).write_text(txt)
    env = dict(os.environ, PATH=f"{b}{os.pathsep}{os.environ['PATH']}", CALIB_STOP_POLL_S="1", FIXTURE_STEP_S="0.01",
               FOAM_TUTORIALS="/nonexistent-FIXTURE")
    env.pop("GTU_OUT", None)
    oldcfd = tmp_path / "oldcfd"
    shutil.copytree(CFD, oldcfd, ignore=shutil.ignore_patterns("__pycache__"))
    (oldcfd / "calib_sandiaD.sh").write_text(old)
    (tmp_path / "calib_aws").symlink_to(HERE / "calib_aws")            # путь к fdab - от каталога сценария
    for tag, sh in (("old", oldcfd / "calib_sandiaD.sh"), ("new", SH)):
        r = subprocess.run(["bash", str(sh), *args, "--template", str(tpl), "--out", str(tmp_path / tag)], env=env,
                           capture_output=True, text=True, timeout=300)
        assert r.returncode == 0, (tag, r.stderr[-1500:])

    def files(d):
        return sorted(str(p.relative_to(d)) for p in d.rglob("*") if p.is_file())
    fo, fn = files(tmp_path / "old"), files(tmp_path / "new")
    assert fo == fn

    def norm(rel, b):
        if rel.endswith("_status.json"):
            d = json.loads(b)
            d.pop("phases_s", None)
            d.pop("wall_s", None)
            return json.dumps(d, sort_keys=True).encode()
        if rel.endswith("_variant.json"):
            d = json.loads(b)
            for k in ("run",):
                if isinstance(d.get(k), dict):
                    for kk in ("stop_at_requested", "stopped_at"):
                        d[k].pop(kk, None)
            d.pop("timing", None)
            return json.dumps(d, sort_keys=True).encode()
        if rel.endswith(".gz") or rel.startswith("log.") or "/log." in rel or rel.endswith("_tails.txt"):
            return "(журнал)".encode()
        return b
    diff = [f for f in fo if norm(f, (tmp_path / "old" / f).read_bytes()) != norm(f, (tmp_path / "new" / f).read_bytes())]
    assert diff == []


# ----------------------------------------------------------------------------------------------- проба 2: шаблон
def _rows(d):
    return [r.split("\t") for r in (d / "_v3_readback.tsv").read_text(encoding="utf-8").splitlines() if r.strip()]


def _row(d, entry):
    return next((r[2] for r in _rows(d) if r[1] == entry), None)


def test_pope_entry_v2512_contract(tmp_path, monkeypatch):
    """CodedFvSource.C v2512 (CodedSource::read l.166-201): name, fields, codeCorrect, codeConstrain и codeAddSup |
    codeAddSupRho обязательны; пустые codeCorrect и codeConstrain - до блоков C++ (заглушка foamDictionary не разбирает
    «;» внутри #{ #})"""
    e = POPE.POPE_ENTRY
    assert POPE.pope_missing(e) == [] and e.replace(POPE._BLOCKS, "") == INL.POPE_ENTRY    # только два пустых блока
    for k in ("codeCorrect", "codeConstrain"):
        cut = e.replace(f"    {k}\n    #{{\n    #}};\n\n", "")
        assert cut != e and POPE.pope_missing(cut) == [k]
    assert POPE.pope_missing(INL.POPE_ENTRY) == ["codeCorrect", "codeConstrain"]           # запись c5d5 (P4)
    assert POPE.pope_missing(e.replace("codeAddSupRho", "codeFIXTURE")) == ["codeAddSup|codeAddSupRho"]
    assert POPE.pope_missing(e.replace("codeAddSupRho", "codeAddSup")) == []
    assert e.index("codeCorrect") < e.index("codeInclude") and e.index("codeConstrain") < e.index("codeInclude")
    # ключ в строке кода C++ записью не считается
    assert POPE.pope_missing("popeCorrection\n{\n    name x;\n    fields (epsilon);\n    codeAddSup\n    #{\n"
                            "    codeCorrect\n    codeConstrain\n    #};\n}\n") == ["codeCorrect", "codeConstrain"]
    case = tmp_path / "FIXTURE_case"
    (case / "constant").mkdir(parents=True)
    src = TUTORIAL / "constant" / "fvOptions"
    (case / "constant" / "fvOptions").write_text(src.read_text(encoding="utf-8") if src.exists() else
                                                "FoamFile { FIXTURE 1; }\n// ************\n", encoding="utf-8")
    r = POPE.add_pope(case)
    assert r["contract"] == POPE.POPE_CONTRACT
    fo = POPE.readback(case, "m3g")["readback_0orig"]["fvOptions"]
    assert fo["popeCorrection"] and fo["codeCorrect"] is True and fo["codeConstrain"] is True and fo["missing"] == []
    assert fo["Ceps3"] == INL.POPE_CEPS3
    # запись без обязательного блока - отказ (код 3 у sandiaD_pope.py, 21 у calib_sandiaD.sh)
    monkeypatch.setattr(POPE, "POPE_ENTRY", e.replace("    codeConstrain\n    #{\n    #};\n\n", ""))
    (case / "constant" / "fvOptions").write_text("FoamFile { FIXTURE 1; }\n", encoding="utf-8")
    with pytest.raises(ValueError, match="codeConstrain"):
        POPE.add_pope(case)
    # на время вызова sandiaD_inlet.apply и main берут add_pope и readback отсюда, после - снова свои
    orig = INL.add_pope, INL.readback
    with POPE._v2512():
        assert INL.add_pope is POPE.add_pope and INL.readback is POPE.readback
    assert (INL.add_pope, INL.readback) == orig and INL.readback is POPE._INL_READBACK


def _mutated_cfd(tmp_path, edits):
    """копия cfd/ с правками sandiaD_pope.py (старое -> новое) и ссылка calib_aws рядом - путь к fdab и tnf_data от
    каталога сценария, как в test_v2_output_same_as_before"""
    cfd = tmp_path / "FIXTURE_cfd"
    shutil.copytree(CFD, cfd, ignore=shutil.ignore_patterns("__pycache__"))
    p = cfd / "sandiaD_pope.py"
    t = p.read_text(encoding="utf-8")
    for old, new in edits:
        assert old in t, old
        t = t.replace(old, new)
    p.write_text(t, encoding="utf-8")
    (tmp_path / "calib_aws").symlink_to(HERE / "calib_aws")
    return cfd / "calib_sandiaD.sh"


def test_v3_pope_missing_block_refused(stub, tmp_path):
    """мутация: без codeConstrain в записи Pope кейс не собирается (код 21) - отказом add_pope и, если его снять,
    чтением обратно ключей записи (foamDictionary -keywords)"""
    env, out = stub
    strip = ("\n    codeConstrain\n    #{\n    #};\n", "")
    sh = _mutated_cfd(tmp_path / "a", [strip])
    args = ("--calib", "v3", "--turb", "kEpsilonPope", "--c1", "1.52", "--setup-only")
    r = _sh(env, out / "a", *args, script=sh)
    assert r.returncode == 21 and "sandiaD_pope.py" in r.stderr and "codeConstrain" in r.stderr, r.stderr[-1500:]
    sh = _mutated_cfd(tmp_path / "b", [strip, ('POPE_REQUIRED = ("name", "fields", "codeCorrect", "codeConstrain")',
                                               'POPE_REQUIRED = ("name", "fields", "codeCorrect")')])
    r = _sh(env, out / "b", *args, script=sh)
    assert r.returncode == 21 and "нет записи codeConstrain" in r.stderr, r.stderr[-1500:]
    assert _sh(env, out / "c", *args).returncode == 0                         # исходная запись собирается


def test_v3_isat_tau_width(stub):
    """scaleFactor.deltaT = ширина / tolerance: tdac 6e-6/0,003 = 2e-3, tight 6e-6/1e-4 = 0,06; чтение обратно числом"""
    env, out = stub
    r = _sh(env, out, "--calib", "v3", "--c1", "1.52", "--isat-tau-width", "6e-6", "--setup-only")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = _variant(out, "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05_tw6e-6")
    ch = _txt(d / "constant" / "chemistryProperties")
    assert re.search(r"scaleFactor\s*\{[^}]*\bdeltaT\s+(0\.002|2e-0?3)\s*;", ch)
    assert re.search(r"scaleFactor\s*\{[^}]*\bTemperature\s+10000\s*;", ch)                 # остальное не тронуто
    assert v["readback"]["isat_scaleFactor_deltaT"] == pytest.approx(2e-3, rel=1e-9)
    assert v["requested"]["isat_tau_width_s"] == 6e-6 and v["readback"]["tabulation_tolerance"] == 0.003
    assert float(_row(d, "tabulation.scaleFactor.deltaT")) == pytest.approx(2e-3, rel=1e-9)
    assert float(_row(d, "tabulation.scaleFactor.deltaT")) * float(_row(d, "tabulation.tolerance")) \
        == pytest.approx(6e-6, rel=1e-9)                                                        # второй способ: W
    r = _sh(env, out, "--calib", "v3", "--c1", "1.52", "--chem", "tight", "--isat-tau-width", "6e-6", "--setup-only")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = _variant(out, "SandiaD3_kE_C1_1.52_m3g_tight_EDC05_tw6e-6")
    assert v["readback"]["isat_scaleFactor_deltaT"] == pytest.approx(0.06, rel=1e-9)
    assert re.search(r"scaleFactor\s*\{[^}]*\bdeltaT\s+0\.06\s*;", _txt(d / "constant" / "chemistryProperties"))
    assert _sh(env, out, "--calib", "v3", "--c1", "1.52", "--setup-only").returncode == 0      # по умолчанию
    d, v = _variant(out, "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05")
    assert float(_row(d, "tabulation.scaleFactor.deltaT")) == 1.0 and float(_row(d, "tabulation.tolerance")) == 0.003
    assert float(_row(d, "tabulation.scaleFactor.Temperature")) == 10000.0
    assert v["requested"]["isat_tau_width_s"] is None and v["readback"]["isat_scaleFactor_deltaT"] == 1.0
    for bad in (["--calib", "v3", "--c1", "1.52", "--isat-tau-width", "abc"],                   # FIXTURE
                ["--calib", "v3", "--c1", "1.52", "--isat-tau-width", "0"],
                ["--c1", "1.52", "--isat-tau-width", "6e-6"]):
        assert _sh(env, out, *bad, "--setup-only").returncode == 2, bad


def test_v3_frozen_hot_phase(stub):
    """--frozen: фаза с химией с chemistry off (проверка до счёта - код 30; после - run.hot_chemistry_dict)"""
    env, out = stub
    r = _sh(env, out, "--calib", "v3", "--c1", "1.52", "--init", "fdab", "--frozen", "--hot", "4", "--write", "2",
            "--keep", "2")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = _variant(out, "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05_frz")
    assert re.search(r"(?m)^\s*chemistry\s+off\s*;", _txt(d / "constant" / "chemistryProperties"))
    assert v["requested"]["hot_chemistry"] == v["run"]["hot_chemistry_dict"] == "off"
    assert v["run"]["hot_phase_run"] and v["run"]["last_time"] == 5004.0
    r = _sh(env, out, "--calib", "v3", "--c1", "1.52", "--init", "fdab", "--hot", "2", "--write", "2", "--keep", "1")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = _variant(out, "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05")
    assert re.search(r"(?m)^\s*chemistry\s+on\s*;", _txt(d / "constant" / "chemistryProperties"))
    assert v["requested"]["hot_chemistry"] == v["run"]["hot_chemistry_dict"] == "on" and v["run"]["pope_nan"] is False
    r = _sh(env, out, "--calib", "v3", "--c1", "1.52", "--frozen", "--isat-tau-width", "6e-6", "--setup-only")
    assert r.returncode == 2 and "--frozen" in r.stderr


def test_v3_diag_fieldminmax(stub):
    """--diag: functions.v3minmax (fieldMinMax) в controlDict, чтение обратно; счёт на заглушках идёт; без ключа - нет"""
    env, out = stub
    r = _sh(env, out / "d", "--calib", "v3", "--c1", "1.52", "--init", "fdab", "--diag", "--hot", "2", "--write", "2",
            "--keep", "1")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = _variant(out / "d", "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05")
    m = re.search(r"\bv3minmax\s*\{([^}]*)\}", _txt(d / "system" / "controlDict"))
    assert m, "нет functions.v3minmax"
    body = m.group(1)
    assert re.search(r"\btype\s+fieldMinMax\s*;", body) and re.search(r"\blocation\s+yes\s*;", body)
    assert re.search(r"\bwriteInterval\s+1\s*;", body) and re.search(r"\blibs\s+\(fieldFunctionObjects\)", body)
    assert {"T", "U", "p", "Qdot"} <= set(re.search(r"\bfields\s+\(([^)]*)\)", body).group(1).split())
    assert _row(d, "functions.v3minmax.type") == "fieldMinMax" and _row(d, "functions.v3minmax.location") == "yes"
    assert _row(d, "functions.v3minmax.writeInterval") == "1"
    assert v["requested"]["diag"] is True and v["run"]["last_time"] == 5002.0
    assert re.search(r"(?m)^\s*writeInterval\s+2\s*;", _txt(d / "system" / "controlDict"))   # запись кейса та же
    assert _sh(env, out / "n", "--calib", "v3", "--c1", "1.52", "--setup-only").returncode == 0
    d, v = _variant(out / "n", "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05")
    assert "v3minmax" not in _txt(d / "system" / "controlDict") and v["requested"]["diag"] is False
    assert _row(d, "functions.v3minmax.type") is None


def test_chain_v3_new_flags_dry_run(tmp_path):
    out = tmp_path / "FIXTURE_out"
    base = ["bash", str(CHAIN3), "--turb", "kEpsilon", "--c1", "1.52", "--dry-run", "--out", str(out)]
    r = subprocess.run(base + ["--isat-tau-width", "6e-6", "--frozen"], capture_output=True, text=True, timeout=60)
    assert r.returncode == 2 and "--frozen" in r.stderr
    assert subprocess.run(base + ["--isat-tau-width", "abc"], capture_output=True, timeout=60).returncode == 2  # FIXTURE
    r = subprocess.run(base + ["--isat-tau-width", "6e-6", "--diag", "--tag", "q3", "--stages", "tdac,tight",
                               "--init", "case:/FIXTURE/a"], capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, r.stderr
    lines = r.stdout.strip().splitlines()
    assert len(lines) == 2 and all("--isat-tau-width 6e-6" in ln and " --diag" in ln for ln in lines)
    assert "--name SandiaD3_kE_C1_1.52_m3g_tdac_EDC05_q3" in lines[0] and "_tw" not in lines[0]
    r = subprocess.run(base + ["--frozen", "--tag", "q4"], capture_output=True, text=True, timeout=60)
    assert r.returncode == 0 and " --frozen" in r.stdout and "--isat-tau-width" not in r.stdout
    r = subprocess.run(base + ["--tag", "q0"], capture_output=True, text=True, timeout=60)
    assert r.returncode == 0 and not re.search(r"--frozen|--diag|--isat-tau-width", r.stdout)


# ----------------------------------------------------------------------------------------------- проба 2: план
def test_probe2_plan(tmp_path, capsys):
    """план пробы 2: одна задача ≤ 120 мин, срок старт + 5340 с, шесть вызовов цепочки раздела 1 (у всех --diag),
    Σ np + 1 ≤ 64, по ставке c5d5 кейсы np 12 успевают ≥ 400 итераций, acceptance = ворота разборщика"""
    import make_jobs_l123 as MJ
    with pytest.raises(SystemExit, match="сводки c5d5 нет"):
        MJ.pkg_calib_v3_probe2(str(tmp_path / "FIXTURE_no_summary.json"))
    if not os.path.exists(MJ.C5D5_SUMMARY):
        pytest.skip(f"сводки c5d5 нет ({MJ.C5D5_SUMMARY_REL})")
    summ = json.loads(Path(MJ.C5D5_SUMMARY).read_text(encoding="utf-8"))
    p1 = next(x for x in summ["variants"] if x["id"] == "P1")
    p = MJ.pkg_calib_v3_probe2()
    assert len(p["jobs"]) == 1 and p["jobs"][0]["max_min"] <= 120 and p["defaults"]["max_min"] <= 120
    cmd = p["jobs"][0]["command"]
    assert "DL=$(( $(date +%s) + 5340 ))" in cmd and p["estimate"]["deadline_offset_s"] == 5340
    chains = [ln for ln in cmd.splitlines() if ln.startswith("bash $C ")]
    want = dict(Q0=("", 12, 420), Q1=("--max-dt 1e-4", 12, 420), Q2=("--mesh m2p", 12, 420),
                Q3=("--isat-tau-width 6e-6", 20, 420), Q4=("--frozen", 2, 1000), Q5=("--turb kEpsilonPope", 2, 20))
    assert len(chains) == 6
    nps = []
    changes = ("--max-dt", "--isat-tau-width", "--frozen", "--mesh m2p", "kEpsilonPope")
    for ln, (q, (flag, np_, hot)) in zip(chains, want.items()):
        assert f"--tag {q.lower()} " in ln and " --diag " in ln and f"--np {np_} " in ln and f"--hot-a {hot} " in ln, ln
        for common in ("--c1 1.52", "--edc v2005", "--stages tdac --init fdab", "--write-a 50 --keep 3",
                       "--deadline $DL --share-a 100 --template $T"):
            assert common in ln, (q, common)
        assert [c for c in changes if c in ln] == ([] if not flag else [next(c for c in changes if c in flag)]), ln
        nps.append(int(re.search(r"--np (\d+)", ln).group(1)))
    assert sum(nps) + 1 <= MJ.VCPU and p["estimate"]["cores"]["total"] == sum(nps) + 1 == 61
    # ставка c5d5: np 12 успевают ≥ 400 итераций до срока (второй способ - прямо по сводке)
    est = {c["id"]: c for c in p["estimate"]["cases"]}
    assert p["estimate"]["fits_400_np12"] == {"expected": True, "planning": True}
    for q in ("Q0", "Q1"):
        assert est[q]["iterations_window"]["expected"] >= 400 and est[q]["iterations_window"]["planning"] >= 400
    win = 5340 - 60 * MJ.V3_PROBE2["case_setup_min"]
    assert win / p1["s_per_iter_mean_last100"] >= 400 and win / (p1["status"]["phases_s"]["hot"] / p1["n_hot"]) >= 400
    assert p["estimate"]["rate"]["s_per_iter"]["expected"] == p1["s_per_iter_mean_last100"]
    assert est["Q3"]["estimate"] and est["Q4"]["estimate"] and not est["Q0"]["estimate"]
    # ворота пакета = ворота разборщика; план пробы = ожидания разборщика (одно изменение против P1)
    assert p["acceptance"] == DG.acceptance()
    assert json.loads(json.dumps(p["gates"])) == json.loads(json.dumps(DG.GATES))
    keymap = {"--max-dt 1e-4": ("max_dt", 1e-4), "--mesh m2p": ("mesh", "m2p"), "--isat-tau-width 6e-6":
              ("isat_tau_width_s", 6e-6), "--frozen": ("hot_chemistry", "off"), "--turb kEpsilonPope": ("turb", "kEpsilonPope")}
    for q, _change, flag, *_ in MJ.V3_PROBE2_CASES:
        diff = {k: v for k, v in DG.EXPECT[q].items() if DG.EXPECT_BASE[k] != v}
        assert diff == (dict([keymap[flag]]) if flag else {}), q
    assert DG.Q0_EXPECT["iter"] == p1["collapse_iter"]
    assert cmd.count("--setup-only") == 20 and all(f"{f} --setup-only" in cmd for f in ("--isat-tau-width 6e-6",
                                                                                      "--frozen", "--diag"))
    assert "sandiaD_probe_digest.py --run-dir" in cmd and cmd.rstrip().endswith("exit $RC")
    names = [c["case"] for c in p["plan"]["cases"]]
    assert names == [f"SandiaD3_{'kEP' if q == 'Q5' else 'kE'}_C1_1.52_{'m2p' if q == 'Q2' else 'm3g'}_tdac_EDC05_"
                     f"{q.lower()}" for q in want]
    # вызовы цепочки принимаются сценарием (сухой прогон) и несут изменение до calib_sandiaD.sh
    for ln, (q, (flag, _np, _hot)) in zip(chains, want.items()):
        a = ln.split(" > ")[0].replace("$C", str(CHAIN3)).replace("$DL", "1").replace("$T", str(TUTORIAL)).split()
        r = subprocess.run(a + ["--dry-run", "--out", str(tmp_path / "FIXTURE_dry")], capture_output=True, text=True,
                           timeout=60)
        assert r.returncode == 0, (q, r.stderr)
        assert f"--name {names[list(want).index(q)]} " in r.stdout and " --diag" in r.stdout
        if flag:
            assert flag in r.stdout, (q, r.stdout)
    # запись c5d5 (jobs_calib_v3_probe.json) не пересобирается
    with pytest.raises(SystemExit):
        MJ.main(["--only", "calib_v3_probe"])
    assert "запись прогона c5d5" in capsys.readouterr().err
    assert "calib_v3_probe" not in MJ.DEFAULT_ONLY and "calib_v3_probe2" not in MJ.DEFAULT_ONLY


# ----------------------------------------------------------------------------------------------- проба 2: разбор
def _log_FIXTURE(last, *, s_iter=11.0, bound=(), fatal=None, rank=4, p0=None, tmax=None, flow=None, pope=False,
                 ras="kEpsilon", nan=False, dT=0.06):
    """журнал в форме reactingFoam v2512 LTS (FIXTURE): Flow до «Time = N», fieldMinMax после ExecutionTime"""
    L = [f"Selecting RAS turbulence model {ras}", "Starting time loop", ""]
    ex, T = 0.0, 2040.0
    p0, tmax, flow = p0 or {}, tmax or {}, flow or {}
    for n in range(5001, last + 1):
        L += ["Time scales min/max:", f"    Flow        = {flow.get(n, 7.2e-7):g}, 0.0003",
              "    Temperature = 1e-05, 0.0003", f"Time = {n}", "",
              "diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0"]
        T += dT
        tn = tmax.get(n, T)
        L += [f"min/max(T) = 291, {tn:.10g}",
              f"DIC:  Solving for p, Initial residual = {p0.get(n, 0.03):g}, Final residual = 1e-05, No Iterations 4",
              "DIC:  Solving for p, Initial residual = 0.5, Final residual = 1e-06, No Iterations 9"]   # 2-й корректор
        if pope:
            L.append(f"popeCorrection: Ceps3 0.79 max|S| {'nan' if nan else '12.5'}")
        if n in bound:
            L += ["bounding k, min: -7050.2 max: 28067.3 average: 1.2", "bounding epsilon, min: -2.7e6 max: 1.1e7"]
        if fatal == n:
            L += [f"[{rank}] --> FOAM FATAL ERROR: (openfoam-2512)", f"[{rank}] Integration steps greater than maximum "
                  "10000"]
            break
        ex += s_iter
        L += [f"ExecutionTime = {ex:.2f} s  ClockTime = {int(ex) + 1} s", "", "fieldMinMax v3minmax write:",
              "    min(T) = 291 in cell 1 at location (0.05 0 0.001) on processor 0",
              f"    max(T) = {tn:.10g} in cell 9 at location (0.012 0 0.25) on processor 4",
              "    max(mag(U)) = 55 in cell 2 at location (0.0001 0 0.0003) on processor 0",
              "    min(p) = 99800 in cell 7 at location (0.0036 0 0.002) on processor 0", ""]
    return "\n".join(L) + "\n"


def _case_FIXTURE(run, q, log, code, np_, mesh="m3g", **req):
    d = run / "calib-sandiaD-v3-probe2" / f"SandiaD3_kE_C1_1.52_{mesh}_tdac_EDC05_{q.lower()}"
    d.mkdir(parents=True)
    (d / "_status.json").write_text(json.dumps(dict(case=d.name, phase="done", exit_code=code)), encoding="utf-8")
    rq = dict(DG.EXPECT[q], np=np_, **req)
    (d / "_variant.json").write_text(json.dumps(dict(requested=rq, times=dict(chemistry_from=5000),
                                                     run=dict(hot_chemistry_dict=rq["hot_chemistry"]))),
                                     encoding="utf-8")
    with gzip.open(d / "log.reactingFoam.gz", "wt") as fh:
        fh.write(log)
    return d


def test_probe_digest_FIXTURE(tmp_path):
    run = tmp_path / "FIXTURE_run"
    _case_FIXTURE(run, "Q0", _log_FIXTURE(5137, bound=(5136,), fatal=5137, tmax={5136: 3000.0}, p0={5136: 0.98},
                                          flow={5136: 2.05e-8}), 30, 12)
    _case_FIXTURE(run, "Q1", _log_FIXTURE(5420, p0={5110: 0.179}), 0, 12)
    _case_FIXTURE(run, "Q2", _log_FIXTURE(5150), 0, 12, mesh="m2p")
    _case_FIXTURE(run, "Q3", _log_FIXTURE(5420, s_iter=11.0), 0, 20)
    _case_FIXTURE(run, "Q4", _log_FIXTURE(5420, s_iter=3.0), 0, 2)
    _case_FIXTURE(run, "Q5", _log_FIXTURE(5020, s_iter=60.0, pope=True), 0, 2)
    (run / "setup" / "setup_A1").mkdir(parents=True)                           # --setup-only - не вариант пробы
    (run / "setup" / "setup_A1" / "_status.json").write_text('{"exit_code": 0}', encoding="utf-8")
    out = tmp_path / "FIXTURE_probe2_results.json"
    assert DG.main(["--run-dir", str(run), "--out", str(out)]) == 0
    res = json.loads(out.read_text(encoding="utf-8"))
    v = res["variants"]
    assert sorted(v) == ["Q0", "Q1", "Q2", "Q3", "Q4", "Q5"] and res["schema"] == DG.SCHEMA
    # срыв: bounding на 5136 и FATAL на 5137 - FAIL@5136 (bounding); на той же итерации и Tmax, p, Flow
    q0 = v["Q0"]
    assert q0["verdict"] == "FAIL" and q0["summary"] == "FAIL@5136 (bounding)" and q0["fatal_rank"] == 4
    assert q0["violations_at_first_iter"] == ["G3", "G5", "G6", "G7"] and q0["fatal_iter"] == 5137 and q0["n_hot"] == 137
    dg = q0["diag_at_first_violation"]
    assert dg["iter"] == 5136 and dg["max(T)"]["location"] == [0.012, 0.0, 0.25] and dg["max(T)"]["processor"] == 4
    assert dg["max(mag(U))"]["value"] == 55.0 and dg["min(p)"]["location"] == [0.0036, 0.0, 0.002]
    assert len(q0["diag_trace_before"]) == 11 and q0["diag_trace_before"][-1]["max(T)_value"] == 3000.0
    assert v["Q1"]["summary"] == "FAIL@5110 (p0)" and v["Q1"]["first_violation"]["gate"] == "G6"    # 2-й корректор 0,5 - нет
    assert v["Q2"]["verdict"] == "INCONCLUSIVE" and v["Q2"]["n_hot"] == 150
    assert v["Q3"]["verdict"] == "PASS" and v["Q3"]["n_hot"] == 420 and v["Q3"]["declared_ok"] is True
    # цена: приращения ExecutionTime последних 100 итераций; np 20 -> × 20/12
    assert v["Q3"]["s_per_iter_last"] == pytest.approx(11.0) and v["Q3"]["s_per_iter_span_iters"] == 100
    assert v["Q3"]["s_per_iter_np12_equiv"] == pytest.approx(11.0 * 20 / 12) and v["Q3"]["affordable"] is True
    assert v["Q4"]["s_per_iter_np12_equiv"] == pytest.approx(0.5) and v["Q4"]["hot_chemistry_dict"] == "off"
    assert res["q5"]["verdict"] == "PASS" and v["Q5"]["pope_lines_in_log"] == 20
    assert res["wave_a_fix"]["rule"] == 1 and res["wave_a_fix"]["fix_args"] == "--isat-tau-width 6e-6"
    assert res["wave_a_fix"]["q0_reproduces_c5d5"] is True and res["wave_a_fix"]["build_wave_a"] is True
    assert "Q3" in res["mechanism"] and res["mechanism"]["Q4"].startswith("без химии срыва нет")
    assert json.loads(json.dumps(res["gates"])) == json.loads(json.dumps(DG.GATES))
    assert "Integration steps" not in out.read_text(encoding="utf-8")         # только агрегаты, строк журнала нет
    assert DG.main(["--run-dir", str(tmp_path / "FIXTURE_empty_missing")]) == 2
    (tmp_path / "FIXTURE_empty").mkdir()
    assert DG.main(["--run-dir", str(tmp_path / "FIXTURE_empty")]) == 3
    # дорого: 15 с/итерацию на np 20 -> 25 > 20; переходный участок 5001-5010 не смотрится
    P = DG.parse_log(_log_FIXTURE(5420, s_iter=15.0, bound=(5005,), p0={5003: 0.9}).splitlines())
    r = DG.evaluate(P, {"exit_code": 0}, {"requested": dict(DG.EXPECT["Q3"], np=20)}, "Q3")
    assert r["verdict"] == "PASS" and r["s_per_iter_np12_equiv"] == pytest.approx(25.0) and r["affordable"] is False
    r = DG.evaluate(DG.parse_log(_log_FIXTURE(5420, tmax={5300: 2075.0}).splitlines()), {"exit_code": 0}, None, "Q1")
    assert r["summary"] == "FAIL@5300 (Tmax)" and r["first_violation"]["detail"].startswith("ΔTmax +17")
    assert r["declared_ok"] is None and r["declared_mismatches"] == ["нет _variant.json"]       # не подтверждено
    r = DG.evaluate(DG.parse_log(_log_FIXTURE(5420, flow={5200: 5e-8}).splitlines()), None, None, "Q1")
    assert r["summary"] == "FAIL@5200 (flow_dt)" and r["n_violations"] == 2        # Flow 5e-8 < 1e-7, затем G1
    r = DG.evaluate(DG.parse_log(_log_FIXTURE(5420).splitlines()), None, None, "Q1")
    assert r["first_violation"]["gate"] == "G1" and r["first_violation"]["detail"] == "нет _status.json"
    assert r["first_violation"]["iter"] == 5420 and r["violations_at_first_iter"] == ["G1"]
    # Q5: nan в поправке или не та модель - FAIL, A8 и A9 выходят из волны A
    q5 = DG.evaluate(DG.parse_log(_log_FIXTURE(5020, pope=True, nan=True).splitlines()), {"exit_code": 0}, None, "Q5")
    assert q5["q5"]["verdict"] == "FAIL" and "A8 и A9 выходят" in q5["q5"]["wave_a"]
    q5 = DG.evaluate(DG.parse_log(_log_FIXTURE(5003, pope=True).splitlines()), {"exit_code": 30}, None, "Q5")
    assert q5["q5"]["verdict"] == "FAIL" and len(q5["q5"]["reasons"]) == 2


def _res_FIXTURE(**kw):
    """итоги вариантов для правила волны A: Q='PASS' | 'FAIL@<итерация>' | 'INCONCLUSIVE', Q_aff - по карману"""
    out = {}
    for q in ("Q0", "Q1", "Q2", "Q3", "Q4"):
        s = kw.get(q, "FAIL@5200")
        it = int(s.split("@")[1]) if "@" in s else None
        out[q] = dict(verdict=s.split("@")[0], first_violation=dict(iter=it) if it else None,
                      affordable=kw.get(q + "_aff", True), declared_ok=kw.get(q + "_decl", True))
    return out


def test_probe_wave_a_rule_FIXTURE():
    """правило волны A (раздел 6), первое совпадение"""
    f = DG.wave_a_fix(_res_FIXTURE(Q0="FAIL@5136", Q3="PASS", Q1="PASS"))
    assert f["rule"] == 1 and f["cases"] == 12 and "Q1 тоже" in f["reason"] and f["q0_reproduces_c5d5"] is True
    f = DG.wave_a_fix(_res_FIXTURE(Q0="FAIL@5136", Q3="PASS", Q3_aff=False, Q1="PASS"))
    assert f["rule"] == 2 and f["fix_args"] == "--max-dt 1e-4" and f["readme_deviation"].startswith("T6")
    f = DG.wave_a_fix(_res_FIXTURE(Q0="FAIL@5136", Q3="PASS", Q3_decl=None, Q1="PASS"))        # нет _variant.json
    assert f["rule"] == 2
    f = DG.wave_a_fix(_res_FIXTURE(Q0="FAIL@5134", Q3="PASS", Q3_decl=False, Q2="PASS"))       # заявленное не то
    assert f["rule"] == 3 and f["cases"] == 11 and f["fix_args"] == "--mesh m2p" and "A1" in f["merge"]
    f = DG.wave_a_fix(_res_FIXTURE(Q0="FAIL@5200", Q4="FAIL@5150"))
    assert f["rule"] == 4 and not f["build_wave_a"] and f["q0_reproduces_c5d5"] is False
    assert any("--init cold" in x for x in f["next_probe"])
    f = DG.wave_a_fix(_res_FIXTURE(Q0="FAIL@5136", Q4="PASS", Q2="INCONCLUSIVE"))
    assert f["rule"] == 4 and any("3e-5" in x for x in f["next_probe"])
    f = DG.wave_a_fix(_res_FIXTURE(Q0="FAIL@5136", Q4="INCONCLUSIVE"))
    assert f["rule"] == 4 and f["next_probe"] is None
    f = DG.wave_a_fix(_res_FIXTURE(Q0="PASS", Q3="PASS"))
    assert f["rule"] == 0 and not f["build_wave_a"] and f["next_probe"] == ["повтор Q0 на np 12", "повтор Q0 на np 16"]
    assert DG.wave_a_fix({})["rule"] is None
