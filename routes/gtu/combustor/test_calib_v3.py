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
    """ключи v2: файлы кейса те же, что у calib_sandiaD.sh коммита 5a048ee (кроме времён фаз и отметок времени), журналы
    и _tails.txt - по тексту (log.reactingFoam.gz - по содержимому: в заголовке gzip время), stdout и stderr - те же
    (пути выхода и сценария заменены метками)"""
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
    streams = {}
    for tag, sh in (("old", oldcfd / "calib_sandiaD.sh"), ("new", SH)):
        r = subprocess.run(["bash", str(sh), *args, "--template", str(tpl), "--out", str(tmp_path / tag)], env=env,
                           capture_output=True, text=True, timeout=300)
        assert r.returncode == 0, (tag, r.stderr[-1500:])
        streams[tag] = [s.replace(str(tmp_path / tag), "<OUT>").replace(str(sh.parent), "<CFD>")
                        for s in (r.stdout, r.stderr)]
    assert streams["old"] == streams["new"]                       # вывод сценария (stdout, stderr) тот же

    def files(d):
        return sorted(str(p.relative_to(d)) for p in d.rglob("*") if p.is_file())
    fo, fn = files(tmp_path / "old"), files(tmp_path / "new")
    assert fo == fn

    def norm(rel, b, tag):
        if rel.endswith(".gz"):
            b = gzip.decompress(b)
        if rel.endswith(".gz") or rel.startswith("log.") or "/log." in rel or rel.endswith("_tails.txt"):
            return b.replace(str(tmp_path / tag).encode(), b"<OUT>")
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
        return b
    diff = [f for f in fo
            if norm(f, (tmp_path / "old" / f).read_bytes(), "old") != norm(f, (tmp_path / "new" / f).read_bytes(), "new")]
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
    # только два пустых блока и тело с защитой оси (проба 3) вместо тела c5d5
    assert POPE.pope_missing(e) == [] and POPE._BODY_OLD not in e
    assert e.replace(POPE._BLOCKS, "").replace(POPE._BODY_NEW, POPE._BODY_OLD) == INL.POPE_ENTRY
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
    каталога сценария, как в test_v2_output_same_as_before. Правка без старого текста пропускается (в исходнике его уже
    нет - тогда тест проверяет поведение, а не свою заготовку); что правка достигнута - проверяет вызывающий"""
    cfd = tmp_path / "FIXTURE_cfd"
    shutil.copytree(CFD, cfd, ignore=shutil.ignore_patterns("__pycache__"))
    p = cfd / "sandiaD_pope.py"
    t = p.read_text(encoding="utf-8")
    for old, new in edits:
        t = t.replace(old, new)
    p.write_text(t, encoding="utf-8")
    (tmp_path / "calib_aws").symlink_to(HERE / "calib_aws")
    for f in ("sandiaD_probe3_digest.py", "sandiaD_probe_digest.py"):     # flameProbes (--init cold): точки - отсюда
        (tmp_path / f).symlink_to(HERE / f)
    return cfd / "calib_sandiaD.sh"


def test_v3_pope_missing_block_refused(stub, tmp_path):
    """мутация: без codeConstrain в записи Pope кейс не собирается (код 21) - отказом add_pope и, если его снять,
    чтением обратно ключей записи (foamDictionary -keywords)"""
    env, out = stub
    strip = ("\n    codeConstrain\n    #{\n    #};\n", "")
    req = ('POPE_REQUIRED = ("name", "fields", "codeCorrect", "codeConstrain")',
           'POPE_REQUIRED = ("name", "fields", "codeCorrect")')

    def mutated(sub, edits):
        sh = _mutated_cfd(tmp_path / sub, edits)
        t = (sh.parent / "sandiaD_pope.py").read_text(encoding="utf-8")
        blocks = re.search(r'_BLOCKS = """(.*?)"""', t, flags=re.S).group(1)
        assert not re.search(r"(?m)^\s*codeConstrain\b", blocks), "заготовка: codeConstrain не убран"
        return sh, t
    args = ("--calib", "v3", "--turb", "kEpsilonPope", "--c1", "1.52", "--setup-only")
    sh, _ = mutated("a", [strip])
    r = _sh(env, out / "a", *args, script=sh)
    assert r.returncode == 21 and "sandiaD_pope.py" in r.stderr and "codeConstrain" in r.stderr, r.stderr[-1500:]
    sh, t = mutated("b", [strip, req])
    assert "codeConstrain" not in re.search(r"POPE_REQUIRED = \([^)]*\)", t).group(0)
    r = _sh(env, out / "b", *args, script=sh)
    assert r.returncode == 21 and "нет записи codeConstrain" in r.stderr, r.stderr[-1500:]
    assert _sh(env, out / "c", *args).returncode == 0                         # исходная запись собирается


def test_v3_pope_keywords_failure_is_21(stub, tmp_path):
    """сбой foamDictionary -keywords (set -e, pipefail) не обрывает сценарий своим кодом: отказ чтения обратно - код 21"""
    env, out = stub
    w = tmp_path / "FIXTURE_wrap"
    w.mkdir()
    real = Path(env["PATH"].split(os.pathsep)[0]) / "foamDictionary"
    f = w / "foamDictionary"
    f.write_text(f'#!/bin/bash\ncase " $* " in *" popeCorrection -keywords "*) exit 7;; esac\nexec "{real}" "$@"\n')
    f.chmod(f.stat().st_mode | stat.S_IEXEC)
    env = dict(env, PATH=f"{w}{os.pathsep}{env['PATH']}")
    r = _sh(env, out, "--calib", "v3", "--turb", "kEpsilonPope", "--c1", "1.52", "--setup-only")
    assert r.returncode == 21 and "popeCorrection: нет записи name" in r.stderr, (r.returncode, r.stderr[-800:])


def test_pope_readback_entry_bounded_FIXTURE(tmp_path):
    """чтение обратно записи Pope - только её текст: codeConstrain следующей записи словаря не засчитывается"""
    e = POPE.POPE_ENTRY.replace("CEPS3", "0.79").replace("    codeConstrain\n    #{\n    #};\n\n", "")
    nxt = "\nFIXTURE_next\n{\n    type scalarCodedSource;\n    codeConstrain\n    #{\n    #};\n}\n"
    ft = "FoamFile { FIXTURE 1; }\n" + e + nxt
    assert POPE.pope_missing(ft[ft.index("popeCorrection"):]) == []                       # до конца файла - нашлось бы
    pe = POPE.entry_text(ft, ft.index("popeCorrection"))
    assert pe.rstrip().endswith("}") and "FIXTURE_next" not in pe and POPE.pope_missing(pe) == ["codeConstrain"]
    assert POPE.entry_text(ft, ft.index("FIXTURE_next")).strip().startswith("FIXTURE_next")
    case = tmp_path / "FIXTURE_case"
    (case / "constant").mkdir(parents=True)
    (case / "constant" / "fvOptions").write_text(ft, encoding="utf-8")
    fo = POPE.readback(case, "m3g")["readback_0orig"]["fvOptions"]
    assert fo["codeCorrect"] is True and fo["codeConstrain"] is False and fo["missing"] == ["codeConstrain"]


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
                ["--calib", "v3", "--c1", "1.52", "--isat-tau-width", "6e+0"],                 # «+» - не в имя кейса
                ["--c1", "1.52", "--isat-tau-width", "6e-6"]):
        r = _sh(env, out, *bad, "--setup-only")
        assert r.returncode == 2 and "--isat-tau-width" in r.stderr, (bad, r.stderr[-300:])   # не «--name: ...»


def test_v3_frozen_hot_phase(stub):
    """--frozen: фаза с химией с chemistry off (проверка до счёта - код 30; после - run.hot_chemistry_dict)"""
    env, out = stub
    r = _sh(env, out, "--calib", "v3", "--c1", "1.52", "--init", "fdab", "--frozen", "--hot", "4", "--write", "2",
            "--keep", "2")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = _variant(out, "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05_frz")
    assert re.search(r"(?m)^\s*chemistry\s+off\s*;", _txt(d / "constant" / "chemistryProperties"))
    assert v["requested"]["hot_chemistry"] == v["run"]["hot_chemistry_dict"] == "off"
    assert v["readback"]["chemistry_chemcheck"] == {"foamDictionary": "off", "file": "off"}       # чтение до счёта
    assert v["run"]["hot_phase_run"] and v["run"]["last_time"] == 5004.0
    assert not (d / "_variant.json.tmp").exists()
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
    for bad in ("abc", "0", "0.0e-6", "6e+0"):                                                   # FIXTURE
        r = subprocess.run(base + ["--isat-tau-width", bad], capture_output=True, text=True, timeout=60)
        assert r.returncode == 2 and "--isat-tau-width" in r.stderr, bad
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
PROBE2_WANT = dict(Q0=("", 12, 420, 50), Q1=("--max-dt 1e-4", 12, 420, 50), Q2=("--mesh m2p", 12, 420, 50),
                   Q3=("--isat-tau-width 6e-6", 20, 420, 50), Q4=("--frozen", 2, 1000, 50),
                   Q5=("--turb kEpsilonPope", 2, 20, 10))        # изменение, np, итераций, запись


def _summary_FIXTURE(path, s_last100=11.0, hot_s=1500.0, n_hot=120, others=()):
    """сводка c5d5 в схеме c5d5_summary/1 (FIXTURE): P1 kEpsilon / tdac / np 12; others - (id, np, phases_s.hot) соседей
    по машине (делёжка машины пробы 3)"""
    p1 = dict(id="P1", case="FIXTURE_P1", turb="kEpsilon", chem="tdac", np=12, n_hot=n_hot,
              s_per_iter_mean_last100=s_last100, collapse_iter=5136, fatal_iter=5137, fatal_rank=4, cores_busy_total=64,
              status=dict(exit_code=30, phases_s=dict(hot=hot_s)))
    vs = [p1] + [dict(id=i, case=f"FIXTURE_{i}", turb="kEpsilon", chem="tdac", np=n, n_hot=1, s_per_iter_mean_last100=None,
                      collapse_iter=None, fatal_iter=None, fatal_rank=None, status=dict(exit_code=30, phases_s=dict(hot=h)))
                 for i, n, h in others]
    path.write_text(json.dumps(dict(schema="c5d5_summary/1", run_id="FIXTURE_c5d5", variants=vs)), encoding="utf-8")
    return path


def _check_probe2_pkg(p, tmp_path, MJ):
    """строение пакета пробы 2 (не зависит от ставки): одна задача ≤ 120 мин, срок старт + 5340 с, шесть вызовов
    цепочки раздела 1 (у всех --diag; у Q5 запись 10 - иначе записей с химией нет), Σ np + 1 ≤ 64, acceptance = ворота
    разборщика, план = ожидания разборщика, вызовы принимаются цепочкой (сухой прогон)"""
    assert len(p["jobs"]) == 1 and p["jobs"][0]["max_min"] <= 120 and p["defaults"]["max_min"] <= 120
    cmd = p["jobs"][0]["command"]
    assert "DL=$(( $(date +%s) + 5340 ))" in cmd and p["estimate"]["deadline_offset_s"] == 5340
    assert p["estimate"]["solve_window_s"] == 5340 - 60 * MJ.V3_PROBE2["case_setup_min"] == 5160
    chains = [ln for ln in cmd.splitlines() if ln.startswith("bash $C ")]
    assert len(chains) == 6
    nps = []
    changes = ("--max-dt", "--isat-tau-width", "--frozen", "--mesh m2p", "kEpsilonPope")
    for ln, (q, (flag, np_, hot, wr)) in zip(chains, PROBE2_WANT.items()):
        assert f"--tag {q.lower()} " in ln and " --diag " in ln and f"--np {np_} " in ln and f"--hot-a {hot} " in ln, ln
        assert f"--write-a {wr} --keep 3" in ln and wr <= hot, ln
        for common in ("--c1 1.52", "--edc v2005", "--stages tdac --init fdab",
                       "--deadline $DL --share-a 100 --template $T"):
            assert common in ln, (q, common)
        assert [c for c in changes if c in ln] == ([] if not flag else [next(c for c in changes if c in flag)]), ln
        nps.append(int(re.search(r"--np (\d+)", ln).group(1)))
    assert sum(nps) + 1 <= MJ.VCPU and p["estimate"]["cores"]["total"] == sum(nps) + 1 == 61
    est = {c["id"]: c for c in p["estimate"]["cases"]}
    assert [est[q]["write"] for q in PROBE2_WANT] == [w for *_, w in PROBE2_WANT.values()]
    assert est["Q3"]["estimate"] and est["Q4"]["estimate"] and not est["Q0"]["estimate"] and not est["Q1"]["estimate"]
    # ворота пакета = ворота разборщика; план пробы = ожидания разборщика (одно изменение против P1)
    assert p["acceptance"] == DG.acceptance()
    assert json.loads(json.dumps(p["gates"])) == json.loads(json.dumps(DG.GATES))
    keymap = {"--max-dt 1e-4": ("max_dt", 1e-4), "--mesh m2p": ("mesh", "m2p"), "--isat-tau-width 6e-6":
              ("isat_tau_width_s", 6e-6), "--frozen": ("hot_chemistry", "off"), "--turb kEpsilonPope": ("turb", "kEpsilonPope")}
    for q, _change, flag, *_ in MJ.V3_PROBE2_CASES:
        diff = {k: v for k, v in DG.EXPECT[q].items() if DG.EXPECT_BASE[k] != v}
        assert diff == (dict([keymap[flag]]) if flag else {}), q
        assert DG.EXPECT[q]["diag"] is True, q                              # у всех вариантов --diag
    assert cmd.count("--setup-only") == 20 and all(f"{f} --setup-only" in cmd for f in ("--isat-tau-width 6e-6",
                                                                                      "--frozen", "--diag"))
    assert "sandiaD_probe_digest.py --run-dir" in cmd and cmd.rstrip().endswith("exit $RC")
    names = [c["case"] for c in p["plan"]["cases"]]
    assert names == [f"SandiaD3_{'kEP' if q == 'Q5' else 'kE'}_C1_1.52_{'m2p' if q == 'Q2' else 'm3g'}_tdac_EDC05_"
                     f"{q.lower()}" for q in PROBE2_WANT]
    # вызовы цепочки принимаются сценарием (сухой прогон) и несут изменение и --diag до calib_sandiaD.sh
    for i, (ln, (q, (flag, _np, _hot, wr))) in enumerate(zip(chains, PROBE2_WANT.items())):
        a = ln.split(" > ")[0].replace("$C", str(CHAIN3)).replace("$DL", "1").replace("$T", str(TUTORIAL)).split()
        r = subprocess.run(a + ["--dry-run", "--out", str(tmp_path / "FIXTURE_dry")], capture_output=True, text=True,
                           timeout=60)
        assert r.returncode == 0, (q, r.stderr)
        assert f"--name {names[i]} " in r.stdout and " --diag" in r.stdout and f"--write {wr} " in r.stdout, r.stdout
        if flag:
            assert flag in r.stdout, (q, r.stdout)
    return est


def test_probe2_plan_FIXTURE_summary(tmp_path):
    """пакет пробы 2 на сводке FIXTURE (без настоящей сводки c5d5): строение, ставка (ожидание - среднее по последним 100
    итерациям, планирование - вся фаза с химией / n_hot), окно итераций = int(окно счёта / ставка), смета"""
    import make_jobs_l123 as MJ
    with pytest.raises(SystemExit, match="сводки c5d5 нет"):
        MJ.pkg_calib_v3_probe2(str(tmp_path / "FIXTURE_no_summary.json"))
    p = MJ.pkg_calib_v3_probe2(str(_summary_FIXTURE(tmp_path / "FIXTURE_summary.json", 11.0, 1500.0, 120)))
    est = _check_probe2_pkg(p, tmp_path, MJ)
    rate = p["estimate"]["rate"]
    assert rate["s_per_iter"] == dict(expected=11.0, planning=12.5) and rate["case"] == "FIXTURE_P1"
    sp = rate["s_per_iter"]
    for q in ("Q0", "Q1"):                      # та же химия tdac - ставка P1 как есть
        assert est[q]["s_per_iter"] == sp and est[q]["iterations_window"] == dict(expected=int(5160 / 11.0),
                                                                                  planning=int(5160 / 12.5)) == \
            dict(expected=469, planning=412)
        assert est[q]["iterations_fit"] == dict(expected=420, planning=412)
    m3, m2 = MJ.v3_cells()["m3g"], MJ.v3_cells()["m2p"]
    assert est["Q2"]["s_per_iter"] == pytest.approx({e: x * m2 / m3 for e, x in sp.items()})
    assert est["Q3"]["s_per_iter"] == pytest.approx(dict(expected=1.5 * 11.0 * 12 / 20, planning=4.0 * 12.5 * 12 / 20))
    assert est["Q3"]["iterations_window"] == dict(expected=int(5160 / 9.9), planning=int(5160 / 30.0))
    assert est["Q4"]["s_per_iter"] == dict(expected=2.0, planning=4.0)
    assert est["Q5"]["s_per_iter"] == pytest.approx({e: x * 6 for e, x in sp.items()})
    assert p["estimate"]["fits_400_np12"] == {"expected": True, "planning": True}
    assert p["estimate"]["machine_hours"]["planning"] == 2.0 and p["estimate"]["usd"] == MJ.money(2.0, 0.5, 30)
    # планирование 13 с/итерацию: 5160 / 13 = 396 < 400 - не влезает
    p = MJ.pkg_calib_v3_probe2(str(_summary_FIXTURE(tmp_path / "FIXTURE_slow.json", 11.0, 1560.0, 120)))
    assert p["estimate"]["fits_400_np12"] == {"expected": True, "planning": False}
    bad = json.loads((tmp_path / "FIXTURE_summary.json").read_text())
    bad["variants"][0]["np"] = 16
    (tmp_path / "FIXTURE_np16.json").write_text(json.dumps(bad))
    with pytest.raises(SystemExit, match="np 12"):
        MJ.pkg_calib_v3_probe2(str(tmp_path / "FIXTURE_np16.json"))


def test_probe2_plan(tmp_path, monkeypatch, capsys):
    """пакет пробы 2 на настоящей сводке c5d5: ставка и окна - второй способ, прямо по сводке; Q0_EXPECT - срыв P1;
    запись c5d5 (jobs_calib_v3_probe.json) не пересобирается"""
    import make_jobs_l123 as MJ
    if not os.path.exists(MJ.C5D5_SUMMARY):
        pytest.skip(f"сводки c5d5 нет ({MJ.C5D5_SUMMARY_REL})")
    summ = json.loads(Path(MJ.C5D5_SUMMARY).read_text(encoding="utf-8"))
    p1 = next(x for x in summ["variants"] if x["id"] == "P1")
    p = MJ.pkg_calib_v3_probe2()
    est = _check_probe2_pkg(p, tmp_path, MJ)
    exp, pl = p1["s_per_iter_mean_last100"], p1["status"]["phases_s"]["hot"] / p1["n_hot"]
    assert p["estimate"]["rate"]["s_per_iter"]["expected"] == exp
    assert p["estimate"]["rate"]["s_per_iter"]["planning"] == pytest.approx(pl) and pl > exp
    for q in ("Q0", "Q1"):
        assert est[q]["iterations_window"] == dict(expected=int(5160 / exp), planning=int(5160 / pl))
        assert est[q]["iterations_window"]["expected"] >= 400 and est[q]["iterations_window"]["planning"] >= 400
    assert p["estimate"]["fits_400_np12"] == {"expected": True, "planning": True}
    assert DG.Q0_EXPECT["iter"] == p1["collapse_iter"]
    # запись c5d5 (jobs_calib_v3_probe.json) не пересобирается: отказ до сборки; сломайся защита - сборка не пишет файл
    monkeypatch.setattr(MJ, "pkg_calib_v3_probe", lambda *a, **k: pytest.fail("jobs_calib_v3_probe.json пересобирается"))
    with pytest.raises(SystemExit):
        MJ.main(["--only", "calib_v3_probe"])
    assert "запись прогона c5d5" in capsys.readouterr().err
    assert "calib_v3_probe" not in MJ.DEFAULT_ONLY and "calib_v3_probe2" not in MJ.DEFAULT_ONLY


# ----------------------------------------------------------------------------------------------- проба 2: разбор
def _log_FIXTURE(last, *, s_iter=11.0, bound=(), fatal=None, rank=4, p0=None, tmax=None, flow=None, pope=False,
                 ras="kEpsilon", nan=False, dT=0.06, T0=2040.0, overall=None, p_val=None):
    """журнал в форме reactingFoam v2512 LTS (FIXTURE): Flow до «Time = N», fieldMinMax после ExecutionTime;
    s_iter - число или функция итерации; pope - True (каждая итерация) или набор итераций со строкой popeCorrection;
    overall(n) -> (min, max) - строки Composition и Overall setRDeltaT (круг 5; None - их нет); p_val(n) - значение
    min(p) fieldMinMax (None - 99800)"""
    L = [f"Selecting RAS turbulence model {ras}", "Starting time loop", ""]
    ex, T = 0.0, T0
    p0, tmax, flow = p0 or {}, tmax or {}, flow or {}
    for n in range(5001, last + 1):
        L += ["Time scales min/max:", f"    Flow        = {flow.get(n, 7.2e-7):g}, 0.0003",
              "    Temperature = 1e-05, 0.0003"]
        if overall is not None:
            o = overall(n)
            L += ["    Composition = 1.4e-05, 1e+300", f"    Overall     = {o[0]:.10g}, {o[1]:.10g}"]
        L += [f"Time = {n}", "",
              "diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0"]
        T += dT
        tn = tmax.get(n, T)
        L += [f"min/max(T) = 291, {tn:.10g}",
              f"DIC:  Solving for p, Initial residual = {p0.get(n, 0.03):g}, Final residual = 1e-05, No Iterations 4",
              "DIC:  Solving for p, Initial residual = 0.5, Final residual = 1e-06, No Iterations 9"]   # 2-й корректор
        if pope is True or (pope and n in pope):
            L.append(f"popeCorrection: Ceps3 0.79 max|S| {'nan' if nan else '12.5'}")
        if n in bound:
            L += ["bounding k, min: -7050.2 max: 28067.3 average: 1.2", "bounding epsilon, min: -2.7e6 max: 1.1e7"]
        if fatal == n:
            L += [f"[{rank}] --> FOAM FATAL ERROR: (openfoam-2512)", f"[{rank}] Integration steps greater than maximum "
                  "10000"]
            break
        ex += s_iter(n) if callable(s_iter) else s_iter
        L += [f"ExecutionTime = {ex:.2f} s  ClockTime = {int(ex) + 1} s", "", "fieldMinMax v3minmax write:",
              "    min(T) = 291 in cell 1 at location (0.05 0 0.001) on processor 0",
              f"    max(T) = {tn:.10g} in cell 9 at location (0.012 0 0.25) on processor 4",
              "    max(mag(U)) = 55 in cell 2 at location (0.0001 0 0.0003) on processor 0",
              f"    min(p) = {99800 if p_val is None else p_val(n):.10g} in cell 7 at location (0.0036 0 0.002) on "
              "processor 0", ""]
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
    assert v["Q4"]["hot_chemistry"] == "off" and v["Q4"]["g5_step"].startswith("рост") and v["Q1"]["g5_step"] == \
        "|ΔTmax| ≤ 10 K"
    assert v["Q3"]["s_per_iter_clock_last"] == pytest.approx(11.0)            # ClockTime - по часам, второй способ
    assert res["q5"]["verdict"] == "PASS" and v["Q5"]["pope_lines_in_log"] == 20
    assert res["wave_a_fix"]["rule"] == 1 and res["wave_a_fix"]["fix_args"] == "--isat-tau-width 6e-6"
    assert res["wave_a_fix"]["q0_reproduces_c5d5"] is True and res["wave_a_fix"]["build_wave_a"] is True
    assert res["wave_a_fix"]["q0_control_valid"] is True and res["wave_a_fix"]["q0_control_failure"] is None
    assert "Q3" in res["mechanism"] and res["mechanism"]["Q4"].startswith("без химии срыва нет")
    assert json.loads(json.dumps(res["gates"])) == json.loads(json.dumps(DG.GATES))
    assert "Integration steps" not in out.read_text(encoding="utf-8")         # только агрегаты, строк журнала нет
    # второй способ к правилу 0 и G5 без химии - сквозь каталог пробы: Q0 сорвался на 5200 (вне 5136 ± 3), Q3 прошёл,
    # Q4 (--frozen, словарь chemistry off) остывает на 12 K за итерацию - PASS; волна A не строится
    run2 = tmp_path / "FIXTURE_run2"
    _case_FIXTURE(run2, "Q0", _log_FIXTURE(5201, bound=(5200,), fatal=5201), 30, 12)
    _case_FIXTURE(run2, "Q3", _log_FIXTURE(5420), 0, 20)
    _case_FIXTURE(run2, "Q4", _log_FIXTURE(5420, s_iter=3.0, tmax={n: max(300.0, 2040.0 - 12.0 * (n - 5000))
                                                                   for n in range(5001, 5421)}), 0, 2)
    assert DG.main(["--run-dir", str(run2), "--out", str(tmp_path / "FIXTURE_r2.json")]) == 0
    r2 = json.loads((tmp_path / "FIXTURE_r2.json").read_text(encoding="utf-8"))
    assert r2["variants"]["Q0"]["summary"] == "FAIL@5200 (bounding)" and r2["variants"]["Q3"]["verdict"] == "PASS"
    assert r2["variants"]["Q4"]["verdict"] == "PASS" and r2["variants"]["Q4"]["hot_chemistry_dict"] == "off"
    w2 = r2["wave_a_fix"]
    assert (w2["rule"], w2["build_wave_a"], w2["fix_args"], w2["q0_control_valid"]) == (0, False, None, False)
    assert "FAIL на 5200" in w2["q0_control_failure"] and "Q3" not in r2["mechanism"] and "Q0" in r2["mechanism"]
    assert r2["mechanism"]["Q4"].startswith("без химии срыва нет")
    # Q0 сорвался на 5136, но заявил не P1 (maxDeltaT 1e-4) - контроль не подтверждён, правило 0
    run3 = tmp_path / "FIXTURE_run3"
    _case_FIXTURE(run3, "Q0", _log_FIXTURE(5137, bound=(5136,), fatal=5137), 30, 12, max_dt=1e-4)
    _case_FIXTURE(run3, "Q3", _log_FIXTURE(5420), 0, 20)
    assert DG.main(["--run-dir", str(run3), "--out", str(tmp_path / "FIXTURE_r3.json")]) == 0
    w3 = json.loads((tmp_path / "FIXTURE_r3.json").read_text(encoding="utf-8"))["wave_a_fix"]
    assert w3["rule"] == 0 and w3["q0_reproduces_c5d5"] is True and "max_dt" in w3["q0_control_failure"]
    assert DG.main(["--run-dir", str(tmp_path / "FIXTURE_empty_missing")]) == 2
    (tmp_path / "FIXTURE_empty").mkdir()
    assert DG.main(["--run-dir", str(tmp_path / "FIXTURE_empty")]) == 3
    # дорого: 15 с/итерацию на np 20 -> 25 > 20; переходный участок 5001-5010 не смотрится
    P = DG.parse_log(_log_FIXTURE(5420, s_iter=15.0, bound=(5005,), p0={5003: 0.9}).splitlines())
    r = DG.evaluate(P, {"exit_code": 0}, {"requested": dict(DG.EXPECT["Q3"], np=20)}, "Q3")
    assert r["verdict"] == "PASS" and r["s_per_iter_np12_equiv"] == pytest.approx(25.0) and r["affordable"] is False
    r = DG.evaluate(DG.parse_log(_log_FIXTURE(5420, tmax={5300: 2075.0}).splitlines()), {"exit_code": 0}, None, "Q1")
    assert r["summary"] == "FAIL@5300 (Tmax)" and r["first_violation"]["detail"].startswith("ΔTmax +17")
    assert r["hot_chemistry"] == "on"                                       # нет _variant.json - план Q1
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
    """итоги вариантов для правила волны A: Q='PASS' | 'FAIL@<итерация>' | 'INCONCLUSIVE', Q_aff - по карману,
    Q_decl - declared_ok, Q_last - последняя итерация"""
    out = {}
    for q in ("Q0", "Q1", "Q2", "Q3", "Q4"):
        s = kw.get(q, "FAIL@5200")
        it = int(s.split("@")[1]) if "@" in s else None
        out[q] = dict(verdict=s.split("@")[0], first_violation=dict(iter=it, gate="G3", key="bounding") if it else None,
                      affordable=kw.get(q + "_aff", True), declared_ok=kw.get(q + "_decl", True),
                      declared_mismatches=[] if kw.get(q + "_decl", True) else ["FIXTURE: заявлено не то"],
                      last_iter=kw.get(q + "_last", it))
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
    f = DG.wave_a_fix(_res_FIXTURE(Q0="FAIL@5136", Q4="FAIL@5150"))
    assert f["rule"] == 4 and not f["build_wave_a"] and f["q0_reproduces_c5d5"] is True
    assert any("--init cold" in x for x in f["next_probe"])
    f = DG.wave_a_fix(_res_FIXTURE(Q0="FAIL@5136", Q4="PASS", Q2="INCONCLUSIVE"))
    assert f["rule"] == 4 and any("3e-5" in x for x in f["next_probe"])
    f = DG.wave_a_fix(_res_FIXTURE(Q0="FAIL@5136", Q4="INCONCLUSIVE"))
    assert f["rule"] == 4 and f["next_probe"] is None
    assert DG.wave_a_fix({})["rule"] is None


def test_probe_q0_control_FIXTURE():
    """контроль Q0 (правило 0): волна A строится, только если Q0 сорвался на 5136 ± 3 с подтверждённым заявленным;
    PASS (сырой вердикт, заявленное не важно), INCONCLUSIVE, срыв вне окна, заявленное не подтверждено - правило 0"""
    for it, ok in ((5132, False), (5133, True), (5136, True), (5139, True), (5140, False), (5200, False), (5050, False)):
        f = DG.wave_a_fix(_res_FIXTURE(Q0=f"FAIL@{it}", Q3="PASS"))
        assert f["q0_reproduces_c5d5"] is ok and f["q0_control_valid"] is ok, it
        assert (f["rule"], f["build_wave_a"]) == ((1, True) if ok else (0, False)), it
        if not ok:
            assert f"FAIL на {it}" in f["q0_control_failure"] and f["next_probe"] == ["повтор Q0 на np 12",
                                                                                    "повтор Q0 на np 16"]
    for decl in (True, None, False):           # Q0 PASS - правило 0, какое бы ни было заявленное
        f = DG.wave_a_fix(_res_FIXTURE(Q0="PASS", Q0_decl=decl, Q3="PASS"))
        assert f["rule"] == 0 and not f["build_wave_a"] and f["q0_control_failure"] == "PASS", decl
        assert f["next_probe"] == ["повтор Q0 на np 12", "повтор Q0 на np 16"]
    f = DG.wave_a_fix(_res_FIXTURE(Q0="FAIL@5136", Q0_decl=False, Q3="PASS"))
    assert f["rule"] == 0 and f["q0_reproduces_c5d5"] is True and "заявленное" in f["q0_control_failure"]
    f = DG.wave_a_fix(_res_FIXTURE(Q0="FAIL@5136", Q0_decl=None, Q1="PASS"))
    assert f["rule"] == 0
    f = DG.wave_a_fix(_res_FIXTURE(Q0="INCONCLUSIVE", Q0_last=5120, Q3="PASS"))                # не дошёл до 5139
    assert f["rule"] == 0 and "журнал кончился на 5120" in f["q0_control_failure"] and "окном" in f["next_probe"][0]
    f = DG.wave_a_fix(_res_FIXTURE(Q0="INCONCLUSIVE", Q0_last=5250, Q3="PASS"))                # прошёл 5139 без срыва
    assert f["rule"] == 0 and "без нарушений до 5250" in f["q0_control_failure"]
    assert f["next_probe"] == ["повтор Q0 на np 12", "повтор Q0 на np 16"]
    f = DG.wave_a_fix(_res_FIXTURE(Q0="FAIL@5200", Q4="FAIL@5150"))                           # было правило 4
    assert f["rule"] == 0 and not f["build_wave_a"] and f["fix_args"] is None
    # механизм: контроль недействителен - толкование помечено, «причинно» по Q3 не пишется
    m = DG.mechanism(_res_FIXTURE(Q0="FAIL@5200", Q3="PASS", Q4="FAIL@5150"))
    assert "контроль не воспроизвёл" in m["Q0"] and "Q3" not in m and "G3@5150" in m["Q4"]
    m = DG.mechanism(_res_FIXTURE(Q0="FAIL@5136", Q3="PASS"))
    assert "Q0" not in m and m["Q3"].startswith("окно ISAT")


def _ev_FIXTURE(log, vid="Q1", code=0, np_=12, run=None, var=True):
    """вердикт варианта по журналу FIXTURE: _status.json с кодом code; _variant.json - план варианта (EXPECT) и run"""
    v = {"requested": dict(DG.EXPECT[vid], np=np_), "run": run or {}} if var else None
    return DG.evaluate(DG.parse_log(log.splitlines()), {"exit_code": code}, v, vid)


def test_probe2_gates_literal():
    """пороги раздела 5 плана пробы 2 буквально (записаны до прогона): правка порога, окна, правила Q5 или ожидания Q0
    видна здесь, а не только по исходу фикстур"""
    num = [(g["id"], g["key"], {k: v for k, v in g.items() if k not in ("id", "key", "text")}) for g in DG.GATES]
    assert num == [("G1", "fatal", {"exit_codes": [0, 32]}), ("G2", "n_hot", {"min": 300, "target": 400}),
                   ("G3", "bounding", {}), ("G4", "thermo", {}),
                   ("G5", "Tmax", {"max": 2300.0, "max_step": 10.0, "step_frozen": "rise"}),
                   ("G6", "p0", {"max": 0.1}), ("G7", "flow_dt", {"min": 1e-7})]
    assert DG.EXCLUDE_ITERS == [5001, 5010] and DG.T_HOT0 == 5000
    assert {k: v for k, v in DG.AFFORD.items() if k != "text"} == dict(max_s_per_iter_np12=20.0, last_iters=100)
    assert {k: v for k, v in DG.Q5_RULE.items() if k != "text"} == dict(iters=20, pope_lines_min=20, ras_model="kEpsilon")
    assert (DG.Q0_EXPECT["iter"], DG.Q0_EXPECT["tol"]) == (5136, 3)
    acc = "\n".join(DG.acceptance())          # тексты ворот (acceptance пакета) несут те же числа
    for s in ("n_hot ≥ 300 (цель 400)", "Tmax ≤ 2300 K", "|ΔTmax| ≤ 10 K", "ΔTmax ≤ +10 K", "≤ 0,1", "≥ 1e-7 с",
              "× np/12 ≤ 20", "последним 100", "pope_lines_in_log ≥ 20", "5136 ± 3", "итерации 5001-5010"):
        assert s in acc, s


def test_probe_digest_thresholds_FIXTURE():
    """каждый порог на границе: ровно на пороге - PASS, чуть за ним - FAIL (у G2 - INCONCLUSIVE); окно 5001-5010;
    ставка - последние 100 итераций; G5 без химии (Q4) - только рост; правило Q5"""
    assert _ev_FIXTURE(_log_FIXTURE(5300))["verdict"] == "PASS"                                     # G2: 300
    assert _ev_FIXTURE(_log_FIXTURE(5299))["summary"] == "INCONCLUSIVE (n_hot 299 < 300)"
    assert _ev_FIXTURE(_log_FIXTURE(5300, T0=2300.0, dT=0.0))["verdict"] == "PASS"                  # G5: 2300 K
    r = _ev_FIXTURE(_log_FIXTURE(5300, T0=2300.5, dT=0.0))
    assert r["summary"] == "FAIL@5011 (Tmax)" and "> 2300" in r["first_violation"]["detail"]
    assert _ev_FIXTURE(_log_FIXTURE(5300, dT=0.0, tmax={5200: 2050.0}))["verdict"] == "PASS"        # G5: ±10 K
    r = _ev_FIXTURE(_log_FIXTURE(5300, dT=0.0, tmax={5200: 2050.5}))
    assert r["summary"] == "FAIL@5200 (Tmax)" and r["first_violation"]["detail"] == "ΔTmax +10.5 K за итерацию"
    r = _ev_FIXTURE(_log_FIXTURE(5300, dT=0.0, tmax={5200: 2029.5}))
    assert r["summary"] == "FAIL@5200 (Tmax)" and r["first_violation"]["detail"] == "ΔTmax -10.5 K за итерацию"
    assert _ev_FIXTURE(_log_FIXTURE(5300, p0={5200: 0.1}))["verdict"] == "PASS"                      # G6: 0,1
    assert _ev_FIXTURE(_log_FIXTURE(5300, p0={5200: 0.1001}))["summary"] == "FAIL@5200 (p0)"
    assert _ev_FIXTURE(_log_FIXTURE(5300, flow={5200: 1e-7}))["verdict"] == "PASS"                   # G7: 1e-7 с
    assert _ev_FIXTURE(_log_FIXTURE(5300, flow={5200: 9.99e-8}))["summary"] == "FAIL@5200 (flow_dt)"
    r = _ev_FIXTURE(_log_FIXTURE(5300, bound=(5010,), p0={5010: 0.9}, flow={5010: 2e-8}))           # окно 5001-5010
    assert r["verdict"] == "PASS" and r["n_violations"] == 0
    assert _ev_FIXTURE(_log_FIXTURE(5300, bound=(5011,)))["summary"] == "FAIL@5011 (bounding)"
    assert _ev_FIXTURE(_log_FIXTURE(5300), code=32)["verdict"] == "PASS"                             # G1: 0 и 32
    assert _ev_FIXTURE(_log_FIXTURE(5300), code=31)["summary"] == "FAIL@5300 (fatal)"
    # по карману: × np/12 ≤ 20 - на np 20 ровно 12 с/итерацию - да, 12,01 - нет
    assert _ev_FIXTURE(_log_FIXTURE(5420, s_iter=12.0), "Q3", np_=20)["affordable"] is True
    r = _ev_FIXTURE(_log_FIXTURE(5420, s_iter=12.01), "Q3", np_=20)
    assert r["affordable"] is False and r["s_per_iter_np12_equiv"] == pytest.approx(12.01 * 20 / 12)
    r = _ev_FIXTURE(_log_FIXTURE(5420, s_iter=lambda n: 30.0 if n <= 5320 else 11.0), "Q3", np_=20)
    assert r["s_per_iter_last"] == pytest.approx(11.0) and r["s_per_iter_span_iters"] == 100        # последние 100
    # G5 без химии (Q4, --frozen): пламя остывает на 12 K за итерацию до 300 K - не нарушение; с химией - нарушение
    cool = _log_FIXTURE(5300, tmax={n: max(300.0, 2040.0 - 12.0 * (n - 5000)) for n in range(5001, 5301)})
    r = _ev_FIXTURE(cool, "Q4", np_=2)
    assert r["verdict"] == "PASS" and r["hot_chemistry"] == "off" and r["n_violations"] == 0
    assert _ev_FIXTURE(cool, "Q1")["summary"] == "FAIL@5011 (Tmax)"
    assert _ev_FIXTURE(cool, "Q4", np_=2, var=False)["verdict"] == "PASS"                    # нет _variant.json - план
    r = _ev_FIXTURE(cool, "Q4", np_=2, run={"hot_chemistry_dict": "on"})                       # словарь важнее
    assert r["summary"] == "FAIL@5011 (Tmax)" and r["hot_chemistry"] == "on"
    rise = {n: max(300.0, 2040.0 - 12.0 * (n - 5000)) for n in range(5001, 5301)}
    assert _ev_FIXTURE(_log_FIXTURE(5300, tmax={**rise, 5200: 310.0}), "Q4", np_=2)["verdict"] == "PASS"
    r = _ev_FIXTURE(_log_FIXTURE(5300, tmax={**rise, 5200: 310.5}), "Q4", np_=2)
    assert r["summary"] == "FAIL@5200 (Tmax)" and r["first_violation"]["detail"] == "ΔTmax +10.5 K за итерацию"
    assert _ev_FIXTURE(_log_FIXTURE(5300, T0=2300.5, dT=0.0), "Q4", np_=2)["summary"] == "FAIL@5011 (Tmax)"
    # Q5: 20 итераций и 20 строк Pope - PASS (код 32 допускается); 19 итераций; 19 строк; не та модель
    assert _ev_FIXTURE(_log_FIXTURE(5020, pope=True), "Q5", np_=2, code=32)["q5"]["verdict"] == "PASS"
    q5 = _ev_FIXTURE(_log_FIXTURE(5019, pope=True), "Q5", np_=2)["q5"]
    assert q5["verdict"] == "FAIL" and q5["reasons"] == ["итераций 19 < 20", "строк popeCorrection 19 < 20"]
    q5 = _ev_FIXTURE(_log_FIXTURE(5020, pope=set(range(5002, 5021))), "Q5", np_=2)["q5"]
    assert q5["verdict"] == "FAIL" and q5["reasons"] == ["строк popeCorrection 19 < 20"]
    q5 = _ev_FIXTURE(_log_FIXTURE(5020, pope=True, ras="kOmegaSST_FIXTURE"), "Q5", np_=2)["q5"]
    assert q5["verdict"] == "FAIL" and q5["reasons"] == ["RASModel в журнале 'kOmegaSST_FIXTURE', нужна kEpsilon"]
    assert "A8 и A9 выходят" in q5["wave_a"]


# =============================================================================================== проба 3
# README камеры, «Проба 3»: сетка m3t (cfd/sandiaD_mesh3.py), холодный старт v3 через цепочку, решатель Pope не от root
# и защита оси в теле C++ (cfd/sandiaD_pope.py), разбор sandiaD_probe3_digest.py, пакет make_jobs_l123.pkg_calib_v3_probe3.
import pwd  # noqa: E402

import sandiaD_mesh3 as M3  # noqa: E402
import sandiaD_probe3_digest as D3  # noqa: E402



def _m3t_ok(s):
    """m3t - ряды 0..n_z-1 m3g: те же ячейки по оси, выход внутри области fdab (z <= 0,5 м)"""
    z3 = M3._m3g_z_edges()
    zt = M._edges(s["length_mm"], s["n_z"], float(s["grading_z"]))
    same = all(abs(a - b) <= 2e-5 * b for a, b in zip(zt, z3[:s["n_z"]]))
    return same and s["length_mm"] <= M3.FDAB_L_MM and sum(z3[:s["n_z"] + 1]) > M3.FDAB_L_MM


def test_mesh_m3t_rows_of_m3g(monkeypatch):
    s = M3.spec("m3t")
    assert s["cells"] == 23520 and s["n_z"] == 294 and s["length_mm"] == 498.694 and s["base_mesh"] == "m3g"
    assert s["n_r"] == M.spec("m3g")["n_r"] and s["grading_r"] == M.spec("m3g")["grading_r"]
    assert _m3t_ok(s)
    t = M3.block_mesh_dict("m3t")
    assert "(16 1 294) simpleGrading (0.5 1 16.98049284)" in t and "(0 0 498.694)" in t and "sandiaD_mesh3.py" in t
    assert M3.face_centres_r("m3t") == M.face_centres_r("m3g") and M3.base_mesh("m3t") == "m3g"
    for m in M.MESHES:                               # сетки v3 - байт в байт как sandiaD_mesh.py (он закреплён в L1)
        assert M3.block_mesh_dict(m) == M.block_mesh_dict(m) and M3.spec(m) == M.spec(m)
    assert M.spec is M3._SPEC0                       # подмена на время вызова снята
    with pytest.raises(ValueError):
        M3.spec("m3x_FIXTURE")
    # мутации: на ряд больше - выход за область fdab (хвост со значениями 0.orig вернулся); ряд меньше - шов внутри
    monkeypatch.setattr(M3, "M3T_ROWS", 295)
    assert not _m3t_ok(M3.spec("m3t"))
    monkeypatch.setattr(M3, "M3T_ROWS", 293)
    assert not _m3t_ok(M3.spec("m3t"))


def test_v3_m3t_setup_reads_back(stub):
    env, out = stub
    r = _sh(env, out, "--calib", "v3", "--c1", "1.52", "--mesh", "m3t", "--init", "fdab", "--setup-only")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = _variant(out, "SandiaD3_kE_C1_1.52_m3t_tdac_EDC05")
    assert v["requested"]["mesh"] == "m3t" and v["mesh"]["cells_expected"] == 23520 == v["mesh"]["cells_checkMesh"]
    assert json.loads((d / "_v3_mesh.json").read_text())["base_mesh"] == "m3g"
    assert re.search(r"\(\s*16\s+1\s+294\s*\)\s*simpleGrading", _txt(d / "system" / "blockMeshDict"))
    s0 = INL.readback(d, "m3g")["readback_0orig"]         # вход - как у m3g (второй способ: файлы кейса)
    assert s0["U"]["inletCH4"]["type"] == "fixedProfile" and s0["U"]["inletPilot"]["type"] == "fixedProfile"
    assert v["init_fields"]["how"].startswith("mapFields") and "SandiaD_C1_1.44" in v["init_fields"]["how"]
    assert _sh(env, out / "x", "--calib", "v3", "--c1", "1.52", "--mesh", "m3x", "--setup-only").returncode == 2


def test_v3_cold_init_setfields_and_phases(stub, tmp_path):
    """холодный старт v3: 0.orig + setFields (коробка учебника на сетке v3 ячеек не выбирает - число в начальных полях),
    фаза без химии --cold итераций, затем с химией; chemistry_from = --cold"""
    env, out = stub
    args = ("--calib", "v3", "--c1", "1.52", "--init", "cold", "--cold", "6", "--hot", "4", "--write", "2", "--np", "2")
    r = _sh(env, out, *args)
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = _variant(out, "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05")
    assert "    Selected 0/25600 cells" in (d / "log.setFields").read_text()           # заглушка - строка v2512
    assert v["requested"]["init"] == "cold" and v["requested"]["cold_iters"] == 6 and v["times"]["chemistry_from"] == 6
    assert v["init_fields"]["how"] == ("0.orig + setFields (учебник); setFields выбрал ячеек: 0 (коробка setFieldsDict "
                                       "учебника - трубка z < 0)")
    assert (d / "log.reactingFoam.cold.gz").exists() or (d / "log.reactingFoam.cold").exists()
    assert v["run"]["kept_times"] and min(v["run"]["kept_times"]) > 6 and v["run"]["last_time"] == 10
    assert re.search(r"(?m)^\s*chemistry\s+on\s*;", _txt(d / "constant" / "chemistryProperties"))
    assert v["run"]["solver_user"] is None                 # kEpsilon - решатель от текущего пользователя
    # число не нулевое (FIXTURE 100/5170 - строка log.setFields fdab l.39) - в начальных полях 100
    e100 = dict(env, FIXTURE_SETFIELDS_SELECTED="100/5170")
    assert _sh(e100, out / "n100", *args).returncode == 0
    how = _variant(out / "n100", "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05")[1]["init_fields"]["how"]
    assert "setFields выбрал ячеек: 100 (" in how, how
    # мутация: прежний разбор «Selected N cells» (без «/M» v2512) - всегда 0
    sh = _mutated_cfd(tmp_path / "m", [])
    s = sh.read_text(encoding="utf-8")
    new = "grep -oE 'Selected [0-9]+(/[0-9]+)? cells' log.setFields || true) | awk '{split($2, a, \"/\"); s += a[1]}"
    assert s.count(new) == 1
    sh.write_text(s.replace(new, "grep -oE 'Selected [0-9]+ cells' log.setFields || true) | awk '{s += $2}"),
                  encoding="utf-8")
    assert _sh(e100, out / "m", *args, script=sh).returncode == 0
    how = _variant(out / "m", "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05")[1]["init_fields"]["how"]
    assert "setFields выбрал ячеек: 0 (" in how


def test_chain_v3_cold_init_dry_run(tmp_path):
    out = tmp_path / "FIXTURE_out"
    base = ["bash", str(CHAIN3), "--c1", "1.52", "--tag", "r1", "--np", "32", "--hot-a", "900", "--dry-run", "--out",
            str(out)]
    r = subprocess.run(base + ["--init", "cold", "--cold", "5300", "--mesh", "m3t"], capture_output=True, text=True,
                       timeout=60)
    assert r.returncode == 0, r.stderr
    assert "--init cold --cold 5300 --hot 900" in r.stdout and "--mesh m3t" in r.stdout
    assert "--name SandiaD3_kE_C1_1.52_m3t_tdac_EDC05_r1" in r.stdout
    r = subprocess.run(base + ["--init", "cold"], capture_output=True, text=True, timeout=60)
    assert r.returncode == 0 and "--init cold --hot 900" in r.stdout          # без --cold - 1500 calib_sandiaD.sh
    for bad in (["--init", "fdab", "--cold", "100"], ["--init", "cold", "--cold", "0"], ["--init", "cold", "--cold",
                                                                                        "x"]):
        assert subprocess.run(base + bad, capture_output=True, timeout=60).returncode == 2, bad
    # мутация: прежний список --init цепочки (без cold) - отказ, как до пробы 3 (код 2)
    mut = tmp_path / "FIXTURE_chain.sh"
    t = CHAIN3.read_text(encoding="utf-8")
    assert t.count('fdab|cold|map:?*:?*|case:?*) ;;') == 1
    mut.write_text(t.replace('fdab|cold|map:?*:?*|case:?*) ;;', 'fdab|map:?*:?*|case:?*) ;;'), encoding="utf-8")
    shutil.copy(CFD / "calib_sandiaD.sh", tmp_path / "calib_sandiaD.sh")
    assert subprocess.run(["bash", str(mut)] + base[2:] + ["--init", "cold"], capture_output=True,
                          timeout=60).returncode == 2


def test_pope_axis_guard_entry():
    """тело поправки Pope пробы 3: пропуск r < 3 r оси, |chi| ≤ 1, chi < 0 - в диагональ; строка журнала начинается
    как прежде (счёт строк calib_sandiaD.sh и разбор)"""
    e = POPE.POPE_ENTRY
    assert POPE.guard_marks(e) == dict(r_floor=True, chi_clip=True, implicit_sink=True, no_small_guard=True)
    assert POPE.guard_marks(INL.POPE_ENTRY) == dict(r_floor=False, chi_clip=False, implicit_sink=False,
                                                    no_small_guard=False)
    assert POPE.pope_missing(e) == [] and e.count("{") == e.count("}")
    assert "const scalar rMin = 3.0*rAxis;" in e and "const scalar chiMax = 1.0;" in e
    assert "reduce(rAxis, minOp<scalar>());" in e and "Sp[i] = rho[i]*Ceps3*chi*ei/ki;" in e
    assert "S[i] = rho[i]*Ceps3*chi*sqr(ei)/ki;" in e and "eqn.source() -= S*V;" in e
    line = "popeCorrection: Ceps3 0.79 max|S| 12.5 max|Sp| 3.1 rMin 0.00062 skipped 588 clipped 0"
    assert DG.RE_POPE.match(line) and D3.RE_POPE3.match(line).groups() == ("588", "0")
    assert re.search(r'^popeCorrection: ', line)                                 # calib_sandiaD.sh run_record
    # мутации: каждая правка по отдельности ловится признаком
    for old, new, key in (("if (r < rMin)", "if (r < SMALL)", "r_floor"), ("if (mag(chi) > chiMax)", "if (false)",
                                                                          "chi_clip"),
                          ("eqn.diag() += Sp*V;", "eqn.source() -= Sp*V;", "implicit_sink")):
        assert e.count(old) == 1
        g = POPE.guard_marks(e.replace(old, new))
        assert g[key] is False, key


def test_v3_pope_guard_readback_and_mutation(stub, tmp_path):
    env, out = stub
    args = ("--calib", "v3", "--turb", "kEpsilonPope", "--c1", "1.52", "--setup-only")
    r = _sh(env, out / "ok", *args)
    assert r.returncode == 0, r.stderr[-1500:]
    d = out / "ok" / "SandiaD3_kEP_C1_1.52_m3g_tdac_EDC05"
    g = [x[2] for x in _rows(d) if x[1] == "popeCorrection.guard"]
    assert g == ["if (r < rMin)", "if (mag(chi) > chiMax)", "eqn.diag() += Sp*V"]
    fo = (d / "constant" / "fvOptions").read_text(encoding="utf-8")
    assert "if (r < SMALL)" not in fo and POPE.guard_marks(fo)["r_floor"] is True
    rb = POPE.readback(d, "m3g")["readback_0orig"]["fvOptions"]["guard"]
    assert all(rb.values()), rb
    # мутация: тело без защиты оси (прежняя проверка r < SMALL) - кейс не собирается, код 21
    sh = _mutated_cfd(tmp_path / "m", [('            if (r < rMin)\n', '            if (r < SMALL)\n')])
    assert "if (r < SMALL)" in (sh.parent / "sandiaD_pope.py").read_text(encoding="utf-8")
    r = _sh(env, out / "m", *args, script=sh)
    assert r.returncode == 21 and "защиты оси" in r.stderr, r.stderr[-1500:]


SETPRIV_FIXTURE = r'''#!/usr/bin/env python3
"""FIXTURE setpriv: пишет ключи в $FIXTURE_PRIV_LOG и запускает команду после ключей «--...» (без смены пользователя);
FIXTURE_PRIV_FAIL - начало команды (после env и её присваиваний), которую «пользователь» выполнить не может (код 1)"""
import os, sys
a = sys.argv[1:]
open(os.environ["FIXTURE_PRIV_LOG"], "a").write(" ".join(a) + "\n")
i = next(k for k, x in enumerate(a) if not x.startswith("--"))
cmd = a[i:]
j = 1 if cmd and cmd[0] == "env" else 0
while j and j < len(cmd) and "=" in cmd[j]:
    j += 1
bad = os.environ.get("FIXTURE_PRIV_FAIL", "").split()
if bad and cmd[j:j + len(bad)] == bad:
    sys.exit(1)
os.execvp(cmd[0], cmd)
'''
CHOWN_FIXTURE = r'''#!/usr/bin/env python3
"""FIXTURE chown: пишет ключи и число каталогов processor* в цели (chown после decomposePar - они уже есть)"""
import glob, os, sys
n = len(glob.glob(os.path.join(sys.argv[-1], "processor*")))
open(os.environ["FIXTURE_PRIV_LOG"] + ".chown", "a").write(" ".join(sys.argv[1:]) + f" processors={n}\n")
'''


def _foam_src_FIXTURE(root, missing=()):
    """дерево $FOAM_SRC с заголовками, которые проверяет подготовка Pope под root (FIXTURE; missing - без них)"""
    for h in ("finiteVolume/lnInclude/fvCFD.H", "finiteVolume/lnInclude/fvc.H", "OpenFOAM/lnInclude/label.H",
              "meshTools/lnInclude/meshTools.H"):
        if h in missing or h.rsplit("/", 1)[0] in missing:
            continue
        (root / h).parent.mkdir(parents=True, exist_ok=True)
        (root / h).write_text("// FIXTURE\n")
    return root


def _priv_env(env, tmp_path, tools=("setpriv", "chown", "wmake", "g++"), missing=()):
    try:
        pw = pwd.getpwnam("nobody")
    except KeyError:
        pytest.skip("нет пользователя nobody")
    foam_src = _foam_src_FIXTURE(tmp_path / "FIXTURE_foam_src", missing)
    b = tmp_path / "FIXTURE_priv_bin"
    b.mkdir(exist_ok=True)
    src = dict(setpriv=SETPRIV_FIXTURE, chown=CHOWN_FIXTURE, wmake="#!/bin/sh\nexit 0\n", **{"g++": "#!/bin/sh\nexit 0\n"})
    for n in tools:
        p = b / n
        p.write_text(src[n].replace("#!/usr/bin/env python3", "#!" + sys.executable, 1))
        p.chmod(p.stat().st_mode | stat.S_IEXEC)
    log = tmp_path / "FIXTURE_priv.log"
    return dict(env, PATH=f"{b}{os.pathsep}{env['PATH']}", CALIB_EUID="0", CALIB_SOLVER_USER="nobody",
                FIXTURE_PRIV_LOG=str(log), FOAM_SRC=str(foam_src)), log, pw


def _ran_unprivileged(log, uid):
    """решатель шёл через setpriv к uid: mpirun ... reactingFoam -parallel после --reuid/--regid/--clear-groups"""
    if not log.exists():
        return False
    return any(f"--reuid={uid}" in ln and "--clear-groups" in ln and "reactingFoam" in ln
               for ln in log.read_text().splitlines())


def test_v3_pope_solver_not_root(stub, tmp_path):
    """Q5 пробы 2: dynamicCode v2512 не собирает код кейса под euid 0 - решатель kEpsilonPope под root идёт через setpriv
    к непривилегированному пользователю (chown каталога кейса после decomposePar); kEpsilon - как раньше"""
    env, out = stub
    penv, log, pw = _priv_env(env, tmp_path)
    r = _sh(penv, out, "--calib", "v3", "--turb", "kEpsilonPope", "--c1", "1.52", "--hot", "4", "--write", "2", "--np",
            "2")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = _variant(out, "SandiaD3_kEP_C1_1.52_m3g_tdac_EDC05")
    assert _ran_unprivileged(log, pw.pw_uid), log.read_text() if log.exists() else "нет журнала setpriv"
    assert any("mpirun --bind-to none --oversubscribe -np 2 reactingFoam -parallel" in ln
               for ln in log.read_text().splitlines())
    ch = Path(str(log) + ".chown").read_text().split()
    assert ch[:3] == ["-R", f"{pw.pw_uid}:{pw.pw_gid}", str(d)] and ch[3] == "processors=2"
    ph = list(json.loads((d / "_status.json").read_text())["phases_s"])
    assert ph.index("decompose") < ph.index("nonroot") < ph.index("hot"), ph
    assert v["run"]["solver_user"] == "nobody" and (d / "_solver_user").read_text().split()[0] == "nobody"
    # kEpsilon под тем же «root» - без setpriv
    log.unlink()
    r = _sh(penv, out / "kE", "--calib", "v3", "--c1", "1.52", "--hot", "4", "--write", "2", "--np", "2")
    assert r.returncode == 0 and not _ran_unprivileged(log, pw.pw_uid)
    # мутация: решатель без setpriv (RUN_AS пуст) - признак «шёл не от root» пропадает
    sh = _mutated_cfd(tmp_path / "m", [])
    t = sh.read_text(encoding="utf-8")
    old = '  RUN_AS=(setpriv --reuid="$SU_UID" --regid="$SU_GID" --clear-groups env HOME="$D" USER="$SOLVER_USER")\n'
    assert t.count(old) == 1
    sh.write_text(t.replace(old, "  RUN_AS=()\n"), encoding="utf-8")
    r = _sh(penv, out / "m", "--calib", "v3", "--turb", "kEpsilonPope", "--c1", "1.52", "--hot", "4", "--write", "2",
            "--np", "2", script=sh)
    assert r.returncode == 0 and not _ran_unprivileged(log, pw.pw_uid)
    # мутация: блок «не root» (с chown) до decomposePar - processor* ещё нет, их хозяин остался бы root
    dec = ('if [ "$NP" -gt 1 ]; then\n  phase decompose\n  decomposePar -force > log.decomposePar 2>&1 || fail 30 '
           '"decomposePar"\nfi\n')
    end = '  echo "$SOLVER_USER $SU_UID:$SU_GID" > _solver_user\nfi\n'
    assert t.count(dec) == 1 and t.count(end) == 1 and t.index(dec) < t.index(end)
    sh.write_text(t.replace(dec, "").replace(end, end + dec), encoding="utf-8")
    Path(str(log) + ".chown").unlink()
    r = _sh(penv, out / "m2", "--calib", "v3", "--turb", "kEpsilonPope", "--c1", "1.52", "--hot", "4", "--write", "2",
            "--np", "2", script=sh)
    ch = Path(str(log) + ".chown").read_text().split()
    d2 = out / "m2" / "SandiaD3_kEP_C1_1.52_m3g_tdac_EDC05"
    ph = list(json.loads((d2 / "_status.json").read_text())["phases_s"])
    assert ch[3] == "processors=0" and ph.index("nonroot") < ph.index("decompose"), (ch, ph)


def test_v3_pope_solver_user_root_refused(stub, tmp_path):
    """пользователь решателя с uid 0 (CALIB_SOLVER_USER=root) - код 28 до счёта; мутация без этой проверки - счёт от root"""
    env, out = stub
    penv, log, pw = _priv_env(env, tmp_path)
    args = ("--calib", "v3", "--turb", "kEpsilonPope", "--c1", "1.52", "--hot", "4", "--write", "2", "--np", "2")
    r = _sh(dict(penv, CALIB_SOLVER_USER="root"), out, *args)
    assert r.returncode == 28 and "root" in r.stderr, r.stderr[-1500:]
    st = json.loads((out / "SandiaD3_kEP_C1_1.52_m3g_tdac_EDC05" / "_status.json").read_text())
    assert st["exit_code"] == 28 and st["phase"] == "nonroot" and not log.exists()
    sh = _mutated_cfd(tmp_path / "m", [])
    t = sh.read_text(encoding="utf-8")
    guard = '  [ "$SU_UID" != 0 ] || fail 28 "пользователь решателя $SOLVER_USER - root"\n'
    assert t.count(guard) == 1
    sh.write_text(t.replace(guard, ""), encoding="utf-8")
    r = _sh(dict(penv, CALIB_SOLVER_USER="root"), out / "m", *args, script=sh)
    assert r.returncode == 0 and _ran_unprivileged(log, 0)          # без проверки - решатель «не от root» с uid 0


def test_v3_pope_root_preflight_code_28(stub, tmp_path):
    env, out = stub
    penv, log, pw = _priv_env(env, tmp_path, tools=("setpriv", "chown", "g++"))          # без wmake
    sysp = os.pathsep.join(x for x in penv["PATH"].split(os.pathsep) if shutil.which("wmake", path=x) is None)
    if shutil.which("wmake", path=sysp):
        pytest.skip("wmake в системе")
    r = _sh(dict(penv, PATH=sysp), out, "--calib", "v3", "--turb", "kEpsilonPope", "--c1", "1.52", "--hot", "4",
            "--write", "2", "--np", "2")
    assert r.returncode == 28 and "нет wmake" in r.stderr, r.stderr[-1500:]
    st = json.loads((out / "SandiaD3_kEP_C1_1.52_m3g_tdac_EDC05" / "_status.json").read_text())
    assert st["exit_code"] == 28 and st["phase"] == "nonroot"
    assert not log.exists()                                                  # до счёта - решатель не запускался


def _probe2_run_FIXTURE(run):
    _case_FIXTURE(run, "Q0", _log_FIXTURE(5137, bound=(5136,), fatal=5137, tmax={5136: 3000.0}, p0={5136: 0.98},
                                          flow={5136: 2.05e-8}), 30, 12)
    _case_FIXTURE(run, "Q1", _log_FIXTURE(5420, p0={5110: 0.179}), 0, 12)
    _case_FIXTURE(run, "Q2", _log_FIXTURE(5150, p0={5010: 0.2, 5011: 0.15}), 0, 12, mesh="m2p")   # граница 5001-5010
    _case_FIXTURE(run, "Q3", _log_FIXTURE(5420, s_iter=11.0), 0, 20)
    _case_FIXTURE(run, "Q4", _log_FIXTURE(5278, s_iter=4.8, p0={5064: 0.100097}, dT=-0.3), 30, 2)
    _case_FIXTURE(run, "Q5", _log_FIXTURE(5001, s_iter=60.0, fatal=5001, rank=1), 30, 2)
    return run


FROZEN_PROBE2_DIGEST = HERE / "calib_aws" / "20261207T032543Z-6ec0" / "sandiaD_probe_digest_8fd6da0.py"


def test_probe2_digest_output_unchanged(tmp_path):
    """разбор пробы 2 после правок пробы 3 (параметры t_hot0 и exclude_hi с прежними значениями по умолчанию) даёт тот же
    вывод, что код, по которому записан probe2_results.json прогона 6ec0 (замороженная копия рядом с итогом; её sha256 =
    code.sha256 итога - связь итога с кодом без истории git: коммит 8fd6da0 в main не попадёт), кроме суммы своего кода"""
    import hashlib
    p2 = json.loads((FROZEN_PROBE2_DIGEST.parent / "probe2_results.json").read_text(encoding="utf-8"))
    assert hashlib.sha256(FROZEN_PROBE2_DIGEST.read_bytes()).hexdigest() == p2["code"]["sha256"]
    assert p2["code"]["file"] == "routes/gtu/combustor/sandiaD_probe_digest.py"
    old = tmp_path / "FIXTURE_old" / "sandiaD_probe_digest.py"          # имя - как при записи итога (сумма своего кода)
    old.parent.mkdir()
    shutil.copyfile(FROZEN_PROBE2_DIGEST, old)
    run = _probe2_run_FIXTURE(tmp_path / "FIXTURE_run")
    outs = {}
    for k, script in (("old", old), ("new", HERE / "sandiaD_probe_digest.py")):
        o = tmp_path / f"FIXTURE_{k}.json"
        p = subprocess.run([sys.executable, str(script), "--run-dir", str(run), "--out", str(o)], capture_output=True,
                           text=True, timeout=120)
        assert p.returncode == 0, p.stderr
        outs[k] = json.loads(o.read_text(encoding="utf-8"))
    assert outs["old"]["code"]["sha256"] == p2["code"]["sha256"] != outs["new"]["code"]["sha256"]
    for k in outs:
        outs[k]["code"].pop("sha256")
    assert outs["old"] == outs["new"]
    assert outs["new"]["variants"]["Q4"]["summary"] == "FAIL@5064 (p0)" and len(outs["new"]["variants"]) == 6
    assert outs["new"]["variants"]["Q2"]["first_violation"]["iter"] == 5011      # 5010 - переходный участок, 5011 - нет


def _log3_FIXTURE(t0, last, **kw):
    """журнал _log_FIXTURE с началом счёта с химией t0 (а не 5000): номера итераций и ключи словарей сдвинуты"""
    sh = t0 - 5000
    for k in ("p0", "tmax", "flow"):
        if kw.get(k):
            kw[k] = {n - sh: v for n, v in kw[k].items()}
    if kw.get("bound"):
        kw["bound"] = tuple(n - sh for n in kw["bound"])
    if kw.get("fatal"):
        kw["fatal"] -= sh
    if isinstance(kw.get("pope"), (set, tuple, list)):
        kw["pope"] = {n - sh for n in kw["pope"]}
    log = _log_FIXTURE(last - sh, **kw)
    return re.sub(r"(?m)^Time = (\d+)$", lambda m: f"Time = {int(m.group(1)) + sh}", log)


def _case3_FIXTURE(run, vid, log, code, *, t0=5000, cold_log=None, run_rec=None, phase=None, probes=None, final=None,
                   **req):
    """кейс пробы 3 (FIXTURE): _status.json, _variant.json, журналы; probes - аргументы _probes_FIXTURE (T(t, точка),
    времена, каталог времени), final - аргументы _final_sample_FIXTURE (время, T оси, T вне оси)"""
    c = D3.CASE[vid]
    turb = "kEP" if c.get("turb") == "kEpsilonPope" else "kE"
    d = run / f"calib-sandiaD-v3-probe3-{c['machine'].lower()}" / f"SandiaD3_{turb}_C1_1.52_{c.get('mesh', 'm3g')}_tdac_EDC05_{c['tag']}"
    d.mkdir(parents=True)
    ph = phase or ("done" if code in (0, 32) else "hot")
    (d / "_status.json").write_text(json.dumps(dict(case=d.name, phase=ph, exit_code=code, wall_s=1234)),
                                    encoding="utf-8")
    rq = dict(D3.EXPECT[vid], np=c["np"], **req)
    (d / "_variant.json").write_text(json.dumps(dict(requested=rq, times=dict(chemistry_from=t0),
                                                     run=dict(hot_chemistry_dict=rq["hot_chemistry"], **(run_rec or {})))),
                                     encoding="utf-8")
    with gzip.open(d / "log.reactingFoam.gz", "wt") as fh:
        fh.write(log)
    if cold_log is not None:
        with gzip.open(d / "log.reactingFoam.cold.gz", "wt") as fh:
            fh.write(cold_log)
    if probes is not None:
        _probes_FIXTURE(d, *probes)
    if final is not None:
        _final_sample_FIXTURE(d, *final)
    return d


def _probes_FIXTURE(d, T_of, times, t_dir=None, missing=(), extra_lines=()):
    """postProcessing/flameProbes/<t_dir>/T в форме probes v2512 (FIXTURE): шапка «# Probe N (x y z)», строка номеров,
    «# Time», затем «время T0 T1 ...»; T_of(t, точка) -> T; missing - номера точек со значением-заглушкой -1e300"""
    pts = D3.probe_points()
    times = list(times)
    p = d / "postProcessing" / D3.PROBES["name"] / f"{(times[0] - 10 if t_dir is None else t_dir):g}"
    p.mkdir(parents=True, exist_ok=True)
    L = [f"# Probe {q['i']} ({q['x']:.6g} 0 {q['z']:.6g})" for q in pts]
    L += ["#           Probe " + " ".join(f"{q['i']:>12}" for q in pts), "#            Time"]
    L += [f"{t:>16g} " + " ".join("-1e+300" if q["i"] in missing else f"{T_of(t, q):12.6g}" for q in pts)
          for t in times]
    (p / "T").write_text("\n".join(L + list(extra_lines)) + "\n")
    return p


def _flame_FIXTURE(at, *, near=None, axis_only=False, lost_at=None, no_off45=False):
    """T(t, точка) FIXTURE: станции z/D ≥ 30 и reach - 1800 K с итерации at (до lost_at), z/D 7,5 и 15 - с near;
    иначе 600 K; axis_only - вне оси холодно (горячая точка только в осевом ряду); no_off45 - вне оси при z/D 45 холодно"""
    def T(t, q):
        far = q["station"] in ("zD30", "zD37.5", "zD45", "reach")
        hot = (t >= at and (lost_at is None or t < lost_at)) if far else (near is not None and t >= near)
        if q["kind"] == "off" and (axis_only or (no_off45 and q["station"] == "zD45")):
            hot = False
        return 1800.0 if hot else 600.0
    return T


def _final_sample_FIXTURE(d, time, T_axis, T_off, func="sampleSandia"):
    """выборка sets последней записи (setFormat raw: distance, затем поля; имена полей - из имени файла) - FIXTURE;
    у Radial точки r < 6,2e-4 м (два осевых ряда) - 2500 K: в счёт идти не должны"""
    p = d / "postProcessing" / func / f"{time:g}"
    p.mkdir(parents=True, exist_ok=True)
    (p / "Centerline_T_CO_CO2.xy").write_text("\n".join(
        f"{z:.6g} {(T_axis if 0.2 <= z <= 0.34 else 600.0):.6g} 0.01 0.1" for z in (i * 0.001 for i in range(501)))
        + "\n")
    for zd, rmax in ((30, 0.042), (45, 0.056)):
        (p / f"Radial_{zd}_T_CO_CO2.xy").write_text("\n".join(
            f"{r:.6g} {(T_off if r >= 6.2e-4 else 2500.0):.6g} 0.01 0.1" for r in (i * rmax / 99 for i in range(100)))
            + "\n")
    return d


def _cold3_FIXTURE(tmp, last, T_of=None, *, t0=5300, final=None, code=0, upto=None, **log_kw):
    """R1 (холодный старт): журнал с химией t0..last и flameProbes FIXTURE каждые 10 итераций до upto (по умолчанию
    last) -> evaluate с probes из файлов (read_probes)"""
    import tempfile
    d = Path(tempfile.mkdtemp(dir=tmp, prefix="FIXTURE_pr"))
    if T_of is not None:
        _probes_FIXTURE(d, T_of, range(t0 + 10, (upto or last) + 1, 10), t0)
    st = {"exit_code": code, "phase": "done" if code in (0, 32) else "hot"}
    return D3.evaluate(_log3_FIXTURE(t0, last, **log_kw).splitlines(), "FIXTURE", st, None, "R1", t0=t0,
                       probes=D3.read_probes(d), final=final)


POPE3_LINE_FIXTURE = "popeCorrection: Ceps3 0.79 max|S| 12.5 max|Sp| {} rMin 0.00062 skipped 588 clipped 0"


def _pope3_log_FIXTURE(last=5030, sp="3.1", line=POPE3_LINE_FIXTURE):
    return _log_FIXTURE(last, s_iter=60.0).replace("\nExecutionTime", "\n" + line.format(sp) + "\nExecutionTime")


def test_probe3_digest_FIXTURE(tmp_path):
    run = tmp_path / "FIXTURE_run"
    _case3_FIXTURE(run, "R0", _log_FIXTURE(5137, bound=(5136,), fatal=5137, tmax={5136: 3000.0}, p0={5136: 0.98},
                                           flow={5136: 2.05e-8}), 30)
    # холодный старт: 5300 без химии, 2100 с химией; на воспламенении (до 5600) bounding ε и ΔTmax 40 K - не срыв и не
    # строгие ворота; пламя по flameProbes установилось на 6800 и держится до последней записи 7400
    cold = _log3_FIXTURE(0, 30, s_iter=0.3, T0=1880.0, dT=0.0)
    _case3_FIXTURE(run, "R1", _log3_FIXTURE(5300, 7400, s_iter=4.0, bound=(5350,), tmax={5400: 1900.0, 5401: 1940.0})
                   + "\nEnd\n", 0, t0=5300, cold_log=cold, cold_iters=5300,
                   probes=(_flame_FIXTURE(6800, near=5700), range(5310, 7401, 10), 5300),
                   final=(7400, 1800.0, 1700.0))
    _case3_FIXTURE(run, "R11", _log_FIXTURE(5200), 0)                      # 200 итераций без признаков - SHORT
    _case3_FIXTURE(run, "R3", _log_FIXTURE(5400, p0={5100: 0.2}), 0)       # строгая G6 нарушена, срыва нет
    _case3_FIXTURE(run, "R7", _pope3_log_FIXTURE(), 0, run_rec=dict(solver_user="nobody"))
    _case3_FIXTURE(run, "R8", _log_FIXTURE(5278, s_iter=4.8, p0={5064: 0.100097}, dT=-0.3)
                   + "mpirun noticed that process rank 1 with PID 0 on node FIXTURE exited on signal 9 (Killed).\n", 30)
    (run / "setup" / "setup_N_m3t").mkdir(parents=True)
    (run / "setup" / "setup_N_m3t" / "_status.json").write_text('{"exit_code": 0}', encoding="utf-8")
    out = tmp_path / "FIXTURE_probe3_results.json"
    assert D3.main(["--run-dir", str(run), "--out", str(out)]) == 0
    res = json.loads(out.read_text(encoding="utf-8"))
    v = res["variants"]
    assert res["schema"] == D3.SCHEMA and sorted(v, key=lambda k: int(k[1:])) == ["R0", "R1", "R3", "R7", "R8", "R11"]
    assert res["missing"] == ["R4", "R5", "R9", "R10"] and "R6" not in D3.CASE and "R2" not in D3.CASE
    assert res["flame"] == D3.FLAME and res["axis_mode"] == json.loads(json.dumps(D3.AXIS_MODE))
    assert res["axis_mode_by_variant"] == dict(R0=False, R1=False, R3=False, R7=False, R8=False, R11=False)
    assert res["probes"] == json.loads(json.dumps(D3.PROBES)) and res["ignition_check"] == D3.IGNITION_CHECK
    r0 = v["R0"]
    assert r0["verdict"] == "COLLAPSE" and r0["first_collapse"]["mark"] == "K3" and r0["first_collapse"]["iter"] == 5136
    assert r0["collapse_marks"] == {"K1": 1, "K3": 1, "K4": 1, "K5": 1, "K6": 1}
    assert r0["strict"]["first_violation"]["iter"] == 5136 and r0["termination"]["kind"] == "fatal"
    assert r0["flame"] is None and r0["ignition_check"] is None and r0["rate_profile"] is None
    r1 = v["R1"]
    assert r1["verdict"] == "SURVIVED" and r1["chemistry_from"] == 5300 and r1["exclude_to"] == 5600
    assert r1["ignition_marks"] == {"K3": 1} and r1["collapse_marks"] == {} and r1["strict"]["verdict"] == "PASS"
    assert r1["survive_from"] == 6800 and r1["survive_iters"] == 600
    fl = r1["flame"]
    assert fl["established"] and fl["established_iter"] == 6800 and fl["held_to_end"] and fl["after_established"] == 600
    assert fl["arrival"]["station_arrival"]["zD7.5"] == 5700 and fl["arrival"]["station_arrival"]["reach"] == 6800
    assert fl["final_sample"]["ok"] and fl["final_sample"]["time"] == 7400 and fl["final_sample_disagrees"] is False
    assert fl["final_sample"]["zD30"] == 1700.0 and fl["final_sample"]["axis_points"] == 109
    assert r1["ignition_check"]["verdict"] == "PASS" and r1["ignition_check"]["expected_verdict"] == "IGNITION_ONLY"
    assert r1["rate_profile"][0][:3] == [5301, 5801, 4.0] and len(r1["rate_profile"]) == 5
    assert r1["s_per_iter_last"] == pytest.approx(4.0) and r1["cold_phase"]["last_iter"] == 30
    assert r1["cold_phase"]["s_per_iter_last"] == pytest.approx(0.3) and r1["termination"]["kind"] == "end"
    assert v["R11"]["verdict"] == "SHORT" and v["R11"]["survive_iters"] == 190 and v["R11"]["declared_ok"] is True
    assert v["R3"]["verdict"] == "SURVIVED" and v["R3"]["strict"]["verdict"] == "FAIL" \
        and v["R3"]["strict"]["per_gate"] == {"G6": 1}
    assert v["R7"]["pope"] == dict(verdict="PASS", reasons=[], wave_a="A8 и A9 возвращаются в волну A")
    assert v["R7"]["pope_skipped_max"] == 588 and v["R7"]["solver_user"] == "nobody" and v["R7"]["pope_guard_lines"] == 30
    assert v["R7"]["pope_build_failed"] is False and v["R3"]["pope_build_failed"] is None
    r8 = v["R8"]          # Q4 повтор: G6 0,100097 - строгая FAIL; код 30 после сигнала 9 без числового признака - окончание
    assert r8["strict"]["first_violation"]["gate"] == "G6" and r8["verdict"] == "TERMINATED"
    assert r8["first_collapse"]["mark"] == "K2" and r8["termination"]["kind"] == "signal" and r8["termination"]["signal"] == 9
    assert r8["summary"] == "TERMINATED@5278 (signal, код 30)"
    w = res["wave_a_rule3"]          # R1 дожил на np 44: волна A - только после повтора его записи на np 12
    assert w["rule"] == 1 and w["variant"] == "R1" and w["fix_args"] == "--init cold --cold 5300" and not w["build_wave_a"]
    assert w["confirm"]["np"] == 12 and w["confirm"]["args"].startswith("--init case:") and "6800" in w["reason"]
    assert w["r0_control_valid"] is True and w["survived"] == ["R1", "R3"] and w["r1_flame_established"] is True
    assert w["r11_verdict"] == "SHORT" and w["axis_mode_flagged"] == []
    m = res["mechanism"]
    assert m["H1/H2"].startswith("без отображения") and m["H2"].startswith("без хвоста")
    # круг 6 (PAST_R0): R11 SHORT на 5200 - на 64 итерации дальше срыва контроля 5136 (порог 50) - не «вывода нет»
    assert "не разделены" in m["H2"] and m["axis_mode"].startswith("мода периода 2")
    assert m["H5"].startswith("R11 SHORT: пережил точку срыва контроля R0 (5136) на 64 итераций") and "вывода нет" not in m["H5"]
    assert "слабее SURVIVED" in m["H5"] and "дважды за итерацию" in m["H5"] and "PROBE4_H5_REPEAT" in m["H5"]
    assert res["past_r0"] == dict(R3=None, R11=64) and res["partial"] is None and res["machines"]["missing"] == []
    assert res["round6"] == json.loads(json.dumps(D3.ROUND6)) and res["acceptance_round6"] == D3.acceptance_round6()
    # круг 7 (ONSET по трассе): у R0 первым ушёл max(T) - скачок до 3000 K на 5136 вне оси (x 0,012 м) - other
    assert res["config_fatal_by_variant"] == {} and res["onset_site_by_variant"]["R0"]["site"] == "other"
    assert res["onset_site_by_variant"]["R0"]["iter"] == 5136 and res["round7"] == json.loads(json.dumps(D3.ROUND7))
    assert res["machines"]["scope"] == "combined" and res["machines"]["lost"] == [] and res["machines"]["part"] == {}
    assert "не классифицировано" in m["H3"] and "расходится" not in m["H3"]
    assert "строк журнала нет" in res["note"] and "skipped" not in json.dumps(res["wave_a_rule3"])


def test_probe3_cold_ignition_window_FIXTURE():
    """холодный старт: K3-K5 в 300 итерациях воспламенения - ignition_marks, не срыв; K1 и K6 - срыв с 11-й итерации;
    у отображённого старта те же K3-K5 - срыв. Случай разбора (SYNTHETIC): один «bounding epsilon» на 5350 и 700 чистых
    итераций - раньше COLLAPSE (K3@5350), теперь - не срыв"""
    def cold(log, code=0):
        st = {"exit_code": code, "phase": "done" if code in (0, 32) else "hot"}
        return D3.evaluate(log.splitlines(), "FIXTURE", st, None, "R1", t0=5300)
    r = cold(_log3_FIXTURE(5300, 6000, bound=(5350,)))
    assert r["verdict"] == "IGNITION_ONLY" and r["ignition_marks"] == {"K3": 1} and r["first_collapse"] is None
    assert r["first_ignition_mark"]["iter"] == 5350 and r["strict"]["verdict"] == "PASS"
    assert r["ignition_check"]["verdict"] == "PASS"                     # 700 ≥ 600 без числового признака
    assert cold(_log3_FIXTURE(5300, 6000, p0={5400: 0.7}))["ignition_marks"] == {"K4": 1}
    assert cold(_log3_FIXTURE(5300, 6000, flow={5600: 9e-8}))["ignition_marks"] == {"K5": 1}
    r = cold(_log3_FIXTURE(5300, 6000, bound=(5601,)))           # круг 4: K3 после воспламенения - флаг, не срыв
    assert r["verdict"] == "IGNITION_ONLY" and r["first_collapse"] is None and r["cold_flags"] == {"K3": 1}
    assert r["ignition_check"]["verdict"] == "PASS" and r["ignition_check"]["flags"] == {"K3": 1}
    r = cold(_log3_FIXTURE(5300, 6000, flow={5601: 9e-8}))       # K5 после воспламенения - срыв
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["iter"] == 5601 and r["ignition_marks"] == {}
    assert r["ignition_check"]["verdict"] == "COLLAPSE" and r["ignition_check"]["first_numeric"]["mark"] == "K5"
    r = cold(_log3_FIXTURE(5300, 6000, tmax={5320: 3000.0}))
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == "K6"            # K6 - с 11-й, как у всех
    r = cold(_log3_FIXTURE(5300, 5400, fatal=5350), code=30)
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == "K1"
    # отображённый старт: bounding на 51-й итерации - срыв (мутация «отложить и тут» ловится)
    r = D3.evaluate(_log_FIXTURE(5400, bound=(5050,)).splitlines(), "FIXTURE", {"exit_code": 0}, None, "R3", t0=5000)
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == "K3"


def test_probe3_flame_established_FIXTURE(tmp_path):
    """установление пламени холодного старта - наблюдаемо (flameProbes каждые 10 итераций): established_iter - первая
    выборка, где T ≥ 1500 K на оси при z/D 30-45 и вне двух осевых рядов при z/D 30 и 45; SURVIVED - ≥ 300 итераций
    после неё и критерий держится в последней выборке. Обзор пробы 3: пламя, пришедшее к последней записи, не SURVIVED"""
    def ev(last, T_of=None, **kw):
        return _cold3_FIXTURE(tmp_path, last, T_of, **kw)
    r = ev(6300, _flame_FIXTURE(6000, near=5600))
    assert r["verdict"] == "SURVIVED" and r["flame"]["established_iter"] == 6000 and r["survive_from"] == 6000
    assert r["survive_iters"] == 300 and r["flame"]["held_to_end"] and r["ignition_check"]["verdict"] == "PASS"
    a = r["flame"]["arrival"]
    assert a["station_arrival"] == {"zD7.5": 5600, "zD15": 5600, "zD30": 6000, "zD37.5": 6000, "zD45": 6000,
                                    "reach": 6000}
    assert a["trace"][0] == [5400, 600.0, 600.0, 600.0] and a["trace"][-1] == [6300, 1800.0, 1800.0, 1800.0]
    assert a["probes"]["points"] == 54 and a["probes"]["first"] == 5310 and a["probes"]["last"] == 6300
    r = ev(6299, _flame_FIXTURE(6000))                                   # 299 итераций после установления
    assert r["verdict"] == "IGNITION_ONLY" and r["survive_iters"] == 299 and r["flame"]["established"]
    # пламя пришло к последней записи: прежнее правило (t0 + FLAME постоянной) засчитало бы SURVIVED
    r = ev(7400, _flame_FIXTURE(7400))
    assert r["verdict"] == "IGNITION_ONLY" and r["flame"]["established_iter"] == 7400 and r["survive_iters"] == 0
    assert "после установления пламени (7400) 0 < 300" in r["summary"]
    # горячо только в осевом ряду (выборка оси под подозрением) - не установилось; так же без z/D 45 вне оси
    r = ev(7400, _flame_FIXTURE(6000, axis_only=True))
    assert r["verdict"] == "IGNITION_ONLY" and r["flame"]["established_iter"] is None and "не достигнута" in r["summary"]
    assert ev(7400, _flame_FIXTURE(6000, no_off45=True))["flame"]["established_iter"] is None
    # установилось и пропало к последней выборке
    r = ev(7400, _flame_FIXTURE(6000, lost_at=7300))
    assert r["verdict"] == "IGNITION_ONLY" and r["flame"]["established_iter"] == 6000 and not r["flame"]["held_to_end"]
    assert "не держится" in r["summary"]
    r = ev(7400)                                                         # flameProbes нет
    assert r["verdict"] == "IGNITION_ONLY" and r["flame"]["not_established"][0].startswith("нет выборки flameProbes")
    # точки вне сетки (заглушка -1e300) не считаются: вне оси при z/D 45 значений нет - не установилось
    off45 = [q["i"] for q in D3.probe_points() if q["station"] == "zD45" and q["kind"] == "off"]
    d = tmp_path / "FIXTURE_missing"
    _probes_FIXTURE(d, _flame_FIXTURE(6000), range(5310, 7401, 10), 5300, missing=off45)
    r = D3.evaluate(_log3_FIXTURE(5300, 7400).splitlines(), "FIXTURE", {"exit_code": 0, "phase": "done"}, None, "R1",
                    t0=5300, probes=D3.read_probes(d))
    assert r["verdict"] == "IGNITION_ONLY" and r["flame"]["arrival"]["final"]["zD45"] is None
    # выборка sets последней записи - второй способ: ось при z/D 30-45, Radial_30/45 при r ≥ 6,2e-4 м (2500 K ближе к
    # оси - мимо); несогласие с flameProbes - флаг, не вердикт
    fin = D3.final_sample(_final_sample_FIXTURE(tmp_path / "FIXTURE_fin", 7400, 1800.0, 600.0))
    assert fin["axis"] == 1800.0 and fin["zD30"] == 600.0 == fin["zD45"] and not fin["ok"] and fin["axis_points"] == 109
    _final_sample_FIXTURE(tmp_path / "FIXTURE_fin", 7000, 2000.0, 2000.0, func="sample")        # раньше - не берётся
    assert D3.final_sample(tmp_path / "FIXTURE_fin")["time"] == 7400
    assert D3.final_sample(tmp_path / "FIXTURE_none") is None
    r = ev(6300, _flame_FIXTURE(6000), final=fin)
    assert r["verdict"] == "SURVIVED" and r["flame"]["final_sample_disagrees"] is True
    assert ev(6300, _flame_FIXTURE(6000), final=dict(fin, ok=True))["flame"]["final_sample_disagrees"] is False
    # проверка воспламенения (IGNITION_CHECK): 600 итераций с химией без числового признака
    assert ev(5899)["ignition_check"]["verdict"] == "SHORT" and ev(5900)["ignition_check"]["verdict"] == "PASS"
    assert D3.IGNITION_CHECK["min_iters"] == D3.EXCL["cold"] + D3.SURVIVE_MIN == 600
    rp = ev(6400, s_iter=4.0)["rate_profile"]
    assert rp[0][:3] == [5301, 5801, 4.0] and rp[-1][1] == 6400 and len(rp) == 3


def test_probe3_read_probes_FIXTURE(tmp_path):
    """чтение flameProbes: продолжение счёта - второй каталог времени; строка не той длины - пропуск; точка шапки не из
    PROBES и «Not Found» - не считаются; точки и строка probeLocations для controlDict - из одного списка"""
    d = tmp_path / "FIXTURE_case"
    T = _flame_FIXTURE(5700)
    _probes_FIXTURE(d, T, range(5310, 5601, 10), 5300, extra_lines=["5605 1 2 3"])
    _probes_FIXTURE(d, T, range(5610, 5801, 10), 5600)
    pr = D3.read_probes(d)
    assert pr["files"] == 2 and sorted(pr["rows"])[:2] == [5310, 5320] and max(pr["rows"]) == 5800
    assert pr["skipped_lines"] == 1 and pr["points"] == 54 and len(pr["rows"][5800]) == 54
    p = tmp_path / "FIXTURE_case2" / "postProcessing" / "flameProbes" / "5300"
    p.mkdir(parents=True)
    q = D3.probe_points()[3]
    p.joinpath("T").write_text(f"# Probe 0 ({q['x']:.6g} 0 {q['z']:.6g})\n# Probe 1 (0.5 0 0.5)  # Not Found\n"
                               "#   Probe 0 1\n#   Time\n5310 1600 -1e+300\n5320 nan 1700\n")
    pr = D3.read_probes(tmp_path / "FIXTURE_case2")
    assert pr["points"] == 1 and pr["rows"][5310] == [(q, 1600.0)] and pr["rows"][5320] == []
    assert D3.read_probes(tmp_path / "FIXTURE_none") is None
    pts = D3.probe_points()
    assert len(pts) == 54 == len(D3.PROBES["stations"]) * (1 + len(D3.PROBES["rD_off"]))
    assert all(q["x"] >= D3.FLAME["off_r_min_m"] for q in pts if q["kind"] == "off")
    assert all(q["x"] < 2.07e-4 for q in pts if q["kind"] == "axis")          # в осевом ряду m3g (центр 2,07e-4 м)
    assert D3.probe_locations_foam().count("(") == 55
    p = subprocess.run([sys.executable, str(HERE / "sandiaD_probe3_digest.py"), "--probe-locations"],
                       capture_output=True, text=True, timeout=60)
    assert p.returncode == 0 and p.stdout.strip() == D3.probe_locations_foam()
    assert subprocess.run([sys.executable, str(HERE / "sandiaD_probe3_digest.py")], capture_output=True,
                          timeout=60).returncode == 2


def test_probe3_flame_constants():
    """константы FLAME - вторым способом: записи fdab (m1 учебника, химия с 1500, каждые 100) разобраны заново
    (m1_flame_writes: polyMesh и T binary), ряды m3g до z/D 45 (sandiaD_mesh3), радиальная ячейка оси m1 (точки сетки
    fdab) и m3g (sandiaD_mesh.spec), оценка iters_est по формуле; z_reach - дальний Tmax пробы 2; ось TNF (DCL.Yave)"""
    m1 = D3.FLAME["m1"]
    w = D3.m1_flame_writes()
    assert w["cells"] == 5170 and w["rows_to_zD45"] == m1["rows_to_zD45"] == 51
    by = {x["chem"]: x for x in w["writes"]}
    for key, fl in (("axis", "axis_1500"), ("off30", "off30_1500"), ("off45", "off45_1500")):
        lo, hi = m1[fl]
        assert w[fl] == hi and hi - lo == m1["write"] and by[lo][key] < 1500.0 <= by[hi][key], fl
    assert w["established"] == m1["established"] == 2500 and w["tip_1500_at"] == m1["tip_1500_at"] == 2600
    assert round(by[m1["tip_1500_at"]]["tip_z"], 4) == m1["tip_z_m"] and by[2000]["tip_z"] < 0.2
    pts, _ = D3._foam_binary(HERE / D3.FDAB_REL / "constant" / "polyMesh" / "points", "vector")
    assert round(min(x for x in pts[0::3] if x > 1e-9) * 1000, 6) == m1["axis_dr_mm"]
    assert M.spec("m3g")["dr_mm"]["jet_axis_edge"][0] == D3.FLAME["m3g"]["axis_dr_mm"]
    cum, rows = 0.0, 0
    for dz in M3._m3g_z_edges():
        rows += cum + dz / 2 <= 45 * D3.FLAME["D_m"] * 1000
        cum += dz
    assert rows == D3.FLAME["m3g"]["rows_to_zD45"] == 253
    sc, est = D3.FLAME["scale"], D3.FLAME["iters_est"]
    assert sc["rows"] == round(253 / 51, 4) and sc["axis_cell"] == round(0.72 / 0.311092, 4)
    assert est == dict(low=round(m1["established"] * sc["axis_cell"]), high=round(m1["established"] * 253 / 51))
    assert est["low"] == 5786 and est["high"] == 12402
    p2 = json.loads((HERE / "calib_aws" / "20261207T032543Z-6ec0" / "probe2_results.json").read_text(encoding="utf-8"))
    zs = [v["diag_at_first_violation"]["max(T)"]["location"][2] for v in p2["variants"].values()
          if v.get("diag_at_first_violation")]
    assert round(max(zs), 5) == D3.FLAME["z_reach_m"] == dict(D3.PROBES["stations"])["reach"]
    fv = _txt(TUTORIAL / "system" / "fvSolution")
    assert float(re.search(r"\bmaxDeltaT\s+([\d.eE+-]+)\s*;", fv).group(1)) == m1["maxDeltaT"]
    dcl = (HERE / "calib_aws" / "tnf_data" / "flameD_extracted" / "pmD.stat" / "DCL.Yave").read_text().splitlines()
    tnf = {}
    for ln in dcl:
        x = ln.split()
        if len(x) > 4 and re.fullmatch(r"\d+\.\d+", x[0]):
            tnf[float(x[0])] = float(x[3])
    win = [T for xd, T in tnf.items() if D3.FLAME["axis_zD"][0] <= xd <= D3.FLAME["axis_zD"][1]]
    assert tnf[30.0] == 1357.0 and tnf[45.0] == 1957.0 and max(win) >= D3.FLAME["axis_T_min"] > tnf[30.0]


def _am_FIXTURE(flag, axis=None, frm=5093, pz=0.4737, amp=None):
    """axis_mode разбора (FIXTURE, круг 5): flag - серия ≥ 10 где-то; axis - в осевом ряду (по умолчанию = flag; False при
    flag True - только вне оси); frm - начало серии оси; pz - середина пары min(p) оси; amp - {n: размах} min(p)"""
    axis = bool(flag) if axis is None else axis
    if flag is None:
        return dict(flag=None, axis_row=None, off_axis=[], axis_from=None, summary="FIXTURE",
                    hot={"max(T)": dict(present=None), "min(p)": dict(present=None)})
    mp = dict(present=bool(flag), axis_present=axis, axis_from=frm if axis else None, z_mean=pz,
              axis_z_mean=pz if axis else None)
    return dict(flag=flag, axis_row=axis, off_axis=["min(p)"] if flag and not axis else [], axis_from=frm if axis else None,
                hot={"max(T)": dict(present=False, axis_present=False), "min(p)": mp}, summary="FIXTURE",
                value={"min(p)": dict(amp_series=sorted([n, a] for n, a in (amp or {}).items()))})


def _res3_FIXTURE(**kw):
    out = {}
    for vid in D3.CASE:
        s = kw.get(vid, "COLLAPSE")
        out[vid] = dict(verdict=s, declared_ok=kw.get(vid + "_decl", True), affordable=kw.get(vid + "_aff", True),
                        declared_mismatches=[], last_iter=kw.get(vid + "_last", 5300), np=kw.get(vid + "_np", D3.CASE[vid]["np"]),
                        first_collapse=dict(mark="K3", iter=kw.get(vid + "_at", 5136)) if s == "COLLAPSE" else None,
                        flame=dict(established=s == "SURVIVED", established_iter=kw.get("R1_est", 9000 if s == "SURVIVED"
                                                                                         else None))
                        if vid == "R1" else None,
                        ignition_check=dict(verdict=kw.get("R1_ic", "PASS")) if vid == "R1" else None,
                        termination=dict(kind=kw.get(vid + "_kind", "fatal")),
                        axis_mode=(_am_FIXTURE(kw[vid + "_am"], kw.get(vid + "_axis"), kw.get(vid + "_amfrom", 5093),
                                               kw.get(vid + "_pz", 0.4737), kw.get(vid + "_amp"))
                                   if vid + "_am" in kw else None),
                        dt_growth=kw.get(vid + "_dtg") or {},
                        s_per_iter_np12_equiv=15.0 if kw.get(vid + "_aff", True) else 25.0,
                        strict=dict(verdict="FAIL", first_violation=dict(iter=kw.get("R0_at", 5136), gate="G3")))
    return out


def test_probe3_wave_a_rule_FIXTURE():
    f = D3.wave_a_rule3(_res3_FIXTURE(R1="SURVIVED", R4="SURVIVED"))
    assert f["rule"] == 1 and f["variant"] == "R1" and f["fix_args"] == "--init cold --cold 5300" and not f["build_wave_a"]
    assert f["confirm"]["variant"] == "R1" and f["confirm"]["np"] == 12 and "--init case:" in f["confirm"]["args"]
    assert "np 12" in f["next_probe"][0] and "np 44" in f["next_probe"][0] and "9000" in f["reason"]
    assert D3.wave_a_rule3(_res3_FIXTURE(R1="SURVIVED", R1_decl=False))["rule"] == 6
    assert D3.wave_a_rule3(_res3_FIXTURE(R1="SURVIVED", R1_decl=False, R4="SURVIVED"))["rule"] == 2   # R4 - следующий
    # R4/R5 на np 12, как P1: волна A сразу; на другом np (переназначение ядер) - сначала подтверждение на 12
    f = D3.wave_a_rule3(_res3_FIXTURE(R4="SURVIVED", R5="SURVIVED"))
    assert D3.CASE["R4"]["np"] == D3.CASE["R5"]["np"] == D3.CONFIRM_NP == 12
    assert f["rule"] == 2 and f["fix_args"] == "--pilot bulk" and f["build_wave_a"] and f["confirm"] is None
    f = D3.wave_a_rule3(_res3_FIXTURE(R4="SURVIVED", R4_np=8))
    assert f["rule"] == 2 and not f["build_wave_a"] and f["confirm"] == dict(variant="R4", np=12, args="--pilot bulk")
    assert "np 12" in f["next_probe"][0]
    f = D3.wave_a_rule3(_res3_FIXTURE(R5="SURVIVED"))
    assert f["rule"] == 3 and f["build_wave_a"] and f["confirm"] is None
    f = D3.wave_a_rule3(_res3_FIXTURE(R3="SURVIVED"))
    assert f["rule"] == 4 and not f["build_wave_a"] and "ряда 293" in f["next_probe"][0] and "выхода" in f["reason"]
    # правило 5 (круг 4): R11 (H5) дожил - по замеру по карману: волна A + ключи H5; не по карману или ставки нет -
    # волна A не строится, проба 4 делит демпфирование и второй корректор
    f = D3.wave_a_rule3(_res3_FIXTURE(R11="SURVIVED", R11_aff=True))
    assert f["rule"] == 5 and f["build_wave_a"] and f["fix_args"] == "--rdt-damping 0.5 --n-outer 2"
    assert "rDeltaTDampingCoeff" in f["readme_deviation"]
    for aff in (False, None):
        f = D3.wave_a_rule3(_res3_FIXTURE(R11="SURVIVED", R11_aff=aff))
        assert f["rule"] == 5 and not f["build_wave_a"] and f["next_probe"] == D3.PROBE4_H5_SPLIT and f["affordable"] is aff
    assert D3.wave_a_rule3(_res3_FIXTURE(R11="SURVIVED", R4="SURVIVED"))["rule"] == 2          # первое совпадение
    assert D3.wave_a_rule3(_res3_FIXTURE(R0_at=5100, R11="SURVIVED"))["rule"] == 6              # контроль недействителен
    # R11 без итога - повтор R11 в пробе 4 (после пары H4: грань, объём; круг 5); R11 COLLAPSE - тесное демпфирование
    # после пары H4 (потолок ×2 на колебаниях моды меньше ×2, вероятно, не срабатывал). Круг 6: первым пунктом горячего
    # старта - одно демпфирование при nOuterCorrectors 1 (PROBE4_H5_DAMP_ONLY: R11 не делит H5 и повторную химию в шаге)
    assert D3.PROBE4[:2] == [D3.PROBE4_H4, D3.PROBE4_H4_VOLUME] and D3.PROBE4_H4_N == 2
    for v11 in ("SHORT", "TERMINATED", "SETUP"):
        f = D3.wave_a_rule3(_res3_FIXTURE(R11=v11, R4="SHORT"))
        assert f["rule"] == 6 and f["next_probe"][:4] == [D3.PROBE4_H5_DAMP_ONLY, D3.PROBE4_H4, D3.PROBE4_H4_VOLUME,
                                                          D3.PROBE4_H5_REPEAT], v11
        assert D3.PROBE4_H5_TIGHT not in f["next_probe"] and "PROBE4_H5_DAMP_ONLY" in f["reason"], v11
    f = D3.wave_a_rule3(_res3_FIXTURE())
    assert f["rule"] == 6 and f["next_probe"] == [D3.PROBE4_H5_DAMP_ONLY] + D3.PROBE4[:2] + [D3.PROBE4_H5_TIGHT] + D3.PROBE4[2:]
    assert "nOuterCorrectors 1" in D3.PROBE4_H5_DAMP_ONLY and "--rdt-damping 0.2" in D3.PROBE4_H5_DAMP_ONLY
    assert "оценка" in D3.PROBE4_H5_DAMP_ONLY and "машине A" in D3.PROBE4_H5_DAMP_ONLY
    assert not f["build_wave_a"] and "H4" in f["reason"] and "меньше ×2" in f["reason"] and "опроверг" not in f["reason"]
    assert f["r11_verdict"] == "COLLAPSE" and not any("демпфирование" in x for x in D3.PROBE4)   # H5 - в пробе 3
    assert "0.1-0.2" in D3.PROBE4_H5_TIGHT and "nOuterCorrectors 1" in D3.PROBE4_H5_TIGHT and "maxCo" in D3.PROBE4_H5_TIGHT
    # H4 (грань) при r0 0,02 мм объём не меняет - отдельный вариант по объёму осевого ряда (записано до прогона)
    assert "0,996" in D3.PROBE4_H4 and "7,2e5" in D3.PROBE4_H4 and "объём не проверен" in D3.PROBE4_H4
    assert "отношение объёмов" in D3.PROBE4_H4_VOLUME and "0,62 мм" in D3.PROBE4_H4_VOLUME
    r1, r0 = 0.311092, 0.02                                     # объём первого ряда при r0: (r1² - r0²) / r1²
    assert round((r1 ** 2 - r0 ** 2) / r1 ** 2, 3) == 0.996
    # контроль R0 недействителен: R11 не читается - повтор R11 (и при COLLAPSE, и при SURVIVED), без тесного демпфирования
    for v11 in ("COLLAPSE", "SURVIVED"):
        f = D3.wave_a_rule3(_res3_FIXTURE(R0_at=5100, R11=v11))
        assert f["rule"] == 6 and f["next_probe"][3] == D3.PROBE4_H5_REPEAT and D3.PROBE4_H5_TIGHT not in f["next_probe"]
        assert "меньше ×2" not in f["reason"], v11
    # холодный старт не дошёл до установления (ожидаемо): правило 6, первым в пробе 4 - полный холодный старт из R1
    f = D3.wave_a_rule3(_res3_FIXTURE(R1="IGNITION_ONLY"))
    assert f["rule"] == 6 and f["next_probe"][0] == D3.PROBE4_COLD_LONGER and "IGNITION_ONLY" in f["reason"]
    assert "--init case:" in D3.PROBE4_COLD_LONGER and "station_arrival" in D3.PROBE4_COLD_LONGER
    assert "reconstructPar" in D3.PROBE4_COLD_LONGER and "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05_r1" in D3.PROBE4_COLD_LONGER
    assert all(x in D3.PROBE4_COLD_LONGER for x in D3.PROBE4_COLD_MISSING) and len(D3.PROBE4_COLD_MISSING) == 3
    # контроль R0 вне 5136 ± 3: горячий старт не ранжируется (R4 не строит волну A), холодный - да
    f = D3.wave_a_rule3(_res3_FIXTURE(R0_at=5100, R4="SURVIVED"))
    assert f["rule"] == 6 and f["r0_control_valid"] is False and "R0 недействителен" in f["reason"]
    assert D3.wave_a_rule3(_res3_FIXTURE(R0_at=5100, R1="SURVIVED"))["rule"] == 1


def test_probe3_mechanism_FIXTURE():
    """толкование: расхождение - только по числовому признаку; H3 - только при R8 SURVIVED или SHORT дальше конца Q4
    (5278); R9/R10 держатся - если дошли дальше срыва R8"""
    m = D3.mechanism(_res3_FIXTURE(R8="TERMINATED", R8_kind="signal"))
    assert "не классифицировано" in m["H3"] and "signal" in m["H3"] and "H2_frozen" not in m
    # D20: R8 TERMINATED (только K2: first_collapse - K2 на 5278, как пишет разбор) - R9/R10 не читаются, даже дожившие
    res = _res3_FIXTURE(R8="TERMINATED", R9="SURVIVED", R9_last=5600, R10="SURVIVED", R10_last=5600)
    res["R8"]["first_collapse"] = dict(mark="K2", iter=5278)
    m = D3.mechanism(res)
    assert "H2_frozen" not in m and "H1_frozen" not in m and "не читаются" in m["R9/R10"] and "TERMINATED" in m["R9/R10"]
    m = D3.mechanism(_res3_FIXTURE(R8_at=5100, R9="SHORT", R9_last=5050, R10="SHORT", R10_last=5200))
    assert "расходится (K3 на 5100)" in m["H3"] and "H2_frozen" not in m and "R10" in m["H1_frozen"]
    m = D3.mechanism(_res3_FIXTURE(R8_at=5100, R9="SURVIVED", R9_last=5400))
    assert "R9" in m["H2_frozen"]
    assert "H2_frozen" not in D3.mechanism(_res3_FIXTURE(R8="SURVIVED", R8_last=6200, R9="SURVIVED", R9_last=6200))
    # H3: SURVIVED - вывод; SHORT дальше 5278 - вывод; SHORT до 5278 включительно - вывода нет
    assert D3.mechanism(_res3_FIXTURE(R8="SURVIVED", R8_last=6200))["H3"].startswith("без химии поток")
    assert D3.mechanism(_res3_FIXTURE(R8="SHORT", R8_last=5279))["H3"].startswith("без химии поток")
    m = D3.mechanism(_res3_FIXTURE(R8="SHORT", R8_last=5278))
    assert "о H3 вывода нет" in m["H3"] and "5278" in m["H3"] and D3.Q4_LAST_ITER == 5278
    m = D3.mechanism(_res3_FIXTURE(R1_at=6000, R1_est=6500))
    assert "H4" in m["template"] and "до установления" in m["template"]
    assert "после установления" in D3.mechanism(_res3_FIXTURE(R1_at=7000, R1_est=6500))["template"]
    m = D3.mechanism(_res3_FIXTURE(R1="IGNITION_ONLY"))
    assert "cold" in m and "H1/H2" not in m and "ignition_check PASS" in m["cold"]
    # круг 8 (IGNITION_R8): при SHORT - не PASS-чтение, а «проверка воспламенения без итога - повтор R1» (прежде - ни слова)
    c = D3.mechanism(_res3_FIXTURE(R1="IGNITION_ONLY", R1_ic="SHORT"))["cold"]
    assert "ignition_check PASS" not in c and "проверка воспламенения без итога (ignition_check SHORT" in c
    h2 = D3.mechanism(_res3_FIXTURE(R3="SURVIVED"))["H2"]
    assert "положение выхода" in h2 and "не разделены" in h2 and "чтение 1" in h2 and "чтение 2" in h2
    assert "np 8" not in json.dumps(D3.mechanism(_res3_FIXTURE(R4="SURVIVED", R5="SURVIVED")), ensure_ascii=False)


def test_probe3_pope_FIXTURE():
    """R7: без run.solver_user - FAIL; nan в max|Sp| - FAIL; строки прежнего вида (без skipped/clipped) - FAIL; код 28 -
    NOT_RUN (среда, не поправка); сборка dynamicCode не прошла - BUILD_FAIL (исправить C++, A8/A9 ждут)"""
    def r7(log=None, code=0, run=None):
        var = dict(requested=dict(D3.EXPECT["R7"], np=2), times=dict(chemistry_from=5000), run=run)
        return D3.evaluate((log or _pope3_log_FIXTURE()).splitlines(), "FIXTURE", {"exit_code": code, "phase": "done"},
                           var, "R7", t0=5000)
    ok = dict(solver_user="nobody")
    assert r7(run=ok)["pope"]["verdict"] == "PASS"
    f = r7(run=None)["pope"]
    assert f["verdict"] == "FAIL" and any("run не записан или run.solver_user не задан" in x for x in f["reasons"])
    r = r7(_pope3_log_FIXTURE(sp="nan"), run=ok)
    assert r["pope_nan"] is True and r["pope"]["verdict"] == "FAIL"
    assert DG.parse_log(_log_FIXTURE(5002).splitlines())["pope_nan"] is False
    # 30 строк прежнего вида «popeCorrection: Ceps3 0.79 max|S| 1.0» (тело без защиты оси): строк Q5 хватает, защиты нет
    r = r7(_pope3_log_FIXTURE(line="popeCorrection: Ceps3 0.79 max|S| 1.0"), run=ok)
    assert r["pope_lines_in_log"] >= 20 and r["pope_guard_lines"] == 0 and r["pope"]["verdict"] == "FAIL"
    assert any("skipped/clipped 0 < 20" in x for x in r["pope"]["reasons"])
    # 19 строк из 30 итераций - FAIL (порог 20, запас R7 - 10 итераций)
    log = _pope3_log_FIXTURE()
    lines, k = log.split("\n"), 0
    for i, ln in enumerate(lines):
        if ln.startswith("popeCorrection") and k < 11:
            lines[i], k = "", k + 1
    assert r7("\n".join(lines), run=ok)["pope"]["verdict"] == "FAIL"
    assert D3.CASE["R7"]["hot"] == D3.POPE_RULE["hot_iters"] == 30 > D3.POPE_RULE["pope_lines_min"] == 20
    r = r7(code=28, run=ok)
    assert r["verdict"] == "SETUP" and r["pope"]["verdict"] == "NOT_RUN" and "код 28" in r["pope"]["reasons"][0]
    # сборка кода кейса не прошла (dynamicCode, FIXTURE-строки компилятора) - BUILD_FAIL, не FAIL
    bf = ("--> FOAM Warning : Failed wmake \"dynamicCode/popeCorrection/platforms/linux64GccDPInt32Opt/lib/"
          "libpopeCorrection_FIXTURE.so\"\n"
          "dynamicCode/popeCorrection/fvOptionsTemplate.C:142:9: error: 'rAxisFIXTURE' was not declared in this scope\n"
          "make: *** [FIXTURE] Error 1\n[0] --> FOAM FATAL ERROR: (openfoam-2512)\n")
    r = r7(_log_FIXTURE(5001) + bf, code=30, run=ok)
    assert r["pope_build_failed"] is True and r["pope_build_error_lines"] == 3
    assert r["pope"]["verdict"] == "BUILD_FAIL" and "ждут повтора R7" in r["pope"]["wave_a"]
    assert "вне волны A" not in r["pope"]["wave_a"]
    # без строк сборки тот же FATAL - FAIL (вердикт поправки на счёте)
    r = r7(_log_FIXTURE(5001, fatal=5001), code=30, run=ok)
    assert r["pope_build_failed"] is False and r["pope"]["verdict"] == "FAIL"
    for s in ("dynamicCode/x/y.C:3: error: z", "dynamicCode/x/y.H:3:1: fatal error: a.H: No such file",
              "make[2]: *** [x] Error 1", "Failed wmake \"dynamicCode/x\""):
        assert D3.RE_BUILD_FAIL.search(s), s
    assert not D3.RE_BUILD_FAIL.search("popeCorrection: Ceps3 0.79 max|S| 1 error: none")


def test_probe3_collapse_marks_thresholds_FIXTURE():
    """пороги признаков срыва: p 0,5 (строгая G6 - 0,1), Flow 1e-7, Tmax 2999; первые 10 итераций не смотрятся; один K2 -
    TERMINATED; код 30/31 вне фазы счёта (decompose, chemcheck) - SETUP; без итераций - NO_HOT"""
    def ev(log, code=0, vid="R3", phase=None):
        return D3.evaluate(log.splitlines(), "FIXTURE", {"exit_code": code, "phase": phase}, None, vid, t0=5000)
    assert ev(_log_FIXTURE(5320, p0={5100: 0.5}))["verdict"] == "SURVIVED"
    assert ev(_log_FIXTURE(5320, p0={5100: 0.51}))["first_collapse"]["mark"] == "K4"
    assert ev(_log_FIXTURE(5320, flow={5200: 1.1e-7}))["verdict"] == "SURVIVED"
    assert ev(_log_FIXTURE(5320, flow={5200: 9e-8}))["first_collapse"]["mark"] == "K5"
    assert ev(_log_FIXTURE(5320, tmax={5200: 2998.9}))["verdict"] == "SURVIVED"
    assert ev(_log_FIXTURE(5320, tmax={5200: 2999.0}))["first_collapse"]["mark"] == "K6"
    assert ev(_log_FIXTURE(5320, bound=(5005,)))["verdict"] == "SURVIVED"          # переходный участок
    assert ev(_log_FIXTURE(5320, bound=(5011,)))["first_collapse"] == dict(mark="K3", iter=5011,
                                                                           detail="bounding k, epsilon")
    assert ev(_log_FIXTURE(5309))["verdict"] == "SHORT" and ev(_log_FIXTURE(5310))["verdict"] == "SURVIVED"
    assert ev(_log_FIXTURE(5320), code=33)["verdict"] == "NO_HOT"
    assert ev(_log_FIXTURE(5320), code=28)["verdict"] == "SETUP"
    # один K2 (код 30/31 в фазе счёта) - окончание, не срыв; с числовым признаком - срыв по нему
    r = ev(_log_FIXTURE(5320), code=31, phase="reconstruct")
    assert r["verdict"] == "TERMINATED" and r["first_collapse"]["mark"] == "K2" and r["collapse_marks"] == {"K2": 1}
    r = ev(_log_FIXTURE(5320, p0={5200: 0.7}), code=30, phase="hot")
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == "K4" and r["collapse_marks"] == {"K4": 1, "K2": 1}
    # код 30 до счёта: decomposePar (decompose) и проверка словаря химии (chemcheck) - SETUP; в фазе hot без итераций - NO_HOT
    for ph in ("decompose", "chemcheck"):
        r = ev("", code=30, phase=ph)
        assert r["verdict"] == "SETUP" and r["first_collapse"] is None and r["collapse_marks"] == {}, ph
    for vid in ("R0", "R1", "R8"):
        assert D3.evaluate([], None, {"exit_code": 30, "phase": "chemcheck"}, None, vid)["verdict"] == "SETUP", vid
    r = ev("", code=30, phase="hot")
    assert r["verdict"] == "NO_HOT" and r["collapse_marks"] == {}
    assert "chemcheck" not in D3.SOLVE_PHASES and "chemcheck" in D3.VERDICTS["SETUP"]
    # холодный старт: строгие ворота - с 301-й итерации, признаки K3-K5 - тоже; без flameProbes - IGNITION_ONLY
    r = D3.evaluate(_log3_FIXTURE(5300, 5700, tmax={5350: 1950.0}).splitlines(), "FIXTURE", {"exit_code": 0}, None,
                    "R1", t0=5300)
    assert r["exclude_to"] == 5600 and r["strict"]["verdict"] == "INCONCLUSIVE" and r["verdict"] == "IGNITION_ONLY"
    assert r["collapse_from_K3_K5"] == 5600 and r["s_per_iter_np12_equiv"] == pytest.approx(11.0 * 44 / 12)


def test_v3_chemcheck_phase_before_hot():
    """проверка словаря химии (код 30) - в своей фазе chemcheck до фазы hot: разбор относит её к постановке (SETUP); там
    же (v3) - запись её чтения в _variant.json (readback.chemistry_chemcheck, проба 4: внешнее ревью), сбой записи - тоже
    код 30 до счёта"""
    t = SH.read_text(encoding="utf-8")
    a = t.index("  phase chemcheck")
    b, c = t.index("химия не включилась", a), t.index("  phase hot\n", a)
    assert a < b < c and t.count("phase chemcheck") == 1, (a, b, c)
    assert t[a:c].count("fail 30") == 2 and "химия не выключилась (--frozen)" in t[a:c]
    r = t.index("chem_readback \"$GOT_CHEM\" || fail 30 \"чтение словаря химии не записано в _variant.json\"", a)
    assert b < r < c
    assert t.count("  phase hot\n") == 1 and t.index("  phase hot\n") == c


def test_probe3_cold_fatal_termination_FIXTURE(tmp_path):
    """FATAL в фазе без химии: K1 и COLLAPSE, причина окончания - fatal в журнале log.reactingFoam.cold"""
    run = tmp_path / "FIXTURE_run"
    cold = _log3_FIXTURE(0, 40, s_iter=0.3, fatal=35, rank=2)
    d = _case3_FIXTURE(run, "R1", "", 30, t0=5300, cold_log=cold, phase="cold", cold_iters=5300)
    r = D3.digest_case(d, "R1")
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == "K1" and r["first_collapse"]["iter"] == 35
    assert r["first_collapse"]["detail"].startswith("фаза без химии") and r["n_hot"] == 0
    assert r["termination"]["kind"] == "fatal" and r["termination"]["log_phase"] == "cold"
    # тот же кейс без FATAL, но с сигналом в журнале без химии - сигнал, фаза cold; вердикт - NO_HOT (итераций с химией нет)
    d = _case3_FIXTURE(tmp_path / "FIXTURE_run2", "R1", "", 30, t0=5300, phase="cold", cold_iters=5300,
                       cold_log=_log3_FIXTURE(0, 40) + "mpirun noticed ... exited on signal 9 (Killed).\n")
    r = D3.digest_case(d, "R1")
    assert r["verdict"] == "NO_HOT" and r["termination"]["kind"] == "signal" and r["termination"]["log_phase"] == "cold"
    assert r["termination"]["signal"] == 9


def _p2_results_FIXTURE(path):
    v = {"Q0": (12, 11.1, 11.2), "Q1": (12, 12.5, 12.6), "Q2": (12, 9.2, 9.3), "Q3": (20, 26.0, 26.1), "Q4": (2, 4.8, 7.6)}
    path.write_text(json.dumps(dict(schema="sandiaD_probe2/1", variants={
        k: dict(np=n, s_per_iter_last=e, s_per_iter_clock_last=c, n_hot=100, last_iter=5100, exit_code=30)
        for k, (n, e, c) in v.items()})), encoding="utf-8")
    return path


def test_probe3_plan_FIXTURE(tmp_path, monkeypatch):
    """пакет пробы 3 на сводках FIXTURE: две машины ≤ 64 ядер, по варианту - вызов цепочки с одним изменением, ставки и
    окна по формулам (второй способ - пересчёт здесь), все варианты помещаются в окно по планированию; R1 - проверка
    воспламенения (600 итераций), «ожидается IGNITION_ONLY» сверяется с окном и оценкой FLAME; образ - по дайджесту"""
    import make_jobs_l123 as MJ
    s = _summary_FIXTURE(tmp_path / "FIXTURE_summary.json", 11.0, 1500.0, 120,             # 11,0 / 12,5
                         others=(("P2", 12, 1300.0), ("P3", 12, 1100.0), ("P4", 12, 2.0), ("P5", 16, 2700.0)))
    p2 = _p2_results_FIXTURE(tmp_path / "FIXTURE_p2.json")
    with pytest.raises(SystemExit, match="итога пробы 2 нет"):
        MJ.pkg_calib_v3_probe3(str(s), str(tmp_path / "FIXTURE_none.json"))
    p = MJ.pkg_calib_v3_probe3(str(s), str(p2))
    jobs = {j["name"]: j for j in p["jobs"]}
    assert sorted(jobs) == ["calib-sandiaD-v3-probe3-a", "calib-sandiaD-v3-probe3-b"]
    assert all(j["max_min"] == 210 for j in p["jobs"]) and p["defaults"]["max_min"] == 210
    assert p["defaults"]["container"] == MJ.IMG + "@sha256:" + "33fb575aa9980d2bc42fd58c75ae698c489293ba30c991380fe3f899c622f319"
    sys.path.insert(0, str(HERE.parent / "platform" / "aws"))
    import runner
    assert runner.IMAGE_REF_RE.match(p["defaults"]["container"])
    est = p["estimate"]
    assert est["cores"]["per_machine"] == {"A": 51, "B": 62} and max(est["cores"]["per_machine"].values()) <= MJ.VCPU
    assert est["solve_window_s"] == (210 - 15 - 8 - 8) * 60 - 180 == 10560
    cs = {c["id"]: c for c in est["cases"]}
    assert set(cs) == set(D3.CASE) and all(cs[k]["machine"] == D3.CASE[k]["machine"] for k in cs)
    assert {k: c["np"] for k, c in D3.CASE.items()} == dict(R0=12, R1=44, R3=12, R4=12, R5=12, R7=2, R8=2, R9=2,
                                                             R10=2, R11=12)
    for k, c in D3.CASE.items():
        cmd = jobs[f"calib-sandiaD-v3-probe3-{c['machine'].lower()}"]["command"]
        line = next(ln for ln in cmd.splitlines() if f"--tag {c['tag']} " in ln)
        assert f"--np {c['np']} " in line and f"--hot-a {c['hot']} " in line and "--diag" in line and "--c1 1.52" in line
        assert ("--init cold --cold" in line) == (c["start"] == "cold")
        assert ("--init fdab" in line) == (c["start"] != "cold")
        assert ("--frozen" in line) == (c["start"] == "frozen") and ("kEpsilonPope" in line) == (k == "R7")
        assert f"--mesh {c.get('mesh', 'm3g')} " in line
        assert ("--rdt-damping 0.5 --n-outer 2 --np 12 " in line) == (k == "R11")
    # делёжка машины (второй способ - пересчёт здесь): окно P1 [1500 - 1100, 1500], окно Q4 [760 - 760, 760]
    bp1 = 12 + 12 * (1300 - 400) / 1100 + 12 * (1100 - 400) / 1100 + 0 + 16
    bq4 = 12 + 12 + 12 + 20 + 2                       # концы n_hot × clock: 1120, 1260, 930, 2610, 760 - все ≥ 760
    assert est["contention"]["busy"]["P1"]["busy"] == pytest.approx(bp1, abs=1e-3)
    assert est["contention"]["busy"]["Q4"]["busy"] == pytest.approx(bq4, abs=1e-3)
    fa, fb, fbq = 51 / bp1, 62 / bp1, 62 / bq4
    assert cs["R4"]["contention"]["factor"] == pytest.approx(fa, abs=1e-4) and cs["R5"]["contention"]["factor"] \
        == pytest.approx(fb, abs=1e-4) and cs["R8"]["contention"]["factor"] == pytest.approx(fbq, abs=1e-4)
    assert cs["R8"]["s_per_iter"] == pytest.approx(dict(expected=4.8, planning=7.6 * fbq))
    assert cs["R8"]["iterations_window"] == dict(expected=int(10560 / 4.8), planning=int(10560 / (7.6 * fbq)))
    assert cs["R11"]["s_per_iter"] == pytest.approx(dict(expected=22.0, planning=25.0 * fa))
    assert cs["R11"]["iterations_window"]["planning"] == int(10560 / (25.0 * fa)) >= 310 == cs["R11"]["iterations_needed"]
    assert cs["R11"]["affordable_estimate"] == {"expected": False, "planning": False} and "R11" in est["rule5"]
    assert "nOuterCorrectors 2" in cs["R11"]["s_per_iter_basis"]
    dq = est["dropped"][0]                            # Q1 + Q2 + Q3 в 13 свободных ядер A: ожидание Q3 × Q2/Q0 × Q1/Q0 × 20/13
    ce = 26.0 * 9.2 / 11.1 * 12.5 / 11.1 * 20 / 13
    assert dq["id"] == "Q1+Q2+Q3" and dq["np_free_A"] == 13 and dq["free_B"] == 2
    assert dq["s_per_iter"]["expected"] == pytest.approx(ce) and dq["iterations_window"]["expected"] == int(10560 / ce) < 310
    assert dq["fits"] == {"expected": False, "planning": False}
    cold_p, hot_p = 7.6 * 2 / 44 / 0.7 * fbq, 12.5 * 12 / 44 / 0.7 * fb
    r1 = cs["R1"]
    assert r1["s_per_iter_cold"] == pytest.approx(dict(expected=4.8 * 2 / 44, planning=cold_p))
    assert r1["s_per_iter"] == pytest.approx(dict(expected=11.0 * 12 / 44, planning=hot_p))
    assert r1["iterations_window"]["planning"] == int((10560 - 5300 * cold_p) / hot_p)
    assert r1["iterations_window"]["expected"] == int((10560 - 5300 * 4.8 * 2 / 44) / (11.0 * 12 / 44))
    assert r1["iterations_needed"] == D3.IGNITION_CHECK["min_iters"] == 600 and r1["fits"]["planning"]
    # круг 5: доля np > 12, при которой окно планирования R1 - ровно 600 (оценка; второй способ - окно при e*)
    be = r1["par_eff_break_even"]
    e_star = (600 * hot_p * 0.7 + 5300 * cold_p * 0.7) / 10560
    assert be["planning"] == pytest.approx(e_star, abs=1e-4) and be["assumed"] == 0.7 and be["need"] == 600
    assert (10560 * e_star - 5300 * cold_p * 0.7) / (hot_p * 0.7) == pytest.approx(600) and e_star < 0.7
    assert "par_eff_break_even" not in cs["R0"] and "par_eff_break_even" not in cs["R11"]
    assert r1["hot_iters"] == 12500 > r1["iterations_window"]["expected"]          # счёт с химией - до мягкого срока
    lo, hi = D3.FLAME["iters_est"]["low"] + 300, D3.FLAME["iters_est"]["high"] + 300
    assert r1["flame_estimate"]["need_with_survive"] == dict(low=lo, high=hi) and r1["expected_verdict"] == "IGNITION_ONLY"
    fc = r1["full_cold_start"]
    for k, n in (("low", lo), ("high", hi)):
        for e in ("expected", "planning"):
            rest = n - r1["iterations_window"][e]
            assert fc["iterations_after_probe3"][k][e] == rest
            assert fc["hours_at_probe3_rate"][k][e] == round(rest * r1["s_per_iter"][e] / 3600.0, 2)
    assert cs["R4"]["s_per_iter"] == pytest.approx(dict(expected=11.0, planning=12.5 * fa))   # np 12 - ставка P1
    assert cs["R0"]["iterations_needed"] == 139 and cs["R7"]["iterations_needed"] == 20 and cs["R7"]["hot_iters"] == 30
    assert est["fits_all"] == {"expected": True, "planning": True} and est["flame"] == D3.FLAME
    assert est["ignition_check"] == D3.IGNITION_CHECK
    assert est["machine_hours"]["planning"] == 7.0 and est["usd"] == MJ.money(7.0, 1.0, 30)
    a = jobs["calib-sandiaD-v3-probe3-a"]["command"]
    assert "--setup-only" in a and "setup_N_cold" in a and "setup_N_m3t" in a and "probe3_results_A.json" in a
    assert "setup_N_h5" in a and "setup_N_combo" not in a
    assert "--setup-only" not in jobs["calib-sandiaD-v3-probe3-b"]["command"]
    assert p["gates"]["collapse"] == D3.COLLAPSE and p["gates"]["strict"] == DG.GATES and p["acceptance"] == D3.acceptance()
    # окно холодного старта вместило бы установление по оценке FLAME - запись «ожидается IGNITION_ONLY» неверна: отказ
    with monkeypatch.context() as mp:
        mp.setitem(D3.FLAME["iters_est"], "low", 1000)                     # FIXTURE: оценка ниже окна (3134)
        with pytest.raises(SystemExit, match="записано до прогона «ожидается IGNITION_ONLY»"):
            MJ.pkg_calib_v3_probe3(str(s), str(p2))
    # холодный старт не помещается (медленная фаза без химии) - отказ сборки; R11 дороже (×3 к P1) - тоже
    slow = json.loads(p2.read_text())
    slow["variants"]["Q4"]["s_per_iter_clock_last"] = 30.0
    (tmp_path / "FIXTURE_slow.json").write_text(json.dumps(slow))
    with pytest.raises(SystemExit, match="холодный старт не помещается"):
        MJ.pkg_calib_v3_probe3(str(s), str(tmp_path / "FIXTURE_slow.json"))
    with monkeypatch.context() as mp:
        mp.setitem(MJ.V3_PROBE3_SHARE, "h5_cost", 3.0)                    # FIXTURE: 37,5 × 1,12 - окно 251 < 310
        with pytest.raises(SystemExit, match="R11: вариант не помещается"):
            MJ.pkg_calib_v3_probe3(str(s), str(p2))
    # без делёжки (машина c5d5 будто бы занята одним P1) - ставка × 51/12: R11 не помещается
    with pytest.raises(SystemExit, match="не помещается"):
        MJ.pkg_calib_v3_probe3(str(_summary_FIXTURE(tmp_path / "FIXTURE_alone.json", 11.0, 1500.0, 120)), str(p2))
    # Q1 + Q2 + Q3 поместился бы в свободные ядра A - снятие пересматривается (отказ сборки)
    fast = json.loads(p2.read_text())
    fast["variants"]["Q3"]["s_per_iter_last"] = 10.0
    (tmp_path / "FIXTURE_fast.json").write_text(json.dumps(fast))
    with pytest.raises(SystemExit, match="Q1 \\+ Q2 \\+ Q3 помещается"):
        MJ.pkg_calib_v3_probe3(str(s), str(tmp_path / "FIXTURE_fast.json"))
    # J5: ядер на машине больше VCPU - отказ сборки (машина B - 62)
    with monkeypatch.context() as mp:
        mp.setattr(MJ, "VCPU", 60)
        with pytest.raises(SystemExit, match="машина B: ядер 62 > 60"):
            MJ.pkg_calib_v3_probe3(str(s), str(p2))
    assert "calib_v3_probe3" not in MJ.DEFAULT_ONLY and "calib_v3_probe3" in MJ.V3_PKGS


# --------------------------------------------------------------------------- проба 3: подготовка Pope под root, flameProbes
def _pope_args(n=4):
    return ("--calib", "v3", "--turb", "kEpsilonPope", "--c1", "1.52", "--hot", str(n), "--write", "2", "--np", "2")


def test_v3_pope_headers_and_solver_access_code_28(stub, tmp_path):
    """подготовка Pope под root (код 28 до счёта, фаза nonroot): без $FOAM_SRC, без заголовков lnInclude
    (finiteVolume fvCFD.H/fvc.H, OpenFOAM, meshTools), пользователь не пишет в кейс, не запускает wmake или не читает
    заголовки; мутации - без проверки заголовков и без пробы записи счёт идёт (код 0)"""
    env, out = stub
    name = "SandiaD3_kEP_C1_1.52_m3g_tdac_EDC05"

    def run28(sub, penv, frag, script=SH):
        r = _sh(penv, out / sub, *_pope_args(), script=script)
        st = json.loads((out / sub / name / "_status.json").read_text())
        assert r.returncode == 28 and frag in r.stderr and st["phase"] == "nonroot", (sub, r.stderr[-1200:])
        return r
    for i, miss in enumerate(("finiteVolume/lnInclude/fvCFD.H", "finiteVolume/lnInclude/fvc.H", "OpenFOAM/lnInclude",
                              "meshTools/lnInclude")):
        penv, log, pw = _priv_env(env, tmp_path / f"h{i}", missing=(miss,))
        run28(f"h{i}", penv, "заголовков" if miss.endswith(".H") else "lnInclude")
        assert not log.exists()                                            # решатель не запускался
    penv, log, pw = _priv_env(env, tmp_path / "nosrc")
    run28("nosrc", {k: v for k, v in penv.items() if k != "FOAM_SRC"}, "FOAM_SRC")
    for i, (cmd, frag) in enumerate((("test -w", "не пишет"), ("test -x", "wmake"), ("test -r", "заголовки"))):
        penv, log, pw = _priv_env(env, tmp_path / f"p{i}")
        run28(f"p{i}", dict(penv, FIXTURE_PRIV_FAIL=cmd), frag)
        assert not _ran_unprivileged(log, pw.pw_uid)
    # мутации: без проверки заголовков (fvc.H нет) и без пробы записи (пользователь «не пишет») - счёт идёт, код 0
    t = SH.read_text(encoding="utf-8")
    hdr = next(ln for ln in t.splitlines(keepends=True) if '[ -f "$FOAM_SRC/$h" ]' in ln and "fail 28" in ln)
    wr = next(ln for ln in t.splitlines(keepends=True) if 'test -w "$D"' in ln and "fail 28" in ln)
    for k, (line, penv_kw) in enumerate(((hdr, dict(missing=("finiteVolume/lnInclude/fvc.H",))), (wr, {}))):
        sh = _mutated_cfd(tmp_path / f"m{k}", [])
        s = sh.read_text(encoding="utf-8")
        assert s.count(line) == 1
        sh.write_text(s.replace(line, " " * (len(line) - len(line.lstrip())) + ":\n"), encoding="utf-8")
        penv, log, pw = _priv_env(env, tmp_path / f"mm{k}", **penv_kw)
        if k == 1:
            penv = dict(penv, FIXTURE_PRIV_FAIL="test -w")
        r = _sh(penv, out / f"m{k}", *_pope_args(), script=sh)
        assert r.returncode == 0, (k, r.stderr[-1500:])


def test_v3_pope_nan_sp_flag_under_setpriv(stub, tmp_path):
    """run.pope_nan: nan в max|Sp| (строка решателя под setpriv) - флаг в _variant.json; мутация прежнего шаблона
    («max|S| nan» без Sp) - флаг пропадает"""
    env, out = stub
    penv, log, pw = _priv_env(env, tmp_path)
    line = "popeCorrection: Ceps3 0.79 max|S| 1 max|Sp| nan rMin 0.00062 skipped 588 clipped 0"
    penv = dict(penv, FIXTURE_SOLVER_LINE=line)
    r = _sh(penv, out, *_pope_args())
    assert r.returncode == 0, r.stderr[-1500:]
    d, v = _variant(out, "SandiaD3_kEP_C1_1.52_m3g_tdac_EDC05")
    assert _ran_unprivileged(log, pw.pw_uid) and v["run"]["pope_nan"] is True
    ok = dict(penv, FIXTURE_SOLVER_LINE=line.replace("max|Sp| nan", "max|Sp| 3.1"))
    assert _sh(ok, out / "ok", *_pope_args()).returncode == 0
    assert _variant(out / "ok", "SandiaD3_kEP_C1_1.52_m3g_tdac_EDC05")[1]["run"]["pope_nan"] is False
    sh = _mutated_cfd(tmp_path / "m", [])
    s = sh.read_text(encoding="utf-8")
    assert s.count(r"max\|Sp?\|\s+[-+]?nan") == 1
    sh.write_text(s.replace(r"max\|Sp?\|\s+[-+]?nan", r"max\|S\|\s+-?nan"), encoding="utf-8")
    assert _sh(penv, out / "m", *_pope_args(), script=sh).returncode == 0
    assert _variant(out / "m", "SandiaD3_kEP_C1_1.52_m3g_tdac_EDC05")[1]["run"]["pope_nan"] is False


def test_v3_pope_old_small_guard_refused(stub, tmp_path):
    """тело с защитой rMin И прежней проверкой «if (r < SMALL)» - отказ кода 21 (прежняя защита не срабатывает на оси
    m3g); мутация - без этой проверки в сценарии кейс собирается"""
    env, out = stub
    args = ("--calib", "v3", "--turb", "kEpsilonPope", "--c1", "1.52", "--setup-only")
    both = ('            if (r < rMin)\n', '            if (r < SMALL) continue;\n            if (r < rMin)\n')
    sh = _mutated_cfd(tmp_path / "m", [both])
    pope = (sh.parent / "sandiaD_pope.py").read_text(encoding="utf-8")
    assert "if (r < SMALL) continue;" in pope and "if (r < rMin)" in pope
    r = _sh(env, out / "m", *args, script=sh)
    assert r.returncode == 21 and "r < SMALL" in r.stderr, r.stderr[-1500:]
    s = sh.read_text(encoding="utf-8")
    guard = next(ln for ln in s.splitlines(keepends=True) if "if (r < SMALL)" in ln and "fail 21" in ln)
    sh.write_text(s.replace(guard, " " * (len(guard) - len(guard.lstrip())) + ":\n"), encoding="utf-8")
    r = _sh(env, out / "m2", *args, script=sh)
    assert r.returncode == 0, r.stderr[-1500:]


def test_v3_cold_flame_probes(stub):
    """холодный старт v3: functions.flameProbes (probes, T, каждые 10) с точками sandiaD_probe3_digest.py
    --probe-locations, число точек прочитано обратно (54), v3minmax при --diag не затёрт; фазы cold < chemcheck < hot;
    горячий старт - без flameProbes"""
    env, out = stub
    r = _sh(env, out, "--calib", "v3", "--c1", "1.52", "--init", "cold", "--cold", "6", "--hot", "4", "--write", "2",
            "--np", "2", "--diag")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = _variant(out, "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05")
    cd = _txt(d / "system" / "controlDict")
    assert re.search(r"flameProbes\s*\{[^}]*type\s+probes\s*;", cd) and "v3minmax" in cd
    rows = {x[1]: x[2] for x in _rows(d)}
    assert rows["functions.flameProbes.points"] == "54" and rows["functions.flameProbes.type"] == "probes"
    assert rows["functions.flameProbes.writeInterval"] == "10" and rows["functions.v3minmax.type"] == "fieldMinMax"
    m = re.search(r"probeLocations\s*(\(.*?\)\s*\))\s*;", cd, re.S)
    assert m and m.group(1).count("(") == 55 and D3.probe_locations_foam().replace(" ", "") in re.sub(r"\s+", "",
                                                                                                    m.group(1)) + ")"
    ph = list(json.loads((d / "_status.json").read_text())["phases_s"])
    assert ph.index("cold") < ph.index("chemcheck") < ph.index("hot"), ph
    r = _sh(env, out / "hot", "--calib", "v3", "--c1", "1.52", "--init", "fdab", "--hot", "4", "--write", "2", "--np",
            "2", "--diag")
    assert r.returncode == 0, r.stderr[-1500:]
    assert "flameProbes" not in _txt(out / "hot" / "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05" / "system" / "controlDict")


# --------------------------------------------------------------------------- проба 3, круг 4: мода оси, H5 (R11), флаги R1
AX_A_FIXTURE, AX_B_FIXTURE, AX_C_FIXTURE = (2.073946897e-4, 0.2910356205), (2.073946897e-4, 0.2879389799), \
    (2.073946897e-4, 0.2849)
PX_A_FIXTURE, PX_B_FIXTURE = (2.073946897e-4, 0.4761592804), (2.073946897e-4, 0.4712819004)


def _axis_log_FIXTURE(last, T_loc=None, p_loc=None, t0=5000, drop_diag=(), y=lambda n: 0.0, **kw):
    """журнал _log3_FIXTURE с местами max(T) и min(p) по итерациям (FIXTURE): T_loc(n), p_loc(n) -> (x, z) или None
    (место прежнее); drop_diag - итерации без строк fieldMinMax; y(n) - координата клина (около 1e-22, в ключ не идёт)"""
    out, cur = [], None
    for ln in _log3_FIXTURE(t0, last, **kw).splitlines():
        m = re.match(r"^Time = (\d+)$", ln)
        if m:
            cur = int(m.group(1))
        if cur in drop_diag and (" in cell " in ln or "fieldMinMax" in ln):
            continue
        for key, f in (("max(T)", T_loc), ("min(p)", p_loc)):
            if f and cur is not None and ln.lstrip().startswith(key + " =") and f(cur):
                x, z = f(cur)
                ln = re.sub(r"at location \([^)]*\)", f"at location ({x!r} {y(cur)!r} {z!r})", ln)
        out.append(ln)
    return "\n".join(out) + "\n"


def _alt_FIXTURE(a, b, start, n, other=None):
    """место по итерациям: a, b, a, b ... на [start, start + n), иначе other (None - прежнее место журнала)"""
    return lambda it: (a if (it - start) % 2 == 0 else b) if start <= it < start + n else other


def test_probe3_axis_mode_FIXTURE():
    """мода оси (флаг механизма): место max(T) или min(p) чередуется между двумя ячейками ≥ 10 итераций подряд - флаг;
    9 - нет; цикл из трёх ячеек - нет; пропуск итерации и третья ячейка рвут серию; y клина (1e-22) в ключ не идёт;
    чередование вне осевого ряда - флаг без axis_row; без строк fieldMinMax - «не определено»"""
    def ev(log, vid="R3"):
        return D3.evaluate(log.splitlines(), "FIXTURE", {"exit_code": 0, "phase": "done"}, None, vid, t0=5000)
    r = ev(_axis_log_FIXTURE(5400, T_loc=_alt_FIXTURE(AX_A_FIXTURE, AX_B_FIXTURE, 5100, 10)))
    am = r["axis_mode"]
    assert am["flag"] is True and am["axis_row"] is True and r["verdict"] == "SURVIVED"       # флаг - не вердикт
    t = am["hot"]["max(T)"]
    assert t["present"] and t["longest"] == 10 and (t["from"], t["to"]) == (5100, 5109) and t["runs"] == 1
    assert t["cells"] == [pytest.approx(list(AX_A_FIXTURE), abs=1e-9), pytest.approx(list(AX_B_FIXTURE), abs=1e-9)]
    assert am["hot"]["min(p)"]["present"] is False and "max(T) 0.2910<->0.2879 м, 10 итераций с 5100" in am["summary"]
    assert ev(_axis_log_FIXTURE(5400, T_loc=_alt_FIXTURE(AX_A_FIXTURE, AX_B_FIXTURE, 5100, 9)))["axis_mode"]["flag"] is False
    cyc = (AX_A_FIXTURE, AX_B_FIXTURE, AX_C_FIXTURE)
    r = ev(_axis_log_FIXTURE(5400, T_loc=lambda it: cyc[it % 3] if 5100 <= it < 5160 else None))
    assert r["axis_mode"]["flag"] is False and r["axis_mode"]["hot"]["max(T)"]["longest"] == 2
    # третья ячейка в середине серии 12 рвёт её (5 и 6); пропуск строк fieldMinMax одной итерации - тоже
    alt = _alt_FIXTURE(AX_A_FIXTURE, AX_B_FIXTURE, 5100, 12)
    r = ev(_axis_log_FIXTURE(5400, T_loc=lambda it: AX_C_FIXTURE if it == 5105 else alt(it)))
    assert r["axis_mode"]["flag"] is False and r["axis_mode"]["hot"]["max(T)"]["longest"] < 10
    r = ev(_axis_log_FIXTURE(5400, T_loc=alt, drop_diag=(5106,)))
    assert r["axis_mode"]["flag"] is False and r["axis_mode"]["hot"]["max(T)"]["longest"] == 6
    assert ev(_axis_log_FIXTURE(5400, T_loc=alt, y=lambda it: (it % 2) * 3e-22))["axis_mode"]["flag"] is True
    # min(p) - своя серия; вне осевого ряда (r 0,01 м) - флаг, но axis_row False
    r = ev(_axis_log_FIXTURE(5400, p_loc=_alt_FIXTURE(PX_A_FIXTURE, PX_B_FIXTURE, 5200, 11)))
    assert r["axis_mode"]["flag"] is True and r["axis_mode"]["hot"]["min(p)"]["longest"] == 11
    assert r["axis_mode"]["hot"]["min(p)"]["z_mean"] == pytest.approx(0.4737206, abs=1e-6)
    r = ev(_axis_log_FIXTURE(5400, T_loc=_alt_FIXTURE((0.01, 0.29), (0.01, 0.30), 5100, 12)))
    assert r["axis_mode"]["flag"] is True and r["axis_mode"]["axis_row"] is False
    # до начала счёта с химией (chemistry_from 5100) - не в счёт горячей фазы: 16 итераций до него - нет; 20 с 5095 -
    # в счёт 14 (5101-5114)
    def ev0(log):
        return D3.evaluate(log.splitlines(), "FIXTURE", {"exit_code": 0, "phase": "done"}, None, "R3", t0=5100)
    assert ev0(_axis_log_FIXTURE(5400, T_loc=_alt_FIXTURE(AX_A_FIXTURE, AX_B_FIXTURE, 5085, 16)))["axis_mode"]["flag"] \
        is False
    t = ev0(_axis_log_FIXTURE(5400, T_loc=_alt_FIXTURE(AX_A_FIXTURE, AX_B_FIXTURE, 5095, 20)))["axis_mode"]["hot"]["max(T)"]
    assert t["present"] and (t["from"], t["to"], t["longest"]) == (5101, 5114, 14)
    nodiag = "\n".join(ln for ln in _log_FIXTURE(5400).splitlines() if " in cell " not in ln and "fieldMinMax" not in ln)
    r = ev(nodiag)
    assert r["axis_mode"]["flag"] is None and "не определено" in r["axis_mode"]["summary"]


def test_probe3_axis_mode_probe2_traces():
    """второй способ: детектор на трассах пробы 2 (probe2_results.json 6ec0, diag_trace_before - 11 итераций до первого
    нарушения): флаг у Q1 (max(T) 10), Q3 (min(p) 10), Q4 (11 и 11 - без химии); у Q0 - 7 (с начала трассы, рвётся на
    5133), у Q2 (m2p) - нет; ячейки - AXIS_MODE['p2_ref']"""
    p = HERE / "calib_aws" / "20261207T032543Z-6ec0" / "probe2_results.json"
    v = json.loads(p.read_text(encoding="utf-8"))["variants"]
    got = {}
    for q in ("Q0", "Q1", "Q2", "Q3", "Q4"):
        its = {t["iter"]: dict(diag={k: dict(location=t[k]) for k in D3.AXIS_MODE["keys"] if t.get(k)})
               for t in v[q]["diag_trace_before"]}
        got[q] = {k: D3.alternation(its, k) for k in D3.AXIS_MODE["keys"]}
    assert {q: (g["max(T)"]["longest"], g["min(p)"]["longest"]) for q, g in got.items()} == \
        dict(Q0=(7, 7), Q1=(10, 9), Q2=(2, 2), Q3=(8, 10), Q4=(11, 11))
    assert [q for q, g in got.items() if any(x["present"] for x in g.values())] == ["Q1", "Q3", "Q4"]
    ref = D3.AXIS_MODE["p2_ref"]
    q0 = got["Q0"]
    assert q0["max(T)"]["from"] == 5126 and q0["max(T)"]["to"] == 5132 and q0["max(T)"]["axis_row"]
    assert sorted(c[1] for c in q0["max(T)"]["cells"]) == pytest.approx(ref["max_T_z"], abs=1e-9)
    assert sorted(c[1] for c in q0["min(p)"]["cells"]) == pytest.approx(ref["min_p_z"], abs=1e-9)
    assert all(c[0] == pytest.approx(ref["x_m"], abs=1e-9) for c in q0["max(T)"]["cells"])
    assert not got["Q2"]["max(T)"]["present"] and not got["Q2"]["min(p)"]["axis_row"]
    # min(p) Q3 сдвинута против Q0 на одну ячейку (4,8 мм) без переноса выхода - порог R3 вдвое больше
    dz = q0["min(p)"]["z_mean"] - got["Q3"]["min(p)"]["z_mean"]
    assert 0.004 < dz < D3.AXIS_MODE["upstream_dz_m"] == 0.010


def test_probe3_cold_axis_mode_and_flags_FIXTURE(tmp_path):
    """холодный старт (круг 4): мода оси в фазе без химии - флаг варианта; K3 и K4 после 300 итераций воспламенения -
    флаги (итерация, поле, min), не срыв: одиночный bounding около 5700 - IGNITION_ONLY с флагом K3; срыв R1 - только K1,
    K5, K6, K7"""
    run = tmp_path / "FIXTURE_run"
    cold = _axis_log_FIXTURE(60, T_loc=_alt_FIXTURE(AX_A_FIXTURE, AX_B_FIXTURE, 10, 20), t0=0, s_iter=0.3)
    d = _case3_FIXTURE(run, "R1", _log3_FIXTURE(5300, 6200, s_iter=3.0, bound=(5700,)), 0, t0=5300, cold_log=cold,
                       cold_iters=5300)
    r = D3.digest_case(d, "R1")
    assert r["verdict"] == "IGNITION_ONLY" and r["first_collapse"] is None and r["collapse_marks"] == {}
    assert r["cold_flags"] == {"K3": 1} and r["first_cold_flag"]["iter"] == 5700 and "с флагами K3×1" in r["summary"]
    assert r["first_cold_flag"]["fields"] == [dict(field="k", min=-7050.2), dict(field="epsilon", min=-2.7e6)]
    assert r["ignition_check"]["verdict"] == "PASS" and r["ignition_check"]["flags"] == {"K3": 1}
    assert r["axis_mode"]["flag"] is True and r["axis_mode"]["hot"]["max(T)"]["present"] is False
    assert r["axis_mode"]["cold"]["max(T)"]["longest"] == 20 and r["cold_phase"]["axis_mode"]["max(T)"]["present"]
    # круг 5: ставка фазы без химии по блокам (читается и при SHORT): 60 итераций по 0,3 с
    assert r["cold_phase"]["rate_profile"] == [[1, 60, 0.3, pytest.approx(0.3, abs=0.02)]]

    def cold_ev(**kw):
        return D3.evaluate(_log3_FIXTURE(5300, 6000, **kw).splitlines(), "FIXTURE", {"exit_code": 0, "phase": "done"},
                           None, "R1", t0=5300)
    r = cold_ev(p0={5700: 0.9})
    assert r["verdict"] == "IGNITION_ONLY" and r["cold_flags"] == {"K4": 1} and r["first_collapse"] is None
    for kw, mark in ((dict(flow={5700: 9e-8}), "K5"), (dict(tmax={5700: 3001.0}), "K6"), (dict(fatal=5700), "K1")):
        r = cold_ev(**kw)
        assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == mark, mark
    r = D3.evaluate(_log3_FIXTURE(5300, 6000).replace("max(mag(U)) = 55 ", "max(mag(U)) = 1200 ").splitlines(),
                    "FIXTURE", {"exit_code": 0}, None, "R1", t0=5300)
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == "K7" and "1200" in r["first_collapse"]["detail"]
    # отображённый старт: K3 и K4 - срыв, как раньше (флагов нет); K7 - тоже
    r = D3.evaluate(_log_FIXTURE(5400, bound=(5200,)).splitlines(), "FIXTURE", {"exit_code": 0}, None, "R11", t0=5000)
    assert r["verdict"] == "COLLAPSE" and r["cold_flags"] == {} and r["first_collapse"]["mark"] == "K3"
    r = D3.evaluate(_log_FIXTURE(5400).replace("max(mag(U)) = 55 ", "max(mag(U)) = 999.9 ").splitlines(), "FIXTURE",
                    {"exit_code": 0}, None, "R11", t0=5000)
    assert r["verdict"] == "SURVIVED"                                         # порог K7 - 1000
    assert D3.COLD_COLLAPSE == ("K1", "K5", "K6", "K7") and D3.COLD_FLAGS == ("K3", "K4")


def test_probe3_rate_profile_clock_FIXTURE():
    """D17: rate_profile - [от, до, exec, clock]: столбец clock - из ClockTime, а не из ExecutionTime (FIXTURE: ClockTime
    вдвое больше)"""
    log = _log3_FIXTURE(5300, 6400, s_iter=4.0)
    log = re.sub(r"ClockTime = (\d+) s", lambda m: f"ClockTime = {2 * int(m.group(1))} s", log)
    r = D3.evaluate(log.splitlines(), "FIXTURE", {"exit_code": 0}, None, "R1", t0=5300)
    rp = r["rate_profile"]
    assert rp[0][:3] == [5301, 5801, 4.0] and rp[0][3] == pytest.approx(8.0, abs=0.01)
    assert all(row[3] == pytest.approx(2 * row[2], abs=0.01) for row in rp)
    assert r["s_per_iter_clock_last"] == pytest.approx(8.0, abs=0.05) and r["s_per_iter_last"] == pytest.approx(4.0)


def test_pope_branch_sign():
    """C2: chi ≥ 0 - явный источник S = rho Ceps3 chi eps²/k (eqn.source() -= S*V), chi < 0 - неявный сток Sp = rho Ceps3
    chi eps/k (eqn.diag() += Sp*V); перестановка ветвей или знака условия ловится"""
    e = POPE.POPE_ENTRY
    pat = re.compile(r"if \(chi >= 0\)\s*\{\s*S\[i\] = rho\[i\]\*Ceps3\*chi\*sqr\(ei\)/ki;\s*\}\s*else\s*\{\s*"
                     r"Sp\[i\] = rho\[i\]\*Ceps3\*chi\*ei/ki;\s*\}")
    m = pat.search(e)
    assert m and len(pat.findall(e)) == 1 and e.count("if (chi") == 1
    assert e.index("eqn.source() -= S*V;") > m.end() and e.index("eqn.diag() += Sp*V;") > m.end()
    for old, new in (("if (chi >= 0)", "if (chi <= 0)"), ("if (chi >= 0)", "if (chi < 0)"),
                     ("S[i] = rho[i]*Ceps3*chi*sqr(ei)/ki;", "Sp[i] = rho[i]*Ceps3*chi*ei/ki;")):
        assert not pat.search(e.replace(old, new, 1)), (old, new)


def test_v3_cold_flame_probes_count_mismatch(stub, tmp_path):
    """S7: прочитано обратно 53 точки flameProbes вместо 54 - отказ, код 27 (обёртка foamDictionary FIXTURE)"""
    env, out = stub
    w = tmp_path / "FIXTURE_wrap"
    w.mkdir()
    real = Path(env["PATH"].split(os.pathsep)[0]) / "foamDictionary"
    f = w / "foamDictionary"
    short = "(" + " ".join(["(0 0 0)"] * 53) + ")"
    f.write_text("#!/bin/bash\ncase \" $* \" in *\" functions.flameProbes.probeLocations -value \"*) echo '"
                 + short + f"'; exit 0;; esac\nexec \"{real}\" \"$@\"\n")
    f.chmod(f.stat().st_mode | stat.S_IEXEC)
    args = ("--calib", "v3", "--c1", "1.52", "--init", "cold", "--cold", "6", "--np", "2", "--setup-only")
    r = _sh(dict(env, PATH=f"{w}{os.pathsep}{env['PATH']}"), out / "bad", *args)
    assert r.returncode == 27 and "flameProbes: скобок прочитано 54, записано 55" in r.stderr, (r.returncode,
                                                                                               r.stderr[-800:])
    assert _sh(env, out / "ok", *args).returncode == 0


def test_v3_rdt_damping_n_outer(stub):
    """--rdt-damping и --n-outer (R11, H5): PIMPLE.rDeltaTDampingCoeff и nOuterCorrectors в system/fvSolution, чтение
    обратно (_v3_readback.tsv, readback), заявленное (requested), хвосты имени; без ключей - шаблон 1 и 1 читается
    обратно; неверные значения и v2 - код 2"""
    env, out = stub
    r = _sh(env, out, "--calib", "v3", "--c1", "1.52", "--rdt-damping", "0.5", "--n-outer", "2", "--setup-only")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = _variant(out, "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05_rd0.5_no2")
    fv = _txt(d / "system" / "fvSolution")
    pim = re.search(r"\bPIMPLE\s*\{(.*?)\n\}", fv, re.S).group(1)
    assert re.search(r"\brDeltaTDampingCoeff\s+0\.5\s*;", pim) and re.search(r"\bnOuterCorrectors\s+2\s*;", pim)
    assert re.search(r"\bnCorrectors\s+3\s*;", pim) and re.search(r"\brDeltaTSmoothingCoeff\s+0\.025\s*;", pim)
    assert float(_row(d, "PIMPLE.rDeltaTDampingCoeff")) == 0.5 and _row(d, "PIMPLE.nOuterCorrectors") == "2"
    assert v["readback"]["rDeltaTDampingCoeff"] == 0.5 and v["readback"]["nOuterCorrectors"] == 2
    assert v["requested"]["rdt_damping"] == 0.5 and v["requested"]["n_outer"] == 2
    assert D3._declared(dict(requested=dict(D3.EXPECT["R11"])), "R11") == (True, [])
    assert _sh(env, out / "n", "--calib", "v3", "--c1", "1.52", "--setup-only").returncode == 0
    d, v = _variant(out / "n", "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05")
    assert float(_row(d, "PIMPLE.rDeltaTDampingCoeff")) == 1.0 and _row(d, "PIMPLE.nOuterCorrectors") == "1"
    assert v["readback"]["rDeltaTDampingCoeff"] == 1.0 and v["readback"]["nOuterCorrectors"] == 1
    assert v["requested"]["rdt_damping"] is None and v["requested"]["n_outer"] is None
    ok, mm = D3._declared(v, "R11")
    assert not ok and any("rdt_damping" in x for x in mm) and any("n_outer" in x for x in mm)
    for bad in (["--calib", "v3", "--c1", "1.52", "--rdt-damping", "0"],                          # FIXTURE
                ["--calib", "v3", "--c1", "1.52", "--rdt-damping", "1.5"],
                ["--calib", "v3", "--c1", "1.52", "--rdt-damping", "5e-1"],
                ["--calib", "v3", "--c1", "1.52", "--rdt-damping", "abc"],
                ["--calib", "v3", "--c1", "1.52", "--n-outer", "0"],
                ["--calib", "v3", "--c1", "1.52", "--n-outer", "1.5"],
                ["--c1", "1.52", "--rdt-damping", "0.5"], ["--c1", "1.52", "--n-outer", "2"]):
        r = _sh(env, out / "bad", *bad, "--setup-only")
        assert r.returncode == 2 and ("--rdt-damping" in r.stderr or "--n-outer" in r.stderr), (bad, r.stderr[-300:])


def test_v3_rdt_damping_readback_mismatch_is_21(stub, tmp_path):
    """чтение обратно nOuterCorrectors или rDeltaTDampingCoeff не совпало с записанным (обёртка foamDictionary FIXTURE,
    отвечает 1 - значение шаблона) - код 21: R11 не уйдёт в счёт с демпфированием 1 как заявленная проверка H5"""
    env, out = stub
    real = Path(env["PATH"].split(os.pathsep)[0]) / "foamDictionary"
    for key, args, msg in (("PIMPLE.nOuterCorrectors", ("--n-outer", "2"), "nOuterCorrectors прочитан обратно как '1'"),
                           ("PIMPLE.rDeltaTDampingCoeff", ("--rdt-damping", "0.5"),
                            "rDeltaTDampingCoeff прочитан обратно как '1', ожидалось 0.5")):
        w = tmp_path / ("FIXTURE_wrap_" + key.split(".")[1])
        w.mkdir()
        f = w / "foamDictionary"
        f.write_text(f"#!/bin/bash\ncase \" $* \" in *\" {key} -value \"*) echo 1; exit 0;; esac\n"
                     f"exec \"{real}\" \"$@\"\n")
        f.chmod(f.stat().st_mode | stat.S_IEXEC)
        r = _sh(dict(env, PATH=f"{w}{os.pathsep}{env['PATH']}"), out / key, "--calib", "v3", "--c1", "1.52", *args,
                "--setup-only")
        assert r.returncode == 21 and msg in r.stderr, (key, r.returncode, r.stderr[-800:])


def test_chain_v3_rdt_damping_dry_run(tmp_path):
    """цепочка передаёт --rdt-damping и --n-outer обеим ступеням; формат - код 2; без ключей - их нет"""
    out = tmp_path / "FIXTURE_out"
    base = ["bash", str(CHAIN3), "--turb", "kEpsilon", "--c1", "1.52", "--dry-run", "--out", str(out)]
    r = subprocess.run(base + ["--rdt-damping", "0.5", "--n-outer", "2", "--tag", "r11", "--stages", "tdac,tight",
                               "--init", "case:/FIXTURE/a"], capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, r.stderr
    lines = r.stdout.strip().splitlines()
    assert len(lines) == 2 and all("--rdt-damping 0.5" in ln and "--n-outer 2" in ln for ln in lines)
    assert "--name SandiaD3_kE_C1_1.52_m3g_tdac_EDC05_r11 " in lines[0] and "EDC05_r11_rd" not in lines[0]
    for bad in (["--rdt-damping", "0"], ["--rdt-damping", "2"], ["--rdt-damping", "1e-1"], ["--n-outer", "0"],
                ["--n-outer", "x"]):                                                              # FIXTURE
        r = subprocess.run(base + bad, capture_output=True, text=True, timeout=60)
        assert r.returncode == 2 and bad[0] in r.stderr, bad
    r = subprocess.run(base + ["--tag", "r0"], capture_output=True, text=True, timeout=60)
    assert r.returncode == 0 and "--rdt-damping" not in r.stdout and "--n-outer" not in r.stdout


def test_probe3_mechanism_axis_readings_FIXTURE():
    """круг 4-5, записано до прогона: R11 (H5) - чтения по моде; COLLAPSE R3/R4/R5 при моде (или неопределённой моде) не
    опровергает H2/H1/H6, без моды - ослабляет. Круг 5: «без моды» читается, только если контроль R0 действителен, у R0
    мода в осевом ряду и вариант дошёл до её серии + 10; чередование вне оси - не мода оси; сдвиг срыва против R0 > +50 -
    частичный эффект; R11 COLLAPSE с модой - H5 не подтверждена и не опровергнута (потолок ×2)"""
    ok = dict(R0_am=True)                                     # контроль с модой оси (серия с 5093)
    m = D3.mechanism(_res3_FIXTURE(R11="SURVIVED", R11_am=False, **ok))
    assert "H5 подтверждена как средство" in m["H5"] and "не разделено" in m["H5"] and "не локализовано" in m["H5"]
    assert "призмах" not in m["H5"] and "согласуется" in m["R3_R4_R5"]
    assert "частично" in D3.mechanism(_res3_FIXTURE(R11="SURVIVED", R11_am=True, **ok))["H5"]
    m = D3.mechanism(_res3_FIXTURE(R11_am=True, **ok))
    assert "не подтверждена, но не опровергнута" in m["H5"] and "меньше ×2" in m["H5"] and "PROBE4_H5_TIGHT" in m["H5"]
    assert "H5 при 0,5 и 2 опровергнута" not in m["H5"] and "R3_R4_R5" not in m and "срыв на месте (Δ +0" in m["H5"]
    m = D3.mechanism(_res3_FIXTURE(R11_am=False, **ok))
    assert "не единственный" in m["H5"] and "не опровержение" in m["R3_R4_R5"]
    # круг 6 (PAST_R0): R11 TERMINATED на 5180 (+44 от 5136) - вывода нет; на 5300 (+164) - пережил точку срыва контроля
    assert "вывода нет" in D3.mechanism(_res3_FIXTURE(R11="TERMINATED", R11_last=5180))["H5"]
    h5 = D3.mechanism(_res3_FIXTURE(R11="TERMINATED"))["H5"]
    assert h5.startswith("R11 TERMINATED: пережил точку срыва контроля R0 (5136) на 164 итераций") and "вывода нет" not in h5
    # контроль R0 без моды оси (детектор на контроле не сработал): «без моды» не читается - не определено
    for v11 in ("SURVIVED", "COLLAPSE"):
        m = D3.mechanism(_res3_FIXTURE(R11=v11, R11_am=False, R0_am=False))
        assert "мода в контроле R0 не зафиксирована - не определено" in m["H5"] and "R3_R4_R5" not in m, v11
        assert "подтверждена" not in m["H5"].replace("не подтверждена", "") and "не единственный" not in m["H5"], v11
    # R11 сорвался на 5012 без моды - раньше, чем серия R0 (5093) + 10: мода не определена
    m = D3.mechanism(_res3_FIXTURE(R11_am=False, R11_at=5012, R11_last=5012, **ok))
    assert "кончился на 5012, раньше 5103" in m["H5"] and "не единственный" not in m["H5"] and "R3_R4_R5" not in m
    # контроль R0 недействителен (строгое нарушение не на 5136 ± 3): R3-R5, R8-R11 не ранжируются
    m = D3.mechanism(_res3_FIXTURE(R0_at=5100, R11="SURVIVED", R11_am=False, R3_am=False, **ok))
    assert m["H5"] == "R11 SURVIVED: не ранжируется (контроль R0 недействителен)" and "R3_R4_R5" not in m
    assert m["H2"] == "R3 COLLAPSE: не ранжируется (контроль R0 недействителен)" and "R3_outlet" in m
    assert "не ранжируется" in m["R3_outlet"] and "не ранжируется" in m["H3"] and "R0 недействителен" in m["control"]
    assert "control" not in D3.mechanism(_res3_FIXTURE(**ok))
    for vid, key, hyp in (("R3", "H2", "H2"), ("R4", "H1_pilot", "H1"), ("R5", "H6", "H6")):
        m = D3.mechanism(_res3_FIXTURE(**{vid + "_am": True}))
        assert "не опровергнута" in m[key] and "мода оси не устранена" in m[key] and hyp in m[key], vid
        m = D3.mechanism(_res3_FIXTURE())                                     # нет fieldMinMax - не определено
        assert "не опровергнута" in m[key] and "не определена" in m[key], vid
        m = D3.mechanism(_res3_FIXTURE(**{vid + "_am": False}, **ok))
        assert "ослаблена" in m[key] and "не опровергнута" not in m[key] and "на месте (Δ +0" in m[key], vid
        m = D3.mechanism(_res3_FIXTURE(**{vid + "_am": False}, R0_am=False))   # у R0 моды нет - не определено
        assert "не определено" in m[key] and "ослаблена" not in m[key] and "не опровергнута" in m[key], vid
        # вне оси (серия ≥ 10 у пары ячеек r 0,01 м): не мода оси - «при моде оси» не читается
        m = D3.mechanism(_res3_FIXTURE(**{vid + "_am": True, vid + "_axis": False}, **ok))
        assert "при моде оси" not in m[key] and "ослаблена" in m[key] and "off_axis" in m[key], vid
        assert "не определено" in D3.mechanism(_res3_FIXTURE(**{vid + "_am": True, vid + "_axis": False}))[key], vid
        # сдвиг срыва против R0 (5136): +64 - частичный эффект, +44 - на месте
        m = D3.mechanism(_res3_FIXTURE(**{vid + "_am": False, vid + "_at": 5200}, **ok))
        assert "частичный эффект" in m[key] and "отложен на 64" in m[key] and "ослаблена" not in m[key], vid
        m = D3.mechanism(_res3_FIXTURE(**{vid + "_am": False, vid + "_at": 5180}, **ok))
        assert "ослаблена" in m[key] and "на месте (Δ +44" in m[key], vid
    m = D3.mechanism(_res3_FIXTURE(R11_am=True, R11_at=5300, **ok))
    assert "отложен на 164" in m["H5"] and "частичный эффект" in m["H5"]
    assert "чтение 2" in D3.mechanism(_res3_FIXTURE(R3_am=True))["H2"]
    assert "R3_outlet" not in D3.mechanism(_res3_FIXTURE())
    # R3: мода min(p) оси против R0 (z 0,4737 м, серия с 5093)
    def out3(r3, **kw):
        res = _res3_FIXTURE(R0_am=True, **kw)
        res["R3"]["axis_mode"] = r3
        return D3.mechanism(res)["R3_outlet"]
    # круг 6 (R3_BOTH): исчезновение - согласуется с чтением 2 (выход), чтение 1 (шов) не исключено - не «выходу»
    s = out3(_am_FIXTURE(False))
    assert "согласуется с чтением 2" in s and "чтение 1 (шов) не исключено" in s and "приписывается" not in s
    s = out3(_am_FIXTURE(True, pz=0.4737 - 0.011))
    assert "вверх по потоку на 11.0 мм" in s and "чтение 1 (шов) не исключено" in s and "PROBE4_SEAM_OUTLET" in s
    assert "на месте" in out3(_am_FIXTURE(True, pz=0.4737 - 0.0049))          # одна ячейка (как Q3 против Q0)
    s = out3(_am_FIXTURE(True, pz=0.4737 + 0.011))                              # вниз по потоку на 11 мм: вывода нет
    assert "вниз по потоку на 11.0 мм" in s and "вывода нет" in s and "на месте" not in s and "приписывается" not in s
    assert "на месте" in out3(_am_FIXTURE(True, pz=0.4737 + 0.0099))
    assert "не определены" in out3(_am_FIXTURE(False), R3_last=5050)          # R3 кончился до серии R0 + 10
    s = out3(_am_FIXTURE(True, axis=False))                                     # только вне оси - не мода оси
    assert "согласуется с чтением 2" in s and "чтение 1 (шов) не исключено" in s and "off_axis" in s
    res = _res3_FIXTURE(R0_am=False)
    res["R3"]["axis_mode"] = _am_FIXTURE(False)
    assert "не зафиксирована" in D3.mechanism(res)["R3_outlet"]                # у R0 моды нет - исчезновение не читается
    res["R3"]["axis_mode"] = _am_FIXTURE(True, pz=0.4737 - 0.011)
    assert "проба 2" in D3.mechanism(res)["R3_outlet"]                         # положение - против пробы 2 (Q0)
    # размах моды по значениям R11 против R0 на общих итерациях; демпфирование - по dt_growth
    amp0 = {n: 10.0 for n in range(5010, 5131)}
    amp11 = {n: 4.0 for n in range(5010, 5100)}
    res = _res3_FIXTURE(R0_am=True, R0_amp=amp0, R11_am=True, R11_amp=amp11,
                        R11_dtg=dict(damping_engaged="unlikely", overall_min_ratio_max=1.04, overall_max_ratio_max=1.1))
    a = D3.mode_amplitude(res, "R11")["min(p)"]
    assert a["common_iters"] == 90 and (a["from"], a["to"]) == (5010, 5099) and a["ratio"] == pytest.approx(0.4)
    m = D3.mechanism(res)
    assert "×0.40" in m["H5"] and "на 90 общих итерациях 5010-5099" in m["H5"] and "не достигался ни разу" in m["H5"]
    res["R11"]["dt_growth"] = dict(damping_engaged="possible", overall_near_cap=3, overall_near_cap_first=5050)
    assert "достигался (3 итераций, первая 5050" in D3.mechanism(res)["H5"]
    # круг 6: Overall - глобальный минимум шага, ячеек моды не видит - damping_engaged неинформативен по построению
    h5 = D3.mechanism(res)["H5"]
    assert "неинформативен" in h5 and "работал, вероятно, только nOuterCorrectors 2" not in h5
    assert "не наблюдаемо (строк Overall нет)" in D3.mechanism(_res3_FIXTURE(R11_am=True, **ok))["H5"]


def test_probe3_value_mode_and_dt_growth_FIXTURE(tmp_path):
    """круг 5: мера моды по значениям (смена знака первых разностей min(p), средний |Δ|, половина размаха периода 2 по
    вторым разностям) и доля итераций в сериях; строки setRDeltaT Overall - рост шага за итерацию и damping_engaged
    (R11, X 0,5 - потолок ×2: possible при отношении ≥ 1,9, unlikely - нет; R0, X 1 - n/a и счёт отношений ≥ 2); первые 2
    итерации после старта не в счёт; отношение R11 к R0 на общих итерациях (axis_mode_amplitude)"""
    alt = _alt_FIXTURE(PX_A_FIXTURE, PX_B_FIXTURE, 5050, 40)
    pv = lambda n: 99700.0 + ((10.0 if n % 2 else -10.0) if 5050 <= n < 5090 else 0.0)        # noqa: E731
    def ov(jump=None, k=2.0):
        return lambda n: (7e-7 * (k if jump and n >= jump else 1.0) * (1.0 + 1e-4 * (n % 3)), 3e-4)
    log = _axis_log_FIXTURE(5200, p_loc=alt, p_val=pv, overall=ov())
    r = D3.evaluate(log.splitlines(), "FIXTURE", {"exit_code": 0, "phase": "done"}, None, "R11", t0=5000)
    am = r["axis_mode"]
    assert am["flag"] and am["axis_row"] and am["axis_from"] == 5050 and am["off_axis"] == []
    assert am["fraction"]["min(p)"] == pytest.approx(40 / 200) and am["fraction"]["max(T)"] == 0.0
    va = am["value"]["min(p)"]
    # разности: 5050 -10, 5051-5089 ±20 (39), 5090 -10 (возврат к 99700 - тоже смена знака), 5091 - 0: серия 41
    assert va["longest"] == 41 and (va["from"], va["to"]) == (5050, 5090) and va["mean_abs_d"] == pytest.approx(800 / 41, rel=1e-5)
    assert va["amp_span"] == [5010, 5130] and va["amp_iters"] == 121
    # |v(n+1) - 2 v(n) + v(n-1)| / 4: 5051-5088 - 10 (38), 5050 и 5089 - 7,5, 5049 и 5090 - 2,5, остальные 0
    assert va["amp"] == pytest.approx((38 * 10.0 + 2 * 7.5 + 2 * 2.5) / 121, rel=1e-5)          # 6 знаков
    assert am["value"]["max(T)"]["longest"] <= 1                               # max(T) растёт монотонно (dT)
    g = r["dt_growth"]
    assert g["coeff"] == 0.5 and g["cap"] == 2.0 and g["damping_engaged"] == "unlikely" and g["overall_near_cap"] == 0
    assert g["overall_min_ratio_max"] == pytest.approx(1.0001, abs=2e-5) and g["pairs"] == 197
    assert g["overall_max_ratio_max"] == 1.0 and g["overall_ratio_ge_2"] == 0
    r = D3.evaluate(_axis_log_FIXTURE(5200, overall=ov(5100)).splitlines(), "FIXTURE", {"exit_code": 0}, None, "R11", t0=5000)
    g = r["dt_growth"]
    assert g["damping_engaged"] == "possible" and g["overall_near_cap_first"] == 5100
    assert g["overall_min_ratio_at"] == 5100 and g["overall_min_ratio_max"] == pytest.approx(2.0, abs=1e-3)
    # скачок ×2 на 5002 (до третьей итерации после старта - демпфирования ещё нет) - не в счёт
    r = D3.evaluate(_axis_log_FIXTURE(5200, overall=ov(5002)).splitlines(), "FIXTURE", {"exit_code": 0}, None, "R11", t0=5000)
    assert r["dt_growth"]["damping_engaged"] == "unlikely"
    # R0 (X 1): n/a; отношение ≥ 2 считается - сработал бы потолок ×2; Flow - до демпфирования
    r = D3.evaluate(_axis_log_FIXTURE(5200, overall=ov(5100, 2.5)).splitlines(), "FIXTURE", {"exit_code": 0}, None, "R0",
                    t0=5000)
    assert r["dt_growth"]["damping_engaged"] == "n/a" and r["dt_growth"]["overall_ratio_ge_2"] == 1
    assert r["dt_growth"]["cap"] is None and r["dt_growth"]["flow_min_ratio_max"] == pytest.approx(1.0)
    r = D3.evaluate(_axis_log_FIXTURE(5200).splitlines(), "FIXTURE", {"exit_code": 0}, None, "R11", t0=5000)
    assert r["dt_growth"]["damping_engaged"] is None and r["dt_growth"]["flow_min_ratio_max"] == pytest.approx(1.0)
    # _variant.json: rdt_damping заявлено 0,25 - потолок 1/(1 - 0,25)
    var = dict(requested=dict(D3.EXPECT["R11"], rdt_damping=0.25))
    r = D3.evaluate(_axis_log_FIXTURE(5200, overall=ov()).splitlines(), "FIXTURE", {"exit_code": 0}, var, "R11", t0=5000)
    assert r["dt_growth"]["cap"] == pytest.approx(4 / 3) and r["dt_growth"]["coeff"] == 0.25
    # Overall до «Time = N» относится к итерации N (как Flow)
    ts = D3.timescales(["Time scales min/max:", "    Flow        = 1e-06, 0.0003", "    Overall     = 2e-06, 0.0003",
                        "Time = 5001", "    Overall     = 4e-06, 0.0003", "Time = 5002"])
    assert ts == {5001: dict(flow=(1e-6, 3e-4), overall=(2e-6, 3e-4)), 5002: dict(overall=(4e-6, 3e-4))}
    # отношение размаха R11 к R0 на общих итерациях: R0 - ±10 Па, R11 - ±4 Па
    run = tmp_path / "FIXTURE_run"
    pv0 = lambda n: 99700.0 + (10.0 if n % 2 else -10.0)                     # noqa: E731
    pv11 = lambda n: 99700.0 + (4.0 if n % 2 else -4.0)                      # noqa: E731
    _case3_FIXTURE(run, "R0", _axis_log_FIXTURE(5137, p_loc=_alt_FIXTURE(PX_A_FIXTURE, PX_B_FIXTURE, 5001, 136),
                                                p_val=pv0, bound=(5136,), fatal=5137, flow={5136: 2.05e-8}), 30)
    _case3_FIXTURE(run, "R11", _axis_log_FIXTURE(5180, p_loc=_alt_FIXTURE(PX_A_FIXTURE, PX_B_FIXTURE, 5001, 179),
                                                 p_val=pv11, bound=(5175,), overall=ov()), 30)
    out = tmp_path / "FIXTURE_probe3_results.json"
    assert D3.main(["--run-dir", str(run), "--out", str(out)]) == 0
    res = json.loads(out.read_text(encoding="utf-8"))
    a = res["axis_mode_amplitude"]["R11"]["min(p)"]
    assert a["ratio"] == pytest.approx(0.4, abs=1e-3) and (a["from"], a["to"]) == (5010, 5130) and a["common_iters"] == 121
    assert res["collapse_delay"] == dict(R11=39) and res["mode_state"] == dict(R11="present")
    assert res["axis_mode_axis_row_by_variant"] == dict(R0=True, R11=True) and res["axis_mode_off_axis"] == {}
    assert res["dt_growth_by_variant"] == dict(R0=None, R11="unlikely") and res["damp_rule"] == D3.DAMP
    assert res["wave_a_rule3"]["r11_damping_engaged"] == "unlikely" and res["wave_a_rule3"]["r11_mode_state"] == "present"
    assert "×0.40" in res["mechanism"]["H5"]
    # круг 6: только машина A (R0, R11) - разбор частичный: правило волны A не применяется, указан сводный разбор;
    # круг 7: разбор машины - по _part.json в корне каталога разбора (без него разбор сводный, машина B - потеряна)
    (run / "_part.json").write_text('{"machine": "A", "note": "FIXTURE"}', encoding="utf-8")
    assert D3.main(["--run-dir", str(run), "--out", str(out)]) == 0
    res = json.loads(out.read_text(encoding="utf-8"))
    w = res["wave_a_rule3"]
    assert res["partial"] == ["B"] and w["rule"] is None and w["partial"] == ["B"] and w["next_probe"] is None
    assert D3.PARTIAL["command"] in w["reason"] and res["machines"]["present"] == ["A"]
    # с машиной B (R8) - сводный разбор: правило 6, первым - одно демпфирование, R11 COLLAPSE при моде - тесное
    (run / "_part.json").unlink()
    _case3_FIXTURE(run, "R8", _log_FIXTURE(5300), 0)
    assert D3.main(["--run-dir", str(run), "--out", str(out)]) == 0
    res = json.loads(out.read_text(encoding="utf-8"))
    w = res["wave_a_rule3"]
    assert res["partial"] is None and w["rule"] == 6 and w["next_probe"][0] == D3.PROBE4_H5_DAMP_ONLY
    assert w["next_probe"][3] == D3.PROBE4_H5_TIGHT and "×0.40" in res["mechanism"]["H5"]


def test_probe3_alternation_gap_and_offaxis_FIXTURE():
    """V3 (проверка круга 4): пропуск двух итераций подряд (5105 и 5106 - чётный, A/B не рвётся по чётности) в серии 12
    рвёт её; серия только вне оси - off_axis, axis_row False, axis_from None; серия оси короче самой длинной (вне оси) -
    axis_from по ней"""
    def ev(log):
        return D3.evaluate(log.splitlines(), "FIXTURE", {"exit_code": 0, "phase": "done"}, None, "R3", t0=5000)
    alt = _alt_FIXTURE(AX_A_FIXTURE, AX_B_FIXTURE, 5100, 12)
    t = ev(_axis_log_FIXTURE(5400, T_loc=alt, drop_diag=(5105, 5106)))["axis_mode"]["hot"]["max(T)"]
    assert t["longest"] < 10 and t["present"] is False and t["longest"] == 5
    assert ev(_axis_log_FIXTURE(5400, T_loc=alt))["axis_mode"]["hot"]["max(T)"]["longest"] == 12
    off = ((0.01, 0.29), (0.01, 0.30))
    am = ev(_axis_log_FIXTURE(5400, T_loc=_alt_FIXTURE(*off, 5100, 12)))["axis_mode"]
    assert am["flag"] is True and am["axis_row"] is False and am["off_axis"] == ["max(T)"] and am["axis_from"] is None
    assert am["hot"]["max(T)"]["off_axis_runs"] == 1 and "(вне оси)" in am["summary"]
    both = lambda n: _alt_FIXTURE(*off, 5100, 20)(n) or _alt_FIXTURE(AX_A_FIXTURE, AX_B_FIXTURE, 5200, 11)(n)  # noqa: E731
    am = ev(_axis_log_FIXTURE(5400, T_loc=both))["axis_mode"]
    t = am["hot"]["max(T)"]
    assert t["longest"] == 20 and not t["axis_row"] and t["axis_present"] and t["axis_from"] == 5200
    assert am["axis_row"] is True and am["axis_from"] == 5200 and am["off_axis"] == []
    assert t["axis_z_mean"] == pytest.approx((AX_A_FIXTURE[1] + AX_B_FIXTURE[1]) / 2, abs=1e-9)


def test_probe3_declared_readback_FIXTURE():
    """круг 5: ключи H5 сверяются и по чтению обратно (readback _variant.json): R11 с rDeltaTDampingCoeff 1 при заявленном
    0,5 - не подтверждено; R0 с 1 и 1 - подтверждено; None (ключа нет в fvSolution) - умолчание решателя 1 и 1"""
    rq = dict(D3.EXPECT["R11"])
    ok, mm = D3._declared(dict(requested=rq, readback=dict(rDeltaTDampingCoeff=1.0, nOuterCorrectors=2)), "R11")
    assert not ok and mm == ["readback.rDeltaTDampingCoeff: прочитано обратно 1.0, план 0.5"]
    ok, mm = D3._declared(dict(requested=rq, readback=dict(rDeltaTDampingCoeff=0.5, nOuterCorrectors=1)), "R11")
    assert not ok and mm == ["readback.nOuterCorrectors: прочитано обратно 1, план 2"]
    assert D3._declared(dict(requested=rq, readback=dict(rDeltaTDampingCoeff=0.5, nOuterCorrectors=2)), "R11") == (True, [])
    r0 = dict(D3.EXPECT["R0"])
    assert D3._declared(dict(requested=r0, readback=dict(rDeltaTDampingCoeff=1.0, nOuterCorrectors=1)), "R0") == (True, [])
    assert D3._declared(dict(requested=r0, readback=dict(rDeltaTDampingCoeff=None, nOuterCorrectors=None)), "R0") \
        == (True, [])
    assert D3._declared(dict(requested=r0), "R0") == (True, [])                # нет readback (старые кейсы) - не сверяется
    assert not D3._declared(dict(requested=r0, readback=dict(rDeltaTDampingCoeff=0.5)), "R0")[0]


# ----------------------------------------------------------------------------- проба 3: круг 6 (записано до прогона)
IO_FATAL_FIXTURE = ("Create time\n\nCreate mesh for time = 5000\n\n\n--> FOAM FATAL IO ERROR: (openfoam-2512)\n"
                    "Entry 'rDeltaTDampingCoeff' not found in dictionary FIXTURE/system/fvSolution/PIMPLE\n\n"
                    "    From bool Foam::dictionary::readEntry(...) const\n\nFOAM exiting\n\n")


def test_probe3_round6_config_fatal_FIXTURE(tmp_path):
    """круг 6 (CONFIG_FATAL): FATAL до конца первой итерации журнала фазы (до первой строки Time или на первой итерации) -
    SETUP, не K1/COLLAPSE: R11 - повтор, не PROBE4_H5_TIGHT и не «срыв не сняла»; R1 - не «шаблон v3 неустойчив»;
    FATAL после законченной итерации - K1, COLLAPSE, как раньше"""
    st30 = {"exit_code": 30, "phase": "hot"}
    for log, it, kind in ((IO_FATAL_FIXTURE, None, "FOAM FATAL IO ERROR"),
                          (_log_FIXTURE(5001, fatal=5001), 5001, "FOAM FATAL ERROR")):
        for vid in ("R11", "R3"):
            r = D3.evaluate(log.splitlines(), "FIXTURE", st30, None, vid, t0=5000)
            assert r["verdict"] == "SETUP" and r["first_collapse"] is None and r["collapse_marks"] == {}, (vid, it)
            cf = r["config_fatal"]                       # круг 7: + причина, первая строка сообщения, поправка ли
            assert {k: cf[k] for k in ("iter", "kind", "completed_before", "config", "log_phase", "completed_before_case")} \
                == dict(iter=it, kind=kind, completed_before=0, config=True, log_phase="hot", completed_before_case=0)
            assert cf["cause"] == ("setup" if it is None else "setup_or_instant") and cf["names_pope"] is False
            assert cf["message"] == ("Entry 'rDeltaTDampingCoeff' not found in dictionary FIXTURE/system/fvSolution/PIMPLE"
                                     if it is None else "Integration steps greater than maximum 10000")
            assert r["summary"].startswith(f"SETUP (FATAL до первой законченной итерации: {kind}, журнал hot, итерация {it}")
            assert "не срыв в смысле K-признаков" in r["summary"] and "постановки:" not in r["summary"]
    r = D3.evaluate(_log_FIXTURE(5002, fatal=5002).splitlines(), "FIXTURE", st30, None, "R11", t0=5000)
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == "K1" and r["config_fatal"] is None
    assert D3.fatal_scan(_log_FIXTURE(5002, fatal=5002).splitlines())["completed_before"] == 1
    # R7 с FATAL постановки: вердикт SETUP; круг 7 (POPE_SETUP) - IO ERROR не о поправке: SETUP_FAIL, A8 и A9 ждут
    r = D3.evaluate(IO_FATAL_FIXTURE.splitlines(), "FIXTURE", st30, dict(run=dict(solver_user="nobody")), "R7", t0=5000)
    assert r["verdict"] == "SETUP" and r["pope"]["verdict"] == "SETUP_FAIL" and "не считала" in " ".join(r["pope"]["reasons"])
    assert "ждут повтора R7" in r["pope"]["wave_a"] and "вне волны A" not in r["pope"]["wave_a"]
    # сводный разбор: R11 и R1 с FATAL постановки при действительном R0 и машине B
    run = tmp_path / "FIXTURE_run"
    _case3_FIXTURE(run, "R0", _log_FIXTURE(5137, bound=(5136,), fatal=5137, flow={5136: 2.05e-8}), 30)
    _case3_FIXTURE(run, "R11", IO_FATAL_FIXTURE, 30)
    _case3_FIXTURE(run, "R1", "", 30, t0=5300, cold_log=IO_FATAL_FIXTURE, phase="cold")
    _case3_FIXTURE(run, "R8", _log_FIXTURE(5300), 0)
    out = tmp_path / "FIXTURE_probe3_results.json"
    assert D3.main(["--run-dir", str(run), "--out", str(out)]) == 0
    res = json.loads(out.read_text(encoding="utf-8"))
    v, w, m = res["variants"], res["wave_a_rule3"], res["mechanism"]
    assert v["R11"]["verdict"] == "SETUP" and v["R1"]["verdict"] == "SETUP" and v["R1"]["config_fatal"]["log_phase"] == "cold"
    assert v["R1"]["ignition_check"]["verdict"] == "SETUP" and v["R0"]["verdict"] == "COLLAPSE"
    assert sorted(res["config_fatal_by_variant"]) == ["R1", "R11"] and res["partial"] is None
    assert w["rule"] == 6 and D3.PROBE4_H5_REPEAT in w["next_probe"] and D3.PROBE4_H5_TIGHT not in w["next_probe"]
    assert "R11 сорвался" not in w["reason"] and "срыв не сняли" not in w["reason"]
    assert "срыв не сняла" not in m["H5"] and "о H5 вывода нет" in m["H5"] and "CONFIG_FATAL" in m["H5"]
    assert "template" not in m and "неустойчив" not in json.dumps(m, ensure_ascii=False)
    assert "о шаблоне v3 на m3g вывода нет" in m["cold"] and "R1 - FOAM FATAL IO ERROR, журнал cold" in m["config_fatal"]
    # R1: круг 8 (CONFIG_FATAL_R8, поправка круга 7) - FATAL решателя химии на первой итерации с химией после законченной
    # фазы без химии (30 итераций) - SETUP «постановка или мгновенный срыв - не различено», как у R3 (круг 7 давал K1,
    # COLLAPSE и «шаблон v3 неустойчив»: фаза без химии постановку химии не проверяет); FATAL после законченной итерации
    # холодной фазы - K1, COLLAPSE, «шаблон v3 неустойчив» (как раньше)
    cold_ok = _log3_FIXTURE(0, 30, s_iter=0.3, T0=1880.0, dT=0.0)
    d = _case3_FIXTURE(tmp_path / "FIXTURE_r1a", "R1", _log3_FIXTURE(5300, 5301, fatal=5301), 30, t0=5300,
                       cold_log=cold_ok)
    r = D3.digest_case(d, "R1")
    assert r["verdict"] == "SETUP" and r["first_collapse"] is None and r["cold_phase"]["done_iters"] == 30
    assert {k: r["config_fatal"][k] for k in ("iter", "log_phase", "cause", "completed_before_case")} == dict(
        iter=5301, log_phase="hot", cause="setup_or_instant", completed_before_case=30)
    res = _res3_FIXTURE()
    res["R1"] = r
    m = D3.mechanism(res)
    assert "template" not in m and "о шаблоне v3 на m3g вывода нет" in m["cold"]
    assert "немедленный отказ с химией после 30 законченных итераций фазы без химии" in m["cold"]
    n = D3.wave_a_rule3(res)["next_probe"]
    assert n.index(D3.PROBE4_R1_REPEAT) == n.index(D3.PROBE4_H5_TIGHT) + 1
    d = _case3_FIXTURE(tmp_path / "FIXTURE_r1b", "R1", "", 30, t0=5300, phase="cold",
                       cold_log=_log3_FIXTURE(0, 20, fatal=20, s_iter=0.3))
    r = D3.digest_case(d, "R1")
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == "K1" and r["config_fatal"] is None
    res = _res3_FIXTURE()
    res["R1"] = r
    assert "неустойчив" in D3.mechanism(res)["template"]


def test_probe3_round6_past_r0_FIXTURE():
    """круг 6 (PAST_R0): SHORT/TERMINATED R3, R4, R5, R11 при действительном R0 (5136): N = последняя законченная итерация
    - 5136; N ≥ 50 - «пережил точку срыва контроля на N итераций», 49 - вывода нет; R0 недействителен - не ранжируется"""
    for vid, key in (("R3", "H2"), ("R4", "H1_pilot"), ("R5", "H6"), ("R11", "H5")):
        for v in ("SHORT", "TERMINATED"):
            m = D3.mechanism(_res3_FIXTURE(**{vid: v, vid + "_last": 5186}))
            assert m[key].startswith(f"{vid} {v}: пережил точку срыва контроля R0 (5136) на 50 итераций"), (vid, v)
            assert "слабее SURVIVED" in m[key] and "Δ +51 > +50" in m[key] and "вывода нет" not in m[key], (vid, v)
            m = D3.mechanism(_res3_FIXTURE(**{vid: v, vid + "_last": 5185}))
            # круг 7: «через N итераций после точки срыва» (без знака), отрицательное N - «за |N| итераций до»
            assert "вывода нет" in m[key] and "пережил" not in m[key] and "через 49 итераций после" in m[key], (vid, v)
        assert D3._past_r0(_res3_FIXTURE(**{vid: "SHORT", vid + "_last": 5186}), vid) == (50, 5136)
        assert D3._past_r0(_res3_FIXTURE(**{vid: "SURVIVED"}), vid) is None
        assert D3._past_r0(_res3_FIXTURE(**{vid: "SHORT", "R0_at": 5100}), vid) is None      # R0 недействителен
    res = _res3_FIXTURE(R11="SHORT", R11_last=5186)
    res["R11"]["last_done_iter"] = 5185                         # последняя законченная итерация - раньше last_iter
    assert D3._past_r0(res, "R11") == (49, 5136) and "вывода нет" in D3.mechanism(res)["H5"]
    m = D3.mechanism(_res3_FIXTURE(R11="SHORT", R11_last=5300))
    assert "R11_DOUBLE" in m["H5"] and "PROBE4_H5_REPEAT" in m["H5"]
    w = D3.wave_a_rule3(_res3_FIXTURE(R11="SHORT", R11_last=5300, R4="SHORT", R4_last=5150))
    assert w["past_r0"] == dict(R3=None, R4=14, R5=None, R11=164) and D3.PROBE4_H5_REPEAT in w["next_probe"]
    m = D3.mechanism(_res3_FIXTURE(R11="SHORT", R11_last=5300, R0_at=5100))
    assert m["H5"] == "R11 SHORT: не ранжируется (контроль R0 недействителен)"
    assert D3.PAST_R0["iters"] == 50 and D3.PAST_R0["iters"] == D3.DELAY["iters"]


def test_probe3_round6_ignition_persistence_FIXTURE():
    """круг 6 (ICHECK_PERSIST): флаги K3/K4 после воспламенения (5601-6000, 400 итераций) - серия ≥ 10 подряд или доля >
    10 % - ignition_check DOUBT; серия 9 и доля ровно 10 % - PASS; при DOUBT полный холодный старт не первым"""
    def cold(log):
        return D3.evaluate(log.splitlines(), "FIXTURE", {"exit_code": 0, "phase": "done"}, None, "R1", t0=5300)
    r = cold(_log3_FIXTURE(5300, 6000, bound=tuple(range(5601, 5610))))                  # серия 9
    p = r["ignition_check"]["persistence"]
    assert r["verdict"] == "IGNITION_ONLY" and r["ignition_check"]["verdict"] == "PASS" and p["longest_run"] == 9
    assert p["post_ignition_iters"] == 400 and not p["persistent"]
    # K3 на 5601-5605 и K4 на 5606-5610 - одна серия 10 (флаги обоих видов)
    r = cold(_log3_FIXTURE(5300, 6000, bound=tuple(range(5601, 5606)), p0={n: 0.7 for n in range(5606, 5611)}))
    ic = r["ignition_check"]
    assert ic["verdict"] == "DOUBT" and ic["verdict_round5"] == "PASS" and ic["persistence"]["longest_run"] == 10
    assert ic["persistence"]["longest_run_from"] == 5601 and r["cold_flags"] == {"K3": 5, "K4": 5}
    every10 = tuple(range(5605, 6001, 10))                                               # 40 из 400 - ровно 10 %
    r = cold(_log3_FIXTURE(5300, 6000, bound=every10))
    assert r["ignition_check"]["verdict"] == "PASS" and r["ignition_check"]["persistence"]["fraction"] == 0.1
    r41 = cold(_log3_FIXTURE(5300, 6000, bound=every10 + (5607,)))                       # 41 из 400
    assert r41["ignition_check"]["verdict"] == "DOUBT" and r41["ignition_check"]["persistence"]["longest_run"] == 1
    # правило 6: при PASS полный холодный старт первым, при DOUBT - сразу после пункта H5
    f = D3.wave_a_rule3(_res3_FIXTURE(R1="IGNITION_ONLY"))
    assert f["next_probe"][:2] == [D3.PROBE4_COLD_LONGER, D3.PROBE4_H5_DAMP_ONLY]
    f = D3.wave_a_rule3(_res3_FIXTURE(R1="IGNITION_ONLY", R1_ic="DOUBT"))
    n = f["next_probe"]
    assert n[0] == D3.PROBE4_H5_DAMP_ONLY and n.index(D3.PROBE4_COLD_LONGER) == n.index(D3.PROBE4_H5_TIGHT) + 1
    assert "ignition_check DOUBT" in f["reason"] and f["r1_ignition_check"] == "DOUBT"
    f = D3.wave_a_rule3(_res3_FIXTURE(R1="IGNITION_ONLY", R1_ic="DOUBT", R11="SHORT"))
    assert f["next_probe"].index(D3.PROBE4_COLD_LONGER) == f["next_probe"].index(D3.PROBE4_H5_REPEAT) + 1
    # толкование: устойчивые флаги - не «не числовой отказ шаблона v3»
    res = _res3_FIXTURE()
    res["R1"] = r41
    m = D3.mechanism(res)
    assert "ignition_check DOUBT" in m["cold"] and "ignition_check PASS" not in m["cold"]
    assert "устойчивые" in m["cold_flags"] and "не числовой отказ" not in m["cold_flags"]
    res["R1"] = r
    m = D3.mechanism(res)
    assert "ignition_check PASS" in m["cold"] and m["cold_flags"].endswith("не числовой отказ шаблона v3")


def _trace_FIXTURE(fc, dep=None):
    """FIXTURE трасса fieldMinMax fc-10 ... fc (круг 7, ONSET): мода оси как у Q0 пробы 2 - max(T) поочерёдно z 0,2910 и
    0,2879 м (Δ 0,01 K), min(p) - z 0,4762 и 0,4713 м (Δ 20 Па), r 0,207 мм; dep {итерация: {ключ: (r, z, значение)}} -
    ключ уходит с этой итерации и стоит там до конца трассы"""
    tr, cur = [], {}
    for n in range(fc - 10, fc + 1):
        odd = (n - fc) % 2
        e = {"iter": n, "max(T)": dict(value=2044.6 + 0.01 * (n - fc),
                                       location=[2.073946897e-4, 0.0, 0.2910356205 if odd else 0.2879389799]),
             "min(p)": dict(value=99685.0 if odd else 99665.0,
                            location=[2.073946897e-4, 0.0, 0.4761592804 if odd else 0.4712819004]),
             "max(mag(U))": dict(value=55.0, location=[2.07e-4, 0.0, 0.0])}
        cur.update((dep or {}).get(n, {}))
        for k, (x, z, v) in cur.items():
            e[k] = dict(value=v, location=[x, 0.0, z])
        tr.append(e)
    return tr


def _p2_trace(q):
    """трасса пробы 2 (probe2_results.json 6ec0, diag_trace_before) в виде diag_trace_before_collapse"""
    v = json.loads((HERE / "calib_aws" / "20261207T032543Z-6ec0" / "probe2_results.json").read_text(encoding="utf-8"))
    return [dict(iter=t["iter"], **{k: dict(value=t.get(k + "_value"), location=t[k]) for k in ("max(T)", "min(p)")
                                    if t.get(k)}) for t in v["variants"][q]["diag_trace_before"]]


def test_probe3_round6_onset_FIXTURE():
    """круг 6 (ONSET), поправка круга 7: место начала срыва - по трассе (база -10...-7, окно -6...0 от первого признака),
    по ключу, который ушёл (сменил ячейку базы или скакнул), а не по снимку: max(T) горящего факела всегда в паре моды и
    без ухода в место не идёт. COLLAPSE R3/R4/R5 у входа при моде оси - ослаблена, не «не опровергнута»"""
    fc = 5136
    inlet = {fc - 3: {"min(p)": (0.0036, 0.002, 98000.0)}}           # min(p) ушёл ко входу, max(T) на месте (смешанный)
    for vid, key in (("R3", "H2"), ("R4", "H1_pilot"), ("R5", "H6")):
        res = _res3_FIXTURE(R0_am=True, **{vid + "_am": True})
        res[vid]["diag_trace_before_collapse"] = _trace_FIXTURE(fc, inlet)
        o = D3.onset_site(res, vid)
        assert o["site"] == "inlet" and o["iter"] == fc - 3 and list(o["departed"]) == ["min(p)"], vid
        assert o["departed"]["min(p)"]["where"] == "inlet" and o["departed"]["min(p)"]["moved"]
        s = D3.mechanism(res)[key]
        assert "ослаблена" in s and "вдали от ячеек моды" in s and "не опровергнута" not in s, vid
        # max(T) ушёл на ряд ниже (z 0,2849, как Q0 на 5133) - в ячейках моды; min(p) на месте
        res[vid]["diag_trace_before_collapse"] = _trace_FIXTURE(fc, {fc - 3: {"max(T)": (2.07e-4, 0.2849, 2041.9)}})
        o = D3.onset_site(res, vid)
        assert o["site"] == "mode_cells" and o["departed"]["max(T)"]["pair_src"] == "Q0 пробы 2", vid
        s = D3.mechanism(res)[key]
        assert "не опровергнута" in s and "ослаблена" not in s and "в ячейках моды" in s, vid
        # min(p) на 9,9 мм выше середины своей пары (серия варианта, z 0,4737) - в ячейках; 10,1 мм - other
        res[vid]["diag_trace_before_collapse"] = _trace_FIXTURE(fc, {fc - 3: {"min(p)": (2.07e-4, 0.4737 + 0.0099, 99000.0)}})
        o = D3.onset_site(res, vid)
        assert o["site"] == "mode_cells" and o["departed"]["min(p)"]["pair_src"] == vid
        res[vid]["diag_trace_before_collapse"] = _trace_FIXTURE(fc, {fc - 3: {"min(p)": (2.07e-4, 0.4737 + 0.0101, 99000.0)}})
        assert D3.onset_site(res, vid)["site"] == "other" and "не опровергнута" in D3.mechanism(res)[key]
        res[vid]["diag_trace_before_collapse"] = _trace_FIXTURE(fc, {fc - 3: {"min(p)": (7e-4, 0.4737, 99000.0)}})
        assert D3.onset_site(res, vid)["site"] == "other"                                   # вне осевого ряда
        # оба ключа на одной итерации: max(T) на ряд ниже, min(p) у входа - mixed, без «в ячейках моды» и «ослаблена»
        res[vid]["diag_trace_before_collapse"] = _trace_FIXTURE(fc, {fc - 3: {"max(T)": (2.07e-4, 0.2849, 2041.9),
                                                                              "min(p)": (2.07e-4, 0.0700, 98997.7)}})
        o = D3.onset_site(res, vid)
        s = D3.mechanism(res)[key]
        assert o["site"] == "mixed" and "не различено" in s and "в ячейках моды (" not in s and "ослаблена" not in s, vid
        # мода не определена (нет fieldMinMax варианта) и срыв у входа - тоже ослаблена
        res = _res3_FIXTURE()
        res[vid]["diag_trace_before_collapse"] = _trace_FIXTURE(fc, inlet)
        assert "ослаблена" in D3.mechanism(res)[key] and D3.onset_site(res, vid)["site"] == "inlet"
        # сдвиг > +50 - по-прежнему частичный эффект, не «ослаблена»
        res = _res3_FIXTURE(R0_am=True, **{vid + "_am": True, vid + "_at": 5200})
        res[vid]["diag_trace_before_collapse"] = _trace_FIXTURE(5200, {5197: {"min(p)": (0.0036, 0.002, 98000.0)}})
        s = D3.mechanism(res)[key]
        assert "частичный эффект" in s and "ослаблена" not in s and "ближнем поле входа" in s, vid
    res = _res3_FIXTURE(R0_am=True, R11_am=True)
    res["R0"]["diag_trace_before_collapse"] = _trace_FIXTURE(fc, inlet)
    res["R11"]["diag_trace_before_collapse"] = _trace_FIXTURE(fc, inlet)
    m = D3.mechanism(res)
    assert "у контроля R0 срыв начался у входа" in m["onset"] and "начало срыва - в ближнем поле входа" in m["H5"]
    assert "diag_trace_before_collapse" in m["onset"]
    assert D3.onset_site(res, "R3") is not None and D3.onset_site(res, "R3")["site"] == "unknown"
    assert D3.onset_site(_res3_FIXTURE(R3="SHORT"), "R3") is None
    assert D3.ONSET["mode_dz_m"] == D3.AXIS_MODE["upstream_dz_m"] and D3.ONSET["axis_r_max_m"] == D3.AXIS_MODE["axis_r_max_m"]


def test_probe3_round7_onset_trace_FIXTURE():
    """круг 7 (ONSET по трассе): снимок первого признака (как круг 6) срыв в ячейках моды называл по умолчанию; теперь -
    по ушедшему ключу. Трассы пробы 2 (6ec0): Q0 и Q3 - mode_cells на 5133 (за 3 и 2 итерации до первого нарушения),
    хотя на 5135-5136 ключи уже у входа; снимок Q0 5135 (max(T) на ряд ниже, min(p) z 0,070) - mixed, а с max(T) на
    месте - inlet (порядок проверок закреплён); in_place, early, unknown; скачок значения на месте - тоже уход"""
    res = _res3_FIXTURE(R0_am=True)
    for q, fc, it, keys in (("Q0", 5136, 5133, {"max(T)", "min(p)"}), ("Q3", 5135, 5133, {"max(T)", "min(p)"})):
        res["R3"] = dict(res["R3"], first_collapse=dict(mark="K3", iter=fc), diag_trace_before_collapse=_p2_trace(q),
                         axis_mode=None)
        o = D3.onset_site(res, "R3")
        assert o["site"] == "mode_cells" and o["iter"] == it and set(o["departed"]) == keys, q
        if q == "Q0":       # max(T) сменил ячейку (z 0,2849 - на ряд ниже, у пары), min(p) - к z 0,383 (other)
            assert o["departed"]["max(T)"]["moved"] and o["departed"]["max(T)"]["where"] == "mode"
            assert o["departed"]["min(p)"]["where"] == "other" and o["departed"]["min(p)"]["dz_mm"] == pytest.approx(-90.7, abs=0.1)
        else:               # Q3: ячейки те же, скачки -2,3 K и +237 Па против баз 0,09 K и 9 Па
            assert all(x["jump"] and not x["moved"] and x["where"] == "mode" for x in o["departed"].values())
    # снимок Q0 на 5135: max(T) r 0,21 мм z 0,2849 (dz -4,6 мм), min(p) на оси z 0,0700 - оба ушли на одной итерации
    q0_5135 = {5133: {"max(T)": (2.073946897e-4, 0.2848721263, 2038.124401), "min(p)": (2.073946897e-4, 0.0700419208, 98997.72481)}}
    res["R5"] = dict(res["R5"], diag_trace_before_collapse=_trace_FIXTURE(5136, q0_5135))
    assert D3.onset_site(res, "R5")["site"] == "mixed"
    # тот же min(p) у входа, max(T) на своём месте пары без скачка - inlet, не mode_cells (порядок проверок)
    res["R5"]["diag_trace_before_collapse"] = _trace_FIXTURE(5136, {5133: {"min(p)": (2.073946897e-4, 0.0700419208, 98997.7)}})
    o = D3.onset_site(res, "R5")
    assert o["site"] == "inlet" and list(o["departed"]) == ["min(p)"]
    assert "ослаблена" in D3.mechanism(res)["H6"]
    # in_place: ни один ключ не ушёл до первого признака включительно
    res["R5"]["diag_trace_before_collapse"] = _trace_FIXTURE(5136)
    o = D3.onset_site(res, "R5")
    assert o["site"] == "in_place" and o["iter"] is None and "не видно" in D3.SITE_TEXT["in_place"]
    # early: ушёл уже на первой итерации окна (-6) - не определено; site_departed хранит место
    res["R5"]["diag_trace_before_collapse"] = _trace_FIXTURE(5136, {5130: {"min(p)": (0.0036, 0.002, 98000.0)}})
    o = D3.onset_site(res, "R5")
    assert o["site"] == "early" and o["site_departed"] == "inlet" and "ослаблена" not in D3.mechanism(res)["H6"]
    # скачок на месте: max(T) в своей ячейке, Δ -2,3 K против порога max(0,5, 10 × 0,01) - уход (в ячейках моды);
    # Δ 0,4 K - ниже порога 0,5 K - не уход
    tr = _trace_FIXTURE(5136)
    tr[8]["max(T)"]["value"] -= 2.3
    res["R5"]["diag_trace_before_collapse"] = tr
    o = D3.onset_site(res, "R5")
    assert o["site"] == "mode_cells" and o["departed"]["max(T)"]["jump"] and o["departed"]["max(T)"]["jump_thr"] == 0.5
    tr = _trace_FIXTURE(5136)
    tr[8]["max(T)"]["value"] -= 0.4
    res["R5"]["diag_trace_before_collapse"] = tr
    assert D3.onset_site(res, "R5")["site"] == "in_place"
    # unknown: нет трассы, или в базе меньше двух итераций со строками fieldMinMax
    res["R5"]["diag_trace_before_collapse"] = _trace_FIXTURE(5136)[3:]
    assert D3.onset_site(res, "R5")["site"] == "unknown"
    res["R5"]["diag_trace_before_collapse"] = None
    assert D3.onset_site(res, "R5")["site"] == "unknown" and "нет трассы" in D3.onset_site(res, "R5")["text"]
    assert D3.ONSET["base"] == (10, 7) and D3.ONSET["scan"] == (6, 0) and D3.ONSET["trace_before"] == 10
    # diag_trace берёт fieldMinMax итераций at-10 ... at, пропуская итерации без строк
    its = {n: dict(diag={"max(T)": dict(value=1.0, location=[0, 0, 0.1])}) for n in range(5120, 5137) if n != 5130}
    tr = D3.diag_trace(its, 5136)
    assert [e["iter"] for e in tr] == [n for n in range(5126, 5137) if n != 5130] and tr[0]["min(p)"] is None


def test_probe3_round6_dt_growth_gap_FIXTURE():
    """круг 6: отношения шага - только по подряд идущим итерациям (b = a + 1): журнал с пропуском итерации 5050 и скачком
    ×3 через пропуск - скачок не в счёт (5003-5099 без 5050: 96 итераций, 95 соседних, 94 пары подряд); Overall ячеек
    моды не видит - damping_engaged неинформативен (note)"""
    L = []
    for n in range(5001, 5100):
        if n == 5050:
            continue
        L += ["Time scales min/max:", "    Flow        = 7.2e-07, 0.0003",
              f"    Overall     = {7e-7 * (3.0 if n > 5050 else 1.0):g}, 0.0003", f"Time = {n}"]
    ts = D3.timescales(L)
    assert 5050 not in ts and len(ts) == 98
    g = D3.dt_growth(ts, 5000, 0.5)
    assert g["pairs"] == 94 and g["overall_min_ratio_max"] == 1.0 and g["damping_engaged"] == "unlikely"
    assert g["mode_cells_visible"] is False and g["note"] == D3.DAMP_NOTE["short"] and "неинформативен" in g["note"]
    ts[5050] = dict(flow=(7.2e-7, 3e-4), overall=(7e-7, 3e-4))                      # без пропуска - скачок ×3 в счёт
    g = D3.dt_growth(ts, 5000, 0.5)
    assert g["pairs"] == 96 and g["overall_min_ratio_max"] == pytest.approx(3.0) and g["damping_engaged"] == "possible"
    for e in ("possible", "unlikely"):                          # вывода о ключах из damping_engaged в толковании нет
        assert "работал, вероятно" not in D3._damp_text(dict(R11=dict(dt_growth=dict(damping_engaged=e)))), e


def test_probe3_round6_partial_FIXTURE(tmp_path):
    """круг 6 (PARTIAL): разбор только машины B (нет R0) - «контроль R0 на другой машине - сводный разбор по обеим», не
    «недействителен» и не «нет Q0»; правило волны A не применяется. Круг 7: разбор машины - по _part.json в корне
    каталога разбора (так задание зовёт разбор на машине: $GTU_OUT/_part.json пишется перед ним)"""
    run = tmp_path / "FIXTURE_run"
    _case3_FIXTURE(run, "R5", _log_FIXTURE(5137, bound=(5136,), fatal=5137), 30)
    _case3_FIXTURE(run, "R8", _log_FIXTURE(5300), 0)
    (run / "_part.json").write_text('{"machine": "B", "note": "FIXTURE"}', encoding="utf-8")
    out = tmp_path / "FIXTURE_probe3_results_B.json"
    assert D3.main(["--run-dir", str(run), "--out", str(out)]) == 0
    res = json.loads(out.read_text(encoding="utf-8"))
    w, m = res["wave_a_rule3"], res["mechanism"]
    assert res["partial"] == ["A"] and res["machines"] == dict(
        present=["B"], missing=["A"], part_json=["B"], cases=dict(R5="B", R8="B"), scope="machine", lost=[],
        part=dict(B=dict(ids=None, codes=None, setup_code=None, path="_part.json")))
    assert w["rule"] is None and w["r0_control_failure"] == D3.PARTIAL["r0"] and "сводному разбору" in w["reason"]
    assert m["control"].startswith("контроль R0 на другой машине - сводный разбор по обеим") and "partial" in m
    assert m["H6"] == "R5 COLLAPSE: не ранжируется здесь (контроль R0 на другой машине - сводный разбор по обеим)"
    assert m["H3"].startswith("R8 SHORT: не ранжируется здесь") and res["mode_state"] == dict(R5="other_machine")
    txt = json.dumps(dict(w=w, m=m), ensure_ascii=False)
    assert "недействителен" not in txt.replace("не «контроль недействителен»", "") and "нет Q0" not in txt
    assert D3.r0_control(None)["failure"] == "нет R0" and D3._missing_machines({}) == []
    assert "--run-dir" in D3.PARTIAL["command"] and "probe3_results.json" in D3.PARTIAL["command"]


def test_probe3_round7_partial_lost_FIXTURE(tmp_path):
    """круг 7 (PARTIAL lost): сводный разбор (в корне _part.json нет), машина B не дала кейсов (_part.json B с кодами 27
    в её подкаталоге) - не «сводный разбор» отсылкой на себя, а «машина B не дала кейсов»: правило по половине
    предварительно, первым - повтор половины; машина A потеряна - «нет R0: машина A не дала кейсов», контроль
    недействителен; A есть, а кейса R0 нет - «нет R0», не other_machine"""
    run = tmp_path / "FIXTURE_run"
    _case3_FIXTURE(run, "R0", _log_FIXTURE(5137, bound=(5136,), fatal=5137, tmax={5136: 3000.0}), 30)
    _case3_FIXTURE(run, "R4", _log_FIXTURE(5400), 0)                                    # R4 дожил - правило 2
    (run / "calib-sandiaD-v3-probe3-b").mkdir(parents=True)
    (run / "calib-sandiaD-v3-probe3-b" / "_part.json").write_text(
        '{"probe": "v3-probe3", "machine": "B", "ids": ["R1","R5","R8","R9","R10"], "codes": [27,27,27,27,27], '
        '"setup_code": null, "note": "FIXTURE"}', encoding="utf-8")
    out = tmp_path / "FIXTURE_probe3_results.json"
    assert D3.main(["--run-dir", str(run), "--out", str(out)]) == 0
    res = json.loads(out.read_text(encoding="utf-8"))
    w, m, mc = res["wave_a_rule3"], res["mechanism"], res["machines"]
    assert mc["scope"] == "combined" and mc["lost"] == ["B"] and mc["part"]["B"]["codes"] == [27] * 5
    assert mc["part"]["B"]["path"] == "calib-sandiaD-v3-probe3-b/_part.json"
    assert w["rule"] == 2 and w["provisional"] is True and w["build_wave_a"] is False and w["lost"] == ["B"]
    assert w["next_probe"][0].startswith("повтор половины пробы 3 машины B (R1, R5, R8, R9, R10)")
    assert "коды [27, 27, 27, 27, 27]" in w["next_probe"][0] and w["reason"].startswith("машина B не дала кейсов")
    assert m["partial"].startswith("машина B не дала кейсов (R1, R5, R8, R9, R10; _part.json машины B: ids")
    assert D3.PARTIAL["command"] not in m["partial"] and "PROBE4_REPEAT_HALF" in m["partial"]
    assert "control" not in m and w["r0_control_valid"] is True       # R0 на машине A - контроль действителен
    assert m["H1_pilot"].startswith("однородный пилот снимает срыв")   # R4 и R0 - одна машина, сравнение в силе
    # машина A потеряна (сводный разбор): контроль недействителен, «нет R0: машина A не дала кейсов»
    run2 = tmp_path / "FIXTURE_run2"
    _case3_FIXTURE(run2, "R5", _log_FIXTURE(5137, bound=(5136,), fatal=5137), 30)
    _case3_FIXTURE(run2, "R8", _log_FIXTURE(5300), 0)
    out2 = tmp_path / "FIXTURE_probe3_results2.json"
    assert D3.main(["--run-dir", str(run2), "--out", str(out2)]) == 0
    res2 = json.loads(out2.read_text(encoding="utf-8"))
    w2, m2 = res2["wave_a_rule3"], res2["mechanism"]
    assert res2["machines"]["lost"] == ["A"] and res2["machines"]["part"] == {} and w2["provisional"] is True
    assert w2["r0_control_failure"] == "нет R0: машина A не дала кейсов (сводный разбор)" and w2["r0_control_valid"] is False
    assert res2["mode_state"]["R5"] == "invalid" and "_part.json машины A нет" in w2["next_probe"][0]
    assert "на другой машине" not in m2["control"] and m2["partial"].startswith("машина A не дала кейсов")
    # A есть (R11, R3), кейса R0 нет: «нет R0», не other_machine и не «машина A не дала кейсов»
    run3 = tmp_path / "FIXTURE_run3"
    _case3_FIXTURE(run3, "R11", _log_FIXTURE(5200), 0)
    _case3_FIXTURE(run3, "R8", _log_FIXTURE(5300), 0)
    res3 = D3.Results({k: D3.digest_case(c, k) for k, c in (
        ("R11", next((run3 / "calib-sandiaD-v3-probe3-a").iterdir())),
        ("R8", next((run3 / "calib-sandiaD-v3-probe3-b").iterdir())))})
    res3.meta = dict(scope="combined", part={})
    assert D3._ctl(res3)["failure"] == "нет R0" and D3._mode_state(res3, "R11")[0] == "invalid"
    assert D3._lost(res3) == [] and "partial" not in D3.mechanism(res3)
    res3.meta = dict(scope="machine", part={})
    assert D3._ctl(res3)["failure"] == "нет R0"                 # A есть - не «на другой машине» и в разборе машины
    # обычный dict (прямой вызов, без meta) - сводный: машина без кейсов - потеряна, правило предварительно
    plain = {k: v for k, v in _res3_FIXTURE().items() if D3.CASE[k]["machine"] == "A"}
    assert D3._scope(plain) == "combined" and D3._lost(plain) == ["B"]
    w = D3.wave_a_rule3(plain)
    assert w["rule"] == 6 and w["provisional"] is True and w["next_probe"][0].startswith("повтор половины пробы 3 машины B")


def test_probe3_round7_probe_locations_pinned():
    """круг 7 (крупное замечание): разбор - зависимость постановки R1 (calib_sandiaD.sh зовёт --probe-locations без
    «|| true», сбой - код 27), а не разбор «с || true»: вывод --probe-locations закреплён sha256 на 5091d5e (923 байта),
    CLI даёт тот же; повтор спота клонирует голову ветки - изменение точек сменило бы flameProbes R1 посреди пробы"""
    import hashlib
    pinned = "c0b8f9061de7badc800f2e49ab50bf9e0a881652916c85d2c420d32f405a4afc"
    txt = (D3.probe_locations_foam() + "\n").encode("utf-8")
    assert len(txt) == 923 and hashlib.sha256(txt).hexdigest() == pinned == D3.ROUND7["probe_locations_sha256"]
    out = subprocess.run([sys.executable, str(HERE / "sandiaD_probe3_digest.py"), "--probe-locations"], check=True,
                         capture_output=True, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"), timeout=60).stdout
    assert hashlib.sha256(out).hexdigest() == pinned
    sh = (HERE / "cfd" / "calib_sandiaD.sh").read_text(encoding="utf-8")
    assert re.search(r'sandiaD_probe3_digest\.py" --probe-locations\) \|\| fail 27', sh)
    assert "sandiaD_probe_digest.py" in D3.ROUND7["setup_dependency"] and "923" in D3.ROUND7["setup_dependency"]


def test_probe3_round7_config_fatal_per_case_FIXTURE(tmp_path):
    """круг 7 (CONFIG_FATAL по кейсу и причине): у R1 итерации считаются по кейсу - FOAM FATAL IO ERROR в журнале с химией
    после законченной фазы без химии - SETUP (постановка), повтор R1 (PROBE4_R1_REPEAT), не «неустойчив»; printStack
    (сигнал) на первой итерации - SETUP с причиной «постановка или мгновенный срыв - не различено»; после законченной
    итерации - K1, COLLAPSE; первая строка сообщения хранится (пути укорочены); R7: FATAL о поправке - FAIL"""
    cold_ok = _log3_FIXTURE(0, 30, s_iter=0.3, T0=1880.0, dT=0.0)
    d = _case3_FIXTURE(tmp_path / "FIXTURE_r1io", "R1", IO_FATAL_FIXTURE, 30, t0=5300, cold_log=cold_ok)
    r = D3.digest_case(d, "R1")
    cf = r["config_fatal"]
    assert r["verdict"] == "SETUP" and cf["log_phase"] == "hot" and cf["cause"] == "setup" and cf["iter"] is None
    assert cf["completed_before_case"] == 30 and r["collapse_marks"] == {} and r["ignition_check"]["verdict"] == "SETUP"
    res = _res3_FIXTURE()
    res["R1"] = r
    m, w = D3.mechanism(res), D3.wave_a_rule3(res)
    assert "template" not in m and m["cold"].startswith("R1 SETUP (FATAL до первой законченной итерации: FOAM FATAL IO")
    assert "PROBE4_R1_REPEAT" in m["cold"] and "неустойчив" not in json.dumps(m, ensure_ascii=False)
    assert w["rule"] == 6 and D3.PROBE4_R1_REPEAT in w["next_probe"] and "PROBE4_R1_REPEAT" in w["reason"]
    # printStack (сигнал без FATAL) на первой итерации R4
    ps = ("Starting time loop\n\nTime scales min/max:\n    Flow        = 7.2e-07, 0.0003\nTime = 5001\n\n"
          "[3] #0  Foam::error::printStack(Foam::Ostream&) at /opt/openfoam2512/src/OpenFOAM/lnInclude/error.C:123\n"
          "[3] #1  Foam::sigFpe::sigHandler(int) at ??:?\n")
    st30 = {"exit_code": 30, "phase": "hot"}
    r = D3.evaluate(ps.splitlines(), "FIXTURE", st30, None, "R4", t0=5000)
    cf = r["config_fatal"]
    assert r["verdict"] == "SETUP" and cf["kind"] == "printStack" and cf["cause"] == "setup_or_instant" and cf["iter"] == 5001
    assert cf["message"] == "#0 Foam::error::printStack(Foam::Ostream&) at …/OpenFOAM/lnInclude/error.C:123"
    assert "постановка или мгновенный срыв - не различено" in r["summary"] and r["collapse_marks"] == {}
    res = _res3_FIXTURE(R0_am=True)
    res["R4"] = dict(r, axis_mode=None)
    m = D3.mechanism(res)               # R4 SETUP - чтения H1 нет (не ранжируется), строка config_fatal - с причиной
    assert "H1_pilot" not in m and "не срыв в смысле K-признаков" in m["config_fatal"]
    assert "R4 - printStack, журнал hot, итерация 5001 (постановка или мгновенный срыв - не различено" in m["config_fatal"]
    # тот же сигнал после одной законченной итерации - K1, COLLAPSE
    one = _log_FIXTURE(5001).replace("Starting time loop", "Starting time loop") + ps.split("\n\n", 1)[1].replace(
        "Time = 5001", "Time = 5002")
    r = D3.evaluate(one.splitlines(), "FIXTURE", st30, None, "R4", t0=5000)
    assert r["verdict"] == "COLLAPSE" and r["config_fatal"] is None and r["first_collapse"]["mark"] == "K1"
    # R7: FOAM FATAL IO ERROR, называющий поправку, - FAIL (Q5), не SETUP_FAIL
    pf = IO_FATAL_FIXTURE.replace("Entry 'rDeltaTDampingCoeff' not found in dictionary FIXTURE/system/fvSolution/PIMPLE",
                                  "Unknown fvOption type codedFvSource popeCorrection (FIXTURE)")
    r = D3.evaluate(pf.splitlines(), "FIXTURE", st30, dict(run=dict(solver_user="nobody")), "R7", t0=5000)
    assert r["verdict"] == "SETUP" and r["config_fatal"]["names_pope"] is True and r["pope"]["verdict"] == "FAIL"
    assert "называет поправку" in " ".join(r["pope"]["reasons"]) and "ждут повтора R7 после исправления постановки" \
        not in r["pope"]["wave_a"]
    # R0 SETUP - так и называется в контроле, а не «FAIL на None»
    r0 = D3.evaluate(IO_FATAL_FIXTURE.splitlines(), "FIXTURE", st30, None, "R0", t0=5000)
    c = D3.r0_control(r0)
    assert c["valid"] is False and c["failure"].startswith("R0 SETUP (FATAL до первой законченной итерации: FOAM FATAL IO")
    assert "None" not in c["failure"]
    res = _res3_FIXTURE()
    res["R0"] = r0
    assert D3.mechanism(res)["control"].startswith("контроль R0 недействителен (R0 SETUP")
    assert D3.r0_control(_res3_FIXTURE()["R0"])["valid"] is True                       # действительный - не трогать


def test_probe3_round7_readings_FIXTURE(tmp_path):
    """круг 7: PAST_R0 - TERMINATED после полного счёта (код 31 reconstructPar) с ≥ 300 итераций - «уровня SURVIVED», не
    «не дошёл»; отрицательное N - «за N итераций до»; R1 SURVIVED при DOUBT - правило 1, первым разбор флагов, H1/H2 «под
    сомнением»; cold_flags называет настоящий вердикт (SHORT); PROBE4_H5_TIGHT без вывода из dt_growth; R1 без итога -
    PROBE4_R1_REPEAT после пункта H5; R11 COLLAPSE с неподтверждённым заявленным (False или None) - повтор, а не тесное"""
    run = tmp_path / "FIXTURE_run"
    _case3_FIXTURE(run, "R0", _log_FIXTURE(5137, bound=(5136,), fatal=5137, tmax={5136: 3000.0}), 30)
    _case3_FIXTURE(run, "R4", _log_FIXTURE(5600), 31, phase="reconstruct")
    _case3_FIXTURE(run, "R8", _log_FIXTURE(5300), 0)
    out = tmp_path / "FIXTURE_probe3_results.json"
    assert D3.main(["--run-dir", str(run), "--out", str(out)]) == 0
    res = json.loads(out.read_text(encoding="utf-8"))
    r4, h = res["variants"]["R4"], res["mechanism"]["H1_pilot"]
    assert r4["verdict"] == "TERMINATED" and r4["survive_iters"] == 590 and r4["first_collapse"]["mark"] == "K2"
    assert h.startswith("R4 TERMINATED: насчитал 590 ≥ 300 итераций после переходного участка без признака срыва")
    assert "на 464 итераций" in h and "кончился K2 (фаза reconstruct, код 31" in h and "уровня SURVIVED" in h
    assert "не дошёл" not in h and "правило волны A к нему не применяется" in h and res["wave_a_rule3"]["rule"] == 6
    # survive_iters < 300 - «слабее SURVIVED (после участка N < 300 итераций)»; отрицательное N
    m = D3.mechanism(dict(_res3_FIXTURE(R4="TERMINATED", R4_last=5250), R4=dict(_res3_FIXTURE(
        R4="TERMINATED", R4_last=5250)["R4"], survive_iters=240)))
    assert "слабее SURVIVED (после участка 240 < 300 итераций)" in m["H1_pilot"] and "уровня SURVIVED" not in m["H1_pilot"]
    m = D3.mechanism(_res3_FIXTURE(R3="TERMINATED", R3_last=5100))
    assert m["H2"].startswith("R3 TERMINATED: кончился за 36 итераций до точки срыва контроля R0 (5136)")
    assert "-36" not in m["H2"] and "вывода нет" in m["H2"]
    # R1 SURVIVED при DOUBT: правило 1, первым - разбор флагов, H1/H2 под сомнением; cold_flags - DOUBT
    res = _res3_FIXTURE(R1="SURVIVED", R1_ic="DOUBT")
    res["R1"].update(cold_flags={"K3": 200}, ignition_check=dict(verdict="DOUBT", persistence=dict(
        persistent=True, longest_run=200, longest_run_from=5601, fraction=0.2, post_ignition_iters=1000)))
    w, m = D3.wave_a_rule3(res), D3.mechanism(res)
    assert w["rule"] == 1 and w["flag_review_first"] is True and w["next_probe"][0] == D3.PROBE4_R1_FLAGS
    assert "под сомнением" in m["H1/H2"] and m["cold_flags"].endswith("(ignition_check DOUBT)")
    w = D3.wave_a_rule3(_res3_FIXTURE(R1="SURVIVED"))
    assert w["flag_review_first"] is False and D3.PROBE4_R1_FLAGS not in w["next_probe"]
    assert "под сомнением" not in D3.mechanism(_res3_FIXTURE(R1="SURVIVED"))["H1/H2"]
    # cold_flags при ignition_check SHORT - так и называется
    res = _res3_FIXTURE(R1="IGNITION_ONLY", R1_ic="SHORT")
    res["R1"].update(cold_flags={"K3": 50}, ignition_check=dict(verdict="SHORT", persistence=dict(
        persistent=True, longest_run=50, longest_run_from=5601, fraction=0.25, post_ignition_iters=200)))
    cf = D3.mechanism(res)["cold_flags"]
    assert "проверка воспламенения SHORT - меньше 600 итераций с химией" in cf and "DOUBT" not in cf
    # PROBE4_H5_TIGHT: имя прежнее, вывода «не срабатывает» из dt_growth нет
    assert "не срабатывает (dt_growth" not in D3.PROBE4_H5_TIGHT and "не наблюдаемо" in D3.PROBE4_H5_TIGHT
    assert "по оценке" in D3.PROBE4_H5_TIGHT
    # R1 без итога - повтор проверки воспламенения сразу после пункта H5 (R11 SHORT - REPEAT, R11 COLLAPSE - TIGHT)
    for v1 in ("SETUP", "NO_HOT", "SHORT", "TERMINATED"):
        for v11, h5 in (("SHORT", D3.PROBE4_H5_REPEAT), ("COLLAPSE", D3.PROBE4_H5_TIGHT)):
            res = _res3_FIXTURE(R1=v1, R11=v11, R11_am=True, R0_am=True)
            n = D3.wave_a_rule3(res)["next_probe"]
            assert n.index(D3.PROBE4_R1_REPEAT) == n.index(h5) + 1, (v1, v11)
        assert "PROBE4_R1_REPEAT" in D3.mechanism(_res3_FIXTURE(R1=v1))["cold"], v1
    for v1 in ("IGNITION_ONLY", "COLLAPSE"):
        assert D3.PROBE4_R1_REPEAT not in D3.wave_a_rule3(_res3_FIXTURE(R1=v1))["next_probe"], v1
    # R11 COLLAPSE с модой, заявленное не подтверждено (False - ключи не те; None - нет _variant.json): повтор, не тесное,
    # и толкование H5 то же (раньше mechanism - только при False)
    for decl in (False, None):
        res = _res3_FIXTURE(R11_decl=decl, R11_am=True, R0_am=True)
        w, m = D3.wave_a_rule3(res), D3.mechanism(res)
        assert D3.PROBE4_H5_REPEAT in w["next_probe"] and D3.PROBE4_H5_TIGHT not in w["next_probe"], decl
        assert m["H5"].startswith("R11: заявленное не подтверждено") and "повтор в пробе 4" in m["H5"], decl
        assert "R11 сорвался" not in w["reason"], decl
    w = D3.wave_a_rule3(_res3_FIXTURE(R11_am=True, R0_am=True))
    assert D3.PROBE4_H5_TIGHT in w["next_probe"] and "R11 сорвался" in w["reason"]


def test_probe3_round7_preregistration_FIXTURE():
    """круг 7: ROUND7 - 12 замен (где, было, стало, почему), acceptance_round7() - поверх acceptance() и круга 6; прежние
    acceptance() и CASES не тронуты (копия в jobs_calib_v3_probe3.json); оценки помечены"""
    a7 = D3.acceptance_round7()
    assert len(D3.ROUND7["supersedes"]) == 12 and all(set(x) == {"where", "was", "now", "why"} for x in D3.ROUND7["supersedes"])
    assert len(a7) == 4 + 12 and a7[0] == D3.ROUND7["preregistration"] and D3.POPE_SETUP["text"] in a7
    assert D3.ROUND7["setup_dependency"] in a7 and all(x["why"] for x in D3.ROUND7["supersedes"])
    names = " ".join(x["where"] for x in D3.ROUND7["supersedes"])
    for k in ("ONSET", "CONFIG_FATAL", "PAST_R0", "PROBE4_H5_TIGHT", "PARTIAL", "README"):
        assert k in names, k
    jobs = json.loads((HERE / "jobs_calib_v3_probe3.json").read_text(encoding="utf-8"))
    assert "круг 7" not in json.dumps(jobs, ensure_ascii=False)


def test_probe3_round6_boundaries_FIXTURE():
    """мутанты, пережившие круг 5: K7 ровно 1000 м/с - срыв (≥), 999,9 - нет; _mode_state: вариант дошёл до серии R0 + 10
    (5103) - absent, на 5102 - short"""
    def umax(log, at, u):
        out, cur = [], None
        for ln in log.splitlines():
            m = re.match(r"^Time = (\d+)$", ln)
            cur = int(m.group(1)) if m else cur
            out.append(ln.replace("max(mag(U)) = 55 ", f"max(mag(U)) = {u:g} ") if cur == at else ln)
        return out
    ok = {"exit_code": 0, "phase": "done"}
    r = D3.evaluate(umax(_log_FIXTURE(5400), 5100, 1000.0), "FIXTURE", ok, None, "R3", t0=5000)
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == "K7" and r["first_collapse"]["iter"] == 5100
    r = D3.evaluate(umax(_log_FIXTURE(5400), 5100, 999.9), "FIXTURE", ok, None, "R3", t0=5000)
    assert r["verdict"] == "SURVIVED" and r["collapse_marks"] == {}
    r = D3.evaluate(umax(_log3_FIXTURE(5300, 6000), 5400, 1000.0), "FIXTURE", ok, None, "R1", t0=5300)
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == "K7"            # холодный старт - тоже срыв
    for last, st in ((5103, "absent"), (5102, "short"), (5104, "absent")):
        res = _res3_FIXTURE(R0_am=True, R11_am=False, R11_last=last)
        assert D3._mode_state(res, "R11")[0] == st, last
    assert "кончился на 5102, раньше 5103" in D3.mechanism(_res3_FIXTURE(R0_am=True, R11_am=False, R11_last=5102))["H5"]


def test_probe3_round6_preregistration_FIXTURE():
    """круг 6: acceptance() (копия в jobs_calib_v3_probe3.json) не меняется; уточнения - acceptance_round6(), ROUND6 с
    заменами; прежние имена исходов сохранены; оценки помечены"""
    a6 = D3.acceptance_round6()
    for x in (D3.CONFIG_FATAL, D3.PAST_R0, D3.ICHECK_PERSIST, D3.ONSET, D3.R3_BOTH, D3.DAMP_NOTE, D3.R11_DOUBLE):
        assert x["text"] in a6
    assert len(D3.ROUND6["supersedes"]) == 9 and all(set(x) == {"where", "was", "now", "why"} for x in D3.ROUND6["supersedes"])
    assert not set(a6) & set(D3.acceptance()) and D3.PARTIAL["command"] in " ".join(a6)
    assert set(D3.VERDICTS) == {"COLLAPSE", "SETUP", "NO_HOT", "TERMINATED", "SURVIVED", "SHORT", "IGNITION_ONLY"}
    for name in ("PROBE4_H5_TIGHT", "PROBE4_H5_REPEAT", "PROBE4_COLD_LONGER", "PROBE4_SEAM_OUTLET", "PROBE4_H5_SPLIT"):
        assert hasattr(D3, name)
    assert "оценка" in D3.PROBE4_H5_DAMP_ONLY and "оценка" in D3.R11_DOUBLE["text"] and "оценка" in D3.DAMP_NOTE["text"]


# круг 8 (проверка круга 7): FATAL журнала с химией без законченной итерации у R1 - SETUP; R7 до первой строки Time;
# PAST_R0 по kind и без срыва R0; R1 IGNITION_ONLY при SHORT и без flameProbes
E42C_STYLE_FIXTURE = ("Selecting chemistryReader foamChemistryReader\n[0] \n[0] \n[0] --> FOAM FATAL ERROR: (openfoam-2512)\n"
                      "[0] cannot find file \"/gtu/out/FIXTURE_case/processor0/0/Ydefault\"\n[0] \n"
                      "[0]     From virtual Foam::autoPtr<Foam::ISstream> Foam::fileOperations::uncollatedFileOperation::"
                      "readStream(Foam::regIOobject&, const Foam::fileName&, const Foam::word&, bool) const\n"
                      "FOAM parallel run exiting\n")
PRESTACK_FIXTURE = ("Starting time loop\n\nTime scales min/max:\n    Flow        = 7.2e-07, 0.0003\n"
                    "[3] #0  Foam::error::printStack(Foam::Ostream&) at /opt/FIXTURE/OpenFOAM/lnInclude/error.C:123\n"
                    "[3] #1  Foam::sigFpe::sigHandler(int) at ??:?\n")
E42C_REAL = HERE / "calib_aws" / "probe_v2_20261204T064715Z-e42c" / "SandiaD_C1_1.52_m1_tdac_EDC" / "log.reactingFoam.gz"


def _r1_run_FIXTURE(run, hot_log, *, with_a=True):
    """каталог прогона пробы 3 (FIXTURE): машина B - R1 (фаза без химии - 30 законченных итераций, журнал с химией hot_log),
    R5, R8 и _part.json в корне каталога машины; with_a - машина A с R0 (срыв K3 на 5136) и R4"""
    cold_ok = _log3_FIXTURE(0, 30, s_iter=0.3, T0=1880.0, dT=0.0)
    _case3_FIXTURE(run, "R1", hot_log, 30, t0=5300, cold_log=cold_ok)
    _case3_FIXTURE(run, "R5", _log_FIXTURE(5300), 0)
    _case3_FIXTURE(run, "R8", _log_FIXTURE(5300), 0)
    b = run / "calib-sandiaD-v3-probe3-b"
    (b / "_part.json").write_text(json.dumps(dict(machine="B", ids=["R1", "R5", "R8", "R9", "R10"], codes=[30, 0, 0],
                                                  setup_code=0)), encoding="utf-8")
    if with_a:
        _case3_FIXTURE(run, "R0", _log_FIXTURE(5137, bound=(5136,), fatal=5137, flow={5136: 2.05e-8}), 30)
        _case3_FIXTURE(run, "R4", _log_FIXTURE(5300), 0)
    return b


def test_probe3_round8_r1_hot_fatal_FIXTURE(tmp_path):
    """круг 8 (CONFIG_FATAL_R8): у R1 после законченной фазы без химии FATAL журнала с химией до первой его законченной
    итерации - FOAM FATAL ERROR до первой строки Time (форма v2512, журнал e42c), printStack до неё, FOAM FATAL IO ERROR,
    FOAM FATAL ERROR на первой итерации - SETUP, а не K1 с итерацией None (круг 7 падал TypeError в diag_trace и не писал
    ни разбора машины B, ни сводного); причина по виду и месту; о шаблоне вывода нет; повтор R1 после пункта H5"""
    cases = ((E42C_STYLE_FIXTURE, None, "FOAM FATAL ERROR", "setup_pre_time",
              'cannot find file "…/processor0/0/Ydefault"'),
             (PRESTACK_FIXTURE, None, "printStack", "setup_or_instant",
              "#0 Foam::error::printStack(Foam::Ostream&) at …/OpenFOAM/lnInclude/error.C:123"),
             (IO_FATAL_FIXTURE, None, "FOAM FATAL IO ERROR", "setup",
              "Entry 'rDeltaTDampingCoeff' not found in dictionary FIXTURE/system/fvSolution/PIMPLE"),
             (_log3_FIXTURE(5300, 5301, fatal=5301), 5301, "FOAM FATAL ERROR", "setup_or_instant",
              "Integration steps greater than maximum 10000"))
    for i, (hot, it, kind, cause, msg) in enumerate(cases):
        run = tmp_path / f"FIXTURE_run{i}"
        b = _r1_run_FIXTURE(run, hot)
        outb = b / "probe3_results_B.json"
        assert D3.main(["--run-dir", str(b), "--out", str(outb)]) == 0, kind       # разбор машины B пишется
        rb = json.loads(outb.read_text(encoding="utf-8"))
        assert rb["machines"]["scope"] == "machine" and sorted(rb["variants"]) == ["R1", "R5", "R8"], kind
        assert rb["variants"]["R1"]["verdict"] == "SETUP" and "H3" in rb["mechanism"], kind     # чтения R8 не потеряны
        out = run / "probe3_results.json"
        assert D3.main(["--run-dir", str(run), "--out", str(out)]) == 0, kind      # сводный - тоже
        res = json.loads(out.read_text(encoding="utf-8"))
        r1, m, w = res["variants"]["R1"], res["mechanism"], res["wave_a_rule3"]
        cf = r1["config_fatal"]
        assert r1["verdict"] == "SETUP" and r1["first_collapse"] is None and r1["collapse_marks"] == {}, kind
        assert r1["diag_trace_before_collapse"] is None and r1["ignition_check"]["verdict"] == "SETUP", kind
        assert {k: cf[k] for k in ("iter", "kind", "cause", "log_phase", "completed_before_case", "message")} == dict(
            iter=it, kind=kind, cause=cause, log_phase="hot", completed_before_case=30, message=msg), kind
        assert "template" not in m and "неустойчив" not in json.dumps(m, ensure_ascii=False), kind
        assert m["cold"].startswith("R1 SETUP (FATAL до первой законченной итерации") and \
            "о шаблоне v3 на m3g вывода нет" in m["cold"] and "PROBE4_R1_REPEAT" in m["cold"], kind
        assert ("немедленный отказ с химией после 30" in m["cold"]) == (cause == "setup_or_instant"), kind
        assert ("до первой строки Time" in m["cold"]) == (it is None), kind
        n = w["next_probe"]
        assert w["rule"] == 6 and n.index(D3.PROBE4_R1_REPEAT) == n.index(D3.PROBE4_H5_REPEAT) + 1, kind
        assert res["round8"]["supersedes"] == D3.ROUND8["supersedes"] and res["acceptance_round8"], kind
    # FATAL фазы без химии после её законченных итераций - K1 (холодный старт сорвался), трасса - по итерации
    d = _case3_FIXTURE(tmp_path / "FIXTURE_r1c", "R1", E42C_STYLE_FIXTURE, 30, t0=5300, phase="cold",
                       cold_log=_log3_FIXTURE(0, 20, fatal=20, s_iter=0.3))
    r = D3.digest_case(d, "R1")
    assert r["verdict"] == "COLLAPSE" and r["config_fatal"] is None and r["first_collapse"]["iter"] == 20
    assert r["first_collapse"]["detail"].startswith("фаза без химии")
    # настоящий журнал v2512 (e42c пробы v2: «cannot find file» - FOAM FATAL ERROR, не IO) - так же
    if E42C_REAL.exists():
        with gzip.open(E42C_REAL, "rt") as fh:
            real = fh.read()
        d = _case3_FIXTURE(tmp_path / "FIXTURE_e42c", "R1", real, 30, t0=5300,
                           cold_log=_log3_FIXTURE(0, 30, s_iter=0.3, T0=1880.0, dT=0.0))
        r = D3.digest_case(d, "R1")
        assert r["verdict"] == "SETUP" and r["config_fatal"]["cause"] == "setup_pre_time"
        assert r["config_fatal"]["message"] == 'cannot find file "…/processor0/0/Ydefault"'


def test_probe3_round8_r1_cold_fatal_first_iter_FIXTURE(tmp_path):
    """круг 6, закреплено в круге 8 (мутант MY2): FOAM FATAL ERROR или printStack фазы без химии до первой её законченной
    итерации - SETUP (cause setup_or_instant, журнал cold), а не COLLAPSE и «шаблон v3 неустойчив»; повтор R1"""
    ps_cold = PRESTACK_FIXTURE.replace("Starting time loop\n\n", "Starting time loop\n\nTime = 1\n\n")
    for i, (cold, kind, it) in enumerate(((_log3_FIXTURE(0, 1, fatal=1), "FOAM FATAL ERROR", 1),
                                          (ps_cold, "printStack", 1),
                                          (E42C_STYLE_FIXTURE, "FOAM FATAL ERROR", None))):
        d = _case3_FIXTURE(tmp_path / f"FIXTURE_c{i}", "R1", "", 30, t0=5300, phase="cold", cold_log=cold)
        r = D3.digest_case(d, "R1")
        cf = r["config_fatal"]
        assert r["verdict"] == "SETUP" and r["first_collapse"] is None, kind
        assert (cf["kind"], cf["iter"], cf["log_phase"], cf["completed_before_case"]) == (kind, it, "cold", 0), kind
        assert cf["cause"] == ("setup_pre_time" if it is None else "setup_or_instant"), kind
        res = _res3_FIXTURE()
        res["R1"] = r
        m, n = D3.mechanism(res), D3.wave_a_rule3(res)["next_probe"]
        assert "template" not in m and "о шаблоне v3 на m3g вывода нет" in m["cold"], kind
        assert D3.PROBE4_R1_REPEAT in n and n.index(D3.PROBE4_R1_REPEAT) == n.index(D3.PROBE4_H5_TIGHT) + 1, kind


def test_probe3_round8_r7_pre_time_FIXTURE():
    """круг 8 (POPE_SETUP, поправка): любой FATAL или printStack до первой строки Time, не называющий поправку, - SETUP_FAIL
    (A8 и A9 ждут повтора); FOAM FATAL ERROR на первой итерации или FATAL о поправке - FAIL по Q5, как раньше"""
    st30, run = {"exit_code": 30, "phase": "hot"}, dict(run=dict(solver_user="nobody"))

    def pope(log):
        return D3.evaluate(log.splitlines(), "FIXTURE", st30, run, "R7", t0=5000)["pope"]
    for log in (E42C_STYLE_FIXTURE, PRESTACK_FIXTURE):
        p = pope(log)
        assert p["verdict"] == "SETUP_FAIL" and "ждут повтора R7 после исправления постановки" in p["wave_a"]
        assert "до первой строки Time" in p["reasons"][0] and "поправка Pope в них не вычисляется" in p["reasons"][0]
    assert "постановка (до первой строки Time" in pope(E42C_STYLE_FIXTURE)["reasons"][0]
    assert "мгновенный срыв" not in pope(E42C_STYLE_FIXTURE)["reasons"][0]
    assert pope(_log_FIXTURE(5001, fatal=5001))["verdict"] == "FAIL"                     # первая итерация - Q5
    named = E42C_STYLE_FIXTURE.replace("cannot find file", "codedFvSource popeCorrection: cannot find file")
    assert pope(named)["verdict"] == "FAIL"                                               # о поправке - FAIL
    if E42C_REAL.exists():
        with gzip.open(E42C_REAL, "rt") as fh:
            assert pope(fh.read())["verdict"] == "SETUP_FAIL"


def test_probe3_round8_past_r0_FIXTURE():
    """круг 8 (PAST_R0_R8): ветка чтения по kind; R11 TERMINATED уровня SURVIVED - без «о H5 вывода нет», с R11_DOUBLE и
    повтором; граница 300 после участка включительно (299 - слабее SURVIVED); R0 действителен лишь по строгому признаку
    (без срыва) - «контроль R0 не сорвался ... пережить нечего», past_r0 None"""
    def term(vid, si, last=5600):
        res = _res3_FIXTURE(**{vid: "TERMINATED", vid + "_last": last, "R0_am": True, vid + "_am": False})
        res[vid].update(survive_iters=si, exit_code=31, termination=dict(kind="unknown", phase="reconstruct"))
        return res
    for vid, key, hyp in (("R11", "H5", "H5 (или повторной химии в шаге)"), ("R4", "H1_pilot", "H1 (пилот)")):
        res = term(vid, 300)
        h = D3.mechanism(res)[key]
        assert D3._past_kind(res, vid) == "survived_level" and D3._past_r0(res, vid) == (464, 5136), vid
        assert h.startswith(f"{vid} TERMINATED: насчитал 300 ≥ 300 итераций после переходного участка"), vid
        assert f"уровня SURVIVED в пользу {hyp}" in h and "вывода нет" not in h and "слабее SURVIVED" not in h, vid
        res = term(vid, 299)
        h = D3.mechanism(res)[key]
        assert D3._past_kind(res, vid) == "past" and "слабее SURVIVED (после участка 299 < 300 итераций)" in h, vid
        assert "уровня SURVIVED" not in h and "вывода нет" not in h, vid
    h = D3.mechanism(term("R11", 300))["H5"]
    assert "R11_DOUBLE" in h and "PROBE4_H5_REPEAT" in h and "мода оси:" in h
    # kind: near (0-49), before (< 0)
    assert D3._past_kind(_res3_FIXTURE(R3="SHORT", R3_last=5185), "R3") == "near"
    assert D3._past_kind(_res3_FIXTURE(R3="SHORT", R3_last=5100), "R3") == "before"
    assert D3._past_kind(_res3_FIXTURE(R3="SURVIVED"), "R3") is None
    # R0 действителен по строгому G6 на 5136, но не сорвался (SHORT до 5160): пережить нечего
    res = _res3_FIXTURE(R0="SHORT", R0_last=5160, R11="SHORT", R11_last=5190, R4="SHORT", R4_last=5190)
    res["R0"]["strict"] = dict(verdict="FAIL", first_violation=dict(iter=5136, gate="G6"))
    assert D3._ctl(res)["valid"] is True and D3._past_kind(res, "R11") == "no_collapse"
    assert D3._past_r0(res, "R11") is None
    m, w = D3.mechanism(res), D3.wave_a_rule3(res)
    for key, vid in (("H5", "R11"), ("H1_pilot", "R4")):
        assert "контроль R0 не сорвался (R0 SHORT; строгий признак G6 на 5136" in m[key], key
        assert "пережить нечего" in m[key] and "пережил" not in m[key] and "вывода нет" in m[key], key
    assert m["H1_pilot"].startswith("R4 SHORT: контроль R0 не сорвался")
    assert w["past_r0"]["R11"] is None and w["past_r0_kind"] == dict(R3=None, R4="no_collapse", R5=None,
                                                                      R11="no_collapse")
    assert D3.PROBE4_H5_REPEAT in w["next_probe"]


def test_probe3_round8_ignition_FIXTURE(tmp_path):
    """круг 8 (IGNITION_R8): R1 IGNITION_ONLY - полный холодный старт первым только при ignition_check PASS; DOUBT - после
    пункта H5; SHORT (с устойчивыми флагами и без) или нет проверки - повтор R1 после пункта H5, полный холодный старт не
    ставится; нет выборки flameProbes - «нет данных зондов пламени», а не «не установилось»"""
    for ic in ("SHORT", None):
        for persistent in (True, False):
            res = _res3_FIXTURE(R1="IGNITION_ONLY")
            res["R1"].update(cold_flags={"K3": 50}, ignition_check=dict(verdict=ic, persistence=dict(
                persistent=persistent, longest_run=50, longest_run_from=5601, fraction=0.25, post_ignition_iters=200)))
            w, m = D3.wave_a_rule3(res), D3.mechanism(res)
            n = w["next_probe"]
            assert n[0] == D3.PROBE4_H5_DAMP_ONLY and D3.PROBE4_COLD_LONGER not in n, (ic, persistent)
            assert n.index(D3.PROBE4_R1_REPEAT) == n.index(D3.PROBE4_H5_TIGHT) + 1, (ic, persistent)
            assert "проверка воспламенения без итога" in w["reason"] and "PROBE4_R1_REPEAT" in m["cold"], (ic, persistent)
    n = D3.wave_a_rule3(_res3_FIXTURE(R1="IGNITION_ONLY", R1_ic="PASS"))["next_probe"]
    assert n[0] == D3.PROBE4_COLD_LONGER and D3.PROBE4_R1_REPEAT not in n
    n = D3.wave_a_rule3(_res3_FIXTURE(R1="IGNITION_ONLY", R1_ic="DOUBT"))["next_probe"]
    assert n.index(D3.PROBE4_COLD_LONGER) == n.index(D3.PROBE4_H5_TIGHT) + 1 and D3.PROBE4_R1_REPEAT not in n
    # нет flameProbes: IGNITION_ONLY, чтение - «нет данных зондов»; выборка есть, пламя не пришло - «не установилось»
    r = _cold3_FIXTURE(tmp_path, 6000)
    assert r["verdict"] == "IGNITION_ONLY" and r["flame"]["arrival"]["probes"] is None
    res = _res3_FIXTURE()
    res["R1"] = r
    c = D3.mechanism(res)["cold"]
    assert c.startswith("нет данных зондов пламени") and "не установилось" not in c and "ignition_check PASS" in c
    r = _cold3_FIXTURE(tmp_path, 6000, _flame_FIXTURE(99999))
    assert r["verdict"] == "IGNITION_ONLY" and r["flame"]["arrival"]["probes"] is not None
    res["R1"] = r
    assert D3.mechanism(res)["cold"].startswith("пламя холодного старта не установилось")


def test_probe3_round8_preregistration_FIXTURE():
    """круг 8: ROUND8 - 8 замен (где, было, стало, почему), acceptance_round8() - поверх кругов 6-7; тексты кругов 6-7
    поправлены на месте с пометкой; acceptance() и CASES не тронуты (копия в jobs_calib_v3_probe3.json); вывод
    --probe-locations - прежний (sha256 круга 7)"""
    a8 = D3.acceptance_round8()
    sup = D3.ROUND8["supersedes"]
    assert len(sup) == 8 and all(set(x) == {"where", "was", "now", "why"} and x["why"] for x in sup)
    assert len(a8) == 4 + 8 and a8[0] == D3.ROUND8["preregistration"]
    for x in (D3.CONFIG_FATAL_R8, D3.PAST_R0_R8, D3.IGNITION_R8):
        assert x["text"] in a8
    names = " ".join(x["where"] for x in sup)
    for k in ("CONFIG_FATAL", "diag_trace", "_cause", "POPE_SETUP", "PAST_R0", "H5", "правило 6", "mechanism cold"):
        assert k in names, k
    for x in (D3.CONFIG_FATAL, D3.PAST_R0, D3.POPE_SETUP):
        assert "поправка круга 8" in x["text"] or "Поправка круга 8" in x["text"]
    import hashlib
    assert len(D3.ROUND7["supersedes"]) == 12 and D3.ROUND8["probe_locations_sha256"] == D3.ROUND7["probe_locations_sha256"]
    assert hashlib.sha256((D3.probe_locations_foam() + "\n").encode()).hexdigest() == D3.ROUND8["probe_locations_sha256"]
    assert set(D3.CAUSE_TEXT) == {"setup", "setup_or_instant", "setup_pre_time"}
    jobs = json.loads((HERE / "jobs_calib_v3_probe3.json").read_text(encoding="utf-8"))
    assert "круг 8" not in json.dumps(jobs, ensure_ascii=False)
