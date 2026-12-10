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


def _summary_FIXTURE(path, s_last100=11.0, hot_s=1500.0, n_hot=120):
    """сводка c5d5 в схеме c5d5_summary/1 (FIXTURE): P1 kEpsilon / tdac / np 12"""
    p1 = dict(id="P1", case="FIXTURE_P1", turb="kEpsilon", chem="tdac", np=12, n_hot=n_hot,
              s_per_iter_mean_last100=s_last100, collapse_iter=5136, fatal_iter=5137, fatal_rank=4, cores_busy_total=64,
              status=dict(exit_code=30, phases_s=dict(hot=hot_s)))
    path.write_text(json.dumps(dict(schema="c5d5_summary/1", run_id="FIXTURE_c5d5", variants=[p1])), encoding="utf-8")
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
                 ras="kEpsilon", nan=False, dT=0.06, T0=2040.0):
    """журнал в форме reactingFoam v2512 LTS (FIXTURE): Flow до «Time = N», fieldMinMax после ExecutionTime;
    s_iter - число или функция итерации; pope - True (каждая итерация) или набор итераций со строкой popeCorrection"""
    L = [f"Selecting RAS turbulence model {ras}", "Starting time loop", ""]
    ex, T = 0.0, T0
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

PROBE2_DIGEST_COMMIT = "8fd6da0"          # разбор пробы 2, по которому записан probe2_results.json прогона 6ec0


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
"""FIXTURE setpriv: пишет ключи в $FIXTURE_PRIV_LOG и запускает команду после ключей «--...» (без смены пользователя)"""
import os, sys
a = sys.argv[1:]
open(os.environ["FIXTURE_PRIV_LOG"], "a").write(" ".join(a) + "\n")
i = next(k for k, x in enumerate(a) if not x.startswith("--"))
os.execvp(a[i], a[i:])
'''
CHOWN_FIXTURE = r'''#!/usr/bin/env python3
"""FIXTURE chown: пишет ключи и число каталогов processor* в цели (chown после decomposePar - они уже есть)"""
import glob, os, sys
n = len(glob.glob(os.path.join(sys.argv[-1], "processor*")))
open(os.environ["FIXTURE_PRIV_LOG"] + ".chown", "a").write(" ".join(sys.argv[1:]) + f" processors={n}\n")
'''


def _priv_env(env, tmp_path, tools=("setpriv", "chown", "wmake", "g++")):
    try:
        pw = pwd.getpwnam("nobody")
    except KeyError:
        pytest.skip("нет пользователя nobody")
    b = tmp_path / "FIXTURE_priv_bin"
    b.mkdir(exist_ok=True)
    src = dict(setpriv=SETPRIV_FIXTURE, chown=CHOWN_FIXTURE, wmake="#!/bin/sh\nexit 0\n", **{"g++": "#!/bin/sh\nexit 0\n"})
    for n in tools:
        p = b / n
        p.write_text(src[n].replace("#!/usr/bin/env python3", "#!" + sys.executable, 1))
        p.chmod(p.stat().st_mode | stat.S_IEXEC)
    log = tmp_path / "FIXTURE_priv.log"
    return dict(env, PATH=f"{b}{os.pathsep}{env['PATH']}", CALIB_EUID="0", CALIB_SOLVER_USER="nobody",
                FIXTURE_PRIV_LOG=str(log)), log, pw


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


def test_probe2_digest_output_unchanged(tmp_path):
    """разбор пробы 2 после правок пробы 3 (параметры t_hot0 и exclude_hi с прежними значениями по умолчанию) даёт тот же
    probe2_results.json, что версия коммита 8fd6da0, кроме суммы своего кода"""
    try:
        r = subprocess.run(["git", "show", f"{PROBE2_DIGEST_COMMIT}:routes/gtu/combustor/sandiaD_probe_digest.py"],
                           cwd=HERE, capture_output=True, text=True, timeout=60)
    except OSError:
        pytest.skip("нет git")
    if r.returncode != 0:
        pytest.skip(f"нет коммита {PROBE2_DIGEST_COMMIT}")
    old = tmp_path / "FIXTURE_old" / "sandiaD_probe_digest.py"
    old.parent.mkdir()
    old.write_text(r.stdout, encoding="utf-8")
    run = _probe2_run_FIXTURE(tmp_path / "FIXTURE_run")
    outs = {}
    for k, script in (("old", old), ("new", HERE / "sandiaD_probe_digest.py")):
        o = tmp_path / f"FIXTURE_{k}.json"
        p = subprocess.run([sys.executable, str(script), "--run-dir", str(run), "--out", str(o)], capture_output=True,
                           text=True, timeout=120)
        assert p.returncode == 0, p.stderr
        outs[k] = json.loads(o.read_text(encoding="utf-8"))
    assert outs["old"]["code"]["sha256"] != outs["new"]["code"]["sha256"]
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


def _case3_FIXTURE(run, vid, log, code, *, t0=5000, cold_log=None, run_rec=None, phase=None, axis=None, **req):
    """кейс пробы 3 (FIXTURE): _status.json, _variant.json, журналы; axis - (время, функция T(z)) выборки оси Centerline"""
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
    if axis is not None:
        _axis_FIXTURE(d, *axis)
    return d


def _axis_FIXTURE(d, time, T_of_z, func="sample"):
    """выборка оси в форме setFormat raw sets (Centerline_<поля>.xy: distance = z, затем поля) - FIXTURE"""
    p = d / "postProcessing" / func / f"{time:g}"
    p.mkdir(parents=True, exist_ok=True)
    rows = [f"{z:.6g} {T_of_z(z):.6g} 0.01" for z in (i * 0.001 for i in range(649))]
    (p / "Centerline_T_CO.xy").write_text("\n".join(rows) + "\n")
    return p


def _axis_hot_FIXTURE(z):
    return 1800.0 if 0.2 <= z <= 0.36 else 600.0         # пламя на оси при z/D 30-45 (FIXTURE)


R1_FLAME_FIXTURE = D3.FLAME["iters"] + D3.SURVIVE_MIN          # 2074 итерации с химией - нужно холодному старту


def test_probe3_digest_FIXTURE(tmp_path):
    run = tmp_path / "FIXTURE_run"
    pope_line = "popeCorrection: Ceps3 0.79 max|S| 12.5 max|Sp| 3.1 rMin 0.00062 skipped 588 clipped 0"
    _case3_FIXTURE(run, "R0", _log_FIXTURE(5137, bound=(5136,), fatal=5137, tmax={5136: 3000.0}, p0={5136: 0.98},
                                           flow={5136: 2.05e-8}), 30)
    # холодный старт: 5300 без химии, 2100 с химией; на воспламенении (до 5600) bounding ε и ΔTmax 40 K - не срыв и не
    # строгие ворота; пламя на оси при z/D 30-45 к последней записи 7400 (после 5300 + 1774)
    cold = _log3_FIXTURE(0, 30, s_iter=0.3, T0=1880.0, dT=0.0)
    _case3_FIXTURE(run, "R1", _log3_FIXTURE(5300, 7400, s_iter=4.0, bound=(5350,), tmax={5400: 1900.0, 5401: 1940.0})
                   + "\nEnd\n", 0, t0=5300, cold_log=cold, cold_iters=5300, axis=(7400, _axis_hot_FIXTURE))
    _case3_FIXTURE(run, "R2", _log_FIXTURE(5200), 0)                       # 200 итераций без признаков - SHORT
    _case3_FIXTURE(run, "R3", _log_FIXTURE(5400, p0={5100: 0.2}), 0)       # строгая G6 нарушена, срыва нет
    _case3_FIXTURE(run, "R7", _log_FIXTURE(5020, s_iter=60.0).replace(
        "\nExecutionTime", "\n" + pope_line + "\nExecutionTime"), 0, run_rec=dict(solver_user="nobody"))
    _case3_FIXTURE(run, "R8", _log_FIXTURE(5278, s_iter=4.8, p0={5064: 0.100097}, dT=-0.3)
                   + "mpirun noticed that process rank 1 with PID 0 on node FIXTURE exited on signal 9 (Killed).\n", 30)
    (run / "setup" / "setup_N_m3t").mkdir(parents=True)
    (run / "setup" / "setup_N_m3t" / "_status.json").write_text('{"exit_code": 0}', encoding="utf-8")
    out = tmp_path / "FIXTURE_probe3_results.json"
    assert D3.main(["--run-dir", str(run), "--out", str(out)]) == 0
    res = json.loads(out.read_text(encoding="utf-8"))
    v = res["variants"]
    assert res["schema"] == D3.SCHEMA and sorted(v, key=lambda k: int(k[1:])) == ["R0", "R1", "R2", "R3", "R7", "R8"]
    assert res["missing"] == ["R4", "R5", "R9", "R10"] and "R6" not in D3.CASE and res["flame"] == D3.FLAME
    r0 = v["R0"]
    assert r0["verdict"] == "COLLAPSE" and r0["first_collapse"]["mark"] == "K3" and r0["first_collapse"]["iter"] == 5136
    assert r0["collapse_marks"] == {"K1": 1, "K3": 1, "K4": 1, "K5": 1, "K6": 1}
    assert r0["strict"]["first_violation"]["iter"] == 5136 and r0["termination"]["kind"] == "fatal"
    r1 = v["R1"]
    assert r1["verdict"] == "SURVIVED" and r1["chemistry_from"] == 5300 and r1["exclude_to"] == 5600
    assert r1["ignition_marks"] == {"K3": 1} and r1["collapse_marks"] == {} and r1["strict"]["verdict"] == "PASS"
    assert r1["survive_from"] == 5300 + D3.FLAME["iters"] and r1["survive_iters"] == 7400 - 5300 - D3.FLAME["iters"]
    fl = r1["flame"]
    assert fl["established"] and fl["axis"]["time"] == 7400 and fl["axis"]["T_max"] == 1800.0 and fl["axis"]["points"] > 100
    assert r1["s_per_iter_last"] == pytest.approx(4.0) and r1["cold_phase"]["last_iter"] == 30
    assert r1["cold_phase"]["s_per_iter_last"] == pytest.approx(0.3) and r1["termination"]["kind"] == "end"
    assert v["R2"]["verdict"] == "SHORT" and v["R2"]["survive_iters"] == 190
    assert v["R3"]["verdict"] == "SURVIVED" and v["R3"]["strict"]["verdict"] == "FAIL" \
        and v["R3"]["strict"]["per_gate"] == {"G6": 1}
    assert v["R7"]["pope"] == dict(verdict="PASS", reasons=[], wave_a="A8 и A9 возвращаются в волну A")
    assert v["R7"]["pope_skipped_max"] == 588 and v["R7"]["solver_user"] == "nobody"
    r8 = v["R8"]          # Q4 повтор: G6 0,100097 - строгая FAIL; код 30 после сигнала 9 без числового признака - окончание
    assert r8["strict"]["first_violation"]["gate"] == "G6" and r8["verdict"] == "TERMINATED"
    assert r8["first_collapse"]["mark"] == "K2" and r8["termination"]["kind"] == "signal" and r8["termination"]["signal"] == 9
    assert r8["summary"] == "TERMINATED@5278 (signal, код 30)"
    w = res["wave_a_rule3"]
    assert w["rule"] == 1 and w["variant"] == "R1" and w["fix_args"] == "--init cold --cold 5300" and w["build_wave_a"]
    assert w["r0_control_valid"] is True and w["survived"] == ["R1", "R3"] and w["r1_flame_established"] is True
    m = res["mechanism"]
    assert m["H1/H2"].startswith("без отображения") and m["H2"].startswith("без хвоста")
    assert "не классифицировано" in m["H3"] and "расходится" not in m["H3"]
    assert "строк журнала нет" in res["note"] and "skipped" not in json.dumps(res["wave_a_rule3"])


def test_probe3_cold_ignition_window_FIXTURE():
    """холодный старт: K3-K5 в 300 итерациях воспламенения - ignition_marks, не срыв; K1 и K6 - срыв с 11-й итерации;
    у отображённого старта те же K3-K5 - срыв. Случай разбора (SYNTHETIC): один «bounding epsilon» на 5350 и 700 чистых
    итераций - раньше COLLAPSE (K3@5350), теперь - не срыв"""
    def cold(log, code=0, axis=None):
        st = {"exit_code": code, "phase": "done" if code in (0, 32) else "hot"}
        return D3.evaluate(log.splitlines(), "FIXTURE", st, None, "R1", t0=5300, axis=axis)
    r = cold(_log3_FIXTURE(5300, 6000, bound=(5350,)))
    assert r["verdict"] == "IGNITION_ONLY" and r["ignition_marks"] == {"K3": 1} and r["first_collapse"] is None
    assert r["first_ignition_mark"]["iter"] == 5350 and r["strict"]["verdict"] == "PASS"
    assert cold(_log3_FIXTURE(5300, 6000, p0={5400: 0.7}))["ignition_marks"] == {"K4": 1}
    assert cold(_log3_FIXTURE(5300, 6000, flow={5600: 9e-8}))["ignition_marks"] == {"K5": 1}
    r = cold(_log3_FIXTURE(5300, 6000, bound=(5601,)))
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["iter"] == 5601 and r["ignition_marks"] == {}
    r = cold(_log3_FIXTURE(5300, 6000, tmax={5320: 3000.0}))
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == "K6"            # K6 - с 11-й, как у всех
    r = cold(_log3_FIXTURE(5300, 5400, fatal=5350), code=30)
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == "K1"
    # отображённый старт: bounding на 51-й итерации - срыв (мутация «отложить и тут» ловится)
    r = D3.evaluate(_log_FIXTURE(5400, bound=(5050,)).splitlines(), "FIXTURE", {"exit_code": 0}, None, "R3", t0=5000)
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == "K3"


def test_probe3_flame_established_FIXTURE():
    """SURVIVED холодного старта - только при установившемся пламени: итераций с химией ≥ FLAME['iters'] + 300 и T оси
    ≥ 1500 K при z/D 30-45 в выборке не раньше chemistry_from + FLAME['iters']; иначе IGNITION_ONLY (правило 1 молчит)"""
    t0, n = 5300, R1_FLAME_FIXTURE
    ok = dict(time=t0 + n, file="FIXTURE", points=150, T_max=1800.0)

    def cold(last, axis):
        return D3.evaluate(_log3_FIXTURE(t0, last).splitlines(), "FIXTURE", {"exit_code": 0, "phase": "done"}, None,
                           "R1", t0=t0, axis=axis)
    assert n == 2074 and cold(t0 + n, ok)["verdict"] == "SURVIVED"
    r = cold(t0 + n - 1, dict(ok, time=t0 + n - 1))
    assert r["verdict"] == "IGNITION_ONLY" and r["survive_iters"] == 299 and r["flame"]["established"]
    r = cold(t0 + 700, dict(ok, time=t0 + 700))
    assert r["verdict"] == "IGNITION_ONLY" and not r["flame"]["reach_ok"] and "1774" in r["summary"]
    assert cold(t0 + n, None)["flame"]["not_established"][0].startswith("нет выборки оси")
    assert cold(t0 + n, dict(ok, T_max=1499.9))["verdict"] == "IGNITION_ONLY"
    assert cold(t0 + n, dict(ok, T_max=1500.0))["verdict"] == "SURVIVED"
    assert cold(t0 + n, dict(ok, T_max=float("nan")))["verdict"] == "IGNITION_ONLY"
    assert cold(t0 + n, dict(ok, time=t0 + D3.FLAME["iters"] - 100))["verdict"] == "IGNITION_ONLY"
    # выборка оси из файлов: окно z/D 30-45 (0,216-0,324 м), последняя запись; горячо вне окна - не засчитывается
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        d = Path(td)
        _axis_FIXTURE(d, 7000, lambda z: 1900.0 if z > 0.33 else 500.0)
        _axis_FIXTURE(d, 7374, _axis_hot_FIXTURE)
        _axis_FIXTURE(d, 7374, lambda z: 2500.0, func="sampleSandia_FIXTURE_other")     # другое время - не позже
        a = D3.axis_sample(d)
        assert a["time"] == 7374 and a["T_max"] in (1800.0, 2500.0)
        (d / "postProcessing" / "sampleSandia_FIXTURE_other").rename(d / "FIXTURE_moved")
        a = D3.axis_sample(d)
        assert a["T_max"] == 1800.0 and a["points"] == 109                               # z 0,216-0,324 с шагом 1 мм
        import shutil as _sh
        _sh.rmtree(d / "postProcessing" / "sample" / "7374")
        assert D3.axis_sample(d)["T_max"] == 500.0                                       # горячее при z > 0,33 - мимо


def test_probe3_flame_constants():
    """константы FLAME - вторым способом: дальний Tmax горячего старта (probe2_results.json), ряды m3g до него
    (sandiaD_mesh), maxCo шаблона (fvSolution fdab), ось TNF (DCL.Yave) выполняет критерий"""
    import math
    p2 = json.loads((HERE / "calib_aws" / "20261207T032543Z-6ec0" / "probe2_results.json").read_text(encoding="utf-8"))
    zs = [v["diag_at_first_violation"]["max(T)"]["location"][2] for v in p2["variants"].values()
          if v.get("diag_at_first_violation")]
    assert round(max(zs), 5) == D3.FLAME["z_reach_m"]
    cum, s = [], 0.0
    for dz in M3._m3g_z_edges():
        s += dz
        cum.append(s)
    rows = next(i for i, c in enumerate(cum) if c >= D3.FLAME["z_reach_m"] * 1000) + 1
    assert rows == D3.FLAME["rows"] == 266
    fv = _txt(TUTORIAL / "system" / "fvSolution")
    assert float(re.search(r"\bmaxCo\s+([\d.eE+-]+)\s*;", fv).group(1)) == D3.FLAME["co_max"]
    assert math.ceil(D3.FLAME["rows"] / D3.FLAME["co_max"]) == D3.FLAME["iters"] == 1774
    dcl = (HERE / "calib_aws" / "tnf_data" / "flameD_extracted" / "pmD.stat" / "DCL.Yave").read_text().splitlines()
    pts = {}
    for ln in dcl:
        x = ln.split()
        if len(x) > 4 and re.fullmatch(r"\d+\.\d+", x[0]):
            pts[float(x[0])] = float(x[3])
    win = [T for xd, T in pts.items() if D3.FLAME["axis_zD"][0] <= xd <= D3.FLAME["axis_zD"][1]]
    assert pts[30.0] == 1357.0 and pts[45.0] == 1957.0 and max(win) >= D3.FLAME["axis_T_min"] > pts[30.0]


def _res3_FIXTURE(**kw):
    out = {}
    for vid in D3.CASE:
        s = kw.get(vid, "COLLAPSE")
        out[vid] = dict(verdict=s, declared_ok=kw.get(vid + "_decl", True), affordable=kw.get(vid + "_aff", True),
                        declared_mismatches=[], last_iter=kw.get(vid + "_last", 5300), np=kw.get(vid + "_np", D3.CASE[vid]["np"]),
                        first_collapse=dict(mark="K3", iter=kw.get(vid + "_at", 5136)) if s == "COLLAPSE" else None,
                        flame=dict(established=s == "SURVIVED", established_from=5300 + D3.FLAME["iters"])
                        if vid == "R1" else None,
                        termination=dict(kind=kw.get(vid + "_kind", "fatal")),
                        strict=dict(verdict="FAIL", first_violation=dict(iter=kw.get("R0_at", 5136), gate="G3")))
    return out


def test_probe3_wave_a_rule_FIXTURE():
    f = D3.wave_a_rule3(_res3_FIXTURE(R1="SURVIVED", R4="SURVIVED"))
    assert f["rule"] == 1 and f["variant"] == "R1" and f["fix_args"] == "--init cold --cold 5300" and f["build_wave_a"]
    assert D3.wave_a_rule3(_res3_FIXTURE(R1="SURVIVED", R1_decl=False))["rule"] == 6
    # R4/R5 дожили на np 8: волна A - только после подтверждения на np 12
    f = D3.wave_a_rule3(_res3_FIXTURE(R4="SURVIVED", R5="SURVIVED"))
    assert f["rule"] == 2 and f["fix_args"] == "--pilot bulk" and not f["build_wave_a"]
    assert f["confirm"] == dict(variant="R4", np=12, args="--pilot bulk") and "np 12" in f["next_probe"][0]
    f = D3.wave_a_rule3(_res3_FIXTURE(R4="SURVIVED", R4_np=12))
    assert f["rule"] == 2 and f["build_wave_a"] and f["confirm"] is None
    f = D3.wave_a_rule3(_res3_FIXTURE(R5="SURVIVED"))
    assert f["rule"] == 3 and not f["build_wave_a"] and f["confirm"]["np"] == 12
    f = D3.wave_a_rule3(_res3_FIXTURE(R3="SURVIVED"))
    assert f["rule"] == 4 and not f["build_wave_a"] and "ряда 293" in f["next_probe"][0] and "выхода" in f["reason"]
    # правило 5: R2 дожил - волна A не строится (окно ISAT не по карману), проба 4 делит изменения; по карману - так же
    for aff in (True, False):
        f = D3.wave_a_rule3(_res3_FIXTURE(R2="SURVIVED", R2_aff=aff))
        assert f["rule"] == 5 and not f["build_wave_a"] and f["next_probe"] == D3.PROBE4_R2_SPLIT
    assert D3.wave_a_rule3(_res3_FIXTURE(R2="SHORT", R4="SHORT"))["rule"] == 6
    f = D3.wave_a_rule3(_res3_FIXTURE())
    assert f["rule"] == 6 and f["next_probe"] == D3.PROBE4 and not f["build_wave_a"]
    # холодный старт не дошёл до зоны срывов: правило 6, первым в пробе 4 - R1 длиннее
    f = D3.wave_a_rule3(_res3_FIXTURE(R1="IGNITION_ONLY"))
    assert f["rule"] == 6 and f["next_probe"][0] == D3.PROBE4_COLD_LONGER and "IGNITION_ONLY" in f["reason"]
    # контроль R0 вне 5136 ± 3: горячий старт не ранжируется (R4 не строит волну A), холодный - да
    f = D3.wave_a_rule3(_res3_FIXTURE(R0_at=5100, R4="SURVIVED"))
    assert f["rule"] == 6 and f["r0_control_valid"] is False and "R0 недействителен" in f["reason"]
    assert D3.wave_a_rule3(_res3_FIXTURE(R0_at=5100, R1="SURVIVED"))["rule"] == 1


def test_probe3_mechanism_FIXTURE():
    """толкование: расхождение - только по числовому признаку; R9/R10 держатся - если дошли дальше срыва R8"""
    m = D3.mechanism(_res3_FIXTURE(R8="TERMINATED", R8_kind="signal"))
    assert "не классифицировано" in m["H3"] and "signal" in m["H3"] and "H2_frozen" not in m
    m = D3.mechanism(_res3_FIXTURE(R8_at=5100, R9="SHORT", R9_last=5050, R10="SHORT", R10_last=5200))
    assert "расходится (K3 на 5100)" in m["H3"] and "H2_frozen" not in m and "R10" in m["H1_frozen"]
    m = D3.mechanism(_res3_FIXTURE(R8_at=5100, R9="SURVIVED", R9_last=5400))
    assert "R9" in m["H2_frozen"]
    m = D3.mechanism(_res3_FIXTURE(R1_at=6000))
    assert "H4" in m["template"] and "до прохода" in m["template"]
    assert "cold" in D3.mechanism(_res3_FIXTURE(R1="IGNITION_ONLY")) and "H1/H2" not in D3.mechanism(
        _res3_FIXTURE(R1="IGNITION_ONLY"))
    assert "или место выхода" in D3.mechanism(_res3_FIXTURE(R3="SURVIVED"))["H2"]


def test_probe3_pope_FIXTURE():
    """R7: без run.solver_user - FAIL; nan в max|Sp| - FAIL; код 28 - NOT_RUN (среда, не поправка)"""
    line = "popeCorrection: Ceps3 0.79 max|S| 12.5 max|Sp| {} rMin 0.00062 skipped 588 clipped 0"

    def r7(sp="3.1", code=0, run=None):
        log = _log_FIXTURE(5020, s_iter=60.0).replace("\nExecutionTime", "\n" + line.format(sp) + "\nExecutionTime")
        var = dict(requested=dict(D3.EXPECT["R7"], np=2), times=dict(chemistry_from=5000), run=run)
        return D3.evaluate(log.splitlines(), "FIXTURE", {"exit_code": code, "phase": "done"}, var, "R7", t0=5000)
    assert r7(run=dict(solver_user="nobody"))["pope"]["verdict"] == "PASS"
    f = r7(run=None)["pope"]
    assert f["verdict"] == "FAIL" and any("run не записан или run.solver_user не задан" in x for x in f["reasons"])
    r = r7(sp="nan", run=dict(solver_user="nobody"))
    assert r["pope_nan"] is True and r["pope"]["verdict"] == "FAIL"
    assert DG.parse_log(_log_FIXTURE(5002).splitlines())["pope_nan"] is False
    r = r7(code=28, run=dict(solver_user="nobody"))
    assert r["verdict"] == "SETUP" and r["pope"]["verdict"] == "NOT_RUN" and "код 28" in r["pope"]["reasons"][0]


def test_probe3_collapse_marks_thresholds_FIXTURE():
    """пороги признаков срыва: p 0,5 (строгая G6 - 0,1), Flow 1e-7, Tmax 2999; первые 10 итераций не смотрятся; один K2 -
    TERMINATED; код 30/31 вне фазы счёта - SETUP; без итераций - NO_HOT"""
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
    # код 30 до счёта: decomposePar (фаза decompose) - SETUP; «химия не включилась» (hot, итераций нет) - NO_HOT
    r = ev("", code=30, phase="decompose")
    assert r["verdict"] == "SETUP" and r["first_collapse"] is None and r["collapse_marks"] == {}
    r = ev("", code=30, phase="hot")
    assert r["verdict"] == "NO_HOT" and r["collapse_marks"] == {}
    # холодный старт: строгие ворота - с 301-й итерации, признаки K3-K5 - тоже; до FLAME - IGNITION_ONLY
    r = D3.evaluate(_log3_FIXTURE(5300, 5700, tmax={5350: 1950.0}).splitlines(), "FIXTURE", {"exit_code": 0}, None,
                    "R1", t0=5300)
    assert r["exclude_to"] == 5600 and r["strict"]["verdict"] == "INCONCLUSIVE" and r["verdict"] == "IGNITION_ONLY"
    assert r["collapse_from_K3_K5"] == 5600 and r["s_per_iter_np12_equiv"] == pytest.approx(11.0 * 56 / 12)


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


def test_probe3_plan_FIXTURE(tmp_path):
    """пакет пробы 3 на сводках FIXTURE: две машины ≤ 64 ядер, по варианту - вызов цепочки с одним изменением, ставки и
    окна по формулам (второй способ - пересчёт здесь), все варианты помещаются в окно по планированию, R1 - до FLAME"""
    import make_jobs_l123 as MJ
    s = _summary_FIXTURE(tmp_path / "FIXTURE_summary.json", 11.0, 1500.0, 120)            # 11,0 / 12,5
    p2 = _p2_results_FIXTURE(tmp_path / "FIXTURE_p2.json")
    with pytest.raises(SystemExit, match="итога пробы 2 нет"):
        MJ.pkg_calib_v3_probe3(str(s), str(tmp_path / "FIXTURE_none.json"))
    p = MJ.pkg_calib_v3_probe3(str(s), str(p2))
    jobs = {j["name"]: j for j in p["jobs"]}
    assert sorted(jobs) == ["calib-sandiaD-v3-probe3-a", "calib-sandiaD-v3-probe3-b"]
    assert all(j["max_min"] == 210 for j in p["jobs"]) and p["defaults"]["max_min"] == 210
    est = p["estimate"]
    assert est["cores"]["per_machine"] == {"A": 63, "B": 62} and max(est["cores"]["per_machine"].values()) <= MJ.VCPU
    assert est["solve_window_s"] == (210 - 15 - 8 - 8) * 60 - 180 == 10560
    cs = {c["id"]: c for c in est["cases"]}
    assert set(cs) == set(D3.CASE) and all(cs[k]["machine"] == D3.CASE[k]["machine"] for k in cs)
    for k, c in D3.CASE.items():
        cmd = jobs[f"calib-sandiaD-v3-probe3-{c['machine'].lower()}"]["command"]
        line = next(ln for ln in cmd.splitlines() if f"--tag {c['tag']} " in ln)
        assert f"--np {c['np']} " in line and f"--hot-a {c['hot']} " in line and "--diag" in line and "--c1 1.52" in line
        assert ("--init cold --cold" in line) == (c["start"] == "cold")
        assert ("--init fdab" in line) == (c["start"] != "cold")
        assert ("--frozen" in line) == (c["start"] == "frozen") and ("kEpsilonPope" in line) == (k == "R7")
        assert f"--mesh {c.get('mesh', 'm3g')} " in line
    cold_p, hot_p = 7.6 * 2 / 56 / 0.7, 12.5 * 12 / 56 / 0.7
    assert cs["R1"]["s_per_iter_cold"] == pytest.approx(dict(expected=4.8 * 2 / 56, planning=cold_p))
    assert cs["R1"]["s_per_iter"] == pytest.approx(dict(expected=11.0 * 12 / 56, planning=hot_p))
    assert cs["R1"]["iterations_window"]["planning"] == int((10560 - 5300 * cold_p) / hot_p)
    assert cs["R1"]["iterations_needed"] == D3.FLAME["iters"] + D3.SURVIVE_MIN == 2074
    assert cs["R1"]["iterations_window"]["planning"] >= 2074 and cs["R1"]["hot_iters"] >= cs["R1"]["iterations_window"]["expected"] - 100
    r2e = 26.0 * 9.2 / 11.1 * 12.5 / 11.1                                   # Q3 × Q2/Q0 × Q1/Q0 (np 20)
    assert cs["R2"]["s_per_iter"]["expected"] == pytest.approx(r2e)
    assert cs["R2"]["s_per_iter_np12_equiv"]["expected"] == pytest.approx(r2e * 20 / 12)
    assert cs["R2"]["affordable_estimate"] == {"expected": False, "planning": False} and "не по карману" in est["rule5"]
    assert cs["R0"]["iterations_needed"] == 139 and cs["R7"]["iterations_needed"] == 20
    assert est["fits_all"] == {"expected": True, "planning": True} and est["flame"] == D3.FLAME
    assert est["machine_hours"]["planning"] == 7.0 and est["usd"] == MJ.money(7.0, 1.0, 30)
    a = jobs["calib-sandiaD-v3-probe3-a"]["command"]
    assert "--setup-only" in a and "setup_N_cold" in a and "setup_N_m3t" in a and "probe3_results_A.json" in a
    assert "--setup-only" not in jobs["calib-sandiaD-v3-probe3-b"]["command"]
    assert p["gates"]["collapse"] == D3.COLLAPSE and p["gates"]["strict"] == DG.GATES and p["acceptance"] == D3.acceptance()
    # холодный старт не помещается (медленная фаза без химии) - отказ сборки; R2 медленнее (Q3 × 2,3) - тоже
    slow = json.loads(p2.read_text())
    slow["variants"]["Q4"]["s_per_iter_clock_last"] = 30.0
    (tmp_path / "FIXTURE_slow.json").write_text(json.dumps(slow))
    with pytest.raises(SystemExit, match="холодный старт не помещается"):
        MJ.pkg_calib_v3_probe3(str(s), str(tmp_path / "FIXTURE_slow.json"))
    slow = json.loads(p2.read_text())
    slow["variants"]["Q3"]["s_per_iter_last"] = 60.0
    (tmp_path / "FIXTURE_slow2.json").write_text(json.dumps(slow))
    with pytest.raises(SystemExit, match="R2: вариант не помещается"):
        MJ.pkg_calib_v3_probe3(str(s), str(tmp_path / "FIXTURE_slow2.json"))
    assert "calib_v3_probe3" not in MJ.DEFAULT_ONLY and "calib_v3_probe3" in MJ.V3_PKGS
