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
