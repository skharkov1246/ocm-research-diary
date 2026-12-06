"""Тесты калибровки v3 Sandia D (README камеры, «Калибровка v3»): сетки cfd/sandiaD_mesh.py, вход cfd/sandiaD_inlet.py,
шаблон v3 cfd/calib_sandiaD.sh --calib v3 и цепочка cfd/calib_v3_chain.sh - без OpenFOAM: утилиты заменены заглушками
test_calib_sandiaD_sh.py (FIXTURE), шаблон - копия учебника из репозитория (каталог fdab).
Главное: настройки v3 доходят до словарей кейса (второй способ - чтение файлов, а не только readback сценария), а при
ключах v2 вывод тот же, что у сценария коммита 5a048ee (золотой тест --setup-only).
"""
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
                 ["--calib", "v3", "--comb", "PaSR", "--c1", "1.5"], ["--calib", "v3", "--turb", "kOmega"]):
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
