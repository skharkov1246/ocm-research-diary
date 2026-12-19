"""Проба 4 калибровки v3 Sandia D (README камеры, «Проба 4»; правила записаны до прогона 19.12.2026): ограничитель
журнала cfd/log_bound.py, сетки H4 m3a и m3v (cfd/sandiaD_mesh3.py), ключи --mesh m3a|m3v, --max-co, --log-bound
шаблона v3 (cfd/calib_sandiaD.sh на заглушках test_calib_sandiaD_sh.py), разбор sandiaD_probe4_digest.py (три замечания
круга 8: применено ли изменение, FATAL IO после первой итерации, граница 10 мм места начала срыва; правило волны A
пробы 4; разбор одной машины и сводный; чтение химии на пути сбоя решателя - readback.chemistry_chemcheck, внешнее
ревью) и файл задач jobs_calib_v3_probe4.json.
Журналы и каталоги - придуманные (FIXTURE); формы строк предупреждений - из log_stats.top_shapes итога пробы 3
(calib_aws/20261210T051624Z-2810/probe3_results.json: R8, R9, R10).
"""
from __future__ import annotations

import gzip
import io
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
CFD = HERE / "cfd"
sys.path[:0] = [str(HERE), str(CFD)]
import log_bound as LB  # noqa: E402
import sandiaD_mesh as M  # noqa: E402
import sandiaD_mesh3 as M3  # noqa: E402
import sandiaD_probe_digest as D  # noqa: E402
import sandiaD_probe3_digest as D3  # noqa: E402
import sandiaD_probe4_digest as D4  # noqa: E402
import test_calib_v3 as T3  # noqa: E402

stub = T3.stub                      # фикстура шаблона v3 на заглушках (pytest находит её по имени в модуле)
P3 = HERE / D4.PROBE3_REL

# блоки предупреждений в форме v2512 (top_shapes R8-R10 пробы 3: absorptionCoeffs - 6 строк с пустой в конце,
# janafThermo - 4 строки без пустой); значения T и пути - FIXTURE
ABS_FIXTURE = ("--> FOAM Warning : \n"
               "    From void Foam::radiation::absorptionCoeffs::checkT(Foam::scalar) const\n"
               "    in file FIXTURE/absorptionCoeffs.C at line 76.\n"
               "    using absorptionCoeffs out of temperature range:\n"
               "    200 -> 5000;  T = {T}\n"
               "\n")
JANAF_FIXTURE = ("--> FOAM Warning : \n"
                 "    From Foam::scalar Foam::janafThermo<EquationOfState>::limit(Foam::scalar) const\n"
                 "    in file FIXTURE/janafThermoI.H at line 133.\n"
                 "    attempt to use janafThermo<EquationOfState> out of temperature range 200 -> 6000;  T = {T}\n")
OTHER_FIXTURE = "--> FOAM Warning : \n    From FIXTURE::other()\n    in file FIXTURE/other.C at line 1.\n\n"


def _pref(block: str, rank: int | None) -> str:
    return block if rank is None else "".join(f"[{rank}] {ln}" for ln in block.splitlines(True))


def _warn_FIXTURE(n_abs=3, n_janaf=2, ranks=(None, 1, 2), T=6123.4, other=0) -> str:
    out = []
    for i in range(n_abs):
        out.append(_pref(ABS_FIXTURE.format(T=T + i), ranks[i % len(ranks)]))
    for i in range(n_janaf):
        out.append(_pref(JANAF_FIXTURE.format(T=T + 10 + i), ranks[i % len(ranks)]))
    out += [OTHER_FIXTURE] * other
    return "".join(out)


def _bound(text: str, keep=1) -> tuple[str, dict]:
    out = io.BytesIO()
    LB.run(io.BytesIO(text.encode()), out, keep, None)
    b = LB.Bound(keep, io.BytesIO())
    for ln in io.BytesIO(text.encode()):
        b.feed(ln)
    b.finish()
    return out.getvalue().decode(), b.stats


def _inject(log: str, at=lambda n: True, **kw) -> str:
    """после строки «Time = N» (at(N)) - блоки предупреждений, как у v2512 после срыва"""
    return re.sub(r"(?m)^Time = (\d+)\n", lambda m: m.group(0) + (_warn_FIXTURE(**kw) if at(int(m.group(1))) else ""),
                  log)


# ------------------------------------------------------------------------------------------- ограничитель журнала
def test_log_bound_keeps_first_block_per_kind_FIXTURE():
    """на шаг - первый блок каждого вида как есть (ранги вперемешку), остальные - счётом в строке сводки; строки
    решателя с отступом (Flow, Temperature, min/max(T)) и чужие предупреждения (other) не трогаются; --keep 0 - всё"""
    text = ("Time = 5137\n\n    Flow        = 1e-07, 0.0003\n" + _warn_FIXTURE(3, 2, other=2)
            + "    Temperature = 1e-05, 0.0003\nmin/max(T) = 294, 6100\nExecutionTime = 10 s  ClockTime = 10 s\n"
            + "Time = 5138\n" + _warn_FIXTURE(1, 0) + "ExecutionTime = 11 s  ClockTime = 11 s\nEnd\n")
    out, st = _bound(text)
    assert out.count("--> FOAM Warning") == 2 + 2 + 1        # 5137: absorption 1, janaf 1, other 2; 5138: absorption 1
    assert out.count("using absorptionCoeffs") == 2 and out.count("attempt to use janafThermo") == 1
    assert "[log_bound] suppressed time=5137 absorption=2 janaf=1 kept=2\n" in out
    assert "[log_bound] suppressed time=5138" not in out     # на 5138 снимать нечего - строки сводки нет
    for ln in ("    Flow        = 1e-07, 0.0003\n", "    Temperature = 1e-05, 0.0003\n", "min/max(T) = 294, 6100\n",
               "Time = 5138\n", "End\n", "    From FIXTURE::other()\n"):
        assert ln in out, ln
    assert out.index("[log_bound] suppressed time=5137") < out.index("Time = 5138")
    k = st["kinds"]
    assert (k["absorption"]["blocks"], k["absorption"]["kept"], k["absorption"]["dropped"]) == (4, 2, 2)
    assert (k["janaf"]["blocks"], k["janaf"]["kept"], k["janaf"]["dropped"]) == (2, 1, 1)
    assert k["absorption"]["dropped_lines"] == 12 and k["janaf"]["dropped_lines"] == 4 and k["other"]["dropped"] == 0
    assert st["lines_in"] == text.count("\n") and st["lines_out"] == out.count("\n")
    assert st["steps_with_drop"] == 1 and st["first_drop_time"] == "5137" and st["max_dropped_per_step"] == 3
    assert _bound(text, keep=0)[0] == text and _bound(text, keep=5)[0].count("--> FOAM Warning") == 8
    # сводка не похожа на строку времени и на предупреждение термодинамики (разбор её не путает)
    s = next(ln for ln in out.splitlines() if ln.startswith(LB.MARK))
    assert not D.RE_TIME.match(s) and not D.RE_THERMO.search(s) and D4.RE_LB.match(s)


def test_log_bound_digest_same_FIXTURE():
    """журнал с предупреждениями после срыва, через ограничитель и без него: разбор пробы 3 (итерации, Tmax, p0, Flow,
    fieldMinMax, bounding, FATAL; строгие ворота и вердикт) тот же; G4 - на тех же итерациях (счёт строк меньше);
    CountingLines видит первую итерацию предупреждений и снятое ограничителем"""
    base = T3._log_FIXTURE(5150, bound=(5136,), fatal=5150, tmax={5136: 3000.0}, p0={5136: 0.98},
                           flow={5136: 2.05e-8})
    raw = _inject(base, at=lambda n: n >= 5137, n_abs=4, n_janaf=3)
    bounded, st = _bound(raw)
    assert raw.count("--> FOAM Warning") == 7 * 14 and bounded.count("--> FOAM Warning") == 2 * 14
    assert st["kinds"]["absorption"]["dropped"] == 3 * 14 and st["kinds"]["janaf"]["dropped"] == 2 * 14
    pr, pb = D.parse_log(raw.splitlines()), D.parse_log(bounded.splitlines())
    assert pr["iters"].keys() == pb["iters"].keys() and pr["fatal"] == pb["fatal"] and pr["last_iter"] == 5150
    for n, a in pr["iters"].items():
        b = pb["iters"][n]
        assert {k: v for k, v in a.items() if k != "thermo"} == {k: v for k, v in b.items() if k != "thermo"}, n
        assert (a["thermo"] > 0) == (b["thermo"] > 0) and b["thermo"] <= a["thermo"], n
    assert sum(a["thermo"] for a in pr["iters"].values()) == 3 * 14 and sum(b["thermo"] for b in pb["iters"].values()) \
        == 14
    st30 = {"exit_code": 30, "phase": "hot"}
    var = dict(requested=dict(D4.EXPECT["U0"], np=12), times=dict(chemistry_from=5000),
               run=dict(hot_chemistry_dict="on"))
    ev = [D3.evaluate(D4.CountingLines(x.splitlines()), "log", st30, var, "U0", cdef=dict(D4.CASE["U0"], cold=None),
                      expect=D4.EXPECT["U0"], io_rule=True) for x in (raw, bounded)]
    for k in ("verdict", "first_collapse", "collapse_marks", "last_iter", "n_hot", "summary"):
        assert ev[0][k] == ev[1][k], k
    assert ev[0]["strict"]["first_violation"] == ev[1]["strict"]["first_violation"]
    assert [(v["gate"], v["iter"]) for v in ev[0]["strict"].get("violations", [])] == \
        [(v["gate"], v["iter"]) for v in ev[1]["strict"].get("violations", [])]
    cl = D4.CountingLines(bounded.splitlines())
    assert sum(1 for _ in cl) == bounded.count("\n")
    w = cl.warn
    assert w["first_iter"] == dict(absorption=5137, janaf=5137) and w["iters_with_warning"]["absorption"] == 14
    assert w["suppressed"] == dict(absorption=42, janaf=28) and w["suppressed_max_per_step"] == 5
    assert w["suppressed_steps"] == w["log_bound_lines"] == 14
    ws = D4.warn_summary(w, 5136, st, None)
    assert ws["first_any"] == 5137 and ws["after_collapse"] is True and ws["before_collapse_iters"] is None
    ws = D4.warn_summary(dict(w, first_iter=dict(absorption=5100, janaf=None)), 5136, None, None)
    assert ws["after_collapse"] is False and ws["before_collapse_iters"] == 36
    # граница: предупреждение на самой итерации срыва - после срыва (не раньше), на итерацию раньше - до срыва
    for f0, after, before in ((5136, True, None), (5135, False, 1)):
        ws = D4.warn_summary(dict(w, first_iter=dict(absorption=f0, janaf=None)), 5136, None, None)
        assert (ws["after_collapse"], ws["before_collapse_iters"]) == (after, before), f0


def test_log_bound_raw_fallback_FIXTURE(monkeypatch):
    """сбой внутри фильтра посреди открытого блока: открытый блок, строка сбоя и остаток потока - как есть, по порядку;
    снятое до сбоя - в stats (не потеря), причина - raw_fallback"""
    text = ("Time = 5137\n" + _warn_FIXTURE(3, 0, ranks=(None,)) + "min/max(T) = 294, 6100\nExecutionTime = 1 s\n"
            "Time = 5138\nEnd\n")
    real = LB.Bound.feed

    def feed(self, ln):
        if b"T = 6125.4" in ln:                   # тело третьего блока (второй снят, третий открыт)
            raise RuntimeError("FIXTURE")
        return real(self, ln)
    monkeypatch.setattr(LB.Bound, "feed", feed)
    seen, real_cls = [], LB.Bound

    class Seen(real_cls):
        def __init__(self, *a):
            super().__init__(*a)
            seen.append(self)
    monkeypatch.setattr(LB, "Bound", Seen)
    out = io.BytesIO()
    assert LB.run(io.BytesIO(text.encode()), out, 1, None) == 0
    o = out.getvalue().decode()
    st = seen[0].stats
    assert st["raw_fallback"] == "RuntimeError: FIXTURE" and st["kinds"]["absorption"]["dropped"] == 1
    blocks = [ABS_FIXTURE.format(T=6123.4 + i) for i in range(3)]
    assert o == "Time = 5137\n" + blocks[0] + blocks[2] + text.split(blocks[2], 1)[1]
    assert "[log_bound]" not in o                 # после сбоя сводки нет - поток как есть


def test_log_bound_cli_sigterm_and_stats(tmp_path):
    """через трубу, как в calib_sandiaD.sh: SIGTERM - записанное в файле, итог в --stats, код 128 + 15"""
    st = tmp_path / "_bound_FIXTURE.json"
    out = tmp_path / "log.FIXTURE"
    with open(out, "wb") as fo:
        p = subprocess.Popen([sys.executable, "-u", str(CFD / "log_bound.py"), "--keep", "1", "--stats", str(st)],
                             stdin=subprocess.PIPE, stdout=fo)
        p.stdin.write(("Time = 5137\n" + _warn_FIXTURE(3, 2) + "Time = 5138\n").encode())
        p.stdin.flush()
        for _ in range(100):                     # фильтр сбрасывает файл на каждой строке времени
            if b"Time = 5138" in out.read_bytes():
                break
            time.sleep(0.05)
        p.send_signal(signal.SIGTERM)
        rc = p.wait(timeout=20)
        p.stdin.close()
    assert rc == 128 + signal.SIGTERM
    s = json.loads(st.read_text(encoding="utf-8"))
    assert s["schema"] == LB.SCHEMA and s["kinds"]["absorption"]["dropped"] == 2 and s["kinds"]["janaf"]["dropped"] == 1
    assert "[log_bound] suppressed time=5137 absorption=2 janaf=1 kept=2" in out.read_text(encoding="utf-8")
    r = subprocess.run([sys.executable, str(CFD / "log_bound.py"), "--keep", "-1"], capture_output=True, text=True)
    assert r.returncode == 2


# ------------------------------------------------------------------------------------------- сетки H4
def _parse_bmd(t: str) -> dict:
    t = re.sub(r"//[^\n]*", "", t)
    verts = re.findall(r"\(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)", re.search(r"vertices\s*\((.*?)\n\);", t, re.S)
                       .group(1))
    blocks = re.findall(r"hex\s*\(([\d\s]+)\)\s*\((\d+) (\d+) (\d+)\)\s*simpleGrading\s*\(([^)]*)\)", t)
    pts = [tuple(float(x) for x in v) for v in verts]
    pat = {}
    for name, typ, faces in re.findall(r"(\w+)\s*\{\s*type (\w+);\s*faces \((.*?)\);\s*\}", t, re.S):
        fs = re.findall(r"\(([\d\s]+)\)", faces)
        pat[name] = (typ, sorted(tuple(sorted(pts[int(i)] for i in f.split())) for f in fs))
    return dict(points=pts, blocks=[(tuple(pts[int(i)] for i in b[0].split()), b[1:4], b[4].split()) for b in blocks],
                patches=pat)


def test_mesh_ring_writer_reproduces_m3g():
    """общий писатель колец (m3a, m3v) на m3g даёт ту же сетку, что sandiaD_mesh.py: вершины, блоки (ячейки, уклоны),
    патчи по координатам граней - второй способ проверки писателя сеток пробы 4"""
    a, b = _parse_bmd(M3._ring_dict("m3g")), _parse_bmd(M.block_mesh_dict("m3g"))
    assert sorted(a["points"]) == sorted(b["points"]) and len(a["points"]) == len(b["points"])
    assert sorted(a["blocks"]) == sorted(b["blocks"]) and a["patches"] == b["patches"]
    assert M3.block_mesh_dict("m3g") == M.block_mesh_dict("m3g")          # m3g - по-прежнему из sandiaD_mesh.py


def test_mesh_m3a_m3v_spec_and_volumes():
    """m3a: ось r0 0,02 мм, symmetryPlane, ячейки струи 2-16 - те же, что у m3g, 25 600 ячеек, объём первого ряда
    0,996 m3g; m3v: две первые ячейки струи слиты (0-0,608 мм), ось схлопнута, 25 280 ячеек, объём осевого ряда ×3,82,
    отношение объёмов /3,82 (числа README «Проба 4»)"""
    g, a, v = (M3.spec(m) for m in ("m3g", "m3a", "m3v"))
    assert g["cells"] == a["cells"] == 25600 and v["cells"] == 25280 and a["n_z"] == v["n_z"] == g["n_z"] == 320
    assert a["n_r"]["jet"] == 16 and v["n_r"]["jet"] == 15 and a["base_mesh"] == v["base_mesh"] == "m3g"
    rg, ra, rv = (M3.radial_cells(m) for m in ("m3g", "m3a", "m3v"))
    assert len(rg) == len(ra) == len(rv) + 1 == 80
    assert ra[0] == pytest.approx((0.02, rg[0][1]), abs=1e-12) and rv[0] == pytest.approx((0.0, rg[1][1]), abs=1e-9)
    for x, y in zip(ra[1:], rg[1:]):
        assert x == pytest.approx(y, abs=1e-8)
    for x, y in zip(rv[1:], rg[2:]):
        assert x == pytest.approx(y, abs=1e-8)
    vg = M3.volumes("m3g")
    assert vg["min_m3"] == 1.26763e-12 and vg["ratio"] == 721219.0
    assert a["volume"]["min_m3"] == 1.26239e-12 and a["volume"]["ratio"] == 724212.0
    assert a["axis_row_volume_vs_m3g"] == 0.995866 and v["axis_row_volume_vs_m3g"] == 3.8214
    assert v["volume"]["ratio"] == 188731.0 and v["volume_ratio_vs_m3g"] == 0.261683
    assert a["axis"] == dict(r0_mm=0.02, patch="symmetryPlane") and v["axis"]["r0_mm"] == 0.0
    ta, tv = M3.block_mesh_dict("m3a"), M3.block_mesh_dict("m3v")
    pa, pv = _parse_bmd(ta), _parse_bmd(tv)
    assert pa["patches"]["axis"][0] == "symmetryPlane" and "mergeType" not in ta
    assert pv["patches"]["axis"][0] == "empty" and "mergeType points" in tv
    assert all(abs(p[0]) >= 0.02 - 1e-12 for p in pa["points"])            # m3a: ни одной точки на оси
    for p, n in ((pa, 25600), (pv, 25280)):
        assert sum(int(b[1][0]) * int(b[1][1]) * int(b[1][2]) for b in p["blocks"]) == n
        assert set(p["patches"]) == set(_parse_bmd(M.block_mesh_dict("m3g"))["patches"])
    ax = pa["patches"]["axis"][1][0]
    assert {round(p[0], 9) for p in ax} == {0.02} and {p[2] for p in ax} == {0.0, g["length_mm"]}
    with pytest.raises(ValueError):
        M3.spec("m3z_FIXTURE")


def test_mesh_add_axis_bc_FIXTURE(tmp_path):
    """--axis-bc: запись axis symmetryPlane в boundaryField каждого поля без неё; повтор - ничего; без boundaryField -
    пропуск; CLI - код 3, если не добавлено ни одного"""
    d = tmp_path / "0.orig"
    d.mkdir()
    fld = "FoamFile\n{\n    object T;\n}\n\nboundaryField\n{\n    outlet\n    {\n        type zeroGradient;\n    }\n}\n"
    (d / "T").write_text(fld, encoding="utf-8")
    (d / "U").write_text(fld.replace("object T", "object U"), encoding="utf-8")
    (d / "README_FIXTURE").write_text("нет полей\n", encoding="utf-8")
    r = M3.add_axis_bc(d)
    assert r == dict(added=["T", "U"], already=[], skipped=["README_FIXTURE"])
    t = (d / "T").read_text(encoding="utf-8")
    assert re.search(r"boundaryField\n\{\n    axis\n    \{\n        type            symmetryPlane;\n    \}", t)
    assert t.count("axis") == 1 and "outlet" in t
    assert M3.add_axis_bc(d) == dict(added=[], already=["T", "U"], skipped=["README_FIXTURE"])
    r = subprocess.run([sys.executable, str(CFD / "sandiaD_mesh3.py"), "--axis-bc", str(d)], capture_output=True,
                       text=True)
    assert r.returncode == 0 and json.loads(r.stdout)["already"] == ["T", "U"]          # повтор - не ошибка
    e = tmp_path / "empty_FIXTURE"
    e.mkdir()
    (e / "README_FIXTURE").write_text("нет полей\n", encoding="utf-8")
    r = subprocess.run([sys.executable, str(CFD / "sandiaD_mesh3.py"), "--axis-bc", str(e)], capture_output=True,
                       text=True)
    assert r.returncode == 3 and json.loads(r.stdout)["skipped"] == ["README_FIXTURE"]   # ни одного поля - код 26 сценария


# ------------------------------------------------------------------------------------------- шаблон v3 на заглушках
def _rows(d, entry):
    return [r for r in (ln.rstrip("\n").split("\t") for ln in open(d / "_v3_readback.tsv", encoding="utf-8"))
            if len(r) == 3 and r[1] == entry]


def test_v3_m3a_setup(stub):
    """--mesh m3a: сетка с осью symmetryPlane, запись axis во все поля 0.orig и её чтение обратно, ось выборки x 3e-5 м;
    --init cold на m3a - код 2"""
    env, out = stub
    r = T3._sh(env, out, "--calib", "v3", "--c1", "1.52", "--mesh", "m3a", "--init", "fdab", "--setup-only")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = T3._variant(out, "SandiaD3_kE_C1_1.52_m3a_tdac_EDC05")
    assert v["requested"]["mesh"] == "m3a" and v["mesh"]["cells_expected"] == 25600 == v["mesh"]["cells_checkMesh"]
    assert v["mesh"]["spec"]["axis"] == dict(r0_mm=0.02, patch="symmetryPlane")
    bm = T3._txt(d / "system" / "blockMeshDict")
    assert re.search(r"axis\s*\{\s*type symmetryPlane;", bm) and "mergeType" not in bm
    fields = [f for f in sorted((d / "0.orig").iterdir()) if f.is_file() and re.search(r"(?m)^boundaryField",
                                                                                         f.read_text(errors="replace"))]
    assert len(fields) > 10 and v["mesh"]["axis_bc"]["added"] == [f.name for f in fields]
    for f in fields:
        assert re.search(r"(?m)^\s*axis\s*\{\s*type\s+symmetryPlane;", T3._txt(f)), f.name
    rows = [r for r in _rows(d, "boundaryField.axis.type")]
    assert sorted(r[0] for r in rows) == sorted(f"0.orig/{f.name}" for f in fields) and {r[2] for r in rows} == \
        {"symmetryPlane"}
    assert v["sample"]["centerline_x_m"] == 3e-5
    for f in ("sampleDict", "sampleSandia"):
        assert "start (0.00003 0 0); end (0.00003 0 0.648); nPoints 650;" in (d / "system" / f).read_text()
    ok, checks = D4.applied(dict(v, run=dict(hot_chemistry_dict="on")), "U2")
    assert ok, [c for c in checks if not c["ok"]]
    bad = json.loads(json.dumps(v))
    bad["readback"]["foamDictionary"] = [x for x in bad["readback"]["foamDictionary"]
                                         if not (x["entry"] == "boundaryField.axis.type" and x["file"].endswith("/T"))] \
        + [dict(file="0.orig/T", entry="boundaryField.axis.type", value="empty")]
    ok, checks = D4.applied(dict(bad, run=dict(hot_chemistry_dict="on")), "U2")
    assert not ok and [c["check"] for c in checks if not c["ok"]] == ["0.orig boundaryField.axis.type"]
    r = T3._sh(env, out / "c", "--calib", "v3", "--c1", "1.52", "--mesh", "m3a", "--init", "cold", "--setup-only")
    assert r.returncode == 2 and "m3a" in r.stderr


def test_v3_m3v_setup(stub):
    env, out = stub
    r = T3._sh(env, out, "--calib", "v3", "--c1", "1.52", "--mesh", "m3v", "--init", "fdab", "--setup-only")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = T3._variant(out, "SandiaD3_kE_C1_1.52_m3v_tdac_EDC05")
    assert v["mesh"]["cells_expected"] == 25280 == v["mesh"]["cells_checkMesh"]
    assert "axis_bc" not in v["mesh"] and "centerline_x_m" not in v["sample"] and not (d / "_v3_axis_bc.json").exists()
    assert re.search(r"axis\s*\{\s*type empty;", T3._txt(d / "system" / "blockMeshDict"))
    assert not _rows(d, "boundaryField.axis.type")
    assert "start (0.00001 0 0); end (0.00001 0 0.648);" in (d / "system" / "sampleDict").read_text()
    ok, checks = D4.applied(dict(v, run=dict(hot_chemistry_dict="on")), "U3")
    assert ok, [c for c in checks if not c["ok"]]
    assert not D4.applied(dict(v, run=dict(hot_chemistry_dict="on")), "U2")[0]       # план m3a - не та сетка


def _warn_env(env, n_abs=3, n_janaf=2):
    blk = _warn_FIXTURE(n_abs, n_janaf, ranks=(None,)).rstrip("\n")
    return dict(env, FIXTURE_SOLVER_LINE="    Temperature = 1e-05, 0.0003\n" + blk)


def test_v3_max_co_and_log_bound(stub):
    """--max-co 0.075 --log-bound 1: PIMPLE.maxCo в fvSolution и чтение обратно, хвост имени _mc0.075; журнал - через
    ограничитель (на шаг по одному блоку absorption и janaf, строка сводки, End), итог _bound_log.reactingFoam.json;
    без --log-bound - все блоки, сводки нет; maxCo читается обратно и без ключа (0,15 шаблона); неверные значения - 2"""
    env, out = stub
    wenv = _warn_env(env)
    r = T3._sh(wenv, out, "--calib", "v3", "--c1", "1.52", "--init", "fdab", "--max-co", "0.075", "--log-bound", "1",
               "--diag", "--np", "12", "--hot", "4", "--write", "2", "--keep", "1")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = T3._variant(out, "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05_mc0.075")
    pim = re.search(r"\bPIMPLE\s*\{(.*?)\n\}", T3._txt(d / "system" / "fvSolution"), re.S).group(1)
    assert re.search(r"\bmaxCo\s+0\.075\s*;", pim) and _rows(d, "PIMPLE.maxCo")[0][2] == "0.075"
    assert v["readback"]["maxCo"] == 0.075 and v["requested"]["max_co"] == 0.075 and v["requested"]["log_bound"] == 1
    log = gzip.open(d / "log.reactingFoam.gz", "rt").read()
    steps = len(re.findall(r"(?m)^Time = \d+$", log))
    assert steps == 4 and log.count("using absorptionCoeffs") == steps and log.count("attempt to use janafThermo") \
        == steps
    assert len(re.findall(r"(?m)^\[log_bound\] suppressed time=\d+ absorption=2 janaf=1 kept=2$", log)) == steps
    assert re.search(r"(?m)^End$", log) and log.count("    Temperature = 1e-05, 0.0003") == steps
    st = json.loads((d / "_bound_log.reactingFoam.json").read_text(encoding="utf-8"))
    assert st["kinds"]["absorption"]["dropped"] == 2 * steps and st["raw_fallback"] is None
    assert not (d / "_log_bound_rc").exists()
    ok, checks = D4.applied(v, "U5")
    assert ok, [c for c in checks if not c["ok"]]
    res, _ = D4.digest_case(d, "U5")
    w = res["warnings"]
    assert w["first_iter"] == dict(absorption=5001, janaf=5001) and w["suppressed"] == dict(absorption=8, janaf=4)
    assert w["log_bound_stats"]["kinds"]["janaf"]["dropped"] == 4 and w["log_bound_rc"] is None
    assert res["requested_ok"] is True and res["applied_ok"] is True and res["declared_ok"] is True, \
        res["declared_mismatches"]
    # без ключей: всё как было; maxCo шаблона читается обратно
    r = T3._sh(wenv, out / "n", "--calib", "v3", "--c1", "1.52", "--init", "fdab", "--hot", "2", "--write", "2",
               "--keep", "1")
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = T3._variant(out / "n", "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05")
    log = gzip.open(d / "log.reactingFoam.gz", "rt").read()
    assert log.count("using absorptionCoeffs") == 6 and "[log_bound]" not in log
    assert not (d / "_bound_log.reactingFoam.json").exists() and v["readback"]["maxCo"] == 0.15
    assert v["requested"]["max_co"] is None and v["requested"]["log_bound"] is None
    ok, checks = D4.applied(v, "U5")                        # план U5 - maxCo 0,075, прочитано 0,15 - не применено
    assert not ok and [c["check"] for c in checks if not c["ok"]] == ["readback.maxCo"]
    for bad in (["--max-co", "0"], ["--max-co", "1.5"], ["--max-co", "7.5e-2"], ["--max-co", "x"],
                ["--log-bound", "0"], ["--log-bound", "1.5"], ["--log-bound", "x"]):               # FIXTURE
        r = T3._sh(env, out / "bad", "--calib", "v3", "--c1", "1.52", *bad, "--setup-only")
        assert r.returncode == 2 and bad[0] in r.stderr, (bad, r.stderr[-300:])
    r = T3._sh(env, out / "v2", "--c1", "1.52", "--max-co", "0.075", "--setup-only")
    assert r.returncode == 2


def test_v3_log_bound_filter_failure_keeps_solver_code(stub, tmp_path):
    """сбой ограничителя (копия cfd/ с фильтром, выходящим кодом 3 после всего потока) - код счёта решателя (0), сбой -
    в _log_bound_rc; разбор пишет его в warnings.log_bound_rc"""
    sh = T3._mutated_cfd(tmp_path / "m", [])
    lb = sh.parent / "log_bound.py"
    t = lb.read_text(encoding="utf-8")
    assert t.count("    return run(sys.stdin.buffer, sys.stdout.buffer, a.keep, a.stats)\n") == 1
    lb.write_text(t.replace("    return run(sys.stdin.buffer, sys.stdout.buffer, a.keep, a.stats)\n",
                            "    run(sys.stdin.buffer, sys.stdout.buffer, a.keep, a.stats)\n    return 3   # FIXTURE\n"),
                  encoding="utf-8")
    env, out = stub
    r = T3._sh(_warn_env(env), out, "--calib", "v3", "--c1", "1.52", "--init", "fdab", "--log-bound", "1", "--hot", "2",
               "--write", "2", "--keep", "1", script=sh)
    assert r.returncode == 0, r.stderr[-2000:]
    d, v = T3._variant(out, "SandiaD3_kE_C1_1.52_m3g_tdac_EDC05")
    assert (d / "_log_bound_rc").read_text(encoding="utf-8").split() == ["log.reactingFoam", "3"]
    assert json.loads((d / "_status.json").read_text())["exit_code"] == 0
    res, _ = D4.digest_case(d, "U0")
    assert res["warnings"]["log_bound_rc"] == "log.reactingFoam 3"


def test_chain_v3_max_co_log_bound_dry_run(tmp_path):
    """цепочка передаёт --max-co, --log-bound и сетки m3a, m3v обеим ступеням; неверные значения - код 2"""
    out = tmp_path / "FIXTURE_out"
    base = ["bash", str(T3.CHAIN3), "--turb", "kEpsilon", "--c1", "1.52", "--dry-run", "--out", str(out)]
    r = subprocess.run(base + ["--mesh", "m3a", "--max-co", "0.075", "--log-bound", "1", "--tag", "u5", "--stages",
                               "tdac,tight", "--init", "case:/FIXTURE/a"], capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, r.stderr
    lines = r.stdout.strip().splitlines()
    assert len(lines) == 2 and all("--max-co 0.075" in ln and "--log-bound 1" in ln and "--mesh m3a" in ln
                                   for ln in lines)
    r = subprocess.run(base + ["--mesh", "m3v", "--tag", "u3"], capture_output=True, text=True, timeout=60)
    assert r.returncode == 0 and "--mesh m3v" in r.stdout and "--max-co" not in r.stdout and "--log-bound" not in r.stdout
    for bad in (["--max-co", "0"], ["--max-co", "2"], ["--log-bound", "0"], ["--log-bound", "x"], ["--mesh", "m3q"]):
        r = subprocess.run(base + bad, capture_output=True, text=True, timeout=60)                  # FIXTURE
        assert r.returncode == 2, bad


# ------------------------------------------------------------------------------------------- разбор пробы 4
def _var4_FIXTURE(vid, t0=5000, **over):
    """_variant.json варианта пробы 4 в форме calib_sandiaD.sh: заявленное = план, чтение обратно = применено"""
    c, exp = D4.plan_case(vid), D4.EXPECT[vid]
    cells = M3.spec(c["mesh"])["cells"]
    rows = [dict(file=f"0.orig/{f}", entry="boundaryField.axis.type", value="symmetryPlane") for f in ("T", "U", "p")]
    v = dict(requested=dict(exp, np=c["np"]), times=dict(chemistry_from=t0), run=dict(hot_chemistry_dict=exp["hot_chemistry"]),
             readback=dict(rDeltaTDampingCoeff=exp["rdt_damping"] or 1.0, nOuterCorrectors=exp["n_outer"] or 1,
                           maxCo=exp["max_co"] or 0.15, maxDeltaT=3e-4,
                           foamDictionary=rows if c["mesh"] == "m3a" else []),
             mesh=dict(spec=dict(mesh=c["mesh"]), cells_expected=cells, cells_checkMesh=cells),
             sample=dict(centerline_end_m=0.648, **(dict(centerline_x_m=3e-5) if c["mesh"] == "m3a" else {})))
    for k, x in over.items():
        v[k] = dict(v[k], **x) if isinstance(x, dict) else x
    return v


def _case4_FIXTURE(run, vid, log, code, *, var=None, phase=None, machine_dir=True):
    c = D4.plan_case(vid)
    d = (run / f"calib-sandiaD-v3-probe4-{c['machine'].lower()}" if machine_dir else run) / \
        f"SandiaD3_kE_C1_1.52_{c['mesh']}_tdac_EDC05_{c['tag']}"
    d.mkdir(parents=True)
    ph = phase or ("done" if code in (0, 32) else "hot")
    (d / "_status.json").write_text(json.dumps(dict(case=d.name, phase=ph, exit_code=code)), encoding="utf-8")
    (d / "_variant.json").write_text(json.dumps(var if var is not None else _var4_FIXTURE(vid)), encoding="utf-8")
    with gzip.open(d / "log.reactingFoam.gz", "wt") as fh:
        fh.write(log)
    return d


def _ctl_log_FIXTURE(warn=True):
    """контроль U0 (как R0 пробы 3): bounding, Tmax 3000 K, p0 0,98 на 5136 - строгое G3 и K3 на 5136; после - блоки
    предупреждений через ограничитель"""
    base = T3._log_FIXTURE(5140, bound=(5136,), fatal=5140, tmax={5136: 3000.0}, p0={5136: 0.98}, flow={5136: 2.05e-8})
    return _bound(_inject(base, at=lambda n: n >= 5137))[0] if warn else base


def _frz_log_FIXTURE(collapse=5177):
    """контроль без химии U6 (как R8 пробы 3): строгое G6 на 5064, K4 (p0 0,98) на collapse"""
    return T3._log_FIXTURE(collapse + 1, s_iter=4.8, p0={5064: 0.100097, collapse: 0.98}, dT=-0.3, fatal=collapse + 1)


def _run4_FIXTURE(run, *, u1="survived", machines=("A", "B")):
    """прогон пробы 4: U0 и U6 - контроли; U1 - по аргументу; U4 - на месте (+4), U5 - отложил (+114), U2 - дожил не по
    карману (25 с/итерацию), U3 - раньше контроля; двойники: U7 дожил, U8 на месте, U9 - пережил точку срыва U6 и кончился
    FATAL IO (замечание b: окончание, не срыв)"""
    logs = dict(
        U0=(_ctl_log_FIXTURE(), 30),
        U1=((T3._log_FIXTURE(5320) + "\nEnd\n", 0) if u1 == "survived" else (T3._log_FIXTURE(5141, fatal=5141), 30)),
        U2=(T3._log_FIXTURE(5320, s_iter=25.0) + "\nEnd\n", 0),
        U3=(T3._log_FIXTURE(5050, fatal=5050), 30),
        U4=(T3._log_FIXTURE(5140, fatal=5140), 30),
        U5=(T3._log_FIXTURE(5250, fatal=5250), 30),
        U6=(_frz_log_FIXTURE(), 30),
        U7=(T3._log_FIXTURE(5400, s_iter=4.8, dT=-0.3) + "\nEnd\n", 0),
        U8=(_frz_log_FIXTURE(5180), 30),
        U9=(T3._log_FIXTURE(5240, s_iter=4.8, dT=-0.3) + IO_AFTER_FIXTURE, 30))     # FATAL IO на 5240 - K1io
    for vid, (log, code) in logs.items():
        if D4.CASE[vid]["machine"] in machines:
            _case4_FIXTURE(run, vid, log, code)
    return run


def test_probe4_digest_combined_FIXTURE(tmp_path):
    """сводный разбор (в корне _part.json нет): контроли действительны, чтения против своего контроля, правило волны A -
    первый SURVIVED по ORDER (U1), пара H4, механизм двойников, предупреждения после срыва; вывод - только агрегаты"""
    run = _run4_FIXTURE(tmp_path / "FIXTURE_run")
    for m in ("a", "b"):
        (run / f"calib-sandiaD-v3-probe4-{m}" / "_part.json").write_text(
            json.dumps(dict(probe="v3-probe4", machine=m.upper(), ids=[], codes=[], setup_code=0)), encoding="utf-8")
    out = tmp_path / "FIXTURE_probe4_results.json"
    assert D4.main(["--run-dir", str(run), "--out", str(out)]) == 0
    res = json.loads(out.read_text(encoding="utf-8"))
    v = res["variants"]
    assert res["schema"] == D4.SCHEMA and res["recorded"] == "2026-12-19" and res["missing"] == []
    assert res["machines"]["scope"] == "combined" and res["machines"]["lost"] == [] and res["machines"]["present"] == \
        ["A", "B"] and sorted(res["machines"]["part"]) == ["A", "B"]
    assert all(x["declared_ok"] is True for x in v.values()), {k: x["declared_mismatches"] for k, x in v.items()}
    assert v["U0"]["verdict"] == "COLLAPSE" and v["U0"]["first_collapse"]["iter"] == 5136
    assert v["U0"]["strict"]["first_violation"]["iter"] == 5136
    w0 = v["U0"]["warnings"]
    assert w0["first_iter"]["absorption"] == 5137 and w0["after_collapse"] is True and w0["suppressed"]["absorption"] == 8
    w = res["wave_a_rule4"]
    assert w["control"]["valid"] and w["frozen_control"]["valid"] and w["frozen_control"]["collapse_iter"] == 5177
    rd = {k: x["kind"] for k, x in w["readings"].items()}
    assert rd == dict(U1="survived", U4="same", U5="delayed", U2="survived_costly", U3="earlier", U7="survived",
                      U8="same", U9="past")
    assert w["readings"]["U4"]["delta"] == 4 and w["readings"]["U5"]["delta"] == 114 and w["readings"]["U9"]["n_past"] == 63
    assert v["U9"]["verdict"] == "TERMINATED" and v["U9"]["collapse_marks"] == {"K1io": 1}
    assert w["rule"] == "survived" and w["winner"] == "U1" and w["build_wave_a"] is True
    assert w["fix_args"] == "--rdt-damping 0.2 --n-outer 1" and w["also_survived"] == [] and not w["provisional"]
    assert w["h4_pair"]["face"] == "survived" and w["h4_pair"]["volume"] == "collapse"
    assert w["h4_pair"]["text"] == D4.H4_PAIR[("survived", "collapse")]
    assert w["mechanism_frozen"]["U7"] == dict(twin="U2", kind="survived")
    assert res["acceptance"] == D4.acceptance() and res["partial_rule"] == D4.PARTIAL4
    assert set(res["onset_site_by_variant"]) == {"U0", "U3", "U4", "U5", "U6", "U8"}          # только COLLAPSE
    assert "строк журнала нет" in res["note"] and "FIXTURE_run" not in json.dumps(res["variants"])
    # U1 сорвался на месте: первый SURVIVED по порядку - нет (U2 не по карману) - правило costly, волна A не строится
    run2 = _run4_FIXTURE(tmp_path / "FIXTURE_run2", u1="same")
    w = D4.digest(run2)["wave_a_rule4"]
    assert w["rule"] == "costly" and not w["build_wave_a"] and w["winner"] is None
    assert w["next_probe"] == [f"цена правки U2 ({D4.FIX['U2']}): с/итерацию × np/12 > 20 - понизить"]


def test_probe4_digest_machine_scope_FIXTURE(tmp_path):
    """разбор одной машины (_part.json в корне - как пишет задание перед разбором своей половины): машины B нет - на
    другой машине, не потеря; правило не применяется (partial); сводный разбор с одной машиной - B lost, правило
    предварительно, первым пунктом - повтор половины"""
    run = _run4_FIXTURE(tmp_path / "FIXTURE_run", machines=("A",))
    ma = run / "calib-sandiaD-v3-probe4-a"
    (ma / "_part.json").write_text(json.dumps(dict(probe="v3-probe4", machine="A", ids=["U0", "U1", "U2", "U6", "U7"],
                                                   codes=[30, 0, 0, 30, 0], setup_code=0)), encoding="utf-8")
    r = D4.digest(ma)
    m, w = r["machines"], r["wave_a_rule4"]
    assert m["scope"] == "machine" and m["other_machine"] == ["B"] and m["lost"] == [] and m["missing"] == ["B"]
    assert w["rule"] == "partial" and w["partial"] == ["B"] and not w["build_wave_a"] and w["next_probe"] is None
    assert "U3, U4, U5, U8, U9" in w["reason"] and D4.PARTIAL4["command"] in w["reason"]
    assert w["control"]["valid"] and w["readings"]["U1"]["kind"] == "survived"         # своя половина читается
    r = D4.digest(run)
    m, w = r["machines"], r["wave_a_rule4"]
    assert m["scope"] == "combined" and m["lost"] == ["B"] and m["other_machine"] == []
    assert w["rule"] == "survived" and w["provisional"] and not w["build_wave_a"]
    assert w["next_probe"][0].startswith("повтор потерянной половины пробы 4") and "(машина B)" in w["next_probe"][0]
    assert w["readings"]["U4"]["kind"] == "missing"


def test_probe4_applied_remark_a_FIXTURE():
    """замечание (a) круга 8: применено ли изменение - у каждого варианта; заявленное верно, а прочитанное нет -
    declared_ok False, чтение not_applied (а не survived)"""
    for vid in D4.CASE:
        ok, checks = D4.applied(_var4_FIXTURE(vid), vid)
        assert ok, (vid, [c for c in checks if not c["ok"]])
    assert D4.applied(None, "U1") == (None, [])
    cases = (("U1", dict(readback=dict(rDeltaTDampingCoeff=None)), "readback.rDeltaTDampingCoeff"),
             ("U1", dict(readback=dict(nOuterCorrectors=2)), "readback.nOuterCorrectors"),
             ("U5", dict(readback=dict(maxCo=0.15)), "readback.maxCo"),
             ("U0", dict(readback=dict(maxCo=0.075)), "readback.maxCo"),
             ("U2", dict(mesh=dict(cells_checkMesh=25599)), "mesh.cells_checkMesh"),
             ("U3", dict(mesh=dict(spec=dict(mesh="m3g"))), "mesh.spec.mesh"),
             ("U2", dict(sample=dict(centerline_x_m=1e-5)), "sample.centerline_x_m"),
             ("U2", dict(readback=dict(foamDictionary=[])), "0.orig boundaryField.axis.type"),
             ("U9", dict(run=dict(hot_chemistry_dict="on")), "run.hot_chemistry_dict"),
             ("U4", dict(readback=dict(maxDeltaT=1e-4)), "readback.maxDeltaT"))
    for vid, over, name in cases:
        ok, checks = D4.applied(_var4_FIXTURE(vid, **over), vid)
        assert not ok and [c["check"] for c in checks if not c["ok"]] == [name], (vid, over)
    v = _var4_FIXTURE("U4")
    del v["readback"]["maxCo"]
    assert [c["check"] for c in D4.applied(v, "U4")[1] if not c["ok"]] == ["readback.maxCo"]       # нет записи чтения


def test_probe4_digest_not_applied_FIXTURE(tmp_path):
    """U1 заявлен с демпфированием 0,2, а прочитано 1; U2 заявлен на m3a, а checkMesh насчитал не столько ячеек:
    SURVIVED не засчитывается - not_applied (у U2 заявленное верно - ловит только проверка применённого), правило идёт
    дальше; контроль с неприменённым (maxCo не прочитан) - недействителен, правило control"""
    run = _run4_FIXTURE(tmp_path / "FIXTURE_run")
    (next(run.rglob("*_u1")) / "_variant.json").write_text(
        json.dumps(_var4_FIXTURE("U1", readback=dict(rDeltaTDampingCoeff=1.0))), encoding="utf-8")
    (next(run.rglob("*_u2")) / "_variant.json").write_text(
        json.dumps(_var4_FIXTURE("U2", mesh=dict(cells_checkMesh=25599))), encoding="utf-8")
    r = D4.digest(run)
    u1, u2 = r["variants"]["U1"], r["variants"]["U2"]
    assert u1["requested_ok"] is False and u1["applied_ok"] is False and u1["declared_ok"] is False   # оба способа
    assert any("не применено: readback.rDeltaTDampingCoeff" in x for x in u1["declared_mismatches"])
    assert u2["requested_ok"] is True and u2["applied_ok"] is False and u2["declared_ok"] is False
    assert [x for x in u2["declared_mismatches"]] == ["не применено: mesh.cells_checkMesh - план 25600, прочитано 25599"]
    w = r["wave_a_rule4"]
    assert w["readings"]["U1"]["kind"] == w["readings"]["U2"]["kind"] == "not_applied" and w["rule"] == "none"
    assert w["next_probe"][0] == "сочетание отложивших срыв: --max-co 0.075" and not w["build_wave_a"]
    v = _var4_FIXTURE("U0")
    del v["readback"]["maxCo"]
    (next(run.rglob("*_u0")) / "_variant.json").write_text(json.dumps(v), encoding="utf-8")
    w = D4.digest(run)["wave_a_rule4"]
    assert w["rule"] == "control" and not w["control"]["valid"] and "readback.maxCo" in w["control"]["failure"]
    assert all(x["kind"] == "not_read" for k, x in w["readings"].items() if k in D4.HOT_IDS)
    assert w["readings"]["U7"]["kind"] == "survived"                     # контроль без химии U6 действителен


# ------------------------------------------------------------------------------------------- сбой решателя (внешнее ревью)
# P1: calib_sandiaD.sh - «solve log.reactingFoam || fail 30»; fail выходит сразу, run_record (единственный писатель
# run.hot_chemistry_dict и всего блока run) не идёт, а срыв - ожидаемый исход контроля U0 (5136 ± 3) и большинства
# вариантов; до правки сорвавшийся U0 - applied False только по run.hot_chemistry_dict, контроль недействителен, правило
# control. Чтение словаря химии после проверки chemcheck - в _variant.json до счёта (readback.chemistry_chemcheck).
COLLAPSE_STUB_FIXTURE = r'''#!/usr/bin/env python3
"""FIXTURE reactingFoam: журнал срыва из файла FIXTURE_COLLAPSE_LOG и выход с кодом FIXTURE_COLLAPSE_RC (как после FATAL)"""
import os, sys
sys.stdout.write(open(os.environ["FIXTURE_COLLAPSE_LOG"]).read())
sys.stdout.flush()
sys.exit(int(os.environ.get("FIXTURE_COLLAPSE_RC", "1")))
'''
FD_WRAP_FIXTURE = r'''#!/usr/bin/env python3
"""FIXTURE обёртка foamDictionary (запись chemistry): FIXTURE_CHEM_SET_NOOP - -set файл не меняет; FIXTURE_CHEM_VALUE -
-value печатает это значение (foamDictionary расходится с файлом); FIXTURE_CHEM_VALUE_FAIL - -value падает (код 1);
FIXTURE_BREAK_VARIANT - перед -value портит _variant.json (сбой записи чтения); остальное - заглушка FIXTURE_REAL_FD"""
import os, sys
a = sys.argv[1:]
chem = "-entry" in a and a[a.index("-entry") + 1] == "chemistry"
if chem and "-set" in a and os.environ.get("FIXTURE_CHEM_SET_NOOP"):
    sys.exit(0)
if chem and "-value" in a:
    if os.environ.get("FIXTURE_CHEM_VALUE_FAIL"):
        sys.exit("FOAM FATAL IO ERROR: FIXTURE")
    if os.environ.get("FIXTURE_BREAK_VARIANT"):
        open("_variant.json", "w").write("{FIXTURE")
    if os.environ.get("FIXTURE_CHEM_VALUE"):
        print(os.environ["FIXTURE_CHEM_VALUE"])
        sys.exit(0)
os.execv(os.environ["FIXTURE_REAL_FD"], [os.environ["FIXTURE_REAL_FD"]] + a)
'''


def _fail_env(env, tmp, log=None, rc=1, **fd):
    """заглушки впереди PATH stub: решатель срыва (log - журнал; None - обычная заглушка счёта) и обёртка foamDictionary"""
    b = tmp / "FIXTURE_fail_bin"
    b.mkdir(parents=True)
    real_fd = shutil.which("foamDictionary", path=env["PATH"])
    stubs = [("foamDictionary", FD_WRAP_FIXTURE)] + ([("reactingFoam", COLLAPSE_STUB_FIXTURE)] if log is not None else [])
    for name, src in stubs:
        p = b / name
        p.write_text(src.replace("#!/usr/bin/env python3", "#!" + sys.executable, 1))
        p.chmod(0o755)
    out = dict(env, PATH=f"{b}{os.pathsep}{env['PATH']}", FIXTURE_REAL_FD=real_fd, FIXTURE_COLLAPSE_RC=str(rc), **fd)
    if log is not None:
        (tmp / "FIXTURE_collapse.log").write_text(log)
        out["FIXTURE_COLLAPSE_LOG"] = str(tmp / "FIXTURE_collapse.log")
    return out


def _run_case4_FIXTURE(env, out, vid, *extra):
    """вариант пробы 4 через calib_sandiaD.sh на заглушках: ключи - как у вызова цепочки в задании (--diag, --log-bound 1,
    горячий старт fdab, np, итерации, записи; изменение варианта - CASE.args), имя - как у цепочки"""
    c = D4.plan_case(vid)
    name = f"SandiaD3_kE_C1_1.52_{c['mesh']}_tdac_EDC05_{c['tag']}"
    r = T3._sh(env, out, "--calib", "v3", "--turb", "kEpsilon", "--c1", "1.52", "--mesh", c["mesh"], "--edc", "v2005",
               "--init", "fdab", "--diag", "--log-bound", "1", "--np", c["np"], "--hot", c["hot"], "--write", c["write"],
               "--keep", c["keep"], "--name", name, *c["args"].split(), *extra)
    d = out / name
    st = json.loads((d / "_status.json").read_text(encoding="utf-8"))
    return r, d, st


def _u0_raw_log_FIXTURE():
    """журнал контроля U0 до ограничителя (сырые блоки предупреждений после срыва; ограничитель - настоящий, в сценарии)"""
    return _inject(T3._log_FIXTURE(5140, bound=(5136,), fatal=5140, tmax={5136: 3000.0}, p0={5136: 0.98},
                                   flow={5136: 2.05e-8}), at=lambda n: n >= 5137)


def test_probe4_hot_collapse_reads_chemistry_from_chemcheck_FIXTURE(stub, tmp_path):
    """срыв в фазе hot (решатель - журнал срыва и код 1): calib_sandiaD.sh - код 30, фаза hot, блока run нет; чтение
    словаря химии после chemcheck есть - U0 и двойник без химии U6 применены (источник readback.chemistry_chemcheck),
    оба контроля действительны, чтение сорвавшегося U4 посчитано (same, Δ 4), правило - не control; FATAL IO после
    первой законченной итерации (K1io, U9) - тот же путь (код 30 в фазе hot): применён, TERMINATED, past против U6; без
    чтения chemcheck тот же U0 - не применён только по химии (как до правки); успешный счёт - источник
    run.hot_chemistry_dict"""
    env, out = stub
    logs = dict(U0=_u0_raw_log_FIXTURE(), U6=_frz_log_FIXTURE(), U4=T3._log_FIXTURE(5140, fatal=5140),
                U9=T3._log_FIXTURE(5240, s_iter=4.8, dT=-0.3) + IO_AFTER_FIXTURE)
    verdict = dict(U0="COLLAPSE", U6="COLLAPSE", U4="COLLAPSE", U9="TERMINATED")
    res, var = {}, {}
    for vid, log in logs.items():
        r, d, st = _run_case4_FIXTURE(_fail_env(env, tmp_path / vid, log), out, vid)
        assert r.returncode == 30 and "reactingFoam с химией" in r.stderr, (vid, r.stderr[-500:])
        assert (st["phase"], st["exit_code"]) == ("hot", 30), st
        var[vid] = v = json.loads((d / "_variant.json").read_text(encoding="utf-8"))
        want = D4.EXPECT[vid]["hot_chemistry"]
        assert v.get("run") is None, vid                                         # run_record не шёл
        assert v["readback"]["chemistry_chemcheck"] == {"foamDictionary": want, "file": want}, vid
        assert (d / "_bound_log.reactingFoam.json").exists() and (d / "log.reactingFoam.gz").exists(), vid
        res[vid], _ = D4.digest_case(d, vid)
        x = res[vid]
        assert x["verdict"] == verdict[vid] and x["hot_chemistry"] == want, (vid, x["summary"])
        assert (x["requested_ok"], x["applied_ok"], x["declared_ok"]) == (True, True, True), x["declared_mismatches"]
        hc = [c for c in x["applied_checks"] if c["check"] in D4.CHEM_SOURCES]
        assert hc == [dict(check="readback.chemistry_chemcheck", want=want, got={"foamDictionary": want, "file": want},
                           ok=True, source="readback.chemistry_chemcheck")], hc
    assert res["U0"]["first_collapse"]["iter"] == 5136 and res["U0"]["strict"]["first_violation"]["iter"] == 5136
    assert res["U6"]["first_collapse"]["iter"] == 5177 and res["U6"]["strict"]["first_violation"]["iter"] == 5064
    assert res["U0"]["warnings"]["after_collapse"] is True and res["U0"]["warnings"]["log_bound_stats"] is not None
    ctl, fctl = D4.control(res), D4.control(res, True)
    assert ctl["valid"] and fctl["valid"] and ctl["collapse_iter"] == 5136 and fctl["collapse_iter"] == 5177, (ctl, fctl)
    assert D4.reading(res, "U4") == dict(kind="same", control="U0", delta=4, n_past=None)
    assert res["U9"]["collapse_marks"] == {"K1io": 1}
    assert D4.reading(res, "U9") == dict(kind="past", control="U6", delta=None, n_past=5240 - 5177)
    w = D4.wave_a_rule4(res)
    assert w["rule"] == "none" and w["control"]["valid"] and w["readings"]["U4"]["kind"] == "same"
    # как до правки (чтения chemcheck нет): не применено только по химии, контроль недействителен, правило control
    old = json.loads(json.dumps(var["U0"]))
    del old["readback"]["chemistry_chemcheck"]
    ok, checks = D4.applied(old, "U0")
    assert not ok and [(c["check"], c["source"]) for c in checks if not c["ok"]] == [("run.hot_chemistry_dict", None)]
    # успешный счёт (обычная заглушка решателя): блок run есть - источник он; временного файла записи не остаётся
    r, d, st = _run_case4_FIXTURE(_fail_env(env, tmp_path / "ok"), out / "ok", "U0", "--hot", "4", "--write", "2",
                                  "--keep", "1")
    assert r.returncode == 0 and st["exit_code"] == 0, r.stderr[-1000:]
    v = json.loads((d / "_variant.json").read_text(encoding="utf-8"))
    assert v["run"]["hot_chemistry_dict"] == "on" and v["readback"]["chemistry_chemcheck"] == {"foamDictionary": "on",
                                                                                                "file": "on"}
    assert not list(d.glob("*.tmp"))
    ok, checks = D4.applied(v, "U0")
    assert ok and [c["source"] for c in checks if c["check"] in D4.CHEM_SOURCES] == ["run.hot_chemistry_dict"]


def test_probe4_chemcheck_failure_stays_setup_FIXTURE(stub, tmp_path):
    """проверка словаря химии не прошла - код 30 в фазе chemcheck, SETUP, как было: решатель не запускался, чтения
    chemcheck нет (пишется только после прохождения проверки), контроль недействителен по SETUP; сбой самого чтения
    (foamDictionary -value, код 1) - тоже код 30 проверки, а не выход по set -e с кодом утилиты; сбой записи чтения в
    _variant.json - тоже код 30 в фазе chemcheck (до счёта), а не счёт без чтения"""
    env, out = stub
    for i, (vid, fd, msg) in enumerate((("U0", dict(FIXTURE_CHEM_VALUE="off"), "химия не включилась"),
                                        ("U6", dict(FIXTURE_CHEM_VALUE="on"), "химия не выключилась (--frozen)"),
                                        ("U0", dict(FIXTURE_CHEM_VALUE_FAIL="1"), "химия не включилась"),
                                        ("U0", dict(FIXTURE_BREAK_VARIANT="1"),
                                         "чтение словаря химии не записано в _variant.json"))):
        r, d, st = _run_case4_FIXTURE(_fail_env(env, tmp_path / str(i), _u0_raw_log_FIXTURE(), **fd), out / str(i),
                                      vid)
        assert r.returncode == 30 and msg in r.stderr, (i, r.stderr[-500:])
        assert (st["phase"], st["exit_code"]) == ("chemcheck", 30), (i, st)
        assert not (d / "log.reactingFoam.gz").exists() and not (d / "log.reactingFoam").exists(), i   # счёта не было
        x, _ = D4.digest_case(d, vid)
        assert x["verdict"] == "SETUP" and D4.reading({vid: x}, vid)["kind"] == "not_read", i       # сам себе контроль
        ctl = D4.control({vid: x}, vid == "U6")
        assert not ctl["valid"] and ctl["failure"] == f"{vid} SETUP", (i, ctl)
        if "FIXTURE_BREAK_VARIANT" in fd:
            assert x["applied_ok"] is None and x["declared_ok"] is None, i         # _variant.json испорчен - не читается
            continue
        v = json.loads((d / "_variant.json").read_text(encoding="utf-8"))
        assert "chemistry_chemcheck" not in v["readback"] and v.get("run") is None, i
        assert x["applied_ok"] is False and [c["check"] for c in x["applied_checks"] if not c["ok"]] == \
            ["run.hot_chemistry_dict"], i


def test_probe4_wrong_chemistry_at_chemcheck_fails_applied_FIXTURE(stub, tmp_path):
    """чтение chemcheck не ослабляет проверку до заявленного: значение не по плану, расхождение foamDictionary и файла,
    нет чтения ни после счёта, ни до него - не применено; блок run (после счёта) важнее чтения chemcheck, а
    run.hot_chemistry_dict None - не прочитано (не применено), а не повод взять chemcheck. Сквозной случай: -set chemistry
    не дошёл до файла (в нём off шаблона), foamDictionary читает on - проверка chemcheck прошла, второй способ (файл)
    ловит, решатель сорвался (код 30) - U0 не применён, контроль недействителен"""
    on, off = {"foamDictionary": "on", "file": "on"}, {"foamDictionary": "off", "file": "off"}
    cases = (("U0", None, on, True, "readback.chemistry_chemcheck"),
             ("U0", None, off, False, "readback.chemistry_chemcheck"),
             ("U0", None, {"foamDictionary": "on", "file": "off"}, False, "readback.chemistry_chemcheck"),
             ("U0", None, {"foamDictionary": "on", "file": None}, False, "readback.chemistry_chemcheck"),
             ("U0", None, {"foamDictionary": "off", "file": "on"}, False, "readback.chemistry_chemcheck"),
             ("U6", None, off, True, "readback.chemistry_chemcheck"),
             ("U6", None, on, False, "readback.chemistry_chemcheck"),
             ("U9", None, on, False, "readback.chemistry_chemcheck"),
             ("U0", None, None, False, None),                       # нет ни run, ни chemcheck; заявлено on - не важно
             ("U0", dict(hot_chemistry_dict="on"), None, True, "run.hot_chemistry_dict"),
             ("U0", dict(hot_chemistry_dict="off"), on, False, "run.hot_chemistry_dict"),
             ("U0", dict(hot_chemistry_dict=None), on, False, "run.hot_chemistry_dict"),
             ("U6", dict(hot_chemistry_dict="off"), on, True, "run.hot_chemistry_dict"),
             ("U0", dict(kept_times=[5004.0]), on, True, "readback.chemistry_chemcheck"))   # run без ключа - chemcheck
    for vid, run, cc, ok_want, src in cases:
        v = _var4_FIXTURE(vid)
        v["run"] = run
        if cc is not None:
            v["readback"]["chemistry_chemcheck"] = cc
        assert v["requested"]["hot_chemistry"] == D4.EXPECT[vid]["hot_chemistry"]
        ok, checks = D4.applied(v, vid)
        hc = [c for c in checks if c["check"] in D4.CHEM_SOURCES]
        assert ok is ok_want and len(hc) == 1 and hc[0]["source"] == src and hc[0]["ok"] is ok_want, (vid, run, cc, hc)
        assert hc[0]["check"] == (src or "run.hot_chemistry_dict") and hc[0]["want"] == D4.EXPECT[vid]["hot_chemistry"]
        assert [c["check"] for c in checks if not c["ok"]] == ([] if ok_want else [hc[0]["check"]]), (vid, run, cc)
    # признак «без химии» разбора (ворота G5) - D.hot_chemistry (sandiaD_probe_digest.py, общий с пробой 3, закреплён
    # test_probe3_stream) не менялся: после счёта, иначе заявленное; на пути сбоя после chemcheck заявленное равно
    # прочитанному foamDictionary (проверка кода 30), сквозной тест сорвавшихся U0/U6/U4/U9 это сверяет (hot_chemistry)
    assert D.hot_chemistry(dict(requested=dict(hot_chemistry="off"), readback=dict(chemistry_chemcheck=off)), "Q0") == "off"
    # сквозной: файл off (шаблон, -set не дошёл), foamDictionary - on
    env, out = stub
    r, d, st = _run_case4_FIXTURE(_fail_env(env, tmp_path / "e2e", _u0_raw_log_FIXTURE(), FIXTURE_CHEM_SET_NOOP="1",
                                            FIXTURE_CHEM_VALUE="on"), out, "U0")
    assert r.returncode == 30 and (st["phase"], st["exit_code"]) == ("hot", 30), (r.stderr[-500:], st)
    assert re.search(r"(?m)^\s*chemistry\s+off\s*;", T3._txt(d / "constant" / "chemistryProperties"))
    v = json.loads((d / "_variant.json").read_text(encoding="utf-8"))
    assert v["readback"]["chemistry_chemcheck"] == {"foamDictionary": "on", "file": "off"} and v.get("run") is None
    x, _ = D4.digest_case(d, "U0")
    assert x["verdict"] == "COLLAPSE" and x["applied_ok"] is False and x["declared_ok"] is False
    assert x["declared_mismatches"] == ["не применено: readback.chemistry_chemcheck - план 'on', прочитано "
                                        "{'foamDictionary': 'on', 'file': 'off'}"]
    assert not D4.control({"U0": x})["valid"]


def test_chemistry_readback_regex_on_fdab_dict():
    """второй способ чтения химии (файл словаря без комментариев //) - одно выражение в run_record и chem_readback
    calib_sandiaD.sh; на словаре кейса fdab из репозитория (запись OpenFOAM v2512: ключ с выравниванием пробелами,
    шапка в комментарии /* */) - off, после замены значения - on; в подсловаре chemistryType ключа chemistry нет"""
    sh = T3.SH.read_text(encoding="utf-8")
    lit = r're.search(r"(?m)^\s*chemistry\s+(on|off)\s*;", re.sub(r"//[^\n]*", "", open(cp).read()))'
    assert sh.count(lit) == 2
    real = (T3.TUTORIAL / "constant" / "chemistryProperties").read_text(encoding="utf-8")
    rx = re.compile(r"(?m)^\s*chemistry\s+(on|off)\s*;")
    assert "chemistry       off;" in real and len(rx.findall(re.sub(r"//[^\n]*", "", real))) == 1
    assert rx.search(re.sub(r"//[^\n]*", "", real)).group(1) == "off"
    on = real.replace("chemistry       off;", "chemistry       on;")
    assert rx.search(re.sub(r"//[^\n]*", "", on)).group(1) == "on"
    assert rx.search(re.sub(r"//[^\n]*", "", "// chemistry on;\n" + real)).group(1) == "off"     # комментарий не читается


IO_AFTER_FIXTURE = ("[3] --> FOAM FATAL IO ERROR: (openfoam-2512)\n[3] Cannot find patchField entry for FIXTURE\n"
                    "[3] \n[3]     file: FIXTURE/0.orig/T at line 1.\n[3] \nFOAM parallel run exiting\n")


def test_probe4_fatal_io_after_first_iteration_remark_b_FIXTURE():
    """замечание (b) круга 8: FATAL IO после законченной итерации - K1io (не числовой): TERMINATED, а не COLLAPSE;
    при числовом признаке (K4 раньше) - COLLAPSE по нему; разбор пробы 3 (io_rule по умолчанию False) - как раньше K1"""
    st30 = {"exit_code": 30, "phase": "hot"}
    var = _var4_FIXTURE("U1")
    log = T3._log_FIXTURE(5200) + IO_AFTER_FIXTURE
    kw = dict(cdef=dict(D4.CASE["U1"], cold=None), expect=D4.EXPECT["U1"])
    r4 = D3.evaluate(log.splitlines(), "log", st30, var, "U1", **kw, io_rule=True)
    assert r4["verdict"] == "TERMINATED" and r4["collapse_marks"] == {"K1io": 1} and r4["first_collapse"]["mark"] == "K1io"
    assert "FATAL IO после первой законченной итерации" in r4["first_collapse"]["detail"]
    r3 = D3.evaluate(log.splitlines(), "log", st30, var, "U1", **kw)
    assert r3["verdict"] == "COLLAPSE" and r3["first_collapse"]["mark"] == "K1"
    r = D3.evaluate((T3._log_FIXTURE(5100, p0={5090: 0.98}) + IO_AFTER_FIXTURE).splitlines(), "log", st30, var, "U1",
                    **kw, io_rule=True)
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == "K4" and r["first_collapse"]["iter"] == 5090
    r = D3.evaluate(T3._log_FIXTURE(5100, fatal=5100).splitlines(), "log", st30, var, "U1", **kw, io_rule=True)
    assert r["verdict"] == "COLLAPSE" and r["first_collapse"]["mark"] == "K1"         # FOAM FATAL ERROR - K1, как было
    rd = D4.reading(dict(U0=_res_ctl(), U1=dict(r4, declared_ok=True)), "U1")
    assert rd["kind"] == "past" and rd["n_past"] == 5200 - 5136


def _res_ctl(collapse=5136, fv=5136, verdict="COLLAPSE", ok=True):
    return dict(verdict=verdict, strict=dict(verdict="FAIL", first_violation=dict(iter=fv)),
                first_collapse=dict(mark="K3", iter=collapse), declared_ok=ok, declared_mismatches=[])


def test_probe4_onset_10mm_boundary_remark_c():
    """замечание (c) круга 8: граница |dz| ≤ 10 мм включительно - 9,9 и 10,0 мм - мода, 10,1 мм - нет; в пробе 3 без
    допуска 10,0 мм, записанные как 0,26 - 0,25, выпадали из моды (0,010000000000000009 > 0,01); середина пары - у
    контроля U0, если своей серии у варианта нет"""
    pair, fc = 0.25, 5140
    ctl = dict(_res_ctl(), axis_mode=dict(hot={"min(p)": dict(axis_present=True, axis_z_mean=pair)}))
    got = {}
    for z in (0.2599, 0.26, 0.2601):
        u4 = dict(verdict="COLLAPSE", first_collapse=dict(mark="K3", iter=fc), axis_mode=dict(hot={}),
                  diag_trace_before_collapse=T3._trace_FIXTURE(fc, {fc - 3: {"min(p)": (2.07e-4, z, 99000.0)}}))
        res = dict(U0=ctl, U4=u4)
        s4 = D3.onset_site(res, "U4", ctl="U0", dz_tol=D4.ONSET4["dz_tol"])
        s3 = D3.onset_site(res, "U4", ctl="U0")
        got[z] = (s4["site"], s3["site"])
        assert list(s4["departed"]) == ["min(p)"] and s4["departed"]["min(p)"]["pair_src"] == "U0"
        assert s4["departed"]["min(p)"]["pair_z"] == pair and s4["iter"] == fc - 3
    assert got == {0.2599: ("mode_cells", "mode_cells"), 0.26: ("mode_cells", "other"), 0.2601: ("other", "other")}
    assert 0.26 - pair > D3.ONSET["mode_dz_m"] and D4.ONSET4["dz_tol"] == 1e-9


def test_probe4_readings_and_rule_order():
    """чтения: границы ±50 (Δ = 50 - same, 51 - delayed, -51 - earlier), past 50 и 49; порядок правила - U1, U4, U5,
    U2, U3: первый SURVIVED по порядку побеждает, остальные - also_survived; ничего - сочетание отложивших и H6/T1"""
    def rr(kind):
        return dict(_res_ctl(collapse=5136 + kind, fv=5000)) if isinstance(kind, int) else kind
    base = dict(U0=_res_ctl(), U6=dict(_res_ctl(collapse=5177, fv=5064)))
    for d, k in ((50, "same"), (51, "delayed"), (-50, "same"), (-51, "earlier")):
        assert D4.reading(dict(base, U4=rr(d)), "U4")["kind"] == k, d
    for last, k in ((5186, "past"), (5185, "no_reading")):
        x = dict(verdict="SHORT", last_done_iter=last, declared_ok=True)
        assert D4.reading(dict(base, U5=x), "U5")["kind"] == k, last
    surv = dict(verdict="SURVIVED", affordable=True, declared_ok=True)
    # цена: True - survived, False - survived_costly, нет замера (None) - survived_unpriced; у двойников без химии
    # цена не судится - survived при любом значении
    for aff, k in ((True, "survived"), (False, "survived_costly"), (None, "survived_unpriced")):
        assert D4.reading(dict(base, U1=dict(surv, affordable=aff)), "U1")["kind"] == k, aff
        assert D4.reading(dict(base, U9=dict(surv, affordable=aff)), "U9")["kind"] == "survived", aff
    for aff in (False, None):
        w = D4.wave_a_rule4(dict(base, U1=dict(surv, affordable=aff), U4=rr(0), U5=rr(0), U2=rr(0), U3=rr(0)))
        assert w["rule"] == "costly" and not w["build_wave_a"] and w["winner"] is None, aff
        assert w["next_probe"][0].startswith("цена правки U1") and \
            w["next_probe"][0].endswith("понизить" if aff is False else "замерить"), aff
    assert D4.h4_pair(dict(U2=dict(kind="survived_unpriced"), U3=dict(kind="same")))["face"] == "survived"
    res = dict(base, U1=rr(0), U4=rr(0), U5=dict(surv), U2=dict(surv), U3=rr(60))
    w = D4.wave_a_rule4(res)
    assert w["winner"] == "U5" and w["also_survived"] == ["U2"] and w["fix_args"] == "--max-co 0.075"
    assert w["deviation"] == D4.DEVIATION["U5"] and w["build_wave_a"]
    res = dict(base, U1=rr(0), U4=rr(80), U5=rr(0), U2=rr(0), U3=rr(0))
    w = D4.wave_a_rule4(res)
    assert w["rule"] == "none" and w["next_probe"][0] == "сочетание отложивших срыв: --rdt-damping 0.1 --n-outer 1"
    assert any(x.startswith("H6") for x in w["next_probe"]) and any(x.startswith("T1") for x in w["next_probe"])
    assert D4.ORDER == ("U1", "U4", "U5", "U2", "U3") and set(D4.ORDER) == set(D4.HOT_IDS) == set(D4.FIX)
    # контроль: 5136 ± 3 включительно; вне - недействителен
    for fv, ok in ((5133, True), (5139, True), (5132, False), (5140, False)):
        assert D4.control(dict(U0=_res_ctl(fv=fv)))["valid"] is ok, fv
    assert not D4.control(dict(U0=_res_ctl(ok=None)))["valid"] and not D4.control({})["valid"]
    for fv, ok in ((5061, True), (5067, True), (5060, False)):
        assert D4.control(dict(U6=_res_ctl(fv=fv)), True)["valid"] is ok, fv


def test_probe4_plan_from_probe3():
    """перечень пробы 4 по итогу пробы 3 (2810): правило 6 - строятся DAMP_ONLY, H4 грань и объём, H5 тесное (R11
    COLLAPSE при declared_ok True); повтор R11 и R1 - не нужны; полный холодный старт - не построен (код продолжения,
    длина 11,4-28,7 ч против потолка 12 ч - оценка); разделение шва и выхода - нет (R3 COLLAPSE); разбор флагов R1 - по
    агрегатам"""
    if not P3.exists():
        pytest.skip("нет итога пробы 3")
    p3 = D4.load_probe3()
    plan = {x["item"]: x for x in D4.plan_from_probe3(p3)}
    st = {k: x["status"] for k, x in plan.items()}
    assert st == dict(PROBE4_REPEAT_HALF="not_applicable", PROBE4_R1_FLAGS="analysis", PROBE4_H5_DAMP_ONLY="build",
                      PROBE4_H4_FACE="build", PROBE4_H4_VOLUME="build", PROBE4_H5_TIGHT="build",
                      PROBE4_H5_REPEAT="not_applicable", PROBE4_R1_REPEAT="not_applicable",
                      PROBE4_COLD_LONGER="pending", PROBE4_SEAM_OUTLET="not_applicable", PROBE4_H6_T1="pending")
    built = sorted({v for x in plan.values() for v in x["variants"]} | {"U0", "U6"}, key=lambda k: int(k[1:]))
    assert built == [c["id"] for c in D4.CASES]
    cl = D4.cold_longer_length(p3)
    assert cl["iterations_left"] == dict(low=4347, high=10963) and cl["hours"] == dict(low=11.4, high=28.7)
    assert cl["fits_one_job"] is False and cl["np"] == 44
    f = D4.r1_flags_review(p3)
    assert f["verdict"] == "DOUBT" and f["listed_run_starts_gap"] == [277, 283, 115, 282]
    assert f["listed_runs_first_50"][0] == [5760, 5765] and f["persistence"]["longest_run"] == 54
    # мутация входа: R3 SURVIVED - разделение шва и выхода снова в работе; R11 SHORT - повтор R11 вместо тесного
    p = json.loads(json.dumps(p3))
    p["variants"]["R3"]["verdict"] = "SURVIVED"
    p["wave_a_rule3"]["r11_verdict"] = "SHORT"
    st = {x["item"]: x["status"] for x in D4.plan_from_probe3(p)}
    assert st["PROBE4_SEAM_OUTLET"] == "pending" and st["PROBE4_H5_TIGHT"] == "not_applicable"
    assert st["PROBE4_H5_REPEAT"] == "build"


def test_probe4_acceptance_recorded_before_run():
    """правила записаны до прогона: дата, тексты трёх замечаний, правило волны A и разбор одной машины - в
    acceptance(); копия в jobs_calib_v3_probe4.json совпадает"""
    acc = D4.acceptance()
    assert acc[0].startswith("записано до прогона 2026-12-19") and D4.IO_RULE["text"] in acc[1]
    assert D4.APPLIED["text"] in acc[2] and D4.DECISION["text"] in acc and D4.ONSET4["text"] in acc
    p = HERE / "jobs_calib_v3_probe4.json"
    if p.exists():
        assert json.loads(p.read_text(encoding="utf-8"))["acceptance"] == acc


# ------------------------------------------------------------------------------------------- файл задач
def test_jobs_calib_v3_probe4_file():
    """jobs_calib_v3_probe4.json: раннер его читает, plan_check код 0 по цене 0,748, две машины по 210 мин, ядер ≤ 64,
    задачи - те же, что собирает код (make_jobs_l123.pkg_calib_v3_probe4 по итогу пробы 3), у каждого варианта - свой
    вызов цепочки, тег и --log-bound 1; суммы кода - текущие (первая строка container_setup их сверяет); user-data
    помещается"""
    p = HERE / "jobs_calib_v3_probe4.json"
    if not p.exists():
        pytest.skip("jobs_calib_v3_probe4.json ещё не собран (make_jobs_l123.py --only calib_v3_probe4)")
    sys.path.insert(0, str(HERE.parent / "platform" / "aws"))
    try:
        import runner
    except ImportError as e:                 # offline plan раннера импортирует botocore
        pytest.skip(f"раннер не импортируется: {e}")
    import make_jobs_l123 as MJ
    jobs = runner.load_jobs(str(p))
    d = json.loads(p.read_text(encoding="utf-8"))
    assert [j.name for j in jobs] == ["calib-sandiaD-v3-probe4-a", "calib-sandiaD-v3-probe4-b"]
    assert all(j.max_min == 210 for j in jobs) and d["defaults"]["instance_type"] == "c7a.16xlarge"
    assert d["plan_check"]["exit_code"] == 0 and d["plan_check"]["forecast_usd"] is not None
    assert "--assume-price 0.748" in d["plan_check"]["command"]
    assert d["estimate"]["cores"]["per_machine"] == {"A": 41, "B": 40} and max(
        d["estimate"]["cores"]["per_machine"].values()) <= MJ.VCPU
    assert all(c["fits"]["planning"] for c in d["estimate"]["cases"]) and d["estimate"]["fits_all"]["planning"]
    fresh = MJ.pkg_calib_v3_probe4()
    assert [j["command"] for j in d["jobs"]] == [j["command"] for j in fresh["jobs"]]
    assert d["estimate"]["cases"] == json.loads(json.dumps(fresh["estimate"]["cases"]))
    for f, sha in d["estimate"]["pinned_code"].items():
        assert MJ.sha256_file(os.path.join(MJ.REPO, f)) == sha, f
    assert d["defaults"]["container_setup"][0] == MJ.probe4_check_cmd(d["estimate"]["pinned_code"])
    for c in D4.CASES:
        cmd = d["jobs"][0 if c["machine"] == "A" else 1]["command"]
        ln = [x for x in cmd.splitlines() if f"--tag {c['tag']} " in x]
        assert len(ln) == 1 and f"--np {c['np']} " in ln[0] and "--log-bound 1 " in ln[0], c["id"]
        assert (c["args"] in ln[0]) and (f"--mesh {c.get('mesh', 'm3g')} " in ln[0]), c["id"]
    for j in jobs:                           # длинная запись: третья попытка, длинное имя ветки (FIXTURE)
        ud = runner.build_userdata(j, run_id="20261219T000000Z-fx01", attempt=3, repo=runner.DEFAULT_REPO,
                                   branch="agent/gtu-probe4-calibration-FIXTURE", bucket="fixture-bucket-000000000000",
                                   key_prefix=f"FIXTURE/gtu/20261219T000000Z-fx01/{j.name}_attempt3",
                                   az="us-east-1c", az_cheapest="us-east-1c", itype="c7a.16xlarge")
        assert len(ud.encode("utf-8")) <= runner.USERDATA_LIMIT
    a = d["jobs"][0]["command"]
    assert "setup_N_m3a" in a and "setup_N_maxco" in a and "probe4_results_A.json" in a and '"$GTU_OUT/_part.json"' in a
    assert d["defaults"]["container"] == MJ.IMG_PROBE3
