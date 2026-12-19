"""Разбор пробы 3 потоком (sandiaD_probe3_digest.py, «Память»; README камеры, «Проба 3»): после прогона 2810 разбор
падал по памяти (код 137) - read_log собирал список всех строк журнала, а у m3t машины B их 128,7 млн (6,45 ГБ без
сжатия; замер сессии AWS, журналов в репозитории нет). Теперь журнал идёт потоком (LogLines, один проход scan_log).

Что проверяется:
- равенство: вывод нового разбора = вывод разбора коммита df41972 (main; код итога пробы 3, равен cebfcde - чтения кругов 6-8 записаны до прогона) байт в байт,
  кроме нового ключа log_stats и code.sha256 своего файла: на каталогах и журналах, которые строят тесты test_calib_v3.py
  (их построители и сами тесты - с перехватом вызовов), и на придуманных журналах (FIXTURE/SYNTHETIC): gz и без сжатия,
  CRLF и одиночный CR, байты не UTF-8, последняя строка без перевода, пустой журнал и нет журнала, FATAL до первой строки
  Time и посреди счёта, FOAM FATAL IO ERROR, printStack, End, сигнал, MPI_ABORT, bounding k/epsilon, popeCorrection (и
  nan), сотни строк решателя между строками Time, границы окон (200 последних строк, 50 у End, 20 после FATAL); разбор -
  по каталогу прогона, по каталогу машины A, машины B, и --probe-locations; плюс настоящие журналы v2512 из calib_aws;
- поток: read_log даёт не список, а LogLines (повторный проход - те же строки; длины, индекса, истинности нет),
  все потребители принимают его и дают то же, что по списку; пик памяти прохода - малая доля памяти списка строк.
Старый разбор - git show df41972 (нет git или коммита - skip). Замер памяти на 5 и 20 млн строк -
python3 test_probe3_stream.py bench <каталог> <строк> <строк на шаг> [<каталог старого разбора>].
"""
from __future__ import annotations

import copy
import gzip
import hashlib
import importlib.util
import inspect
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE / "cfd")]
import sandiaD_probe_digest as D  # noqa: E402
import sandiaD_probe3_digest as D3  # noqa: E402

# база сравнения - df41972 (main, PR #62): этот разбор дал probe3_results.json (code.sha256 d588fc60...); его равенство
# разбору cebfcde (круг 8, до правки памяти) доказано тем же тестом до слияния. cebfcde живёт только в ветке PR #62 -
# в истории main его нет, поэтому опора на него молча превратилась бы в skip.
OLD_COMMIT = "df41972"
OLD_SHA256 = "d588fc60be4c555018674e9b9d423756217c969fb4b164f0eece793323ec2216"
REPO = HERE.parents[2]
F3, FD = "sandiaD_probe3_digest.py", "sandiaD_probe_digest.py"
REAL = HERE / "calib_aws" / "probe_v2_20261204T075044Z-4343"
REAL_LOG = REAL / "SandiaD_C1_1.52_m1_tdac_EDC" / "log.reactingFoam.gz"
SOLVER_FIXTURE = "DILUPBiCGStab:  Solving for Ux, Initial residual = 0.0012, Final residual = 1e-06, No Iterations 2"
PAD_FIXTURE = ("DILUPBiCGStab:  Solving for CH4, Initial residual = 4.27455072e-06, Final residual = 3.175458542e-09, "
               "No Iterations 1",
               "[7] --> FOAM Warning : SYNTHETIC repeated message in cell 12345",
               "time step continuity errors : sum local = 2.152115137e-07, global = -6.767853258e-08, cumulative = "
               "-0.0003569147746")
DIAG_FIXTURE = ("fieldMinMax v3minmax write:", "    min(T) = 291 in cell 1 at location (0.05 0 0.001) on processor 0",
                "    max(T) = 2040 in cell 9 at location (0.012 0 0.25) on processor 4",
                "    max(mag(U)) = 55 in cell 2 at location (0.0001 0 0.0003) on processor 0",
                "    min(p) = 99800 in cell 7 at location (0.0036 0 0.002) on processor 0")


def _t3():
    import test_calib_v3 as T3
    return T3


# ------------------------------------------------------------------------------------------- старый разбор (cebfcde)
def _old_files(dst: Path) -> Path:
    dst.mkdir(parents=True, exist_ok=True)
    for f in (F3, FD):
        p = subprocess.run(["git", "-C", str(REPO), "show", f"{OLD_COMMIT}:routes/gtu/combustor/{f}"], capture_output=True,
                           timeout=60)
        if p.returncode != 0:
            pytest.skip(f"нет git или коммита {OLD_COMMIT}: старый разбор не достать")
        (dst / f).write_bytes(p.stdout)
    assert hashlib.sha256((dst / F3).read_bytes()).hexdigest() == OLD_SHA256, "база сравнения - не код пробы 3"
    # модуль D (sandiaD_probe_digest.py) не менялся: старый разбор в процессе берёт тот же импорт
    assert (dst / FD).read_bytes() == (HERE / FD).read_bytes()
    return dst


@pytest.fixture(scope="module")
def old_dir(tmp_path_factory):
    return _old_files(tmp_path_factory.mktemp("FIXTURE_old") / OLD_COMMIT)


@pytest.fixture(scope="module")
def old(old_dir):
    spec = importlib.util.spec_from_file_location("sandiaD_probe3_digest_" + OLD_COMMIT, old_dir / F3)
    m = importlib.util.module_from_spec(spec)
    saved = list(sys.path)
    try:
        spec.loader.exec_module(m)
    finally:
        sys.path[:] = saved
    assert m.D is D
    return m


def _dump(x) -> bytes:
    return (json.dumps(x, ensure_ascii=False, indent=1) + "\n").encode("utf-8")


def same_output(jo: bytes, jn: bytes, label: str = "") -> dict:
    """вывод нового разбора jn = старого jo байт в байт после подстановки code.sha256 своего файла; log_stats - у базы
    без него снимается, у базы с ним совпадает; -> log_stats нового"""
    o, n = json.loads(jo), json.loads(jn)
    assert _dump(o) == jo, label                    # разбор и запись без потерь: сравнение ниже - байт в байт
    assert list(n)[-1] == "log_stats", label
    if "log_stats" in o:            # база df41972 уже читает потоком: log_stats есть у обоих и совпадает
        assert list(o)[-1] == "log_stats" and n["log_stats"] == o["log_stats"], label
        stats = n["log_stats"]
    else:                           # база до правки памяти (cebfcde): log_stats - только у нового
        stats = n.pop("log_stats")
    assert n["code"][FD] == o["code"][FD], label
    assert n["code"][F3]["sha256"] != o["code"][F3]["sha256"], label
    n["code"][F3]["sha256"] = o["code"][F3]["sha256"]
    assert _dump(n) == jo, label
    return stats


def _run(script: Path, args: list, timeout: int = 240):
    return subprocess.run([sys.executable, str(script)] + [str(a) for a in args], capture_output=True, timeout=timeout)


def compare_run(old_dir: Path, run: Path, out: Path, label: str) -> list:
    """старый и новый разбор каталога run, каталога машины A и машины B (если есть): код, stdout, вывод -> log_stats"""
    out.mkdir(parents=True, exist_ok=True)
    stats = []
    for sub in ("", "calib-sandiaD-v3-probe3-a", "calib-sandiaD-v3-probe3-b"):
        rd = run / sub if sub else run
        if not rd.is_dir():
            continue
        res = {}
        for k, script in (("old", old_dir / F3), ("new", HERE / F3)):
            o = out / f"FIXTURE_{label}_{sub or 'all'}_{k}.json"
            p = _run(script, ["--run-dir", rd, "--out", o])
            res[k] = (p.returncode, p.stdout, o.read_bytes() if o.exists() else None, p.stderr)
        (rco, so, jo, eo), (rcn, sn, jn, en) = res["old"], res["new"]
        assert (rcn, sn) == (rco, so), (label, sub, eo[-3000:], en[-3000:])
        assert (jo is None) == (jn is None), (label, sub)
        if jo is not None:
            stats.append(same_output(jo, jn, f"{label}/{sub}"))
    return stats


# ------------------------------------------------------------------------------------------- придуманные журналы
def _pad_FIXTURE(log: str, n: int, line: str = SOLVER_FIXTURE) -> str:
    """после каждой строки «Time = N» - n строк решателя (журнал, раздутый между строками Time)"""
    return re.sub(r"(?m)^(Time = \d+)$", lambda m: m.group(1) + ("\n" + line) * n, log)


def _raw_FIXTURE(text: str, *, crlf=False, bad=False, cr=False, no_final_nl=False) -> bytes:
    """текст журнала -> байты: crlf - концы CRLF; bad - байты не UTF-8 в строках решателя и в строке Time; cr - одиночный
    CR внутри строки (универсальные концы - разрыв строки); no_final_nl - последняя строка без перевода"""
    b = text.encode("utf-8")
    if bad:
        b = b.replace(b"diagonal:", b"diag\xff\xfeonal:", 5).replace(b"Starting time loop", b"Starting \xc3time loop")
        b = b.replace(b"\nTime = 5003\n", b"\nTime = 5003\xff\n", 1)
    if cr:
        b = b.replace(b"No Iterations 0\n", b"No Iter\rations 0\n", 7)
    if crlf:
        b = b.replace(b"\n", b"\r\n")
    if no_final_nl:
        b = b.rstrip(b"\r\n")
    return b


def _put_FIXTURE(d: Path, name: str, raw: bytes | None, gz: bool = True):
    """журнал name кейса d: raw байты (gz - сжатый .gz), None - журнала нет"""
    for f in (name, name + ".gz"):
        if (d / f).exists():
            (d / f).unlink()
    if raw is None:
        return
    if gz:
        with gzip.open(d / (name + ".gz"), "wb") as fh:
            fh.write(raw)
    else:
        (d / name).write_bytes(raw)


def _case_FIXTURE(run: Path, vid: str, hot: bytes | None, code: int, *, gz=True, cold: bytes | None = None, cold_gz=True,
                  **kw) -> Path:
    d = _t3()._case3_FIXTURE(run, vid, "", code, **kw)
    _put_FIXTURE(d, "log.reactingFoam", hot, gz)
    if cold is not None:
        _put_FIXTURE(d, "log.reactingFoam.cold", cold, cold_gz)
    return d


def _tail_FIXTURE(marker: str, pos: int, filler: str = SOLVER_FIXTURE) -> str:
    """строка marker - pos-я с конца журнала (pos - 1 строк filler после неё)"""
    return marker + "\n" + (filler + "\n") * (pos - 1)


def _fatal_block_FIXTURE(pos_pope: int, *, rank: int = 0, empties: int = 5) -> str:
    """FOAM FATAL ERROR, затем empties пустых строк ранга, строка сообщения и строка о поправке Pope на месте pos_pope
    после строки FATAL (окно fatal_scan - 20 строк после неё)"""
    L = [f"[{rank}] --> FOAM FATAL ERROR: (openfoam-2512)"] + [f"[{rank}] "] * empties
    L.append(f"[{rank}] SYNTHETIC message at /opt/FIXTURE/case/processor0/system/fvSolution/PIMPLE here")
    while len(L) < pos_pope:
        L.append(f"[{rank}]     From SYNTHETIC::function()")
    L.append(f"[{rank}] codedFvSource popeCorrection SYNTHETIC")
    return "\n".join(L) + "\n" + "FOAM parallel run exiting\n"


def _edge_runs_FIXTURE(root: Path) -> list:
    """два каталога прогона (все варианты обеих машин) с краевыми журналами и третий - с настоящими журналами v2512"""
    T3 = _t3()
    L, L3 = T3._log_FIXTURE, T3._log3_FIXTURE
    runs = []
    # --- прогон 1
    r = root / "FIXTURE_edge1"
    _case_FIXTURE(r, "R0", _raw_FIXTURE(_pad_FIXTURE(L(5137, bound=(5136,), fatal=5137, tmax={5136: 3000.0},
                                                       p0={5136: 0.98}, flow={5136: 2.05e-8}), 40), crlf=True, bad=True), 30)
    cold1 = (L3(0, 30, s_iter=0.3, T0=1880.0, dT=0.0, bound=(25,)) + _fatal_block_FIXTURE(20)
             + _tail_FIXTURE("End", 50))
    hot1 = _pad_FIXTURE(L3(5300, 6000, s_iter=4.0, bound=(5350, 5700, 5701), tmax={5400: 1900.0}), 3,
                        "[2] bounding epsilon, min: -3.5e+06 max: 1e+07 average: 2.5")
    _case_FIXTURE(r, "R1", _raw_FIXTURE(hot1, no_final_nl=True), 0, gz=False, cold=_raw_FIXTURE(cold1, cr=True), t0=5300,
                  cold_iters=5300)
    _case_FIXTURE(r, "R3", _raw_FIXTURE(_pad_FIXTURE(L(5400, p0={5100: 0.2}), 300) + "End\n", no_final_nl=True), 0,
                  gz=False)
    _case_FIXTURE(r, "R4", _raw_FIXTURE(T3.IO_FATAL_FIXTURE), 30)
    _case_FIXTURE(r, "R5", _raw_FIXTURE(L(5300) + _tail_FIXTURE("[1] MPI_ABORT was invoked on rank 1 SYNTHETIC", 201)), 30)
    pope = T3._pope3_log_FIXTURE(5040, sp="nan").replace(
        "skipped 588 clipped 0\nExecutionTime = 2", "skipped 1588 clipped 7\nExecutionTime = 2")
    pope = pope.replace("Starting time loop\n", "Starting time loop\nFailed wmake \"dynamicCode/popeCorrection\"\n"
                        "/w/FIXTURE/dynamicCode/popeCorrection/fvSourceFIXTURE.C:12:5: error: SYNTHETIC\n"
                        "make: *** [FIXTURE.o] Error 1\nmake: ** not a build failure SYNTHETIC\n"
                        "POPECORRECTION: Ceps3 0.8 max|s| 1 max|SP| NaN SYNTHETIC\n"
                        "[3] popeCorrection: Ceps3 0.79 max|S| 9 max|Sp| 1 rMin 0.00062 skipped 2000 clipped 3\n")
    _case_FIXTURE(r, "R7", _raw_FIXTURE(pope), 0, run_rec=dict(solver_user="nobody"))
    _case_FIXTURE(r, "R8", _raw_FIXTURE(L(5278, s_iter=4.8, p0={5064: 0.100097}, dT=-0.3) + _tail_FIXTURE(
        "mpirun noticed that process rank 1 with PID 0 on node FIXTURE exited on signal 9 (Killed).", 200), crlf=True), 30)
    _case_FIXTURE(r, "R9", _raw_FIXTURE(T3.E42C_STYLE_FIXTURE + L(5100)), 30)
    ps = L(5200).replace("\nTime = 5150\n", "\nTime = 5150\n[3] #0  Foam::error::printStack(Foam::Ostream&) at "
                                            "/opt/FIXTURE/error.C:1\n[3] #1  Foam::sigFpe::sigHandler(int)\n")
    _case_FIXTURE(r, "R10", _raw_FIXTURE(ps + _fatal_block_FIXTURE(20, rank=3), cr=True), 30)
    _case_FIXTURE(r, "R11", b"", 0)
    runs.append(r)
    # --- прогон 2: окна на границе с другой стороны, нет журнала, пустые, FATAL фазы без химии до первой строки Time
    r = root / "FIXTURE_edge2"
    _case_FIXTURE(r, "R0", None, 30)
    cold2 = T3.E42C_STYLE_FIXTURE + _fatal_block_FIXTURE(21) + _tail_FIXTURE("End", 51)
    _case_FIXTURE(r, "R1", b"", 30, gz=False, cold=_raw_FIXTURE(cold2, crlf=True), t0=5300, phase="cold")
    _case_FIXTURE(r, "R3", _raw_FIXTURE(L(5300), bad=True, cr=True), 0, gz=False)
    _case_FIXTURE(r, "R4", b"", 0)
    _case_FIXTURE(r, "R5", _raw_FIXTURE(L(5300) + _tail_FIXTURE("[1] MPI_ABORT was invoked on rank 1 SYNTHETIC", 200)), 30)
    _case_FIXTURE(r, "R7", _raw_FIXTURE("Starting time loop\n" + _fatal_block_FIXTURE(21)), 30,
                  run_rec=dict(solver_user="nobody"))
    _case_FIXTURE(r, "R8", _raw_FIXTURE(L(5278) + _tail_FIXTURE(
        "mpirun noticed that process rank 1 with PID 0 on node FIXTURE exited on signal 9 (Killed).", 201)), 30)
    _case_FIXTURE(r, "R11", _raw_FIXTURE(_pad_FIXTURE(L(5200, overall=lambda n: (1e-6 * (1 + (n % 3)), 3e-4)), 200,
                                                      "[12] " + SOLVER_FIXTURE) + "End"), 0)
    (r / "calib-sandiaD-v3-probe3-b" / "_part.json").write_text(json.dumps(dict(
        machine="B", ids=["R1", "R5", "R8", "R9", "R10"], codes=[30, 30, 30], setup_code=0)), encoding="utf-8")
    runs.append(r)
    # --- прогон 3: настоящие журналы v2512 (пробы v2 4343 и e42c) под именами вариантов
    if REAL.is_dir():
        r = root / "FIXTURE_real"
        cold_case = REAL / "SandiaD_C1_1.44_m1_tdac_EDC_cold"
        for vid, src, code, kw in (("R0", REAL.parent / "probe_v2_20261204T064715Z-e42c" / "SandiaD_C1_1.52_m1_tdac_EDC",
                                    30, {}),
                                   ("R1", cold_case, 30, dict(t0=1500)),
                                   ("R3", REAL / "SandiaD_C1_1.52_m1_tdac_EDC", 0, dict(t0=1500)),
                                   ("R8", REAL / "SandiaD_C1_1.6_m2_tdac_PaSR", 30, {}),
                                   ("R4", REAL / "SandiaD_C1_1.52_m1_tight_EDC", 30, {})):
            d = _case_FIXTURE(r, vid, None, code, **kw)
            for f in ("log.reactingFoam.gz", "log.reactingFoam.cold.gz"):
                if (src / f).exists():
                    shutil.copyfile(src / f, d / f)
        runs.append(r)
    return runs


def test_stream_equivalence_edge_FIXTURE(tmp_path, old_dir):
    """краевые журналы: старый и новый разбор - один и тот же вывод (сводный, машина A, машина B)"""
    stats = []
    for r in _edge_runs_FIXTURE(tmp_path):
        stats += compare_run(old_dir, r, tmp_path / "FIXTURE_out", r.name)
    assert len(stats) >= 8
    st = stats[0]["by_variant"]
    # log_stats: без путей; пустой журнал - 0 строк; нет журнала - нет записи
    allst = json.dumps(stats, ensure_ascii=False)
    assert str(tmp_path) not in allst and "/opt/" not in allst and "FIXTURE_edge" not in allst
    assert st["R11"]["hot"]["lines"] == 0 and st["R11"]["hot"]["bytes"] == 0 and "cold" not in st["R11"]
    assert st["R3"]["hot"]["log"] == "log.reactingFoam" and st["R0"]["hot"]["log"] == "log.reactingFoam.gz"
    assert st["R3"]["hot"]["lines_per_time_step"]["max"] >= 300
    p = tmp_path / "FIXTURE_edge2" / "FIXTURE_all.json"
    assert D3.main(["--run-dir", str(tmp_path / "FIXTURE_edge2"), "--out", str(p)]) == 0
    s2 = json.loads(p.read_text(encoding="utf-8"))["log_stats"]["by_variant"]
    assert "hot" not in s2["R0"] and s2["R1"]["cold"]["log"] == "log.reactingFoam.cold.gz"


def test_stream_probe_locations_unchanged(old_dir):
    """--probe-locations (зависимость постановки R1): вывод старого и нового разбора байт в байт, sha256 круга 7"""
    import hashlib
    po, pn = _run(old_dir / F3, ["--probe-locations"]), _run(HERE / F3, ["--probe-locations"])
    assert po.returncode == pn.returncode == 0 and po.stdout == pn.stdout
    assert hashlib.sha256(pn.stdout).hexdigest() == D3.ROUND7["probe_locations_sha256"]


def test_stream_equivalence_calib_v3_builders(tmp_path, old, old_dir):
    """тесты разбора пробы 3 из test_calib_v3.py идут с перехватом: каждый каталог прогона (main), кейс (digest_case) и
    список строк (evaluate, fatal_scan, timescales, bounding_detail, termination), что они строят, - снимок; затем старый
    и новый разбор на снимках дают одно и то же (каталоги - и по машинам)"""
    T3 = _t3()
    names = ("main", "digest_case", "evaluate", "fatal_scan", "timescales", "bounding_detail", "termination")
    orig = {k: getattr(D3, k) for k in names}
    calls = {k: [] for k in names}
    snap = tmp_path / "FIXTURE_snap"

    def rec(name):
        def f(*a, **kw):
            if name == "main":
                argv = list(a[0] if a else kw.get("argv") or [])
                if "--run-dir" in argv and Path(argv[argv.index("--run-dir") + 1]).is_dir():
                    dst = snap / f"main{len(calls['main'])}"
                    shutil.copytree(argv[argv.index("--run-dir") + 1], dst)
                    calls["main"].append(dst)
            elif name == "digest_case":
                dst = snap / f"case{len(calls['digest_case'])}" / Path(a[0]).name
                shutil.copytree(a[0], dst)
                calls["digest_case"].append((dst, a[1]))
            elif isinstance(a[0], (list, tuple)):          # прямой вызов теста со списком строк
                calls[name].append(copy.deepcopy((a, kw)))
            return orig[name](*a, **kw)
        return f
    mp = pytest.MonkeyPatch()
    ran = []
    try:
        for k in names:
            mp.setattr(D3, k, rec(k))
        for tname, fn in sorted(vars(T3).items()):
            if not (tname.startswith("test_") and callable(fn) and "D3." in inspect.getsource(fn)):
                continue
            params = list(inspect.signature(fn).parameters)
            if not set(params) <= {"tmp_path", "monkeypatch"}:
                continue
            inner = pytest.MonkeyPatch()
            try:
                kw = {}
                if "tmp_path" in params:
                    kw["tmp_path"] = tmp_path / "FIXTURE_t3" / tname
                    kw["tmp_path"].mkdir(parents=True)
                if "monkeypatch" in params:
                    kw["monkeypatch"] = inner
                try:
                    fn(**kw)
                except pytest.skip.Exception:
                    continue
                ran.append(tname)
            finally:
                inner.undo()
    finally:
        mp.undo()
    print("перехвачено:", len(ran), "тестов;", {k: len(v) for k, v in calls.items()})
    assert len(ran) >= 35 and len(calls["main"]) >= 15 and len(calls["digest_case"]) >= 10, (len(ran), len(calls["main"]))
    assert len(calls["evaluate"]) >= 100 and calls["fatal_scan"] and calls["timescales"]
    js = lambda x: json.dumps(x, ensure_ascii=False, default=repr)        # noqa: E731
    for name in ("evaluate", "fatal_scan", "timescales", "bounding_detail", "termination"):
        for a, kw in calls[name]:
            assert js(getattr(old, name)(*copy.deepcopy(a), **copy.deepcopy(kw))) == js(orig[name](*a, **kw)), name
    for d, vid in calls["digest_case"]:
        assert js(old.digest_case(d, vid)) == js(D3.digest_case(d, vid)), (d, vid)
    for i, d in enumerate(calls["main"]):
        compare_run(old_dir, d, tmp_path / "FIXTURE_out", f"main{i}")


# ------------------------------------------------------------------------------------------- поток
def _expect_lines(p: Path) -> list:
    """прежний read_log: весь журнал списком (оракул для малых файлов)"""
    op = gzip.open if p.name.endswith(".gz") else open
    with op(p, "rt", errors="replace") as fh:
        return [ln.rstrip("\n") for ln in fh]


def test_stream_read_log_is_reiterable_FIXTURE(tmp_path):
    """read_log - LogLines, не список: каждый проход заново (не одноразовый генератор), те же строки, что у прежнего
    списка (gz и нет, CRLF, CR, не UTF-8, без последнего перевода); длины, индекса и истинности нет; нет файла - ([], None);
    пустой файл - LogLines без строк (cold_summary - сводка, а не None)"""
    T3 = _t3()
    raw = _raw_FIXTURE(T3._log_FIXTURE(5012, bound=(5005,), fatal=5011) + "End", crlf=True, bad=True, cr=True,
                       no_final_nl=True)
    for gz in (True, False):
        d = tmp_path / f"FIXTURE_gz{gz}"
        d.mkdir()
        _put_FIXTURE(d, "log.reactingFoam", raw, gz)
        L, name = D3.read_log(d, "log.reactingFoam")
        assert name == ("log.reactingFoam.gz" if gz else "log.reactingFoam") and isinstance(L, D3.LogLines)
        assert not isinstance(L, (list, tuple)) and iter(L) is not iter(L)
        first, second = list(L), list(L)
        assert first == second == _expect_lines(d / name) and L.passes == 2
        assert first[-1] == "End" and any("�" in x for x in first) and not any("\r" in x for x in first)
        assert L.stats["lines"] == len(first) and L.stats["bytes"] == len(raw)
        for bad in (len, bool, lambda x: x[0], lambda x: x[-200:]):
            with pytest.raises(TypeError):
                bad(L)
    assert D3.read_log(tmp_path / "FIXTURE_none", "log.reactingFoam") == ([], None)
    e = tmp_path / "FIXTURE_empty"
    e.mkdir()
    _put_FIXTURE(e, "log.reactingFoam.cold", b"")
    L, name = D3.read_log(e, "log.reactingFoam.cold")
    assert name == "log.reactingFoam.cold.gz" and list(L) == [] and L.stats["lines"] == 0
    cs = D3.cold_summary(e)
    assert cs is not None and cs["log"] == name and cs["last_iter"] is None and cs["done_iters"] == 0
    assert D3.cold_summary(tmp_path / "FIXTURE_none") is None


def test_stream_consumers_accept_loglines_FIXTURE(tmp_path):
    """каждый потребитель строк журнала принимает LogLines и даёт то же, что по списку (D.parse_log, bounding_detail,
    timescales, fatal_scan, termination, cold_summary, evaluate, scan_log)"""
    T3 = _t3()
    log = _pad_FIXTURE(T3._log3_FIXTURE(5300, 5700, bound=(5350, 5650), overall=lambda n: (1e-6, 3e-4)), 30,
                       "[2] bounding k, min: -2 max: 3 average: 1") + _fatal_block_FIXTURE(20) \
        + _tail_FIXTURE("mpirun noticed that process rank 1 with PID 0 on node FIXTURE exited on signal 9 (Killed).", 200)
    d = tmp_path / "FIXTURE_c"
    d.mkdir()
    _put_FIXTURE(d, "log.reactingFoam", _raw_FIXTURE(log, crlf=True))
    L, _ = D3.read_log(d, "log.reactingFoam")
    lst = _expect_lines(d / "log.reactingFoam.gz")
    js = lambda x: json.dumps(x, ensure_ascii=False, default=repr)        # noqa: E731
    assert js(D.parse_log(L, 5300)) == js(D.parse_log(lst, 5300))
    for f in (D3.bounding_detail, D3.timescales, D3.fatal_scan):
        assert js(f(L)) == js(f(lst)), f.__name__
    P = D.parse_log(lst, 5300)
    assert js(D3.termination(L, {"exit_code": 30}, None, P)) == js(D3.termination(lst, {"exit_code": 30}, None, P))
    assert D3.termination(L, {"exit_code": 30}, None, P)["signal"] == 9
    assert js(D3._cold_summary(L, "x")) == js(D3._cold_summary(lst, "x"))
    for vid in ("R1", "R3", "R7"):
        st = {"exit_code": 30, "phase": "hot"}
        assert js(D3.evaluate(L, "x", st, None, vid, t0=5300)) == js(D3.evaluate(lst, "x", st, None, vid, t0=5300)), vid
    s1, s2 = D3.scan_log(L, 5300, bounding=True, pope=True), D3.scan_log(lst, 5300, bounding=True, pope=True)
    assert js(s1) == js(s2) and len(s1["tail"]) == D3.TAIL_LINES == 200
    assert s1["fatal_scan"]["names_pope"] is True and s1["exec_lines"] == 400
    # одноразовый генератор: один проход scan_log - те же значения; второй проход пуст - потребитель обязан идти один раз
    g = iter(lst)
    assert js(D3.scan_log(g, 5300)) == js(D3.scan_log(lst, 5300)) and list(g) == []


def test_stream_windows_FIXTURE():
    """границы окон прежних срезов: lines[-200:] (termination: сигнал, MPI_ABORT, End), lines[-50:] (End фазы без химии),
    lines[i:i + 21] после FATAL (names_pope, message)"""
    T3 = _t3()
    base = T3._log_FIXTURE(5020)
    sig = "mpirun noticed that process rank 1 with PID 0 on node FIXTURE exited on signal 9 (Killed)."
    P = D.parse_log(base.splitlines(), 5000)
    for pos, want in ((200, 9), (201, None)):
        lines = (base + _tail_FIXTURE(sig, pos)).splitlines()
        assert D3.scan_log(lines, 5000)["tail"] == lines[-200:]
        assert D3.termination(D3.scan_log(lines, 5000)["tail"], {"exit_code": 30}, None, P)["signal"] == want, pos
    for pos, want in ((200, "mpi_abort"), (201, "unknown")):
        lines = (base + _tail_FIXTURE("[1] MPI_ABORT was invoked SYNTHETIC", pos)).splitlines()
        assert D3.termination(D3.scan_log(lines, 5000)["tail"], {"exit_code": 30}, None, P)["kind"] == want, pos
    for pos, want in ((50, True), (51, False)):
        lines = (base + _tail_FIXTURE("End", pos)).splitlines()
        assert D3._cold_summary(lines, "x")["end"] is want, pos
    for pos, want in ((20, True), (21, False)):
        lines = (base + _fatal_block_FIXTURE(pos)).splitlines()
        fs = D3.fatal_scan(lines)
        assert fs["names_pope"] is want and fs["iter"] == 5020 and fs["completed_before"] == 20, pos
        assert fs["message"] == "SYNTHETIC message at …/system/fvSolution/PIMPLE here", pos
    # FATAL в последней строке: после неё строк нет - сообщение из самой строки
    fs = D3.fatal_scan((base + "[3] --> FOAM FATAL ERROR: SYNTHETIC last").splitlines())
    assert fs["message"] == "--> FOAM FATAL ERROR: SYNTHETIC last" and fs["names_pope"] is False
    # строка поправки только с заглавными (RE_POPE_NAN - re.I): nan в max|Sp| - и так
    r = D3.scan_log(["POPECORRECTION: Ceps3 0.8 max|s| 1 max|SP| NaN"], 0)
    assert r["pope_nan_line"] is True and r["pope_guard_lines"] == 0


def test_stream_log_stats_FIXTURE(tmp_path):
    """log_stats: байт без сжатия, строк, строк Time, строк на шаг (медиана, max), формы строк (префикс ранга снят,
    цифры - #, путь - <path>); путей нет"""
    text = ("banner SYNTHETIC /srv/FIXTURE/run/case\n" + "".join(
        f"Time = {n}\n" + "[3] bounding epsilon, min: -1.5 max: 2 average: 3\n" * k + "ExecutionTime = 1 s\n"
        for n, k in ((5001, 1), (5002, 2), (5003, 6), (5004, 2))) + "End")
    d = tmp_path / "FIXTURE_s"
    d.mkdir()
    _put_FIXTURE(d, "log.reactingFoam", text.encode(), gz=True)
    L, _ = D3.read_log(d, "log.reactingFoam")
    assert len(list(L)) == 21
    s = L.stats
    assert s["bytes"] == len(text.encode()) and s["lines"] == 21 and s["time_lines"] == 4
    assert s["lines_before_first_time"] == 1
    assert s["lines_per_time_step"] == dict(median=4.5, max=8)          # шаги 3, 4, 8 и 5 (последний - с End)
    assert dict(map(tuple, s["top_shapes"]))["bounding epsilon, min: -#.# max: # average: #"] == 11
    assert dict(map(tuple, s["top_shapes"]))["Time = #"] == 4
    assert "banner SYNTHETIC <path>" in dict(map(tuple, s["top_shapes"])) and s["shapes_exact"] is True
    assert "/srv" not in json.dumps(s) and "FIXTURE/run" not in json.dumps(s)
    assert D3._median_counts({3: 1, 4: 1, 8: 1, 9: 0}) == 4 and D3._median_counts({3: 1, 4: 1}) == 3.5
    assert D3._median_counts({}) is None
    assert D3.line_shape("[12] DILUPBiCGStab:  Solving for Ux, Initial residual = 0.0012") == \
        "DILUPBiCGStab:  Solving for Ux, Initial residual"
    assert D3.line_shape("x " + "/a" * 40) == "x <path>"


def big_log_FIXTURE(path: Path, n_lines: int, per_step: int = 300, t0: int = 5000) -> int:
    """SYNTHETIC журнал reactingFoam (gz): шапка и тело итерации настоящего журнала v2512 (4343, m1 tdac EDC; нет файла -
    _log_FIXTURE), fieldMinMax (FIXTURE), строки решателя (PAD_FIXTURE) до per_step строк на шаг; шагов n_lines //
    per_step (строка Time - каждые per_step строк), строк - n_lines и шапка -> число строк"""
    if REAL_LOG.exists():
        with gzip.open(REAL_LOG, "rt", errors="replace") as fh:
            real = fh.read().splitlines()
    else:
        real = _t3()._log_FIXTURE(5003).splitlines()
    idx = [i for i, ln in enumerate(real) if D.RE_TIME.match(ln)]
    head = real[:idx[0]]
    body = [ln for ln in real[idx[len(idx) // 2] + 1:idx[len(idx) // 2 + 1]] if not D.RE_EXEC.match(ln)]
    body += list(DIAG_FIXTURE)
    pad = max(0, per_step - len(body) - 2)
    pads = [PAD_FIXTURE[i % len(PAD_FIXTURE)] for i in range(pad)]
    mid = "\n".join(body[:len(body) - len(DIAG_FIXTURE)] + pads) + "\n"
    tail = "\n".join(DIAG_FIXTURE) + "\n"
    steps = max(1, n_lines // per_step)
    path.parent.mkdir(parents=True, exist_ok=True)
    n = len(head)
    with gzip.open(path, "wb", compresslevel=1) as fh:
        fh.write(("\n".join(head) + "\n").encode())
        buf, ex = [], 0.0
        for k in range(1, steps + 1):
            ex += 2.5
            buf.append(f"Time = {t0 + k}\n{mid}ExecutionTime = {ex:.2f} s  ClockTime = {int(ex) + 1} s\n{tail}")
            n += len(body) + pad + 2
            if len(buf) >= 200:
                fh.write("".join(buf).encode())
                buf = []
        fh.write("".join(buf).encode())
    return n


def test_stream_memory_FIXTURE(tmp_path):
    """пик памяти прохода (tracemalloc) по журналу 600 тысяч строк - малая доля памяти списка строк (прежний read_log), и
    почти не растёт с числом строк при том же числе шагов (1000)"""
    import tracemalloc
    peaks = {}
    for n, per in ((150_000, 150), (600_000, 600)):
        p = tmp_path / f"FIXTURE_{n}" / "log.reactingFoam.gz"
        big_log_FIXTURE(p, n, per)
        L, _ = D3.read_log(p.parent, "log.reactingFoam")
        tracemalloc.start()
        S = D3.scan_log(L, 5000)
        peaks[n] = tracemalloc.get_traced_memory()[1]
        tracemalloc.stop()
        assert S["parsed"]["n_hot"] == L.stats["time_lines"] == 1000 and L.stats["lines"] >= n
        list_bytes = sum(sys.getsizeof(ln) + 8 for ln in L)       # прежний список строк (оценка снизу)
        assert peaks[n] < list_bytes / (4 if n < 600_000 else 15), (n, peaks[n], list_bytes)
        p.unlink()
    assert peaks[600_000] < 1.3 * peaks[150_000], peaks


# ------------------------------------------------------------------------------------------- замер (не тест)
def bench(root: Path, n_lines: int, per_step: int, old_dir: Path | None = None) -> dict:
    """замер: каталог прогона FIXTURE (машина B, R9 без химии) с журналом n_lines строк; новый (и старый) разбор
    отдельными процессами - пик RSS (ru_maxrss детей), время; выводы сравниваются (same_output)"""
    run = root / f"FIXTURE_bench_{n_lines}_{per_step}"
    if run.exists():
        shutil.rmtree(run)
    d = _t3()._case3_FIXTURE(run, "R9", "", 0)
    n = big_log_FIXTURE(d / "log.reactingFoam.gz", n_lines, per_step)
    out = {"lines": n, "per_step": per_step, "gz_bytes": (d / "log.reactingFoam.gz").stat().st_size}
    wrap = ("import resource, subprocess, sys, time; t = time.monotonic(); rc = subprocess.call(sys.argv[1:]); "
            "print(rc, round(time.monotonic() - t, 1), resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)")
    js = {}
    for k, script in (("new", HERE / F3), ("old", (old_dir / F3) if old_dir else None)):
        if script is None:
            continue
        o = root / f"FIXTURE_bench_{k}.json"
        p = subprocess.run([sys.executable, "-c", wrap, sys.executable, str(script), "--run-dir", str(run), "--out",
                            str(o)], capture_output=True, text=True)
        rc, wall, rss = p.stdout.split()[-3:]
        out[k] = dict(rc=int(rc), wall_s=float(wall), peak_rss_mb=round(int(rss) / 1024, 1))
        js[k] = o.read_bytes() if o.exists() else None
    if js.get("new"):
        out["log_stats"] = json.loads(js["new"])["log_stats"]["by_variant"]["R9"]["hot"]
    if js.get("old") and js.get("new"):
        same_output(js["old"], js["new"], "bench")
        out["same_output"] = True
    shutil.rmtree(run)
    return out


if __name__ == "__main__":
    if len(sys.argv) >= 5 and sys.argv[1] == "bench":
        print(json.dumps(bench(Path(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]),
                               Path(sys.argv[5]) if len(sys.argv) > 5 else None), ensure_ascii=False))
    else:
        print(__doc__.split("\n")[-2])
        sys.exit(2)
