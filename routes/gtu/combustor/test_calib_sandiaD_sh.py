"""Тесты cfd/calib_sandiaD.sh и cfd/calib_v2_chain.sh без OpenFOAM: утилиты OpenFOAM заменены заглушками (FIXTURE).

Заглушки повторяют только то, что сценарий от них ждёт: foamDictionary (-value / -set / -add / -keywords на словарях
OpenFOAM, -set на несуществующий подсловарь падает, как настоящий), blockMesh/checkMesh (число ячеек по blockMeshDict),
setFields, decomposePar/reconstructPar (каталоги processor*), mpirun, reactingFoam (итерации с паузой, записи по
writeInterval, stopAt writeNow из controlDict - как runTimeModifiable), postProcess (файлы *.xy). Шаблон кейса
придуманный (FIXTURE): словари в форме учебника SandiaD_LTS, шесть блоков blockMeshDict на 5170 ячеек.
Ловится мягкий срок (--stop-at): после остановки решателя сценарий доходит до reconstructPar, записывает блок run в
_variant.json, выборку; цепочка не запускает tight без записей с химией у ступени tdac (ревью 04.12.2026).
"""
import gzip
import json
import os
import re
import shutil
import stat
import subprocess
import sys
import time
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
CFD = Path(os.environ.get("CALIB_CFD_DIR", HERE / "cfd"))       # копия cfd/ - для проверки мутаций сценария
SH = CFD / "calib_sandiaD.sh"
CHAIN = CFD / "calib_v2_chain.sh"

pytestmark = pytest.mark.skipif(shutil.which("bash") is None, reason="нет bash")

# ----------------------------------------------------------------------------------------------- заглушки OpenFOAM
FOAMDICT = r'''#!/usr/bin/env python3
"""FIXTURE foamDictionary: разбор словаря OpenFOAM (ключ значение; / ключ { ... }), -entry a.b.c -value|-set|-add|-keywords"""
import re, sys

def tokens(s):
    s = re.sub(r"//[^\n]*", "", s)
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.S)
    out, i = [], 0
    while i < len(s):
        c = s[i]
        if c.isspace():
            i += 1
        elif c in "{};":
            out.append(c); i += 1
        elif c == "(":
            d, j = 0, i
            while True:
                d += s[j] == "("; d -= s[j] == ")"; j += 1
                if d == 0:
                    break
            out.append(s[i:j]); i = j
        elif c == '"':
            j = s.index('"', i + 1) + 1; out.append(s[i:j]); i = j
        else:
            j = i
            while j < len(s) and not s[j].isspace() and s[j] not in "{};(":
                j += 1
            out.append(s[i:j]); i = j
    return out

def parse(tk, i=0):
    d = []
    while i < len(tk) and tk[i] != "}":
        key = tk[i]; i += 1
        if i < len(tk) and tk[i] == "{":
            sub, i = parse(tk, i + 1); i += 1; d.append([key, sub])
        else:
            vals = []
            while tk[i] != ";":
                vals.append(tk[i]); i += 1
            i += 1; d.append([key, " ".join(vals)])
    return d, i

def dump(d, ind=0):
    out = []
    for k, v in d:
        if isinstance(v, list):
            out.append(" " * ind + k + "\n" + " " * ind + "{\n" + dump(v, ind + 4) + " " * ind + "}\n")
        else:
            out.append(" " * ind + (f"{k} {v};" if v else f"{k};") + "\n")
    return "".join(out)

def find(d, k):
    return next((e for e in d if e[0] == k), None)

path, a = sys.argv[1], sys.argv[2:]
root, _ = parse(tokens(open(path).read()))
keys = a[a.index("-entry") + 1].split(".")
parent = root
for k in keys[:-1]:
    e = find(parent, k)
    if e is None or not isinstance(e[1], list):
        sys.exit("FOAM FATAL IO ERROR: keyword " + k + " is undefined")
    parent = e[1]
e = find(parent, keys[-1])
if "-value" in a or "-keywords" in a:
    if e is None:
        sys.exit("FOAM FATAL IO ERROR: keyword " + keys[-1] + " is undefined")
    if "-keywords" in a:
        print("\n".join(x[0] for x in e[1]))
    else:
        print(e[1] if not isinstance(e[1], list) else dump(e[1]))
    sys.exit(0)
op = "-set" if "-set" in a else "-add"
val = a[a.index(op) + 1]
new = parse(tokens(val[1:-1]))[0] if val.strip().startswith("{") else val
if e is None:
    parent.append([keys[-1], new])
elif op == "-set" or not isinstance(e[1], list):
    e[1] = new
import os
open(path + ".FIXTURE_tmp", "w").write("FoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n}\n" +
                                     dump([x for x in root if x[0] != "FoamFile"]))
os.replace(path + ".FIXTURE_tmp", path)                 # атомарно: решатель-заглушка читает controlDict на ходу
'''

CTRL = r'''
import os, re
def ctrl():
    s = open("system/controlDict").read()
    g = lambda k, d=None: (re.search(r"^\s*" + k + r"\s+([^;]+);", s, re.M) or [None, d])[1]
    out = {k: g(k) for k in ("endTime", "writeInterval", "stopAt", "purgeWrite")}
    assert out["endTime"] is not None, "FIXTURE: controlDict не прочитан"
    return out
def times(d):
    return sorted((int(x) for x in os.listdir(d) if x.isdigit()), key=int) if os.path.isdir(d) else []
'''

REACTING = r'''#!/usr/bin/env python3
"""FIXTURE reactingFoam: итерации с паузой FIXTURE_STEP_S, записи по writeInterval, stopAt writeNow - запись и выход"""
import os, shutil, sys, time
''' + CTRL + r'''
par = "-parallel" in sys.argv
dirs = sorted(d for d in os.listdir(".") if d.startswith("processor")) if par else ["."]
t0 = times(dirs[0])[-1]
c = ctrl()
# Как basicSpecieMixture OpenFOAM: вид без файла в записи старта (в записях fdab нет AR) строится из Ydefault, который
# ищется в записи старта, затем в constant, затем в 0/ (у processor* - свои каталоги); не нашёлся - FATAL.
if os.path.exists("0.orig/Ydefault"):
    for d in dirs:
        if not any(os.path.isfile(os.path.join(d, x, "Ydefault")) for x in (str(t0), "constant", "0")):
            print('--> FOAM FATAL ERROR:\ncannot find file "%s"' % os.path.abspath(os.path.join(d, "0", "Ydefault")),
                  flush=True)
            sys.exit(1)
s = open("constant/turbulenceProperties").read()
import re
m = re.search(r"kEpsilonCoeffs\s*\{[^}]*?C1\s+([-\d.eE+]+)\s*;", s, re.S)
print("Create time\nkEpsilonCoeffs\n{\n    C1              %s;\n}" % (m.group(1) if m else "1.44"), flush=True)
step = float(os.environ.get("FIXTURE_STEP_S", "0.05"))
skew = float(os.environ.get("FIXTURE_SKEW_S", "0"))      # как fileModificationSkew OpenFOAM (timeStamp)
m0 = os.path.getmtime("system/controlDict")
t = t0
while t < int(c["endTime"]):
    t += 1
    time.sleep(step)
    m = os.path.getmtime("system/controlDict")
    if m > m0 + skew:      # fileMonitor: правка видна, только если она позже прошлой больше чем на skew
        c, m0 = ctrl(), m
    extra = os.environ.get("FIXTURE_SOLVER_LINE")      # строка решателя на каждой итерации (тесты Pope: max|Sp| nan)
    print(f"Time = {t}\n" + (extra + "\n" if extra else "") + f"ExecutionTime = {t * step:.2f} s  ClockTime = 1 s",
          flush=True)
    now = c["stopAt"] == "writeNow"
    if t % int(c["writeInterval"]) == 0 or now or t == int(c["endTime"]):
        for d in dirs:
            shutil.copytree(os.path.join(d, str(t0)), os.path.join(d, str(t)), dirs_exist_ok=True,
                            ignore=shutil.ignore_patterns("Ydefault"))      # решатель Ydefault в записи не пишет
            open(os.path.join(d, str(t), "FIXTURE_iter"), "w").write(str(t))
            keep = int(c["purgeWrite"] or 0)
            if keep:
                old = [x for x in times(d) if x > t0]
                for x in old[:-keep]:
                    shutil.rmtree(os.path.join(d, str(x)))
    if now:
        break
print("\nEnd\n", flush=True)
'''

SIMPLE = {
    "blockMesh": r'''#!/usr/bin/env python3
import os, re
s = open("system/blockMeshDict").read()
n = sum(int(a) * int(b) * int(c) for a, b, c in re.findall(r"hex\s*\([^()]*\)\s*\((\d+)\s+(\d+)\s+(\d+)\)\s*simpleGrading", s))
os.makedirs("constant/polyMesh", exist_ok=True)
open("constant/polyMesh/owner", "w").write(f'FoamFile {{ note "nPoints: 1 nCells: {n} nFaces: 1"; }}\n')
print("\nEnd\n")
''',
    "checkMesh": r'''#!/usr/bin/env python3
import re
s = open("constant/polyMesh/owner").read()
n = re.search(r"nCells: *(\d+)", s).group(1)
print(f"Mesh stats\n    cells:            {n}\n\nMesh OK.\n\nEnd\n")
''',
    # строка выбора - формат v2512 (fdab, log.setFields l.39: «    Selected 100/5170 cells»); число - FIXTURE, у холодного
    # старта на сетке v3 коробка учебника ячеек не выбирает (0 из ячеек сетки); FIXTURE_SETFIELDS_SELECTED - подмена
    "setFields": r'''#!/usr/bin/env python3
import os, re
n = re.search(r"nCells: *(\d+)", open("constant/polyMesh/owner").read()).group(1)
print("    Selected " + os.environ.get("FIXTURE_SETFIELDS_SELECTED", "0/" + n) + " cells")
print("\nEnd\n")
''',
    "mapFields": r'''#!/usr/bin/env python3
import os, re, shutil, sys
a = sys.argv[1:]
src, st = a[0], a[a.index("-sourceTime") + 1]
t = re.search(r"^\s*startTime\s+(\d+);", open("system/controlDict").read(), re.M).group(1)
os.makedirs(t, exist_ok=True)
for f in os.listdir(os.path.join(src, st)):          # поля записи источника; Ydefault в записях нет
    p = os.path.join(src, st, f)
    if os.path.isfile(p):
        shutil.copy(p, os.path.join(t, f))
print("\nEnd\n")
''',
    "decomposePar": r'''#!/usr/bin/env python3
import os, re, shutil
n = int(re.search(r"numberOfSubdomains\s+(\d+)", open("system/decomposeParDict").read()).group(1))
# как decomposePar без ключей времени (timeSelector::selectIfPresent): только текущее время Time - запись старта
c = open("system/controlDict").read()
allt = sorted((x for x in os.listdir(".") if x.isdigit()), key=int)
sf = re.search(r"^\s*startFrom\s+(\w+);", c, re.M).group(1)
st = re.search(r"^\s*startTime\s+(\d+);", c, re.M).group(1)
ts = [allt[-1]] if sf == "latestTime" else [st]
for i in range(n):
    p = f"processor{i}"
    shutil.rmtree(p, ignore_errors=True)
    os.makedirs(p + "/constant")
    for t in ts:
        shutil.copytree(t, f"{p}/{t}")
print("\nEnd\n")
''',
    "reconstructPar": r'''#!/usr/bin/env python3
import os, shutil
for t in os.listdir("processor0"):
    if t.isdigit() and not os.path.exists(t):
        shutil.copytree("processor0/" + t, t)
print("\nEnd\n")
''',
    "mpirun": r'''#!/usr/bin/env python3
import subprocess, sys
a = sys.argv[1:]
i = next(k for k, x in enumerate(a) if not x.startswith("-") and a[k - 1] not in ("-np", "--bind-to"))
r = subprocess.run(a[i:]).returncode
print("Finalising parallel run")
sys.exit(r)
''',
    "postProcess": r'''#!/usr/bin/env python3
"""FIXTURE postProcess как v2512: с -dict поля функции sets не загружаются (нужен -fields) - иначе «Cannot find
registered field matching» (проба v2 на AWS 04.12.2026); -func NAME - функция из system/NAME, поля из её fields."""
import os, re, sys
a = sys.argv[1:]
if os.environ.get("FIXTURE_SAMPLE_FAIL"):
    print("FOAM FATAL ERROR: FIXTURE sample"); sys.exit(1)
if "-dict" in a:
    if "-fields" not in a or os.environ.get("FIXTURE_DICT_BROKEN"):
        print("--> FOAM FATAL ERROR: (openfoam-2512)\nCannot find registered field matching\n14\n(\nT\n)"); sys.exit(1)
    func = "sample"
elif "-func" in a:
    func = a[a.index("-func") + 1]
    if not re.search(r"\btype\s+sets\s*;", open(os.path.join("system", func)).read()):
        print("--> FOAM FATAL ERROR: FIXTURE нет функции sets в system/" + func); sys.exit(1)
else:
    print("FIXTURE: нет -dict/-func"); sys.exit(1)
for t in a[a.index("-time") + 1].split(","):
    d = f"postProcessing/{func}/{t}"
    os.makedirs(d, exist_ok=True)
    open(d + "/Centerline_T.xy", "w").write("0 300\n")
print("\nEnd\n")
''',
}

TEMPLATE = {
    "system/blockMeshDict": "FoamFile { version 2.0; format ascii; class dictionary; }\nscale 0.001;\nblocks\n(\n"
                            + "".join(f"    hex (0 1 2 3 4 5 6 7) ({a} 1 {b}) simpleGrading (1 1 1)\n"
                                      for a, b in ((5, 20), (5, 20), (5, 70), (1, 70), (5, 70), (60, 70))) + ");\n",
    "system/controlDict": "FoamFile { version 2.0; format ascii; class dictionary; }\napplication reactingFoam;\n"
                          "startFrom latestTime;\nstartTime 0;\nstopAt endTime;\nendTime 100;\ndeltaT 1;\n"
                          "writeControl timeStep;\nwriteInterval 100;\npurgeWrite 0;\nrunTimeModifiable true;\n",
    "constant/turbulenceProperties": "FoamFile { version 2.0; format ascii; class dictionary; }\nsimulationType RAS;\n"
                                     "RAS\n{\n    RASModel kEpsilon;\n    turbulence on;\n    printCoeffs on;\n}\n",
    "constant/combustionProperties": "FoamFile { version 2.0; format ascii; class dictionary; }\ncombustionModel EDC;\n"
                                     "EDCCoeffs\n{\n    version v2005;\n}\n",
    "constant/chemistryProperties": "FoamFile { version 2.0; format ascii; class dictionary; }\n"
                                    "chemistryType\n{\n    solver ode;\n    method TDAC;\n}\nchemistry off;\n"
                                    "reduction\n{\n    active on;\n    initialSet\n    {\n        CO;\n        CH4;\n"
                                    "        HO2;\n    }\n}\ntabulation\n{\n    active on;\n    tolerance 0.003;\n"
                                    "    scaleFactor\n    {\n        otherSpecies 1;\n    }\n}\n",
    "0.orig/T": "FIXTURE T\n", "0.orig/U": "FIXTURE U\n", "0.orig/NO": "FIXTURE NO\n",
    "0.orig/Ydefault": "FIXTURE Ydefault\n",
    "Allrun": "#!/bin/sh\n# FIXTURE\n", "Allclean": "#!/bin/sh\n# FIXTURE\n",
}


@pytest.fixture
def foam(tmp_path):
    """Каталог заглушек в PATH и шаблон кейса (FIXTURE) -> (env, шаблон, корень выхода)."""
    b = tmp_path / "FIXTURE_bin"
    b.mkdir()
    for name, src in [("foamDictionary", FOAMDICT), ("reactingFoam", REACTING), *SIMPLE.items()]:
        p = b / name
        p.write_text(src.replace("#!/usr/bin/env python3", "#!" + sys.executable, 1))
        p.chmod(p.stat().st_mode | stat.S_IEXEC)
    t = tmp_path / "FIXTURE_template"
    for rel, txt in TEMPLATE.items():
        (t / rel).parent.mkdir(parents=True, exist_ok=True)
        (t / rel).write_text(txt)
    env = dict(os.environ, PATH=f"{b}{os.pathsep}{os.environ['PATH']}", CALIB_STOP_POLL_S="1", FIXTURE_STEP_S="0.1",
               FOAM_TUTORIALS="/nonexistent-FIXTURE")
    env.pop("GTU_OUT", None)
    return env, t, tmp_path / "FIXTURE_out"


def _run(env, *args, timeout=120):
    return subprocess.run(["bash", *map(str, args)], env=env, capture_output=True, text=True, timeout=timeout)


def _case(out, name):
    d = out / name
    st = json.loads((d / "_status.json").read_text())
    v = json.loads((d / "_variant.json").read_text())
    return d, st, v


def test_full_run_parallel_no_deadline(foam):
    env, tpl, out = foam
    r = _run(env, SH, "--c1", "1.6", "--init", "cold", "--cold", "2", "--hot", "6", "--write", "2", "--keep", "3",
             "--np", "2", "--template", tpl, "--out", out, "--name", "SandiaD_C1_1.6_m1_tdac_EDC")
    assert r.returncode == 0, r.stderr
    d, st, v = _case(out, "SandiaD_C1_1.6_m1_tdac_EDC")
    assert st["exit_code"] == 0 and st["phase"] == "done"
    run = v["run"]
    assert run["kept_times"] == [4.0, 6.0, 8.0] and run["last_time"] == run["end_time_requested"] == 8.0
    assert run["stopped_early"] is False and run["sample"] == "ok" and run["sample_xy_files"] == 3
    assert run["sample_how"] == "dict" and list((d / "postProcessing" / "sample").iterdir())
    assert run["C1_printed_in_log"] == 1.6 and run["hot_phase_run"] is True
    assert (d / "8" / "FIXTURE_iter").read_text() == "8"                       # reconstructPar: записи в корне кейса
    assert not list(d.glob("processor*/[0-9]*"))


def test_stop_at_in_hot_phase_reconstructs_and_records(foam):
    """Срок наступает в фазе с химией: решатель пишет текущую итерацию (writeNow), сценарий не падает на kill уже
    вышедшего сторожа (было: код 1 под set -e, записи только в processor*/, блока run нет), доходит до reconstructPar,
    блока run и выборки; stopAt возвращён в endTime."""
    env, tpl, out = foam
    stop = int(time.time()) + 4
    r = _run(env, SH, "--c1", "1.44", "--init", "cold", "--cold", "2", "--hot", "400", "--write", "50", "--keep", "3",
             "--np", "2", "--stop-at", stop, "--template", tpl, "--out", out, "--name", "SandiaD_C1_1.44_m1_tdac_EDC")
    assert r.returncode == 0, r.stderr
    d, st, v = _case(out, "SandiaD_C1_1.44_m1_tdac_EDC")
    assert st["exit_code"] == 0 and st["phase"] == "done" and "reconstruct" in st["phases_s"]
    run = v["run"]
    assert run["stopped_early"] is True and run["stopped_at"] >= stop and run["stop_at_requested"] == stop
    assert 2 < run["last_time"] < run["end_time_requested"] == 402.0
    assert (d / str(int(run["last_time"]))).is_dir() and run["sample"] == "ok"
    assert (d / "log.reconstructPar").exists() and (d / "_stopped_at").exists()
    assert "stopAt endTime;" in (d / "system" / "controlDict").read_text()


def test_stop_at_in_cold_phase_skips_hot(foam):
    """Срок в фазе без химии: фаза с химией не запускается (было: «1 итерация» с writeNow), записей с химией нет -
    код 33, блок run записан, холодные записи собраны в корень."""
    env, tpl, out = foam
    r = _run(env, SH, "--c1", "1.44", "--init", "cold", "--cold", "400", "--hot", "10", "--write", "50", "--keep", "3",
             "--np", "2", "--stop-at", int(time.time()) + 3, "--template", tpl, "--out", out, "--name", "FIXTURE_cold")
    assert r.returncode == 33, r.stderr
    d, st, v = _case(out, "FIXTURE_cold")
    assert st["exit_code"] == 33 and st["phase"] == "record"
    assert v["run"]["stopped_early"] is True and v["run"]["kept_times"] == [] and v["run"]["hot_phase_run"] is False
    assert not (d / "log.reactingFoam.gz").exists() and (d / "log.reactingFoam.cold.gz").exists()
    assert any(p.name.isdigit() and int(p.name) > 0 for p in d.iterdir())       # холодные записи в корне
    assert "stopAt endTime;" in (d / "system" / "controlDict").read_text()


def test_stop_at_within_skew_of_phase_start(foam):
    """Срок вскоре после старта фазы: решатель OpenFOAM (fileModificationChecking timeStamp) не видит правку
    controlDict, если она позже прошлой (fd_set фазы) меньше чем на fileModificationSkew. Проба на apt-1912 04.12.2026:
    срок через 3 с после старта фазы без химии - решатель досчитал до endTime. Сторож ставит writeNow повторно раз в
    CALIB_STOP_POLL_S, пока решатель не выйдет. Заглушка: skew 4 с (FIXTURE_SKEW_S)."""
    env, tpl, out = foam
    env = dict(env, FIXTURE_SKEW_S="4")
    r = _run(env, SH, "--c1", "1.44", "--init", "cold", "--cold", "400", "--hot", "10", "--write", "50", "--keep", "3",
             "--np", "2", "--stop-at", int(time.time()) + 2, "--template", tpl, "--out", out, "--name", "FIXTURE_skew")
    assert r.returncode == 33, r.stderr
    d, st, v = _case(out, "FIXTURE_skew")
    cold = gzip.decompress((d / "log.reactingFoam.cold.gz").read_bytes()).decode()
    last = max(int(x) for x in re.findall(r"^Time = (\d+)$", cold, re.M))
    assert last < 200, last                         # было: 400 (endTime фазы), правка срока не замечена
    assert v["run"]["stopped_early"] is True and v["run"]["hot_phase_run"] is False
    assert "stopAt endTime;" in (d / "system" / "controlDict").read_text()


def test_sample_failure_keeps_run_record(foam):
    env, tpl, out = foam
    env = dict(env, FIXTURE_SAMPLE_FAIL="1")
    r = _run(env, SH, "--c1", "1.44", "--init", "cold", "--cold", "2", "--hot", "4", "--write", "2", "--template", tpl,
             "--out", out, "--name", "FIXTURE_sample")
    assert r.returncode == 32
    d, st, v = _case(out, "FIXTURE_sample")
    assert st["phase"] == "sample" and v["run"]["sample"] == "failed" and v["run"]["last_time"] == 6.0
    assert v["run"]["stopped_early"] is False


def test_chain_tight_continues_last_tdac_record(foam):
    env, tpl, out = foam
    r = _run(env, CHAIN, "--c1", "1.6", "--mesh", "m1", "--comb", "EDC", "--np", "2", "--stages", "tdac,tight",
             "--init", "cold", "--cold", "2", "--hot-a", "6", "--hot-b", "4", "--write-a", "2", "--write-b", "2",
             "--keep", "3", "--deadline", int(time.time()) + 600, "--share-a", "50", "--template", tpl, "--out", out)
    assert r.returncode == 0, r.stderr
    ch = json.loads((out / "_chain_SandiaD_C1_1.6_m1_tdac_EDC_cold.json").read_text())
    assert ch["stage_a"]["exit_code"] == 0 and ch["stage_b"]["exit_code"] == 0 and ch["stage_b"]["skipped"] is None
    _, _, vb = _case(out, "SandiaD_C1_1.6_m1_tight_EDC")
    assert vb["times"]["start"] == 8 and vb["run"]["kept_times"] == [10.0, 12.0] and vb["requested"]["chem"] == "tight"
    assert vb["init_fields"]["source_case"] == "SandiaD_C1_1.6_m1_tdac_EDC_cold"


def test_chain_skips_tight_without_tdac_records(foam):
    """Срок ступени tdac наступил до записей с химией: tight не запускается (код 40, stage_b.skipped), а не стартует
    с начальных полей."""
    env, tpl, out = foam
    r = _run(env, CHAIN, "--c1", "1.6", "--mesh", "m1", "--comb", "EDC", "--np", "2", "--stages", "tdac,tight",
             "--init", "cold", "--cold", "400", "--hot-a", "6", "--hot-b", "4", "--write-a", "50", "--write-b", "2",
             "--keep", "3", "--deadline", int(time.time()) + 6, "--share-a", "50", "--template", tpl, "--out", out)
    assert r.returncode == 33, r.stderr
    ch = json.loads((out / "_chain_SandiaD_C1_1.6_m1_tdac_EDC_cold.json").read_text())
    assert ch["stage_a"]["exit_code"] == 33 and ch["stage_b"]["exit_code"] == 40
    assert "tight не запущен" in ch["stage_b"]["skipped"]
    assert not (out / "SandiaD_C1_1.6_m1_tight_EDC").exists()


def test_c1_subdict_created_and_bad_inputs(foam):
    """C1 пишется в созданный подсловарь RAS.kEpsilonCoeffs (заглушка, как настоящий foamDictionary, падает на -set в
    несуществующий подсловарь); неверные ключи - код 2."""
    env, tpl, out = foam
    r = _run(env, SH, "--c1", "1.52", "--init", "cold", "--setup-only", "--template", tpl, "--out", out, "--name", "FIXTURE_c1")
    assert r.returncode == 0, r.stderr
    assert "C1 1.52;" in (out / "FIXTURE_c1" / "constant" / "turbulenceProperties").read_text()
    for bad in (["--c1", "x"], ["--c1", "1.6", "--mesh", "m3"], ["--c1", "1.6", "--np", "0"]):
        assert _run(env, SH, *bad, "--template", tpl, "--out", out).returncode == 2
    assert _run(dict(env, CALIB_STOP_POLL_S="x"), SH, "--c1", "1.6", "--template", tpl, "--out", out).returncode == 2


@pytest.mark.parametrize("mesh", ["m1", "m2"])
def test_fdab_init_parallel_start_finds_ydefault(foam, mesh):
    """Проба v2 на AWS 04.12.2026: кейсы с --init fdab и --np > 1 упали на старте решателя - «cannot find file
    processor0/0/Ydefault» (decomposePar при startFrom latestTime раскладывает только запись 5000, а в ней нет AR и
    Ydefault). Сценарий кладёт 0.orig/Ydefault в запись старта; в _variant.json - init_fields.ydefault_copied_from."""
    env, tpl, out = foam
    name = f"FIXTURE_fdab_{mesh}"
    r = _run(env, SH, "--c1", "1.52", "--mesh", mesh, "--init", "fdab", "--hot", "2", "--write", "1", "--keep", "2",
             "--np", "2", "--template", tpl, "--out", out, "--name", name)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    d, st, v = _case(out, name)
    assert st["exit_code"] == 0 and st["phase"] == "done"
    assert v["init_fields"]["ydefault_copied_from"] == "0.orig/Ydefault"
    assert (d / "5000" / "Ydefault").is_file() and v["times"]["start"] == 5000
    assert v["run"]["kept_times"] == [5001.0, 5002.0] and v["run"]["sample"] == "ok"


def test_sample_falls_back_to_func(foam):
    """-dict отказал (как у пробы v2 на AWS без -fields): запасной путь -func sampleSandia - функция той же выборки
    файлом system/sampleSandia; блок run - sample ok, sample_how func."""
    env, tpl, out = foam
    env = dict(env, FIXTURE_DICT_BROKEN="1")
    r = _run(env, SH, "--c1", "1.44", "--init", "cold", "--cold", "2", "--hot", "4", "--write", "2", "--template", tpl,
             "--out", out, "--name", "FIXTURE_func")
    assert r.returncode == 0, r.stderr
    d, st, v = _case(out, "FIXTURE_func")
    assert v["run"]["sample"] == "ok" and v["run"]["sample_how"] == "func" and v["run"]["sample_xy_files"] == 2
    assert (d / "postProcessing" / "sampleSandia" / "6" / "Centerline_T.xy").is_file()
    f = (d / "system" / "sampleSandia").read_text()
    assert f.count("Radial_") == 6 and "fields              (T CO CO2 H2 H2O N2 O2 OH CH4 NO NO2 N2O H O);" in f
