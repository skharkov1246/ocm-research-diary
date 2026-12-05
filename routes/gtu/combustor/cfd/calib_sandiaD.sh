#!/bin/bash
# Эталон Sandia Flame D (RANS) до уровня 1 воронки камеры: та же версия OpenFOAM и те же модели, что кейсы L1
# (reactingFoam LTS, k-epsilon, EDC v2005 или PaSR, P1, полный GRI-Mech 3.0 + TDAC) - навык openfoam-combustor,
# разделы 5-6; README камеры, разделы «Калибровка: итог Sandia D» и «Калибровка v2 (план)».
# Запуск из корня клона в окружении OpenFOAM (контейнер opencfd/openfoam-default:2512).
#
# v1 (как прогон 20261203T221510Z-fdab):  bash routes/gtu/combustor/cfd/calib_sandiaD.sh 1.44
#   C1 - позиционный; остальное как в учебнике: холодный старт (setFields), 1500 итераций без химии, с химией
#   до 5000, запись каждые 100, все записи хранятся. Каталог $GTU_OUT/SandiaD_C1_<C1>.
# v2 (пакет jobs_calib_v2.json, make_jobs_l123.py --only calib_v2):
#   bash routes/gtu/combustor/cfd/calib_sandiaD.sh --c1 1.6 --mesh m2 --chem tight --comb PaSR --init fdab \
#        --hot 15000 --write 500 --keep 4 --np 16
# Ключи:
#   --c1 X            C1 модели k-epsilon; пишется явно в RAS.kEpsilonCoeffs.C1 (подсловарь создаётся, если его нет)
#                     и читается обратно; не совпало - код 21. Прогон fdab: -set на несуществующий подсловарь
#                     kEpsilonCoeffs падает (lookupScopedDict, проверено на 1912 и по исходнику v2512), set -e
#                     обрывал сценарий до Allrun - кейс C1 = 1,6 не считался.
#   --mesh m1|m2      m1 - сетка учебника (5170 ячеек); m2 - вдвое мельче по r и z (числа ячеек блоков ×2 по обоим
#                     направлениям, уклоны simpleGrading те же; 20680 ячеек)
#   --chem tdac|tight tdac - как в fdab (ISAT tolerance 0,003; DAC initialSet CO CH4 HO2); tight - ISAT tolerance 1e-4,
#                     scaleFactor NO NO2 N2O 0,1 (допуск доли NO 1e-5), в initialSet DAC добавлены NO NO2 N2O HCN
#   --comb EDC|PaSR   EDC version v2005 (учебник SandiaD_LTS) или PaSR Cmix 1,0 (учебник reverseBurner v2512)
#   --init cold|fdab|case:DIR
#                     cold - 0.orig + setFields + --cold итераций без химии (учебник); fdab - поля записи 5000 прогона
#                     fdab (C1 1,44, m1, tdac, EDC) из репозитория: m1 - копия каталога, m2 - mapFields -consistent;
#                     счёт с химией с времени 5000; case:DIR - последняя запись кейса DIR той же сетки (продолжение:
#                     ступень tight пакета v2 стартует с установившегося решения tdac того же C1, сетки и горения)
#   --cold N          итераций без химии при --init cold (1500, как учебник)
#   --hot N           итераций с химией (после 1500 при cold, после 5000 при fdab, после последней записи DIR при case)
#   --write N         интервал записи (итераций); --keep N - хранить последние N записей (purgeWrite; 0 - все)
#   --np N            процессов MPI (1 - без декомпозиции); decomposePar simple (1 1 N) - слои по оси z (пламя вытянуто
#                     вдоль оси, в каждом слое своя часть фронта - химия делится ровнее, чем у scotch);
#                     reconstructPar хранимых записей
#   --stop-at EPOCH   мягкий срок (секунды Unix): в этот момент stopAt writeNow в controlDict (runTimeModifiable) -
#                     решатель пишет текущую итерацию и выходит штатно; затем stopAt снова endTime (следующая фаза не
#                     делает «1 итерацию»), оставшиеся фазы решателя пропускаются, reconstructPar, блок run в
#                     _variant.json (run.stopped_early, сделанные итерации), выборка. Сторож машины так не убивает кейс
#                     без записи. Опрос срока - раз в $CALIB_STOP_POLL_S с (по умолчанию 20); после срока writeNow
#                     ставится повторно с тем же шагом (решатель не видит правку ближе fileModificationSkew к прошлой)
#   --template DIR    копия учебника на диске (иначе $FOAM_TUTORIALS, иначе gitlab, тег OpenFOAM-v2512)
#   --setup-only      собрать кейс: словари с чтением обратно, blockMesh, checkMesh, начальные поля; без счёта
#   --out DIR         корень выхода (по умолчанию $GTU_OUT, иначе /tmp/sandia)
#   --name NAME       имя каталога кейса (по умолчанию SandiaD_C1_<C1>_<mesh>_<chem>_<comb>; v1 - SandiaD_C1_<C1>)
# Пишет в каталог кейса: _variant.json (запрошено, прочитано обратно из словарей, сетка, начальные поля, времена фаз),
# _status.json (фаза, код), журналы log.* (log.reactingFoam сжат в log.reactingFoam.gz после хвостов), _tails.txt,
# хранимые записи полей, postProcessing/sample/<время>/*.xy (sets, cellPoint) для каждой хранимой записи с химией.
# Коды выхода: 0 - готово (в том числе остановка по сроку с записями с химией: run.stopped_early); 2 - ключи;
# 10 - учебник не получен; 21 - C1; 22 - модель горения; 23 - химия; 24 - blockMesh/checkMesh; 25 - число ячеек;
# 26 - начальные поля; 27 - controlDict/sampleDict; 30 - решатель; 31 - reconstructPar; 32 - выборка sample (блок run
# в _variant.json к этому моменту уже записан); 33 - срок наступил до первой записи с химией. Любой другой код - сбой
# команды вне этих проверок (set -e). Код решателя не теряется: каждый шаг проверяется, код пишется в _status.json.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
COMB_DIR="$(dirname "$HERE")"
FDAB_CASE="$COMB_DIR/calib_aws/20261203T221510Z-fdab/calib-sandiaD/SandiaD_C1_1.44"
FDAB_TIME=5000
GITLAB=https://gitlab.com/openfoam/core/openfoam/-/raw/OpenFOAM-v2512/tutorials/combustion/reactingFoam/RAS/SandiaD_LTS
CELLS_M1=5170                      # blockMeshDict SandiaD_LTS v2512: 5·20 + 5·20 + 5·70 + 1·70 + 5·70 + 60·70
TIGHT_EXTRA_SPECIES="NO NO2 N2O HCN"
TIGHT_SCALED_SPECIES="NO NO2 N2O"

fail() { echo "[calib_sandiaD] ошибка $1: $2" >&2; exit "$1"; }
need() { [ "$2" -ge 2 ] || fail 2 "ключу $1 нужно значение"; }

C1=""; MESH=m1; CHEM=tdac; COMB=EDC; INIT=cold; COLD=1500; HOT=3500; WRITE=100; KEEP=0; NP=1
TEMPLATE=""; SETUP_ONLY=0; OUTROOT="${GTU_OUT:-/tmp/sandia}"; NAME=""; V1=0; STOP_AT=0; INIT_CASE=
if [ $# -ge 1 ] && [[ "$1" =~ ^[0-9]+([.][0-9]+)?$ ]]; then C1="$1"; V1=1; shift; fi
while [ $# -gt 0 ]; do
  case "$1" in
    --c1) need "$1" $#; C1="$2"; shift 2;;
    --mesh) need "$1" $#; MESH="$2"; shift 2;;
    --chem) need "$1" $#; CHEM="$2"; shift 2;;
    --comb) need "$1" $#; COMB="$2"; shift 2;;
    --init) need "$1" $#; INIT="$2"; shift 2;;
    --cold) need "$1" $#; COLD="$2"; shift 2;;
    --hot) need "$1" $#; HOT="$2"; shift 2;;
    --write) need "$1" $#; WRITE="$2"; shift 2;;
    --keep) need "$1" $#; KEEP="$2"; shift 2;;
    --np) need "$1" $#; NP="$2"; shift 2;;
    --template) need "$1" $#; TEMPLATE="$2"; shift 2;;
    --out) need "$1" $#; OUTROOT="$2"; shift 2;;
    --name) need "$1" $#; NAME="$2"; shift 2;;
    --stop-at) need "$1" $#; STOP_AT="$2"; shift 2;;
    --setup-only) SETUP_ONLY=1; shift;;
    *) fail 2 "неизвестный ключ $1";;
  esac
done
[[ "$C1" =~ ^[0-9]+([.][0-9]+)?$ ]] || fail 2 "C1 - число (--c1 1.6 или первым аргументом)"
case "$MESH" in m1|m2) ;; *) fail 2 "--mesh m1|m2";; esac
case "$CHEM" in tdac|tight) ;; *) fail 2 "--chem tdac|tight";; esac
case "$COMB" in EDC|PaSR) ;; *) fail 2 "--comb EDC|PaSR";; esac
case "$INIT" in
  cold|fdab) ;;
  case:?*) INIT_CASE="$(cd "${INIT#case:}" 2>/dev/null && pwd)" || fail 2 "--init $INIT: нет каталога"; INIT=case;;
  *) fail 2 "--init cold|fdab|case:DIR";;
esac
POLL_S="${CALIB_STOP_POLL_S:-20}"
for v in COLD HOT WRITE KEEP NP STOP_AT POLL_S; do [[ "${!v}" =~ ^[0-9]+$ ]] || fail 2 "$v - целое"; done
[ "$NP" -ge 1 ] && [ "$WRITE" -ge 1 ] && [ "$HOT" -ge 1 ] || fail 2 "--np, --write, --hot >= 1"
if [ -z "$NAME" ]; then
  if [ "$V1" = 1 ] && [ "$MESH$CHEM$COMB$INIT" = "m1tdacEDCcold" ]; then NAME="SandiaD_C1_$C1"
  else NAME="SandiaD_C1_${C1}_${MESH}_${CHEM}_${COMB}"; fi
fi
[[ "$NAME" =~ ^[A-Za-z0-9._-]+$ ]] || fail 2 "--name: только [A-Za-z0-9._-]"
if [ "$INIT" = cold ]; then T_START=0; T_HOT0=$COLD
elif [ "$INIT" = fdab ]; then T_START=$FDAB_TIME; T_HOT0=$FDAB_TIME
else    # последняя запись кейса-источника (целое число итераций LTS)
  T_START=$(cd "$INIT_CASE" && ls -d [0-9]* 2>/dev/null | grep -E '^[0-9]+$' | sort -n | tail -n 1)
  [ -n "$T_START" ] && [ "$T_START" -gt 0 ] || fail 2 "--init case:$INIT_CASE: нет записей полей (времён > 0)"
  T_HOT0=$T_START
fi
T_END=$((T_HOT0 + HOT))

D="$OUTROOT/$NAME"
if [ -d "$D" ] && [ -n "$(ls -A "$D")" ]; then fail 2 "каталог кейса $D уже не пуст"; fi
mkdir -p "$D"
PHASE=args
T0=$(date +%s)
PHASES=""
phase() {
  local n; n=$(date +%s)
  PHASES="$PHASES\"$PHASE\": $((n - TP)), "
  TP=$n; PHASE=$1
}
TP=$T0
WATCH_PID=""
STOPPED=0
stop_watch() {   # сторож выходит после текущего foamDictionary (trap в стороже), поэтому его запись не ляжет поверх нашей
  if [ -n "$WATCH_PID" ]; then kill "$WATCH_PID" 2>/dev/null || true; wait "$WATCH_PID" 2>/dev/null || true; WATCH_PID=""; fi
}
on_exit() {
  local rc=$?
  set +e
  stop_watch
  ( cd "$D" && ls log.* >/dev/null 2>&1 && tail -v -n 3 log.* > _tails.txt 2>/dev/null )
  if [ -f "$D/log.reactingFoam" ]; then gzip -f -9 "$D/log.reactingFoam"; fi
  if [ -f "$D/log.reactingFoam.cold" ]; then gzip -f -9 "$D/log.reactingFoam.cold"; fi
  printf '{"case": "%s", "phase": "%s", "exit_code": %d, "wall_s": %d, "phases_s": {%s"%s": %d}}\n' \
    "$NAME" "$PHASE" "$rc" "$(( $(date +%s) - T0 ))" "$PHASES" "$PHASE" "$(( $(date +%s) - TP ))" > "$D/_status.json"
  exit "$rc"
}
trap on_exit EXIT

# --------------------------------------------------------------------------- учебник
phase template
if [ -n "$TEMPLATE" ]; then
  [ -f "$TEMPLATE/system/blockMeshDict" ] || fail 10 "--template $TEMPLATE: нет system/blockMeshDict"
  for p in 0.orig constant system chemkin Allrun Allclean; do [ -e "$TEMPLATE/$p" ] && cp -r "$TEMPLATE/$p" "$D/"; done
  SRC="template:$TEMPLATE"
else
  T="${FOAM_TUTORIALS:-/nonexistent}/combustion/reactingFoam/RAS/SandiaD_LTS"
  if [ -d "$T" ]; then
    cp -r "$T/." "$D/"; SRC="FOAM_TUTORIALS"
  else    # в образе нет учебников - те же файлы v2512 из исходников (gitlab.com/openfoam/core/openfoam)
    for f in Allrun 0.orig/CH4 0.orig/CO 0.orig/CO2 0.orig/G 0.orig/H 0.orig/H2 0.orig/H2O 0.orig/N2 0.orig/O 0.orig/O2 \
             0.orig/OH 0.orig/T 0.orig/U 0.orig/Ydefault 0.orig/alphat 0.orig/epsilon 0.orig/k 0.orig/nut 0.orig/p \
             constant/boundaryRadiationProperties constant/chemistryProperties constant/combustionProperties \
             constant/fvOptions constant/g constant/radiationProperties constant/thermophysicalProperties \
             constant/turbulenceProperties system/blockMeshDict system/controlDict system/fvSchemes system/fvSolution \
             system/sampleDict system/setFieldsDict; do
      mkdir -p "$D/$(dirname "$f")"
      curl -sSf --retry 3 "$GITLAB/$f" -o "$D/$f" || fail 10 "не скачан $f"
    done
    SRC="gitlab OpenFOAM-v2512"
  fi
fi
# полный GRI-Mech 3.0 (53/325, с азотом) вместо урезанного grimech30.dat учебника (36/219, без NO) - навык, разделы 5, 9
cp "$HERE/foam/reactionsGRI" "$HERE/foam/thermo.compressibleGasGRI" "$D/constant/"
[ -f "$D/Allrun" ] && sed -i '/runApplication chemkinToFoam/,+2d' "$D/Allrun"

fd_set() { foamDictionary "$1" -entry "$2" -set "$3" > /dev/null; }
fd_get() { foamDictionary "$1" -entry "$2" -value 2>/dev/null | tr -d '\n' | sed 's/^ *//; s/ *$//'; }
num_eq() { python3 -c 'import sys; a, b = float(sys.argv[1]), float(sys.argv[2]); sys.exit(0 if abs(a - b) <= 1e-9 * max(1.0, abs(b)) else 1)' "$1" "$2" 2>/dev/null; }

# --------------------------------------------------------------------------- C1 (код 21)
phase dicts
TP_F="$D/constant/turbulenceProperties"
[ "$(fd_get "$TP_F" RAS.RASModel)" = "kEpsilon" ] || fail 21 "RAS.RASModel не kEpsilon"
foamDictionary "$TP_F" -entry RAS.kEpsilonCoeffs -add '{}' > /dev/null 2>&1 || fail 21 "подсловарь RAS.kEpsilonCoeffs не создан"
fd_set "$TP_F" RAS.kEpsilonCoeffs.C1 "$C1" || fail 21 "C1 не записан"
GOT_C1=$(fd_get "$TP_F" RAS.kEpsilonCoeffs.C1 || true)
num_eq "$GOT_C1" "$C1" || fail 21 "C1 прочитан обратно как '$GOT_C1', ожидалось $C1"
[ "$(fd_get "$TP_F" RAS.printCoeffs)" = "on" ] || fd_set "$TP_F" RAS.printCoeffs on   # C1 печатается в журнале решателя

# --------------------------------------------------------------------------- модель горения (код 22)
CP_F="$D/constant/combustionProperties"
fd_set "$CP_F" combustionModel "$COMB" || fail 22 "combustionModel не записан"
if [ "$COMB" = EDC ]; then
  foamDictionary "$CP_F" -entry EDCCoeffs -add '{}' > /dev/null 2>&1 || fail 22 "EDCCoeffs"
  fd_set "$CP_F" EDCCoeffs.version v2005 || fail 22 "EDCCoeffs.version"
  [ "$(fd_get "$CP_F" EDCCoeffs.version)" = v2005 ] || fail 22 "EDCCoeffs.version не v2005"
  COMB_COEF="v2005"
else
  foamDictionary "$CP_F" -entry PaSRCoeffs -add '{}' > /dev/null 2>&1 || fail 22 "PaSRCoeffs"
  fd_set "$CP_F" PaSRCoeffs.Cmix 1.0 || fail 22 "PaSRCoeffs.Cmix"
  num_eq "$(fd_get "$CP_F" PaSRCoeffs.Cmix)" 1.0 || fail 22 "PaSRCoeffs.Cmix не 1.0"
  COMB_COEF="Cmix 1.0"
fi
[ "$(fd_get "$CP_F" combustionModel)" = "$COMB" ] || fail 22 "combustionModel прочитан обратно не $COMB"

# --------------------------------------------------------------------------- химия (код 23)
CH_F="$D/constant/chemistryProperties"
[ "$(fd_get "$CH_F" chemistryType.method)" = TDAC ] || fail 23 "chemistryType.method не TDAC"
[ "$(fd_get "$CH_F" tabulation.active)" = on ] || fail 23 "в учебнике табуляция выключена"
[ "$(fd_get "$CH_F" reduction.active)" = on ] || fail 23 "в учебнике редукция выключена"
if [ "$CHEM" = tdac ]; then
  num_eq "$(fd_get "$CH_F" tabulation.tolerance)" 0.003 || fail 23 "tolerance учебника не 0.003 (не как fdab)"
else
  fd_set "$CH_F" tabulation.tolerance 1e-4 || fail 23 "tabulation.tolerance"
  ISET="$(foamDictionary "$CH_F" -entry reduction.initialSet -keywords | tr '\n' ' ')"
  NEWSET="{"; for sp in $ISET $TIGHT_EXTRA_SPECIES; do case " $NEWSET " in *" $sp; "*) ;; *) NEWSET="$NEWSET $sp;";; esac; done
  fd_set "$CH_F" reduction.initialSet "$NEWSET }" || fail 23 "reduction.initialSet"
  for sp in $TIGHT_SCALED_SPECIES; do fd_set "$CH_F" "tabulation.scaleFactor.$sp" 0.1 || fail 23 "scaleFactor.$sp"; done
  num_eq "$(fd_get "$CH_F" tabulation.tolerance)" 1e-4 || fail 23 "tolerance не прочитана обратно"
  for sp in $TIGHT_SCALED_SPECIES; do num_eq "$(fd_get "$CH_F" "tabulation.scaleFactor.$sp")" 0.1 || fail 23 "scaleFactor.$sp"; done
fi
GOT_ISET="$(foamDictionary "$CH_F" -entry reduction.initialSet -keywords | tr '\n' ' ' | sed 's/ *$//')"
if [ "$CHEM" = tight ]; then
  for sp in $TIGHT_EXTRA_SPECIES; do case " $GOT_ISET " in *" $sp "*) ;; *) fail 23 "$sp нет в initialSet";; esac; done
fi
GOT_TOL="$(fd_get "$CH_F" tabulation.tolerance)"

# --------------------------------------------------------------------------- сетка (коды 24, 25)
BM_F="$D/system/blockMeshDict"
if [ "$MESH" = m2 ]; then
  python3 - "$BM_F" <<'PY' || fail 24 "blockMeshDict: блоки не удвоены"
import re, sys
p = sys.argv[1]
s = open(p).read()
n = [0]
def dbl(m):
    n[0] += 1
    return f"{m.group(1)}({2 * int(m.group(2))} {m.group(3)} {2 * int(m.group(4))}){m.group(5)}"
s2 = re.sub(r"(hex\s*\([^()]*\)\s*)\((\d+)\s+(\d+)\s+(\d+)\)(\s*simpleGrading)", dbl, s)
if n[0] != 6:
    sys.exit(f"блоков найдено {n[0]}, ожидалось 6")
open(p, "w").write(s2)
PY
  CELLS_EXP=$((4 * CELLS_M1))
else
  CELLS_EXP=$CELLS_M1
fi
CELLS_DICT=$(python3 - "$BM_F" <<'PY'
import re, sys
s = open(sys.argv[1]).read()
print(sum(int(a) * int(b) * int(c) for a, b, c in
          re.findall(r"hex\s*\([^()]*\)\s*\((\d+)\s+(\d+)\s+(\d+)\)\s*simpleGrading", s)))
PY
)
[ "$CELLS_DICT" = "$CELLS_EXP" ] || fail 25 "по blockMeshDict ячеек $CELLS_DICT, ожидалось $CELLS_EXP"

# --------------------------------------------------------------------------- controlDict, выборка (код 27)
CD_F="$D/system/controlDict"
fd_set "$CD_F" writeInterval "$WRITE" || fail 27 "writeInterval"
fd_set "$CD_F" purgeWrite "$KEEP" || fail 27 "purgeWrite"
fd_set "$CD_F" startFrom latestTime || fail 27 "startFrom"
[ "$(fd_get "$CD_F" deltaT)" = 1 ] || fail 27 "deltaT учебника не 1 (номер итерации LTS = время)"
# sampleDict учебника - словарь старой утилиты sample без functions: postProcess -dict его не исполняет (прогон fdab:
# log.sample без вывода, postProcessing нет). Здесь - объект sets (libs sampling) в functions; наборы те же, что в
# учебнике, с исправленной опечаткой Radial_15 (две компоненты) - навык, раздел 9; поля + NO, NO2, N2O, H, O.
cat > "$D/system/sampleDict" <<'EOF'
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      sampleDict;
}
// Выборка профилей Sandia D: postProcess -dict system/sampleDict -time '<t1>,<t2>,<t3>' (calib_sandiaD.sh)
functions
{
    sample
    {
        type                sets;
        libs                (sampling);
        interpolationScheme cellPoint;
        setFormat           raw;
        fields              (T CO CO2 H2 H2O N2 O2 OH CH4 NO NO2 N2O H O);
        sets
        {
            Centerline { type uniform; axis distance; start (0.00001 0 0); end (0.00001 0 0.500); nPoints 500; }
            Radial_075 { type uniform; axis distance; start (0 0 0.054); end (0.020 0 0.054); nPoints 100; }
            Radial_15  { type uniform; axis distance; start (0 0 0.108); end (0.024 0 0.108); nPoints 100; }
            Radial_30  { type uniform; axis distance; start (0 0 0.216); end (0.042 0 0.216); nPoints 100; }
            Radial_45  { type uniform; axis distance; start (0 0 0.324); end (0.056 0 0.324); nPoints 100; }
            Radial_60  { type uniform; axis distance; start (0 0 0.432); end (0.070 0 0.432); nPoints 100; }
            Radial_75  { type uniform; axis distance; start (0 0 0.54);  end (0.080 0 0.54);  nPoints 100; }
        }
    }
}
EOF
[ "$(fd_get "$D/system/sampleDict" functions.sample.type)" = sets ] || fail 27 "sampleDict не читается"
[ "$(fd_get "$D/system/sampleDict" functions.sample.interpolationScheme)" = cellPoint ] || fail 27 "sampleDict: не cellPoint"
# Поля выборки - ключом -fields: postProcess v2512 с -dict не загружает поля, нужные функции (собирает их только для
# -func/-funcs), и sets падает «Cannot find registered field matching (T CO ...)» (проба v2 на AWS 04.12.2026,
# calib_aws/probe_v2_20261204T064715Z-e42c). Запасной путь - та же функция файлом system/sampleSandia и -func:
# readFunctionObject берёт поля из её записи fields.
SAMPLE_FIELDS="(T CO CO2 H2 H2O N2 O2 OH CH4 NO NO2 N2O H O)"     # тот же список, что в sampleDict выше
grep -qF "fields              $SAMPLE_FIELDS;" "$D/system/sampleDict" || fail 27 "sampleDict: fields не $SAMPLE_FIELDS"
{ printf 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       dictionary;\n    object      sampleSandia;\n}\n'
  sed -n '/^    sample$/,/^    }$/p' "$D/system/sampleDict" | sed '1s/^    sample$/sampleSandia/; s/^    //'
} > "$D/system/sampleSandia"
[ "$(fd_get "$D/system/sampleSandia" sampleSandia.type)" = sets ] || fail 27 "system/sampleSandia не читается"
if [ "$NP" -gt 1 ]; then
  cat > "$D/system/decomposeParDict" <<EOF
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      decomposeParDict;
}
numberOfSubdomains $NP;
method          simple;
simpleCoeffs
{
    n           (1 1 $NP);
}
EOF
fi

cd "$D"
# --------------------------------------------------------------------------- сетка и начальные поля (коды 24-26)
phase mesh
blockMesh > log.blockMesh 2>&1 || fail 24 "blockMesh"
checkMesh > log.checkMesh 2>&1 || fail 24 "checkMesh"
grep -q "Mesh OK" log.checkMesh || fail 24 "checkMesh: нет «Mesh OK»"
CELLS_MESH=$(awk '/^ *cells:/ {print $2; exit}' log.checkMesh)
[ "$CELLS_MESH" = "$CELLS_EXP" ] || fail 25 "checkMesh: ячеек $CELLS_MESH, ожидалось $CELLS_EXP"

phase init
rm -rf 0 && cp -r 0.orig 0
INIT_NOTE=""
if [ "$INIT" = cold ]; then
  setFields > log.setFields 2>&1 || fail 26 "setFields"
  INIT_NOTE="0.orig + setFields (учебник)"
elif [ "$INIT" = fdab ]; then    # только fdab: при case:DIR запись 5000 fdab не копируется (была лишней в кейсе tight)
  [ -f "$FDAB_CASE/$FDAB_TIME/T" ] || fail 26 "нет полей fdab $FDAB_CASE/$FDAB_TIME"
  FDAB_CELLS=$(sed -n 's/.*nCells: *\([0-9]*\).*/\1/p' "$FDAB_CASE/constant/polyMesh/owner" | head -n 1)
  [ "$FDAB_CELLS" = "$CELLS_M1" ] || fail 26 "сетка fdab: nCells '$FDAB_CELLS', ожидалось $CELLS_M1"
  if [ "$MESH" = m1 ]; then
    cp -r "$FDAB_CASE/$FDAB_TIME" "./$FDAB_TIME"
    rm -rf "./$FDAB_TIME/uniform/functionObjects"
    INIT_NOTE="копия записи $FDAB_TIME прогона fdab (та же сетка m1)"
  else
    fd_set "$CD_F" startFrom startTime; fd_set "$CD_F" startTime "$FDAB_TIME"
    mapFields "$FDAB_CASE" -sourceTime "$FDAB_TIME" -consistent > log.mapFields 2>&1 || fail 26 "mapFields"
    fd_set "$CD_F" startFrom latestTime; fd_set "$CD_F" startTime 0
    INIT_NOTE="mapFields -consistent записи $FDAB_TIME прогона fdab (m1 -> m2)"
  fi
  [ -f "./$FDAB_TIME/T" ] && [ -f "./$FDAB_TIME/U" ] && [ -f "./$FDAB_TIME/NO" ] || fail 26 "в $FDAB_TIME нет T, U или NO"
fi
if [ "$INIT" = case ]; then
  SRC_CELLS=$(sed -n 's/.*nCells: *\([0-9]*\).*/\1/p' "$INIT_CASE/constant/polyMesh/owner" 2>/dev/null | head -n 1)
  [ "$SRC_CELLS" = "$CELLS_EXP" ] || fail 26 "сетка кейса-источника: nCells '$SRC_CELLS', ожидалось $CELLS_EXP"
  if [ -f "$INIT_CASE/_variant.json" ]; then
    SRC_MESH=$(python3 -c 'import json, sys; print(json.load(open(sys.argv[1]))["requested"]["mesh"])' "$INIT_CASE/_variant.json")
    [ "$SRC_MESH" = "$MESH" ] || fail 26 "кейс-источник на сетке $SRC_MESH, запрошена $MESH"
  fi
  rm -rf "./$T_START"; cp -r "$INIT_CASE/$T_START" "./$T_START"
  rm -rf "./$T_START/uniform/functionObjects"
  [ -f "./$T_START/T" ] && [ -f "./$T_START/U" ] && [ -f "./$T_START/NO" ] || fail 26 "в $T_START кейса-источника нет T, U или NO"
  INIT_NOTE="копия последней записи $T_START кейса $(basename "$INIT_CASE") (та же сетка $MESH)"
fi
# Ydefault - в запись старта (проба v2 на AWS 04.12.2026: 2 из 3 кейсов с --init fdab упали на старте решателя:
# «cannot find file processor0/0/Ydefault»). Решатель пишет в записи только виды с файлом, Ydefault и AR (в записях
# fdab его нет) в них не попадают; вид без файла строится из Ydefault, который ищется в записи старта, constant и 0/.
# При startFrom latestTime decomposePar раскладывает только запись старта - в processor*/ нет 0/. Воспроизведено на
# apt-1912 (2 процесса, запись 5000 fdab); с этой копией итерация 5001 проходит.
YDEF_NOTE=None    # вставляется в код Python блока _variant.json
if [ "$INIT" != cold ]; then
  if [ ! -f "./$T_START/Ydefault" ]; then
    [ -f 0.orig/Ydefault ] || fail 26 "нет 0.orig/Ydefault: виды без файла в записи $T_START не из чего построить"
    cp 0.orig/Ydefault "./$T_START/Ydefault"
    YDEF_NOTE='"0.orig/Ydefault"'
  fi
fi
FDAB_T_SHA=""
[ "$INIT" = fdab ] && FDAB_T_SHA=$(sha256sum "$FDAB_CASE/$FDAB_TIME/T" | cut -d' ' -f1)
SRC_T_SHA=""
[ "$INIT" = case ] && SRC_T_SHA=$(sha256sum "$INIT_CASE/$T_START/T" | cut -d' ' -f1)

write_variant() {   # $1 - состояние: setup | run
  python3 - "$D" "$1" <<PY
import json, os, sys
d, state = sys.argv[1], sys.argv[2]
v = {"schema": "sandiaD_variant/1", "case": "$NAME", "state": state, "mode": "v1" if $V1 and "$NAME" == "SandiaD_C1_$C1" else "v2",
     "requested": {"C1": float("$C1"), "mesh": "$MESH", "chem": "$CHEM", "comb": "$COMB", "init": "$INIT",
                   "init_case": os.path.basename("$INIT_CASE") or None,
                   "cold_iters": $COLD if "$INIT" == "cold" else 0, "hot_iters": $HOT, "write_interval": $WRITE,
                   "keep_writes": $KEEP, "np": $NP},
     "times": {"start": $T_START, "chemistry_from": $T_HOT0, "end": $T_END},
     "readback": {"C1": float("$GOT_C1"), "combustionModel": "$COMB", "combustion_coeffs": "$COMB_COEF",
                  "tabulation_tolerance": float("$GOT_TOL"), "initialSet": "$GOT_ISET".split(),
                  "scaleFactor_N_species": 0.1 if "$CHEM" == "tight" else None},
     "mesh": {"cells_expected": $CELLS_EXP, "cells_blockMeshDict": $CELLS_DICT, "cells_checkMesh": $CELLS_MESH},
     "init_fields": {"how": "$INIT_NOTE", "fdab_T_sha256": "$FDAB_T_SHA" or None,
                     "fdab_case": "routes/gtu/combustor/calib_aws/20261203T221510Z-fdab/calib-sandiaD/SandiaD_C1_1.44"
                     if "$INIT" == "fdab" else None,
                     "source_case": os.path.basename("$INIT_CASE") or None, "source_time": $T_START if "$INIT" == "case" else None,
                     "source_T_sha256": "$SRC_T_SHA" or None, "ydefault_copied_from": $YDEF_NOTE},
     "template": "$SRC", "openfoam": os.environ.get("WM_PROJECT_VERSION"), "host_nproc": os.cpu_count(),
     "script": "routes/gtu/combustor/cfd/calib_sandiaD.sh"}
p = os.path.join(d, "_variant.json")
if os.path.exists(p):
    old = json.load(open(p))
    v["run"] = old.get("run")
json.dump(v, open(p, "w"), ensure_ascii=False, indent=1)
PY
}
write_variant setup
if [ "$SETUP_ONLY" = 1 ]; then
  phase done
  echo "[calib_sandiaD] $NAME: кейс собран (--setup-only): C1 $GOT_C1, $COMB ($COMB_COEF), химия $CHEM (tolerance $GOT_TOL;" \
       "initialSet $GOT_ISET), сетка $CELLS_MESH ячеек, начальные поля: ${INIT_NOTE}"
  exit 0
fi

# --------------------------------------------------------------------------- счёт (коды 30, 31)
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
solve() {   # $1 - журнал
  if [ "$NP" -gt 1 ]; then
    mpirun --bind-to none --oversubscribe -np "$NP" reactingFoam -parallel > "$1" 2>&1
  else
    reactingFoam > "$1" 2>&1
  fi
}
if [ "$NP" -gt 1 ]; then
  phase decompose
  decomposePar -force > log.decomposePar 2>&1 || fail 30 "decomposePar"
fi
if [ "$STOP_AT" -gt 0 ]; then    # мягкий срок: штатная запись и выход решателя до сторожа машины
  # writeNow ставится повторно раз в POLL_S, пока сторож не снят: решатель (fileModificationChecking timeStamp*)
  # замечает правку controlDict, только если она позже прошлой правки больше чем на fileModificationSkew (10 с в
  # etc/controlDict); срок в первые 10 с после fd_set фазы иначе теряется (проба на apt-1912 04.12.2026: срок через
  # 3 с после старта фазы без химии - решатель досчитал до endTime). Повтор чинит и гонку с fd_set фазы.
  ( SP=""; trap '[ -n "$SP" ] && kill "$SP" 2>/dev/null; exit 0' TERM
    while [ "$(date +%s)" -lt "$STOP_AT" ]; do sleep "$POLL_S" & SP=$!; wait "$SP"; done
    while :; do
      if foamDictionary system/controlDict -entry stopAt -set writeNow > /dev/null 2>&1; then
        [ -f _stopped_at ] || date +%s > _stopped_at
      fi
      sleep "$POLL_S" & SP=$!; wait "$SP"
    done ) &
  WATCH_PID=$!
fi
after_solve() {   # срок наступил во время фазы: stopAt обратно endTime, оставшиеся фазы решателя не запускаются
  if [ -f _stopped_at ]; then
    STOPPED=1
    stop_watch
    fd_set "$CD_F" stopAt endTime || fail 27 "stopAt не возвращён в endTime"
  fi
}
if [ "$INIT" = cold ]; then
  phase cold
  fd_set "$CD_F" endTime "$COLD"; fd_set constant/chemistryProperties chemistry off
  solve log.reactingFoam.cold || fail 30 "reactingFoam без химии"
  grep -q "^End" log.reactingFoam.cold || fail 30 "журнал решателя без химии без End"
  after_solve
fi
if [ "$STOPPED" = 0 ]; then
  phase hot
  fd_set "$CD_F" endTime "$T_END"; fd_set constant/chemistryProperties chemistry on
  [ "$(fd_get constant/chemistryProperties chemistry)" = on ] || fail 30 "химия не включилась"
  solve log.reactingFoam || fail 30 "reactingFoam с химией"
  grep -q "^End" log.reactingFoam || fail 30 "журнал решателя без End"
  after_solve
else
  echo "[calib_sandiaD] $NAME: срок наступил в фазе без химии - фаза с химией не запускается" >&2
fi
stop_watch
[ "$(fd_get "$CD_F" stopAt)" = endTime ] || fd_set "$CD_F" stopAt endTime || fail 27 "stopAt не возвращён в endTime"
if [ "$NP" -gt 1 ]; then
  phase reconstruct
  reconstructPar -newTimes > log.reconstructPar 2>&1 || fail 31 "reconstructPar"
  for p in processor*; do rm -rf "$p"/[0-9]* "$p/constant"; done     # остаются processor*/TDAC (журналы химии)
fi

# --------------------------------------------------------------------------- итог счёта в _variant.json (до выборки)
phase record
TIMES=$( (ls -d [0-9]* 2>/dev/null || true) | awk -v t0="$T_HOT0" '$1 ~ /^[0-9]+([.][0-9]+)?$/ && $1 + 0 > t0 + 0' \
         | sort -n | tr '\n' ',' | sed 's/,$//')
run_record() {   # $1 - состояние выборки: pending | ok:<число *.xy> | failed
  python3 - "$D" "$TIMES" "$T_END" "$STOP_AT" "$STOPPED" "$1" <<'PY'
import json, os, re, sys
d, times, t_end, stop_at, stopped, sample = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), sys.argv[5], sys.argv[6]
p = os.path.join(d, "_variant.json")
v = json.load(open(p))
lp = next((os.path.join(d, f) for f in ("log.reactingFoam", "log.reactingFoam.cold") if os.path.exists(os.path.join(d, f))), None)
log = open(lp, errors="replace").read(400_000) if lp else ""
m = re.search(r"kEpsilonCoeffs\s*\{[^}]*?\bC1\s+([-\d.eE+]+)\s*;", log)
kept = [float(t) for t in times.split(",")] if times else []
sa = os.path.join(d, "_stopped_at")
v["run"] = {"kept_times": kept, "C1_printed_in_log": float(m.group(1)) if m else None,
            "last_time": kept[-1] if kept else None, "end_time_requested": t_end,
            "stop_at_requested": stop_at or None,
            "stopped_at": int(open(sa).read().split()[0]) if os.path.exists(sa) else None,
            "stopped_early": stopped == "1" and (not kept or kept[-1] < t_end),
            "hot_phase_run": os.path.exists(os.path.join(d, "log.reactingFoam")),
            "sample": "ok" if sample.startswith("ok:") else sample,
            "sample_xy_files": int(sample.split(":")[1]) if sample.startswith("ok:") else 0,
            "sample_how": (sample.split(":") + [None, None])[2] if sample.startswith("ok:") else None}
json.dump(v, open(p, "w"), ensure_ascii=False, indent=1)
PY
}
run_record pending
if [ -z "$TIMES" ]; then
  [ "$STOPPED" = 1 ] && fail 33 "срок наступил до первой записи с химией (после времени $T_HOT0 записей нет)"
  fail 32 "нет записей с химией"
fi

# --------------------------------------------------------------------------- выборка по хранимым записям с химией (код 32)
phase sample
nxy() { find postProcessing -name '*.xy' 2>/dev/null | wc -l; }
SAMPLE_HOW=dict
if ! postProcess -dict system/sampleDict -fields "$SAMPLE_FIELDS" -time "$TIMES" > log.sample 2>&1 || [ "$(nxy)" -eq 0 ]; then
  SAMPLE_HOW=func
  echo "[calib_sandiaD] $NAME: postProcess -dict не дал *.xy (log.sample) - запасной путь -func sampleSandia" >&2
  if ! postProcess -func sampleSandia -time "$TIMES" > log.sample.func 2>&1; then
    run_record failed; fail 32 "postProcess sample, оба пути (профили считаются по полям, sandiaD_check.py)"
  fi
fi
NXY=$(nxy)
if [ "$NXY" -eq 0 ]; then run_record failed; fail 32 "postProcess sample не записал *.xy"; fi
run_record "ok:$NXY:$SAMPLE_HOW"
phase done
echo "[calib_sandiaD] $NAME: готово, записи $TIMES$([ "$STOPPED" = 1 ] && echo " (остановлено по сроку)")"
