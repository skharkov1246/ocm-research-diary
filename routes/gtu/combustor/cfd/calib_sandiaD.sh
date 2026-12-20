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
# v3 (README камеры, «Калибровка v3»; пакеты jobs_calib_v3*.json):
#   bash routes/gtu/combustor/cfd/calib_sandiaD.sh --calib v3 --turb kEpsilon --c1 1.52 --mesh m3g --chem tdac \
#        --init fdab --hot 8000 --write 500 --keep 5 --np 32
#   Шаблон v3 (T1-T7): вход на срезе z = 0 без трубы и канала пилота, профили U, k струи и пилота по LDV TUD
#   (cfd/sandiaD_inlet.py), спутный поток I 1 %, L 5 мм, NO пилота 4,8e-6, излучение без O2/N2 и Trad 291 K на
#   inletAir/outlet/wallOutside, область до z = 650 мм (cfd/sandiaD_mesh.py), выборка по оси до x/d 90, maxDeltaT 3e-4
#   (fvSolution PIMPLE - там его читает LTS учебника), только EDC. Без --calib v3 всё как v2 (вывод байт в байт).
#   Каталог по умолчанию SandiaD3_<kE|kEP|LS|RKE>_C1_<C1|na>_<сетка>_<химия>_<EDC05|EDC81>.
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
# Только с --calib v3 (иначе код 2); каждый сверяется чтением обратно (foamDictionary), расхождение - код 21 (EDC - 22):
#   --calib v2|v3     шаблон (v2 по умолчанию; --template - копия учебника, поэтому ключ шаблона другой)
#   --turb kEpsilon|kEpsilonPope|LaunderSharmaKE|realizableKE
#                     RAS.RASModel и RAS.<модель>Coeffs.C1; kEpsilonPope - kEpsilon + coded fvOption (поправка Pope,
#                     Cε3 0,79); LaunderSharmaKE - стенки k = ε = 1e-10, nutLowReWallFunction; realizableKE - без C1
#                     (--c1 - код 21)
#   --edc v2005|v1981 EDCCoeffs.version (v2005 по умолчанию)
#   --mesh m2p|m3g|m4g|m3t|m3a|m3v  сетка v3 (m3g по умолчанию; числа ячеек - sandiaD_mesh.py, пишутся в _variant.json);
#                     m3t - m3g без хвоста z > 0,4987 м (ряды 0-293, cfd/sandiaD_mesh3.py; проба 3, R3): вход - как у m3g;
#                     m3a - ось конечного радиуса 0,02 мм, патч axis symmetryPlane (проба 4, H4 грань): запись axis во
#                     все поля 0.orig (sandiaD_mesh3.py --axis-bc, читается обратно, код 26), ось выборки Centerline -
#                     x 3e-5 м (внутри первой ячейки), --init cold не принимается (точки flameProbes оси вне сетки);
#                     m3v - две первые ячейки струи m3g слиты (проба 4, H4 объём); вход обеих - как у m3g
#   --coflow tnf|v2   спутный поток: tnf - I 1 %, L 5 мм; v2 - как учебник (I 4,71 %, L 19,7 мм)
#   --pilot tud|bulk  пилот: tud - профиль LDV; bulk - однородный 11,4 м/с, I 6,28 % (v2)
#   --max-dt X        PIMPLE.maxDeltaT (3e-4 по умолчанию)
#   --rdt-damping X   PIMPLE.rDeltaTDampingCoeff (0 < X ≤ 1; шаблон - 1, без демпфирования): рост локального шага LTS не
#                     больше 1/(1 - X) за итерацию (0,5 - ×2; 1 - без ограничения; уменьшение не ограничено; setRDeltaT.H
#                     reactingFoam, с третьей итерации после старта) (проба 3, R11, H5 - мода оси); читается обратно числом
#                     (код 21); имя по умолчанию - хвост _rd<X>
#   --n-outer N       PIMPLE.nOuterCorrectors (целое ≥ 1; шаблон - 1): внешних корректоров p-U-h-Y на итерацию (химия -
#                     в каждом, цена около ×N - оценка; проба 3, R11); читается обратно (код 21); хвост _no<N>
#   --max-co X        PIMPLE.maxCo (0 < X ≤ 1 без порядка; шаблон - 0,15): потолок числа Куранта локального шага LTS
#                     (проба 4, H5 тесное: шаг осевых ячеек ограничен Курантом); читается обратно всегда (код 21,
#                     readback.maxCo); хвост _mc<X>
#   --log-bound N     журнал решателя через cfd/log_bound.py: на шаг времени - первые N блоков предупреждений каждого
#                     вида (absorptionCoeffs, janafThermo) как есть, остальные - счётом в строке [log_bound] (числа
#                     счёта не меняет; проба 4 - журналы R8, R9 пробы 3 по 5-6 ГБ); итог - _bound_log.reactingFoam*.json;
#                     код решателя - его собственный (PIPESTATUS), сбой фильтра - _log_bound_rc, а не код 30
#                     Оба ключа читаются обратно всегда (v3): в _v3_readback.tsv и readback.rDeltaTDampingCoeff,
#                     readback.nOuterCorrectors _variant.json
#   --init fdab|map:DIR:TIME|case:DIR|cold
#                     fdab - mapFields записи 5000 прогона fdab на сетку v3; map:DIR:TIME - mapFields записи TIME кейса DIR
#                     (несовпадающие сетки: B5 m4g от поля m3g); case:DIR - копия последней записи кейса той же сетки;
#                     cold - 0.orig + setFields учебника и --cold итераций без химии (v3: коробка setFieldsDict - трубка
#                     z < 0 учебника, на сетках v3 ячеек не выбирает; число выбранных - в начальных полях _variant.json)
#   --turb kEpsilonPope под root (контейнер раннера - --user 0:0): dynamicCode v2512 не собирает код кейса под euid 0
#                     (dynamicCode::checkSecurity, isAdministrator() до allowSystemOperations) - решатель идёт от
#                     непривилегированного пользователя CALIB_SOLVER_USER (foamrun; нет - useradd): chown каталога кейса
#                     после decomposePar, setpriv --reuid/--regid --clear-groups; до счёта - wmake, g++|c++, setpriv,
#                     заголовки $FOAM_SRC (finiteVolume/lnInclude fvCFD.H и fvc.H, OpenFOAM и meshTools lnInclude),
#                     проба записи, запуска wmake и чтения заголовков от этого пользователя (нет - код 28). CALIB_EUID -
#                     подмена id -u (тесты)
#   --isat-tau-width W  окно ISAT по времени интегрирования (с; у EDC - tau*): полуширина EOA вдоль deltaT =
#                     tolerance × scaleFactor.deltaT (chemPointISAT.C l.286-310, v2512) - пишется
#                     tabulation.scaleFactor.deltaT = W / tolerance (tdac 6e-6 -> 2e-3, tight -> 0,06), читается обратно
#                     числом (код 23); имя по умолчанию - хвост _tw<W>; вместе с --frozen - код 2 (проба 2, Q3)
#   --frozen          фаза с химией идёт с chemistry off (поток от отображённого горячего поля без химии; проба 2, Q4);
#                     словарь проверяется до счёта (код 30; чтение - readback.chemistry_chemcheck), после счёта -
#                     run.hot_chemistry_dict; имя по умолчанию - хвост _frz
#   --diag            fieldMinMax v3minmax в controlDict (T U p k epsilon Qdot, location yes, каждая итерация): в журнале
#                     решателя - значение и место min/max (разбор - sandiaD_probe_digest.py); числа счёта не меняет
# v3 и --init cold:   functions.flameProbes (probes, T каждые 10 итераций в точках sandiaD_probe3_digest.py
#                     --probe-locations: ось и r/D 0,1-2,5 при z/D 7,5-45 и z 0,37118 м) - приход пламени наблюдаемо
#                     (проба 3, R1); число точек читается обратно (код 27); числа счёта не меняет
# Пишет в каталог кейса: _variant.json (запрошено, прочитано обратно из словарей, сетка, начальные поля, времена фаз;
# v3 - и readback.chemistry_chemcheck: словарь химии, прочитанный после проверки chemcheck до счёта, foamDictionary и
# файлом - есть на всех путях после chemcheck, в том числе при сбое решателя, когда блока run нет),
# _status.json (фаза, код), журналы log.* (log.reactingFoam сжат в log.reactingFoam.gz после хвостов), _tails.txt,
# хранимые записи полей, postProcessing/sample/<время>/*.xy (sets, cellPoint) для каждой хранимой записи с химией.
# Коды выхода: 0 - готово (в том числе остановка по сроку с записями с химией: run.stopped_early); 2 - ключи;
# 10 - учебник не получен; 21 - C1; 22 - модель горения; 23 - химия; 24 - blockMesh/checkMesh; 25 - число ячеек;
# 26 - начальные поля; 27 - controlDict/sampleDict (v3: и fvSolution); 30 - решатель (фаза chemcheck - проверка словаря
# химии до счёта и, v3, запись её чтения в _variant.json; hot - счёт); 31 - reconstructPar; 32 - выборка sample (блок run
# в _variant.json к этому моменту уже записан); 33 - срок наступил до первой записи с химией; 28 - решатель с кодом кейса
# (kEpsilonPope) под root, а непривилегированный не готов (нет wmake, g++, setpriv, заголовков $FOAM_SRC, пользователя,
# записи или запуска wmake от него). Любой другой код - сбой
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
CALIB=v2; TURB=""; EDCV=""; COFLOW=""; PILOT=""; MAXDT=""; MESH_SET=0; V3_KEYS=""; MAP_TIME=""; GOT_MAXDT=""; TT=""
TAUW=""; HOTCHEM=on; DIAG=0; GOT_TAU=""; GOT_TAUSF=""; RDTD=""; NOUT=""; GOT_RDTD=""; GOT_NOUT=""
MAXCO=""; GOT_MAXCO=""; LOGB=""; SAMPLE_X=0.00001
if [ $# -ge 1 ] && [[ "$1" =~ ^[0-9]+([.][0-9]+)?$ ]]; then C1="$1"; V1=1; shift; fi
while [ $# -gt 0 ]; do
  case "$1" in
    --c1) need "$1" $#; C1="$2"; shift 2;;
    --mesh) need "$1" $#; MESH="$2"; MESH_SET=1; shift 2;;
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
    --calib) need "$1" $#; CALIB="$2"; shift 2;;
    --turb) need "$1" $#; TURB="$2"; V3_KEYS="$V3_KEYS $1"; shift 2;;
    --edc) need "$1" $#; EDCV="$2"; V3_KEYS="$V3_KEYS $1"; shift 2;;
    --coflow) need "$1" $#; COFLOW="$2"; V3_KEYS="$V3_KEYS $1"; shift 2;;
    --pilot) need "$1" $#; PILOT="$2"; V3_KEYS="$V3_KEYS $1"; shift 2;;
    --max-dt) need "$1" $#; MAXDT="$2"; V3_KEYS="$V3_KEYS $1"; shift 2;;
    --rdt-damping) need "$1" $#; RDTD="$2"; V3_KEYS="$V3_KEYS $1"; shift 2;;
    --n-outer) need "$1" $#; NOUT="$2"; V3_KEYS="$V3_KEYS $1"; shift 2;;
    --max-co) need "$1" $#; MAXCO="$2"; V3_KEYS="$V3_KEYS $1"; shift 2;;
    --log-bound) need "$1" $#; LOGB="$2"; V3_KEYS="$V3_KEYS $1"; shift 2;;
    --isat-tau-width) need "$1" $#; TAUW="$2"; V3_KEYS="$V3_KEYS $1"; shift 2;;
    --frozen) HOTCHEM=off; V3_KEYS="$V3_KEYS $1"; shift;;
    --diag) DIAG=1; V3_KEYS="$V3_KEYS $1"; shift;;
    *) fail 2 "неизвестный ключ $1";;
  esac
done
case "$CALIB" in v2|v3) ;; *) fail 2 "--calib v2|v3";; esac
if [ "$CALIB" = v3 ]; then
  [ "$V1" = 0 ] || fail 2 "--calib v3: C1 - ключом --c1"
  TURB=${TURB:-kEpsilon}; EDCV=${EDCV:-v2005}; COFLOW=${COFLOW:-tnf}; PILOT=${PILOT:-tud}; MAXDT=${MAXDT:-3e-4}
  [ "$MESH_SET" = 1 ] || MESH=m3g
  case "$TURB" in
    kEpsilon) TT=kE; RASM=kEpsilon;; kEpsilonPope) TT=kEP; RASM=kEpsilon;;
    LaunderSharmaKE) TT=LS; RASM=LaunderSharmaKE;; realizableKE) TT=RKE; RASM=realizableKE;;
    *) fail 2 "--turb kEpsilon|kEpsilonPope|LaunderSharmaKE|realizableKE";;
  esac
  if [ "$TT" = RKE ]; then [ -z "$C1" ] || fail 21 "realizableKE: C1 не задаётся (у модели нет C1), --c1 $C1"
  else [[ "$C1" =~ ^[0-9]+([.][0-9]+)?$ ]] || fail 2 "C1 - число (--c1 1.52)"; fi
  case "$MESH" in m2p|m3g|m4g|m3t|m3a|m3v) ;; *) fail 2 "--calib v3: --mesh m2p|m3g|m4g|m3t|m3a|m3v";; esac
  if [ "$MESH" = m3a ] && [ "$INIT" = cold ]; then
    fail 2 "--mesh m3a и --init cold: точки flameProbes оси (x 1e-5 м) - вне сетки с осью r0 0,02 мм"
  fi
  case "$EDCV" in v2005|v1981) ;; *) fail 2 "--edc v2005|v1981";; esac
  case "$COFLOW" in tnf|v2) ;; *) fail 2 "--coflow tnf|v2";; esac
  case "$PILOT" in tud|bulk) ;; *) fail 2 "--pilot tud|bulk";; esac
  [[ "$MAXDT" =~ ^[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$ ]] || fail 2 "--max-dt - число"
  if [ -n "$RDTD" ]; then
    # без «+» и «-» в порядке: значение идёт в имя кейса (_rd<X>)
    [[ "$RDTD" =~ ^[0-9]+([.][0-9]+)?$ ]] || fail 2 "--rdt-damping - число 0 < X ≤ 1 без порядка (0.5)"
    python3 -c 'import sys; x = float(sys.argv[1]); sys.exit(0 if 0 < x <= 1 else 1)' "$RDTD" \
      || fail 2 "--rdt-damping: 0 < X ≤ 1 (1 - без демпфирования)"
  fi
  if [ -n "$NOUT" ]; then
    [[ "$NOUT" =~ ^[0-9]+$ ]] && [ "$NOUT" -ge 1 ] || fail 2 "--n-outer - целое ≥ 1"
  fi
  if [ -n "$MAXCO" ]; then
    # без порядка: значение идёт в имя кейса (_mc<X>)
    [[ "$MAXCO" =~ ^[0-9]+([.][0-9]+)?$ ]] || fail 2 "--max-co - число 0 < X ≤ 1 без порядка (0.075)"
    python3 -c 'import sys; x = float(sys.argv[1]); sys.exit(0 if 0 < x <= 1 else 1)' "$MAXCO" \
      || fail 2 "--max-co: 0 < X ≤ 1"
  fi
  if [ -n "$LOGB" ]; then
    [[ "$LOGB" =~ ^[0-9]+$ ]] && [ "$LOGB" -ge 1 ] || fail 2 "--log-bound - целое ≥ 1"
  fi
  if [ -n "$TAUW" ]; then
    # без «+» в порядке: значение идёт в имя кейса (_tw<W>, [A-Za-z0-9._-])
    [[ "$TAUW" =~ ^[0-9]+([.][0-9]+)?([eE]-?[0-9]+)?$ ]] || fail 2 "--isat-tau-width - число без «+» (с; 6e-6)"
    if [[ "$TAUW" =~ ^0+([.]0+)?([eE].*)?$ ]]; then fail 2 "--isat-tau-width > 0"; fi
    [ "$HOTCHEM" = on ] || fail 2 "--frozen и --isat-tau-width вместе: без химии окна ISAT нет"
  fi
  [ "$COMB" = EDC ] || fail 2 "--calib v3: только EDC (T7)"
else
  [ -z "$V3_KEYS" ] || fail 2 "ключи${V3_KEYS} - только с --calib v3"
  RASM=kEpsilon
[[ "$C1" =~ ^[0-9]+([.][0-9]+)?$ ]] || fail 2 "C1 - число (--c1 1.6 или первым аргументом)"
case "$MESH" in m1|m2) ;; *) fail 2 "--mesh m1|m2";; esac
fi
case "$CHEM" in tdac|tight) ;; *) fail 2 "--chem tdac|tight";; esac
case "$COMB" in EDC|PaSR) ;; *) fail 2 "--comb EDC|PaSR";; esac
case "$INIT" in
  cold|fdab) ;;
  case:?*) INIT_CASE="$(cd "${INIT#case:}" 2>/dev/null && pwd)" || fail 2 "--init $INIT: нет каталога"; INIT=case;;
  map:?*:?*) [ "$CALIB" = v3 ] || fail 2 "--init map:DIR:TIME - только с --calib v3"
    MAP_TIME="${INIT##*:}"; MAP_DIR="${INIT#map:}"; MAP_DIR="${MAP_DIR%:*}"
    [[ "$MAP_TIME" =~ ^[0-9]+$ ]] || fail 2 "--init map:DIR:TIME - TIME целое"
    INIT_CASE="$(cd "$MAP_DIR" 2>/dev/null && pwd)" || fail 2 "--init $INIT: нет каталога"; INIT=map;;
  *) fail 2 "--init cold|fdab|case:DIR";;
esac
REQ_INIT=$INIT
if [ "$CALIB" = v3 ] && [ "$INIT" = fdab ]; then INIT=map; INIT_CASE=$FDAB_CASE; MAP_TIME=$FDAB_TIME; fi  # v3: сетка другая
POLL_S="${CALIB_STOP_POLL_S:-20}"
for v in COLD HOT WRITE KEEP NP STOP_AT POLL_S; do [[ "${!v}" =~ ^[0-9]+$ ]] || fail 2 "$v - целое"; done
[ "$NP" -ge 1 ] && [ "$WRITE" -ge 1 ] && [ "$HOT" -ge 1 ] || fail 2 "--np, --write, --hot >= 1"
if [ -z "$NAME" ] && [ "$CALIB" = v3 ]; then
  NAME="SandiaD3_${TT}_C1_${C1:-na}_${MESH}_${CHEM}_EDC${EDCV: -2}"
  if [ -n "$TAUW" ]; then NAME="${NAME}_tw$TAUW"; fi
  if [ "$HOTCHEM" = off ]; then NAME="${NAME}_frz"; fi
  if [ -n "$RDTD" ]; then NAME="${NAME}_rd$RDTD"; fi
  if [ -n "$NOUT" ]; then NAME="${NAME}_no$NOUT"; fi
  if [ -n "$MAXCO" ]; then NAME="${NAME}_mc$MAXCO"; fi
fi
if [ -z "$NAME" ]; then
  if [ "$V1" = 1 ] && [ "$MESH$CHEM$COMB$INIT" = "m1tdacEDCcold" ]; then NAME="SandiaD_C1_$C1"
  else NAME="SandiaD_C1_${C1}_${MESH}_${CHEM}_${COMB}"; fi
fi
[[ "$NAME" =~ ^[A-Za-z0-9._-]+$ ]] || fail 2 "--name: только [A-Za-z0-9._-]"
if [ "$INIT" = cold ]; then T_START=0; T_HOT0=$COLD
elif [ "$INIT" = fdab ]; then T_START=$FDAB_TIME; T_HOT0=$FDAB_TIME
elif [ "$INIT" = map ]; then T_START=$MAP_TIME; T_HOT0=$MAP_TIME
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
if [ "$CALIB" = v3 ]; then      # модель турбулентности v3: RASModel и <модель>Coeffs.C1 (у realizableKE C1 нет)
  fd_set "$TP_F" RAS.RASModel "$RASM" || fail 21 "RAS.RASModel не записан"
  [ "$(fd_get "$TP_F" RAS.RASModel)" = "$RASM" ] || fail 21 "RAS.RASModel прочитан обратно не $RASM"
  GOT_C1=""
  if [ -n "$C1" ]; then
    foamDictionary "$TP_F" -entry "RAS.${RASM}Coeffs" -add '{}' > /dev/null 2>&1 || fail 21 "подсловарь RAS.${RASM}Coeffs не создан"
    fd_set "$TP_F" "RAS.${RASM}Coeffs.C1" "$C1" || fail 21 "C1 не записан"
    GOT_C1=$(fd_get "$TP_F" "RAS.${RASM}Coeffs.C1" || true)
    num_eq "$GOT_C1" "$C1" || fail 21 "C1 прочитан обратно как '$GOT_C1', ожидалось $C1"
  fi
else
foamDictionary "$TP_F" -entry RAS.kEpsilonCoeffs -add '{}' > /dev/null 2>&1 || fail 21 "подсловарь RAS.kEpsilonCoeffs не создан"
fd_set "$TP_F" RAS.kEpsilonCoeffs.C1 "$C1" || fail 21 "C1 не записан"
GOT_C1=$(fd_get "$TP_F" RAS.kEpsilonCoeffs.C1 || true)
num_eq "$GOT_C1" "$C1" || fail 21 "C1 прочитан обратно как '$GOT_C1', ожидалось $C1"
fi
[ "$(fd_get "$TP_F" RAS.printCoeffs)" = "on" ] || fd_set "$TP_F" RAS.printCoeffs on   # C1 печатается в журнале решателя

# --------------------------------------------------------------------------- модель горения (код 22)
CP_F="$D/constant/combustionProperties"
fd_set "$CP_F" combustionModel "$COMB" || fail 22 "combustionModel не записан"
if [ "$COMB" = EDC ]; then
  foamDictionary "$CP_F" -entry EDCCoeffs -add '{}' > /dev/null 2>&1 || fail 22 "EDCCoeffs"
  EV=v2005; [ "$CALIB" = v3 ] && EV=$EDCV
  fd_set "$CP_F" EDCCoeffs.version "$EV" || fail 22 "EDCCoeffs.version"
  [ "$(fd_get "$CP_F" EDCCoeffs.version)" = "$EV" ] || fail 22 "EDCCoeffs.version не $EV"
  COMB_COEF="$EV"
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
if [ -n "$TAUW" ]; then   # полуширина EOA ISAT вдоль tau* = tolerance × scaleFactor.deltaT (chemPointISAT.C l.286-310, v2512)
  GOT_TAUSF=$(python3 -c 'import sys; print("%.6g" % (float(sys.argv[1]) / float(sys.argv[2])))' "$TAUW" "$GOT_TOL") \
    || fail 23 "scaleFactor.deltaT не посчитан (tolerance '$GOT_TOL')"
  fd_set "$CH_F" tabulation.scaleFactor.deltaT "$GOT_TAUSF" || fail 23 "tabulation.scaleFactor.deltaT"
  GOT_TAU=$(fd_get "$CH_F" tabulation.scaleFactor.deltaT || true)
  num_eq "$GOT_TAU" "$GOT_TAUSF" || fail 23 "scaleFactor.deltaT прочитан обратно как '$GOT_TAU', ожидалось $GOT_TAUSF"
fi

# --------------------------------------------------------------------------- сетка (коды 24, 25)
BM_F="$D/system/blockMeshDict"
if [ "$CALIB" = v3 ]; then      # сетка v3 - генератор (числа ячеек и уклоны - там же, в _v3_mesh.json)
  MESH_PY=sandiaD_mesh.py; INLET_MESH=$MESH     # m3t - sandiaD_mesh3.py (sandiaD_mesh.py закреплён в L1); вход - как у m3g
  case "$MESH" in m3t|m3a|m3v) MESH_PY=sandiaD_mesh3.py; INLET_MESH=m3g;; esac   # m3a, m3v - проба 4 (H4)
  python3 "$HERE/$MESH_PY" --mesh "$MESH" --out "$BM_F" --json > "$D/_v3_mesh.json" || fail 24 "$MESH_PY"
  CELLS_EXP=$(python3 -c 'import json, sys; print(json.load(open(sys.argv[1]))["cells"])' "$D/_v3_mesh.json") \
    || fail 25 "число ячеек сетки v3 не прочитано"
elif [ "$MESH" = m2 ]; then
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
if [ "$CALIB" = v3 ]; then      # T5: ось до x/d 90 (0,648 м) в обоих файлах выборки
  for f in "$D/system/sampleDict" "$D/system/sampleSandia"; do
    sed -i 's|end (0.00001 0 0.500); nPoints 500;|end (0.00001 0 0.648); nPoints 650;|' "$f"
    grep -qF 'end (0.00001 0 0.648); nPoints 650;' "$f" || fail 27 "$(basename "$f"): ось не удлинена до 0,648 м"
  done
  if [ "$MESH" = m3a ]; then    # проба 4, H4 грань: ось r0 0,02 мм - линия x 1e-5 м вне сетки; x 3e-5 м - в первой ячейке
    SAMPLE_X=0.00003
    for f in "$D/system/sampleDict" "$D/system/sampleSandia"; do
      sed -i 's|start (0.00001 0 0); end (0.00001 0 0.648);|start (0.00003 0 0); end (0.00003 0 0.648);|' "$f"
      grep -qF 'start (0.00003 0 0); end (0.00003 0 0.648); nPoints 650;' "$f" \
        || fail 27 "$(basename "$f"): ось выборки не сдвинута в сетку m3a (x 3e-5 м)"
    done
  fi
  # ----------------------------------------------------------------------- постановка v3 в 0.orig и constant (код 21)
  phase v3setup
  V3ARGS=(--case "$D" --mesh "$INLET_MESH" --pilot "$PILOT" --coflow "$COFLOW" --tnf-dir "$COMB_DIR/calib_aws/tnf_data"
          --out "$D/_v3_setup.json")
  [ "$TT" = LS ] && V3ARGS+=(--low-re)
  INLET_PY=sandiaD_inlet.py
  if [ "$TT" = kEP ]; then V3ARGS+=(--pope); INLET_PY=sandiaD_pope.py; fi   # запись Pope по v2512 (sandiaD_pope.py)
  python3 "$HERE/$INLET_PY" "${V3ARGS[@]}" > /dev/null || fail 21 "постановка v3 ($INLET_PY)"
  : > "$D/_v3_readback.tsv"
  rb() {   # $1 - файл от кейса, $2 - запись, $3 - ожидание (без пробелов); второй способ к записанному sandiaD_inlet.py
    local got; got=$(fd_get "$D/$1" "$2" || true)
    printf '%s\t%s\t%s\n' "$1" "$2" "$got" >> "$D/_v3_readback.tsv"
    [ "$(printf '%s' "$got" | tr -d ' ')" = "$(printf '%s' "$3" | tr -d ' ')" ] \
      || fail 21 "$1 $2: прочитано '$got', ожидалось '$3'"
  }
  rbn() {  # то же числом: foamDictionary пишет 2e-3 как 0.002 (rb сравнивает строки); $4 - код (21 по умолчанию)
    local got; got=$(fd_get "$D/$1" "$2" || true)
    printf '%s\t%s\t%s\n' "$1" "$2" "$got" >> "$D/_v3_readback.tsv"
    num_eq "$got" "$3" || fail "${4:-21}" "$1 $2: прочитано '$got', ожидалось $3"
  }
  rbn constant/chemistryProperties tabulation.tolerance "$GOT_TOL" 23
  rbn constant/chemistryProperties tabulation.scaleFactor.deltaT "${GOT_TAUSF:-1}" 23
  rbn constant/chemistryProperties tabulation.scaleFactor.Temperature 10000 23
  [ -n "$GOT_TAU" ] || GOT_TAU=$(fd_get "$CH_F" tabulation.scaleFactor.deltaT || true)
  rb 0.orig/U boundaryField.inletCH4.type fixedProfile
  rb 0.orig/k boundaryField.inletCH4.type fixedProfile
  if [ "$PILOT" = tud ]; then rb 0.orig/U boundaryField.inletPilot.type fixedProfile; rb 0.orig/k boundaryField.inletPilot.type fixedProfile
  else rb 0.orig/U boundaryField.inletPilot.value "uniform (0 0 11.4)"; rb 0.orig/k boundaryField.inletPilot.intensity 0.0628; fi
  if [ "$COFLOW" = tnf ]; then CI=0.01; CL=0.005; else CI=0.0471; CL=0.019677; fi
  rb 0.orig/k boundaryField.inletAir.intensity "$CI"
  rb 0.orig/epsilon boundaryField.inletAir.mixingLength "$CL"
  rb 0.orig/NO boundaryField.inletPilot.value "uniform 4.8e-06"
  for p in inletAir outlet wallOutside; do
    rb 0.orig/G "boundaryField.$p.type" MarshakRadiationFixedTemperature; rb 0.orig/G "boundaryField.$p.Trad" "uniform 291"
  done
  for sp in O2 N2; do rb constant/radiationProperties "greyMeanAbsorptionEmissionCoeffs.$sp.hiTcoeffs" "(0 0 0 0 0 0)"; done
  if [ "$TT" = kEP ]; then
    rb constant/fvOptions popeCorrection.type scalarCodedSource
    # записи CodedSource::read v2512 (CodedFvSource.C l.166-201); второй способ - sandiaD_pope.pope_missing
    # || true: сбой foamDictionary (set -e, pipefail) не обрывает сценарий своим кодом - отказ ниже, код 21
    PK=" $(foamDictionary "$D/constant/fvOptions" -entry popeCorrection -keywords 2>/dev/null | tr '\n' ' ' || true) "
    for k in name fields codeCorrect codeConstrain codeAddSupRho; do
      case "$PK" in
        *" $k "*) printf '%s\t%s\t%s\n' constant/fvOptions "popeCorrection.$k" present >> "$D/_v3_readback.tsv";;
        *) fail 21 "fvOptions popeCorrection: нет записи $k (v2512 CodedFvSource.C l.166-201)";;
      esac
    done
    # проба 3: защита оси в теле C++ (sandiaD_pope.POPE_GUARD); второй способ - sandiaD_pope.guard_marks в _v3_setup.json
    for g in 'if (r < rMin)' 'if (mag(chi) > chiMax)' 'eqn.diag() += Sp*V'; do
      grep -qF "$g" "$D/constant/fvOptions" || fail 21 "fvOptions popeCorrection: нет защиты оси «$g» (sandiaD_pope.py)"
      printf '%s\t%s\t%s\n' constant/fvOptions "popeCorrection.guard" "$g" >> "$D/_v3_readback.tsv"
    done
    ! grep -qF 'if (r < SMALL)' "$D/constant/fvOptions" || fail 21 "fvOptions popeCorrection: прежняя проверка r < SMALL"
  else ! grep -q popeCorrection "$D/constant/fvOptions" || fail 21 "popeCorrection в fvOptions без --turb kEpsilonPope"; fi
  if [ "$TT" = LS ]; then
    for p in wallTube wallOutside; do
      rb 0.orig/nut "boundaryField.$p.type" nutLowReWallFunction; rb 0.orig/k "boundaryField.$p.value" "uniform 1e-10"
      rb 0.orig/epsilon "boundaryField.$p.value" "uniform 1e-10"
    done
  fi
  fd_set "$D/system/fvSolution" PIMPLE.maxDeltaT "$MAXDT" || fail 27 "PIMPLE.maxDeltaT"
  GOT_MAXDT=$(fd_get "$D/system/fvSolution" PIMPLE.maxDeltaT || true)
  num_eq "$GOT_MAXDT" "$MAXDT" || fail 21 "PIMPLE.maxDeltaT прочитан обратно как '$GOT_MAXDT', ожидалось $MAXDT"
  printf '%s\t%s\t%s\n' system/fvSolution PIMPLE.maxDeltaT "$GOT_MAXDT" >> "$D/_v3_readback.tsv"
  # проба 3, R11 (H5): демпфирование LTS и внешние корректоры; заданы - пишутся; читаются обратно всегда (шаблон - 1 и 1)
  if [ -n "$RDTD" ]; then
    fd_set "$D/system/fvSolution" PIMPLE.rDeltaTDampingCoeff "$RDTD" || fail 27 "PIMPLE.rDeltaTDampingCoeff"
  fi
  if [ -n "$NOUT" ]; then
    fd_set "$D/system/fvSolution" PIMPLE.nOuterCorrectors "$NOUT" || fail 27 "PIMPLE.nOuterCorrectors"
  fi
  GOT_RDTD=$(fd_get "$D/system/fvSolution" PIMPLE.rDeltaTDampingCoeff || true)
  GOT_NOUT=$(fd_get "$D/system/fvSolution" PIMPLE.nOuterCorrectors || true)
  if [ -n "$RDTD" ]; then
    num_eq "$GOT_RDTD" "$RDTD" || fail 21 "PIMPLE.rDeltaTDampingCoeff прочитан обратно как '$GOT_RDTD', ожидалось $RDTD"
  fi
  if [ -n "$NOUT" ]; then
    [ "$GOT_NOUT" = "$NOUT" ] || fail 21 "PIMPLE.nOuterCorrectors прочитан обратно как '$GOT_NOUT', ожидалось $NOUT"
  fi
  printf '%s\t%s\t%s\n' system/fvSolution PIMPLE.rDeltaTDampingCoeff "$GOT_RDTD" >> "$D/_v3_readback.tsv"
  printf '%s\t%s\t%s\n' system/fvSolution PIMPLE.nOuterCorrectors "$GOT_NOUT" >> "$D/_v3_readback.tsv"
  # проба 4 (H5 тесное): потолок Куранта LTS; задан - пишется; читается обратно всегда (шаблон - 0,15)
  if [ -n "$MAXCO" ]; then
    fd_set "$D/system/fvSolution" PIMPLE.maxCo "$MAXCO" || fail 27 "PIMPLE.maxCo"
  fi
  GOT_MAXCO=$(fd_get "$D/system/fvSolution" PIMPLE.maxCo || true)
  if [ -n "$MAXCO" ]; then
    num_eq "$GOT_MAXCO" "$MAXCO" || fail 21 "PIMPLE.maxCo прочитан обратно как '$GOT_MAXCO', ожидалось $MAXCO"
  fi
  printf '%s\t%s\t%s\n' system/fvSolution PIMPLE.maxCo "$GOT_MAXCO" >> "$D/_v3_readback.tsv"
  if [ "$MESH" = m3a ]; then    # проба 4, H4 грань: патч axis - symmetryPlane, запись во всех полях 0.orig (код 26)
    python3 "$HERE/sandiaD_mesh3.py" --axis-bc "$D/0.orig" > "$D/_v3_axis_bc.json" || fail 26 "0.orig: запись axis (m3a)"
    for f in "$D"/0.orig/*; do
      [ -f "$f" ] && grep -q '^boundaryField' "$f" || continue
      rb "0.orig/$(basename "$f")" boundaryField.axis.type symmetryPlane
    done
  fi
  if [ "$DIAG" = 1 ]; then      # --diag: min/max и место полей каждую итерацию в журнале решателя (числа счёта те же)
    foamDictionary "$D/system/controlDict" -entry functions -add '{}' > /dev/null 2>&1 || fail 27 "controlDict functions"
    foamDictionary "$D/system/controlDict" -entry functions.v3minmax -add '{ type fieldMinMax; libs (fieldFunctionObjects); fields (T U p k epsilon Qdot); location yes; mode magnitude; writeControl timeStep; writeInterval 1; }' \
      > /dev/null || fail 27 "controlDict functions.v3minmax"
    rb system/controlDict functions.v3minmax.type fieldMinMax
    rb system/controlDict functions.v3minmax.location yes
    rb system/controlDict functions.v3minmax.writeInterval 1
  fi
  if [ "$INIT" = cold ]; then   # проба 3, R1: приход пламени наблюдаемо - T в точках оси и вне осевых рядов каждые 10 итераций
    # (sandiaD_probe3_digest.PROBES; числа счёта не меняет); второй способ - число точек, прочитанных обратно
    PL=$(python3 "$COMB_DIR/sandiaD_probe3_digest.py" --probe-locations) || fail 27 "точки flameProbes (sandiaD_probe3_digest.py)"
    NPL=$(printf '%s' "$PL" | tr -cd '(' | wc -c)
    foamDictionary "$D/system/controlDict" -entry functions -keywords > /dev/null 2>&1 \
      || foamDictionary "$D/system/controlDict" -entry functions -add '{}' > /dev/null 2>&1 || fail 27 "controlDict functions"
    foamDictionary "$D/system/controlDict" -entry functions.flameProbes -add "{ type probes; libs (sampling); fields (T); probeLocations $PL; writeControl timeStep; writeInterval 10; }" \
      > /dev/null || fail 27 "controlDict functions.flameProbes"
    rb system/controlDict functions.flameProbes.type probes
    rb system/controlDict functions.flameProbes.writeInterval 10
    GOT_NPL=$(fd_get "$D/system/controlDict" functions.flameProbes.probeLocations | tr -cd '(' | wc -c)
    [ "$GOT_NPL" -ge 2 ] && [ "$GOT_NPL" = "$NPL" ] || fail 27 "flameProbes: скобок прочитано $GOT_NPL, записано $NPL"
    printf '%s\t%s\t%s\n' system/controlDict functions.flameProbes.points "$((GOT_NPL - 1))" >> "$D/_v3_readback.tsv"
    if [ "$DIAG" = 1 ]; then rb system/controlDict functions.v3minmax.type fieldMinMax; fi   # не затёрт
  fi
fi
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
if [ "$INIT" = map ]; then      # v3: сетки источника и кейса разные - mapFields без -consistent
  [ -f "$INIT_CASE/$MAP_TIME/T" ] || fail 26 "нет полей $INIT_CASE/$MAP_TIME"
  rm -rf "./$T_START"; cp -r 0 "./$T_START"     # поля с граничными условиями v3: mapFields правит только внутренние значения
  for f in "$INIT_CASE/$MAP_TIME"/*; do         # виды записи источника без файла в 0.orig - из Ydefault (иначе не перенесутся)
    n=$(basename "$f")
    case "$n" in *[:\<]*|phi|Qdot|TabulationResults|a|qr|rDeltaT|uniform) continue;; esac
    [ -f "$f" ] && [ ! -e "./$T_START/$n" ] || continue
    sed "s/^\( *object *\)Ydefault;/\1$n;/" 0.orig/Ydefault > "./$T_START/$n"
  done
  printf 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       dictionary;\n    object      mapFieldsDict;\n}\npatchMap        ( );\ncuttingPatches  ( );\n' \
    > system/mapFieldsDict
  fd_set "$CD_F" startFrom startTime; fd_set "$CD_F" startTime "$T_START"
  mapFields "$INIT_CASE" -sourceTime "$MAP_TIME" > log.mapFields 2>&1 || fail 26 "mapFields"
  fd_set "$CD_F" startFrom latestTime; fd_set "$CD_F" startTime 0
  [ -f "./$T_START/T" ] && [ -f "./$T_START/U" ] && [ -f "./$T_START/NO" ] || fail 26 "в $T_START нет T, U или NO"
  INIT_NOTE="mapFields (сетки разные, mapFieldsDict без patchMap и cuttingPatches) записи $MAP_TIME кейса $(basename "$INIT_CASE"): внутри области источника - интерполяция, вне её - значения 0.orig; граничные условия - v3"
elif [ "$INIT" = cold ]; then
  setFields > log.setFields 2>&1 || fail 26 "setFields"
  INIT_NOTE="0.orig + setFields (учебник)"
  if [ "$CALIB" = v3 ]; then     # коробка учебника - трубка z < 0: на сетках v3 (вход на z = 0) ячеек не выбирает
    # v2512 пишет «Selected N/M cells» (fdab, log.setFields l.39: «Selected 100/5170 cells»): число до «/», по всем строкам
    NSEL=$( (grep -oE 'Selected [0-9]+(/[0-9]+)? cells' log.setFields || true) | awk '{split($2, a, "/"); s += a[1]} END {print s + 0}')
    INIT_NOTE="$INIT_NOTE; setFields выбрал ячеек: $NSEL (коробка setFieldsDict учебника - трубка z < 0)"
  fi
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
[ "$INIT" = map ] && SRC_T_SHA=$(sha256sum "$INIT_CASE/$MAP_TIME/T" | cut -d' ' -f1)

write_variant() {   # $1 - состояние: setup | run
  python3 - "$D" "$1" <<PY
import json, os, sys
d, state = sys.argv[1], sys.argv[2]
v = {"schema": "sandiaD_variant/1", "case": "$NAME", "state": state, "mode": "v1" if $V1 and "$NAME" == "SandiaD_C1_$C1" else "v2",
     "requested": {"C1": float("$C1") if "$C1" else None, "mesh": "$MESH", "chem": "$CHEM", "comb": "$COMB", "init": "$INIT",
                   "init_case": os.path.basename("$INIT_CASE") or None,
                   "cold_iters": $COLD if "$INIT" == "cold" else 0, "hot_iters": $HOT, "write_interval": $WRITE,
                   "keep_writes": $KEEP, "np": $NP},
     "times": {"start": $T_START, "chemistry_from": $T_HOT0, "end": $T_END},
     "readback": {"C1": float("$GOT_C1") if "$GOT_C1" else None, "combustionModel": "$COMB", "combustion_coeffs": "$COMB_COEF",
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
if "$CALIB" == "v3":            # схема 2: факторы v3 и их чтение обратно (sandiaD_check3.py сверяет)
    v["schema"], v["mode"] = "sandiaD_variant/2", "v3"
    v["requested"].update({"init": "$REQ_INIT", "calib": "v3", "turb": "$TURB", "RASModel": "$RASM", "edc": "$EDCV",
                           "coflow": "$COFLOW", "pilot": "$PILOT", "max_dt": float("$MAXDT"),
                           "map_time": int("$MAP_TIME") if "$MAP_TIME" else None,
                           "isat_tau_width_s": float("$TAUW") if "$TAUW" else None, "hot_chemistry": "$HOTCHEM",
                           "diag": bool($DIAG), "rdt_damping": float("$RDTD") if "$RDTD" else None,
                           "n_outer": int("$NOUT") if "$NOUT" else None,
                           "max_co": float("$MAXCO") if "$MAXCO" else None,
                           "log_bound": int("$LOGB") if "$LOGB" else None})
    v["init_fields"]["source_time"] = int("$T_START") if "$INIT" in ("case", "map") else None
    s3 = json.load(open(os.path.join(d, "_v3_setup.json")))
    rb = [ln.rstrip("\n").split("\t") for ln in open(os.path.join(d, "_v3_readback.tsv")) if ln.strip()]
    v["readback"].update({"RASModel": "$RASM", "EDC_version": "$COMB_COEF", "maxDeltaT": float("$GOT_MAXDT"),
                          "isat_scaleFactor_deltaT": float("$GOT_TAU") if "$GOT_TAU" else None,
                          "tabulation_tolerance": float("$GOT_TOL"),
                          "rDeltaTDampingCoeff": float("$GOT_RDTD") if "$GOT_RDTD" else None,
                          "nOuterCorrectors": int("$GOT_NOUT") if "$GOT_NOUT".isdigit() else None,
                          "maxCo": float("$GOT_MAXCO") if "$GOT_MAXCO" else None,
                          "foamDictionary": [{"file": a, "entry": b, "value": c} for a, b, c in rb],
                          "setup": s3.get("readback_0orig")})
    v["inlet"] = {k: s3.get(k) for k in ("source", "pilot", "coflow", "coflow_values", "pilot_NO", "means_m_s",
                                         "k_assumption", "radiation", "low_re_walls", "pope")}
    v["mesh"]["spec"] = json.load(open(os.path.join(d, "_v3_mesh.json")))
    v["sample"] = {"centerline_end_m": 0.648, "centerline_points": 650}
    if "$MESH" == "m3a":        # проба 4: ось выборки сдвинута внутрь сетки с осью r0 0,02 мм
        v["sample"]["centerline_x_m"] = float("$SAMPLE_X")
        ab = os.path.join(d, "_v3_axis_bc.json")
        v["mesh"]["axis_bc"] = json.load(open(ab)) if os.path.exists(ab) else None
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

# --------------------------------------------------------------------------- счёт (коды 28, 30, 31)
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
RUN_AS=()       # пусто - решатель от текущего пользователя; иначе - setpriv к непривилегированному (код кейса, Pope)
solve_raw() {
  if [ "$NP" -gt 1 ]; then
    "${RUN_AS[@]}" mpirun --bind-to none --oversubscribe -np "$NP" reactingFoam -parallel
  else
    "${RUN_AS[@]}" reactingFoam
  fi
}
solve() {   # $1 - журнал (пишет оболочка: журнал - от текущего пользователя, каталог кейса - от RUN_AS)
  if [ -z "$LOGB" ]; then
    solve_raw > "$1" 2>&1
    return
  fi
  # проба 4: журнал через ограничитель предупреждений; код - решателя (PIPESTATUS[0]), сбой фильтра - отдельно
  solve_raw 2>&1 | python3 -u "$HERE/log_bound.py" --keep "$LOGB" --stats "_bound_$1.json" > "$1"
  local -a ps=("${PIPESTATUS[@]}")
  [ "${ps[1]:-0}" = 0 ] || echo "$1 ${ps[1]}" >> _log_bound_rc
  return "${ps[0]}"
}
if [ "$NP" -gt 1 ]; then
  phase decompose
  decomposePar -force > log.decomposePar 2>&1 || fail 30 "decomposePar"
fi
EUID_NOW="${CALIB_EUID:-$(id -u)}"
if [ "$TT" = kEP ] && [ "$EUID_NOW" = 0 ]; then
  # Проба 2, Q5: FOAM FATAL IO ERROR dynamicCode::checkSecurity (dynamicCode.C l.73 v2512) - «code should not be executed
  # by someone with administrator rights»: isAdministrator() (geteuid() == 0, POSIX.C l.417-420) проверяется до
  # allowSystemOperations - ключом словаря не лечится. Решатель - от непривилегированного пользователя.
  phase nonroot
  command -v wmake > /dev/null 2>&1 || fail 28 "kEpsilonPope под root: нет wmake - dynamicCode не соберёт popeCorrection"
  command -v g++ > /dev/null 2>&1 || command -v c++ > /dev/null 2>&1 || fail 28 "kEpsilonPope под root: нет g++ и c++"
  command -v setpriv > /dev/null 2>&1 || fail 28 "kEpsilonPope под root: нет setpriv (util-linux)"
  # заголовки для сборки dynamicCode (codeInclude fvc.H; Make/options кода кейса - finiteVolume, meshTools, OpenFOAM):
  # без них сборка падала бы FATAL на первом решении ε - вердикт по счёту вместо сигнала среды (код 28)
  [ -n "${FOAM_SRC:-}" ] || fail 28 "kEpsilonPope под root: FOAM_SRC не задан - заголовков для dynamicCode нет"
  for h in finiteVolume/lnInclude/fvCFD.H finiteVolume/lnInclude/fvc.H; do
    [ -f "$FOAM_SRC/$h" ] || fail 28 "kEpsilonPope под root: нет \$FOAM_SRC/$h (образ без заголовков разработки)"
  done
  for h in OpenFOAM/lnInclude meshTools/lnInclude; do
    [ -d "$FOAM_SRC/$h" ] || fail 28 "kEpsilonPope под root: нет \$FOAM_SRC/$h"
  done
  WMAKE_BIN=$(command -v wmake)
  SOLVER_USER="${CALIB_SOLVER_USER:-foamrun}"
  if ! id -u "$SOLVER_USER" > /dev/null 2>&1; then
    useradd -M -r -s /bin/bash "$SOLVER_USER" > /dev/null 2>&1 || fail 28 "нет пользователя $SOLVER_USER, useradd не удался"
  fi
  SU_UID=$(id -u "$SOLVER_USER"); SU_GID=$(id -g "$SOLVER_USER")
  [ "$SU_UID" != 0 ] || fail 28 "пользователь решателя $SOLVER_USER - root"
  chown -R "$SU_UID:$SU_GID" "$D" || fail 28 "chown каталога кейса к $SOLVER_USER"
  RUN_AS=(setpriv --reuid="$SU_UID" --regid="$SU_GID" --clear-groups env HOME="$D" USER="$SOLVER_USER")
  "${RUN_AS[@]}" test -w "$D" || fail 28 "$SOLVER_USER не пишет в каталог кейса $D"
  "${RUN_AS[@]}" test -x "$WMAKE_BIN" || fail 28 "$SOLVER_USER не запускает wmake ($WMAKE_BIN)"
  "${RUN_AS[@]}" test -r "$FOAM_SRC/finiteVolume/lnInclude/fvCFD.H" || fail 28 "$SOLVER_USER не читает заголовки \$FOAM_SRC"
  echo "$SOLVER_USER $SU_UID:$SU_GID" > _solver_user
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
chem_readback() {   # $1 - chemistry по foamDictionary после проверки chemcheck; второй способ - файл словаря (как run_record)
  # проба 4 (внешнее ревью): run.hot_chemistry_dict пишет только run_record после счёта, а решатель после срыва (ожидаемый
  # исход контроля U0 и большинства вариантов) выходит с ненулевым кодом - fail 30 в фазе hot, run_record не идёт; это
  # чтение - в _variant.json до счёта, есть на всех путях после chemcheck. Запись - через временный файл (os.replace)
  python3 - "$D" "$1" <<'PY'
import json, os, re, sys
d, fd = sys.argv[1], sys.argv[2]
p = os.path.join(d, "_variant.json")
v = json.load(open(p))
cp = os.path.join(d, "constant", "chemistryProperties")
mc = re.search(r"(?m)^\s*chemistry\s+(on|off)\s*;", re.sub(r"//[^\n]*", "", open(cp).read()))
v["readback"]["chemistry_chemcheck"] = {"foamDictionary": fd, "file": mc.group(1) if mc else None}
with open(p + ".tmp", "w") as f:
    json.dump(v, f, ensure_ascii=False, indent=1)
os.replace(p + ".tmp", p)
PY
}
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
  phase chemcheck     # проверка словаря до счёта: код 30 здесь - постановка (разбор пробы 3 - SETUP), не счёт
  fd_set "$CD_F" endTime "$T_END"; fd_set constant/chemistryProperties chemistry "$HOTCHEM"
  GOT_CHEM=$(fd_get constant/chemistryProperties chemistry || true)     # сбой чтения - пусто, отказ ниже (код 30)
  [ "$GOT_CHEM" = "$HOTCHEM" ] \
    || fail 30 "$([ "$HOTCHEM" = on ] && echo "химия не включилась" || echo "химия не выключилась (--frozen)")"
  if [ "$CALIB" = v3 ]; then     # чтение прошедшей проверки - до счёта (readback.chemistry_chemcheck, chem_readback)
    chem_readback "$GOT_CHEM" || fail 30 "чтение словаря химии не записано в _variant.json"
  fi
  phase hot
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
  python3 - "$D" "$TIMES" "$T_END" "$STOP_AT" "$STOPPED" "$1" "$RASM" "$CALIB" <<'PY'
import json, os, re, sys
d, times, t_end, stop_at, stopped, sample = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), sys.argv[5], sys.argv[6]
rasm, calib = sys.argv[7], sys.argv[8]
p = os.path.join(d, "_variant.json")
v = json.load(open(p))
lp = next((os.path.join(d, f) for f in ("log.reactingFoam", "log.reactingFoam.cold") if os.path.exists(os.path.join(d, f))), None)
log = open(lp, errors="replace").read(400_000) if lp else ""
m = re.search(re.escape(rasm) + r"Coeffs\s*\{[^}]*?\bC1\s+([-\d.eE+]+)\s*;", log)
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
if calib == "v3":     # поправка Pope печатает строку на каждой итерации; модель - по журналу (printCoeffs)
    v["run"]["pope_lines_in_log"] = len(re.findall(r"^popeCorrection: ", log, flags=re.M))
    mm = re.search(r"Selecting RAS turbulence model\s+(\w+)", log)
    v["run"]["RASModel_in_log"] = mm.group(1) if mm else None
    cp = os.path.join(d, "constant", "chemistryProperties")       # --frozen: второй способ к проверке до счёта (код 30)
    mc = re.search(r"(?m)^\s*chemistry\s+(on|off)\s*;", re.sub(r"//[^\n]*", "", open(cp).read())) if os.path.exists(cp) else None
    v["run"]["hot_chemistry_dict"] = mc.group(1) if mc else None
    su = os.path.join(d, "_solver_user")      # решатель от непривилегированного пользователя (kEpsilonPope под root)
    v["run"]["solver_user"] = open(su).read().split()[0] if os.path.exists(su) else None
    v["run"]["pope_nan"] = bool(re.search(r"^popeCorrection: .*max\|Sp?\|\s+[-+]?nan", log, flags=re.M | re.I))   # max|S| и max|Sp|
with open(p + ".tmp", "w") as f:      # через временный файл: обрыв на записи не оставит усечённый _variant.json
    json.dump(v, f, ensure_ascii=False, indent=1)
os.replace(p + ".tmp", p)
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
