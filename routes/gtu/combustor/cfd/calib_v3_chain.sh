#!/bin/bash
# Цепочка кейса калибровки v3 Sandia D (README камеры, «Калибровка v3»; пакеты jobs_calib_v3a.json и jobs_calib_v3b.json,
# make_jobs_l123.py): ступень tdac и, если задано, ступень tight той же модели и сетки с последней записи tdac (--init
# case:<каталог tdac>) - как calib_v2_chain.sh, но с шаблоном v3 (calib_sandiaD.sh --calib v3) и его факторами.
# Волна A: --stages tdac --hot-a 8000 --write-a 500 --keep 5; волна B: --stages tdac,tight --hot-a 4000 --hot-b 1500
# --write-b 100 --keep 5 (последние 500 итераций tight - запись каждые 100); B5: --mesh m4g --init map:<кейс m3g>:<время>
# --hot-a 6000; B1-B4/B6 - --init case:<кейс A с ближайшим C1> (та же сетка m3g). Сроки ступеней - как у v2: tdac получает долю --share-a оставшегося до --deadline, tight - остальное;
# у ступени tdac нет записей с химией - tight не запускается (код 40).
#
#   bash routes/gtu/combustor/cfd/calib_v3_chain.sh --turb kEpsilon --c1 1.52 --mesh m3g --np 32 --stages tdac \
#        --init fdab --hot-a 8000 --write-a 500 --keep 5 --deadline <EPOCH>
#   --turb kEpsilon|kEpsilonPope|LaunderSharmaKE|realizableKE (у realizableKE без --c1); --edc v2005|v1981;
#   --coflow tnf|v2, --pilot tud|bulk, --max-dt X - как calib_sandiaD.sh; --tag T - хвост имени кейса (_T, [a-z0-9])
#   --init fdab|map:DIR:TIME|case:DIR|cold - начальные поля ступени tdac (как calib_sandiaD.sh); cold - холодный старт
#   учебника: --cold N итераций без химии (по умолчанию - 1500 calib_sandiaD.sh), затем --hot-a с химией (проба 3, R1);
#   --cold без --init cold - код 2
#   --rdt-damping X, --n-outer N - PIMPLE.rDeltaTDampingCoeff и nOuterCorrectors, как calib_sandiaD.sh (обеим ступеням;
#   проба 3, R11 - H5); формат проверяется здесь (код 2)
#   --max-co X, --log-bound N - PIMPLE.maxCo и ограничитель журнала, как calib_sandiaD.sh (обеим ступеням; проба 4);
#   --mesh m3a|m3v - сетки H4 пробы 4 (как calib_sandiaD.sh)
#   --isat-tau-width W, --frozen, --diag - как calib_sandiaD.sh (обеим ступеням; вместе --isat-tau-width и --frozen -
#   код 2); имя кейса - по --tag (проба 2: q0..q5), хвостов _tw/_frz в нём нет
#   --dry-run: только напечатать вызовы calib_sandiaD.sh
# Код выхода: 0 - все ступени с кодом 0; иначе код первой упавшей ступени (40 - tight не запущен).
# Итог - $OUT/_chain_<кейс tdac>.json.
set -uo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
TURB=kEpsilon; C1=""; MESH=m3g; EDC=v2005; COFLOW=tnf; PILOT=tud; MAXDT=3e-4; TAG=""
NP=1; STAGES=tdac; INIT=fdab; HA=8000; HB=1500; WA=500; WB=100; KEEP=5
DEADLINE=0; SHARE_A=50; OUT="${GTU_OUT:-/tmp/sandia}"; DRY=0; EXTRA=(); TAUW=""; FROZEN=0; DIAG=0; COLD=""
RDTD=""; NOUT=""; MAXCO=""; LOGB=""
die() { echo "[calib_v3_chain] $1" >&2; exit 2; }
while [ $# -gt 0 ]; do
  case "$1" in
    --turb) TURB="$2"; shift 2;;
    --c1) C1="$2"; shift 2;;
    --mesh) MESH="$2"; shift 2;;
    --edc) EDC="$2"; shift 2;;
    --coflow) COFLOW="$2"; shift 2;;
    --pilot) PILOT="$2"; shift 2;;
    --max-dt) MAXDT="$2"; shift 2;;
    --rdt-damping) RDTD="$2"; shift 2;;
    --n-outer) NOUT="$2"; shift 2;;
    --max-co) MAXCO="$2"; shift 2;;
    --log-bound) LOGB="$2"; shift 2;;
    --tag) TAG="$2"; shift 2;;
    --np) NP="$2"; shift 2;;
    --stages) STAGES="$2"; shift 2;;
    --init) INIT="$2"; shift 2;;
    --cold) COLD="$2"; shift 2;;
    --hot-a) HA="$2"; shift 2;;
    --hot-b) HB="$2"; shift 2;;
    --write-a) WA="$2"; shift 2;;
    --write-b) WB="$2"; shift 2;;
    --keep) KEEP="$2"; shift 2;;
    --deadline) DEADLINE="$2"; shift 2;;
    --share-a) SHARE_A="$2"; shift 2;;
    --out) OUT="$2"; shift 2;;
    --template) EXTRA+=(--template "$2"); shift 2;;
    --isat-tau-width) TAUW="$2"; shift 2;;
    --frozen) FROZEN=1; shift;;
    --diag) DIAG=1; shift;;
    --dry-run) DRY=1; shift;;
    *) die "неизвестный ключ $1";;
  esac
done
case "$TURB" in
  kEpsilon) TT=kE;; kEpsilonPope) TT=kEP;; LaunderSharmaKE) TT=LS;; realizableKE) TT=RKE;;
  *) die "--turb kEpsilon|kEpsilonPope|LaunderSharmaKE|realizableKE";;
esac
if [ "$TT" = RKE ]; then [ -z "$C1" ] || die "realizableKE: без --c1"
else [[ "$C1" =~ ^[0-9]+([.][0-9]+)?$ ]] || die "--c1 - число"; fi
case "$MESH" in m2p|m3g|m4g|m3t|m3a|m3v) ;; *) die "--mesh m2p|m3g|m4g|m3t|m3a|m3v";; esac
case "$EDC" in v2005|v1981) ;; *) die "--edc v2005|v1981";; esac
case "$STAGES" in tdac|tdac,tight) ;; *) die "--stages tdac|tdac,tight";; esac
case "$INIT" in fdab|cold|map:?*:?*|case:?*) ;; *) die "--init fdab|cold|map:DIR:TIME|case:DIR";; esac
COLD_ARGS=()
if [ -n "$COLD" ]; then
  [ "$INIT" = cold ] || die "--cold - только с --init cold"
  [[ "$COLD" =~ ^[0-9]+$ ]] && [ "$COLD" -ge 1 ] || die "--cold - целое >= 1"
  COLD_ARGS=(--cold "$COLD")
fi
[ -z "$TAG" ] || [[ "$TAG" =~ ^[a-z0-9]+$ ]] || die "--tag: [a-z0-9]"
for v in NP HA HB WA WB KEEP DEADLINE SHARE_A; do [[ "${!v}" =~ ^[0-9]+$ ]] || die "$v - целое"; done
[ "$SHARE_A" -ge 1 ] && [ "$SHARE_A" -le 100 ] || die "--share-a 1..100"
if [ -n "$TAUW" ]; then
  [[ "$TAUW" =~ ^[0-9]+([.][0-9]+)?([eE]-?[0-9]+)?$ ]] || die "--isat-tau-width - число без «+» (с; 6e-6)"
  if [[ "$TAUW" =~ ^0+([.]0+)?([eE].*)?$ ]]; then die "--isat-tau-width > 0"; fi
  [ "$FROZEN" = 0 ] || die "--frozen и --isat-tau-width вместе: без химии окна ISAT нет"
fi
if [ -n "$RDTD" ]; then
  [[ "$RDTD" =~ ^[0-9]+([.][0-9]+)?$ ]] || die "--rdt-damping - число 0 < X ≤ 1 без порядка (0.5)"
  python3 -c 'import sys; x = float(sys.argv[1]); sys.exit(0 if 0 < x <= 1 else 1)' "$RDTD" || die "--rdt-damping: 0 < X ≤ 1"
fi
if [ -n "$NOUT" ]; then [[ "$NOUT" =~ ^[0-9]+$ ]] && [ "$NOUT" -ge 1 ] || die "--n-outer - целое ≥ 1"; fi
if [ -n "$MAXCO" ]; then
  [[ "$MAXCO" =~ ^[0-9]+([.][0-9]+)?$ ]] || die "--max-co - число 0 < X ≤ 1 без порядка (0.075)"
  python3 -c 'import sys; x = float(sys.argv[1]); sys.exit(0 if 0 < x <= 1 else 1)' "$MAXCO" || die "--max-co: 0 < X ≤ 1"
fi
if [ -n "$LOGB" ]; then [[ "$LOGB" =~ ^[0-9]+$ ]] && [ "$LOGB" -ge 1 ] || die "--log-bound - целое ≥ 1"; fi
SUF=""; [ -n "$TAG" ] && SUF="_$TAG"
NAME_A="SandiaD3_${TT}_C1_${C1:-na}_${MESH}_tdac_EDC${EDC: -2}${SUF}"
NAME_B="SandiaD3_${TT}_C1_${C1:-na}_${MESH}_tight_EDC${EDC: -2}${SUF}"
CS="$HERE/calib_sandiaD.sh"
COMMON=(--calib v3 --turb "$TURB" --mesh "$MESH" --edc "$EDC" --coflow "$COFLOW" --pilot "$PILOT" --max-dt "$MAXDT")
[ -n "$C1" ] && COMMON+=(--c1 "$C1")
[ -n "$TAUW" ] && COMMON+=(--isat-tau-width "$TAUW")
[ "$FROZEN" = 1 ] && COMMON+=(--frozen)
[ "$DIAG" = 1 ] && COMMON+=(--diag)
[ -n "$RDTD" ] && COMMON+=(--rdt-damping "$RDTD")
[ -n "$NOUT" ] && COMMON+=(--n-outer "$NOUT")
[ -n "$MAXCO" ] && COMMON+=(--max-co "$MAXCO")
[ -n "$LOGB" ] && COMMON+=(--log-bound "$LOGB")
T0=$(date +%s)
[ "$DEADLINE" -gt 0 ] || DEADLINE=$((T0 + 720 * 60))
run_stage() {   # $1 - срок (эпоха), остальное - ключи calib_sandiaD.sh
  local dl=$1; shift
  if [ "$DRY" = 1 ]; then echo "bash $CS $* --stop-at $dl --np $NP --out $OUT ${EXTRA[*]}"; return 0; fi
  bash "$CS" "$@" --stop-at "$dl" --np "$NP" --out "$OUT" "${EXTRA[@]}"
}
DL_A=$(( T0 + (DEADLINE - T0) * SHARE_A / 100 ))
[[ "$STAGES" == *tight* ]] || DL_A=$DEADLINE
run_stage "$DL_A" "${COMMON[@]}" --chem tdac --init "$INIT" "${COLD_ARGS[@]}" --hot "$HA" --write "$WA" --keep "$KEEP" \
          --name "$NAME_A"
RC_A=$?
T_A=$(date +%s)
RC_B=null; T_B=null; SKIP_B=""
a_records() {   # запись ступени tdac позже начала её счёта с химией -> печатает последнюю или пусто
  local d="$OUT/$NAME_A" from last
  from=$(python3 -c 'import json, sys; print(int(float(json.load(open(sys.argv[1]))["times"]["chemistry_from"])))' \
         "$d/_variant.json" 2>/dev/null) || return 0
  last=$(cd "$d" 2>/dev/null && ls -d [0-9]* 2>/dev/null | grep -E '^[0-9]+$' | sort -n | tail -n 1)
  [ -n "$last" ] && [ -n "$from" ] && [ "$last" -gt "$from" ] && echo "$last"
  return 0
}
if [[ "$STAGES" == *tight* ]]; then
  A_LAST=""
  [ "$DRY" = 1 ] || A_LAST=$(a_records)
  if [ "$DRY" = 1 ] || [ -n "$A_LAST" ]; then
    run_stage "$DEADLINE" "${COMMON[@]}" --chem tight --init "case:$OUT/$NAME_A" --hot "$HB" --write "$WB" \
              --keep "$KEEP" --name "$NAME_B"
    RC_B=$?
  else
    RC_B=40
    SKIP_B="у ступени tdac (код $RC_A) нет записи полей с химией: tight не запущен"
    echo "[calib_v3_chain] $NAME_B: $SKIP_B" >&2
  fi
  T_B=$(date +%s)
fi
mkdir -p "$OUT"
printf '{"chain": "%s", "calib": "v3", "stages": "%s", "np": %d, "t0": %d, "deadline": %d, "stage_a": {"case": "%s", "deadline": %d, "exit_code": %d, "t_end": %d}, "stage_b": {"case": "%s", "exit_code": %s, "t_end": %s, "skipped": %s}, "dry_run": %s}\n' \
  "$NAME_A" "$STAGES" "$NP" "$T0" "$DEADLINE" "$NAME_A" "$DL_A" "$RC_A" "$T_A" \
  "$([[ "$STAGES" == *tight* ]] && echo "$NAME_B")" "$RC_B" "$T_B" "$([ -n "$SKIP_B" ] && echo "\"$SKIP_B\"" || echo null)" \
  "$([ "$DRY" = 1 ] && echo true || echo false)" > "$OUT/_chain_${NAME_A}.json"
[ "$RC_A" -ne 0 ] && exit "$RC_A"
[ "$RC_B" != null ] && [ "$RC_B" -ne 0 ] && exit "$RC_B"
exit 0
