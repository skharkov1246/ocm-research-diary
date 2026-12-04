#!/bin/bash
# Цепочка кейсов калибровки v2 Sandia D (пакет jobs_calib_v2.json, make_jobs_l123.py --only calib_v2): ступень tdac
# (как прогон fdab) и, если задано, ступень tight того же C1, сетки и модели горения - продолжение с последней записи
# ступени tdac (--init case:<каталог tdac>). Каждая ступень - отдельный вызов calib_sandiaD.sh со своим мягким сроком
# (--stop-at): ступень tdac получает долю --share-a оставшегося до --deadline времени, tight - всё, что осталось.
# Ступень tdac не дошла до конца (срок, ошибка), но записала поля с химией (время > начала её счёта с химией, по
# _variant.json) - tight считается с её последней записи; коды и времена остаются в _chain_*.json и _variant.json кейсов,
# sandiaD_check.py не ставит «проходит» кейсу, остановленному по сроку (флаг run_complete ворот здоровья). Записей с
# химией у ступени tdac нет - tight не запускается (код 40, stage_b.skipped): иначе он стартовал бы с начальных полей.
#
#   bash routes/gtu/combustor/cfd/calib_v2_chain.sh --c1 1.6 --mesh m2 --comb EDC --np 32 --stages tdac,tight \
#        --init fdab --hot-a 15000 --hot-b 2000 --write-a 500 --write-b 250 --keep 3 --deadline <EPOCH> --share-a 25
#   --init cold: ступень tdac с холодного старта учебника (--cold итераций без химии), имя кейса с хвостом _cold
#   --dry-run: только напечатать вызовы calib_sandiaD.sh (проверка задания без OpenFOAM)
# Код выхода: 0 - все ступени с кодом 0; иначе код первой упавшей ступени (40 - tight не запущен, см. выше).
# Итог - $OUT/_chain_<кейс tdac>.json.
set -uo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
C1=""; MESH=m1; COMB=EDC; NP=1; STAGES=tdac; INIT=fdab; COLD=1500; HA=15000; HB=1500; WA=500; WB=250; KEEP=3
DEADLINE=0; SHARE_A=50; OUT="${GTU_OUT:-/tmp/sandia}"; DRY=0; EXTRA=()
die() { echo "[calib_v2_chain] $1" >&2; exit 2; }
while [ $# -gt 0 ]; do
  case "$1" in
    --c1) C1="$2"; shift 2;;
    --mesh) MESH="$2"; shift 2;;
    --comb) COMB="$2"; shift 2;;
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
    --dry-run) DRY=1; shift;;
    *) die "неизвестный ключ $1";;
  esac
done
[[ "$C1" =~ ^[0-9]+([.][0-9]+)?$ ]] || die "--c1 - число"
case "$STAGES" in tdac|tdac,tight) ;; *) die "--stages tdac|tdac,tight";; esac
case "$INIT" in fdab|cold) ;; *) die "--init fdab|cold";; esac
for v in NP COLD HA HB WA WB KEEP DEADLINE SHARE_A; do [[ "${!v}" =~ ^[0-9]+$ ]] || die "$v - целое"; done
[ "$SHARE_A" -ge 1 ] && [ "$SHARE_A" -le 100 ] || die "--share-a 1..100"
NAME_A="SandiaD_C1_${C1}_${MESH}_tdac_${COMB}"; [ "$INIT" = cold ] && NAME_A="${NAME_A}_cold"
NAME_B="SandiaD_C1_${C1}_${MESH}_tight_${COMB}"
CS="$HERE/calib_sandiaD.sh"
T0=$(date +%s)
[ "$DEADLINE" -gt 0 ] || DEADLINE=$((T0 + 720 * 60))
run_stage() {   # $1 - срок (эпоха), остальное - ключи calib_sandiaD.sh
  local dl=$1; shift
  if [ "$DRY" = 1 ]; then echo "bash $CS $* --stop-at $dl --np $NP --out $OUT ${EXTRA[*]}"; return 0; fi
  bash "$CS" "$@" --stop-at "$dl" --np "$NP" --out "$OUT" "${EXTRA[@]}"
}
DL_A=$(( T0 + (DEADLINE - T0) * SHARE_A / 100 ))
[[ "$STAGES" == *tight* ]] || DL_A=$DEADLINE
ARGS_A=(--c1 "$C1" --mesh "$MESH" --chem tdac --comb "$COMB" --init "$INIT" --hot "$HA" --write "$WA" --keep "$KEEP"
        --name "$NAME_A")
[ "$INIT" = cold ] && ARGS_A+=(--cold "$COLD")
run_stage "$DL_A" "${ARGS_A[@]}"; RC_A=$?
T_A=$(date +%s)
RC_B=null; T_B=null; SKIP_B=""
a_records() {   # есть ли у ступени tdac запись полей позже начала её счёта с химией -> печатает последнюю или пусто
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
    run_stage "$DEADLINE" --c1 "$C1" --mesh "$MESH" --chem tight --comb "$COMB" --init "case:$OUT/$NAME_A" --hot "$HB" \
              --write "$WB" --keep "$KEEP" --name "$NAME_B"
    RC_B=$?
  else
    RC_B=40
    SKIP_B="у ступени tdac (код $RC_A) нет записи полей с химией: tight не запущен"
    echo "[calib_v2_chain] $NAME_B: $SKIP_B" >&2
  fi
  T_B=$(date +%s)
fi
mkdir -p "$OUT"
printf '{"chain": "%s", "stages": "%s", "np": %d, "t0": %d, "deadline": %d, "stage_a": {"case": "%s", "deadline": %d, "exit_code": %d, "t_end": %d}, "stage_b": {"case": "%s", "exit_code": %s, "t_end": %s, "skipped": %s}, "dry_run": %s}\n' \
  "$NAME_A" "$STAGES" "$NP" "$T0" "$DEADLINE" "$NAME_A" "$DL_A" "$RC_A" "$T_A" \
  "$([[ "$STAGES" == *tight* ]] && echo "$NAME_B")" "$RC_B" "$T_B" "$([ -n "$SKIP_B" ] && echo "\"$SKIP_B\"" || echo null)" \
  "$([ "$DRY" = 1 ] && echo true || echo false)" > "$OUT/_chain_${NAME_A}.json"
[ "$RC_A" -ne 0 ] && exit "$RC_A"
[ "$RC_B" != null ] && [ "$RC_B" -ne 0 ] && exit "$RC_B"
exit 0
