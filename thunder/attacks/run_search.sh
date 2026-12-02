#!/usr/bin/env bash
# Run one Thunder collision / trail search.  Configure via environment variables.
#
#   INST   512 | 768 | 1024        (hash instance)                 default 512
#   NB     number of message blocks                                default 1
#   R      rounds per Thunder-p call                               default 2
#   MODE   fixed | ctrl            (fixed-IV hash | controllable)  default fixed
#   OBJ    active | weight         (minimise S-boxes | trail wt)   default active
#   OPT    true | false           (optimise | satisfy-in-bounds)   default true
#   KERNEL 0,1,2,...               (force theta-kernel rounds 1..K) default 0
#   ZSYM   true | false            (z-translation symmetry break)   default true
#   FORCE_FIRST true|false         (block 1 must be active)         default false
#   MAXACT / MAXW  integer bounds  (default: auto loose)
#   SOLVER cp-sat | chuffed | gecode | ...                         default cp-sat
#   PAR    worker threads (cp-sat only)                            default 8
#   TLIMIT wall-clock seconds for the solver                       default 1800
#   TAG    label used in the result filename                       default run
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"

INST=${INST:-512}; NB=${NB:-1}; R=${R:-2}
MODE=${MODE:-fixed}; OBJ=${OBJ:-active}; OPT=${OPT:-true}
KERNEL=${KERNEL:-0}; ZSYM=${ZSYM:-true}; FORCE_FIRST=${FORCE_FIRST:-false}
SOLVER=${SOLVER:-cp-sat}; PAR=${PAR:-8}; TLIMIT=${TLIMIT:-1800}; TAG=${TAG:-run}

FIXED_IV=true; [ "$MODE" = ctrl ] && FIXED_IV=false
OBJMODE=0;     [ "$OBJ"  = weight ] && OBJMODE=1
CAP=$(( NB*R*320 ))
MAXACT=${MAXACT:-$CAP}
MAXW=${MAXW:-$(( CAP*1000*4 ))}

DATA="$HERE/data_inst${INST}.dzn"
OUT="$HERE/results/${TAG}_i${INST}_NB${NB}_R${R}_${MODE}_${OBJ}_K${KERNEL}.log"
MS=$(( TLIMIT*1000 ))

PARARGS=(); [ "$SOLVER" = cp-sat ] && PARARGS=(-p "$PAR")

{
  echo "================================================================"
  echo "[$(date)] START  inst=$INST NB=$NB R=$R mode=$MODE obj=$OBJ opt=$OPT"
  echo "           kernel=$KERNEL zsym=$ZSYM force_first=$FORCE_FIRST"
  echo "           solver=$SOLVER par=$PAR tlimit=${TLIMIT}s maxact=$MAXACT maxw=$MAXW"
  echo "----------------------------------------------------------------"
} | tee "$OUT"

minizinc --solver "$SOLVER" "${PARARGS[@]}" --solver-time-limit "$MS" -s -i \
  "$HERE/thunder_collision.mzn" "$DATA" \
  -D "NB=$NB; R=$R; FIXED_IV=$FIXED_IV; OBJMODE=$OBJMODE; OPT=$OPT; KERNEL=$KERNEL; FORCE_FIRST=$FORCE_FIRST; ZSYM=$ZSYM; MAXACT=$MAXACT; MAXW=$MAXW;" \
  2>&1 | grep -vE "Warning: multiple executables" | tee -a "$OUT"

echo "[$(date)] END  -> $OUT" | tee -a "$OUT"
