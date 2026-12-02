#!/usr/bin/env bash
# Sequential sweep of Thunder collision searches.  Designed to run detached
# (survives logout); each job writes its own log under results/ and the master
# log collects everything.  Launch with:
#     cd attacks && setsid nohup bash run_batch.sh > results/batch_master.log 2>&1 < /dev/null &
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"; cd "$HERE"
echo "############ BATCH START $(date) pid=$$ ############"

# helper: run_search.sh with the given env assignments
J(){ env "$@" bash run_search.sh; echo; }

# --- sanity / pipeline check: 1 round solves quickly --------------------------
J TAG=chk INST=512 NB=1 R=1 MODE=ctrl  OBJ=active OPT=true  KERNEL=0 TLIMIT=120

# --- VALIDATION: 2-round permutation-level min active (structural bound = 12) --
# (controllable IV; compares kernel levels.  cp-sat streams incumbents.)
J TAG=valid INST=512 NB=1 R=2 MODE=ctrl OBJ=active OPT=true KERNEL=0 TLIMIT=1800
J TAG=valid INST=512 NB=1 R=2 MODE=ctrl OBJ=active OPT=true KERNEL=2 TLIMIT=900
J TAG=valid INST=512 NB=1 R=2 MODE=ctrl OBJ=weight OPT=true KERNEL=0 TLIMIT=1800

# --- SINGLE-BLOCK collisions (real fixed-IV hash) -----------------------------
J TAG=col1 INST=512 NB=1 R=1 MODE=fixed OBJ=active OPT=true KERNEL=0 TLIMIT=600
J TAG=col1 INST=512 NB=1 R=2 MODE=fixed OBJ=active OPT=true KERNEL=0 TLIMIT=1800
J TAG=col1 INST=512 NB=1 R=2 MODE=fixed OBJ=weight OPT=true KERNEL=0 TLIMIT=1800
J TAG=col1 INST=512 NB=1 R=3 MODE=fixed OBJ=active OPT=true KERNEL=0 TLIMIT=2400

# --- TWO-BLOCK collisions (fixed IV, feed-forward across blocks) ---------------
J TAG=col2 INST=512 NB=2 R=1 MODE=fixed OBJ=active OPT=true KERNEL=0 TLIMIT=900
J TAG=col2 INST=512 NB=2 R=2 MODE=fixed OBJ=active OPT=true KERNEL=0 FORCE_FIRST=true TLIMIT=2400

echo "############ BATCH DONE  $(date) ############"
