#!/usr/bin/env bash
# Kernel-core minimum-trail search for R rounds (detached-friendly).
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"; cd "$HERE"
for R in 3 4 5 6; do
  OUT="results/kernel_R${R}.log"
  echo "===== R=$R  start $(date) =====" | tee "$OUT"
  minizinc --solver cp-sat -p 8 -f --solver-time-limit 3600000 -i \
     thunder_kernel.mzn data_kernel.dzn -D "R=$R;" 2>&1 \
     | grep -vE "Warning: multiple|mzn-stat" | tee -a "$OUT"
  echo "===== R=$R  done $(date) =====" | tee -a "$OUT"
done
