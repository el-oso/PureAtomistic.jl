#!/bin/bash
# Fresh-process A/B of the XC energy and potential between two checkouts of the repository, A (base)
# and B (head):
#
#     vxc_ab.sh <BASE> <HEAD> <OUT> [rounds = 5] [samples = 30] [cells]
#
# Every round runs, for each cell in turn, the arm `vxc_ab_arm.jl` of HEAD in a new process for A, B,
# A, B, each with `--project=<checkout>/QuantumEngine/bench -t 1,0 --gcthreads=1,0`, and appends its
# line to OUT as `<round> <cell> <A1|B1|A2|B2> SAMPLES … CHECK …`. The two A runs of a round are its
# A/A pair. At the end `vxc_ab_summary.jl` prints one line per cell and exits with status 1 unless
# base and head returned bitwise-identical energies and potential sums. `cells` is a comma-separated
# subset of water-lda,water-pbe,benzene-pbe,o2-uks. `JULIA` names the julia binary (default julia).
set -euo pipefail
[ $# -ge 3 ] || { echo "usage: vxc_ab.sh <BASE> <HEAD> <OUT> [rounds] [samples] [cells]" >&2; exit 2; }
BASE=$(cd "$1" && pwd)
HEAD=$(cd "$2" && pwd)
OUT=$3
ROUNDS=${4:-5}
SAMPLES=${5:-30}
CELLS=${6:-water-lda,water-pbe,benzene-pbe,o2-uks}
JULIA=${JULIA:-julia}
ARM=$HEAD/QuantumEngine/test/scans/vxc_ab_arm.jl
: > "$OUT"
echo "base $BASE ($(git -C "$BASE" rev-parse --short HEAD)), head $HEAD ($(git -C "$HEAD" rev-parse --short HEAD))"
echo "$ROUNDS rounds of A, B, A, B per cell, $SAMPLES calls per arm run, 1 thread"
for r in $(seq 1 "$ROUNDS"); do
  for cell in ${CELLS//,/ }; do
    for arm in A1 B1 A2 B2; do
      dir=$BASE
      [ "${arm:0:1}" = B ] && dir=$HEAD
      line=$("$JULIA" --startup-file=no --project="$dir/QuantumEngine/bench" -t 1,0 --gcthreads=1,0 "$ARM" "$cell" "$SAMPLES" | grep '^SAMPLES ')
      echo "$r $cell $arm $line" >> "$OUT"
    done
  done
done
"$JULIA" --startup-file=no --project="$HEAD/QuantumEngine/test" "$HEAD/QuantumEngine/test/scans/vxc_ab_summary.jl" "$OUT"
