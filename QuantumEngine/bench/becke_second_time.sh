#!/usr/bin/env bash
# Timing job: the Becke weight terms and `xc_hessian_fixed!`, one thread, before and after a commit.
# usage: becke_second_time.sh <old rev> <new rev>   (run from the repository root of this checkout's clone)
# 1. weight terms per point, the six-variable series against the present code, in one warm process
#    of the new revision, on water and benzene;
# 2. `xc_hessian_fixed!` in fresh processes, old, new, old, new: first call (compile) and warm median.
set -u
OLD=$1
NEW=$2
REPO=$(git rev-parse --show-toplevel)
SCR=$HOME/Documents/claude/scratch
mkdir -p $SCR
for tag in old new; do
    rev=$OLD
    [ $tag = new ] && rev=$NEW
    W=$SCR/becke-second-$tag
    [ -d $W ] || git -C $REPO worktree add -q -f --detach $W $rev || exit 2
    git -C $W checkout -q --detach $rev || exit 4
    julia --project=$W/QuantumEngine/bench -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()' > /dev/null 2>&1 || exit 3
done
LOCK=$(paste -sd"|" "$(dirname "$XCJOB_PEAK")/clock_before" | sed "s/|/ | /g")
echo "lock: $LOCK"
[ -n "$LOCK" ] || { echo "no clock report, no timing"; exit 2; }
for c in water benzene; do
    timeout 900 julia -t 1 --project=$SCR/becke-second-new/QuantumEngine/bench --check-bounds=auto $SCR/becke-second-new/QuantumEngine/bench/becke_second_bench.jl $c 2>&1 | grep -v "^[│└┌]"
done
for round in 1 2; do
    for tag in old new; do
        echo "arm $tag round $round"
        timeout 1500 julia -t 1 --project=$SCR/becke-second-$tag/QuantumEngine/bench --check-bounds=auto $SCR/becke-second-new/QuantumEngine/bench/becke_second_call.jl 3 water benzene 2>&1 | grep -v "^[│└┌]"
    done
done
