#!/bin/bash
# Run seconds (compile time left out) of one nightly test file at two commits on this host:
# filetime.sh <file.jl> <before> <after>. Run it through xcjob with -m 7 on the Mac or -m 6 on Linux (each fresh
# worktree precompiles QuantumEngine with its workload); the numbers go into the commit message.
# Fails when a run executes no items.
file=${1:?test file}; before=${2:?commit}; after=${3:?commit}
root=$(cd "$(dirname "$0")/../.." && pwd)
status=0
for ref in "$before" "$after" "$before" "$after"; do
    dir=$(mktemp -d)
    git -C "$root" worktree add -q --detach "$dir" "$ref" || exit 2
    out=$(cd "$dir" && julia --project=QuantumEngine/test -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()' 2>&1 \
        && QUANTUMENGINE_ALL_TESTS=1 QUANTUMENGINE_CHECKS=1 QUANTUMENGINE_TEST_FILES="$file" \
        julia -t 2 --check-bounds=yes --project=QuantumEngine/test QuantumEngine/test/runtests.jl 2>&1)
    rc=$?
    line=$(grep -o 'of which [0-9.]* s run time and [0-9.]* s compile time' <<< "$out")
    [[ $line == "of which 0.0 s run time and 0.0 s"* ]] && line=
    echo "$ref rc=$rc ${line:-NO ITEMS RAN}"
    { [ "$rc" -eq 0 ] && [ -n "$line" ]; } || status=1
    git -C "$root" worktree remove --force "$dir"
done
exit $status
