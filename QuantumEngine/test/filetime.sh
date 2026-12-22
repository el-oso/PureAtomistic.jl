#!/bin/bash
# Seconds of one nightly test file at two commits on this host: filetime.sh <file.jl> <before> <after>.
# Run it through xcjob; the two numbers go into the commit message of the change.
file=${1:?test file}; before=${2:?commit}; after=${3:?commit}
root=$(cd "$(dirname "$0")/../.." && pwd)
for ref in "$before" "$after" "$before" "$after"; do
    dir=$(mktemp -d)
    git -C "$root" worktree add -q --detach "$dir" "$ref" || exit 2
    start=$(date +%s.%N)
    (cd "$dir" && QUANTUMENGINE_ALL_TESTS=1 QUANTUMENGINE_TEST_FILES="$file" \
        julia -t 2 --check-bounds=yes --project=QuantumEngine/test QuantumEngine/test/runtests.jl > /dev/null 2>&1)
    rc=$?
    echo "$ref rc=$rc $(echo "$(date +%s.%N) - $start" | bc) s"
    git -C "$root" worktree remove --force "$dir"
done
