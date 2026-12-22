#!/bin/bash
# Run seconds (compile time left out) of one nightly test file at two commits on this host:
# filetime.sh <file.jl> <before> <after>. Run it through xcjob; the numbers go into the commit message.
file=${1:?test file}; before=${2:?commit}; after=${3:?commit}
root=$(cd "$(dirname "$0")/../.." && pwd)
for ref in "$before" "$after" "$before" "$after"; do
    dir=$(mktemp -d)
    git -C "$root" worktree add -q --detach "$dir" "$ref" || exit 2
    out=$(cd "$dir" && QUANTUMENGINE_ALL_TESTS=1 QUANTUMENGINE_TEST_FILES="$file" \
        julia -t 2 --check-bounds=yes --project=QuantumEngine/test QuantumEngine/test/runtests.jl 2>&1)
    echo "$ref rc=$? $(grep -o 'of which [0-9.]* s run time and [0-9.]* s compile time' <<< "$out")"
    git -C "$root" worktree remove --force "$dir"
done
