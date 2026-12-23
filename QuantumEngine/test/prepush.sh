#!/bin/bash
# Runic on the changed files, and the QuantumEngine items that catch an undeclared public name, a stale import, a stale mutation
# entry or a test file in no shard, run alone. Run it on the rebased commit, before the push; the first line names that commit.
# More item names can follow as arguments.
cd "$(dirname "$0")/../.." || exit 2
git log --oneline -1
# The changed Julia files are formatted (runic takes about a second for them; Pkg installs it in ~/.julia/bin).
PATH="$PATH:$HOME/.julia/bin"
files=$(git diff --name-only --diff-filter=d origin/main -- '*.jl') || echo "no origin/main in this clone: the formatting is not checked"
[ -z "$files" ] || runic --check $files || exit 4
# Every test file with an item is named in shards.jl, in a nightly shard; a plain text comparison, as the item that checks the same runs
# only in the nightly job.
for f in $(grep -l '^@testitem' QuantumEngine/test/*_tests.jl); do
    sed -n "/^const NIGHT_SHARDS/,/^const NIGHT_FILE_SHARD/p" QuantumEngine/test/shards.jl | grep -q "\"$(basename "$f")\"" || { echo "$(basename "$f") has items but is in no shard of QuantumEngine/test/shards.jl"; exit 5; }
done
julia --project=QuantumEngine/test -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()' || {
    echo "If the manifest holds a version outside a [compat] bound, Pkg.update([\"<that package>\"]) in QuantumEngine/test repairs it."
    exit 3
}
export QUANTUMENGINE_CHECKS=1
export QUANTUMENGINE_TEST_ITEMS="$(printf '%s\n' \
    "Aqua" \
    "ExplicitImports" \
    "submodules read only each other's public names" \
    "mutation entries: each find occurs exactly once" \
    "every test file with an item is in a shard" \
    "$@")"
exec julia -t 2 --project=QuantumEngine/test QuantumEngine/test/runtests.jl
