#!/bin/bash
# The QuantumEngine items that catch an undeclared public name, a stale import or a stale mutation
# entry, run alone. Run it on the rebased commit, before the push; the first line names that commit.
# More item names can follow as arguments.
cd "$(dirname "$0")/../.." || exit 2
git log --oneline -1
julia --project=QuantumEngine/test -e 'using Pkg; Pkg.instantiate()' || exit 3
export QUANTUMENGINE_CHECKS=1
export QUANTUMENGINE_TEST_ITEMS="$(printf '%s\n' \
    "Aqua" \
    "ExplicitImports" \
    "submodules read only each other's public names" \
    "mutation entries: each find occurs exactly once" \
    "$@")"
exec julia -t 2 --check-bounds=yes --project=QuantumEngine/test QuantumEngine/test/runtests.jl
