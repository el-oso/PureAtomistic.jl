using TestItemRunner
using QuantumEngine

include(joinpath(@__DIR__, "shards.jl"))
using .Shards: SHARDS, shard_of

# Items tagged :juliac (slow builds) run only with QUANTUMENGINE_JULIAC_BUILD=1, :oracle items only
# when QUANTUM_ENGINE_ORACLE names the oracle binary, :oracle_src items only when
# QUANTUM_ENGINE_ORACLE_SRC names the oracle source checkout, :slow items only with QUANTUMENGINE_SLOW=1,
# :blocked_on_purexc items (waiting for a PureXC functional) only with
# QUANTUMENGINE_PUREXC_BLOCKED=1, :checks items (the StrictMode, TrimCheck, Aqua, layer and other
# gate checks) only with QUANTUMENGINE_CHECKS=1, which CI sets, and :gpu items never in this suite.
# :nightly items (minutes each, run by the nightly CI job) run only with QUANTUMENGINE_NIGHTLY=1, and
# then only they run. QUANTUMENGINE_WITH_NIGHTLY=1 runs them together with the other items (the nightly
# coverage run sets it, so the lines they reach count toward the thresholds).
# QUANTUMENGINE_ONLY=<stem> runs only the items of the test file `<stem>.jl`. QUANTUMENGINE_TEST_FILES, a
# comma-separated list of test file names, runs only the items of those files, and
# QUANTUMENGINE_TEST_ITEMS, a newline-separated list of item names, only the items of those names (the
# mutation runner sets both).
const JULIAC = get(ENV, "QUANTUMENGINE_JULIAC_BUILD", "") == "1"
const ORACLE = !isempty(get(ENV, "QUANTUM_ENGINE_ORACLE", ""))
const SLOW = get(ENV, "QUANTUMENGINE_SLOW", "") == "1"
const PUREXC_BLOCKED = get(ENV, "QUANTUMENGINE_PUREXC_BLOCKED", "") == "1"
const ORACLE_SRC = !isempty(get(ENV, "QUANTUM_ENGINE_ORACLE_SRC", ""))
const CHECKS = get(ENV, "QUANTUMENGINE_CHECKS", "") == "1"
const NIGHTLY = get(ENV, "QUANTUMENGINE_NIGHTLY", "") == "1"
const WITH_NIGHTLY = get(ENV, "QUANTUMENGINE_WITH_NIGHTLY", "") == "1"
const ONLY = get(ENV, "QUANTUMENGINE_ONLY", "")
const FILES = split(get(ENV, "QUANTUMENGINE_TEST_FILES", ""), ','; keepempty = false)
const ITEMS = split(get(ENV, "QUANTUMENGINE_TEST_ITEMS", ""), '\n'; keepempty = false)

# QE_SHARD=k (1 to `length(SHARDS)`, `test/shards.jl`) runs only the items of the test files of shard k:
# CI runs one job per shard. Unset runs all shards. An item of a file that is in no shard is an error.
const SHARD = parse(Int, get(ENV, "QE_SHARD", "0"))
0 <= SHARD <= length(SHARDS) || error("QE_SHARD=$SHARD is not a shard: 0 (all) or 1 to $(length(SHARDS))")
in_shard(file) = (s = shard_of(file); iszero(SHARD) || s == SHARD)

function selected(ti)
    WITH_NIGHTLY || (:nightly in ti.tags) == NIGHTLY || return false
    in_shard(basename(ti.filename)) || return false
    (:juliac in ti.tags) && !JULIAC && return false
    (:oracle in ti.tags) && !ORACLE && return false
    (:oracle_src in ti.tags) && !ORACLE_SRC && return false
    (:slow in ti.tags) && !SLOW && return false
    (:checks in ti.tags) && !CHECKS && return false
    (:blocked_on_purexc in ti.tags) && !PUREXC_BLOCKED && return false
    (:gpu in ti.tags) && return false
    isempty(FILES) || basename(ti.filename) in FILES || return false
    isempty(ITEMS) || ti.name in ITEMS || return false
    return isempty(ONLY) || splitext(basename(ti.filename))[1] == ONLY
end

@run_package_tests verbose = true filter = selected
