using TestItemRunner
using QuantumEngine

include(joinpath(@__DIR__, "shards.jl"))

# Items tagged :juliac (slow builds) run only with QUANTUMENGINE_JULIAC_BUILD=1, :oracle items only
# when QUANTUM_ENGINE_ORACLE names the oracle binary, :oracle_src items only when
# QUANTUM_ENGINE_ORACLE_SRC names the oracle source checkout, :slow items only with QUANTUMENGINE_SLOW=1,
# :blocked_on_purexc items (waiting for a PureXC functional) only with
# QUANTUMENGINE_PUREXC_BLOCKED=1, :checks items (the StrictMode, TrimCheck, Aqua, layer and other
# gate checks) only with QUANTUMENGINE_CHECKS=1, which CI sets, and :gpu items never in this suite.
# QUANTUMENGINE_ONLY=<stem> runs only the items of the test file `<stem>.jl`.
const JULIAC = get(ENV, "QUANTUMENGINE_JULIAC_BUILD", "") == "1"
const ORACLE = !isempty(get(ENV, "QUANTUM_ENGINE_ORACLE", ""))
const SLOW = get(ENV, "QUANTUMENGINE_SLOW", "") == "1"
const PUREXC_BLOCKED = get(ENV, "QUANTUMENGINE_PUREXC_BLOCKED", "") == "1"
const ORACLE_SRC = !isempty(get(ENV, "QUANTUM_ENGINE_ORACLE_SRC", ""))
const CHECKS = get(ENV, "QUANTUMENGINE_CHECKS", "") == "1"
const ONLY = get(ENV, "QUANTUMENGINE_ONLY", "")

# QE_SHARD=k (1 to `length(SHARDS)`, `test/shards.jl`) runs only the items of the test files of shard k:
# CI runs one job per shard. Unset runs all shards. An item of a file that is in no shard is an error.
const SHARD = parse(Int, get(ENV, "QE_SHARD", "0"))
0 <= SHARD <= length(SHARDS) || error("QE_SHARD=$SHARD is not a shard: 0 (all) or 1 to $(length(SHARDS))")
in_shard(file) = (s = shard_of(file); iszero(SHARD) || s == SHARD)

function selected(ti)
    in_shard(basename(ti.filename)) || return false
    (:juliac in ti.tags) && !JULIAC && return false
    (:oracle in ti.tags) && !ORACLE && return false
    (:oracle_src in ti.tags) && !ORACLE_SRC && return false
    (:slow in ti.tags) && !SLOW && return false
    (:checks in ti.tags) && !CHECKS && return false
    (:blocked_on_purexc in ti.tags) && !PUREXC_BLOCKED && return false
    (:gpu in ti.tags) && return false
    return isempty(ONLY) || splitext(basename(ti.filename))[1] == ONLY
end

@run_package_tests filter = selected
