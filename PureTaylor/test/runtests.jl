using TestItemRunner
using PureTaylor

# The items tagged :exhaustive take minutes to hours; PURETAYLOR_EXHAUSTIVE=1 runs only them, otherwise
# they are skipped. PURETAYLOR_SHARD=k (1 to 8) then runs only the exhaustive items tagged :shard<k>
# (CI runs one job per shard); unset runs them all.
const EXHAUSTIVE = get(ENV, "PURETAYLOR_EXHAUSTIVE", "") == "1"
const SHARD = get(ENV, "PURETAYLOR_SHARD", "")
isempty(SHARD) || parse(Int, SHARD) in 1:8 || error("PURETAYLOR_SHARD=$SHARD is not a shard: 1 to 8")
@run_package_tests filter = ti -> (:exhaustive in ti.tags) == EXHAUSTIVE &&
    (!EXHAUSTIVE || isempty(SHARD) || Symbol("shard", SHARD) in ti.tags)
