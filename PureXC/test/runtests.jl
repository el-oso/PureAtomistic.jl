using TestItemRunner
using PureXC
using Test

# The items tagged :exhaustive take tens of minutes; PUREXC_EXHAUSTIVE=1 runs only them, otherwise
# they are skipped. The juliac build is slow; it runs only when PUREXC_JULIAC_BUILD=1. Items tagged
# :checks (the StrictMode, TrimCheck, allocation, Aqua and other gate checks) run only with
# PUREXC_CHECKS=1, and items tagged :sweep (the BigFloat comparisons above order 3) only with
# PUREXC_SWEEP=1; CI sets both. PUREXC_TEST_FILES, a comma-separated list of test file names, runs
# only the items of those files, and PUREXC_TEST_ITEMS, a newline-separated list of item names, only
# the items of those names (the mutation runner sets both).
# PUREXC_SHARD=k (1 to `length(SHARDS)`) runs only the items of shard k: CI runs one job per shard, as
# one process running everything takes longer than a GitHub-hosted job may run. Unset runs all shards.
#
# With PUREXC_SWEEP=1 the :sweep items run first, in a second Julia process with this process's
# options and threads and PUREXC_SWEEP=only, which selects only them (the items of `SWEEP_ALONE`
# each run after it in a process of their own, with PUREXC_SWEEP=item); this process runs the other
# items once those processes have exited, and the suite fails if any fails. Julia keeps the code it
# compiles until the process exits, and the sweep compiles every functional again at each order
# from 4 to 10; one process running the whole suite with coverage peaks above 16 GB. Waiting for
# the sweep process before running any item keeps this process small while that one runs.
#
# The items that start Julia processes of their own run next, before the other items, so that those
# processes run while this process holds only what it has loaded so far: the items of
# strict_tests.jl (test/strict/check.jl, about 11 GB with coverage), the TrimCheck item (its
# `@validate` runs in a Distributed worker), "Aqua" (its stale-deps and persistent-task checks load
# PureXC in new processes) and "core closure is binary-free".
const EXHAUSTIVE = get(ENV, "PUREXC_EXHAUSTIVE", "") == "1"
const JULIAC = get(ENV, "PUREXC_JULIAC_BUILD", "") == "1"
const CHECKS = get(ENV, "PUREXC_CHECKS", "") == "1"
const SWEEP = get(ENV, "PUREXC_SWEEP", "") == "1"
const SWEEP_ONLY = get(ENV, "PUREXC_SWEEP", "") == "only"
const SWEEP_ITEM = get(ENV, "PUREXC_SWEEP", "") == "item"
const FILES = split(get(ENV, "PUREXC_TEST_FILES", ""), ','; keepempty = false)
const ITEMS = split(get(ENV, "PUREXC_TEST_ITEMS", ""), '\n'; keepempty = false)

# The :sweep items that run each in a Julia process of their own, by file and name: the meta-GGA
# seeds, tpss_x and tpss_c per entry at one order each, whose BigFloat evaluations above order 6
# compile to gigabytes per order.
const SWEEP_ALONE = [
    [("mgga_tests.jl", "meta-GGA seeds per entry at order $K") for K in 4:10];
    [("tpss_tests.jl", "tpss_x per entry at order $K") for K in 4:10];
    [("tpss_c_rules_tests.jl", "tpss_c per entry at order $K") for K in 4:10];
    [("tpss_c_rules_tests.jl", "tpss_c held PBE and single channel at orders 4 to 10")]
]

# The shards of the suite. `files` are test file names: every item of them outside `SWEEP_ALONE` belongs
# to the shard. `alone` are indices into `SWEEP_ALONE`, the items that run in a process of their own,
# which belong to the shard that lists them wherever their file is. Every test file with an item is in
# exactly one `files` and every index of `SWEEP_ALONE` in exactly one `alone`; `shard_of` fails on an
# item of a file that is in none, so a new file cannot drop out of CI.
MGGA_ALONE(k) = k - 3
TPSS_X_ALONE(k) = 7 + k - 3
TPSS_C_ALONE(k) = 14 + k - 3
const HELD_ALONE = 22
const SHARDS = [
    (files = ["array_tests.jl", "blyp_tests.jl", "blyp_sweep_tests.jl"], alone = [TPSS_X_ALONE(9)]),
    (files = ["scan_c_rules_tests.jl"], alone = [TPSS_C_ALONE(10)]),
    (files = ["tpss_c_rules_tests.jl"], alone = [TPSS_X_ALONE(10)]),
    (files = ["pbe_tests.jl", "p86_tests.jl", "double_hybrid_tests.jl", "mpw91_tests.jl"], alone = [HELD_ALONE]),
    (
        files = ["lda_tests.jl", "pz_tests.jl", "vwn_tests.jl", "hybrid_tests.jl", "driver_tests.jl", "contract_tests.jl", "per_entry_tests.jl"],
        alone = [MGGA_ALONE.(4:9); TPSS_C_ALONE(8)],
    ),
    (files = ["mgga_tests.jl", "tpss_tests.jl", "tpss_x_rules_tests.jl", "codeshape_tests.jl", "scan_switch_tests.jl"], alone = [TPSS_X_ALONE.(4:7); TPSS_C_ALONE.(4:7)]),
    (files = ["strict_tests.jl", "trim_tests.jl", "quality_tests.jl", "juliac_tests.jl"], alone = [TPSS_X_ALONE(8); MGGA_ALONE(10)]),
    (files = String[], alone = [TPSS_C_ALONE(9)]),
]

const SHARD = parse(Int, get(ENV, "PUREXC_SHARD", "0"))
0 <= SHARD <= length(SHARDS) || error("PUREXC_SHARD=$SHARD is not a shard: 0 (all) or 1 to $(length(SHARDS))")
const ALONE_SHARD = Dict{Int, Int}(i => k for (k, s) in enumerate(SHARDS) for i in s.alone)
const FILE_SHARD = Dict{String, Int}(f => k for (k, s) in enumerate(SHARDS) for f in s.files)
sum(s -> length(s.alone), SHARDS) == length(ALONE_SHARD) && keys(ALONE_SHARD) == Set(eachindex(SWEEP_ALONE)) ||
    error("every item of SWEEP_ALONE must be in exactly one shard")
sum(s -> length(s.files), SHARDS) == length(FILE_SHARD) || error("a test file is in two shards")

function shard_of(file, name)
    i = findfirst(==((file, name)), SWEEP_ALONE)
    isnothing(i) || return ALONE_SHARD[i]
    return get(FILE_SHARD, file) do
        error("test file $file is in no shard of runtests.jl; add it to `SHARDS`")
    end
end
in_shard(file, name) = (s = shard_of(file, name); iszero(SHARD) || s == SHARD)

function selected(ti)
    in_shard(basename(ti.filename), ti.name) || return false
    (:exhaustive in ti.tags) == EXHAUSTIVE || return false
    (:juliac in ti.tags) && !JULIAC && return false
    (:checks in ti.tags) && !CHECKS && return false
    isempty(FILES) || basename(ti.filename) in FILES || return false
    isempty(ITEMS) || ti.name in ITEMS || return false
    SWEEP_ONLY && (basename(ti.filename), ti.name) in SWEEP_ALONE && return false
    return (:sweep in ti.tags) == (SWEEP_ONLY || SWEEP_ITEM)
end

# With PUREXC_SWEEP=1: one process (PUREXC_SWEEP=only) for the :sweep items outside SWEEP_ALONE,
# then one process (PUREXC_SWEEP=item) for each selected item of SWEEP_ALONE, in turn.
sweep_passed = if SWEEP
    threads = "$(Threads.threadpoolsize(:default)),$(Threads.threadpoolsize(:interactive))"
    sweep_cmd(env...) = addenv(`$(Base.julia_cmd()) --threads=$threads --project=$(Base.active_project()) $(@__FILE__)`, env...)
    alone = [name for (file, name) in SWEEP_ALONE if in_shard(file, name) && (isempty(FILES) || file in FILES) && (isempty(ITEMS) || name in ITEMS)]
    cmds = [sweep_cmd("PUREXC_SWEEP" => "only"); [sweep_cmd("PUREXC_SWEEP" => "item", "PUREXC_TEST_ITEMS" => name) for name in alone]]
    # `map`, not `all`: every process runs, also after one has failed.
    all(map(cmd -> success(run(ignorestatus(cmd))), cmds))
else
    true
end

run_early(ti) = basename(ti.filename) in ("strict_tests.jl", "trim_tests.jl") || ti.name in ("Aqua", "core closure is binary-free")

early_passed = try
    TestItemRunner.run_tests(dirname(@__DIR__); filter = ti -> selected(ti) && run_early(ti))
    true
catch err
    err isa Test.TestSetException || rethrow()
    false
end

TestItemRunner.run_tests(dirname(@__DIR__); filter = ti -> selected(ti) && !run_early(ti))

sweep_passed || error("the :sweep items failed; their test summary is above")
early_passed || error("the items run before the others failed; their test summary is above")
