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

function selected(ti)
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
    alone = [name for (file, name) in SWEEP_ALONE if (isempty(FILES) || file in FILES) && (isempty(ITEMS) || name in ITEMS)]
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
