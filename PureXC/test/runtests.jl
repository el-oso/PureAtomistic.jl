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
# options and threads and PUREXC_SWEEP=only, which selects only them; this process runs the other
# items once that process has exited, and the suite fails if either fails. Julia keeps the code it
# compiles until the process exits, and the sweep compiles every functional again at each order
# from 4 to 10; one process running the whole suite with coverage peaks above 16 GB. Waiting for
# the sweep process before running any item keeps this process small while that one runs.
#
# The items of strict_tests.jl run next, before the other items: each starts its own Julia process
# (test/strict/check.jl, about 11 GB with coverage), which runs while this process holds only what
# it has loaded so far.
const EXHAUSTIVE = get(ENV, "PUREXC_EXHAUSTIVE", "") == "1"
const JULIAC = get(ENV, "PUREXC_JULIAC_BUILD", "") == "1"
const CHECKS = get(ENV, "PUREXC_CHECKS", "") == "1"
const SWEEP = get(ENV, "PUREXC_SWEEP", "") == "1"
const SWEEP_ONLY = get(ENV, "PUREXC_SWEEP", "") == "only"
const FILES = split(get(ENV, "PUREXC_TEST_FILES", ""), ','; keepempty = false)
const ITEMS = split(get(ENV, "PUREXC_TEST_ITEMS", ""), '\n'; keepempty = false)

function selected(ti)
    (:exhaustive in ti.tags) == EXHAUSTIVE || return false
    (:juliac in ti.tags) && !JULIAC && return false
    (:checks in ti.tags) && !CHECKS && return false
    isempty(FILES) || basename(ti.filename) in FILES || return false
    isempty(ITEMS) || ti.name in ITEMS || return false
    return (:sweep in ti.tags) == SWEEP_ONLY
end

sweep_passed = if SWEEP
    threads = "$(Threads.threadpoolsize(:default)),$(Threads.threadpoolsize(:interactive))"
    success(run(ignorestatus(addenv(`$(Base.julia_cmd()) --threads=$threads --project=$(Base.active_project()) $(@__FILE__)`, "PUREXC_SWEEP" => "only"))))
else
    true
end

strict_first(ti) = basename(ti.filename) == "strict_tests.jl"

strict_passed = try
    TestItemRunner.run_tests(dirname(@__DIR__); filter = ti -> selected(ti) && strict_first(ti))
    true
catch err
    err isa Test.TestSetException || rethrow()
    false
end

TestItemRunner.run_tests(dirname(@__DIR__); filter = ti -> selected(ti) && !strict_first(ti))

sweep_passed || error("the :sweep items failed; their test summary is above")
strict_passed || error("the items of strict_tests.jl failed; their test summary is above")
