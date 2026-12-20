using TestItemRunner
using PureXC
using Test, TOML

include(joinpath(@__DIR__, "item_budget.jl"))

# Each item's wall time is the lifetime of its test set, created through `item_testset`. With
# TEST_ITEM_BUDGET=<seconds> set, an item over budget that is not listed in test/item_budget.toml
# fails the run; without it the slowest items are only printed.
const ITEM_SETS = Test.DefaultTestSet[]
const ITEM_NAMES = Set{String}()
item_testset(args...; kw...) = (ts = Test.DefaultTestSet(args...; kw...); push!(ITEM_SETS, ts); ts)
named(select) = ti -> (keep = select(ti)::Bool; keep && push!(ITEM_NAMES, ti.name); keep)

function check_item_budget()
    raw = get(ENV, "TEST_ITEM_BUDGET", "")
    budget = isempty(raw) ? Inf : parse(Float64, raw)
    exceptions = get(TOML.parsefile(joinpath(@__DIR__, "item_budget.toml")), "exceptions", Dict{String, Any}())
    times = ItemBudget.Times([(ts.description, ts.time_end - ts.time_start) for ts in ITEM_SETS if ts.description in ITEM_NAMES && ts.time_end isa Float64])
    shown = ItemBudget.slowest(times, budget)
    isempty(shown) || println("\nTest items ", isinf(budget) ? "(20 slowest)" : "over the $(budget) s budget", ":\n", join((string(rpad(round(t; digits = 2), 9), n, haskey(exceptions, n) ? "  [exception: $(exceptions[n])]" : "") for (n, t) in shown), "\n"))
    over = ItemBudget.violations(shown, collect(String, keys(exceptions)), budget)
    isempty(over) || error("test items over the $(budget) s budget: ", join(over, "; "))
    return nothing
end

# The items tagged :exhaustive take minutes; PUREXC_EXHAUSTIVE=1 runs only them and the files that a
# run with code coverage skips (`SLOW_UNDER_COVERAGE`), otherwise they are skipped. The juliac build
# is slow; it runs only when PUREXC_JULIAC_BUILD=1. Items tagged :checks
# (the StrictMode, TrimCheck, allocation, Aqua and other gate checks) run only with PUREXC_CHECKS=1,
# and items tagged :sweep (the BigFloat comparisons at order 4) only with PUREXC_SWEEP=1; CI sets
# both. PUREXC_TEST_FILES, a comma-separated list of test file names, runs only the
# items of those files, and PUREXC_TEST_ITEMS, a newline-separated list of item names, only the
# items of those names (the mutation runner sets both).
# PUREXC_SHARD=k (1 to `length(SHARDS)`) runs only the items of shard k: CI runs one job per shard.
# Unset runs all shards.
#
# With PUREXC_SWEEP=1 the :sweep items run first, in a second Julia process with this process's
# options and threads and PUREXC_SWEEP=only, which selects only them; this process runs the other
# items once that process has exited, and the suite fails if any fails. Julia keeps the code it
# compiles until the process exits, so running the sweep in a process of its own keeps this process
# small.
#
# The items that start Julia processes of their own run next, before the other items, so that those
# processes run while this process holds only what it has loaded so far: the items of
# strict_tests.jl (test/strict/check.jl), the TrimCheck item (its `@validate` runs in a Distributed
# worker), "Aqua" (its stale-deps and persistent-task checks load PureXC in new processes) and "core
# closure is binary-free".
const EXHAUSTIVE = get(ENV, "PUREXC_EXHAUSTIVE", "") == "1"
const JULIAC = get(ENV, "PUREXC_JULIAC_BUILD", "") == "1"
const CHECKS = get(ENV, "PUREXC_CHECKS", "") == "1"
const SWEEP = get(ENV, "PUREXC_SWEEP", "") == "1"
const SWEEP_ONLY = get(ENV, "PUREXC_SWEEP", "") == "only"
const FILES = split(get(ENV, "PUREXC_TEST_FILES", ""), ','; keepempty = false)
const ITEMS = split(get(ENV, "PUREXC_TEST_ITEMS", ""), '\n'; keepempty = false)

# These files regenerate the vdW-DF continuation grid with the generator of test/scans, which is too slow
# under coverage instrumentation: a run with code coverage skips them, and the exhaustive run takes them.
const COVERAGE = Base.JLOptions().code_coverage != 0
const SLOW_UNDER_COVERAGE = ("vdw_kernel_cont_1_tests.jl", "vdw_kernel_cont_2_tests.jl", "vdw_kernel_cont_3_tests.jl", "vdw_kernel_cont_4_tests.jl")

# The shards of the suite, by test file. Every test file with an item is in exactly one shard;
# `shard_of` fails on an item of a file that is in none, so a new file cannot drop out of CI.
const SHARDS = [
    (files = ["array_tests.jl", "array_input_tests.jl", "array_predicate_tests.jl", "double_hybrid_tests.jl", "scan_c_rules_tests.jl", "m06_kernels_tests.jl", "m062x_c_rules_tests.jl", "wb97x_d_tests.jl", "wb97m_v_tests.jl", "vdw_tests.jl"],),
    (files = ["strict_tests.jl", "juliac_tests.jl"],),
    # The suite files that run longest are spread over the shards by the time of each file's items, so
    # that no job exceeds 30 minutes.
    (
        files = [
            "codeshape_tests.jl", "codeshape_part_1_tests.jl", "codeshape_part_2_tests.jl", "codeshape_alloc_1_tests.jl", "codeshape_alloc_2_tests.jl", "codeshape_alloc_3_tests.jl", "codeshape_alloc_4_tests.jl", "codeshape_alloc_5_tests.jl", "codeshape_alloc_6_tests.jl", "codeshape_alloc_7_tests.jl", "contract_tests.jl", "scan_switch_tests.jl", "scan_x_rules_tests.jl", "tpss_x_rules_tests.jl",
            "m062x_x_rules_tests.jl",
        ],
    ),
    (
        files = [
            "array_alloc_tests.jl", "array_sums_tests.jl", "array_blocks_tests.jl", "array_wrapped_tests.jl", "array_overlap_tests.jl",
            "trim_tests.jl", "quality_tests.jl",
            "meta_scan_scan_float32_tests.jl", "meta_scan_scan_float64_tests.jl", "meta_scan_tpss_3_float32_tests.jl", "meta_scan_tpss_3_float64_tests.jl", "meta_scan_tpss_4_array_float32_tests.jl", "meta_scan_tpss_4_array_float64_tests.jl", "meta_scan_tpss_4_point_float32_tests.jl", "meta_scan_tpss_4_point_float64_tests.jl", "meta_scan_tpss_c_3_float32_tests.jl", "meta_scan_tpss_c_3_float64_tests.jl", "meta_scan_tpss_c_4_float32_tests.jl", "meta_scan_tpss_c_4_float64_tests.jl", "meta_scan_tpss_float64_tests.jl", "meta_scan_tpss_low_float32_tests.jl", "meta_scan_tpss_low_float64_tests.jl", "meta_scan_tpss_x_c_low_float32_tests.jl",
        ],
    ),
    (files = ["tpss_c_rules_tests.jl", "pbe_tests.jl", "per_entry_tests.jl", "codeshape_alloc_8_tests.jl"],),
    (
        files = [
            "mgga_tests.jl", "mgga_array_tests.jl", "mgga_array_alloc_tests.jl", "m06_tests.jl", "m06_checks_tests.jl", "scan_tests.jl",
            "lda_tests.jl", "hybrid_tests.jl", "m06_c_evaluate_checks_tests.jl",
        ],
    ),
    (
        files = [
            "codeshape_alloc_9_tests.jl", "codeshape_alloc_10_tests.jl",
            "blyp_tests.jl", "blyp_sweep_tests.jl", "m06l_c_rules_tests.jl", "tpss_tests.jl",
            "scan_x_checks_tests.jl", "tpss_xc_tests.jl", "mpw91_tests.jl", "pz_tests.jl", "p86_tests.jl",
            "m06_c_checks_tests.jl", "spin_symmetry_tests.jl", "vwn_tests.jl", "m06l_x_rules_tests.jl", "driver_tests.jl",
        ],
    ),

    # The nonlocal correlation.
    (
        files = [
            "nlc_tests.jl", "vv10_rules_tests.jl", "vv10_energy_tests.jl", "vv10_potential_tests.jl", "vv10_polarized_tests.jl", "vv10_wiring_tests.jl", "nlc_bench_tests.jl",
            "vdw_kernel_tests.jl", "vdw_kernel_cont_1_tests.jl", "vdw_kernel_cont_2_tests.jl", "vdw_kernel_cont_3_tests.jl", "vdw_kernel_cont_4_tests.jl", "vdw_kernel_rows_tests.jl",
            "coverage_filter_tests.jl", "rounding_bound_tests.jl", "vdw_q0_tests.jl", "vdw_df_energy_tests.jl",
        ],
    ),
]

const SHARD = parse(Int, get(ENV, "PUREXC_SHARD", "0"))
0 <= SHARD <= length(SHARDS) || error("PUREXC_SHARD=$SHARD is not a shard: 0 (all) or 1 to $(length(SHARDS))")
const FILE_SHARD = Dict{String, Int}(f => k for (k, s) in enumerate(SHARDS) for f in s.files)
sum(s -> length(s.files), SHARDS) == length(FILE_SHARD) || error("a test file is in two shards")

shard_of(file) = get(FILE_SHARD, file) do
    error("test file $file is in no shard of runtests.jl; add it to `SHARDS`")
end
in_shard(file) = (s = shard_of(file); iszero(SHARD) || s == SHARD)

function selected(ti)
    f = basename(ti.filename)
    in_shard(f) || return false
    slow = f in SLOW_UNDER_COVERAGE
    slow && COVERAGE && return false
    (:exhaustive in ti.tags) == EXHAUSTIVE || (slow && EXHAUSTIVE) || return false
    (:juliac in ti.tags) && !JULIAC && return false
    (:checks in ti.tags) && !CHECKS && return false
    isempty(FILES) || basename(ti.filename) in FILES || return false
    isempty(ITEMS) || ti.name in ITEMS || return false
    return (:sweep in ti.tags) == SWEEP_ONLY
end

# With PUREXC_SWEEP=1: one process (PUREXC_SWEEP=only) for the :sweep items.
sweep_passed = if SWEEP
    threads = "$(Threads.threadpoolsize(:default)),$(Threads.threadpoolsize(:interactive))"
    cmd = addenv(`$(Base.julia_cmd()) --threads=$threads --project=$(Base.active_project()) $(@__FILE__)`, "PUREXC_SWEEP" => "only")
    success(run(ignorestatus(cmd)))
else
    true
end

run_early(ti) = basename(ti.filename) in ("strict_tests.jl", "trim_tests.jl") || ti.name in ("Aqua", "core closure is binary-free")

early_passed = try
    TestItemRunner.run_tests(dirname(@__DIR__); filter = named(ti -> selected(ti) && run_early(ti)), testset = item_testset)
    true
catch err
    err isa Test.TestSetException || rethrow()
    false
end

late_failure = try
    TestItemRunner.run_tests(dirname(@__DIR__); filter = named(ti -> selected(ti) && !run_early(ti)), testset = item_testset)
    nothing
catch err
    err isa Test.TestSetException || rethrow()
    err
end

check_item_budget()
isnothing(late_failure) || throw(late_failure)
sweep_passed || error("the :sweep items failed; their test summary is above")
early_passed || error("the items run before the others failed; their test summary is above")
