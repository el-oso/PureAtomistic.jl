using TestItemRunner
using PureXC
using Test, TOML

include(joinpath(@__DIR__, "item_budget.jl"))
include(joinpath(@__DIR__, "shards.jl"))

# Each item's wall time is the lifetime of its test set, created through `item_testset`. With
# TEST_ITEM_BUDGET=<seconds> set, an item over budget that is not listed in test/item_budget.toml
# fails the run; without it the slowest items are only printed.
const ITEM_SETS = Test.DefaultTestSet[]
const ITEM_NAMES = Set{String}()
# The compile time (seconds, compile and recompile) of each item: the process compiles while one item runs at a time, so the
# counter of compile time between the start of an item and the start of the next one is that of the first.
Base.cumulative_compile_timing(true)
const ITEM_COMPILE = Dict{String, Float64}()
const OPEN_ITEM = Ref{Union{Nothing, Tuple{String, Int}}}(nothing)
compile_ns() = Int(sum(Base.cumulative_compile_time_ns()))
function close_item!()
    isnothing(OPEN_ITEM[]) || (ITEM_COMPILE[OPEN_ITEM[][1]] = (compile_ns() - OPEN_ITEM[][2]) / 1.0e9)
    OPEN_ITEM[] = nothing
    return nothing
end
function item_testset(args...; kw...)
    close_item!()
    ts = Test.DefaultTestSet(args...; kw...)
    push!(ITEM_SETS, ts)
    OPEN_ITEM[] = (ts.description, compile_ns())
    return ts
end
named(select) = ti -> (keep = select(ti)::Bool; keep && push!(ITEM_NAMES, ti.name); keep)

function check_item_budget()
    raw = get(ENV, "TEST_ITEM_BUDGET", "")
    budget = isempty(raw) ? Inf : parse(Float64, raw)
    exceptions = get(TOML.parsefile(joinpath(@__DIR__, "item_budget.toml")), "exceptions", Dict{String, Any}())
    close_item!()
    times = ItemBudget.Times([(ts.description, ts.time_end - ts.time_start) for ts in ITEM_SETS if ts.description in ITEM_NAMES && ts.time_end isa Float64])
    # PUREXC_ITEM_TABLE=1 prints every item that ran: run seconds, compile seconds (included in the run seconds) and the name.
    if get(ENV, "PUREXC_ITEM_TABLE", "") == "1"
        println("\nITEM TABLE (run s, compile s, name)")
        for ts in sort(ITEM_SETS; by = ts -> ts.time_start - ts.time_end)
            ts.description in ITEM_NAMES && ts.time_end isa Float64 || continue
            println("ITEM\t", round(ts.time_end - ts.time_start; digits = 2), "\t", round(get(ITEM_COMPILE, ts.description, NaN); digits = 2), "\t", ts.description)
        end
    end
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
# both. Items tagged :generated check the converter of the math files and the generated functionals; PUREXC_GENERATED=1 runs only
# them, and nothing else runs them. PUREXC_TEST_FILES, a comma-separated list of test file names, runs only the
# items of those files, and PUREXC_TEST_ITEMS, a newline-separated list of item names, only the
# items of those names (the mutation runner sets both).
#
# The per-push suite runs only the items listed in test/enabled.toml. An item runs regardless of the
# list when PUREXC_TEST_ITEMS names it, and every item runs (subject to the tags above) with
# PUREXC_EXHAUSTIVE=1, PUREXC_GENERATED=1 or PUREXC_ALL_TESTS=1. PUREXC_NOT_ENABLED=1 runs exactly the items the
# per-push suite leaves out (subject to the tags above), and with PUREXC_NIGHT_SHARD=k those of the files of shard k of test/shards.jl:
# the nightly jobs set both. A listed name that no test item has, or such a name
# in PUREXC_TEST_ITEMS, fails the run.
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
# worker), "Aqua" and "Aqua: persistent tasks" (they load PureXC in new processes) and "core
# closure is binary-free".
const EXHAUSTIVE = get(ENV, "PUREXC_EXHAUSTIVE", "") == "1"
const GENERATED = get(ENV, "PUREXC_GENERATED", "") == "1"
const JULIAC = get(ENV, "PUREXC_JULIAC_BUILD", "") == "1"
const CHECKS = get(ENV, "PUREXC_CHECKS", "") == "1"
const SWEEP = get(ENV, "PUREXC_SWEEP", "") == "1"
const SWEEP_ONLY = get(ENV, "PUREXC_SWEEP", "") == "only"
const FILES = split(get(ENV, "PUREXC_TEST_FILES", ""), ','; keepempty = false)
const ITEMS = split(get(ENV, "PUREXC_TEST_ITEMS", ""), '\n'; keepempty = false)
const ALL_TESTS = get(ENV, "PUREXC_ALL_TESTS", "") == "1"
const NOT_ENABLED = get(ENV, "PUREXC_NOT_ENABLED", "") == "1"
const NIGHT_SHARD = parse(Int, get(ENV, "PUREXC_NIGHT_SHARD", "0"))
0 <= NIGHT_SHARD <= length(NIGHT_SHARDS) || error("PUREXC_NIGHT_SHARD=$NIGHT_SHARD is not a shard: 0 (all) or 1 to $(length(NIGHT_SHARDS))")
const ENABLED = Set{String}(TOML.parsefile(joinpath(@__DIR__, "enabled.toml"))["items"])
const ALL_ITEM_NAMES = Set{String}()

# These files regenerate the vdW-DF continuation grid with the generator of test/scans, which is too slow
# under coverage instrumentation: a run with code coverage and the nightly jobs skip them, and only the exhaustive run that names
# them in PUREXC_TEST_FILES takes them (the workflow vdw-table.yml, which runs when their inputs change).
const COVERAGE = Base.JLOptions().code_coverage != 0
const SLOW_UNDER_COVERAGE = ("vdw_kernel_cont_1_tests.jl", "vdw_kernel_cont_2_tests.jl", "vdw_kernel_cont_3_tests.jl", "vdw_kernel_cont_4_tests.jl")

function selected(ti)
    f = basename(ti.filename)
    # The :gpu items need KernelAbstractions and run in environments of their own (`gpu/runtests.jl`).
    :gpu in ti.tags && return false
    # Throws for a file in no shard, also in a run that sets no shard, so that a new test file cannot drop out of the nightly jobs.
    in_shard = night_shard_of(f) == NIGHT_SHARD || iszero(NIGHT_SHARD)
    push!(ALL_ITEM_NAMES, ti.name)
    NOT_ENABLED && (!in_shard || ti.name in ENABLED) && return false
    isempty(ITEMS) && !ALL_TESTS && !NOT_ENABLED && !EXHAUSTIVE && !GENERATED && !(ti.name in ENABLED) && return false
    slow = f in SLOW_UNDER_COVERAGE
    slow && (COVERAGE || NOT_ENABLED) && return false
    (:generated in ti.tags) == GENERATED || return false
    (:exhaustive in ti.tags) == EXHAUSTIVE || (slow && EXHAUSTIVE && !isempty(FILES)) || return false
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

run_early(ti) = basename(ti.filename) in ("strict_tests.jl", "trim_tests.jl") || ti.name in ("Aqua", "Aqua: persistent tasks", "core closure is binary-free")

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
missing_enabled = sort!(collect(setdiff(ENABLED, ALL_ITEM_NAMES)))
isempty(missing_enabled) || error("test/enabled.toml names no test item: ", join(missing_enabled, "; "))
unknown_items = sort!(collect(setdiff(ITEMS, ALL_ITEM_NAMES)))
isempty(unknown_items) || error("PUREXC_TEST_ITEMS names no test item: ", join(unknown_items, "; "))
# A process that only selects the :sweep items (PUREXC_SWEEP=1 or only) may legitimately select none here.
SWEEP || SWEEP_ONLY || !isempty(ITEM_NAMES) || error(
    "no test item ran; the selection was ", isempty(ITEMS) ? "" : "PUREXC_TEST_ITEMS=$(join(ITEMS, "; ")) ", isempty(FILES) ? "" : "PUREXC_TEST_FILES=$(join(FILES, ",")) ",
    ALL_TESTS ? "PUREXC_ALL_TESTS=1 " : "", NOT_ENABLED ? "PUREXC_NOT_ENABLED=1 " : "", EXHAUSTIVE ? "PUREXC_EXHAUSTIVE=1 " : "", GENERATED ? "PUREXC_GENERATED=1 " : "", "(the tags :checks, :juliac and :sweep and the enabled list also select)",
)
isnothing(late_failure) || throw(late_failure)
sweep_passed || error("the :sweep items failed; their test summary is above")
early_passed || error("the items run before the others failed; their test summary is above")
