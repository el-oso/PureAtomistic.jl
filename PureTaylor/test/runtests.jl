using TestItemRunner
using PureTaylor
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

# The items tagged :exhaustive (every Float32, 10^7 Float64 samples, the largest series) run only with
# PURETAYLOR_EXHAUSTIVE=1, and are then the only items that run.
const EXHAUSTIVE = get(ENV, "PURETAYLOR_EXHAUSTIVE", "") == "1"
# Otherwise only the items named in test/enabled.toml run, unless PURETAYLOR_ALL_TESTS=1.
const ALL_TESTS = EXHAUSTIVE || get(ENV, "PURETAYLOR_ALL_TESTS", "") == "1"
const ENABLED = Set{String}(TOML.parsefile(joinpath(@__DIR__, "enabled.toml"))["items"])
const SEEN = Set{String}()
const FILTER = ti -> (push!(SEEN, ti.name); (:exhaustive in ti.tags) == EXHAUSTIVE && (ALL_TESTS || ti.name in ENABLED))

failure = try
    TestItemRunner.run_tests(dirname(@__DIR__); filter = named(FILTER), testset = item_testset)
    nothing
catch err
    err isa Test.TestSetException || rethrow()
    err
end
check_item_budget()
unseen = setdiff(ENABLED, SEEN)
isempty(unseen) || error("test/enabled.toml names no test item: ", join(sort!(collect(unseen)), "; "))
isempty(ITEM_NAMES) && error("no test item ran; the selection was ", EXHAUSTIVE ? "the :exhaustive items (PURETAYLOR_EXHAUSTIVE=1)" : ALL_TESTS ? "PURETAYLOR_ALL_TESTS=1" : "the $(length(ENABLED)) items of test/enabled.toml")
isnothing(failure) || throw(failure)
