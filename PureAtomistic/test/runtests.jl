using TestItemRunner
using PureAtomistic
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

# The juliac build is slow; it runs only when PUREATOMISTIC_JULIAC_BUILD=1.
#
# An item runs only if test/enabled.toml lists it, unless PUREATOMISTIC_ALL_TESTS=1 (the mutation
# runner sets it, since a mutation's `expect` names items outside the list). A listed name that no
# item carries fails the run.
# PUREATOMISTIC_NOT_ENABLED=1 runs exactly the items the per-push job leaves out: the nightly job sets it.
const ENABLED = Set{String}(TOML.parsefile(joinpath(@__DIR__, "enabled.toml"))["items"])
const ALL_TESTS = get(ENV, "PUREATOMISTIC_ALL_TESTS", "") == "1"
const NOT_ENABLED = get(ENV, "PUREATOMISTIC_NOT_ENABLED", "") == "1"
const SEEN = Set{String}()
const FILTER = ti -> (
    push!(SEEN, ti.name); (:gpu ∉ ti.tags) && ((:juliac ∉ ti.tags) || get(ENV, "PUREATOMISTIC_JULIAC_BUILD", "") == "1") &&
        (NOT_ENABLED ? ti.name ∉ ENABLED : ALL_TESTS || ti.name in ENABLED)
)

failure = try
    TestItemRunner.run_tests(dirname(@__DIR__); filter = named(FILTER), testset = item_testset)
    nothing
catch err
    err isa Test.TestSetException || rethrow()
    err
end
check_item_budget()
unseen = sort!(collect(setdiff(ENABLED, NOT_ENABLED ? SEEN : ITEM_NAMES)))
isempty(unseen) || error("test/enabled.toml names items that do not exist or are filtered out: ", join(unseen, "; "))
isempty(ITEM_NAMES) && error("no test item ran; the selection was ", NOT_ENABLED ? "PUREATOMISTIC_NOT_ENABLED=1" : ALL_TESTS ? "PUREATOMISTIC_ALL_TESTS=1" : "the $(length(ENABLED)) items of test/enabled.toml", ", after the :gpu and :juliac tags")
isnothing(failure) || throw(failure)
