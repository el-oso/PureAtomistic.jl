using TestItemRunner
using QuantumEngine
using Test, TOML
using LinearAlgebra: BLAS

# The machine, so a CI log shows which CPU and BLAS a run had.
println("CPU: ", Sys.cpu_info()[1].model, " (", Sys.CPU_NAME, "), ", Threads.nthreads(), " threads; BLAS: ", BLAS.get_config(), ", ", BLAS.get_num_threads(), " threads")

include(joinpath(@__DIR__, "item_budget.jl"))

# On macOS the first SCF of a process writes an advice to standard error, which some items compare: it is given here, unseen.
Sys.isapple() && Base.CoreLogging.with_logger(QuantumEngine.SCF._advise_accelerate, Base.CoreLogging.NullLogger())

# Each item's wall time is the lifetime of its test set, created through `item_testset`. With
# TEST_ITEM_BUDGET=<seconds> set, an item over budget that is not listed in test/item_budget.toml
# fails the run; without it the slowest items are only printed.
const ITEM_SETS = Test.DefaultTestSet[]
# The process's compile time (ns) when each item's test set was created; items run one after another, so the
# difference to the next item's value is the compile time spent in that item.
const COMPILE_AT = UInt64[]
const ITEM_NAMES = Set{String}()
item_testset(args...; kw...) = (ts = Test.DefaultTestSet(args...; kw...); push!(ITEM_SETS, ts); push!(COMPILE_AT, Base.cumulative_compile_time_ns()[1]); ts)
# A test set has ended when its end time is set; Julia 1.13 holds 0.0 there until then, earlier versions `nothing`.
has_ended(ts) = ts.time_end isa Float64 && ts.time_end > 0
const COLLECTED_NAMES = Set{String}()
named(select) = ti -> (push!(COLLECTED_NAMES, ti.name); keep = select(ti)::Bool; keep && push!(ITEM_NAMES, ti.name); keep)

# Compile seconds of each finished item, by item description.
function item_compile_times()
    compile_ends = vcat(COMPILE_AT[2:end], Base.cumulative_compile_time_ns()[1])
    return Dict{String, Float64}(ts.description => min((compile_ends[i] - COMPILE_AT[i]) / 1.0e9, ts.time_end - ts.time_start) for (i, ts) in enumerate(ITEM_SETS) if has_ended(ts))
end

function check_item_budget()
    raw = get(ENV, "TEST_ITEM_BUDGET", "")
    budget = isempty(raw) ? Inf : parse(Float64, raw)
    exceptions = get(TOML.parsefile(joinpath(@__DIR__, "item_budget.toml")), "exceptions", Dict{String, Any}())
    compile = item_compile_times()
    runs = [(ts.description, ts.time_end - ts.time_start - compile[ts.description]) for ts in ITEM_SETS if ts.description in ITEM_NAMES && has_ended(ts)]
    times = ItemBudget.Times(runs)
    total = sum((ts.time_end - ts.time_start for ts in ITEM_SETS if ts.description in ITEM_NAMES && has_ended(ts)); init = 0.0)
    println("\nItem time in total: ", round(total; digits = 1), " s, of which ", round(sum(last, runs; init = 0.0); digits = 1), " s run time and ", round(total - sum(last, runs; init = 0.0); digits = 1), " s compile time; ", round(abs(total - 1500) / 60; digits = 1), total > 1500 ? " min above" : " min below", " the 25 min target")
    total > 10 && iszero(sum(values(compile))) && error("the compile-time counter reads zero over $(round(total; digits = 1)) s of items")
    shown = ItemBudget.slowest(times, budget)
    isempty(shown) || println("\nTest items ", isinf(budget) ? "(20 slowest by run time; columns: run, compile)" : "over the $(budget) s run-time budget", ":\n", join((string(rpad(round(t; digits = 2), 9), rpad(round(get(compile, n, 0.0); digits = 2), 9), n, haskey(exceptions, n) ? "  [exception: $(exceptions[n])]" : "") for (n, t) in shown), "\n"))
    over = ItemBudget.violations(shown, collect(String, keys(exceptions)), budget)
    isempty(over) || error("test items over the $(budget) s budget: ", join(over, "; "))
    return nothing
end

# The report of the selected items: those finished with their run and compile seconds, those running and those that have not
# started. It is built as one string and written once, to stderr and to the file QE_REPORT_FILE names, so that the output of
# items running in parallel cannot break its lines and the job can print the file after the run.
function item_report(title)
    compile = item_compile_times()
    done = [(ts.time_end - ts.time_start, get(compile, ts.description, 0.0), ts.description) for ts in ITEM_SETS if has_ended(ts) && ts.description in ITEM_NAMES]
    running = [ts.description for ts in ITEM_SETS if !(has_ended(ts)) && ts.description in ITEM_NAMES]
    waiting = sort!(collect(setdiff(ITEM_NAMES, (ts.description for ts in ITEM_SETS))))
    io = IOBuffer()
    println(io, "\n", title, ": ", length(done), " of ", length(ITEM_NAMES), " selected items finished in ", round(sum(first, done; init = 0.0); digits = 1), " s, of which ", round(sum(x -> x[2], done; init = 0.0); digits = 1), " s compile time. Finished items by time (total, compile):")
    foreach(((t, c, n),) -> println(io, rpad(round(t; digits = 2), 9), rpad(round(c; digits = 2), 9), n), sort!(done; rev = true))
    println(io, "Running (", length(running), "): ", join(running, "; "))
    println(io, "Not started (", length(waiting), "): ", join(waiting, "; "))
    report = String(take!(io))
    path = get(ENV, "QE_REPORT_FILE", "")
    isempty(path) || write(path, report)
    # Every name has a test set and every set has ended; a run cut off or crashed leaves a name in one of the two lists.
    complete = isempty(running) && isempty(waiting)
    (complete && isempty(path)) || print(stderr, report)
    return complete
end

# QE_DEADLINE_S=<seconds> stops the run after that long with `item_report`, so that a job stopped by its time limit shows
# where the time went. The seconds count from the start of this script, after the packages are installed.
function stop_at_deadline(seconds)
    return Threads.@spawn begin
        sleep(seconds)
        item_report("Deadline of $(seconds) s reached")
        exit(1)
    end
end
deadline = parse(Float64, get(ENV, "QE_DEADLINE_S", "0"))
deadline > 0 && stop_at_deadline(deadline)

# QE_PROGRESS=1 prints each item's seconds when it ends (`ITEM`) and, the first time it is seen running, its name
# (`RUNNING`), so that a run stopped from outside still shows which items were slow and which one was running.
# The lines go to the stream that was standard error when the run started: a test that redirects the streams of the process (`redirect_stdio`) must not
# capture them.
const PROGRESS_IO = stderr
progress_line(args...) = println(PROGRESS_IO, args...)
function print_progress()
    return Threads.@spawn begin
        ended = Set{Int}()
        started = Set{Int}()
        while true
            sleep(10)
            for i in 1:length(ITEM_SETS)
                ts = ITEM_SETS[i]
                if has_ended(ts)
                    i in ended && continue
                    push!(ended, i)
                    progress_line("ITEM ", rpad(round(ts.time_end - ts.time_start; digits = 1), 8), ts.description)
                elseif !(i in started)
                    push!(started, i)
                    progress_line("RUNNING ", ts.description)
                end
            end
        end
    end
end
get(ENV, "QE_PROGRESS", "") == "1" && print_progress()

include(joinpath(@__DIR__, "shards.jl"))

# Items tagged :juliac (slow builds) run only with QUANTUMENGINE_JULIAC_BUILD=1, :oracle items only
# when QUANTUM_ENGINE_ORACLE names the oracle binary, :oracle_src items only when
# QUANTUM_ENGINE_ORACLE_SRC names the oracle source checkout, :slow items only with QUANTUMENGINE_SLOW=1
# (QUANTUMENGINE_SLOW=only runs only them, which a nightly job sets with QUANTUMENGINE_ALL_TESTS=1),
# :blocked_on_purexc items (waiting for a PureXC functional) only with
# QUANTUMENGINE_PUREXC_BLOCKED=1, :checks items (the StrictMode, TrimCheck, Aqua, layer and other
# gate checks) only with QUANTUMENGINE_CHECKS=1, which CI sets, and :gpu items never in this suite.
# :scan items (the whole-package StrictMode scan) run only with QUANTUMENGINE_SCAN=1, and then only they run, unless an item, file or ONLY selection names them. Items tagged :reference (they write a stored reference file) run only when
# QUANTUMENGINE_TEST_ITEMS names them.
# QUANTUMENGINE_ONLY=<stem> runs only the items of the test file `<stem>.jl`. QUANTUMENGINE_TEST_FILES, a
# comma-separated list of test file names, runs only the items of those files, and
# QUANTUMENGINE_TEST_ITEMS, a newline-separated list of item names, only the items of those names (the
# mutation runner sets both). A name in QUANTUMENGINE_TEST_ITEMS that no item carries is an error after the run.
const JULIAC = get(ENV, "QUANTUMENGINE_JULIAC_BUILD", "") == "1"
const ORACLE = !isempty(get(ENV, "QUANTUM_ENGINE_ORACLE", ""))
const SLOW = get(ENV, "QUANTUMENGINE_SLOW", "") in ("1", "only")
const SLOW_ONLY = get(ENV, "QUANTUMENGINE_SLOW", "") == "only"
const PUREXC_BLOCKED = get(ENV, "QUANTUMENGINE_PUREXC_BLOCKED", "") == "1"
const ORACLE_SRC = !isempty(get(ENV, "QUANTUM_ENGINE_ORACLE_SRC", ""))
const CHECKS = get(ENV, "QUANTUMENGINE_CHECKS", "") == "1"
const SCAN = get(ENV, "QUANTUMENGINE_SCAN", "") == "1"
const COUNTED_MODE = get(ENV, "QUANTUMENGINE_COUNTED", "")
COUNTED_MODE in ("", "only", "without") || error("QUANTUMENGINE_COUNTED=$COUNTED_MODE is not only or without")
const ONLY = get(ENV, "QUANTUMENGINE_ONLY", "")
const FILES = split(get(ENV, "QUANTUMENGINE_TEST_FILES", ""), ','; keepempty = false)
const ITEMS = split(get(ENV, "QUANTUMENGINE_TEST_ITEMS", ""), '\n'; keepempty = false)

# The per-push suite runs only the items named in test/enabled.toml. QUANTUMENGINE_TEST_ITEMS (the
# mutation runner), QUANTUMENGINE_TEST_FILES and QUANTUMENGINE_ONLY (every item of the selected files, listed
# or not), QUANTUMENGINE_ALL_TESTS=1 (a full local run) bypass the list. An enabled name that no item carries is an error after the run.
# QUANTUMENGINE_NOT_ENABLED=1 (with ALL_TESTS) runs the items that are not on the list: the nightly full-suite job runs
# those, and takes the coverage of the listed items from the last per-push run.
const ALL_TESTS = get(ENV, "QUANTUMENGINE_ALL_TESTS", "") == "1"
const NOT_ENABLED = get(ENV, "QUANTUMENGINE_NOT_ENABLED", "") == "1"
const ENABLED = Set{String}(TOML.parsefile(joinpath(@__DIR__, "enabled.toml"))["items"])
# The items of test/counted.toml are the ones that run under line counting at night: QUANTUMENGINE_COUNTED=only runs exactly them, `without` runs the others.
const COUNTED = Set{String}(TOML.parsefile(joinpath(@__DIR__, "counted.toml"))["items"])
# The nightly job without line counting (QUANTUMENGINE_NOT_ENABLED=1, COUNTED=without) runs the items of test/night.toml, and every other item that the
# per-push list leaves out only when a source of its test file changed. QUANTUMENGINE_CHANGED, a comma-separated list of the files that changed since
# the last green night, relative to QuantumEngine/ (`src/scf/rohf.jl`, `../PureXC/src/PureXC.jl`, `test/cif_tests.jl`, `../.github/workflows/CI.yml`),
# says which. The sources of a test file are the entry of test/night_sources.toml; a name ending in `/` stands for every file below it.
# Unset, nothing is narrowed.
const CHANGED = haskey(ENV, "QUANTUMENGINE_CHANGED") ? split(ENV["QUANTUMENGINE_CHANGED"], ','; keepempty = false) : nothing
const NIGHT = Set{String}(TOML.parsefile(joinpath(@__DIR__, "night.toml"))["items"])
const FILE_SOURCES = TOML.parsefile(joinpath(@__DIR__, "night_sources.toml"))["files"]

# Whether a changed file is the source (a file, or a directory with its files).
is_source(changed, source) = endswith(source, '/') ? startswith(changed, source) : changed == source

# A changed file of the test folder that holds no items and is no list or script of its own (a fixture, a setup, the test environment) changes every test file.
is_shared_test_file(c) = startswith(c, "test/") && !endswith(c, "_tests.jl") && !any(p -> startswith(c, p), ("test/gpu/", "test/scans/", "test/coverage/")) &&
    basename(c) ∉ ("night.toml", "night_sources.toml", "counted.toml", "enabled.toml", "shards.jl")

# Whether a source file of the test file changed, or the test file, or a shared file of the test folder.
function covers_changed(file)
    isnothing(CHANGED) && return true
    sources = get(FILE_SOURCES, file, String[])
    return any(c -> c == "test/$file" || is_shared_test_file(c) || any(s -> is_source(c, s), sources), CHANGED)
end
const ALLOWLIST_ACTIVE = !(ALL_TESTS || !isempty(ITEMS) || !isempty(FILES) || !isempty(ONLY))

# QE_SHARD=k (1 to `length(SHARDS)`, `test/shards.jl`) runs only the items of the test files of shard k:
# CI runs one job per shard. Unset runs all shards. An item of a file that is in no shard is an error.
const SHARD = parse(Int, get(ENV, "QE_SHARD", "0"))
0 <= SHARD <= length(SHARDS) || error("QE_SHARD=$SHARD is not a shard: 0 (all) or 1 to $(length(SHARDS))")
in_shard(file) = (s = shard_of(file); iszero(SHARD) || s == SHARD)
function selected(ti)
    explicit = !isempty(ITEMS) || !isempty(FILES) || !isempty(ONLY)
    (SCAN ? (:scan in ti.tags) : (explicit || !(:scan in ti.tags))) || return false
    COUNTED_MODE == "only" && !(ti.name in COUNTED) && return false
    COUNTED_MODE == "without" && ti.name in COUNTED && return false
    ALLOWLIST_ACTIVE && !(ti.name in ENABLED) && return false
    NOT_ENABLED && ti.name in ENABLED && return false
    NOT_ENABLED && COUNTED_MODE != "only" && !(ti.name in NIGHT) && !covers_changed(basename(ti.filename)) && return false
    in_shard(basename(ti.filename)) || return false
    (:juliac in ti.tags) && !JULIAC && return false
    (:oracle in ti.tags) && !ORACLE && return false
    (:oracle_src in ti.tags) && !ORACLE_SRC && return false
    (:slow in ti.tags) && !SLOW && return false
    SLOW_ONLY && !(:slow in ti.tags) && return false
    (:reference in ti.tags) && isempty(ITEMS) && return false
    (:checks in ti.tags) && !CHECKS && return false
    (:blocked_on_purexc in ti.tags) && !PUREXC_BLOCKED && return false
    (:gpu in ti.tags) && return false
    isempty(FILES) || basename(ti.filename) in FILES || return false
    isempty(ITEMS) || ti.name in ITEMS || return false
    return isempty(ONLY) || splitext(basename(ti.filename))[1] == ONLY
end

const FILTER = selected

# The compile-time counter reads zero unless it is switched on before the items run.
Base.cumulative_compile_timing(true)

failure = try
    TestItemRunner.run_tests(dirname(@__DIR__); verbose = true, filter = named(FILTER), testset = item_testset)
    nothing
catch err
    err isa Test.TestSetException || rethrow()
    err
end
if ALLOWLIST_ACTIVE
    missing_items = sort!(collect(setdiff(ENABLED, COLLECTED_NAMES)))
    isempty(missing_items) || error("test/enabled.toml names items that do not exist: ", join(missing_items, "; "))
end
NOT_ENABLED && (missing_night = sort!(collect(setdiff(NIGHT, COLLECTED_NAMES))); isempty(missing_night) || error("test/night.toml names items that do not exist: ", join(missing_night, "; ")))
COUNTED_MODE == "only" && (missing_counted = sort!(collect(setdiff(COUNTED, COLLECTED_NAMES))); isempty(missing_counted) || error("test/counted.toml names items that do not exist: ", join(missing_counted, "; ")))
unknown_items = sort!(collect(setdiff(ITEMS, COLLECTED_NAMES)))
isempty(unknown_items) || error("QUANTUMENGINE_TEST_ITEMS names items that do not exist: ", join(unknown_items, "; "))
isempty(ITEM_NAMES) && error(
    "no test item ran; the selection was ", isempty(ITEMS) ? "" : "QUANTUMENGINE_TEST_ITEMS=$(join(ITEMS, "; ")) ", isempty(FILES) ? "" : "QUANTUMENGINE_TEST_FILES=$(join(FILES, ",")) ",
    isempty(ONLY) ? "" : "QUANTUMENGINE_ONLY=$ONLY ", ALLOWLIST_ACTIVE ? "the items of test/enabled.toml " : "", SHARD == 0 ? "" : "QE_SHARD=$SHARD ", "(the tags also select)",
)
check_item_budget()
item_report("Run ended") || error("selected items did not finish; see the report above")
isnothing(failure) || throw(failure)
