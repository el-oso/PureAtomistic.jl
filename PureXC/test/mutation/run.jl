# Mutation smoke check. Each entry of mutations.toml names a source file (relative to PureXC/; a
# path into ../PureTaylor names a file of PureXC's path dependency), an exact substring (`find`,
# which must occur exactly once), a deliberate bug (`replace`) and a regex (`expect`) matched
# against the names of the test items and test sets expected to fail. An entry with `libxc = true`
# also instantiates the Libxc environment and runs the Libxc comparison (`test/libxc/runtests.jl`)
# after the main suite, and its failing test sets count with the items. The script first runs the
# unmutated package as a control and stops if the suite fails or never reports (with any entry
# selected that sets `libxc`, the Libxc comparison as well). For each selected entry it then copies
# PureXC and PureTaylor side by side to a temporary directory, applies the one edit, runs the test
# items expected to kill it (below) in a fresh Julia process and classifies the run:
#
#   invalid           the package did not precompile or load, or the suite never reported
#   killed            a test item failed, and a failing item matches `expect`
#   killed_timeout    the run exceeded the time limit and was killed with its whole process
#                     tree; no test reported, so the run proves nothing
#   killed_elsewhere  test items failed, but none matches `expect`
#   survived          the suite passed
#
# The exit status is nonzero when the control fails or any mutation is invalid, times out, survives
# or is killed elsewhere: `expect` names the item that must catch the bug, so a different item
# failing means the intended test no longer does its job.
#
# The table `[tests]` of mutations.toml maps each mutated source file to the test files (names in
# PureXC/test/) that cover it. An entry runs only the items of those files that `expect` names: each
# `@testitem` whose name matches it or that holds a `@testset` whose name matches it, leaving out
# the items tagged `:exhaustive` or `:juliac`, which the suite runs only on request. The names reach
# test/runtests.jl as `PUREXC_TEST_FILES` and `PUREXC_TEST_ITEMS`, with `PUREXC_CHECKS=1` and
# `PUREXC_SWEEP=1` so that items tagged `:checks` or `:sweep` run too; the control runs the union of
# the items of the selected entries. Before any run, each selected entry's source file must have a
# row, and its `expect` must name such an item (or, with `libxc = true`, a `@testset` of the Libxc
# comparison, whose run follows the items, or replaces them where `expect` names none), so that an
# entry whose expected item would not run fails at once.
#
# Usage: julia run.jl [filter ...]
# A filter is a regular expression matched against mutation names; with none, all run.
# Set MUTATION_LOG_DIR to keep each run's log as <name>.log. Set MUTATION_TIMEOUT_S to the time
# limit in seconds for one mutated run (default 1800); the unmutated control has no limit.
# Set MUTATION_NO_CONTROL=1 to skip the control run when running the entries in several batches
# after one passing control. Set MUTATION_SHARD=k/n to run only the k-th of n shards of the selected
# entries (each shard runs its own control). The shards are balanced by the measured time of each
# entry in times.toml, which must hold a time for every entry and no other name: longest first, each
# entry goes to the shard with the smallest total so far.

using TOML

const PKG_DIR = dirname(dirname(@__DIR__))
const TAYLOR_DIR = joinpath(dirname(PKG_DIR), "PureTaylor")
const DEFAULT_TIMEOUT_S = 1800.0

# Copy a package tree, leaving out coverage files and the juliac build.
function copy_package(src, dst)
    mkpath(dst)
    for name in readdir(src)
        s, d = joinpath(src, name), joinpath(dst, name)
        endswith(name, ".cov") && continue
        if isdir(s) && !islink(s)
            s == joinpath(PKG_DIR, "juliac", "build") && continue
            copy_package(s, d)
        else
            cp(s, d; follow_symlinks = false)
        end
    end
    return nothing
end

source(root, m) = normpath(joinpath(root, m["file"]))

function apply_mutation(dst, m)
    path = source(dst, m)
    isfile(path) || error("mutation $(m["name"]): no file $(m["file"])")
    src = read(path, String)
    n = count(m["find"], src)
    n == 1 || error("mutation $(m["name"]): `find` occurs $n times in $(m["file"]), expected exactly 1")
    write(path, replace(src, m["find"] => m["replace"]; count = 1))
    return nothing
end

# Names of the test items (main suite) and test sets (Libxc comparison) that reported a failure
# or an error in `log`.
failed_items(log::AbstractString) = unique(
    [m.captures[1] for m in eachmatch(r"^(.+?): (?:Test Failed|Error During Test) at "m, log)]
)

# Verdict for a run with exit status `ok` and output `log`; `expect` is a regex for item names.
function classify(ok::Bool, log::AbstractString, expect::AbstractString)
    items = failed_items(log)
    # A LoadError or ParseError counts only when no test item reported: failing items print
    # their own stack traces, which contain LoadError lines.
    invalid = occursin("Failed to precompile", log) || !occursin("Test Summary:", log) ||
        (isempty(items) && occursin(r"LoadError|ParseError", replace(log, "LoadError: Some tests did not pass" => "")))
    invalid && return :invalid, items
    ok && return :survived, items
    isempty(items) && return :invalid, items
    return any(i -> occursin(Regex(expect), i), items) ? :killed : :killed_elsewhere, items
end

# Run `cmd` with output to `io`. The child is its own process-group leader, so on timeout one
# SIGKILL to the group ends it and every process it started (Pkg.test spawns further Julia
# processes). Returns `(ok, timed_out)`.
function run_limited(cmd, io, limit)
    proc = run(pipeline(detach(cmd); stdout = io, stderr = io); wait = false)
    pid = getpid(proc)
    deadline = time() + limit
    while process_running(proc)
        if time() > deadline
            run(ignorestatus(`kill -KILL -- -$pid`))
            wait(proc)
            return false, true
        end
        sleep(0.5)
    end
    return success(proc), false
end

# Time limit in seconds for one mutated run.
function timeout_s()
    t = tryparse(Float64, get(ENV, "MUTATION_TIMEOUT_S", string(DEFAULT_TIMEOUT_S)))
    (isnothing(t) || t <= 0) && error("MUTATION_TIMEOUT_S must be a positive number of seconds")
    return t
end

# Run the test items `items` of the test files `files` (and, with `libxc`, the Libxc comparison)
# on a copy of PureXC and PureTaylor, after applying `m` when it is given.
function run_suite(m, logdir, name, files, items; libxc = false)
    dir = mktempdir()
    try
        dst = joinpath(dir, "PureXC")
        copy_package(PKG_DIR, dst)
        copy_package(TAYLOR_DIR, joinpath(dir, "PureTaylor"))
        # The workspace file of the repository locates the copied packages for each other.
        cp(joinpath(dirname(PKG_DIR), "Project.toml"), joinpath(dir, "Project.toml"))
        isnothing(m) || apply_mutation(dst, m)
        logfile = joinpath(dir, "log.txt")
        julia = Base.julia_cmd()
        # The suite runs `:checks` and `:sweep` items only when asked; asking for both lets every
        # named item run, whatever its tag.
        env = (
            "PUREXC_TEST_FILES" => join(files, ","), "PUREXC_TEST_ITEMS" => join(items, '\n'),
            "PUREXC_CHECKS" => "1", "PUREXC_SWEEP" => "1",
        )
        cmds = isempty(items) ? Cmd[] : [addenv(`$julia --project=$dst -e "using Pkg; Pkg.test()"`, env...)]
        if libxc
            lenv = joinpath(dst, "test", "libxc")
            push!(cmds, `$julia --project=$lenv -e "using Pkg; Pkg.instantiate()"`)
            push!(cmds, `$julia --check-bounds=yes --project=$lenv $(joinpath(lenv, "runtests.jl"))`)
        end
        deadline = time() + (isnothing(m) ? Inf : timeout_s())
        # Every command runs, so that a mutant the main suite misses is still judged by the Libxc
        # comparison; they share one time limit.
        ok, timed_out = open(logfile, "w") do io
            all_ok = true
            for cmd in cmds
                ok_i, late = run_limited(cmd, io, deadline - time())
                late && return false, true
                all_ok &= ok_i
            end
            return all_ok, false
        end
        log = read(logfile, String)
        isempty(logdir) || write(joinpath(logdir, name * ".log"), log)
        return ok, log, timed_out
    finally
        rm(dir; recursive = true, force = true)
    end
end

# The test files of the entry `m` by the table `tests`.
function test_files(tests, m)
    haskey(tests, m["file"]) || error("mutation $(m["name"]): no row for $(m["file"]) in the table [tests]")
    return Vector{String}(tests[m["file"]])
end

# Names of the `@testset`s of the file `path`.
test_names(path) = [c.captures[1] for c in eachmatch(r"@testset \"([^\"]*)\"", read(path, String))]

# The `@testitem`s of the file `path` that the suite runs by default (not tagged `:exhaustive` or
# `:juliac`), each as its name and the names of the `@testset`s it holds: those between its own line
# and the next `@testitem`.
function test_items(path)
    src = read(path, String)
    heads = collect(eachmatch(r"^@testitem \"([^\"]*)\"([^\n]*)"m, src))
    out = Tuple{String, Vector{String}}[]
    for (i, h) in enumerate(heads)
        occursin(r":exhaustive|:juliac", h.captures[2]) && continue
        stop = i < length(heads) ? prevind(src, heads[i + 1].offset) : lastindex(src)
        sets = [String(c.captures[1]) for c in eachmatch(r"@testset \"([^\"]*)\"", SubString(src, h.offset, stop))]
        push!(out, (String(h.captures[1]), sets))
    end
    return out
end

# The names of the test items of `files` that the `expect` of `m` names (`test_items`).
function expected_items(m, files)
    r = Regex(m["expect"])
    testdir = joinpath(PKG_DIR, "test")
    return [name for f in files for (name, sets) in test_items(joinpath(testdir, f)) if occursin(r, name) || any(t -> occursin(r, t), sets)]
end

# Error unless the `expect` of `m` names a test item that its run executes, or, with `libxc`, a test
# set of the Libxc comparison.
function check_expect(m, files)
    isempty(expected_items(m, files)) || return nothing
    r = Regex(m["expect"])
    get(m, "libxc", false) && any(n -> occursin(r, n), test_names(joinpath(PKG_DIR, "test", "libxc", "runtests.jl"))) && return nothing
    return error("mutation $(m["name"]): `expect` names no item or test set that runs in $(join(files, ", "))")
end

# The entries of `selected` in the `k`-th of `n` shards, for `spec = "k/n"`; all of it for an empty
# `spec`. `seconds` maps each entry name to its measured time. In order of decreasing time (by name
# on a tie), each entry goes to the shard whose total time is smallest so far (the lowest-numbered on
# a tie), so the assignment depends only on the selection and the times; the entries of a shard keep
# their order in mutations.toml.
function shard(selected, spec, seconds)
    isempty(spec) && return selected
    m = match(r"^(\d+)/(\d+)$", spec)
    isnothing(m) && error("MUTATION_SHARD must be k/n, got \"$spec\"")
    k, n = parse.(Int, m.captures)
    1 <= k <= n || error("MUTATION_SHARD must satisfy 1 <= k <= n, got \"$spec\"")
    names = [x["name"] for x in selected]
    untimed = filter(x -> !haskey(seconds, x), names)
    isempty(untimed) || error("no time in times.toml for $(join(untimed, ", "))")
    total = zeros(n)
    owner = zeros(Int, length(names))
    for i in sortperm(names; by = x -> (-Float64(seconds[x]), x))
        j = argmin(total)
        owner[i] = j
        total[j] += seconds[names[i]]
    end
    return selected[owner .== k]
end

# The measured time in seconds of each entry (times.toml), checked to name only entries of `names`.
function entry_seconds(names)
    seconds = TOML.parsefile(joinpath(@__DIR__, "times.toml"))["seconds"]
    stale = filter(x -> x ∉ names, collect(keys(seconds)))
    isempty(stale) || error("times.toml names no entry of mutations.toml: $(join(sort!(stale), ", "))")
    return seconds
end

function main(args)
    table = TOML.parsefile(joinpath(@__DIR__, "mutations.toml"))
    muts = get(table, "mutation", Dict{String, Any}[])
    tests = get(table, "tests", Dict{String, Any}())
    names = [m["name"] for m in muts]
    allunique(names) || error("mutation names are not unique")
    filters = Regex.(args)
    selected = isempty(filters) ? muts : filter(m -> any(f -> occursin(f, m["name"]), filters), muts)
    isempty(selected) && !isempty(args) && error("no mutation matches $(args)")
    spec = get(ENV, "MUTATION_SHARD", "")
    selected = shard(selected, spec, isempty(spec) ? Dict{String, Any}() : entry_seconds(names))
    # Validate every selected `find`, test file and `expect` before starting the slow runs.
    for m in selected
        n = count(m["find"], read(source(PKG_DIR, m), String))
        n == 1 || error("mutation $(m["name"]): `find` occurs $n times in $(m["file"]), expected exactly 1")
        files = test_files(tests, m)
        for f in files
            isfile(joinpath(PKG_DIR, "test", f)) || error("mutation $(m["name"]): no test file $f")
        end
        check_expect(m, files)
    end
    control_files = sort(unique(reduce(vcat, (test_files(tests, m) for m in selected); init = String[])))
    control_items = sort(unique(reduce(vcat, (expected_items(m, test_files(tests, m)) for m in selected); init = String[])))
    logdir = get(ENV, "MUTATION_LOG_DIR", "")
    isempty(logdir) || mkpath(logdir)

    if get(ENV, "MUTATION_NO_CONTROL", "") == "1"
        println("control (unmutated): skipped")
    else
        ok, log, _ = run_suite(nothing, logdir, "control", control_files, control_items; libxc = any(m -> get(m, "libxc", false), selected))
        # The control passes only when the suite reported and passed, by the rules of `classify`.
        ok = first(classify(ok, log, "")) === :survived
        println("control (unmutated): ", ok ? "passed" : "FAILED")
        flush(stdout)
        ok || return 1
    end

    bad = String[]
    for m in selected
        files = test_files(tests, m)
        t = @elapsed ((ok, log, timed_out) = run_suite(m, logdir, m["name"], files, expected_items(m, files); libxc = get(m, "libxc", false)))
        verdict, items = timed_out ? (:killed_timeout, String[]) : classify(ok, log, m["expect"])
        println(rpad(m["name"], 34), " ", rpad(verdict, 17), " (", round(Int, t), " s)")
        if verdict in (:killed, :killed_elsewhere)
            println("    failed items: ", join(items, " | "))
        elseif verdict === :killed_timeout
            println("    no result within ", timeout_s(), " s; process tree killed")
        end
        verdict in (:invalid, :killed_timeout, :survived, :killed_elsewhere) && push!(bad, string(m["name"], " (", verdict, ")"))
        flush(stdout)
    end
    if isempty(bad)
        println("all ", length(selected), " selected mutations killed")
        return 0
    end
    println("PROBLEMS: ", join(bad, ", "))
    return 1
end

abspath(PROGRAM_FILE) == (@__FILE__) && exit(main(ARGS))
