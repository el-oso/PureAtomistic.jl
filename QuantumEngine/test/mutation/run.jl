# Mutation smoke check. Each entry of mutations.toml names a source file (relative to
# QuantumEngine/), an exact substring (`find`, which must occur exactly once), a deliberate bug
# (`replace`) and a regex (`expect`) matched against the names of the test items and test sets
# expected to fail. The script first runs the unmutated package as a control and stops if the suite
# fails or never reports. For each selected entry it then copies QuantumEngine to a temporary
# directory, applies the one edit, runs the test items expected to kill it (below) in a fresh Julia
# process and classifies the run:
#
#   invalid           the package did not precompile or load, or the suite never reported
#   killed            a test item failed, and a failing item matches `expect`
#   killed_timeout    the run exceeded the time limit and was killed with its whole process
#                     tree: the mutant makes the code loop (or run) without end, which a test
#                     suite detects by never finishing; it counts as killed
#   killed_elsewhere  test items failed, but none matches `expect`
#   survived          the suite passed
#
# The exit status is nonzero when the control fails or any mutation is invalid, survives or is
# killed elsewhere: `expect` names the item that must catch the bug, so a different item failing
# means the intended test no longer does its job.
#
# The table `[tests]` of mutations.toml maps each mutated source file to the test files (names in
# QuantumEngine/test/) that cover it. An entry runs only the items of those files that `expect`
# names: each `@testitem` whose name matches it or that holds a `@testset` whose name matches it,
# leaving out the items that the suite runs only on request (tagged `:juliac`, `:oracle`,
# `:oracle_src`, `:slow`, `:blocked_on_purexc` or `:gpu`); `:checks` items count, and every run sets
# `QUANTUMENGINE_CHECKS=1` so that they run. The names reach
# test/runtests.jl as `QUANTUMENGINE_TEST_FILES` and `QUANTUMENGINE_TEST_ITEMS`; the control runs
# the union of the items of the selected entries. Before any run, each selected entry's source file
# must have a row, and its `expect` must name such an item, so that an entry whose expected item
# would not run fails at once.
#
# MUTATION_SUITE=gpu judges the extension files instead: the entries come from mutations_gpu.toml, only
# items tagged `:gpu` count, and each run executes test/gpu/runtests.jl on the KernelAbstractions CPU
# backend, in the environment test/gpu/cpu.
#
# Usage: julia run.jl [filter ...]
# A filter is a regular expression matched against mutation names; with none, all run.
# Set MUTATION_LOG_DIR to keep each run's log as <name>.log. Set MUTATION_TIMEOUT_S to the time
# limit in seconds for one mutated run (default 1800); the unmutated control has no limit.
# Set MUTATION_NO_CONTROL=1 to skip the control run when running the entries in several batches
# after one passing control. Set MUTATION_SHARD=k/n to run only the k-th of n contiguous slices of
# the selected entries (each shard runs its own control).

using TOML

const PKG_DIR = dirname(dirname(@__DIR__))
const DEFAULT_TIMEOUT_S = 1800.0
const GPU_SUITE = get(ENV, "MUTATION_SUITE", "") == "gpu"
# hwloc's Darwin component is skipped on macOS; see the KernelAbstractions rule in AGENTS.md.
GPU_SUITE && Sys.isapple() && get!(ENV, "HWLOC_COMPONENTS", "-darwin")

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

# Names of the test items that reported a failure or an error in `log`.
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

# Copy the repository's workspace file and every member of the workspace that the package at `pkg`
# depends on, directly or through another member, next to the copy in `dir`, so that the copy
# resolves as the original does.
function copy_workspace_dependencies(dir, pkg = PKG_DIR)
    root = dirname(PKG_DIR)
    workspace = joinpath(root, "Project.toml")
    cp(workspace, joinpath(dir, "Project.toml"); force = true)
    deps = keys(TOML.parsefile(joinpath(pkg, "Project.toml"))["deps"])
    for name in TOML.parsefile(workspace)["workspace"]["projects"]
        (name in deps && !isdir(joinpath(dir, name))) || continue
        copy_package(joinpath(root, name), joinpath(dir, name))
        copy_workspace_dependencies(dir, joinpath(root, name))
    end
    return nothing
end

# The test files of the entry `m` by the table `tests`.
function test_files(tests, m)
    haskey(tests, m["file"]) || error("mutation $(m["name"]): no row for $(m["file"]) in the table [tests]")
    return Vector{String}(tests[m["file"]])
end

# The `@testitem`s of the file `path` that a mutation run can select (not tagged `:juliac`,
# `:oracle`, `:oracle_src`, `:slow`, `:blocked_on_purexc`; tagged `:gpu` exactly when `gpu` is set), each as its name and
# the names of the `@testset`s it holds: those between its own line and the next `@testitem`.
function test_items(path; gpu = GPU_SUITE)
    src = read(path, String)
    heads = collect(eachmatch(r"^@testitem \"([^\"]*)\"([^\n]*)"m, src))
    out = Tuple{String, Vector{String}}[]
    for (i, h) in enumerate(heads)
        occursin(r":(juliac|oracle|oracle_src|slow|blocked_on_purexc)\b", h.captures[2]) && continue
        occursin(r":gpu\b", h.captures[2]) == gpu || continue
        stop = i < length(heads) ? prevind(src, heads[i + 1].offset) : lastindex(src)
        sets = [String(c.captures[1]) for c in eachmatch(r"@testset \"([^\"]*)\"", SubString(src, h.offset, stop))]
        push!(out, (String(h.captures[1]), sets))
    end
    return out
end

# The names of the test items of `files` that the `expect` of `m` names (`test_items`).
function expected_items(m, files; gpu = GPU_SUITE)
    r = Regex(m["expect"])
    testdir = joinpath(PKG_DIR, "test")
    return [name for f in files for (name, sets) in test_items(joinpath(testdir, f); gpu) if occursin(r, name) || any(t -> occursin(r, t), sets)]
end

# Run the test items `items` of the test files `files` on a copy of QuantumEngine, after applying `m`
# when it is given.
function run_suite(m, logdir, name, files, items)
    dir = mktempdir()
    try
        dst = joinpath(dir, "QuantumEngine")
        copy_package(PKG_DIR, dst)
        copy_workspace_dependencies(dir)
        isnothing(m) || apply_mutation(dst, m)
        logfile = joinpath(dir, "log.txt")
        env = (
            "QUANTUMENGINE_TEST_FILES" => join(files, ","), "QUANTUMENGINE_TEST_ITEMS" => join(items, '\n'),
            "QUANTUMENGINE_CHECKS" => "1",
        )
        cmd = if GPU_SUITE
            project = joinpath(dst, "test", "gpu", "cpu")
            suite = joinpath(dst, "test", "gpu", "runtests.jl")
            addenv(
                `$(Base.julia_cmd()) --project=$project -e "using Pkg; Pkg.instantiate(); include(ARGS[1])" $suite`,
                env..., "QUANTUMENGINE_GPU_BACKEND" => "CPU",
            )
        else
            addenv(`$(Base.julia_cmd()) --project=$dst -e "using Pkg; Pkg.test()"`, env...)
        end
        limit = isnothing(m) ? Inf : timeout_s()
        ok, timed_out = open(io -> run_limited(cmd, io, limit), logfile, "w")
        log = read(logfile, String)
        isempty(logdir) || write(joinpath(logdir, name * ".log"), log)
        return ok, log, timed_out
    finally
        rm(dir; recursive = true, force = true)
    end
end

# The `k`-th of `n` contiguous slices of `selected`, for `spec = "k/n"`; all of it for an empty `spec`.
function shard(selected, spec)
    isempty(spec) && return selected
    m = match(r"^(\d+)/(\d+)$", spec)
    isnothing(m) && error("MUTATION_SHARD must be k/n, got \"$spec\"")
    k, n = parse.(Int, m.captures)
    1 <= k <= n || error("MUTATION_SHARD must satisfy 1 <= k <= n, got \"$spec\"")
    chunk = cld(length(selected), n)
    return selected[((k - 1) * chunk + 1):min(k * chunk, length(selected))]
end

function main(args)
    table = TOML.parsefile(joinpath(@__DIR__, GPU_SUITE ? "mutations_gpu.toml" : "mutations.toml"))
    muts = get(table, "mutation", Dict{String, Any}[])
    tests = get(table, "tests", Dict{String, Any}())
    names = [m["name"] for m in muts]
    allunique(names) || error("mutation names are not unique")
    filters = Regex.(args)
    selected = isempty(filters) ? muts : filter(m -> any(f -> occursin(f, m["name"]), filters), muts)
    isempty(selected) && !isempty(args) && error("no mutation matches $(args)")
    selected = shard(selected, get(ENV, "MUTATION_SHARD", ""))
    # Validate every selected `find`, test file and `expect` before starting the slow runs.
    for m in selected
        n = count(m["find"], read(source(PKG_DIR, m), String))
        n == 1 || error("mutation $(m["name"]): `find` occurs $n times in $(m["file"]), expected exactly 1")
        files = test_files(tests, m)
        for f in files
            isfile(joinpath(PKG_DIR, "test", f)) || error("mutation $(m["name"]): no test file $f")
        end
        isempty(expected_items(m, files)) && error("mutation $(m["name"]): `expect` names no item that runs in $(join(files, ", "))")
    end
    control_files = sort(unique(reduce(vcat, (test_files(tests, m) for m in selected); init = String[])))
    control_items = sort(unique(reduce(vcat, (expected_items(m, test_files(tests, m)) for m in selected); init = String[])))
    logdir = get(ENV, "MUTATION_LOG_DIR", "")
    isempty(logdir) || mkpath(logdir)

    if get(ENV, "MUTATION_NO_CONTROL", "") == "1"
        println("control (unmutated): skipped")
    else
        t = @elapsed ((ok, log, _) = run_suite(nothing, logdir, "control", control_files, control_items))
        # The control passes only when the suite reported and passed, by the rules of `classify`.
        ok = first(classify(ok, log, "")) === :survived
        println("control (unmutated): ", ok ? "passed" : "FAILED", " (", round(Int, t), " s)")
        flush(stdout)
        ok || return 1
    end

    bad = String[]
    for m in selected
        files = test_files(tests, m)
        t = @elapsed ((ok, log, timed_out) = run_suite(m, logdir, m["name"], files, expected_items(m, files)))
        verdict, items = timed_out ? (:killed_timeout, String[]) : classify(ok, log, m["expect"])
        println(rpad(m["name"], 34), " ", rpad(verdict, 17), " (", round(Int, t), " s)")
        if verdict in (:killed, :killed_elsewhere)
            println("    failed items: ", join(items, " | "))
        elseif verdict === :killed_timeout
            println("    no result within ", timeout_s(), " s; process tree killed")
        end
        verdict in (:invalid, :survived, :killed_elsewhere) && push!(bad, string(m["name"], " (", verdict, ")"))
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
