# Chooses the CI jobs that run, from the files changed since the last commit on which each job passed:
#
#   julia --project=.github .github/plan.jl <head commit> <bases file>
#   julia --project=.github .github/plan.jl --names
#
# The bases file has one line per job, `<job name><TAB><commit>`: the newest commit on main where that
# job concluded `success` (a skipped job does not count), or a PR's base commit for every job. A job
# runs when a file of its package changed since its commit, or when it depends, through any of the
# package's Project.toml files ([deps] or [sources]), on a package with a changed file. A Markdown file
# outside the package folders selects nothing: people and agents read it, no test does. Any other
# changed file outside the package folders (a root file, `.github/`, `docs/`), a job with no commit in
# the file (or a commit that is not known), or a failing `git diff` selects the job. The exhaustive
# PureTaylor job runs when a file of `TAYLOR_KERNEL_FILES` changed, or when the changed files are not
# known: its code lives only there. With PLAN_EVENT=schedule or workflow_dispatch only the exhaustive
# jobs and the nightly jobs run, all of them; no push or pull request selects a nightly job. The nightly
# jobs are the QuantumEngine nightly items and the QuantumEngine coverage shards and their merge: per
# push, QuantumEngine runs in one job without coverage.
# `--names` prints every job name, for the workflow to look up. Writes to $GITHUB_OUTPUT (stdout when
# unset):
#   coverage              JSON array of the packages whose single coverage job runs
#   purexc_shards         JSON array of the PureXC shards that run
#   quantumengine_shards  the same for QuantumEngine (a scheduled or hand-started run only)
#   purexc_merge          `true` when the job that merges the PureXC coverage files runs
#   quantumengine_merge   the same for QuantumEngine
#   quantumengine         `true` when the QuantumEngine job without coverage runs
#   pureblas              `true` when the PureBLAS job runs
#   purexc_exhaustive     `true` when the PureXC exhaustive job runs
#   taylor_exhaustive     `true` when the PureTaylor exhaustive job runs
#   quantumengine_nightly `true` when the QuantumEngine nightly job runs (a scheduled run only)
#
# A merge job needs the coverage files of every shard, so it runs only when every shard runs, and when it
# is selected on its own commit every shard runs.
#
# Run it with `--project=.github`, the environment of StrictMode, whose policy the module holds.
module Plan
    using StrictMode: @strict_policy

    const ROOT = normpath(joinpath(@__DIR__, ".."))
    # The package folders: the folders of the root with a Project.toml, `.github` (the environment of this
    # script) aside.
    const PACKAGES = sort!([d for d in readdir(ROOT) if !startswith(d, ".") && isfile(joinpath(ROOT, d, "Project.toml"))])

    const PUREXC_SHARDS = 1:8
    const QE_SHARDS = 1:3
    const MERGES = (("PureXC", PUREXC_SHARDS), ("QuantumEngine", QE_SHARDS))

    # The names are concatenated rather than interpolated: interpolation of a `String` and an `Int` boxes.
    shard_job(pkg::String, k::Int) = "Coverage (" * pkg * " shard " * string(k) * ")"
    merge_job(pkg::String) = "Coverage (" * pkg * ")"
    const QE_NIGHTLY_JOB = "QuantumEngine nightly items (Julia 1.13)"
    const QE_JOB = "QuantumEngine tests (Julia 1.13)"
    const TAYLOR_JOB = "PureTaylor exhaustive Float32 accuracy (Julia 1.13)"
    # The files the exhaustive Float32 items depend on: the kernels, `_fma` (in loops.jl) and the items.
    const TAYLOR_KERNEL_FILES = ("PureTaylor/src/fast.jl", "PureTaylor/src/loops.jl", "PureTaylor/test/fast_tests.jl")

    # Every job of CI.yml that the plan selects: its name as GitHub reports it, and what selects it: a
    # package (its name as a `Symbol`), `:exhaustive` (a file of `TAYLOR_KERNEL_FILES`), or `:nightly`
    # (only the nightly or a hand-started run).
    function job_table()
        t = Pair{String, Symbol}[]
        for p in PACKAGES
            p in ("PureXC", "QuantumEngine") || push!(t, merge_job(p) => Symbol(p))
        end
        push!(t, "PureBLAS active (Julia 1.13)" => :PureMLIP)
        push!(t, "PureXC exhaustive items (Julia 1.13)" => :PureXC)
        push!(t, QE_NIGHTLY_JOB => :nightly)
        push!(t, QE_JOB => :QuantumEngine)
        for (pkg, shards) in MERGES
            trigger = pkg == "QuantumEngine" ? :nightly : Symbol(pkg)
            for k in shards
                push!(t, shard_job(pkg, k) => trigger)
            end
            push!(t, merge_job(pkg) => trigger)
        end
        push!(t, TAYLOR_JOB => :exhaustive)
        return t
    end

    # The Project.toml files under `dir`, at any depth, appended to `out`.
    function project_files!(out::Vector{String}, dir::String)
        for name in readdir(dir)
            path = joinpath(dir, name)
            if isdir(path)
                project_files!(out, path)
            elseif name == "Project.toml"
                push!(out, path)
            end
        end
        return out
    end

    # The keys of the [deps] and [sources] tables of the Project.toml at `file`, added to `out`. It reads
    # the layout Pkg writes (`[deps]`, `[sources]` or `[sources.Name]` headers, one `Name = ...` per
    # line) rather than parsing TOML: Base's TOML parser boxes, which the module's policy forbids.
    # plan_test.jl checks the result against TOML on every Project.toml of the repository.
    function table_keys!(out::Set{String}, file::String)
        table = ""
        for line in eachline(file)
            s = strip(line)
            (isempty(s) || startswith(s, '#')) && continue
            if startswith(s, '[')
                table = String(strip(s, ['[', ']']))
                startswith(table, "sources.") && push!(out, String(chopprefix(table, "sources.")))
            elseif table in ("deps", "sources") && occursin('=', s)
                push!(out, String(strip(first(split(s, '=')))))
            end
        end
        return out
    end

    # The packages of this repository that any Project.toml inside `pkg`'s folder names.
    function dependencies(pkg::String)
        names = Set{String}()
        for file in project_files!(String[], joinpath(ROOT, pkg))
            table_keys!(names, file)
        end
        return intersect(names, setdiff(PACKAGES, [pkg]))
    end

    outside(f::AbstractString) = !occursin('/', f) || first(split(f, '/')) ∉ PACKAGES

    # The packages that run for the changed `files` (`nothing`: not known) and whether the PureTaylor
    # exhaustive job runs; `deps` maps each package to the packages it depends on.
    plan(::Nothing, deps::Dict{String, Set{String}}) = (copy(PACKAGES), true)
    function plan(files::Vector{String}, deps::Dict{String, Set{String}})
        files = filter(f -> !(outside(f) && endswith(f, ".md")), files)
        exhaustive = any(in(TAYLOR_KERNEL_FILES), files)
        any(outside, files) && return copy(PACKAGES), exhaustive
        run = Set{String}(String(first(split(f, '/'))) for f in files)
        while true
            n = length(run)
            for p in PACKAGES
                isdisjoint(deps[p], run) || push!(run, p)
            end
            length(run) == n && break
        end
        return sort!(collect(run)), exhaustive
    end

    # The jobs that run: `bases` maps a job name to its commit, `changes` a commit to the files changed
    # from it to the head; a commit missing from `changes` has files that are not known.
    function select_jobs(bases::Dict{String, String}, changes::Dict{String, Vector{String}}, deps::Dict{String, Set{String}})
        cache = Dict{String, Tuple{Vector{String}, Bool}}()
        run = Set{String}()
        for (name, trigger) in job_table()
            base = get(bases, name, "")
            packages, exhaustive = get!(cache, base) do
                plan(isempty(base) ? nothing : get(changes, base, nothing), deps)
            end
            (trigger === :exhaustive ? exhaustive : trigger === :nightly ? false : String(trigger) in packages) && push!(run, name)
        end
        for (pkg, shards) in MERGES
            merge_job(pkg) in run && union!(run, (shard_job(pkg, k) for k in shards))
            all(k -> shard_job(pkg, k) in run, shards) || delete!(run, merge_job(pkg))
        end
        return run
    end

    # The plan of a scheduled or hand-started run: the exhaustive and the nightly jobs.
    function select_scheduled()
        run = Set{String}()
        for (name, trigger) in job_table()
            (trigger === :nightly || occursin(r"exhaustive|nightly", name)) && push!(run, name)
        end
        return run
    end

    function json(v::Vector{String})
        io = IOBuffer()
        write(io, '[')
        for i in eachindex(v)
            i == firstindex(v) || write(io, ',')
            write(io, '"')
            write(io, v[i])
            write(io, '"')
        end
        write(io, ']')
        return String(take!(io))
    end
    json(v::Vector{Int}) = json(map(string, v))

    function outputs(run::Set{String})
        shards(pkg, ks) = [k for k in ks if shard_job(pkg, k) in run]
        return [
            "coverage=" * json([p for p in PACKAGES if merge_job(p) in run && p ∉ ("PureXC", "QuantumEngine")]),
            "purexc_shards=" * json(shards("PureXC", PUREXC_SHARDS)),
            "quantumengine_shards=" * json(shards("QuantumEngine", QE_SHARDS)),
            "purexc_merge=" * string(merge_job("PureXC") in run),
            "quantumengine_merge=" * string(merge_job("QuantumEngine") in run),
            "pureblas=" * string("PureBLAS active (Julia 1.13)" in run),
            "purexc_exhaustive=" * string("PureXC exhaustive items (Julia 1.13)" in run),
            "taylor_exhaustive=" * string(TAYLOR_JOB in run),
            "quantumengine_nightly=" * string(QE_NIGHTLY_JOB in run),
            "quantumengine=" * string(QE_JOB in run),
        ]
    end

    function read_bases(path::String)
        bases = Dict{String, String}()
        for line in eachline(path)
            isempty(line) && continue
            name, sha = split(line, '\t')
            bases[String(name)] = String(sha)
        end
        return bases
    end

    @strict_policy (:typestable, :noboxing)
end

# The script: no functions of its own, only git, the module's functions and the output.
if abspath(PROGRAM_FILE) == @__FILE__
    if ARGS == ["--names"]
        foreach(println, first.(Plan.job_table()))
    else
        length(ARGS) == 2 || error("usage: plan.jl <head commit> <bases file> | plan.jl --names")
        head, path = ARGS
        run = if get(ENV, "PLAN_EVENT", "") in ("schedule", "workflow_dispatch")
            Plan.select_scheduled()
        else
            bases = Plan.read_bases(path)
            # The files changed from each base to the head; a base whose diff fails is left out (not known).
            changes = Dict{String, Vector{String}}()
            for base in unique(values(bases))
                (isempty(base) || all(==('0'), base)) && continue
                try
                    changes[base] = String.(split(readchomp(setenv(`git diff --name-only $base $head`; dir = Plan.ROOT)), '\n'; keepempty = false))
                catch
                end
            end
            Plan.select_jobs(bases, changes, Dict(p => Plan.dependencies(p) for p in Plan.PACKAGES))
        end
        out = Plan.outputs(run)
        foreach(println, out)
        gh = get(ENV, "GITHUB_OUTPUT", "")
        if !isempty(gh)
            io = open(gh, "a")
            for l in out
                println(io, l)
            end
            close(io)
        end
    end
end
