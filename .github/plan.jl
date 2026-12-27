# Chooses the CI jobs that run, from the files changed since the last commit on which each job passed:
#
#   julia .github/plan.jl <head commit> <bases file>
#   julia .github/plan.jl --names
#
# The bases file has one line per job, `<job name><TAB><commit>`: the newest commit on main where that
# job concluded `success` (a skipped job does not count), or a PR's base commit for every job. A job
# runs when a file of its package changed since its commit, or when it depends, through any of the
# package's Project.toml files ([deps] or [sources]), on a package with a changed file. A Markdown file
# outside the package folders selects nothing: people and agents read it, no test does. Any other
# changed file outside the package folders (a root file, `.github/`, `docs/`), a job with no commit in
# the file (or a commit that is not known), or a failing `git diff` selects the job. With
# PLAN_EVENT=workflow_dispatch only the exhaustive and the nightly jobs run, all of them or those whose name contains
# PLAN_ONLY; no push or pull request selects them. With PLAN_EVENT=schedule the nightly jobs run by the same rule as a push, against
# the commit of the newest green run of each job on a night or a run started by hand: a job runs when its package or a dependency
# changed since then, and a night with nothing changed runs nothing. The jobs of `MANUAL_JOBS` run only in a run started by hand.
# `--names` prints every job name, for the workflow to look up. Writes to $GITHUB_OUTPUT (stdout when
# unset):
#   coverage              JSON array of the packages whose single coverage job runs
#   purexc_shards         JSON array of the PureXC shards that run
#   quantumengine_shards  the same for QuantumEngine
#   purexc_merge          `true` when the job that merges the PureXC coverage files runs
#   quantumengine_merge   the same for QuantumEngine
#   purexc_night          `true` when the nightly job of PureXC and PureTaylor runs (a scheduled run only)
#   small_night           `true` when the nightly job of PureMLIP and PureAtomistic runs (a scheduled run only)
#   unlisted              JSON array, a package and a shard per element, of the jobs that run the items off the per-push list of QuantumEngine
#                         (a scheduled run only)
#   purexc_base           the commit against which the PureXC coverage job is planned (empty: none known), where the job reads the files that a push changed
#   purexc_night_base     the commit of the newest green run of the PureXC night job (empty: none known), against which the night narrows its items
#   small_night_base      the same for the PureMLIP and PureAtomistic night job
#   purexc_gpu            `true` when the job of the PureXC extension runs
#   quantumengine_gpu     `true` when the job of the QuantumEngine extension runs
#   quantumengine_full    `true` when the QuantumEngine full-suite coverage job runs (a scheduled run only)
#   quantumengine_full_shards  JSON array of the shards of the QuantumEngine full-suite job that run (a scheduled run only)
#   quantumengine_scan         true when the QuantumEngine whole-package StrictMode scan job runs (a scheduled run only)
#   quantumengine_uncounted  `true` when the QuantumEngine job of the items that run without line counting runs (a scheduled run only)
#
# A merge job needs the coverage files of every shard, so it runs only when every shard runs, and when it
# is selected on its own commit every shard runs.
using TOML

const ROOT = normpath(joinpath(@__DIR__, ".."))
const PACKAGES = sort!([d for d in readdir(ROOT) if isfile(joinpath(ROOT, d, "Project.toml"))])

const PUREXC_SHARDS = 1:1
const QE_SHARDS = 1:1
const MERGES = (("PureXC", PUREXC_SHARDS), ("QuantumEngine", QE_SHARDS))

shard_job(pkg, k) = "Coverage ($pkg shard $k)"
merge_job(pkg) = "Coverage ($pkg)"
const PUREXC_GPU_JOB = "PureXC GPU kernels (CPU backend)"
const QE_GPU_JOB = "QuantumEngine GPU kernels (CPU backend)"
const QE_FULL_PICK_JOB = "QuantumEngine full-suite pick (nightly)"
const QE_FULL_SHARDS = 1:2
full_shard_job(k) = "QuantumEngine full-suite shard $k (nightly)"
const QE_FULL_JOB = "QuantumEngine full-suite coverage (nightly)"
const QE_SCAN_JOB = "QuantumEngine StrictMode scan (nightly)"
const QE_UNCOUNTED_JOB = "QuantumEngine items without line counting (nightly)"
# The job of the items that no per-push list of QuantumEngine names, `(package, shard)`: its items tagged :slow and its :gpu items, the
# other ones being in its full-suite and scan jobs.
const UNLISTED = [("QuantumEngine", 1)]
unlisted_job((pkg, k)) = "$pkg items off the per-push list, shard $k (nightly)"
const PUREXC_NIGHT_JOB = "PureXC and PureTaylor (nightly)"
const SMALL_NIGHT_JOB = "PureMLIP and PureAtomistic (nightly)"

# Every job of CI.yml that the plan selects: its name as GitHub reports it, and what selects it: a
# package, or `:nightly` (only the nightly run).
function job_table()
    t = Pair{String, Union{String, Symbol}}[]
    for p in PACKAGES
        p in ("PureXC", "QuantumEngine") || push!(t, merge_job(p) => p)
    end
    push!(t, PUREXC_NIGHT_JOB => :nightly)
    push!(t, SMALL_NIGHT_JOB => :nightly)
    append!(t, [unlisted_job(j) => :nightly for j in UNLISTED])
    push!(t, QE_FULL_PICK_JOB => :nightly)
    append!(t, [full_shard_job(k) => :nightly for k in QE_FULL_SHARDS])
    push!(t, QE_FULL_JOB => :nightly)
    push!(t, QE_SCAN_JOB => :nightly)
    push!(t, QE_UNCOUNTED_JOB => :nightly)
    for (pkg, shards) in MERGES
        for k in shards
            push!(t, shard_job(pkg, k) => pkg)
        end
        push!(t, merge_job(pkg) => pkg)
    end
    push!(t, PUREXC_GPU_JOB => "PureXC")
    push!(t, QE_GPU_JOB => "QuantumEngine")
    return t
end

# The packages of this repository that any Project.toml inside `pkg`'s folder names.
function dependencies(pkg)
    names = Set{String}()
    for (dir, _, files) in walkdir(joinpath(ROOT, pkg)), f in files
        f == "Project.toml" || continue
        t = TOML.parsefile(joinpath(dir, f))
        union!(names, keys(get(t, "deps", Dict{String, Any}())), keys(get(t, "sources", Dict{String, Any}())))
    end
    return intersect(names, setdiff(PACKAGES, [pkg]))
end

function changed_files(base, head)
    (isempty(base) || all(==('0'), base)) && return nothing
    try
        return split(readchomp(setenv(`git diff --name-only $base $head`; dir = ROOT)), '\n'; keepempty = false)
    catch
        return nothing
    end
end

outside(f) = !occursin('/', f) || first(split(f, '/')) ∉ PACKAGES

# The packages that run for the changed `files` (`nothing`: not known); `deps` maps each package to
# the packages it depends on.
function plan(files, deps)
    isnothing(files) && return PACKAGES
    files = filter(f -> !(outside(f) && endswith(f, ".md")), files)
    any(outside, files) && return PACKAGES
    run = Set(first(split(f, '/')) for f in files)
    while true
        n = length(run)
        for p in PACKAGES
            isdisjoint(deps[p], run) || push!(run, p)
        end
        length(run) == n && break
    end
    return sort!(collect(run))
end

# The jobs that run: `bases` maps a job name to its commit, `files_of(base)` gives the files changed
# from `base` to the head (`nothing`: not known).
function select_jobs(bases, files_of, deps)
    cache = Dict{String, Any}()
    selected(base) = get!(() -> plan(isempty(base) ? nothing : files_of(base), deps), cache, base)
    run = Set{String}()
    for (name, trigger) in job_table()
        trigger isa String && trigger in selected(get(bases, name, "")) && push!(run, name)
    end
    for (pkg, shards) in MERGES
        merge_job(pkg) in run && union!(run, (shard_job(pkg, k) for k in shards))
        all(k -> shard_job(pkg, k) in run, shards) || delete!(run, merge_job(pkg))
    end
    return run
end

# The plan of a scheduled run: the exhaustive and the nightly jobs whose name contains `only`.
function select_scheduled(only = "")
    run = Set(name for (name, _) in job_table() if occursin(r"exhaustive|nightly", name) && occursin(only, name))
    isempty(run) && error("no nightly job has a name with \"$only\"")
    return run
end

# The jobs of a night that run together, and the package whose change (or whose dependency's) selects them.
const NIGHTLY_JOBS = [
    ([PUREXC_NIGHT_JOB], "PureXC"),
    ([SMALL_NIGHT_JOB], "PureAtomistic"),
    ([unlisted_job(("QuantumEngine", 1))], "QuantumEngine"),
    # The coverage job merges the files of both shards of the same night.
    ([QE_FULL_PICK_JOB, full_shard_job.(QE_FULL_SHARDS)..., QE_FULL_JOB], "QuantumEngine"),
]
# The nightly jobs that no scheduled night selects: a run started by hand takes them, alone with `only`, or with every other nightly job.
const MANUAL_JOBS = [QE_SCAN_JOB, QE_UNCOUNTED_JOB]

# The jobs of a scheduled run: the jobs of an entry of `NIGHTLY_JOBS` run together when one of them has no green run on record or its
# package changed since the newest green run of one of them (`bases`: job => commit; `files_of(base)` gives the files changed from
# `base` to the head, `nothing` when not known).
function select_nightly(bases, files_of, deps)
    cache = Dict{String, Any}()
    selected(base) = get!(() -> plan(isempty(base) ? nothing : files_of(base), deps), cache, base)
    run = Set{String}()
    for (jobs, package) in NIGHTLY_JOBS
        any(j -> package in selected(get(bases, j, "")), jobs) && union!(run, jobs)
    end
    return run
end

json(v) = "[" * join(("\"$x\"" for x in v), ",") * "]"

function outputs(run, bases = Dict{String, String}())
    shards(pkg, ks) = [k for k in ks if shard_job(pkg, k) in run]
    return [
        "coverage=" * json([p for p in PACKAGES if merge_job(p) in run && p ∉ ("PureXC", "QuantumEngine")]),
        "purexc_shards=" * json(shards("PureXC", PUREXC_SHARDS)),
        "quantumengine_shards=" * json(shards("QuantumEngine", QE_SHARDS)),
        "purexc_merge=" * string(merge_job("PureXC") in run),
        "quantumengine_merge=" * string(merge_job("QuantumEngine") in run),
        "purexc_night=" * string(PUREXC_NIGHT_JOB in run),
        "small_night=" * string(SMALL_NIGHT_JOB in run),
        "unlisted=[" * join(("{\"package\":\"$p\",\"shard\":\"$k\"}" for (p, k) in UNLISTED if unlisted_job((p, k)) in run), ",") * "]",
        "purexc_base=" * get(bases, shard_job("PureXC", 1), ""),
        "purexc_night_base=" * get(bases, PUREXC_NIGHT_JOB, ""),
        "small_night_base=" * get(bases, SMALL_NIGHT_JOB, ""),
        "purexc_gpu=" * string(PUREXC_GPU_JOB in run),
        "quantumengine_gpu=" * string(QE_GPU_JOB in run),
        "quantumengine_full=" * string(QE_FULL_JOB in run),
        "quantumengine_full_shards=" * json([k for k in QE_FULL_SHARDS if full_shard_job(k) in run]),
        "quantumengine_scan=" * string(QE_SCAN_JOB in run),
        "quantumengine_uncounted=" * string(QE_UNCOUNTED_JOB in run),
    ]
end

function read_bases(path)
    bases = Dict{String, String}()
    for line in eachline(path)
        isempty(line) && continue
        f = split(line, '\t')
        isempty(f[2]) || (bases[f[1]] = f[2])
    end
    return bases
end

if abspath(PROGRAM_FILE) == @__FILE__
    if ARGS == ["--names"]
        foreach(println, first.(job_table()))
        exit()
    end
    length(ARGS) == 2 || error("usage: plan.jl <head commit> <bases file> | plan.jl --names")
    head, path = ARGS
    deps = Dict(p => dependencies(p) for p in PACKAGES)
    bases = isfile(path) ? read_bases(path) : Dict{String, String}()
    run = if get(ENV, "PLAN_EVENT", "") == "schedule"
        select_nightly(bases, base -> changed_files(base, head), deps)
    elseif get(ENV, "PLAN_EVENT", "") == "workflow_dispatch"
        select_scheduled(get(ENV, "PLAN_ONLY", ""))
    else
        select_jobs(bases, base -> changed_files(base, head), deps)
    end
    out = outputs(run, bases)
    println.(out)
    gh = get(ENV, "GITHUB_OUTPUT", "")
    isempty(gh) || open(io -> foreach(l -> println(io, l), out), gh, "a")
end
