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
# PLAN_EVENT=schedule or workflow_dispatch only the exhaustive and the nightly jobs run, all of them or those whose name contains
# PLAN_ONLY; no push or pull request selects them.
# `--names` prints every job name, for the workflow to look up. Writes to $GITHUB_OUTPUT (stdout when
# unset):
#   coverage              JSON array of the packages whose single coverage job runs
#   purexc_shards         JSON array of the PureXC shards that run
#   quantumengine_shards  the same for QuantumEngine
#   purexc_merge          `true` when the job that merges the PureXC coverage files runs
#   quantumengine_merge   the same for QuantumEngine
#   purexc_exhaustive     `true` when the PureXC exhaustive job runs
#   purexc_generated      `true` when the jobs of the generated PureXC functionals run (a scheduled run only)
#   unlisted              JSON array, a package and a shard per element, of the jobs that run the items off the per-push lists of PureMLIP,
#                         PureAtomistic and PureXC (a scheduled run only)
#   taylor_exhaustive     `true` when the PureTaylor exhaustive job runs
#   purexc_gpu            `true` when the job of the PureXC extension runs
#   quantumengine_gpu     `true` when the job of the QuantumEngine extension runs
#   quantumengine_full    `true` when the QuantumEngine full-suite coverage job runs (a scheduled run only)
#   quantumengine_full_shards  JSON array of the shards of the QuantumEngine full-suite job that run (a scheduled run only)
#   quantumengine_scan_shards  JSON array of the shards of the QuantumEngine whole-package StrictMode scan job that run (a scheduled run only)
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
const QE_SCAN_SHARDS = 1:2
full_shard_job(k) = "QuantumEngine full-suite shard $k (nightly)"
const QE_FULL_JOB = "QuantumEngine full-suite coverage (nightly)"
scan_shard_job(k) = "QuantumEngine StrictMode scan shard $k (nightly)"
const QE_UNCOUNTED_JOB = "QuantumEngine items without line counting (nightly)"
# The parts of the check of the generated functionals, and the test items tagged :generated.
const PUREXC_GENERATED_JOBS = ["PureXC generated functionals $k (nightly)" for k in ("1/4", "2/4", "3/4", "4/4", "items")]
const TAYLOR_JOB = "PureTaylor exhaustive items (Julia 1.13)"
# The jobs of the items that no per-push list names, `(package, shard)`; the shards of PureXC are those of PureXC/test/shards.jl, and the
# job of QuantumEngine runs its items tagged :slow and its :gpu items, the other ones being in its full-suite and scan jobs.
const UNLISTED = [("PureMLIP", 1), ("PureAtomistic", 1), ("QuantumEngine", 1), (("PureXC", k) for k in 1:5)...]
unlisted_job((pkg, k)) = "$pkg items off the per-push list, shard $k (nightly)"

# Every job of CI.yml that the plan selects: its name as GitHub reports it, and what selects it: a
# package, or `:nightly` (only the nightly run).
function job_table()
    t = Pair{String, Union{String, Symbol}}[]
    for p in PACKAGES
        p in ("PureXC", "QuantumEngine") || push!(t, merge_job(p) => p)
    end
    push!(t, "PureXC exhaustive items (Julia 1.13)" => :nightly)
    append!(t, [job => :nightly for job in PUREXC_GENERATED_JOBS])
    append!(t, [unlisted_job(j) => :nightly for j in UNLISTED])
    push!(t, QE_FULL_PICK_JOB => :nightly)
    append!(t, [full_shard_job(k) => :nightly for k in QE_FULL_SHARDS])
    push!(t, QE_FULL_JOB => :nightly)
    append!(t, [scan_shard_job(k) => :nightly for k in QE_SCAN_SHARDS])
    push!(t, QE_UNCOUNTED_JOB => :nightly)
    for (pkg, shards) in MERGES
        for k in shards
            push!(t, shard_job(pkg, k) => pkg)
        end
        push!(t, merge_job(pkg) => pkg)
    end
    push!(t, PUREXC_GPU_JOB => "PureXC")
    push!(t, QE_GPU_JOB => "QuantumEngine")
    push!(t, TAYLOR_JOB => :nightly)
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

json(v) = "[" * join(("\"$x\"" for x in v), ",") * "]"

function outputs(run)
    shards(pkg, ks) = [k for k in ks if shard_job(pkg, k) in run]
    return [
        "coverage=" * json([p for p in PACKAGES if merge_job(p) in run && p ∉ ("PureXC", "QuantumEngine")]),
        "purexc_shards=" * json(shards("PureXC", PUREXC_SHARDS)),
        "quantumengine_shards=" * json(shards("QuantumEngine", QE_SHARDS)),
        "purexc_merge=" * string(merge_job("PureXC") in run),
        "quantumengine_merge=" * string(merge_job("QuantumEngine") in run),
        "purexc_exhaustive=" * string("PureXC exhaustive items (Julia 1.13)" in run),
        "purexc_generated=" * string(PUREXC_GENERATED_JOBS ⊆ run),
        "unlisted=[" * join(("{\"package\":\"$p\",\"shard\":\"$k\"}" for (p, k) in UNLISTED if unlisted_job((p, k)) in run), ",") * "]",
        "taylor_exhaustive=" * string(TAYLOR_JOB in run),
        "purexc_gpu=" * string(PUREXC_GPU_JOB in run),
        "quantumengine_gpu=" * string(QE_GPU_JOB in run),
        "quantumengine_full=" * string(QE_FULL_JOB in run),
        "quantumengine_full_shards=" * json([k for k in QE_FULL_SHARDS if full_shard_job(k) in run]),
        "quantumengine_scan_shards=" * json([k for k in QE_SCAN_SHARDS if scan_shard_job(k) in run]),
        "quantumengine_uncounted=" * string(QE_UNCOUNTED_JOB in run),
    ]
end

function read_bases(path)
    bases = Dict{String, String}()
    for line in eachline(path)
        isempty(line) && continue
        name, sha = split(line, '\t')
        bases[name] = sha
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
    run = if get(ENV, "PLAN_EVENT", "") in ("schedule", "workflow_dispatch")
        select_scheduled(get(ENV, "PLAN_ONLY", ""))
    else
        select_jobs(read_bases(path), base -> changed_files(base, head), deps)
    end
    out = outputs(run)
    println.(out)
    gh = get(ENV, "GITHUB_OUTPUT", "")
    isempty(gh) || open(io -> foreach(l -> println(io, l), out), gh, "a")
end
