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
# PLAN_ONLY; no push or pull request selects them. With PLAN_EVENT=schedule the nightly jobs are chosen by `select_nightly`:
# a job is due when its package or a dependency changed since its last green run (the commit in the bases file) or when its last
# run was red; of the due jobs of PureXC at most one item shard and about 40 minutes of the other parts run, red parts first, then
# the oldest green run first; a group with nothing due runs its part with the oldest green run when that run is 7 days old. A
# line of the bases file may have a third field `1`: the newest run of that job in which it ran was not green (the commit may be
# empty: no green run known).
# `--names` prints every job name, for the workflow to look up. Writes to $GITHUB_OUTPUT (stdout when
# unset):
#   coverage              JSON array of the packages whose single coverage job runs
#   purexc_shards         JSON array of the PureXC shards that run
#   quantumengine_shards  the same for QuantumEngine
#   purexc_merge          `true` when the job that merges the PureXC coverage files runs
#   quantumengine_merge   the same for QuantumEngine
#   purexc_exhaustive     `true` when the PureXC exhaustive job runs
#   purexc_generated      `true` when a job of the generated PureXC functionals runs (a scheduled run only)
#   purexc_generated_parts  JSON array of the parts of the check of the generated functionals that run (`1/4` ... `items`)
#   unlisted              JSON array, a package and a shard per element, of the jobs that run the items off the per-push lists of PureMLIP,
#                         PureAtomistic and PureXC (a scheduled run only)
#   taylor_exhaustive     `true` when the PureTaylor exhaustive job runs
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
# The parts of the check of the generated functionals, and the test items tagged :generated.
const GENERATED_PARTS = ["1/4", "2/4", "3/4", "4/4", "items"]
const PUREXC_GENERATED_JOBS = ["PureXC generated functionals $k (nightly)" for k in GENERATED_PARTS]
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

# A part of the nightly work: the jobs that run together on the same night or not at all, the package whose change makes it due,
# and its minutes (the run of 27 Dec 2026), which weigh it against the budget of its group.
struct Unit
    jobs::Vector{String}
    package::String
    minutes::Int
    shard::Bool
end
# The units of a package's nightly work, and what one night takes of them: at most `max_shards` units that are item shards, and of the
# others the first due unit, and further ones while the sum of their minutes stays within `max_minutes`.
struct Group
    units::Vector{Unit}
    max_shards::Int
    max_minutes::Int
end

const PUREXC_SHARD_MINUTES = [48, 42, 52, 51, 45]
const GENERATED_MINUTES = [18, 21, 15, 18, 24]
const PUREXC_EXHAUSTIVE_JOB = "PureXC exhaustive items (Julia 1.13)"
# Nightly jobs that no scheduled night takes: a run started by hand takes them, alone with `only`, or with every other nightly job.
const MANUAL_JOBS = [PUREXC_EXHAUSTIVE_JOB, QE_SCAN_JOB, QE_UNCOUNTED_JOB, PUREXC_GENERATED_JOBS[1:4]...]
const UNBOUNDED = typemax(Int)
const STALE_DAYS = 7

single(job, package, minutes) = Group([Unit([job], package, minutes, false)], UNBOUNDED, UNBOUNDED)
const NIGHTLY_GROUPS = [
    Group(
        [
            [Unit([unlisted_job(("PureXC", k))], "PureXC", m, true) for (k, m) in zip(1:5, PUREXC_SHARD_MINUTES)]...,
            Unit([PUREXC_GENERATED_JOBS[5]], "PureXC", GENERATED_MINUTES[5], false),
        ], 1, 40,
    ),
    single(unlisted_job(("PureMLIP", 1)), "PureMLIP", 31),
    single(unlisted_job(("PureAtomistic", 1)), "PureAtomistic", 49),
    single(TAYLOR_JOB, "PureTaylor", 10),
    Group(
        [
            Unit([unlisted_job(("QuantumEngine", 1))], "QuantumEngine", 24, false),
            # The coverage job merges the files of both shards of the same night.
            Unit([QE_FULL_PICK_JOB, full_shard_job.(QE_FULL_SHARDS)..., QE_FULL_JOB], "QuantumEngine", 149, false),
        ], UNBOUNDED, 90,
    ),
]

# The jobs of a scheduled run. A unit is due when a job of it has no green run on record, when its package changed since the
# newest green run of one of its jobs (`bases`: job => commit; `files_of(base)` gives the files changed from `base` to the head,
# `nothing` when not known) or when `red` names one of its jobs. A group takes its due units, red first, then the oldest green run
# first (`time_of(commit)`, seconds, -Inf when unknown), as far as its limits allow. A group with no due unit takes the unit with
# the oldest green run when that run is `STALE_DAYS` days older than `now`.
function select_nightly(bases, files_of, deps, red, time_of, now; groups = NIGHTLY_GROUPS)
    cache = Dict{String, Any}()
    selected(base) = get!(() -> plan(isempty(base) ? nothing : files_of(base), deps), cache, base)
    run = Set{String}()
    for g in groups
        rows = map(enumerate(g.units)) do (i, u)
            age = minimum(j -> haskey(bases, j) ? time_of(bases[j]) : -Inf, u.jobs)
            due = any(j -> u.package in selected(get(bases, j, "")), u.jobs)
            (; u, i, age, red = any(in(red), u.jobs), due)
        end
        due = sort!(filter(r -> r.due || r.red, rows); by = r -> (!r.red, r.age, r.i))
        chosen = empty(rows)
        shards = minutes = 0
        for r in due
            if r.u.shard
                shards < g.max_shards || continue
                shards += 1
            else
                minutes == 0 || minutes + r.u.minutes <= g.max_minutes || continue
                minutes += r.u.minutes
            end
            push!(chosen, r)
        end
        if isempty(due)
            oldest = rows[argmin([r.age for r in rows])]
            now - oldest.age >= STALE_DAYS * 86400 && push!(chosen, oldest)
        end
        for r in chosen
            union!(run, r.u.jobs)
        end
    end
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
        "purexc_generated=" * string(!isdisjoint(PUREXC_GENERATED_JOBS, run)),
        "purexc_generated_parts=" * json([p for (p, j) in zip(GENERATED_PARTS, PUREXC_GENERATED_JOBS) if j in run]),
        "unlisted=[" * join(("{\"package\":\"$p\",\"shard\":\"$k\"}" for (p, k) in UNLISTED if unlisted_job((p, k)) in run), ",") * "]",
        "taylor_exhaustive=" * string(TAYLOR_JOB in run),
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

# The jobs whose newest run that ran at all was not green: a third field `1`.
function read_red(path)
    red = Set{String}()
    for line in eachline(path)
        f = split(line, '\t')
        length(f) >= 3 && f[3] == "1" && push!(red, f[1])
    end
    return red
end

commit_time(sha) = try
    parse(Float64, readchomp(setenv(`git log -1 --format=%ct $sha`; dir = ROOT)))
catch
    -Inf
end

if abspath(PROGRAM_FILE) == @__FILE__
    if ARGS == ["--names"]
        foreach(println, first.(job_table()))
        exit()
    end
    length(ARGS) == 2 || error("usage: plan.jl <head commit> <bases file> | plan.jl --names")
    head, path = ARGS
    deps = Dict(p => dependencies(p) for p in PACKAGES)
    run = if get(ENV, "PLAN_EVENT", "") == "schedule"
        select_nightly(read_bases(path), base -> changed_files(base, head), deps, read_red(path), commit_time, time())
    elseif get(ENV, "PLAN_EVENT", "") == "workflow_dispatch"
        select_scheduled(get(ENV, "PLAN_ONLY", ""))
    else
        select_jobs(read_bases(path), base -> changed_files(base, head), deps)
    end
    out = outputs(run)
    println.(out)
    gh = get(ENV, "GITHUB_OUTPUT", "")
    isempty(gh) || open(io -> foreach(l -> println(io, l), out), gh, "a")
end
