# Chooses the packages whose CI jobs run, from the files a push or pull request changes:
#
#   julia .github/plan.jl <base commit> <head commit>
#
# A package runs when one of its files changed or when it depends, through any of its Project.toml
# files ([deps] or [sources]), on a package that runs. A Markdown file outside the package folders
# selects nothing: people and agents read it, no test does. Any other changed file outside the
# package folders (a root file, `.github/`, `docs/`), a base commit that is missing or not known, or
# a failing `git diff` selects every package. Writes to $GITHUB_OUTPUT (stdout when unset):
#   packages      JSON array of the packages that run
#   coverage      the same without PureXC and QuantumEngine, whose coverage runs as jobs of their own, one per shard
#   exhaustive    `true` when a file in PureTaylor/ changed, or the changed files are not known:
#                 the exhaustive Float32 job takes hours and its code lives only there
using TOML

const ROOT = normpath(joinpath(@__DIR__, ".."))
const PACKAGES = sort!([d for d in readdir(ROOT) if isfile(joinpath(ROOT, d, "Project.toml"))])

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

# The packages that run, and whether the PureTaylor exhaustive job runs.
function plan(base, head)
    files = changed_files(base, head)
    files === nothing && return PACKAGES, true
    filter!(f -> !(outside(f) && endswith(f, ".md")), files)
    exhaustive = any(f -> startswith(f, "PureTaylor/"), files)
    any(outside, files) && return PACKAGES, exhaustive
    run = Set(first(split(f, '/')) for f in files)
    deps = Dict(p => dependencies(p) for p in PACKAGES)
    while true
        n = length(run)
        for p in PACKAGES
            isdisjoint(deps[p], run) || push!(run, p)
        end
        length(run) == n && break
    end
    return sort!(collect(run)), exhaustive
end

json(v) = "[" * join(("\"$x\"" for x in v), ",") * "]"

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: plan.jl <base commit> <head commit>")
    run, exhaustive = plan(ARGS...)
    out = ["packages=" * json(run), "coverage=" * json(filter(!in(("PureXC", "QuantumEngine")), run)), "exhaustive=$exhaustive"]
    println.(out)
    path = get(ENV, "GITHUB_OUTPUT", "")
    isempty(path) || open(io -> foreach(l -> println(io, l), out), path, "a")
end
