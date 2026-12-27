# Checks of plan.jl on fixed lists of changed files: julia .github/plan_test.jl
using Test

include(joinpath(@__DIR__, "plan.jl"))

const DEPS = Dict(p => dependencies(p) for p in PACKAGES)
const ALL = Set(first.(job_table()))
# The jobs a push or a pull request can select: all but the nightly jobs.
const PUSH = setdiff(ALL, PUREXC_GENERATED_JOBS, unlisted_job.(UNLISTED), [QE_FULL_JOB, QE_FULL_PICK_JOB, full_shard_job.(QE_FULL_SHARDS)..., QE_SCAN_JOB, QE_UNCOUNTED_JOB, TAYLOR_JOB, "PureXC exhaustive items (Julia 1.13)"])

# Jobs for a list of changed files per base commit; a base missing from `changes` is not known.
jobs(bases, changes) = select_jobs(bases, b -> get(changes, b, nothing), DEPS)
same(base) = Dict(n => base for n in ALL)

@testset "plan" begin
    @test length(ALL) == length(job_table())

    @testset "a job with no commit runs, and so does every job when the files are not known" begin
        @test jobs(Dict{String, String}(), Dict()) == PUSH
        @test jobs(same("A"), Dict()) == PUSH
    end

    @testset "a changed package selects itself and its dependents" begin
        run = jobs(same("A"), Dict("A" => ["PureXC/src/PureXC.jl"]))
        @test "Coverage (PureXC shard 1)" in run
        @test "Coverage (PureXC)" in run
        @test "PureXC exhaustive items (Julia 1.13)" ∉ run
        @test "Coverage (QuantumEngine)" in run
        @test all(k -> "Coverage (QuantumEngine shard $k)" in run, QE_SHARDS)
        @test QE_GPU_JOB in run
        @test "quantumengine_gpu=true" in outputs(run)
        @test PUREXC_GPU_JOB in run
        @test "purexc_gpu=true" in outputs(run)
        @test "Coverage (PureTaylor)" ∉ run
        @test "Coverage (PureMLIP)" ∉ run
        @test TAYLOR_JOB ∉ run
    end

    @testset "PureAtomistic and, through it, PureMLIP select QuantumEngine" begin
        for f in ("PureAtomistic/src/driver.jl", "PureMLIP/src/PureMLIP.jl")
            run = jobs(same("A"), Dict("A" => [f]))
            @test "Coverage (QuantumEngine)" in run
            @test all(k -> "Coverage (QuantumEngine shard $k)" in run, QE_SHARDS)
            @test "Coverage (PureXC)" ∉ run
            @test PUREXC_GPU_JOB ∉ run
            @test "purexc_gpu=false" in outputs(run)
        end
    end

    @testset "no change selects the PureTaylor exhaustive job" begin
        @test TAYLOR_JOB ∉ jobs(same("A"), Dict("A" => ["PureTaylor/src/fast.jl"]))
        @test "Coverage (PureTaylor)" in jobs(same("A"), Dict("A" => ["PureTaylor/src/fast.jl"]))
    end

    @testset "Markdown outside the packages selects nothing; another root file selects everything" begin
        @test isempty(jobs(same("A"), Dict("A" => ["README.md", "docs/plan.md"])))
        run = jobs(same("A"), Dict("A" => [".github/workflows/CI.yml"]))
        @test run ⊇ Set(n for n in ALL if !occursin(r"exhaustive|nightly", n))
        @test jobs(same("A"), Dict("A" => ["Project.toml"])) == PUSH
        @test TAYLOR_JOB ∉ run
    end

    @testset "each job diffs against its own commit" begin
        bases = same("A")
        bases[shard_job("PureXC", 1)] = "B"
        run = jobs(bases, Dict("A" => String[], "B" => ["PureXC/src/PureXC.jl"]))
        @test run == Set([shard_job("PureXC", 1)])
        outs = outputs(run)
        @test "purexc_shards=[\"1\"]" in outs
        @test "purexc_merge=false" in outs
    end

    @testset "a merge job selected on its own commit selects every shard" begin
        bases = same("A")
        bases[merge_job("QuantumEngine")] = "B"
        run = jobs(bases, Dict("A" => String[], "B" => ["QuantumEngine/src/QuantumEngine.jl"]))
        @test run == Set([merge_job("QuantumEngine"); [shard_job("QuantumEngine", k) for k in QE_SHARDS]])
    end

    @testset "a failing job is retried while the others stay green" begin
        bases = same("A")
        delete!(bases, "Coverage (PureTaylor)")
        run = jobs(bases, Dict("A" => String[]))
        @test run == Set(["Coverage (PureTaylor)"])
        @test "coverage=[\"PureTaylor\"]" in outputs(run)
    end

    @testset "a scheduled run is the exhaustive and the nightly jobs" begin
        run = select_scheduled()
        @test run == Set(n for n in ALL if occursin(r"exhaustive|nightly", n))
        @test "purexc_exhaustive=true" in outputs(run)
        @test "purexc_generated=true" in outputs(run)
        listed = only(filter(startswith("unlisted="), outputs(run)))
        @test occursin("{\"package\":\"PureXC\",\"shard\":\"1\"}", listed) && count("{", listed) == length(UNLISTED)
        @test "quantumengine_full=true" in outputs(run)
        @test "quantumengine_full_shards=[\"1\",\"2\"]" in outputs(run)
        @test "quantumengine_scan=true" in outputs(run)
        @test "quantumengine_uncounted=true" in outputs(run)
        @test "coverage=[]" in outputs(run)
    end

    @testset "a run started by hand can name the jobs" begin
        run = select_scheduled("off the per-push list")
        @test run == Set(unlisted_job.(UNLISTED))
        @test "purexc_exhaustive=false" in outputs(run) && "quantumengine_full_shards=[]" in outputs(run)
        @test_throws "no nightly job" select_scheduled("no such job")
    end

    @testset "a run started by hand takes every part, a scheduled run with no history the budget of a night" begin
        plan(event, only = "") = readlines(setenv(`$(Base.julia_cmd()) --startup-file=no $(joinpath(@__DIR__, "plan.jl")) HEAD /dev/null`, "PLAN_EVENT" => event, "PLAN_ONLY" => only, "PATH" => ENV["PATH"], "HOME" => ENV["HOME"]))
        @test plan("workflow_dispatch") == outputs(select_scheduled())
        @test plan("workflow_dispatch", "off the per-push list") == outputs(select_scheduled("off the per-push list"))
        @test plan("schedule") == outputs(select_nightly(Dict{String, String}(), _ -> nothing, DEPS, Set{String}(), _ -> -Inf, 0.0))
    end

    @testset "no push or pull request selects the nightly job" begin
        @test QE_FULL_JOB ∉ jobs(Dict{String, String}(), Dict())
        @test isdisjoint([QE_FULL_PICK_JOB; full_shard_job.(QE_FULL_SHARDS)], jobs(Dict{String, String}(), Dict()))
        @test QE_SCAN_JOB ∉ jobs(Dict{String, String}(), Dict())
        @test QE_UNCOUNTED_JOB ∉ jobs(Dict{String, String}(), Dict())
        @test isdisjoint(PUREXC_GENERATED_JOBS, jobs(Dict{String, String}(), Dict()))
        @test "purexc_generated=false" in outputs(jobs(same("A"), Dict("A" => ["PureXC/src/frames.jl"])))
        @test "unlisted=[]" in outputs(jobs(Dict{String, String}(), Dict()))
        @test "quantumengine_full=false" in outputs(jobs(same("A"), Dict("A" => [".github/workflows/CI.yml"])))
    end
end

# `Pkg.instantiate` in a checkout without a Manifest finds an unregistered package only in the workspace of the
# active project, or as one of its `[deps]` with a `[sources]` path. A project outside the workspace therefore
# names every package of this repository that its dependencies reach in both.
@testset "projects outside the workspace name a source for every package they reach" begin
    project(path) = TOML.parsefile(joinpath(ROOT, path, "Project.toml"))
    workspace(path) = [normpath(joinpath(path, p)) for p in get(get(project(path), "workspace", Dict()), "projects", String[])]
    members = workspace(".")
    append!(members, reduce(vcat, workspace.(members)))
    reached(names, seen = Set{String}()) = (foreach(n -> n in PACKAGES && n ∉ seen && reached(keys(get(project(n), "deps", Dict())), push!(seen, n)), names); seen)
    @test reached(["QuantumEngine"]) ⊇ Set(["PureTaylor", "PureXC"])
    for (dir, _, files) in walkdir(ROOT)
        path = relpath(dir, ROOT)
        "Project.toml" in files && path != "." && path ∉ members || continue
        p = project(path)
        deps = keys(get(p, "deps", Dict()))
        unnamed = setdiff(reached(deps), intersect(deps, keys(get(p, "sources", Dict()))))
        @test (path, sort!(collect(unnamed))) == (path, String[])
    end
end

const NOW = 1.8e9
const DAY = 86400.0
const NIGHTLY = [n for n in ALL if occursin(r"exhaustive|nightly", n)]
const XC_SHARDS = unlisted_job.([("PureXC", k) for k in 1:5])
const XC_PARTS = [PUREXC_EXHAUSTIVE_JOB; PUREXC_GENERATED_JOBS]
const QE_FULL_JOBS = [QE_FULL_PICK_JOB; full_shard_job.(QE_FULL_SHARDS)...; QE_FULL_JOB]
# The jobs of a scheduled run for the commits of the last green runs (`bases`), the files changed since each commit, the jobs whose
# newest run was red and the time of each commit in days before `NOW` (default one day).
function night(bases; changes = Dict{String, Vector{String}}(), red = String[], days = Dict{String, Float64}())
    return select_nightly(bases, b -> get(merge(Dict("A" => String[]), changes), b, nothing), DEPS, Set(red), c -> NOW - DAY * get(days, c, 1.0), NOW)
end
green(commit = "A") = Dict(n => commit for n in NIGHTLY)
xc_minutes(run) = sum(u.minutes for u in NIGHTLY_GROUPS[1].units if !u.shard && u.jobs[1] in run; init = 0)

@testset "nightly selection" begin
    @testset "every nightly job belongs to exactly one unit" begin
        jobs_of_units = reduce(vcat, [u.jobs for g in NIGHTLY_GROUPS for u in g.units])
        @test sort(jobs_of_units) == sort(NIGHTLY)
        @test all(u -> u.package in PACKAGES, [u for g in NIGHTLY_GROUPS for u in g.units])
    end

    @testset "nothing changed selects nothing" begin
        @test isempty(night(green(); changes = Dict("A" => String[])))
        @test isempty(night(green(); changes = Dict("A" => ["README.md"])))
    end

    @testset "everything changed takes one item shard and 40 minutes of the other PureXC parts, and every other package" begin
        run = night(green(); changes = Dict("A" => [".github/workflows/CI.yml"]))
        @test count(in(run), XC_SHARDS) == 1
        @test 0 < xc_minutes(run) <= 40
        for j in NIGHTLY
            j in XC_SHARDS || j in XC_PARTS || j in QE_FULL_JOBS || @test j in run
        end
        @test "purexc_generated_parts=[\"1/4\"]" in outputs(run)
        # The full suite of QuantumEngine (149 minutes) is above its budget of 90 and waits for the night after the smaller parts.
        @test isdisjoint(run, QE_FULL_JOBS)
    end

    @testset "no history takes the same as everything changed" begin
        @test night(Dict{String, String}()) == night(green(); changes = Dict("A" => [".github/workflows/CI.yml"]))
    end

    @testset "the oldest green run goes first" begin
        bases = green()
        days = Dict{String, Float64}()
        for (k, j) in enumerate(XC_SHARDS)
            bases[j] = "S$k"
            days["S$k"] = k == 4 ? 9.0 : float(k)
        end
        age = Dict("exhaustive" => 1.0, "1/4" => 2.0, "2/4" => 3.0, "3/4" => 6.0, "4/4" => 4.0, "items" => 5.0)
        for (j, p) in zip(XC_PARTS, ["exhaustive"; GENERATED_PARTS])
            bases[j] = "P$p"
            days["P$p"] = age[p]
        end
        changes = Dict(c => ["PureXC/src/PureXC.jl"] for c in keys(days))
        run = night(bases; changes, days)
        @test Set(filter(j -> j in XC_SHARDS || j in XC_PARTS, run)) == Set([XC_SHARDS[4], PUREXC_GENERATED_JOBS[3], PUREXC_GENERATED_JOBS[5]])
        @test "purexc_generated_parts=[\"3/4\",\"items\"]" in outputs(run)
    end

    @testset "a red part comes first, and a dependency change makes a package due" begin
        run = night(green(); changes = Dict("A" => String[]), red = [XC_SHARDS[3], PUREXC_GENERATED_JOBS[5]])
        @test run == Set([XC_SHARDS[3], PUREXC_GENERATED_JOBS[5]])
        run = night(green(); changes = Dict("A" => ["PureAtomistic/src/driver.jl"]))
        @test unlisted_job(("PureAtomistic", 1)) in run && unlisted_job(("QuantumEngine", 1)) in run
        @test isdisjoint(run, XC_SHARDS) && isdisjoint(run, XC_PARTS) && TAYLOR_JOB ∉ run
        run = night(green(); changes = Dict("A" => ["PureTaylor/src/fast.jl"]))
        @test TAYLOR_JOB in run && count(in(run), XC_SHARDS) == 1
    end

    @testset "the jobs of the QuantumEngine full suite run on the same night" begin
        bases = green()
        delete!(bases, full_shard_job(2))
        run = night(bases; changes = Dict("A" => String[]))
        @test run == Set([QE_FULL_PICK_JOB; full_shard_job.(QE_FULL_SHARDS)...; QE_FULL_JOB])
        @test "quantumengine_full_shards=[\"1\",\"2\"]" in outputs(run)
    end

    @testset "nothing changed for 7 days takes the oldest part of each group" begin
        quiet = Dict("A" => String[])
        run = night(green(); changes = quiet, days = Dict("A" => 8.0))
        @test run == Set([XC_SHARDS[1], unlisted_job(("PureMLIP", 1)), unlisted_job(("PureAtomistic", 1)), TAYLOR_JOB, unlisted_job(("QuantumEngine", 1))])
        @test isempty(night(green(); changes = quiet, days = Dict("A" => 6.0)))
    end
end

# Two weeks of nights on which `changed` packages change every day and every selected job ends green: for each unit the days of its
# runs, and the minutes of each night.
function simulate(changed; days = 14)
    units = [u for g in NIGHTLY_GROUPS for u in g.units]
    bases = Dict{String, String}()
    ran = Dict(u.jobs[1] => Int[] for u in units)
    minutes = Float64[]
    for d in 1:days
        head = "D$d"
        files_of(b) = b == head ? String[] : ["$p/src/x.jl" for p in changed]
        run = select_nightly(bases, files_of, DEPS, Set{String}(), c -> d * DAY * 0 + parse(Int, c[2:end]) * DAY, d * DAY)
        for u in units
            u.jobs[1] in run || continue
            push!(ran[u.jobs[1]], d)
            foreach(j -> bases[j] = head, u.jobs)
        end
        push!(minutes, sum(u.minutes for u in units if u.jobs[1] in run; init = 0))
    end
    return ran, minutes
end
longest_gap(days, last) = maximum(diff([0; days; last + 1]))

@testset "nightly selection over two weeks" begin
    for changed in (PACKAGES, ["PureXC"])
        ran, minutes = simulate(changed)
        # Every part of PureXC runs within five nights, every part of QuantumEngine within two (days 3 to 14, after the first round).
        for u in NIGHTLY_GROUPS[1].units
            @test longest_gap(ran[u.jobs[1]], 14) <= 5
        end
        changed == PACKAGES && for u in NIGHTLY_GROUPS[5].units
            @test longest_gap(ran[u.jobs[1]], 14) <= 2
        end
        xc = [sum(u.minutes for u in NIGHTLY_GROUPS[1].units if d in ran[u.jobs[1]]; init = 0) for d in 1:14]
        @test maximum(xc) <= maximum(PUREXC_SHARD_MINUTES) + 40
    end
    ran, minutes = simulate(PACKAGES)
    full = NIGHTLY_GROUPS[5].units[2].jobs[1]
    small = [u.jobs[1] for u in NIGHTLY_GROUPS[5].units if u.jobs[1] != full]
    @testset "the unit above the budget is not starved by the small ones, nor they by it" begin
        @test !isempty(ran[full]) && all(j -> !isempty(ran[j]), small)
        @test all(d -> (d in ran[full]) != any(j -> d in ran[j], small) || d == 1, 1:14)
    end
end

@testset "a unit above the budget is taken when it is the first, alone" begin
    big = Unit(["big"], "PureXC", 149, false)
    small = Unit(["small"], "PureXC", 42, false)
    groups = [Group([big, small], UNBOUNDED, 90)]
    pick(bases, days) = select_nightly(bases, _ -> ["PureXC/src/x.jl"], DEPS, Set{String}(), c -> NOW - DAY * days[c], NOW; groups)
    @test pick(Dict("big" => "B", "small" => "S"), Dict("B" => 3.0, "S" => 2.0)) == Set(["big"])
    @test pick(Dict("big" => "B", "small" => "S"), Dict("B" => 2.0, "S" => 3.0)) == Set(["small"])
    # A red unit goes first whatever its age.
    @test select_nightly(Dict("big" => "B", "small" => "S"), _ -> String[], DEPS, Set(["big"]), c -> NOW - DAY, NOW; groups) == Set(["big"])
end
