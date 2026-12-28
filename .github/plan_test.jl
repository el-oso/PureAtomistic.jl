# Checks of plan.jl on fixed lists of changed files: julia .github/plan_test.jl
using Test

include(joinpath(@__DIR__, "plan.jl"))

const DEPS = Dict(p => dependencies(p) for p in PACKAGES)
const ALL = Set(first.(job_table()))
# The jobs a push or a pull request can select: all but the nightly jobs.
const PUSH = setdiff(ALL, first.(filter(p -> p[2] === :nightly, job_table())))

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
        @test "Coverage (QuantumEngine)" in run
        @test all(k -> "Coverage (QuantumEngine shard $k)" in run, QE_SHARDS)
        @test QE_GPU_JOB in run
        @test "quantumengine_gpu=true" in outputs(run)
        @test PUREXC_GPU_JOB in run
        @test "purexc_gpu=true" in outputs(run)
        @test "Coverage (PureTaylor)" ∉ run
        @test "Coverage (PureMLIP)" ∉ run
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

    @testset "a change of PureTaylor selects its coverage job" begin
        @test "Coverage (PureTaylor)" in jobs(same("A"), Dict("A" => ["PureTaylor/src/fast.jl"]))
    end

    @testset "Markdown outside the packages selects nothing; another root file selects everything" begin
        @test isempty(jobs(same("A"), Dict("A" => ["README.md", "docs/plan.md"])))
        run = jobs(same("A"), Dict("A" => [".github/workflows/CI.yml"]))
        @test run ⊇ Set(n for n in ALL if !occursin(r"exhaustive|nightly", n))
        @test jobs(same("A"), Dict("A" => ["Project.toml"])) == PUSH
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
        @test "purexc_night=true" in outputs(run) && "small_night=true" in outputs(run)
        @test "quantumengine_night=true" in outputs(run)
        @test "coverage=[]" in outputs(run)
    end

    @testset "a run started by hand can name the jobs" begin
        run = select_scheduled("PureXC and PureTaylor")
        @test run == Set([PUREXC_NIGHT_JOB])
        @test "quantumengine_night=false" in outputs(run)
        @test_throws "no nightly job" select_scheduled("no such job")
    end

    @testset "a run started by hand takes every part, a scheduled run with no history every nightly job but the manual ones" begin
        plan(event, only = "") = readlines(setenv(`$(Base.julia_cmd()) --startup-file=no $(joinpath(@__DIR__, "plan.jl")) HEAD /dev/null`, "PLAN_EVENT" => event, "PLAN_ONLY" => only, "PATH" => ENV["PATH"], "HOME" => ENV["HOME"]))
        @test plan("workflow_dispatch") == outputs(select_scheduled())
        @test plan("workflow_dispatch", "PureXC and PureTaylor") == outputs(select_scheduled("PureXC and PureTaylor"))
        @test plan("schedule") == outputs(select_nightly(Dict{String, String}(), _ -> nothing, DEPS))
    end

    @testset "no push or pull request selects the nightly job" begin
        @test isdisjoint([QE_NIGHT_JOB, PUREXC_NIGHT_JOB, SMALL_NIGHT_JOB], jobs(Dict{String, String}(), Dict()))
        @test "quantumengine_night=false" in outputs(jobs(same("A"), Dict("A" => [".github/workflows/CI.yml"])))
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

const NIGHTLY = [n for n in ALL if occursin(r"exhaustive|nightly", n)]

# The nightly jobs for a list of changed files per base commit; a base missing from `changes` is not known.
night(bases, changes) = select_nightly(bases, b -> get(changes, b, nothing), DEPS)
green(commit = "A") = Dict(n => commit for n in NIGHTLY)

@testset "nightly selection" begin
    @testset "every nightly job is in one entry or is manual" begin
        in_entries = reduce(vcat, first.(NIGHTLY_JOBS))
        @test sort(vcat(in_entries, MANUAL_JOBS)) == sort(NIGHTLY)
        @test all(p -> p in PACKAGES, last.(NIGHTLY_JOBS))
        @test isdisjoint(in_entries, MANUAL_JOBS)
    end

    @testset "nothing changed selects nothing" begin
        @test isempty(night(green(), Dict("A" => String[])))
    end

    @testset "no history selects every entry and no manual job" begin
        run = night(Dict{String, String}(), Dict())
        @test run == Set(reduce(vcat, first.(NIGHTLY_JOBS)))
        @test isdisjoint(run, MANUAL_JOBS)
    end

    @testset "a changed package selects the jobs of its entries and of its dependents" begin
        run = night(green(), Dict("A" => ["PureXC/src/PureXC.jl"]))
        @test PUREXC_NIGHT_JOB in run && QE_NIGHT_JOB in run
        @test SMALL_NIGHT_JOB ∉ run
        run = night(green(), Dict("A" => ["PureTaylor/src/fast.jl"]))
        @test PUREXC_NIGHT_JOB in run
        run = night(green(), Dict("A" => ["PureMLIP/src/PureMLIP.jl"]))
        @test SMALL_NIGHT_JOB in run && PUREXC_NIGHT_JOB ∉ run
    end

    @testset "a job that did not pass is selected on the commit of its last green run" begin
        bases = green()
        bases[PUREXC_NIGHT_JOB] = "B"
        @test night(bases, Dict("A" => String[], "B" => ["PureXC/src/PureXC.jl"])) == Set([PUREXC_NIGHT_JOB])
        delete!(bases, PUREXC_NIGHT_JOB)
        @test night(bases, Dict("A" => String[])) == Set([PUREXC_NIGHT_JOB])
    end

    @testset "the QuantumEngine night is selected when QuantumEngine changed since its last green run" begin
        full = [QE_NIGHT_JOB]
        bases = green()
        bases[QE_NIGHT_JOB] = "B"
        @test night(bases, Dict("A" => String[], "B" => ["QuantumEngine/src/QuantumEngine.jl"])) == Set(full)
    end

    @testset "a manual job is never selected by a night" begin
        @test isdisjoint(night(Dict{String, String}(), Dict()), MANUAL_JOBS)
        @test isdisjoint(night(green(), Dict("A" => [".github/workflows/CI.yml"])), MANUAL_JOBS)
    end
end

@testset "CI.yml reads the outputs that plan.jl writes" begin
    ci = read(joinpath(@__DIR__, "workflows", "CI.yml"), String)
    declared = Set(m[1] for m in eachmatch(r"^      (\w+): \$\{\{ steps\.plan\.outputs\.\1 \}\}$"m, ci))
    written = Set(first(split(o, "=")) for o in outputs(Set{String}(), Dict("x" => "y")))
    used = Set(m[1] for m in eachmatch(r"needs\.plan\.outputs\.(\w+)", ci))
    @test used ⊆ declared
    @test declared ⊆ written
    @test used ⊆ written
    # A job reads the base of its plan only when the plan declares it.
    @test all(in(declared), ("purexc_base", "purexc_night_base", "small_night_base", "quantumengine_gpu_base"))
    @test "purexc_base=821f370da" in outputs(Set{String}(), Dict(shard_job("PureXC", 1) => "821f370da"))
    @test "quantumengine_gpu_base=11ef28520" in outputs(Set{String}(), Dict(QE_GPU_JOB => "11ef28520"))
    @test "quantumengine_gpu_base=" in outputs(Set{String}())
end

@testset "CI.yml installs Julia before a step runs it" begin
    ci = read(joinpath(@__DIR__, "workflows", "CI.yml"), String)
    jobs = split(split(ci, "\njobs:\n"; limit = 2)[2], r"^  [\w-]+:\n"m)[2:end]
    @test length(jobs) >= 10
    runs_julia(step) = any(
        l -> occursin(r"(^|[\s;(&|])julia\s", l) && !startswith(strip(l), "#"),
        split(step, '\n'),
    ) && occursin(r"^        run:"m, step)
    for job in jobs
        steps = split(job, r"^      - "m)[2:end]
        first_use = findfirst(runs_julia, steps)
        first_use === nothing && continue
        setup = findfirst(s -> occursin("julia-actions/setup-julia", s), steps)
        @test setup !== nothing && setup < first_use
    end
end
