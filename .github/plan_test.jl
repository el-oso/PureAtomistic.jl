# Checks of plan.jl on fixed lists of changed files: julia --project=.github .github/plan_test.jl
using Test
using TOML
using StrictModeTest: test_signatures

include(joinpath(@__DIR__, "plan.jl"))
using .Plan: Plan, PACKAGES, QE_SHARDS, QE_JOB, QE_NIGHTLY_JOB, TAYLOR_JOB, TAYLOR_KERNEL_FILES, dependencies, job_table,
    merge_job, outputs, select_jobs, select_scheduled, shard_job

module PlanTest
    using StrictMode: @strict_policy
    using ..Plan: PACKAGES, dependencies, job_table, select_jobs

    export DEPS, ALL, NIGHTLY, PUSH, NOCHANGE, jobs, same

    const DEPS = Dict(p => dependencies(p) for p in PACKAGES)
    const ALL = Set(first.(job_table()))
    # The jobs only the nightly or a hand-started run selects.
    const NIGHTLY = Set(name for (name, trigger) in job_table() if trigger === :nightly)
    # The jobs a push or a pull request can select: all but the nightly ones.
    const PUSH = setdiff(ALL, NIGHTLY)
    # No changed files known for any base.
    const NOCHANGE = Dict{String, Vector{String}}()

    # Jobs for a list of changed files per base commit; a base missing from `changes` is not known.
    jobs(bases, changes) = select_jobs(bases, changes, DEPS)
    same(base) = Dict(n => base for n in ALL)

    @strict_policy (:typestable, :noboxing)
end
using .PlanTest

@testset "plan" begin
    @test length(ALL) == length(job_table())
    @test NIGHTLY == Set([QE_NIGHTLY_JOB, merge_job("QuantumEngine"), (shard_job("QuantumEngine", k) for k in QE_SHARDS)...])

    @testset "a job with no commit runs, and so does every job when the files are not known" begin
        @test jobs(Dict{String, String}(), NOCHANGE) == PUSH
        @test jobs(same("A"), NOCHANGE) == PUSH
    end

    @testset "a changed package selects itself and its dependents" begin
        run = jobs(same("A"), Dict("A" => ["PureXC/src/PureXC.jl"]))
        @test "Coverage (PureXC shard 1)" in run
        @test "Coverage (PureXC)" in run
        @test "PureXC exhaustive items (Julia 1.13)" in run
        @test QE_JOB in run
        @test "Coverage (QuantumEngine)" ∉ run
        @test all(k -> "Coverage (QuantumEngine shard $k)" ∉ run, QE_SHARDS)
        @test "Coverage (PureTaylor)" ∉ run
        @test "Coverage (PureMLIP)" ∉ run
        @test TAYLOR_JOB ∉ run
        @test "quantumengine=true" in outputs(run)
        @test "quantumengine_shards=[]" in outputs(run)
    end

    @testset "only a kernel file selects the PureTaylor exhaustive job" begin
        run = jobs(same("A"), Dict("A" => ["PureTaylor/src/PureTaylor.jl"]))
        @test TAYLOR_JOB ∉ run
        @test "Coverage (PureTaylor)" in run
        for f in TAYLOR_KERNEL_FILES
            @test TAYLOR_JOB in jobs(same("A"), Dict("A" => [f]))
        end
    end

    @testset "Markdown outside the packages selects nothing; another root file selects everything" begin
        @test isempty(jobs(same("A"), Dict("A" => ["README.md", "docs/plan.md"])))
        run = jobs(same("A"), Dict("A" => [".github/workflows/CI.yml"]))
        @test run ⊇ Set(n for n in PUSH if !occursin(r"exhaustive|nightly", n))
        @test TAYLOR_JOB ∉ run
    end

    @testset "each job diffs against its own commit" begin
        bases = same("A")
        bases[shard_job("PureXC", 3)] = "B"
        run = jobs(bases, Dict("A" => String[], "B" => ["PureXC/src/PureXC.jl"]))
        @test run == Set([shard_job("PureXC", 3)])
        outs = outputs(run)
        @test "purexc_shards=[\"3\"]" in outs
        @test "purexc_merge=false" in outs
    end

    @testset "a merge job selected on its own commit selects every shard" begin
        bases = same("A")
        bases[merge_job("PureXC")] = "B"
        run = jobs(bases, Dict("A" => String[], "B" => ["PureXC/src/PureXC.jl"]))
        @test run == Set([merge_job("PureXC"); [shard_job("PureXC", k) for k in Plan.PUREXC_SHARDS]])
    end

    @testset "a failing job is retried while the others stay green" begin
        bases = same("A")
        delete!(bases, TAYLOR_JOB)
        run = jobs(bases, Dict("A" => String[]))
        @test run == Set([TAYLOR_JOB])
        @test "taylor_exhaustive=true" in outputs(run)
    end

    @testset "a scheduled or hand-started run is the exhaustive and the nightly jobs" begin
        run = select_scheduled()
        @test run == union(NIGHTLY, Set(n for n in ALL if occursin(r"exhaustive|nightly", n)))
        @test "purexc_exhaustive=true" in outputs(run)
        @test "quantumengine_nightly=true" in outputs(run)
        @test "quantumengine_shards=[\"1\",\"2\",\"3\"]" in outputs(run)
        @test "quantumengine_merge=true" in outputs(run)
        @test "quantumengine=false" in outputs(run)
        @test "coverage=[]" in outputs(run)
    end

    @testset "no push or pull request selects a nightly job" begin
        for changes in (NOCHANGE, Dict("A" => ["QuantumEngine/src/QuantumEngine.jl"]), Dict("A" => ["PureTaylor/src/PureTaylor.jl"]))
            @test isdisjoint(NIGHTLY, jobs(same("A"), changes))
        end
        @test isdisjoint(NIGHTLY, jobs(Dict{String, String}(), NOCHANGE))
        outs = outputs(jobs(same("A"), Dict("A" => [".github/workflows/CI.yml"])))
        @test "quantumengine_nightly=false" in outs
        @test "quantumengine_shards=[]" in outs
        @test "quantumengine_merge=false" in outs
        @test "quantumengine=true" in outs
    end

    @testset "the keys of [deps] and [sources] match TOML on every Project.toml" begin
        for pkg in PACKAGES, file in Plan.project_files!(String[], joinpath(Plan.ROOT, pkg))
            t = TOML.parsefile(file)
            expected = Set{String}(union(keys(get(t, "deps", Dict())), keys(get(t, "sources", Dict()))))
            @test Plan.table_keys!(Set{String}(), file) == expected
        end
    end

    @testset "the functions of plan.jl hold the StrictMode policy" begin
        S, VS, D = Dict{String, String}, Dict{String, Vector{String}}, Dict{String, Set{String}}
        sigs = Any[
            (PlanTest.jobs, (S, VS)), (PlanTest.same, (String,)),
            (Plan.shard_job, (String, Int)), (Plan.merge_job, (String,)), (Plan.job_table, ()),
            (Plan.project_files!, (Vector{String}, String)), (Plan.table_keys!, (Set{String}, String)),
            (Plan.dependencies, (String,)), (Plan.outside, (String,)), (Plan.outside, (SubString{String},)),
            (Plan.plan, (Nothing, D)), (Plan.plan, (Vector{String}, D)), (Plan.select_jobs, (S, VS, D)),
            (Plan.select_scheduled, ()), (Plan.json, (Vector{String},)), (Plan.json, (Vector{Int},)),
            (Plan.outputs, (Set{String},)), (Plan.read_bases, (String,)),
        ]
        @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    end
end
