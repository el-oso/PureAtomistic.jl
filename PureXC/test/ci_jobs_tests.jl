# A test item that no CI job selects would never run. The jobs are the ones that CI.yml starts, by the variables they set; the selection
# is that of the runner file itself, evaluated with these variables.
@testitem "every test item runs in a CI job" begin
    using TestItemRunner, TOML
    root = pkgdir(PureXC)
    items = []
    TestItemRunner.run_tests(root; filter = ti -> (push!(items, ti); false))
    @test !isempty(items)
    ci = read(joinpath(root, "..", ".github", "workflows", "CI.yml"), String)
    # The function of `file` that selects the items, in a process with the variables `env` and no others of this package.
    function selection(file, env::Pair...)
        cleared = [k => nothing for k in keys(ENV) if startswith(k, "PUREXC_")]
        runner = Module()
        Core.eval(runner, :(using Test, TestItemRunner, TOML))
        Base.include(runner, joinpath(root, "test", "shards.jl"))
        withenv(cleared..., env...) do
            for ex in Meta.parseall(read(joinpath(root, "test", file), String); filename = joinpath(root, "test", file)).args
                Meta.isexpr(ex, :const) || (Meta.isexpr(ex, :function) && ex.args[1].args[1] === :selected) || continue
                # The jobs below run without coverage, whatever this process does.
                Core.eval(runner, startswith(string(ex), "const COVERAGE") ? :(const COVERAGE = false) : ex)
            end
        end
        return ti -> withenv(() -> Base.invokelatest(isdefined(runner, :selected) ? runner.selected : runner.FILTER, ti), cleared..., env...)
    end
    shards = Module()
    Base.include(shards, joinpath(root, "test", "shards.jl"))
    plan = Module()
    Base.include(plan, joinpath(root, "..", ".github", "plan.jl"))
    @test [k for (p, k) in plan.UNLISTED if p == "PureXC"] == collect(eachindex(shards.NIGHT_SHARDS))
    @test_throws "is in no nightly shard" shards.night_shard_of("no_such_tests.jl")
    nightly = ("PUREXC_NOT_ENABLED" => "1", "PUREXC_JULIAC_BUILD" => "1", "PUREXC_CHECKS" => "1")
    # With PUREXC_SWEEP=1 the runner starts a second process with PUREXC_SWEEP=only.
    @test all(occursin("$k: '$v'", ci) for (k, v) in (nightly..., "PUREXC_SWEEP" => "1", "PUREXC_EXHAUSTIVE" => "1"))
    @test occursin("PUREXC_NIGHT_SHARD: \${{ matrix.job.shard }}", ci) && occursin("PUREXC_GENERATED=1", ci)
    table = read(joinpath(root, "..", ".github", "workflows", "vdw-table.yml"), String)
    @test occursin("PUREXC_TEST_FILES: vdw_kernel_cont_\${{ matrix.share }}_tests.jl\n", table) && occursin("share: [1, 2, 3, 4]\n", table)
    @test occursin("PureXC/test/gpu/runtests.jl", ci)
    jobs = [
        [selection("runtests.jl", "PUREXC_CHECKS" => "1", "PUREXC_SWEEP" => s) for s in ("1", "only")];
        [selection("runtests.jl", nightly..., "PUREXC_SWEEP" => s, "PUREXC_NIGHT_SHARD" => string(k)) for k in eachindex(shards.NIGHT_SHARDS) for s in ("1", "only")];
        [selection("runtests.jl", "PUREXC_EXHAUSTIVE" => "1", "PUREXC_TEST_FILES" => "vdw_kernel_cont_$(k)_tests.jl") for k in 1:4];
        selection("runtests.jl", "PUREXC_EXHAUSTIVE" => "1"); selection("runtests.jl", "PUREXC_GENERATED" => "1"); selection("gpu/runtests.jl")
    ]
    @test [ti.name for ti in items if !any(job -> job(ti), jobs)] == String[]
end
