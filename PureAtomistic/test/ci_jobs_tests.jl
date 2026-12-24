# A test item that no CI job selects would never run. The jobs are the ones that CI.yml starts, by the variables they set; the selection
# is that of the runner file itself, evaluated with these variables.
@testitem "every test item runs in a CI job" begin
    using TestItemRunner, TOML
    root = pkgdir(PureAtomistic)
    items = []
    TestItemRunner.run_tests(root; filter = ti -> (push!(items, ti); false))
    @test !isempty(items)
    ci = read(joinpath(root, "..", ".github", "workflows", "CI.yml"), String)
    # The function of `file` that selects the items, in a process with the variables `env` and no others of this package.
    function selection(file, env::Pair...)
        cleared = [k => nothing for k in keys(ENV) if startswith(k, "PUREATOMISTIC_")]
        runner = Module()
        Core.eval(runner, :(using Test, TestItemRunner, TOML))
        withenv(cleared..., env...) do
            for ex in Meta.parseall(read(joinpath(root, "test", file), String); filename = joinpath(root, "test", file)).args
                Meta.isexpr(ex, :const) || (Meta.isexpr(ex, :function) && ex.args[1].args[1] === :selected) || continue
                Core.eval(runner, ex)
            end
        end
        return ti -> withenv(() -> Base.invokelatest(isdefined(runner, :selected) ? runner.selected : runner.FILTER, ti), cleared..., env...)
    end
    nightly = ("PUREATOMISTIC_NOT_ENABLED" => "1", "PUREATOMISTIC_JULIAC_BUILD" => "1")
    @test all(occursin("$k: '$v'", ci) for (k, v) in nightly)
    plan = Module()
    Base.include(plan, joinpath(root, "..", ".github", "plan.jl"))
    @test ("PureAtomistic", 1) in plan.UNLISTED
    jobs = [selection("runtests.jl"), selection("runtests.jl", nightly...), selection("gpu/runtests.jl"), selection("gpu/runtests.jl", nightly...)]
    @test [ti.name for ti in items if !any(job -> job(ti), jobs)] == String[]
end
