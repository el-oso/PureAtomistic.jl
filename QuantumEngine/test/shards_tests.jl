@testitem "every test file with an item is in a shard" begin
    shards = Module()
    Base.include(shards, joinpath(pkgdir(QuantumEngine), "test", "shards.jl"))
    files = String[]
    items = String[]
    for (root, _, names) in walkdir(joinpath(pkgdir(QuantumEngine), "test")), n in names
        endswith(n, ".jl") || continue
        names_here = [m[1] for m in eachmatch(r"^@testitem \"([^\"]+)\""m, read(joinpath(root, n), String))]
        isempty(names_here) || push!(files, n)
        append!(items, names_here)
    end
    # The per-push list and the report of a run know an item by its name alone.
    @test isempty(filter(name -> count(==(name), items) > 1, items))
    @test allunique(files)
    @test sort(files) == sort(collect(keys(shards.FILE_SHARD)))
    @test_throws "is in no shard of shards.jl" shards.shard_of("no_such_tests.jl")
end

# `item_report` of runtests.jl on made-up runs of the items a, b and c: each test set is a name and its end, `nothing` for a set
# that has not ended (`nothing`, or 0.0 as Julia 1.13 holds it).
@testitem "a test run is complete when every item has ended" begin
    file = joinpath(pkgdir(QuantumEngine), "test", "runtests.jl")
    is_report(ex) = ex isa Expr && ex.head === :function && ex.args[1].args[1] === :item_report
    runner = Module()
    Core.eval(runner, :(const ITEM_NAMES = Set(["a", "b", "c"]); const ITEM_SETS = Any[]; item_compile_times() = Dict{String, Float64}()))
    is_ended(ex) = ex isa Expr && ex.head === :(=) && ex.args[1] isa Expr && ex.args[1].args[1] === :has_ended
    parsed = Meta.parseall(read(file, String)).args
    Core.eval(runner, only(filter(is_ended, parsed)))
    Core.eval(runner, only(filter(is_report, parsed)))
    function complete(sets...)
        append!(empty!(runner.ITEM_SETS), [(description = n, time_start = 0.0, time_end = t) for (n, t) in sets])
        return redirect_stderr(() -> runner.item_report("made-up run"), devnull)
    end
    ended = ("a" => 1.0, "b" => 1.0)
    @test complete(ended..., "c" => 1.0)
    # A second set of one name.
    @test complete(ended..., "c" => 1.0, "c" => 1.0)
    # One item left out, cut off, or left out while another has two sets, and a run that never started.
    @test !complete(ended...)
    @test !complete(ended..., "c" => nothing)
    @test !complete(ended..., "c" => 0.0)
    @test !complete(ended..., "b" => 1.0)
    @test !complete()
end

# An item tagged `:scan` runs only with QUANTUMENGINE_SCAN=1, by hand, and never in a CI job, so no item of the per-push list (enabled.toml) may carry the tag.
@testitem "scan items are not on the per-push list" begin
    using TOML
    dir = joinpath(pkgdir(QuantumEngine), "test")
    scan = String[]
    for n in readdir(dir)
        endswith(n, "_tests.jl") || continue
        for m in eachmatch(r"^@testitem \"([^\"]+)\"([^\n]*)"m, read(joinpath(dir, n), String))
            occursin(":scan", m[2]) && push!(scan, m[1])
        end
    end
    enabled = Set(TOML.parsefile(joinpath(dir, "enabled.toml"))["items"])
    @test isempty(intersect(enabled, scan))
    @test isempty(intersect(enabled, Set(TOML.parsefile(joinpath(dir, "counted.toml"))["items"])))
end

# An item that no CI job selects would never run, and one that two jobs select costs twice. The jobs are the ones that CI.yml starts, by
# the variables they set; the selection is that of the runner file itself, evaluated with these variables.
@testitem "every test item runs in exactly one CI job" begin
    using TestItemRunner, TOML
    # The items that no job can run, by tag, with the reason.
    exceptions = Dict(
        :oracle => "needs the reference program, which CI does not have",
        :oracle_src => "needs the source checkout of the reference program, which CI does not have",
        :reference => "writes a stored reference file",
        :juliac => "the build of the bundle, run by hand with QUANTUMENGINE_JULIAC_BUILD=1",
        :scan => "the whole-package StrictMode scan, run by hand with QUANTUMENGINE_SCAN=1",
    )
    root = pkgdir(QuantumEngine)
    items = []
    TestItemRunner.run_tests(root; filter = ti -> (push!(items, ti); false))
    @test !isempty(items)
    ci = read(joinpath(root, "..", ".github", "workflows", "CI.yml"), String)
    plan = Module()
    Base.include(plan, joinpath(root, "..", ".github", "plan.jl"))
    # The function of `file` that selects the items, with the variables `env` and no others of this package.
    function selection(file, env::Pair...)
        cleared = [k => nothing for k in keys(ENV) if startswith(k, "QUANTUMENGINE_") || startswith(k, "QUANTUM_ENGINE_") || startswith(k, "QE_")]
        path = joinpath(root, "test", file)
        runner = Module()
        Core.eval(runner, :(using Test, TestItemRunner, TOML))
        Base.include(runner, joinpath(root, "test", "shards.jl"))
        withenv(cleared..., env...) do
            for ex in Meta.parseall(read(path, String); filename = path).args
                Meta.isexpr(ex, (:const, :function)) || (Meta.isexpr(ex, :(=)) && Meta.isexpr(ex.args[1], :call)) || continue
                Core.eval(runner, ex)
            end
        end
        return ti -> withenv(() -> Base.invokelatest(runner.selected, ti)::Bool, cleared..., env...)
    end
    all_tests, checks = "QUANTUMENGINE_ALL_TESTS" => "1", "QUANTUMENGINE_CHECKS" => "1"
    night = (all_tests, "QUANTUMENGINE_NOT_ENABLED" => "1", checks, "QUANTUMENGINE_SLOW" => "1")
    @test all(occursin("$k: '$v'", ci) || occursin("$k: $v\n", ci) for (k, v) in night)
    @test !occursin("QE_STRICT_SHARD", ci)
    # The extension job runs the listed items, and every other :gpu item in the same process when GPU_DUE is true.
    @test occursin("QUANTUMENGINE_ALL_TESTS: \${{ env.GPU_DUE == 'true' && '1' || '' }}", ci)
    shards = Module()
    Base.include(shards, joinpath(root, "test", "shards.jl"))
    @test plan.QE_SHARDS == eachindex(shards.SHARDS)
    jobs = [
        [selection("runtests.jl", checks, "QE_SHARD" => string(k)) for k in plan.QE_SHARDS];
        selection("runtests.jl", night...);
        selection("gpu/runtests.jl"); selection("gpu/runtests.jl", all_tests, "QUANTUMENGINE_NOT_ENABLED" => "1")
    ]
    counts = [ti.name => count(job -> job(ti), jobs) for ti in items]
    excepted(ti) = any(in(keys(exceptions)), ti.tags)
    @test [n for (ti, (n, c)) in zip(items, counts) if c != 1 && !excepted(ti)] == String[]
    @test [n for (ti, (n, c)) in zip(items, counts) if c != 0 && excepted(ti)] == String[]
end

# The night runs a test file's items when a source of it changed, so every test file needs an entry in night_sources.toml, and every source
# it names must exist. The lists of items are disjoint, and the files the :gpu items use exist.
@testitem "night lists name real sources and disjoint items" begin
    using TOML
    dir = joinpath(pkgdir(QuantumEngine), "test")
    pkg = pkgdir(QuantumEngine)
    files = TOML.parsefile(joinpath(dir, "night_sources.toml"))["files"]
    tests = sort!([n for n in readdir(dir) if endswith(n, "_tests.jl")])
    @test sort!(collect(keys(files))) == tests
    @test [(f, s) for (f, ss) in files for s in ss if !ispath(joinpath(pkg, s))] == Tuple{String, String}[]
    night = Set(TOML.parsefile(joinpath(dir, "night.toml"))["items"])
    @test isdisjoint(night, TOML.parsefile(joinpath(dir, "enabled.toml"))["items"])
    @test isdisjoint(night, TOML.parsefile(joinpath(dir, "counted.toml"))["items"])
    gpu = TOML.parsefile(joinpath(dir, "night_sources.toml"))["gpu"]["sources"]
    @test [s for s in gpu if !ispath(joinpath(pkg, s))] == String[]
end
