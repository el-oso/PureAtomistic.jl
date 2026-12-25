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

@testitem "every test file is in a nightly shard and the thread sections are in one" begin
    shards = Module()
    Base.include(shards, joinpath(pkgdir(QuantumEngine), "test", "shards.jl"))
    files = String[]
    sectioned = String[]
    for (root, _, names) in walkdir(joinpath(pkgdir(QuantumEngine), "test")), n in names
        endswith(n, ".jl") || continue
        text = read(joinpath(root, n), String)
        occursin(r"^@testitem"m, text) && push!(files, n)
        occursin(r"^@testitem [^\n]*setup = \[[^\]]*ThreadSections"m, text) && push!(sectioned, n)
    end
    @test sort(files) == sort(collect(keys(shards.NIGHT_FILE_SHARD)))
    @test length(unique(shards.night_shard_of.(sectioned))) == 1
    @test_throws "is in no nightly shard" shards.night_shard_of("no_such_tests.jl")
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

# An item tagged `:scan` runs only in the nightly scan job (QUANTUMENGINE_SCAN=1) and never in the per-push or the
# full-suite jobs, so every item is in exactly one of the two selections only if no item of the per-push list
# (enabled.toml) is a scan item, and every scan item is one of the files that the scan job is meant to carry.
@testitem "scan items are not on the per-push list" begin
    using TOML
    dir = joinpath(pkgdir(QuantumEngine), "test")
    scan = String[]
    codeshape = String[]
    for n in readdir(dir)
        endswith(n, "_tests.jl") || continue
        for m in eachmatch(r"^@testitem \"([^\"]+)\"([^\n]*)"m, read(joinpath(dir, n), String))
            occursin(":scan", m[2]) && push!(scan, m[1])
            n == "codeshape_tests.jl" && push!(codeshape, m[1])
        end
    end
    enabled = Set(TOML.parsefile(joinpath(dir, "enabled.toml"))["items"])
    @test isempty(intersect(enabled, scan))
    # Every codeshape item is a scan item: the child processes of the file build the package with other flags than the coverage jobs.
    @test length(codeshape) == 8
    @test issubset(codeshape, scan)
end
