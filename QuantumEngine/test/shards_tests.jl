@testitem "every test file with an item is in a shard" begin
    shards = Module()
    Base.include(shards, joinpath(pkgdir(QuantumEngine), "test", "shards.jl"))
    files = String[]
    for (root, _, names) in walkdir(joinpath(pkgdir(QuantumEngine), "test")), n in names
        endswith(n, ".jl") && occursin(r"^@testitem"m, read(joinpath(root, n), String)) && push!(files, n)
    end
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
