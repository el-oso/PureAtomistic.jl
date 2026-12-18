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
