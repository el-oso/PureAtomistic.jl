@testitem "every test file with an item is in a shard" begin
    using StrictModeTest: test_signatures
    m = Module()
    Base.include(m, joinpath(pkgdir(QuantumEngine), "test", "shards.jl"))
    shards = m.Shards
    files = String[]
    for (root, _, names) in walkdir(joinpath(pkgdir(QuantumEngine), "test")), n in names
        endswith(n, ".jl") && occursin(r"^@testitem"m, read(joinpath(root, n), String)) && push!(files, n)
    end
    @test allunique(files)
    @test sort(files) == sort(collect(keys(shards.FILE_SHARD)))
    @test_throws "is in no shard of shards.jl" shards.shard_of("no_such_tests.jl")
    @test all(f -> f.status === :pass, test_signatures(Any[(shards.shard_of, (String,))]; guarantees = (:typestable, :noboxing)))
end
