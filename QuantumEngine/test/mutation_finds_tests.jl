# The functions of the mutation runner, which runs nothing unless it is started as a program.
@testmodule MutationRunner begin
    include(joinpath(@__DIR__, "mutation", "run.jl"))
end

# The table parses, every entry names a file and a `find` text, and the names are unique. An entry
# applies only if its `find` text occurs exactly once in its file, and the runner stops before its first entry when the
# `expect` of one names no item of the test files that the table `[tests]` gives for its source file.
@testitem "mutation entries: each find occurs exactly once" setup = [MutationRunner] begin
    using QuantumEngine, TOML
    using .MutationRunner: expected_items, test_files
    root = pkgdir(QuantumEngine)
    for (file, gpu) in (("mutations.toml", false), ("mutations_gpu.toml", true))
        table = TOML.parsefile(joinpath(root, "test", "mutation", file))
        entries = table["mutation"]
        @test all(m -> all(k -> haskey(m, k), ("name", "file", "find", "replace", "expect")), entries)
        @test allunique(m["name"] for m in entries)
        bad = [m["name"] for m in entries if count(m["find"], read(joinpath(root, m["file"]), String)) != 1]
        @test isempty(bad)
        unmapped = [m["name"] for m in entries if !haskey(table["tests"], m["file"]) || isempty(expected_items(m, test_files(table["tests"], m); gpu))]
        @test isempty(unmapped)
    end
end
