# Every mutation entry applies only if its `find` text occurs exactly once in its file, which
# test/mutation/run.jl checks at run time, after the controls, for each entry it runs.
@testitem "mutation entries: each find occurs exactly once" begin
    using QuantumEngine, TOML
    root = pkgdir(QuantumEngine)
    entries = TOML.parsefile(joinpath(root, "test", "mutation", "mutations.toml"))["mutation"]
    bad = [m["name"] for m in entries if count(m["find"], read(joinpath(root, m["file"]), String)) != 1]
    @test isempty(bad)
end
