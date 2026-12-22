# The table parses, every entry names a file and a `find` text, and the names are unique. An entry
# applies only if its `find` text occurs exactly once in its file, which test/mutation/run.jl checks at
# run time, after the controls, for each entry it runs.
@testitem "mutation entries: each find occurs exactly once" begin
    using PureAtomistic, TOML
    root = pkgdir(PureAtomistic)
    entries = TOML.parsefile(joinpath(root, "test", "mutation", "mutations.toml"))["mutation"]
    @test all(m -> all(k -> haskey(m, k), ("name", "file", "find", "replace", "expect")), entries)
    @test allunique(m["name"] for m in entries)
    bad = [m["name"] for m in entries if count(m["find"], read(joinpath(root, m["file"]), String)) != 1]
    @test isempty(bad)
end
