# The StrictMode policy `(:typestable, :noboxing)` with `:noalloc` on the names ending in `!`:
# `@strict_policy` in the module source declares it and checks the concrete signatures at precompile
# time; this item judges every specialization a fixed workload compiles by the scan. The workload runs in a fresh process, so the
# specializations judged are the package's own and none of a test fixture's.
@testitem "StrictMode policy holds in every module" tags = [:checks] begin
    script = joinpath(pkgdir(PureAtomistic), "test", "strict", "check.jl")
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) $script`
    out = withenv(() -> read(cmd, String), "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
    failures = filter(startswith("FAIL "), split(out, '\n'))
    isempty(failures) || foreach(println, failures)
    @test isempty(failures)
    @test occursin(r"^UNJUDGED 0$"m, out)
    P = PureAtomistic
    declared = Dict(m[1] => m[2] for m in eachmatch(r"^POLICY (\w+) (\S+)$"m, out))
    checked = Dict(m[1] => (parse(Int, m[2]), parse(Int, m[3]), parse(Int, m[4])) for m in eachmatch(r"^CHECKED (\w+) (\d+) (\d+) (\d+)$"m, out))
    for M in (P, P.Systems, P.Potentials, P.Integrators, P.Thermostats, P.Barostats, P.IO, P.Analysis)
        name = string(nameof(M))
        # Each module's sweep judged something, in all three guarantees.
        @test all(>(0), checked[name])
    end
    for name in ("PureAtomistic", "Systems", "Potentials", "Integrators", "Thermostats", "Barostats", "IO", "Analysis")
        @test declared[name] == "noboxing,typestable"
    end
    # `relax!` is judged, not exempt: its keyword bodies with each relaxer state and the one that
    # builds the default state (whose signature ends in the potential) pass the scan.
    judged = [(m[1], m[2]) for m in eachmatch(r"^JUDGED (\w+) Integrators (.+)$"m, out)]
    @test !isempty(judged) && all(j -> j[1] == "pass", judged)
    for opt in ("FIRE{", "FIRE2{", "TrustRegionBFGS{", "TrustRegionLBFGS{")
        @test any(j -> occursin(opt, j[2]), judged)
    end
    @test any(j -> occursin(r"(LennardJones|MACEPotential)\{Float\d+\}\)$", j[2]), judged)
    # The methods the module sweeps cannot see were judged as well.
    m = match(r"^CHECKED OTHER (\d+)$"m, out)
    @test !isnothing(m) && parse(Int, m[1]) > 0
end
