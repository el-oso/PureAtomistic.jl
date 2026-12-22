# Every value of the table, transcribed from the Minnesota Solvent Descriptor Database (updated January 6,
# 2026) apart from the shipped file: epsilon, n, alpha, beta, gamma, phi, psi.
@testitem "solvents: shipped table" begin
    using QuantumEngine.Input
    expected = [
        (:water, 78.355, 1.3328, 0.82, 0.35, 103.62, 0.0, 0.0), (:acetonitrile, 35.688, 1.3442, 0.07, 0.32, 41.25, 0.0, 0.0),
        (:methanol, 32.613, 1.3288, 0.43, 0.47, 31.77, 0.0, 0.0), (:ethanol, 24.852, 1.3611, 0.37, 0.48, 31.62, 0.0, 0.0),
        (:dmso, 46.826, 1.4783, 0.0, 0.88, 61.78, 0.0, 0.0), (:chloroform, 4.7113, 1.4459, 0.15, 0.02, 38.39, 0.0, 0.75),
        (:dcm, 8.93, 1.4242, 0.1, 0.05, 39.15, 0.0, 0.667), (:toluene, 2.3741, 1.4961, 0.0, 0.14, 40.2, 0.857, 0.0),
        (:benzene, 2.2706, 1.5011, 0.0, 0.14, 40.62, 1.0, 0.0), (:thf, 7.4257, 1.405, 0.0, 0.48, 39.44, 0.0, 0.0),
        (:hexane, 1.8819, 1.3749, 0.0, 0.0, 25.75, 0.0, 0.0), (:cyclohexane, 2.0165, 1.4266, 0.0, 0.0, 35.48, 0.0, 0.0),
        (:acetone, 20.493, 1.3588, 0.04, 0.49, 33.77, 0.0, 0.0), (:dmf, 37.219, 1.4305, 0.0, 0.74, 49.56, 0.0, 0.0),
        (:carbontetrachloride, 2.228, 1.4601, 0.0, 0.0, 38.04, 0.0, 0.8), (:diethylether, 4.24, 1.3526, 0.0, 0.41, 23.96, 0.0, 0.0),
        (:dioxane, 2.2099, 1.4224, 0.0, 0.64, 47.14, 0.0, 0.0), (:nitrobenzene, 34.809, 1.5562, 0.0, 0.28, 57.54, 0.667, 0.0),
        (:pyridine, 12.978, 1.5095, 0.0, 0.52, 52.62, 0.833, 0.0),
    ]
    row(s) = (s.name, s.epsilon, s.n, s.alpha, s.beta, s.gamma, s.phi, s.psi)
    @test [row(r.solvent) for r in shipped_solvents()] == expected
    @test solvent_table() == Dict(String(r.solvent.name) => r.solvent for r in shipped_solvents())
    # The descriptors in which the oracle's table differs by 1% or more, with its values: methanol
    # alpha 0.93 and beta 0.60, acetone beta 0.50, dmf beta 0.69, diethylether beta 0.45, nitrobenzene
    # beta 0.39, pyridine phi 1.0.
    t = solvent_table()
    @test (t["methanol"].alpha, t["methanol"].beta) == (0.43, 0.47)
    @test t["acetone"].beta == 0.49
    @test t["dmf"].beta == 0.74
    @test t["diethylether"].beta == 0.41
    @test t["pyridine"].phi == 0.833
    @test t["nitrobenzene"].beta == 0.28
    @test isnothing(check_solvents(shipped_solvents()))
    @test accepted_solvents() == [
        "water", "h2o", "acetonitrile", "mecn", "ch3cn", "methanol", "meoh", "ch3oh", "ethanol", "etoh",
        "dmso", "dimethylsulfoxide", "chloroform", "chcl3", "dcm", "dichloromethane", "ch2cl2", "toluene",
        "phme", "benzene", "phh", "thf", "tetrahydrofuran", "hexane", "nhexane", "cyclohexane", "acetone",
        "dmf", "dimethylformamide", "carbontetrachloride", "ccl4", "diethylether", "ether", "et2o",
        "dioxane", "14dioxane", "nitrobenzene", "pyridine",
    ]
    @test accepted_solvents() === accepted_solvents()
    @test shipped_solvents() === shipped_solvents()
    @test SolvationSpec().solvent === Solvent("water")
    @test Solvent("water").epsilon == 78.355
end

@testitem "solvents: lookup" begin
    using QuantumEngine.Input
    using OffsetArrays: OffsetVector
    @test solvent_index("Di-chloro_methane") == solvent_index("dcm") == 7
    @test solvent_index("cosmo") == 0
    @test solvent_index("  1,4") == 0
    @test solvent_index("1-4-dioxane") == solvent_index("dioxane")
    @test solvent_index("1,4-dioxane") == 0
    @test solvent_index("14-Dioxane") == solvent_index("dioxane")
    @test solvent_index("n-hexane") == solvent_index("hexane")
    @test solvent_index("-_ ") == 0
    @test solvent_index("water-") == solvent_index("water")
    @test solvent_index("wat") == 0
    @test solvent_index("OPT") == 0
    @test solvent_index("") == 0
    @test solvent_index(SubString("xDMSO", 2)) == 5
    @test solvent_index("phh", view(shipped_solvents(), 9:9)) == 1
    @test_throws ArgumentError solvent_index("water", OffsetVector(shipped_solvents(), -1))
    @test_throws "input: unknown solvent `lava`; accepted: water, h2o, " Solvent("lava")
    @test Solvent("Di-chloro_methane") == Solvent(:dcm, 8.93, 1.4242, 0.1, 0.05, 39.15, 0, 0.667)
end

@testitem "solvents: constructors" begin
    using QuantumEngine.Input
    x = (1.3328, 0.82, 0.35, 103.62, 0, 0)
    w = Solvent(:water, 78.355, x...)
    @test_throws "input: dielectric constant of `x` must exceed 1, got 1.0" Solvent(:x, 1.0, x...)
    @test_throws "input: refractive index of `x` must be at least 1, got 0.9" Solvent(:x, 2.0, 0.9, 0, 0, 0, 0, 0)
    @test_throws "input: beta of `x` must be finite and not negative, got -1" Solvent(:x, 2.0, 1.1, 0, -1, 0, 0, 0)
    @test_throws "input: gamma of `x` must be finite and not negative, got Inf" Solvent(:x, 2.0, 1.1, 0, 0, Inf, 0, 0)
    @test_throws "input: psi of `x` must be between 0 and 1, got 1.5" Solvent(:x, 2.0, 1.1, 0, 0, 0, 0, 1.5)
    @test_throws "input: a solvent row has no words" SolventRow(String[], w)
    @test_throws "input: solvent word `Water` must be one or more of a-z and 0-9" SolventRow(["Water"], w)
    @test_throws "input: solvent word `` must be one or more of a-z and 0-9" SolventRow([""], w)
    @test_throws "input: solvent word `water` is repeated in its row" SolventRow(["water", "water"], w)
    @test_throws "input: the first word `h2o` of a solvent row must be its name `water`" SolventRow(["h2o", "water"], w)
    @test SolventRow(SubString.(["water", "h2o"]), w).words == ["water", "h2o"]
    brine = SolventRow(["brine", "h2o"], Solvent(:brine, 80.0, x...))
    @test_throws "input: solvent word `h2o` is in rows 1 and 20" check_solvents([shipped_solvents(); brine])
end

@testitem "solvents: parse_solvents" begin
    using QuantumEngine.Input
    using QuantumEngine: InputError
    w, m = "1.3328 0.82 0.35 103.62 0 0", "1.3288 0.43 0.47 31.77 0 0"
    lf = parse_solvents("water,h2o 78.355 $w\n# c\n\nmethanol 32.613 $m # x\n")
    crlf = parse_solvents("water,h2o 78.355 $w\r\n# c\n\nmethanol 32.613 $m # x\n")
    @test length(lf) == 2 && [r.words for r in lf] == [["water", "h2o"], ["methanol"]]
    @test [r.words for r in crlf] == [r.words for r in lf] && [r.solvent for r in crlf] == [r.solvent for r in lf]
    @test lf[2].solvent == Solvent(:methanol, 32.613, 1.3288, 0.43, 0.47, 31.77, 0, 0)
    p(t) = parse_solvents(t; source = "s.txt")
    @test_throws "input: s.txt:1: solvents: expected words and 7 descriptors" p("water")
    @test_throws "input: s.txt:2: solvents: expected words and 7 descriptors" p("\nwater 1 2")
    @test_throws "input: s.txt:1: solvents: dielectric constant `x` is not a number" p("water x $w")
    @test_throws "input: s.txt:1: solvents: gamma `y` is not a number" p("water 2 1.3 0 0 y 0 0")
    @test_throws "input: s.txt:1: solvents: solvent word `Water` must be one or more of a-z and 0-9" p("Water 78.355 $w")
    @test_throws "input: s.txt:1: solvents: dielectric constant of `water` must exceed 1, got 1.0" p("water 1.0 $w")
    @test_throws "input: solvent word `h2o` is in rows 1 and 2" p("water,h2o 78.355 $w\nbrine,h2o 80 $w")
    @test_throws "input: solvents:3: solvents: expected words and 7 descriptors" parse_solvents("a 2 $w\nb 3 $w\nc")
end

@testitem "solvents: user table in the parsers" begin
    using QuantumEngine
    using QuantumEngine.Input
    brine = Solvent(:brine, 80.0, 1.34, 0.82, 0.35, 105, 0, 0)
    t = [shipped_solvents(); SolventRow(["brine"], brine)]
    geometry = """
    geometry angstrom
    O  0.0000  0.0000  0.1173
    H  0.0000  0.7572 -0.4692
    H  0.0000 -0.7572 -0.4692
    end
    """
    @test parse_inp("solvation smd\nsolvent brine\n" * geometry; solvents = t).input.solvation.solvent == brine
    @test_throws ", pyridine, brine" parse_inp("solvation smd\nsolvent lava\n" * geometry; solvents = t)
    @test_throws "unknown value `brine` for `solvent`" parse_inp("solvation smd\nsolvent brine\n" * geometry)
    json(s) = """
    {"unit": "bohr", "solvation": {"model": "smd", "solvent": "$(s)"},
     "geometry": [{"symbol": "H", "position": [0.0, 0.0, -0.7]}, {"symbol": "H", "position": [0.0, 0.0, 0.7]}]}
    """
    @test parse_json(json("brine"); solvents = t).input.solvation.solvent == brine
    @test_throws ", pyridine, brine" parse_json(json("lava"); solvents = t)
    @test_throws "unknown value `brine`" parse_json(json("brine"))
    d = Dict{String, Any}(
        "unit" => "bohr", "solvation" => Dict{String, Any}("model" => "smd", "solvent" => "brine"),
        "geometry" => [
            Dict{String, Any}("symbol" => "H", "position" => [0.0, 0.0, -0.7]),
            Dict{String, Any}("symbol" => "H", "position" => [0.0, 0.0, 0.7]),
        ],
    )
    @test parse_dict(d; source = "t", solvents = t).input.solvation.solvent == brine
    @test parse_inp("solvation smd\nsolvent brine\n" * geometry; solvents = view(t, 1:length(t))).input.solvation.solvent == brine
end
