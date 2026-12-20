@testitem "solvents: shipped table matches the oracle" begin
    using QuantumEngine.Input
    @test [(r.solvent.name, r.solvent.epsilon) for r in shipped_solvents()] == [
        (:water, 78.36), (:acetonitrile, 35.69), (:methanol, 32.61), (:ethanol, 24.85), (:dmso, 46.83),
        (:chloroform, 4.71), (:dcm, 8.93), (:toluene, 2.37), (:benzene, 2.27), (:thf, 7.43), (:hexane, 1.88),
        (:cyclohexane, 2.02), (:acetone, 20.49), (:dmf, 37.22), (:carbontetrachloride, 2.23),
        (:diethylether, 4.24), (:dioxane, 2.21), (:nitrobenzene, 34.82), (:pyridine, 12.98),
    ]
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
    @test Solvent("water").epsilon == 78.36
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
    @test Solvent("Di-chloro_methane") == Solvent(:dcm, 8.93)
end

@testitem "solvents: constructors" begin
    using QuantumEngine.Input
    w = Solvent(:water, 78.36)
    @test_throws "input: dielectric constant of `x` must exceed 1, got 1.0" Solvent(:x, 1.0)
    @test_throws "input: a solvent row has no words" SolventRow(String[], w)
    @test_throws "input: solvent word `Water` must be one or more of a-z and 0-9" SolventRow(["Water"], w)
    @test_throws "input: solvent word `` must be one or more of a-z and 0-9" SolventRow([""], w)
    @test_throws "input: solvent word `water` is repeated in its row" SolventRow(["water", "water"], w)
    @test_throws "input: the first word `h2o` of a solvent row must be its name `water`" SolventRow(["h2o", "water"], w)
    @test SolventRow(SubString.(["water", "h2o"]), w).words == ["water", "h2o"]
    brine = SolventRow(["brine", "h2o"], Solvent(:brine, 80.0))
    @test_throws "input: solvent word `h2o` is in rows 1 and 20" check_solvents([shipped_solvents(); brine])
end

@testitem "solvents: parse_solvents" begin
    using QuantumEngine.Input
    using QuantumEngine: InputError
    lf = parse_solvents("water,h2o 78.36\n# c\n\nmethanol 32.61 # x\n")
    crlf = parse_solvents("water,h2o 78.36\r\n# c\n\nmethanol 32.61 # x\n")
    @test length(lf) == 2 && [r.words for r in lf] == [["water", "h2o"], ["methanol"]]
    @test [r.words for r in crlf] == [r.words for r in lf] && [r.solvent for r in crlf] == [r.solvent for r in lf]
    @test lf[2].solvent == Solvent(:methanol, 32.61)
    p(t) = parse_solvents(t; source = "s.txt")
    @test_throws "input: s.txt:1: solvents: expected words and a dielectric constant" p("water")
    @test_throws "input: s.txt:2: solvents: expected words and a dielectric constant" p("\nwater 1 2")
    @test_throws "input: s.txt:1: solvents: dielectric constant `x` is not a number" p("water x")
    @test_throws "input: s.txt:1: solvents: solvent word `Water` must be one or more of a-z and 0-9" p("Water 78.36")
    @test_throws "input: s.txt:1: solvents: dielectric constant of `water` must exceed 1, got 1.0" p("water 1.0")
    @test_throws "input: solvent word `h2o` is in rows 1 and 2" p("water,h2o 78.36\nbrine,h2o 80")
    @test_throws "input: solvents:3: solvents: expected words and a dielectric constant" parse_solvents("a 2\nb 3\nc")
end

@testitem "solvents: user table in the parsers" begin
    using QuantumEngine
    using QuantumEngine.Input
    brine = Solvent(:brine, 80.0)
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

@testitem "solvents: StrictMode" tags = [:checks] begin
    using QuantumEngine.Input
    using StrictMode, StrictModeTest
    StrictMode.assert_enabled()
    sigs = [
        (solvent_index, (String, Vector{SolventRow})),
        (solvent_index, (SubString{String}, Vector{SolventRow})),
    ]
    @test (test_signatures(sigs; guarantees = (:typestable,)); true)
    @test (test_signatures(sigs; guarantees = (:noboxing,)); true)
    @test (@test_noalloc solvent_index("Di-chloro_methane")) == 7
    @test (@test_noalloc solvent_index("cosmo")) == 0
end
