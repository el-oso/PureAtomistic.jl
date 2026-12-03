# The vendored oracle inputs read in both modes, each against its row of `inputs/EXPECTED.toml`. The
# rows cite the oracle's source for each outcome. A `.yaml` file is loaded by YAML.jl and read with
# `parse_dict`, since `parse_input` does not read YAML; two files, whose rows describe text YAML.jl
# cannot give a dictionary for (a document that is not a mapping, and invalid YAML), are not read.

@testmodule OracleInputs begin
    using TOML

    const EXTENSIONS = (".inp", ".in", ".yaml", ".yml", ".json", ".xyz")

    # The input files under `root`, as `/`-separated paths relative to it.
    files(root) = sort(
        [
            join(splitpath(relpath(joinpath(dir, f), root)), "/") for (dir, _, fs) in walkdir(root) for
                f in fs if splitext(f)[2] in EXTENSIONS
        ]
    )

    rows(file) = TOML.parsefile(file)

    cases(p) = sort([String(w.case) for w in p.warnings])
end

@testitem "every vendored input has an expected outcome" setup = [Fixtures, OracleInputs, YAMLText] begin
    using QuantumEngine
    # Inputs whose YAML text is not a mapping YAML.jl can load into a dictionary.
    no_dictionary = (
        "examples/legacy_inputs/h2_io_test.yaml",
        "examples/legacy_inputs/test_h2_dimer.yaml",
        "examples/legacy_inputs/test_neb.yaml",
    )
    yaml_path(path) = splitext(path)[2] in (".yaml", ".yml")
    read_input(path; lenient = false) =
        yaml_path(path) ? parse_dict(YAMLText.load(read(path, String)); source = path, lenient) :
        parse_input(path; lenient)
    files = OracleInputs.files(Fixtures.oracle_input_path(""))
    rows = OracleInputs.rows(Fixtures.oracle_input_path("EXPECTED.toml"))
    @test length(files) == 73
    # A file without a row, and a row without a file.
    @test setdiff(files, keys(rows)) == String[]
    @test sort(collect(setdiff(keys(rows), files))) == String[]
    @testset "$rel" for rel in files
        haskey(rows, rel) || continue
        rel in no_dictionary && continue
        row = rows[rel]
        path = Fixtures.oracle_input_path(rel)
        @test row["strict"] in ("ok", "error")
        @test row["lenient"] in ("ok", "error")
        if row["strict"] == "ok"
            @test !haskey(row, "strict_message")
            @test read_input(path) isa ParsedInput
        else
            @test_throws row["strict_message"] read_input(path)
        end
        if row["lenient"] == "ok"
            @test !haskey(row, "lenient_message")
            @test issorted(row["lenient_warnings"])
            @test OracleInputs.cases(read_input(path; lenient = true)) == row["lenient_warnings"]
        else
            @test !haskey(row, "lenient_warnings")
            @test_throws row["lenient_message"] read_input(path; lenient = true)
        end
    end
end

# `parse_input` refuses every vendored YAML file, before reading it.
@testitem "vendored inputs: YAML paths are refused" setup = [Fixtures, OracleInputs] begin
    using QuantumEngine
    yaml = [f for f in OracleInputs.files(Fixtures.oracle_input_path("")) if splitext(f)[2] in (".yaml", ".yml")]
    @test length(yaml) == 6
    for rel in yaml, lenient in (false, true)
        @test_throws "YAML input is not read from a path" parse_input(Fixtures.oracle_input_path(rel); lenient)
    end
end

@testitem "vendored inputs: outcomes known now" setup = [Fixtures, OracleInputs] begin
    using QuantumEngine
    using QuantumEngine.Input
    rows = OracleInputs.rows(Fixtures.oracle_input_path("EXPECTED.toml"))
    path = Fixtures.oracle_input_path
    diis = [
        "examples/h2_ediis.inp", "examples/h2o.inp", "examples/h2o_test.inp", "examples/h2o_cdiis.inp",
        "examples/h2o_ediis.inp", "examples/h2o_nodiss.inp", "examples/legacy_inputs/water_ediis.inp",
    ]
    for rel in diis
        @test (rows[rel]["strict"], rows[rel]["lenient"], rows[rel]["lenient_warnings"]) == ("error", "ok", ["unknown_keyword"])
        @test occursin("unknown keyword `use_diis`", rows[rel]["strict_message"])
    end
    for rel in ("examples/ch3_radical.inp", "examples/o2_triplet.inp")
        @test (rows[rel]["strict"], rows[rel]["lenient_warnings"]) == ("error", ["rhf_open_shell"])
    end

    # `convergence` (line 9) and `maxiter` (line 10) are unknown keywords.
    p = parse_input(path("examples/legacy_inputs/h2o_opt.inp"); lenient = true)
    @test [(w.case, w.line) for w in p.warnings] == [(:unknown_keyword, 9), (:unknown_keyword, 10)]

    # Strict mode stops at `END_GEOMETRY` (line 14); lenient mode reads both geometries.
    rel = "examples/legacy_inputs/neb_test.inp"
    @test rows[rel]["strict"] == "error" && occursin("`END_GEOMETRY`", rows[rel]["strict_message"])
    p = parse_input(path(rel); lenient = true)
    inp = p.input
    @test (length(inp.atoms), length(inp.product_atoms)) == (3, 3)
    @test (inp.neb_images, inp.run_mode, inp.charge) == (5, NEB, 1)
    @test [(w.case, w.line) for w in p.warnings if w.case !== :unclosed_block] == [
        (:dropped_block_line, 14), (:block_keyword, 17), (:dropped_block_line, 21),
        (:block_keyword, 23), (:block_keyword, 24), (:dropped_block_line, 25),
    ]
    @test count(w -> w.case === :unclosed_block, p.warnings) == 2

    # The unclosed geometry blocks of the tests/ inputs.
    for rel in ("tests/fixtures/argon_vdw.in", "tests/fixtures/h2o.in", "tests/fixtures/h2o_vdw.in", "tests/fixtures/h2o_vdw_d2.in")
        @test rows[rel]["strict"] == "error"
        @test Set(rows[rel]["lenient_warnings"]) == Set(["block_keyword", "unclosed_block"])
    end

    # YAML text in `.inp` files: strict names the mismatch, lenient finds no atoms.
    for rel in ("molecules/h2_ccsd.inp", "molecules/oh_uccsd.inp")
        @test_throws "looks like YAML" parse_input(path(rel))
        @test_throws "no atoms" parse_input(path(rel); lenient = true)
    end

    # `basis 631-g` is the oracle's 6-31G alias and parses as written.
    for rel in ("examples/h2o_opt.inp", "examples/h2o_631g_sp.inp")
        @test parse_input(path(rel)).input.basis == "631-g"
    end

    # A trajectory of five frames.
    rel = "examples/legacy_inputs/neb_test.neb.xyz"
    @test rows[rel]["lenient_warnings"] == ["xyz_frames"]
    @test length(parse_input(path(rel); lenient = true).input.atoms) == 3
end
