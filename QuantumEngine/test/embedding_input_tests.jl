# The input files of counterpoise and ONIOM runs: the keywords in every format, the refusals before any run, and the runs against
# the library calls.

@testmodule EmbeddingInputs begin
    using QuantumEngine

    export H2_PAIR, METHANOL, in_file, logfile

    "The log of the input file `path`."
    logfile(path) = splitext(path)[1] * ".log"

    "Two hydrogen molecules 4 bohr apart."
    const H2_PAIR = """
    basis sto-3g
    method rhf
    scf_convergence 1e-10
    geometry bohr
    H 0.0 0.0 -0.7
    H 0.0 0.0 0.7
    H 3.58 0.0 -0.56
    H 4.42 0.0 0.56
    end
    """

    "The methanol of `bench/oracle_cases/methanol.xyz` with an ONIOM block whose model is O and its H."
    const METHANOL = """
    basis sto-3g
    scf_convergence 1e-9
    geometry angstrom
    C 0.0 0.0 0.0
    O 1.42 0.0 0.0
    H 1.7246 0.9104 0.0
    H -0.3728 -1.0243 0.0
    H -0.3728 0.5121 0.8871
    H -0.3728 0.5121 -0.8871
    end
    oniom
    high pbe0
    low hf
    model_atoms 1 2
    end
    """

    "`f(path)` on a file `<name>` that holds `text`, in a directory of its own."
    in_file(f, text, name = "run.inp") = mktempdir() do dir
        path = joinpath(dir, name)
        write(path, text)
        f(path)
    end
end

@testitem "embedding input: keywords" setup = [EmbeddingInputs] begin
    using QuantumEngine.Input: parse_inp, parse_json, parse_dict
    fragments(inp) = (inp.fragments, inp.fragment_charges, inp.fragment_multiplicities)
    line = parse_inp("fragments 0,1;2,3\nfragment_charges 1 -1\nfragment_multiplicities 2 2\n" * H2_PAIR).input
    @test fragments(line) == ([[1, 2], [3, 4]], [1, -1], [2, 2])
    # One fragment per line, the form of the oracle's manual: both fragments are kept.
    @test fragments(parse_inp("fragments\n0,1\n2,3\nend\n" * H2_PAIR).input) == ([[1, 2], [3, 4]], Int[], Int[])
    atoms = [Dict("symbol" => "H", "position" => [x, 0.0, z]) for x in (0.0, 4.0) for z in (-0.7, 0.7)]
    doc = Dict{String, Any}("basis" => "sto-3g", "method" => "rhf", "geometry" => atoms, "fragments" => [[0, 1], [2, 3]], "fragment_charges" => [1, -1], "fragment_multiplicities" => [2, 2])
    @test fragments(parse_dict(doc).input) == fragments(line)
    geometry = join(("{\"symbol\": \"H\", \"position\": [$x, 0.0, $z]}" for x in (0.0, 4.0) for z in (-0.7, 0.7)), ", ")
    json(rest) = "{\"basis\": \"sto-3g\", \"geometry\": [$geometry], $rest}"
    @test fragments(parse_json(json("\"fragments\": [[0, 1], [2, 3]], \"fragment_charges\": [1, -1], \"fragment_multiplicities\": [2, 2]")).input) == fragments(line)
    # A list has one value per fragment, in lenient mode too.
    for lenient in (false, true)
        @test_throws "`fragment_charges` has 3 values for 2 fragments" parse_inp("fragments 0,1;2,3\nfragment_charges 1 -1 0\n" * H2_PAIR; lenient)
        @test_throws "`fragment_multiplicities` has 1 values for 0 fragments" parse_inp("fragment_multiplicities 1\n" * H2_PAIR; lenient)
        @test_throws "`fragment_charges`: expected an integer" parse_inp("fragments 0,1;2,3\nfragment_charges 1 x\n" * H2_PAIR; lenient)
        @test_throws "fragments[2]: expected a list, got an integer" parse_json(json("\"fragments\": [[0, 1], 2]"); lenient)
        @test_throws "fragments[1][2]: expected an integer, got a string" parse_json(json("\"fragments\": [[0, \"a\"]]"); lenient)
        @test_throws "fragments[1][1]: expected an atom index (an integer ≥ 0), got -1" parse_json(json("\"fragments\": [[-1]]"); lenient)
        @test_throws "fragment_charges[1]: expected an integer, got a number" parse_json(json("\"fragments\": [[0, 1], [2, 3]], \"fragment_charges\": [0.5, 0]"); lenient)
    end
    @test_throws "atom index 1 is given twice" parse_json(json("\"fragments\": [[0, 1], [1, 2, 3]]"))
end

# Every refusal comes before the log file is opened, so before any run.
@testitem "embedding input: refusals" setup = [EmbeddingInputs] begin
    using QuantumEngine.Embedding: bsse_from_input, oniom_from_input, oniom_optimize_from_input
    function refused(msg, run, text)
        in_file(text) do path
            @test_throws msg run(path)
            @test readdir(dirname(path)) == [basename(path)]
            @test read(path, String) == text
        end
    end
    pair = "run_mode bsse\nfragments 0,1;2,3\n" * H2_PAIR
    refused("embedding: the input has no fragments", bsse_from_input, "run_mode bsse\n" * H2_PAIR)
    refused("embedding: bsse_from_input runs an input of the run mode BSSE, got SinglePoint", bsse_from_input, "fragments 0,1;2,3\n" * H2_PAIR)
    refused("embedding: atom 4 (counted from 1) is in no fragment", bsse_from_input, "run_mode bsse\nfragments 0,1;2\nfragment_multiplicities 1 2\n" * H2_PAIR)
    refused("embedding: the charges of the fragments sum to 2", bsse_from_input, "fragment_charges 1 1\nfragment_multiplicities 2 2\n" * pair)
    refused("no D3(BJ) parameters are known for the method lda", bsse_from_input, "dispersion true\n" * replace(pair, "method rhf" => "method lda"))
    refused("the van der Waals kernel vv10 is requested", bsse_from_input, "vdw_kernel vv10\n" * pair)
    refused("no default frozen core for Z = 80", bsse_from_input, "run_mode bsse\nmethod mp2\nbasis def2-svp\nfragments 0;1\ngeometry bohr\nHg 0 0 0\nHe 0 0 6\nend\n")
    refused("io: the output", path -> bsse_from_input(path; output = path), pair)
    refused("embedding: fragment 1 has multiplicity 2, and its method asks for a restricted reference", bsse_from_input, "fragment_multiplicities 2 2\nfragment_charges 1 -1\n" * pair)
    refused("a counterpoise run takes no checkpoint", bsse_from_input, "load_checkpoint true\n" * pair)
    refused("nosuchbasis", bsse_from_input, replace(pair, "basis sto-3g" => "basis nosuchbasis"))
    refused("nworkers must be at least 1, got 0", path -> bsse_from_input(path; nworkers = 0), pair)
    refused("an ONIOM run takes no checkpoint", oniom_from_input, "load_checkpoint true\n" * METHANOL)
    open_model = replace(METHANOL, "high pbe0" => "high rhf", "model_atoms 1 2\n" => "model_atoms 1 2\nmodel_charge 1\nmodel_multiplicity 2\n")
    refused("the high level of the model system has multiplicity 2, and its method asks for a restricted reference", oniom_from_input, open_model)
    refused("embedding: the input has no oniom block", oniom_from_input, H2_PAIR)
    refused("oniom_from_input runs an input of the run mode SinglePoint, got Optimization; oniom_optimize_from_input runs", oniom_from_input, "run_mode opt\n" * METHANOL)
    refused("oniom_optimize_from_input runs an input of the run mode Optimization, got Frequency; oniom_from_input runs", oniom_optimize_from_input, "run_mode freq\n" * METHANOL)
    refused("an ONIOM calculation in a solvent is requested", oniom_from_input, "solvation pcm\n" * METHANOL)
    refused("the gradient of a run in an electric field is not built", oniom_optimize_from_input, "run_mode opt\nfield 0 0 0.01\n" * METHANOL)
    refused("the gradient of a run with a Hubbard U is not built", oniom_optimize_from_input, "run_mode opt\nhubbard\nO 4.0\nend\n" * replace(METHANOL, "basis sto-3g" => "basis 6-31g*"))
    refused("the ONIOM model system has 9 electrons, which cannot have multiplicity 1", oniom_from_input, replace(METHANOL, "model_atoms 1 2\n" => "model_atoms 1 2\nmodel_charge 1\n"))
    refused("Embedding.oniom_from_input and oniom_optimize_from_input run it", path -> QuantumEngine.Gradients.gradient_from_input(path; output = path * ".xyz"), METHANOL)
end

# The result and the log are those of the library call; the numbers are compared as two runs of one computation.
@testitem "embedding input: bsse" setup = [EmbeddingInputs] begin
    using QuantumEngine.Embedding: bsse_from_input, counterpoise
    using QuantumEngine.Dispersion: dispersion_energy, d3_parameters
    using QuantumEngine.Input: parse_input
    text = "run_mode bsse\nfragments 0,1;2,3\n" * H2_PAIR
    in_file(text) do path
        res = bsse_from_input(path)
        lib = counterpoise(parse_input(path).input, [[1, 2], [3, 4]])
        @test all(isapprox.((res.complex, res.raw, res.corrected), (lib.complex, lib.raw, lib.corrected); rtol = 8eps()))
        log = read(logfile(path), String)
        value(label) = parse(Float64, match(Regex("^  " * label * ":\\s+(\\S+) Hartree\$", "m"), log)[1])
        @test occursin("\nRun Mode:     BSSE\n", log)
        @test abs(value("Raw Binding Energy") - res.raw) <= 5.0e-13
        @test abs(value("Corrected Binding Energy") - res.corrected) <= 5.0e-13
        @test endswith(log, "\n  Worker threads: 1\n")
        @test read(path, String) == text
        @test sort(readdir(dirname(path))) == ["run.inp", "run.log"]
        # The D3 energy has no basis set and ghosts take no part in it, so it leaves the counterpoise correction as it is and adds the D3 energy of
        # the pair minus those of its fragments to the interaction energy. The bounds are the rounding of sums of energies of a few Ha.
        write(path, "dispersion true\n" * text)
        with = bsse_from_input(path)
        mol = molecule(parse_input(path).input)
        E_d(atoms) = dispersion_energy(d3_parameters(:hf, Float64), Molecule(mol.atoms[atoms]))
        added = E_d(1:4) - E_d(1:2) - E_d(3:4)
        @test added < -1.0e-6
        @test isapprox(with.correction, res.correction; atol = 64 * eps())
        @test isapprox(with.raw - res.raw, added; atol = 64 * eps())
        @test isapprox(with.corrected - res.corrected, added; atol = 64 * eps())
    end
end

# With one method for both layers the two runs of the model system cancel, and the ONIOM energy is that of the molecule.
@testitem "embedding input: one method" setup = [EmbeddingInputs] begin
    using QuantumEngine.Embedding: oniom_from_input, ONIOMResult
    using QuantumEngine.Dispersion: dispersion_energy, d3_parameters
    using QuantumEngine.Input: parse_input, modified
    using QuantumEngine.IO: Logger
    using QuantumEngine.SCF: scf_from_input
    in_file(replace(METHANOL, "high pbe0" => "high hf")) do path
        res = oniom_from_input(path)
        inp = parse_input(path).input
        mol = molecule(inp)
        E = scf_from_input(r -> nothing, modified(d -> nothing, inp), mol, build_basis(mol, inp.basis), Logger(devnull, devnull)).energy
        @test res isa ONIOMResult{Float64}
        # Four runs, each converged to 1e-9 Ha.
        @test abs(res.energy - E) <= 4.0e-9
        log = read(logfile(path), String)
        @test occursin("\nMethod:       ONIOM\n", log) && occursin("\nRun Mode:     SinglePoint\n", log) && occursin("Model Atoms: [1, 2]", log)
        @test occursin("--- ONIOM Energy Components ---", log) && endswith(log, "\n  Worker threads: 1\n")
        @test abs(parse(Float64, match(r"^Final ONIOM Energy:\s+(\S+) Ha$"m, log)[1]) - res.energy) <= 5.0e-13
        @test sort(readdir(dirname(path))) == ["run.inp", "run.log"]
        # With dispersion every layer has the D3 energy of its own atoms, so that of the molecule remains.
        write(path, "dispersion true\n" * read(path, String))
        E_d = dispersion_energy(d3_parameters(:hf, Float64), mol)
        @test E_d < -1.0e-6
        @test isapprox(oniom_from_input(path).energy - res.energy, E_d; atol = 8 * eps(abs(E)))
    end
end

@testitem "embedding input: oniom" tags = [:checks] setup = [EmbeddingInputs] begin
    using QuantumEngine.Correlation: MP2Evaluator
    using QuantumEngine.Embedding: oniom_from_input, oniom_optimize_from_input, ONIOMPartition, ONIOMEvaluator, model_molecule
    using QuantumEngine.Dispersion: dispersion_energy, d3_parameters
    using QuantumEngine.Geometry: OptimizationResult
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Input: parse_input
    using QuantumEngine.SCF: HartreeFock, KohnSham, PackedJK, SCFOptions
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    in_file(METHANOL) do path
        point = oniom_from_input(path)
        mol = molecule(parse_input(path).input)
        o = SCFOptions(energy_tol = 1.0e-9)
        low() = Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = o)
        ev = ONIOMEvaluator(Evaluator(KohnSham(resolve_functional(Val(:pbe0), Float64), PackedJK(); grid = grid_level_spec(1)), "sto-3g"; scf_options = o), low(), low(), ONIOMPartition(mol, [2, 3]))
        E = ev(mol)[1]
        println("embedding input: oniom, input − library $(point.energy - E)")
        # Both sides are three runs, each converged to 1e-9 Ha.
        @test abs(point.energy - E) <= 6.0e-9
        # The model system as a cation of multiplicity 2 beside the neutral molecule.
        write(path, replace(METHANOL, "model_atoms 1 2\n" => "model_atoms 1 2\nmodel_charge 1\nmodel_multiplicity 2\n"))
        cation = ONIOMEvaluator(ev.high, ev.low_model, ev.low_real, ONIOMPartition(mol, [2, 3]; charge = 1, multiplicity = 2))
        @test abs(oniom_from_input(path).energy - cation(mol)[1]) <= 6.0e-9
        # An optimization with an MP2 layer: the evaluator of the input against that of the library at the final geometry.
        write(path, "run_mode opt\n" * replace(METHANOL, "high pbe0" => "high mp2"))
        mp2 = oniom_optimize_from_input(path)
        mp2_layers = ONIOMEvaluator(MP2Evaluator(low()), low(), low(), ONIOMPartition(mol, [2, 3]))
        final = Molecule([Atom(a.symbol, mp2.geometry[:, k]) for (k, a) in enumerate(mol.atoms)])
        println("embedding input: optimization with an MP2 layer, $(mp2.steps) steps, input − library $(mp2.energy - mp2_layers(final)[1])")
        @test mp2.converged
        @test abs(mp2.energy - mp2_layers(final)[1]) <= 6.0e-9
        write(path, "run_mode opt\nguess gwh\ndispersion true\n" * replace(METHANOL, "low hf" => "low uhf"))
        res = oniom_optimize_from_input(path)
        println("embedding input: optimization, $(res.steps) steps, E = $(res.energy)")
        @test res isa OptimizationResult{Float64} && res.converged
        # The final energy is that of the library's layers without dispersion and the D3 energy of each layer with the parameters of its method.
        relaxed = Molecule([Atom(a.symbol, res.geometry[:, k]) for (k, a) in enumerate(mol.atoms)])
        function added(m)
            small = model_molecule(ONIOMPartition(m, [2, 3]), m)
            E_d(name, x) = dispersion_energy(d3_parameters(name, Float64), x)
            return E_d(:pbe0, small) + E_d(:hf, m) - E_d(:hf, small)
        end
        gap = res.energy - ev(relaxed)[1] - added(relaxed)
        println("embedding input: optimization, energy − parts = $(gap), D3 $(added(relaxed))")
        @test abs(added(relaxed)) > 1.0e-6
        @test abs(gap) <= 6.0e-9
        @test res.energy < point.energy + added(mol)
        # The log ends with the components at the final geometry.
        log = read(logfile(path), String)
        total = parse(Float64, match(r"^Final ONIOM Energy:\s+(\S+) Ha$"m, log)[1])
        @test endswith(log, "\n  Worker threads: 1\n✓ Wrote $(joinpath(dirname(path), "run.xyz"))\n")
        @test abs(total - res.energy) <= 5.0e-13
        @test sort(readdir(dirname(path))) == ["run.inp", "run.log", "run.xyz"]
    end
end

# The runs of input files, validated on their own: their SCF, gradient and optimization roots are those of other entry points.
@testitem "TrimCheck: embedding from input" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using QuantumEngine
            include(joinpath(pkgdir(QuantumEngine), "test", "trim_patches.jl"))
            bsse_kw(path, output, nworkers) = QuantumEngine.Embedding.bsse_from_input(path; output, nworkers)
            oniom_kw(path, output, nworkers) = QuantumEngine.Embedding.oniom_from_input(path; output, nworkers)
            optimize_kw(path, output, nworkers) = QuantumEngine.Embedding.oniom_optimize_from_input(path; output, nworkers)
        end,
        bsse_kw(String, String, Int),
        oniom_kw(String, String, Int),
        optimize_kw(String, String, Int),
    )
end
