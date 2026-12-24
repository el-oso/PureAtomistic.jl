# The geometry runs of input files against the oracle's captures: the optimizations of H2 and of water
# with PBE/6-31G, the files they write, and the nudged elastic band of H3.

@testmodule GeometryInput begin
    using QuantumEngine
    using QuantumEngine: Geometry, Gradients
    using QuantumEngine.Input: molecule, parse_input
    using QuantumEngine.IO: Logger
    using QuantumEngine.Units: BOHR_TO_ANGSTROM
    using TOML

    export write_case, band_file, captured_band, printed_digits, table_difference, tables, tables_at, open_shell_differences

    const ORACLE = joinpath(pkgdir(QuantumEngine), "test", "oracle")

    "Write the input of the oracle capture `case` to `dir` and return its path."
    function write_case(dir, case, extra = "")
        path = joinpath(dir, case * ".inp")
        write(path, TOML.parsefile(joinpath(ORACLE, "references.toml"))["case"][case]["input"] * extra)
        return path
    end

    "The energies (Ha) and `3 × natom` positions (bohr) of the frames of the xyz file `path`, whose comments end in `E=<energy>`."
    function band_file(path)
        lines = readlines(path)
        n = parse(Int, lines[1])
        nf = length(lines) ÷ (n + 2)
        E = [parse(Float64, match(r"E=(\S+)", lines[(k - 1) * (n + 2) + 2]).captures[1]) for k in 1:nf]
        X = [
            [parse(Float64, split(lines[(k - 1) * (n + 2) + 2 + i])[1 + c]) / BOHR_TO_ANGSTROM for c in 1:3, i in 1:n]
                for k in 1:nf
        ]
        return E, X
    end

    captured_band() = band_file(joinpath(ORACLE, "captured", "h3_neb_sto3g.neb.xyz"))

    # The lines with every number replaced by `#`, the spaces before it included.
    shape(line) = replace(line, r" *-?\d+\.\d+" => "#")
    numbers(lines) = [parse(Float64, m.match) for line in lines for m in eachmatch(r"-?\d+\.\d+", line)]

    "The largest difference between the numbers of `ours` and `theirs`, two tables whose lines agree in everything else; `Inf` when they do not."
    table_difference(ours, theirs) = shape.(ours) == shape.(theirs) ? maximum(abs, numbers(ours) - numbers(theirs)) : Inf

    "The lines of `log` from the last `Final Coordinates` to the dipole moment, without the table of Blöchl's charges, which only the oracle prints."
    function tables(log)
        lines = split(log, '\n')
        first, last = findlast(==("Final Coordinates (Bohr/Angstrom)"), lines), findlast(startswith("  Total:  "), lines)
        out = lines[first:last]
        bloechl = findfirst(==("BLOECHL LOCALIZED CHARGES"), out)
        return isnothing(bloechl) ? out : [out[1:(bloechl - 1)]; out[findfirst(==("DIPOLE MOMENT"), out):end]]
    end

    "The energy (Ha) and the `tables` of one self-consistent field of the input `path` with its atoms at `X`, `3 × natom` in bohr."
    function tables_at(path, X)
        inp = parse_input(path).input
        mol = Geometry._with_positions(molecule(inp), X)
        ev = Geometry._with_input_evaluator(make -> make(), inp, 1, 512_000_000, inp.multiplicity > 1 ? Geometry.NEB_NEWTON_BELOW : 0.0)
        E, _ = ev(mol)
        return E, tables(sprint(log -> Gradients.log_final_point(Logger(devnull, log), ev, E, mol, inp, String[], 1)))
    end

    # The numbers in the columns `columns` of the table under the heading `title`.
    function columns(lines, title, columns)
        rows = lines[(findnext(startswith("  ─"), lines, findfirst(==(title), lines)) + 1):end]
        return [parse(Float64, split(row)[c]) for row in rows[1:(findfirst(isempty, rows) - 1)] for c in columns]
    end

    "The largest differences between the orbital energies (Ha), the charges and the spin populations of two `tables` of an open shell. The oracle's one table of orbitals is compared with that of α."
    open_shell_differences(ours, theirs) = map((("ORBITAL ENERGIES", 2:2), ("POPULATION ANALYSIS (Atomic Charges)", 3:4), ("ATOMIC SPIN POPULATION (UHF Mulliken)", 3:3))) do (title, c)
        maximum(abs, columns(ours, title, c) - columns(theirs, title, c))
    end

    "The `|grad|` of each `[OPT]` line of `log` as the printed text, `1.411e-1`."
    printed_digits(log) = [m.captures[1] for m in eachmatch(r"\|grad\| = (\S+)", log)]
end

@testitem "h2 opt: oracle" setup = [GeometryInput, OracleHarness] begin
    using QuantumEngine.Geometry: optimize_from_input, CartesianBFGS, OptimizationOptions
    mktempdir() do dir
        path = write_case(dir, "h2_opt")
        res = optimize_from_input(path; optimizer = CartesianBFGS(), options = OptimizationOptions{Float64}(; require_all = false))
        cap = OracleHarness.opt_steps(read(OracleHarness.captured("h2_opt.log"), String))
        # The oracle's algorithm at its own criteria takes its 5 steps.
        @test res.converged
        @test res.steps == length(cap) == 5
        @test res.evaluations == 5
        tol = OracleHarness.tolerance("h2_opt", "opt_energy")
        @test all(i -> abs(res.energies[i] - cap[i].energy) <= tol, 1:5)
        # The printed norms are the oracle's, digit for digit.
        log = read(joinpath(dir, "h2_opt.log"), String)
        oracle_log = read(OracleHarness.captured("h2_opt.log"), String)
        @test printed_digits(log) == printed_digits(oracle_log)
        # The final bond length and energy.
        r = res.geometry[3, 2] - res.geometry[3, 1]
        @test abs(r - 1.34601076) * QuantumEngine.Units.BOHR_TO_ANGSTROM <= 1.0e-4 # the geometry.angstrom row
        @test abs(res.energy - OracleHarness.reference("h2_opt", "opt_energy")) <= tol
    end
end

@testitem "water pbe opt: oracle path" tags = [:checks] setup = [GeometryInput, OracleHarness] begin
    using QuantumEngine.Geometry: optimize_from_input, CartesianBFGS, RICOptimizer, OptimizationOptions
    case = "water_pbe_631g_opt_1e10"
    cap = OracleHarness.opt_steps(read(OracleHarness.captured(case * ".log"), String))
    etol = OracleHarness.tolerance(case, "opt_energy")
    gtol = OracleHarness.tolerance(case, "opt_first_gnorm")
    xtol = OracleHarness.tolerance(case, "opt_geometry")
    ref_geometry = OracleHarness.reference_vector(case, "opt_geometry")
    mktempdir() do dir
        path = write_case(dir, case)
        oracle_criteria = OptimizationOptions{Float64}(; require_all = false)
        # The oracle's optimizer at its criteria: its 4 steps, the energy and gradient norm of each, the final
        # geometry and energy.
        res = optimize_from_input(path; optimizer = CartesianBFGS(), options = oracle_criteria)
        @test res.converged && res.steps == length(cap) == 4 && res.evaluations == 4
        @test all(i -> abs(res.energies[i] - cap[i].energy) <= etol, 1:4)
        @test all(i -> abs(res.gnorms[i] - cap[i].gnorm) <= gtol, 1:4)
        final = [res.geometry[k, a] for a in 1:3 for k in 1:3] .* QuantumEngine.Units.BOHR_TO_ANGSTROM
        @test maximum(abs, final .- ref_geometry) <= xtol
        @test abs(res.energy - OracleHarness.reference(case, "total_energy")) <= etol
        # The redundant-internal optimizer at the same criteria reaches the same minimum.
        ric = optimize_from_input(path; optimizer = RICOptimizer{Float64}(), options = oracle_criteria)
        @test ric.converged
        @test abs(ric.energy - OracleHarness.reference(case, "total_energy")) <= etol
    end
end

@testitem "water pbe opt: default criteria" tags = [:checks] setup = [GeometryInput, OracleHarness] begin
    using QuantumEngine.Geometry: optimize_from_input, CartesianBFGS, RICOptimizer
    case = "water_pbe_631g_opt_1e10"
    etol = OracleHarness.tolerance(case, "opt_energy")
    ref = OracleHarness.reference(case, "total_energy")
    X = reshape(OracleHarness.reference_vector(case, "opt_geometry") ./ QuantumEngine.Units.BOHR_TO_ANGSTROM, 3, 3)
    u, v = X[:, 2] - X[:, 1], X[:, 3] - X[:, 1]
    oh = sqrt(sum(abs2, u))
    hoh = acosd(sum(u .* v) / sqrt(sum(abs2, u) * sum(abs2, v)))
    mktempdir() do dir
        path = write_case(dir, case)
        for opt in (RICOptimizer{Float64}(), CartesianBFGS())
            res = optimize_from_input(path; optimizer = opt)
            # QuantumEngine's criteria need the gradient, step and energy tests together: a minimum at or below
            # the oracle-path energy, within the energy parity row.
            @test res.converged
            @test res.energy <= ref + etol
            a, b = res.geometry[:, 2] - res.geometry[:, 1], res.geometry[:, 3] - res.geometry[:, 1]
            # The converged geometry against the oracle's, which stopped at |grad| 3.3e-4: O-H within 7e-4 bohr and
            # H-O-H within 0.07 degrees (measured 6.2e-4 bohr and 0.063 degrees), pins of the two optimizers.
            @test abs(sqrt(sum(abs2, a)) - oh) <= 7.0e-4 && abs(sqrt(sum(abs2, b)) - oh) <= 7.0e-4
            @test abs(acosd(sum(a .* b) / sqrt(sum(abs2, a) * sum(abs2, b))) - hoh) <= 0.07
        end
    end
end

@testitem "optimize from input: files" setup = [GeometryInput, OracleHarness] begin
    using QuantumEngine: NotImplemented
    using QuantumEngine.Geometry: optimize_from_input, neb_from_input
    mktempdir() do dir
        path = write_case(dir, "h2_opt")
        # The lines of the precompile workload, run in this process so that they are tested and counted.
        @test isnothing(mktempdir(QuantumEngine._precompile_workload))
        res = optimize_from_input(path)
        # The log holds one oracle-format line per step; its step numbers, energies and gradient norms are parsed back and compared.
        log = read(joinpath(dir, "h2_opt.log"), String)
        steps = OracleHarness.opt_steps(log)
        @test [s.step for s in steps] == collect(1:(res.steps))
        @test all(i -> abs(steps[i].energy - res.energies[i]) <= 1.0e-10, eachindex(steps))
        @test all(i -> abs(steps[i].gnorm - res.gnorms[i]) <= 1.0e-3 * res.gnorms[i], eachindex(steps))
        # After the energy the oracle's table of the final coordinates, whose lines above the atoms are the oracle's; half a unit of the 8 printed decimals.
        final(text) = (l = split(text, '\n'); i = findlast(startswith("  Total Energy:"), l); l[(i + 1):(i + 7)])
        @test final(log) == final(read(OracleHarness.captured("h2_opt.log"), String))
        @test all(abs.(OracleHarness.final_geometry(log) .- vec(res.geometry) .* QuantumEngine.Units.BOHR_TO_ANGSTROM) .<= 5.01e-9)
        # The tables are those of the result geometry, and at the oracle's final geometry they are the oracle's.
        oracle = read(OracleHarness.captured("h2_opt.log"), String)
        captured = reshape(OracleHarness.final_geometry(oracle), 3, :) ./ QuantumEngine.Units.BOHR_TO_ANGSTROM
        # One unit of the last digit of an energy in eV.
        @test table_difference(tables(log), last(tables_at(path, res.geometry))) < 1.5e-4
        @test table_difference(last(tables_at(path, captured)), tables(oracle)) < 1.5e-4
        # The trajectory has one frame per step, the last at the result geometry.
        lines = readlines(joinpath(dir, "h2_opt.xyz"))
        @test length(lines) == 4 * res.steps
        @test all(k -> lines[4 * (k - 1) + 1] == "2" && startswith(lines[4 * (k - 1) + 2], "E = "), 1:(res.steps))
        z = parse(Float64, split(lines[end])[4]) / QuantumEngine.Units.BOHR_TO_ANGSTROM
        @test z ≈ res.geometry[3, 2] atol = 1.0e-12
        # `output` names the log, and the other files take its base name.
        other = joinpath(dir, "run.out")
        optimize_from_input(path; output = other)
        @test isfile(other) && isfile(joinpath(dir, "run.xyz"))
        # A bond held at its start value by the input's constraint stays there.
        held = write_case(dir, "h2_freeze_bond_opt")
        r = optimize_from_input(held; output = joinpath(dir, "held.log"))
        @test abs(r.geometry[3, 2] - r.geometry[3, 1] - 1.6) <= 1.0e-8
        # Errors: an input the gradient does not differentiate and a band without a product.
        write(joinpath(dir, "bws2.inp"), replace(read(path, String), "method rhf" => "method bws2"))
        @test_throws NotImplemented optimize_from_input(joinpath(dir, "bws2.inp"))
        @test_throws "geometry: neb_from_input needs a product_geometry block" neb_from_input(path)
        @test_throws "geometry: nworkers must be at least 1" optimize_from_input(path; nworkers = 0)
    end
    # No file of a run replaces its input.
    mktempdir() do dir
        # A molecule file is an input; the trajectory has the log's name with the extension `.xyz`.
        path, text = joinpath(dir, "m.xyz"), "2\nh2\nH 0 0 0\nH 0 0 0.8\n"
        write(path, text)
        inp = joinpath(dir, "a.inp")
        input = "basis sto-3g\nmethod rhf\ngeometry\nH 0 0 0\nH 0 0 0.8\nend\n"
        write(inp, input)
        link = joinpath(dir, "link.log")
        symlink(inp, link)
        @test_throws "would overwrite the input file" optimize_from_input(path)
        @test_throws "would overwrite the input file" optimize_from_input(inp; output = inp)
        @test_throws "would overwrite the input file" optimize_from_input(inp; output = link)
        @test_throws "would overwrite the input file" cd(() -> optimize_from_input(inp; output = joinpath(".", "a.inp")), dir)
        @test read(path, String) == text && read(inp, String) == input
        @test sort(readdir(dir)) == ["a.inp", "link.log", "m.xyz"]
    end
end

# Every job of an input file but the energy and the gradient takes its evaluator from `_with_input_evaluator`: it runs the reference and
# starts from the guess that `scf_from_input` takes for the same input, or refuses it. No SCF runs here.
@testitem "jobs from input: reference and guess" begin
    using QuantumEngine.Geometry: Geometry
    using QuantumEngine.Gradients: Gradients
    using QuantumEngine.Input: molecule, parse_inp
    using QuantumEngine.SCF: CORE_GUESS, DEFAULT_GUESS, DENSITY_GUESS, GWH_GUESS, SAD_GUESS, CoreGuess, DefaultGuess, DensityGuess, GWHGuess, SADGuess, StartGuess,
        RestrictedReference, UnrestrictedReference, _start_guess
    input(method, more = "") = parse_inp("basis sto-3g\nmethod $(method)\n$(more)geometry bohr\nH 0 0 0\nH 0 0 1.4\nend\n"; source = "h2.inp").input
    evaluator(inp) = Geometry._with_input_evaluator(make -> make(), inp, 1, 512_000_000, 0.0)
    for (method, unrestricted) in (("hf", false), ("rhf", false), ("uhf", true), ("lda", false))
        inp = input(method)
        ev = evaluator(inp)
        @test Gradients._runs_unrestricted(ev, molecule(inp)) == unrestricted
        @test Gradients._first_guess(ev, RestrictedReference()).kind == DEFAULT_GUESS
    end
    for (word, kind) in (("core", CORE_GUESS), ("gwh", GWH_GUESS), ("sad", SAD_GUESS))
        ev = evaluator(input("uhf", "guess $(word)\n"))
        @test Gradients._first_guess(ev, UnrestrictedReference()).kind == kind
    end
    g = Gradients._first_guess(evaluator(input("uhf", "guess sad\nguess_charges 1 -1\nguess_spins 0 0\n")), UnrestrictedReference())
    @test g.charges == [1, -1] && g.spins == [0, 0]
    # Every guess becomes a `StartGuess` of the reference's spin channels in the element type of the run.
    for (guess, kind) in ((DefaultGuess(), DEFAULT_GUESS), (GWHGuess(), GWH_GUESS), (CoreGuess(), CORE_GUESS), (SADGuess([0, 0], [0, 0]), SAD_GUESS))
        start = _start_guess(guess, UnrestrictedReference(), Float32)
        @test start isa StartGuess{2, Float32} && start.kind == kind
        @test _start_guess(start, UnrestrictedReference(), Float32) === start
        @test_throws "scf: a StartGuess of element type Float32 for a run in Float64" _start_guess(start, UnrestrictedReference(), Float64)
    end
    density = DensityGuess((ones(2, 2),), (ones(2, 2),), ([2.0, 0.0],))
    same = _start_guess(density, RestrictedReference(), Float64)
    @test same.kind == DENSITY_GUESS && only(same.density) === density
    converted = only(_start_guess(density, RestrictedReference(), Float32).density)
    @test converted isa DensityGuess{1, Float32} && all(isone, converted.P[1]) && all(isapprox.(converted.occ[1], [2, 0]; rtol = 8 * eps(Float32)))
    for method in ("hf", "mp2")
        inp = input(method, "checkpoint a.qchk\nload_checkpoint true\n")
        run = method == "hf" ? evaluator : i -> Geometry._with_mp2_evaluator(make -> make(), i, 1, 512_000_000)
        @test_throws "only the energy and the gradient of an input file start from a checkpoint" run(inp)
    end
end

@testitem "neb from input" setup = [GeometryInput, OracleHarness] begin
    using QuantumEngine.Geometry: Geometry, NEBResult, neb_from_input
    using QuantumEngine.Input: molecule, parse_input
    using QuantumEngine.IO: Logger
    mktempdir() do dir
        path = write_case(dir, "h3_neb_sto3g")
        res = neb_from_input(path)
        E, X = captured_band()
        # The oracle's 30 fixed steps from the same band (`geometry_neb_tests.jl`, "neb: oracle", has the measured
        # margins: 4.45e-5 Ha, 2.14e-4 Å).
        @test res.steps == 30 && !res.converged && res.climbing == 3
        @test maximum(abs, res.energies .- E) < 5.0e-5
        @test maximum(maximum(abs, res.images[k] .- X[k]) for k in eachindex(X)) * QuantumEngine.Units.BOHR_TO_ANGSTROM < 2.5e-4
        # The file holds the final band, one frame per image with the oracle's comment.
        file = joinpath(dir, "h3_neb_sto3g.neb.xyz")
        Ef, Xf = band_file(file)
        @test occursin(r"^NEB Image E=-1\.\d{8}$", readlines(file)[2])
        @test Ef ≈ round.(res.energies; digits = 8) atol = 1.0e-12
        @test Xf ≈ res.images atol = 1.0e-12
        # The log: the heading, one line for each step, the energy of the highest image and the name of the band file.
        log = readlines(joinpath(dir, "h3_neb_sto3g.log"))
        steps = [m for m in match.(r"^NEB step +(\d+): E_max = +(\S+) \|F\|_max = (\S+)$", log) if !isnothing(m)]
        @test "║  NUDGED ELASTIC BAND (NEB)  ║" in log && [parse(Int, m[1]) for m in steps] == 1:30
        # The highest energy of the start band, which the oracle prints for its first step.
        @test parse(Float64, steps[1][2]) ≈ -1.4562511569943606 atol = 1.0e-6
        @test OracleHarness.total_energy(join(log, '\n')) ≈ maximum(res.energies) atol = 1.0e-12
        @test last(log, 2) == ["  Worker threads: 1", "✓ Wrote $file"] && "Run Mode:     NudgedElasticBand" in log
        # The profile of the band, the barrier and the tables of the highest image.
        oracle = readlines(OracleHarness.captured("h3_neb_sto3g.log"))
        profile(lines) = lines[findfirst(==("Final NEB Energy Profile"), lines):findfirst(contains("FINAL RESULTS"), lines)]
        # The bound of the energies above in eV, and one unit of the last digit.
        @test table_difference(profile(log), profile(oracle)) < 5.0e-5 * QuantumEngine.Units.HARTREE_TO_EV + 1.5e-4
        # The tables are those of the highest image, and at the oracle's final geometry, here and in the search from this band, they are the oracle's.
        # The bounds are above the measured differences: 1.0e-4 between the two runs here; for the band 2.3e-4 Ha, 2.1e-5 and 1.5e-3, for the search 6.0e-6 Ha, 1.1e-5 and 6.2e-5.
        # The oracle's field of the band is not converged (docs/src/parity.md, "The command line against the oracle").
        @test table_difference(tables(join(log, '\n')), last(tables_at(path, res.images[res.climbing]))) < 2.0e-4
        for (input, text, bounds) in (
                (path, join(oracle, '\n'), (3.0e-4, 3.0e-5, 2.0e-3)), (write_case(dir, "h3_ts_sto3g"), read(OracleHarness.captured("h3_ts_sto3g.log"), String), (1.0e-5, 2.0e-5, 1.0e-4)),
            )
            captured = reshape(OracleHarness.final_geometry(text), 3, :) ./ QuantumEngine.Units.BOHR_TO_ANGSTROM
            E, ours = tables_at(input, captured)
            # The oracle's energy is above the converged one: 4.3e-7 Ha for the band and 7.3e-10 Ha for the search. The lower bound is for the 8 decimals of its positions.
            @test -1.0e-8 < OracleHarness.total_energy(text) - E < 1.0e-6
            @test all(open_shell_differences(ours, tables(text)) .< bounds)
        end
        # An end point that is the highest image has its coordinates and no other table.
        inp = parse_input(path).input
        falling = NEBResult{Float64}(res.images, reverse(sort(res.energies)), 1, false, 30)
        text = sprint(log -> Geometry._log_band_end(Logger(devnull, log), Geometry.Evaluator[], falling, molecule(inp), inp, "a.neb.xyz", 1))
        @test occursin("║  Barrier:   0.000000 Ha (  0.0000 eV)  ║", text) && occursin("SADDLE POINT ANALYSIS (IMAGE 0)", text)
        @test occursin("The highest image is an end point of the band", text) && !occursin("ORBITAL ENERGIES", text)
        @test OracleHarness.final_geometry(text) ≈ vec(res.images[1]) .* QuantumEngine.Units.BOHR_TO_ANGSTROM atol = 1.0e-7
    end
end
