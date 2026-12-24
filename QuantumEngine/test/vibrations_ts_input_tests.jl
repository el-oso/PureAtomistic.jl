# The transition-state search and the reaction path of input files, on H3 UHF/STO-3G.

@testitem "ts and irc from input: h3" tags = [:checks] setup = [GeometryInput, OracleHarness, H3Band] begin
    using QuantumEngine.Geometry: OptimizationOptions, irc, saddle_point, write_irc_csv, write_irc_xyz
    using QuantumEngine.Input: molecule, parse_input
    using QuantumEngine.Vibrations: hessian, irc_from_input, ts_from_input
    # The same computation twice: only the order of a few sums may differ.
    same(a, b) = axes(a) == axes(b) && all(isapprox.(a, b; rtol = 8 * eps()))
    mktempdir() do dir
        path = write_case(dir, "h3_ts_sto3g")
        res = ts_from_input(path)
        inp = parse_input(path).input
        hev = H3Band.evaluator(inp)
        exact(m) = hessian(hev, m).hessian
        ref = saddle_point(H3Band.evaluator(inp), exact, molecule(inp); options = OptimizationOptions{Float64}(; max_steps = 50))
        @test res.converged && res.steps == ref.steps
        @test same(res.energies, ref.energies) && same(res.geometry, ref.geometry) && same(res.hessian, ref.hessian)
        log = read(joinpath(dir, "h3_ts_sto3g.log"), String)
        steps = OracleHarness.opt_steps(log)
        # The table of the final coordinates, half a unit of its 8 printed decimals.
        @test all(abs.(OracleHarness.final_geometry(log) .- vec(res.geometry) .* QuantumEngine.Units.BOHR_TO_ANGSTROM) .<= 5.01e-9)
        @test occursin("\nRun Mode:     TransitionStateSearch\n", log)
        # The orbital energies, the charges, the spin populations and the dipole moment are those of the result geometry; one unit of the last digit in eV.
        @test table_difference(tables(log), last(tables_at(path, res.geometry))) < 1.5e-4
        @test length(steps) == length(res.energies)
        @test all(i -> abs(steps[i].energy - res.energies[i]) <= 1.0e-10, eachindex(steps))
        @test count(startswith("E = "), readlines(joinpath(dir, "h3_ts_sto3g.xyz"))) == length(steps)

        # The input's constraint holds: the frozen atom stays while the others move.
        start = molecule(inp)
        held = joinpath(dir, "held.inp")
        write(held, "freeze_atom 0\n" * read(path, String))
        rh = ts_from_input(held; hessian = :model, options = OptimizationOptions{Float64}(; max_steps = 2))
        moved = [maximum(abs, rh.geometry[:, a] .- start.atoms[a].position) for a in 1:3]
        @test moved[1] <= 1.0e-7 && maximum(moved) > 1.0e-2

        # The model start runs in a solvent: the first energy is the solvated one of the start.
        wet = joinpath(dir, "wet.inp")
        write(wet, "solvation pcm\nepsilon 4\n" * read(path, String))
        rw = ts_from_input(wet; hessian = :model, options = OptimizationOptions{Float64}(; max_steps = 1))
        @test length(rw.energies) == 2 && all(isfinite, rw.energies)
        @test 1.0e-6 < abs(first(rw.energies) - first(res.energies)) < 1.0e-2
        wetpath = joinpath(dir, "wetpath.inp")
        write(wetpath, "solvation pcm\nepsilon 4\n" * replace(read(write_case(dir, "h3_irc_sto3g"), String), "run irc\n" => "run irc\nirc_points 1\n"))
        @test length(irc_from_input(wetpath; hessian = :model).energies) == 3

        # The settings of the input reach `irc`: three points of 0.05 on the forward branch.
        text = replace(read(write_case(dir, "h3_irc_sto3g"), String), "run irc\n" => "run irc\nirc_step 0.05\nirc_points 3\nirc_direction forward\n")
        ipath = joinpath(dir, "path.inp")
        write(ipath, text)
        r = irc_from_input(ipath)
        mol = molecule(parse_input(ipath).input)
        rref = irc(H3Band.evaluator(inp), exact, mol; step = 0.05, max_points = 3, direction = :forward, branch_evaluator = () -> H3Band.evaluator(inp))
        @test length(r.s) == 4 && r.ts_index == 1 && r.reasons == (:none, :max_points)
        @test same(r.s, rref.s) && same(r.energies, rref.energies) && all(k -> same(r.geometries[k], rref.geometries[k]), eachindex(r.geometries, rref.geometries))
        # The log: the heading, one line for each point, the energy of the transition state and the names of the files.
        log = readlines(joinpath(dir, "path.log"))
        points = [m for m in match.(r"^IRC forward  +(\d+): s = +(\S+) E = +(\S+)$", log) if !isnothing(m)]
        @test "║  INTRINSIC REACTION COORDINATE (IRC)  ║" in log && "Step size (mass-weighted): 0.0500 amu^1/2 Bohr" in log && "Direction:                Forward" in log && "Run Mode:     IRC" in log && [parse(Int, m[1]) for m in points] == 1:3
        @test all(k -> abs(parse(Float64, points[k][2]) - r.s[k + 1]) <= 1.0e-4 && abs(parse(Float64, points[k][3]) - r.energies[k + 1]) <= 1.0e-10, 1:3)
        @test OracleHarness.total_energy(join(log, '\n')) ≈ r.energies[1] atol = 1.0e-12
        @test last(log, 2) == "✓ Wrote " .* [joinpath(dir, "path_irc_path.xyz"), joinpath(dir, "path_irc_profile.csv")]
        @test read(joinpath(dir, "path_irc_path.xyz"), String) == sprint(write_irc_xyz, r, mol)
        @test read(joinpath(dir, "path_irc_profile.csv"), String) == sprint(write_irc_csv, r)
    end
end

@testitem "ts and irc from input: refusals" begin
    using QuantumEngine.Vibrations: irc_from_input, ts_from_input
    mktempdir() do dir
        file(name, text) = (p = joinpath(dir, name); write(p, text); p)
        body = "multiplicity 2\nbasis sto-3g\nmethod uhf\ngeometry bohr\nH 0 0 0\nH 0 0 1.73\nH 0 0 3.46\nend\n"
        ts, path = file("ts.inp", "run ts\n" * body), file("path.inp", "run irc\n" * body)
        @test_throws "vibrations: ts_from_input needs an input with `run ts`" ts_from_input(path)
        @test_throws "vibrations: irc_from_input needs an input with `run irc`" irc_from_input(ts)
        @test_throws "vibrations: irc_from_input takes no constraints, got 1" irc_from_input(file("held.inp", "run irc\nfreeze_atom 0\n" * body))
        # No exact Hessian with smeared occupations: refused before any output is opened.
        @test_throws "the Hessian needs whole occupations" ts_from_input(file("smeared.inp", "run ts\nsmearing 1000\n" * body))
        @test_throws "the Hessian needs whole occupations" irc_from_input(file("smearedpath.inp", "run irc\nsmearing 1000\n" * body))
        # A misspelled `hessian` leaves the files of an earlier run alone.
        log = file("ts.log", "earlier run\n")
        @test_throws "vibrations: hessian must be :exact or :model, got :lindh" ts_from_input(ts; hessian = :lindh)
        @test_throws "vibrations: hessian must be :exact or :model, got :lindh" irc_from_input(path; hessian = :lindh)
        @test read(log, String) == "earlier run\n"
        # An output that is the input file.
        @test_throws "would overwrite the input file" ts_from_input(ts; output = ts)
        mol = file("a_irc_path.xyz", "3\nh3\nH 0 0 0\nH 0 0 1\nH 0 0 2\n")
        @test_throws "would overwrite the input file" irc_from_input(mol; output = joinpath(dir, "a.log"))
        @test sort(readdir(dir)) == ["a_irc_path.xyz", "held.inp", "path.inp", "smeared.inp", "smearedpath.inp", "ts.inp", "ts.log"]
    end
end
