# The excited states of an input file: the tables against the captured logs, the runs with their files, and the errors.

# The captured tables, written again from the states they describe. Each state has the energy that its printed columns allow: the
# center of the interval in which the Hartree, eV and nm columns round to what is printed.
@testitem "tddft tables: oracle bytes" begin
    using QuantumEngine.Response: Excitation, NTOResult, write_uv_table, write_nto_table, write_spin_flip_table, UV_EV_NM, ROTATORY_CGS
    using QuantumEngine.Units: HARTREE_TO_EV, BOHR_TO_ANGSTROM
    using StaticArrays: SVector
    captured(name) = split(read(joinpath(pkgdir(QuantumEngine), "test", "oracle", "captured", name), String), '\n')
    table(lines, title, n) = (i = findfirst(l -> occursin(title, l), lines) - 1; lines[i:(i + n - 1)])
    written(f, args...) = split(rstrip(sprint(f, args...), '\n'), '\n')[2:end]
    numbers(l) = parse.(Float64, strip.(split(strip(l, ['║', ' ']), '│')))
    z = zero(SVector{3, Float64})
    lines = captured("water_tda_lda_sto3g.log")

    absorption = table(lines, "ELECTRONIC EXCITATION & CIRCULAR", 16)
    states = map(numbers.(absorption[6:15])) do (_, E, eV, nm, f, R)
        lo = max(E - 5.0e-7, (eV - 5.0e-5) / HARTREE_TO_EV, UV_EV_NM / (nm + 0.05) / HARTREE_TO_EV)
        hi = min(E + 5.0e-7, (eV + 5.0e-5) / HARTREE_TO_EV, UV_EV_NM / (nm - 0.05) / HARTREE_TO_EV)
        @test lo < hi
        Excitation{Float64, 1}((lo + hi) / 2, (ones(1, 1),), nothing, f, R / ROTATORY_CGS, z, :singlet)
    end
    @test written(write_uv_table, states) == absorption

    orbitals = table(lines, "NATURAL TRANSITION ORBITAL (NTO) ANALYSIS", 20)
    results = map(orbitals[10:19]) do l
        w = [parse(Float64, m[1]) / 100 for m in eachmatch(r"\(([0-9.]+)%\)", l)]
        ratio, distance = parse.(Float64, match(r"%\) +([0-9.]+) +([0-9.]+)", l).captures)
        overlap = occursin("Localized", l) ? 0.6 : 0.3
        NTOResult{Float64, 1}((w,), (zeros(0),), (zeros(0, 0),), (zeros(0, 0),), ratio, 1, z, z, distance / BOHR_TO_ANGSTROM, overlap)
    end
    @test written(write_nto_table, states, results, 5, 2) == orbitals
    @test_throws "response: 10 states and 1 sets of transition orbitals do not match" write_nto_table(IOBuffer(), states, results[1:1], 5, 2)

    flip_table = table(captured("o2_sf_631g.log"), "SPIN-FLIP TD-DFT (SF-TDDFT) STATES", 16)
    file = captured("o2_sf_631g.sf_states.csv")
    rows = [parse.(Float64, split(l, ',')) for l in file[2:11]]
    flips = [Excitation{Float64, 2}(r[2] / HARTREE_TO_EV, (ones(1, 1), zeros(0, 0)), nothing, 0.0, 0.0, z, :spin_flip) for r in rows]
    s2 = [r[4] for r in rows]
    @test written(write_spin_flip_table, flips, s2) == flip_table
    @test sprint(QuantumEngine.Response._write_spin_flip_csv, flips, s2) == join(file, '\n')
    @test_throws "response: 10 states and 9 values of ⟨S²⟩ do not match" write_spin_flip_table(IOBuffer(), flips, s2[1:9])

    # The captured rotatory strengths are zero, so a state with one shows its unit and sign, in the table and in the files.
    chiral = [Excitation{Float64, 1}(UV_EV_NM / 400 / HARTREE_TO_EV, (ones(1, 1),), nothing, 0.5, R, z, :singlet) for R in (-1.0e-3, 2.0e-3)]
    @test occursin(" -64.6", split(sprint(write_uv_table, chiral), '\n')[7])
    @test ROTATORY_CGS ≈ 6.46e4 rtol = 1.0e-3
    mktempdir() do dir
        QuantumEngine.Response._write_spectra(joinpath(dir, "x"), chiral)
        rows(name) = [parse.(Float64, split(l, ',')) for l in readlines(joinpath(dir, name))[2:end]]
        @test last.(rows("x.ecd_peaks.csv")) ≈ [-1.0e-3, 2.0e-3] .* ROTATORY_CGS atol = 1.0e-8
        for (kind, sum_of_lines) in (("uv", 1.0), ("ecd", 1.0e-3 * ROTATORY_CGS))
            @test readline(joinpath(dir, "x.$(kind)_peaks.csv")) == readline(joinpath(pkgdir(QuantumEngine), "test", "oracle", "captured", "water_tda_lda_sto3g.$(kind)_peaks.csv"))
            @test readline(joinpath(dir, "x.$(kind)_curve.csv")) == readline(joinpath(pkgdir(QuantumEngine), "test", "oracle", "captured", "water_tda_lda_sto3g.$(kind)_curve.csv"))
            curve = rows("x.$(kind)_curve.csv")
            @test first.(curve) == 200.0:1.0:800.0
            # A normalized Gaussian of 15 nm at 400 nm.
            @test curve[201][2] ≈ sum_of_lines / (15 * sqrt(2π)) atol = 1.0e-8
        end
    end
    label = QuantumEngine.Response._transition_label
    @test occursin("Collective", label(1.86, 0.0, 1.0)) && occursin("Charge-Transfer", label(1.85, 2.51, 1.0)) && occursin("Charge-Transfer", label(1.0, 0.0, 0.14))
    @test occursin("Localized", label(1.0, 1.19, 0.46)) && occursin("Semi-Local", label(1.0, 1.2, 0.46)) && occursin("Semi-Local", label(1.0, 0.0, 0.45))
end

# Two of the three states of H2/6-31G against a direct call, the files, and the refusals, which come before a file is written.
@testitem "tddft from input: h2" setup = [TDARef] begin
    using QuantumEngine.Response: tddft_from_input
    text = "run tddft\nnum_tddft_states 2\ntddft_triplets true\nscf_convergence 1e-10\ngeometry bohr\nH 0 0 -0.7\nH 0 0 0.7\nend\nbasis 6-31g\nmethod hf\n"
    mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        write(path, text)
        r = tddft_from_input(path)
        names = ["h2.ecd_curve.csv", "h2.ecd_peaks.csv", "h2.inp", "h2.log", "h2.uv_curve.csv", "h2.uv_peaks.csv"]
        @test sort(readdir(dir)) == names
        run = converged(Molecule([Atom("H", [0.0, 0.0, -0.7]), Atom("H", [0.0, 0.0, 0.7])]); basis = "6-31g")
        singlets, triplets = states(run; nstates = 2), states(run; nstates = 2, triplets = true)
        @test r.energy ≈ run[1].energy atol = 1.0e-9
        @test r.excitation_energies ≈ [e.energy for e in singlets] atol = 1.0e-6
        @test r.oscillator_strengths ≈ [e.oscillator_strength for e in singlets] atol = 1.0e-5
        @test r.triplet_energies ≈ [e.energy for e in triplets] atol = 1.0e-6
        @test isempty(r.spin_squares)
        log = read(joinpath(dir, "h2.log"), String)
        @test occursin("\nRun Mode:     TDDFT\n", log) && occursin("Molecular Orbitals: 1 Occ, 3 Virt (3 Canonical Pairs) | 2 Excited States", log)
        @test count("Ground State Energy:", log) == 1 && count("ELECTRONIC EXCITATION & CIRCULAR DICHROISM", log) == 2 && occursin("Triplet states:", log)
        @test abs(parse(Float64, match(r"^  Total Energy: +(\S+) Hartree$"m, log)[1]) - r.energy) <= 1.0e-10
        @test endswith(log, "  Worker threads: 1\n" * join("✓ Wrote $(joinpath(dir, "h2.$name.csv"))\n" for name in ("uv_peaks", "uv_curve", "ecd_peaks", "ecd_curve")))
        peaks = readlines(joinpath(dir, "h2.uv_peaks.csv"))
        @test length(peaks) == 3
        @test parse(Float64, split(peaks[2], ',')[2]) ≈ r.oscillator_strengths[1] atol = 5.0e-9
        # The kernel of a functional that the input names lowers the first singlet and the first triplet, which lie in this order; the values are those of
        # "tddft from input: kohn-sham".
        write(path, replace(text, "method hf" => "method pbe"))
        k = tddft_from_input(path)
        @test k.triplet_energies[1] < k.excitation_energies[1] < r.excitation_energies[1]
        # Everything below is refused before a file is written.
        foreach(n -> rm(joinpath(dir, n)), setdiff(names, ["h2.inp"]))
        for (from, to, err) in (
                ("run tddft", "run tddft\ncompute_soc true", "spin-orbit couplings of compute_soc are not built"),
                ("run tddft", "run tddft\ndispersion true", "excited states with a dispersion correction are not built"),
                ("method hf", "method mp2", "only the gradient and the geometry optimization take method mp2"),
                ("method hf", "method b2plyp", "only the gradient and the geometry optimization take method b2plyp"),
                ("tddft_triplets true", "tddft_method spin_flip", "spin flip starts from an unrestricted reference of high spin"),
                ("tddft_triplets true", "tddft_triplets true\ntddft_method spin_flip\nmultiplicity 3", "tddft_triplets has no meaning for spin flip"),
                ("method hf", "method uhf", "tddft_triplets needs a restricted reference"),
                ("num_tddft_states 2", "num_tddft_states 0", "num_tddft_states must be at least 1"),
                ("run tddft", "run freq", "tddft_from_input runs the mode tddft"),
            )
            write(path, replace(text, from => to))
            @test_throws err tddft_from_input(path)
            @test readdir(dir) == ["h2.inp"]
        end
        write(path, text)
        @test_throws "would overwrite the input file" tddft_from_input(path; output = path)
        @test read(path, String) == text
    end
end

# The other methods, references and paths an input can name, each against a direct call; a run that fails after its self-consistent field leaves the files of
# an earlier one; and an atom without virtual orbitals.
@testitem "tddft from input: methods" tags = [:checks] setup = [Fixtures, TDARef] begin
    using QuantumEngine.Response: tddft_from_input, spin_square
    using QuantumEngine.Integrals: overlap
    using QuantumEngine.Errors: NumericalError
    using QuantumEngine.SCF: UnrestrictedReference
    using QuantumEngine.Units: HARTREE_TO_EV
    xyz(mol) = join([join((a.symbol, a.position...), ' ') for a in mol.atoms], '\n')
    input(mol, settings; basis = "sto-3g") =
        "run tddft\nscf_convergence 1e-10\ncharge $(mol.charge)\nmultiplicity $(mol.multiplicity)\n$(settings)\ngeometry bohr\n$(xyz(mol))\nend\nbasis $(basis)\n"
    water, h2 = Fixtures.water(), Molecule([Atom("H", [0.0, 0.0, -0.7]), Atom("H", [0.0, 0.0, 0.7])])
    cation, triplet = Molecule(water.atoms; charge = 1, multiplicity = 2), Molecule(h2.atoms; multiplicity = 3)
    mktempdir() do dir
        path = joinpath(dir, "x.inp")
        go(text; kw...) = (write(path, text); tddft_from_input(path; kw...))
        close_to(r, e) = maximum(abs, r.excitation_energies .- [x.energy for x in e]) <= 1.0e-6
        U = UnrestrictedReference()
        @test close_to(go(input(water, "method hf\nnum_tddft_states 3")), states(converged(water); nstates = 3))
        @test close_to(go(input(water, "method hf\nnum_tddft_states 3\ntddft_method rpa")), states(converged(water); nstates = 3, method = :rpa))
        @test close_to(go(input(cation, "method hf\nnum_tddft_states 3")), states(converged(cation; ref = U); nstates = 3))
        # The α space of the cation has 5 × 2 pairs and the β space 4 × 3.
        @test occursin("5 Occ, 2 Virt (22 Canonical Pairs)", read(joinpath(dir, "x.log"), String))
        @test abs(only(go(input(h2, "method hf\nnum_tddft_states 1\ndensity_fitting true"; basis = "6-31g")).excitation_energies) - only(states(converged(h2; basis = "6-31g"); nstates = 1)).energy) <= 1.0e-3
        r = go(input(triplet, "method hf\nnum_tddft_states 4\ntddft_method spin_flip"))
        run = converged(triplet; ref = U)
        @test close_to(r, states(run; nstates = 4, method = :spin_flip))
        rows = split.(readlines(joinpath(dir, "x.sf_states.csv"))[2:end], ',')
        @test length(rows) == length(r.spin_squares) == 4
        @test parse(Float64, rows[1][2]) ≈ r.excitation_energies[1] * HARTREE_TO_EV atol = 5.0e-7
        @test endswith(read(joinpath(dir, "x.log"), String), "✓ Wrote $(joinpath(dir, "x.sf_states.csv"))\n")
        # The four determinants of one α and one β electron give three singlets and a triplet.
        @test sort([parse(Float64, row[4]) for row in rows]) ≈ [0, 0, 0, 2] atol = 1.0e-4
        # Stretched H2 has singlets by the full response and, at its triplet instability, no triplets.
        kept = read(joinpath(dir, "x.log"), String)
        far = Molecule([Atom("H", [0.0, 0.0, -2.5]), Atom("H", [0.0, 0.0, 2.5])])
        @test_throws NumericalError go(input(far, "method hf\nnum_tddft_states 1\ntddft_method rpa\ntddft_triplets true"))
        @test read(joinpath(dir, "x.log"), String) == kept
        he = go(input(Molecule([Atom("He", [0.0, 0.0, 0.0])]), "method hf"))
        @test isempty(he.excitation_energies) && he.energy < -2
        @test_throws "excited states in a solvent are not built" go(input(water, "method hf\nsolvation pcm"))
    end
end

# A functional that the input names: the states of the same functional's own type, restricted with triplets and unrestricted.
@testitem "tddft from input: kohn-sham" tags = [:checks] setup = [TDARef] begin
    using QuantumEngine.Response: tddft_from_input
    text = "run tddft\nnum_tddft_states 2\ntddft_triplets true\nscf_convergence 1e-10\ngeometry bohr\nH 0 0 -0.7\nH 0 0 0.7\nend\nbasis 6-31g\nmethod pbe0\n"
    atoms = [Atom("H", [0.0, 0.0, -0.7]), Atom("H", [0.0, 0.0, 0.7])]
    mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        write(path, text)
        r = tddft_from_input(path)
        run = converged(Molecule(atoms); xc = :pbe0, basis = "6-31g")
        @test r.energy ≈ run[1].energy atol = 1.0e-9
        @test r.excitation_energies ≈ [e.energy for e in states(run; nstates = 2)] atol = 1.0e-6
        @test r.triplet_energies ≈ [e.energy for e in states(run; nstates = 2, triplets = true)] atol = 1.0e-6
        write(path, replace(text, "tddft_triplets true" => "multiplicity 3", "method pbe0" => "method pbe"))
        r = tddft_from_input(path)
        open_shell = converged(Molecule(atoms; multiplicity = 3); xc = :pbe, basis = "6-31g", ref = UnrestrictedReference())
        @test r.energy ≈ open_shell[1].energy atol = 1.0e-9
        @test r.excitation_energies ≈ [e.energy for e in states(open_shell; nstates = 2)] atol = 1.0e-6
    end
end

@testitem "spectroscopy tables: oracle bytes" begin
    using QuantumEngine.Response: write_raman_table, write_polarizability_table, write_pes_table
    using QuantumEngine.Vibrations: VibrationalAnalysis, write_ir_table
    using LinearAlgebra: Symmetric
    lines = split(read(joinpath(pkgdir(QuantumEngine), "test", "oracle", "captured", "water_pbe_631g_spectroscopy.log"), String), '\n')
    table(title, n) = (i = findfirst(l -> occursin(title, l), lines) - 1; lines[i:(i + n - 1)])
    written(f, args...) = split(rstrip(sprint(f, args...), '\n'), '\n')[2:end]
    column(rows, k) = [parse(Float64, strip(split(l, '│')[k], [' ', '║'])) for l in rows]
    raman, infrared = table("RAMAN SCATTERING", 9), table("INFRARED (IR)", 9)
    va = VibrationalAnalysis{Float64}(column(raman[6:8], 2), zeros(9, 3), ones(3), ones(3), false, zeros(6), Symmetric(zeros(9, 9)))
    @test written(write_raman_table, va, column(raman[6:8], 4)) == raman
    @test written(write_ir_table, va, column(infrared[6:8], 4)) == infrared
    tensor = table("STATIC POLARIZABILITY", 10)
    α = reduce(hcat, [column(tensor[5:7], k) for k in 2:4])
    out = written(write_polarizability_table, α)
    @test out[1:8] == tensor[1:8] && out[10] == tensor[10]
    # The mean of three printed values differs from the printed mean by a unit of the last digit at most.
    mean(l) = parse(Float64, strip(split(l, ':')[2], [' ', '║']))
    @test length(out[9]) == length(tensor[9]) && abs(mean(out[9]) - mean(tensor[9])) <= 1.01e-4
    @test_throws "response: the polarizability is 2×3, not 3×3" write_polarizability_table(IOBuffer(), zeros(2, 3))
    pes = table("Photoelectron Spectrum (PES) - ", 11)
    values = [parse.(Float64, split(l)) for l in pes[7:11]]
    @test written(write_pes_table, [(v[2], v[3]) for v in values]) == pes
end

@testitem "spectroscopy from input: h2" setup = [TDARef] begin
    using QuantumEngine.Response: broaden, spectroscopy_from_input, polarizability, tddft, TDOptions, koopmans_pes
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, PackedJK
    text = "run_mode spectroscopy\nnum_tddft_states 1\ngeometry bohr\nH 0 0 -0.673\nH 0 0 0.673\nend\nbasis 6-31g\nmethod hf\n"
    mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        write(path, text)
        s = spectroscopy_from_input(path)
        files = sort(["h2.$(kind)_$(part).csv" for kind in ("ir", "raman", "pes", "uv", "ecd") for part in ("peaks", "curve")])
        @test sort(readdir(dir)) == sort([files; "h2.inp"; "h2.log"])
        # Each quantity is that of its own function.
        run = converged(Molecule([Atom("H", [0.0, 0.0, -0.673]), Atom("H", [0.0, 0.0, 0.673])]); basis = "6-31g")
        @test s.energy ≈ run[1].energy atol = 1.0e-10
        @test s.polarizability ≈ polarizability(run...) rtol = 1.0e-6
        @test s.excitation_energies ≈ [e.energy for e in tddft(run...; options = TDOptions(; nstates = 1))] atol = 1.0e-7
        @test first.(s.photoelectron_lines) ≈ first.(koopmans_pes(run[1])) atol = 1.0e-6
        @test s.hessian.hessian ≈ hessian(Evaluator(HartreeFock(PackedJK()), "6-31g"; scf_options = TIGHT), run[3]).hessian atol = 1.0e-6
        # The stretch of H2 is active in the Raman and dark in the infrared spectrum.
        @test length(s.raman_activities) == 1 && s.raman_activities[1] > 1 && abs(s.ir_intensities[1]) < 1.0e-6
        rows(name) = [parse.(Float64, split(l, ',')) for l in readlines(joinpath(dir, name))[2:end]]
        @test rows("h2.raman_peaks.csv")[1] ≈ [s.analysis.frequencies_cm[1], s.raman_activities[1]] atol = 5.1e-5
        @test map(kind -> length(rows("h2.$(kind)_curve.csv")), ["ir", "raman", "pes", "uv", "ecd"]) == [1801, 1801, 601, 601, 601]
        # The curve is the oracle's: a Lorentzian of half width 8 cm⁻¹ at 400 to 4000 cm⁻¹.
        curve = rows("h2.raman_curve.csv")
        @test first.(curve) == 400.0:2.0:4000.0
        @test last.(curve) ≈ broaden([s.analysis.frequencies_cm[1]], s.raman_activities, first.(curve); broadening = :lorentzian, width = 8.0) atol = 5.1e-7
        log = read(joinpath(dir, "h2.log"), String)
        @test all(t -> occursin(t, log), ("VIBRATIONAL FREQUENCIES", "INFRARED (IR)", "RAMAN SCATTERING", "STATIC POLARIZABILITY", "Photoelectron Spectrum", "ELECTRONIC EXCITATION"))
        @test occursin("\nRun Mode:     Spectroscopy\n", log) && occursin("Vibrational circular dichroism and Raman optical activity are not computed (roadmap step 24).", log)
        @test abs(parse(Float64, match(r"^  Total Energy: +(\S+) Hartree$"m, log)[1]) - s.energy) <= 1.0e-10
        @test occursin("\n  Worker threads: 1\n✓ Wrote ", log) && sort(filter(startswith("✓ Wrote "), split(log, '\n'))) == ["✓ Wrote $(joinpath(dir, name))" for name in files]
        foreach(n -> rm(joinpath(dir, n)), [files; "h2.log"])
        for (from, to, err) in (
                ("run_mode spectroscopy", "run_mode spectroscopy\ncompute_soc true", "spin-orbit couplings of compute_soc are not built"),
                ("method hf", "method mp2", "only the gradient and the geometry optimization take method mp2"),
                ("method hf", "method b2plyp", "only the gradient and the geometry optimization take method b2plyp"),
                ("num_tddft_states 1", "num_tddft_states 0", "num_tddft_states must be at least 1"),
                ("num_tddft_states 1", "num_tddft_states 1\ntddft_method rpa", "gives the singlets of the Tamm–Dancoff approximation"),
                ("num_tddft_states 1", "num_tddft_states 1\ntddft_triplets true", "gives the singlets of the Tamm–Dancoff approximation"),
                ("run_mode spectroscopy", "run nmr", "24 §NMR"),
                ("run_mode spectroscopy", "run tddft", "spectroscopy_from_input runs the mode spectroscopy"),
            )
            write(path, replace(text, from => to))
            @test_throws err spectroscopy_from_input(path)
            @test readdir(dir) == ["h2.inp"]
        end
    end
end

# A functional that the input names, against the one of its own type.
@testitem "spectroscopy from input: kohn-sham" tags = [:checks] setup = [TDARef] begin
    using QuantumEngine.Response: spectroscopy_from_input, polarizability_gradient, raman_activities
    using QuantumEngine.Vibrations: analyze, hessian
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.DFT: grid_level_spec, resolve_functional
    using QuantumEngine.SCF: KohnSham, PackedJK
    mol = Molecule([Atom("H", [0.0, 0.0, -0.673]), Atom("H", [0.0, 0.0, 0.673])])
    pbe = Evaluator(KohnSham(resolve_functional(Val(:pbe), Float64), PackedJK(); grid = grid_level_spec(1)), "6-31g"; scf_options = TIGHT)
    mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        write(path, "run_mode spectroscopy\nnum_tddft_states 1\ngeometry bohr\nH 0 0 -0.673\nH 0 0 0.673\nend\nbasis 6-31g\nmethod pbe\n")
        s = spectroscopy_from_input(path)
        @test s.raman_activities ≈ raman_activities(polarizability_gradient(pbe, mol), analyze(hessian(pbe, mol), mol; average_masses = true)) rtol = 1.0e-5
        @test s.excitation_energies ≈ [e.energy for e in states(converged(mol; xc = :pbe, basis = "6-31g"); nstates = 1)] atol = 1.0e-6
    end
end
