# What a single point of an input file writes beside its log: the Molden file, the checkpoint and the tables of the final results.

@testmodule SinglePoint begin
    using QuantumEngine
    using QuantumEngine.Analysis: analysis_from_input
    const H2 = "geometry angstrom\nH 0 0 0\nH 0 0 0.74\nend\n"
    const WATER = "geometry angstrom\nO 0 0 0.1173\nH 0 0.7572 -0.4692\nH 0 -0.7572 -0.4692\nend\n"
    # The single point of the input `text` in the directory `dir`, as `x.inp`.
    point(dir, text; kw...) = (file = joinpath(dir, "x.inp"); write(file, text); analysis_from_input(file; what = (), kw...))
end

@testitem "single point: refusals" tags = [:checks] setup = [SinglePoint] begin
    using QuantumEngine: NotImplemented
    using QuantumEngine.Geometry: optimize_from_input
    using QuantumEngine.Embedding: bsse_from_input
    mktempdir() do dir
        refused(E, message, line, run = path -> SinglePoint.analysis_from_input(path; what = ())) = mktempdir() do dir
            path = joinpath(dir, "x.inp")
            write(path, line * "\nbasis sto-3g\n" * SinglePoint.H2)
            @test_throws message run(path)
            @test_throws E run(path)
            @test readdir(dir) == ["x.inp"]
        end
        refused(NotImplemented, "export_wfx is requested", "export_wfx true")
        refused(NotImplemented, "the natural atomic orbitals of nbo", "nbo true")
        for line in ("kpoints 2 2 2", "dos_kgrid 2 2 2", "dos_sigma 0.2", "pw_cutoff 20", "kpath G X", "pbc\ntrue true false\nend")
            refused(ArgumentError, "need a lattice", line)
        end
        refused(ArgumentError, "ts_target_mode and ts_trust_radius have no effect", "ts_trust_radius 0.3")
        refused(ArgumentError, "ts_target_mode and ts_trust_radius have no effect", "ts_target_mode 1", optimize_from_input)
        for run in (optimize_from_input, bsse_from_input), line in ("export_molden true", "export_cube true")
            refused(NotImplemented, "this run writes neither, a single point does", "run_mode " * (run === bsse_from_input ? "bsse\nfragments 0;1\nfragment_multiplicities 2 2" : "opt") * "\n" * line, run)
        end
    end
end

# The orbitals read back are orthonormal in the overlap matrix of the basis, whose AOs have norm 1, only when the order and the norm of the d functions
# are those of the file. The functions of the file are built from its own shells, each component normalized.
@testitem "single point: molden" tags = [:checks] setup = [SinglePoint] begin
    using QuantumEngine
    using QuantumEngine.Basis: BasisSet, Shell, ncart
    using QuantumEngine.Integrals: overlap
    using QuantumEngine.IO: read_molden
    using LinearAlgebra: I
    # The basis set that the file describes, on its own atoms.
    function file_basis(d)
        shells, n = Shell{Float64}[], 0
        for s in d.shells
            push!(shells, Shell(d.atoms[s.atom].position, s.atom, s.l, s.exponents, s.coefficients, n))
            n += ncart(s.l)
        end
        return BasisSet(shells, n, "molden")
    end
    cases = [
        ("method rhf\nbasis 6-31g*\n" * SinglePoint.WATER, 10, 0),
        ("method uhf\nmultiplicity 2\nbasis 6-31g*\ngeometry angstrom\nO 0 0 0\nH 0 0 0.97\nend\n", 5, 4),
    ]
    for (text, nα, nβ) in cases
        mktempdir() do dir
            r = SinglePoint.point(dir, "export_molden true\n" * text)
            @test r.files == [joinpath(dir, "x.molden")]
            d = open(read_molden, only(r.files))
            S = overlap(file_basis(d))
            for (orbitals, n) in ((d.alpha, nα), (d.beta, nβ))
                isnothing(orbitals) && (@test iszero(n); continue)
                C = orbitals.coefficients
                @test maximum(abs, C' * S * C - I) <= 1.0e-10
                @test sum(orbitals.occupations) == n && issorted(orbitals.energies)
            end
            # The table in the log has the energies of the file.
            log = read(joinpath(dir, "x.log"), String)
            @test all(e -> occursin(QuantumEngine.IO.fmt_fixed(e, 12, 6), log), d.alpha.energies)
        end
    end
end

@testitem "single point: checkpoint" tags = [:checks] setup = [SinglePoint] begin
    using QuantumEngine.SCF: read_checkpoint, RestrictedReference
    mktempdir() do dir
        file = joinpath(dir, "w.qchk")
        text = "method rhf\nscf_convergence 1e-10\ncheckpoint $file\n" * SinglePoint.WATER
        r = SinglePoint.point(dir, "basis sto-3g\n" * text)
        @test r.files == [file] && isfile(file)
        warm = SinglePoint.point(dir, "load_checkpoint true\nbasis sto-3g\n" * text)
        @test abs(warm.summary.energy - r.summary.energy) <= 1.0e-10 && warm.summary.iterations < r.summary.iterations
        # The checkpoint of another basis set is an error, or with `lenient` a warning and the guess of the input.
        other = "load_checkpoint true\nbasis 3-21g\n" * text
        @test_throws "checkpoint field basis name is sto-3g" SinglePoint.point(dir, other)
        SinglePoint.point(dir, other; lenient = true)
        @test occursin("Warning: scf: checkpoint $file is not used", read(joinpath(dir, "x.log"), String))
    end
end

# The tables against the oracle's standard output: the same lines, the energy within its tolerance and every other number within 1.5 units of its last printed digit. The oracle also prints the charges it calls
# Blöchl's, which these tables leave out.
@testitem "single point: final tables" tags = [:checks] setup = [SinglePoint, OracleHarness] begin
    number = r"-?\d+\.\d+"
    # The lines with every number replaced by `#`, the spaces before it included, and the numbers.
    shape(line) = replace(line, r" *-?\d+\.\d+" => "#")
    function compare(ours, theirs)
        @test shape.(ours) == shape.(theirs) && textwidth.(ours) == textwidth.(theirs)
        for (a, b) in zip(ours, theirs), (x, y) in zip(eachmatch(number, a), eachmatch(number, b))
            digits = length(split(y.match, '.')[2])
            @test abs(parse(Float64, x.match) - parse(Float64, y.match)) <= (digits == 12 ? OracleHarness.tolerance("water_rhf_631g_1e12", "total_energy") : 1.5 * 10.0^-digits)
        end
    end
    oracle = readlines(OracleHarness.captured("water_rhf_631g_1e12.stdout"))
    final = findfirst(contains("FINAL RESULTS"), oracle)
    bloechl = findfirst(==("BLOECHL LOCALIZED CHARGES"), oracle)
    dipole = findfirst(==("DIPOLE MOMENT"), oracle)
    theirs = [oracle[final:(bloechl - 1)]; oracle[dipole:(findfirst(startswith("Calculation completed"), oracle) - 1)]]
    mktempdir() do dir
        SinglePoint.point(dir, "method rhf\nbasis 6-31g\nscf_convergence 1e-12\nmax_iterations 100\n" * SinglePoint.WATER)
        log = readlines(joinpath(dir, "x.log"))
        @test last(log) == "  Worker threads: 1" && !any(contains("orbitals of the reference"), log)
        compare(log[findfirst(contains("FINAL RESULTS"), log):(end - 1)], theirs)
        # `population` selects the charges, and two spin densities have tables of their own.
        SinglePoint.point(dir, "population lowdin\nmethod uhf\nmultiplicity 3\nbasis sto-3g\ngeometry angstrom\nO 0 0 0\nO 1.208 0 0\nend\n")
        log = read(joinpath(dir, "x.log"), String)
        @test !occursin("Mulliken Charge", log) && occursin("Löwdin Charge", log)
        @test occursin("\nBETA ORBITAL ENERGIES\n", log) && count("(HOMO)", log) == 2
        @test occursin(r"Spin Density\n.*\n   1 O +1\.000000\n   2 O +1\.000000\n", log)
        # The tables of a method with a correlation energy are those of the reference, and the log says so.
        SinglePoint.point(dir, "method mp2\nbasis sto-3g\n" * SinglePoint.H2)
        @test count("  The tables below, the Molden file and the checkpoint hold the orbitals of the reference, without the correlation.\n", read(joinpath(dir, "x.log"), String)) == 1
        # A log of verbosity 0 holds no table.
        SinglePoint.point(dir, "verbosity 0\nmethod rhf\nbasis sto-3g\n" * SinglePoint.H2)
        @test !occursin("ORBITAL", read(joinpath(dir, "x.log"), String))
    end
end
