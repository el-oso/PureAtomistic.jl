# The double hybrids through `MP2Evaluator`: energy and geometry optimization, and the input files that are refused.

@testitem "dh evaluator: energy" setup = [Fixtures] tags = [:checks] begin
    using QuantumEngine.Correlation: MP2Evaluator, double_hybrid_energy, frozen_core, ri_mo_integrals
    using QuantumEngine.DFT: grid_level_spec, resolve_functional
    using QuantumEngine.Gradients: Evaluator, mp2_energy_gradient
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.SCF: KohnSham, KohnShamWord, KOHN_SHAM_WORDS, PackedJK, RestrictedReference, UnrestrictedReference, SCFOptions, run_scf
    h2 = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.5])])
    options = SCFOptions(energy_tol = 1.0e-12, commutator_tol = 1.0e-9)
    # H2 has no same-spin energy; DSD-PBEP86, whose two fractions differ, runs on two molecules that have one, each with its reference.
    for (word, mol, basis) in (
            (:b2plyp, h2, "6-31g"), (:mpw2plyp, h2, "6-31g"), (:dsd_pbep86, Fixtures.water(), "sto-3g"), (:dsd_pbep86, Fixtures.nh3_cation(), "sto-3g"),
        )
        bs, aux = build_basis(mol, basis), build_basis(mol, "def2-universal-jkfit")
        ref = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()
        spec = resolve_functional(Val(word))
        method = KohnSham(spec, PackedJK(); grid = grid_level_spec(0))
        mev = MP2Evaluator(Evaluator(method, basis; scf_options = options))
        E, G = mev(mol)
        r = run_scf(ref, mol, bs, method; options)
        ctx, n = RIContext(bs, aux), (r.n_alpha, r.n_beta)
        mos = Tuple(ri_mo_integrals(ctx, C, n[s], bs.nao - n[s]; frozen = frozen_core(mol)) for (s, C) in enumerate(r.mo_coefficients))
        d = double_hybrid_energy(r, spec, length(mos) == 1 ? mos[1] : mos; frozen = frozen_core(mol))
        println("dh evaluator $(word): E − energy path $(E - d.E_total), force $(G[3, 1])")
        # Class (c): two SCF runs converged to 1e-9 in the commutator.
        @test abs(E - d.E_total) < 1.0e-10
        @test abs(mev.correlation_energy - d.E_pt2) < 1.0e-10
        @test d.E_pt2 < 0
    end
    pbe = Evaluator(KohnSham(resolve_functional(Val(:pbe)), PackedJK()), "sto-3g")
    @test_throws "correlation: the functional pbe has no PT2 term; an Evaluator gives its gradient" MP2Evaluator(pbe)
    word = findfirst(==(Val(:b2plyp)), KOHN_SHAM_WORDS)
    @test_throws "correlation: MP2Evaluator takes a KohnSham method, which holds its functional, not a KohnShamWord" MP2Evaluator(
        Evaluator(KohnShamWord(word, PackedJK()), "sto-3g")
    )
end

@testitem "dh evaluator: optimization" tags = [:checks] begin
    using QuantumEngine.Correlation: MP2Evaluator
    using QuantumEngine.DFT: grid_level_spec, resolve_functional
    using QuantumEngine.Geometry: optimize
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: KohnSham, PackedJK, SCFOptions
    h2(x) = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, x])])
    mev = MP2Evaluator(Evaluator(KohnSham(resolve_functional(Val(:b2plyp)), PackedJK(); grid = grid_level_spec(0)), "6-31g"; scf_options = SCFOptions(energy_tol = 1.0e-11)))
    r = optimize(mev, h2(1.5))
    R = sqrt(sum(abs2, r.geometry[:, 1] - r.geometry[:, 2]))
    println("dh optimization: $(r.converged), R = $(R) bohr")
    @test r.converged
    # A stationary point of the energy itself, not of the gradient the optimizer followed: the total and the correlation energy at three distances.
    h = 0.02
    points = [(mev(h2(x))[1], mev.correlation_energy) for x in (R - h, R, R + h)]
    # The vertex of the parabola through three energies.
    vertex(e) = h * (e[1] - e[3]) / (2 * (e[1] - 2 * e[2] + e[3]))
    total, scf = vertex(first.(points)), vertex([p[1] - p[2] for p in points])
    println("dh optimization: vertex of the energy at R + $(total), of its Kohn–Sham part at R + $(scf)")
    @test points[1][1] > points[2][1] < points[3][1]
    # Measured 2.2e-4, the cubic term of the energy; a gradient without the PT2 part would stop at the other vertex.
    @test abs(total) < 5.0e-4 < abs(scf) / 2
end

@testitem "dh evaluator: refusals" tags = [:checks] begin
    using QuantumEngine.Geometry: optimize_from_input
    using QuantumEngine.Gradients: gradient_from_input
    mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        # One iteration cannot converge, so a refusal after the SCF would show as `SCFNotConverged`.
        write(path, "geometry angstrom\nH 0 0 0\nH 0 0 0.75\nend\nbasis sto-3g\nmethod b2plyp\nmax_iterations 1\n")
        for run in (gradient_from_input, optimize_from_input)
            @test_throws "the gradient of a double-hybrid method is not built for input files" run(path; output = joinpath(dir, "out"))
        end
    end
end
