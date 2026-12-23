# The solvated self-consistent field: `WithSolvation` on every reference, the derivative of its energy,
# charged solutes, limits of the permittivity, and its nesting with the other decorators.

@testmodule SolvatedRuns begin
    using QuantumEngine
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK, SCFOptions, WithSolvation,
        SolvationOptions, fock_builder, fock!
    using QuantumEngine.Solvation: CavityOptions
    using QuantumEngine.Integrals: overlap, core_hamiltonian
    using QuantumEngine.Units: HARTREE_TO_KCAL

    export pcm, solvated, fock_at, OPTIONS, OH_OPTIONS, HARTREE_TO_KCAL

    const OPTIONS = SCFOptions(energy_tol = 1.0e-10)

    # The OH radical has two degenerate π orbitals. In a cavity of octahedral grids the energy hardly depends on
    # the direction of the hole between them: DIIS converges it slowly, Newton steps do not.
    const OH_OPTIONS = SCFOptions(energy_tol = 1.0e-10, newton_below = 1.0e-2)

    pcm(; epsilon = 78.39, kw...) = SolvationOptions(; model = :cpcm, epsilon, cavity = CavityOptions(; kw...))

    solvated(ref, mol, basis, options; method = HartreeFock(PackedJK()), scf = OPTIONS) =
        run_scf(ref, mol, build_basis(mol, basis), WithSolvation(method, options); options = scf)

    # The Fock matrices, the energy terms and the builder of `method` at the densities `P`.
    function fock_at(method, ref, mol, bs, P; nworkers = 1, memory_limit_bytes = 10^8)
        n = bs.nao
        N = length(P)
        b = fock_builder(method, ref, bs, mol, overlap(bs), core_hamiltonian(bs, mol); nworkers, memory_limit_bytes)
        F = ntuple(_ -> zeros(n, n), N)
        e = fock!(F, b, P, ntuple(_ -> zeros(n, n), N), ntuple(_ -> zeros(n), N))
        close(b)
        return F, e, b
    end
end

@testitem "pcm: water" setup = [Fixtures, SolvatedRuns, FDHessian] begin
    using .SolvatedRuns, .FDHessian
    using QuantumEngine.SCF: RestrictedReference, HartreeFock, PackedJK, WithSolvation, run_scf, total
    using QuantumEngine.Integrals: core_hamiltonian
    using Random: Xoshiro
    mol, ref, hf = Fixtures.water(), RestrictedReference(), HartreeFock(PackedJK())
    bs = build_basis(mol, "6-31g")
    H = core_hamiltonian(bs, mol)
    gas = run_scf(ref, mol, bs, hf; options = OPTIONS)
    # The solvation energy at the gas-phase density, in kcal/mol, of an independent calculation.
    for (switching, at_gas) in ((:none, -7.75), (:iswig, -7.66))
        m = WithSolvation(hf, pcm(; switching))
        F, e, _ = fock_at(m, ref, mol, bs, gas.density)
        @test e.solvation * HARTREE_TO_KCAL ≈ at_gas atol = 0.01
        # The solvent term is what the builder adds to the gas-phase Fock matrix and energy.
        F0, e0, _ = fock_at(hf, ref, mol, bs, gas.density)
        @test total(e) - total(e0) ≈ e.solvation rtol = 1.0e-10
        r = solvated(ref, mol, "6-31g", pcm(; switching))
        @test r.energy_components.solvation < e.solvation < 0
        @test gas.energy + e.solvation > r.energy
        # F is the derivative of the energy along a symmetric direction.
        A = randn(Xoshiro(11), bs.nao, bs.nao)
        A = A + A'
        P = gas.density[1]
        h = 1.0e-3
        # The builder leaves the one-electron energy to the state.
        energy(Q) = total(fock_at(m, ref, mol, bs, (Q,))[2]) + sum(Q .* H)
        D(s) = [(energy(P + s * A) - energy(P - s * A)) / 2s]
        R, bound = fd_reference(D(h), D(2h), D(4h), 64eps() * abs(sum(P .* H)), h)
        @test abs(sum(F[1] .* A) - R[1]) <= bound[1]
        @test bound[1] < 1.0e-7
    end
end

# A. W. Lange and J. M. Herbert, J. Chem. Phys. 133, 244111 (2010), Table V: the C-PCM[ISWIG] solvation
# energy of water, HF/6-31G** at the gas-phase minimum, epsilon 78.304, −6.93 kcal/mol, with 1202
# points per sphere (770 here) and the van der Waals radii O 1.52 Å and H 1.1 Å scaled by 1.2.
@testitem "pcm: published" tags = [:checks] setup = [Fixtures, SolvatedRuns, FDHessian] begin
    using .SolvatedRuns
    using .FDHessian: with_positions
    using QuantumEngine.SCF: RestrictedReference, HartreeFock, PackedJK
    using QuantumEngine.Geometry: optimize
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Units: ANGSTROM_TO_BOHR as Å
    gas = optimize(Evaluator(HartreeFock(PackedJK()), "6-31g**"; scf_options = OPTIONS), Fixtures.water())
    @test gas.converged
    r = solvated(
        RestrictedReference(), with_positions(Fixtures.water(), gas.geometry), "6-31g**",
        pcm(; epsilon = 78.304, switching = :iswig, order = 770, radii = 1.2 * Å .* [1.52, 1.1, 1.1]),
    )
    @test (r.energy - gas.energy) * HARTREE_TO_KCAL ≈ -6.93 atol = 0.02
end

@testitem "pcm: ions" setup = [Fixtures, SolvatedRuns] begin
    using .SolvatedRuns
    using QuantumEngine.SCF: RestrictedReference, HartreeFock, PackedJK, WithSolvation, run_scf
    hydroxide = Molecule([Atom("O", zeros(3)), Atom("H", [0, 0, 1.83])]; charge = -1)
    for (mol, Q) in ((Fixtures.h3o_plus(), 1), (hydroxide, -1)), switching in (:none, :iswig)
        bs = build_basis(mol, "6-31g")
        m = WithSolvation(HartreeFock(PackedJK()), pcm(; epsilon = 2, switching))
        r = run_scf(RestrictedReference(), mol, bs, m; options = OPTIONS)
        _, e, b = fock_at(m, RestrictedReference(), mol, bs, r.density)
        f = only(b.pcm).f
        @test f == 0.5
        # Measured: at most 3.2e-3 (OH⁻, smooth). The density outside the cavity and the discretization make it nonzero.
        @test abs(sum(only(b.pcm).q) + f * Q) < 5.0e-3
        @test e.solvation < 0
    end
end

@testitem "pcm: uhf" setup = [Fixtures, SolvatedRuns] begin
    using .SolvatedRuns
    using QuantumEngine.SCF: UnrestrictedReference, RestrictedReference, HartreeFock, PackedJK, WithSolvation, run_scf
    mol, ref, hf = Fixtures.oh_radical(), UnrestrictedReference(), HartreeFock(PackedJK())
    bs = build_basis(mol, "6-31g")
    r = solvated(ref, mol, "6-31g", pcm(); scf = OH_OPTIONS)
    m = WithSolvation(hf, pcm())
    F, e, b = fock_at(m, ref, mol, bs, r.density)
    F0, _, _ = fock_at(hf, ref, mol, bs, r.density)
    @test e.solvation ≈ r.energy_components.solvation rtol = 1.0e-8
    # Both spins receive the same matrix, the builder's `G`.
    @test all(F[σ] == F0[σ] + b.G for σ in 1:2)
    @test b.G == b.G' && !iszero(b.G)
    # A closed shell gives the restricted energy.
    ru = solvated(ref, Fixtures.water(), "6-31g", pcm())
    rr = solvated(RestrictedReference(), Fixtures.water(), "6-31g", pcm())
    @test ru.energy ≈ rr.energy atol = 1.0e-8
end

@testitem "pcm: epsilon limits" setup = [Fixtures, SolvatedRuns] begin
    using .SolvatedRuns
    using QuantumEngine.SCF: RestrictedReference, SolvationOptions
    for epsilon in (1, 0.5, NaN)
        @test_throws "solvation: epsilon must be above 1 (Inf for a conductor), got $(Float64(epsilon))" pcm(; epsilon)
    end
    @test_throws "solvation: the model must be :none, :cpcm or :smd, got :iefpcm" SolvationOptions(; model = :iefpcm)
    G(epsilon) = solvated(RestrictedReference(), Fixtures.water(), "sto-3g", pcm(; epsilon)).energy_components.solvation
    @test G(1.0e12) ≈ G(Inf) rtol = 1.0e-10
end

@testitem "pcm: conductor off" setup = [Fixtures, SolvatedRuns] begin
    using .SolvatedRuns
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK, SolvationOptions, WithSolvation, run_scf
    hf = HartreeFock(PackedJK())
    for (ref, mol) in ((RestrictedReference(), Fixtures.water()), (UnrestrictedReference(), Fixtures.oh_radical()))
        plain = run_scf(ref, mol, build_basis(mol, "sto-3g"), hf; options = OPTIONS)
        off = solvated(ref, mol, "sto-3g", SolvationOptions())
        @test (off.energy, off.density, off.iterations) == (plain.energy, plain.density, plain.iterations)
        @test off.energy_components.solvation == 0
    end
    # A cavity without a sphere adds nothing either.
    ghosts = Molecule([Atom("H@", [0, 0, -0.7]), Atom("H@", [0, 0, 0.7])])
    inert = SolvatedRuns.fock_at(WithSolvation(hf, pcm()), RestrictedReference(), ghosts, build_basis(ghosts, "sto-3g"), (ones(2, 2) / 4,))[2]
    @test inert.solvation == 0
end

# The direct path of the potential integrals, split between two pools, and the paths of J and K.
@testitem "pcm: paths" setup = [Fixtures, SolvatedRuns] begin
    using .SolvatedRuns
    using QuantumEngine.SCF: RestrictedReference, HartreeFock, PackedJK, DirectJK, RIJ, WithSolvation, run_scf
    mol, ref = Fixtures.water(), RestrictedReference()
    bs = build_basis(mol, "6-31g")
    P = (run_scf(ref, mol, bs, HartreeFock(PackedJK()); options = OPTIONS).density[1],)
    m = WithSolvation(HartreeFock(DirectJK()), pcm(; order = 770))
    F, e, b = fock_at(m, ref, mol, bs, P)
    @test only(b.ws).in_core
    for nworkers in 1:min(3, Threads.nthreads(:default))
        Fd, ed, bd = fock_at(m, ref, mol, bs, P; nworkers, memory_limit_bytes = 600_000)
        @test !only(bd.ws).in_core
        @test Fd[1] ≈ F[1] rtol = 1.0e-13
        @test ed.solvation ≈ e.solvation rtol = 1.0e-13
    end
    ri = HartreeFock(RIJ(build_basis(mol, "def2-universal-jkfit")))
    exact = solvated(ref, mol, "6-31g", pcm())
    fitted = solvated(ref, mol, "6-31g", pcm(); method = ri)
    @test fitted.energy ≈ exact.energy atol = 1.0e-3
    @test fitted.energy_components.solvation ≈ exact.energy_components.solvation atol = 1.0e-5
end

@testitem "pcm: decorators" setup = [Fixtures, SolvatedRuns] begin
    using .SolvatedRuns
    using QuantumEngine.SCF: RestrictedReference, RestrictedOpenReference, UnrestrictedReference, HartreeFock, PackedJK, WithSolvation, WithField,
        WithHubbard, run_scf
    using StaticArrays: SVector
    hf, field = HartreeFock(PackedJK()), SVector(0.0, 0.0, 0.01)
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    run(m) = run_scf(RestrictedReference(), mol, bs, m; options = OPTIONS)
    for wrap in (m -> WithField(m, field), m -> WithHubbard(m, ["O" => 0.1]))
        inside, outside = run(WithSolvation(wrap(hf), pcm())), run(wrap(WithSolvation(hf, pcm())))
        @test inside.energy ≈ outside.energy atol = 1.0e-9
        a, b = inside.energy_components, outside.energy_components
        @test a.solvation ≈ b.solvation atol = 1.0e-7
        @test (a.field, a.hubbard) != (0, 0)
        @test a.solvation < 0
    end
    # The restricted open-shell energy lies between the unrestricted one and the gas phase.
    oh = Fixtures.oh_radical()
    ro = solvated(RestrictedOpenReference(), oh, "6-31g", pcm(); scf = OH_OPTIONS)
    ro0 = run_scf(RestrictedOpenReference(), oh, build_basis(oh, "6-31g"), hf; options = OPTIONS)
    uo = solvated(UnrestrictedReference(), oh, "6-31g", pcm(); scf = OH_OPTIONS)
    @test uo.energy < ro.energy < ro0.energy
end

@testitem "pcm: Float32 and point charges" tags = [:checks] setup = [Fixtures, SolvatedRuns] begin
    using .SolvatedRuns
    using QuantumEngine: PointCharge
    using QuantumEngine.SCF: RestrictedReference, HartreeFock, PackedJK, WithSolvation, SCFOptions, run_scf
    using StaticArrays: SVector
    w = Fixtures.water()
    # A point charge polarizes the solvent as a nucleus does.
    mol = Molecule(w.atoms; point_charges = [PointCharge(0.2, SVector(0.3, 0.1, -0.9))])
    e = solvated(RestrictedReference(), mol, "sto-3g", pcm(; switching = :iswig)).energy_components.solvation
    e0 = solvated(RestrictedReference(), w, "sto-3g", pcm(; switching = :iswig)).energy_components.solvation
    @test abs(e - e0) > 1.0e-3
    mol32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in w.atoms])
    bs32 = build_basis(mol32, "sto-3g", Float32)
    r32 = run_scf(RestrictedReference(), mol32, bs32, WithSolvation(HartreeFock(PackedJK()), pcm(; switching = :iswig)); options = SCFOptions{Float32}())
    @test r32.energy_components.solvation isa Float32
    @test r32.energy_components.solvation ≈ e0 atol = 1.0e-4
end

# The response of the solvent's matrix is its change from `P` to `P + D`, for a `D` of any size.
@testitem "pcm: response" setup = [Fixtures, SolvatedRuns] begin
    using QuantumEngine.Solvation: CavityOptions, build_cavity, CPCM, solvation_workspace, solvation_fock!, solvation_response!
    using Random: Xoshiro
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    n = bs.nao
    A, B = randn(Xoshiro(3), n, n), randn(Xoshiro(4), n, n)
    P, D = A + A', B + B'
    for switching in (:none, :iswig)
        pcm = CPCM(build_cavity(mol, CavityOptions(; switching)), 78.39)
        ws = solvation_workspace(pcm, bs)
        F(Q) = (M = zeros(n, n); solvation_fock!(M, pcm, bs, Q, mol, ws); M)
        G = solvation_response!(zeros(n, n), pcm, bs, D, ws)
        @test G ≈ F(P + D) - F(P) rtol = 1.0e-11
        @test solvation_response!(ones(n, n), pcm, bs, D, ws) ≈ G .+ 1 rtol = 1.0e-13
    end
end
