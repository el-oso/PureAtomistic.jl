# The Newton iteration of an unrestricted Hartree–Fock run (`newton_below`): the orbital gradient
# against the energy slope, a whole run against the Roothaan–DIIS run, the refusals, and the StrictMode proofs and
# allocation of its kernels. OH (1.83 bohr, doublet) in 6-31G is the open shell.

@testmodule NewtonRef begin
    using QuantumEngine
    using QuantumEngine.SCF: SCF, SCFState, UnrestrictedReference, HartreeFock, PackedJK, SCFOptions, scf_step!, fock!, density!,
        orbital_hessian_product!
    using LinearAlgebra

    export oh, unconverged_state, perturbed_state, newton_point, energy_along

    oh = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.83])]; multiplicity = 2)

    "The state of OH/6-31G after `n` Roothaan–DIIS iterations; the caller closes it."
    function unconverged_state(n = 3; method = HartreeFock(PackedJK()))
        st = SCFState(UnrestrictedReference(), oh, build_basis(oh, "6-31g"), method; options = SCFOptions(max_iterations = 50))
        for _ in 1:n
            scf_step!(st)
        end
        return st
    end

    """
        perturbed_state(scale = 0.01)

    The converged state of the water cation in STO-3G (a doublet without degenerate orbitals) with
    its orbitals rotated by `scale` times a fixed rotation: a point near the stable minimum, where
    the Hessian is positive definite. The caller closes it.
    """
    function perturbed_state(scale = 0.01; ref = UnrestrictedReference(), method = HartreeFock(PackedJK()))
        o = SCFOptions(max_iterations = 200, energy_tol = 1.0e-10, commutator_tol = 1.0e-8, density_tol = 1.0e-9)
        cation = Molecule(
            [Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.0, 1.43, 1.1]), Atom("H", [0.0, -1.43, 1.1])]; charge = 1, multiplicity = 2,
        )
        st = SCFState(ref, cation, build_basis(cation, "sto-3g"), method; options = o)
        SCF.resume_scf(st)
        ws, g = newton_point(st)
        κ = scale .* sin.(1.0:length(g))
        Ct = SCF._rotate(st.C, SCF._newton_generators(st, ws, κ), 1.0)
        for σ in 1:2
            st.C[σ] .= Ct[σ]
        end
        return st
    end

    "The energy of `st`'s orbitals rotated by `exp(h X)`."
    function energy_along(st, X, h)
        Ct = SCF._rotate(st.C, X, h)
        P = map(similar, st.P)
        for σ in 1:2
            density!(P[σ], Ct[σ], st.occ[σ], st.ws)
        end
        c = fock!(map(similar, st.F), st.builder, P, Ct, st.occ)
        return SCF.total(SCF._newton_components(st, P, c))
    end

    """
        newton_point(st) -> (ws, g)

    The point `_newton_iterate` starts from: the idempotent densities of `st`'s orbitals, their Fock
    matrices in `st.F`, the workspace of the Hessian products and the orbital gradient.
    """
    function newton_point(st)
        for σ in 1:2
            density!(st.Pnew[σ], st.C[σ], st.occ[σ], st.ws)
        end
        fock!(st.F, st.builder, st.Pnew, st.C, st.occ)
        ws = SCF._newton_workspace(st)
        g = zeros(length(ws.diagonal))
        SCF._orbital_gradient!(g, ws, st.F)
        return ws, g
    end
end

@testitem "newton: gradient is the energy slope" setup = [Fixtures, StabRef, NewtonRef] begin
    using Random
    st = unconverged_state()
    ws, g = newton_point(st)
    rr = (; mo_coefficients = st.C, occupations = st.occ)
    δE = noise(:uhf, rr, st.builder, st.H, MersenneTwister(1))
    κ = sin.(1.0:length(g))
    X = generators(rr, κ)
    D(h) = (path_energy(:uhf, rr, st.builder, st.H, X, h) - path_energy(:uhf, rr, st.builder, st.H, X, -h)) / 2h
    h = 1.0e-3
    # The FD bound formula on a first derivative: the Richardson estimate of the truncation error and
    # the rounding δE/h of the two energies.
    t = abs(D(2h) - D(h)) / 3
    @test abs(sum(g .* κ) - D(h)) <= 2 * (t + δE / h)
    close(st)
end

# The restricted open-shell gradient is the slope of the energy along `C exp(hX)`, and the Hessian
# product is its derivative: the central differences (with the Richardson estimate of their truncation
# error and the rounding of the energies) of the energy and of the gradient along a fixed rotation.
@testitem "newton: rohf gradient and hessian are the derivatives of the energy" setup = [Fixtures, NewtonRef] begin
    using QuantumEngine.SCF: SCF, RestrictedOpenReference, orbital_hessian_product!
    using LinearAlgebra
    st = perturbed_state(0.05; ref = RestrictedOpenReference())
    ws, g = newton_point(st)
    m = length(g)
    κ = sin.(1.0:m)
    X = SCF._newton_generators(st, ws, κ)
    E(h) = energy_along(st, X, h)
    h = 1.0e-3
    D(h) = (E(h) - E(-h)) / 2h
    δE = 100 * eps() * abs(E(0.0))
    t = abs(D(2h) - D(h)) / 3
    @test abs(dot(g, κ) - D(h)) <= 2 * (t + δE / h)
    Hκ = zeros(m)
    orbital_hessian_product!(Hκ, ws, κ)
    D2(h) = (E(h) - 2E(0.0) + E(-h)) / h^2
    t2 = abs(D2(2h) - D2(h)) / 3
    @test abs(dot(κ, Hκ) - D2(h)) <= 2 * (t2 + 4δE / h^2)
    close(st)
end

# A run switched to Newton steps ends on the Roothaan–DIIS energy and the same stable state (OH in
# STO-3G, which the Roothaan–DIIS run converges), and every iteration after the switch is a Newton
# step (no DIIS). In 6-31G the Newton run also converges to a stable state (Roothaan–DIIS converges
# there too, in 22 iterations).
@testitem "newton: run reaches a stable state" setup = [Fixtures, NewtonRef] begin
    using QuantumEngine.SCF: run_scf, stability, SCFOptions, UnrestrictedReference, HartreeFock, PackedJK
    m = HartreeFock(PackedJK())
    tight = (; energy_tol = 1.0e-10, commutator_tol = 1.0e-8, density_tol = 1.0e-9, max_iterations = 100)
    for (basis, below) in (("sto-3g", 1.0e-1), ("6-31g", 1.0e-1))
        bs = build_basis(oh, basis)
        r1 = run_scf(UnrestrictedReference(), oh, bs, m; options = SCFOptions(; tight..., newton_below = below))
        k = findfirst(h -> h.commutator < below, r1.history)
        @test k < length(r1.history)
        @test !any(h -> h.diis_used, r1.history[(k + 1):end])
        @test stability(r1, oh, bs, m).stable
        if basis == "sto-3g"
            r0 = run_scf(UnrestrictedReference(), oh, bs, m; options = SCFOptions(; tight...))
            @test abs(r1.energy - r0.energy) <= 1.0e-10
        end
    end
end

# The restricted open-shell run (OH, STO-3G and 6-31G) switched to Newton steps ends on a stable
# state (every Hessian eigenvalue positive), at the Roothaan–DIIS energy where that converges, above
# the unrestricted energy, with every iteration after the switch a Newton step.
@testitem "newton: rohf run reaches a stable state" setup = [Fixtures, NewtonRef] begin
    using QuantumEngine.SCF: run_scf, stability, SCFOptions, UnrestrictedReference, RestrictedOpenReference, HartreeFock, PackedJK
    m = HartreeFock(PackedJK())
    tight = (; energy_tol = 1.0e-10, commutator_tol = 1.0e-8, density_tol = 1.0e-9, max_iterations = 100)
    RO, U = RestrictedOpenReference(), UnrestrictedReference()
    for basis in ("sto-3g", "6-31g")
        bs = build_basis(oh, basis)
        r1 = run_scf(RO, oh, bs, m; options = SCFOptions(; tight..., newton_below = 1.0e-1))
        k = findfirst(h -> h.commutator < 1.0e-1, r1.history)
        @test k < length(r1.history)
        @test !any(h -> h.diis_used, r1.history[(k + 1):end])
        @test stability(r1, oh, bs, m).stable
        @test r1.energy >= run_scf(U, oh, bs, m; options = SCFOptions(; tight..., newton_below = 1.0e-1)).energy - 1.0e-9
        basis == "sto-3g" && @test abs(r1.energy - run_scf(RO, oh, bs, m; options = SCFOptions(; tight...)).energy) <= 1.0e-10
    end
end

@testitem "newton: errors" setup = [Fixtures, NewtonRef] begin
    using QuantumEngine.SCF: SCFState, SCFOptions, RestrictedReference, UnrestrictedReference, RestrictedOpenReference, HartreeFock, PackedJK, WithField
    using StaticArrays: SVector
    bs = build_basis(oh, "6-31g")
    m = HartreeFock(PackedJK())
    o = SCFOptions(newton_below = 0.1)
    msg = "scf: newton_below = 0.1 needs an UnrestrictedReference or RestrictedOpenReference with HartreeFock"
    @test_throws msg SCFState(RestrictedReference(), Fixtures.water(), build_basis(Fixtures.water(), "sto-3g"), m; options = o)
    @test_throws msg SCFState(UnrestrictedReference(), oh, bs, WithField(m, SVector(0.0, 0.0, 0.01)); options = o)
    @test_throws msg SCFState(RestrictedOpenReference(), oh, bs, WithField(m, SVector(0.0, 0.0, 0.01)); options = o)
    close(SCFState(RestrictedOpenReference(), oh, bs, m; options = o))
    @test_throws "scf: newton_below with smearing = :fermi_dirac is not defined" SCFState(
        UnrestrictedReference(), oh, bs, m; options = SCFOptions(newton_below = 0.1, smearing = :fermi_dirac, smearing_width = 0.01),
    )
end

# In a solvent the Hessian product holds the response of the surface charges: it is the second derivative
# of the solvated energy, and the one without that response is not.
@testitem "newton: hessian in a solvent" setup = [NewtonRef] begin
    using QuantumEngine.SCF: SCF, UnrestrictedReference, RestrictedOpenReference, HartreeFock, PackedJK, WithSolvation, SolvationOptions, orbital_hessian_product!
    using LinearAlgebra: dot
    method = WithSolvation(HartreeFock(PackedJK()), SolvationOptions(; model = :cpcm))
    for ref in (UnrestrictedReference(), RestrictedOpenReference())
        st = perturbed_state(0.05; ref, method)
        ws, g = newton_point(st)
        κ = sin.(1.0:length(g))
        X = SCF._newton_generators(st, ws, κ)
        E(h) = energy_along(st, X, h)
        h = 1.0e-3
        δE = 100 * eps() * abs(E(0.0))
        q = dot(κ, orbital_hessian_product!(zeros(length(g)), ws, κ))
        D2(h) = (E(h) - 2E(0.0) + E(-h)) / h^2
        bound = 2 * (abs(D2(2h) - D2(h)) / 3 + 4δE / h^2)
        @test abs(q - D2(h)) <= bound
        # The response is far above the bound: without it the product fails the comparison.
        fill!(only(st.builder.pcm).factor, 0)
        for i in axes(only(st.builder.pcm).factor, 1)
            only(st.builder.pcm).factor[i, i] = 1.0e12
        end
        only(st.builder.pcm).pivots .= eachindex(only(st.builder.pcm).pivots)
        @test abs(dot(κ, orbital_hessian_product!(zeros(length(g)), ws, κ)) - q) > 10 * bound
        close(st)
    end
end
