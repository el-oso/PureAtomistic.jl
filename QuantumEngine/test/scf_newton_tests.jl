# The Newton iteration of an unrestricted Hartree–Fock run (`newton_below`): the orbital gradient
# against the energy slope, the conjugate-gradient step against the exact Newton step of the dense
# Hessian, a whole run against the Roothaan–DIIS run, the refusals, and the StrictMode proofs and
# allocation of its kernels. OH (1.83 bohr, doublet) in 6-31G is the open shell.

@testmodule NewtonRef begin
    using QuantumEngine
    using QuantumEngine.SCF: SCF, SCFState, UnrestrictedReference, HartreeFock, PackedJK, SCFOptions, scf_step!, fock!, density!,
        orbital_hessian_product!
    using LinearAlgebra

    export oh, unconverged_state, perturbed_state, newton_point, dense_hessian, energy_along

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
    function perturbed_state(scale = 0.01; ref = UnrestrictedReference())
        o = SCFOptions(max_iterations = 200, energy_tol = 1.0e-10, commutator_tol = 1.0e-8, density_tol = 1.0e-9)
        cation = Molecule(
            [Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.0, 1.43, 1.1]), Atom("H", [0.0, -1.43, 1.1])]; charge = 1, multiplicity = 2,
        )
        st = SCFState(ref, cation, build_basis(cation, "sto-3g"), HartreeFock(PackedJK()); options = o)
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

    "The dense matrix of the Hessian products of `ws`, from its unit vectors."
    function dense_hessian(ws)
        m = length(ws.diagonal)
        H = zeros(m, m)
        e = zeros(m)
        for j in 1:m
            e[j] = 1
            orbital_hessian_product!(view(H, :, j), ws, e)
            e[j] = 0
        end
        return H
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

@testitem "newton: step is the newton step of the dense hessian" setup = [Fixtures, NewtonRef] begin
    using LinearAlgebra
    using QuantumEngine.SCF: SCF, UnrestrictedReference, RestrictedOpenReference
    for ref in (UnrestrictedReference(), RestrictedOpenReference())
        st = perturbed_state(; ref)
        ws, g0 = newton_point(st)
        m = length(g0)
        H = dense_hessian(ws)
        @test norm(H - H') <= 1.0e-10 * norm(H)
        λ = eigvals(Symmetric(H))
        @test λ[1] > 0
        x, r, z, p, Hp = ntuple(_ -> zeros(m), 5)
        # Gradients of two sizes: the step of the stopping rule ‖Hx + g‖ ≤ min(½, √‖g‖) ‖g‖ (to the drift
        # of the recursive residual: each of k products rounds eps ‖H‖ ‖x‖) is within ‖Hx + g‖ / λmin of
        # the exact Newton step −H⁻¹ g, because x − x* = H⁻¹ (Hx + g). The small gradient (‖x‖ well inside
        # the trust radius) is solved to a relative residual of its √‖g‖ ≈ 1e-6.
        for scale in (1.0, 1.0e-6)
            g = scale * g0
            exact = -(Symmetric(H) \ g)
            products = SCF._newton_cg!(x, r, z, p, Hp, ws, g, m)
            @test 1 <= products <= m
            gn = norm(g)
            res = norm(H * x + g)
            @test norm(x) <= SCF.NEWTON_RADIUS * (1 + 1.0e-12)
            @test res <= min(1 / 2, sqrt(gn)) * gn + products * eps() * opnorm(H) * norm(x)
            @test norm(x - exact) <= (res + eps() * opnorm(H) * norm(exact)) / λ[1]
        end
        close(st)
    end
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

# At a point with an indefinite Hessian (OH after three Roothaan–DIIS iterations) the step is a
# descent step on the boundary of the trust region.
@testitem "newton: indefinite hessian gives a descent step" setup = [Fixtures, NewtonRef] begin
    using LinearAlgebra
    using QuantumEngine.SCF: SCF
    st = unconverged_state()
    ws, g = newton_point(st)
    m = length(g)
    @test eigvals(Symmetric(dense_hessian(ws)))[1] < 0
    x, r, z, p, Hp = ntuple(_ -> zeros(m), 5)
    SCF._newton_cg!(x, r, z, p, Hp, ws, g, m)
    @test sum(g .* x) < 0
    @test norm(x) <= SCF.NEWTON_RADIUS * (1 + 1.0e-12)
    close(st)
end

# A run switched to Newton steps ends on the Roothaan–DIIS energy and the same stable state (OH in
# STO-3G, which the Roothaan–DIIS run converges), and every iteration after the switch is a Newton
# step (no DIIS). OH in 6-31G stalls at a commutator of 5e-4 under Roothaan–DIIS in 100 iterations;
# the Newton run converges to a stable state.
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

@testitem "newton: boundary step" begin
    using QuantumEngine.SCF: SCF
    x, p = [0.1, 0.0, 0.2], [1.0, 2.0, -1.0]
    τ = SCF._boundary_step(x, p, 0.5)
    @test τ > 0
    @test sum(abs2, x .+ τ .* p) ≈ 0.25 rtol = 1.0e-14
end

# StrictMode proofs of the new functions on their concrete signatures, and allocation of the kernels.
@testitem "newton: kernels are allocation-free and strict" tags = [:checks] setup = [Fixtures, NewtonRef] begin
    using QuantumEngine.SCF: SCF, SCFOptions, UnrestrictedReference, RestrictedReference, RestrictedOpenReference, HartreeFock, PackedJK, WithField
    using StrictModeTest: test_signatures, @test_noalloc
    st = unconverged_state()
    ws, g = newton_point(st)
    m = length(g)
    x, r, z, p, Hp = ntuple(_ -> zeros(m), 5)
    SCF._newton_cg!(x, r, z, p, Hp, ws, g, m)
    @test (@test_noalloc SCF._newton_cg!(x, r, z, p, Hp, ws, g, m)) isa Int
    SCF._orbital_gradient!(g, ws, st.F)
    @test (@test_noalloc SCF._orbital_gradient!(g, ws, st.F)) === g
    V, W = Vector{Float64}, typeof(ws)
    M = typeof(st.builder)
    O = SCFOptions{Float64}
    sigs = Any[
        (SCF._newton_cg!, (V, V, V, V, V, W, V, Int)),
        (SCF._orbital_gradient!, (V, W, typeof(st.F))),
        (SCF._newton_iterate, (typeof(st),)),
        (SCF._newton_due, (typeof(st),)),
        (SCF._boundary_step, (V, V, Float64)),
        (SCF._rotate, (typeof(st.C), typeof(st.C), Float64)),
        (SCF._newton_components, (typeof(st), typeof(st.P), SCF.EnergyComponents{Float64})),
        (SCF._stability_workspace, (M, Symbol, typeof(st.F), typeof(st.C), typeof(st.occ))),
        (SCF._generators, (typeof(st.C), typeof(st.occ), V)),
        (SCF._check_newton, (UnrestrictedReference, HartreeFock{PackedJK}, O)),
        (SCF._check_newton, (RestrictedReference, HartreeFock{PackedJK}, O)),
        (SCF._check_newton, (RestrictedOpenReference, HartreeFock{PackedJK}, O)),
        (SCF._newton_workspace, (typeof(st),)),
        (SCF._newton_generators, (typeof(st), W, V)),
        (SCF._newton_commutator!, (typeof(st),)),
    ]
    # The restricted open-shell instantiations.
    sr = perturbed_state(; ref = RestrictedOpenReference())
    wr, gr = newton_point(sr)
    @test (@test_noalloc SCF._orbital_gradient!(gr, wr, sr.F)) === gr
    @test (@test_noalloc SCF._rohf_rotation!(wr.X, gr, wr.nc, wr.nc + wr.no)) === wr.X
    Mr, Wr, Mat = typeof(sr.builder), typeof(wr), Matrix{Float64}
    append!(
        sigs, Any[
            (SCF._orbital_gradient!, (V, Wr, typeof(sr.F))),
            (SCF._newton_iterate, (typeof(sr),)),
            (SCF._newton_due, (typeof(sr),)),
            (SCF._rotate, (typeof(sr.C), Mat, Float64)),
            (SCF._newton_components, (typeof(sr), typeof(sr.P), SCF.EnergyComponents{Float64})),
            (SCF._newton_workspace, (typeof(sr),)),
            (SCF._newton_generators, (typeof(sr), Wr, V)),
            (SCF._newton_commutator!, (typeof(sr),)),
            (SCF._rohf_workspace, (Mr, typeof(wr.u), typeof(sr.F), Mat, Int, Int)),
            (SCF._rohf_rotation!, (Mat, V, Int, Int)),
            (SCF._newton_cg!, (V, V, V, V, V, Wr, V, Int)),
        ],
    )
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    close(sr)
    close(st)
end
