# The full linear response of `Response`: Crawford's published roots, the two-level system in closed form,
# the paired iteration against the dense solver, the sum rule of the oscillator strengths, the
# static polarizability as a sum over states, and the refusal of an unstable reference.

# Every root of water, singlets and three times the triplets, against ten printed decimals, with the basis-set digits of the
# published values.
@testitem "rpa: crawford" setup = [Crawford, TDARef] begin
    t = Crawford.VALUES["water"]
    run = converged(crawford_molecule(t); basis = "sto-3g-emsl")
    o = (; nstates = 10, solver = :dense, method = :rpa)
    S, Tr = states(run; o...), states(run; o..., triplets = true)
    all_roots = sort!([[e.energy for e in S]; repeat([e.energy for e in Tr], 3)])
    println("rpa: crawford, largest difference ", maximum(abs, all_roots .- t["rpa"]))
    @test maximum(abs, all_roots .- t["rpa"]) <= 1.0e-8
    for (dense, triplets) in ((S, false), (Tr, true))
        low = states(run; nstates = 5, triplets, method = :rpa)
        @test maximum(abs(a.energy - b.energy) for (a, b) in zip(low, dense)) <= 1.0e-8
        for e in low
            @test sum(abs2, e.amplitudes_X[1]) - sum(abs2, e.amplitudes_Y[1]) ≈ 1 atol = 1.0e-10
        end
    end
end

# Each root lies below the Tamm–Dancoff root of the same place.
@testitem "rpa: below tda" setup = [Fixtures, TDARef] begin
    run = converged(Fixtures.water())
    for triplets in (false, true)
        a = states(run; nstates = 10, solver = :dense, triplets, method = :rpa)
        b = states(run; nstates = 10, solver = :dense, triplets)
        @test all(x.energy <= y.energy + 1.0e-12 for (x, y) in zip(a, b))
        @test any(x.energy < y.energy - 1.0e-4 for (x, y) in zip(a, b))
    end
end

# The degenerate roots of methane against a dense diagonalization of `(A − B)(A + B)`, built from the products with the unit
# vectors, by the general eigensolver: at the rounding `m eps ‖A − B‖ ‖A + B‖` of `ω²`, carried to `ω`.
@testitem "rpa: degenerate" setup = [Crawford, TDARef] begin
    using QuantumEngine.Response: ResponseOperator
    using QuantumEngine.SCF: products!
    using LinearAlgebra: eigvals, norm, I
    r, b, mol, bs = run = converged(crawford_molecule(Crawford.VALUES["methane"]))
    for triplets in (false, true)
        op = ResponseOperator(r, b, mol, bs; triplet = triplets, nmax = 20)
        P, M = products!(zeros(20, 20), zeros(20, 20), op, Matrix(1.0I, 20, 20))
        close(op)
        λ = sqrt.(sort!(real.(eigvals(M * P))))
        e = states(run; nstates = 12, tol = 1.0e-9, triplets, method = :rpa)
        bound = 20 * eps() * norm(M) * norm(P) / (2 * λ[1])
        d = maximum(abs(x.energy - y) for (x, y) in zip(e, λ))
        println("rpa: degenerate, largest difference ", d, ", bound ", bound)
        @test d <= bound
    end
end

# H2/STO-3G: `ω² = (A − B)(A + B)` with `A = Δε + 2K − J`, `B = K` (singlet) and `A = Δε − J`, `B = −K` (triplet), and
# `X ± Y = ((A − B)/(A + B))^{±1/4}`. At 4 bohr `A + B` of the triplet is negative: no real root.
@testitem "rpa: two level" setup = [Fixtures, TDARef] begin
    using QuantumEngine.Integrals: MDEngine, mo_eri_ovov, mo_eri_oovv
    using QuantumEngine.Errors: NumericalError
    using QuantumEngine.Response: _paired_states
    r, b, mol, bs = run = converged(Fixtures.h2())
    C, ε = r.mo_coefficients[1], r.mo_energies[1]
    g, u, eng = C[:, 1:1], C[:, 2:2], MDEngine(bs)
    K, J, Δε = only(mo_eri_ovov(eng, g, u)), only(mo_eri_oovv(eng, g, u)), ε[2] - ε[1]
    for solver in (:dense, :davidson)
        s = only(states(run; nstates = 1, method = :rpa, solver))
        A, B = Δε + 2K - J, K
        @test s.energy ≈ sqrt((A - B) * (A + B)) atol = 1.0e-12
        q = ((A - B) / (A + B))^0.25
        @test abs(only(s.amplitudes_X[1] + s.amplitudes_Y[1])) ≈ q atol = 1.0e-12
        @test abs(only(s.amplitudes_X[1] - s.amplitudes_Y[1])) ≈ 1 / q atol = 1.0e-12
        @test only(states(run; nstates = 1, method = :rpa, solver, triplets = true)).energy ≈ sqrt((Δε - J - K) * (Δε - J + K)) atol = 1.0e-12
    end
    far = converged(Molecule([Atom("H", [0.0, 0.0, -2.0]), Atom("H", [0.0, 0.0, 2.0])]))
    for solver in (:dense, :davidson)
        @test_throws NumericalError states(far; nstates = 1, method = :rpa, triplets = true, solver)
        @test_throws "the self-consistent field result is unstable" states(far; nstates = 1, method = :rpa, triplets = true, solver)
    end
    @test only(states(far; nstates = 1, method = :rpa)).energy > 0
    # Which matrix is not positive is named.
    @test_throws "response: A − B of the linear response" _paired_states([1.0 0; 0 1], [1.0 0; 0 -1], 1)
    @test_throws "response: A + B of the linear response" _paired_states([-1.0 0; 0 1], [1.0 0; 0 1], 1)
end

# Over the full spectrum, in any basis: `Σ_n f_n = (4/3) Σ_k μ_kᵀ (A − B) μ_k` (Thomas, Reiche and Kuhn), with `μ_k` the
# virtual–occupied blocks of the dipole, since `Σ_n ω_n (X + Y)_n (X + Y)_nᵀ = A − B`; and `Σ_n f_n / ω_n²` is a third of the trace of
# the static polarizability, `4 μ_kᵀ (A + B)⁻¹ μ_k` summed over `k`.
@testitem "rpa: sums over states" setup = [Fixtures, TDARef] begin
    using QuantumEngine.Integrals: dipole
    using QuantumEngine.Response: ResponseOperator, polarizability
    using QuantumEngine.SCF: products!
    using LinearAlgebra: tr
    r, b, mol, bs = run = converged(Fixtures.water())
    e = states(run; nstates = 10, method = :rpa, solver = :dense)
    C = r.mo_coefficients[1]
    μ = reduce(hcat, [vec(C[:, 6:7]' * D * C[:, 1:5]) for D in dipole(bs)])
    op = ResponseOperator(r, b, mol, bs; nmax = 3)
    ApB, AmB = products!(zeros(10, 3), zeros(10, 3), op, μ)
    close(op)
    @test sum(s.oscillator_strength for s in e) ≈ 4 / 3 * sum(μ .* AmB) rtol = 1.0e-10
    α = polarizability(run...; tol = 1.0e-10)
    @test sum(s.oscillator_strength / s.energy^2 for s in e) ≈ tr(α) / 3 rtol = 1.0e-8
end

# A subspace too small for the iteration restarts and gives the same roots.
@testitem "rpa: restart" setup = [Fixtures, TDARef] begin
    using QuantumEngine.Response: ResponseOperator, _paired_davidson
    r, b, mol, bs = run = converged(Fixtures.water(); basis = "6-31g")
    ref = [e.energy for e in states(run; nstates = 2, method = :rpa, solver = :dense)]
    op = ResponseOperator(r, b, mol, bs; nmax = 8)
    # The subspace holds 12 vectors and the iteration needs more products than that.
    @test_throws "response: not converged within 12 products" _paired_davidson(op, 2, 1.0e-7, 12, 12)
    ω, R, L = _paired_davidson(op, 2, 1.0e-7, 1000, 12)
    close(op)
    @test maximum(abs, ω .- ref) <= 1.0e-10
    @test R' * L ≈ [1 0; 0 1] atol = 1.0e-10
end

# Without exact exchange `A − B` is `ε_a − ε_i`, no exchange matrix is formed, and with two workers, one for the kernel, the products are
# the same up to the order of the sums over the grid.
@testitem "rpa: pure functional" setup = [Fixtures, TDARef] begin
    using QuantumEngine.Response: ResponseOperator
    using QuantumEngine.SCF: products!, orbital_difference_product!
    r, b, mol, bs = run = converged(Fixtures.h2(); xc = :lda)
    op = ResponseOperator(r, b, mol, bs; nmax = 1)
    ApB, AmB = products!(zeros(1, 1), zeros(1, 1), op, ones(1, 1))
    Δε = r.mo_energies[1][2] - r.mo_energies[1][1]
    @test only(AmB) == Δε
    fill!(op.rws.v.K, NaN)
    @test only(orbital_difference_product!((zeros(1, 1, 1),), op.rws, (ones(1, 1, 1),))[1]) == Δε
    @test all(isnan, op.rws.v.K)
    X = ones(1, 1, 1)
    @test_throws "scf: the block products need Y and X that share no memory" orbital_difference_product!((X,), op.rws, (X,))
    close(op)
    @test only(states(run; nstates = 1, method = :rpa)).energy ≈ sqrt(Δε * only(ApB)) atol = 1.0e-12
    if Threads.nthreads() >= 2
        op = ResponseOperator(r, b, mol, bs; nmax = 1, nworkers = 2)
        two, _ = products!(zeros(1, 1), zeros(1, 1), op, ones(1, 1))
        close(op)
        @test only(two) ≈ only(ApB) rtol = 1.0e-13
    end
end

# The two solvers for a pure, a hybrid and a meta-GGA functional, restricted, and for an open shell.
@testitem "rpa: dense" tags = [:checks] setup = [Fixtures, TDARef] begin
    using QuantumEngine.SCF: UnrestrictedReference
    water = Fixtures.water()
    for xc in (nothing, :pbe, :pbe0, :tpss), triplets in (false, true)
        run = converged(water; xc, basis = isnothing(xc) ? "6-31g" : "sto-3g")
        a, b = states(run; nstates = 6, method = :rpa, solver = :dense, triplets), states(run; nstates = 6, method = :rpa, triplets)
        @test maximum(abs(x.energy - y.energy) for (x, y) in zip(a, b)) <= 1.0e-8
        @test maximum(abs(x.oscillator_strength - y.oscillator_strength) for (x, y) in zip(a, b)) <= 1.0e-6
    end
    run = converged(Fixtures.o2_triplet(); basis = "6-31g", ref = UnrestrictedReference())
    a, b = states(run; nstates = 6, method = :rpa, solver = :dense), states(run; nstates = 6, method = :rpa)
    @test maximum(abs(x.energy - y.energy) for (x, y) in zip(a, b)) <= 1.0e-8
end

# At canonical orbitals the triplet Hessian is four times `A + B` of the triplet excitations, so their lowest eigenvalues have one
# sign, and the full linear response is refused exactly where the stability analysis finds the instability.
@testitem "ks stability: tddft link" tags = [:checks] setup = [Fixtures, StabRef, StabKS] begin
    using QuantumEngine.SCF: RestrictedReference, stability, products!, SCFOptions
    using QuantumEngine.Response: ResponseOperator, tddft, TDOptions
    using QuantumEngine.Errors: NumericalError
    using LinearAlgebra: Symmetric, eigvals, I
    for (d, stable) in ((1.4, true), (6.0, false))
        mol = Molecule([Atom("H", [0.0, 0.0, -d / 2]), Atom("H", [0.0, 0.0, d / 2])])
        r, st, bs, m = ks_state(RestrictedReference(), mol, :lda; basis = "6-31g", options = SCFOptions(; energy_tol = 1.0e-10, commutator_tol = 1.0e-9, max_iterations = 300))
        close(st)
        op = ResponseOperator(r, st.builder, mol, bs; triplet = true, nmax = 3)
        P, _ = products!(zeros(3, 3), zeros(3, 3), op, Matrix(1.0I, 3, 3))
        close(op)
        λ = eigvals(Symmetric((P + P') / 2))[1]
        rep = stability(r, mol, bs, m; kind = :rhf_triplet, tol = 1.0e-8)
        @test rep.stable == stable == (λ > 0)
        @test rep.eigenvalues[1] ≈ 4λ atol = 1.0e-6
        o = TDOptions(; nstates = 1, method = :rpa, triplets = true)
        stable ? (@test only(tddft(r, st.builder, mol, bs; options = o)).energy > 0) : @test_throws NumericalError tddft(r, st.builder, mol, bs; options = o)
    end
end
