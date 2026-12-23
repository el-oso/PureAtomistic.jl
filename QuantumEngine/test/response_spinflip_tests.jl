# The spin-flip excitations of `Response`: the operator against the molecular-orbital integrals, H2/STO-3G from its
# triplet in closed form, `⟨S²⟩` from determinants, the oracle's energies, and a functional without exact exchange.

@testitem "spin flip: dense" setup = [Fixtures, TDARef] begin
    using QuantumEngine.SCF: UnrestrictedReference, PackedJK, DirectJK, RIJ, RIJK, RIK, SCF
    using QuantumEngine.Integrals: MDEngine, mo_eri_oovv, ri_exchange_density!
    using LinearAlgebra: Symmetric, eigvals
    mol = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.3, 0.5, 1.7])]; multiplicity = 2)
    aux = aux_basis(mol)
    U = UnrestrictedReference()
    r, b, _, bs = converged(mol; ref = U)
    na, nb, n = r.n_alpha, r.n_beta, bs.nao
    Co, Cv = r.mo_coefficients[1][:, 1:na], r.mo_coefficients[2][:, (nb + 1):n]
    G = mo_eri_oovv(MDEngine(bs), Co, Cv)
    nv = n - nb
    A = zeros(na * nv, na * nv)
    for j in 1:na, d in 1:nv, i in 1:na, a in 1:nv
        p, q = a + (i - 1) * nv, d + (j - 1) * nv
        A[p, q] = (p == q) * (r.mo_energies[2][nb + a] - r.mo_energies[1][i]) - G[i, j, a, d]
    end
    λ = eigvals(Symmetric(A))
    for solver in (:dense, :davidson)
        e = states((r, b, mol, bs); nstates = 5, method = :spin_flip, solver)
        @test maximum(abs(x.energy - y) for (x, y) in zip(e, λ)) <= 1.0e-10
        @test all(x -> x.spin === :spin_flip && isempty(x.amplitudes_X[2]) && iszero(x.oscillator_strength), e)
    end
    # On every path the matrix is that of the path's own exchange, projected here on the run's own orbitals: exact integrals
    # on `DirectJK` and `RIJ`, the fitted exchange of each pair density on `RIJK` and `RIK`.
    for path in (DirectJK(), RIJ(aux), RIJK(aux), RIK(aux))
        rp, bp, _, _ = run = converged(mol; ref = U, path)
        Co, Cv = rp.mo_coefficients[1][:, 1:na], rp.mo_coefficients[2][:, (nb + 1):n]
        A = zeros(na * nv, na * nv)
        G = path isa Union{DirectJK, RIJ} ? mo_eri_oovv(MDEngine(bs), Co, Cv) : nothing
        for j in 1:na, d in 1:nv
            q = d + (j - 1) * nv
            if isnothing(G)
                K = ri_exchange_density!(zeros(n, n, 1), bp.ctx[1], reshape(Cv[:, d] * Co[:, j]', n, n, 1))
                A[:, q] = -vec(Cv' * K[:, :, 1] * Co)
            else
                A[:, q] = [-G[i, j, a, d] for i in 1:na for a in 1:nv]
            end
            A[q, q] += rp.mo_energies[2][nb + d] - rp.mo_energies[1][j]
        end
        λp = eigvals(Symmetric((A + A') / 2))
        for solver in (:dense, :davidson)
            e = states(run; nstates = 4, method = :spin_flip, solver)
            @test maximum(abs(x.energy - y) for (x, y) in zip(e, λp)) <= 1.0e-10
        end
    end
end

# H2/STO-3G from the triplet σ_g σ_u: two blocks of different symmetry. With
# J = (gg|uu) and K = (gu|gu), `{g → g, u → u}` has the matrix `K [1 −1; −1 1]`: 0, the `M_S = 0` partner of the
# reference, and 2K; `{g → u, u → g}` has `K − J ± Δ` on its diagonal and `−K` off it, plus the Coulomb terms.
@testitem "spin flip: h2 triplet" setup = [Fixtures, TDARef, NTORef] begin
    using QuantumEngine.SCF: UnrestrictedReference
    using QuantumEngine.Response: spin_square
    using QuantumEngine.Integrals: MDEngine, mo_eri_ovov, mo_eri_oovv, core_hamiltonian, overlap
    using LinearAlgebra: Symmetric, eigvals
    mol = Molecule(Fixtures.h2().atoms; multiplicity = 3)
    r, b, _, bs = run = converged(mol; ref = UnrestrictedReference())
    S = overlap(bs)
    # Symmetry fixes the orbitals.
    s = S[1, 2]
    g, u = reshape([1.0, 1.0] ./ sqrt(2 + 2s), 2, 1), reshape([1.0, -1.0] ./ sqrt(2 - 2s), 2, 1)
    eng, H = MDEngine(bs), core_hamiltonian(bs, mol)
    J, K = only(mo_eri_oovv(eng, g, u)), only(mo_eri_ovov(eng, g, u))
    Jg, Ju = only(mo_eri_oovv(eng, g, g)), only(mo_eri_oovv(eng, u, u))
    Δ = only(u' * H * u) - only(g' * H * g)
    λ = sort!([0.0; 2K; eigvals(Symmetric([Δ + Ju + K - J -K; -K -Δ + Jg + K - J]))])
    e = states(run; nstates = 4, method = :spin_flip, solver = :dense)
    println("spin flip: h2 ", [x.energy for x in e], " closed form ", λ)
    @test maximum(abs(x.energy - y) for (x, y) in zip(e, λ)) <= 1.0e-10
    # ⟨S²⟩ from the four determinants |p^α q^β⟩: the spatial function `ψ[p, q]` of the two electrons is a singlet when
    # it is symmetric and a triplet when it is antisymmetric, so ⟨S²⟩ = 2 ‖(ψ − ψᵀ)/2‖². The remaining α electron is the
    # one not excited: g → a leaves u^α a^β with the sign − of the order of the two.
    C = [g u]
    T(σ) = C' * S * r.mo_coefficients[σ]
    for x in e
        X = x.amplitudes_X[1]
        ψ = T(1) * [zeros(1, 2); X[:, 1]'] * T(2)' - T(1) * [X[:, 2]'; zeros(1, 2)] * T(2)'
        @test sum(abs2, ψ) ≈ 1 atol = 1.0e-9
        @test spin_square(x, r, S) ≈ 2 * sum(abs2, (ψ - ψ') / 2) atol = 1.0e-9
    end
    # 0 is the triplet; the states of the block gg and uu are singlets.
    zero_state = e[argmin([abs(x.energy) for x in e])]
    @test abs(zero_state.energy) <= 1.0e-10
    @test spin_square(zero_state, r, S) ≈ 2 atol = 1.0e-9
    @test count(x -> abs(spin_square(x, r, S)) <= 1.0e-9, e) == 3
    # Orbitals of other signs give the same ⟨S²⟩.
    flipped = NTORef.with_orbitals(r, (r.mo_coefficients[1] .* [-1.0 1.0], r.mo_coefficients[2] .* [1.0 -1.0]))
    f = states((flipped, b, mol, bs); nstates = 4, method = :spin_flip, solver = :dense)
    @test all(isapprox(spin_square(x, flipped, S), spin_square(y, r, S); atol = 1.0e-9) for (x, y) in zip(f, e))
end

# `⟨S²⟩` of the spin-flip states of the H3 doublet, whose α and β orbitals differ and which has occupied β and virtual α orbitals, against the operator
# `S² = S₋S₊ + S_z(S_z + 1)` on the 64 determinants of three orthonormal orbitals, built from creation matrices. The oracle's expression
# (`scf/tddft.rs:141-175`) matches open α and β orbitals by index without their overlap; on the H2 triplet it changes with the sign of an
# orbital, which `⟨S²⟩` does not.
@testitem "spin flip: s2" setup = [Fixtures, TDARef, NTORef] begin
    using QuantumEngine.SCF: UnrestrictedReference
    using QuantumEngine.Response: spin_square
    using QuantumEngine.Integrals: overlap
    using LinearAlgebra: Symmetric, eigen, Diagonal, I, kron, dot, norm
    r, b, mol, bs = run = converged(Fixtures.h3_reactant(); ref = UnrestrictedReference())
    S = overlap(bs)
    # Creation operators of the modes 1:3 (α) and 4:6 (β), Jordan–Wigner.
    Z, up = [1.0 0; 0 -1], [0.0 0; 1 0]
    create = [reduce(kron, [k < m ? Z : k == m ? up : [1.0 0; 0 1] for k in 1:6]) for m in 1:6]
    E = eigen(Symmetric(S))
    root = E.vectors * Diagonal(sqrt.(E.values)) * E.vectors'
    # Creation operators of the molecular orbitals of spin σ.
    orbital(σ, p) = sum((root * r.mo_coefficients[σ])[k, p] * create[k + 3 * (σ - 1)] for k in 1:3)
    vacuum = [1.0; zeros(63)]
    Φ = orbital(1, 1) * orbital(1, 2) * orbital(2, 1) * vacuum
    raise = sum(create[k] * create[k + 3]' for k in 1:3)
    Sz = sum((create[k] * create[k]' - create[k + 3] * create[k + 3]') / 2 for k in 1:3)
    S2 = raise' * raise + Sz * (Sz + I)
    @test r.n_alpha == 2 && r.n_beta == 1
    for e in states(run; nstates = 4, method = :spin_flip, solver = :dense)
        X = e.amplitudes_X[1]
        Ψ = sum(X[a, i] * orbital(2, 1 + a) * orbital(1, i)' * Φ for a in 1:2, i in 1:2)
        @test norm(Ψ) ≈ 1 atol = 1.0e-9
        @test spin_square(e, r, S) ≈ dot(Ψ, S2, Ψ) atol = 1.0e-9
    end
    # The oracle's expression for two α electrons and no β one: `(X_11 + X_22)²`.
    t, tb, tm, tbs = trun = converged(Molecule(Fixtures.h2().atoms; multiplicity = 3); ref = UnrestrictedReference())
    flipped = NTORef.with_orbitals(t, (t.mo_coefficients[1] .* [-1.0 1.0], t.mo_coefficients[2]))
    of_oracle(e) = (e.amplitudes_X[1][1, 1] + e.amplitudes_X[1][2, 2])^2
    o = (; nstates = 4, method = :spin_flip, solver = :dense)
    x, y = states(trun; o...), states((flipped, tb, tm, tbs); o...)
    @test maximum(abs(spin_square(p, t, overlap(tbs)) - spin_square(q, flipped, overlap(tbs))) for (p, q) in zip(x, y)) <= 1.0e-9
    @test maximum(abs(of_oracle(p) - of_oracle(q)) for (p, q) in zip(x, y)) > 1
end

@testitem "spin flip: errors" setup = [Fixtures, TDARef] begin
    using QuantumEngine.SCF: UnrestrictedReference
    using QuantumEngine.Response: spin_square, TDOptions
    using QuantumEngine.Integrals: overlap
    r, b, mol, bs = run = converged(Fixtures.h2())
    @test_throws "response: spin-flip excitations take an unrestricted result with more α than β electrons" states(run; method = :spin_flip)
    u = converged(Fixtures.h2(); ref = UnrestrictedReference())
    @test_throws "response: spin-flip excitations take an unrestricted result with more α than β electrons" states(u; method = :spin_flip)
    @test_throws "response: spin_flip_exchange must be finite" TDOptions(; spin_flip_exchange = Inf)
    @test_throws "response: spin_square takes a spin-flip state, got a :unrestricted state" spin_square(states(u; nstates = 1)[1], u[1], overlap(bs))
end

# A functional without exact exchange: the fraction must be given, and the matrix is then the orbital-energy
# differences minus that fraction of the exchange.
@testitem "spin flip: pure functional" setup = [Fixtures, TDARef] begin
    using QuantumEngine.SCF: UnrestrictedReference
    using QuantumEngine.Integrals: MDEngine, mo_eri_oovv
    using LinearAlgebra: Symmetric, eigvals
    mol = Fixtures.h3_reactant()
    r, b, _, bs = run = converged(mol; xc = :lda, ref = UnrestrictedReference())
    @test_throws "give the fraction as spin_flip_exchange" states(run; method = :spin_flip)
    G = mo_eri_oovv(MDEngine(bs), r.mo_coefficients[1][:, 1:2], r.mo_coefficients[2][:, 2:3])
    A = [((a, i) == (d, j)) * (r.mo_energies[2][1 + a] - r.mo_energies[1][i]) - 0.5 * G[i, j, a, d] for (a, i) in vec(collect(Iterators.product(1:2, 1:2))), (d, j) in vec(collect(Iterators.product(1:2, 1:2)))]
    e = states(run; nstates = 4, method = :spin_flip, spin_flip_exchange = 0.5)
    @test maximum(abs(x.energy - y) for (x, y) in zip(e, eigvals(Symmetric(A)))) <= 1.0e-10
    f = states(run; nstates = 4, method = :spin_flip, spin_flip_exchange = 0.0)
    @test [x.energy for x in f] ≈ sort!([r.mo_energies[2][1 + a] - r.mo_energies[1][i] for a in 1:2 for i in 1:2])
end

# The oracle's spin-flip energies of the O2 triplet, ten states: every one lies 2.9e-4 to 3.3e-4 eV below ours, and the cause is not
# established. The orbital energies of the oracle's unrestricted runs are not converged at `scf_convergence 1e-10`, which this
# capture uses: against its run at 1e-12 the valence and virtual ones move by up to 1.2e-5 Ha (o2_uhf_631g_1e10 and
# o2_uhf_631g_1e12), 3.3e-4 eV each. That is the size of the difference but no proof: our own run stopped by the oracle's rule moves the
# energies by 5e-6 eV only. The matrix is checked in "spin flip: dense" and the states in "spin flip: h2 triplet", both to 1e-10 Ha.
@testitem "spin flip: oracle" tags = [:checks] setup = [Fixtures, OracleHarness, TDARef] begin
    using QuantumEngine.SCF: UnrestrictedReference
    using QuantumEngine.Units: HARTREE_TO_EV
    using .OracleHarness: reference_vector, tolerance
    case = "o2_sf_631g"
    ref = reference_vector(case, "spin_flip_energies")
    e = states(converged(Fixtures.o2_triplet(); basis = "6-31g", ref = UnrestrictedReference()); nstates = 10, method = :spin_flip)
    d = [x.energy * HARTREE_TO_EV - y for (x, y) in zip(e, ref)]
    println("spin flip: oracle, ours − oracle (eV) ", d)
    @test length(e) == length(ref) == 10
    @test_broken maximum(abs, d) <= tolerance(case, "spin_flip_energies")
end
