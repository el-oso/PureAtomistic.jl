# Closed-shell CCSD of `Correlation`: the residual against `e^{−T} H e^T` in a space of determinants, full CI for two
# electrons, Crawford's and Fermi.jl's energies, the oracle, failures, element types and threads.

@testmodule CCRef begin
    using QuantumEngine
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, PackedJK, SCFOptions
    using QuantumEngine.Integrals: MDEngine, PackedERI
    using QuantumEngine.Correlation: FrozenCore, exact_mo_integrals
    using LinearAlgebra: dot, Symmetric
    using TOML

    export DetSpace, hamiltonian, single, double, exact_run, crawford, spin_orbital_triples, random_amplitudes, full_factors

    # The determinants of `n` α and `n` β electrons in `m` orbitals as products of occupation strings, and the operators
    # `a†_p a_q` of one spin on the strings, with their signs.
    struct DetSpace
        m::Int
        n::Int
        E::Matrix{Matrix{Float64}}      # E[p, q] on the strings of one spin
    end

    function DetSpace(m::Int, n::Int)
        strings = [s for s in 0:(2^m - 1) if count_ones(s) == n]
        index = Dict(s => k for (k, s) in enumerate(strings))
        E = [zeros(length(strings), length(strings)) for _ in 1:m, _ in 1:m]
        below(s, p) = count_ones(s & (2^(p - 1) - 1))
        for q in 1:m, p in 1:m, (k, s) in enumerate(strings)
            (s >> (q - 1)) & 1 == 1 || continue
            r = s ⊻ (1 << (q - 1))
            (r >> (p - 1)) & 1 == 0 || continue
            E[p, q][index[r | (1 << (p - 1))], k] = (-1)^(below(s, q) + below(r, p))
        end
        return DetSpace(m, n, E)
    end

    # A state is the matrix of its coefficients, α strings on the rows. The reference is the first string of each spin.
    reference(d::DetSpace) = (x = zeros(size(d.E[1, 1])); x[1, 1] = 1.0; x)
    combine(d::DetSpace, X) = sum(X[p, q] * d.E[p, q] for q in 1:d.m, p in 1:d.m)
    # `Σ_pq X_pq E_pq` of both spins on a state.
    spin_sum(A, x) = A * x + x * transpose(A)

    """
        hamiltonian(d, F, B) -> H

    The function that applies `Σ_pq h_pq E_pq + ½ Σ_pqrs (pq|rs)(E_pq E_rs − δ_qr E_ps)`, less its expectation value in the reference, with
    `(pq|rs) = Σ_P B[p, q, P] B[r, s, P]` and `h` the one-electron part whose Fock matrix is `F`.
    """
    function hamiltonian(d::DetSpace, F, B)
        m, occ = d.m, 1:d.n
        h = copy(F)
        for P in axes(B, 3)
            b = B[:, :, P]
            h .-= 2 * sum(b[i, i] for i in occ) .* b .- b[:, occ] * b[occ, :]
        end
        contraction = sum(B[:, :, P] * B[:, :, P] for P in axes(B, 3))
        one_body = combine(d, h .- contraction ./ 2)
        factors = [combine(d, B[:, :, P]) for P in axes(B, 3)]
        apply(x) = spin_sum(one_body, x) .+ sum(spin_sum(b, spin_sum(b, x)) for b in factors) ./ 2
        E0 = apply(reference(d))[1, 1]
        return x -> apply(x) .- E0 .* x
    end

    # `T = Σ t_i^a E_ai + ½ Σ t_ij^ab E_ai E_bj` on a state.
    function cluster(d::DetSpace, t1, t2, x)
        nv, no = size(t1)
        y = zero(x)
        for i in 1:no, a in 1:nv
            Eai = d.E[no + a, i]
            z = t1[a, i] .* x
            inner = sum(t2[a, i, b, j] .* d.E[no + b, j] for j in 1:no, b in 1:nv)
            z .+= spin_sum(inner, x) ./ 2
            y .+= spin_sum(Eai, z)
        end
        return y
    end

    function exponential(T, x)
        y, term = copy(x), x
        for n in 1:12
            term = T(term) ./ n
            all(iszero, term) && break
            y = y .+ term
        end
        return y
    end

    # `e^{−T} H e^T` on the reference.
    transformed(d, H, t1, t2) =
        exponential(x -> -cluster(d, t1, t2, x), H(exponential(x -> cluster(d, t1, t2, x), reference(d))))

    # The coefficients of the determinants `Φ_i^a` (α) and `Φ_ij^ab` (`i`, `a` α and `j`, `b` β) in a state.
    single(d, x, a, i) = dot(d.E[d.n + a, i] * reference(d), x)
    double(d, x, a, i, b, j) = dot(d.E[d.n + a, i] * reference(d) * transpose(d.E[d.n + b, j]), x)

    # The factors of all orbital pairs, occupied orbitals first.
    function full_factors(mo)
        nv, no, nq = size(mo.ov)
        B = zeros(no + nv, no + nv, nq)
        B[1:no, 1:no, :] = mo.oo
        B[(no + 1):end, (no + 1):end, :] = mo.vv
        B[(no + 1):end, 1:no, :] = mo.ov
        B[1:no, (no + 1):end, :] = permutedims(mo.ov, (2, 1, 3))
        return B
    end

    # Random amplitudes of size `s` with `t2[a, i, b, j] = t2[b, j, a, i]`.
    function random_amplitudes(rng, nv, no, s)
        x = randn(rng, nv, no, nv, no)
        return s .* randn(rng, nv, no), s .* (x .+ permutedims(x, (3, 4, 1, 2))) ./ 2
    end

    # The Hartree–Fock run and the exact MO factors of `mol`, `f` orbitals frozen.
    function exact_run(mol, basis, f; tol = 1.0e-12, paths = QuantumEngine.Basis.basis_search_paths())
        bs = build_basis(mol, basis; paths)
        r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = SCFOptions(energy_tol = tol, max_iterations = 200))
        eri = PackedERI(MDEngine(bs); memory_limit_bytes = 10^8)
        mo = exact_mo_integrals(eri, r.mo_coefficients[1], r.n_alpha, bs.nao - r.n_alpha; frozen = FrozenCore(f), memory_limit_bytes = 10^9)
        return r, mo
    end

    # Molecule and values of a case of `test/reference/crawford/values.toml`.
    function crawford(case)
        c = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "reference", "crawford", "values.toml"))[case]
        atoms = [(w = split(l); Atom(String(w[1]), parse.(Float64, w[2:4]))) for l in split(strip(c["geometry"]), '\n')]
        return Molecule(atoms), c
    end

    """
        spin_orbital_triples(ov, oo, vv, εo, εv, t1, t2) -> E

    E(T) by the spin-orbital expressions of Project 6 of the Crawford group's programming projects (the figures of
    its page), one connected and one disconnected amplitude at a time, for closed-shell amplitudes.
    """
    function spin_orbital_triples(ov, oo, vv, εo, εv, t1, t2)
        nv, no, nq = size(ov)
        flat(X) = reshape(X, :, nq)
        eri(X, Y) = reshape(flat(X) * transpose(flat(Y)), size(X, 1), size(X, 2), size(Y, 1), size(Y, 2))
        vvvo, ooov, vovo = eri(vv, ov), eri(oo, ov), eri(ov, ov)
        # Spin orbital p has the spatial orbital (p + 1) ÷ 2 and the spin of the parity of p.
        s(p) = (p + 1) ÷ 2
        δ(p, q) = isodd(p) == isodd(q)
        # ⟨ei||bc⟩, ⟨ma||jk⟩ and ⟨jk||bc⟩ of physicists' ⟨pq|rs⟩ = (pr|qs).
        eibc(e, i, b, c) = δ(e, b) * δ(i, c) * vvvo[s(e), s(b), s(c), s(i)] - δ(e, c) * δ(i, b) * vvvo[s(e), s(c), s(b), s(i)]
        majk(m, a, j, k) = δ(m, j) * δ(a, k) * ooov[s(m), s(j), s(a), s(k)] - δ(m, k) * δ(a, j) * ooov[s(m), s(k), s(a), s(j)]
        jkbc(j, k, b, c) = δ(j, b) * δ(k, c) * vovo[s(b), s(j), s(c), s(k)] - δ(j, c) * δ(k, b) * vovo[s(c), s(j), s(b), s(k)]
        τ1(i, a) = δ(i, a) * t1[s(a), s(i)]
        τ2(i, j, a, b) = δ(i, a) * δ(j, b) * t2[s(a), s(i), s(b), s(j)] - δ(i, b) * δ(j, a) * t2[s(b), s(i), s(a), s(j)]
        connected(i, j, k, a, b, c) = sum(τ2(j, k, a, e) * eibc(e, i, b, c) for e in 1:2nv) - sum(τ2(i, m, b, c) * majk(m, a, j, k) for m in 1:2no)
        disconnected(i, j, k, a, b, c) = τ1(i, a) * jkbc(j, k, b, c)
        # P(p/qr) f(pqr) = f(pqr) − f(qpr) − f(rqp)
        P(f, p, q, r) = f(p, q, r) - f(q, p, r) - f(r, q, p)
        PP(f, i, j, k, a, b, c) = P((i, j, k) -> P((a, b, c) -> f(i, j, k, a, b, c), a, b, c), i, j, k)
        E = 0.0
        # The summand is symmetric in (i, j, k) and in (a, b, c): 1/36 of the full sum is the sum over i < j < k, a < b < c.
        for k in 1:2no, j in 1:(k - 1), i in 1:(j - 1), c in 1:2nv, b in 1:(c - 1), a in 1:(b - 1)
            count(isodd, (i, j, k)) == count(isodd, (a, b, c)) || continue
            D = εo[s(i)] + εo[s(j)] + εo[s(k)] - εv[s(a)] - εv[s(b)] - εv[s(c)]
            tc = PP(connected, i, j, k, a, b, c)
            E += tc * (tc + PP(disconnected, i, j, k, a, b, c)) / D
        end
        return E
    end
end

# Class (b), STO-3G on exact integrals: water with one frozen orbital, eight electrons in six orbitals (225 determinants), and H3O+ without symmetry,
# with one frozen orbital, eight electrons in seven orbitals (1225 determinants), and with none, ten electrons in eight orbitals (3136 determinants). Random amplitudes and a
# random symmetric Fock matrix, so that every term of the equations to the fourth order in T₁ enters. The determinants know nothing of the closed-shell equations.
@testitem "ccsd: residual in determinants" setup = [Fixtures, CCRef] begin
    using QuantumEngine.Correlation: CCSDWorkspace, ccsd_residual!
    using Random: Xoshiro
    for (mol, f) in ((Fixtures.water(), 1), (Fixtures.h3o_plus(), 1), (Fixtures.h3o_plus(), 0))
        _, mo = exact_run(mol, "sto-3g", f)
        nv, no, _ = size(mo.ov)
        B = full_factors(mo)
        rng = Xoshiro(11)
        x = randn(rng, no + nv, no + nv)
        F = (x + x') / 2
        t1, t2 = random_amplitudes(rng, nv, no, 0.2)
        d = DetSpace(no + nv, no)
        y = CCRef.transformed(d, hamiltonian(d, F, B), t1, t2)
        ws = CCSDWorkspace{Float64}(mo)
        r1, r2 = similar(t1), similar(t2)
        E = ccsd_residual!(r1, r2, ws, mo, t1, t2, F)
        d1 = maximum(abs(r1[a, i] - single(d, y, a, i)) for i in 1:no, a in 1:nv)
        d2 = maximum(abs(r2[a, i, b, j] - double(d, y, a, i, b, j)) for j in 1:no, b in 1:nv, i in 1:no, a in 1:nv)
        # Class (c): measured 3.5e-14 for residuals of size 2.
        @test abs(E - y[1, 1]) < 1.0e-12
        @test d1 < 1.0e-12
        @test d2 < 1.0e-12
    end
end

# At the converged amplitudes of H3O+ (no symmetry) no single or double excitation is left in `e^{−T} H e^T |0⟩` with the Hartree–Fock Hamiltonian, and the
# reference component is the correlation energy: 1225 determinants with one frozen orbital, 3136 without.
@testitem "ccsd: converged in determinants" setup = [Fixtures, CCRef] begin
    using QuantumEngine.Correlation: FrozenCore, ccsd
    using LinearAlgebra: Diagonal
    for f in 0:1
        r, mo = exact_run(Fixtures.h3o_plus(), "sto-3g", f)
        cc = ccsd(r, mo; frozen = FrozenCore(f), energy_tol = 1.0e-12, residual_tol = 1.0e-10)
        nv, no, _ = size(mo.ov)
        d = DetSpace(no + nv, no)
        y = CCRef.transformed(d, hamiltonian(d, Matrix(Diagonal(r.mo_energies[1][(f + 1):end])), full_factors(mo)), cc.t1, cc.t2)
        # The iteration stops at 1e-12 in the energy and 1e-10 in the residual; the energy measured 4.9e-15.
        @test abs(y[1, 1] - cc.E_corr) < 1.0e-12
        @test all(abs(single(d, y, a, i)) < 1.0e-9 for i in 1:no, a in 1:nv)
        @test all(abs(double(d, y, a, i, b, j)) < 1.0e-9 for j in 1:no, b in 1:nv, i in 1:no, a in 1:nv)
        # Each limit holds on its own: a loose one for the energy does not end the iteration.
        @test ccsd(r, mo; frozen = FrozenCore(f), energy_tol = 1.0, residual_tol = 1.0e-10).residual <= 1.0e-10
    end
end

# Two electrons: CCSD is full CI, in one spatial orbital pair basis of m² singlet and triplet products.
@testitem "ccsd: h2 is full ci" setup = [Fixtures, CCRef] begin
    using QuantumEngine.Correlation: FrozenCore, ccsd, ccsd_t
    using LinearAlgebra: Diagonal, Symmetric, eigvals
    for basis in ("sto-3g", "6-31g")
        r, mo = exact_run(Fixtures.h2(), basis, 0)
        nv = size(mo.ov, 1)
        m = nv + 1
        B = zeros(m, m, size(mo.ov, 3))
        B[1, 1, :] = mo.oo[1, 1, :]
        B[2:m, 1, :] = mo.ov[:, 1, :]
        B[1, 2:m, :] = mo.ov[:, 1, :]
        B[2:m, 2:m, :] = mo.vv
        g(p, q, s, t) = sum(B[p, q, :] .* B[s, t, :])
        h = [(p == q) * r.mo_energies[1][p] - 2 * g(p, q, 1, 1) + g(p, 1, 1, q) for p in 1:m, q in 1:m]
        # ⟨pq|H|st⟩ of the products φ_p(1) φ_q(2).
        H = [h[p, s] * (q == t) + (p == s) * h[q, t] + g(p, s, q, t) for (p, q) in Iterators.product(1:m, 1:m) |> collect |> vec, (s, t) in Iterators.product(1:m, 1:m) |> collect |> vec]
        E = minimum(eigvals(Symmetric(H))) - H[1, 1]
        cc = ccsd(r, mo; frozen = FrozenCore(0), energy_tol = 1.0e-12, residual_tol = 1.0e-10)
        @test abs(cc.E_corr - E) < 1.0e-10    # class (c): measured 2.7e-12
        @test iszero(ccsd_t(cc, r, mo; frozen = FrozenCore(0)))
    end
end

# Water with the basis-set digits of the published values, which gives their self-consistent field energy; for methane those
# digits are not known (the published kinetic-energy integrals of carbon differ by 2e-6 from ours), so its
# self-consistent field energy is not compared, and the correlation energies, which depend less on them, are.
@testitem "ccsd: crawford" setup = [CCRef] begin
    using QuantumEngine.Correlation: FrozenCore, ccsd, ccsd_t
    for case in ("water", "methane")
        mol, ref = crawford(case)
        dir = joinpath(pkgdir(QuantumEngine), "test", "reference", "crawford")
        r, mo = case == "water" ? exact_run(mol, "sto-3g-emsl", 0; paths = [dir]) : exact_run(mol, "sto-3g", 0)
        cc = ccsd(r, mo; frozen = FrozenCore(0), energy_tol = 1.0e-12, residual_tol = 1.0e-10)
        t = ccsd_t(cc, r, mo; frozen = FrozenCore(0))
        println("ccsd: crawford ", case, ", differences ", (r.energy - ref["scf"], cc.E_corr - ref["ccsd"], t - ref["triples"]))
        case == "water" && @test abs(r.energy - ref["scf"]) < 1.0e-10
        @test abs(cc.E_corr - ref["ccsd"]) < 1.0e-8
        @test abs(t - ref["triples"]) < 1.0e-9
    end
end

@testitem "ccsd: fermi" setup = [Fixtures, CCRef] begin
    using TOML
    using QuantumEngine.Correlation: FrozenCore, ccsd, ccsd_t
    ref = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "reference", "fermi", "energies.toml"))["cc"]["water_rhf_631g"]
    for f in (0, 1)
        r, mo = exact_run(Fixtures.water(), "6-31g", f)
        cc = ccsd(r, mo; frozen = FrozenCore(f), energy_tol = 1.0e-12, residual_tol = 1.0e-10)
        t = ccsd_t(cc, r, mo; frozen = FrozenCore(f))
        # Class (c): measured 3.4e-12 and 2.0e-13; Fermi.jl stops at 1e-10.
        @test abs(cc.E_corr - ref["fermi_ccsd_correlation_frozen$f"]) < 1.0e-10
        @test abs(t - ref["fermi_triples_frozen$f"]) < 1.0e-11
    end
end

# Random closed-shell amplitudes on the exact STO-3G integrals of water (one frozen orbital) and of H3O+ without symmetry (one and none).
@testitem "triples: spin orbitals" setup = [Fixtures, CCRef] begin
    using QuantumEngine.Correlation: FrozenCore, ccsd_t
    using Random: Xoshiro
    for (mol, f) in ((Fixtures.water(), 1), (Fixtures.h3o_plus(), 1), (Fixtures.h3o_plus(), 0))
        r, mo = exact_run(mol, "sto-3g", f)
        nv, no, _ = size(mo.ov)
        t1, t2 = random_amplitudes(Xoshiro(4), nv, no, 0.1)
        ε = r.mo_energies[1]
        E = spin_orbital_triples(mo.ov, mo.oo, mo.vv, ε[(f + 1):r.n_alpha], ε[(r.n_alpha + 1):end], t1, t2)
        # Class (c): measured 9.7e-17.
        @test abs(ccsd_t(t1, t2, r, mo; frozen = FrozenCore(f)) - E) < 1.0e-14
        @test isapprox(ccsd_t(view(t1, :, :), view(t2, :, :, :, :), r, mo; frozen = FrozenCore(f)), E; atol = 1.0e-14)
    end
end

# The oracle's CCSD energy is a known defect: its residual has seven wrong or missing terms (docs/src/parity.md, test/scans/oracle_ccsd.jl).
# Only its starting energy, the RI-MP2 one, is compared, at the `mp2.energy` tolerance.
@testitem "ccsd: oracle" setup = [Fixtures, RISCF, MP2Ref, OracleHarness] begin
    using QuantumEngine.SCF: RestrictedReference
    using QuantumEngine.Input: parse_inp, molecule
    using QuantumEngine.Integrals: RIContext, PackedERI, MDEngine
    using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, exact_mo_integrals, ccsd, mp2
    mol = molecule(parse_inp(OracleHarness.case_input("water_ccsd_1e10")).input)
    bs = build_basis(mol, "6-31g")
    r = hf(RestrictedReference(), mol, "6-31g"; tol = 1.0e-10)
    fc = frozen_core(mol)
    C, n = r.mo_coefficients[1], r.n_alpha
    mo = ri_mo_integrals(RIContext(bs, aux_set(mol, "svp")), C, n, bs.nao - n; blocks = (:ov, :oo, :vv), frozen = fc)
    cc = ccsd(r, mo; frozen = fc)
    first_iteration = first(OracleHarness.reference_vector("water_ccsd_1e10", "ccsd_iterations"))
    @test abs(cc.E_mp2 - first_iteration) < 1.0e-9
    @test_throws "known oracle defect" OracleHarness.tolerance("water_ccsd_1e10", "ccsd_correlation")
    # The fitting error of CCSD is of the size of MP2's; the oracle's distance is ten times larger.
    x = exact_mo_integrals(PackedERI(MDEngine(bs); memory_limit_bytes = 10^8), C, n, bs.nao - n; frozen = fc, memory_limit_bytes = 10^9)
    fit = cc.E_corr - ccsd(r, x; frozen = fc).E_corr
    @test abs(fit) < 2 * abs(cc.E_mp2 - mp2(r, x; frozen = fc).E_corr)
    @test cc.E_corr - OracleHarness.reference("water_ccsd_1e10", "ccsd_correlation") > 10 * abs(fit)
end

# The oracle's `ccsd_triples` cell of water/6-31G (`bench/results/oracle_cache`, 8871d5f1): (T) of the MP2 doubles and the synthetic singles
# `t_i^a = 0.01/(1 + i + a)`, counted from 0. These singles do not follow the signs of the orbitals, which the cell does not record, so E(T) is
# `E₀ + Σ_ia s_i s_a x_ia` with unknown signs. The oracle's value must be one of these
# numbers. Measured: 512 distinct values (only pairs of one symmetry species contribute) over 9.9e-5 Ha, the closest 5.5e-10 Ha from the oracle's; at a mean spacing of 1.9e-7 a value
# lies that close by chance in 0.6 % of cases, and within the bound in 1 %.
@testitem "triples: oracle kernel" setup = [Fixtures, RISCF, MP2Ref, OracleHarness] begin
    using QuantumEngine.SCF: RestrictedReference
    using QuantumEngine.Input: parse_inp, molecule
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, ccsd_t
    mol = molecule(parse_inp(OracleHarness.case_input("water_bws2_631g")).input)
    bs = build_basis(mol, "6-31g")
    r = hf(RestrictedReference(), mol, "6-31g"; tol = 1.0e-10)
    fc = frozen_core(mol)
    ε, n = r.mo_energies[1], r.n_alpha
    mo = ri_mo_integrals(RIContext(bs, aux_set(mol, "svp"); relative_cutoff = 0.0), r.mo_coefficients[1], n, bs.nao - n; blocks = (:ov, :oo, :vv), frozen = fc)
    nv, no, _ = size(mo.ov)
    B = reshape(mo.ov, nv * no, :)
    D = [ε[1 + i] + ε[1 + j] - ε[n + a] - ε[n + b] for a in 1:nv, i in 1:no, b in 1:nv, j in 1:no]
    t2 = reshape(B * B', nv, no, nv, no) ./ D
    T(t1) = ccsd_t(t1, t2, r, mo; frozen = fc)
    E0 = T(zeros(nv, no))
    unit(a, i) = (x = zeros(nv, no); x[a, i] = 0.01 / (a + i - 1); x)
    x = [T(unit(a, i)) - E0 for a in 1:nv, i in 1:no]
    # Every choice of signs, the first occupied one fixed, since only products of two signs enter.
    sign(m, k) = isodd(m >> k) ? -1 : 1
    values = [E0 + sum(sign(2m, i - 1) * sign(m, no - 2 + a) * x[a, i] for a in 1:nv, i in 1:no) for m in 0:(2^(nv + no - 1) - 1)]
    oracle = -0.0009970863105403958
    d = abs.(values .- oracle)
    @test length(unique(round.(values; digits = 13))) == 512
    @test maximum(values) - minimum(values) > 9.0e-5
    @test minimum(d) < 1.0e-9
end

# Coupled cluster takes a restricted result.
@testitem "ccsd: refused references" setup = [Fixtures] begin
    using QuantumEngine.Errors: NotImplemented
    using QuantumEngine.SCF: run_scf, UnrestrictedReference, RestrictedOpenReference, HartreeFock, PackedJK
    using QuantumEngine.Correlation: FrozenCore, MOIntegrals, ccsd, ccsd_t
    mol = Fixtures.h_atom()
    bs = build_basis(mol, "sto-3g")
    mo, f = MOIntegrals(zeros(1, 1, 2), zeros(1, 1, 2), zeros(1, 1, 2)), FrozenCore(0)
    for call in (x -> ccsd(x, mo; frozen = f), x -> ccsd_t(zeros(1, 1), zeros(1, 1, 1, 1), x, mo; frozen = f))
        @test_throws NotImplemented call(run_scf(UnrestrictedReference(), mol, bs, HartreeFock(PackedJK())))
        @test_throws "not defined on a restricted open-shell result" call(run_scf(RestrictedOpenReference(), mol, bs, HartreeFock(PackedJK())))
    end
end

@testitem "ccsd: failures" setup = [Fixtures, CCRef] begin
    using OffsetArrays: OffsetArray
    using QuantumEngine.Errors: NumericalError
    using QuantumEngine.SCF: run_scf, HartreeFock, PackedJK
    using QuantumEngine.Correlation: FrozenCore, MOIntegrals, CCSDWorkspace, ccsd, ccsd_t, ccsd_residual!
    r, mo = exact_run(Fixtures.water(), "sto-3g", 1)
    f = FrozenCore(1)
    # The residual of the last iteration is in the message and no energy is returned.
    @test_throws NumericalError ccsd(r, mo; frozen = f, maxiter = 3)
    @test_throws r"CCSD has not converged in 3 iterations; the largest residual is \d\.\d+" ccsd(r, mo; frozen = f, maxiter = 3)
    @test_throws "correlation: CCSD needs" ccsd(r, mo; frozen = f, memory_limit_bytes = 1000)
    @test_throws "correlation: the triples correction needs" ccsd_t(zeros(2, 4), zeros(2, 4, 2, 4), r, mo; frozen = f, memory_limit_bytes = 1000)
    @test_throws "correlation: maxiter must be ≥ 1, got 0" ccsd(r, mo; frozen = f, maxiter = 0)
    @test_throws "correlation: diis must be ≥ 2, got 1" ccsd(r, mo; frozen = f, diis = 1)
    @test_throws "correlation: energy_tol and residual_tol must be ≥ 0, got -1.0 and 1.0e-6" ccsd(r, mo; frozen = f, energy_tol = -1)
    only_ov = MOIntegrals(mo.ov, zeros(0, 0, 0), zeros(0, 0, 0))
    @test_throws "correlation: coupled cluster needs the blocks ov, oo and vv of one orbital space" ccsd(r, only_ov; frozen = f)
    @test_throws "correlation: singles of size (2, 4) and doubles of size (2, 4, 2, 4) are needed" ccsd_t(zeros(3, 4), zeros(2, 4, 2, 4), r, mo; frozen = f)
    ws = CCSDWorkspace{Float64}(mo)
    z1, z2 = zeros(2, 4), zeros(2, 4, 2, 4)
    shifted(x) = OffsetArray(x, -1, -1, -1)
    off = MOIntegrals(shifted(mo.ov), shifted(mo.oo), shifted(mo.vv))
    @test_throws "offset arrays are not supported" ccsd(r, off; frozen = f)
    @test_throws "offset arrays are not supported" ccsd_t(z1, z2, r, off; frozen = f)
    @test_throws "correlation: F is 5 × 5; the active space has 6 orbitals" ccsd_residual!(similar(z1), similar(z2), ws, mo, z1, z2, zeros(5, 5))
    other = MOIntegrals(copy(mo.ov), mo.oo, mo.vv)
    @test_throws "correlation: the CCSD workspace was built for other integrals" ccsd_residual!(similar(z1), similar(z2), ws, other, z1, z2, zeros(6, 6))

    # No virtual orbital, and one active occupied orbital: two electrons, for which CCSD is full CI and (T) vanishes.
    r4, m4 = exact_run(Fixtures.water(), "sto-3g", 4)
    c4 = ccsd(r4, m4; frozen = FrozenCore(4), energy_tol = 1.0e-12, residual_tol = 1.0e-10)
    @test c4.E_corr < 0 && size(c4.t1) == (2, 1)
    @test iszero(ccsd_t(c4, r4, m4; frozen = FrozenCore(4)))
    none = MOIntegrals(zeros(0, 4, size(mo.ov, 3)), mo.oo, zeros(0, 0, size(mo.ov, 3)))
    c0 = ccsd(r, none; frozen = f)
    @test iszero(c0.E_corr) && iszero(ccsd_t(c0, r, none; frozen = f))
    # Float32 converges to its rounding level.
    m32 = MOIntegrals(Float32.(mo.ov), Float32.(mo.oo), Float32.(mo.vv))
    r32 = run_scf(QuantumEngine.SCF.RestrictedReference(), Fixtures.water(), build_basis(Fixtures.water(), "sto-3g", Float32), HartreeFock(PackedJK()))
    c32, c64 = ccsd(r32, m32; frozen = f), ccsd(r, mo; frozen = f)
    @test c32.E_corr isa Float32
    @test abs(c32.E_corr - c64.E_corr) < 1.0e-5 * abs(c64.E_corr)    # class (c): measured 7.2e-7, and the SCF of its own
    @test abs(ccsd_t(c32, r32, m32; frozen = f) - ccsd_t(c64, r, mo; frozen = f)) < 1.0e-8    # class (c): measured 3.5e-10
end

# Four workers in a child process with four default threads (`test/threads/post_hf_threads_child.jl`), for every method of `Correlation`.
@testitem "ccsd: threads" tags = [:checks] begin
    child = joinpath(pkgdir(QuantumEngine), "test", "threads", "post_hf_threads_child.jl")
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) $child`
    env = ("JULIA_NUM_THREADS" => "4,0", "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
    buf = IOBuffer()
    run(pipeline(ignorestatus(addenv(cmd, env...)); stdout = buf, stderr = buf))
    out = String(take!(buf))
    ok = occursin("DONE post-hf threads\n", out) && !occursin("FAIL", out)
    ok || print(out)
    @test ok
end
