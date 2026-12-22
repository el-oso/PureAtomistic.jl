# Second-order Brillouin–Wigner theory of `Correlation`: one electron pair, the traces of W, size
# consistency, rotations of the occupied orbitals, small shifts, the oracle, restricted against
# unrestricted, element types and errors.

@testmodule BWS2Ref begin
    using QuantumEngine
    using QuantumEngine.Correlation: MOIntegrals, BWS2Workspace, _bws2
    using LinearAlgebra: diag

    export ints, solve

    ints(ov) = MOIntegrals(ov, similar(ov, 0, 0, 0), similar(ov, 0, 0, 0))

    """
        solve(ov, F, εv; variant = :bws2) -> (BWS2Result, BWS2Workspace)

    The restricted energies of the integrals `ov` with the occupied Fock block `F`, which may have off-diagonal
    elements, and the virtual energies `εv`.
    """
    function solve(ov, F, εv; variant = :bws2)
        T = eltype(ov)
        ws = BWS2Workspace{T}(ints(ov))
        ws.F[1] .= F
        ws.eo[1] .= diag(F)
        ws.ev[1] .= εv
        return _bws2(ws, (ov, ov), variant, T(1.0e-13), 60), ws
    end
end

@testitem "bws2: one pair" setup = [Fixtures, MP2Ref] begin
    using QuantumEngine.SCF: RestrictedReference
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: FrozenCore, ri_mo_integrals, bws2
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g")
    r = hf(RestrictedReference(), mol, "sto-3g")
    mo = ri_mo_integrals(RIContext(bs, build_basis(mol, "def2-universal-jkfit")), r.mo_coefficients[1], 1, 1)
    K = sum(abs2, mo.ov)
    D = 2 * (r.mo_energies[1][1] - r.mo_energies[1][2])
    E = (abs(D) - sqrt(D^2 + 4 * K^2)) / 2
    for variant in (:bws2, :pair)
        e = bws2(r, mo; frozen = FrozenCore(0), variant)
        # Class (c): measured 3.4e-16 for the energies and the shift.
        @test abs(e.E_corr - E) < 1.0e-14
        @test abs(e.E_bw2 - E) < 1.0e-14 && abs(e.E_mp2 - K^2 / D) < 1.0e-14
        @test abs(e.shift_max + E) < 1.0e-14
    end
end

# One or two spins, with random integrals and with the integrals of H3O+ and NH3+ (no symmetry), with and without a frozen core. `:bws2`: the converged W reproduces itself through plain sums over the amplitudes of
# `F + ½W`, and its traces are the energy of those amplitudes. `:pair`: each pair energy is the root of its own equation, found by bisection.
@testitem "bws2: trace" setup = [Fixtures, MP2Ref, BWS2Ref] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: FrozenCore, ri_mo_integrals
    using LinearAlgebra: Diagonal, Symmetric, eigen, tr
    using Random: Xoshiro
    using QuantumEngine.Correlation: BWS2Workspace, _bws2
    function rotated(ov, U)
        B = similar(ov)
        for P in axes(ov, 3)
            B[:, :, P] = ov[:, :, P] * U
        end
        return B
    end
    # (ia|kb) of two spins from their factors.
    g(X, Y, a, i, b, k) = sum(X[a, i, P] * Y[b, k, P] for P in axes(X, 3))
    # `X_ij` in the basis of the dressed orbitals and the energy of the amplitudes, `c` the weight of the direct term.
    function sums(B, ε, εv, restricted)
        n = length(B)
        X = [zeros(size(b, 2), size(b, 2)) for b in B]
        for σ in 1:n, τ in 1:n, i in axes(B[σ], 2), k in axes(B[τ], 2), a in axes(B[σ], 1), b in axes(B[τ], 1)
            t = restricted ? 2 * g(B[σ], B[τ], a, i, b, k) - g(B[σ], B[τ], b, i, a, k) :
                σ == τ ? g(B[σ], B[τ], a, i, b, k) - g(B[σ], B[τ], b, i, a, k) : g(B[σ], B[τ], a, i, b, k)
            t /= ε[σ][i] + ε[τ][k] - εv[σ][a] - εv[τ][b]
            for j in axes(B[σ], 2)
                X[σ][i, j] += t * g(B[σ], B[τ], a, j, b, k)
            end
        end
        return X, sum(tr, X) / n
    end
    # The energy of one pair by bisection of `s − Σ M/(D + s)`, which grows with `s`, on [lo, 0].
    function root(M, D)
        f(s) = s - sum(M ./ (D .+ s))
        lo, hi = 2 * sum(M ./ D) - 1, 0.0
        for _ in 1:200
            mid = (lo + hi) / 2
            f(mid) > 0 ? (hi = mid) : (lo = mid)
        end
        return (lo + hi) / 2
    end
    # The numerators and denominators of every pair.
    function pairs(ov, εo, εv)
        out = Tuple{Matrix{Float64}, Matrix{Float64}}[]
        for σ in eachindex(ov), τ in σ:length(ov), i in axes(ov[σ], 2), j in axes(ov[τ], 2)
            K = [g(ov[σ], ov[τ], a, i, b, j) for a in axes(ov[σ], 1), b in axes(ov[τ], 1)]
            D = εo[σ][i] + εo[τ][j] .- εv[σ] .- εv[τ]'
            if length(ov) == 1
                i <= j && push!(out, ((i == j ? 1 : 2) .* K .* (2 .* K .- K'), D))
            elseif σ == τ
                i < j && push!(out, (K .* (K .- K'), D))
            else
                push!(out, (K .^ 2, D))
            end
        end
        return out
    end
    # The `ov` blocks and the occupied and virtual energies of a molecule in STO-3G with `f` frozen orbitals.
    function molecular(mol, f)
        ref = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()
        r = hf(ref, mol, "sto-3g"; max_iterations = 300)
        ctx = RIContext(build_basis(mol, "sto-3g"), build_basis(mol, "def2-universal-jkfit"))
        ns = mol.multiplicity == 1 ? (r.n_alpha,) : (r.n_alpha, r.n_beta)
        ovs = Tuple(ri_mo_integrals(ctx, C, n, size(C, 2) - n; frozen = FrozenCore(f)).ov for (C, n) in zip(r.mo_coefficients, ns))
        return ovs, Tuple(ε[(f + 1):n] for (ε, n) in zip(r.mo_energies, ns)), Tuple(ε[(n + 1):end] for (ε, n) in zip(r.mo_energies, ns))
    end
    rng = Xoshiro(5)
    x = (0.1 .* randn(rng, 4, 3, 6), 0.1 .* randn(rng, 5, 2, 6))
    εx, εy = ([-1.2, -0.8, -0.5], [-1.1, -0.6]), ([0.3, 0.5, 0.9, 1.4], [0.25, 0.4, 0.6, 1.0, 1.5])
    cases = [(x[1:1], εx[1:1], εy[1:1]), (x, εx, εy), (molecular(m, f) for m in (Fixtures.h3o_plus(), Fixtures.nh3_cation()) for f in 0:1)...]
    for (ovs, εo, εv) in cases
        n = length(ovs)
        ws = BWS2Workspace{Float64}(n == 1 ? ints(ovs[1]) : ints.(ovs))
        for σ in 1:n
            ws.eo[σ] .= εo[σ]
            ws.ev[σ] .= εv[σ]
            ws.F[σ] .= Diagonal(εo[σ])
        end
        ov = n == 1 ? (ovs[1], ovs[1]) : ovs
        e = _bws2(ws, ov, :bws2, 1.0e-13, 60)
        F = [eigen(Symmetric(Matrix(Diagonal(εo[σ])) + ws.W[σ] / 2)) for σ in 1:n]
        X, E = sums([rotated(ovs[σ], F[σ].vectors) for σ in 1:n], [f.values for f in F], εv, n == 1)
        # W is iterated until no element changes by more than 1e-13, and E sums at most five of them; measured 3.7e-16.
        @test abs(e.E_corr - E) < 1.0e-12
        @test all(maximum(abs, F[σ].vectors * (X[σ] + X[σ]') / 2 * F[σ].vectors' - ws.W[σ]) < 1.0e-12 for σ in 1:n)
        @test e.E_mp2 < e.E_corr < 0
        p = _bws2(ws, ov, :pair, 1.0e-13, 60)
        Ms = pairs(ovs, εo, εv)
        @test abs(p.E_corr - sum(x -> root(x...), Ms)) < 1.0e-12
        @test abs(p.shift_max - maximum(x -> abs(root(x...)), Ms)) < 1.0e-12
        @test abs(e.E_mp2 - sum(((M, D),) -> sum(M ./ D), Ms)) < 1.0e-12
        @test abs(e.E_bw2 - root(reduce(vcat, vec(M) for (M, _) in Ms), reduce(vcat, vec(D) for (_, D) in Ms))) < 1.0e-12
    end
end

# Two H2 molecules without interaction, their degenerate occupied orbitals and virtual orbitals rotated by `θ`: `:bws2`
# gives twice the energy of one molecule at any angle, `:pair` only for localized orbitals (`θ = 0`).
@testitem "bws2: size consistency" setup = [Fixtures, MP2Ref, BWS2Ref] begin
    using QuantumEngine.SCF: RestrictedReference
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: FrozenCore, ri_mo_integrals, bws2
    using LinearAlgebra: Diagonal
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g")
    r = hf(RestrictedReference(), mol, "sto-3g")
    mo = ri_mo_integrals(RIContext(bs, build_basis(mol, "def2-universal-jkfit")), r.mo_coefficients[1], 1, 1)
    ε = r.mo_energies[1]
    naux = size(mo.ov, 3)
    function dimer(θ)
        U = [cos(θ) -sin(θ); sin(θ) cos(θ)]
        ov = zeros(2, 2, 2 * naux)
        for P in 1:naux
            ov[:, :, P] = U' * [mo.ov[1, 1, P] 0; 0 0] * U
            ov[:, :, naux + P] = U' * [0 0; 0 mo.ov[1, 1, P]] * U
        end
        return ov
    end
    F, εv = Matrix(Diagonal([ε[1], ε[1]])), [ε[2], ε[2]]
    e1 = bws2(r, mo; frozen = FrozenCore(0)).E_corr
    # Two runs stopped at 1e-12 and 1e-13; measured 5.2e-16.
    for θ in (0.0, π / 8, π / 4)
        @test abs(solve(dimer(θ), F, εv)[1].E_corr - 2 * e1) < 1.0e-12
    end
    p0, p45 = (solve(dimer(θ), F, εv; variant = :pair)[1].E_corr for θ in (0.0, π / 4))
    @test abs(p0 - 2 * e1) < 1.0e-12
    @test abs(p45 - p0) > 1.0e-5
end

# Water, and H3O+ without symmetry: the occupied orbitals mixed by an orthogonal matrix, with the Fock block that goes with them.
@testitem "bws2: orbital invariance" setup = [Fixtures, MP2Ref, BWS2Ref] begin
    using QuantumEngine.SCF: RestrictedReference
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, bws2
    using LinearAlgebra: Diagonal, qr
    using Random: Xoshiro
    for mol in (Fixtures.water(), Fixtures.h3o_plus())
        bs = build_basis(mol, "sto-3g")
        r = hf(RestrictedReference(), mol, "sto-3g")
        fc = frozen_core(mol)
        mo = ri_mo_integrals(RIContext(bs, build_basis(mol, "def2-universal-jkfit")), r.mo_coefficients[1], 5, bs.nao - 5; frozen = fc)
        ε = r.mo_energies[1]
        e = bws2(r, mo; frozen = fc)
        Q = Matrix(qr(randn(Xoshiro(1), 4, 4)).Q)
        ov = similar(mo.ov)
        for P in axes(ov, 3)
            ov[:, :, P] = mo.ov[:, :, P] * Q
        end
        q, _ = solve(ov, Q' * Diagonal(ε[2:5]) * Q, ε[6:end])
        # Both stopped at 1e-12 or below; measured 1.3e-15.
        @test abs(q.E_corr - e.E_corr) < 1.0e-12
    end
end

# With the integrals scaled by λ, `W` is of order λ², so the difference to MP2 is of order λ⁴.
@testitem "bws2: small shift" setup = [BWS2Ref] begin
    using LinearAlgebra: Diagonal
    using Random: Xoshiro
    ov = 0.2 .* randn(Xoshiro(7), 4, 3, 6)
    F, εv = Matrix(Diagonal([-1.2, -0.8, -0.5])), [0.3, 0.5, 0.9, 1.4]
    for variant in (:bws2, :pair)
        d(λ) = (e = solve(sqrt(λ) .* ov, F, εv; variant)[1]; e.E_corr - e.E_mp2)
        # The next order is λ⁶, a relative correction of order λ²: measured 0.076 from 2⁴ at λ = 1/8.
        @test abs(d(1 / 8) / d(1 / 16) - 16) < 0.32
    end
end

@testitem "bws2: oracle" setup = [Fixtures, RISCF, MP2Ref, OracleHarness] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    using QuantumEngine.Input: parse_inp, molecule
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, bws2
    for (case, ref) in (("water_bws2_631g", RestrictedReference()), ("o2_bws2_631g", UnrestrictedReference()))
        mol = molecule(parse_inp(OracleHarness.case_input(case)).input)
        bs = build_basis(mol, "6-31g")
        r = hf(ref, mol, "6-31g"; tol = 1.0e-10, max_iterations = 200)
        fc = frozen_core(mol)
        ctx = RIContext(bs, aux_set(mol, "svp"))
        ns = length(r.mo_coefficients) == 1 ? (r.n_alpha,) : (r.n_alpha, r.n_beta)
        mos = Tuple(ri_mo_integrals(ctx, r.mo_coefficients[s], ns[s], bs.nao - ns[s]; frozen = fc) for s in eachindex(ns))
        mo = length(mos) == 1 ? mos[1] : mos
        e = bws2(r, mo; frozen = fc, variant = :pair)
        if case == "water_bws2_631g"
            for (key, x) in (("bws2_correlation", e.E_corr), ("bws2_bw2", e.E_bw2), ("bws2_max_shift", e.shift_max), ("bws2_mp2", e.E_mp2))
                @test abs(x - OracleHarness.reference(case, key)) <= OracleHarness.tolerance(case, key)
            end
        else
            # The shift of the oracle's value from its unconverged orbitals, measured 2.3e-6 Ha.
            @test abs(e.E_corr - OracleHarness.reference(case, "bws2_correlation")) < 5.0e-6
            @test_throws "known oracle defect" OracleHarness.tolerance(case, "bws2_correlation")
        end
    end
end

# `:pair` differs by construction: a restricted pair `i ≠ j` is shifted by its spin-summed energy, an unrestricted
# one by that of its spin components.
@testitem "bws2: rhf equals uhf" setup = [Fixtures, MP2Ref] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, bws2
    for mol in (Fixtures.water(), Fixtures.h3o_plus())
        bs = build_basis(mol, "sto-3g")
        ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
        fc = frozen_core(mol)
        r, u = hf(RestrictedReference(), mol, "sto-3g"), hf(UnrestrictedReference(), mol, "sto-3g")
        mr = ri_mo_integrals(ctx, r.mo_coefficients[1], 5, bs.nao - 5; frozen = fc)
        mu = Tuple(ri_mo_integrals(ctx, C, 5, bs.nao - 5; frozen = fc) for C in u.mo_coefficients)
        er, eu = bws2(r, mr; frozen = fc), bws2(u, mu; frozen = fc)
        # Class (c): two SCF runs, measured 1.2e-13.
        @test abs(er.E_corr - eu.E_corr) < 1.0e-11 && abs(er.E_bw2 - eu.E_bw2) < 1.0e-11 && abs(er.shift_max - eu.shift_max) < 1.0e-11
        pr, pu = bws2(r, mr; frozen = fc, variant = :pair), bws2(u, mu; frozen = fc, variant = :pair)
        @test abs(pr.E_mp2 - pu.E_mp2) < 1.0e-11
        @test abs(pr.E_corr - pu.E_corr) > 1.0e-6
    end
end

@testitem "bws2: small systems and errors" setup = [Fixtures, BWS2Ref] begin
    using OffsetArrays: OffsetArray
    using LinearAlgebra: Diagonal
    using Random: Xoshiro
    using QuantumEngine.SCF: run_scf, RestrictedReference, RestrictedOpenReference, HartreeFock, PackedJK
    using QuantumEngine.Correlation: FrozenCore, MOIntegrals, BWS2Workspace, bws2, _bws2
    # No virtual orbital: zero energies.
    e = solve(zeros(0, 2, 3), Matrix(Diagonal([-1.0, -0.5])), zeros(0))[1]
    @test iszero(e.E_corr) && iszero(e.E_mp2) && iszero(e.shift_max)
    # One α electron and no β electron: no pair, zero energies.
    h1 = BWS2Workspace{Float64}((ints(fill(0.2, 1, 1, 2)), ints(zeros(2, 0, 2))))
    h1.eo[1] .= -0.5
    h1.F[1] .= -0.5
    h1.ev[1] .= 0.3
    h1.ev[2] .= [0.2, 0.6]
    e = _bws2(h1, (fill(0.2, 1, 1, 2), zeros(2, 0, 2)), :bws2, 1.0e-12, 50)
    @test iszero(e.E_corr) && iszero(e.E_mp2)
    ov = 0.1 .* randn(Xoshiro(2), 4, 3, 6)
    F, εv = Matrix(Diagonal([-1.2, -0.8, -0.5])), [0.3, 0.5, 0.9, 1.4]
    e64, e32 = solve(ov, F, εv)[1], solve(Float32.(ov), Float32.(F), Float32.(εv))[1]
    @test e32.E_corr isa Float32
    @test abs(e32.E_corr - e64.E_corr) < 10 * eps(Float32) * abs(e64.E_corr)    # measured 0.1 eps

    @test_throws "correlation: the smallest virtual-occupied gap is -0.7 Ha; it must be positive" solve(ov, F, [-1.2, 0.5, 0.9, 1.4])
    @test_throws "correlation: nworkers must be ≥ 1, got 0" BWS2Workspace{Float64}(ints(ov); nworkers = 0)
    shifted(x) = OffsetArray(x, -1, -1, -1)
    off = MOIntegrals(shifted(ov), shifted(zeros(0, 0, 0)), shifted(zeros(0, 0, 0)))
    @test_throws "offset arrays are not supported" _bws2(BWS2Workspace{Float64}(off), (off.ov, off.ov), :bws2, 1.0e-12, 50)
    @test_throws "correlation: the α and β integrals have 6 and 5 auxiliary functions" BWS2Workspace{Float64}((ints(ov), ints(ov[:, :, 1:5])))
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g")
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()))
    mo = ints(fill(0.3, 1, 1, 2))
    f = FrozenCore(0)
    @test_throws "correlation: unknown BW-s2 variant bw; the variants are :bws2 and :pair" bws2(r, mo; frozen = f, variant = :bw)
    # One `ov` block of 2 numbers and 1 + 1 + 2 numbers of buffers.
    @test_throws "correlation: BW-s2 needs 48 bytes, above memory_limit_bytes = 47" bws2(r, mo; frozen = f, memory_limit_bytes = 47)
    @test_throws "correlation: maxiter must be ≥ 1, got 0" bws2(r, mo; frozen = f, maxiter = 0)
    @test_throws "correlation: tol must be ≥ 0, got -1.0" bws2(r, mo; frozen = f, tol = -1)
    @test_throws "the Brillouin-Wigner energy has not converged in 1 iterations" bws2(r, mo; frozen = f, maxiter = 1)
    ha = Fixtures.h_atom()
    ro = run_scf(RestrictedOpenReference(), ha, build_basis(ha, "sto-3g"), HartreeFock(PackedJK()))
    @test_throws "correlation: BW-s2 is not defined on a restricted open-shell result; run an unrestricted one" bws2(ro, mo; frozen = f)
end
