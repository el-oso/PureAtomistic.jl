# The direct RPA correlation energy of `Correlation`: the closed form without a frequency grid, the
# quadrature, the oracle, restricted against unrestricted, small systems, element types and errors.

@testmodule RPARef begin
    using QuantumEngine
    using LinearAlgebra: Diagonal, Symmetric, eigvals

    export plasmon

    """
        plasmon(ovs, εos, εvs) -> E_c

    The direct RPA correlation energy as `½ Σ_n (Ω_n − A_nn)`: `Ω_n²` are the eigenvalues of `Δ^½ (Δ + 2sK) Δ^½` and `A = Δ + sK`, with `K = B Bᵀ`
    over the pairs `ia` of one restricted reference (`s = 2`, one entry per argument) or of both spins of an unrestricted one (`s = 1`, two entries).
    """
    function plasmon(ovs, εos, εvs; s = length(ovs) == 1 ? 2 : 1)
        B = reduce(vcat, reshape(ov, size(ov, 1) * size(ov, 2), size(ov, 3)) for ov in ovs)
        K = B * transpose(B)
        Δ = reduce(vcat, vec([a - i for a in εv, i in εo]) for (εo, εv) in zip(εos, εvs))
        h = Diagonal(sqrt.(Δ))
        Ω = sqrt.(eigvals(Symmetric(h * (Diagonal(Δ) + 2s * K) * h)))
        return (sum(Ω) - sum(Δ) - s * sum(K[n, n] for n in axes(K, 1))) / 2
    end
end

@testitem "drpa: quadrature" begin
    using QuantumEngine.Correlation: _gauss_legendre!
    for n in (1, 2, 5, 20, 40)
        x, w = zeros(n), zeros(n)
        _gauss_legendre!(x, w)
        @test issorted(x) && all(>(0), w)
        # The rule is exact for polynomials to degree 2n − 1; n products of numbers of size ≤ 1 per sum.
        for p in 0:(2n - 1)
            @test abs(sum(w .* x .^ p) - (iseven(p) ? 2 / (p + 1) : 0.0)) <= 64 * n * eps()
        end
    end
end

# STO-3G with def2-universal-jkfit, with and without a frozen core: H2, water, H3O+ without symmetry, and the unrestricted NH3+ without symmetry.
@testitem "drpa: closed form" setup = [Fixtures, MP2Ref, RPARef] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: FrozenCore, ri_mo_integrals, drpa
    for (mol, f) in ((Fixtures.h2(), 0), (Fixtures.water(), 1), (Fixtures.h3o_plus(), 0), (Fixtures.h3o_plus(), 1), (Fixtures.nh3_cation(), 0), (Fixtures.nh3_cation(), 1))
        bs = build_basis(mol, "sto-3g")
        r = hf(mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference(), mol, "sto-3g"; max_iterations = 300)
        ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
        fc = FrozenCore(f)
        ns = mol.multiplicity == 1 ? (r.n_alpha,) : (r.n_alpha, r.n_beta)
        mos = Tuple(ri_mo_integrals(ctx, C, n, bs.nao - n; frozen = fc) for (C, n) in zip(r.mo_coefficients, ns))
        mo = length(mos) == 1 ? mos[1] : mos
        ref = plasmon(map(m -> m.ov, mos), [ε[(f + 1):n] for (ε, n) in zip(r.mo_energies, ns)], [ε[(n + 1):end] for (ε, n) in zip(r.mo_energies, ns)])
        @test ref < 0
        # Class (c): at 20 points measured 4e-13 with the 1s orbital of the heavy atom frozen (or none), and 6.6e-9 with it correlated, whose gaps near
        # 20 Ha widen the range of frequencies; at 40 points 4.0e-12, where the rounding of `ln det(1 + Π) − tr Π` enters with the large weights of the
        # highest frequencies.
        core = f == 0 && length(mol.atoms) > 2
        @test abs(drpa(r, mo; frozen = fc) - ref) < (core ? 1.0e-7 : 1.0e-11)
        @test abs(drpa(r, mo; frozen = fc, nquad = 40) - ref) < 1.0e-10
    end
end

# The capture runs on the oracle's PBE0 orbitals, whose energy is a known defect; the harness cell of the same molecule runs on
# Hartree–Fock orbitals.
@testitem "drpa: oracle" setup = [Fixtures, RISCF, MP2Ref, OracleHarness] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, KohnSham, PackedJK, SCFOptions
    using QuantumEngine.Input: parse_inp, molecule
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, drpa
    mol = molecule(parse_inp(OracleHarness.case_input("water_rpa_631g")).input)
    bs = build_basis(mol, "6-31g")
    r = run_scf(RestrictedReference(), mol, bs, KohnSham(QuantumEngine.DFT.resolve_functional(Val(:pbe0), Float64), PackedJK()); options = SCFOptions(energy_tol = 1.0e-10))
    fc = frozen_core(mol)
    mo = ri_mo_integrals(RIContext(bs, aux_set(mol, "svp")), r.mo_coefficients[1], r.n_alpha, bs.nao - r.n_alpha; frozen = fc)
    e = drpa(r, mo; frozen = fc)
    # Class (c): 60 points differ from the default 20 by 1.7e-12 Ha.
    @test abs(drpa(r, mo; frozen = fc, nquad = 60) - e) < 1.0e-10
    @test abs(e - OracleHarness.reference("water_rpa_631g", "rpa_correlation")) <= OracleHarness.tolerance("water_rpa_631g", "rpa_correlation")
    # `check` of the oracle's `drpa` cell of water (`bench/results/oracle_cache`, 8871d5f1), at the tolerance of the speed gate's checks; measured 2.7e-9.
    h = hf(RestrictedReference(), mol, "6-31g"; tol = 1.0e-10)
    mh = ri_mo_integrals(RIContext(bs, aux_set(mol, "svp")), h.mo_coefficients[1], h.n_alpha, bs.nao - h.n_alpha; frozen = fc)
    @test abs(drpa(h, mh; frozen = fc) + 0.13562109915361023) < 1.0e-8
end

@testitem "drpa: rhf equals uhf" setup = [Fixtures, MP2Ref] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, drpa
    for mol in (Fixtures.water(), Fixtures.h3o_plus())
        bs = build_basis(mol, "sto-3g")
        ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
        fc = frozen_core(mol)
        r = hf(RestrictedReference(), mol, "sto-3g")
        u = hf(UnrestrictedReference(), mol, "sto-3g")
        n = r.n_alpha
        er = drpa(r, ri_mo_integrals(ctx, r.mo_coefficients[1], n, bs.nao - n; frozen = fc); frozen = fc)
        eu = drpa(u, Tuple(ri_mo_integrals(ctx, C, n, bs.nao - n; frozen = fc) for C in u.mo_coefficients); frozen = fc)
        @test abs(er - eu) < 1.0e-11    # class (c): measured 1.4e-13
    end
end

# One occupied orbital, no virtual orbital, no β electron, and more rows than one block holds.
@testitem "drpa: small systems" setup = [RPARef] begin
    using OffsetArrays: OffsetArray
    using Random: Xoshiro
    using QuantumEngine.Correlation: FrozenCore, MOIntegrals, DRPAWorkspace, drpa_energy!
    ints(ov) = MOIntegrals(ov, similar(ov, 0, 0, 0), similar(ov, 0, 0, 0))
    energy(mo, ε, f = FrozenCore(0); nquad = 60) = (ws = DRPAWorkspace{eltype(ε)}(mo, nquad); drpa_energy!(ws, mo, ε, f))
    @test iszero(energy(ints(zeros(0, 2, 3)), [-1.0, -0.5]))
    rng = Xoshiro(3)
    one_pair = ints(0.3 .* rand(rng, 1, 1, 4))
    ε = [-7.0, -0.6, 0.5]
    ref = plasmon([one_pair.ov], [ε[2:2]], [ε[3:3]])
    # Class (c), here and below: 60 points against the closed form, measured 4.3e-13.
    @test abs(energy(one_pair, ε, FrozenCore(1)) - ref) < 1.0e-11
    # The same computation on other array types: at most a few roundings apart.
    for x in (OffsetArray(ε, -4), view(ε, :))
        @test isapprox(energy(one_pair, x, FrozenCore(1)), energy(one_pair, ε, FrozenCore(1)); rtol = 8 * eps())
    end
    # No β electron: the α pair alone, with the factor of one spin.
    β = ints(zeros(2, 0, 4))
    ws = DRPAWorkspace{Float64}((one_pair, β), 60)
    @test abs(drpa_energy!(ws, (one_pair, β), (ε[2:3], [0.4, 0.7]), FrozenCore(0)) - plasmon([one_pair.ov], [ε[2:2]], [ε[3:3]]; s = 1)) < 1.0e-11
    # Views of the integrals.
    three(x) = view(x, :, :, :)
    vw = MOIntegrals(three(one_pair.ov), three(zeros(0, 0, 0)), three(zeros(0, 0, 0)))
    @test isapprox(energy(vw, ε, FrozenCore(1)), ref; atol = 1.0e-11)
    shifted(x) = OffsetArray(x, -1, -1, -1)
    off = MOIntegrals(shifted(one_pair.ov), shifted(zeros(0, 0, 0)), shifted(zeros(0, 0, 0)))
    @test_throws "offset arrays are not supported" energy(off, ε, FrozenCore(1))
    # 30 × 20 pairs: two blocks of rows.
    big = ints(0.05 .* randn(rng, 30, 20, 7))
    εb = [collect(range(-1.0, -0.4; length = 20)); collect(range(0.2, 2.0; length = 30))]
    @test abs(energy(big, εb) - plasmon([big.ov], [εb[1:20]], [εb[21:50]])) < 1.0e-10
    e32 = energy(ints(Float32.(big.ov)), Float32.(εb); nquad = 20)
    @test e32 isa Float32
    # Class (c): measured 9.8e-6; `ln det(1 + Π) − tr Π` cancels its leading term, so the rounding of `tr Π` enters.
    @test abs(e32 - energy(big, εb; nquad = 20)) < 1.0e-5 * abs(e32)
end

@testitem "drpa: errors" setup = [Fixtures] begin
    using QuantumEngine.SCF: run_scf, RestrictedOpenReference, HartreeFock, PackedJK
    using QuantumEngine.Correlation: FrozenCore, MOIntegrals, DRPAWorkspace, drpa_energy!, drpa
    ints(v, o, n) = MOIntegrals(zeros(v, o, n), zeros(0, 0, 0), zeros(0, 0, 0))
    mo = ints(2, 1, 3)
    @test_throws "correlation: nquad must be ≥ 1, got 0" DRPAWorkspace{Float64}(mo, 0)
    @test_throws "correlation: nworkers must be ≥ 1, got 0" DRPAWorkspace{Float64}(mo; nworkers = 0)
    @test_throws "correlation: the α and β integrals have 3 and 4 auxiliary functions" DRPAWorkspace{Float64}((mo, ints(2, 1, 4)))
    ws = DRPAWorkspace{Float64}(mo)
    @test_throws "correlation: ov has 4 auxiliary functions, the workspace was built for 3" drpa_energy!(ws, ints(2, 1, 4), [-1.0, 1.0, 2.0], FrozenCore(0))
    @test_throws "correlation: the smallest virtual-occupied gap is -0.5 Ha; it must be positive" drpa_energy!(ws, mo, [-1.0, -1.5, 2.0], FrozenCore(0))
    mol = Fixtures.h_atom()
    ro = run_scf(RestrictedOpenReference(), mol, build_basis(mol, "sto-3g"), HartreeFock(PackedJK()))
    @test_throws "correlation: the direct RPA is not defined on a restricted open-shell result; run an unrestricted one" drpa(ro, mo; frozen = FrozenCore(0))
    r = run_scf(QuantumEngine.SCF.RestrictedReference(), Fixtures.h2(), build_basis(Fixtures.h2(), "sto-3g"), HartreeFock(PackedJK()))
    # 3² + 512 · 3 numbers.
    @test_throws "correlation: the direct RPA needs 12360 bytes, above memory_limit_bytes = 12359" drpa(r, ints(1, 1, 3); frozen = FrozenCore(0), memory_limit_bytes = 12359)
end
