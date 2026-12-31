# The RI-MP2 energy of `Correlation`: parity with the oracle, the Fermi.jl reference, conventional
# MP2 through an exact factorization of the four-index integrals, restricted against
# unrestricted, the spin components against direct sums, the frozen core, generic inputs, errors,
# threads and allocation.

@testmodule MP2Ref begin
    using QuantumEngine
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK, SCFOptions, DefaultGuess, SADGuess
    using QuantumEngine.Integrals: MDEngine
    using QuantumEngine.Correlation: MOIntegrals
    using LinearAlgebra: Symmetric, eigen

    export hf, exact_mo, ri_sums, conventional_sums, DefaultGuess, SADGuess, mo_eri_ovov, mo_eri_oovv

    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "mo_four.jl"))

    """
        hf(ref, mol, basis; tol = 1e-12, max_iterations = 100, guess = DefaultGuess()) -> SCFResult

    The Hartree–Fock run of `mol` in `basis` with exact (packed) J and K from `guess`, converged to
    `tol` in the energy.
    """
    hf(ref, mol, basis::AbstractString; tol = 1.0e-12, max_iterations = 100, guess = DefaultGuess()) =
        run_scf(ref, mol, build_basis(mol, basis), HartreeFock(PackedJK()); guess, options = SCFOptions(energy_tol = tol, max_iterations = max_iterations))

    # The active occupied and the virtual columns of `C`.
    split_orbitals(C, nocc, f) = (C[:, (f + 1):nocc], C[:, (nocc + 1):end])

    """
        exact_mo(bs, C, nocc, f) -> MOIntegrals

    `MOIntegrals` whose `ov` block factors the exact `(ia|jb)` of `mo_eri_ovov` (`mo_four.jl`): the eigenvectors of
    the `(ia) × (jb)` matrix with a positive eigenvalue `λ`, scaled by `√λ`, so that
    `Σ_P ov[a, i, P] ov[b, j, P] = (ia|jb)` up to the dropped eigenvalues at rounding level.
    """
    function exact_mo(bs, C, nocc, f)
        Co, Cv = split_orbitals(C, nocc, f)
        X = mo_eri_ovov(MDEngine(bs), Co, Cv)
        o, v = size(Co, 2), size(Cv, 2)
        F = eigen(Symmetric(reshape(X, o * v, o * v)))
        k = findall(>(0), F.values)
        B = F.vectors[:, k] .* sqrt.(F.values[k])'
        ov = permutedims(reshape(B, o, v, length(k)), (2, 1, 3))
        return MOIntegrals(ov, similar(ov, 0, 0, 0), similar(ov, 0, 0, 0))
    end

    """
        conventional_sums(bs, C, ε, nocc, f) -> (E_corr, E_ss, E_os)

    The restricted MP2 energy as the direct four-index sum over `mo_eri_ovov`'s `(ia|jb)`.
    """
    function conventional_sums(bs, C, ε, nocc, f)
        Co, Cv = split_orbitals(C, nocc, f)
        X = mo_eri_ovov(MDEngine(bs), Co, Cv)
        eo, ev = ε[(f + 1):nocc], ε[(nocc + 1):end]
        ss = os = 0.0
        for b in axes(X, 4), j in axes(X, 3), a in axes(X, 2), i in axes(X, 1)
            d = eo[i] + eo[j] - ev[a] - ev[b]
            x = X[i, a, j, b]
            os += x^2 / d
            ss += x * (x - X[i, b, j, a]) / d
        end
        return (ss + os, ss, os)
    end

    # (ia|jb) = Σ_P X[a, i, P] Y[b, j, P] as `G[a, i, b, j]`.
    function four_index(X, Y)
        vx, ox, n = size(X)
        vy, oy, _ = size(Y)
        return reshape(reshape(X, vx * ox, n) * transpose(reshape(Y, vy * oy, n)), vx, ox, vy, oy)
    end

    """
        ri_sums(ovs, εo, εv) -> (E_corr, E_ss, E_os)

    The MP2 energy as direct sums over the four-index integrals rebuilt from the `ov` blocks: with
    one block (restricted) the closed-shell formulas, with two (α, β) the same-spin sums over
    `i < j` of each spin and the opposite-spin sum. `εo` and `εv` hold the active occupied and the
    virtual energies of each block.
    """
    function ri_sums(ovs, εo, εv)
        ss = os = 0.0
        if length(ovs) == 1
            G = four_index(ovs[1], ovs[1])
            eo, ev = εo[1], εv[1]
            for j in axes(G, 4), b in axes(G, 3), i in axes(G, 2), a in axes(G, 1)
                d = eo[i] + eo[j] - ev[a] - ev[b]
                x = G[a, i, b, j]
                os += x^2 / d
                ss += x * (x - G[b, i, a, j]) / d
            end
        else
            for s in 1:2
                G = four_index(ovs[s], ovs[s])
                eo, ev = εo[s], εv[s]
                for j in axes(G, 4), b in axes(G, 3), i in axes(G, 2), a in axes(G, 1)
                    i < j || continue
                    x = G[a, i, b, j]
                    ss += x * (x - G[b, i, a, j]) / (eo[i] + eo[j] - ev[a] - ev[b])
                end
            end
            G = four_index(ovs[1], ovs[2])
            for j in axes(G, 4), b in axes(G, 3), i in axes(G, 2), a in axes(G, 1)
                os += G[a, i, b, j]^2 / (εo[1][i] + εo[2][j] - εv[1][a] - εv[2][b])
            end
        end
        return (ss + os, ss, os)
    end
end

# Class (a): RI-MP2 parity with the oracle's water/6-31G RI-MP2, its def2-SVP-JKFIT placeholder
# (`oracle-def2-svp-jkfit`) and one frozen orbital, within spec 09's 1e-8 Ha and the `mp2.energy`
# tolerance of the capture `water_mp2_631g` (8871d5f1, key `mp2_correlation`), 1e-9 Ha. QE gives
# −0.12807556791562 against the printed −0.1280755678, a residual of −1.2e-10 (the oracle prints 10
# decimals).
@testitem "mp2: water ri parity" setup = [Fixtures, RISCF, MP2Ref, OracleHarness] begin
    using QuantumEngine.SCF: RestrictedReference
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, mp2
    mol = Fixtures.water()
    r = hf(RestrictedReference(), mol, "6-31g"; tol = 1.0e-10)
    bs = build_basis(mol, "6-31g")
    fc = frozen_core(mol)
    ctx = RIContext(bs, aux_set(mol, "svp"))
    e = mp2(r, ri_mo_integrals(ctx, r.mo_coefficients[1], r.n_alpha, bs.nao - r.n_alpha; frozen = fc); frozen = fc)
    @test fc.n_frozen == 1
    d = e.E_corr - OracleHarness.reference("water_mp2_631g", "mp2_correlation")
    @test abs(d) < 1.0e-8
    @test abs(d) <= OracleHarness.tolerance("water_mp2_631g", "mp2_correlation")
end

# Class (c): RHF MP2 correlation of water/6-31G from Fermi.jl (conventional integrals, all
# electrons and one frozen orbital; test/reference/fermi/energies.toml). QE's MP2 contraction on an
# exact factorization of mo_eri_ovov's integrals measured 1.1e-13 from it in both cases; the
# tolerance is 1e-10. QE's RI-MP2 with def2-universal-jkfit measured +6.85e-6 and +6.90e-6 Ha above
# it (the fitting error of a JK fitting set); the bound is 1e-5.
@testitem "mp2: fermi" setup = [Fixtures, MP2Ref] begin
    using TOML
    using QuantumEngine.SCF: RestrictedReference
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: FrozenCore, ri_mo_integrals, mp2
    ref = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "reference", "fermi", "energies.toml"))["mp2"]["water_rhf_631g"]
    mol = Fixtures.water()
    r = hf(RestrictedReference(), mol, "6-31g")
    bs = build_basis(mol, "6-31g")
    ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
    C, n = r.mo_coefficients[1], r.n_alpha
    for f in (0, 1)
        e_fermi = ref["fermi_mp2_correlation_frozen$(f)"]
        e_exact = mp2(r, exact_mo(bs, C, n, f); frozen = FrozenCore(f))
        @test abs(e_exact.E_corr - e_fermi) < 1.0e-10
        e_ri = mp2(r, ri_mo_integrals(ctx, C, n, bs.nao - n; frozen = FrozenCore(f)); frozen = FrozenCore(f))
        @test 0 < e_ri.E_corr - e_fermi < 1.0e-5
    end
end

# Class (b): the contraction on an exact factorization against the direct four-index sum over
# mo_eri_ovov's integrals, H2/6-31G, measured 7e-18 Ha apart; spec 09's tolerance is 1e-10.
@testitem "mp2: h2 conventional" setup = [Fixtures, MP2Ref] begin
    using QuantumEngine.SCF: RestrictedReference
    using QuantumEngine.Correlation: FrozenCore, mp2
    mol = Fixtures.h2()
    r = hf(RestrictedReference(), mol, "6-31g")
    bs = build_basis(mol, "6-31g")
    C, ε = r.mo_coefficients[1], r.mo_energies[1]
    e = mp2(r, exact_mo(bs, C, 1, 0); frozen = FrozenCore(0))
    ref = conventional_sums(bs, C, ε, 1, 0)
    @test abs(e.E_corr - ref[1]) < 1.0e-10
    @test abs(e.E_ss - ref[2]) < 1.0e-10 && abs(e.E_os - ref[3]) < 1.0e-10
    @test iszero(e.E_ss)
end

# Spec 09: restricted and unrestricted MP2 agree on H2/6-31G to 1e-8 (measured 7e-15 with
# def2-universal-jkfit).
@testitem "mp2: rhf equals uhf" setup = [Fixtures, MP2Ref] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: FrozenCore, ri_mo_integrals, mp2
    mol = Fixtures.h2()
    bs = build_basis(mol, "6-31g")
    ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
    rr = hf(RestrictedReference(), mol, "6-31g")
    ru = hf(UnrestrictedReference(), mol, "6-31g")
    f = FrozenCore(0)
    er = mp2(rr, ri_mo_integrals(ctx, rr.mo_coefficients[1], rr.n_alpha, bs.nao - rr.n_alpha); frozen = f)
    mo = (
        ri_mo_integrals(ctx, ru.mo_coefficients[1], ru.n_alpha, bs.nao - ru.n_alpha),
        ri_mo_integrals(ctx, ru.mo_coefficients[2], ru.n_beta, bs.nao - ru.n_beta),
    )
    eu = mp2(ru, mo; frozen = f)
    @test abs(er.E_corr - eu.E_corr) < 1.0e-8
    @test er.E_corr < 0
end

# Spec 09: the UMP2 correlation of the OH radical (6-31G, def2-universal-jkfit, O 1s frozen) is
# negative. The reference starts from the superposition of atomic densities: the core guess
# reaches a saddle point of the energy (-75.2079 Ha) or, when rounding lets its unstable mode grow,
# the ground state (-75.3632 Ha) only after more than 150 iterations.
@testitem "mp2: oh radical" setup = [MP2Ref] begin
    using QuantumEngine.SCF: UnrestrictedReference
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, mp2
    mol = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.83])]; multiplicity = 2)
    bs = build_basis(mol, "6-31g")
    r = hf(UnrestrictedReference(), mol, "6-31g"; tol = 1.0e-8, max_iterations = 200, guess = SADGuess())
    ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
    fc = frozen_core(mol)
    mo = Tuple(ri_mo_integrals(ctx, r.mo_coefficients[s], n, bs.nao - n; frozen = fc) for (s, n) in ((1, r.n_alpha), (2, r.n_beta)))
    e = mp2(r, mo; frozen = fc)
    @test e.E_corr < 0 && e.E_ss < 0 && e.E_os < 0
    @test e.E_corr == e.E_ss + e.E_os
end

# The O2 triplet UMP2 (6-31G, the oracle's def2-SVP-JKFIT placeholder, two frozen orbitals per
# spin) against NWChem 7.3.1's RI-UMP2 on the same basis, fitting set and V^{-1/2} metric
# (test/reference/nwchem_rimp2), at the `mp2.energy` tolerance, 1e-9 Ha. The oracle's capture
# `o2_ump2_631g` is not a reference: its UHF stops on the energy change alone, and its correlation
# lies 6.33e-7 Ha below (a known oracle defect, docs/src/parity.md).
@testitem "mp2: o2 parity" setup = [Fixtures, RISCF, MP2Ref, OracleHarness] begin
    using TOML
    using QuantumEngine.SCF: UnrestrictedReference
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, mp2
    mol = Fixtures.o2_triplet()
    bs = build_basis(mol, "6-31g")
    r = hf(UnrestrictedReference(), mol, "6-31g"; tol = 1.0e-10, max_iterations = 200)
    ctx = RIContext(bs, aux_set(mol, "svp"))
    fc = frozen_core(mol)
    mo = Tuple(ri_mo_integrals(ctx, r.mo_coefficients[s], n, bs.nao - n; frozen = fc) for (s, n) in ((1, r.n_alpha), (2, r.n_beta)))
    e = mp2(r, mo; frozen = fc)
    out = read(joinpath(pkgdir(QuantumEngine), "test", "reference", "nwchem_rimp2", "o2_rimp2.out"), String)
    e_nwchem = parse(Float64, only(eachmatch(r"Correlation energy +(\S+)", out))[1])
    tol = TOML.parsefile(OracleHarness.TOLERANCES)["mp2"]["energy"]["value"]
    @test abs(e.E_corr - e_nwchem) <= tol
    @test_throws "known oracle defect" OracleHarness.tolerance("o2_ump2_631g", "mp2_correlation")
end

# Class (b): the contraction against direct sums over the four-index integrals rebuilt from the
# same blocks, restricted (water) and unrestricted (OH), in Float64; the rounding of sums of a
# few thousand terms of size ≤ 1e-2 is far below 1e-12.
@testitem "mp2: spin components" setup = [Fixtures, MP2Ref] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, mp2
    near(e, ref) = abs(e.E_corr - ref[1]) < 1.0e-12 && abs(e.E_ss - ref[2]) < 1.0e-12 && abs(e.E_os - ref[3]) < 1.0e-12
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
    r = hf(RestrictedReference(), mol, "6-31g"; tol = 1.0e-10)
    fc = frozen_core(mol)
    n, ε = r.n_alpha, r.mo_energies[1]
    mo = ri_mo_integrals(ctx, r.mo_coefficients[1], n, bs.nao - n; frozen = fc)
    @test near(mp2(r, mo; frozen = fc), ri_sums((mo.ov,), (ε[2:n],), (ε[(n + 1):end],)))

    oh = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.83])]; multiplicity = 2)
    bo = build_basis(oh, "6-31g")
    ru = hf(UnrestrictedReference(), oh, "6-31g"; tol = 1.0e-8, max_iterations = 200, guess = SADGuess())
    co = RIContext(bo, build_basis(oh, "def2-universal-jkfit"))
    fo = frozen_core(oh)
    ns = (ru.n_alpha, ru.n_beta)
    mos = Tuple(ri_mo_integrals(co, ru.mo_coefficients[s], ns[s], bo.nao - ns[s]; frozen = fo) for s in 1:2)
    εo = Tuple(ru.mo_energies[s][2:ns[s]] for s in 1:2)
    εv = Tuple(ru.mo_energies[s][(ns[s] + 1):end] for s in 1:2)
    @test near(mp2(ru, mos; frozen = fo), ri_sums((mos[1].ov, mos[2].ov), εo, εv))
end

@testitem "mp2: frozen core" setup = [Fixtures] begin
    using QuantumEngine.SCF: RestrictedReference, HartreeFock, PackedJK, run_scf
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: FrozenCore, frozen_core, ri_mo_integrals, mp2
    one_atom(s) = Molecule([Atom(s, [0.0, 0.0, 0.0])]; multiplicity = isodd(Atom(s, [0.0, 0.0, 0.0]).Z) ? 2 : 1)
    @test frozen_core(Fixtures.water()).n_frozen == 1
    @test frozen_core(Fixtures.o2_triplet()).n_frozen == 2
    @test iszero(frozen_core(Fixtures.h2()).n_frozen)
    @test [frozen_core(one_atom(s)).n_frozen for s in ("He", "Li", "Ne", "Na", "Ar", "K", "Kr", "Rb", "Xe")] == [0, 1, 1, 5, 5, 9, 9, 18, 18]
    ghost = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("O@", [0.0, 0.0, 2.3])])
    @test frozen_core(ghost).n_frozen == 1
    @test_throws "correlation: no default frozen core for Z = 55 (the table ends at Z = 54); pass FrozenCore(n)" frozen_core(one_atom("Cs"))
    @test_throws "correlation: n_frozen must be ≥ 0, got -1" FrozenCore(-1)
    @test iszero(FrozenCore(0).n_frozen)

    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()))
    ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
    C, n, nv = r.mo_coefficients[1], r.n_alpha, bs.nao - r.n_alpha
    @test_throws "correlation: 5 frozen orbitals leave none of the 5 occupied ones active" ri_mo_integrals(ctx, C, n, nv; frozen = FrozenCore(5))
    mo0 = ri_mo_integrals(ctx, C, n, nv)
    mo2 = ri_mo_integrals(ctx, C, n, nv; frozen = FrozenCore(2))
    @test size(mo0.ov, 2) == 5 && size(mo2.ov, 2) == 3
    # Freezing more orbitals than the default raises the energy toward zero.
    @test mp2(r, mo0; frozen = FrozenCore(0)).E_corr < mp2(r, mo2; frozen = FrozenCore(2)).E_corr < 0
    @test_throws "correlation: 6 frozen orbitals leave none of the 5 occupied ones active" mp2(r, mo0; frozen = FrozenCore(6))
    @test_throws "correlation: ov holds 5 occupied orbitals; the result has 5 with 1 frozen" mp2(r, mo0; frozen = FrozenCore(1))
end

@testitem "mp2: blocks and errors" setup = [Fixtures] begin
    using QuantumEngine.SCF: RestrictedReference, HartreeFock, PackedJK, run_scf
    using QuantumEngine.Integrals: RIContext, ri_mo_tensor
    using QuantumEngine.Correlation: FrozenCore, MOIntegrals, MP2Workspace, ri_mo_integrals, mp2, mp2_energy!
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()))
    ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
    C, n, nv = r.mo_coefficients[1], r.n_alpha, bs.nao - r.n_alpha
    f = FrozenCore(1)
    mo = ri_mo_integrals(ctx, C, n, nv; blocks = (:ov, :oo, :vv), frozen = f)
    @test mo.ov == ri_mo_tensor(ctx, C[:, (n + 1):end], C[:, 2:n])
    @test mo.oo == ri_mo_tensor(ctx, C[:, 2:n], C[:, 2:n])
    @test mo.vv == ri_mo_tensor(ctx, C[:, (n + 1):end], C[:, (n + 1):end])
    only_oo = ri_mo_integrals(ctx, C, n, nv; blocks = (:oo,), frozen = f)
    @test isempty(only_oo.ov) && isempty(only_oo.vv) && only_oo.oo == mo.oo
    # A truncated virtual space is read from the front of the virtual orbitals.
    @test size(ri_mo_integrals(ctx, C, n, 3).ov, 1) == 3

    @test_throws "correlation: unknown block vo; the blocks are :ov, :oo and :vv" ri_mo_integrals(ctx, C, n, nv; blocks = (:vo,))
    @test_throws "correlation: nocc and nvir must be ≥ 0, got -1 and 3" ri_mo_integrals(ctx, C, -1, 3)
    @test_throws "correlation: C has 13 orbitals, fewer than nocc + nvir = 14" ri_mo_integrals(ctx, C, n, nv + 1)
    @test_throws DimensionMismatch ri_mo_integrals(ctx, C[1:12, :], n, nv)

    ws = MP2Workspace{Float64}(mo)
    small = ri_mo_integrals(ctx, C, n, 3; frozen = f)
    @test_throws "correlation: ov has 4 occupied and 3 virtual orbitals, the workspace was built for 4 and 8" mp2_energy!(ws, small, r.mo_energies[1], f)
    @test_throws "correlation: ε holds 12 energies, fewer than the 13 the orbitals need" mp2_energy!(ws, mo, r.mo_energies[1][1:12], f)
    @test_throws "correlation: nworkers must be ≥ 1, got 0" MP2Workspace{Float64}(mo; nworkers = 0)
    big = MOIntegrals(zeros(9, 4, 2), zeros(0, 0, 0), zeros(0, 0, 0))
    @test_throws "correlation: ov holds 9 virtual orbitals; the result has 8" mp2(r, big; frozen = f)
end

# `ri_mo_integrals` reads `C` in linear order and `mp2_energy!` reads `ε` through its own axes, so
# an OffsetArray or a view gives the `==` result.
@testitem "mp2: generic inputs" setup = [Fixtures] begin
    using OffsetArrays: OffsetArray
    using QuantumEngine.SCF: RestrictedReference, HartreeFock, PackedJK, run_scf
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: FrozenCore, MP2Workspace, ri_mo_integrals, mp2_energy!
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()))
    ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
    C, ε, n, nv = r.mo_coefficients[1], r.mo_energies[1], r.n_alpha, bs.nao - r.n_alpha
    f = FrozenCore(1)
    mo = ri_mo_integrals(ctx, C, n, nv; frozen = f)
    @test ri_mo_integrals(ctx, OffsetArray(C, -3, 7), n, nv; frozen = f).ov == mo.ov
    @test ri_mo_integrals(ctx, view(C, :, :), n, nv; frozen = f).ov == mo.ov
    ws = MP2Workspace{Float64}(mo)
    e = mp2_energy!(ws, mo, ε, f)
    @test mp2_energy!(ws, mo, OffsetArray(ε, -5), f) == e
    @test mp2_energy!(ws, mo, view(ε, :), f) == e
end

# The oracle's def2-SVP-JKFIT placeholder: def2-universal-jkfit's metric is too ill-conditioned for
# a Float32 context.
@testitem "mp2: float32" setup = [Fixtures, RISCF] begin
    using QuantumEngine.SCF: RestrictedReference, HartreeFock, PackedJK, run_scf
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: FrozenCore, MP2Workspace, ri_mo_integrals, mp2, mp2_energy!
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()))
    ctx = RIContext(bs, aux_set(mol, "svp"))
    C, ε, n, nv = r.mo_coefficients[1], r.mo_energies[1], r.n_alpha, bs.nao - r.n_alpha
    f = FrozenCore(1)
    e64 = mp2(r, ri_mo_integrals(ctx, C, n, nv; frozen = f); frozen = f)
    orc = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")]
    bs32 = build_basis(mol, "6-31g", Float32)
    ctx32 = RIContext(bs32, build_basis(mol, "oracle-def2-svp-jkfit", Float32; paths = orc))
    mo32 = ri_mo_integrals(ctx32, Float32.(C), n, nv; frozen = f)
    @test eltype(mo32.ov) == Float32
    e32 = mp2_energy!(MP2Workspace{Float32}(mo32), mo32, Float32.(ε), f)
    @test e32.E_corr isa Float32
    # Float32 orbitals and integrals: a relative error of a few times 1e-6 of the correlation energy.
    @test abs(e32.E_corr - e64.E_corr) < 1.0e-5 * abs(e64.E_corr)
end

# Four workers in a child process with four default threads (`test/threads/correlation_threads_child.jl`).
@testitem "mp2: determinism" begin
    child = joinpath(pkgdir(QuantumEngine), "test", "threads", "correlation_threads_child.jl")
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) $child`
    env = ("JULIA_NUM_THREADS" => "4,0", "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
    buf = IOBuffer()
    run(pipeline(ignorestatus(addenv(cmd, env...)); stdout = buf, stderr = buf))
    out = String(take!(buf))
    ok = occursin("DONE mp2 threads\n", out) && !occursin("FAIL", out)
    ok || print(out)
    @test ok
end

@testitem "mp2: constructors hold the StrictMode policy" tags = [:checks] begin
    using QuantumEngine.Correlation: FrozenCore, MOIntegrals, MP2Workspace
    using StrictModeTest: test_signatures
    sigs = Any[(FrozenCore, (Int,))]
    for T in (Float64, Float32)
        A = Array{T, 3}
        MO = MOIntegrals{T, A}
        push!(sigs, (MOIntegrals, (A, A, A)), (MP2Workspace{T}, (MO,)), (MP2Workspace{T}, (NTuple{2, MO},)))
        for mo in (MO, NTuple{2, MO})
            push!(sigs, (Core.kwcall, (NamedTuple{(:nworkers,), Tuple{Int}}, Type{MP2Workspace{T}}, mo)))
        end
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

@testitem "mp2: the input's energy and the MO integrals hold the StrictMode policy" tags = [:checks] begin
    using QuantumEngine: Atom, Molecule, BasisSet
    using QuantumEngine.Correlation: FrozenCore, _mo_integrals
    using QuantumEngine.Integrals: _ri_metric
    using QuantumEngine.SCF: SCFResult, RestrictedReference, UnrestrictedReference, correlation_energy
    using StrictModeTest: test_signatures
    sigs = Any[]
    for T in (Float64, Float32)
        B = BasisSet{T}
        for (R, N) in ((RestrictedReference, 1), (UnrestrictedReference, 2))
            push!(sigs, (correlation_energy, (SCFResult{R, N, T}, NTuple{2, Float64}, Molecule{T, Vector{Atom{T}}}, B, B, Int)))
            push!(sigs, (_mo_integrals, (NTuple{N, Matrix{T}}, NTuple{N, Int}, B, B, Symbol, Tuple{Symbol}, FrozenCore, Int)))
        end
        push!(sigs, (_ri_metric, (Type{T}, B, typeof(QuantumEngine.Integrals.boys!), Float64, Int)))
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end
