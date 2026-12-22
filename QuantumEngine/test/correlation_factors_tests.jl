# The exact three-index MO factors of `Correlation` against the four-index transforms and Fermi.jl.

@testitem "exact factors: integrals" setup = [Fixtures, MP2Ref] begin
    using QuantumEngine.SCF: RestrictedReference
    using QuantumEngine.Integrals: MDEngine, PackedERI, mo_eri_ovov, mo_eri_oovv
    using QuantumEngine.Correlation: FrozenCore, exact_mo_integrals
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    eng = MDEngine(bs)
    eri = PackedERI(eng; memory_limit_bytes = 10^8)
    C, n = hf(RestrictedReference(), mol, "sto-3g").mo_coefficients[1], 5
    for f in (0, 1)
        mo = exact_mo_integrals(eri, C, n, bs.nao - n; frozen = FrozenCore(f), memory_limit_bytes = 10^8)
        Co, Cv = C[:, (f + 1):n], C[:, (n + 1):end]
        naux = size(mo.ov, 3)
        flat(B) = reshape(B, :, naux)
        ovov = permutedims(mo_eri_ovov(eng, Co, Cv), (2, 1, 4, 3))
        oovv = mo_eri_oovv(eng, Co, Cv)
        # Rounding of the diagonalization and of two transformations over nao² products, integrals of size ≤ 5.
        tol = 64 * eps() * bs.nao^2
        d1 = maximum(abs, flat(mo.ov) * transpose(flat(mo.ov)) - reshape(ovov, length(Co[1, :]) * size(Cv, 2), :))
        d2 = maximum(abs, flat(mo.oo) * transpose(flat(mo.vv)) - reshape(oovv, size(Co, 2)^2, :))
        @test d1 <= tol
        @test d2 <= tol
    end
end

# Class (c): `mp2: fermi`'s references, measured 1.1e-13 Ha.
@testitem "exact factors: mp2" setup = [Fixtures, MP2Ref] begin
    using TOML
    using QuantumEngine.SCF: RestrictedReference
    using QuantumEngine.Integrals: MDEngine, PackedERI
    using QuantumEngine.Correlation: FrozenCore, exact_mo_integrals, mp2
    ref = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "reference", "fermi", "energies.toml"))["mp2"]["water_rhf_631g"]
    mol = Fixtures.water()
    r = hf(RestrictedReference(), mol, "6-31g")
    bs = build_basis(mol, "6-31g")
    eri = PackedERI(MDEngine(bs); memory_limit_bytes = 10^8)
    for f in (0, 1)
        mo = exact_mo_integrals(eri, view(r.mo_coefficients[1], :, :), r.n_alpha, bs.nao - r.n_alpha; frozen = FrozenCore(f), memory_limit_bytes = 10^8)
        e = mp2(r, mo; frozen = FrozenCore(f)).E_corr
        @test abs(e - ref["fermi_mp2_correlation_frozen$(f)"]) < 1.0e-11
    end
end

@testitem "exact factors: refused" setup = [Fixtures] begin
    using QuantumEngine.Integrals: MDEngine, PackedERI
    using QuantumEngine.Correlation: FrozenCore, exact_mo_integrals
    bs = build_basis(Fixtures.h2(), "sto-3g")
    eri = PackedERI(MDEngine(bs); memory_limit_bytes = 10^6)
    # Three function pairs: 4 · 3² · 8 bytes.
    @test_throws "correlation: the exact factorization needs 288 bytes, above memory_limit_bytes = 287" exact_mo_integrals(eri, zeros(2, 2), 1, 1; memory_limit_bytes = 287)
    @test_throws "correlation: C has 3 rows, the integrals 2 functions" exact_mo_integrals(eri, zeros(3, 2), 1, 1; memory_limit_bytes = 288)
    @test_throws "correlation: 1 frozen orbitals leave none of the 1 occupied ones active" exact_mo_integrals(eri, zeros(2, 2), 1, 1; frozen = FrozenCore(1), memory_limit_bytes = 288)
end
