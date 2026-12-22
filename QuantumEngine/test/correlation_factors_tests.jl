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

# The coefficients are copied, so offset axes give the same factors; Float32 agrees to its own rounding.
@testitem "exact factors: generic inputs and Float32" setup = [Fixtures] begin
    using OffsetArrays: OffsetArray
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, PackedJK
    using QuantumEngine.Integrals: PackedERI, MDEngine
    using QuantumEngine.Correlation: exact_mo_integrals, mp2, FrozenCore, MP2Workspace, mp2_energy!
    mol = Fixtures.water()
    eri(T) = PackedERI(MDEngine(build_basis(mol, "sto-3g", T)); memory_limit_bytes = 10^8)
    r = run_scf(RestrictedReference(), mol, build_basis(mol, "sto-3g"), HartreeFock(PackedJK()))
    C, f = r.mo_coefficients[1], FrozenCore(1)
    mo = exact_mo_integrals(eri(Float64), C, 5, 2; frozen = f, memory_limit_bytes = 10^8)
    @test exact_mo_integrals(eri(Float64), OffsetArray(C, -3, 7), 5, 2; frozen = f, memory_limit_bytes = 10^8).ov == mo.ov
    m32 = exact_mo_integrals(eri(Float32), Float32.(C), 5, 2; frozen = f, memory_limit_bytes = 10^8)
    e32 = mp2_energy!(MP2Workspace{Float32}(m32), m32, Float32.(r.mo_energies[1]), f)
    E = mp2(r, mo; frozen = f).E_corr
    # Class (c): measured 8.6e-7.
    @test eltype(m32.ov) === Float32 && abs(e32.E_corr - E) < 1.0e-5 * abs(E)
end

@testitem "mo integrals: fitted and exact" setup = [Fixtures] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, RestrictedOpenReference, HartreeFock, PackedJK
    using QuantumEngine.Integrals: PackedERI, MDEngine, RIContext
    using QuantumEngine.Correlation: mo_integrals, exact_mo_integrals, ri_mo_integrals, MOIntegrals, FrozenCore, ccsd
    mol = Fixtures.h2()
    bs, aux = build_basis(mol, "sto-3g"), build_basis(mol, "def2-universal-jkfit")
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()))
    C, f, eri = r.mo_coefficients[1], FrozenCore(0), PackedERI(MDEngine(bs); memory_limit_bytes = 10^6)
    exact = mo_integrals(r, bs, aux; integrals = :exact)
    @test exact isa MOIntegrals{Float64, Array{Float64, 3}} && exact.vv == exact_mo_integrals(eri, C, 1, 1; memory_limit_bytes = 10^6).vv
    @test mo_integrals(r, bs, aux).ov == ri_mo_integrals(RIContext(bs, aux), C, 1, 1).ov
    @test ccsd(r, exact; frozen = f).E_corr < 0
    u = run_scf(UnrestrictedReference(), mol, bs, HartreeFock(PackedJK()))
    @test length(mo_integrals(u, bs, aux; integrals = :exact)) == 2
    @test_throws "correlation: integrals must be :fitted or :exact, got :none" mo_integrals(r, bs, aux; integrals = :none)
    h = Fixtures.h_atom()
    ro = run_scf(RestrictedOpenReference(), h, build_basis(h, "sto-3g"), HartreeFock(PackedJK()))
    @test_throws "not defined on a restricted open-shell result" mo_integrals(ro, bs, aux)
end
