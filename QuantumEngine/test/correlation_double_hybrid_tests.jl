# Double-hybrid energies: the functional weights and fractions of the registry, the PT2 arithmetic of
# `double_hybrid_energy`, and water/6-31G of the three double hybrids against NWChem and the oracle.

# The correlation weight 1 − c (and the exchange weight 1 − a_x) sit inside the functional: the
# energy density of each double hybrid is the weighted sum of its components. Each side is two
# products and one sum of two terms of one sign, 3 roundings, so 1e-15 relative is a bound.
@testitem "registry: double hybrids" begin
    using QuantumEngine.DFT: resolve_functional, exx, pt2
    for (name, ax, c) in ((:b2plyp, 0.53, (0.27, 0.27)), (:dsd_pbep86, 0.7, (0.53, 0.25)), (:mpw2plyp, 0.55, (0.25, 0.25)))
        spec = resolve_functional(Val(name))
        @test exx(spec) == ax
        @test pt2(spec) == c
    end
end

@testitem "double hybrid: fractions" begin
    using QuantumEngine.DFT: resolve_functional, exx, pt2
    using PureXC
    for (name, parts, ax, c) in (
            (:b2plyp, (b88_x(), lyp_c()), 0.53, (0.27, 0.27)),
            (:mpw2plyp, (mpw91_x(), lyp_c()), 0.55, (0.25, 0.25)),
        )
        spec = resolve_functional(Val(name))
        @test exx(spec) == ax
        @test pt2(spec) == c
        bad_density = Tuple[]
        for (ρ, σ) in ((0.1, 0.01), (1.0, 0.5), (1.0e-3, 1.0e-6), (10.0, 30.0), (0.02, 0.2))
            ref = (1 - ax) * energy_density(parts[1], ρ, σ) + (1 - c[1]) * energy_density(parts[2], ρ, σ)
            abs(energy_density(spec.functional, ρ, σ) - ref) <= 1.0e-15 * abs(ref) || push!(bad_density, (ρ, σ))
        end
        @test isempty(bad_density)
    end
    # DSD-PBEP86 weights its correlation by cc = 0.43, not by 1 − c.
    spec = resolve_functional(Val(:dsd_pbep86))
    @test exx(spec) == 0.7
    @test pt2(spec) == (0.53, 0.25)
    bad_dsd = Tuple[]
    for (ρ, σ) in ((0.1, 0.01), (1.0, 0.5), (1.0e-3, 1.0e-6), (10.0, 30.0), (0.02, 0.2))
        ref = (1 - 0.7) * energy_density(pbe_x(), ρ, σ) + 0.43 * energy_density(p86_c(), ρ, σ)
        abs(energy_density(spec.functional, ρ, σ) - ref) <= 1.0e-15 * abs(ref) || push!(bad_dsd, (ρ, σ))
    end
    @test isempty(bad_dsd)
end

# `E_pt2 = c_os E_os + c_ss E_ss` and `E_total = E_scf + E_pt2` on exact (conventional) MP2 of an RHF
# run, the oracle's `0.27 E_MP2` of B2PLYP among them, and on a UHF run (density fitted: the two spins
# share one fitting dimension); the sums are the same expressions as the function's, so equality is exact.
@testitem "double hybrid: arithmetic" setup = [Fixtures, MP2Ref] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    using QuantumEngine.Correlation: frozen_core, mp2, double_hybrid_energy, ri_mo_integrals
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.DFT: resolve_functional, pt2
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    fc = frozen_core(mol)
    r = hf(RestrictedReference(), mol, "6-31g"; tol = 1.0e-10)
    mo = exact_mo(bs, r.mo_coefficients[1], r.n_alpha, fc.n_frozen)
    e = mp2(r, mo; frozen = fc)
    for name in (:b2plyp, :dsd_pbep86, :mpw2plyp)
        spec = resolve_functional(Val(name))
        co, cs = pt2(spec)
        d = double_hybrid_energy(r, spec, mo; frozen = fc)
        @test d.E_pt2 == co * e.E_os + cs * e.E_ss
        @test d.E_total == r.energy + d.E_pt2
    end
    b2 = double_hybrid_energy(r, resolve_functional(Val(:b2plyp)), mo; frozen = fc)
    @test b2.E_pt2 ≈ 0.27 * e.E_corr rtol = 1.0e-14
    @test double_hybrid_energy(r, resolve_functional(Val(:rhf)), mo; frozen = fc) == (E_total = r.energy, E_pt2 = 0.0)

    cation = Molecule(mol.atoms; charge = 1, multiplicity = 2)
    bc = build_basis(cation, "6-31g")
    fu = frozen_core(cation)
    u = hf(UnrestrictedReference(), cation, "6-31g"; tol = 1.0e-10, max_iterations = 200, guess = SADGuess())
    ctx = RIContext(bc, build_basis(cation, "def2-universal-jkfit"))
    mos = Tuple(ri_mo_integrals(ctx, u.mo_coefficients[s], n, bc.nao - n; frozen = fu) for (s, n) in ((1, u.n_alpha), (2, u.n_beta)))
    eu = mp2(u, mos; frozen = fu)
    spec = resolve_functional(Val(:dsd_pbep86))
    du = double_hybrid_energy(u, spec, mos; frozen = fu)
    @test du.E_pt2 == 0.53 * eu.E_os + 0.25 * eu.E_ss
    @test du.E_total == u.energy + du.E_pt2
end

# `mp2`'s errors reach the caller.
@testitem "double hybrid: errors" setup = [Fixtures, MP2Ref] begin
    using QuantumEngine.SCF: RestrictedReference
    using QuantumEngine.Correlation: FrozenCore, frozen_core, double_hybrid_energy
    using QuantumEngine.DFT: resolve_functional, pt2
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = hf(RestrictedReference(), mol, "6-31g"; tol = 1.0e-10)
    mo = exact_mo(bs, r.mo_coefficients[1], r.n_alpha, 1)
    @test_throws "correlation:" double_hybrid_energy(r, resolve_functional(Val(:b2plyp)), mo; frozen = FrozenCore(r.n_alpha))
end

@testmodule DHRun begin
    using QuantumEngine
    using QuantumEngine.SCF: KohnSham, PackedJK, RestrictedReference, run_scf, SCFOptions
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, mp2, double_hybrid_energy
    using TOML

    export ks_run, conventional, ri

    "The restricted Kohn–Sham run of `mol` in 6-31G with the functional `name` on grid level 1."
    function ks_run(mol, name::Symbol)
        spec = resolve_functional(Val(name), Float64)
        m = KohnSham(spec, PackedJK(); grid = grid_level_spec(1))
        r = run_scf(RestrictedReference(), mol, build_basis(mol, "6-31g"), m; options = SCFOptions(energy_tol = 1.0e-10, max_iterations = 100))
        return r, spec
    end

    "`(mp2, double_hybrid_energy)` on exact four-index integrals, one frozen orbital."
    function conventional(exact_mo, mol, r, spec)
        fc = frozen_core(mol)
        mo = exact_mo(build_basis(mol, "6-31g"), r.mo_coefficients[1], r.n_alpha, fc.n_frozen)
        return mp2(r, mo; frozen = fc), double_hybrid_energy(r, spec, mo; frozen = fc)
    end

    "`(mp2, double_hybrid_energy)` with the density fitting of the oracle's def2-SVP-JKFIT placeholder."
    function ri(mol, r, spec)
        bs = build_basis(mol, "6-31g")
        dir = joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")
        ctx = RIContext(bs, build_basis(mol, "oracle-def2-svp-jkfit"; paths = [dir]))
        fc = frozen_core(mol)
        mo = ri_mo_integrals(ctx, r.mo_coefficients[1], r.n_alpha, bs.nao - r.n_alpha; frozen = fc)
        return mp2(r, mo; frozen = fc), double_hybrid_energy(r, spec, mo; frozen = fc)
    end
end

# Water/6-31G on the matched level-1 grid against NWChem 7.3.1 (test/reference/dft/energies.toml):
# the Kohn–Sham part, the conventional MP2 on its orbitals with one frozen orbital, and the total.
# QE − NWChem in Ha: B2PLYP KS +1.56e-8, MP2 +1.65e-9, total +1.60e-8; DSD-PBEP86 KS
# +2.2e-7, same-spin −2.0e-9, opposite-spin −1.8e-10, scaled −2.5e-9, total +2.2e-7. The DSD-PBEP86
# Kohn–Sham part is the one that does not converge to 1e-9 Ha with the grid (energies.toml README),
# so its bound is 3e-7; every other bound is the value rounded up. The spin-component
# references are the limit-grid values of `[limit.dsd_pbep86]`.
@testitem "double hybrid: b2plyp reference" setup = [Fixtures, MP2Ref, DHRun] begin
    using TOML
    ref = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "reference", "dft", "energies.toml"))["matched"]
    mol = Fixtures.water()
    r, spec = DHRun.ks_run(mol, :b2plyp)
    e, d = DHRun.conventional(MP2Ref.exact_mo, mol, r, spec)
    println("double hybrid: b2plyp KS $(r.energy - ref["b2plyp"]["energy"]), MP2 $(e.E_corr - ref["b2plyp"]["mp2"]), total $(d.E_total - ref["b2plyp"]["total"])")
    @test abs(r.energy - ref["b2plyp"]["energy"]) <= 2.0e-8
    @test abs(e.E_corr - ref["b2plyp"]["mp2"]) <= 2.0e-9
    @test abs(d.E_total - ref["b2plyp"]["total"]) <= 2.0e-8
end

# DSD-PBEP86 against NWChem (bounds above) and the mPW2PLYP pin below.
@testitem "double hybrid: dsd and mpw2plyp" setup = [Fixtures, MP2Ref, DHRun] begin
    using TOML
    ref = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "reference", "dft", "energies.toml"))["matched"]
    mol = Fixtures.water()
    r, spec = DHRun.ks_run(mol, :dsd_pbep86)
    e, d = DHRun.conventional(MP2Ref.exact_mo, mol, r, spec)
    x = ref["dsd_pbep86"]
    lim = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "reference", "dft", "energies.toml"))["limit"]["dsd_pbep86"]
    println("double hybrid: dsd KS $(r.energy - x["energy"]), total $(d.E_total - x["total"])")
    @test abs(r.energy - x["energy"]) <= 3.0e-7
    @test abs(e.E_ss - lim["same_spin"]) <= 3.0e-9
    @test abs(e.E_os - lim["opposite_spin"]) <= 2.0e-10
    @test abs(d.E_pt2 - x["scs_mp2"]) <= 3.0e-9
    @test abs(d.E_total - x["total"]) <= 3.0e-7

    # mPW2PLYP has no NWChem reference (energies.toml README): a class-(c) pin of the water/6-31G
    # total on the matched grid with conventional MP2 and one frozen orbital, −76.29349901868 Ha,
    # with a_x = 0.55, c = 0.25 and mPW91 exchange (Schwabe and Grimme, Phys. Chem. Chem. Phys. 8,
    # 4398 (2006)); it changes only when the grid, the functional or the MP2 does.
    r, spec = DHRun.ks_run(mol, :mpw2plyp)
    e, d = DHRun.conventional(MP2Ref.exact_mo, mol, r, spec)
    @test abs(d.E_total - -76.29349901868) <= 1.0e-8
    @test d.E_pt2 == 0.25 * e.E_os + 0.25 * e.E_ss
end

# The oracle's B2PLYP on water/6-31G (capture `water_b2plyp_631g_1e10`, level-1 grid, its
# def2-SVP-JKFIT placeholder): its SCF energy carries the AO-screening defect (references.toml), and
# its MP2 runs on those orbitals, so the gap of the SCF reaches the MP2 lines. QE (same fitting
# set) − oracle: SCF +4.4e-7 Ha, full MP2 +6.5e-7 Ha, scaled term +1.75e-7 Ha, total +6.1e-7 Ha; the bounds are those rounded up. The
# four lines are the SCF energy, the full MP2, the scaled PT2 and the total; the SCF and total lines
# are the oracle's defective values, so they are bounded by the gap itself, not by a parity row.
# The oracle's DSD-PBEP86 and mPW2PLYP lines are not compared: its DSD-PBEP86 scales the full MP2 by 0.46
# instead of 0.53 and 0.25 on the spin components, and the full MP2 of both differs by 1.1e-3 and
# 9.5e-5 Ha from QE's (docs/src/correlation.md).
@testitem "double hybrid: b2plyp oracle" setup = [Fixtures, DHRun, OracleHarness] begin
    mol = Fixtures.water()
    r, spec = DHRun.ks_run(mol, :b2plyp)
    e, d = DHRun.ri(mol, r, spec)
    dfull = e.E_corr - OracleHarness.reference("water_b2plyp_631g_1e10", "dh_full_mp2")
    dpt2 = d.E_pt2 - OracleHarness.reference("water_b2plyp_631g_1e10", "dh_scaled_pt2")
    println("double hybrid: b2plyp full MP2 − oracle = $dfull, scaled − oracle = $dpt2")
    dscf = r.energy - OracleHarness.reference("water_b2plyp_631g_1e10", "total_energy")
    dtot = d.E_total - OracleHarness.reference("water_b2plyp_631g_1e10", "dh_total_energy")
    println("double hybrid: b2plyp scf − oracle = $dscf, total − oracle = $dtot")
    @test abs(dscf) <= 5.0e-7
    @test abs(dtot) <= 7.0e-7
    @test abs(dfull) <= 1.0e-6
    @test abs(dpt2) <= 3.0e-7
    @test_throws "known oracle defect" OracleHarness.tolerance("water_b2plyp_631g_1e10", "dh_total_energy")
end
