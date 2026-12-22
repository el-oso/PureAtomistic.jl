# Kohn–Sham energies against NWChem 7.3.1 (test/reference/dft/energies.toml): the converged-grid limit
# on a fine explicit grid, and the matched level-1 grid.

@testmodule KSReference begin
    using QuantumEngine
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: KohnSham, PackedJK, RestrictedReference, UnrestrictedReference, run_scf, SCFOptions
    using QuantumEngine.DFT: resolve_functional
    using TOML

    export NWCHEM, energy, ks_energy

    const NWCHEM = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "reference", "dft", "energies.toml"))

    "The NWChem energy of `key` (`\"lda\"`, ..., `\"o2_pbe\"`) at its converged limit or at its matched grid."
    energy(table::AbstractString, key::AbstractString) = NWCHEM[table][key]["energy"]::Float64

    # Room above the default 50 iterations for the O2 runs (O2 PBE on the L770 grid takes 16).
    const OPTIONS = SCFOptions(energy_tol = 1.0e-10, max_iterations = 100)

    "The QE energy of `mol` with the functional `name` on the grid `grid`."
    function ks_energy(mol, name::Symbol, grid)
        ref = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()
        m = KohnSham(resolve_functional(Val(name), Float64), PackedJK(); grid)
        return run_scf(ref, mol, build_basis(mol, "6-31g"), m; options = OPTIONS).energy
    end
end

# The limit is NWChem's patched build on a (600, 5810) grid. QE's levels are the oracle's and use the
# L302 angular rule, which is 2e-7 (water LDA) to 8.5e-7 Ha (O2 PBE) short of that limit, so the limit
# is compared on `AtomicGridSpec(150, 770)`, the largest Lebedev rule shipped. L770 is not a limit
# converged to 1e-9: ∫ρ moves by 3e-8 from L590 to L770.
#
# Measured QE − NWChem at L302 / L434 / L590 / L770 and the last difference E(L770) − E(L590), in Ha:
#   water lda    +1.98e-7  +1.16e-7  −3.70e-8  −4.1e-9    +3.29e-8
#   water pbe    +2.36e-8  +1.27e-7  −2.65e-8  −3.4e-9    +2.32e-8
#   water blyp   −9.9e-9   +1.85e-7  −1.76e-8  −9.4e-9    +8.2e-9
#   water b3lyp  +9.4e-9   +1.44e-7  −1.66e-8  −7.2e-9    +9.4e-9
#   water pbe0   +4.38e-8  +8.3e-8   −2.31e-8  −1.5e-9    +2.16e-8
#   o2 pbe       +8.49e-7  −1.90e-7  +8.45e-8  −1.6e-8    −1.00e-7
#   o2 b3lyp     +6.72e-7  −1.08e-7  +5.17e-8  −2.1e-8    −7.3e-8
@testitem "ks: water reference" setup = [Fixtures, KSReference] begin
    using QuantumEngine.DFT: AtomicGridSpec
    for name in (:lda, :pbe0)
        e = KSReference.ks_energy(Fixtures.water(), name, AtomicGridSpec(150, 770))
        d = e - KSReference.energy("limit", string(name))
        println("ks: water $name, E_QE - E_NWChem at L770 = $d")
        @test abs(d) <= 1.0e-7
    end
end

# The remaining functionals run in the full suite, not on every push.
@testitem "ks: water reference, other functionals" setup = [Fixtures, KSReference] begin
    using QuantumEngine.DFT: AtomicGridSpec
    for name in (:pbe, :blyp, :b3lyp)
        e = KSReference.ks_energy(Fixtures.water(), name, AtomicGridSpec(150, 770))
        d = e - KSReference.energy("limit", string(name))
        println("ks: water $name, E_QE - E_NWChem at L770 = $d")
        @test abs(d) <= 1.0e-7
    end
end

@testitem "ks: o2 reference" setup = [Fixtures, KSReference] begin
    using QuantumEngine.DFT: AtomicGridSpec
    for name in (:b3lyp,)
        e = KSReference.ks_energy(Fixtures.o2_triplet(), name, AtomicGridSpec(150, 770))
        d = e - KSReference.energy("limit", "o2_$name")
        println("ks: o2 $name, E_QE - E_NWChem at L770 = $d")
        @test abs(d) <= 1.0e-7
    end
end

@testitem "ks: o2 reference, pbe" setup = [Fixtures, KSReference] begin
    using QuantumEngine.DFT: AtomicGridSpec
    e = KSReference.ks_energy(Fixtures.o2_triplet(), :pbe, AtomicGridSpec(150, 770))
    d = e - KSReference.energy("limit", "o2_pbe")
    println("ks: o2 pbe, E_QE - E_NWChem at L770 = $d")
    @test abs(d) <= 1.0e-7
end

# QE's level-1 grid (75 Mura–Knowles points, L302, Becke) against NWChem on the matched setting
# (75 radial points, 74 kept for O, L302, radial scale 3.3 R_BS; test/reference/dft/README.md). The
# grid path agrees to 1e-7 for every case; measured QE − NWChem in Ha: water lda +9.9e-8, pbe +3.2e-8,
# blyp +2.7e-8, b3lyp +2.9e-8, pbe0 +3.2e-8; o2 pbe +2.5e-8, b3lyp +3.0e-8.
@testitem "ks: matched grid" setup = [Fixtures, KSReference] begin
    using QuantumEngine.DFT: grid_level_spec
    for (mol, name, key) in (
            (Fixtures.water(), :lda, "lda"), (Fixtures.water(), :pbe, "pbe"), (Fixtures.o2_triplet(), :b3lyp, "o2_b3lyp"),
        )
        d = KSReference.ks_energy(mol, name, grid_level_spec(1)) - KSReference.energy("matched", key)
        println("ks: matched grid $key, E_QE - E_NWChem = $d")
        @test abs(d) <= 1.0e-7
    end
end

# The remaining cases run in the full suite, not on every push.
@testitem "ks: matched grid, other cases" setup = [Fixtures, KSReference] begin
    using QuantumEngine.DFT: grid_level_spec
    for (mol, name, key) in (
            (Fixtures.water(), :blyp, "blyp"), (Fixtures.water(), :b3lyp, "b3lyp"), (Fixtures.water(), :pbe0, "pbe0"),
            (Fixtures.o2_triplet(), :pbe, "o2_pbe"),
        )
        d = KSReference.ks_energy(mol, name, grid_level_spec(1)) - KSReference.energy("matched", key)
        println("ks: matched grid $key, E_QE - E_NWChem = $d")
        @test abs(d) <= 1.0e-7
    end
end
