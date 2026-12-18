# Kohn–Sham energies of the gradient-corrected functionals against the oracle's captures (8871d5f1,
# grid level 1). The oracle keeps an AO at a grid point only when |φ| > 1e-15 and drops its gradient
# with it (dft/vxc.rs:221 restricted, :683 unrestricted), which makes σ wrong on the nodal planes of
# p functions. `Screen.exc` evaluates E_xc with that screening on QuantumEngine's converged density
# on the same grid; replacing E_xc by it in QuantumEngine's total energy gives the energy the
# oracle's own functional assigns to that density, which is stationary in the density to second order.

@testmodule Screen begin
    using QuantumEngine
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: KohnSham, PackedJK, RestrictedReference, UnrestrictedReference, run_scf, SCFOptions
    using QuantumEngine.DFT: resolve_functional, build_grid, grid_level_spec, AOBatch, evaluate_aos!, density!, batch_rho, batch_sigma
    using PureXC: xc_outputs, xc_evaluate!

    export run_ks, exc, emulated_total

    _rho(ρ::AbstractVector, p) = ρ[p]
    _rho(ρ::AbstractMatrix, p) = ρ[1, p] + ρ[2, p]

    "The level-1 Kohn–Sham run of `mol` with the functional `name`, converged to 1e-10."
    function run_ks(mol, name::Symbol)
        ref = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()
        m = KohnSham(resolve_functional(Val(name), Float64), PackedJK(); grid = grid_level_spec(1))
        return run_scf(ref, mol, build_basis(mol, "6-31g"), m; options = SCFOptions(energy_tol = 1.0e-10, max_iterations = 100))
    end

    """
        exc(mol, name, r; screen) -> E_xc

    The exchange-correlation energy of the functional `name` at the density of `r` on the level-1
    grid. With `screen`, an AO whose value at a point is 1e-15 or less in magnitude is dropped there
    with its gradient, as the oracle does.
    """
    function exc(mol, name::Symbol, r; screen::Bool, rho_min = 1.0e-12)
        bs = build_basis(mol, "6-31g")
        grid = build_grid(mol, bs, grid_level_spec(1))
        f = resolve_functional(Val(name), Float64).functional
        b = AOBatch{Float64}(bs.nao, grid.max_batch)
        s = Val(length(r.density))
        E = 0.0
        for (ib, range) in pairs(grid.batches)
            evaluate_aos!(b, bs, grid.points, range, grid.shell_lists[ib])
            if screen
                for p in 1:b.npts, μ in 1:b.nφ
                    if !(abs(b.φ[μ, p]) > 1.0e-15)
                        b.φ[μ, p] = 0
                        b.∇φ[μ, p, 1] = 0
                        b.∇φ[μ, p, 2] = 0
                        b.∇φ[μ, p, 3] = 0
                    end
                end
            end
            density!(b, r.density...)
            ρ, σ = batch_rho(b, s), batch_sigma(b, s)
            out = xc_outputs(f, Val(1), ρ, σ)
            xc_evaluate!(out, f, Val(1), ρ, σ)
            for p in 1:b.npts
                skip = screen && _rho(ρ, p) < rho_min
                skip || (E += grid.weights[first(range) + p - 1] * out.e[1, p])
            end
        end
        return E
    end

    "`(E_total, E_xc)` of the oracle's functional at the density of `r`: the total energy of `r` with its E_xc replaced by the screened one."
    function emulated_total(mol, name::Symbol, r; rho_min = 1.0e-12)
        return r.energy - exc(mol, name, r; screen = false) + exc(mol, name, r; screen = true, rho_min)
    end
end

# QuantumEngine's run minus the capture (the screening defect) and the emulated total minus the
# capture, in Ha, measured at grid level 1:
#
#              QE − capture   emulated − capture
#   water pbe     −1.532e-6        +8.5e-9
#   water blyp    +8.755e-7        −7.7e-8
#   water b3lyp   +6.049e-7        −5.9e-8
#   water pbe0    −1.498e-6        −3.4e-8
#   o2 pbe        −1.467e-5        −4.9e-8
#   o2 b3lyp      −2.916e-5        −4.1e-8
#
# E_xc is evaluated on QuantumEngine's density with and without the screening, and the difference is
# added to the run's total energy, so the energy is the oracle's functional at that density. The
# oracle's own converged density differs from it by an amount that enters the energy to second order
# only. The screening removes 90% (water blyp) to 99.9% (O2 b3lyp) of each gap; what remains, 8e-8 at most,
# is not attributed: skipping the points with ρ below 1e-12 (`vxc.rs:253`, `:726`) changes it by less
# than 1e-11, and a larger threshold removes the residual of some cases and enlarges that of others
# (docs/src/parity.md). The bounds are
# the measured residuals rounded up, class (c): 1e-7 for the emulated energy, and 5e-7 for the least
# unscreened gap, which each case exceeds.
@testitem "ks: oracle screening" setup = [Fixtures, Screen, OracleHarness] begin
    for (mol, name, case) in (
            (Fixtures.water(), :pbe, "water_pbe_631g_1e12"), (Fixtures.water(), :blyp, "water_blyp_631g_1e12"),
            (Fixtures.water(), :b3lyp, "water_b3lyp_631g_1e12"), (Fixtures.water(), :pbe0, "water_pbe0_631g_1e12"),
            (Fixtures.o2_triplet(), :pbe, "o2_pbe_631g_1e10"), (Fixtures.o2_triplet(), :b3lyp, "o2_b3lyp_631g_1e10"),
        )
        r = Screen.run_ks(mol, name)
        cap = OracleHarness.reference(case, "total_energy")
        gap = r.energy - cap
        resid = Screen.emulated_total(mol, name, r) - cap
        println("ks: oracle $case: QE - capture = $gap, emulated - capture = $resid")
        @test abs(gap) >= 5.0e-7
        @test abs(resid) <= 1.0e-7
        @test_throws "known oracle defect" OracleHarness.tolerance(case, "total_energy")
    end
end
