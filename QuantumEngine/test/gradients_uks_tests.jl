# The unrestricted Kohn-Sham gradient of the O2 triplet (PBE and B3LYP) against central differences of
# the SCF energy, the grid rebuilt at every geometry. The OH radical is in gradients_uks_oh_tests.jl.

# O2 triplet in 6-31G at grid level 1 (the energy differentiated is that of the level-1 grid): the bond axis is
# x and the coordinates are x of both atoms and y of atom 1. The runs use `energy_tol = 1.2e-12`: the resolvable
# floor of Float64 at |E| = 142.6 is 1.013e-12. The noise is the largest of the fit residual, the energy
# difference to a run from the superposition of atomic densities, and 1e-11 Ha; the bound of the spec is 1e-5.
@testitem "ks gradient: fd open shell" setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    using QuantumEngine.SCF: SADGuess
    o2 = Fixtures.o2_triplet()
    grid = KSGrad.grid_level_spec(1)
    for name in (:pbe, :b3lyp)
        res, scf = KSGrad.ks_gradient(o2, name, :packed; basis = "6-31g", grid, energy_tol = 1.2e-12)
        G = permutedims(res.total)
        E(a, k, s) = KSGrad.ks_energy(HFGrad.moved(o2, a, k, s), name, :packed; basis = "6-31g", grid, energy_tol = 1.2e-12)
        E2(a, k, s) = KSGrad.ks_energy(HFGrad.moved(o2, a, k, s), name, :packed; basis = "6-31g", grid, energy_tol = 1.2e-12, guess = SADGuess())
        worst, ratio, noise = TwoElectron.fd_check(E, G, ((1, 1), (2, 1), (1, 2)); other = E2)
        println("ks gradient fd: O2 $(name): max |G − g_FD| = $(worst), ratio = $(ratio), noise = $(noise)")
        @test ratio <= 1
        @test noise < 1.0e-7
        @test worst <= 1.0e-5
        @test maximum(abs, sum(res.total; dims = 2)) <= 1.0e-10
    end
end
