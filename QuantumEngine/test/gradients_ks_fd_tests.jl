# The Kohn-Sham gradient of water/6-31G* at grid level 3 against central differences of the SCF energy
# (the grid rebuilt at every geometry): the semilocal functional PBE and the hybrid PBE0.

# Three coordinates, one per atom on distinct axes (O x, H1 y, H2 z); 7-point stencils at u = 4e-3 bohr
# (`TwoElectron.fd_check`), the finite-difference noise the largest of the fit residual, the energy
# difference between two converged runs from different guesses (core guess against the default) and 1e-11 Ha.
# The bound of the spec is 1e-5 for PBE and PBE0.
@testitem "ks gradient: fd" setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    using QuantumEngine.SCF: CoreGuess
    water = Fixtures.water()
    for name in (:pbe, :pbe0)
        res, scf = KSGrad.ks_gradient(water, name, :packed)
        G = permutedims(res.total)
        E(a, k, s) = KSGrad.ks_energy(HFGrad.moved(water, a, k, s), name, :packed)
        E2(a, k, s) = KSGrad.ks_energy(HFGrad.moved(water, a, k, s), name, :packed; guess = CoreGuess())
        worst, ratio, noise = TwoElectron.fd_check(E, G, ((1, 1), (2, 2), (3, 3)); other = E2)
        println("ks gradient fd: water $(name) packed: max |G − g_FD| = $(worst), ratio = $(ratio), noise = $(noise)")
        @test ratio <= 1
        @test noise < 1.0e-7
        @test worst <= 1.0e-5
        @test maximum(abs, sum(res.total; dims = 2)) <= 1.0e-10
    end
end
