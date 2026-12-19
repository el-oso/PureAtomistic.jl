# The Kohn-Sham gradient of water/6-31G* at grid level 3 against central differences of the SCF energy:
# the hybrid B3LYP and RI-J PBE (the RI-J path; the energy differentiated is the fitted Coulomb energy).

# The protocol of "ks gradient: fd"; the bound of the spec is 1e-5 for RI-J PBE, and B3LYP is held to the same bound.
@testitem "ks gradient: fd b3lyp and ri-j" setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    using QuantumEngine.SCF: CoreGuess
    water = Fixtures.water()
    for (name, path) in ((:b3lyp, :packed), (:pbe, :rij))
        res, scf = KSGrad.ks_gradient(water, name, path)
        G = permutedims(res.total)
        E(a, k, s) = KSGrad.ks_energy(HFGrad.moved(water, a, k, s), name, path)
        E2(a, k, s) = KSGrad.ks_energy(HFGrad.moved(water, a, k, s), name, path; guess = CoreGuess())
        worst, ratio, noise = TwoElectron.fd_check(E, G, ((1, 1), (2, 2), (3, 3)); other = E2)
        println("ks gradient fd: water $(name) $(path): max |G − g_FD| = $(worst), ratio = $(ratio), noise = $(noise)")
        @test ratio <= 1
        @test noise < 1.0e-7
        @test worst <= 1.0e-5
        @test maximum(abs, sum(res.total; dims = 2)) <= 1.0e-10
    end
end
