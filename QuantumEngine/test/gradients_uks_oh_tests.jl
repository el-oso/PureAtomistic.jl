# The unrestricted RI-J PBE gradient of the OH radical against central differences of the SCF energy (the
# unrestricted RI-J path), one coordinate per file so that each file stays within its time budget:
# this file displaces z of the O atom (the bond axis), gradients_uks_oh2_tests.jl z of the H atom and
# gradients_uks_oh3_tests.jl x of the O atom. Setup and noise protocol: `KSGrad.fd_oh`; the bound of the spec is 1e-5.
@testitem "ks gradient: fd oh" setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    worst, ratio, noise, drift = KSGrad.fd_oh(((1, 3),))
    println("ks gradient fd: OH pbe rij (1, 3): max |G − g_FD| = $(worst), ratio = $(ratio), noise = $(noise)")
    @test ratio <= 1
    @test noise < 1.0e-7
    @test worst <= 1.0e-5
    @test drift <= 1.0e-10
end
