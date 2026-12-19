# The unrestricted RI-J PBE gradient of the OH radical, x of the O atom (perpendicular to the bond);
# see gradients_uks_oh_tests.jl.
@testitem "ks gradient: fd oh transverse" setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    worst, ratio, noise, drift = KSGrad.fd_oh(((1, 1),))
    println("ks gradient fd: OH pbe rij (1, 1): max |G − g_FD| = $(worst), ratio = $(ratio), noise = $(noise)")
    @test ratio <= 1
    @test noise < 1.0e-7
    @test worst <= 1.0e-5
    @test drift <= 1.0e-10
end
