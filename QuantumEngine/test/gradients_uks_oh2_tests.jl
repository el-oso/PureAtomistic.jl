# The unrestricted RI-J PBE gradient of the OH radical, z of the H atom; see gradients_uks_oh_tests.jl.
@testitem "ks gradient: fd oh h" setup = [Fixtures, TwoElectron, HFGrad, KSGrad] begin
    worst, ratio, noise, drift = KSGrad.fd_oh(((2, 3),))
    println("ks gradient fd: OH pbe rij (2, 3): max |G − g_FD| = $(worst), ratio = $(ratio), noise = $(noise)")
    @test ratio <= 1
    @test noise < 1.0e-7
    @test worst <= 1.0e-5
    @test drift <= 1.0e-10
end
