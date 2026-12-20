# The radial quadrature of `DFT`: the Bragg–Slater radii, the Mura–Knowles nodes and weights, and the
# grid levels.

@testitem "bragg-slater: table" begin
    using QuantumEngine.DFT: BRAGG_SLATER
    using QuantumEngine: Units
    @test length(BRAGG_SLATER) == 36
    # Z = 1–18: the values of the reference program.
    @test BRAGG_SLATER[1] == 0.661
    @test BRAGG_SLATER[8] == 1.228
    @test BRAGG_SLATER[11] == 3.402
    @test BRAGG_SLATER[18] == 1.795
    # Z = 19–35: Slater (1964) in bohr; Z = 36: no Slater radius, the reference program's 2.079.
    bad_radius = [z for z in 19:35 if BRAGG_SLATER[z] != Units.element(z).bragg_slater_radius * Units.ANGSTROM_TO_BOHR]
    @test isempty(bad_radius)
    @test BRAGG_SLATER[36] == 2.079
    @test all(>(0), BRAGG_SLATER)
end

@testitem "mura-knowles: gaussian" begin
    using QuantumEngine.DFT: BRAGG_SLATER, mura_knowles_radial
    r, w = mura_knowles_radial(75, 5 * BRAGG_SLATER[8])
    exact = sqrt(pi) / 4
    # Measured at Z = 8, n = 75: the Float64 sum equals √π/4 (error 0.0 eps); the bound of 2 eps allows for
    # the rounding of the 75 summands.
    @test abs(sum(w .* exp.(-r .^ 2)) - exact) <= 2 * eps() * exact
    @test issorted(r)
    @test all(>(0), w)
end

@testitem "mura-knowles: matches the oracle nodes" begin
    using QuantumEngine.DFT: BRAGG_SLATER, mura_knowles_radial
    # The reference program's formula in BigFloat: x = (2i - 1)/2n, r = -r_mk ln(1 - x³),
    # w = r² · 3 r_mk x²/(1 - x³) / n.
    function oracle(n, rmk::BigFloat)
        x = [BigFloat(2i - 1) / (2n) for i in 1:n]
        r = [-rmk * log(1 - xi^3) for xi in x]
        w = [ri^2 * (3 * rmk * xi^2 / (1 - xi^3)) / n for (ri, xi) in zip(r, x)]
        r, w
    end
    for z in (1, 8), T in (Float64, Float32)
        r, w = mura_knowles_radial(75, T(5 * BRAGG_SLATER[z]))
        rb, wb = oracle(75, BigFloat(T(5 * BRAGG_SLATER[z])))
        # Measured worst relative errors over Z = 1, 8 and both types (eps of the type): r 1.06, w 3.36
        # (Float64 Z = 8 w); each is below the bound of 4 eps.
        @test maximum(abs.(r .- rb) ./ rb) <= 4 * eps(T)
        @test maximum(abs.(w .- wb) ./ wb) <= 4 * eps(T)
    end
end

@testitem "grid levels" begin
    using QuantumEngine.DFT: AtomicGridSpec, grid_level_spec
    @test grid_level_spec(0) == AtomicGridSpec(50, 110)
    @test grid_level_spec(1) == AtomicGridSpec(75, 302)
    @test grid_level_spec(2) == AtomicGridSpec(99, 302)
    @test grid_level_spec(3) == AtomicGridSpec(150, 302)
    @test grid_level_spec(4) == AtomicGridSpec(250, 302)
    @test_throws "dft: grid level 5 is not defined" grid_level_spec(5)
    @test_throws ArgumentError grid_level_spec(-1)
end

@testitem "mura-knowles: generic indexing" begin
    using QuantumEngine.DFT: mura_knowles_radial!, mura_knowles_radial
    using OffsetArrays: OffsetVector
    r0, w0 = mura_knowles_radial(40, 2.5)
    rb, wb = zeros(60), zeros(60)
    mura_knowles_radial!(view(rb, 11:50), view(wb, 11:50), 40, 2.5)
    @test rb[11:50] == r0 && wb[11:50] == w0
    ro, wo = OffsetVector(zeros(40), -5:34), OffsetVector(zeros(40), -5:34)
    mura_knowles_radial!(ro, wo, 40, 2.5)
    @test collect(ro) == r0 && collect(wo) == w0
    @test axes(ro) == (-5:34,)
    @test_throws DimensionMismatch mura_knowles_radial!(zeros(40), zeros(41), 40, 2.5)
    @test_throws "dft: the radial grid has 40 nodes" mura_knowles_radial!(zeros(41), zeros(41), 40, 2.5)
end

@testitem "mura-knowles: allocation-free" tags = [:checks] begin
    using QuantumEngine.DFT: mura_knowles_radial!
    using StrictModeTest
    for T in (Float64, Float32)
        r, w = zeros(T, 75), zeros(T, 75)
        @test (@test_noalloc mura_knowles_radial!(r, w, 75, T(1))) == (r, w)
    end
end
