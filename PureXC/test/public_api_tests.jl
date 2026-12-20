# Cheap checks of the public constructors, traits and evaluation entry points, each against the
# published parameter or a stated property, at the smallest inputs.

@testitem "public functional constructors give their family, kind and number type" begin
    for T in (Float64, Float32)
        for (f, fam, knd) in (
                (pbe(T), :gga, :exchange_correlation),
                (tpss(T), :mgga, :exchange_correlation),
                (scan(T), :mgga, :exchange_correlation),
                (m06l(T), :mgga, :exchange_correlation),
                (m062x(T), :mgga, :exchange_correlation),
                (pbe_vdw(T), :gga, :exchange_correlation),
                (b88_vdw(T), :gga, :exchange_correlation),
                (tpss_c(T), :mgga, :correlation),
                (m06l_c(T), :mgga, :correlation),
                (m062x_c(T), :mgga, :correlation),
                (lda_c_pz(T), :lda, :correlation),
                (p86_c(T), :gga, :correlation),
                (mpw91_x(T), :gga, :exchange),
            )
            @test f isa AbstractFunctional{T}
            @test family(f) === fam
            @test kind(f) === knd
        end
    end
    # The constructors without a type argument build Float64 functionals.
    for f in (pbe(), tpss(), scan(), m06l(), m062x(), pbe_vdw(), b88_vdw(), tpss_c(), m06l_c(), m062x_c())
        @test f isa AbstractFunctional{Float64}
    end
    @test vdw_df1(Float32) isa PureXC.VdWDFCorrelation{Float32}
end

@testitem "hybrid and double-hybrid fractions of the public functionals" begin
    near(a, b) = all(i -> isapprox(a[i], b[i]; rtol = 8eps()), eachindex(a))
    # Published values: M06-2X has 54 % exact exchange, B3LYP 20 %, M06-L none; the double hybrid
    # B2PLYP has the PT2 fractions (c, c) = (0.27, 0.27).
    @test exx_fraction(m062x_x()) ≈ 0.54 rtol = 8eps()
    @test exx_fraction(m062x()) ≈ 0.54 rtol = 8eps()
    @test exx_fraction(b3lyp()) ≈ 0.2 rtol = 8eps()
    @test iszero(exx_fraction(m06l()))
    @test iszero(exx_fraction(pbe_x()))
    @test exx_fraction(pbe_x(Float32)) === 0.0f0
    @test near(pt2_fractions(b2plyp()), (0.27, 0.27))
    @test pt2_fractions(pbe_x(Float32)) === (0.0f0, 0.0f0)
    @test pt2_fractions(pbe()) === (0.0, 0.0)
    # A range-separated functional has no single fraction; its exact exchange is ω, the
    # short-range and the long-range fraction: ωB97X-D has ω = 0.2 and 1 - 0.777964 short range,
    # ωB97M-V has ω = 0.3 and 0.15 short range, both with full long-range exchange.
    @test_throws "xc: exx_fraction: the functional is range-separated; use exact_exchange" exx_fraction(wb97x_d())
    @test_throws "xc: exx_fraction: the functional is range-separated; use exact_exchange" exx_fraction(wb97m_v())
    x = exact_exchange(wb97x_d())
    @test x.omega ≈ 0.2 rtol = 8eps()
    @test x.short_range ≈ 1 - 0.777964 rtol = 1.0e-6
    @test x.long_range ≈ 1.0 rtol = 8eps()
    y = exact_exchange(wb97m_v())
    @test y.omega ≈ 0.3 rtol = 8eps()
    @test y.short_range ≈ 0.15 rtol = 8eps()
    @test y.long_range ≈ 1.0 rtol = 8eps()
    z = exact_exchange(pbe())
    @test z isa PureXC.ExactExchange{Float64} && iszero(z.omega) && iszero(z.short_range) && iszero(z.long_range)
end

@testitem "ExactExchange, Thresholds and VV10Correlation constructors" begin
    # Fields in the promoted number type.
    x = PureXC.ExactExchange(0.2, 1, 1.0f0)
    @test x isa PureXC.ExactExchange{Float64}
    @test x.omega ≈ 0.2 rtol = 8eps()
    @test x.short_range ≈ 1.0 rtol = 8eps()
    @test x.long_range ≈ 1.0 rtol = 8eps()
    @test PureXC.ExactExchange(1.0f0, 2.0f0, 3.0f0) isa PureXC.ExactExchange{Float32}
    t = PureXC.Thresholds(1.0e-15, 1.0e-20, 1.0e-10, 1.0e-40)
    @test t isa PureXC.Thresholds{Float64}
    @test t.density ≈ 1.0e-15 rtol = 8eps()
    @test t.sigma ≈ 1.0e-20 rtol = 8eps()
    @test t.zeta ≈ 1.0e-10 rtol = 8eps()
    @test t.sigma_floor ≈ 1.0e-40 rtol = 8eps()
    @test_throws "xc: the spin-polarization threshold zeta" PureXC.Thresholds(1.0e-15, 1.0e-20, 0.0, 1.0e-40)
    # β = (1/32)(3/b²)^(3/4) and the stored parameters.
    v = PureXC.VV10Correlation(5.9, 0.0093, 1.0e-15)
    @test v isa PureXC.VV10Correlation{Float64}
    @test v.b ≈ 5.9 rtol = 8eps()
    @test v.C ≈ 0.0093 rtol = 8eps()
    @test v.beta ≈ (3 / 5.9^2)^(3 / 4) / 32 rtol = 16eps()
    @test_throws "xc: VV10 needs b > 0 and finite" PureXC.VV10Correlation(-1.0, 0.0093, 1.0e-15)
end

@testitem "nonlocal terms and their parameters" begin
    near(a, b) = all(i -> isapprox(a[i], b[i]; rtol = 8eps(eltype(a))), eachindex(a))
    @test near(nlc_parameters(vv10()), (5.9, 0.0093))
    @test nlc_parameters(vv10(Float32)) === (5.9f0, 0.0093f0)
    @test near(nlc_parameters(vv10(; b = 6.0, C = 0.01)), (6.0, 0.01))
    # The semilocal functionals have none: Libxc's convention nlc_b = nlc_C = 0.
    @test nlc_parameters(pbe_x()) === (0.0, 0.0)
    @test near(nlc_parameters(wb97m_v()), (6.0, 0.01))
    @test isnothing(nonlocal_term(pbe()))
    @test nonlocal_term(pbe_vdw()) isa PureXC.VdWDFCorrelation{Float64}
    @test nonlocal_term(b88_vdw(Float32)) isa PureXC.VdWDFCorrelation{Float32}
    t = nonlocal_term(wb97m_v())
    @test t isa PureXC.VV10Correlation{Float64}
    @test t.b ≈ 6.0 rtol = 8eps()
    @test t.C ≈ 0.01 rtol = 8eps()
    @test t.density ≈ 1.0e-13 rtol = 8eps()
end

@testitem "energy_density of an XC sums the energy densities of its terms" begin
    ρ, σ = 0.3, 0.02
    @test energy_density(pbe(), ρ, σ) ≈ energy_density(pbe_x(), ρ, σ) + energy_density(pbe_c(), ρ, σ) rtol = 8eps()
    ρp, σp = (0.2, 0.1), (0.01, 0.004, 0.005)
    @test energy_density(pbe(), ρp, σp) ≈ energy_density(pbe_x(), ρp, σp) + energy_density(pbe_c(), ρp, σp) rtol = 8eps()
end

# Oracle: the central difference in the parameter of the plain functional, whose truncation error
# is of order h² = 1e-12 and rounding error eps/h = 1e-10 relative, below the 1e-6 bound.
@testitem "energy_density of a GGA and an LDA with a Taylor parameter" begin
    using PureTaylor
    f0 = b88_x()
    β = variable(Val(1), Val(1), Val(1), f0.β)
    f = PureXC.B88Exchange{typeof(β)}(β, f0.γ, f0.thresholds)
    h = 1.0e-6 * f0.β
    plain(b) = PureXC.B88Exchange{Float64}(b, f0.γ, f0.thresholds)
    for (ρ, σ) in ((0.3, 0.02), ((0.2, 0.1), (0.01, 0.004, 0.005)))
        e = energy_density(f, ρ, σ)
        @test e isa Taylor
        d = derivatives(e, (1.0,))
        @test d[1] ≈ energy_density(f0, ρ, σ) rtol = 8eps()
        @test d[2] ≈ (energy_density(plain(f0.β + h), ρ, σ) - energy_density(plain(f0.β - h), ρ, σ)) / 2h rtol = 1.0e-6
    end
    # An LDA whose thresholds are series: the energy density is the plain value, since
    # the functional has no parameter.
    S = typeof(β)
    series(x) = S((x, zero(x)))
    t = lda_x().thresholds
    g = PureXC.LDAExchange{S}(PureXC.Thresholds{S}(map(series, (t.density, t.sigma, t.zeta, t.sigma_floor))...))
    e = energy_density(g, 0.3)
    @test e ≈ energy_density(lda_x(), 0.3) rtol = 8eps()
end

@testitem "xc_outputs and xc_evaluate! agree with xc_derivatives at each point" begin
    f = lda_x()
    ρ = [0.1, 0.3, 1.2]
    out = xc_outputs(f, Val(1), ρ)
    @test out === xc_evaluate!(out, f, Val(1), ρ)
    for i in eachindex(ρ)
        r = xc_derivatives(f, Val(1), ρ[i])
        @test out.e[i] ≈ r.e rtol = 8eps()
        @test out.vrho[i] ≈ r.vrho rtol = 8eps()
    end
    @test_throws DimensionMismatch xc_evaluate!(out, pbe_x(), Val(1), ρ, [0.01, 0.02])
end
