# exp(x)·E₁(x) and exp(x)·E₂(x) without a loop (`_math_expint_e1x`, `_math_expint_e2x`) against 256 bits over the whole
# range of the argument, with the series of orders 1 to 4.

@testitem "scaled exponential integral without a loop against 256 bits" tags = [:generated] begin
    using PureTaylor: variable
    P = PureXC
    # m·2^e from the smallest to the largest numbers, steps of 1/64 through the three ranges, and their ends.
    xs = vcat(
        [m * 2.0^e for e in -1020:7:1015 for m in (1.0, 1.3, 1.7)], collect((1 / 64):(1 / 64):12),
        [nextfloat(0.0), prevfloat(1.0), prevfloat(6.0), floatmax()],
    )
    # G_n by the continued fraction DLMF 8.19.17 from 2 on, and below by the upward recurrence, which 256 bits hold there.
    function exact(n, x)
        x < 2 && return foldl((g, m) -> (1 - x * g) / m, 1:(n - 1); init = P.PureTaylor.expint_e1x(x))
        return inv(foldl((f, k) -> x + (n + k - 1) / (1 + k / f), 400:-1:1; init = x))
    end
    references = setprecision(() -> [ntuple(n -> exact(n, big(x)), 6) for x in xs], BigFloat, 256)
    # Every G_n that an order forms, relative to its exact value.
    for K in 0:5
        errors = [maximum(abs((P._math_e1x_all(x, Val(K))[i] - g[i]) / g[i]) for i in 1:(K + 1)) for (x, g) in zip(xs, references)]
        @test maximum(errors) <= 6 * eps()
    end
    @test maximum(abs((P._math_e1x_all(x, Val(1))[1] - g[1]) / g[1]) for (x, g) in zip(xs, references)) <= 2.5 * eps()
    @test P._math_e1x_all(0.0, Val(1))[1] == Inf && iszero(P._math_e1x_all(Inf, Val(1))[1]) && isnan(P._math_e1x_all(-1.0, Val(1))[1])
    @test P._math_expint_e1x(big(0.3)) == P.PureTaylor.expint_e1x(big(0.3))
    for x in (0.01, 0.9, 1.0, 3.7, 6.0, 40.0, 1.0e6), f in (P._math_expint_e1x, P._math_expint_e2x)
        a = f(variable(Val(1), Val(4), Val(1), x)).c
        b = setprecision(() -> f(variable(Val(1), Val(4), Val(1), big(x))).c, BigFloat, 256)
        # A power of 1/x multiplies each coefficient, and below 6 those of the second are differences of two of the first.
        @test all(k -> abs(a[k] - b[k]) <= 40 * eps() * abs(b[k]), 1:5)
    end
end

@testitem "scaled exponential integral without a loop is type stable and unboxed" tags = [:generated] begin
    using StrictModeTest
    using PureTaylor: variable
    P = PureXC
    sigs = Any[]
    for K in 0:4
        V = typeof(variable(Val(1), Val(K), Val(1), 1.0))
        push!(sigs, (P._math_e1x_all, (Float64, Val{K + 1})), (P._math_expint_e1x, (V,)), (P._math_expint_e2x, (V,)))
        push!(sigs, (P._e1x_differences, (Float64, NTuple{K + 2, Float64})))
    end
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test length(fs) == 2 * length(sigs) && iszero(StrictModeTest.StrictMode.nfailures(fs))
end

@testitem "sine without a branch" tags = [:generated] begin
    using StrictModeTest
    using PureTaylor: variable
    P = PureXC
    # Up to 2^50, with the multiples of π/2 and their neighbors.
    xs = vcat(collect(-20:(1 / 16):20), [m * 2.0^e for e in 5:49 for m in (1.0, 1.3, 1.7)], [n * π / 2 for n in 1:40], [0.0, 1.0e-300])
    @test maximum(abs(big(P._math_sincos(x)[1]) - sin(big(x))) for x in xs) <= 2 * eps()
    @test maximum(abs(big(P._math_sincos(x)[2]) - cos(big(x))) for x in xs) <= 2 * eps()
    @test P._math_sin(big(0.3)) == sin(big(0.3)) && isnan(P._math_sincos(NaN)[1])
    V = typeof(variable(Val(1), Val(4), Val(1), 1.0))
    for x in (-7.0, 0.4, 1.0, 2.5, 100.0)
        a, b = P._math_sin(variable(Val(1), Val(4), Val(1), x)).c, sin(variable(Val(1), Val(4), Val(1), big(x))).c
        @test all(k -> abs(a[k] - b[k]) <= 2 * eps(), 1:5)
    end
    fs = test_signatures(Any[(P._math_sincos, (Float64,)), (P._math_sin, (V,))]; guarantees = (:typestable, :noboxing))
    @test length(fs) == 4 && iszero(StrictModeTest.StrictMode.nfailures(fs))
end

@testitem "exponential integrals of order 4 and 7/2, their entire part, erfcx, Lambert W and I₀ without a loop" tags = [:generated] begin
    using StrictModeTest
    using PureTaylor: variable
    P = PureXC
    ones_up = vcat(collect(1:(1 / 32):12), [m * 2.0^e for e in 4:3:60 for m in (1.0, 1.3, 1.7)])
    below = vcat([m * 2.0^e for e in -300:9:-6 for m in (1.0, 1.37)], collect((1 / 32):(1 / 32):1))
    for (f, xs, bound) in (
            (P._math_expint_e4x, ones_up, 8), (P._math_expint_e72x, ones_up, 8), (P._math_expint_regular, below, 8), (P._math_expint_entire, below, 8), (P._math_expint_tail, vcat(1:0.25:8, 20.0, 1.0e3), 8),
            (P._math_besselk_tail, vcat(2:0.25:8, 20.0, 700.0), 8),
            (P._math_erfcx, vcat(0.0, below, ones_up), 8),
            (P._math_lambertw1p, vcat(exp10.(-10:0.5:-0.5), 1:0.125:8, 20.0, exp10.([3, 10, 100, 300])), 8),
            (P._math_asinh_product, vcat(below, ones_up), 8),
            (P._math_besseli0, vcat(0.0, exp10.(-5:0), 0.25:0.25:12, 20.0, 100.0, 700.0), 8),
        )
        at(x, K) = f(variable(Val(1), K, Val(1), x)).c
        exact = setprecision(() -> [at(big(x), Val(0))[1] for x in xs], BigFloat, 512)
        # The entire part has a zero in between: its error is absolute.
        scale(y) = f === P._math_expint_regular ? max(abs(y), 0.5) : abs(y)
        # The two tails tend to a constant, and their derivatives fall off faster than value/x^k. An energy adds them to the derivatives
        # of log x and x, which are of that size, so that an error below eps·value/x^k is lost there; the item below checks the
        # derivatives of the energies themselves.
        floor_of(x, y, k) = f in (P._math_expint_tail, P._math_besselk_tail) ? abs(y) / x^(k - 1) : zero(y)
        worst = maximum(abs(at(x, Val(0))[1] - y) / scale(y) for (x, y) in zip(xs, exact))
        println("    ", f, ": ", Float64(worst) / eps(), " eps")
        @test worst <= bound * eps()
        # The derivatives of a Chebyshev series lose digits with the order.
        for x in (f in (P._math_expint_regular, P._math_expint_entire) ? (0.01, 0.4, 1.0) : f === P._math_besselk_tail ? (2.0, 2.7, 40.0, 700.0) : f === P._math_lambertw1p ? (1.0e-6, 0.3, 1.0, 1.9, 2.1, 1.0e6) : (1.0, 2.7, 40.0, 700.0))
            a, b = at(x, Val(4)), setprecision(() -> at(big(x), Val(4)), BigFloat, 512)
            @test all(k -> abs(a[k] - b[k]) <= (100, 1.0e3, 1.0e5, 1.0e6, 1.0e8)[k] * eps() * max(scale(b[k]), floor_of(x, b[1], k)), 1:5)
        end
    end
    V(K) = typeof(variable(Val(1), Val(K), Val(1), 1.0))
    fs = test_signatures(Any[(f, (V(K),)) for f in (P._math_expint_e4x, P._math_expint_e72x, P._math_expint_regular, P._math_expint_entire, P._math_expint_tail, P._math_besselk_tail, P._math_erfcx, P._math_lambertw1p, P._math_asinh_product, P._math_besseli0) for K in 0:2]; guarantees = (:typestable, :noboxing))
    @test length(fs) == 60 && iszero(StrictModeTest.StrictMode.nfailures(fs))
    # The proof of :noboxing (AllocCheck) rejects every BigFloat operation, so the scan judges it.
    table = (P._chebyshev_table, (Type{Float64}, typeof(P._math_expint_entire), Val{16}))
    fs = [test_signatures(Any[table]; guarantees = (:typestable,)); StrictModeTest.StrictMode.findings(table...; guarantees = (:noboxing,))]
    @test length(fs) == 2 && all(f -> f.status === :pass, fs)
end

# F(u) = ∫ (u − v)·g(v) dv from 0 to u has F″ = g and F′ = ∫ g, so that the derivatives of both energies are known without the
# series that evaluate them: soft_1d_x is −F/(πb)² with g = K₀, exponential_1d_x is −F/(2(πb)²) with g(v) = exp(v²)·E₁(v²).
@testitem "1D exchange energies: orders 1 and 2 against exact derivatives" tags = [:generated] begin
    using PureTaylor: besselk0, expint_e1x
    P = PureXC
    for (name, g, w) in ((:soft_1d_x, besselk0, 1), (:exponential_1d_x, v -> expint_e1x(v^2), 2))
        f = P.math_functional(Val(name))
        worst, at = [0.0, 0.0], [0.0, 0.0]
        # From deep in the series below the switch (u = 1 or 2) over the switch to the elementary part alone. K₀ underflows above.
        for u in vcat(exp10.(-6:0.5:-1), 0.2:0.2:4.0, exp10.(0.75:0.25:2.75), name === :exponential_1d_x ? [1000π, 1.0e6] : Float64[])
            n = u / π
            d = P.xc_derivatives(f, Val(2), n)
            exact = setprecision(BigFloat, 128) do
                x = big(π) * big(n)
                (-P._math_integral(g, zero(x), x) / (w * big(π)), -g(x) / w)
            end
            for (k, a) in enumerate((d.vrho, d.v2rho2))
                r = Float64(abs(only(a) - exact[k]) / abs(exact[k])) / eps()
                r > worst[k] && ((worst[k], at[k]) = (r, u))
            end
        end
        # Measured (Apple M-series): soft_1d_x 1.4 eps at u = 5.6 and 272 eps at u = 562, exponential_1d_x 51 and 999 eps, both at u = 1.
        # Order 2 loses more digits: the second derivative amplifies the rounding of the series, most at the switch u = 1, and for
        # large u that of soft_1d_x is exp(−u) times a series, where the rounding of u alone is u·eps/2.
        println("    ", name, ": order 1 ", worst[1], " eps at u = ", at[1], ", order 2 ", worst[2], " eps at u = ", at[2])
        @test worst[1] <= 128 && worst[2] <= 2048
    end
end

# The functions that stand for a loop, on both sides of each of their switches: the Taylor coefficients of orders 0 to 2 against those
# at 512 bits, and the method for other number types against the first of them. The items above check whole ranges at night.
@testitem "series functions: stored values on both sides of each switch" begin
    using PureTaylor: PureTaylor, variable
    P = PureXC
    for (f, x, want) in (
            (PureXC._math_expint_e1x, 0.4, (1.0478280084560063, -1.4521719915439935, 2.398914004228003)),
            (PureXC._math_expint_e1x, 2.7, (0.2854211067605018, -0.08494926360986856, 0.026112473819208372)),
            (PureXC._math_expint_e1x, 9.0, (0.10086195558064093, -0.010249155530470183, 0.0010482617409377484)),
            (PureXC._math_expint_e2x, 0.4, (0.5808687966175974, -0.466959211838409, 0.49260638985279226)),
            (PureXC._math_expint_e2x, 2.7, (0.2293630117466451, -0.05605809501385666, 0.014445584298005949)),
            (PureXC._math_expint_e2x, 9.0, (0.09224239977423164, -0.008619555806409291, 0.0008147998620304457)),
            (PureXC._math_expint_e4x, 1.5, (0.20618895685681793, -0.0480997960962129, 0.012613223506690922)),
            (PureXC._math_expint_e4x, 40.0, (0.022772483961853118, -0.0005195797410078983, 1.1876685494017369e-5)),
            (PureXC._math_expint_e72x, 1.5, (0.22791665976364597, -0.05888890729694404, 0.017083312624271284)),
            (PureXC._math_expint_e72x, 40.0, (0.02302940122586147, -0.0005312611975221886, 1.2275769108633042e-5)),
            (PureXC._math_expint_regular, 0.4, (-0.31911713557365323, 0.9104446085295226, 0.7830509961873795)),
            (PureXC._math_expint_entire, 0.4, (2.629353068438805, 1.8426617328902988, 0.7530314528243449)),
            (PureXC._math_expint_tail, 1.5, (0.5502247804789738, 0.3574291472028197, -0.18730668344073495)),
            (PureXC._math_besselk_tail, 2.7, (1.1145474107028208, 0.025384082935908162, -0.0047162979902197555)),
            (PureXC._math_besselk_tail, 40.0, (1.23516730279395, 0.0004208321965163719, -9.768821638152403e-6)),
            (PureXC._math_erfcx, 0.7, (0.525930337349441, -0.39207669480629526, 0.2514766509850343)),
            (PureXC._math_erfcx, 8.0, (0.06998516620088092, -0.008616507881417731, 0.001053103149539085)),
            (PureXC._math_lambertw1p, 0.3, (0.6255068659805018, 0.8552906779333462, -0.9505045683504988)),
            (PureXC._math_lambertw1p, 3.0, (1.463055513365549, 0.1582494680261162, -0.02107986945655508)),
            (PureXC._math_besseli0, 1.5, (1.646723189772891, 0.9816664285779075, 0.4961394520271429)),
            (PureXC._math_besseli0, 6.0, (67.23440697647797, 61.341936777640235, 28.505375423435634)),
            (PureXC._math_erf, 0.4, (0.42839235504666845, 0.9615412988393077, -0.3846165195357231)),
            (PureXC._math_erf, -2.0, (-0.9953222650189527, 0.020666985354092053, 0.041333970708184106)),
            (PureXC._math_erfc, 1.3, (0.06599205505934755, -0.20820798679606967, 0.27067038283489053)),
            (PureXC._math_erfc, -0.4, (1.4283923550466684, -0.9615412988393077, -0.3846165195357231)),
            (PureXC._math_sin, 0.7, (0.644217687237691, 0.7648421872844885, -0.3221088436188455)),
            (PureXC._math_sin, 100.0, (-0.5063656411097588, 0.8623188722876839, 0.2531828205548794)),
            (PureXC._math_tanh, -0.7, (-0.6043677771171635, 0.6347395899824586, 0.38361615504595825)),
            (PureXC._math_tanh, 2.0, (0.9640275800758169, 0.07065082485316447, -0.06810934371355652)),
            (PureXC._math_log1p, 0.4, (0.33647223662121295, 0.7142857142857143, -0.25510204081632654)),
            (y -> PureXC._math_lb94_integral(y, 0.25, 1.6259475848286287), 1.0, (0.975554671584964, -0.021740254294740205, 0.0022261054341923153)),
            (y -> PureXC._math_lb94_integral(y, 0.25, 1.6259475848286287), 100.0, (0.6086272706142227, -0.001224290338494314, 6.106419759611164e-6)),
        )
        got = f(variable(Val(1), Val(2), Val(1), x)).c
        @test all(k -> abs(got[k] - want[k]) <= (100, 1.0e3, 1.0e5)[k] * eps() * abs(want[k]), 1:3)
        @test Float64(f(big(x))) ≈ want[1] rtol = 4 * eps()
    end
    @test P._math_erf(0.4f0) ≈ PureTaylor.erf(0.4f0) && P._math_erfc(1.3f0) ≈ PureTaylor.erfc(1.3f0)
    @test P._math_lb94_start(0.25) ≈ 1.6259475848286287 rtol = 4 * eps()
    # The tables are the fits that the comments of the source name.
    @test P._E4X === setprecision(() -> P._chebyshev_table(Float64, τ -> P._x_scaled_expint(4, P._e4x_argument(τ)), Val(32)), BigFloat, 256)
    @test P._LAMBERTW1P === setprecision(() -> P._chebyshev_table(Float64, τ -> P._lambertw1p_scaled((τ + 1) / 2 * (2 - sqrt(big(2)))), Val(22)), BigFloat, 256)

    # Powers and roots of x = 0.4, with the first derivative.
    x = variable(Val(1), Val(1), Val(1), 0.4)
    for (y, p) in (
            (P._math_cbrt(x), 1 / 3), (P._math_rpow(x, Val(5), Val(12)), 5 / 12), (P._math_rpow(x, Val(-3), Val(7)), -3 / 7),
            (P._math_rpow0(x, Val(2), Val(3)), 2 / 3), (P._math_pow0(x, 1.75), 1.75), (P._math_ipow(x, 3), 3), (P._math_ipow(x, Val(1)), 1),
        )
        @test all(isapprox.(y.c, (0.4^p, p * 0.4^(p - 1)); rtol = 1.0e-14))
    end
    @test all(P._math_log(x).c .≈ (log(0.4), 2.5))

    # v·exp(v) = 0.4, with bounds or with one or none of them, and by Newton steps in three number types.
    w, h = PureTaylor.lambertw(0.4), (v, a) -> v * exp(v) - a
    @test all(P._math_root(h, 0.0, 1.0, x).c .≈ (w, w / (0.4 * (1 + w))))
    @test all(b -> P._math_root(h, b..., 0.4) ≈ w, ((0.0, 1.0), (0.0, Inf), (-0.5, Inf), (-Inf, 3.0)))
    @test isnan(P._math_root(h, 1.0, 2.0, 0.4))
    @test all(a -> P._math_newton(h, oftype(a, 0.3), Val(5), Val(4), a) ≈ PureTaylor.lambertw(a), (0.4, 0.4f0, big(0.4)))

    # Integrals between finite and infinite bounds.
    @test P._math_integral(v -> v^2, 0.0, 3.0) ≈ 9
    @test P._math_integral(v -> exp(-v), 0.0, Inf) ≈ 1
    @test P._math_integral(exp, -Inf, 0.0) ≈ 1
    @test P._math_integral(v -> exp(-v^2), -Inf, Inf) ≈ sqrt(π)
end

# `_math_lb94_integral` against the general rule in 512 bits, on both sides of its switch at y = 4, at the smallest and largest y, and at the
# values of 3β for β from 0.004 to 5. The largest errors are those of the 28 nodes at y = 1e20 for the smallest β.
@testitem "the integral of LB94 on both sides of its switch" tags = [:generated] begin
    using PureTaylor: variable
    using StrictModeTest: StrictModeTest, test_signatures
    P = PureXC
    at(y, a) = P._math_lb94_integral(variable(Val(1), Val(2), Val(1), y), a, P._math_lb94_start(a)).c
    for (a, bound) in ((0.012, 1.0e-8), (0.15, 1.0e-10), (15.0, 1.0e-9)), y in (0.0, 1.0e-8, 0.3, prevfloat(4.0), 4.0, nextfloat(4.0), 1.0e4, 1.0e10, 1.0e20)
        exact = setprecision(() -> at(big(y), big(a)), BigFloat, 512)
        @test all(k -> abs(at(y, a)[k] - exact[k]) <= bound * abs(exact[k]), 1:3)
        @test P._math_lb94_integral(y, a, P._math_lb94_start(a)) == at(y, a)[1]
    end
    # The nodes and weights are exact for polynomials up to degree 55.
    for k in 0:55
        @test sum(P._LB94_LOG_WEIGHTS .* P._LB94_LOG_NODES .^ k) ≈ 1 / (k + 1)^2 rtol = 1.0e-13
        @test sum(P._LB94_WEIGHTS .* P._LB94_NODES .^ k) ≈ 1 / (k + 1) rtol = 1.0e-13
    end
    V(K) = typeof(variable(Val(1), Val(K), Val(1), 1.0))
    sigs = Any[(P._math_lb94_integral, (T, Float64, Float64)) for T in (Float64, V(0), V(1), V(2))]
    fs = test_signatures(push!(sigs, (P._math_lb94_start, (Float64,))); guarantees = (:typestable, :noboxing))
    @test length(fs) == 10 && iszero(StrictModeTest.StrictMode.nfailures(fs))
end
