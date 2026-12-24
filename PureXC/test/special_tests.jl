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
    fs = test_signatures(Any[(f, (V(K),)) for f in (P._math_expint_e4x, P._math_expint_e72x, P._math_expint_regular, P._math_expint_entire, P._math_expint_tail, P._math_besselk_tail, P._math_erfcx, P._math_lambertw1p, P._math_besseli0) for K in 0:2]; guarantees = (:typestable, :noboxing))
    @test length(fs) == 54 && iszero(StrictModeTest.StrictMode.nfailures(fs))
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
