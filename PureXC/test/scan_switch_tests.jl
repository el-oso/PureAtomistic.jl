# The SCAN switching function `_scan_switch` (`mgga/mgga_x_scan.md` (E5) and rule 6,
# `mgga/mgga_c_scan.md` (E2) and rule 9) as a series in α at orders 0 to 4, in Float64 and Float32.
# Zeros inside the band are exact by construction (`==`).
@testmodule SCANSwitch begin
    using PureXC
    using PureXC.PureTaylor: variable, value
    # (c₁, c₂, d) of exchange and of correlation, and the band ends X/(X + c₁) and 1 + c₂/X printed
    # by the specs for X = 200 (Float64) and X = 85 (Float32).
    const SETS = (
        (c = (0.667, 0.8, 1.24), band64 = (0.99667608525567, 1.004), band32 = (0.992214, 1.0094118)),
        (c = (0.64, 1.5, 0.7), band64 = (0.9968102073365231, 1.0075), band32 = (0.9925269, 1.0176471)),
    )
    # f as a series in α to order K at α₀ (unit seed) in the type T.
    switch(::Type{T}, K, α0, c) where {T} =
        PureXC._scan_switch(variable(Val(1), Val(K), Val(1), T(α0), one(T)), map(T, c)..., PureXC._scan_cutoff(T))
    coefficients(s) = s.c
end

@testitem "SCAN switch band ends" setup = [SCANSwitch] begin
    using .SCANSwitch: SETS, switch, coefficients
    for set in SETS, T in (Float64, Float32), K in 0:4
        X = PureXC._scan_cutoff(T)
        @test X === (T === Float32 ? 85.0f0 : 200.0)
        c1, c2, _ = map(big, set.c)
        lo, hi = big(X) / (big(X) + c1), 1 + c2 / big(X)
        # The printed band ends, to their digits.
        band = T === Float32 ? set.band32 : set.band64
        @test abs(lo - band[1]) <= (T === Float32 ? 1.0e-7 : 1.0e-14) && abs(hi - band[2]) <= (T === Float32 ? 1.0e-7 : 1.0e-14)
        # Just inside each end and at α = 1: f and every coefficient `== 0`; just outside: f ≠ 0.
        for α in (nextfloat(T(lo)), prevfloat(T(hi)), one(T), T(1 + 1.0e-12), T(1 - 1.0e-12))
            # α inside the band by its value in T.
            (lo < big(α) < hi || α == 1) || continue
            @test all(iszero, coefficients(switch(T, K, α, set.c)))
        end
        for α in (prevfloat(T(lo), 2), nextfloat(T(hi), 2))
            s = coefficients(switch(T, K, α, set.c))
            @test !iszero(s[1]) && all(isfinite, s)
        end
    end
end

# Away from the band, f and its α-derivatives against the formula of (E5) in 256-bit BigFloat (the
# same series in BigFloat), (b): 64 eps relative per coefficient, rounding of one division and one
# exponential through the series times its condition (measured at most 19 eps in Float64 and 4 eps
# in Float32 by `test/scans/scan_switch.jl`, step 2). The values at α = 0.5 and 3 also against the
# closed forms exp(−c₁) and −d·exp(−c₂/2), (b) 4 eps.
@testitem "SCAN switch against BigFloat" setup = [SCANSwitch] begin
    using .SCANSwitch: SETS, switch, coefficients
    for set in SETS, T in (Float64, Float32), K in 0:4, α in (0.0, 0.3, 0.5, 0.9, 0.98, 1.02, 1.1, 3.0, 50.0)
        got = coefficients(switch(T, K, α, set.c))
        want = setprecision(BigFloat, 256) do
            coefficients(switch(BigFloat, K, T(α), set.c))
        end
        @test all(abs(big(g) - w) <= 64 * eps(T) * abs(w) for (g, w) in zip(got, want))
    end
    for set in SETS
        c1, c2, d = map(big, set.c)
        @test abs(big(PureXC._scan_switch(0.5, set.c..., 200.0)) - exp(-c1)) <= 4 * eps() * exp(-c1)
        @test abs(big(PureXC._scan_switch(3.0, set.c..., 200.0)) + d * exp(-c2 / 2)) <= 4 * eps() * d * exp(-c2 / 2)
        @test PureXC._scan_switch(0.0, set.c..., 200.0) == 1
    end
end

@testitem "SCAN switch and series helpers are type stable, unboxed and allocation-free" tags = [:checks] begin
    using StrictModeTest
    using PureXC.PureTaylor: variable, fast_exp
    sigs = Any[]
    for T in (Float64, Float32)
        push!(sigs, (PureXC._scan_switch, (T, T, T, T, T)))
        push!(sigs, (PureXC._scan_value_as, (T, T)))
        push!(sigs, (PureXC._scan_power, (T, T, T, T)))
        push!(sigs, (PureXC._scan_through, (typeof(fast_exp), T)))
        for K in 0:2
            push!(sigs, (PureXC._scan_cbrt, (T, Val{K})))
        end
        for K in 1:2, N in (1, 3)
            S = typeof(variable(Val(N), Val(K), Val(1), one(T)))
            push!(sigs, (PureXC._scan_switch, (S, T, T, T, T)))
            push!(sigs, (PureXC._scan_value_as, (S, T)))
            push!(sigs, (PureXC._scan_order, (S,)))
            push!(sigs, (PureXC._scan_power, (S, T, T, T)))
            push!(sigs, (PureXC._scan_through, (typeof(fast_exp), S)))
        end
    end
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc))
    @test length(fs) == 3 * length(sigs) && StrictModeTest.StrictMode.nfailures(fs) == 0
end

# The series helpers on a series in three variables at orders 0 to 4, against the same operations
# in 256-bit BigFloat, (b): 64 eps relative to the largest coefficient of the result per coefficient
# (a composition rounds once per Horner step, at most K + 1 roundings of terms each below the largest
# coefficient). `_scan_power(x, p, x₀^p, 1/x₀)` is x^p, `_scan_through(g, x)` is g(x), `_scan_cbrt`
# is the cube root and its inverse, `_scan_value_as` replaces the value only, `_scan_order` is K.
@testitem "SCAN series helpers" begin
    using PureXC.PureTaylor: variable, value, fast_exp
    close(a, b, T) = (m = maximum(abs, b.c); all(abs(big(x) - y) <= 64 * eps(T) * m for (x, y) in zip(a.c, b.c)))
    series(T, K, x0) = variable(Val(3), Val(K), Val(1), T(x0), T(x0) / 8) + variable(Val(3), Val(K), Val(2), zero(T), T(x0) / 16)
    for T in (Float64, Float32), K in 0:4, x0 in (1.0e-12, 0.3, 7.0, 1.0e9)
        x = series(T, K, x0)
        xb = setprecision(() -> series(BigFloat, K, T(x0)), BigFloat, 256)
        @test PureXC._scan_order(x) == K && PureXC._scan_order(T(x0)) == 0
        c, y = PureXC._scan_cbrt(T(x0), Val(K))
        @test abs(big(c) - cbrt(big(T(x0)))) <= 2 * eps(T) * cbrt(big(T(x0))) && abs(big(y) * cbrt(big(T(x0))) - 1) <= 2 * eps(T)
        for p in (-8 // 3, -5 // 3, -1 // 4, 4 // 3)
            P = T(p)
            got = PureXC._scan_power(x, P, T(x0)^P, inv(T(x0)))
            want = setprecision(BigFloat, 256) do
                PureXC._scan_power(xb, big(P), big(T(x0))^big(P), inv(big(T(x0))))
            end
            @test close(got, want, T)
            # The coefficients are those of x^p.
            @test setprecision(() -> close(want, xb^big(P), Float64), BigFloat, 256)
            @test PureXC._scan_power(T(x0), P, T(2), T(3)) === T(2)
        end
        got = PureXC._scan_through(fast_exp, x / T(x0))
        @test close(got, fast_exp(x / T(x0)), T)
        @test PureXC._scan_through(fast_exp, T(0.5)) === fast_exp(T(0.5))
        v = PureXC._scan_value_as(x, T(2))
        @test value(v) === T(2) && v.c[2:end] == x.c[2:end]
        @test PureXC._scan_value_as(T(1), 2) === T(2)
    end
end
