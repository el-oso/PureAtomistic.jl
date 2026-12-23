# The zero of an equation from a start value by a fixed number of Newton steps (`_math_newton`), for the equations
# of the hints that use it. Each step count is checked against 256 bits over the whole range of the argument, its
# ends included, in Float64 and Float32, with the series of orders 1 to 4.

@testmodule NewtonSupport begin
    using PureXC
    using PureTaylor: variable
    const P = PureXC

    # gg99_x: τ³ − 3aτ − 1 = 0 for a ≥ 0, where τ ≥ 1, solved for w = τ/√(1 + 3a), whose equation w³ − pw − q = 0
    # has p = 3a/(1 + 3a) and q = (1 + 3a)^(−3/2) in [0, 1]: in τ the rounding of τ² − 3a times τ overflows at large a.
    # The start is above the zero, since τ ≤ 1 + a (the cubic is a³ there) and τ² = 3a + 1/τ ≤ 3a + 1, and the cubic
    # is convex for w > 0: Newton's steps fall towards the zero and never pass it.
    cubic(w, p, q) = w * (w^2 - p) - q
    function gg99(k64, k32, a)
        b = 1 + 3 * a
        s = sqrt(b)
        return s * P._math_newton(cubic, P._math_min((1 + a) / s, one(a)), Val(k64), Val(k32), 3 * a / b, 1 / (b * s))
    end

    # The equation of the Becke-Roussel hole (br89_x, bj06_x, mbr_x, mbrxh_bg_x): Q·v·exp(−2v/3) = c·(v − 2) with
    # c = 2π^(2/3)/3, for every Q. With y = Q/c it is y = (1 − 2/v)·exp(2v/3), which rises from −∞ at v = 0 through 0
    # at v = 2. The start for y < 0 is the rational function with the value 2 and the slope 2s at y = 0, s = exp(−4/3),
    # and the two leading terms −2/y·(1 − 1/(3y)) at y = −∞; for y ≥ 0 it has that slope at 0 and grows like (3/2)·ln y.
    hole(v, q) = q * v * P._math_exp(-2 * v / 3) - 2 * cbrt(oftype(float(P.value(q)), π))^2 * (v - 2) / 3
    function hole_start(q)
        R = typeof(float(P.value(q)))
        s = exp(-convert(R, 4) / 3)
        b = 3 * (1 - s) / 4
        y = 3 * q / (2 * cbrt(convert(R, π))^2)
        m, p = P._math_min(y, zero(y)), P._math_max(y, zero(y))
        return ifelse(P.value(y) < 0, 2 * (1 - b * m) / (1 - (b + s) * m + b * m^2), 2 + 3 * log1p(4 * s * p / 3) / 2)
    end
    br89(k64, k32, q) = P._math_newton(hole, hole_start(q), Val(k64), Val(k32), q)

    # The hole of mbrxc_bg_x and mggac_x in e = 1 + v: y·e^(5/3)·exp(−2(e − 1)/3) = e − 4, e > 0, for every y; e falls to
    # 0 as y → −∞, like (4·exp(−2/3)/|y|)^(3/5), where 1 + v would round to 0. The start for y < 0 has this limit,
    # the value 4 and the slope σ = 4^(5/3)/e² at y = 0 and passes e = 2.31 at y = −1; for y ≥ 0 it has the same slope
    # at 0 and the terms (3/2)·ln y + ln(1 + v) of v at ∞.
    # The power is formed as e·e^(2/3): e^(5/3) as e²·e^(−1/3) rounds to 0 for e below √floatmin.
    wide(e, y) = y * e * P._math_rpow(e, Val(2), Val(3)) * P._math_exp(-2 * (e - 1) / 3) - (e - 4)
    function wide_start(y)
        R = typeof(float(P.value(y)))
        σ = cbrt(convert(R, 4))^5 * exp(-convert(R, 2))
        a, c, d = 5 * σ / 12, cbrt(convert(R, 4))^2 * exp(convert(R, 2) / 3), convert(R, 27) / 100
        b, k = d * c / a, 3 + 3 * log(8 * σ / 15) / 2 - log(convert(R, 4))
        t, p = -P._math_min(y, zero(y)), P._math_max(y, zero(y))
        l = 3 + 3 * log1p(8 * σ * p / 15) / 2
        below = 4 * exp(-3 * log(1 + a * t * ((1 + b * t) / (1 + d * t))) / 5)
        return ifelse(P.value(y) < 0, below, 1 + l + log((1 + l) / 4) - k * (1 - 3 / l)^2)
    end
    mbr(k64, k32, y) = P._math_newton(wide, wide_start(y), Val(k64), Val(k32), y)

    # Lambert's W (am05_x): w = x·exp(−w) for x ≥ 0. The function w − x·exp(−w) rises and is concave, so that Newton's
    # steps rise towards the zero from below it and fall below it from above. The start is ln(1 + x) less one step of
    # the equation in its logarithmic form, right to second order at 0 and to ln ln x/ln x at ∞.
    lambert_equation(w, x) = w - x * P._math_exp(-w)
    function lambert(k64, k32, x)
        l = log1p(x)
        return P._math_newton(lambert_equation, l - log1p(l) * l / (1 + l), Val(k64), Val(k32), x)
    end

    # The arguments m·2^e, e from lo to hi in steps of `step`, with zero; `both` adds the negative ones.
    grid(::Type{T}, lo, hi, step) where {T} = T[zero(T); [T(m) * T(2)^e for e in lo:step:hi for m in (1, 1.37, 1.93)]]
    both(as) = vcat(as, -as)
    # Of the zero f(k64, k32, a) over the arguments `as`: the largest error in units of its last place, and the largest
    # error of the coefficients of the series of orders 1 to 4, each relative to the larger of the coefficient and of
    # zero/(1 + |a|)^k, its size where no derivative is small. A coefficient below √floatmin is not compared: the products
    # that form it underflow.
    function errors(f, k64, k32, as::Vector{T}) where {T}
        value, series, at_value, at_series = big(0.0), big(0.0), zero(T), zero(T)
        setprecision(BigFloat, 256) do
            for a in as
                exact = f(k64, k32, big(a))
                e = abs(big(f(k64, k32, a)) - exact) / eps(T(exact))
                e > value && ((value, at_value) = (e, a))
                c = f(k64, k32, variable(Val(1), Val(4), Val(1), a)).c
                d = f(k64, k32, variable(Val(1), Val(4), Val(1), big(a))).c
                for k in 2:5
                    size = max(abs(d[k]), abs(exact) / (1 + abs(big(a)))^(k - 1))
                    size >= sqrt(floatmin(T)) || continue
                    e = abs(big(c[k]) - d[k]) / size
                    e > series && ((series, at_series) = (e, a))
                end
            end
        end
        println("    ", T, " ", (k64, k32), ": value ", Float64(value), " ulp at ", at_value, ", series ", Float64(series / eps(T)), " eps at ", at_series)
        return Float64(value), Float64(series)
    end
    # The errors for the step counts (k64, k32) and for one step fewer and one more.
    function report(name, f, k64, k32, a64, a32)
        println(name)
        for (i, j) in ((k64 - 1, k32 - 1), (k64 + 1, k32 + 1))
            errors(f, i, j, a64)
            errors(f, i, j, a32)
        end
        return errors(f, k64, k32, a64), errors(f, k64, k32, a32)
    end
end

@testitem "roots from a start value: the zeros in 256 bits" tags = [:generated] setup = [NewtonSupport] begin
    using .NewtonSupport: gg99, br89, mbr, lambert, hole, wide
    using PureTaylor: lambertw
    setprecision(BigFloat, 256) do
        for a in (big(0.0), big"1e-300", big(0.3), big(1.0), big(7.0), big"1e40", big"1e300")
            t = gg99(4, 3, a)
            @test t >= 1 && abs(t * (t^2 - 3 * a) - 1) <= big"1e-70" * (1 + 3 * a) * t
        end
        for q in (big(0.0), big"-1e300", big(-3.0), big"-1e-300", big(0.4), big(50.0), big"1e300")
            v = br89(5, 3, q)
            @test v > 0 && abs(hole(v, q)) <= big"1e-70" * (1 + v)
        end
        for y in (big(0.0), big"-1e290", big(-3.0), big"-1e-300", big(0.25), big(50.0), big"1e300")
            e = mbr(4, 3, y)
            @test e > 0 && abs(wide(e, y)) <= big"1e-70" * (4 + e)
        end
        for x in (big(0.0), big"1e-300", big(0.5), big(3.0), big"1e10", big"1e300")
            @test abs(lambert(4, 3, x) - lambertw(x)) <= big"1e-70" * x
        end
    end
end

@testitem "roots from a start value: step counts of gg99_x against 256 bits" tags = [:generated] setup = [NewtonSupport] begin
    using .NewtonSupport: gg99, report, grid
    (v64, s64), (v32, s32) = report("gg99", gg99, 4, 3, grid(Float64, -1070, 990, 7), grid(Float32, -145, 110, 3))
    @test v64 <= 1 && v32 <= 1.5
    @test s64 <= 128 * eps(Float64) && s32 <= 256 * eps(Float32)
end

@testitem "roots from a start value: step counts of the Becke-Roussel hole against 256 bits" tags = [:generated] setup = [NewtonSupport] begin
    using .NewtonSupport: br89, report, grid, both
    (v64, s64), (v32, s32) = report("br89", br89, 5, 3, both(grid(Float64, -1070, 990, 7)), both(grid(Float32, -145, 96, 3)))
    @test v64 <= 3 && v32 <= 2
    @test s64 <= 128 * eps(Float64) && s32 <= 32 * eps(Float32)
end

@testitem "roots from a start value: step counts of the mbrxc_bg_x hole against 256 bits" tags = [:generated] setup = [NewtonSupport] begin
    using .NewtonSupport: mbr, report, grid, both
    (v64, s64), (v32, s32) = report("mbr", mbr, 4, 3, both(grid(Float64, -1070, 960, 7)), both(grid(Float32, -145, 96, 3)))
    @test v64 <= 2 && v32 <= 2
    @test s64 <= 16384 * eps(Float64) && s32 <= 1024 * eps(Float32)
end

@testitem "roots from a start value: step counts of Lambert's W against 256 bits" tags = [:generated] setup = [NewtonSupport] begin
    using .NewtonSupport: lambert, report, grid
    (v64, s64), (v32, s32) = report("lambert", lambert, 4, 3, grid(Float64, -1070, 990, 7), grid(Float32, -145, 110, 3))
    @test v64 <= 1 && v32 <= 1
    @test s64 <= 4 * eps(Float64) && s32 <= 4 * eps(Float32)
end

@testitem "roots from a start value are type stable and unboxed" tags = [:generated] setup = [NewtonSupport] begin
    using StrictModeTest
    using PureTaylor: variable
    using .NewtonSupport: cubic, hole
    P = PureXC
    sigs = Any[]
    for T in (Float64, Float32)
        push!(sigs, (P._math_newton_steps, (typeof(hole), T, Val{5}, T)))
        push!(sigs, (P._math_newton_value, (typeof(hole), T, Val{5}, Val{4}, T)))
        push!(sigs, (P._math_newton, (typeof(hole), T, Val{5}, Val{4}, T)))
        push!(sigs, (P._math_newton, (typeof(cubic), T, Val{4}, Val{3}, T, T)))
        for K in 1:4
            V = typeof(variable(Val(1), Val(K), Val(1), one(T)))
            W = typeof(variable(Val(2), Val(K), Val(1), one(T)) + variable(Val(2), Val(K), Val(2), one(T)))
            push!(sigs, (P._math_newton, (typeof(hole), V, Val{5}, Val{4}, V)), (P._math_newton, (typeof(hole), W, Val{5}, Val{4}, W)))
            push!(sigs, (P._math_newton, (typeof(cubic), V, Val{4}, Val{3}, V, V)))
        end
    end
    @test length(sigs) == 2 * 16
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test length(fs) == 2 * length(sigs) && iszero(StrictModeTest.StrictMode.nfailures(fs))
end

@testitem "the number of a quantity has no derivative" tags = [:generated] begin
    using PureTaylor: variable
    x = variable(Val(1), Val(2), Val(1), 1.5)
    @test PureXC._math_number(x) === 1.5
    @test PureXC._math_number(2.5f0) === 2.5f0
end
