# erf and erfc of Float64 and Float32 without a loop (`_math_erf`, `_math_erfc`), against 256 bits over the whole
# range of the argument, with the series of orders 1 to 4.

@testmodule ErfSupport begin
    using PureXC, PureTaylor
    const P = PureXC

    # The arguments: zero, m·2^e down to the smallest numbers, and steps of 1/64 up to `top`, with both signs.
    function arguments(::Type{T}, lo, top) where {T}
        xs = T[zero(T); [T(m) * T(2)^e for e in lo:3:-3 for m in (1, 1.37, 1.93)]; T.(0.125:(1 / 64):top)]
        return vcat(xs, -xs)
    end
    # The largest error of f over `xs` in units of the last place of the exact value g(x) in 256 bits, and where.
    function ulps(f, g, xs::Vector{T}) where {T}
        worst, at = 0.0, zero(T)
        setprecision(BigFloat, 256) do
            for x in xs
                exact = g(big(x))
                e = Float64(abs(big(f(x)) - exact) / eps(T(exact)))
                e > worst && ((worst, at) = (e, x))
            end
        end
        println("    ", f, " ", T, ": ", worst, " ulp at ", at)
        return worst
    end
end

@testitem "erf and erfc without a loop against 256 bits" tags = [:generated] setup = [ErfSupport] begin
    using .ErfSupport: arguments, ulps
    using PureTaylor
    P = PureXC
    x64, x32 = arguments(Float64, -1070, 28.0), arguments(Float32, -145, 10.5)
    @test ulps(P._math_erf, PureTaylor.erf, x64) <= 2
    @test ulps(P._math_erf, PureTaylor.erf, x32) <= 2
    # The arguments reach past the x where erfc is below the smallest number of the type.
    @test ulps(P._math_erfc, PureTaylor.erfc, x64) <= 6
    @test ulps(P._math_erfc, PureTaylor.erfc, x32) <= 5
    for T in (Float64, Float32)
        @test P._math_erf(zero(T)) === zero(T) && abs(P._math_erfc(zero(T)) - 1) <= eps(T)
        @test P._math_erf(T(Inf)) === one(T) && P._math_erf(T(-Inf)) === -one(T)
        @test P._math_erfc(T(Inf)) === zero(T) && P._math_erfc(T(-Inf)) === T(2)
        @test isnan(P._math_erf(T(NaN))) && isnan(P._math_erfc(T(NaN)))
        @test P._math_erf(-T(0.3)) === -P._math_erf(T(0.3))
    end
    @test P._math_erf(big(0.3)) == PureTaylor.erf(big(0.3)) && P._math_erfc(big(0.3)) == PureTaylor.erfc(big(0.3))
end

@testitem "erf and erfc without a loop: series of orders 1 to 4" tags = [:generated] begin
    using PureTaylor
    using PureTaylor: variable
    P = PureXC
    for T in (Float64, Float32), x in T.((-3.0, -0.4, 0.0, 0.2, 0.5, 1.7, 5.0)), (f, g) in ((P._math_erf, PureTaylor.erf), (P._math_erfc, PureTaylor.erfc))
        a = f(variable(Val(1), Val(4), Val(1), x)).c
        b = setprecision(() -> g(variable(Val(1), Val(4), Val(1), big(x))).c, BigFloat, 256)
        @test all(abs(big(a[k]) - b[k]) <= 16 * eps(T) * max(abs(b[k]), abs(b[1]) * eps(T)) for k in 1:5)
    end
end

@testitem "erf and erfc without a loop are type stable and unboxed" tags = [:generated] begin
    using StrictModeTest
    using PureTaylor
    using PureTaylor: variable
    P = PureXC
    sigs = Any[]
    for T in (Float64, Float32)
        push!(sigs, (P._math_erf, (T,)), (P._math_erfc, (T,)))
        push!(sigs, (P._math_chebyshev_sum, (T, typeof(P._erfc_table(T)))), (P._math_chebyshev_sum, (T, typeof(P._erf_table(T)))))
        for K in 1:4
            V = typeof(variable(Val(1), Val(K), Val(1), one(T)))
            push!(sigs, (P._math_erf, (V,)), (P._math_erfc, (V,)), (P._math_gauss_series, (V, T, T)))
        end
    end
    @test length(sigs) == 32
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test length(fs) == 2 * length(sigs) && iszero(StrictModeTest.StrictMode.nfailures(fs))
end
