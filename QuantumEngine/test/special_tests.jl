# erf and erfc of `Integrals.Special`: values against a BigFloat series, the limits, the stored
# coefficients and allocation.

@testmodule ErfReference begin
    export erf_big, erfc_big, ulp_error, GRID, GRID_ERFC

    # The test grids: 2,001 points over [−6, 6] for both functions, and 500 more over [6, 26.5]
    # for erfc, where erf is 1 after rounding and erfc falls to about 1e-307.
    const GRID = collect(range(-6.0, 6.0; length = 2001))
    const GRID_ERFC = collect(range(6.0, 26.5; length = 500))

    const BITS = 4096

    """
        erf_big(x) -> BigFloat

    The Maclaurin series `erf(x) = 2/√π Σ_n (−1)^n x^(2n+1) / (n! (2n + 1))` at 4,096 bits, summed
    until a term is below `2^-4000` of the partial sum. At `x = 26.5` the terms reach about
    `2^1013`, so the sum keeps about 3,000 bits, and `1 − erf(x) ≈ 1e-307` keeps about 2,000.
    """
    function erf_big(x::Real)
        return setprecision(BigFloat, BITS) do
            b = BigFloat(x)
            iszero(b) && return b
            b2 = b * b
            tol = BigFloat(2)^-4000
            term = b
            s = b
            n = 0
            while true
                n += 1
                term *= -b2 / n
                c = term / (2n + 1)
                s += c
                abs(c) < tol * abs(s) && break
            end
            return 2 / sqrt(BigFloat(π)) * s
        end
    end

    "`1 − erf_big(x)` at the same precision."
    erfc_big(x::Real) = setprecision(() -> 1 - erf_big(x), BigFloat, BITS)

    """
    The error of `x` in ulps of `T` at `ref`: the spacing of `T` in the binade that holds `ref`, or
    the smallest subnormal spacing below the normal range. A reference just below a power of two
    is measured in its own binade, not in the twice wider one that `T(ref)` may round up into.
    """
    function ulp_error(x::T, ref::BigFloat) where {T <: AbstractFloat}
        tiny = BigFloat(nextfloat(zero(T)))
        ulp = iszero(ref) ? tiny : max(ldexp(BigFloat(eps(T)), exponent(ref)), tiny)
        return Float64(abs(x - ref) / ulp)
    end

    "`f` at every point of `xs`, on all threads."
    function tmap(f, xs)
        out = Vector{BigFloat}(undef, length(xs))
        Threads.@threads :dynamic for i in eachindex(xs, out)
            out[i] = f(xs[i])
        end
        return out
    end
end

# Both functions are bounded at 1 ulp, the accuracy class the spec sets for the Cody form: a
# fixed bound, not one set from the measurement. Measured worst on these grids: erf 0.501 ulp
# (Float64, at x = -0.84) and 0.499 ulp (Float32); erfc 0.518 ulp (Float64, at x = 5.736) and
# 0.500 ulp (Float32).
@testitem "erf and erfc against BigFloat" setup = [ErfReference] begin
    using .ErfReference: erf_big, erfc_big, ulp_error, tmap, GRID, GRID_ERFC
    using QuantumEngine.Integrals.Special: erf, erfc
    failures = String[]
    for T in (Float64, Float32)
        xs = T.(GRID)
        xc = vcat(xs, T.(GRID_ERFC))
        ref_erf = tmap(erf_big, xs)
        ref_erfc = tmap(erfc_big, xc)
        for (x, r) in zip(xs, ref_erf)
            e = ulp_error(erf(x), r)
            e <= 1 || push!(failures, "erf($T($x)): $e ulp")
        end
        for (x, r) in zip(xc, ref_erfc)
            e = ulp_error(erfc(x), r)
            e <= 1 || push!(failures, "erfc($T($x)): $e ulp")
        end
    end
    isempty(failures) || foreach(println, first(failures, 20))
    @test isempty(failures)
end

@testitem "ulp_error measures in the reference's binade" setup = [ErfReference] begin
    using .ErfReference: ulp_error
    # 1 − 2^-60 rounds up to 1.0, whose ulp is 2^-52; its own binade has ulp 2^-53.
    @test ulp_error(1.0, 1 - big(2.0)^-60) == 2.0^-7
    @test ulp_error(1.0f0, 1 - big(2.0)^-30) == 2.0^-6
    @test ulp_error(1.0, big(1.0) + 2.0^-52) == 1
    @test ulp_error(0.0, big(0.0)) == 0
    # Below the normal range the spacing is the smallest subnormal.
    @test ulp_error(0.0f0, big(nextfloat(0.0f0))) == 1
    @test ulp_error(0.0f0, big(1.0e-307)) < 1
end

@testitem "erf: limits" setup = [ErfReference] begin
    using .ErfReference: GRID
    using QuantumEngine.Integrals.Special: erf, erfc
    for T in (Float64, Float32)
        @test erf(zero(T)) === zero(T)
        @test erf(-zero(T)) === -zero(T)
        @test all(x -> erf(-x) == -erf(x), T.(GRID))
        @test erf(T(Inf)) === one(T)
        @test erf(T(-Inf)) === -one(T)
        @test erfc(T(Inf)) === zero(T)
        @test erfc(T(-Inf)) === T(2)
        @test erfc(zero(T)) === one(T)
        @test isnan(erf(T(NaN)))
        @test isnan(erfc(T(NaN)))
        @test erf(T(1)) isa T
        @test erfc(T(1)) isa T
    end
    # erf(6) and erfc(−6) round to 1 and 2; erfc(27.3) rounds to 0.
    @test erf(6.0) === 1.0
    @test erfc(-6.0) === 2.0
    @test erfc(27.3) === 0.0
    @test erfc(-27.3) === 2.0
end

# The coefficients of the first two intervals are stored as double-double pairs: the leading part is
# the decimal coefficient of the netlib SPECFUN routine CALERF rounded to Float64, the trailing part
# the remainder rounded to Float64. The decimals below are those of CALERF, in Horner order.
@testitem "erf: coefficient tails" begin
    using QuantumEngine.Integrals.Special: ERF_P, ERF_Q, ERFC_P, ERFC_Q, ERFC_PL, ERFC_QL, RSQRTPI, LN2_HI, LN2_LO
    decimals = (
        ERF_P => ["1.85777706184603153e-1", "3.16112374387056560e0", "1.13864154151050156e2", "3.77485237685302021e2", "3.20937758913846947e3"],
        ERF_Q => ["2.36012909523441209e1", "2.44024637934444173e2", "1.28261652607737228e3", "2.84423683343917062e3"],
        ERFC_P => [
            "2.15311535474403846e-8", "5.64188496988670089e-1", "8.88314979438837594e0", "6.61191906371416295e1",
            "2.98635138197400131e2", "8.81952221241769090e2", "1.71204761263407058e3", "2.05107837782607147e3",
            "1.23033935479799725e3",
        ],
        ERFC_Q => [
            "1.57449261107098347e1", "1.17693950891312499e2", "5.37181101862009858e2", "1.62138957456669019e3",
            "3.29079923573345963e3", "4.36261909014324716e3", "3.43936767414372164e3", "1.23033935480374942e3",
        ],
        RSQRTPI => ["0.56418958354775628694807945156077258584405"],
    )
    setprecision(BigFloat, 512) do
        bad_length = Int[]
        bad_hi = Tuple{Int, String}[]
        bad_lo = Tuple{Int, String}[]
        for (k, (stored, ds)) in enumerate(decimals)
            pairs = stored isa Tuple{Float64, Float64} ? (stored,) : stored
            length(pairs) == length(ds) || push!(bad_length, k)
            for ((hi, lo), d) in zip(pairs, ds)
                b = parse(BigFloat, d)
                hi == Float64(b) || push!(bad_hi, (k, d))
                lo == Float64(b - hi) || push!(bad_lo, (k, d))
            end
        end
        @test isempty(bad_length)
        @test isempty(bad_hi)
        @test isempty(bad_lo)
        @test RSQRTPI[1] + big(RSQRTPI[2]) ≈ 1 / sqrt(BigFloat(π)) rtol = 2.0^-105
        # The third interval needs Float64 coefficients only: its rational term is at most 2.9% of
        # 1/√π, reached at x = 4. Lowest degree first, as `evalpoly` takes them.
        @test ERFC_PL == (6.58749161529837803e-4, 1.60837851487422766e-2, 1.25781726111229246e-1, 3.60344899949804439e-1, 3.05326634961232344e-1, 1.63153871373020978e-2)
        @test ERFC_QL == (2.33520497626869185e-3, 6.05183413124413191e-2, 5.27905102951428412e-1, 1.87295284992346047e0, 2.56852019228982242e0, 1.0)
        # k · LN2_HI is exact for |k| < 2^21, and LN2_HI + LN2_LO is ln 2 to about 2^-86.
        @test trailing_zeros(reinterpret(UInt64, LN2_HI)) >= 21
        @test abs(big(LN2_HI) + big(LN2_LO) - log(BigFloat(2))) < 2.0^-85
    end
end

@testitem "erf: allocation-free" tags = [:checks] begin
    using StrictModeTest
    using QuantumEngine.Integrals.Special: erf, erfc
    # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
    for x in (0.25, -1.5, 5.0, 30.0)
        @test (@test_noalloc erf(x)) isa Float64
        @test (@test_noalloc erfc(x)) isa Float64
        @test (@test_noalloc erf(Float32(x))) isa Float32
        @test (@test_noalloc erfc(Float32(x))) isa Float32
    end
end
