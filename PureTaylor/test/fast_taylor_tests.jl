# Oracle: the Base-named methods on Taylor numbers, which use Base's value functions and the same
# derivative formulas. The value is held to the scalar kernels' accuracy tolerance, 4 ulps (bound (c) of
# fast_tests.jl), here measured against Base's value. The value enters every other coefficient
# linearly (for log and log1p not at all), so the rest is bounded by the same 4 ulps relative plus the
# rounding of the shared formulas, taken twice (once per side): c = 2 (one rounding per multiply and
# per add), N = 30 (K = 3 Horner steps, each a sum of at most L = 10 products per coefficient),
# relative to the largest coefficient of the oracle. Largest measured: value 1 ulp, rest 1.2·eps·scale
# (Float64); 0 for Float32 at these points.
@testitem "fast functions on Taylor numbers agree with the Base methods" begin
    cases = (
        (fast_sqrt, sqrt), (fast_cbrt, cbrt), (fast_invcbrt, a -> a^(-1 // 3)), (fast_log, log),
        (fast_log1p, log1p), (fast_exp, exp), (fast_expm1, expm1), (fast_atan, atan),
        (PureTaylor.fast_inv, inv),
    )
    for T in (Float32, Float64), x0 in (T(0.3), T(1.7)), (f, g) in cases
        a = variable(Val(2), Val(3), Val(1), x0, x0) + variable(Val(2), Val(3), Val(2), T(0.4), T(0.2))
        got, ref = f(a), g(a)
        @test got isa typeof(ref)
        @test value(got) == f(value(a))                             # exact: the scalar kernel's value
        @test abs(value(got) - value(ref)) <= 4 * eps(value(ref))
        scale = maximum(abs, ref.c)
        @test all(abs(got.c[j] - ref.c[j]) <= (4 + 2 * 2 * 30) * eps(T) * scale for j in 2:length(ref.c))
    end
    # A quotient of series has one rounding more in its value than that of numbers.
    for T in (Float32, Float64), x0 in (T(0.3), T(1.7))
        a = variable(Val(2), Val(3), Val(1), x0, x0) + variable(Val(2), Val(3), Val(2), T(0.4), T(0.2))
        got, ref = PureTaylor.fast_div(1 + a, a), (1 + a) / a
        @test got isa typeof(ref) && all(abs.(got.c .- ref.c) .<= (4 + 2 * 2 * 30) * eps(T) * maximum(abs, ref.c))
    end
    # Exact: a series with only a value is divided once (49 · (1/49) is not 1), as are numbers and rational series.
    c, b, r = constant(Val(1), Val(0), 49.0), variable(Val(1), Val(2), Val(1), 1.7), variable(Val(1), Val(2), Val(1), 1 // 3)
    @test value(PureTaylor.fast_div(c, c)) === PureTaylor.fast_div(49.0, 49.0) === 1.0
    @test PureTaylor.fast_div(r, 1 + r) == r / (1 + r)
    @test PureTaylor.fast_div(2.0, b) == 2.0 * PureTaylor.fast_inv(b)
end

@testitem "fast functions on Taylor numbers skip the domain check" begin
    a = variable(Val(1), Val(2), Val(1), -1.0)
    for f in (fast_sqrt, fast_log, fast_log1p ∘ (b -> b - 1))
        @test f(a) isa Taylor{1, 2, 1, Float64, 3}
    end
end

@testitem "fast functions pass through nested ForwardDiff" begin
    using ForwardDiff
    f_fast(x) = fast_cbrt(x) * fast_log1p(x^2)
    f_base(x) = cbrt(x) * log1p(x^2)
    d(g) = x -> ForwardDiff.derivative(g, x)
    for (gf, gb) in ((f_fast, f_base), (d(f_fast), d(f_base)), (d(d(f_fast)), d(d(f_base))))
        @test d(gf)(0.7) == d(gb)(0.7)                              # exact: the same Base calls
    end
end

# Oracle: the closed form atan⁽ᵏ⁾(t) = Im((-1)^(k-1)·(k-1)!/(t - i)ᵏ) in 256-bit BigFloat, at the
# rounded point t₀ = T(t). Points: 0, small and large arguments, both sides of the reduction
# boundaries of fast_atan, and the values Q/b of the VWN parameter sets (0.0034 to 6.3).
# Bound (b) for k ≥ 1: c·eps(T)·N·Mₖ with Mₖ = (k-1)!/(1 + t₀²)^(k/2) the bound of |atan⁽ᵏ⁾| at t₀,
# c = 2 (one rounding per multiply and per add) and N = 4k + 1 roundings: 1/(1 + t₀²) (3), the k - 1
# steps of the recurrence of q (3 each), the division by k (1) and the k factors of the factorial
# in `derivatives` (k); the composition adds none, since the seed's increment is exact and every
# product with it is a shift. Largest measured: 10.42·eps·Mₖ in Float64 and 10.41·eps·Mₖ in Float32,
# both at k = 10 and t = 6.3, where the bound is 82·eps·M₁₀. The value (k = 0) is held to the scalar
# bound, 2 ulps for fast_atan (Base's atan is within 1). The bound holds for |t| ≤ 1e6 in Float64; in
# Float32 it fails above |t| ≈ 9e3, where the q recurrence underflows to subnormals.
@testitem "atan on Taylor numbers against closed-form derivatives (BigFloat)" begin
    ref(t, k) = setprecision(BigFloat, 256) do
        k == 0 && return atan(big(t))
        return imag((-1)^(k - 1) * factorial(big(k - 1)) / Complex(big(t), -one(BigFloat))^k)
    end
    bound(t, k) = setprecision(() -> factorial(big(k - 1)) / sqrt(1 + big(t)^2)^k, BigFloat, 256)
    for T in (Float32, Float64), f in (atan, fast_atan), t in (0, 1.0e-3, 0.0034, 0.058, 0.67, 1, 1.65, 6.3, 1.0e3)
        t0 = T(t)
        got = derivatives(f(variable(Val(1), Val(10), Val(1), t0)), (one(T),))
        @test got isa NTuple{11, T}
        r0 = ref(t0, 0)
        @test abs(big(got[1]) - r0) <= 2 * eps(T(r0))
        for k in 1:10
            @test abs(big(got[k + 1]) - ref(t0, k)) <= 2 * eps(T) * (4k + 1) * bound(t0, k)
        end
    end
end
