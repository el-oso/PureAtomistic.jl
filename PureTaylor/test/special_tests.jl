# The functions of `src/special.jl`: the values against MPFR, which Base carries, and the series
# against identities and defining equations formed with the arithmetic of `arith.jl` and `univariate.jl`.

@testmodule SpecialSupport begin
    using PureTaylor
    using PureTaylor: compose
    # MPFR's own function of the name `f` at x, in the current precision.
    for f in (:erf, :erfc, :eint, :li2)
        name = QuoteNode(Symbol(:mpfr_, f))
        @eval function $(Symbol(:big_, f))(x::BigFloat)
            z = BigFloat()
            ccall(($name, Base.MPFR.libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Base.MPFR.MPFRRoundingMode), z, x, Base.MPFR.MPFRRoundNearest)
            return z
        end
    end
    # The derivative of a univariate series, one order lower; and a series cut to the same order.
    diff1(a::Taylor{1, K, 1, T}) where {K, T} = Taylor{1, K - 1, 1, T, K}(ntuple(k -> k * a.c[k + 1], Val(K)))
    cut1(a::Taylor{1, K, 1, T}) where {K, T} = Taylor{1, K - 1, 1, T, K}(ntuple(k -> a.c[k], Val(K)))
    # The largest difference of the coefficients relative to the largest coefficient of its two sides.
    apart(a::Taylor, b::Taylor) = maximum(abs, a.c .- b.c) / max(maximum(abs, a.c), maximum(abs, b.c))
    var(x::T, ::Val{K}) where {T, K} = variable(Val(1), Val(K), Val(1), x)
end

@testitem "special functions: values against MPFR" setup = [SpecialSupport] begin
    using PureTaylor: erf, erfc, erfcx, expint_e1, expint_e1x, lambertw, dilog, besseli0, besseli1, besselk0, besselk1
    using .SpecialSupport: big_erf, big_erfc, big_eint, big_li2
    # A relative error of 2e-13 in Float64: erfc is formed as 1 − erf up to x = 2, where it is 0.0047.
    close(x, y, tol) = abs(x - y) <= tol * abs(y)
    for (T, tol) in ((Float64, 2.0e-13), (BigFloat, big"1e-72"))
        for x in T.((0.01, 0.4, 1, 1.9, 2, 2.1, 5, 20))
            b = BigFloat(x)
            @test close(erf(x), big_erf(b), tol) && erf(-x) == -erf(x)
            @test close(erfc(x), big_erfc(b), tol)
            @test close(erfc(-x), big_erfc(-b), tol)
            @test close(erfcx(x), exp(b^2) * big_erfc(b), tol)
            # mpfr_eint is Ei: E₁(x) = −Ei(−x).
            @test close(expint_e1(x), -big_eint(-b), tol)
            @test close(expint_e1x(x), -exp(b) * big_eint(-b), tol)
            w = lambertw(x)
            @test close(w * exp(w), x, tol)
        end
        for x in T.((-50, -2, -0.6, -0.3, 0.2, 0.5, 0.7, 0.99))
            @test close(dilog(x), big_li2(BigFloat(x)), tol)
        end
        @test close(dilog(one(T)), big(π)^2 / 6, tol)
        # DLMF 10.28.2 at arguments where the integrand of K is narrow.
        for x in T.((30, 100, 300))
            @test close(besseli0(x) * besselk1(x) + besseli1(x) * besselk0(x), inv(x), tol)
        end
        for x in T.((-0.36, -0.1, 1.0e-20))
            w = lambertw(x)
            @test close(w * exp(w), x, tol) && w >= -1
        end
    end
    @test_throws DomainError lambertw(-0.4)
    @test_throws DomainError expint_e1(-1.0)
    @test_throws DomainError dilog(1.5)
end

@testitem "special functions: series against their defining equations" setup = [SpecialSupport] begin
    using PureTaylor: PureTaylor, erf, erfc, erfcx, expint_e1, expint_e1x, lambertw, dilog, besseli0, besseli1, besselk0, besselk1
    using .SpecialSupport: diff1, cut1, apart, var
    # Order 6, so that the derivatives hold to order 5. The Float64 bound is per coefficient relative to
    # the largest coefficient.
    for (T, tol) in ((Float64, 1.0e-11), (BigFloat, big"1e-65"))
        c = 2 / sqrt(T(π))
        for x in T.((0.3, 0.9))
            u = var(x, Val(6))
            @test apart(sin(u)^2 + cos(u)^2, one(u)) < tol
            @test apart(diff1(sin(u)), cut1(cos(u))) < tol
            @test apart(cosh(u)^2 - sinh(u)^2, one(u)) < tol
            @test apart(diff1(sinh(u)), cut1(cosh(u))) < tol
            @test apart(tan(u) * cos(u), sin(u)) < tol
            @test apart(tanh(u) * cosh(u), sinh(u)) < tol
            @test apart(asin(sin(u)), u) < tol && apart(acos(cos(u)), u) < tol
            @test apart(asinh(sinh(u)), u) < tol && apart(fast_asinh(sinh(u)), u) < tol
            @test apart(acosh(cosh(u)), u) < tol && apart(atanh(tanh(u)), u) < tol
        end
        for x in T.((0.3, 1.7, 2.5, 8))
            u = var(x, Val(6))
            @test apart(diff1(erf(u)), cut1(c * exp(-u^2))) < tol
            @test apart(erf(u) + erfc(u), one(u)) < tol
            @test apart(erfcx(u), exp(u^2) * erfc(u)) < tol * (1 + exp(x^2 / 8))
            @test apart(diff1(erfcx(u)), cut1(2 * u * erfcx(u) - c)) < 1000 * tol
            @test apart(diff1(expint_e1(u)), cut1(-exp(-u) / u)) < 1000 * tol
            @test apart(expint_e1x(u), exp(u) * expint_e1(u)) < tol
            @test apart(lambertw(u) * exp(lambertw(u)), u) < tol
            @test apart(diff1(besseli0(u)), cut1(besseli1(u))) < tol
            @test apart(diff1(besselk0(u)), cut1(-besselk1(u))) < tol
            # DLMF 10.28.2: I₀K₁ + I₁K₀ = 1/x.
            @test apart(besseli0(u) * besselk1(u) + besseli1(u) * besselk0(u), inv(u)) < tol
        end
        for x in T.((-3, -0.7, -0.2, 0.3, 0.8))
            u = var(x, Val(6))
            @test apart(diff1(dilog(u)), cut1(-log1p(-u) / u)) < 1000 * tol
        end
    end
end

@testitem "special functions: Float32 and large tanh" begin
    using PureTaylor: erf, erfc, erfcx, expint_e1, expint_e1x, lambertw, dilog, besseli0, besseli1, besselk0, besselk1
    for f in (sin, cos, tan, asin, acos, sinh, cosh, tanh, asinh, atanh, fast_asinh, erf, erfc, erfcx, expint_e1, expint_e1x, lambertw, dilog, besseli0, besseli1, besselk0, besselk1)
        a = f(variable(Val(2), Val(3), Val(1), 0.7f0) + variable(Val(2), Val(3), Val(2), 0.0f0))
        b = f(variable(Val(2), Val(3), Val(1), 0.7) + variable(Val(2), Val(3), Val(2), 0.0))
        @test a isa Taylor{2, 3, 3, Float32}
        @test maximum(abs, a.c .- b.c) <= 2.0f-5 * maximum(abs, b.c)
    end
    # sech²(30) = 3.5e-26, which 1 − tanh² loses.
    @test tanh(variable(Val(1), Val(1), Val(1), 30.0)).c[2] ≈ 1 / cosh(30.0)^2
end

# Every coefficient by itself: its error relative to the coefficient, at both sides of every switch point, near zero and at large
# arguments. The references are recurrences from the defining equations in 2048 bits, of which they lose up to 100 digits, started at values of MPFR or power series.
@testitem "special functions: every coefficient against 2048 bits" setup = [SpecialSupport] begin
    using PureTaylor: erf, erfc, erfcx, expint_e1, expint_e1x, lambertw, dilog, besseli0, besseli1, besselk0, besselk1
    using .SpecialSupport: big_erf, big_erfc, big_eint, big_li2, var
    const ORDER = 6
    # y' = 2xy − 2/√π.
    function ref_erfcx(x)
        c = [exp(x^2) * big_erfc(x)]
        push!(c, 2 * x * c[1] - 2 / sqrt(big(π)))
        for k in 1:(ORDER - 1)
            push!(c, 2 * (x * c[k + 1] + c[k]) / (k + 1))
        end
        return c
    end
    # The value v and the derivative s·(2/√π)·exp(−x²).
    function ref_gauss(x, v, s)
        u = [s * 2 * exp(-x^2) / sqrt(big(π))]
        push!(u, -2 * x * u[1])
        for k in 2:ORDER
            push!(u, -2 * (x * u[k] + u[k - 1]) / k)
        end
        return [v; [u[k] / k for k in 1:ORDER]]
    end
    # y' = y − 1/x.
    function ref_e1x(x)
        c = [-exp(x) * big_eint(-x)]
        for k in 0:(ORDER - 1)
            push!(c, (c[k + 1] - (-1)^k / x^(k + 1)) / (k + 1))
        end
        return c
    end
    # x·y' = l with the series l of −exp(−x) or −ln(1 − x).
    function ref_divided(x, v, l)
        g = BigFloat[]
        for k in 0:(ORDER - 1)
            push!(g, (l[k + 1] - (iszero(k) ? 0 : g[k])) / x)
        end
        return [v; [g[k] / k for k in 1:ORDER]]
    end
    ref_e1(x) = ref_divided(x, -big_eint(-x), [-exp(-x) * (-1)^k / factorial(k) for k in 0:ORDER])
    ref_dilog(x) = ref_divided(x, big_li2(x), [-log(1 - x); [1 / (k * (1 - x)^k) for k in 1:ORDER]])
    # The series of (A, B) with A' = s·B, (x·B)' = s·x·A from the values at x.
    function ref_bessel(x, a, b, s)
        A, B = [a], [b]
        for n in 0:(ORDER - 1)
            push!(A, s * B[n + 1] / (n + 1))
            push!(B, (s * (x * A[n + 1] + (iszero(n) ? 0 : A[n])) - (n + 1) * B[n + 1]) / (x * (n + 1)))
        end
        return A, B
    end
    # I₀ and I₁ by DLMF 10.25.2, K₀ by DLMF 10.31.2 and K₁ from I₀K₁ + I₁K₀ = 1/x (DLMF 10.28.2).
    function bessel_values(x)
        q = x^2 / 4
        t, h, i0, i1, k0 = big(1.0), big(0.0), big(1.0), x / 2, big(0.0)
        for k in 1:400
            t *= q / k^2
            h += big(1) / k
            i0 += t
            i1 += t * x / (2 * (k + 1))
            k0 += h * t
        end
        k0 -= (log(x / 2) + Base.MathConstants.eulergamma) * i0
        return i0, i1, k0, (1 / x - i1 * k0) / i0
    end
    ref_i(x) = ((i0, i1, _, _) = bessel_values(x); ref_bessel(x, i0, i1, 1))
    ref_k(x) = ((_, _, k0, k1) = bessel_values(x); ref_bessel(x, k0, k1, -1))
    CASES = (
        (erf, x -> ref_gauss(x, big_erf(x), 1), (1.0e-20, 0.5, 2, 2.01, 5)),
        (erfc, x -> ref_gauss(x, big_erfc(x), -1), (-1.5, 0.5, 1, 1.01, 2, 5)),
        (erfcx, ref_erfcx, (-2, 0.5, 1, 1.01, 1.5, 2, 5, 1.0e8)),
        (expint_e1, ref_e1, (0.01, 1.99, 2, 10)),
        (expint_e1x, ref_e1x, (0.01, 1.99, 2, 10, 1000)),
        (dilog, ref_dilog, (-1.0e17, -1000, -2.5, -1, -0.99, -0.51, -0.5, -0.25, 0.25, 0.5, 0.51, 0.99)),
        (besseli0, x -> ref_i(x)[1], (0.001, 0.5, 5, 50)),
        (besseli1, x -> ref_i(x)[2], (1.0e-10, 0.001, 0.5, 5, 50)),
        (besselk0, x -> ref_k(x)[1], (0.01, 0.5, 5, 17, 50)),
        (besselk1, x -> ref_k(x)[2], (0.01, 0.5, 5, 17, 50)),
    )
    bigger(f, x) = setprecision(() -> f(BigFloat(x)), BigFloat, 2048)
    # The largest measured error is that of the sixth derivative of erfcx at 1, 280 eps.
    for (f, reference, points) in CASES, T in (Float32, Float64, BigFloat), p in points
        x = T(p)
        want = bigger(reference, x)
        got = f(var(x, Val(ORDER))).c
        @test abs(f(x) - want[1]) <= 1000 * eps(T) * abs(want[1])
        for k in 0:ORDER
            # Below the normal numbers of T a coefficient has fewer digits.
            T !== BigFloat && !(floatmin(T) / eps(T) < abs(want[k + 1]) < floatmax(T)) && continue
            @test abs(got[k + 1] - want[k + 1]) <= 1000 * eps(T) * abs(want[k + 1])
        end
    end
    # w·exp(w) = x by Newton's iteration, and (1 + w)·w' = exp(−w).
    for T in (Float32, Float64, BigFloat), p in (-0.3, -0.01, 0.5, 5)
        x = T(p)
        got = lambertw(var(x, Val(1))).c
        w = bigger(y -> foldl((w, _) -> w - (w - y * exp(-w)) / (1 + w), 1:60; init = BigFloat(got[1])), x)
        @test abs(got[1] - w) <= 100 * eps(T) * abs(w)
        @test abs(got[2] - exp(-w) / (1 + w)) <= 100 * eps(T) * exp(-w) / (1 + w)
    end
end

@testitem "special functions: ends of the domain" begin
    using PureTaylor: erf, erfc, erfcx, expint_e1, expint_e1x, lambertw, dilog, besseli0, besseli1, besselk0, besselk1
    for T in (Float32, Float64)
        big_ = T(Inf)
        @test (erf(big_), erf(-big_), erfc(big_), erfc(-big_), erfcx(big_), erfcx(-big_)) === T.((1, -1, 0, 2, 0, Inf))
        @test (expint_e1(big_), expint_e1x(big_), lambertw(big_), dilog(-big_)) === T.((0, 0, Inf, -Inf))
        @test (besseli0(big_), besseli0(-big_), besseli1(big_), besseli1(-big_), besselk0(big_), besselk1(big_)) === T.((Inf, Inf, Inf, -Inf, 0, 0))
        o = zero(T)
        @test (erf(o), erfc(o), erfcx(o), lambertw(o), dilog(o), besseli0(o), besseli1(o)) === T.((0, 1, 1, 0, 0, 1, 0))
        for f in (erf, erfc, erfcx, expint_e1, expint_e1x, dilog, besseli0, besseli1, besselk0, besselk1)
            @test isnan(f(T(NaN)))
        end
        for f in (besselk0, besselk1), x in (o, floatmin(T))
            @test_throws "need x > 0" f(x)
        end
    end
end
