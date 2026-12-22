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
