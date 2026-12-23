# How large the rounding errors of the reference are where `test/known_differences.toml` names rounding as the cause.
#
#     julia --project=PureXC/test PureXC/gen/reference_rounding.jl
#
# Each case evaluates in Float64 one form of the published formula that loses digits at that point, and prints its relative
# error against 256 bits next to that of the stored reference value. For the csk kinetic energies the two agree digit by
# digit. The others depend on the last bits of a root or an argument that is not known: their error is given as the range over many
# neighbors, and the cause explains the stored value if it lies in the range. That a form loses these digits is a calculation;
# that the reference uses the form is not known from its source.
module ReferenceRounding

    using PureXC, TOML
    using PureXC.PureTaylor: erfcx, expint_e1x
    using StrictMode: @strict_policy

    const MATH = joinpath(pkgdir(PureXC), "math")
    const POINTS = TOML.parsefile(joinpath(MATH, "rows", "points.toml"))
    numbers(v) = parse.(Float64, v)
    stored(name, set, key) = numbers(TOML.parsefile(joinpath(MATH, "rows", "$name.toml"))[set][key])
    # The inputs (n_s, σ_ss, ∇²n_s, τ_s) of both channels of point j, and the arguments of `xc_derivatives` there.
    function point(set, j)
        r, s, l, t = (big.(numbers(POINTS[set][k])) for k in ("rho", "sigma", "lapl", "tau"))
        set == "closed" && return [(r[j] / 2, s[j] / 4, l[j] / 2, t[j] / 2)], (r[j], s[j], l[j], t[j])
        a, b = 2j - 1, 3j - 2
        return [(r[a], s[b], l[a], t[a]), (r[a + 1], s[b + 2], l[a + 1], t[a + 1])], ((r[a], r[a + 1]), (s[b], s[b + 1], s[b + 2]), (l[a], l[a + 1]), (t[a], t[a + 1]))
    end

    function bisect(g, lo, hi)
        s = sign(g(lo))
        for _ in 1:700
            m = (lo + hi) / 2
            sign(g(m)) == s ? (lo = m) : (hi = m)
        end
        return lo
    end

    # The errors of `f` in Float64 at the arguments x·(1 + r) or x + r, for 4001 values of r up to `width`.
    function range_of_errors(f, x, width)
        exact = f(x)
        e = [Float64((f(Float64(x + k * big(width) / 2000)) - exact) / exact) for k in -2000:2000]
        return extrema(e)
    end
    report(what, (lo, hi), reference) = println(what, ": errors from ", round(lo; sigdigits = 2), " to ", round(hi; sigdigits = 2), ", reference ", round(reference; sigdigits = 3), lo <= reference <= hi ? "" : "  OUTSIDE")

    # Becke-Roussel: the derivative of v(b) = e^(b/3)·(1 - e^(-b)(1 + b/2))/b by the quotient rule, at small b. The reference
    # finds b to about 2.5e-12.
    function becke_roussel(functional)
        N(b) = 1 - exp(-b) * (1 + b / 2)
        dv(b) = exp(b / 3) / 3 * (N(b) / b) + exp(b / 3) * (exp(-b) * (1 + b) / 2 * b - N(b)) / b^2
        channels, args = point("open", 6)
        for (name, gamma) in (("br89_x", big"0.8"), ("br89_explicit_x", big"0.8"), ("br89_1_x", big"1.0"), ("b00_x", big"1.0"), ("b94_c", big"1.0"), ("b94_hyb_xc", big"1.0"), ("br3p86_xc", big"1.0"))
            exact = xc_derivatives(functional(name), Val(1), args...).vlapl
            for (i, (n, s, l, t)) in enumerate(channels)
                q = (l / cbrt(n)^5 - 4 * gamma * t / cbrt(n)^5 + gamma * s / cbrt(n)^8 / 2) / 6
                b = bisect(v -> q * v * exp(-2v / 3) - 2 * cbrt(big(pi))^2 * (v - 2) / 3, big(0.0), big(1000.0))
                report("$name open 6 vlapl[$i]", range_of_errors(dv, b, 2.5e-12), Float64(stored(name, "open", "vlapl")[10 + i] / exact[i] - 1))
            end
        end
        return nothing
    end

    # MGGAC: the logarithmic derivative of e^(w/3)·h(w)/∛(1 + w) with the hole factor h = (8 - (w² + 5w + 8)e^(-w))/w as one
    # fraction, differentiated by the quotient rule, at small w.
    function mggac(functional)
        function slope(w)
            E, q = exp(-w), w^2 + 5w + 8
            N = 8 - q * E
            return 1 / (3 * one(w)) + ((q - (2w + 5)) * E * w - N) / w^2 / (N / w) - 1 / (3 * (1 + w))
        end
        b1, b2, b4 = big"3.712", big"2.0", big"0.1"
        b3 = big"2.595" + big"0.5197" * b4 + big"0.559" * b2
        channels, args = point("open", 6)
        exact = xc_derivatives(functional("mggac_x"), Val(1), args[1], args[2], args[4]).vtau
        for (i, (n, s, _, t)) in enumerate(channels)
            a = (t - s / (8n)) / (big(3) / 10 * cbrt(6 * big(pi)^2)^2 * cbrt(n)^5)
            P = (1 + b4 * a - 3 * b3 * a^2) / (b1 + b2 * a + b3 * a^2)
            w = bisect(v -> cbrt(1 + v)^5 * exp(-2v / 3) * P - (v - 3), big"-0.999", 4 + 2 * max(P, 0))
            report("mggac_x open 6 vtau[$i]", range_of_errors(slope, w, 2.5e-12), Float64(stored("mggac_x", "open", "vtau")[10 + i] / exact[i] - 1))
        end
        return nothing
    end

    # The csk kinetic energies: d(1 - z·I)/dd at d = -z with I = (1 - e^(-1/zᵃ))^(1/a) as written.
    function csk(functional)
        function slope(z, a)
            E = exp(-1 / z^a)
            return (1 - E)^(1 / (a * one(z))) - (1 - E)^((1 - a) / (a * one(z))) * E / z^a
        end
        k = 4 * cbrt(6 * big(pi)^2)^2
        for (name, a, cp, cq, at) in (("csk4_k", 4, -40 / big(27), 20 / big(9), (("closed", 6), ("closed", 7), ("open", 5))), ("csk_loc4_k", 4, big"-0.275" - 5 / big(3), big"2.895", (("closed", 6), ("open", 5))), ("csk_loc1_k", 1, big"-0.275" - 5 / big(3), big"2.895", (("open", 6),))), (set, j) in at
            channels, args = point(set, j)
            exact = collect(xc_derivatives(functional(name), Val(1), args...).vlapl)
            for (i, (n, s, l, _)) in enumerate(channels)
                z = -(cp * s / (k * cbrt(n)^8) + cq * l / (k * cbrt(n)^5))
                r = stored(name, set, "vlapl")[set == "closed" ? j : 2j - 2 + i] / exact[i]
                println(name, " ", set, " ", j, " vlapl[", i, "] at z = ", round(Float64(z); sigdigits = 3), ": as written/exact ", Float64(slope(Float64(z), a) / slope(z, a)), ", reference/exact ", Float64(r))
            end
        end
        # csk4_k at closed 7, all outputs: the energy 2t(n)·(1 + 5p/3 + T), T = 1 - z·I, of two equal channels and its
        # derivatives, with the errors of T and its slope as written.
        channels, args = point("closed", 7)
        n, s, l, _ = channels[1]
        cp, cq = -40 / big(27), 20 / big(9)
        dp, dq = cp / (k * cbrt(n)^8), cq / (k * cbrt(n)^5)
        z = -(dp * s + dq * l)
        t = big(3) / 10 * cbrt(6 * big(pi)^2)^2 * cbrt(n)^5
        T(z) = 1 - z * (1 - exp(-1 / z^4))^(1 / (4 * one(z)))
        eT, es = T(Float64(z)) - T(z), slope(Float64(z), 4) - slope(z, 4)
        errors = (
            e = t * eT / n, vrho = 5 * t / (3n) * eT - t * es * (8 * dp * s + 5 * dq * l) / (3n),
            vsigma = t * es * dp / 2, vlapl = t * es * dq,
        )
        o = xc_derivatives(functional("csk4_k"), Val(1), args...)
        for key in keys(errors)
            exact = key === :e ? o.e / args[1] : o[key]
            println("csk4_k closed 7 ", key, ": as written ", Float64(exact + errors[key]), ", reference ", stored("csk4_k", "closed", string(key))[7], ", exact ", Float64(exact))
        end
        return nothing
    end

    # A value and its derivative, with erfcx' = 2x·erfcx - 2/√π and (eˣE₁)' = eˣE₁ - 1/x as printed: both cancel at large x.
    struct Dual{T}
        v::T
        d::T
    end
    Base.:+(a::Dual, b::Dual) = Dual(a.v + b.v, a.d + b.d)
    Base.:-(a::Dual, b::Dual) = Dual(a.v - b.v, a.d - b.d)
    Base.:*(a::Dual, b::Dual) = Dual(a.v * b.v, a.d * b.v + a.v * b.d)
    Base.:/(a::Dual, b::Dual) = Dual(a.v / b.v, (a.d * b.v - a.v * b.d) / (b.v * b.v))
    Base.:+(a::AbstractFloat, b::Dual) = Dual(a + b.v, b.d)
    Base.:*(a::AbstractFloat, b::Dual) = Dual(a * b.v, a * b.d)
    Base.:/(b::Dual, a::AbstractFloat) = Dual(b.v / a, b.d / a)
    power(a::Dual, k::Int) = k == 1 ? a : a * power(a, k - 1)
    root(a::Dual) = (r = sqrt(a.v); Dual(r, a.d / (2r)))
    logarithm(a::Dual) = Dual(log(a.v), a.d / a.v)
    scaled_erfc(a::Dual{T}) where {T} = (y = erfcx(a.v); Dual(y, a.d * (2 * a.v * y - 2 / sqrt(T(pi)))))
    scaled_e1(a::Dual) = (y = expint_e1x(a.v); Dual(y, a.d * (y - 1 / a.v)))

    # The enhancement factor of `math/gga/wpbeh_x.toml` and its derivative in ν, 0 < ν < 14, where s > 15 (constant S).
    function wpbe_factor(nu::T) where {T}
        c(x) = parse(T, x)
        rp, A, B, D = sqrt(T(pi)), c("1.0161144"), c("-0.37170836"), c("0.57786348")
        S = c("8.572844")
        hr = (c("0.00979681") + c("0.0410834") * S^2) / (1 + c("0.187440") * S^4 + c("0.00120824") * S^5 + c("0.0347188") * S^6)
        sH = S^4 * hr
        lam = D + sH
        CF = c("-0.077215461") * (1 + S^2 * (c("6.4753871") * S^2 * hr + c("0.47965830")))
        l72 = 16 * lam^3 * sqrt(lam)
        ga = rp * (15 * c("-0.051955731") + 6 * CF * lam + 4 * B * lam^2 + 8 * A * lam^3) / l72 - 3 * T(pi) / 4 * sqrt(A) * erfcx(3 * S^2 * sqrt(hr / A) / 2)
        EG = c("-0.051955731") - S^2 * (3 * T(pi) / 4 + ga) / (15 * rp * S^2 / l72)
        w = 4 * A / 9
        e = map(c, ("-1.128223946706117", "1.452736265762971", "-1.243162299390327", "0.971824836115601", "-0.568861079687373", "0.246880514820192", "-0.065032363850763", "0.008401793031216"))
        v = Dual(nu, one(T))
        x = v / root(lam + v * v)
        gauss = (B / (2lam)) * (one(T) + -one(T) * x) + (CF / (4lam^2)) * (T(2) + (T(-3) * x + power(x, 3))) + (EG / (8lam^3)) * (T(8) + (T(-15) * x + (T(10) * power(x, 3) + T(-3) * power(x, 5))))
        t = sH + c("1.455915450052607") * (v * v)
        g, p, r = v / root(t), v / root(D + t), (v * v) / w
        L1 = (T(pi) / (2 * sqrt(w))) * (v * scaled_erfc(root(t / w)))
        L2 = (T(1) / 2) * (r * scaled_e1(t / w))
        L3 = r * ((rp / 2) * g - L1)
        L4 = r * ((T(1) / 2) * power(g, 2) - L2)
        L5 = r * ((rp / 4) * power(g, 3) - L3)
        L6 = r * ((T(1) / 2) * power(g, 4) - L4)
        L7 = r * ((3 * rp / 8) * power(g, 5) - L5)
        L8 = r * (power(g, 6) - L6)
        large = e[1] * L1 + e[2] * L2 + e[3] * L3 + e[4] * L4 + e[5] * L5 + e[6] * L6 + e[7] * L7 + e[8] * L8
        q = (e[1] * rp / 2, e[2] / 2, e[3] * rp / 4, e[4] / 2, 3 * e[5] * rp / 8, e[6], 15 * e[7] * rp / 16, 3 * e[8])
        small = q[8] * p
        for i in 7:-1:1
            small = p * (q[i] + small)
        end
        core = (T(1) / 2) * (logarithm(t / (D + t)) + scaled_e1(t / w)) + small - large
        return (-(T(8) / 9)) * (A * core + gauss)
    end
    # The potential of lc_wpbe_xc, dE_x/dn_s of wpbeh_x at ω = 0.4 and that of pbe_c.
    function lc_wpbe(functional)
        channels, args = point("open", 6)
        exact = xc_derivatives(functional("lc_wpbe_xc"), Val(1), args[1], args[2]).vrho
        for (i, (n, _, _, _)) in enumerate(channels)
            nu = big"0.40" / cbrt(6 * big(pi)^2 * n)
            ex = -big(3) / 4 * cbrt(6 / big(pi)) * cbrt(n)
            short(x) = (F = wpbe_factor(x); ex * (4 * big(F.v) - big(x) * big(F.d)) / 3)
            rest = xc_derivatives(functional("pbe_c"), Val(1), args[1], args[2]).vrho[i]
            abs(short(nu) + rest - exact[i]) <= 1.0e-50 * abs(exact[i]) || error("the formula written out here is not that of the functional")
            report("lc_wpbe_xc open 6 vrho[$i]", range_of_errors(short, nu, 1.0e-10 * nu) .* Float64(short(nu) / exact[i]), Float64(stored("lc_wpbe_xc", "open", "vrho")[10 + i] / exact[i] - 1))
        end
        return nothing
    end

    # `functional` gives the functional of a name in 256 bits. The name is a value and the functional a type, so it is an argument.
    main(functional) = (becke_roussel(functional); mggac(functional); csk(functional); lc_wpbe(functional))

    @strict_policy (:typestable, :noboxing)

end

ReferenceRounding.main(name -> ReferenceRounding.math_functional(Val(Symbol(name)), BigFloat))
