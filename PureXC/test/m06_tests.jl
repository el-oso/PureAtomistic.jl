# Tests of the M06 functionals from the spec `docs/superpowers/specs/2026-12-05-purexc-m06.md` and the
# per-functional specs `mgga/mgga_x_m06_l.md` and `mgga/mgga_c_m06_l.md`. Restricted rows give
# (n, σ, τ); polarized rows give ((n_α, n_β), (σ_αα, σ_αβ, σ_ββ), (τ_α, τ_β)), and vector fields are
# tuples in the layout of `xc_derivatives`.
@testmodule M06Reference begin
    using PureXC
    using ForwardDiff

    # `mgga/mgga_x_m06_l.md` section 9, Libxc 7.0.0, Float64: restricted (n, σ, τ, (zk, vrho, vsigma,
    # vtau)).
    const X_RESTRICTED = (
        (1.0e-6, 1.0e-14, 2.0e-9, (-0.007930178888952375, -0.007965738720608328, -171400.80344423532, 0.5888564881554217)),
        (0.01, 0.001, 0.02, (-0.2521309493652404, 0.09979156757168631, -0.33589091068897653, -0.1039185771624822)),
        (1.0, 0.5, 3.0, (-0.7346032357988115, -1.2299883159767782, -0.005889474960234238, 0.05167399363840167)),
        (100.0, 1.0e4, 7000.0, (-3.341959888374017, -5.560127844007577, -1.285059089464891e-5, 0.009493784146406805)),
        (1.0, 0.0, 0.0, (-1.5764550682719491, -2.1019400910292654, -0.009636727390076932, 16.040046932480262)),
    )
    # Polarized: the point and (zk, vrho, vsigma, vtau).
    const X_POLARIZED = (
        (
            ((0.3, 0.1), (0.02, 0.005, 0.01), (0.5, 0.2)),
            (-0.5850496810592255, (-1.0698418857461272, -0.6493795574467093), (-0.02328672049867914, 0.0, -0.1039020803019261), (0.07384230451651154, 0.04902435512343022)),
        ),
        (
            ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (2.0, 1.0e-3)),
            (-1.017663619716415, (-1.4313942997152718, 0.1570034682258655), (-0.004512557043316385, 0.0, -53.298907715693815), (0.02380724340137658, -0.12181183643258411)),
        ),
    )

    # `hyb_mgga_x_m06_2x.md` section 9, Libxc 7.0.0, Float64: restricted rows (n, σ, τ, (zk, vrho, vsigma,
    # vtau)) and polarized rows.
    const X2_RESTRICTED = (
        (1.0e-6, 1.0e-14, 1.0e-8, (-0.010213243699076962, -0.002848036908769921, -149496.20216687402, -0.4069833579329215)),
        (0.01, 0.001, 0.05, (-0.2523737128684536, -0.08886272789383914, -0.32586925315436316, -0.01928845061074974)),
        (1.0, 0.5, 3.0, (-0.3442402326654205, -0.3248192516628192, -0.00195428419435387, -0.02631240259305391)),
        (100.0, 1.0e4, 1.0e4, (-1.652506979496377, -2.4166780563647903, -4.394037691713867e-6, 0.0012870429625244692)),
    )
    const X2_POLARIZED = (
        (
            ((0.3, 0.1), (0.02, 0.005, 0.01), (0.5, 0.2)),
            (-0.2570742161361159, (-0.2658188914129828, -0.2851985922586423), (-0.007306922370679586, 0.0, -0.03281573595305375), (-0.03519340665733918, 0.005255717230392686)),
        ),
        (
            ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (1.5, 0.001)),
            (-0.3307134785296624, (-0.33983718973116445, -0.020535466315445363), (-0.0011879441034657143, 0.0, -13.55731254047206), (-0.039935933142598815, -0.04477179133005052)),
        ),
    )

    reldiff(got::Real, want::Real) = iszero(want) ? (iszero(got) ? 0.0 : Inf) : abs(got - want) / abs(want)
    reldiff(got::Tuple, want::Tuple) = maximum(map(reldiff, got, want))
    total(ρ::Real) = ρ
    total(ρ::Tuple) = ρ[1] + ρ[2]
    flat(field) = field isa Tuple ? field : (field,)
    zeros_at(f, K, x...) = all(x -> all(iszero, flat(x)), values(xc_derivatives(f, Val(K), x...)))

    # Spec section 6 in BigFloat.
    const X_PARAMS = (
        a = parse.(BigFloat, ("0.3987756", "0.2548219", "0.3923994", "-2.103655", "-6.302147", "10.97615", "30.97273", "-23.18489", "-56.73480", "21.60364", "34.21814", "-9.049762")),
        d = parse.(BigFloat, ("0.6012244", "0.004748822", "-0.008635108", "-9.308062e-6", "4.482811e-5", "0")),
        αx = big"0.00186726", κ = big"0.804", μ = big"0.2195149727645171",
    )

    # Spec section 6, M06-2X column: no h term (d = 0, α_x = 0).
    const X2_PARAMS = (
        a = parse.(BigFloat, ("0.46", "-0.2206052", "-0.09431788", "2.164494", "-2.556466", "-14.22133", "15.55044", "35.98078", "-27.22754", "-39.24093", "15.22808", "15.22227")),
        d = zeros(BigFloat, 6),
        αx = big"0.0", κ = big"0.804", μ = big"0.2195149727645171",
    )

    # e_σ of (X1)–(X6) at a channel's (n, σ, τ), written from the spec independently of the package's
    # code: t = τ^LSDA/τ, w = (t − 1)/(t + 1), z = τ/n^(5/3)·2 − C_F, F_x with s² = x²/(4(6π²)^(2/3)),
    # f by explicit powers and h by explicit division by γ, γ², γ³.
    function spec_channel(n, σ, τ; p = X_PARAMS)
        CF = 3 * cbrt(6 * big(π)^2)^2 / 5
        tl = CF / 2 * n^(big(5) / 3)
        w = iszero(τ) ? one(n) : (tl / τ - 1) / (tl / τ + 1)
        x2 = σ / n^(big(8) / 3)
        z = 2 * τ / n^(big(5) / 3) - CF
        s2 = x2 / (4 * cbrt(6 * big(π)^2)^2)
        Fx = 1 + p.κ - p.κ / (1 + p.μ * s2 / p.κ)
        fw = sum(p.a[i + 1] * w^i for i in 0:11)
        γ = 1 + p.αx * (x2 + z)
        d = p.d
        h = d[1] / γ + (d[2] * x2 + d[3] * z) / γ^2 + (d[4] * x2^2 + d[5] * x2 * z + d[6] * z^2) / γ^3
        return -3 * cbrt(6 / big(π)) / 4 * n^(big(4) / 3) * (Fx * fw + h)
    end
    # (X6) at a restricted (n, σ, τ) or over the seven polarized inputs, no rule active.
    spec_e(v::AbstractVector; p = X_PARAMS) = length(v) == 3 ? 2 * spec_channel(v[1] / 2, v[2] / 4, v[3] / 2; p) :
        spec_channel(v[1], v[3], v[6]; p) + spec_channel(v[2], v[5], v[7]; p)

    function spec_outputs(x; p = X_PARAMS)
        v = big.(collect(Iterators.flatten(x)))
        e = u -> spec_e(u; p)
        return e(v), ForwardDiff.gradient(e, v), ForwardDiff.hessian(e, v)
    end
    const PAIRS3 = [(1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    const PAIRS7 = [
        (1, 1), (1, 2), (2, 2), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4), (2, 5), (1, 6), (1, 7), (2, 6), (2, 7),
        (3, 3), (3, 4), (3, 5), (4, 4), (4, 5), (5, 5), (3, 6), (3, 7), (4, 6), (4, 7), (5, 6), (5, 7), (6, 6), (6, 7), (7, 7),
    ]
    flat_outputs(r) = (
        r.e, collect(Iterators.flatten(map(flat, (r.vrho, r.vsigma, r.vtau)))),
        collect(Iterators.flatten(map(flat, (r.v2rho2, r.v2rhosigma, r.v2rhotau, r.v2sigma2, r.v2sigmatau, r.v2tau2)))),
    )
    function flat_spec(x; p = X_PARAMS)
        e, g, H = setprecision(() -> spec_outputs(x; p), BigFloat, 512)
        return e, g, [H[i, j] for (i, j) in (length(g) == 3 ? PAIRS3 : PAIRS7)]
    end

    # One channel's σ at the density nσ with reduced gradient s, and τ = τ^W + a·τ^LSDA, exact.
    channel_sigma(nσ, s) = big(s)^2 * 4 * cbrt(6 * big(π)^2)^2 * big(nσ)^(big(8) / 3)
    channel_tau(nσ, σσ, a) = big(σσ) / (8 * big(nσ)) + big(a) * 3 * cbrt(6 * big(π)^2)^2 / 10 * big(nσ)^(big(5) / 3)
    # The restricted totals of the same channel state at n/2: σ = 4σ_σ, τ = 2τ_σ.
    sigma_at(n, s) = 4 * channel_sigma(big(n) / 2, s)
    tau_at(n, σ, a) = 2 * channel_tau(big(n) / 2, big(σ) / 4, a)
    tau_lsda(n) = tau_at(n, 0, 1)

    # The points of the per-entry items, in the type T: restricted at the densities `ns`, the reduced
    # gradients s ∈ {0, 1e-3, 0.3, 1, 10, 100} and a ∈ {0, 0.01, 0.5, 1, 3, 1e4} (w from 1 to near −1),
    # and a capped point (τ = ½τ^W); polarized at the splits (n/2, n/2), (3n/4, n/4) and
    # (n(1 − 10⁻⁶), 10⁻⁶·n), each channel at the same s and a. A point outside the domain at the order
    # is left out.
    function sweep(build, T, K, check; ns = (2.5e-15, 1.0e-9, 1.0e-3, 1.0, 1.0e3))
        f = build(T)
        conv(x) = map(y -> y isa Tuple ? map(T, y) : T(y), x)
        fin(x) = all(y -> all(isfinite, flat(y)), x) && PureXC._inputs_ok(f, Val(K), x...)
        for n in ns, s in (0, 1.0e-3, 0.3, 1, 10, 100)
            for a in (0, 0.01, 0.5, 1, 3, 1.0e4)
                σ = sigma_at(n, s)
                x = conv((n, σ, tau_at(n, σ, a)))
                fin(x) && check(f, Val(K), x...)
                for fr in ((big(1) / 2, big(1) / 2), (big(3) / 4, big(1) / 4), (1 - big(1.0e-6), big(1.0e-6)))
                    na, nb = big(n) * fr[1], big(n) * fr[2]
                    sa, sb = channel_sigma(na, s), channel_sigma(nb, s)
                    y = conv(((na, nb), (sa, zero(sa), sb), (channel_tau(na, sa, a), channel_tau(nb, sb, a))))
                    y = (y[1], (y[2][1], sqrt(y[2][1]) * sqrt(y[2][3]) / 2, y[2][3]), y[3])
                    fin(y) && check(f, Val(K), y...)
                end
            end
            σ = sigma_at(n, s)
            x = conv((n, σ, tau_at(n, σ, 0) / 2))
            fin(x) && s > 0 && check(f, Val(K), x...)
        end
        return
    end

    # The skewed τ splits: polarized τ = (1e-20, 2), (2, 1e-20) and (τ_thr, 1e6·τ^LSDA(n_β)) at
    # (n_α, n_β) from just above n_thr to 1e3, each channel at s = 0.3.
    function skewed(build, T, K, check)
        f = build(T)
        ns = (1.0000001e-15, 1.0e-10, 1.0e-5, 1.0e-2, 1.0, 1.0e3)
        for na in ns, nb in ns
            sa, sb = channel_sigma(na, big"0.3"), channel_sigma(nb, big"0.3")
            for (ta, tb) in ((big(1.0e-20), big(2)), (big(2), big(1.0e-20)), (big(1.0e-20), 1.0e6 * channel_tau(nb, 0, 1)))
                x = map(y -> map(T, y), ((big(na), big(nb)), (sa, zero(sa), sb), (ta, tb)))
                all(y -> all(isfinite, y), x) && PureXC._inputs_ok(f, Val(K), x...) && check(f, Val(K), x...)
            end
        end
        return
    end

    # m06l_c (`mgga/mgga_c_m06_l.md`): its reference rows, the literal formula in BigFloat and the
    # points of its per-entry checks.
    const K_LSDA = 3 * cbrt(6 * π^2)^2 / 10
    # τ^LSDA of one channel n_σ, and of the restricted total n (τ = 2τ^LSDA(n/2)).
    tauls(n) = K_LSDA * n^(5 / 3)
    tauls_total(n) = 2 * tauls(n / 2)

    flatvalues(r) = collect(Float64, Iterators.flatten(map(v -> v isa Tuple ? v : (v,), values(r))))
    relmax(a, b) = maximum((x == y ? 0.0 : abs(x - y) / abs(y)) for (x, y) in zip(Iterators.flatten(a), Iterators.flatten(b)))

    # Rows of `mgga_c_m06_l.md` section 9: input and Libxc 7.0.0 zk, vrho, vsigma, vtau.
    const RESTRICTED_ROWS = (
        ((1.0e-6, 1.0e-14, 2.0e-9), (0.0007917336467485603, -0.01447150966653385, 325034.5887728359, 2.036264502132764)),
        ((0.01, 0.001, 0.02), (0.06223818140044646, -0.10771010138876058, 0.37579349752369157, 0.02398112558042378)),
        ((1.0, 0.5, 3.0), (-0.07562255537635956, 0.023336465856688304, 0.0006412276612202811, -0.021718854667445272)),
        ((100.0, 1.0e4, 7000.0), (-0.1265369672976607, 0.05486866145433439, -4.434341627354525e-6, -0.0016368635338744636)),
        ((1.0, 0.0, 0.0), (0.019743969796823697, 0.022186500267453762, -5.840858766468187e17, 584085.47620087)),
    )
    const POLARIZED_ROWS = (
        (
            ((0.3, 0.1), (0.02, 0.005, 0.01), (0.5, 0.2)),
            (-0.059690085902510355, 0.0356684855156035, -0.0705306726175301, -0.016407708504636798, 0.0, 0.3037610256413242, -0.02818093825585707, -0.04282397450210905),
        ),
        (
            ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (2.0, 1.0e-3)),
            (-0.0057892420657585765, 0.04917219639303761, 1.2517475344554005, -0.00473132599396905, 0.0, 386.4373237634281, -0.014339109822972802, -2.2912204157878726),
        ),
    )

    # The fully primal value of a (nested) dual number.
    prim(x::ForwardDiff.Dual) = prim(ForwardDiff.value(x))
    prim(x::Real) = x
    # A value move: x with its value set to v, every partial kept (rules 2–4).
    moved(x, v) = x + (v - prim(x))

    bigparam(s::String) = parse(BigFloat, s)
    bigparam(t::Tuple) = map(bigparam, t)
    # The parameters rounded to Float32, taken exactly.
    f32param(s::String) = big(Float32(parse(Float64, s)))
    f32param(t::Tuple) = map(f32param, t)

    # (c_σσ, c_αβ, d_σσ, d_αβ, γ_σσ, γ_αβ, α_σσ, α_αβ, c_D) of M06-L, spec section 6.
    const M06L_PARAMS = (
        ("0.5349466", "0.539662", "-31.61217", "51.49592", "-29.19613"),
        ("0.6042374", "177.6783", "-251.3252", "76.35173", "-12.55699"),
        ("0.4650534", "0.1617589", "0.1833657", "0.00046921", "-0.004990573", "0.0"),
        ("0.3957626", "-0.5614546", "0.01403963", "0.0009831442", "-0.003577176", "0.0"),
        "0.06", "0.0031", "0.00515088", "0.00304966", "1.0e-10",
    )
    # (n_thr, σ floor, τ_thr, ε_ζ) of section 7 in Float64 and in Float32.
    const THR64 = (1.0e-12, 1.0000000000000021e-16^2, 1.0e-20, 2.220446049250313e-16)
    const THR32 = (Float64(1.0f-12), Float64(1.0f-16^2), Float64(1.0f-20), Float64(eps(Float32)))

    # G(r_s) of PW92 and the three sets of `lda_c_pw_mod` (A, α₁, β₁…β₄).
    pw92G(rs, (A, α1, β1, β2, β3, β4)) =
        -2A * (1 + α1 * rs) * log(1 + 1 / (2A * (β1 * sqrt(rs) + β2 * rs + β3 * rs^(big(3) / 2) + β4 * rs^2)))
    pwsets() = (
        bigparam(("0.0310907", "0.2137", "7.5957", "3.5876", "1.6382", "0.49294")),
        bigparam(("0.01554535", "0.20548", "14.1189", "6.1977", "3.3662", "0.62517")),
        bigparam(("0.0168869", "0.11125", "10.357", "3.6231", "0.88026", "0.49671")),
    )
    rs_of(n) = cbrt(3 / (4 * big(π) * n))

    # (C1)–(C9) with the correlation rule 1–8, written from the M06 spec alone in the number type of
    # the inputs (BigFloat, or ForwardDiff duals of BigFloat); e_αβ^UEG as the plain difference of
    # (C8), so that it is evaluated in 512-bit BigFloat (`literal_derivatives`). `F = false` sets
    # F_σ ≡ 1; `thr` and `prm` as THR64 and M06L_PARAMS; `raise = false` leaves the channels unraised
    # (rule 2 restricted).
    function literal_energy(na, nb, saa, sbb, ta, tb; F = true, thr = THR64, prm = bigparam(M06L_PARAMS), raise = true)
        css, cab, dss, dab, γss, γab, αss, αab, cD = prm
        nthr, sfl, tthr, εζ = map(big, thr)
        prim(na) + prim(nb) < nthr && return zero(na + nb + saa + sbb + ta + tb)
        CF = 3 * cbrt(6 * big(π)^2)^2 / 5
        pw = pwsets()
        a = raise && prim(na) < nthr ? moved(na, nthr) : na
        b = raise && prim(nb) < nthr ? moved(nb, nthr) : nb
        function channel(n, s, τ)
            τ = prim(τ) < tthr ? moved(τ, tthr) : τ
            s = prim(s) < sfl ? moved(s, sfl) : s
            s = prim(s) > prim(8 * n * τ) ? moved(s, prim(8 * n * τ)) : s
            x2 = s / n^(big(8) / 3)
            t = τ / n^(big(5) / 3)
            q = (2t / cD)^2
            Fσ = F ? (prim(q) > 200 ? one(q) : 1 - exp(-q)) : one(q)
            return x2, 2t - CF, 1 - s / (8 * n * τ), Fσ, n * pw92G(rs_of(n), pw[2])
        end
        g(c, γ, y) = (u = γ * y / (1 + γ * y); sum(c[i] * u^(i - 1) for i in 1:5))
        h(α, d, y, z) = (γ = 1 + α * (y + z); d[1] / γ + (d[2] * y + d[3] * z) / γ^2 + (d[4] * y^2 + d[5] * y * z + d[6] * z^2) / γ^3)
        xa, za, Da, Fa, ea = channel(a, saa, ta)
        xb, zb, Db, Fb, eb = channel(b, sbb, tb)
        scra, scrb = prim(na) <= nthr, prim(nb) <= nthr
        n = a + b
        up, um = 2a / n, 2b / n
        ζ = (a - b) / n
        p43(u) = prim(u) < εζ ? εζ^(big(4) / 3) + 0 * u : u^(big(4) / 3)
        fz = (p43(up) + p43(um) - 2) / (cbrt(big(16)) - 2)
        fz20 = 4 / (9 * (cbrt(big(2)) - 1))
        rs = rs_of(n)
        G0, G1, αc = pw92G(rs, pw[1]), pw92G(rs, pw[2]), -pw92G(rs, pw[3])
        εc = G0 + αc * fz / fz20 * (up * um * (1 + ζ^2)) + (G1 - G0) * fz * ζ^4
        E = n * εc - (scra ? 0 : ea) - (scrb ? 0 : eb)
        e = E * (g(cab, γab, xa + xb) + h(αab, dab, xa + xb, za + zb))
        scra || (e += ea * (g(css, γss, xa) * Fa + h(αss, dss, xa, za)) * Da)
        scrb || (e += eb * (g(css, γss, xb) * Fb + h(αss, dss, xb, zb)) * Db)
        return e * ((prim(na) + prim(nb)) / prim(n))
    end

    # Restricted: the floors and the cap on the totals, then the polarized formula at n_σ = n/2,
    # σ_σσ = σ/4, τ_σ = τ/2 (whose own floors then act only where the totals' did, as the same move),
    # screening at n/2 ≤ n_thr and no channel raised (rule 2).
    function literal_restricted(n, σ, τ; thr = THR64, kw...)
        nthr, sfl, tthr = map(big, thr[1:3])
        τ = prim(τ) < tthr ? moved(τ, tthr) : τ
        σ = prim(σ) < sfl ? moved(σ, sfl) : σ
        σ = prim(σ) > prim(8 * n * τ) ? moved(σ, prim(8 * n * τ)) : σ
        prim(n) < nthr && return zero(n + σ + τ)
        return literal_energy(n / 2, n / 2, σ / 4, σ / 4, τ / 2, τ / 2; kw..., thr = (thr[1], thr[2] / 4, thr[3] / 2, thr[4]), raise = false)
    end

    # Value, gradient and Hessian of the literal energy in 512-bit BigFloat by nested ForwardDiff,
    # in the output layout of `xc_derivatives` at order 2.
    function literal_derivatives(x; kw...)
        return setprecision(BigFloat, 512) do
            if x[1] isa Tuple
                v = BigFloat[x[1][1], x[1][2], x[2][1], x[2][3], x[3][1], x[3][2]]
                fn(y) = literal_energy(y...; kw...)
                e, gr, H = fn(v), ForwardDiff.gradient(fn, v), ForwardDiff.hessian(fn, v)
                # The seven inputs of the output layout from (ρα, ρβ, σαα, σββ, τα, τβ); σαβ entries 0.
                ix = (1, 2, 3, 0, 4, 5, 6)
                d1(i) = iszero(ix[i]) ? big(0) : gr[ix[i]]
                d2(i, j) = iszero(ix[i]) || iszero(ix[j]) ? big(0) : H[ix[i], ix[j]]
                pr(gi, gj) = gi === gj ? [(gi[p], gi[q]) for p in eachindex(gi) for q in p:length(gi)] : [(p, q) for p in gi for q in gj]
                G = ((1, 2), (3, 4, 5), (6, 7))
                second = [d2(p, q) for (A, B) in ((1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)) for (p, q) in pr(G[A], G[B])]
                vcat([e], [d1(i) for i in 1:7], second)
            else
                v = BigFloat[x...]
                fr(y) = literal_restricted(y...; kw...)
                e, gr, H = fr(v), ForwardDiff.gradient(fr, v), ForwardDiff.hessian(fr, v)
                vcat([e], gr, [H[1, 1], H[1, 2], H[1, 3], H[2, 2], H[2, 3], H[3, 3]])
            end
        end
    end

    # Every entry of `xc_derivatives` at order 2 within `tol` relative of the literal derivatives;
    # an exactly zero literal entry must be exactly zero.
    function literal_ok(f, x; tol = 1.0e-6, kw...)
        got = flatvalues(xc_derivatives(f, Val(2), x...))
        want = literal_derivatives(x; kw...)
        ok = true
        for (i, (g, w)) in enumerate(zip(got, want))
            good = iszero(w) ? iszero(g) : abs(big(g) - w) <= tol * abs(w)
            good || (println("m06l_c literal entry ", i, " at ", x, ": ", g, " vs ", Float64(w)); ok = false)
        end
        return ok
    end

    inT(x, T) = map(a -> a isa Tuple ? T.(a) : T(a), x)

    # The points of the per-entry items: the rows, the rule points (restricted screening step,
    # polarized screening and its step, the floors, the cap), the F_σ and (A3) points, both sides of
    # the share where the array layer switches form, rule 6, an empty channel, and a restricted
    # spread of n, x² and τ.
    function points()
        pts = Any[first(r) for r in RESTRICTED_ROWS]
        append!(pts, [first(r) for r in POLARIZED_ROWS])
        for n in (1.0e-12, 2.0e-12, 2.001e-12)
            push!(pts, (n, 0.0, tauls_total(n)))
        end
        push!(pts, ((5.0e-13, 5.0e-13), (0.0, 0.0, 0.0), (0.0, 0.0)))
        for nb in (1.0e-12, 1.0000001e-12)
            push!(pts, ((0.01, nb), (1.0e-3, 0.0, 0.0), (0.05, 0.0)))
        end
        push!(pts, (3.0e-12, 0.0, tauls_total(3.0e-12)), (1.0e-11, 0.0, 0.0), (0.1, 0.1, 0.05), (1.0, 0.5, 0.0625))
        for τb in (1.0e-10, 5.0e-11, 1.0e-12)
            push!(pts, ((0.3, 1.0), (0.02, 0.0, 0.0), (0.5, τb)))
        end
        for (na, nb) in ((0.01, 1.0e-6), (1.0, 1.0e-8), (100.0, 1.0e-11), (1.0, 0.0078), (1.0, 0.0079))
            push!(pts, ((na, nb), (0.3 * na^(8 / 3), 0.0, 0.3 * nb^(8 / 3)), (2 * tauls(na), 2 * tauls(nb))))
        end
        push!(pts, ((2.0e4, 2.0e-12), (1.0e3, 0.0, 0.0), (3.0e4, tauls(2.0e-12))))
        push!(pts, ((1.0, 0.0), (0.5, 0.0, 0.0), (2.0, 0.0)), ((1000.0, 1.0e-12), (100.0, 0.0, 0.0), (500.0, 0.0)))
        for n in (1.0e-9, 1.0e-3, 1.0, 1.0e3), x2 in (0.0, 1.0, 30.0), a in (0.0, 1.0, 5.0)
            σ = x2 * 4 * (n / 2)^(8 / 3)
            push!(pts, (n, σ, σ / (8n) + a * tauls_total(n)))
        end
        return pts
    end

    # Every entry within 1e-6 of its exact value in Float64 and within its bound in Float32.
    function check_entries(PE, ks)
        ok = true
        for K in ks, T in (Float64, Float32), x in points()
            good = PE.with_exact_cache(() -> PE.entries_ok(m06l_c(T), Val(K), inT(x, T)...))
            good || println("m06l_c{", T, "} K = ", K, " at ", x)
            ok &= good
        end
        return ok
    end
end

# Oracle: the spec's Libxc 7.0.0 reference rows of `m06l_x`, restricted and polarized, orders 0 and 1.
# Tolerance (a): 1e-6 relative; the spec measured (X1)–(X6) in BigFloat against these rows at
# ≤ 2.2e-12 over orders 0–2. vsigma_αβ is an exact zero. Order 2 at the same rows is compared with
# the spec formula ("m06l_x in BigFloat equals the spec formula").
@testitem "reference values of m06l_x" setup = [M06Reference] begin
    using .M06Reference: X_RESTRICTED, X_POLARIZED, reldiff, total
    f = m06l_x()
    for (n, σ, τ, w) in X_RESTRICTED, K in 0:2
        r = xc_derivatives(f, Val(K), n, σ, τ)
        @test reldiff(r.e / n, w[1]) <= 1.0e-6
        K >= 1 && @test reldiff((r.vrho, r.vsigma, r.vtau), w[2:4]) <= 1.0e-6
    end
    for (x, w) in X_POLARIZED, K in 0:2
        r = xc_derivatives(f, Val(K), x...)
        @test reldiff(r.e / total(x[1]), w[1]) <= 1.0e-6
        K >= 1 && @test all(reldiff.((r.vrho, r.vsigma, r.vtau), w[2:4]) .<= 1.0e-6)
        K >= 1 && @test r.vsigma[2] === 0.0
    end
end

# The code in BigFloat against (X1)–(X6) written independently from the spec (`spec_outputs`, nested
# ForwardDiff) at 512 bits, orders 0 to 2, at the section-9 rows above the floors and at points with
# w near ±1. Bound (b): 64·2^-256 relative to the largest entry of each order. In Float64 every entry
# within 1e-6 relative of the spec formula, (a); an entry that (X6) makes exactly zero is `== 0`.
@testitem "m06l_x in BigFloat equals the spec formula" setup = [M06Reference] begin
    using .M06Reference: X_RESTRICTED, X_POLARIZED, flat_outputs, flat_spec, sigma_at, tau_at
    σ1 = Float64(sigma_at(1, 0.3))
    pts = Any[[(r[1], r[2], r[3]) for r in X_RESTRICTED[1:4]]; [p[1] for p in X_POLARIZED]]
    push!(pts, (1.0, σ1, Float64(tau_at(1, σ1, 1.0e-3))), (1.0, σ1, Float64(tau_at(1, σ1, 1.0e4))))
    scaled(a, b) = Float64(maximum(abs.(big.(a isa Real ? [a] : a) .- b)) / maximum(abs, b))
    for x in pts
        want = flat_spec(x)
        bx = map(y -> y isa Tuple ? big.(y) : big(y), x)
        r = setprecision(() -> xc_derivatives(m06l_x(BigFloat), Val(2), bx...), BigFloat, 256)
        @test all(map((a, b) -> scaled(a, b isa Real ? [b] : b), flat_outputs(r), want) .<= 64 * ldexp(1.0, -256))
        got = flat_outputs(xc_derivatives(m06l_x(), Val(2), x...))
        for (a, b) in zip(got, want), (u, v) in zip(a isa Real ? (a,) : a, b isa Real ? (b,) : b)
            @test iszero(v) ? iszero(u) : abs(big(u) - v) <= 1.0e-6 * abs(v)
        end
    end
end

# Spec section 6: the parameters are the decimals rounded once to the type (BigFloat: to 256 bits);
# the derived constants of the kernels are their 256-bit values rounded once.
@testitem "m06l_x constants" setup = [M06Reference] begin
    using .M06Reference: X_PARAMS
    for T in (Float64, Float32)
        f = m06l_x(T)
        @test f.a === map(T, Float64.(X_PARAMS.a))
        @test f.d === map(T, Float64.(X_PARAMS.d))
        @test (f.αx, f.κ, f.μ, f.exx) === map(T, (0.00186726, 0.804, 0.2195149727645171, 0.0))
        @test f.tau_threshold === T(1.0e-20)
    end
    b = m06l_x(BigFloat)
    @test b.a == X_PARAMS.a && b.d == X_PARAMS.d && (b.αx, b.κ, b.μ) == (X_PARAMS.αx, X_PARAMS.κ, X_PARAMS.μ)
    @test iszero(exx_fraction(m06l_x())) && exx_fraction(m06l_x(Float32)) === 0.0f0
    # The uniform-gas constraint a₀ + d₀ = 1 holds in the decimals.
    @test b.a[1] + b.d[1] == 1
end

# Per entry (`PerEntry.entries_ok`: 1e-6 relative in Float64; `float32_bound` in Float32, (b)) over
# the points of `sweep` and of the skewed τ splits, orders 0 to 3.
@testitem "m06l_x per entry at orders 0 to 3" setup = [M06Reference, PerEntry] begin
    using .M06Reference: sweep, skewed
    for T in (Float64, Float32), K in 0:3
        sweep(m06l_x, T, K, (x...) -> (@test PerEntry.entries_ok(x...)))
        skewed(m06l_x, T, K, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

# The same at order 4. Run only with PUREXC_SWEEP=1.
@testitem "m06l_x per entry at order 4" tags = [:sweep] setup = [M06Reference, PerEntry] begin
    for T in (Float64, Float32)
        M06Reference.sweep(m06l_x, T, 4, (x...) -> (@test PerEntry.entries_ok(x...)))
        M06Reference.skewed(m06l_x, T, 4, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

# ∂e/∂d₂ with d₂ a Taylor variable; oracle the same functional in BigFloat with the same
# Taylor{BigFloat} parameter, (b): the coefficient within 100 eps of its own value and the value
# within 8κ eps, κ the condition of e through f(w) (`PerEntry.m06_x_ratio`); restricted and polarized.
@testitem "m06l_x parameter gradient" setup = [PerEntry] begin
    using PureTaylor
    using .PerEntry: m06_x_ratio, exact_spec
    function build(v)
        d = m06l_x(PureTaylor.value(v) isa BigFloat ? BigFloat : Float64)
        return PureXC.M06Exchange{typeof(v)}(d.a, Base.setindex(d.d, v, 3), d.αx, d.κ, d.μ, d.exx, d.thresholds, d.tau_threshold)
    end
    p = m06l_x().d[3]
    f = build(variable(Val(1), Val(1), Val(1), p))
    fb = build(variable(Val(1), Val(1), Val(1), big(p)))
    for x in ((0.01, 1.0e-3, 0.02), (1.0, 0.5, 3.0), ((0.3, 0.1), (0.02, 0.005, 0.01), (0.5, 0.2)))
        e = energy_density(f, x...)
        eb = energy_density(fb, map(y -> y isa Tuple ? big.(y) : big(y), x)...)
        @test e isa Taylor
        d, db = PureTaylor.coefficient(e, (1,)), PureTaylor.coefficient(eb, (1,))
        @test !iszero(db) && abs(d - db) <= 100 * eps() * abs(db)
        @test abs(PureTaylor.value(e) - PureTaylor.value(eb)) <= 8 * m06_x_ratio(exact_spec(m06l_x()), x...) * eps() * abs(PureTaylor.value(eb))
    end
    @test_throws "xc: xc_derivatives needs a functional whose number type is not a Taylor" xc_derivatives(f, Val(1), 0.3, 0.1, 0.2)
end

@testitem "m06l_x result types" begin
    x = ((0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0), (0.1f0, 0.05f0))
    r = @inferred xc_derivatives(m06l_x(Float32), Val(3), x...)
    @test r.e isa Float32 && all(v -> v isa Tuple{Vararg{Float32}}, values(r)[2:end])
    @test (@inferred xc_derivatives(m06l_x(Float32), Val(1), 0.3f0, 0.02f0, 0.1f0)).vtau isa Float32
    @test (@inferred xc_derivatives(m06l_x(Float32), Val(2), 0.3f0, 0.02f0, 0.1f0)).v2tau2 isa Float32
    @test (@inferred xc_derivatives(m06l_x(), Val(2), 0.3f0, 0.02f0, 0.1f0)).v2tau2 isa Float64
    @test (@inferred energy_density(m06l_x(Float32), 0.3f0, 0.02f0, 0.1f0)) isa Float32
    @test (@inferred xc_derivatives(m06l_x(BigFloat), Val(2), 0.3, 0.02, 0.1)).v2tau2 isa BigFloat
    @test family(m06l_x()) === :mgga && kind(m06l_x()) === :exchange
end

@testitem "m06l_x widens to its default" begin
    f = m06l_x(Float32)
    w = PureXC._widened(f, Float64)
    d = m06l_x()
    @test (w.a, w.d, w.αx, w.κ, w.μ, w.exx) === (d.a, d.d, d.αx, d.κ, d.μ, d.exx)
    @test w.thresholds == PureXC._thresholds_in(Float64, f.thresholds)
    @test w.tau_threshold === Float64(1.0f-20)
    g = PureXC.M06Exchange{Float32}(f.a, f.d, f.αx, 0.9f0, f.μ, f.exx, f.thresholds, f.tau_threshold)
    @test PureXC._widened(g, Float64).κ == Float64(0.9f0)
end

# The Libxc 7.0.0 reference rows of `m062x_x` (`hyb_mgga_x_m06_2x.md` section 9), orders 0 to 2, (a)
# 1e-6 relative; the spec measured (E1)–(E5) in BigFloat against them at ≤ 4.8e-11. vsigma_αβ is an
# exact zero.
@testitem "reference values of m062x_x" setup = [M06Reference] begin
    using .M06Reference: X2_RESTRICTED, X2_POLARIZED, reldiff, total
    f = m062x_x()
    for (n, σ, τ, w) in X2_RESTRICTED, K in 0:2
        r = xc_derivatives(f, Val(K), n, σ, τ)
        @test reldiff(r.e / n, w[1]) <= 1.0e-6
        K >= 1 && @test reldiff((r.vrho, r.vsigma, r.vtau), w[2:4]) <= 1.0e-6
    end
    for (x, w) in X2_POLARIZED, K in 0:2
        r = xc_derivatives(f, Val(K), x...)
        @test reldiff(r.e / total(x[1]), w[1]) <= 1.0e-6
        K >= 1 && @test all(reldiff.((r.vrho, r.vsigma, r.vtau), w[2:4]) .<= 1.0e-6)
        K >= 1 && @test r.vsigma[2] === 0.0
    end
end

# The code in BigFloat against (E1)–(E5) written independently from the spec at 512 bits, orders 0 to
# 2, at the section-9 rows and at points with w near ±1: bound (b) 64·2^-256 relative to the largest
# entry of each order; in Float64 every entry within 1e-6 relative of the spec formula, (a).
@testitem "m062x_x in BigFloat equals the spec formula" setup = [M06Reference] begin
    using .M06Reference: X2_RESTRICTED, X2_POLARIZED, X2_PARAMS, flat_outputs, flat_spec, sigma_at, tau_at
    σ1 = Float64(sigma_at(1, 0.3))
    pts = Any[[(r[1], r[2], r[3]) for r in X2_RESTRICTED]; [p[1] for p in X2_POLARIZED]]
    push!(pts, (1.0, σ1, Float64(tau_at(1, σ1, 1.0e-3))), (1.0, σ1, Float64(tau_at(1, σ1, 1.0e4))))
    scaled(a, b) = Float64(maximum(abs.(big.(a isa Real ? [a] : a) .- b)) / maximum(abs, b))
    for x in pts
        want = flat_spec(x; p = X2_PARAMS)
        bx = map(y -> y isa Tuple ? big.(y) : big(y), x)
        r = setprecision(() -> xc_derivatives(m062x_x(BigFloat), Val(2), bx...), BigFloat, 256)
        @test all(map((a, b) -> scaled(a, b isa Real ? [b] : b), flat_outputs(r), want) .<= 64 * ldexp(1.0, -256))
        got = flat_outputs(xc_derivatives(m062x_x(), Val(2), x...))
        for (a, b) in zip(got, want), (u, v) in zip(a isa Real ? (a,) : a, b isa Real ? (b,) : b)
            @test iszero(v) ? iszero(u) : abs(big(u) - v) <= 1.0e-6 * abs(v)
        end
    end
end

# Spec section 5: the parameters are the decimals rounded once to the type (BigFloat: to 256 bits);
# no h term, and the exact-exchange fraction 0.54 is data of the functional.
@testitem "m062x_x constants" setup = [M06Reference] begin
    using .M06Reference: X2_PARAMS
    for T in (Float64, Float32)
        f = m062x_x(T)
        @test f.a === map(T, Float64.(X2_PARAMS.a))
        @test isnothing(f.d)
        @test (f.αx, f.κ, f.μ, f.exx) === map(T, (0.0, 0.804, 0.2195149727645171, 0.54))
        @test f.tau_threshold === T(1.0e-20)
        @test exx_fraction(f) === T(0.54)
    end
    b = m062x_x(BigFloat)
    @test b.a == X2_PARAMS.a && isnothing(b.d) && (b.κ, b.μ, b.exx) == (X2_PARAMS.κ, X2_PARAMS.μ, big"0.54")
    @test exx_fraction(m062x_x()) == 0.54
    # a₀ + X = 1 holds in the decimals; Σ aᵢ = f(1) and f(−1) of the spec.
    @test b.a[1] + b.exx == 1
    @test isapprox(sum(b.a), big"1.04487492"; rtol = 1.0e-70) && isapprox(sum(i -> (-1)^(i - 1) * b.a[i], 1:12), big"1.67551732"; rtol = 1.0e-70)
end

@testitem "m062x_x per entry at orders 0 to 3" setup = [M06Reference, PerEntry] begin
    using .M06Reference: sweep, skewed
    for T in (Float64, Float32), K in 0:3
        sweep(m062x_x, T, K, (x...) -> (@test PerEntry.entries_ok(x...)))
        skewed(m062x_x, T, K, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

@testitem "m062x_x per entry at order 4" tags = [:sweep] setup = [M06Reference, PerEntry] begin
    for T in (Float64, Float32)
        M06Reference.sweep(m062x_x, T, 4, (x...) -> (@test PerEntry.entries_ok(x...)))
        M06Reference.skewed(m062x_x, T, 4, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

# ∂e/∂a₃ with a₃ a Taylor variable; oracle the same functional in BigFloat with the same
# Taylor{BigFloat} parameter, (b), as for `m06l_x`.
@testitem "m062x_x parameter gradient" setup = [PerEntry] begin
    using PureTaylor
    using .PerEntry: m06_x_ratio, exact_spec
    function build(v)
        d = m062x_x(PureTaylor.value(v) isa BigFloat ? BigFloat : Float64)
        return PureXC.M06Exchange{typeof(v)}(Base.setindex(d.a, v, 4), d.d, d.αx, d.κ, d.μ, d.exx, d.thresholds, d.tau_threshold)
    end
    p = m062x_x().a[4]
    f = build(variable(Val(1), Val(1), Val(1), p))
    fb = build(variable(Val(1), Val(1), Val(1), big(p)))
    for x in ((0.01, 1.0e-3, 0.05), (1.0, 0.5, 3.0), ((0.3, 0.1), (0.02, 0.005, 0.01), (0.5, 0.2)))
        e = energy_density(f, x...)
        eb = energy_density(fb, map(y -> y isa Tuple ? big.(y) : big(y), x)...)
        @test e isa Taylor
        d, db = PureTaylor.coefficient(e, (1,)), PureTaylor.coefficient(eb, (1,))
        @test !iszero(db) && abs(d - db) <= 100 * eps() * abs(db)
        @test abs(PureTaylor.value(e) - PureTaylor.value(eb)) <= 8 * m06_x_ratio(exact_spec(m062x_x()), x...) * eps() * abs(PureTaylor.value(eb))
    end
end

@testitem "m062x_x result types" begin
    x = ((0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0), (0.1f0, 0.05f0))
    r = @inferred xc_derivatives(m062x_x(Float32), Val(3), x...)
    @test r.e isa Float32 && all(v -> v isa Tuple{Vararg{Float32}}, values(r)[2:end])
    @test (@inferred xc_derivatives(m062x_x(Float32), Val(1), 0.3f0, 0.02f0, 0.1f0)).vtau isa Float32
    @test (@inferred xc_derivatives(m062x_x(), Val(2), 0.3f0, 0.02f0, 0.1f0)).v2tau2 isa Float64
    @test (@inferred energy_density(m062x_x(Float32), 0.3f0, 0.02f0, 0.1f0)) isa Float32
    @test (@inferred xc_derivatives(m062x_x(BigFloat), Val(2), 0.3, 0.02, 0.1)).v2tau2 isa BigFloat
    @test family(m062x_x()) === :mgga && kind(m062x_x()) === :exchange
end

# A widened `m062x_x` is `m062x_x` in the wider type (not `m06l_x`), and keeps a changed parameter.
@testitem "m062x_x widens to its default" begin
    f = m062x_x(Float32)
    w = PureXC._widened(f, Float64)
    d = m062x_x()
    @test (w.a, w.d, w.αx, w.κ, w.μ, w.exx) === (d.a, d.d, d.αx, d.κ, d.μ, d.exx)
    @test w.thresholds == PureXC._thresholds_in(Float64, f.thresholds)
    g = PureXC.M06Exchange{Float32}(f.a, f.d, f.αx, f.κ, f.μ, 0.3f0, f.thresholds, f.tau_threshold)
    @test PureXC._widened(g, Float64).exx == Float64(0.3f0)
end

# The array layer for the M06 functionals: the meta-GGA inputs of `MGGAArrays` with points at the
# density thresholds (a zero density, a density at n_thr, an empty β channel).
@testmodule M06Arrays begin
    using PureXC
    using ..MGGAArrays: MGGAArrays
    functionals(T) = (m06l_x(T), XC(((1, m06l_x(T)), (0.5, m06l_x(T)))), m062x_x(T))
    function inputs(::Type{T}, n; polarized) where {T}
        x = MGGAArrays.inputs(T, n; polarized)
        n >= 5 || return x
        ρ, σ, τ = x
        if polarized
            ρ[:, 3] .= 0
            ρ[:, 4] .= T(4.0e-16)
            ρ[2, 5] = 0
            σ[2:3, 5] .= 0
            τ[2, 5] = 0
        else
            ρ[3] = 0
            ρ[4] = T(1.0e-15)
        end
        return ρ, σ, τ
    end
end

# The array call equals the point calls (==), restricted and polarized, at ordinary points, a capped
# point, τ at the floor and a channel at n_thr.
@testitem "m06l_x array call equals the point calls" setup = [M06Reference] begin
    for T in (Float64, Float32), K in 0:3
        f = m06l_x(T)
        ρ = T[0.3, 0.01, 1.0, 1.0e-3, 0.1, 1.0e-3, 1.0, 2.0e-15]
        σ = T[0.02, 1.0e-3, 1.0e4, 1.0e-30, 0.1, 0.0, 0.5, 0.0]
        τ = T[0.1, 0.05, 50.0, 0.0, 0.05, 5.0, 3.0, 1.0e-10]
        out = xc_outputs(f, Val(K), ρ, σ, τ)
        xc_evaluate!(out, f, Val(K), ρ, σ, τ)
        for j in eachindex(ρ)
            r = xc_derivatives(f, Val(K), ρ[j], σ[j], τ[j])
            @test all(name -> out[name][1, j] === getfield(r, name), keys(r))
        end
        ρp = T[0.3 1.0 0.1; 0.1 1.0e-6 1.0e-15]
        σp = T[0.02 1.0e4 1.0e-3; 0.005 0 0; 0.01 0 1.0e-3]
        τp = T[0.1 50.0 0.00125; 0.05 0.0 1.0]
        outp = xc_outputs(f, Val(K), ρp, σp, τp)
        xc_evaluate!(outp, f, Val(K), ρp, σp, τp)
        for j in axes(ρp, 2)
            r = xc_derivatives(f, Val(K), (ρp[1, j], ρp[2, j]), (σp[1, j], σp[2, j], σp[3, j]), (τp[1, j], τp[2, j]))
            @test all(name -> Tuple(outp[name][:, j]) === M06Reference.flat(getfield(r, name)), keys(r))
        end
    end
end

# Equal to the point calls (==) with Array, strided view, OffsetArray and reshaped inputs and
# outputs, both spins, orders 0 to 3, over several blocks of points (209); the output axes follow
# the inputs.
@testitem "m06l_x array layer equals the point calls" setup = [MGGAFixtures, MGGAArrays, M06Arrays] begin
    using OffsetArrays
    using .MGGAArrays: agrees
    using .M06Arrays: functionals, inputs
    for T in (Float64, Float32), polarized in (false, true), f in functionals(T), K in 0:3
        x = inputs(T, 30; polarized)
        k = Val(K)
        out = xc_outputs(f, k, x...)
        @test xc_evaluate!(out, f, k, x...) === out
        @test agrees(out, f, k, x...)
        sv(a) = view(ndims(a) == 2 ? hcat(a, a) : vcat(a, a), ntuple(d -> d == ndims(a) ? (1:2:60) : Colon(), ndims(a))...)
        xv = map(sv, x)
        outv = map(sv, xc_outputs(f, k, xv...))
        xc_evaluate!(outv, f, k, xv...)
        @test agrees(outv, f, k, xv...)
        xo = map(a -> ndims(a) == 1 ? OffsetArray(a, 6) : OffsetArray(a, -1, 6), x)
        outo = map(a -> OffsetArray(a, 3, 6), xc_outputs(f, k, x...))
        xc_evaluate!(outo, f, k, xo...)
        @test all(n -> parent(outo[n]) == out[n], keys(out))
        @test all(a -> axes(a, 2) == axes(xo[1], ndims(xo[1])), values(xc_outputs(f, k, xo...)))
        rs(a) = reshape(view(vec(copy(a)), :), size(a))
        xr = map(rs, x)
        outr = map(rs, xc_outputs(f, k, x...))
        xc_evaluate!(outr, f, k, xr...)
        @test all(n -> outr[n] == out[n], keys(out))
        y = inputs(T, 209; polarized)
        @test agrees(xc_evaluate!(xc_outputs(f, k, y...), f, k, y...), f, k, y...)
    end
end

# An XC of m06l_x terms equals its weighted terms: each term evaluated in the evaluation type of the
# XC and the sum rounded once to the result type (exact: 1·a and 0.5·b are exact, then one rounding
# of the sum and one to T).
@testitem "m06l_x in an XC" setup = [MGGAFixtures, MGGAArrays, M06Arrays] begin
    using .M06Arrays: inputs
    @test family(XC(((1, m06l_x()),))) === :mgga
    @test iszero(exx_fraction(XC(((1, m06l_x()),))))
    for T in (Float64, Float32), polarized in (false, true), K in 0:2
        a = m06l_x(T)
        f = XC(((1, a), (0.5, a)))
        S = PureXC._evaluation_type(f, T, Val(K))
        ae = PureXC._functional_in(a, T, S)
        y = inputs(T, 20; polarized)
        out = xc_evaluate!(xc_outputs(f, Val(K), y...), f, Val(K), y...)
        oa = xc_evaluate!(xc_outputs(ae, Val(K), y...), ae, Val(K), y...)
        @test all(n -> out[n] == T.(oa[n] .+ S(0.5) .* oa[n]), keys(out))
    end
end

# The array call of m06l_c and m062x_c equals the point calls (==), restricted and polarized, at ordinary points,
# a capped point, τ at the floor, a channel at n_thr and points that take (A3) (2n_min/n below
# 1/64), where the array layer evaluates the point again in its raised pass.
@testitem "m06l_c array call equals the point calls" setup = [M06Reference] begin
    for T in (Float64, Float32), build in (m06l_c, m062x_c), K in 0:3
        f = build(T)
        ρ = T[0.3, 0.01, 1.0, 1.0e-3, 0.1, 1.0e-3, 1.0, 2.0e-15]
        σ = T[0.02, 1.0e-3, 1.0e4, 1.0e-30, 0.1, 0.0, 0.5, 0.0]
        τ = T[0.1, 0.05, 50.0, 0.0, 0.05, 5.0, 3.0, 1.0e-10]
        out = xc_outputs(f, Val(K), ρ, σ, τ)
        xc_evaluate!(out, f, Val(K), ρ, σ, τ)
        for j in eachindex(ρ)
            r = xc_derivatives(f, Val(K), ρ[j], σ[j], τ[j])
            @test all(name -> out[name][1, j] === getfield(r, name), keys(r))
        end
        ρp = T[0.3 1.0 0.1 0.3 1.0e-15; 0.1 1.0e-6 1.0e-15 1.0e-4 0.2]
        σp = T[0.02 1.0e4 1.0e-3 0.02 0; 0.005 0 0 1.0e-5 0; 0.01 0 1.0e-3 1.0e-6 0.01]
        τp = T[0.1 50.0 0.00125 0.1 0; 0.05 0.0 1.0 1.0e-3 0.1]
        outp = xc_outputs(f, Val(K), ρp, σp, τp)
        xc_evaluate!(outp, f, Val(K), ρp, σp, τp)
        for j in axes(ρp, 2)
            r = xc_derivatives(f, Val(K), (ρp[1, j], ρp[2, j]), (σp[1, j], σp[2, j], σp[3, j]), (τp[1, j], τp[2, j]))
            @test all(name -> Tuple(outp[name][:, j]) === M06Reference.flat(getfield(r, name)), keys(r))
        end
    end
end

# The m06l_c and m062x_c array layer equals the point calls (==) with Array, strided view, OffsetArray and
# reshaped inputs and outputs, both spins, orders 0 to 3 (an XC of it, orders 0 to 2), over several
# blocks of points (209); the output axes follow the inputs.
@testitem "m06l_c array layer equals the point calls" setup = [MGGAFixtures, MGGAArrays, M06Arrays] begin
    using OffsetArrays
    using .MGGAArrays: agrees
    using .M06Arrays: inputs
    for T in (Float64, Float32), polarized in (false, true), f in (m06l_c(T), m062x_c(T), XC(((1, m06l_c(T)), (0.5, m062x_c(T))))), K in 0:(f isa XC ? 2 : 3)
        x = inputs(T, 30; polarized)
        k = Val(K)
        out = xc_outputs(f, k, x...)
        @test xc_evaluate!(out, f, k, x...) === out
        @test agrees(out, f, k, x...)
        sv(a) = view(ndims(a) == 2 ? hcat(a, a) : vcat(a, a), ntuple(d -> d == ndims(a) ? (1:2:60) : Colon(), ndims(a))...)
        xv = map(sv, x)
        outv = map(sv, xc_outputs(f, k, xv...))
        xc_evaluate!(outv, f, k, xv...)
        @test agrees(outv, f, k, xv...)
        xo = map(a -> ndims(a) == 1 ? OffsetArray(a, 6) : OffsetArray(a, -1, 6), x)
        outo = map(a -> OffsetArray(a, 3, 6), xc_outputs(f, k, x...))
        xc_evaluate!(outo, f, k, xo...)
        @test all(n -> parent(outo[n]) == out[n], keys(out))
        @test all(a -> axes(a, 2) == axes(xo[1], ndims(xo[1])), values(xc_outputs(f, k, xo...)))
        rs(a) = reshape(view(vec(copy(a)), :), size(a))
        xr = map(rs, x)
        outr = map(rs, xc_outputs(f, k, x...))
        xc_evaluate!(outr, f, k, xr...)
        @test all(n -> outr[n] == out[n], keys(out))
        y = inputs(T, 209; polarized)
        @test agrees(xc_evaluate!(xc_outputs(f, k, y...), f, k, y...), f, k, y...)
    end
end

# A composite of exchange and correlation with weights 1 (`m06l()`, `m062x()`): each output entry is
# the sum of the two terms, each evaluated in the evaluation type S of the XC at that order (Float64
# for Float32 above `_float32_max_order`), rounded once to T. Bound (b), per entry: |out − (x + c)| ≤
# eps(T)·(|x| + |c|), with x + c formed exactly, which covers the rounding of the sum in S and the
# rounding to T (each within eps/2 of |x| + |c|); measured against |x| + |c|, not the result, which
# exchange and correlation of opposite signs can make far smaller. Where both terms are 0 the entry
# must be 0; where x + c is beyond floatmax(T) the entry is the infinity of its sign. floatmin(T) is
# subtracted from each difference: an entry far below it rounds to 0 or a subnormal.
@testmodule M06Composite begin
    using PureXC
    inT(x, T) = map(a -> a isa Tuple ? T.(a) : T(a), x)
    flat(v) = v isa Tuple ? v : (v,)

    function sum_ok(composite, xterm, cterm, points)
        ok = true
        for T in (Float64, Float32), K in 0:3, x in points
            f = composite(T)
            S = PureXC._evaluation_type(f, T, Val(K))
            xt = inT(x, T)
            xs = inT(xt, S)
            PureXC._inputs_ok(f, Val(K), xt...) || continue
            out = xc_derivatives(f, Val(K), xt...)
            rx = xc_derivatives(PureXC._functional_in(xterm(T), T, S), Val(K), xs...)
            rc = xc_derivatives(PureXC._functional_in(cterm(T), T, S), Val(K), xs...)
            keys(out) == keys(rx) == keys(rc) || return false
            for n in keys(out), (g, a, b) in zip(flat(out[n]), flat(rx[n]), flat(rc[n]))
                want, scale = big(a) + big(b), abs(big(a)) + abs(big(b))
                over = abs(want) > floatmax(T)
                good = over ? isinf(g) && sign(g) == sign(want) : max(abs(big(g) - want) - floatmin(T), 0) <= eps(T) * scale
                good || println(composite, "{", T, "} K = ", K, " ", n, " at ", xt, ": ", g, " against ", Float64(want))
                ok &= good
            end
        end
        return ok
    end

    # A Float32 call is the Float32 rounding of the Float64 evaluation at every order.
    function float32_in_float64(composite)
        f32 = composite(Float32)
        f64 = PureXC._functional_in(f32, Float32, Float64)
        PureXC._float32_max_order(typeof(f32)) == -1 || return false
        ok = true
        for x in (
                    (1.0f-12, 1.0f10, 1.0f20), (2.0f0, 1.0f3, 5.0f0), (1.0f0, 0.5f0, 0.0f0),
                    ((0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0), (0.05f0, 0.02f0)),
                    ((0.3f0, 1.0f0), (0.02f0, 0.0f0, 0.0f0), (0.5f0, 1.0f-10)),
                ), K in 0:2
            PureXC._inputs_ok(f32, Val(K), x...) || continue
            got = xc_derivatives(f32, Val(K), x...)
            want = xc_derivatives(f64, Val(K), map(a -> a isa Tuple ? Float64.(a) : Float64(a), x)...)
            for n in keys(got), (g, w) in zip(flat(got[n]), flat(want[n]))
                ok &= isequal(g, Float32(w))
            end
        end
        return ok
    end
end

@testitem "m06l equals the sum of its terms" setup = [M06Reference, M06Composite] begin
    @test family(m06l()) === :mgga
    @test m06l() === XC(((1, m06l_x()), (1, m06l_c())))
    @test m06l(Float32) isa PureXC.XC{Float32}
    @test iszero(exx_fraction(m06l()))
    @test M06Composite.sum_ok(m06l, m06l_x, m06l_c, M06Reference.points())
end

# A Float32 call of m06l() is evaluated in Float64 at every order and rounded once
# (`_float32_max_order`), as m06l_c is.
@testitem "m06l evaluates Float32 calls in Float64" setup = [M06Composite] begin
    @test M06Composite.float32_in_float64(m06l)
end

# m062x() carries the exact-exchange fraction 0.54 of m062x_x; m06l() carries none.
@testitem "m062x equals the sum of its terms" setup = [M06Reference, M062XReference, M06Composite] begin
    @test family(m062x()) === :mgga
    @test m062x() === XC(((1, m062x_x()), (1, m062x_c())))
    @test m062x(Float32) isa PureXC.XC{Float32}
    @test exx_fraction(m062x()) == 0.54
    @test exx_fraction(m062x(Float32)) == 0.54f0
    @test iszero(exx_fraction(m06l()))
    @test M06Composite.sum_ok(m062x, m062x_x, m062x_c, M062XReference.all_points())
end

@testitem "m062x evaluates Float32 calls in Float64" setup = [M06Composite] begin
    @test M06Composite.float32_in_float64(m062x)
end
