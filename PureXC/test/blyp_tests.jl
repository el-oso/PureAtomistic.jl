# Shared references of the Becke 88 exchange and LYP correlation tests and scans.
@testmodule BLYPReference begin
    using PureXC, PureTaylor

    # h(y) = sinh⁻¹(√y)/√y and its normalized coefficients c_j = h⁽ʲ⁾(y₀)/j!, j = 0, …, K, from
    # log(t + √(1 + t²))/t with t = √y as a `Taylor` series in 2000-bit BigFloat, independent of
    # `_b88_h`. Near y₀ = 0 the series of t and of log(…) cancel to those of h, by a factor of
    # about y₀^(−j) at order j (1e400 at y₀ = 1e-40, j = 10), far inside 2000 bits (1e-602).
    function h_exact(y0, K)
        return setprecision(BigFloat, 2000) do
            y = variable(Val(1), Val(K), Val(1), big(y0))
            t = sqrt(y)
            h = log(t + sqrt(1 + t * t)) / t
            [BigFloat(h.c[j + 1]; precision = 2000) for j in 0:K]
        end
    end

    # The normalized coefficients of `_b88_h` at y₀ in its own type: with seed scale 1 the variable's
    # nilpotent part is exactly u, so `compose` returns the coefficients c_j of `_b88_h_coefficients`
    # without rounding.
    h_got(y0::T, K) where {T} = collect(PureXC._b88_h(variable(Val(1), Val(K), Val(1), y0)).c)

    # The running rounding-error bound of each coefficient of `_b88_h_coefficients` at y₀ in the
    # type T (u = eps(T)/2), to first order in u, from the exact values. It includes every
    # cancellation of the form evaluated:
    # - Maclaurin form (y₀ ≤ y_s): each coefficient a_{j+i}·binomial(j + i, j) rounded once and
    #   Horner's rule with M steps of a product and a sum, (2M + 2)·u·Σᵢ|w_{j,i}|·y₀ⁱ, plus the
    #   truncation |Σ_{i≤M} w_{j,i}·y₀ⁱ − c_j|, computed exactly. The terms alternate in sign: the
    #   cancellation is Σᵢ|w_{j,i}|y₀ⁱ/|c_j| = |h⁽ʲ⁾(−y₀)|/|h⁽ʲ⁾(y₀)|, about ((1 + y₀)/(1 − y₀))ʲ.
    # - Recurrence form (y₀ > y_s): c₀ within 12u (two square roots, two sums, a quotient, a
    #   log1p kernel within 2 ulps whose argument's error it does not amplify, and the quotient by
    #   t); c₁ = ((1 + y₀)^(−1/2) − c₀)/(2y₀) with the errors of its two terms, which cancel to
    #   c₁ by the factor (|1/r| + |c₀|)/|1/r − c₀| (about 3/y₀ as y₀ → 0); each step
    #   c_{j+2} = (−A·c_{j+1} − B·c_j)/D carries the errors of c_{j+1} and c_j through |A|/|D|
    #   and |B|/|D| (the recurrence's growth: h is its minimal solution, and the error grows like
    #   ((1 + y₀)/y₀)ʲ relative to h's coefficients), plus 6u on |A·c_{j+1}| (A within 5u), u on
    #   |B·c_j|, u on the difference, and 4u on the quotient (D within 3u).
    function h_bound(y0::T, K) where {T}
        u = big(eps(T)) / 2
        y = big(y0)
        c = h_exact(y0, K)
        if y0 <= T(PureXC._B88_H_SWITCH)
            M = T <: Union{Float32, Float64} ? PureXC._b88_h_terms(T, Val(K)) : nothing
            a = BigFloat[1]
            for k in 1:(K + M)
                push!(a, -a[end] * (2k - 1)^2 / (2k * (2k + 1)))
            end
            E = map(0:K) do j
                w = [a[j + i + 1] * binomial(big(j + i), big(j)) * y^i for i in 0:M]
                (2M + 2) * u * sum(abs, w) + abs(sum(w) - c[j + 1])
            end
            return E
        end
        r = sqrt(1 + y)
        E = zeros(BigFloat, K + 1)
        E[1] = 12u * abs(c[1])
        K >= 1 && (E[2] = (3u / r + E[1] + u * abs(1 / r - c[1])) / (2y) + u * abs(c[2]))
        for j in 0:(K - 2)
            A = (j + 1) * (4j * (1 + 2y) + 6 + 8y)
            B = big(2j + 1)^2
            D = (j + 1) * (j + 2) * 4y * (1 + y)
            num = abs(A * c[j + 2] + B * c[j + 1])
            E[j + 3] = (A * E[j + 2] + B * E[j + 1] + 6u * abs(A * c[j + 2]) + u * B * abs(c[j + 1]) + u * num) / D + 4u * abs(c[j + 3])
        end
        return E
    end

    # The error of each coefficient of `_b88_h` at y₀ in eps(T) of its exact value, less floatmin(T),
    # the absolute accuracy to which a coefficient of type T can hold a value; and the same error
    # over the bound `2·h_bound` (c = 2 for the second-order terms the bound leaves out).
    function h_errors(y0::T, K) where {T}
        got, want, E = h_got(y0, K), h_exact(y0, K), h_bound(y0, K)
        err = [Float64(max(abs(big(got[j]) - want[j]) - floatmin(T), 0) / abs(want[j]) / eps(T)) for j in eachindex(want)]
        ratio = [Float64(max(abs(big(got[j]) - want[j]) - floatmin(T), 0) / (2 * E[j])) for j in eachindex(want)]
        return err, ratio
    end

    # The functional `f` with its parameters and thresholds converted exactly to BigFloat, so that it
    # is the same function as `f`.
    big_thresholds(t) = PureXC.Thresholds{BigFloat}(big(t.density), big(t.sigma), big(t.zeta), big(t.sigma_floor))
    exact_big(f::PureXC.B88Exchange) = PureXC.B88Exchange{BigFloat}(big(f.β), big(f.γ), big_thresholds(f.thresholds))

    U = PureXC._xc_derivatives_unchecked

    # The order and the multi-indices α of the entries of each output field of `xc_derivatives`,
    # in its layout, for nρ density and nσ σ inputs to order K (computed once per argument set).
    const LAYOUTS = Dict{NTuple{3, Int}, Any}()
    layout(nρ, nσ, K) = get!(() -> make_layout(nρ, nσ, K), LAYOUTS, (nρ, nσ, K))
    function make_layout(nρ, nσ, K)
        ms(n, m) = m == 0 ? [()] : [(i, r...) for i in 1:n for r in ms(n, m - 1) if isempty(r) || r[1] >= i]
        cnt(s, n) = ntuple(i -> count(==(i), s), n)
        out = Any[(0, [ntuple(_ -> 0, nρ + nσ)])]
        for j in 1:K, a in j:-1:0
            push!(out, (j, [(cnt(r, nρ)..., cnt(s, nσ)...) for r in ms(nρ, a) for s in ms(nσ, j - a)]))
        end
        return out
    end

    # The seed scales s of `f` at the point, in the type S it is evaluated in, and for each entry
    # of each output the factor ∏ s_i^α_i / α_i! that turns the derivative ∂^α e into its normalized
    # Taylor coefficient in the seed variables.
    function normalizers(f, K, ρ, σ, S, lay)
        fS = PureXC._functional_in(f, PureXC._result_type(f, ρ, σ), S)
        s = map(big, PureXC._seed_scales(fS, Val(K), map(x -> convert(S, x), ρ), map(x -> convert(S, x), σ)))
        pow = [[s[i]^k / factorial(big(k)) for k in 0:K] for i in eachindex(s)]
        return [[prod(pow[i][α[i] + 1] for i in eachindex(α)) for α in αs] for (_, αs) in lay]
    end

    # The scale of each derivative order j = 0…K at the point: the largest normalized entry of
    # order j of |want|, at least floatmin(T). Errors are measured against this per-order scale, as
    # for the PBE functionals: next to a zero of an entry its relative error has no upper limit,
    # while its error against the other coefficients of the same order stays at the rounding level.
    function scales(want, T, nrm, lay)
        sc = fill(big(floatmin(T)), length(unique(first.(lay))))
        for (k, name) in enumerate(keys(want))
            j = lay[k][1]
            sc[j + 1] = max(sc[j + 1], maximum(abs.([getfield(want, name)...]) .* nrm[k]))
        end
        return sc
    end

    # The largest error of the outputs `got`, in the type T, against `want`, in units of eps(T): for
    # each entry, its normalized error (|got − want| − floatmin(T))·∏s^α/α! over the scale of its
    # order. floatmin(T) is the absolute accuracy to which an output of type T can hold a value. A
    # NaN fails (Inf). An entry whose exact value fits in T must be finite; one whose exact value
    # exceeds floatmax(T) must be infinite, and with the exact sign where its normalized size is
    # above `bound` eps(T) of its order's scale.
    function error_eps(got, want, nrm, lay, sc, T; bound = Inf)
        worst = 0.0
        for (k, name) in enumerate(keys(want))
            j = lay[k][1]
            g, w = [getfield(got, name)...], [getfield(want, name)...]
            for i in eachindex(w)
                isnan(g[i]) && return Inf
                if abs(w[i]) <= floatmax(T)
                    isfinite(g[i]) || return Inf
                    e = max(abs(big(g[i]) - w[i]) - floatmin(T), 0) * nrm[k][i]
                    worst = max(worst, Float64(e / sc[j + 1] / eps(T)))
                else
                    isinf(g[i]) || return Inf
                    sign(g[i]) == sign(w[i]) || abs(w[i]) * nrm[k][i] <= bound * eps(T) * sc[j + 1] || return Inf
                end
            end
        end
        return worst
    end

    # The error of `f` at order K at (ρ, σ) against `exact_big(f)`, in eps(T) of the result type,
    # per entry against the scale of its order. `got` defaults to `xc_derivatives`; a scan passes
    # the outputs of another evaluation path.
    function point_error(f, K, ρ, σ; allow = Inf, got = xc_derivatives(f, Val(K), ρ, σ))
        T = PureXC._result_type(f, ρ, σ)
        want = U(exact_big(f), Val(K), map(big, ρ), map(big, σ))
        S = PureXC._evaluation_type(f, T, Val(K))
        lay = layout(ρ isa Tuple ? 2 : 1, ρ isa Tuple ? 3 : 1, K)
        nrm = normalizers(f, K, ρ, σ, S, lay)
        return error_eps(got, want, nrm, lay, scales(want, T, nrm, lay), T; bound = allow)
    end

    const C3 = 4 * cbrt(3 * big(π)^2)^2
    const C6 = 4 * cbrt(6 * big(π)^2)^2

    # σ at the PBE reduced gradient s² = g (restricted) or s_σ² = g in each channel, with
    # σ_αβ = ½√(σ_αα σ_ββ), from the exact values, rounded to T.
    function gradient(T, ρ, g)
        ρ isa Tuple || return T(g * C3 * big(ρ)^(8 // 3))
        a, b = g * C6 * big(ρ[1])^(8 // 3), g * C6 * big(ρ[2])^(8 // 3)
        return (T(a), T(sqrt(a * b) / 2), T(b))
    end

    # The densities and splits of the orders-0-to-10 items at order K in type T, as for pbe_x: 2^p for
    # p ∈ {−20} ∪ 0:16:P ∪ {5, P} up to n_max = 2^P and the smallest densities not cut off, restricted
    # and over the splits of `_lda_density_max`.
    function sweep_points(f, T, K)
        P = exponent(PureXC._gga_density_max(f, T, Val(K)))
        ns = [ldexp(one(T), p) for p in unique([-20; 0:16:P; 5; P])]
        push!(ns, T(2.5e-15))
        out = Any[]
        for n in ns
            push!(out, n, (n, zero(T)), (zero(T), n), (n / 2, n / 2), (n / 4 * 3, n / 4))
            for x in (T(2.0e-15), T(1.0e-6), one(T))
                push!(out, (n, x), (x, n))
            end
            for r in (T === Float32 ? (5.0e-8, 1.0e-7, 2.0e-7) : (1.1e-16, 1.15e-16, 2.25e-16))
                push!(out, (n / 2, T(r * n / 2)), (T(r * n / 2), n / 2))
            end
        end
        return out
    end

    # The bound of a point of `b88_x` at order K, in eps of the order scale, of kind (c): 10 times the
    # largest Float64 error that `test/scans/gga_domain.jl` measures at that order over its points
    # with s² ≤ 2^64, its points at n_max and the points of `sweep_points` at s² of 0 and 1 (the
    # "bound basis" its summary prints), rounded up to two digits. The bounds grow by a factor of 3
    # to 10 per order: the series of h(y) in the inputs is formed by `compose` from h's coefficients
    # and the series of y = σ_σσ·n_σ^(−8/3), whose terms cancel to the composite's coefficients; in
    # the density the cancellation depends on y₀ = x_σ² alone, and at n_σ = 1/2, s_σ² = 3 it is 29 at
    # order 2, 4.2e3 at order 3 and 9.6e7 at order 10 (`gga_domain.jl composition`). The summary
    # names the point of each order's basis maximum, all of kind "s2", with the largest channel y₀
    # there and the cancellation at that y₀ and order:
    # - K = 0, 1: (n_α, n_β) = (2.55e38, 8.51e37), y₀ = 3.0e6; cancellation 1 (no composition term);
    # - K = 2: (0.75, 0.25), y₀ = 5.3e19; 27.8;
    # - K = 3: restricted n = 9.54e-7, y₀ = 2.1e15; 438;
    # - K = 4, 5: restricted n = 3.40e38, y₀ = 1.4e17; 3.84e3 and 2.77e4;
    # - K = 6: (1.38e19, 4.61e18) and K = 7: (49152, 16384), y₀ = 8.0e14; 1.78e5 and 1.06e6;
    # - K = 8, 9: (1.875e-15, 6.25e-16), y₀ = 1.1e15; 6.05e6 and 3.33e7;
    # - K = 10: restricted n = 1.84e19, y₀ = 4.4e18; 1.81e8.
    # A Float32 call above `_float32_max_order`, evaluated in Float64 and rounded once, has the bound
    # B88_BOUND_F32, 5.
    const B88_BOUNDS = (24.0, 140.0, 940.0, 4300.0, 1.9e4, 1.1e5, 5.4e5, 2.9e6, 1.9e7, 1.1e8, 6.2e8)
    const B88_BOUND_F32 = 5.0
    function point_bound(f::PureXC.B88Exchange, T, K)
        T === Float32 && K > PureXC._float32_max_order(typeof(f)) && return B88_BOUND_F32
        return B88_BOUNDS[min(K, 10) + 1]
    end

    # v2sigma2 at σ₀ of (E3) (restricted, density n) or of (E1) for one channel (density n), written
    # out from spec gga_x_b88 as a series in σ in 2000-bit BigFloat, with sinh⁻¹u = log(u + √(1 + u²))
    # and the β and γ of `f`; independent of src.
    function spec_v2sigma2(f, n, σ0; channel::Bool)
        return setprecision(BigFloat, 2000) do
            σ = variable(Val(1), Val(2), Val(1), BigFloat(σ0))
            nb, b, g = BigFloat(n), BigFloat(f.β), BigFloat(f.γ)
            cx = 3 / BigFloat(4) * cbrt(6 / BigFloat(π))
            x = sqrt(σ) / nb^(4 // 3)
            e = if channel
                -nb^(4 // 3) * (cx + b * x * x / (1 + g * b * x * log(x + sqrt(1 + x * x))))
            else
                c2 = cbrt(BigFloat(2))
                u = c2 * x
                -cx / c2 * nb^(4 // 3) - c2 * b * nb^(4 // 3) * x * x / (1 + g * c2 * b * x * log(u + sqrt(1 + u * u)))
            end
            2 * e.c[3]
        end
    end

    const FLOOR_DENSITIES = (3.0e-15, 1.0e-12, 1.0e-10, 1.0e-6, 1.0)

    # The relative errors, in eps, of v2sigma2 of `b88_x()` at σ at the floor: restricted against
    # (E3), the αα-αα and ββ-ββ entries at (n, n) against (E1), and, at n ≥ 1e-6, both against the
    # limits 4γβ²n⁻⁴ and 2γβ²n⁻⁴; the largest of each, over FLOOR_DENSITIES.
    function floor_v2sigma2_errors()
        f = b88_x()
        fl = f.thresholds.sigma_floor
        rel(got, want) = Float64(abs(big(got) - want) / abs(want) / eps())
        worst = Dict(:restricted => 0.0, :channel => 0.0, :restricted_limit => 0.0, :channel_limit => 0.0)
        for n in FLOOR_DENSITIES
            r = xc_derivatives(f, Val(2), n, fl).v2sigma2
            p = xc_derivatives(f, Val(2), (n, n), (fl, 0.0, fl)).v2sigma2
            w = spec_v2sigma2(f, n, fl; channel = true)
            worst[:restricted] = max(worst[:restricted], rel(r, spec_v2sigma2(f, n, fl; channel = false)))
            worst[:channel] = max(worst[:channel], rel(p[1], w), rel(p[6], w))
            if n >= 1.0e-6
                worst[:restricted_limit] = max(worst[:restricted_limit], rel(r, 4 * big(f.γ) * big(f.β)^2 / big(n)^4))
                worst[:channel_limit] = max(worst[:channel_limit], rel(p[1], 2 * big(f.γ) * big(f.β)^2 / big(n)^4), rel(p[6], 2 * big(f.γ) * big(f.β)^2 / big(n)^4))
            end
        end
        return worst
    end

    const GRADIENT_POINTS = ((1.0, 0.5), (1.0e-6, 1.0e-14), (100.0, 1.0e4), (1.0, 1.0e3), ((0.3, 0.1), (0.02, 0.005, 0.01)), ((1.0, 0.0), (0.5, 0.0, 0.0)))

    # The relative error, in eps, of ∂e/∂β from β as a Taylor variable against the central
    # difference of `exact_big` with step 1e-20, at each of GRADIENT_POINTS.
    function beta_gradient_errors()
        f0 = b88_x()
        β = variable(Val(1), Val(1), Val(1), f0.β)
        f = PureXC.B88Exchange{typeof(β)}(β, f0.γ, f0.thresholds)
        h = big(1.0e-20)
        fb(k) = PureXC.B88Exchange{BigFloat}(big(f0.β) + k, big(f0.γ), big_thresholds(f0.thresholds))
        return map(GRADIENT_POINTS) do (ρ, σ)
            d = derivatives(energy_density(f, ρ, σ), (1.0,))
            want = (energy_density(fb(h), map(big, ρ), map(big, σ)) - energy_density(fb(-h), map(big, ρ), map(big, σ))) / 2h
            Float64(abs(d[2] - want) / abs(want) / eps())
        end
    end

    # The largest difference, relative to the largest entry of the field, of the mixed fields
    # v2rhosigma and v3rho2sigma of `exact_big(b88_x())` at order 3 from the central differences in
    # σ (step 1e-20·σ) of vrho and v2rho2 at order 2: polarized at (0.3, 0.1), (0.02, 0.005, 0.01)
    # for σ_αα and σ_ββ, and restricted at (0.3, 0.02).
    function mixed_partial_errors()
        fb = exact_big(b88_x())
        worst = big(0.0)
        ρ, σ = big.((0.3, 0.1)), big.((0.02, 0.005, 0.01))
        r = xc_derivatives(fb, Val(3), ρ, σ)
        for j in (1, 3)
            h = σ[j] * big(1.0e-20)
            up = xc_derivatives(fb, Val(2), ρ, ntuple(i -> i == j ? σ[i] + h : σ[i], 3))
            dn = xc_derivatives(fb, Val(2), ρ, ntuple(i -> i == j ? σ[i] - h : σ[i], 3))
            for (lower, upper, nρ) in ((:vrho, :v2rhosigma, 2), (:v2rho2, :v3rho2sigma, 3))
                want = (getfield(up, lower) .- getfield(dn, lower)) ./ 2h
                got = getfield(r, upper)[j:3:(3 * nρ)]
                worst = max(worst, maximum(abs.(got .- want)) / maximum(abs, getfield(r, upper)))
            end
        end
        n, s = big(0.3), big(0.02)
        r = xc_derivatives(fb, Val(3), n, s)
        h = s * big(1.0e-20)
        up, dn = xc_derivatives(fb, Val(2), n, s + h), xc_derivatives(fb, Val(2), n, s - h)
        worst = max(worst, abs(r.v2rhosigma - (up.vrho - dn.vrho) / 2h) / abs(r.v2rhosigma))
        worst = max(worst, abs(r.v3rho2sigma - (up.v2rho2 - dn.v2rho2) / 2h) / abs(r.v3rho2sigma))
        return worst
    end

    # (E3) and (E4) of spec gga_x_b88 as written, with sinh⁻¹u = log(u + √(1 + u²)) and
    # x_σ = √σ_σσ/n_σ^(4/3), as a BigFloat functional on Taylor numbers with the section-7 rules and
    # the seeds of `b88_x`; independent of `_b88_term` and `_b88_h`.
    struct PlainB88 <: PureXC.AbstractGGA{BigFloat}
        f::PureXC.B88Exchange{BigFloat, BigFloat}
        thresholds::PureXC.Thresholds{BigFloat}
    end
    PlainB88(f) = PlainB88(f, f.thresholds)
    PureXC._seed_scales(p::PlainB88, k::Val, ρ::NTuple{2, T}, σ::NTuple{3, T}) where {T} = PureXC._seed_scales(p.f, k, ρ, σ)
    PureXC._seed_scales(p::PlainB88, k::Val, ρ::T, σ::T) where {T} = PureXC._seed_scales(p.f, k, ρ, σ)
    PureXC._cutoff(p::PlainB88, ρ, σ) = PureXC._cutoff(p.f, ρ, σ)
    plain_cx() = 3 / big(4) * cbrt(6 / big(π))
    plain_asinh(u) = log(u + sqrt(1 + u * u))
    function PureXC._energy_density(p::PlainB88, ρ, σ)
        t, β, γ = p.f.thresholds, p.f.β, p.f.γ
        n, g = PureXC._raise(ρ, t.density), PureXC._raise(σ, t.sigma_floor)
        c2 = cbrt(big(2))
        x = sqrt(g) / n^(4 // 3)
        return -plain_cx() / c2 * n^(4 // 3) - c2 * β * n^(4 // 3) * x * x / (1 + γ * c2 * β * x * plain_asinh(c2 * x))
    end
    function plain_channel(p, ρσ, σσ)
        t, β, γ = p.f.thresholds, p.f.β, p.f.γ
        n, g = PureXC._raise(ρσ, t.density), PureXC._raise(σσ, t.sigma_floor)
        x = sqrt(g) / n^(4 // 3)
        e = -n^(4 // 3) * (plain_cx() + β * x * x / (1 + γ * β * x * plain_asinh(x)))
        return ifelse(value(ρσ) <= t.density, zero(e), e)
    end
    PureXC._energy_density(p::PlainB88, ρ::Tuple, σ::Tuple) = plain_channel(p, ρ[1], σ[1]) + plain_channel(p, ρ[2], σ[3])

    # The errors of `exact_big(b88_x())` against `PlainB88` evaluated in 2000-bit BigFloat (its series
    # in √σ_σσ and in the logarithm cancel at small x_σ²) at order 3, per entry against the largest
    # normalized coefficient of its order, in eps of 256-bit BigFloat: at x_σ² (per channel;
    # restricted 2^(2/3)σ/n^(8/3)) of 1e-30, 0.01, 0.3, 0.7, 3, 1e3 and 1e8, at n ∈ {1e-3, 1},
    # restricted and at (0.75n, 0.25n).
    function plain_errors()
        K = 3
        f = b88_x()
        fb = exact_big(f)
        function compare(ρ, σ)
            want = setprecision(BigFloat, 2000) do
                U(PlainB88(exact_big(f)), Val(K), map(big, ρ), map(big, σ))
            end
            got = U(fb, Val(K), map(big, ρ), map(big, σ))
            lay = layout(ρ isa Tuple ? 2 : 1, ρ isa Tuple ? 3 : 1, K)
            nrm = normalizers(f, K, ρ, σ, Float64, lay)
            return error_eps(got, want, nrm, lay, scales(want, BigFloat, nrm, lay), BigFloat)
        end
        out = Float64[]
        for y in big.((1.0e-30, 0.01, 0.3, 0.7, 3.0, 1.0e3, 1.0e8)), n in (1.0e-3, 1.0)
            push!(out, compare(n, Float64(y * big(n)^(8 // 3) / cbrt(big(4)))))
            ρ = (0.75n, 0.25n)
            a, b = y * big(ρ[1])^(8 // 3), y * big(ρ[2])^(8 // 3)
            push!(out, compare(ρ, (Float64(a), Float64(sqrt(a * b) / 2), Float64(b))))
        end
        return out
    end
end

# Oracle: the spec gga_x_b88 section 9 reference rows (Libxc 7.0.0, Float64), orders 0 and 1.
# Tolerance (a): 1e-6 relative, the user's floor; the spec measured the difference of its equations
# in BigFloat from these rows at ≤ 7.2e-16, and at 1.2e-13 in the last row, whose weak β channel
# (n_β/n = 1e-3) matches the bound eps·n/(2n_β) of the spec's section 7. Libxc's exact zeros
# (vsigma_αβ) are exact.
@testitem "reference values of b88_x" begin
    rows = (
        (1.0e-6, 1.0e-14, -0.00999875432578693, -0.00867142715779765, -174759.19787193448),
        (0.01, 0.001, -0.25066521268790465, -0.18783230910270474, -0.5489549043043802),
        (1.0, 0.5, -0.7411577988590337, -0.981391780902793, -0.005113963181938868),
        (100.0, 1.0e4, -3.429224090603677, -4.569269699715791, -1.1359079084167443e-5),
        (
            (0.3, 0.1), (0.02, 0.005, 0.01), -0.5782957030708481,
            (-0.8287682655970238, -0.5660847109232244), (-0.020449191668006, 0.0, -0.07855502415234049),
        ),
        (
            (1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), -0.9317865718697165,
            (-1.2379936924624924, -0.11045603831346866), (-0.00410611242449553, 0.0, -17.067320743124345),
        ),
    )
    total(ρ::Real) = ρ
    total(ρ::Tuple) = ρ[1] + ρ[2]
    reldiff(got::Real, want::Real) = iszero(want) ? (iszero(got) ? 0.0 : Inf) : abs(got - want) / abs(want)
    reldiff(got::Tuple, want::Tuple) = maximum(map(reldiff, got, want))
    f = b88_x()
    for (ρ, σ, zk, vrho, vsigma) in rows
        r = xc_derivatives(f, Val(1), ρ, σ)
        @test reldiff(r.e / total(ρ), zk) <= 1.0e-6
        @test reldiff(r.vrho, vrho) <= 1.0e-6
        @test reldiff(r.vsigma, vsigma) <= 1.0e-6
        # The value at order 1 differs from that at order 0 only through h's value c₀, whose
        # Maclaurin form takes M(1) terms at order 1 and M(0) at order 0; each c₀ is within 0.95 eps of
        # h (`test/scans/b88_h_switch.jl`), and e changes by at most h's relative change. Bound (b):
        # 4·eps relative.
        @test abs(energy_density(f, ρ, σ) - r.e) <= 4 * eps() * abs(r.e)
    end
    # Spec section 5 and the thresholds of section 7. Exact: constants.
    @test (f.β, f.γ) == (0.0042, 6.0)
    @test (f.thresholds.density, f.thresholds.sigma, f.thresholds.zeta) == (1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16)
    @test f.thresholds.sigma_floor == 1.0000000000000027e-20^2
    @test (kind(f), family(f)) == (:exchange, :gga)
    @test b88_x(Float32) isa PureXC.B88Exchange{Float32, Float32}
end

# Spec gga_x_b88, section 7, rules 1 and 2 and the Libxc behavior there. Oracle: the spec's Libxc
# 7.0.0 values. Tolerance (a): 1e-6 relative, the user's floor.
@testitem "b88_x cut-off and per-channel rule" setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound
    f = b88_x()
    close(got, want) = abs(got - want) <= 1.0e-6 * abs(want)
    # Restricted input is cut off for n ≤ 2 n_thr: exact zeros.
    for n in (0.999, 1.0, 1.001, 1.999, 2.0) .* 1.0e-15
        @test all(iszero, values(xc_derivatives(f, Val(3), n, 0.0)))
    end
    r = xc_derivatives(f, Val(1), 2.001e-15, 0.0)
    @test close(r.e / 2.001e-15, -9.317232615379565e-6)
    @test close(r.vsigma, -2.07385679641045e17)
    # Polarized: the total density below n_thr gives exact zeros, and so does a pair of channels at
    # or below n_thr each.
    for ρ in ((0.6e-15, 0.3e-15), (0.9995e-15, 0.9995e-15))
        @test all(x -> all(iszero, x), values(xc_derivatives(f, Val(3), ρ, (0.0, 0.0, 0.0))))
    end
    @test close(xc_derivatives(f, Val(0), (1.0005e-15, 1.0005e-15), (0.0, 0.0, 0.0)).e / 2.001e-15, -9.347848579559011e-6)
    # The β channel at or below n_thr contributes exact zeros, and the α channel is the same
    # computation at all three points (exact).
    ref = xc_derivatives(f, Val(3), (0.01, 0.0), (1.0e-3, 0.0, 0.0))
    for ρβ in (0.0, 5.0e-16, 1.0e-15)
        r = xc_derivatives(f, Val(3), (0.01, ρβ), (1.0e-3, 0.0, 0.0))
        @test close(r.e / (0.01 + ρβ), -0.28710116970547345)
        @test iszero(r.vrho[2]) && iszero(r.vsigma[3]) && iszero(r.v2rho2[3]) && iszero(r.v2sigma2[6])
        @test r == ref
    end
    # The first density above n_thr is evaluated, with σ_ββ at the floor. This β channel is weak
    # next to the α channel, and the spec (section 7, "a weak channel next to a strong one") bounds
    # Libxc's difference from (E4) there by eps·n/(2n_β), 1.1e-3 relative: the spec's value is
    # compared within that bound (a), and (E4) in BigFloat (`exact_big`) within `point_bound` (c).
    p, σp = (0.01, 1.0000001e-15), (1.0e-3, 0.0, 0.0)
    v = xc_derivatives(f, Val(1), p, σp).vrho[2]
    @test abs(v + 1.2351165353046838e-5) <= eps() * sum(p) / (2 * p[2]) * 1.2351165353046838e-5
    @test point_error(f, 1, p, σp) <= point_bound(f, Float64, 1)
end

# Spec gga_x_b88, section 7, rule 3: σ is raised to σ_thr², and the derivatives at a raised σ are
# those at the floor. Oracle: the spec's Libxc 7.0.0 values. Tolerance (a): 1e-6 relative.
@testitem "b88_x σ floor" setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound
    f = b88_x()
    floor = 1.0000000000000027e-20^2
    close(got, want) = abs(got - want) <= 1.0e-6 * abs(want)
    ref = xc_derivatives(f, Val(2), 3.0e-15, 0.0)
    @test close(ref.e / 3.0e-15, -1.0655928769043587e-5)
    @test close(ref.vsigma, -1.2179075861981365e17)
    for x in (0.5, 1.0)
        # Exact: the raised σ is the floor, and the seed scale is r(n), the same at all three points.
        @test xc_derivatives(f, Val(2), 3.0e-15, x * floor) == ref
    end
    for x in (1.5, 2.0)
        @test xc_derivatives(f, Val(0), 3.0e-15, x * floor).e != ref.e
    end
    # Per channel, at (0.01, 3e-15). The β channel is weak next to the α channel, and the spec
    # (section 7, "a weak channel next to a strong one") bounds Libxc's difference from (E4) there
    # by eps·n/(2n_β), 3.7e-4 relative: the spec's values are compared within that bound (a), and
    # (E4) in BigFloat (`exact_big`) within `point_bound` (c). Exact: σ_ββ = 0 and σ_ββ at the floor
    # give the same outputs.
    p = (0.01, 3.0e-15)
    weak = eps() * sum(p) / (2 * p[2])
    r0 = xc_derivatives(f, Val(1), p, (1.0e-3, 0.0, 0.0))
    @test r0 == xc_derivatives(f, Val(1), p, (1.0e-3, 0.0, floor))
    for (x, want) in ((0.0, -9.678162530047062e16), (1.5, -9.665574262133136e16))
        σp = (1.0e-3, 0.0, x * floor)
        v = xc_derivatives(f, Val(1), p, σp).vsigma[3]
        @test abs(v - want) <= weak * abs(want)
        @test point_error(f, 1, p, σp) <= point_bound(f, Float64, 1)
    end
end

# Spec gga_x_b88, (E4) and section 7: the energy does not depend on σ_αβ. Exact: σ_αβ enters no
# operation, so every output is the same computation and every derivative in σ_αβ is the exact
# zero coefficient of its seed variable.
@testitem "b88_x does not depend on σ_αβ" begin
    f = b88_x()
    for K in 0:4
        ref = xc_derivatives(f, Val(K), (0.3, 0.1), (0.02, 0.0, 0.01))
        for s in (-1.0e-3, 3.0e-4)
            r = xc_derivatives(f, Val(K), (0.3, 0.1), (0.02, s, 0.01))
            @test r == ref
        end
        K >= 1 && @test iszero(ref.vsigma[2])
        if K >= 2
            # v2rhosigma (α, αβ), (β, αβ); v2sigma2 (αα, αβ), (αβ, αβ), (αβ, ββ).
            @test iszero(ref.v2rhosigma[2]) && iszero(ref.v2rhosigma[5])
            @test iszero(ref.v2sigma2[2]) && iszero(ref.v2sigma2[4]) && iszero(ref.v2sigma2[5])
        end
    end
end

# Spec gga_x_b88, section 5 "ext-params": γ multiplies β·x·sinh⁻¹x in the denominator and β enters
# numerator and denominator. Oracle: the spec's (E3) in BigFloat (section 5, "ext-params"), which
# matches Libxc's zk with those (β, γ) to 1 ulp. Tolerance (a): 1e-6 relative.
@testitem "b88_x parameter roles" begin
    thr = b88_x().thresholds
    for (β, γ, zk) in ((0.0042, 3, -0.2924985105175144), (0.0053, 6, -0.2583409071036814))
        f = PureXC.B88Exchange{Float64}(β, γ, thr)
        @test abs(xc_derivatives(f, Val(0), 0.01, 0.001).e / 0.01 - zk) <= 1.0e-6 * abs(zk)
    end
end

# `_b88_h` against h(y) = sinh⁻¹(√y)/√y and its coefficients in 2000-bit BigFloat (`h_exact`),
# orders 0 to 10, Float64. Bound (b): 2·`h_bound`, the running rounding-error bound of the form
# selected at y₀ with every cancellation of that form included (see `h_bound`), c = 2; an
# underflowed coefficient is compared less floatmin. The points cover both forms and both sides of
# y_s. Measured by `test/scans/b88_h_switch.jl` over these and its own points: at most 0.09 of the
# bound; the largest error of a coefficient grows from 0.95 eps at order 0 to 2.6e4 eps at order 9
# (at y₀ = 0.742, just above y_s) and 1.1e5 eps at order 10 (at y₀ = y_s).
@testitem "b88_x h(y) against BigFloat" setup = [BLYPReference] begin
    using .BLYPReference: h_errors
    ys = PureXC._B88_H_SWITCH
    for y in (1.0e-40, 1.0e-20, 1.0e-6, ys / 2, ys, 2ys, 0.3, 1.0, 5.0, 1.0e4, 1.0e30)
        err, ratio = h_errors(y, 10)
        @test all(<=(1), ratio)
        # The value of a plain number is that of an order-0 series (exact: the same operations).
        @test PureXC._b88_h(y) == PureXC._b88_h(PureXC.variable(Val(1), Val(0), Val(1), y)).c[1]
    end
    # Exact: h(0) = a₀ = 1, the first Maclaurin coefficient.
    @test PureXC._b88_h(0.0) === 1.0
    @test PureXC._b88_h(0.0f0) === 1.0f0
end

# Review Focus 1: v2sigma2 at σ at the floor σ_thr² (the floor value of rule 3), at the densities
# FLOOR_DENSITIES (restricted n, and both channels at n). Oracle: `spec_v2sigma2`, (E3) and (E1)
# written out from the spec in 2000-bit BigFloat. Bound (b): 400·eps relative. Its parts:
# - c·eps·N with c = 1 and N = 132 roundings of eps/2 on the path of the σσ coefficient: 20 series
#   operations with at most 3 products per coefficient, 6 roundings each (n^(−4/3), n^(4/3) and the
#   inverse of 1 + γβ·y·h, 2 Horner steps each; the two products and the scaling of y; the 2 Horner
#   steps of `compose` for h; γβ·y·h, 1 + …, β·y·(…), the sum with C_x, the product with n^(4/3),
#   the factor −2 and the scaling of `derivatives`), 120, and the 3 scalar kernels, 12;
# - h's coefficients c₀ … c₂, within 2·`h_bound`, at most 241·eps relative at these y₀, raised by
#   the cancellation below to 258·eps.
# Together 390·eps, rounded up to 400. The cancellation: at the floor y₀ = x_σ² is at most 0.085
# (restricted, n = 3e-15), and the terms of the σσ coefficient of y·h, of the inverse of
# 1 + γβ·y·h and of y times that inverse cancel by at most a factor 1.07
# (`test/scans/gga_domain.jl margins`). At n ≥ 1e-6 the same values are compared with the limits
# 4γβ²n⁻⁴ (restricted) and 2γβ²n_σ⁻⁴ (per channel) of spec section 7, which the floor value matches
# to its y₀ relative, at most 9.1e-25 there. Below about n = 1e-10 the floor value departs from the
# limit: relative −4.5e-2 at n = 3e-15 (`test/scans/gga_domain.jl floor`). Measured
# (`gga_domain.jl margins`): at most 3.3·eps against (E3), 2.7·eps against (E1), 2.8·eps and
# 0.69·eps against the limits.
@testitem "b88_x v2sigma2 at the σ floor" setup = [BLYPReference] begin
    using .BLYPReference: floor_v2sigma2_errors, FLOOR_DENSITIES, point_error
    f = b88_x()
    floor = f.thresholds.sigma_floor
    for n in FLOOR_DENSITIES
        @test xc_derivatives(f, Val(2), n, floor).v2sigma2 == xc_derivatives(f, Val(2), n, 0.0).v2sigma2
    end
    worst = floor_v2sigma2_errors()
    for k in (:restricted, :channel, :restricted_limit, :channel_limit)
        @test 0 < worst[k] <= 400
    end
    # Every output at orders 0 to 10 is finite at σ = 0 and at the floor, at n ∈ {1e-6, 1, 1e3}. At
    # n = 3e-15 some exact entries of orders 9 and 10 exceed floatmax: there `point_error` with
    # `allow = 0` is finite, which requires every entry whose exact value fits to be finite, every other one to be the
    # infinity of its exact sign, and no NaN.
    for K in 0:10, n in (3.0e-15, 1.0e-6, 1.0, 1.0e3), s in (0.0, floor)
        for (ρ, σ) in ((n, s), ((n, n / 3), (s, 0.0, s)))
            r = xc_derivatives(f, Val(K), ρ, σ)
            if n >= 1.0e-6
                @test all(x -> all(isfinite, x), values(r))
            else
                @test point_error(f, K, ρ, σ; allow = 0) < Inf
            end
        end
    end
end

# The parameter gradient: β as a Taylor variable gives ∂e/∂β. Oracle: the central difference of the
# same functional in BigFloat (256 bits) with step h = 1e-20, whose truncation error is of order
# h²·∂³e/∂β³ ≈ 1e-40 relative. Bound (c): 16·eps relative; measured at most 0.62·eps
# (`test/scans/gga_domain.jl margins`).
@testitem "b88_x gradient in β" setup = [BLYPReference] begin
    using PureTaylor
    using .BLYPReference: beta_gradient_errors, GRADIENT_POINTS
    f0 = b88_x()
    β = variable(Val(1), Val(1), Val(1), f0.β)
    f = PureXC.B88Exchange{typeof(β)}(β, f0.γ, f0.thresholds)
    @test f.thresholds === f0.thresholds && f.γ isa typeof(β)
    for (ρ, σ) in GRADIENT_POINTS
        e = energy_density(f, ρ, σ)
        @test e isa Taylor
        # Exact: the value is the same operations on the same numbers.
        @test derivatives(e, (1.0,))[1] == energy_density(f0, ρ, σ)
    end
    @test all(e -> 0 <= e <= 16, beta_gradient_errors())
    @test_throws "xc: " xc_derivatives(f, Val(1), 1.0, 0.5)
end

# Mixed ρ–σ partials. Oracle: central differences in BigFloat (256 bits) of the next lower order,
# with step h = 1e-20·σ: truncation error of order h² ≈ 1e-40 relative. This checks that the mixed
# fields hold the partials of the named variables, independently of the series code. Bound (c):
# 5e-41 relative to the largest entry of the field; measured at most 7.2e-42
# (`test/scans/gga_domain.jl margins`).
@testitem "mixed ρ–σ partials of b88_x" setup = [BLYPReference] begin
    using .BLYPReference: mixed_partial_errors
    @test mixed_partial_errors() <= big(5.0e-41)
end

# A Float64 functional promotes Float32 inputs; a Float32 functional with Float32 inputs stays
# Float32.
@testitem "b88_x result types" begin
    r = @inferred xc_derivatives(b88_x(Float32), Val(3), (0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0))
    @test r.e isa Float32 && all(x -> x isa Tuple{Vararg{Float32}}, values(r)[2:end])
    @test (@inferred xc_derivatives(b88_x(Float32), Val(2), 0.3f0, 0.02f0)).v2sigma2 isa Float32
    @test (@inferred xc_derivatives(b88_x(), Val(2), 0.3f0, 0.02f0)).v2sigma2 isa Float64
    @test (@inferred xc_derivatives(b88_x(), Val(1), (0.3f0, 0.1f0), (0.02f0, 0.0f0, 0.01f0))).vsigma isa NTuple{3, Float64}
    @test (@inferred energy_density(b88_x(Float32), 0.3f0, 0.02f0)) isa Float32
    @test (@inferred xc_derivatives(b88_x(BigFloat), Val(2), 0.3, 0.02)).v2sigma2 isa BigFloat
end

@testitem "b88_x allocates nothing" begin
    using StrictModeTest, PureTaylor
    for T in (Float32, Float64)
        f = b88_x(T)
        ρ, σ = T(0.3), T(0.02)
        ρp, σp = (T(0.3), T(0.1)), (T(0.02), T(0.005), T(0.01))
        xc_derivatives(f, Val(2), ρ, σ)
        xc_derivatives(f, Val(2), ρp, σp)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc xc_derivatives(f, Val(2), ρ, σ)) isa NamedTuple
        @test (@test_noalloc xc_derivatives(f, Val(2), ρp, σp)) isa NamedTuple
    end
    # Float32 at the last order evaluated in Float32, `_float32_max_order`, and the first evaluated
    # in Float64.
    for (ρ, σ) in ((0.3f0, 0.02f0), ((0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0)))
        f = b88_x(Float32)
        k32 = PureXC._float32_max_order(typeof(f))
        for K in (k32, k32 + 1)
            xc_derivatives(f, Val(K), ρ, σ)
            @test (@test_noalloc xc_derivatives(f, Val(K), ρ, σ)) isa NamedTuple
        end
    end
    # The energy density with β as a series variable.
    f0 = b88_x()
    β = variable(Val(1), Val(1), Val(1), f0.β)
    f = PureXC.B88Exchange{typeof(β)}(β, f0.γ, f0.thresholds)
    energy_density(f, 0.3, 0.02)
    energy_density(f, (0.3, 0.1), (0.02, 0.005, 0.01))
    @test (@test_noalloc energy_density(f, 0.3, 0.02)) isa Taylor
    @test (@test_noalloc energy_density(f, (0.3, 0.1), (0.02, 0.005, 0.01))) isa Taylor
end

# ρ = 0 and ρ = −0.0 give exact zeros at every order, and a fully polarized point equals the point
# with the empty channel at n_thr (exact: that channel contributes exact zeros in both).
@testitem "b88_x zero and fully polarized densities" begin
    for T in (Float32, Float64), K in 0:4
        f = b88_x(T)
        for (ρ, σ) in ((0.0, 0.0), (-0.0, 0.0), (-0.0, 1.0), (0.0f0, 1.0f0))
            @test all(iszero, values(xc_derivatives(f, Val(K), ρ, σ)))
        end
        for (ρ, σ) in (((0.0, 0.0), (0.0, 0.0, 0.0)), ((-0.0, 0.0), (1.0, -0.5, 1.0)), ((0.0f0, -0.0f0), (1.0f0, 0.0f0, 0.0f0)))
            @test all(x -> all(iszero, x), values(xc_derivatives(f, Val(K), ρ, σ)))
        end
        t = f.thresholds.density
        for (ρ, σ) in (((T(0.3), zero(T)), (T(0.02), zero(T), zero(T))), ((zero(T), T(0.3)), (zero(T), zero(T), T(0.02))))
            r = xc_derivatives(f, Val(K), ρ, σ)
            @test all(x -> all(isfinite, x), values(r))
            @test r == xc_derivatives(f, Val(K), map(x -> iszero(x) ? t : x, ρ), σ)
        end
    end
end

# The forms of src against (E3) and (E4) of spec gga_x_b88 as written (`PlainB88`), at order 3,
# restricted and polarized, at x_σ² below and above y_s (both forms of `_b88_h`) and at large x_σ²
# (`plain_errors`). Oracle: `PlainB88` in 2000-bit BigFloat, independent of `_b88_term` and
# `_b88_h`. Errors per entry against the largest normalized coefficient of its order, in eps of
# 256-bit BigFloat. Bound (c): 1.6e3; measured at most 153 (`test/scans/gga_domain.jl margins`).
@testitem "b88_x forms against the plain spec formulas" setup = [BLYPReference] begin
    using .BLYPReference: plain_errors
    errs = plain_errors()
    @test all(e -> e <= 1.6e3, errs)
    @test maximum(errs) > 0
end

# Orders 0 to 10 over the points of `sweep_points` (as for pbe_x), each at s² (restricted) or s_σ²
# (per channel) of 0, 1 and 1 − 2^−10 of the order's limit, where σ is finite. A Float32 call
# evaluates in Float64 above `_float32_max_order` and rounds each output. Oracle: `exact_big`.
# Bounds: `point_bound`, per entry against the largest normalized coefficient of its order
# (`error_eps`); an entry whose exact value exceeds floatmax(T) must be infinite, with its sign where
# it is above the bound, and no NaN passes.
@testitem "b88_x at orders 0 to 10" setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound, gradient, sweep_points
    for T in (Float32, Float64), K in 0:10
        f = b88_x(T)
        lim = PureXC._b88_x_s2_max(T, Val(K))
        b = point_bound(f, T, K)
        for ρ in sweep_points(f, T, K), g in (big(0), big(1), big(lim) * (1 - big(2.0)^-10))
            σ = gradient(T, ρ, g)
            all(isfinite, σ) || continue
            @test point_error(f, K, ρ, σ; allow = b) <= b
        end
    end
end

# The domain limits: n_max through the per-functional method and s²_max per channel. Exact: the
# limits are powers of two. At each limit the outputs are within `point_bound`; above it the input
# is a caller error.
@testitem "b88_x domain limits" setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound, C3, C6
    f64, f32 = b88_x(), b88_x(Float32)
    for K in 0:10
        @test PureXC._gga_density_max(f64, Float64, Val(K)) == PureXC._gga_density_max(Float64, Val(K))
        @test PureXC._gga_density_max(f32, Float32, Val(K)) == PureXC._gga_density_max(Float32, Val(K))
        @test PureXC._gga_density_max(b88_x(BigFloat), BigFloat, Val(K)) == PureXC._gga_density_max(BigFloat, Val(K))
    end
    @test Tuple(map(K -> exponent(PureXC._b88_x_s2_max(Float32, Val(K))), 0:10)) == (122, 85, 48, 127, 127, 127, 127, 127, 116, 103, 92)
    @test Tuple(map(K -> exponent(PureXC._b88_x_s2_max(Float64, Val(K))), 0:10)) == (1018, 684, 408, 289, 223, 181, 153, 131, 115, 102, 92)
    @test PureXC._b88_x_s2_max(BigFloat, Val(12)) == big(2.0)^92
    for T in (Float32, Float64), K in 0:3
        f = b88_x(T)
        b = point_bound(f, T, K)
        nmax = PureXC._gga_density_max(f, T, Val(K))
        h = nmax / 2
        # n_max, restricted and split, at σ = 0 and at s² = 1 (each channel).
        g1, g2 = T(C3 * big(nmax)^(8 // 3)), T(C6 * big(h)^(8 // 3))
        for (ρ, σ) in ((nmax, zero(T)), ((h, h), (zero(T), zero(T), zero(T))), (nmax, g1), ((h, h), (g2, g2, g2)))
            @test point_error(f, K, ρ, σ; allow = b) <= b
        end
        for (ρ, σ) in ((nextfloat(nmax), zero(T)), ((nmax, nmax), (zero(T), zero(T), zero(T))), (floatmax(T), zero(T)))
            @test_throws "xc: total density" xc_derivatives(f, Val(K), ρ, σ)
        end
        # The gradient limit at n = 2^-20, just inside (1 − 2^-10 of it) and twice above.
        n = T(2.0^-20)
        m = big(PureXC._b88_x_s2_max(T, Val(K))) * C3 * big(n)^(8 // 3)
        inside = T(m * (1 - big(2.0)^-10))
        if isfinite(inside)
            @test point_error(f, K, n, inside; allow = b) <= b
            @test_throws "xc: reduced gradient" xc_derivatives(f, Val(K), n, T(2 * m))
        end
    end
    # Polarized: the limit applies to each channel above n_thr, which the check names.
    s2 = big(PureXC._b88_x_s2_max(Float64, Val(2)))
    g = Float64(4 * s2 * C6 * big(1.0e-3)^(8 // 3))
    @test_throws "xc: reduced gradient s²_β" xc_derivatives(b88_x(), Val(2), (1.0, 1.0e-3), (1.0, 0.0, g))
    @test_throws "xc: reduced gradient s²_α" xc_derivatives(b88_x(), Val(2), (1.0e-3, 1.0), (g, 0.0, 1.0))
    # A channel at or below n_thr is not limited: it contributes nothing. The check and the
    # predicate agree.
    for T in (Float32, Float64)
        t, gm = b88_x(T).thresholds.density, floatmax(T)
        @test iszero(xc_derivatives(b88_x(T), Val(2), (one(T), zero(T)), (one(T), zero(T), gm)).vsigma[3])
        for (ρ, σ) in ((2t, gm), ((t, one(T)), (gm, zero(T), one(T))), ((one(T), t), (one(T), zero(T), gm)))
            @test PureXC._inputs_ok(b88_x(T), Val(2), ρ, σ)
            @test isnothing(PureXC._check_inputs(b88_x(T), Val(2), ρ, σ))
        end
    end
end
