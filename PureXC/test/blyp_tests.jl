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
    # - c₀ at every y₀ > 0: within 12u (two square roots, two sums, a quotient, a log1p kernel within
    #   2 ulps whose argument's error it does not amplify, and the quotient by t); exact (1) at 0.
    # - Centered form (c_j, j ≥ 1, y₀ ≤ y_s): w_{j,i} = d_{j+i}·binomial(j + i, j), d the Taylor
    #   coefficients of h at y_c = y_s/2, each rounded once, and the terms wᵢxⁱ, x = y₀ − y_c, summed
    #   by `_b88_h_poly` with at most 3i + 6 roundings each, (3M_j + 6)·u·Σᵢ|w_{j,i}·xⁱ|, plus the
    #   truncation |Σ_{i≤M_j} w_{j,i}·xⁱ − c_j|, computed exactly.
    # - Recurrence form (c_j, j ≥ 1, y₀ > y_s): c₁ = ((1 + y₀)^(−1/2) − c₀)/(2y₀) with the errors of
    #   its two terms, which cancel to
    #   c₁ by the factor (|1/r| + |c₀|)/|1/r − c₀| (about 3/y₀ as y₀ → 0); each step
    #   c_{j+2} = (−A·c_{j+1} − B·c_j)/D carries the errors of c_{j+1} and c_j through |A|/|D|
    #   and |B|/|D| (the recurrence's growth: h is its minimal solution, and the error grows like
    #   ((1 + y₀)/y₀)ʲ relative to h's coefficients), plus 6u on |A·c_{j+1}| (A within 5u), u on
    #   |B·c_j|, u on the difference, and 4u on the quotient (D within 3u).
    function h_bound(y0::T, K) where {T}
        u = big(eps(T)) / 2
        y = big(y0)
        c = h_exact(y0, K)
        E = zeros(BigFloat, K + 1)
        E[1] = iszero(y0) ? big(0) : 12u * abs(c[1])
        if y0 <= T(PureXC._B88_H_SWITCH)
            yc = big(PureXC._B88_H_SWITCH) / 2
            x = y - yc
            d = h_exact(yc, K + maximum(j -> PureXC._b88_h_terms(T, j), 1:K; init = 0))
            for j in 1:K
                M = PureXC._b88_h_terms(T, j)
                w = [d[j + i + 1] * binomial(big(j + i), big(j)) * x^i for i in 0:M]
                E[j + 1] = (3M + 6) * u * sum(abs, w) + abs(sum(w) - c[j + 1])
            end
            return E
        end
        r = sqrt(1 + y)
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

    # The oracle of the outputs of order K of `f` with result type T: `exact_big(f)`, except for a
    # Float32 call above `_float32_max_order`, which evaluates the default constants in Float64
    # (`PureXC._widened`) and whose oracle is the default functional in BigFloat with the thresholds
    # of f, `PureXC._widened(f, BigFloat)`: the `exact_spec` of PerEntry, which "a Float32 functional
    # widens to its default" checks it equals.
    oracle(f, T, K) = T === Float32 && K > PureXC._float32_max_order(typeof(f)) ? PureXC._widened(f, BigFloat) : exact_big(f)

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
        want = U(oracle(f, T, K), Val(K), map(big, ρ), map(big, σ))
        S = PureXC._evaluation_type(f, T, Val(K))
        lay = layout(ρ isa Tuple ? 2 : 1, ρ isa Tuple ? 3 : 1, K)
        nrm = normalizers(f, K, ρ, σ, S, lay)
        return error_eps(got, want, nrm, lay, reference_scales(f, K, ρ, σ, want, T, nrm, lay), T; bound = allow)
    end

    # The per-order scales of `point_error`: those of `scales` of the exact outputs `want`; a
    # functional whose energy is a sum of terms that cancel defines a method.
    reference_scales(f, K, ρ, σ, want, T, nrm, lay) = scales(want, T, nrm, lay)

    const C3 = 4 * cbrt(3 * big(π)^2)^2
    const C6 = 4 * cbrt(6 * big(π)^2)^2

    # σ at the PBE reduced gradient s² = g (restricted) or s_σ² = g in each channel, with
    # σ_αβ = ½√(σ_αα σ_ββ), from the exact values, rounded to T.
    function gradient(T, ρ, g)
        ρ isa Tuple || return T(g * C3 * big(ρ)^(8 // 3))
        a, b = g * C6 * big(ρ[1])^(8 // 3), g * C6 * big(ρ[2])^(8 // 3)
        return (T(a), T(sqrt(a * b) / 2), T(b))
    end

    # The σ of `gradient` or `lyp_gradient`: restricted, σ alone; polarized, σ itself and σ with
    # σ_αβ = 0, −c and −prevfloat(c), c = √σ_αα·√σ_ββ of the rounded σ_αα and σ_ββ, rounded to
    # their type (−c and −prevfloat(c) only where c > 0). At −prevfloat(c) with σ_αα = σ_ββ the
    # total σ_αα + 2σ_αβ + σ_ββ is a few ulps of σ_αα, formed exactly.
    function sigma_ab_variants(σ)
        σ isa Tuple || return Any[σ]
        T = typeof(σ[1])
        c = T(sqrt(big(σ[1])) * sqrt(big(σ[3])))
        out = Any[σ, (σ[1], zero(T), σ[3])]
        c > 0 && push!(out, (σ[1], -c, σ[3]), (σ[1], -prevfloat(c), σ[3]))
        return unique(out)
    end

    # The densities and splits of the orders-0-to-10 items at order K in type T, as for pbe_x: 2^p for
    # p ∈ {−20} ∪ 0:16:P ∪ {5, P} up to n_max = 2^P and the smallest densities not cut off, restricted
    # and over the splits of `_lda_density_max`.
    sweep_points(f, T, K) = reduce(vcat, (sweep_splits(T, n) for n in sweep_densities(f, T, K)); init = Any[])

    function sweep_densities(f, T, K)
        P = exponent(PureXC._gga_density_max(f, T, Val(K)))
        ns = [ldexp(one(T), p) for p in unique([-20; 0:16:P; 5; P])]
        push!(ns, T(2.5e-15))
        return ns
    end

    # The restricted point n and the polarized splits of n of `sweep_points`.
    function sweep_splits(T, n)
        out = Any[n, (n, zero(T)), (zero(T), n), (n / 2, n / 2), (n / 4 * 3, n / 4)]
        for x in (T(2.0e-15), T(1.0e-6), one(T))
            push!(out, (n, x), (x, n))
        end
        for r in (T === Float32 ? (5.0e-8, 1.0e-7, 2.0e-7) : (1.1e-16, 1.15e-16, 2.25e-16))
            push!(out, (n / 2, T(r * n / 2)), (T(r * n / 2), n / 2))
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
    # A Float32 call above `_float32_max_order`, evaluated in Float64 with the default constants and
    # rounded once, has the bound B88_BOUND_F32, 5, against `oracle`.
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
        for y in big.((1.0e-30, 0.01, 0.3, 0.7, 3.0, 1.0e3, 1.0e8, 1.0e20)), n in (1.0e-3, 1.0)
            push!(out, compare(n, Float64(y * big(n)^(8 // 3) / cbrt(big(4)))))
            ρ = (0.75n, 0.25n)
            a, b = y * big(ρ[1])^(8 // 3), y * big(ρ[2])^(8 // 3)
            push!(out, compare(ρ, (Float64(a), Float64(sqrt(a * b) / 2), Float64(b))))
        end
        return out
    end

    # The largest relative difference, entry by entry, of `exact_big(b88_x())` from `PlainB88` (an
    # exact zero of both counts 0), both at 512 bits, at orders 1 to 4 and 10, restricted and
    # polarized ((n, n/3) with each channel at x_σ² = y), at x_σ² = y just above y_l, 1e3, 1e20 and
    # at the top of each order's s²_max (Float64 limits, times 1 − 2^−10), and n_σ ∈ {1e-10, 1, 1e10}.
    # Above y_l src takes the form of `_b88_large`, which is independent of `PlainB88`.
    function large_form_errors()
        flat(v) = v isa Tuple ? v : (v,)
        return setprecision(BigFloat, 512) do
            fb = exact_big(b88_x())
            pb = PlainB88(fb)
            c6 = PureXC._pbe_x_c6(BigFloat)
            w = big(0.0)
            for K in (1, 2, 3, 4, 10), n in big.((1.0e-10, 1.0, 1.0e10))
                top = c6 * big(2.0)^PureXC._B88_X_S2_EXPONENT_FLOAT64[K + 1] * (1 - big(2.0)^-10)
                for y in (big(PureXC._B88_LARGE_Y) * (1 + big(2.0)^-20), big(1.0e3), big(1.0e20), top)
                    y > top && continue
                    σ, σβ = y * n^(8 // 3), y * (n / 3)^(8 // 3)
                    for (ρ, g) in ((2n, 4σ), ((n, n / 3), (σ, zero(σ), σβ)))
                        a, b = xc_derivatives(fb, Val(K), ρ, g), xc_derivatives(pb, Val(K), ρ, g)
                        for k in keys(a), (u, v) in zip(flat(a[k]), flat(b[k]))
                            w = max(w, iszero(u) && iszero(v) ? big(0.0) : abs(u - v) / abs(v))
                        end
                    end
                end
            end
            w
        end
    end

    exact_big(f::PureXC.LYPCorrelation) = PureXC.LYPCorrelation{BigFloat}(big(f.a), big(f.b), big(f.c), big(f.d), big_thresholds(f.thresholds))

    # For `lyp_c`, the scales of the sum of the magnitudes of the terms of e, entry by entry, all of
    # `exact_big(f)`: A = −4a·n·P/(1 + dm) (restricted −a·n/(1 + dm)), the energy at b = 0, in closed
    # form (`lyp_density_part`); and, e being affine in σ, the term of each σ component c,
    # B_c = σ_c·∂e/∂σ_c (σ_αα and σ_ββ raised to the floor), each entry read from the entry of one
    # order higher in σ_c of the outputs `hi` at order K + 1; and B₀ = e − A − Σ_c B_c, the term with
    # e^(−cm) at σ = 0. An entry with a σ derivative has the scale of |e| itself: A does not depend on
    # σ, and B_c is linear in σ_c. A is negative and the gradient terms are positive, so e changes sign
    # where they are equal (the positive zk at n = 0.01, σ = 0.001 of spec section 9), and the σ terms
    # of the polarized form cancel among themselves where σ_αβ is large (by 306 at (0.0078, 0.00078),
    # σ = (1.37e14, 3.17e12, 2.95e11); `test/scans/gga_domain.jl lyp-margins`). Against the scales of e
    # itself the rounding of the terms would have no bound there; Σ_c |B_c| is Σ_c |σ_c·∂e/∂σ_c|, the
    # conditioning of e in σ.
    function reference_scales(f::PureXC.LYPCorrelation, K, ρ, σ, want, T, nrm, lay; hi = U(exact_big(f), Val(K + 1), map(big, ρ), map(big, σ)))
        fb = exact_big(f)
        nρ, nσ = ρ isa Tuple ? (2, 3) : (1, 1)
        A = lyp_density_part(fb, K, map(big, ρ), map(big, σ))
        fl = fb.thresholds.sigma_floor
        sv = nσ == 1 ? (max(big(σ), fl),) : (max(big(σ[1]), fl), big(σ[2]), max(big(σ[3]), fl))
        val = Dict{Any, BigFloat}()
        for (k, (_, αs)) in enumerate(layout(nρ, nσ, K + 1)), (i, α) in enumerate(αs)
            val[α] = big([getfield(hi, keys(hi)[k])...][i])
        end
        fields = map(enumerate(keys(want))) do (k, name)
            w, a = [getfield(want, name)...], [getfield(A, name)...]
            m = map(enumerate(lay[k][2])) do (i, α)
                sum(α[(nρ + 1):end]) > 0 && return abs(big(w[i]))
                Bc = [sv[c] * val[ntuple(j -> α[j] + (j == nρ + c), nρ + nσ)] for c in 1:nσ]
                B0 = w[i] - a[i] - sum(Bc)
                abs(a[i]) + abs(B0) + sum(abs, Bc)
            end
            want isa NamedTuple && getfield(want, name) isa Tuple ? Tuple(m) : only(m)
        end
        return scales(NamedTuple{keys(want)}(Tuple(fields)), T, nrm, lay)
    end

    # The outputs of A = −4a·n·P/(1 + dm) (restricted −a·n/(1 + dm)) of `exact_big` `fb` at order K,
    # from the series of the seeded inputs as `xc_derivatives` forms them, with the channels raised
    # to n_thr, the value scaled to the caller's n (rule 2) and the cut-off of rule 1.
    function lyp_density_part(fb, K, ρ, σ)
        nρ, nσ = ρ isa Tuple ? (2, 3) : (1, 1)
        x = ρ isa Tuple ? (ρ..., σ...) : (ρ, σ)
        s = PureXC._seed_scales(fb, Val(K), ρ, σ)
        v = PureXC._group(Val(nρ), Val(nσ), PureXC._seed(Val(K), x, s))[1]
        t = fb.thresholds.density
        if ρ isa Tuple
            na, nb = PureXC._raise(v[1], t), PureXC._raise(v[2], t)
            n = na + nb
            A = -4 * fb.a / (1 + fb.d * n^(-1 // 3)) * na * nb / n
            nc, nr = ρ[1] + ρ[2], PureTaylor.value(n)
            A = PureXC._with_value(A, nc * PureTaylor.value(A) / nr)
        else
            n = PureXC._raise(v, t)
            A = -fb.a * n / (1 + fb.d * n^(-1 // 3))
        end
        d = derivatives(A, map(inv, s))
        cut = PureXC._cutoff(fb, ρ, σ)
        return PureXC._outputs(Val(K), Val(nρ), Val(nσ), ntuple(i -> cut ? zero(d[i]) : d[i], Val(length(d))))
    end

    # `point_error` for `lyp_c`: the exact outputs and the σ partials of `reference_scales` from one
    # evaluation at order K + 1.
    function point_error(f::PureXC.LYPCorrelation, K, ρ, σ; allow = Inf, got = xc_derivatives(f, Val(K), ρ, σ))
        T = PureXC._result_type(f, ρ, σ)
        hi = U(oracle(f, T, K), Val(K + 1), map(big, ρ), map(big, σ))
        want = NamedTuple{keys(got)}(map(k -> getfield(hi, k), keys(got)))
        S = PureXC._evaluation_type(f, T, Val(K))
        lay = layout(ρ isa Tuple ? 2 : 1, ρ isa Tuple ? 3 : 1, K)
        nrm = normalizers(f, K, ρ, σ, S, lay)
        return error_eps(got, want, nrm, lay, reference_scales(f, K, ρ, σ, want, T, nrm, lay; hi), T; bound = allow)
    end

    # (E1) and (E2) of spec gga_c_lyp as written, the brace with the left-hand form of (E3), and
    # (E4) in its first form, as a BigFloat functional on Taylor numbers with the section-7 rules
    # (rule 1 by the cutoff of `lyp_c`, rule 2 and rule 3) and the seeds of `lyp_c`; independent of
    # src/gga/lyp_c.jl. The parameters a, b, c, d are given separately, so that a central difference
    # in one of them can be taken. (E1) as written cancels by about 2·log₁₀(n/n_β) digits near
    # n_β = 0 (spec section 7, "Limits"); evaluate it in 512-bit BigFloat or more.
    struct PlainLYP <: PureXC.AbstractGGA{BigFloat}
        f::PureXC.LYPCorrelation{BigFloat, BigFloat}
        a::BigFloat
        b::BigFloat
        c::BigFloat
        d::BigFloat
        thresholds::PureXC.Thresholds{BigFloat}
    end
    PlainLYP(f; a = f.a, b = f.b, c = f.c, d = f.d) = PlainLYP(f, big(a), big(b), big(c), big(d), f.thresholds)
    PureXC._seed_scales(p::PlainLYP, k::Val, ρ::NTuple{2, T}, σ::NTuple{3, T}) where {T} = PureXC._seed_scales(p.f, k, ρ, σ)
    PureXC._seed_scales(p::PlainLYP, k::Val, ρ::T, σ::T) where {T} = PureXC._seed_scales(p.f, k, ρ, σ)
    PureXC._cutoff(p::PlainLYP, ρ, σ) = PureXC._cutoff(p.f, ρ, σ)
    plain_cf() = 3 / big(10) * (3 * big(π)^2)^(big(2) / 3)
    function plain_aux(p, n)
        m = n^(-1 // 3)
        ω = exp(-p.c * m) / (1 + p.d * m) * n^(-11 // 3)
        δ = p.c * m + p.d * m / (1 + p.d * m)
        return m, ω, δ
    end
    function PureXC._energy_density(p::PlainLYP, ρ, σ)
        t = p.thresholds
        n, g = PureXC._raise(ρ, t.density), PureXC._raise(σ, t.sigma_floor)
        m, ω, δ = plain_aux(p, n)
        return -p.a * n / (1 + p.d * m) - p.a * p.b * ω * (plain_cf() * n^(14 // 3) - (3 + 7δ) / 72 * n^2 * g)
    end
    function PureXC._energy_density(p::PlainLYP, ρ::Tuple, σ::Tuple)
        t = p.thresholds
        na, nb = PureXC._raise(ρ[1], t.density), PureXC._raise(ρ[2], t.density)
        saa, sab, sbb = PureXC._raise(σ[1], t.sigma_floor), σ[2], PureXC._raise(σ[3], t.sigma_floor)
        n = na + nb
        s = saa + 2sab + sbb
        m, ω, δ = plain_aux(p, n)
        brace = na * nb * (
            2^(big(11) / 3) * plain_cf() * (na^(8 // 3) + nb^(8 // 3)) + (big(47) / 18 - 7δ / 18) * s -
                (big(5) / 2 - δ / 18) * (saa + sbb) - (δ - 11) / 9 * (na / n * saa + nb / n * sbb)
        ) - big(2) / 3 * n^2 * s + (big(2) / 3 * n^2 - na^2) * sbb + (big(2) / 3 * n^2 - nb^2) * saa
        e = -4p.a / (1 + p.d * m) * na * nb / n - p.a * p.b * ω * brace
        nc = PureTaylor.value(ρ[1]) + PureTaylor.value(ρ[2])
        return e isa Taylor ? PureXC._with_value(e, nc * PureTaylor.value(e) / PureTaylor.value(n)) : e * nc / n
    end

    # `PlainLYP` of `lyp_c()` in 1024-bit BigFloat at order K.
    plain_lyp(K, ρ, σ; kw...) = setprecision(BigFloat, 1024) do
        U(PlainLYP(exact_big(lyp_c()); kw...), Val(K), map(big, ρ), map(big, σ))
    end

    # σ at the reduced gradient s² = g of `_lyp_c_s2_max`, from the exact values, rounded to T:
    # restricted σ = g·4(3π²)^(2/3)·n^(8/3); polarized, parallel gradients with the same channel
    # reduced gradient s_σ in both channels (σ_σσ ∝ n_σ^(8/3), σ_αβ = ½√(σ_αα σ_ββ)), scaled so that
    # the larger of σ_αα and σ_ββ is g·4(3π²)^(2/3)·n^(8/3) at the total n.
    function lyp_gradient(T, ρ, g)
        ρ isa Tuple || return T(g * C3 * big(ρ)^(8 // 3))
        a, b = C6 * big(ρ[1])^(8 // 3), C6 * big(ρ[2])^(8 // 3)
        k = g * C3 * (big(ρ[1]) + big(ρ[2]))^(8 // 3) / max(a, b)
        return (T(k * a), T(k * sqrt(a * b) / 2), T(k * b))
    end

    # The densities and splits of `sweep_points`, with the densities where e^(−cm) leaves the domain
    # of `fast_exp` and underflows added (spec gga_c_lyp section 7, "Limits"): n_thr, 2n_thr, and in
    # Float64 3e-11, 4.7e-11 (cm = 700), 5e-11 and 1e-10, in Float32 1e-10, 1e-8, 2.6e-8 (cm = 85)
    # and 1e-7.
    function lyp_sweep_points(T, K)
        f = lyp_c(T)
        low = T === Float64 ? (1.0e-14, 2.0e-14, 3.0e-11, 4.7e-11, 5.0e-11, 1.0e-10) : (1.0f-14, 2.0f-14, 1.0f-10, 1.0f-8, 2.6f-8, 1.0f-7)
        out = Any[sweep_points(f, T, K)...]
        for n in low
            push!(out, n, (n, zero(T)), (zero(T), n), (n / 2, n / 2), (n / 4 * 3, n / 4))
            for x in (T(2.0e-15), T(1.0e-6), one(T))
                push!(out, (n, x), (x, n))
            end
        end
        return unique(filter(ρ -> !straddles(f, ρ), out))
    end

    # The points of `lyp_sweep_points` with the interior polarized splits thinned: every restricted
    # point, every split at the largest density of `sweep_densities` (the power of two at or below
    # n_max) and at its smallest, and every point added at low density are kept; of the other
    # polarized splits, every fifth. Each density has 16 polarized splits, so a stride coprime with
    # 16 keeps every kind of split at some densities.
    function lyp_sweep_subset(T, K)
        f = lyp_c(T)
        ns = sweep_densities(f, T, K)
        edge = (maximum(ns), minimum(ns))
        keep, interior = Any[], Any[]
        for n in ns, ρ in sweep_splits(T, n)
            push!(ρ isa Real || n in edge ? keep : interior, ρ)
        end
        sw = Set(Any[keep; interior])
        low = filter(ρ -> !(ρ in sw), lyp_sweep_points(T, K))
        return unique(filter(ρ -> !straddles(f, ρ), Any[keep; interior[1:5:end]; low]))
    end

    # The (ρ, σ) of "lyp_c at orders 0 to 10" at order K in T, in its order: `lyp_sweep_points` (at
    # orders 6 to 10 `lyp_sweep_subset`), each at s² of 0, 1 and 1 − 2^−10 of `_lyp_c_s2_max`, where
    # σ is finite, polarized with each σ_αβ of `sigma_ab_variants`.
    function lyp_orders_points(T, K)
        lim = PureXC._lyp_c_s2_max(T, Val(K))
        out = Tuple{Any, Any}[]
        for ρ in (K <= 5 ? lyp_sweep_points(T, K) : lyp_sweep_subset(T, K)), g in (big(0), big(1), big(lim) * (1 - big(2.0)^-10))
            σ = lyp_gradient(T, ρ, g)
            all(isfinite, σ) && append!(out, ((ρ, v) for v in sigma_ab_variants(σ)))
        end
        return out
    end

    # Whether the cut-off of rule 1 differs between the total density summed in its type and summed
    # exactly: such a point is cut off in one evaluation and not in the other.
    straddles(f, ρ::Real) = false
    straddles(f, ρ::Tuple) = (big(ρ[1]) + big(ρ[2]) < big(f.thresholds.density)) != (ρ[1] + ρ[2] < f.thresholds.density)

    # The restricted outputs at order K from the polarized outputs `p` at n_α = n_β = n/2,
    # σ_αα = σ_αβ = σ_ββ = σ/4: a restricted field of a density and b σ derivatives is the sum over
    # the polarized entries with a density and b σ derivatives, each weighted by (½)ᵃ(¼)ᵇ and the
    # number of orderings of its multi-index. Returns, per field, the mapped value and the sum of the
    # magnitudes of its terms.
    function restricted_from_polarized(p, K)
        lay = layout(2, 3, K)
        out = Dict{Symbol, Tuple{BigFloat, BigFloat}}()
        for (k, name) in enumerate(keys(p))
            s, sa = big(0), big(0)
            for (i, α) in enumerate(lay[k][2])
                a, b = α[1] + α[2], α[3] + α[4] + α[5]
                mult = factorial(a) ÷ (factorial(α[1]) * factorial(α[2])) * (factorial(b) ÷ (factorial(α[3]) * factorial(α[4]) * factorial(α[5])))
                t = mult * big(getfield(p, name)[i]) / big(2)^a / big(4)^b
                s += t
                sa += abs(t)
            end
            out[name] = (s, sa)
        end
        return out
    end

    const E4_E1_POINTS = ((1.0e-4, 1.0e-10), (0.01, 0.001), (1.0, 0.5), (100.0, 1.0e4), (1.0e-9, 1.0e-20), (5.0e-11, 1.0e-20))

    # For the item "(E4) against (E1)": at each of E4_E1_POINTS and K = 0 … 3, the largest
    # |r − m|/(eps·(|r| + Σ|terms|)) over the fields, r the restricted Float64 output and m the mapped
    # polarized Float64 outputs (`restricted_from_polarized`).
    function e4_e1_ratios()
        f = lyp_c()
        out = Float64[]
        for (n, σ) in E4_E1_POINTS, K in 0:3
            r = xc_derivatives(f, Val(K), n, σ)
            mp = restricted_from_polarized(xc_derivatives(f, Val(K), (n / 2, n / 2), (σ / 4, σ / 4, σ / 4)), K)
            worst = 0.0
            for name in keys(r)
                m, ma = mp[name]
                d = abs(big(getfield(r, name)) - m)
                iszero(d) || (worst = max(worst, Float64(d / (eps() * (abs(big(getfield(r, name))) + ma)))))
            end
            push!(out, worst)
        end
        return out
    end

    # The points of the parameter gradients: restricted at n = 0.01, σ = 1e-3 and n = 1, σ = 0.5, and
    # polarized at the same total densities, split 3:1, with σ = (σ/2, σ/8, σ/8).
    const LYP_GRADIENT_POINTS = ((0.01, 1.0e-3), (1.0, 0.5), ((0.0075, 0.0025), (5.0e-4, 1.25e-4, 1.25e-4)), ((0.75, 0.25), (0.25, 0.0625, 0.0625)))

    # `lyp_c()` with the parameter `p` (:a, :b, :c or :d) as a Taylor variable.
    function lyp_with_variable(p)
        f0 = lyp_c()
        v = variable(Val(1), Val(1), Val(1), getfield(f0, p))
        x(q) = q == p ? v : getfield(f0, q)
        return PureXC.LYPCorrelation{typeof(v)}(x(:a), x(:b), x(:c), x(:d), f0.thresholds)
    end

    # The relative error, in eps, of ∂e/∂p from p as a Taylor variable against the central difference
    # of (E1)/(E4) as written (`PlainLYP`, 1024-bit BigFloat) with step h = 1e-30, for p ∈ (:b, :c,
    # :d), at each of LYP_GRADIENT_POINTS.
    function lyp_parameter_gradient_errors()
        f0 = lyp_c()
        h = big(1.0e-30)
        out = Float64[]
        for p in (:b, :c, :d), (ρ, σ) in LYP_GRADIENT_POINTS
            d = derivatives(energy_density(lyp_with_variable(p), ρ, σ), (1.0,))[2]
            e(s) = setprecision(BigFloat, 1024) do
                U(PlainLYP(exact_big(f0); NamedTuple{(p,)}((big(getfield(f0, p)) + s,))...), Val(0), map(big, ρ), map(big, σ)).e
            end
            want = setprecision(BigFloat, 1024) do
                (e(h) - e(-h)) / 2h
            end
            push!(out, Float64(abs(d - want) / abs(want) / eps()))
        end
        return out
    end

    # The densities of the per-entry low-density item: where −cm leaves the domain of `fast_exp`
    # (|x| ≤ 700 in Float64, cm = 700 at n = 4.7e-11; ≤ 85 in Float32, cm = 85 at n = 2.65e-8) and
    # where e^(−cm) underflows, and on both sides of each.
    const LYP_LOW_DENSITIES = (
        (Float64, (1.0e-14, 3.0e-11, 4.0e-11, 4.5e-11, 4.7e-11, 5.0e-11, 1.0e-10)),
        (Float32, (1.0f-10, 1.0f-8, 2.0f-8, 2.6f-8, 3.0f-8, 1.0f-7)),
    )

    # Each output entry of `lyp_c(T)` at order K, restricted at (n, σ), with the same entry of (E4)
    # as written (`plain_lyp`, 1024-bit BigFloat) and cm = c·n^(−1/3) of the exact value: a vector
    # of (field, got, want, cm).
    function lyp_entries(T, n, σ, K)
        got = xc_derivatives(lyp_c(T), Val(K), n, σ)
        want = plain_lyp(K, n, σ)
        cm = Float64(big(lyp_c().c) * big(n)^(-1 // 3))
        return [(k, getfield(got, k), getfield(want, k), cm) for k in keys(want)]
    end

    # The relative error of an entry in eps(T) where |want| ≥ floatmin(T), or, below it, whether
    # |got − want| ≤ floatmin(T) (as Inf or 0).
    function entry_error(T, got, want)
        abs(want) >= floatmin(T) && return Float64(abs(big(got) - want) / abs(want) / eps(T))
        return abs(big(got) - want) <= floatmin(T) ? 0.0 : Inf
    end

    const LYP_PLAIN_POINTS = (
        (1.0e-4, 1.0e-10), (0.01, 0.001), (1.0, 0.5), (100.0, 1.0e4), (1.0e-9, 1.0e-20), (5.0e-11, 1.0e-20), (3.0e-11, 1.0e-20),
        ((0.3, 0.1), (0.02, 0.005, 0.01)), ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6)), ((1.0e3, 1.0e-14), (1.0, 0.0, 0.0)),
        ((1.0, 1.0e-6), (1.0, -1.0e-4, 1.0e-6)), ((2.5e-11, 2.5e-11), (1.0e-20, 0.0, 1.0e-20)),
    )

    # The errors of `exact_big(lyp_c())` against `PlainLYP` in 1024-bit BigFloat at order 3, per entry
    # against the largest normalized coefficient of its order, in eps of 256-bit BigFloat, at each of
    # LYP_PLAIN_POINTS.
    function lyp_plain_errors()
        K = 3
        f = lyp_c()
        return map(LYP_PLAIN_POINTS) do (ρ, σ)
            want = plain_lyp(K, ρ, σ)
            got = U(exact_big(f), Val(K), map(big, ρ), map(big, σ))
            lay = layout(ρ isa Tuple ? 2 : 1, ρ isa Tuple ? 3 : 1, K)
            nrm = normalizers(f, K, ρ, σ, Float64, lay)
            error_eps(got, want, nrm, lay, scales(want, BigFloat, nrm, lay), BigFloat)
        end
    end

    # c·N of the item "(E4) against (E1)", in eps, for orders 0 to 3 at E4_E1_POINTS (n from 5e-11
    # to 100): c = 1/2 (eps/2 per rounding) and N = 2·16·(1 + κ). Both forms compute the same values
    # of n, m, X, q and W bit for bit (n/2 + n/2 = n), so the amplification of the rounding of cm by
    # e^(−cm) is common to both and cancels in the difference. On each side at most 16 roundings lie
    # on the path of an entry outside the σ terms of the polarized form. Those σ terms, as src
    # evaluates them (c_αα·σ_αα + c_αβ·σ_αβ + c_ββ·σ_ββ), cancel by κ ≤ 16.1: the eight elementary
    # terms of the coefficients against their sum at n_α = n_β, largest at (100, 1e4); within c_αβ
    # alone by up to 50.3. This amplifies the roundings of their terms. The cancellation of the
    # mapped sum (up to 56.4, at (100, 1e4)) is in |r| + Σ|terms| itself. Together 273.6, rounded up
    # to 280. Measured (`test/scans/gga_domain.jl lyp-margins`): at most 2.5, at (0.01, 0.001).
    const LYP_E4_E1_N = 280.0

    # Bound (c) of the item "parameter gradients", relative, in eps: 10 times the largest error
    # measured over b, c and d at LYP_GRADIENT_POINTS, 3.18 (`test/scans/gga_domain.jl lyp-margins`),
    # rounded up.
    const LYP_GRADIENT_BOUND = 32.0

    # Bound (c) of the item "forms against the plain spec formulas", in eps of 256-bit BigFloat: 10
    # times the largest error measured at LYP_PLAIN_POINTS, 5.547 at (1e-9, 1e-20)
    # (`test/scans/gga_domain.jl lyp-margins`), rounded up.
    const LYP_PLAIN_BOUND = 56.0

    # The bound of a point of `lyp_c` at order K, in eps of the order scale of `reference_scales`, of
    # kind (c): 10 times the largest Float64 error that `test/scans/gga_domain.jl` measures at that
    # order over its points with s² ≤ 2^64, its points at n_max and the points of
    # `lyp_sweep_points` at s² of 0 and 1 (the "bound basis" of `lyp-summary`), rounded up to two
    # digits: 12.2 at order 0, and 12.4, 14.7, 25.2, 55.4, 177, 1220, 3570, 2.27e4, 6.03e4 and 1.15e5
    # at orders 1 to 10. From order 5 the basis maxima are at densities near 1e-6 (n_α or n_β of 9.5e-7 or
    # 1e-6), where the series of e^(−cm) in the density is formed by `fast_exp` from the series of
    # −cm, whose terms cancel to its coefficients: at n = 1e-6 (cm = 25.3) by 41.8 at order 5, 2.4e3
    # at order 6, 9.72e4 at order 9 and 1.98e5 at order 10 (`gga_domain.jl lyp-composition`).
    # Where e^(−cm)·n^(−5/3)·σ dominates e, at s² far above 2^64, the rounding of cm is amplified by
    # cm in e^(−cm), by up to 367 eps at order 4 (s² = 2^868); at orders 0 to 3, from n = 1e-10 to
    # 1e-9, this exceeds the bound, and `_lyp_c_s2_max` is set below the s² where it does. A Float32 call above
    # `_float32_max_order`, evaluated in Float64 and rounded once, has the bound LYP_BOUND_F32, 5.
    const LYP_BOUNDS = (130.0, 130.0, 150.0, 260.0, 560.0, 1800.0, 1.3e4, 3.6e4, 2.3e5, 6.1e5, 1.2e6)
    const LYP_BOUND_F32 = 5.0
    function point_bound(f::PureXC.LYPCorrelation, T, K)
        T === Float32 && K > PureXC._float32_max_order(typeof(f)) && return LYP_BOUND_F32
        return LYP_BOUNDS[min(K, 10) + 1]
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
        # h's value c₀ is the same closed form at orders 0 and 1, within 1.06 eps of h
        # (`test/scans/b88_h_switch.jl src`), and e changes by at most h's relative change. Bound (b):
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
# y_s. Measured by `test/scans/b88_h_switch.jl src` over these and its own points: at most 0.091 of
# the bound; the largest error of a coefficient grows from 1.06 eps at order 0 to 68 eps at order 3,
# 5.5e4 eps at order 9 and 1.6e5 eps at order 10 (at the next float above y_s, where the ratio to
# the bound is at most 0.075).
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
# written out from the spec in 2000-bit BigFloat. Bound (b): 230·eps relative. Its parts:
# - c·eps·N with c = 1 and N = 132 roundings of eps/2 on the path of the σσ coefficient: 20 series
#   operations with at most 3 products per coefficient, 6 roundings each (n^(−4/3), n^(4/3) and the
#   inverse of 1 + γβ·y·h, 2 Horner steps each; the two products and the scaling of y; the 2 Horner
#   steps of `compose` for h; γβ·y·h, 1 + …, β·y·(…), the sum with C_x, the product with n^(4/3),
#   the factor −2 and the scaling of `derivatives`), 120, and the 3 scalar kernels, 12;
# - h's coefficients c₀ … c₂, within 2·`h_bound`: 12, 81 and 90.1·eps relative at every y₀ ≤ 0.085
#   (centered form), the largest raised by the cancellation below to 97·eps.
# Together 229·eps, rounded up to 230. The cancellation: at the floor y₀ = x_σ² is at most 0.085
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
        @test 0 < worst[k] <= 230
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

# The form of `_b88_large` (x_σ² above y_l = `_B88_LARGE_Y`) against (E3) and (E4) as written
# (`PlainB88`), entry by entry (`large_form_errors`). The per-entry oracle `exact_spec` is src's own
# code in BigFloat, so this item is what ties that form to the spec. Bound (c): 1e-140 relative per
# entry; measured at most 7.6e-149 (`test/scans/gga_domain.jl b88-large`).
@testitem "b88_x large-gradient form against the plain spec formulas" setup = [BLYPReference] begin
    using .BLYPReference: large_form_errors
    @test large_form_errors() <= 1.0e-140
end

# Orders 0 to 10 over the points of `sweep_points` (as for pbe_x), each at s² (restricted) or s_σ²
# (per channel) of 0, 1 and 1 − 2^−10 of the order's limit, where σ is finite, polarized with each
# σ_αβ of `sigma_ab_variants` (b88_x does not depend on σ_αβ). A Float32 call
# evaluates in Float64 above `_float32_max_order` and rounds each output. Oracle: `oracle`.
# Bounds: `point_bound`, per entry against the largest normalized coefficient of its order
# (`error_eps`); an entry whose exact value exceeds floatmax(T) must be infinite, with its sign where
# it is above the bound, and no NaN passes.
@testitem "b88_x at orders 0 to 10" setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound, gradient, sigma_ab_variants, sweep_points
    for T in (Float32, Float64), K in 0:10
        f = b88_x(T)
        lim = PureXC._b88_x_s2_max(T, Val(K))
        b = point_bound(f, T, K)
        for ρ in sweep_points(f, T, K), g in (big(0), big(1), big(lim) * (1 - big(2.0)^-10))
            σ0 = gradient(T, ρ, g)
            all(isfinite, σ0) || continue
            for σ in sigma_ab_variants(σ0)
                @test point_error(f, K, ρ, σ; allow = b) <= b
            end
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

# Oracle: the spec gga_c_lyp section 9 reference rows (Libxc 7.0.0, Float64), orders 0 and 1.
# Tolerance (a): 1e-6 relative, the user's floor; the spec measured the difference of its equations
# in BigFloat from these rows at ≤ 1.9e-15, and at 3.2e-13 in the last row (n_β/n = 1e-3). The
# positive zk at n = 0.01, σ = 0.001 is the formula's value (spec section 9).
@testitem "reference values of lyp_c" begin
    rows = (
        (1.0e-4, 1.0e-10, -0.00577239842787402, -0.007498778202067181, 9.928114639046763),
        (0.01, 0.001, 0.014631075613912317, -0.07172821668465287, 0.35598201699276016),
        (1.0, 0.5, -0.04701120977382874, -0.05243885400951806, 0.00034159045647024194),
        (100.0, 1.0e4, -0.06214167453022569, -0.06392765256305948, 1.4268990087431405e-7),
        (
            (0.3, 0.1), (0.02, 0.005, 0.01), -0.03525989227948791,
            (-0.02434887112370944, -0.09016916861987288), (-0.0011254355589898804, 0.006489926427335588, 0.0076153619863254685),
        ),
        (
            (1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), -0.000282694263378925,
            (-3.207696957525892e-5, -0.28286063399488437), (-4.108349339381812e-6, 0.004955209818492306, 0.003722644014182662),
        ),
    )
    total(ρ::Real) = ρ
    total(ρ::Tuple) = ρ[1] + ρ[2]
    reldiff(got::Real, want::Real) = abs(got - want) / abs(want)
    reldiff(got::Tuple, want::Tuple) = maximum(map(reldiff, got, want))
    f = lyp_c()
    for (ρ, σ, zk, vrho, vsigma) in rows
        r = xc_derivatives(f, Val(1), ρ, σ)
        @test reldiff(r.e / total(ρ), zk) <= 1.0e-6
        @test reldiff(r.vrho, vrho) <= 1.0e-6
        @test reldiff(r.vsigma, vsigma) <= 1.0e-6
    end
    @test energy_density(f, 0.01, 0.001) > 0
end

# Spec gga_c_lyp, sections 5 and 7: the constants and thresholds. Exact: a, b, c, d are the
# decimals of the spec, the thresholds those of section 7, and C_F and 2^(11/3)·C_F are the exact
# expressions in 256-bit BigFloat rounded once. The BigFloat values agree with the spec's decimals,
# which are truncated, to within one unit of their last printed digit.
@testitem "lyp_c constants" begin
    f = lyp_c()
    @test (f.a, f.b, f.c, f.d) == (0.04918, 0.132, 0.2533, 0.349)
    @test (f.thresholds.density, f.thresholds.sigma, f.thresholds.zeta) == (1.0e-14, 2.1544346900318888e-19, 2.220446049250313e-16)
    @test f.thresholds.sigma_floor == 4.6415888336128007e-38
    cf = 3 / big(10) * cbrt(3 * big(π)^2)^2
    @test PureXC._lyp_cf(Float64) == Float64(cf) && PureXC._lyp_cf(Float32) == Float32(cf)
    @test PureXC._lyp_cf2(Float64) == Float64(2^(big(11) / 3) * cf) && PureXC._lyp_cf2(Float32) == Float32(2^(big(11) / 3) * cf)
    @test abs(cf - big"2.871234000188191815942") <= big"1e-21"
    @test abs(2^(big(11) / 3) * cf - big"36.46239897876477") <= big"1e-14"
    @test (kind(f), family(f)) == (:correlation, :gga)
    @test lyp_c(Float32) isa PureXC.LYPCorrelation{Float32, Float32}
    @test lyp_c(Float32).thresholds.sigma_floor == Float32(2.1544346900318888e-19)^2
end

# Spec gga_c_lyp, section 7, rule 1 and the Libxc behavior there: the total density below n_thr
# (strict) gives exact zeros; restricted input from n_thr up is evaluated at the given n, with no
# per-channel cutoff and nothing raised. Oracle: the spec's Libxc 7.0.0 values. Tolerance (a):
# 1e-6 relative, the user's floor.
@testitem "lyp_c cut-off" begin
    f = lyp_c()
    close(got, want) = abs(got - want) <= 1.0e-6 * abs(want)
    for σ in (0.0, 1.0e-30)
        @test all(iszero, values(xc_derivatives(f, Val(3), 0.999e-14, σ)))
        r = xc_derivatives(f, Val(1), 1.0e-14, σ)
        @test close(r.e / 1.0e-14, -3.0357752915807657e-6)
        @test close(r.vrho, -4.0476379248213856e-6)
        es = map(n -> xc_derivatives(f, Val(0), n, σ).e / n, (1.999e-14, 2.0e-14, 2.001e-14))
        @test all(<(0), es) && allunique(es)
    end
    @test all(x -> all(iszero, x), values(xc_derivatives(f, Val(3), (0.4995e-14, 0.4995e-14), (0.0, 0.0, 0.0))))
    # Both channels raised to n_thr: the restricted values at n = 2e-14 (spec section 7).
    for x in (0.5e-14, 0.5005e-14, 0.9995e-14)
        r = xc_derivatives(f, Val(1), (x, x), (0.0, 0.0, 0.0))
        @test close(r.e / 2x, -3.8247758265115905e-6)
        @test close(r.vrho[1], -5.099601949852494e-6) && close(r.vrho[2], -5.099601949852494e-6)
    end
end

# Spec gga_c_lyp, section 7, rule 2: each channel is raised to n_thr, the derivatives are those of
# n_r·ε at the raised channels, and e = n·ε with the caller's n.
@testitem "lyp_c channels raised to the density threshold" setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound, plain_lyp
    f = lyp_c()
    σ = (1.0e-3, 0.0, 0.0)
    ref = xc_derivatives(f, Val(2), (0.01, 0.0), σ)
    for ρβ in (0.0, 5.0e-15, 1.0e-14)
        n = 0.01 + ρβ
        r = xc_derivatives(f, Val(2), (0.01, ρβ), σ)
        # Exact: the same raised channels, seeded at the same scales.
        for name in keys(ref)[2:end]
            @test getfield(r, name) == getfield(ref, name)
        end
        # e/n is the same ε: e_r is the same computation on both sides, and each side rounds e_r/n_r,
        # the product with the caller's n and the quotient by n here. Bound (b): 6 roundings of eps/2.
        @test abs(r.e / n - ref.e / 0.01) <= 3 * eps() * abs(ref.e / 0.01)
    end
    # The spec's Libxc values, where the spec finds Libxc's outputs agree with (E1) to rounding
    # (vrho_β, vsigma_αβ; section 7, "Libxc behavior") and v2rho2_ββ: tolerance (a), 1e-6 relative.
    close(got, want) = abs(got - want) <= 1.0e-6 * abs(want)
    @test close(ref.vrho[2], -0.1912674581557433)
    @test close(ref.vsigma[2], 2.1965500728902225)
    @test close(ref.v2rho2[3], 142.98584236985252)
    # zk, vrho_α, vsigma_αα and vsigma_ββ: at 1 − ζ = 2e-12 Libxc's outputs differ from (E1) by a
    # few eps/(1 − ζ) (spec section 7, "Libxc behavior": 3e-5 to 2e-4 at n_α = 1), so they are
    # compared with (E1) evaluated as written in 1024-bit BigFloat (`PlainLYP`), at the raised
    # channel (0.01, n_thr). Bound (c): `point_bound`, per entry against the largest normalized
    # coefficient of its order.
    p = (0.01, 1.0e-14)
    want = plain_lyp(2, p, σ)
    @test abs(ref.e / 0.01 - Float64(want.e / big(0.01 + 1.0e-14))) <= point_bound(f, Float64, 0) * eps() * abs(ref.e / 0.01)
    @test point_error(f, 2, p, σ; allow = 0) <= point_bound(f, Float64, 2)
    for (got, w) in ((ref.vrho[1], want.vrho[1]), (ref.vsigma[1], want.vsigma[1]), (ref.vsigma[3], want.vsigma[3]))
        @test abs(big(got) - w) <= point_bound(f, Float64, 1) * eps() * abs(w)
    end
    # (0.01, 1.5e-14) is not raised and differs.
    @test xc_derivatives(f, Val(0), (0.01, 1.5e-14), σ).e / (0.01 + 1.5e-14) != ref.e / 0.01
end

# Spec gga_c_lyp, section 7, rule 3: σ_σσ (restricted: σ) is raised to σ_thr² and σ_αβ is used as
# given; e is affine in σ, so the derivatives do not change. At n = 1e-12, e^(−cm) is 0 in Float64,
# so the σ terms vanish and the outputs are the same at every σ up to 2σ_thr² (exact: the same
# operations on the same numbers, and the seed scale of σ is 4(3π²)^(2/3)·n^(8/3) at all five).
@testitem "lyp_c σ floor" begin
    f = lyp_c()
    floor = f.thresholds.sigma_floor
    ref = xc_derivatives(f, Val(2), 1.0e-12, 0.0)
    for x in (0.5, 1.0, 1.5, 2.0)
        @test xc_derivatives(f, Val(2), 1.0e-12, x * floor) == ref
    end
    ref = xc_derivatives(f, Val(2), (0.01, 0.01), (1.0e-3, 0.0, 0.0))
    for x in (0.5, 1.0)
        # Exact: σ_ββ at or below the floor is the floor.
        @test xc_derivatives(f, Val(2), (0.01, 0.01), (1.0e-3, 0.0, x * floor)) == ref
    end
    # The derivatives at σ_ββ above the floor are the same; the value moves by the σ_ββ term.
    # Exact for the derivatives of order ≥ 1 in σ: e is affine in σ.
    r = xc_derivatives(f, Val(2), (0.01, 0.01), (1.0e-3, 0.0, 1.0e-6))
    @test r.vsigma == ref.vsigma && r.v2sigma2 == ref.v2sigma2
    @test r.e != ref.e
    # Beyond the σαβ bound the input is a caller error; Libxc clamps σαβ instead (spec section 7).
    @test_throws "xc: " xc_derivatives(f, Val(1), (0.1, 0.05), (1.0e-2, 6.0e-3, 1.0e-4))
    @test isfinite(xc_derivatives(f, Val(1), (0.1, 0.05), (1.0e-2, 9.0e-4, 1.0e-4)).e)
end

# Spec gga_c_lyp, section 4, "Properties": e is affine in (σ_αα, σ_αβ, σ_ββ) and in σ. Exact: σ
# enters the series only through products with series of the densities alone, so every coefficient
# of degree ≥ 2 in the σ variables is a sum of products with an exact zero factor.
@testitem "lyp_c is affine in σ" setup = [BLYPReference] begin
    using .BLYPReference: layout
    f = lyp_c()
    for K in 2:4, (ρ, σ) in ((0.01, 0.001), (1.0, 0.5), (1.0e-9, 1.0e-20), ((0.3, 0.1), (0.02, 0.005, 0.01)), ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6)), ((1.0, 0.0), (0.5, 0.0, 0.0)))
        r = xc_derivatives(f, Val(K), ρ, σ)
        lay = layout(ρ isa Tuple ? 2 : 1, ρ isa Tuple ? 3 : 1, K)
        nρ = ρ isa Tuple ? 2 : 1
        for (k, name) in enumerate(keys(r)), (i, α) in enumerate(lay[k][2])
            sum(α[(nρ + 1):end]) >= 2 && @test iszero(getfield(r, name)[i])
        end
    end
end

# Spec gga_c_lyp, (E4) and (E1): restricted (E4) at (n, σ) and polarized (E1) at n_α = n_β = n/2,
# σ_αα = σ_αβ = σ_ββ = σ/4 are the same function, so every restricted output equals its polarized
# partials mapped by ∂/∂n = ½(∂/∂n_α + ∂/∂n_β) and ∂/∂σ = ¼(∂/∂σ_αα + ∂/∂σ_αβ + ∂/∂σ_ββ), once per
# order (`restricted_from_polarized`). Oracle: the polarized Float64 outputs, from the other form of
# src. Bound (b), per entry: |r − m| ≤ c·eps·N·(|r| + Σ|terms|), the sum of the magnitudes of the
# restricted output and of the terms of the mapped sum, so that a cancellation among the terms is
# included. c·N = LYP_E4_E1_N; see its comment.
@testitem "lyp_c (E4) against (E1)" setup = [BLYPReference] begin
    using .BLYPReference: e4_e1_ratios, LYP_E4_E1_N, E4_E1_POINTS
    r = e4_e1_ratios()
    @test all(x -> x <= LYP_E4_E1_N, r)
    @test length(r) == 4 * length(E4_E1_POINTS)
end

# Spec gga_c_lyp, section 4 "Properties" and section 7 "Limits": at a fully polarized point
# (n_β = 0) the empty channel is raised to n_thr (rule 2) and every output is finite; each order 3
# and 4 entry in n_β of the term n_β^(8/3) diverges as n_β → 0 and is finite there only because of
# the raise. Oracle for the values: `point_error` against `exact_big`, which requires every entry to
# be finite, within `point_bound` of its order (c).
@testitem "lyp_c fully polarized" setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound, plain_lyp
    f = lyp_c()
    for K in 0:4, (ρ, σ) in (((1.0, 0.0), (1.0, 0.0, 0.0)), ((0.0, 1.0e3), (0.0, 0.0, 1.0)), ((1.0e-3, 0.0), (1.0e-8, 0.0, 0.0)), ((2.0e-14, 0.0), (0.0, 0.0, 0.0)))
        r = xc_derivatives(f, Val(K), ρ, σ)
        @test all(x -> all(isfinite, x), values(r))
        @test point_error(f, K, ρ, σ; allow = 0) <= point_bound(f, Float64, K)
    end
    # At n_α = 1e3, n_β = 1e-14 = n_thr (not raised), σ_αα = 1: zk against (E1) as written in
    # 1024-bit BigFloat, −4.130879321184712e-18; Libxc's value differs (spec section 7, "Libxc
    # behavior"). Bound (b): 24 eps relative, c = 1/2 and N = 48 roundings of eps/2. e = −4a·i·n·P −
    # X·Y, where both terms have the sign of −P and add without cancellation, so the relative error
    # of e is at most that of the larger path plus the sum and the quotient by n. The second path is
    # the longer: n, x_α, x_β, P (4); m from `fast_invcbrt` (within 4 ulps of the PureTaylor kernels,
    # 8); dm, 1 + dm, i, a·i, a·i·b (5); c·m and X from `fast_exp` (9); n·q (exact, q = 1), the
    # constant, P and the product (3); x_α^(8/3) from `fast_cbrt` and three products (11); the sum
    # with x_β^(8/3), the sum with the σ term, the product with a·i·b and with X (4); 44, with the
    # last two operations 46, rounded up to 48. The σ term is 3.58e-10 of the term with e^(−cm) at
    # σ = 0 (`gga_domain.jl lyp-margins`), and e^(−cm) does not amplify an error of m here: cm = 0.02533.
    ρ, σ = (1.0e3, 1.0e-14), (1.0, 0.0, 0.0)
    zk = xc_derivatives(f, Val(0), ρ, σ).e / (ρ[1] + ρ[2])
    want = plain_lyp(0, ρ, σ).e / (big(ρ[1]) + big(ρ[2]))
    @test abs(Float64(want) - -4.130879321184712e-18) <= eps(4.130879321184712e-18)
    @test abs(zk - want) <= 24 * eps() * abs(want)
end

# Spec gga_c_lyp, section 7 "Limits": e^(−cm) at densities where −cm is below the domain of
# `fast_exp` or where it underflows (LYP_LOW_DENSITIES), at σ = 1e-20 and at s² = 1. Every output
# entry of orders 0 to 2 is compared with the same entry of (E4) as written (`PlainLYP`, 1024-bit
# BigFloat). Where |exact| ≥ floatmin(T) the bound is relative, kind (b), c·eps(T)·N with c = 1
# and N = 64 + 4.5·(cm + (5/3)·|ln n|):
# - 64 roundings on the path of an entry of order ≤ 2: the operations of (E4) and of the series of
#   e^(−cm), n^(−5/3) and 1/(1 + dm);
# - the amplification of the error of the exponent: cm·4.5·eps from m (`fast_invcbrt`, within 4 ulps)
#   and its product with c; and, where cm > D, (5/3)·|ln n|·4.5·eps from `fast_log` in the factor
#   e^(−Δ)·n^(−5/3).
#   In Float32 the oracle holds the Float64 parameters of `lyp_c()` and the functional their Float32
#   roundings: c rounded to Float32 differs from the Float64 c by 0.37·eps(Float32) relative, which
#   moves e^(−cm) by 0.37·cm eps (30 eps at cm = 81.5), a part of the 4.5·cm term.
# Where |exact| < floatmin(T), |got − exact| ≤ floatmin(T), which admits 0. Measured
# (`test/scans/gga_domain.jl lyp-margins`): at most 536 eps, 0.72·cm, at Float64 n = 4e-11
# (v2rhosigma, cm = 741). Every output is also finite and within `point_bound` against `exact_big`
# at orders 0 to 4. Polarized, at (n − t, t) with t ∈ {1.01e-14, 1e-12} near the density threshold
# and n of LYP_LOW_DENSITIES above 2t, every entry of orders 0 to 2 is within its per-entry bound
# (`PerEntry.entries_ok`) at σ = (1e-20, 1e-21, 1e-20) and at s² = 1.
@testitem "lyp_c at low density" setup = [BLYPReference, PerEntry] begin
    using .BLYPReference: point_error, point_bound, lyp_gradient, sigma_ab_variants, plain_lyp, lyp_entries, entry_error, LYP_LOW_DENSITIES
    using .PerEntry: entries_ok
    # The rounding of c to Float32, in eps(Float32) relative (exact).
    c = lyp_c().c
    @test 0.369 < abs(big(Float32(c)) - big(c)) / big(c) / eps(Float32) < 0.37
    for (T, ns) in LYP_LOW_DENSITIES, n in ns, t in (T(1.01e-14), T(1.0e-12))
        n > 2t || continue
        ρ = (n - t, t)
        for σ in ((T(1.0e-20), T(1.0e-21), T(1.0e-20)), sigma_ab_variants(lyp_gradient(T, ρ, big(1)))...)
            @test entries_ok(lyp_c(T), Val(2), ρ, σ)
        end
    end
    for (T, ns) in LYP_LOW_DENSITIES
        f = lyp_c(T)
        for n in ns, σ in (T(1.0e-20), lyp_gradient(T, n, big(1)))
            for K in 0:4
                r = xc_derivatives(f, Val(K), n, σ)
                @test all(isfinite, values(r))
                @test point_error(f, K, n, σ; allow = 0) <= point_bound(f, T, K)
            end
            for K in 0:2, (name, got, want, cm) in lyp_entries(T, n, σ, K)
                N = 64 + 4.5 * (cm + 5 / 3 * abs(log(Float64(n))))
                @test entry_error(T, got, want) <= N
            end
        end
    end
    # The spec's Libxc vsigma at n = 1e-9, σ = 1e-20, 4.5e-99, printed to two digits: compared to
    # those digits, and to (E4) as written in 1024-bit BigFloat (`PlainLYP`) within tolerance (a),
    # 1e-6 relative.
    v = xc_derivatives(lyp_c(), Val(1), 1.0e-9, 1.0e-20).vsigma
    @test abs(v - 4.5e-99) <= 0.05e-99
    @test abs(v - plain_lyp(1, 1.0e-9, 1.0e-20).vsigma) <= 1.0e-6 * abs(v)
    # Libxc's vsigma 1.7e-285 at n = 5e-11 and 0 at n = 3e-11 (spec section 7, "Limits").
    @test abs(xc_derivatives(lyp_c(), Val(1), 5.0e-11, 1.0e-20).vsigma - 1.7e-285) <= 0.05e-285
    @test iszero(xc_derivatives(lyp_c(), Val(1), 3.0e-11, 1.0e-20).vsigma)
end

# The parameter gradients: b, c and d in turn as a Taylor variable give ∂e/∂b, ∂e/∂c and ∂e/∂d.
# Oracle: the central difference of (E1)/(E4) as written (`PlainLYP`, 1024-bit BigFloat) with step
# h = 1e-30, whose truncation error is of order h²·∂³e/∂p³/∂e/∂p ≈ 1e-60 relative. Bound (c):
# LYP_GRADIENT_BOUND eps relative; see its comment. e is linear in a: ∂e/∂a = e/a, bound (b) 4 eps
# relative (the product a·i and the quotient by a, and one rounding of each of the two products
# with the rest of e).
@testitem "lyp_c parameter gradients" setup = [BLYPReference] begin
    using PureTaylor
    using .BLYPReference: lyp_parameter_gradient_errors, lyp_with_variable, LYP_GRADIENT_POINTS, LYP_GRADIENT_BOUND
    f0 = lyp_c()
    for p in (:a, :b, :c, :d)
        f = lyp_with_variable(p)
        @test f.thresholds === f0.thresholds && all(q -> getfield(f, q) isa Taylor, (:a, :b, :c, :d))
        for (ρ, σ) in LYP_GRADIENT_POINTS
            e = energy_density(f, ρ, σ)
            @test e isa Taylor
            # Exact: the value is the same operations on the same numbers.
            @test derivatives(e, (1.0,))[1] == energy_density(f0, ρ, σ)
            p == :a && @test abs(derivatives(e, (1.0,))[2] - energy_density(f0, ρ, σ) / f0.a) <= 4 * eps() * abs(energy_density(f0, ρ, σ) / f0.a)
        end
    end
    @test all(e -> 0 <= e <= LYP_GRADIENT_BOUND, lyp_parameter_gradient_errors())
    @test_throws "xc: " xc_derivatives(lyp_with_variable(:c), Val(1), 1.0, 0.5)
end

# The forms of src against (E1) and (E4) of spec gga_c_lyp as written (`PlainLYP`, 1024-bit
# BigFloat, independent of src/gga/lyp_c.jl), at order 3, restricted and polarized, at the reference
# rows, near full polarization and where e^(−cm) is outside the domain of `fast_exp`. Errors per
# entry against the largest normalized coefficient of its order, in eps of 256-bit BigFloat. Bound
# (c): LYP_PLAIN_BOUND; see its comment.
@testitem "lyp_c forms against the plain spec formulas" setup = [BLYPReference] begin
    using .BLYPReference: lyp_plain_errors, LYP_PLAIN_BOUND
    errs = lyp_plain_errors()
    @test all(e -> e <= LYP_PLAIN_BOUND, errs)
    @test maximum(errs) > 0
end

# Orders 0 to 10 over the points of `lyp_sweep_points`, each at s² of `_lyp_c_s2_max` of 0, 1 and
# 1 − 2^−10 of the order's limit, where σ is finite. A Float32 call evaluates in Float64 above
# `_float32_max_order` and rounds each output. Oracle: `oracle`. Bounds: `point_bound`, per entry
# against the largest normalized coefficient of its order (`error_eps`); an entry whose exact value
# exceeds floatmax(T) must be infinite, with its sign where it is above the bound, and no NaN passes.
# Orders 6 to 10, whose BigFloat series dominate the cost, take `lyp_sweep_subset`, at each of the
# three s² (`lyp_orders_points`); `test/scans/gga_domain.jl lyp-run` covers every point at every
# order. In the exhaustive tier, for its runtime (its BigFloat oracle at Float32 orders 6 to 10
# dominates it); "lyp_c at orders 0 to 10, every 19th point" runs in the normal suite.
@testitem "lyp_c at orders 0 to 10" tags = [:exhaustive] setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound, lyp_orders_points
    for T in (Float32, Float64), K in 0:10
        f = lyp_c(T)
        b = point_bound(f, T, K)
        for (ρ, σ) in lyp_orders_points(T, K)
            @test point_error(f, K, ρ, σ; allow = b) <= b
        end
    end
end

# The points of "lyp_c at orders 0 to 10": every point at orders 0 to 2, and every 19th point of
# the list of `lyp_orders_points` at orders 3 to 10 (a stride coprime with the three s², the four
# σ_αβ and the 16 splits per density, so that every s², σ_αβ and split appears at some density).
# Oracle and bounds as
# there.
@testitem "lyp_c at orders 0 to 10, every 19th point" setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound, lyp_orders_points
    for T in (Float32, Float64), K in 0:10
        f = lyp_c(T)
        b = point_bound(f, T, K)
        pts = lyp_orders_points(T, K)
        for (ρ, σ) in pts[1:(K <= 2 ? 1 : 19):end]
            @test point_error(f, K, ρ, σ; allow = b) <= b
        end
    end
end

# A Float64 functional promotes Float32 inputs; a Float32 functional with Float32 inputs stays
# Float32.
@testitem "lyp_c result types" begin
    r = @inferred xc_derivatives(lyp_c(Float32), Val(3), (0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0))
    @test r.e isa Float32 && all(x -> x isa Tuple{Vararg{Float32}}, values(r)[2:end])
    @test (@inferred xc_derivatives(lyp_c(Float32), Val(2), 0.3f0, 0.02f0)).v2sigma2 isa Float32
    @test (@inferred xc_derivatives(lyp_c(), Val(2), 0.3f0, 0.02f0)).v2sigma2 isa Float64
    @test (@inferred xc_derivatives(lyp_c(), Val(1), (0.3f0, 0.1f0), (0.02f0, 0.0f0, 0.01f0))).vsigma isa NTuple{3, Float64}
    @test (@inferred energy_density(lyp_c(Float32), 0.3f0, 0.02f0)) isa Float32
    @test (@inferred xc_derivatives(lyp_c(BigFloat), Val(2), 0.3, 0.02)).v2sigma2 isa BigFloat
end

@testitem "lyp_c allocates nothing" setup = [BLYPReference] begin
    using StrictModeTest, PureTaylor
    using .BLYPReference: lyp_with_variable
    for T in (Float32, Float64)
        f = lyp_c(T)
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
        f = lyp_c(Float32)
        k32 = PureXC._float32_max_order(typeof(f))
        for K in (k32, k32 + 1)
            xc_derivatives(f, Val(K), ρ, σ)
            @test (@test_noalloc xc_derivatives(f, Val(K), ρ, σ)) isa NamedTuple
        end
    end
    # The energy density with c as a series variable.
    f = lyp_with_variable(:c)
    energy_density(f, 0.3, 0.02)
    energy_density(f, (0.3, 0.1), (0.02, 0.005, 0.01))
    @test (@test_noalloc energy_density(f, 0.3, 0.02)) isa Taylor
    @test (@test_noalloc energy_density(f, (0.3, 0.1), (0.02, 0.005, 0.01))) isa Taylor
end

# ρ = 0 and ρ = −0.0 give exact zeros at every order, and a fully polarized point equals the point
# with the empty channel at n_thr in every derivative (exact: rule 2 raises that channel to n_thr and
# the seeds are those of the raised channels), and in e/n within 2 eps (the product and quotient of
# rule 2's n·ε on one side, the quotient on the other).
@testitem "lyp_c zero and fully polarized densities" begin
    for T in (Float32, Float64), K in 0:4
        f = lyp_c(T)
        for (ρ, σ) in ((0.0, 0.0), (-0.0, 0.0), (-0.0, 1.0), (0.0f0, 1.0f0))
            @test all(iszero, values(xc_derivatives(f, Val(K), ρ, σ)))
        end
        for (ρ, σ) in (((0.0, 0.0), (0.0, 0.0, 0.0)), ((-0.0, 0.0), (1.0, -0.5, 1.0)), ((0.0f0, -0.0f0), (1.0f0, 0.0f0, 0.0f0)))
            @test all(x -> all(iszero, x), values(xc_derivatives(f, Val(K), ρ, σ)))
        end
        t = f.thresholds.density
        for (ρ, σ) in (((T(0.3), zero(T)), (T(0.02), zero(T), zero(T))), ((zero(T), T(0.3)), (zero(T), zero(T), T(0.02))))
            r = xc_derivatives(f, Val(K), ρ, σ)
            ρt = map(x -> iszero(x) ? t : x, ρ)
            r0 = xc_derivatives(f, Val(K), ρt, σ)
            @test all(x -> all(isfinite, x), values(r))
            @test values(r)[2:end] == values(r0)[2:end]
            @test abs(r.e / sum(ρ) - r0.e / sum(ρt)) <= 2 * eps(T) * abs(r0.e / sum(ρt))
        end
    end
end

# The domain limits: n_max through the per-functional method and s²_max of `_lyp_c_s2_max`. Exact:
# the limits are powers of two. At each limit the outputs are within `point_bound`; above it the
# input is a caller error.
@testitem "lyp_c domain limits" setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound, lyp_gradient, sigma_ab_variants, C3
    f64, f32 = lyp_c(), lyp_c(Float32)
    for K in 0:10
        @test PureXC._gga_density_max(f64, Float64, Val(K)) == PureXC._gga_density_max(Float64, Val(K))
        @test PureXC._gga_density_max(f32, Float32, Val(K)) == PureXC._gga_density_max(Float32, Val(K))
        @test PureXC._gga_density_max(lyp_c(BigFloat), BigFloat, Val(K)) == PureXC._gga_density_max(BigFloat, Val(K))
    end
    @test Tuple(map(K -> exponent(PureXC._lyp_c_s2_max(Float32, Val(K))), 0:10)) == (123, 122, 121, 127, 127, 127, 127, 127, 127, 127, 127)
    @test Tuple(map(K -> exponent(PureXC._lyp_c_s2_max(Float64, Val(K))), 0:10)) == (452, 444, 440, 756, 1015, 996, 972, 952, 932, 908, 888)
    @test PureXC._lyp_c_s2_max(BigFloat, Val(12)) == big(2.0)^888
    for T in (Float32, Float64), K in 0:3
        f = lyp_c(T)
        b = point_bound(f, T, K)
        nmax = PureXC._gga_density_max(f, T, Val(K))
        h = nmax / 2
        # n_max, restricted and split, at σ = 0 and at s² = 1.
        for (ρ, σ) in ((nmax, zero(T)), ((h, h), (zero(T), zero(T), zero(T))), (nmax, lyp_gradient(T, nmax, big(1))), (((h, h), v) for v in sigma_ab_variants(lyp_gradient(T, (h, h), big(1))))...)
            @test point_error(f, K, ρ, σ; allow = b) <= b
        end
        for (ρ, σ) in ((nextfloat(nmax), zero(T)), ((nmax, nmax), (zero(T), zero(T), zero(T))), (floatmax(T), zero(T)))
            @test_throws "xc: total density" xc_derivatives(f, Val(K), ρ, σ)
        end
        # The gradient limit at n = 2^-20, just inside (1 − 2^-10 of it) and twice above.
        n = T(2.0^-20)
        m = big(PureXC._lyp_c_s2_max(T, Val(K))) * C3 * big(n)^(8 // 3)
        inside = T(m * (1 - big(2.0)^-10))
        if isfinite(inside) && isfinite(T(2 * m))
            @test point_error(f, K, n, inside; allow = b) <= b
            @test_throws "xc: reduced gradient s²" xc_derivatives(f, Val(K), n, T(2 * m))
        end
    end
    # Polarized: the limit applies to σ_αα and σ_ββ at the total density of the raised channels,
    # including a channel at or below n_thr, which the check names.
    s2 = big(PureXC._lyp_c_s2_max(Float64, Val(2)))
    g = Float64(4 * s2 * C3 * big(1.0e-3)^(8 // 3))
    @test_throws "xc: reduced gradient s²_ββ" xc_derivatives(lyp_c(), Val(2), (1.0e-3, 0.0), (0.0, 0.0, g))
    @test_throws "xc: reduced gradient s²_αα" xc_derivatives(lyp_c(), Val(2), (0.0, 1.0e-3), (g, 0.0, 0.0))
    # Below the total threshold nothing is limited. The check and the predicate agree.
    for T in (Float32, Float64)
        f, t, gm = lyp_c(T), lyp_c(T).thresholds.density, floatmax(T)
        for (ρ, σ) in ((t / 2, gm), ((t / 4, t / 4), (gm, zero(T), gm)))
            @test PureXC._inputs_ok(f, Val(2), ρ, σ)
            @test isnothing(PureXC._check_inputs(f, Val(2), ρ, σ))
            @test all(x -> all(iszero, x), values(xc_derivatives(f, Val(2), ρ, σ)))
        end
        for (ρ, σ) in ((one(T), gm), ((one(T), zero(T)), (zero(T), zero(T), gm)))
            @test !PureXC._inputs_ok(f, Val(2), ρ, σ)
            @test_throws "xc: reduced gradient" PureXC._check_inputs(f, Val(2), ρ, σ)
        end
        # At a total of exactly n_thr (rule 1 is strict) the point is not cut off and so is limited,
        # restricted and polarized, with a channel at zero and with equal channels.
        for (ρ, σ) in ((t, gm), ((t, zero(T)), (gm, zero(T), zero(T))), ((t / 2, t / 2), (gm, zero(T), gm)))
            @test !PureXC._inputs_ok(f, Val(2), ρ, σ)
            @test_throws "xc: reduced gradient" PureXC._check_inputs(f, Val(2), ρ, σ)
        end
    end
end

# Per-entry accuracy at the reproducer points; oracle and bounds as in "lda_x: per-entry accuracy
# at the reproducer points" (`lda_tests.jl`). A `@test_broken` names the cause of its failure.
@testitem "b88_x: per-entry accuracy at the reproducer points" setup = [PerEntry] begin
    using .PerEntry: entries_ok, exact_entry, agrees, control_inputs, widened_ok
    g = b88_x(Float32)
    # Near s²_max(Float32, K) the coefficients c_j of `_b88_h` are subnormal in Float32, and in
    # n^(4/3)·F(y) the two terms of the product rule in the density cancel, to relative order
    # 1/ln(2√y) (e is nearly independent of n there). Above y_l the term is the form of `_b88_large`,
    # in which neither occurs.
    x1 = (1.0f0, 1.077574f16)
    @test entries_ok(g, Val(2), x1...)
    y1 = PureXC._reduced_gradient2(0.5f0, x1[2] / 4, 1.0f0)
    @test PureXC._b88_h_recurrence(y1, Val(2))[3] < floatmin(Float32)
    @test agrees(52956.35558111494, exact_entry(g, Val(2), x1, :v2rho2), 16)
    @test agrees(-2.5552187588514693e-12, exact_entry(g, Val(2), x1, :v2rhosigma), 17)
    @test agrees(1.9115955435645613e-27, exact_entry(g, Val(2), x1, :v2sigma2), 17)
    # As x1, at order 1 near s²_max(Float32, 1) = 2^85.
    x2 = (1.0f0, 1.4810064f27)
    @test entries_ok(g, Val(1), x2...)
    @test PureXC._b88_h_recurrence(PureXC._reduced_gradient2(0.5f0, x2[2] / 4, 1.0f0), Val(1))[2] < floatmin(Float32)
    @test agrees(-8.245311281016231e9, exact_entry(g, Val(1), x2, :vrho), 16)
    @test agrees(-6.514962330257898e-17, exact_entry(g, Val(1), x2, :vsigma), 16)
    # The product-rule cancellation of x1 at moderate y (y ≈ 1.6e4 here, 1.0e9 at the second point).
    @test entries_ok(g, Val(2), 1.0f0, 9800.479f0)
    @test entries_ok(g, Val(2), 1.0f0, 6.4228416f8)
    @test agrees(0.2487503576440997, exact_entry(g, Val(2), (1.0f0, 9800.479f0), :v2rho2), 16)
    @test entries_ok(g, Val(1), 1.0f0, 6.4228416f8)
    @test agrees(-46.9206714930198, exact_entry(g, Val(1), (1.0f0, 6.4228416f8), :vrho), 15)
    # Above `_float32_max_order` the default β in Float64: within `float32_bound`, and every entry
    # within `WIDENED_BOUND`.
    x4 = ((9.094947f-13, 1.0001001f-15), (9.57078f0, 0.0f0, 0.0f0))
    @test entries_ok(g, Val(3), x4...)
    @test widened_ok(g, Val(3), x4...)
    @test agrees(-1.1256906390741722e23, exact_entry(g, Val(3), x4, :v3rho3, 4), 17)
    x4b = ((2.000002f-15, 1.5000001f-15), (0.0f0, 0.0f0, 0.0f0))
    @test entries_ok(g, Val(4), x4b...)
    @test widened_ok(g, Val(4), x4b...)
    @test agrees(1.434573397521949e38, exact_entry(g, Val(4), x4b, :v4rho4, 5), 16)
    for T in (Float64, Float32), x in control_inputs(b88_x(T), T)
        @test entries_ok(b88_x(T), Val(3), x...)
    end
end

@testitem "lyp_c: per-entry accuracy at the reproducer points" setup = [PerEntry] begin
    using .PerEntry: entries_ok, exact_entry, stored_entry, agrees, control_inputs
    f = lyp_c()
    z = (0.0, 0.0, 0.0)
    z32 = (0.0f0, 0.0f0, 0.0f0)
    # Along the majority channel (n_β ≪ n_α) the derivatives of n·P are of order x_β²; n·P and the
    # fractions x_σ are formed from the minority quotient (`_lyp_fractions`).
    x1 = ((6.203818848886622e110, 1.5e-14), z)
    @test entries_ok(f, Val(1), x1...)
    @test agrees(-1.9960218783121754e-163, exact_entry(f, Val(1), x1, :vrho, 1), 17)
    x2 = ((1.0e30, 1.0e18), z)
    @test entries_ok(f, Val(1), x2...)
    @test entries_ok(f, Val(2), x2...)
    @test agrees(-8.105398449277284e-24, exact_entry(f, Val(1), x2, :vrho, 1), 16)
    # The Float32 values below were computed independently with the parameters as stored in
    # Float32, so they are compared with `exact_big` (`stored_entry`); `exact_spec` differs from it
    # by the parameter rounding δ_p (`param_shift`).
    g = lyp_c(Float32)
    # As x1, in Float32.
    x3 = ((1.0f12, 1.0f6), z32)
    @test entries_ok(g, Val(1), x3...)
    @test agrees(-8.104764102649607e-12, stored_entry(g, Val(1), x3, :vrho, 1), 16)
    # The coefficients of W along the minority channel at its default seed are below floatmin; the
    # seed of that channel is raised (`_lyp_density_seeds`), and the brace term in x_β^(8/3) is a
    # series of its own at the default seeds (`_lyp_minority_term`).
    x4 = ((1.0f12, 0.0f0), (3.828312f35, -2.6771386f35, 3.828312f35))
    @test entries_ok(g, Val(1), x4...)
    @test agrees(1.9225811909297787, stored_entry(g, Val(1), x4, :vrho, 2), 17)
    x5 = ((1.0f9, 0.0f0), (3.828312f25, -2.6771386f25, 3.828312f25))
    @test entries_ok(g, Val(2), x5...)
    @test agrees(1.8244394978287334e-9, stored_entry(g, Val(2), x5, :v2rho2, 3), 17)
    # As x4, and with the majority-channel entries vrho[1] and v2rho2[2] as in x1.
    x5b = ((1.0f12, 0.0f0), z32)
    @test entries_ok(g, Val(2), x5b...)
    @test agrees(-2.452e-34, exact_entry(g, Val(2), x5b, :v2rhosigma, 6), 4)
    x6 = ((1.0e82, 0.0), (1.7769450231950482e232, -1.242617654720297e232, 1.7769450231950482e232))
    @test entries_ok(f, Val(2), x6...)
    @test agrees(-3.0342304095108134e-71, exact_entry(f, Val(2), x6, :v2rho2, 3), 17)
    x7 = ((1.0e62, 0.0), (8.247848177605938e178, -5.767720230599832e178, 8.247848177605938e178))
    @test entries_ok(f, Val(3), x7...)
    @test agrees(2.37285429869568e-112, exact_entry(f, Val(3), x7, :v3rho3, 4), 15)
    # As x5b, at order 3.
    x7b = ((3.120861012569055e83, 0.0), z)
    @test entries_ok(f, Val(3), x7b...)
    @test agrees(7.186e-308, exact_entry(f, Val(3), x7b, :v3rho2sigma, 9), 4)
    # x_β^(8/3) is 1e-14/1e102 to the power 8/3, below the smallest subnormal, while v4rho4[5], its
    # fourth derivative in n_β, is normal: the term is carried as t·2^E (`_lyp_minority_term`).
    x8 = ((1.0e102, 0.0), z)
    @test entries_ok(f, Val(4), x8...)
    @test agrees(-1.193636290825436e-267, exact_entry(f, Val(4), x8, :v4rho4, 5), 16)
    # Near floatmax(Float32) the sum c_αα·(W·σ_αα) + c_αβ·(W·σ_αβ) + c_ββ·(W·σ_ββ) exceeds floatmax
    # in its density coefficient of order 2, and a·b times it does not: the coefficients c carry a·b.
    x9 = ((1.5506774f0, 0.00015506774f0), (1.6397583f38, 1.6397551f38, 1.6397583f38))
    @test entries_ok(g, Val(2), x9...)
    @test agrees(1.1565059717226934e36, stored_entry(g, Val(2), x9, :v2rho2, 1), 17)
    # Input conditioning, κ_in of e between 250 and 260: within `float32_bound`.
    @test 250 < PerEntry.condition_in(g, Val(0), 1.3640536f-7, 1887.5183f0).e < 260
    for K in 0:2
        @test entries_ok(g, Val(K), 1.3640536f-7, 1887.5183f0)
    end
    @test agrees(5.8856857601774446e-12, stored_entry(g, Val(0), (1.3640536f-7, 1887.5183f0), :e), 17)
    # The low-density σ band, where e^(−cm) is small: the σ seed keeps the σ coefficients normal.
    @test entries_ok(f, Val(1), 4.073802778041122e-11, 0.0)
    @test agrees(1.86427738158157e-306, exact_entry(f, Val(1), (4.073802778041122e-11, 0.0), :vsigma), 15)
    @test entries_ok(g, Val(1), 1.2589254f-8, 0.0f0)
    @test agrees(3.4845468768663656e-38, stored_entry(g, Val(1), (1.2589254f-8, 0.0f0), :vsigma), 17)
    for (h, ns, ss) in ((f, (9.1e-11, 9.5e-11), (0.0, 1.0e-20)), (g, (8.7f-8, 9.1f-8), (0.0f0, 1.0f-20))), n in ns, s in ss, K in 1:4
        @test entries_ok(h, Val(K), n, s)
    end
    # The split path (`_lyp_split_derive`) at a raised minority seed: every entry, and the mirrored
    # point (n_α the smaller channel).
    @test entries_ok(f, Val(6), (1.0e40, 2.0e-14), z)
    @test entries_ok(f, Val(2), (0.125, 6.2e113), z)
    # The watch point of the majority-channel form at order 3.
    @test entries_ok(f, Val(3), (9.948001165707006e24, 9.948001165707006e12), z)
    # The density coefficients of X, with X floored at e^(−42.5) in Float32 (`_lyp_x_bound`).
    σn = (1.0f-20, 1.0f-21, 1.0f-20)
    @test entries_ok(g, Val(2), (1.999999f-8, 1.01f-14), σn)
    @test entries_ok(g, Val(2), (2.599999f-8, 1.01f-14), σn)
    for T in (Float64, Float32), x in control_inputs(lyp_c(T), T)
        @test entries_ok(lyp_c(T), Val(3), x...)
    end
end

# Per-entry accuracy of polarized lyp_c over the fraction of the smaller channel, x_min = r for
# r = 10^−1 … 10^−30 at total densities n (both orderings of the channels), at σ = 0 and s² = 1
# with each σ_αβ of `sigma_ab_variants`,
# orders 1 to 4: Float64 at n ∈ 10^(0, 10, 26, 30, 48, 80, 110) and Float32 at n ∈ 10^(0, 2, 8, 12).
# Points outside the domain are skipped. Then Float32 at orders 1 and 2 where σ is near floatmax:
# the n at which s² of 1 − 2^−10 of s²_max(Float32, K) puts σ at 1 − 2^−10 of floatmax, at the
# splits (n/2, n/2), (0.9n, 0.1n) and (n, 1e-4·n) with each σ_αβ of `sigma_ab_variants`, and
# restricted at n, 0.9n, 0.8n and 0.5n at the
# same s² (the σ term W·((a·b·(3 + 7δ)/72)·σ) of `_energy_density`). Oracle and bounds of
# `entries_ok`: `exact_spec` at 512 bits, 1e-6 relative in Float64 and `float32_bound` in Float32.
@testitem "lyp_c per entry over the minority fraction" setup = [BLYPReference, PerEntry] begin
    using .BLYPReference: lyp_gradient, sigma_ab_variants, C3
    using .PerEntry: entries_ok
    grid(::Type{Float64}) = (1.0, 1.0e10, 1.0e26, 1.0e30, 1.0e48, 1.0e80, 1.0e110)
    grid(::Type{Float32}) = (1.0f0, 1.0f2, 1.0f8, 1.0f12)
    for T in (Float64, Float32)
        f = lyp_c(T)
        for n in grid(T), j in 1:30, K in 1:4
            r = T(10.0^-j)
            for ρ in ((n * (1 - r), n * r), (n * r, n * (1 - r))), g in (big(0), big(1)), σ in sigma_ab_variants(lyp_gradient(T, ρ, g))
                PureXC._inputs_ok(f, Val(K), ρ, σ) || continue
                @test entries_ok(f, Val(K), ρ, σ)
            end
        end
    end
    f = lyp_c(Float32)
    for K in 1:2
        s2 = big(PureXC._lyp_c_s2_max(Float32, Val(K))) * (1 - big(2.0)^-10)
        n = Float32((big(floatmax(Float32)) * (1 - big(2.0)^-10) / (s2 * C3))^(3 // 8))
        for ρ in ((n / 2, n / 2), (0.9f0 * n, 0.1f0 * n), (n, 1.0f-4 * n), n, 0.9f0 * n, 0.8f0 * n, 0.5f0 * n)
            for σ in sigma_ab_variants(lyp_gradient(Float32, ρ, s2))
                @test all(isfinite, σ) && PureXC._inputs_ok(f, Val(K), ρ, σ)
                @test entries_ok(f, Val(K), ρ, σ)
            end
        end
    end
end

# lyp_c(Float32) at order 2 at n_α = n_β = 0.03125, σ_αα = σ_ββ and σ_αβ = 0, where in pure Float32
# v2rho2_αβ exceeds its bound (the mixed density derivatives of the σ_αα and σ_ββ terms cancel; the
# table at `_float32_max_order(::Type{<:LYPCorrelation})`). Order 2 is evaluated in Float64 and
# rounded once, and every entry is within its bound, for lyp_c and for b88_x + lyp_c where b88_x
# accepts σ. Oracle and bounds of `entries_ok`: `exact_spec` at 512 bits and `float32_bound`, (b).
@testitem "lyp_c(Float32) at order 2 at σαβ = 0" setup = [PerEntry] begin
    using .PerEntry: entries_ok
    @test PureXC._float32_max_order(typeof(lyp_c(Float32))) == 1
    blyp = XC(((1, b88_x(Float32)), (1, lyp_c(Float32))))
    for s in (24.116854f0, 2.5288354f7, 2.7153163f16, 2.985522f28)
        x = ((0.03125f0, 0.03125f0), (s, 0.0f0, s))
        @test entries_ok(lyp_c(Float32), Val(2), x...)
        s < 1.0f10 && @test entries_ok(blyp, Val(2), x...)
    end
end

# σαβ at ± its largest accepted value: the first value stepping down one ulp at a time from
# √σαα·√σββ·(1 + 8 eps) that the input check accepts. At the points below it is that value itself:
# in Float64, 9.570780000627323 (σαα = σββ = 9.570780000627305) at equal channels with n = 1,
# 9.570780000627324e80 (σαα = σββ = 9.570780000627307e80) at equal channels with n = 1e30, and
# 6.077066496460806e-7 (σαα = 60.77066496460796, σββ = 6.077066496460795e-15) at the split
# (1, 1e-6); in Float32, 9.570789f0 and 6.077072f-7. At −, σαα + 2σαβ + σββ cancels to rounding at
# the equal-channel points only; at the split the total is about σαα. Each σ_cc is s² = 1 in its
# channel. Every entry against its own exact value (`entries_ok`), whose exact
# function takes the inputs exactly.
@testitem "lyp_c: per-entry accuracy at σαβ = ±√σαα·√σββ·(1 + 8 eps)" setup = [PerEntry] begin
    using .PerEntry: entries_ok
    accepted(f, x) = try
        xc_derivatives(f, Val(0), x...)
        true
    catch err
        err isa ArgumentError || rethrow()
        false
    end
    function edge(f, ρ, a::T, b::T) where {T}
        s = T(sqrt(big(a)) * sqrt(big(b)) * (1 + 8 * big(eps(T))))
        while !accepted(f, (ρ, (a, s, b)))
            s = prevfloat(s)
        end
        return s
    end
    cases = (
        (Float64, (0.5, 0.5), 9.570780000627305, 9.570780000627305, 9.570780000627323),
        (Float64, (5.0e29, 5.0e29), 9.570780000627307e80, 9.570780000627307e80, 9.570780000627324e80),
        (Float64, (1.0, 1.0e-6), 60.77066496460796, 6.077066496460795e-15, 6.077066496460806e-7),
        (Float32, (0.5f0, 0.5f0), 9.57078f0, 9.57078f0, 9.570789f0),
        (Float32, (1.0f0, 1.0f-6), 60.770664f0, 6.0770663f-15, 6.077072f-7),
    )
    for (T, ρ, a, b, c) in cases
        f = lyp_c(T)
        @test edge(f, ρ, a, b) === c
        for s in (c, -c), K in 0:4
            @test entries_ok(f, Val(K), ρ, (a, s, b))
        end
    end
end

# Above order 10 the order-10 domain limits apply: the input check of order 11 accepts
# s² = s²_max(Float64, 10) and rejects twice it.
# At order 4, with σ_αβ = −√σ_αα·√σ_ββ at s² just below s²_max(Float64, 4), the σ parts of a density
# derivative cancel, and two entries of v4rho3sigma (exact 2.7e16) overflow in their conversion at
# the default seeds (`_LYP_FINITE_ORDER`). Oracle and bound as "lyp_c at orders 0 to 10", which
# holds this point, both orderings of the channels, at its two roundings of σ_αβ; v4rho4 is ±Inf,
# its exact value beyond floatmax. The array layer gives the point outputs.
@testitem "lyp_c order 4 where a σ entry's conversion overflows" setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound
    f = lyp_c()
    b = point_bound(f, Float64, 4)
    for (ρ, σ) in (
            ((9.5367431640625e-7, 1.0e-6), (7.058318925817854e291, -7.51913407432727e291, 8.010034375311026e291)),
            ((1.0e-6, 9.5367431640625e-7), (8.010034375311026e291, -7.519134074327269e291, 7.058318925817854e291)),
        )
        @test point_error(f, 4, ρ, σ; allow = b) <= b
        p = xc_derivatives(f, Val(4), ρ, σ)
        @test all(isfinite, p.v4rho3sigma)
        ρm, σm = reshape(collect(ρ), 2, 1), reshape(collect(σ), 3, 1)
        out = xc_evaluate!(xc_outputs(f, Val(4), ρm, σm), f, Val(4), ρm, σm)
        @test all(nm -> isequal(vec(out[nm]), [p[nm]...]), keys(out))
    end
end

@testitem "lyp_c above order 10 takes the order-10 limits" begin
    f = lyp_c()
    σ = 7.900298020365633e252
    @test PureXC._lyp_c_s2_max(Float64, Val(11)) == PureXC._lyp_c_s2_max(Float64, Val(10)) == 0x1p888
    @test PureXC._inputs_ok(f, Val(11), 1.0e-6, σ)
    @test !PureXC._inputs_ok(f, Val(11), 1.0e-6, 2σ)
    @test_throws "xc: reduced gradient s²" PureXC._check_inputs(f, Val(11), 1.0e-6, 2σ)
end

# Above order 10 the point result type is concrete and the call allocates nothing, restricted and
# polarized, and the array layer gives the point outputs for lyp_c and for b88_x + lyp_c. Each array
# entry is `isequal` to its point value, or `==` where both are zero (the sign of an exact zero
# depends on the compile context).
@testitem "lyp_c above order 10: array path, type and allocations" begin
    using StrictModeTest
    f = lyp_c()
    ρp, σp = (0.3, 0.1), (0.02, 0.005, 0.01)
    @test isconcretetype(only(Base.return_types(xc_derivatives, (typeof(f), Val{11}, Float64, Float64))))
    @test isconcretetype(only(Base.return_types(xc_derivatives, (typeof(f), Val{11}, typeof(ρp), typeof(σp)))))
    xc_derivatives(f, Val(11), 0.3, 0.02)
    xc_derivatives(f, Val(11), ρp, σp)
    # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
    @test (@test_noalloc xc_derivatives(f, Val(11), 0.3, 0.02)) isa NamedTuple
    @test (@test_noalloc xc_derivatives(f, Val(11), ρp, σp)) isa NamedTuple
    ρ = [0.3 0.2 0.05; 0.1 0.2 1.0e-3]
    σ = [0.02 0.01 0.003; 0.005 -0.002 1.0e-5; 0.01 0.02 1.0e-6]
    same(a, b) = isequal(a, b) || (iszero(a) && iszero(b))
    for g in (f, XC(((1.0, b88_x()), (1.0, lyp_c()))))
        out = xc_evaluate!(xc_outputs(g, Val(11), ρ, σ), g, Val(11), ρ, σ)
        for j in axes(ρ, 2)
            p = xc_derivatives(g, Val(11), Tuple(ρ[:, j]), Tuple(σ[:, j]))
            @test all(nm -> all(i -> same(out[nm][i, j], p[nm][i]), axes(out[nm], 1)), keys(out))
        end
    end
end

# Above order 10 the order-10 domain limits apply. At n = 1e-6 and σ = 7.900298020365633e252
# (s² = s²_max(Float64, 10) = 2^888), the entries of first order in σ are formed at σ seeds
# reduced to [1, 2) where their conversion at the default seeds overflows (`_lyp_finite`):
# v11rho10sigma is 3.2397556843892266e61 (exact 3.24e61), restricted and at the split
# (1 − 1e-6, 1e-6) of nearly the same total. Every entry against its own exact value
# (`entries_ok`); v11rho11 is −Inf there, its exact value below −floatmax. The array layer gives
# the point outputs. In the exhaustive tier, for its runtime (its BigFloat oracle at order 11);
# "lyp_c above order 10 takes the order-10 limits" checks the limit in the normal suite.
@testitem "lyp_c above order 10 at the order-10 s²_max" tags = [:exhaustive] setup = [PerEntry] begin
    using .PerEntry: entries_ok
    f = lyp_c()
    σ = 7.900298020365633e252
    @test PureXC._lyp_c_s2_max(Float64, Val(11)) == PureXC._lyp_c_s2_max(Float64, Val(10)) == 0x1p888
    points = (
        (1.0e-6, σ), (1.0e-6, prevfloat(σ)),
        ((9.99999e-7, 9.99999e-13), (0.99999 * σ, 0.0, 0.0)),
    )
    for (ρ, g) in points
        d = xc_derivatives(f, Val(11), ρ, g)
        @test all(isfinite, d.v11rho10sigma)
        @test entries_ok(f, Val(11), ρ, g; got = d)
    end
    @test xc_derivatives(f, Val(11), 1.0e-6, σ).v11rho10sigma === 3.2397556843892266e61
    # Above the order-10 limit the input is rejected.
    @test_throws "xc: reduced gradient s²" xc_derivatives(f, Val(11), 1.0e-6, 2σ)
    ρ, g = [1.0e-6, 1.0e-6], [σ, prevfloat(σ)]
    out = xc_evaluate!(xc_outputs(f, Val(11), ρ, g), f, Val(11), ρ, g)
    @test all(keys(out)) do nm
        all(j -> out[nm][1, j] === xc_derivatives(f, Val(11), ρ[j], g[j])[nm], axes(out[nm], 2))
    end
end
