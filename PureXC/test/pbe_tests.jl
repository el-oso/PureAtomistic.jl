# Reference rows of the specs' "Reference values" tables (Libxc 7.0.0, Float64): ρ, σ, zk, vrho and
# vsigma. Restricted rows give numbers; polarized rows give (n_α, n_β), (σ_αα, σ_αβ, σ_ββ) and tuples.
@testmodule PBEReference begin
    using PureXC

    const PBE_X = (
        (1.0e-6, 1.0e-14, -0.009857529291178524, -0.0092956540460543, -144289.43783188995),
        (0.01, 0.001, -0.23661249554580363, -0.2340118340980689, -0.30551809986125983),
        (1.0, 0.5, -0.7406686863550702, -0.9819517873661594, -0.004204845830450659),
        (100.0, 1.0e4, -3.4289981999409207, -4.5695661996270385, -9.117751103206427e-6),
        (
            (0.3, 0.1), (0.02, 0.005, 0.01), -0.5777797708644895,
            (-0.8290883168542295, -0.5668106267843886), (-0.01666238899320948, 0.0, -0.06948722425183211),
        ),
        (
            (1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), -0.9313874433395687,
            (-1.238475205039433, -0.11231928807573745), (-0.003346181950688029, 0.0, -16.002793294311036),
        ),
    )
    const PBE_C = (
        (1.0e-6, 1.0e-14, -0.0018251719785951246, -0.006603549782069997, 163445.18311941568),
        (0.01, 0.001, -0.002082858384624374, -0.011104703381614515, 0.03379190245692333),
        (1.0, 0.5, -0.06915172038977144, -0.08203337875329407, 0.003964180823079662),
        (100.0, 1.0e4, -0.11161135888782478, -0.12321899201646803, 8.863660356898457e-6),
        (
            (0.3, 0.1), (0.02, 0.005, 0.01), -0.05688857138579849,
            (-0.05568950866256309, -0.10201373855798285),
            (0.013285863471859305, 0.026571726943718614, 0.013285863471859305),
        ),
        (
            (1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), -0.036074487176590946,
            (-0.043655184565981234, -0.27853534969333865),
            (0.0030625050689373832, 0.0061250101378747665, 0.0030625050689373832),
        ),
    )
    const FUNCTIONALS = ((pbe_x, PBE_X), (pbe_c, PBE_C))

    total(ρ::Real) = ρ
    total(ρ::Tuple) = ρ[1] + ρ[2]

    # The relative difference of each entry of `got` from `want`; an exact zero must stay zero.
    reldiff(got::Real, want::Real) = iszero(want) ? (iszero(got) ? 0.0 : Inf) : abs(got - want) / abs(want)
    reldiff(got::Tuple, want::Tuple) = maximum(map(reldiff, got, want))

    # The specs' grid: n log-spaced over [1e-6, 1e3], s ∈ {0} ∪ log-spaced [1e-3, 10] with s the
    # exchange reduced gradient, polarized at ζ ∈ {0, 0.25, −0.6, 0.95} with σ_αβ = ½√(σ_αα σ_ββ),
    # each σ_σσ at the same s for its channel. Values are rounded to Float64.
    const GRID_N = exp10.(range(-6, 3; length = 19))
    const GRID_S = [0.0; exp10.(range(-3, 1; length = 9))]
    const GRID_ζ = (0.0, 0.25, -0.6, 0.95)
    const C3 = 4 * cbrt(3 * big(π)^2)^2
    const C6 = 4 * cbrt(6 * big(π)^2)^2
    const GRID_RESTRICTED = [(n, Float64(big(s)^2 * C3 * big(n)^(8 // 3))) for n in GRID_N for s in GRID_S]
    const GRID_POLARIZED = map([(n, ζ, s) for n in GRID_N for ζ in GRID_ζ for s in GRID_S]) do (n, ζ, s)
        a, b = n * (1 + ζ) / 2, n * (1 - ζ) / 2
        saa, sbb = big(s)^2 * C6 * big(a)^(8 // 3), big(s)^2 * C6 * big(b)^(8 // 3)
        ((a, b), (Float64(saa), Float64(sqrt(saa * sbb) / 2), Float64(sbb)))
    end

    # The functional `f` with its parameters and thresholds converted exactly to BigFloat, so that it
    # is the same function as `f`.
    big_thresholds(t) = PureXC.Thresholds{BigFloat}(big(t.density), big(t.sigma), big(t.zeta), big(t.sigma_floor))
    exact_big(f::PureXC.PW92Correlation) = PureXC.PW92Correlation{BigFloat}(
        map(p -> big.(p), f.params), big(f.fz20), big_thresholds(f.thresholds)
    )
    exact_big(f::PureXC.PBEExchange) = PureXC.PBEExchange{BigFloat}(big(f.κ), big(f.μ), big_thresholds(f.thresholds))
    exact_big(f::PureXC.PBECorrelation) = PureXC.PBECorrelation{BigFloat}(
        big(f.β), big(f.γ), big(f.B), exact_big(f.pw), big_thresholds(f.thresholds)
    )

    # The oracle of the outputs of order K of `f` with result type T: `exact_big(f)`, except for a
    # Float32 call above `_float32_max_order`, which evaluates the default constants in Float64
    # (`PureXC._widened`) and whose oracle is the default functional in BigFloat with the thresholds
    # of f, `PureXC._widened(f, BigFloat)`: the `exact_spec` of PerEntry, which "a Float32 functional
    # widens to its default" checks it equals.
    oracle(f, T, K) = T === Float32 && K > PureXC._float32_max_order(typeof(f)) ? PureXC._widened(f, BigFloat) : exact_big(f)

    # n·(a·ε_c + b·H) of pbe_c, the terms of its energy, for the scale of the cancellation in ε_c + H.
    struct LinComb
        a::BigFloat
        b::BigFloat
    end
    (c::LinComb)(ε, H) = c.a * ε + c.b * H
    # ε_c with each series coefficient multiplied by 1 ± scale, the sign a fixed pseudo-random
    # function of `seed` and the coefficient's position; scale 0 leaves ε_c unchanged.
    struct Perturb
        seed::Int
        scale::BigFloat
    end
    perturb_sign(seed, i) = isodd((seed * 2654435761 + i * 40503) >> 7) ? 1 : -1
    (p::Perturb)(ε::PureXC.Taylor{N, K, M, T, L}) where {N, K, M, T, L} =
        PureXC.Taylor{N, K, M, T, L}(ntuple(i -> ε.c[i] * (1 + p.scale * perturb_sign(p.seed, i)), Val(L)))
    struct Term <: PureXC.AbstractGGA{BigFloat}
        f::PureXC.PBECorrelation{BigFloat}
        comb::LinComb
        adjust::Perturb
        thresholds::PureXC.Thresholds{BigFloat}
    end
    Term(f, c, p = Perturb(0, 0)) = Term(f, c, p, f.thresholds)
    PureXC._energy_density(t::Term, ρ, σ) = PureXC._pbe_c_energy(t.f, ρ, σ, t.comb, t.adjust)
    PureXC._energy_density(t::Term, ρ::Tuple, σ::Tuple) = PureXC._pbe_c_energy(t.f, ρ, σ, t.comb, t.adjust)
    PureXC._seed_scales(t::Term, k::Val, ρ::NTuple{2, R}, σ::NTuple{3, R}) where {R} = PureXC._seed_scales(t.f, k, ρ, σ)
    PureXC._seed_scales(t::Term, k::Val, ρ::R, σ::R) where {R} = PureXC._seed_scales(t.f, k, ρ, σ)
    PureXC._cutoff(t::Term, ρ, σ) = PureXC._cutoff(t.f, ρ, σ)
    PureXC._with_number_type(t::Term, ::Type{BigFloat}) = t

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

    # The scale of each derivative order j = 0…K at the point, in normalized Taylor coefficients:
    # the largest entry of order j of |want| (pbe_x) or of |D(n ε_c)| + |D(n H)| (pbe_c, the size of
    # the terms whose sum cancels at large t, spec gga_c_pbe section 7), at least floatmin(T). Errors
    # are measured against this per-order scale and not entry by entry or output by output: next to
    # a zero of an entry (an entry changing sign with t², say) the relative error of that entry has
    # no upper limit, while its error against the other coefficients of the same order stays at the
    # rounding level.
    function scales(f, K, ρ, σ, want, T, nrm, lay)
        vals = if f isa PureXC.PBECorrelation
            fb = exact_big(f)
            x, y = map(big, ρ), map(big, σ)
            a = U(Term(fb, LinComb(1, 0)), Val(K), x, y)
            b = U(Term(fb, LinComb(0, 1)), Val(K), x, y)
            [abs.([getfield(a, n)...]) .+ abs.([getfield(b, n)...]) for n in keys(want)]
        else
            [abs.([getfield(want, n)...]) for n in keys(want)]
        end
        sc = fill(big(floatmin(T)), K + 1)
        for (k, (j, _)) in enumerate(lay)
            sc[j + 1] = max(sc[j + 1], maximum(vals[k] .* nrm[k]))
        end
        return sc
    end

    # The largest error of the outputs `got`, in the type T, against `want`, in units of eps(T): for
    # each entry, its normalized error (|got − want| − floatmin(T))·∏s^α/α! less `less` (normalized,
    # at least zero), over the scale of its order. floatmin(T) is the absolute accuracy to which an
    # output of type T can hold a value: below it, an exact entry underflows. A NaN fails (Inf). An entry whose exact value fits in T must be
    # finite; one whose exact value exceeds floatmax(T) must be infinite, and with the exact sign
    # where its normalized size, less `less`, is above `bound` (eps(T) of its order's scale): below
    # that the sign is not determined to the working accuracy.
    function error_eps(got, want, nrm, lay, sc, T; less = nothing, bound = Inf)
        worst = 0.0
        for (k, name) in enumerate(keys(want))
            j = lay[k][1]
            g, w = [getfield(got, name)...], [getfield(want, name)...]
            for i in eachindex(w)
                isnan(g[i]) && return Inf
                d = isnothing(less) ? big(0) : less[k][i]
                if abs(w[i]) <= floatmax(T)
                    isfinite(g[i]) || return Inf
                    e = max(abs(big(g[i]) - w[i]) - floatmin(T), 0) * nrm[k][i]
                    worst = max(worst, Float64(max(e - d, 0) / sc[j + 1] / eps(T)))
                else
                    isinf(g[i]) || return Inf
                    sign(g[i]) == sign(w[i]) || abs(w[i]) * nrm[k][i] - d <= bound * eps(T) * sc[j + 1] || return Inf
                end
            end
        end
        return worst
    end

    # The sensitivity of pbe_c's outputs to the rounding of ε_c: for each entry, the largest change,
    # in BigFloat, when every series coefficient of ε_c is changed by one ulp of the evaluation type
    # S (relative eps(S), two fixed sign patterns). Near full polarization, where z = −ε_c/(γφ³)
    # changes by about 91 per unit of ζ, and at y = A·t² ≈ 1, this is far larger than the rounding of
    # the other terms; measured, the Float64 errors there are of its size.
    function sensitivity(f, K, ρ, σ, want, S)
        fb = exact_big(f)
        x, y = map(big, ρ), map(big, σ)
        outs = [U(Term(fb, LinComb(1, 1), Perturb(seed, big(eps(S)))), Val(K), x, y) for seed in (1, 2)]
        d(o, n) = abs.([getfield(o, n)...] .- [getfield(want, n)...])
        return [max.(d(outs[1], n), d(outs[2], n)) for n in keys(want)]
    end

    # The constant c of the sensitivity term: the bound of a pbe_c point grows by c times the
    # entry's sensitivity (`sensitivity`), bound (c). Measured at the points near full polarization
    # and y ≈ 1 (orders 3 to 6, Float64): with errors per entry against the scale of its order, none
    # exceeds the plain bound, so the term changes no result there.
    const SENSITIVITY_C = 8

    # The kind (b) bound at orders 0 to 3, in eps of the order scale: N of the derivation in "PBE
    # functionals agree with BigFloat", 7800 for pbe_c (N = 7848 to two significant figures) and 760
    # for pbe_x.
    bound_b(f) = f isa PureXC.PBECorrelation ? 7800.0 : 760.0

    # The error of `f` at order K at (ρ, σ) against `exact_big(f)`, in eps(T) of the result type,
    # per entry against the scale of its order (`error_eps`). `allow` is the bound it will be
    # compared with. For pbe_c, where the plain error exceeds it, each entry's error is first reduced
    # by SENSITIVITY_C times its sensitivity (at most to zero), so that the comparison allows the
    # change from rounding ε_c by one ulp.
    function point_error(f, K, ρ, σ; allow = Inf)
        T = PureXC._result_type(f, ρ, σ)
        got = xc_derivatives(f, Val(K), ρ, σ)
        want = U(oracle(f, T, K), Val(K), map(big, ρ), map(big, σ))
        S = PureXC._evaluation_type(f, T, Val(K))
        lay = layout(ρ isa Tuple ? 2 : 1, ρ isa Tuple ? 3 : 1, K)
        nrm = normalizers(f, K, ρ, σ, S, lay)
        sc = scales(f, K, ρ, σ, want, T, nrm, lay)
        err = error_eps(got, want, nrm, lay, sc, T; bound = allow)
        (err <= allow || !(f isa PureXC.PBECorrelation) || isnan(err)) && return err
        Δ = sensitivity(f, K, ρ, σ, want, S)
        return error_eps(got, want, nrm, lay, sc, T; less = [SENSITIVITY_C .* Δ[k] .* nrm[k] for k in eachindex(nrm)], bound = allow)
    end

    # The bound of a point of the orders-0-to-4 items and of the t²_max scan
    # (`test/scans/pbe_c_t2_max.jl`), in eps of the order scale. At order 4 the bound is of kind
    # (c), about 10 times the largest error that `test/scans/point_bounds.jl` measures over every
    # point it covers: the points of "PBE functionals at orders 0 to 3" and "PBE functionals at
    # order 4", and the rows of the t² scan up to the order's limit, for pbe_x and pbe_c, restricted and polarized. The error is that of
    # `point_error` (for pbe_c reduced by its sensitivity, as the comparison with the bound takes
    # it). 1 ± ζ is formed from the channels (spec gga_c_pbe, section 7, rule 4), so near full
    # polarization it adds no conditioning:
    # - Float32 above `_float32_max_order`, evaluated in Float64 with the default constants and
    #   rounded (order 4): 5, against `oracle`, measured at most 0.49 (restricted pbe_c, K = 4;
    #   pbe_x 0.47);
    # - K ≤ 3: `bound_b`, bound (b);
    # - K = 4: 300, bound (c).
    function point_bound(f, ρ, T, K)
        T === Float32 && K > PureXC._float32_max_order(typeof(f)) && return 5.0
        return K <= 3 ? bound_b(f) : 300.0
    end

    # σ at the reduced gradient g (s² or t²), from the exact values, rounded to T. Polarized pbe_c
    # takes σ_αα = σ_αβ = σ_ββ, so that the total σ is 4σ_αα.
    function gradient(f, T, ρ, g)
        if f isa PureXC.PBEExchange
            ρ isa Tuple || return T(g * C3 * big(ρ)^(8 // 3))
            a, b = g * C6 * big(ρ[1])^(8 // 3), g * C6 * big(ρ[2])^(8 // 3)
            return (T(a), T(sqrt(a * b) / 2), T(b))
        end
        t = big(f.thresholds.density)
        ρ isa Tuple || return T(g * PureXC._pbe_t_scale(max(big(ρ), t), big(1.0)))
        a, b = max(big(ρ[1]), t), max(big(ρ[2]), t)
        s = g * PureXC._pbe_t_scale(a + b, PureXC._pbe_phi(PureXC._zeta_parts(a, b)..., big(f.thresholds.zeta))) / 4
        return (T(s), T(s), T(s))
    end

    # The densities and splits of the orders-0-to-4 items at order K in type T: restricted n and
    # the polarized splits of each n.
    function sweep_points(build, T, K)
        P = exponent(PureXC._gga_density_max(T, Val(K)))
        ns = [ldexp(one(T), p) for p in unique([-20; 0:16:P; 5; P])]
        push!(ns, build === pbe_x ? T(2.5e-15) : T(1.0e-12))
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


    # gga_c_pbe (E1)–(E3) as written, with rule 4 for φ, for a BigFloat `PBECorrelation`: the
    # oracle of "PBE forms against the plain spec formulas".
    struct PlainC <: PureXC.AbstractGGA{BigFloat}
        f::PureXC.PBECorrelation{BigFloat}
        thresholds::PureXC.Thresholds{BigFloat}
    end
    PureXC._seed_scales(p::PlainC, k::Val, ρ::NTuple{2, T}, σ::NTuple{3, T}) where {T} = PureXC._seed_scales(p.f, k, ρ, σ)
    PureXC._seed_scales(p::PlainC, k::Val, ρ::T, σ::T) where {T} = PureXC._seed_scales(p.f, k, ρ, σ)
    PureXC._cutoff(p::PlainC, ρ, σ) = PureXC._cutoff(p.f, ρ, σ)
    function plain_H(f, n, φ, g, ε)
        β, γ, B = f.β, f.γ, f.B
        t2 = big(π) * g / (16 * φ^2 * (3 * big(π)^2 * n)^(1 // 3) * n^2)
        A = β / γ / expm1(-ε / (γ * φ^3))
        return γ * φ^3 * log1p(β / γ * t2 * (1 + B * A * t2) / (1 + A * t2 + B * A^2 * t2^2))
    end
    plain_rs(n) = (3 / (4 * big(π) * n))^(1 // 3)
    function PureXC._energy_density(p::PlainC, ρ, σ)
        t = p.f.thresholds
        n, g = PureXC._raise(ρ, t.density), PureXC._raise(σ, t.sigma_floor)
        ε = PureXC._pw92_eps(p.f.pw, plain_rs(n))
        return n * (ε + plain_H(p.f, n, one(BigFloat), g, ε))
    end
    plain_pow23(x, εζ) = ifelse(PureXC.value(x) < εζ, zero(x) + εζ^(2 // 3), PureXC._raise(x, εζ)^(2 // 3))
    function PureXC._energy_density(p::PlainC, ρ::Tuple, σ::Tuple)
        t = p.f.thresholds
        a, b = PureXC._raise(ρ[1], t.density), PureXC._raise(ρ[2], t.density)
        g = PureXC._raise(PureXC._raise(σ[1], t.sigma_floor) + 2 * σ[2] + PureXC._raise(σ[3], t.sigma_floor), t.sigma_floor)
        n = a + b
        ζ = (a - b) / n
        φ = (plain_pow23(1 + ζ, t.zeta) + plain_pow23(1 - ζ, t.zeta)) / 2
        ε = PureXC._pw92_eps(p.f.pw, plain_rs(n), ζ, PureXC.value(1 + ζ), PureXC.value(1 - ζ), t.zeta)
        w = ε + plain_H(p.f, n, φ, g, ε)
        return PureXC._with_value(n * w, (PureXC.value(ρ[1]) + PureXC.value(ρ[2])) * PureXC.value(w))
    end

    # Whether polarized pbe_c (BigFloat) takes the rule-4 split form of `_pbe_H` (y ≤ 1, X > 1) at
    # the point, where src forms n·γφ³·log(1 + 1/X) apart (`_pbe_c_t3`).
    function t3_form(f, ρ, σ)
        t = f.thresholds
        a, b = max(ρ[1], t.density), max(ρ[2], t.density)
        ζ, up, um = PureXC._zeta_parts(a, b)
        min(up, um) < t.zeta || return false
        n = a + b
        ε = PureXC._pw92_eps(f.pw, PureXC._seitz_radius(n), ζ, up, um, t.zeta)
        return PureXC._pbe_H(f, n, PureXC._pbe_phi(ζ, up, um, t.zeta), σ[1] + 2σ[2] + σ[3], ε, true)[5]
    end

    # The error at each point where rule 4 replaces the factor of the smaller channel, order 3, and
    # whether the point takes the split form (`t3_form`): every entry of pbe_c against the plain
    # formulas (`PlainC`) at `bits` bits, relative to the entry itself, in eps of 256-bit BigFloat,
    # at full polarization in either channel and at a smaller channel of r·n above n_thr, for pbe_c
    # in Float64 at n = 1e4, 1e30 and 1e70 (r = 1e-20) and in Float32 (ε_ζ = eps(Float32)) at n = 1e-6
    # and 1 (r = 1e-9), at t² ∈ {0.75, 1e3, 1e10}. The plain form composes in (n, ζ), whose
    # cancellations the extra bits absorb.
    function rule4_plain_errors(bits)
        K = 3
        errs = Tuple{Float64, Bool}[]
        for (f, ns, r) in ((pbe_c(), (1.0e4, 1.0e30, 1.0e70), 1.0e-20), (pbe_c(Float32), (1.0e-6, 1.0), 1.0e-9))
            fb = exact_big(f)
            plain = PlainC(fb, fb.thresholds)
            for n in ns, t2 in (0.75, 1.0e3, 1.0e10), ρ in ((n, 0.0), (0.0, n), (n, r * n))
                a, b = map(x -> max(big(x), fb.thresholds.density), ρ)
                s = Float64(big(t2) * PureXC._pbe_t_scale(a + b, PureXC._pbe_phi(PureXC._zeta_parts(a, b)..., fb.thresholds.zeta)) / 4)
                x, y = map(big, ρ), big.((s, s, s))
                want = setprecision(() -> U(plain, Val(K), x, y), BigFloat, bits)
                got = U(fb, Val(K), x, y)
                flat(o) = collect(Iterators.flatten(map(v -> v isa Tuple ? v : (v,), values(o))))
                err = maximum(zip(flat(got), flat(want))) do (g, w)
                    iszero(w) ? (iszero(g) ? 0.0 : Inf) : Float64(abs(g - w) / abs(w) / eps(BigFloat))
                end
                push!(errs, (err, t3_form(fb, x, y)))
            end
        end
        return errs
    end

    # The points of the orders-0-to-4 items at the orders `Ks`, Float32 and Float64, pbe_x and
    # pbe_c; `test` is called with each error and its bound.
    function order_sweep(Ks, test)
        for T in (Float32, Float64), build in (pbe_x, pbe_c), K in Ks
            f = build(T)
            lim = build === pbe_x ? PureXC._pbe_x_s2_max(T, Val(K)) : PureXC._pbe_c_t2_max(T, Val(K))
            for ρ in sweep_points(build, T, K)
                for g in (big(0), big(1), big(lim) * (1 - big(2.0)^-10))
                    σ = gradient(f, T, ρ, g)
                    all(isfinite, σ) || continue
                    b = point_bound(f, ρ, T, K)
                    test(point_error(f, K, ρ, σ; allow = b), b)
                end
            end
        end
        return nothing
    end

end

# Oracle: the specs' Libxc 7.0.0 reference rows. Tolerance (a): 1e-6 relative, the user's floor;
# the specs measured the difference of their equations in BigFloat from these rows at ≤ 1.2e-13
# (gga_x_pbe) and ≤ 1.2e-14 (gga_c_pbe). Libxc's exact zeros (vsigma_αβ of exchange) are exact.
@testitem "reference values of the PBE functionals" setup = [PBEReference] begin
    using .PBEReference: FUNCTIONALS, total, reldiff
    for (build, rows) in FUNCTIONALS
        f = build()
        for (ρ, σ, zk, vrho, vsigma) in rows
            r = xc_derivatives(f, Val(1), ρ, σ)
            @test reldiff(r.e / total(ρ), zk) <= 1.0e-6
            @test reldiff(r.vrho, vrho) <= 1.0e-6
            @test reldiff(r.vsigma, vsigma) <= 1.0e-6
            # Exact: the value is formed by the same operations at every order.
            @test energy_density(f, ρ, σ) == r.e
        end
    end
    # γ = (1 − ln 2)/π², the double nearest the exact value (spec gga_c_pbe, section 5), and μ as
    # Libxc reports it (spec gga_x_pbe, section 5). Exact: constants.
    @test pbe_c().γ == 0.031090690869654894
    @test pbe_c(Float32).γ == Float32((1 - log(big(2))) / big(π)^2)
    @test pbe_c(BigFloat).γ == (1 - log(big(2))) / big(π)^2
    @test (pbe_c().β, pbe_c().B) == (0.06672455060314922, 1.0)
    # β in BigFloat is the decimal 0.06672455060314922. Called through runtime dispatch: a call
    # compiled into this item folds the method into its caller, and its line records no count.
    @test pbe_c(BigFloat).β == Base.invokelatest(PureXC._pbe_c_beta, BigFloat) == big"0.06672455060314922"
    @test (pbe_x().κ, pbe_x().μ) == (0.804, 0.2195149727645171)
    @test pbe_c().pw == lda_c_pw_mod()
    @test (kind(pbe_x()), kind(pbe_c()), family(pbe_x())) == (:exchange, :correlation, :gga)
    for (f, n, s) in ((pbe_x(), 1.0e-15, 1.0000000000000027e-20), (pbe_c(), 1.0e-12, 1.0000000000000021e-16))
        @test (f.thresholds.density, f.thresholds.sigma, f.thresholds.zeta) == (n, s, 2.220446049250313e-16)
        @test f.thresholds.sigma_floor == s^2
    end
end

# Spec gga_x_pbe, section 7, rules 1 and 2: restricted input is cut off for n ≤ 2 n_thr, a channel
# at or below n_thr contributes exact zeros.
@testitem "pbe_x cut-off and per-channel rule" begin
    f = pbe_x()
    for n in (0.999, 1.0, 1.001, 1.999, 2.0) .* 1.0e-15
        @test all(iszero, values(xc_derivatives(f, Val(3), n, 0.0)))
    end
    # Oracle: the spec's zk = −9.3152e-6 at n = 2.001e-15, σ = 0. Tolerance (a): half a unit in the
    # last printed digit.
    @test abs(xc_derivatives(f, Val(0), 2.001e-15, 0.0).e / 2.001e-15 + 9.3152e-6) <= 0.5e-10
    ref = xc_derivatives(f, Val(3), (0.01, 0.0), (1.0e-3, 0.0, 0.0))
    for ρβ in (0.0, 5.0e-16, 1.0e-15)
        r = xc_derivatives(f, Val(3), (0.01, ρβ), (1.0e-3, 0.0, 0.0))
        # Oracle: the spec's zk. Tolerance (a): 1e-6 relative, the user's floor.
        @test abs(r.e / (0.01 + ρβ) + 0.27975390539018097) <= 1.0e-6 * 0.27975390539018097
        # Exact: the β channel contributes exact zeros (Libxc reports vrho_β ≈ 7e-17 from its
        # channel raised to n_thr), and the α channel is the same computation at all three points.
        @test iszero(r.vrho[2]) && iszero(r.vsigma[3])
        @test r == ref
        # Exact: the β channel alone is the same computation as the α channel alone, so every field
        # is that of `ref` with α and β exchanged (in v2sigma2, the σ pairs (αα, αα) … (ββ, ββ) in
        # the order 6, 5, 3, 4, 2, 1).
        m = xc_derivatives(f, Val(3), (ρβ, 0.01), (0.0, 0.0, 1.0e-3))
        @test m.e == ref.e
        @test m.vrho == reverse(ref.vrho) && m.vsigma == reverse(ref.vsigma)
        @test m.v2rho2 == reverse(ref.v2rho2) && m.v2rhosigma == reverse(ref.v2rhosigma)
        @test m.v2sigma2 == ref.v2sigma2[[6, 5, 3, 4, 2, 1]]
    end
    # Exact: both channels at or below n_thr with a sum at or above it leave every output zero, at
    # order 1 (one series in the five variables) and order 3 (each channel's derivatives, merged).
    for K in (1, 3), ρ in ((1.0e-15, 5.0e-16), (5.0e-16, 1.0e-15), (1.0e-15, 1.0e-15))
        @test all(x -> all(iszero, x), values(xc_derivatives(f, Val(K), ρ, (1.0e-3, 0.0, 1.0e-3))))
    end
    # Float32 is evaluated by the energy formula. Exact at the thresholds, as above; the entries of the gradient against Float64.
    f, t = pbe_x(Float32), pbe_x(Float32).thresholds.density
    for K in (1, 3)
        @test all(iszero, values(xc_derivatives(f, Val(K), 2t, 0.0f0)))
        ref = xc_derivatives(f, Val(K), (0.01f0, 0.0f0), (1.0f-3, 0.0f0, 0.0f0))
        @test !iszero(ref.e) && xc_derivatives(f, Val(K), (0.01f0, t), (1.0f-3, 0.0f0, 0.0f0)) == ref
    end
    x = ((0.3, 0.1), (0.02, 0.005, 0.01))
    r, d = xc_derivatives(f, Val(1), map(v -> Float32.(v), x)...), xc_derivatives(pbe_x(), Val(1), x...)
    @test all(isapprox.(r.vrho, d.vrho; rtol = 1.0e-5)) && all(isapprox.(r.vsigma, d.vsigma; rtol = 1.0e-5))
end

# (E4) is a sum of one term per channel, each in that channel's density and σ_σσ alone.
@testitem "pbe_x polarized entries that couple the channels are zero" begin
    # Exact: every derivative that mixes the channels or involves σ_αβ is zero by construction.
    for T in (Float64, Float32), K in 1:4
        r = xc_derivatives(pbe_x(T), Val(K), T.((0.3, 0.1)), T.((0.02, 0.005, 0.01)))
        @test iszero(r.vsigma[2])
        K >= 2 || continue
        @test iszero(r.v2rho2[2])
        @test all(iszero, r.v2rhosigma[[2, 3, 4, 5]])
        @test all(iszero, r.v2sigma2[[2, 3, 4, 5]])
    end
end

# Spec gga_x_pbe, section 7, rule 3: σ is raised to σ_thr², and vsigma at a raised σ is the derivative
# at the floor.
@testitem "pbe_x σ floor" begin
    f = pbe_x()
    floor = 1.0000000000000027e-20^2
    @test f.thresholds.sigma_floor == floor
    ref = xc_derivatives(f, Val(2), 3.0e-15, 0.0)
    # Oracle: the spec's values. Tolerance (a): 1e-6 relative, the user's floor.
    @test abs(ref.e / 3.0e-15 + 1.0655121955534234e-5) <= 1.0e-6 * 1.0655121955534234e-5
    @test abs(ref.vsigma + 9.78023690313513e16) <= 1.0e-6 * 9.78023690313513e16
    for x in (0.5, 1.0)
        # Exact: the raised σ is the floor, and the seed scale is r(n), the same at all three points.
        @test xc_derivatives(f, Val(2), 3.0e-15, x * floor) == ref
    end
    @test xc_derivatives(f, Val(0), 3.0e-15, 1.5 * floor).e != ref.e
    # Per channel.
    r0 = xc_derivatives(f, Val(2), (0.01, 3.0e-15), (1.0e-3, 0.0, 0.0))
    @test xc_derivatives(f, Val(2), (0.01, 3.0e-15), (1.0e-3, 0.0, floor)) == r0
    @test xc_derivatives(f, Val(2), (0.01, 3.0e-15), (1.0e-3, 0.0, 1.5 * floor)).vsigma[3] != r0.vsigma[3]
    # Spec section 7, "Limits": as a channel empties its second derivatives diverge. Oracle: the
    # spec's Libxc values at (0.01, 1.5e-15), σ = (1e-3, 0, 0), printed to 3 significant digits.
    # Tolerance (a): half a unit in the last printed digit.
    r = xc_derivatives(f, Val(2), (0.01, 1.5e-15), (1.0e-3, 0.0, 0.0))
    @test abs(r.v2rho2[3] + 3.18e9) <= 0.005e9
    @test abs(r.v2sigma2[6] - 5.9e54) <= 0.05e54
end

# Spec gga_c_pbe, section 7, rule 1: one cut-off, the total density below n_thr (strict), restricted
# and polarized alike.
@testitem "pbe_c cut-off at the density threshold" begin
    f = pbe_c()
    for (ρ, σ) in ((0.999e-12, 1.0e-30), ((0.999e-12, 0.0), (1.0e-30, 0.0, 0.0)), ((0.4995e-12, 0.4995e-12), (0.0, 0.0, 0.0)))
        @test all(x -> all(iszero, x), values(xc_derivatives(f, Val(3), ρ, σ)))
    end
    # Oracle: the spec's zk = −6.6604e-5 at n = 1e-12 (σ = 0). Tolerance (a): half a unit in the
    # last printed digit.
    @test abs(xc_derivatives(f, Val(0), 1.0e-12, 0.0).e / 1.0e-12 + 6.6604e-5) <= 0.5e-9
    # At a total density of exactly n_thr the point is kept, polarized as restricted (rule 1 is strict).
    @test xc_derivatives(f, Val(0), (1.0e-12, 0.0), (0.0, 0.0, 0.0)).e < 0
    @test xc_derivatives(f, Val(0), (0.5e-12, 0.5e-12), (0.0, 0.0, 0.0)).e < 0
    for n in (1.999e-12, 2.001e-12)
        @test xc_derivatives(f, Val(0), n, 0.0).e < 0
    end
end

# Spec gga_c_pbe, section 7, rule 2: each channel is raised to n_thr, the derivatives are those at
# the raised densities, and e = n·(ε_c + H) with the caller's n.
@testitem "pbe_c channels raised to the density threshold" begin
    f = pbe_c()
    # Oracle: the spec's values. Tolerance (a): 1e-6 relative, the user's floor.
    for (σ, zk, vβ, v2ββ) in (
            ((1.0e-3, 0.0, 0.0), -0.0006198385727128573, 3.818163979061827, -1.2791281029994136e12),
            ((1.0e-4, 0.0, 0.0), -0.010227071671042167, 16.23626753063028, nothing),
        )
        ref = xc_derivatives(f, Val(2), (0.01, 0.0), σ)
        for ρβ in (0.0, 0.5e-12, 1.0e-12)
            n = 0.01 + ρβ
            r = xc_derivatives(f, Val(2), (0.01, ρβ), σ)
            @test abs(r.e / n - zk) <= 1.0e-6 * abs(zk)
            @test abs(r.vrho[2] - vβ) <= 1.0e-6 * abs(vβ)
            isnothing(v2ββ) || @test abs(r.v2rho2[3] - v2ββ) <= 1.0e-6 * abs(v2ββ)
            # e/n is the same ε_c + H; bound (b): one rounding of the product and one of the
            # quotient on each side, 4 roundings of eps/2.
            @test abs(r.e / n - ref.e / 0.01) <= 2 * eps() * abs(zk)
            # Exact: the same raised densities, seeded at the same scales.
            for name in keys(ref)[2:end]
                @test getfield(r, name) == getfield(ref, name)
            end
        end
    end
    ref = xc_derivatives(f, Val(2), (1.0e-12, 1.0e-12), (1.0e-30, 0.0, 1.0e-30))
    for x in (0.5005e-12, 0.9995e-12)
        r = xc_derivatives(f, Val(2), (x, x), (1.0e-30, 0.0, 1.0e-30))
        @test abs(r.e / 2x - ref.e / 2.0e-12) <= 2 * eps() * abs(ref.e / 2.0e-12)
        for name in keys(ref)[2:end]
            @test getfield(r, name) == getfield(ref, name)
        end
    end
end

# Spec gga_c_pbe, section 7, rules 3 and 5: each σ_σσ (restricted: σ) and the total σ are raised to
# σ_thr², and vsigma at a raised σ is the derivative at the floor.
@testitem "pbe_c σ floor" begin
    f = pbe_c()
    floor = 1.0000000000000021e-16^2
    @test f.thresholds.sigma_floor == floor
    ref = xc_derivatives(f, Val(2), 1.0e-11, 0.0)
    # Oracle: the spec's values. Tolerance (a): 1e-6 relative, the user's floor.
    @test abs(ref.e / 1.0e-11 + 0.00014165595883248967) <= 1.0e-6 * 0.00014165595883248967
    @test abs(ref.vsigma - 1.9656605414274226e12) <= 1.0e-6 * 1.9656605414274226e12
    for x in (0.5, 1.0)
        # Exact: the raised σ is the floor, and the seed scale is the t-scale at n.
        @test xc_derivatives(f, Val(2), 1.0e-11, x * floor) == ref
    end
    @test xc_derivatives(f, Val(0), 1.0e-11, 1.5 * floor).e != ref.e
    # Rule 5: σ_αα + 2σ_αβ + σ_ββ = 0 is raised to the floor. Exact: the total is the floor at both
    # points and the series of the total is the same sum of the seeds.
    a = xc_derivatives(f, Val(3), (0.5, 0.5), (1.0e7, -1.0e7, 1.0e7))
    b = xc_derivatives(f, Val(3), (0.5, 0.5), (2.0, -2.0, 2.0))
    @test all(x -> all(isfinite, x), values(a))
    @test a == b
    # A total below zero by rounding, inside the σαβ bound, is raised too.
    c = 0.3^2
    r = xc_derivatives(f, Val(2), (0.5, 0.5), (c, -nextfloat(c), c))
    @test all(x -> all(isfinite, x), values(r)) && r == xc_derivatives(f, Val(2), (0.5, 0.5), (c, -c, c))
    # Beyond the bound the input is a caller error; Libxc clamps σαβ instead (spec section 7).
    @test_throws "xc: " xc_derivatives(f, Val(1), (0.1, 0.05), (1.0e-2, 6.0e-3, 1.0e-4))
    @test isfinite(xc_derivatives(f, Val(1), (0.1, 0.05), (1.0e-2, 9.0e-4, 1.0e-4)).e)
end

# Spec gga_c_pbe, section 7, rule 4: a factor (1 ± ζ)^p with 1 ± ζ < ε_ζ, in f(ζ) and φ(ζ), is the
# constant ε_ζ^p, which has no derivative. At (1e5, 0) the channel raised to n_thr gives
# 1 − ζ = 2e-17 < ε_ζ; at (1e3, 1e-6) the factors are kept. Only the qualitative effect is checked:
# the second derivative in the empty channel is moderate where the factors are constant and large
# where they are kept (spec section 7, "Limits").
@testitem "pbe_c ζ-factor replacement" begin
    f = pbe_c()
    small = xc_derivatives(f, Val(2), (1.0e5, 0.0), (1.0, 0.0, 0.0)).v2rho2[3]
    large = xc_derivatives(f, Val(2), (1.0e3, 1.0e-6), (1.0, 0.0, 0.0)).v2rho2[3]
    @test isfinite(small) && abs(small) < 1
    @test abs(large) > 100
    # Oracle: Base cbrt. Bound (b): fast_cbrt within 2 ulps, squared and summed, 8 roundings of eps/2.
    @test abs(PureXC._pbe_phi(1.0, 2.0, 0.0, eps()) - (cbrt(2.0)^2 + cbrt(eps())^2) / 2) <= 4 * eps()
end

# Rule 4 is decided on u₋ = 2n_β/n_r of the channels raised to n_thr = 1e-12, not on the rounded
# 1 − ζ: with n_β = 0 raised, u₋ is above ε_ζ at n_α = 9007 (factors kept, so
# v2rho2_ββ is large) and below it at 9008 (replaced, so v2rho2_ββ is moderate), while the rounded
# 1 − ζ is 2ε_ζ at both; exact: the values of the spec, formed by the same two roundings. Each u₋
# is 2e-5 relative from ε_ζ, far from the few ulps within which the rounded u₋ and the exact one
# can fall on different sides. Every entry at orders 0 to 3, at σ = (1e-3, 0, 0), is finite and
# within the per-entry bound (`entries_ok`, 1e-6 relative, the user's floor) of `exact_spec`,
# which applies the same rule in BigFloat.
@testitem "pbe_c ζ-factor decided on the channels" setup = [PerEntry] begin
    using PureTaylor: variable, derivatives
    using .PerEntry: entries_ok
    f = pbe_c()
    t = f.thresholds.density
    ε = f.thresholds.zeta
    @test 1 - (9007.0 - t) / (9007.0 + t) == 1 - (9008.0 - t) / (9008.0 + t) == 4.440892098500626e-16
    @test 2t / (9007.0 + t) == 2.220495170423004e-16 > ε
    @test 2t / (9008.0 + t) == 2.2202486678507988e-16 < ε
    σ = (1.0e-3, 0.0, 0.0)
    @test abs(xc_derivatives(f, Val(2), (9007.0, 0.0), σ).v2rho2[3]) > 100
    small = xc_derivatives(f, Val(2), (9008.0, 0.0), σ).v2rho2[3]
    @test isfinite(small) && abs(small) < 1
    for a in (9007.0, 9008.0), K in 0:3
        r = xc_derivatives(f, Val(K), (a, 0.0), σ)
        @test all(x -> all(isfinite, x), values(r))
        @test entries_ok(f, Val(K), (a, 0.0), σ; got = r)
    end
    # The factor (1 + x)^(2/3) of φ alone: its series is kept at 1 + x = ε_ζ and replaced by a
    # constant below (rule 4, strict). Exact: a zero derivative.
    kept = PureXC._pbe_pow23(variable(Val(1), Val(1), Val(1), ε), ε)
    gone = PureXC._pbe_pow23(variable(Val(1), Val(1), Val(1), prevfloat(ε)), ε)
    @test !iszero(derivatives(kept, (1.0,))[2])
    @test iszero(derivatives(gone, (1.0,))[2])
end

# Review focus 1: a fully polarized point gives finite values at every order, equal to the rule's
# floor behavior: the empty channel at n_thr.
@testitem "fully polarized PBE points" begin
    for f in (pbe_x(), pbe_c()), K in 0:4
        t = f.thresholds.density
        for (ρ, σ) in (((0.3, 0.0), (0.02, 0.0, 0.0)), ((0.0, 0.3), (0.0, 0.0, 0.02)), ((1.0e-6, 0.0), (1.0e-14, 0.0, 0.0)))
            r = xc_derivatives(f, Val(K), ρ, σ)
            @test all(x -> all(isfinite, x), values(r))
            # Oracle: the empty channel at n_thr. The derivatives are exact: the same raised
            # densities and σ's, seeded at the same scales. pbe_x: the channel at n_thr contributes
            # exact zeros, so e is exact too. pbe_c: e = n(ε_c + H) with the caller's n, which
            # changes by n_thr/n ≤ 1e-6, plus two roundings (bound (b)).
            w = xc_derivatives(f, Val(K), map(x -> iszero(x) ? t : x, ρ), σ)
            f isa PureXC.PBEExchange ? (@test r.e == w.e) : (@test abs(r.e - w.e) <= (1.0e-6 + 2 * eps()) * abs(w.e))
            for name in keys(r)[2:end]
                @test getfield(r, name) == getfield(w, name)
            end
        end
    end
end

# Review focus 2: ρ = 0 and ρ = −0.0 give exact zeros at every order.
@testitem "zero densities give exact PBE zeros" begin
    for build in (pbe_x, pbe_c), T in (Float32, Float64), K in 0:4
        f = build(T)
        for (ρ, σ) in ((0.0, 0.0), (-0.0, 0.0), (-0.0, 1.0), (0.0f0, 1.0f0))
            @test all(iszero, values(xc_derivatives(f, Val(K), ρ, σ)))
        end
        for (ρ, σ) in (((0.0, 0.0), (0.0, 0.0, 0.0)), ((-0.0, 0.0), (1.0, -0.5, 1.0)), ((-0.0, -0.0), (0.0, -0.0, 0.0)), ((0.0f0, -0.0f0), (1.0f0, 0.0f0, 0.0f0)))
            @test all(x -> all(iszero, x), values(xc_derivatives(f, Val(K), ρ, σ)))
        end
    end
end

# Review focus 3: at σ = 0 every derivative is finite and vsigma is its limit, the derivative at the
# floor, which at n = 1 is the derivative at σ = 0 to within the floor's s² ≈ 3e-42. The seed scale
# of σ is positive. Oracle: the limits of spec gga_x_pbe and gga_c_pbe, section 7. Bound (b):
# 16·eps relative, for at most 8 roundings on either side.
@testitem "PBE at σ = 0" begin
    n = 1.0
    c3, c6 = 4 * cbrt(3 * big(π)^2)^2, 4 * cbrt(6 * big(π)^2)^2
    r = xc_derivatives(pbe_x(), Val(4), n, 0.0)
    @test all(isfinite, values(r))
    lim = -(3 / big(4)) * cbrt(3 / big(π)) * big(n)^(4 // 3) * big(pbe_x().μ) / (c3 * big(n)^(8 // 3))
    @test abs(r.vsigma - lim) <= 16 * eps() * abs(lim)
    ρ = (0.75, 0.25)
    rp = xc_derivatives(pbe_x(), Val(4), ρ, (0.0, 0.0, 0.0))
    @test all(x -> all(isfinite, x), values(rp))
    for (i, x) in ((1, ρ[1]), (3, ρ[2]))
        lim = -(3 / big(4)) * cbrt(6 / big(π)) * big(x)^(4 // 3) * big(pbe_x().μ) / (c6 * big(x)^(8 // 3))
        @test abs(rp.vsigma[i] - lim) <= 16 * eps() * abs(lim)
    end
    @test iszero(rp.vsigma[2])
    # pbe_c: ∂e/∂σ → φ·βπ/(16(3π²)^(1/3) n^(4/3)), the same for σ_αα and σ_ββ and twice that for σ_αβ.
    β = big(pbe_c().β)
    k = β * big(π) / (16 * cbrt(3 * big(π)^2))
    r = xc_derivatives(pbe_c(), Val(4), n, 0.0)
    @test all(isfinite, values(r))
    @test abs(r.vsigma - k) <= 16 * eps() * k
    rp = xc_derivatives(pbe_c(), Val(4), ρ, (0.0, 0.0, 0.0))
    @test all(x -> all(isfinite, x), values(rp))
    φ = (cbrt(big(1.5))^2 + cbrt(big(0.5))^2) / 2
    @test all(abs.(rp.vsigma .- (φ * k, 2φ * k, φ * k)) .<= 16 * eps() * 2φ * k)
    for f in (pbe_x(), pbe_c()), x in ((n, 0.0), ((1.0, 0.0), (0.0, 0.0, 0.0)))
        @test all(>(0), PureXC._seed_scales(f, Val(4), x...))
    end
end

# Review focus 4: a Float64 functional promotes Float32 inputs; a Float32 functional with Float32
# inputs stays Float32.
@testitem "PBE result types" begin
    for build in (pbe_x, pbe_c, pbe)
        r = @inferred xc_derivatives(build(Float32), Val(3), (0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0))
        @test r.e isa Float32 && all(x -> x isa Tuple{Vararg{Float32}}, values(r)[2:end])
        @test (@inferred xc_derivatives(build(Float32), Val(2), 0.3f0, 0.02f0)).v2sigma2 isa Float32
        @test (@inferred xc_derivatives(build(), Val(2), 0.3f0, 0.02f0)).v2sigma2 isa Float64
        @test (@inferred xc_derivatives(build(), Val(1), (0.3f0, 0.1f0), (0.02f0, 0.0f0, 0.01f0))).vsigma isa NTuple{3, Float64}
        @test (@inferred energy_density(build(Float32), 0.3f0, 0.02f0)) isa Float32
    end
end

# The parameter gradient: κ as a Taylor variable gives ∂e/∂κ. Oracle: the central difference of the
# same functional in BigFloat (256 bits) with step h = 1e-20, whose truncation error is of order
# h²·∂³e/∂κ³ ≈ 1e-40 relative. Bound (c): 16·eps relative, measured at most 2.8·eps.
@testitem "pbe_x gradient in κ" setup = [PBEReference] begin
    using PureTaylor
    using .PBEReference: big_thresholds
    f0 = pbe_x()
    κ = variable(Val(1), Val(1), Val(1), f0.κ)
    f = PureXC.PBEExchange{typeof(κ)}(κ, f0.μ, f0.thresholds)
    @test f.thresholds === f0.thresholds && f.μ isa typeof(κ)
    h = big(1.0e-20)
    worst = Ref(0.0)
    for (ρ, σ) in ((1.0, 0.5), (1.0e-6, 1.0e-14), (100.0, 1.0e4), ((0.3, 0.1), (0.02, 0.005, 0.01)), ((1.0, 0.0), (0.5, 0.0, 0.0)))
        e = energy_density(f, ρ, σ)
        @test e isa Taylor
        d = derivatives(e, (1.0,))
        # The value of the energy formula against that of the generated one, a few roundings apart.
        @test d[1] ≈ energy_density(f0, ρ, σ) rtol = 8 * eps()
        fb(k) = PureXC.PBEExchange{BigFloat}(big(f0.κ) + k, big(f0.μ), big_thresholds(f0.thresholds))
        want = (energy_density(fb(h), map(big, ρ), map(big, σ)) - energy_density(fb(-h), map(big, ρ), map(big, σ))) / 2h
        err = Float64(abs(d[2] - want) / abs(want) / eps())
        worst[] = max(worst[], err)
        @test err <= 16
    end
    @test 0 <= worst[] <= 16
    @test_throws "xc: " xc_derivatives(f, Val(1), 1.0, 0.5)
end

# Mixed ρ–σ partials. Oracle: central differences in BigFloat (256 bits) of the next lower order,
# with step h = 1e-20·x: truncation error of order h² ≈ 1e-40 relative, rounding 1e-77/1e-20. This checks that the
# mixed fields hold the partials of the named variables, independently of the series code. Bound
# (c): 5e-41 relative to the largest entry of the field, measured at most 8.2e-43.
@testitem "mixed ρ–σ partials of the PBE functionals" setup = [PBEReference] begin
    using .PBEReference: exact_big
    for build in (pbe_x, pbe_c)
        fb = exact_big(build())
        ρ, σ = big.((0.3, 0.1)), big.((0.02, 0.005, 0.01))
        r = xc_derivatives(fb, Val(3), ρ, σ)
        for j in 1:3
            h = σ[j] * big(1.0e-20)
            up = xc_derivatives(fb, Val(2), ρ, ntuple(i -> i == j ? σ[i] + h : σ[i], 3))
            dn = xc_derivatives(fb, Val(2), ρ, ntuple(i -> i == j ? σ[i] - h : σ[i], 3))
            fd(name) = (getfield(up, name) .- getfield(dn, name)) ./ 2h
            # ∂vrho_i/∂σ_j = v2rhosigma[i, j]; ∂v2rho2_ab/∂σ_j = v3rho2sigma[ab, j].
            for (lower, upper, nρ) in ((:vrho, :v2rhosigma, 2), (:v2rho2, :v3rho2sigma, 3))
                want = fd(lower)
                got = getfield(r, upper)[j:3:(3 * nρ)]
                @test maximum(abs.(got .- want)) <= big(5.0e-41) * maximum(abs, getfield(r, upper))
            end
        end
    end
end

@testitem "pbe_x with a series parameter is type stable and unboxed" tags = [:checks] begin
    using StrictModeTest, PureTaylor
    # The energy density with κ as a series variable.
    f0 = pbe_x()
    κ = variable(Val(1), Val(1), Val(1), f0.κ)
    f = PureXC.PBEExchange{typeof(κ)}(κ, f0.μ, f0.thresholds)
    sigs = Any[(energy_density, (typeof(f), Float64, Float64)), (energy_density, (typeof(f), NTuple{2, Float64}, NTuple{3, Float64}))]
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test length(fs) == 2 * length(sigs) && iszero(StrictModeTest.StrictMode.nfailures(fs))
end

# Oracle: the same functional built for BigFloat (256 bits), on the same Float64 inputs converted
# exactly (`exact_big`). Each entry's error is in normalized Taylor coefficients, against the largest
# coefficient of its order (`scales`, `error_eps`): for pbe_c the size of the terms n·ε_c and n·H,
# whose sum cancels at large t (spec gga_c_pbe, section 7). Bound (b) c·eps·N (`bound_b`), with N the
# roundings of eps/2 that reach one output coefficient, counted as in "LDA functionals agree with
# BigFloat": a series operation whose coefficients are sums of at most L products rounds at most 2L
# times; a univariate function costs K = 3 Horner steps of a series product, plus 4 roundings of its
# scalar kernel (within 2 ulps). Every operation is counted, whichever form `ifelse` selects, which
# bounds the longest path.
# - pbe_c, polarized: its PW92 part, 2100 (series in n and ζ). `_pbe_H` in three variables, L = 20,
#   40 roundings: 60 series operations (φ: 3; φ², φ³: 2; q and t²: 4; z: 2; 1/E and log E: 2; y: 2;
#   1/t² and 1/y: 7; w: 5; v: 4; X: 5; 1/X: 6; log X: 6; log(1 − v) and the split: 2; the form
#   z + log(1 + (e^(−z) − 1)·v) of log(1 + X), with e^(−z) − 1 formed from e^(−z): 3; γφ³, γφ³·L and
#   (e^(−z) − 1)·v with its product by γφ³ (D): 4; the sum with ε_c, the product with n and the
#   change of variables: 3), 2400; 27 univariate functions (two (1 ± ζ)^(2/3), x^(−7/6), x^(7/6),
#   nine inverses, fast_expm1(z), fast_exp(−z), fast_expm1(−z), four fast_log, seven fast_log1p),
#   27·3·40 = 3240, and their kernels, 108. N = 2100 + 2400 + 3240 + 108 = 7848; the bound takes
#   7800.
# - pbe_x: each channel a series in at most two variables, L = 10, 20 roundings: 22 series
#   operations (s²: 3; μs² and x: 2; the x ≤ 1 form: 2; w: 3; P: 5; the x > 1 form: 3; the channel
#   sum, the constant factor and the scaling of `derivatives`: 4), 440; 5 univariate functions
#   (x^(4/3), x^(−4/3), the inverses of 1 + x, σ and 1 + w), 5·3·20 = 300, and their kernels, 20.
#   N = 760. This counts `_pbe_x_term`; the generated formula, which Float64 takes here, is held to the same bound.
# c = 1. 1 ± ζ is formed from the channels (spec gga_c_pbe, section 7, rule 4), so near full
# polarization it adds no conditioning. Largest measured: pbe_x 37.2, pbe_c 29.6.
@testitem "PBE functionals agree with BigFloat" setup = [PBEReference] begin
    using .PBEReference: GRID_RESTRICTED, GRID_POLARIZED, point_error, bound_b
    worst = Dict(pbe_x => Ref(0.0), pbe_c => Ref(0.0))
    for build in (pbe_x, pbe_c)
        f = build()
        for (ρ, σ) in Iterators.flatten((GRID_RESTRICTED, GRID_POLARIZED))
            b = bound_b(f)
            err = point_error(f, 3, ρ, σ; allow = b)
            worst[build][] = max(worst[build][], err)
            @test err <= b
        end
    end
    # The item's own largest errors, measured: pbe_x 37.17, pbe_c 29.60.
    @test 0 < worst[pbe_x][] <= 37.17
    @test 0 < worst[pbe_c][] <= 29.6
end

# The domain limits: n_max of the GGA family and the reduced-gradient limits s²_max (pbe_x, per
# channel) and t²_max (pbe_c). Exact: the measured limits are powers of two. At each limit the
# outputs are within the bound of "PBE functionals agree with BigFloat" (orders 0 to 3; order 4
# is in "PBE functionals at order 4"); above it the input is a caller error.
@testitem "PBE domain limits" setup = [PBEReference] begin
    using .PBEReference: point_error, bound_b
    @test PureXC._gga_density_max(Float64, Val(3)) == 2.0^381
    @test PureXC._gga_density_max(Float32, Val(3)) == 2.0f0^45
    @test PureXC._gga_density_max(BigFloat, Val(4)) == big(2.0)^381
    @test Tuple(map(K -> exponent(PureXC._pbe_x_s2_max(Float32, Val(K))), 0:4)) == (127, 127, 127, 127, 127)
    @test Tuple(map(K -> exponent(PureXC._pbe_x_s2_max(Float64, Val(K))), 0:4)) == (1023, 1023, 1023, 1023, 1023)
    @test Tuple(map(K -> exponent(PureXC._pbe_c_t2_max(Float32, Val(K))), 0:4)) == (19, 19, 19, 19, 127)
    @test Tuple(map(K -> exponent(PureXC._pbe_c_t2_max(Float64, Val(K))), 0:4)) == (131, 131, 131, 131, 131)
    c3 = 4 * cbrt(3 * big(π)^2)^2
    tscale(n) = PureXC._pbe_t_scale(big(n), big(1.0))
    for T in (Float32, Float64), K in 0:3
        nmax = PureXC._gga_density_max(T, Val(K))
        for build in (pbe_x, pbe_c)
            f = build(T)
            # n_max, restricted and split, at σ = 0 and at s² = 1 (pbe_x, each channel) or t² = 1 (pbe_c).
            h = nmax / 2
            g1, g2 = if build === pbe_x
                T(c3 * big(nmax)^(8 // 3)), T(4 * cbrt(6 * big(π)^2)^2 * big(h)^(8 // 3))
            else
                T(tscale(nmax)), T(tscale(nmax) / 4)
            end
            cases = (
                (nmax, zero(T)), ((h, h), (zero(T), zero(T), zero(T))),
                (nmax, g1), ((h, h), (g2, g2, g2)),
            )
            for (ρ, σ) in cases
                b = bound_b(f)
                @test point_error(f, K, ρ, σ; allow = b) <= b
            end
            for (ρ, σ) in ((nextfloat(nmax), zero(T)), ((nmax, nmax), (zero(T), zero(T), zero(T))), (floatmax(T), zero(T)))
                @test_throws "xc: total density" xc_derivatives(f, Val(K), ρ, σ)
            end
            # The gradient limit at n = 2^-20, just inside (1 − 2^-10 of it) and twice above.
            n = T(2.0^-20)
            m = build === pbe_x ? big(PureXC._pbe_x_s2_max(T, Val(K))) * c3 * big(n)^(8 // 3) :
                big(PureXC._pbe_c_t2_max(T, Val(K))) * tscale(n)
            inside = T(m * (1 - big(2.0)^-10))
            if isfinite(inside)
                @test point_error(f, K, n, inside; allow = bound_b(f)) <= bound_b(f)
                @test_throws "xc: reduced gradient" xc_derivatives(f, Val(K), n, T(2 * m))
            end
        end
    end
    # Polarized: the limit applies to each channel of pbe_x and to the total σ of pbe_c.
    c6 = 4 * cbrt(6 * big(π)^2)^2
    # s² of the channel at 1e-12 is about 1e330, above s²_max (and formed as Inf).
    @test big(1.0e300) / (c6 * big(1.0e-12)^(8 // 3)) > big(PureXC._pbe_x_s2_max(Float64, Val(2)))
    @test_throws "xc: reduced gradient s²_β" xc_derivatives(pbe_x(), Val(2), (1.0, 1.0e-12), (1.0, 0.0, 1.0e300))
    @test_throws "xc: reduced gradient s²_α" xc_derivatives(pbe_x(), Val(2), (1.0e-12, 1.0), (1.0e300, 0.0, 1.0))
    t2 = big(PureXC._pbe_c_t2_max(Float64, Val(2)))
    g = Float64(2 * t2 * PureXC._pbe_t_scale(big(2.0), big(1.0)))
    @test_throws "xc: reduced gradient t²" xc_derivatives(pbe_c(), Val(2), (1.0, 1.0), (g / 4, g / 4, g / 4))
    # A channel at or below n_thr of pbe_x is not limited: it contributes nothing.
    @test iszero(xc_derivatives(pbe_x(), Val(2), (1.0, 0.0), (1.0, 0.0, 1.0e300)).vsigma[3])
    # At the threshold, with σ = floatmax (s², t² above the limit): a pbe_x channel exactly at n_thr
    # (restricted n = 2n_thr) is cut off and so not limited; pbe_c at a total of exactly n_thr is
    # limited. The check and the predicate agree on each.
    for T in (Float32, Float64)
        t, g = pbe_x(T).thresholds.density, floatmax(T)
        for (ρ, σ) in ((2t, g), ((t, one(T)), (g, zero(T), one(T))), ((one(T), t), (one(T), zero(T), g)))
            @test PureXC._inputs_ok(pbe_x(T), Val(2), ρ, σ)
            @test isnothing(PureXC._check_inputs(pbe_x(T), Val(2), ρ, σ))
        end
        t = pbe_c(T).thresholds.density
        for (ρ, σ) in ((t, g), ((t, zero(T)), (g, zero(T), zero(T))), ((t / 2, t / 2), (g, zero(T), g)))
            @test !PureXC._inputs_ok(pbe_c(T), Val(2), ρ, σ)
            @test_throws "xc: reduced gradient t²" PureXC._check_inputs(pbe_c(T), Val(2), ρ, σ)
        end
    end
end

# Orders 0 to 4 at 2^p for p ∈ {−20} ∪ 0:16:P ∪ {5, P} up to n_max = 2^P, and at the smallest
# densities not cut off, over the splits of `_lda_density_max` (`sweep_points`), each at s² (pbe_x,
# per channel) or t² (pbe_c) of 0, 1 and the limit of order K. A Float32 call evaluates in Float64
# above `_float32_max_order` and rounds each output. Oracle: `oracle`. Bounds: `point_bound`, per
# entry against the largest normalized coefficient of its order (`error_eps`); an entry whose exact
# value exceeds floatmax(T) must be infinite, with its sign where it is above the bound, and no NaN
# passes.
#
@testitem "PBE functionals at orders 0 to 3" setup = [PBEReference] begin
    using .PBEReference: order_sweep
    order_sweep(0:3, (e, b) -> @test e <= b)
end

# Order 4 of the sweep above. Runs only with PUREXC_SWEEP=1.
@testitem "PBE functionals at order 4" tags = [:sweep] setup = [PBEReference] begin
    using .PBEReference: order_sweep
    order_sweep(4:4, (e, b) -> @test e <= b)
end

# Spec gga_c_pbe section 7: B ≥ 0; a negative or NaN B is a caller error.
@testitem "pbe_c rejects a negative B" begin
    f0 = pbe_c()
    with_B(B) = PureXC.PBECorrelation{Float64}(f0.β, f0.γ, B, f0.pw, f0.thresholds)
    @test_throws "xc: PBE correlation requires B ≥ 0, got B = -0.5" with_B(-0.5)
    @test_throws "xc: PBE correlation requires B ≥ 0, got B = NaN" with_B(NaN)
    @test with_B(0).B === 0.0
end

# The multiplier B of spec gga_c_pbe (E2): the bracket of H is (1 + B·A·t²)/(1 + A·t² + B·A²t⁴).
# Oracle: the spec's Libxc 7.0.0 zk at B = 0, 0.5 and 2. Tolerance (a): 1e-6 relative, the user's
# floor; measured at most 5.6e-15.
@testitem "pbe_c with the multiplier B" begin
    f0 = pbe_c()
    with_B(B) = PureXC.PBECorrelation{Float64}(f0.β, f0.γ, B, f0.pw, f0.thresholds)
    rows = (
        (0.1, 0.05, -0.030048344929995998, -0.028185598834314613, -0.0238211968403012),
        (1.0, 3.0, -0.06094730572071168, -0.060755891958294214, -0.060190890487385275),
        (0.01, 0.001, -0.006592785715365489, -0.0031645952863285365, -0.001237283120988128),
    )
    for (n, σ, z0, zh, z2) in rows, (B, zk) in ((0.0, z0), (0.5, zh), (2.0, z2))
        @test abs(xc_derivatives(with_B(B), Val(0), n, σ).e / n - zk) <= 1.0e-6 * abs(zk)
    end
    # Large y = A·t², where the forms of H differ from those at small y. Oracle: (E1)–(E3) written
    # out in BigFloat (256 bits), and their central difference in σ with step 1e-25·σ (truncation
    # of order 1e-50). Bound (b): 8·eps relative to n·|ε_c| for e (whose value cancels to order
    # 1/y); bound (c) for vsigma: 32·eps relative; measured at most 1.6·eps and 8.7·eps.
    bt(t) = PureXC.Thresholds{BigFloat}(big(t.density), big(t.sigma), big(t.zeta), big(t.sigma_floor))
    pw = PureXC.PW92Correlation{BigFloat}(map(p -> big.(p), f0.pw.params), big(f0.pw.fz20), bt(f0.pw.thresholds))
    β, γ = big(f0.β), big(f0.γ)
    function direct(B, n, σ)
        ε = PureXC._pw92_eps(pw, PureXC._seitz_radius(n))
        t2 = big(π) * σ / (16 * cbrt(3 * big(π)^2 * n) * n^2)
        A = β / γ / expm1(-ε / γ)
        return n * (ε + γ * log1p(β / γ * t2 * (1 + B * A * t2) / (1 + A * t2 + B * A^2 * t2^2))), n * ε
    end
    for B in (0.0, 0.5, 2.0), (n, σ) in ((1.0, 3.0), (1.0, 3.0e4), (1.0e-6, 1.0e-8), (0.01, 1.0e6), (100.0, 1.0e10))
        r = xc_derivatives(with_B(B), Val(1), n, σ)
        e, nε = direct(B, big(n), big(σ))
        h = big(σ) * big(1.0e-25)
        vσ = (first(direct(B, big(n), big(σ) + h)) - first(direct(B, big(n), big(σ) - h))) / 2h
        @test abs(r.e - e) <= 8 * eps() * abs(nε)
        @test abs(r.vsigma - vσ) <= 32 * eps() * abs(vσ)
    end
end

# The forms of src against the formulas of the specs as they stand: gga_x_pbe (E2)–(E4) and
# gga_c_pbe (E1)–(E3) with the bracket (1 + B·A·t²)/(1 + A·t² + B·A²t⁴), written here as BigFloat
# functionals on Taylor numbers, with the section-7 rules (raised densities and σ's, the channel and
# total cut-offs, the ζ-factor rule) and the seeds of the functional under test. Oracle: these
# functionals, independent of `_pbe_x_term` and `_pbe_H`; ε_c comes from the PW92 code, which is
# the spec formula as written. Compared with `exact_big(f)` at order 3, restricted and polarized, at
# points in every region of the forms: x = μs²/κ below and above 1 (pbe_x); y = A·t² and X below and
# above 1 and z = −ε_c/(γφ³) below and above 1, every reachable combination (pbe_c; at B = 0.5, 1 and 2,
# z > 1, y > 1, X ≤ 1 cannot occur, since X > (e − 1)(1 − 1/(2 + B)) > 1 there; at B = 0 it can). Errors per
# entry against the largest normalized coefficient of its order (`error_eps`), in eps of 256-bit
# BigFloat. Bound (c): 1e4, measured at most 975.
@testitem "PBE forms against the plain spec formulas" setup = [PBEReference] begin
    using PureTaylor
    using .PBEReference: exact_big, layout, normalizers, scales, error_eps, U, PlainC, rule4_plain_errors
    rs = PBEReference.plain_rs
    struct PlainX <: PureXC.AbstractGGA{BigFloat}
        f::PureXC.PBEExchange{BigFloat, BigFloat}
        thresholds::PureXC.Thresholds{BigFloat}
    end
    PureXC._seed_scales(p::PlainX, k::Val, ρ::NTuple{2, T}, σ::NTuple{3, T}) where {T} = PureXC._seed_scales(p.f, k, ρ, σ)
    PureXC._seed_scales(p::PlainX, k::Val, ρ::T, σ::T) where {T} = PureXC._seed_scales(p.f, k, ρ, σ)
    PureXC._cutoff(p::PlainX, ρ, σ) = PureXC._cutoff(p.f, ρ, σ)
    # gga_x_pbe (E2)–(E4).
    Fx(f, s2) = 1 + f.κ - f.κ / (1 + f.μ * s2 / f.κ)
    function PureXC._energy_density(p::PlainX, ρ, σ)
        t = p.f.thresholds
        n, g = PureXC._raise(ρ, t.density), PureXC._raise(σ, t.sigma_floor)
        s2 = g / (4 * cbrt(3 * big(π)^2)^2 * n^(8 // 3))
        return -(3 / big(4)) * cbrt(3 / big(π)) * n^(4 // 3) * Fx(p.f, s2)
    end
    function channel(p, ρσ, σσ)
        t = p.f.thresholds
        n, g = PureXC._raise(ρσ, t.density), PureXC._raise(σσ, t.sigma_floor)
        e = n^(4 // 3) * Fx(p.f, g / (4 * cbrt(6 * big(π)^2)^2 * n^(8 // 3)))
        return ifelse(value(ρσ) <= t.density, zero(e), e)
    end
    PureXC._energy_density(p::PlainX, ρ::Tuple, σ::Tuple) =
        -(3 / big(4)) * cbrt(6 / big(π)) * (channel(p, ρ[1], σ[1]) + channel(p, ρ[2], σ[3]))
    K = 3
    worst = Ref(0.0)
    function compare(f, plain, ρ, σ)
        want = U(plain, Val(K), map(big, ρ), map(big, σ))
        got = U(exact_big(f), Val(K), map(big, ρ), map(big, σ))
        lay = layout(ρ isa Tuple ? 2 : 1, ρ isa Tuple ? 3 : 1, K)
        nrm = normalizers(f, K, ρ, σ, Float64, lay)
        err = error_eps(got, want, nrm, lay, scales(f, K, ρ, σ, want, BigFloat, nrm, lay), BigFloat)
        worst[] = max(worst[], err)
        return err
    end
    # pbe_x: s² at x = 0.3 and 3 and at 0, 1e-3 and 1e3.
    f = pbe_x()
    plain = PlainX(exact_big(f), exact_big(f).thresholds)
    c3, c6 = 4 * cbrt(3 * big(π)^2)^2, 4 * cbrt(6 * big(π)^2)^2
    for s2 in big.((0, 1.0e-3, 0.3 * f.κ / f.μ, 3 * f.κ / f.μ, 1.0e3)), n in (1.0e-3, 1.0)
        @test compare(f, plain, n, Float64(s2 * c3 * big(n)^(8 // 3))) <= 1.0e4
        ρ = (0.75n, 0.25n)
        a, b = s2 * c6 * big(ρ[1])^(8 // 3), s2 * c6 * big(ρ[2])^(8 // 3)
        @test compare(f, plain, ρ, (Float64(a), Float64(sqrt(a * b) / 2), Float64(b))) <= 1.0e4
    end
    # pbe_c: (n, t²) points in the reachable regions of (z > 1, y > 1, X > 1).
    f0 = pbe_c()
    points = ((1.0e-6, 1.0e-3), (1.0e-6, 1.0e2), (3.0e-3, 0.75), (3.0e-3, 1.0e2), (1.0, 1.0e-2), (1.0e3, 10.0), (1.0, 1.0e3))
    regions = Set{NTuple{3, Bool}}()
    for B in (0.5, 1.0, 2.0)
        f = PureXC.PBECorrelation{Float64}(f0.β, f0.γ, B, f0.pw, f0.thresholds)
        fb = exact_big(f)
        plain = PlainC(fb, fb.thresholds)
        for (n, t2) in points
            nb = big(n)
            ε = PureXC._pw92_eps(fb.pw, rs(nb))
            z = -ε / fb.γ
            A = fb.β / fb.γ / expm1(z)
            y = A * t2
            X = fb.β / fb.γ * t2 * (1 + B * y) / (1 + y + B * y^2)
            push!(regions, (z > 1, y > 1, X > 1))
            st = PureXC._pbe_t_scale(nb, big(1.0))
            @test compare(f, plain, n, Float64(big(t2) * st)) <= 1.0e4
            # Polarized at ζ = 0.3 and −0.9, σ_αα = σ_αβ = σ_ββ with the total at the same t².
            for ζ in (0.3, -0.9)
                ρ = (n * (1 + ζ) / 2, n * (1 - ζ) / 2)
                a, b = big.(ρ)
                φ = PureXC._pbe_phi(PureXC._zeta_parts(a, b)..., fb.thresholds.zeta)
                s = Float64(big(t2) * PureXC._pbe_t_scale(a + b, φ) / 4)
                @test compare(f, plain, ρ, (s, s, s)) <= 1.0e4
            end
        end
    end
    # Every reachable combination of the three regions is covered.
    @test regions == Set([(false, false, false), (false, false, true), (false, true, false), (false, true, true), (true, false, false), (true, false, true), (true, true, true)])
    @test 0 < worst[] <= 1.0e4
    # Rule 4: every entry against the plain formulas at 512 bits (`rule4_plain_errors`), at the
    # points of the split form (y ≤ 1 and X > 1), where src forms n·γφ³·log(1 + 1/X) apart
    # (`_pbe_c_t3`), and at the others. Bound (c), measured by `test/scans/pbe_c_rule4_plain.jl`
    # (the same at 512 and 1024 bits): split form 5e3, measured at most 293; otherwise 1e3,
    # measured at most 54.7.
    res = rule4_plain_errors(512)
    @test count(last, res) == 24
    @test length(res) == 45
    for (e, split) in res
        @test e <= (split ? 5.0e3 : 1.0e3)
    end
    @test 0 < maximum(first, res)
end

# The normalized derivatives ℓ_k = L⁽ᵏ⁾(x)/k! of L(x) = log(1 + x)/x (`_log1p_ratio_coefficients`,
# the factor L(κ) of `_pbe_c_t3`) at x from 1e-15 to just below 1 and k = 0 to 4, in Float64 and
# Float32. Oracle: the series of log1p(t)/t, a quotient of PureTaylor series, at x in 2048-bit
# BigFloat; the quotient loses about k·log2(1/x) bits, below 600 here. Bound (b): (2(k + 1) + 10)·eps
# of the type: the k + 1 factors 1/(1 + x) with their roundings, u = x/(1 + x) and the sum of
# positive terms.
@testitem "pbe_c: derivatives of log(1 + x)/x" begin
    using PureTaylor
    K = 4
    oracle(x) = setprecision(BigFloat, 2048) do
        t = variable(Val(1), Val(K), Val(1), big(x))
        L = log1p(t) / t
        [L.c[k + 1] for k in 0:K]
    end
    for T in (Float64, Float32), x in (1.0e-15, 1.0e-8, 1.0e-3, 0.1, 0.25, 0.4, prevfloat(0.5), 0.5, 0.6, 0.75, 0.9, 0.999, prevfloat(1.0))
        xt = T(x)
        o = oracle(xt)
        d = PureXC._log1p_ratio_coefficients(xt, Val(K))
        for k in 0:K
            @test abs(big(d[k + 1]) - o[k + 1]) <= (2 * (k + 1) + 10) * eps(T) * abs(o[k + 1])
        end
    end
end

# D = γφ³·log(1 + (e^(−z) − 1)·v) of `_pbe_H`, the form of ε_c + H where y = A·t² > 1, against the
# sum ε_c + H: both from `_pbe_H` in 256-bit BigFloat as series to order 3 in (n, ζ, σ), at the
# (n, t²) points of the item above, ζ = 0, 0.3 and −0.9, and B = 0.5, 1 and 2, which give y below
# and above 1 and z below and above 1. The difference, against the largest coefficient of ε_c or H,
# in eps(BigFloat). Bound (c): where y > 1, 43 (measured at most 4.27); where y ≤ 1, where D is a
# difference of −γφ³·z and the small H, 1.3e8 (measured at most 1.28e7).
@testitem "pbe_c ε_c + H at large y is an identity" begin
    using PureTaylor
    big_thresholds(t) = PureXC.Thresholds{BigFloat}(big(t.density), big(t.sigma), big(t.zeta), big(t.sigma_floor))
    f0 = pbe_c()
    pw = PureXC.PW92Correlation{BigFloat}(map(p -> big.(p), f0.pw.params), big(f0.pw.fz20), big_thresholds(f0.pw.thresholds))
    points = ((1.0e-6, 1.0e-3), (1.0e-6, 1.0e2), (3.0e-3, 0.75), (3.0e-3, 1.0e2), (1.0, 1.0e-2), (1.0e3, 10.0), (1.0, 1.0e3))
    worst = Dict(false => 0.0, true => 0.0)
    for B in (0.5, 1.0, 2.0), (n, t2) in points, ζ in (0.0, 0.3, -0.9)
        fb = PureXC.PBECorrelation{BigFloat}(big(f0.β), big(f0.γ), big(B), pw, big_thresholds(f0.thresholds))
        εζ = fb.thresholds.zeta
        nb = big(n)
        up, um = 1 + big(ζ), 1 - big(ζ)
        st = PureXC._pbe_t_scale(nb, PureXC._pbe_phi(big(ζ), up, um, εζ))
        nv = variable(Val(3), Val(3), Val(1), nb, nb)
        zv = variable(Val(3), Val(3), Val(2), big(ζ))
        gv = variable(Val(3), Val(3), Val(3), big(t2) * st, st)
        ε = PureXC._pw92_eps(pw, PureXC._seitz_radius(nv), zv, up, um, εζ)
        H, D, ylarge = PureXC._pbe_H(fb, nv, PureXC._pbe_phi(zv, up, um, εζ), gv, ε)
        scale = max(maximum(abs, ε.c), maximum(abs, H.c))
        err = Float64(maximum(abs, (D - (ε + H)).c) / (scale * eps(BigFloat)))
        worst[ylarge] = max(worst[ylarge], err)
        @test err <= (ylarge ? 43 : 1.3e8)
    end
    # Both regions of y are reached.
    @test 0 < worst[true] && 0 < worst[false]
end

# Per-entry accuracy at the reproducer points; oracle and bounds as in "lda_x: per-entry accuracy
# at the reproducer points" (`lda_tests.jl`). A `@test_broken` names the cause of its failure.
@testitem "pbe_x: per-entry accuracy at the reproducer points" setup = [PerEntry] begin
    using .PerEntry: entries_ok, exact_entry, exact_at, agrees, control_inputs, big_thresholds
    g = pbe_x(Float32)
    # The σ coefficients of P at the default σ seed are below floatmin in Float32; the seed is
    # raised (`_pbe_x_sigma_seed`).
    @test entries_ok(g, Val(1), 2.000002f-15, 2.4308328f-14)
    @test agrees(-2.2545081565667813e-30, exact_entry(g, Val(1), (2.000002f-15, 2.4308328f-14), :vsigma), 17)
    x4 = ((1.0f0, 1.0f-12), (1.0f-3, 0.0f0, 1.0f-6))
    @test entries_ok(g, Val(2), x4...)
    @test agrees(3.3304300708057032e-28, exact_entry(g, Val(2), x4, :v2sigma2, 6), 17)
    @test entries_ok(g, Val(3), 3.0f-15, 7.166888f-14)
    @test agrees(3.66406716315562e-17, exact_entry(g, Val(3), (3.0f-15, 7.166888f-14), :v2sigma2), 15)
    # Next to the zero of v2rhosigma at x = μs²/κ = 1/3, x = (1/3)(1 + 1e-10). Float64 entry within
    # 1e-10 of its own zero: v2rhosigma ∝ (1 − 3x)/(1 + x)³, and the error of the evaluation, about
    # 0.1·κ_in·eps(Float64), exceeds 1e-6 against the decimal κ and μ. The zone of x in which an
    # entry near one of its zeros exceeds 1e-6 is measured by `test/scans/pbe_x_entry_zeros.jl`:
    # |x/x₀ − 1| below about 1e-9 at each of the three zeros at orders up to 2. The independent
    # value was computed with the decimals.
    f = pbe_x()
    @test_broken entries_ok(f, Val(2), 1.0, 46.73884442818695)
    @test agrees(-2.382125786022395e-13, exact_entry(f, Val(2), (1.0, 46.73884442818695), :v2rhosigma), 16)
    # Next to a zero of v3rho3, in Float32: within `float32_bound`.
    @test entries_ok(g, Val(3), 2.2166304f-7, 6.889527f-16)
    @test agrees(1.6398214928058014e10, exact_entry(g, Val(3), (2.2166304f-7, 6.889527f-16), :v3rho3), 17)
    for T in (Float64, Float32), x in control_inputs(pbe_x(T), T)
        @test entries_ok(pbe_x(T), Val(3), x...)
    end
end

@testitem "pbe_c: per-entry accuracy at the reproducer points" setup = [PerEntry] begin
    using .PerEntry: entries_ok, exact_entry, stored_entry, agrees, control_inputs
    f = pbe_c()
    # Near full polarization, 1 ± ζ formed from the channels in φ(ζ) and in the PW92 part.
    x1 = ((2.147483647999939e9, 6.109619140625e-5), (1.152921504606847e18, 0.0, 0.0))
    @test entries_ok(f, Val(3), x1...)
    @test agrees(1691944.7394415943, exact_entry(f, Val(3), x1, :v3rho3, 4), 17)
    x2 = ((1.4204504251974006e64, 1.4204504251974006e50), (3.7388426568391437e142, 4.027546160232613e123, 1.7354170326619704e105))
    @test entries_ok(f, Val(4), x2...)
    @test agrees(2.0859234755005916e-186, exact_entry(f, Val(4), x2, :v4rho4, 3), 17)
    # Rule 4 (the minority factors replaced) at large n and t²: ∂ρα∂ρβ∂σ is a remainder far smaller
    # than its terms. Composed in (n, μ), μ = n·(ζ − ζ₀), the part homogeneous of degree 1 in the
    # channels has no mixed term (x3b); at x3 the term n·γφ³·log(1 + 1/X), which depends on the
    # larger channel alone up to small corrections, is expanded with that channel as a variable
    # (`_pbe_c_t3`), since v3rho2sigma[4] is more than 1e11 times smaller than [1]. Mirrored: x3m.
    x3 = ((1.0e70, 0.0), (2.1384073882139547e174, 0.0, 0.0))
    @test abs(exact_entry(f, Val(3), x3, :v3rho2sigma, 1)) > 1.0e11 * abs(exact_entry(f, Val(3), x3, :v3rho2sigma, 4))
    @test entries_ok(f, Val(3), x3...)
    @test agrees(1.278e-267, exact_entry(f, Val(3), x3, :v3rho2sigma, 4), 4)
    x3m = ((0.0, 1.0e70), (0.0, 0.0, 2.1384073882139547e174))
    @test entries_ok(f, Val(3), x3m...)
    @test agrees(1.278e-267, exact_entry(f, Val(3), x3m, :v3rho2sigma, 4), 4)
    x3b = ((1.0e60, 0.0), (9.925607854848956e150, 0.0, 0.0))
    @test entries_ok(f, Val(3), x3b...)
    @test agrees(-1.1933953005856549e-230, exact_entry(f, Val(3), x3b, :v3rho2sigma, 4), 17)
    # The Float32 values below were computed independently with the parameters as stored in
    # Float32, so they are compared with `exact_big` (`stored_entry`); `exact_spec` differs from it
    # by the parameter rounding δ_p (`param_shift`).
    g = pbe_c(Float32)
    # The σ coefficients underflow at the seed of the t scale; the σ seed is raised
    # (`_pbe_c_sigma_seed`).
    x4 = (1.0f-12, 8.26064f-22)
    @test entries_ok(g, Val(3), x4...)
    @test agrees(1.0487641950622817e31, stored_entry(g, Val(3), x4, :v3sigma3), 17)
    @test agrees(-2165865839.3807268, stored_entry(g, Val(3), x4, :v2sigma2), 17)
    @test entries_ok(g, Val(3), (2.25f-12, 7.5f-13), (8.585868f-21, 1.4560541f-21, 9.87713f-22))
    # Near full polarization in Float32.
    x5 = ((1.0f0, 1.0f-4), (0.0f0, 0.0f0, 0.0f0))
    @test entries_ok(g, Val(3), x5...)
    @test agrees(-225280.29173218561, stored_entry(g, Val(3), x5, :v3rho3, 4), 17)
    @test agrees(-0.29953243690750686, stored_entry(g, Val(3), x5, :vrho, 2), 17)
    # At order 3 in Float32, v2rho2 is a remainder of the PW92 and H terms of (E1), κ_sum of 17 to
    # 18 (`pbe_c_sum`), and its input condition κ_in is larger: within `float32_bound`. At order 4,
    # evaluated in Float64 with the
    # default constants, every entry is within `WIDENED_BOUND` of `exact_spec`, and within 6e-8 of
    # it: measured 3.5e-8.
    x6 = (0.016639212f0, 4.1918862f-5)
    @test PerEntry.widened_ok(g, Val(4), x6...)
    @test all(e -> e <= 6.0e-8, Iterators.flatten(map(PerEntry.flat, values(PerEntry.entry_errors(g, Val(4), x6...)))))
    @test entries_ok(g, Val(3), x6...)
    @test 17 < PerEntry.pbe_c_sum(g, Val(3), x6...).v2rho2 < 18 < PerEntry.condition_in(g, Val(3), x6...).v2rho2
    @test agrees(-0.04546495740050318, stored_entry(g, Val(3), x6, :v2rho2), 16)
    # The condition of ε_c + H in its intermediates ε_c and φ, which vary slowly with the inputs
    # (`pbe_c_intermediates`), amplifies their rounding in Float32 and Float64 alike. At large y
    # near full polarization D ∝ E², E = exp(z) − 1 with z = −ε_c/(γφ³) of 12: κ_φ of e is 40 to 44
    # while κ_in is below 7. At small t E is near √3, where the σ³ coefficient of log(1 + X),
    # E(E²/3 − 1)·y³ to leading order, vanishes: κ_φ of v3sigma3 is 100 to 110 while κ_in is below
    # 1. Evaluated in pure Float32 (`_derivatives_at`): within `float32_bound` in its pure Float32 form.
    x7 = ((8.796093f12, 2.7815688f6), (2.0035498f36, 2.1582586f27, 9.299654f18))
    for K in 0:2
        @test entries_ok(g, Val(K), x7...; got = PureXC._derivatives_at(g, Val(K), x7...), in_float32 = true)
    end
    @test 40 < PerEntry.pbe_c_intermediates(g, Val(0), x7...)[2].e < 44
    @test PerEntry.condition_in(g, Val(0), x7...).e < 7
    x8 = ((0.00390625f0, 0.000390625f0), (2.246057f-8, 5.212637f-10, 4.8389834f-11))
    @test entries_ok(g, Val(3), x8...; got = PureXC._derivatives_at(g, Val(3), x8...), in_float32 = true)
    @test all(κ -> 100 < κ < 110, PerEntry.pbe_c_intermediates(g, Val(3), x8...)[2].v3sigma3)
    @test all(<(1), PerEntry.condition_in(g, Val(3), x8...).v3sigma3)
    for T in (Float64, Float32), x in control_inputs(pbe_c(T), T)
        @test entries_ok(pbe_c(T), Val(3), x...)
    end
end

# The domain check of polarized pbe_c takes t² of the total σ_tot = σαα + 2σαβ + σββ as the
# evaluation forms it. At n_α = n_β = 2.3283064e-10, σαα = σββ = 1.2599211 and
# σαβ = −1.259921 (−prevfloat(c)) the total is 2.4e-7 and t² is 9.0e13, above t²_max = 2^19 of
# Float32 orders 0 to 3: a caller error, in the point and the array checks. The t² of each
# component is about 4.7e20 and their sum cancels to rounding. The same inputs in Float64 have the
# same t², below t²_max(Float64) = 2^131, and are accepted. Where σ_tot overflows Float32
# (σ = 2e38·(1, 1, 1) at (1, 1), t² 1.0e37; and σ = (3e38, −1, 3e38), t² 7.6e36) order 4, with
# t²_max(Float32) = 2^127, accepts it. At n_α = n_β = 0.25, σ = 2e38·(1, 1, 1), σ_tot overflows and
# t² is 2.56e38, between 2^127 and floatmax(Float32): order 4 rejects it, which needs the factor 4
# of t² of σ_tot/4. At a low density with σ_αβ < 0 and an overflowing σ_tot, (1e-10, 1e-10) with
# σ = (3e38, −1.2e38, 3e38) in Float32 and (1.5e308, −6e307, 1.5e308) in Float64, each component's
# t² is Inf and t² of the total is far above every limit: orders 0, 1 and 4 reject it, in the point
# and the array checks. Exact: the checks compare against powers of two.
@testitem "pbe_c domain check on the total σ" begin
    x = ((2.3283064f-10, 2.3283064f-10), (1.2599211f0, -1.259921f0, 1.2599211f0))
    @test x[2][2] == -prevfloat(x[2][1])
    for K in 0:3
        @test_throws "xc: reduced gradient t²" xc_derivatives(pbe_c(Float32), Val(K), x...)
        @test_throws "xc: reduced gradient t²" xc_derivatives(pbe(Float32), Val(K), x...)
        @test !PureXC._inputs_ok(pbe_c(Float32), Val(K), x...)
        @test !PureXC._inputs_ok(pbe(Float32), Val(K), x...)
        ρa, σa = reshape(collect(x[1]), 2, 1), reshape(collect(x[2]), 3, 1)
        @test_throws "xc: reduced gradient t²" xc_evaluate!(xc_outputs(pbe_c(Float32), Val(K), ρa, σa), pbe_c(Float32), Val(K), ρa, σa)
    end
    y = map(v -> map(Float64, v), x)
    @test PureXC._inputs_ok(pbe_c(), Val(2), y...)
    z = ((1.0f0, 1.0f0), (2.0f38, 2.0f38, 2.0f38))
    @test isinf(PureXC._sigma_total(z[2]...))
    @test PureXC._inputs_ok(pbe_c(Float32), Val(4), z...)
    @test all(v -> all(isfinite, v), values(xc_derivatives(pbe_c(Float32), Val(4), z...)))
    @test_throws "xc: reduced gradient t²" xc_derivatives(pbe_c(Float32), Val(3), z...)
    w = ((1.0f0, 1.0f0), (3.0f38, -1.0f0, 3.0f38))
    @test isinf(PureXC._sigma_total(w[2]...))
    @test PureXC._inputs_ok(pbe_c(Float32), Val(4), w...)
    @test all(v -> all(isfinite, v), values(xc_derivatives(pbe_c(Float32), Val(4), w...)))
    @test_throws "xc: reduced gradient t²" xc_derivatives(pbe_c(Float32), Val(3), w...)
    v = ((0.25f0, 0.25f0), (2.0f38, 2.0f38, 2.0f38))
    @test isinf(PureXC._sigma_total(v[2]...))
    @test 2.0^127 < PureXC._pbe_c_t2(0.5, 1.0, 8.0e38) < floatmax(Float32)
    @test !PureXC._inputs_ok(pbe_c(Float32), Val(4), v...)
    @test_throws "xc: reduced gradient t²" xc_derivatives(pbe_c(Float32), Val(4), v...)
    for u in (((1.0f-10, 1.0f-10), (3.0f38, -1.2f38, 3.0f38)), ((1.0e-10, 1.0e-10), (1.5e308, -6.0e307, 1.5e308)))
        T = typeof(u[1][1])
        @test isinf(PureXC._sigma_total(u[2]...))
        @test all(s -> isinf(PureXC._pbe_c_t2(2 * u[1][1], one(T), abs(s))), u[2])
        fl = T(pbe_c(T).thresholds.sigma_floor)
        for t2 in (PureXC._pbe_c_t2, PureXC._pbe_c_t2_unchecked)
            @test PureXC._pbe_c_t2_total(t2, 2 * u[1][1], one(T), u[2]..., fl) == T(Inf)
        end
        ρa, σa = reshape(collect(u[1]), 2, 1), reshape(collect(u[2]), 3, 1)
        for K in (0, 1, 4)
            @test !PureXC._inputs_ok(pbe_c(T), Val(K), u...)
            @test_throws "xc: reduced gradient t²" xc_derivatives(pbe_c(T), Val(K), u...)
            @test_throws "xc: reduced gradient t²" xc_evaluate!(xc_outputs(pbe_c(T), Val(K), ρa, σa), pbe_c(T), Val(K), ρa, σa)
        end
    end
    # A NaN reduced gradient is above every limit.
    @test_throws "xc: reduced gradient t² = NaN" PureXC._check_reduced_gradient(:t², NaN32, 2.0f0^19, Val(0))
end

# σαβ with |σαβ| ≥ 2^127 at σαα = σββ, where 2σαβ alone overflows Float32 and the total
# σ_tot = σαα + 2σαβ + σββ is far below σαα: at n_α = n_β = 4.3980465e12, σαα = σββ = 3.2311227e38,
# σαβ = −3.2311225e38 (−prevfloat(c), σ_tot 4.06e31), −3.23092e38 (σ_tot 4.06e34) and −3.2311227e38
# (σ_tot 0), and at (1, 1), σ = 2^127·(1, −1, 1) (σ_tot 0). Each partial sum of σ_tot is exact
# there (`_sigma_total`). pbe_c and pbe in Float32 and Float64, orders 0 to 3, per entry against
# `exact_spec` at 512 bits (`entries_ok`: 1e-6 relative in Float64, `float32_bound` in Float32),
# (b).
@testitem "pbe_c and pbe at |σαβ| ≥ 2^127" setup = [PerEntry] begin
    using .PerEntry: entries_ok, sigma_total_exact
    n, p = 4.3980465f12, 3.2311227f38
    pts = Any[((n, n), (p, ab, p)) for ab in (-3.2311225f38, -3.23092f38, -p)]
    push!(pts, ((1.0f0, 1.0f0), (2.0f0^127, -2.0f0^127, 2.0f0^127)))
    for x in pts
        @test isinf(2 * x[2][2])
        @test sigma_total_exact(pbe_c(Float32), x[2])
    end
    for T in (Float32, Float64), build in (pbe_c, pbe), x in pts, K in 0:3
        f = build(T)
        y = map(v -> map(T, v), x)
        @test PureXC._inputs_ok(f, Val(K), y...)
        @test entries_ok(f, Val(K), y...)
    end
end

# The σ seed of pbe_c in Float64 at the corner of the domain, n = n_thr and t² = (1 − 2^−10)·t²_max,
# restricted, fully polarized and balanced, and restricted at n = 1e-10 and 1. Oracle: `exact_spec`
# in 512-bit BigFloat; each normalized coefficient of order K in σ alone is the smallest |entry| of
# the order-K σ field times st^K/K! with st the t-scale. At order 4 every one is above 1e33·L
# (L = `_coefficient_floor`), so the t-scale seed is kept (`_pbe_c_raised_order`).
@testitem "pbe_c σ seed at the corner of the domain" setup = [PerEntry] begin
    using .PerEntry: exact_at, exact_spec, flat, entries_ok
    f = pbe_c()
    L = PureXC._coefficient_floor(Float64)
    t = f.thresholds.density
    t2 = PureXC._pbe_c_t2_max(Float64, Val(4)) * (1 - 2.0^-10)
    function point(ρ)
        ρ isa Real && return ρ, t2 * PureXC._pbe_t_scale(ρ, 1.0), PureXC._pbe_t_scale(ρ, 1.0)
        a, b = max(ρ[1], t), max(ρ[2], t)
        st = PureXC._pbe_t_scale(a + b, PureXC._pbe_phi(PureXC._zeta_parts(a, b)..., f.thresholds.zeta))
        g = t2 * st / 4
        return ρ, (g, g, g), st
    end
    smallest(K, x, st) = minimum(abs, flat(getfield(exact_at(exact_spec, f, Val(K), x, 512), Symbol("v", K, "sigma", K)))) * big(st)^K / factorial(big(K))
    for ρ in (t, (t, 0.0), (t / 2, t / 2), 1.0e-10, 1.0)
        ρ, σ, st = point(ρ)
        @test smallest(4, (ρ, σ), st) > 1.0e33 * L
        @test PureXC._seed_scales(f, Val(4), ρ, σ)[end] == st
    end
end

# Per-entry accuracy of polarized pbe_c over the fraction of the smaller channel, x_min = r for
# r = 10^−j, j ∈ (1, 2, 4, 8, 12, 13, 15, 16, 17, 18, 24, 30), at total densities n (both orderings of the channels), at σ = 0, at t² = 1 and
# at s² = 1 (each σ_σσ at s_σ² = 1, the convention of pbe_x in `gradient`; t² grows with it as
# n^(1/3)), orders 1 to 4: Float64 at
# n ∈ 10^(0, 10, 26, 30, 48, 80, 110) and Float32 at n ∈ 10^(0, 2, 8, 12). Points outside the domain
# are skipped. Oracle and bounds of `entries_ok`: `exact_spec` at 512 bits, 1e-6 relative in Float64
# and `float32_bound` in Float32.
@testitem "pbe_c per entry over the minority fraction" setup = [PBEReference, PerEntry] begin
    using .PBEReference: gradient
    using .PerEntry: entries_ok
    grid(::Type{Float64}) = (1.0, 1.0e10, 1.0e26, 1.0e30, 1.0e48, 1.0e80, 1.0e110)
    grid(::Type{Float32}) = (1.0f0, 1.0f2, 1.0f8, 1.0f12)
    # The fractions r = 10^-j that the loop visits. The rules that depend on r are the density floor
    # on the smaller channel (rule 2) and the spin threshold on 1 - |ζ| (rule 4), which switches near
    # r = eps; `regimes` counts the points on each side of both over a set of fractions, and the
    # visited set reaches every regime of the full range 1:30 at least twice, or as often as the full
    # range does.
    js = (1, 2, 4, 8, 12, 13, 15, 16, 17, 18, 24, 30)
    function regimes(T, js)
        f = pbe_c(T)
        count = Dict{Tuple{Bool, Bool}, Int}()
        for n in grid(T), j in js
            r = T(10.0^-j)
            ρ = (n * (1 - r), n * r)
            key = (min(ρ...) < f.thresholds.density, 2 * min(ρ...) / (ρ[1] + ρ[2]) < f.thresholds.zeta)
            count[key] = get(count, key, 0) + 1
        end
        return count
    end
    for T in (Float64, Float32)
        full, visited = regimes(T, 1:30), regimes(T, js)
        @test all(k -> get(visited, k, 0) >= min(2, full[k]), keys(full))
    end
    for T in (Float64, Float32)
        f = pbe_c(T)
        for n in grid(T), j in js, K in 1:4
            r = T(10.0^-j)
            for ρ in ((n * (1 - r), n * r), (n * r, n * (1 - r))), (h, g) in ((f, big(0)), (f, big(1)), (pbe_x(T), big(1)))
                σ = gradient(h, T, ρ, g)
                all(isfinite, σ) && PureXC._inputs_ok(f, Val(K), ρ, σ) || continue
                @test entries_ok(f, Val(K), ρ, σ)
            end
        end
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
@testitem "pbe_c: per-entry accuracy at σαβ = ±√σαα·√σββ·(1 + 8 eps)" setup = [PerEntry] begin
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
        f = pbe_c(T)
        @test edge(f, ρ, a, b) === c
        for s in (c, -c), K in 0:4
            @test entries_ok(f, Val(K), ρ, (a, s, b))
        end
    end
end

# `_pbe_H` takes log(1 + X) as log1p(X) at order 1; the order of its density is that of a series,
# or 0 for a number.
@testitem "_pbe_order is the order of a series and 0 for a number" begin
    using PureXC
    using PureTaylor: variable
    @test PureXC._pbe_order(0.3) == 0
    @test PureXC._pbe_order(variable(Val(1), Val(1), Val(1), 0.3)) == 1
    @test PureXC._pbe_order(variable(Val(1), Val(2), Val(1), 0.3)) == 2
end

# The Float32 methods against the Float64 ones, those against 256 bits, and a channel so empty that 1 - |ζ| is below its floor ε_ζ.
@testitem "pbe_c and lyp_c in Float32 and at a nearly empty channel" begin
    close(a, b, rtol) = all(isapprox.(Tuple(a), Tuple(b); rtol))
    fields(o) = reduce((s, v) -> (s..., v...), values(o); init = ())
    for f in (pbe_c, lyp_c), x in ((0.3f0, 0.1f0), ((0.2f0, 0.1f0), (0.04f0, 0.01f0, 0.03f0)))
        @test close(fields(xc_derivatives(f(Float32), Val(2), x...)), fields(xc_derivatives(f(), Val(2), map(v -> Float64.(v), x)...)), 1.0e-5)
    end
    @test close(fields(xc_derivatives(lyp_c(), Val(1), 0.3, 0.1)), fields(xc_derivatives(lyp_c(BigFloat), Val(1), big(0.3), big(0.1))), 1.0e-13)
    x = ((1.0e3, 2.0e-14), (2.0e8, 0.0, 1.0e-30))
    a, b = xc_derivatives(pbe_c(), Val(3), x...), xc_derivatives(pbe_c(BigFloat), Val(3), map(v -> big.(v), x)...)
    for k in keys(a)
        @test close(a[k], b[k], 1.0e-9) || (println(k, " ", a[k], " ", Float64.(b[k])); false)
    end
end

# In Float64 the derivatives to order 3 come from the generated formula where σ is at most 2^64 and from `_pbe_x_term` above
# (`_pbe_x_derivatives`). Oracle: the same functional in 256 bits, which `_pbe_x_term` evaluates. Relative to the largest entry of
# each field, 1e-13; the parameters are not the defaults.
@testitem "pbe_x: the generated formula and the energy formula agree" begin
    f = PureXC.PBEExchange{Float64}(1.1, 0.3, pbe_x().thresholds)
    exact = PureXC.PBEExchange{BigFloat}(big(1.1), big(0.3), pbe_x(BigFloat).thresholds)
    entries(v) = v isa Tuple ? collect(v) : [v]
    for (n, σ) in ((0.3, 0.02), (1.0e-6, 1.0e-13), (1.0e-6, 3.0), (50.0, 0.0)), polarized in (false, true), K in 0:2
        x = polarized ? ((n, n / 7), (σ, -σ / 10, σ / 20)) : (n, σ)
        d, b = xc_derivatives(f, Val(K), x...), xc_derivatives(exact, Val(K), map(v -> big.(v), x)...)
        @test all(k -> maximum(abs, entries(d[k]) .- entries(b[k])) <= 1.0e-13 * maximum(abs, entries(b[k])), keys(b))
    end
end

# Both sides of σ = 2^64, in one channel and in both, at a point and in an array that mixes such points with ordinary ones over
# more than one block (`_seeds_raised`).
@testitem "pbe_x at the border of the generated formula" begin
    f, exact, edge = pbe_x(), pbe_x(BigFloat), 0x1p64
    entries(v) = v isa Tuple ? collect(v) : [v]
    @test !PureXC._seeds_raised(f, Val(1), 1.0, edge)
    @test PureXC._seeds_raised(f, Val(1), 1.0, nextfloat(edge))
    @test !PureXC._seeds_raised(f, Val(1), (1.0, 1.0), (edge, 0.0, edge))
    @test PureXC._seeds_raised(f, Val(1), (1.0, 1.0), (nextfloat(edge), 0.0, edge))
    @test PureXC._seeds_raised(f, Val(1), (1.0, 1.0), (edge, 0.0, nextfloat(edge)))
    sides = (edge, nextfloat(edge), 0x1p300)
    for K in 1:3
        k = Val(K)
        points = [(n, σ) for n in (1.0e-14, 1.0e-3, 2.0, 1.0e8) for σ in sides]
        spin = [((n, n / 3), (a, 0.0, b)) for n in (1.0e-14, 1.0e-3, 2.0, 1.0e8) for (a, b) in ((sides[1], 0.1), (sides[2], 0.1), (0.1, sides[2]), (sides[1], sides[2]), (sides[3], sides[3]))]
        for x in (points..., spin...)
            PureXC._inputs_ok(f, k, x...) || continue
            d, b = xc_derivatives(f, k, x...), xc_derivatives(exact, k, map(v -> big.(v), x)...)
            # An entry below the normal range of Float64 has the error of its spacing there.
            @test all(j -> maximum(abs, entries(d[j]) .- entries(b[j])) <= 1.0e-13 * maximum(abs, entries(b[j])) + floatmin(Float64), keys(b))
        end
        valid = filter(x -> PureXC._inputs_ok(f, k, x...), points)
        ρ, σ = fill(0.3, 200), fill(0.2, 200)
        for (i, x) in pairs(valid)
            ρ[15i], σ[15i] = x
        end
        out = xc_evaluate!(xc_outputs(f, k, ρ, σ), f, k, ρ, σ)
        @test all(j -> all(name -> out[name][j] == xc_derivatives(f, k, ρ[j], σ[j])[name], keys(out)), eachindex(ρ))
        valid = filter(x -> PureXC._inputs_ok(f, k, x...), spin)
        ρ, σ = repeat([0.3, 0.2], 1, 400), repeat([0.2, 0.01, 0.1], 1, 400)
        for (i, x) in pairs(valid)
            ρ[:, 19i] .= x[1]
            σ[:, 19i] .= x[2]
        end
        out = xc_evaluate!(xc_outputs(f, k, ρ, σ), f, k, ρ, σ)
        point(j) = xc_derivatives(f, k, Tuple(ρ[:, j]), Tuple(σ[:, j]))
        @test all(j -> all(name -> out[name][:, j] == entries(point(j)[name]), keys(out)), axes(ρ, 2))
        # In a sum, `pbe_c` marks whole blocks for the second pass: each point is still that of the point call, whatever its neighbors are.
        g = pbe()
        σ[1:3, :] .= [0.2, 0.01, 0.1]
        for j in 5:7:400
            ρ[:, j] .= (3.0, 2.0)
            σ[:, j] .= isodd(j) ? (nextfloat(edge), 0.0, 0.1) : (edge, 0.0, nextfloat(edge))
        end
        ρ[:, 3:11:400] .= 1.0e-11
        ok = [PureXC._inputs_ok(g, k, Tuple(ρ[:, j]), Tuple(σ[:, j])) for j in axes(ρ, 2)]
        ρ, σ = ρ[:, ok], σ[:, ok]
        @test count(>(edge), σ) > 20
        out = xc_evaluate!(xc_outputs(g, k, ρ, σ), g, k, ρ, σ)
        sum_at(j) = xc_derivatives(g, k, Tuple(ρ[:, j]), Tuple(σ[:, j]))
        @test all(j -> all(name -> out[name][:, j] == entries(sum_at(j)[name]), keys(out)), axes(ρ, 2))
    end
end
