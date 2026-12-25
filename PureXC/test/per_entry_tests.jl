# The per-entry accuracy check: every output entry of a functional against its own exact value.
# The oracle is the functional rebuilt in BigFloat from its default constructor (`exact_spec`), so
# a parameter stored rounded to Float32 counts as an error of the Float32 functional, and each entry
# is judged against its own magnitude, however small it is next to the other entries of its order.
@testmodule PerEntry begin
    using PureXC

    const U = PureXC._xc_derivatives_unchecked

    big_thresholds(t) = PureXC.Thresholds{BigFloat}(big(t.density), big(t.sigma), big(t.zeta), big(t.sigma_floor))

    # The default constructors of each functional type; `exact_spec` picks the one whose parameters
    # match.
    defaults(::PureXC.LDAExchange) = (lda_x,)
    defaults(::PureXC.PW92Correlation) = (lda_c_pw, lda_c_pw_mod)
    defaults(::PureXC.VWNCorrelation) = (lda_c_vwn,)
    defaults(::PureXC.VWNRPACorrelation) = (lda_c_vwn_rpa,)
    defaults(::PureXC.PZ81Correlation) = (lda_c_pz,)
    defaults(::PureXC.PBEExchange) = (pbe_x,)
    defaults(::PureXC.PBECorrelation) = (pbe_c,)
    defaults(::PureXC.B88Exchange) = (b88_x,)
    defaults(::PureXC.LYPCorrelation) = (lyp_c,)
    defaults(::PureXC.P86Correlation) = (p86_c,)
    defaults(::PureXC.MPW91Exchange) = (mpw91_x,)
    defaults(::PureXC.TPSSExchange) = (tpss_x,)
    defaults(::PureXC.TPSSCorrelation) = (tpss_c,)
    defaults(::PureXC.SCANExchange) = (scan_x,)
    defaults(::PureXC.SCANCorrelation) = (scan_c,)
    defaults(::PureXC.M06Exchange) = (m06l_x, m062x_x)
    defaults(::PureXC.M06Correlation) = (m06l_c, m062x_c)
    defaults(::PureXC.WB97XD) = (wb97x_d,)
    defaults(::PureXC.WB97MV) = (wb97m_v,)

    # Every parameter of a functional, its thresholds excepted.
    parameters(::PureXC.LDAExchange) = ()
    parameters(f::PureXC.PW92Correlation) = (f.params, f.fz20)
    parameters(f::PureXC.VWNCorrelation) = (f.sets, f.fz20)
    parameters(f::PureXC.VWNRPACorrelation) = (f.sets,)
    parameters(f::PureXC.PZ81Correlation) = (f.U, f.P)
    parameters(f::PureXC.PBEExchange) = (f.κ, f.μ)
    parameters(f::PureXC.PBECorrelation) = (f.β, f.γ, f.B, parameters(f.pw)...)
    parameters(f::PureXC.B88Exchange) = (f.β, f.γ)
    parameters(f::PureXC.LYPCorrelation) = (f.a, f.b, f.c, f.d)
    parameters(f::PureXC.P86Correlation) = (f.a, f.b, f.α, f.β, f.γ, f.δ, f.ftilde, parameters(f.pz)...)
    parameters(f::PureXC.MPW91Exchange) = (f.b, f.c, f.d, f.β)
    parameters(f::PureXC.TPSSExchange) = (f.κ, f.μ, f.c, f.e, f.b)
    parameters(f::PureXC.TPSSCorrelation) = (f.β, f.d, f.C0, parameters(f.pbe)...)
    parameters(f::PureXC.SCANExchange) = (f.c1, f.c2, f.d, f.k1)
    parameters(::PureXC.SCANCorrelation) = ()
    parameters(f::PureXC.M06Exchange) = (f.a, f.d, f.αx, f.κ, f.μ, f.exx)
    parameters(f::PureXC.M06Correlation) = PureXC._m06_c_parameters(f)
    parameters(f::PureXC.WB97XD) = (f.cx, f.css, f.cos, f.ω, parameters(f.pw)...)
    parameters(f::PureXC.WB97MV) = (f.cx, f.css, f.cos, f.ω, f.nlc_b, f.nlc_C, parameters(f.pw)...)

    # The BigFloat functional `g` with the thresholds of `f`, converted exactly.
    with_thresholds(::PureXC.LDAExchange, f) = PureXC.LDAExchange{BigFloat}(big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.PW92Correlation, f) = PureXC.PW92Correlation{BigFloat}(g.params, g.fz20, big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.VWNCorrelation, f) = PureXC.VWNCorrelation{BigFloat}(g.sets, g.fz20, big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.VWNRPACorrelation, f) = PureXC.VWNRPACorrelation{BigFloat}(g.sets, big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.PZ81Correlation, f) = PureXC.PZ81Correlation{BigFloat}(g.U, g.P, big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.PBEExchange, f) = PureXC.PBEExchange{BigFloat}(g.κ, g.μ, big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.PBECorrelation, f) =
        PureXC.PBECorrelation{BigFloat}(g.β, g.γ, g.B, with_thresholds(g.pw, f.pw), big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.B88Exchange, f) = PureXC.B88Exchange{BigFloat}(g.β, g.γ, big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.LYPCorrelation, f) = PureXC.LYPCorrelation{BigFloat}(g.a, g.b, g.c, g.d, big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.P86Correlation, f) = PureXC.P86Correlation{BigFloat}(
        g.a, g.b, g.α, g.β, g.γ, g.δ, g.ftilde, with_thresholds(g.pz, f), big_thresholds(f.thresholds)
    )
    with_thresholds(g::PureXC.MPW91Exchange, f) = PureXC.MPW91Exchange{BigFloat}(g.b, g.c, g.d, g.β, big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.TPSSExchange, f) =
        PureXC.TPSSExchange{BigFloat}(g.κ, g.μ, g.c, g.e, g.b, big_thresholds(f.thresholds), big(f.tau_threshold))
    with_thresholds(g::PureXC.TPSSCorrelation, f) = PureXC.TPSSCorrelation{BigFloat}(
        g.β, g.d, g.C0, with_thresholds(g.pbe, f.pbe), big_thresholds(f.thresholds), big(f.tau_threshold)
    )
    with_thresholds(g::PureXC.SCANExchange, f) =
        PureXC.SCANExchange{BigFloat}(g.c1, g.c2, g.d, g.k1, big_thresholds(f.thresholds), big(f.tau_threshold))
    with_thresholds(::PureXC.SCANCorrelation, f) = PureXC.SCANCorrelation{BigFloat}(big_thresholds(f.thresholds), big(f.tau_threshold))
    with_thresholds(g::PureXC.M06Exchange, f) =
        PureXC.M06Exchange{BigFloat}(g.a, g.d, g.αx, g.κ, g.μ, g.exx, big_thresholds(f.thresholds), big(f.tau_threshold))
    with_thresholds(g::PureXC.M06Correlation, f) =
        PureXC.M06Correlation{BigFloat}(PureXC._m06_c_parameters(g)..., big_thresholds(f.thresholds), big(f.tau_threshold))
    with_thresholds(g::PureXC.WB97XD, f) =
        PureXC.WB97XD{BigFloat}(g.cx, g.css, g.cos, g.ω, with_thresholds(g.pw, f.pw), big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.WB97MV, f) = PureXC.WB97MV{BigFloat}(
        g.cx, g.css, g.cos, g.ω, g.nlc_b, g.nlc_C, with_thresholds(g.pw, f.pw), big_thresholds(f.thresholds), big(f.tau_threshold),
    )

    """
        exact_spec(f)

    The functional `f` rebuilt by the default constructor of its type and variant in BigFloat, at
    the current precision, with the thresholds of `f` converted exactly. The parameters are those
    that constructor gives in BigFloat: the decimals of each spec's section 5 (κ and μ of `pbe_x`,
    say) rounded to 256 bits at any precision, not their Float64 values. The variant is the default
    constructor whose parameters, built in the value type of `f`, equal those of `f`; a functional
    that matches no default throws. Nothing but the thresholds is read from `f`.
    """
    function exact_spec(f)
        T = typeof(f.thresholds.density)
        for build in defaults(f)
            parameters(build(T)) == parameters(f) && return with_thresholds(build(BigFloat), f)
        end
        throw(ArgumentError("PerEntry: the parameters of $f are not those of a default functional"))
    end

    # `f` with its parameters and thresholds converted exactly to BigFloat: the function `f` computes,
    # with its stored parameters.
    exact_big(f) = PureXC._with_number_type(f, BigFloat)

    bigin(x::Real) = big(x)
    bigin(x::Tuple) = map(big, x)

    # The derivatives of the BigFloat functional built by `build` from `f`, at `prec` bits, at the
    # inputs `x` taken exactly. Inside `with_exact_cache` each distinct evaluation runs once and its
    # outputs are shared by every check that asks for it.
    function exact_at(build, f, k::Val, x, prec)
        cache = EXACT_CACHE[]
        isnothing(cache) && return exact_at_uncached(build, f, k, x, prec)
        return get!(() -> exact_at_uncached(build, f, k, x, prec), cache, (build, f, k, x, prec))
    end
    exact_at_uncached(build, f, k::Val, x, prec) = setprecision(BigFloat, prec) do
        U(build(f), k, map(bigin, x)...)
    end

    const EXACT_CACHE = Ref{Union{Nothing, Dict{Any, Any}}}(nothing)

    """
        with_exact_cache(g)

    `g()` with the evaluations of `exact_at` memoized, so that the checks of one point
    (`entry_errors`, `float32_bound` with `condition_in`, `param_shift` and `widened_shift`) evaluate
    each exact value once. The cache is dropped when `g` returns.
    """
    function with_exact_cache(g)
        EXACT_CACHE[] = Dict{Any, Any}()
        try
            return g()
        finally
            EXACT_CACHE[] = nothing
        end
    end

    # The error of one output entry `g` of type T against its exact value `w`.
    function entry_error(g, w::BigFloat, ::Type{T}) where {T}
        (isnan(g) || isnan(w)) && return Inf
        a = abs(w)
        a > floatmax(T) && return isinf(g) && sign(g) == sign(w) ? 0.0 : Inf
        d = abs(big(g) - w)
        a < floatmin(T) && return d <= floatmin(T) ? 0.0 : Inf
        return Float64(d / a)
    end

    # Applies `op` entry by entry to NamedTuples of one layout; a field is a number or a tuple.
    entrywise(op, a::NamedTuple, b::NamedTuple) = map((p, q) -> entrywise(op, p, q), a, b)
    function entrywise(op, a::Tuple, b::Tuple)
        length(a) == length(b) || error("PerEntry: a field has $(length(a)) entries, expected $(length(b))")
        return map(op, a, b)
    end
    entrywise(op, a::Real, b::Real) = op(a, b)

    # The largest relative difference between the 512-bit and the 1024-bit evaluation (absolute
    # below floatmin(T)) allowed before the oracle itself is suspect.
    const ORACLE_PRECISION = 1.0e-40

    function exact_checked(f, k::Val, x, ::Type{T}) where {T}
        e512 = exact_at(exact_spec, f, k, x, 512)
        e1024 = exact_at(exact_spec, f, k, x, 1024)
        entrywise(e512, e1024) do a, b
            abs(a - b) <= ORACLE_PRECISION * max(abs(b), floatmin(T)) ||
                error("PerEntry: oracle precision: 512 and 1024 bits differ at $x: $a vs $b")
        end
        return e512
    end

    inputs(ρ) = (ρ,)
    inputs(ρ, σ) = (ρ, σ)

    """
        entry_errors(f, Val(K), ρ[, σ]; got = xc_derivatives(f, Val(K), ρ[, σ]))

    The error of each entry of `got`, in the output layout, against `exact_spec(f)` at 512 bits at
    the inputs taken exactly, as a Float64: relative where the exact value is within
    [floatmin(T), floatmax(T)] of the result type T; below floatmin(T) (0 included) 0 when `got`
    is within floatmin(T) of it and Inf otherwise; beyond floatmax(T) 0 for the infinity of its
    sign and Inf otherwise; Inf for a NaN. Throws when the 512-bit and 1024-bit evaluations differ
    by more than `ORACLE_PRECISION`.
    """
    entry_errors(f, k::Val, x...; got = xc_derivatives(f, k, x...)) = first(errors_and_exact(f, k, x, got))

    function errors_and_exact(f, k, x, got)
        T = typeof(got.e)
        want = exact_checked(f, k, x, T)
        return entrywise((g, w) -> entry_error(g, w, T), got, want), want
    end

    # The multi-index α (the count of derivatives in each input variable) of each entry of each
    # output field, in the layout of `xc_derivatives`, for nρ density, nσ σ and nτ τ variables to
    # order K.
    function make_layout(nρ, nσ, K, nτ = 0)
        ms(n, m) = iszero(m) ? [()] : [(i, r...) for i in 1:n for r in ms(n, m - 1) if isempty(r) || r[1] >= i]
        cnt(s, n) = ntuple(i -> count(==(i), s), n)
        N = nρ + nσ + nτ
        out = Vector{Vector{NTuple{N, Int}}}([[ntuple(_ -> 0, N)]])
        for j in 1:K, a in j:-1:(iszero(nσ) ? j : 0), b in (j - a):-1:(iszero(nτ) ? j - a : 0)
            push!(out, [(cnt(r, nρ)..., cnt(s, nσ)..., cnt(t, nτ)...) for r in ms(nρ, a) for s in ms(nσ, b) for t in ms(nτ, j - a - b)])
        end
        return out
    end

    nvars(ρ::Real) = 1
    nvars(ρ::Tuple) = length(ρ)
    # The σ and τ variable counts of the inputs x = (ρ[, σ[, τ]]).
    nsigma(x) = length(x) >= 2 ? nvars(x[2]) : 0
    ntau(x) = length(x) == 3 ? nvars(x[3]) : 0
    variables(x) = map(big, Tuple(Iterators.flatten(x)))

    # The exact derivatives of every entry of order ≤ K, by multi-index, from one evaluation at
    # order K + 1.
    function derivatives_by_index(f, ::Val{K}, x) where {K}
        hi = exact_at(exact_spec, f, Val(K + 1), x, 512)
        nσ, nτ = nsigma(x), ntau(x)
        lay = make_layout(nvars(x[1]), nσ, K + 1, nτ)
        length(lay) == length(hi) || error("PerEntry: layout mismatch")
        all(length(αs) == length(flat(field)) for (αs, field) in zip(lay, values(hi))) ||
            error("PerEntry: layout mismatch in the entries of a field")
        D = Dict{NTuple{nvars(x[1]) + nσ + nτ, Int}, BigFloat}()
        for (αs, field) in zip(lay, values(hi))
            for (α, v) in zip(αs, field isa Tuple ? field : (field,))
                D[α] = v
            end
        end
        return D, lay
    end

    # Rebuilds a NamedTuple of the layout of `like` from one value per entry, in entry order.
    function relayout(like::NamedTuple, vals)
        i = Ref(0)
        next() = vals[i[] += 1]
        out = map(like) do field
            field isa Tuple ? ntuple(_ -> next(), length(field)) : next()
        end
        i[] == length(vals) || error("PerEntry: $(length(vals)) values for $(i[]) entries")
        return out
    end

    """
        condition_in(f, Val(K), ρ[, σ[, τ]])

    For each entry of order ≤ K, its condition number in the variables the evaluation forms
    exactly from the inputs, κ_in = Σᵢ|xᵢ·∂out/∂xᵢ|/|out|, with ∂out/∂xᵢ read from the order-K+1
    entries of the BigFloat evaluation of `exact_spec(f)`. The variables are the inputs
    (`raw_condition_in`), except for polarized `pbe_c` where `sigma_total_exact` holds: there they
    are n_α, n_β and σ_tot = σαα + 2σαβ + σββ. The bound it enters is the error of the evaluation at
    the given inputs, and a variable the evaluation forms exactly carries no rounding of its own
    for the condition to amplify.
    """
    condition_in(f, k::Val, x...) = raw_condition_in(f, k, x...)

    # Σᵢ|xᵢ·∂out/∂xᵢ|/|out| per entry, with `term(D, α, i)` the i-th term.
    function condition_terms(f, k::Val{K}, x, nterms, term) where {K}
        D, lay = derivatives_by_index(f, k, x)
        vals = Float64[]
        like = exact_at(exact_spec, f, k, x, 512)
        all(length(αs) == length(flat(field)) for (αs, field) in zip(lay, values(like))) ||
            error("PerEntry: layout mismatch in the entries of a field")
        for αs in lay[1:length(like)]
            for α in αs
                s = sum(i -> term(D, α, i), 1:nterms)
                # An entry that is exactly zero (a channel cut off by rule 1 or 2, or tpss_c at z = 1
                # with both channels screened by rule 9) is checked against its exact zero absolutely,
                # within floatmin (`entry_error`): its condition is 0 where every term is 0, and
                # infinite where a nonzero derivative would move it.
                push!(vals, iszero(D[α]) ? (iszero(s) ? 0.0 : Inf) : Float64(s / abs(D[α])))
            end
        end
        return relayout(like, vals)
    end

    # The derivative of the entry of multi-index α in variable i: the entry of α + eᵢ.
    up(α, i) = ntuple(j -> α[j] + (j == i), length(α))

    """
        raw_condition_in(f, Val(K), ρ[, σ[, τ]])

    For each entry of order ≤ K, its condition number in the inputs themselves,
    κ_in = Σᵢ|xᵢ·∂out/∂xᵢ|/|out| over every input variable (ρ, σ and τ) as given.
    """
    function raw_condition_in(f, k::Val, x...)
        xs = variables(x)
        return condition_terms(f, k, x, length(xs), (D, α, i) -> abs(xs[i] * D[up(α, i)]))
    end

    """
        sigma_total_exact(f::Union{PBECorrelation, P86Correlation}, σ)

    Whether σ_tot = σαα + 2σαβ + σββ of polarized `pbe_c` or `p86_c`, formed in the type of σ as the
    evaluation forms it (`float_sigma_total` of a = max(σαα, σ_floor) and b = max(σββ, σ_floor)),
    equals the exact sum of the same terms.
    """
    function sigma_total_exact(f::Union{PureXC.PBECorrelation, PureXC.P86Correlation}, σ::Tuple)
        T = typeof(σ[1])
        fl = convert(T, f.thresholds.sigma_floor)
        a, b = max(σ[1], fl), max(σ[3], fl)
        return big(float_sigma_total(a, σ[2], b)) == big(a) + 2 * big(σ[2]) + big(b)
    end

    # σ_tot = a + 2ab + b as polarized `pbe_c` and `p86_c` form it in the type of its arguments:
    # (a + 2ab) + b where 2ab is finite, (a + ab) + (ab + b) where it overflows.
    float_sigma_total(a, ab, b) = isfinite(2 * ab) ? (a + 2 * ab) + b : (a + ab) + (ab + b)

    # The total σ_tot of `sigma_total_exact`, exact and raised to σ_floor as the evaluation raises
    # it.
    function sigma_total(f::Union{PureXC.PBECorrelation, PureXC.P86Correlation}, σ::Tuple)
        fl = big(f.thresholds.sigma_floor)
        return max(max(big(σ[1]), fl) + 2 * big(σ[2]) + max(big(σ[3]), fl), fl)
    end

    # Polarized pbe_c and p86_c depend on σ only through σ_tot, so ∂out/∂σ_tot = ∂out/∂σαα.
    function condition_in(f::Union{PureXC.PBECorrelation, PureXC.P86Correlation}, k::Val, ρ::Tuple, σ::Tuple)
        sigma_total_exact(f, σ) || return raw_condition_in(f, k, ρ, σ)
        xs = (big(ρ[1]), big(ρ[2]), sigma_total(f, σ))
        return condition_terms(f, k, (ρ, σ), 3, (D, α, i) -> abs(xs[i] * D[up(α, i)]))
    end

    # Restricted TPSS terms and scan_c evaluate at the inputs after rules 3 and 4 (`PureXC._mgga_floors`): τ
    # raised to τ_thr, σ raised to σ_floor and capped at 8nτ. A raise or a cap keeps the series part
    # of its input, so the order-K+1 entries are the partials of the formula at the inputs after
    # the rules. An input raised to a constant carries no rounding for the condition to amplify. A
    # capped σ is σ_eff = 8n·τ, whatever the σ given: its rounding and the variation of n reach the
    # entry through ∂out/∂σ times σ_eff, once through n and once more through τ where τ is not
    # raised, by |n·8τ·∂out/∂σ| = |τ·8n·∂out/∂σ| = |σ_eff·∂out/∂σ|.
    function condition_in(f::Union{PureXC.TPSSExchange, PureXC.TPSSCorrelation, PureXC.SCANExchange, PureXC.SCANCorrelation, PureXC.M06Exchange, PureXC.M06Correlation}, k::Val, ρ::Real, σ::Real, τ::Real)
        n, s, t = big(ρ), big(σ), big(τ)
        thr = big(PureXC._tau_threshold(f))
        raised_τ = t < thr
        te = max(t, thr)
        g = max(s, big(f.thresholds.sigma_floor))
        cap = 8 * n * te
        ws = g > cap ? cap * (raised_τ ? 1 : 2) : (s < g ? big(0) : s)
        xs = (n, ws, raised_τ ? big(0) : t)
        κ = condition_terms(f, k, (ρ, σ, τ), 3, (D, α, i) -> abs(xs[i] * D[up(α, i)]))
        f isa PureXC.TPSSCorrelation || return κ
        return merge(κ, (e = min(κ.e, tpss_c_condition_y(f, ρ, σ, τ)),))
    end

    # The condition of restricted tpss_c's e in the variables its evaluation forms, n, σ, τ and
    # y = 1 − z (z = σ/(8nτ)), where none of σ and τ is replaced by rules 3 and 4 and the density is
    # at least n_thr (else Inf, and the condition in the inputs holds). Form 6 forms y from
    # fma(8n, τ, −σ), one rounding, and divides it by 8nτ, so y carries a few roundings relative to
    # itself however near z is to 1, where the condition in (n, σ, τ) grows as 1/(1 − z). With
    # e = G(n, σ, τ, y) = nε(1 + dεz³), nε = E_P·y(1 + z) + X·z² (`_tpss_c_outer`),
    # ∂G/∂y = E_P(1 + z)(1 + 2dεz³), and the partials of G in x = n, σ, τ at fixed y are
    # ∂e/∂x − ∂G/∂y·∂y/∂x, with x·∂y/∂x = z, −z, z. E_P, X and ε are evaluated in BigFloat from the
    # same pieces, and e from them must equal the exact e.
    tpss_c_condition_y(f::PureXC.TPSSCorrelation, ρ::Real, σ::Real, τ::Real) = setprecision(() -> tpss_c_condition_y_at(f, ρ, σ, τ), BigFloat, 512)
    function tpss_c_condition_y_at(f, ρ, σ, τ)
        g = exact_spec(f)
        thr = g.thresholds
        n, s, t = big(ρ), big(σ), big(τ)
        (n >= thr.density && s >= thr.sigma_floor && t >= PureXC._tau_threshold(g) && s < 8 * n * t) || return Inf
        P = PureXC._tpss_c_pbe(g.pbe, n, s)
        B = PureXC._tpss_c_bracket(P - PureXC._tpss_c_channel(g.pbe, n / 2, s / 4), n <= 2 * thr.density)
        z = s / (8 * n * t)
        EP, X = n * P, (1 + g.C0[1]) * n * B
        nε = EP * (1 - z) * (1 + z) + X * z^2
        ε = nε / n
        d1 = exact_at(exact_spec, f, Val(1), (ρ, σ, τ), 512)
        e = nε * (1 + g.d * ε * z^3)
        abs(e - d1.e) <= big(2.0)^-400 * abs(d1.e) || error("PerEntry: tpss_c pieces give e = $e, exact $(d1.e) at $((ρ, σ, τ))")
        Gy = EP * (1 + z) * (1 + 2 * g.d * ε * z^3)
        terms = (n * d1.vrho - Gy * z, s * d1.vsigma + Gy * z, t * d1.vtau - Gy * z)
        return Float64((sum(abs, terms) + abs((1 - z) * Gy)) / abs(d1.e))
    end

    """
        param_shift(f, Val(K), ρ[, σ])

    For each entry, δ_p = |exact(f's parameters as stored) − exact_spec(f)|/|exact_spec(f)|, both in
    512-bit BigFloat: the error that storing the parameters in the type of `f` causes.
    """
    function param_shift(f, k::Val, x...)
        stored = exact_at(exact_big, f, k, x, 512)
        spec = exact_at(exact_spec, f, k, x, 512)
        return entrywise((a, b) -> a == b ? 0.0 : Float64(abs(a - b) / abs(b)), stored, spec)
    end

    flat(field) = field isa Tuple ? field : (field,)

    # Truncated multivariate polynomials in BigFloat, a Dict from the multi-index to the
    # coefficient, of total degree at most K; the terms of a chain rule are their products.
    const Poly{N} = Dict{NTuple{N, Int}, BigFloat}
    pconst(N, v) = Poly{N}(ntuple(_ -> 0, N) => big(v))
    pvar(N, i) = Poly{N}(ntuple(j -> Int(j == i), N) => big(1))
    pscale(a::Poly{N}, s) where {N} = Poly{N}(k => s * v for (k, v) in a)
    pabs(a::Poly{N}) where {N} = Poly{N}(k => abs(v) for (k, v) in a)
    function padd(a::Poly{N}, b::Poly{N}) where {N}
        c = copy(a)
        for (k, v) in b
            c[k] = get(c, k, big(0)) + v
        end
        return c
    end
    function pmul(a::Poly{N}, b::Poly{N}, K) where {N}
        c = Poly{N}()
        for (i, u) in a, (j, v) in b
            k = i .+ j
            sum(k) <= K && (c[k] = get(c, k, big(0)) + u * v)
        end
        return c
    end
    # Σ_β c_β·∏ᵢ yᵢ^βᵢ to degree K, each yᵢ a polynomial without a constant term.
    function compose(c::Poly{M}, ys::NTuple{M, Poly{N}}, K) where {M, N}
        out = Poly{N}()
        powers = Dict{Tuple{Int, Int}, Poly{N}}()
        pw(i, e) = get!(() -> e == 0 ? pconst(N, 1) : pmul(pw(i, e - 1), ys[i], K), powers, (i, e))
        for (β, v) in c
            t = pconst(N, v)
            for i in 1:M
                t = pmul(t, pw(i, β[i]), K)
            end
            out = padd(out, t)
        end
        return out
    end

    # The normalized Taylor coefficients of `exact_spec(f)` at order K, by multi-index, with the
    # layout and the exact outputs.
    coefficients(f, k::Val, x) = coefficients_of(exact_at(exact_spec, f, k, x, 512), k, x)

    # The normalized Taylor coefficients, by multi-index, of the outputs `want` at order K at the
    # point x, with the layout and `want`.
    function coefficients_of(want, ::Val{K}, x) where {K}
        nσ, nτ = nsigma(x), ntau(x)
        lay = make_layout(nvars(x[1]), nσ, K, nτ)
        c = Poly{nvars(x[1]) + nσ + nτ}()
        for (αs, field) in zip(lay, values(want)), (α, v) in zip(αs, flat(field))
            c[α] = v / prod(a -> factorial(big(a)), α)
        end
        return c, lay, want
    end

    """
        chain_nzeta(f, Val(K), ρ[, σ])

    For each entry of a polarized point, the cancellation ratio κ_nζ = Σ|terms|/|entry| of the
    chain rule from e(n, ζ, σ) to e(n_α, n_β, σ), n = n_α + n_β and ζ = (n_α − n_β)/n of the
    channels raised to n_thr: for v2rho2_αα, say, the terms are E_nn, 2E_nζ ζ_α, E_ζζ ζ_α² and
    E_ζ ζ_αα. The Taylor polynomial of E is that of `exact_spec(f)` in the density variables
    composed with n_α(n, ζ) and n_β(n, ζ); Σ|terms| is its composition back with every coefficient
    replaced by its absolute value. 1 at a restricted point and at an entry whose exact value is 0.
    """
    # The Taylor polynomial E(n, ζ, σ) to degree K of the polynomial `c` in the channels of `f` at
    # the polarized densities ρ, with the channels raised to n_thr, their total n and their ζ: `c`
    # composed with n_α(n, ζ) and n_β(n, ζ). Returns E, n, the raised channels a and b, and ζ.
    function nzeta_series(f, c::Poly{N}, ρ, K) where {N}
        t = big(f.thresholds.density)
        a, b = max(big(ρ[1]), t), max(big(ρ[2]), t)
        n = a + b
        ζ = (a - b) / n
        dn, dζ, dndζ = pvar(N, 1), pvar(N, 2), pmul(pvar(N, 1), pvar(N, 2), K)
        others = ntuple(i -> pvar(N, i + 2), N - 2)
        # n_α − a = (dn(1 + ζ) + n dζ + dn dζ)/2 and n_β − b = (dn(1 − ζ) − n dζ − dn dζ)/2.
        hα = pscale(padd(padd(pscale(dn, 1 + ζ), pscale(dζ, n)), dndζ), big(1) / 2)
        hβ = pscale(padd(padd(pscale(dn, 1 - ζ), pscale(dζ, -n)), pscale(dndζ, -1)), big(1) / 2)
        return compose(c, (hα, hβ, others...), K), n, a, b, ζ
    end

    # The displacements δn and δζ of n = n_α + n_β and ζ = (n_α − n_β)/n as polynomials to degree K
    # in the displacements of the channels from a and b (variables 1 and 2 of N), the inverse of the
    # map of `nzeta_series`, with every coefficient of δζ replaced by its absolute value: through
    # them a coefficient in (n, ζ) reaches the channel entries, term by term. δn = h_α + h_β and
    # δζ = (a − b + h_α − h_β)/(n + δn) − ζ, by the geometric series of 1/(n + δn).
    function nzeta_back(N, a, b, K)
        n = a + b
        ζ = (a - b) / n
        δn = padd(pvar(N, 1), pvar(N, 2))
        q, geometric = pconst(N, 1), pconst(N, 1)
        for _ in 1:K
            q = pmul(q, pscale(δn, -1 / n), K)
            geometric = padd(geometric, q)
        end
        δζ = padd(pscale(pmul(padd(pconst(N, a - b), padd(pvar(N, 1), pscale(pvar(N, 2), -1))), geometric, K), 1 / n), pconst(N, -ζ))
        delete!(δζ, ntuple(_ -> 0, N))
        return δn, pabs(δζ)
    end

    function chain_nzeta(f, k::Val{K}, x...) where {K}
        c, lay, want = coefficients(f, k, x)
        ρ = x[1]
        ρ isa Tuple || return map(field -> field isa Tuple ? map(_ -> 1.0, field) : 1.0, want)
        N = length(first(keys(c)))
        E, n, a, b, ζ = nzeta_series(f, c, ρ, K)
        others = ntuple(i -> pvar(N, i + 2), N - 2)
        δn, aδζ = nzeta_back(N, a, b, K)
        terms = compose(pabs(E), (δn, aδζ, others...), K)
        vals = Float64[]
        for αs in lay, α in αs
            v = get(c, α, big(0))
            push!(vals, iszero(v) ? 1.0 : Float64(get(terms, α, big(0)) / abs(v)))
        end
        return relayout(want, vals)
    end

    # (|a| + |b|)/|a − b|, the cancellation ratio of the difference a − b.
    difference_ratio(a, b) = Float64((abs(a) + abs(b)) / abs(a - b))

    # The total density of a point with the channels raised to n_thr, in BigFloat.
    raised_total(f, ρ::Real) = max(big(ρ), big(f.thresholds.density))
    raised_total(f, ρ::Tuple) = sum(r -> max(big(r), big(f.thresholds.density)), ρ)

    # The cancellation ratio (|ε_P| + |ε_F|)/|ε_F − ε_P| of the difference ε_F − ε_P of (E4) of
    # `lda/lda_c_pw.md`, `lda/lda_c_vwn.md` and `lda/lda_c_vwn_rpa.md` (ε_c^P − ε_c^U of (E3) of
    # `lda/lda_c_pz.md`), at the Seitz
    # radius of the raised total density, with the parameters of `exact_spec(f)`; 1 restricted,
    # where ε_c is ε_P alone.
    eps_difference(f, ρ::Real) = 1.0
    function eps_difference(f::PureXC.PW92Correlation, ρ::Tuple)
        g = exact_spec(f)
        return setprecision(BigFloat, 512) do
            rs = PureXC._seitz_radius(raised_total(f, ρ))
            difference_ratio(PureXC._pw92_G(rs, sqrt(rs), g.params[1]), PureXC._pw92_G(rs, sqrt(rs), g.params[2]))
        end
    end
    function eps_difference(f::Union{PureXC.VWNCorrelation, PureXC.VWNRPACorrelation}, ρ::Tuple)
        g = exact_spec(f)
        return setprecision(BigFloat, 512) do
            x = sqrt(PureXC._seitz_radius(raised_total(f, ρ)))
            difference_ratio(PureXC._vwn_G(x, g.sets[1]), PureXC._vwn_G(x, g.sets[2]))
        end
    end

    function eps_difference(f::PureXC.PZ81Correlation, ρ::Tuple)
        g = exact_spec(f)
        return setprecision(BigFloat, 512) do
            rs = PureXC._seitz_radius(raised_total(f, ρ))
            difference_ratio(PureXC._pz_eps(g.U, rs), PureXC._pz_eps(g.P, rs))
        end
    end

    # The normalized Taylor coefficients of the outputs `outs` of `pbe_c` at order K in the variables
    # in which ε_c + H is formed, before the (n, ζ) chain rule: (n, ζ, σ_αα, σ_αβ, σ_ββ) at a
    # polarized point (`nzeta_series`), the inputs at a restricted one.
    function pbe_c_frame(f, outs, k::Val{K}, ρ, σ) where {K}
        c, _, _ = coefficients_of(outs, k, (ρ, σ))
        return ρ isa Tuple ? first(nzeta_series(f, c, ρ, K)) : c
    end

    # Coefficients of a 512-bit frame polynomial that are smaller than its largest coefficient of the
    # same order by more than this are zero in exact arithmetic: the composition leaves rounding
    # noise there, of relative order 2^−512 of the terms.
    const FRAME_NOISE = 1.0e-100

    """
        chain_weighted(ratio, f, c, like, Val(K), ρ, σ)

    For each entry of the outputs `like` of `pbe_c` at order K, Σ_β |T_β|·r_β/|entry|: T_β is the
    term that the coefficient β of the frame polynomial `c` (`pbe_c_frame` of `like`) contributes to
    the entry through the (n, ζ) chain rule, with every coefficient of the change of variables taken
    by its absolute value as in `chain_nzeta`, and r_β = ratio(β) the relative error of that
    coefficient per unit relative error of the stage that `ratio` describes (1 for a coefficient
    zero in exact arithmetic, `FRAME_NOISE`). Errors of relative size r_β·δ in the coefficients
    reach the entry as at most this times δ; with every r_β = 1 it is κ_nζ of `chain_nzeta`, and it
    is at most κ_nζ times the largest r_β. At a restricted point each entry is its own coefficient.
    1 at an entry whose exact value is 0.
    """
    function chain_weighted(ratio, f, c, like, k::Val{K}, ρ, σ) where {K}
        scale = Dict{Int, BigFloat}()
        for (β, v) in c
            scale[sum(β)] = max(get(scale, sum(β), big(0)), abs(v))
        end
        r(β, v) = abs(v) <= FRAME_NOISE * scale[sum(β)] ? big(1) : big(ratio(β))
        W = typeof(c)(β => abs(v) * r(β, v) for (β, v) in c)
        ch, lay, _ = coefficients_of(like, k, (ρ, σ))
        if ρ isa Tuple
            N = length(first(keys(c)))
            t = big(f.thresholds.density)
            a, b = max(big(ρ[1]), t), max(big(ρ[2]), t)
            δn, aδζ = nzeta_back(N, a, b, K)
            W = compose(W, (δn, aδζ, ntuple(i -> pvar(N, i + 2), N - 2)...), K)
        end
        vals = Float64[]
        for αs in lay, α in αs
            v = get(ch, α, big(0))
            push!(vals, iszero(v) ? 1.0 : Float64(get(W, α, big(0)) / abs(v)))
        end
        return relayout(like, vals)
    end

    # The derivatives of the BigFloat `pbe_c` `g` at the inputs x (BigFloat), as `_derivatives_at`
    # forms them, with `adjust` applied to the series of ε_c before H is formed (`_pbe_c_energy`).
    function pbe_c_adjusted(g::PureXC.PBECorrelation, k::Val{K}, ρ::Real, σ::Real, adjust) where {K}
        xs = (ρ, σ)
        s = PureXC._seed_scales(g, k, ρ, σ)
        e = PureXC._pbe_c_energy(g, PureXC._group(Val(1), Val(1), PureXC._seed(k, xs, s))..., +, adjust)
        return PureXC._derived(g, k, Val(1), Val(1), xs, s, e)
    end
    function pbe_c_adjusted(g::PureXC.PBECorrelation, k::Val{K}, ρ::Tuple, σ::Tuple, adjust) where {K}
        xs = (ρ..., σ...)
        s = PureXC._seed_scales(g, k, ρ, σ)
        e = PureXC._pbe_c_energy(g, PureXC._group(Val(2), Val(3), PureXC._seed(k, xs, s))..., +, adjust)
        return PureXC._derived(g, k, Val(2), Val(3), xs, s, e)
    end

    """
        pbe_c_ratios(f, Val(K), ρ, σ)

    The stage ratios of `pbe_c` on the coefficients of ε_c + H in its own variables (`pbe_c_frame`):
    the frame polynomial `c` of the exact outputs `like`, and for a coefficient β
    - `sum(β)`, the cancellation ratio (|w_PW| + |w_H|)/|w| of the sum w = w_PW + w_H of (E1) of
      `gga/gga_c_pbe.md`, w_PW the coefficient of n·ε_c (from `lda_c_pw_mod`, `f.pw`, at the same
      densities) and w_H that of n·H; 1 where y = A·t² > 1 (`pbe_c_y`), where the evaluation forms
      D of `_pbe_H`, which equals ε_c + H with no sum of the two (`_pbe_combine`);
    - `ε(β)` and `φ(β)`, the condition |ε_c·∂w/∂ε_c|/|w| and |φ·∂w/∂φ|/|w| of the coefficient in
      the intermediates ε_c and φ of (E1). Both enter H through E = exp(−ε_c/(γφ³)) − 1 of (E3), and
      φ also through γφ³ and t² ∝ 1/φ². They vary slowly with the inputs, so a coefficient can be
      far more sensitive to them than κ_in shows: at large y, D ∝ 1/y² ∝ E², which amplifies a
      relative change of z = −ε_c/(γφ³) by about 2z; at small t the σ³ coefficient of log(1 + X)
      is E(E²/3 − 1)·y³ to leading order, which vanishes at E = √3. ε_c is scaled by (1 ± λ)
      through the `adjust` argument of `_pbe_c_energy`; φ by (1 ± λ) inside H through β·(1 ± λ)⁻²
      and γ·(1 ± λ)³, which H contains only as γφ³ and (β/γ)·t². Central differences in 512-bit
      BigFloat with λ = 1e-30, whose truncation error is of relative order λ².
    """
    function pbe_c_ratios(f::PureXC.PBECorrelation, k::Val{K}, ρ, σ) where {K}
        g = exact_spec(f)
        ylarge = pbe_c_y(f, ρ, σ) > 1
        pw = exact_at(exact_spec, f.pw, k, (ρ,), 512)
        return setprecision(BigFloat, 512) do
            λ = big(10)^-30
            r, s = bigin(ρ), bigin(σ)
            φscaled(t) = PureXC.PBECorrelation{BigFloat}(g.β / (1 + t)^2, g.γ * (1 + t)^3, g.B, g.pw, g.thresholds)
            evals = (
                pbe_c_adjusted(g, k, r, s, identity),
                pbe_c_adjusted(g, k, r, s, e -> e * (1 + λ)), pbe_c_adjusted(g, k, r, s, e -> e * (1 - λ)),
                pbe_c_adjusted(φscaled(λ), k, r, s, identity), pbe_c_adjusted(φscaled(-λ), k, r, s, identity),
            )
            like = evals[1]
            c, εp, εm, φp, φm = map(d -> pbe_c_frame(f, d, k, ρ, σ), evals)
            # The PW92 part has no σ entries; it is 0 there.
            pwfull = NamedTuple{keys(like)}(map(name -> occursin("sigma", String(name)) ? map(zero, like[name]) : pw[name], keys(like)))
            cpw = pbe_c_frame(f, pwfull, k, ρ, σ)
            difference(p, m) = β -> Float64(abs(get(p, β, big(0)) - get(m, β, big(0))) / (2λ * abs(c[β])))
            sumratio(β) = ylarge ? 1.0 : (p = get(cpw, β, big(0)); Float64((abs(p) + abs(c[β] - p)) / abs(c[β])))
            (; c, like, sum = sumratio, ε = difference(εp, εm), φ = difference(φp, φm))
        end
    end

    # A ratio of `pbe_c_ratios` carried into the entries (`chain_weighted`).
    function pbe_c_carried(f, k::Val, ρ, σ, which)
        p = pbe_c_ratios(f, k, ρ, σ)
        return setprecision(() -> chain_weighted(which(p), f, p.c, p.like, k, ρ, σ), BigFloat, 512)
    end

    """
        pbe_c_sum(f, Val(K), ρ, σ)

    For each entry of `pbe_c`, κ_sum: the cancellation ratio of the sum of (E1) on the coefficients
    of ε_c + H (`pbe_c_ratios`), carried into the entry through the (n, ζ) chain rule
    (`chain_weighted`). At a restricted point it is the ratio (|e_PW| + |e_H|)/|e| of the entry.
    """
    pbe_c_sum(f::PureXC.PBECorrelation, k::Val, ρ, σ) = pbe_c_carried(f, k, ρ, σ, p -> p.sum)

    """
        pbe_c_intermediates(f, Val(K), ρ, σ)

    For each entry of `pbe_c`, (κ_ε, κ_φ): the condition of the coefficients of ε_c + H in ε_c and
    in φ (`pbe_c_ratios`), carried into the entry through the (n, ζ) chain rule (`chain_weighted`).
    """
    pbe_c_intermediates(f::PureXC.PBECorrelation, k::Val, ρ, σ) = (pbe_c_carried(f, k, ρ, σ, p -> p.ε), pbe_c_carried(f, k, ρ, σ, p -> p.φ))

    # y = A·t² of (E3) of `gga/gga_c_pbe.md` at a point of `pbe_c`, from `exact_spec(f)` in 512-bit
    # BigFloat: the channels raised to n_thr and their total, σ (polarized, the total
    # σ_αα + 2σ_αβ + σ_ββ) raised to the σ floor, and φ and ε_c of the raised channels (rules 2 to 5).
    function pbe_c_y(f::PureXC.PBECorrelation, ρ, σ)
        g = exact_spec(f)
        thr = g.thresholds
        return setprecision(BigFloat, 512) do
            if ρ isa Tuple
                a, b = max(big(ρ[1]), thr.density), max(big(ρ[2]), thr.density)
                n = a + b
                ζ, up, um = PureXC._zeta_parts(a, b)
                φ = PureXC._pbe_phi(ζ, up, um, thr.zeta)
                ε = PureXC._pw92_eps(g.pw, PureXC._seitz_radius(n), ζ, up, um, thr.zeta)
                s = max(max(big(σ[1]), thr.sigma_floor) + 2 * big(σ[2]) + max(big(σ[3]), thr.sigma_floor), thr.sigma_floor)
            else
                n = max(big(ρ), thr.density)
                φ = big(1)
                ε = PureXC._pw92_eps(g.pw, PureXC._seitz_radius(n))
                s = max(big(σ), thr.sigma_floor)
            end
            Float64(PureXC._pbe_y(g, n, φ^2, φ^3, s, ε)[8])
        end
    end

    at_least(g, κ) = map(field -> field isa Tuple ? map(c -> max(g, c), field) : max(g, field), κ)
    at_least_one(κ) = at_least(1, κ)
    entrymax(a, b) = entrywise(max, a, b)

    """
        kappa(f, Val(K), ρ[, σ])

    The factor κ of each entry in its Float32 bound, every factor at least 1: the input condition
    κ_in of `condition_in`, and for a functional whose evaluation passes a rounding through
    cancellations that κ_in does not bound, the product of the cancellation ratios of those stages
    (each method names them in evaluation order). A rounding made in one stage reaches the entry
    multiplied by the ratio of every later stage it passes through, so the ratios of nested stages
    multiply; κ_in and that chain are independent sources, so κ is the larger of the two.
    """
    kappa(f, k::Val, x...) = at_least_one(condition_in(f, k, x...))

    # Each entry of the NamedTuple of factors κ multiplied by the scalar s.
    entryscale(s, κ) = map(field -> field isa Tuple ? map(c -> s * c, field) : s * field, κ)

    # PW92: G_P and G_F, then their difference ε_F − ε_P of (E4) (`eps_difference`), then the (n, ζ)
    # chain rule to the channels (`chain_nzeta`, measured 343 for v2rho2_αα at
    # (3.0f-15, 3.1622776f-14)): κ = max(κ_in, κ_Δ·κ_nζ).
    kappa(f::PureXC.PW92Correlation, k::Val, ρ) =
        entrymax(at_least_one(condition_in(f, k, ρ)), entryscale(max(1, eps_difference(f, ρ)), at_least_one(chain_nzeta(f, k, ρ))))

    # VWN and VWN-RPA: G of (E1) has no error that grows with x = r_s^(1/2) (at most 21 eps of the
    # type for every coefficient to order 4 over x from 0.01 to 250, `test/scans/vwn_g_forms.jl`),
    # then the difference ε_F − ε_P (`eps_difference`), then the (n, ζ) chain rule (`chain_nzeta`),
    # as for PW92: κ = max(κ_in, κ_Δ·κ_nζ).
    kappa(f::Union{PureXC.VWNCorrelation, PureXC.VWNRPACorrelation}, k::Val, ρ) =
        entrymax(at_least_one(condition_in(f, k, ρ)), entryscale(max(1, eps_difference(f, ρ)), at_least_one(chain_nzeta(f, k, ρ))))

    # PZ81: ε_c^U and ε_c^P of (E1) or (E2), each without cancellation, then their difference
    # ε_c^P − ε_c^U of (E3) (`eps_difference`), then the (n, ζ) chain rule (`chain_nzeta`), as for
    # PW92: κ = max(κ_in, κ_Δ·κ_nζ). The numerator of f(ζ), u₊^(4/3) + u₋^(4/3) − 2, cancels as
    # ζ → 0 (it is (4/9)ζ² + O(ζ⁴)), so the Float32 error of f(ζ) is absolute, not relative to f:
    # at most 4.7 eps(Float32) for its value at the points below. It multiplies ε_c^P − ε_c^U and
    # reaches the entries through the ζ terms of the (n, ζ) chain rule, whose sum κ_nζ counts, so
    # it is of the order of the roundings the bound already counts. Measured
    # (`test/scans/pz81_fzeta_numerator.jl`, against the same evaluation with the numerator formed
    # in Float64): at (0.3, 0.3(1 + 4 eps)) it raises v2rho2_αα from 0.34 to 5.4 eps (bound
    # 109 eps); over (a, a(1 + 2^-j)), a from 1e-12 to 1e4, j = 1 … 23, it raises an entry by at most
    # 154 eps (v2rho2_ββ at (1e-12, 1.125e-12), bound 1.5e4 eps), at most 0.081 of its bound at any
    # entry.
    kappa(f::PureXC.PZ81Correlation, k::Val, ρ) =
        entrymax(at_least_one(condition_in(f, k, ρ)), entryscale(max(1, eps_difference(f, ρ)), at_least_one(chain_nzeta(f, k, ρ))))

    # pbe_c: ε_c carries the difference ε_F − ε_P of its PW92 part (`eps_difference`, κ_Δ) and passes
    # into the sum of the PW92 and H terms of (E1) and into H; φ is formed apart and enters H; each
    # stage's ratio on the coefficients of ε_c + H (`pbe_c_ratios`: κ_sum of the sum, measured 17.4
    # for v2rho2 at (0.016639212f0, 4.1918862f-5), and the conditions κ_ε and κ_φ in ε_c and φ) is
    # then carried into the entries through the (n, ζ) chain rule term by term (`chain_weighted`):
    # κ = max(κ_in, C(κ_Δ·max(κ_sum, κ_ε)), C(κ_φ)), C(r) = Σ_β|T_β|·r_β/|entry|, at most
    # κ_nζ·max r_β.
    function kappa(f::PureXC.PBECorrelation, k::Val, ρ, σ)
        p = pbe_c_ratios(f, k, ρ, σ)
        Δ = max(1, eps_difference(f.pw, ρ))
        viaε, viaφ = setprecision(BigFloat, 512) do
            (
                chain_weighted(β -> Δ * max(1, p.sum(β), p.ε(β)), f, p.c, p.like, k, ρ, σ),
                chain_weighted(β -> max(1, p.φ(β)), f, p.c, p.like, k, ρ, σ),
            )
        end
        return entrymax(entrymax(at_least_one(condition_in(f, k, ρ, σ)), at_least_one(viaε)), at_least_one(viaφ))
    end

    """
        lyp_sigma_coefficients(f, Val(K), ρ, σ)

    For each entry of polarized `lyp_c`, the cancellation ratio Σ|terms|/|c| of the coefficient c
    of each σ variable it is a derivative in, in S = c_αα·σ_αα + c_αβ·σ_αβ + c_ββ·σ_ββ (the form of
    `_lyp_polarized`, from (E1) and (E3) of `gga/gga_c_lyp.md`), the largest where it is a derivative
    in more than one, and 1 in none: c_αβ = P·(47 − 7δ)/9 − 4/3 (its terms cancel to −1/36 at
    n_α = n_β and δ → 0, a ratio of 95) and c_αα = P·[(1 − 3δ)/9 − (δ − 11)/9·x_α] − x_β², with
    x_σ = n_σ/n, P = x_α·x_β and δ = c·m + d·m/(1 + d·m), m = n^(−1/3), of the channels raised to
    n_thr; c_ββ likewise. 1 restricted, where the coefficient (3 + 7δ)/72 is a sum of positive terms.
    """
    lyp_sigma_coefficients(f::PureXC.LYPCorrelation, k::Val, ρ::Real, σ::Real) = map(field -> field isa Tuple ? map(_ -> 1.0, field) : 1.0, exact_at(exact_spec, f, k, (ρ, σ), 512))
    function lyp_sigma_coefficients(f::PureXC.LYPCorrelation, k::Val{K}, ρ::Tuple, σ::Tuple) where {K}
        g = exact_spec(f)
        ratios = setprecision(BigFloat, 512) do
            t = big(f.thresholds.density)
            a, b = max(big(ρ[1]), t), max(big(ρ[2]), t)
            n = a + b
            xa, xb = a / n, b / n
            P = xa * xb
            m = cbrt(1 / n)
            δ = g.c * m + g.d * m / (1 + g.d * m)
            ratio(terms) = Float64(sum(abs, terms) / abs(sum(terms)))
            (
                ratio((P * (1 - 3δ) / 9, -P * (δ - 11) / 9 * xa, -xb^2)),
                ratio((P * (47 - 7δ) / 9, -big(4) / 3)),
                ratio((P * (1 - 3δ) / 9, -P * (δ - 11) / 9 * xb, -xa^2)),
            )
        end
        want = exact_at(exact_spec, f, k, (ρ, σ), 512)
        lay = make_layout(2, 3, K)
        vals = Float64[]
        for αs in lay[1:length(want)], α in αs
            push!(vals, maximum((α[3] > 0 ? ratios[1] : 1.0, α[4] > 0 ? ratios[2] : 1.0, α[5] > 0 ? ratios[3] : 1.0)))
        end
        return relayout(want, vals)
    end

    # lyp_c: the input condition, and the coefficients of the σ variables (`lyp_sigma_coefficients`).
    kappa(f::PureXC.LYPCorrelation, k::Val, ρ, σ) = entrymax(at_least_one(condition_in(f, k, ρ, σ)), lyp_sigma_coefficients(f, k, ρ, σ))

    # M06 exchange: e = Σ_σ e_σ^LSDA·[F_x·f(w) + h], with f(w) = Σ aᵢwⁱ evaluated by Horner's rule, whose
    # roundings are relative to the partial sums, up to Σ|aᵢ||w|ⁱ (524·|f| at w ≈ 0.8995, 136·|f| at
    # w = 1, `mgga/mgga_x_m06_l.md` section 7). κ of e is max(κ_in, Σ_σ |e_σ^LSDA|(F_x·Σ|aᵢ||w|ⁱ + |h|)/|e|)
    # over the channels above n_thr, at the inputs after rules 3–4; the derivatives keep κ_in.
    function kappa(f::PureXC.M06Exchange, k::Val, x...)
        κ = at_least_one(condition_in(f, k, x...))
        return merge(κ, (e = max(κ.e, m06_x_ratio(exact_spec(f), x...)),))
    end
    function m06_x_ratio(g, x...)
        return setprecision(BigFloat, 512) do
            thr, sfl, tthr = big(g.thresholds.density), big(g.thresholds.sigma_floor), big(g.tau_threshold)
            channels = if length(x) == 3 && x[1] isa Real
                n, s, t = big(x[1]), big(x[2]), big(x[3])
                t = max(t, tthr)
                s = min(max(s, sfl), 8 * n * t)
                n / 2 > thr ? ((n / 2, s / 4, t / 2), (n / 2, s / 4, t / 2)) : ()
            else
                ρ, σ, τ = x
                Tuple(
                    (n, min(max(big(s), sfl), 8 * n * max(big(t), tthr)), max(big(t), tthr))
                        for (n, s, t) in ((big(ρ[1]), σ[1], τ[1]), (big(ρ[2]), σ[3], τ[2])) if n > thr
                )
            end
            isempty(channels) && return 1.0
            CF = 3 * cbrt(6 * big(π)^2)^2 / 5
            num, den = big(0), big(0)
            for (n, s, t) in channels
                tt = t / n^(big(5) / 3)
                w = (CF / 2 - tt) / (CF / 2 + tt)
                x2 = s / n^(big(8) / 3)
                u = x2 / (4 * cbrt(6 * big(π)^2)^2)
                Fx = 1 + g.κ * g.μ * u / (g.κ + g.μ * u)
                h = isnothing(g.d) ? zero(x2) : PureXC._vs98_h(g.αx, g.d, x2, 2 * tt - CF)
                ex = n^(big(4) / 3)
                num += ex * (Fx * sum(abs(g.a[i + 1]) * abs(w)^i for i in 0:11) + abs(h))
                den += ex * (Fx * evalpoly(w, g.a) + h)
            end
            Float64(num / abs(den))
        end
    end

    # p86_c: e = n·ε_c^PZ + T is the sum of the PZ81 part, which carries its own factor κ_PZ (`kappa` of
    # `lda_c_pz` at the same densities and thresholds), and the gradient term T, formed without
    # cancellation. A rounding of each part reaches an entry relative to that part, so
    # κ = max(κ_in, (κ_PZ·|E_PZ| + |E_T|)/|E|), E_PZ the entry of the PZ81 part (zero for a σ
    # derivative), E_T = E − E_PZ.
    function kappa(f::PureXC.P86Correlation, k::Val, ρ, σ)
        pz = PureXC.PZ81Correlation{typeof(f.thresholds.density)}(f.pz.U, f.pz.P, f.thresholds)
        E = exact_at(exact_spec, f, k, (ρ, σ), 512)
        Epz = in_layout(exact_at(exact_spec, pz, k, (ρ,), 512), E)
        κpz = in_layout(kappa(pz, k, ρ), E)
        all3(nt) = collect(Iterators.flatten(map(flat, values(nt))))
        es, ps, cs = all3(E), all3(Epz), all3(κpz)
        sums = relayout(E, [iszero(es[i]) ? 1.0 : Float64((cs[i] * abs(ps[i]) + abs(es[i] - ps[i])) / abs(es[i])) for i in eachindex(es)])
        return entrymax(at_least_one(condition_in(f, k, ρ, σ)), at_least_one(sums))
    end

    # The shift δ_w of the default constants rounded to Float64, with which a Float32 functional
    # above `_float32_max_order` evaluates (`PureXC._widened`), against `exact_spec`.
    function widened_shift(f, k::Val, x...)
        stored = exact_at(g -> PureXC._with_number_type(PureXC._widened(g, Float64), BigFloat), f, k, x, 512)
        spec = exact_at(exact_spec, f, k, x, 512)
        return entrywise((a, b) -> a == b ? 0.0 : Float64(abs(a - b) / abs(b)), stored, spec)
    end

    """
        float32_bound(f, Val(K), ρ[, σ])

    For each entry, its Float32 bound in eps(Float32), (b): N = c·R·κ + δ_p/eps(Float32) with
    c = 8 roundings per Taylor layer, R = K + 1 layers, the factor κ of `kappa` (the input condition
    κ_in, and the cancellation ratio of the intermediate each functional names), and the shift δ_p
    of `param_shift` that the parameters stored in Float32 cause. Above `_float32_max_order` the
    functional evaluates in Float64 and rounds each output once: N = 1/2 + c·R·κ·eps(Float64)/eps(Float32)
    + δ_w/eps(Float32), with δ_w of `widened_shift`. `in_float32` chooses the first form at any
    order, for an evaluation in pure Float32 (`PureXC._derivatives_at` of the Float32 functional).
    """
    function float32_bound(f, k::Val{K}, x...; in_float32 = K <= PureXC._float32_max_order(typeof(f))) where {K}
        κ = kappa(f, k, x...)
        layers = 8 * (K + 1)
        in_float32 && return entrywise((c, d) -> layers * c + d / eps(Float32), κ, param_shift(f, k, x...))
        return entrywise((c, d) -> 1 / 2 + layers * c * (eps(Float64) / eps(Float32)) + d / eps(Float32), κ, widened_shift(f, k, x...))
    end

    # An XC with its terms rebuilt by `exact_spec` and its weights, exact-exchange and PT2 fractions
    # converted exactly.
    exact_spec(xc::PureXC.XC) = PureXC.XC(map(t -> (big(t[1]), exact_spec(t[2])), xc.terms); exx = big(xc.exx), pt2 = big.(xc.pt2))

    # The inputs of a term of a sum evaluated at `x`: an LDA (or an XC of LDA terms) in a GGA sum
    # takes ρ alone.
    term_inputs(f, x) = (PureXC.family(f) === :lda && length(x) == 2) ? (x[1],) : x

    # The values `r` of an LDA term, one per entry of its own layout, in the field layout of the GGA
    # outputs `like` of its sum: the fields of `r` where `like` has them, zeros of each field's shape
    # for every field with a σ derivative.
    function in_layout(r::NamedTuple, like::NamedTuple)
        vals = map(name -> haskey(r, name) ? r[name] : (like[name] isa Tuple ? map(zero, like[name]) : zero(like[name])), keys(like))
        return NamedTuple{keys(like)}(vals)
    end

    """
        float32_bound(xc::XC, Val(K), ρ[, σ]; in_float32)

    For each entry of the weighted sum S = Σᵢ wᵢ·eᵢ of the m terms of `xc`, its Float32 bound in
    eps(Float32), (b), from the bounds Nᵢ of the terms (`float32_bound` of each, in Float32 where
    the term is evaluated in Float32): N = Σᵢ |wᵢ·eᵢ|·(Nᵢ + m)/|S|, with one rounding of the product
    wᵢ·outᵢ and m − 1 of the sums, each relative to at most Σᵢ |wᵢ·eᵢ|. Above the XC's
    `_float32_max_order` the terms and the sum are formed in Float64 and each output is rounded
    once: N = 1/2 + Σᵢ |wᵢ·eᵢ|·(Nᵢ − 1/2 + m·eps(Float64)/eps(Float32))/|S|, the 1/2 of each term's
    own rounding taken out of Nᵢ. An LDA term of a GGA sum is evaluated at ρ alone and its entries
    and bounds are placed in the GGA layout (`in_layout`): its σ entries are exact zeros and add
    nothing.
    """
    function float32_bound(xc::PureXC.XC, k::Val{K}, x...; in_float32 = K <= PureXC._float32_max_order(typeof(xc))) where {K}
        m = length(xc.terms)
        S = exact_at(exact_spec, xc, k, x, 512)
        parts = map(xc.terms) do (w, f)
            xt = term_inputs(f, x)
            e = exact_at(exact_spec, f, k, xt, 512)
            N = float32_bound(f, k, xt...; in_float32 = in_float32 && K <= PureXC._float32_max_order(typeof(f)))
            if length(xt) != length(x)
                e, N = in_layout(e, S), in_layout(N, S)
            end
            (big(w), collect(Iterators.flatten(map(flat, values(e)))), collect(Iterators.flatten(map(flat, values(N)))))
        end
        s = collect(Iterators.flatten(map(flat, values(S))))
        vals = map(eachindex(s)) do j
            # A term whose exact entry is 0 adds nothing; its own bound is not defined there.
            term(p) = iszero(p[2][j]) ? big(0) : abs(p[1] * p[2][j]) * (in_float32 ? p[3][j] + m : p[3][j] - 1 / 2 + m * eps(Float64) / eps(Float32))
            num = sum(term, parts)
            # An exactly zero sum of exactly zero terms is checked against its exact zero absolutely,
            # as a zero entry of a single functional (`condition_terms`): 0, not 0/0.
            iszero(s[j]) && return iszero(num) ? 0.0 : Inf
            Float64((in_float32 ? 0 : 1 // 2) + num / abs(s[j]))
        end
        return relayout(S, vals)
    end

    """
        entries_ok(f, Val(K), ρ[, σ]; got = xc_derivatives(f, Val(K), ρ[, σ]))

    Whether every entry of `entry_errors` meets its bound: 1e-6 relative in Float64, the
    accuracy floor the user set; `float32_bound` times eps(Float32) in Float32, (b). An error of 0 always
    passes and an infinite error always fails. On a failure it prints the worst entry against its
    bound: its field, its index, its error and its exact value. `except`, a collection of
    (field, index) pairs, leaves those entries out; `only`, such a collection, checks those entries
    alone. `in_float32`, when given, chooses the form of `float32_bound` (true for `got` evaluated
    in pure Float32 at any order).
    """
    function entries_ok(f, k::Val, x...; got = xc_derivatives(f, k, x...), except = (), only = nothing, in_float32 = nothing)
        T = typeof(got.e)
        err, want = errors_and_exact(f, k, x, got)
        bound = if T === Float64
            map(field -> field isa Tuple ? map(_ -> 1.0e-6, field) : 1.0e-6, err)
        elseif T === Float32
            map(field -> field isa Tuple ? map(b -> b * eps(Float32), field) : field * eps(Float32), isnothing(in_float32) ? float32_bound(f, k, x...) : float32_bound(f, k, x...; in_float32))
        else
            error("PerEntry: no bound for the result type $T")
        end
        worst, at = 0.0, nothing
        for name in keys(err)
            for (i, (e, b, w)) in enumerate(zip(flat(err[name]), flat(bound[name]), flat(want[name])))
                ((name, i) in except || (!isnothing(only) && !((name, i) in only))) && continue
                ok = iszero(e) || (isfinite(e) && e <= b)
                r = ok ? e / b : Inf
                if !ok && (isnothing(at) || r > worst)
                    worst, at = r, (name, i, e, b, w)
                end
            end
        end
        isnothing(at) && return true
        name, i, e, b, w = at
        println("PerEntry: ", nameof(typeof(f)), "{", T, "} at ", x, ": worst entry ", name, "[", i, "], error ", e, " (bound ", b, "), exact ", Float64(w))
        return false
    end

    # The exact value of one entry (field `name`, index `i`) of `exact_spec(f)` at order K.
    exact_entry(f, k::Val, x, name, i = 1) = flat(exact_at(exact_spec, f, k, x, 512)[name])[i]
    # The same entry of `exact_big(f)`, the function of the parameters as stored in `f`.
    stored_entry(f, k::Val, x, name, i = 1) = flat(exact_at(exact_big, f, k, x, 512)[name])[i]

    # The relative tolerance of an independent value printed with `digits` significant digits:
    # 1e-12 for 13 digits or more, otherwise one unit in the last printed digit.
    digits_tol(digits) = max(1.0e-12, 10.0^(1 - digits))

    # Whether the independent value `v` (printed with `digits` significant digits) agrees with the
    # exact entry.
    agrees(v, exact, digits) = abs(big(v) - exact) <= digits_tol(digits) * abs(exact)

    # Bound (b) of a Float32 call above `_float32_max_order`, evaluated in Float64 with the default
    # constants rounded once to Float64 (`PureXC._widened`) and rounded once to Float32: 5 eps(Float32)
    # per entry, 0.5 for the output rounding plus the Float64 evaluation.
    const WIDENED_BOUND = 5 * eps(Float32)

    # Whether every entry of a Float32 call above `_float32_max_order` is within `WIDENED_BOUND` of
    # `exact_spec`.
    function widened_ok(f, k::Val{K}, x...) where {K}
        K > PureXC._float32_max_order(typeof(f)) || error("PerEntry: order $K is evaluated in Float32")
        return all(e -> e <= WIDENED_BOUND, Iterators.flatten(map(flat, values(entry_errors(f, k, x...)))))
    end

    # The control points of a functional, restricted and polarized at (0.3, 0.1), with ordinary σ.
    control_inputs(f::PureXC.AbstractLDA, ::Type{T}) where {T} = ((T(0.3),), ((T(0.3), T(0.1)),))
    control_inputs(f::PureXC.AbstractGGA, ::Type{T}) where {T} =
        ((T(0.3), T(0.2)), ((T(0.3), T(0.1)), (T(0.2), T(0.05), T(0.1))))
end

@testitem "PerEntry: the per-entry check" setup = [PerEntry] begin
    using .PerEntry: entries_ok, entry_errors, exact_spec, exact_at
    using PureXC
    f = lda_x()
    # Oracle: `exact_spec`, checked against the closed form (E2) e = −(3/4)(3/π)^(1/3)·n^(4/3) and
    # its derivatives in 512-bit BigFloat. Bound (b): the closed form is a product of four BigFloat
    # roundings per derivative, 8·eps(512-bit)·4 < 1e-150.
    n = 0.3
    want = exact_at(exact_spec, f, Val(3), (n,), 512)
    setprecision(BigFloat, 512) do
        C = -(big(3) / 4) * cbrt(3 / big(π))
        p = big(4) // 3
        closed = (C * big(n)^p, C * p * big(n)^(p - 1), C * p * (p - 1) * big(n)^(p - 2), C * p * (p - 1) * (p - 2) * big(n)^(p - 3))
        @test all(abs.(values(want) .- closed) .<= 1.0e-150 .* abs.(closed))
    end
    @test entries_ok(f, Val(3), n)
    got = xc_derivatives(f, Val(3), n)
    @test !entries_ok(f, Val(3), n; got = merge(got, (v2rho2 = got.v2rho2 * (1 + 1.0e-5),)))
    # `except` leaves the perturbed entry out; `only` checks it alone.
    @test entries_ok(f, Val(3), n; got = merge(got, (v2rho2 = got.v2rho2 * (1 + 1.0e-5),)), except = ((:v2rho2, 1),))
    @test !entries_ok(f, Val(3), n; got = merge(got, (v2rho2 = got.v2rho2 * (1 + 1.0e-5),)), only = ((:v2rho2, 1),))
    @test entries_ok(f, Val(3), n; got = merge(got, (v2rho2 = got.v2rho2 * (1 + 1.0e-5),)), only = ((:vrho, 1), (:e, 1)))
    # A structural zero: the mixed entry of the per-channel lda_x is exactly 0.
    gp = xc_derivatives(f, Val(2), (0.3, 0.1))
    @test entries_ok(f, Val(2), (0.3, 0.1); got = gp)
    @test !entries_ok(f, Val(2), (0.3, 0.1); got = merge(gp, (v2rho2 = (gp.v2rho2[1], 1.0e-300, gp.v2rho2[3]),)))
    # A field with an entry missing throws rather than skipping it.
    @test_throws "PerEntry: a field has" entry_errors(f, Val(2), (0.3, 0.1); got = merge(gp, (v2rho2 = gp.v2rho2[1:2],)))
    # An entry beyond floatmax(Float32): v4rho4_ββββ of lda_x at (1, 1.5e-15) is about −1e39.
    g32 = lda_x(Float32)
    x32 = (1.0f0, 1.5f-15)
    @test exact_at(exact_spec, g32, Val(4), (x32,), 512).v4rho4[end] < -floatmax(Float32)
    base = xc_derivatives(g32, Val(4), x32)
    with_last(v) = merge(base, (v4rho4 = (base.v4rho4[1:(end - 1)]..., v),))
    @test entry_errors(g32, Val(4), x32; got = with_last(-Inf32)).v4rho4[end] == 0
    @test entry_errors(g32, Val(4), x32; got = with_last(Inf32)).v4rho4[end] == Inf
    @test !entries_ok(g32, Val(4), x32; got = with_last(Inf32))
    @test !entries_ok(f, Val(3), n; got = merge(got, (e = NaN,)))
    # exact_spec is the default constructor in BigFloat, whatever the type of the functional.
    for build in (lda_x, lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa, lda_c_pz, pbe_x, pbe_c, b88_x, lyp_c, p86_c, mpw91_x, wb97x_d), T in (Float64, Float32)
        g, ref = exact_spec(build(T)), build(BigFloat)
        @test PerEntry.parameters(g) == PerEntry.parameters(ref)
        @test typeof(g) == typeof(ref)
    end
    @test exact_spec(lda_c_pw(Float32)).params == lda_c_pw(BigFloat).params
    @test exact_spec(lda_c_pw_mod(Float32)).params == lda_c_pw_mod(BigFloat).params
    @test exact_spec(lda_c_pw_mod(Float32)).fz20 == lda_c_pw_mod(BigFloat).fz20
    @test exact_spec(lda_c_pw(Float32)).thresholds.zeta == eps(Float32)
    @test_throws "PerEntry: the parameters" exact_spec(PureXC.PBEExchange{Float64}(0.9, 0.2, pbe_x().thresholds))
end

# The input condition of polarized pbe_c is taken in σ_tot where the evaluation forms σ_tot exactly
# (`condition_in`). Exact (`==`) for the formation of σ_tot, which is Float32 arithmetic on
# Float32 values.
@testitem "PerEntry: κ_in of pbe_c in σ_tot formed exactly" setup = [PerEntry] begin
    using .PerEntry: condition_in, raw_condition_in, sigma_total_exact, entries_ok, flat
    f = pbe_c(Float32)
    # σαβ = −σαα = −σββ: the Float32 total is 0, the exact total.
    x = ((4.456255f-12, 4.456255f-12), (5.41132f9, -5.41132f9, 5.41132f9))
    σ = x[2]
    @test σ[1] + 2 * σ[2] + σ[3] == 0
    @test sigma_total_exact(f, σ)
    # The input condition in σαα, σαβ and σββ is 4.1e37 (no correct bit in Float32 at any order);
    # in (n_α, n_β, σ_tot) it is 1.3, and the entries are within the bound it gives.
    @test raw_condition_in(f, Val(0), x...).e > 1 / eps(Float32)
    @test condition_in(f, Val(0), x...).e < 2
    for K in 0:min(PureXC._float32_max_order(typeof(f)), 4)
        @test entries_ok(f, Val(K), x...; got = PureXC._derivatives_at(f, Val(K), x...), in_float32 = true)
    end
    # At a 3:1 split with σαβ = ½√(σαα σββ) the total, 5.25, is exact and nothing cancels, so the
    # two conditions are the same sum: each is a 512-bit value rounded once to Float64, so they
    # agree within eps(Float64) relative, (b).
    y = ((0.75f0, 0.25f0), (4.0f0, 0.5f0, 0.25f0))
    @test sigma_total_exact(f, y[2])
    raw, refined = raw_condition_in(f, Val(2), y...), condition_in(f, Val(2), y...)
    for name in keys(raw), (a, b) in zip(flat(raw[name]), flat(refined[name]))
        @test abs(a - b) <= eps(Float64) * abs(a)
    end
    # σαβ = −prevfloat(σαα) at σαα = σββ, the accepted σαβ nearest to cancellation: the total is
    # 2 ulps of σαα, formed exactly.
    p = σ[1]
    @test p - 2 * prevfloat(p) + p == 2 * (p - prevfloat(p))
    @test sigma_total_exact(f, (p, -prevfloat(p), p))
    # A total that rounds: the raw condition is kept.
    z = ((0.5f0, 0.5f0), (1.0f0, 1.0f-4, 3.0f-8))
    @test !sigma_total_exact(f, z[2])
    @test condition_in(f, Val(0), z...) == raw_condition_in(f, Val(0), z...)
end

# Restricted TPSS terms at τ = 0, raised to τ_thr, with σ beyond the cap 8n·τ_thr: e takes σ_eff =
# 8n·τ_thr whatever the σ given, so its condition in the inputs after the rules is that of n and
# σ_eff alone (`condition_in`), about 3.4 for tpss_c, where the raw condition in the σ given is
# 1.3e6 (vsigma is the partial at σ_eff, times a σ 1.3e6 times larger). Below the cap and above
# τ_thr nothing is replaced and the two conditions agree within eps(Float64) relative, (b).
@testitem "PerEntry: κ_in of restricted TPSS after rules 3 and 4" setup = [PerEntry] begin
    using .PerEntry: condition_in, raw_condition_in, entries_ok, flat
    x = (1.0f-12, 1.0339758f-25, 0.0f0)
    for f in (tpss_c(Float32), tpss_x(Float32))
        @test raw_condition_in(f, Val(0), x...).e > 1.0e5
        @test condition_in(f, Val(0), x...).e < 10
        @test entries_ok(f, Val(0), x...; got = PureXC._derivatives_at(f, Val(0), x...), in_float32 = true)
        y = (0.3f0, 0.01f0, 0.5f0)
        raw, refined = raw_condition_in(f, Val(1), y...), condition_in(f, Val(1), y...)
        for name in keys(raw), (a, b) in zip(flat(raw[name]), flat(refined[name]))
            @test abs(a - b) <= eps(Float64) * abs(a)
        end
    end
end

# Restricted tpss_c just below the cap at n = n_thr, 1 − z = 2.3e-6: the condition of e in (n, σ, τ)
# is 1.3e6, about 1/(1 − z), but form 6 forms y = 1 − z with one rounding of fma(8n, τ, −σ), and in
# (n, σ, τ, y) the condition is 9.2 (`tpss_c_condition_y`). Moving σ toward the cap leaves it there
# while the condition in the inputs doubles at each halving of 1 − z; the Float32 errors stay within
# the bound it gives. At a point away from the cap the smaller of the two is the condition in the
# inputs.
@testitem "PerEntry: κ_in of restricted tpss_c in y = 1 − z" setup = [PerEntry] begin
    using .PerEntry: condition_in, raw_condition_in, tpss_c_condition_y, entries_ok
    f = tpss_c(Float32)
    n, τ = 1.0f-15, 1.2500029f-18
    cap = 8 * big(n) * big(τ)
    for j in (10, 16, 21)
        x = (n, Float32(cap * (1 - big(2.0)^-j)), τ)
        @test raw_condition_in(f, Val(0), x...).e > 2.0^j
        @test 9 < condition_in(f, Val(0), x...).e < 10
        @test entries_ok(f, Val(0), x...; got = PureXC._derivatives_at(f, Val(0), x...), in_float32 = true)
    end
    @test condition_in(f, Val(0), 1.0f-15, 1.0f-32, τ).e < 10
    y = (0.3f0, 0.01f0, 0.5f0)
    @test condition_in(f, Val(0), y...).e == raw_condition_in(f, Val(0), y...).e < tpss_c_condition_y(f, y...)
    @test tpss_c_condition_y(f, 1.0f-12, 1.0339758f-25, 0.0f0) == Inf
end

# A restricted tpss_x at n = n_thr: n/2 is at the threshold, so rule 2 cuts the channel off and e
# is exactly 0, as is every derivative. Its condition is 0, not 0/0, and its bound is finite; the
# Float32 result is that exact zero.
@testitem "PerEntry: the bound of an entry cut off to zero" setup = [PerEntry] begin
    using .PerEntry: condition_in, float32_bound, exact_entry, entries_ok
    f = tpss_x(Float32)
    x = (f.thresholds.density, 1.0f-32, 1.2500029f-18)
    @test iszero(exact_entry(f, Val(0), x, :e))
    @test PureXC._derivatives_at(f, Val(0), x...).e === 0.0f0
    @test condition_in(f, Val(0), x...).e === 0.0
    @test isfinite(float32_bound(f, Val(0), x...; in_float32 = true).e)
    @test entries_ok(f, Val(0), x...; got = PureXC._derivatives_at(f, Val(0), x...), in_float32 = true)
    @test isfinite(float32_bound(tpss(Float32), Val(0), x...; in_float32 = true).e)
    # At n = n_thr with z = 1 (σ = 8nτ, or τ = 0 raised to τ_thr with σ beyond the cap) tpss_c is
    # exactly 0 as well (both channels screened by rule 9, y = 0), with nonzero derivatives, so its
    # own bound is infinite; the sum tpss() is an exact zero of exact zeros, bound 0, and every
    # result is exactly 0.
    for p in ((1.0f-15, 1.0f-29, 1.25f-15), (1.0f-15, 1.0f-34, 0.0f0), (1.0f-15, 1.0f-34, 6.2500002f-21), (1.0f-15, 1.0f-31, 1.2499999f-17))
        c = tpss_c(Float32)
        @test iszero(exact_entry(c, Val(0), p, :e))
        @test PureXC._derivatives_at(c, Val(0), p...).e === 0.0f0
        @test float32_bound(c, Val(0), p...; in_float32 = true).e == Inf
        @test float32_bound(tpss(Float32), Val(0), p...; in_float32 = true).e === 0.0
        @test xc_derivatives(tpss(Float32), Val(0), p...).e === 0.0f0
    end
end

# An LDA term of a GGA sum is evaluated at ρ alone and contributes an exact zero to every σ entry,
# so the σ entries of XC(lda_x, pbe_c) are pbe_c's, and each meets pbe_c's own bound against the
# 512-bit oracle of pbe_c (`entries_ok` of pbe_c, (b) in Float32, the 1e-6 floor in Float64). Where
# the sum and pbe_c alone are evaluated in the same type (Float64 at any order, Float32 at order 0)
# the entries are equal (`==`, exact by construction: 1·0 + c = c). Above the sum's
# `_float32_max_order` the sum evaluates pbe_c in Float64 and rounds once, so a Float32 entry may
# differ from pbe_c's own pure-Float32 value by its rounding. `exact_spec` carries the weights and
# `exx` exactly.
@testitem "PerEntry: the σ entries of an LDA term in a GGA sum" setup = [PerEntry] begin
    using .PerEntry: entries_ok, exact_spec, flat
    @test exact_spec(b3lyp()).exx == big(0.2)
    @test map(t -> t[1], exact_spec(b3lyp()).terms) == big.((0.08000000000000007, 0.72, 0.18999999999999995, 0.81))
    for T in (Float32, Float64), K in 0:3
        xc = XC(((1, lda_x(T)), (1, pbe_c(T))); exx = 0.25)
        for x in ((T(0.3), T(0.02)), ((T(0.3), T(0.1)), (T(0.02), T(0.005), T(0.01))))
            s = xc_derivatives(xc, Val(K), x...)
            c = xc_derivatives(pbe_c(T), Val(K), x...)
            names = filter(name -> occursin("sigma", String(name)), keys(c))
            if T === Float64 || K == 0
                @test all(name -> s[name] == c[name], names)
            end
            got = merge(c, NamedTuple{names}(map(name -> s[name], names)))
            only = [(name, i) for name in names for i in eachindex(flat(c[name]))]
            @test entries_ok(pbe_c(T), Val(K), x...; got, only)
        end
    end
end

# A Float32 functional above `_float32_max_order` evaluates the default functional of its type and
# variant in Float64 (`PureXC._widened`), with its own thresholds converted; a functional with other
# parameters is converted. Exact (`==`): the parameters are copies of those of the Float64 default.
# `_widened(f, BigFloat)` is `exact_spec(f)`, which the orders-0-to-4 items use as their oracle.
@testitem "a Float32 functional widens to its default" setup = [PerEntry] begin
    using .PerEntry: exact_spec, parameters
    W = PureXC._functional_in
    fields(t) = ntuple(i -> getfield(t, i), fieldcount(typeof(t)))
    for build in (lda_x, lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa, lda_c_pz, pbe_x, pbe_c, b88_x, lyp_c, p86_c, mpw91_x, wb97x_d)
        f32 = build(Float32)
        w = W(f32, Float32, Float64)
        @test typeof(w) == typeof(build(Float64))
        @test parameters(w) == parameters(build(Float64))
        @test w.thresholds == PureXC._thresholds_in(Float64, f32.thresholds)
        b = PureXC._widened(f32, BigFloat)
        @test parameters(b) == parameters(exact_spec(f32))
        # Field by field: `==` of two structs compares BigFloat fields by identity.
        @test fields(b.thresholds) == fields(exact_spec(f32).thresholds)
    end
    w = W(pbe_c(Float32), Float32, Float64)
    @test w.pw.thresholds == PureXC._thresholds_in(Float64, pbe_c(Float32).pw.thresholds)
    # An XC widens term by term.
    terms = PureXC._terms_in(pbe(Float32), Float32, Float64)
    @test map(t -> parameters(t[2]), terms) == (parameters(pbe_x()), parameters(pbe_c()))
    # Parameters that are not a default's are the caller's, and are converted.
    t32 = pbe_x(Float32).thresholds
    g = PureXC.PBEExchange{Float32}(0.9f0, 0.2f0, t32)
    @test W(g, Float32, Float64) == PureXC.PBEExchange{Float64}(Float64(0.9f0), Float64(0.2f0), PureXC._thresholds_in(Float64, t32))
    # One parameter off by one ulp is not a default.
    h = PureXC.PBEExchange{Float32}(nextfloat(0.804f0), pbe_x(Float32).μ, t32)
    @test W(h, Float32, Float64).κ == Float64(nextfloat(0.804f0))
end

# A Float32 functional at `_float32_max_order`, evaluated in Float32, and one order above, evaluated
# in Float64, compute the same function: each entry of order at most the maximum that both calls
# return differs by at most the sum of the two calls' bounds, (b): `float32_bound`·eps(Float32) at the
# maximum and `WIDENED_BOUND` above it, relative to the exact entry of `exact_spec` (an exact entry
# below floatmin(Float32) allows floatmin(Float32) for each call; one beyond floatmax(Float32)
# requires the same infinity of both). A point beyond the functional's domain at either order is
# skipped.
@testitem "Float32 at _float32_max_order and one order above" setup = [PerEntry] begin
    using .PerEntry: entries_ok, exact_at, exact_spec, float32_bound, flat, WIDENED_BOUND, control_inputs
    accepted(f, k, x) =
    try
        xc_derivatives(f, k, x...)
        true
    catch err
        err isa ArgumentError && startswith(err.msg, "xc: ") || rethrow()
        false
    end
    lda_points = Any[
        (3.1619615f-7, 3.1619613f-11), (1.1345487f-10, 3.781829f-11), (9.999999f-8, 9.999999f-15),
        (3.0f-15, 3.1622776f-14), (1.0f0, 1.0f-6), (1.0f10, 1.0f4), 1.4470649f-8, (114.82279f0, 0.00011482279f0),
    ]
    gga_points = Any[
        ((9.094947f-13, 1.0001001f-15), (9.57078f0, 0.0f0, 0.0f0)), ((2.000002f-15, 1.5000001f-15), (0.0f0, 0.0f0, 0.0f0)),
        (2.000002f-15, 2.4308328f-14), (1.0f0, 9800.479f0), (0.016639212f0, 4.1918862f-5),
        ((1.0f0, 1.0f-4), (0.0f0, 0.0f0, 0.0f0)), ((1.0f12, 1.0f6), (0.0f0, 0.0f0, 0.0f0)),
    ]
    for n in (1.0f-10, 1.0f0, 1.0f10)
        push!(lda_points, (n, n / 2))
        push!(gga_points, ((n, n / 2), (0.0f0, 0.0f0, 0.0f0)))
    end
    for build in (lda_x, lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa, lda_c_pz, pbe_x, pbe_c, b88_x, lyp_c, p86_c, mpw91_x)
        f = build(Float32)
        k = PureXC._float32_max_order(typeof(f))
        # The order above the maximum must be at most 4: lda_x, evaluated in Float32 to order 10, has no such pair.
        k < 4 || continue
        lda = f isa PureXC.AbstractLDA
        for x in [lda ? map(p -> (p,), lda_points) : gga_points; collect(control_inputs(f, Float32))]
            accepted(f, Val(k), x) && accepted(f, Val(k + 1), x) || continue
            @test entries_ok(f, Val(k), x...)
            lo = xc_derivatives(f, Val(k), x...)
            hi = xc_derivatives(f, Val(k + 1), x...)
            want = exact_at(exact_spec, f, Val(k), x, 512)
            bound = float32_bound(f, Val(k), x...)
            for name in keys(lo), (a, b, w, c) in zip(flat(lo[name]), flat(hi[name]), flat(want[name]), flat(bound[name]))
                ok = if abs(w) > floatmax(Float32)
                    isinf(a) && a == b
                elseif abs(w) < floatmin(Float32)
                    abs(big(a) - big(b)) <= 2 * floatmin(Float32)
                else
                    abs(big(a) - big(b)) <= (c * eps(Float32) + WIDENED_BOUND) * abs(w)
                end
                ok || println("max order vs one above: ", nameof(build), " at ", x, " ", name, ": ", a, " vs ", b, ", exact ", Float64(w))
                @test ok
            end
        end
    end
end

# Rule 1 on polarized input compares the exact channel sum n_α + n_β with n_thr (`PureXC._sum_below`,
# `PureXC._two_sum_below` and `PureXC._differences_below`). At each pair below, the sum rounded to the input type equals n_thr while
# the exact sum is below it, so every output of every order is an exact zero, in Float32 (evaluated
# in Float32 to `_float32_max_order` and in Float64 above it) and in Float64. At (n_thr, 0) the exact
# sum equals n_thr and a correlation does not cut the point off (an exchange cuts off a channel at
# or below n_thr). Exact (`==`).
@testitem "rule 1 on the exact channel sum" setup = [PerEntry] begin
    using .PerEntry: flat
    straddle(t) = (p = prevfloat(t); (p, (t - p) * 3 / 4))
    # The three forms of the test agree with the exact sum at sums equal to n_thr, one step beside it, and where the sum rounds to it.
    for T in (Float32, Float64), t in T[1.0e-15, 1.0e-12, 5.0e-13, 1.0e-6], a in T[0, eps(t) / 4, eps(t), t / 3, t / 2, prevfloat(t), t, nextfloat(t), 2t, 1]
        for b in (zero(T), straddle(t)[2], prevfloat(max(t - a, zero(T))), max(t - a, zero(T)), nextfloat(max(t - a, zero(T))), a)
            b >= 0 || continue
            for below in (PureXC._sum_below, PureXC._two_sum_below, PureXC._differences_below), (x, y) in ((a, b), (b, a))
                @test below(x, y, t) == (big(x) + big(y) < big(t))
            end
        end
    end
    zeros_at(f, K, x...) = all(iszero, Iterators.flatten(map(flat, values(xc_derivatives(f, Val(K), x...)))))
    for build in (lda_x, lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa, lda_c_pz, pbe_x, pbe_c, b88_x, lyp_c, p86_c, mpw91_x, wb97x_d), T in (Float32, Float64)
        f = build(T)
        t = f.thresholds.density
        pairs = [straddle(t), reverse(straddle(t))]
        T === Float32 && f isa PureXC.AbstractLDA && push!(pairs, (2.5f-16, 7.5f-16))
        for ρ in pairs
            @test ρ[1] + ρ[2] == t && big(ρ[1]) + big(ρ[2]) < big(t)
            x = f isa PureXC.AbstractLDA ? (ρ,) : (ρ, (zero(T), zero(T), zero(T)))
            for K in 0:4
                @test zeros_at(f, K, x...)
            end
        end
        kind(f) === :correlation || continue
        x = f isa PureXC.AbstractLDA ? ((t, zero(T)),) : ((t, zero(T)), (zero(T), zero(T), zero(T)))
        @test !iszero(xc_derivatives(f, Val(0), x...).e)
    end
    # The domain check of a polarized correlation GGA cuts off by the same exact sum: at a σ whose
    # reduced gradient is outside the domain at (n_thr, n_thr), a straddle pair is accepted, and
    # every output is zero, through the point and the array calls.
    for build in (pbe_c, lyp_c), T in (Float32, Float64)
        f = build(T)
        t = f.thresholds.density
        s = floatmax(T) / 4
        σ = (s, zero(T), s)
        @test !PureXC._gga_domain_ok(f, Val(0), (t, t), σ)
        for ρ in (straddle(t), reverse(straddle(t))), K in 0:4
            @test PureXC._gga_domain_ok(f, Val(K), ρ, σ)
            @test zeros_at(f, K, ρ, σ)
            args = (f, Val(K), reshape(collect(ρ), 2, 1), reshape(collect(σ), 3, 1))
            out = xc_evaluate!(xc_outputs(args...), args...)
            @test all(a -> all(iszero, a), values(out))
        end
    end
end
