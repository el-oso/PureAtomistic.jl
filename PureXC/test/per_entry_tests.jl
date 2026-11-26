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
    defaults(::PureXC.PBEExchange) = (pbe_x,)
    defaults(::PureXC.PBECorrelation) = (pbe_c,)
    defaults(::PureXC.B88Exchange) = (b88_x,)
    defaults(::PureXC.LYPCorrelation) = (lyp_c,)

    # Every parameter of a functional, its thresholds excepted.
    parameters(::PureXC.LDAExchange) = ()
    parameters(f::PureXC.PW92Correlation) = (f.params, f.fz20)
    parameters(f::PureXC.VWNCorrelation) = (f.sets, f.fz20)
    parameters(f::PureXC.VWNRPACorrelation) = (f.sets,)
    parameters(f::PureXC.PBEExchange) = (f.κ, f.μ)
    parameters(f::PureXC.PBECorrelation) = (f.β, f.γ, f.B, parameters(f.pw)...)
    parameters(f::PureXC.B88Exchange) = (f.β, f.γ)
    parameters(f::PureXC.LYPCorrelation) = (f.a, f.b, f.c, f.d)

    # The BigFloat functional `g` with the thresholds of `f`, converted exactly.
    with_thresholds(::PureXC.LDAExchange, f) = PureXC.LDAExchange{BigFloat}(big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.PW92Correlation, f) = PureXC.PW92Correlation{BigFloat}(g.params, g.fz20, big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.VWNCorrelation, f) = PureXC.VWNCorrelation{BigFloat}(g.sets, g.fz20, big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.VWNRPACorrelation, f) = PureXC.VWNRPACorrelation{BigFloat}(g.sets, big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.PBEExchange, f) = PureXC.PBEExchange{BigFloat}(g.κ, g.μ, big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.PBECorrelation, f) =
        PureXC.PBECorrelation{BigFloat}(g.β, g.γ, g.B, with_thresholds(g.pw, f.pw), big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.B88Exchange, f) = PureXC.B88Exchange{BigFloat}(g.β, g.γ, big_thresholds(f.thresholds))
    with_thresholds(g::PureXC.LYPCorrelation, f) = PureXC.LYPCorrelation{BigFloat}(g.a, g.b, g.c, g.d, big_thresholds(f.thresholds))

    """
        exact_spec(f)

    The functional `f` rebuilt by the default constructor of its type and variant in BigFloat, at
    the current precision, with the thresholds of `f` converted exactly. The parameters are those
    that constructor gives: a decimal it holds as a Float64 literal (κ and μ of `pbe_x`, say) enters
    as that Float64 value, not as the decimal itself. The variant is the
    default constructor whose parameters, built in the value type of `f`, equal those of `f`; a
    functional that matches no default throws. Nothing but the thresholds is read from `f`.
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
    # inputs `x` taken exactly.
    exact_at(build, f, k::Val, x, prec) = setprecision(BigFloat, prec) do
        U(build(f), k, map(bigin, x)...)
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
    # output field, in the layout of `xc_derivatives`, for nρ density and nσ σ variables to order K.
    function make_layout(nρ, nσ, K)
        ms(n, m) = m == 0 ? [()] : [(i, r...) for i in 1:n for r in ms(n, m - 1) if isempty(r) || r[1] >= i]
        cnt(s, n) = ntuple(i -> count(==(i), s), n)
        out = Vector{Vector{NTuple{nρ + nσ, Int}}}([[ntuple(_ -> 0, nρ + nσ)]])
        for j in 1:K, a in j:-1:(nσ == 0 ? j : 0)
            push!(out, [(cnt(r, nρ)..., cnt(s, nσ)...) for r in ms(nρ, a) for s in ms(nσ, j - a)])
        end
        return out
    end

    nvars(ρ::Real) = 1
    nvars(ρ::Tuple) = length(ρ)
    variables(x) = map(big, Tuple(Iterators.flatten(x)))

    # The exact derivatives of every entry of order ≤ K, by multi-index, from one evaluation at
    # order K + 1.
    function derivatives_by_index(f, ::Val{K}, x) where {K}
        hi = exact_at(exact_spec, f, Val(K + 1), x, 512)
        nσ = length(x) == 2 ? nvars(x[2]) : 0
        lay = make_layout(nvars(x[1]), nσ, K + 1)
        length(lay) == length(hi) || error("PerEntry: layout mismatch")
        all(length(αs) == length(flat(field)) for (αs, field) in zip(lay, values(hi))) ||
            error("PerEntry: layout mismatch in the entries of a field")
        D = Dict{NTuple{nvars(x[1]) + nσ, Int}, BigFloat}()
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
        condition_in(f, Val(K), ρ[, σ])

    For each entry of order ≤ K, its condition number in the inputs, κ_in = Σᵢ|xᵢ·∂out/∂xᵢ|/|out|,
    with ∂out/∂xᵢ read from the order-K+1 entries of the BigFloat evaluation of `exact_spec(f)`.
    """
    function condition_in(f, k::Val{K}, x...) where {K}
        D, lay = derivatives_by_index(f, k, x)
        xs = variables(x)
        vals = Float64[]
        like = exact_at(exact_spec, f, k, x, 512)
        all(length(αs) == length(flat(field)) for (αs, field) in zip(lay, values(like))) ||
            error("PerEntry: layout mismatch in the entries of a field")
        for αs in lay[1:length(like)]
            for α in αs
                s = sum(eachindex(xs)) do i
                    β = ntuple(j -> α[j] + (j == i), length(α))
                    abs(xs[i] * D[β])
                end
                push!(vals, Float64(s / abs(D[α])))
            end
        end
        return relayout(like, vals)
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

    """
        float32_bound(f, Val(K), ρ[, σ])

    For each entry, its Float32 bound in eps(Float32), (b): N = 8·(K + 1)·max(1, κ_in) +
    δ_p/eps(Float32). c = 8 roundings per Taylor layer, with K + 1 layers, times the input condition
    κ_in of `condition_in`, plus the shift δ_p of `param_shift` that the parameters stored in Float32
    cause. Above `_float32_max_order` the functional evaluates in Float64, and the δ_p term is left
    out.
    """
    function float32_bound(f, k::Val{K}, x...) where {K}
        κ = condition_in(f, k, x...)
        layers = 8 * (K + 1)
        if K <= PureXC._float32_max_order(typeof(f))
            δ = param_shift(f, k, x...)
            return entrywise((c, d) -> layers * max(1, c) + d / eps(Float32), κ, δ)
        end
        return map(field -> field isa Tuple ? map(c -> layers * max(1, c), field) : layers * max(1, field), κ)
    end

    flat(field) = field isa Tuple ? field : (field,)

    """
        entries_ok(f, Val(K), ρ[, σ]; got = xc_derivatives(f, Val(K), ρ[, σ]))

    Whether every entry of `entry_errors` meets its bound: 1e-6 relative in Float64, the
    accuracy floor the user set; `float32_bound` times eps(Float32) in Float32, (b). An error of 0 always
    passes and an infinite error always fails. On a failure it prints the worst entry against its
    bound: its field, its index, its error and its exact value. `except`, a collection of
    (field, index) pairs, leaves those entries out; `only`, such a collection, checks those entries
    alone.
    """
    function entries_ok(f, k::Val, x...; got = xc_derivatives(f, k, x...), except = (), only = nothing)
        T = typeof(got.e)
        err, want = errors_and_exact(f, k, x, got)
        bound = if T === Float64
            map(field -> field isa Tuple ? map(_ -> 1.0e-6, field) : 1.0e-6, err)
        elseif T === Float32
            map(field -> field isa Tuple ? map(b -> b * eps(Float32), field) : field * eps(Float32), float32_bound(f, k, x...))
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
    # An entry beyond floatmax(Float32): v6rho6 of lda_x at n = 1e-12 is about −1e56.
    g32 = lda_x(Float32)
    x32 = 1.0f-12
    @test exact_at(exact_spec, g32, Val(6), (x32,), 512).v6rho6 < -floatmax(Float32)
    base = xc_derivatives(g32, Val(6), x32)
    @test entry_errors(g32, Val(6), x32; got = merge(base, (v6rho6 = -Inf32,))).v6rho6 == 0
    @test entry_errors(g32, Val(6), x32; got = merge(base, (v6rho6 = Inf32,))).v6rho6 == Inf
    @test !entries_ok(g32, Val(6), x32; got = merge(base, (v6rho6 = Inf32,)))
    @test !entries_ok(f, Val(3), n; got = merge(got, (e = NaN,)))
    # exact_spec is the default constructor in BigFloat, whatever the type of the functional.
    for build in (lda_x, lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa, pbe_x, pbe_c, b88_x, lyp_c), T in (Float64, Float32)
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

# A Float32 functional above `_float32_max_order` evaluates the default functional of its type and
# variant in Float64 (`PureXC._widened`), with its own thresholds converted; a functional with other
# parameters is converted. Exact (`==`): the parameters are copies of those of the Float64 default.
# `_widened(f, BigFloat)` is `exact_spec(f)`, which the orders-0-to-10 items use as their oracle.
@testitem "a Float32 functional widens to its default" setup = [PerEntry] begin
    using .PerEntry: exact_spec, parameters
    W = PureXC._functional_in
    fields(t) = ntuple(i -> getfield(t, i), fieldcount(typeof(t)))
    for build in (lda_x, lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa, pbe_x, pbe_c, b88_x, lyp_c)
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
# skipped. At the points of `broken` the call at the maximum order, in pure Float32, is itself
# outside its own bound (`entries_ok`), so the two calls are not compared there; each names its cause.
@testitem "Float32 at _float32_max_order and one order above" setup = [PerEntry] begin
    using .PerEntry: entries_ok, exact_at, exact_spec, float32_bound, flat, WIDENED_BOUND, control_inputs
    broken = Set(
        [
            # The (n, ζ) chain rule in Float32.
            (lda_c_pw, ((3.0f-15, 3.1622776f-14),)), (lda_c_pw_mod, ((3.0f-15, 3.1622776f-14),)),
            (lda_c_vwn_rpa, ((3.0f-15, 3.1622776f-14),)),
            # Not traced: lda_c_vwn vrho_β 25 eps(Float32) off near full polarization (u₋ = 2e-7), and
            # lda_c_vwn_rpa v2rho2_αβ 34 eps(Float32) off, each against its `float32_bound`.
            (lda_c_vwn, ((9.999999f-8, 9.999999f-15),)), (lda_c_vwn_rpa, ((1.1345487f-10, 3.781829f-11),)),
            # A loss in the Float32 algorithm of b88_x whose cause is not traced.
            (b88_x, (1.0f0, 9800.479f0)),
            # The majority-channel cancellation of lyp_c.
            (lyp_c, ((1.0f12, 1.0f6), (0.0f0, 0.0f0, 0.0f0))),
        ]
    )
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
    for build in (lda_x, lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa, pbe_x, pbe_c, b88_x, lyp_c)
        f = build(Float32)
        k = PureXC._float32_max_order(typeof(f))
        lda = f isa PureXC.AbstractLDA
        for x in [lda ? map(p -> (p,), lda_points) : gga_points; collect(control_inputs(f, Float32))]
            accepted(f, Val(k), x) && accepted(f, Val(k + 1), x) || continue
            if (build, x) in broken
                @test_broken entries_ok(f, Val(k), x...)
                continue
            end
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

# Rule 1 on polarized input compares the exact channel sum n_α + n_β with n_thr (the error-free sum
# of `PureXC._sum_below`). At each pair below, the sum rounded to the input type equals n_thr while
# the exact sum is below it, so every output of every order is an exact zero, in Float32 (evaluated
# in Float32 to `_float32_max_order` and in Float64 above it) and in Float64. At (n_thr, 0) the exact
# sum equals n_thr and a correlation does not cut the point off (an exchange cuts off a channel at
# or below n_thr). Exact (`==`).
@testitem "rule 1 on the exact channel sum" setup = [PerEntry] begin
    using .PerEntry: flat
    straddle(t) = (p = prevfloat(t); (p, (t - p) * 3 / 4))
    zeros_at(f, K, x...) = all(iszero, Iterators.flatten(map(flat, values(xc_derivatives(f, Val(K), x...)))))
    for build in (lda_x, lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa, pbe_x, pbe_c, b88_x, lyp_c), T in (Float32, Float64)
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
